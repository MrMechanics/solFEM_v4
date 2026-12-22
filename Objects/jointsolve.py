#
#	jointsolve.py
#  --------------
#
#	Drive a JointHarmonic solution: Craig-Bampton reduction, shared
#	bolt degrees of freedom, unilateral flange contact, preload,
#	one Newmark check, then a harmonic-balance frequency sweep.
#


import numpy as np

from superelement import reduce_craig_bampton, expand_displacement, project_force
from jointcontact import pair_nodes, separation_normal, ContactPairSet
from harmoniceq import (
    harmonic_balance_gaps, newmark_periodic_gaps, newton_static,
    unpack_coeffs, dft_blocks,
)
from resultfields import (
    complexParts, NODE_DOF_NAMES, extremeNodalFieldValues,
    fieldKeysForElementType, enrichElementFieldResults, levelLabel,
)


def _coord(mesh, node_id):
    node = mesh.nodes[node_id]
    return np.array([node.coord[0][0], node.coord[1][0], node.coord[2][0]], dtype=float)


def _gdof(mesh, node_id, comp):
    '''Global DOF index for component 0..5, or None if the node does not have it.'''
    node = mesh.nodes[node_id]
    if node.NFS[comp] != 1:
        return None
    slot = 0
    for c in range(comp):
        if node.NFS[c] == 1:
            slot += 1
    return mesh.NFMT[node_id] + slot


def _active_dofs(mesh, node_id):
    out = []
    for comp in range(3):
        gdof = _gdof(mesh, node_id, comp)
        if gdof is not None:
            out.append((comp, gdof))
    return out


def _nodeset(sol, key):
    if key not in sol.nodesets:
        raise RuntimeError('Nodeset %s is not available to solution %s.' % (key, sol.name))
    return list(sol.nodesets[key])


def _zeta(sol):
    if sol.dampings:
        for damp in sol.dampings.values():
            if getattr(damp, 'type', '') == 'Viscous':
                return float(damp.dampRatio)
    spec = sol.joint_spec
    if spec.get('zeta') is not None:
        return float(spec['zeta'])
    return 0.02


def _build_condensation(nb, nq, tie_pairs):
    '''
    tie_pairs are local boundary indices that must share one unknown.
    Returns L with z = L y, z length nb+nq.
    '''
    parent = list(range(nb))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    for i, j in tie_pairs:
        if 0 <= i < nb and 0 <= j < nb and i != j:
            union(i, j)

    groups = {}
    for i in range(nb):
        groups.setdefault(find(i), []).append(i)
    order = sorted(groups.keys(), key=lambda r: min(groups[r]))
    n_y = len(order) + nq
    L = np.zeros((nb + nq, n_y))
    for col, root in enumerate(order):
        for i in groups[root]:
            L[i, col] = 1.0
    for q in range(nq):
        L[nb + q, len(order) + q] = 1.0
    return L


def _nodes_of_elements(mesh, element_ids):
    nodes = []
    seen = set()
    for eid in element_ids:
        if eid not in mesh.elements:
            raise RuntimeError('Element %s is not in this mesh.' % eid)
        for nd in mesh.elements[eid].nodes:
            if nd.number not in seen:
                seen.add(nd.number)
                nodes.append(nd.number)
    return nodes


def _dofs_of_nodes(mesh, node_ids):
    dofs = []
    for nid in node_ids:
        if nid not in mesh.nodes:
            continue
        for comp in range(6):
            gdof = _gdof(mesh, nid, comp)
            if gdof is not None:
                dofs.append(gdof)
    return dofs


def _dof_owners(mesh):
    owners = {}
    for nid, node in mesh.nodes.items():
        slot = 0
        for comp in range(6):
            if node.NFS[comp] == 1:
                owners[mesh.NFMT[nid] + slot] = (nid, comp)
                slot += 1
    return owners


def _fixed_node_ids(sol):
    found = set()
    for bound in sol.boundaries.values():
        for nid in bound.nodeset:
            found.add(nid)
    return found


def _mode_rows(mesh, cb, owners):
    rows = []
    names = ('X', 'Y', 'Z', 'RX', 'RY', 'RZ')
    for i, w in enumerate(cb['omega']):
        col = cb['Phi'][:, i]
        if col.size == 0:
            continue
        k = int(np.argmax(np.abs(col)))
        gdof = cb['iset'][k]
        nid, comp = owners.get(gdof, (None, 0))
        rows.append({
            'index': i + 1,
            'hz': float(w) / (2.0 * np.pi),
            'node': nid,
            'component': names[comp],
            'amplitude': float(abs(col[k])),
        })
    return rows


def _barycentric(point, a, b, c):
    v0 = b - a
    v1 = c - a
    v2 = point - a
    d00 = float(np.dot(v0, v0))
    d01 = float(np.dot(v0, v1))
    d11 = float(np.dot(v1, v1))
    d20 = float(np.dot(v2, v0))
    d21 = float(np.dot(v2, v1))
    denom = d00 * d11 - d01 * d01
    if abs(denom) < 1.0e-18:
        return None
    vv = (d11 * d20 - d01 * d21) / denom
    ww = (d00 * d21 - d01 * d20) / denom
    return 1.0 - vv - ww, vv, ww


def _refine_hull_faces(pts, simplices):
    '''
    Split each convex-hull face so every external node that lies on it
    becomes a triangle corner. A node on a long edge is then part of the
    outline instead of being skipped between the two corners.
    '''
    from scipy.spatial import Delaunay
    span = float(np.max(pts.max(axis=0) - pts.min(axis=0))) if len(pts) else 1.0
    tol = max(1.0e-8 * span, 1.0e-8)
    refined = []
    for a, b, c in simplices:
        pa, pb, pc = pts[a], pts[b], pts[c]
        normal = np.cross(pb - pa, pc - pa)
        length = float(np.linalg.norm(normal))
        if length < 1.0e-14:
            continue
        normal = normal / length
        local = []
        for i, point in enumerate(pts):
            if abs(float(np.dot(point - pa, normal))) > tol:
                continue
            weights = _barycentric(point, pa, pb, pc)
            if weights is None:
                continue
            if min(weights) >= -1.0e-6:
                local.append(i)
        if len(local) <= 3:
            refined.append((int(a), int(b), int(c)))
            continue
        tangent = pb - pa
        tangent = tangent / float(np.linalg.norm(tangent))
        bitangent = np.cross(normal, tangent)
        uv = np.array([
            [float(np.dot(pts[i] - pa, tangent)), float(np.dot(pts[i] - pa, bitangent))]
            for i in local
        ])
        # Identical positions (a bolt node on a contact node) collapse.
        keep = []
        seen_uv = {}
        for row, index in enumerate(local):
            key = (round(uv[row, 0] / tol), round(uv[row, 1] / tol))
            if key in seen_uv:
                continue
            seen_uv[key] = index
            keep.append(row)
        if len(keep) <= 3:
            refined.append((int(a), int(b), int(c)))
            continue
        try:
            faces = Delaunay(uv[keep]).simplices
        except Exception:
            refined.append((int(a), int(b), int(c)))
            continue
        for i0, i1, i2 in faces:
            refined.append((local[keep[i0]], local[keep[i1]], local[keep[i2]]))
    return refined


# Solid faces: corner indices identify a shared face; the loop is the
# boundary node order, including midside nodes on quadratic elements.
_SOLID_FACES = {
    'TET4N': (
        ((0, 1, 3), (0, 1, 3)),
        ((1, 2, 3), (1, 2, 3)),
        ((2, 0, 3), (2, 0, 3)),
        ((0, 2, 1), (0, 2, 1)),
    ),
    'TET10N': (
        ((0, 1, 2), (0, 4, 1, 5, 2, 6)),
        ((0, 3, 1), (0, 7, 3, 8, 1, 4)),
        ((1, 3, 2), (1, 8, 3, 9, 2, 5)),
        ((0, 2, 3), (0, 6, 2, 9, 3, 7)),
    ),
    'HEX8N': (
        ((0, 1, 2, 3), (0, 1, 2, 3)),
        ((4, 5, 6, 7), (4, 5, 6, 7)),
        ((0, 1, 5, 4), (0, 1, 5, 4)),
        ((1, 2, 6, 5), (1, 2, 6, 5)),
        ((2, 3, 7, 6), (2, 3, 7, 6)),
        ((3, 0, 4, 7), (3, 0, 4, 7)),
    ),
    'HEX20N': (
        ((0, 1, 2, 3), (0, 8, 1, 9, 2, 10, 3, 11)),
        ((4, 5, 6, 7), (4, 16, 5, 17, 6, 18, 7, 19)),
        ((0, 1, 5, 4), (0, 8, 1, 13, 5, 16, 4, 12)),
        ((1, 2, 6, 5), (1, 9, 2, 14, 6, 17, 5, 13)),
        ((2, 3, 7, 6), (2, 10, 3, 15, 7, 18, 6, 14)),
        ((3, 0, 4, 7), (3, 11, 0, 12, 4, 19, 7, 15)),
    ),
}
_SHELL_FACES = {
    'TRI3N': ((0, 1, 2),),
    'SHELL3N': ((0, 1, 2),),
    'TRI6N': ((0, 3, 1, 4, 2, 5),),
    'SHELL6N': ((0, 3, 1, 4, 2, 5),),
    'QUAD4N': ((0, 1, 2, 3),),
    'SHELL4N': ((0, 1, 2, 3),),
    'QUAD8N': ((0, 4, 1, 5, 2, 6, 3, 7),),
    'SHELL8N': ((0, 4, 1, 5, 2, 6, 3, 7),),
}
_LINE_TYPES = ('ROD2N2D', 'ROD2N', 'BEAM2N2D', 'BEAM2N', 'DAMP2N', 'STIFF2N')


def _face_corners(face):
    '''Corner node ids of a stored face loop.'''
    face = tuple(int(n) for n in face)
    if len(face) in (6, 8):
        return face[0::2]
    return face


def face_triangles(face):
    '''Corner triangles of one exterior face.'''
    corners = _face_corners(face)
    if len(corners) < 3:
        return []
    return [(corners[0], corners[i], corners[i + 1]) for i in range(1, len(corners) - 1)]


def face_edges(face):
    '''Boundary segments of one exterior face, including midside nodes.'''
    face = tuple(int(n) for n in face)
    if len(face) < 2:
        return []
    edges = []
    for i, a in enumerate(face):
        b = face[(i + 1) % len(face)]
        edges.append((a, b) if a <= b else (b, a))
    return edges


def elementset_exterior(mesh, element_ids):
    '''
    Exterior nodes, faces and outline edges of one connected elementset.
    A solid face is exterior when only one element of the set owns it.
    Shell faces and line elements are exterior by themselves.
    '''
    owned = {}
    shells = []
    lines = []
    for eid in element_ids:
        elm = mesh.elements.get(eid)
        if elm is None:
            continue
        etype = getattr(elm, 'type', '')
        nodes = elm.nodes
        if etype in _SOLID_FACES:
            for corners, loop in _SOLID_FACES[etype]:
                if max(loop) >= len(nodes):
                    continue
                key = tuple(sorted(int(nodes[i].number) for i in corners))
                face = tuple(int(nodes[i].number) for i in loop)
                owned.setdefault(key, []).append(face)
        elif etype in _SHELL_FACES:
            for loop in _SHELL_FACES[etype]:
                if max(loop) >= len(nodes):
                    continue
                shells.append(tuple(int(nodes[i].number) for i in loop))
        elif etype in _LINE_TYPES and len(nodes) >= 2:
            lines.append((int(nodes[0].number), int(nodes[-1].number)))
    faces = [group[0] for group in owned.values() if len(group) == 1]
    faces.extend(shells)
    edge_set = set()
    node_set = set()
    for face in faces:
        node_set.update(face)
        edge_set.update(face_edges(face))
    for a, b in lines:
        node_set.add(a)
        node_set.add(b)
        edge_set.add((a, b) if a <= b else (b, a))
    return {
        'nodes': sorted(node_set),
        'faces': faces,
        'edges': sorted(edge_set),
    }


def _skin_triangles_and_corners(mesh, faces):
    '''Rest-position triangles and corner ids for one stored skin.'''
    triangles = []
    corners = []
    for face in faces:
        for ia, ib, ic in face_triangles(face):
            if ia not in mesh.nodes or ib not in mesh.nodes or ic not in mesh.nodes:
                continue
            pts = []
            for nid in (ia, ib, ic):
                node = mesh.nodes[nid]
                pts.append((float(node.coord[0][0]), float(node.coord[1][0]), float(node.coord[2][0])))
            triangles.append(tuple(pts))
            corners.append((int(ia), int(ib), int(ic)))
    return triangles, corners


def _apply_elementset_skin(mesh, surf, element_ids):
    '''Replace a hull with the exterior skin of the source elementset.'''
    skin = elementset_exterior(mesh, element_ids)
    if not skin['faces'] and not skin['edges']:
        return False
    triangles, corners = _skin_triangles_and_corners(mesh, skin['faces'])
    surf['nodes'] = skin['nodes']
    surf['faces'] = skin['faces']
    surf['edges'] = skin['edges']
    surf['triangles'] = triangles
    surf['corners'] = corners
    surf['from_elements'] = True
    surf['_edges_from_nodes'] = True
    return True


def ensure_superelement_skins(model):
    '''
    Store each superelement skin from its elementset when the results
    file still has the elements and the skin was not written yet.
    '''
    elementsets = getattr(model, 'elementsets', None) or {}
    for mesh in (getattr(model, 'meshes', None) or {}).values():
        for surf in getattr(mesh, 'superelement_surfaces', None) or []:
            if surf.get('faces') and surf.get('from_elements'):
                continue
            eids = elementsets.get(surf.get('elementset'))
            if not eids or not getattr(mesh, 'elements', None):
                continue
            if _apply_elementset_skin(mesh, surf, eids):
                print('\tSuperelement %s skin: %d faces, %d edges, %d exterior nodes.' % (
                    surf.get('id'), len(surf['faces']), len(surf['edges']), len(surf['nodes'])))


def _superelement_surface(mesh, node_ids):
    '''
    Triangles through every external node. A flat cloud is one Delaunay
    surface. A spatial cloud starts from the convex hull, then each face
    is split so nodes that lie on it become corners of the outline.
    '''
    from scipy.spatial import Delaunay, ConvexHull
    pts = []
    ids = []
    seen = set()
    for nid in node_ids:
        if nid not in mesh.nodes or nid in seen:
            continue
        seen.add(nid)
        ids.append(int(nid))
        node = mesh.nodes[nid]
        pts.append([float(node.coord[0][0]), float(node.coord[1][0]), float(node.coord[2][0])])
    if len(pts) < 3:
        return [], []
    pts = np.asarray(pts, dtype=float)
    centroid = pts.mean(axis=0)
    _, singular, axes = np.linalg.svd(pts - centroid, full_matrices=False)
    scale = float(singular[0]) if singular.size and singular[0] > 0.0 else 1.0
    planar = singular.size < 3 or float(singular[-1]) / scale < 1.0e-6
    try:
        if planar:
            uv = (pts - centroid).dot(axes[:2].T)
            simplices = Delaunay(uv).simplices
        else:
            simplices = _refine_hull_faces(pts, ConvexHull(pts).simplices)
    except Exception as ee:
        print('\tWARNING: could not build a superelement surface (%s).' % ee)
        return [], []
    triangles = []
    corners = []
    for a, b, c in simplices:
        triangles.append((
            tuple(float(v) for v in pts[a]),
            tuple(float(v) for v in pts[b]),
            tuple(float(v) for v in pts[c]),
        ))
        corners.append((int(ids[a]), int(ids[b]), int(ids[c])))
    if planar and triangles:
        p0, p1, p2 = triangles[0]
        normal = np.cross(np.subtract(p1, p0), np.subtract(p2, p0))
        dominant = int(np.argmax(np.abs(normal))) if np.linalg.norm(normal) > 0.0 else 2
        if normal[dominant] < 0.0:
            triangles = [(a, c, b) for a, b, c in triangles]
            corners = [(ia, ic, ib) for ia, ib, ic in corners]
    return triangles, corners


def refresh_superelement_surfaces(mesh):
    '''Rebuild stored surfaces so every external node is a face corner.'''
    surfaces = getattr(mesh, 'superelement_surfaces', None) or []
    for surf in surfaces:
        if surf.get('from_elements') or surf.get('faces') or surf.get('_edges_from_nodes'):
            continue
        triangles, corners = _superelement_surface(mesh, surf.get('nodes') or [])
        if triangles:
            surf['triangles'] = triangles
            surf['corners'] = corners
        surf['_edges_from_nodes'] = True


def _store_superelement_surfaces(mesh, reports, elementsets=None):
    colors = (
        (0.20, 0.45, 0.90),
        (0.90, 0.45, 0.15),
        (0.20, 0.65, 0.35),
        (0.55, 0.30, 0.70),
    )
    elementsets = elementsets or {}
    surfaces = []
    for i, rep in enumerate(reports):
        surf = {
            'id': rep['id'],
            'elementset': rep['elementset'],
            'color': colors[i % len(colors)],
            'nodes': [],
            'faces': [],
            'edges': [],
            'triangles': [],
            'corners': [],
        }
        eids = elementsets.get(rep['elementset'])
        if eids and _apply_elementset_skin(mesh, surf, eids):
            print('\tSuperelement %s skin: %d faces, %d edges, %d exterior nodes.' % (
                rep['id'], len(surf['faces']), len(surf['edges']), len(surf['nodes'])))
        else:
            node_ids = list(rep['requested_boundary'])
            node_ids.extend(rep.get('fixed_boundary_added') or [])
            triangles, corners = _superelement_surface(mesh, node_ids)
            surf['nodes'] = node_ids
            surf['triangles'] = triangles
            surf['corners'] = corners
            print('\tSuperelement %s surface: %d triangles on %d external nodes.' % (
                rep['id'], len(triangles), len(set(node_ids))))
        surfaces.append(surf)
    mesh.superelement_surfaces = surfaces


def _combine_superelements(parts):
    '''Stack per-part Craig-Bampton models into one [all u_b; all q] system.'''
    bset = []
    iset = []
    omega = []
    zetas = []
    for part in parts:
        bset.extend(part['bset'])
        iset.extend(part['iset'])
        omega.extend(list(part['omega']))
        zetas.extend([part.get('zeta')] * int(part['nq']))
    nb = len(bset)
    nq = len(omega)
    ni = len(iset)
    Psi = np.zeros((ni, nb))
    Phi = np.zeros((ni, nq))
    K = np.zeros((nb + nq, nb + nq))
    M = np.zeros((nb + nq, nb + nq))
    i0 = 0
    b0 = 0
    q0 = 0
    part_index = []
    for part in parts:
        ni_p = part['ni']
        nb_p = part['nb']
        nq_p = part['nq']
        # Where this superelement sits in [all u_b; all q], with its damping ratio.
        part_index.append({
            'index': np.r_[b0:b0 + nb_p, nb + q0:nb + q0 + nq_p].astype(int),
            'zeta': part.get('zeta'),
        })
        if ni_p and nb_p:
            Psi[i0:i0 + ni_p, b0:b0 + nb_p] = part['Psi']
        if ni_p and nq_p:
            Phi[i0:i0 + ni_p, q0:q0 + nq_p] = part['Phi']
        Kb = part['K']
        Mb = part['M']
        K[b0:b0 + nb_p, b0:b0 + nb_p] = Kb[:nb_p, :nb_p]
        M[b0:b0 + nb_p, b0:b0 + nb_p] = Mb[:nb_p, :nb_p]
        if nq_p:
            K[b0:b0 + nb_p, nb + q0:nb + q0 + nq_p] = Kb[:nb_p, nb_p:]
            K[nb + q0:nb + q0 + nq_p, b0:b0 + nb_p] = Kb[nb_p:, :nb_p]
            K[nb + q0:nb + q0 + nq_p, nb + q0:nb + q0 + nq_p] = Kb[nb_p:, nb_p:]
            M[b0:b0 + nb_p, nb + q0:nb + q0 + nq_p] = Mb[:nb_p, nb_p:]
            M[nb + q0:nb + q0 + nq_p, b0:b0 + nb_p] = Mb[nb_p:, :nb_p]
            M[nb + q0:nb + q0 + nq_p, nb + q0:nb + q0 + nq_p] = Mb[nb_p:, nb_p:]
        i0 += ni_p
        b0 += nb_p
        q0 += nq_p
    return {
        'K': K, 'M': M, 'bset': bset, 'iset': iset, 'Psi': Psi, 'Phi': Phi,
        'omega': np.asarray(omega, dtype=float),
        'zetas': zetas,
        'parts': part_index,
        'nb': nb, 'nq': nq, 'ni': ni,
    }


def _assembly_damping(K, M, L, cb, fallback):
    '''
    Modal damping on the modes of the bolted assembly with the gaps open:
    the parts joined by their bolt ties, base fixed, no contact.

        C = sum over modes of 2 zeta_i omega_i (M phi_i)(M phi_i)^T

    Every one of those modes then has the damping ratio zeta_i, exactly as
    in a modal frequency response. Contact only adds stiffness, so while
    pairs are closed no motion is damped by more than that ratio.

    With different ratios on the superelements, zeta_i is their average
    weighted by the strain energy each superelement holds in mode i. A mode
    that strains nothing (a mechanism) uses the kinetic energy instead.

    Returns C, the mode frequencies in Hz and the ratio used on each mode.
    '''
    import scipy.linalg
    n = K.shape[0]
    try:
        ev, vec = scipy.linalg.eigh(K, M)
    except (np.linalg.LinAlgError, ValueError):
        shift = 1.0e-12 * float(np.trace(M)) / float(max(n, 1))
        print('\tWARNING: the reduced mass matrix is singular. A mass of %.3e was added on every '
              'degree of freedom to form the damping modes.' % shift)
        ev, vec = scipy.linalg.eigh(K, M + shift * np.eye(n))
    omega = np.sqrt(np.maximum(ev, 0.0))
    zeta = np.full(n, float(fallback))
    parts = cb.get('parts') or []
    ratios = [float(fallback) if part['zeta'] is None else float(part['zeta']) for part in parts]
    if parts and max(ratios) - min(ratios) > 0.0:
        strain_num = np.zeros(n)
        strain_den = np.zeros(n)
        mass_num = np.zeros(n)
        mass_den = np.zeros(n)
        for part, ratio in zip(parts, ratios):
            idx = part['index']
            shape = L[idx].dot(vec)
            strain = np.maximum(np.einsum('ij,ij->j', shape, cb['K'][np.ix_(idx, idx)].dot(shape)), 0.0)
            mass = np.maximum(np.einsum('ij,ij->j', shape, cb['M'][np.ix_(idx, idx)].dot(shape)), 0.0)
            strain_num += ratio * strain
            strain_den += strain
            mass_num += ratio * mass
            mass_den += mass
        limit = 1.0e-12 * float(strain_den.max()) if n else 0.0
        for i in range(n):
            if strain_den[i] > limit:
                zeta[i] = strain_num[i] / strain_den[i]
            elif mass_den[i] > 0.0:
                zeta[i] = mass_num[i] / mass_den[i]
    elif parts:
        zeta[:] = ratios[0]
    MP = M.dot(vec)
    C = (MP * (2.0 * zeta * omega)[None, :]).dot(MP.T)
    return 0.5 * (C + C.T), omega / (2.0 * np.pi), zeta


def _se_node_ids(sol, se):
    ids = se.get('boundaries') or [se['boundary']]
    out = []
    seen = set()
    for key in ids:
        for nid in _nodeset(sol, key):
            if nid not in seen:
                seen.add(nid)
                out.append(nid)
    return out


def _joint_node_ids(sol, spec):
    '''Bolt, contact, and result nodes. These stay independent when a surface is large.'''
    found = set()
    for bolt in spec.get('bolts', []):
        found.update(_nodeset(sol, bolt['a']))
        found.update(_nodeset(sol, bolt['b']))
    for contact in spec.get('contacts', []):
        found.update(_nodeset(sol, contact['a']))
        found.update(_nodeset(sol, contact['b']))
    results = getattr(sol, 'results', {}) or {}
    for result in ('displacement', 'acceleration', 'velocity'):
        spec_r = results.get(result)
        if not isinstance(spec_r, dict):
            continue
        for kind in ('plot', 'text'):
            ns = spec_r.get(kind)
            if ns in sol.nodesets:
                found.update(sol.nodesets[ns])
    return found


def _reduce_superelements(sol, mesh, spec, free_set):
    '''
    One Craig-Bampton reduction per SUPERELEMENT.
    Fixed nodes that belong to a part are added to that part's boundary
    and then clamped, so they are not free residual degrees of freedom.
    '''
    owners = _dof_owners(mesh)
    fixed_nodes = _fixed_node_ids(sol)
    reports = []
    reduced = []
    for se in spec['superelements']:
        eids = list(sol.elementsets[se['elementset']])
        part_nodes = _nodes_of_elements(mesh, eids)
        part_set = set(part_nodes)
        listed = _se_node_ids(sol, se)
        requested = [n for n in listed if n in part_set]
        missing = [n for n in listed if n not in part_set]
        if missing:
            print('\tWARNING: superelement %s boundary nodeset lists %d nodes that are not in elementset %s.' % (
                se['id'], len(missing), se['elementset']))
        added_fixed = sorted(n for n in fixed_nodes if n in part_set and n not in set(requested))
        clamped_requested = sorted(n for n in requested if n in fixed_nodes)
        surface_nodes = list(requested) + added_fixed
        for nid in _joint_node_ids(sol, spec):
            if nid in part_set and nid not in surface_nodes:
                surface_nodes.append(nid)
        free_surface = []
        for nid in surface_nodes:
            if any(d in free_set for d in _dofs_of_nodes(mesh, [nid])):
                free_surface.append(nid)
        # A few thousand free surface nodes make a dense harmonic-balance
        # matrix that will not factor. Keep the bolts, contact, result nodes
        # and the fixed base as the independent boundary, and let the rest of
        # the surface follow through the constraint modes.
        if len(free_surface) > 500:
            keep = set(nid for nid in _joint_node_ids(sol, spec) if nid in part_set)
            keep.update(nid for nid in fixed_nodes if nid in part_set)
            boundary_nodes = [n for n in surface_nodes if n in keep]
            print('\t  Surface has %d free nodes. Independent boundary is the %d bolt, contact, result and fixed nodes.' % (
                len(free_surface), len(boundary_nodes)))
        else:
            boundary_nodes = surface_nodes
        boundary_dofs = [d for d in _dofs_of_nodes(mesh, boundary_nodes)]
        free_part = [d for d in _dofs_of_nodes(mesh, part_nodes) if d in free_set]
        damp_note = ''
        if se.get('zeta') is not None:
            damp_note = ', damping ratio %g' % float(se['zeta'])
        print('\tSuperelement %s: elementset %s, %d elements, %d nodes, %d free DOFs, %d boundary nodes (%d fixed added)%s.' % (
            se['id'], se['elementset'], len(eids), len(part_nodes), len(free_part),
            len(boundary_nodes), len(added_fixed), damp_note))
        cb = reduce_craig_bampton(
            mesh.K, mesh.M, free_part, boundary_dofs, int(spec.get('nmodes', 10)))
        if se.get('zeta') is not None:
            cb['zeta'] = float(se['zeta'])
        modes = _mode_rows(mesh, cb, owners)
        print('\t  fixed-interface modes kept: %d' % len(modes))
        for row in modes[:8]:
            print('\t  mode %d  %10.4f Hz   peak node %s %s' % (
                row['index'], row['hz'], row['node'], row['component']))
        if len(modes) > 8:
            print('\t  ... %d more modes in the results file' % (len(modes) - 8))
        reports.append({
            'id': se['id'],
            'elementset': se['elementset'],
            'boundary_nodeset': se.get('boundaries') or [se['boundary']],
            'n_elements': len(eids),
            'n_nodes': len(part_nodes),
            'requested_boundary': sorted(set(surface_nodes)),
            'fixed_boundary_requested': clamped_requested,
            'fixed_boundary_added': added_fixed,
            'free_boundary_nodes': sorted({owners[d][0] for d in cb['bset'] if d in owners}),
            'n_free_boundary_dofs': cb['nb'],
            'n_interior_dofs': cb['ni'],
            'damping': None if se.get('zeta') is None else float(se['zeta']),
            'modes': modes,
        })
        reduced.append(cb)
    if not reduced:
        raise RuntimeError('No superelements were reduced.')
    _store_superelement_surfaces(mesh, reports, getattr(sol, 'elementsets', None))
    return _combine_superelements(reduced), reports


def _element_displacement(mesh, element, u):
    dofs = []
    for nd in mesh.elements[element].nodes:
        slot = 0
        for comp in range(6):
            if nd.NFS[comp] == 1:
                dofs.append(u[mesh.NFMT[nd.number] + slot])
                slot += 1
    return dofs



def _apply_bolt_preload(bolt_records, pair_dicts):
    '''Share each connection's bolt preload across that connection's contacts.'''
    def share(bolts, contacts, label):
        total = sum(float(rec['preload']) for rec in bolts)
        prefix = ('%s ' % label) if label else ''
        if total and contacts:
            portion = total / float(len(contacts))
            for pair in contacts:
                pair['gap0'] = pair['geometric_gap0'] - portion / pair['penalty']
                pair['preload_force'] = portion
            print('\t%sBolt preload %.6g total, shared by %d contact pairs (interference force %.6g each).' % (
                prefix, total, len(contacts), portion))
        elif total and not contacts:
            print('\tWARNING: %sbolt preload was requested but there are no contact pairs to react it.' % prefix)
        return total

    grouped = {}
    plain_bolts = []
    plain_contacts = []
    for rec in bolt_records:
        group = rec.get('group')
        if group is None:
            plain_bolts.append(rec)
        else:
            grouped.setdefault(group, {'bolts': [], 'contacts': []})['bolts'].append(rec)
    for pair in pair_dicts:
        group = pair.get('group')
        if group is None:
            plain_contacts.append(pair)
        else:
            grouped.setdefault(group, {'bolts': [], 'contacts': []})['contacts'].append(pair)
    total = 0.0
    if grouped:
        for group in sorted(grouped, key=lambda item: (isinstance(item, str), item)):
            bucket = grouped[group]
            total += share(bucket['bolts'], bucket['contacts'], 'Connection %s:' % group)
        if plain_bolts or plain_contacts:
            total += share(plain_bolts, plain_contacts, '')
    else:
        total = share(bolt_records, pair_dicts, '')
    return total


_MAX_FREQUENCY_FAILS = 5


def _store_converged_point(points, f_hz, x, n_y, H, residual):
    c0, cos, sin = unpack_coeffs(x, n_y, H)
    points.append({
        'f': float(f_hz),
        'c0': c0,
        'cos': cos,
        'sin': sin,
        'residual': float(residual),
        'converged': True,
    })


def _solve_note(info):
    '''How the harmonic balance reached its answer, for the log.'''
    parts = ['Newton iterations %d' % int(info.get('iterations', 0))]
    if info.get('start') not in (None, 'guess'):
        parts.append('found from the %s state' % info['start'])
    elif info.get('method') == 'rounded':
        parts.append('contact corner rounded, then sharpened in %d stages' % int(info.get('stages', 0)))
    return ', '.join(parts)


def _sweep_frequencies(freqs, level, K, M, C, F_pre, F_base, gap_op, H, y_pre, n_y):
    '''
    Solve the frequency list in order. The initial guess at the first
    frequency is the preload. After that, each converged frequency is the
    guess for the next one.

    If a frequency does not converge, try the midpoint between it and the
    last frequency that did. A converged midpoint is then the guess for
    another attempt at the frequency that failed. A target frequency is
    allowed 5 failed attempts. After that it is left out and the sweep
    moves on to the next target. Only converged frequencies are returned,
    with a note that lists the targets that were left out.
    '''
    points = []
    x_guess = None
    f_conv = None
    fails = {}
    skipped = []
    n_freq = len(freqs)
    G, g0, kn = gap_op

    def solve_at(f_hz):
        print('\t  Frequency %.6g Hz ...' % f_hz, flush=True)
        w = 2.0 * np.pi * float(f_hz)
        x, res, ok, n_closed, info = harmonic_balance_gaps(
            K, M, C, F_pre, level * F_base, w, G, g0, kn, H, y_pre, x0=x_guess)
        print('\t  Frequency %.6g Hz, residual %.3e, converged %s, closed pairs %d, %s.' % (
            f_hz, res, ok, n_closed, _solve_note(info)), flush=True)
        return x, res, ok

    for i_target, f_target in enumerate(freqs):
        f_target = float(f_target)
        goal = f_target
        chase_fails = 0
        print('\t  Target %d/%d, %.6g Hz.' % (i_target + 1, n_freq, f_target), flush=True)
        while True:
            x, res, ok = solve_at(goal)
            if ok:
                _store_converged_point(points, goal, x, n_y, H, res)
                x_guess = x
                f_conv = float(goal)
                if abs(goal - f_target) <= 1.0e-6 * max(1.0, abs(f_target)):
                    break
                print('\t  Midpoint %.6g Hz converged. Retrying %.6g Hz from that solution.' % (
                    goal, f_target), flush=True)
                goal = f_target
                continue
            key = round(float(goal), 6)
            fails[key] = fails.get(key, 0) + 1
            chase_fails += 1
            if f_conv is None:
                # Nothing has converged yet, so there is no midpoint to try.
                print('\t  No convergence at %.6g Hz and no earlier converged frequency. '
                      'Leaving it out and moving on.' % goal, flush=True)
                skipped.append(f_target)
                break
            if chase_fails >= _MAX_FREQUENCY_FAILS or fails[key] >= _MAX_FREQUENCY_FAILS:
                print('\t  %d failed attempts between %.6g Hz and %.6g Hz. '
                      'Leaving %.6g Hz out and moving on.' % (
                          chase_fails, f_conv, f_target, f_target), flush=True)
                skipped.append(f_target)
                break
            mid = 0.5 * (float(f_conv) + float(goal))
            print('\t  No convergence at %.6g Hz (failure %d of %d). '
                  'Trying the midpoint %.6g Hz, between %.6g Hz and %.6g Hz.' % (
                      goal, chase_fails, _MAX_FREQUENCY_FAILS, mid, f_conv, goal), flush=True)
            goal = mid
    note = None
    if skipped:
        note = ('%d of %d target frequencies did not converge and were left out: %s Hz. '
                '%d converged frequencies are stored.' % (
                    len(skipped), n_freq, ', '.join('%.6g' % f for f in skipped), len(points)))
        print('\n\tWARNING: ' + note, flush=True)
        print('\tConverged frequencies stored: %s' % (
            ', '.join('%.6g' % pt['f'] for pt in points) or '(none)'), flush=True)
    return points, note


def solve_joint(sol):
    '''Run the joint solution and store FRF arrays on sol.'''
    from solutions import biasedFrequencyGrid
    spec = sol.joint_spec
    mesh = sol.mesh
    sol.MPCs = {}
    sol.applyBoundaryConditions()

    base = spec.get('base')
    if not base:
        raise RuntimeError('JointHarmonic requires BASE, <nodeset>, <dof>, <acceleration>.')
    base_nodes = _nodeset(sol, base['nodeset'])
    base_comp = int(base['dof']) - 1
    if base_comp not in (0, 1, 2):
        raise RuntimeError('BASE dof must be 1, 2 or 3.')
    missing = []
    for node in base_nodes:
        gdof = _gdof(mesh, node, base_comp)
        if gdof is None:
            continue
        if gdof not in sol.fixedDOFs:
            missing.append(node)
    if missing:
        from boundaries import Displacement
        print('\tFixing BASE nodes that were not in a displacement boundary:', missing[:8])
        sol.boundaries['__joint_base__'] = Displacement(
            '__joint_base__', missing, 0.0, [base_comp + 1])
        sol.applyBoundaryConditions()

    free = [d for d in range(mesh.nDOFs) if d not in sol.fixedDOFs]
    free_set = set(free)

    se_reports = None
    if spec.get('superelements'):
        cb, se_reports = _reduce_superelements(sol, mesh, spec, free_set)
        print('\tAssembled superelements: %d boundary DOFs + %d fixed-interface modes.' % (
            cb['nb'], cb['nq']))
    else:
        retain_nodes = _nodeset(sol, spec['retain'])
        extra_nodes = list(retain_nodes)
        for bolt in spec.get('bolts', []):
            extra_nodes.extend(_nodeset(sol, bolt['a']))
            extra_nodes.extend(_nodeset(sol, bolt['b']))
        for contact in spec.get('contacts', []):
            extra_nodes.extend(_nodeset(sol, contact['a']))
            extra_nodes.extend(_nodeset(sol, contact['b']))

        boundary = []
        seen = set()
        for node in extra_nodes:
            for comp in range(3):
                gdof = _gdof(mesh, node, comp)
                if gdof is None or gdof not in free_set or gdof in seen:
                    continue
                seen.add(gdof)
                boundary.append(gdof)
        if not boundary:
            raise RuntimeError('RETAIN / BOLT / CONTACT produced no free boundary degrees of freedom.')

        print('\tCraig-Bampton reduction: %d free DOFs, %d boundary, %d modes requested...' % (
            len(free), len(boundary), int(spec.get('nmodes', 10))))
        cb = reduce_craig_bampton(
            mesh.K, mesh.M, free, boundary, int(spec.get('nmodes', 10)))
        if cb.get('mass_floor_dofs'):
            print('\tWARNING: %d interior DOFs had no mass and were given a tiny mass for the modes.' %
                  cb['mass_floor_dofs'])
        print('\tReduced model: %d boundary + %d modes.' % (cb['nb'], cb['nq']))

    b_index = {gdof: i for i, gdof in enumerate(cb['bset'])}
    coords = {nid: _coord(mesh, nid) for nid in mesh.nodes}

    tie_pairs = []
    bolt_records = []
    for bolt in spec.get('bolts', []):
        paired = pair_nodes(
            coords, _nodeset(sol, bolt['a']), _nodeset(sol, bolt['b']), bolt['tolerance'])
        preload_each = float(bolt.get('preload') or 0.0)
        print('\tBolt pairs: %d (tolerance %g, preload %g per pair).' % (
            len(paired), bolt['tolerance'], preload_each))
        for slave, master, dist in paired:
            shared = []
            for comp in range(3):
                gs = _gdof(mesh, slave, comp)
                gm = _gdof(mesh, master, comp)
                if gs in b_index and gm in b_index:
                    tie_pairs.append((b_index[gs], b_index[gm]))
                    shared.append(('X', 'Y', 'Z')[comp])
            bolt_records.append({
                'slave': slave, 'master': master, 'distance': dist,
                'shared': shared, 'preload': preload_each,
                'nodeset_a': bolt['a'], 'nodeset_b': bolt['b'],
                'group': bolt.get('group'),
            })
    L = _build_condensation(cb['nb'], cb['nq'], tie_pairs)
    n_y = L.shape[1]
    K = L.T.dot(cb['K']).dot(L)
    M = L.T.dot(cb['M']).dot(L)
    K = 0.5 * (K + K.T)
    M = 0.5 * (M + M.T)

    # Damping acts on the modes of the bolted assembly (gaps open), so the
    # resonances inside the sweep carry the requested damping ratio.
    C, open_hz, mode_zeta = _assembly_damping(K, M, L, cb, _zeta(sol))
    if len(mode_zeta) and float(mode_zeta.max() - mode_zeta.min()) > 1.0e-12:
        print('\tModal damping ratio %g to %g on the %d modes of the bolted assembly (gaps open), '
              'weighted by the strain energy in each superelement.' % (
                  float(mode_zeta.min()), float(mode_zeta.max()), n_y))
    else:
        print('\tModal damping ratio = %g on the %d modes of the bolted assembly (gaps open).' % (
            float(mode_zeta[0]) if len(mode_zeta) else _zeta(sol), n_y))
    print('\tBolted reduced frequencies (gaps open): ' + ', '.join(
        '%.1f' % f for f in open_hz[:6]) + ' Hz')
    n_free = int(np.sum(open_hz <= 1.0e-6 * max(float(open_hz.max()) if len(open_hz) else 0.0, 1.0e-30)))
    if n_free:
        print('\tWARNING: %d mode(s) at zero frequency with the gaps open. A part can move there without '
              'straining anything, for example a plate that rocks about a single line of bolt nodes. '
              'Only the contact pairs hold that motion, and it carries no damping.' % n_free)
    sol.joint_open_frequencies = [float(f) for f in open_hz[:12]]

    pair_dicts = []
    for contact in spec.get('contacts', []):
        paired = pair_nodes(
            coords, _nodeset(sol, contact['a']), _nodeset(sol, contact['b']),
            contact['tolerance'])
        print('\tContact pairs: %d, penalty %g.' % (len(paired), contact['penalty']))
        for slave, master, _dist in paired:
            normal = separation_normal(mesh, slave, master)
            gap0 = float(np.dot(_coord(mesh, master) - _coord(mesh, slave), normal))
            slave_dofs = [(c, g) for c, g in _active_dofs(mesh, slave) if g in b_index]
            master_dofs = [(c, g) for c, g in _active_dofs(mesh, master) if g in b_index]
            if not slave_dofs or not master_dofs:
                continue
            pair_dicts.append({
                'slave': slave,
                'master': master,
                'slave_dofs': slave_dofs,
                'master_dofs': master_dofs,
                'normal': normal,
                'gap0': gap0,
                'geometric_gap0': gap0,
                'penalty': float(contact['penalty']),
                'preload_force': 0.0,
                'group': contact.get('group'),
            })
    # A force applied to both ends of a tied bolt cancels. The clamp is
    # introduced as an initial interference in the contact pairs: at zero
    # displacement they are already compressed, the ties hold the bolt
    # nodes, and the contact force is the bolt tension's reaction.
    # Connections that carry a group id share preload only inside that
    # connection. Older decks have no group and still share across every pair.
    total_preload = _apply_bolt_preload(bolt_records, pair_dicts)
    contacts = ContactPairSet(pair_dicts, b_index, L, cb['nb'] + cb['nq'])
    sol.joint_report = {
        'superelements': se_reports or [],
        'bolts': bolt_records,
        'contacts': pair_dicts,
        'total_preload': total_preload,
    }

    def contact_fn(yvec):
        return contacts.force_and_tangent(yvec)

    # gap = g0 + G y for every pair. The harmonic balance works on these gaps.
    gap_op = contacts.gap_operator()
    if len(pair_dicts):
        try:
            import scipy.linalg
            G_all, _g0_all, kn_all = gap_op
            n_keep = min(6, n_y)
            ev = scipy.linalg.eigh(
                K + (G_all.T * kn_all[None, :]).dot(G_all), M,
                eigvals_only=True, subset_by_index=[0, n_keep - 1])
            closed_hz = [float(np.sqrt(max(v, 0.0)) / (2.0 * np.pi)) for v in ev]
            print('\tBolted reduced frequencies (every contact pair closed): ' + ', '.join(
                '%.1f' % f for f in closed_hz) + ' Hz')
            sol.joint_closed_frequencies = closed_hz
        except Exception as ee:
            print('\tWARNING: could not estimate the closed-contact frequencies (%s).' % ee)

    F_full = np.zeros(mesh.nDOFs)
    sol.assembleLoadVector()
    for d in range(mesh.nDOFs):
        F_full[d] = float(sol.F[d, 0]) if np.ndim(sol.F) == 2 else float(sol.F[d])
    F_pre = L.T.dot(project_force(cb, F_full))
    print('\tPreload Newton...')
    y_pre, pre_res, pre_ok, n_closed = newton_static(K, F_pre, contact_fn)
    print('\tPreload residual %.3e, closed pairs %d, converged %s.' % (
        pre_res, n_closed, pre_ok))
    if not pre_ok:
        print('\tWARNING: preload Newton did not meet the tolerance.')

    amp = float(base['acceleration'])
    F_inertia = np.zeros(mesh.nDOFs)
    for node in mesh.nodes:
        gdof = _gdof(mesh, node, base_comp)
        if gdof is None or gdof not in free_set:
            continue
        F_inertia[gdof] = -float(mesh.M[gdof]) * amp
    F_base = L.T.dot(project_force(cb, F_inertia))

    levels = [float(v) for v in spec.get('levels', [1.0])] or [1.0]
    freq = spec.get('frequency') or {'fmin': 1.0, 'fmax': 100.0, 'n': 20, 'bias': 3.0}
    fmin = float(freq['fmin'])
    fmax = float(freq['fmax'])
    if fmin <= 0.0:
        fmin = fmax / float(freq.get('n', 20) or 20)
        print('\tFREQUENCY fmin <= 0 replaced with %.6g Hz.' % fmin)
    grid = biasedFrequencyGrid(
        fmin, fmax, int(freq.get('n', 20)), float(freq.get('bias', 3.0)), [])
    freqs = grid[0]
    H = int(spec.get('harmonics', 5))
    print('\tHarmonic balance: H=%d, %d frequencies, levels %s.' % (H, len(freqs), levels))

    w0 = 2.0 * np.pi * float(freqs[0])
    print('\tNewmark check at %.6g Hz, level %g...' % (freqs[0], levels[0]))
    G_op, g0_op, kn_op = gap_op
    x_check, res_check, ok_check, _closed, _info = harmonic_balance_gaps(
        K, M, C, F_pre, levels[0] * F_base, w0, G_op, g0_op, kn_op, H, y_pre)
    # Time integration starts on the harmonic-balance orbit (displacement
    # and velocity at t = 0) and runs on from there. If the orbit is a
    # steady state of the equations of motion, the last cycle repeats it.
    c0_h, cos_h, sin_h = unpack_coeffs(x_check, n_y, H)
    y_start = c0_h.copy()
    v_start = np.zeros(n_y)
    for k in range(H):
        y_start += cos_h[k]
        v_start += (k + 1) * w0 * sin_h[k]
    cycles = 40 if n_y <= 400 else 10
    steps = 128 if n_y <= 400 else 64
    # gamma = 0.6 damps the ringing of the penalty springs at each closure,
    # which the time step cannot resolve and which otherwise grows.
    hist = newmark_periodic_gaps(
        K, M, C, F_pre, levels[0] * F_base, w0, G_op, g0_op, kn_op, y_start, v_start,
        n_cycles=cycles, steps_per_cycle=steps, gamma=0.6)
    _c0_n, cos_n, sin_n = dft_blocks(hist, H)
    # Harmonic 1 on the physical (boundary) degrees of freedom.
    n_phys = max(1, n_y - int(cb['nq']))
    rel = 0.0
    if H:
        hbm_amp = np.concatenate([cos_h[0][:n_phys], sin_h[0][:n_phys]])
        nm_amp = np.concatenate([cos_n[0][:n_phys], sin_n[0][:n_phys]])
        denom = max(float(np.linalg.norm(hbm_amp)), float(np.linalg.norm(nm_amp)), 1e-16)
        rel = float(np.linalg.norm(hbm_amp - nm_amp)) / denom
    sol.newmark_check = {
        'frequency': float(freqs[0]),
        'level': float(levels[0]),
        'hbm_residual': float(res_check),
        'hbm_converged': bool(ok_check),
        'relative_error': float(rel),
    }
    print('\tNEWMARK_CHECK rel_err=%.4e  hbm_residual=%.3e  converged=%s' % (
        rel, res_check, ok_check))

    sweeps = []
    notes = []
    for level in levels:
        print('\tLevel %g ...' % level, flush=True)
        points, note = _sweep_frequencies(
            freqs, float(level), K, M, C, F_pre, F_base, gap_op, H, y_pre, n_y)
        sweeps.append({'level': float(level), 'points': points})
        if note:
            notes.append('Level %g: %s' % (level, note) if len(levels) > 1 else note)
    stop_note = ' '.join(notes) if notes else None

    sol.cb = cb
    sol.L = L
    sol.joint_levels = levels
    sol.joint_sweeps = sweeps
    sol.joint_sweep_note = stop_note
    sol.H = H
    sol.f = np.zeros(0)
    sol.level_results = []
    sol.level_cycles = []
    for sweep in sweeps:
        if not sweep.get('points'):
            sol.level_results.append({
                'level': float(sweep['level']),
                'f': np.zeros(0),
                'displacement': {},
                'velocity': {},
                'acceleration': {},
            })
            sol.level_cycles.append({'level': float(sweep['level']), 'cycles': []})
            continue
        sol.f = np.asarray([pt['f'] for pt in sweep['points']], dtype=float)
        _store_curves(sol, sweep, H, base_comp, amp * float(sweep['level']))
        _store_resonance_cycles(sol, sweep, H)
        sol.level_results.append({
            'level': float(sweep['level']),
            'f': np.array(sol.f, copy=True),
            'displacement': sol.displacement,
            'velocity': sol.velocity,
            'acceleration': sol.acceleration,
            'stress': getattr(sol, 'stress', {}) or {},
            'strain': getattr(sol, 'strain', {}) or {},
        })
        sol.level_cycles.append({
            'level': float(sweep['level']),
            'cycles': list(sol.resonance_cycles or []),
        })
    n_conv = sum(len(group['cycles']) for group in sol.level_cycles)
    if n_conv:
        print('\tJointHarmonic finished. Harmonic 1 is stored for every level (%d frequency cycles).' % n_conv)
    else:
        print('\tJointHarmonic finished with no converged frequencies.')


def _response_curve(sol, points):
    '''Largest harmonic-1 displacement at each frequency.'''
    n = len(points)
    curve = np.zeros(n)
    disp = getattr(sol, 'displacement', None) or {}
    for node, comps in disp.items():
        if node == 0 or not isinstance(comps, dict):
            continue
        for parts in comps.values():
            mag = parts.get('MAGN') if isinstance(parts, dict) else None
            if mag is None:
                continue
            values = np.abs(np.asarray(mag, dtype=float)).reshape(-1)
            if values.size != n:
                continue
            curve = np.maximum(curve, values)
    return curve


def _store_resonance_cycles(sol, sweep, H, n_samples=32):
    '''One animation cycle at every frequency of this level.'''
    mesh = sol.mesh
    surfaces = getattr(mesh, 'superelement_surfaces', None) or []
    nodes = []
    seen = set()
    for surf in surfaces:
        for nid in surf.get('nodes', []):
            if nid not in seen and nid in mesh.nodes:
                seen.add(nid)
                nodes.append(int(nid))
    for pair in (getattr(sol, 'joint_report', None) or {}).get('contacts') or []:
        for nid, _weight in pair.get('masters') or []:
            if nid not in seen and nid in mesh.nodes:
                seen.add(nid)
                nodes.append(int(nid))
        slave = pair.get('slave')
        if slave not in seen and slave in mesh.nodes:
            seen.add(slave)
            nodes.append(int(slave))
    points = sweep.get('points') or []
    if not nodes or not points:
        return
    coords = np.zeros((len(nodes), 3), dtype=np.float32)
    for i, nid in enumerate(nodes):
        node = mesh.nodes[nid]
        coords[i, 0] = float(node.coord[0][0])
        coords[i, 1] = float(node.coord[1][0])
        coords[i, 2] = float(node.coord[2][0])
    contacts = []
    for pair in (getattr(sol, 'joint_report', None) or {}).get('contacts') or []:
        masters = pair.get('masters')
        if masters:
            contacts.append({
                'slave': int(pair['slave']),
                'masters': [(int(nid), float(weight)) for nid, weight in masters],
            })
        else:
            contacts.append((int(pair['slave']), int(pair['master'])))
    cycles = []
    for pt in points:
        cycles.append(_cycle_at_frequency(
            sol, sweep, H, pt, nodes, n_samples, coords, contacts))
    curve = _response_curve(sol, points)
    best = int(np.argmax(curve)) if len(curve) else 0
    sol.resonance_cycles = cycles
    mesh.resonance_cycles = cycles
    sol.resonance_cycle = cycles[best]
    mesh.resonance_cycle = cycles[best]
    print('\tFrequency cycles: %s, %d frequencies, %d samples, %d external nodes.' % (
        levelLabel(sweep.get('level', 1.0)), len(cycles), n_samples, len(nodes)))


def _cycle_at_frequency(sol, sweep, H, pt, nodes, n_samples=32, coords=None, contacts=None):
    '''One period of the exterior nodes at a single sweep frequency.'''
    mesh = sol.mesh
    nodes = [int(nid) for nid in nodes]
    n_nodes = len(nodes)
    samples = np.zeros((n_samples, n_nodes, 3), dtype=np.float32)
    peak_index = 0
    peak_mag = -1.0
    gdofs = []
    for nid in nodes:
        slots = []
        for comp in range(3):
            gdof = _gdof(mesh, nid, comp)
            slots.append(None if gdof is None else int(gdof))
        gdofs.append(slots)
    for s in range(n_samples):
        theta = 2.0 * np.pi * s / float(n_samples)
        y = np.array(pt['c0'], dtype=float, copy=True)
        for k in range(min(H, len(pt['cos']))):
            ang = (k + 1) * theta
            y = y + pt['cos'][k] * np.cos(ang) + pt['sin'][k] * np.sin(ang)
        u = _y_to_global(sol, y)
        sample = samples[s]
        sample_peak = 0.0
        for i, slots in enumerate(gdofs):
            for comp, gdof in enumerate(slots):
                if gdof is not None:
                    sample[i, comp] = u[gdof]
            mag = float(sample[i, 0] ** 2 + sample[i, 1] ** 2 + sample[i, 2] ** 2)
            if mag > sample_peak:
                sample_peak = mag
        if sample_peak > peak_mag:
            peak_mag = sample_peak
            peak_index = s
    if coords is None:
        coords = np.zeros((n_nodes, 3), dtype=np.float32)
        for i, nid in enumerate(nodes):
            node = mesh.nodes[nid]
            coords[i, 0] = float(node.coord[0][0])
            coords[i, 1] = float(node.coord[1][0])
            coords[i, 2] = float(node.coord[2][0])
    if contacts is None:
        contacts = []
    cycle = {
        'frequency': float(pt['f']),
        'level': float(sweep.get('level', 1.0)),
        'n_samples': n_samples,
        'peak_index': peak_index,
        'nodes': np.asarray(nodes, dtype=np.int32),
        'coords': coords,
        'samples': samples,
        'contacts': contacts,
    }
    return cycle


def _y_to_global(sol, y):
    z = sol.L.dot(np.asarray(y, dtype=float).reshape(-1))
    return expand_displacement(sol.cb, z, sol.mesh.nDOFs, sol.fixedDOFs)


def _store_curves(sol, sweep, H, base_comp, base_amp):
    '''Fundamental (harmonic 1) complex FRF of one level, for the viewer.'''
    mesh = sol.mesh
    nodes = set()
    for result in ('displacement', 'velocity', 'acceleration'):
        if result in sol.results and isinstance(sol.results[result], dict):
            for kind in ('plot', 'text'):
                ns = sol.results[result].get(kind)
                if ns in sol.nodesets:
                    nodes.update(sol.nodesets[ns])
    if not nodes:
        nodes.update(list(mesh.nodes.keys())[:8])
    n_f = len(sweep['points'])
    sol.displacement = {}
    sol.velocity = {}
    sol.acceleration = {}
    sol.acceleration[0] = {}
    base_series = np.full(n_f, float(base_amp), dtype=complex)
    sol.acceleration[0][NODE_DOF_NAMES[base_comp]] = complexParts(base_series)

    for node in nodes:
        sol.displacement[node] = {}
        sol.velocity[node] = {}
        sol.acceleration[node] = {}
        for comp in range(3):
            gdof = _gdof(mesh, node, comp)
            if gdof is None:
                continue
            u = np.zeros(n_f, dtype=complex)
            v = np.zeros(n_f, dtype=complex)
            a = np.zeros(n_f, dtype=complex)
            for i, pt in enumerate(sweep['points']):
                if H < 1:
                    break
                uc = _y_to_global(sol, pt['cos'][0])[gdof]
                us = _y_to_global(sol, pt['sin'][0])[gdof]
                u[i] = complex(uc, -us)
                w = 2.0 * np.pi * pt['f']
                v[i] = 1j * w * u[i]
                a[i] = -(w ** 2) * u[i]
                if comp == base_comp:
                    # Shaker accelerometer reads absolute acceleration.
                    a[i] = a[i] + float(base_amp)
            name = NODE_DOF_NAMES[comp]
            sol.displacement[node][name] = complexParts(u)
            sol.velocity[node][name] = complexParts(v)
            sol.acceleration[node][name] = complexParts(a)
    _store_stress_curves(sol, sweep, H)
    _store_peak_field(sol, sweep, H)


def _store_stress_curves(sol, sweep, H):
    if 'stress' not in sol.results and 'strain' not in sol.results:
        sol.stress = {}
        sol.strain = {}
        return
    elements = set()
    for result in ('stress', 'strain'):
        if result not in sol.results or not isinstance(sol.results[result], dict):
            continue
        for kind in ('plot', 'text'):
            es = sol.results[result].get(kind)
            if es in sol.elementsets:
                elements.update(sol.elementsets[es])
    sol.stress = {}
    if not elements or H < 1:
        return
    n_f = len(sweep['points'])
    for eid in elements:
        elm = sol.mesh.elements[eid]
        keys = fieldKeysForElementType(elm.type, 'stress')
        acc = {k: np.zeros(n_f, dtype=complex) for k in keys}
        for i, pt in enumerate(sweep['points']):
            uc = _y_to_global(sol, pt['cos'][0])
            usv = _y_to_global(sol, pt['sin'][0])
            sc = _stress_sample(sol, eid, uc)
            ss = _stress_sample(sol, eid, usv)
            for k in keys:
                acc[k][i] = complex(sc.get(k, 0.0) or 0.0, -(ss.get(k, 0.0) or 0.0))
        sol.stress[eid] = {k: complexParts(acc[k]) for k in keys}


def _stress_sample(sol, eid, u):
    elm = sol.mesh.elements[eid]
    tag = sol.name + '_frf'
    try:
        elm.calcStrain(_element_displacement(sol.mesh, eid, u), False, True, tag)
        enrichElementFieldResults(elm, tag)
        nodal = elm.solutions[tag]['stress']['nodal']
        keys = fieldKeysForElementType(elm.type, 'stress')
        return extremeNodalFieldValues(nodal, keys)
    except Exception:
        return {}


def _store_peak_field(sol, sweep, H):
    '''Real displacement (and stress, if requested) at the cosine peak of harmonic 1.'''
    if not sweep['points'] or H < 1:
        return
    best_i = 0
    best_val = -1.0
    if getattr(sol, 'displacement', None):
        node = next(iter(k for k in sol.displacement if k != 0), None)
        if node is not None:
            dof = next(iter(sol.displacement[node]))
            mag = sol.displacement[node][dof].get('MAGN')
            if mag is not None and len(mag):
                best_i = int(np.argmax(np.abs(mag)))
                best_val = float(np.abs(mag[best_i]))
    pt = sweep['points'][best_i]
    y = pt['c0'] + pt['cos'][0]
    sol.u = _y_to_global(sol, y)
    for node in sol.mesh.nodes:
        if sol.name not in sol.mesh.nodes[node].solutions:
            sol.mesh.nodes[node].solutions[sol.name] = {}
        disp = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
        slot = 0
        nd = sol.mesh.nodes[node]
        for comp in range(6):
            if nd.NFS[comp] == 1:
                disp[comp] = float(sol.u[sol.mesh.NFMT[node] + slot])
                slot += 1
        disp[6] = float(np.sqrt(disp[0] ** 2 + disp[1] ** 2 + disp[2] ** 2))
        sol.mesh.nodes[node].solutions[sol.name]['displacement'] = disp
    if 'stress' in sol.results or 'strain' in sol.results:
        try:
            sol.calcElementStrains()
        except Exception as ee:
            print('\tWARNING: stress recovery failed: %s' % ee)
    sol.peak_frequency = float(pt['f'])
    sol.peak_magnitude = best_val

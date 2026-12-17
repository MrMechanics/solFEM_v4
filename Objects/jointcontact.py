#
#	jointcontact.py
#  -----------------
#
#	Frictionless node-to-node penalty contact for a Craig-Bampton model.
#	The normal points out of the slave body, toward the master.
#	gap > 0 is separation. A negative gap is penetration.
#


import numpy as np


def pair_nodes(coords, set_a, set_b, tolerance):
    '''
    Pair each node in set_a with the nearest unused node in set_b
    within tolerance. coords maps node id -> length-3 array.
    Returns a list of (slave, master, distance).
    '''
    pairs = []
    used = set()
    tol = float(tolerance)
    for n1 in set_a:
        c1 = coords[n1]
        best = None
        best_d = tol
        for n2 in set_b:
            if n2 in used or n2 == n1:
                continue
            d = float(np.linalg.norm(c1 - coords[n2]))
            if d <= best_d:
                best = n2
                best_d = d
        if best is not None:
            pairs.append((n1, best, best_d))
            used.add(best)
    return pairs


# Corner / mid-side node indices of each solid face. Used only to find
# free faces for contact normals.
_SOLID_FACES = {
    'TRI3N': ((0, 1, 2),),
    'SHELL3N': ((0, 1, 2),),
    'QUAD4N': ((0, 1, 2, 3),),
    'SHELL4N': ((0, 1, 2, 3),),
    'TET4N': ((0, 1, 2), (0, 3, 1), (1, 3, 2), (0, 2, 3)),
    'TET10N': (
        (0, 1, 2, 4, 5, 6), (0, 3, 1, 7, 8, 4),
        (1, 3, 2, 8, 9, 5), (0, 2, 3, 6, 9, 7),
    ),
    'HEX8N': (
        (0, 1, 2, 3), (4, 5, 6, 7),
        (0, 1, 5, 4), (1, 2, 6, 5),
        (2, 3, 7, 6), (3, 0, 4, 7),
    ),
    'HEX20N': (
        (0, 1, 2, 3, 8, 9, 10, 11), (4, 5, 6, 7, 12, 13, 14, 15),
        (0, 1, 5, 4, 8, 17, 12, 16), (1, 2, 6, 5, 9, 18, 13, 17),
        (2, 3, 7, 6, 10, 19, 14, 18), (3, 0, 4, 7, 11, 16, 15, 19),
    ),
}


def _node_xyz(mesh, node_id):
    node = mesh.nodes[node_id]
    return np.array([node.coord[0][0], node.coord[1][0], node.coord[2][0]], dtype=float)


def _body_centroid(mesh, node_id):
    acc = np.zeros(3)
    hits = 0
    for elm in mesh.elements.values():
        ids = [nd.number for nd in elm.nodes]
        if node_id not in ids:
            continue
        c = np.zeros(3)
        for nd in elm.nodes:
            c[0] += nd.coord[0][0]
            c[1] += nd.coord[1][0]
            c[2] += nd.coord[2][0]
        c /= float(len(elm.nodes))
        acc += c
        hits += 1
    if hits == 0:
        return _node_xyz(mesh, node_id)
    return acc / float(hits)


def _face_normal(pts, element_centroid):
    '''Unit outward normal of a face (right-hand from first three corners).'''
    if len(pts) < 3:
        return None
    n = np.cross(pts[1] - pts[0], pts[2] - pts[0])
    nrm = float(np.linalg.norm(n))
    if nrm < 1e-14:
        return None
    n = n / nrm
    centre = np.mean(pts, axis=0)
    if np.dot(n, centre - element_centroid) < 0.0:
        n = -n
    return n


def _free_face_normals(mesh):
    '''
    node_id -> list of unit outward normals of free faces that touch the node.
    Built once and cached on the mesh.
    '''
    cached = getattr(mesh, '_joint_free_face_normals', None)
    if cached is not None:
        return cached

    # Count every solid face by its node set. Faces with count 1 are free.
    face_hits = {}
    for elm in mesh.elements.values():
        faces = _SOLID_FACES.get(getattr(elm, 'type', ''), ())
        if not faces:
            continue
        nodes = list(elm.nodes)
        for face in faces:
            if max(face) >= len(nodes):
                continue
            key = frozenset(nodes[i].number for i in face)
            face_hits[key] = face_hits.get(key, 0) + 1

    normals = {}
    for elm in mesh.elements.values():
        faces = _SOLID_FACES.get(getattr(elm, 'type', ''), ())
        if not faces:
            continue
        nodes = list(elm.nodes)
        ecent = np.zeros(3)
        for nd in nodes:
            ecent += _node_xyz(mesh, nd.number)
        ecent /= float(len(nodes))
        for face in faces:
            if max(face) >= len(nodes):
                continue
            ids = [nodes[i].number for i in face]
            if face_hits.get(frozenset(ids), 0) != 1:
                continue
            pts = [_node_xyz(mesh, nid) for nid in ids]
            n = _face_normal(pts[:3], ecent)
            if n is None:
                continue
            for nid in ids:
                normals.setdefault(nid, []).append(n)

    # Collapse near-duplicate directions at a node.
    collapsed = {}
    for nid, dirs in normals.items():
        kept = []
        for n in dirs:
            if all(float(np.dot(n, k)) < 0.999 for k in kept):
                kept.append(n)
        collapsed[nid] = kept
    mesh._joint_free_face_normals = collapsed
    return collapsed


def separation_normal(mesh, node_id, master_id=None):
    '''
    Direction out of the slave body, toward the master.

    Prefers the free-face normal at the slave that best points toward the
    master. That keeps flange contact along the face even at edge and
    corner nodes, where a body-centroid direction would tilt into the
    side face.
    '''
    if master_id is not None:
        direction = _node_xyz(mesh, master_id) - _node_xyz(mesh, node_id)
    else:
        direction = _node_xyz(mesh, node_id) - _body_centroid(mesh, node_id)
    nrm = float(np.linalg.norm(direction))
    if nrm > 1e-10:
        direction = direction / nrm
    else:
        direction = np.array([0.0, 1.0, 0.0])

    free = _free_face_normals(mesh).get(node_id, [])
    if free:
        best = max(free, key=lambda n: float(np.dot(n, direction)))
        if float(np.dot(best, direction)) > 0.1:
            return best.copy()

    # No usable free face: fall back to the geometric / centroid direction.
    if master_id is not None:
        direction = _body_centroid(mesh, master_id) - _body_centroid(mesh, node_id)
        nrm = float(np.linalg.norm(direction))
        if nrm > 1e-10:
            return direction / nrm
    return direction


class ContactPairSet(object):
    '''
    Node-to-node unilateral pairs acting on the boundary block of a
    reduced vector z = [u_b; q], then condensed by L (z = L y).
    '''

    def __init__(self, pairs, b_index, L, n_z, penalty_scale=1.0):
        '''
        pairs: list of dicts with keys
            slave_dofs, master_dofs  - list of (component, global_dof)
            normal (3,), gap0, penalty
        b_index: global DOF -> column in the boundary block of z
        L: (n_z, n_y) condensation, z = L y
        '''
        self.pairs = list(pairs)
        self.b_index = b_index
        self.L = np.asarray(L, dtype=float)
        self.n_z = int(n_z)
        self.penalty_scale = float(penalty_scale)

    def _scatter(self, y):
        '''Boundary displacement indexed by global DOF, and z = L y.'''
        z = self.L.dot(np.asarray(y, dtype=float).reshape(-1))
        return z

    def force_and_tangent(self, y):
        '''
        Contact contribution Fc and tangent Kt in the condensed
        coordinate y. Residual uses K y + Fc - Fext.
        Open pairs contribute nothing.
        '''
        y = np.asarray(y, dtype=float).reshape(-1)
        z = self._scatter(y)
        n_z = self.n_z
        Fz = np.zeros(n_z)
        Kz = np.zeros((n_z, n_z))
        n_closed = 0
        for pair in self.pairs:
            gap, Fc_s, Fc_m, Kt = _pair_state(pair, z, self.b_index, self.penalty_scale)
            if gap >= 0.0:
                continue
            n_closed += 1
            _add_pair_force(Fz, pair, Fc_s, Fc_m, self.b_index)
            _add_pair_tangent(Kz, pair, Kt, self.b_index)
        Fy = self.L.T.dot(Fz)
        Ky = self.L.T.dot(Kz).dot(self.L)
        return Fy, Ky, n_closed

    def gap_operator(self):
        '''
        G, g0, kn with gap = g0 + G y for every pair (one row per pair)
        and kn the penalty of each pair. The contact force in the
        residual is -G^T (kn * max(-gap, 0)).
        '''
        n_pairs = len(self.pairs)
        Gz = np.zeros((n_pairs, self.n_z))
        g0 = np.zeros(n_pairs)
        kn = np.zeros(n_pairs)
        for i, pair in enumerate(self.pairs):
            normal = pair['normal']
            for comp, gdof in pair['slave_dofs']:
                Gz[i, self.b_index[gdof]] -= normal[comp]
            for comp, gdof in pair['master_dofs']:
                Gz[i, self.b_index[gdof]] += normal[comp]
            g0[i] = float(pair['gap0'])
            kn[i] = float(pair['penalty']) * self.penalty_scale
        return Gz.dot(self.L), g0, kn

    def gaps(self, y):
        z = self._scatter(y)
        out = []
        for pair in self.pairs:
            gap = _gap(pair, z, self.b_index)
            out.append(gap)
        return out


def _gap(pair, z, b_index):
    n = pair['normal']
    us = _disp(pair['slave_dofs'], z, b_index)
    um = _disp(pair['master_dofs'], z, b_index)
    return float(pair['gap0'] + np.dot(um - us, n))


def _pair_state(pair, z, b_index, scale):
    n = pair['normal']
    gap = _gap(pair, z, b_index)
    kn = float(pair['penalty']) * float(scale)
    if gap >= 0.0:
        return gap, None, None, None
    # Fc_s = -kn * gap * n   (see module note: residual K y + Fc - Fext)
    Fc_s = -kn * gap * n
    Fc_m = -Fc_s
    # d Fc_s / d us = kn n n^T, d Fc_s / d um = -kn n n^T
    nn = kn * np.outer(n, n)
    Kt = nn
    return gap, Fc_s, Fc_m, Kt


def _disp(dof_list, z, b_index):
    u = np.zeros(3)
    for comp, gdof in dof_list:
        u[comp] = z[b_index[gdof]]
    return u


def _add_pair_force(Fz, pair, Fc_s, Fc_m, b_index):
    for comp, gdof in pair['slave_dofs']:
        Fz[b_index[gdof]] += Fc_s[comp]
    for comp, gdof in pair['master_dofs']:
        Fz[b_index[gdof]] += Fc_m[comp]


def _add_pair_tangent(Kz, pair, nn, b_index):
    slave = pair['slave_dofs']
    master = pair['master_dofs']
    for cs, gs in slave:
        is_ = b_index[gs]
        for ct, gt in slave:
            Kz[is_, b_index[gt]] += nn[cs, ct]
        for ct, gt in master:
            Kz[is_, b_index[gt]] += -nn[cs, ct]
    for cs, gs in master:
        is_ = b_index[gs]
        for ct, gt in slave:
            Kz[is_, b_index[gt]] += -nn[cs, ct]
        for ct, gt in master:
            Kz[is_, b_index[gt]] += nn[cs, ct]

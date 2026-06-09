# -*- coding: utf-8 -*-
"""
Geometry–mesh association for Gmsh-based volume meshing.

Stable geometry IDs
-------------------
Each :class:`Face` gets ``stable_id`` = ``'{part_name}:F{import_index}'`` at import.
These ids are stable across remeshing **as long as the same STEP file and import
order are used**. Re-importing a different file invalidates geometry-based BCs.

Geometry conditions
-------------------
Loads/constraints are stored on ``part.face_conditions`` / ``part.edge_conditions``
(keyed by face/edge ``number``). After each volume mesh, call
``build_nodesets_from_geometry(part)`` to refresh ``part.nodesets`` from Gmsh
physical groups (preferred) or surface node sets.
"""

import re
import numpy as np


def _g():
    """Return the Gmsh module (lazy-loaded by gmsh_mesher)."""
    from gmsh_mesher import _get_gmsh
    return _get_gmsh()

_GMSH_TRI3 = 2
_GMSH_TRI6 = 9


def assign_stable_geometry_ids(part):
    """
    Assign ``stable_id`` on faces and edges (and record ``geometry_id`` = import index).
    Call after geometry import; safe to call again (ids are deterministic).
    """
    slug = re.sub(r'[^\w\-]+', '_', (part.name or 'part').strip()) or 'part'
    part.geometry_id_scheme = 'part_name:F|face_number'
    for fid, face in part.faces.items():
        face.geometry_id = int(fid)
        face.stable_id = '%s:F%d' % (slug, int(fid))
        if not getattr(face, 'gmsh_surface_tag', None):
            face.gmsh_surface_tag = None
        if not getattr(face, 'gmsh_physical_group', None):
            face.gmsh_physical_group = None
    for eid, edge in part.edges.items():
        edge.geometry_id = int(eid)
        edge.stable_id = '%s:E%d' % (slug, int(eid))


def _face_descriptor(face):
    """Centroid and unit normal from visualization mesh or edge points."""
    gm = getattr(face, 'g_mesh', None) or {}
    nodes = gm.get('nodes') or {}
    elems = gm.get('elements') or {}
    if len(nodes) >= 3 and len(elems) >= 1:
        pts = np.array([nodes[k] for k in nodes], dtype=np.float64)
        centroid = np.mean(pts, axis=0)
        e0 = list(elems.values())[0]
        p1 = np.array(nodes[e0[0]], dtype=np.float64)
        p2 = np.array(nodes[e0[1]], dtype=np.float64)
        p3 = np.array(nodes[e0[2]], dtype=np.float64)
        n = np.cross(p2 - p1, p3 - p1)
        ln = np.linalg.norm(n)
        normal = n / ln if ln > 1e-16 else np.array([0.0, 0.0, 1.0])
        area = 0.5 * ln
        return centroid, normal, float(area)
    if getattr(face, 'centroid_np', None) is not None:
        c = np.asarray(face.centroid_np, dtype=np.float64)
        return c, np.array([0.0, 0.0, 1.0]), 0.0
    if getattr(face, 'points', None) is not None and len(face.points) > 0:
        pts = np.asarray(face.points, dtype=np.float64)
        return np.mean(pts, axis=0), np.array([0.0, 0.0, 1.0]), 0.0
    return np.zeros(3), np.array([0.0, 0.0, 1.0]), 0.0


def _gmsh_surface_descriptor(dim, tag):
    g = _g()
    xmin, ymin, zmin, xmax, ymax, zmax = g.model.occ.getBoundingBox(dim, tag)
    centroid = np.array([
        0.5 * (xmin + xmax),
        0.5 * (ymin + ymax),
        0.5 * (zmin + zmax),
    ], dtype=np.float64)
    try:
        area = float(g.model.occ.getMass(dim, tag))
    except Exception:
        area = 0.0
    # Approximate normal from smallest bbox axis (fallback)
    extents = np.array([xmax - xmin, ymax - ymin, zmax - zmin])
    axis = int(np.argmin(extents))
    normal = np.zeros(3)
    normal[axis] = 1.0
    return centroid, normal, area


def match_gmsh_surfaces_to_faces(part, volume_dimtag):
    """
    Match Gmsh boundary surfaces to application faces; create physical groups.

    Sets ``face.gmsh_surface_tag``, ``face.gmsh_physical_group``, and
    ``part.gmsh_face_map`` (surface tag -> face id).
    """
    g = _g()
    vol_dim, vol_tag = volume_dimtag
    # combined=False returns (dim, tag) for bounding faces (surfaces), not corner vertices.
    boundary = g.model.getBoundary(
        [(vol_dim, vol_tag)], combined=False, oriented=False, recursive=False
    )

    surf_tags = []
    for ent in boundary:
        if len(ent) >= 2 and int(ent[0]) == 2:
            surf_tags.append(int(ent[1]))

    surf_tags = list(dict.fromkeys(surf_tags))
    if not surf_tags:
        return {}

    app_faces = list(part.faces.values())
    if not app_faces:
        return {}

    n_app = len(app_faces)
    n_gmsh = len(surf_tags)
    cost = np.full((n_app, n_gmsh), 1e30, dtype=np.float64)

    app_data = [_face_descriptor(f) for f in app_faces]
    gmsh_data = [_gmsh_surface_descriptor(2, t) for t in surf_tags]

    diag = 1.0
    scope = getattr(part, 'view_scope', None)
    if scope:
        diag = float(np.linalg.norm(np.array(scope['max']) - np.array(scope['min'])))
    diag = max(diag, 1e-6)

    for i, (c_app, n_vec, a_app) in enumerate(app_data):
        for j, (c_g, n_g, a_g) in enumerate(gmsh_data):
            dist = float(np.linalg.norm(c_app - c_g))
            norm_pen = 0.15 * diag * (1.0 - abs(float(np.dot(n_vec, n_g))))
            area_pen = 0.0
            if a_app > 1e-12 and a_g > 1e-12:
                area_pen = 0.1 * diag * abs(np.log(max(a_app, 1e-12) / max(a_g, 1e-12)))
            cost[i, j] = dist + norm_pen + area_pen

    used_gmsh = set()
    mapping = {}
    part.gmsh_face_map = {}

    for _ in range(min(n_app, n_gmsh)):
        i, j = np.unravel_index(np.argmin(cost), cost.shape)
        if cost[i, j] >= 1e29:
            break
        if j in used_gmsh:
            cost[i, j] = 1e30
            continue
        used_gmsh.add(j)
        face = app_faces[i]
        stag = surf_tags[j]
        pg = 1000 + int(face.geometry_id)
        g.model.addPhysicalGroup(2, [stag], tag=pg)
        name = getattr(face, 'stable_id', None) or ('face_%d' % face.number)
        g.model.setPhysicalName(2, pg, name)
        face.gmsh_surface_tag = stag
        face.gmsh_physical_group = pg
        mapping[face.number] = stag
        part.gmsh_face_map[stag] = face.number
        cost[i, :] = 1e30
        cost[:, j] = 1e30

    return mapping


def _gmsh_all_node_coords():
    tags, coords, _ = _g().model.mesh.getNodes()
    coords = np.asarray(coords, dtype=np.float64).reshape(-1, 3)
    return {int(t): [float(c[0]), float(c[1]), float(c[2])] for t, c in zip(tags, coords)}


def populate_face_surface_meshes_from_gmsh(part, element_order=1):
    """
    Fill ``face.mesh`` with 2D triangles from the current Gmsh mesh on each surface.
    """
    tri_type = _GMSH_TRI6 if element_order >= 2 else _GMSH_TRI3
    n_per = 6 if tri_type == _GMSH_TRI6 else 3
    tag_to_coord = _gmsh_all_node_coords()

    for face in part.faces.values():
        face.mesh = {'nodes': {}, 'elements': {}}
        stag = getattr(face, 'gmsh_surface_tag', None)
        if stag is None:
            continue

        try:
            types, _etags, node_tags_flat = _g().model.mesh.getElements(2, stag)
        except Exception:
            continue

        elem_id = 1
        for etype, nflat in zip(types, node_tags_flat):
            if int(etype) != tri_type:
                continue
            nflat = np.asarray(nflat, dtype=np.int64).reshape(-1, n_per)
            for row in nflat:
                tags = [int(row[k]) for k in range(n_per)]
                corners = tags[:3]
                for nt in tags:
                    if nt not in face.mesh['nodes']:
                        if nt in tag_to_coord:
                            face.mesh['nodes'][nt] = tag_to_coord[nt]
                        elif part.mesh and nt in part.mesh.nodes:
                            nd = part.mesh.nodes[nt]
                            face.mesh['nodes'][nt] = [
                                float(nd.coord[0]),
                                float(nd.coord[1]),
                                float(nd.coord[2]),
                            ]
                if all(c in face.mesh['nodes'] for c in corners):
                    face.mesh['elements'][elem_id] = tuple(tags)
                    elem_id += 1


def nodes_on_face(part, face):
    """
    Volume-mesh node ids on the exterior of ``face``.

    Unions Gmsh surface nodes (``face.mesh``) with nodes on volume boundary
    triangles attributed to this face (CAD tessellation / centroid filter).
    Pairing for TouchLock happens later in the solver, not here.
    """
    from_fm = _nodes_on_face_from_face_mesh(part, face)
    if not part.mesh or not part.mesh.nodes:
        return from_fm
    projected = _nodes_on_face_projection(part, face, allow_nearest_fallback=True)
    merged = sorted(set(from_fm) | set(projected))
    return merged if merged else from_fm


def nodes_on_face_strict(part, face):
    """
    Face-node extraction for TouchLock and similar constraints.

    **Guarantee:** only nodes that belong to the Gmsh surface associated
    with this CAD face are returned. We deliberately *do not* pull in extra
    volume-boundary nodes by projection, to avoid ever grabbing adjacent
    faces that happen to be within the tolerance distance.
    """
    from_fm = _nodes_on_face_from_face_mesh(part, face)
    return from_fm


def _nodes_on_face_from_face_mesh(part, face):
    fm = getattr(face, 'mesh', None) or {}
    nodes = set(int(nt) for nt in (fm.get('nodes') or {}))
    for tri in fm.get('elements', {}).values():
        for nt in tri:
            nodes.add(int(nt))
    return sorted(nodes)


def _volume_boundary_triangles(part):
    """Exterior skin triangles (includes midside nodes on TET10N boundaries)."""
    if not part.mesh:
        return []
    from gmsh_mesher import boundary_skin_node_triangles, boundary_triangles_from_mesh

    has_quadratic = any(
        getattr(el, 'type', '') == 'TET10N' for el in part.mesh.elements.values())
    if has_quadratic:
        return boundary_skin_node_triangles(part.mesh)
    return boundary_triangles_from_mesh(part.mesh)


def build_nodesets_from_geometry(part, clear_geometry_sets=True):
    """
  Rebuild nodesets referenced by geometry-based face/edge conditions.

  Uses Gmsh surface node sets when ``face.gmsh_surface_tag`` is set; otherwise
  ``face.mesh`` node lists.
    """
    if clear_geometry_sets:
        for key in list(part.nodesets.keys()):
            if str(key).startswith('geo_'):
                del part.nodesets[key]

    for face_id, conditions in getattr(part, 'face_conditions', {}).items():
        face = part.faces.get(face_id)
        if face is None:
            continue
        node_list = nodes_on_face(part, face)
        if len(node_list) == 0 and part.mesh:
            node_list = _nodes_on_face_projection(part, face)
        for cond in conditions:
            cid = cond.get('id', 'cond')
            ctype = cond.get('type', 'bc')
            ns_name = cond.get('nodeset_name') or 'geo_%s_%s' % (
                getattr(face, 'stable_id', face_id), cid
            )
            ns_name = str(ns_name).replace(':', '_')
            cond['nodeset_name'] = ns_name
            part.nodesets[ns_name] = list(node_list)

    for edge_id, conditions in getattr(part, 'edge_conditions', {}).items():
        edge = part.edges.get(edge_id)
        if edge is None:
            continue
        node_list = _nodes_on_edge(part, edge)
        for cond in conditions:
            cid = cond.get('id', 'cond')
            ns_name = cond.get('nodeset_name') or 'geo_%s_%s' % (
                getattr(edge, 'stable_id', edge_id), cid
            )
            ns_name = str(ns_name).replace(':', '_')
            cond['nodeset_name'] = ns_name
            part.nodesets[ns_name] = list(node_list)


def _nodes_on_edge(part, edge):
    """Mesh nodes closest to edge seed polyline (fallback when no Gmsh curve groups)."""
    if not part.mesh or not part.mesh.nodes:
        return []
    seed_pts = []
    for line in edge.lines.values():
        for s in getattr(line, 'seeds', []) or []:
            seed_pts.append(np.asarray(s, dtype=np.float64).ravel()[:3])
    if not seed_pts:
        for line in edge.lines.values():
            for p in line.points:
                seed_pts.append(np.array([p.x(), p.y(), p.z()]))
    if not seed_pts:
        return []

    seed_pts = np.array(seed_pts, dtype=np.float64)
    diag = 1.0
    if getattr(part, 'view_scope', None):
        diag = float(np.linalg.norm(
            np.array(part.view_scope['max']) - np.array(part.view_scope['min'])
        ))
    tol = max(diag * 0.02, 1e-6)

    on_edge = []
    for nt, node in part.mesh.nodes.items():
        c = np.array(node.coord[:3], dtype=np.float64)
        d = np.min(np.linalg.norm(seed_pts - c, axis=1))
        if d <= tol:
            on_edge.append(int(nt))
    return sorted(set(on_edge))


def _nodes_on_face_projection(part, face, allow_nearest_fallback=True):
    """Mesh nodes on volume boundary triangles attributed to this CAD face."""
    if not part.mesh:
        return []

    tris = _volume_boundary_triangles(part)
    gm = getattr(face, 'g_mesh', {}) or {}
    gnodes = gm.get('nodes') or {}
    if not gnodes:
        return _nodes_on_face_from_face_mesh(part, face)

    gpts = np.array([gnodes[k] for k in gnodes], dtype=np.float64)
    gcent = np.mean(gpts, axis=0)
    face_diag = float(np.max(np.ptp(gpts, axis=0))) if len(gpts) else 1.0
    part_diag = 1.0
    scope = getattr(part, 'view_scope', None)
    if scope:
        try:
            part_diag = float(np.linalg.norm(
                np.array(scope['max']) - np.array(scope['min'])))
        except Exception:
            part_diag = 1.0
    part_diag = max(part_diag, 1e-6)
    base_tol = max(0.15 * face_diag, 0.01 * part_diag, 1e-6)

    tri_with_dist = []
    for a, b, c in tris:
        tri_pts = []
        for nt in (a, b, c):
            if nt in part.mesh.nodes:
                tri_pts.append(np.array(part.mesh.nodes[nt].coord[:3]))
        if len(tri_pts) == 3:
            tc = np.mean(tri_pts, axis=0)
            tri_with_dist.append((float(np.linalg.norm(tc - gcent)), (a, b, c)))

    face_tris = []
    for mul in (1.0, 2.0, 4.0, 8.0):
        tol = base_tol * mul
        face_tris = [tri for d, tri in tri_with_dist if d < tol]
        if face_tris:
            break

    # Last-resort fallback for UI robustness (disabled for strict extraction).
    if allow_nearest_fallback and (not face_tris) and tri_with_dist:
        tri_with_dist.sort(key=lambda it: it[0])
        keep = max(1, min(24, len(tri_with_dist) // 10))
        face_tris = [tri for _d, tri in tri_with_dist[:keep]]

    nodes = set()
    for a, b, c in face_tris:
        nodes.add(int(a))
        nodes.add(int(b))
        nodes.add(int(c))
    return sorted(nodes)


def boundary_edges_from_triangles(tris, node_coords):
    """Unique edges (n1, n2) with n1 < n2 from a list of (n1,n2,n3) triangles."""
    edges = set()
    for a, b, c in tris:
        for i, j in ((a, b), (b, c), (c, a)):
            edges.add((min(i, j), max(i, j)))
    return edges


def boundary_edges_from_face_meshes(part):
    """Union of triangle edges from all ``face.mesh`` surface discretizations."""
    edges = set()
    for face in part.faces.values():
        fm = face.mesh
        for a, b, c in fm.get('elements', {}).values():
            for i, j in ((a, b), (b, c), (c, a)):
                edges.add((min(i, j), max(i, j)))
    return edges

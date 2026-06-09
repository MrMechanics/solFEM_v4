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


def _cad_face_tessellation_points(face, max_points=128):
    """Sample points on the imported CAD face tessellation (``g_mesh``)."""
    gm = getattr(face, 'g_mesh', None) or {}
    nodes = gm.get('nodes') or {}
    if not nodes:
        return np.zeros((0, 3), dtype=np.float64)
    pts = np.array([nodes[k] for k in nodes], dtype=np.float64)
    if len(pts) > max_points:
        idx = np.linspace(0, len(pts) - 1, max_points, dtype=int)
        pts = pts[idx]
    return pts


def _face_tessellation_diag(face):
    pts = _cad_face_tessellation_points(face, max_points=10000)
    if len(pts) == 0:
        return 1.0
    return float(max(np.max(np.ptp(pts, axis=0)), 1e-6))


def _mean_distance_cad_points_to_gmsh_surface(cad_pts, surf_tag):
    """Mean orthogonal distance from CAD tessellation points to a Gmsh surface."""
    if len(cad_pts) == 0:
        return 1e30
    g = _g()
    flat = cad_pts.reshape(-1).tolist()
    try:
        closest, _param = g.model.getClosestPoint(2, int(surf_tag), flat)
        closest = np.asarray(closest, dtype=np.float64).reshape(-1, 3)
    except Exception:
        return 1e30
    if closest.shape[0] != len(cad_pts):
        return 1e30
    return float(np.mean(np.linalg.norm(closest - cad_pts, axis=1)))


def _cad_point_inside_gmsh_surface(point, surf_tag):
    """True when a CAD tessellation point lies on the trimmed Gmsh OCC surface."""
    g = _g()
    stag = int(surf_tag)
    coord = [float(point[0]), float(point[1]), float(point[2])]
    try:
        if g.model.isInside(2, stag, coord, False):
            return True
        closest, _param = g.model.getClosestPoint(2, stag, coord)
        if closest and len(closest) >= 3:
            return bool(g.model.isInside(
                2, stag, [float(closest[0]), float(closest[1]), float(closest[2])],
                False))
    except Exception:
        pass
    return False


def _count_cad_points_inside_surface(cad_pts, surf_tag):
    if len(cad_pts) == 0:
        return 0
    return sum(
        1 for p in cad_pts if _cad_point_inside_gmsh_surface(p, surf_tag))


def _unit_vector3(v):
    v = np.asarray(v, dtype=np.float64).reshape(3)
    n = float(np.linalg.norm(v))
    return v / n if n > 1e-30 else v


def _cylindrical_z_theta(point, base, axis):
    """Height along axis and polar angle for a cylindrical face frame."""
    base = np.asarray(base, dtype=np.float64).reshape(3)
    axis = _unit_vector3(axis)
    rel = np.asarray(point, dtype=np.float64).reshape(3) - base
    z = float(np.dot(rel, axis))
    radial = rel - z * axis
    theta = float(np.arctan2(radial[1], radial[0]))
    return z, theta


def _unwrap_theta_chain(thetas):
    out = np.asarray(thetas, dtype=np.float64).copy()
    for i in range(1, len(out)):
        d = out[i] - out[i - 1]
        if d > np.pi:
            out[i:] -= 2.0 * np.pi
        elif d < -np.pi:
            out[i:] += 2.0 * np.pi
    return out


def _point_in_polygon_2d(x, y, poly):
    inside = False
    n = len(poly)
    if n < 3:
        return False
    j = n - 1
    for i in range(n):
        xi, yi = poly[i]
        xj, yj = poly[j]
        if ((yi > y) != (yj > y)) and (
                x < (xj - xi) * (y - yi) / (yj - yi + 1e-30) + xi):
            inside = not inside
        j = i
    return inside


_CYL_FACE_POLY_CACHE = '_mesh_geom_cyl_param_poly'


def _cylindrical_face_param_polygon(face):
    """
    Closed (z, theta) polygon for a trimmed cylindrical CAD face.

    Adjacent half-cylinders on the same physical cylinder differ in theta span;
    this disambiguates them when distance-only heuristics fail.
    """
    cached = getattr(face, _CYL_FACE_POLY_CACHE, None)
    if cached is not None:
        return cached if cached else None
    if getattr(face, 'type', '') != 'cylindrical':
        setattr(face, _CYL_FACE_POLY_CACHE, ())
        return None
    normal = getattr(face, 'normal', None)
    if not normal or len(normal) < 1:
        setattr(face, _CYL_FACE_POLY_CACHE, ())
        return None
    base = np.array(normal[0].coordinates, dtype=np.float64)
    axis = _unit_vector3(np.array(face.normal_v.coordinates, dtype=np.float64))
    radius = float(getattr(face, 'radius', 0.0))
    loop = []
    for edge in face.edges.values():
        pts = getattr(edge, 'points', None)
        if pts is None or len(pts) == 0:
            continue
        for p in pts:
            loop.append(np.asarray(p, dtype=np.float64).reshape(3))
    if len(loop) < 3:
        setattr(face, _CYL_FACE_POLY_CACHE, ())
        return None
    poly = []
    for p in loop:
        z, th = _cylindrical_z_theta(p, base, axis)
        poly.append([z, th])
    poly = np.asarray(poly, dtype=np.float64)
    poly[:, 1] = _unwrap_theta_chain(poly[:, 1])
    result = (poly, base, axis, radius)
    setattr(face, _CYL_FACE_POLY_CACHE, result)
    return result


def _point_in_cylindrical_face_domain(face, point):
    data = _cylindrical_face_param_polygon(face)
    if data is None:
        return True
    poly, base, axis, radius = data
    p = np.asarray(point, dtype=np.float64).reshape(3)
    z, th = _cylindrical_z_theta(p, base, axis)
    th_mid = 0.5 * (float(np.min(poly[:, 1])) + float(np.max(poly[:, 1])))
    while th - th_mid > np.pi:
        th -= 2.0 * np.pi
    while th - th_mid < -np.pi:
        th += 2.0 * np.pi
    rel = p - base
    z_ax = float(np.dot(rel, axis))
    radial = rel - z_ax * axis
    r = float(np.linalg.norm(radial))
    r_tol = max(0.1 * max(radius, 1e-6), 1e-3)
    if abs(r - radius) > r_tol:
        return False
    return _point_in_polygon_2d(z, th, poly)


def _point_in_face_domain(face, point):
    if getattr(face, 'type', '') == 'cylindrical':
        return _point_in_cylindrical_face_domain(face, point)
    return True


def _filter_nodes_by_face_domain(part, face, node_ids):
    if not node_ids or not part.mesh:
        return list(node_ids)
    kept = []
    for nt in node_ids:
        node = part.mesh.nodes.get(int(nt))
        if node is None:
            continue
        if _point_in_face_domain(face, node.coord[:3]):
            kept.append(int(nt))
    return sorted(kept)


def _point_segment_distance(point, a, b):
    ab = b - a
    denom = float(np.dot(ab, ab))
    if denom <= 1e-30:
        return float(np.linalg.norm(point - a))
    t = float(np.dot(point - a, ab) / denom)
    t = max(0.0, min(1.0, t))
    return float(np.linalg.norm(point - (a + t * ab)))


def _point_triangle_distance(point, a, b, c):
    """Distance from *point* to triangle (a,b,c)."""
    return float(min(
        np.linalg.norm(point - a),
        np.linalg.norm(point - b),
        np.linalg.norm(point - c),
        _point_segment_distance(point, a, b),
        _point_segment_distance(point, b, c),
        _point_segment_distance(point, c, a),
    ))


def _cad_face_gmesh_vertex_array(face):
    """Cached Nx3 vertices from a face ``g_mesh`` (for fast proximity queries)."""
    cache = getattr(face, '_mesh_geom_gmesh_pts', None)
    if cache is not None:
        return cache
    gm = getattr(face, 'g_mesh', None) or {}
    nodes = gm.get('nodes') or {}
    if not nodes:
        setattr(face, '_mesh_geom_gmesh_pts', np.zeros((0, 3), dtype=np.float64))
        return face._mesh_geom_gmesh_pts
    pts = np.array([nodes[k] for k in nodes], dtype=np.float64)
    setattr(face, '_mesh_geom_gmesh_pts', pts)
    return pts


def _point_to_cad_face_distance(point, face):
    """Minimum distance from a 3D point to the CAD face tessellation."""
    p = np.asarray(point, dtype=np.float64)
    gpts = _cad_face_gmesh_vertex_array(face)
    if len(gpts) == 0:
        return float('inf')
    return float(np.min(np.linalg.norm(gpts - p, axis=1)))


def _faces_competing_for_boundary(face, all_faces):
    """Faces that can steal boundary triangles from *face* (not all part faces)."""
    if getattr(face, 'type', '') == 'cylindrical':
        data = _cylindrical_face_param_polygon(face)
        if data is None:
            return [f for f in all_faces if f is not face]
        _poly, base, axis, radius = data
        axis = _unit_vector3(axis)
        competitors = []
        for other in all_faces:
            if other is face:
                continue
            if getattr(other, 'type', '') != 'cylindrical':
                continue
            if abs(float(getattr(other, 'radius', 0.0)) - radius) > max(
                    0.05 * abs(radius), 1e-3):
                continue
            oaxis = _unit_vector3(np.array(other.normal_v.coordinates, dtype=np.float64))
            if abs(float(np.dot(axis, oaxis))) < 0.98:
                continue
            obase = np.array(other.normal[0].coordinates, dtype=np.float64)
            if float(np.linalg.norm(np.cross(obase - base, axis))) > max(
                    0.05 * abs(radius), 1e-3):
                continue
            competitors.append(other)
        return competitors
    if getattr(face, 'type', '') == 'plane':
        n_self = _unit_vector3(np.array(face.normal_v.coordinates, dtype=np.float64))
        c_self, _, _ = _face_descriptor(face)
        competitors = []
        for other in all_faces:
            if other is face or getattr(other, 'type', '') != 'plane':
                continue
            n_other = _unit_vector3(
                np.array(other.normal_v.coordinates, dtype=np.float64))
            if abs(float(np.dot(n_self, n_other))) < 0.95:
                continue
            c_other, _, _ = _face_descriptor(other)
            if float(np.linalg.norm(c_self - c_other)) > 2.0 * _face_tessellation_diag(face):
                continue
            competitors.append(other)
        return competitors
    return [f for f in all_faces if f is not face]


def _nodes_on_face_cad_owned_boundary(part, face):
    """
    Volume-boundary nodes owned by *face* via CAD tessellation proximity.

    A boundary triangle belongs to this face only if its centroid is closer
    to this face's ``g_mesh`` than to any other face on the part. This avoids
    swapping adjacent cylindrical patches when the Gmsh surface tag is wrong.
    """
    if not part.mesh or not part.mesh.nodes:
        return []
    gm = getattr(face, 'g_mesh', None) or {}
    if not (gm.get('nodes') or {}):
        return []

    face_diag = _face_tessellation_diag(face)
    part_diag = 1.0
    scope = getattr(part, 'view_scope', None)
    if scope:
        try:
            part_diag = float(np.linalg.norm(
                np.array(scope['max']) - np.array(scope['min'])))
        except Exception:
            part_diag = 1.0
    part_diag = max(part_diag, 1e-6)
    surf_tol = max(0.04 * face_diag, 0.008 * part_diag, 1e-6)

    all_faces = [
        f for f in part.faces.values()
        if (getattr(f, 'g_mesh', {}) or {}).get('nodes')]
    other_faces = _faces_competing_for_boundary(face, all_faces)
    cyl_poly = (
        _cylindrical_face_param_polygon(face)
        if getattr(face, 'type', '') == 'cylindrical' else None)
    tris = _volume_boundary_triangles(part)
    nodes = set()
    for a, b, c in tris:
        tri_pts = []
        for nt in (a, b, c):
            node = part.mesh.nodes.get(int(nt))
            if node is None:
                tri_pts = []
                break
            tri_pts.append(np.asarray(node.coord[:3], dtype=np.float64))
        if len(tri_pts) != 3:
            continue
        centroid = np.mean(tri_pts, axis=0)
        if cyl_poly is not None:
            if not _point_in_cylindrical_face_domain(face, centroid):
                continue
        elif not _point_in_face_domain(face, centroid):
            continue
        d_self = _point_to_cad_face_distance(centroid, face)
        if not np.isfinite(d_self) or d_self > surf_tol:
            continue
        if other_faces:
            best_other = min(
                _point_to_cad_face_distance(centroid, other)
                for other in other_faces)
            if d_self > best_other * 1.001 + 1e-9:
                continue
        nodes.add(int(a))
        nodes.add(int(b))
        nodes.add(int(c))
    return sorted(nodes)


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
    cad_pts_by_face = [_cad_face_tessellation_points(f) for f in app_faces]

    diag = 1.0
    scope = getattr(part, 'view_scope', None)
    if scope:
        diag = float(np.linalg.norm(np.array(scope['max']) - np.array(scope['min'])))
    diag = max(diag, 1e-6)

    for i, face in enumerate(app_faces):
        c_app, n_vec, a_app = app_data[i]
        cad_pts = cad_pts_by_face[i]
        for j, stag in enumerate(surf_tags):
            c_g, n_g, a_g = gmsh_data[j]
            if len(cad_pts) > 0:
                inside = _count_cad_points_inside_surface(cad_pts, stag)
                miss_frac = float(len(cad_pts) - inside) / float(len(cad_pts))
                dist = _mean_distance_cad_points_to_gmsh_surface(cad_pts, stag)
                cost[i, j] = miss_frac * 50.0 * diag + dist
                if a_app > 1e-12 and a_g > 1e-12:
                    ratio = max(a_app, 1e-12) / max(a_g, 1e-12)
                    cost[i, j] += 0.02 * diag * abs(np.log(ratio))
                continue
            dist = float(np.linalg.norm(c_app - c_g))
            norm_pen = 0.15 * diag * (1.0 - abs(float(np.dot(n_vec, n_g))))
            area_pen = 0.0
            if a_app > 1e-12 and a_g > 1e-12:
                area_pen = 0.1 * diag * abs(np.log(max(a_app, 1e-12) / max(a_g, 1e-12)))
            cost[i, j] = dist + norm_pen + area_pen

    mapping = {}
    part.gmsh_face_map = {}

    try:
        from scipy.optimize import linear_sum_assignment
        n_pad = max(n_app, n_gmsh)
        cost_pad = np.full((n_pad, n_pad), 1e30, dtype=np.float64)
        cost_pad[:n_app, :n_gmsh] = cost
        row_ind, col_ind = linear_sum_assignment(cost_pad)
        pairs = [
            (int(i), int(j))
            for i, j in zip(row_ind, col_ind)
            if i < n_app and j < n_gmsh and cost[i, j] < 1e29
        ]
    except Exception:
        pairs = []
        used_gmsh = set()
        for _ in range(min(n_app, n_gmsh)):
            i, j = np.unravel_index(np.argmin(cost), cost.shape)
            if cost[i, j] >= 1e29:
                break
            if j in used_gmsh:
                cost[i, j] = 1e30
                continue
            pairs.append((int(i), int(j)))
            used_gmsh.add(j)
            cost[i, :] = 1e30
            cost[:, j] = 1e30

    for i, j in pairs:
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

    Prefer Gmsh surface nodes (``face.mesh``), filtered by the CAD cylindrical
    patch when needed. The full volume-skin scan is only used when that set is
    empty or too small (slow on large meshes).
    """
    from_mesh = _nodes_on_face_from_face_mesh(part, face)
    if getattr(face, 'type', '') == 'cylindrical' and from_mesh:
        from_mesh = _filter_nodes_by_face_domain(part, face, from_mesh)
    if len(from_mesh) >= 3:
        return from_mesh

    owned = _nodes_on_face_cad_owned_boundary(part, face)
    if getattr(face, 'type', '') == 'cylindrical' and owned:
        owned = _filter_nodes_by_face_domain(part, face, owned)
    if owned:
        return owned
    return from_mesh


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

    gm = getattr(face, 'g_mesh', {}) or {}
    if not (gm.get('nodes') or {}):
        return _nodes_on_face_from_face_mesh(part, face)

    owned = _nodes_on_face_cad_owned_boundary(part, face)
    if owned:
        return owned

    if not allow_nearest_fallback:
        return []

    tris = _volume_boundary_triangles(part)
    face_diag = _face_tessellation_diag(face)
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
            tri_with_dist.append((
                _point_to_cad_face_distance(tc, face), (a, b, c)))

    face_tris = []
    for mul in (1.0, 2.0, 4.0, 8.0):
        tol = base_tol * mul
        face_tris = [tri for d, tri in tri_with_dist if d < tol]
        if face_tris:
            break

    if (not face_tris) and tri_with_dist:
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

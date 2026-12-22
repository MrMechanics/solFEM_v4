#
#
#	gmshmesh.py
#  -------------
#
#	Volume-mesh one STEP part with Gmsh. Line, vertex and face
#	seeds become the local element size. The returned Mesh is
#	attached to that part and merged into the parent Mesh by
#	the model.
#


import os

import numpy as np
from scipy.spatial import cKDTree

from nodes import Node
from elements import GaussQuad, TET4N, TET10N
from meshes import Mesh




gmsh = None
_GAUSS = GaussQuad()

# TET10N mids: edges (0,1), (1,2), (2,0), (0,3), (1,3), (2,3).
# Gmsh type 11 swaps the last two of those.
_GMSH_TET10_TO_APP = (0, 1, 2, 3, 4, 5, 6, 7, 9, 8)


def _get_gmsh():
    global gmsh
    if gmsh is not None:
        return gmsh
    try:
        import gmsh as gmsh_module
        gmsh = gmsh_module
        return gmsh
    except ImportError as exc:
        raise ImportError('Gmsh is not installed. Install with: pip install gmsh') from exc


def _node_xyz(node):
    c = node.coord
    return np.array([float(c[0][0]), float(c[1][0]), float(c[2][0])], dtype=float)


def _tet10_mids_swapped(nodes_in_gmsh_order):
    if len(nodes_in_gmsh_order) != 10:
        return False
    c = [_node_xyz(n) for n in nodes_in_gmsh_order[:4]]
    n8 = _node_xyz(nodes_in_gmsh_order[8])
    n9 = _node_xyz(nodes_in_gmsh_order[9])
    mid13 = (c[1] + c[3]) * 0.5
    mid23 = (c[2] + c[3]) * 0.5
    span = float(np.linalg.norm(c[1] - c[0]) + np.linalg.norm(c[2] - c[0]) + np.linalg.norm(c[3] - c[0]))
    atol = max(1e-9, 1e-6 * span)
    d8_13 = float(np.linalg.norm(n8 - mid13))
    d8_23 = float(np.linalg.norm(n8 - mid23))
    d9_13 = float(np.linalg.norm(n9 - mid13))
    d9_23 = float(np.linalg.norm(n9 - mid23))
    ok = d8_13 <= d8_23 + atol and d9_23 <= d9_13 + atol
    return not ok


def _report(progress_cb, message, percent=None):
    if message:
        print('\t' + message)
    if progress_cb is not None:
        progress_cb(message, percent)


def _part_centroid(part):
    box = getattr(part, 'step_body_bbox', None)
    if box:
        mn, mx = box['min'], box['max']
        return (0.5 * (mn[0] + mx[0]), 0.5 * (mn[1] + mx[1]), 0.5 * (mn[2] + mx[2]))
    scope = getattr(part, 'view_scope', None)
    if scope:
        mn, mx = scope['min'], scope['max']
        return (0.5 * (mn[0] + mx[0]), 0.5 * (mn[1] + mx[1]), 0.5 * (mn[2] + mx[2]))
    return (0., 0., 0.)


def _select_volume(part):
    '''Keep the solid that matches this part and delete the other volumes.'''
    g = _get_gmsh()
    volumes = [(int(d), int(t)) for d, t in g.model.getEntities(3)]
    if not volumes:
        raise RuntimeError('No solid volumes found in the STEP file.')
    if len(volumes) == 1:
        return volumes[0]
    cx, cy, cz = _part_centroid(part)
    best = None
    best_d = None
    for dim, tag in volumes:
        try:
            xmin, ymin, zmin, xmax, ymax, zmax = g.model.occ.getBoundingBox(dim, tag)
        except Exception:
            continue
        if not (xmin - 1e-6 <= cx <= xmax + 1e-6 and
                ymin - 1e-6 <= cy <= ymax + 1e-6 and
                zmin - 1e-6 <= cz <= zmax + 1e-6):
            continue
        cc = (0.5 * (xmin + xmax), 0.5 * (ymin + ymax), 0.5 * (zmin + zmax))
        d = (cc[0] - cx) ** 2 + (cc[1] - cy) ** 2 + (cc[2] - cz) ** 2
        if best_d is None or d < best_d:
            best_d = d
            best = (dim, tag)
    keep = best if best is not None else volumes[0]
    for dim, tag in volumes:
        if (dim, tag) != keep:
            g.model.occ.remove([(dim, tag)], recursive=True)
    g.model.occ.synchronize()
    return keep


def _collect_size_controls(part, default_lc):
    '''(x, y, z, target size) samples from seeded lines, vertices and faces.'''
    controls = []
    for line in part.lines.values():
        seeds = getattr(line, 'seeds', None) or []
        if len(seeds) >= 2:
            arr = np.asarray(seeds, dtype=float)
            n = len(arr)
            for i in range(n):
                if i == 0:
                    h = float(np.linalg.norm(arr[1] - arr[0]))
                elif i == n - 1:
                    h = float(np.linalg.norm(arr[i] - arr[i - 1]))
                else:
                    h = 0.5 * (
                        np.linalg.norm(arr[i] - arr[i - 1]) +
                        np.linalg.norm(arr[i + 1] - arr[i]))
                h = max(h, float(default_lc) * 0.05)
                controls.append((float(arr[i, 0]), float(arr[i, 1]), float(arr[i, 2]), h))
        elif getattr(line, 'element_size', None):
            h = float(line.element_size)
            for p in (line.points[0], line.points[-1]):
                controls.append((p.x(), p.y(), p.z(), h))
    for vert in part.vertices.values():
        if getattr(vert, 'element_size', None):
            p = vert.point
            controls.append((p.x(), p.y(), p.z(), float(vert.element_size)))
    for face in part.faces.values():
        if not getattr(face, 'element_size', None):
            continue
        h = float(face.element_size)
        nodes = (face.g_mesh or {}).get('nodes') or {}
        pts = list(nodes.values())
        if len(pts) > 48:
            step = max(1, len(pts) // 48)
            pts = pts[::step]
        for p in pts:
            controls.append((float(p[0]), float(p[1]), float(p[2]), h))
        if face.centroid_np is not None:
            c = face.centroid_np
            controls.append((float(c[0]), float(c[1]), float(c[2]), h))
    return controls


def _make_size_callback(controls, default_lc, blend_factor=3.0):
    if not controls:
        return lambda dim, tag, x, y, z, lc: float(default_lc)
    pts = np.array([[c[0], c[1], c[2]] for c in controls], dtype=float)
    hs = np.array([c[3] for c in controls], dtype=float)
    default_lc = float(default_lc)
    blend_factor = float(blend_factor)

    def callback(dim, tag, x, y, z, lc):
        p = np.array([x, y, z], dtype=float)
        d2 = np.sum((pts - p) ** 2, axis=1)
        i = int(np.argmin(d2))
        d = float(np.sqrt(d2[i]))
        h_target = float(hs[i])
        if d < 1e-12 or d < blend_factor * h_target:
            return h_target
        return default_lc

    return callback


def _gmsh_to_fem_mesh(element_order):
    g = _get_gmsh()
    node_tags, coord_flat, _ = g.model.mesh.getNodes()
    if len(node_tags) == 0:
        raise RuntimeError('Gmsh produced no nodes.')
    coords = np.asarray(coord_flat, dtype=float).reshape(-1, 3)
    nodes = {}
    tag_to_node = {}
    for i, tag in enumerate(node_tags):
        number = i + 1
        node = Node(number, coords[i, 0], coords[i, 1], coords[i, 2])
        nodes[number] = node
        tag_to_node[int(tag)] = node

    wanted = 11 if element_order >= 2 else 4
    n_per = 10 if element_order >= 2 else 4
    elem_types, _elem_tags, elem_node_tags = g.model.mesh.getElements(dim=3)
    elements = {}
    elem_id = 1
    for etype, enodes in zip(elem_types, elem_node_tags):
        if int(etype) != wanted:
            continue
        enodes = np.asarray(enodes, dtype=np.int64).reshape(-1, n_per)
        for row in enodes:
            if element_order >= 2:
                raw = [tag_to_node[int(row[k])] for k in range(10)]
                perm = _GMSH_TET10_TO_APP
                if not _tet10_mids_swapped(raw):
                    perm = (0, 1, 2, 3, 4, 5, 6, 7, 8, 9)
                el_nodes = [raw[perm[k]] for k in range(10)]
                elements[elem_id] = TET10N(elem_id, None, el_nodes, _GAUSS)
            else:
                el_nodes = [tag_to_node[int(row[k])] for k in range(4)]
                elements[elem_id] = TET4N(elem_id, None, el_nodes)
            elem_id += 1
    if not elements:
        raise RuntimeError(
            'Gmsh produced no tetrahedra. The part needs to be a closed solid.')
    return Mesh(nodes, elements), tag_to_node


def _node_point(node):
    return (
        float(node.coord[0][0]),
        float(node.coord[1][0]),
        float(node.coord[2][0]),
    )


def _entity_nodes(tag_to_node, dim, tag):
    '''Finite-element nodes Gmsh classified on this vertex, curve or surface.

    includeBoundary keeps the nodes that sit on the outline of a face or
    the ends of a line. Those belong in the nodeset too.
    '''
    g = _get_gmsh()
    try:
        tags = g.model.mesh.getNodes(int(dim), int(tag), includeBoundary=True)[0]
    except Exception:
        return []
    found = []
    seen = set()
    for tag_i in tags:
        node = tag_to_node.get(int(tag_i))
        if node is None or id(node) in seen:
            continue
        seen.add(id(node))
        found.append(node)
    return found


def _sample_rows(points, limit):
    points = np.asarray(points, dtype=float).reshape(-1, 3)
    if len(points) <= limit:
        return points
    step = int(np.ceil(len(points) / float(limit)))
    return points[::step]


def _mean_nearest(src, dst):
    '''Mean distance from src points to the nearest dst point.'''
    src = _sample_rows(src, 80)
    dst = _sample_rows(dst, 400)
    if len(src) == 0 or len(dst) == 0:
        return 1.0e30
    if len(src) * len(dst) <= 64:
        delta = src[:, None, :] - dst[None, :, :]
        return float(np.sqrt((delta * delta).sum(axis=2).min(axis=1)).mean())
    dist, _idx = cKDTree(dst).query(src, k=1)
    return float(np.mean(dist))


def _match_score(cloud, target):
    '''
    Bidirectional mean nearest distance.

    A one-way score lets a small Gmsh face look close to a large CAD
    face that only shares an edge, and the large face then steals the
    match. Both directions have to agree.
    '''
    return max(_mean_nearest(cloud, target), _mean_nearest(target, cloud))


def _cloud_views(points):
    '''Sample a cloud once for repeated nearest-distance queries.'''
    pts = np.asarray(points, dtype=float).reshape(-1, 3)
    src = _sample_rows(pts, 80)
    dst = _sample_rows(pts, 400)
    tree = cKDTree(dst) if len(dst) > 1 else None
    return src, dst, tree


def _mean_nearest_views(src, dst, tree):
    if len(src) == 0 or len(dst) == 0:
        return 1.0e30
    if tree is None:
        delta = src - dst[0]
        return float(np.sqrt((delta * delta).sum(axis=1)).mean())
    dist, _idx = tree.query(src, k=1)
    return float(np.mean(dist))


def _match_score_views(cloud_views, target_views):
    c_src, c_dst, c_tree = cloud_views
    t_src, t_dst, t_tree = target_views
    if len(c_dst) == 1 and len(t_dst) == 1:
        return float(np.linalg.norm(c_dst[0] - t_dst[0]))
    return max(
        _mean_nearest_views(c_src, t_dst, t_tree),
        _mean_nearest_views(t_src, c_dst, c_tree),
    )


def _clouds_far_apart(a, b, tol):
    '''True when two point clouds cannot be the same CAD entity.'''
    a = np.asarray(a, dtype=float).reshape(-1, 3)
    b = np.asarray(b, dtype=float).reshape(-1, 3)
    if len(a) == 0 or len(b) == 0:
        return True
    reach = 0.5 * (
        float(np.linalg.norm(a.max(axis=0) - a.min(axis=0))) +
        float(np.linalg.norm(b.max(axis=0) - b.min(axis=0)))
    ) + 2.0 * float(tol)
    return float(np.linalg.norm(a.mean(axis=0) - b.mean(axis=0))) > reach


def _assign_nearest(groups, targets, tol, score_fn=None):
    '''
    Match each Gmsh entity to one part entity.

    groups is a list of (tag, nodes, cloud).
    targets is a list of (key, obj, cloud).
    The closest pair wins, and a pair farther than tol is left unused.
    '''
    group_views = None
    target_views = None
    candidates = None
    if score_fn is None:
        group_views = [_cloud_views(cloud) for _tag, _nodes, cloud in groups]
        target_views = [_cloud_views(target[2]) for target in targets]
        if len(groups) * len(targets) > 500 and groups and targets:
            gcent = np.asarray([np.asarray(group[2], dtype=float).reshape(-1, 3).mean(axis=0) for group in groups])
            tcent = np.asarray([np.asarray(target[2], dtype=float).reshape(-1, 3).mean(axis=0) for target in targets])
            delta = gcent[:, None, :] - tcent[None, :, :]
            dist = np.sqrt((delta * delta).sum(axis=2))
            keep = min(16, len(targets))
            candidates = np.argpartition(dist, kth=keep - 1, axis=1)[:, :keep]
    pairs = []
    for gi, (_tag, _nodes, cloud) in enumerate(groups):
        target_ids = range(len(targets)) if candidates is None else candidates[gi]
        for ti in target_ids:
            ti = int(ti)
            target = targets[ti]
            if score_fn is None:
                score = _match_score_views(group_views[gi], target_views[ti])
            else:
                score = score_fn(cloud, target)
            pairs.append((score, gi, ti))
    pairs.sort(key=lambda row: row[0])
    used_g = set()
    used_t = set()
    for score, gi, ti in pairs:
        if gi in used_g or ti in used_t or score > tol:
            continue
        used_g.add(gi)
        used_t.add(ti)
        _key, obj, _target = targets[ti]
        _tag, nodes, _cloud = groups[gi]
        obj._mesh_nodes = list(nodes)
        yield _tag, obj


def _leftover_matches(groups, targets, matched):
    used_tags = {tag for tag, _obj in matched}
    used_objs = {id(obj) for _tag, obj in matched}
    left_groups = [group for group in groups if group[0] not in used_tags]
    left_targets = [target for target in targets if id(target[1]) not in used_objs]
    return left_groups, left_targets


def _point_segment_distance(point, a, b):
    ab = b - a
    denom = float(np.dot(ab, ab))
    if denom < 1.0e-20:
        return float(np.linalg.norm(point - a))
    t = float(np.dot(point - a, ab)) / denom
    t = 0.0 if t < 0.0 else (1.0 if t > 1.0 else t)
    return float(np.linalg.norm(point - (a + t * ab)))


def _points_segment_distance(points, a, b):
    '''Distance from each point in (N, 3) to segment ab.'''
    points = np.asarray(points, dtype=float).reshape(-1, 3)
    a = np.asarray(a, dtype=float).reshape(3)
    b = np.asarray(b, dtype=float).reshape(3)
    ab = b - a
    denom = float(np.dot(ab, ab))
    if denom < 1.0e-20:
        return np.linalg.norm(points - a, axis=1)
    t = np.clip(((points - a) @ ab) / denom, 0.0, 1.0)
    return np.linalg.norm(points - (a + t[:, None] * ab), axis=1)


def _point_triangle_distance(point, a, b, c):
    '''Shortest distance from a point to a triangle.'''
    return float(_points_triangle_distance(np.asarray(point, dtype=float).reshape(1, 3), a, b, c)[0])


def _points_triangle_distance(points, a, b, c):
    '''Distance from each point in (N, 3) to triangle abc.'''
    points = np.asarray(points, dtype=float).reshape(-1, 3)
    a = np.asarray(a, dtype=float).reshape(3)
    b = np.asarray(b, dtype=float).reshape(3)
    c = np.asarray(c, dtype=float).reshape(3)
    n = len(points)
    if n == 0:
        return np.zeros(0)
    ab = b - a
    ac = c - a
    ap = points - a
    d1 = ap @ ab
    d2 = ap @ ac
    bp = points - b
    d3 = bp @ ab
    d4 = bp @ ac
    cp = points - c
    d5 = cp @ ab
    d6 = cp @ ac

    closest = np.empty_like(points)
    assigned = np.zeros(n, dtype=bool)

    mask = (d1 <= 0.0) & (d2 <= 0.0)
    closest[mask] = a
    assigned |= mask

    mask = ~assigned & (d3 >= 0.0) & (d4 <= d3)
    closest[mask] = b
    assigned |= mask

    vc = d1 * d4 - d3 * d2
    mask = ~assigned & (vc <= 0.0) & (d1 >= 0.0) & (d3 <= 0.0)
    denom = d1 - d3
    v = np.zeros(n)
    nz = mask & (np.abs(denom) > 1.0e-20)
    v[nz] = d1[nz] / denom[nz]
    closest[mask] = a + v[mask, None] * ab
    assigned |= mask

    mask = ~assigned & (d6 >= 0.0) & (d5 <= d6)
    closest[mask] = c
    assigned |= mask

    vb = d5 * d2 - d1 * d6
    mask = ~assigned & (vb <= 0.0) & (d2 >= 0.0) & (d6 <= 0.0)
    denom = d2 - d6
    w = np.zeros(n)
    nz = mask & (np.abs(denom) > 1.0e-20)
    w[nz] = d2[nz] / denom[nz]
    closest[mask] = a + w[mask, None] * ac
    assigned |= mask

    va = d3 * d6 - d5 * d4
    mask = ~assigned & (va <= 0.0) & ((d4 - d3) >= 0.0) & ((d5 - d6) >= 0.0)
    denom = (d4 - d3) + (d5 - d6)
    w = np.zeros(n)
    nz = mask & (np.abs(denom) > 1.0e-20)
    w[nz] = (d4[nz] - d3[nz]) / denom[nz]
    closest[mask] = b + w[mask, None] * (c - b)
    assigned |= mask

    mask = ~assigned
    denom = va + vb + vc
    v = np.zeros(n)
    w = np.zeros(n)
    nz = mask & (np.abs(denom) > 1.0e-20)
    v[nz] = vb[nz] / denom[nz]
    w[nz] = vc[nz] / denom[nz]
    closest[mask] = a + ab * v[mask, None] + ac * w[mask, None]
    bad = mask & (np.abs(denom) <= 1.0e-20)
    if np.any(bad):
        closest[bad] = a
    return np.linalg.norm(points - closest, axis=1)


def _points_min_distance_to_triangles(points, triangles):
    points = np.asarray(points, dtype=float).reshape(-1, 3)
    triangles = np.asarray(triangles, dtype=float).reshape(-1, 3, 3)
    if len(points) == 0:
        return np.zeros(0)
    if len(triangles) == 0:
        return np.full(len(points), 1.0e30)
    best = np.full(len(points), np.inf)
    for tri in triangles:
        best = np.minimum(best, _points_triangle_distance(points, tri[0], tri[1], tri[2]))
    return best


def _points_min_distance_to_polyline(points, polyline):
    points = np.asarray(points, dtype=float).reshape(-1, 3)
    polyline = np.asarray(polyline, dtype=float).reshape(-1, 3)
    if len(points) == 0:
        return np.zeros(0)
    if len(polyline) < 2:
        return np.full(len(points), 1.0e30)
    best = np.full(len(points), np.inf)
    for i in range(len(polyline) - 1):
        best = np.minimum(best, _points_segment_distance(points, polyline[i], polyline[i + 1]))
    return best


def _face_triangles(face):
    mesh_nodes = (face.g_mesh or {}).get('nodes') or {}
    tris = (face.g_mesh or {}).get('elements') or {}
    triangles = []
    for tri in tris.values():
        if len(tri) < 3 or any(n not in mesh_nodes for n in tri[:3]):
            continue
        triangles.append([
            np.asarray(mesh_nodes[tri[0]], dtype=float),
            np.asarray(mesh_nodes[tri[1]], dtype=float),
            np.asarray(mesh_nodes[tri[2]], dtype=float),
        ])
    if not triangles:
        return np.zeros((0, 3, 3))
    return np.asarray(triangles, dtype=float)


def _face_surface_samples(face):
    '''Points covering a CAD face: tessellation vertices, edge mids and centroids.'''
    triangles = _face_triangles(face)
    if len(triangles) == 0:
        raw = list((face.g_mesh or {}).get('nodes', {}).values())
        if not raw:
            return np.zeros((0, 3))
        return np.asarray(raw, dtype=float).reshape(-1, 3)
    a = triangles[:, 0]
    b = triangles[:, 1]
    c = triangles[:, 2]
    return np.vstack((
        triangles.reshape(-1, 3),
        0.5 * (a + b),
        0.5 * (b + c),
        0.5 * (c + a),
        (a + b + c) / 3.0,
    ))


def _line_polyline(line):
    pts = [[p.x(), p.y(), p.z()] for p in (line.points or [])]
    if not pts:
        return np.zeros((0, 3))
    return np.asarray(pts, dtype=float)


def _line_samples(line):
    poly = _line_polyline(line)
    if len(poly) < 2:
        return poly
    return np.vstack((poly, 0.5 * (poly[:-1] + poly[1:])))


def _mean_surface_distance(points, face):
    pts = _sample_rows(points, 80)
    if len(pts) == 0:
        return 1.0e30
    triangles = _face_triangles(face)
    if len(triangles) == 0:
        return 1.0e30
    return float(_points_min_distance_to_triangles(pts, triangles).mean())


def _mean_polyline_distance(points, line):
    pts = _sample_rows(points, 80)
    poly = _line_polyline(line)
    if len(pts) == 0 or len(poly) < 2:
        return 1.0e30
    return float(_points_min_distance_to_polyline(pts, poly).mean())


def _face_match_score(cloud, target):
    _key, face, samples = target
    if _clouds_far_apart(cloud, samples, 1.0):
        return 1.0e30
    return max(_mean_surface_distance(cloud, face), _mean_nearest(samples, cloud))


def _line_match_score(cloud, target):
    _key, line, samples = target
    if _clouds_far_apart(cloud, samples, 1.0):
        return 1.0e30
    return max(_mean_polyline_distance(cloud, line), _mean_nearest(samples, cloud))


def geometry_pick_tolerance(points, element_size=None):
    '''Distance under which a mesh node is treated as lying on CAD geometry.'''
    pts = np.asarray(points, dtype=float).reshape(-1, 3) if len(points) else np.zeros((0, 3))
    diag = 1.0
    if len(pts):
        diag = float(np.linalg.norm(pts.max(axis=0) - pts.min(axis=0)))
    size = float(element_size) if element_size else 0.0
    if size <= 0.0 and len(pts) >= 2:
        sample = pts if len(pts) <= 80 else pts[::max(1, len(pts) // 80)]
        delta = sample[:, None, :] - sample[None, :, :]
        dist = np.sqrt((delta * delta).sum(axis=2))
        dist[dist < 1.0e-12] = np.inf
        nearest = dist.min(axis=1)
        finite = nearest[np.isfinite(nearest)]
        if len(finite):
            size = float(np.median(finite))
    deflection = 0.08
    return max(1.5 * deflection, 0.2 * max(size, 0.0), 1.0e-4 * max(diag, 1.0), 1.0e-6)


def _nodes_xyz(nodes):
    if not nodes:
        return np.zeros((0, 3))
    return np.asarray([_node_xyz(node) for node in nodes], dtype=float)


def nodes_on_vertex(vert, nodes, tol):
    if not nodes:
        return []
    target = np.array([vert.point.x(), vert.point.y(), vert.point.z()], dtype=float)
    dist = np.linalg.norm(_nodes_xyz(nodes) - target, axis=1)
    found = [node for node, d in zip(nodes, dist) if d <= tol]
    if found:
        return found
    best = int(np.argmin(dist))
    if dist[best] <= max(tol * 4.0, tol):
        return [nodes[best]]
    return []


def nodes_on_line(line, nodes, tol):
    poly = _line_polyline(line)
    if len(poly) < 2 or not nodes:
        return []
    dist = _points_min_distance_to_polyline(_nodes_xyz(nodes), poly)
    return [node for node, d in zip(nodes, dist) if d <= tol]


def nodes_on_face(face, nodes, tol):
    triangles = _face_triangles(face)
    if len(triangles) == 0 or not nodes:
        return []
    dist = _points_min_distance_to_triangles(_nodes_xyz(nodes), triangles)
    return [node for node, d in zip(nodes, dist) if d <= tol]


def _fill_unmatched_geometry_nodes(part, tag_to_node, element_size):
    '''Give CAD entities the mesh nodes that lie on them when matching missed.'''
    nodes = list(tag_to_node.values())
    if not nodes:
        return
    tol = geometry_pick_tolerance([_node_xyz(n) for n in nodes], element_size)
    for vert in part.vertices.values():
        if getattr(vert, '_mesh_nodes', None):
            continue
        vert._mesh_nodes = nodes_on_vertex(vert, nodes, tol)
    for line in part.lines.values():
        if getattr(line, '_mesh_nodes', None):
            continue
        line._mesh_nodes = nodes_on_line(line, nodes, tol)
    for face in part.faces.values():
        if getattr(face, '_mesh_nodes', None):
            continue
        face._mesh_nodes = nodes_on_face(face, nodes, tol)


def _record_geometry_nodes(part, tag_to_node, element_size):
    '''Remember which mesh nodes lie on each vertex, line and face.'''
    g = _get_gmsh()
    for group in (part.vertices, part.lines, part.faces):
        for obj in group.values():
            obj._mesh_nodes = []
    for face in part.faces.values():
        face.gmsh_surface_tag = None
    part.gmsh_face_map = {}
    scope = getattr(part, 'view_scope', None) or {}
    if scope.get('max') and scope.get('min'):
        diag = float(np.linalg.norm(np.array(scope['max']) - np.array(scope['min'])))
    else:
        diag = 1.0
    tol = max(float(element_size), 1.0e-3 * max(diag, 1.0), 1.0e-6)

    def cloud_of(nodes):
        return np.asarray([_node_point(node) for node in nodes], dtype=float)

    point_groups = []
    for dim, tag in g.model.getEntities(0):
        nodes = _entity_nodes(tag_to_node, dim, tag)
        if nodes:
            point_groups.append((int(tag), nodes, cloud_of(nodes)))
    point_targets = []
    for key, vert in part.vertices.items():
        p = vert.point
        point_targets.append((key, vert, np.asarray([[p.x(), p.y(), p.z()]], dtype=float)))
    for _tag, _obj in _assign_nearest(point_groups, point_targets, tol):
        pass

    curve_groups = []
    for dim, tag in g.model.getEntities(1):
        nodes = _entity_nodes(tag_to_node, dim, tag)
        if len(nodes) >= 2:
            curve_groups.append((int(tag), nodes, cloud_of(nodes)))
    curve_targets = []
    for key, line in part.lines.items():
        samples = _line_samples(line)
        if len(samples) < 2:
            continue
        curve_targets.append((key, line, samples))
    matched_curves = list(_assign_nearest(curve_groups, curve_targets, tol))
    left_curves, left_lines = _leftover_matches(curve_groups, curve_targets, matched_curves)
    if left_curves and left_lines:
        list(_assign_nearest(left_curves, left_lines, tol, _line_match_score))

    face_groups = []
    for dim, tag in g.model.getEntities(2):
        nodes = _entity_nodes(tag_to_node, dim, tag)
        if len(nodes) >= 3:
            face_groups.append((int(tag), nodes, cloud_of(nodes)))
    face_targets = []
    for key, face in part.faces.items():
        samples = _face_surface_samples(face)
        if len(samples) < 3:
            continue
        face_targets.append((key, face, samples))
    matched_faces = list(_assign_nearest(face_groups, face_targets, tol))
    left_faces, left_targets = _leftover_matches(face_groups, face_targets, matched_faces)
    if left_faces and left_targets:
        matched_faces.extend(_assign_nearest(left_faces, left_targets, tol, _face_match_score))
    for tag, face in matched_faces:
        face.gmsh_surface_tag = int(tag)
        part.gmsh_face_map[face.number] = int(tag)
    _fill_unmatched_geometry_nodes(part, tag_to_node, element_size)


def mesh_part_with_gmsh(part, element_order=1, global_element_size=None, progress_cb=None):
    '''
Mesh one part from its STEP file.

element_order 1 is TET4N, 2 is TET10N.
Seeded lines, vertices and faces control the size locally.
Everything else uses global_element_size.
'''
    g = _get_gmsh()
    step_path = getattr(part, 'step_source_path', None)
    if not step_path or not os.path.isfile(step_path):
        raise FileNotFoundError(
            'Part "%s" has no STEP file. Import the geometry before meshing.' % part.name)

    if global_element_size is None:
        scope = getattr(part, 'view_scope', None)
        if scope:
            diag = float(np.linalg.norm(np.array(scope['max']) - np.array(scope['min'])))
            global_element_size = max(diag / 20., 1e-3)
        else:
            global_element_size = 5.
    global_element_size = float(global_element_size)
    controls = _collect_size_controls(part, global_element_size)
    order_label = 'TET10N' if element_order >= 2 else 'TET4N'

    try:
        if g.isInitialized():
            g.finalize()
    except Exception:
        pass
    g.initialize()
    try:
        g.option.setNumber('General.Terminal', 0)
        g.option.setNumber('General.Verbosity', 2)
        g.model.add(part.name or 'part')
        _report(progress_cb, 'Importing STEP for %s...' % part.name, 8)
        g.model.occ.importShapes(os.path.abspath(step_path))
        g.model.occ.synchronize()
        _report(progress_cb, 'Selecting solid...', 16)
        _select_volume(part)
        g.model.mesh.setSizeCallback(_make_size_callback(controls, global_element_size))
        g.option.setNumber('Mesh.MeshSizeMin', global_element_size * 0.05)
        g.option.setNumber('Mesh.MeshSizeMax', global_element_size * 20.)
        g.option.setNumber('Mesh.ElementOrder', 2 if element_order >= 2 else 1)
        if element_order >= 2:
            g.option.setNumber('Mesh.HighOrderOptimize', 1)
        _report(progress_cb, 'Meshing %s (%s, size %.4g)...' % (
            part.name, order_label, global_element_size), 30)
        g.model.mesh.generate(3)
        _report(progress_cb, 'Reading elements...', 92)
        mesh, tag_to_node = _gmsh_to_fem_mesh(element_order)
        _report(progress_cb, 'Recording mesh nodes on faces, lines and vertices...', 96)
        _record_geometry_nodes(part, tag_to_node, global_element_size)
        _report(progress_cb, '%s: %d nodes, %d elements.' % (
            part.name, len(mesh.nodes), len(mesh.elements)), 100)
        return mesh
    finally:
        try:
            g.finalize()
        except Exception:
            pass

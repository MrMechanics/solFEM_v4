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
    return Mesh(nodes, elements)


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
        mesh = _gmsh_to_fem_mesh(element_order)
        _report(progress_cb, '%s: %d nodes, %d elements.' % (
            part.name, len(mesh.nodes), len(mesh.elements)), 100)
        return mesh
    finally:
        try:
            g.finalize()
        except Exception:
            pass

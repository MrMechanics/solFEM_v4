# -*- coding: utf-8 -*-
"""
Volume meshing via Gmsh using STEP geometry and line seeds for local sizing.
"""

import os
import re
import numpy as np

from meshes import Mesh
from nodes import Node
from elements import GaussQuad, TET4N, TET10N
from mesh_geometry import (
    match_gmsh_surfaces_to_faces,
    populate_face_surface_meshes_from_gmsh,
)

# Gmsh is loaded on first mesh only (importing it at startup is very slow).
gmsh = None
_GMSH_IMPORT_ERROR = None


def _get_gmsh():
    """Lazy-import Gmsh (must be used from the main thread)."""
    global gmsh, _GMSH_IMPORT_ERROR
    if gmsh is not None:
        return gmsh
    try:
        import gmsh as gmsh_module
        gmsh = gmsh_module
        return gmsh
    except ImportError as exc:
        _GMSH_IMPORT_ERROR = exc
        raise ImportError(
            'Gmsh is not installed. Install with: pip install gmsh'
        ) from exc

_GAUSS = GaussQuad()

# TET10N (elements.TET10N) node order: corners 0-3, then mids on edges
# (0,1), (1,2), (2,0), (0,3), (1,3), (2,3).
# Gmsh type-11 API uses the same edge list but swaps the last two mids (1,3) vs (2,3);
# see meshio gmsh ``tetra10`` ordering and geometric checks on import.
_GMSH_TET10_TO_APP = (0, 1, 2, 3, 4, 5, 6, 7, 9, 8)


def _node_xyz_array(node):
    c = node.coord
    if isinstance(c[0], (list, tuple)):
        return np.array([float(c[0][0]), float(c[1][0]), float(c[2][0])], dtype=np.float64)
    return np.array([float(c[0]), float(c[1]), float(c[2])], dtype=np.float64)


def _tet10_mids_8_9_swapped(nodes_in_gmsh_order):
    """
    True when Gmsh mid nodes at indices 8 and 9 are reversed vs TET10N.

    *nodes_in_gmsh_order* is ten Node objects in raw Gmsh connectivity order.
    """
    if len(nodes_in_gmsh_order) != 10:
        return False
    c = [_node_xyz_array(n) for n in nodes_in_gmsh_order[:4]]
    n8 = _node_xyz_array(nodes_in_gmsh_order[8])
    n9 = _node_xyz_array(nodes_in_gmsh_order[9])
    mid13 = (c[1] + c[3]) * 0.5
    mid23 = (c[2] + c[3]) * 0.5
    tol = 1e-9
    span = float(np.linalg.norm(c[1] - c[0]) + np.linalg.norm(c[2] - c[0]) + np.linalg.norm(c[3] - c[0]))
    atol = max(1e-9, 1e-6 * span)

    d8_13 = float(np.linalg.norm(n8 - mid13))
    d8_23 = float(np.linalg.norm(n8 - mid23))
    d9_13 = float(np.linalg.norm(n9 - mid13))
    d9_23 = float(np.linalg.norm(n9 - mid23))
    # Correct: n8 on (1,3), n9 on (2,3)
    ok = d8_13 <= d8_23 + atol and d9_23 <= d9_13 + atol
    return not ok


def _require_gmsh():
    return _get_gmsh()


def _notify(progress_cb, log_line=None, percent=None, status=None):
    if progress_cb is None:
        return
    try:
        progress_cb(log_line=log_line, percent=percent, status=status)
    except TypeError:
        if status:
            progress_cb(status)
        elif log_line:
            progress_cb(log_line)


def _report(progress_cb, message, percent=None, echo_terminal=False):
    """Send status to the UI callback; terminal output only if requested."""
    text = str(message).strip()
    if not text:
        return
    if echo_terminal:
        print('\n\t[Gmsh] %s' % text, flush=True)
    _notify(progress_cb, log_line=text, percent=percent)


def _enable_gmsh_logging(ui_mode=True):
    """Capture Gmsh messages in the logger (not the terminal when ui_mode)."""
    g = _get_gmsh()
    g.option.setNumber('General.Terminal', 0 if ui_mode else 1)
    g.option.setNumber('General.Verbosity', 4 if ui_mode else 5)
    try:
        g.logger.start()
    except Exception:
        pass


def _logger_entry_text(entry):
    if isinstance(entry, (list, tuple)) and len(entry) >= 2:
        return str(entry[1]).strip()
    return str(entry).strip()


def _compact_gmsh_line(line):
    line = re.sub(r'\s+', ' ', line).strip()
    if len(line) > 120:
        line = line[:117] + '...'
    return line


def _interesting_gmsh_line(line):
    if not line:
        return False
    if re.search(r'\[\s*\d+%\]', line):
        return True
    keys = (
        'Meshing 1D', 'Meshing 2D', 'Meshing 3D',
        'Done meshing', 'Optimizing', 'Tetrahedrizing',
        'Meshing curve', 'Meshing surface',
        'nodes ', 'elements', '3D Meshing', 'refinement',
    )
    return any(k in line for k in keys)


def _flush_gmsh_log(progress_cb=None, percent_base=0, percent_span=0):
    """Push new logger lines to the UI and map [N%] tags into overall progress."""
    g = _get_gmsh()
    try:
        entries = g.logger.get()
    except Exception:
        return
    if not entries:
        return
    last_percent = None
    for entry in entries:
        line = _compact_gmsh_line(_logger_entry_text(entry))
        if not line or not _interesting_gmsh_line(line):
            continue
        sub_pct = None
        m = re.search(r'\[\s*(\d+)%\]', line)
        if m:
            sub_pct = int(m.group(1))
            last_percent = percent_base + int(percent_span * sub_pct / 100.0)
        if progress_cb is not None:
            _notify(
                progress_cb,
                log_line=line,
                percent=last_percent if last_percent is not None else None,
            )
    try:
        g.logger.stop()
        g.logger.start()
    except Exception:
        pass


def _generate_volume_mesh(g, progress_cb, element_order):
    '''Run 1D → 2D → 3D meshing with progress updates between stages.'''
    _report(progress_cb, 'Meshing boundary curves (1D)...', percent=28)
    g.model.mesh.generate(1)
    _flush_gmsh_log(progress_cb, percent_base=28, percent_span=17)

    _report(progress_cb, 'Meshing surfaces (2D)...', percent=48)
    g.model.mesh.generate(2)
    _flush_gmsh_log(progress_cb, percent_base=48, percent_span=17)

    _report(progress_cb, 'Meshing volume (3D)...', percent=68)
    g.model.mesh.generate(3)
    _flush_gmsh_log(progress_cb, percent_base=68, percent_span=27)


def _line_has_seeds(line):
    seeds = getattr(line, 'seeds', None)
    if seeds is None:
        return False
    try:
        return len(seeds) > 0
    except TypeError:
        return False


def _collect_seed_size_controls(part, default_lc):
    """Build (x, y, z, target_lc) samples from line seeds."""
    controls = []
    for line in part.lines.values():
        if not _line_has_seeds(line):
            continue
        seeds = np.asarray(line.seeds, dtype=np.float64)
        if seeds.ndim != 2 or seeds.shape[1] < 3:
            continue
        n = len(seeds)
        for i in range(n):
            if n == 1:
                h = float(default_lc)
            elif i == 0:
                h = float(np.linalg.norm(seeds[1] - seeds[0]))
            elif i == n - 1:
                h = float(np.linalg.norm(seeds[i] - seeds[i - 1]))
            else:
                h = 0.5 * (
                    np.linalg.norm(seeds[i] - seeds[i - 1])
                    + np.linalg.norm(seeds[i + 1] - seeds[i])
                )
            h = max(h, float(default_lc) * 0.05)
            controls.append((float(seeds[i, 0]), float(seeds[i, 1]), float(seeds[i, 2]), h))
    return controls


def _make_size_callback(controls, default_lc, blend_factor=3.0):
    if not controls:
        return lambda dim, tag, x, y, z, lc: float(default_lc)

    pts = np.array([[c[0], c[1], c[2]] for c in controls], dtype=np.float64)
    hs = np.array([c[3] for c in controls], dtype=np.float64)
    default_lc = float(default_lc)
    blend_factor = float(blend_factor)

    def callback(dim, tag, x, y, z, lc):
        p = np.array([x, y, z], dtype=np.float64)
        d2 = np.sum((pts - p) ** 2, axis=1)
        i = int(np.argmin(d2))
        d = float(np.sqrt(d2[i]))
        h_target = float(hs[i])
        if d < 1e-12:
            return h_target
        if d < blend_factor * h_target:
            return h_target
        return default_lc

    return callback


def _part_centroid(part):
    if getattr(part, 'step_body_bbox', None):
        b = part.step_body_bbox
        mn, mx = b['min'], b['max']
        return (
            0.5 * (mn[0] + mx[0]),
            0.5 * (mn[1] + mx[1]),
            0.5 * (mn[2] + mx[2]),
        )
    scope = getattr(part, 'view_scope', None)
    if scope:
        mn, mx = scope['min'], scope['max']
        return (
            0.5 * (mn[0] + mx[0]),
            0.5 * (mn[1] + mx[1]),
            0.5 * (mn[2] + mx[2]),
        )
    return (0.0, 0.0, 0.0)


def _select_volume_to_mesh(part):
    """Return (dim, tag) of the 3D entity to mesh, removing other volumes if needed."""
    g = _get_gmsh()
    volumes = g.model.getEntities(3)
    if not volumes:
        raise RuntimeError('No solid volumes found in STEP geometry.')

    if len(volumes) == 1:
        return volumes[0]

    cx, cy, cz = _part_centroid(part)
    margin = 0.0
    if getattr(part, 'step_body_bbox', None):
        bb = part.step_body_bbox
        sx = bb['max'][0] - bb['min'][0]
        sy = bb['max'][1] - bb['min'][1]
        sz = bb['max'][2] - bb['min'][2]
        margin = 0.05 * max(sx, sy, sz, 1e-6)

    candidates = []
    for dim, tag in volumes:
        try:
            xmin, ymin, zmin, xmax, ymax, zmax = g.model.occ.getBoundingBox(dim, tag)
        except Exception:
            continue
        if xmin <= cx <= xmax and ymin <= cy <= ymax and zmin <= cz <= zmax:
            candidates.append((dim, tag))

    if len(candidates) == 1:
        keep = candidates[0]
    elif candidates:
        # Closest bbox center to part centroid
        best = None
        best_d = None
        for dim, tag in candidates:
            xmin, ymin, zmin, xmax, ymax, zmax = g.model.occ.getBoundingBox(dim, tag)
            cc = (
                0.5 * (xmin + xmax),
                0.5 * (ymin + ymax),
                0.5 * (zmin + zmax),
            )
            d = (cc[0] - cx) ** 2 + (cc[1] - cy) ** 2 + (cc[2] - cz) ** 2
            if best_d is None or d < best_d:
                best_d = d
                best = (dim, tag)
        keep = best
    else:
        # Fallback: volume whose bbox overlaps part view_scope most
        scope = getattr(part, 'view_scope', None)
        if scope:
            part_bb = {'min': scope['min'], 'max': scope['max']}
            best = None
            best_vol = -1.0
            for dim, tag in volumes:
                xmin, ymin, zmin, xmax, ymax, zmax = g.model.occ.getBoundingBox(dim, tag)
                ixmin = max(xmin, part_bb['min'][0])
                iymin = max(ymin, part_bb['min'][1])
                izmin = max(zmin, part_bb['min'][2])
                ixmax = min(xmax, part_bb['max'][0])
                iymax = min(ymax, part_bb['max'][1])
                izmax = min(zmax, part_bb['max'][2])
                if ixmax <= ixmin or iymax <= iymin or izmax <= izmin:
                    continue
                vol = (ixmax - ixmin) * (iymax - iymin) * (izmax - izmin)
                if vol > best_vol:
                    best_vol = vol
                    best = (dim, tag)
            keep = best

    if keep is None:
        keep = volumes[0]

    for dim, tag in volumes:
        if (dim, tag) != keep:
            g.model.occ.remove([(dim, tag)])
    g.model.occ.synchronize()
    return keep


def _gmsh_to_fem_mesh(element_order):
    """Read the current Gmsh model mesh into application Mesh / TET4N / TET10N."""
    g = _get_gmsh()
    node_tags, coord_flat, _ = g.model.mesh.getNodes()
    if len(node_tags) == 0:
        raise RuntimeError('Gmsh produced no nodes.')

    coords = np.asarray(coord_flat, dtype=np.float64).reshape(-1, 3)
    tag_to_index = {}
    nodes = {}
    for i, tag in enumerate(node_tags):
        tag = int(tag)
        tag_to_index[tag] = i
        nodes[tag] = Node(tag, coords[i, 0], coords[i, 1], coords[i, 2])

    wanted_type = 11 if element_order >= 2 else 4
    elem_types, elem_tags, elem_node_tags = g.model.mesh.getElements(dim=3)
    elements = {}
    elem_id = 1
    n_per = 10 if element_order >= 2 else 4

    for etype, etags, enodes in zip(elem_types, elem_tags, elem_node_tags):
        if int(etype) != wanted_type:
            continue
        enodes = np.asarray(enodes, dtype=np.int64).reshape(-1, n_per)
        for j, etag in enumerate(etags):
            ntags = enodes[j]
            if element_order >= 2:
                raw_nodes = [nodes[int(ntags[k])] for k in range(10)]
                perm = _GMSH_TET10_TO_APP
                if not _tet10_mids_8_9_swapped(raw_nodes):
                    perm = (0, 1, 2, 3, 4, 5, 6, 7, 8, 9)
                el_nodes = [raw_nodes[perm[k]] for k in range(10)]
                elements[elem_id] = TET10N(elem_id, None, el_nodes, _GAUSS)
            else:
                el_nodes = [nodes[int(ntags[k])] for k in range(4)]
                elements[elem_id] = TET4N(elem_id, None, el_nodes)
            elem_id += 1

    if not elements:
        raise RuntimeError(
            'Gmsh produced no 3D tetrahedra (order %d). Check that the part is a closed solid.'
            % (2 if element_order >= 2 else 1)
        )

    return Mesh(nodes, elements)


def mesh_part_with_gmsh(
    part,
    element_order=1,
    global_element_size=None,
    progress_cb=None,
    gmsh_verbose=True,
):
    """
    Mesh ``part`` with Gmsh from ``part.step_source_path`` and line seeds.

    Parameters
    ----------
    part : Part
    element_order : int
        1 for TET4, 2 for TET10.
    global_element_size : float or None
        Fallback characteristic length; inferred from seeds or part size if None.
    progress_cb : callable or None
        Optional UI callback: ``progress_cb(log_line=..., percent=..., status=...)``.
    gmsh_verbose : bool
        If True, also echo major steps to the terminal (logger stays off terminal).

    Returns
    -------
    Mesh
    """
    g = _require_gmsh()

    step_path = getattr(part, 'step_source_path', None)
    if not step_path or not os.path.isfile(step_path):
        raise FileNotFoundError(
            'Part has no STEP source file. Import geometry from a STEP file before volume meshing.'
        )

    controls = _collect_seed_size_controls(part, global_element_size or 1.0)
    if global_element_size is None:
        if controls:
            global_element_size = float(np.median([c[3] for c in controls]))
        else:
            scope = getattr(part, 'view_scope', None)
            if scope:
                diag = np.linalg.norm(
                    np.array(scope['max']) - np.array(scope['min'])
                )
                global_element_size = max(diag / 20.0, 1e-3)
            else:
                global_element_size = 5.0
    global_element_size = float(global_element_size)
    order_label = 'TET10' if element_order >= 2 else 'TET4'
    ui_mode = progress_cb is not None
    _report(
        progress_cb,
        'Starting %s mesh (lc=%.4g)...' % (order_label, global_element_size),
        percent=2,
        echo_terminal=gmsh_verbose,
    )

    g.initialize()
    try:
        _enable_gmsh_logging(ui_mode=ui_mode)
        g.model.add(part.name or 'part')

        _report(progress_cb, 'Importing STEP geometry...', percent=8)
        g.model.occ.importShapes(os.path.abspath(step_path))
        g.model.occ.synchronize()
        _flush_gmsh_log(progress_cb, percent_base=8, percent_span=7)

        _report(progress_cb, 'Selecting solid volume...', percent=16)
        volume_dimtag = _select_volume_to_mesh(part)
        _flush_gmsh_log(progress_cb, percent_base=16, percent_span=4)

        _report(progress_cb, 'Matching faces to Gmsh surfaces...', percent=22)
        face_map = match_gmsh_surfaces_to_faces(part, volume_dimtag)
        _report(
            progress_cb,
            'Linked %d / %d faces.' % (len(face_map), len(part.faces)),
            percent=26,
        )

        callback = _make_size_callback(controls, global_element_size)
        g.model.mesh.setSizeCallback(callback)

        g.option.setNumber('Mesh.ElementOrder', 2 if element_order >= 2 else 1)
        if element_order >= 2:
            g.option.setNumber('Mesh.HighOrderOptimize', 2)
        g.option.setNumber('Mesh.CharacteristicLengthMin', global_element_size * 0.05)
        g.option.setNumber('Mesh.CharacteristicLengthMax', global_element_size * 20.0)

        _generate_volume_mesh(g, progress_cb, element_order)

        _report(progress_cb, 'Reading volume elements...', percent=96)
        mesh = _gmsh_to_fem_mesh(element_order)
        part.mesh = mesh
        _report(
            progress_cb,
            '%d nodes, %d elements.' % (len(mesh.nodes), len(mesh.elements)),
            percent=98,
        )

        _report(progress_cb, 'Extracting surface meshes...', percent=99)
        populate_face_surface_meshes_from_gmsh(part, element_order)
    finally:
        try:
            g.logger.stop()
        except Exception:
            pass
        g.finalize()

    _report(progress_cb, 'Meshing finished.', percent=100, echo_terminal=gmsh_verbose)
    return mesh


def boundary_edges_from_volume_mesh(mesh):
    """Unique corner edges on the exterior skin of a tet volume mesh."""
    tris = boundary_triangles_from_mesh(mesh)
    edges = set()
    for a, b, c in tris:
        for i, j in ((a, b), (b, c), (c, a)):
            edges.add((min(i, j), max(i, j)))
    return edges


def boundary_triangles_from_mesh(mesh):
    """
    Return list of (n1, n2, n3) node numbers for exterior triangular faces of the volume mesh.
    """
    face_count = {}
    face_orient = {}

    def _add_face(a, b, c):
        key = tuple(sorted((a, b, c)))
        face_count[key] = face_count.get(key, 0) + 1
        if key not in face_orient:
            face_orient[key] = (a, b, c)

    for el in mesh.elements.values():
        et = getattr(el, 'type', '')
        if et == 'TET4N':
            n = [nd.number for nd in el.nodes[:4]]
            _add_face(n[0], n[1], n[2])
            _add_face(n[0], n[1], n[3])
            _add_face(n[0], n[2], n[3])
            _add_face(n[1], n[2], n[3])
        elif et == 'TET10N':
            n = [nd.number for nd in el.nodes[:4]]
            _add_face(n[0], n[1], n[2])
            _add_face(n[0], n[1], n[3])
            _add_face(n[0], n[2], n[3])
            _add_face(n[1], n[2], n[3])
        elif et in ('HEX8N', 'HEX20N', 'TRI3N', 'TRI6N', 'QUAD4N', 'QUAD8N'):
            from results import element_facenodes
            nnums = [int(nd.number) for nd in el.nodes]
            for face in element_facenodes(et):
                if len(face) < 3:
                    continue
                _add_face(
                    nnums[face[0]], nnums[face[1]], nnums[face[2]])

    return [face_orient[k] for k, v in face_count.items() if v == 1]


# Local node indices belonging to each TET10N corner face (corners + mids).
_TET10_FACE_NODE_SETS = (
    frozenset((0, 1, 2, 4, 5, 6)),
    frozenset((0, 1, 3, 4, 7, 8)),
    frozenset((0, 2, 3, 6, 7, 9)),
    frozenset((1, 2, 3, 5, 8, 9)),
)
_TET10_CORNER_FACES = ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3))


def _corner_face_keys_for_element(el):
    """Four sorted corner-node keys for a tet element."""
    n = [int(nd.number) for nd in el.nodes[:4]]
    return [tuple(sorted((n[a], n[b], n[c]))) for a, b, c in _TET10_CORNER_FACES]


def boundary_skin_node_triangles(mesh, facenodes_fn=None):
    """
    Exterior skin triangles as global node-number triples.

    Uses linear corner faces for boundary detection; TET10N faces are
    subdivided with mid-edge nodes (legacy viewFEM / stress contours).
    """
    if facenodes_fn is None:
        from results import element_facenodes as facenodes_fn

    face_count = {}
    for el in mesh.elements.values():
        if getattr(el, 'type', '') not in ('TET4N', 'TET10N'):
            continue
        for key in _corner_face_keys_for_element(el):
            face_count[key] = face_count.get(key, 0) + 1
    boundary_corner_keys = {k for k, v in face_count.items() if v == 1}

    skin = []
    for el in mesh.elements.values():
        et = getattr(el, 'type', '')
        if et == 'TET4N':
            for a, b, c in _TET10_CORNER_FACES:
                ids = [int(el.nodes[i].number) for i in (a, b, c)]
                key = tuple(sorted(ids))
                if key in boundary_corner_keys:
                    skin.append((ids[0], ids[1], ids[2]))
        elif et == 'TET10N':
            for local_triple in facenodes_fn(et):
                for corner_loc, node_set in zip(
                        _TET10_CORNER_FACES, _TET10_FACE_NODE_SETS):
                    if not all(idx in node_set for idx in local_triple):
                        continue
                    corner_ids = [int(el.nodes[i].number) for i in corner_loc]
                    if tuple(sorted(corner_ids)) not in boundary_corner_keys:
                        break
                    skin.append(tuple(
                        int(el.nodes[i].number) for i in local_triple))
                    break
    has_volume_hex = any(
        getattr(el, 'type', '') in ('HEX8N', 'HEX20N')
        for el in mesh.elements.values())
    has_2d = any(
        getattr(el, 'type', '') in ('TRI3N', 'TRI6N', 'QUAD4N', 'QUAD8N')
        for el in mesh.elements.values())
    if has_volume_hex or has_2d:
        seen = set(skin)
        for tri in boundary_triangles_from_mesh(mesh):
            if tri not in seen:
                skin.append(tri)
                seen.add(tri)
    return skin


def update_part_view_bounds_from_mesh(part):
    if part.mesh is None or not part.mesh.nodes:
        return
    xs = [n.coord[0] for n in part.mesh.nodes.values()]
    ys = [n.coord[1] for n in part.mesh.nodes.values()]
    zs = [n.coord[2] for n in part.mesh.nodes.values()]
    part.x_min, part.x_max = min(xs), max(xs)
    part.y_min, part.y_max = min(ys), max(ys)
    part.z_min, part.z_max = min(zs), max(zs)
    part.view_scope = {
        'max': [part.x_max, part.y_max, part.z_max],
        'min': [part.x_min, part.y_min, part.z_min],
    }
    part.view_radius = max(
        part.x_max - part.x_min,
        part.y_max - part.y_min,
        part.z_max - part.z_min,
    ) * 0.5

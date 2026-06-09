# -*- coding: utf-8 -*-
"""
Terminal printouts for Node/Element Info and Measure toolbar actions.
"""

from __future__ import annotations

import math

import numpy as np

from nodes import node_xyz


def _print_header(title):
    print('\n\t--- %s ---' % title)


def _print_line(msg):
    print('\t%s' % msg)


def _instance_for_part(model, part_name):
    return model.instance_id_for_part(part_name) if part_name else None


def _world_xyz(model, xyz, instance_id=None):
    if instance_id is None:
        return float(xyz[0]), float(xyz[1]), float(xyz[2])
    inst = model._part_instance_by_id(instance_id)
    if inst is None or getattr(inst, 'transform', None) is None:
        return float(xyz[0]), float(xyz[1]), float(xyz[2])
    from constraint_display import transform_point_column_major
    return transform_point_column_major(inst.transform.m, tuple(xyz))


def _node_world_xyz(model, node, instance_id=None):
    return _world_xyz(model, node_xyz(node), instance_id=instance_id)


def _point3d_xyz(pt):
    if hasattr(pt, 'x'):
        return float(pt.x()), float(pt.y()), float(pt.z())
    return float(pt[0]), float(pt[1]), float(pt[2])


def _distance(a, b):
    return float(np.linalg.norm(np.array(b, dtype=np.float64) - np.array(a, dtype=np.float64)))


def _triangle_area(p1, p2, p3):
    a = np.asarray(p1, dtype=np.float64)
    b = np.asarray(p2, dtype=np.float64)
    c = np.asarray(p3, dtype=np.float64)
    return 0.5 * float(np.linalg.norm(np.cross(b - a, c - a)))


def _tet_volume(p0, p1, p2, p3):
    a = np.asarray(p0, dtype=np.float64)
    b = np.asarray(p1, dtype=np.float64)
    c = np.asarray(p2, dtype=np.float64)
    d = np.asarray(p3, dtype=np.float64)
    return abs(float(np.linalg.det(np.column_stack([b - a, c - a, d - a])))) / 6.0


def _element_volume(el):
    et = getattr(el, 'type', '')
    if et not in ('TET4N', 'TET10N'):
        return None
    try:
        corners = [node_xyz(n) for n in el.nodes[:4]]
    except (AttributeError, TypeError, IndexError):
        return None
    if len(corners) < 4:
        return None
    return _tet_volume(*corners)


def _face_area(face):
    area = 0.0
    gm = getattr(face, 'g_mesh', None) or {}
    nodes = gm.get('nodes') or {}
    for tri in (gm.get('elements') or {}).values():
        if len(tri) < 3:
            continue
        try:
            p1 = nodes[int(tri[0])]
            p2 = nodes[int(tri[1])]
            p3 = nodes[int(tri[2])]
        except (KeyError, TypeError, ValueError):
            continue
        area += _triangle_area(p1, p2, p3)
    if area > 0.0:
        return area
    fm = getattr(face, 'mesh', None) or {}
    fnodes = fm.get('nodes') or {}
    for tri in (fm.get('elements') or {}).values():
        if len(tri) < 3:
            continue
        try:
            p1 = fnodes[int(tri[0])]
            p2 = fnodes[int(tri[1])]
            p3 = fnodes[int(tri[2])]
        except (KeyError, TypeError, ValueError):
            continue
        area += _triangle_area(p1, p2, p3)
    if area > 0.0:
        return area
    pts = getattr(face, 'points', None)
    if pts is not None and len(pts) >= 3:
        c = np.mean(np.asarray(pts, dtype=np.float64), axis=0)
        for i in range(len(pts)):
            p1 = np.asarray(pts[i], dtype=np.float64)
            p2 = np.asarray(pts[(i + 1) % len(pts)], dtype=np.float64)
            area += _triangle_area(c, p1, p2)
    return area


def _polyline_path_length(line):
    pts = getattr(line, 'points', None) or []
    if len(pts) < 2:
        return 0.0
    total = 0.0
    for i in range(len(pts) - 1):
        p1 = _point3d_xyz(pts[i])
        p2 = _point3d_xyz(pts[i + 1])
        total += _distance(p1, p2)
    return total


def _line_measurements(line):
    out = []
    ltype = getattr(line, 'type', 'line')
    path_len = _polyline_path_length(line)
    if path_len > 0.0:
        out.append(('path length', path_len))
    if ltype == 'line' and len(getattr(line, 'points', []) or []) == 2:
        stored = float(getattr(line, 'length', 0.0) or 0.0)
        if stored > 0.0 and abs(stored - path_len) > 1e-9 * max(stored, path_len, 1.0):
            out.append(('stored length', stored))
    elif getattr(line, 'length', None):
        stored = float(line.length)
        if stored > 0.0 and (path_len <= 0.0 or abs(stored - path_len) > 1e-6):
            out.append(('arc/curve length', stored))
    if ltype == 'arc':
        r = getattr(line, 'radius', None)
        if r is not None:
            r = float(r)
            out.append(('radius', r))
            out.append(('diameter', 2.0 * r))
    elif ltype == 'ellipse':
        r1 = getattr(line, 'major_radius', None)
        r2 = getattr(line, 'minor_radius', None)
        if r1 is not None:
            r1 = float(r1)
            out.append(('major radius', r1))
            out.append(('major diameter', 2.0 * r1))
        if r2 is not None:
            r2 = float(r2)
            out.append(('minor radius', r2))
            out.append(('minor diameter', 2.0 * r2))
    pts = getattr(line, 'points', []) or []
    if len(pts) >= 2:
        chord = _distance(_point3d_xyz(pts[0]), _point3d_xyz(pts[-1]))
        out.append(('chord length', chord))
    return out


def _part_mesh_volume(part):
    if part is None or part.mesh is None:
        return None, 0
    vol = 0.0
    n = 0
    for el in part.mesh.elements.values():
        v = _element_volume(el)
        if v is None:
            continue
        vol += v
        n += 1
    return vol, n


def _resolve_face_selection_entry(model, key, face):
    if isinstance(key, tuple) and len(key) >= 2:
        iid, fid = key[0], int(key[1])
        inst = model._part_instance_by_id(iid) if hasattr(model, '_part_instance_by_id') else None
        pname = inst.part_name if inst is not None else None
    else:
        iid = getattr(model, 'selected_geometry_instance_id', None)
        if iid is None and model.currentPart is not None:
            iid = model.instance_id_for_part(model.currentPart.name)
        fid = int(key)
        pname = model.currentPart.name if model.currentPart is not None else None
    part = model.parts.get(pname) if pname else None
    return iid, fid, pname, part, face


def _touchlock_refs_for_face(model, part_name, face_id, instance_id=None):
    '''Return list of dicts describing TouchLock constraints using this face.'''
    refs = []
    for tc in getattr(model, 'constraints', {}).values():
        if getattr(tc, 'type', '') != 'TouchLock':
            continue
        geom = tc.geometry or {}
        for side_key, ns_list_attr in (('side_a', 'nodeset1'), ('side_b', 'nodeset2')):
            side = geom.get(side_key) or {}
            if side.get('part_name') != part_name:
                continue
            if int(side.get('face_id', -1)) != int(face_id):
                continue
            if instance_id is not None and side.get('instance_id') != instance_id:
                continue
            ns_name = side.get('nodeset_name')
            stored = list(getattr(tc, ns_list_attr, []) or [])
            if ns_name and part_name in model.parts:
                from_part = model.parts[part_name].nodesets.get(ns_name)
                if from_part is not None:
                    stored = list(from_part)
            refs.append({
                'constraint': tc.name,
                'side': side_key,
                'nodeset_name': ns_name,
                'nodes': sorted(int(n) for n in stored),
                'tolerance': float(getattr(tc, 'tolerance', 0.0)),
                'method': str(getattr(tc, 'method', 'lagrange')),
                'preview_pairs': getattr(tc, 'preview_pair_count', None),
            })
    return refs


def _nodes_on_face_for_debug(part, face):
    from mesh_geometry import (
        _nodes_on_face_from_face_mesh,
        _nodes_on_face_projection,
        nodes_on_face,
        nodes_on_face_strict,
    )

    from_fm = _nodes_on_face_from_face_mesh(part, face)
    projected = _nodes_on_face_projection(part, face, allow_nearest_fallback=False)
    strict = nodes_on_face_strict(part, face)
    loose = nodes_on_face(part, face)
    how = (
        'volume boundary + face.mesh (strict projection); '
        '%d from face.mesh, %d from volume skin, %d union'
        % (len(from_fm), len(projected), len(strict))
    )
    return strict, how, from_fm, projected, loose


def _print_face_mesh_nodes(model):
    '''Print volume-mesh node ids on each selected CAD face (for TouchLock / .sol checks).'''
    if not getattr(model, 'facesSelected', False) or not model.selected_faces:
        return False
    printed_any = False
    for key, face in sorted(model.selected_faces.items(), key=lambda kv: str(kv[0])):
        iid, fid, pname, part, face_obj = _resolve_face_selection_entry(model, key, face)
        _print_header('Face mesh nodes')
        if isinstance(key, tuple) and len(key) >= 2:
            _print_line('instance: %s  face: %s' % (key[0], key[1]))
        else:
            _print_line('face: %s' % key)
        if pname:
            _print_line('part: %s' % pname)
        stable = getattr(face_obj, 'stable_id', fid)
        if stable is not None and str(stable) != str(fid):
            _print_line('face stable_id: %s' % stable)
        if part is None:
            _print_line('part not found.')
            printed_any = True
            continue
        if not part.mesh or not part.mesh.nodes:
            _print_line('part has no volume mesh — mesh the part first.')
            printed_any = True
            continue
        node_ids, how, from_fm, projected, loose = _nodes_on_face_for_debug(
            part, face_obj)
        _print_line('extraction: %s' % how)
        _print_line('nodes for TouchLock (union, strict): %d' % len(node_ids))
        if len(loose) != len(node_ids):
            _print_line('nodes with loose projection fallback: %d' % len(loose))
        if node_ids:
            _print_line('node numbers (part-local mesh ids):')
            _print_line('  %s' % ', '.join(str(n) for n in node_ids))
        fm = getattr(face_obj, 'mesh', None) or {}
        fm_n = len(fm.get('nodes') or {})
        fm_e = len(fm.get('elements') or {})
        if fm_n or fm_e:
            _print_line('face.mesh: %d nodes, %d triangles' % (fm_n, fm_e))
        for ref in _touchlock_refs_for_face(model, pname, fid, iid):
            n_stored = len(ref['nodes'])
            preview = ref['preview_pairs']
            preview_s = str(preview) if preview is not None else 'n/a'
            _print_line(
                'TouchLock %s (%s): nodeset "%s", %d nodes in stored nodeset '
                '(all interface nodes, not paired-only), tol %g, %s'
                % (
                    ref['constraint'],
                    ref['side'],
                    ref['nodeset_name'] or '?',
                    n_stored,
                    ref['tolerance'],
                    ref['method'],
                ))
            _print_line(
                '  preview at creation: %s pair(s); pairing runs in the solver'
                % preview_s)
            if ref['nodes'] and set(ref['nodes']) != set(node_ids):
                _print_line(
                    '  stored nodeset differs from current extraction (%d vs %d) — '
                    'delete and recreate TouchLock, or remesh, to refresh'
                    % (n_stored, len(node_ids)))
        _print_line(
            'TouchLock uses two full face nodesets; nearest-neighbor pairing is '
            'applied in the solver. .sol SET_NODES lists merged global ids.')
        printed_any = True
    return printed_any


def print_node_element_info(model):
    """Print node and/or element selection details to the terminal."""
    printed = False
    if _print_face_mesh_nodes(model):
        printed = True
    if model.nodesSelected and model.selected_nodes:
        _print_header('Selected nodes')
        ids = sorted(model.selected_nodes.keys())
        _print_line('count: %d' % len(ids))
        _print_line('node numbers: %s' % ', '.join(str(i) for i in ids))
        printed = True
    if model.elementsSelected and model.selected_elements:
        _print_header('Selected elements')
        for eid in sorted(model.selected_elements.keys()):
            el = model.selected_elements[eid]
            et = getattr(el, 'type', '?')
            try:
                nnums = [int(n.number) for n in el.nodes]
            except AttributeError:
                nnums = []
            _print_line('element %s: type %s, nodes [%s]' % (
                eid, et, ', '.join(str(n) for n in nnums)))
        printed = True
    if not printed:
        _print_header('Node/Element Info')
        _print_line('Nothing selected.')
        _print_line(
            'Select mesh nodes/elements, or select face(s) on a meshed part '
            '(geometry or mesh view) to list face nodes.')


def print_measurements(model):
    """Print geometry/mesh measurements for the current selection."""
    any_out = False
    inst_mesh = getattr(model, 'selected_mesh_instance_id', None)

    if model.nodesSelected and model.selected_nodes:
        _print_header('Nodes')
        ids = sorted(model.selected_nodes.keys())
        _print_line('count: %d' % len(ids))
        if len(ids) == 2:
            n1 = model.selected_nodes[ids[0]]
            n2 = model.selected_nodes[ids[1]]
            p1 = _node_world_xyz(model, n1, instance_id=inst_mesh)
            p2 = _node_world_xyz(model, n2, instance_id=inst_mesh)
            d = _distance(p1, p2)
            _print_line('node %s: (%.6g, %.6g, %.6g)' % (ids[0], p1[0], p1[1], p1[2]))
            _print_line('node %s: (%.6g, %.6g, %.6g)' % (ids[1], p2[0], p2[1], p2[2]))
            _print_line('distance: %.6g' % d)
        elif len(ids) > 2:
            coords = []
            for nid in ids:
                c = _node_world_xyz(model, model.selected_nodes[nid], instance_id=inst_mesh)
                coords.append(c)
                _print_line('node %s: (%.6g, %.6g, %.6g)' % (nid, c[0], c[1], c[2]))
            cmin = np.min(coords, axis=0)
            cmax = np.max(coords, axis=0)
            _print_line('bounding box diagonal: %.6g' % _distance(cmin, cmax))
        else:
            c = _node_world_xyz(model, model.selected_nodes[ids[0]], instance_id=inst_mesh)
            _print_line('node %s: (%.6g, %.6g, %.6g)' % (ids[0], c[0], c[1], c[2]))
        any_out = True

    if model.elementsSelected and model.selected_elements:
        _print_header('Elements')
        total_vol = 0.0
        n_vol = 0
        for eid in sorted(model.selected_elements.keys()):
            el = model.selected_elements[eid]
            et = getattr(el, 'type', '?')
            v = _element_volume(el)
            if v is not None:
                _print_line('element %s (%s): volume %.6g' % (eid, et, v))
                total_vol += v
                n_vol += 1
            else:
                _print_line('element %s (%s): volume not available for this type' % (eid, et))
        if n_vol > 1:
            _print_line('total volume (%d tets): %.6g' % (n_vol, total_vol))
        any_out = True

    pts = list(model.selected_geometry_points.values()) if model.selected_geometry_points else []
    if len(pts) == 2:
        _print_header('Geometry points')
        p1 = _point3d_xyz(pts[0])
        p2 = _point3d_xyz(pts[1])
        iid = getattr(model, 'selected_geometry_instance_id', None)
        if iid:
            p1 = _world_xyz(model, p1, instance_id=iid)
            p2 = _world_xyz(model, p2, instance_id=iid)
        _print_line('point 1: (%.6g, %.6g, %.6g)' % p1)
        _print_line('point 2: (%.6g, %.6g, %.6g)' % p2)
        _print_line('distance: %.6g' % _distance(p1, p2))
        any_out = True
    elif len(pts) == 1:
        _print_header('Geometry point')
        p = _point3d_xyz(pts[0])
        iid = getattr(model, 'selected_geometry_instance_id', None)
        if iid:
            p = _world_xyz(model, p, instance_id=iid)
        _print_line('coordinates: (%.6g, %.6g, %.6g)' % p)
        any_out = True

    part_pick = getattr(model, 'selectOption', None) == 'part'
    if model.linesSelected and model.selected_lines and not part_pick:
        _print_header('Lines')
        total_len = 0.0
        for lid in sorted(model.selected_lines.keys()):
            line = model.selected_lines[lid]
            _print_line('line %s (type %s):' % (lid, getattr(line, 'type', 'line')))
            for label, val in _line_measurements(line):
                _print_line('  %s: %.6g' % (label, val))
                if label in ('path length', 'arc/curve length', 'stored length'):
                    total_len += val
        if len(model.selected_lines) > 1:
            _print_line('combined path length (sum): %.6g' % total_len)
        any_out = True

    if model.facesSelected and model.selected_faces:
        _print_header('Faces')
        total_area = 0.0
        for key, face in sorted(model.selected_faces.items(), key=lambda kv: str(kv[0])):
            area = _face_area(face)
            if isinstance(key, tuple) and len(key) >= 2:
                label = 'instance %s face %s' % (key[0], key[1])
            else:
                label = 'face %s' % key
            _print_line('%s: area %.6g' % (label, area))
            total_area += area
        if len(model.selected_faces) > 1:
            _print_line('total area: %.6g' % total_area)
        any_out = True

    if getattr(model, 'selectOption', None) == 'part' and model.currentPart is not None:
        part = model.currentPart
        _print_header('Part')
        _print_line('part: %s' % part.name)
        vol, n_elem = _part_mesh_volume(part)
        if vol is not None and n_elem > 0:
            _print_line('mesh volume (%d elements): %.6g' % (n_elem, vol))
        elif part.mesh and part.mesh.elements:
            _print_line('mesh has %d elements (volume not computed for element types present)' % (
                len(part.mesh.elements)))
        else:
            scope = getattr(part, 'view_scope', None)
            if scope:
                diag = _distance(scope['min'], scope['max'])
                _print_line('no volume mesh; geometry bounding diagonal: %.6g' % diag)
            else:
                _print_line('no volume mesh available for this part')
        any_out = True

    if not any_out:
        _print_header('Measure')
        _print_line('Nothing selected to measure.')
        _print_line('Select nodes, elements, points, lines, faces, or a part (part-pick).')

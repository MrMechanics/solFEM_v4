# -*- coding: utf-8 -*-
"""
Binary .mod persistence for :class:`FEmodel` (msgpack).

Version 1: model metadata, assembly, materials, sections, analysis setup only
(parts recreated empty on load).

Version 2: adds full part geometry (lines, edges, faces, seeds) and volume
mesh (nodes, elements, nodesets, elementsets).
"""

from __future__ import annotations

import os

try:
    import msgpack
except ImportError:
    msgpack = None

MOD_FORMAT = 'finiteelement-mod'
MOD_VERSION = 2


def _require_msgpack():
    if msgpack is None:
        raise ImportError(
            'msgpack is required for .mod files. Install with: pip install msgpack')


def _matrix_to_list(m):
    if m is None:
        return None
    flat = getattr(m, 'm', m)
    return [float(x) for x in flat]


def _to_plain(obj):
    '''Recursively convert numpy scalars/arrays to JSON/msgpack-safe types.'''
    if obj is None:
        return None
    try:
        import numpy as np
        if isinstance(obj, np.ndarray):
            return obj.tolist()
        if isinstance(obj, (np.floating, np.integer)):
            return obj.item()
    except ImportError:
        pass
    if isinstance(obj, dict):
        return {_to_plain(k): _to_plain(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_to_plain(x) for x in obj]
    return obj


def _int_keys(d):
    if not d:
        return {}
    out = {}
    for k, v in d.items():
        try:
            out[int(k)] = v
        except (TypeError, ValueError):
            out[k] = v
    return out


# ---------------------------------------------------------------------------
# Part geometry / mesh serialization (v2)
# ---------------------------------------------------------------------------

def _serialize_points(points):
    return [[float(p.x()), float(p.y()), float(p.z())] for p in points]


def _serialize_line(lid, line):
    from geometries import Arc

    data = {
        'number': int(lid),
        'type': str(getattr(line, 'type', 'line')),
        'points': _serialize_points(line.points),
        'seeds': _to_plain(getattr(line, 'seeds', [])),
        'length': float(getattr(line, 'length', 0.0)),
    }
    if isinstance(line, Arc) or data['type'] == 'arc':
        center = getattr(line, 'center', None)
        axis = getattr(line, 'axis', None)
        data['arc'] = {
            'radius': float(line.radius) if line.radius is not None else None,
            'center': [center.x(), center.y(), center.z()] if center else None,
            'x_vec': [
                axis.x_vec.x(), axis.x_vec.y(), axis.x_vec.z(),
            ] if axis else None,
            'y_vec': [
                axis.y_vec.x(), axis.y_vec.y(), axis.y_vec.z(),
            ] if axis else None,
            'angle1': float(getattr(line, 'angle1', 0.0)),
            'angle2': float(getattr(line, 'angle2', 0.0)),
            'd_angle': float(getattr(line, 'd_angle', 0.0)),
        }
    return data


def _serialize_g_mesh(g_mesh):
    g_mesh = g_mesh or {}
    nodes = {}
    for k, v in (g_mesh.get('nodes') or {}).items():
        nodes[str(k)] = list(v) if hasattr(v, '__iter__') and not isinstance(v, str) else v
    elements = {}
    for k, v in (g_mesh.get('elements') or {}).items():
        elements[str(k)] = [int(x) for x in v]
    return {'nodes': nodes, 'elements': elements}


def _restore_g_mesh(gm):
    '''Restore face g_mesh with int node keys (elements reference node ids as ints).'''
    gm = gm or {}
    nodes = {}
    for k, v in (gm.get('nodes') or {}).items():
        try:
            nk = int(k)
        except (TypeError, ValueError):
            nk = k
        if hasattr(v, 'tolist'):
            nodes[nk] = v.tolist()
        else:
            nodes[nk] = list(v)
    elements = {}
    for k, v in (gm.get('elements') or {}).items():
        try:
            ek = int(k)
        except (TypeError, ValueError):
            ek = k
        elements[ek] = [int(x) for x in v]
    return {'nodes': nodes, 'elements': elements}


def _serialize_part(part):
    lines = {str(lid): _serialize_line(lid, ln) for lid, ln in part.lines.items()}

    edges = {}
    for eid, edge in part.edges.items():
        pts = getattr(edge, 'points', None)
        edge_points = None
        if pts is not None:
            try:
                edge_points = pts.tolist()
            except AttributeError:
                edge_points = _to_plain(pts)
        edges[str(eid)] = {
            'number': int(eid),
            'line_ids': [int(x) for x in edge.lines.keys()],
            'stable_id': getattr(edge, 'stable_id', None),
            'geometry_id': getattr(edge, 'geometry_id', None),
            'points': edge_points,
            'seeds': _to_plain(getattr(edge, 'seeds', [])),
        }

    faces = {}
    for fid, face in part.faces.items():
        faces[str(fid)] = {
            'number': int(fid),
            'type': str(getattr(face, 'type', 'plane')),
            'edge_ids': [int(x) for x in face.edges.keys()],
            'g_mesh': _serialize_g_mesh(getattr(face, 'g_mesh', {})),
            'stable_id': getattr(face, 'stable_id', None),
            'geometry_id': getattr(face, 'geometry_id', None),
            'gmsh_surface_tag': getattr(face, 'gmsh_surface_tag', None),
            'gmsh_physical_group': getattr(face, 'gmsh_physical_group', None),
            'points': _to_plain(getattr(face, 'points', None)),
            'centroid': _to_plain(getattr(face, 'centroid_np', None)),
        }

    mesh_blob = None
    if getattr(part, 'mesh', None) is not None and getattr(part.mesh, 'nodes', None):
        m = part.mesh
        nodes = {}
        for nid, node in m.nodes.items():
            nodes[str(nid)] = {
                'coord': [float(node.coord[0]), float(node.coord[1]), float(node.coord[2])],
                'nfs': list(getattr(node, 'NFS', [0] * 6)),
            }
        elements = {}
        for eid, el in m.elements.items():
            elements[str(eid)] = {
                'type': str(getattr(el, 'type', 'TET4N')),
                'node_ids': [int(n.number) for n in el.nodes],
                'section': el.section if isinstance(getattr(el, 'section', None), str) else None,
            }
        mesh_blob = {'nodes': nodes, 'elements': elements}

    return _to_plain({
        'geometry': {
            'lines': lines,
            'edges': edges,
            'faces': faces,
            'x_min': getattr(part, 'x_min', None),
            'x_max': getattr(part, 'x_max', None),
            'y_min': getattr(part, 'y_min', None),
            'y_max': getattr(part, 'y_max', None),
            'z_min': getattr(part, 'z_min', None),
            'z_max': getattr(part, 'z_max', None),
            'view_scope': dict(getattr(part, 'view_scope', {})),
            'view_radius': float(getattr(part, 'view_radius', 2.0)),
            'step_source_path': getattr(part, 'step_source_path', None),
            'geometry_id_scheme': getattr(part, 'geometry_id_scheme', None),
        },
        'mesh': mesh_blob,
        'nodesets': {str(k): list(v) for k, v in (part.nodesets or {}).items()},
        'elementsets': {str(k): list(v) for k, v in (part.elementsets or {}).items()},
        'face_conditions': {str(k): _to_plain(v) for k, v in (part.face_conditions or {}).items()},
        'edge_conditions': {str(k): _to_plain(v) for k, v in (part.edge_conditions or {}).items()},
        'mesh_wireframe_mode': str(getattr(part, 'mesh_wireframe_mode', 'skin')),
        'gmsh_face_map': {str(k): int(v) for k, v in (part.gmsh_face_map or {}).items()},
    })


def _restore_line(data):
    from geometries import Point3D, Line, Arc

    lid = int(data['number'])
    ltype = data.get('type', 'line')
    if ltype == 'arc' and data.get('arc'):
        line = Arc(lid)
        arc = data['arc']
        if arc.get('radius') is not None:
            line.setRadius(arc['radius'])
        if arc.get('center'):
            line.setCenter(arc['center'])
        if arc.get('x_vec') and arc.get('y_vec'):
            line.setAxis(arc['x_vec'], arc['y_vec'])
        pts = data.get('points') or []
        if len(pts) > 2:
            for pt in pts:
                line.points.append(Point3D(pt[0], pt[1], pt[2]))
            line.length = float(data.get('length', 0.0))
            for attr in ('angle1', 'angle2', 'd_angle'):
                if arc.get(attr) is not None:
                    setattr(line, attr, float(arc[attr]))
        elif len(pts) >= 2:
            line.newPoints([pts[0], pts[-1]])
        elif len(pts) == 1:
            line.newPoints([pts[0], pts[0]])
    else:
        line = Line(lid)
        line.type = ltype if ltype != 'arc' else 'spline'
        for pt in data.get('points') or []:
            line.points.append(Point3D(pt[0], pt[1], pt[2]))
        if len(line.points) >= 2 and line.type == 'line':
            line.length = (line.points[1].__sub__(line.points[0])).length()
        elif len(line.points) >= 2 and line.type == 'spline':
            line.length = 0.0
            for i in range(len(line.points) - 1):
                p0, p1 = line.points[i], line.points[i + 1]
                line.length += float(
                    (p1.x() - p0.x()) ** 2 + (p1.y() - p0.y()) ** 2 + (p1.z() - p0.z()) ** 2) ** 0.5
    line.seeds = _to_plain(data.get('seeds') or [])
    if data.get('length') is not None:
        line.length = float(data['length'])
    return line


def _restore_part_geometry(part, geo):
    import numpy as np
    from geometries import Point3D, Edge, Face

    part.lines = {}
    for lid, ldata in _int_keys(geo.get('lines') or {}).items():
        part.lines[int(lid)] = _restore_line(ldata)

    part.edges = {}
    for eid, edata in _int_keys(geo.get('edges') or {}).items():
        eid = int(edata.get('number', eid))
        edge = Edge(eid)
        edge.stable_id = edata.get('stable_id')
        edge.geometry_id = edata.get('geometry_id', eid)
        for lid in edata.get('line_ids') or []:
            lid = int(lid)
            if lid in part.lines:
                edge.lines[lid] = part.lines[lid]
        if edata.get('points') is not None:
            edge.points = np.array(edata['points'], dtype=np.float64)
            edge.centroid_np = np.mean(edge.points, axis=0)
            edge.centroid = Point3D(edge.centroid_np[0], edge.centroid_np[1], edge.centroid_np[2])
        edge.seeds = _to_plain(edata.get('seeds') or [])
        part.edges[eid] = edge

    part.faces = {}
    for fid, fdata in _int_keys(geo.get('faces') or {}).items():
        fid = int(fdata.get('number', fid))
        face = Face(fid, fdata.get('type', 'plane'))
        face.stable_id = fdata.get('stable_id')
        face.geometry_id = fdata.get('geometry_id', fid)
        face.gmsh_surface_tag = fdata.get('gmsh_surface_tag')
        face.gmsh_physical_group = fdata.get('gmsh_physical_group')
        face.g_mesh = _restore_g_mesh(fdata.get('g_mesh'))
        if fdata.get('points') is not None:
            face.points = np.array(fdata['points'], dtype=np.float64)
        if fdata.get('centroid') is not None:
            face.centroid_np = np.array(fdata['centroid'], dtype=np.float64)
            face.centroid = Point3D(
                face.centroid_np[0], face.centroid_np[1], face.centroid_np[2])
        for eid in fdata.get('edge_ids') or []:
            eid = int(eid)
            if eid in part.edges:
                face.edges[eid] = part.edges[eid]
        part.faces[fid] = face

    for attr in ('x_min', 'x_max', 'y_min', 'y_max', 'z_min', 'z_max'):
        if geo.get(attr) is not None:
            setattr(part, attr, float(geo[attr]))
    if geo.get('view_scope'):
        part.view_scope = {
            'max': list(geo['view_scope'].get('max', [1., 1., 1.])),
            'min': list(geo['view_scope'].get('min', [-1., -1., -1.])),
        }
    if geo.get('view_radius') is not None:
        part.view_radius = float(geo['view_radius'])
    if geo.get('step_source_path'):
        part.step_source_path = geo['step_source_path']
    if geo.get('geometry_id_scheme'):
        part.geometry_id_scheme = geo['geometry_id_scheme']


def _restore_part_mesh(part, mesh_blob):
    from nodes import Node
    from meshes import Mesh
    from elements import GaussQuad, TET4N, TET10N

    if not mesh_blob:
        part.mesh = None
        return

    _gauss = GaussQuad()
    nodes = {}
    for nid, nd in _int_keys(mesh_blob.get('nodes') or {}).items():
        nid = int(nid)
        c = nd['coord']
        nodes[nid] = Node(nid, c[0], c[1], c[2])
        nodes[nid].NFS = list(nd.get('nfs', [0] * 6))

    elements = {}
    for eid, ed in _int_keys(mesh_blob.get('elements') or {}).items():
        eid = int(eid)
        etype = ed.get('type', 'TET4N')
        el_nodes = [nodes[int(n)] for n in ed['node_ids']]
        sect = ed.get('section')
        if etype == 'TET10N':
            elements[eid] = TET10N(eid, sect, el_nodes, _gauss)
        elif etype == 'TET4N':
            elements[eid] = TET4N(eid, sect, el_nodes)
        else:
            cls = globals().get(etype)
            if cls is None:
                elements[eid] = TET4N(eid, sect, el_nodes)
            else:
                try:
                    elements[eid] = cls(eid, sect, el_nodes)
                except TypeError:
                    try:
                        elements[eid] = cls(eid, sect, el_nodes, _gauss)
                    except TypeError:
                        elements[eid] = TET4N(eid, sect, el_nodes)
    part.mesh = Mesh(nodes, elements)


def _finalize_part_after_mod_load(part):
    '''Rebuild derived geometry state and OpenGL display lists after .mod load.'''
    from mesh_geometry import assign_stable_geometry_ids, build_nodesets_from_geometry

    if part.lines:
        if not getattr(part, 'geometry_id_scheme', None):
            assign_stable_geometry_ids(part)
        for edge in part.edges.values():
            pts = getattr(edge, 'points', None)
            if pts is None or (hasattr(pts, '__len__') and len(pts) == 0):
                try:
                    edge.getEdgePoints()
                except Exception:
                    pass
        for face in part.faces.values():
            pts = getattr(face, 'points', None)
            if pts is None or (hasattr(pts, '__len__') and len(pts) == 0):
                try:
                    face.getFacePoints()
                except Exception:
                    pass
            elif getattr(face, 'centroid_np', None) is None and len(face.g_mesh.get('nodes', {})) > 0:
                try:
                    face.getFacePoints()
                except Exception:
                    pass
        if not hasattr(part, 'x_min') or part.x_min is None:
            try:
                part.x_max = max(
                    part.lines[l].points[j].x() for l in part.lines
                    for j in range(len(part.lines[l].points)))
                part.x_min = min(
                    part.lines[l].points[j].x() for l in part.lines
                    for j in range(len(part.lines[l].points)))
                part.y_max = max(
                    part.lines[l].points[j].y() for l in part.lines
                    for j in range(len(part.lines[l].points)))
                part.y_min = min(
                    part.lines[l].points[j].y() for l in part.lines
                    for j in range(len(part.lines[l].points)))
                part.z_max = max(
                    part.lines[l].points[j].z() for l in part.lines
                    for j in range(len(part.lines[l].points)))
                part.z_min = min(
                    part.lines[l].points[j].z() for l in part.lines
                    for j in range(len(part.lines[l].points)))
                part.view_radius = max(
                    (part.x_max - part.x_min, part.y_max - part.y_min, part.z_max - part.z_min)) * 0.5
                part.view_scope = {
                    'max': [part.x_max, part.y_max, part.z_max],
                    'min': [part.x_min, part.y_min, part.z_min],
                }
            except ValueError:
                pass
        if hasattr(part, 'mesher') and part.mesher:
            for line in part.lines.values():
                if not line.seeds:
                    try:
                        part.mesher.seedLine(line, 5.0)
                    except Exception:
                        pass
            for edge in part.edges.values():
                try:
                    edge.updateSeeds()
                except Exception:
                    pass
    if part.mesh and getattr(part.mesh, 'elements', None):
        try:
            build_nodesets_from_geometry(part)
        except Exception:
            pass

    _clear_part_display_lists(part)


def _clear_part_display_lists(part):
    '''Drop cached GL list ids; viewer rebuilds them in a valid GL context.'''
    for key in part.displayLists:
        part.displayLists[key] = None


def _restore_part_from_blob(part, blob, mesher):
    if not blob:
        return
    part.mesher = mesher
    geo = blob.get('geometry')
    if geo:
        _restore_part_geometry(part, geo)
    mesh_blob = blob.get('mesh')
    if mesh_blob:
        _restore_part_mesh(part, mesh_blob)
    part.nodesets = {str(k): list(v) for k, v in (blob.get('nodesets') or {}).items()}
    part.elementsets = {str(k): list(v) for k, v in (blob.get('elementsets') or {}).items()}
    part.face_conditions = _int_keys(blob.get('face_conditions') or {})
    part.edge_conditions = _int_keys(blob.get('edge_conditions') or {})
    part.mesh_wireframe_mode = blob.get('mesh_wireframe_mode', 'skin')
    part.gmsh_face_map = {}
    for k, v in (blob.get('gmsh_face_map') or {}).items():
        try:
            part.gmsh_face_map[int(k)] = int(v)
        except (TypeError, ValueError):
            part.gmsh_face_map[k] = int(v)
    _finalize_part_after_mod_load(part)


# ---------------------------------------------------------------------------
# Model-level serialization
# ---------------------------------------------------------------------------

def _serialize_assembly_constraint(c):
    return {
        'id': c.id,
        'type': c.type,
        'fixed_instance_id': c.fixed_instance_id,
        'fixed_face_id': int(c.fixed_face_id),
        'moving_instance_id': c.moving_instance_id,
        'moving_face_id': int(c.moving_face_id),
        'opposed_normals': bool(getattr(c, 'opposed_normals', True)),
        'plane_offset': float(getattr(c, 'plane_offset', 0.0)),
        'axis_align_flip': bool(getattr(c, 'axis_align_flip', False)),
    }


def _serialize_boundary(bc):
    return {
        'name': bc.name,
        'type': getattr(bc, 'type', 'Displacement'),
        'nodeset': list(bc.nodeset),
        'displacement': float(bc.displacement),
        'DOFs': list(bc.DOFs),
        'geometry': dict(bc.geometry or {}),
    }


def _serialize_load(ld):
    g = dict(ld.geometry or {})
    out = {
        'name': ld.name,
        'type': getattr(ld, 'type', 'Force'),
        'nodes': list(ld.nodes),
        'geometry': g,
    }
    if hasattr(ld, 'force'):
        out['force'] = float(ld.force)
    if hasattr(ld, 'acceleration'):
        out['acceleration'] = float(ld.acceleration)
    if hasattr(ld, 'vector'):
        out['vector'] = [
            float(ld.vector[0][0]),
            float(ld.vector[1][0]),
            float(ld.vector[2][0]) if len(ld.vector) > 2 else 0.0,
        ]
    return out


def _serialize_fem_constraint(tc):
    return {
        'name': tc.name,
        'type': getattr(tc, 'type', 'TouchLock'),
        'nodeset1': list(tc.nodeset1),
        'nodeset2': list(tc.nodeset2),
        'DOFs': list(tc.NFS) if hasattr(tc, 'NFS') else [1, 1, 1, 0, 0, 0],
        'tolerance': float(tc.tolerance),
        'method': str(getattr(tc, 'method', 'lagrange')),
        'geometry': dict(tc.geometry or {}),
    }


def model_to_dict(model):
    '''Build a msgpack-safe dict from an :class:`FEmodel`.'''
    parts_blob = {}
    for name in sorted(model.parts.keys()):
        parts_blob[name] = _serialize_part(model.parts[name])

    instances = []
    for inst in model.part_instances:
        instances.append({
            'id': inst.id,
            'part_name': inst.part_name,
            'visible': bool(inst.visible),
            'fixed': bool(getattr(inst, 'fixed', False)),
            'transform': _matrix_to_list(inst.transform),
        })
    return {
        'format': MOD_FORMAT,
        'version': MOD_VERSION,
        'name': str(model.name or 'New Model'),
        'materials': dict(model.materials),
        'sections': dict(model.sections),
        'parts': parts_blob,
        'part_instances': instances,
        'assembly_ground_instance_id': getattr(model, 'assembly_ground_instance_id', None),
        'assembly_constraints': [
            _serialize_assembly_constraint(c)
            for c in getattr(model, 'assembly_constraints', [])
        ],
        'fe_solutions': dict(getattr(model, 'fe_solutions', {})),
        'active_solution_id': getattr(model, 'active_solution_id', None),
        '_next_solution_serial': int(getattr(model, '_next_solution_serial', 1)),
        '_next_instance_serial': int(getattr(model, '_next_instance_serial', 1)),
        '_next_boundary_serial': int(getattr(model, '_next_boundary_serial', 1)),
        '_next_load_serial': int(getattr(model, '_next_load_serial', 1)),
        '_next_fem_constraint_serial': int(
            getattr(model, '_next_fem_constraint_serial', 1)),
        '_next_constraint_serial': int(getattr(model, '_next_constraint_serial', 1)),
        'boundaries': {
            k: _serialize_boundary(v) for k, v in model.boundaries.items()
        },
        'loads': {k: _serialize_load(v) for k, v in model.loads.items()},
        'fem_constraints': {
            k: _serialize_fem_constraint(v)
            for k, v in getattr(model, 'constraints', {}).items()
        },
    }


def save_model_to_mod(model, path):
    _require_msgpack()
    data = model_to_dict(model)
    payload = msgpack.packb(data, use_bin_type=True)
    with open(path, 'wb') as f:
        f.write(payload)
    model.file_path = path
    model.modified = False
    return path


def load_model_from_mod(path, interface):
    '''Return a new :class:`FEmodel` populated from a .mod file.'''
    from modeler import FEmodel, AssemblyConstraint, PartInstance
    from parts import Part
    from boundaries import Displacement
    from loads import Force, ForceConcentrated, Gravity
    from constraints import TouchLock
    from geometries import Matrix4x4

    _require_msgpack()
    with open(path, 'rb') as f:
        data = msgpack.unpackb(f.read(), raw=False, strict_map_key=False)

    if data.get('format') != MOD_FORMAT:
        raise ValueError('Not a finiteelement .mod file')

    file_version = int(data.get('version', 1))

    model = FEmodel(interface)
    model.name = str(data.get('name') or 'New Model')
    model.file_path = path
    model.modified = False
    model.materials = dict(data.get('materials') or model.materials)
    model.sections = dict(data.get('sections') or {})

    parts_blob = data.get('parts')
    if parts_blob and file_version >= 2:
        for pname, blob in parts_blob.items():
            part = Part(pname)
            model.parts[pname] = part
            _restore_part_from_blob(part, blob, model.mesher)
    else:
        for pname in data.get('part_names') or []:
            model.parts[pname] = Part(pname)
            model.parts[pname].mesher = model.mesher

    model._next_instance_serial = int(data.get('_next_instance_serial', 1))
    model._next_boundary_serial = int(data.get('_next_boundary_serial', 1))
    model._next_load_serial = int(data.get('_next_load_serial', 1))
    model._next_fem_constraint_serial = int(
        data.get('_next_fem_constraint_serial', 1))
    model._next_constraint_serial = int(data.get('_next_constraint_serial', 1))
    model._next_solution_serial = int(data.get('_next_solution_serial', 1))

    model.part_instances = []
    for row in data.get('part_instances') or []:
        pname = row.get('part_name')
        if pname not in model.parts:
            continue
        inst = PartInstance(row['id'], pname)
        inst.visible = bool(row.get('visible', True))
        inst.fixed = bool(row.get('fixed', False))
        if row.get('transform'):
            inst.transform = Matrix4x4()
            inst.transform.m = [float(x) for x in row['transform']]
        model.part_instances.append(inst)
        if model.active_instance_id is None:
            model.active_instance_id = inst.id
    _patch_instance_serial(model)

    model.assembly_ground_instance_id = data.get('assembly_ground_instance_id')
    model.ensure_assembly_ground()

    model.assembly_constraints = []
    for c in data.get('assembly_constraints') or []:
        ac = AssemblyConstraint(
            c['id'], c['type'],
            c['fixed_instance_id'], int(c['fixed_face_id']),
            c['moving_instance_id'], int(c['moving_face_id']),
        )
        ac.opposed_normals = bool(c.get('opposed_normals', True))
        ac.plane_offset = float(c.get('plane_offset', 0.0))
        ac.axis_align_flip = bool(c.get('axis_align_flip', False))
        model.assembly_constraints.append(ac)

    model.fe_solutions = dict(data.get('fe_solutions') or {})
    model.active_solution_id = data.get('active_solution_id')
    if not model.fe_solutions:
        model._ensure_default_solution()

    for b in (data.get('boundaries') or {}).values():
        bc = Displacement(
            b['name'], b['nodeset'], float(b['displacement']),
            b['DOFs'], geometry=b.get('geometry'),
        )
        model.boundaries[b['name']] = bc

    for L in (data.get('loads') or {}).values():
        vec = L.get('vector', [0, 0, -1])
        v1, v2, v3 = vec[0], vec[1], vec[2] if len(vec) > 2 else 0.0
        t = L.get('type', 'Force')
        if t == 'ForceConcentrated':
            ld = ForceConcentrated(
                L['name'], L['nodes'], float(L['force']),
                v1, v2, v3, geometry=L.get('geometry'),
            )
        elif t == 'Gravity':
            elems = L.get('nodes') or (L.get('geometry') or {}).get('element_ids', [])
            ld = Gravity(
                L['name'], list(elems), float(L['acceleration']),
                v1, v2, v3, geometry=L.get('geometry'),
            )
        else:
            ld = Force(
                L['name'], L['nodes'], float(L['force']),
                v1, v2, v3, geometry=L.get('geometry'),
            )
        model.loads[L['name']] = ld

    for c in (data.get('fem_constraints') or {}).values():
        dofs = [i + 1 for i, v in enumerate(c.get('DOFs', [1, 1, 1, 0, 0, 0])) if v]
        if not dofs:
            dofs = [1, 2, 3]
        tc = TouchLock(
            c['name'], c['nodeset1'], c['nodeset2'], dofs,
            float(c['tolerance']), geometry=c.get('geometry'),
            method=c.get('method', 'lagrange'),
        )
        model.constraints[c['name']] = tc

    if model.parts:
        first = sorted(model.parts.keys())[0]
        p0 = model.parts[first]
        if p0.lines or (p0.mesh and getattr(p0.mesh, 'elements', None)):
            model.currentPart = p0
            model._display_needs_rebuild = True

    if file_version < 2:
        part_names = list(model.parts.keys())
        mesh_flags = data.get('part_mesh_flags') or {}
        had_mesh = any(mesh_flags.get(n) for n in part_names)
        had_geo = any(
            len(getattr(model.parts.get(n), 'lines', {}) or {}) > 0
            for n in part_names
        )
        if part_names and (not had_geo or not had_mesh):
            model._mod_load_note = (
                'This file was saved with .mod format version 1.\n\n'
                'It does not include part geometry or meshes. Re-import STEP '
                'geometry and re-mesh in this session.\n\n'
                'Re-save the model to upgrade to version 2 (full geometry and mesh).'
            )
        else:
            model._mod_load_note = None
    else:
        model._mod_load_note = None

    return model


def _patch_instance_serial(model):
    import re
    max_n = 0
    for inst in model.part_instances:
        m = re.search(r'(\d+)$', str(inst.id))
        if m:
            max_n = max(max_n, int(m.group(1)))
    model._next_instance_serial = max(model._next_instance_serial, max_n + 1)

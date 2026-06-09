# -*- coding: utf-8 -*-
"""
Export :class:`FEmodel` state to legacy solver ``*.sol`` text decks.

Initial scope: TET4N / TET10N volume meshes, Static and Eigenmodes solutions,
loads (Force, ForceConcentrated, Gravity), displacement boundaries, TouchLock,
and configurable result requests per solution.
"""

from __future__ import annotations

import os

from constraint_display import transform_point_column_major
from sol_sets import (
    ALL_ELEMENTS_SET_NAME,
    ALL_NODES_SET_NAME,
    normalize_solution_result_spec,
)

EXPORTABLE_SOLUTION_TYPES = frozenset({'Static', 'Eigenmodes'})
SUPPORTED_ELEMENT_TYPES = frozenset({'TET4N', 'TET10N'})
MESH_ELEMENT_SET_NAME = ALL_ELEMENTS_SET_NAME


class SolExportError(Exception):
    """Raised when the model cannot be exported to .sol."""


def default_fe_solution_results(sol_type):
    """Default post-processing requests for a new solution."""
    if sol_type == 'Eigenmodes':
        return {'modeshapes': 10}
    return {
        'displacement': {'plot': ALL_NODES_SET_NAME, 'result DOF': 1},
        'stress': {'plot': ALL_ELEMENTS_SET_NAME, 'result DOF': 4},
    }


def normalize_fe_solution_results(sol_type, results):
    """Return a results dict with known keys only; fill defaults if empty."""
    base = default_fe_solution_results(sol_type)
    if not results:
        return dict(base)
    out = dict(base)
    out.update(results)
    for key, spec in list(out.items()):
        if key == 'modeshapes':
            continue
        out[key] = normalize_solution_result_spec(key, spec)
    return out


def _format_float(x):
    v = float(x)
    if abs(v) < 1e-12:
        return '0.'
    return repr(v)


def _compress_id_ranges(sorted_ids):
    """Compress sorted unique ints to tutorial-style tokens (``1``, ``3 - 7``)."""
    if not sorted_ids:
        return []
    ids = sorted(set(int(i) for i in sorted_ids))
    chunks = []
    start = prev = ids[0]
    for nid in ids[1:]:
        if nid == prev + 1:
            prev = nid
            continue
        chunks.append('%d' % start if start == prev else '%d - %d' % (start, prev))
        start = prev = nid
    chunks.append('%d' % start if start == prev else '%d - %d' % (start, prev))
    return chunks


class _SolExportContext(object):
    def __init__(self, model):
        self.model = model
        self.nodes = {}
        self.elements = {}
        self.node_map = {}
        self.element_map = {}
        self.nodeset_names = {}
        self.elementset_names = {}
        self._nodeset_serial = 0
        self.global_element_ids = []
        self.section_index = {}
        self.materials_written = set()

    def instance_key(self, part_name, instance_id=None):
        if part_name:
            iid = self.model.instance_id_for_part(part_name, instance_id)
            return iid if iid is not None else part_name
        if instance_id is not None:
            inst = self.model._part_instance_by_id(instance_id)
            if inst is not None:
                return inst.id
        return None

    def instance_key_for_local_nodes(self, local_nodes, part_name=None, instance_id=None):
        """Resolve assembly instance used for a part-local nodeset."""
        ik = self.instance_key(part_name, instance_id)
        if ik is not None:
            return ik
        local = [int(n) for n in local_nodes]
        matches = []
        for source_key, _pname, part, _xf in _iter_mesh_sources(self.model):
            if all(n in part.mesh.nodes for n in local):
                matches.append(source_key)
        if len(matches) == 1:
            return matches[0]
        if len(matches) > 1:
            raise SolExportError(
                'Nodeset matches multiple assembly instances; specify '
                'part/instance on the load or boundary.')
        raise SolExportError(
            'Could not determine which meshed part owns this nodeset.')

    def map_nodes(self, instance_key, local_nodes):
        out = []
        for n in local_nodes:
            g = self.node_map.get((instance_key, int(n)))
            if g is None:
                raise SolExportError(
                    'Node %s is not in the exported mesh (instance %s). '
                    'Remesh or re-apply loads/boundaries after mesh changes.'
                    % (n, instance_key))
            out.append(g)
        return sorted(set(out))

    def map_elements(self, instance_key, local_elements):
        out = []
        for e in local_elements:
            g = self.element_map.get((instance_key, int(e)))
            if g is None:
                raise SolExportError(
                    'Element %s is not in the exported mesh (instance %s).'
                    % (e, instance_key))
            out.append(g)
        return sorted(set(out))

    def _auto_nodeset_name(self, prefix='ns'):
        self._nodeset_serial += 1
        return '%s_%d' % (prefix, self._nodeset_serial)

    def register_nodeset(self, global_nodes, preferred_name=None):
        key = frozenset(int(n) for n in global_nodes)
        if not key:
            raise SolExportError('Empty nodeset cannot be written to .sol.')
        if key in self.nodeset_names:
            return self.nodeset_names[key]
        name = (preferred_name or '').strip() or self._auto_nodeset_name()
        if name in self.nodeset_names.values():
            name = self._auto_nodeset_name('ns_dup')
        self.nodeset_names[key] = name
        return name

    def register_elementset(self, global_elements, preferred_name=None):
        key = frozenset(int(e) for e in global_elements)
        if not key:
            raise SolExportError('Empty element set cannot be written to .sol.')
        if key in self.elementset_names:
            return self.elementset_names[key]
        name = (preferred_name or '').strip() or self._auto_nodeset_name('es')
        if name in self.elementset_names.values():
            name = self._auto_nodeset_name('es_dup')
        self.elementset_names[key] = name
        return name


def _iter_mesh_sources(model):
    if model.part_instances:
        for inst in model.part_instances:
            part = model.parts.get(inst.part_name)
            if part is None or part.mesh is None or not part.mesh.elements:
                continue
            yield inst.id, inst.part_name, part, inst.transform
    else:
        for part in model.parts.values():
            if part.mesh is None or not part.mesh.elements:
                continue
            yield part.name, part.name, part, None


def _transform_node(transform, node):
    x, y, z = node.coord[0], node.coord[1], node.coord[2]
    if transform is None:
        return float(x), float(y), float(z)
    m = transform.m if hasattr(transform, 'm') else transform
    w = transform_point_column_major(m, (x, y, z))
    return float(w[0]), float(w[1]), float(w[2])


def _build_merged_mesh(ctx):
    model = ctx.model
    next_node = 1
    next_elem = 1

    for instance_key, part_name, part, transform in _iter_mesh_sources(model):
        mesh = part.mesh
        for nt, node in mesh.nodes.items():
            gx = next_node
            next_node += 1
            wx, wy, wz = _transform_node(transform, node)
            ctx.nodes[gx] = (wx, wy, wz)
            ctx.node_map[(instance_key, int(nt))] = gx

        for eid, el in mesh.elements.items():
            etype = getattr(el, 'type', '')
            if etype not in SUPPORTED_ELEMENT_TYPES:
                raise SolExportError(
                    'Element %s on part "%s" has type %s; only TET4N and TET10N '
                    'are supported for .sol export.'
                    % (eid, part_name, etype))
            sect_name = getattr(el, 'section', None)
            if not sect_name:
                solid = [
                    n for n, s in model.sections.items()
                    if s.get('type') == 'SolidSect']
                if not solid:
                    raise SolExportError(
                        'Element %s on part "%s" has no section. Assign a solid '
                        'section before export.' % (eid, part_name))
                sect_name = solid[0]
            if sect_name not in model.sections:
                raise SolExportError(
                    'Unknown section "%s" on element %s.' % (sect_name, eid))
            if model.sections[sect_name].get('type') != 'SolidSect':
                raise SolExportError(
                    'Section "%s" must be SolidSect for tet mesh export.' % sect_name)

            if sect_name not in ctx.section_index:
                ctx.section_index[sect_name] = len(ctx.section_index)

            try:
                nnums = [int(n.number) for n in el.nodes]
            except AttributeError:
                raise SolExportError(
                    'Element %s on part "%s" has invalid node list.' % (eid, part_name))

            global_nodes = []
            for ln in nnums:
                gn = ctx.node_map.get((instance_key, ln))
                if gn is None:
                    raise SolExportError(
                        'Element %s references missing node %s.' % (eid, ln))
                global_nodes.append(gn)

            geid = next_elem
            next_elem += 1
            ctx.elements[geid] = (etype, ctx.section_index[sect_name], global_nodes)
            ctx.element_map[(instance_key, int(eid))] = geid
            ctx.global_element_ids.append(geid)

    if not ctx.nodes:
        raise SolExportError(
            'No volume mesh found. Mesh at least one part with TET4 or TET10 '
            'elements before writing a .sol file.')
    if not ctx.elements:
        raise SolExportError('No exportable volume elements found.')


def _write_result_lines(lines, results, sol_type):
    results = normalize_fe_solution_results(sol_type, results)

    def _emit(keyword, spec):
        if spec is None:
            return
        if isinstance(spec, int):
            lines.append('\t%s, %d' % (keyword, spec))
            return
        if not isinstance(spec, dict):
            return
        parts = ['\t' + keyword]
        if 'plot' in spec:
            parts.append('plot')
            parts.append(str(spec['plot']))
            rd = spec.get('result DOF') or spec.get('result_dof')
            if rd is not None:
                parts.append(str(int(rd)))
        if 'text' in spec:
            parts.append('text')
            parts.append(str(spec['text']))
            rd = spec.get('result DOF') or spec.get('result_dof')
            if rd is not None and 'plot' not in spec:
                parts.append(str(int(rd)))
        if len(parts) > 1:
            lines.append(', '.join(parts))

    if 'modeshapes' in results:
        _emit('MODESHAPES', results.get('modeshapes'))
    for key, keyword in (
            ('displacement', 'DISPLACEMENT'),
            ('stress', 'STRESS'),
            ('strain', 'STRAIN'),
            ('nodeforce', 'NODEFORCE'),
            ('elementforce', 'ELEMENTFORCE'),
            ('acceleration', 'ACCELERATION'),
            ('velocity', 'VELOCITY'),
    ):
        if key in results and key != 'modeshapes':
            _emit(keyword, results.get(key))


def _load_vector(ld):
    v = getattr(ld, 'vector', [[0.0], [0.0], [0.0]])
    try:
        vx = float(v[0][0])
        vy = float(v[1][0])
        vz = float(v[2][0])
    except (IndexError, TypeError, ValueError):
        vx = vy = 0.0
        vz = -1.0
    mag = (vx * vx + vy * vy + vz * vz) ** 0.5
    if mag < 1e-15:
        return 0.0, 0.0, 0.0, -1.0
    return vx / mag, vy / mag, vz / mag


def _collect_solution_deck(ctx, sol_id, sol_entry, lines):
    model = ctx.model
    stype = sol_entry.get('type', 'Static')
    if stype not in EXPORTABLE_SOLUTION_TYPES:
        return

    label = sol_entry.get('label', sol_id)
    safe_name = str(label).replace(',', '_')

    lines.append('#------------------------------------')
    lines.append('SOLUTION, %s, %s' % (safe_name, stype))
    lines.append('#------------------------------------')
    lines.append('\tMESHES, %s' % MESH_ELEMENT_SET_NAME)

    for lname in sol_entry.get('loads') or []:
        if lname in model.loads:
            lines.append('\tLOADS, %s' % lname)
    for bname in sol_entry.get('boundaries') or []:
        if bname in model.boundaries:
            lines.append('\tBOUNDARIES, %s' % bname)
    for cname in sorted(model.constraints.keys()):
        if cname in model.constraints:
            lines.append('\tCONSTRAINTS, %s' % cname)

    lines.append('#------------------------------------')
    lines.append('RESULTS, %s' % safe_name)
    lines.append('#------------------------------------')
    _write_result_lines(lines, sol_entry.get('results'), stype)
    lines.append('')


def _write_loads_boundaries_constraints(ctx, lines):
    model = ctx.model
    written_loads = set()
    written_bc = set()
    for sol in model.fe_solutions.values():
        if sol.get('type') not in EXPORTABLE_SOLUTION_TYPES:
            continue
        if bool(sol.get('suppressed', False)):
            continue
        for lname in sol.get('loads') or []:
            written_loads.add(lname)
        for bname in sol.get('boundaries') or []:
            written_bc.add(bname)
    for cname in sorted(model.constraints.keys()):
        tc = model.constraints.get(cname)
        if tc is None or getattr(tc, 'type', '') != 'TouchLock':
            continue
        geom = tc.geometry or {}
        side_a = geom.get('side_a') or {}
        side_b = geom.get('side_b') or {}
        ik_a = ctx.instance_key_for_local_nodes(
            tc.nodeset1, side_a.get('part_name'), side_a.get('instance_id'))
        ik_b = ctx.instance_key_for_local_nodes(
            tc.nodeset2, side_b.get('part_name'), side_b.get('instance_id'))
        global_a = ctx.map_nodes(ik_a, tc.nodeset1)
        global_b = ctx.map_nodes(ik_b, tc.nodeset2)
        ns1 = ctx.register_nodeset(
            global_a, (side_a.get('nodeset_name') or 'ns_%s_a' % cname))
        ns2 = ctx.register_nodeset(
            global_b, (side_b.get('nodeset_name') or 'ns_%s_b' % cname))
        from constraints import touchlock_min_gap_points
        pts_a = [ctx.nodes[n] for n in global_a]
        pts_b = [ctx.nodes[n] for n in global_b]
        min_gap = touchlock_min_gap_points(pts_a, pts_b)
        tol = float(getattr(tc, 'tolerance', 0.0))
        if min_gap > tol * 0.999:
            bumped = max(tol, min_gap * 1.25 + 1e-6)
            print(
                '\n\tWARNING: TouchLock "%s" tolerance %g is smaller than the '
                'closest distance between the exported contact nodesets (%g). '
                'Writing tolerance %g to the .sol file.'
                % (cname, tol, min_gap, bumped))
            tol = bumped
            tc.tolerance = tol
            tc.min_interface_gap = min_gap
        dofs = [i + 1 for i in range(6) if tc.NFS[i]]
        if not dofs:
            dofs = [1, 2, 3]
        dof_s = ', '.join(str(d) for d in dofs)
        method = str(getattr(tc, 'method', 'lagrange')).strip().lower()
        if method not in ('lagrange', 'penalty'):
            method = 'lagrange'
        lines.append(
            'CONSTRAINT, TouchLock, %s, %s, %s, %s, %s, %s'
            % (cname, ns1, ns2, _format_float(tol), method, dof_s))

    for bname in sorted(written_bc):
        bc = model.boundaries.get(bname)
        if bc is None or getattr(bc, 'type', '') != 'Displacement':
            continue
        geom = bc.geometry or {}
        pname = geom.get('part_name')
        faces = geom.get('faces') or []
        iid = faces[0].get('instance_id') if faces else None
        ik = ctx.instance_key_for_local_nodes(bc.nodeset, pname, iid)
        ns_name = geom.get('nodeset_name') or ('ns_%s' % bname)
        ns_id = ctx.register_nodeset(ctx.map_nodes(ik, bc.nodeset), ns_name)
        dof_s = ', '.join(str(int(d)) for d in bc.DOFs)
        lines.append(
            'BOUNDARY, Displacement, %s, %s, %s, %s'
            % (bname, ns_id, _format_float(bc.displacement), dof_s))

    for lname in sorted(written_loads):
        ld = model.loads.get(lname)
        if ld is None:
            continue
        g = ld.geometry or {}
        pname = g.get('part_name')
        ltype = getattr(ld, 'type', '')
        vx, vy, vz = _load_vector(ld)

        if ltype == 'Gravity':
            ik = ctx.instance_key(pname, g.get('instance_id'))
            if ik is None or not pname:
                raise SolExportError(
                    'Gravity load "%s" has no part reference.' % lname)
            es_name = 'es_gravity_%s' % lname
            elset = ctx.register_elementset(
                ctx.map_elements(ik, ld.elementset), es_name)
            lines.append(
                'LOAD, Gravity, %s, %s, %s, %s, %s, %s'
                % (lname, elset, _format_float(ld.acceleration),
                   _format_float(vx), _format_float(vy), _format_float(vz)))
        elif ltype in ('Force', 'ForceConcentrated'):
            ik = ctx.instance_key_for_local_nodes(
                ld.nodes, pname, g.get('instance_id'))
            ns_name = g.get('nodeset_name') or ('ns_%s' % lname)
            ns_id = ctx.register_nodeset(ctx.map_nodes(ik, ld.nodes), ns_name)
            lines.append(
                'LOAD, %s, %s, %s, %s, %s, %s, %s'
                % (ltype, lname, ns_id, _format_float(ld.force),
                   _format_float(vx), _format_float(vy), _format_float(vz)))
        else:
            raise SolExportError(
                'Load "%s" has type %s; export supports Force, '
                'ForceConcentrated, and Gravity only.' % (lname, ltype))


def _write_materials_sections(ctx, lines):
    model = ctx.model
    for sect_name in sorted(ctx.section_index, key=lambda n: ctx.section_index[n]):
        sect = model.sections[sect_name]
        idx = ctx.section_index[sect_name]
        mat = sect.get('material')
        if mat and mat not in ctx.materials_written:
            ctx.materials_written.add(mat)
            m = model.materials[mat]
            lines.append(
                'MATERIAL, Isotropic, %s, %s, %s, %s'
                % (mat, _format_float(m['Elasticity']),
                   _format_float(m['Poisson ratio']),
                   _format_float(m.get('Density', 0.0))))
        lines.append('SECTION, SolidSect, %d, %s' % (idx, mat))


def _write_sets_and_mesh(ctx, lines):
    all_node_ids = sorted(ctx.nodes.keys())
    all_elem_ids = sorted(ctx.elements.keys())

    ctx.register_nodeset(all_node_ids, ALL_NODES_SET_NAME)
    ctx.register_elementset(all_elem_ids, MESH_ELEMENT_SET_NAME)

    for key, name in sorted(ctx.nodeset_names.items(), key=lambda kv: kv[1]):
        if name == ALL_NODES_SET_NAME:
            continue
        tokens = _compress_id_ranges(list(key))
        if not tokens:
            continue
        lines.append('SET_NODES, %s, %s' % (name, ', '.join(tokens)))

    lines.append('SET_NODES, %s, %s' % (
        ALL_NODES_SET_NAME, ', '.join(_compress_id_ranges(all_node_ids))))

    for key, name in sorted(ctx.elementset_names.items(), key=lambda kv: kv[1]):
        if name == MESH_ELEMENT_SET_NAME:
            continue
        tokens = _compress_id_ranges(list(key))
        if tokens:
            lines.append('SET_ELEMENTS, %s, %s' % (name, ', '.join(tokens)))

    lines.append('SET_ELEMENTS, %s, %s' % (
        MESH_ELEMENT_SET_NAME, ', '.join(_compress_id_ranges(all_elem_ids))))

    for nid in all_node_ids:
        x, y, z = ctx.nodes[nid]
        lines.append('NODE, %d, %s, %s, %s' % (
            nid, _format_float(x), _format_float(y), _format_float(z)))

    for eid in all_elem_ids:
        etype, sidx, enodes = ctx.elements[eid]
        n_s = ', '.join(str(n) for n in enodes)
        lines.append('ELEMENT, %s, %d, %d, %s' % (etype, eid, sidx, n_s))


def export_model_to_sol(model, path):
    """
    Write a solver input file from the current model.

    Returns the path written. Raises :class:`SolExportError` on failure.
    """
    exportable = [
        s for s in model.fe_solutions.values()
        if s.get('type') in EXPORTABLE_SOLUTION_TYPES
        and not bool(s.get('suppressed', False))]
    if not exportable:
        raise SolExportError(
            'No Static or Eigenmodes solution defined. Add at least one '
            'exportable solution in the Solutions browser.')

    ctx = _SolExportContext(model)
    _build_merged_mesh(ctx)

    lines = [
        '#',
        '# Exported from viewFEM',
        '# Model: %s' % (model.name or 'Model'),
        '#',
        '',
    ]

    for sid, sol in sorted(
            model.fe_solutions.items(),
            key=lambda kv: kv[1].get('label', kv[0])):
        if bool(sol.get('suppressed', False)):
            continue
        _collect_solution_deck(ctx, sid, sol, lines)

    lines.append('')

    _write_materials_sections(ctx, lines)
    lines.append('')
    _write_loads_boundaries_constraints(ctx, lines)
    lines.append('')
    _write_sets_and_mesh(ctx, lines)

    folder = os.path.dirname(os.path.abspath(path))
    if folder and not os.path.isdir(folder):
        os.makedirs(folder)

    text = '\n'.join(lines) + '\n'
    with open(path, 'w', encoding='utf-8', newline='\n') as f:
        f.write(text)

    return path

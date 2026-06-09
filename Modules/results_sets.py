# -*- coding: utf-8 -*-
"""
Nodesets / elementsets for Results mode.

Loaded from ``*.out`` (msgpack), with fallback to a sibling ``*.sol`` file.
TouchLock *paired* nodesets are taken from saved solver pairs when present,
otherwise recomputed with the same nearest-neighbor rules as the solver.
"""

from __future__ import annotations

import os
import sys

_OBJECTS = os.path.normpath(
    os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'Objects'))
if _OBJECTS not in sys.path:
    sys.path.insert(1, _OBJECTS)


def sibling_sol_path(out_path):
    """Return ``path.sol`` next to *out_path* if it exists."""
    if not out_path:
        return None
    base, _ = os.path.splitext(out_path)
    for ext in ('.sol', '.SOL'):
        candidate = base + ext
        if os.path.isfile(candidate):
            return candidate
    return None


def _filter_mesh_node_ids(node_ids, mesh):
    valid = set(int(n) for n in (mesh.nodes or {}))
    return sorted(n for n in node_ids if int(n) in valid)


def _normalize_sets_dict(raw_sets, mesh, id_kind='node'):
    """Coerce payload / sol sets to ``{str name: [int ids]}``."""
    lookup = (mesh.nodes if id_kind == 'node' else mesh.elements) if mesh else {}
    valid = set(int(k) for k in (lookup or {}))
    out = {}
    for key, vals in (raw_sets or {}).items():
        name = str(key)
        try:
            ids = [int(x) for x in (vals or [])]
        except (TypeError, ValueError):
            continue
        if valid:
            ids = [n for n in ids if n in valid]
        out[name] = sorted(set(ids))
    return out


def _register_pair_nodesets(nodesets, constraint_name, pairs):
    """Add ``<name>_pairs_a`` / ``<name>_pairs_b`` from ``[[n1,n2], ...]``."""
    if not pairs:
        return
    side_a = sorted({int(p[0]) for p in pairs if len(p) >= 2})
    side_b = sorted({int(p[1]) for p in pairs if len(p) >= 2})
    nodesets['%s_pairs_a' % constraint_name] = side_a
    nodesets['%s_pairs_b' % constraint_name] = side_b


def touchlock_pairs_from_nodesets(mesh, nodes_a, nodes_b, tolerance):
    """Nearest-neighbor TouchLock pairs (solver-global node ids)."""
    from constraints import _touchlock_pair_points
    from nodes import node_xyz

    ids_a = [int(n) for n in nodes_a if int(n) in mesh.nodes]
    ids_b = [int(n) for n in nodes_b if int(n) in mesh.nodes]
    if not ids_a or not ids_b:
        return []
    points_a = [node_xyz(mesh.nodes[n]) for n in ids_a]
    points_b = [node_xyz(mesh.nodes[n]) for n in ids_b]
    pair_map, _min_d, _max_d = _touchlock_pair_points(
        ids_a, ids_b, points_a, points_b, float(tolerance))
    return [list(pair_map[k]) for k in sorted(pair_map.keys())]


def load_sets_from_sol(sol_path, mesh):
    """
    Parse nodesets, elementsets, and TouchLock declarations from a ``*.sol`` file.

    Returns ``(nodesets, elementsets, constraints_meta, source_path)``.
    """
    from reader import SolFileData
    from sol_sets import resolve_nodeset

    sdf = SolFileData(sol_path)
    if getattr(sdf, 'input_error', False):
        raise ValueError('Error parsing .sol file: %s' % sol_path)

    nodesets = _normalize_sets_dict(sdf.nodesets, mesh, 'node')
    elementsets = _normalize_sets_dict(sdf.elementsets, mesh, 'element')
    constraints_meta = []

    for cname, cdata in sorted((sdf.constraints or {}).items()):
        ctype = cdata.get('type', '')
        meta = {
            'name': str(cname),
            'type': ctype,
            'nodeset1': cdata.get('nodeset1'),
            'nodeset2': cdata.get('nodeset2'),
        }
        if ctype == 'TouchLock':
            meta['tolerance'] = float(cdata.get('tolerance', 0.0))
            meta['method'] = str(cdata.get('method', 'lagrange'))
            meta['DOFs'] = list(cdata.get('DOFs') or [1, 2, 3])
            try:
                ns1 = resolve_nodeset(nodesets, meta['nodeset1'])
                ns2 = resolve_nodeset(nodesets, meta['nodeset2'])
            except KeyError:
                ns1, ns2 = [], []
            meta['nodeset1_nodes'] = ns1
            meta['nodeset2_nodes'] = ns2
            pairs = touchlock_pairs_from_nodesets(
                mesh, ns1, ns2, meta['tolerance'])
            meta['pairs'] = pairs
            meta['pair_count'] = len(pairs)
            _register_pair_nodesets(nodesets, meta['name'], pairs)
        constraints_meta.append(meta)

    return nodesets, elementsets, constraints_meta, sol_path


def _constraints_from_out_payload(payload, mesh, nodesets):
    """Build constraint metadata and pair nodesets from saved ``*.out`` data."""
    constraints_meta = []
    for raw in payload.get('constraints') or []:
        if not isinstance(raw, dict):
            continue
        meta = {
            'name': str(raw.get('name', 'constraint')),
            'type': str(raw.get('type', '')),
            'nodeset1': raw.get('nodeset1'),
            'nodeset2': raw.get('nodeset2'),
            'tolerance': float(raw.get('tolerance', 0.0)),
            'method': str(raw.get('method', 'lagrange')),
            'DOFs': list(raw.get('DOFs') or [1, 2, 3]),
        }
        ns1 = raw.get('nodeset1_nodes')
        ns2 = raw.get('nodeset2_nodes')
        if ns1 is not None:
            meta['nodeset1_nodes'] = _filter_mesh_node_ids(ns1, mesh)
        if ns2 is not None:
            meta['nodeset2_nodes'] = _filter_mesh_node_ids(ns2, mesh)
        pairs = raw.get('pairs') or []
        clean_pairs = []
        for p in pairs:
            if isinstance(p, (list, tuple)) and len(p) >= 2:
                clean_pairs.append([int(p[0]), int(p[1])])
        meta['pairs'] = clean_pairs
        meta['pair_count'] = len(clean_pairs)
        if meta['type'] == 'TouchLock' and clean_pairs:
            _register_pair_nodesets(nodesets, meta['name'], clean_pairs)
        constraints_meta.append(meta)
    return constraints_meta


def attach_results_sets(session, payload=None, out_path=''):
    """
    Populate ``session.nodesets``, ``elementsets``, and ``constraints_meta``.

    Prefer data embedded in the ``*.out`` payload; otherwise load sibling ``*.sol``.
    TouchLock pair nodesets are always available when constraints can be resolved.
    """
    mesh = session.mesh
    nodesets = {}
    elementsets = {}
    constraints_meta = []
    sets_source = None

    if isinstance(payload, dict) and payload.get('format') == 'finiteelement-out':
        nodesets = _normalize_sets_dict(payload.get('nodesets'), mesh, 'node')
        elementsets = _normalize_sets_dict(
            payload.get('elementsets'), mesh, 'element')
        constraints_meta = _constraints_from_out_payload(payload, mesh, nodesets)
        sets_source = out_path or None

    need_sol = (
        not nodesets
        or not any(c.get('type') == 'TouchLock' for c in constraints_meta)
        or not any(
            c.get('pairs') for c in constraints_meta
            if c.get('type') == 'TouchLock')
    )
    sol_path = sibling_sol_path(out_path)
    if need_sol and sol_path:
        sol_ns, sol_es, sol_cn, src = load_sets_from_sol(sol_path, mesh)
        if not nodesets:
            nodesets = sol_ns
            elementsets = sol_es
            constraints_meta = sol_cn
            sets_source = src
        else:
            for k, v in sol_ns.items():
                nodesets.setdefault(k, v)
            for k, v in sol_es.items():
                elementsets.setdefault(k, v)
            for meta in sol_cn:
                if meta.get('type') != 'TouchLock':
                    constraints_meta.append(meta)
                    continue
                existing = next(
                    (c for c in constraints_meta if c.get('name') == meta['name']),
                    None)
                if existing is None:
                    constraints_meta.append(meta)
                    if meta.get('pairs'):
                        _register_pair_nodesets(
                            nodesets, meta['name'], meta['pairs'])
                elif not existing.get('pairs') and meta.get('pairs'):
                    existing.update(meta)
                    _register_pair_nodesets(
                        nodesets, meta['name'], meta['pairs'])
            if sets_source is None:
                sets_source = src

    session.nodesets = nodesets
    session.elementsets = elementsets
    session.constraints_meta = constraints_meta
    session.sets_source = sets_source
    return session


def serialize_solver_constraints(solver):
    """TouchLock metadata and pairs for ``build_out_payload``."""
    out = []
    for name, cobj in sorted(getattr(solver, 'constraints', {}).items()):
        ctype = getattr(cobj, 'type', '')
        if ctype != 'TouchLock':
            continue
        pairs = []
        for pair in (getattr(cobj, 'nodePairs', {}) or {}).values():
            if len(pair) >= 2:
                pairs.append([int(pair[0]), int(pair[1])])
        ns1_nodes = [int(n) for n in (getattr(cobj, 'nodeset1', None) or [])]
        ns2_nodes = [int(n) for n in (getattr(cobj, 'nodeset2', None) or [])]
        ns1_name = None
        ns2_name = None
        for set_name, members in (getattr(solver, 'nodesets', {}) or {}).items():
            if list(members) == ns1_nodes:
                ns1_name = set_name
            if list(members) == ns2_nodes:
                ns2_name = set_name
        entry = {
            'name': str(name),
            'type': 'TouchLock',
            'nodeset1': ns1_name,
            'nodeset2': ns2_name,
            'nodeset1_nodes': ns1_nodes,
            'nodeset2_nodes': ns2_nodes,
            'tolerance': float(getattr(cobj, 'tolerance', 0.0)),
            'method': str(getattr(cobj, 'method', 'lagrange')),
            'DOFs': [i + 1 for i in range(6) if getattr(cobj, 'NFS', [0, 0, 0, 0, 0, 0])[i]],
            'pairs': pairs,
            'pair_count': len(pairs),
        }
        if not entry['DOFs']:
            entry['DOFs'] = [1, 2, 3]
        out.append(entry)
    return out

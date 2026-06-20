# -*- coding: utf-8 -*-
"""
Binary ``*.out`` persistence for solver results (msgpack).

Replaces legacy pickle dumps of the full :class:`Solver` object. The payload
stores mesh geometry and per-node / per-element solution data only.
"""

from __future__ import annotations

import os
import pickle

try:
    import msgpack
except ImportError:
    msgpack = None

OUT_FORMAT = 'finiteelement-out'
OUT_VERSION = 1


def _require_msgpack():
    if msgpack is None:
        raise ImportError(
            'msgpack is required for .out files. Install with: pip install msgpack')


def _to_plain(obj):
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


def _node_coord(node):
    from nodes import node_xyz
    x, y, z = node_xyz(node)
    return [float(x), float(y), float(z)]


def _serialize_nodes_chunk(node_ids, nodes):
    out = {}
    for nid in node_ids:
        node = nodes[nid]
        out[str(nid)] = {
            'coord': _node_coord(node),
            'NFS': [int(x) for x in node.NFS],
            'solutions': _to_plain(node.solutions),
        }
    return out


def _serialize_elements_chunk(element_ids, elements):
    out = {}
    for eid in element_ids:
        el = elements[eid]
        out[str(eid)] = {
            'type': el.type,
            'nodes': [int(n.number) for n in el.nodes],
            'solutions': _to_plain(getattr(el, 'solutions', {})),
        }
    return out


def build_out_payload(solver, num_workers=None):
    """Build a msgpack-safe dict from a finished :class:`Solver`."""
    try:
        from parallel_assembly import (
            _assembly_worker_count,
            _chunk_ids,
            _MIN_NODES_PARALLEL,
        )
    except ImportError:
        _assembly_worker_count = lambda n=None: 1
        _chunk_ids = lambda ids, w: [list(ids)]
        _MIN_NODES_PARALLEL = 10 ** 9

    n_workers = _assembly_worker_count(num_workers)
    meshes = []
    for mid, mesh in solver.meshes.items():
        if mesh == 1:
            continue
        node_ids = list(mesh.nodes.keys())
        element_ids = list(mesh.elements.keys())
        use_parallel = (
            n_workers > 1
            and (len(node_ids) >= _MIN_NODES_PARALLEL
                 or len(element_ids) >= _MIN_NODES_PARALLEL))

        if use_parallel:
            from concurrent.futures import ThreadPoolExecutor
            n_chunks = min(n_workers, max(len(node_ids), len(element_ids), 1))
            node_chunks = _chunk_ids(node_ids, n_chunks) if node_ids else []
            elem_chunks = _chunk_ids(element_ids, n_chunks) if element_ids else []
            workers = max(
                1,
                min(n_workers, max(len(node_chunks), len(elem_chunks), 1)))
            nodes_out = {}
            elements_out = {}
            with ThreadPoolExecutor(max_workers=workers) as pool:
                if node_chunks:
                    for part in pool.map(
                            lambda c: _serialize_nodes_chunk(c, mesh.nodes),
                            node_chunks):
                        nodes_out.update(part)
                if elem_chunks:
                    for part in pool.map(
                            lambda c: _serialize_elements_chunk(c, mesh.elements),
                            elem_chunks):
                        elements_out.update(part)
            print(
                '\tBinary results export: %d worker threads '
                '(%d nodes, %d elements)'
                % (workers, len(node_ids), len(element_ids)))
        else:
            nodes_out = _serialize_nodes_chunk(node_ids, mesh.nodes)
            elements_out = _serialize_elements_chunk(element_ids, mesh.elements)

        nfmt_out = None
        if getattr(mesh, 'NFMT', None):
            nfmt_out = {str(int(k)): int(v) for k, v in mesh.NFMT.items()}
        meshes.append({
            'id': mid,
            'nDOFs': int(mesh.nDOFs),
            'NFMT': nfmt_out,
            'nodes': nodes_out,
            'elements': elements_out,
        })

    solutions_meta = {}
    for name, sol in solver.solutions.items():
        meta = {'type': getattr(sol, 'type', '')}
        if meta['type'] == 'Eigenmodes':
            meta['eigenfrequencies'] = _to_plain(
                getattr(sol, 'eigenfrequencies', []))
            n_modes = len(meta['eigenfrequencies'])
            req = getattr(sol, 'results', {}) or {}
            meta['modeshapes'] = int(req.get('modeshapes', n_modes) or n_modes)
        solutions_meta[name] = meta

    modal_exports = {}
    try:
        from modal_dynamic_io import attach_modal_exports_to_solver
        modal_exports = attach_modal_exports_to_solver(solver)
    except Exception:
        pass

    constraints_out = []
    try:
        from results_sets import serialize_solver_constraints
        constraints_out = serialize_solver_constraints(solver)
    except Exception:
        pass

    return {
        'format': OUT_FORMAT,
        'version': OUT_VERSION,
        'name': solver.name,
        'nodesets': _to_plain(solver.nodesets),
        'elementsets': _to_plain(solver.elementsets),
        'constraints': constraints_out,
        'solutions': solutions_meta,
        'modal_dynamics': modal_exports,
        'meshes': meshes,
    }


def save_out_file(path, solver, num_workers=None):
    """Write solver results to *path* (msgpack)."""
    _require_msgpack()
    payload = build_out_payload(solver, num_workers=num_workers)
    with open(path, 'wb') as f:
        f.write(msgpack.packb(payload, use_bin_type=True))


def load_out_file(path):
    """
    Load ``*.out`` data.

    Returns a msgpack payload dict, or for legacy pickle files a tuple
    ``('pickle', solver)`` where *solver* is the unpickled instance.
    """
    with open(path, 'rb') as f:
        data = f.read()

    # Msgpack signature used by this app starts with a small map containing
    # keys like "format" and value "finiteelement-out". If msgpack support is
    # missing in the runtime, fail fast instead of attempting expensive pickle
    # fallback on large msgpack blobs.
    if msgpack is None and b'finiteelement-out' in data[:128]:
        raise ImportError(
            'This .out file uses msgpack format but msgpack is not installed '
            'in the current Python runtime. Install with: pip install msgpack')

    if msgpack is not None:
        try:
            obj = msgpack.unpackb(data, raw=False, strict_map_key=False)
            if isinstance(obj, dict) and obj.get('format') == OUT_FORMAT:
                return obj
        except Exception:
            pass

    try:
        legacy = pickle.loads(data)
        if isinstance(legacy, tuple) and len(legacy) == 1:
            return ('pickle', legacy[0])
        return ('pickle', legacy)
    except Exception as exc:
        raise ValueError('Unrecognized .out file: %s' % path) from exc


def save_solver_out(solver):
    """Write ``solver.name + '.out'`` next to the solver deck."""
    path = solver.name + '.out'
    if os.path.exists(path):
        print('\tOverwriting solution file ' + path + '\n')
    num_workers = None
    try:
        from linear_solve import configured_solver_threads
        num_workers = configured_solver_threads()
    except Exception:
        pass
    save_out_file(path, solver, num_workers=num_workers)

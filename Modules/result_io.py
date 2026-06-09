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


def build_out_payload(solver):
    """Build a msgpack-safe dict from a finished :class:`Solver`."""
    meshes = []
    for mid, mesh in solver.meshes.items():
        if mesh == 1:
            continue
        nodes_out = {}
        for nid, node in mesh.nodes.items():
            nodes_out[str(nid)] = {
                'coord': _node_coord(node),
                'NFS': [int(x) for x in node.NFS],
                'solutions': _to_plain(node.solutions),
            }
        elements_out = {}
        for eid, el in mesh.elements.items():
            elements_out[str(eid)] = {
                'type': el.type,
                'nodes': [int(n.number) for n in el.nodes],
                'solutions': _to_plain(getattr(el, 'solutions', {})),
            }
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
        'meshes': meshes,
    }


def save_out_file(path, solver):
    """Write solver results to *path* (msgpack)."""
    _require_msgpack()
    payload = build_out_payload(solver)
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
    save_out_file(path, solver)

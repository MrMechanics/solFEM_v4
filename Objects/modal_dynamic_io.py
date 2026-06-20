# -*- coding: utf-8 -*-
"""Export modal-dynamics time histories for ``*.out`` files and viewer plots."""

from __future__ import annotations


def _to_plain(obj):
    if obj is None:
        return None
    if isinstance(obj, dict):
        return {str(k): _to_plain(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_to_plain(x) for x in obj]
    if hasattr(obj, 'tolist'):
        return obj.tolist()
    return obj


def build_modal_dynamic_export(sol):
    """
    Build a msgpack-safe dict of time histories for *sol* (ModalDynamic).

    Uses ``sol.displacement``, ``sol.velocity``, ``sol.acceleration``,
    optional ``sol.element_stress_history``, and ``sol.t``.
    """
    export = {
        'type': 'ModalDynamic',
        'time': _to_plain(getattr(sol, 't', [])),
        'has_base_motion': bool(getattr(sol, 'hasBaseMotion', False)),
        'nodes': {},
        'elements': {},
    }
    for key, attr in (
        ('displacement', 'displacement'),
        ('velocity', 'velocity'),
        ('acceleration', 'acceleration'),
        ('frf_accel', 'frf_accel'),
    ):
        data = getattr(sol, attr, None) or {}
        for node, dofs in data.items():
            if node == 0:
                export['base_%s' % key] = _to_plain(dofs)
                continue
            nid = str(int(node))
            export['nodes'].setdefault(nid, {})[key] = {
                str(k): _to_plain(v) for k, v in dofs.items()}

    stress_hist = getattr(sol, 'element_stress_history', None) or {}
    for eid, comps in stress_hist.items():
        export['elements'][str(int(eid))] = {
            'stress': {str(k): _to_plain(v) for k, v in comps.items()},
        }

    if getattr(sol, 'f', None) is not None:
        export['frequency'] = _to_plain(sol.f)

    return export


def attach_modal_exports_to_solver(solver):
    """Collect export blobs from finished ModalDynamic solutions."""
    out = {}
    for name, sol in getattr(solver, 'solutions', {}).items():
        if getattr(sol, 'type', '') != 'ModalDynamic':
            continue
        blob = getattr(sol, '_modal_export_data', None)
        if blob is None:
            blob = build_modal_dynamic_export(sol)
        out[str(name)] = blob
    return out


def store_modal_dynamic_export(sol):
    """Cache export data on *sol* after a successful transient run."""
    sol._modal_export_data = build_modal_dynamic_export(sol)
    return sol._modal_export_data

# -*- coding: utf-8 -*-
"""Matplotlib time-history plots for ModalDynamic results in the viewer."""

from __future__ import annotations

import os


def _lookup_dof_series(dofs, component):
    if not dofs:
        return []
    comp = str(component)
    if comp in dofs:
        return list(dofs[comp])
    if component in dofs:
        return list(dofs[component])
    comp_up = comp.upper()
    for key, val in dofs.items():
        if str(key).upper() == comp_up:
            return list(val)
    return []


def _csv_path_for_session(session):
    path = getattr(session, 'path', None) or ''
    if not path:
        return None
    csv_path = os.path.splitext(path)[0] + '.csv'
    return csv_path if os.path.isfile(csv_path) else None


def _series_from_csv(csv_path, entity_kind, entity_id, result_key, component):
    """Load one nodal time series from solver ``*.csv`` export."""
    if entity_kind != 'node' or not csv_path:
        return [], []
    col = '%s_node_%s_%s' % (result_key, int(entity_id), str(component))
    col_lower = col.lower()
    with open(csv_path, 'r', encoding='utf-8', errors='replace') as f:
        header = f.readline().strip().split(',')
        if not header:
            return [], []
        col_idx = None
        for i, name in enumerate(header):
            if name.strip().lower() == col_lower:
                col_idx = i
                break
        if col_idx is None:
            return [], []
        time_vals = []
        series = []
        for line in f:
            parts = line.strip().split(',')
            if len(parts) <= col_idx:
                continue
            try:
                time_vals.append(float(parts[0]))
                series.append(float(parts[col_idx]))
            except ValueError:
                continue
    return time_vals, series


def modal_plot_entries(session, solution_name=None):
    """
    Discover plottable modal time series in *session*.

    Returns ``(entries, time)`` where each entry is
    ``(entity_kind, entity_id, result_key, component, label)``.
    """
    data = session.modal_data(solution_name)
    time = list(data.get('time') or [])
    entries = []
    if data.get('has_base_motion'):
        base_acc = data.get('base_acceleration') or {}
        for comp in sorted(base_acc.keys(), key=lambda k: str(k)):
            series = base_acc.get(comp)
            if not series:
                continue
            label = 'Base acceleration %s' % comp
            entries.append(('base', 0, 'acceleration', str(comp), label))
    for nid, rec in sorted(
            (data.get('nodes') or {}).items(),
            key=lambda kv: int(kv[0])):
        for rkey in ('displacement', 'velocity', 'acceleration'):
            dofs = rec.get(rkey) or {}
            for comp in sorted(dofs.keys(), key=lambda k: str(k)):
                series = dofs.get(comp)
                if not series:
                    continue
                rel = ''
                if data.get('has_base_motion'):
                    if rkey == 'displacement':
                        rel = ' (relative)'
                    elif rkey == 'acceleration':
                        rel = ' (relative)'
                label = 'Node %s %s %s%s' % (nid, rkey, comp, rel)
                entries.append(('node', int(nid), rkey, str(comp), label))
    for eid, rec in sorted(
            (data.get('elements') or {}).items(),
            key=lambda kv: int(kv[0])):
        stress = rec.get('stress') or {}
        for comp in sorted(stress.keys(), key=lambda k: str(k)):
            series = stress.get(comp)
            if not series:
                continue
            label = 'Element %s stress %s' % (eid, comp)
            entries.append(('element', int(eid), 'stress', str(comp), label))

    if not entries:
        csv_path = _csv_path_for_session(session)
        if csv_path:
            with open(csv_path, 'r', encoding='utf-8', errors='replace') as f:
                header = [h.strip() for h in f.readline().strip().split(',')]
            for name in header[1:]:
                parts = name.split('_')
                if len(parts) < 4 or parts[1] != 'node':
                    continue
                rkey = parts[0]
                if rkey not in ('displacement', 'velocity', 'acceleration'):
                    continue
                try:
                    nid = int(parts[2])
                except ValueError:
                    continue
                comp = '_'.join(parts[3:])
                label = 'Node %s %s %s (csv)' % (nid, rkey, comp)
                entries.append(('node', nid, rkey, comp, label))
    return entries, time


def fetch_modal_series(session, solution_name, entity_kind, entity_id,
                       result_key, component):
    """Return ``(time, values, ylabel)`` for one modal series."""
    data = session.modal_data(solution_name)
    time = [float(x) for x in (data.get('time') or [])]
    if entity_kind == 'base':
        base_acc = data.get('base_acceleration') or {}
        values = _lookup_dof_series(base_acc, component)
        return time, values, 'base acceleration'
    if entity_kind == 'node':
        rec = (data.get('nodes') or {}).get(str(int(entity_id))) or {}
        values = _lookup_dof_series(rec.get(result_key) or {}, component)
        csv_path = _csv_path_for_session(session)
        if (not time or not values) and csv_path:
            csv_time, csv_vals = _series_from_csv(
                csv_path, entity_kind, entity_id, result_key, component)
            if csv_time and csv_vals:
                time, values = csv_time, csv_vals
        ylabel = result_key
        if result_key == 'displacement' and data.get('has_base_motion'):
            ylabel = 'relative displacement'
        elif result_key == 'acceleration' and data.get('has_base_motion'):
            ylabel = 'relative acceleration'
        return time, values, ylabel
    if entity_kind == 'element':
        rec = (data.get('elements') or {}).get(str(int(entity_id))) or {}
        values = _lookup_dof_series(rec.get('stress') or {}, component)
        return time, values, 'stress (%s)' % component
    return time, [], result_key


def plot_modal_series(session, solution_name, entity_kind, entity_id,
                      result_key, component, title=None, parent=None):
    """Show a matplotlib figure for one modal-dynamics time history."""
    from matplotlib.backends.backend_qt5agg import FigureCanvasQTAgg as FigureCanvas
    from matplotlib.figure import Figure
    from PyQt5 import QtWidgets

    time, values, ylabel = fetch_modal_series(
        session, solution_name, entity_kind, entity_id, result_key, component)
    if not time or not values:
        raise ValueError(
            'No time-history data for %s %s %s %s'
            % (entity_kind, entity_id, result_key, component))

    n = min(len(time), len(values))
    t = [float(x) for x in time[:n]]
    y = [float(v) for v in values[:n]]

    sol = solution_name or session.active_solution
    if title is None:
        title = 'Modal dynamics: %s' % sol
        if entity_kind == 'base':
            title += ' — base acceleration %s' % component
        elif entity_kind == 'node':
            title += ' — node %s %s %s' % (entity_id, result_key, component)
        else:
            title += ' — element %s %s' % (entity_id, component)

    fig = Figure(figsize=(8, 4))
    ax = fig.add_subplot(111)
    ax.plot(t, y, linewidth=1.0)
    ax.set_xlabel('time (s)')
    ax.set_ylabel(ylabel)
    ax.grid(True, alpha=0.35)
    ax.set_title(title)
    fig.tight_layout()

    dlg = QtWidgets.QDialog(parent)
    dlg.setWindowTitle(title)
    dlg.setMinimumSize(640, 360)
    layout = QtWidgets.QVBoxLayout(dlg)
    canvas = FigureCanvas(fig)
    layout.addWidget(canvas)
    close_btn = QtWidgets.QPushButton('Close')
    close_btn.clicked.connect(dlg.accept)
    layout.addWidget(close_btn)
    dlg.show()
    return fig

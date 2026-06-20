# -*- coding: utf-8 -*-
"""
Parallel global matrix assembly (stiffness and lumped mass).

Uses a thread pool so element kernels can run concurrently (NumPy releases
the GIL during dense linear algebra). Worker count follows
:func:`linear_solve.configured_solver_threads` when set.
"""

from __future__ import annotations

import os
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import scipy.sparse as sp

_MIN_ELEMENTS_PARALLEL = 400


def _assembly_worker_count(requested=None):
    if requested is not None:
        return max(1, int(requested))
    try:
        from linear_solve import configured_solver_threads, default_solver_thread_count
        n = configured_solver_threads()
        if n is not None:
            return n
        return default_solver_thread_count()
    except Exception:
        return max(1, int(os.cpu_count() or 1))


def _chunk_ids(ids, n_workers):
    ids = list(ids)
    if not ids:
        return []
    n_workers = max(1, min(int(n_workers), len(ids)))
    size = max(1, (len(ids) + n_workers - 1) // n_workers)
    return [ids[i:i + size] for i in range(0, len(ids), size)]


def _stiffness_triplets_for_element(element, nfat, nfmt):
    element.elementFreedomTable(nfat, nfmt)
    element.calcStiffnessMatrix()
    eft = element.EFT
    k = np.asarray(element.K, dtype=np.float64)
    n = len(eft)
    if n == 0:
        return np.empty(0, np.int64), np.empty(0, np.int64), np.empty(0, np.float64)
    eft_arr = np.asarray(eft, dtype=np.int64)
    jj, kk = np.divmod(np.arange(n * n, dtype=np.int64), n)
    rows = eft_arr[jj]
    cols = eft_arr[kk]
    data = k.reshape(-1)
    return rows, cols, data


def _stiffness_chunk(element_ids, elements, nfat, nfmt):
    rows_parts = []
    cols_parts = []
    data_parts = []
    for eid in element_ids:
        r, c, d = _stiffness_triplets_for_element(elements[eid], nfat, nfmt)
        if len(d):
            rows_parts.append(r)
            cols_parts.append(c)
            data_parts.append(d)
    if not data_parts:
        return (
            np.empty(0, np.int64),
            np.empty(0, np.int64),
            np.empty(0, np.float64),
        )
    return (
        np.concatenate(rows_parts),
        np.concatenate(cols_parts),
        np.concatenate(data_parts),
    )


def assemble_stiffness_matrix(mesh, num_workers=None):
    """
    Assemble ``mesh.K`` (CSC). Sets ``element.EFT`` on each element.

    Uses parallel assembly when the mesh is large enough and *num_workers* > 1.
    """
    n_workers = _assembly_worker_count(num_workers)
    element_ids = list(mesh.elements.keys())
    n_el = len(element_ids)
    use_parallel = n_workers > 1 and n_el >= _MIN_ELEMENTS_PARALLEL

    if not use_parallel:
        row, col, data = [], [], []
        for eid in element_ids:
            r, c, d = _stiffness_triplets_for_element(
                mesh.elements[eid], mesh.NFAT, mesh.NFMT)
            row.extend(r.tolist())
            col.extend(c.tolist())
            data.extend(d.tolist())
        mesh.K = sp.coo_matrix(
            (np.array(data), (np.array(row), np.array(col))),
            shape=(mesh.nDOFs, mesh.nDOFs)).tocsc()
        mesh._assembly_stiffness_workers = 1
        return

    chunks = _chunk_ids(element_ids, n_workers)
    workers = min(n_workers, len(chunks))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        parts = list(pool.map(
            lambda chunk: _stiffness_chunk(
                chunk, mesh.elements, mesh.NFAT, mesh.NFMT),
            chunks,
        ))
    row = np.concatenate([p[0] for p in parts])
    col = np.concatenate([p[1] for p in parts])
    data = np.concatenate([p[2] for p in parts])
    mesh.K = sp.coo_matrix(
        (data, (row, col)), shape=(mesh.nDOFs, mesh.nDOFs)).tocsc()
    mesh._assembly_stiffness_workers = workers


def _mass_contribution_for_element(element):
    element.calcMassMatrix()
    elm_dofs = len(element.M)
    active = sum(1 for k in range(6) if element.EFS[0][k] == 1)
    if active <= 0 or elm_dofs <= 0:
        return np.empty(0, np.int64), np.empty(0, np.float64), np.empty(0, np.int64)
    dofs = np.empty(elm_dofs, dtype=np.int64)
    vals = np.empty(elm_dofs, dtype=np.float64)
    axes = np.empty(elm_dofs, dtype=np.int64)
    axis = 0
    for j in range(elm_dofs):
        dofs[j] = int(element.EFT[j])
        vals[j] = float(element.M[j][j])
        axes[j] = axis
        axis += 1
        if axis >= active:
            axis = 0
    return dofs, vals, axes


def _mass_chunk(element_ids, elements):
    dof_parts = []
    val_parts = []
    axis_parts = []
    for eid in element_ids:
        d, v, a = _mass_contribution_for_element(elements[eid])
        if len(v):
            dof_parts.append(d)
            val_parts.append(v)
            axis_parts.append(a)
    if not val_parts:
        return (
            np.empty(0, np.int64),
            np.empty(0, np.float64),
            np.empty(0, np.int64),
        )
    return (
        np.concatenate(dof_parts),
        np.concatenate(val_parts),
        np.concatenate(axis_parts),
    )


def assemble_mass_matrix(mesh, num_workers=None):
    """
    Assemble diagonal ``mesh.M`` and ``mesh.totalMass``.

    Requires ``element.EFT`` from a prior stiffness assembly.
    """
    n_workers = _assembly_worker_count(num_workers)
    element_ids = list(mesh.elements.keys())
    n_el = len(element_ids)
    use_parallel = n_workers > 1 and n_el >= _MIN_ELEMENTS_PARALLEL

    mesh.M = np.zeros(mesh.nDOFs, dtype=np.float64)
    mesh.totalMass = [0., 0., 0., 0., 0., 0.]

    if not use_parallel:
        for eid in element_ids:
            d, v, a = _mass_contribution_for_element(mesh.elements[eid])
            if len(v):
                np.add.at(mesh.M, d, v)
                for idx, ax in enumerate(a):
                    mesh.totalMass[int(ax)] += float(v[idx])
        mesh._assembly_mass_workers = 1
        return

    chunks = _chunk_ids(element_ids, n_workers)
    workers = min(n_workers, len(chunks))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        parts = list(pool.map(
            lambda chunk: _mass_chunk(chunk, mesh.elements),
            chunks,
        ))
    for d, v, a in parts:
        if len(v):
            np.add.at(mesh.M, d, v)
            for idx, ax in enumerate(a):
                mesh.totalMass[int(ax)] += float(v[idx])
    mesh._assembly_mass_workers = workers


_MIN_NODES_PARALLEL = 2000

_AVG_FIELD_KEYS = ('VonMises', 'MaxPrinc', 'MinPrinc', 'MaxShear')


def _element_k_triplets_cached(element):
    """COO triplets from an element that already has ``K`` and ``EFT``."""
    eft = element.EFT
    k = np.asarray(element.K, dtype=np.float64)
    n = len(eft)
    if n == 0:
        return np.empty(0, np.int64), np.empty(0, np.int64), np.empty(0, np.float64)
    eft_arr = np.asarray(eft, dtype=np.int64)
    jj, kk = np.divmod(np.arange(n * n, dtype=np.int64), n)
    rows = eft_arr[jj]
    cols = eft_arr[kk]
    data = k.reshape(-1)
    return rows, cols, data


def _k_mpc_element_chunk(element_ids, elements):
    rows_parts = []
    cols_parts = []
    data_parts = []
    for eid in element_ids:
        r, c, d = _element_k_triplets_cached(elements[eid])
        if len(d):
            rows_parts.append(r)
            cols_parts.append(c)
            data_parts.append(d)
    if not data_parts:
        return (
            np.empty(0, np.int64),
            np.empty(0, np.int64),
            np.empty(0, np.float64),
        )
    return (
        np.concatenate(rows_parts),
        np.concatenate(cols_parts),
        np.concatenate(data_parts),
    )


def _append_mpc_lagrange_rows(row, col, data, n_dof, mpcs):
    for mpc in range(len(mpcs)):
        lag = int(n_dof + mpc)
        d0 = int(mpcs[mpc][0])
        d1 = int(mpcs[mpc][1])
        row.extend([lag, lag, d0, d1])
        col.extend([d0, d1, lag, lag])
        data.extend([1.0, -1.0, 1.0, -1.0])


def build_k_mpc_matrix(mesh, mpcs, num_workers=None):
    """
    Build ``K_mpc`` by merging element stiffness into an MPC-augmented matrix.

    Uses the same worker count as global matrix assembly.
    """
    n_mpc = len(mpcs)
    if n_mpc == 0:
        return None

    n_workers = _assembly_worker_count(num_workers)
    element_ids = list(mesh.elements.keys())
    n_dof = int(mesh.nDOFs)
    size = n_dof + n_mpc
    use_parallel = n_workers > 1 and len(element_ids) >= _MIN_ELEMENTS_PARALLEL

    if not use_parallel:
        row, col, data = [], [], []
        for eid in element_ids:
            r, c, d = _element_k_triplets_cached(mesh.elements[eid])
            row.extend(r.tolist())
            col.extend(c.tolist())
            data.extend(d.tolist())
        _append_mpc_lagrange_rows(row, col, data, n_dof, mpcs)
        mesh._mpc_matrix_workers = 1
        return sp.coo_matrix(
            (np.array(data), (np.array(row), np.array(col))),
            shape=(size, size)).tocsc()

    chunks = _chunk_ids(element_ids, n_workers)
    workers = min(n_workers, len(chunks))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        parts = list(pool.map(
            lambda chunk: _k_mpc_element_chunk(chunk, mesh.elements),
            chunks,
        ))
    row = np.concatenate([p[0] for p in parts])
    col = np.concatenate([p[1] for p in parts])
    data = np.concatenate([p[2] for p in parts])
    mpc_row, mpc_col, mpc_data = [], [], []
    _append_mpc_lagrange_rows(mpc_row, mpc_col, mpc_data, n_dof, mpcs)
    row = np.concatenate([row, np.asarray(mpc_row, dtype=np.int64)])
    col = np.concatenate([col, np.asarray(mpc_col, dtype=np.int64)])
    data = np.concatenate([data, np.asarray(mpc_data, dtype=np.float64)])
    mesh._mpc_matrix_workers = workers
    print(
        '\tMPC stiffness merge: %d worker threads (%d elements)'
        % (workers, len(element_ids)))
    return sp.coo_matrix((data, (row, col)), shape=(size, size)).tocsc()


def _element_displacement_vector(element, u, nfmt):
    disp = []
    for node in element.nodes:
        dof = 0
        for nfs in node.NFS:
            if nfs == 1:
                disp.append(float(u[nfmt[node.number] + dof]))
                dof += 1
    return disp


def _accumulate_nodal_field_chunk(element_ids, elements, sol_name, field_name):
    acc = {}
    for eid in element_ids:
        element = elements[eid]
        sol = element.solutions.get(sol_name)
        if not sol or field_name not in sol:
            continue
        nodal = sol[field_name]['nodal']
        for elm_node in range(len(element.nodes)):
            node_number = element.nodes[elm_node].number
            src = nodal[elm_node + 1]
            bucket = acc.get(node_number)
            if bucket is None:
                bucket = {k: 0.0 for k in _AVG_FIELD_KEYS}
                bucket['elm_count'] = 0
                acc[node_number] = bucket
            for key in _AVG_FIELD_KEYS:
                bucket[key] += float(src[key])
            bucket['elm_count'] += 1
    return acc


def _merge_nodal_accumulators(parts):
    merged = {}
    for acc in parts:
        for node_number, vals in acc.items():
            bucket = merged.get(node_number)
            if bucket is None:
                bucket = {k: 0.0 for k in _AVG_FIELD_KEYS}
                bucket['elm_count'] = 0
                merged[node_number] = bucket
            for key in _AVG_FIELD_KEYS:
                bucket[key] += vals[key]
            bucket['elm_count'] += vals['elm_count']
    return merged


def _apply_nodal_averages(mesh, sol_name, merged, avg_key):
    for node_number, vals in merged.items():
        count = int(vals['elm_count'])
        if count <= 0:
            continue
        node = mesh.nodes[node_number]
        if sol_name not in node.solutions:
            node.solutions[sol_name] = {}
        avg = {key: vals[key] / count for key in _AVG_FIELD_KEYS}
        node.solutions[sol_name][avg_key] = avg


def _parallel_element_loop(
        mesh, element_ids, worker_fn, num_workers=None, label=''):
    element_ids = list(element_ids)
    if not element_ids:
        return 1
    n_workers = _assembly_worker_count(num_workers)
    use_parallel = n_workers > 1 and len(element_ids) >= _MIN_ELEMENTS_PARALLEL
    if not use_parallel:
        worker_fn(element_ids)
        return 1
    chunks = _chunk_ids(element_ids, n_workers)
    workers = min(n_workers, len(chunks))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(worker_fn, chunks))
    if label:
        print('\t%s: %d worker threads (%d elements)'
              % (label, workers, len(element_ids)))
    return workers


def parallel_element_stress_strain(sol):
    """
    Parallel element stress/strain recovery and nodal averaging for *sol*.
    """
    strain = 'strain' in sol.results
    stress = 'stress' in sol.results
    if not strain and not stress:
        return

    mesh = sol.mesh
    u = np.asarray(sol.u, dtype=np.float64)
    nfmt = mesh.NFMT
    sol_name = sol.name

    strain_ids = set(sol._elements_for_result('strain')) if strain else set()
    stress_ids = set(sol._elements_for_result('stress')) if stress else set()
    all_ids = sorted(strain_ids | stress_ids)
    if not all_ids:
        return

    def _run_chunk(chunk):
        for eid in chunk:
            cs = eid in strain_ids
            st = eid in stress_ids
            if not cs and not st:
                continue
            element = mesh.elements[eid]
            if st and (not cs):
                if (sol_name in element.solutions
                        and 'stress' in element.solutions[sol_name]):
                    continue
            if sol_name not in element.solutions:
                element.solutions[sol_name] = {}
            u_el = _element_displacement_vector(element, u, nfmt)
            element.calcStrain(u_el, cs, st, sol_name)

    _parallel_element_loop(
        mesh, all_ids, _run_chunk, label='Stress/strain recovery')

    if strain:
        print('\t...average element strains...')
        def _avg_strain_chunk(chunk):
            return _accumulate_nodal_field_chunk(
                chunk, mesh.elements, sol_name, 'strain')

        n_workers = _assembly_worker_count()
        if n_workers > 1 and len(mesh.elements) >= _MIN_ELEMENTS_PARALLEL:
            chunks = _chunk_ids(list(mesh.elements.keys()), n_workers)
            workers = min(n_workers, len(chunks))
            with ThreadPoolExecutor(max_workers=workers) as pool:
                parts = list(pool.map(_avg_strain_chunk, chunks))
            merged = _merge_nodal_accumulators(parts)
        else:
            merged = _avg_strain_chunk(list(mesh.elements.keys()))
        _apply_nodal_averages(mesh, sol_name, merged, 'avg_strain')

    if stress:
        print('\t...average element stresses...')
        def _avg_stress_chunk(chunk):
            return _accumulate_nodal_field_chunk(
                chunk, mesh.elements, sol_name, 'stress')

        n_workers = _assembly_worker_count()
        if n_workers > 1 and len(mesh.elements) >= _MIN_ELEMENTS_PARALLEL:
            chunks = _chunk_ids(list(mesh.elements.keys()), n_workers)
            workers = min(n_workers, len(chunks))
            with ThreadPoolExecutor(max_workers=workers) as pool:
                parts = list(pool.map(_avg_stress_chunk, chunks))
            merged = _merge_nodal_accumulators(parts)
        else:
            merged = _avg_stress_chunk(list(mesh.elements.keys()))
        _apply_nodal_averages(mesh, sol_name, merged, 'avg_stress')

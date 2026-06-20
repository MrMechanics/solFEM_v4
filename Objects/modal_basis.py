# -*- coding: utf-8 -*-
"""
Modal basis for eigen and modal-dynamics analysis.

Stores free-DOF eigenvectors, frequencies, and participation data so an
Eigenmodes solution can be restarted for ModalDynamic without re-solving.
"""

from __future__ import annotations

import hashlib
from dataclasses import dataclass, field

import numpy as np
import scipy.sparse as sp
from math import sqrt

from scipy.sparse.linalg import ArpackNoConvergence
try:
    from scipy.integrate import cumulative_trapezoid as cumtrapz
except ImportError:
    from scipy.integrate import cumtrapz


def _fwd_fft(signal):
    """Return (freq_axis, real, imag, magnitude, phase) for a time signal."""
    sig = np.asarray(signal, dtype=np.float64).ravel()
    n = len(sig)
    if n < 2:
        z = np.zeros(1, dtype=np.float64)
        return z, z, z, z, z
    spec = np.fft.rfft(sig)
    df = 1.0 / n
    freq = np.arange(len(spec), dtype=np.float64) * df
    real = np.real(spec)
    imag = np.imag(spec)
    magn = np.abs(spec)
    phase = np.arctan2(imag, real)
    return freq, real, imag, magn, phase


def newmark_coefficients(dt):
    alpha = 0.25
    beta = 0.5
    a0 = 1.0 / (alpha * dt * dt)
    a1 = beta / (alpha * dt)
    a2 = 1.0 / (alpha * dt)
    a3 = (1.0 / (2.0 * alpha)) - 1.0
    a4 = (beta / alpha) - 1.0
    a5 = (dt / 2.0) * ((beta / alpha) - 2.0)
    a6 = dt * (1.0 - beta)
    a7 = beta * dt
    return a0, a1, a2, a3, a4, a5, a6, a7


def newmark_modal_decoupled(omega, zeta, Q, dt):
    """
    Decoupled Newmark-beta integration in modal coordinates.

    *Q* has shape ``(n_modes, n_steps)``. Returns ``(q, qd, qdd)`` with the
    same shape.
    """
    omega = np.asarray(omega, dtype=np.float64).ravel()
    zeta = np.asarray(zeta, dtype=np.float64).ravel()
    Q = np.asarray(Q, dtype=np.float64)
    n_modes, n_steps = Q.shape
    a0, a1, a2, a3, a4, a5, a6, a7 = newmark_coefficients(dt)

    d = 2.0 * zeta * omega
    KH = omega * omega + a0 + a1 * d

    q = np.zeros((n_modes, n_steps), dtype=np.float64)
    qd = np.zeros((n_modes, n_steps), dtype=np.float64)
    qdd = np.zeros((n_modes, n_steps), dtype=np.float64)

    for t in range(1, n_steps):
        V1 = a1 * q[:, t - 1] + a4 * qd[:, t - 1] + a5 * qdd[:, t - 1]
        V2 = a0 * q[:, t - 1] + a2 * qd[:, t - 1] + a3 * qdd[:, t - 1]
        FH = Q[:, t] + V2 + d * V1
        q[:, t] = FH / KH
        qdd[:, t] = a0 * (q[:, t] - q[:, t - 1]) - a2 * qd[:, t - 1] - a3 * qdd[:, t - 1]
        qd[:, t] = qd[:, t - 1] + a6 * qdd[:, t - 1] + a7 * qdd[:, t]

    return q, qd, qdd


def compute_bc_hash(n_dof, fixed_dofs, n_mpcs=0, mesh_id=None):
    """Fingerprint BC/MPC layout for modal-basis compatibility checks."""
    fixed = sorted(int(d) for d in fixed_dofs.keys())
    payload = repr((int(n_dof), int(n_mpcs), mesh_id, tuple(fixed))).encode('utf-8')
    return hashlib.sha256(payload).hexdigest()[:16]


def eigenvalues_to_frequencies(eigenvalues):
    freqs = []
    for lam in np.asarray(eigenvalues, dtype=np.float64).ravel():
        if lam <= 0.0:
            freqs.append(sqrt(abs(lam)) / (2.0 * np.pi))
        else:
            freqs.append(sqrt(lam) / (2.0 * np.pi))
    return np.asarray(freqs, dtype=np.float64)


@dataclass
class ModalBasis:
    source_solution: str
    free_dofs: np.ndarray
    fixed_dofs: np.ndarray
    index11: list
    phi: np.ndarray
    eigenvalues: np.ndarray
    eigenfrequencies: np.ndarray
    omega: np.ndarray
    m_modal: np.ndarray
    bc_hash: str
    n_global_dof: int = 0
    participation: dict = field(default_factory=dict)

    @property
    def n_modes(self):
        return int(self.phi.shape[1])

    @property
    def n_free(self):
        return int(self.phi.shape[0])

    def full_eigenvectors(self):
        """Expand ``phi`` to global DOF rows (fixed DOFs are zero)."""
        n_modes = self.n_modes
        n_g = int(self.n_global_dof) if self.n_global_dof else (
            int(max(self.index11)) + 1 if self.index11 else self.n_free)
        full = np.zeros((n_g, n_modes), dtype=np.float64)
        for j, dof in enumerate(self.free_dofs):
            full[int(dof), :] = self.phi[j, :]
        return full

    @classmethod
    def from_eigen_solve(
            cls, source_name, K_11, M_11, n_modes, free_dofs, fixed_dofs,
            index11, bc_hash, n_global_dof):
        from eigen_solve import solve_generalized_eigenpairs

        K_11 = K_11.tocsc()
        M_11 = M_11.tocsc()
        n_modes = int(n_modes)
        eigenvalues, phi, _backend = solve_generalized_eigenpairs(
            K_11, M_11, n_modes, sigma=0, which='LM', tol=1.0e-5, maxiter=10000)

        phi = np.asarray(phi, dtype=np.float64)
        if phi.shape[0] != K_11.shape[0]:
            phi = phi.T
        eigenvalues = np.asarray(eigenvalues, dtype=np.float64).ravel()
        freqs = eigenvalues_to_frequencies(eigenvalues)
        omega = np.sqrt(np.abs(eigenvalues))

        M_diag = np.asarray(M_11.diagonal(), dtype=np.float64).ravel()
        m_modal = np.einsum('ij,ij->j', phi, M_diag[:, None] * phi)
        m_modal = np.maximum(m_modal, 1e-30)

        return cls(
            source_solution=str(source_name),
            free_dofs=np.asarray(free_dofs, dtype=np.int64),
            fixed_dofs=np.asarray(fixed_dofs, dtype=np.int64),
            index11=list(index11),
            phi=phi,
            eigenvalues=eigenvalues,
            eigenfrequencies=freqs,
            omega=omega,
            m_modal=m_modal,
            bc_hash=str(bc_hash),
            n_global_dof=int(n_global_dof),
        )

    def apply_to_solution(self, sol):
        """Attach modal data to a solution object (Eigenmodes or ModalDynamic)."""
        sol.modal_basis = self
        sol.eigenvalues = self.eigenvalues.copy()
        sol.eigenfrequencies = self.eigenfrequencies.tolist()
        sol.eigenvectors = self.full_eigenvectors()
        sol.X = self.phi.copy()
        sol.modesRemoved = 0
        sol.free_dofs = self.free_dofs
        sol.fixed_dof_indices = self.fixed_dofs

    def phi_rows_for_global_dofs(self, global_dofs):
        """Extract ``Phi_out`` (n_out, n_modes) for a list of global DOF indices."""
        rows = []
        dof_to_row = {int(d): i for i, d in enumerate(self.free_dofs)}
        for dof in global_dofs:
            dof = int(dof)
            if dof in dof_to_row:
                rows.append(self.phi[dof_to_row[dof], :])
            else:
                rows.append(np.zeros(self.n_modes, dtype=np.float64))
        return np.asarray(rows, dtype=np.float64)


def build_modal_basis_from_state(sol, source_name=None):
    """Build :class:`ModalBasis` from an already-solved Eigenmodes object."""
    name = source_name or sol.name
    if not hasattr(sol, 'X') or sol.X is None:
        raise ValueError('Solution has no eigenvector data (X).')
    phi = np.asarray(sol.X, dtype=np.float64)
    if phi.ndim != 2:
        raise ValueError('Eigenvector matrix X must be 2-D.')
    n_free = len(sol.free_dofs)
    if phi.shape[0] != n_free and phi.shape[1] == n_free:
        phi = phi.T
    if phi.shape[0] != n_free:
        raise ValueError('Eigenvector row count does not match free DOFs.')

    eigenvalues = np.asarray(sol.eigenvalues, dtype=np.float64).ravel()
    freqs = eigenvalues_to_frequencies(eigenvalues)
    omega = np.sqrt(np.abs(eigenvalues))
    M_diag = np.asarray(sol.M_11.diagonal(), dtype=np.float64).ravel()
    m_modal = np.einsum('ij,ij->j', phi, M_diag[:, None] * phi)
    m_modal = np.maximum(m_modal, 1e-30)

    n_mpcs = len(getattr(sol, 'MPCs', {}) or {})
    mesh_id = getattr(sol.mesh, 'id', None)
    bc_hash = compute_bc_hash(
        sol.mesh.nDOFs + n_mpcs, sol.fixedDOFs, n_mpcs, mesh_id)

    return ModalBasis(
        source_solution=str(name),
        free_dofs=np.asarray(sol.free_dofs, dtype=np.int64),
        fixed_dofs=np.asarray(sol.fixed_dof_indices, dtype=np.int64),
        index11=list(sol.index11),
        phi=phi,
        eigenvalues=eigenvalues,
        eigenfrequencies=freqs,
        omega=omega,
        m_modal=m_modal,
        bc_hash=bc_hash,
        n_global_dof=int(sol.mesh.nDOFs + n_mpcs),
    )


def build_modal_basis_from_solution(sol, source_name=None):
    """Build :class:`ModalBasis` from a solution after ``applyBoundaryConditions``."""
    name = source_name or sol.name
    n_modes = int(sol.results.get('modeshapes', 0))
    if n_modes <= 0:
        raise ValueError('MODESHAPES count must be positive to build a modal basis.')

    n_mpcs = len(getattr(sol, 'MPCs', {}) or {})
    mesh_id = getattr(sol.mesh, 'id', None)
    bc_hash = compute_bc_hash(
        sol.mesh.nDOFs + n_mpcs, sol.fixedDOFs, n_mpcs, mesh_id)

    basis = ModalBasis.from_eigen_solve(
        name,
        sol.K_11,
        sol.M_11,
        n_modes,
        sol.free_dofs,
        sol.fixed_dof_indices,
        sol.index11,
        bc_hash,
        sol.mesh.nDOFs + n_mpcs,
    )
    return basis


def integrate_base_motion(accel_table, dt):
    """Integrate scalar acceleration history to velocity and displacement."""
    a = np.asarray(accel_table, dtype=np.float64).ravel()
    n = len(a)
    v = np.zeros(n, dtype=np.float64)
    u = np.zeros(n, dtype=np.float64)
    if n > 1:
        dv = cumtrapz(a)
        v[1:] = dv * dt
        du = cumtrapz(v)
        u[1:] = du * dt
    return u, v, a


def build_base_acceleration_history(fixed_scale, accel_table, n_fixed):
    """
    Build ``(n_fixed, n_steps)`` base acceleration from per-DOF scale factors.

    *fixed_scale* maps fixed-partition row index -> constant multiplier (direction *
    factor from the Acceleration load). Rows without an entry remain zero.
    """
    a_scalar = np.asarray(accel_table, dtype=np.float64).ravel()
    n_steps = len(a_scalar)
    n_fixed = int(n_fixed)
    hist = np.zeros((n_fixed, n_steps), dtype=np.float64)
    for row, scale in fixed_scale.items():
        hist[int(row), :] = float(scale) * a_scalar
    return hist


def base_modal_coupling(M_11, static_S):
    """
    Base-to-modal coupling for lumped mass: ``m_w2 = M_11 @ static_S``.

    *static_S* is ``-K_11^{-1} K_12`` with shape ``(n_free, n_fixed)``.
    """
    static_S = np.asarray(static_S, dtype=np.float64)
    M_11 = M_11.tocsc()
    if M_11.nnz <= M_11.shape[0]:
        M_diag = np.asarray(M_11.diagonal(), dtype=np.float64).ravel()
        return M_diag[:, None] * static_S
    return M_11 @ static_S


def modal_force_from_base(phi, M_11, static_S, a_b_hist):
    """
    Modal load history from base acceleration.

    Returns ``Q`` with shape ``(n_modes, n_steps)`` using the lumped-mass
    coupling ``Q = -Phi.T @ M_11 @ static_S @ a_b``.
    """
    if a_b_hist.size == 0:
        n_steps = a_b_hist.shape[1] if a_b_hist.ndim == 2 else 0
        return np.zeros((phi.shape[1], n_steps), dtype=np.float64)
    m_w2 = base_modal_coupling(M_11, static_S)
    coupling = -phi.T @ m_w2
    return coupling @ a_b_hist


def static_base_influence(K_11, K_12):
    """
    Compute ``S = -K_11^{-1} K_12`` (free × fixed) using sparse direct solves.

    Returns dense ``(n_free, n_fixed)`` array.
    """
    from linear_solve import sparse_direct_solve

    K_11 = K_11.tocsc()
    K_12 = K_12.tocsc()
    n_free, n_fixed = K_12.shape
    S = np.zeros((n_free, n_fixed), dtype=np.float64)
    for j in range(n_fixed):
        rhs = K_12[:, j].toarray().ravel()
        x, _ = sparse_direct_solve(K_11, rhs)
        S[:, j] = -x
    return S


def modal_force_from_time_load(phi, M_11, F_free_hist):
    """Project ``(n_free, n_steps)`` physical load to modal coordinates."""
    return phi.T @ F_free_hist


def collect_output_dofs(sol, result_names=None):
    """
    Collect requested output DOFs for modal recovery.

    Returns ``(res_dofs, node_maps)`` where *node_maps* mirrors the legacy
    ``self.displacement[node][dof] = ...`` layout but stores global DOF indices.
    """
    if result_names is None:
        result_names = ['displacement', 'velocity', 'acceleration', 'frf_accel']
    node_dofs = ['X', 'Y', 'Z', 'RX', 'RY', 'RZ']
    res_dofs = {k: [] for k in result_names if k != 'frf_accel'}
    res_dofs['acceleration'] = res_dofs.get('acceleration', [])
    node_maps = {
        'displacement': {},
        'velocity': {},
        'acceleration': {},
        'frf_accel': {},
    }

    for result in sol.results:
        if result not in result_names:
            continue
        for key in ('plot', 'text'):
            if key not in sol.results[result]:
                continue
            for node in sol._nodes_for_result_key(result, key):
                target = node_maps.get(result, node_maps['displacement'])
                if result == 'frf_accel':
                    target = node_maps['frf_accel']
                    if node not in node_maps['acceleration']:
                        node_maps['acceleration'][node] = {}
                if result in ('displacement', 'velocity', 'acceleration', 'frf_accel'):
                    if result == 'displacement':
                        target[node] = {}
                    elif result == 'velocity':
                        target[node] = {}
                    elif result in ('acceleration', 'frf_accel'):
                        if node not in node_maps['acceleration']:
                            node_maps['acceleration'][node] = {}
                        if result == 'frf_accel':
                            target[node] = {}

                only_one = False
                res_dof = sol._result_component(result)
                if res_dof is not None and sol.mesh.NFAT[node][res_dof - 1] == 1:
                    only_one = True
                m = 0
                for nfs in range(6):
                    if sol.mesh.nodes[node].NFS[nfs] != 1:
                        continue
                    g_dof = sol.mesh.NFMT[node] + m
                    label = node_dofs[nfs]
                    eff = result
                    if result == 'frf_accel':
                        eff = 'acceleration'
                    if only_one and res_dof - 1 != nfs:
                        m += 1
                        continue
                    if result == 'displacement':
                        node_maps['displacement'].setdefault(node, {})[label] = g_dof
                    elif result == 'velocity':
                        node_maps['velocity'].setdefault(node, {})[label] = g_dof
                    elif result in ('acceleration', 'frf_accel'):
                        node_maps['acceleration'].setdefault(node, {})[label] = g_dof
                        if result == 'frf_accel':
                            node_maps['frf_accel'].setdefault(node, {})[label] = g_dof
                    if g_dof not in res_dofs.get(eff, []):
                        res_dofs.setdefault(eff, []).append(g_dof)
                    if only_one:
                        break
                    m += 1
    return res_dofs, node_maps


def ensure_modal_basis(
        sol, deck_name, modes_cache, modes_source=None, save_path=None):
    """
    Load or compute the modal basis for *sol*.

    *modes_cache* maps source solution name -> :class:`ModalBasis`.
    Returns ``(basis, loaded_from_restart)``.
    """
    from modes_io import load_modes_file, resolve_modes_path, save_modes_file

    if getattr(sol, 'modal_basis', None) is not None:
        return sol.modal_basis, True

    n_mpcs = len(getattr(sol, 'MPCs', {}) or {})
    mesh_id = getattr(sol.mesh, 'id', None)
    bc_hash = compute_bc_hash(
        sol.mesh.nDOFs + n_mpcs, sol.fixedDOFs, n_mpcs, mesh_id)

    def _check_basis(basis):
        if basis.bc_hash != bc_hash:
            raise ValueError(
                'Modal basis BC/layout mismatch (expected hash %s, got %s). '
                'Use the same mesh, boundaries, and constraints as the '
                'Eigenmodes solution.'
                % (bc_hash, basis.bc_hash))
        n_req = int(sol.results.get('modeshapes', 0) or basis.n_modes)
        if n_req > 0 and basis.n_modes < n_req:
            raise ValueError(
                'Modal basis has %d modes but %d were requested.'
                % (basis.n_modes, n_req))

    # Explicit MODES source from deck
    if modes_source:
        if isinstance(modes_source, str) and modes_source in modes_cache:
            basis = modes_cache[modes_source]
            _check_basis(basis)
            basis.apply_to_solution(sol)
            print('\tRestarting modal dynamics from in-memory basis: %s'
                  % modes_source)
            return basis, True
        path = resolve_modes_path(deck_name, modes_source)
        basis = load_modes_file(path)
        _check_basis(basis)
        basis.apply_to_solution(sol)
        print('\tRestarting modal dynamics from file: %s' % path)
        return basis, True

    # Same-run: prior Eigenmodes on this mesh in cache
    for src_name, basis in modes_cache.items():
        if basis.bc_hash != bc_hash:
            continue
        n_req = int(sol.results.get('modeshapes', 0) or 0)
        if n_req > 0 and basis.n_modes < n_req:
            continue
        basis.apply_to_solution(sol)
        print('\tRestarting modal dynamics from prior solution: %s' % src_name)
        return basis, True

    # Compute fresh eigenmodes
    print('\tComputing eigenmodes (no reusable basis found)...')
    basis = build_modal_basis_from_solution(sol, sol.name)
    basis.apply_to_solution(sol)
    if save_path:
        save_modes_file(save_path, basis, deck_name=deck_name)
    return basis, False


def _fixed_global_dof_acc_hist(sol, a_b_hist, n_free):
    """
    Map global fixed-DOF indices to their prescribed base acceleration history.

    Uses the same ``index11`` / fixed-partition layout as ``fixed_scale``.
    """
    out = {}
    if a_b_hist is None or a_b_hist.size == 0:
        return out
    for pos in range(n_free, len(sol.index11)):
        g_dof = int(sol.index11[pos])
        row = pos - n_free
        if 0 <= row < a_b_hist.shape[0]:
            out[g_dof] = a_b_hist[row, :]
    return out


def _base_input_accel_by_component(sol):
    """Prescribed base acceleration keyed by translational DOF label (X/Y/Z)."""
    accel = np.asarray(sol.accel, dtype=np.float64).ravel()
    labels = ['X', 'Y', 'Z']
    out = {}
    for load in sol.loads.values():
        if load.type != 'Acceleration':
            continue
        factor = float(load.accel_factor)
        vx = float(load.vector[0][0])
        vy = float(load.vector[1][0])
        vz = float(load.vector[2][0])
        mag = sqrt(vx * vx + vy * vy + vz * vz)
        if mag < 1e-30:
            continue
        for i, comp in enumerate((vx / mag * factor, vy / mag * factor,
                                  vz / mag * factor)):
            if abs(comp) > 0.0:
                out[labels[i]] = comp * accel
    return out


def _apply_base_acceleration_recovery(sol, all_out, acc_h, a_b_hist, n_free):
    """
    Replace zero modal rows on fixed DOFs with the input base acceleration.

    Free-DOF rows keep modal relative acceleration ``Phi @ qdd``.
    """
    fixed_acc = _fixed_global_dof_acc_hist(sol, a_b_hist, n_free)
    if not fixed_acc:
        return acc_h
    for i, g_dof in enumerate(all_out):
        hist = fixed_acc.get(int(g_dof))
        if hist is not None:
            acc_h[i, :] = hist
    return acc_h


def _pack_time_histories(phi_out, q, qd, qdd, static_out=None, relative_disp=True):
    """Build per-DOF time histories from modal coordinates."""
    disp = phi_out @ q
    vel = phi_out @ qd
    acc = phi_out @ qdd
    if static_out is not None:
        disp_abs = disp + static_out
        if relative_disp:
            disp = disp.copy()
        else:
            disp = disp_abs
    return disp, vel, acc


def run_modal_transient(sol):
    """Unified fast modal transient (force or base excitation)."""
    basis = sol.modal_basis
    if basis is None:
        raise RuntimeError('Modal basis not initialized; call ensure_modal_basis first.')

    phi = basis.phi
    omega = basis.omega
    n_modes = basis.n_modes
    n_steps = int(sol.n)
    dt = float(sol.dt)

    print('setting damping ratio...')
    zeta = np.zeros(n_modes, dtype=np.float64)
    for damp in sol.dampings:
        if len(sol.dampings) > 1:
            print('\n\tWARNING!!!\n\tMore than one damping specified for solution.')
            print('\tWill use damping:', sol.dampings[damp].name)
        if sol.dampings[damp].type == 'Viscous':
            zeta[:] = float(sol.dampings[damp].dampRatio)
        else:
            for mode in range(n_modes):
                for freq in range(len(sol.dampings[damp].table.frequency)):
                    if sol.eigenfrequencies[mode] < sol.dampings[damp].table.frequency[freq]:
                        zeta[mode] = sol.dampings[damp].table.dampRatio[freq - 1]
                        break
                    if freq == len(sol.dampings[damp].table.frequency) - 1:
                        zeta[mode] = sol.dampings[damp].table.dampRatio[freq]
        break

    M = len(sol.free_dofs)
    N = len(sol.fixed_dof_indices)

    print('integrating modal response (%d modes, %d steps)...'
          % (n_modes, n_steps))
    if sol.hasBaseMotion:
        fixed_scale = {}
        A_full = sol.F[sol.index11]
        for row in range(len(sol.index11)):
            val = float(A_full[row][0]) if hasattr(A_full[row], '__len__') else float(A_full[row])
            if abs(val) > 0.0 and row >= M:
                fixed_scale[row - M] = val
        a_b_hist = build_base_acceleration_history(fixed_scale, sol.accel, N)
        static_S = static_base_influence(sol.K_11, sol.K_12)
        sol._static_S = static_S
        Q = modal_force_from_base(phi, sol.M_11, static_S, a_b_hist)
        u_b, _v_b, _ = integrate_base_motion(sol.accel, dt)
        u_b_hist = np.zeros((N, n_steps), dtype=np.float64)
        for row, scale in fixed_scale.items():
            u_b_hist[int(row), :] = scale * u_b
        sol._u_b_hist = u_b_hist
    else:
        F_1 = sol.F[sol.index11[:M]]
        row_idx = []
        col_data = []
        n_free = M
        force_scale = []
        for r in range(n_free):
            val = float(F_1[r][0]) if hasattr(F_1[r], '__len__') else float(F_1[r])
            if abs(val) > 1e-30:
                force_scale.append((r, val))
        F_free = np.zeros((n_free, n_steps), dtype=np.float64)
        for r, val in force_scale:
            F_free[r, :] = val * np.asarray(sol.force, dtype=np.float64).ravel()
        Q = modal_force_from_time_load(phi, sol.M_11, F_free)
        static_S = None
        u_b_hist = None

    q, qd, qdd = newmark_modal_decoupled(omega, zeta, Q, dt)

    res_dofs, node_maps = collect_output_dofs(sol)
    sol.displacement = {}
    sol.velocity = {}
    sol.acceleration = {}
    sol.frf_accel = {}

    all_out = sorted(set(
        res_dofs.get('displacement', [])
        + res_dofs.get('velocity', [])
        + res_dofs.get('acceleration', [])))

    if not all_out:
        print('\tNo nodal output DOFs requested.')
    else:
        phi_out = basis.phi_rows_for_global_dofs(all_out)
        out_index = {d: i for i, d in enumerate(all_out)}

        static_out = None
        if sol.hasBaseMotion and static_S is not None and u_b_hist.shape[0] > 0:
            static_full = static_S @ u_b_hist
            static_out = np.zeros((len(all_out), n_steps), dtype=np.float64)
            free_list = list(sol.free_dofs)
            for i, g_dof in enumerate(all_out):
                if g_dof in free_list:
                    static_out[i, :] = static_full[free_list.index(g_dof), :]

        disp_h, vel_h, acc_h = _pack_time_histories(
            phi_out, q, qd, qdd, static_out=static_out, relative_disp=True)

        if sol.hasBaseMotion:
            acc_h = _apply_base_acceleration_recovery(
                sol, all_out, acc_h, a_b_hist, M)
            sol.base_accel = _base_input_accel_by_component(sol)

        for label_map, hist, key in (
                (node_maps['displacement'], disp_h, 'displacement'),
                (node_maps['velocity'], vel_h, 'velocity'),
                (node_maps['acceleration'], acc_h, 'acceleration')):
            for node, dofs in label_map.items():
                target = getattr(sol, key)
                target[node] = {}
                for dof_name, g_dof in dofs.items():
                    if g_dof in out_index:
                        target[node][dof_name] = hist[out_index[g_dof], :].tolist()

        if node_maps.get('frf_accel'):
            for node, dofs in node_maps['frf_accel'].items():
                for dof_name, g_dof in dofs.items():
                    if g_dof not in out_index:
                        continue
                    sig = acc_h[out_index[g_dof], :]
                    freq, real, imag, magn, phase = _fwd_fft(sig)
                    sol.frf_accel.setdefault(node, {})[dof_name] = {
                        'MAGN': magn.tolist(), 'PHASE': phase.tolist()}
                    if not hasattr(sol, 'freq'):
                        sol.freq = (1.0 / dt) / 2.0
                        sol.df = sol.freq / len(magn)
                        sol.f = np.arange(0.0, sol.freq, sol.df).tolist()

        if sol.hasBaseMotion and getattr(sol, 'base_accel', None):
            sol.acceleration[0] = {
                k: (v.tolist() if hasattr(v, 'tolist') else list(v))
                for k, v in sol.base_accel.items()}

    if 'stress' in getattr(sol, 'results', {}):
        recover_modal_element_stress_history(sol, q, static_S, u_b_hist)

    from modal_dynamic_io import store_modal_dynamic_export
    store_modal_dynamic_export(sol)


def _global_displacement_vector(sol, u_free_vec, u_b_step=None):
    """Assemble physical ``u`` (mesh DOFs) from free-DOF modal values."""
    n_dof = sol.mesh.nDOFs
    u = np.zeros(n_dof, dtype=np.float64)
    for i, dof in enumerate(sol.free_dofs):
        g = int(dof)
        if 0 <= g < n_dof:
            u[g] = float(u_free_vec[i])
    if u_b_step is not None and getattr(sol, 'hasBaseMotion', False):
        M = len(sol.free_dofs)
        for row, val in enumerate(np.asarray(u_b_step, dtype=np.float64).ravel()):
            g_idx = M + row
            if g_idx < len(sol.index11):
                g = int(sol.index11[g_idx])
                if 0 <= g < n_dof:
                    u[g] = float(val)
    else:
        for dof, val in (getattr(sol, 'fixedDOFs', {}) or {}).items():
            g = int(dof)
            if 0 <= g < n_dof:
                u[g] = float(val)
    return u


def recover_modal_element_stress_history(sol, q, static_S, u_b_hist):
    """
    Time history of element stress invariants for elements requested in RESULTS.

    Stores ``sol.element_stress_history[eid][component] -> list`` and peak
    envelope on ``element.solutions[sol.name]['stress']`` for the viewer.
    """
    basis = sol.modal_basis
    if basis is None:
        return
    element_ids = list(sol._elements_for_result('stress'))
    if not element_ids:
        return

    n_steps = int(sol.n)
    phi = basis.phi
    u_free = phi @ q
    if sol.hasBaseMotion and static_S is not None and u_b_hist is not None:
        if u_b_hist.shape[0] > 0:
            u_free = u_free + static_S @ u_b_hist

    stress_keys = ('VonMises', 'MaxPrinc', 'MinPrinc', 'MaxShear')
    history = {eid: {k: [] for k in stress_keys} for eid in element_ids}
    nfmt = sol.mesh.NFMT
    sol_name = sol.name
    report_every = max(1, n_steps // 10)

    print('\tRecovering element stress time histories (%d elements, %d steps)...'
          % (len(element_ids), n_steps))
    from parallel_assembly import _element_displacement_vector

    peak = {eid: {k: 0.0 for k in stress_keys} for eid in element_ids}
    for step in range(n_steps):
        if step % report_every == 0 and step > 0:
            print('\t  stress recovery: %d%%' % int(100.0 * step / n_steps))
        u_b = u_b_hist[:, step] if (
            u_b_hist is not None and u_b_hist.shape[0] > 0) else None
        u = _global_displacement_vector(sol, u_free[:, step], u_b_step=u_b)
        for eid in element_ids:
            element = sol.mesh.elements[eid]
            if sol_name not in element.solutions:
                element.solutions[sol_name] = {}
            u_el = _element_displacement_vector(element, u, nfmt)
            element.calcStrain(u_el, False, True, sol_name)
            nodal = (
                element.solutions.get(sol_name, {})
                .get('stress', {})
                .get('nodal', {})
            )
            rec = nodal.get(1) or next(iter(nodal.values()), None)
            if not isinstance(rec, dict):
                for k in stress_keys:
                    history[eid][k].append(0.0)
                continue
            for k in stress_keys:
                val = float(rec.get(k, 0.0))
                history[eid][k].append(val)
                if abs(val) > abs(peak[eid][k]):
                    peak[eid][k] = val

    sol.element_stress_history = history
    for eid in element_ids:
        element = sol.mesh.elements[eid]
        element.solutions.setdefault(sol_name, {})
        element.solutions[sol_name]['stress'] = {
            'nodal': {
                1: {k: peak[eid][k] for k in stress_keys},
            },
        }


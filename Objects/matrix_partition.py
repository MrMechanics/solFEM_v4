# -*- coding: utf-8 -*-
"""
Fast extraction of free/fixed partitions of sparse K and lumped M.

Replaces repeated fancy indexing in :meth:`Solution.applyBoundaryConditions`
with a single pass using integer DOF arrays.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp


@dataclass
class MatrixPartition:
    index11: list
    free_dofs: np.ndarray
    fixed_dofs: np.ndarray
    K_11: sp.csc_matrix
    K_12: sp.csc_matrix | None
    K_22: sp.csc_matrix | None
    M_11: sp.csc_matrix | None
    M_12: sp.csc_matrix | None
    M_22: sp.csc_matrix | None


def _mass_csc(mass_diag, n_dof):
    if mass_diag is None:
        return None
    if sp.issparse(mass_diag):
        M = mass_diag.tocsc()
        if M.shape[0] != n_dof:
            raise ValueError('Mass matrix size mismatch.')
        return M
    vec = np.asarray(mass_diag, dtype=np.float64).ravel()
    if len(vec) != n_dof:
        raise ValueError('Mass vector length mismatch.')
    return sp.diags(vec, 0, format='csc')


def partition_constrained_system(
        K, mass_diag, n_dof, fixed_dofs, need_coupling_blocks=False):
    """
    Build ``K_11`` / ``M_11`` (and optional coupling blocks) for BC-reduced systems.

    *fixed_dofs* maps global DOF index -> prescribed value (values unused here).
    """
    fixed_set = set(int(d) for d in fixed_dofs.keys())
    free = np.array(
        [i for i in range(int(n_dof)) if i not in fixed_set], dtype=np.int64)
    fixed = np.array(sorted(fixed_set), dtype=np.int64)
    index11 = free.tolist() + fixed.tolist()

    K = K.tocsc()
    K_11 = K[free][:, free].tocsc()
    K_12 = K_22 = None
    if need_coupling_blocks and len(fixed) > 0:
        K_12 = K[free][:, fixed].tocsc()
        K_22 = K[fixed][:, fixed].tocsc()

    M_11 = M_12 = M_22 = None
    M = _mass_csc(mass_diag, n_dof)
    if M is not None:
        M_11 = M[free][:, free].tocsc()
        if need_coupling_blocks and len(fixed) > 0:
            M_12 = M[free][:, fixed].tocsc()
            M_22 = M[fixed][:, fixed].tocsc()

    return MatrixPartition(
        index11=index11,
        free_dofs=free,
        fixed_dofs=fixed,
        K_11=K_11,
        K_12=K_12,
        K_22=K_22,
        M_11=M_11,
        M_12=M_12,
        M_22=M_22,
    )

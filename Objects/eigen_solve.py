# -*- coding: utf-8 -*-
"""
Generalized eigenvalue solver K x = lambda M x near a shift.

Uses Intel MKL PARDISO factorization of (K - sigma M) once, then ARPACK
(SciPy ``eigsh``) with a custom shift-invert operator — similar to CalculiX
*FREQUENCY* with SOLVER=PARDISO.
"""

from __future__ import annotations

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import ArpackNoConvergence, LinearOperator, eigsh

from linear_solve import configured_solver_threads, pypardiso_available


def _eigsh_shift_invert_scipy(K, M, k, sigma, which, tol, maxiter):
    return eigsh(
        K, k=k, M=M, sigma=sigma, which=which, tol=tol, maxiter=maxiter)


def _eigsh_shift_invert_pardiso(K, M, k, sigma, which, tol, maxiter):
    from pypardiso import factorized

    K = K.tocsc()
    M = M.tocsc()
    n = K.shape[0]
    shifted = (K - float(sigma) * M).tocsc()
    solve_shifted = factorized(shifted)

    def op_matvec(v):
        return solve_shifted(v)

    OPinv = LinearOperator((n, n), matvec=op_matvec, dtype=np.float64)
    return eigsh(
        K, k=k, M=M, sigma=sigma, which=which, tol=tol, maxiter=maxiter,
        OPinv=OPinv)


def solve_generalized_eigenpairs(
        K, M, k, sigma=0.0, which='LM', tol=1e-5, maxiter=10000):
    """
    Return ``(eigenvalues, eigenvectors, backend_name)`` for the lowest modes
    near *sigma* (shift-invert, ``which='LM'`` on transformed spectrum).
    """
    K = K.tocsc()
    M = M.tocsc()
    k = int(k)
    if k <= 0:
        raise ValueError('Number of modes must be positive.')

    backend = 'scipy-eigsh'
    if pypardiso_available():
        try:
            vals, vecs = _eigsh_shift_invert_pardiso(
                K, M, k, sigma, which, tol, maxiter)
            backend = 'pypardiso-shift-invert'
            return vals, vecs, backend
        except Exception as exc:
            print(
                '\tPARDISO shift-invert eigen solve failed (%s); '
                'falling back to SciPy.' % exc)

    vals, vecs = _eigsh_shift_invert_scipy(
        K, M, k, sigma, which, tol, maxiter)
    return vals, vecs, backend


def print_eigen_solver_banner():
    nthr = configured_solver_threads()
    if pypardiso_available():
        if nthr is not None:
            print(
                '\tEigen solver: ARPACK shift-invert, MKL PARDISO '
                '(%d processors)' % nthr)
        else:
            print(
                '\tEigen solver: ARPACK shift-invert, MKL PARDISO '
                '(default processors)')
    else:
        print(
            '\tEigen solver: ARPACK shift-invert, SciPy SuperLU '
            '(pypardiso not available)')

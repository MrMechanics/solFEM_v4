# -*- coding: utf-8 -*-
"""
Sparse direct linear solvers for static FE analysis.

Uses Intel MKL PARDISO via ``pypardiso`` when available, with
``scipy.sparse.linalg.spsolve`` (SuperLU) as fallback.

Thread count (MKL OpenMP) and parallel matrix assembly can be set before
the first solve with ``configure_solver_threads(n)`` or the environment
variable ``SOLFEM_SOLVER_THREADS``.
"""

from __future__ import annotations

import os

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve as scipy_spsolve

_PYPARDISO = None
_PYPARDISO_TRIED = False
_LAST_BACKEND = None
_CONFIGURED_THREADS = None


def _apply_thread_env(num_threads):
    if num_threads is None:
        return
    n = max(1, int(num_threads))
    os.environ['MKL_NUM_THREADS'] = str(n)
    os.environ['OMP_NUM_THREADS'] = str(n)


def configure_solver_threads(num_threads=None):
    """
    Set MKL / OpenMP thread count for PARDISO and parallel matrix assembly.

    Call before the first static solve in a process. If *num_threads*
    is ``None``, reads ``SOLFEM_SOLVER_THREADS`` when set.
    """
    global _CONFIGURED_THREADS
    if num_threads is None:
        env = os.environ.get('SOLFEM_SOLVER_THREADS', '').strip()
        if not env:
            return
        num_threads = int(env)
    _CONFIGURED_THREADS = max(1, int(num_threads))
    _apply_thread_env(_CONFIGURED_THREADS)


def configured_solver_threads():
    """Thread count set by :func:`configure_solver_threads`, or ``None``."""
    return _CONFIGURED_THREADS


def default_solver_thread_count():
    """Suggested default (logical CPU count, at least 1)."""
    return max(1, int(os.cpu_count() or 1))


def last_solve_backend():
    """``'pypardiso'``, ``'scipy'``, or ``None`` before any solve."""
    return _LAST_BACKEND


def pypardiso_available():
    """True when ``pypardiso`` and MKL can be loaded."""
    return _get_pypardiso() is not None


def _get_pypardiso():
    global _PYPARDISO, _PYPARDISO_TRIED
    if _PYPARDISO_TRIED:
        return _PYPARDISO
    _PYPARDISO_TRIED = True
    if _CONFIGURED_THREADS is None:
        configure_solver_threads()
    try:
        from pypardiso import spsolve as pardiso_spsolve
        _PYPARDISO = pardiso_spsolve
    except Exception:
        _PYPARDISO = None
    return _PYPARDISO


def sparse_direct_solve(K, rhs, prefer_pardiso=True, fallback=True):
    """
    Solve ``K @ x = rhs`` for static FE systems.

    Returns ``(x, backend)`` where *backend* is ``'pypardiso'`` or ``'scipy'``.
  Raises the underlying exception if PARDISO fails and *fallback* is false.
    """
    global _LAST_BACKEND

    rhs = np.asarray(rhs, dtype=np.float64).ravel()
    if not sp.issparse(K):
        K = sp.csc_matrix(K)
    elif K.format != 'csc':
        K = K.tocsc()

    pardiso = _get_pypardiso() if prefer_pardiso else None
    if pardiso is not None:
        try:
            x = np.asarray(pardiso(K, rhs), dtype=np.float64).ravel()
            _LAST_BACKEND = 'pypardiso'
            return x, _LAST_BACKEND
        except Exception:
            if not fallback:
                raise

    x = np.asarray(scipy_spsolve(K, rhs), dtype=np.float64).ravel()
    _LAST_BACKEND = 'scipy'
    return x, _LAST_BACKEND

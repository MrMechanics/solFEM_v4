#
#	pardisolu.py
#  --------------
#
#	Lowest eigenpairs of K x = lambda M x.
#	The shift-invert factorization uses Intel MKL PARDISO when
#	pypardiso imports, and SciPy SuperLU otherwise.
#


import os

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import LinearOperator, eigsh, spsolve


def pardiso_available():
    try:
        import pypardiso  # noqa: F401
        return True
    except Exception:
        return False


def _as_csc(A):
    if sp.issparse(A):
        return A.tocsc()
    return sp.csc_matrix(A)


def _pardiso_matrix(A, indefinite):
    '''
    Matrix PARDISO will actually factor.

    Symmetric positive-definite type 2 reads only one triangle. Passing
    both triangles makes it write off the end of its index arrays (the
    access violation that dropped the eigen solve back to SuperLU).
    Unsymmetric type 11 keeps every entry.
    '''
    A = A.tocsr().astype(np.float64)
    A.sum_duplicates()
    if not indefinite:
        A = sp.triu(A, format='csr')
        A.sum_duplicates()
    A.sort_indices()
    A.eliminate_zeros()
    return A


def _mkl_set_num_threads(lib, n):
    '''
    Set the MKL thread count through the C entry point.

    Linux oneMKL aliases mkl_set_num_threads to the Fortran symbol
    mkl_set_num_threads_, which dereferences its argument. Passing the
    thread count by value segfaults there. MKL_Set_Num_Threads takes
    the integer by value. Windows keeps the by-value C symbol under
    the lowercase name.
    '''
    import ctypes
    import sys
    n = int(n)
    if sys.platform.startswith('linux'):
        fn = getattr(lib, 'MKL_Set_Num_Threads', None)
        if fn is not None:
            fn.argtypes = [ctypes.c_int]
            fn.restype = None
            fn(n)
            return
        fn = lib.mkl_set_num_threads
        fn.argtypes = [ctypes.POINTER(ctypes.c_int)]
        fn.restype = None
        fn(ctypes.byref(ctypes.c_int(n)))
        return
    lib.mkl_set_num_threads(n)


def _pardiso_threads():
    '''Use the thread count the driver asked for. MKL ignores the environment variable after it has started.'''
    try:
        from pypardiso import ps
        n = int(os.environ.get('MKL_NUM_THREADS', '0') or 0)
        if n <= 0:
            n = os.cpu_count() or 1
        _mkl_set_num_threads(ps.libmkl, n)
    except Exception:
        pass


def _pardiso_shift_invert(K, M, k, sigma, which, tol, maxiter, indefinite):
    '''Factor (K - sigma M) once with PARDISO and pass that solve to ARPACK.'''
    from pypardiso import ps

    # One global PARDISO instance. A second PyPardisoSolver crashes on Windows.
    # 2 = real symmetric positive definite. Lagrange rows have a zero
    # diagonal, and PARDISO's symmetric-indefinite type rejects that pivot,
    # so those systems are solved as general real matrices (type 11).
    _pardiso_threads()
    ps.set_matrix_type(11 if indefinite else 2)
    ps.remove_stored_factorization()
    shifted = _pardiso_matrix(K - float(sigma) * M, indefinite)
    ps.factorize(shifted)
    n = K.shape[0]

    def op_matvec(v):
        y = ps.solve(shifted, np.asarray(v, dtype=np.float64))
        return np.asarray(y, dtype=np.float64).reshape(-1)

    return eigsh(
        K, k=k, M=M, sigma=sigma, which=which, tol=tol, maxiter=maxiter,
        OPinv=LinearOperator((n, n), matvec=op_matvec, dtype=np.float64))


def solve_multi_rhs(K, B, indefinite=False):
    '''Solve K X = B without forming K inverse. Returns a CSC matrix.'''
    K = _as_csc(K)
    if sp.issparse(B):
        B = B.toarray()
    B = np.asarray(B, dtype=np.float64)
    if B.ndim == 1:
        B = B.reshape(-1, 1)
    n, nrhs = B.shape
    X = np.zeros((n, nrhs), dtype=np.float64)
    if pardiso_available():
        try:
            from pypardiso import ps
            _pardiso_threads()
            ps.set_matrix_type(11 if indefinite else 2)
            ps.remove_stored_factorization()
            A = _pardiso_matrix(K, indefinite)
            ps.factorize(A)
            for start in range(0, nrhs, 32):
                block = np.ascontiguousarray(B[:, start:start + 32])
                solved = np.asarray(ps.solve(A, block), dtype=np.float64)
                X[:, start:start + block.shape[1]] = solved.reshape(n, block.shape[1])
            return sp.csc_matrix(X)
        except Exception as exc:
            print('\tPARDISO multi-rhs solve failed (%s); using SciPy.' % exc)
    solved = spsolve(K, B)
    return sp.csc_matrix(np.asarray(solved, dtype=np.float64).reshape(n, nrhs))


def solve_generalized_eigenpairs(
        K, M, k, sigma=0.0, which='LM', tol=1.0e-5, maxiter=10000,
        indefinite=False):
    '''
    Return (eigenvalues, eigenvectors, backend).
    backend is 'pypardiso-shift-invert' or 'scipy-superlu'.
    '''
    K = _as_csc(K)
    if sp.issparse(M):
        M = M.tocsc()
    else:
        M = sp.diags(np.asarray(M, dtype=np.float64).reshape(-1), 0, format='csc')
    k = int(k)
    if pardiso_available():
        try:
            vals, vecs = _pardiso_shift_invert(
                K, M, k, sigma, which, tol, maxiter, indefinite)
            return vals, vecs, 'pypardiso-shift-invert'
        except Exception as exc:
            print('\tPARDISO eigen solve failed (%s); using SciPy SuperLU.' % exc)
    vals, vecs = eigsh(
        K, k=k, M=M, sigma=sigma, which=which, tol=tol, maxiter=maxiter)
    return vals, vecs, 'scipy-superlu'

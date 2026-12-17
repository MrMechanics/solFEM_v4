#
#	superelement.py
#  -----------------
#
#	Craig-Bampton reduction of one mesh.
#	Boundary degrees of freedom are kept. The interior is replaced by
#	constraint modes plus a truncated set of fixed-interface modes.
#	Mass is the lumped diagonal already stored on the mesh.
#


import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla


def _as_csc(block):
    if sp.issparse(block):
        return block.tocsc()
    return sp.csc_matrix(block)


def reduce_craig_bampton(K, Mdiag, free_dofs, boundary_dofs, n_modes):
    '''
    Reduce the free model onto boundary_dofs plus up to n_modes
    fixed-interface modes.

    K is the full sparse stiffness (all mesh DOFs).
    Mdiag is the lumped mass of length nDOFs.
    free_dofs and boundary_dofs are global DOF indices.
    Boundary DOFs that are not free are ignored.

    Returns a dict with K_red, M_red, bset, iset, Psi, Phi, omega.
    The reduced vector is [u_boundary; q].
    '''
    free = [int(d) for d in free_dofs]
    free_set = set(free)
    bset = [int(d) for d in boundary_dofs if int(d) in free_set]
    if len(bset) == 0:
        raise RuntimeError('Craig-Bampton reduction has no free boundary degrees of freedom.')
    b_set = set(bset)
    iset = [int(d) for d in free if int(d) not in b_set]
    nb = len(bset)
    ni = len(iset)

    Kbb = K[np.ix_(bset, bset)].toarray().astype(float)
    Mb = np.asarray(Mdiag[bset], dtype=float).reshape(-1)

    if ni == 0:
        return {
            'K': Kbb,
            'M': np.diag(Mb),
            'bset': bset,
            'iset': iset,
            'Psi': np.zeros((0, nb)),
            'Phi': np.zeros((0, 0)),
            'omega': np.zeros(0),
            'nb': nb,
            'nq': 0,
            'ni': 0,
        }

    Kib = K[np.ix_(iset, bset)].toarray().astype(float)
    Kii = _as_csc(K[np.ix_(iset, iset)]).astype(float)
    Mi = np.asarray(Mdiag[iset], dtype=float).reshape(-1)
    positive = Mi[Mi > 0.0]
    floor = 1e-14 * (float(np.mean(positive)) if positive.size else 1.0)
    n_floor = int(np.count_nonzero(Mi < floor))
    if n_floor:
        Mi = Mi.copy()
        Mi[Mi < floor] = floor

    try:
        lu = spla.splu(Kii)
    except RuntimeError as ee:
        raise RuntimeError(
            'Interior stiffness is singular. Retain more interface nodes '
            'so each part is held when the boundary is fixed. (%s)' % ee)
    Psi = lu.solve(-Kib)

    n_keep = int(n_modes)
    if ni < 2 or n_keep < 1:
        Phi = np.zeros((ni, 0))
        omega = np.zeros(0)
    else:
        k = min(n_keep, ni - 1)
        Mii = sp.diags(Mi, 0, format='csc')
        try:
            from pardisolu import solve_generalized_eigenpairs
            evals, vecs, backend = solve_generalized_eigenpairs(
                Kii, Mii, k, tol=1.0e-5, maxiter=400, indefinite=False)
            print('\tFixed-interface eigen solver: %s' % backend)
        except Exception as ee:
            print('\tWARNING: fixed-interface eigenproblem did not converge (%s).' % ee)
            print('\tContinuing with constraint modes only.')
            Phi = np.zeros((ni, 0))
            omega = np.zeros(0)
        else:
            evals = np.real(np.asarray(evals, dtype=float))
            vecs = np.real(np.asarray(vecs, dtype=float))
            order = np.argsort(evals)
            evals = evals[order]
            vecs = vecs[:, order]
            Phi = np.zeros_like(vecs)
            omega = np.zeros(len(evals))
            for i in range(len(evals)):
                mnorm = float(np.sqrt(np.dot(vecs[:, i], Mi * vecs[:, i])))
                if mnorm < 1e-30:
                    mnorm = 1.0
                Phi[:, i] = vecs[:, i] / mnorm
                omega[i] = float(np.sqrt(max(evals[i], 0.0)))

    nq = Phi.shape[1]
    Kii_Phi = Kii.dot(Phi) if nq else np.zeros((ni, 0))
    Kred = np.zeros((nb + nq, nb + nq))
    Kred[:nb, :nb] = Kbb + Kib.T.dot(Psi)
    if nq:
        Kbq = Kib.T.dot(Phi) + Psi.T.dot(Kii_Phi)
        Kred[:nb, nb:] = Kbq
        Kred[nb:, :nb] = Kbq.T
        Kred[nb:, nb:] = Phi.T.dot(Kii_Phi)

    Mred = np.zeros((nb + nq, nb + nq))
    Mred[:nb, :nb] = np.diag(Mb) + (Psi.T * Mi).dot(Psi)
    if nq:
        Mbq = (Psi.T * Mi).dot(Phi)
        Mred[:nb, nb:] = Mbq
        Mred[nb:, :nb] = Mbq.T
        Mred[nb:, nb:] = (Phi.T * Mi).dot(Phi)

    return {
        'K': Kred,
        'M': Mred,
        'bset': bset,
        'iset': iset,
        'Psi': Psi,
        'Phi': Phi,
        'omega': omega,
        'nb': nb,
        'nq': nq,
        'ni': ni,
        'mass_floor_dofs': n_floor,
    }


def expand_displacement(cb, z, n_dofs, fixed):
    '''Rebuild a full mesh displacement from the reduced vector z = [u_b; q].'''
    u = np.zeros(n_dofs)
    nb = cb['nb']
    ub = np.asarray(z[:nb], dtype=float).reshape(-1)
    q = np.asarray(z[nb:], dtype=float).reshape(-1)
    u[cb['bset']] = ub
    if cb['ni'] and (ub.size or q.size):
        ui = cb['Psi'].dot(ub)
        if q.size and cb['Phi'].shape[1]:
            ui = ui + cb['Phi'].dot(q)
        u[cb['iset']] = ui
    for dof, val in fixed.items():
        if 0 <= int(dof) < n_dofs:
            u[int(dof)] = float(val)
    return u


def project_force(cb, F_global):
    '''
    Reduce a full-mesh force vector onto [u_b; q].
    Boundary forces stay on u_b. Interior forces load the constraint
    modes and the fixed-interface modes.
    '''
    F = np.asarray(F_global, dtype=float).reshape(-1)
    nb = cb['nb']
    nq = cb['nq']
    Fz = np.zeros(nb + nq)
    Fb = F[cb['bset']]
    if cb['ni']:
        Fi = F[cb['iset']]
        Fz[:nb] = Fb + cb['Psi'].T.dot(Fi)
        if nq:
            Fz[nb:] = cb['Phi'].T.dot(Fi)
    else:
        Fz[:nb] = Fb
    return Fz

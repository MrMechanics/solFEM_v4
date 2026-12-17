#
#	harmoniceq.py
#  ----------------
#
#	Newton on a condensed M, C, K with a contact force, in time
#	(Newmark) and in a Fourier series (harmonic balance).
#	The contact callable is force_and_tangent(y) -> Fc, Kt, n_closed.
#	Residual is M a + C v + K y + Fc - Fext.
#


import numpy as np


def n_unknowns(n, H):
    return int(n) * (1 + 2 * int(H))


def unpack_coeffs(x, n, H):
    '''x packed as c0, then (ck, sk) for k = 1..H. Each block length n.'''
    x = np.asarray(x, dtype=float).reshape(-1)
    H = int(H)
    n = int(n)
    c0 = x[0:n].copy()
    cos = np.zeros((H, n))
    sin = np.zeros((H, n))
    p = n
    for k in range(H):
        cos[k] = x[p:p + n]
        sin[k] = x[p + n:p + 2 * n]
        p += 2 * n
    return c0, cos, sin


def pack_coeffs(c0, cos, sin):
    parts = [np.asarray(c0, dtype=float).reshape(-1)]
    H = cos.shape[0]
    for k in range(H):
        parts.append(np.asarray(cos[k], dtype=float).reshape(-1))
        parts.append(np.asarray(sin[k], dtype=float).reshape(-1))
    return np.concatenate(parts)


def sample_angles(n_samples):
    n_samples = int(n_samples)
    return 2.0 * np.pi * np.arange(n_samples) / float(n_samples)


def reconstruct(c0, cos, sin, theta):
    '''Displacement at each angle. Shape (n_samples, n).'''
    U = np.zeros((len(theta), c0.size))
    U[:] = c0
    for k in range(cos.shape[0]):
        ang = (k + 1) * theta
        U += np.outer(np.cos(ang), cos[k])
        U += np.outer(np.sin(ang), sin[k])
    return U


def dft_blocks(F_time, H):
    '''
    Fourier coefficients of samples over one period.
    F_time shape (n_samples, n). Returns c0, cos, sin with the
    same normalization as reconstruct (a unit cosine comes back as 1).
    '''
    F_time = np.asarray(F_time, dtype=float)
    n_samples = F_time.shape[0]
    n = F_time.shape[1]
    H = int(H)
    theta = sample_angles(n_samples)
    c0 = F_time.mean(axis=0)
    cos = np.zeros((H, n))
    sin = np.zeros((H, n))
    for k in range(1, H + 1):
        ang = k * theta
        cos[k - 1] = (2.0 / n_samples) * F_time.T.dot(np.cos(ang))
        sin[k - 1] = (2.0 / n_samples) * F_time.T.dot(np.sin(ang))
    return c0, cos, sin


def contact_over_period(y_of_sample, contact, H):
    '''
    Evaluate contact at each sample.
    Returns Fc coefficients and a list of tangent matrices (one per sample).
    '''
    n_samples = len(y_of_sample)
    n = y_of_sample[0].size
    F_time = np.zeros((n_samples, n))
    tangents = []
    closed = []
    for j, y in enumerate(y_of_sample):
        Fc, Kt, n_closed = contact(y)
        F_time[j] = Fc
        tangents.append(Kt)
        closed.append(n_closed)
    c0, cos, sin = dft_blocks(F_time, H)
    return c0, cos, sin, tangents, closed


def linear_residual_and_jacobian(c0, cos, sin, K, M, C, F0, Fcos, omega):
    '''
    Linear part of the harmonic residual and its Jacobian.
    F0 is the constant (preload) force. Fcos is the cosine amplitude
    of harmonic 1 (base inertia). Sine of the external force is zero.
    '''
    H = cos.shape[0]
    n = c0.size
    n_unk = n_unknowns(n, H)
    R = np.zeros(n_unk)
    J = np.zeros((n_unk, n_unk))
    R[0:n] = K.dot(c0) - F0
    J[0:n, 0:n] = K
    w = float(omega)
    for k in range(1, H + 1):
        ic = n + (k - 1) * 2 * n
        is_ = ic + n
        dyn = K - (k * w) ** 2 * M
        damp = (k * w) * C
        ck = cos[k - 1]
        sk = sin[k - 1]
        R[ic:ic + n] = dyn.dot(ck) + damp.dot(sk)
        R[is_:is_ + n] = dyn.dot(sk) - damp.dot(ck)
        if k == 1:
            R[ic:ic + n] -= Fcos
        J[ic:ic + n, ic:ic + n] = dyn
        J[ic:ic + n, is_:is_ + n] = damp
        J[is_:is_ + n, ic:ic + n] = -damp
        J[is_:is_ + n, is_:is_ + n] = dyn
    return R, J


def add_contact_coefficients(R, c0, cos, sin):
    n = c0.size
    R[0:n] += c0
    H = cos.shape[0]
    for k in range(H):
        ic = n + k * 2 * n
        R[ic:ic + n] += cos[k]
        R[ic + n:ic + 2 * n] += sin[k]


def add_contact_jacobian(J, tangents, H):
    '''Fourier linearization of Fc(t) = Kt(t) y(t).'''
    n_samples = len(tangents)
    if n_samples == 0:
        return
    n = tangents[0].shape[0]
    theta = sample_angles(n_samples)
    H = int(H)
    blocks = [('c', 0)]
    for k in range(1, H + 1):
        blocks.append(('c', k))
        blocks.append(('s', k))

    def basis(kind, k, th):
        if k == 0:
            return 1.0
        ang = k * th
        if kind == 'c':
            return np.cos(ang)
        return np.sin(ang)

    def slot(kind, k):
        if k == 0:
            return 0
        if kind == 'c':
            return 1 + (k - 1) * 2
        return 2 + (k - 1) * 2

    for j, Kt in enumerate(tangents):
        th = theta[j]
        bases = [(kind, k, basis(kind, k, th)) for kind, k in blocks]
        for kind_o, k_o, b_o in bases:
            if k_o == 0:
                w_out = 1.0 / n_samples
            else:
                w_out = (2.0 / n_samples) * b_o
            bo = slot(kind_o, k_o)
            for kind_i, k_i, b_i in bases:
                bi = slot(kind_i, k_i)
                J[bo * n:(bo + 1) * n, bi * n:(bi + 1) * n] += (w_out * b_i) * Kt


def harmonic_balance(K, M, C, F0, Fcos, omega, contact, H, y_static, x0=None,
                     n_samples=None, maxiter=25, tol=1e-8):
    '''
    Solve for one periodic response at angular frequency omega.
    y_static is the preload displacement, used when x0 is omitted.
    Returns the packed coefficient vector, the last residual norm, and
    whether the residual met tol.
    '''
    n = K.shape[0]
    H = int(H)
    if n_samples is None:
        n_samples = max(32, 8 * (2 * H + 1))
    if x0 is None:
        c0 = np.asarray(y_static, dtype=float).reshape(-1)
        cos = np.zeros((H, n))
        sin = np.zeros((H, n))
        x = pack_coeffs(c0, cos, sin)
    else:
        x = np.asarray(x0, dtype=float).reshape(-1).copy()

    def residual(x_try, with_jacobian):
        c0, cos, sin = unpack_coeffs(x_try, n, H)
        theta = sample_angles(n_samples)
        U = reconstruct(c0, cos, sin, theta)
        Fc0, Fcos_c, Fsin_c, tangents, closed = contact_over_period(U, contact, H)
        R, J = linear_residual_and_jacobian(c0, cos, sin, K, M, C, F0, Fcos, omega)
        add_contact_coefficients(R, Fc0, Fcos_c, Fsin_c)
        if with_jacobian:
            add_contact_jacobian(J, tangents, H)
        n_closed = int(np.mean(closed)) if closed else 0
        return R, J, n_closed

    converged = False
    last = 0.0
    info_closed = 0
    for it in range(int(maxiter)):
        R, J, info_closed = residual(x, True)
        last = float(np.linalg.norm(R))
        scale = 1.0 + float(np.linalg.norm(x))
        if last < tol * scale:
            converged = True
            break
        try:
            dx = np.linalg.solve(J, -R)
        except np.linalg.LinAlgError:
            dx = np.linalg.lstsq(J, -R, rcond=None)[0]
        step = 1.0
        accepted = False
        best_step = 1.0
        best_norm = None
        for _ in range(8):
            R_try, _, _ = residual(x + step * dx, False)
            norm_try = float(np.linalg.norm(R_try))
            if best_norm is None or norm_try < best_norm:
                best_norm = norm_try
                best_step = step
            if norm_try < last:
                x = x + step * dx
                accepted = True
                break
            step *= 0.5
        if not accepted:
            # No step length lowered the residual. Take the one that
            # raised it least, so the iterate stays near the last state.
            x = x + best_step * dx
    return x, last, converged, info_closed


def fourier_basis(n_samples, H):
    '''
    B turns coefficient blocks (c0, c1, s1, c2, s2, ...) into samples over
    one period. W turns samples back into those coefficient blocks.
    '''
    theta = sample_angles(n_samples)
    H = int(H)
    B = np.ones((len(theta), 2 * H + 1))
    for k in range(1, H + 1):
        B[:, 2 * k - 1] = np.cos(k * theta)
        B[:, 2 * k] = np.sin(k * theta)
    W = B.T.copy()
    W[0] *= 1.0 / float(n_samples)
    W[1:] *= 2.0 / float(n_samples)
    return B, W


def _release_force(gap, kn, rounding):
    '''
    The contact force of a pair is kn*max(-gap, 0). Written against a
    spring that is always attached, that is -kn*gap + release, with
    release = kn*max(gap, 0): the force that lets go of the spring while
    the pair is open. Returns release and d(release)/d(gap).

    rounding > 0 replaces the corner at gap = 0 with a smooth curve of
    that width. rounding = 0 is the exact penalty law.
    '''
    if rounding > 0.0:
        root = np.sqrt(gap * gap + rounding * rounding)
        return 0.5 * kn * (root + gap), 0.5 * kn * (1.0 + gap / root)
    is_open = gap >= 0.0
    return kn * np.where(is_open, gap, 0.0), kn * is_open


def _solve_dense(A, rhs):
    try:
        return np.linalg.solve(A, rhs)
    except np.linalg.LinAlgError:
        return np.linalg.lstsq(A, rhs, rcond=None)[0]


def gap_residual(x, K, M, C, F0, Fcos, omega, G, g0, kn, H, n_samples=None):
    '''
    Norm of the full harmonic residual M a + C v + K y + Fc - Fext for a
    packed coefficient vector, with the exact penalty law. Used as an
    independent check on harmonic_balance_gaps.
    '''
    n = K.shape[0]
    H = int(H)
    nb = 2 * H + 1
    if n_samples is None:
        n_samples = max(512, 16 * nb)
    B, W = fourier_basis(n_samples, H)
    X = np.asarray(x, dtype=float).reshape(nb, n)
    w = float(omega)
    R = np.zeros_like(X)
    R[0] = K.dot(X[0]) - F0
    for k in range(1, H + 1):
        c = X[2 * k - 1]
        s = X[2 * k]
        kw = k * w
        R[2 * k - 1] = K.dot(c) - (kw ** 2) * M.dot(c) + kw * C.dot(s)
        R[2 * k] = K.dot(s) - (kw ** 2) * M.dot(s) - kw * C.dot(c)
        if k == 1:
            R[1] -= Fcos
    if G.shape[0]:
        gap = g0[None, :] + B.dot(X).dot(G.T)
        pressure = kn[None, :] * np.where(gap < 0.0, -gap, 0.0)
        R += W.dot(-pressure.dot(G))
    return float(np.linalg.norm(R))


def harmonic_balance_gaps(K, M, C, F0, Fcos, omega, G, g0, kn, H, y_static, x0=None,
                          n_samples=None, maxiter=30, tol=1e-8, budget=3000):
    '''
    Harmonic balance for node-to-node penalty contact, solved in the gap
    coordinates of the contact pairs.

    gap = g0 + G y for every pair (rows of G), penalty kn per pair.
    Everything outside the contact pairs is linear, so each harmonic of
    the structure is solved exactly with the joints closed
    (K + G^T kn G). What is left for Newton is one unknown per pair and
    Fourier coefficient: the gap history. That system has
    n_pairs*(2H+1) unknowns instead of n*(2H+1).

    Newton starts from the guess x0. When it does not settle, these are
    tried in turn, and the first that converges is returned:

      1. Round the corner of the contact law at gap = 0, solve the rounded
         problem, then reduce the rounding in stages back to zero.
      2. Start again from neutral states: at rest, all joints closed, all
         joints open. Near a resonance more than one periodic response can
         exist, and the one the guess belongs to can end.
      3. Solve with the damping matrix scaled up (a heavily damped
         structure has one smooth response), then lower the damping in
         stages back to its real value.

    Whatever the route, the returned result satisfies the exact penalty
    law with the real damping. budget caps the Newton iterations spent on
    route 3.

    Returns x (packed c0, c1, s1, ... of y), the full residual norm,
    converged, the mean number of closed pairs, and an info dict.
    '''
    n = K.shape[0]
    H = int(H)
    nb = 2 * H + 1
    G = np.asarray(G, dtype=float).reshape(-1, n)
    p = G.shape[0]
    g0 = np.asarray(g0, dtype=float).reshape(-1)
    kn = np.asarray(kn, dtype=float).reshape(-1)
    F0 = np.asarray(F0, dtype=float).reshape(-1)
    Fcos = np.asarray(Fcos, dtype=float).reshape(-1)
    w = float(omega)
    if n_samples is None:
        n_samples = max(512, 16 * nb)
    B, W = fourier_basis(n_samples, H)
    # WB[a*nb + b, j] = W[a, j] * B[j, b]: projection of sample j from
    # coefficient b onto coefficient a.
    WB = (W[:, None, :] * B.T[None, :, :]).reshape(nb * nb, n_samples)
    weight = np.tile(kn, nb)
    GT_kn = G.T * kn[None, :]
    K_closed = K + GT_kn.dot(G)
    count = {'iterations': 0}
    info = {'method': 'direct', 'start': 'guess', 'stages': 0, 'trace': []}

    def build(damping_scale):
        '''
        Structure with every pair closed, one solve per harmonic. Gives
        gap coefficients = gap_lin + A * release coefficients.
        A complex amplitude Y = c - i s goes with c cos + s sin.
        '''
        y_lin = []
        Q = []
        for k in range(H + 1):
            if k == 0:
                rhs = np.column_stack([F0 - GT_kn.dot(g0), G.T])
                sol = _solve_dense(K_closed, rhs)
            else:
                kw = k * w
                Z = K_closed - (kw ** 2) * M + 1j * kw * damping_scale * C
                load = Fcos if k == 1 else np.zeros(n)
                sol = _solve_dense(Z, np.column_stack([load, G.T]).astype(complex))
            y_lin.append(sol[:, 0])
            Q.append(sol[:, 1:])
        A = np.zeros((nb * p, nb * p))
        gap_lin = np.zeros(nb * p)
        if p:
            A[0:p, 0:p] = np.real(G.dot(Q[0]))
            gap_lin[0:p] = g0 + np.real(G.dot(y_lin[0]))
            for k in range(1, H + 1):
                Ak = G.dot(Q[k])
                gk = G.dot(y_lin[k])
                ic = (2 * k - 1) * p
                js = 2 * k * p
                A[ic:ic + p, ic:ic + p] = Ak.real
                A[ic:ic + p, js:js + p] = Ak.imag
                A[js:js + p, ic:ic + p] = -Ak.imag
                A[js:js + p, js:js + p] = Ak.real
                gap_lin[ic:ic + p] = gk.real
                gap_lin[js:js + p] = -gk.imag
        # Force scale of the joint: what the pairs would carry if they stayed closed.
        reference = gap_lin.copy()
        if p:
            reference[0:p] -= g0
        f_ref = float(np.linalg.norm(weight * reference))
        if p:
            f_ref += float(np.linalg.norm(kn * np.minimum(g0, 0.0)))
        return {
            'A': A, 'A_blocks': A.reshape(nb * p, nb, p), 'gap_lin': gap_lin,
            'y_lin': y_lin, 'Q': Q, 'f_ref': max(f_ref, 1.0e-300),
        }

    def evaluate(op, gam, rounding, with_jacobian):
        gap_t = B.dot(gam.reshape(nb, p))
        mu_t, dmu_t = _release_force(gap_t, kn[None, :], rounding)
        mu = W.dot(mu_t).reshape(-1)
        r = gam - op['gap_lin'] - op['A'].dot(mu)
        if not with_jacobian:
            return r, None, mu
        # d(release coefficient a)/d(gap coefficient b) is diagonal over pairs.
        T = WB.dot(dmu_t).reshape(nb, nb, p)
        J = np.eye(nb * p)
        for b in range(nb):
            J[:, b * p:(b + 1) * p] -= (op['A_blocks'] * T[:, b, :][None, :, :]).sum(axis=1)
        return r, J, mu

    def measure(r):
        return float(np.linalg.norm(weight * r))

    def newton(op, gam, rounding, iterations, rtol):
        limit = rtol * op['f_ref']
        for _it in range(int(iterations)):
            r, J, _mu = evaluate(op, gam, rounding, True)
            last = measure(r)
            if last <= limit:
                return gam, last, True
            count['iterations'] += 1
            d = _solve_dense(J, -r)
            step = 1.0
            best_step = 1.0
            best_norm = None
            accepted = False
            for _ in range(10):
                norm_try = measure(evaluate(op, gam + step * d, rounding, False)[0])
                if best_norm is None or norm_try < best_norm:
                    best_norm = norm_try
                    best_step = step
                if norm_try < last:
                    accepted = True
                    break
                step *= 0.5
            if not accepted:
                # No step length lowered the residual. Take the one that
                # raised it least, so the iterate stays near the last state.
                step = best_step
            gam = gam + step * d
        last = measure(evaluate(op, gam, rounding, False)[0])
        return gam, last, last <= limit

    def amplitude(gam):
        if not p:
            return 0.0
        blocks = gam.reshape(nb, p).copy()
        blocks[0] -= g0
        return float(np.sqrt((blocks ** 2).sum(axis=0)).max())

    def sharpen(op, start, rtol, max_stages=40):
        '''Round the corner of the contact law, solve, then sharpen it in stages.'''
        scale = max(amplitude(start), amplitude(op['gap_lin']), 1.0e-300)
        floor = 1.0e-7 * scale
        rounding = 0.1 * scale
        rounding_ok = None
        current = start.copy()
        last = 0.0
        stages = 0
        while stages < max_stages:
            final = rounding == 0.0
            trial, last, stage_ok = newton(
                op, current.copy(), rounding, max(maxiter, 40), rtol if final else 1.0e-5)
            stages += 1
            info['stages'] += 1
            info['trace'].append(
                (float(rounding / scale), bool(stage_ok), count['iterations'], float(last / op['f_ref'])))
            if stage_ok:
                current = trial
                if final:
                    return current, last, True
                rounding_ok = rounding
                rounding *= 0.25
                if rounding < floor:
                    rounding = 0.0
                continue
            if rounding_ok is None:
                # The widest rounding did not settle either. Widen it.
                rounding *= 4.0
                if rounding > 100.0 * scale:
                    break
                continue
            lower = max(rounding, floor)
            if rounding_ok / lower < 1.05:
                break
            rounding = float(np.sqrt(rounding_ok * lower))
        return current, last, False

    if x0 is None:
        X0 = np.zeros((nb, n))
        X0[0] = np.asarray(y_static, dtype=float).reshape(-1)
    else:
        X0 = np.asarray(x0, dtype=float).reshape(nb, n).copy()
    gam0 = X0.dot(G.T)
    rest = np.zeros((nb, p))
    if p:
        gam0[0] += g0
        rest[0] = g0 + G.dot(np.asarray(y_static, dtype=float).reshape(-1))
    gam0 = gam0.reshape(-1)
    rest = rest.reshape(-1)

    op = build(1.0)
    gam, last, ok = newton(op, gam0.copy(), 0.0, maxiter, tol)
    if not ok and p:
        info['method'] = 'rounded'
        trial, last, ok = sharpen(op, gam0, tol)
        if ok:
            gam = trial
    if not ok and p:
        starts = []
        if x0 is not None:
            starts.append(('rest', rest))
        starts.append(('joints closed', op['gap_lin'].copy()))
        try:
            starts.append(('joints open', np.linalg.solve(
                np.eye(nb * p) - op['A'] * weight[None, :], op['gap_lin'])))
        except np.linalg.LinAlgError:
            pass
        for label, start in starts:
            trial, last, ok = newton(op, start.copy(), 0.0, maxiter, tol)
            if ok:
                gam = trial
                info['method'] = 'direct'
                info['start'] = label
                break
    if not ok and p and budget:
        # Heavily damped first, then lower the damping back to its real value.
        spent_from = count['iterations']
        scale = 256.0
        scale_ok = None
        current = rest.copy()
        stages = 0
        while stages < 16 and count['iterations'] - spent_from < int(budget):
            stage_op = op if scale == 1.0 else build(scale)
            rtol = tol if scale == 1.0 else 1.0e-6
            trial, last, stage_ok = newton(stage_op, current.copy(), 0.0, maxiter, rtol)
            if not stage_ok:
                trial, last, stage_ok = sharpen(stage_op, current, rtol, max_stages=24)
            stages += 1
            info['trace'].append(('damping x%g' % scale, bool(stage_ok), count['iterations'],
                                  float(last / stage_op['f_ref'])))
            if stage_ok:
                current = trial
                if scale == 1.0:
                    ok = True
                    gam = current
                    info['method'] = 'damped'
                    info['start'] = 'rest'
                    info['damping_stages'] = stages
                    break
                scale_ok = scale
                scale = max(1.0, scale / 4.0)
                continue
            if scale_ok is None or scale_ok / scale < 1.05:
                break
            scale = float(np.sqrt(scale_ok * scale))

    # Back to the structure: y per harmonic from the release forces.
    mu = evaluate(op, gam, 0.0, False)[2].reshape(nb, p) if p else np.zeros((nb, 0))
    X = np.zeros((nb, n))
    X[0] = np.real(op['y_lin'][0] + (op['Q'][0].dot(mu[0]) if p else 0.0))
    for k in range(1, H + 1):
        Yk = op['y_lin'][k]
        if p:
            Yk = Yk + op['Q'][k].dot(mu[2 * k - 1] - 1j * mu[2 * k])
        X[2 * k - 1] = Yk.real
        X[2 * k] = -Yk.imag
    x = X.reshape(-1)
    residual = gap_residual(x, K, M, C, F0, Fcos, w, G, g0, kn, H, n_samples)
    force_scale = float(np.linalg.norm(F0) + np.linalg.norm(Fcos))
    if ok and residual > 1.0e-6 * max(force_scale, 1.0e-300):
        ok = False
    n_closed = 0
    if p:
        gap_t = g0[None, :] + B.dot(X).dot(G.T)
        n_closed = int(np.mean((gap_t < 0.0).sum(axis=1)))
    info['iterations'] = count['iterations']
    return x, residual, bool(ok), n_closed, info


def newmark_periodic_gaps(K, M, C, F0, Fcos, omega, G, g0, kn, y0, v0=None,
                          n_cycles=40, steps_per_cycle=128, tol=1e-9, keep_cycles=1,
                          gamma=0.5):
    '''
    Newmark time integration for node-to-node penalty contact.
    Starts from y0, v0 at t = 0 under F0 + Fcos*cos(omega t) and returns the
    samples of the last keep_cycles cycles, one row per time step. The
    matrix of a time step depends only on which pairs are closed, so each
    closed-pair pattern is factored once.

    gamma = 0.5 is the average-acceleration rule (no numerical damping).
    gamma > 0.5 damps what the time step cannot resolve, which here is the
    ringing of the penalty springs each time a pair closes.
    '''
    import scipy.linalg
    gamma = float(gamma)
    beta = 0.25 * (gamma + 0.5) ** 2
    w = float(omega)
    n = K.shape[0]
    G = np.asarray(G, dtype=float).reshape(-1, n)
    g0 = np.asarray(g0, dtype=float).reshape(-1)
    kn = np.asarray(kn, dtype=float).reshape(-1)
    steps_per_cycle = int(steps_per_cycle)
    dt = (2.0 * np.pi / w) / float(steps_per_cycle)
    a0 = 1.0 / (beta * dt * dt)
    a1 = gamma / (beta * dt)
    A = a0 * M + a1 * C + K
    factors = {}

    def contact(u):
        gap = g0 + G.dot(u)
        closed = gap < 0.0
        pressure = kn * np.where(closed, -gap, 0.0)
        return -G.T.dot(pressure), closed

    y = np.asarray(y0, dtype=float).reshape(-1).copy()
    v = np.zeros(n) if v0 is None else np.asarray(v0, dtype=float).reshape(-1).copy()
    Fc, _closed = contact(y)
    a = _solve_dense(M, F0 + Fcos - K.dot(y) - C.dot(v) - Fc)
    n_steps = int(n_cycles) * steps_per_cycle
    keep_from = (int(n_cycles) - max(1, int(keep_cycles))) * steps_per_cycle
    hist = []
    for step in range(n_steps):
        if step >= keep_from:
            hist.append(y.copy())
        F = F0 + Fcos * np.cos(w * (step + 1) * dt)
        u = y.copy()
        for _it in range(30):
            Fc, closed = contact(u)
            acc = a0 * (u - y) - v / (beta * dt) - (1.0 / (2.0 * beta) - 1.0) * a
            vel = v + dt * ((1.0 - gamma) * a + gamma * acc)
            R = M.dot(acc) + C.dot(vel) + K.dot(u) + Fc - F
            if not np.all(np.isfinite(R)):
                # The integration has run away. Report that as not-a-number.
                return np.full((max(1, int(keep_cycles)) * steps_per_cycle, n), np.nan)
            if float(np.linalg.norm(R)) < tol * (1.0 + float(np.linalg.norm(F))):
                break
            key = closed.tobytes()
            lu = factors.get(key)
            if lu is None:
                lu = scipy.linalg.lu_factor(A + (G.T * (kn * closed)[None, :]).dot(G))
                if len(factors) < 256:
                    factors[key] = lu
            u = u + scipy.linalg.lu_solve(lu, -R)
        acc = a0 * (u - y) - v / (beta * dt) - (1.0 / (2.0 * beta) - 1.0) * a
        vel = v + dt * ((1.0 - gamma) * a + gamma * acc)
        y, v, a = u, vel, acc
    return np.asarray(hist, dtype=float)


def newmark_periodic(K, M, C, F0, Fcos, omega, contact, y0,
                     n_cycles=40, steps_per_cycle=40, tol=1e-8):
    '''
    Integrate from the preload state and return samples of the last cycle.
    External force is F0 + Fcos * cos(omega t), matching harmonic balance.
    '''
    beta = 0.25
    gamma = 0.5
    w = float(omega)
    dt = (2.0 * np.pi / w) / float(steps_per_cycle)
    y = np.asarray(y0, dtype=float).reshape(-1).copy()
    v = np.zeros_like(y)
    Fc, Kt, _ = contact(y)
    rhs0 = F0 + Fcos - K.dot(y) - Fc
    try:
        a = np.linalg.solve(M, rhs0)
    except np.linalg.LinAlgError:
        a = np.linalg.lstsq(M, rhs0, rcond=None)[0]

    n_steps = int(n_cycles) * int(steps_per_cycle)
    keep_from = (int(n_cycles) - 1) * int(steps_per_cycle)
    hist = []
    a0 = 1.0 / (beta * dt * dt)
    a1 = gamma / (beta * dt)
    for step in range(n_steps):
        # Samples at the start of each step line up with harmonic-balance
        # angles 2*pi*j/N (the first sample of the last cycle is angle 0).
        if step >= keep_from:
            hist.append(y.copy())
            if len(hist) >= int(steps_per_cycle):
                break
        t = (step + 1) * dt
        F = F0 + Fcos * np.cos(w * t)
        u = y.copy()
        acc = a.copy()
        vel = v.copy()
        for _it in range(20):
            Fc, Kt, _ = contact(u)
            acc = a0 * (u - y) - v / (beta * dt) - (1.0 / (2.0 * beta) - 1.0) * a
            vel = v + dt * ((1.0 - gamma) * a + gamma * acc)
            R = M.dot(acc) + C.dot(vel) + K.dot(u) + Fc - F
            if float(np.linalg.norm(R)) < tol * (1.0 + float(np.linalg.norm(F))):
                break
            J = (a0) * M + (a1) * C + K + Kt
            try:
                du = np.linalg.solve(J, -R)
            except np.linalg.LinAlgError:
                du = np.linalg.lstsq(J, -R, rcond=None)[0]
            u = u + du
        Fc, Kt, _ = contact(u)
        acc = a0 * (u - y) - v / (beta * dt) - (1.0 / (2.0 * beta) - 1.0) * a
        vel = v + dt * ((1.0 - gamma) * a + gamma * acc)
        y, v, a = u, vel, acc
    return np.asarray(hist, dtype=float)


def newton_static(K, F, contact, y0=None, maxiter=25, tol=1e-10):
    '''Preload: K y + Fc(y) = F.'''
    n = K.shape[0]
    y = np.zeros(n) if y0 is None else np.asarray(y0, dtype=float).reshape(-1).copy()
    last = 0.0
    converged = False
    closed = 0
    for _it in range(int(maxiter)):
        Fc, Kt, closed = contact(y)
        R = K.dot(y) + Fc - F
        last = float(np.linalg.norm(R))
        if last < tol * (1.0 + float(np.linalg.norm(F))):
            converged = True
            break
        J = K + Kt
        try:
            dy = np.linalg.solve(J, -R)
        except np.linalg.LinAlgError:
            dy = np.linalg.lstsq(J, -R, rcond=None)[0]
        step = 1.0
        accepted = False
        best_step = 1.0
        best_norm = None
        for _ in range(8):
            Fc2, _, _ = contact(y + step * dy)
            R2 = K.dot(y + step * dy) + Fc2 - F
            norm_try = float(np.linalg.norm(R2))
            if best_norm is None or norm_try < best_norm:
                best_norm = norm_try
                best_step = step
            if norm_try < last:
                y = y + step * dy
                accepted = True
                break
            step *= 0.5
        if not accepted:
            y = y + best_step * dy
    return y, last, converged, closed

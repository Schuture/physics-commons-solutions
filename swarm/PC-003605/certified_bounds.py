"""Numerical global and local QCQP dual bounds for single-frequency photonics.

Sign convention: time-harmonic exp(-i * omega * t), c = 1, k0 = 2 * pi / lambda.
Volume integral equation: (chi^{-1} I - G0) p = s on the scatterer support,
with (-nabla^2 - k0^2) G0 = k0^2 I (1D / 2D TM scalar) or
     (curl curl - k0^2) G0 = k0^2 I (2D TE vector).
Passive material: chi = chi' + i * chi'', chi'' > 0.
Let chi^{-1*} = a + i * b, where a = chi' / |chi|^2 and b = chi'' / |chi|^2 = 1 / zeta > 0.
Define U = (a + i * b) I - G0^H, so:
  Sym(U)  = (U + U^H) / 2    = a I - Sym(G0),
  Asym(U) = (U - U^H) / (2i) = b I + Asym(G0) > 0.

Primal QCQP (maximize):
  f(p) = Re(o^H p) - p^H O p + c0
  s.t.  s^H P_j p - p^H U P_j p = 0   (real and imaginary parts), for each region P_j.

Lagrangian dual (minimize over complex multipliers psi = sum_j (phi_Rj + i*phi_Ij) P_j):
  z(psi) = o + diag(conj(psi)) s,
  Z(psi) = O + Sym(U diag(psi)) > 0,
  D(psi) = c0 + 0.25 * Re(z^H Z^{-1} z) >= f(p).

Newton candidates are checked using a Hermitian eigendecomposition in floating
point. Positive margins are feasibility diagnostics, not optimality certificates.
"""
import numpy as np
from scipy.linalg import cho_factor, cho_solve, eigh, null_space
from scipy.special import jv, hankel1, spherical_jn


def sym(A):
    return 0.5 * (A + A.conj().T)


def asym(A):
    return (A - A.conj().T) / 2j


def enforce_psd_asym(G0):
    """For reciprocal symmetric Green's matrices (G0 = G0^T), Re(G0) is Sym(G0) and
    Im(G0) is Asym(G0) >= 0 in the continuum. Project tiny negative quadrature/rounding
    eigenvalues of Im(G0) to zero. Returns (G0_psd, min_eig_before)."""
    R = sym(G0.real)
    I = sym(G0.imag)
    ev, u = eigh(I)
    min_ev = float(ev[0])
    if min_ev < 0.0:
        I = (u * np.maximum(ev, 0.0)[None, :]) @ u.conj().T
        I = 0.5 * (I + I.T)
    return R + 1j * I, min_ev


# ---------------------------------------------------------------------------
# Preconditioned Log-Barrier Newton Dual Solver (Global & Local, Block-Diag)
# ---------------------------------------------------------------------------

def barrier_hessian(V, Zinv, U, posted=False):
    """Hessian of -log det Z for Z_i = Sym(U diag(V_i)).

    The mixed term is Tr(D_j^H U^H Zinv U D_i Zinv), with the
    non-conjugated index on the left of the elementwise product.
    The 2026 posted iteration used the transpose of that product.
    """
    ZinvU = Zinv @ U
    M3 = U.conj().T @ ZinvU
    C1 = ZinvU * ZinvU.T
    C2 = M3 * Zinv.T if posted else M3.T * Zinv
    return 0.5 * np.real(V @ C1 @ V.T + V @ C2 @ V.conj().T)


def solve_posted_dual(*args, **kwargs):
    """Reproduce the posted iteration for historical comparisons only.

    This preserves the original curvature approximation. The objective and
    the eigenvalue check coincide with those in solve_dual_certified.
    """
    return solve_dual_certified(*args, **kwargs, posted_barrier=True)


def solve_dual_certified(
    U_list, s_list, o_list, O_list, P_list, mult_list=None, c0=0.0,
    psi0=None, max_iter=150,
    barrier_schedule=(1e0, 1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-9, 1e-11, 0.0),
    reg=1e-13, tol=1e-11, force_interior_shift=0.0, posted_barrier=False
):
    """Solve min_{gamma in R^{2M}} D(gamma) s.t. Z_b(gamma) > 0 for all blocks b.

    Works uniformly for single-block (1D, 2D square/strip/TE) and block-diagonal
    (2D disk cylindrical harmonics) systems, for both global (len(P_list)=1) and
    local (len(P_list)>1) constraints.

    Returns dict with a floating-point dual bound, Z_min_eig, Z_max_eig, psi, p_d_list,
    and scaled dual gradient norm.
    """
    nB = len(U_list)
    N = U_list[0].shape[0]
    if mult_list is None:
        mult_list = [1.0] * nB
    mult_arr = np.asarray(mult_list, dtype=np.float64)

    # Exact homogeneous rescaling: p = (sn / sc_u) * p_hat
    sc_u = max(max(float(np.linalg.norm(U, 2)) for U in U_list), 1e-8)
    sn = max(np.sqrt(sum(mult_arr[b] * float(np.vdot(s_list[b], s_list[b]).real) for b in range(nB))), 1e-12)
    fac_obj = (sn ** 2) / sc_u
    Us = [U / sc_u for U in U_list]
    Os = [sym(O) / sc_u for O in O_list]
    ss = [s / sn for s in s_list]
    os_ = [o / sn for o in o_list]

    M = len(P_list)
    K = 2 * M
    V = np.zeros((K, N), dtype=np.complex128)
    for j, pj in enumerate(P_list):
        pjc = np.asarray(pj, dtype=np.complex128)
        V[2 * j] = pjc
        V[2 * j + 1] = 1j * pjc

    def build_b(b, psi):
        z = os_[b] + np.conj(psi) * ss[b]
        Z = Os[b] + 0.5 * (Us[b] * psi[None, :] + (Us[b] * psi[None, :]).conj().T)
        return z, Z

    def cert_eval(gamma):
        psi = gamma @ V
        D = 0.0
        min_ev = np.inf
        max_ev = 0.0
        for b in range(nB):
            z, Z = build_b(b, psi)
            ev, evec = eigh(Z)
            min_ev = min(min_ev, float(ev[0]))
            max_ev = max(max_ev, float(ev[-1]))
            if ev[0] <= 0.0:
                return np.inf, float(ev[0]), float(ev[-1])
            Zinv_z = evec @ ((evec.conj().T @ z) / ev)
            D += mult_arr[b] * 0.25 * float(np.real(np.vdot(z, Zinv_z)))
        return c0 + fac_obj * D, min_ev, max_ev

    v_sum = sum(np.asarray(p, dtype=np.complex128) for p in P_list)
    is_pou = np.allclose(v_sum, 1.0, atol=1e-10)
    base_neg_i = np.zeros(K, dtype=np.float64)
    if is_pou:
        for j in range(M):
            base_neg_i[2 * j + 1] = -1.0
    else:
        base_neg_i[1] = -1.0

    # Strictly interior initialization
    gamma = None
    if psi0 is not None:
        c = np.asarray(psi0, dtype=np.complex128)
        g0 = np.zeros(K, dtype=np.float64)
        if c.size == 1 and is_pou:
            cv = complex(np.ravel(c)[0])
            for j in range(M):
                g0[2 * j] = cv.real
                g0[2 * j + 1] = cv.imag
        elif c.size == N:
            for j, pj in enumerate(P_list):
                pjc = np.asarray(pj, dtype=np.complex128)
                cj = np.vdot(pjc, c) / max(np.vdot(pjc, pjc), 1e-30)
                g0[2 * j] = cj.real
                g0[2 * j + 1] = cj.imag
        shifts = [force_interior_shift] if force_interior_shift > 0 else [0.0, 1e-4, 1e-2, 1e-1, 1.0, 5.0]
        for eps in shifts:
            gt = g0 + eps * base_neg_i
            _, me, mxe = cert_eval(gt)
            if me > 1e-10 * max(mxe, 1.0):
                gamma = gt
                break
    if gamma is None:
        for alpha in [1.0, 2.0, 5.0, 10.0, 50.0, 500.0, 5e3, 5e5]:
            gt = alpha * base_neg_i
            _, me, mxe = cert_eval(gt)
            if me > 1e-10 * max(mxe, 1.0):
                gamma = gt
                break
    if gamma is None:
        raise RuntimeError("Could not find strictly feasible initial multiplier")

    best_bound, best_me, _ = cert_eval(gamma)
    best_gamma = gamma.copy()
    # Also allow unshifted psi0 if strictly valid
    if psi0 is not None and is_pou and np.size(psi0) == 1:
        cv = complex(np.ravel(psi0)[0])
        gr = np.zeros(K, dtype=np.float64)
        for j in range(M):
            gr[2 * j] = cv.real
            gr[2 * j + 1] = cv.imag
        br, mr, _ = cert_eval(gr)
        if mr > 0 and br < best_bound:
            best_bound, best_gamma = br, gr

    def eval_all(g, mu=0.0):
        psi = g @ V
        val = 0.0
        D_val = 0.0
        grad = np.zeros(K, dtype=np.float64)
        H = np.zeros((K, K), dtype=np.float64)
        for b in range(nB):
            wt = mult_arr[b]
            Ub = Us[b]
            sb = ss[b]
            z, Z = build_b(b, psi)
            try:
                cf = cho_factor(Z, lower=True, check_finite=False)
            except np.linalg.LinAlgError:
                return np.inf, np.inf, None, None, False
            Zinv_z = cho_solve(cf, z, check_finite=False)
            pd = 0.5 * Zinv_z
            Db = 0.25 * float(np.real(np.vdot(z, Zinv_z)))
            D_val += wt * Db
            val += wt * Db
            if mu > 0.0:
                val -= wt * mu * 2.0 * float(np.sum(np.log(np.real(np.diag(cf[0])))))
            u_pd = Ub.conj().T @ pd
            r_vec = np.conj(sb) * pd - np.conj(u_pd) * pd
            grad += wt * np.real(V @ r_vec)
            z_basis = np.conj(V) * sb[None, :]
            VP = V * pd[None, :]
            T1 = (Ub @ VP.T).T
            T2 = np.conj(V) * u_pd[None, :]
            W = (0.5 * z_basis - 0.5 * (T1 + T2)).T
            Zinv_W = cho_solve(cf, W, check_finite=False)
            H += wt * 2.0 * np.real(W.conj().T @ Zinv_W)
            if mu > 0.0:
                Zinv = cho_solve(cf, np.eye(N, dtype=np.complex128), check_finite=False)
                grad -= wt * mu * np.real(V @ np.einsum('ij,ji->i', Zinv, Ub))
                H += wt * mu * barrier_hessian(V, Zinv, Ub, posted=posted_barrier)
        return val, D_val, grad, H, True

    _, D0, _, _, ok0 = eval_all(gamma, mu=0.0)
    scale_mu = max(abs(D0), 1e-6) / max(nB * N, 1)
    sched = [m * scale_mu for m in barrier_schedule]
    total_it = 0

    for mu in sched:
        for it in range(max_iter):
            total_it += 1
            val, D_val, grad, H, ok = eval_all(gamma, mu=mu)
            if not ok:
                break
            b_cur = c0 + fac_obj * D_val
            if b_cur < best_bound:
                bc, me, _ = cert_eval(gamma)
                if me > 0 and bc < best_bound:
                    best_bound, best_gamma = bc, gamma.copy()
            gnorm = float(np.linalg.norm(grad))
            diag_h = max(float(np.trace(H)) / K, 1e-14)
            H_reg = 0.5 * (H + H.T) + (reg * diag_h) * np.eye(K)
            try:
                step = -np.linalg.solve(H_reg, grad)
            except np.linalg.LinAlgError:
                step = -np.linalg.lstsq(H_reg, grad, rcond=None)[0]
            dec = -float(np.dot(grad, step))
            if dec < 0 or not np.isfinite(dec):
                step = -grad / max(gnorm, 1e-12)
                dec = gnorm
            if dec <= tol * max(abs(val), 1e-12):
                break
            alpha = 1.0
            accepted = False
            for _ in range(60):
                gn = gamma + alpha * step
                psi_n = gn @ V
                ok_n = True
                Dn = 0.0
                vn = 0.0
                for b in range(nB):
                    z, Z = build_b(b, psi_n)
                    try:
                        cf = cho_factor(Z, lower=True, check_finite=False)
                    except np.linalg.LinAlgError:
                        ok_n = False
                        break
                    Db = 0.25 * float(np.real(np.vdot(z, cho_solve(cf, z, check_finite=False))))
                    Dn += mult_arr[b] * Db
                    vn += mult_arr[b] * Db
                    if mu > 0.0:
                        vn -= mult_arr[b] * mu * 2.0 * float(np.sum(np.log(np.real(np.diag(cf[0])))))
                if not ok_n:
                    alpha *= 0.5
                    continue
                if vn <= val - 1e-4 * alpha * dec or (mu == 0.0 and Dn < D_val - 1e-14 * max(abs(D_val), 1e-12)):
                    gamma = gn
                    accepted = True
                    bn = c0 + fac_obj * Dn
                    if bn < best_bound:
                        bc, me, _ = cert_eval(gamma)
                        if me > 0 and bc < best_bound:
                            best_bound, best_gamma = bc, gamma.copy()
                    break
                alpha *= 0.5
            if not accepted:
                break

    final_bound, final_me, final_mxe = cert_eval(best_gamma)
    psi_f = best_gamma @ V
    p_d_list = []
    final_gradient = np.zeros(K)
    for b in range(nB):
        z, Z = build_b(b, psi_f)
        ev, evec = eigh(Z)
        pd = 0.5 * evec @ ((evec.conj().T @ z) / ev)
        p_d_list.append(pd * (sn / sc_u))
        r_vec = np.conj(ss[b]) * pd - np.conj(Us[b].conj().T @ pd) * pd
        final_gradient += mult_arr[b] * np.real(V @ r_vec)

    # The homogeneous current rescaling leaves the multiplier unchanged.
    return {
        "bound": final_bound,
        "Z_min_eig": final_me * sc_u,
        "Z_max_eig": final_mxe * sc_u,
        "grad_norm_scaled": np.linalg.norm(final_gradient),
        "psi": psi_f,
        "p_d_list": p_d_list,
        "n_iter": total_it,
    }


def solve_real_power_glob(U_list, s_list, o_list, O_list, mult_list=None, c0=0.0):
    """Real-power inequality envelope, using a scalar nonnegative multiplier.

    The vector returned with the value is a stationary trial. A singular
    boundary may require a nullspace component for power equality.
    """
    nB = len(U_list)
    if mult_list is None:
        mult_list = [1.0] * nB
    mult_arr = np.asarray(mult_list, dtype=np.float64)
    eig_data = []
    alpha_min = 0.0
    for b in range(nB):
        A = sym(asym(U_list[b]))
        ea, ua = eigh(A)
        if ea[0] <= 0.0:
            raise ValueError(f"Asym(U) not PD: min_eig={ea[0]:.3e}")
        Am12 = (ua * (1.0 / np.sqrt(ea))[None, :]) @ ua.conj().T
        Ot = sym(Am12 @ sym(O_list[b]) @ Am12)
        eo, uo = eigh(Ot)
        alpha_min = max(alpha_min, -float(eo[0]))
        ot = uo.conj().T @ (Am12 @ o_list[b])
        st = uo.conj().T @ (Am12 @ s_list[b])
        eig_data.append((eo, ot, st))

    def D_alpha(a):
        val = c0
        for b in range(nB):
            eo, ot, st = eig_data[b]
            d = eo + a
            if np.min(d) <= 0:
                return np.inf
            z = ot + 1j * a * st
            val += mult_arr[b] * 0.25 * float(np.sum((np.abs(z) ** 2) / d))
        return val

    # Dense log grid + Brent polish
    a_ref = max(alpha_min, 1.0)
    ts = np.linspace(-30.0, 30.0, 241)
    vals = np.array([D_alpha(alpha_min + a_ref * np.exp(t)) for t in ts])
    idx = int(np.argmin(vals))
    from scipy.optimize import minimize_scalar
    res = minimize_scalar(
        lambda t: D_alpha(alpha_min + a_ref * np.exp(t)),
        bounds=(ts[max(0, idx - 2)], ts[min(len(ts) - 1, idx + 2)]),
        method="bounded", options={"xatol": 1e-12}
    )
    a_opt = alpha_min + a_ref * np.exp(res.x)
    # Stationary trial for diagnostics only. When the minimizing multiplier
    # approaches zero, O can be rank deficient to numerical precision.
    p0_list = []
    for b in range(nB):
        Z = sym(O_list[b]) + a_opt * sym(asym(U_list[b]))
        z = o_list[b] + 1j * a_opt * s_list[b]
        ev, evec = eigh(Z)
        keep = ev > np.finfo(float).eps * len(ev) * np.max(np.abs(ev))
        p0_list.append(0.5 * evec[:,keep] @ ((evec[:,keep].conj().T @ z) / ev[keep]))
    return D_alpha(a_opt), a_opt, p0_list


def solve_dual_clarabel_check(U_list, s_list, o_list, O_list, P_list, mult_list=None, c0=0.0, tol=1e-9):
    """Independent CLARABEL dual-SDP search with a floating-point eigenvalue check."""
    nB = len(U_list)
    N = U_list[0].shape[0]
    if mult_list is None:
        mult_list = [1.0] * nB
    mult_arr = np.asarray(mult_list, dtype=np.float64)
    sc_u = max(max(float(np.linalg.norm(U, 2)) for U in U_list), 1e-8)
    sn = max(np.sqrt(sum(mult_arr[b] * float(np.vdot(s_list[b], s_list[b]).real) for b in range(nB))), 1e-12)
    fac_obj = (sn ** 2) / sc_u
    Us = [U / sc_u for U in U_list]
    Os = [sym(O) / sc_u for O in O_list]
    ss = [s / sn for s in s_list]
    os_ = [o / sn for o in o_list]

    M = len(P_list)
    K = 2 * M
    V = np.zeros((K, N), dtype=np.complex128)
    for j, pj in enumerate(P_list):
        pjc = np.asarray(pj, dtype=np.complex128)
        V[2 * j] = pjc
        V[2 * j + 1] = 1j * pjc

    import cvxpy as cp
    gam = cp.Variable(K)
    t = cp.Variable(nB)
    psi = V.T @ gam
    psi_row = cp.reshape(psi, (1, N), order='C')
    psic_col = cp.reshape(cp.conj(psi), (N, 1), order='C')
    cons = []
    for b in range(nB):
        Ub = Us[b]
        Z_e = Os[b] + 0.5 * (cp.multiply(Ub, psi_row) + cp.multiply(Ub.conj().T, psic_col))
        z_e = os_[b] + cp.multiply(cp.conj(psi), ss[b])
        M_b = cp.bmat([
            [Z_e, 0.5 * cp.reshape(z_e, (N, 1), order='C')],
            [0.5 * cp.reshape(cp.conj(z_e), (1, N), order='C'), cp.reshape(t[b], (1, 1), order='C')],
        ])
        cons.append(M_b >> 0)
    prob = cp.Problem(cp.Minimize(cp.sum(cp.multiply(mult_arr, t))), cons)
    for tl in [tol, 1e-7, 1e-6]:
        try:
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=tl, tol_gap_rel=tl, tol_feas=tl, max_iter=300)
            if gam.value is not None:
                break
        except Exception:
            continue
    if gam.value is None:
        return {"bound": np.inf, "status": prob.status, "Z_min_eig": -1.0}
    pv = V.T @ np.asarray(gam.value, dtype=float)
    v_sum = sum(np.asarray(p, dtype=np.complex128) for p in P_list)
    is_pou = np.allclose(v_sum, 1.0, atol=1e-10)

    def eval_pv(pvec):
        D_loc = 0.0
        mev_loc = np.inf
        for b in range(nB):
            Zv = Os[b] + sym(Us[b] * pvec[None, :])
            zv = os_[b] + np.conj(pvec) * ss[b]
            ev, evec = eigh(Zv)
            mev_loc = min(mev_loc, float(ev[0]))
            if ev[0] <= 0.0:
                return np.inf, mev_loc
            D_loc += mult_arr[b] * 0.25 * float(np.real(np.vdot(zv, evec @ ((evec.conj().T @ zv) / ev))))
        return c0 + fac_obj * D_loc, mev_loc

    b_cert, mev = eval_pv(pv)
    shift_used = 0.0
    if (not np.isfinite(b_cert) or mev <= 0.0) and is_pou:
        for eps in (1e-12, 1e-11, 1e-10, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2):
            bc2, m2 = eval_pv(pv - 1j * eps)
            if m2 > 0.0 and np.isfinite(bc2):
                b_cert, mev, shift_used = bc2, m2, eps
                break
    return {"bound": b_cert, "t_val": c0 + fac_obj * float(np.dot(mult_arr, t.value)),
            "status": prob.status, "Z_min_eig": mev * sc_u, "shift_eps": shift_used,
            "psi": pv - 1j * shift_used}


def theorem1_diagnostics_and_witness(G0, U, s, o, O, chi, c0=0.0, eps_dark=1e-3):
    """Historical filtered diagnostic and a single-mode trial.

    A trial may fail or leave a residual on a filtered space. The current
    slab tests use the two directions in review_checks.slab_witness.
    """
    a = float(np.real(np.conj(1.0 / chi)))
    b = float(np.imag(np.conj(1.0 / chi)))
    zeta = 1.0 / b
    AG = sym(asym(G0))
    SG = sym(G0.real)
    Oh = sym(O)

    # Dark subspace K_eps: modes with rho_k <= eps_dark * b (and O_k <= eps_dark * b if O != 0)
    ea, ua = eigh(AG)
    idx = np.where(ea <= eps_dark * b)[0]
    res = {
        "a": a, "b": b, "zeta": zeta, "dark_dim": 0,
        "lam_min_ker": np.nan, "lam_max_ker": np.nan,
        "mu_plus": np.nan, "mu_minus": np.nan,
        "eta_witness": np.nan, "witness_val": np.nan,
        "witness_c_real": np.nan, "witness_c_reac": np.nan,
    }
    if len(idx) == 0:
        return res
    Q = ua[:, idx]
    if float(np.linalg.norm(Oh, 2)) > 0:
        Oq = sym(Q.conj().T @ Oh @ Q)
        eo, uo = eigh(Oq)
        keep = np.where(np.abs(eo) <= max(eps_dark * b, 1e-12))[0]
        if len(keep) == 0:
            return res
        Q = Q @ uo[:, keep]
    SG_q = sym(Q.conj().T @ SG @ Q)
    es = np.linalg.eigvalsh(SG_q)
    res["dark_dim"] = int(Q.shape[1])
    res["lam_min_ker"] = float(es[0])
    res["lam_max_ker"] = float(es[-1])
    res["mu_plus"] = a - float(es[0])
    res["mu_minus"] = float(es[-1]) - a

    # Attempt a single-mode trial starting with the real-power direction
    # (for strict theorem verification on ker(Asym G0) intersection ker(O) when dim >= 4)
    if Q.shape[1] >= 4 and res["mu_plus"] > 0 and res["mu_minus"] > 0:
        b_rp, _, p0_l = solve_real_power_glob([U], [s], [o], [O], c0=c0)
        p0 = p0_l[0]
        P0 = float(np.imag(np.vdot(s, p0)))
        R = float(np.real(np.vdot(s, p0)))
        A_reac = float(np.real(np.vdot(p0, sym(U) @ p0)))
        delta_R = R - A_reac
        if P0 > 0:
            # Restrict Q to vectors orthogonal to span(s, o, p0, O p0)
            orth_cols = np.column_stack([s, o, p0, Oh @ p0])
            proj = Q.conj().T @ orth_cols
            ns = null_space(proj.conj().T)
            if ns.shape[1] >= 1:
                Qp = Q @ ns
                SU_p = sym(Qp.conj().T @ sym(U) @ Qp)
                eu, uu = eigh(SU_p)
                # Pick extreme eigenvector with matching sign of delta_R
                if delta_R >= 0:
                    lam_v = float(eu[-1])
                    v = Qp @ uu[:, -1]
                else:
                    lam_v = float(eu[0])
                    v = Qp @ uu[:, 0]
                if (delta_R >= 0 and lam_v > 0) or (delta_R < 0 and lam_v < 0):
                    # Exact real-power constraint for p = eta*p0 + t*v (with v in ker(Asym G0), v perp p0):
                    #   eta*P0 = eta^2 * (p0^H Asym(U) p0) + |t|^2 * (b + rho_v)
                    rho_v = float(np.real(np.vdot(v, AG @ v)))
                    P_rp = float(np.real(np.vdot(p0, sym(asym(U)) @ p0)))
                    # The real-power inequality can have slack at the stationary trial.
                    # Choose phase of t so Re(t^* v^H Sym(U) p0) = 0
                    cross = np.vdot(v, sym(U) @ p0)
                    phase_t = 1j * (cross / abs(cross)) if abs(cross) > 1e-15 else 1.0
                    # Solve quadratic for eta in (0, 1]:
                    #   eta*R - eta^2*A_reac - lam_v * (eta*P0 - eta^2*P_rp) / (b + rho_v) = 0
                    #   Divide by eta: R - lam_v*P0/(b+rho_v) + eta * (lam_v*P_rp/(b+rho_v) - A_reac) = 0
                    coeff_const = R - lam_v * P0 / (b + rho_v)
                    coeff_eta = lam_v * P_rp / (b + rho_v) - A_reac
                    if abs(coeff_eta) > 1e-30:
                        eta = -coeff_const / coeff_eta
                        t_sq = (eta * P0 - eta * eta * P_rp) / (b + rho_v)
                        if 0.0 < eta <= 1.0 + 1e-12 and t_sq >= 0.0:
                            eta = min(eta, 1.0)
                            t_val = np.sqrt(max(t_sq, 0.0)) * phase_t
                            p_w = eta * p0 + t_val * v
                            c_val = np.vdot(s, p_w) - np.vdot(p_w, U @ p_w)
                            f_w = c0 + float(np.real(np.vdot(o, p_w)) - np.real(np.vdot(p_w, Oh @ p_w)))
                            res["eta_witness"] = float(eta)
                            res["witness_val"] = f_w
                            res["witness_c_real"] = float(c_val.imag)
                            res["witness_c_reac"] = float(c_val.real)
    return res


# ---------------------------------------------------------------------------
# Overflow-free 1D S-matrix and Geometry/Green's Function Builders
# ---------------------------------------------------------------------------

def _star(S1, S2):
    rL1, tR1, tL1, rR1 = S1
    rL2, tR2, tL2, rR2 = S2
    den = 1.0 - rR1 * rL2
    return (rL1 + tR1 * rL2 * tL1 / den,
            tR1 * tR2 / den,
            tL2 * tL1 / den,
            rR2 + tL2 * rR1 * tR2 / den)


def smatrix_1d(eps_arr, dx, k0=2*np.pi):
    """Exact overflow-free 1D S-matrix via Redheffer star product."""
    S = (0.0 + 0j, 1.0 + 0j, 1.0 + 0j, 0.0 + 0j)
    for eps in eps_arr:
        n = np.sqrt(eps + 0j)
        if n.imag < 0 or (n.imag == 0 and n.real < 0):
            n = -n
        r0 = (1.0 - n) / (1.0 + n)
        p = np.exp(1j * n * k0 * dx)
        p2 = p * p
        den = 1.0 - r0 * r0 * p2
        rj = r0 * (1.0 - p2) / den
        tj = (1.0 - r0 * r0) * p / den
        S = _star(S, (rj, tj, tj, rj))
    r, _, t, _ = S
    L = dx * len(eps_arr)
    t_rel = t * np.exp(-1j * k0 * L)
    R = float(abs(r) ** 2)
    T = float(abs(t) ** 2)
    A = 1.0 - R - T
    E_ext = float(2.0 * np.real(1.0 - t_rel))
    return r, t_rel, A, E_ext, R, T


def build_1d_G0(L, N, k0=2*np.pi):
    dx = L / N
    xs = (np.arange(N) + 0.5) * dx
    dist = np.abs(xs[:, None] - xs[None, :])
    sf = np.sin(0.5 * k0 * dx) / (0.5 * k0 * dx)
    G0 = 0.5j * k0 * dx * (sf ** 2) * np.exp(1j * k0 * dist)
    a_dx = 1j * k0 * dx
    np.fill_diagonal(G0, (np.exp(a_dx) - 1.0 - a_dx) / a_dx)
    G0, min_ev = enforce_psd_asym(G0)
    return G0, xs, dx, sf, min_ev


def build_disk_blocks(R, Nr, M_max, k0=2*np.pi):
    """Exact cylindrical-harmonic 2D TM Green's blocks with strictly rank-1 PSD Im(G0)."""
    dr = R / Nr
    rs = (np.arange(Nr) + 0.5) * dr
    sw = np.sqrt(rs * dr)
    r_min = np.minimum(rs[:, None], rs[None, :])
    r_max = np.maximum(rs[:, None], rs[None, :])
    G0_blocks = {}
    rho_m = {}
    for m in range(0, M_max + 1):
        Jm_min = jv(m, k0 * r_min)
        Hm_max = hankel1(m, k0 * r_max)
        # Separate Re and exact rank-1 PSD Im parts to prevent negative rounding eigenvalues!
        G_re = -(0.5 * np.pi * k0 ** 2) * (sw[:, None] * Jm_min * np.imag(Hm_max) * sw[None, :])
        G_re = 0.5 * (G_re + G_re.T)
        u = sw * jv(m, k0 * rs)
        G_im = (0.5 * np.pi * k0 ** 2) * np.outer(u, u)
        G0_blocks[m] = G_re + 1j * G_im
        rho_m[m] = float(0.5 * np.pi * k0 ** 2 * np.dot(u, u))
    return G0_blocks, rho_m, rs, dr, sw


def exact_mie_2d_tm(m, R, eps, k0=2*np.pi):
    """TM partial wave. Use the asymptotic logarithmic derivative for |Im(nx)|>30."""
    x = k0 * R
    n = np.sqrt(eps + 0j)
    if n.imag < 0:
        n = -n
    nx = n * x
    Jm_x = jv(m, x); dJm_x = 0.5 * (jv(m - 1, x) - jv(m + 1, x))
    Hm_x = hankel1(m, x); dHm_x = 0.5 * (hankel1(m - 1, x) - hankel1(m + 1, x))
    if abs(nx.imag) > 30:
        ratio = -1j
        num = n * ratio * Jm_x - dJm_x
        den = n * ratio * Hm_x - dHm_x
    else:
        Jm_nx = jv(m, nx); dJm_nx = 0.5 * (jv(m - 1, nx) - jv(m + 1, nx))
        num = n * dJm_nx * Jm_x - Jm_nx * dJm_x
        den = n * dJm_nx * Hm_x - Jm_nx * dHm_x
    return -num / den


def build_2d_tm_dda(coords, h, k0=2*np.pi, M_th=None):
    """Build 2D TM DDA Green's matrix with exact plane-wave Gram factorization for Im(G0).
    Includes theta=0 so normal-incident plane wave exp(i*k0*x) lies exactly in range(Im G0),
    eliminating quadrature nullspace leakage and requiring zero PSD clipping."""
    diff = coords[:, None, :] - coords[None, :, :]
    r = np.sqrt(diff[..., 0] ** 2 + diff[..., 1] ** 2)
    N = coords.shape[0]
    G_re = np.zeros((N, N), dtype=np.complex128)
    mask = r > 0
    G_re[mask] = -(0.25 * k0 ** 2 * h ** 2) * np.imag(hankel1(0, k0 * r[mask]))
    a = h / np.sqrt(np.pi)
    z = k0 * a
    np.fill_diagonal(G_re, np.real(0.5j * np.pi * z * hankel1(1, z) - 1.0))
    G_re = 0.5 * (G_re + G_re.T)
    L_est = max(float(np.max(r)), 1e-6)
    if M_th is None:
        M_th = max(48, int(2.0 * k0 * L_est) + 32)
    thetas = np.linspace(0.0, 2.0 * np.pi, M_th, endpoint=False)
    phase = k0 * (coords[:, 0:1] * np.cos(thetas)[None, :] + coords[:, 1:2] * np.sin(thetas)[None, :])
    F = np.sqrt(0.25 * k0 ** 2 * h ** 2 / M_th) * np.exp(1j * phase)
    G_im = F @ F.conj().T
    G_im = 0.5 * (G_im + G_im.conj().T)
    return G_re + 1j * G_im, 0.0


def build_2d_te_dda(coords, h, k0=2*np.pi, M_th=None):
    """Build 2N x 2N 2D TE DDA Green's matrix with exact transverse plane-wave Gram
    factorization for Im(G0): Im G0 = (k0^2 h^2 / (4 M_th)) sum_q (t_q t_q^T) e^{i k_q . dr},
    where t_q = (-sin th_q, cos th_q). Strictly PSD to machine precision; zero clipping."""
    N = coords.shape[0]
    diff = coords[:, None, :] - coords[None, :, :]
    r = np.sqrt(diff[..., 0] ** 2 + diff[..., 1] ** 2)
    mask = r > 0
    kr = k0 * r[mask]
    Y0 = np.imag(hankel1(0, kr))
    Y1 = np.imag(hankel1(1, kr))
    c1_re = -(0.25 * h ** 2) * (k0 ** 2 * Y0 - (k0 / r[mask]) * Y1)
    c2_re = -(0.25 * h ** 2) * (-k0 ** 2 * Y0 + (2.0 * k0 / r[mask]) * Y1)
    rx = diff[..., 0][mask] / r[mask]
    ry = diff[..., 1][mask] / r[mask]
    Gxx_re = np.zeros((N, N), dtype=np.complex128)
    Gyy_re = np.zeros((N, N), dtype=np.complex128)
    Gxy_re = np.zeros((N, N), dtype=np.complex128)
    Gxx_re[mask] = c1_re + c2_re * rx * rx
    Gyy_re[mask] = c1_re + c2_re * ry * ry
    Gxy_re[mask] = c2_re * rx * ry
    a = h / np.sqrt(np.pi)
    z = k0 * a
    diag_re = float(np.real(0.25j * np.pi * z * hankel1(1, z) - 1.0))
    np.fill_diagonal(Gxx_re, diag_re)
    np.fill_diagonal(Gyy_re, diag_re)
    G_re = np.block([[Gxx_re, Gxy_re], [Gxy_re, Gyy_re]])
    G_re = 0.5 * (G_re + G_re.T)

    L_est = max(float(np.max(r)), 1e-6)
    if M_th is None:
        M_th = max(64, int(2.0 * k0 * L_est) + 32)
    thetas = np.linspace(0.0, 2.0 * np.pi, M_th, endpoint=False)
    ct, st = np.cos(thetas), np.sin(thetas)
    phase = k0 * (coords[:, 0:1] * ct[None, :] + coords[:, 1:2] * st[None, :])
    E_pw = np.exp(1j * phase)
    wt = np.sqrt(0.25 * k0 ** 2 * h ** 2 / M_th)
    # Transverse polarization t_q = (-sin th_q, cos th_q)
    F = wt * np.vstack([E_pw * (-st[None, :]), E_pw * ct[None, :]])  # (2N, M_th)
    G_im = F @ F.conj().T
    G_im = 0.5 * (G_im + G_im.conj().T)
    return G_re + 1j * G_im, 0.0


def exact_mie_3d_cross_sections(R, eps, k0=2*np.pi, L_max=None):
    """Truncated Mie cross sections in units of pi*R^2. For |Im(z)|>30 use
    the large-argument logarithmic derivative in the internal waves."""
    x = k0 * R
    n = np.sqrt(eps + 0j)
    if n.imag < 0:
        n = -n
    z = n * x
    if L_max is None:
        L_max = int(np.ceil(x + 4.0 * x ** (1.0 / 3.0) + 12))
    from scipy.special import spherical_yn
    q_ext = 0.0
    q_sca = 0.0
    for ell in range(1, L_max + 1):
        jx = spherical_jn(ell, x); yx = spherical_yn(ell, x)
        hx = jx + 1j * yx
        psix = x * jx; dpsix = x * spherical_jn(ell - 1, x) - ell * jx
        xix = x * hx; dxix = x * (spherical_jn(ell - 1, x) + 1j * spherical_yn(ell - 1, x)) - ell * hx
        if abs(z.imag) > 30:
            # psi'(z)/psi(z) -> -i
            D = -1j
            # a_ell = (n*psi(z)*psi'(x) - psi(x)*psi'(z)) / (n*psi(z)*xi'(x) - xi(x)*psi'(z))
            # b_ell = (psi(z)*psi'(x) - n*psi(x)*psi'(z)) / (psi(z)*xi'(x) - n*xi(x)*psi'(z))
            a_l = (n * dpsix - D * psix) / (n * dxix - D * xix)
            b_l = (dpsix - n * D * psix) / (dxix - n * D * xix)
        else:
            jz = spherical_jn(ell, z)
            psiz = z * jz
            dpsiz = z * spherical_jn(ell - 1, z) - ell * jz
            a_l = (n * psiz * dpsix - psix * dpsiz) / (n * psiz * dxix - xix * dpsiz)
            b_l = (psiz * dpsix - n * psix * dpsiz) / (psiz * dxix - n * xix * dpsiz)
        q_ext += (2 * ell + 1) * float(np.real(a_l + b_l))
        q_sca += (2 * ell + 1) * float(abs(a_l) ** 2 + abs(b_l) ** 2)
    q_ext *= 2.0 / (x * x)
    q_sca *= 2.0 / (x * x)
    return q_ext, q_ext - q_sca, q_sca

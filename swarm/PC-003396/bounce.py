"""Numerical O(3) bounce solver (1D and full coupled 3-field BVP) and thermal
transition history (T_c, T_n, T_p, completion, alpha, beta/H_*, T_reh, dilution)
for PC-003396.
"""

from functools import lru_cache

import numpy as np
from scipy.integrate import solve_bvp, solve_ivp, simpson
from scipy.interpolate import CubicSpline
from scipy.optimize import root_scalar

M_PL = 1.2209e19  # Planck mass [GeV]


def hubble_exact(e_s_T):
    """Exact Hubble parameter H(T) = sqrt(8 pi e_s(T) / (3 M_Pl^2)), incl. vacuum energy."""
    return np.sqrt(8.0 * np.pi * max(e_s_T, 1e-30) / (3.0 * M_PL ** 2))


def solve_bounce_1d_generic(V_rel_fn, p_true, T, n_pts=90, rmax_fac=50.0, max_step_fac=0.35):
    """1D O(3) shooting solver for any single-field potential V_rel(p) with V_rel(0)=0."""
    ps = np.linspace(0.0, p_true * 1.05, n_pts)
    Vs = np.array([V_rel_fn(float(p)) for p in ps])
    splV = CubicSpline(ps, Vs)
    spl_dV = splV.derivative()
    mask = ps <= p_true
    i_bar = int(np.argmax(Vs[mask]))
    p_bar = ps[i_bar]
    if Vs[i_bar] <= 0.0:
        return None
    rmax = rmax_fac / T

    def dV1(p):
        if p < 0.0:
            return float(spl_dV(0.0))
        if p > ps[-1]:
            return float(spl_dV(ps[-1]))
        return float(spl_dV(p))

    def ode(r, y):
        return [y[1], dV1(y[0]) - (2.0 / r) * y[1]]

    def shoot(p0):
        r0 = 1e-3 / T
        dv0 = dV1(p0)
        y0 = [p0 + dv0 * r0 * r0 / 6.0, dv0 * r0 / 3.0]

        def ev0(r, y):
            return y[0]

        ev0.terminal = True
        ev0.direction = -1

        def evt(r, y):
            return y[1]

        evt.terminal = True
        evt.direction = 1

        sol = solve_ivp(
            ode,
            (r0, rmax),
            y0,
            events=[ev0, evt],
            max_step=max_step_fac / T,
            rtol=1e-7,
            atol=1e-7,
        )
        return (1 if len(sol.t_events[0]) > 0 else -1), sol

    lo = p_bar * 1.002
    hi = p_true * 0.999995
    if shoot(hi)[0] < 0:
        return None
    for _ in range(55):
        mid = 0.5 * (lo + hi)
        sm, _ = shoot(mid)
        if sm > 0:
            hi = mid
        else:
            lo = mid
        if hi - lo < 1e-6 * p_true:
            break
    _, sol = shoot(0.5 * (lo + hi))
    r, p, dp = sol.t, sol.y[0], sol.y[1]
    rcut = r[-1]
    for i in range(1, len(p)):
        if p[i] < 0 or dp[i] > 0:
            rcut = r[i - 1]
            break
    mk = r <= rcut
    r, p, dp = r[mk], p[mk], dp[mk]
    Vs_b = np.array([float(splV(pi)) for pi in p])
    K = 4.0 * np.pi * simpson(0.5 * dp ** 2 * r ** 2, x=r)
    P = 4.0 * np.pi * simpson(Vs_b * r ** 2, x=r)
    return {
        "r": r,
        "p": p,
        "dp": dp,
        "S3T": float((K + P) / T),
        "K": float(K),
        "P": float(P),
        "virial": float(K / (-3.0 * P)) if P != 0 else 0.0,
        "p0": float(p[0]),
        "rmax_used": float(r[-1]),
    }


def solve_bounce_1d(m, T, p1_true, n_pts=90, rmax_fac=50.0, max_step_fac=0.35):
    Vf = m.V_eff(0.0, 0.0, 0.0, T)
    b = solve_bounce_1d_generic(
        lambda p: m.V_eff(p, 0.0, 0.0, T) - Vf,
        p1_true,
        T,
        n_pts=n_pts,
        rmax_fac=rmax_fac,
        max_step_fac=max_step_fac,
    )
    if b is None:
        return None
    b["p1"] = b["p"]
    b["dp1"] = b["dp"]
    return b


def solve_bounce_3d(m, T, p1_true, nr=80, rmax_fac=45.0, tol=1e-3, max_nodes=800, full_coupled=True):
    """Solve coupled 3-field O(3) bounce (p1(r), p2(r), p3(r)) via solve_bvp.

    Initializes from solve_bounce_1d + transverse (p2, p3) BVP; if full_coupled=True,
    refines all three fields simultaneously to eliminate any 1D approximation.
    """
    b1 = solve_bounce_1d(m, T, p1_true, n_pts=90, rmax_fac=max(50.0, rmax_fac))
    if b1 is None:
        return None
    idx_tail = np.where(b1["p1"] < 0.003 * p1_true)[0]
    r_end = b1["r"][idx_tail[0]] * 1.45 if len(idx_tail) else b1["r"][-1]
    r_end = min(max(r_end, 15.0 / T), rmax_fac / T)
    rg = np.linspace(1e-3 / T, r_end, nr)
    p1g = np.interp(rg, b1["r"], b1["p1"], right=0.0)
    dp1g = np.interp(rg, b1["r"], b1["dp1"], right=0.0)
    s_p1 = CubicSpline(rg, p1g)

    # Step A: solve transverse (p2, p3) on fixed p1(r). The BVP Jacobian
    # evaluations repeatedly visit identical field values. Cache only exact
    # repeats within this solve. These are components 1 and 2 of m.grad_V.
    @lru_cache(maxsize=8192)
    def transverse_gradient(a, b, c):
        h = 5e-3
        return ((m.V_eff(a, b+h, c, T) - m.V_eff(a, b-h, c, T))/(2*h),
                (m.V_eff(a, b, c+h, T) - m.V_eff(a, b, c-h, T))/(2*h))

    def f23(r, y):
        out = np.zeros_like(y)
        p1 = s_p1(r)
        for k in range(r.size):
            g2, g3 = transverse_gradient(float(p1[k]), float(y[0, k]), float(y[2, k]))
            ir = 2.0 / r[k]
            out[0, k] = y[1, k]
            out[1, k] = g2 - ir * y[1, k]
            out[2, k] = y[3, k]
            out[3, k] = g3 - ir * y[3, k]
        return out

    def bc23(ya, yb):
        return np.array([ya[1], ya[3], yb[0], yb[2]])

    sol23 = solve_bvp(f23, bc23, rg, np.zeros((4, rg.size)), tol=min(3e-3, tol * 2), max_nodes=max_nodes)
    p2g, dp2g, p3g, dp3g = sol23.sol(rg)

    ok_3d = bool(sol23.success)
    msg_3d = sol23.message
    r_sol, y_sol = rg, np.vstack([p1g, dp1g, p2g, dp2g, p3g, dp3g])
    if full_coupled:
        @lru_cache(maxsize=8192)
        def coupled_gradient(a, b, c):
            return m.grad_V(a, b, c, T, h=5e-3)

        def f123(r, y):
            out = np.zeros_like(y)
            for k in range(r.size):
                g_ = coupled_gradient(float(y[0, k]), float(y[2, k]), float(y[4, k]))
                ir = 2.0 / r[k]
                out[0, k] = y[1, k]
                out[1, k] = g_[0] - ir * y[1, k]
                out[2, k] = y[3, k]
                out[3, k] = g_[1] - ir * y[3, k]
                out[4, k] = y[5, k]
                out[5, k] = g_[2] - ir * y[5, k]
            return out

        def bc123(ya, yb):
            return np.array([ya[1], ya[3], ya[5], yb[0], yb[2], yb[4]])

        sol3 = solve_bvp(f123, bc123, rg, y_sol, tol=tol, max_nodes=max_nodes)
        ok_3d = bool(sol3.success)
        msg_3d = sol3.message
        if ok_3d:
            r_sol = sol3.x
            y_sol = sol3.y
        else:
            # Keep converged 1D + transverse profile if Newton stalled near saddle
            pass

    p1, dp1, p2, dp2, p3, dp3 = y_sol
    Vf = m.V_eff(0.0, 0.0, 0.0, T)
    Vs = np.array([m.V_eff(float(p1[k]), float(p2[k]), float(p3[k]), T) - Vf for k in range(r_sol.size)])
    kin = 0.5 * (dp1 ** 2 + dp2 ** 2 + dp3 ** 2)
    K = 4.0 * np.pi * simpson(kin * r_sol ** 2, x=r_sol)
    P = 4.0 * np.pi * simpson(Vs * r_sol ** 2, x=r_sol)
    virial = float(K / (-3.0 * P)) if P != 0 else 0.0
    S3T = float((K + P) / T)

    h_prof = np.sqrt(p1 ** 2 + p2 ** 2 + p3 ** 2)
    h0 = float(h_prof[0])
    im = int(np.argmin(np.abs(h_prof / max(h0, 1e-12) - 0.5)))
    dh_m = abs(np.gradient(h_prof, r_sol)[im])
    Lw = h0 / (2.0 * max(dh_m, 1e-12))
    mtc = np.array([m.mt_complex(float(p1[k]), float(p2[k]), float(p3[k])) for k in range(r_sol.size)])
    th = np.unwrap(np.angle(mtc))
    idx_sym = np.where(h_prof < 0.02 * h0)[0]
    if len(idx_sym):
        th[idx_sym[0]:] = th[idx_sym[0]]

    return {
        "ok": ok_3d,
        "msg": msg_3d,
        "full_coupled_used": bool(full_coupled and ok_3d),
        "nodes": int(r_sol.size),
        "r": r_sol,
        "p1": p1,
        "dp1": dp1,
        "p2": p2,
        "dp2": dp2,
        "p3": p3,
        "dp3": dp3,
        "h": h_prof,
        "h0": h0,
        "R_mid": float(r_sol[im]),
        "Lw": float(Lw),
        "LwT": float(Lw * T),
        "S3T_1d": b1["S3T"],
        "virial_1d": b1["virial"],
        "S3T": S3T,
        "virial": virial,
        "dth": float(th[0] - th[-1]),
        "max_p2": float(np.max(np.abs(p2))),
        "max_p3": float(np.max(np.abs(p3))),
    }


def make_transport_zeta_grid(
    z_min_T=-1000.0,
    z_max_T=3000.0,
    wall_lo_T=-20.0,
    wall_hi_T=30.0,
    dz_wall_T=0.125,
    n_tail_left=160,
    n_tail_right=200,
):
    """Build a dimensionless zeta = z * T mesh that is uniform across the wall
    [wall_lo_T, wall_hi_T] with spacing dz_wall_T and smoothly stretched
    geometrically in the constant-field asymptotic tails.
    """
    n_core = int(round((wall_hi_T - wall_lo_T) / dz_wall_T))
    core = np.linspace(wall_lo_T, wall_hi_T, n_core + 1)

    def _geom_tail(dist, n):
        if dist <= 0.0:
            return np.array([])
        if dist <= n * dz_wall_T:
            n_u = max(1, int(round(dist / dz_wall_T)))
            return np.linspace(0.0, dist, n_u + 1)[1:]
        q = root_scalar(
            lambda r: dz_wall_T * r * (r ** n - 1.0) / (r - 1.0) - dist,
            bracket=(1.0 + 1e-12, 2.0),
            method="brentq",
            xtol=1e-14,
            rtol=1e-14,
        ).root
        pts = np.cumsum(dz_wall_T * (q ** np.arange(1, n + 1)))
        pts[-1] = dist
        return pts

    if z_min_T < wall_lo_T:
        left = wall_lo_T - _geom_tail(wall_lo_T - z_min_T, n_tail_left)[::-1]
    else:
        left = np.array([])
        core = core[core >= z_min_T - 1e-12]
    if z_max_T > wall_hi_T:
        right = wall_hi_T + _geom_tail(z_max_T - wall_hi_T, n_tail_right)
    else:
        right = np.array([])
        core = core[core <= z_max_T + 1e-12]
    return np.concatenate([left, core, right])


def extract_wall_profile_on_grid(m, b3, T, zeta_grid):
    """Map radial 3-field bounce profile onto a supplied dimensionless zeta = z*T grid."""
    zr = b3["r"] - b3["R_mid"]
    ze = np.asarray(zeta_grid, dtype=float) / T
    p1e = np.interp(ze, zr, b3["p1"], left=b3["p1"][0], right=0.0)
    p2e = np.interp(ze, zr, b3["p2"], left=b3["p2"][0], right=0.0)
    p3e = np.interp(ze, zr, b3["p3"], left=b3["p3"][0], right=0.0)
    mtce = np.array([m.mt_complex(float(p1e[k]), float(p2e[k]), float(p3e[k])) for k in range(ze.size)])
    mte = np.abs(mtce)
    the = np.unwrap(np.angle(mtce))
    h_e = np.sqrt(p1e ** 2 + p2e ** 2 + p3e ** 2)
    idx_sym = np.where(h_e < 0.02 * b3["h0"])[0]
    if len(idx_sym):
        the[idx_sym[0]:] = the[idx_sym[0]]
    mwe = 0.5 * m.g * h_e
    return ze, mte, the, mwe, h_e


def extract_wall_profile_for_transport(m, b3, T, z_min_T=-30.0, z_max_T=50.0, n_z=320):
    """Map radial 3-field bounce profile onto wall-frame coordinate z (broken z<0, sym z>0)."""
    return extract_wall_profile_on_grid(m, b3, T, np.linspace(z_min_T, z_max_T, n_z))


def compute_step_history(
    s3t_fn,
    thermo_s_fn,
    thermo_b_fn,
    find_min_fn,
    Tc,
    T_low_frac=0.65,
    T_high_frac=0.985,
    n_scan=18,
    vw_for_perc=0.55,
):
    """Estimate T_n (Gamma/H^4 = 1), T_p (I(T_p) = 0.34), completion check,
    alpha(T_p), beta/H_*, T_reh (energy conservation), and entropy dilution D.
    """
    Ts_raw = np.linspace(T_low_frac * Tc, T_high_frac * Tc, n_scan)
    Ts = []
    S3Ts = []
    for T in Ts_raw:
        val = s3t_fn(float(T))
        if val is not None and np.isfinite(val) and 5.0 < val < 5000.0:
            Ts.append(float(T))
            S3Ts.append(float(val))
    Ts = np.array(Ts)
    S3Ts = np.array(S3Ts)
    if Ts.size < 4:
        return None
    spl_S3T = CubicSpline(Ts, S3Ts)
    spl_dS3T = spl_S3T.derivative()

    def Gamma_ov_H4(T):
        S = float(spl_S3T(T))
        if S <= 0:
            return 0.0
        th_s = thermo_s_fn(T)
        H = hubble_exact(th_s["e"])
        # Standard thermal nucleation rate Gamma(T) = T^4 (S3/(2 pi T))^{3/2} exp(-S3/T)
        G = (T ** 4) * ((S / (2.0 * np.pi)) ** 1.5) * np.exp(-S)
        return G / (H ** 4)

    def ln_Gamma_ov_H4(T):
        S = float(spl_S3T(T))
        th_s = thermo_s_fn(T)
        H = hubble_exact(th_s["e"])
        return 4.0 * np.log(T / H) + 1.5 * np.log(max(S, 1e-6) / (2.0 * np.pi)) - S

    # Find Tn: ln(Gamma / H^4) = 0
    lgs = np.array([ln_Gamma_ov_H4(T) for T in Ts])
    Tn = None
    for i in range(Ts.size - 1):
        if lgs[i] * lgs[i + 1] < 0:
            Tn = float(root_scalar(ln_Gamma_ov_H4, bracket=(Ts[i], Ts[i + 1]), xtol=1e-3).root)
            break
    if Tn is None:
        return None

    # Use adiabatic cooling dT/dt = -T H(T) and a constant expansion speed.
    T_top = min(Tc * 0.999, float(Ts[-1]))

    # The two target exponents use the same trial temperatures. Cache exact
    # repeats within this history only, preserving the original quadratures.
    @lru_cache(maxsize=256)
    def compute_I(T, vw_use):
        if T >= T_top:
            return 0.0
        tg = np.linspace(T, T_top, 55)
        Hs = np.array([hubble_exact(thermo_s_fn(t)["e"]) for t in tg])
        # Cumulative r(T, T') = vw * int_T^T' dT'' / H(T'')
        invH = 1.0 / Hs
        r_cum = np.zeros_like(tg)
        for k in range(1, tg.size):
            r_cum[k] = r_cum[k - 1] + 0.5 * (invH[k - 1] + invH[k]) * (tg[k] - tg[k - 1])
        r_cum *= vw_use
        Gs = np.array([
            (t ** 4) * ((max(float(spl_S3T(t)), 1e-6) / (2.0 * np.pi)) ** 1.5) * np.exp(-float(spl_S3T(t)))
            for t in tg
        ])
        integrand = (4.0 * np.pi / 3.0) * (Gs / (tg ** 4 * Hs)) * (r_cum ** 3)
        return float(simpson(integrand, x=tg))

    # Find Tp: I(Tp) = 0.34 (so P_f(Tp) = exp(-0.34) = 0.712, or I=1.0 -> P_f = 1/e!)
    # Standard percolation criterion in cosmology: P_f(Tp) = 1/e <=> I(Tp) = 1.0,
    # while many EWPT papers use I(Tp) = 0.34 (P_f = 0.71, connected infinite cluster).
    # We compute BOTH Tp (I=0.34) and T_e (I=1.0)!
    def find_I_root(target):
        t_scan = np.linspace(float(Ts[0]), Tn * 1.02, 18)
        iv = [compute_I(t, vw_for_perc) - target for t in t_scan]
        for i in range(len(t_scan) - 1):
            if iv[i] * iv[i + 1] < 0:
                return float(root_scalar(lambda t: compute_I(t, vw_for_perc) - target, bracket=(t_scan[i], t_scan[i + 1]), xtol=1e-2).root)
        return None

    Tp = find_I_root(0.34)
    Te = find_I_root(1.0)
    if Tp is None:
        Tp = Tn

    # Completion check: dV_phys/dt < 0 at Tp <=> 3 + T dI/dT < 0 (note dI/dT < 0!)
    hT = 0.05
    dI_dT_Tp = (compute_I(Tp + hT, vw_for_perc) - compute_I(Tp - hT, vw_for_perc)) / (2.0 * hT)
    completion_param = 3.0 + Tp * dI_dT_Tp

    # Transition parameters at Tp (and Tn)
    th_sp = thermo_s_fn(Tp)
    th_bp = thermo_b_fn(Tp)
    alpha_p = ((th_sp["e"] - th_bp["e"]) - (th_sp["p"] - th_bp["p"]) / th_bp["cs2"]) / (3.0 * th_sp["w"])
    th_sn = thermo_s_fn(Tn)
    th_bn = thermo_b_fn(Tn)
    alpha_n = ((th_sn["e"] - th_bn["e"]) - (th_sn["p"] - th_bn["p"]) / th_bn["cs2"]) / (3.0 * th_sn["w"])
    beta_ov_H_n = Tn * float(spl_dS3T(Tn))
    beta_ov_H_p = Tp * float(spl_dS3T(Tp))
    # Energy-conserving reheating from Tp: e_b(T_reh) = e_s(T_p)
    e_sp = th_sp["e"]
    Treh = float(
        root_scalar(lambda T: thermo_b_fn(T)["e"] - e_sp, bracket=(Tp * 0.99, Tc * 1.35), xtol=1e-2).root
    )
    th_breh = thermo_b_fn(Treh)
    dilution = float(th_breh["s"] / th_sp["s"])
    vp_min = float(find_min_fn(Tp)[0])
    vn_min = float(find_min_fn(Tn)[0])
    vreh_min = float(find_min_fn(Treh)[0])
    return {
        "Tc": float(Tc),
        "Tn": float(Tn),
        "S3T_at_Tn": float(spl_S3T(Tn)),
        "Tp": float(Tp),
        "S3T_at_Tp": float(spl_S3T(Tp)),
        "Te_1ov_e": float(Te) if Te is not None else None,
        "I_at_Tp": float(compute_I(Tp, vw_for_perc)),
        "completion_3pTdIdT": float(completion_param),
        "completed": bool(completion_param < 0.0),
        "alpha_Tn": float(alpha_n),
        "alpha_Tp": float(alpha_p),
        "psi_Tp": float(th_bp["w"] / th_sp["w"]),
        "beta_ov_H_Tn": float(beta_ov_H_n),
        "beta_ov_H_Tp": float(beta_ov_H_p),
        "H_Tp_GeV": float(hubble_exact(th_sp["e"])),
        "Treh": float(Treh),
        "entropy_dilution_D": float(dilution),
        "vn_ov_Tn": float(vn_min / Tn),
        "vp_ov_Tp": float(vp_min / Tp),
        "vreh_ov_Treh": float(vreh_min / Treh),
        "vw_used_for_perc": float(vw_for_perc),
        "Ts_table": [float(x) for x in Ts],
        "S3T_table": [float(x) for x in S3Ts],
    }

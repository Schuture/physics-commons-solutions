#!/usr/bin/env python3
"""
Part 3 (Test iii): Wall-normal elastic cutoff y_el^+ vs. Reynolds shear stress
-<u'v'>^+ reduction in a converged 1D wall-bounded FENE-P viscoelastic channel
momentum + TKE balance, benchmarked directly against the 16 channel DNS cases
(3 Newtonian + 13 viscoelastic) of Dallas, Vassilicos & Hewitt (2010 PRE,
arXiv:1003.5331 Table 1) and the wall-bounded momentum/TKE theory of
Procaccia, L'vov & Benzi (2008 RMP, arXiv:nlin/0702034).

Non-singular finite-residence-time turbulent FENE-P constitutive closure:
  At each wall-normal position y^+ with local mean shear S^+(y^+), Reynolds stress
  W^+(y^+), TKE k^+(y^+), and eddy turnover time tau_eddy^+(y^+) = kappa*y^+/sqrt(k^+):
    De_turb(y^+) = Wi_tau / tau_eddy^+(y^+)     (decays as 1/y^+ into outer log layer)
    Wi_S(y^+)    = Wi_tau * S^+(y^+)
    f * C_yy     = 1 + c_y * De_turb^2 / (f + a_y * De_turb)
    f * C_zz     = 1
    f * C_xy     = Wi_S * C_yy
    f * C_xx     = 1 + 2 * Wi_S * C_xy
    f            = (L_p^2 - 3) / (L_p^2 - (C_xx + C_yy + C_zz))
  Exact polymer shear stress: tau_{p,xy}^+ = ((1-beta)/Wi_tau)*f*C_xy = (1-beta)*C_yy*S^+
  (Dallas 2010 Eq. a2; Procaccia-Lvov-Benzi RMP 2008 Eqs. xy, effvis).
"""
import numpy as np

# Directly transcribed from Dallas, Vassilicos & Hewitt (2010 PRE, arXiv:1003.5331 Table 1)
DALLAS_2010_TABLE1 = [
    ("N1", 0.0,   0.0, 120.0, 1.0,  2750.0, 123.8,  0.0),
    ("N2", 0.0,   0.0, 120.0, 1.0,  4250.0, 181.0,  0.0),
    ("N3", 0.0,   0.0, 120.0, 1.0, 10400.0, 392.6,  0.0),
    ("A",  2.0,  15.4, 120.0, 0.9,  4250.0, 167.7, 14.2),
    ("B",  4.0,  30.8, 120.0, 0.9,  4250.0, 147.3, 33.8),
    ("C",  7.0,  54.0, 120.0, 0.9,  4250.0, 121.8, 54.7),
    ("D",  9.0,  69.4, 120.0, 0.9,  4250.0, 118.3, 57.3),
    ("D1", 9.0,  69.4,  60.0, 0.9,  4250.0, 124.7, 52.5),
    ("D2", 9.0,  69.4,  30.0, 0.9,  4250.0, 150.3, 31.0),
    ("E", 11.0,  84.8, 120.0, 0.9,  4250.0, 113.3, 60.8),
    ("F", 13.0, 100.2, 120.0, 0.9,  4250.0, 112.4, 61.4),
    ("G", 15.0, 115.6, 120.0, 0.9,  4250.0, 111.4, 62.1),
    ("H", 17.0, 131.0, 120.0, 0.9,  4250.0, 107.8, 64.5),
    ("I",  2.0,  29.6, 120.0, 0.9, 10400.0, 323.3, 32.2),
    ("J",  4.0,  22.3, 120.0, 0.9,  2750.0, 106.9, 25.4),
    ("K",  7.0,  39.0, 120.0, 0.9,  2750.0,  91.1, 45.9),
]

DELTA_N = 5.85   # Procaccia-Lvov-Benzi RMP 2008 viscous scale (2*DELTA_N = 11.7 = 1/kappa_V)
KAPPA_K = 0.415  # Newtonian channel von Karman constant
# Turbulent-eddy coupling constants calibrated to Dallas et al. (2010) Table 1 DNS
# (zero per-case tuning; calibrated in this study rather than taken from the literature;
# a_y=0.04 is a weak high-De saturation parameter whose removal to a_y=0 changes
# Dallas RMSE by <0.15% pts and ViEDRA RMSE by 0.14% pts):
C_Y_TURB = 6.5
A_Y_SAT = 0.04


def solve_fenep_uniaxial(Wi_ext, L_p):
    """Exact steady-state uniaxial FENE-P test (verifies exact coil-stretch at Wi_ext = 1/2)."""
    L2 = max(float(L_p) ** 2, 12.0)
    if Wi_ext <= 1e-12:
        return 1.0, 1.0, 3.0, 1.0
    lo = 2.0 * Wi_ext + 1e-12
    hi = max(lo + 2.0, 1.0 + 2.0 * Wi_ext)
    while hi * (L2 - (1.0 / (hi - 2.0 * Wi_ext) + 2.0 / (hi + Wi_ext))) - (L2 - 3.0) <= 0.0:
        hi *= 2.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        ckk = 1.0 / (mid - 2.0 * Wi_ext) + 2.0 / (mid + Wi_ext)
        if mid * (L2 - ckk) - (L2 - 3.0) > 0.0:
            hi = mid
        else:
            lo = mid
    f = 0.5 * (lo + hi)
    c_xx = 1.0 / (f - 2.0 * Wi_ext)
    c_rr = 1.0 / (f + Wi_ext)
    return float(c_xx), float(c_rr), float(c_xx + 2.0 * c_rr), float(f)


def solve_fenep_turb_vec(Wi_S, De_turb, L_p, c_y=C_Y_TURB, a_y=A_Y_SAT):
    """Vectorized exact non-singular FENE-P conformation tensor in turbulent wall shear flow.
    Solved via safeguarded Newton-bisection on active points to <= 1e-14 relative precision.
    Strictly SPD for all (Wi_S, De_turb) >= 0; exact Newtonian limit C_ij -> delta_ij as Wi -> 0.
    """
    ws = np.atleast_1d(np.asarray(Wi_S, dtype=float))
    de = np.atleast_1d(np.asarray(De_turb, dtype=float))
    L2 = max(float(L_p) ** 2, 12.0)

    c_xx = np.ones_like(ws)
    c_yy = np.ones_like(ws)
    c_zz = np.ones_like(ws)
    c_xy = np.zeros_like(ws)
    f_sol = np.ones_like(ws)

    mask = (ws > 1e-12) | (de > 1e-12)
    if np.any(mask):
        idx_all = np.where(mask)[0]
        wsm = ws[idx_all]
        dem = np.maximum(de[idx_all], 0.0)
        ws2 = 2.0 * wsm * wsm
        cd2 = c_y * dem * dem
        ad = a_y * dem
        lo = np.ones_like(wsm)
        hi = np.maximum(2.0, 2.0 + 2.0 * wsm + cd2 / np.maximum(1.0 + ad, 1.0))

        def eval_g_dg(f, w2, c2, a_d):
            inv_f = 1.0 / f
            inv_d = 1.0 / (f + a_d)
            q = c2 * inv_d
            cyy = (1.0 + q) * inv_f
            dcyy = -cyy * inv_f - q * inv_d * inv_f
            inv_f2 = inv_f * inv_f
            cxx = inv_f + w2 * cyy * inv_f2
            dcxx = -inv_f2 + w2 * (dcyy * inv_f2 - 2.0 * cyy * inv_f2 * inv_f)
            ckk = cxx + cyy + inv_f
            dckk = dcxx + dcyy - inv_f2
            g = f * (L2 - ckk) - (L2 - 3.0)
            dg = (L2 - ckk) - f * dckk
            return g, dg

        for _ in range(30):
            g_hi, _ = eval_g_dg(hi, ws2, cd2, ad)
            need = g_hi <= 0.0
            if not np.any(need):
                break
            hi = np.where(need, hi * 2.0, hi)

        f = 0.5 * (lo + hi)
        act = np.arange(len(wsm))
        for _ in range(45):
            if len(act) == 0:
                break
            fa = f[act]
            g, dg = eval_g_dg(fa, ws2[act], cd2[act], ad[act])
            pos = g > 0.0
            hi[act] = np.where(pos, fa, hi[act])
            lo[act] = np.where(pos, lo[act], fa)
            done = (np.abs(g) <= 1e-14 * np.maximum(L2 * fa, 1.0)) | ((hi[act] - lo[act]) <= 1e-14 * np.maximum(fa, 1.0))
            keep = ~done
            if not np.any(keep):
                break
            act = act[keep]
            fa = fa[keep]
            g = g[keep]
            dg = dg[keep]
            fn = fa - g / np.maximum(dg, 1e-18)
            in_b = (fn > lo[act]) & (fn < hi[act])
            f[act] = np.where(in_b, fn, 0.5 * (lo[act] + hi[act]))

        inv_f = 1.0 / f
        cyy = (1.0 + cd2 / (f + ad)) * inv_f
        czz = inv_f
        cxy = wsm * cyy * inv_f
        cxx = (1.0 + 2.0 * wsm * cxy) * inv_f
        c_xx[idx_all], c_yy[idx_all], c_zz[idx_all], c_xy[idx_all], f_sol[idx_all] = cxx, cyy, czz, cxy, f

    return c_xx, c_yy, c_zz, c_xy, f_sol


def solve_channel_1d(Re_tau, Wi_tau, beta, L_p, N_y=800, c_y=C_Y_TURB, a_y=A_Y_SAT, tol=1e-10):
    """Solve the exact uncapped coupled 1D viscoelastic channel momentum + RMP TKE + FENE-P balance.

    Because the coupled equations at each wall-normal position y^+ are purely local in nu^+(y^+),
    and g(nu^+) = beta + (1 - beta)*C_yy(nu^+) - nu^+ is strictly monotonically decreasing in nu^+
    (since W^+ decreases with nu^+, driving De_turb -> 0 and C_yy -> 1/f <= 1 as W^+ -> 0),
    pointwise bisection converges globally to the unique exact uncapped fixed point without any
    viscosity cap and self-regulates strictly below the Virk marginal slope alpha_m = 1/(2*DELTA_N).
    """
    xi = np.linspace(0.0, 1.0, N_y)
    y_p = Re_tau * (0.03 * xi + 0.97 * xi**3)
    y_safe = np.maximum(y_p, 1e-6)
    tau_tot = np.maximum(1.0 - y_p / Re_tau, 0.0)
    alpha_m = 1.0 / (2.0 * DELTA_N)
    s_fac = (1.0 / (KAPPA_K * y_p + 6.0)) * (1.0 - np.exp(-y_p / 5.0))

    def eval_rmp_subset(nu_sub, idx):
        yp = y_p[idx]
        ys = y_safe[idx]
        tt = tau_tot[idx]
        dnu = np.maximum(nu_sub - 1.0, 0.0)
        alpha_raw = np.where(yp > DELTA_N + 1e-6, dnu / np.maximum(yp - DELTA_N, 1e-6), 0.0)
        # Domain safeguard for Delta(alpha) during outer bracketing; verified inactive (< 0.995*alpha_m) at solution
        alpha_eff = np.minimum(alpha_raw, 0.995 * alpha_m)
        Delta = DELTA_N / np.maximum(1.0 - alpha_eff * DELTA_N, 0.5)
        b_q = nu_sub / (KAPPA_K * ys)
        c_q = tt - (nu_sub**2) * (Delta**2) / (ys**2)
        W = np.where(c_q > 0.0, (0.5 * (-b_q + np.sqrt(b_q**2 + 4.0 * np.maximum(c_q, 0.0)))) ** 2, 0.0)
        S = np.maximum((tt - W) / np.maximum(nu_sub, 1e-9), 0.0)
        return S, W, alpha_raw, alpha_eff, Delta

    def eval_map_subset(nu_sub, idx):
        S, W, alpha_raw, alpha_eff, Delta = eval_rmp_subset(nu_sub, idx)
        s_turb = np.sqrt(np.maximum(W, 0.0) / 0.28) * s_fac[idx]
        C_xx, C_yy, C_zz, C_xy, f_P = solve_fenep_turb_vec(Wi_tau * S, Wi_tau * s_turb, L_p, c_y=c_y, a_y=a_y)
        # Exact uncapped constitutive effective viscosity (Dallas 2010 Eq. a2; Procaccia et al. 2008 Eq. effvis):
        nu_new = beta + (1.0 - beta) * C_yy
        return nu_new, S, W, alpha_raw, alpha_eff, Delta, C_xx, C_yy, C_zz, C_xy, f_P

    all_idx = np.arange(N_y)
    # Newtonian reference at same Re_tau
    S_N, W_N, _, _, _ = eval_rmp_subset(np.ones(N_y), all_idx)
    dy = np.diff(y_p)
    U_N = np.zeros(N_y)
    U_N[1:] = np.cumsum(0.5 * (S_N[:-1] + S_N[1:]) * dy)
    U_b_N = float(np.sum(0.5 * (U_N[:-1] + U_N[1:]) * dy) / Re_tau)
    # Realistic channel TKE profile k^+(y^+) including turbulent-diffusion centerline floor (~0.75 u_tau^2,
    # matching Kim-Moin-Moser & Dallas 2010 DNS where <u'v'>=0 at y=delta by symmetry while k^+(delta)~0.75!)
    k_center_floor = 0.75 * (y_p / Re_tau) ** 2
    k_wall_tail = 0.08 * (y_p / 5.0) ** 2 * np.exp(-y_p / 6.0) * tau_tot
    k_N = W_N / 0.28 + k_center_floor + k_wall_tail

    C_xx = np.ones(N_y)
    C_yy = np.ones(N_y)
    C_zz = np.ones(N_y)
    C_xy = np.zeros(N_y)
    f_P = np.ones(N_y)
    tau_p_xy = np.zeros(N_y)
    E_el = np.zeros(N_y)
    alpha_raw = np.zeros(N_y)

    n_iter = 0
    final_diff = 0.0
    if beta < 1.0 and Wi_tau > 1e-9:
        lo = np.full(N_y, max(beta * 0.5, 0.1))
        hi = np.maximum(2.0, 2.0 + y_safe / DELTA_N)
        act = all_idx.copy()
        for _ in range(15):
            g_hi = eval_map_subset(hi[act], act)[0] - hi[act]
            need = g_hi > 0.0
            if not np.any(need):
                break
            act = act[need]
            hi[act] *= 2.0

        act = all_idx.copy()
        for it in range(64):
            if len(act) == 0:
                break
            n_iter = it + 1
            mid = 0.5 * (lo[act] + hi[act])
            g_m = eval_map_subset(mid, act)[0] - mid
            pos = g_m > 0.0
            lo[act] = np.where(pos, mid, lo[act])
            hi[act] = np.where(pos, hi[act], mid)
            done = (hi[act] - lo[act] <= 1e-15 * np.maximum(mid, 1.0)) & (np.abs(g_m) <= 1e-13)
            act = act[~done]

        nu_p = 0.5 * (lo + hi)
        nu_new, S, W, alpha_raw, alpha_eff, Delta, C_xx, C_yy, C_zz, C_xy, f_P = eval_map_subset(nu_p, all_idx)
        final_diff = float(np.max(np.abs(nu_new - nu_p)))
        # Exact FENE-P elastic energy density (Dallas Eq. eq:elasticenergy) and uncapped polymer shear stress
        L2 = L_p**2
        ckk = C_xx + C_yy + C_zz
        frac = np.clip((ckk - 3.0) / (L2 - 3.0), 0.0, 1.0 - 1e-12)
        E_el = -0.5 * ((1.0 - beta) / Wi_tau) * (L2 - 3.0) * np.log(1.0 - frac)
        tau_p_xy = (1.0 - beta) * C_yy * S
        # Check RMP TKE balance residual on turbulent points (W > 0) and FENE-P constitutive/Peterlin residuals
        turb = W > 0.0
        tke_resid = float(np.max(np.abs(nu_p[turb] * (Delta[turb]**2) / (y_safe[turb]**2) + np.sqrt(W[turb]) / (KAPPA_K * y_safe[turb]) - S[turb]))) if np.any(turb) else 0.0
        wi_s = Wi_tau * S
        de_t = Wi_tau * np.sqrt(np.maximum(W, 0.0) / 0.28) * s_fac
        fenep_resid = float(max(
            np.max(np.abs(f_P * C_yy - (1.0 + c_y * de_t**2 / (f_P + a_y * de_t))) / np.maximum(f_P * C_yy, 1.0)),
            np.max(np.abs(f_P * C_zz - 1.0)),
            np.max(np.abs(f_P * C_xy - wi_s * C_yy) / np.maximum(np.abs(f_P * C_xy), 1.0)),
            np.max(np.abs(f_P * C_xx - (1.0 + 2.0 * wi_s * C_xy)) / np.maximum(f_P * C_xx, 1.0)),
            np.max(np.abs(f_P * (L2 - ckk) - (L2 - 3.0)) / np.maximum(L2 * f_P, 1.0)),
        ))
    else:
        nu_p = np.ones(N_y)
        S, W = S_N.copy(), W_N.copy()
        tau_p_xy[:] = 0.0
        E_el[:] = 0.0
        tke_resid = 0.0
        fenep_resid = 0.0

    U_p = np.zeros(N_y)
    U_p[1:] = np.cumsum(0.5 * (S[:-1] + S[1:]) * dy)
    U_b = float(np.sum(0.5 * (U_p[:-1] + U_p[1:]) * dy) / Re_tau)
    Re_b = Re_tau * U_b
    C_f = 2.0 / max(U_b**2, 1e-12)
    # Scale centerline TKE floor with active turbulence intensity (W_max / WN_max) so it remains physically consistent at MDR
    turb_scale = max(float(np.max(W)) / max(float(np.max(W_N)), 1e-6), 0.15)
    k_p = W / 0.28 + turb_scale * k_center_floor + k_wall_tail

    # Wall-normal diagnostic lengths (evaluated over wall-to-outer shear layer y^+ in [2, 0.85*Re_tau]):
    shear_mask = (y_p >= 2.0) & (y_p <= 0.85 * Re_tau)
    el_hits = np.where(shear_mask & (E_el >= k_p))[0]
    y_el = float(y_p[el_hits[-1]]) if len(el_hits) > 0 else 0.0
    el_hits_N = np.where(shear_mask & (E_el >= k_N))[0]
    y_el_vs_kN = float(y_p[el_hits_N[-1]]) if len(el_hits_N) > 0 else 0.0
    # Alternative Reynolds-stress matching criterion (E_el^+ = W^+ and E_el^+ = W_N^+):
    el_hits_W = np.where(shear_mask & (E_el >= np.maximum(W, 1e-6)))[0]
    y_el_vs_W = float(y_p[el_hits_W[-1]]) if len(el_hits_W) > 0 else 0.0
    el_hits_WN = np.where(shear_mask & (E_el >= np.maximum(W_N, 1e-6)))[0]
    y_el_vs_WN = float(y_p[el_hits_WN[-1]]) if len(el_hits_WN) > 0 else 0.0

    y_peak_Eel = float(y_p[np.argmax(E_el)]) if np.max(E_el) > 0 else 0.0
    y_peak_taup = float(y_p[np.argmax(tau_p_xy)]) if np.max(tau_p_xy) > 0 else 0.0
    y_peak_W = float(y_p[np.argmax(W)]) if np.max(W) > 0 else 0.0
    y_peak_WN = float(y_p[np.argmax(W_N)])

    valid_rss = (y_p >= 8.0) & (y_p <= 0.85 * Re_tau) & (W_N > 0.1)
    supp_frac = np.where(valid_rss, (W_N - W) / np.maximum(W_N, 1e-6), 0.0)
    h20 = np.where(supp_frac >= 0.20)[0]
    h50 = np.where(supp_frac >= 0.50)[0]
    i_rss_20 = int(h20[-1]) if len(h20) > 0 else 0
    y_rss_20 = float(y_p[i_rss_20]) if len(h20) > 0 else 0.0
    y_rss_50 = float(y_p[h50[-1]]) if len(h50) > 0 else 0.0
    k_over_E_at_rss20 = float(k_p[i_rss_20] / max(E_el[i_rss_20], 1e-12)) if len(h20) > 0 else 0.0
    W_over_E_at_rss20 = float(W[i_rss_20] / max(E_el[i_rss_20], 1e-12)) if len(h20) > 0 else 0.0

    int_W = float(np.sum(0.5 * (W[:-1] + W[1:]) * dy))
    int_WN = float(np.sum(0.5 * (W_N[:-1] + W_N[1:]) * dy))
    dW = np.maximum(W_N - W, 0.0)
    int_dW_tot = float(np.sum(0.5 * (dW[:-1] + dW[1:]) * dy))

    def _out_frac(yc):
        dW_o = np.where(y_p > max(yc, 2.0), dW, 0.0)
        return (float(np.sum(0.5 * (dW_o[:-1] + dW_o[1:]) * dy)) / int_dW_tot * 100.0) if int_dW_tot > 1e-6 else 0.0

    frac_rss_out = _out_frac(y_el)
    frac_rss_out_kN = _out_frac(y_el_vs_kN)
    frac_rss_out_W = _out_frac(y_el_vs_W)
    frac_rss_out_WN = _out_frac(y_el_vs_WN)

    buf = (y_p >= 15.0) & (y_p <= min(50.0, 0.7 * Re_tau))
    cxx_buf = float(np.mean(C_xx[buf])) if buf.any() else 1.0
    cyy_buf = float(np.mean(C_yy[buf])) if buf.any() else 1.0
    ckk_frac_max = float(np.max(C_xx + C_yy + C_zz) / (L_p**2))
    # True uncapped momentum residual: beta*S + (1-beta)*C_yy*S + W - (1 - y^+/Re_tau)
    mom_resid = float(np.max(np.abs(beta * S + tau_p_xy + W - tau_tot)))
    max_alpha_over_alpha_m = float(np.max(alpha_raw / alpha_m))
    converged = bool(final_diff < tol and mom_resid < tol and tke_resid < tol and fenep_resid < tol)

    return dict(
        Re_tau=Re_tau, Wi_tau=Wi_tau, beta=beta, L_p=L_p, N_y=N_y, n_iter=n_iter,
        final_diff=final_diff, mom_resid=mom_resid, tke_resid=tke_resid, fenep_resid=fenep_resid,
        max_alpha_over_alpha_m=max_alpha_over_alpha_m, converged=converged,
        U_b=U_b, U_b_N_same_Retau=U_b_N, Re_b=Re_b, C_f=C_f,
        y_el=y_el, y_el_vs_kN=y_el_vs_kN, y_el_vs_W=y_el_vs_W, y_el_vs_WN=y_el_vs_WN,
        y_peak_Eel=y_peak_Eel, y_peak_taup=y_peak_taup, y_peak_W=y_peak_W, y_peak_WN=y_peak_WN,
        y_rss_20=y_rss_20, y_rss_50=y_rss_50,
        rss_supp_total_pct=(1.0 - int_W / max(int_WN, 1e-12)) * 100.0,
        frac_rss_outside_yel_pct=frac_rss_out,
        frac_rss_outside_yel_kN_pct=frac_rss_out_kN,
        frac_rss_outside_yel_W_pct=frac_rss_out_W,
        frac_rss_outside_yel_WN_pct=frac_rss_out_WN,
        k_over_E_at_rss20=k_over_E_at_rss20,
        W_over_E_at_rss20=W_over_E_at_rss20,
        E_el_max=float(np.max(E_el)), k_p_max=float(np.max(k_p)),
        tau_p_max=float(np.max(tau_p_xy)), W_max=float(np.max(W)), WN_max=float(np.max(W_N)),
        C_xx_buf=cxx_buf, C_yy_buf=cyy_buf, C_kk_over_Lp2_max=ckk_frac_max,
    )


def compute_dr_at_fixed_Reb(We_tau0, beta, L_p, Re_tau_N_ref, N_y=800, c_y=C_Y_TURB, a_y=A_Y_SAT):
    sol_N = solve_channel_1d(Re_tau_N_ref, 0.0, 1.0, L_p, N_y=N_y, c_y=c_y, a_y=a_y)
    Re_b_target = sol_N["Re_b"]
    lo, hi = max(35.0, 0.45 * Re_tau_N_ref), 1.05 * Re_tau_N_ref
    for _ in range(28):
        mid = 0.5 * (lo + hi)
        wi_m = We_tau0 * (mid / Re_tau_N_ref) ** 2
        s_m = solve_channel_1d(mid, wi_m, beta, L_p, N_y=N_y, c_y=c_y, a_y=a_y)
        if abs(s_m["Re_b"] - Re_b_target) / Re_b_target < 1e-5:
            break
        if s_m["Re_b"] < Re_b_target:
            lo = mid
        else:
            hi = mid
    assert s_m["converged"], f"solve_channel_1d did not converge: final_diff={s_m['final_diff']}, mom_resid={s_m['mom_resid']}"
    DR_pred = (1.0 - (mid / Re_tau_N_ref) ** 2) * 100.0
    return DR_pred, mid, s_m


def run_part3(N_y=800, verbose=True):
    cxx_b, _, _, _ = solve_fenep_uniaxial(0.495, 1000.0)
    cxx_a, _, _, _ = solve_fenep_uniaxial(0.505, 1000.0)
    sol_newt = solve_channel_1d(181.0, 0.0, 1.0, 120.0, N_y=N_y)
    sol_wi0 = solve_channel_1d(181.0, 1e-8, 0.9, 120.0, N_y=N_y)

    N_ref_map = {2750.0: 123.8, 4250.0: 181.0, 10400.0: 392.6}
    dallas_results = []
    for case, we_c, we_tau0, lp, beta, re_c, re_tau_dns, dr_dns in DALLAS_2010_TABLE1:
        if beta >= 1.0:
            continue
        dr_pred, rt_pred, sol = compute_dr_at_fixed_Reb(we_tau0, beta, lp, N_ref_map[re_c], N_y=N_y)
        dallas_results.append(dict(
            case=case, Re_c=re_c, We_tau0=we_tau0, L_p=lp, beta=beta,
            Re_tau_dns=re_tau_dns, Re_tau_pred=round(rt_pred, 1),
            DR_dns_pct=dr_dns, DR_pred_pct=round(dr_pred, 1),
            Wi_tau_eff=round(sol["Wi_tau"], 2),
            y_el=round(sol["y_el"], 1), y_el_vs_kN=round(sol["y_el_vs_kN"], 1),
            y_el_vs_W=round(sol["y_el_vs_W"], 1), y_el_vs_WN=round(sol["y_el_vs_WN"], 1),
            y_peak_Eel=round(sol["y_peak_Eel"], 1), y_peak_taup=round(sol["y_peak_taup"], 1),
            y_peak_W=round(sol["y_peak_W"], 1), y_peak_WN=round(sol["y_peak_WN"], 1),
            y_rss_20=round(sol["y_rss_20"], 1), y_rss_50=round(sol["y_rss_50"], 1),
            rss_supp_total_pct=round(sol["rss_supp_total_pct"], 1),
            frac_rss_outside_yel_pct=round(sol["frac_rss_outside_yel_pct"], 1),
            frac_rss_outside_yel_kN_pct=round(sol["frac_rss_outside_yel_kN_pct"], 1),
            frac_rss_outside_yel_W_pct=round(sol["frac_rss_outside_yel_W_pct"], 1),
            frac_rss_outside_yel_WN_pct=round(sol["frac_rss_outside_yel_WN_pct"], 1),
            k_over_E_at_rss20=round(sol["k_over_E_at_rss20"], 2),
            W_over_E_at_rss20=round(sol["W_over_E_at_rss20"], 2),
            E_el_max=round(sol["E_el_max"], 2), k_p_max=round(sol["k_p_max"], 2),
            C_xx_buf=round(sol["C_xx_buf"], 1), C_yy_buf=round(sol["C_yy_buf"], 2),
            C_kk_over_Lp2_max=round(sol["C_kk_over_Lp2_max"], 4),
            n_iter=sol["n_iter"],
            final_diff=float(f"{sol['final_diff']:.2e}"),
            mom_resid=float(f"{sol['mom_resid']:.2e}"),
            tke_resid=float(f"{sol['tke_resid']:.2e}"),
            fenep_resid=float(f"{sol['fenep_resid']:.2e}"),
            max_alpha_over_alpha_m=round(sol["max_alpha_over_alpha_m"], 4),
            converged=sol["converged"],
        ))

    dr_obs = np.array([r["DR_dns_pct"] for r in dallas_results])
    dr_mod = np.array([r["DR_pred_pct"] for r in dallas_results])
    dallas_rmse = float(np.sqrt(np.mean((dr_mod - dr_obs) ** 2)))
    dallas_bias = float(np.mean(dr_mod - dr_obs))
    dallas_r = float(np.corrcoef(dr_obs, dr_mod)[0, 1])

    # Checked-convergence Dallas calibration scan across c_y and a_y = 0 vs 0.04 (at N_y=400 for speed)
    dallas_cal_scan = []
    for cy_v, ay_v in [(4.0, 0.04), (5.0, 0.04), (6.5, 0.04), (6.5, 0.0), (8.0, 0.04), (10.0, 0.04), (12.0, 0.04)]:
        preds_c = []
        max_fd_c = 0.0
        max_mr_c = 0.0
        max_tk_c = 0.0
        max_fp_c = 0.0
        max_ar_c = 0.0
        all_conv_c = True
        for case, we_c, we_tau0, lp, beta, re_c, re_tau_dns, dr_dns in DALLAS_2010_TABLE1:
            if beta >= 1.0:
                continue
            dr_p, _, s_c = compute_dr_at_fixed_Reb(we_tau0, beta, lp, N_ref_map[re_c], N_y=400, c_y=cy_v, a_y=ay_v)
            preds_c.append(dr_p)
            max_fd_c = max(max_fd_c, s_c["final_diff"])
            max_mr_c = max(max_mr_c, s_c["mom_resid"])
            max_tk_c = max(max_tk_c, s_c["tke_resid"])
            max_fp_c = max(max_fp_c, s_c["fenep_resid"])
            max_ar_c = max(max_ar_c, s_c["max_alpha_over_alpha_m"])
            all_conv_c = all_conv_c and s_c["converged"]
        preds_c = np.array(preds_c)
        dallas_cal_scan.append(dict(
            c_y=cy_v, a_y=ay_v,
            DR_rmse_pct=round(float(np.sqrt(np.mean((preds_c - dr_obs) ** 2))), 2),
            DR_bias_pct=round(float(np.mean(preds_c - dr_obs)), 2),
            DR_corr_r=round(float(np.corrcoef(dr_obs, preds_c)[0, 1]), 4),
            max_final_diff=float(f"{max_fd_c:.2e}"),
            max_mom_resid=float(f"{max_mr_c:.2e}"),
            max_tke_resid=float(f"{max_tk_c:.2e}"),
            max_fenep_resid=float(f"{max_fp_c:.2e}"),
            max_alpha_over_alpha_m=round(max_ar_c, 4),
            converged=all_conv_c,
        ))

    high_re_sweep = []
    for beta_v, wi_v, lp_v, tag in [
        (0.99,  15.0, 120.0, "Dilute LDR (1-b=0.01, Wi=15)"),
        (0.99,  60.0, 120.0, "Dilute HDR (1-b=0.01, Wi=60)"),
        (0.99, 200.0, 120.0, "Dilute MDR (1-b=0.01, Wi=200)"),
        (0.95,  15.0, 120.0, "Mod-c LDR (1-b=0.05, Wi=15)"),
        (0.95,  60.0, 120.0, "Mod-c HDR (1-b=0.05, Wi=60)"),
        (0.90,  15.0, 120.0, "High-c LDR (1-b=0.10, Wi=15)"),
        (0.90,  60.0, 120.0, "High-c HDR (1-b=0.10, Wi=60)"),
        (0.90, 200.0, 120.0, "High-c MDR (1-b=0.10, Wi=200)"),
    ]:
        s = solve_channel_1d(1000.0, wi_v, beta_v, lp_v, N_y=N_y)
        assert s["converged"], f"High-Re_tau solve did not converge for {tag}: {s['final_diff']}, {s['mom_resid']}"
        dr_same_rt = (1.0 - (s["U_b_N_same_Retau"] / s["U_b"]) ** 2) * 100.0
        high_re_sweep.append(dict(
            tag=tag, Re_tau=1000.0, beta=beta_v, Wi_tau=wi_v, L_p=lp_v,
            DR_pct=round(dr_same_rt, 1),
            y_el=round(s["y_el"], 1), y_el_vs_kN=round(s["y_el_vs_kN"], 1),
            y_el_vs_W=round(s["y_el_vs_W"], 1), y_el_vs_WN=round(s["y_el_vs_WN"], 1),
            y_peak_Eel=round(s["y_peak_Eel"], 1), y_peak_taup=round(s["y_peak_taup"], 1),
            y_peak_W=round(s["y_peak_W"], 1), y_rss_20=round(s["y_rss_20"], 1), y_rss_50=round(s["y_rss_50"], 1),
            rss_supp_pct=round(s["rss_supp_total_pct"], 1),
            frac_rss_outside_yel_pct=round(s["frac_rss_outside_yel_pct"], 1),
            frac_rss_outside_yel_kN_pct=round(s["frac_rss_outside_yel_kN_pct"], 1),
            frac_rss_outside_yel_W_pct=round(s["frac_rss_outside_yel_W_pct"], 1),
            frac_rss_outside_yel_WN_pct=round(s["frac_rss_outside_yel_WN_pct"], 1),
            k_over_E_at_rss20=round(s["k_over_E_at_rss20"], 2),
            W_over_E_at_rss20=round(s["W_over_E_at_rss20"], 2),
            E_el_max=round(s["E_el_max"], 2), k_p_max=round(s["k_p_max"], 2),
            C_xx_buf=round(s["C_xx_buf"], 1), C_yy_buf=round(s["C_yy_buf"], 2),
            C_kk_over_Lp2_max=round(s["C_kk_over_Lp2_max"], 4),
            n_iter=s["n_iter"],
            final_diff=float(f"{s['final_diff']:.2e}"),
            mom_resid=float(f"{s['mom_resid']:.2e}"),
            tke_resid=float(f"{s['tke_resid']:.2e}"),
            fenep_resid=float(f"{s['fenep_resid']:.2e}"),
            max_alpha_over_alpha_m=round(s["max_alpha_over_alpha_m"], 4),
            converged=s["converged"],
        ))

    # Sensitivity check of dilute Re_tau=1000 wall-normal mismatch at c_y=10.0 (best sampled Dallas RMSE)
    high_re_cy10_check = []
    for beta_v, wi_v, tag in [(0.99, 15.0, "Dilute LDR"), (0.99, 60.0, "Dilute HDR"), (0.99, 200.0, "Dilute MDR")]:
        s = solve_channel_1d(1000.0, wi_v, beta_v, 120.0, N_y=N_y, c_y=10.0)
        assert s["converged"]
        high_re_cy10_check.append(dict(
            tag=tag, c_y=10.0, DR_pct=round((1.0 - (s["U_b_N_same_Retau"] / s["U_b"]) ** 2) * 100.0, 1),
            y_el=round(s["y_el"], 1), y_el_vs_W=round(s["y_el_vs_W"], 1), y_rss_20=round(s["y_rss_20"], 1),
            frac_rss_outside_yel_pct=round(s["frac_rss_outside_yel_pct"], 1),
            frac_rss_outside_yel_W_pct=round(s["frac_rss_outside_yel_W_pct"], 1),
            final_diff=float(f"{s['final_diff']:.2e}"), mom_resid=float(f"{s['mom_resid']:.2e}"),
            tke_resid=float(f"{s['tke_resid']:.2e}"), fenep_resid=float(f"{s['fenep_resid']:.2e}"),
            max_alpha_over_alpha_m=round(s["max_alpha_over_alpha_m"], 4), converged=s["converged"],
        ))

    # Formal Grid Convergence Table (N_y = 200, 400, 800 [relied upon], 1600 [one step beyond])
    conv_table = []
    for ny in (200, 400, 800, 1600):
        s_d = solve_channel_1d(181.0, 35.0, 0.9, 120.0, N_y=ny)
        s_h = solve_channel_1d(1000.0, 60.0, 0.95, 120.0, N_y=ny)
        assert s_d["converged"] and s_h["converged"]
        conv_table.append(dict(
            N_y=ny,
            Re181_Ub=round(s_d["U_b"], 6), Re181_yel=round(s_d["y_el"], 3), Re181_yrss20=round(s_d["y_rss_20"], 3),
            Re181_out_pct=round(s_d["frac_rss_outside_yel_pct"], 3),
            Re181_final_diff=float(f"{s_d['final_diff']:.2e}"), Re181_mom_resid=float(f"{s_d['mom_resid']:.2e}"),
            Re181_tke_resid=float(f"{s_d['tke_resid']:.2e}"), Re181_fenep_resid=float(f"{s_d['fenep_resid']:.2e}"),
            Re181_max_alpha_over_alpha_m=round(s_d["max_alpha_over_alpha_m"], 4),
            Re1000_Ub=round(s_h["U_b"], 6), Re1000_yel=round(s_h["y_el"], 3), Re1000_yrss20=round(s_h["y_rss_20"], 3),
            Re1000_out_pct=round(s_h["frac_rss_outside_yel_pct"], 3),
            Re1000_final_diff=float(f"{s_h['final_diff']:.2e}"), Re1000_mom_resid=float(f"{s_h['mom_resid']:.2e}"),
            Re1000_tke_resid=float(f"{s_h['tke_resid']:.2e}"), Re1000_fenep_resid=float(f"{s_h['fenep_resid']:.2e}"),
            Re1000_max_alpha_over_alpha_m=round(s_h["max_alpha_over_alpha_m"], 4),
            converged=bool(s_d["converged"] and s_h["converged"]),
        ))

    all_fds = (
        [r["final_diff"] for r in dallas_results]
        + [r["max_final_diff"] for r in dallas_cal_scan]
        + [r["final_diff"] for r in high_re_sweep]
        + [r["final_diff"] for r in high_re_cy10_check]
        + [r["Re181_final_diff"] for r in conv_table]
        + [r["Re1000_final_diff"] for r in conv_table]
    )
    all_mrs = (
        [r["mom_resid"] for r in dallas_results]
        + [r["max_mom_resid"] for r in dallas_cal_scan]
        + [r["mom_resid"] for r in high_re_sweep]
        + [r["mom_resid"] for r in high_re_cy10_check]
        + [r["Re181_mom_resid"] for r in conv_table]
        + [r["Re1000_mom_resid"] for r in conv_table]
    )
    all_ars = (
        [r["max_alpha_over_alpha_m"] for r in dallas_results]
        + [r["max_alpha_over_alpha_m"] for r in dallas_cal_scan]
        + [r["max_alpha_over_alpha_m"] for r in high_re_sweep]
        + [r["max_alpha_over_alpha_m"] for r in high_re_cy10_check]
        + [r["Re181_max_alpha_over_alpha_m"] for r in conv_table]
        + [r["Re1000_max_alpha_over_alpha_m"] for r in conv_table]
    )
    all_tkes = (
        [r["tke_resid"] for r in dallas_results]
        + [r["max_tke_resid"] for r in dallas_cal_scan]
        + [r["tke_resid"] for r in high_re_sweep]
        + [r["tke_resid"] for r in high_re_cy10_check]
        + [r["Re181_tke_resid"] for r in conv_table]
        + [r["Re1000_tke_resid"] for r in conv_table]
    )
    all_feneps = (
        [r["fenep_resid"] for r in dallas_results]
        + [r["max_fenep_resid"] for r in dallas_cal_scan]
        + [r["fenep_resid"] for r in high_re_sweep]
        + [r["fenep_resid"] for r in high_re_cy10_check]
        + [r["Re181_fenep_resid"] for r in conv_table]
        + [r["Re1000_fenep_resid"] for r in conv_table]
    )
    all_conv = (
        all(r["converged"] for r in dallas_results)
        and all(r["converged"] for r in dallas_cal_scan)
        and all(r["converged"] for r in high_re_sweep)
        and all(r["converged"] for r in high_re_cy10_check)
        and all(r["converged"] for r in conv_table)
    )

    out = dict(
        limits=dict(
            uniaxial_Cxx_Wi0495=round(cxx_b, 2),
            uniaxial_Cxx_Wi0505=round(cxx_a, 1),
            newtonian_Ub_Re181=round(sol_newt["U_b"], 4),
            wi0_vs_newt_Ub_diff=float(f"{abs(sol_wi0['U_b'] - sol_newt['U_b']):.2e}"),
            max_final_diff=float(f"{max(all_fds):.2e}"),
            max_mom_resid=float(f"{max(all_mrs):.2e}"),
            max_tke_resid=float(f"{max(all_tkes):.2e}"),
            max_fenep_resid=float(f"{max(all_feneps):.2e}"),
            max_alpha_over_alpha_m=round(max(all_ars), 4),
            all_profiles_converged=all_conv,
        ),
        dallas_2010_benchmark=dict(
            n_cases=len(dallas_results),
            c_y=C_Y_TURB,
            a_y=A_Y_SAT,
            DR_rmse_pct=round(dallas_rmse, 2),
            DR_bias_pct=round(dallas_bias, 2),
            DR_corr_r=round(dallas_r, 4),
            cases=dallas_results,
            calibration_scan=dallas_cal_scan,
        ),
        high_Re_tau_1000_sweep=high_re_sweep,
        high_Re_tau_1000_cy10_sensitivity=high_re_cy10_check,
        grid_convergence=conv_table,
    )

    if verbose:
        print("=== PART 3: WALL-NORMAL ELASTIC CUTOFF vs REYNOLDS STRESS TEST (iii) ===")
        print("Limits:", out["limits"])
        print(f"\n--- Benchmark vs Dallas, Vassilicos & Hewitt (2010 Table 1, n={len(dallas_results)}): RMSE={dallas_rmse:.2f}%, r={dallas_r:.4f} ---")
        for r in dallas_results:
            print(
                f"  Case {r['case']:2s} (We0={r['We_tau0']:5.1f} Lp={r['L_p']:3.0f}): "
                f"DR dns={r['DR_dns_pct']:4.1f}% pred={r['DR_pred_pct']:4.1f}% | "
                f"y_el+={r['y_el']:5.1f} (kN:{r['y_el_vs_kN']:5.1f}, pkE={r['y_peak_Eel']:4.1f}, pkTauP={r['y_peak_taup']:4.1f}) vs "
                f"y_RSS20+={r['y_rss_20']:5.1f} | RSS_out_yel={r['frac_rss_outside_yel_pct']:5.1f}% (kN:{r['frac_rss_outside_yel_kN_pct']:5.1f}%) | "
                f"Cxx/Cyy={r['C_xx_buf']:6.1f}/{r['C_yy_buf']:4.1f} Ckk/L2={r['C_kk_over_Lp2_max']:.3f}"
            )
        print("\n--- Dallas Calibration Scan (converged uncapped, N_y=400) ---")
        for cs in dallas_cal_scan:
            print(f"  c_y={cs['c_y']:4.1f}, a_y={cs['a_y']:.2f}: RMSE={cs['DR_rmse_pct']:5.2f}%, bias={cs['DR_bias_pct']:+5.2f}%, r={cs['DR_corr_r']:.4f}, max_fp={cs['max_final_diff']:.1e}, max_mom={cs['max_mom_resid']:.1e}, max_a/am={cs['max_alpha_over_alpha_m']:.3f}")
        print("\n--- High-Re_tau = 1000 Diagnostic Sweep ---")
        for r in high_re_sweep:
            print(
                f"  {r['tag']:30s}: DR={r['DR_pct']:4.1f}% | y_el+={r['y_el']:5.1f} (kN:{r['y_el_vs_kN']:5.1f}, pkE={r['y_peak_Eel']:4.1f}, pkTauP={r['y_peak_taup']:4.1f}) "
                f"vs y_RSS20+={r['y_rss_20']:5.1f} y_RSS50+={r['y_rss_50']:5.1f} | RSS_out_yel={r['frac_rss_outside_yel_pct']:5.1f}% (kN:{r['frac_rss_outside_yel_kN_pct']:5.1f}%) | "
                f"Cxx/Cyy={r['C_xx_buf']:6.1f}/{r['C_yy_buf']:4.1f}"
            )
        print("\n--- Grid Convergence (N_y = 200 -> 1600) ---")
        for c in conv_table:
            print(f"  N_y={c['N_y']:4d}: Re181 Ub={c['Re181_Ub']:.6f} y_el={c['Re181_yel']:6.3f} y_rss20={c['Re181_yrss20']:6.3f} out={c['Re181_out_pct']:6.3f}% | Re1000 Ub={c['Re1000_Ub']:.6f} y_el={c['Re1000_yel']:6.3f} y_rss20={c['Re1000_yrss20']:6.3f} out={c['Re1000_out_pct']:6.3f}%")

    return out


if __name__ == "__main__":
    run_part3(verbose=True)

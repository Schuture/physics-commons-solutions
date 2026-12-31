#!/usr/bin/env python3
"""
Exact analytical steady-state linearization (q=0 sign-reversal theorem),
operator-splitting decomposition (cancellation vs fragmentation vs SSD quenching),
fixed-step RK4 order verification, and power-law AR dispersal test against
Noble et al. (2026, arXiv:2607.15859) smooth double-power-law slope trends
(alpha ~ -1.8..-1.7 cycle-invariant; beta flattening from -3.0 at min to -2.0 at max).
"""
import importlib.util
import json
import os
import time
import numpy as np
import pandas as pd

BASE_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
CODE_DIR = os.path.join(BASE_DIR, "code")
DATA_DIR = os.path.join(BASE_DIR, "data")

# Import SmoluchowskiQS and fit_smooth_dpl from 01_smoluchowski_model.py
spec = importlib.util.spec_from_file_location("smol01", os.path.join(CODE_DIR, "01_smoluchowski_model.py"))
smol01 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(smol01)
SmoluchowskiQS = smol01.SmoluchowskiQS
fit_smooth_dpl = smol01.fit_smooth_dpl


def exact_jacobian(m, n):
    """Exact analytical Jacobian J[k, j] = d(rhs_k)/d(n_j) for SmoluchowskiQS."""
    N = m.N
    J = m.frag_mat.copy() - np.diag(m.sink)
    # 1. Merging: loss = n_k (K @ n)_k, gain = sum_{i,j} 0.5 K_ij n_i n_j W_m[k, i, j]
    # Since K is symmetric and W_m is symmetric in (i,j), d(gain_k)/d(n_j) = sum_i K_ij n_i W_m[k, i, j]
    J -= np.diag(m.K @ n) + n[:, None] * m.K
    # Add gain_m contribution column by column (fast vectorized bincount over N)
    # Wait: gain_m for perturbation e_j has weight Kn_j[i] = K[i,j]*n[i]
    for j in range(N):
        w = m.K[:, j] * n
        lo = m.m_lo[:, j]
        wh = m.m_w[:, j]
        wl = 1.0 - wh
        J[:, j] += (np.bincount(lo, weights=w * wl, minlength=N)
                    + np.bincount(lo + 1, weights=w * wh, minlength=N))

    # 2. Cancellation: loss_c = n_k (K_c @ n)_k, gain_c = sum_{i>j} K_c[i,j] n_i n_j W_c[k, i, j]
    J -= np.diag(m.K_c @ n) + n[:, None] * m.K_c
    # d(sum_{i>j} K_c[i,j] n_i n_j W_c[k,i,j]) / d(n_p):
    #   for i=p > j: weight K_c[p,j]*n[j] at (p, j)
    #   for j=p < i: weight K_c[i,p]*n[i] at (i, p)
    for p in range(N):
        # row p, cols j < p
        if p > 0:
            w = m.K_c[p, :p] * n[:p]
            below = m.c_below[p, :p]
            wab = np.where(~below, w, 0.0)
            lo = m.c_lo[p, :p]
            wh = m.c_w[p, :p]
            J[:, p] += (np.bincount(lo, weights=wab * (1.0 - wh), minlength=N)
                        + np.bincount(lo + 1, weights=wab * wh, minlength=N))
            J[0, p] += float(np.sum(w * m.c_below_fac[p, :p]))
        # col p, rows i > p
        if p + 1 < N:
            w = m.K_c[p + 1:, p] * n[p + 1:]
            below = m.c_below[p + 1:, p]
            wab = np.where(~below, w, 0.0)
            lo = m.c_lo[p + 1:, p]
            wh = m.c_w[p + 1:, p]
            J[:, p] += (np.bincount(lo, weights=wab * (1.0 - wh), minlength=N)
                        + np.bincount(lo + 1, weights=wab * wh, minlength=N))
            J[0, p] += float(np.sum(w * m.c_below_fac[p + 1:, p]))
    return J


def solve_steady_newton(m, S_ext, n_init=None, max_iter=60, tol=1e-12):
    """Damped Newton solver to machine-precision steady state rhs(n, S_ext) = 0."""
    if n_init is None:
        n = np.zeros(m.N)
        for _ in range(400):
            n = m.step_rk4(n, S_ext, 5.0)
    else:
        n = n_init.copy()
    s_norm = max(float(np.linalg.norm(S_ext)), 1e-30)
    for it in range(max_iter):
        f = m.rhs(n, S_ext)
        rel = float(np.linalg.norm(f)) / s_norm
        if rel < tol:
            return n, it, rel
        J = exact_jacobian(m, n)
        dn = np.linalg.solve(J, -f)
        # Backtracking line search preserving positivity
        alpha = 1.0
        for _ in range(20):
            nt = np.maximum(n + alpha * dn, 0.0)
            if float(np.linalg.norm(m.rhs(nt, S_ext))) < float(np.linalg.norm(f)):
                n = nt
                break
            alpha *= 0.5
        else:
            n = np.maximum(n + alpha * dn, 0.0)
    f = m.rhs(n, S_ext)
    return n, max_iter, float(np.linalg.norm(f)) / s_norm


def rk4_fixed(m, n, S_ext, h):
    k1 = m.rhs(n, S_ext)
    k2 = m.rhs(n + 0.5 * h * k1, S_ext)
    k3 = m.rhs(n + 0.5 * h * k2, S_ext)
    k4 = m.rhs(n + h * k3, S_ext)
    return np.maximum(n + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4), 0.0)


def run_powerlaw_case(name, base_kw, F_ssd, ssd_cfg, F_ar, ar_cfg, phi_lo_fit=1e18, phi_hi_fit=2e21):
    """Test steady-state solar min (act=0) vs max (act=1) with q=0 and smooth DPL fits."""
    m = SmoluchowskiQS(**base_kw)
    if ssd_cfg[0] == "gauss":
        S_ssd = m.make_source(F_ssd, ssd_cfg[1], ssd_cfg[2])
    else:
        S_ssd = m.make_source(F_ssd, ssd_cfg[1], ssd_cfg[2], power_slope=ssd_cfg[3])
    if ar_cfg[0] == "gauss":
        S_ar = m.make_source(F_ar, ar_cfg[1], ar_cfg[2])
    else:
        S_ar = m.make_source(F_ar, ar_cfg[1], ar_cfg[2], power_slope=ar_cfg[3])

    n_min, it0, r0 = solve_steady_newton(m, S_ssd)
    n_max, it1, r1 = solve_steady_newton(m, S_ssd + S_ar, n_init=n_min)
    f_min = 2.0 * n_min * m.phi
    f_max = 2.0 * n_max * m.phi
    tot_min = float(np.sum(f_min) / 1e23)
    tot_max = float(np.sum(f_max) / 1e23)
    w42 = m.phi <= 4.2e20
    tot_min_qr42 = float(np.sum(f_min[w42]) / 1e23)
    tot_max_qr42 = float(np.sum(f_max[w42]) / 1e23)
    rel = (f_max - f_min) / np.maximum(f_min, 1e-30)

    # Crossover Phi_c above 1e18 Mx
    phi_c = np.nan
    idx = np.flatnonzero(m.phi >= 1e18)
    for k in range(len(idx) - 1):
        i0, i1 = idx[k], idx[k + 1]
        if rel[i0] < 0 and rel[i1] >= 0:
            w = -rel[i0] / (rel[i1] - rel[i0])
            phi_c = float(np.exp(np.log(m.phi[i0]) * (1 - w) + np.log(m.phi[i1]) * w))
            break
    anti = (rel < 0) & (m.phi >= 1e17) & (m.phi <= 1e21)
    inph = (rel > 0) & (m.phi >= 1e17) & (m.phi <= 1e21)
    anti_chg = 100.0 * float((np.sum(f_max[anti]) - np.sum(f_min[anti])) / max(np.sum(f_min[anti]), 1e-30)) if np.any(anti) else 0.0
    anti_r_jin = 100.0 * float((np.sum(f_min[anti]) - np.sum(f_max[anti])) / max(np.sum(f_max[anti]), 1e-30)) if np.any(anti) else 0.0
    inph_chg = 100.0 * float((np.sum(f_max[inph]) - np.sum(f_min[inph])) / max(np.sum(f_min[inph]), 1e-30)) if np.any(inph) else 0.0

    dpl_min = fit_smooth_dpl(m.phi, n_min, m.dlog, phi_lo=phi_lo_fit, phi_hi=phi_hi_fit)
    dpl_max = fit_smooth_dpl(m.phi, n_max, m.dlog, phi_lo=phi_lo_fit, phi_hi=phi_hi_fit)

    # Also compute exact local log-slope d ln(dN/dPhi) / d ln(Phi) at 3e18 and 3e20 Mx
    p_min = 2.0 * n_min / (m.phi * m.dlog)
    p_max = 2.0 * n_max / (m.phi * m.dlog)
    sl_min = np.gradient(np.log(np.maximum(p_min, 1e-60)), np.log(m.phi))
    sl_max = np.gradient(np.log(np.maximum(p_max, 1e-60)), np.log(m.phi))
    i_lo = int(np.argmin(np.abs(m.phi - 3e18)))
    i_hi = int(np.argmin(np.abs(m.phi - 3e20)))
    return {
        "case": name, "res_min": r0, "res_max": r1,
        "tot_min_1e23": tot_min, "tot_max_1e23": tot_max, "tot_ratio": tot_max / tot_min,
        "tot_min_qr42_1e23": tot_min_qr42, "tot_max_qr42_1e23": tot_max_qr42,
        "tot_ratio_qr42": tot_max_qr42 / max(tot_min_qr42, 1e-30),
        "phi_c_Mx": phi_c, "anti_chg_pct": anti_chg, "anti_r_jin_pct": anti_r_jin, "inph_chg_pct": inph_chg,
        "alpha_min": dpl_min["alpha"], "alpha_max": dpl_max["alpha"],
        "beta_min": dpl_min["beta"], "beta_max": dpl_max["beta"],
        "xc_min_Mx": dpl_min["xc_Mx"], "xc_max_Mx": dpl_max["xc_Mx"],
        "loc_3e18_min": float(sl_min[i_lo]), "loc_3e18_max": float(sl_max[i_lo]),
        "loc_3e20_min": float(sl_min[i_hi]), "loc_3e20_max": float(sl_max[i_hi]),
        "phi": m.phi, "n_min": n_min, "n_max": n_max, "rel": rel,
    }


def main():
    t0 = time.time()
    base_kw = dict(n_bins=80, phi_min=1e17, phi_max=1e22,
                   K0=1.2e-4, kernel_p=0.5, can_ratio=1.0,
                   nu_f0=0.40, gamma_f=0.35, phi_f_ref=1e19,
                   tau_diff0=35.0, phi_diff_ref=1.5e21, diff_p=0.5)
    F_ssd = 4.0e22
    F_ar = 3.5e22
    m = SmoluchowskiQS(**base_kw)
    S_ssd = m.make_source(F_ssd, 17.8, 0.35)
    S_ar = m.make_source(F_ar, 20.1, 0.45)

    # 1. Exact steady state & analytical Jacobian verification
    n0, it0, res0 = solve_steady_newton(m, S_ssd)
    J = exact_jacobian(m, n0)
    # Central finite-difference Jacobian check on 10 representative bins
    eps = 1e-6
    fd_errs = []
    for j in range(0, m.N, 8):
        dj = np.zeros(m.N)
        dj[j] = eps * max(n0[j], 1.0)
        jcol_fd = (m.rhs(n0 + dj, S_ssd) - m.rhs(n0 - dj, S_ssd)) / (2.0 * dj[j])
        err = np.linalg.norm(J[:, j] - jcol_fd) / max(np.linalg.norm(jcol_fd), 1e-30)
        fd_errs.append(float(err))
    max_j_err = max(fd_errs)
    eigs = np.linalg.eigvals(J)
    max_re_eig = float(np.max(np.real(eigs)))
    print(f"[NEWTON] steady state iter={it0}, rel_res={res0:.2e}, F_QS(act=0)={2*np.sum(n0*m.phi)/1e23:.4f}e23 Mx")
    print(f"[JACOBIAN] max FD err={max_j_err:.2e}, max Re(eig(J))={max_re_eig:.4e} day^-1 (linearly stable={max_re_eig < 0})")

    # 2. Exact q=0 linear response decomposition: dn/d(act) = (-J)^-1 S_ar - (q/b_sat) (-J)^-1 S_ssd
    v_ar = np.linalg.solve(-J, S_ar)
    v_ssd = np.linalg.solve(-J, S_ssd)
    # Crossover of pure AR dispersal + cancellation mode (q=0!)
    rel_lin_ar = v_ar / np.maximum(n0, 1e-30)
    phi_c_lin = np.nan
    idx = np.flatnonzero(m.phi >= 1e18)
    for k in range(len(idx) - 1):
        i0, i1 = idx[k], idx[k + 1]
        if rel_lin_ar[i0] < 0 and rel_lin_ar[i1] >= 0:
            w = -rel_lin_ar[i0] / (rel_lin_ar[i1] - rel_lin_ar[i0])
            phi_c_lin = float(np.exp(np.log(m.phi[i0]) * (1 - w) + np.log(m.phi[i1]) * w))
            break
    # Also decompose rhs perturbation at solar min caused by v_ar > 0 in high-flux tail (Phi > Phi_c):
    # Direct loss rate on small bins from cancellation with high-flux AR debris vs frag gain from high-flux debris!
    hi_mask = m.phi >= phi_c_lin
    v_ar_hi = np.where(hi_mask, np.maximum(v_ar, 0.0), 0.0)
    cancel_scav = -n0 * (m.K_c @ v_ar_hi)     # direct loss on small bins from high-flux AR debris
    # Direct fragmentation feed into each bin from v_ar_hi
    frag_feed = m.frag_mat @ v_ar_hi
    # Compare ratio at representative weak-network flux (3e18 Mx)
    i3 = int(np.argmin(np.abs(m.phi - 3e18)))
    i1 = int(np.argmin(np.abs(m.phi - 1e18)))
    # Note: also include cancellation residual feed from hi_mask!
    res_feed = np.zeros(m.N)
    for i in np.flatnonzero(hi_mask):
        for j in range(i):
            r = m.K_c[i, j] * v_ar_hi[i] * n0[j]
            if m.c_below[i, j]:
                res_feed[0] += r * m.c_below_fac[i, j]
            else:
                lo, wh = m.c_lo[i, j], m.c_w[i, j]
                res_feed[lo] += r * (1.0 - wh)
                res_feed[lo + 1] += r * wh
    # Same-polarity merge drain on small bins due to absorbing into high-flux elements!
    merge_scav = -n0 * (m.K @ v_ar_hi)
    print(f"[LINEAR q=0] Phi_c_lin={phi_c_lin:.3e} Mx | min rel_lin_ar={rel_lin_ar[idx].min():.3f} | "
          f"at 3e18 Mx: cancel_scav={cancel_scav[i3]:.3e}, merge_scav={merge_scav[i3]:.3e}, "
          f"frag_feed={frag_feed[i3]:.3e}, res_feed={res_feed[i3]:.3e} (net={(cancel_scav+merge_scav+frag_feed+res_feed)[i3]:.3e})")
    print(f"             at 1e18 Mx: cancel_scav={cancel_scav[i1]:.3e}, merge_scav={merge_scav[i1]:.3e}, "
          f"frag_feed={frag_feed[i1]:.3e}, res_feed={res_feed[i1]:.3e} (net={(cancel_scav+merge_scav+frag_feed+res_feed)[i1]:.3e})")

    # Ablate cancellation in linear response (can_ratio = 0!)
    kw_nocan = dict(base_kw); kw_nocan["can_ratio"] = 0.0
    m0c = SmoluchowskiQS(**kw_nocan)
    S_ssd0 = m0c.make_source(F_ssd, 17.8, 0.35)
    S_ar0 = m0c.make_source(F_ar, 20.1, 0.45)
    n0c, _, r0c = solve_steady_newton(m0c, S_ssd0)
    J0c = exact_jacobian(m0c, n0c)
    v_ar_0c = np.linalg.solve(-J0c, S_ar0)
    rel_lin_0c = v_ar_0c / np.maximum(n0c, 1e-30)
    print(f"[LINEAR can_ratio=0] min rel_lin_ar={rel_lin_0c[idx].min():+.3f}, max={rel_lin_0c[idx].max():+.3f} "
          f"(any negative={bool(np.any(rel_lin_0c[idx] < 0))}, res={r0c:.2e})")

    # Notice! Does merge_scav alone create a negative dip when can_ratio=0? Save full table!
    pd.DataFrame({
        "phi_Mx": m.phi, "n0_min": n0, "v_ar_lin": v_ar, "v_ssd_lin": v_ssd,
        "rel_lin_ar_q0": rel_lin_ar, "rel_lin_ssd": v_ssd / np.maximum(n0, 1e-30),
        "cancel_scav_from_hi": cancel_scav, "merge_scav_from_hi": merge_scav,
        "frag_feed_from_hi": frag_feed, "cancel_res_feed_from_hi": res_feed,
        "rel_lin_ar_can0": rel_lin_0c,
    }).to_csv(os.path.join(DATA_DIR, "analytical_linear_response.csv"), index=False)

    # 3. Linear flux-loss prediction for q=0 antiphase amplitude + compare to can_ratio=0 & nonlinear sweep
    anti_m = (rel_lin_ar < 0) & (m.phi <= 1e21)
    dF_anti_ar = float(2.0 * np.sum(v_ar[anti_m] * m.phi[anti_m]))
    dF_anti_ssd = float(2.0 * np.sum(v_ssd[anti_m] * m.phi[anti_m]))
    F_anti_0 = float(2.0 * np.sum(n0[anti_m] * m.phi[anti_m]))
    # Linearized sensitivity per unit act (b_sat=0.8)
    s_ar_pct = 100.0 * dF_anti_ar / F_anti_0
    s_ssd_pct = 100.0 * dF_anti_ssd / F_anti_0
    print(f"[LINEAR BUDGET] F_anti_0={F_anti_0/1e23:.3f}e23 Mx | dF_anti/d(act) at q=0: {s_ar_pct:+.1f}% | "
          f"-dF_anti_ssd/F_anti_0 / b_sat: {-s_ssd_pct/0.8:+.1f}% per unit q")

    # 4. Fixed-step RK4 O(h^4) order verification (60-day transient from n0 with act=0.5 step)
    S_step = S_ssd + 0.5 * S_ar
    def advance(h, T=20.0):
        y = n0.copy()
        ns = int(round(T / h))
        for _ in range(ns):
            y = rk4_fixed(m, y, S_step, h)
        return y
    y_ref = advance(0.025)
    rk_rows = []
    for h in [0.4, 0.2, 0.1, 0.05]:
        yh = advance(h)
        err = float(np.linalg.norm((yh - y_ref) * m.phi) / np.linalg.norm(y_ref * m.phi))
        rk_rows.append({"h_days": h, "rel_L2_flux_err": err})
    for i in range(len(rk_rows) - 1):
        rk_rows[i]["obs_order"] = float(np.log2(rk_rows[i]["rel_L2_flux_err"] / rk_rows[i + 1]["rel_L2_flux_err"]))
    print("[RK4 FIXED-STEP ORDER]")
    for r in rk_rows:
        print(" ", r)
    pd.DataFrame(rk_rows).to_csv(os.path.join(DATA_DIR, "rk4_order_check.csv"), index=False)

    # 5. Test power-law AR dispersal & DPL window to diagnose Noble+2026 beta (-3.0 -> -2.0) & alpha (~ -1.75)
    print("\n[POWER-LAW AR & DPL WINDOW TEST] (q=0, act=0 vs act=1 steady states):")
    pl_cases = [
        ("gauss_base_fit5e17", base_kw, F_ssd, ("gauss", 17.8, 0.35), F_ar, ("gauss", 20.1, 0.45), 5e17, 1e21),
        ("gauss_base_fit1e18", base_kw, F_ssd, ("gauss", 17.8, 0.35), F_ar, ("gauss", 20.1, 0.45), 1e18, 1e21),
        ("pl_ar_m2.0_fit1e18", base_kw, F_ssd, ("gauss", 17.6, 0.30), F_ar, ("pl", 19.3, 21.8, -2.0), 1e18, 2e21),
        ("pl_ar_m1.8_fit1e18", base_kw, F_ssd, ("gauss", 17.6, 0.30), F_ar, ("pl", 19.3, 21.8, -1.8), 1e18, 2e21),
        ("pl_ar_m2.0_F7e22",   base_kw, F_ssd, ("gauss", 17.6, 0.30), 7.0e22, ("pl", 19.3, 21.8, -2.0), 1e18, 2e21),
        ("pl_both_m1.75_m1.9", base_kw, F_ssd, ("pl", 17.1, 18.6, -1.75), 5.0e22, ("pl", 19.3, 21.8, -1.9), 1e18, 2e21),
    ]
    pl_rows = []
    saved_pl = {}
    for args in pl_cases:
        res = run_powerlaw_case(*args)
        saved_pl[args[0]] = res
        row = {k: v for k, v in res.items() if np.isscalar(v) or isinstance(v, (str, float, int))}
        pl_rows.append(row)
        print(f"  {res['case']:20s}: F=[{res['tot_min_1e23']:.2f},{res['tot_max_1e23']:.2f}]e23 ({res['tot_ratio']:.2f}x; qr42 {res['tot_ratio_qr42']:.2f}x) | "
              f"Phi_c={res['phi_c_Mx']:.2e} | anti={res['anti_chg_pct']:+6.1f}% | "
              f"alpha=[{res['alpha_min']:.2f}->{res['alpha_max']:.2f}] beta=[{res['beta_min']:.2f}->{res['beta_max']:.2f}] "
              f"loc3e20=[{res['loc_3e20_min']:.2f}->{res['loc_3e20_max']:.2f}]")
    pd.DataFrame(pl_rows).to_csv(os.path.join(DATA_DIR, "powerlaw_ar_test.csv"), index=False)

    # 5b. Exact K0 * S scaling invariance verification (factor-of-3 sweep in steady state & linear response)
    k0s_scaling = []
    for tag, kfac, sfac in [("K0/3", 1.0/3.0, 1.0), ("base", 1.0, 1.0), ("3*K0", 3.0, 1.0),
                            ("S/3", 1.0, 1.0/3.0), ("3*S", 1.0, 3.0), ("3*K0_and_S/3", 3.0, 1.0/3.0)]:
        kw = dict(base_kw); kw["K0"] = base_kw["K0"] * kfac
        ms = SmoluchowskiQS(**kw)
        Ss = ms.make_source(F_ssd * sfac, 17.8, 0.35)
        Sa = ms.make_source(F_ar * sfac, 20.1, 0.45)
        ns0, _, _ = solve_steady_newton(ms, Ss)
        ns1, _, _ = solve_steady_newton(ms, Ss + Sa, n_init=ns0)
        rel_s = (ns1 - ns0) / np.maximum(ns0, 1e-30)
        pc_s = np.nan
        for k in range(len(idx) - 1):
            j0, j1 = idx[k], idx[k + 1]
            if rel_s[j0] < 0 and rel_s[j1] >= 0:
                w = -rel_s[j0] / (rel_s[j1] - rel_s[j0])
                pc_s = float(np.exp(np.log(ms.phi[j0]) * (1 - w) + np.log(ms.phi[j1]) * w))
                break
        Js = exact_jacobian(ms, ns0)
        vs = np.linalg.solve(-Js, Sa)
        rls = vs / np.maximum(ns0, 1e-30)
        pc_l = np.nan
        for k in range(len(idx) - 1):
            j0, j1 = idx[k], idx[k + 1]
            if rls[j0] < 0 and rls[j1] >= 0:
                w = -rls[j0] / (rls[j1] - rls[j0])
                pc_l = float(np.exp(np.log(ms.phi[j0]) * (1 - w) + np.log(ms.phi[j1]) * w))
                break
        k0s_scaling.append({
            "tag": tag, "K0_fac": kfac, "S_fac": sfac,
            "phi_c_steady_Mx": pc_s, "phi_c_lin_Mx": pc_l,
            "F0_1e23": float(2.0 * np.sum(ns0 * ms.phi) / 1e23),
            "F1_1e23": float(2.0 * np.sum(ns1 * ms.phi) / 1e23),
        })
    print("\n[EXACT K0*S SCALING CHECK (steady a=0->1 & linear)]:")
    for r in k0s_scaling:
        print(f"  {r['tag']:12s}: Phi_c_steady={r['phi_c_steady_Mx']:.3e} Phi_c_lin={r['phi_c_lin_Mx']:.3e} F=[{r['F0_1e23']:.3f},{r['F1_1e23']:.3f}]e23")

    # Save JSON summary of analytical diagnostics
    summary = {
        "newton_iter": it0, "newton_rel_res": res0,
        "F_QS_act0_1e23": float(2.0 * np.sum(n0 * m.phi) / 1e23),
        "jacobian_max_fd_rel_err": max_j_err,
        "jacobian_max_re_eig_per_day": max_re_eig,
        "phi_c_lin_Mx": phi_c_lin,
        "min_rel_lin_ar_q0": float(rel_lin_ar[idx].min()),
        "min_rel_lin_ar_can0": float(rel_lin_0c[idx].min()),
        "any_neg_can0": bool(np.any(rel_lin_0c[idx] < 0)),
        "linear_dF_anti_ar_pct_per_act": s_ar_pct,
        "linear_dF_anti_ssd_pct_per_q_at_bsat08": -s_ssd_pct / 0.8,
        "at_3e18_cancel_scav": float(cancel_scav[i3]),
        "at_3e18_merge_scav": float(merge_scav[i3]),
        "at_3e18_frag_feed": float(frag_feed[i3]),
        "at_3e18_res_feed": float(res_feed[i3]),
        "at_1e18_cancel_scav": float(cancel_scav[i1]),
        "at_1e18_merge_scav": float(merge_scav[i1]),
        "at_1e18_frag_feed": float(frag_feed[i1]),
        "at_1e18_res_feed": float(res_feed[i1]),
        "k0s_scaling_check": k0s_scaling,
        "runtime_s": float(time.time() - t0),
    }
    # Preserve interior FD check if already written by 05_resolution_shift_test.py
    asum_path = os.path.join(DATA_DIR, "analytical_summary.json")
    if os.path.exists(asum_path):
        prev = json.load(open(asum_path))
        if "jacobian_interior_fd_check" in prev:
            summary["jacobian_interior_fd_check"] = prev["jacobian_interior_fd_check"]
    with open(asum_path, "w") as f:
        json.dump(summary, f, indent=2)

    # Save pl_ar_m2.0_F7e22 profile for optional plotting
    pr = saved_pl["pl_ar_m2.0_F7e22"]
    np.savez_compressed(os.path.join(DATA_DIR, "powerlaw_ar_profile.npz"),
                        phi=pr["phi"], dlog=m.dlog, n_min=pr["n_min"], n_max=pr["n_max"], rel=pr["rel"])
    print(f"Done in {time.time()-t0:.2f}s!")


if __name__ == "__main__":
    main()

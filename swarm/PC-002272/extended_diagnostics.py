#!/usr/bin/env python3
"""
Extended scientific diagnostics for PC-002272:
  1. Finite three-body ejection-probability sensitivity (lambda in {0, 3, 10, inf}
     in arXiv:2404.08416 Eqs. 75, 77-80) on both baryon-viable BHL_edd01 and
     extreme-sensitivity BHL_edd1.
  2. Continuous lambda_Edd in [0.02, 1.0] baryon-viability and pure-coupling
     transition scan across benchmark (M_{c,N}, sigma) points.
  3. Explicit 2D source-mass differential merger-rate density
     d^2 R_early(z=0) / (d ln m1 d ln m2) and mass-ratio (q = m2/m1) statistics
     comparing Model A, matched separable B_matched(z7), and coupled Model C.

Outputs:
  results/extended_diagnostics.json
  figures/R_m1_m2_and_lambda_scan.png
"""
from __future__ import annotations
import json, math, time, sys
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE))
import pbh_coupled_solver as S

OUT = BASE / "results"
FIGS = BASE / "figures"


# ---------------------------------------------------------------------------
# 1. Exact Finite-lambda F_bar_lambda(m1, m2) (arXiv:2404.08416 Eqs. 75, 77-80)
# ---------------------------------------------------------------------------
def compute_Fbar_lambda(m_i: np.ndarray, m_mean_i: float, sigma: float,
                        M_cN: float, lam: float = math.inf, n_gl: int = 64) -> np.ndarray:
    """
    Evaluate symmetrized F_bar_lambda(m1, m2) for ejection probability
    p_i(m_a, m_b, m_c) proportional to exp(-lam * m_i / (m_a + m_b + m_c)):
      F_bar_lam(m1, m2) = int_0^inf (dn(m)/n) p_ej(m | m, m1, m2)
                          * [F(m, m1, m2) + F(m, m2, m1) + F(m1, m2, m)].
    Splits quadrature at u_min = min(u1, u2) so sharp transitions are exact.
    For lam = inf, reduces identically to compute_Fbar_matrix (lightest ejected).
    For lam = 0, gives equal ejection probability p_ej = 1/3.
    """
    if not math.isfinite(lam):
        return S.compute_Fbar_matrix(m_i, m_mean_i, sigma, M_cN, n_gl=n_gl)
    n_m = len(m_i)
    if sigma < 1e-4 or n_m == 1:
        return np.ones((n_m, n_m), dtype=float)

    u_i = np.log(m_i / M_cN)
    x_i = np.exp(u_i)
    m_ratio = m_mean_i / M_cN
    u_lo, u_hi_all = -10.0 * sigma, 10.0 * sigma
    gl_x, gl_w = np.polynomial.legendre.leggauss(n_gl)
    inv_norm = 1.0 / (math.sqrt(2.0 * math.pi) * sigma)

    Fbar = np.zeros((n_m, n_m), dtype=float)
    for k in range(n_m):
        u_split = float(u_i[k])
        # Build 2-panel Gauss-Legendre nodes on [u_lo, u_split] and [u_split, u_hi_all]
        u_list, w_list = [], []
        for a_u, b_u in [(u_lo, u_split), (u_split, u_hi_all)]:
            if b_u > a_u:
                half = 0.5 * (b_u - a_u)
                mid = 0.5 * (a_u + b_u)
                uq = mid + half * gl_x
                wq = half * gl_w * np.exp(-0.5 * (uq / sigma)**2) * inv_norm
                u_list.append(uq)
                w_list.append(wq)
        u_q = np.concatenate(u_list)
        w_q = np.concatenate(w_list)
        x_q = np.exp(u_q)  # (Q,)

        x1 = x_i[k]
        x2 = x_i[k:, None]  # (n_m - k, 1)
        xq = x_q[None, :]   # (1, Q)
        s_tot = xq + x1 + x2
        # Stable softmax denominator: 1 + exp(-lam*(x1-xq)/s) + exp(-lam*(x2-xq)/s)
        e1 = np.exp(np.clip(-lam * (x1 - xq) / s_tot, -700.0, 700.0))
        e2 = np.exp(np.clip(-lam * (x2 - xq) / s_tot, -700.0, 700.0))
        p_ej = 1.0 / (1.0 + e1 + e2)
        integ = p_ej * (
            S.F3_kernel(xq, x1, x2, m_ratio)
            + S.F3_kernel(xq, x2, x1, m_ratio)
            + S.F3_kernel(x1, x2, xq, m_ratio)
        )
        vals = integ @ w_q
        Fbar[k, k:] = vals
        Fbar[k:, k] = vals
    return Fbar


def expected_detections_custom_Fbar(evo: dict, vt_pack, Fbar_mat: np.ndarray, torque_on: bool = True):
    """Evaluate expected detections with a custom F_bar matrix (for finite-lambda audit)."""
    lm_tab, z_vt, dz_vt, vt_z, _, (lm0, inv_dlm, n_tab) = vt_pack
    z_grid = evo["z_grid"]; w_N = evo["w_N"]; m_i = evo["m_i"]; f_i = evo["f_i"]
    cohorts_dF = evo["cohorts_dF"]; cohorts_m = evo["cohorts_m"]; cohorts_z = evo["cohorts_z"]
    torque_exp = evo["torque_exp"] if torque_on else 0.0

    G_i = np.ones((len(m_i), len(m_i)), dtype=float)
    pair_w = w_N[:, None] * w_N[None, :]
    m1_i = m_i[:, None]; m2_i = m_i[None, :]
    M_i = m1_i + m2_i
    eta_i = (m1_i * m2_i) / (M_i * M_i)
    m_mean_i = float(evo["m_mean_i"]); m2_mean_i = float(evo["m2_mean_i"])
    psi_w_i = pair_w * (m1_i * m2_i) / (m_mean_i**2)
    s1_i = S.S1_matrix(M_i, m_mean_i, m2_mean_i, f_i, G_i)
    base_e2_w = 1.6e6 * (f_i**(53.0 / 37.0)) * (M_i**(-32.0 / 37.0)) * (eta_i**(-34.0 / 37.0)) * s1_i * psi_w_i
    exp_M3 = 179.0 / 259.0 - 2122.0 / 333.0
    K3_pref = 7.9e4 * 4.0 * (9.0 / 19.0)
    base_e3_w = (
        K3_pref * (f_i**(144.0 / 259.0 + 47.0 / 37.0)) * (m_mean_i**(-27.0 / 37.0))
        * ((M_i / (2.0 * m_mean_i))**exp_M3) * ((4.0 * eta_i)**(-10.0 / 7.0)) * Fbar_mat * psi_w_i
    )
    t_vt = S.t_cosmic(z_vt)
    idx_vt = np.array([int(np.argmin(np.abs(z_grid - zv))) for zv in z_vt])
    N_e2 = N_e3 = 0.0
    for iz, zv in enumerate(z_vt):
        tv = float(t_vt[iz]); idx = int(idx_vt[iz])
        f_z_global = min(float(evo["f_pbh"][idx]), 1.0)
        m_field_zv = evo["m_field_hist"][idx]
        s2_z = S.S2_of_tf(tv, f_z_global)
        groups = []
        dF_field_zv = 0.0
        for ic in range(len(cohorts_z)):
            dF = float(cohorts_dF[ic])
            if dF <= 1e-10:
                continue
            if cohorts_z[ic] >= zv:
                groups.append((True, dF, cohorts_m[ic]))
            else:
                dF_field_zv += dF
        if dF_field_zv > 1e-10:
            groups.append((False, dF_field_zv, m_field_zv))
        merged = []
        for is_col, dF, mv in groups:
            if merged and merged[-1][0] == is_col and np.allclose(mv, merged[-1][2], rtol=1e-4, atol=1e-8):
                merged[-1] = (is_col, merged[-1][1] + dF, merged[-1][2])
            else:
                merged.append((is_col, dF, mv))
        t2 = (tv / S.T_UNIV_0)**(-34.0 / 37.0)
        t3 = (tv / S.T_UNIV_0)**(-6.0 / 7.0)
        dzi = float(dz_vt[iz])
        for _, dF, m_eff in merged:
            if torque_on:
                r_vec = m_eff / m_i
                r_eff = np.minimum(np.sqrt(r_vec[:, None] * r_vec[None, :]), 100.0)
                h2 = r_eff ** (3.0 / 37.0 * torque_exp)
                h3 = r_eff ** (torque_exp / 7.0)
            else:
                h2 = h3 = 1.0
            vt_mat = S._bilinear_vt_sym(vt_z[iz], np.log10(m_eff), lm0, inv_dlm, n_tab)
            N_e2 += float(np.sum(base_e2_w * (t2 * s2_z * dF) * h2 * vt_mat)) * dzi
            N_e3 += float(np.sum(base_e3_w * (t3 * dF) * h3 * vt_mat)) * dzi
    return {"N_exp_tot": N_e2 + N_e3, "N_exp_e2": N_e2, "N_exp_e3": N_e3}


# ---------------------------------------------------------------------------
# 2. Worker for continuous lambda_Edd scan
# ---------------------------------------------------------------------------
_SCAN_CACHE = None


def _scan_worker(args):
    global _SCAN_CACHE
    mc, sg, edd, fA, cal_factor = args
    if _SCAN_CACHE is None:
        ad_c = S.build_ad_variance_interp()
        sel_c = S.build_lvk_selection(S.PSD_DIR)
        vt_c = S.build_vt_interp(sel_c, cal_factor=cal_factor, snr_thr=8.0)
        _SCAN_CACHE = (ad_c, vt_c)
    ad_cache, vt_pack = _SCAN_CACHE
    nz = 160 if edd < 0.4 else 220
    fC, dC = S.solve_fmax_bound(
        mc, sg, vt_pack, ad_cache, model_mode="C", accretion="BHL", edd_cap=edd,
        xi0=0.0, torque_on=True, torque_mode="jeans", include_poisson=True,
        poisson_mode="evol", n_m=31, n_z=nz, n_v=24, n_Mh=80,
    )
    fBm7, dBm7 = S.solve_fmax_bound(
        mc, sg, vt_pack, ad_cache, model_mode="B", accretion="BHL", edd_cap=edd,
        z_cut_sep=7.0, enforce_baryon_budget=True, xi0=0.0, torque_on=True,
        torque_mode="jeans", include_poisson=False, n_m=31, n_z=nz, n_v=24, n_Mh=80,
    )
    rtC = dC["rt"]
    return {
        "M_cN": mc, "sigma": sg, "lambda_Edd": edd, "fA": fA,
        "fC_j": fC, "fBm7_j": fBm7,
        "C_over_A": fC / fA, "C_over_Bm7": fC / fBm7,
        "growth_C": dC["evo"]["growth_ratio_z0"],
        "growth_Bm7": dBm7["evo"]["growth_ratio_z0"],
        "bar_frac_C": dC["evo"]["baryon_frac_used"],
        "bar_frac_Bm7": dBm7["evo"]["baryon_frac_used"],
        "e3_share_C": float(rtC["N_exp_e3"] / max(rtC["N_exp_tot"], 1e-30)),
    }


# ---------------------------------------------------------------------------
# 3. 2D Source-Mass Differential Merger-Rate Density d^2 R / (d ln m1 d ln m2)
# ---------------------------------------------------------------------------
def weighted_quantiles(vals: np.ndarray, weights: np.ndarray, qs=(0.16, 0.50, 0.84)):
    w_tot = float(np.sum(weights))
    if w_tot <= 0.0:
        return [float("nan")] * len(qs)
    order = np.argsort(vals)
    v_s = vals[order]
    cdf = np.cumsum(weights[order]) / w_tot
    return [float(np.interp(q, cdf, v_s)) for q in qs]


def compute_2d_rate_surface(evo: dict, vt_pack, torque_on: bool = True,
                            bins_lnm: np.ndarray | None = None):
    """
    Compute exact z=0 early-channel 2D merger-rate density surface
    d^2 R_early(z=0) / (d ln m1 d ln m2) on log-mass grid bins_lnm, plus
    exact rate-weighted and LVK-detection-weighted (m_primary, m_secondary, q)
    quantiles.
    """
    lm_tab, z_vt, dz_vt, vt_z, vt_tot, (lm0, inv_dlm, n_tab) = vt_pack
    w_N = evo["w_N"]; m_i = evo["m_i"]; f_i = evo["f_i"]
    m_mean_i = float(evo["m_mean_i"]); m2_mean_i = float(evo["m2_mean_i"])
    torque_exp = evo["torque_exp"] if torque_on else 0.0

    G_i = np.ones((len(m_i), len(m_i)), dtype=float)
    pair_w = w_N[:, None] * w_N[None, :]
    m1_i = m_i[:, None]; m2_i = m_i[None, :]
    M_i = m1_i + m2_i
    eta_i = (m1_i * m2_i) / (M_i * M_i)
    psi_w_i = pair_w * (m1_i * m2_i) / (m_mean_i**2)
    s1_i = S.S1_matrix(M_i, m_mean_i, m2_mean_i, f_i, G_i)
    base_e2_w = 1.6e6 * (f_i**(53.0 / 37.0)) * (M_i**(-32.0 / 37.0)) * (eta_i**(-34.0 / 37.0)) * s1_i * psi_w_i
    exp_M3 = 179.0 / 259.0 - 2122.0 / 333.0
    Fbar_i = S.compute_Fbar_matrix(m_i, m_mean_i, evo["sigma"], evo["M_cN"])
    K3_pref = 7.9e4 * 4.0 * (9.0 / 19.0)
    base_e3_w = (
        K3_pref * (f_i**(144.0 / 259.0 + 47.0 / 37.0)) * (m_mean_i**(-27.0 / 37.0))
        * ((M_i / (2.0 * m_mean_i))**exp_M3) * ((4.0 * eta_i)**(-10.0 / 7.0)) * Fbar_i * psi_w_i
    )

    f_z0 = min(float(evo["f_pbh"][-1]), 1.0)
    s2_0 = S.S2_of_tf(S.T_UNIV_0, f_z0)

    if bins_lnm is None:
        bins_lnm = np.linspace(math.log(1.0), math.log(2.0e5), 65)
    n_b = len(bins_lnm) - 1
    dlnm = bins_lnm[1] - bins_lnm[0]
    hist2d = np.zeros((n_b, n_b), dtype=float)

    m_pri_all, m_sec_all, q_all, mc_all, w_tot_all, w_e3_all, w_det_all = [], [], [], [], [], [], []
    # Also accumulate z-integrated detection weight vt_tot for detection-weighted mass statistics
    for dF, m_eff in zip(evo["cohorts_dF"], evo["cohorts_m"]):
        if dF <= 1e-10:
            continue
        if torque_on:
            r_vec = m_eff / m_i
            r_eff = np.minimum(np.sqrt(r_vec[:, None] * r_vec[None, :]), 100.0)
            h2 = r_eff ** (3.0 / 37.0 * torque_exp)
            h3 = r_eff ** (torque_exp / 7.0)
        else:
            h2 = h3 = 1.0
        k_e2 = base_e2_w * (s2_0 * dF) * h2
        k_e3 = base_e3_w * dF * h3
        k_tot = k_e2 + k_e3

        lnm = np.log(m_eff)
        ix = np.searchsorted(bins_lnm, lnm) - 1
        valid = (ix >= 0) & (ix < n_b)
        if np.any(valid):
            iv = np.where(valid)[0]
            sub_ix = ix[iv]
            sub_k = k_tot[np.ix_(iv, iv)]
            np.add.at(hist2d, (sub_ix[:, None], sub_ix[None, :]), sub_k)

        m1 = np.broadcast_to(m_eff[:, None], k_tot.shape).ravel()
        m2 = np.broadcast_to(m_eff[None, :], k_tot.shape).ravel()
        mp = np.maximum(m1, m2)
        ms = np.minimum(m1, m2)
        qv = ms / mp
        mc_v = ((m1 * m2)**0.6) / ((m1 + m2)**0.2)
        # Approximate z=0-anchored detection proxy using vt_tot (consistent relative ranking across m1, m2)
        vt_m = S._bilinear_vt_sym(vt_tot, np.log10(m_eff), lm0, inv_dlm, n_tab).ravel()

        m_pri_all.append(mp); m_sec_all.append(ms); q_all.append(qv); mc_all.append(mc_v)
        w_tot_all.append(k_tot.ravel()); w_e3_all.append(k_e3.ravel()); w_det_all.append((k_tot.ravel()) * vt_m)

    dens2d = hist2d / (dlnm * dlnm)  # d^2 R / (d ln m1 d ln m2) [Gpc^-3 yr^-1]
    mp = np.concatenate(m_pri_all); ms = np.concatenate(m_sec_all)
    qv = np.concatenate(q_all); mc_v = np.concatenate(mc_all)
    wt = np.concatenate(w_tot_all); we3 = np.concatenate(w_e3_all); wd = np.concatenate(w_det_all)

    in_band = (mp <= 300.0) & (ms >= 1.0)
    R_tot = float(np.sum(wt))
    R_e3 = float(np.sum(we3))
    R_inb = float(np.sum(wt[in_band]))
    stats = {
        "R_early_z0_tot": R_tot,
        "R_early_z0_inband_1_300": R_inb,
        "inband_rate_frac": R_inb / max(R_tot, 1e-30),
        "e3_rate_frac_z0": R_e3 / max(R_tot, 1e-30),
        "m1_tot_q16_50_84": weighted_quantiles(mp, wt),
        "m2_tot_q16_50_84": weighted_quantiles(ms, wt),
        "q_tot_q16_50_84": weighted_quantiles(qv, wt),
        "mc_tot_q16_50_84": weighted_quantiles(mc_v, wt),
        "m1_inband_q16_50_84": weighted_quantiles(mp[in_band], wt[in_band]),
        "m2_inband_q16_50_84": weighted_quantiles(ms[in_band], wt[in_band]),
        "q_inband_q16_50_84": weighted_quantiles(qv[in_band], wt[in_band]),
        "m1_det_q16_50_84": weighted_quantiles(mp, wd),
        "m2_det_q16_50_84": weighted_quantiles(ms, wd),
        "q_det_q16_50_84": weighted_quantiles(qv, wd),
    }
    return bins_lnm, dens2d, stats


def main():
    t0 = time.time()
    print("=== PC-002272 Extended Diagnostics Starting ===")
    ad_cache = S.build_ad_variance_interp()
    sel = S.build_lvk_selection(S.PSD_DIR)
    cal = json.loads((OUT / "selection_calibration.json").read_text())["c_cal"]
    vt_pack = S.build_vt_interp(sel, cal_factor=cal, snr_thr=8.0)
    ab_ref = json.loads((OUT / "ablation_3way.json").read_text())
    fA_map = {(r["M_cN"], r["sigma"]): r["fA_fixed"] for r in ab_ref if r["acc_mode"] == "PR_23" and r["xi0"] == 0.0}

    # --- [1] Finite three-body ejection-probability sensitivity (lambda in {0, 3, 10, inf}) ---
    print("\n[1] Finite three-body ejection parameter lambda audit (arXiv:2404.08416 Eqs. 77-80)...")
    lam_grid = [0.0, 3.0, 10.0, math.inf]
    # First tabulate equal-mass F_bar_lambda(m, m) at sigma=0.6 for x = 0.5, 1.0, 3.0
    sigma_b = 0.6
    m_mean_ex = math.exp(0.5 * sigma_b**2)
    u_test = np.log(np.array([0.5, 1.0, 3.0]) * m_mean_ex)
    m_test = np.exp(u_test)
    fbar_lam_table = {}
    for lv in lam_grid:
        Fb_l = compute_Fbar_lambda(m_test, m_mean_ex, sigma_b, 1.0, lam=lv, n_gl=96)
        lbl = "inf" if not math.isfinite(lv) else str(int(lv))
        fbar_lam_table[lbl] = {"x0.5": float(Fb_l[0, 0]), "x1.0": float(Fb_l[1, 1]), "x3.0": float(Fb_l[2, 2])}
        print(f"  F_bar_lam(sig=0.6, lam={lbl:>3s}): x=0.5->{Fb_l[0,0]:.5f}, x=1.0->{Fb_l[1,1]:.5f}, x=3.0->{Fb_l[2,2]:.3f}")

    lam_bounds = []
    for acc_lbl, edd_v, nz_u in [("BHL_edd01", 0.1, 160), ("BHL_edd1", 1.0, 220)]:
        for mc, sg in [(10.0, 0.6), (30.0, 0.6), (30.0, 1.0)]:
            u = np.linspace(-5.5 * sg, 5.5 * sg, 31)
            du = u[1] - u[0]
            w_N = np.exp(-0.5 * (u / sg)**2) / (math.sqrt(2.0 * math.pi) * sg) * du
            w_N[0] *= 0.5; w_N[-1] *= 0.5; w_N /= w_N.sum()
            m_i = mc * np.exp(u); m_mean_i = float(w_N @ m_i)
            row = {"acc_mode": acc_lbl, "M_cN": mc, "sigma": sg, "fA": fA_map[(mc, sg)], "by_lambda": {}}
            for lv in lam_grid:
                lbl = "inf" if not math.isfinite(lv) else str(int(lv))
                Fb_mat = compute_Fbar_lambda(m_i, m_mean_i, sg, mc, lam=lv, n_gl=64)
                lo, hi = -6.0, 0.0
                for _ in range(18):
                    mid = 0.5 * (lo + hi)
                    ev = S.evolve_population(mc, sg, 10.0**mid, model_mode="C", accretion="BHL", edd_cap=edd_v,
                                             torque_mode="jeans", include_poisson=True, poisson_mode="evol",
                                             n_m=31, n_z=nz_u, n_v=24, n_Mh=80, ad_cache=ad_cache)
                    rt = expected_detections_custom_Fbar(ev, vt_pack, Fb_mat, torque_on=True)
                    if rt["N_exp_tot"] > 3.0:
                        hi = mid
                    else:
                        lo = mid
                fb = 10.0**(0.5 * (lo + hi))
                ev = S.evolve_population(mc, sg, fb, model_mode="C", accretion="BHL", edd_cap=edd_v,
                                         torque_mode="jeans", include_poisson=True, poisson_mode="evol",
                                         n_m=31, n_z=nz_u, n_v=24, n_Mh=80, ad_cache=ad_cache)
                rt = expected_detections_custom_Fbar(ev, vt_pack, Fb_mat, torque_on=True)
                e3_s = rt["N_exp_e3"] / max(rt["N_exp_tot"], 1e-30)
                row["by_lambda"][lbl] = {"fC_j": fb, "C_over_A": fb / fA_map[(mc, sg)], "e3_share": e3_s}
            lam_bounds.append(row)
            s_out = " | ".join(f"lam={k}: C/A={v['C_over_A']:.3f} (e3={v['e3_share']*100:.1f}%)" for k, v in row["by_lambda"].items())
            print(f"  {acc_lbl:9s} ({mc:2.0f},{sg:.1f}): {s_out}")

    # --- [2] Continuous lambda_Edd baryon-viability & coupling scan ---
    print("\n[2] Continuous lambda_Edd in [0.02, 1.0] baryon-viability & coupling transition scan (2 workers)...")
    edd_list = [0.02, 0.05, 0.10, 0.15, 0.20, 0.30, 0.50, 1.00]
    anchor_pts = [(1.0, 0.0), (10.0, 0.6), (30.0, 0.6), (100.0, 0.0)]
    scan_jobs = [(mc, sg, edd, fA_map[(mc, sg)], cal) for mc, sg in anchor_pts for edd in edd_list]
    with ProcessPoolExecutor(max_workers=2) as ex:
        scan_rows = list(ex.map(_scan_worker, scan_jobs))
    for mc, sg in anchor_pts:
        print(f"  -- Anchor ({mc:5.1f}, {sg:.1f}) --")
        for r in [x for x in scan_rows if x["M_cN"] == mc and x["sigma"] == sg]:
            print(f"    lam_Edd={r['lambda_Edd']:4.2f}: C/A={r['C_over_A']:6.3f}, C/Bm7={r['C_over_Bm7']:5.3f}, barC={r['bar_frac_C']*100:6.2f}%, grC={r['growth_C']:7.2f}x, e3={r['e3_share_C']*100:4.1f}%")

    # --- [3] Explicit 2D source-mass merger-rate density d^2 R(z=0)/(d ln m1 d ln m2) & mass-ratio stats ---
    print("\n[3] 2D source-mass differential rate density d^2R(z=0)/(dlnm1 dlnm2) at (Mc=20, sig=0.6, f_i=1e-4, n_m=61)...")
    bins_lnm = np.linspace(math.log(1.0), math.log(2.0e5), 65)
    surf_models = {}
    surf_stats = {}
    for tag, kw in [
        ("A_fixed", dict(model_mode="A", accretion="none", torque_on=False)),
        ("Bm7_BHL01", dict(model_mode="B", accretion="BHL", edd_cap=0.1, z_cut_sep=7.0, enforce_baryon_budget=True, torque_on=True, torque_mode="jeans", include_poisson=False)),
        ("C_BHL01", dict(model_mode="C", accretion="BHL", edd_cap=0.1, torque_on=True, torque_mode="jeans", include_poisson=True)),
        ("Bm7_BHL1", dict(model_mode="B", accretion="BHL", edd_cap=1.0, z_cut_sep=7.0, enforce_baryon_budget=True, torque_on=True, torque_mode="jeans", include_poisson=False)),
        ("C_BHL1", dict(model_mode="C", accretion="BHL", edd_cap=1.0, torque_on=True, torque_mode="jeans", include_poisson=True)),
    ]:
        ton = kw.pop("torque_on")
        nz_s = 220 if "BHL1" in tag else (160 if "BHL01" in tag else 55)
        ev = S.evolve_population(20.0, 0.6, 1e-4, ad_cache=ad_cache, n_m=61, n_z=nz_s, n_v=24, n_Mh=80, n_sig_m=5.5, **kw)
        _, d2d, st = compute_2d_rate_surface(ev, vt_pack, torque_on=ton, bins_lnm=bins_lnm)
        surf_models[tag] = d2d
        surf_stats[tag] = st
        print(
            f"  {tag:10s}: R_e(0)={st['R_early_z0_tot']:.3e}, inband={st['inband_rate_frac']*100:5.1f}%, "
            f"med(m1,m2,q)_tot=({st['m1_tot_q16_50_84'][1]:.1f}, {st['m2_tot_q16_50_84'][1]:.1f}, {st['q_tot_q16_50_84'][1]:.2f}), "
            f"med(m1,m2,q)_det=({st['m1_det_q16_50_84'][1]:.1f}, {st['m2_det_q16_50_84'][1]:.1f}, {st['q_det_q16_50_84'][1]:.2f})"
        )

    # Save JSON
    (OUT / "extended_diagnostics.json").write_text(json.dumps({
        "fbar_finite_lambda_sig06": fbar_lam_table,
        "finite_lambda_bounds": lam_bounds,
        "lambda_Edd_scan": scan_rows,
        "rate_2d_m1_m2_stats_z0": surf_stats,
    }, indent=2))

    # --- [4] Generate Figure 3: 2x2 (2D R(m1,m2) + lambda_Edd baryon/coupling phase diagram) ---
    fig, axes = plt.subplots(2, 2, figsize=(13.0, 9.4))
    centers_m = np.exp(0.5 * (bins_lnm[:-1] + bins_lnm[1:]))
    X, Y = np.meshgrid(centers_m, centers_m, indexing="ij")

    # Panel (a): 2D d^2R/(dlnm1 dlnm2) for baryon-viable C_BHL01 with Model A contours overlaid
    ax = axes[0, 0]
    Z_01 = np.log10(np.maximum(surf_models["C_BHL01"], 1e-12))
    Z_A = np.log10(np.maximum(surf_models["A_fixed"], 1e-12))
    im0 = ax.pcolormesh(X, Y, Z_01, cmap="viridis", vmin=-6.0, vmax=-0.5, shading="auto")
    ax.contour(X, Y, Z_A, levels=[-4.0, -3.0, -2.0], colors="white", linestyles="--", linewidths=1.1)
    ax.add_patch(plt.Rectangle((1.0, 1.0), 299.0, 299.0, fill=False, ec="#ffcc00", lw=1.5, ls=":"))
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(1.5, 1.5e3); ax.set_ylim(1.5, 1.5e3)
    ax.set_xlabel("$m_1\\;[M_\\odot]$"); ax.set_ylabel("$m_2\\;[M_\\odot]$")
    ax.set_title("(a) $z=0$ $\\log_{10}(d^2\\mathcal{R}/d\\ln m_1 d\\ln m_2)$: Viable BHL $\\lambda_{\\rm Edd}=0.1$", fontweight="bold")
    ax.text(2.2, 750.0, "White dashed: Model A\nYellow box: LVK $[1,300]\\,M_\\odot$", color="white", fontsize=7.5,
            bbox=dict(boxstyle="round,pad=0.25", fc="black", alpha=0.45))
    fig.colorbar(im0, ax=ax, label="$\\log_{10}[\\mathrm{Gpc}^{-3}\\,\\mathrm{yr}^{-1}]$")

    # Panel (b): 2D d^2R/(dlnm1 dlnm2) for extreme-sensitivity C_BHL1 (diagonal cohort smear!)
    ax = axes[0, 1]
    Z_10 = np.log10(np.maximum(surf_models["C_BHL1"], 1e-12))
    im1 = ax.pcolormesh(X, Y, Z_10, cmap="magma", vmin=-6.0, vmax=-1.0, shading="auto")
    ax.contour(X, Y, Z_A, levels=[-4.0, -2.5], colors="cyan", linestyles="--", linewidths=1.0)
    ax.add_patch(plt.Rectangle((1.0, 1.0), 299.0, 299.0, fill=False, ec="#00ff88", lw=1.5, ls=":"))
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(1.5, 1.5e5); ax.set_ylim(1.5, 1.5e5)
    ax.set_xlabel("$m_1\\;[M_\\odot]$"); ax.set_ylabel("$m_2\\;[M_\\odot]$")
    ax.set_title("(b) $z=0$ $\\log_{10}(d^2\\mathcal{R}/d\\ln m_1 d\\ln m_2)$: Extreme BHL $\\lambda_{\\rm Edd}=1$ (Sens.)", fontweight="bold")
    ax.text(3.0, 4.0e4, "Cohort-freezing diagonal\nCyan dashed: Model A\nGreen box: LVK $[1,300]\\,M_\\odot$", color="white", fontsize=7.4,
            bbox=dict(boxstyle="round,pad=0.25", fc="black", alpha=0.5))
    fig.colorbar(im1, ax=ax, label="$\\log_{10}[\\mathrm{Gpc}^{-3}\\,\\mathrm{yr}^{-1}]$")

    # Panel (c): Cosmic baryon fraction consumed (%) vs lambda_Edd
    ax = axes[1, 0]
    cols = {(1.0, 0.0): "#1f77b4", (10.0, 0.6): "#2ca02c", (30.0, 0.6): "#ff7f0e", (100.0, 0.0): "#d62728"}
    for mc, sg in anchor_pts:
        rs = sorted([x for x in scan_rows if x["M_cN"] == mc and x["sigma"] == sg], key=lambda x: x["lambda_Edd"])
        ax.loglog([x["lambda_Edd"] for x in rs], [max(x["bar_frac_C"] * 100.0, 1e-4) for x in rs],
                  color=cols[(mc, sg)], marker="o", lw=1.8, label=f"$(M_{{c,N}},\\sigma)=({mc:.0f}\\,M_\\odot, {sg:.1f})$")
    ax.axhspan(1e-3, 10.0, color="#2ca02c", alpha=0.10, label="Baryon-viable zone ($<10\\%$ used)")
    ax.axhline(100.0, color="k", ls="--", lw=1.1, label="100% cosmic baryon exhaustion")
    ax.axvline(0.10, color="#2ca02c", ls=":", lw=1.3)
    ax.set_ylim(1e-2, 160.0); ax.set_xlim(0.018, 1.15)
    ax.set_xlabel("Eddington cap $\\lambda_{\\rm Edd}$")
    ax.set_ylabel("Cosmic baryon budget consumed $\\Delta f / F_{b,\\max}$ [%]")
    ax.set_title("(c) Cosmic Baryon-Viability Boundary vs. $\\lambda_{\\rm Edd}$", fontweight="bold")
    ax.legend(fontsize=6.9, frameon=True, loc="lower right")
    ax.grid(True, which="both", alpha=0.25)

    # Panel (d): Coupled/Fixed (C/A) and Pure Coupling (C/Bm7) vs lambda_Edd
    ax = axes[1, 1]
    for mc, sg in anchor_pts:
        rs = sorted([x for x in scan_rows if x["M_cN"] == mc and x["sigma"] == sg], key=lambda x: x["lambda_Edd"])
        lams = [x["lambda_Edd"] for x in rs]
        ax.loglog(lams, [x["C_over_A"] for x in rs], color=cols[(mc, sg)], ls="-", marker="o", ms=4.5, lw=1.7,
                  label=f"$C/A$: $({mc:.0f}, {sg:.1f})$")
        ax.loglog(lams, [x["C_over_Bm7"] for x in rs], color=cols[(mc, sg)], ls="--", marker="s", ms=4.0, lw=1.4,
                  label=f"$C/B_{{\\rm m7}}$: $({mc:.0f}, {sg:.1f})$")
    ax.axhline(1.0, color="k", ls=":", lw=1.0)
    ax.axvline(0.10, color="#2ca02c", ls=":", lw=1.3)
    ax.set_xlim(0.018, 1.15); ax.set_ylim(0.01, 50.0)
    ax.set_xlabel("Eddington cap $\\lambda_{\\rm Edd}$")
    ax.set_ylabel("Ratio $f_i^{(C)}/f_i^{(A)}$ (solid) & $f_i^{(C)}/f_i^{(B_{\\rm m7})}$ (dashed)")
    ax.set_title("(d) Fixed-Mass & Pure-Coupling Ratios vs. $\\lambda_{\\rm Edd}$", fontweight="bold")
    ax.legend(fontsize=6.2, frameon=True, ncol=2, loc="upper left")
    ax.grid(True, which="both", alpha=0.25)

    fig.tight_layout()
    fig.savefig(FIGS / "R_m1_m2_and_lambda_scan.png", dpi=160)
    plt.close(fig)
    print(f"\nDONE in {time.time() - t0:.1f} s! Saved extended_diagnostics.json and R_m1_m2_and_lambda_scan.png")


if __name__ == "__main__":
    main()

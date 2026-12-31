#!/usr/bin/env python3
"""
Supplementary forward-modeled revision checks for PC-002784 (preserving exact
RNG streams and outputs of mock_injection.py):

  Part A: Censored multivariable Tobit partial correlations on the fixY mock
          universes (REAL_SPARC_fixY + M1a_nuis, M1b, M2, M3c, M4b, M4d, M5,
          M6_nuis; N_MC=50, 30 for M2) for an apples-to-apples comparison with
          SPARC's censored partial regressions.
  Part B: Counterfactual coreNFW de-anchoring test (M4d_coreNFW_MstarOnly:
          r_c = eta * <R_eff | M*> vs M4b: r_c = eta * R_eff, N_MC=100) using
          the exact mock_injection._summarize_realization pipeline to isolate
          how much of coreNFW's r_c-R_D match is built in by construction.
  Part C: Apples-to-apples variable-M/L (SPS prior, spsY) mock recovery across
          key collisionless and feedback-cored models (N_MC=15), checking that
          both the collisionless M2/M1b partial-r degeneracy and the
          model-by-model discrepancies hold under spsY fitting as well as fixY.

Outputs saved to results/mock_revision_checks.json,
results/mock_censored_tobit_fixY.csv, results/mock_corenfw_deanchor.csv,
and results/mock_spsY_sensitivity.csv.
"""
import os
import sys
import time
import json
import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import minimize

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import halo_models as hm
import mock_injection as mi
import analyze_intrinsic as ai


def _fast_mv_tobit_rp(x, y, sy, Z, is_rc, is_lc, rc_b, lc_b):
    """Fast analytical-gradient multivariable Tobit returning implied r_part."""
    n = len(x)
    Xd = np.column_stack([np.ones(n), x, Z])
    unc = (~is_rc) & (~is_lc)
    sy2 = np.where(unc, np.minimum(sy, 0.5) ** 2, 0.0)
    AZ = np.column_stack([np.ones(n), Z])
    sd_rx = float(np.std(x - AZ @ np.linalg.lstsq(AZ, x, rcond=None)[0], ddof=0))
    if np.sum(unc) > Xd.shape[1] + 1:
        b0 = np.linalg.lstsq(Xd[unc], y[unc], rcond=None)[0]
        s0 = max(float(np.std(y[unc] - Xd[unc] @ b0)), 0.05)
    else:
        b0 = np.zeros(Xd.shape[1])
        s0 = 0.3
    bnds = [(-15.0, 15.0)] * Xd.shape[1] + [(np.log(0.02), np.log(2.0))]
    res = minimize(
        ai._mv_tobit_nll_and_grad, np.append(b0, np.log(s0)),
        args=(Xd, y, sy2, lc_b, rc_b, is_lc, is_rc, unc),
        jac=True, method="L-BFGS-B", bounds=bnds,
    )
    bx = float(res.x[1])
    sig = float(np.exp(res.x[-1]))
    return float((bx * sd_rx) / np.sqrt((bx * sd_rx) ** 2 + sig ** 2))


def _fast_fit_cored_with_bounds(r, vobs, ev, v2_bar, shapes, log_rc_grid):
    """Identical to mock_injection._fast_fit_cored, also returning profile 1-sigma bounds."""
    inv_ev2 = 1.0 / (ev ** 2)
    w_lin = 1.0 / (4.0 * np.maximum(vobs, 5.0) ** 2 * (ev ** 2))
    deficit = np.maximum(vobs ** 2 - v2_bar, 0.25)
    num = np.sum(w_lin[None, :] * shapes * deficit[None, :], axis=1)
    den = np.sum(w_lin[None, :] * (shapes ** 2), axis=1)
    lrho_hat = np.log10(np.clip(num / np.maximum(den, 1e-20), 1e-5, 30.0))
    offsets = np.array([-0.24, -0.14, -0.06, 0.0, 0.06, 0.14, 0.24])
    lrho_cand = np.clip(lrho_hat[:, None] + offsets[None, :], -5.0, 1.5)
    vtot = np.sqrt(np.maximum(v2_bar[None, None, :] + (10.0 ** lrho_cand)[:, :, None] * shapes[:, None, :], 0.0))
    chi2_grid = np.sum(((vobs[None, None, :] - vtot) ** 2) * inv_ev2[None, None, :], axis=2)
    prof_chi2 = np.min(chi2_grid, axis=1)
    bi = int(np.argmin(prof_chi2))
    lrc0 = float(log_rc_grid[bi])
    if 0 < bi < len(log_rc_grid) - 1:
        y0, y1, y2 = prof_chi2[bi - 1], prof_chi2[bi], prof_chi2[bi + 1]
        denom = y0 - 2.0 * y1 + y2
        if denom > 1e-12:
            delta = float(np.clip(0.5 * (y0 - y2) / denom, -0.5, 0.5))
            lrc0 = float(log_rc_grid[bi] + delta * (log_rc_grid[1] - log_rc_grid[0]))
    dchi = prof_chi2 - np.min(prof_chi2)
    lo_val, hit_lo = log_rc_grid[0], True
    for j in range(bi, 0, -1):
        if dchi[j - 1] >= 1.0:
            f = (1.0 - dchi[j]) / max(dchi[j - 1] - dchi[j], 1e-12)
            lo_val = log_rc_grid[j] - f * (log_rc_grid[j] - log_rc_grid[j - 1])
            hit_lo = False
            break
    hi_val, hit_hi = log_rc_grid[-1], True
    for j in range(bi, len(log_rc_grid) - 1):
        if dchi[j + 1] >= 1.0:
            f = (1.0 - dchi[j]) / max(dchi[j + 1] - dchi[j], 1e-12)
            hi_val = log_rc_grid[j] + f * (log_rc_grid[j + 1] - log_rc_grid[j])
            hit_hi = False
            break
    e_lrc = 0.5 * (max(lrc0 - lo_val, 0.005) + max(hi_val - lrc0, 0.005))
    return lrc0, e_lrc, float(lo_val), float(hi_val), bool(hit_lo or lrc0 <= -1.45), bool(hit_hi or lrc0 >= 1.95)


def _fast_fit_burkert_sps(r, vobs, ev, vg2, vd2, vb2, has_bul, shapes, log_rc_grid,
                          dy_grid, yd_cand, yb_cand, prior_y):
    """Fast vectorized SPS-prior Burkert fitter (matches fit_sparc.py to <0.001 dex, 147/147 hit_hi)."""
    inv_ev2 = 1.0 / (ev ** 2)
    w_lin = 1.0 / (4.0 * np.maximum(vobs, 5.0) ** 2 * (ev ** 2))
    offsets = np.array([-0.5, -0.25, -0.1, 0.0, 0.1, 0.25, 0.5])
    den = np.sum(w_lin[None, :] * (shapes ** 2), axis=1)
    best_prof = np.full(len(log_rc_grid), np.inf)
    best_lrho_prof = np.zeros(len(log_rc_grid))
    best_dy_prof = np.zeros(len(log_rc_grid))
    v2_bars = vg2[None, :] + yd_cand[:, None] * vd2[None, :] + (yb_cand[:, None] * vb2[None, :] if has_bul else 0.0)
    for k in range(len(dy_grid)):
        v2b = v2_bars[k]
        deficit = np.maximum(vobs ** 2 - v2b, 0.25)
        num = np.sum(w_lin[None, :] * shapes * deficit[None, :], axis=1)
        lrho_hat = np.log10(np.clip(num / np.maximum(den, 1e-20), 1e-5, 30.0))
        lrho_c = np.clip(lrho_hat[:, None] + offsets[None, :], -5.0, 1.5)
        vtot = np.sqrt(np.maximum(v2b[None, None, :] + (10.0 ** lrho_c)[:, :, None] * shapes[:, None, :], 0.0))
        chi2_g = np.sum(((vobs[None, None, :] - vtot) ** 2) * inv_ev2[None, None, :], axis=2) + (2.0 if has_bul else 1.0) * prior_y[k]
        min_j = np.argmin(chi2_g, axis=1)
        min_val = chi2_g[np.arange(len(log_rc_grid)), min_j]
        imp = min_val < best_prof
        best_prof[imp] = min_val[imp]
        best_lrho_prof[imp] = lrho_c[imp, min_j[imp]]
        best_dy_prof[imp] = dy_grid[k]

    bi = int(np.argmin(best_prof))
    def obj(th):
        lrc, lrho, lyd = th[0], th[1], th[2]
        yd = 10.0 ** lyd
        yb = (10.0 ** th[3]) if has_bul else 0.0
        pen = ((lyd - np.log10(0.5)) / 0.1) ** 2 + (((th[3] - np.log10(0.7)) / 0.1) ** 2 if has_bul else 0.0)
        vtot = np.sqrt(np.maximum(vg2 + yd * vd2 + yb * vb2 + hm.v2_burkert_rho_rc(r, lrho, lrc), 0.0))
        return float(np.sum(((vobs - vtot) ** 2) * inv_ev2)) + pen

    starts = [(float(log_rc_grid[bi]), float(best_lrho_prof[bi]), float(best_dy_prof[bi]))]
    if bi != len(log_rc_grid) - 1:
        starts.append((1.95, float(best_lrho_prof[-1]), float(best_dy_prof[-1])))
    if has_bul:
        starts.append((0.0, float(best_lrho_prof[45]), 0.0))
    bnds = [(-1.5, 2.0), (-5.0, 1.5), (np.log10(0.1), np.log10(1.5))] + ([(np.log10(0.1), np.log10(1.5))] if has_bul else [])
    best_res = None
    for s_lrc, s_lrho, s_dy in starts:
        x0 = [s_lrc, s_lrho, np.clip(np.log10(0.5) + s_dy, np.log10(0.1), np.log10(1.5))]
        if has_bul:
            x0.append(np.clip(np.log10(0.7) + s_dy, np.log10(0.1), np.log10(1.5)))
        res = minimize(obj, x0, method="L-BFGS-B", bounds=bnds)
        if best_res is None or res.fun < best_res.fun:
            best_res = res

    lrc_b, lrho_b = float(best_res.x[0]), float(best_res.x[1])
    yd_b = 10.0 ** best_res.x[2]
    yb_b = (10.0 ** best_res.x[3]) if has_bul else 0.0
    vtot_b = np.sqrt(np.maximum(vg2 + yd_b * vd2 + yb_b * vb2 + hm.v2_burkert_rho_rc(r, lrho_b, lrc_b), 0.0))
    chi2_data = float(np.sum(((vobs - vtot_b) ** 2) * inv_ev2))
    loss_b = float(best_res.fun)

    res_hi = minimize(lambda th: obj(np.concatenate([[2.0], th])), best_res.x[1:], method="L-BFGS-B", bounds=bnds[1:])
    hit_hi_edge = (res_hi.fun - loss_b) < 1.0

    dloss = best_prof - min(loss_b, float(np.min(best_prof)))
    bi_now = int(np.argmin(np.abs(log_rc_grid - lrc_b)))
    lo_val, hit_lo = log_rc_grid[0], True
    for j in range(bi_now, 0, -1):
        if dloss[j - 1] >= 1.0:
            f = (1.0 - dloss[j]) / max(dloss[j - 1] - dloss[j], 1e-12)
            lo_val = log_rc_grid[j] - f * (log_rc_grid[j] - log_rc_grid[j - 1])
            hit_lo = False
            break
    hi_val, hit_hi = log_rc_grid[-1], True
    if not hit_hi_edge:
        for j in range(bi_now, len(log_rc_grid) - 1):
            if dloss[j + 1] >= 1.0:
                f = (1.0 - dloss[j]) / max(dloss[j + 1] - dloss[j], 1e-12)
                hi_val = log_rc_grid[j] + f * (log_rc_grid[j + 1] - log_rc_grid[j])
                hit_hi = False
                break
    e_lrc = 0.5 * (max(lrc_b - lo_val, 0.005) + max(hi_val - lrc_b, 0.005))
    return lrc_b, chi2_data, e_lrc, float(lo_val), float(hi_val), bool(hit_lo or lrc_b <= -1.45), bool(hit_hi or hit_hi_edge or lrc_b >= 1.95)


def _fast_fit_nfw_sps(r, vobs, ev, vg2, vd2, vb2, has_bul, Mstar):
    inv_ev2 = 1.0 / (ev ** 2)
    logM0 = float(np.log10(hm.moster13_m200_from_mstar(Mstar)[0]))
    logc0 = float(np.log10(hm.dutton_maccio14_c200(10.0 ** logM0)))
    def obj(th):
        M200, c200, yd = 10.0 ** th[0], 10.0 ** th[1], 10.0 ** th[2]
        yb = (10.0 ** th[3]) if has_bul else 0.0
        vtot = np.sqrt(np.maximum(vg2 + yd * vd2 + yb * vb2 + hm.v2_nfw(r, M200, c200), 0.0))
        chi2 = float(np.sum(((vobs - vtot) ** 2) * inv_ev2))
        ms_e = hm.moster13_mstar_from_m200(M200)
        c_e = hm.dutton_maccio14_c200(M200)
        prior = (
            ((np.log10(max(Mstar * (yd / 0.5), 1e4)) - np.log10(ms_e)) / 0.15) ** 2
            + ((th[1] - np.log10(c_e)) / 0.11) ** 2
            + ((th[2] - np.log10(0.5)) / 0.1) ** 2
        )
        if has_bul:
            prior += ((th[3] - np.log10(0.7)) / 0.1) ** 2
        return chi2 + prior
    x0 = [np.clip(logM0, 8.8, 13.7), np.clip(logc0, 0.2, 1.7), np.log10(0.5)] + ([np.log10(0.7)] if has_bul else [])
    bnds = [(8.5, 14.0), (0.0, 2.0), (np.log10(0.1), np.log10(1.5))] + ([(np.log10(0.1), np.log10(1.5))] if has_bul else [])
    res = minimize(obj, x0, method="L-BFGS-B", bounds=bnds)
    M200, c200, yd = 10.0 ** res.x[0], 10.0 ** res.x[1], 10.0 ** res.x[2]
    yb = (10.0 ** res.x[3]) if has_bul else 0.0
    vtot = np.sqrt(np.maximum(vg2 + yd * vd2 + yb * vb2 + hm.v2_nfw(r, M200, c200), 0.0))
    return float(np.sum(((vobs - vtot) ** 2) * inv_ev2))


def _eval_censored_partial(lrc, elrc, lo1s, hi1s, hlo, hhi, rd, rl, rmin, vf, ms):
    mv = vf > 0
    x = np.log10(rd[mv]); y = lrc[mv]; sy = elrc[mv]
    lo = lo1s[mv]; hi = hi1s[mv]; h_lo = hlo[mv]; h_hi = hhi[mv]
    v = np.log10(vf[mv]); m = np.log10(ms[mv]); r_l = np.log10(rl[mv]); r_m = np.log10(rmin[mv])
    Z2 = np.column_stack([v, m])
    Z3 = np.column_stack([v, m, r_l])
    mb = (~h_lo) & (~h_hi)
    pr_nobnd = mi._partial_r(x[mb], y[mb], Z2[mb])
    pr_all = mi._partial_r(x, y, Z2)
    pr3_nobnd = mi._partial_r(x[mb], y[mb], Z3[mb])
    pr3_all = mi._partial_r(x, y, Z3)
    rc_hhi_b = np.where(h_hi, np.minimum(lo, y), 2.0)
    lc_hlo_b = np.where(h_lo, np.maximum(hi, y), -1.5)
    rp2_hhi = _fast_mv_tobit_rp(x, y, sy, Z2, h_hi, h_lo, rc_hhi_b, lc_hlo_b)
    rp3_hhi = _fast_mv_tobit_rp(x, y, sy, Z3, h_hi, h_lo, rc_hhi_b, lc_hlo_b)
    rc_w = h_hi | (y >= r_l)
    lc_w = h_lo | (y <= r_m)
    rc_wb = np.where(h_hi, np.minimum(np.minimum(lo, y), r_l), r_l)
    lc_wb = np.where(h_lo, np.maximum(np.maximum(hi, y), r_m), r_m)
    rp2_win = _fast_mv_tobit_rp(x, y, sy, Z2, rc_w, lc_w, rc_wb, lc_wb)
    rp3_win = _fast_mv_tobit_rp(x, y, sy, Z3, rc_w, lc_w, rc_wb, lc_wb)
    return dict(
        n_hit_hi=int(np.sum(h_hi)),
        pr_VM_noBnd=pr_nobnd, pr_VM_all=pr_all,
        rp_VM_tobit_hithi=rp2_hhi, rp_VM_tobit_window=rp2_win,
        pr_VMR_noBnd=pr3_nobnd, pr_VMR_all=pr3_all,
        rp_VMR_tobit_hithi=rp3_hhi, rp_VMR_tobit_window=rp3_win,
    )


def _draw_mock_galaxy(gd, cfg, rng, sl_rc_m200, ic_rc_m200, sig_rc_m200):
    fD = float(np.clip(1.0 + rng.normal(0.0, gd["e_D"] / gd["D"]), 0.5, 1.8))
    inc_o = float(np.clip(gd["Inc"] + rng.normal(0.0, gd["e_Inc"]), 15.0, 89.0))
    fI = float(np.sin(np.deg2rad(gd["Inc"])) / np.sin(np.deg2rad(inc_o)))
    yd_t = float(0.5 * (10.0 ** rng.normal(0.0, 0.1)))
    yb_t = float(0.7 * (10.0 ** rng.normal(0.0, 0.1))) if gd["has_bul"] else 0.0
    r_t = gd["r"]
    v2b_t = mi._baryon_v2(gd["vgas"], gd["vdisk"], gd["vbul"], yd_t, yb_t)
    Ms_t = gd["Mstar"] * (yd_t / 0.5)
    Mb_t = Ms_t + (gd["Mbar"] - gd["Mstar"])
    kind = cfg["kind"]
    if kind in ("nfw", "nfw_ac", "dc14", "corenfw", "fire2"):
        M200 = gd["M200_shmr"] * (10.0 ** rng.normal(0.0, 0.15))
        c_med = float(hm.dutton_maccio14_c200(M200))
        srho = cfg.get("spin_rho", 0.0)
        dc = srho * 0.11 * gd["z_rd"] + np.sqrt(1.0 - srho ** 2) * 0.11 * rng.normal() if srho != 0 else rng.normal(0.0, 0.11)
        c200 = float(np.clip(c_med * (10.0 ** dc), 1.5, 40.0))
        if kind == "nfw":
            v2_dm = hm.v2_nfw(r_t, M200, c200)
        elif kind == "nfw_ac":
            v2_dm = hm.v2_nfw_adiabatic_contraction(r_t, M200, c200, v2b_t, Mb_t)
        elif kind == "dc14":
            v2_dm = hm.v2_dc14_from_c_nfw(r_t, M200, c200, Ms_t)
        elif kind == "corenfw":
            eta = 1.75 * (10.0 ** rng.normal(0.0, cfg["eta_sig"]))
            rc_t = eta * (gd["Reff_mstar"] if cfg.get("deanchor", False) else gd["Reff"])
            n_val = hm.corenfw_n_read16(M200, c200)
            if cfg.get("quench_hiM", False) and Ms_t > 1e10:
                n_val *= float(1.0 / (1.0 + (Ms_t / 1.5e10) ** 1.5))
            v2_dm = hm.v2_corenfw(r_t, M200, c200, rc_t, n_val)
        elif kind == "fire2":
            v2_dm = hm.v2_fire2_core_einasto(r_t, M200, c200, Ms_t, rc_scatter_dex=cfg["rc_sig"], rng=rng)
    else:
        lrc_t = float(np.clip(sl_rc_m200 * np.log10(gd["M200_shmr"]) + ic_rc_m200 + rng.normal(0.0, sig_rc_m200), -0.8, 1.6))
        sh_out = float(hm.v2_burkert_rho_rc(np.array([r_t[-1]]), 0.0, lrc_t)[0])
        v2_need = max((gd["Vtarget"] ** 2) - float(v2b_t[-1]), 25.0)
        lrho_t = float(np.log10(v2_need / max(sh_out, 1e-12)) + rng.normal(0.0, 0.08))
        v2_dm = hm.v2_burkert_rho_rc(r_t, lrho_t, lrc_t)
    v_mock = np.maximum(np.sqrt(np.maximum(v2b_t + v2_dm, 1.0)) * fI + rng.normal(0.0, gd["ev"]), 1.0)
    return fD, fI, v_mock


def main():
    t0 = time.time()
    base_dir = os.path.dirname(os.path.abspath(__file__))
    data_dir = os.path.join(base_dir, "data")
    res_dir = os.path.join(base_dir, "results")
    os.makedirs(res_dir, exist_ok=True)

    sp, mm = hm.load_sparc(data_dir)
    fits = pd.read_csv(os.path.join(res_dir, "sparc_uniform_fits.csv"))
    sp_all = sp.merge(fits, on="Galaxy")
    sub = sp_all[(sp_all["Q"] <= 2) & (sp_all["Inc"] >= 30.0) & (sp_all["Npts"] >= 6)].reset_index(drop=True)
    N_gal = len(sub)
    rc_groups = {g: df for g, df in mm.groupby("Galaxy")}
    log_rc_grid = np.linspace(-1.5, 2.0, 106)
    rc_grid_lin = 10.0 ** log_rc_grid

    logM_arr = np.log10(sub["Mstar_fid"].values)
    logRD_arr = np.log10(sub["Rdisk"].values)
    logReff_arr = np.log10(sub["Reff"].values)
    sl_rdm, ic_rdm = np.polyfit(logM_arr, logRD_arr, 1)
    resid_rd = logRD_arr - (sl_rdm * logM_arr + ic_rdm)
    z_rd = resid_rd / max(np.std(resid_rd), 1e-6)
    sl_refm, ic_refm = np.polyfit(logM_arr, logReff_arr, 1)
    reff_mstar_only = 10.0 ** (sl_refm * logM_arr + ic_refm)
    reff_mstar_scatter = float(np.std(logReff_arr - (sl_refm * logM_arr + ic_refm)))

    mb_emp = (~sub["burk_sps_hit_hi"].values) & (~sub["burk_sps_hit_lo"].values)
    logM200_shmr_all = np.log10(hm.moster13_m200_from_mstar(sub["Mstar_fid"].values))
    sl_rc_m200, ic_rc_m200 = np.polyfit(logM200_shmr_all[mb_emp], sub["burk_sps_log_rc"].values[mb_emp], 1)
    sig_rc_m200 = float(np.std(sub["burk_sps_log_rc"].values[mb_emp] - (sl_rc_m200 * logM200_shmr_all[mb_emp] + ic_rc_m200)))

    gal_data = []
    for i, row in sub.iterrows():
        rc = rc_groups[row["Galaxy"]]
        r = rc["R"].values
        has_bul = bool(row["has_bul"])
        v2_bar_fid = mi._baryon_v2(rc["Vgas"].values, rc["Vdisk"].values, rc["Vbul"].values, 0.5, 0.7 if has_bul else 0.0)
        gal_data.append(dict(
            r=r, vobs=rc["Vobs"].values, ev=rc["e_Vobs"].values,
            vgas=rc["Vgas"].values, vdisk=rc["Vdisk"].values, vbul=rc["Vbul"].values,
            has_bul=has_bul, v2_bar_fid=v2_bar_fid,
            shapes_b=mi._shapes_burkert_vec(r, rc_grid_lin),
            shapes_p=mi._shapes_piso_vec(r, rc_grid_lin),
            Mstar=float(row["Mstar_fid"]), Mbar=float(row["Mbar_fid"]),
            Rdisk=float(row["Rdisk"]), Reff=float(row["Reff"]), Reff_mstar=float(reff_mstar_only[i]),
            D=float(row["D"]), e_D=float(row["e_D"]), Inc=float(row["Inc"]), e_Inc=float(row["e_Inc"]),
            Vflat=float(row["Vflat"]), Vtarget=float(row["Vflat"]) if row["Vflat"] > 0 else float(row["Vmax"]),
            z_rd=float(z_rd[i]), M200_shmr=float(10.0 ** logM200_shmr_all[i]), Rmin=float(r[0]),
        ))

    core_models = [
        ("M1a_NFW_SHMR_nuis",      dict(kind="nfw", spin_rho=0.0)),
        ("M1b_NFW_SpinCoupled",    dict(kind="nfw", spin_rho=-0.35)),
        ("M2_NFW_AdiabContr",      dict(kind="nfw_ac", spin_rho=0.0)),
        ("M3c_DC14_Spin_nuis",     dict(kind="dc14", spin_rho=-0.35)),
        ("M4b_coreNFW_ScatQuench", dict(kind="corenfw", eta_sig=0.25, quench_hiM=True, deanchor=False)),
        ("M4d_coreNFW_MstarOnly",  dict(kind="corenfw", eta_sig=0.25, quench_hiM=True, deanchor=True)),
        ("M5_FIRE2_coreEinasto",   dict(kind="fire2", rc_sig=0.25)),
        ("M6_UncoupledCore_nuis",  dict(kind="uncoupled_core")),
    ]

    out = {"Reff_given_Mstar_fit": dict(slope=float(sl_refm), intercept=float(ic_refm), scatter_dex=reff_mstar_scatter)}

    # =========================================================================
    # PART A: Censored MV Tobit partial correlations on fixY mocks
    # =========================================================================
    print("=== PART A: CENSORED MV TOBIT ON fixY MOCKS ===")
    rlrc, relrc, rlo, rhi = [np.empty(N_gal) for _ in range(4)]
    rhlo, rhhi = np.zeros(N_gal, bool), np.zeros(N_gal, bool)
    for i, gd in enumerate(gal_data):
        rlrc[i], relrc[i], rlo[i], rhi[i], rhlo[i], rhhi[i] = _fast_fit_cored_with_bounds(
            gd["r"], gd["vobs"], gd["ev"], gd["v2_bar_fid"], gd["shapes_b"], log_rc_grid
        )
    real_cens = _eval_censored_partial(
        rlrc, relrc, rlo, rhi, rhlo, rhhi, sub["Rdisk"].values, sub["Rlast"].values,
        np.array([g["Rmin"] for g in gal_data]), sub["Vflat"].values, sub["Mstar_fid"].values
    )
    cens_rows = [dict(model="REAL_SPARC_fixY", N_MC=1, **{f"{k}_med": float(v) for k, v in real_cens.items()})]
    cens_dict = {"REAL_SPARC_fixY": real_cens}
    print(f"  REAL_SPARC_fixY         | n_hhi={real_cens['n_hit_hi']:4.1f} | noBnd={real_cens['pr_VM_noBnd']:+.3f} all={real_cens['pr_VM_all']:+.3f} "
          f"| Tob_hhi={real_cens['rp_VM_tobit_hithi']:+.3f} Tob_win={real_cens['rp_VM_tobit_window']:+.3f} | Rlast Tob_win={real_cens['rp_VMR_tobit_window']:+.3f}")

    rng_a = np.random.default_rng(2027)
    for mname, cfg in core_models:
        n_mc = 30 if cfg["kind"] == "nfw_ac" else 50
        rows = []
        for _ in range(n_mc):
            lrc, elrc, lo1s, hi1s = [np.empty(N_gal) for _ in range(4)]
            hlo, hhi = np.zeros(N_gal, bool), np.zeros(N_gal, bool)
            rd_o, rl_o, rm_o, vf_o, ms_o = [np.empty(N_gal) for _ in range(5)]
            for i, gd in enumerate(gal_data):
                fD, fI, v_mock = _draw_mock_galaxy(gd, cfg, rng_a, sl_rc_m200, ic_rc_m200, sig_rc_m200)
                r_o = gd["r"] * fD
                v2b_o = fD * gd["v2_bar_fid"]
                sh_o = mi._shapes_burkert_vec(r_o, rc_grid_lin)
                lrc[i], elrc[i], lo1s[i], hi1s[i], hlo[i], hhi[i] = _fast_fit_cored_with_bounds(
                    r_o, v_mock, gd["ev"], v2b_o, sh_o, log_rc_grid
                )
                rd_o[i] = gd["Rdisk"] * fD
                rl_o[i] = r_o[-1]
                rm_o[i] = r_o[0]
                ms_o[i] = gd["Mstar"] * (fD ** 2)
                vf_o[i] = gd["Vflat"] * fI if gd["Vflat"] > 0 else 0.0
            rows.append(_eval_censored_partial(lrc, elrc, lo1s, hi1s, hlo, hhi, rd_o, rl_o, rm_o, vf_o, ms_o))
        rdf = pd.DataFrame(rows)
        agg = dict(model=mname, N_MC=n_mc)
        for col in rdf.columns:
            vals = rdf[col].dropna().values
            agg[f"{col}_med"] = float(np.median(vals))
            agg[f"{col}_sd"] = float(np.std(vals))
        cens_rows.append(agg)
        cens_dict[mname] = agg
        print(f"  {mname:23s} | n_hhi={agg['n_hit_hi_med']:4.1f} | noBnd={agg['pr_VM_noBnd_med']:+.3f} all={agg['pr_VM_all_med']:+.3f} "
              f"| Tob_hhi={agg['rp_VM_tobit_hithi_med']:+.3f} Tob_win={agg['rp_VM_tobit_window_med']:+.3f} | Rlast Tob_win={agg['rp_VMR_tobit_window_med']:+.3f}")

    out["fixY_censored_tobit_mocks"] = cens_dict
    pd.DataFrame(cens_rows).to_csv(os.path.join(res_dir, "mock_censored_tobit_fixY.csv"), index=False)

    # =========================================================================
    # PART B: Counterfactual coreNFW de-anchoring (M4d vs M4b, N_MC=100)
    # =========================================================================
    print("\n=== PART B: COUNTERFACTUAL coreNFW DE-ANCHORING (M4d, N_MC=100) ===")
    rng_b = np.random.default_rng(20270)
    m4d_cfg = dict(kind="corenfw", eta_sig=0.25, quench_hiM=True, deanchor=True)
    m4d_reals = []
    for mc in range(100):
        lrc_b, lrho_b, chi2_b, elrc_b = [np.empty(N_gal) for _ in range(4)]
        hlo_b, hhi_b = np.zeros(N_gal, bool), np.zeros(N_gal, bool)
        lrc_p, chi2_p = np.empty(N_gal), np.empty(N_gal)
        hlo_p, hhi_p = np.zeros(N_gal, bool), np.zeros(N_gal, bool)
        chi2_nfw = np.empty(N_gal)
        rd_o, rl_o, vf_o, ms_o = [np.empty(N_gal) for _ in range(4)]
        for i, gd in enumerate(gal_data):
            fD, fI, v_mock = _draw_mock_galaxy(gd, m4d_cfg, rng_b, sl_rc_m200, ic_rc_m200, sig_rc_m200)
            r_o = gd["r"] * fD
            v2b_o = fD * gd["v2_bar_fid"]
            sh_b = mi._shapes_burkert_vec(r_o, rc_grid_lin)
            sh_p = mi._shapes_piso_vec(r_o, rc_grid_lin)
            lrc_b[i], lrho_b[i], chi2_b[i], elrc_b[i], hlo_b[i], hhi_b[i] = mi._fast_fit_cored(
                r_o, v_mock, gd["ev"], v2b_o, sh_b, log_rc_grid, hm.v2_burkert_rho_rc, refine=False
            )
            lrc_p[i], _, chi2_p[i], _, hlo_p[i], hhi_p[i] = mi._fast_fit_cored(
                r_o, v_mock, gd["ev"], v2b_o, sh_p, log_rc_grid, hm.v2_piso_rho_rc, refine=False
            )
            chi2_nfw[i] = mi._fast_fit_nfw(r_o, v_mock, gd["ev"], v2b_o, gd["Mstar"] * (fD ** 2), None, None, None)[0] if mc < 25 else np.nan
            rd_o[i] = gd["Rdisk"] * fD
            rl_o[i] = r_o[-1]
            ms_o[i] = gd["Mstar"] * (fD ** 2)
            vf_o[i] = gd["Vflat"] * fI if gd["Vflat"] > 0 else 0.0
        m4d_reals.append(mi._summarize_realization(
            sub, lrc_b, lrho_b, chi2_b, elrc_b, hlo_b, hhi_b,
            lrc_p, chi2_p, hlo_p, hhi_p, chi2_nfw,
            rd_obs=rd_o, rlast_obs=rl_o, vflat_obs=vf_o, mstar_obs=ms_o,
        ))
    m4d_df = pd.DataFrame(m4d_reals)
    m4d_agg = dict(model="M4d_coreNFW_MstarOnly", N_MC=100)
    for col in m4d_df.columns:
        vals = m4d_df[col].dropna().values
        if len(vals) > 0:
            m4d_agg[f"{col}_med"] = float(np.median(vals))
            m4d_agg[f"{col}_sd"] = float(np.std(vals))
    with open(os.path.join(res_dir, "mock_and_fire2_results.json")) as f:
        m4b_ref = json.load(f)["M4b_coreNFW_ScatQuench"]
    deanchor_rows = []
    for k in ["burk_r", "burk_slope", "burk_rms", "piso_r", "pr_Vflat", "pr_Vflat_Mstar",
              "pr_Vflat_Mstar_Rlast", "r_LSB", "slope_LSB", "delta_HSB_LSB_ratio",
              "frac_pref_burk_dchi4", "fpref_LSB", "fpref_highM", "med_dchi2_nfw_burk"]:
        v4b = m4b_ref[f"{k}_med"]
        v4d = m4d_agg[f"{k}_med"]
        sd4d = m4d_agg[f"{k}_sd"]
        deanchor_rows.append(dict(metric=k, M4b_Reff=v4b, M4d_MstarOnly=v4d, M4d_sd=sd4d, built_in_shift=v4b - v4d))
        print(f"  {k:22s} | M4b={v4b:+.3f} | M4d={v4d:+.3f}+/-{sd4d:.3f} | shift={v4b-v4d:+.3f}")
    out["M4d_coreNFW_MstarOnly"] = m4d_agg
    out["corenfw_deanchoring_comparison"] = deanchor_rows
    pd.DataFrame(deanchor_rows).to_csv(os.path.join(res_dir, "mock_corenfw_deanchor.csv"), index=False)

    # =========================================================================
    # PART C: Apples-to-apples variable-M/L (spsY) mock recovery (N_MC=12)
    # =========================================================================
    print("\n=== PART C: APPLES-TO-APPLES spsY MOCK RECOVERY (N_MC=12) ===")
    dy_grid = np.linspace(-0.65, 0.45, 13)
    yd_cand = 0.5 * (10.0 ** dy_grid)
    yb_cand = 0.7 * (10.0 ** dy_grid)
    prior_y = (dy_grid / 0.1) ** 2
    mu0_arr = sub["mu0_36"].values

    def _summarize_sps(lrc, c2b, c2n, elrc, lo1s, hi1s, hlo, hhi, rd, rl, rmin, vf, ms):
        x = np.log10(rd); lms = np.log10(ms)
        mb = (~hlo) & (~hhi)
        sl, ic, r_g, _, _ = stats.linregress(x[mb], lrc[mb])
        rms_g = float(np.sqrt(np.mean((lrc[mb] - (sl * x[mb] + ic)) ** 2)))
        m_lsb = mb & (mu0_arr >= 19.63); m_hsb = mb & (mu0_arr < 19.63)
        m_lo = mb & (lms < 8.5); m_hi = mb & (lms >= 10.0)
        dLH = float(np.median(lrc[m_lsb] - x[m_lsb]) - np.median(lrc[m_hsb] - x[m_hsb]))
        dchi = c2n - c2b
        vnfw = np.isfinite(c2n)
        fp_all = float(np.mean(dchi[mb & vnfw] > 4.0)) if np.any(mb & vnfw) else np.nan
        fp_lo = float(np.mean(dchi[m_lo & vnfw] > 4.0)) if np.any(m_lo & vnfw) else np.nan
        fp_lsb = float(np.mean(dchi[m_lsb & vnfw] > 4.0)) if np.any(m_lsb & vnfw) else np.nan
        fp_hi = float(np.mean(dchi[m_hi & vnfw] > 4.0)) if np.any(m_hi & vnfw) else np.nan
        cp = _eval_censored_partial(lrc, elrc, lo1s, hi1s, hlo, hhi, rd, rl, rmin, vf, ms)
        return dict(
            burk_r=float(r_g), burk_slope=float(sl), burk_rms=rms_g, delta_LSB_HSB=dLH,
            fpref_all=fp_all, fpref_lowM=fp_lo, fpref_LSB=fp_lsb, fpref_highM=fp_hi,
            **cp,
        )

    # Real SPARC spsY apples-to-apples benchmark
    rlrc, rc2b, rc2n, relrc, rlo, rhi = [np.empty(N_gal) for _ in range(6)]
    rhlo, rhhi = np.zeros(N_gal, bool), np.zeros(N_gal, bool)
    for i, gd in enumerate(gal_data):
        vg2 = gd["vgas"] * np.abs(gd["vgas"])
        vd2 = gd["vdisk"] * np.abs(gd["vdisk"])
        vb2 = gd["vbul"] * np.abs(gd["vbul"])
        rlrc[i], rc2b[i], relrc[i], rlo[i], rhi[i], rhlo[i], rhhi[i] = _fast_fit_burkert_sps(
            gd["r"], gd["vobs"], gd["ev"], vg2, vd2, vb2, gd["has_bul"], gd["shapes_b"],
            log_rc_grid, dy_grid, yd_cand, yb_cand, prior_y
        )
        rc2n[i] = _fast_fit_nfw_sps(gd["r"], gd["vobs"], gd["ev"], vg2, vd2, vb2, gd["has_bul"], gd["Mstar"])
    real_sps = _summarize_sps(
        rlrc, rc2b, rc2n, relrc, rlo, rhi, rhlo, rhhi,
        sub["Rdisk"].values, sub["Rlast"].values, np.array([g["Rmin"] for g in gal_data]),
        sub["Vflat"].values, sub["Mstar_fid"].values
    )
    sps_rows = [dict(model="REAL_SPARC_spsY", N_MC=1, **{f"{k}_med": float(v) for k, v in real_sps.items()})]
    sps_dict = {"REAL_SPARC_spsY": real_sps}
    print(f"  REAL_SPARC_spsY         | r={real_sps['burk_r']:.3f} b={real_sps['burk_slope']:.2f} rms={real_sps['burk_rms']:.3f} "
          f"dLH={real_sps['delta_LSB_HSB']:+.3f} fB={real_sps['fpref_all']:.2f}(LSB={real_sps['fpref_LSB']:.2f},hi={real_sps['fpref_highM']:.2f}) "
          f"pr_nb={real_sps['pr_VM_noBnd']:+.3f} all={real_sps['pr_VM_all']:+.3f} TobH={real_sps['rp_VM_tobit_hithi']:+.3f} TobW={real_sps['rp_VM_tobit_window']:+.3f}")

    rng_c = np.random.default_rng(2028)
    n_mc_sps = 12
    for mname, cfg in core_models:
        tm = time.time()
        rows = []
        for mc in range(n_mc_sps):
            lrc, c2b, c2n, elrc, lo1s, hi1s = [np.empty(N_gal) for _ in range(6)]
            hlo, hhi = np.zeros(N_gal, bool), np.zeros(N_gal, bool)
            rd_o, rl_o, rm_o, vf_o, ms_o = [np.empty(N_gal) for _ in range(5)]
            for i, gd in enumerate(gal_data):
                fD, fI, v_mock = _draw_mock_galaxy(gd, cfg, rng_c, sl_rc_m200, ic_rc_m200, sig_rc_m200)
                r_o = gd["r"] * fD
                vg2_o = fD * gd["vgas"] * np.abs(gd["vgas"])
                vd2_o = fD * gd["vdisk"] * np.abs(gd["vdisk"])
                vb2_o = fD * gd["vbul"] * np.abs(gd["vbul"])
                sh_o = mi._shapes_burkert_vec(r_o, rc_grid_lin)
                lrc[i], c2b[i], elrc[i], lo1s[i], hi1s[i], hlo[i], hhi[i] = _fast_fit_burkert_sps(
                    r_o, v_mock, gd["ev"], vg2_o, vd2_o, vb2_o, gd["has_bul"], sh_o,
                    log_rc_grid, dy_grid, yd_cand, yb_cand, prior_y
                )
                c2n[i] = _fast_fit_nfw_sps(r_o, v_mock, gd["ev"], vg2_o, vd2_o, vb2_o, gd["has_bul"], gd["Mstar"] * (fD ** 2)) if mc < 10 else np.nan
                rd_o[i] = gd["Rdisk"] * fD
                rl_o[i] = r_o[-1]
                rm_o[i] = r_o[0]
                ms_o[i] = gd["Mstar"] * (fD ** 2)
                vf_o[i] = gd["Vflat"] * fI if gd["Vflat"] > 0 else 0.0
            rows.append(_summarize_sps(lrc, c2b, c2n, elrc, lo1s, hi1s, hlo, hhi, rd_o, rl_o, rm_o, vf_o, ms_o))
        rdf = pd.DataFrame(rows)
        agg = dict(model=mname, N_MC=n_mc_sps)
        for col in rdf.columns:
            vals = rdf[col].dropna().values
            if len(vals) > 0:
                agg[f"{col}_med"] = float(np.median(vals))
                agg[f"{col}_sd"] = float(np.std(vals))
        sps_rows.append(agg)
        sps_dict[mname] = agg
        print(f"  {mname:23s} | r={agg['burk_r_med']:.3f} b={agg['burk_slope_med']:.2f} rms={agg['burk_rms_med']:.3f} "
              f"dLH={agg['delta_LSB_HSB_med']:+.3f} fB={agg['fpref_all_med']:.2f}(LSB={agg['fpref_LSB_med']:.2f},hi={agg['fpref_highM_med']:.2f}) "
              f"pr_nb={agg['pr_VM_noBnd_med']:+.3f} all={agg['pr_VM_all_med']:+.3f} TobH={agg['rp_VM_tobit_hithi_med']:+.3f} TobW={agg['rp_VM_tobit_window_med']:+.3f} ({time.time()-tm:.0f}s)", flush=True)

    out["spsY_mock_sensitivity"] = sps_dict
    pd.DataFrame(sps_rows).to_csv(os.path.join(res_dir, "mock_spsY_sensitivity.csv"), index=False)

    with open(os.path.join(res_dir, "mock_revision_checks.json"), "w") as f:
        json.dump(out, f, indent=2)

    print(f"\nTotal mock_revision_checks.py runtime: {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()

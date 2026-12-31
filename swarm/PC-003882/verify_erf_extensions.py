#!/usr/bin/env python3
"""
Fast (~3 s) standalone verification & extension diagnostics for Round-2 ERF benchmarks:
  1. EA24 CESM2 continuum evaluated on Mitevski et al. (2025)'s exact non-exponential
     step-ERF curves (CESM1-LE 20-yr steps and 1D RCE Konrad, data/mitevski2025_erf_steps.json),
     which span 1/16x-16x CO2 (covering EA24 dT in [-7.46, +17.88] K with zero extrapolation).
  2. Exact Bloch-Johnson et al. (2021) 2D quadratic energy-balance equilibrium warming
     (Eqs. 8, 9, 13-15) decomposing Delta-Delta-T_2x = dT_4x/2 - dT_2x into forcing
     nonlinearity (dC_F), feedback CO2 dependence (dC_lambda), and feedback temperature
     dependence (dT_lambda) across the ERF-to-IRF benchmarks.
  3. Non-Gaussian bimodal (50/50 +/-Delta) inter-GCM beta_{F,m} mixture (directly modeling
     Bloch-Johnson et al. 2021's 7/14 positive vs 7/14 negative dC_F split) and
     model-family-matched ERF assignment on DeepMIP (assigning CESM1.2 Mitevski25's
     CESM1-LE ERF beta_F=0.070 while assigning non-CESM models BJ21's 0.0042, plus a
     HadCM3-negative sensitivity matching BJ21 Fig. 1b).
"""

from __future__ import annotations

import json
import math
import os
import time

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
from scipy.interpolate import PchipInterpolator

import analyze_state_dep_feedback as main_mod

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data")
OUT_JSON = os.path.join(HERE, "erf_extensions_summary.json")


def check_ea24_nonexp_m25(ref_summary: dict) -> dict:
    d1c = np.loadtxt(os.path.join(DATA_DIR, "fig1c.txt"), comments="%", delimiter=",")
    d1w = np.loadtxt(os.path.join(DATA_DIR, "fig1w.txt"), comments="%", delimiter=",")
    d2 = np.loadtxt(os.path.join(DATA_DIR, "fig2.txt"), comments="%", delimiter=",")
    co2 = np.concatenate([d1c[::-1, 1], d1w[:, 1]])
    T = d2[:, 0]
    dT = T - main_mod.EA24_T0
    F_bg14 = d2[:, 1]
    N = d2[:, 2]
    t_arr = np.concatenate([-np.arange(1, 515)[::-1], np.arange(1, 280)]).astype(float)
    u = np.log2(co2 / main_mod.EA24_C0)
    f_pi_mask = (u >= 0.0) & (u <= 1.0)
    f2x_pi = float(np.polyfit(u[f_pi_mask], F_bg14[f_pi_mask], 1)[0])

    # Confirm exact domain coverage of Mitevski25 1/16x..16x (u in [-4, 4])
    in_dom = (u >= -4.0) & (u <= 4.0)
    dom_info = {
        "n_pts_in_1over16_to_16x": int(in_dom.sum()),
        "n_pts_total": int(len(u)),
        "dT_min_in_domain_K": round(float(dT[in_dom].min()), 2),
        "dT_max_in_domain_K": round(float(dT[in_dom].max()), 2),
        "u_at_dT_m6K": round(float(np.interp(-6.0, dT, u)), 3),
        "u_at_dT_p15K": round(float(np.interp(15.0, dT, u)), 3),
    }

    with open(os.path.join(DATA_DIR, "mitevski2025_erf_steps.json")) as f:
        m25 = json.load(f)
    u_int = np.array([-4.0, -3.0, -2.0, -1.0, 0.0, 1.0, 2.0, 3.0, 4.0])

    def build_pchip(steps):
        F = np.zeros(9)
        for k in range(3, -1, -1):
            F[k] = F[k + 1] - steps[k]
        for k in range(4, 8):
            F[k + 1] = F[k] + steps[k]
        return PchipInterpolator(u_int, F)

    ld_raw = main_mod.compute_ea24_ldiff(T, N - F_bg14, t_arr, half_win=3.0)
    m_lgm = (dT >= -7.0) & (dT <= -5.0) & np.isfinite(ld_raw)
    m_2x = (dT >= 2.0) & (dT <= 4.0) & np.isfinite(ld_raw)

    def summarize_F(F_arr):
        ld = main_mod.compute_ea24_ldiff(T, N - F_arr, t_arr, half_win=3.0)
        res = {}
        for lbl, lo, hi in [("cold_-6_to_0", -6, 0), ("warm_0_to_6", 0, 6), ("warm_6_to_15", 6, 15), ("warm_0_to_15", 0, 15), ("lgm_to_2x_-6_to_3", -6, 3)]:
            m = (dT >= lo) & (dT < hi) & np.isfinite(ld_raw)
            res[lbl] = round(float(np.polyfit(dT[m], ld[m], 1)[0]), 4)
        res["alpha_m6K"] = round(float(ld[m_lgm].mean()), 4)
        res["alpha_p3K"] = round(float(ld[m_2x].mean()), 4)
        res["diff_2x_minus_m6K"] = round(float(ld[m_2x].mean() - ld[m_lgm].mean()), 4)
        return res

    # Cross-check exact match with main script on uniform M25
    chk_m25 = summarize_F(main_mod.forcing_he23(co2, main_mod.EA24_C0, f2x_pi, main_mod.BETA_M25))
    ref_m25 = ref_summary["ea24_cesm2"]["lgm_vs_2x_cesm2"]["Mitevski25_b0.070"]
    assert chk_m25["diff_2x_minus_m6K"] == ref_m25["diff_2x_minus_m6K"], f"EA24 M25 mismatch: {chk_m25} vs {ref_m25}"

    out = {"domain_coverage": dom_info, "uniform_M25_b0.070_ref": chk_m25}
    for tag, steps in [
        ("CESM1_20yr_exact_scaledPI", m25["cesm1_le_20yr_step_ERF_Wm2"]),
        ("Konrad_1DRCE_exact_scaledPI", m25["konrad_1d_rce_ERF_Wm2"]),
    ]:
        pc = build_pchip(steps)
        sc = f2x_pi / float(pc(1.0))
        # Boundary extension applies only outside [-4,4] (dT < -7.46 K), strictly outside [-6, +15] K
        F_cur = np.where(
            u < -4.0,
            pc(-4.0) + steps[0] * (u + 4.0),
            np.where(u > 4.0, pc(4.0) + steps[-1] * (u - 4.0), pc(u)),
        ) * sc
        out[tag] = summarize_F(F_cur)
    return out


def bj21_eq9_dTeq(C: float, F_pi: float, lam_pi: float, dC_F: float, dC_lam: float, dT_lam: float) -> float:
    """Exact Bloch-Johnson et al. (2021) Eq. (9) stable equilibrium warming."""
    if abs(dT_lam) < 1e-12:
        return -(F_pi + 0.5 * dC_F * C) * C / (lam_pi + dC_lam * C)
    disc = (dC_lam ** 2 - dT_lam * dC_F) * C ** 2 + 2.0 * (lam_pi * dC_lam - F_pi * dT_lam) * C + lam_pi ** 2
    if disc < 0.0:
        return float("nan")
    dT = (-(lam_pi + dC_lam * C) - math.sqrt(disc)) / dT_lam
    # Verify exact Eq. (8) residual
    lhs = (F_pi + 0.5 * dC_F * C) * C
    rhs = -(lam_pi + dC_lam * C + 0.5 * dT_lam * dT) * dT
    assert abs(lhs - rhs) < 1e-11, f"BJ21 Eq. (8) residual: {abs(lhs - rhs)}"
    return dT


def check_bj21_eq9_decomposition(ref_summary: dict) -> dict:
    """Evaluate exact Bloch-Johnson et al. (2021) Eqs. (9, 13-15) across ERF & IRF headline models."""
    p = ref_summary["bayesian"]["posteriors"]
    dc = ref_summary["bayesian"]["bj21_dClambda_decomposition"]
    cases = [
        ("BJ21_14GCM_paper_mean", 4.01, -1.25, 0.017, 0.0256, 0.0290),
        ("M5p_BJ21_no_dClam", 3.93, p["M5p_BJ21_HistPat_LGMCooperPatOnly_DeepMIP"]["N(0.0,0.2^2)_weak"]["alpha0"]["p50"],
         3.93 * 0.0042, 0.0, p["M5p_BJ21_HistPat_LGMCooperPatOnly_DeepMIP"]["N(0.0,0.2^2)_weak"]["gamma"]["p50"]),
        ("M5p_BJ21_with_dClam0.0256", 3.93, dc["BJ21_b0.0042_dClam0.0256_exclX9"]["M5p"]["alpha0"]["p50"],
         3.93 * 0.0042, 0.0256, dc["BJ21_b0.0042_dClam0.0256_exclX9"]["M5p"]["gamma"]["p50"]),
        ("M5p_M25_no_dClam", 3.93, p["M5p_M25_HistPat_LGMCooperPatOnly_DeepMIP"]["N(0.0,0.2^2)_weak"]["alpha0"]["p50"],
         3.93 * math.log(1.0 + 0.070), 0.0, p["M5p_M25_HistPat_LGMCooperPatOnly_DeepMIP"]["N(0.0,0.2^2)_weak"]["gamma"]["p50"]),
        ("M5p_M25_with_dClam0.0256", 3.93, dc["M25_b0.070_dClam0.0256_exclX9"]["M5p"]["alpha0"]["p50"],
         3.93 * math.log(1.0 + 0.070), 0.0256, dc["M25_b0.070_dClam0.0256_exclX9"]["M5p"]["gamma"]["p50"]),
        ("M5p_He23_b0.175", 3.93, p["M5p_HistPat_LGMCooperPatOnly_He23_DeepMIP"]["N(0.0,0.2^2)_weak"]["alpha0"]["p50"],
         3.93 * math.log(1.0 + 0.175), 0.0, p["M5p_HistPat_LGMCooperPatOnly_He23_DeepMIP"]["N(0.0,0.2^2)_weak"]["gamma"]["p50"]),
    ]
    out = {}
    for name, F_pi, lam_pi, dC_F, dC_lam, dT_lam in cases:
        t2 = bj21_eq9_dTeq(1.0, F_pi, lam_pi, dC_F, dC_lam, dT_lam)
        t4 = bj21_eq9_dTeq(2.0, F_pi, lam_pi, dC_F, dC_lam, dT_lam)
        t8 = bj21_eq9_dTeq(3.0, F_pi, lam_pi, dC_F, dC_lam, dT_lam)
        ddt_tot = t4 / 2.0 - t2
        ddt_dCF = bj21_eq9_dTeq(2.0, F_pi, lam_pi, dC_F, 0.0, 0.0) / 2.0 - bj21_eq9_dTeq(1.0, F_pi, lam_pi, dC_F, 0.0, 0.0)
        ddt_dClam = bj21_eq9_dTeq(2.0, F_pi, lam_pi, 0.0, dC_lam, 0.0) / 2.0 - bj21_eq9_dTeq(1.0, F_pi, lam_pi, 0.0, dC_lam, 0.0)
        ddt_dTlam = bj21_eq9_dTeq(2.0, F_pi, lam_pi, 0.0, 0.0, dT_lam) / 2.0 - bj21_eq9_dTeq(1.0, F_pi, lam_pi, 0.0, 0.0, dT_lam)
        out[name] = {
            "dT_2x_K": round(t2, 3),
            "dT_4x_over_2_K": round(t4 / 2.0, 3),
            "dT_8x_over_3_K": round(t8 / 3.0, 3) if math.isfinite(t8) else None,
            "ddT_total_K": round(ddt_tot, 3),
            "ddT_forcing_dCF_K": round(ddt_dCF, 3),
            "ddT_cross_dClam_K": round(ddt_dClam, 3),
            "ddT_feedback_dTlam_K": round(ddt_dTlam, 3),
            "feedback_share_pct": round(100.0 * ddt_dTlam / ddt_tot, 1) if abs(ddt_tot) > 1e-6 else None,
            "forcing_share_pct": round(100.0 * ddt_dCF / ddt_tot, 1) if abs(ddt_tot) > 1e-6 else None,
        }
    return out


def check_bimodal_and_model_matched_beta(ref_summary: dict) -> dict:
    """Test bimodal +/-Delta inter-GCM ERF split and model-family-matched ERF on DeepMIP."""
    dm = main_mod.analyze_deepmip_and_cmip()
    dm_records = dm["transitions_4mod"]

    a0_grid = np.linspace(-3.5, 0.5, 401)
    g_grid = np.linspace(-0.5, 0.5, 401)
    AA_g, GG_g = np.meshgrid(a0_grid, g_grid, indexing="ij")
    lp_a0_grid = -0.5 * ((AA_g + 1.25) / 1.5) ** 2
    lp_g_weak = -0.5 * (GG_g / 0.2) ** 2

    hist = dict(mu_T=1.03, sig_T=0.20 / main_mod.SCALE90, mu_F=2.20, sig_F=0.70 / main_mod.SCALE90,
                mu_N=0.59, sig_N=0.35 / main_mod.SCALE90)
    lgm_base = dict(mu_T=-6.0, sig_T=1.0, mu_N=0.0, sig_N=0.0)
    ll_hist_pat = main_mod.log_lik_obs_gh(AA_g, GG_g, mu_dalpha=-0.5, sig_dalpha=0.5, **hist, gh_order=64)

    df_co2_wcrp20 = -2.27
    df_l_bj21 = df_co2_wcrp20 * (float(main_mod.forcing_he23(185.0, 280.0, 4.0, main_mod.BETA_BJ21))
                                 / float(main_mod.forcing_he23(185.0, 280.0, 4.0, 0.0)))
    ll_l0_bj21 = main_mod.log_lik_obs_gh(AA_g, GG_g, mu_F=-6.15 + df_l_bj21, sig_F=math.hypot(2.0, 0.26), **lgm_base, gh_order=64)
    ll_l51_bj21 = main_mod.log_lik_obs_gh(AA_g, GG_g, mu_F=-6.15 + df_l_bj21, sig_F=math.hypot(2.0, 0.26),
                                          mu_dalpha=+0.51, sig_dalpha=0.23, **lgm_base, gh_order=64)

    def ll_dm_bimodal(mu_b: float, delta: float, excl_x9: bool = True, tau_m: float = 0.8, frac_err: float = 0.15):
        pts = [r for r in dm_records if not (excl_x9 and r["model"] == "CESM1.2" and r["c2"] == 9.0)]
        by_mod = {}
        for pt in pts:
            by_mod.setdefault(pt["model"], []).append(pt)
        ll_tot = np.zeros_like(GG_g, dtype=float)
        for mod, mpts in by_mod.items():
            xs = np.array([pt["T_mid_above_PI"] for pt in mpts])
            ys_ref = np.array([
                -(float(main_mod.forcing_he23(pt["c2"] * 280.0, 280.0, 4.0, mu_b)
                        - main_mod.forcing_he23(pt["c1"] * 280.0, 280.0, 4.0, mu_b))) / pt["dT_step"]
                for pt in mpts
            ])
            sigs = np.maximum(frac_err * np.abs(ys_ref), 0.15)
            S = np.diag(sigs ** 2) + tau_m ** 2 * np.ones((len(xs), len(xs)))
            S_inv = np.linalg.inv(S)
            c0 = -0.5 * (len(xs) * math.log(2.0 * math.pi) + math.log(np.linalg.det(S)))
            ll_branches = []
            for bn in [mu_b - delta, mu_b + delta]:
                ys_n = np.array([
                    -(float(main_mod.forcing_he23(pt["c2"] * 280.0, 280.0, 4.0, bn)
                            - main_mod.forcing_he23(pt["c1"] * 280.0, 280.0, 4.0, bn))) / pt["dT_step"]
                    for pt in mpts
                ])
                r = ys_n[None, None, :] - (AA_g[..., None] + GG_g[..., None] * xs[None, None, :])
                ll_branches.append(c0 - 0.5 * np.einsum("...i,ij,...j->...", r, S_inv, r) + math.log(0.5))
            arr = np.array(ll_branches)
            mx = np.max(arr, axis=0)
            ll_tot += mx + np.log(np.sum(np.exp(arr - mx[None, ...]), axis=0))
        return ll_tot

    def ll_dm_model_map(beta_map: dict, excl_x9: bool = True):
        recs = []
        for r in dm_records:
            bm = beta_map[r["model"]]
            rc = dict(r)
            df_s = float(main_mod.forcing_he23(r["c2"] * 280.0, 280.0, 4.0, bm)
                         - main_mod.forcing_he23(r["c1"] * 280.0, 280.0, 4.0, bm))
            rc["alpha_bm"] = -df_s / r["dT_step"]
            recs.append(rc)
        return main_mod.log_lik_deepmip_fe(AA_g, GG_g, recs, beta_f="m", excl_x9=excl_x9)

    # Limiting-case assertion: delta=0 bimodal matches M5p_BJ21 from main script to <= 0.0001
    p_chk = main_mod.summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_l51_bj21 + ll_dm_bimodal(main_mod.BETA_BJ21, 0.0, True))
    p_ref = ref_summary["bayesian"]["posteriors"]["M5p_BJ21_HistPat_LGMCooperPatOnly_DeepMIP"]["N(0.0,0.2^2)_weak"]
    assert abs(p_chk["gamma"]["p50"] - p_ref["gamma"]["p50"]) <= 1e-4, f"Bimodal delta=0 mismatch: {p_chk} vs {p_ref}"

    out = {"bimodal_50_50_BJ21_mu0.0042": {}, "model_family_matched_ERF": {}}
    for delta in [0.05, 0.07]:
        ll_ex9 = ll_dm_bimodal(main_mod.BETA_BJ21, delta, excl_x9=True)
        ll_in9 = ll_dm_bimodal(main_mod.BETA_BJ21, delta, excl_x9=False)
        out["bimodal_50_50_BJ21_mu0.0042"][f"delta_{delta:.2f}"] = {
            "M4": main_mod.summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_l0_bj21 + ll_ex9),
            "M5p": main_mod.summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_l51_bj21 + ll_ex9),
            "M5pc_inclX9": main_mod.summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_l51_bj21 + ll_in9),
        }

    # Model-family matched:
    # (A) CESM1.2 gets Mitevski25 CESM1-LE ERF (0.070), others get BJ21 mean (0.0042)
    # (B) CESM1.2 gets 0.070, HadCM3B gets negative ERF (-0.050, per BJ21 Fig. 1b HadCM3L), GFDL/COSMOS get BJ21 mean (0.0042)
    for tag, bmap in [
        ("CESM1.2_M25_0.070__others_BJ21_0.0042", {"CESM1.2": 0.070, "GFDL_CM2.1": 0.0042, "HadCM3B": 0.0042, "COSMOS": 0.0042}),
        ("CESM1.2_M25_0.070__HadCM3B_neg0.050__others_0.0042", {"CESM1.2": 0.070, "GFDL_CM2.1": 0.0042, "HadCM3B": -0.050, "COSMOS": 0.0042}),
    ]:
        ll_ex9 = ll_dm_model_map(bmap, excl_x9=True)
        ll_in9 = ll_dm_model_map(bmap, excl_x9=False)
        out["model_family_matched_ERF"][tag] = {
            "beta_map": bmap,
            "M4": main_mod.summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_l0_bj21 + ll_ex9),
            "M5p": main_mod.summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_l51_bj21 + ll_ex9),
            "M5pc_inclX9": main_mod.summarize_2d_posterior(a0_grid, g_grid, lp_a0_grid + lp_g_weak + ll_hist_pat + ll_l51_bj21 + ll_in9),
        }
    return out


def main():
    t0 = time.time()
    with open(os.path.join(HERE, "results_summary.json")) as f:
        ref_summary = json.load(f)
    res = {
        "ea24_nonexp_mitevski25": check_ea24_nonexp_m25(ref_summary),
        "bj21_eq9_2d_ecs_decomposition": check_bj21_eq9_decomposition(ref_summary),
        "bimodal_and_model_matched_beta": check_bimodal_and_model_matched_beta(ref_summary),
        "runtime_s": round(time.time() - t0, 2),
    }
    with open(OUT_JSON, "w") as f:
        json.dump(res, f, indent=2)
    print(f"ERF extensions verified in {res['runtime_s']} s -> {OUT_JSON}")
    print(json.dumps(res["ea24_nonexp_mitevski25"], indent=2))
    print(json.dumps(res["bj21_eq9_2d_ecs_decomposition"], indent=2))
    for grp, dct in res["bimodal_and_model_matched_beta"].items():
        print(f"\n=== {grp} ===")
        for k, v in dct.items():
            for mk in ["M4", "M5p", "M5pc_inclX9"]:
                g = v[mk]["gamma"]
                print(f"  {k} | {mk:11s}: {g['p50']:+.4f} [{g['p05']:+.4f}, {g['p95']:+.4f}] (P>0={v[mk]['P_gamma_gt_0']:.4f})")


if __name__ == "__main__":
    main()

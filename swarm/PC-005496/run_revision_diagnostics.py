"""Standalone corroborating diagnostics for the PC-005496 revision.

Computes and saves data/revision_diagnostics.json without altering the baseline
smooth_results.json / abrupt_results.json predictions:
1. Continuum single-mode unfitted-rheology minimax bounds over ALL single constant lambda > 0
   on the three tests NOT used in the SAOS fit (F1 CaBER onset, F1 high-shear Psi_1, F2 high-shear
   Psi_1) — for both shear-viscosity-matched mFENE-CR and non-viscosity-matched FENE-P (with
   steady shear-viscosity mismatch, consistent c*lam_z scaling, free (eta_p, lam) check, and
   CaBER crossing-level sensitivity at 50, 100, and 200 Pa s).
2. Continuum single-lambda smooth-channel sweeps across Fluid 1 (F1_sC, F1_sE, F1_sCE; 27 pts)
   and Fluid 2 (F2_sC; 8 pts), illustrating the opposing lambda pull between smooth
   expansion and contraction and showing why Prony-3 behaves near ~0.058 s on smooth F1.
3. Finer Q-continuation convergence check for Fluid 2 axisymmetric C-E Prony-3 at
   Q = 45, 50 ml/min (Wi_z = 48.8, 54.25), confirming the jump to 2.2271 is a converged
   sharp-corner discrete branch (rhs_rel = 2.04e-4, max_trA = 567.4 / 576 = 0.985 L^2)
   and evaluating the resulting 77-point converged score vs single-time lambda_N1.
4. Out-of-sample 11th-dataset check on data/f1_abruptCE_10p6_flush.csv (shorter throat
   l_c = 10.6 mm abrupt 4:1:4 planar C-E, 7 pre-instability points Q = 20..80 ml/min)
   plus paired point-level statistics (win rate, Wilcoxon test, paired bootstrap 95% CI)
   comparing lambda_N1 vs Prony-3 on the 59-, 57-, and 75-point identical-point sets.
"""
import json
import math
import os
import time
import numpy as np
from scipy.optimize import brentq, least_squares
from scipy.stats import wilcoxon

from rheology_analysis import (
    load_csv, carreau_eta, fene_cr_shear, fene_p_shear,
    fene_cr_uniaxial_ext, fene_p_uniaxial_ext, maxwell_saos,
)
from lubrication_solver import make_geometry, solve_channel
from stokes_2d_viscoelastic import Stokes2DSolver
from run_abrupt_experiments import build_axisym_CE_mesh, build_abrupt_CE_mesh
from run_unified_criterion import load_csv_err, avg_replicates_err, score_curve

DIR = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(DIR, "data")


def main():
    t0 = time.time()
    rf = json.load(open(os.path.join(DATA, "rheology_fits.json")))
    un = json.load(open(os.path.join(DATA, "unified_results.json")))
    f1 = rf["fluid1"]["params"]
    f2 = rf["fluid2"]["params"]
    cp1 = (f1["eta0"], f1["eta_inf"], f1["lam_ca"], f1["n"])
    cp2 = (f2["eta0"], 0.0, f2["lam_ca"], f2["n"])
    p3_2 = rf["fluid2"]["saos_models"]["prony_3"]
    W = 0.010
    dc = 1.75e-3
    ed_exp = 2.803

    # ------------------------------------------------------------------
    # 1. Continuum single-mode unfitted-rheology minimax (Fluid 1 & Fluid 2)
    #    Evaluated strictly on the 3 tests NOT used in the SAOS fit:
    #    F1 CaBER onset, F1 high-shear Psi_1, and F2 high-shear Psi_1.
    # ------------------------------------------------------------------
    w_gp1, gp1, _ = load_csv("f1_Gp.csv"); mg1 = w_gp1 < 300.0
    w_gpp1, gpp1, _ = load_csv("f1_Gpp.csv")
    eta_s_meas = rf["fluid1"]["eta_s_meas"]
    gppp1 = gpp1 - eta_s_meas * w_gpp1
    mg1b = (gppp1 > 0.05) & (w_gpp1 < 300.0)
    g1, psi1, _ = load_csv("f1_Psi1.csv"); m1h = (psi1 < 0.20) & (g1 >= 80.0)
    g1h, p1h = g1[m1h], psi1[m1h]
    g_eta1, eta1, _ = load_csv("f1_eta_sol.csv")
    eta_car1 = carreau_eta(g_eta1, f1["eta0"], f1["eta_inf"], f1["lam_ca"], f1["n"])
    car1_rmse = float(np.sqrt(np.mean((eta_car1 - eta1) ** 2)))

    w_gp2, gp2, _ = load_csv("f2_Gp.csv"); mg2 = w_gp2 < 300.0
    w_gpp2, gpp2, _ = load_csv("f2_Gpp.csv"); mg2b = (w_gpp2 < 300.0) & (gpp2 > 0.05)
    g2, psi2, _ = load_csv("f2_Psi1.csv"); m2h = g2 >= 150.0
    g2h, p2h = g2[m2h], psi2[m2h]
    g2_eta_grid = np.geomspace(1.0, 1000.0, 100)
    eta_car2 = carreau_eta(g2_eta_grid, f2["eta0"], 0.0, f2["lam_ca"], f2["n"])
    p3_1 = rf["fluid1"]["saos_models"]["prony_3"]

    def saos_err_f1(ep, lk):
        gp_p, _ = maxwell_saos(w_gp1[mg1], [ep], [lk])
        _, gppp_p = maxwell_saos(w_gpp1[mg1b], [ep], [lk])
        return float(np.sqrt(np.mean(np.concatenate([np.log10(gp_p / gp1[mg1]), np.log10(gppp_p / gppp1[mg1b])]) ** 2)))

    def exact_unfitted_minimax(shear_fn, ext_fn, eta_thresh=100.0):
        wi_t = float(brentq(
            lambda w: 3.0 * f1["eta_s"] + ext_fn(np.array([w]), f1["eta_p"], 1.0, f1["L"])[0] - eta_thresh,
            0.40, 1.0,
        ))
        f1_psi = lambda lk: float(np.sqrt(np.mean(np.log10(shear_fn(g1h, f1["eta_p"], lk, f1["L"])[2] / p1h) ** 2)))
        f1_cab = lambda lk: float(abs(np.log10((wi_t / lk) / ed_exp)))
        f2_psi = lambda lk: float(np.sqrt(np.mean(np.log10(shear_fn(g2h, f2["eta_p"], lk, f2["L"])[2] / p2h) ** 2)))

        # F1 2-test unfitted minimax (exact crossing of Psi1 and CaBER log10 errors)
        lk1 = float(brentq(lambda lk: f1_psi(lk) - f1_cab(lk), 0.04, 0.25))
        w_f1 = f1_psi(lk1)

        # F2 Psi1 minimum over all lambda_2 > 0
        lams2 = np.geomspace(0.002, 0.5, 800)
        p2_vals = np.array([f2_psi(l) for l in lams2])
        i2 = int(np.argmin(p2_vals))
        lk2 = float(lams2[i2]); p2_min = float(p2_vals[i2])

        # Consistent ratio c = lam_i / lam_{z,i} across both fluids (3 unfitted tests)
        c_star = float(brentq(lambda c: f2_psi(c * f2["lam_z"]) - f1_cab(c * f1["lam_z"]), 0.10, 1.0))
        f1_p_c = f1_psi(c_star * f1["lam_z"])
        f2_p_c = f2_psi(c_star * f2["lam_z"])
        cab_c = f1_cab(c_star * f1["lam_z"])
        w_cons = float(max(f1_p_c, f2_p_c, cab_c))

        return {
            "wi_thresh": wi_t,
            "f1_2test_indep": {
                "lam1": lk1, "worst": float(w_f1), "f1_psi1": float(w_f1),
                "f1_caber_log": float(f1_cab(lk1)), "ed_thresh": float(wi_t / lk1),
                "caber_rel_err": float((wi_t / lk1 - ed_exp) / ed_exp),
                "f1_saos_fit_ref": saos_err_f1(f1["eta_p"], lk1),
            },
            "f2_psi1_min": {"lam2": lk2, "f2_psi1": p2_min},
            "all3_indep_worst": float(max(w_f1, p2_min)),
            "all3_consistent_c_lam_z": {
                "c_star": c_star, "lam1": float(c_star * f1["lam_z"]), "lam2": float(c_star * f2["lam_z"]),
                "worst": w_cons, "f1_psi1": f1_p_c, "f2_psi1": f2_p_c, "f1_caber_log": cab_c,
                "ed_thresh": float(wi_t / (c_star * f1["lam_z"])),
            },
        }

    mm_cr_100 = exact_unfitted_minimax(fene_cr_shear, fene_cr_uniaxial_ext, 100.0)
    mm_fp_100 = exact_unfitted_minimax(fene_p_shear, fene_p_uniaxial_ext, 100.0)
    wi_100_f1 = mm_cr_100["wi_thresh"]

    # Inside the CaBER +-25% band for fixed-eta_p mFENE-CR and FENE-P
    lams_f1 = np.geomspace(0.005, 1.0, 500)
    f1_ed100_cr = wi_100_f1 / lams_f1
    in_cab = np.abs(f1_ed100_cr - ed_exp) / ed_exp <= 0.25
    f1_psi1_cr_band = np.array([float(np.sqrt(np.mean(np.log10(fene_cr_shear(g1h, f1["eta_p"], lk, f1["L"])[2] / p1h) ** 2))) for lk in lams_f1[in_cab]])
    f1_saos_cr_band = np.array([saos_err_f1(f1["eta_p"], lk) for lk in lams_f1[in_cab]])

    # Free (eta_p, lam) check on F1 2 unfitted tests (mFENE-CR)
    best_2d_pc = (999.0, {})
    for ep in np.linspace(0.25, 1.20, 96):
        wi100 = float(brentq(
            lambda w: 3.0 * f1["eta_s"] + fene_cr_uniaxial_ext(np.array([w]), ep, 1.0, f1["L"])[0] - 100.0,
            0.35, 1.50,
        ))
        for lk in np.geomspace(0.05, 0.30, 160):
            pe = float(np.sqrt(np.mean(np.log10(fene_cr_shear(g1h, ep, lk, f1["L"])[2] / p1h) ** 2)))
            ce = float(abs(np.log10((wi100 / lk) / ed_exp)))
            if max(pe, ce) < best_2d_pc[0]:
                best_2d_pc = (max(pe, ce), {
                    "eta_p": float(ep), "lam": float(lk), "psi1": pe, "caber_log": ce,
                    "ed100": float(wi100 / lk), "saos_fit_ref": saos_err_f1(ep, lk),
                })

    # CaBER crossing-level sensitivity (50, 100, 200 Pa s)
    caber_thresh_sens = {}
    p3_f1_psi = float(np.sqrt(np.mean(np.log10(sum(fene_cr_shear(g1h, e, l, f1["L"])[2] for e, l in zip(p3_1["ep"], p3_1["lam"])) / p1h) ** 2)))
    p3_f2_psi = float(np.sqrt(np.mean(np.log10(sum(fene_cr_shear(g2h, e, l, f2["L"])[2] for e, l in zip(p3_2["ep"], p3_2["lam"])) / p2h) ** 2)))
    fpz_f1_psi = float(np.sqrt(np.mean(np.log10(fene_p_shear(g1h, f1["eta_p"], f1["lam_z"], f1["L"])[2] / p1h) ** 2)))
    fpz_f2_psi = float(np.sqrt(np.mean(np.log10(fene_p_shear(g2h, f2["eta_p"], f2["lam_z"], f2["L"])[2] / p2h) ** 2)))
    for th in [50.0, 100.0, 200.0]:
        mc_t = exact_unfitted_minimax(fene_cr_shear, fene_cr_uniaxial_ext, th)
        fp_t = exact_unfitted_minimax(fene_p_shear, fene_p_uniaxial_ext, th)
        ed_p3 = float(brentq(lambda e: 3.0 * f1["eta_s"] + sum(fene_cr_uniaxial_ext(np.array([e]), ep, l, f1["L"])[0] for ep, l in zip(p3_1["ep"], p3_1["lam"])) - th, 1.0, 10.0))
        ed_fpz = float(brentq(lambda e: 3.0 * f1["eta_s"] + fene_p_uniaxial_ext(np.array([e]), f1["eta_p"], f1["lam_z"], f1["L"])[0] - th, 1.0, 10.0))
        caber_thresh_sens[f"{int(th)}_Pas"] = {
            "prony3_ed": ed_p3, "prony3_caber_log": float(abs(np.log10(ed_p3 / ed_exp))),
            "prony3_worst3": float(max(abs(np.log10(ed_p3 / ed_exp)), p3_f1_psi, p3_f2_psi)),
            "mfene_cr_1mode_indep_worst": mc_t["all3_indep_worst"],
            "mfene_cr_1mode_consistent_worst": mc_t["all3_consistent_c_lam_z"]["worst"],
            "fenep_lam_z_ed": ed_fpz, "fenep_lam_z_worst3": float(max(abs(np.log10(ed_fpz / ed_exp)), fpz_f1_psi, fpz_f2_psi)),
            "fenep_1mode_indep_worst": fp_t["all3_indep_worst"],
            "fenep_1mode_consistent_worst": fp_t["all3_consistent_c_lam_z"]["worst"],
        }

    # Steady shear viscosity mismatch for FENE-P at lam_z, minimax indep, and consistent c*lam_z
    def fenep_eta_stats(l1, l2):
        ep1 = fene_p_shear(g_eta1, f1["eta_p"], l1, f1["L"])[0]
        ep2 = fene_p_shear(g2_eta_grid, f2["eta_p"], l2, f2["L"])[0]
        return {
            "f1_rmse_stated_es": float(np.sqrt(np.mean((f1["eta_s"] + ep1 - eta1) ** 2))),
            "f1_rmse_meas_es": float(np.sqrt(np.mean((eta_s_meas + ep1 - eta1) ** 2))),
            "f1_max_rel_err": float(np.max(np.abs(f1["eta_s"] + ep1 - eta1) / eta1)),
            "f2_rmse_vs_carreau": float(np.sqrt(np.mean((f2["eta_s"] + ep2 - eta_car2) ** 2))),
            "f2_max_rel_err_vs_carreau": float(np.max(np.abs(f2["eta_s"] + ep2 - eta_car2) / eta_car2)),
        }

    rheo_mm = {
        "f1_wi100": wi_100_f1,
        "f1_wi100_fenep": mm_fp_100["wi_thresh"],
        "f1_carreau_eta_rmse": car1_rmse,
        "prony3_unfitted_reference": {
            "f1_caber_ed100": caber_thresh_sens["100_Pas"]["prony3_ed"],
            "f1_caber_log": caber_thresh_sens["100_Pas"]["prony3_caber_log"],
            "f1_psi1_log": p3_f1_psi, "f2_psi1_log": p3_f2_psi,
            "worst3": caber_thresh_sens["100_Pas"]["prony3_worst3"],
        },
        "mfene_cr_fixed_ep_unfitted": mm_cr_100,
        "mfene_cr_f1_caber_pm25_band": {
            "lam_min": float(lams_f1[in_cab][0]), "lam_max": float(lams_f1[in_cab][-1]),
            "min_psi1": float(np.min(f1_psi1_cr_band)), "min_saos_fit_ref": float(np.min(f1_saos_cr_band)),
        },
        "mfene_cr_free_ep_lam_f1_unfitted": {"worst": float(best_2d_pc[0]), **best_2d_pc[1]},
        "fenep_fixed_ep_unfitted": mm_fp_100,
        "fenep_shear_viscosity_mismatch": {
            "lam_z": fenep_eta_stats(f1["lam_z"], f2["lam_z"]),
            "minimax_indep": fenep_eta_stats(mm_fp_100["f1_2test_indep"]["lam1"], mm_fp_100["f2_psi1_min"]["lam2"]),
            "consistent_c_lam_z": fenep_eta_stats(mm_fp_100["all3_consistent_c_lam_z"]["lam1"], mm_fp_100["all3_consistent_c_lam_z"]["lam2"]),
        },
        "caber_crossing_threshold_sensitivity": caber_thresh_sens,
    }
    # Additional unfitted-rheology robustness checks:
    # (a) Constrained sum(eta_p) == stated eta_p SAOS Prony-3 fit
    def fit_prony_constrained(w_gp, gp, w_gpp, gppp, M, ep_sum, lam_bounds=(5e-4, 1.0)):
        y_all = np.log10(np.concatenate([gp, np.maximum(gppp, 1e-4)]))
        p0 = np.concatenate([np.zeros(M - 1), np.log10(np.geomspace(lam_bounds[0] * 10, lam_bounds[1] * 0.25, M))])
        lb = np.concatenate([np.full(M - 1, -12.0), np.full(M, np.log10(lam_bounds[0]))])
        ub = np.concatenate([np.full(M - 1, 12.0), np.full(M, np.log10(lam_bounds[1]))])
        def unpack(p):
            logits = np.concatenate([[0.0], p[:M - 1]])
            logits -= np.max(logits)
            w = np.exp(logits); w /= np.sum(w)
            return ep_sum * w, 10.0 ** p[M - 1:]
        def res_fn(p):
            ep, lk = unpack(p)
            gp_p, _ = maxwell_saos(w_gp, ep, lk)
            _, gppp_p = maxwell_saos(w_gpp, ep, lk)
            return np.log10(np.maximum(np.concatenate([gp_p, gppp_p]), 1e-8)) - y_all
        sol = least_squares(res_fn, p0, bounds=(lb, ub), ftol=1e-12, xtol=1e-12, max_nfev=8000)
        ep, lk = unpack(sol.x)
        idx = np.argsort(lk)[::-1]
        return ep[idx], lk[idx], float(np.sqrt(np.mean(sol.fun ** 2)))

    ep1c, lk1c, saos1c = fit_prony_constrained(w_gp1[mg1], gp1[mg1], w_gpp1[mg1b], gppp1[mg1b], 3, f1["eta_p"])
    ep2c, lk2c, saos2c = fit_prony_constrained(w_gp2[mg2], gp2[mg2], w_gpp2[mg2b], gpp2[mg2b], 3, f2["eta_p"])
    psi1c = float(np.sqrt(np.mean(np.log10(sum(fene_cr_shear(g1h, e, l, f1["L"])[2] for e, l in zip(ep1c, lk1c)) / p1h) ** 2)))
    psi2c = float(np.sqrt(np.mean(np.log10(sum(fene_cr_shear(g2h, e, l, f2["L"])[2] for e, l in zip(ep2c, lk2c)) / p2h) ** 2)))
    ed100c = float(brentq(lambda e: 3.0 * f1["eta_s"] + sum(fene_cr_uniaxial_ext(np.array([e]), ep, l, f1["L"])[0] for ep, l in zip(ep1c, lk1c)) - 100.0, 1.0, 10.0))
    cab1c = float(abs(np.log10(ed100c / ed_exp)))

    # (b) Sensitivity of 1-mode mFENE-CR minimax to fixed eta_p definition
    ep_sens = {}
    for tag, epv in [("stated_0.804", f1["eta_p"]), ("prony3_sum_0.811", float(sum(p3_1["ep"]))),
                     ("eta0_minus_etas_0.834", f1["eta0"] - f1["eta_s"]),
                     ("eta0_minus_etas_meas_0.873", f1["eta0"] - eta_s_meas)]:
        wi_e = float(brentq(lambda w: 3.0 * f1["eta_s"] + fene_cr_uniaxial_ext(np.array([w]), epv, 1.0, f1["L"])[0] - 100.0, 0.40, 1.0))
        f1p_e = lambda lk: float(np.sqrt(np.mean(np.log10(fene_cr_shear(g1h, epv, lk, f1["L"])[2] / p1h) ** 2)))
        f1c_e = lambda lk: float(abs(np.log10((wi_e / lk) / ed_exp)))
        lk_e = float(brentq(lambda lk: f1p_e(lk) - f1c_e(lk), 0.04, 0.25))
        ep_sens[tag] = {"eta_p": float(epv), "lam1": lk_e, "worst": f1p_e(lk_e), "ed100": float(wi_e / lk_e)}

    # (c) Sensitivity to CaBER onset target: Fig. 2E jump (2.803) vs 1/(2*lam_caber) (2.232)
    ed_caber_theory = 1.0 / (2.0 * f1["lam_caber"])
    lk_ct = float(brentq(
        lambda lk: float(np.sqrt(np.mean(np.log10(fene_cr_shear(g1h, f1["eta_p"], lk, f1["L"])[2] / p1h) ** 2)))
        - float(abs(np.log10((wi_100_f1 / lk) / ed_caber_theory))),
        0.04, 0.30,
    ))
    caber_target_sens = {
        "fig2e_jump_2p803": {
            "target_s_inv": ed_exp,
            "mfene_cr_1mode_worst": mm_cr_100["all3_indep_worst"],
            "prony3_caber_log": caber_thresh_sens["100_Pas"]["prony3_caber_log"],
            "prony3_worst3": caber_thresh_sens["100_Pas"]["prony3_worst3"],
        },
        "theory_1_over_2lam_caber_2p232": {
            "target_s_inv": float(ed_caber_theory),
            "mfene_cr_1mode_lam1": lk_ct,
            "mfene_cr_1mode_worst": float(abs(np.log10((wi_100_f1 / lk_ct) / ed_caber_theory))),
            "prony3_caber_log": float(abs(np.log10(caber_thresh_sens["100_Pas"]["prony3_ed"] / ed_caber_theory))),
            "prony3_worst3": float(max(abs(np.log10(caber_thresh_sens["100_Pas"]["prony3_ed"] / ed_caber_theory)), p3_f1_psi, p3_f2_psi)),
        },
    }

    # (d) High-shear Psi_1 cutoff sensitivity (from-peak vs strictly post-peak)
    m1_clean = psi1 < 0.20
    psi1_gdot_sens = {}
    for tag, g1m, g2m in [("baseline_F1ge80_F2ge150", 80.0, 150.0),
                          ("from_peak_F1ge80_F2ge140", 80.0, 140.0),
                          ("post_peak_F1ge100_F2ge150", 100.0, 150.0)]:
        m1t = m1_clean & (g1 >= g1m); m2t = g2 >= g2m
        p3_1t = float(np.sqrt(np.mean(np.log10(sum(fene_cr_shear(g1[m1t], e, l, f1["L"])[2] for e, l in zip(p3_1["ep"], p3_1["lam"])) / psi1[m1t]) ** 2)))
        p3_2t = float(np.sqrt(np.mean(np.log10(sum(fene_cr_shear(g2[m2t], e, l, f2["L"])[2] for e, l in zip(p3_2["ep"], p3_2["lam"])) / psi2[m2t]) ** 2)))
        fp_1t = float(np.sqrt(np.mean(np.log10(fene_p_shear(g1[m1t], f1["eta_p"], f1["lam_z"], f1["L"])[2] / psi1[m1t]) ** 2)))
        fp_2t = float(np.sqrt(np.mean(np.log10(fene_p_shear(g2[m2t], f2["eta_p"], f2["lam_z"], f2["L"])[2] / psi2[m2t]) ** 2)))
        psi1_gdot_sens[tag] = {
            "n_f1": int(np.sum(m1t)), "n_f2": int(np.sum(m2t)),
            "prony3_f1": p3_1t, "prony3_f2": p3_2t,
            "fenep_lam_z_f1": fp_1t, "fenep_lam_z_f2": fp_2t,
        }

    # (e) FENE-P(lam_z) pure-viscous smooth 4:1 C baseline bias vs Carreau
    g_sC_chk = make_geometry("smooth_C", H_en=4e-3, h=1e-3, H_ex=1e-3, l_c=25.6e-3, l_en=2.2e-3, l_ex=2.2e-3, contour="linear", l_buf_up=6e-3)
    fenep_visc_bias = {}
    for tag, fdict, cp_ref, Qml in [("F1_Q100", f1, cp1, 100.0), ("F2_Q77p8", f2, cp2, 77.8)]:
        gg_fit = np.geomspace(0.1, 2000.0, 200)
        et_fp = fdict["eta_s"] + fene_p_shear(gg_fit, fdict["eta_p"], fdict["lam_z"], fdict["L"])[0]
        sol_c = least_squares(
            lambda p: carreau_eta(gg_fit, p[0], p[1], p[2], p[3]) - et_fp,
            [fdict["eta_s"] + fdict["eta_p"], fdict["eta_s"], fdict["lam_z"], 0.7],
            bounds=([0.5, 0.0, 1e-4, 0.2], [5.0, 2.0, 10.0, 1.0]),
        )
        Q_c = Qml * 1e-6 / 60.0
        r_car_c = solve_channel(g_sC_chk, Q_c, W, [], "carreau", carreau_params=cp_ref, Nx=320, Ny=41, duct_3d_baseline=False)
        r_fpv_c = solve_channel(g_sC_chk, Q_c, W, [], "carreau", carreau_params=tuple(sol_c.x), Nx=320, Ny=41, duct_3d_baseline=False)
        r_fp_c = solve_channel(g_sC_chk, Q_c, W, [{"eta_p": fdict["eta_p"], "lam": fdict["lam_z"], "L": fdict["L"]}],
                               "fene_p", eta_s_const=fdict["eta_s"], carreau_params=cp_ref, Nx=320, Ny=41, ultra_dilute=True, duct_3d_baseline=False)
        fenep_visc_bias[tag] = {
            "dP_carreau_kPa": float(r_car_c["dP"] / 1e3),
            "dP_visc_eta_FP_kPa": float(r_fpv_c["dP"] / 1e3),
            "viscous_baseline_rel_diff": float(r_fpv_c["dP"] / r_car_c["dP"] - 1.0),
            "dP_norm_vs_carreau": float(r_fp_c["dP"] / r_car_c["dP"]),
            "dP_norm_vs_own_visc": float(r_fp_c["dP"] / r_fpv_c["dP"]),
        }

    rheo_mm["unfitted_robustness_checks"] = {
        "constrained_sum_eta_p_prony3": {
            "f1_saos": saos1c, "f2_saos": saos2c, "f1_caber_ed100": ed100c, "f1_caber_log": cab1c,
            "f1_psi1": psi1c, "f2_psi1": psi2c, "worst3": float(max(cab1c, psi1c, psi2c)),
            "f1_ep": ep1c.tolist(), "f1_lam": lk1c.tolist(), "f2_ep": ep2c.tolist(), "f2_lam": lk2c.tolist(),
        },
        "mfene_cr_fixed_eta_p_sensitivity": ep_sens,
        "caber_target_sensitivity": caber_target_sens,
        "psi1_gdot_cutoff_sensitivity": psi1_gdot_sens,
        "fenep_smooth_4to1_viscous_baseline_bias": fenep_visc_bias,
    }

    print("=== 1. CONTINUUM SINGLE-MODE UNFITTED-RHEOLOGY MINIMAX (NO SAOS COUNTED) ===", flush=True)
    print(f"  Prony-3 mFENE-CR unfitted worst3 = {rheo_mm['prony3_unfitted_reference']['worst3']:.4f} "
          f"(CaBER={rheo_mm['prony3_unfitted_reference']['f1_caber_log']:.4f}, F1_Psi1={p3_f1_psi:.4f}, F2_Psi1={p3_f2_psi:.4f})", flush=True)
    print("  Constrained sum(eta_p)=stated Prony-3 worst3:", round(rheo_mm["unfitted_robustness_checks"]["constrained_sum_eta_p_prony3"]["worst3"], 4),
          f"(F1_Psi1={psi1c:.4f}, F2_Psi1={psi2c:.4f}, ed100={ed100c:.3f})", flush=True)
    print("  mFENE-CR fixed eta_p F1 2-test / 3-test indep:", mm_cr_100["f1_2test_indep"], flush=True)
    print("  mFENE-CR fixed eta_p 3-test consistent c*lam_z:", mm_cr_100["all3_consistent_c_lam_z"], flush=True)
    print("  mFENE-CR F1 CaBER +-25% band:", rheo_mm["mfene_cr_f1_caber_pm25_band"], flush=True)
    print("  mFENE-CR free (ep,lam) F1 2-test:", rheo_mm["mfene_cr_free_ep_lam_f1_unfitted"], flush=True)
    print("  FENE-P   fixed eta_p F1 2-test / 3-test indep:", mm_fp_100["f1_2test_indep"], flush=True)
    print("  FENE-P   fixed eta_p 3-test consistent c*lam_z:", mm_fp_100["all3_consistent_c_lam_z"], flush=True)
    print("  FENE-P   shear viscosity mismatch (vs Carreau F1 RMSE=0.0263):", rheo_mm["fenep_shear_viscosity_mismatch"]["lam_z"], flush=True)
    print("  FENE-P   smooth 4:1 C viscous baseline bias:", fenep_visc_bias, flush=True)

    # ------------------------------------------------------------------
    # 2. Continuum single-lambda smooth-channel sweeps (F1 & F2)
    # ------------------------------------------------------------------
    g_sC = make_geometry("smooth_C", H_en=4e-3, h=1e-3, H_ex=1e-3, l_c=25.6e-3, l_en=2.2e-3, l_ex=2.2e-3, contour="linear", l_buf_up=6e-3)
    g_sE = make_geometry("smooth_E", H_en=1e-3, h=1e-3, H_ex=4e-3, l_c=25.6e-3, l_en=2.2e-3, l_ex=2.2e-3, contour="linear", l_buf_up=6e-3)
    g_sCE = make_geometry("smooth_CE", H_en=4e-3, h=1e-3, H_ex=4e-3, l_c=55.6e-3, l_con=4.4e-3, l_en=2.2e-3, l_ex=2.2e-3, contour="linear", l_buf_up=6e-3)

    f1C_x, f1C_y, f1C_e = load_csv_err("f1_smoothC_norm_flush.csv")
    f1E_x, f1E_y, f1E_e = avg_replicates_err(*load_csv_err("f1_smoothE_norm_flush.csv"), x_tol=0.02)
    mE = f1E_x > 0.20; f1E_x, f1E_y, f1E_e = f1E_x[mE], f1E_y[mE], f1E_e[mE]
    f1CE_qx, f1CE_dy, _ = load_csv_err("f1_smoothCE_dP_flush.csv")
    mCE = np.abs(f1CE_qx - np.round(f1CE_qx / 10.0) * 10.0) < 0.5
    f1CE_qx, f1CE_dy = f1CE_qx[mCE], f1CE_dy[mCE]
    f1CE_de = np.where(f1CE_qx > 95.0, 4.813, 1.258)
    f1CE_cx, f1CE_cy, _ = load_csv_err("f1_smoothCE_carreau.csv")
    f1CE_ci = np.interp(f1CE_qx, f1CE_cx, f1CE_cy)
    f1CE_x = f1CE_qx * 1e-6 / 60.0 * f1["lam_z"] / (1e-3 * W * 25.6e-3)
    f1CE_y = f1CE_dy / f1CE_ci
    f1CE_e = np.maximum(f1CE_de / f1CE_ci, 0.015)

    Qs1 = np.arange(10., 101., 10.)
    De1 = Qs1 * 1e-6 / 60.0 * f1["lam_z"] / (1e-3 * W * 25.6e-3)
    smooth_f1_sweep = []
    print("\n=== 2. SMOOTH-CHANNEL SINGLE-LAMBDA SWEEP ===", flush=True)
    for lk in [0.010, 0.015, 0.0228, 0.030, 0.043, 0.055, 0.0749, 0.110, 0.150, 0.227]:
        m = [{"eta_p": f1["eta_p"], "lam": lk, "L": f1["L"]}]
        yC = [solve_channel(g_sC, Q * 1e-6 / 60., W, m, "mfene_cr", eta_s_const=f1["eta_s"], carreau_params=cp1, Nx=320, Ny=41, ultra_dilute=True, duct_3d_baseline=True)["dP_norm"] for Q in Qs1]
        yE = [solve_channel(g_sE, Q * 1e-6 / 60., W, m, "mfene_cr", eta_s_const=f1["eta_s"], carreau_params=cp1, Nx=320, Ny=41, ultra_dilute=True, duct_3d_baseline=True)["dP_norm"] for Q in Qs1]
        yCE = [solve_channel(g_sCE, Q * 1e-6 / 60., W, m, "mfene_cr", eta_s_const=f1["eta_s"], carreau_params=cp1, Nx=360, Ny=41, ultra_dilute=True, duct_3d_baseline=True)["dP_norm"] for Q in Qs1]
        sC = score_curve(f1C_x, f1C_y, f1C_e, De1, yC)
        sE = score_curve(f1E_x, f1E_y, f1E_e, De1, yE)
        sCE = score_curve(f1CE_x, f1CE_y, f1CE_e, De1, yCE)
        pool = float((sC["chi2_red"] * 9 + sE["chi2_red"] * 8 + sCE["chi2_red"] * 10) / 27.0)
        row = {"lam": lk, "F1_sC_chi2": sC["chi2_red"], "F1_sC_rmse": sC["rmse"],
               "F1_sE_chi2": sE["chi2_red"], "F1_sE_rmse": sE["rmse"],
               "F1_sCE_chi2": sCE["chi2_red"], "F1_sCE_rmse": sCE["rmse"], "pooled_27": pool}
        smooth_f1_sweep.append(row)
        print(f"  F1 lam={lk:.4f}: sC={sC['chi2_red']:.2f}, sE={sE['chi2_red']:.2f}, sCE={sCE['chi2_red']:.2f}, pool27={pool:.2f}", flush=True)

    f2C_x, f2C_y, f2C_e = load_csv_err("f2_smoothC_norm_flush.csv")
    m2c = f2C_x > 0.12; f2C_x, f2C_y, f2C_e = f2C_x[m2c], f2C_y[m2c], f2C_e[m2c]
    Qs2 = np.array([8.6, 17.3, 25.9, 34.6, 43.2, 51.8, 60.5, 69.1, 77.8])
    De2 = Qs2 * 1e-6 / 60.0 * f2["lam_z"] / (1e-3 * W * 25.6e-3)
    smooth_f2_sweep = []
    for lk in [0.0082, 0.015, 0.025, 0.0452, 0.075, 0.137]:
        m = [{"eta_p": f2["eta_p"], "lam": lk, "L": f2["L"]}]
        y2 = [solve_channel(g_sC, Q * 1e-6 / 60., W, m, "mfene_cr", eta_s_const=f2["eta_s"], carreau_params=cp2, Nx=320, Ny=41, ultra_dilute=True, duct_3d_baseline=True)["dP_norm"] for Q in Qs2]
        sc = score_curve(f2C_x, f2C_y, f2C_e, De2, y2)
        smooth_f2_sweep.append({"lam": lk, "F2_sC_chi2": sc["chi2_red"], "F2_sC_rmse": sc["rmse"], "F2_sC_bias": sc["bias"]})
        print(f"  F2 lam={lk:.4f}: sC={sc['chi2_red']:.2f} (RMSE={sc['rmse']:.4f})", flush=True)

    # ------------------------------------------------------------------
    # 3. Finer Q-continuation diagnostic on F2_ax Prony-3 (Q=45, 50)
    # ------------------------------------------------------------------
    print("\n=== 3. F2_ax PRONY-3 CONTINUATION DIAGNOSTIC (Q=10..40->45->50) ===", flush=True)
    xf, yf, hf, xs1, xs2 = build_axisym_CE_mesh(nx=78, ny=24)
    sol = Stokes2DSolver(xf, yf, hf, axisym=True, eta_ref=f2["eta0"])
    mlist = [{"eta_p": e, "lam": l, "L": f2["L"]} for e, l in zip(p3_2["ep"], p3_2["lam"])]
    pp = up = vp = prp = None
    cont_rows = []
    for Qml in [10., 20., 30., 40., 45., 50.]:
        Q = Qml * 1e-6 / 60.0
        edv = 25.0 if Qml >= 45.0 else 15.0
        ms = 5000 if Qml >= 45.0 else 3000
        r = sol.solve_viscoelastic(Q, 1.0, mlist, "mfene_cr", xs1, xs2, carreau_params=cp2,
                                   eta_s_const=f2["eta_s"], eta_devss=edv, dt_cfl=0.25 if Qml >= 45.0 else 0.30,
                                   max_steps=ms, tol=5e-4, stokes_every=2, relax_stokes=0.50, stress_relax=0.50,
                                   psi_init=pp, u_init=up, v_init=vp, p_init=prp)
        pp, up, vp, prp = r["psi"], r["u"], r["v"], r["p"]
        wiz = 8.0 * Q * f2["lam_z"] / (math.pi * dc ** 3)
        cont_rows.append({"Q_ml_min": Qml, "Wi_z": float(wiz), "dP_norm": float(r["dP_norm"]),
                          "rhs_rel": float(r["rhs_rel"]), "max_trA": float(r["max_trA"]), "steps": int(r["steps"])})
        print(f"  Q={Qml:4.1f} (Wi_z={wiz:5.2f}): dP_norm={r['dP_norm']:.4f}, rhs={r['rhs_rel']:.2e}, max_trA={r['max_trA']:.1f}, steps={r['steps']}", flush=True)

    f17E_x, f17E_y, f17E_e = load_csv_err("f2_axisymCE_norm_rec.csv")
    m17E = f17E_x <= 58.0; f17E_x, f17E_y, f17E_e = f17E_x[m17E], f17E_y[m17E], f17E_e[m17E]
    me = (f17E_x >= cont_rows[0]["Wi_z"] - 1e-6) & (f17E_x <= cont_rows[-1]["Wi_z"] + 1e-6)
    xm5 = [cont_rows[i]["Wi_z"] for i in (0, 1, 2, 3, 5)]
    ym5 = [cont_rows[i]["dP_norm"] for i in (0, 1, 2, 3, 5)]
    xm6 = [row["Wi_z"] for row in cont_rows]
    ym6 = [row["dP_norm"] for row in cont_rows]
    sc5 = score_curve(f17E_x[me], f17E_y[me], f17E_e[me], xm5, ym5)
    sc6 = score_curve(f17E_x[me], f17E_y[me], f17E_e[me], xm6, ym6)
    p3_68_sum = un["shared_pairwise_lN1_Prony3_68pts_no_F2ax"]["models"]["Prony3_mFENECR"]["pooled_chi2_red"] * 68.0
    pool77_5pt = float((p3_68_sum + 9.0 * sc5["chi2_red"]) / 77.0)
    pool77_6pt = float((p3_68_sum + 9.0 * sc6["chi2_red"]) / 77.0)
    lN_77_pool = float(un["grand_converged_only"]["mFENECR_lam_N1"]["pooled_chi2_red"])
    print(f"  77-pt converged pooled chi2: Prony-3(5pt)={pool77_5pt:.2f}, Prony-3(6pt incl Q45)={pool77_6pt:.2f} vs lam_N1={lN_77_pool:.2f}", flush=True)

    # ------------------------------------------------------------------
    # 4. Out-of-sample 11th-dataset check: F1 abrupt 4:1:4 planar C-E (l_c = 10.6 mm)
    # ------------------------------------------------------------------
    print("\n=== 4. OUT-OF-SAMPLE 11TH DATASET: F1 ABRUPT 4:1:4 C-E (l_c = 10.6 mm, Q=20..80) ===", flush=True)
    p3_1 = rf["fluid1"]["saos_models"]["prony_3"]
    xf10, yf10, hf10, xs1_10, xs2_10 = build_abrupt_CE_mesh(10.6e-3, 9.7e-3, 9.7e-3, nx=68, ny=20)
    sol10 = Stokes2DSolver(xf10, yf10, hf10, axisym=False, eta_ref=f1["eta0"])
    x10, y10, e10 = load_csv_err("f1_abruptCE_10p6_flush.csv")
    m10 = x10 <= 2.90
    models10 = {
        "mFENECR_lam_z":    ([{"eta_p": f1["eta_p"], "lam": f1["lam_z"], "L": f1["L"]}], 25.0),
        "mFENECR_lam_bar1": ([{"eta_p": f1["eta_p"], "lam": f1["chi"] * f1["lam_z"], "L": f1["L"]}], 15.0),
        "mFENECR_lam_N1":   ([{"eta_p": f1["eta_p"], "lam": f1["lam_N1"], "L": f1["L"]}], 10.0),
        "Prony3_mFENECR":   ([{"eta_p": e, "lam": l, "L": f1["L"]} for e, l in zip(p3_1["ep"], p3_1["lam"])], 20.0),
    }
    ab10 = {}
    for nm, (ml, edv) in models10.items():
        xs, dpns, rhss, trs = [], [], [], []
        pp = up = vp = prp = None
        for Qml in [20., 40., 60., 80.]:
            Q = Qml * 1e-6 / 60.0
            r = sol10.solve_viscoelastic(Q, W, ml, "mfene_cr", xs1_10, xs2_10, carreau_params=cp1,
                                         eta_s_const=f1["eta_s"], eta_devss=edv, dt_cfl=0.35, max_steps=3000,
                                         tol=5e-4, stokes_every=2, relax_stokes=0.6, stress_relax=0.6,
                                         psi_init=pp, u_init=up, v_init=vp, p_init=prp)
            pp, up, vp, prp = r["psi"], r["u"], r["v"], r["p"]
            xs.append(float(Q * f1["lam_z"] / (1e-3 * W * 10.6e-3)))
            dpns.append(float(r["dP_norm"]))
            rhss.append(float(r["rhs_rel"]))
            trs.append(float(r["max_trA"]))
        sc10 = score_curve(x10[m10], y10[m10], e10[m10], xs, dpns)
        ab10[nm] = {"De_z": xs, "dP_norm": dpns, "rhs_rel": rhss, "max_trA": trs, "score": sc10}
        print(f"  {nm:18s}: dP={[round(v,3) for v in dpns]}, rhs_max={max(rhss):.1e}, chi2={sc10['chi2_red']:.2f}, RMSE={sc10['rmse']:.3f}", flush=True)

    # Combined 66-pt (59+7) and 64-pt (57+7, no F2_ax) pools
    sh59 = un["shared_4model_59pts"]["models"]
    sh57 = un["shared_4model_57pts_no_F2ax"]["models"]
    pool66 = {m: float((59.0 * sh59[m]["pooled_chi2_red"] + 7.0 * ab10[m]["score"]["chi2_red"]) / 66.0) for m in models10}
    pool64 = {m: float((57.0 * sh57[m]["pooled_chi2_red"] + 7.0 * ab10[m]["score"]["chi2_red"]) / 64.0) for m in models10}
    print(f"  With 11th dataset pooled (66 pts): " + ", ".join(f"{m}={pool66[m]:.2f}" for m in models10), flush=True)
    print(f"  With 11th dataset excl F2_ax (64 pts): " + ", ".join(f"{m}={pool64[m]:.2f}" for m in models10), flush=True)

    # ------------------------------------------------------------------
    # 5. Paired point-level statistics (lam_N1 vs Prony-3)
    # ------------------------------------------------------------------
    f5_x, f5_y, f5_e = avg_replicates_err(*load_csv_err("f1_abruptC_norm_flush.csv"), x_tol=1.0)
    f6A_xr, f6A_yr, f6A_er = load_csv_err("f1_abruptCE_25p6_flush.csv")
    m6L = f6A_er > 0
    f6A_x, f6A_y, f6A_e = avg_replicates_err(f6A_xr[m6L], f6A_yr[m6L], f6A_er[m6L], x_tol=0.05)
    m6A = f6A_x <= 1.25; f6A_x, f6A_y, f6A_e = f6A_x[m6A], f6A_y[m6A], f6A_e[m6A]
    f6G_x, f6G_y, f6G_e = avg_replicates_err(*load_csv_err("f1_axisymCE_norm_rec.csv"), x_tol=1.0)
    m6G = f6G_x <= 38.0; f6G_x, f6G_y, f6G_e = f6G_x[m6G], f6G_y[m6G], f6G_e[m6G]
    f17C_x, f17C_y, f17C_e = load_csv_err("f2_abruptC_norm_flush.csv")
    f17D_x, f17D_y, f17D_e = load_csv_err("f2_abruptCE_norm_flush.csv")
    ds_exp_map = {
        "F1_sC": (f1C_x, f1C_y, f1C_e), "F1_sE": (f1E_x, f1E_y, f1E_e), "F1_sCE": (f1CE_x, f1CE_y, f1CE_e),
        "F1_aC": (f5_x, f5_y, f5_e), "F1_aCE": (f6A_x, f6A_y, f6A_e), "F1_ax": (f6G_x, f6G_y, f6G_e),
        "F2_sC": (f2C_x, f2C_y, f2C_e), "F2_aC": (f17C_x, f17C_y, f17C_e), "F2_aCE": (f17D_x, f17D_y, f17D_e), "F2_ax": (f17E_x, f17E_y, f17E_e),
    }

    def paired_stats(tbl_key, ds_list):
        tbl = un[tbl_key]["models"]
        za, zb = [], []
        for k in ds_list:
            xe, ye, ee = ds_exp_map[k]
            n_sub = tbl["mFENECR_lam_N1"]["datasets"][k]["n"]
            ym0 = np.array(tbl["mFENECR_lam_N1"]["datasets"][k]["y_mod_at_exp"])
            ym1 = np.array(tbl["Prony3_mFENECR"]["datasets"][k]["y_mod_at_exp"])
            c0 = tbl["mFENECR_lam_N1"]["datasets"][k]["chi2_red"]
            sl = slice(0, len(xe))
            if n_sub != len(xe):
                for i0 in range(len(xe) - n_sub + 1):
                    s_try = slice(i0, i0 + n_sub)
                    if abs(float(np.mean(((ym0 - ye[s_try]) / np.maximum(ee[s_try], 0.015)) ** 2)) - c0) < 1e-9:
                        sl = s_try; break
            sig = np.maximum(ee[sl], 0.015)
            za.extend((((ym0 - ye[sl]) / sig) ** 2).tolist())
            zb.extend((((ym1 - ye[sl]) / sig) ** 2).tolist())
        za, zb = np.array(za), np.array(zb)
        diff = zb - za
        rng = np.random.default_rng(42)
        boot = np.mean(diff[rng.integers(0, len(diff), size=(10000, len(diff)))], axis=1)
        lo, hi = np.percentile(boot, [2.5, 97.5])
        _, pval = wilcoxon(diff)
        return {"n_pts": int(len(za)), "lam_N1_closer": int(np.sum(za < zb)),
                "mean_diff_P3_minus_lN1": float(np.mean(diff)),
                "boot95_ci": [float(lo), float(hi)], "wilcoxon_p": float(pval)}

    pstats = {
        "shared_59pts": paired_stats("shared_4model_59pts", ["F1_sC","F1_sE","F1_sCE","F1_aC","F1_aCE","F2_sC","F2_aC","F2_aCE","F2_ax"]),
        "shared_57pts_no_F2ax": paired_stats("shared_4model_57pts_no_F2ax", ["F1_sC","F1_sE","F1_sCE","F1_aC","F1_aCE","F2_sC","F2_aC","F2_aCE"]),
        "pairwise_75pts": paired_stats("shared_pairwise_lN1_Prony3_75pts", ["F1_sC","F1_sE","F1_sCE","F1_aC","F1_aCE","F1_ax","F2_sC","F2_aC","F2_aCE","F2_ax"]),
    }
    print("\n=== 5. PAIRED POINT-LEVEL STATS (lam_N1 vs Prony-3) ===", flush=True)
    for k, v in pstats.items():
        print(f"  {k:22s}: lam_N1 closer on {v['lam_N1_closer']}/{v['n_pts']} pts, diff={v['mean_diff_P3_minus_lN1']:+.2f} CI=[{v['boot95_ci'][0]:+.2f},{v['boot95_ci'][1]:+.2f}], p={v['wilcoxon_p']:.4f}", flush=True)

    out = {
        "rheology_minimax_continuum": rheo_mm,
        "smooth_f1_single_lambda_sweep": smooth_f1_sweep,
        "smooth_f2_single_lambda_sweep": smooth_f2_sweep,
        "f2_ax_prony3_continuation": {
            "runs": cont_rows,
            "f2_ax_chi2_5pt_grid": sc5["chi2_red"],
            "f2_ax_chi2_6pt_grid": sc6["chi2_red"],
            "pooled_77pt_prony3_5pt": pool77_5pt,
            "pooled_77pt_prony3_6pt": pool77_6pt,
            "pooled_77pt_lam_N1": lN_77_pool,
        },
        "f1_abruptCE_10p6_out_of_sample": {"models": ab10, "pooled_66pt_with_59": pool66, "pooled_64pt_with_57_no_F2ax": pool64},
        "paired_point_stats_lN1_vs_Prony3": pstats,
        "elapsed_s": float(time.time() - t0),
    }
    with open(os.path.join(DATA, "revision_diagnostics.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved data/revision_diagnostics.json in {out['elapsed_s']:.1f} s", flush=True)


if __name__ == "__main__":
    main()

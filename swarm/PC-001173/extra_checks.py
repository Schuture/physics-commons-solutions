#!/usr/bin/env python3
"""Targeted follow-up checks supplementing run_experiments.py (~170 s):
1. Refine dynamic melt-albedo runaway jump factor for R0, R2, R4 (both dlam=0 and CAM3 dlam=0.7819; saddle-node jump T_global > 265 K).
2. Verify Crank-Nicolson midpoint energy balance residual.
3. Diagnose C_eff=5e8 vs annual_mean_only (insolation-weighted mu vs instantaneous mu).
4. Compute exact unsaturated optical-layer threshold for Yan (2025) Pt 1 dust emissions.
5. Check polar CO2 frost-point condensation in the coldest high-CO2 corner (dlam=0 and CAM3 dlam=0.7819).
6. Compute exact 144x144 Hu et al. (2011) CAM3 Fig. 1b and Fig. 7b+CIA residuals for F_net=-5, -10, and CAM3 recal.
7. Calibration robustness (T_ref hinge invariance, D=0.25 equatorial RMSE, CAM3 CIA target sensitivity, CAM3 cloud-SW shielding, 576x288 CN).
8. Blind out-of-sample CAM3 test (fit F_0, dlam ONLY on <=12,800 ppmv where PB+CIA=0; predict 0.17/0.38 bar and C1 threshold).
9. Strictly monotonic proportional CO2-forcing attenuation (alpha_co2=0.525 above 0.0128 bar) cross-check & 128-sample Marinoan T3a-T3d intervals.
10. Kasting 1D RCM (RH=0.8) vs 3D CAM3 dlam attribution & free 3-parameter (F_0, dlam, alpha_co2) fit to CAM3 Fig. 7b+CIA.
11. Spatial dlam(phi) stress-test of the uniform-dlam approximation (subtropical Hadley subsidence, equatorial cos^2, high-latitude inversion).
12. Independent n=256 (seed=99) scrambled-Sobol convergence audit with 1000-bootstrap CIs on widened T3a and T3c bounds.
"""

from __future__ import annotations

import json
import math
import os
import sys

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
from scipy.linalg import solve_banded
from scipy.optimize import brentq, minimize
from scipy.stats import qmc

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from snowball_model import (
    CLIMALookup,
    EBMParams,
    S0_MODERN,
    SnowballEBM,
    dust_belt_albedo_from_flux,
    find_threshold_pco2,
    solar_luminosity_factor,
    surface_albedo_profile,
)

rt = CLIMALookup(os.path.join(HERE, "data", "radiation_N2_CO2_Sun.h5"))
S_MARIN = S0_MODERN * solar_luminosity_factor(635.0)
D_BASE, C_BASE, FNET_BASE = 0.35, 1.5e7, -5.0
F0_CAM3, DLAM_CAM3, TREF_OLR = -1.0, 0.7819, 225.0

out = {}

# 1. Refined runaway bracket (both dlam=0 baseline and CAM3-recalibrated dlam=0.7819)
def run_runaway_checks(f0: float, dlam: float) -> dict:
    runaway_ref = {}
    for label, reg, kw in [
        ("R0_a0.60", "R0", {"alpha0": 0.60}),
        ("R2_d0.30_phi15", "R2", {"alpha_dust": 0.30, "alpha_snow": 0.75, "phi_dust": 15.0}),
        ("R4_t0.75_m0.35", "R4", {"alpha_trop": 0.75, "alpha_mid": 0.35, "alpha_pole": 0.78, "phi_lo": 15.0, "phi_hi": 45.0}),
    ]:
        ef = SnowballEBM(rt, EBMParams(S=S_MARIN, D=D_BASE, C_eff=C_BASE, F_cld_lw=f0, dlam_olr=dlam, T_ref_olr=TREF_OLR, n_lat=144, n_time=144))
        aa = surface_albedo_profile(ef.lat_deg, reg, **kw)
        pc2 = find_threshold_pco2(ef, aa, "C2")["pco2_bar"]
        sub = {"p_C2_fixed_bar": pc2}
        for tag, tms, tmw in [("sw_271.35_w1.5", 271.35, 1.5), ("sharp_273.15_w0.5", 273.15, 0.5)]:
            er = SnowballEBM(rt, EBMParams(S=S_MARIN, D=D_BASE, C_eff=C_BASE, F_cld_lw=f0, dlam_olr=dlam, T_ref_olr=TREF_OLR,
                                           melt_feedback=True, alpha_melt=0.22, T_melt_start=tms, T_melt_width=tmw,
                                           n_lat=144, n_time=144, max_years=120))
            def is_warm(m):
                return er.solve(min(max(pc2 * m, 1.1e-4), 5.0), aa)["T_global"] > 265.0
            lo, hi = 0.4, 2.2
            if is_warm(lo):
                sub[tag] = {"mult_jump": lo, "p_jump_bar": pc2 * lo}
            elif not is_warm(hi):
                sub[tag] = {"mult_jump": None, "p_jump_bar": None}
            else:
                for _ in range(14):
                    mid = 0.5 * (lo + hi)
                    if is_warm(mid):
                        hi = mid
                    else:
                        lo = mid
                sub[tag] = {"mult_jump": hi, "p_jump_bar": pc2 * hi}
        runaway_ref[label] = sub
    return runaway_ref

out["runaway_refined"] = run_runaway_checks(FNET_BASE, 0.0)
out["runaway_refined_cam3"] = run_runaway_checks(F0_CAM3, DLAM_CAM3)

# 2. CN midpoint energy balance residual check
cn_checks = []
for nlat, ntime in [(72, 72), (144, 144), (288, 288)]:
    ecn = SnowballEBM(rt, EBMParams(S=S_MARIN, D=D_BASE, C_eff=C_BASE, F_cld_lw=FNET_BASE, n_lat=nlat, n_time=ntime, scheme="cn"))
    aa = surface_albedo_profile(ecn.lat_deg, "R0", alpha0=0.60)
    r = ecn.solve(0.069717, aa, return_history=True)
    Th = r["T_hist"]
    T_prev = np.roll(Th, 1, axis=0)
    T_mid = 0.5 * (T_prev + Th)
    asr_m = np.empty_like(T_mid)
    olr_m = np.empty_like(T_mid)
    for k in range(ntime):
        palb = rt.palb(0.069717, T_mid[k], ecn.mu[k], aa)
        asr_m[k] = ecn.Q[k] * (1.0 - palb)
        olr_k, _ = rt.olr_and_deriv(0.069717, T_mid[k])
        olr_m[k] = olr_k - FNET_BASE
    cn_checks.append({
        "grid": f"{nlat}x{ntime}",
        "endpoint_res_Wm2": r["energy_residual"],
        "midpoint_res_Wm2": float(np.mean(asr_m) - np.mean(olr_m)),
    })
out["cn_midpoint_residual"] = cn_checks

# 3. C_eff = 5e8 vs annual_mean_only diagnostic
e_ann = SnowballEBM(rt, EBMParams(S=S_MARIN, D=D_BASE, F_cld_lw=FNET_BASE, n_lat=72, n_time=72, annual_mean_only=True))
aa72 = surface_albedo_profile(e_ann.lat_deg, "R0", alpha0=0.60)
r_ann_inst = find_threshold_pco2(e_ann, aa72, "C1")
e_5e8 = SnowballEBM(rt, EBMParams(S=S_MARIN, D=D_BASE, C_eff=5e8, F_cld_lw=FNET_BASE, n_lat=72, n_time=144, max_years=250, scale_C_with_pco2=False))
r_5e8 = find_threshold_pco2(e_5e8, aa72, "C2")
r_5e8_c1 = find_threshold_pco2(e_5e8, aa72, "C1")
out["C_eff_inf_diagnostic"] = {
    "annual_mean_only_C1_bar": r_ann_inst["pco2_bar"],
    "C5e8_n144_C1_bar": r_5e8_c1["pco2_bar"],
    "C5e8_n144_C2_bar": r_5e8["pco2_bar"],
    "note": "Difference arises from nonlinear Jensen averaging of palb(T, mu(t), a_s) over the seasonal cycle vs evaluating palb at annual insolation-weighted mean mu.",
}

# 4. Unsaturated optical-layer dust-loading sensitivity (effective f_ret * tau_sg)
dust_unsat = []
em_lo, em_hi = 494.0, 3051.0
for f_tau in [1.0, 5.0, 10.0, 25.0, 50.0, 100.0, 300.0]:
    a_lo, chi_lo = dust_belt_albedo_from_flux(em_lo, f_tau, phi_dust_deg=15.0, alpha_bare=0.58, alpha_dust_inf=0.22, chi_star_kg_m2=0.05, retention_frac=1.0)
    a_hi, chi_hi = dust_belt_albedo_from_flux(em_hi, f_tau, phi_dust_deg=15.0, alpha_bare=0.58, alpha_dust_inf=0.22, chi_star_kg_m2=0.05, retention_frac=1.0)
    dust_unsat.append({
        "f_ret_times_tau_yr": f_tau,
        "E494_chi": chi_lo, "E494_alpha": a_lo,
        "E3051_chi": chi_hi, "E3051_alpha": a_hi,
    })
out["dust_optical_layer_threshold"] = dust_unsat

# 5. CO2 condensation check in coldest extreme (dlam=0 and CAM3 dlam=0.7819)
cond_checks = []
for alpha in [0.60, 0.70, 0.75, 0.80]:
    ec = SnowballEBM(rt, EBMParams(S=0.9413*S0_MODERN, D=0.25, C_eff=C_BASE, F_cld_lw=-20.0, n_lat=144, n_time=144))
    rr = find_threshold_pco2(ec, surface_albedo_profile(ec.lat_deg, "R0", alpha0=alpha), "C2")
    cond_checks.append({
        "alpha0": alpha, "pco2_bar": rr["pco2_bar"], "T_min_K": rr["T_min"],
        "T_frost_co2_K": rr["T_frost_co2"], "co2_condenses": rr["co2_condenses"],
        "margin_K": rr["T_min"] - rr["T_frost_co2"],
    })
out["co2_condensation_cold_extreme"] = cond_checks

cond_checks_cam3 = []
for alpha in [0.60, 0.65, 0.70, 0.75]:
    ec = SnowballEBM(rt, EBMParams(S=0.9413*S0_MODERN, D=0.25, C_eff=C_BASE, F_cld_lw=-6.0, dlam_olr=DLAM_CAM3, T_ref_olr=TREF_OLR, n_lat=144, n_time=144))
    rr = find_threshold_pco2(ec, surface_albedo_profile(ec.lat_deg, "R0", alpha0=alpha), "C2")
    cond_checks_cam3.append({
        "alpha0": alpha, "pco2_bar": rr["pco2_bar"], "status": rr["status"], "T_min_K": rr["T_min"],
        "T_frost_co2_K": rr["T_frost_co2"], "co2_condenses": rr["co2_condenses"],
        "margin_K": rr["T_min"] - rr["T_frost_co2"],
    })
out["co2_condensation_cold_extreme_cam3"] = cond_checks_cam3

# 6. Exact 144x144 Hu et al. (2011) CAM3 Fig. 1b and Fig. 7b+CIA residuals
cam3_1b = [(1e-4, 224.3, 235.7), (4e-4, 225.5, 236.9), (1.6e-3, 227.1, 238.5),
           (1.28e-2, 232.7, 244.6), (0.10, 246.2, 256.5), (0.20, 249.2, 259.4)]
for tag, kw in [
    ("hu2011_full_diag_Fnet-5", dict(F_cld_lw=-5.0, dlam_olr=0.0)),
    ("hu2011_full_diag_Fnet-10", dict(F_cld_lw=-10.0, dlam_olr=0.0)),
    ("hu2011_full_diag_CAM3_dlam0.78", dict(F_cld_lw=F0_CAM3, dlam_olr=DLAM_CAM3, T_ref_olr=TREF_OLR)),
]:
    eh = SnowballEBM(rt, EBMParams(S=0.94*S0_MODERN, D=0.35, C_eff=1.5e7, n_lat=144, n_time=144, **kw))
    ah = surface_albedo_profile(eh.lat_deg, "R0", alpha0=0.60)
    hu_diag = []
    for pc, tg, te in cam3_1b:
        r = eh.solve(pc, ah)
        hu_diag.append({
            "pco2_bar": pc, "T_glob": r["T_global"], "dT_glob_vs_Fig1b": r["T_global"] - tg,
            "T_eq_ann": r["T_eq_ann"], "dT_eq_vs_Fig1b": r["T_eq_ann"] - te,
            "T_mon_max": r["T_mon_max"], "T_min": r["T_min"],
        })
    out[tag] = hu_diag

# 7. Calibration robustness: T_ref hinge invariance (215, 225, 235 K), D=0.25 equator match,
#    CAM3 CIA target sensitivity (0.30-0.50 bar), CAM3 cloud-SW shielding, and 576x288 CN check.
S94 = 0.94 * S0_MODERN
pts_1b_lo4 = [(1e-4, 224.3, 235.7), (4e-4, 225.5, 236.9), (1.6e-3, 227.1, 238.5), (1.28e-2, 232.7, 244.6)]
pts_7b_cia = [(1e-4, 224.4, 235.5), (4e-4, 225.6, 236.8), (1.6e-3, 227.3, 238.5),
              (1.28e-2, 234.4, 246.1), (0.17, 247.4, 257.9), (0.38, 262.8, 271.7)]
cal_robust = []
for D_v, Tref_v, F0_v in [(0.35, 215.0, 2.0), (0.35, 225.0, -1.0), (0.35, 235.0, -4.0), (0.25, 225.0, 0.0)]:
    dl_v = brentq(
        lambda x: SnowballEBM(rt, EBMParams(S=S94, D=D_v, C_eff=C_BASE, F_cld_lw=F0_v, dlam_olr=x, T_ref_olr=Tref_v, n_lat=72, n_time=72)).solve(0.38, np.full(72, 0.60))["T_ann_max"] - 273.15,
        0.0, 1.5, xtol=1e-4,
    )
    e94 = SnowballEBM(rt, EBMParams(S=S94, D=D_v, C_eff=C_BASE, F_cld_lw=F0_v, dlam_olr=dl_v, T_ref_olr=Tref_v, n_lat=72, n_time=72))
    a60 = np.full(72, 0.60)
    dg4 = [e94.solve(p, a60)["T_global"] - tg for p, tg, _ in pts_1b_lo4]
    dg6 = [e94.solve(p, a60)["T_global"] - tg for p, tg, _ in pts_7b_cia]
    de6 = [e94.solve(p, a60)["T_eq_ann"] - te for p, _, te in pts_7b_cia]
    em = SnowballEBM(rt, EBMParams(S=S_MARIN, D=D_v, C_eff=C_BASE, F_cld_lw=F0_v, dlam_olr=dl_v, T_ref_olr=Tref_v, n_lat=72, n_time=72))
    cal_robust.append({
        "D": D_v, "T_ref_olr": Tref_v, "F0": F0_v, "dlam_olr": dl_v,
        "rmse_1b_lo4_K": float(np.sqrt(np.mean(np.square(dg4)))),
        "rmse_7b_cia_glob_K": float(np.sqrt(np.mean(np.square(dg6)))),
        "rmse_7b_cia_eq_K": float(np.sqrt(np.mean(np.square(de6)))),
        "R1_0.55_0.75_bar": find_threshold_pco2(em, surface_albedo_profile(em.lat_deg, "R1", alpha_bare=0.55, alpha_snow=0.75, phi_sub=15.0), "C2")["pco2_bar"],
        "R3_Yan_bar": find_threshold_pco2(em, surface_albedo_profile(em.lat_deg, "R3", alpha_base=0.70, da_global=0.06, match_global_mean=True), "C2")["pco2_bar"],
        "R2_0.30_p15_bar": find_threshold_pco2(em, surface_albedo_profile(em.lat_deg, "R2", alpha_dust=0.30, alpha_snow=0.75, phi_dust=15.0), "C2")["pco2_bar"],
    })
out["cam3_calibration_robustness"] = cal_robust

cia_sens = []
for p_tgt in [0.30, 0.38, 0.50]:
    dl_v = brentq(
        lambda x: SnowballEBM(rt, EBMParams(S=S94, D=D_BASE, C_eff=C_BASE, F_cld_lw=F0_CAM3, dlam_olr=x, T_ref_olr=TREF_OLR, n_lat=72, n_time=72)).solve(p_tgt, np.full(72, 0.60))["T_ann_max"] - 273.15,
        0.0, 1.5, xtol=1e-4,
    )
    em = SnowballEBM(rt, EBMParams(S=S_MARIN, D=D_BASE, C_eff=C_BASE, F_cld_lw=F0_CAM3, dlam_olr=dl_v, T_ref_olr=TREF_OLR, n_lat=72, n_time=72))
    cia_sens.append({
        "cam3_C1_target_bar": p_tgt, "dlam_olr": dl_v,
        "R1_0.55_0.75_bar": find_threshold_pco2(em, surface_albedo_profile(em.lat_deg, "R1", alpha_bare=0.55, alpha_snow=0.75, phi_sub=15.0), "C2")["pco2_bar"],
        "R2_0.30_p15_bar": find_threshold_pco2(em, surface_albedo_profile(em.lat_deg, "R2", alpha_dust=0.30, alpha_snow=0.75, phi_dust=15.0), "C2")["pco2_bar"],
    })
out["cam3_cia_target_sensitivity"] = cia_sens

sw_cam3 = []
for r_c in [0.0, 0.30]:
    esw = SnowballEBM(rt, EBMParams(S=S_MARIN, D=D_BASE, C_eff=C_BASE, F_cld_lw=F0_CAM3, dlam_olr=DLAM_CAM3, T_ref_olr=TREF_OLR, f_cloud=0.5, r_cloud=r_c, a_ref_sw=0.60, n_lat=144, n_time=144))
    sw_cam3.append({
        "r_cloud": r_c,
        "R2_d0.25_bar": find_threshold_pco2(esw, surface_albedo_profile(esw.lat_deg, "R2", alpha_dust=0.25, alpha_snow=0.75, phi_dust=15.0), "C2")["pco2_bar"],
        "R0_a0.75_bar": find_threshold_pco2(esw, np.full(144, 0.75), "C2")["pco2_bar"],
    })
out["cloud_sw_shielding_cam3"] = sw_cam3

e576 = SnowballEBM(rt, EBMParams(S=S_MARIN, D=D_BASE, C_eff=C_BASE, F_cld_lw=F0_CAM3, dlam_olr=DLAM_CAM3, T_ref_olr=TREF_OLR, n_lat=576, n_time=288, scheme="cn", tol_K=1e-4))
p576 = find_threshold_pco2(e576, surface_albedo_profile(e576.lat_deg, "R2", alpha_dust=0.30, alpha_snow=0.75, phi_dust=15.0), "C2")["pco2_bar"]
out["refinement_576x288_cn_cam3"] = {"R2_d0.30_p15_bar": p576, "ref_288x288_cn_bar": 0.14406547125214195, "rel_diff_pct": 100.0 * abs(p576 - 0.14406547125214195) / 0.14406547125214195}

# 8. Blind out-of-sample CAM3 validation: fit (F0, dlam) ONLY on <=12,800 ppmv (zero PB+CIA)
#    and predict 0.17 bar, 0.38 bar, and CAM3's 0.38 bar C1 threshold out of sample.
pts_7b_lo4 = [(1e-4, 224.4, 235.5), (4e-4, 225.6, 236.8), (1.6e-3, 227.3, 238.5), (1.28e-2, 234.4, 246.1)]
pts_7b_hi2 = [(0.17, 247.4, 257.9), (0.38, 262.8, 271.7)]
oos_out = {}
for tag_o, pts_fit in [("Fig1b_lo4", pts_1b_lo4), ("Fig7b_lo4", pts_7b_lo4)]:
    def _loss(x):
        f0_o, dl_o = float(x[0]), float(x[1])
        if dl_o < 0.0 or dl_o > 2.0:
            return 1e6
        e = SnowballEBM(rt, EBMParams(S=S94, D=D_BASE, C_eff=C_BASE, F_cld_lw=f0_o, dlam_olr=dl_o, T_ref_olr=TREF_OLR, n_lat=72, n_time=72))
        a60 = np.full(72, 0.60)
        return sum((e.solve(p, a60)["T_global"] - tg) ** 2 for p, tg, _ in pts_fit)
    res_o = minimize(_loss, [-1.0, 0.75], method="Nelder-Mead", options={"xatol": 1e-3, "fatol": 1e-4})
    f0_o, dl_o = float(res_o.x[0]), float(res_o.x[1])
    e144 = SnowballEBM(rt, EBMParams(S=S94, D=D_BASE, C_eff=C_BASE, F_cld_lw=f0_o, dlam_olr=dl_o, T_ref_olr=TREF_OLR, n_lat=144, n_time=144))
    a60 = np.full(144, 0.60)
    r_in = [e144.solve(p, a60)["T_global"] - tg for p, tg, _ in pts_fit]
    r_17 = e144.solve(0.17, a60)
    r_38 = e144.solve(0.38, a60)
    c1_pred = find_threshold_pco2(e144, a60, "C1")["pco2_bar"]
    oos_out[tag_o] = {
        "F0_fit": f0_o, "dlam_fit": dl_o,
        "in_sample_rmse_glob_K": float(np.sqrt(np.mean(np.square(r_in)))),
        "oos_dT_glob_0.17_K": r_17["T_global"] - 247.4, "oos_dT_eq_0.17_K": r_17["T_eq_ann"] - 257.9,
        "oos_dT_glob_0.38_K": r_38["T_global"] - 262.8, "oos_dT_eq_0.38_K": r_38["T_eq_ann"] - 271.7,
        "oos_C1_pred_bar": c1_pred,
    }
oos_out["geom_mean_C1_pred_bar"] = math.sqrt(oos_out["Fig1b_lo4"]["oos_C1_pred_bar"] * oos_out["Fig7b_lo4"]["oos_C1_pred_bar"])
out["cam3_blind_out_of_sample"] = oos_out

# 9. Strictly monotonic proportional CO2-forcing attenuation (alpha_co2 above 0.0128 bar)
#    cross-check: CAM3 fit, monotonicity, representative regimes, and 128-sample Marinoan T3a-T3d intervals.
ac_star = brentq(
    lambda ac: SnowballEBM(rt, EBMParams(S=S94, D=D_BASE, C_eff=C_BASE, F_cld_lw=FNET_BASE, alpha_co2=ac, p_ref_co2=0.0128, n_lat=144, n_time=144)).solve(0.38, np.full(144, 0.60))["T_ann_max"] - 273.15,
    0.3, 0.9, xtol=1e-4,
)
e_ac = SnowballEBM(rt, EBMParams(S=S94, D=D_BASE, C_eff=C_BASE, F_cld_lw=FNET_BASE, alpha_co2=ac_star, p_ref_co2=0.0128, n_lat=144, n_time=144))
dg_ac = [e_ac.solve(p, np.full(144, 0.60))["T_global"] - tg for p, tg, _ in pts_7b_cia]
de_ac = [e_ac.solve(p, np.full(144, 0.60))["T_eq_ann"] - te for p, _, te in pts_7b_cia]
em_ac = SnowballEBM(rt, EBMParams(S=S_MARIN, D=D_BASE, C_eff=C_BASE, F_cld_lw=FNET_BASE, alpha_co2=ac_star, p_ref_co2=0.0128, n_lat=144, n_time=144))
ac_mono = {}
for a0 in [0.60, 0.70, 0.75]:
    tms = [em_ac.solve(p, np.full(144, a0))["T_max"] for p in [0.01, 0.05, 0.10, 0.20, 0.38, 0.70, 1.0, 2.0, 5.0]]
    ac_mono[f"alpha_{a0}"] = {"min_dT_max_K": float(np.diff(tms).min()), "monotone": bool(np.diff(tms).min() > 0.0)}
ac_regimes = {}
for rname, reg, kw in [
    ("R0_a0.60_C2", "R0", {"alpha0": 0.60}),
    ("R1_0.55_0.75", "R1", {"alpha_bare": 0.55, "alpha_snow": 0.75, "phi_sub": 15.0}),
    ("R3_Yan_0.70", "R3", {"alpha_base": 0.70, "da_global": 0.06, "match_global_mean": True}),
    ("R2_0.35_p15", "R2", {"alpha_dust": 0.35, "alpha_snow": 0.75, "phi_dust": 15.0}),
    ("R2_0.30_p15", "R2", {"alpha_dust": 0.30, "alpha_snow": 0.75, "phi_dust": 15.0}),
    ("R2_0.25_p15", "R2", {"alpha_dust": 0.25, "alpha_snow": 0.75, "phi_dust": 15.0}),
    ("R4_0.75_0.35", "R4", {"alpha_trop": 0.75, "alpha_mid": 0.35, "alpha_pole": 0.78, "phi_lo": 15.0, "phi_hi": 45.0}),
]:
    rr = find_threshold_pco2(em_ac, surface_albedo_profile(em_ac.lat_deg, reg, **kw), "C2")
    ac_regimes[rname] = {"pco2_bar": rr["pco2_bar"], "status": rr["status"], "co2_condenses": rr["co2_condenses"]}

# Marinoan 128-sample T3a-T3d intervals under alpha_co2 = ac_star (F0 in [-10, 0])
base_atm = {"D": [0.25, 0.55], "C_eff": [0.8e7, 2.5e7], "ecc": [0, 0.06], "obl_deg": [22, 24.5]}
ac_tiers = []
for tname, reg, bdict in [
    ("T3a_clean_R1_alphaCO2", "R1", {"alpha_bare": [0.50, 0.63], "alpha_snow": [0.70, 0.80], "phi_sub": [10, 20], "F_net": [-10, 0], **base_atm}),
    ("T3b_Yan_R3_alphaCO2",   "R3", {"alpha_base": [0.65, 0.75], "da_global": [0.04, 0.08],                       "F_net": [-10, 0], **base_atm}),
    ("T3c_mod_R2_alphaCO2",   "R2", {"alpha_dust": [0.30, 0.45], "alpha_snow": [0.70, 0.80], "phi_dust": [12, 18],"F_net": [-10, 0], **base_atm}),
    ("T3d_heavy_R2_alphaCO2", "R2", {"alpha_dust": [0.20, 0.30], "alpha_snow": [0.70, 0.80], "phi_dust": [15, 22],"F_net": [-10, 0], **base_atm}),
]:
    keys = list(bdict.keys())
    lo = np.array([bdict[k][0] for k in keys], dtype=float)
    hi = np.array([bdict[k][1] for k in keys], dtype=float)
    U = qmc.Sobol(d=len(keys), scramble=True, seed=7).random(128)
    vals = []
    n_clo = n_chi = n_cond = 0
    for i in range(128):
        p = {k: float(lo[j] + U[i, j] * (hi[j] - lo[j])) for j, k in enumerate(keys)}
        e = SnowballEBM(rt, EBMParams(S=S_MARIN, D=p["D"], C_eff=p["C_eff"], F_cld_lw=p["F_net"],
                                      alpha_co2=ac_star, p_ref_co2=0.0128, ecc=p["ecc"], obl_deg=p["obl_deg"],
                                      peri_deg=102.9, n_lat=72, n_time=72, tol_K=2e-4))
        if reg == "R1":
            aa = surface_albedo_profile(e.lat_deg, "R1", alpha_bare=p["alpha_bare"], alpha_snow=p["alpha_snow"], phi_sub=p["phi_sub"])
        elif reg == "R2":
            aa = surface_albedo_profile(e.lat_deg, "R2", alpha_dust=p["alpha_dust"], alpha_snow=p["alpha_snow"], phi_dust=p["phi_dust"])
        else:
            aa = surface_albedo_profile(e.lat_deg, "R3", alpha_base=p["alpha_base"], da_global=p["da_global"], match_global_mean=True, lat_center=22.0, lat_sigma=14.0)
        r = find_threshold_pco2(e, aa, "C2", logp_lo=-4.0, logp_hi=1.0, xtol=2e-4)
        vals.append(r["pco2_bar"])
        if r["co2_condenses"]: n_cond += 1
        if r["status"] == "below_bound": n_clo += 1
        if r["status"] == "above_bound": n_chi += 1
    q05, q50, q95 = np.percentile(vals, [5, 50, 95])
    ac_tiers.append({
        "tier": tname, "p05_bar": float(q05), "p50_bar": float(q50), "p95_bar": float(q95),
        "width_90_dex": float(math.log10(q95 / q05)), "n_cond": n_cond, "n_cens_lo": n_clo, "n_cens_hi": n_chi,
    })
out["cam3_proportional_alpha_co2_check"] = {
    "alpha_co2_star": ac_star,
    "rmse_7b_cia_glob_K": float(np.sqrt(np.mean(np.square(dg_ac)))),
    "rmse_7b_cia_eq_K": float(np.sqrt(np.mean(np.square(de_ac)))),
    "monotonicity": ac_mono,
    "regimes_marinoan": ac_regimes,
    "marinoan_tiers_T3a_T3d": ac_tiers,
}

# 10. Kasting 1D RCM (RH=0.8) dlam attribution + free 3-param (F_0, dlam, alpha_co2) fit to CAM3 Fig. 7b+CIA
Q0_k = S94 / 4.0
a60_72 = np.full(72, 0.60)
dlam_kasting_0d = float(brentq(
    lambda dl: Q0_k * (1.0 - float(rt.palb(0.33, np.array([273.15]), np.array([0.5]), np.array([0.663]))[0]))
               - (float(rt.olr_and_deriv(0.33, np.array([273.15]))[0][0]) + dl * (273.15 - 225.0)),
    -0.5, 1.0, xtol=1e-6,
))
def _eval_3p(x):
    f0_v, dl_v, ac_v = float(x[0]), float(x[1]), float(x[2])
    if dl_v < 0.0 or dl_v > 1.5 or ac_v < 0.2 or ac_v > 1.2:
        return 1e6
    e3 = SnowballEBM(rt, EBMParams(S=S94, D=D_BASE, C_eff=C_BASE, F_cld_lw=f0_v, dlam_olr=dl_v,
                                   T_ref_olr=TREF_OLR, alpha_co2=ac_v, p_ref_co2=0.0128, n_lat=72, n_time=72))
    dg3 = [e3.solve(p, a60_72)["T_global"] - tg for p, tg, _ in pts_7b_cia]
    de38 = e3.solve(0.38, a60_72)["T_eq_ann"] - 273.15
    return float(np.mean(np.square(dg3)) + 0.5 * (de38 / 3.0) ** 2)
res3 = minimize(_eval_3p, [-1.5, 0.65, 0.90], method="Nelder-Mead", options={"xatol": 1e-2, "fatol": 1e-2, "maxiter": 80})
f0_3, dl_3, ac_3 = float(res3.x[0]), float(res3.x[1]), float(res3.x[2])
e3_opt = SnowballEBM(rt, EBMParams(S=S94, D=D_BASE, C_eff=C_BASE, F_cld_lw=f0_3, dlam_olr=dl_3,
                                   T_ref_olr=TREF_OLR, alpha_co2=ac_3, p_ref_co2=0.0128, n_lat=72, n_time=72))
dg3_opt = [e3_opt.solve(p, a60_72)["T_global"] - tg for p, tg, _ in pts_7b_cia]
de3_opt = [e3_opt.solve(p, a60_72)["T_eq_ann"] - te for p, _, te in pts_7b_cia]
c1_3_opt = find_threshold_pco2(e3_opt, a60_72, "C1")["pco2_bar"]
out["kasting_rh08_vs_cam3_3param_fit"] = {
    "kasting_0d_rh08_dlam_Wm2K": dlam_kasting_0d,
    "kasting_0d_dOLR_at_273K_Wm2": dlam_kasting_0d * (273.15 - 225.0),
    "fraction_of_cam3_dlam_from_rh08": dlam_kasting_0d / DLAM_CAM3,
    "free_3param_F0_Wm2": f0_3,
    "free_3param_dlam_Wm2K": dl_3,
    "free_3param_alpha_co2": ac_3,
    "free_3param_rmse_7b_glob_K": float(np.sqrt(np.mean(np.square(dg3_opt)))),
    "free_3param_rmse_7b_eq_K": float(np.sqrt(np.mean(np.square(de3_opt)))),
    "free_3param_C1_a60_bar": c1_3_opt,
}

# 11. Spatial dlam(phi) stress-test of the uniform-dlam approximation (72x72 pure-NumPy BE)
def _solve_spatial_dlam(S_val: float, dlam_vec: np.ndarray, F0_val: float, pco2_bar: float, a_s: np.ndarray) -> dict:
    ebm = SnowballEBM(rt, EBMParams(S=S_val, D=D_BASE, C_eff=C_BASE, F_cld_lw=F0_val, n_lat=72, n_time=72, use_numba=False))
    n = 72
    alpha_step = ebm._effective_C(pco2_bar) / ebm.dt
    T = np.full(n, 235.0)
    T_prev = None
    for _yr in range(80):
        Th = np.empty((72, n))
        for k in range(72):
            Qk, muk = ebm.Q[k], ebm.mu[k]
            Tn = T.copy()
            for _ in range(2):
                palb = rt.palb(pco2_bar, Tn, muk, a_s)
                o, d = rt.olr_and_deriv(pco2_bar, Tn)
                o = o + dlam_vec * np.maximum(0.0, Tn - TREF_OLR)
                d = d + np.where(Tn > TREF_OLR, dlam_vec, 0.0)
                diag = alpha_step - ebm.main_L + d
                rhs = alpha_step * T + Qk * (1.0 - palb) - o + F0_val + d * Tn
                Tn_next = solve_banded((1, 1), ebm._build_banded(diag, -ebm.off_L), rhs, overwrite_ab=True, overwrite_b=True)
                if np.max(np.abs(Tn_next - Tn)) < 1e-5:
                    Tn = Tn_next
                    break
                Tn = Tn_next
            T = np.clip(Tn, 80.0, 420.0)
            Th[k] = T
        if T_prev is not None and np.max(np.abs(Th - T_prev)) < 1e-4:
            break
        T_prev = Th
    T_ann = Th.mean(axis=0)
    eq = np.abs(ebm.lat_deg) < 5.0
    return {"T_global": float(T_ann.mean()), "T_eq_ann": float(T_ann[eq].mean()),
            "T_ann_max": float(T_ann.max()), "T_max": float(Th.max())}

def _thresh_spatial_dlam(S_val: float, w_lat: np.ndarray, dl_scale: float, F0_val: float, a_s: np.ndarray) -> float:
    dvec = dl_scale * w_lat
    lp = brentq(lambda x: _solve_spatial_dlam(S_val, dvec, F0_val, 10.0 ** x, a_s)["T_max"] - 273.15, -4.0, 0.8, xtol=2e-4)
    return float(10.0 ** lp)

ebm72_lat = SnowballEBM(rt, EBMParams(S=S94, n_lat=72, n_time=72)).lat_deg
spatial_profiles = {
    "uniform": np.ones_like(ebm72_lat),
    "subtrop_hadley": 0.35 + 1.65 * np.exp(-((np.abs(ebm72_lat) - 25.0) / 14.0) ** 2),
    "equatorial_cos2": np.cos(np.deg2rad(ebm72_lat)) ** 2,
    "highlat_inv": 0.40 + 1.20 * np.sin(np.deg2rad(ebm72_lat)) ** 2,
}
spatial_out = {}
for pname, wraw in spatial_profiles.items():
    w = wraw / float(np.mean(wraw))
    dl_s = float(brentq(lambda dl: _solve_spatial_dlam(S94, dl * w, F0_CAM3, 0.38, a60_72)["T_ann_max"] - 273.15, 0.2, 2.5, xtol=1e-4))
    dg_s = [_solve_spatial_dlam(S94, dl_s * w, F0_CAM3, p, a60_72)["T_global"] - tg for p, tg, _ in pts_7b_cia]
    de_s = [_solve_spatial_dlam(S94, dl_s * w, F0_CAM3, p, a60_72)["T_eq_ann"] - te for p, _, te in pts_7b_cia]
    spatial_out[pname] = {
        "dlam_global_mean_Wm2K": dl_s,
        "dlam_eq_Wm2K": float(dl_s * w[36]),
        "dlam_sub25_Wm2K": float(dl_s * np.interp(25.0, ebm72_lat, w)),
        "rmse_7b_glob_K": float(np.sqrt(np.mean(np.square(dg_s)))),
        "rmse_7b_eq_K": float(np.sqrt(np.mean(np.square(de_s)))),
        "R1_0.55_0.75_bar": _thresh_spatial_dlam(S_MARIN, w, dl_s, F0_CAM3, surface_albedo_profile(ebm72_lat, "R1", alpha_bare=0.55, alpha_snow=0.75, phi_sub=15.0)),
        "R3_Yan_0.70_bar": _thresh_spatial_dlam(S_MARIN, w, dl_s, F0_CAM3, surface_albedo_profile(ebm72_lat, "R3", alpha_base=0.70, da_global=0.06, match_global_mean=True)),
        "R2_0.30_p15_bar": _thresh_spatial_dlam(S_MARIN, w, dl_s, F0_CAM3, surface_albedo_profile(ebm72_lat, "R2", alpha_dust=0.30, alpha_snow=0.75, phi_dust=15.0)),
        "R4_0.75_0.35_bar": _thresh_spatial_dlam(S_MARIN, w, dl_s, F0_CAM3, surface_albedo_profile(ebm72_lat, "R4", alpha_trop=0.75, alpha_mid=0.35, alpha_pole=0.78, phi_lo=15.0, phi_hi=45.0)),
    }
out["spatial_dlam_weakest_step_test"] = spatial_out

# 12. Independent n=256 (seed=99) Sobol QMC convergence audit on widened Marinoan T3a & T3c
qmc_audit = []
rng_boot = np.random.default_rng(123)
for tname, reg, bdict in [
    ("T3a_clean_ice_R1_n256", "R1", {"alpha_bare": [0.50, 0.63], "alpha_snow": [0.70, 0.80], "phi_sub": [10, 20], "F_net": [-10, 0], "dlam_olr": [0.0, 0.80], **base_atm}),
    ("T3c_mod_dust_belt_R2_n256", "R2", {"alpha_dust": [0.30, 0.45], "alpha_snow": [0.70, 0.80], "phi_dust": [12, 18], "F_net": [-10, 0], "dlam_olr": [0.0, 0.80], **base_atm}),
]:
    keys = list(bdict.keys())
    lo = np.array([bdict[k][0] for k in keys], dtype=float)
    hi = np.array([bdict[k][1] for k in keys], dtype=float)
    U = qmc.Sobol(d=len(keys), scramble=True, seed=99).random(256)
    vals = []
    for i in range(256):
        p = {k: float(lo[j] + U[i, j] * (hi[j] - lo[j])) for j, k in enumerate(keys)}
        e = SnowballEBM(rt, EBMParams(S=S_MARIN, D=p["D"], C_eff=p["C_eff"], F_cld_lw=p["F_net"],
                                      dlam_olr=p["dlam_olr"], T_ref_olr=TREF_OLR, ecc=p["ecc"], obl_deg=p["obl_deg"],
                                      peri_deg=102.9, n_lat=72, n_time=72, tol_K=2e-4))
        aa = (surface_albedo_profile(e.lat_deg, "R1", alpha_bare=p["alpha_bare"], alpha_snow=p["alpha_snow"], phi_sub=p["phi_sub"])
              if reg == "R1" else
              surface_albedo_profile(e.lat_deg, "R2", alpha_dust=p["alpha_dust"], alpha_snow=p["alpha_snow"], phi_dust=p["phi_dust"]))
        vals.append(find_threshold_pco2(e, aa, "C2", logp_lo=-4.0, logp_hi=0.7, xtol=2e-4)["pco2_bar"])
    arr = np.array(vals)
    q05, q50, q95 = np.percentile(arr, [5, 50, 95])
    idx_b = rng_boot.integers(0, 256, size=(1000, 256))
    b05 = np.percentile(arr[idx_b], 5, axis=1)
    b95 = np.percentile(arr[idx_b], 95, axis=1)
    qmc_audit.append({
        "tier": tname, "n": 256, "seed": 99,
        "p05_bar": float(q05), "p50_bar": float(q50), "p95_bar": float(q95),
        "p05_boot_ci95": [float(np.percentile(b05, 2.5)), float(np.percentile(b05, 97.5))],
        "p95_boot_ci95": [float(np.percentile(b95, 2.5)), float(np.percentile(b95, 97.5))],
    })
out["qmc_n256_seed99_audit"] = qmc_audit

with open(os.path.join(HERE, "extra_checks.json"), "w") as f:
    json.dump(out, f, indent=2)
print(json.dumps(out, indent=2))

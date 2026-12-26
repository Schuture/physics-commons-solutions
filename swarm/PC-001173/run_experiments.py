#!/usr/bin/env python3
"""Reproducible experiment suite for PC-001173:
Carbon dioxide threshold for ending Cryogenian Snowball glaciations.

Generates:
  - results_summary.json (all numerical tables, checks, bounds, Sobol indices)
  - table_convergence.csv
  - table_benchmarks.csv
  - table_regimes_r0_r2.csv
  - table_conditional_bounds.csv
  - fig1_benchmarks_convergence.png
  - fig2_dust_albedo_regimes.png
  - fig3_midlat_orbital_runaway.png
  - fig4_sturtian_marinoan_bounds_sobol.png

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 run_experiments.py
"""

from __future__ import annotations

import csv
import json
import math
import os
import time
from typing import Dict, List

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq
from scipy.stats import qmc

from snowball_model import (
    BG14Model,
    CLIMALookup,
    EBMParams,
    LAPSE_RATE,
    S0_MODERN,
    SEC_PER_YEAR,
    SIGMA_SB,
    SnowballEBM,
    T_MELT,
    T_MELTPOND_WU21,
    cloud_sw_delta_albedo,
    co2_frost_point_k,
    dust_belt_albedo_from_flux,
    find_threshold_pco2,
    insolation_and_mu,
    kepler_solar_longitude,
    solar_luminosity_factor,
    surface_albedo_profile,
)

HERE = os.path.dirname(os.path.abspath(__file__))
LUT_PATH = os.path.join(HERE, "data", "radiation_N2_CO2_Sun.h5")

# Reference epochs (Gough 1981, S0 = 1361 W m^-2)
S_STURT_ON = S0_MODERN * solar_luminosity_factor(717.0)   # 1281.12 W m^-2 (0.9413 S0)
S_STURT_END = S0_MODERN * solar_luminosity_factor(661.0)  # 1287.02 W m^-2 (0.9456 S0)
S_MARIN_ON = S0_MODERN * solar_luminosity_factor(651.0)   # 1288.08 W m^-2 (0.9464 S0)
S_MARIN_END = S0_MODERN * solar_luminosity_factor(635.0)  # 1289.78 W m^-2 (0.9477 S0)
S_REF94 = 0.94 * S0_MODERN                                # 1279.34 W m^-2 (GCM intercomparison)

# Production defaults (calibrated to Hu 2011 CAM3 + Abbot 2012/2014 cluster)
D_BASE = 0.35
C_BASE = 1.5e7
FNET_BASE = -5.0  # F_cld_lw (~14 W m^-2) - dOLR_subsat/inv (~19 W m^-2) relative to RH=1 CLIMA-LUT
ECC_MOD = 0.0167
OBL_MOD = 23.44
PERI_MOD = 102.9


def save_csv(path: str, rows: List[Dict]) -> None:
    if not rows:
        return
    keys = list(rows[0].keys())
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


def exp1_verification_and_convergence(rt: CLIMALookup, rt_mu: CLIMALookup, rt_clamp: CLIMALookup) -> Dict:
    print("[Exp 1] Verification, limiting cases, and convergence...")
    out: Dict = {}

    # 1a. Quadrature check of analytical insolation and mu vs 64-pt GL on [-H0, H0]
    x_test = np.array([-0.85, -0.4, 0.0, 0.4, 0.75, 0.96])
    Q_t, mu_t = insolation_and_mu(x_test, S_REF94, ecc=0.05, obl_deg=24.0, peri_deg=45.0, n_time=12)
    lam, roa = kepler_solar_longitude(12, 0.05, 45.0)
    sd = math.sin(math.radians(24.0)) * math.sin(lam[2])
    cd = math.sqrt(1.0 - sd * sd)
    nodes, wts = np.polynomial.legendre.leggauss(64)
    max_q_err = max_mu_err = 0.0
    for j, xj in enumerate(x_test):
        cp = math.sqrt(1.0 - xj * xj)
        h0 = math.acos(max(-1.0, min(1.0, -xj * sd / (cp * cd))))
        if h0 == 0.0:
            continue
        H, W = h0 * nodes, h0 * wts
        cz = xj * sd + cp * cd * np.cos(H)
        q_ref = S_REF94 / (roa[2] ** 2) * np.sum(W * cz) / (2.0 * math.pi)
        mu_ref = np.sum(W * cz * cz) / np.sum(W * cz)
        max_q_err = max(max_q_err, abs(Q_t[2, j] - q_ref))
        max_mu_err = max(max_mu_err, abs(mu_t[2, j] - mu_ref))
    out["quadrature_check"] = {"max_Q_err_Wm2": max_q_err, "max_mu_err": max_mu_err}

    # 1b. Exact 0D limit (S=0.94 S0, z=60 deg, a_s=0.663, T=273.15 K)
    Q0 = S_REF94 / 4.0
    def res0d(lp):
        p = 10.0 ** lp
        alb = float(rt.palb(p, np.array([T_MELT]), np.array([0.5]), np.array([0.663]))[0])
        olr = float(rt.olr_and_deriv(p, np.array([T_MELT]))[0][0])
        return Q0 * (1.0 - alb) - olr
    p0d_exact = 10.0 ** brentq(res0d, -4.0, 0.7, xtol=1e-8)
    # Match using SnowballEBM with D=0 and uniform Q=Q0, mu=0.5
    ebm0 = SnowballEBM(rt, EBMParams(S=S_REF94, D=0.0, F_cld_lw=0.0, n_lat=12, n_time=1, annual_mean_only=True))
    ebm0.Q = np.full((1, 12), Q0)
    ebm0.mu = np.full((1, 12), 0.5)
    r0_ebm = find_threshold_pco2(ebm0, np.full(12, 0.663), "C1", xtol=1e-6)
    out["limit_0d"] = {
        "pco2_exact_bar": p0d_exact,
        "pco2_ebm_bar": r0_ebm["pco2_bar"],
        "rel_err": abs(r0_ebm["pco2_bar"] - p0d_exact) / p0d_exact,
        "hu2011_kasting_0d_bar": 0.33,
    }

    # 1c. Numba vs pure-NumPy parity check
    p_nb = EBMParams(S=S_REF94, D=D_BASE, F_cld_lw=FNET_BASE, n_lat=72, n_time=72, scheme="cn", use_numba=True)
    p_py = EBMParams(S=S_REF94, D=D_BASE, F_cld_lw=FNET_BASE, n_lat=72, n_time=72, scheme="cn", use_numba=False)
    ebm_nb = SnowballEBM(rt, p_nb)
    ebm_py = SnowballEBM(rt, p_py)
    a_r2_72 = surface_albedo_profile(ebm_nb.lat_deg, "R2", alpha_dust=0.30, alpha_snow=0.75, phi_dust=15.0)
    rn = ebm_nb.solve(0.05, a_r2_72, return_history=True)
    rp = ebm_py.solve(0.05, a_r2_72, return_history=True)
    out["numba_parity"] = {
        "max_abs_dT_K": float(np.max(np.abs(rn["T_hist"] - rp["T_hist"]))),
        "d_energy_residual_Wm2": float(abs(rn["energy_residual"] - rp["energy_residual"])),
    }

    # 1d. Convergence table (uniform R0 a=0.60 and sharp dust belt R2 phi=15, a_d=0.30)
    conv_configs = [
        (36, 48, "be"),
        (72, 72, "be"),
        (144, 144, "be"),   # production
        (288, 288, "be"),   # one refinement beyond
        (144, 365, "be"),   # daily time refinement
        (144, 730, "be"),   # half-day time refinement
        (144, 144, "cn"),   # 2nd-order time scheme check
        (288, 288, "cn"),   # refined + 2nd-order
    ]
    conv_rows = []
    for nlat, ntime, sch in conv_configs:
        ebm = SnowballEBM(
            rt,
            EBMParams(S=S_MARIN_END, D=D_BASE, C_eff=C_BASE, F_cld_lw=FNET_BASE,
                      ecc=ECC_MOD, obl_deg=OBL_MOD, peri_deg=PERI_MOD,
                      n_lat=nlat, n_time=ntime, scheme=sch, tol_K=1e-4),
        )
        a_u = surface_albedo_profile(ebm.lat_deg, "R0", alpha0=0.60)
        a_d = surface_albedo_profile(ebm.lat_deg, "R2", alpha_dust=0.30, alpha_snow=0.75, phi_dust=15.0)
        ru = find_threshold_pco2(ebm, a_u, "C2")
        rd = find_threshold_pco2(ebm, a_d, "C2")
        ru1 = find_threshold_pco2(ebm, a_u, "C1")
        conv_rows.append({
            "n_lat": nlat, "n_time": ntime, "scheme": sch,
            "R0_a60_C1_bar": ru1["pco2_bar"],
            "R0_a60_C2_bar": ru["pco2_bar"],
            "R0_lat_max": ru["lat_max"],
            "R0_res_Wm2": ru["energy_residual"],
            "R2_d30_C2_bar": rd["pco2_bar"],
            "R2_lat_max": rd["lat_max"],
            "R2_res_Wm2": rd["energy_residual"],
            "R2_T_eq_ann": rd["T_eq_ann"],
            "R2_years": rd["years"],
        })
    # Compute relative errors against finest (288, 288, cn)
    ref_u1 = conv_rows[-1]["R0_a60_C1_bar"]
    ref_u2 = conv_rows[-1]["R0_a60_C2_bar"]
    ref_d2 = conv_rows[-1]["R2_d30_C2_bar"]
    for row in conv_rows:
        row["rel_err_R0_C1_pct"] = 100.0 * abs(row["R0_a60_C1_bar"] - ref_u1) / ref_u1
        row["rel_err_R0_C2_pct"] = 100.0 * abs(row["R0_a60_C2_bar"] - ref_u2) / ref_u2
        row["rel_err_R2_C2_pct"] = 100.0 * abs(row["R2_d30_C2_bar"] - ref_d2) / ref_d2
    out["convergence_table"] = conv_rows
    save_csv(os.path.join(HERE, "table_convergence.csv"), conv_rows)

    # 1e. Numerical / structural modeling-choice checks (smoothing width, zenith interp, cold extrap, tol, C_CO2)
    base_ebm = SnowballEBM(rt, EBMParams(S=S_MARIN_END, D=D_BASE, C_eff=C_BASE, F_cld_lw=FNET_BASE, n_lat=144, n_time=144))
    a_d_base = surface_albedo_profile(base_ebm.lat_deg, "R2", alpha_dust=0.30, alpha_snow=0.75, phi_dust=15.0, dphi_smooth=2.0)
    r_base = find_threshold_pco2(base_ebm, a_d_base, "C2")
    a_u_base = surface_albedo_profile(base_ebm.lat_deg, "R0", alpha0=0.60)
    ru_base = find_threshold_pco2(base_ebm, a_u_base, "C2")
    # smooth width
    dphi_sens = {}
    for dp in [0.5, 1.0, 2.0, 4.0]:
        adp = surface_albedo_profile(base_ebm.lat_deg, "R2", alpha_dust=0.30, alpha_snow=0.75, phi_dust=15.0, dphi_smooth=dp)
        dphi_sens[f"dphi_{dp}"] = find_threshold_pco2(base_ebm, adp, "C2")["pco2_bar"]
    # zenith interp
    ebm_mu = SnowballEBM(rt_mu, EBMParams(S=S_MARIN_END, D=D_BASE, C_eff=C_BASE, F_cld_lw=FNET_BASE, n_lat=144, n_time=144))
    # cold extrap
    ebm_cl = SnowballEBM(rt_clamp, EBMParams(S=S_MARIN_END, D=D_BASE, C_eff=C_BASE, F_cld_lw=FNET_BASE, n_lat=144, n_time=144))
    # fixed heat capacity (no CO2 column mass)
    ebm_nocc = SnowballEBM(rt, EBMParams(S=S_MARIN_END, D=D_BASE, C_eff=C_BASE, F_cld_lw=FNET_BASE, scale_C_with_pco2=False, n_lat=144, n_time=144))
    # tighter tolerance
    ebm_t5 = SnowballEBM(rt, EBMParams(S=S_MARIN_END, D=D_BASE, C_eff=C_BASE, F_cld_lw=FNET_BASE, n_lat=144, n_time=144, tol_K=1e-5))
    out["numerical_checks"] = {
        "dphi_smooth_R2_bar": dphi_sens,
        "zenith_interp_z_vs_mu_R0_bar": [ru_base["pco2_bar"], find_threshold_pco2(ebm_mu, a_u_base, "C2")["pco2_bar"]],
        "zenith_interp_z_vs_mu_R2_bar": [r_base["pco2_bar"], find_threshold_pco2(ebm_mu, a_d_base, "C2")["pco2_bar"]],
        "cold_extrap_power_vs_clamp_R0_bar": [ru_base["pco2_bar"], find_threshold_pco2(ebm_cl, a_u_base, "C2")["pco2_bar"]],
        "scale_C_with_pco2_True_vs_False_R0_bar": [ru_base["pco2_bar"], find_threshold_pco2(ebm_nocc, a_u_base, "C2")["pco2_bar"]],
        "tol_1e-4_vs_1e-5_R0_bar": [ru_base["pco2_bar"], find_threshold_pco2(ebm_t5, a_u_base, "C2")["pco2_bar"]],
    }

    # 1f. Thermal inertia limits C_eff -> 0 ... inf (proving C2 -> C1)
    c_rows = []
    for C_val in [2e6, 5e6, 1e7, 1.5e7, 2e7, 3e7, 1e8, 5e8]:
        ec = SnowballEBM(rt, EBMParams(S=S_MARIN_END, D=D_BASE, C_eff=C_val, F_cld_lw=FNET_BASE, n_lat=72, n_time=72, max_years=150, scale_C_with_pco2=False))
        au = surface_albedo_profile(ec.lat_deg, "R0", alpha0=0.60)
        rc2 = find_threshold_pco2(ec, au, "C2")
        c_rows.append({"C_eff": C_val, "pco2_C2_bar": rc2["pco2_bar"], "T_eq_ann": rc2["T_eq_ann"], "lat_max": rc2["lat_max"]})
    einf = SnowballEBM(rt, EBMParams(S=S_MARIN_END, D=D_BASE, F_cld_lw=FNET_BASE, n_lat=72, n_time=72, annual_mean_only=True))
    rc1_inf = find_threshold_pco2(einf, surface_albedo_profile(einf.lat_deg, "R0", alpha0=0.60), "C1")
    c_rows.append({"C_eff": float("inf"), "pco2_C2_bar": rc1_inf["pco2_bar"], "T_eq_ann": rc1_inf["T_eq_ann"], "lat_max": rc1_inf["lat_ann_max"]})
    out["C_eff_limits"] = c_rows
    return out


def exp2_benchmarks(rt: CLIMALookup, bg: BG14Model) -> Dict:
    print("[Exp 2] Literature GCM/RCM benchmarks and structural RT comparison...")
    out: Dict = {}
    bench_rows = []

    # 2a. Hu et al. (2011) Kasting RCM (a_s=0.663, S=0.94 S0, F_net=0)
    ek = SnowballEBM(rt, EBMParams(S=S_REF94, D=0.40, C_eff=C_BASE, F_cld_lw=0.0, n_lat=144, n_time=144))
    a663 = surface_albedo_profile(ek.lat_deg, "R0", alpha0=0.663)
    rk1 = find_threshold_pco2(ek, a663, "C1")
    rk2 = find_threshold_pco2(ek, a663, "C2")
    bench_rows.append({
        "benchmark": "Hu2011_KastingRCM_eq", "model": "CLIMA-LUT (Fnet=0, C1)",
        "pco2_bar": rk1["pco2_bar"], "lit_ref_bar": 0.21, "note": "RH=1.0 vs RH=0.8 in Hu2011"
    })
    bench_rows.append({
        "benchmark": "Hu2011_KastingRCM_seas", "model": "CLIMA-LUT (Fnet=0, C2)",
        "pco2_bar": rk2["pco2_bar"], "lit_ref_bar": np.nan, "note": f"T_eq_ann={rk2['T_eq_ann']:.2f} K"
    })

    # 2b. Hu et al. (2011) CAM3 6-point curve (Fig. 1b, digitized values)
    cam3_pts = [
        (1e-4, 224.3, 235.7, 252.6),
        (4e-4, 225.5, 236.9, 253.7),
        (1.6e-3, 227.1, 238.5, 254.8),
        (1.28e-2, 232.7, 244.6, 260.5),
        (0.10, 246.2, 256.5, 266.1),
        (0.20, 249.2, 259.4, 267.7),
    ]
    cam3_comp = {}
    for label, rt_m, fnet in [
        ("CLIMA_Fnet-15", rt, -15.0),
        ("CLIMA_Fnet-10", rt, -10.0),
        ("CLIMA_Fnet-5", rt, -5.0),
        ("CLIMA_Fnet0", rt, 0.0),
        ("BG14_Fnet+25", bg, 25.0),
        ("BG14_Fnet+35", bg, 35.0),
    ]:
        ec = SnowballEBM(rt_m, EBMParams(S=S_REF94, D=D_BASE, C_eff=C_BASE, F_cld_lw=fnet, n_lat=72, n_time=72))
        a60 = surface_albedo_profile(ec.lat_deg, "R0", alpha0=0.60)
        pts_out = []
        Tprev = None
        for pc, tg, te, tm in cam3_pts:
            r = ec.solve(pc, a60, T_init=Tprev)
            Tprev = r["T_ann_profile"]
            pts_out.append({
                "pco2_bar": pc, "T_glob_ebm": r["T_global"], "T_glob_cam3": tg,
                "T_eq_ebm": r["T_eq_ann"], "T_eq_cam3": te,
                "T_mon_max_ebm": r["T_mon_max"], "T_jan_max_cam3": tm,
            })
        rmse_low = float(np.sqrt(np.mean([(p["T_glob_ebm"] - p["T_glob_cam3"]) ** 2 for p in pts_out[:4]])))
        rmse_all = float(np.sqrt(np.mean([(p["T_glob_ebm"] - p["T_glob_cam3"]) ** 2 for p in pts_out])))
        rmse_eq_low = float(np.sqrt(np.mean([(p["T_eq_ebm"] - p["T_eq_cam3"]) ** 2 for p in pts_out[:4]])))
        cam3_comp[label] = {"rmse_glob_low_K": rmse_low, "rmse_glob_all_K": rmse_all, "rmse_eq_low_K": rmse_eq_low, "points": pts_out}
    out["cam3_calibration"] = cam3_comp

    # 2c. 6-GCM spread (FOAM outlier, CAM3/SAM/ECHAM/GENESIS/SP-CAM, LMDz) at a=0.60, S=0.94 S0
    gcm_spread = []
    for name, fnet in [("FOAM_outlier_like", -20.0), ("Lean_GCM", -15.0), ("CAM3_low", -10.0),
                       ("CAM3_SAM_central", -5.0), ("Saturated_CLIMA", 0.0), ("Warm_LMDz_like", 5.0), ("Extreme_LWCF", 10.0)]:
        eg = SnowballEBM(rt, EBMParams(S=S_REF94, D=D_BASE, C_eff=C_BASE, F_cld_lw=fnet, n_lat=144, n_time=144))
        a60 = surface_albedo_profile(eg.lat_deg, "R0", alpha0=0.60)
        rc1 = find_threshold_pco2(eg, a60, "C1")
        rc2 = find_threshold_pco2(eg, a60, "C2")
        rc3 = find_threshold_pco2(eg, a60, "C3")
        gcm_spread.append({
            "case": name, "F_net_Wm2": fnet,
            "C1_bar": rc1["pco2_bar"], "C2_bar": rc2["pco2_bar"], "C3_bar": rc3["pco2_bar"],
            "C1_over_C2": rc1["pco2_bar"] / rc2["pco2_bar"],
            "C1_over_C3": rc1["pco2_bar"] / rc3["pco2_bar"],
            "T_eq_ann_at_C2": rc2["T_eq_ann"],
            "co2_cond_C1": rc1["co2_condenses"], "co2_cond_C2": rc2["co2_condenses"],
        })
        bench_rows.append({
            "benchmark": f"6GCM_{name}", "model": f"CLIMA-LUT (a=0.60, Fnet={fnet:+.0f}, C2)",
            "pco2_bar": rc2["pco2_bar"], "lit_ref_bar": np.nan, "note": f"C1={rc1['pco2_bar']:.4f} bar"
        })
    out["gcm_spread_a60"] = gcm_spread

    # 2d. Pierrehumbert (2004, 2005) FOAM (a=0.664, F_net=-20)
    ef = SnowballEBM(rt, EBMParams(S=S_REF94, D=D_BASE, C_eff=C_BASE, F_cld_lw=-20.0, n_lat=144, n_time=144))
    rf_02 = ef.solve(0.20, surface_albedo_profile(ef.lat_deg, "R0", alpha0=0.664))
    rf_c1 = find_threshold_pco2(ef, surface_albedo_profile(ef.lat_deg, "R0", alpha0=0.664), "C1")
    out["foam_p05"] = {"T_eq_ann_at_0.2bar": rf_02["T_eq_ann"], "deficit_K_below_273": T_MELT - rf_02["T_eq_ann"], "pco2_C1_bar": rf_c1["pco2_bar"], "lit_deficit_K": 30.0}
    bench_rows.append({"benchmark": "Pierrehumbert2005_FOAM", "model": "CLIMA-LUT (a=0.664, Fnet=-20, C1)", "pco2_bar": rf_c1["pco2_bar"], "lit_ref_bar": 0.2, "note": f"At 0.2 bar: {T_MELT-rf_02['T_eq_ann']:.1f} K below melt (lit ~30 K)"})

    # 2e. Wu, Liu & Zhao (2021) criteria ratio check (with D=0.35, C=1.5e7 and C=0.8e7)
    wu21_rows = []
    for C_val in [0.8e7, 1.5e7, 2.5e7]:
        for alpha in [0.55, 0.60, 0.663, 0.70]:
            ew = SnowballEBM(rt, EBMParams(S=S_REF94, D=D_BASE, C_eff=C_val, F_cld_lw=FNET_BASE, n_lat=144, n_time=144))
            aa = surface_albedo_profile(ew.lat_deg, "R0", alpha0=alpha)
            r1 = find_threshold_pco2(ew, aa, "C1")
            r2 = find_threshold_pco2(ew, aa, "C2")
            r2m = find_threshold_pco2(ew, aa, "C2m")
            r3 = find_threshold_pco2(ew, aa, "C3")
            wu21_rows.append({
                "C_eff": C_val, "alpha0": alpha,
                "C1_bar": r1["pco2_bar"], "C2_bar": r2["pco2_bar"], "C2m_bar": r2m["pco2_bar"], "C3_bar": r3["pco2_bar"],
                "C1_over_C2": r1["pco2_bar"] / r2["pco2_bar"],
                "C1_over_C2m": r1["pco2_bar"] / r2m["pco2_bar"],
                "C1_over_C3": r1["pco2_bar"] / r3["pco2_bar"],
                "T_eq_ann_at_C2": r2["T_eq_ann"],
                "T_eq_ann_at_C2m": r2m["T_eq_ann"],
                "lat_max_C2": r2["lat_max"],
            })
    out["wu2021_ratios"] = wu21_rows

    # 2f. Wu & Liu (2024) orbital envelope (e in [0, 0.06], obl in [22, 24.5], peri in [0, 90, 180, 270])
    orb_rows = []
    for ecc in [0.0, 0.0167, 0.04, 0.06]:
        for obl in [22.0, 23.44, 24.5]:
            for peri in ([0.0] if ecc == 0.0 else [0.0, 90.0, 180.0, 270.0]):
                eo = SnowballEBM(rt, EBMParams(S=S_REF94, D=D_BASE, C_eff=C_BASE, F_cld_lw=FNET_BASE,
                                               ecc=ecc, obl_deg=obl, peri_deg=peri, n_lat=144, n_time=144))
                a60 = surface_albedo_profile(eo.lat_deg, "R0", alpha0=0.60)
                rr = find_threshold_pco2(eo, a60, "C2")
                orb_rows.append({"ecc": ecc, "obl_deg": obl, "peri_deg": peri, "pco2_C2_bar": rr["pco2_bar"], "lat_max": rr["lat_max"], "t_max_frac": rr["t_max_frac"]})
    out["wu2024_orbital"] = orb_rows
    p_orb = [r["pco2_C2_bar"] for r in orb_rows]
    bench_rows.append({"benchmark": "WuLiu2024_orbital", "model": "CLIMA-LUT (a=0.60, Fnet=-5, C2)", "pco2_bar": float(np.median(p_orb)), "lit_ref_bar": 0.08, "note": f"range [{min(p_orb):.4f}, {max(p_orb):.4f}] vs lit 0.06-0.10 bar"})

    # 2g. Yan et al. (2025) Pt 2 distributed dust ratio WITHOUT vs WITH continental ice-sheet lapse-rate penalty
    yan_rows = []
    for h_km in [0.0, 1.0, 2.0, 3.0]:
        dT = LAPSE_RATE * h_km * 1000.0
        ey = SnowballEBM(rt, EBMParams(S=S_REF94, D=D_BASE, C_eff=C_BASE, F_cld_lw=FNET_BASE, elev_penalty_K=dT, n_lat=144, n_time=144))
        a_clean = surface_albedo_profile(ey.lat_deg, "R0", alpha0=0.70)
        a_dust = surface_albedo_profile(ey.lat_deg, "R3", alpha_base=0.70, da_global=0.06, match_global_mean=True, lat_center=22.0, lat_sigma=14.0)
        rc = find_threshold_pco2(ey, a_clean, "C2")
        rd = find_threshold_pco2(ey, a_dust, "C2")
        yan_rows.append({
            "h_ice_km": h_km, "dT_elev_K": dT,
            "clean_bar": rc["pco2_bar"], "dusty_bar": rd["pco2_bar"],
            "ratio_clean_over_dusty": rc["pco2_bar"] / rd["pco2_bar"],
            "clean_cond": rc["co2_condenses"], "dusty_cond": rd["co2_condenses"],
            "clean_status": rc["status"],
        })
    # Also test exact Yan local drop (da_global=0, da_peak=0.25 at lat 22, sigma 14) with & without ice sheet
    for a_b in [0.65, 0.70, 0.75]:
        for h_km in [0.0, 2.0]:
            ey = SnowballEBM(rt, EBMParams(S=S_REF94, D=D_BASE, C_eff=C_BASE, F_cld_lw=FNET_BASE, elev_penalty_K=LAPSE_RATE * h_km * 1000.0, n_lat=144, n_time=144))
            ac = surface_albedo_profile(ey.lat_deg, "R0", alpha0=a_b)
            ad = surface_albedo_profile(ey.lat_deg, "R3", alpha_base=a_b, da_global=0.0, da_peak=0.25, lat_center=22.0, lat_sigma=14.0)
            rc = find_threshold_pco2(ey, ac, "C2")
            rd = find_threshold_pco2(ey, ad, "C2")
            yan_rows.append({
                "h_ice_km": h_km, "dT_elev_K": LAPSE_RATE * h_km * 1000.0, "alpha_base": a_b, "mode": "peak0.25",
                "clean_bar": rc["pco2_bar"], "dusty_bar": rd["pco2_bar"],
                "ratio_clean_over_dusty": rc["pco2_bar"] / rd["pco2_bar"],
                "clean_cond": rc["co2_condenses"], "dusty_cond": rd["co2_condenses"],
                "clean_status": rc["status"],
            })
    out["yan2025_ratio"] = yan_rows

    # 2h. Minsky et al. (2026) PCM LBL point check (S=1279, T=288 K, pCO2=9138 ppm)
    olr_m = float(rt.olr_and_deriv(0.009138, np.array([288.0]))[0][0])
    palb_req = 1.0 - olr_m / (1279.0 / 4.0)
    palb_lut_28 = float(rt.palb(0.009138, np.array([288.0]), np.array([0.5]), np.array([0.28]))[0])
    out["minsky2026_check"] = {"OLR_Wm2": olr_m, "implied_palb": palb_req, "lut_palb_at_a028_z60": palb_lut_28, "diff": abs(palb_req - palb_lut_28)}

    # 2i. Structural RT comparison: CLIMA-LUT (PB+CIA, Fnet=-5) vs BG14+KC18 (fixed 1 bar, no PB+CIA, Fnet=+25 & +14)
    rt_comp = []
    for alpha in [0.40, 0.50, 0.60, 0.663, 0.75]:
        e_cl = SnowballEBM(rt, EBMParams(S=S_REF94, D=D_BASE, C_eff=C_BASE, F_cld_lw=-5.0, n_lat=144, n_time=144))
        e_bg14 = SnowballEBM(bg, EBMParams(S=S_REF94, D=D_BASE, C_eff=C_BASE, F_cld_lw=14.0, n_lat=144, n_time=144))
        e_bg25 = SnowballEBM(bg, EBMParams(S=S_REF94, D=D_BASE, C_eff=C_BASE, F_cld_lw=25.0, n_lat=144, n_time=144))
        aa = surface_albedo_profile(e_cl.lat_deg, "R0", alpha0=alpha)
        rcl = find_threshold_pco2(e_cl, aa, "C2")
        rbg14 = find_threshold_pco2(e_bg14, aa, "C2", logp_hi=1.5)
        rbg25 = find_threshold_pco2(e_bg25, aa, "C2", logp_hi=1.5)
        rt_comp.append({
            "alpha0": alpha,
            "CLIMA_Fnet-5_bar": rcl["pco2_bar"], "CLIMA_status": rcl["status"],
            "BG14_Fnet+14_bar": rbg14["pco2_bar"], "BG14_14_status": rbg14["status"],
            "BG14_Fnet+25_bar": rbg25["pco2_bar"], "BG14_25_status": rbg25["status"],
            "ratio_BG25_over_CLIMA": rbg25["pco2_bar"] / rcl["pco2_bar"],
        })
    out["structural_rt_comp"] = rt_comp

    # 2j. Chaverot et al. (2024) required forcing beyond 14 W m^-2 clouds (BG14, a_s=0.60, S=1361 or 0.94*1361)
    # Check required extra forcing ΔF at 400 ppm to hit C1/C2 at a=0.60, S=1361 (Chaverot used modern solar!)
    ech = SnowballEBM(bg, EBMParams(S=S0_MODERN, D=0.5394, C_eff=C_BASE, F_cld_lw=14.0, obl_deg=0.0, ecc=0.0, n_lat=72, n_time=1, annual_mean_only=True))
    a_ch = surface_albedo_profile(ech.lat_deg, "R0", alpha0=0.60)
    def ch_res(df):
        e_tmp = SnowballEBM(bg, EBMParams(S=S0_MODERN, D=0.5394, C_eff=C_BASE, F_cld_lw=14.0 + df, obl_deg=0.0, ecc=0.0, n_lat=72, n_time=1, annual_mean_only=True))
        return e_tmp.solve(4e-4, a_ch)["T_ann_max"] - T_MELT
    df_ch = brentq(ch_res, 0.0, 200.0)
    out["chaverot2024_check"] = {"extra_forcing_Wm2_at_a060_S0": df_ch, "lit_reported_Wm2": 90.0}

    out["benchmark_summary"] = bench_rows
    save_csv(os.path.join(HERE, "table_benchmarks.csv"), bench_rows)
    return out


def exp3_analytical_sensitivity(rt: CLIMALookup) -> Dict:
    print("[Exp 3] Exact analytical sensitivity vs 1D EBM finite differences...")
    out: Dict = {}
    # Test at 0D and 1D (R0 a=0.60 and R2 phi=15, a_d=0.30)
    for label, use_0d, regime, kw in [
        ("0D_a0.60", True, "R0", {"alpha0": 0.60}),
        ("1D_R0_a0.60", False, "R0", {"alpha0": 0.60}),
        ("1D_R2_d0.30_phi15", False, "R2", {"alpha_dust": 0.30, "alpha_snow": 0.75, "phi_dust": 15.0}),
        ("1D_R2_d0.45_phi15", False, "R2", {"alpha_dust": 0.45, "alpha_snow": 0.75, "phi_dust": 15.0}),
    ]:
        S_val = S_MARIN_END
        if use_0d:
            Q_eff = S_val / 4.0
            mu_eff = 0.5
            a_eff = kw["alpha0"]
            def g0(lp):
                p = 10.0 ** lp
                alb = float(rt.palb(p, np.array([T_MELT]), np.array([mu_eff]), np.array([a_eff]))[0])
                olr = float(rt.olr_and_deriv(p, np.array([T_MELT]))[0][0])
                return Q_eff * (1.0 - alb) - olr + FNET_BASE
            lp0 = brentq(g0, -4.0, 0.7, xtol=1e-9)
            p0 = 10.0 ** lp0
            # Analytic implicit function derivatives
            dp = 1e-4
            d_olr_dlp = (float(rt.olr_and_deriv(10**(lp0+dp), np.array([T_MELT]))[0][0]) - float(rt.olr_and_deriv(10**(lp0-dp), np.array([T_MELT]))[0][0])) / (2*dp*math.log(10))
            d_alb_dlp = (float(rt.palb(10**(lp0+dp), np.array([T_MELT]), np.array([mu_eff]), np.array([a_eff]))[0]) - float(rt.palb(10**(lp0-dp), np.array([T_MELT]), np.array([mu_eff]), np.array([a_eff]))[0])) / (2*dp*math.log(10))
            beta_co2 = -d_olr_dlp - Q_eff * d_alb_dlp
            da = 1e-4
            d_alb_da = (float(rt.palb(p0, np.array([T_MELT]), np.array([mu_eff]), np.array([a_eff+da]))[0]) - float(rt.palb(p0, np.array([T_MELT]), np.array([mu_eff]), np.array([a_eff-da]))[0])) / (2*da)
            palb0 = float(rt.palb(p0, np.array([T_MELT]), np.array([mu_eff]), np.array([a_eff]))[0])
            an_da = Q_eff * d_alb_da / beta_co2
            an_dF = -1.0 / beta_co2
            an_dS = -Q_eff * (1.0 - palb0) / (S_val * beta_co2) * S_val  # d ln p / d ln S
            # FD check
            def solve_0d(S_, a_, F_):
                return math.log(10) * brentq(lambda lp: (S_/4)*(1-float(rt.palb(10**lp, np.array([T_MELT]), np.array([mu_eff]), np.array([a_]))[0])) - float(rt.olr_and_deriv(10**lp, np.array([T_MELT]))[0][0]) + F_, -4.0, 0.7, xtol=1e-9)
            fd_da = (solve_0d(S_val, a_eff+0.005, FNET_BASE) - solve_0d(S_val, a_eff-0.005, FNET_BASE)) / 0.01
            fd_dF = (solve_0d(S_val, a_eff, FNET_BASE+0.5) - solve_0d(S_val, a_eff, FNET_BASE-0.5)) / 1.0
            fd_dS = (solve_0d(S_val*1.005, a_eff, FNET_BASE) - solve_0d(S_val*0.995, a_eff, FNET_BASE)) / (math.log(1.005/0.995))
            out[label] = {
                "pco2_bar": p0, "beta_co2_Wm2_per_efold": beta_co2,
                "analytic": {"dlnp_da": an_da, "dlnp_dFnet": an_dF, "dlnp_dlnS": an_dS},
                "fd_1d_ebm": {"dlnp_da": fd_da, "dlnp_dFnet": fd_dF, "dlnp_dlnS": fd_dS},
                "rel_err_pct": {
                    "da": 100*abs(an_da-fd_da)/abs(fd_da),
                    "dF": 100*abs(an_dF-fd_dF)/abs(fd_dF),
                    "dlnS": 100*abs(an_dS-fd_dS)/abs(fd_dS),
                },
            }
        else:
            ebm = SnowballEBM(rt, EBMParams(S=S_val, D=D_BASE, C_eff=C_BASE, F_cld_lw=FNET_BASE, n_lat=144, n_time=144))
            a0 = surface_albedo_profile(ebm.lat_deg, regime, **kw)
            r0 = find_threshold_pco2(ebm, a0, "C2", xtol=1e-5)
            p0 = r0["pco2_bar"]
            lp0 = math.log10(p0)
            # Local beta_co2 at (p0, T_melt, Q_eff = global-mean or local peak)
            dp = 1e-3
            d_olr_dlp = (float(rt.olr_and_deriv(10**(lp0+dp), np.array([T_MELT]))[0][0]) - float(rt.olr_and_deriv(10**(lp0-dp), np.array([T_MELT]))[0][0])) / (2*dp*math.log(10))
            a_loc = float(np.interp(r0["lat_max"], ebm.lat_deg, a0))
            idx_lat = int(np.argmin(np.abs(ebm.lat_deg - r0["lat_max"])))
            Q_loc_ann = float(ebm.Q[:, idx_lat].mean())
            mu_loc_ann = float(np.sum(ebm.Q[:, idx_lat] * ebm.mu[:, idx_lat]) / np.sum(ebm.Q[:, idx_lat]))
            d_alb_dlp = (float(rt.palb(10**(lp0+dp), np.array([T_MELT]), np.array([mu_loc_ann]), np.array([a_loc]))[0]) - float(rt.palb(10**(lp0-dp), np.array([T_MELT]), np.array([mu_loc_ann]), np.array([a_loc]))[0])) / (2*dp*math.log(10))
            beta_loc = -d_olr_dlp - Q_loc_ann * d_alb_dlp
            palb_loc = float(rt.palb(p0, np.array([T_MELT]), np.array([mu_loc_ann]), np.array([a_loc]))[0])
            d_alb_da = (float(rt.palb(p0, np.array([T_MELT]), np.array([mu_loc_ann]), np.array([min(1.0, a_loc+1e-3)]))[0]) - float(rt.palb(p0, np.array([T_MELT]), np.array([mu_loc_ann]), np.array([max(0.2, a_loc-1e-3)]))[0])) / (min(1.0, a_loc+1e-3) - max(0.2, a_loc-1e-3))

            # FD in full 1D seasonal EBM
            def fd_run(S_, a_arr, F_):
                e = SnowballEBM(rt, EBMParams(S=S_, D=D_BASE, C_eff=C_BASE, F_cld_lw=F_, n_lat=144, n_time=144))
                return math.log(find_threshold_pco2(e, a_arr, "C2", xtol=1e-5)["pco2_bar"])
            # Uniform albedo perturbation
            fd_da_glob = (fd_run(S_val, np.clip(a0 + 0.01, 0.2, 1.0), FNET_BASE) - fd_run(S_val, np.clip(a0 - 0.01, 0.2, 1.0), FNET_BASE)) / 0.02
            fd_dF = (fd_run(S_val, a0, FNET_BASE + 1.0) - fd_run(S_val, a0, FNET_BASE - 1.0)) / 2.0
            fd_dS = (fd_run(S_val * 1.01, a0, FNET_BASE) - fd_run(S_val * 0.99, a0, FNET_BASE)) / math.log(1.01 / 0.99)
            out[label] = {
                "pco2_bar": p0, "lat_max": r0["lat_max"], "a_loc": a_loc,
                "Q_loc_ann": Q_loc_ann, "beta_co2_loc": beta_loc,
                "local_0d_formula": {
                    "dlnp_da": Q_loc_ann * d_alb_da / beta_loc,
                    "dlnp_dFnet": -1.0 / beta_loc,
                    "dlnp_dlnS": -Q_loc_ann * (1.0 - palb_loc) / beta_loc,
                },
                "fd_1d_ebm": {"dlnp_da_uniform": fd_da_glob, "dlnp_dFnet": fd_dF, "dlnp_dlnS": fd_dS},
                "halving_dF_Wm2": beta_loc * math.log(2.0),
                "fd_doubling_dF_Wm2": -math.log(2.0) / fd_dF,
            }
    return out


def exp4_regimes_and_physics(rt: CLIMALookup) -> Dict:
    print("[Exp 4] Albedo/dust regimes (R0-R4), mid-lat jump, dust flux, cloud-SW, runaway...")
    out: Dict = {}

    # 4a. R0 uniform sweep (Sturtian end 661 Ma & Marinoan end 635 Ma)
    r0_rows = []
    for alpha in np.linspace(0.35, 0.80, 10):
        for fnet in [-15.0, -5.0, 5.0]:
            for ep, S_val in [("Sturtian_661Ma", S_STURT_END), ("Marinoan_635Ma", S_MARIN_END)]:
                e = SnowballEBM(rt, EBMParams(S=S_val, D=D_BASE, C_eff=C_BASE, F_cld_lw=fnet, n_lat=144, n_time=144))
                aa = surface_albedo_profile(e.lat_deg, "R0", alpha0=float(alpha))
                r1 = find_threshold_pco2(e, aa, "C1")
                r2 = find_threshold_pco2(e, aa, "C2")
                r0_rows.append({
                    "regime": "R0", "epoch": ep, "alpha0": round(float(alpha), 3), "F_net": fnet,
                    "C1_bar": r1["pco2_bar"], "C2_bar": r2["pco2_bar"],
                    "C1_status": r1["status"], "C2_status": r2["status"],
                    "lat_max_C2": r2["lat_max"], "co2_cond_C2": r2["co2_condenses"],
                })
    out["R0_grid"] = r0_rows

    # 4b. R1 clean two-zone sea-glacier (no dust)
    r1_rows = []
    for phi_s in [10.0, 15.0, 20.0]:
        for ab in [0.27, 0.45, 0.50, 0.55, 0.60, 0.63]:
            e = SnowballEBM(rt, EBMParams(S=S_MARIN_END, D=D_BASE, C_eff=C_BASE, F_cld_lw=FNET_BASE, n_lat=144, n_time=144))
            aa = surface_albedo_profile(e.lat_deg, "R1", alpha_bare=ab, alpha_snow=0.75, phi_sub=phi_s)
            rr = find_threshold_pco2(e, aa, "C2")
            r1_rows.append({"phi_sub": phi_s, "alpha_bare": ab, "pco2_C2_bar": rr["pco2_bar"], "status": rr["status"], "lat_max": rr["lat_max"], "co2_cond": rr["co2_condenses"]})
    out["R1_clean_seaglacier"] = r1_rows

    # 4c. R2 Abbot & Pierrehumbert (2010) tropical dust belt 2D grid (Marinoan 635 Ma & Sturtian 661 Ma)
    phi_vals = [5.0, 10.0, 15.0, 20.0, 25.0]
    ad_vals = [0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55]
    r2_grid_m = np.zeros((len(phi_vals), len(ad_vals)))
    r2_grid_s = np.zeros((len(phi_vals), len(ad_vals)))
    r2_rows = []
    em = SnowballEBM(rt, EBMParams(S=S_MARIN_END, D=D_BASE, C_eff=C_BASE, F_cld_lw=FNET_BASE, n_lat=144, n_time=144))
    es = SnowballEBM(rt, EBMParams(S=S_STURT_END, D=D_BASE, C_eff=C_BASE, F_cld_lw=FNET_BASE, n_lat=144, n_time=144))
    for i, pd in enumerate(phi_vals):
        for j, ad in enumerate(ad_vals):
            aa = surface_albedo_profile(em.lat_deg, "R2", alpha_dust=ad, alpha_snow=0.75, phi_dust=pd)
            rm = find_threshold_pco2(em, aa, "C2")
            rs = find_threshold_pco2(es, aa, "C2")
            r2_grid_m[i, j] = rm["pco2_bar"]
            r2_grid_s[i, j] = rs["pco2_bar"]
            r2_rows.append({
                "phi_dust": pd, "alpha_dust": ad,
                "Marinoan_C2_bar": rm["pco2_bar"], "Marinoan_status": rm["status"], "Marinoan_lat": rm["lat_max"],
                "Sturtian_C2_bar": rs["pco2_bar"], "Sturtian_status": rs["status"],
                "ratio_St_over_Ma": rs["pco2_bar"] / rm["pco2_bar"],
                "co2_cond_Ma": rm["co2_condenses"],
            })
    out["R2_dust_belt"] = {"phi_vals": phi_vals, "ad_vals": ad_vals, "grid_marinoan": r2_grid_m.tolist(), "grid_sturtian": r2_grid_s.tolist(), "rows": r2_rows}
    save_csv(os.path.join(HERE, "table_regimes_r0_r2.csv"), r2_rows)

    # 4d. Conceptual mass-balance coupling of Yan (2025) Pt 1 dust emissions (494-3051 Tg/yr) -> sea-glacier belt
    flux_rows = []
    for em_tg in [494.0, 1000.0, 2000.0, 3051.0]:
        for tau_yr in [1e3, 3e3, 1e4, 3e4, 1e5]:
            ad, chi = dust_belt_albedo_from_flux(em_tg, tau_yr, phi_dust_deg=15.0, alpha_bare=0.58, alpha_dust_inf=0.22, chi_star_kg_m2=0.05, retention_frac=0.30)
            aa = surface_albedo_profile(em.lat_deg, "R2", alpha_dust=ad, alpha_snow=0.75, phi_dust=15.0)
            rr = find_threshold_pco2(em, aa, "C2")
            flux_rows.append({"emission_Tg_yr": em_tg, "tau_sg_yr": tau_yr, "chi_d_kg_m2": chi, "alpha_dust": ad, "pco2_C2_bar": rr["pco2_bar"], "status": rr["status"]})
    out["yan2025_seaglacier_coupling"] = flux_rows

    # 4e. R4 mid-latitude snowfall-albedo asymmetry (de Vrese et al. 2021) phase diagram
    at_vals = [0.60, 0.65, 0.70, 0.75, 0.80]
    am_vals = [0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65]
    r4_p = np.zeros((len(at_vals), len(am_vals)))
    r4_lat = np.zeros((len(at_vals), len(am_vals)))
    for i, at in enumerate(at_vals):
        for j, am in enumerate(am_vals):
            aa = surface_albedo_profile(em.lat_deg, "R4", alpha_trop=at, alpha_mid=am, alpha_pole=0.78, phi_lo=15.0, phi_hi=45.0)
            rr = find_threshold_pco2(em, aa, "C2")
            r4_p[i, j] = rr["pco2_bar"]
            r4_lat[i, j] = abs(rr["lat_max"])
    out["R4_midlat_phase"] = {"a_trop_vals": at_vals, "a_mid_vals": am_vals, "pco2_bar": r4_p.tolist(), "abs_lat_max": r4_lat.tolist()}

    # 4f. Differential two-stream cloud-SW shielding over dark dusty ice vs bright snow (a_ref=0.60)
    sw_rows = []
    for r_c in [0.0, 0.05, 0.10, 0.20, 0.30]:
        esw = SnowballEBM(rt, EBMParams(S=S_MARIN_END, D=D_BASE, C_eff=C_BASE, F_cld_lw=FNET_BASE,
                                        f_cloud=0.5, r_cloud=r_c, a_ref_sw=0.60, n_lat=144, n_time=144))
        for label, reg, kw in [
            ("R2_d0.25", "R2", {"alpha_dust": 0.25, "alpha_snow": 0.75, "phi_dust": 15.0}),
            ("R2_d0.35", "R2", {"alpha_dust": 0.35, "alpha_snow": 0.75, "phi_dust": 15.0}),
            ("R2_d0.45", "R2", {"alpha_dust": 0.45, "alpha_snow": 0.75, "phi_dust": 15.0}),
            ("R0_a0.60", "R0", {"alpha0": 0.60}),
            ("R0_a0.75", "R0", {"alpha0": 0.75}),
        ]:
            aa = surface_albedo_profile(esw.lat_deg, reg, **kw)
            rr = find_threshold_pco2(esw, aa, "C2")
            sw_rows.append({"r_cloud": r_c, "case": label, "pco2_C2_bar": rr["pco2_bar"], "status": rr["status"], "lat_max": rr["lat_max"]})
    out["cloud_sw_shielding"] = sw_rows

    # 4g. Dynamic melt-albedo runaway check (does crossing C2 trigger sustained retreat / reopening?)
    runaway_out = {}
    for label, reg, kw in [
        ("R0_a0.60", "R0", {"alpha0": 0.60}),
        ("R2_d0.30_phi15", "R2", {"alpha_dust": 0.30, "alpha_snow": 0.75, "phi_dust": 15.0}),
        ("R4_t0.75_m0.35", "R4", {"alpha_trop": 0.75, "alpha_mid": 0.35, "alpha_pole": 0.78, "phi_lo": 15.0, "phi_hi": 45.0}),
    ]:
        e_fix = SnowballEBM(rt, EBMParams(S=S_MARIN_END, D=D_BASE, C_eff=C_BASE, F_cld_lw=FNET_BASE, n_lat=144, n_time=144))
        aa = surface_albedo_profile(e_fix.lat_deg, reg, **kw)
        p_c2 = find_threshold_pco2(e_fix, aa, "C2")["pco2_bar"]
        e_run = SnowballEBM(rt, EBMParams(S=S_MARIN_END, D=D_BASE, C_eff=C_BASE, F_cld_lw=FNET_BASE,
                                          melt_feedback=True, alpha_melt=0.22, T_melt_start=271.35, T_melt_width=1.5,
                                          n_lat=144, n_time=144, max_years=100))
        # Continuation upward in pCO2 from 0.5*p_c2 to 2.0*p_c2
        mults = [0.5, 0.7, 0.8, 0.9, 0.95, 1.0, 1.05, 1.1, 1.2, 1.5, 2.0]
        trace = []
        Tprev = None
        p_jump = None
        for m in mults:
            pc = min(max(p_c2 * m, 1.1e-4), 1.5)
            r = e_run.solve(pc, aa, T_init=Tprev)
            Tprev = r["T_ann_profile"]
            trace.append({"mult": m, "pco2_bar": pc, "T_glob": r["T_global"], "T_max": r["T_max"], "T_eq_ann": r["T_eq_ann"]})
            if p_jump is None and r["T_global"] > 280.0:
                p_jump = pc
        runaway_out[label] = {"p_C2_fixed_bar": p_c2, "p_runaway_jump_bar": p_jump, "jump_over_C2": (p_jump / p_c2 if p_jump else None), "trace": trace}
    out["melt_runaway_check"] = runaway_out
    return out


def exp5_sturtian_marinoan_and_sobol(rt: CLIMALookup) -> Dict:
    print("[Exp 5] Sturtian vs Marinoan bounds, constraint ladder, Sobol decomposition, duration...")
    out: Dict = {}

    # 5a. Pure solar-luminosity comparison across 5 representative regimes (matched albedo & orbit)
    rep_cases = [
        ("R0_clean_snow_a0.75", "R0", {"alpha0": 0.75}),
        ("R0_bare_ice_a0.60", "R0", {"alpha0": 0.60}),
        ("R1_clean_sg_0.55_0.75", "R1", {"alpha_bare": 0.55, "alpha_snow": 0.75, "phi_sub": 15.0}),
        ("R3_Yan2025_da0.06", "R3", {"alpha_base": 0.70, "da_global": 0.06, "match_global_mean": True, "lat_center": 22.0, "lat_sigma": 14.0}),
        ("R2_mudball_d0.35_p15", "R2", {"alpha_dust": 0.35, "alpha_snow": 0.75, "phi_dust": 15.0}),
        ("R2_mudball_d0.25_p15", "R2", {"alpha_dust": 0.25, "alpha_snow": 0.75, "phi_dust": 15.0}),
        ("R4_midlat_t0.75_m0.40", "R4", {"alpha_trop": 0.75, "alpha_mid": 0.40, "alpha_pole": 0.78, "phi_lo": 15.0, "phi_hi": 45.0}),
    ]
    solar_comp = []
    for label, reg, kw in rep_cases:
        vals = {}
        for ep, S_val in [("St_717Ma", S_STURT_ON), ("St_661Ma", S_STURT_END), ("Ma_651Ma", S_MARIN_ON), ("Ma_635Ma", S_MARIN_END)]:
            e = SnowballEBM(rt, EBMParams(S=S_val, D=D_BASE, C_eff=C_BASE, F_cld_lw=FNET_BASE, n_lat=144, n_time=144))
            aa = surface_albedo_profile(e.lat_deg, reg, **kw)
            rr = find_threshold_pco2(e, aa, "C2")
            vals[ep] = rr["pco2_bar"]
        solar_comp.append({
            "case": label, **vals,
            "ratio_St661_over_Ma635": vals["St_661Ma"] / vals["Ma_635Ma"],
            "ratio_St717_over_Ma635": vals["St_717Ma"] / vals["Ma_635Ma"],
        })
    out["pure_solar_comparison"] = solar_comp

    # 5b. Required Δα between Sturtian and Marinoan to explain 56/4 = 14× threshold ratio (constant V, no seafloor sink)
    e_s = SnowballEBM(rt, EBMParams(S=S_STURT_END, D=D_BASE, C_eff=C_BASE, F_cld_lw=FNET_BASE, n_lat=144, n_time=144))
    e_m = SnowballEBM(rt, EBMParams(S=S_MARIN_END, D=D_BASE, C_eff=C_BASE, F_cld_lw=FNET_BASE, n_lat=144, n_time=144))
    da_req = []
    for a_st in [0.60, 0.65, 0.70, 0.75]:
        p_st = find_threshold_pco2(e_s, surface_albedo_profile(e_s.lat_deg, "R0", alpha0=a_st), "C2")["pco2_bar"]
        p_target = p_st / 14.0
        a_ma = brentq(lambda a: find_threshold_pco2(e_m, surface_albedo_profile(e_m.lat_deg, "R0", alpha0=a), "C2")["pco2_bar"] - p_target, 0.25, a_st)
        da_req.append({"alpha_Sturtian": a_st, "pCO2_Sturtian_bar": p_st, "alpha_Marinoan_for_14x": a_ma, "delta_alpha_req": a_st - a_ma, "pCO2_Marinoan_bar": p_target})
    # Also compute implied durations (pCO2* / V) with zero seafloor sink for V = 5.7, 15, 25, 47 bar/Gyr
    dur_rows = []
    for label, reg, kw in rep_cases:
        p_st = find_threshold_pco2(e_s, surface_albedo_profile(e_s.lat_deg, reg, **kw), "C2")["pco2_bar"]
        p_ma = find_threshold_pco2(e_m, surface_albedo_profile(e_m.lat_deg, reg, **kw), "C2")["pco2_bar"]
        row = {"case": label, "p_St_bar": p_st, "p_Ma_bar": p_ma}
        for V in [5.7, 15.0, 25.0, 47.0]:
            row[f"tau_St_Myr_V{V}"] = (p_st / V) * 1000.0
            row[f"tau_Ma_Myr_V{V}"] = (p_ma / V) * 1000.0
        dur_rows.append(row)
    out["duration_and_da_req"] = {"delta_alpha_for_14x": da_req, "zero_sink_durations_Myr": dur_rows}

    # 5c. Sobol / Saltelli global sensitivity analysis of Y = log10(pCO2* [bar]) at Marinoan 635 Ma (72x72)
    # Check convergence at N = 256 vs N = 512!
    param_spec = [
        ("alpha_trop", 0.25, 0.75),
        ("alpha_snow", 0.65, 0.82),
        ("phi_dust", 8.0, 25.0),
        ("F_net", -15.0, 5.0),
        ("D", 0.25, 0.55),
        ("C_eff", 0.8e7, 2.5e7),
        ("ecc", 0.0, 0.06),
        ("obl_deg", 22.0, 24.5),
    ]
    d = len(param_spec)
    lows = np.array([p[1] for p in param_spec])
    highs = np.array([p[2] for p in param_spec])

    def eval_point(u_vec: np.ndarray, S_val: float) -> float:
        a_t, a_s, ph, fn, D_, C_, ec_, ob_ = u_vec
        e = SnowballEBM(rt, EBMParams(S=S_val, D=float(D_), C_eff=float(C_), F_cld_lw=float(fn),
                                      ecc=float(ec_), obl_deg=float(ob_), peri_deg=90.0,
                                      n_lat=72, n_time=72, tol_K=2e-4))
        aa = surface_albedo_profile(e.lat_deg, "R2", alpha_dust=float(a_t), alpha_snow=float(a_s), phi_dust=float(ph))
        r = find_threshold_pco2(e, aa, "C2", logp_lo=-4.0, logp_hi=0.69897, xtol=2e-4)
        return math.log10(r["pco2_bar"])

    def run_sobol(N_pow2: int, S_val: float, seed: int = 42):
        t0 = time.time()
        sampler = qmc.Sobol(d=2 * d, scramble=True, seed=seed)
        U = sampler.random(N_pow2)
        A = lows + U[:, :d] * (highs - lows)
        B = lows + U[:, d:] * (highs - lows)
        yA = np.array([eval_point(A[i], S_val) for i in range(N_pow2)])
        yB = np.array([eval_point(B[i], S_val) for i in range(N_pow2)])
        yAB = np.empty((d, N_pow2))
        for j in range(d):
            ABj = A.copy()
            ABj[:, j] = B[:, j]
            yAB[j] = [eval_point(ABj[i], S_val) for i in range(N_pow2)]
        varY = float(np.var(np.concatenate([yA, yB]), ddof=1))
        # Saltelli (2010) / Jansen (1999) estimators
        S1 = np.array([float(np.mean(yB * (yAB[j] - yA))) / varY for j in range(d)])
        ST = np.array([0.5 * float(np.mean((yA - yAB[j]) ** 2)) / varY for j in range(d)])
        # Bootstrap 95% CIs (1000 resamples)
        rng = np.random.default_rng(seed + 100)
        b_S1 = np.empty((500, d))
        b_ST = np.empty((500, d))
        for b in range(500):
            idx = rng.integers(0, N_pow2, size=N_pow2)
            v = np.var(np.concatenate([yA[idx], yB[idx]]), ddof=1)
            for j in range(d):
                b_S1[b, j] = np.mean(yB[idx] * (yAB[j, idx] - yA[idx])) / v
                b_ST[b, j] = 0.5 * np.mean((yA[idx] - yAB[j, idx]) ** 2) / v
        elapsed = time.time() - t0
        y_all = np.concatenate([yA, yB])
        cens_lo = int(np.sum(y_all <= -3.999))
        cens_hi = int(np.sum(y_all >= 0.698))
        return {
            "N_base": N_pow2, "n_evals": N_pow2 * (d + 2), "elapsed_s": elapsed,
            "mean_log10_pbar": float(np.mean(y_all)), "std_log10_pbar": float(np.std(y_all, ddof=1)),
            "p05_bar": float(10 ** np.percentile(y_all, 5)),
            "p50_bar": float(10 ** np.percentile(y_all, 50)),
            "p95_bar": float(10 ** np.percentile(y_all, 95)),
            "min_bar": float(10 ** np.min(y_all)), "max_bar": float(10 ** np.max(y_all)),
            "censored_lo": cens_lo, "censored_hi": cens_hi,
            "indices": [
                {
                    "param": param_spec[j][0],
                    "range": [param_spec[j][1], param_spec[j][2]],
                    "S1": float(S1[j]), "S1_ci95": [float(np.percentile(b_S1[:, j], 2.5)), float(np.percentile(b_S1[:, j], 97.5))],
                    "ST": float(ST[j]), "ST_ci95": [float(np.percentile(b_ST[:, j], 2.5)), float(np.percentile(b_ST[:, j], 97.5))],
                }
                for j in range(d)
            ],
            "y_samples": y_all.tolist() if N_pow2 == 512 else None,
        }

    sob_256 = run_sobol(256, S_MARIN_END, seed=42)
    sob_512 = run_sobol(512, S_MARIN_END, seed=42)
    sob_sturt = run_sobol(256, S_STURT_END, seed=42)
    print(f"  Sobol 256: {sob_256['elapsed_s']:.1f}s | 512: {sob_512['elapsed_s']:.1f}s | Sturtian 256: {sob_sturt['elapsed_s']:.1f}s")
    out["sobol_marinoan_256"] = sob_256
    out["sobol_marinoan_512"] = {k: v for k, v in sob_512.items() if k != "y_samples"}
    out["sobol_sturtian_256"] = sob_sturt

    # 5d. Conditional bound-tightening ladder (explicit LHS/Sobol envelopes per tier, BOTH events)
    # Use 256 scrambled Sobol samples per tier for clean quantile + min/max bounds!
    def eval_tier(name: str, epoch: str, S_val: float, regime: str, bounds_dict: Dict, criteria: List[str], n_qmc: int = 128, seed: int = 7):
        keys = list(bounds_dict.keys())
        lo = np.array([bounds_dict[k][0] for k in keys])
        hi = np.array([bounds_dict[k][1] for k in keys])
        # Deterministic scrambled Sobol (pad to power of 2)
        sam = qmc.Sobol(d=len(keys), scramble=True, seed=seed)
        U = sam.random(n_qmc)
        vals = []
        n_cond = 0
        n_clo = n_chi = 0
        for i in range(n_qmc):
            p = {k: float(lo[j] + U[i, j] * (hi[j] - lo[j])) for j, k in enumerate(keys)}
            crit = criteria[i % len(criteria)]
            e = SnowballEBM(rt, EBMParams(
                S=S_val, D=p.get("D", D_BASE), C_eff=p.get("C_eff", C_BASE),
                F_cld_lw=p.get("F_net", FNET_BASE), ecc=p.get("ecc", ECC_MOD),
                obl_deg=p.get("obl_deg", OBL_MOD), peri_deg=p.get("peri_deg", PERI_MOD),
                elev_penalty_K=LAPSE_RATE * p.get("h_ice_km", 0.0) * 1000.0,
                n_lat=72, n_time=72, tol_K=2e-4,
            ))
            if regime == "R1":
                aa = surface_albedo_profile(e.lat_deg, "R1", alpha_bare=p["alpha_bare"], alpha_snow=p["alpha_snow"], phi_sub=p["phi_sub"])
            elif regime == "R2":
                aa = surface_albedo_profile(e.lat_deg, "R2", alpha_dust=p["alpha_dust"], alpha_snow=p["alpha_snow"], phi_dust=p["phi_dust"])
            elif regime == "R3":
                aa = surface_albedo_profile(e.lat_deg, "R3", alpha_base=p["alpha_base"], da_global=p["da_global"], match_global_mean=True, lat_center=22.0, lat_sigma=14.0)
            elif regime == "R0":
                aa = surface_albedo_profile(e.lat_deg, "R0", alpha0=p["alpha0"])
            else:
                raise ValueError(regime)
            r = find_threshold_pco2(e, aa, crit, logp_lo=-4.0, logp_hi=0.85, xtol=2e-4)
            vals.append(r["pco2_bar"])
            if r["co2_condenses"]:
                n_cond += 1
            if r["status"] == "below_bound":
                n_clo += 1
            if r["status"] == "above_bound":
                n_chi += 1
        arr = np.array(vals)
        q05, q50, q95 = np.percentile(arr, [5, 50, 95])
        return {
            "tier": name, "epoch": epoch, "n": n_qmc,
            "p05_bar": float(q05), "p50_bar": float(q50), "p95_bar": float(q95),
            "min_bar": float(arr.min()), "max_bar": float(arr.max()),
            "width_90_dex": float(math.log10(q95 / q05)),
            "width_90_factor": float(q95 / q05),
            "frac_co2_cond": n_cond / n_qmc,
            "n_cens_lo": n_clo, "n_cens_hi": n_chi,
        }

    tiers = [
        ("T0_full_unconstrained", "R2", {"alpha_dust": [0.20, 0.75], "alpha_snow": [0.65, 0.82], "phi_dust": [8, 25], "F_net": [-20, 10], "D": [0.25, 0.55], "C_eff": [0.8e7, 2.5e7], "ecc": [0, 0.06], "obl_deg": [22, 24.5]}, ["C1", "C2"]),
        ("T1_fix_C2_seasonal", "R2", {"alpha_dust": [0.20, 0.75], "alpha_snow": [0.65, 0.82], "phi_dust": [8, 25], "F_net": [-20, 10], "D": [0.25, 0.55], "C_eff": [0.8e7, 2.5e7], "ecc": [0, 0.06], "obl_deg": [22, 24.5]}, ["C2"]),
        ("T2_fix_GCM_clouds", "R2", {"alpha_dust": [0.20, 0.75], "alpha_snow": [0.65, 0.82], "phi_dust": [8, 25], "F_net": [-10, 0], "D": [0.25, 0.55], "C_eff": [0.8e7, 2.5e7], "ecc": [0, 0.06], "obl_deg": [22, 24.5]}, ["C2"]),
        ("T3a_clean_ice_R1", "R1", {"alpha_bare": [0.50, 0.63], "alpha_snow": [0.70, 0.80], "phi_sub": [10, 20], "F_net": [-10, 0], "D": [0.25, 0.55], "C_eff": [0.8e7, 2.5e7], "ecc": [0, 0.06], "obl_deg": [22, 24.5]}, ["C2"]),
        ("T3b_Yan2025_dist_R3", "R3", {"alpha_base": [0.65, 0.75], "da_global": [0.04, 0.08], "F_net": [-10, 0], "D": [0.25, 0.55], "C_eff": [0.8e7, 2.5e7], "ecc": [0, 0.06], "obl_deg": [22, 24.5]}, ["C2"]),
        ("T3c_mod_dust_belt_R2", "R2", {"alpha_dust": [0.30, 0.45], "alpha_snow": [0.70, 0.80], "phi_dust": [12, 18], "F_net": [-10, 0], "D": [0.25, 0.55], "C_eff": [0.8e7, 2.5e7], "ecc": [0, 0.06], "obl_deg": [22, 24.5]}, ["C2"]),
        ("T3d_heavy_mudball_R2", "R2", {"alpha_dust": [0.20, 0.30], "alpha_snow": [0.70, 0.80], "phi_dust": [15, 22], "F_net": [-10, 0], "D": [0.25, 0.55], "C_eff": [0.8e7, 2.5e7], "ecc": [0, 0.06], "obl_deg": [22, 24.5]}, ["C2"]),
        ("T4_mod_dust_fixed_atm", "R2", {"alpha_dust": [0.30, 0.45], "alpha_snow": [0.70, 0.80], "phi_dust": [12, 18]}, ["C2"]),
        ("T4b_clean_fixed_atm", "R1", {"alpha_bare": [0.50, 0.63], "alpha_snow": [0.70, 0.80], "phi_sub": [10, 20]}, ["C2"]),
    ]
    ladder_rows = []
    for tname, reg, bdict, crits in tiers:
        for ep, S_val in [("Sturtian_661Ma", S_STURT_END), ("Marinoan_635Ma", S_MARIN_END)]:
            ladder_rows.append(eval_tier(tname, ep, S_val, reg, bdict, crits, n_qmc=128))
    out["conditional_ladder"] = ladder_rows
    save_csv(os.path.join(HERE, "table_conditional_bounds.csv"), ladder_rows)
    return out


def make_figures(e1: Dict, e2: Dict, e3: Dict, e4: Dict, e5: Dict) -> None:
    print("[Plots] Generating 4 publication-grade diagnostic figures...")
    plt.rcParams.update({"font.size": 9.5, "axes.grid": True, "grid.alpha": 0.25, "figure.dpi": 160})

    # Fig 1: Benchmarks (CAM3 6-pt curve) + Convergence
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.4))
    ax = axes[0]
    cam = e2["cam3_calibration"]
    p_vals = [p["pco2_bar"] for p in cam["CLIMA_Fnet-5"]["points"]]
    ax.semilogx(p_vals, [p["T_glob_cam3"] for p in cam["CLIMA_Fnet-5"]["points"]], "ko-", lw=2, ms=6, label="Hu 2011 CAM3 (Ps=1 bar)")
    for k, col, ls in [("CLIMA_Fnet-15", "#1f77b4", "--"), ("CLIMA_Fnet-10", "#1f77b4", "-"),
                       ("CLIMA_Fnet-5", "#d62728", "-"), ("CLIMA_Fnet0", "#ff7f0e", "-."),
                       ("BG14_Fnet+25", "#2ca02c", ":")]:
        ax.semilogx(p_vals, [p["T_glob_ebm"] for p in cam[k]["points"]], color=col, ls=ls, lw=1.6,
                    label=f"{k} (RMSE≤12.8k: {cam[k]['rmse_glob_low_K']:.1f} K)")
    ax.annotate("PB+CIA + ice-cap\ndivergence >0.1 bar", xy=(0.15, 255), xytext=(0.015, 266),
                arrowprops=dict(arrowstyle="->", color="0.3"), fontsize=8)
    ax.set_xlabel("CO₂ partial pressure [bar]")
    ax.set_ylabel("Global annual-mean surface T [K]")
    ax.set_title("A. Calibration vs Hu et al. (2011) CAM3 (a_s = 0.60)")
    ax.legend(fontsize=7.3, loc="lower right")

    ax = axes[1]
    cr = [r for r in e1["convergence_table"] if r["scheme"] == "be" and r["n_lat"] == r["n_time"]]
    ns = [r["n_lat"] for r in cr]
    ax.loglog(ns, [max(r["rel_err_R0_C1_pct"], 1e-4) for r in cr], "o-", label="R0 (α=0.60) C1")
    ax.loglog(ns, [max(r["rel_err_R0_C2_pct"], 1e-4) for r in cr], "s-", label="R0 (α=0.60) C2")
    ax.loglog(ns, [max(r["rel_err_R2_C2_pct"], 1e-4) for r in cr], "^-", label="R2 (α_d=0.30, φ=15°) C2")
    ax.axvline(144, color="0.4", ls="--", lw=1, label="Production (144×144)")
    ax.set_xlabel("Resolution N_lat = N_time")
    ax.set_ylabel("Relative error vs (288×288 CN) [%]")
    ax.set_title("B. Grid & Time-Step Convergence (+1 Refinement Beyond)")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig1_benchmarks_convergence.png"))
    plt.close(fig)

    # Fig 2: R2 tropical dust belt heatmap + R0/R1/R2/R3 curves + Yan2025 coupling
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.5))
    ax = axes[0]
    r2 = e4["R2_dust_belt"]
    Z = np.log10(np.array(r2["grid_marinoan"]))
    im = ax.imshow(Z, origin="lower", aspect="auto",
                   extent=[r2["ad_vals"][0]-0.025, r2["ad_vals"][-1]+0.025, r2["phi_vals"][0]-2.5, r2["phi_vals"][-1]+2.5],
                   cmap="viridis_r", vmin=-3.5, vmax=-0.3)
    X, Y = np.meshgrid(r2["ad_vals"], r2["phi_vals"])
    cs = ax.contour(X, Y, np.array(r2["grid_marinoan"]), levels=[0.001, 0.005, 0.01, 0.03, 0.05, 0.1, 0.2], colors="white", linewidths=1.0)
    ax.clabel(cs, fmt=lambda v: f"{v:g}", fontsize=7.5)
    cbar = fig.colorbar(im, ax=ax)
    cbar.set_label("log₁₀(pCO₂* [bar])")
    ax.set_xlabel("Tropical dust-belt albedo α_dust")
    ax.set_ylabel("Dust-belt half-width φ_dust [deg]")
    ax.set_title("A. Marinoan (635 Ma) R2 Tropical Dust Belt pCO₂* (C2)")

    ax = axes[1]
    r0_m = [r for r in e4["R0_grid"] if r["epoch"] == "Marinoan_635Ma"]
    for fnet, col, ls in [(-15.0, "#1f77b4", "--"), (-5.0, "#d62728", "-"), (5.0, "#2ca02c", "-.")]:
        sub = [r for r in r0_m if r["F_net"] == fnet]
        ax.semilogy([r["alpha0"] for r in sub], [r["C2_bar"] for r in sub], color=col, ls=ls, lw=1.8, marker="o", ms=3.5, label=f"R0 C2, F_net={fnet:+.0f}")
    sub0 = [r for r in r0_m if r["F_net"] == -5.0]
    ax.semilogy([r["alpha0"] for r in sub0], [r["C1_bar"] for r in sub0], color="#d62728", ls=":", lw=1.5, label="R0 C1 (annual), F_net=-5")
    # Overlay R1 phi=15
    r1_15 = [r for r in e4["R1_clean_seaglacier"] if r["phi_sub"] == 15.0]
    ax.semilogy([r["alpha_bare"] for r in r1_15], [r["pco2_C2_bar"] for r in r1_15], color="#9467bd", lw=1.8, marker="s", ms=4, label="R1 bare+snow (φ=15°, α_s=0.75)")
    ax.axhspan(0.01, 0.1, color="gold", alpha=0.14, label="Abbot+10 / proxy band (0.01–0.1 bar)")
    ax.set_xlabel("Uniform or tropical-belt albedo")
    ax.set_ylabel("Deglaciation threshold pCO₂* [bar]")
    ax.set_title("B. Uniform (R0) vs Two-Zone (R1) & Cloud Sensitivity")
    ax.set_ylim(1e-4, 1.5)
    ax.legend(fontsize=7.3, loc="lower right")
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig2_dust_albedo_regimes.png"))
    plt.close(fig)

    # Fig 3: R4 mid-latitude jump phase diagram + Dynamic melt-albedo runaway
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.4))
    ax = axes[0]
    r4 = e4["R4_midlat_phase"]
    L = np.array(r4["abs_lat_max"])
    im = ax.imshow(L, origin="lower", aspect="auto",
                   extent=[r4["a_mid_vals"][0]-0.025, r4["a_mid_vals"][-1]+0.025, r4["a_trop_vals"][0]-0.025, r4["a_trop_vals"][-1]+0.025],
                   cmap="coolwarm", vmin=0, vmax=35)
    cbar = fig.colorbar(im, ax=ax)
    cbar.set_label("Initiation latitude |φ*| [deg]")
    Xm, Ym = np.meshgrid(r4["a_mid_vals"], r4["a_trop_vals"])
    ax.contour(Xm, Ym, L, levels=[18.0], colors="black", linewidths=1.8, linestyles="--")
    for i, at in enumerate(r4["a_trop_vals"]):
        for j, am in enumerate(r4["a_mid_vals"]):
            val = r4["pco2_bar"][i][j]
            txt = f"{val*1e3:.1f}m" if val < 0.01 else f"{val:.2f}"
            ax.text(am, at, txt, ha="center", va="center", fontsize=6.1, color="black" if 10 < L[i, j] < 27 else "white")
    ax.set_xlabel("Mid-latitude (15–45°) aged/dusty albedo α_mid")
    ax.set_ylabel("Tropical ITCZ (<15°) fresh-snow albedo α_trop")
    ax.set_title("A. R4 Initiation Latitude & pCO₂* [bar] (de Vrese 2021)")

    ax = axes[1]
    for label, col in [("R0_a0.60", "#1f77b4"), ("R2_d0.30_phi15", "#d62728"), ("R4_t0.75_m0.35", "#2ca02c")]:
        tr = e4["melt_runaway_check"][label]["trace"]
        ax.plot([t["mult"] for t in tr], [t["T_glob"] for t in tr], "o-", color=col, lw=1.8, ms=4, label=f"{label} (C2={e4['melt_runaway_check'][label]['p_C2_fixed_bar']:.4g} bar)")
    ax.axvline(1.0, color="0.4", ls="--", lw=1.0, label="Fixed-surface C2 threshold")
    ax.axhline(273.15, color="0.6", ls=":", lw=1.0)
    ax.set_xlabel("pCO₂ / pCO₂*(C2, fixed surface)")
    ax.set_ylabel("Equilibrium global-mean T [K]")
    ax.set_title("B. Dynamic Melt-Albedo Runaway Verification")
    ax.legend(fontsize=7.6, loc="lower right")
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig3_midlat_orbital_runaway.png"))
    plt.close(fig)

    # Fig 4: Conditional bound-tightening ladder (Sturtian vs Marinoan) + Sobol indices
    fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.8))
    ax = axes[0]
    lad = e5["conditional_ladder"]
    tnames = list(dict.fromkeys([r["tier"] for r in lad]))
    y_pos = np.arange(len(tnames))
    for off, ep, col in [(-0.16, "Sturtian_661Ma", "#1f77b4"), (0.16, "Marinoan_635Ma", "#d62728")]:
        rows = [next(r for r in lad if r["tier"] == t and r["epoch"] == ep) for t in tnames]
        p50 = np.array([r["p50_bar"] for r in rows])
        p05 = np.array([r["p05_bar"] for r in rows])
        p95 = np.array([r["p95_bar"] for r in rows])
        ax.errorbar(p50, y_pos + off, xerr=[p50 - p05, p95 - p50], fmt="o", color=col, capsize=3, ms=4.5, lw=1.7, label=ep.replace("_", " "))
    ax.set_xscale("log")
    ax.set_yticks(y_pos)
    ax.set_yticklabels(tnames, fontsize=7.8)
    ax.invert_yaxis()
    ax.set_xlabel("Conditional pCO₂* [bar] (median & 5–95% interval)")
    ax.set_title("A. Sturtian vs Marinoan Constraint-Tightening Ladder")
    ax.legend(fontsize=8)
    ax.set_xlim(1e-4, 1.5)

    ax = axes[1]
    sob = e5["sobol_marinoan_512"]["indices"]
    sob_s = sorted(sob, key=lambda r: r["ST"], reverse=True)
    yp = np.arange(len(sob_s))
    ax.barh(yp - 0.18, [r["S1"] for r in sob_s], height=0.34, color="#1f77b4", label="First-order S₁")
    ax.barh(yp + 0.18, [r["ST"] for r in sob_s], height=0.34, color="#ff7f0e", label="Total-order S_T")
    for k, r in enumerate(sob_s):
        ax.plot(r["S1_ci95"], [k - 0.18, k - 0.18], "k-", lw=1.2)
        ax.plot(r["ST_ci95"], [k + 0.18, k + 0.18], "k-", lw=1.2)
    ax.set_yticks(yp)
    ax.set_yticklabels([r["param"] for r in sob_s], fontsize=8.5)
    ax.invert_yaxis()
    ax.set_xlabel("Sobol sensitivity index (Y = log₁₀ pCO₂*)")
    ax.set_title("B. Global Variance Decomposition (Marinoan, N=512)")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig4_sturtian_marinoan_bounds_sobol.png"))
    plt.close(fig)


def main() -> None:
    t_start = time.time()
    rt = CLIMALookup(LUT_PATH, zenith_interp="z", cold_extrap="power")
    rt_mu = CLIMALookup(LUT_PATH, zenith_interp="mu", cold_extrap="power")
    rt_clamp = CLIMALookup(LUT_PATH, zenith_interp="z", cold_extrap="clamp")
    bg = BG14Model()

    # Warm up Numba JIT
    _ = SnowballEBM(rt, EBMParams(S=S_REF94, n_lat=18, n_time=12)).solve(0.05, np.full(18, 0.60))

    e1 = exp1_verification_and_convergence(rt, rt_mu, rt_clamp)
    e2 = exp2_benchmarks(rt, bg)
    e3 = exp3_analytical_sensitivity(rt)
    e4 = exp4_regimes_and_physics(rt)
    e5 = exp5_sturtian_marinoan_and_sobol(rt)
    make_figures(e1, e2, e3, e4, e5)

    summary = {
        "metadata": {
            "S0_modern_Wm2": S0_MODERN,
            "S_sturtian_onset_717Ma": S_STURT_ON,
            "S_sturtian_end_661Ma": S_STURT_END,
            "S_marinoan_onset_651Ma": S_MARIN_ON,
            "S_marinoan_end_635Ma": S_MARIN_END,
            "defaults": {"D": D_BASE, "C_eff": C_BASE, "F_net": FNET_BASE, "ecc": ECC_MOD, "obl_deg": OBL_MOD, "peri_deg": PERI_MOD, "n_lat": 144, "n_time": 144},
            "runtime_s": time.time() - t_start,
        },
        "exp1_verification_and_convergence": e1,
        "exp2_benchmarks": e2,
        "exp3_analytical_sensitivity": e3,
        "exp4_regimes_and_physics": e4,
        "exp5_sturtian_marinoan_and_sobol": e5,
    }
    with open(os.path.join(HERE, "results_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print(f"DONE in {time.time() - t_start:.1f} s")


if __name__ == "__main__":
    main()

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

import concurrent.futures
import csv
import json
import math
import os
import time
from typing import Dict, List, Tuple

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

# Production defaults
D_BASE = 0.35
C_BASE = 1.5e7
FNET_BASE = -5.0      # Unadjusted constant-offset baseline (dlam=0; matches CAM3 only <=0.0128 bar)
F0_CAM3 = -1.0        # CAM3-recalibrated baseline offset at T <= T_ref_olr = 225 K
DLAM_CAM3 = 0.7819    # W m^-2 K^-1, feedback correction matching CAM3 Fig.1b/7b+CIA & 0.38 bar C1
TREF_OLR = 225.0      # K, hinge temperature below which saturated H2O bias is negligible
SCO2_CAM3 = 18.431    # W m^-2 dex^-1, capped log-CO2 cross-check (F0=-5, p_ref=0.0128, p_cap=0.38)
ECC_MOD = 0.0167
OBL_MOD = 23.44
PERI_MOD = 102.9
N_WORKERS = min(2, max(1, os.cpu_count() or 1))

# Worker-local LUT cache for multiprocessing
_WORKER_RT: CLIMALookup | None = None


def _init_worker(lut_path: str) -> None:
    global _WORKER_RT
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    _WORKER_RT = CLIMALookup(lut_path, zenith_interp="z", cold_extrap="power")
    # Warm up Numba JIT once per worker
    _ = SnowballEBM(_WORKER_RT, EBMParams(S=S_REF94, n_lat=18, n_time=12)).solve(0.05, np.full(18, 0.60))


def _eval_sobol_chunk(args: Tuple[np.ndarray, float, bool]) -> np.ndarray:
    pts, S_val, include_dlam = args
    rt = _WORKER_RT
    assert rt is not None
    out = np.empty(len(pts), dtype=float)
    for i, u_vec in enumerate(pts):
        if include_dlam:
            a_t, a_s, ph, fn, dl, D_, C_, ec_, ob_ = u_vec
        else:
            a_t, a_s, ph, fn, D_, C_, ec_, ob_ = u_vec
            dl = 0.0
        e = SnowballEBM(
            rt,
            EBMParams(
                S=S_val, D=float(D_), C_eff=float(C_), F_cld_lw=float(fn),
                dlam_olr=float(dl), T_ref_olr=TREF_OLR,
                ecc=float(ec_), obl_deg=float(ob_), peri_deg=90.0,
                n_lat=72, n_time=72, tol_K=2e-4,
            ),
        )
        aa = surface_albedo_profile(e.lat_deg, "R2", alpha_dust=float(a_t), alpha_snow=float(a_s), phi_dust=float(ph))
        r = find_threshold_pco2(e, aa, "C2", logp_lo=-4.0, logp_hi=1.0, xtol=2e-4)
        out[i] = math.log10(r["pco2_bar"])
    return out


def _eval_tier_task(args: Tuple[str, str, float, str, Dict, Dict, List[str], int, int]) -> Dict:
    name, epoch, S_val, regime, bounds_dict, fixed_dict, criteria, n_qmc, seed = args
    rt = _WORKER_RT
    assert rt is not None
    keys = list(bounds_dict.keys())
    lo = np.array([bounds_dict[k][0] for k in keys], dtype=float)
    hi = np.array([bounds_dict[k][1] for k in keys], dtype=float)
    sam = qmc.Sobol(d=len(keys), scramble=True, seed=seed)
    U = sam.random(n_qmc)
    vals = []
    n_cond = 0
    n_clo = n_chi = 0
    for i in range(n_qmc):
        p = dict(fixed_dict)
        for j, k in enumerate(keys):
            p[k] = float(lo[j] + U[i, j] * (hi[j] - lo[j]))
        crit = criteria[i % len(criteria)]
        e = SnowballEBM(
            rt,
            EBMParams(
                S=S_val, D=p.get("D", D_BASE), C_eff=p.get("C_eff", C_BASE),
                F_cld_lw=p.get("F_net", FNET_BASE),
                dlam_olr=p.get("dlam_olr", 0.0), T_ref_olr=TREF_OLR,
                ecc=p.get("ecc", ECC_MOD), obl_deg=p.get("obl_deg", OBL_MOD),
                peri_deg=p.get("peri_deg", PERI_MOD),
                elev_penalty_K=LAPSE_RATE * p.get("h_ice_km", 0.0) * 1000.0,
                n_lat=72, n_time=72, tol_K=2e-4,
            ),
        )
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
        r = find_threshold_pco2(e, aa, crit, logp_lo=-4.0, logp_hi=1.0, xtol=2e-4)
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

    # 1c. Numba vs pure-NumPy parity checks (baseline and recalibrated dlam+s_co2)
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
    ebm_nb2 = SnowballEBM(rt, EBMParams(S=S_REF94, D=D_BASE, F_cld_lw=F0_CAM3, dlam_olr=DLAM_CAM3, T_ref_olr=TREF_OLR, s_co2_slope=5.0, n_lat=72, n_time=72, scheme="cn", use_numba=True))
    ebm_py2 = SnowballEBM(rt, EBMParams(S=S_REF94, D=D_BASE, F_cld_lw=F0_CAM3, dlam_olr=DLAM_CAM3, T_ref_olr=TREF_OLR, s_co2_slope=5.0, n_lat=72, n_time=72, scheme="cn", use_numba=False))
    rn2 = ebm_nb2.solve(0.15, a_r2_72, return_history=True)
    rp2 = ebm_py2.solve(0.15, a_r2_72, return_history=True)
    out["numba_parity_recalibrated"] = {
        "max_abs_dT_K": float(np.max(np.abs(rn2["T_hist"] - rp2["T_hist"]))),
        "d_energy_residual_Wm2": float(abs(rn2["energy_residual"] - rp2["energy_residual"])),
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
    ref_u1 = conv_rows[-1]["R0_a60_C1_bar"]
    ref_u2 = conv_rows[-1]["R0_a60_C2_bar"]
    ref_d2 = conv_rows[-1]["R2_d30_C2_bar"]
    for row in conv_rows:
        row["rel_err_R0_C1_pct"] = 100.0 * abs(row["R0_a60_C1_bar"] - ref_u1) / ref_u1
        row["rel_err_R0_C2_pct"] = 100.0 * abs(row["R0_a60_C2_bar"] - ref_u2) / ref_u2
        row["rel_err_R2_C2_pct"] = 100.0 * abs(row["R2_d30_C2_bar"] - ref_d2) / ref_d2
    out["convergence_table"] = conv_rows
    save_csv(os.path.join(HERE, "table_convergence.csv"), conv_rows)

    # 1d-bis. Convergence check for CAM3-recalibrated model (F0=-1, dlam=0.7819)
    conv_cam3 = []
    for nlat, ntime, sch in [(72, 72, "be"), (144, 144, "be"), (288, 288, "be"), (288, 288, "cn")]:
        ebm = SnowballEBM(
            rt,
            EBMParams(S=S_MARIN_END, D=D_BASE, C_eff=C_BASE, F_cld_lw=F0_CAM3,
                      dlam_olr=DLAM_CAM3, T_ref_olr=TREF_OLR,
                      ecc=ECC_MOD, obl_deg=OBL_MOD, peri_deg=PERI_MOD,
                      n_lat=nlat, n_time=ntime, scheme=sch, tol_K=1e-4),
        )
        a_u = surface_albedo_profile(ebm.lat_deg, "R0", alpha0=0.60)
        a_d = surface_albedo_profile(ebm.lat_deg, "R2", alpha_dust=0.30, alpha_snow=0.75, phi_dust=15.0)
        ru1 = find_threshold_pco2(ebm, a_u, "C1")
        ru2 = find_threshold_pco2(ebm, a_u, "C2")
        rd2 = find_threshold_pco2(ebm, a_d, "C2")
        conv_cam3.append({
            "n_lat": nlat, "n_time": ntime, "scheme": sch,
            "R0_a60_C1_bar": ru1["pco2_bar"],
            "R0_a60_C2_bar": ru2["pco2_bar"],
            "R2_d30_C2_bar": rd2["pco2_bar"],
        })
    for row in conv_cam3:
        row["rel_err_R0_C1_pct"] = 100.0 * abs(row["R0_a60_C1_bar"] - conv_cam3[-1]["R0_a60_C1_bar"]) / conv_cam3[-1]["R0_a60_C1_bar"]
        row["rel_err_R0_C2_pct"] = 100.0 * abs(row["R0_a60_C2_bar"] - conv_cam3[-1]["R0_a60_C2_bar"]) / conv_cam3[-1]["R0_a60_C2_bar"]
        row["rel_err_R2_C2_pct"] = 100.0 * abs(row["R2_d30_C2_bar"] - conv_cam3[-1]["R2_d30_C2_bar"]) / conv_cam3[-1]["R2_d30_C2_bar"]
    out["convergence_cam3"] = conv_cam3

    # 1e. Numerical / structural modeling-choice checks
    base_ebm = SnowballEBM(rt, EBMParams(S=S_MARIN_END, D=D_BASE, C_eff=C_BASE, F_cld_lw=FNET_BASE, n_lat=144, n_time=144))
    a_d_base = surface_albedo_profile(base_ebm.lat_deg, "R2", alpha_dust=0.30, alpha_snow=0.75, phi_dust=15.0, dphi_smooth=2.0)
    r_base = find_threshold_pco2(base_ebm, a_d_base, "C2")
    a_u_base = surface_albedo_profile(base_ebm.lat_deg, "R0", alpha0=0.60)
    ru_base = find_threshold_pco2(base_ebm, a_u_base, "C2")
    dphi_sens = {}
    for dp in [0.5, 1.0, 2.0, 4.0]:
        adp = surface_albedo_profile(base_ebm.lat_deg, "R2", alpha_dust=0.30, alpha_snow=0.75, phi_dust=15.0, dphi_smooth=dp)
        dphi_sens[f"dphi_{dp}"] = find_threshold_pco2(base_ebm, adp, "C2")["pco2_bar"]
    ebm_mu = SnowballEBM(rt_mu, EBMParams(S=S_MARIN_END, D=D_BASE, C_eff=C_BASE, F_cld_lw=FNET_BASE, n_lat=144, n_time=144))
    ebm_cl = SnowballEBM(rt_clamp, EBMParams(S=S_MARIN_END, D=D_BASE, C_eff=C_BASE, F_cld_lw=FNET_BASE, n_lat=144, n_time=144))
    ebm_nocc = SnowballEBM(rt, EBMParams(S=S_MARIN_END, D=D_BASE, C_eff=C_BASE, F_cld_lw=FNET_BASE, scale_C_with_pco2=False, n_lat=144, n_time=144))
    ebm_t5 = SnowballEBM(rt, EBMParams(S=S_MARIN_END, D=D_BASE, C_eff=C_BASE, F_cld_lw=FNET_BASE, n_lat=144, n_time=144, tol_K=1e-5))
    out["numerical_checks"] = {
        "dphi_smooth_R2_bar": dphi_sens,
        "zenith_interp_z_vs_mu_R0_bar": [ru_base["pco2_bar"], find_threshold_pco2(ebm_mu, a_u_base, "C2")["pco2_bar"]],
        "zenith_interp_z_vs_mu_R2_bar": [r_base["pco2_bar"], find_threshold_pco2(ebm_mu, a_d_base, "C2")["pco2_bar"]],
        "cold_extrap_power_vs_clamp_R0_bar": [ru_base["pco2_bar"], find_threshold_pco2(ebm_cl, a_u_base, "C2")["pco2_bar"]],
        "scale_C_with_pco2_True_vs_False_R0_bar": [ru_base["pco2_bar"], find_threshold_pco2(ebm_nocc, a_u_base, "C2")["pco2_bar"]],
        "tol_1e-4_vs_1e-5_R0_bar": [ru_base["pco2_bar"], find_threshold_pco2(ebm_t5, a_u_base, "C2")["pco2_bar"]],
    }

    # 1f. Thermal inertia limits C_eff -> 0 ... inf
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
    print("[Exp 2] Literature GCM/RCM benchmarks, CAM3 recalibration, and RT diagnostics...")
    out: Dict = {}
    bench_rows = []

    # 2a. Hu et al. (2011) Kasting RCM (a_s=0.663, S=0.94 S0, F_net=0)
    ek = SnowballEBM(rt, EBMParams(S=S_REF94, D=0.40, C_eff=C_BASE, F_cld_lw=0.0, n_lat=144, n_time=144))
    a663 = surface_albedo_profile(ek.lat_deg, "R0", alpha0=0.663)
    rk1 = find_threshold_pco2(ek, a663, "C1")
    rk2 = find_threshold_pco2(ek, a663, "C2")
    bench_rows.append({
        "benchmark": "Hu2011_KastingRCM_eq", "model": "CLIMA-LUT (Fnet=0, dlam=0, C1)",
        "pco2_bar": rk1["pco2_bar"], "lit_ref_bar": 0.21, "note": "RH=1.0 vs RH=0.8 in Hu2011"
    })
    bench_rows.append({
        "benchmark": "Hu2011_KastingRCM_seas", "model": "CLIMA-LUT (Fnet=0, dlam=0, C2)",
        "pco2_bar": rk2["pco2_bar"], "lit_ref_bar": np.nan, "note": f"T_eq_ann={rk2['T_eq_ann']:.2f} K"
    })

    # 2b. Hu et al. (2011) CAM3 Fig. 1b (Ps=1 bar, no PB/CIA) AND Fig. 7b (Ps=1+pCO2, PB only) + CIA
    cam3_fig1b = [
        (1e-4, 224.3, 235.7, 252.6),
        (4e-4, 225.5, 236.9, 253.7),
        (1.6e-3, 227.1, 238.5, 254.8),
        (1.28e-2, 232.7, 244.6, 260.5),
        (0.10, 246.2, 256.5, 266.1),
        (0.20, 249.2, 259.4, 267.7),
    ]
    # Fig. 7b (VMR 1e-4, 4e-4, 1.6e-3, 1.28e-2, 0.1->pCO2=0.17 bar, 0.2->pCO2=0.38 bar; PB only)
    # Plus CIA estimate from Hu et al. (2011) p. 23 (~5.6 K at 0.38 bar, scaled ~2.8 K at 0.17 bar)
    cam3_fig7b = [
        (1e-4,   224.4, 235.5, 252.9, 0.0),
        (4e-4,   225.6, 236.8, 254.0, 0.0),
        (1.6e-3, 227.3, 238.5, 255.2, 0.0),
        (1.28e-2,234.4, 246.1, 261.9, 0.0),
        (0.17,   244.6, 255.1, 266.2, 2.8),
        (0.38,   257.2, 266.1, 270.9, 5.6),
    ]
    cal_models = [
        ("CLIMA_Fnet-15", rt, dict(F_cld_lw=-15.0, dlam_olr=0.0, s_co2_slope=0.0)),
        ("CLIMA_Fnet-10", rt, dict(F_cld_lw=-10.0, dlam_olr=0.0, s_co2_slope=0.0)),
        ("CLIMA_Fnet-5",  rt, dict(F_cld_lw=-5.0,  dlam_olr=0.0, s_co2_slope=0.0)),
        ("CLIMA_Fnet0",   rt, dict(F_cld_lw=0.0,   dlam_olr=0.0, s_co2_slope=0.0)),
        ("CLIMA_CAM3_dlam0.78", rt, dict(F_cld_lw=F0_CAM3, dlam_olr=DLAM_CAM3, T_ref_olr=TREF_OLR, s_co2_slope=0.0)),
        ("CLIMA_CAM3_sco218.4", rt, dict(F_cld_lw=-5.0, dlam_olr=0.0, s_co2_slope=SCO2_CAM3, p_ref_co2=0.0128, p_cap_co2=0.38)),
        ("BG14_Fnet+25",  bg, dict(F_cld_lw=25.0,  dlam_olr=0.0, s_co2_slope=0.0)),
        ("BG14_Fnet+35",  bg, dict(F_cld_lw=35.0,  dlam_olr=0.0, s_co2_slope=0.0)),
    ]
    cam3_comp = {}
    cam3_fig7b_comp = {}
    for label, rt_m, kw in cal_models:
        ec = SnowballEBM(rt_m, EBMParams(S=S_REF94, D=D_BASE, C_eff=C_BASE, n_lat=72, n_time=72, **kw))
        a60 = surface_albedo_profile(ec.lat_deg, "R0", alpha0=0.60)
        pts_out = []
        Tprev = None
        for pc, tg, te, tm in cam3_fig1b:
            r = ec.solve(pc, a60, T_init=Tprev)
            Tprev = r["T_ann_profile"]
            pts_out.append({
                "pco2_bar": pc, "T_glob_ebm": r["T_global"], "T_glob_cam3": tg,
                "dT_glob_K": r["T_global"] - tg,
                "T_eq_ebm": r["T_eq_ann"], "T_eq_cam3": te,
                "dT_eq_K": r["T_eq_ann"] - te,
                "T_mon_max_ebm": r["T_mon_max"], "T_jan_max_cam3": tm,
            })
        rmse_low = float(np.sqrt(np.mean([p["dT_glob_K"] ** 2 for p in pts_out[:4]])))
        rmse_all = float(np.sqrt(np.mean([p["dT_glob_K"] ** 2 for p in pts_out])))
        rmse_eq_low = float(np.sqrt(np.mean([p["dT_eq_K"] ** 2 for p in pts_out[:4]])))
        cam3_comp[label] = {
            "rmse_glob_low_K": rmse_low, "rmse_glob_all_K": rmse_all, "rmse_eq_low_K": rmse_eq_low,
            "dT_glob_0.1bar_K": pts_out[4]["dT_glob_K"], "dT_glob_0.2bar_K": pts_out[5]["dT_glob_K"],
            "dT_eq_0.1bar_K": pts_out[4]["dT_eq_K"], "dT_eq_0.2bar_K": pts_out[5]["dT_eq_K"],
            "points": pts_out,
        }

        # Fig 7b (PB) and Fig 7b + CIA
        if rt_m is rt:
            ec144 = SnowballEBM(rt_m, EBMParams(S=S_REF94, D=D_BASE, C_eff=C_BASE, n_lat=144, n_time=144, **kw))
            a60_144 = surface_albedo_profile(ec144.lat_deg, "R0", alpha0=0.60)
            pts7 = []
            Tprev = None
            for pc, tg, te, tm, cia in cam3_fig7b:
                r = ec144.solve(pc, a60_144, T_init=Tprev)
                Tprev = r["T_ann_profile"]
                pts7.append({
                    "pco2_bar": pc, "T_glob_ebm": r["T_global"], "T_glob_7b_PB": tg, "T_glob_7b_PBCIA": tg + cia,
                    "dT_glob_vs_PBCIA": r["T_global"] - (tg + cia),
                    "T_eq_ebm": r["T_eq_ann"], "T_eq_7b_PB": te, "T_eq_7b_PBCIA": te + cia,
                    "dT_eq_vs_PBCIA": r["T_eq_ann"] - (te + cia),
                })
            rc1 = find_threshold_pco2(ec144, a60_144, "C1")
            rc2 = find_threshold_pco2(ec144, a60_144, "C2")
            cam3_fig7b_comp[label] = {
                "rmse_glob_all6_vs_PBCIA_K": float(np.sqrt(np.mean([p["dT_glob_vs_PBCIA"] ** 2 for p in pts7]))),
                "rmse_eq_all6_vs_PBCIA_K": float(np.sqrt(np.mean([p["dT_eq_vs_PBCIA"] ** 2 for p in pts7]))),
                "C1_a60_bar": rc1["pco2_bar"], "C2_a60_bar": rc2["pco2_bar"],
                "ratio_C1_vs_CAM3_0.38": rc1["pco2_bar"] / 0.38,
                "points": pts7,
            }
    out["cam3_calibration"] = cam3_comp
    out["cam3_fig7b_pbcia"] = cam3_fig7b_comp

    # Add explicit CAM3 threshold comparisons to benchmark_summary CSV
    bench_rows.append({
        "benchmark": "Hu2011_CAM3_a0.60_const_Fnet-5", "model": "CLIMA-LUT (Fnet=-5, dlam=0, C1)",
        "pco2_bar": cam3_fig7b_comp["CLIMA_Fnet-5"]["C1_a60_bar"], "lit_ref_bar": 0.38,
        "note": f"3.0x low vs CAM3; +9.7/+22.8 K glob (+11.1/+25.6 K eq) vs Fig.1b @ 0.1/0.2 bar"
    })
    bench_rows.append({
        "benchmark": "Hu2011_CAM3_a0.60_recal_dlam", "model": f"CLIMA-LUT (F0={F0_CAM3:+.0f}, dlam={DLAM_CAM3:.2f}, C1)",
        "pco2_bar": cam3_fig7b_comp["CLIMA_CAM3_dlam0.78"]["C1_a60_bar"], "lit_ref_bar": 0.38,
        "note": f"Matches CAM3 0.38 bar; RMSE {cam3_comp['CLIMA_CAM3_dlam0.78']['rmse_glob_low_K']:.2f} K (<=12.8k), {cam3_fig7b_comp['CLIMA_CAM3_dlam0.78']['rmse_glob_all6_vs_PBCIA_K']:.2f} K (Fig.7b+CIA all 6 pts)"
    })
    bench_rows.append({
        "benchmark": "Hu2011_CAM3_a0.60_recal_sco2", "model": f"CLIMA-LUT (F0=-5, sCO2={SCO2_CAM3:.1f} cap 0.38, C1)",
        "pco2_bar": cam3_fig7b_comp["CLIMA_CAM3_sco218.4"]["C1_a60_bar"], "lit_ref_bar": 0.38,
        "note": f"CO2-offset cross-check (RMSE {cam3_fig7b_comp['CLIMA_CAM3_sco218.4']['rmse_glob_all6_vs_PBCIA_K']:.2f} K Fig.7b+CIA; non-monotone at alpha>=0.70)"
    })

    # 2c. 6-GCM & radiative-calibration spread at a=0.60, S=0.94 S0
    gcm_spread = []
    spread_specs = [
        ("const_FOAM_outlier_like", -20.0, 0.0, 0.0),
        ("const_Lean_GCM", -15.0, 0.0, 0.0),
        ("const_CAM3_low", -10.0, 0.0, 0.0),
        ("const_Fnet-5_orig", -5.0, 0.0, 0.0),
        ("const_Saturated_CLIMA", 0.0, 0.0, 0.0),
        ("const_Warm_LMDz_like", 5.0, 0.0, 0.0),
        ("const_Extreme_LWCF", 10.0, 0.0, 0.0),
        ("CAM3_dlam0.78_F0-15_FOAMlike", -15.0, DLAM_CAM3, 0.0),
        ("CAM3_dlam0.78_F0-6_cold", -6.0, DLAM_CAM3, 0.0),
        ("CAM3_dlam0.78_F0-1_central", F0_CAM3, DLAM_CAM3, 0.0),
        ("CAM3_dlam0.78_F0+4_warm", 4.0, DLAM_CAM3, 0.0),
        ("CAM3_dlam0.78_F0+10_LMDzlike", 10.0, DLAM_CAM3, 0.0),
        ("CAM3_sco2_18.4_cap0.38", -5.0, 0.0, SCO2_CAM3),
    ]
    for name, fnet, dlam, sco2 in spread_specs:
        eg = SnowballEBM(rt, EBMParams(S=S_REF94, D=D_BASE, C_eff=C_BASE, F_cld_lw=fnet,
                                       dlam_olr=dlam, T_ref_olr=TREF_OLR, s_co2_slope=sco2,
                                       p_ref_co2=0.0128, p_cap_co2=0.38, n_lat=144, n_time=144))
        a60 = surface_albedo_profile(eg.lat_deg, "R0", alpha0=0.60)
        rc1 = find_threshold_pco2(eg, a60, "C1")
        rc2 = find_threshold_pco2(eg, a60, "C2")
        rc3 = find_threshold_pco2(eg, a60, "C3")
        gcm_spread.append({
            "case": name, "F0_Wm2": fnet, "dlam_olr": dlam, "s_co2_slope": sco2,
            "C1_bar": rc1["pco2_bar"], "C2_bar": rc2["pco2_bar"], "C3_bar": rc3["pco2_bar"],
            "C1_over_C2": rc1["pco2_bar"] / rc2["pco2_bar"],
            "C1_over_C3": rc1["pco2_bar"] / rc3["pco2_bar"],
            "T_eq_ann_at_C2": rc2["T_eq_ann"],
            "co2_cond_C1": rc1["co2_condenses"], "co2_cond_C2": rc2["co2_condenses"],
        })
        if name in ("const_FOAM_outlier_like", "const_CAM3_low", "const_Fnet-5_orig", "const_Saturated_CLIMA",
                    "CAM3_dlam0.78_F0-6_cold", "CAM3_dlam0.78_F0-1_central", "CAM3_dlam0.78_F0+4_warm"):
            bench_rows.append({
                "benchmark": f"6GCM_{name}", "model": f"CLIMA-LUT (a=0.60, F0={fnet:+.0f}, dlam={dlam:.2f}, C2)",
                "pco2_bar": rc2["pco2_bar"], "lit_ref_bar": np.nan, "note": f"C1={rc1['pco2_bar']:.4f} bar"
            })
    out["gcm_spread_a60"] = gcm_spread

    # 2d. Pierrehumbert (2004, 2005) FOAM (a=0.664)
    ef = SnowballEBM(rt, EBMParams(S=S_REF94, D=D_BASE, C_eff=C_BASE, F_cld_lw=-20.0, n_lat=144, n_time=144))
    rf_02 = ef.solve(0.20, surface_albedo_profile(ef.lat_deg, "R0", alpha0=0.664))
    rf_c1 = find_threshold_pco2(ef, surface_albedo_profile(ef.lat_deg, "R0", alpha0=0.664), "C1")
    ef_cam = SnowballEBM(rt, EBMParams(S=S_REF94, D=D_BASE, C_eff=C_BASE, F_cld_lw=-15.0, dlam_olr=DLAM_CAM3, T_ref_olr=TREF_OLR, n_lat=144, n_time=144))
    rf_02_cam = ef_cam.solve(0.20, surface_albedo_profile(ef_cam.lat_deg, "R0", alpha0=0.664))
    out["foam_p05"] = {
        "T_eq_ann_at_0.2bar": rf_02["T_eq_ann"], "deficit_K_below_273": T_MELT - rf_02["T_eq_ann"],
        "pco2_C1_bar": rf_c1["pco2_bar"], "lit_deficit_K": 30.0,
        "recal_F0-15_T_eq_at_0.2bar": rf_02_cam["T_eq_ann"],
        "recal_F0-15_deficit_K": T_MELT - rf_02_cam["T_eq_ann"],
    }
    bench_rows.append({"benchmark": "Pierrehumbert2005_FOAM", "model": "CLIMA-LUT (a=0.664, Fnet=-20, dlam=0, C1)", "pco2_bar": rf_c1["pco2_bar"], "lit_ref_bar": 0.2, "note": f"At 0.2 bar: {T_MELT-rf_02['T_eq_ann']:.1f} K below melt (recal F0=-15: {T_MELT-rf_02_cam['T_eq_ann']:.1f} K; lit ~30 K)"})

    # 2e. Wu, Liu & Zhao (2021) criteria ratio check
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

    # 2f. Wu & Liu (2024) orbital envelope (dlam=0 baseline and CAM3-recalibrated check)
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
    # Also bracket orbital min/max under CAM3 recalibration
    eo_min = SnowballEBM(rt, EBMParams(S=S_REF94, D=D_BASE, C_eff=C_BASE, F_cld_lw=F0_CAM3, dlam_olr=DLAM_CAM3, T_ref_olr=TREF_OLR, ecc=0.06, obl_deg=24.5, peri_deg=90.0, n_lat=144, n_time=144))
    eo_max = SnowballEBM(rt, EBMParams(S=S_REF94, D=D_BASE, C_eff=C_BASE, F_cld_lw=F0_CAM3, dlam_olr=DLAM_CAM3, T_ref_olr=TREF_OLR, ecc=0.0, obl_deg=22.0, peri_deg=0.0, n_lat=144, n_time=144))
    p_orb_cam_lo = find_threshold_pco2(eo_min, np.full(144, 0.60), "C2")["pco2_bar"]
    p_orb_cam_hi = find_threshold_pco2(eo_max, np.full(144, 0.60), "C2")["pco2_bar"]
    out["wu2024_orbital_cam3_bracket"] = {"min_bar": p_orb_cam_lo, "max_bar": p_orb_cam_hi, "ratio_max_over_min": p_orb_cam_hi / p_orb_cam_lo}
    bench_rows.append({"benchmark": "WuLiu2024_orbital_dlam0", "model": "CLIMA-LUT (a=0.60, Fnet=-5, dlam=0, C2)", "pco2_bar": float(np.median(p_orb)), "lit_ref_bar": 0.08, "note": f"range [{min(p_orb):.4f}, {max(p_orb):.4f}] bar (CAM3-recal a=0.60: [{p_orb_cam_lo:.3f}, {p_orb_cam_hi:.3f}], ratio {p_orb_cam_hi/p_orb_cam_lo:.2f}x)"})

    # 2g. Yan et al. (2025) Pt 2 distributed dust ratio WITHOUT vs WITH continental ice-sheet lapse-rate penalty
    yan_rows = []
    for tag, f0_y, dl_y in [("dlam0", FNET_BASE, 0.0), ("CAM3_dlam0.78", F0_CAM3, DLAM_CAM3)]:
        for h_km in [0.0, 1.0, 2.0, 3.0]:
            dT = LAPSE_RATE * h_km * 1000.0
            ey = SnowballEBM(rt, EBMParams(S=S_REF94, D=D_BASE, C_eff=C_BASE, F_cld_lw=f0_y, dlam_olr=dl_y, T_ref_olr=TREF_OLR, elev_penalty_K=dT, n_lat=144, n_time=144))
            a_clean = surface_albedo_profile(ey.lat_deg, "R0", alpha0=0.70)
            a_dust = surface_albedo_profile(ey.lat_deg, "R3", alpha_base=0.70, da_global=0.06, match_global_mean=True, lat_center=22.0, lat_sigma=14.0)
            rc = find_threshold_pco2(ey, a_clean, "C2")
            rd = find_threshold_pco2(ey, a_dust, "C2")
            yan_rows.append({
                "calibration": tag, "h_ice_km": h_km, "dT_elev_K": dT,
                "clean_bar": rc["pco2_bar"], "dusty_bar": rd["pco2_bar"],
                "ratio_clean_over_dusty": rc["pco2_bar"] / rd["pco2_bar"],
                "clean_cond": rc["co2_condenses"], "dusty_cond": rd["co2_condenses"],
                "clean_status": rc["status"],
            })
    for a_b in [0.65, 0.70, 0.75]:
        for h_km in [0.0, 2.0]:
            ey = SnowballEBM(rt, EBMParams(S=S_REF94, D=D_BASE, C_eff=C_BASE, F_cld_lw=FNET_BASE, elev_penalty_K=LAPSE_RATE * h_km * 1000.0, n_lat=144, n_time=144))
            ac = surface_albedo_profile(ey.lat_deg, "R0", alpha0=a_b)
            ad = surface_albedo_profile(ey.lat_deg, "R3", alpha_base=a_b, da_global=0.0, da_peak=0.25, lat_center=22.0, lat_sigma=14.0)
            rc = find_threshold_pco2(ey, ac, "C2")
            rd = find_threshold_pco2(ey, ad, "C2")
            yan_rows.append({
                "calibration": "dlam0", "h_ice_km": h_km, "dT_elev_K": LAPSE_RATE * h_km * 1000.0, "alpha_base": a_b, "mode": "peak0.25",
                "clean_bar": rc["pco2_bar"], "dusty_bar": rd["pco2_bar"],
                "ratio_clean_over_dusty": rc["pco2_bar"] / rd["pco2_bar"],
                "clean_cond": rc["co2_condenses"], "dusty_cond": rd["co2_condenses"],
                "clean_status": rc["status"],
            })
    out["yan2025_ratio"] = yan_rows

    # 2h. Minsky et al. (2026) PCM LBL point check
    olr_m = float(rt.olr_and_deriv(0.009138, np.array([288.0]))[0][0])
    palb_req = 1.0 - olr_m / (1279.0 / 4.0)
    palb_lut_28 = float(rt.palb(0.009138, np.array([288.0]), np.array([0.5]), np.array([0.28]))[0])
    out["minsky2026_check"] = {"OLR_Wm2": olr_m, "implied_palb": palb_req, "lut_palb_at_a028_z60": palb_lut_28, "diff": abs(palb_req - palb_lut_28)}

    # 2i. Structural RT comparison: CLIMA-LUT (dlam=0 and CAM3 dlam=0.78) vs BG14+KC18
    rt_comp = []
    for alpha in [0.40, 0.50, 0.60, 0.663, 0.75]:
        e_cl = SnowballEBM(rt, EBMParams(S=S_REF94, D=D_BASE, C_eff=C_BASE, F_cld_lw=-5.0, n_lat=144, n_time=144))
        e_cl_cam = SnowballEBM(rt, EBMParams(S=S_REF94, D=D_BASE, C_eff=C_BASE, F_cld_lw=F0_CAM3, dlam_olr=DLAM_CAM3, T_ref_olr=TREF_OLR, n_lat=144, n_time=144))
        e_bg14 = SnowballEBM(bg, EBMParams(S=S_REF94, D=D_BASE, C_eff=C_BASE, F_cld_lw=14.0, n_lat=144, n_time=144))
        e_bg25 = SnowballEBM(bg, EBMParams(S=S_REF94, D=D_BASE, C_eff=C_BASE, F_cld_lw=25.0, n_lat=144, n_time=144))
        aa = surface_albedo_profile(e_cl.lat_deg, "R0", alpha0=alpha)
        rcl = find_threshold_pco2(e_cl, aa, "C2")
        rcl_c = find_threshold_pco2(e_cl_cam, aa, "C2")
        rbg14 = find_threshold_pco2(e_bg14, aa, "C2", logp_hi=1.5)
        rbg25 = find_threshold_pco2(e_bg25, aa, "C2", logp_hi=1.5)
        rt_comp.append({
            "alpha0": alpha,
            "CLIMA_Fnet-5_bar": rcl["pco2_bar"], "CLIMA_status": rcl["status"],
            "CLIMA_CAM3_dlam0.78_bar": rcl_c["pco2_bar"], "CLIMA_CAM3_status": rcl_c["status"],
            "BG14_Fnet+14_bar": rbg14["pco2_bar"], "BG14_14_status": rbg14["status"],
            "BG14_Fnet+25_bar": rbg25["pco2_bar"], "BG14_25_status": rbg25["status"],
            "ratio_BG25_over_CLIMA": rbg25["pco2_bar"] / rcl["pco2_bar"],
            "ratio_BG25_over_CLIMA_CAM3": rbg25["pco2_bar"] / rcl_c["pco2_bar"],
        })
    out["structural_rt_comp"] = rt_comp

    # 2j. Chaverot et al. (2024) required forcing beyond 14 W m^-2 clouds
    ech = SnowballEBM(bg, EBMParams(S=S0_MODERN, D=0.5394, C_eff=C_BASE, F_cld_lw=14.0, obl_deg=0.0, ecc=0.0, n_lat=72, n_time=1, annual_mean_only=True))
    a_ch = surface_albedo_profile(ech.lat_deg, "R0", alpha0=0.60)
    def ch_res(df):
        e_tmp = SnowballEBM(bg, EBMParams(S=S0_MODERN, D=0.5394, C_eff=C_BASE, F_cld_lw=14.0 + df, obl_deg=0.0, ecc=0.0, n_lat=72, n_time=1, annual_mean_only=True))
        return e_tmp.solve(4e-4, a_ch)["T_ann_max"] - T_MELT
    df_ch = brentq(ch_res, 0.0, 200.0)
    out["chaverot2024_check"] = {"extra_forcing_Wm2_at_a060_S0": df_ch, "lit_reported_Wm2": 90.0}

    # 2k. CLIMA-LUT feedback diagnostic (explaining why RH=1 causes the high-CO2 warm bias)
    #     and monotonicity test comparing dlam_olr vs CO2-only offset s_co2_slope
    Q0 = S_REF94 / 4.0
    fb_diag = []
    for p in [4e-4, 1.28e-2, 0.10, 0.20, 0.38]:
        T1, T2 = 250.0, 270.0
        o1 = float(rt.olr_and_deriv(p, np.array([T1]))[0][0])
        o2 = float(rt.olr_and_deriv(p, np.array([T2]))[0][0])
        a1 = float(rt.palb(p, np.array([T1]), np.array([0.5]), np.array([0.60]))[0])
        a2 = float(rt.palb(p, np.array([T2]), np.array([0.5]), np.array([0.60]))[0])
        dolr_dT = (o2 - o1) / (T2 - T1)
        dasr_dT = Q0 * (a1 - a2) / (T2 - T1)
        fb_diag.append({
            "pco2_bar": p, "dOLR_dT_Wm2K": dolr_dT, "dASR_dT_H2ONIR_Wm2K": dasr_dT,
            "net_lambda_raw_Wm2K": dolr_dT - dasr_dT,
            "net_lambda_recal_Wm2K": dolr_dT - dasr_dT + DLAM_CAM3,
        })
    mono_diag = []
    for mode, kw in [
        ("dlam0.78_Tref225", dict(F_cld_lw=F0_CAM3, dlam_olr=DLAM_CAM3, T_ref_olr=TREF_OLR, s_co2_slope=0.0)),
        ("sco2_18.4_uncapped", dict(F_cld_lw=-5.0, dlam_olr=0.0, s_co2_slope=SCO2_CAM3, p_ref_co2=0.0128, p_cap_co2=10.0)),
        ("sco2_18.4_cap0.38", dict(F_cld_lw=-5.0, dlam_olr=0.0, s_co2_slope=SCO2_CAM3, p_ref_co2=0.0128, p_cap_co2=0.38)),
    ]:
        e_m = SnowballEBM(rt, EBMParams(S=S_MARIN_END, D=D_BASE, C_eff=C_BASE, n_lat=72, n_time=72, **kw))
        for a0 in [0.60, 0.70, 0.75]:
            ps_chk = [0.01, 0.05, 0.10, 0.20, 0.38, 0.70, 1.0, 2.0, 5.0]
            tms = [e_m.solve(p, np.full(72, a0))["T_max"] for p in ps_chk]
            diffs = np.diff(tms)
            mono_diag.append({
                "mode": mode, "alpha0": a0, "min_dT_max_K": float(diffs.min()),
                "monotone": bool(diffs.min() > 0.0), "T_max_at_0.38": tms[4], "T_max_at_5.0": tms[-1],
            })
    out["clima_feedback_and_monotonicity"] = {"feedback_vs_pco2": fb_diag, "monotonicity_check": mono_diag}

    out["benchmark_summary"] = bench_rows
    save_csv(os.path.join(HERE, "table_benchmarks.csv"), bench_rows)
    return out


def exp3_analytical_sensitivity(rt: CLIMALookup) -> Dict:
    print("[Exp 3] Exact analytical sensitivity vs 1D EBM finite differences...")
    out: Dict = {}
    cases = [
        ("0D_a0.60", True, "R0", {"alpha0": 0.60}, FNET_BASE, 0.0),
        ("1D_R0_a0.60", False, "R0", {"alpha0": 0.60}, FNET_BASE, 0.0),
        ("1D_R2_d0.30_phi15", False, "R2", {"alpha_dust": 0.30, "alpha_snow": 0.75, "phi_dust": 15.0}, FNET_BASE, 0.0),
        ("1D_R2_d0.45_phi15", False, "R2", {"alpha_dust": 0.45, "alpha_snow": 0.75, "phi_dust": 15.0}, FNET_BASE, 0.0),
        ("1D_R0_a0.60_CAM3", False, "R0", {"alpha0": 0.60}, F0_CAM3, DLAM_CAM3),
        ("1D_R2_d0.30_phi15_CAM3", False, "R2", {"alpha_dust": 0.30, "alpha_snow": 0.75, "phi_dust": 15.0}, F0_CAM3, DLAM_CAM3),
    ]
    for label, use_0d, regime, kw, f0_v, dl_v in cases:
        S_val = S_MARIN_END
        if use_0d:
            Q_eff = S_val / 4.0
            mu_eff = 0.5
            a_eff = kw["alpha0"]
            def g0(lp):
                p = 10.0 ** lp
                alb = float(rt.palb(p, np.array([T_MELT]), np.array([mu_eff]), np.array([a_eff]))[0])
                olr = float(rt.olr_and_deriv(p, np.array([T_MELT]))[0][0])
                return Q_eff * (1.0 - alb) - olr + f0_v
            lp0 = brentq(g0, -4.0, 0.7, xtol=1e-9)
            p0 = 10.0 ** lp0
            dp = 1e-4
            d_olr_dlp = (float(rt.olr_and_deriv(10**(lp0+dp), np.array([T_MELT]))[0][0]) - float(rt.olr_and_deriv(10**(lp0-dp), np.array([T_MELT]))[0][0])) / (2*dp*math.log(10))
            d_alb_dlp = (float(rt.palb(10**(lp0+dp), np.array([T_MELT]), np.array([mu_eff]), np.array([a_eff]))[0]) - float(rt.palb(10**(lp0-dp), np.array([T_MELT]), np.array([mu_eff]), np.array([a_eff]))[0])) / (2*dp*math.log(10))
            beta_co2 = -d_olr_dlp - Q_eff * d_alb_dlp
            da = 1e-4
            d_alb_da = (float(rt.palb(p0, np.array([T_MELT]), np.array([mu_eff]), np.array([a_eff+da]))[0]) - float(rt.palb(p0, np.array([T_MELT]), np.array([mu_eff]), np.array([a_eff-da]))[0])) / (2*da)
            palb0 = float(rt.palb(p0, np.array([T_MELT]), np.array([mu_eff]), np.array([a_eff]))[0])
            an_da = Q_eff * d_alb_da / beta_co2
            an_dF = -1.0 / beta_co2
            an_dS = -Q_eff * (1.0 - palb0) / beta_co2
            def solve_0d(S_, a_, F_):
                return math.log(10) * brentq(lambda lp: (S_/4)*(1-float(rt.palb(10**lp, np.array([T_MELT]), np.array([mu_eff]), np.array([a_]))[0])) - float(rt.olr_and_deriv(10**lp, np.array([T_MELT]))[0][0]) + F_, -4.0, 0.7, xtol=1e-9)
            fd_da = (solve_0d(S_val, a_eff+0.005, f0_v) - solve_0d(S_val, a_eff-0.005, f0_v)) / 0.01
            fd_dF = (solve_0d(S_val, a_eff, f0_v+0.5) - solve_0d(S_val, a_eff, f0_v-0.5)) / 1.0
            fd_dS = (solve_0d(S_val*1.005, a_eff, f0_v) - solve_0d(S_val*0.995, a_eff, f0_v)) / (math.log(1.005/0.995))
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
            ebm = SnowballEBM(rt, EBMParams(S=S_val, D=D_BASE, C_eff=C_BASE, F_cld_lw=f0_v, dlam_olr=dl_v, T_ref_olr=TREF_OLR, n_lat=144, n_time=144))
            a0 = surface_albedo_profile(ebm.lat_deg, regime, **kw)
            r0 = find_threshold_pco2(ebm, a0, "C2", xtol=1e-5)
            p0 = r0["pco2_bar"]
            lp0 = math.log10(p0)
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

            def fd_run(S_, a_arr, F_):
                e = SnowballEBM(rt, EBMParams(S=S_, D=D_BASE, C_eff=C_BASE, F_cld_lw=F_, dlam_olr=dl_v, T_ref_olr=TREF_OLR, n_lat=144, n_time=144))
                return math.log(find_threshold_pco2(e, a_arr, "C2", xtol=1e-5)["pco2_bar"])
            fd_da_glob = (fd_run(S_val, np.clip(a0 + 0.01, 0.2, 1.0), f0_v) - fd_run(S_val, np.clip(a0 - 0.01, 0.2, 1.0), f0_v)) / 0.02
            fd_dF = (fd_run(S_val, a0, f0_v + 1.0) - fd_run(S_val, a0, f0_v - 1.0)) / 2.0
            fd_dS = (fd_run(S_val * 1.01, a0, f0_v) - fd_run(S_val * 0.99, a0, f0_v)) / math.log(1.01 / 0.99)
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

    # 4a. R0 uniform sweep (dlam=0 across F_net=-15,-5,+5 AND CAM3-recalibrated F0=-1, dlam=0.7819)
    r0_rows = []
    for alpha in np.linspace(0.35, 0.80, 10):
        for tag, fnet, dl in [("dlam0_F-15", -15.0, 0.0), ("dlam0_F-5", -5.0, 0.0), ("dlam0_F+5", 5.0, 0.0), ("CAM3_dlam0.78", F0_CAM3, DLAM_CAM3)]:
            for ep, S_val in [("Sturtian_661Ma", S_STURT_END), ("Marinoan_635Ma", S_MARIN_END)]:
                e = SnowballEBM(rt, EBMParams(S=S_val, D=D_BASE, C_eff=C_BASE, F_cld_lw=fnet, dlam_olr=dl, T_ref_olr=TREF_OLR, n_lat=144, n_time=144))
                aa = surface_albedo_profile(e.lat_deg, "R0", alpha0=float(alpha))
                r1 = find_threshold_pco2(e, aa, "C1")
                r2 = find_threshold_pco2(e, aa, "C2")
                r0_rows.append({
                    "regime": "R0", "calibration": tag, "epoch": ep, "alpha0": round(float(alpha), 3),
                    "F_net": fnet, "dlam_olr": dl,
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
            ec = SnowballEBM(rt, EBMParams(S=S_MARIN_END, D=D_BASE, C_eff=C_BASE, F_cld_lw=F0_CAM3, dlam_olr=DLAM_CAM3, T_ref_olr=TREF_OLR, n_lat=144, n_time=144))
            aa = surface_albedo_profile(e.lat_deg, "R1", alpha_bare=ab, alpha_snow=0.75, phi_sub=phi_s)
            rr = find_threshold_pco2(e, aa, "C2")
            rrc = find_threshold_pco2(ec, aa, "C2")
            r1_rows.append({
                "phi_sub": phi_s, "alpha_bare": ab,
                "pco2_C2_bar": rr["pco2_bar"], "status": rr["status"], "lat_max": rr["lat_max"], "co2_cond": rr["co2_condenses"],
                "pco2_C2_CAM3_bar": rrc["pco2_bar"], "status_CAM3": rrc["status"], "co2_cond_CAM3": rrc["co2_condenses"],
            })
    out["R1_clean_seaglacier"] = r1_rows

    # 4c. R2 Abbot & Pierrehumbert (2010) tropical dust belt 2D grid (Marinoan & Sturtian; dlam=0 and CAM3)
    phi_vals = [5.0, 10.0, 15.0, 20.0, 25.0]
    ad_vals = [0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55]
    r2_grid_m = np.zeros((len(phi_vals), len(ad_vals)))
    r2_grid_s = np.zeros((len(phi_vals), len(ad_vals)))
    r2_grid_m_cam = np.zeros((len(phi_vals), len(ad_vals)))
    r2_rows = []
    em = SnowballEBM(rt, EBMParams(S=S_MARIN_END, D=D_BASE, C_eff=C_BASE, F_cld_lw=FNET_BASE, n_lat=144, n_time=144))
    es = SnowballEBM(rt, EBMParams(S=S_STURT_END, D=D_BASE, C_eff=C_BASE, F_cld_lw=FNET_BASE, n_lat=144, n_time=144))
    em_c = SnowballEBM(rt, EBMParams(S=S_MARIN_END, D=D_BASE, C_eff=C_BASE, F_cld_lw=F0_CAM3, dlam_olr=DLAM_CAM3, T_ref_olr=TREF_OLR, n_lat=144, n_time=144))
    es_c = SnowballEBM(rt, EBMParams(S=S_STURT_END, D=D_BASE, C_eff=C_BASE, F_cld_lw=F0_CAM3, dlam_olr=DLAM_CAM3, T_ref_olr=TREF_OLR, n_lat=144, n_time=144))
    for i, pd in enumerate(phi_vals):
        for j, ad in enumerate(ad_vals):
            aa = surface_albedo_profile(em.lat_deg, "R2", alpha_dust=ad, alpha_snow=0.75, phi_dust=pd)
            rm = find_threshold_pco2(em, aa, "C2")
            rs = find_threshold_pco2(es, aa, "C2")
            rmc = find_threshold_pco2(em_c, aa, "C2")
            rsc = find_threshold_pco2(es_c, aa, "C2")
            r2_grid_m[i, j] = rm["pco2_bar"]
            r2_grid_s[i, j] = rs["pco2_bar"]
            r2_grid_m_cam[i, j] = rmc["pco2_bar"]
            r2_rows.append({
                "phi_dust": pd, "alpha_dust": ad,
                "Marinoan_C2_bar": rm["pco2_bar"], "Marinoan_status": rm["status"], "Marinoan_lat": rm["lat_max"],
                "Sturtian_C2_bar": rs["pco2_bar"], "Sturtian_status": rs["status"],
                "ratio_St_over_Ma": rs["pco2_bar"] / rm["pco2_bar"],
                "co2_cond_Ma": rm["co2_condenses"],
                "Marinoan_C2_CAM3_bar": rmc["pco2_bar"], "Sturtian_C2_CAM3_bar": rsc["pco2_bar"],
                "ratio_CAM3_over_dlam0": rmc["pco2_bar"] / rm["pco2_bar"],
                "co2_cond_Ma_CAM3": rmc["co2_condenses"],
            })
    out["R2_dust_belt"] = {
        "phi_vals": phi_vals, "ad_vals": ad_vals,
        "grid_marinoan": r2_grid_m.tolist(), "grid_sturtian": r2_grid_s.tolist(),
        "grid_marinoan_cam3": r2_grid_m_cam.tolist(), "rows": r2_rows,
    }
    save_csv(os.path.join(HERE, "table_regimes_r0_r2.csv"), r2_rows)

    # 4d. Conceptual mass-balance coupling of Yan (2025) Pt 1 dust emissions -> sea-glacier belt
    flux_rows = []
    for em_tg in [494.0, 1000.0, 2000.0, 3051.0]:
        for tau_yr in [1e3, 3e3, 1e4, 3e4, 1e5]:
            ad, chi = dust_belt_albedo_from_flux(em_tg, tau_yr, phi_dust_deg=15.0, alpha_bare=0.58, alpha_dust_inf=0.22, chi_star_kg_m2=0.05, retention_frac=0.30)
            aa = surface_albedo_profile(em.lat_deg, "R2", alpha_dust=ad, alpha_snow=0.75, phi_dust=15.0)
            rr = find_threshold_pco2(em, aa, "C2")
            rrc = find_threshold_pco2(em_c, aa, "C2")
            flux_rows.append({"emission_Tg_yr": em_tg, "tau_sg_yr": tau_yr, "chi_d_kg_m2": chi, "alpha_dust": ad,
                              "pco2_C2_bar": rr["pco2_bar"], "pco2_C2_CAM3_bar": rrc["pco2_bar"], "status": rr["status"]})
    out["yan2025_seaglacier_coupling"] = flux_rows

    # 4e. R4 mid-latitude snowfall-albedo asymmetry (de Vrese et al. 2021) phase diagram (dlam=0 and CAM3)
    at_vals = [0.60, 0.65, 0.70, 0.75, 0.80]
    am_vals = [0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65]
    r4_p = np.zeros((len(at_vals), len(am_vals)))
    r4_lat = np.zeros((len(at_vals), len(am_vals)))
    r4_p_cam = np.zeros((len(at_vals), len(am_vals)))
    r4_lat_cam = np.zeros((len(at_vals), len(am_vals)))
    for i, at in enumerate(at_vals):
        for j, am in enumerate(am_vals):
            aa = surface_albedo_profile(em.lat_deg, "R4", alpha_trop=at, alpha_mid=am, alpha_pole=0.78, phi_lo=15.0, phi_hi=45.0)
            rr = find_threshold_pco2(em, aa, "C2")
            rrc = find_threshold_pco2(em_c, aa, "C2")
            r4_p[i, j] = rr["pco2_bar"]
            r4_lat[i, j] = abs(rr["lat_max"])
            r4_p_cam[i, j] = rrc["pco2_bar"]
            r4_lat_cam[i, j] = abs(rrc["lat_max"])
    out["R4_midlat_phase"] = {"a_trop_vals": at_vals, "a_mid_vals": am_vals, "pco2_bar": r4_p.tolist(), "abs_lat_max": r4_lat.tolist()}
    out["R4_midlat_phase_cam3"] = {"a_trop_vals": at_vals, "a_mid_vals": am_vals, "pco2_bar": r4_p_cam.tolist(), "abs_lat_max": r4_lat_cam.tolist()}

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

    # 4g. Dynamic melt-albedo runaway check (dlam=0 and CAM3 dlam=0.7819)
    def _run_runaway_traces(f0_r: float, dl_r: float) -> Dict:
        rout = {}
        for label, reg, kw in [
            ("R0_a0.60", "R0", {"alpha0": 0.60}),
            ("R2_d0.30_phi15", "R2", {"alpha_dust": 0.30, "alpha_snow": 0.75, "phi_dust": 15.0}),
            ("R4_t0.75_m0.35", "R4", {"alpha_trop": 0.75, "alpha_mid": 0.35, "alpha_pole": 0.78, "phi_lo": 15.0, "phi_hi": 45.0}),
        ]:
            e_fix = SnowballEBM(rt, EBMParams(S=S_MARIN_END, D=D_BASE, C_eff=C_BASE, F_cld_lw=f0_r, dlam_olr=dl_r, T_ref_olr=TREF_OLR, n_lat=144, n_time=144))
            aa = surface_albedo_profile(e_fix.lat_deg, reg, **kw)
            p_c2 = find_threshold_pco2(e_fix, aa, "C2")["pco2_bar"]
            e_run = SnowballEBM(rt, EBMParams(S=S_MARIN_END, D=D_BASE, C_eff=C_BASE, F_cld_lw=f0_r, dlam_olr=dl_r, T_ref_olr=TREF_OLR,
                                              melt_feedback=True, alpha_melt=0.22, T_melt_start=271.35, T_melt_width=1.5,
                                              n_lat=144, n_time=144, max_years=100))
            mults = [0.5, 0.7, 0.8, 0.9, 0.95, 1.0, 1.05, 1.1, 1.2, 1.35, 1.5, 1.75, 2.0]
            trace = []
            Tprev = None
            p_jump = None
            for m in mults:
                pc = min(max(p_c2 * m, 1.1e-4), 5.0)
                r = e_run.solve(pc, aa, T_init=Tprev)
                Tprev = r["T_ann_profile"]
                trace.append({"mult": m, "pco2_bar": pc, "T_glob": r["T_global"], "T_max": r["T_max"], "T_eq_ann": r["T_eq_ann"]})
                if p_jump is None and r["T_global"] > 265.0:
                    p_jump = pc
            rout[label] = {"p_C2_fixed_bar": p_c2, "p_runaway_jump_bar": p_jump, "jump_over_C2": (p_jump / p_c2 if p_jump else None), "trace": trace}
        return rout
    out["melt_runaway_check"] = _run_runaway_traces(FNET_BASE, 0.0)
    out["melt_runaway_check_cam3"] = _run_runaway_traces(F0_CAM3, DLAM_CAM3)

    # 4h. Calibration-method comparison across representative regimes (dlam=0 vs dlam=0.78 vs capped s_co2=18.4)
    em_sc = SnowballEBM(rt, EBMParams(S=S_MARIN_END, D=D_BASE, C_eff=C_BASE, F_cld_lw=-5.0, s_co2_slope=SCO2_CAM3, p_ref_co2=0.0128, p_cap_co2=0.38, n_lat=144, n_time=144))
    cal_comp = []
    for label, reg, kw, crit in [
        ("R0_a0.60_C1", "R0", {"alpha0": 0.60}, "C1"),
        ("R0_a0.60_C2", "R0", {"alpha0": 0.60}, "C2"),
        ("R0_a0.75_C2", "R0", {"alpha0": 0.75}, "C2"),
        ("R1_clean_0.55_0.75_p15", "R1", {"alpha_bare": 0.55, "alpha_snow": 0.75, "phi_sub": 15.0}, "C2"),
        ("R3_Yan2025_da0.06", "R3", {"alpha_base": 0.70, "da_global": 0.06, "match_global_mean": True, "lat_center": 22.0, "lat_sigma": 14.0}, "C2"),
        ("R2_mod_0.35_p15", "R2", {"alpha_dust": 0.35, "alpha_snow": 0.75, "phi_dust": 15.0}, "C2"),
        ("R2_mod_0.30_p15", "R2", {"alpha_dust": 0.30, "alpha_snow": 0.75, "phi_dust": 15.0}, "C2"),
        ("R2_heavy_0.25_p15", "R2", {"alpha_dust": 0.25, "alpha_snow": 0.75, "phi_dust": 15.0}, "C2"),
        ("R4_midlat_0.75_0.35", "R4", {"alpha_trop": 0.75, "alpha_mid": 0.35, "alpha_pole": 0.78, "phi_lo": 15.0, "phi_hi": 45.0}, "C2"),
    ]:
        aa = surface_albedo_profile(em.lat_deg, reg, **kw)
        r0 = find_threshold_pco2(em, aa, crit)
        rc = find_threshold_pco2(em_c, aa, crit)
        rs = find_threshold_pco2(em_sc, aa, crit)
        cal_comp.append({
            "case": label, "dlam0_F-5_bar": r0["pco2_bar"],
            "CAM3_dlam0.78_bar": rc["pco2_bar"], "CAM3_sco2_cap0.38_bar": rs["pco2_bar"],
            "ratio_dlam_over_dlam0": rc["pco2_bar"] / r0["pco2_bar"],
            "ratio_sco2_over_dlam0": rs["pco2_bar"] / r0["pco2_bar"],
        })
    out["calibration_regime_comparison"] = cal_comp
    return out


def exp5_sturtian_marinoan_and_sobol(rt: CLIMALookup, pool: concurrent.futures.ProcessPoolExecutor) -> Dict:
    print("[Exp 5] Sturtian vs Marinoan bounds, widened constraint ladder, 9-param Sobol, duration...")
    out: Dict = {}

    # 5a. Pure solar-luminosity comparison (both dlam=0 and CAM3 dlam=0.7819)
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
    solar_comp_cam3 = []
    for label, reg, kw in rep_cases:
        vals, vals_c = {}, {}
        for ep, S_val in [("St_717Ma", S_STURT_ON), ("St_661Ma", S_STURT_END), ("Ma_651Ma", S_MARIN_ON), ("Ma_635Ma", S_MARIN_END)]:
            e = SnowballEBM(rt, EBMParams(S=S_val, D=D_BASE, C_eff=C_BASE, F_cld_lw=FNET_BASE, n_lat=144, n_time=144))
            ec = SnowballEBM(rt, EBMParams(S=S_val, D=D_BASE, C_eff=C_BASE, F_cld_lw=F0_CAM3, dlam_olr=DLAM_CAM3, T_ref_olr=TREF_OLR, n_lat=144, n_time=144))
            aa = surface_albedo_profile(e.lat_deg, reg, **kw)
            vals[ep] = find_threshold_pco2(e, aa, "C2")["pco2_bar"]
            vals_c[ep] = find_threshold_pco2(ec, aa, "C2")["pco2_bar"]
        solar_comp.append({
            "case": label, **vals,
            "ratio_St661_over_Ma635": vals["St_661Ma"] / vals["Ma_635Ma"],
            "ratio_St717_over_Ma635": vals["St_717Ma"] / vals["Ma_635Ma"],
        })
        solar_comp_cam3.append({
            "case": label, **vals_c,
            "ratio_St661_over_Ma635": vals_c["St_661Ma"] / vals_c["Ma_635Ma"],
            "ratio_St717_over_Ma635": vals_c["St_717Ma"] / vals_c["Ma_635Ma"],
        })
    out["pure_solar_comparison"] = solar_comp
    out["pure_solar_comparison_cam3"] = solar_comp_cam3

    # 5b. Required Δα between Sturtian and Marinoan for 14× duration ratio (dlam=0 and CAM3)
    da_req, da_req_cam = [], []
    e_s = SnowballEBM(rt, EBMParams(S=S_STURT_END, D=D_BASE, C_eff=C_BASE, F_cld_lw=FNET_BASE, n_lat=144, n_time=144))
    e_m = SnowballEBM(rt, EBMParams(S=S_MARIN_END, D=D_BASE, C_eff=C_BASE, F_cld_lw=FNET_BASE, n_lat=144, n_time=144))
    e_sc = SnowballEBM(rt, EBMParams(S=S_STURT_END, D=D_BASE, C_eff=C_BASE, F_cld_lw=F0_CAM3, dlam_olr=DLAM_CAM3, T_ref_olr=TREF_OLR, n_lat=144, n_time=144))
    e_mc = SnowballEBM(rt, EBMParams(S=S_MARIN_END, D=D_BASE, C_eff=C_BASE, F_cld_lw=F0_CAM3, dlam_olr=DLAM_CAM3, T_ref_olr=TREF_OLR, n_lat=144, n_time=144))
    for a_st in [0.60, 0.65, 0.70, 0.75]:
        p_st = find_threshold_pco2(e_s, surface_albedo_profile(e_s.lat_deg, "R0", alpha0=a_st), "C2")["pco2_bar"]
        p_target = p_st / 14.0
        a_ma = brentq(lambda a: find_threshold_pco2(e_m, surface_albedo_profile(e_m.lat_deg, "R0", alpha0=a), "C2")["pco2_bar"] - p_target, 0.25, a_st)
        da_req.append({"alpha_Sturtian": a_st, "pCO2_Sturtian_bar": p_st, "alpha_Marinoan_for_14x": a_ma, "delta_alpha_req": a_st - a_ma, "pCO2_Marinoan_bar": p_target})

        p_stc = find_threshold_pco2(e_sc, surface_albedo_profile(e_sc.lat_deg, "R0", alpha0=a_st), "C2")["pco2_bar"]
        p_tc = p_stc / 14.0
        a_mac = brentq(lambda a: find_threshold_pco2(e_mc, surface_albedo_profile(e_mc.lat_deg, "R0", alpha0=a), "C2")["pco2_bar"] - p_tc, 0.20, a_st)
        da_req_cam.append({"alpha_Sturtian": a_st, "pCO2_Sturtian_bar": p_stc, "alpha_Marinoan_for_14x": a_mac, "delta_alpha_req": a_st - a_mac, "pCO2_Marinoan_bar": p_tc})

    dur_rows, dur_rows_cam = [], []
    for label, reg, kw in rep_cases:
        p_st = find_threshold_pco2(e_s, surface_albedo_profile(e_s.lat_deg, reg, **kw), "C2")["pco2_bar"]
        p_ma = find_threshold_pco2(e_m, surface_albedo_profile(e_m.lat_deg, reg, **kw), "C2")["pco2_bar"]
        p_stc = find_threshold_pco2(e_sc, surface_albedo_profile(e_sc.lat_deg, reg, **kw), "C2")["pco2_bar"]
        p_mac = find_threshold_pco2(e_mc, surface_albedo_profile(e_mc.lat_deg, reg, **kw), "C2")["pco2_bar"]
        row = {"case": label, "p_St_bar": p_st, "p_Ma_bar": p_ma}
        rowc = {"case": label, "p_St_bar": p_stc, "p_Ma_bar": p_mac}
        for V in [5.7, 15.0, 25.0, 47.0]:
            row[f"tau_St_Myr_V{V}"] = (p_st / V) * 1000.0
            row[f"tau_Ma_Myr_V{V}"] = (p_ma / V) * 1000.0
            rowc[f"tau_St_Myr_V{V}"] = (p_stc / V) * 1000.0
            rowc[f"tau_Ma_Myr_V{V}"] = (p_mac / V) * 1000.0
        dur_rows.append(row)
        dur_rows_cam.append(rowc)
    out["duration_and_da_req"] = {
        "delta_alpha_for_14x": da_req, "zero_sink_durations_Myr": dur_rows,
        "delta_alpha_for_14x_cam3": da_req_cam, "zero_sink_durations_Myr_cam3": dur_rows_cam,
    }

    # 5c. Sobol / Saltelli global sensitivity analysis (9 params including dlam_olr in [0, 0.80])
    def run_sobol(N_pow2: int, S_val: float, include_dlam: bool = True, seed: int = 42):
        t0 = time.time()
        if include_dlam:
            param_spec = [
                ("alpha_trop", 0.25, 0.75),
                ("alpha_snow", 0.65, 0.82),
                ("phi_dust", 8.0, 25.0),
                ("F_net", -15.0, 5.0),
                ("dlam_olr", 0.0, 0.80),
                ("D", 0.25, 0.55),
                ("C_eff", 0.8e7, 2.5e7),
                ("ecc", 0.0, 0.06),
                ("obl_deg", 22.0, 24.5),
            ]
        else:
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
        sampler = qmc.Sobol(d=2 * d, scramble=True, seed=seed)
        U = sampler.random(N_pow2)
        A = lows + U[:, :d] * (highs - lows)
        B = lows + U[:, d:] * (highs - lows)

        # Build full matrix of (d+2)*N_pow2 evaluation points and split into balanced chunks across 2 workers
        blocks = [A, B]
        for j in range(d):
            ABj = A.copy()
            ABj[:, j] = B[:, j]
            blocks.append(ABj)
        all_pts = np.vstack(blocks)
        n_chunks = N_WORKERS * 4
        chunks = np.array_split(all_pts, n_chunks)
        results = list(pool.map(_eval_sobol_chunk, [(c, S_val, include_dlam) for c in chunks]))
        y_flat = np.concatenate(results)

        yA = y_flat[:N_pow2]
        yB = y_flat[N_pow2:2 * N_pow2]
        yAB = np.empty((d, N_pow2))
        for j in range(d):
            yAB[j] = y_flat[(2 + j) * N_pow2:(3 + j) * N_pow2]

        varY = float(np.var(np.concatenate([yA, yB]), ddof=1))
        S1 = np.array([float(np.mean(yB * (yAB[j] - yA))) / varY for j in range(d)])
        ST = np.array([0.5 * float(np.mean((yA - yAB[j]) ** 2)) / varY for j in range(d)])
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
        cens_hi = int(np.sum(y_all >= 0.999))
        return {
            "N_base": N_pow2, "d": d, "include_dlam": include_dlam,
            "n_evals": N_pow2 * (d + 2), "elapsed_s": elapsed,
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
        }

    sob_256 = run_sobol(256, S_MARIN_END, include_dlam=True, seed=42)
    sob_512 = run_sobol(512, S_MARIN_END, include_dlam=True, seed=42)
    sob_sturt = run_sobol(256, S_STURT_END, include_dlam=True, seed=42)
    sob_256_dlam0 = run_sobol(256, S_MARIN_END, include_dlam=False, seed=42)
    print(f"  Sobol 9p-256: {sob_256['elapsed_s']:.1f}s | 9p-512: {sob_512['elapsed_s']:.1f}s | Sturt 9p-256: {sob_sturt['elapsed_s']:.1f}s | 8p-dlam0: {sob_256_dlam0['elapsed_s']:.1f}s")
    out["sobol_marinoan_256"] = sob_256
    out["sobol_marinoan_512"] = sob_512
    out["sobol_sturtian_256"] = sob_sturt
    out["sobol_marinoan_256_dlam0"] = sob_256_dlam0

    # 5d. Conditional bound-tightening ladder (widened radiative feedback primary + CAM3-anchored + dlam=0 baseline)
    base_atm = {"D": [0.25, 0.55], "C_eff": [0.8e7, 2.5e7], "ecc": [0, 0.06], "obl_deg": [22, 24.5]}
    tiers = [
        # Primary widened radiative-feedback ladder (dlam_olr in [0.0, 0.80] spanning Kasting-RCM/saturated LUT -> CAM3)
        ("T0_full_unconstrained", "R2", {"alpha_dust": [0.20, 0.75], "alpha_snow": [0.65, 0.82], "phi_dust": [8, 25], "F_net": [-20, 10], "dlam_olr": [0.0, 0.80], **base_atm}, {}, ["C1", "C2"]),
        ("T1_fix_C2_seasonal",    "R2", {"alpha_dust": [0.20, 0.75], "alpha_snow": [0.65, 0.82], "phi_dust": [8, 25], "F_net": [-20, 10], "dlam_olr": [0.0, 0.80], **base_atm}, {}, ["C2"]),
        ("T2_fix_GCM_clouds",     "R2", {"alpha_dust": [0.20, 0.75], "alpha_snow": [0.65, 0.82], "phi_dust": [8, 25], "F_net": [-10, 0],  "dlam_olr": [0.0, 0.80], **base_atm}, {}, ["C2"]),
        ("T3a_clean_ice_R1",      "R1", {"alpha_bare": [0.50, 0.63], "alpha_snow": [0.70, 0.80], "phi_sub": [10, 20], "F_net": [-10, 0],  "dlam_olr": [0.0, 0.80], **base_atm}, {}, ["C2"]),
        ("T3b_Yan2025_dist_R3",   "R3", {"alpha_base": [0.65, 0.75], "da_global": [0.04, 0.08],                       "F_net": [-10, 0],  "dlam_olr": [0.0, 0.80], **base_atm}, {}, ["C2"]),
        ("T3c_mod_dust_belt_R2",  "R2", {"alpha_dust": [0.30, 0.45], "alpha_snow": [0.70, 0.80], "phi_dust": [12, 18],"F_net": [-10, 0],  "dlam_olr": [0.0, 0.80], **base_atm}, {}, ["C2"]),
        ("T3d_heavy_mudball_R2",  "R2", {"alpha_dust": [0.20, 0.30], "alpha_snow": [0.70, 0.80], "phi_dust": [15, 22],"F_net": [-10, 0],  "dlam_olr": [0.0, 0.80], **base_atm}, {}, ["C2"]),
        ("T4_mod_dust_fixed_atm", "R2", {"alpha_dust": [0.30, 0.45], "alpha_snow": [0.70, 0.80], "phi_dust": [12, 18]}, {"F_net": F0_CAM3, "dlam_olr": DLAM_CAM3}, ["C2"]),
        ("T4b_clean_fixed_atm",   "R1", {"alpha_bare": [0.50, 0.63], "alpha_snow": [0.70, 0.80], "phi_sub": [10, 20]},  {"F_net": F0_CAM3, "dlam_olr": DLAM_CAM3}, ["C2"]),
        # CAM3-anchored calibration slice (dlam_olr = 0.7819, F_0 in [-6, +4] around F_0 = -1)
        ("T3a_clean_ice_R1_CAM3",     "R1", {"alpha_bare": [0.50, 0.63], "alpha_snow": [0.70, 0.80], "phi_sub": [10, 20], "F_net": [-6, 4], **base_atm}, {"dlam_olr": DLAM_CAM3}, ["C2"]),
        ("T3b_Yan2025_dist_R3_CAM3",  "R3", {"alpha_base": [0.65, 0.75], "da_global": [0.04, 0.08],                       "F_net": [-6, 4], **base_atm}, {"dlam_olr": DLAM_CAM3}, ["C2"]),
        ("T3c_mod_dust_belt_R2_CAM3", "R2", {"alpha_dust": [0.30, 0.45], "alpha_snow": [0.70, 0.80], "phi_dust": [12, 18],"F_net": [-6, 4], **base_atm}, {"dlam_olr": DLAM_CAM3}, ["C2"]),
        ("T3d_heavy_mudball_R2_CAM3", "R2", {"alpha_dust": [0.20, 0.30], "alpha_snow": [0.70, 0.80], "phi_dust": [15, 22],"F_net": [-6, 4], **base_atm}, {"dlam_olr": DLAM_CAM3}, ["C2"]),
        # Unadjusted constant-offset CLIMA-LUT baseline (dlam_olr = 0.0; original submission baseline)
        ("T0_const_Fnet_dlam0",        "R2", {"alpha_dust": [0.20, 0.75], "alpha_snow": [0.65, 0.82], "phi_dust": [8, 25], "F_net": [-20, 10], **base_atm}, {"dlam_olr": 0.0}, ["C1", "C2"]),
        ("T3a_clean_ice_R1_dlam0",     "R1", {"alpha_bare": [0.50, 0.63], "alpha_snow": [0.70, 0.80], "phi_sub": [10, 20], "F_net": [-10, 0], **base_atm}, {"dlam_olr": 0.0}, ["C2"]),
        ("T3b_Yan2025_dist_R3_dlam0",  "R3", {"alpha_base": [0.65, 0.75], "da_global": [0.04, 0.08],                       "F_net": [-10, 0], **base_atm}, {"dlam_olr": 0.0}, ["C2"]),
        ("T3c_mod_dust_belt_R2_dlam0", "R2", {"alpha_dust": [0.30, 0.45], "alpha_snow": [0.70, 0.80], "phi_dust": [12, 18],"F_net": [-10, 0], **base_atm}, {"dlam_olr": 0.0}, ["C2"]),
        ("T3d_heavy_mudball_R2_dlam0", "R2", {"alpha_dust": [0.20, 0.30], "alpha_snow": [0.70, 0.80], "phi_dust": [15, 22],"F_net": [-10, 0], **base_atm}, {"dlam_olr": 0.0}, ["C2"]),
    ]
    tier_tasks = []
    for tname, reg, bdict, fdict, crits in tiers:
        for ep, S_val in [("Sturtian_661Ma", S_STURT_END), ("Marinoan_635Ma", S_MARIN_END)]:
            tier_tasks.append((tname, ep, S_val, reg, bdict, fdict, crits, 128, 7))
    t_lad = time.time()
    ladder_rows = list(pool.map(_eval_tier_task, tier_tasks))
    print(f"  Ladder ({len(tier_tasks)} tiers x 128): {time.time() - t_lad:.1f}s")
    out["conditional_ladder"] = ladder_rows
    save_csv(os.path.join(HERE, "table_conditional_bounds.csv"), ladder_rows)
    return out


def make_figures(e1: Dict, e2: Dict, e3: Dict, e4: Dict, e5: Dict) -> None:
    print("[Plots] Generating 4 publication-grade diagnostic figures...")
    plt.rcParams.update({"font.size": 9.5, "axes.grid": True, "grid.alpha": 0.25, "figure.dpi": 160})

    # Fig 1: Benchmarks (CAM3 Fig 1b + Fig 7b+CIA + recalibration) + Convergence
    fig, axes = plt.subplots(1, 2, figsize=(11.6, 4.6))
    ax = axes[0]
    cam1 = e2["cam3_calibration"]
    cam7 = e2["cam3_fig7b_pbcia"]
    p1 = [p["pco2_bar"] for p in cam1["CLIMA_Fnet-5"]["points"]]
    p7 = [p["pco2_bar"] for p in cam7["CLIMA_Fnet-5"]["points"]]
    ax.semilogx(p1, [p["T_glob_cam3"] for p in cam1["CLIMA_Fnet-5"]["points"]], "ko-", lw=1.9, ms=5.5, label="Hu 2011 CAM3 Fig.1b (Ps=1 bar)")
    ax.semilogx(p7, [p["T_glob_7b_PBCIA"] for p in cam7["CLIMA_Fnet-5"]["points"]], "ks--", lw=1.8, ms=5.5, mfc="white", label="Hu 2011 CAM3 Fig.7b + CIA")
    ax.semilogx(p7, [p["T_glob_ebm"] for p in cam7["CLIMA_Fnet-5"]["points"]], color="#d62728", ls="-", lw=1.6,
                label=f"CLIMA const F=-5, Δλ=0 (+9.7/+22.8 K @ 0.1/0.2)")
    ax.semilogx(p7, [p["T_glob_ebm"] for p in cam7["CLIMA_Fnet-10"]["points"]], color="#ff7f0e", ls=":", lw=1.5,
                label=f"CLIMA const F=-10, Δλ=0 (+4.7/+17.3 K @ 0.1/0.2)")
    ax.semilogx(p7, [p["T_glob_ebm"] for p in cam7["CLIMA_CAM3_dlam0.78"]["points"]], color="#1f77b4", ls="-", lw=2.2,
                label=f"CLIMA recal F₀=-1, Δλ=0.78 (RMSE {cam7['CLIMA_CAM3_dlam0.78']['rmse_glob_all6_vs_PBCIA_K']:.1f} K; C1=0.38)")
    ax.semilogx(p7, [p["T_glob_ebm"] for p in cam7["CLIMA_CAM3_sco218.4"]["points"]], color="#2ca02c", ls="-.", lw=1.5,
                label=f"CLIMA CO₂-offset s=18.4 (RMSE {cam7['CLIMA_CAM3_sco218.4']['rmse_glob_all6_vs_PBCIA_K']:.1f} K)")
    ax.axvline(0.0128, color="0.5", ls=":", lw=1.0)
    ax.text(0.0138, 221.5, "0.0128 bar", fontsize=7.5, color="0.35")
    ax.set_xlabel("CO₂ partial pressure [bar]")
    ax.set_ylabel("Global annual-mean surface T [K]")
    ax.set_title("A. Calibration vs Hu et al. (2011) CAM3 (a_s = 0.60)")
    ax.set_ylim(218, 298)
    ax.legend(fontsize=6.8, loc="upper left")

    ax = axes[1]
    cr = [r for r in e1["convergence_table"] if r["scheme"] == "be" and r["n_lat"] == r["n_time"]]
    ns = [r["n_lat"] for r in cr]
    ax.loglog(ns, [max(r["rel_err_R0_C1_pct"], 1e-4) for r in cr], "o-", label="R0 (α=0.60) C1 (Δλ=0)")
    ax.loglog(ns, [max(r["rel_err_R0_C2_pct"], 1e-4) for r in cr], "s-", label="R0 (α=0.60) C2 (Δλ=0)")
    ax.loglog(ns, [max(r["rel_err_R2_C2_pct"], 1e-4) for r in cr], "^-", label="R2 (α_d=0.30, φ=15°) C2 (Δλ=0)")
    cr_c = [r for r in e1["convergence_cam3"] if r["scheme"] == "be"]
    ax.loglog([r["n_lat"] for r in cr_c], [max(r["rel_err_R0_C2_pct"], 1e-4) for r in cr_c], "d--", color="#9467bd", label="R0 (α=0.60) C2 (CAM3 Δλ=0.78)")
    ax.axvline(144, color="0.4", ls="--", lw=1, label="Production (144×144)")
    ax.set_xlabel("Resolution N_lat = N_time")
    ax.set_ylabel("Relative error vs (288×288 CN) [%]")
    ax.set_title("B. Grid & Time-Step Convergence (+1 Refinement Beyond)")
    ax.legend(fontsize=7.5)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig1_benchmarks_convergence.png"))
    plt.close(fig)

    # Fig 2: R2 tropical dust belt heatmap (CAM3-recalibrated) + R0/R1 curves (both calibrations)
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.5))
    ax = axes[0]
    r2 = e4["R2_dust_belt"]
    Z = np.log10(np.array(r2["grid_marinoan_cam3"]))
    im = ax.imshow(Z, origin="lower", aspect="auto",
                   extent=[r2["ad_vals"][0]-0.025, r2["ad_vals"][-1]+0.025, r2["phi_vals"][0]-2.5, r2["phi_vals"][-1]+2.5],
                   cmap="viridis_r", vmin=-3.0, vmax=0.1)
    X, Y = np.meshgrid(r2["ad_vals"], r2["phi_vals"])
    cs = ax.contour(X, Y, np.array(r2["grid_marinoan_cam3"]), levels=[0.005, 0.01, 0.03, 0.05, 0.1, 0.2, 0.4, 0.8], colors="white", linewidths=1.0)
    ax.clabel(cs, fmt=lambda v: f"{v:g}", fontsize=7.5)
    cbar = fig.colorbar(im, ax=ax)
    cbar.set_label("log₁₀(pCO₂* [bar])")
    ax.set_xlabel("Tropical dust-belt albedo α_dust")
    ax.set_ylabel("Dust-belt half-width φ_dust [deg]")
    ax.set_title("A. Marinoan R2 Dust Belt pCO₂* (C2, CAM3 Δλ=0.78)")

    ax = axes[1]
    r0_m = [r for r in e4["R0_grid"] if r["epoch"] == "Marinoan_635Ma"]
    sub_cam = [r for r in r0_m if r["calibration"] == "CAM3_dlam0.78"]
    sub_0 = [r for r in r0_m if r["calibration"] == "dlam0_F-5"]
    sub_m15 = [r for r in r0_m if r["calibration"] == "dlam0_F-15"]
    ax.semilogy([r["alpha0"] for r in sub_cam], [r["C2_bar"] for r in sub_cam], color="#1f77b4", ls="-", lw=2.0, marker="o", ms=4, label="R0 C2, CAM3 recal (F₀=-1, Δλ=0.78)")
    ax.semilogy([r["alpha0"] for r in sub_cam], [r["C1_bar"] for r in sub_cam], color="#1f77b4", ls=":", lw=1.6, label="R0 C1, CAM3 recal (F₀=-1, Δλ=0.78)")
    ax.semilogy([r["alpha0"] for r in sub_0], [r["C2_bar"] for r in sub_0], color="#d62728", ls="-", lw=1.6, marker="s", ms=3.5, label="R0 C2, unadj. F=-5, Δλ=0")
    ax.semilogy([r["alpha0"] for r in sub_m15], [r["C2_bar"] for r in sub_m15], color="#ff7f0e", ls="--", lw=1.4, label="R0 C2, unadj. F=-15, Δλ=0")
    r1_15 = [r for r in e4["R1_clean_seaglacier"] if r["phi_sub"] == 15.0]
    ax.semilogy([r["alpha_bare"] for r in r1_15], [r["pco2_C2_CAM3_bar"] for r in r1_15], color="#9467bd", lw=1.8, marker="^", ms=4.5, label="R1 bare+snow (φ=15°, CAM3 Δλ=0.78)")
    ax.plot([0.60], [0.38], "k*", ms=10, label="Hu 2011 CAM3 C1 (~0.38 bar)")
    ax.axhspan(0.01, 0.1, color="gold", alpha=0.14, label="Abbot+10 Mudball band (0.01–0.1 bar)")
    ax.set_xlabel("Uniform or tropical-belt albedo")
    ax.set_ylabel("Deglaciation threshold pCO₂* [bar]")
    ax.set_title("B. Uniform (R0) vs Two-Zone (R1): CAM3 Recal vs Δλ=0")
    ax.set_ylim(1e-4, 3.0)
    ax.legend(fontsize=6.9, loc="lower right")
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig2_dust_albedo_regimes.png"))
    plt.close(fig)

    # Fig 3: R4 mid-latitude jump phase diagram (CAM3 Δλ=0.78) + Dynamic melt-albedo runaway (CAM3 & Δλ=0)
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.4))
    ax = axes[0]
    r4 = e4.get("R4_midlat_phase_cam3", e4["R4_midlat_phase"])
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
    ax.set_title("A. R4 Initiation Latitude & pCO₂* [bar] (CAM3 Δλ=0.78)")

    ax = axes[1]
    rcam = e4.get("melt_runaway_check_cam3")
    for label, col in [("R0_a0.60", "#1f77b4"), ("R2_d0.30_phi15", "#d62728"), ("R4_t0.75_m0.35", "#2ca02c")]:
        if rcam is not None:
            trc = rcam[label]["trace"]
            ax.plot([t["mult"] for t in trc], [t["T_glob"] for t in trc], "o-", color=col, lw=1.9, ms=4,
                    label=f"{label} CAM3 (C2={rcam[label]['p_C2_fixed_bar']:.3g})")
        tr = e4["melt_runaway_check"][label]["trace"]
        ax.plot([t["mult"] for t in tr], [t["T_glob"] for t in tr], "s--", color=col, lw=1.1, ms=2.8, alpha=0.6,
                label=f"{label} Δλ=0 (C2={e4['melt_runaway_check'][label]['p_C2_fixed_bar']:.3g})")
    ax.axvline(1.0, color="0.4", ls="--", lw=1.0)
    ax.axhline(273.15, color="0.6", ls=":", lw=1.0)
    ax.set_xlabel("pCO₂ / pCO₂*(C2, fixed surface)")
    ax.set_ylabel("Equilibrium global-mean T [K]")
    ax.set_title("B. Dynamic Melt-Albedo Runaway (CAM3 solid, Δλ=0 dashed)")
    ax.legend(fontsize=6.6, loc="lower right")
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig3_midlat_orbital_runaway.png"))
    plt.close(fig)

    # Fig 4: Widened constraint-tightening ladder (with CAM3 vs dlam=0 comparison) + 9-param Sobol
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 5.2))
    ax = axes[0]
    lad = e5["conditional_ladder"]
    primary_tiers = [
        "T0_full_unconstrained", "T1_fix_C2_seasonal", "T2_fix_GCM_clouds",
        "T3a_clean_ice_R1", "T3b_Yan2025_dist_R3", "T3c_mod_dust_belt_R2",
        "T3d_heavy_mudball_R2", "T4_mod_dust_fixed_atm", "T4b_clean_fixed_atm",
    ]
    y_pos = np.arange(len(primary_tiers))
    for off, ep, col in [(-0.16, "Sturtian_661Ma", "#1f77b4"), (0.16, "Marinoan_635Ma", "#d62728")]:
        rows = [next(r for r in lad if r["tier"] == t and r["epoch"] == ep) for t in primary_tiers]
        p50 = np.array([r["p50_bar"] for r in rows])
        p05 = np.array([r["p05_bar"] for r in rows])
        p95 = np.array([r["p95_bar"] for r in rows])
        ax.errorbar(p50, y_pos + off, xerr=[p50 - p05, p95 - p50], fmt="o", color=col, capsize=3, ms=4.5, lw=1.7, label=f"{ep.replace('_', ' ')} (Δλ∈[0,0.8])")
    # Overlay CAM3-anchored and unadjusted dlam=0 medians for T3a-T3d (Marinoan)
    for idx_t, base_t in [(3, "T3a_clean_ice_R1"), (4, "T3b_Yan2025_dist_R3"), (5, "T3c_mod_dust_belt_R2"), (6, "T3d_heavy_mudball_R2")]:
        rc = next(r for r in lad if r["tier"] == f"{base_t}_CAM3" and r["epoch"] == "Marinoan_635Ma")
        r0 = next(r for r in lad if r["tier"] == f"{base_t}_dlam0" and r["epoch"] == "Marinoan_635Ma")
        ax.plot(rc["p50_bar"], idx_t + 0.16, "k^", ms=5.5, label="CAM3-anchored median (Δλ=0.78)" if idx_t == 3 else None)
        ax.plot(r0["p50_bar"], idx_t + 0.16, "kv", ms=5.0, mfc="white", label="Unadj. Δλ=0 median" if idx_t == 3 else None)
    ax.set_xscale("log")
    ax.set_yticks(y_pos)
    ax.set_yticklabels(primary_tiers, fontsize=7.8)
    ax.invert_yaxis()
    ax.set_xlabel("Conditional pCO₂* [bar] (median & 5–95% interval)")
    ax.set_title("A. Widened Constraint-Tightening Ladder (Δλ ∈ [0, 0.8])")
    ax.legend(fontsize=7.0, loc="lower left")
    ax.set_xlim(1e-4, 2.5)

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
    ax.set_title("B. 9-Param Global Variance Decomposition (Marinoan, N=512)")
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

    with concurrent.futures.ProcessPoolExecutor(
        max_workers=N_WORKERS, initializer=_init_worker, initargs=(LUT_PATH,)
    ) as pool:
        e5 = exp5_sturtian_marinoan_and_sobol(rt, pool)

    make_figures(e1, e2, e3, e4, e5)

    summary = {
        "metadata": {
            "S0_modern_Wm2": S0_MODERN,
            "S_sturtian_onset_717Ma": S_STURT_ON,
            "S_sturtian_end_661Ma": S_STURT_END,
            "S_marinoan_onset_651Ma": S_MARIN_ON,
            "S_marinoan_end_635Ma": S_MARIN_END,
            "defaults": {
                "D": D_BASE, "C_eff": C_BASE, "F_net_unadj": FNET_BASE,
                "F0_CAM3": F0_CAM3, "dlam_CAM3": DLAM_CAM3, "T_ref_olr": TREF_OLR,
                "s_co2_CAM3": SCO2_CAM3, "ecc": ECC_MOD, "obl_deg": OBL_MOD,
                "peri_deg": PERI_MOD, "n_lat": 144, "n_time": 144,
            },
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

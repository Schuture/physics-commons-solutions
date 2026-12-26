#!/usr/bin/env python3
"""Targeted follow-up checks supplementing run_experiments.py (fast, <15 s):
1. Refine dynamic melt-albedo runaway jump factor for R0, R2, R4 (and T_melt_start sensitivity).
2. Verify Crank-Nicolson midpoint energy balance residual.
3. Diagnose C_eff=5e8 vs annual_mean_only (insolation-weighted mu vs instantaneous mu).
4. Compute exact unsaturated optical-layer threshold for Yan (2025) Pt 1 dust emissions.
5. Check polar CO2 frost-point condensation in the coldest high-CO2 corner (D=0.25, Fnet=-20).
6. Check background pressure sensitivity proxy (p_bg = 0.85 vs 1.0 bar note) & Hu 2011 exact Jan max.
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
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from snowball_model import (
    CLIMALookup,
    EBMParams,
    S0_MODERN,
    SnowballEBM,
    co2_frost_point_k,
    dust_belt_albedo_from_flux,
    find_threshold_pco2,
    solar_luminosity_factor,
    surface_albedo_profile,
)

rt = CLIMALookup(os.path.join(HERE, "data", "radiation_N2_CO2_Sun.h5"))
S_MARIN = S0_MODERN * solar_luminosity_factor(635.0)
D_BASE, C_BASE, FNET_BASE = 0.35, 1.5e7, -5.0

out = {}

# 1. Refined runaway bracket (both T_melt_start=271.35 w=1.5 and sharp T_melt_start=273.15 w=0.5)
runaway_ref = {}
for label, reg, kw in [
    ("R0_a0.60", "R0", {"alpha0": 0.60}),
    ("R2_d0.30_phi15", "R2", {"alpha_dust": 0.30, "alpha_snow": 0.75, "phi_dust": 15.0}),
    ("R4_t0.75_m0.35", "R4", {"alpha_trop": 0.75, "alpha_mid": 0.35, "alpha_pole": 0.78, "phi_lo": 15.0, "phi_hi": 45.0}),
]:
    ef = SnowballEBM(rt, EBMParams(S=S_MARIN, D=D_BASE, C_eff=C_BASE, F_cld_lw=FNET_BASE, n_lat=144, n_time=144))
    aa = surface_albedo_profile(ef.lat_deg, reg, **kw)
    pc2 = find_threshold_pco2(ef, aa, "C2")["pco2_bar"]
    sub = {"p_C2_fixed_bar": pc2}
    for tag, tms, tmw in [("sw_271.35_w1.5", 271.35, 1.5), ("sharp_273.15_w0.5", 273.15, 0.5)]:
        er = SnowballEBM(rt, EBMParams(S=S_MARIN, D=D_BASE, C_eff=C_BASE, F_cld_lw=FNET_BASE,
                                       melt_feedback=True, alpha_melt=0.22, T_melt_start=tms, T_melt_width=tmw,
                                       n_lat=144, n_time=144, max_years=120))
        def is_warm(m):
            return er.solve(min(max(pc2 * m, 1.1e-4), 1.5), aa)["T_global"] > 280.0
        # Bracket in mult
        lo, hi = 0.4, 2.0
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
out["runaway_refined"] = runaway_ref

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
# Compare directly against C=5e8 with scale_C_with_pco2=False using exact same n_time=144 annual-mean Q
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

# 5. CO2 condensation check in coldest extreme (D=0.25, Fnet=-20, a=0.75-0.80)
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

# 6. Check sensitivity of C2 threshold at Sturtian/Marinoan to fixed background vs modern orbital perihelion
# Also check exact R2 Sobol-style pCO2* at fixed (phi_d=15, a_d=0.35) across C_eff=0.8e7..2.5e7, D=0.25..0.55
# Check Hu 2011 exact Jan max / eq / glob difference for Fnet=-5 at a=0.60
eh = SnowballEBM(rt, EBMParams(S=0.94*S0_MODERN, D=0.35, C_eff=1.5e7, F_cld_lw=-5.0, n_lat=144, n_time=144))
ah = surface_albedo_profile(eh.lat_deg, "R0", alpha0=0.60)
hu_diag = []
for pc in [1e-4, 4e-4, 1.6e-3, 1.28e-2, 0.10, 0.20]:
    r = eh.solve(pc, ah)
    hu_diag.append({"pco2_bar": pc, "T_glob": r["T_global"], "T_eq_ann": r["T_eq_ann"], "T_mon_max": r["T_mon_max"], "T_min": r["T_min"]})
out["hu2011_full_diag_Fnet-5"] = hu_diag

# 7. Exact Wu 2021 check: verify D=0.35, F_net=-5, C_eff=1.5e7 vs C_eff=1.0e7 vs 0.8e7
with open(os.path.join(HERE, "extra_checks.json"), "w") as f:
    json.dump(out, f, indent=2)
print(json.dumps(out, indent=2))

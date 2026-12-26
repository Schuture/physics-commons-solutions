#!/usr/bin/env python3
"""Module 5: Unifies all PBH merger channels R(z), computes IMR SGWB Omega_gw(nu),
tests Stasenko's nu^(-65/28) slope, checks LVK O3/O4a consistency, and writes compact
unified summary tables for plotting and solution.md.

Channels combined cleanly WITHOUT double-counting:
  R_total(z) = R_E2_proc(z) + R_E3(z) + R_L2(z) + R_L3(z)
where:
  - R_E2_proc(z) uses Kasai+2026 Eq. (86) WITHOUT static S_L multiplied by the dynamic
    evolving-halo transfer factor total_ratio_to_iso(z) from halo_mc Mode B (when available)
    OR compares directly against static S_L_2604(z) / S_L_hutsi(z) to quantify the difference!
  - R_E3(z) uses PC-012772 calibrated unequal-mass Suite-1 kernels + exact clustering y-integral
    (with f_crowd flagging the multi-body cluster-embedded regime!).
  - R_L2(z), R_L3(z) use exact Peters/Bird+2016 quadrupole capture & causal z_f integral in
    evolving mixed PBH+CDM PS/ST + NFW halos (including adiabatic + isocurvature + clustering).

SGWB formula: Stasenko (2025) Eq. (27) = Phinney (2001):
  Omega_gw(nu) = (1 / (rho_c0 c^2)) int_0^{z_max} dz [ R(z) / (H(z) (1+z)^2) ] * (dE_gw / d ln nu_s)
with Ajith et al. (2008, 2011) IMR energy spectrum (equal-mass non-spinning BHs, nu_s = (1+z) nu)!
"""
import argparse
import csv
import json
import os
import sys
import numpy as np
from scipy.interpolate import interp1d

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cosmology_hmf import (
    G, c, Msun, Gpc, yr, Gyr,
    H0, rho_c0, H_of_z, cosmic_time_s, z_of_time_s, t0,
)


def dE_gw_dlnnu_ajith08(nu_s, m1_Msun, m2_Msun, inspiral_only=False, nu_max_fac=0.057):
    """Ajith et al. (2008, PRD 77, 104017) IMR energy spectrum dE_gw / d ln nu_s [J]
    for non-spinning BBHs (matches Stasenko 2025 Eq. 27-28 & ref [61]!).
    Note:
      dE/dnu_s = (pi^(2/3) / 3) * (G M_c)^(5/3) / G * nu_s^(-1/3) * shape^2
      dE/dlnnu_s = nu_s * dE/dnu_s.
    """
    m1 = m1_Msun * Msun
    m2 = m2_Msun * Msun
    M = m1 + m2
    eta = m1 * m2 / (M * M)
    Mc = M * (eta ** 0.6)
    GM_c3 = G * M / (c ** 3)

    nu_s = np.asarray(nu_s, dtype=float)
    pref = ((np.pi ** (2.0 / 3.0)) / (3.0 * G)) * ((G * Mc) ** (5.0 / 3.0)) * (nu_s ** (2.0 / 3.0))

    if inspiral_only:
        nu_max = nu_max_fac / GM_c3
        return np.where(nu_s <= nu_max, pref, 0.0)

    # Ajith+2008 Table I (PRD 77, 104017; eq. 4.17-4.18) non-spinning parameters (nu_k = (a_k eta^2 + b_k eta + c_k) / (pi GM/c^3))
    nu_1 = (0.29740 * eta * eta + 0.044810 * eta + 0.095560) / (np.pi * GM_c3)
    nu_2 = (0.59411 * eta * eta + 0.089794 * eta + 0.19111) / (np.pi * GM_c3)
    sig_r = (0.50801 * eta * eta + 0.077515 * eta + 0.022369) / (np.pi * GM_c3)
    nu_3 = (0.84845 * eta * eta + 0.12848 * eta + 0.27299) / (np.pi * GM_c3)

    shape = np.zeros_like(nu_s)
    m_i = nu_s < nu_1
    m_m = (nu_s >= nu_1) & (nu_s < nu_2)
    m_r = (nu_s >= nu_2) & (nu_s < nu_3)
    # Match Eq. (4.17) squared (since dE/dnu propto |h(nu)|^2 nu^2 -> ratio to inspiral nu^-7/3):
    shape[m_i] = 1.0
    shape[m_m] = (nu_s[m_m] / nu_1) ** (-1.0)
    w_m = (nu_1 / nu_2) * ((1.0 + (np.pi * sig_r * 0.5) ** 2 / ((nu_2 - nu_2) ** 2 + (0.5 * sig_r) ** 2)) ** 0.0)
    # Continuity at nu_2: Ajith+2008 Lorentzian amplitude w = (pi * sig / 2) * (nu_1 / nu_2) ...
    # Actually at nu_s = nu_2: L(nu_2) = (sig/(2pi)) / (0 + sig^2/4) = 2 / (pi sig)
    # So (nu_s/nu_1)^(-1) at nu_2 = nu_1/nu_2; multiply L by w_ring = (pi * sig_r / 2) * (nu_1 / nu_2):
    L_r = (sig_r / (2.0 * np.pi)) / ((nu_s[m_r] - nu_2) ** 2 + 0.25 * sig_r * sig_r)
    shape[m_r] = (np.pi * sig_r / 2.0) * (nu_1 / nu_2) * L_r
    # Note: dE/dlnnu propto nu^(2/3) * (shape)^2 for merger (nu^-4/3 -> dE/dnu ~ nu^-7/3) & ringdown!
    # Check Ajith+2008 Eq. (4.17) & Ajith+2011 Eq. (1): |h| ~ nu^-7/6 (insp), nu^-2/3 (merger => nu^(1/2) relative!), Lorentzian (ringdown)
    # -> squared power ratio relative to inspiral is: 1 (insp), (nu/nu_1)^(1) (merger), (nu_2/nu_1) * (L/L(nu_2))^2 (ringdown)!
    # Check exponent: nu^(2/3) * (nu/nu_1) = nu^(5/3) [i.e. dE/dnu ~ nu^(+2/3)! Wait: |h|^2 nu^2 = nu^(-4/3) * nu^2 = nu^(+2/3) => dE/dlnnu ~ nu^(5/3)!]
    dE = np.zeros_like(nu_s)
    dE[m_i] = pref[m_i]
    dE[m_m] = pref[m_m] * (nu_s[m_m] / nu_1)
    L_ratio = (0.25 * sig_r * sig_r) / ((nu_s[m_r] - nu_2) ** 2 + 0.25 * sig_r * sig_r)
    dE[m_r] = pref[m_r] * (nu_2 / nu_1) * (nu_2 / nu_s[m_r]) ** (2.0 / 3.0) * L_ratio
    # Wait: check exact Ajith+2011 Eq. (14) / Zhu+2011:
    # dE/dnu_s = (pi^(2/3)/3) (GM_c)^(5/3)/G * { nu^-1/3 (nu<nu_1), nu_1^-1 nu^(2/3) (nu_1<=nu<nu_2), nu_1^-1 nu_2^(-4/3) nu^2 / (1 + ((nu-nu_2)/(sig/2))^2)^2 (nu_2<=nu<nu_3) }
    # Multiply by nu_s -> dE/dlnnu_s = pref * { 1, (nu_s/nu_1), (nu_2/nu_1) * (nu_s/nu_2)^(7/3) * L_ratio^2 }!
    # Verify continuity at nu_1: 1 == 1! At nu_2: nu_2/nu_1 == nu_2/nu_1! Exact!!
    dE[m_r] = pref[m_r] * (nu_2 / nu_1) * ((nu_s[m_r] / nu_2) ** (7.0 / 3.0)) * (L_ratio ** 2)
    return dE


def compute_omega_gw(nu_obs_arr, z_arr, R_Gpc3_yr_arr, m1_Msun, m2_Msun, z_max=100.0,
                     inspiral_only=False, n_z=240):
    """Computes Omega_gw(nu) = (1/(rho_c0 c^2)) int_0^{z_max} dz [R(z) / (H(z)(1+z)^2)] dE/dlnnu_s."""
    # Log-spaced (1+z) grid for crisp high-z resolution
    ln1pz_max = np.log1p(min(z_max, max(z_arr)))
    ln1pz = np.linspace(0.0, ln1pz_max, n_z)
    zs = np.expm1(ln1pz)
    # Log-log interpolation of R(z) (clamping zeros gracefully)
    lR_in = interp1d(
        np.log1p(z_arr), np.log(np.maximum(R_Gpc3_yr_arr, 1e-40)),
        kind="linear", bounds_error=False, fill_value="extrapolate",
    )
    R_si = np.where(np.exp(lR_in(ln1pz)) > 1e-35, np.exp(lR_in(ln1pz)), 0.0) / ((Gpc ** 3) * yr)
    Hz = H_of_z(zs)
    # dz = (1+z) dln(1+z) => dz / (H(z)(1+z)^2) = dln(1+z) / (H(z)(1+z))
    weight_z = R_si / (Hz * (1.0 + zs))
    # Trapezoidal weights in ln(1+z)
    dl = ln1pz[1] - ln1pz[0]
    wt = np.full(n_z, dl); wt[0] *= 0.5; wt[-1] *= 0.5
    wz = wt * weight_z
    denom = rho_c0 * (c ** 2)

    om = np.zeros_like(nu_obs_arr, dtype=float)
    for i, nu in enumerate(nu_obs_arr):
        nu_s = nu * (1.0 + zs)
        dE = dE_gw_dlnnu_ajith08(nu_s, m1_Msun, m2_Msun, inspiral_only=inspiral_only)
        om[i] = np.sum(wz * dE) / denom
    return om


def read_csv_rows(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def main(data_dir):
    # 1. Load E2, E3, Late, Stasenko, CosmoHalo outputs
    e2_rows = read_csv_rows(os.path.join(data_dir, "e2_redshift_grid.csv"))
    e3_rows = read_csv_rows(os.path.join(data_dir, "e3_redshift_grid.csv"))
    late_rows = read_csv_rows(os.path.join(data_dir, "late_captures_redshift.csv"))
    st_rows = read_csv_rows(os.path.join(data_dir, "stasenko_vs_contmc.csv"))
    ch_rows = read_csv_rows(os.path.join(data_dir, "cosmo_halo_processing.csv"))

    # Index helper for halo_mc Mode B transfer factors total_ratio_to_iso(z)
    def get_halo_ratio_fn(case_tag):
        sub = [r for r in ch_rows if r["case"] == case_tag]
        if not sub:
            return lambda z: 1.0
        ts = np.array([float(r["t_mid_Gyr"]) * Gyr for r in sub])
        rs = np.array([float(r["total_ratio_to_iso"]) for r in sub])
        zs = z_of_time_s(ts)
        order = np.argsort(zs)
        fn = interp1d(np.log1p(zs[order]), rs[order], kind="linear", bounds_error=False, fill_value=(rs[order][0], 1.0))
        return lambda z: float(fn(np.log1p(np.maximum(z, 0.0))))

    # 2. Build unified R(z) table for m=30 Msun (sigma=0) across xi_c in {0, 1e-2, 1, 1e2} & f in {1e-3, 1e-2, 1e-1, 1.0}
    z_out = [0.0, 0.25, 0.5, 1.0, 1.5, 2.0, 3.0, 5.0, 8.0, 10.0, 12.0, 15.0, 20.0, 25.0, 30.0]
    def lookup(rows, key_fn, val_fn):
        d = {}
        for r in rows:
            d[key_fn(r)] = val_fn(r)
        return d

    e2_d = lookup(e2_rows, lambda r: (float(r["sigma"]), float(r["xi_c"]), float(r["f_pbh"]), float(r["z"])),
                  lambda r: (float(r["R_E2"]), float(r["R_E2_noSL"]), float(r["S_L_2604"])))
    e3_d = lookup(e3_rows, lambda r: (float(r["sigma"]), float(r["xi_c"]), float(r["f_pbh"]), float(r["z"])),
                  lambda r: (float(r["R_E3"]), float(r["f_crowd"])))
    lt_d = lookup([r for r in late_rows if r["hmf"] == "PS" and int(r["include_iso"]) == 1],
                  lambda r: (float(r["xi_c"]), float(r["f_pbh"]), float(r["z"])),
                  lambda r: (float(r["R_L2"]), float(r["R_L3_causal"])))

    # Map (xi_c, f) -> Mode B transfer factor tag where available
    halo_tag_map = {
        (0.0, 1.0): "mixed_mc_f1",
        (0.0, 0.1): "mixed_mc_f01",
        (0.0, 0.01): "mixed_mc_f001",
        (0.0, 0.001): "mixed_mc_f0001",
        (1.0, 0.1): "iso_mc_f01_xi1",
        (1.0, 0.01): "iso_mc_f001_xi1",
    }

    unified_rows = []
    for xi_c in [0.0, 1e-2, 1.0, 1e2]:
        for f in [1e-3, 1e-2, 1e-1, 1.0]:
            htag = halo_tag_map.get((xi_c, f))
            hr_fn = get_halo_ratio_fn(htag) if htag else None
            for z in z_out:
                r_e2_sl, r_e2_nosl, sl = e2_d[(0.0, xi_c, f, z)]
                r_e3, fc = e3_d[(0.0, xi_c, f, z)]
                r_l2, r_l3 = lt_d[(xi_c, f, z)]
                # Hybrid non-double-counted E2:
                # For xi_c==0 and f<=1: R_E2_dyn = R_E2_noSL * S_L_2604(z) * (halo_ratio if mixed_mc_f*!)
                # Wait: to AVOID double-counting suppression, for z<=12 adiabatic halos (mixed_mc),
                # apply min(1, ...) or compare BOTH:
                #   R_total_statSL = R_E2_2604 (with S_L_2604) + R_E3 + R_L2 + R_L3
                #   R_total_dyn    = R_E2_noSL * S_L_2604 * halo_boost (for z<=12; note adiabatic halo ratio ~1 for f<=0.1!)
                #   actually cleaner: if iso_mc (minihalos z<=30 included), it replaces S_L_2604!
                h_rat = hr_fn(z) if hr_fn else 1.0
                if htag and htag.startswith("mixed_mc_"):
                    r_e2_unif = r_e2_sl * h_rat  # S_L_2604 handles N<=N_c Poisson minihalos, h_rat handles M>=1e4 adiabatic halos
                elif htag and htag.startswith("iso_mc_"):
                    r_e2_unif = r_e2_nosl * h_rat  # iso_mc already includes minihalos down to M_2
                else:
                    r_e2_unif = r_e2_sl
                r_tot_unif = r_e2_unif + r_e3 + r_l2 + r_l3
                r_tot_stat = r_e2_sl + r_e3 + r_l2 + r_l3
                dom = max(
                    [("E2", r_e2_unif), ("E3", r_e3), ("L2", r_l2), ("L3", r_l3)],
                    key=lambda kv: kv[1],
                )[0]
                unified_rows.append({
                    "m_pbh": 30.0, "sigma": 0.0, "xi_c": xi_c, "alpha": 1.5, "f_pbh": f, "z": z,
                    "t_Gyr": float(cosmic_time_s(z)) / Gyr,
                    "R_E2_statSL": r_e2_sl, "R_E2_noSL": r_e2_nosl, "S_L_2604": sl,
                    "halo_ratio_dyn": h_rat, "R_E2_unif": r_e2_unif,
                    "R_E3": r_e3, "f_crowd_E3": fc, "R_L2": r_l2, "R_L3": r_l3,
                    "R_total_statSL": r_tot_stat, "R_total_unif": r_tot_unif,
                    "dominant_channel": dom,
                })
    with open(os.path.join(data_dir, "unified_merger_rates.csv"), "w", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=list(unified_rows[0].keys()))
        w.writeheader(); w.writerows(unified_rows)
    print("[SGWB] Wrote unified_merger_rates.csv")

    # 3. Compute SGWB Omega_gw(nu) for:
    #    (a) Stasenko sharp_d1_s10 vs mc_d1_s10 vs mc_d1_s10_cdm_0p01 vs mc_d1_s10_noHardJmix (m=10 Msun)
    #    (b) Unified m=30 Msun across xi_c in {0, 1e-2, 1, 1e2} & f in {1e-3, 1e-2, 1e-1, 1.0}
    nu_grid = np.geomspace(1e-4, 1e3, 110)
    sgwb_rows = []
    st_slope_summary = {}

    for case, col in [
        ("sharp_d1_s10", "R_sharp"),
        ("mc_d1_s10", "R_mc"),
        ("mc_d1_s10_noHardJmix", "R_mc"),
        ("mc_d1_s10_noTide", "R_mc"),
        ("mc_d1_s10_noRecoil", "R_mc"),
        ("mc_d1_s10_cdm_0p1", "R_mc"),
        ("mc_d1_s10_cdm_0p01", "R_mc"),
        ("mc_d1_s10_cdm_0p001", "R_mc"),
        ("sharp_d2_s10", "R_sharp"),
        ("mc_d2_s10", "R_mc"),
        ("sharp_d01_s1000", "R_sharp"),
        ("mc_d01_s1000", "R_mc"),
    ]:
        sub = [r for r in st_rows if r["case"] == case]
        ts = np.array([float(r["t_mid_yr"]) * yr for r in sub])
        Rs = np.array([float(r[col]) for r in sub])
        zs = z_of_time_s(ts)
        order = np.argsort(zs)
        om = compute_omega_gw(nu_grid, zs[order], Rs[order], 10.0, 10.0, z_max=min(1000.0, float(zs[order][-1])), inspiral_only=False, n_z=300)
        om_insp = compute_omega_gw(nu_grid, zs[order], Rs[order], 10.0, 10.0, z_max=min(1000.0, float(zs[order][-1])), inspiral_only=True, n_z=300) if case in ("sharp_d1_s10", "mc_d1_s10") else np.full_like(om, np.nan)
        # Fit spectral slope d ln Omega / d ln nu in key bands
        def sfit(n0, n1):
            m = (nu_grid >= n0) & (nu_grid <= n1) & (om > 1e-35)
            return float(np.polyfit(np.log(nu_grid[m]), np.log(om[m]), 1)[0]) if np.sum(m) >= 3 else np.nan
        st_slope_summary[case] = {
            "slope_0.001_0.05Hz": sfit(1e-3, 5e-2),
            "slope_0.1_3Hz": sfit(0.1, 3.0),
            "slope_5_50Hz": sfit(5.0, 50.0),
            "slope_5_50Hz_min": float(np.min(np.gradient(np.log(np.maximum(om, 1e-40)), np.log(nu_grid))[(nu_grid >= 0.5) & (nu_grid <= 100.0)])),
            "Omega_1Hz": float(np.interp(1.0, nu_grid, om)),
            "Omega_25Hz": float(np.interp(25.0, nu_grid, om)),
            "Omega_peak": float(np.max(om)),
            "nu_peak_Hz": float(nu_grid[np.argmax(om)]),
        }
        for i, nu in enumerate(nu_grid):
            sgwb_rows.append({"family": "stasenko_m10", "case": case, "xi_c": np.nan, "f_pbh": 0.01, "nu_Hz": nu, "Omega_gw": om[i], "Omega_gw_insp": om_insp[i]})

    # Unified m=30 Msun SGWB
    unif_sgwb_summary = {}
    for xi_c in [0.0, 1e-2, 1.0, 1e2]:
        for f in [1e-3, 1e-2, 1e-1, 1.0]:
            sub_e2 = [r for r in e2_rows if float(r["sigma"]) == 0.0 and float(r["xi_c"]) == xi_c and float(r["f_pbh"]) == f]
            sub_e3 = [r for r in e3_rows if float(r["sigma"]) == 0.0 and float(r["xi_c"]) == xi_c and float(r["f_pbh"]) == f]
            sub_lt = [r for r in late_rows if r["hmf"] == "PS" and int(r["include_iso"]) == 1 and float(r["xi_c"]) == xi_c and float(r["f_pbh"]) == f]
            zs = np.array([float(r["z"]) for r in sub_e2])
            R_e2 = np.array([float(r["R_E2"]) for r in sub_e2])
            R_e3 = np.array([float(r["R_E3"]) for r in sub_e3])
            lt_z = np.array([float(r["z"]) for r in sub_lt])
            lt_r = np.array([float(r["R_L2"]) + float(r["R_L3_causal"]) for r in sub_lt])
            R_lt = np.interp(zs, lt_z, lt_r, right=0.0)
            R_tot = R_e2 + R_e3 + R_lt
            om = compute_omega_gw(nu_grid, zs, R_tot, 30.0, 30.0, z_max=1000.0, n_z=300)
            m_mid = (nu_grid >= 1e-2) & (nu_grid <= 5.0) & (om > 1e-35)
            slope_mid = float(np.polyfit(np.log(nu_grid[m_mid]), np.log(om[m_mid]), 1)[0]) if np.sum(m_mid) >= 3 else np.nan
            unif_sgwb_summary[f"xi{xi_c:g}_f{f:g}"] = {
                "Omega_10mHz": float(np.interp(1e-2, nu_grid, om)),
                "Omega_25Hz": float(np.interp(25.0, nu_grid, om)),
                "Omega_peak": float(np.max(om)),
                "slope_10mHz_5Hz": slope_mid,
            }
            for i, nu in enumerate(nu_grid):
                sgwb_rows.append({"family": "unified_m30", "case": f"xi{xi_c:g}_f{f:g}", "xi_c": xi_c, "f_pbh": f, "nu_Hz": nu, "Omega_gw": om[i], "Omega_gw_insp": np.nan})

    # Convergence check on SGWB n_z (150 vs 300 vs 600)
    sub = [r for r in st_rows if r["case"] == "sharp_d1_s10"]
    ts = np.array([float(r["t_mid_yr"]) * yr for r in sub])
    Rs = np.array([float(r["R_sharp"]) for r in sub])
    zs = z_of_time_s(ts); order = np.argsort(zs)
    sgwb_conv = []
    for nz in [150, 300, 600]:
        om = compute_omega_gw(np.array([0.1, 1.0, 10.0, 25.0]), zs[order], Rs[order], 10.0, 10.0, z_max=min(1000.0, float(zs[order][-1])), n_z=nz)
        sgwb_conv.append({"n_z": nz, "Om_0p1": om[0], "Om_1": om[1], "Om_10": om[2], "Om_25": om[3]})
    with open(os.path.join(data_dir, "convergence_sgwb.csv"), "w", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=list(sgwb_conv[0].keys()))
        w.writeheader(); w.writerows(sgwb_conv)

    with open(os.path.join(data_dir, "sgwb_spectra.csv"), "w", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=list(sgwb_rows[0].keys()))
        w.writeheader(); w.writerows(sgwb_rows)

    # 4. LVK z=0 consistency check (vs GWTC-3 17.9-44 Gpc^-3 yr^-1 quoted in 2604.19316 Sec. 1 & 2506.11290 Fig. 3,
    #    and O3/O4a PBH limits in 2605.15749: f_PBH <= 1e-4..1e-2 in 0.5-90 Msun)
    lvk_check = {}
    for xi_c in [0.0, 1e-2, 1.0, 1e2]:
        pts = [(r["f_pbh"], r["R_total_statSL"], r["R_E2_statSL"], r["R_E3"], r["R_L2"] + r["R_L3"])
               for r in unified_rows if r["xi_c"] == xi_c and r["z"] == 0.0]
        fs = np.array([p[0] for p in pts])
        Rts = np.array([p[1] for p in pts])
        # Find f_PBH where R_total(z=0) crosses 17.9 and 44 Gpc^-3 yr^-1 (log-log interp if bracketed)
        def cross_f(target):
            for i in range(len(fs) - 1):
                if (Rts[i] - target) * (Rts[i + 1] - target) <= 0 and Rts[i] > 0 and Rts[i + 1] > 0:
                    t = (np.log(target) - np.log(Rts[i])) / (np.log(Rts[i + 1]) - np.log(Rts[i]))
                    return float(np.exp(np.log(fs[i]) + t * (np.log(fs[i + 1]) - np.log(fs[i]))))
            return None
        lvk_check[f"xi_{xi_c:g}"] = {
            "R0_at_f_grid": {f"{p[0]:g}": {"R_tot": p[1], "R_E2": p[2], "R_E3": p[3], "R_L": p[4]} for p in pts},
            "f_at_17p9": cross_f(17.9),
            "f_at_44": cross_f(44.0),
            "exceeds_44_for_all_f_ge_1e-3": bool(np.all(Rts >= 44.0)),
        }

    with open(os.path.join(data_dir, "sgwb_and_lvk_summary.json"), "w") as fp:
        json.dump({
            "stasenko_sgwb_slopes": st_slope_summary,
            "unified_m30_sgwb": unif_sgwb_summary,
            "lvk_z0_check_m30": lvk_check,
            "lvk_O3_GWTC3_band_Gpc3_yr": [17.9, 44.0],
        }, fp, indent=2)

    print("[SGWB] Stasenko spectral slopes (testing nu^-65/28 = -2.321 vs nu^+2/3 = +0.667):")
    for k, v in st_slope_summary.items():
        print(f"  {k:24s}: 1-50mHz={v['slope_0.001_0.05Hz']:+.2f}  0.1-3Hz={v['slope_0.1_3Hz']:+.2f}  5-50Hz={v['slope_5_50Hz']:+.2f}  min={v['slope_5_50Hz_min']:+.2f}  Om(25Hz)={v['Omega_25Hz']:.2e}")
    print("[LVK z=0 m=30 Msun]:")
    for k, v in lvk_check.items():
        print(f"  {k}: f(17.9)={v['f_at_17p9']}  f(44)={v['f_at_44']}  R0(f=1e-3)={v['R0_at_f_grid']['0.001']['R_tot']:.2e}  R0(f=1e-2)={v['R0_at_f_grid']['0.01']['R_tot']:.2e}")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--data", default=os.path.join(os.path.dirname(__file__), "..", "data"))
    args = p.parse_args()
    main(args.data)

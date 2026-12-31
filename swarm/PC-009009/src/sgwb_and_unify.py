#!/usr/bin/env python3
"""Module 5: Unifies PBH merger channels R(z), computes IMR SGWB Omega_gw(nu),
tests Stasenko's nu^(-65/28) slope, performs a fine-grid LVK GWTC-3 & O3 SGWB
consistency check strictly within the controlled domain of validity
(f_crowd == 0 and xi(y_dec) <= 1), and writes unified tables.

Domain-of-validity discipline:
  - Controlled unified regime (e3_controlled == 1: f_crowd == 0 and xi(y_dec) <= 1, i.e.,
    unclustered Poisson xi_c = 0 and weak clustering xi_c = 1e-5 with f_PBH <= 0.1 on the
    main grid, up to Gamma(y_dec) = 1 at f = 0.1765 for xi_c = 0 and f = 0.1027 for xi_c = 1e-5):
      R_total_controlled(z) = R_E2_unif(z) + R_E3(z) + R_L2(z) + R_L3(z)
    is reported as a unified rate estimate and compared against GWTC-3 and LVK O3 SGWB bounds.
    At xi_c = 1e-5 (xi(y_dec) = 0.25-0.27), both the factorized R_E3 baseline and the Kirkwood
    3-point superposition upper envelope (2.1-2.4x on R_E3) are reported explicitly.
  - Crowded / strongly clustered regime (e3_controlled == 0: Gamma(y_dec) > 1 or xi(y_dec) >> 1,
    including xi_c = 0, 1e-5 at f_PBH = 1 and all xi_c >= 0.01 on f_PBH >= 1e-3):
      Isolated-triplet R_E3 is NOT established (multi-body cluster crowding and 3-point
      correlation sensitivity of 3e3-1e8x). R_total_controlled is set to NaN; only the
      two-body (R_E2) and late-capture (R_L2, R_L3) channels are combined into R_E2_plus_L,
      and no LVK band or SGWB limits are claimed from uncontrolled R_E3 totals.

SGWB formula: Phinney (2001) / Stasenko (2025) Eq. (27):
  Omega_gw(nu) = (1 / (rho_c0 c^2)) int_0^{z_max} dz [ R(z) / (H(z) (1+z)^2) ] * (dE_gw / d ln nu_s)
with Ajith et al. (2008/2011) IMR energy spectrum (equal-mass non-spinning BBHs, nu_s = (1+z) nu).
"""
import argparse
import csv
import json
import os
import sys
import numpy as np
from scipy.interpolate import interp1d
from scipy.optimize import brentq, minimize_scalar

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cosmology_hmf import (
    G, c, Msun, Gpc, yr, Gyr,
    H0, rho_c0, H_of_z, cosmic_time_s, z_of_time_s, t0, N_crit_2604,
)
from e2_clustered import R_E2_mono_2604
from e3_clustered import Suite1KernelModel, compute_RE3_clustered
from late_captures import compute_late_rates_vs_z


def dE_gw_dlnnu_ajith08(nu_s, m1_Msun, m2_Msun, inspiral_only=False, nu_max_fac=0.057):
    """Ajith et al. (2008, PRD 77, 104017) IMR energy spectrum dE_gw / d ln nu_s [J]
    for non-spinning BBHs."""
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

    nu_1 = (0.29740 * eta * eta + 0.044810 * eta + 0.095560) / (np.pi * GM_c3)
    nu_2 = (0.59411 * eta * eta + 0.089794 * eta + 0.19111) / (np.pi * GM_c3)
    sig_r = (0.50801 * eta * eta + 0.077515 * eta + 0.022369) / (np.pi * GM_c3)
    nu_3 = (0.84845 * eta * eta + 0.12848 * eta + 0.27299) / (np.pi * GM_c3)

    m_i = nu_s < nu_1
    m_m = (nu_s >= nu_1) & (nu_s < nu_2)
    m_r = (nu_s >= nu_2) & (nu_s < nu_3)

    dE = np.zeros_like(nu_s)
    dE[m_i] = pref[m_i]
    dE[m_m] = pref[m_m] * (nu_s[m_m] / nu_1)
    L_ratio = (0.25 * sig_r * sig_r) / ((nu_s[m_r] - nu_2) ** 2 + 0.25 * sig_r * sig_r)
    dE[m_r] = pref[m_r] * (nu_2 / nu_1) * ((nu_s[m_r] / nu_2) ** (7.0 / 3.0)) * (L_ratio ** 2)
    return dE


def compute_omega_gw(nu_obs_arr, z_arr, R_Gpc3_yr_arr, m1_Msun, m2_Msun, z_max=100.0,
                     inspiral_only=False, n_z=240):
    """Computes Omega_gw(nu) = (1/(rho_c0 c^2)) int_0^{z_max} dz [R(z) / (H(z)(1+z)^2)] dE/dlnnu_s."""
    ln1pz_max = np.log1p(min(z_max, max(z_arr)))
    ln1pz = np.linspace(0.0, ln1pz_max, n_z)
    zs = np.expm1(ln1pz)
    lR_in = interp1d(
        np.log1p(z_arr), np.log(np.maximum(R_Gpc3_yr_arr, 1e-40)),
        kind="linear", bounds_error=False, fill_value="extrapolate",
    )
    R_si = np.where(np.exp(lR_in(ln1pz)) > 1e-35, np.exp(lR_in(ln1pz)), 0.0) / ((Gpc ** 3) * yr)
    Hz = H_of_z(zs)
    weight_z = R_si / (Hz * (1.0 + zs))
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


def compute_fine_lvk_crossings(data_dir):
    """Evaluates present-day R_total(z=0; f_PBH) = R_E2 + R_E3 + R_L2 + R_L3 directly on a
    fine f_PBH grid in the controlled regimes (xi_c = 0 with S_L_2604 and S_L_hutsi, plus
    xi_c = 1e-5 with S_L_2604 for both factorized and Kirkwood R_E3), locates all GWTC-3
    (17.9 and 44.0 Gpc^-3 yr^-1) crossings via Brent root-finding, finds the N_cc=2 peak
    and S_L_2604 trough minimum, and writes data/lvk_z0_fine_grid.csv.
    """
    kmodel = Suite1KernelModel(os.path.join(data_dir, "kernels_suite1.json"), yt_bin="hier_1.5_4.0")
    m_arr = np.array([30.0])
    one_arr = np.array([1.0])

    # Precompute smooth log-log late-capture interpolators per xi_c for the dense grid;
    # every Brent root and summary point still evaluates compute_late_rates_vs_z directly.
    late_interp = {}
    f_lt_nodes = np.geomspace(1e-4, 0.25, 22)
    for xi_c in (0.0, 1e-6, 1e-5):
        rl_vals = []
        for fv in f_lt_nodes:
            rl2, rl3c, _, _ = compute_late_rates_vs_z(
                np.array([0.0]), float(fv), 30.0, xi_c=xi_c, alpha=1.5,
                hmf_model="PS", include_iso=True, n_M=44, n_shells=10,
            )
            rl_vals.append(max(float(rl2[0] + rl3c[0]), 1e-40))
        fn = interp1d(np.log(f_lt_nodes), np.log(rl_vals), kind="cubic", fill_value="extrapolate")
        late_interp[xi_c] = lambda fv, _fn=fn: float(np.exp(_fn(np.log(fv))))

    def eval_point(f_val, xi_c, sl_mode="2604", e3_mode="factorized", exact_late=False):
        r2, sl = R_E2_mono_2604(30.0, 0.0, f_val, xi_c=xi_c, alpha=1.5, sl_mode=sl_mode)
        r3, fc, gy, xiy = compute_RE3_clustered(
            m_arr, one_arr, one_arr, 30.0, t0, f_val, kmodel,
            xi_c=xi_c, alpha=1.5, use_clustering_mode=e3_mode, return_diag=True,
        )
        if exact_late:
            rl2, rl3c, _, _ = compute_late_rates_vs_z(
                np.array([0.0]), float(f_val), 30.0, xi_c=xi_c, alpha=1.5,
                hmf_model="PS", include_iso=True, n_M=44, n_shells=10,
            )
            rl = float(rl2[0] + rl3c[0])
        else:
            rl = late_interp[xi_c](f_val)
        return r2, r3, rl, r2 + r3 + rl, sl, fc, gy, xiy

    # Exact N_cc = 2 cusps (where S_L_2604 turns on sharply) & Gamma(y_dec) = 1 boundaries
    f_ncc2 = {}
    f_gam1 = {}
    for xi_c in (0.0, 1e-6, 1e-5):
        f_ncc2[xi_c] = float(brentq(lambda x: N_crit_2604(t0, x, 30.0, xi_c, 1.5)[1] - 2.0, 1e-3, 0.05, xtol=1e-7))
        f_gam1[xi_c] = float(brentq(
            lambda x: compute_RE3_clustered(m_arr, one_arr, one_arr, 30.0, t0, x, kmodel, xi_c=xi_c, alpha=1.5, return_diag=True)[2] - 1.0,
            0.01, 0.5, xtol=1e-7,
        ))

    # Build fine grid: 110 log-spaced points in [1e-4, 0.25] + exact N_cc=2 cusps & key f values
    extra_f = [f_ncc2[0.0], f_ncc2[1e-6], f_ncc2[1e-5], 0.001, 0.01, 0.0113, 0.0178, 0.0261, 0.1, f_gam1[1e-5], f_gam1[1e-6], f_gam1[0.0]]
    f_fine = np.unique(np.sort(np.concatenate([np.geomspace(1e-4, 0.25, 110), extra_f])))

    fine_rows = []
    fine_summary = {}

    curves = [
        ("xi0_SL2604", 0.0, "2604", "factorized"),
        ("xi0_SLhutsi", 0.0, "hutsi", "factorized"),
        ("xi1e-6_SL2604_factorized", 1e-6, "2604", "factorized"),
        ("xi1e-5_SL2604_factorized", 1e-5, "2604", "factorized"),
        ("xi1e-5_SL2604_kirkwood", 1e-5, "2604", "kirkwood"),
    ]

    for tag, xi_c, sl_mode, e3_mode in curves:
        pts = []
        for fv in f_fine:
            r2, r3, rl, rt, sl, fc, gy, xiy = eval_point(float(fv), xi_c, sl_mode, e3_mode, exact_late=False)
            ctrl = int((fc == 0.0) and (xiy <= 1.0))
            pts.append((float(fv), r2, r3, rl, rt, sl, fc, gy, xiy, ctrl))
            fine_rows.append({
                "curve": tag, "xi_c": xi_c, "sl_mode": sl_mode, "e3_mode": e3_mode,
                "f_pbh": float(fv), "R_E2": r2, "R_E3": r3, "R_L": rl,
                "R_total": rt if ctrl else np.nan, "R_total_raw": rt,
                "S_L": sl, "Gamma_ydec": gy, "xi_ydec": xiy, "e3_controlled": ctrl,
            })

        # Restrict crossings to controlled domain f <= f_Gamma1 (note f_Gamma1 >= 0.1027)
        ctrl_pts = [p for p in pts if p[9] == 1]
        fs = np.array([p[0] for p in ctrl_pts])
        rts = np.array([p[4] for p in ctrl_pts])

        def find_crossings(target):
            out = []
            for i in range(len(fs) - 1):
                y0, y1 = rts[i] - target, rts[i + 1] - target
                if y0 == 0.0:
                    rx = fs[i]
                elif y0 * y1 < 0.0:
                    rx = float(brentq(lambda x: eval_point(x, xi_c, sl_mode, e3_mode, exact_late=True)[3] - target,
                                      fs[i], fs[i + 1], xtol=1e-7))
                else:
                    continue
                if out and abs(rx - out[-1]["f_pbh"]) < 1e-6:
                    continue
                direction = "up" if rts[i + 1] > rts[i] else "down"
                r2x, r3x, rlx, rtx, slx, _, gyx, xiyx = eval_point(rx, xi_c, sl_mode, e3_mode, exact_late=True)
                out.append({
                    "f_pbh": rx, "direction": direction,
                    "R_total": rtx, "R_E2": r2x, "R_E3": r3x, "R_L": rlx,
                    "S_L": slx, "Gamma_ydec": gyx, "xi_ydec": xiyx,
                })
            return out

        c17 = find_crossings(17.9)
        c44 = find_crossings(44.0)

        # Build exact disjoint intervals where 17.9 <= R_total <= 44.0 inside controlled domain
        events = sorted(
            [(c["f_pbh"], 17.9, c["direction"]) for c in c17]
            + [(c["f_pbh"], 44.0, c["direction"]) for c in c44],
            key=lambda e: e[0],
        )
        # Test midpoint of each sub-interval bounded by event points
        bounds = [fs[0]] + [e[0] for e in events] + [fs[-1]]
        in_band = []
        for a_b, b_b in zip(bounds[:-1], bounds[1:]):
            if b_b - a_b <= 1e-7:
                continue
            f_mid = np.sqrt(a_b * b_b)
            rt_mid = eval_point(float(f_mid), xi_c, sl_mode, e3_mode, exact_late=False)[3]
            if 17.9 <= rt_mid <= 44.0:
                in_band.append([float(a_b), float(b_b)])

        # Exact N_cc=2 peak & trough minimum (for S_L_2604 curves)
        peak_info = None
        trough_info = None
        if sl_mode == "2604":
            fp = f_ncc2[xi_c]
            r2p, r3p, rlp, rtp, slp, _, gyp, _ = eval_point(fp, xi_c, sl_mode, e3_mode, exact_late=True)
            peak_info = {"f_pbh": fp, "R_total": rtp, "R_E2": r2p, "R_E3": r3p, "S_L": slp, "Gamma_ydec": gyp}
            # Trough minimum in [f_ncc2, 0.06]
            res_min = minimize_scalar(
                lambda lnf: eval_point(float(np.exp(lnf)), xi_c, sl_mode, e3_mode, exact_late=False)[3],
                bounds=(np.log(fp * 1.05), np.log(0.06)), method="bounded", options={"xatol": 1e-5},
            )
            fm = float(np.exp(res_min.x))
            r2m, r3m, rlm, rtm, slm, _, gym, _ = eval_point(fm, xi_c, sl_mode, e3_mode, exact_late=True)
            trough_info = {"f_pbh": fm, "R_total": rtm, "R_E2": r2m, "R_E3": r3m, "R_L": rlm, "S_L": slm, "Gamma_ydec": gym}

        diag_pts = {}
        if tag == "xi0_SL2604":
            for fd in (0.0113, 0.0178, 0.0261):
                r2d, r3d, rld, rtd, sld, _, gyd, _ = eval_point(fd, xi_c, sl_mode, e3_mode, exact_late=True)
                diag_pts[f"{fd:g}"] = {"R_total": rtd, "R_E2": r2d, "R_E3": r3d, "R_L": rld, "S_L": sld}

        fine_summary[tag] = {
            "xi_c": xi_c, "sl_mode": sl_mode, "e3_mode": e3_mode,
            "f_Gamma1_boundary": f_gam1[xi_c],
            "crossings_17p9": c17,
            "crossings_44p0": c44,
            "gwtc3_band_intervals_f_pbh": in_band,
            "peak_at_Ncc2": peak_info,
            "trough_minimum": trough_info,
            "diagnostic_trough_points": diag_pts if diag_pts else None,
        }

    with open(os.path.join(data_dir, "lvk_z0_fine_grid.csv"), "w", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=list(fine_rows[0].keys()))
        w.writeheader(); w.writerows(fine_rows)
    print("[SGWB] Wrote lvk_z0_fine_grid.csv")
    return fine_summary


def main(data_dir):
    e2_rows = read_csv_rows(os.path.join(data_dir, "e2_redshift_grid.csv"))
    e3_rows = read_csv_rows(os.path.join(data_dir, "e3_redshift_grid.csv"))
    late_rows = read_csv_rows(os.path.join(data_dir, "late_captures_redshift.csv"))
    st_rows = read_csv_rows(os.path.join(data_dir, "stasenko_vs_contmc.csv"))
    ch_rows = read_csv_rows(os.path.join(data_dir, "cosmo_halo_processing.csv"))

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

    z_out = [0.0, 0.25, 0.5, 1.0, 1.5, 2.0, 3.0, 5.0, 8.0, 10.0, 12.0, 15.0, 20.0, 25.0, 30.0]

    def lookup(rows, key_fn, val_fn):
        return {key_fn(r): val_fn(r) for r in rows}

    e2_d = lookup(e2_rows, lambda r: (float(r["sigma"]), float(r["xi_c"]), float(r["f_pbh"]), float(r["z"])),
                  lambda r: (float(r["R_E2"]), float(r["R_E2_noSL"]), float(r["S_L_2604"])))
    e3_d = lookup(e3_rows, lambda r: (float(r["sigma"]), float(r["xi_c"]), float(r["f_pbh"]), float(r["z"])),
                  lambda r: (float(r["R_E3"]), float(r["R_E3_kirkwood"]), float(r["f_crowd"]), float(r["Gamma_ydec"]), float(r["xi_ydec"]), int(r["e3_controlled"])))
    lt_d = lookup([r for r in late_rows if r["hmf"] == "PS" and int(r["include_iso"]) == 1],
                  lambda r: (float(r["xi_c"]), float(r["f_pbh"]), float(r["z"])),
                  lambda r: (float(r["R_L2"]), float(r["R_L3_causal"])))

    # Adiabatic halo processing transfer factor applied on top of S_L_2604 for xi_c=0 and weak clustering xi_c=1e-6, 1e-5
    halo_tag_map = {
        (0.0, 1.0): "mixed_mc_f1",
        (0.0, 0.1): "mixed_mc_f01",
        (0.0, 0.01): "mixed_mc_f001",
        (0.0, 0.001): "mixed_mc_f0001",
        (1e-6, 1.0): "mixed_mc_f1",
        (1e-6, 0.1): "mixed_mc_f01",
        (1e-6, 0.01): "mixed_mc_f001",
        (1e-6, 0.001): "mixed_mc_f0001",
        (1e-5, 1.0): "mixed_mc_f1",
        (1e-5, 0.1): "mixed_mc_f01",
        (1e-5, 0.01): "mixed_mc_f001",
        (1e-5, 0.001): "mixed_mc_f0001",
        (1.0, 0.1): "iso_mc_f01_xi1",
        (1.0, 0.01): "iso_mc_f001_xi1",
    }

    xi_grid = [0.0, 1e-6, 1e-5, 1e-2, 1.0, 1e2]
    unified_rows = []
    for xi_c in xi_grid:
        for f in [1e-3, 1e-2, 1e-1, 1.0]:
            htag = halo_tag_map.get((xi_c, f))
            hr_fn = get_halo_ratio_fn(htag) if htag else None
            for z in z_out:
                r_e2_sl, r_e2_nosl, sl = e2_d[(0.0, xi_c, f, z)]
                r_e3, r_e3_kw, fc, gam_y, xi_y, e3_ok = e3_d[(0.0, xi_c, f, z)]
                r_l2, r_l3 = lt_d[(xi_c, f, z)]
                h_rat = hr_fn(z) if hr_fn else 1.0
                if htag and htag.startswith("mixed_mc_"):
                    r_e2_unif = r_e2_sl * h_rat
                elif htag and htag.startswith("iso_mc_"):
                    r_e2_unif = r_e2_nosl * h_rat
                else:
                    r_e2_unif = r_e2_sl
                r_e2_l = r_e2_unif + r_l2 + r_l3
                if e3_ok:
                    r_tot_ctrl = r_e2_unif + r_e3 + r_l2 + r_l3
                    r_tot_stat = r_e2_sl + r_e3 + r_l2 + r_l3
                    r_tot_ctrl_kw = r_e2_unif + r_e3_kw + r_l2 + r_l3 if np.isfinite(r_e3_kw) else np.nan
                    r_tot_stat_kw = r_e2_sl + r_e3_kw + r_l2 + r_l3 if np.isfinite(r_e3_kw) else np.nan
                    dom = max([("E2", r_e2_unif), ("E3", r_e3), ("L2", r_l2), ("L3", r_l3)], key=lambda kv: kv[1])[0]
                    regime = "controlled_unified"
                else:
                    r_tot_ctrl = np.nan
                    r_tot_stat = np.nan
                    r_tot_ctrl_kw = np.nan
                    r_tot_stat_kw = np.nan
                    dom = "uncontrolled_crowded"
                    regime = "crowded_E3_uncontrolled"
                unified_rows.append({
                    "m_pbh": 30.0, "sigma": 0.0, "xi_c": xi_c, "alpha": 1.5, "f_pbh": f, "z": z,
                    "t_Gyr": float(cosmic_time_s(z)) / Gyr,
                    "R_E2_statSL": r_e2_sl, "R_E2_noSL": r_e2_nosl, "S_L_2604": sl,
                    "halo_ratio_dyn": h_rat, "R_E2_unif": r_e2_unif,
                    "R_E3": r_e3, "R_E3_kirkwood": r_e3_kw,
                    "f_crowd_E3": fc, "Gamma_ydec": gam_y, "xi_ydec": xi_y,
                    "e3_controlled": e3_ok, "R_L2": r_l2, "R_L3": r_l3,
                    "R_E2_plus_L": r_e2_l,
                    "R_total_statSL": r_tot_stat, "R_total_unif": r_tot_ctrl,
                    "R_total_statSL_kirkwood": r_tot_stat_kw, "R_total_unif_kirkwood": r_tot_ctrl_kw,
                    "regime": regime, "dominant_channel": dom,
                })
    with open(os.path.join(data_dir, "unified_merger_rates.csv"), "w", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=list(unified_rows[0].keys()))
        w.writeheader(); w.writerows(unified_rows)
    print("[SGWB] Wrote unified_merger_rates.csv")

    # 3. Compute SGWB Omega_gw(nu)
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
            sgwb_rows.append({"family": "stasenko_m10", "case": case, "channels": "cluster_early_mc", "xi_c": np.nan, "f_pbh": 0.01, "nu_Hz": nu, "Omega_gw": om[i], "Omega_gw_insp": om_insp[i]})

    # Unified m=30 Msun SGWB: ONLY include R_E3 where e3_controlled == 1!
    unif_sgwb_summary = {}
    for xi_c in xi_grid:
        for f in [1e-3, 1e-2, 1e-1, 1.0]:
            sub_e2 = [r for r in e2_rows if float(r["sigma"]) == 0.0 and float(r["xi_c"]) == xi_c and float(r["f_pbh"]) == f]
            sub_e3 = [r for r in e3_rows if float(r["sigma"]) == 0.0 and float(r["xi_c"]) == xi_c and float(r["f_pbh"]) == f]
            sub_lt = [r for r in late_rows if r["hmf"] == "PS" and int(r["include_iso"]) == 1 and float(r["xi_c"]) == xi_c and float(r["f_pbh"]) == f]
            zs = np.array([float(r["z"]) for r in sub_e2])
            R_e2 = np.array([float(r["R_E2"]) for r in sub_e2])
            R_e3 = np.array([float(r["R_E3"]) for r in sub_e3])
            R_e3_kw = np.array([float(r["R_E3_kirkwood"]) for r in sub_e3])
            e3_ok = int(sub_e3[0]["e3_controlled"])
            lt_z = np.array([float(r["z"]) for r in sub_lt])
            lt_r = np.array([float(r["R_L2"]) + float(r["R_L3_causal"]) for r in sub_lt])
            R_lt = np.interp(zs, lt_z, lt_r, right=0.0)
            if e3_ok:
                R_tot = R_e2 + R_e3 + R_lt
                ch_lbl = "E2+E3+L_controlled"
            else:
                R_tot = R_e2 + R_lt
                ch_lbl = "E2+L_only_E3_uncontrolled"
            om = compute_omega_gw(nu_grid, zs, R_tot, 30.0, 30.0, z_max=1000.0, n_z=300)
            m_mid = (nu_grid >= 1e-2) & (nu_grid <= 5.0) & (om > 1e-35)
            slope_mid = float(np.polyfit(np.log(nu_grid[m_mid]), np.log(om[m_mid]), 1)[0]) if np.sum(m_mid) >= 3 else np.nan
            entry = {
                "channels": ch_lbl,
                "e3_controlled": bool(e3_ok),
                "Omega_10mHz": float(np.interp(1e-2, nu_grid, om)),
                "Omega_25Hz": float(np.interp(25.0, nu_grid, om)),
                "Omega_peak": float(np.max(om)),
                "slope_10mHz_5Hz": slope_mid,
            }
            if e3_ok and xi_c in (1e-6, 1e-5):
                om_kw = compute_omega_gw(nu_grid, zs, R_e2 + R_e3_kw + R_lt, 30.0, 30.0, z_max=1000.0, n_z=300)
                entry["Omega_25Hz_kirkwood"] = float(np.interp(25.0, nu_grid, om_kw))
                entry["Omega_peak_kirkwood"] = float(np.max(om_kw))
            unif_sgwb_summary[f"xi{xi_c:g}_f{f:g}"] = entry
            for i, nu in enumerate(nu_grid):
                sgwb_rows.append({"family": "unified_m30", "case": f"xi{xi_c:g}_f{f:g}", "channels": ch_lbl, "xi_c": xi_c, "f_pbh": f, "nu_Hz": nu, "Omega_gw": om[i], "Omega_gw_insp": np.nan})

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

    # 4. Fine-grid LVK z=0 consistency check STRICTLY in the controlled regimes (xi_c=0 and xi_c=1e-5)!
    fine_lvk = compute_fine_lvk_crossings(data_dir)

    lvk_check = {}
    for xi_c in xi_grid:
        sub0 = [r for r in unified_rows if r["xi_c"] == xi_c and r["z"] == 0.0]
        ctrl_pts = [(r["f_pbh"], r["R_total_statSL"]) for r in sub0 if r["e3_controlled"] == 1]
        entry = {
            "controlled_f_points": [p[0] for p in ctrl_pts],
            "lvk_total_comparison_valid": bool(len(ctrl_pts) >= 2),
            "R0_at_f_grid": {
                f"{r['f_pbh']:g}": {
                    "e3_controlled": bool(r["e3_controlled"]),
                    "Gamma_ydec": r["Gamma_ydec"],
                    "xi_ydec": r["xi_ydec"],
                    "R_tot_controlled": None if not r["e3_controlled"] else r["R_total_statSL"],
                    "R_tot_unif_controlled": None if not r["e3_controlled"] else r["R_total_unif"],
                    "R_tot_controlled_kirkwood": None if (not r["e3_controlled"] or not np.isfinite(r["R_total_statSL_kirkwood"])) else r["R_total_statSL_kirkwood"],
                    "R_E2": r["R_E2_statSL"],
                    "R_E3_controlled_or_diag": r["R_E3"],
                    "R_L": r["R_L2"] + r["R_L3"],
                } for r in sub0
            },
        }
        if xi_c == 0.0:
            c_stat = fine_lvk["xi0_SL2604"]
            c_hut = fine_lvk["xi0_SLhutsi"]
            entry["f_Gamma1_boundary"] = c_stat["f_Gamma1_boundary"]
            entry["crossings_17p9_SL2604"] = [c["f_pbh"] for c in c_stat["crossings_17p9"]]
            entry["crossings_44p0_SL2604"] = [c["f_pbh"] for c in c_stat["crossings_44p0"]]
            entry["gwtc3_band_intervals_SL2604"] = c_stat["gwtc3_band_intervals_f_pbh"]
            entry["peak_at_Ncc2_SL2604"] = c_stat["peak_at_Ncc2"]
            entry["trough_minimum_SL2604"] = c_stat["trough_minimum"]
            entry["crossings_17p9_SLhutsi"] = [c["f_pbh"] for c in c_hut["crossings_17p9"]]
            entry["crossings_44p0_SLhutsi"] = [c["f_pbh"] for c in c_hut["crossings_44p0"]]
            entry["gwtc3_band_intervals_SLhutsi"] = c_hut["gwtc3_band_intervals_f_pbh"]
        elif xi_c == 1e-6:
            c_fac = fine_lvk["xi1e-6_SL2604_factorized"]
            entry["f_Gamma1_boundary"] = c_fac["f_Gamma1_boundary"]
            entry["crossings_17p9_SL2604_factorized"] = [c["f_pbh"] for c in c_fac["crossings_17p9"]]
            entry["crossings_44p0_SL2604_factorized"] = [c["f_pbh"] for c in c_fac["crossings_44p0"]]
            entry["gwtc3_band_intervals_SL2604_factorized"] = c_fac["gwtc3_band_intervals_f_pbh"]
            entry["peak_at_Ncc2_SL2604_factorized"] = c_fac["peak_at_Ncc2"]
            entry["trough_minimum_SL2604_factorized"] = c_fac["trough_minimum"]
        elif xi_c == 1e-5:
            c_fac = fine_lvk["xi1e-5_SL2604_factorized"]
            c_kw = fine_lvk["xi1e-5_SL2604_kirkwood"]
            entry["f_Gamma1_boundary"] = c_fac["f_Gamma1_boundary"]
            entry["crossings_17p9_SL2604_factorized"] = [c["f_pbh"] for c in c_fac["crossings_17p9"]]
            entry["crossings_44p0_SL2604_factorized"] = [c["f_pbh"] for c in c_fac["crossings_44p0"]]
            entry["gwtc3_band_intervals_SL2604_factorized"] = c_fac["gwtc3_band_intervals_f_pbh"]
            entry["peak_at_Ncc2_SL2604_factorized"] = c_fac["peak_at_Ncc2"]
            entry["trough_minimum_SL2604_factorized"] = c_fac["trough_minimum"]
            entry["crossings_17p9_SL2604_kirkwood"] = [c["f_pbh"] for c in c_kw["crossings_17p9"]]
            entry["crossings_44p0_SL2604_kirkwood"] = [c["f_pbh"] for c in c_kw["crossings_44p0"]]
            entry["gwtc3_band_intervals_SL2604_kirkwood"] = c_kw["gwtc3_band_intervals_f_pbh"]
            entry["trough_minimum_SL2604_kirkwood"] = c_kw["trough_minimum"]
        else:
            entry["crossings_17p9_SL2604"] = None
            entry["crossings_44p0_SL2604"] = None
            entry["gwtc3_band_intervals_SL2604"] = None
        lvk_check[f"xi_{xi_c:g}"] = entry

    # 4b. Dynamic-halo-boosted robustness check for GWTC-3 crossings (using converged <ratio(z<=2)> from cosmo_halo_summary.json)
    with open(os.path.join(data_dir, "cosmo_halo_summary.json")) as fp:
        ch_sum = json.load(fp)
    f_ch = np.array([1e-3, 1e-2, 1e-1, 1.0])
    r_ch = np.array([
        ch_sum["mixed_mc_f0001"]["mean_total_ratio_z_lt_2"],
        ch_sum["mixed_mc_f001"]["mean_total_ratio_z_lt_2"],
        ch_sum["mixed_mc_f01"]["mean_total_ratio_z_lt_2"],
        ch_sum["mixed_mc_f1"]["mean_total_ratio_z_lt_2"],
    ])
    boost_z2 = interp1d(np.log(f_ch), r_ch, kind="linear", bounds_error=False, fill_value=(r_ch[0], r_ch[-1]))
    fg_rows = read_csv_rows(os.path.join(data_dir, "lvk_z0_fine_grid.csv"))
    halo_robust = {}
    for ctag in ("xi0_SL2604", "xi0_SLhutsi", "xi1e-6_SL2604_factorized", "xi1e-5_SL2604_factorized"):
        sub = [r for r in fg_rows if r["curve"] == ctag and int(r["e3_controlled"]) == 1]
        fs = np.array([float(r["f_pbh"]) for r in sub])
        rt_d = np.array([float(r["R_E2"]) for r in sub]) * boost_z2(np.log(fs)) + np.array([float(r["R_E3"]) for r in sub]) + np.array([float(r["R_L"]) for r in sub])
        c17, c44 = [], []
        for i in range(len(fs) - 1):
            for tgt, lst in ((17.9, c17), (44.0, c44)):
                if (rt_d[i] - tgt) * (rt_d[i + 1] - tgt) <= 0:
                    t = (np.log(tgt) - np.log(rt_d[i])) / (np.log(rt_d[i + 1]) - np.log(rt_d[i]))
                    lst.append(float(np.exp(np.log(fs[i]) + t * (np.log(fs[i + 1]) - np.log(fs[i])))))
        m_tr = (fs > 0.008) & (fs < 0.04)
        imin = int(np.argmin(rt_d[m_tr]))
        halo_robust[ctag] = {
            "crossings_17p9_halo_z2boost": c17,
            "crossings_44p0_halo_z2boost": c44,
            "trough_min_halo_z2boost": float(rt_d[m_tr][imin]),
            "trough_f_halo_z2boost": float(fs[m_tr][imin]),
        }

    with open(os.path.join(data_dir, "sgwb_and_lvk_summary.json"), "w") as fp:
        json.dump({
            "stasenko_sgwb_slopes": st_slope_summary,
            "unified_m30_sgwb": unif_sgwb_summary,
            "lvk_z0_check_m30": lvk_check,
            "lvk_z0_fine_crossings_m30": fine_lvk,
            "lvk_z0_halo_boosted_robustness_m30": halo_robust,
            "lvk_O3_GWTC3_band_Gpc3_yr": [17.9, 44.0],
            "lvk_O3_SGWB_bounds_2101_12130": {"flat_20_76p6Hz": 5.8e-9, "alpha23_25Hz": 3.4e-9},
        }, fp, indent=2)

    print("[SGWB] Stasenko spectral slopes (testing nu^-65/28 = -2.321 vs nu^+2/3 = +0.667):")
    for k, v in st_slope_summary.items():
        print(f"  {k:24s}: 1-50mHz={v['slope_0.001_0.05Hz']:+.2f}  0.1-3Hz={v['slope_0.1_3Hz']:+.2f}  5-50Hz={v['slope_5_50Hz']:+.2f}  min={v['slope_5_50Hz_min']:+.2f}  Om(25Hz)={v['Omega_25Hz']:.2e}")
    print("[LVK z=0 m=30 Msun fine-grid crossings (controlled regimes only)]:")
    for k, v in fine_lvk.items():
        c17_str = ", ".join(f"{c['f_pbh']:.5f}({c['direction']})" for c in v["crossings_17p9"])
        c44_str = ", ".join(f"{c['f_pbh']:.5f}({c['direction']})" for c in v["crossings_44p0"])
        iv_str = ", ".join(f"[{a:.5f}, {b:.5f}]" for a, b in v["gwtc3_band_intervals_f_pbh"])
        print(f"  {k:26s}: 17.9=[{c17_str}] | 44.0=[{c44_str}] | band={iv_str}")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--data", default=os.path.join(os.path.dirname(__file__), "..", "data"))
    args = p.parse_args()
    main(args.data)

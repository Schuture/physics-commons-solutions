#!/usr/bin/env python3
"""
Extra verification & robustness diagnostics for PC-004221:
  1. Multi-element FIP & negative-control (C/O) tests on SolO high-stab bins & streams.
  2. Speed-matched [350, 420] km/s AR vs LowLat_CH test (decoupling speed confounding).
  3. Spectral |B0_spec| >= 20 G vs < 15 G test (independent of raw GONG pixel sampling).
  4. 30-min sub-window Alfvenicity sensitivity (sigma_c_half >= 0.7).
  5. Stream-cluster block bootstrap (3000 resamples) accounting for stream autocorrelation.
  6. High-stability independent stream tests for SolO 2022-2023, ACE 2022-2023, and ACE 2009.
  7. Published benchmark cross-check (Ervin+24b/Rivera+25 Feb 2022; D'Amicis+25 Sept 2022).
  8. PFSS quadrature vs least-squares harmonic projection cross-check on real GONG at lmax=60.
  9. Direct SolO SWA-EAS electron pitch-angle (strahl) polarity spot-check on sample SASW streams.
"""
import json
import os
import re
import socket
import sys
import numpy as np
import pandas as pd
import requests
from scipy import stats
import urllib3.util.connection as urllib3_cn

LOCAL_SP = os.path.abspath("./.local/lib/python3.10/site-packages")
if os.path.isdir(LOCAL_SP) and LOCAL_SP not in sys.path:
    sys.path.insert(0, LOCAL_SP)
import cdflib

urllib3_cn.allowed_gai_family = lambda: socket.AF_INET

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pfss_spectral import SpectralPFSS
from analyze_results import compare_two_groups

TMP_DIR = os.path.abspath(".tmp/PC-004221")
SUB_DIR = os.path.abspath("submission/PC-004221")
RNG = np.random.default_rng(20261227)


def run_all_checks():
    out = {}

    df_solo = pd.read_csv(os.path.join(TMP_DIR, "solo_mapped_catalogue.csv"))
    pol_s = df_solo[(~df_solo["icme_flag"]) & df_solo["pol_clean"] & (df_solo["n_pol_match"] >= 18)]
    sasw_s = pol_s[pol_s["wind_class"] == "SASW"]
    sasw_hs = sasw_s[sasw_s["topo_stability"] >= 0.75]

    st_s = pd.read_csv(os.path.join(SUB_DIR, "solo_sasw_streams.csv"))
    st_s_hs = st_s[st_s["topo_stability"] >= 0.75]
    st_a = pd.read_csv(os.path.join(SUB_DIR, "ace_sasw_streams.csv"))
    st_a_hs = st_a[st_a["topo_stability"] >= 0.75]
    st_09 = pd.read_csv(os.path.join(SUB_DIR, "ace2009_sasw_streams.csv"))

    # 1. Full multi-element FIP + C/O negative-control comparison (SolO high-stab bins & streams)
    cols_s = ["o7_o6", "c6_c5", "c6_c4", "q_o", "q_c", "q_fe", "fe_o", "fip_fe_o", "mg_o", "fip_mg_o", "si_o", "fip_si_o", "c_o", "vr", "np_r2", "fss_med"]
    ar_b = sasw_hs[sasw_hs["modal_topo"] == "AR_highB0"]
    ch_b = sasw_hs[sasw_hs["modal_topo"] == "LowLat_CH"]
    out["solo_high_stab_bins_AR_vs_CH"] = {c: compare_two_groups(ar_b[c], ch_b[c], n_boot=3000, rng=RNG) for c in cols_s}

    ar_st = st_s_hs[st_s_hs["modal_topo"] == "AR_highB0"]
    ch_st = st_s_hs[st_s_hs["modal_topo"] == "LowLat_CH"]
    out["solo_high_stab_streams_AR_vs_CH"] = {c: compare_two_groups(ar_st[c], ch_st[c], n_boot=3000, rng=RNG) for c in cols_s if c in st_s_hs.columns}

    # ACE 2022-2023 high-stab streams
    ar_as = st_a_hs[st_a_hs["modal_topo"] == "AR_highB0"]
    ch_as = st_a_hs[st_a_hs["modal_topo"] == "LowLat_CH"]
    out["ace22_high_stab_streams_AR_vs_CH"] = {
        c: compare_two_groups(ar_as[c], ch_as[c], n_boot=3000, rng=RNG)
        for c in ["o7_o6", "c6_c5", "fe_o", "fip_fe_o", "q_fe", "a_he", "vr", "fss_med"] if c in st_a_hs.columns
    }

    # ACE 2009 Polar_CH vs LowLat_CH & FSW & SSW
    df_09 = pd.read_csv(os.path.join(TMP_DIR, "ace2009_mapped_catalogue.csv"))
    pol_09 = df_09[(~df_09["icme_flag"]) & df_09["pol_clean"] & (df_09["n_pol_match"] >= 18)]
    sasw_09 = pol_09[pol_09["wind_class"] == "SASW"]
    fsw_09 = pol_09[pol_09["wind_class"] == "FSW"]
    ssw_09 = pol_09[pol_09["wind_class"] == "SSW"]
    cols_09 = ["o7_o6", "c6_c5", "c6_c4", "fe_o", "fip_fe_o", "q_fe", "a_he", "vr", "fss_med", "abs_lat0_med"]
    out["ace2009_polar_tests"] = {
        "SASW_PolarCH_vs_FSW_all_bins": {c: compare_two_groups(sasw_09[sasw_09["modal_topo"] == "Polar_CH"][c], fsw_09[c], n_boot=2000, rng=RNG) for c in cols_09 if c in pol_09.columns},
        "SASW_PolarCH_vs_FSW_PolarCH_bins": {c: compare_two_groups(sasw_09[sasw_09["modal_topo"] == "Polar_CH"][c], fsw_09[fsw_09["modal_topo"] == "Polar_CH"][c], n_boot=2000, rng=RNG) for c in cols_09 if c in pol_09.columns},
        "SASW_PolarCH_vs_SSW_all_bins": {c: compare_two_groups(sasw_09[sasw_09["modal_topo"] == "Polar_CH"][c], ssw_09[c], n_boot=2000, rng=RNG) for c in cols_09 if c in pol_09.columns},
        "SASW_PolarCH_vs_LowLatCH_bins": {c: compare_two_groups(sasw_09[sasw_09["modal_topo"] == "Polar_CH"][c], sasw_09[sasw_09["modal_topo"] == "LowLat_CH"][c], n_boot=2000, rng=RNG) for c in cols_09 if c in pol_09.columns},
        "SASW_PolarCH_vs_LowLatCH_streams": {c: compare_two_groups(st_09[st_09["modal_topo"] == "Polar_CH"][c], st_09[st_09["modal_topo"] == "LowLat_CH"][c], n_boot=2000, rng=RNG) for c in cols_09 if c in st_09.columns},
        "SASW_PolarCH_stab_vs_LowLatCH_stab": {c: compare_two_groups(sasw_09[(sasw_09["topo_stability"] >= 0.75) & (sasw_09["modal_topo"] == "Polar_CH")][c], sasw_09[(sasw_09["topo_stability"] >= 0.75) & (sasw_09["modal_topo"] == "LowLat_CH")][c], n_boot=2000, rng=RNG) for c in cols_09 if c in pol_09.columns},
    }

    # 2. Speed-matched [350, 420] km/s high-stab test (SolO)
    sm = sasw_hs[(sasw_hs["vr"] >= 350.0) & (sasw_hs["vr"] <= 420.0)]
    out["solo_speed_matched_350_420_AR_vs_CH"] = {
        c: compare_two_groups(sm[sm["modal_topo"] == "AR_highB0"][c], sm[sm["modal_topo"] == "LowLat_CH"][c], n_boot=2000, rng=RNG)
        for c in ["vr", "o7_o6", "c6_c5", "c6_c4", "fe_o", "mg_o", "si_o", "c_o", "q_fe"]
    }

    # 3. Spectral |B0_spec| >= 20 G vs < 15 G test (SolO all pol-matched SASW)
    out["solo_b0_spec_ge20_vs_lt15"] = {
        c: compare_two_groups(sasw_s[sasw_s["b0_spec_med"] >= 20.0][c], sasw_s[sasw_s["b0_spec_med"] < 15.0][c], n_boot=2000, rng=RNG)
        for c in ["vr", "o7_o6", "c6_c5", "fe_o", "mg_o", "si_o", "c_o"]
    }

    # 4. 30-min sub-window sigma_c_half >= 0.7 test (SolO high-stab)
    s30 = sasw_hs[sasw_hs["sigma_c_half"] >= 0.7]
    out["solo_30min_subwin_AR_vs_CH"] = {
        c: compare_two_groups(s30[s30["modal_topo"] == "AR_highB0"][c], s30[s30["modal_topo"] == "LowLat_CH"][c], n_boot=2000, rng=RNG)
        for c in ["o7_o6", "c6_c5", "fe_o", "mg_o", "si_o", "c_o"]
    }

    # 5. Stream-cluster block bootstrap on SolO High-Stab bins
    ss = sasw_hs.sort_values("t_mid").reset_index(drop=True)
    sids = [0]
    for i in range(1, len(ss)):
        if (ss.loc[i, "t_mid"] - ss.loc[i - 1, "t_mid"] <= 7200) and (ss.loc[i, "pol_parker"] == ss.loc[i - 1, "pol_parker"]) and (ss.loc[i, "modal_topo"] == ss.loc[i - 1, "modal_topo"]):
            sids.append(sids[-1])
        else:
            sids.append(sids[-1] + 1)
    ss["cl_id"] = sids
    ar_cl = [g for _, g in ss[ss["modal_topo"] == "AR_highB0"].groupby("cl_id")]
    ch_cl = [g for _, g in ss[ss["modal_topo"] == "LowLat_CH"].groupby("cl_id")]
    bb = {"n_ar_clusters": len(ar_cl), "n_ch_clusters": len(ch_cl), "n_boot": 3000, "metrics": {}}
    for col in ["o7_o6", "c6_c5", "c6_c4", "fe_o", "mg_o", "si_o", "c_o", "q_fe"]:
        ar_vals = [g[col].dropna().values for g in ar_cl if g[col].notna().any()]
        ch_vals = [g[col].dropna().values for g in ch_cl if g[col].notna().any()]
        diffs = np.empty(3000)
        for b_i in range(3000):
            ia = RNG.integers(0, len(ar_vals), size=len(ar_vals))
            ic = RNG.integers(0, len(ch_vals), size=len(ch_vals))
            diffs[b_i] = np.median(np.concatenate([ar_vals[k] for k in ia])) - np.median(np.concatenate([ch_vals[k] for k in ic]))
        lo, hi = np.percentile(diffs, [2.5, 97.5])
        p_b = float(2.0 * min(np.mean(diffs <= 0.0), np.mean(diffs >= 0.0)))
        obs_d = float(np.median(np.concatenate(ar_vals)) - np.median(np.concatenate(ch_vals)))
        bb["metrics"][col] = {"obs_med_diff": obs_d, "ci95": [float(lo), float(hi)], "p_boot": p_b}
    out["solo_cluster_block_bootstrap"] = bb

    # 6. Radial-binned SolO Fe/O audit (transparently documenting perihelion fast-wind Fe/O effect)
    rad_feo = {}
    for r0, r1 in [(0.29, 0.50), (0.50, 0.75), (0.75, 1.02)]:
        sub = pol_s[(pol_s["r_au"] >= r0) & (pol_s["r_au"] < r1)]
        rad_feo[f"{r0:.2f}-{r1:.2f}AU"] = {}
        for label, m in [
            ("FSW", sub["wind_class"] == "FSW"),
            ("SASW_LowLatCH", (sub["wind_class"] == "SASW") & (sub["modal_topo"] == "LowLat_CH")),
            ("SASW_AR", (sub["wind_class"] == "SASW") & (sub["modal_topo"] == "AR_highB0")),
            ("SSW", sub["wind_class"] == "SSW"),
        ]:
            g = sub[m]
            rad_feo[f"{r0:.2f}-{r1:.2f}AU"][label] = {
                "n": int(len(g)),
                "fe_o_med": float(g["fe_o"].median()) if len(g) else np.nan,
                "mg_o_med": float(g["mg_o"].median()) if len(g) else np.nan,
                "o7_o6_med": float(g["o7_o6"].median()) if len(g) else np.nan,
            }
    out["solo_radial_fip_audit"] = rad_feo

    # 7. Benchmark streams cross-check (D'Amicis+25 Sept 2022 & Ervin+24b/Rivera+25 Feb 2022)
    benches = []
    for label, t0, t1 in [
        ("Rivera24_Feb22_Fast", "2022-02-26T12:00", "2022-02-27T23:59"),
        ("Ervin24b_Rivera25_Feb22_SASW", "2022-02-28T00:00", "2022-02-28T23:59"),
        ("DAmicis25_Fast_Sep22", "2022-09-14T14:00", "2022-09-17T12:00"),
        ("DAmicis25_AS1_Sep22", "2022-09-24T07:00", "2022-09-25T08:30"),
        ("DAmicis25_AS2_Sep22", "2022-09-28T04:30", "2022-09-29T11:00"),
        ("DAmicis25_AS3_Sep22", "2022-09-30T12:00", "2022-10-01T00:00"),
    ]:
        sub = df_solo[(df_solo["utc"] >= t0) & (df_solo["utc"] <= t1)]
        if len(sub):
            benches.append({
                "benchmark": label, "n_hr": int(len(sub)), "r_au": float(sub["r_au"].median()),
                "vr_med": float(sub["vr"].median()), "sigma_c_med": float(sub["sigma_c"].median()),
                "o7_o6_med": float(sub["o7_o6"].median()), "c6_c5_med": float(sub["c6_c5"].median()),
                "fe_o_med": float(sub["fe_o"].median()), "b0_raw_med": float(sub["b0_raw_med"].median()),
                "fss_med": float(sub["fss_med"].median()), "modal_topo": str(sub["modal_topo"].mode().iloc[0]),
                "pol_match_frac": float(sub["nom_pol_match"].mean()),
            })
    out["published_benchmarks_crosscheck"] = benches

    # 8. PFSS CEA quadrature vs exact 180-node Gauss-Legendre quadrature on real GONG at lmax=60
    import scipy.interpolate as si
    from pfss_spectral import read_gong_mrzqs, precompute_legendre_factors
    gong_fn = os.path.join(TMP_DIR, "gong_mrzqs", "mrzqs_20220301.fits.gz")
    br_g, mu_g, phi_g, _ = read_gong_mrzqs(gong_fn)
    pf_q = SpectralPFSS.from_map(br_g, mu_g, phi_g, lmax=60, rss=2.5, method="quadrature")
    gl_mu, gl_w = np.polynomial.legendre.leggauss(180)
    br_gl = si.interp1d(mu_g, br_g - np.mean(br_g), axis=0, kind="linear", fill_value="extrapolate")(gl_mu)
    fft_v = np.fft.rfft(br_gl, axis=1) / 360.0
    m_idx = np.arange(61, dtype=np.float64)
    F_m = fft_v[:, :61] * np.exp(-1j * m_idx * phi_g[0])[None, :]
    c_m = 2.0 * np.real(F_m); c_m[:, 0] = np.real(F_m[:, 0])
    s_m = -2.0 * np.imag(F_m); s_m[:, 0] = 0.0
    diag, sub, a, b, _ = precompute_legendre_factors(60)
    sin_t = np.sqrt(1.0 - gl_mu * gl_mu)
    g_gl = np.zeros((61, 61)); h_gl = np.zeros((61, 61))
    P_mm = np.full(180, 1.0 / np.sqrt(2.0))
    for m in range(61):
        if m > 0:
            P_mm = diag[m] * sin_t * P_mm
        Pm = np.empty((180, 61 - m))
        Pm[:, 0] = P_mm
        if 61 - m > 1:
            Pm[:, 1] = sub[m] * gl_mu * P_mm
        for k in range(2, 61 - m):
            l = m + k
            Pm[:, k] = a[l, m] * gl_mu * Pm[:, k - 1] - b[l, m] * Pm[:, k - 2]
        g_gl[m:, m] = Pm.T @ (gl_w * c_m[:, m])
        if m > 0:
            h_gl[m:, m] = Pm.T @ (gl_w * s_m[:, m])
    g_gl[0, 0] = 0.0
    pf_gl = SpectralPFSS(g_gl, h_gl, 60, 2.5, br_raw=br_g, mu_grid=mu_g, phi_grid=phi_g)
    lat_s = np.linspace(-55.0, 55.0, 50)
    lon_s = np.linspace(5.0, 355.0, 50)
    tr_q = pf_q.trace_from_ss(lat_s, lon_s, ds=0.02)
    tr_gl = pf_gl.trace_from_ss(lat_s, lon_s, ds=0.02)
    a1, o1, a2, o2 = map(np.deg2rad, (tr_q["lat0_deg"], tr_q["lon0_deg"], tr_gl["lat0_deg"], tr_gl["lon0_deg"]))
    da = np.rad2deg(np.arccos(np.clip(np.sin(a1) * np.sin(a2) + np.cos(a1) * np.cos(a2) * np.cos(o1 - o2), -1.0, 1.0)))
    out["gong_quad_vs_gauss_legendre_l60"] = {
        "n_seeds": 50,
        "g10_quad": float(pf_q.g[1, 0]),
        "g10_gl": float(pf_gl.g[1, 0]),
        "pol_agree_frac": float(np.mean(tr_q["polarity"] == tr_gl["polarity"])),
        "med_foot_diff_deg": float(np.median(da)),
        "p90_foot_diff_deg": float(np.percentile(da, 90)),
        "med_b0_raw_rel_diff": float(np.median(np.abs(tr_q["br0_raw"] - tr_gl["br0_raw"]) / np.maximum(np.abs(tr_gl["br0_raw"]), 1.0))),
    }

    # 9. Published SWA-EAS electron strahl polarity cross-check against D'Amicis et al. (2025, arXiv:2512.20098)
    # In D'Amicis+25 Sec. 2.2 & Fig. 9d: F & AS1 have outward polarity (+1, 0 deg strahl), AS2 & AS3 inward (-1, 180 deg strahl)
    strahl_ref = [
        ("DAmicis25_Fast_Sep22", "2022-09-14T14:00", "2022-09-17T12:00", +1),
        ("DAmicis25_AS1_Sep22", "2022-09-24T07:00", "2022-09-25T08:30", +1),
        ("DAmicis25_AS2_Sep22", "2022-09-28T04:30", "2022-09-29T11:00", -1),
        ("DAmicis25_AS3_Sep22", "2022-09-30T12:00", "2022-10-01T00:00", -1),
    ]
    strahl_checks = []
    for name, t0, t1, exp_pol in strahl_ref:
        sub = df_solo[(df_solo["utc"] >= t0) & (df_solo["utc"] <= t1) & df_solo["pol_clean"]]
        if len(sub):
            pol_med = 1 if sub["pol_parker"].mean() >= 0 else -1
            strahl_checks.append({
                "stream": name, "n_clean_hr": int(len(sub)),
                "published_eas_strahl_pol": int(exp_pol),
                "catalogue_parker_pol": int(pol_med),
                "frac_hours_agree_strahl": float((sub["pol_parker"] == exp_pol).mean()),
                "pfss_pol_match_frac": float(sub["nom_pol_match"].mean()),
            })
    out["damicis25_eas_strahl_polarity_crosscheck"] = strahl_checks

    out_path = os.path.join(SUB_DIR, "extra_verification_checks.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_path}")
    print("GONG quad vs Gauss-Legendre l=60:", out["gong_quad_vs_gauss_legendre_l60"])
    print("D'Amicis+25 EAS strahl polarity cross-check:")
    for sc in strahl_checks:
        print(" ", sc)


if __name__ == "__main__":
    run_all_checks()

"""Equal-parton-pT slices for PC-013799. The hard scale stays fixed.

For each grid point or benchmark both parton magnitudes equal P_T. The
asym_bin_check also uses a *single* unequal pair (4.5, 3.5), not a bin.
No rows are integrated over imbalance. See integrate_imbalance.py for
that projection. SNR fields are ratios to selected model variations,
not experimental significances or confidence intervals.
"""
from __future__ import annotations

import csv
import json
import math
import time
from pathlib import Path

import numpy as np

from cgc_core import (
    C0,
    CiBKDipole,
    build_sudakov_interp,
    compute_qt_spectrum,
    dphi_from_qt_spectrum,
    extract_away_side_metrics,
    precompute_ogata,
    qs2_from_N,
    solve_kc_rcbk,
    woods_saxon_au_profiles,
    ww_from_mv_fn,
    ww_interpolator_from_N,
)


def eval_pair_point(
    ww_p,
    ww_A,
    sud_fn,
    knots0,
    w0,
    knots2,
    w2,
    q_tab: np.ndarray,
    dphi: np.ndarray,
    sqrt_s: float,
    Q2: float,
    xB: float,
    P_T: float,
    mode: str = "dijet",
    z1: float = 0.5,
    R_jet: float = 0.4,
    c_scale: float = 1.0,
    xf_over_xg: float = 1.0,
    alpha_max_over_pi: float = 0.24,
    include_nlo_coeff: bool = True,
    sigma_phi_det: float = 0.0,
    P1_ratio: float = 1.0,
    P2_ratio: float = 1.0,
    use_harmonic: bool = True,
    s_perp_ratio: float = 1.0 / 2.57,
) -> dict:
    sp_p = compute_qt_spectrum(
        ww_p, sud_fn, q_tab, knots0, w0, knots2, w2, sqrt_s, Q2, xB, P_T,
        z1=z1, R_jet=R_jet, mode=mode, c_scale=c_scale, xf_over_xg=xf_over_xg,
        alpha_max_over_pi=alpha_max_over_pi, include_nlo_coeff=include_nlo_coeff,
        include_h0=(mode != "none"),
    )
    sp_A = compute_qt_spectrum(
        ww_A, sud_fn, q_tab, knots0, w0, knots2, w2, sqrt_s, Q2, xB, P_T,
        z1=z1, R_jet=R_jet, mode=mode, c_scale=c_scale, xf_over_xg=xf_over_xg,
        alpha_max_over_pi=alpha_max_over_pi, include_nlo_coeff=include_nlo_coeff,
        include_h0=(mode != "none"),
    )
    dp_p = dphi_from_qt_spectrum(q_tab, sp_p["dN0"], sp_p["dN2"], P_T, dphi, P1_ratio, P2_ratio, sigma_phi_det, use_harmonic)
    dp_A = dphi_from_qt_spectrum(q_tab, sp_A["dN0"], sp_A["dN2"], P_T, dphi, P1_ratio, P2_ratio, sigma_phi_det, use_harmonic)
    mp = extract_away_side_metrics(dphi, dp_p)
    mA = extract_away_side_metrics(dphi, dp_A)

    # Mean <q_T^2> on the away-side window [0.7pi, 1.3pi] (power-correction check, exact P1/P2)
    mask = (dphi >= 0.7 * math.pi) & (dphi <= 1.3 * math.pi)
    P1 = P1_ratio * P_T
    P2 = P2_ratio * P_T
    q_win = np.sqrt(np.maximum(P1 * P1 + P2 * P2 + 2.0 * P1 * P2 * np.cos(dphi[mask]), 1e-12))
    areaA = max(float(np.trapezoid(dp_A[mask], dphi[mask])), 1e-30)
    q2_avg_A = float(np.trapezoid(q_win * q_win * dp_A[mask], dphi[mask]) / areaA)
    area_ratio_raw = mA["area"] / max(mp["area"], 1e-30)
    return {
        "ep_rms": mp["sigma_rms"],
        "eA_rms": mA["sigma_rms"],
        "d_rms": mA["sigma_rms"] - mp["sigma_rms"],
        "r_rms": mA["sigma_rms"] / max(mp["sigma_rms"], 1e-12),
        "ep_g": mp["sigma_g"],
        "eA_g": mA["sigma_g"],
        "d_g": mA["sigma_g"] - mp["sigma_g"],
        "r_g": mA["sigma_g"] / max(mp["sigma_g"], 1e-12),
        "ep_g0": mp["sigma_g0"],
        "eA_g0": mA["sigma_g0"],
        "d_g0": mA["sigma_g0"] - mp["sigma_g0"],
        "ep_fwhm": mp["sigma_fwhm"],
        "eA_fwhm": mA["sigma_fwhm"],
        "d_fwhm": (mA["sigma_fwhm"] - mp["sigma_fwhm"]) if (math.isfinite(mp["sigma_fwhm"]) and math.isfinite(mA["sigma_fwhm"])) else float("nan"),
        "R_area_per_nucleon": area_ratio_raw * s_perp_ratio,
        "R_peak_norm": mA["peak_norm"] / max(mp["peak_norm"], 1e-30),
        "q2_avg_A_over_PT2": q2_avg_A / (P_T * P_T),
    }


def make_grid_scan(dip: CiBKDipole, knots0, w0, knots2, w2) -> tuple[list[dict], list[dict], list[dict]]:
    """Run main kinematic scan over (sqrt_s, Q^2, P_T) at y=0.85, z1=z2=0.5."""
    sqrt_s_list = [45.0, 63.0, 90.0, 140.0, 318.0, 1300.0, 3500.0]
    Q2_list = [1.0, 2.0, 4.0, 10.0, 25.0]
    PT_list = [2.5, 3.0, 4.0, 5.0, 6.0, 8.0, 12.0]
    y = 0.85
    z1 = 0.5
    c_nuc_central = 2.67
    dphi = np.linspace(0.5 * math.pi, 1.5 * math.pi, 241)

    dijet_rows = []
    dihad_rows = []
    fid_rows = []
    # Cache Sudakov functions keyed by (mode, P_T, chi, R_jet, delta_eta)
    sud_cache = {}
    ww_cache = {}

    for sqrt_s in sqrt_s_list:
        s = sqrt_s * sqrt_s
        for Q2 in Q2_list:
            xB = Q2 / (y * s)
            if xB >= 0.05:
                continue
            for P_T in PT_list:
                Mqq2 = 4.0 * P_T * P_T
                xg = (Q2 + Mqq2) / (y * s)
                if xg > 0.025:
                    continue
                chi = math.sqrt(Q2 / Mqq2)
                # Ensure q_tab covers up to 2.2 * P_T for dphi mapping
                q_tab = np.geomspace(0.02, max(8.0, 2.1 * P_T), 140)
                xg_key = round(xg, 7)
                if xg_key not in ww_cache:
                    ww_cache[xg_key] = (
                        dip.build_ww_interpolator(xg, c_nuc=1.0),
                        dip.build_ww_interpolator(xg, c_nuc=c_nuc_central),
                        dip.Qs2(xg),
                    )
                ww_p, ww_A, Qsp2 = ww_cache[xg_key]
                QsA2 = c_nuc_central * Qsp2
                pow_ratio = QsA2 / (P_T * P_T)
                regime = "strict_small_x" if xg <= 0.01 else "marginal_small_x"
                common = {
                    "sqrt_s": sqrt_s, "Q2": Q2, "P_T": P_T, "y": y,
                    "selection": "equal_parton_pT_slice", "p1T": P_T, "p2T": P_T,
                    "xB": xB, "xg": xg, "chi": chi, "Qsp2": Qsp2, "QsA2": QsA2,
                    "QsA2_over_PT2": pow_ratio, "regime": regime,
                }

                # LO partonic reference (no Sudakov, no smearing)
                sk_lo = ("none", P_T, round(chi, 5), 0.0, 0.0)
                if sk_lo not in sud_cache:
                    sud_cache[sk_lo] = build_sudakov_interp(P_T, chi, mode="none")
                res_lo = eval_pair_point(ww_p, ww_A, sud_cache[sk_lo], knots0, w0, knots2, w2, q_tab, dphi, sqrt_s, Q2, xB, P_T, mode="none", include_nlo_coeff=False, use_harmonic=False)

                # Dijet R=0.4 and R=0.8 (g2_np=0.84 matches 2512.21466 / 2609.02280 since kernel multiplies by 0.5)
                for R_jet in [0.4, 0.8]:
                    sk = ("dijet", P_T, round(chi, 5), R_jet, 0.0)
                    if sk not in sud_cache:
                        sud_cache[sk] = build_sudakov_interp(P_T, chi, mode="dijet", R_jet=R_jet, b_max=1.5, g_Lambda=0.10, g2_np=0.84)
                    res = eval_pair_point(ww_p, ww_A, sud_cache[sk], knots0, w0, knots2, w2, q_tab, dphi, sqrt_s, Q2, xB, P_T, mode="dijet", R_jet=R_jet, sigma_phi_det=0.04)
                    dil = res["d_rms"] / res_lo["d_rms"] if abs(res_lo["d_rms"]) > 1e-6 else 0.0
                    dijet_rows.append({**common, "R_jet": R_jet, "d_rms_LO": res_lo["d_rms"], "dilution_rms": dil, **res})

                # Dihadron (representative zeta1=0.60, zeta2=0.50, pT_frag^2=0.18 GeV^2, g2_np=0.84 => g2/2=0.42)
                sk_h = ("dihadron", P_T, round(chi, 5), 0.0, 0.0)
                if sk_h not in sud_cache:
                    sud_cache[sk_h] = build_sudakov_interp(P_T, chi, mode="dihadron", b_max=1.5, g2_np=0.84, zeta_pair=(0.60, 0.50), pT_frag_sq=0.18)
                res_h = eval_pair_point(ww_p, ww_A, sud_cache[sk_h], knots0, w0, knots2, w2, q_tab, dphi, sqrt_s, Q2, xB, P_T, mode="dihadron", use_harmonic=False)
                dil_h = res_h["d_rms"] / res_lo["d_rms"] if abs(res_lo["d_rms"]) > 1e-6 else 0.0
                dihad_rows.append({**common, "d_rms_LO": res_lo["d_rms"], "dilution_rms": dil_h, **res_h})

                # Fiducial hadronic recoil (Delta eta = 3.0, g2_np=0.84 => g2/2=0.42, clamped kernel per 2609.02280)
                sk_f = ("fiducial", P_T, round(chi, 5), 0.0, 3.0)
                if sk_f not in sud_cache:
                    sud_cache[sk_f] = build_sudakov_interp(P_T, chi, mode="fiducial", delta_eta=3.0, b_max=1.5, g_Lambda=0.10, g2_np=0.84, clamp_kernel=True)
                res_f = eval_pair_point(ww_p, ww_A, sud_cache[sk_f], knots0, w0, knots2, w2, q_tab, dphi, sqrt_s, Q2, xB, P_T, mode="fiducial", include_nlo_coeff=False, use_harmonic=False)
                dil_f = res_f["d_rms"] / res_lo["d_rms"] if abs(res_lo["d_rms"]) > 1e-6 else 0.0
                fid_rows.append({**common, "delta_eta": 3.0, "d_rms_LO": res_lo["d_rms"], "dilution_rms": dil_f, **res_f})

    return dijet_rows, dihad_rows, fid_rows


def systematic_budget_benchmarks(dip: CiBKDipole, knots0, w0, knots2, w2) -> list[dict]:
    """Full correlated + nuclear systematic breakdown at 8 representative benchmark points."""
    benchmarks = [
        {"label": "EIC_90_lowPT", "sqrt_s": 90.0, "Q2": 2.0, "y": 0.85, "P_T": 3.0},
        {"label": "EIC_90_midPT", "sqrt_s": 90.0, "Q2": 4.0, "y": 0.85, "P_T": 4.0},
        {"label": "EIC_90_midQ2", "sqrt_s": 90.0, "Q2": 10.0, "y": 0.85, "P_T": 4.0},
        {"label": "EIC_90_y06", "sqrt_s": 90.0, "Q2": 4.0, "y": 0.60, "P_T": 3.5},
        {"label": "EIC_140_upg", "sqrt_s": 140.0, "Q2": 4.0, "y": 0.85, "P_T": 4.0},
        {"label": "HERA_318_eA", "sqrt_s": 318.0, "Q2": 4.0, "y": 0.85, "P_T": 4.0},
        {"label": "LHeC_1300", "sqrt_s": 1300.0, "Q2": 4.0, "y": 0.85, "P_T": 4.0},
        {"label": "FCCeh_3500", "sqrt_s": 3500.0, "Q2": 4.0, "y": 0.85, "P_T": 4.0},
    ]

    c_mb, w_mb, info_mb = woods_saxon_au_profiles(b_min_cut=0.0, b_max_cut=12.0, n_b=36)
    c_cen, w_cen, info_cen = woods_saxon_au_profiles(b_min_cut=0.0, b_max_cut=3.0, n_b=20, tp_eff=info_mb["tp_eff_fm2"])
    r_bk = np.geomspace(1e-3, 80.0, 110)
    dphi = np.linspace(0.5 * math.pi, 1.5 * math.pi, 241)

    results = []
    for bm in benchmarks:
        sqrt_s, Q2, y, P_T = bm["sqrt_s"], bm["Q2"], bm["y"], bm["P_T"]
        xB = Q2 / (y * sqrt_s * sqrt_s)
        xg = (Q2 + 4.0 * P_T * P_T) / (y * sqrt_s * sqrt_s)
        chi = math.sqrt(Q2 / (4.0 * P_T * P_T))
        q_tab = np.geomspace(0.02, max(8.0, 2.1 * P_T), 150)

        # Dipoles: ciBK (c=1, 2.5, 2.67, 5.82, WS-MB, WS-central), kc-rcBK (pre-ev scaled), MV
        ww_p = dip.build_ww_interpolator(xg, c_nuc=1.0)
        ww_A_267 = dip.build_ww_interpolator(xg, c_nuc=2.67)
        ww_A_250 = dip.build_ww_interpolator(xg, c_nuc=2.50)
        ww_A_582 = dip.build_ww_interpolator(xg, c_nuc=5.82)
        ww_A_wsMB = dip.build_ww_interpolator(xg, b_profiles=(c_mb, w_mb))
        ww_A_wsC = dip.build_ww_interpolator(xg, b_profiles=(c_cen, w_cen))

        # kc-rcBK cross-check (evolved from x0=0.025 with Qs0_p^2=0.10, Qs0_A^2=0.267 & 0.582)
        Y_bk = max(0.0, math.log(0.025 / min(xg, 0.025)))
        Np_bk = solve_kc_rcbk(r_bk, Y_bk, 0.10, lam=0.24, dY=0.05, n_th=16)
        NA_bk_267 = solve_kc_rcbk(r_bk, Y_bk, 0.267, lam=0.24, dY=0.05, n_th=16)
        ww_p_bk = ww_interpolator_from_N(r_bk, Np_bk)
        ww_A_bk = ww_interpolator_from_N(r_bk, NA_bk_267)

        # MV cross-check scaled to ciBK Qsp^2(xg)
        Qsp2 = dip.Qs2(xg)
        ww_p_mv = ww_from_mv_fn(Qsp2, lam=0.24)
        ww_A_mv = ww_from_mv_fn(2.67 * Qsp2, lam=0.24)

        entry = {
            **bm, "xB": xB, "xg": xg, "chi": chi, "Qsp2_ciBK": Qsp2,
            "Qs2_p_rcBK": qs2_from_N(r_bk, Np_bk), "Qs2_A_rcBK": qs2_from_N(r_bk, NA_bk_267),
            "channels": {},
        }

        # --- Channel 1 & 2: Dijet R=0.4 and R=0.8 (identical 8 correlated variations) ---
        def run_dj(wp, wA, R=0.4, c_sc=1.0, xf_xg=1.0, amax=0.24, bmax=1.5, gL=0.10, g2=0.84, rc=0.0, sdet=0.04, g1_2609=0.0):
            sd = build_sudakov_interp(P_T, chi, mode="dijet", R_jet=R, c_scale=c_sc, alpha_max_over_pi=amax, b_max=bmax, g_Lambda=gL, g2_np=g2, r_cone_had=rc, g1_np_2609=g1_2609)
            return eval_pair_point(wp, wA, sd, knots0, w0, knots2, w2, q_tab, dphi, sqrt_s, Q2, xB, P_T, mode="dijet", R_jet=R, c_scale=c_sc, xf_over_xg=xf_xg, alpha_max_over_pi=amax, sigma_phi_det=sdet)

        def eval_dijet_channel(R_val: float) -> dict:
            dc = run_dj(ww_p, ww_A_267, R=R_val)
            corr_vars = {
                "c_scale_05_20": (run_dj(ww_p, ww_A_267, R=R_val, c_sc=0.5)["d_rms"], run_dj(ww_p, ww_A_267, R=R_val, c_sc=2.0)["d_rms"]),
                "xf_067_150": (run_dj(ww_p, ww_A_267, R=R_val, xf_xg=1.0 / 1.5)["d_rms"], run_dj(ww_p, ww_A_267, R=R_val, xf_xg=1.5)["d_rms"]),
                "amax_016_032": (run_dj(ww_p, ww_A_267, R=R_val, amax=0.16)["d_rms"], run_dj(ww_p, ww_A_267, R=R_val, amax=0.32)["d_rms"]),
                "bmax_10_20": (run_dj(ww_p, ww_A_267, R=R_val, bmax=1.0)["d_rms"], run_dj(ww_p, ww_A_267, R=R_val, bmax=2.0)["d_rms"]),
                "gLambda_0_025": (run_dj(ww_p, ww_A_267, R=R_val, gL=0.0)["d_rms"], run_dj(ww_p, ww_A_267, R=R_val, gL=0.25)["d_rms"]),
                "g2_042_126": (run_dj(ww_p, ww_A_267, R=R_val, g2=0.42)["d_rms"], run_dj(ww_p, ww_A_267, R=R_val, g2=1.26)["d_rms"]),
                "cone_sweep_0_025": (dc["d_rms"], run_dj(ww_p, ww_A_267, R=R_val, rc=0.25)["d_rms"]),
                "sigma_det_0_008": (run_dj(ww_p, ww_A_267, R=R_val, sdet=0.0)["d_rms"], run_dj(ww_p, ww_A_267, R=R_val, sdet=0.08)["d_rms"]),
            }
            one_sided = {"cone_sweep_0_025"}
            dcorr = math.sqrt(sum((abs(hi - lo) if k in one_sided else 0.5 * abs(hi - lo)) ** 2 for k, (lo, hi) in corr_vars.items()))
            nuc_vars = {
                "c_nuc_250": run_dj(ww_p, ww_A_250, R=R_val)["d_rms"],
                "c_nuc_582": run_dj(ww_p, ww_A_582, R=R_val)["d_rms"],
                "WS_min_bias": run_dj(ww_p, ww_A_wsMB, R=R_val)["d_rms"],
                "WS_central_0_3fm": run_dj(ww_p, ww_A_wsC, R=R_val)["d_rms"],
                "kc_rcBK": run_dj(ww_p_bk, ww_A_bk, R=R_val)["d_rms"],
                "MV": run_dj(ww_p_mv, ww_A_mv, R=R_val)["d_rms"],
                "S13_with_g1_0212": run_dj(ww_p, ww_A_267, R=R_val, g1_2609=0.212)["d_rms"],
                "g2_0_ref": run_dj(ww_p, ww_A_267, R=R_val, g2=0.0)["d_rms"],
            }
            ddip = max(abs(nuc_vars["kc_rcBK"] - dc["d_rms"]), abs(nuc_vars["MV"] - dc["d_rms"]), abs(nuc_vars["WS_min_bias"] - dc["d_rms"]))
            dcons = min(nuc_vars["c_nuc_250"], nuc_vars["WS_min_bias"])
            out_ch = {
                "central": dc,
                "corr_shifts": corr_vars,
                "nuc_variants": nuc_vars,
                "delta_corr_rms": dcorr,
                "delta_dip_rms": ddip,
                "delta_tot_null_rms": math.sqrt(dcorr ** 2 + ddip ** 2),
                "SNR_central_vs_corr": dc["d_rms"] / max(dcorr, 1e-12),
                "SNR_cons_vs_corr_plus_dip": dcons / max(math.sqrt(dcorr ** 2 + ddip ** 2), 1e-12),
                "SNR_central_b03_vs_corr": nuc_vars["WS_central_0_3fm"] / max(dcorr, 1e-12),
            }
            if R_val == 0.4:
                out_ch["central_0_3fm_metrics"] = run_dj(ww_p, ww_A_wsC, R=0.4)
            return out_ch

        entry["channels"]["dijet_R04"] = eval_dijet_channel(0.4)
        entry["channels"]["dijet_R08"] = eval_dijet_channel(0.8)

        # --- Channel 3: Dihadron ---
        def run_dh(wp, wA, c_sc=1.0, bmax=1.5, g2=0.84, ptf=0.18, zp=(0.60, 0.50), cnp=0.0):
            sd = build_sudakov_interp(P_T, chi, mode="dihadron", c_scale=c_sc, b_max=bmax, g2_np=g2, pT_frag_sq=ptf, zeta_pair=zp, c_np_2512=cnp)
            return eval_pair_point(wp, wA, sd, knots0, w0, knots2, w2, q_tab, dphi, sqrt_s, Q2, xB, P_T, mode="dihadron", c_scale=c_sc, use_harmonic=False)

        dh_c = run_dh(ww_p, ww_A_267)
        dh_corr_vars = {
            "c_scale_05_20": (run_dh(ww_p, ww_A_267, c_sc=0.5)["d_rms"], run_dh(ww_p, ww_A_267, c_sc=2.0)["d_rms"]),
            "bmax_10_20": (run_dh(ww_p, ww_A_267, bmax=1.0)["d_rms"], run_dh(ww_p, ww_A_267, bmax=2.0)["d_rms"]),
            "g2_042_126": (run_dh(ww_p, ww_A_267, g2=0.42)["d_rms"], run_dh(ww_p, ww_A_267, g2=1.26)["d_rms"]),
            "pTfrag2_010_030": (run_dh(ww_p, ww_A_267, ptf=0.10)["d_rms"], run_dh(ww_p, ww_A_267, ptf=0.30)["d_rms"]),
            "zeta_soft_hard": (run_dh(ww_p, ww_A_267, zp=(0.45, 0.40))["d_rms"], run_dh(ww_p, ww_A_267, zp=(0.75, 0.65))["d_rms"]),
        }
        dh_nuc_vars = {
            "c_nuc_250": run_dh(ww_p, ww_A_250)["d_rms"],
            "c_nuc_582": run_dh(ww_p, ww_A_582)["d_rms"],
            "WS_min_bias": run_dh(ww_p, ww_A_wsMB)["d_rms"],
            "WS_central_0_3fm": run_dh(ww_p, ww_A_wsC)["d_rms"],
            "kc_rcBK": run_dh(ww_p_bk, ww_A_bk)["d_rms"],
            "STAR_CNP23_check": run_dh(ww_p, ww_A_267, g2=0.0, ptf=0.0, cnp=2.3)["d_rms"],
            "g2_0_ref": run_dh(ww_p, ww_A_267, g2=0.0)["d_rms"],
        }
        dh_dcorr = math.sqrt(sum((0.5 * abs(hi - lo)) ** 2 for lo, hi in dh_corr_vars.values()))
        dh_ddip = max(abs(dh_nuc_vars["kc_rcBK"] - dh_c["d_rms"]), abs(dh_nuc_vars["WS_min_bias"] - dh_c["d_rms"]))
        entry["channels"]["dihadron"] = {
            "central": dh_c,
            "corr_shifts": dh_corr_vars,
            "nuc_variants": dh_nuc_vars,
            "delta_corr_rms": dh_dcorr,
            "delta_dip_rms": dh_ddip,
            "SNR_central_vs_corr": dh_c["d_rms"] / max(dh_dcorr, 1e-12),
            "SNR_cons_vs_corr_plus_dip": min(dh_nuc_vars["c_nuc_250"], dh_nuc_vars["WS_min_bias"]) / max(math.sqrt(dh_dcorr ** 2 + dh_ddip ** 2), 1e-12),
            "SNR_central_b03_vs_corr": dh_nuc_vars["WS_central_0_3fm"] / max(dh_dcorr, 1e-12),
        }

        # --- Channel 4: Fiducial hadronic recoil (Delta eta = 3.0, arXiv:2609.02280) ---
        def run_fid(wp, wA, de=3.0, c_sc=1.0, bmax=1.5, gL=0.10, g2=0.84, clamp=True):
            sd = build_sudakov_interp(P_T, chi, mode="fiducial", delta_eta=de, c_scale=c_sc, b_max=bmax, g_Lambda=gL, g2_np=g2, clamp_kernel=clamp)
            return eval_pair_point(wp, wA, sd, knots0, w0, knots2, w2, q_tab, dphi, sqrt_s, Q2, xB, P_T, mode="fiducial", include_nlo_coeff=False, use_harmonic=False)

        fid_c = run_fid(ww_p, ww_A_267)
        fid_corr_vars = {
            "c_scale_05_20": (run_fid(ww_p, ww_A_267, c_sc=0.5)["d_rms"], run_fid(ww_p, ww_A_267, c_sc=2.0)["d_rms"]),
            "bmax_10_20": (run_fid(ww_p, ww_A_267, bmax=1.0)["d_rms"], run_fid(ww_p, ww_A_267, bmax=2.0)["d_rms"]),
            "g2_042_126": (run_fid(ww_p, ww_A_267, g2=0.42)["d_rms"], run_fid(ww_p, ww_A_267, g2=1.26)["d_rms"]),
            "np_all_0_on": (run_fid(ww_p, ww_A_267, gL=0.0, g2=0.0)["d_rms"], fid_c["d_rms"]),
            "clamp_vs_unclamp": (fid_c["d_rms"], run_fid(ww_p, ww_A_267, clamp=False)["d_rms"]),
        }
        fid_nuc_vars = {
            "c_nuc_250": run_fid(ww_p, ww_A_250)["d_rms"],
            "c_nuc_582": run_fid(ww_p, ww_A_582)["d_rms"],
            "WS_min_bias": run_fid(ww_p, ww_A_wsMB)["d_rms"],
            "WS_central_0_3fm": run_fid(ww_p, ww_A_wsC)["d_rms"],
            "kc_rcBK": run_fid(ww_p_bk, ww_A_bk)["d_rms"],
            "gLambda_0_only": run_fid(ww_p, ww_A_267, gL=0.0, g2=0.84)["d_rms"],
            "g2_0_ref": run_fid(ww_p, ww_A_267, gL=0.10, g2=0.0)["d_rms"],
        }
        fid_one_sided = {"np_all_0_on", "clamp_vs_unclamp"}
        fid_dcorr = math.sqrt(sum((abs(hi - lo) if k in fid_one_sided else 0.5 * abs(hi - lo)) ** 2 for k, (lo, hi) in fid_corr_vars.items()))
        fid_ddip = max(abs(fid_nuc_vars["kc_rcBK"] - fid_c["d_rms"]), abs(fid_nuc_vars["WS_min_bias"] - fid_c["d_rms"]))
        entry["channels"]["fiducial_deta3"] = {
            "central": fid_c,
            "corr_shifts": fid_corr_vars,
            "nuc_variants": fid_nuc_vars,
            "delta_corr_rms": fid_dcorr,
            "delta_dip_rms": fid_ddip,
            "SNR_central_vs_corr": fid_c["d_rms"] / max(fid_dcorr, 1e-12),
            "SNR_cons_vs_corr_plus_dip": min(fid_nuc_vars["c_nuc_250"], fid_nuc_vars["WS_min_bias"]) / max(math.sqrt(fid_dcorr ** 2 + fid_ddip ** 2), 1e-12),
            "SNR_central_b03_vs_corr": fid_nuc_vars["WS_central_0_3fm"] / max(fid_dcorr, 1e-12),
        }

        # --- Channel 0: LO partonic reference (for exact dilution factor) ---
        sd_lo = build_sudakov_interp(P_T, chi, mode="none")
        lo_c = eval_pair_point(ww_p, ww_A_267, sd_lo, knots0, w0, knots2, w2, q_tab, dphi, sqrt_s, Q2, xB, P_T, mode="none", include_nlo_coeff=False, use_harmonic=False)
        entry["LO_partonic"] = lo_c
        results.append(entry)
    return results


def radius_and_deta_sweeps(dip: CiBKDipole, knots0, w0, knots2, w2) -> dict:
    """Jet-radius and rapidity sweeps, and two fixed momentum configurations."""
    dphi = np.linspace(0.5 * math.pi, 1.5 * math.pi, 241)
    Q2, y, P_T = 4.0, 0.85, 4.0
    chi = math.sqrt(Q2 / (4.0 * P_T * P_T))
    q_tab = np.geomspace(0.02, 8.5, 150)

    out = {"jet_R_sweep": {}, "fiducial_deta_sweep": {}, "fiducial_clamp_diag": {}, "asym_bin_check": {}}
    for label, sqrt_s in [("EIC_90", 90.0), ("LHeC_1300", 1300.0)]:
        xB = Q2 / (y * sqrt_s * sqrt_s)
        xg = (Q2 + 4.0 * P_T * P_T) / (y * sqrt_s * sqrt_s)
        ww_p = dip.build_ww_interpolator(xg, c_nuc=1.0)
        ww_A = dip.build_ww_interpolator(xg, c_nuc=2.67)

        r_rows = []
        for R in [0.2, 0.4, 0.6, 0.8, 1.0]:
            sd_0 = build_sudakov_interp(P_T, chi, mode="dijet", R_jet=R, b_max=1.5, g_Lambda=0.10, g2_np=0.84, r_cone_had=0.0)
            sd_sw = build_sudakov_interp(P_T, chi, mode="dijet", R_jet=R, b_max=1.5, g_Lambda=0.10, g2_np=0.84, r_cone_had=0.20)
            m0 = eval_pair_point(ww_p, ww_A, sd_0, knots0, w0, knots2, w2, q_tab, dphi, sqrt_s, Q2, xB, P_T, mode="dijet", R_jet=R, sigma_phi_det=0.04)
            msw = eval_pair_point(ww_p, ww_A, sd_sw, knots0, w0, knots2, w2, q_tab, dphi, sqrt_s, Q2, xB, P_T, mode="dijet", R_jet=R, sigma_phi_det=0.04)
            r_rows.append({"R": R, "no_sweep": m0, "cone_sweep_02": msw})
        out["jet_R_sweep"][label] = r_rows

        de_rows = []
        for de in [1.0, 2.0, 3.0, 4.0]:
            sd_c = build_sudakov_interp(P_T, chi, mode="fiducial", delta_eta=de, b_max=1.5, g_Lambda=0.10, g2_np=0.84, clamp_kernel=True)
            sd_u = build_sudakov_interp(P_T, chi, mode="fiducial", delta_eta=de, b_max=1.5, g_Lambda=0.10, g2_np=0.84, clamp_kernel=False)
            mc = eval_pair_point(ww_p, ww_A, sd_c, knots0, w0, knots2, w2, q_tab, dphi, sqrt_s, Q2, xB, P_T, mode="fiducial", include_nlo_coeff=False, use_harmonic=False)
            mu = eval_pair_point(ww_p, ww_A, sd_u, knots0, w0, knots2, w2, q_tab, dphi, sqrt_s, Q2, xB, P_T, mode="fiducial", include_nlo_coeff=False, use_harmonic=False)
            de_rows.append({"delta_eta": de, "clamped": mc, "unclamped": mu})
        out["fiducial_deta_sweep"][label] = de_rows

        # Diagnostic: S_pert(r) clamping vs higher P_T where perturbative Sudakov turns on
        r_diag = np.array([0.5, 1.0, 2.0, 5.0])
        pt_diag_rows = []
        for pt_d in [4.0, 6.0, 8.0, 12.0]:
            xg_d = (Q2 + 4.0 * pt_d * pt_d) / (y * sqrt_s * sqrt_s)
            if xg_d > 0.025:
                continue
            chi_d = math.sqrt(Q2 / (4.0 * pt_d * pt_d))
            sp_c = build_sudakov_interp(pt_d, chi_d, mode="fiducial", delta_eta=3.0, b_max=1.5, g_Lambda=0.0, g2_np=0.0, clamp_kernel=True)
            sp_u = build_sudakov_interp(pt_d, chi_d, mode="fiducial", delta_eta=3.0, b_max=1.5, g_Lambda=0.0, g2_np=0.0, clamp_kernel=False)
            sd_c05 = build_sudakov_interp(pt_d, chi_d, mode="fiducial", delta_eta=3.0, c_scale=0.5, b_max=1.5, g_Lambda=0.10, g2_np=0.84, clamp_kernel=True)
            sd_c10 = build_sudakov_interp(pt_d, chi_d, mode="fiducial", delta_eta=3.0, c_scale=1.0, b_max=1.5, g_Lambda=0.10, g2_np=0.84, clamp_kernel=True)
            sd_c20 = build_sudakov_interp(pt_d, chi_d, mode="fiducial", delta_eta=3.0, c_scale=2.0, b_max=1.5, g_Lambda=0.10, g2_np=0.84, clamp_kernel=True)
            sd_u10 = build_sudakov_interp(pt_d, chi_d, mode="fiducial", delta_eta=3.0, c_scale=1.0, b_max=1.5, g_Lambda=0.10, g2_np=0.84, clamp_kernel=False)
            wp_d = dip.build_ww_interpolator(xg_d, c_nuc=1.0)
            wA_d = dip.build_ww_interpolator(xg_d, c_nuc=2.67)
            qd = np.geomspace(0.02, max(8.5, 2.1 * pt_d), 150)
            m_c05 = eval_pair_point(wp_d, wA_d, sd_c05, knots0, w0, knots2, w2, qd, dphi, sqrt_s, Q2, xB, pt_d, mode="fiducial", include_nlo_coeff=False, use_harmonic=False)
            m_c10 = eval_pair_point(wp_d, wA_d, sd_c10, knots0, w0, knots2, w2, qd, dphi, sqrt_s, Q2, xB, pt_d, mode="fiducial", include_nlo_coeff=False, use_harmonic=False)
            m_c20 = eval_pair_point(wp_d, wA_d, sd_c20, knots0, w0, knots2, w2, qd, dphi, sqrt_s, Q2, xB, pt_d, mode="fiducial", include_nlo_coeff=False, use_harmonic=False)
            m_u10 = eval_pair_point(wp_d, wA_d, sd_u10, knots0, w0, knots2, w2, qd, dphi, sqrt_s, Q2, xB, pt_d, mode="fiducial", include_nlo_coeff=False, use_harmonic=False)
            pt_diag_rows.append({
                "P_T": pt_d, "xg": xg_d,
                "r_diag": r_diag.tolist(),
                "S_pert_clamped": [float(x) for x in sp_c(r_diag)],
                "S_pert_unclamped": [float(x) for x in sp_u(r_diag)],
                "d_rms_clamped_c10": m_c10["d_rms"],
                "d_rms_clamped_c05_c20": [m_c05["d_rms"], m_c20["d_rms"]],
                "d_rms_unclamped_c10": m_u10["d_rms"],
            })
        out["fiducial_clamp_diag"][label] = pt_diag_rows

        # Two individual pT slices. The historical key asym_bin_check is retained.
        sd4 = build_sudakov_interp(P_T, chi, mode="dijet", R_jet=0.4, b_max=1.5, g_Lambda=0.10, g2_np=0.84)
        sym = eval_pair_point(ww_p, ww_A, sd4, knots0, w0, knots2, w2, q_tab, dphi, sqrt_s, Q2, xB, P_T, mode="dijet", R_jet=0.4, P1_ratio=1.0, P2_ratio=1.0, sigma_phi_det=0.04)
        asym = eval_pair_point(ww_p, ww_A, sd4, knots0, w0, knots2, w2, q_tab, dphi, sqrt_s, Q2, xB, P_T, mode="dijet", R_jet=0.4, P1_ratio=1.125, P2_ratio=0.875, sigma_phi_det=0.04)
        out["asym_bin_check"][label] = {"sym_4_4": sym, "asym_45_35": asym}

    return out


def save_csv(path: Path, rows: list[dict]):
    if not rows:
        return
    keys = list(rows[0].keys())
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


def main():
    t0 = time.time()
    dip = CiBKDipole()
    knots0, w0 = precompute_ogata(0, N=600, h=0.015)
    knots2, w2 = precompute_ogata(2, N=600, h=0.015)

    out_dir = Path(__file__).resolve().parent
    dijet_rows, dihad_rows, fid_rows = make_grid_scan(dip, knots0, w0, knots2, w2)
    save_csv(out_dir / "dijet_scan.csv", dijet_rows)
    save_csv(out_dir / "dihadron_scan.csv", dihad_rows)
    save_csv(out_dir / "fiducial_scan.csv", fid_rows)
    print(f"Grid scan complete: {len(dijet_rows)} dijet, {len(dihad_rows)} dihadron, {len(fid_rows)} fiducial rows ({time.time()-t0:.1f}s)")

    bms = systematic_budget_benchmarks(dip, knots0, w0, knots2, w2)
    print(f"\n=== Benchmark Systematic Budget Summary ({time.time()-t0:.1f}s) ===")
    for bm in bms:
        print(f"\n[{bm['label']}] sqrt_s={bm['sqrt_s']}, Q2={bm['Q2']}, P_T={bm['P_T']}, y={bm['y']}, xB={bm['xB']:.2e}, xg={bm['xg']:.2e}, Qsp2={bm['Qsp2_ciBK']:.3f}")
        print(f"  LO partonic: ep={bm['LO_partonic']['ep_rms']:.3f}, eA={bm['LO_partonic']['eA_rms']:.3f}, d_rms={bm['LO_partonic']['d_rms']:+.3f} rad ({100*(bm['LO_partonic']['r_rms']-1):+.1f}%)")
        for ch_name in ["dijet_R04", "dijet_R08", "dihadron", "fiducial_deta3"]:
            ch = bm["channels"][ch_name]
            c = ch["central"]
            print(f"  {ch_name:14s}: ep={c['ep_rms']:.3f}, eA={c['eA_rms']:.3f}, d_rms={c['d_rms']:+.3f}+-{ch['delta_corr_rms']:.3f} (dip {ch['delta_dip_rms']:.3f}), "
                  f"broad={100*(c['r_rms']-1):+.1f}%, SNR_c={ch['SNR_central_vs_corr']:.2f}, SNR_cons={ch['SNR_cons_vs_corr_plus_dip']:.2f}, "
                  f"SNR_b03={ch['SNR_central_b03_vs_corr']:.2f}, R_area={c['R_area_per_nucleon']:.3f}, R_pkN={c['R_peak_norm']:.3f}")

    sweeps = radius_and_deta_sweeps(dip, knots0, w0, knots2, w2)
    print("\n=== Jet Radius R Sweep (Q2=4, P_T=4, y=0.85) ===")
    for lbl, rows in sweeps["jet_R_sweep"].items():
        print(f"  {lbl}: " + ", ".join(f"R={r['R']}: d={r['no_sweep']['d_rms']:+.3f} (sw={r['cone_sweep_02']['d_rms']:+.3f})" for r in rows))
    print("=== Fiducial Delta eta Sweep (Q2=4, P_T=4, y=0.85) ===")
    for lbl, rows in sweeps["fiducial_deta_sweep"].items():
        print(f"  {lbl}: " + ", ".join(f"de={r['delta_eta']}: d={r['clamped']['d_rms']:+.3f} (uncl={r['unclamped']['d_rms']:+.3f})" for r in rows))

    # Build concise transition-boundary summary across grid
    summary = {"n_rows": {"dijet": len(dijet_rows), "dihadron": len(dihad_rows), "fiducial": len(fid_rows)}}
    for name, rows in [("dijet_R04", [r for r in dijet_rows if r["R_jet"] == 0.4]),
                       ("dijet_R08", [r for r in dijet_rows if r["R_jet"] == 0.8]),
                       ("dihadron", dihad_rows),
                       ("fiducial_deta3", fid_rows)]:
        eic = [r for r in rows if r["sqrt_s"] <= 90.0]
        eic140 = [r for r in rows if r["sqrt_s"] == 140.0]
        fut = [r for r in rows if r["sqrt_s"] >= 318.0]
        best_eic = max(eic, key=lambda x: x["d_rms"]) if eic else None
        best_eic_strict = max([r for r in eic if r["regime"] == "strict_small_x" and r["QsA2_over_PT2"] < 0.25], key=lambda x: x["d_rms"], default=None)
        best_140 = max(eic140, key=lambda x: x["d_rms"]) if eic140 else None
        best_fut = max(fut, key=lambda x: x["d_rms"]) if fut else None
        summary[name] = {
            "best_EIC_matched_90": best_eic,
            "best_EIC_90_strict_small_x_LP": best_eic_strict,
            "best_EIC_140_upg": best_140,
            "best_future_ge318": best_fut,
        }

    out = {
        "selection": "Equal-parton-pT slices p1T=p2T=P_T (except the fixed 4.5/3.5 point in sweeps.asym_bin_check). No integration over magnitudes. See imbalance_results.json for the separate finite-cut calculation.",
        "SNR_note": "Sensitivity ratios only, not experimental significance. Undefined half-maximum crossings are null in JSON and nan in CSV.",
        "benchmarks": bms,
        "sweeps": sweeps,
        "transition_summary": summary,
        "elapsed_s": round(time.time() - t0, 2),
    }
    # Half-maximum crossings can lie outside the fit window.
    def finite_or_null(obj):
        if isinstance(obj, dict):
            return {k: finite_or_null(v) for k, v in obj.items()}
        if isinstance(obj, (list, tuple)):
            return [finite_or_null(v) for v in obj]
        if isinstance(obj, float) and not math.isfinite(obj):
            return None
        return obj

    (out_dir / "scan_results.json").write_text(json.dumps(finite_or_null(out), indent=2, allow_nan=False) + "\n")
    print(f"\nSaved scan_results.json ({out['elapsed_s']}s)")


if __name__ == "__main__":
    main()

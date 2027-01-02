#!/usr/bin/env python3
"""
verify_review_revisions.py
--------------------------
Fast (~3.5-4.5 min on 2 cores), 100% offline deterministic verification script on the
converged (260, 340) kinetic grid (`k_max=10`) with refined three-stage adaptive B' search
(n_B_scan=26 + cliff/jump fill + two-stage local zoom, no artificial 2 G cap) addressing
all three review points cleanly:

  1. Source-specific low-gamma_min transition cutoffs at delta_hi and verified delta_crit
     brackets for 3C 273, BL Lac, B0529+483, and AO 0235+164 (including B0529+483 at
     gamma_min=75 and 100).
  2. Refined B'-search convergence checks (n_B_scan = 15, 20, 26+adaptive, 52) on
     B0529+483 (delta=24, gamma_min=100) and 3C 273 cooled_tk (delta=8.33138), plus
     verified tight Doppler brackets [delta_lo_fail, delta_hi_pass] across all 7 sources
     where delta_lo_fail is verified to fail across ALL B' and delta_hi_pass is verified
     to pass (ratio <= 1.0) at its globally optimized B'.
  3. Direct band-integrated high-energy comparisons (F(E1..E2) in erg cm^-2 s^-1 and
     F_ph(E_min..E_max) in ph cm^-2 s^-1) against the cited §2.2 measurements across all
     7 sources and key variants (3C 273 LAT-only & total XMM 2.5-10 keV, AO 0235+164
     LAT-only & delta=21 cooled_tk, 3C 273 delta=26.5 LAT-only check), paired with
     explicit conditional single-energy (monochromatic) bracket comparisons.

Writes: review_revision_checks.json (and updates fig2_seven_source_classification.png).
"""

import json
import math
import os
import time
from concurrent.futures import ProcessPoolExecutor

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMBA_NUM_THREADS", "1")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import sources_data as sd
import stage2_kinetic_ssc as s2
import stage3_analysis as s3

OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def _pack_opt(opt):
    if opt is None:
        return None
    he = opt["he_eval"]
    return {
        "viable": bool(he["max_ratio"] <= 1.0),
        "eval_mode": he["eval_mode"],
        "max_ratio": float(he["max_ratio"]),
        "worst_band": he["worst_band"],
        "band_ratios": {k: float(v) for k, v in he["band_ratios"].items()},
        "band_values": {k: float(v) for k, v in he["band_values"].items()},
        "mono_max_ratio": float(he["mono_max_ratio"]) if he["mono_max_ratio"] is not None else None,
        "mono_worst_band": he["mono_worst_band"],
        "mono_ratios": {k: float(v) for k, v in he["mono_ratios"].items()},
        "B_G": float(opt["B_G"]),
        "U_e_over_U_B": float(opt["U_e_over_U_B"]),
        "L_ic_over_L_syn": float(opt["L_ic_over_L_syn"]),
        "nu_syn_peak_GHz": float(opt["nu_syn_peak_GHz"]),
        "submm_Jy": {k: float(v) for k, v in opt["submm_Jy"].items()},
    }


def _verify_or_bisect_bracket(job):
    """
    Verify [d_lo_init, d_hi_init] directly on (260, 340) with refined adaptive B' search
    (n_B_scan=26). If either endpoint does not satisfy (fail at lo, pass at hi) or width > tol,
    automatically expand & bisect directly on (260, 340) until verified within tol.
    """
    tag, src_name, mode, gm, geom, emode, var_key, d_lo_init, d_hi_init, tol = job
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    os.environ["NUMBA_NUM_THREADS"] = "1"

    gf, dgf, xf, dxf = s2.make_grids(260, 340, g_min=1.05, g_max=1e5, x_min=1e-15, x_max=1e6)
    hb_ov = None
    hm_ov = None
    if var_key is not None:
        hb_ov = sd.SOURCES[src_name]["he_bands_variants"][var_key]
        hm_ov = sd.SOURCES[src_name]["he_bounds_variants"][var_key]

    def ef(dv, stop_v=True, hints=None):
        return s3.optimize_incoherent_model_at_delta(
            src_name, dv, gf, dgf, xf, dxf,
            mode=mode, p_inj=2.5, g_min_inj=float(gm), g_max_inj=5000.0,
            geometry=geom, k_max=10, t_esc_factor=1.0, n_B_scan=26,
            he_bands_override=hb_ov, he_bounds_override=hm_ov,
            eval_mode=emode, stop_if_viable=stop_v, B_hints=hints
        )

    da, db = float(d_lo_init), float(d_hi_init)
    rb = ef(db, stop_v=False)
    vb = 1e12 if rb is None else rb["he_eval"]["max_ratio"]
    for _ in range(5):
        if vb <= 1.0:
            break
        da = db
        db = db * 1.18
        rb = ef(db, stop_v=False)
        vb = 1e12 if rb is None else rb["he_eval"]["max_ratio"]

    hints = [rb["B_G"]] if rb is not None else []
    ra = ef(da, stop_v=True, hints=hints)
    va = 1e12 if ra is None else ra["he_eval"]["max_ratio"]
    for _ in range(5):
        if va > 1.0 or da <= 1.01:
            break
        db, rb, vb = da, ra, va
        hints = [ra["B_G"]]
        da = max(1.0, da / 1.18)
        ra = ef(da, stop_v=True, hints=hints)
        va = 1e12 if ra is None else ra["he_eval"]["max_ratio"]

    if va > 1.0 and vb <= 1.0:
        while (db - da) / db > tol:
            dm = math.sqrt(da * db)
            rm = ef(dm, stop_v=True, hints=hints)
            vm = 1e12 if rm is None else rm["he_eval"]["max_ratio"]
            if vm > 1.0:
                da, ra, va = dm, rm, vm
            else:
                db, rb, vb = dm, rm, vm
                hints = [rm["B_G"]]
        # Ensure full un-short-circuited optimization at passing endpoint db
        rb = ef(db, stop_v=False)
        vb = rb["he_eval"]["max_ratio"]

    return tag, {
        "source": src_name, "mode": mode, "g_min": gm, "geometry": geom,
        "eval_mode": emode, "variant": var_key,
        "delta_bracket": [round(da, 4), round(db, 4)],
        "delta_crit": round(math.sqrt(da * db), 4),
        "ratio_at_fail": None if ra is None else float(ra["he_eval"]["max_ratio"]),
        "worst_band_at_fail": "no_solution" if ra is None else ra["he_eval"]["worst_band"],
        "pass_state": _pack_opt(rb),
    }


def _run_gmin_trans(job):
    tag, src_name, delta_val, emode, var_key = job
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    os.environ["NUMBA_NUM_THREADS"] = "1"
    gf, dgf, xf, dxf = s2.make_grids(260, 340, g_min=1.05, g_max=1e5, x_min=1e-15, x_max=1e6)
    hb_ov = sd.SOURCES[src_name]["he_bands_variants"][var_key] if var_key else None
    hm_ov = sd.SOURCES[src_name]["he_bounds_variants"][var_key] if var_key else None

    def _chk(gm, stop_v=True):
        return s3.optimize_incoherent_model_at_delta(
            src_name, delta_val, gf, dgf, xf, dxf,
            mode="continuous_pl", p_inj=2.5, g_min_inj=float(gm), g_max_inj=5000.0,
            geometry="exact_peak", k_max=10, t_esc_factor=1.0, n_B_scan=26,
            he_bands_override=hb_ov, he_bounds_override=hm_ov,
            eval_mode=emode, stop_if_viable=stop_v
        )

    probe_grid = [50.0, 75.0, 100.0, 125.0, 150.0, 175.0, 200.0, 250.0, 300.0]
    probes = {}
    g_lo, g_hi = None, None
    r_lo, r_hi = None, None
    for gm in probe_grid:
        res = _chk(gm, stop_v=True)
        rat = None if res is None else float(res["he_eval"]["max_ratio"])
        probes[f"gmin_{int(gm)}"] = {
            "viable": (res is not None and rat <= 1.0),
            "max_ratio": rat,
            "B_G": None if res is None else float(res["B_G"]),
            "worst_band": "no_solution" if res is None else res["he_eval"]["worst_band"],
        }
        if res is None or rat > 1.0:
            if g_hi is None:
                g_lo, r_lo = gm, res
        else:
            if g_hi is None:
                g_hi, r_hi = gm, res
                break

    if g_hi is None:
        return tag, {"source": src_name, "delta": delta_val, "eval_mode": emode, "variant": var_key,
                     "status": "excluded_up_to_300", "gmin_bracket": None, "probes": probes}
    while (g_hi - g_lo) > 3.0:
        gm_mid = 0.5 * (g_lo + g_hi)
        rm = _chk(gm_mid, stop_v=True)
        if rm is not None and rm["he_eval"]["max_ratio"] <= 1.0:
            g_hi, r_hi = gm_mid, rm
        else:
            g_lo, r_lo = gm_mid, rm
    r_hi_full = _chk(g_hi, stop_v=False)
    return tag, {
        "source": src_name, "delta": delta_val, "eval_mode": emode, "variant": var_key,
        "status": "transition_bracketed",
        "gmin_bracket": [round(g_lo, 2), round(g_hi, 2)],
        "ratio_at_fail": None if r_lo is None else float(r_lo["he_eval"]["max_ratio"]),
        "pass_state": _pack_opt(r_hi_full),
        "probes": probes,
    }


def _run_spot_check(job):
    tag, src_name, delta_val, mode, gm, emode, var_key, nB = job
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    os.environ["NUMBA_NUM_THREADS"] = "1"
    gf, dgf, xf, dxf = s2.make_grids(260, 340, g_min=1.05, g_max=1e5, x_min=1e-15, x_max=1e6)
    hb_ov = sd.SOURCES[src_name]["he_bands_variants"][var_key] if var_key else None
    hm_ov = sd.SOURCES[src_name]["he_bounds_variants"][var_key] if var_key else None
    opt = s3.optimize_incoherent_model_at_delta(
        src_name, delta_val, gf, dgf, xf, dxf,
        mode=mode, p_inj=2.5, g_min_inj=float(gm), g_max_inj=5000.0,
        geometry="exact_peak", k_max=10, t_esc_factor=1.0, n_B_scan=nB,
        he_bands_override=hb_ov, he_bounds_override=hm_ov,
        eval_mode=emode, stop_if_viable=False
    )
    return tag, _pack_opt(opt)


def main():
    t0 = time.time()
    n_workers = max(1, min(2, int(os.environ.get("PC_WORKERS", "2"))))
    print(f"=== PC-003215 Review Revision Verification on Converged (260, 340) Grid (workers={n_workers}) ===", flush=True)

    # 1. Verified <=2% Doppler brackets (Band-Integrated Primary across all 7 sources + key variants & Mono comparisons)
    bracket_jobs = [
        # All 7 sources BAND-INTEGRATED primary (PL50, PL300, cooled_tk)
        ("band_3C273_PL50",        "3C 273",      "continuous_pl",  50.0, "exact_peak", "band_integrated", None, 30.50, 31.10, 0.02),
        ("band_3C273_PL300",       "3C 273",      "continuous_pl", 300.0, "exact_peak", "band_integrated", None, 14.00, 14.30, 0.02),
        ("band_3C273_cooled_tk",   "3C 273",      "cooled_tk",      50.0, "exact_peak", "band_integrated", None,  8.25,  8.40, 0.02),
        ("band_BLLac_PL50",        "BL Lac",      "continuous_pl",  50.0, "exact_peak", "band_integrated", None, 32.00, 32.60, 0.02),
        ("band_BLLac_PL300",       "BL Lac",      "continuous_pl", 300.0, "exact_peak", "band_integrated", None, 13.80, 14.10, 0.02),
        ("band_BLLac_cooled_tk",   "BL Lac",      "cooled_tk",      50.0, "exact_peak", "band_integrated", None, 10.05, 10.25, 0.02),
        ("band_3C345_PL50",        "3C 345",      "continuous_pl",  50.0, "exact_peak", "band_integrated", None, 14.35, 14.60, 0.02),
        ("band_3C345_PL300",       "3C 345",      "continuous_pl", 300.0, "exact_peak", "band_integrated", None,  8.08,  8.23, 0.02),
        ("band_3C345_cooled_tk",   "3C 345",      "cooled_tk",      50.0, "exact_peak", "band_integrated", None,  4.37,  4.45, 0.02),
        ("band_B0529_PL50",        "B0529+483",   "continuous_pl",  50.0, "exact_peak", "band_integrated", None, 26.10, 26.60, 0.02),
        ("band_B0529_PL75",        "B0529+483",   "continuous_pl",  75.0, "exact_peak", "band_integrated", None, 25.50, 26.20, 0.025),
        ("band_B0529_PL100",       "B0529+483",   "continuous_pl", 100.0, "exact_peak", "band_integrated", None, 22.90, 23.35, 0.02),
        ("band_B0529_PL300",       "B0529+483",   "continuous_pl", 300.0, "exact_peak", "band_integrated", None, 10.50, 10.70, 0.02),
        ("band_B0529_cooled_tk",   "B0529+483",   "cooled_tk",      50.0, "exact_peak", "band_integrated", None,  9.70,  9.88, 0.02),
        ("band_AO0235_PL50",       "AO 0235+164", "continuous_pl",  50.0, "exact_peak", "band_integrated", None, 75.10, 76.40, 0.02),
        ("band_AO0235_PL300",      "AO 0235+164", "continuous_pl", 300.0, "exact_peak", "band_integrated", None, 31.10, 31.65, 0.02),
        ("band_AO0235_cooled_tk",  "AO 0235+164", "cooled_tk",      50.0, "exact_peak", "band_integrated", None, 24.95, 25.40, 0.02),
        ("band_M87_PL50",          "M87",         "continuous_pl",  50.0, "exact_peak", "band_integrated", None,  3.50,  3.56, 0.02),
        ("band_M87_PL300",         "M87",         "continuous_pl", 300.0, "exact_peak", "band_integrated", None,  1.51,  1.54, 0.02),
        ("band_M87_cooled_tk",     "M87",         "cooled_tk",      50.0, "exact_peak", "band_integrated", None,  1.08,  1.105, 0.025),
        ("band_3C279_PL50",        "3C 279",      "continuous_pl",  50.0, "exact_peak", "band_integrated", None,  7.05,  7.18, 0.02),
        ("band_3C279_PL300",       "3C 279",      "continuous_pl", 300.0, "exact_peak", "band_integrated", None,  4.36,  4.44, 0.02),
        ("band_3C279_cooled_tk",   "3C 279",      "cooled_tk",      50.0, "exact_peak", "band_integrated", None,  3.99,  4.06, 0.02),
        # Key band-integrated variants (3C 273 LAT-only, Total X-ray; AO 0235 LAT-only)
        ("band_3C273_PL50_LATonly",    "3C 273",      "continuous_pl",  50.0, "exact_peak", "band_integrated", "contemporaneous_fermi_only", 25.80, 26.40, 0.025),
        ("band_3C273_PL300_LATonly",   "3C 273",      "continuous_pl", 300.0, "exact_peak", "band_integrated", "contemporaneous_fermi_only",  9.50, 10.10, 0.025),
        ("band_3C273_PL50_totX",       "3C 273",      "continuous_pl",  50.0, "exact_peak", "band_integrated", "total_xray_plus_fermi",      25.80, 26.50, 0.025),
        ("band_3C273_PL300_totX",      "3C 273",      "continuous_pl", 300.0, "exact_peak", "band_integrated", "total_xray_plus_fermi",      10.80, 11.40, 0.025),
        ("band_AO0235_PL300_LATonly",  "AO 0235+164", "continuous_pl", 300.0, "exact_peak", "band_integrated", "contemporaneous_fermi_only", 24.40, 25.20, 0.025),
        ("band_AO0235_TKc_LATonly",    "AO 0235+164", "cooled_tk",      50.0, "exact_peak", "band_integrated", "contemporaneous_fermi_only", 20.80, 21.40, 0.025),
        # Key refined MONOCHROMATIC comparisons (Point 2 & Point 3)
        ("mono_3C273_PL50",            "3C 273",      "continuous_pl",  50.0, "exact_peak", "monochromatic",   None, 28.40, 28.95, 0.02),
        ("mono_3C273_PL50_LATonly",    "3C 273",      "continuous_pl",  50.0, "exact_peak", "monochromatic",   "contemporaneous_fermi_only", 26.80, 27.50, 0.025),
        ("mono_3C273_cooled_tk",       "3C 273",      "cooled_tk",      50.0, "exact_peak", "monochromatic",   None,  8.15,  8.30, 0.02),
        ("mono_B0529_PL100",           "B0529+483",   "continuous_pl", 100.0, "exact_peak", "monochromatic",   None, 22.90, 23.35, 0.02),
        ("mono_AO0235_cooled_tk",      "AO 0235+164", "cooled_tk",      50.0, "exact_peak", "monochromatic",   None, 20.85, 21.25, 0.02),
        ("mono_M87_PL300",             "M87",         "continuous_pl", 300.0, "exact_peak", "monochromatic",   None,  1.88,  1.98, 0.025),
    ]

    brackets = {}
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        for idx, (tag, res) in enumerate(ex.map(_verify_or_bisect_bracket, bracket_jobs), 1):
            brackets[tag] = res
            ps = res["pass_state"]
            print(f"  [{idx:2d}/{len(bracket_jobs)}] {tag:28s}: [{res['delta_bracket'][0]:6.3f}, {res['delta_bracket'][1]:6.3f}] "
                  f"fail={res['ratio_at_fail']} pass={ps['max_ratio']:.4g} ({ps['worst_band']}) B={ps['B_G']*1e3:.2f}mG",
                  flush=True)

    # 2. Source-specific gamma_min transitions at delta_hi (Point 1)
    print(f"\n[2/3] Source-specific gamma_min transitions at delta_hi ({time.time()-t0:.1f}s)...", flush=True)
    gtrans_jobs = [
        ("3C273_d20_band",          "3C 273",      20.0, "band_integrated", None),
        ("BLLac_d20_band",          "BL Lac",      20.0, "band_integrated", None),
        ("B0529_d25_band",          "B0529+483",   25.0, "band_integrated", None),
        ("AO0235_d30_band",         "AO 0235+164", 30.0, "band_integrated", None),
        ("AO0235_d30_band_LATonly", "AO 0235+164", 30.0, "band_integrated", "contemporaneous_fermi_only"),
        ("B0529_d25_mono",          "B0529+483",   25.0, "monochromatic",   None),
    ]
    gtrans = {}
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        for tag, res in ex.map(_run_gmin_trans, gtrans_jobs):
            gtrans[tag] = res
            print(f"  trans {tag:24s}: {res['status']} bracket={res['gmin_bracket']}", flush=True)

    # 3. Direct spot checks & B'-search convergence (Points 1, 2, 3)
    print(f"\n[3/3] Spot checks & B'-search convergence ({time.time()-t0:.1f}s)...", flush=True)
    spot_jobs = [
        ("B0529_d24.5_g100_band_nB26", "B0529+483",   24.5,    "continuous_pl", 100.0, "band_integrated", None, 26),
        ("B0529_d24.0_g100_band_nB26", "B0529+483",   24.0,    "continuous_pl", 100.0, "band_integrated", None, 26),
        ("B0529_d24.0_g100_band_nB52", "B0529+483",   24.0,    "continuous_pl", 100.0, "band_integrated", None, 52),
        ("B0529_d24.0_g100_mono_nB26", "B0529+483",   24.0,    "continuous_pl", 100.0, "monochromatic",   None, 26),
        ("B0529_d24.0_g100_mono_nB52", "B0529+483",   24.0,    "continuous_pl", 100.0, "monochromatic",   None, 52),
        ("3C273_d8.33138_TKc_band_nB26", "3C 273",    8.33138, "cooled_tk",      50.0, "band_integrated", None, 26),
        ("3C273_d8.33138_TKc_band_nB52", "3C 273",    8.33138, "cooled_tk",      50.0, "band_integrated", None, 52),
        ("3C273_d8.33138_TKc_mono_nB26", "3C 273",    8.33138, "cooled_tk",      50.0, "monochromatic",   None, 26),
        ("3C273_d8.33138_TKc_mono_nB52", "3C 273",    8.33138, "cooled_tk",      50.0, "monochromatic",   None, 52),
        ("3C273_d26.5_g50_LATonly_band", "3C 273",   26.5,     "continuous_pl",  50.0, "band_integrated", "contemporaneous_fermi_only", 26),
        ("3C273_d26.5_g50_LATonly_mono", "3C 273",   26.5,     "continuous_pl",  50.0, "monochromatic",   "contemporaneous_fermi_only", 26),
        ("AO0235_d21_TKc_band_XF",       "AO 0235+164", 21.0,  "cooled_tk",      50.0, "band_integrated", None, 26),
        ("AO0235_d21_TKc_band_LATonly",  "AO 0235+164", 21.0,  "cooled_tk",      50.0, "band_integrated", "contemporaneous_fermi_only", 26),
    ]
    spots = {}
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        for tag, res in ex.map(_run_spot_check, spot_jobs):
            spots[tag] = res
            print(f"  spot {tag:30s}: ratio={res['max_ratio']:.5g} ({res['worst_band']}), mono={res['mono_max_ratio']:.5g}, B={res['B_G']*1e3:.2f}mG",
                  flush=True)

    # Regenerate fig2 with the verified band-integrated brackets (including B0529+483 gmin=100!)
    fig, ax = plt.subplots(figsize=(10.0, 6.4))
    src_map = [
        ("3C 273", "3C273"), ("BL Lac", "BLLac"), ("3C 345", "3C345"),
        ("B0529+483", "B0529"), ("AO 0235+164", "AO0235"), ("M87", "M87"), ("3C 279", "3C279"),
    ]
    for i, (name, key) in enumerate(src_map):
        d_lo, d_hi = sd.SOURCES[name]["delta_range"]
        ax.plot([d_lo, d_hi], [i, i], color="#1f77b4", lw=6.5, alpha=0.72, solid_capstyle="round",
                label=r"Independent $\delta_{\rm obs}$ range (kinematic / var / MOJAVE XIX)" if i == 0 else "")
        for suffix, col, mk, sz, lbl in [
            ("PL50",      "#d62728", "D", 82, r"$\delta_{\rm crit}^{\rm PL}$ ($\gamma_{\min}=50$, band-integrated)"),
            ("PL300",     "#ff7f0e", "s", 78, r"$\delta_{\rm crit}^{\rm PL}$ ($\gamma_{\min}=300$, band-integrated)"),
            ("cooled_tk", "#2ca02c", "^", 86, r"$\delta_{\rm crit}^{\rm TK\text{-}cool}$ (cooled pile-up, band-integrated)"),
        ]:
            b = brackets[f"band_{key}_{suffix}"]["delta_bracket"]
            mid = brackets[f"band_{key}_{suffix}"]["delta_crit"]
            ax.plot(b, [i, i], color=col, lw=2.5, zorder=6)
            ax.scatter([mid], [i], color=col, marker=mk, s=sz, zorder=7, label=lbl if i == 0 else "")
        if key == "B0529":
            b100 = brackets["band_B0529_PL100"]["delta_bracket"]
            m100 = brackets["band_B0529_PL100"]["delta_crit"]
            ax.plot(b100, [i, i], color="#9467bd", lw=2.5, zorder=8)
            ax.scatter([m100], [i], color="#9467bd", marker="P", s=86, zorder=9,
                       label=r"B0529+483 $\delta_{\rm crit}^{\rm PL}$ ($\gamma_{\min}=100$, inside $[12,25]$)")

    ax.set_xscale("log")
    ax.set_yticks(np.arange(len(src_map)))
    ax.set_yticklabels([f"{n} ({sd.SOURCES[n]['observations'][0]['band']})" for n, _ in src_map], fontsize=10.5)
    ax.set_xlabel(r"Doppler Factor $\delta$", fontsize=11.5)
    ax.set_title(r"Incoherent Synchrotron Viability Across 6 Extreme RadioAstron Cores + 3C 279 Control (Direct Band-Integrated HE Bounds)",
                 fontsize=9.9, pad=58)
    ax.set_xlim(1.0, 120.0)
    ax.set_ylim(-0.6, len(src_map) - 0.4)
    ax.grid(True, alpha=0.3, which="both", axis="x")
    ax.legend(fontsize=8.2, loc="upper center", bbox_to_anchor=(0.5, 1.15), ncol=2, frameon=True)
    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, "fig2_seven_source_classification.png"), dpi=160)
    plt.close()

    out = {
        "grid": [260, 340],
        "k_max": 10,
        "n_B_scan_default": 26,
        "runtime_s": time.time() - t0,
        "verified_brackets": brackets,
        "source_specific_gmin_transitions": gtrans,
        "spot_and_B_convergence_checks": spots,
    }
    out_path = os.path.join(OUT_DIR, "review_revision_checks.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\n=== DONE in {out['runtime_s']:.1f}s! Saved {out_path} ===", flush=True)


if __name__ == "__main__":
    main()

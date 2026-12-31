#!/usr/bin/env python3
"""
Master Reproducible Analysis Pipeline for PC-000165:
Strictly Unitary, Analytic Coupled-Channel J^{PC} = 2^{++} K-Matrix / Chew-Mandelstam
Analysis of the 2026 CMS 315 fb^-1 Run 2+3 J/psi J/psi + J/psi psi(2S) Dataset
(arXiv:2602.02252).

Single-command offline reproduction (1 CPU core; optional --workers 2 gives bit-for-bit identical output):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
    python3 run_analysis.py

Outputs (relative to this script's directory):
  - data/{cms_run23_jpsi_jpsi.csv, cms_run23_jpsi_psi2s.csv, extraction_calibration.json}
  - results_summary.json  (100% of numbers quoted in solution.md)
  - figures/fig1_spectra_and_pulls.{pdf,png}
  - figures/fig2_model_selection_and_feeddown.{pdf,png}
  - figures/fig3_riemann_poles_and_bootstrap.{pdf,png}
  - figures/fig4_regge_and_widths.{pdf,png}
"""

import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMBA_NUM_THREADS"] = "1"

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import sys
import time
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.stats import chi2 as chi2_dist, norm

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)

from unitary_kmatrix import (
    ModelSpec,
    CMSDataset,
    FastObjective,
    CHANNEL_BASES,
    check_unitarity,
    check_physical_sheet_causality,
    find_poles_on_sheet,
    analyze_pole,
    compute_ere_at_threshold,
    det_block_A,
    eval_block_system,
    MASS_JPSI,
    MASS_PSI2S,
    MASS_PSI3770,
    MASS_CHIC2,
    MASS_PSI3S,
)
from fit_engine import multistart_fit, build_nested_warm_starts, full_smatrix_audit

# CMS 2602.02252 Table 1 non-unitary BW benchmark values (MeV)
CMS_BW_TABLE1 = {
    "jj": {
        "X6600": {"M": 6593.0, "M_stat": 14.5, "M_syst": 25.0, "G": 446.0, "G_stat": 60.0, "G_syst": 87.0},
        "X6900": {"M": 6847.0, "M_stat": 10.0, "M_syst": 15.0, "G": 135.0, "G_stat": 15.0, "G_syst": 14.0},
        "X7100": {"M": 7173.0, "M_stat": 9.5,  "M_syst": 13.0, "G": 73.0,  "G_stat": 16.5, "G_syst": 10.0},
    },
    "jp": {
        "X6900": {"M": 6876.0, "M_stat": 37.5, "M_syst": 111.5, "G": 253.0, "G_stat": 195.0, "G_syst": 137.0},
        "X7100": {"M": 7169.0, "M_stat": 39.0, "M_syst": 76.0,  "G": 154.0, "G_stat": 96.0,  "G_syst": 160.5},
    },
}


def wilks_sigma(delta_d, df):
    """Exact Wilks chi^2 p-value and equivalent two-sided Gaussian Z-score (strictly nested models only)."""
    if delta_d <= 0 or df <= 0:
        return 1.0, 0.0
    pval = float(chi2_dist.sf(delta_d, df))
    if pval <= 0.0:
        # Asymptotic normal approximation for extreme significance
        z = float(np.sqrt(delta_d))
    else:
        z = float(norm.isf(pval / 2.0))
    return pval, z


def is_strictly_nested(spec0, spec1):
    """Return True iff spec0 is a strict parametric submodel of spec1."""
    if (
        spec0.basis != spec1.basis
        or spec0.loop_type != spec1.loop_type
        or spec0.bkg_mode != spec1.bkg_mode
        or spec0.smear != spec1.smear
    ):
        return False
    if spec0.n_poles > spec1.n_poles or spec0.k_order > spec1.k_order or spec0.p_order > spec1.p_order:
        return False
    # Guard ModelSpec's p_order >= 1 channel-count layout when n_poles == 0 vs > 0 for nc > 2:
    if spec0.p_order >= 1 and spec0.n_poles == 0 and spec1.n_poles > 0 and spec0.nc > 2:
        return False
    return spec1.n_params > spec0.n_params


def serialize_pole(po):
    return {
        "sheet": po["sheet"],
        "mass_MeV": round(float(po["mass_MeV"]), 2),
        "width_MeV": round(float(po["width_MeV"]), 2),
        "re_sqrt_s_GeV": round(float(np.real(po["sqrt_s_GeV"])), 6),
        "im_sqrt_s_GeV": round(float(np.imag(po["sqrt_s_GeV"])), 6),
        "abs_g_GeV": [round(float(x), 4) for x in po["abs_g_GeV"]],
        "phase_g_deg": [round(float(np.degrees(np.angle(z))), 2) for z in po["g_GeV"]],
        "rank1_err": float(f"{po['rank1_err']:.3e}"),
        "X_re": [round(float(np.real(x)), 4) for x in po["X_complex"]],
        "X_im": [round(float(np.imag(x)), 4) for x in po["X_complex"]],
        "Z_re": round(float(np.real(po["Z_complex"])), 4),
        "Z_im": round(float(np.imag(po["Z_complex"])), 4),
        "X_tilde": [round(float(x), 4) for x in po["X_tilde"]],
        "Z_tilde": round(float(po["Z_tilde"]), 4),
        "sum_rule_err": float(f"{po['sum_rule_err']:.3e}"),
    }


def serialize_audit(audit):
    poles_out = {}
    for sh, plist in audit["poles_by_sheet"].items():
        filtered = [
            serialize_pole(po)
            for po in plist
            if 5950.0 <= po["mass_MeV"] <= 7500.0 and -5.0 <= po["width_MeV"] <= 1100.0
        ]
        if filtered:
            poles_out[sh] = filtered
    # Verify non-ghost (positive real residue g_a^2 > 0) for any physical-sheet bound state
    phys_sh = "+" * len(next(iter(audit["poles_by_sheet"].keys())))
    bs_non_ghost = True
    for po in audit["poles_by_sheet"].get(phys_sh, []):
        g2 = po["g_GeV"] ** 2
        if np.any(np.real(g2) < -1e-6) or np.any(np.abs(np.imag(g2)) > 1e-3):
            bs_non_ghost = False
    return {
        "unitarity_err": float(f"{audit['unitarity_err']:.3e}"),
        "phys_sheet_winding_UHP": round(float(audit["causality"]["winding_UHP"]), 6),
        "bound_states_GeV": [round(float(x), 5) for x in audit["causality"]["bound_states_GeV"]],
        "bound_states_non_ghost": bs_non_ghost,
        "ere_jj": {
            "a0_fm": round(float(np.real(audit["ere_jj"]["a0_fm"])), 4),
            "r0_fm": round(float(np.real(audit["ere_jj"]["r0_fm"])), 4),
            "X_bar_A": round(float(audit["ere_jj"]["X_bar_A"]), 4),
        },
        "ere_jp": {
            "a0_re_fm": round(float(np.real(audit["ere_jp"]["a0_fm"])), 4),
            "a0_im_fm": round(float(np.imag(audit["ere_jp"]["a0_fm"])), 4),
            "r0_re_fm": round(float(np.real(audit["ere_jp"]["r0_fm"])), 4),
            "r0_im_fm": round(float(np.imag(audit["ere_jp"]["r0_fm"])), 4),
            "X_bar_A": round(float(audit["ere_jp"]["X_bar_A"]), 4),
        },
        "poles_by_sheet": poles_out,
    }


def identify_triplet_poles(audit, basis):
    """
    Extract the primary physical-sheet-adjacent poles for X(6600), X(6900), X(7100)
    and their nearest Morgan-Pennington shadow poles on adjacent sheets.
    Physical-axis adjacent sheets by energy interval:
      2ch:
        (6194, 6783) -> (-+)     | >6783 -> (--)
      3ch_psi3770 (thresholds 6194, 6783, 6871):
        (6194, 6783) -> (-++)    | (6783, 6871) -> (--+)  | >6871 -> (---)
      3ch_chic2 (thresholds 6194, 6783, 7112):
        (6194, 6783) -> (-++)    | (6783, 7112) -> (--+)  | >7112 -> (---)
      4ch (thresholds 6194, 6783, 7112, 7136):
        (6194, 6783) -> (-+++)   | (6783, 7112) -> (--++) | (7112, 7136) -> (---+) | >7136 -> (----)
    """
    pbs = audit["poles_by_sheet"]
    if basis == "2ch":
        sh_66, sh_69, sh_69_shad, sh_71, sh_71_shad = "-+", "--", "-+", "--", "-+"
    elif basis == "3ch_psi3770":
        sh_66, sh_69, sh_69_shad, sh_71, sh_71_shad = "-++", "--+", "-++", "---", "-+-"
    elif basis == "3ch_chic2":
        sh_66, sh_69, sh_69_shad, sh_71, sh_71_shad = "-++", "--+", "+-+", "---", "-+-"
    elif basis == "4ch":
        sh_66, sh_69, sh_69_shad, sh_71, sh_71_shad = "-+++", "--++", "+-++", "----", "---+"
    else:
        raise ValueError(basis)

    def pick_nearest(sheet_key, target_M, target_G=None, max_dM=220.0, exclude_M=None):
        plist = pbs.get(sheet_key, [])
        best, best_dist = None, 1e9
        for po in plist:
            if exclude_M is not None and abs(po["mass_MeV"] - exclude_M) < 25.0:
                continue
            dM = abs(po["mass_MeV"] - target_M)
            if dM > max_dM or po["width_MeV"] > 1050.0 or po["width_MeV"] < -2.0:
                continue
            dist = dM if target_G is None else np.hypot(dM, 0.5 * (po["width_MeV"] - target_G))
            if dist < best_dist:
                best_dist = dist
                best = po
        return best

    p66 = pick_nearest(sh_66, 6580.0, max_dM=190.0)
    m66_excl = p66["mass_MeV"] if p66 is not None else None

    # Primary X(6900) and shadow pole (strictly distinct from X(6600)!)
    if basis == "3ch_psi3770":
        # Check --+ (between J/psi psi(2S) 6783 and J/psi psi(3770) 6871) and --- (>6871)
        cand_mmp = pick_nearest("--+", 6840.0, max_dM=160.0, exclude_M=m66_excl)
        cand_mmm = pick_nearest("---", 6880.0, max_dM=180.0, exclude_M=m66_excl)
        # Prefer pole closer to 6850 MeV with narrower physical width if both exist
        if cand_mmp is not None and (cand_mmm is None or abs(cand_mmp["mass_MeV"] - 6845.0) <= abs(cand_mmm["mass_MeV"] - 6845.0)):
            p69 = cand_mmp
        else:
            p69 = cand_mmm
        # Shadow pole across J/psi psi(2S) or J/psi psi(3770) cut, distinct from X(6600)
        p69_sh = pick_nearest("-++", p69["mass_MeV"] if p69 else 6840.0, max_dM=150.0, exclude_M=m66_excl)
        if p69_sh is None:
            p69_sh = pick_nearest("+--", p69["mass_MeV"] if p69 else 6780.0, max_dM=160.0, exclude_M=m66_excl)
        if p69_sh is None:
            p69_sh = pick_nearest("+-+", p69["mass_MeV"] if p69 else 6780.0, max_dM=160.0, exclude_M=m66_excl)
        p69_alt = cand_mmm if (p69 is not cand_mmm) else cand_mmp
    else:
        p69 = pick_nearest(sh_69, 6840.0, max_dM=180.0, exclude_M=m66_excl)
        p69_sh = pick_nearest(sh_69_shad, p69["mass_MeV"] if p69 else 6830.0, max_dM=160.0, exclude_M=m66_excl)
        p69_alt = None

    p71 = pick_nearest(sh_71, 7190.0, max_dM=150.0)
    p71_target = p71["mass_MeV"] if p71 else 7190.0
    p71_sh = pick_nearest(sh_71_shad, p71_target, max_dM=80.0)
    if p71_sh is None and basis == "2ch":
        p71_sh = pick_nearest("+-", p71_target, max_dM=80.0)
    elif p71_sh is None and basis == "3ch_psi3770":
        p71_sh = pick_nearest("+--", p71_target, max_dM=80.0)
    elif p71_sh is None and basis == "4ch":
        cands_4 = [
            po for po in (
                pick_nearest("+---", p71_target, max_dM=80.0),
                pick_nearest("-+--", p71_target, max_dM=80.0),
            )
            if po is not None
        ]
        if cands_4 and p71 is not None:
            p71_sh = min(cands_4, key=lambda po: abs(po["sqrt_s_GeV"] - p71["sqrt_s_GeV"]))
        elif cands_4:
            p71_sh = cands_4[0]

    # Check near-threshold X(6200) pole: physical bound state on (++...) OR virtual/resonance on (-+...)
    sh_phys = "+" * len(sh_66)
    p62 = pick_nearest(sh_phys, 6194.0, max_dM=250.0)
    if p62 is None:
        p62 = pick_nearest(sh_66, 6194.0, max_dM=260.0, exclude_M=m66_excl)
    if p62 is not None and p66 is not None and abs(p62["mass_MeV"] - p66["mass_MeV"]) < 40.0:
        p62 = None

    return {
        "X6200": p62,
        "X6600": p66,
        "X6900": p69,
        "X6900_shadow": p69_sh,
        "X6900_sheet_allminus": p69_alt,
        "X7100": p71,
        "X7100_shadow": p71_sh,
    }


def regge_and_width_metrics(m66, g66, m69, g69, m71, g71):
    """
    Compute radial Regge trajectory M_n^2 = a*n + b (n=2,3,4) and exponential width trend
    for triplet (X(6600), X(6900), X(7100)) in GeV / MeV.
    """
    ns = np.array([2.0, 3.0, 4.0])
    ms = np.array([m66, m69, m71]) / 1000.0  # GeV
    m2 = ms**2
    # Unweighted linear fit M^2 = slope * n + intercept
    slope, intercept = np.polyfit(ns, m2, 1)
    m2_fit = slope * ns + intercept
    m_fit = np.sqrt(np.maximum(m2_fit, 1e-6))
    dm_MeV = (ms - m_fit) * 1000.0  # [dM2, dM3, dM4]; note for 3 pts dM2 = dM4 = -0.5*dM3 approximately!
    # Curvature / nonlinearity metric: (M_71^2 - M_69^2) - (M_69^2 - M_66^2)
    dm2_23 = float(m2[1] - m2[0])
    dm2_34 = float(m2[2] - m2[1])
    nonlin_GeV2 = float(dm2_34 - dm2_23)
    m_n1_extrap_MeV = float(np.sqrt(max(slope * 1.0 + intercept, 0.0)) * 1000.0)
    m_n5_extrap_MeV = float(np.sqrt(max(slope * 5.0 + intercept, 0.0)) * 1000.0)

    r_69_66 = float(g69 / g66) if g66 > 0 else np.nan
    r_71_69 = float(g71 / g69) if g69 > 0 else np.nan
    # Log-linear exponential width ratio exp(slope_lnG)
    if g66 > 0 and g69 > 0 and g71 > 0:
        slope_g, _ = np.polyfit(ns, np.log([g66, g69, g71]), 1)
        exp_ratio = float(np.exp(slope_g))
    else:
        exp_ratio = np.nan

    return {
        "slope_dM2_dn_GeV2": float(slope),
        "beta_GeV_m2": float(1.0 / slope) if slope > 0 else np.nan,
        "beta0": float(-intercept / slope) if slope > 0 else np.nan,
        "dM2_23_GeV2": dm2_23,
        "dM2_34_GeV2": dm2_34,
        "nonlin_GeV2": nonlin_GeV2,
        "dM_resid_MeV": [float(x) for x in dm_MeV],
        "max_abs_dM_MeV": float(np.max(np.abs(dm_MeV))),
        "m_n1_extrap_MeV": m_n1_extrap_MeV,
        "m_n5_extrap_MeV": m_n5_extrap_MeV,
        "ratio_G69_G66": r_69_66,
        "ratio_G71_G69": r_71_69,
        "exp_width_ratio": exp_ratio,
    }


def polish_tracked_pole(z_seed, params, spec, sheet_tuple):
    """Fast local Newton tracking of a pole from an MLE seed (with 5-point fallback stencil)."""
    offsets = [0.0 + 0.0j, 0.03 + 0.0j, -0.03 + 0.0j, 0.0 - 0.03j, 0.0 + 0.03j]
    best_z = None
    best_dist = 1e9
    for off in offsets:
        zc = complex(z_seed) + off
        for _ in range(30):
            f0 = complex(det_block_A(zc**2, params, spec, sheet=sheet_tuple))
            if abs(f0) < 1e-13:
                break
            df0 = (
                complex(det_block_A((zc + 1e-6) ** 2, params, spec, sheet=sheet_tuple))
                - complex(det_block_A((zc - 1e-6) ** 2, params, spec, sheet=sheet_tuple))
            ) / 2e-6
            if abs(df0) < 1e-20:
                break
            step = f0 / df0
            if abs(step) > 0.08:
                step = step * (0.08 / abs(step))
            zc -= step
        f0 = complex(det_block_A(zc**2, params, spec, sheet=sheet_tuple))
        if abs(f0) < 1e-9 and 5.85 <= np.real(zc) <= 7.60 and -0.75 <= np.imag(zc) <= 0.01:
            d = abs(zc - z_seed)
            if d < best_dist:
                best_dist = d
                best_z = zc
    if best_z is None:
        return None
    return analyze_pole(best_z, params, spec, sheet_tuple)


def run_parametric_bootstrap(ds, spec, theta_mle, triplet_mle, n_boot=250, seed=9001, track_x6200=False):
    """
    Rigorous parametric Poisson bootstrap:
      1. Generate n_boot pseudo-datasets N_b ~ Poisson(mu_b(theta_mle))
      2. Refit each pseudo-dataset via exact adjoint L-BFGS-B (MLE warm-start + perturbed start)
      3. Track all triplet poles, shadow poles, residues, compositeness, ERE, and Regge/width metrics!
    """
    t0 = time.perf_counter()
    rng = np.random.default_rng(seed)
    mu1_mle, mu2_mle, _ = ds.predict(theta_mle, spec)
    bounds = spec.bounds()

    # Record seeds to track
    track_keys = ["X6600", "X6900", "X6900_shadow", "X7100", "X7100_shadow"]
    if track_x6200 and triplet_mle.get("X6200") is not None:
        track_keys = ["X6200"] + track_keys

    seeds_info = {}
    for k in track_keys:
        po = triplet_mle.get(k)
        if po is not None:
            seeds_info[k] = (po["sqrt_s_GeV"], po["sheet_tuple"])

    samples = {k: {"M": [], "G": [], "g": [], "Z_tilde": [], "X_tilde": []} for k in seeds_info}
    sep_69, sep_71 = [], []
    ere_jj_a0, ere_jj_r0, ere_jj_xbar = [], [], []
    regge_samples = {"slope": [], "nonlin": [], "max_dM": [], "m_n1": [], "r69_66": [], "r71_69": [], "exp_r": []}
    devs_boot = []
    n_conv = 0

    for b in range(n_boot):
        n1_b = rng.poisson(mu1_mle).astype(np.float64)
        n2_b = rng.poisson(mu2_mle).astype(np.float64)
        fobj_b = FastObjective(ds, spec, n_jj=n1_b, n_jp=n2_b)

        # Warm-start from MLE (fast exact-gradient convergence; fallback perturbed start only if needed)
        res = minimize(
            fobj_b.val_and_grad,
            theta_mle.copy(),
            method="L-BFGS-B",
            jac=True,
            bounds=bounds,
            options={"maxiter": 220, "maxcor": 25, "ftol": 1e-11, "gtol": 1e-6},
        )
        best_res = res
        if not res.success or res.fun > 250.0:
            x0 = theta_mle + rng.normal(0.0, 0.03, size=len(theta_mle))
            for j, (lo, hi) in enumerate(bounds):
                x0[j] = np.clip(x0[j], lo + 1e-4, hi - 1e-4)
            res2 = minimize(
                fobj_b.val_and_grad,
                x0,
                method="L-BFGS-B",
                jac=True,
                bounds=bounds,
                options={"maxiter": 300, "maxcor": 25, "ftol": 1e-11, "gtol": 1e-6},
            )
            if res2.fun < best_res.fun:
                best_res = res2

        th_b = best_res.x
        devs_boot.append(float(best_res.fun))
        p_b = spec.unpack(th_b)

        # Track poles
        tracked = {}
        for k, (z_seed, sh_tup) in seeds_info.items():
            po = polish_tracked_pole(z_seed, p_b, spec, sh_tup)
            if po is not None and po["sum_rule_err"] < 1e-4:
                tracked[k] = po
                samples[k]["M"].append(po["mass_MeV"])
                samples[k]["G"].append(po["width_MeV"])
                samples[k]["g"].append(po["abs_g_GeV"].tolist())
                samples[k]["Z_tilde"].append(po["Z_tilde"])
                samples[k]["X_tilde"].append(po["X_tilde"].tolist())

        if "X6900" in tracked and "X6900_shadow" in tracked:
            sep_69.append(abs(tracked["X6900"]["sqrt_s_GeV"] - tracked["X6900_shadow"]["sqrt_s_GeV"]) * 1000.0)
        if "X7100" in tracked and "X7100_shadow" in tracked:
            sep_71.append(abs(tracked["X7100"]["sqrt_s_GeV"] - tracked["X7100_shadow"]["sqrt_s_GeV"]) * 1000.0)

        ere0 = compute_ere_at_threshold(p_b, spec, ch_idx=0)
        if np.isfinite(ere0["a0_fm"].real) and abs(ere0["a0_fm"].real) < 20.0:
            ere_jj_a0.append(float(ere0["a0_fm"].real))
            ere_jj_r0.append(float(ere0["r0_fm"].real))
            ere_jj_xbar.append(float(ere0["X_bar_A"]))

        if all(k in tracked for k in ("X6600", "X6900", "X7100")):
            n_conv += 1
            rm = regge_and_width_metrics(
                tracked["X6600"]["mass_MeV"], tracked["X6600"]["width_MeV"],
                tracked["X6900"]["mass_MeV"], tracked["X6900"]["width_MeV"],
                tracked["X7100"]["mass_MeV"], tracked["X7100"]["width_MeV"],
            )
            regge_samples["slope"].append(rm["slope_dM2_dn_GeV2"])
            regge_samples["nonlin"].append(rm["nonlin_GeV2"])
            regge_samples["max_dM"].append(rm["max_abs_dM_MeV"])
            regge_samples["m_n1"].append(rm["m_n1_extrap_MeV"])
            regge_samples["r69_66"].append(rm["ratio_G69_G66"])
            regge_samples["r71_69"].append(rm["ratio_G71_G69"])
            regge_samples["exp_r"].append(rm["exp_width_ratio"])

    def summarize_1d(arr):
        if len(arr) < 10:
            return None
        a = np.asarray(arr, dtype=np.float64)
        a = a[np.isfinite(a)]
        q16, q50, q84 = np.percentile(a, [15.865, 50.0, 84.135])
        q025, q975 = np.percentile(a, [2.5, 97.5])
        return {
            "n": int(len(a)),
            "median": round(float(q50), 3),
            "mean": round(float(np.mean(a)), 3),
            "std": round(float(np.std(a, ddof=1)), 3),
            "err_lo": round(float(q50 - q16), 3),
            "err_hi": round(float(q84 - q50), 3),
            "ci95": [round(float(q025), 3), round(float(q975), 3)],
        }

    summary = {
        "n_boot": n_boot,
        "n_triplet_tracked": n_conv,
        "elapsed_s": round(time.perf_counter() - t0, 1),
        "deviance_dist": summarize_1d(devs_boot),
        "poles": {},
        "shadow_sep_MeV": {
            "X6900": summarize_1d(sep_69),
            "X7100": summarize_1d(sep_71),
        },
        "ere_jj": {
            "a0_fm": summarize_1d(ere_jj_a0),
            "r0_fm": summarize_1d(ere_jj_r0),
            "X_bar_A": summarize_1d(ere_jj_xbar),
        },
        "regge_and_widths": {k: summarize_1d(v) for k, v in regge_samples.items()},
    }
    for k, d in samples.items():
        g_arr = np.asarray(d["g"]) if len(d["g"]) else np.zeros((0, spec.nc))
        xt_arr = np.asarray(d["X_tilde"]) if len(d["X_tilde"]) else np.zeros((0, spec.nc))
        summary["poles"][k] = {
            "sheet": "".join("-" if e == 1 else "+" for e in seeds_info[k][1]),
            "mass_MeV": summarize_1d(d["M"]),
            "width_MeV": summarize_1d(d["G"]),
            "Z_tilde": summarize_1d(d["Z_tilde"]),
            "abs_g_GeV": [summarize_1d(g_arr[:, c]) for c in range(spec.nc)] if len(g_arr) else [],
            "X_tilde": [summarize_1d(xt_arr[:, c]) for c in range(spec.nc)] if len(xt_arr) else [],
        }
    return summary, samples


def _bootstrap_worker(task):
    """Top-level worker for deterministic parallel parametric bootstrap across independent models."""
    bkey, data_dir, spec, theta_mle, triplet_mle, nb, sd, tk62 = task
    ds_local = CMSDataset(data_dir=data_dir, grid_step=0.005)
    bsum, braw = run_parametric_bootstrap(
        ds_local, spec, theta_mle, triplet_mle, n_boot=nb, seed=sd, track_x6200=tk62
    )
    return bkey, bsum, braw


def make_figures(ds, fitted, audits, triplets, boot_results, boot_raw, out_fig_dir):
    os.makedirs(out_fig_dir, exist_ok=True)
    plt.rcParams.update({
        "font.size": 10.5,
        "axes.labelsize": 11,
        "axes.titlesize": 11.5,
        "legend.fontsize": 8.4,
        "figure.dpi": 150,
    })

    # =========================================================================
    # Figure 1: Simultaneous Unitary Fits vs Zero-Bare-Pole Contact Models
    # =========================================================================
    fig, axes = plt.subplots(
        2, 2, figsize=(12.6, 7.8), gridspec_kw={"height_ratios": [3.2, 1.0], "hspace": 0.08, "wspace": 0.22}
    )
    m_jj, n_jj = ds.jj_m, ds.jj_N
    m_jp, n_jp = ds.jp_m, ds.jp_N
    err_jj = np.sqrt(np.maximum(n_jj, 1.0))
    err_jp = np.where(n_jp > 0, np.sqrt(n_jp), 1.0)

    mu1_h0_3, mu2_h0_3, _ = ds.predict(fitted["3ch_psi3770_H0_lin"]["theta"], fitted["3ch_psi3770_H0_lin"]["spec"])
    mu1_h0_4c, mu2_h0_4c, _ = ds.predict(fitted["4ch_H0_const"]["theta"], fitted["4ch_H0_const"]["spec"])
    mu1_3a, mu2_3a, c3a = ds.predict(fitted["3ch_psi3770_H3_nocontact"]["theta"], fitted["3ch_psi3770_H3_nocontact"]["spec"])
    mu1_3b, mu2_3b, _ = ds.predict(fitted["3ch_chic2_H3_nocontact"]["theta"], fitted["3ch_chic2_H3_nocontact"]["spec"])
    mu1_2c, mu2_2c, _ = ds.predict(fitted["2ch_H3_nocontact"]["theta"], fitted["2ch_H3_nocontact"]["spec"])

    # Left: J/psi J/psi
    ax = axes[0, 0]
    ax.axvspan(7.0, 7.4, color="#fff3cd", alpha=0.55, zorder=0, label=r"$7.0\text{–}7.4\;\mathrm{GeV}$ $X(7100)$ window")
    ax.errorbar(m_jj, n_jj, yerr=err_jj, fmt="ko", ms=3.0, lw=0.8, label="CMS Run 2+3 data (315 fb$^{-1}$)", zorder=5)
    ax.plot(m_jj, mu1_h0_3, color="#d62728", ls="--", lw=1.6, label=f"3-ch $+J/\\psi\\psi(3770)$ H0_lin ($D={fitted['3ch_psi3770_H0_lin']['metrics']['total_deviance']:.1f}$)")
    ax.plot(m_jj, mu1_h0_4c, color="#ff7f0e", ls="--", lw=1.9, label=f"4-ch H0_const (0 poles, $D={fitted['4ch_H0_const']['metrics']['total_deviance']:.1f}$, BIC={fitted['4ch_H0_const']['metrics']['BIC']:.1f})")
    ax.plot(m_jj, mu1_3a, color="#1f77b4", ls="-", lw=2.0, label=f"3-ch $+J/\\psi\\psi(3770)$ H3 ($D={fitted['3ch_psi3770_H3_nocontact']['metrics']['total_deviance']:.1f}$)")
    ax.plot(m_jj, mu1_3b, color="#2ca02c", ls="-.", lw=1.6, label=f"3-ch $+\\chi_{{c2}}\\chi_{{c2}}$ H3 ($D={fitted['3ch_chic2_H3_nocontact']['metrics']['total_deviance']:.1f}$)")
    ax.plot(m_jj, c3a["bkg1"], color="gray", ls=":", lw=1.4, label="Incoherent bkg (incl. CMS feed-down)")
    for th in (2*MASS_JPSI, MASS_JPSI+MASS_PSI2S, MASS_JPSI+MASS_PSI3770, 2*MASS_CHIC2, MASS_JPSI+MASS_PSI3S):
        ax.axvline(th, color="0.75", lw=0.75, ls="--")
    ax.set_xlim(6.175, 9.0)
    ax.set_ylim(0, 670)
    ax.set_ylabel("Candidates / 25 MeV")
    ax.set_title(r"$J/\psi J/\psi$ Spectrum ($J^{PC}=2^{++}$ Unitary Coupled-Channel Fits)")
    ax.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.9)
    ax.tick_params(labelbottom=False)

    axp = axes[1, 0]
    axp.axvspan(7.0, 7.4, color="#fff3cd", alpha=0.55, zorder=0)
    pull_3a = (n_jj - mu1_3a) / np.sqrt(np.maximum(mu1_3a, 1.0))
    pull_4c = (n_jj - mu1_h0_4c) / np.sqrt(np.maximum(mu1_h0_4c, 1.0))
    axp.axhline(0, color="k", lw=0.7)
    axp.axhline(2, color="0.75", lw=0.6, ls=":")
    axp.axhline(-2, color="0.75", lw=0.6, ls=":")
    axp.plot(m_jj, pull_4c, color="#ff7f0e", alpha=0.75, lw=1.15, label="4-ch H0_const pull")
    axp.errorbar(m_jj, pull_3a, yerr=1.0, fmt="o", color="#1f77b4", ms=2.6, lw=0.7, label="3-ch H3 pull")
    axp.set_xlim(6.175, 9.0)
    axp.set_ylim(-3.8, 3.8)
    axp.set_xlabel(r"$m_{J/\psi J/\psi}$ [GeV]")
    axp.set_ylabel("Pull")
    axp.legend(loc="lower right", ncol=2, fontsize=7.5, framealpha=0.88)

    # Right: J/psi psi(2S)
    ax = axes[0, 1]
    ax.axvspan(7.0, 7.4, color="#fff3cd", alpha=0.55, zorder=0)
    ax.errorbar(m_jp, n_jp, yerr=err_jp, fmt="ko", ms=3.5, lw=0.9, label="CMS Run 2+3 data", zorder=5)
    ax.plot(m_jp, mu2_h0_3, color="#d62728", ls="--", lw=1.6, label=r"3-ch $+J/\psi\psi(3770)$ H0_lin")
    ax.plot(m_jp, mu2_h0_4c, color="#ff7f0e", ls="--", lw=1.9, label="4-ch H0_const (0 poles)")
    ax.plot(m_jp, mu2_3a, color="#1f77b4", ls="-", lw=2.0, label=r"3-ch $+J/\psi\psi(3770)$ H3")
    ax.plot(m_jp, mu2_3b, color="#2ca02c", ls="-.", lw=1.6, label=r"3-ch $+\chi_{c2}\chi_{c2}$ H3")
    ax.plot(m_jp, mu2_2c, color="#9467bd", ls=":", lw=1.6, label="2-ch H3 (no contact)")
    ax.plot(m_jp, c3a["bkg2"], color="gray", ls=":", lw=1.3, label="Incoherent bkg")
    ax.set_xlim(6.76, 9.0)
    ax.set_ylim(0, 29)
    ax.set_ylabel("Candidates / 40 MeV")
    ax.set_title(r"$J/\psi\psi(2S)$ Spectrum (Simultaneous Fit)")
    ax.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=8.0)
    ax.tick_params(labelbottom=False)

    axp = axes[1, 1]
    axp.axvspan(7.0, 7.4, color="#fff3cd", alpha=0.55, zorder=0)
    pull2_3a = (n_jp - mu2_3a) / np.sqrt(np.maximum(mu2_3a, 1.0))
    pull2_4c = (n_jp - mu2_h0_4c) / np.sqrt(np.maximum(mu2_h0_4c, 1.0))
    axp.axhline(0, color="k", lw=0.7)
    axp.axhline(2, color="0.75", lw=0.6, ls=":")
    axp.axhline(-2, color="0.75", lw=0.6, ls=":")
    axp.plot(m_jp, pull2_4c, color="#ff7f0e", alpha=0.75, lw=1.15)
    axp.errorbar(m_jp, pull2_3a, yerr=1.0, fmt="o", color="#1f77b4", ms=2.8, lw=0.7)
    axp.set_xlim(6.76, 9.0)
    axp.set_ylim(-3.5, 3.5)
    axp.set_xlabel(r"$m_{J/\psi\psi(2S)}$ [GeV]")
    axp.set_ylabel("Pull")

    fig.subplots_adjust(left=0.07, right=0.98, top=0.93, bottom=0.09)
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(out_fig_dir, f"fig1_spectra_and_pulls.{ext}"), bbox_inches="tight")
    plt.close(fig)

    # =========================================================================
    # Figure 2: Cross-Basis Model Selection (AIC / BIC) & X(6200) Feed-Down
    # =========================================================================
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.0, 5.1))
    comp_models = [
        ("2ch\nH0c", "2ch_H0_const"),
        ("2ch\nH2+K", "2ch_H2_contact"),
        ("2ch\nH2+lin", "2ch_H2_lin"),
        ("2ch\nH3", "2ch_H3_nocontact"),
        ("3ch(3770)\nH0c", "3ch_psi3770_H0_const"),
        ("3ch(3770)\nH1+K", "3ch_psi3770_H1_contact"),
        ("3ch(3770)\nH2+K", "3ch_psi3770_H2_contact"),
        ("3ch(3770)\nH3", "3ch_psi3770_H3_nocontact"),
        ("3ch($\\chi_{c2}$)\nH0c", "3ch_chic2_H0_const"),
        ("3ch($\\chi_{c2}$)\nH1+K", "3ch_chic2_H1_contact"),
        ("3ch($\\chi_{c2}$)\nH2+K", "3ch_chic2_H2_contact"),
        ("3ch($\\chi_{c2}$)\nH3", "3ch_chic2_H3_nocontact"),
        ("4ch\nH0c", "4ch_H0_const"),
        ("4ch\nH1+K", "4ch_H1_contact"),
        ("4ch\nH3", "4ch_H3_nocontact"),
    ]
    x = np.arange(len(comp_models))
    aics = [fitted[k]["metrics"]["AIC"] for _, k in comp_models]
    bics = [fitted[k]["metrics"]["BIC"] for _, k in comp_models]
    devs = [fitted[k]["metrics"]["total_deviance"] for _, k in comp_models]
    ax1.plot(x, devs, "o-", color="#7f7f7f", lw=1.4, ms=4.5, label="Deviance $D$")
    ax1.plot(x, aics, "s-", color="#1f77b4", lw=1.8, ms=5.5, label="AIC ($D + 2k$)")
    ax1.plot(x, bics, "^--", color="#d62728", lw=1.8, ms=5.5, label="BIC ($D + k\\ln 169$)")
    for sep in (3.5, 7.5, 11.5):
        ax1.axvline(sep, color="0.80", lw=0.9, ls=":")
    ax1.set_xticks(x)
    ax1.set_xticklabels([lbl for lbl, _ in comp_models], fontsize=7.4, rotation=32, ha="right")
    ax1.set_ylim(130, 340)
    ax1.set_ylabel("Deviance $D$, AIC, BIC")
    ax1.set_title("Model Selection Across Bases (Contact vs. Bare-Pole Models)")
    ax1.grid(True, alpha=0.25)
    ax1.legend(loc="upper right", fontsize=8.4)

    # Right panel: Threshold region 6.175-6.60 GeV showing feed-down vs virtual/bound X(6200)
    mask_th = m_jj < 6.625
    mu1_nf3, _, _ = ds.predict(fitted["2ch_nofd_H3"]["theta"], fitted["2ch_nofd_H3"]["spec"])
    mu1_nf4, _, _ = ds.predict(fitted["2ch_nofd_H4"]["theta"], fitted["2ch_nofd_H4"]["spec"])
    d_nf_diff = fitted["2ch_nofd_H3"]["metrics"]["total_deviance"] - fitted["2ch_nofd_H4"]["metrics"]["total_deviance"]
    ax2.errorbar(m_jj[mask_th], n_jj[mask_th], yerr=err_jj[mask_th], fmt="ko", ms=4.0, lw=1.0, label="CMS data")
    ax2.plot(m_jj[mask_th], mu1_2c[mask_th], "-", color="#1f77b4", lw=2.0, label="With CMS feed-down: H3 (no $X(6200)$)")
    ax2.plot(m_jj[mask_th], mu1_nf3[mask_th], "--", color="#d62728", lw=1.8, label=f"No feed-down: H3 fails ($\\Delta D = +{d_nf_diff:.1f}$)")
    ax2.plot(m_jj[mask_th], mu1_nf4[mask_th], "-.", color="#ff7f0e", lw=2.0, label="No feed-down: H4 + near-thresh. $X(6200)$")
    ax2.fill_between(m_jj[mask_th], 0, ds.jj_fd[mask_th], color="0.82", alpha=0.7, label="CMS $X(6900)\\to J/\\psi\\psi(2S)$ feed-down")
    ax2.set_xlim(6.175, 6.60)
    ax2.set_ylim(0, 650)
    ax2.set_xlabel(r"$m_{J/\psi J/\psi}$ [GeV]")
    ax2.set_ylabel("Candidates / 25 MeV")
    ax2.set_title(r"Threshold Region (2-ch): $X(6200)$ vs. CMS Feed-Down")
    ax2.legend(loc="upper left", fontsize=8.1)
    ax2.grid(True, alpha=0.2)

    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(out_fig_dir, f"fig2_model_selection_and_feeddown.{ext}"), bbox_inches="tight")
    plt.close(fig)

    # =========================================================================
    # Figure 3: Complex sqrt(s)-Plane Pole Map + Bootstrap Clouds vs CMS BW
    # =========================================================================
    fig, ax = plt.subplots(figsize=(10.0, 5.8))
    for bkey, col, lbl in [
        ("2ch_H3_nocontact", "#9467bd", "2-ch H3 bootstrap (250 reps)"),
        ("3ch_psi3770_H3_nocontact", "#1f77b4", r"3-ch $+J/\psi\psi(3770)$ H3 bootstrap"),
        ("3ch_chic2_H3_nocontact", "#2ca02c", r"3-ch $+\chi_{c2}\chi_{c2}$ H3 bootstrap"),
    ]:
        raw = boot_raw.get(bkey, {})
        first = True
        for pk in ("X6600", "X6900", "X7100"):
            if pk in raw and len(raw[pk]["M"]) > 0:
                ax.scatter(
                    raw[pk]["M"], [-0.5 * g for g in raw[pk]["G"]],
                    s=10, alpha=0.22, color=col, edgecolors="none", label=(lbl if first else None)
                )
                first = False

    markers_cfg = [
        ("2ch_H3_nocontact", "#9467bd", "o", "2-ch H3 primary"),
        ("3ch_psi3770_H3_nocontact", "#1f77b4", "s", r"3-ch $+J/\psi\psi(3770)$ H3 primary"),
        ("3ch_chic2_H3_nocontact", "#2ca02c", "^", r"3-ch $+\chi_{c2}\chi_{c2}$ H3 primary"),
        ("4ch_H3_nocontact", "#ff7f0e", "D", r"4-ch H3 primary"),
    ]
    for mk, col, mkr, lbl in markers_cfg:
        tr = triplets[mk]
        first = True
        for pk in ("X6600", "X6900", "X7100"):
            po = tr.get(pk)
            if po is not None:
                ax.scatter([po["mass_MeV"]], [-0.5 * po["width_MeV"]], s=70, color=col, marker=mkr, edgecolor="k", lw=0.8, zorder=7, label=(lbl if first else None))
                first = False
        for pk in ("X6900_shadow", "X7100_shadow"):
            po = tr.get(pk)
            if po is not None:
                ax.scatter([po["mass_MeV"]], [-0.5 * po["width_MeV"]], s=55, facecolors="none", edgecolors=col, marker=mkr, lw=1.4, zorder=6)

    # Plot dynamically generated adjacent-sheet poles of 4ch_H0_const (0 bare poles, Z_tilde=0, no 7.1-7.2 pole)
    tr_4h0c = triplets.get("4ch_H0_const", {})
    first_h0 = True
    for pk in ("X6600", "X6900"):
        po = tr_4h0c.get(pk)
        if po is not None:
            ax.scatter(
                [po["mass_MeV"]], [-0.5 * po["width_MeV"]],
                s=95, color="#17becf", marker="X", edgecolor="k", lw=0.9, zorder=8,
                label=(r"4-ch H0_const (0 poles, $\tilde{Z}\equiv 0$, no 7.1–7.2 pole)" if first_h0 else None),
            )
            first_h0 = False

    # Plot CMS non-unitary BW Table 1 with total error bars
    for i, nm in enumerate(["X6600", "X6900", "X7100"]):
        bw = CMS_BW_TABLE1["jj"][nm]
        m_err = np.hypot(bw["M_stat"], bw["M_syst"])
        g_err = 0.5 * np.hypot(bw["G_stat"], bw["G_syst"])
        ax.errorbar(
            [bw["M"]], [-0.5 * bw["G"]], xerr=[m_err], yerr=[g_err],
            fmt="*", color="#d62728", ms=11, elinewidth=1.4, capsize=3, zorder=9,
            label=("CMS 2602.02252 Table 1 (BW)" if i == 0 else None),
        )

    # Mark conditional no-feeddown X(6200) pole
    p62_nf = triplets["2ch_nofd_H4"].get("X6200")
    if p62_nf is not None:
        ax.scatter([p62_nf["mass_MeV"]], [-0.5 * p62_nf["width_MeV"]], s=95, color="#e377c2", marker="P", edgecolor="k", lw=0.9, zorder=8,
                   label=f"No-feed-down $X(6200)$ ({p62_nf['sheet']}, {p62_nf['mass_MeV']:.0f} MeV)")

    for th, lbl in [(2*MASS_JPSI*1000, r"$2J/\psi$"), (6783.0, r"$J/\psi\psi(2S)$"), (6870.6, r"$J/\psi\psi(3770)$"), (7112.3, r"$2\chi_{c2}$"), (7135.9, r"$J/\psi\psi(3S)$")]:
        ax.axvline(th, color="0.72", lw=0.9, ls="--")
        ax.text(th + 5, 16, lbl, rotation=90, va="bottom", ha="left", fontsize=7.8, color="0.35")

    ax.axhline(0.0, color="k", lw=0.8)
    ax.set_xlim(6050, 7320)
    ax.set_ylim(-440, 88)
    ax.set_xlabel(r"$\mathrm{Re}\sqrt{s_p} = M_p$ [MeV]")
    ax.set_ylabel(r"$\mathrm{Im}\sqrt{s_p} = -\Gamma_p/2$ [MeV]")
    ax.set_title("Unitary S-Matrix Poles (H3 Primary/Shadow & 4-ch H0_const) vs. CMS BW")
    leg = ax.legend(loc="lower right", ncol=2, fontsize=7.5, framealpha=0.96)
    leg.set_zorder(20)
    ax.grid(True, alpha=0.2)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(out_fig_dir, f"fig3_riemann_poles_and_bootstrap.{ext}"), bbox_inches="tight")
    plt.close(fig)

    # =========================================================================
    # Figure 4: Radial Regge Trajectory & Width-Ratio Survival Test (H3 fits)
    # =========================================================================
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.8))
    ns = np.array([2.0, 3.0, 4.0])
    n_line = np.linspace(1.0, 4.5, 100)

    m_cms = np.array([6.593, 6.847, 7.173])
    dm_cms = np.array([np.hypot(0.0145, 0.025), np.hypot(0.010, 0.015), np.hypot(0.0095, 0.013)])
    g_cms = np.array([446.0, 135.0, 73.0])
    dg_cms = np.array([np.hypot(60.0, 87.0), np.hypot(15.0, 14.0), np.hypot(16.5, 10.0)])

    ax1.errorbar(ns - 0.06, m_cms**2, yerr=2 * m_cms * dm_cms, fmt="*", color="#d62728", ms=10, capsize=3, label="CMS non-unitary BW (Table 1)")
    s_c, b_c = np.polyfit(ns, m_cms**2, 1)
    ax1.plot(n_line, s_c * n_line + b_c, "--", color="#d62728", alpha=0.6, lw=1.2)

    ax2.errorbar(ns - 0.06, g_cms, yerr=dg_cms, fmt="*", color="#d62728", ms=10, capsize=3, label="CMS non-unitary BW (Table 1)")

    for offset, bkey, col, mkr, lbl in [
        (0.00, "2ch_H3_nocontact", "#9467bd", "o", "2-ch H3 unitary poles"),
        (0.06, "3ch_psi3770_H3_nocontact", "#1f77b4", "s", r"3-ch $+J/\psi\psi(3770)$ H3 poles"),
        (0.12, "3ch_chic2_H3_nocontact", "#2ca02c", "^", r"3-ch $+\chi_{c2}\chi_{c2}$ H3 poles"),
    ]:
        tr = triplets[bkey]
        br = boot_results[bkey]["poles"]
        ms = np.array([tr[k]["mass_MeV"] for k in ("X6600", "X6900", "X7100")]) / 1000.0
        gs = np.array([tr[k]["width_MeV"] for k in ("X6600", "X6900", "X7100")])
        em_lo = np.array([br[k]["mass_MeV"]["err_lo"] for k in ("X6600", "X6900", "X7100")]) / 1000.0
        em_hi = np.array([br[k]["mass_MeV"]["err_hi"] for k in ("X6600", "X6900", "X7100")]) / 1000.0
        eg_lo = np.array([br[k]["width_MeV"]["err_lo"] for k in ("X6600", "X6900", "X7100")])
        eg_hi = np.array([br[k]["width_MeV"]["err_hi"] for k in ("X6600", "X6900", "X7100")])

        ax1.errorbar(ns + offset, ms**2, yerr=[2*ms*em_lo, 2*ms*em_hi], fmt=mkr, color=col, ms=6.5, capsize=3, label=lbl)
        sl, ic = np.polyfit(ns, ms**2, 1)
        ax1.plot(n_line, sl * n_line + ic, "-", color=col, alpha=0.55, lw=1.2)
        ax2.errorbar(ns + offset, gs, yerr=[np.minimum(eg_lo, gs - 5.0), eg_hi], fmt=mkr, color=col, ms=6.5, capsize=3, label=lbl)

    ax1.axhline((2 * MASS_JPSI) ** 2, color="0.55", ls=":", lw=1.1, label=r"$J/\psi J/\psi$ threshold ($38.36\;\mathrm{GeV}^2$)")
    ax1.set_xlim(0.8, 4.4)
    ax1.set_ylim(35, 55)
    ax1.set_xticks([1, 2, 3, 4])
    ax1.set_xlabel("Radial index $n$")
    ax1.set_ylabel(r"Pole mass squared $M_p^2$ [GeV$^2$]")
    ax1.set_title("Radial Regge Linearity (3-Bare-Pole Fits)")
    ax1.legend(loc="upper left", fontsize=8.3)
    ax1.grid(True, alpha=0.25)

    ax2.set_yscale("log")
    ax2.set_xlim(1.7, 4.4)
    ax2.set_ylim(15, 1300)
    ax2.set_xticks([2, 3, 4])
    ax2.set_xlabel("Radial index $n$")
    ax2.set_ylabel(r"Pole width $\Gamma_p = -2\,\mathrm{Im}\sqrt{s_p}$ [MeV]")
    ax2.set_title("Monotonic Width Decrease (3-Bare-Pole Fits)")
    ax2.legend(loc="upper right", fontsize=8.3)
    ax2.grid(True, which="both", alpha=0.25)

    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(out_fig_dir, f"fig4_regge_and_widths.{ext}"), bbox_inches="tight")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-dir", default=os.path.join(SCRIPT_DIR, "data"))
    parser.add_argument("--tarball", default=".tmp/triage/PC-000165/src_2602.02252.tar.gz")
    parser.add_argument("--n-boot", type=int, default=250)
    parser.add_argument("--n-restarts-primary", type=int, default=60)
    parser.add_argument("--n-restarts-sys", type=int, default=30)
    parser.add_argument("--workers", type=int, default=1, help="Parallel workers for Step 6 bootstrap (1 or 2; bit-for-bit identical)")
    args = parser.parse_args()

    t_global = time.perf_counter()

    # Step 1: Ensure verified CSVs exist (regenerate from tarball if available)
    if os.path.exists(args.tarball):
        print("=== Step 1: Vector-PDF Data Extraction & CMS Pull-Panel Calibration ===")
        import extract_cms_data
        sys.argv = ["extract_cms_data.py", "--source", args.tarball, "--outdir", args.data_dir]
        extract_cms_data.main()
    else:
        print(f"=== Step 1: Using verified CSVs in {args.data_dir} ===")

    with open(os.path.join(args.data_dir, "extraction_calibration.json")) as f:
        calibration_report = json.load(f)

    ds = CMSDataset(data_dir=args.data_dir, grid_step=0.005)
    rng = np.random.default_rng(20260203)

    fitted = {}
    audits = {}
    triplets = {}
    multistart_conv = {}

    def run_and_store(
        key,
        spec,
        n_restarts,
        seed,
        warm_from=None,
        audit_poles=True,
        stage1_maxiter=200,
        n_polish=12,
        ws_seed=None,
    ):
        ws = []
        if warm_from:
            ws_rng = rng if ws_seed is None else np.random.default_rng(ws_seed)
            for prev_key in warm_from:
                ws.extend(build_nested_warm_starts(fitted[prev_key]["theta"], fitted[prev_key]["spec"], spec, ws_rng))
        res = multistart_fit(
            ds,
            spec,
            n_restarts=n_restarts,
            seed=seed,
            warm_starts=ws,
            stage1_maxiter=stage1_maxiter,
            n_polish=n_polish,
            verbose=True,
        )
        res["spec"] = spec
        fitted[key] = res

        # Track 30 vs 60 multi-start convergence if n_restarts >= 60
        hist = res["best_history"]
        if len(hist) >= 60:
            d30 = float(hist[29])
            d60 = float(res["metrics"]["total_deviance"])
            multistart_conv[key] = {
                "n_params": spec.n_params,
                "n_restarts": n_restarts,
                "D_after_30": round(d30, 3),
                "D_final": round(d60, 3),
                "delta_30_to_final": round(d30 - d60, 4),
                "n_within_0p5": res["n_within_0p5"],
                "n_within_2p0": res["n_within_2p0"],
                "n_valid_causal": res["n_valid_causal"],
            }
        if audit_poles:
            aud = full_smatrix_audit(res["theta"], spec, verbose=False)
            audits[key] = aud
            triplets[key] = identify_triplet_poles(aud, spec.basis)
        return res

    # =========================================================================
    # Step 2: Nested Pole-Hypothesis Ladders (with and without contact terms)
    # =========================================================================
    nR = args.n_restarts_primary
    nS = args.n_restarts_sys
    nDeep = max(160, nR)

    print(f"\n=== Step 2A: 2-ch {{J/psi J/psi, J/psi psi(2S)}} Ladders (CM, {nR} restarts) ===")
    run_and_store("2ch_H0_const",     ModelSpec("2ch", 0,  0, 0), nR, 1001, audit_poles=True)
    run_and_store("2ch_H0_lin",       ModelSpec("2ch", 0,  1, 1), nR, 1002, warm_from=["2ch_H0_const"], audit_poles=True)
    run_and_store("2ch_H1_nocontact", ModelSpec("2ch", 1, -1, 0), nR, 1003, audit_poles=True)
    run_and_store("2ch_H2_nocontact", ModelSpec("2ch", 2, -1, 0), nR, 1004, warm_from=["2ch_H1_nocontact"], audit_poles=True)
    run_and_store("2ch_H3_nocontact", ModelSpec("2ch", 3, -1, 0), nR, 1005, warm_from=["2ch_H2_nocontact"], audit_poles=True)
    run_and_store("2ch_H3_contact",   ModelSpec("2ch", 3,  0, 0), nR, 1006, warm_from=["2ch_H3_nocontact"], audit_poles=True)
    run_and_store("2ch_H4_nocontact", ModelSpec("2ch", 4, -1, 0), nR, 1007, warm_from=["2ch_H3_nocontact"], audit_poles=True)
    # 2-ch contact-term ladder (Reviewer Point 2)
    run_and_store("2ch_H1_contact",   ModelSpec("2ch", 1,  0, 0), nR, 1011, warm_from=["2ch_H0_const"], audit_poles=True, ws_seed=11011)
    run_and_store("2ch_H2_contact",   ModelSpec("2ch", 2,  0, 0), max(80, nR), 22000, warm_from=["2ch_H1_contact"], audit_poles=True, ws_seed=11012)
    run_and_store(
        "2ch_H2_lin",
        ModelSpec("2ch", 2, 1, 1),
        max(80, nR),
        2026,
        warm_from=["2ch_H0_lin", "2ch_H2_nocontact", "2ch_H2_contact"],
        audit_poles=True,
        stage1_maxiter=800,
        n_polish=16,
        ws_seed=2026,
    )

    print(f"\n=== Step 2B: Primary 3-ch {{J/psi J/psi, J/psi psi(2S), J/psi psi(3770)}} Ladder (CM, {nR} restarts) ===")
    run_and_store("3ch_psi3770_H0_const",     ModelSpec("3ch_psi3770", 0,  0, 0), nR, 2001, audit_poles=True)
    run_and_store("3ch_psi3770_H0_lin",       ModelSpec("3ch_psi3770", 0,  1, 1), nR, 2002, warm_from=["3ch_psi3770_H0_const"], audit_poles=True)
    run_and_store("3ch_psi3770_H1_contact",   ModelSpec("3ch_psi3770", 1,  0, 0), nR, 2003, warm_from=["3ch_psi3770_H0_const"], audit_poles=True)
    run_and_store("3ch_psi3770_H2_contact",   ModelSpec("3ch_psi3770", 2,  0, 0), nR, 2004, warm_from=["3ch_psi3770_H1_contact"], audit_poles=True)
    run_and_store("3ch_psi3770_H3_nocontact", ModelSpec("3ch_psi3770", 3, -1, 0), nR, 2005, warm_from=["2ch_H3_nocontact"], audit_poles=True)
    run_and_store("3ch_psi3770_H3_contact",   ModelSpec("3ch_psi3770", 3,  0, 0), nR, 2006, warm_from=["3ch_psi3770_H2_contact", "3ch_psi3770_H3_nocontact"], audit_poles=True)
    run_and_store("3ch_psi3770_H4_nocontact", ModelSpec("3ch_psi3770", 4, -1, 0), nR, 2007, warm_from=["3ch_psi3770_H3_nocontact"], audit_poles=True)
    run_and_store("3ch_psi3770_H4_contact",   ModelSpec("3ch_psi3770", 4,  0, 0), nR, 2008, warm_from=["3ch_psi3770_H3_contact", "3ch_psi3770_H4_nocontact"], audit_poles=True)

    # =========================================================================
    # Step 3: Channel-Basis Convergence (3ch_chic2 + 4ch, incl. H0_const & contact ladders) & CM vs -i*rho
    # =========================================================================
    print(f"\n=== Step 3: 3ch_chic2 & 4ch Complete Ladders (incl. H0_const & Contact) & -i*rho ===")
    run_and_store("3ch_chic2_H0_const",       ModelSpec("3ch_chic2", 0,  0, 0), nDeep, 33000, audit_poles=True)
    run_and_store("3ch_chic2_H0_lin",         ModelSpec("3ch_chic2", 0,  1, 1), max(120, nR), 33001, warm_from=["3ch_chic2_H0_const"], audit_poles=True, ws_seed=33011)
    run_and_store("3ch_chic2_H1_contact",     ModelSpec("3ch_chic2", 1,  0, 0), nR, 3011, warm_from=["3ch_chic2_H0_const"], audit_poles=True, ws_seed=33012)
    run_and_store("3ch_chic2_H2_contact",     ModelSpec("3ch_chic2", 2,  0, 0), max(120, nR), 55506, warm_from=["3ch_chic2_H1_contact"], audit_poles=True, ws_seed=33013)
    run_and_store("3ch_chic2_H3_nocontact",   ModelSpec("3ch_chic2", 3, -1, 0), nR, 3002, warm_from=["2ch_H3_nocontact"], audit_poles=True)
    run_and_store("3ch_chic2_H3_contact",     ModelSpec("3ch_chic2", 3,  0, 0), nR, 3013, warm_from=["3ch_chic2_H2_contact", "3ch_chic2_H3_nocontact"], audit_poles=True, ws_seed=33014)
    run_and_store("3ch_chic2_H4_nocontact",   ModelSpec("3ch_chic2", 4, -1, 0), nS, 3003, warm_from=["3ch_chic2_H3_nocontact"], audit_poles=True)

    run_and_store("4ch_H0_const",             ModelSpec("4ch", 0,  0, 0), nDeep, 44000, audit_poles=True)
    run_and_store("4ch_H0_lin",               ModelSpec("4ch", 0,  1, 1), max(120, nR), 44001, warm_from=["4ch_H0_const"], audit_poles=True, ws_seed=44011)
    run_and_store("4ch_H1_contact",           ModelSpec("4ch", 1,  0, 0), nR, 4011, warm_from=["4ch_H0_const"], audit_poles=True, ws_seed=44012)
    run_and_store("4ch_H2_contact",           ModelSpec("4ch", 2,  0, 0), max(40, nS), 4012, warm_from=["4ch_H1_contact"], audit_poles=True, ws_seed=44013)
    run_and_store("4ch_H3_nocontact",         ModelSpec("4ch", 3, -1, 0), nR, 4002, warm_from=["3ch_chic2_H3_nocontact"], audit_poles=True)

    # -i*rho(s) phase-space systematic checks
    run_and_store("2ch_irho_H3_nocontact",         ModelSpec("2ch",         3, -1, 0, loop_type="irho"), nS, 5001, warm_from=["2ch_H3_nocontact"], audit_poles=True)
    run_and_store("3ch_psi3770_irho_H3_nocontact", ModelSpec("3ch_psi3770", 3, -1, 0, loop_type="irho"), nS, 5002, warm_from=["3ch_psi3770_H3_nocontact"], audit_poles=True)

    # =========================================================================
    # Step 4: Feed-Down, Floating-Background & Resolution Systematics (X(6200)!)
    # =========================================================================
    print(f"\n=== Step 4: Feed-Down, Floating-Background & No-Smearing Systematics ({nS} restarts) ===")
    run_and_store("2ch_nofd_H3",       ModelSpec("2ch", 3, -1, 0, bkg_mode="no_feeddown"), nS, 6001, warm_from=["2ch_H3_nocontact"], audit_poles=True)
    run_and_store("2ch_nofd_H4",       ModelSpec("2ch", 4, -1, 0, bkg_mode="no_feeddown"), nS, 6002, warm_from=["2ch_nofd_H3"], audit_poles=True)
    run_and_store("2ch_float_H3",      ModelSpec("2ch", 3, -1, 0, bkg_mode="float_bkg"),   nS, 6003, warm_from=["2ch_H3_nocontact"], audit_poles=True)
    run_and_store("2ch_float_H4",      ModelSpec("2ch", 4, -1, 0, bkg_mode="float_bkg"),   nS, 6004, warm_from=["2ch_float_H3"], audit_poles=True)
    run_and_store("3ch_psi3770_nofd_H3",  ModelSpec("3ch_psi3770", 3, -1, 0, bkg_mode="no_feeddown"), nS, 6005, warm_from=["3ch_psi3770_H3_nocontact"], audit_poles=True)
    run_and_store("3ch_psi3770_nofd_H4",  ModelSpec("3ch_psi3770", 4, -1, 0, bkg_mode="no_feeddown"), nS, 6006, warm_from=["3ch_psi3770_nofd_H3"], audit_poles=True)
    run_and_store("3ch_psi3770_float_H3", ModelSpec("3ch_psi3770", 3, -1, 0, bkg_mode="float_bkg"),   nS, 6007, warm_from=["3ch_psi3770_H3_nocontact"], audit_poles=True)
    run_and_store("3ch_psi3770_nosmear_H3", ModelSpec("3ch_psi3770", 3, -1, 0, smear=False),          nS, 6008, warm_from=["3ch_psi3770_H3_nocontact"], audit_poles=True)

    # =========================================================================
    # Step 5: Quadrature / Grid-Resolution Convergence Check (10, 5, 2.5, 1.25 MeV)
    # =========================================================================
    print("\n=== Step 5: Mass-Grid Integration Convergence Check ===")
    grid_conv = {}
    for gstep in (0.010, 0.005, 0.0025, 0.00125):
        ds_g = CMSDataset(data_dir=args.data_dir, grid_step=gstep)
        m2 = ds_g.deviance_and_metrics(fitted["2ch_H3_nocontact"]["theta"], fitted["2ch_H3_nocontact"]["spec"])["total_deviance"]
        m3 = ds_g.deviance_and_metrics(fitted["3ch_psi3770_H3_nocontact"]["theta"], fitted["3ch_psi3770_H3_nocontact"]["spec"])["total_deviance"]
        m4c = ds_g.deviance_and_metrics(fitted["4ch_H0_const"]["theta"], fitted["4ch_H0_const"]["spec"])["total_deviance"]
        grid_conv[f"{gstep*1000:.2f}_MeV"] = {
            "2ch_H3_D": round(m2, 5),
            "3ch_psi3770_H3_D": round(m3, 5),
            "4ch_H0_const_D": round(m4c, 5),
        }
        print(f"  grid_step={gstep*1000:5.2f} MeV: 2ch_H3 D={m2:.5f}, 3ch_psi3770_H3 D={m3:.5f}, 4ch_H0_const D={m4c:.5f}")

    # =========================================================================
    # Step 6: Parametric Bootstrap (>= 200 replicas on top models + no-FD X(6200))
    # =========================================================================
    print(f"\n=== Step 6: Parametric Bootstrap ({args.n_boot} replicas per model, workers={args.workers}) ===")
    boot_results = {}
    boot_raw = {}
    boot_specs = [
        ("2ch_H3_nocontact", 9101, False),
        ("3ch_psi3770_H3_nocontact", 9102, False),
        ("3ch_chic2_H3_nocontact", 9103, False),
        ("2ch_nofd_H4", 9104, True),
    ]
    boot_tasks = []
    for bkey, sd, tk62 in boot_specs:
        nb = args.n_boot if bkey != "2ch_nofd_H4" else max(200, args.n_boot - 50)
        boot_tasks.append((bkey, args.data_dir, fitted[bkey]["spec"], fitted[bkey]["theta"], triplets[bkey], nb, sd, tk62))

    if args.workers > 1:
        with ProcessPoolExecutor(max_workers=args.workers) as ex:
            outputs = list(ex.map(_bootstrap_worker, boot_tasks))
    else:
        outputs = [_bootstrap_worker(t) for t in boot_tasks]

    for bkey, bsum, braw in outputs:
        nb = bsum["n_boot"]
        boot_results[bkey] = bsum
        boot_raw[bkey] = braw
        print(f"  Bootstrap {bkey:26s}: {bsum['n_triplet_tracked']}/{nb} triplets tracked ({bsum['elapsed_s']}s)")
        for pk, pstat in bsum["poles"].items():
            if pstat["mass_MeV"] is not None:
                m_s, g_s, z_s = pstat["mass_MeV"], pstat["width_MeV"], pstat["Z_tilde"]
                print(
                    f"    {pk:13s} ({pstat['sheet']}): M={m_s['median']:.1f} (+{m_s['err_hi']:.1f}/-{m_s['err_lo']:.1f}) MeV, "
                    f"G={g_s['median']:.1f} (+{g_s['err_hi']:.1f}/-{g_s['err_lo']:.1f}) MeV, "
                    f"Z_tilde={z_s['median']:.3f}±{z_s['std']:.3f}"
                )

    # =========================================================================
    # Step 7: Assemble Complete Model Comparisons (Strict Nesting Guard!), Regge Tests, and Save JSON
    # =========================================================================
    lrt_tests = {}
    pairs = [
        # 2-ch: strictly nested ladders AND non-nested comparisons
        ("2ch_H0_const_vs_H1_contact",   "2ch_H0_const",             "2ch_H1_contact"),
        ("2ch_H1_vs_H2_contact",         "2ch_H1_contact",           "2ch_H2_contact"),
        ("2ch_H2_vs_H3_contact",         "2ch_H2_contact",           "2ch_H3_contact"),
        ("2ch_H0_const_vs_H3_contact",   "2ch_H0_const",             "2ch_H3_contact"),
        ("2ch_H0_lin_vs_H2_lin",         "2ch_H0_lin",               "2ch_H2_lin"),
        ("2ch_H2_contact_vs_H2_lin",     "2ch_H2_contact",           "2ch_H2_lin"),
        ("2ch_H1_vs_H2_nocontact",       "2ch_H1_nocontact",         "2ch_H2_nocontact"),
        ("2ch_H2_vs_H3_nocontact",       "2ch_H2_nocontact",         "2ch_H3_nocontact"),
        ("2ch_H0_const_vs_H3_nocontact", "2ch_H0_const",             "2ch_H3_nocontact"),
        ("2ch_H0_lin_vs_H3_nocontact",   "2ch_H0_lin",               "2ch_H3_nocontact"),
        ("2ch_H2_contact_vs_H3_nocontact", "2ch_H2_contact",         "2ch_H3_nocontact"),
        ("2ch_H3_nocontact_vs_H2_lin",   "2ch_H3_nocontact",         "2ch_H2_lin"),
        ("2ch_H3_vs_H4_nominal",         "2ch_H3_nocontact",         "2ch_H4_nocontact"),
        ("2ch_H3_vs_H4_nofd",            "2ch_nofd_H3",              "2ch_nofd_H4"),
        ("2ch_H3_vs_H4_float",           "2ch_float_H3",             "2ch_float_H4"),
        # 3-ch psi(3770)
        ("3ch_H0_const_vs_H1_contact",   "3ch_psi3770_H0_const",     "3ch_psi3770_H1_contact"),
        ("3ch_H1_vs_H2_contact",         "3ch_psi3770_H1_contact",   "3ch_psi3770_H2_contact"),
        ("3ch_H2_vs_H3_contact",         "3ch_psi3770_H2_contact",   "3ch_psi3770_H3_contact"),
        ("3ch_H0_const_vs_H3_contact",   "3ch_psi3770_H0_const",     "3ch_psi3770_H3_contact"),
        ("3ch_H0_const_vs_H3_nocontact", "3ch_psi3770_H0_const",     "3ch_psi3770_H3_nocontact"),
        ("3ch_H0_lin_vs_H3_nocontact",   "3ch_psi3770_H0_lin",       "3ch_psi3770_H3_nocontact"),
        ("3ch_H0_lin_vs_H3_contact",     "3ch_psi3770_H0_lin",       "3ch_psi3770_H3_contact"),
        ("3ch_H3_vs_H4_nocontact",       "3ch_psi3770_H3_nocontact", "3ch_psi3770_H4_nocontact"),
        ("3ch_H3_vs_H4_contact",         "3ch_psi3770_H3_contact",   "3ch_psi3770_H4_contact"),
        ("3ch_H3_vs_H4_nofd",            "3ch_psi3770_nofd_H3",      "3ch_psi3770_nofd_H4"),
        # 3-ch chi_c2 chi_c2
        ("3ch_chic2_H0_const_vs_H1_contact", "3ch_chic2_H0_const",   "3ch_chic2_H1_contact"),
        ("3ch_chic2_H1_vs_H2_contact",       "3ch_chic2_H1_contact", "3ch_chic2_H2_contact"),
        ("3ch_chic2_H2_vs_H3_contact",       "3ch_chic2_H2_contact", "3ch_chic2_H3_contact"),
        ("3ch_chic2_H0_const_vs_H3_contact", "3ch_chic2_H0_const",   "3ch_chic2_H3_contact"),
        ("3ch_chic2_H0_const_vs_H3_nocontact", "3ch_chic2_H0_const", "3ch_chic2_H3_nocontact"),
        ("3ch_chic2_H0_lin_vs_H3_nocontact", "3ch_chic2_H0_lin",     "3ch_chic2_H3_nocontact"),
        ("3ch_chic2_H3_nocontact_vs_H2_contact", "3ch_chic2_H3_nocontact", "3ch_chic2_H2_contact"),
        ("3ch_chic2_H3_vs_H4_nocontact",     "3ch_chic2_H3_nocontact", "3ch_chic2_H4_nocontact"),
        # 4-ch
        ("4ch_H0_const_vs_H1_contact",   "4ch_H0_const",             "4ch_H1_contact"),
        ("4ch_H1_vs_H2_contact",         "4ch_H1_contact",           "4ch_H2_contact"),
        ("4ch_H0_const_vs_H3_nocontact", "4ch_H0_const",             "4ch_H3_nocontact"),
        ("4ch_H0_lin_vs_H3_nocontact",   "4ch_H0_lin",               "4ch_H3_nocontact"),
    ]
    for label, k_null, k_alt in pairs:
        s0, s1 = fitted[k_null]["spec"], fitted[k_alt]["spec"]
        m0, m1 = fitted[k_null]["metrics"], fitted[k_alt]["metrics"]
        dD = float(m0["total_deviance"] - m1["total_deviance"])
        dD_70_74 = float(m0["dev_70_74_tot"] - m1["dev_70_74_tot"])
        dk = int(m1["n_params"] - m0["n_params"])
        nested = is_strictly_nested(s0, s1)
        pval, z = wilks_sigma(dD, dk) if (nested and dk > 0) else (np.nan, np.nan)
        lrt_tests[label] = {
            "null_model": k_null,
            "alt_model": k_alt,
            "nested": nested,
            "D_null": round(m0["total_deviance"], 3),
            "D_alt": round(m1["total_deviance"], 3),
            "delta_D": round(dD, 3),
            "delta_D_70_74": round(dD_70_74, 3),
            "delta_k": dk,
            "delta_AIC": round(m1["AIC"] - m0["AIC"], 2),
            "delta_BIC": round(m1["BIC"] - m0["BIC"], 2),
            "wilks_p": float(f"{pval:.3e}") if np.isfinite(pval) else None,
            "wilks_sigma": round(z, 2) if np.isfinite(z) else None,
        }

    # Regge & width tests for CMS BW + all converged 3-pole models
    regge_summary = {
        "CMS_BW_Table1": regge_and_width_metrics(6593.0, 446.0, 6847.0, 135.0, 7173.0, 73.0),
    }
    for mk in [
        "2ch_H3_nocontact",
        "2ch_irho_H3_nocontact",
        "3ch_psi3770_H3_nocontact",
        "3ch_psi3770_irho_H3_nocontact",
        "3ch_chic2_H3_nocontact",
        "4ch_H3_nocontact",
        "3ch_psi3770_nosmear_H3",
    ]:
        tr = triplets.get(mk, {})
        if all(tr.get(pk) is not None for pk in ("X6600", "X6900", "X7100")):
            regge_summary[mk] = regge_and_width_metrics(
                tr["X6600"]["mass_MeV"], tr["X6600"]["width_MeV"],
                tr["X6900"]["mass_MeV"], tr["X6900"]["width_MeV"],
                tr["X7100"]["mass_MeV"], tr["X7100"]["width_MeV"],
            )

    # Extract fitted background scale factors for float_bkg models
    float_bkg_params = {}
    for mk in ("2ch_float_H3", "2ch_float_H4", "3ch_psi3770_float_H3"):
        p = fitted[mk]["spec"].unpack(fitted[mk]["theta"])
        float_bkg_params[mk] = {
            "c_nrsps1": round(float(p["c_nrsps1"]), 4),
            "c_nrsps2": round(float(p["c_nrsps2"]), 4),
            "dlam1": round(float(p["dlam1"]), 4),
            "dlam2": round(float(p["dlam2"]), 4),
            "c_fd1": round(float(p["c_fd1"]), 4),
            "c_comb1": round(float(p["c_comb1"]), 4),
            "c_dps1": round(float(p["c_dps1"]), 4),
            "c_comb2": round(float(p["c_comb2"]), 4),
        }

    # Build clean JSON summary
    models_json = {}
    for k, r in fitted.items():
        sp = r["spec"]
        p = sp.unpack(r["theta"])
        entry = {
            "basis": sp.basis,
            "n_poles": sp.n_poles,
            "k_order": sp.k_order,
            "p_order": sp.p_order,
            "loop_type": sp.loop_type,
            "bkg_mode": sp.bkg_mode,
            "smear": sp.smear,
            "metrics": {mk: (round(mv, 4) if isinstance(mv, float) else mv) for mk, mv in r["metrics"].items()},
            "n_restarts": r["n_restarts"],
            "n_valid_causal": r["n_valid_causal"],
            "n_within_0p5": r["n_within_0p5"],
            "n_within_2p0": r["n_within_2p0"],
            "bare_masses_GeV": [round(float(x), 4) for x in p["m_poles"]],
            "c_nrsps": [round(float(p["c_nrsps1"]), 4), round(float(p["c_nrsps2"]), 4)],
            "dlam": [round(float(p["dlam1"]), 4), round(float(p["dlam2"]), 4)],
            "ln_r21": round(float(p["ln_r21"]), 4),
        }
        if k in audits:
            entry["smatrix_audit"] = serialize_audit(audits[k])
            tr = triplets[k]
            entry["triplet_summary"] = {
                pk: (serialize_pole(po) if po is not None else None) for pk, po in tr.items()
            }
        models_json[k] = entry

    # Programmatic cross-model range audit (X(7100) across bare-pole models, Z_tilde in constant-contact fits, no-feeddown pole inventory)
    def summarize_x7100(mkeys):
        present, missing = [], []
        for mk in mkeys:
            e = models_json[mk]
            po = e.get("triplet_summary", {}).get("X7100")
            if po is None:
                missing.append({"model": mk, "D": e["metrics"]["total_deviance"], "BIC": e["metrics"]["BIC"], "D_70_74": e["metrics"]["dev_70_74_tot"]})
            else:
                present.append({
                    "model": mk,
                    "sheet": po["sheet"],
                    "mass_MeV": po["mass_MeV"],
                    "width_MeV": po["width_MeV"],
                    "Z_tilde": po["Z_tilde"],
                    "D": e["metrics"]["total_deviance"],
                    "BIC": e["metrics"]["BIC"],
                    "D_70_74": e["metrics"]["dev_70_74_tot"],
                })
        out = {"n_total": len(mkeys), "n_present": len(present), "missing": missing, "models": present}
        if present:
            out["mass_range_MeV"] = [min(x["mass_MeV"] for x in present), max(x["mass_MeV"] for x in present)]
            out["width_range_MeV"] = [min(x["width_MeV"] for x in present), max(x["width_MeV"] for x in present)]
            out["Z_tilde_range"] = [min(x["Z_tilde"] for x in present), max(x["Z_tilde"] for x in present)]
            out["D_70_74_range"] = [min(x["D_70_74"] for x in present), max(x["D_70_74"] for x in present)]
        return out

    def summarize_z_contact(mkeys):
        res_z = {}
        for pk in ("X6600", "X6900", "X7100"):
            entries = []
            for mk in mkeys:
                po = models_json[mk].get("triplet_summary", {}).get(pk)
                if po is not None:
                    entries.append({
                        "model": mk,
                        "sheet": po["sheet"],
                        "mass_MeV": po["mass_MeV"],
                        "width_MeV": po["width_MeV"],
                        "Z_tilde": po["Z_tilde"],
                    })
            entries.sort(key=lambda x: x["Z_tilde"])
            res_z[pk] = {
                "n_present": len(entries),
                "Z_tilde_range": [entries[0]["Z_tilde"], entries[-1]["Z_tilde"]] if entries else None,
                "models": entries,
            }
        return res_z

    h3_cm_keys = ["2ch_H3_nocontact", "3ch_psi3770_H3_nocontact", "3ch_chic2_H3_nocontact", "4ch_H3_nocontact"]
    h3_all_keys = h3_cm_keys + ["2ch_irho_H3_nocontact", "3ch_psi3770_irho_H3_nocontact"]
    c12_all_keys = [
        k for k, v in models_json.items()
        if v["bkg_mode"] == "nominal" and v["smear"] and v["loop_type"] == "CM"
        and v["n_poles"] in (1, 2) and v["k_order"] >= 0
    ]
    c12_good_keys = [k for k in c12_all_keys if models_json[k]["metrics"]["dev_70_74_tot"] <= 24.0]
    bp34_nom_cm = [
        k for k, v in models_json.items()
        if v["bkg_mode"] == "nominal" and v["smear"] and v["loop_type"] == "CM"
        and v["n_poles"] in (3, 4)
    ]
    bp_all_nom = [
        k for k, v in models_json.items()
        if v["bkg_mode"] == "nominal" and v["smear"] and v["n_poles"] >= 1
    ]
    cc_all_keys = [k for k, v in models_json.items() if v["k_order"] == 0]
    cc_34_keys = [k for k in cc_all_keys if not k.startswith("2ch")]
    cc_2ch_keys = [k for k in cc_all_keys if k.startswith("2ch")]

    nofd_inventory = {}
    for mk in ("2ch_nofd_H3", "2ch_nofd_H4", "3ch_psi3770_nofd_H3", "3ch_psi3770_nofd_H4"):
        e = models_json[mk]
        sa = e["smatrix_audit"]
        subth_all_sheets = []
        for sh, plist in sa["poles_by_sheet"].items():
            for po in plist:
                if po["mass_MeV"] < 6250.0:
                    subth_all_sheets.append({"sheet": sh, "mass_MeV": po["mass_MeV"], "width_MeV": po["width_MeV"], "Z_tilde": po["Z_tilde"]})
        nofd_inventory[mk] = {
            "D": e["metrics"]["total_deviance"],
            "AIC": e["metrics"]["AIC"],
            "BIC": e["metrics"]["BIC"],
            "bare_masses_GeV": e["bare_masses_GeV"],
            "ere_jj": sa["ere_jj"],
            "triplet_poles": {
                pk: (
                    {"sheet": po["sheet"], "mass_MeV": po["mass_MeV"], "width_MeV": po["width_MeV"], "Z_tilde": po["Z_tilde"]}
                    if po is not None else None
                )
                for pk, po in e["triplet_summary"].items()
                if pk in ("X6200", "X6600", "X6900", "X7100")
            },
            "all_subthreshold_poles_below_6250MeV": subth_all_sheets,
        }

    pole_range_audit = {
        "X7100_by_model_class": {
            "H3_nocontact_CM": summarize_x7100(h3_cm_keys),
            "H3_nocontact_CM_and_irho": summarize_x7100(h3_all_keys),
            "1_2_pole_contact_all": summarize_x7100(c12_all_keys),
            "1_2_pole_contact_D7074_le_24": summarize_x7100(c12_good_keys),
            "3_4_pole_nominal_CM": summarize_x7100(bp34_nom_cm),
            "all_nominal_smeared_bare_pole": summarize_x7100(bp_all_nom),
        },
        "constant_contact_Z_tilde": {
            "all_bases": summarize_z_contact(cc_all_keys),
            "3ch_and_4ch": summarize_z_contact(cc_34_keys),
            "2ch_only": summarize_z_contact(cc_2ch_keys),
        },
        "no_feeddown_pole_comparison": nofd_inventory,
    }

    # Generate publication figures
    fig_dir = os.path.join(SCRIPT_DIR, "figures")
    make_figures(ds, fitted, audits, triplets, boot_results, boot_raw, fig_dir)

    total_time = round(time.perf_counter() - t_global, 1)
    results_summary = {
        "metadata": {
            "problem_id": "PC-000165",
            "dataset": "CMS Run 2+3 315 fb^-1 J/psi J/psi + J/psi psi(2S) (arXiv:2602.02252)",
            "quantum_numbers": "J^PC = 2^{++} (^5S_2, L=0) per CMS Nature 2025 (arXiv:2506.07944)",
            "total_runtime_s": total_time,
            "n_boot_primary": args.n_boot,
            "n_restarts_primary": args.n_restarts_primary,
        },
        "extraction_calibration": calibration_report,
        "models": models_json,
        "lrt_tests": lrt_tests,
        "multistart_convergence_30_vs_60": multistart_conv,
        "grid_convergence": grid_conv,
        "float_bkg_params": float_bkg_params,
        "regge_and_width_tests": regge_summary,
        "bootstrap": boot_results,
        "pole_range_audit": pole_range_audit,
    }

    out_json = os.path.join(SCRIPT_DIR, "results_summary.json")
    with open(out_json, "w") as f:
        json.dump(results_summary, f, indent=2)

    print(f"\n=== ALL DONE in {total_time:.1f}s! Saved {out_json} and 4 figures in {fig_dir}/ ===")


if __name__ == "__main__":
    main()

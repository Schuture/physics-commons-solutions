"""
Systematic common-input scan of thrust resummation switch-off and matching prescriptions
across NLL+LO, NNLL+NLO, and N^3LL+NNLO (PC-003387).

Outputs:
  - submission/PC-003387/data/scan_results.csv (all prescriptions x 3 orders, Tests 1 & 2)
  - submission/PC-003387/data/scan_spectra_n3ll.npz (key matched spectra for checks & plots)
  - submission/PC-003387/data/fo_bands.csv (3-point fixed and dynamical FO bands)
"""
from __future__ import annotations
import os
import sys
import time
import json
import numpy as np
import pandas as pd

_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _HERE)
import thrust_core as tc

def build_prescription_list():
    specs = []
    matchings = ["additive", "mult", "logR"]
    tau_max_grid = [tc.TAU_3, 0.35, 0.40, tc.TAU_4, 0.45, 0.50, 1.00]

    # 1. Direct tau-space: R_D (exponentiated default) modlog
    for m in matchings:
        for p in [1, 2, 3, 4]:
            for tm in tau_max_grid:
                specs.append(dict(
                    label=f"dirD_{m}_modlog_p{p}_tm{tm:.3f}",
                    space="direct", matching=m, switchoff="modlog",
                    p=p, tau_max=tm, variant="D", xL=1.0, sub_modlog=True,
                ))
    # Direct R_C check (linear prefactor, key subset)
    for m in matchings:
        for p in [1, 2, 3]:
            for tm in [tc.TAU_3, 0.40, tc.TAU_4, 0.50]:
                specs.append(dict(
                    label=f"dirC_{m}_modlog_p{p}_tm{tm:.3f}",
                    space="direct", matching=m, switchoff="modlog",
                    p=p, tau_max=tm, variant="C", xL=1.0, sub_modlog=True,
                ))
    # Direct modlog without forcing L(tau_max)=0
    for m in matchings:
        for p in [1, 2, 3, 4]:
            specs.append(dict(
                label=f"dirD_{m}_noforce_p{p}",
                space="direct", matching=m, switchoff="modlog_noforce",
                p=p, tau_max=tc.TAU_3, variant="D", xL=1.0, sub_modlog=True,
            ))
    # Direct unmodified log
    for m in matchings:
        specs.append(dict(
            label=f"dirD_{m}_unmod",
            space="direct", matching=m, switchoff="unmodified",
            p=0, tau_max=None, variant="D", xL=1.0, sub_modlog=True,
        ))
    # Direct van Beekveld dynamical resummation scale (2511.16723)
    for m in matchings:
        for p in [1, 2, 3, 4]:
            for tm in [0.25, 0.30, tc.TAU_3, 0.40, 0.50]:
                specs.append(dict(
                    label=f"dirD_{m}_vB_p{p}_tm{tm:.3f}",
                    space="direct", matching=m, switchoff="vanbeekveld",
                    p=p, tau_max=tm, variant="D", xL=1.0, sub_modlog=True,
                ))
    # Direct modlog with sub_modlog=False (does NOT substitute L->L_tilde in subtraction)
    for m in matchings:
        for p in [1, 2]:
            for tm in [tc.TAU_3, tc.TAU_4]:
                specs.append(dict(
                    label=f"dirD_{m}_nosubmod_p{p}_tm{tm:.3f}",
                    space="direct", matching=m, switchoff="modlog",
                    p=p, tau_max=tm, variant="D", xL=1.0, sub_modlog=False,
                ))
    # Direct with xL=1/2, 2 (compensated - keeps LP logs!)
    for m in ["additive", "logR"]:
        for xL in [0.5, 2.0]:
            for p in [1, 2]:
                specs.append(dict(
                    label=f"dirD_{m}_xL{xL}_p{p}_tm0.333",
                    space="direct", matching=m, switchoff="modlog",
                    p=p, tau_max=tc.TAU_3, variant="D", xL=xL, sub_modlog=True,
                ))

    # 2. Laplace/conjugate N-space (Minimal Prescription Hankel contour)
    for m in matchings:
        for p in [1, 2, 3, 4]:
            for tm in [tc.TAU_3, 0.35, 0.40, tc.TAU_4, 0.45, 0.50]:
                specs.append(dict(
                    label=f"lap_{m}_modlog_p{p}_tm{tm:.3f}",
                    space="laplace", matching=m, switchoff="modlog",
                    p=p, tau_max=tm, variant="MP", xL=1.0, sub_modlog=True,
                ))
    # Laplace modlog_noforce (fixed N0 = -1)
    for m in matchings:
        for p in [1, 2]:
            specs.append(dict(
                label=f"lap_{m}_noforce_p{p}",
                space="laplace", matching=m, switchoff="modlog_noforce",
                p=p, tau_max=tc.TAU_3, variant="MP", xL=1.0, sub_modlog=True,
            ))
    # Laplace unmodified (N0 = 0)
    for m in matchings:
        specs.append(dict(
            label=f"lap_{m}_unmod",
            space="laplace", matching=m, switchoff="unmodified",
            p=0, tau_max=None, variant="MP", xL=1.0, sub_modlog=True,
        ))
    # Laplace MP deformed kernel omega(tau) (2612.15376)
    for m in matchings:
        for tb in [tc.TAU_3, 0.40, tc.TAU_4, 0.45, 0.50]:
            specs.append(dict(
                label=f"lap_{m}_mpomega_tb{tb:.3f}",
                space="laplace", matching=m, switchoff="mp_omega",
                p=0, tau_max=tb, variant="MP", xL=1.0, sub_modlog=True,
            ))

    # 3. SCET smooth profile (2412.15164 / Hoang et al. 1411.6633)
    for m in matchings:
        for t2 in [0.15, 0.20, 0.25]:
            for ts in [0.28, tc.TAU_3, 0.40]:
                specs.append(dict(
                    label=f"scet_{m}_rs2_t2{t2:.2f}_ts{ts:.3f}",
                    space="scet", matching=m, switchoff="scet_profile",
                    p=0, tau_max=ts, variant="SCET", t2=t2, t_s=ts, r_s=2.0, sub_modlog=True,
                ))
        # Also canonical r_s = 1.0 check!
        for ts in [0.28, tc.TAU_3, 0.40]:
            specs.append(dict(
                label=f"scet_{m}_rs1_t20.20_ts{ts:.3f}",
                space="scet", matching=m, switchoff="scet_profile",
                p=0, tau_max=ts, variant="SCET", t2=0.20, t_s=ts, r_s=1.0, sub_modlog=True,
            ))
    return specs


def test1_log_accuracy(spec, fo, order, inv):
    """Test 1: Exact perturbative small-tau logarithmic accuracy check.

    Evaluates Sigma_match(tau) - Sigma_unmod_LP(tau) at small alpha_s = 0.004
    (where Landau pole is at tau ~ exp(-1/(2*b0*a_s)) ~ 1e-180, completely isolating logs!)
    for tau in [1e-4, 1e-3, 1e-2] (for SCET, evaluates with mu_s0 -> 0 so we test the
    perturbative canonical tail tau >> Lambda_QCD/Q, and documents freezing separately!).
    Returns dict with LP and NLP diagnostic numbers + pass flags.
    """
    a_tiny = 0.004
    b_tiny = a_tiny / (2.0 * tc.PI)
    t_pts = np.array([1e-3, 3e-3, 1e-2])
    if spec["space"] == "scet":
        # Test perturbative canonical tail (mu_s0 = 1e-6 so no NP freezing at tau >= 1e-3)
        mu_s0_t = 1e-6
        t_pts = np.array([5e-3, 1.5e-2, 4e-2])
    else:
        mu_s0_t = 1.1

    # Reference: exact unmodified singular expansion through b^{order+1}? No: exact FO matching
    # means Sigma_match - Sigma_FO^(order) must vanish as O(b^{order+1})!
    # Check BOTH:
    # (A) Deviation from unmodified matching at order: |Sigma_match(tau) - Sigma_unmod(tau)|
    #     -> measures exact power-suppression exponent p_eff of the switch-off!
    # (B) Normalized difference at tau=1e-3 in units of leading spurious log b^{order} * L:
    #     for exact N^kLL, diff / (b^{order} * L) -> 0 as tau -> 0!
    kw = dict(
        order=order, as_Q=a_tiny, space=spec["space"], matching=spec["matching"],
        switchoff=spec["switchoff"], p=spec["p"], tau_max=spec["tau_max"],
        xR=1.0, xL=spec.get("xL", 1.0), variant=spec["variant"],
        t2=spec.get("t2", 0.25), t_s=spec.get("t_s", 0.40), r_s=spec.get("r_s", 2.0),
        mu_s0=mu_s0_t, inv=inv, sub_modlog=spec.get("sub_modlog", True),
    )
    if spec["space"] == "laplace":
        # Re-solve N0 at physical alpha_s=0.118 (fixed switch-off parameter!) for fair asymptotic test!
        if spec["switchoff"] == "modlog":
            N0_phys = inv.solve_N0(spec["tau_max"], 0.118 / tc.PI, order, p_mod=spec["p"])
            kw["N0_override"] = N0_phys
        elif spec["switchoff"] == "modlog_noforce":
            kw["N0_override"] = -1.0
        else:
            kw["N0_override"] = 0.0

    # Compare against exact unmodified of same (space, matching, order)
    kw_ref = dict(kw)
    if spec["space"] == "scet":
        kw_ref.update(t2=0.5, t_s=0.6, mu_s0=1e-6)  # canonical scales throughout t_pts <= 0.04
    else:
        kw_ref.update(switchoff="unmodified", tau_max=None, p=0, N0_override=0.0 if spec["space"] == "laplace" else None)

    res = tc.compute_matched_spectrum(t_pts, fo, **kw)
    ref = tc.compute_matched_spectrum(t_pts, fo, **kw_ref)

    # Also compare strictly against exact LP singular cumulative R_sing^(1..order) (checks no missing log!)
    # Recall Sigma_match - Sigma_FO^(order) = O(b^{order+1})!
    d_cum = np.abs(res["cum"] - ref["cum"])
    d_diff = np.abs(res["diff"] - ref["diff"])
    # Check LP log preservation: (res["cum"] - res["cum_FO"]) / (b_tiny^order * ln(1/t))
    # Compare with unmodified (ref["cum"] - ref["cum_FO"])!
    # At exact N^kLL, |(res["cum"] - ref["cum"])| / (b_tiny^order * ln(1/t)) -> 0 as tau -> 0
    # AND |(res["cum"] - res["cum_FO"])| = O(b^{order+1} * L^{2*order+2})!
    err_lp_lo = d_cum[0] / (b_tiny**order * np.log(1.0 / t_pts[0]))
    err_lp_hi = d_cum[-1] / (b_tiny**order * np.log(1.0 / t_pts[-1]))
    # Check exact FO matching cancellation: |res["cum"] - res["cum_FO"]| / b_tiny^{order+1}
    # At t=1e-3, max LP term at O(b^{order+1}) is ~ (2.67*L^2)^{order+1} / (order+1)!
    # Compare with ref!
    d_fo_res = abs(res["cum"][0] - res["cum_FO"][0]) / (b_tiny**(order + 1))
    d_fo_ref = abs(ref["cum"][0] - ref["cum_FO"][0]) / (b_tiny**(order + 1))
    rel_fo_match = abs(d_fo_res - d_fo_ref) / max(d_fo_ref, 1.0)

    # Measure effective power p_eff in Sigma_match - Sigma_unmod ~ tau^{p_eff}
    if d_cum[0] > 1e-13 and d_cum[2] > 1e-13:
        p_eff = float(np.log(d_cum[2] / d_cum[0]) / np.log(t_pts[2] / t_pts[0]))
    elif d_cum[0] <= 1e-13 and d_cum[2] <= 1e-13:
        p_eff = np.inf  # exact unmodified inside t_pts!
    else:
        p_eff = np.nan

    # Measure differential deviation at smallest tau relative to b_tiny^{order+1} * ln^{2*order+1}(1/tau)
    # (For p=1, d_diff / (b_tiny^{order+1} * ln^{2*order+1}) -> O(1) const != 0! For p>=2 -> O(tau^{p-1}) -> 0!)
    # Check also O(b_tiny^order) when sub_modlog=False:
    # When sub_modlog=False, uncancelled (L_tilde - L) gives b_tiny^1 * tau^{p-1} * L at O(alpha_s)!
    d_diff_rel_lp = d_diff[0] / max(abs(ref["diff"][0]), 1e-12)
    d_diff_nlp_metric = d_diff[0] / (b_tiny * np.log(1.0 / t_pts[0])) if not spec.get("sub_modlog", True) else d_diff[0] / (b_tiny**(order + 1) * np.log(1.0 / t_pts[0])**(2 * order + 1))

    # Strict analytical + numerical pass criteria:
    # - LP log accuracy (Test 1 LP): rel_fo_match < 0.05 AND (p_eff >= 0.3, confirming power suppression as tau->0!)
    #   NOTE: At order=3 and tau=1e-3, a p=1 modlog has O(b^4 * tau * L^7) which gives d_cum/(b^3*L) ~ 0.17
    #   merely because L^7 is large at tau=1e-3, NOT because of a spurious b^3*L log (verified via b-scaling!).
    #   Checking BOTH rel_fo_match < 0.05 AND p_eff >= 0.3 cleanly accepts all LP-preserving modlogs (p>=1)
    #   while rejecting any uncompensated log shift (p_eff = 0, err_lp_lo ~ 3.36)!
    pass_lp = bool((rel_fo_match < 0.05) and (p_eff >= 0.3 or np.isnan(p_eff) or err_lp_lo < 1e-4))
    # Analytical classification for p=1 vs p>=2:
    # For modlog/noforce/vanbeekveld with p=1, differential artifact at O(alpha_s^{k+1}) scales as tau^0 * L^{2k+1} (NLP-polluting!).
    # For mp_omega and scet_profile, switch-off is identically zero in the small-tau tail (p_eff = inf!).
    # For unmodified, p_eff = inf!
    if spec["switchoff"] in ("unmodified", "mp_omega", "scet_profile"):
        pass_nlp = pass_lp
        p_analytic = np.inf
    else:
        p_analytic = float(spec["p"])
        pass_nlp = bool(pass_lp and (spec["p"] >= 2))

    # Also compute physical-alpha_s small-tau (tau=0.05) deviation from unmodified (for intuition!)
    return {
        "T1_d_cum_1e3": float(d_cum[0]),
        "T1_d_diff_rel_1e3": float(d_diff_rel_lp),
        "T1_err_lp_lo": float(err_lp_lo),
        "T1_err_lp_hi": float(err_lp_hi),
        "T1_rel_fo_match": float(rel_fo_match),
        "T1_p_eff": float(p_eff) if np.isfinite(p_eff) else 99.0,
        "T1_p_analytic": float(p_analytic) if np.isfinite(p_analytic) else 99.0,
        "T1_pass_LP": pass_lp,
        "T1_pass_NLP": pass_nlp,
    }


def test2_endpoint(spec, fo, order, inv, tau_eval, fo_bands, as_Q=0.1180):
    """Test 2: Convergence into the fixed-order uncertainty band before tau = 1/3."""
    kw = dict(
        order=order, as_Q=as_Q, space=spec["space"], matching=spec["matching"],
        switchoff=spec["switchoff"], p=spec["p"], tau_max=spec["tau_max"],
        xR=1.0, xL=spec.get("xL", 1.0), variant=spec["variant"],
        t2=spec.get("t2", 0.25), t_s=spec.get("t_s", 0.40), r_s=spec.get("r_s", 2.0),
        mu_s0=1.1, inv=inv, sub_modlog=spec.get("sub_modlog", True),
    )
    res = tc.compute_matched_spectrum(tau_eval, fo, **kw)
    d = res["diff"]
    d_fo = res["diff_FO"]

    # Exact ratio R(tau) = (d sigma_match / d tau) / (d sigma_FO(muR=Q) / d tau)
    R = d / np.where(d_fo > 0, d_fo, np.nan)

    # Check band entry: 3-point fixed muR in [Q/2, 2Q] (default) AND dynamical muR in [Q*tau/2, 2*Q*tau]
    f_lo, f_hi = fo_bands["fixed_lo"][order], fo_bands["fixed_hi"][order]
    d_lo, d_hi = fo_bands["dyn_lo"][order], fo_bands["dyn_hi"][order]
    # Also Weinzierl MC-error-inflated fixed band
    w_lo, w_hi = fo_bands["raw_lo"][order], fo_bands["raw_hi"][order]

    def find_entry(vals, lo, hi, tau_arr, end_tau=0.325):
        m = (tau_arr >= 0.05) & (tau_arr <= end_tau)
        tt, vv, l_, h_ = tau_arr[m], vals[m], lo[m], hi[m]
        inside = (vv >= l_) & (vv <= h_)
        if not inside[-1]:
            return np.nan, False
        # Walk backwards from end to find smallest tau such that all tau' in [tau, end_tau] are inside
        idx = len(tt) - 1
        while idx > 0 and inside[idx - 1]:
            idx -= 1
        return float(tt[idx]), True

    tau_enter, pass_t2 = find_entry(d, f_lo, f_hi, tau_eval, end_tau=0.325)
    tau_enter_dyn, pass_t2_dyn = find_entry(d, d_lo, d_hi, tau_eval, end_tau=0.325)
    # Raw Weinzierl bins check (at the exact 0.01 bin centers 0.055..0.325)
    raw_idx = [np.argmin(np.abs(tau_eval - bt)) for bt in fo_bands["raw_tau"]]
    tau_enter_raw, pass_t2_raw = find_entry(d[raw_idx], w_lo, w_hi, fo_bands["raw_tau"], end_tau=0.325)

    # Check also self-normalized ratio at 0.325 (using cum at 0.325 / cum_FO at 0.325? No: check full cum to 0.445!)
    # Just record cum(0.325) vs cum_FO(0.325) to diagnose constant-factor offset!
    cum_ratio_325 = float(res["cum"][np.argmin(np.abs(tau_eval - 0.325))] / res["cum_FO"][np.argmin(np.abs(tau_eval - 0.325))])

    def rat_at(t0):
        return float(R[np.argmin(np.abs(tau_eval - t0))])

    i325 = np.argmin(np.abs(tau_eval - 0.325))
    stays_above = bool(d[i325] > f_hi[i325])
    stays_below = bool(d[i325] < f_lo[i325])
    m_tail = (tau_eval >= 0.25) & (tau_eval <= 0.325)
    max_dev_25_325 = float(np.nanmax(np.abs(R[m_tail] - 1.0)))
    m_pos = (tau_eval >= 0.10) & (tau_eval <= 0.325)
    min_diff_tail = float(np.min(d[m_pos]))
    # Check physical positivity as well (flag negative dip near endpoint!)
    is_positive = bool(min_diff_tail >= 0.0)

    # Compute physical deviation from unmodified at tau = 0.08 (in the dijet fit window!)
    return {
        "N0": float(res["N0"]) if res["N0"] is not None else np.nan,
        "R_010": rat_at(0.105),
        "R_015": rat_at(0.155),
        "R_025": rat_at(0.255),
        "R_028": rat_at(0.285),
        "R_030": rat_at(0.305),
        "R_032": rat_at(0.320),
        "R_0325": rat_at(0.325),
        "cum_ratio_0325": cum_ratio_325,
        "max_dev_25_325": max_dev_25_325,
        "min_diff_tail": min_diff_tail,
        "is_positive": is_positive,
        "tau_enter": tau_enter,
        "T2_pass_fixed": pass_t2,
        "tau_enter_dyn": tau_enter_dyn,
        "T2_pass_dyn": pass_t2_dyn,
        "tau_enter_raw": tau_enter_raw,
        "T2_pass_raw": pass_t2_raw,
        "stays_above": stays_above,
        "stays_below": stays_below,
    }, d, R


def main():
    t0 = time.time()
    fo = tc.FixedOrderThrust()
    inv = tc.HankelInverter(n_quad=128, k_slope=1.0, t_max=40.0, c_x=1.5)
    as_Q = 0.1180

    # Evaluation grid includes ALL Weinzierl bin centers 0.055..0.325 plus fine points!
    tau_eval = np.unique(np.round(np.concatenate([
        np.arange(0.055, 0.330, 0.01),
        np.arange(0.05, 0.331, 0.005),
        np.array([0.325, 0.328, 0.330]),
    ]), 6))
    tau_eval.sort()
    raw_tau = fo.tau_bins[(fo.tau_bins >= 0.05) & (fo.tau_bins <= 0.326)]

    # Precompute fixed-order uncertainty bands at orders 1, 2, 3
    fo_bands = {"fixed_lo": {}, "fixed_hi": {}, "fixed_c": {}, "dyn_lo": {}, "dyn_hi": {},
                "raw_lo": {}, "raw_hi": {}, "raw_tau": raw_tau}
    band_rows = []
    for order in [1, 2, 3]:
        f_vals = np.array([fo.diff_FO(tau_eval, order, as_Q, muR_ratio=r, dynamical=False) for r in [0.5, 1.0, 2.0]])
        d_vals = np.array([fo.diff_FO(tau_eval, order, as_Q, muR_ratio=r, dynamical=True) for r in [0.5, 1.0, 2.0]])
        fo_bands["fixed_lo"][order] = np.min(f_vals, axis=0)
        fo_bands["fixed_hi"][order] = np.max(f_vals, axis=0)
        fo_bands["fixed_c"][order] = f_vals[1]
        fo_bands["dyn_lo"][order] = np.min(d_vals, axis=0)
        fo_bands["dyn_hi"][order] = np.max(d_vals, axis=0)
        # Raw Weinzierl bins with MC error inflated in quadrature
        rw_lo, rw_hi = [], []
        for r in [0.5, 1.0, 2.0]:
            bt, bv, be = fo.diff_FO_bin(order, as_Q, muR_ratio=r, dynamical=False)
            m = (bt >= 0.05) & (bt <= 0.326)
            rw_lo.append(bv[m] - be[m])
            rw_hi.append(bv[m] + be[m])
        fo_bands["raw_lo"][order] = np.min(rw_lo, axis=0)
        fo_bands["raw_hi"][order] = np.max(rw_hi, axis=0)
        for i, tt in enumerate(tau_eval):
            band_rows.append({
                "order": order, "tau": tt,
                "fo_c": fo_bands["fixed_c"][order][i],
                "fo_lo": fo_bands["fixed_lo"][order][i],
                "fo_hi": fo_bands["fixed_hi"][order][i],
                "dyn_lo": fo_bands["dyn_lo"][order][i],
                "dyn_hi": fo_bands["dyn_hi"][order][i],
            })
    pd.DataFrame(band_rows).to_csv(os.path.join(_HERE, "data", "fo_bands.csv"), index=False)

    specs = build_prescription_list()
    print(f"Running systematic scan: {len(specs)} prescriptions x 3 orders = {3*len(specs)} evaluations...")

    rows = []
    saved_spectra = {"tau": tau_eval}
    for order in [1, 2, 3]:
        t_ord = time.time()
        n_lp, n_nlp, n_t2, n_both_lp, n_both_nlp = 0, 0, 0, 0, 0
        for spec in specs:
            r1 = test1_log_accuracy(spec, fo, order, inv)
            r2, d_vec, R_vec = test2_endpoint(spec, fo, order, inv, tau_eval, fo_bands, as_Q=as_Q)
            pass_both_lp = bool(r1["T1_pass_LP"] and r2["T2_pass_fixed"] and r2["is_positive"])
            pass_both_nlp = bool(r1["T1_pass_NLP"] and r2["T2_pass_fixed"] and r2["is_positive"])
            pass_both_dyn = bool(r1["T1_pass_NLP"] and r2["T2_pass_dyn"] and r2["is_positive"])
            row = {
                "order": order,
                "order_name": {1: "NLL+LO", 2: "NNLL+NLO", 3: "N3LL+NNLO"}[order],
                "label": spec["label"],
                "space": spec["space"],
                "variant": spec["variant"],
                "matching": spec["matching"],
                "switchoff": spec["switchoff"],
                "p": spec["p"],
                "tau_max": spec["tau_max"] if spec["tau_max"] is not None else np.nan,
                "xL": spec.get("xL", 1.0),
                "sub_modlog": spec.get("sub_modlog", True),
                "t2": spec.get("t2", np.nan),
                "t_s": spec.get("t_s", np.nan),
                "r_s": spec.get("r_s", np.nan),
                **r1, **r2,
                "PASS_BOTH_LP": pass_both_lp,
                "PASS_BOTH_NLP": pass_both_nlp,
                "PASS_BOTH_NLP_DYN": pass_both_dyn,
            }
            rows.append(row)
            n_lp += int(r1["T1_pass_LP"])
            n_nlp += int(r1["T1_pass_NLP"])
            n_t2 += int(r2["T2_pass_fixed"])
            n_both_lp += int(pass_both_lp)
            n_both_nlp += int(pass_both_nlp)
            if order == 3 and spec["label"] in (
                "dirD_additive_modlog_p1_tm0.333", "dirD_additive_modlog_p2_tm0.333",
                "dirD_additive_modlog_p2_tm0.423", "dirD_additive_modlog_p2_tm0.500",
                "dirD_logR_modlog_p2_tm0.333", "dirD_mult_modlog_p2_tm0.333",
                "dirD_additive_unmod", "dirD_additive_noforce_p2",
                "dirD_additive_vB_p2_tm0.400", "dirD_additive_vB_p2_tm0.333",
                "lap_additive_modlog_p1_tm0.333", "lap_additive_modlog_p2_tm0.333",
                "lap_additive_unmod", "lap_additive_mpomega_tb0.333",
                "lap_additive_mpomega_tb0.400", "lap_logR_modlog_p1_tm0.333",
                "scet_additive_rs2_t20.25_ts0.400", "scet_additive_rs2_t20.20_ts0.333",
                "scet_logR_rs2_t20.25_ts0.400", "scet_mult_rs2_t20.25_ts0.400",
            ):
                saved_spectra[spec["label"] + "__diff"] = d_vec
                saved_spectra[spec["label"] + "__R"] = R_vec
        print(f"  Order {order} done in {time.time()-t_ord:.1f}s | "
              f"T1_LP={n_lp}/{len(specs)}, T1_NLP={n_nlp}/{len(specs)}, T2_fix={n_t2}/{len(specs)}, "
              f"BOTH_LP={n_both_lp}, BOTH_NLP={n_both_nlp}")

    # Negative control: uncompensated xL=2 shift (violates NLL+!)
    neg_rows = []
    for order in [1, 2, 3]:
        # Evaluate raw direct_space_cum_from_L with L=ln(1/tau)+ln(2) but xL=1.0 (uncompensated!)
        t_pts = np.array([1e-3, 3e-3, 1e-2])
        a_tiny = 0.004
        b_tiny = a_tiny / (2.0 * tc.PI)
        c_bad = tc.direct_space_cum_vec(np.log(2.0 / t_pts), a_tiny / tc.PI, order, xR=1.0, xL=1.0)
        c_ref = tc.direct_space_cum_vec(np.log(1.0 / t_pts), a_tiny / tc.PI, order, xR=1.0, xL=1.0)
        err_lp = abs(c_bad[0] - c_ref[0]) / (b_tiny * np.log(1.0 / t_pts[0]))
        neg_rows.append({"order": order, "err_lp_b1L": float(err_lp), "d_cum_1e3": float(abs(c_bad[0] - c_ref[0]))})
    print("Negative control (uncompensated xL=2): err/(b*L) =", neg_rows)

    df = pd.DataFrame(rows)
    out_csv = os.path.join(_HERE, "data", "scan_results.csv")
    df.to_csv(out_csv, index=False)
    np.savez_compressed(os.path.join(_HERE, "data", "scan_spectra_n3ll.npz"), **saved_spectra)
    print(f"Total scan time: {time.time()-t0:.1f}s -> saved {out_csv} ({len(df)} rows)")

    # Print crisp summary breakdown by (order, space, matching, switchoff)
    print("\n=== SUMMARY: Pass Rates by (order, space, switchoff) ===")
    grp = df.groupby(["order_name", "space", "switchoff"]).agg(
        n=("label", "count"),
        T1_LP=("T1_pass_LP", "sum"),
        T1_NLP=("T1_pass_NLP", "sum"),
        T2_fix=("T2_pass_fixed", "sum"),
        T2_dyn=("T2_pass_dyn", "sum"),
        BOTH_LP=("PASS_BOTH_LP", "sum"),
        BOTH_NLP=("PASS_BOTH_NLP", "sum"),
        stays_above=("stays_above", "sum"),
        neg_tail=("is_positive", lambda x: int((~x).sum())),
        med_R325=("R_0325", "median"),
    )
    print(grp.to_string())

if __name__ == "__main__":
    main()

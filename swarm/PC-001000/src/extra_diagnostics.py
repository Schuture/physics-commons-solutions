#!/usr/bin/env python3
"""
Post-fit diagnostic suite for PC-001000 (revised for non-redundant ratios and
matched halo-extent limits H, H1 <= 25 kpc; runs in ~2-3 min on 1 CPU core):
  1. H2-invariance plateau scans (H2 = 10, 14, 20, 25, 30, 40, 50, 100 kpc;
     H1 <= min(25, H2 - 0.5)) on BOTH the 283-pt non-redundant primary set
     and the 416-pt legacy redundant set (NE=480, n_z_quad=32).
  2. Fixed-H1 profile scan for Model B (H1 = 3..25 kpc, H2 = H1 + 15) and
     fixed-H profile scan for Model S1 (H = 4..25 kpc) on the 283-pt set.
  3. Non-redundant spanning-tree robustness & cross-ratio covariance checks:
       - Alternative spanning tree NR_BC_BeB (B/C, Be/B, C/O, N/O + 10Be/9Be, 283 pts)
       - Pure O-referenced star tree NR_O_star (Be/O, B/O, C/O, N/O + 10Be/9Be, 282 pts)
       - Shared-species statistical covariance on NR_2021 (propagating shared C and O
         statistical variances from individual AMS-02 fluxes into cross-ratio off-diagonals)
       - Explicit 416-pt legacy reconciliation (diagonal + correlated ell=0.5, 1.0, 2.0 dec)
  4. Fair R >= 10 GV (and 10-100 GV) comparison on non-redundant AMS-02 ratios
     (Be/C, B/O, C/O, N/O) for C_McM_CGM_br vs S1_break vs B_eROSITA_H2_30.
  5. Cross-code 1D-analytic vs 1D-profile check WITH beta(R) + analytic Gaussian/delta
     10Be disk-thickness attenuation factor.
  6. Schroer (2026) Appendix Eqs. (3, 13-15) vs main-text Eq. (2) accuracy table
     comparing BOTH literal u2 and adiabatic u2_eff = u1 + (2+gamma_H)/3*(u2-u1).
  7. Residual snapshots for S1_break, B_eROSITA_H2_30, and B_eROSITA_H2_14.
"""
import json
import math
import os
import time
import numpy as np
from scipy.optimize import least_squares
from scipy.special import erfc

import age_distributions as ad
from cr_data import (
    DATA_DIR, DEFAULT_SOURCE_ABUND, CrossSectionTable,
    load_benchmark_datasets, load_ams02_element_fluxes, beta_gamma_from_T, R_from_T,
)
from transport_solvers import (
    solve_two_zone_1d, solve_nuclei_on_1d_profile,
    solve_giant_halo_2d, model_observables,
)
from run_fits import (
    FIT_KEYS, LEGACY_REDUNDANT_KEYS, H_MAX_KPC, SIGMA_H_FERRIERE,
    build_cov_inv, eval_chi2, _ensure_chol, _whitened_vec, make_src_abund,
)

AMS_NR_KEYS = ["AMS_BeC", "AMS_BO", "AMS_CO", "AMS_NO"]
NR_BC_BEB_KEYS = ["AMS_BC", "AMS_BeB", "ALL_10Be9Be", "AMS_CO", "AMS_NO"]
NR_O_STAR_KEYS = ["AMS_BeO", "AMS_BO", "ALL_10Be9Be", "AMS_CO", "AMS_NO"]
T_480 = np.geomspace(0.015, 5000.0, 480)


def fit_1d_fast(xs, ds, cov_invs, mode, keys, th0, H2_kpc=30.0, H_max_kpc=H_MAX_KPC, fixed_H=None):
    """Fast, exact NE=480, n_z_quad=32 TRF fit (7 params when fixed_H is given, 8 otherwise)."""
    chol = _ensure_chol(cov_invs)
    h_hi = min(H_max_kpc, H2_kpc - 0.5) if mode == "B" else H_max_kpc
    if fixed_H is None:
        if mode == "S1":
            pnames = ["log10_D0", "delta", "H_kpc", "u1_kms", "log10_Rb_GV", "delta_hi", "qC", "qN"]
            lo = np.array([0.1, 0.25, 0.8, 0.0, 1.7, 0.10, 0.4, 0.01])
            hi = np.array([1.6, 0.85, h_hi, 45.0, 3.0, 0.55, 1.3, 0.25])
            def unp(th):
                return dict(D0_1e28=10**th[0], delta1=th[1], R_ref_GV=10.0, H1_kpc=th[2], u1_kms=th[3],
                            D2_ratio=1.0, H2_kpc=th[2], u2_kms=th[3], R_break_GV=10**th[4], delta_hi=th[5],
                            gamma_inj=2.25, source_abund=make_src_abund(th[6], th[7]))
        else:
            pnames = ["log10_D0", "delta1", "H1_kpc", "u1_kms", "log10_u2_kms", "log10_D2_ratio", "qC", "qN"]
            lo = np.array([0.1, 0.30, 0.8, 0.0, 1.7, -3.5, 0.4, 0.01])
            hi = np.array([1.6, 0.90, h_hi, 45.0, 3.4, 0.5, 1.3, 0.25])
            def unp(th):
                return dict(D0_1e28=10**th[0], delta1=th[1], R_ref_GV=10.0, H1_kpc=th[2], u1_kms=th[3],
                            D2_ratio=10**th[5], H2_kpc=H2_kpc, u2_kms=10**th[4],
                            gamma_inj=2.25, source_abund=make_src_abund(th[6], th[7]))
        x0 = np.clip(th0, lo + 1e-5, hi - 1e-5)
    else:
        # 7-parameter vector (omit fixed H/H1 completely so Jacobian is well-conditioned!)
        th7 = [th0[0], th0[1], th0[3], th0[4], th0[5], th0[6], th0[7]]
        if mode == "S1":
            pnames = ["log10_D0", "delta", "u1_kms", "log10_Rb_GV", "delta_hi", "qC", "qN"]
            lo = np.array([0.1, 0.25, 0.0, 1.7, 0.10, 0.4, 0.01])
            hi = np.array([1.6, 0.85, 45.0, 3.0, 0.55, 1.3, 0.25])
            def unp(th):
                return dict(D0_1e28=10**th[0], delta1=th[1], R_ref_GV=10.0, H1_kpc=fixed_H, u1_kms=th[2],
                            D2_ratio=1.0, H2_kpc=fixed_H, u2_kms=th[2], R_break_GV=10**th[3], delta_hi=th[4],
                            gamma_inj=2.25, source_abund=make_src_abund(th[5], th[6]))
        else:
            pnames = ["log10_D0", "delta1", "u1_kms", "log10_u2_kms", "log10_D2_ratio", "qC", "qN"]
            lo = np.array([0.1, 0.30, 0.0, 1.7, -3.5, 0.4, 0.01])
            hi = np.array([1.6, 0.90, 45.0, 3.4, 0.5, 1.3, 0.25])
            def unp(th):
                return dict(D0_1e28=10**th[0], delta1=th[1], R_ref_GV=10.0, H1_kpc=fixed_H, u1_kms=th[2],
                            D2_ratio=10**th[4], H2_kpc=H2_kpc, u2_kms=10**th[3],
                            gamma_inj=2.25, source_abund=make_src_abund(th[5], th[6]))
        x0 = np.clip(th7, lo + 1e-5, hi - 1e-5)

    def rfn(th):
        r = solve_two_zone_1d(xs, Sigma_H_Msun_pc2=SIGMA_H_FERRIERE, T_grid=T_480, n_z_quad=32, **unp(th))
        p = model_observables(r, {k: ds[k] for k in keys})
        return _whitened_vec(p, ds, chol, keys)

    res = least_squares(rfn, x0, bounds=(lo, hi), method="trf", x_scale="jac",
                        diff_step=1e-3, max_nfev=90, ftol=1e-6, xtol=1e-6)
    r_full = solve_two_zone_1d(xs, Sigma_H_Msun_pc2=SIGMA_H_FERRIERE, T_grid=T_480, n_z_quad=32, **unp(res.x))
    p_all = model_observables(r_full, ds)
    chi2, per = eval_chi2(p_all, ds, cov_invs, keys)
    n_fit = sum(len(ds[k]["E"]) for k in keys)
    params = {n: float(v) for n, v in zip(pnames, res.x)}
    if fixed_H is not None:
        params["H_kpc" if mode == "S1" else "H1_kpc"] = float(fixed_H)
    return {
        "chi2_total": chi2, "n_fit": n_fit, "dof": n_fit - len(res.x),
        "params": params, "per_dataset": per,
        "H_or_H1": params["H_kpc" if mode == "S1" else "H1_kpc"],
        "theta_opt": res.x.tolist(),
    }


def build_shared_species_cov(ds, ef, keys4=("AMS_BeC", "AMS_BO", "AMS_CO", "AMS_NO")):
    """
    Build joint 266x266 covariance matrix for the four non-redundant AMS-02 ratios
    incorporating exact shared-species statistical covariances at identical rigidity bins:
      Cov(X/A, Y/A) = +(X/A)*(Y/A)*(sigma_stat(A)/A)^2   (shared denominator A)
      Cov(X/A, A/B) = -(X/A)*(A/B)*(sigma_stat(A)/A)^2   (shared A in denom & num)
    """
    relstat2 = {}
    for el in ("C", "O"):
        relstat2[el] = {
            round(float(e), 4): float((s / v) ** 2)
            for e, s, v in zip(ef[el]["E"], ef[el]["stat"], ef[el]["val"])
        }
    offsets, n_tot = {}, 0
    for k in keys4:
        offsets[k] = n_tot
        n_tot += len(ds[k]["E"])
    C = np.zeros((n_tot, n_tot))
    for k in keys4:
        o, n = offsets[k], len(ds[k]["E"])
        C[o:o + n, o:o + n] = np.diag(ds[k]["err_tot"] ** 2)

    pairs = [
        ("AMS_BO", "AMS_CO", "O", +1.0),
        ("AMS_BO", "AMS_NO", "O", +1.0),
        ("AMS_CO", "AMS_NO", "O", +1.0),
        ("AMS_BeC", "AMS_CO", "C", -1.0),
    ]
    max_corr = 0.0
    for k1, k2, el, sgn in pairs:
        d1, d2 = ds[k1], ds[k2]
        o1, o2 = offsets[k1], offsets[k2]
        for i, e1 in enumerate(d1["E"]):
            rkey = round(float(e1), 4)
            if rkey not in relstat2[el]:
                continue
            js = np.where(np.abs(d2["E"] - e1) < 1e-3)[0]
            if len(js) == 1:
                j = int(js[0])
                cov_ij = sgn * d1["val"][i] * d2["val"][j] * relstat2[el][rkey]
                C[o1 + i, o2 + j] = cov_ij
                C[o2 + j, o1 + i] = cov_ij
                max_corr = max(max_corr, abs(cov_ij) / (d1["err_tot"][i] * d2["err_tot"][j]))

    eigs = np.linalg.eigvalsh(C)
    C_inv = np.linalg.inv(C)
    chol_T = np.linalg.cholesky(C_inv).T
    return C_inv, chol_T, offsets, float(max_corr), float(eigs[0])


def fit_1d_shared_cov(xs, ds, chol_T, mode, H2_kpc=30.0, H_max_kpc=H_MAX_KPC, th0=None):
    keys4 = ("AMS_BeC", "AMS_BO", "AMS_CO", "AMS_NO")
    h_hi = min(H_max_kpc, H2_kpc - 0.5) if mode == "B" else H_max_kpc
    if mode == "S1":
        pnames = ["log10_D0", "delta", "H_kpc", "u1_kms", "log10_Rb_GV", "delta_hi", "qC", "qN"]
        lo = np.array([0.1, 0.25, 0.8, 0.0, 1.7, 0.10, 0.4, 0.01])
        hi = np.array([1.6, 0.85, h_hi, 45.0, 3.0, 0.55, 1.3, 0.25])
        def unp(th):
            return dict(D0_1e28=10**th[0], delta1=th[1], R_ref_GV=10.0, H1_kpc=th[2], u1_kms=th[3],
                        D2_ratio=1.0, H2_kpc=th[2], u2_kms=th[3], R_break_GV=10**th[4], delta_hi=th[5],
                        gamma_inj=2.25, source_abund=make_src_abund(th[6], th[7]))
    else:
        pnames = ["log10_D0", "delta1", "H1_kpc", "u1_kms", "log10_u2_kms", "log10_D2_ratio", "qC", "qN"]
        lo = np.array([0.1, 0.30, 0.8, 0.0, 1.7, -3.5, 0.4, 0.01])
        hi = np.array([1.6, 0.90, h_hi, 45.0, 3.4, 0.5, 1.3, 0.25])
        def unp(th):
            return dict(D0_1e28=10**th[0], delta1=th[1], R_ref_GV=10.0, H1_kpc=th[2], u1_kms=th[3],
                        D2_ratio=10**th[5], H2_kpc=H2_kpc, u2_kms=10**th[4],
                        gamma_inj=2.25, source_abund=make_src_abund(th[6], th[7]))

    d10 = ds["ALL_10Be9Be"]
    def rfn(th):
        r = solve_two_zone_1d(xs, Sigma_H_Msun_pc2=SIGMA_H_FERRIERE, T_grid=T_480, n_z_quad=32, **unp(th))
        p = model_observables(r, {k: ds[k] for k in FIT_KEYS})
        v4 = np.concatenate([p[k] - ds[k]["val"] for k in keys4])
        return np.concatenate([chol_T @ v4, (p["ALL_10Be9Be"] - d10["val"]) / d10["err_tot"]])

    res = least_squares(rfn, np.clip(th0, lo + 1e-5, hi - 1e-5), bounds=(lo, hi),
                        method="trf", x_scale="jac", diff_step=1e-3, max_nfev=90, ftol=1e-6, xtol=1e-6)
    return {"chi2_total": float(np.sum(res.fun ** 2)), "params": {n: float(v) for n, v in zip(pnames, res.x)}}


def fit_1d_rmin(xs, ds, mode, fixed_H, H2_val=None, keys=AMS_NR_KEYS, R_min=10.0):
    T_1d = np.geomspace(0.1, 5000.0, 240)
    if mode == "S1":
        lo = np.array([0.1, 0.25, 0.0, 1.7, 0.10, 0.4, 0.01])
        hi = np.array([1.6, 0.85, 45.0, 3.0, 0.55, 1.3, 0.25])
        x0 = [1.20, 0.70, 18.0, 2.05, 0.35, 0.80, 0.064]
        def unp(th):
            return dict(D0_1e28=10**th[0], delta1=th[1], R_ref_GV=10.0, H1_kpc=fixed_H, u1_kms=th[2],
                        D2_ratio=1.0, H2_kpc=fixed_H, u2_kms=th[2], R_break_GV=10**th[3], delta_hi=th[4],
                        gamma_inj=2.25, source_abund=make_src_abund(th[5], th[6]))
        pnames = ["log10_D0", "delta", "u1_kms", "log10_Rb_GV", "delta_hi", "qC", "qN"]
    else:
        lo = np.array([0.1, 0.30, 0.0, 1.7, -3.5, 0.4, 0.01])
        hi = np.array([1.6, 0.90, 45.0, 3.4, 0.5, 1.3, 0.25])
        x0 = [1.25, 0.85, 20.0, 2.47, -1.7, 0.80, 0.064]
        def unp(th):
            return dict(D0_1e28=10**th[0], delta1=th[1], R_ref_GV=10.0, H1_kpc=fixed_H, u1_kms=th[2],
                        D2_ratio=10**th[4], H2_kpc=H2_val, u2_kms=10**th[3],
                        gamma_inj=2.25, source_abund=make_src_abund(th[5], th[6]))
        pnames = ["log10_D0", "delta1", "u1_kms", "log10_u2_kms", "log10_D2_ratio", "qC", "qN"]

    def rfn(th):
        r = solve_two_zone_1d(xs, Sigma_H_Msun_pc2=SIGMA_H_FERRIERE, T_grid=T_1d, n_z_quad=32, **unp(th))
        p = model_observables(r, {k: ds[k] for k in keys})
        return np.concatenate([(p[k][ds[k]["E"] >= R_min] - ds[k]["val"][ds[k]["E"] >= R_min]) / ds[k]["err_tot"][ds[k]["E"] >= R_min] for k in keys])

    res = least_squares(rfn, np.clip(x0, lo + 1e-5, hi - 1e-5), bounds=(lo, hi),
                        method="trf", x_scale="jac", diff_step=1e-3, max_nfev=100, ftol=1e-6, xtol=1e-6)
    r = solve_two_zone_1d(xs, Sigma_H_Msun_pc2=SIGMA_H_FERRIERE, T_grid=T_480, n_z_quad=32, **unp(res.x))
    p = model_observables(r, {k: ds[k] for k in keys + ["ALL_10Be9Be"]})
    per = {k: float(np.sum(((p[k][ds[k]["E"] >= R_min] - ds[k]["val"][ds[k]["E"] >= R_min]) / ds[k]["err_tot"][ds[k]["E"] >= R_min]) ** 2)) for k in keys}
    return {"chi2": sum(per.values()), "per": per, "params": {n: float(v) for n, v in zip(pnames, res.x)}}


def main():
    t0 = time.time()
    fr = json.load(open(os.path.join(DATA_DIR, "fit_results.json")))
    ds = load_benchmark_datasets()
    ef = load_ams02_element_fluxes()
    xs = CrossSectionTable(f_He=0.10, inel_model="letaw")
    cov_283 = build_cov_inv(ds, FIT_KEYS, None)
    cov_416 = build_cov_inv(ds, LEGACY_REDUNDANT_KEYS, None)
    out = {}

    thS1 = fr["stage1_baseline_fits"]["S1_break"]["theta"]
    thB30 = fr["stage1_baseline_fits"]["B_eROSITA_H2_30"]["theta"]
    thB14 = fr["stage1_baseline_fits"]["B_eROSITA_H2_14"]["theta"]

    # 1. H2 invariance plateau scans (H1 <= min(25, H2 - 0.5)) on 283-pt AND 416-pt
    print("=== 1. H2-invariance scans (H1 <= min(25, H2 - 0.5), NE=480) ===")
    for tag, keys, cov in [("B_H2_invariance_scan_283", FIT_KEYS, cov_283),
                           ("B_H2_invariance_scan_416", LEGACY_REDUNDANT_KEYS, cov_416)]:
        scan = {}
        prev_th = thB14
        for H2 in [10.0, 14.0, 20.0, 25.0, 30.0, 40.0, 50.0, 100.0]:
            seed = thB30 if H2 >= 25.0 else prev_th
            m = fit_1d_fast(xs, ds, cov, "B", keys, seed, H2_kpc=H2, H_max_kpc=H_MAX_KPC)
            prev_th = m["theta_opt"]
            H1f = m["params"]["H1_kpc"]
            d2r = 10 ** m["params"]["log10_D2_ratio"]
            scan[f"H2_{int(H2)}"] = {
                "chi2": m["chi2_total"], "H1": H1f, "D2_ratio": d2r,
                "D2_ratio_over_L2": d2r / max(H2 - H1f, 1e-6),
                "u1": m["params"]["u1_kms"], "u2": 10 ** m["params"]["log10_u2_kms"],
                "D0": 10 ** m["params"]["log10_D0"], "delta1": m["params"]["delta1"],
                "per_10Be9Be": m["per_dataset"]["ALL_10Be9Be"]["chi2"],
            }
        out[tag] = scan
        print(f"  {tag}:", {k: (round(v["chi2"], 1), round(v["H1"], 2), round(v["D2_ratio_over_L2"], 5)) for k, v in scan.items()})

    # 2. Fixed-H1 (Model B, H2=H1+15) and Fixed-H (Model S1) scans on 283-pt primary set
    print("\n=== 2. Fixed-H1 / Fixed-H profile scans on 283-pt set (NE=480) ===")
    b_prof = {}
    for H1 in [3.0, 5.0, 8.0, 12.0, 15.0, 20.0, 22.0, 25.0]:
        m = fit_1d_fast(xs, ds, cov_283, "B", FIT_KEYS, thB30, H2_kpc=H1 + 15.0, fixed_H=H1)
        b_prof[f"H1_{int(H1)}"] = {"chi2": m["chi2_total"], "per": {k: v["chi2"] for k, v in m["per_dataset"].items()}, "params": m["params"]}
    out["B_H1_profile_H2_H1p15"] = b_prof
    print("  B H1 scan:", {k: round(v["chi2"], 1) for k, v in b_prof.items()})

    s1_prof = {}
    for H in [4.0, 5.0, 8.0, 12.0, 16.0, 20.0, 22.0, 25.0]:
        m = fit_1d_fast(xs, ds, cov_283, "S1", FIT_KEYS, thS1, fixed_H=H)
        s1_prof[f"H_{int(H)}"] = {"chi2": m["chi2_total"], "per": {k: v["chi2"] for k, v in m["per_dataset"].items()}, "params": m["params"]}
    out["S1_H_profile"] = s1_prof
    print("  S1 H scan:", {k: round(v["chi2"], 1) for k, v in s1_prof.items()})

    # 3. Non-redundant spanning-tree robustness, shared-species stat cov, and 416-pt reconciliation
    print("\n=== 3. Spanning trees, shared-species covariance & 416-pt reconciliation ===")
    rob = {}
    for tag, keys, ells in [
        ("NR_BC_BeB_283", NR_BC_BEB_KEYS, [None, 0.5, 1.0, 2.0]),
        ("NR_O_star_282", NR_O_STAR_KEYS, [None, 0.5, 1.0]),
        ("Legacy_redundant_416", LEGACY_REDUNDANT_KEYS, [None, 0.5, 1.0, 2.0]),
    ]:
        rob[tag] = {"n_pts": sum(len(ds[k]["E"]) for k in keys), "keys": keys}
        for ell in ells:
            cov = build_cov_inv(ds, keys, corr_len_dec=ell)
            ek = "diag" if ell is None else f"ell_{ell}_dec"
            row = {}
            specs = [
                ("S1_break",        "S1", thS1,  30.0, H_MAX_KPC),
                ("S1_break_H13p5",  "S1", thS1,  14.0, 13.5),
                ("B_eROSITA_H2_30", "B",  thB30, 30.0, H_MAX_KPC),
                ("B_eROSITA_H2_40", "B",  thB30, 40.0, H_MAX_KPC),
                ("B_eROSITA_H2_14", "B",  thB14, 14.0, H_MAX_KPC),
            ]
            for nm, md, sd, h2v, hmx in specs:
                if ell is not None and nm in ("S1_break_H13p5", "B_eROSITA_H2_40"):
                    continue
                m = fit_1d_fast(xs, ds, cov, md, keys, sd, H2_kpc=h2v, H_max_kpc=hmx)
                row[nm] = {"chi2_total": m["chi2_total"], "dof": m["dof"],
                           "H_or_H1": m["H_or_H1"], "params": m["params"]}
            rob[tag][ek] = row
            print(f"  {tag:20s} {ek:11s}: S1={row['S1_break']['chi2_total']:.1f} (H={row['S1_break']['H_or_H1']:.1f}), B30={row['B_eROSITA_H2_30']['chi2_total']:.1f} (H1={row['B_eROSITA_H2_30']['H_or_H1']:.1f}), B14={row['B_eROSITA_H2_14']['chi2_total']:.1f}")

    C_inv, chol_T, offsets, max_corr, min_eig = build_shared_species_cov(ds, ef)
    sh_s1 = fit_1d_shared_cov(xs, ds, chol_T, "S1", H_max_kpc=H_MAX_KPC, th0=thS1)
    sh_b30 = fit_1d_shared_cov(xs, ds, chol_T, "B", H2_kpc=30.0, H_max_kpc=H_MAX_KPC, th0=thB30)
    sh_b14 = fit_1d_shared_cov(xs, ds, chol_T, "B", H2_kpc=14.0, H_max_kpc=H_MAX_KPC, th0=thB14)
    rob["NR_2021_shared_species_stat_cov"] = {
        "max_abs_cross_ratio_stat_corr": max_corr, "min_eig": min_eig,
        "S1_break": sh_s1, "B_eROSITA_H2_30": sh_b30, "B_eROSITA_H2_14": sh_b14,
    }
    print(f"  Shared-species stat cov (max_corr={max_corr:.3f}): S1={sh_s1['chi2_total']:.2f}, B30={sh_b30['chi2_total']:.2f} (d={sh_b30['chi2_total']-sh_s1['chi2_total']:+.2f}), B14={sh_b14['chi2_total']:.2f}")
    out["non_redundant_and_covariance_checks"] = rob

    # 4. Fair R >= 10 GV comparison on non-redundant AMS-02 ratios (Be/C, B/O, C/O, N/O)
    print("\n=== 4. Fair R >= 10 GV (and 10-100 GV) on non-redundant AMS-02 ratios ===")
    lo_c = np.array([0.5, 0.25, 10.0, 2.0, 0.10, 0.4, 0.01])
    hi_c = np.array([1.6, 0.75, 28.0, 2.9, 0.55, 1.3, 0.25])
    def rfn_C10(th):
        r = solve_giant_halo_2d(xs, D0_1e28=10**th[0], delta=th[1], R_ref_GV=1.0, R_d_kpc=th[2],
                                R_H_kpc=250.0, z_H_kpc=250.0, NR=30, Nz=30,
                                gas_template="mcmillan", cgm_mode="maller_bullock",
                                R_break_GV=10**th[3], delta_hi=th[4], gamma_inj=2.25,
                                source_abund=make_src_abund(th[5], th[6]), T_grid=np.geomspace(0.1, 5000.0, 42))
        p = model_observables(r, {k: ds[k] for k in AMS_NR_KEYS})
        return np.concatenate([(p[k][ds[k]["E"] >= 10.0] - ds[k]["val"][ds[k]["E"] >= 10.0]) / ds[k]["err_tot"][ds[k]["E"] >= 10.0] for k in AMS_NR_KEYS])
    res_C10 = least_squares(rfn_C10, [1.05, 0.46, 18.0, 2.45, 0.25, 0.80, 0.065], bounds=(lo_c, hi_c),
                            method="trf", x_scale="jac", diff_step=0.015, max_nfev=45, ftol=1e-4, xtol=1e-3)
    r_C10 = solve_giant_halo_2d(xs, D0_1e28=10**res_C10.x[0], delta=res_C10.x[1], R_ref_GV=1.0, R_d_kpc=res_C10.x[2],
                                R_H_kpc=250.0, z_H_kpc=250.0, NR=38, Nz=38, gas_template="mcmillan",
                                cgm_mode="maller_bullock", R_break_GV=10**res_C10.x[3], delta_hi=res_C10.x[4],
                                gamma_inj=2.25, source_abund=make_src_abund(res_C10.x[5], res_C10.x[6]),
                                T_grid=np.geomspace(0.015, 5000.0, 58))
    p_C10 = model_observables(r_C10, {k: ds[k] for k in FIT_KEYS})
    n_ge10 = sum(int(np.sum(ds[k]["E"] >= 10.0)) for k in AMS_NR_KEYS)
    n_10_100 = sum(int(np.sum((ds[k]["E"] >= 10.0) & (ds[k]["E"] <= 100.0))) for k in AMS_NR_KEYS)
    chi_C10_ge10 = sum(float(np.sum(((p_C10[k][ds[k]["E"] >= 10.0] - ds[k]["val"][ds[k]["E"] >= 10.0]) / ds[k]["err_tot"][ds[k]["E"] >= 10.0]) ** 2)) for k in AMS_NR_KEYS)
    chi_C10_10_100 = sum(float(np.sum(((p_C10[k][(ds[k]["E"] >= 10.0) & (ds[k]["E"] <= 100.0)] - ds[k]["val"][(ds[k]["E"] >= 10.0) & (ds[k]["E"] <= 100.0)]) / ds[k]["err_tot"][(ds[k]["E"] >= 10.0) & (ds[k]["E"] <= 100.0)]) ** 2)) for k in AMS_NR_KEYS)
    chi_C10_10Be = float(np.sum(((p_C10["ALL_10Be9Be"] - ds["ALL_10Be9Be"]["val"]) / ds["ALL_10Be9Be"]["err_tot"]) ** 2))
    s1_ge10 = fit_1d_rmin(xs, ds, "S1", fixed_H=fr["stage1_baseline_fits"]["S1_break"]["params"]["H_kpc"], keys=AMS_NR_KEYS, R_min=10.0)
    b30_ge10 = fit_1d_rmin(xs, ds, "B", fixed_H=fr["stage1_baseline_fits"]["B_eROSITA_H2_30"]["params"]["H1_kpc"], H2_val=30.0, keys=AMS_NR_KEYS, R_min=10.0)
    out["R_ge_10GV_comparison"] = {
        "keys": AMS_NR_KEYS, "n_pts_ge10": n_ge10, "n_pts_10_100": n_10_100,
        "C_McM_CGM_br": {"chi2_ge10": chi_C10_ge10, "chi2_10_100": chi_C10_10_100, "eval_10Be9Be": chi_C10_10Be, "params": res_C10.x.tolist()},
        "S1_break": {"chi2_ge10": s1_ge10["chi2"], "per": s1_ge10["per"]},
        "B_eROSITA_H2_30": {"chi2_ge10": b30_ge10["chi2"], "per": b30_ge10["per"]},
    }
    print(f"  R>=10 GV ({n_ge10} pts): C_br={chi_C10_ge10:.1f} (10-100: {chi_C10_10_100:.1f}/{n_10_100}; 10Be eval: {chi_C10_10Be:.1f}), S1={s1_ge10['chi2']:.1f}, B30={b30_ge10['chi2']:.1f}")

    # 5. Cross-code 1D-analytic vs 1D-profile WITH beta(R) + analytic 10Be Gaussian-vs-delta factor
    H = 5.0; D0 = 6.6; dl = 0.55
    r1 = solve_two_zone_1d(xs, D0_1e28=D0, delta1=dl, R_ref_GV=10.0, H1_kpc=H, u1_kms=0.0,
                           D2_ratio=1.0, H2_kpc=H, u2_kms=0.0, gamma_inj=2.25, Sigma_H_Msun_pc2=SIGMA_H_FERRIERE,
                           include_losses=False, T_grid=np.geomspace(0.015, 5000.0, 120))
    s_u = np.linspace(0.0, 1.0, 120)
    z_kpc = H * (0.04 * s_u + 0.96 * s_u**1.8)
    R_prof = np.geomspace(0.2, 5e4, 100)
    beta_prof = R_prof / np.sqrt(R_prof**2 + (2.0 * 0.931494) ** 2)
    D_prof = np.tile(D0 * 1e28 * beta_prof * ((R_prof / 10.0) ** dl) * ad.CMS2_TO_KPC2_MYR, (len(z_kpc), 1))
    rA = solve_nuclei_on_1d_profile(xs, z_kpc, R_prof, D_prof, np.zeros_like(z_kpc),
                                    gamma_inj=2.25, Sigma_H_Msun_pc2=SIGMA_H_FERRIERE,
                                    include_losses=False, include_advection=False,
                                    T_grid=np.geomspace(0.015, 5000.0, 120))
    p1 = model_observables(r1, ds)
    pA = model_observables(rA, ds)
    out["cross_code_1d_vs_1dprofile_with_beta"] = {
        k: {"max_rel": float(np.max(np.abs(p1[k] - pA[k]) / p1[k])), "med_rel": float(np.median(np.abs(p1[k] - pA[k]) / p1[k]))}
        for k in ["AMS_BC", "AMS_BeB", "AMS_BeC", "AMS_BO", "ALL_10Be9Be"]
    }
    # 5b. Cross-code 1D-analytic vs conservative FV+BDF2 1D-profile WITH u1 = 20 km/s advection + full losses
    r1_adv = solve_two_zone_1d(xs, D0_1e28=D0, delta1=dl, R_ref_GV=10.0, H1_kpc=H, u1_kms=20.0,
                               D2_ratio=1.0, H2_kpc=H, u2_kms=20.0, gamma_inj=2.25, Sigma_H_Msun_pc2=SIGMA_H_FERRIERE,
                               include_losses=True, T_grid=np.geomspace(0.015, 5000.0, 480))
    p1_adv = model_observables(r1_adv, ds)
    adv_cc = {}
    for hd_test in (0.02, 0.10):
        vA_test = (20.0 * ad.KMS_TO_KPC_MYR) * np.tanh(z_kpc / hd_test)
        rA_adv = solve_nuclei_on_1d_profile(xs, z_kpc, R_prof, D_prof, vA_test,
                                            gamma_inj=2.25, Sigma_H_Msun_pc2=SIGMA_H_FERRIERE,
                                            include_losses=True, include_advection=True,
                                            T_grid=np.geomspace(0.015, 5000.0, 240), R_d_kpc=None, h_d_kpc=hd_test)
        pA_adv = model_observables(rA_adv, ds)
        adv_cc[f"h_d_{hd_test:.2f}"] = {
            k: {"max_rel": float(np.max(np.abs(p1_adv[k] - pA_adv[k]) / p1_adv[k])), "med_rel": float(np.median(np.abs(p1_adv[k] - pA_adv[k]) / p1_adv[k]))}
            for k in ["AMS_BC", "AMS_BeB", "AMS_BeC", "AMS_BO", "ALL_10Be9Be"]
        }
    out["cross_code_1d_vs_1dprofile_adv20_losses"] = adv_cc
    T0 = 0.103; bet0, gam0 = beta_gamma_from_T(T0)
    R10 = float(R_from_T(T0, 4, 10))
    D10 = 6.6e28 * bet0 * (R10 / 10.0) ** 0.55 * ad.CMS2_TO_KPC2_MYR
    L_dec = math.sqrt(D10 * gam0 * ad.TAU_10BE_MYR)
    hd = 0.10
    out["cross_code_10Be_hd_factor"] = {
        "T_GeVn": T0, "L_dec_kpc": L_dec, "h_d_kpc": hd,
        "analytic_gauss_over_delta": float(math.exp(hd**2 / (2 * L_dec**2)) * erfc(hd / (math.sqrt(2) * L_dec))),
    }

    # 6. Schroer Appendix Eqs. (13-15) vs main-text Eq. (2) at u1=9 km/s, gamma_H=2.7
    u1k = 9.0 * ad.KMS_TO_KPC_MYR; u2k = 360.0 * ad.KMS_TO_KPC_MYR; H1, H2, gH = 5.0, 14.0, 2.7
    eq2_full = []
    for R_GV in [10.0, 100.0, 300.0, 1000.0, 10000.0]:
        D1_r = 6.6e28 * (R_GV / 10.0) ** 0.7 * ad.CMS2_TO_KPC2_MYR
        D2_r = 6.48e29 * (R_GV / 10000.0) ** 0.7 * ad.CMS2_TO_KPC2_MYR
        f0_ex = float(np.real(ad.f0_two_zone(0, D1_r, u1k, H1, D2_r, u2k, H2, gamma_H=gH)))
        u2_eff = u1k + (2.0 + gH) / 3.0 * (u2k - u1k)
        Pe2 = u2k * (H2 - H1) / D2_r
        pe_term = (D2_r / (H2 - H1)) * (Pe2 / (math.exp(Pe2) - 1.0)) if Pe2 < 50 else 0.0
        chi_eq2_lit = (H1 / (2 * D1_r)) * (1.0 + (D1_r / H1) / (u2k + D2_r / (H2 - H1)))
        chi_pe_lit = (H1 / (2 * D1_r)) * (1.0 + (D1_r / H1) / (u2k / (1.0 - math.exp(-Pe2))))
        chi_eq2_eff = (H1 / (2 * D1_r)) * (1.0 + (D1_r / H1) / (u2_eff + D2_r / (H2 - H1)))
        chi_pe_eff = (H1 / (2 * D1_r)) * (1.0 + (D1_r / H1) / (u2_eff + pe_term))
        eq2_full.append({
            "R_GV": R_GV, "Pe2": Pe2, "f0_exact": f0_ex,
            "eq2_literal_u2": chi_eq2_lit, "rel_err_eq2_literal_u2": (chi_eq2_lit - f0_ex) / f0_ex,
            "pe_literal_u2": chi_pe_lit, "rel_err_pe_literal_u2": (chi_pe_lit - f0_ex) / f0_ex,
            "eq2_ueff": chi_eq2_eff, "rel_err_eq2_ueff": (chi_eq2_eff - f0_ex) / f0_ex,
            "pe_ueff": chi_pe_eff, "rel_err_pe_ueff": (chi_pe_eff - f0_ex) / f0_ex,
        })
    out["schroer_eq2_u1_9_gH_2p7"] = eq2_full

    # 7. Residual snapshots (NE=480)
    def eval_resids(res):
        p = model_observables(res, {k: ds[k] for k in ["AMS_BeC", "AMS_BO", "AMS_BC", "AMS_BeB", "ALL_10Be9Be"]})
        sn = {}
        for k, targets in [("AMS_BeC", [2.0, 10.0, 100.0, 300.0, 1000.0, 2070.0]),
                           ("AMS_BO",  [2.3, 10.0, 100.0, 300.0, 1000.0, 2070.0]),
                           ("AMS_BC",  [2.0, 10.0, 100.0, 300.0, 1000.0, 2070.0]),
                           ("AMS_BeB", [2.3, 10.0, 100.0, 300.0, 1000.0, 2070.0]),
                           ("ALL_10Be9Be", [0.08, 0.13, 0.34, 0.52, 0.74, 1.52])]:
            d = ds[k]
            sn[k] = [{"E": float(d["E"][i]), "obs": float(d["val"][i]), "mod": float(p[k][i]),
                      "mod_over_obs": float(p[k][i] / d["val"][i]),
                      "pull": float((p[k][i] - d["val"][i]) / d["err_tot"][i])}
                     for i in [int(np.argmin(np.abs(d["E"] - t))) for t in targets]]
        return sn
    m_snap = {}
    s1p = fr["stage1_baseline_fits"]["S1_break"]["params"]
    m_snap["S1_break"] = eval_resids(solve_two_zone_1d(xs, D0_1e28=10**s1p["log10_D0"], delta1=s1p["delta"], H1_kpc=s1p["H_kpc"], u1_kms=s1p["u1_kms"], D2_ratio=1.0, H2_kpc=s1p["H_kpc"], u2_kms=s1p["u1_kms"], R_break_GV=10**s1p["log10_Rb_GV"], delta_hi=s1p["delta_hi"], Sigma_H_Msun_pc2=SIGMA_H_FERRIERE, source_abund=make_src_abund(s1p["qC"], s1p["qN"]), T_grid=T_480, n_z_quad=32))
    for nm, H2v in [("B_eROSITA_H2_30", 30.0), ("B_eROSITA_H2_14", 14.0)]:
        bp = fr["stage1_baseline_fits"][nm]["params"]
        m_snap[nm] = eval_resids(solve_two_zone_1d(xs, D0_1e28=10**bp["log10_D0"], delta1=bp["delta1"], H1_kpc=bp["H1_kpc"], u1_kms=bp["u1_kms"], D2_ratio=10**bp["log10_D2_ratio"], H2_kpc=H2v, u2_kms=10**bp["log10_u2_kms"], Sigma_H_Msun_pc2=SIGMA_H_FERRIERE, source_abund=make_src_abund(bp["qC"], bp["qN"]), T_grid=T_480, n_z_quad=32))
    out["residual_snapshots"] = m_snap

    out["runtime_s"] = time.time() - t0
    with open(os.path.join(DATA_DIR, "extra_diagnostics.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"DONE extra_diagnostics in {out['runtime_s']:.1f} s -> data/extra_diagnostics.json")


if __name__ == "__main__":
    main()

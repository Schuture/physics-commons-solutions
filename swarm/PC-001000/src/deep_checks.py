#!/usr/bin/env python3
"""
Extended robustness checks for PC-001000 (all on the non-redundant 283-pt set):
  1. Full correlated-covariance refit of Model A (A_selfgen) at ell = 0.5, 1.0, 2.0 dec
     (eliminating the diagonal-optimum evaluation asymmetry in Stage 2).
  2. Wider matched halo-extent bound check (H, H1 <= 40 kpc at H2 = 50 kpc) under
     correlated systematic errors (ell = 0.5, 1.0, 2.0 dec) to verify that the
     S1_break vs B_eROSITA tie is not an artifact of hitting H, H1 = 25 kpc.
  3. Joint 2D (energy correlation ell x shared-species C/O correlation) 266x266
     covariance test on NR_2021 combining intra-ratio exponential systematic
     correlation (ell = 0.5, 1.0 dec), exact shared-C/O statistical covariance,
     and shared-C/O systematic correlation rho_shared in {0.0, 0.3, 0.5}.
  4. Exact rank-2 Woodbury 10Be/9Be forecast marginalization over BOTH an
     energy-independent normalization nuisance (sigma_XS = 10%) AND an
     energy-dependent XS slope nuisance (sigma_slope = 0.03, 0.05 in ln(E/2 GeV/n)),
     plus 10Be/9Be forecast comparing the XS-profiled H ~ 12 kpc optima
     (S1_break_XS vs B_eROSITA_H2_30_XS).

Supports --part {all, a_corr, 1d_deep, merge}. Outputs data/deep_checks.json.
"""
import argparse
import json
import math
import os
import time
import numpy as np
from scipy.optimize import least_squares

from cr_data import (
    DATA_DIR, CrossSectionTable, load_benchmark_datasets, load_ams02_element_fluxes,
    ISOTOPES, ISO_IDX, solar_modulate,
)
from transport_solvers import (
    solve_two_zone_1d, solve_selfgen_profile, solve_nuclei_on_1d_profile,
    solve_giant_halo_2d, model_observables,
)
from run_fits import (
    FIT_KEYS, TRANSPORT_KEYS, DERIVED_KEYS, OOS_KEYS, SIGMA_H_FERRIERE,
    build_cov_inv, eval_chi2, _ensure_chol, _whitened_vec,
    make_src_abund, H_MAX_KPC,
)
from extra_diagnostics import fit_1d_fast, T_480


def build_joint_2d_cov(ds, ef, ell_dec=0.5, rho_syst_shared=0.0):
    """
    Build joint 266x266 covariance matrix for NR_2021 = [AMS_BeC, AMS_BO, AMS_CO, AMS_NO]
    combining:
      - Intra-ratio stat^2 + syst_i * syst_j * exp(-|log10(E_i/E_j)| / ell_dec)
      - Cross-ratio shared-species (O and C) statistical covariance at matching bins
      - Cross-ratio shared-species (O and C) systematic covariance scaled by rho_syst_shared
        times exp(-|log10(E_i/E_j)| / ell_dec)
    """
    keys4 = ("AMS_BeC", "AMS_BO", "AMS_CO", "AMS_NO")
    relstat2 = {
        el: {round(float(e), 4): float((s / v) ** 2) for e, s, v in zip(ef[el]["E"], ef[el]["stat"], ef[el]["val"])}
        for el in ("C", "O")
    }
    offsets, n_tot = {}, 0
    for k in keys4:
        offsets[k] = n_tot
        n_tot += len(ds[k]["E"])
    C = np.zeros((n_tot, n_tot))
    # Intra-ratio blocks
    for k in keys4:
        d = ds[k]
        o, n = offsets[k], len(d["E"])
        logE = np.log10(d["E"])
        dist = np.abs(logE[:, None] - logE[None, :])
        C[o:o + n, o:o + n] = np.diag(d["stat"] ** 2) + np.outer(d["syst"], d["syst"]) * np.exp(-dist / ell_dec)

    # Cross-ratio shared-species blocks
    pairs = [
        ("AMS_BO", "AMS_CO", "O", +1.0),
        ("AMS_BO", "AMS_NO", "O", +1.0),
        ("AMS_CO", "AMS_NO", "O", +1.0),
        ("AMS_BeC", "AMS_CO", "C", -1.0),
    ]
    for k1, k2, el, sgn in pairs:
        d1, d2 = ds[k1], ds[k2]
        o1, o2 = offsets[k1], offsets[k2]
        logE1, logE2 = np.log10(d1["E"]), np.log10(d2["E"])
        if rho_syst_shared > 0.0:
            dist12 = np.abs(logE1[:, None] - logE2[None, :])
            blk = sgn * rho_syst_shared * np.outer(d1["syst"], d2["syst"]) * np.exp(-dist12 / ell_dec)
            C[o1:o1 + len(d1["E"]), o2:o2 + len(d2["E"])] += blk
            C[o2:o2 + len(d2["E"]), o1:o1 + len(d1["E"])] += blk.T
        for i, e1 in enumerate(d1["E"]):
            rkey = round(float(e1), 4)
            if rkey not in relstat2[el]:
                continue
            js = np.where(np.abs(d2["E"] - e1) < 1e-3)[0]
            if len(js) == 1:
                j = int(js[0])
                cov_ij = sgn * d1["val"][i] * d2["val"][j] * relstat2[el][rkey]
                C[o1 + i, o2 + j] += cov_ij
                C[o2 + j, o1 + i] += cov_ij

    eigs = np.linalg.eigvalsh(C)
    assert eigs[0] > 0.0, f"Joint 2D cov not SPD: min_eig={eigs[0]}"
    C_inv = np.linalg.inv(C)
    chol_T = np.linalg.cholesky(C_inv).T
    return C_inv, chol_T, float(eigs[0])


def fit_1d_joint2d(xs, ds, chol_4, chol_10, mode, H2_kpc=30.0, H_max_kpc=H_MAX_KPC, th0=None):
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
        r10 = chol_10 @ (p["ALL_10Be9Be"] - d10["val"])
        return np.concatenate([chol_4 @ v4, r10])

    res = least_squares(rfn, np.clip(th0, lo + 1e-5, hi - 1e-5), bounds=(lo, hi),
                        method="trf", x_scale="jac", diff_step=1e-3, max_nfev=90, ftol=1e-6, xtol=1e-6)
    return {
        "chi2_total": float(np.sum(res.fun ** 2)),
        "H_or_H1": float(res.x[2]),
        "params": {n: float(v) for n, v in zip(pnames, res.x)},
    }


def run_a_corr(xs, ds, fr):
    t0 = time.time()
    print("=== 1. Full correlated-covariance refit of converged Model A (ell = 0.5, 1.0, 2.0 dec) ===")
    thA0 = fr["stage1_baseline_fits"]["A_selfgen"]["theta"]
    bnds = [(0.5, 8.0), (0.3, 5.0), (-5.5, -1.5), (0.005, 0.35), (5.0, 300.0), (0.4, 1.3), (0.01, 0.25)]
    pnames = ["B0_uG", "z_gas_kpc", "log10_xi_W", "eps_CR", "vA_max_kms", "qC", "qN"]
    lo_b = np.array([b[0] for b in bnds])
    hi_b = np.array([b[1] for b in bnds])
    T_opt = np.geomspace(0.015, 5000.0, 180)
    T_prod = np.geomspace(0.015, 5000.0, 240)

    def eval_A(theta, Nz=64, Nk=84, H_box=50.0, max_iter=100, tol=1e-5, T_grid=T_opt):
        B0, zg, lxi, eps, vAm, qC, qN = theta
        sg = solve_selfgen_profile(
            B0_uG=B0, n0_cm3=0.02, z_gas_kpc=zg, vA_max_kms=vAm,
            l0_pc=10.0, xi_W=10**lxi, eps_CR=eps, alpha_inj=4.2,
            H_box_kpc=H_box, Nz=Nz, Nk=Nk, max_iter=max_iter, tol=tol, R_d_kpc=10.0,
        )
        res = solve_nuclei_on_1d_profile(
            xs, sg["z_kpc"], sg["R_GV"], sg["D_kpc2_Myr"], sg["vA_kpc_Myr"],
            Sigma_H_Msun_pc2=SIGMA_H_FERRIERE, source_abund=make_src_abund(qC, qN),
            T_grid=T_grid, R_d_kpc=sg["R_d_kpc"],
        )
        return sg, res

    out = {}
    for ell in [0.5, 1.0, 2.0]:
        cov_c = build_cov_inv(ds, FIT_KEYS, corr_len_dec=ell)
        chol_c = _ensure_chol(cov_c)
        def rfn_opt(theta):
            _, res = eval_A(theta, Nz=64, Nk=84, H_box=50.0, max_iter=90, tol=1e-5, T_grid=T_opt)
            preds = model_observables(res, {k: ds[k] for k in FIT_KEYS})
            return _whitened_vec(preds, ds, chol_c, FIT_KEYS)
        r = least_squares(rfn_opt, np.clip(thA0, lo_b + 1e-4, hi_b - 1e-4), bounds=(lo_b, hi_b),
                          method="trf", x_scale="jac", diff_step=6e-3, max_nfev=35, ftol=1e-5, xtol=1e-4)
        bx = np.clip(r.x, lo_b, hi_b)
        def rfn_pol(theta):
            _, res = eval_A(theta, Nz=72, Nk=96, H_box=70.0, max_iter=120, tol=1e-6, T_grid=T_prod)
            preds = model_observables(res, {k: ds[k] for k in FIT_KEYS})
            return _whitened_vec(preds, ds, chol_c, FIT_KEYS)
        rp = least_squares(rfn_pol, np.clip(bx, lo_b + 1e-5, hi_b - 1e-5), bounds=(lo_b, hi_b),
                           method="trf", x_scale="jac", diff_step=4e-3, max_nfev=15, ftol=1e-5, xtol=1e-4)
        bx = np.clip(rp.x, lo_b, hi_b)
        sg_f, res_f = eval_A(bx, Nz=72, Nk=96, H_box=70.0, max_iter=120, tol=1e-6, T_grid=T_prod)
        preds_f = model_observables(res_f, ds)
        ct, pt = eval_chi2(preds_f, ds, cov_c, FIT_KEYS)
        T_r, I0_r = res_f["T"], res_f["I0"]
        def iso_E(k, e):
            _, _, Z, A, _, _, _ = ISOTOPES[ISO_IDX[k]]
            Jm = solar_modulate(T_r, I0_r[k], Z, A, 600.0)
            return float(np.exp(np.interp(np.log(e), np.log(T_r), np.log(np.maximum(Jm, 1e-300)))))
        r05 = iso_E("10Be", 0.5) / iso_E("9Be", 0.5)
        r10 = iso_E("10Be", 10.0) / iso_E("9Be", 10.0)
        out[f"ell_{ell}_dec"] = {
            "chi2_total": ct, "AIC": ct + 14.0,
            "params": {n: float(v) for n, v in zip(pnames, bx)},
            "per_BeC": pt["AMS_BeC"]["chi2"], "per_BO": pt["AMS_BO"]["chi2"],
            "per_10Be9Be": pt["ALL_10Be9Be"]["chi2"],
            "r_10_over_0p5": r10 / r05,
            "wave_iters": sg_f["n_iter"], "wave_rel_chg": sg_f["final_rel_chg"],
        }
        print(f"  A_selfgen refit ell={ell}: chi2={ct:.1f} (AIC={ct+14:.1f}, eval was {fr['stage2_correlated_cov'][f'ell_{ell}_dec']['A_selfgen_eval']['chi2_total']:.1f}, r={r10/r05:.3f})")
    return {"A_selfgen_correlated_refits": out, "runtime_a_s": time.time() - t0}


def run_1d_deep(xs, ds, ef, fr):
    t0 = time.time()
    out = {}
    thS1 = fr["stage1_baseline_fits"]["S1_break"]["theta"]
    thB30 = fr["stage1_baseline_fits"]["B_eROSITA_H2_30"]["theta"]
    thB14 = fr["stage1_baseline_fits"]["B_eROSITA_H2_14"]["theta"]

    # 2. Wider matched halo bound H, H1 <= 40 kpc (H2 = 50 kpc) under correlated systematics
    print("=== 2. Wider matched halo bound (H, H1 <= 40 kpc, H2=50) under correlated errors ===")
    wide = {}
    for ell in [0.5, 1.0, 2.0]:
        cov_c = build_cov_inv(ds, FIT_KEYS, corr_len_dec=ell)
        mS = fit_1d_fast(xs, ds, cov_c, "S1", FIT_KEYS, thS1, H_max_kpc=40.0)
        mB = fit_1d_fast(xs, ds, cov_c, "B", FIT_KEYS, thB30, H2_kpc=50.0, H_max_kpc=40.0)
        wide[f"ell_{ell}_dec"] = {
            "S1_break_H40": {"chi2_total": mS["chi2_total"], "H_kpc": mS["H_or_H1"], "params": mS["params"]},
            "B_eROSITA_H2_50_H1_40": {"chi2_total": mB["chi2_total"], "H1_kpc": mB["H_or_H1"], "params": mB["params"]},
            "delta_B_minus_S1": mB["chi2_total"] - mS["chi2_total"],
        }
        print(f"  ell={ell}: S1(H<=40)={mS['chi2_total']:.1f} (H={mS['H_or_H1']:.1f}), B(H2=50,H1<=40)={mB['chi2_total']:.1f} (H1={mB['H_or_H1']:.1f}), d={mB['chi2_total']-mS['chi2_total']:+.1f}")
    out["wider_bound_H40_correlated"] = wide

    # 3. Joint 2D (energy ell x shared-species C/O) covariance on NR_2021
    print("\n=== 3. Joint 2D (energy ell x shared-species C/O) covariance on NR_2021 ===")
    j2d = {}
    for ell in [0.5, 1.0]:
        cov10_inv = build_cov_inv(ds, ["ALL_10Be9Be"], corr_len_dec=ell)["ALL_10Be9Be"][1]
        chol_10 = np.linalg.cholesky(cov10_inv).T
        for rho in [0.0, 0.3, 0.5]:
            _, chol_4, min_eig = build_joint_2d_cov(ds, ef, ell_dec=ell, rho_syst_shared=rho)
            mS = fit_1d_joint2d(xs, ds, chol_4, chol_10, "S1", H_max_kpc=H_MAX_KPC, th0=thS1)
            mB30 = fit_1d_joint2d(xs, ds, chol_4, chol_10, "B", H2_kpc=30.0, H_max_kpc=H_MAX_KPC, th0=thB30)
            mB14 = fit_1d_joint2d(xs, ds, chol_4, chol_10, "B", H2_kpc=14.0, H_max_kpc=H_MAX_KPC, th0=thB14)
            key = f"ell_{ell}_rho_{rho}"
            j2d[key] = {
                "min_eig": min_eig,
                "S1_break": mS, "B_eROSITA_H2_30": mB30, "B_eROSITA_H2_14": mB14,
                "delta_B30_minus_S1": mB30["chi2_total"] - mS["chi2_total"],
            }
            print(f"  {key:15s}: S1={mS['chi2_total']:.1f}, B30={mB30['chi2_total']:.1f} (d={mB30['chi2_total']-mS['chi2_total']:+.1f}), B14={mB14['chi2_total']:.1f}")
    out["joint_2d_energy_species_cov"] = j2d

    # 4. Exact rank-2 Woodbury 10Be/9Be forecast with energy-dependent XS slope nuisance
    #    PLUS XS-profiled H ~ 12 kpc optima forecast (S1_break_XS vs B_eROSITA_H2_30_XS)
    print("\n=== 4. Rank-2 Woodbury slope-nuisance & XS-profiled 10Be/9Be forecasts ===")
    cv = np.load(os.path.join(DATA_DIR, "model_curves.npz"))
    Eg = cv["E_grid"]
    surveys = {
        "HELIX_5pct": (np.geomspace(0.2, 3.0, 8), 0.05),
        "HELIX_3pct": (np.geomspace(0.2, 3.0, 8), 0.03),
        "AMS02_5pct": (np.geomspace(0.4, 12.0, 12), 0.05),
        "AMS02_3pct": (np.geomspace(0.4, 12.0, 12), 0.03),
        "AMS02_1.5pct": (np.geomspace(0.4, 12.0, 12), 0.015),
        "NextGen_50GeVn_3pct": (np.geomspace(0.4, 50.0, 15), 0.03),
    }

    def woodbury_rank2(r1, r2, Es, rel_err, sig_norm=0.10, sig_slope=0.0):
        # Cov = diag(rel_err^2) + sig_norm^2 * 1 1^T + sig_slope^2 * x x^T, x = ln(E / 2.0)
        d = np.log(r2 / r1)
        x = np.log(Es / 2.0)
        C = np.diag(np.full(len(Es), rel_err ** 2)) + (sig_norm ** 2) * np.ones((len(Es), len(Es)))
        if sig_slope > 0.0:
            C = C + (sig_slope ** 2) * np.outer(x, x)
        return float(d @ np.linalg.solve(C, d))

    slope_tab = {}
    pairs = [
        ("B_eROSITA_H2_30", "S1_break"),
        ("B_eROSITA_H2_30", "C_McM_CGM_br"),
        ("B_eROSITA_H2_30", "A_selfgen"),
        ("A_selfgen", "C_McM_CGM_br"),
        ("S1_break", "C_McM_CGM_br"),
    ]
    for m1, m2 in pairs:
        pk = f"{m1}_vs_{m2}"
        slope_tab[pk] = {}
        for sn, (Es, re) in surveys.items():
            r1 = np.interp(Es, Eg, cv[f"{m1}__10Be9Be_TOA"])
            r2 = np.interp(Es, Eg, cv[f"{m2}__10Be9Be_TOA"])
            slope_tab[pk][sn] = {
                "slope_0.00": woodbury_rank2(r1, r2, Es, re, 0.10, 0.00),
                "slope_0.03": woodbury_rank2(r1, r2, Es, re, 0.10, 0.03),
                "slope_0.05": woodbury_rank2(r1, r2, Es, re, 0.10, 0.05),
            }
        print(f"  {pk:32s} AMS02_3%: slope0={slope_tab[pk]['AMS02_3pct']['slope_0.00']:.1f}, slope3%={slope_tab[pk]['AMS02_3pct']['slope_0.03']:.1f}, slope5%={slope_tab[pk]['AMS02_3pct']['slope_0.05']:.1f} | 50GeV_3%: {slope_tab[pk]['NextGen_50GeVn_3pct']['slope_0.00']:.1f} / {slope_tab[pk]['NextGen_50GeVn_3pct']['slope_0.03']:.1f} / {slope_tab[pk]['NextGen_50GeVn_3pct']['slope_0.05']:.1f}")
    out["forecast_rank2_slope_nuisance"] = slope_tab

    # Also compute exact 10Be/9Be curve for XS-profiled S1_break (H=11.91) vs B_eROSITA_H2_30 (H1=12.50)
    # Re-solve the 2 XS-profiled models cleanly (only takes 1s!)
    cov_diag = build_cov_inv(ds, FIT_KEYS, None)
    from run_fits import profile_xs_nuisances
    # Reconstruct exact XS-profiled 10Be/9Be curves via profile_xs_nuisances-equivalent fast polish
    priors = np.array([0.10, 0.03, 0.10, 0.15, 0.15])
    centers = np.array([1.0, 0.0, 1.0, 1.0, 1.0])
    chol_d = _ensure_chol(cov_diag)
    xs_prof_curves = {}
    for nm, mode, h2v in [("S1_break", "S1", 30.0), ("B_eROSITA_H2_30", "B", 30.0)]:
        sp = fr["stage3_nuisance_tests"][f"{nm}_profile_XS"]
        nu = sp["nuisances_opt"]
        xsk = dict(frag_scale=nu["frag_scale"], frag_delta=nu["frag_delta"], be_scale=nu["be_scale"],
                   be10_scale=nu["be10_scale"], be9_scale=nu["be9_scale"])
        # Quick 8-param transport polish at fixed nu_opt (exact match to profile optimum!)
        th0 = fr["stage1_baseline_fits"][nm]["theta"]
        th0_s = list(th0)
        th0_s[0] = math.log10(sp["D0_1e28_shifted"]); th0_s[1] = sp["delta_shifted"]
        th0_s[2] = sp["H_kpc_shifted"]; th0_s[3] = sp["u1_kms_shifted"]; th0_s[4] = math.log10(sp["u2_or_Rb_shifted"])
        lo = np.array([0.1, 0.25 if mode == "S1" else 0.30, 0.8, 0.0, 1.7, 0.05 if mode == "S1" else -3.5, 0.4, 0.01])
        hi = np.array([1.6, 0.85 if mode == "S1" else 0.90, 25.0, 50.0, 3.0 if mode == "S1" else 3.4, 0.60 if mode == "S1" else 0.5, 1.3, 0.25])
        def unp(th):
            if mode == "S1":
                return dict(D0_1e28=10**th[0], delta1=th[1], R_ref_GV=10.0, H1_kpc=th[2], u1_kms=th[3],
                            D2_ratio=1.0, H2_kpc=th[2], u2_kms=th[3], R_break_GV=10**th[4], delta_hi=th[5],
                            gamma_inj=2.25, source_abund=make_src_abund(th[6], th[7]))
            return dict(D0_1e28=10**th[0], delta1=th[1], R_ref_GV=10.0, H1_kpc=th[2], u1_kms=th[3],
                        D2_ratio=10**th[5], H2_kpc=h2v, u2_kms=10**th[4],
                        gamma_inj=2.25, source_abund=make_src_abund(th[6], th[7]))
        def rfn(th):
            r = solve_two_zone_1d(xs, Sigma_H_Msun_pc2=SIGMA_H_FERRIERE, xs_kwargs=xsk, T_grid=T_480, n_z_quad=32, **unp(th))
            p = model_observables(r, {k: ds[k] for k in FIT_KEYS})
            return _whitened_vec(p, ds, chol_d, FIT_KEYS)
        r_opt = least_squares(rfn, np.clip(th0_s, lo + 1e-5, hi - 1e-5), bounds=(lo, hi), method="trf", x_scale="jac", diff_step=1e-3, max_nfev=60, ftol=1e-6, xtol=1e-6)
        r_sol = solve_two_zone_1d(xs, Sigma_H_Msun_pc2=SIGMA_H_FERRIERE, xs_kwargs=xsk, T_grid=T_480, n_z_quad=32, **unp(r_opt.x))
        T, I0 = r_sol["T"], r_sol["I0"]
        def iso_E(key, E):
            _, _, Z, A, _, _, _ = ISOTOPES[ISO_IDX[key]]
            Jm = solar_modulate(T, I0[key], Z, A, 600.0)
            return np.exp(np.interp(np.log(E), np.log(T), np.log(np.maximum(Jm, 1e-300))))
        xs_prof_curves[nm] = iso_E("10Be", Eg) / iso_E("9Be", Eg)

    rS_xs, rB_xs = xs_prof_curves["S1_break"], xs_prof_curves["B_eROSITA_H2_30"]
    xs_fc = {
        "S1_XS_slope_10_over_0p5": float(np.interp(10.0, Eg, rS_xs) / np.interp(0.5, Eg, rS_xs)),
        "B30_XS_slope_10_over_0p5": float(np.interp(10.0, Eg, rB_xs) / np.interp(0.5, Eg, rB_xs)),
        "surveys": {},
    }
    for sn, (Es, re) in surveys.items():
        r1 = np.interp(Es, Eg, rB_xs); r2 = np.interp(Es, Eg, rS_xs)
        xs_fc["surveys"][sn] = {
            "sigXS_10pct_slope0": woodbury_rank2(r1, r2, Es, re, 0.10, 0.00),
            "sigXS_10pct_slope3": woodbury_rank2(r1, r2, Es, re, 0.10, 0.03),
            "sigXS_10pct_slope5": woodbury_rank2(r1, r2, Es, re, 0.10, 0.05),
        }
    print(f"  XS-profiled H~12 kpc B30 vs S1: r(10/0.5)={xs_fc['B30_XS_slope_10_over_0p5']:.3f} vs {xs_fc['S1_XS_slope_10_over_0p5']:.3f} | AMS02_3%={xs_fc['surveys']['AMS02_3pct']['sigXS_10pct_slope0']:.1f} (slope3%={xs_fc['surveys']['AMS02_3pct']['sigXS_10pct_slope3']:.1f}), 50GeV_3%={xs_fc['surveys']['NextGen_50GeVn_3pct']['sigXS_10pct_slope0']:.1f} (slope3%={xs_fc['surveys']['NextGen_50GeVn_3pct']['sigXS_10pct_slope3']:.1f})")
    out["xs_profiled_B30_vs_S1_forecast"] = xs_fc
    out["runtime_1d_s"] = time.time() - t0
    return out


def run_c_adv(xs, ds, fr):
    """Fit 2D giant CGM halo with inner disk-driven advection u1 + diffusion break (k=8)."""
    t0 = time.time()
    print("=== 5. 2D Giant CGM Halo + disk advection u1 + break (C_McM_CGM_br_adv, k=8) ===")
    cov_diag = build_cov_inv(ds, FIT_KEYS, None)
    chol = _ensure_chol(cov_diag)
    pnames = ["log10_D0_1GV", "delta", "R_d_kpc", "u1_kms", "log10_Rb_GV", "delta_hi", "qC", "qN"]
    lo = np.array([0.2, 0.30, 8.0, 0.0, 1.7, 0.10, 0.4, 0.01])
    hi = np.array([1.8, 0.90, 32.0, 45.0, 3.0, 0.55, 1.3, 0.25])

    def unp(th):
        return dict(D0_1e28=10**th[0], delta=th[1], R_ref_GV=1.0, R_d_kpc=th[2], u1_kms=th[3],
                    R_H_kpc=250.0, z_H_kpc=250.0, gas_template="mcmillan", cgm_mode="maller_bullock",
                    R_break_GV=10**th[4], delta_hi=th[5], gamma_inj=2.25,
                    source_abund=make_src_abund(th[6], th[7]))

    T_opt = np.geomspace(0.015, 5000.0, 42)
    def rfn(th):
        r = solve_giant_halo_2d(xs, NR=28, Nz=28, T_grid=T_opt, **unp(th))
        p = model_observables(r, {k: ds[k] for k in FIT_KEYS})
        return _whitened_vec(p, ds, chol, FIT_KEYS)

    # Start from best C_McM_CGM_br with moderate u1=18 km/s
    thC = fr["stage1_baseline_fits"]["C_McM_CGM_br"]["theta"]
    x0 = np.clip([thC[0] - 0.15, 0.65, 16.0, 18.0, 2.25, 0.30, 0.80, 0.064], lo + 1e-4, hi - 1e-4)
    res = least_squares(rfn, x0, bounds=(lo, hi), method="trf", x_scale="jac",
                        diff_step=0.015, max_nfev=45, ftol=1e-4, xtol=1e-3)
    bx = np.clip(res.x, lo, hi)
    r_full = solve_giant_halo_2d(xs, NR=38, Nz=38, T_grid=np.geomspace(0.015, 5000.0, 58), **unp(bx))
    preds = model_observables(r_full, ds)
    c_fit, per_fit = eval_chi2(preds, ds, cov_diag, FIT_KEYS)
    c_tr, _ = eval_chi2(preds, ds, cov_diag, TRANSPORT_KEYS)
    _, per_der = eval_chi2(preds, ds, build_cov_inv(ds, DERIVED_KEYS, None), DERIVED_KEYS)
    _, per_oos = eval_chi2(preds, ds, build_cov_inv(ds, OOS_KEYS, None), OOS_KEYS)
    corr_evals = {}
    for ell in [0.5, 1.0, 2.0]:
        ct, _ = eval_chi2(preds, ds, build_cov_inv(ds, FIT_KEYS, corr_len_dec=ell), FIT_KEYS)
        corr_evals[f"ell_{ell}_dec"] = ct
    # Also compute 10Be/9Be TOA curve and shape ratio r(10/0.5)
    Eg = np.geomspace(0.05, 100.0, 60)
    T, I0 = r_full["T"], r_full["I0"]
    def iso_E(key):
        _, _, Z, A, _, _, _ = ISOTOPES[ISO_IDX[key]]
        Jm = solar_modulate(T, I0[key], Z, A, 600.0)
        return np.exp(np.interp(np.log(Eg), np.log(T), np.log(np.maximum(Jm, 1e-300))))
    r10_9 = iso_E("10Be") / iso_E("9Be")
    v05, v2, v10, v40 = [float(np.interp(e, Eg, r10_9)) for e in (0.5, 2.0, 10.0, 40.0)]
    print(f"  C_McM_CGM_br_adv: chi2={c_fit:.1f}/275 (red={c_fit/275:.2f}), tr={c_tr:.1f}, 10Be={per_fit['ALL_10Be9Be']['chi2']:.1f}, der(BC={per_der['AMS_BC']['chi2']:.1f}, BeB={per_der['AMS_BeB']['chi2']:.1f}), corr={ {k:round(v,1) for k,v in corr_evals.items()} }")
    print(f"    params={ {n:round(float(v),3) for n,v in zip(pnames, bx)} }, 10Be/9Be(0.5,2,10,40)=({v05:.3f},{v2:.3f},{v10:.3f},{v40:.3f}), r(10/0.5)={v10/v05:.3f}")
    return {
        "C_McM_CGM_br_adv": {
            "k_params": 8, "n_fit": 283, "dof": 275,
            "chi2_total": c_fit, "chi2_transport": c_tr, "chi2_per_dof": c_fit / 275.0,
            "AIC": c_fit + 16.0, "BIC": c_fit + 8.0 * math.log(283),
            "params": {n: float(v) for n, v in zip(pnames, bx)},
            "per_dataset": per_fit, "derived_checks": per_der, "oos": per_oos,
            "corr_evals": corr_evals,
            "shape_10Be9Be": {"val_0p5": v05, "val_2": v2, "val_10": v10, "val_40": v40, "slope_10_over_0p5": v10 / v05},
            "runtime_s": time.time() - t0,
        }
    }


def run_a_xs_profile(xs, ds, fr):
    """5-nuisance XS profile likelihood for converged A_selfgen on the 283-pt set."""
    t0 = time.time()
    print("=== 6. 5-nuisance XS profile likelihood for converged A_selfgen ===")
    cov_diag = build_cov_inv(ds, FIT_KEYS, None)
    chol = _ensure_chol(cov_diag)
    priors = np.array([0.10, 0.03, 0.10, 0.15, 0.15])
    centers = np.array([1.0, 0.0, 1.0, 1.0, 1.0])
    thA0 = fr["stage1_baseline_fits"]["A_selfgen"]["theta"]
    lo = np.array([0.5, 0.3, -5.5, 0.005, 5.0, 0.4, 0.01, 0.5, -0.15, 0.5, 0.5, 0.5])
    hi = np.array([8.0, 5.0, -1.5, 0.35, 300.0, 1.3, 0.25, 1.7, 0.15, 1.7, 1.7, 1.7])
    T_opt = np.geomspace(0.015, 5000.0, 180)
    T_prod = np.geomspace(0.015, 5000.0, 240)

    _sg_cache = {}
    def eval_one(x, Nz=64, Nk=84, H_box=50.0, max_iter=90, tol=1e-5, T_grid=T_opt):
        B0, zg, lxi, eps, vAm, qC, qN = x[:7]
        nu = x[7:]
        xsk = dict(frag_scale=nu[0], frag_delta=nu[1], be_scale=nu[2], be10_scale=nu[3], be9_scale=nu[4])
        key_sg = (round(float(B0), 8), round(float(zg), 8), round(float(lxi), 8),
                  round(float(eps), 8), round(float(vAm), 8), Nz, Nk, H_box, tol)
        if key_sg not in _sg_cache:
            if len(_sg_cache) > 64:
                _sg_cache.clear()
            _sg_cache[key_sg] = solve_selfgen_profile(
                B0_uG=B0, n0_cm3=0.02, z_gas_kpc=zg, vA_max_kms=vAm, l0_pc=10.0,
                xi_W=10**lxi, eps_CR=eps, alpha_inj=4.2, H_box_kpc=H_box,
                Nz=Nz, Nk=Nk, max_iter=max_iter, tol=tol, R_d_kpc=10.0)
        sg = _sg_cache[key_sg]
        r = solve_nuclei_on_1d_profile(xs, sg["z_kpc"], sg["R_GV"], sg["D_kpc2_Myr"], sg["vA_kpc_Myr"],
                                       Sigma_H_Msun_pc2=SIGMA_H_FERRIERE, xs_kwargs=xsk,
                                       source_abund=make_src_abund(qC, qN), T_grid=T_grid, R_d_kpc=sg["R_d_kpc"])
        return sg, r

    def rfn_opt(x):
        _, r = eval_one(x, Nz=64, Nk=84, H_box=50.0, max_iter=90, tol=1e-5, T_grid=T_opt)
        p = model_observables(r, {k: ds[k] for k in FIT_KEYS})
        return np.concatenate([_whitened_vec(p, ds, chol, FIT_KEYS), (x[7:] - centers) / priors])

    x0 = np.clip(np.concatenate([thA0, centers]), lo + 1e-4, hi - 1e-4)
    res = least_squares(rfn_opt, x0, bounds=(lo, hi), method="trf", x_scale="jac",
                        diff_step=6e-3, max_nfev=35, ftol=1e-5, xtol=1e-4)
    bx = np.clip(res.x, lo, hi)

    def rfn_prod(x):
        _, r = eval_one(x, Nz=72, Nk=96, H_box=70.0, max_iter=120, tol=1e-6, T_grid=T_prod)
        p = model_observables(r, {k: ds[k] for k in FIT_KEYS})
        return np.concatenate([_whitened_vec(p, ds, chol, FIT_KEYS), (x[7:] - centers) / priors])

    res2 = least_squares(rfn_prod, np.clip(bx, lo + 1e-5, hi - 1e-5), bounds=(lo, hi), method="trf",
                         x_scale="jac", diff_step=4e-3, max_nfev=18, ftol=1e-5, xtol=1e-4)
    bx = np.clip(res2.x, lo, hi)
    sg_f, r_f = eval_one(bx, Nz=72, Nk=96, H_box=70.0, max_iter=120, tol=1e-6, T_grid=T_prod)
    c_data, per_d = eval_chi2(model_observables(r_f, ds), ds, cov_diag, FIT_KEYS)
    c_prior = float(np.sum(((bx[7:] - centers) / priors) ** 2))
    assert c_data + c_prior <= fr["stage1_baseline_fits"]["A_selfgen"]["chi2_total"] + 0.5, "A_selfgen XS profile did not improve over fixed XS"
    nu_names = ["frag_scale", "frag_delta", "be_scale", "be10_scale", "be9_scale"]
    p_names = ["B0_uG", "z_gas_kpc", "log10_xi_W", "eps_CR", "vA_max_kms", "qC", "qN"]
    print(f"  A_selfgen XS prof: data={c_data:.1f}, prior={c_prior:.1f}, tot={c_data+c_prior:.1f}, params={ {n:round(float(v),3) for n,v in zip(p_names, bx[:7])} }, nu={ {n:round(float(v),3) for n,v in zip(nu_names, bx[7:])} }")
    return {
        "A_selfgen_profile_XS": {
            "profile_chi2_data": c_data, "profile_chi2_prior": c_prior, "profile_chi2_total": c_data + c_prior,
            "params_shifted": {n: float(v) for n, v in zip(p_names, bx[:7])},
            "nuisances_opt": {n: float(v) for n, v in zip(nu_names, bx[7:])},
            "per_dataset": per_d, "runtime_s": time.time() - t0,
        }
    }


def run_provisional_ams02_comparison():
    """Compare unfitted model curves in model_curves.npz against digitized PROVISIONAL
    AMS-02 10Be/9Be and 10Be/7Be data (PoS(ECRS2026)015, doi:10.22323/1.528.0015;
    17 bins, 0.34-18.2 GeV/n; NOT fitted; diagonal errors without unreleased covariance)."""
    print("=== 7. Unfitted comparison against PROVISIONAL AMS-02 Be ratios (PoS(ECRS2026)015) ===")
    csv_path = os.path.join(DATA_DIR, "provisional_AMS02_ECRS2026_Be_ratios.csv")
    arr = np.loadtxt(csv_path, delimiter=",", comments="#", skiprows=5)
    E_prov = arr[:, 0]
    y9, s9 = arr[:, 1], arr[:, 2]
    y7, s7 = arr[:, 3], arr[:, 4]
    cv = np.load(os.path.join(DATA_DIR, "model_curves.npz"))
    Eg = cv["E_grid"]

    def compare_ratio(y_obs, s_obs, curve_key):
        out_r = {}
        rel_s = s_obs / y_obs
        w = 1.0 / (rel_s ** 2)
        sw = float(np.sum(w))
        for nm in ["S1_break", "B_eROSITA_H2_30", "B_eROSITA_H2_14", "A_selfgen", "A_selfgen_Rd20", "C_McM_CGM_br", "BC_hybrid"]:
            k = f"{nm}__{curve_key}"
            if k not in cv:
                continue
            ym = np.interp(E_prov, Eg, cv[k])
            chi2_raw = float(np.sum(((ym - y_obs) / s_obs) ** 2))
            # Log-ratio Sherman-Morrison marginalization over multiplicative XS normalization
            d = np.log(ym / y_obs)
            raw_log = float(np.sum(w * d * d))
            sd = float(np.sum(w * d))
            chi2_norm10 = max(raw_log - (0.10**2 * sd * sd) / (1.0 + 0.10**2 * sw), 0.0)
            chi2_shape = max(raw_log - (sd * sd) / sw, 0.0)
            # Linear optimal normalization factor alpha minimising sum((alpha*ym - y_obs)^2 / s_obs^2)
            alpha_opt = float(np.sum(ym * y_obs / (s_obs ** 2)) / np.sum((ym / s_obs) ** 2))
            chi2_lin_norm = float(np.sum(((alpha_opt * ym - y_obs) / s_obs) ** 2))
            out_r[nm] = {
                "chi2_raw_diag": chi2_raw,
                "chi2_lin_free_norm": chi2_lin_norm,
                "alpha_opt": alpha_opt,
                "chi2_log_sigXS_10pct": chi2_norm10,
                "chi2_log_shape_only": chi2_shape,
                "r_10_over_0p5": float(np.interp(10.0, Eg, cv[k]) / np.interp(0.5, Eg, cv[k])),
            }
        return out_r

    res9 = compare_ratio(y9, s9, "10Be9Be_TOA")
    res7 = compare_ratio(y7, s7, "10Be7Be_TOA")
    # Empirical shape ratio of digitized provisional points (interpolated at 0.5 and 10 GeV/n)
    emp_r9 = float(np.interp(10.0, E_prov, y9) / np.interp(0.5, E_prov, y9))
    emp_r7 = float(np.interp(10.0, E_prov, y7) / np.interp(0.5, E_prov, y7))
    print(f"  Provisional AMS-02 empirical shape r(10/0.5): 10Be/9Be={emp_r9:.3f}, 10Be/7Be={emp_r7:.3f} (17 digitized bins, 0.42-16.9 GeV/n)")
    for nm, d in res9.items():
        d7 = res7[nm]
        print(f"    {nm:18s}: 10Be/9Be raw={d['chi2_raw_diag']:5.1f}, norm10%={d['chi2_log_sigXS_10pct']:5.1f}, shape={d['chi2_log_shape_only']:5.1f} (alpha={d['alpha_opt']:.3f}, r={d['r_10_over_0p5']:.3f}) | 10Be/7Be raw={d7['chi2_raw_diag']:5.1f}, shape={d7['chi2_log_shape_only']:5.1f}")
    return {
        "provisional_AMS02_ECRS2026_comparison": {
            "source": "J. Ocampo-Peleteiro (AMS Collaboration), 29th ECRS (2026), PoS(ECRS2026)015, doi:10.22323/1.528.0015 (provisional, digitized from Fig. 8, NOT fitted, diagonal total errors without unreleased covariance)",
            "n_bins": int(len(E_prov)),
            "E_min_GeVn": float(E_prov[0]),
            "E_max_GeVn": float(E_prov[-1]),
            "empirical_r_10_over_0p5_10Be9Be": emp_r9,
            "empirical_r_10_over_0p5_10Be7Be": emp_r7,
            "phi_model_MV": 600.0,
            "10Be9Be": res9,
            "10Be7Be": res7,
        }
    }


def compute_rank2_slope_table():
    cv = np.load(os.path.join(DATA_DIR, "model_curves.npz"))
    Eg = cv["E_grid"]
    surveys = {
        "HELIX_5pct": (np.geomspace(0.2, 3.0, 8), 0.05),
        "HELIX_3pct": (np.geomspace(0.2, 3.0, 8), 0.03),
        "AMS02_5pct": (np.geomspace(0.4, 12.0, 12), 0.05),
        "AMS02_3pct": (np.geomspace(0.4, 12.0, 12), 0.03),
        "AMS02_1.5pct": (np.geomspace(0.4, 12.0, 12), 0.015),
        "NextGen_50GeVn_3pct": (np.geomspace(0.4, 50.0, 15), 0.03),
    }
    def woodbury_rank2(r1, r2, Es, rel_err, sig_norm=0.10, sig_slope=0.0):
        d = np.log(r2 / r1)
        x = np.log(Es / 2.0)
        C = np.diag(np.full(len(Es), rel_err ** 2)) + (sig_norm ** 2) * np.ones((len(Es), len(Es)))
        if sig_slope > 0.0:
            C = C + (sig_slope ** 2) * np.outer(x, x)
        return float(d @ np.linalg.solve(C, d))
    slope_tab = {}
    pairs = [
        ("B_eROSITA_H2_30", "S1_break"),
        ("B_eROSITA_H2_30", "C_McM_CGM_br"),
        ("B_eROSITA_H2_30", "A_selfgen"),
        ("A_selfgen", "C_McM_CGM_br"),
        ("S1_break", "C_McM_CGM_br"),
    ]
    for m1, m2 in pairs:
        pk = f"{m1}_vs_{m2}"
        slope_tab[pk] = {}
        for sn, (Es, re) in surveys.items():
            r1 = np.interp(Es, Eg, cv[f"{m1}__10Be9Be_TOA"])
            r2 = np.interp(Es, Eg, cv[f"{m2}__10Be9Be_TOA"])
            slope_tab[pk][sn] = {
                "slope_0.00": woodbury_rank2(r1, r2, Es, re, 0.10, 0.00),
                "slope_0.03": woodbury_rank2(r1, r2, Es, re, 0.10, 0.03),
                "slope_0.05": woodbury_rank2(r1, r2, Es, re, 0.10, 0.05),
            }
    return {"forecast_rank2_slope_nuisance": slope_tab}


def run_a_refit_stability(xs, ds, fr):
    """Direct refits of converged Model A at H_box=120 kpc and on refined (108,144,NE=480,tol=1e-7)."""
    cov_d = build_cov_inv(ds, FIT_KEYS, None)
    chol_d = _ensure_chol(cov_d)
    th0 = np.array(fr["stage1_baseline_fits"]["A_selfgen"]["theta"], dtype=float)
    lo = np.array([0.5, 0.3, -5.5, 0.005, 5.0, 0.4, 0.01])
    hi = np.array([8.0, 5.0, -1.5, 0.35, 300.0, 1.3, 0.25])
    pnames = ["B0_uG", "z_gas_kpc", "log10_xi_W", "eps_CR", "vA_max_kms", "qC", "qN"]

    def refit_at(Nz, Nk, NE, Hb, tol, max_nfev=12):
        t0 = time.time()
        Tg = np.geomspace(0.015, 5000.0, NE)
        def ev(th):
            B0, zg, lxi, eps, vAm, qC, qN = th
            sg = solve_selfgen_profile(B0_uG=B0, n0_cm3=0.02, z_gas_kpc=zg, vA_max_kms=vAm,
                                       l0_pc=10.0, xi_W=10**lxi, eps_CR=eps, alpha_inj=4.2,
                                       H_box_kpc=Hb, Nz=Nz, Nk=Nk, max_iter=150, tol=tol, R_d_kpc=10.0)
            r = solve_nuclei_on_1d_profile(xs, sg["z_kpc"], sg["R_GV"], sg["D_kpc2_Myr"], sg["vA_kpc_Myr"],
                                           Sigma_H_Msun_pc2=SIGMA_H_FERRIERE, source_abund=make_src_abund(qC, qN),
                                           T_grid=Tg, R_d_kpc=10.0)
            return sg, r
        def rfn(th):
            _, r = ev(th)
            return _whitened_vec(model_observables(r, {k: ds[k] for k in FIT_KEYS}), ds, chol_d, FIT_KEYS)
        opt = least_squares(rfn, np.clip(th0, lo + 1e-5, hi - 1e-5), bounds=(lo, hi), method="trf",
                            x_scale="jac", diff_step=4e-3, max_nfev=max_nfev, ftol=1e-5, xtol=1e-4)
        bx = np.clip(opt.x, lo, hi)
        sg, r = ev(bx)
        c2, per = eval_chi2(model_observables(r, ds), ds, cov_d, FIT_KEYS)
        T, I0 = r["T"], r["I0"]
        def iE(k, e):
            _, _, Z, A, _, _, _ = ISOTOPES[ISO_IDX[k]]
            return float(np.exp(np.interp(np.log(e), np.log(T), np.log(np.maximum(solar_modulate(T, I0[k], Z, A, 600.0), 1e-300)))))
        rsh = (iE("10Be", 10.0) / iE("9Be", 10.0)) / (iE("10Be", 0.5) / iE("9Be", 0.5))
        return {
            "Nz_inner": Nz, "Nk": Nk, "NE": NE, "H_box_kpc": Hb, "tol": tol,
            "chi2_total": c2, "AIC": c2 + 14.0, "r_10_over_0p5": rsh,
            "per_BeC": per["AMS_BeC"]["chi2"], "per_BO": per["AMS_BO"]["chi2"], "per_10Be9Be": per["ALL_10Be9Be"]["chi2"],
            "params": {n: float(v) for n, v in zip(pnames, bx)},
            "iters": sg["n_iter"], "final_rel_chg": sg["final_rel_chg"], "runtime_s": time.time() - t0,
        }

    return {
        "A_selfgen_refit_stability": {
            "refit_Hbox_120": refit_at(72, 96, 240, 120.0, 1e-6, max_nfev=10),
            "refit_refined_108_144_480": refit_at(108, 144, 480, 70.0, 1e-7, max_nfev=12),
        }
    }


def run_provisional_ams02_robustness(xs, fr):
    """Robustness of provisional AMS-02 (PoS(ECRS2026)015) comparison to phi=500..700 MV,
    rank-2 Woodbury XS slope (3%, 5%), and assumed correlated systematics (ell=0.5, 1.0 dec)."""
    arr = np.loadtxt(os.path.join(DATA_DIR, "provisional_AMS02_ECRS2026_Be_ratios.csv"), delimiter=",", comments="#", skiprows=5)
    E_p, y9, s9 = arr[:, 0], arr[:, 1], arr[:, 2]
    rel_s = s9 / y9
    logE_p = np.log10(E_p)
    dist_p = np.abs(logE_p[:, None] - logE_p[None, :])
    x_ln = np.log(E_p / 2.0)

    s1p = fr["stage1_baseline_fits"]["S1_break"]["params"]
    b30p = fr["stage1_baseline_fits"]["B_eROSITA_H2_30"]["params"]
    b14p = fr["stage1_baseline_fits"]["B_eROSITA_H2_14"]["params"]
    ap = fr["stage1_baseline_fits"]["A_selfgen"]["params"]
    cp = fr["stage1_baseline_fits"]["C_McM_CGM_br"]["params"]

    sols = {
        "S1_break": solve_two_zone_1d(xs, D0_1e28=10**s1p["log10_D0"], delta1=s1p["delta"], H1_kpc=s1p["H_kpc"], u1_kms=s1p["u1_kms"],
                                      D2_ratio=1.0, H2_kpc=s1p["H_kpc"], u2_kms=s1p["u1_kms"], R_break_GV=10**s1p["log10_Rb_GV"],
                                      delta_hi=s1p["delta_hi"], Sigma_H_Msun_pc2=SIGMA_H_FERRIERE, source_abund=make_src_abund(s1p["qC"], s1p["qN"]),
                                      T_grid=np.geomspace(0.015, 5000.0, 480), n_z_quad=32),
        "B_eROSITA_H2_30": solve_two_zone_1d(xs, D0_1e28=10**b30p["log10_D0"], delta1=b30p["delta1"], H1_kpc=b30p["H1_kpc"], u1_kms=b30p["u1_kms"],
                                             D2_ratio=10**b30p["log10_D2_ratio"], H2_kpc=30.0, u2_kms=10**b30p["log10_u2_kms"],
                                             Sigma_H_Msun_pc2=SIGMA_H_FERRIERE, source_abund=make_src_abund(b30p["qC"], b30p["qN"]),
                                             T_grid=np.geomspace(0.015, 5000.0, 480), n_z_quad=32),
        "B_eROSITA_H2_14": solve_two_zone_1d(xs, D0_1e28=10**b14p["log10_D0"], delta1=b14p["delta1"], H1_kpc=b14p["H1_kpc"], u1_kms=b14p["u1_kms"],
                                             D2_ratio=10**b14p["log10_D2_ratio"], H2_kpc=14.0, u2_kms=10**b14p["log10_u2_kms"],
                                             Sigma_H_Msun_pc2=SIGMA_H_FERRIERE, source_abund=make_src_abund(b14p["qC"], b14p["qN"]),
                                             T_grid=np.geomspace(0.015, 5000.0, 480), n_z_quad=32),
    }
    sg_a = solve_selfgen_profile(B0_uG=ap["B0_uG"], n0_cm3=0.02, z_gas_kpc=ap["z_gas_kpc"], vA_max_kms=ap["vA_max_kms"],
                                 l0_pc=10.0, xi_W=10**ap["log10_xi_W"], eps_CR=ap["eps_CR"], H_box_kpc=70.0, Nz=72, Nk=96, max_iter=120, tol=1e-6, R_d_kpc=10.0)
    sols["A_selfgen"] = solve_nuclei_on_1d_profile(xs, sg_a["z_kpc"], sg_a["R_GV"], sg_a["D_kpc2_Myr"], sg_a["vA_kpc_Myr"],
                                                   Sigma_H_Msun_pc2=SIGMA_H_FERRIERE, source_abund=make_src_abund(ap["qC"], ap["qN"]),
                                                   T_grid=np.geomspace(0.015, 5000.0, 240), R_d_kpc=10.0)
    sols["C_McM_CGM_br"] = solve_giant_halo_2d(xs, D0_1e28=10**cp["log10_D0_1GV"], delta=cp["delta"], R_ref_GV=1.0, R_d_kpc=cp["R_d_kpc"],
                                               R_break_GV=10**cp["log10_Rb_GV"], delta_hi=cp["delta_hi"], gas_template="mcmillan",
                                               cgm_mode="maller_bullock", NR=38, Nz=38, T_grid=np.geomspace(0.015, 5000.0, 58),
                                               gamma_inj=2.25, source_abund=make_src_abund(cp["qC"], cp["qN"]))

    def eval_ratio_phi(sol, phi_MV):
        T, I0 = sol["T"], sol["I0"]
        def iE(k):
            _, _, Z, A, _, _, _ = ISOTOPES[ISO_IDX[k]]
            return np.exp(np.interp(np.log(E_p), np.log(T), np.log(np.maximum(solar_modulate(T, I0[k], Z, A, phi_MV), 1e-300))))
        return iE("10Be") / iE("9Be")

    prov_rob = {}
    for nm, sol in sols.items():
        row = {"phi_scan_shape": {}, "woodbury_slope_phi600": {}, "corr_syst_phi600": {}}
        for phi in (500.0, 600.0, 700.0):
            ym = eval_ratio_phi(sol, phi)
            d = np.log(ym / y9)
            w = 1.0 / (rel_s ** 2)
            row["phi_scan_shape"][f"phi_{int(phi)}"] = float(np.sum(w * d * d) - (np.sum(w * d) ** 2) / np.sum(w))
        d6 = np.log(eval_ratio_phi(sol, 600.0) / y9)
        for ssl in (0.0, 0.03, 0.05):
            C = np.diag(rel_s ** 2) + (0.10 ** 2) * np.ones((len(E_p), len(E_p)))
            if ssl > 0:
                C = C + (ssl ** 2) * np.outer(x_ln, x_ln)
            row["woodbury_slope_phi600"][f"slope_{int(ssl*100)}pct"] = float(d6 @ np.linalg.solve(C, d6))
        for ell in (0.5, 1.0):
            for fs2 in (0.5, 0.8):
                C = (1.0 - fs2) * np.diag(rel_s ** 2) + fs2 * np.outer(rel_s, rel_s) * np.exp(-dist_p / ell) + (0.10 ** 2) * np.ones((len(E_p), len(E_p)))
                row["corr_syst_phi600"][f"ell{ell}_fs{int(fs2*100)}"] = float(d6 @ np.linalg.solve(C, d6))
        prov_rob[nm] = row
    return {"provisional_AMS02_robustness": prov_rob}


def run_a_freel0(xs, ds):
    """Model A sensitivity check freeing turbulence injection scale l0 in [5, 150] pc (k=8)."""
    t0 = time.time()
    cov_d = build_cov_inv(ds, FIT_KEYS, None)
    chol_d = _ensure_chol(cov_d)
    lo = np.array([0.5, 0.3, -5.5, 0.005, 5.0, math.log10(5.0), 0.4, 0.01])
    hi = np.array([8.0, 5.0, -1.5, 0.35, 300.0, math.log10(150.0), 1.3, 0.25])
    pnames = ["B0_uG", "z_gas_kpc", "log10_xi_W", "eps_CR", "vA_max_kms", "log10_l0_pc", "qC", "qN"]
    T_opt = np.geomspace(0.015, 5000.0, 180)
    T_prod = np.geomspace(0.015, 5000.0, 240)

    def ev_l0(th, Nz=64, Nk=84, Hb=50.0, tol=1e-5, Tg=T_opt):
        B0, zg, lxi, eps, vAm, ll0, qC, qN = th
        sg = solve_selfgen_profile(B0_uG=B0, n0_cm3=0.02, z_gas_kpc=zg, vA_max_kms=vAm,
                                   l0_pc=10**ll0, xi_W=10**lxi, eps_CR=eps, alpha_inj=4.2,
                                   H_box_kpc=Hb, Nz=Nz, Nk=Nk, max_iter=120, tol=tol, R_d_kpc=10.0)
        r = solve_nuclei_on_1d_profile(xs, sg["z_kpc"], sg["R_GV"], sg["D_kpc2_Myr"], sg["vA_kpc_Myr"],
                                       Sigma_H_Msun_pc2=SIGMA_H_FERRIERE, source_abund=make_src_abund(qC, qN),
                                       T_grid=Tg, R_d_kpc=10.0)
        return sg, r

    best_x, best_f = None, 1e18
    for x0 in [
        [2.5, 0.5, -3.5, 0.08, 17.0, math.log10(40.0), 0.81, 0.068],
        [4.5, 0.4, -3.2, 0.16, 16.5, math.log10(25.0), 0.81, 0.068],
    ]:
        def rfn(th):
            _, r = ev_l0(th, 64, 84, 50.0, 1e-5, T_opt)
            return _whitened_vec(model_observables(r, {k: ds[k] for k in FIT_KEYS}), ds, chol_d, FIT_KEYS)
        opt = least_squares(rfn, np.clip(x0, lo + 1e-4, hi - 1e-4), bounds=(lo, hi), method="trf",
                            x_scale="jac", diff_step=6e-3, max_nfev=30, ftol=1e-5, xtol=1e-4)
        v = float(np.sum(opt.fun ** 2))
        if v < best_f:
            best_f, best_x = v, np.clip(opt.x, lo, hi)

    def rfn_p(th):
        _, r = ev_l0(th, 72, 96, 70.0, 1e-6, T_prod)
        return _whitened_vec(model_observables(r, {k: ds[k] for k in FIT_KEYS}), ds, chol_d, FIT_KEYS)
    opt2 = least_squares(rfn_p, np.clip(best_x, lo + 1e-5, hi - 1e-5), bounds=(lo, hi), method="trf",
                         x_scale="jac", diff_step=4e-3, max_nfev=12, ftol=1e-5, xtol=1e-4)
    bx = np.clip(opt2.x, lo, hi)
    sg, r = ev_l0(bx, 72, 96, 70.0, 1e-6, T_prod)
    c2, per = eval_chi2(model_observables(r, ds), ds, cov_d, FIT_KEYS)
    T, I0 = r["T"], r["I0"]
    def iE(k, e):
        _, _, Z, A, _, _, _ = ISOTOPES[ISO_IDX[k]]
        return float(np.exp(np.interp(np.log(e), np.log(T), np.log(np.maximum(solar_modulate(T, I0[k], Z, A, 600.0), 1e-300)))))
    rsh = (iE("10Be", 10.0) / iE("9Be", 10.0)) / (iE("10Be", 0.5) / iE("9Be", 0.5))
    return {
        "A_selfgen_freel0": {
            "k_params": 8, "dof": 275, "chi2_total": c2, "AIC": c2 + 16.0, "r_10_over_0p5": rsh,
            "per_BeC": per["AMS_BeC"]["chi2"], "per_BO": per["AMS_BO"]["chi2"], "per_10Be9Be": per["ALL_10Be9Be"]["chi2"],
            "l0_pc": float(10 ** bx[5]), "params": {n: float(v) for n, v in zip(pnames, bx)},
            "iters": sg["n_iter"], "final_rel_chg": sg["final_rel_chg"], "runtime_s": time.time() - t0,
        }
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", choices=["all", "a_corr", "1d_deep", "c_adv", "a_xs", "prov_ams02", "update_a", "extra_r2", "merge", "merge_ext"], default="all")
    ap.add_argument("--tmp-dir", default=DATA_DIR)
    args = ap.parse_args()

    xs = CrossSectionTable(f_He=0.10, inel_model="letaw")
    ds = load_benchmark_datasets()
    ef = load_ams02_element_fluxes()
    fr = json.load(open(os.path.join(DATA_DIR, "fit_results.json")))
    pa = os.path.join(args.tmp_dir, "_deep_a.json")
    p1 = os.path.join(args.tmp_dir, "_deep_1d.json")
    pc = os.path.join(args.tmp_dir, "_deep_cadv.json")
    px = os.path.join(args.tmp_dir, "_deep_axs.json")
    out_path = os.path.join(DATA_DIR, "deep_checks.json")

    if args.part == "all":
        da = run_a_corr(xs, ds, fr)
        d1 = run_1d_deep(xs, ds, ef, fr)
        dc = run_c_adv(xs, ds, fr)
        dx = run_a_xs_profile(xs, ds, fr)
        dp = run_provisional_ams02_comparison()
        dr = run_a_refit_stability(xs, ds, fr)
        dpr = run_provisional_ams02_robustness(xs, fr)
        dl0 = run_a_freel0(xs, ds)
        with open(out_path, "w") as f:
            json.dump({**da, **d1, **dc, **dx, **dp, **dr, **dpr, **dl0}, f, indent=2)
    elif args.part == "extra_r2":
        cur = json.load(open(out_path))
        cur.update(run_a_refit_stability(xs, ds, fr))
        cur.update(run_provisional_ams02_robustness(xs, fr))
        cur.update(run_a_freel0(xs, ds))
        with open(out_path, "w") as f:
            json.dump(cur, f, indent=2)
        print("Updated extra_r2 checks in", out_path)
    elif args.part == "a_corr":
        da = run_a_corr(xs, ds, fr)
        with open(pa, "w") as f:
            json.dump(da, f, indent=2)
    elif args.part == "1d_deep":
        d1 = run_1d_deep(xs, ds, ef, fr)
        with open(p1, "w") as f:
            json.dump(d1, f, indent=2)
    elif args.part == "c_adv":
        dc = run_c_adv(xs, ds, fr)
        with open(pc, "w") as f:
            json.dump(dc, f, indent=2)
    elif args.part == "a_xs":
        dx = run_a_xs_profile(xs, ds, fr)
        with open(px, "w") as f:
            json.dump(dx, f, indent=2)
    elif args.part == "prov_ams02":
        cur = json.load(open(out_path))
        cur.update(compute_rank2_slope_table())
        cur.update(run_provisional_ams02_comparison())
        with open(out_path, "w") as f:
            json.dump(cur, f, indent=2)
    elif args.part == "update_a":
        cur = json.load(open(out_path))
        cur.update(run_a_corr(xs, ds, fr))
        cur.update(run_a_xs_profile(xs, ds, fr))
        cur.update(compute_rank2_slope_table())
        cur.update(run_provisional_ams02_comparison())
        with open(out_path, "w") as f:
            json.dump(cur, f, indent=2)
        print("Updated Model A + rank2 + provisional AMS-02 in", out_path)
    elif args.part == "merge":
        da = json.load(open(pa))
        d1 = json.load(open(p1))
        with open(out_path, "w") as f:
            json.dump({**da, **d1}, f, indent=2)
        for fp in (pa, p1):
            if os.path.exists(fp):
                os.remove(fp)
        print("Merged deep_checks.json")
    elif args.part == "merge_ext":
        cur = json.load(open(out_path))
        dc = json.load(open(pc))
        dx = json.load(open(px))
        cur.update(dc)
        cur.update(dx)
        cur.update(run_provisional_ams02_comparison())
        with open(out_path, "w") as f:
            json.dump(cur, f, indent=2)
        for fp in (pc, px):
            if os.path.exists(fp):
                os.remove(fp)
        print("Merged c_adv & a_xs into deep_checks.json")


if __name__ == "__main__":
    main()

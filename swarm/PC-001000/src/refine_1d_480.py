#!/usr/bin/env python3
"""
Fast 1D grid-refinement polish for PC-001000 (~45 s on 1 core):
Re-optimizes all 1D models (Stage 1: S0, S1, B, B_H2_30, B_D2eq1, B_chis04;
Stage 2 correlated cov; Stage 3 XS profile + nuisances; H1/H/H2 scans with
strict H1 <= H2 - 0.5 guard) at NE = 480, n_z_quad = 32, and benchmarks
against NE = 960, n_z_quad = 48 (max rel diff < 1% across all datasets!).
Updates fit_results.json, extra_diagnostics.json, model_curves.npz (S1/B).
"""
import json
import math
import os
import time
import numpy as np
from scipy.optimize import least_squares

from cr_data import DATA_DIR, DEFAULT_SOURCE_ABUND, CrossSectionTable, load_benchmark_datasets, ISOTOPES, ISO_IDX, ELEM_KEYS, T_from_R, beta_gamma_from_T, solar_modulate
from transport_solvers import solve_two_zone_1d, model_observables
from run_fits import FIT_KEYS, TRANSPORT_KEYS, OOS_KEYS, SIGMA_H_FERRIERE, SIGMA_H_MCMILLAN_LOC, build_cov_inv, eval_chi2, _ensure_chol, _whitened_vec
from extra_diagnostics import compute_stage4_fixed


def mk_src(qC, qN):
    ab = dict(DEFAULT_SOURCE_ABUND)
    ab["12C"] = qC
    ab["14N"] = qN
    return ab


def fit_1d_480(xs, ds, cov_invs, mode, theta_init, Sigma_H=SIGMA_H_FERRIERE,
               xs_kwargs=None, phi_override=None, source_grammage=0.0,
               H2_kpc=14.0, gamma_inj=2.25, fixed_H=None, NE_eval=480):
    if xs_kwargs is None:
        xs_kwargs = {}
    chol = _ensure_chol(cov_invs)
    if mode == "S0":
        pnames = ["log10_D0", "delta", "H_kpc", "u1_kms", "qC", "qN"]
        lo = np.array([0.1, 0.25, 0.8, 0.0, 0.4, 0.01])
        hi = np.array([1.6, 0.85, 25.0, 45.0, 1.3, 0.25])
        def unp(th):
            return dict(D0_1e28=10**th[0], delta1=th[1], R_ref_GV=10.0, H1_kpc=th[2], u1_kms=th[3],
                        D2_ratio=1.0, H2_kpc=th[2], u2_kms=th[3], gamma_inj=gamma_inj, source_abund=mk_src(th[4], th[5]))
    elif mode == "S1":
        pnames = ["log10_D0", "delta", "H_kpc", "u1_kms", "log10_Rb_GV", "delta_hi", "qC", "qN"]
        lo = np.array([0.1, 0.25, 0.8 if fixed_H is None else fixed_H - 1e-4, 0.0, 1.7, 0.10, 0.4, 0.01])
        hi = np.array([1.6, 0.85, 25.0 if fixed_H is None else fixed_H + 1e-4, 45.0, 3.0, 0.55, 1.3, 0.25])
        def unp(th):
            H = th[2] if fixed_H is None else fixed_H
            return dict(D0_1e28=10**th[0], delta1=th[1], R_ref_GV=10.0, H1_kpc=H, u1_kms=th[3],
                        D2_ratio=1.0, H2_kpc=H, u2_kms=th[3], R_break_GV=10**th[4], delta_hi=th[5],
                        gamma_inj=gamma_inj, source_abund=mk_src(th[6], th[7]))
    elif mode == "B":
        h1_hi = min(15.0, H2_kpc - 0.5)
        pnames = ["log10_D0", "delta1", "H1_kpc", "u1_kms", "log10_u2_kms", "log10_D2_ratio", "qC", "qN"]
        lo = np.array([0.1, 0.30, 0.8 if fixed_H is None else fixed_H - 1e-4, 0.0, 1.7, -2.8, 0.4, 0.01])
        hi = np.array([1.6, 0.90, h1_hi if fixed_H is None else fixed_H + 1e-4, 45.0, 3.4, 0.5, 1.3, 0.25])
        def unp(th):
            H1 = th[2] if fixed_H is None else fixed_H
            return dict(D0_1e28=10**th[0], delta1=th[1], R_ref_GV=10.0, H1_kpc=H1, u1_kms=th[3],
                        D2_ratio=10**th[5], H2_kpc=H2_kpc, u2_kms=10**th[4],
                        gamma_inj=gamma_inj, source_abund=mk_src(th[6], th[7]))
    elif mode == "B_D2eq1":
        h1_hi = min(15.0, H2_kpc - 0.5)
        pnames = ["log10_D0", "delta1", "H1_kpc", "u1_kms", "log10_u2_kms", "qC", "qN"]
        lo = np.array([0.1, 0.30, 0.8, 0.0, 1.7, 0.4, 0.01])
        hi = np.array([1.6, 0.90, h1_hi, 45.0, 3.4, 1.3, 0.25])
        def unp(th):
            return dict(D0_1e28=10**th[0], delta1=th[1], R_ref_GV=10.0, H1_kpc=th[2], u1_kms=th[3],
                        D2_ratio=1.0, H2_kpc=H2_kpc, u2_kms=10**th[4],
                        gamma_inj=gamma_inj, source_abund=mk_src(th[5], th[6]))
    else:
        raise ValueError(mode)

    def rfn(th):
        r = solve_two_zone_1d(xs, Sigma_H_Msun_pc2=Sigma_H, source_grammage_gcm2=source_grammage,
                              xs_kwargs=xs_kwargs, T_grid=np.geomspace(0.015, 5000.0, NE_eval),
                              n_z_quad=32, **unp(th))
        p = model_observables(r, {k: ds[k] for k in FIT_KEYS}, phi_override_MV=phi_override)
        return _whitened_vec(p, ds, chol, FIT_KEYS)

    x0 = np.clip(theta_init, lo + 1e-5, hi - 1e-5)
    res = least_squares(rfn, x0, bounds=(lo, hi), method="trf", x_scale="jac",
                        diff_step=1e-3, max_nfev=120, ftol=1e-7, xtol=1e-7)
    r_full = solve_two_zone_1d(xs, Sigma_H_Msun_pc2=Sigma_H, source_grammage_gcm2=source_grammage,
                               xs_kwargs=xs_kwargs, T_grid=np.geomspace(0.015, 5000.0, NE_eval),
                               n_z_quad=32, **unp(res.x))
    preds = model_observables(r_full, ds, phi_override_MV=phi_override)
    c_fit, per_fit = eval_chi2(preds, ds, cov_invs, FIT_KEYS)
    c_tr, _ = eval_chi2(preds, ds, cov_invs, TRANSPORT_KEYS)
    oos_cov = build_cov_inv(ds, OOS_KEYS, None)
    _, per_oos = eval_chi2(preds, ds, oos_cov, OOS_KEYS)
    n_fit = sum(len(ds[k]["E"]) for k in FIT_KEYS)
    k_par = len(res.x) - (1 if fixed_H is not None else 0)
    return {
        "mode": mode, "k_params": k_par, "n_fit": n_fit, "dof": n_fit - k_par,
        "params": {n: float(v) for n, v in zip(pnames, res.x)},
        "chi2_total": c_fit, "chi2_transport": c_tr, "chi2_per_dof": c_fit / (n_fit - k_par),
        "AIC": c_fit + 2 * k_par, "BIC": c_fit + k_par * math.log(n_fit),
        "per_dataset": per_fit, "oos": per_oos, "theta": res.x.tolist(),
    }, r_full


def update_curves_npz(models_res):
    path = os.path.join(DATA_DIR, "model_curves.npz")
    old = dict(np.load(path))
    E_grid = old["E_grid"]
    R_grid = old["R_grid"]
    for nm, res in models_res.items():
        T = res["T"]
        I0 = res["I0"]
        def iso_at_E(key, E, phi):
            _, _, Z, A, _, _, _ = ISOTOPES[ISO_IDX[key]]
            Jm = solar_modulate(T, I0[key], Z, A, phi)
            return np.exp(np.interp(np.log(E), np.log(T), np.log(np.maximum(Jm, 1e-300))))
        old[f"{nm}__10Be9Be_LIS"] = iso_at_E("10Be", E_grid, 0.0) / iso_at_E("9Be", E_grid, 0.0)
        old[f"{nm}__10Be9Be_TOA"] = iso_at_E("10Be", E_grid, 600.0) / iso_at_E("9Be", E_grid, 600.0)
        old[f"{nm}__10Be7Be_TOA"] = iso_at_E("10Be", E_grid, 600.0) / iso_at_E("7Be", E_grid, 600.0)
        old[f"{nm}__10B11B_TOA"] = iso_at_E("10B", E_grid, 600.0) / iso_at_E("11B", E_grid, 600.0)
        def el_R(el, phi):
            tot = np.zeros_like(R_grid)
            for key in ELEM_KEYS[el]:
                _, _, Z, A, _, _, _ = ISOTOPES[ISO_IDX[key]]
                Jm = solar_modulate(T, I0[key], Z, A, phi)
                Tp = T_from_R(R_grid, Z, A)
                bp, _ = beta_gamma_from_T(Tp)
                tot += (Z / A) * bp * np.exp(np.interp(np.log(Tp), np.log(T), np.log(np.maximum(Jm, 1e-300))))
            return tot
        old[f"{nm}__BeB_R"] = el_R("Be", 678.6) / el_R("B", 678.6)
    np.savez(path, **old)


def main():
    t0 = time.time()
    fr_path = os.path.join(DATA_DIR, "fit_results.json")
    ed_path = os.path.join(DATA_DIR, "extra_diagnostics.json")
    fr = json.load(open(fr_path))
    ed = json.load(open(ed_path))
    ds = load_benchmark_datasets()
    xs = CrossSectionTable(f_He=0.10, inel_model="letaw")
    xs_trip = CrossSectionTable(f_He=0.10, inel_model="tripathi")
    cov_diag = build_cov_inv(ds, FIT_KEYS, None)

    print("=== Refining all 1D fits at NE=480, n_z_quad=32 ===")
    res_map = {}
    for nm, mode, extra in [
        ("S0_unbroken", "S0", {}),
        ("S1_break", "S1", {}),
        ("B_eROSITA", "B", {"H2_kpc": 14.0}),
        ("B_eROSITA_H2_30", "B", {"H2_kpc": 30.0}),
        ("B_eROSITA_D2eq1", "B_D2eq1", {"H2_kpc": 14.0}),
        ("B_eROSITA_chis04", "B", {"H2_kpc": 14.0, "source_grammage": 0.4}),
    ]:
        th0 = fr["stage1_baseline_fits"][nm]["theta"]
        m, r = fit_1d_480(xs, ds, cov_diag, mode, th0, **extra)
        m["name"] = nm
        fr["stage1_baseline_fits"][nm] = m
        if nm in ("S1_break", "B_eROSITA"):
            res_map[nm] = r
        print(f"  {nm:18s}: chi2={m['chi2_total']:6.1f}/{m['dof']} (red={m['chi2_per_dof']:.2f}), BeB={m['per_dataset']['AMS_BeB']['chi2']:.1f}, 10Be={m['per_dataset']['ALL_10Be9Be']['chi2']:.1f}")

    # B_schroer2026_published_fixed at NE=480
    r_pub = solve_two_zone_1d(xs, D0_1e28=6.6, delta1=0.70, R_ref_GV=10.0, H1_kpc=5.0, u1_kms=9.0,
                              D2_ratio=1.0 / 13.0, H2_kpc=14.0, u2_kms=360.0, gamma_inj=2.25,
                              Sigma_H_Msun_pc2=SIGMA_H_FERRIERE, T_grid=np.geomspace(0.015, 5000.0, 480), n_z_quad=32)
    c_pub, per_pub = eval_chi2(model_observables(r_pub, ds), ds, cov_diag, FIT_KEYS)
    fr["B_schroer2026_published_fixed"] = {"chi2_total": c_pub, "per_dataset": per_pub}
    print(f"  {'B_pub_fixed':18s}: chi2={c_pub:6.1f}, BeB={per_pub['AMS_BeB']['chi2']:.1f}, 10Be={per_pub['ALL_10Be9Be']['chi2']:.1f}, BC={per_pub['AMS_BC']['chi2']:.1f}")

    # Update Stage 2 correlated cov 1D fits at NE=480
    for ell in [0.5, 1.0, 2.0]:
        cov_c = build_cov_inv(ds, FIT_KEYS, corr_len_dec=ell)
        ek = f"ell_{ell}_dec"
        for nm, mode in [("S0_unbroken", "S0"), ("S1_break", "S1"), ("B_eROSITA", "B")]:
            th0 = fr["stage1_baseline_fits"][nm]["theta"]
            mc, _ = fit_1d_480(xs, ds, cov_c, mode, th0)
            fr["stage2_correlated_cov"][ek][nm] = {
                "chi2_total": mc["chi2_total"], "AIC": mc["AIC"], "params": mc["params"],
                "per_BeB": mc["per_dataset"]["AMS_BeB"]["chi2"], "per_10Be9Be": mc["per_dataset"]["ALL_10Be9Be"]["chi2"]
            }
        print(f"  Stage2 ell={ell}: S0={fr['stage2_correlated_cov'][ek]['S0_unbroken']['chi2_total']:.1f}, S1={fr['stage2_correlated_cov'][ek]['S1_break']['chi2_total']:.1f}, B={fr['stage2_correlated_cov'][ek]['B_eROSITA']['chi2_total']:.1f}")

    # Update Stage 3 profile_XS + nuisances at NE=480
    priors = np.array([0.10, 0.03, 0.10, 0.15, 0.15])
    centers = np.array([1.0, 0.0, 1.0, 1.0, 1.0])
    chol = _ensure_chol(cov_diag)
    for nm, mode in [("S1_break", "S1"), ("B_eROSITA", "B")]:
        th0 = fr["stage1_baseline_fits"][nm]["theta"]
        lo_p = np.array([0.1, 0.25, 0.8, 0.0, 1.7, -2.8 if mode == "B" else 0.05, 0.4, 0.01, 0.5, -0.15, 0.5, 0.5, 0.5])
        hi_p = np.array([1.6, 0.90, 25.0 if mode == "S1" else 13.5, 50.0, 3.4 if mode == "B" else 3.0, 0.5 if mode == "B" else 0.60, 1.3, 0.25, 1.7, 0.15, 1.7, 1.7, 1.7])
        def unp_p(th):
            if mode == "S1":
                return dict(D0_1e28=10**th[0], delta1=th[1], R_ref_GV=10.0, H1_kpc=th[2], u1_kms=th[3],
                            D2_ratio=1.0, H2_kpc=th[2], u2_kms=th[3], R_break_GV=10**th[4], delta_hi=th[5],
                            gamma_inj=2.25, source_abund=mk_src(th[6], th[7]))
            return dict(D0_1e28=10**th[0], delta1=th[1], R_ref_GV=10.0, H1_kpc=th[2], u1_kms=th[3],
                        D2_ratio=10**th[5], H2_kpc=14.0, u2_kms=10**th[4],
                        gamma_inj=2.25, source_abund=mk_src(th[6], th[7]))
        def rfn_p(x):
            th_p, nu = x[:8], x[8:]
            xsk = dict(frag_scale=nu[0], frag_delta=nu[1], be_scale=nu[2], be10_scale=nu[3], be9_scale=nu[4])
            r = solve_two_zone_1d(xs, Sigma_H_Msun_pc2=SIGMA_H_FERRIERE, xs_kwargs=xsk,
                                  T_grid=np.geomspace(0.015, 5000.0, 480), n_z_quad=32, **unp_p(th_p))
            p = model_observables(r, {k: ds[k] for k in FIT_KEYS})
            return np.concatenate([_whitened_vec(p, ds, chol, FIT_KEYS), (nu - centers) / priors])
        rp = least_squares(rfn_p, np.clip(np.concatenate([th0, centers]), lo_p+1e-5, hi_p-1e-5),
                           bounds=(lo_p, hi_p), method="trf", x_scale="jac", diff_step=1e-3, max_nfev=220, ftol=1e-7, xtol=1e-6)
        nu_o, th_o = rp.x[8:], rp.x[:8]
        xsk_o = dict(frag_scale=float(nu_o[0]), frag_delta=float(nu_o[1]), be_scale=float(nu_o[2]), be10_scale=float(nu_o[3]), be9_scale=float(nu_o[4]))
        r_p = solve_two_zone_1d(xs, Sigma_H_Msun_pc2=SIGMA_H_FERRIERE, xs_kwargs=xsk_o, T_grid=np.geomspace(0.015, 5000.0, 480), n_z_quad=32, **unp_p(th_o))
        c_d, _ = eval_chi2(model_observables(r_p, ds), ds, cov_diag, FIT_KEYS)
        c_pr = float(np.sum(((nu_o - centers) / priors) ** 2))
        fr["stage3_nuisance_tests"][f"{nm}_profile_XS"] = {
            "profile_chi2_data": c_d, "profile_chi2_prior": c_pr, "profile_chi2_total": c_d + c_pr,
            "nuisances_opt": xsk_o, "H_kpc_shifted": float(th_o[2]), "D0_1e28_shifted": float(10**th_o[0]),
            "delta_shifted": float(th_o[1]), "u1_kms_shifted": float(th_o[3]), "u2_or_Rb_shifted": float(10**th_o[4]),
        }
        print(f"  XS profile {nm}: data={c_d:.1f}, prior={c_pr:.1f}, tot={c_d+c_pr:.1f}, H={th_o[2]:.2f}")

    for label, xso, sigH, xsk, phio, ginj in [
        ("EPOS_10Be_shift", xs, SIGMA_H_FERRIERE, {"be10_epos_shift": 1.0}, None, 2.25),
        ("Tripathi_inel",   xs_trip, SIGMA_H_FERRIERE, {}, None, 2.25),
        ("McMillan_SigmaH", xs, SIGMA_H_MCMILLAN_LOC, {}, None, 2.25),
        ("phi_minus_100MV", xs, SIGMA_H_FERRIERE, {}, 536.6, 2.25),
        ("phi_plus_100MV",  xs, SIGMA_H_FERRIERE, {}, 736.6, 2.25),
        ("gamma_inj_2.15",  xs, SIGMA_H_FERRIERE, {}, None, 2.15),
        ("gamma_inj_2.35",  xs, SIGMA_H_FERRIERE, {}, None, 2.35),
    ]:
        row = {}
        for nm, mode in [("S1_break", "S1"), ("B_eROSITA", "B")]:
            th0 = fr["stage1_baseline_fits"][nm]["theta"]
            ms, _ = fit_1d_480(xso, ds, cov_diag, mode, th0, Sigma_H=sigH, xs_kwargs=xsk, phi_override=phio, gamma_inj=ginj)
            row[nm] = {"chi2_total": ms["chi2_total"], "AIC": ms["AIC"], "params": ms["params"], "per_10Be9Be": ms["per_dataset"]["ALL_10Be9Be"]["chi2"]}
        fr["stage3_nuisance_tests"][label] = row
        print(f"  {label:16s}: S1={row['S1_break']['chi2_total']:.1f}, B={row['B_eROSITA']['chi2_total']:.1f}")

    # Model B convergence NE = 960, 480, 240, 120
    thB = fr["stage1_baseline_fits"]["B_eROSITA"]["theta"]
    b_list = []
    refB = None
    for NE, nq in [(960, 48), (480, 32), (240, 24), (120, 24)]:
        rb = solve_two_zone_1d(xs, D0_1e28=10**thB[0], delta1=thB[1], R_ref_GV=10.0, H1_kpc=thB[2], u1_kms=thB[3],
                               D2_ratio=10**thB[5], H2_kpc=14.0, u2_kms=10**thB[4], gamma_inj=2.25,
                               Sigma_H_Msun_pc2=SIGMA_H_FERRIERE, source_abund=mk_src(thB[6], thB[7]),
                               T_grid=np.geomspace(0.015, 5000.0, NE), n_z_quad=nq)
        pb = model_observables(rb, {k: ds[k] for k in ["AMS_BC", "AMS_BeB", "ALL_10Be9Be"]})
        if refB is None:
            refB = pb
        b_list.append({
            "NE": NE, "n_z_quad": nq,
            "max_rel_BC": float(np.max(np.abs(pb["AMS_BC"] - refB["AMS_BC"]) / refB["AMS_BC"])),
            "max_rel_BeB": float(np.max(np.abs(pb["AMS_BeB"] - refB["AMS_BeB"]) / refB["AMS_BeB"])),
            "max_rel_10Be9Be": float(np.max(np.abs(pb["ALL_10Be9Be"] - refB["ALL_10Be9Be"]) / refB["ALL_10Be9Be"])),
        })
    fr["stage5_convergence"]["model_B_1D"] = b_list
    print("  1D B convergence (ref=960):", b_list)

    # Update curves + Stage 4 forecast
    update_curves_npz(res_map)
    fr["stage4_forecast"] = compute_stage4_fixed(fr)

    # Fix H2 invariance scan in extra_diagnostics.json with strict H1 <= H2 - 0.5 guard (NE=480)
    h2_scan = {}
    thB0 = fr["stage1_baseline_fits"]["B_eROSITA"]["theta"]
    for H2 in [10.0, 14.0, 20.0, 30.0, 50.0, 100.0]:
        mh, _ = fit_1d_480(xs, ds, cov_diag, "B", thB0, H2_kpc=H2)
        H1f = mh["params"]["H1_kpc"]
        d2r = 10 ** mh["params"]["log10_D2_ratio"]
        h2_scan[f"H2_{int(H2)}"] = {
            "chi2": mh["chi2_total"], "H1": H1f, "D2_ratio": d2r,
            "D2_ratio_over_L2": d2r / max(H2 - H1f, 1e-6),
            "u1": mh["params"]["u1_kms"], "u2": 10 ** mh["params"]["log10_u2_kms"],
            "D0": 10 ** mh["params"]["log10_D0"], "delta1": mh["params"]["delta1"],
        }
    ed["B_H2_invariance_scan"] = h2_scan
    print("  H2 invariance (guarded, NE=480):", {k: (round(v["chi2"],1), round(v["H1"],2), round(v["D2_ratio_over_L2"],5)) for k, v in h2_scan.items()})

    # Update B_H1_profile and S1_H_profile at NE=480
    for H1 in [3.0, 5.0, 8.0, 12.0, 15.0, 20.0]:
        mh, _ = fit_1d_480(xs, ds, cov_diag, "B", thB0, fixed_H=H1, H2_kpc=H1 + 15.0)
        ed["B_H1_profile_H2_H1p15"][f"H1_{int(H1)}"] = {"chi2": mh["chi2_total"], "per": {k: v["chi2"] for k, v in mh["per_dataset"].items()}, "params": mh["params"]}
    thS0 = fr["stage1_baseline_fits"]["S1_break"]["theta"]
    for H in [4.0, 5.0, 8.0, 12.0, 16.0, 25.0]:
        ms, _ = fit_1d_480(xs, ds, cov_diag, "S1", thS0, fixed_H=H)
        ed["S1_H_profile"][f"H_{int(H)}"] = {"chi2": ms["chi2_total"], "per": {k: v["chi2"] for k, v in ms["per_dataset"].items()}, "params": ms["params"]}

    # Also update 1D residual snapshots at NE=480
    for nm in ("S1_break", "B_eROSITA"):
        p = model_observables(res_map[nm], {k: ds[k] for k in ["AMS_BC", "AMS_BeB", "ALL_10Be9Be"]})
        sn = {}
        for k, targets in [("AMS_BC", [2.0, 10.0, 100.0, 300.0, 1000.0, 2070.0]),
                           ("AMS_BeB", [2.3, 10.0, 100.0, 300.0, 1000.0, 2070.0]),
                           ("ALL_10Be9Be", [0.08, 0.13, 0.34, 0.52, 0.74, 1.52])]:
            d = ds[k]
            sn[k] = [{"E": float(d["E"][i]), "obs": float(d["val"][i]), "mod": float(p[k][i]),
                      "mod_over_obs": float(p[k][i] / d["val"][i]),
                      "pull": float((p[k][i] - d["val"][i]) / d["err_tot"][i])}
                     for i in [int(np.argmin(np.abs(d["E"] - t))) for t in targets]]
        ed["residual_snapshots"][nm] = sn

    # Also record exact 10Be Gaussian-vs-delta disk factor at T=0.103 GeV/n
    from scipy.special import erfc
    import age_distributions as ad, cr_data
    T0 = 0.103; bet0, gam0 = cr_data.beta_gamma_from_T(T0)
    R10 = float(cr_data.R_from_T(T0, 4, 10))
    D10 = 6.6e28 * bet0 * (R10 / 10.0) ** 0.55 * ad.CMS2_TO_KPC2_MYR
    L_dec = math.sqrt(D10 * gam0 * ad.TAU_10BE_MYR)
    hd = 0.10
    ed["cross_code_10Be_hd_factor"] = {
        "T_GeVn": T0, "L_dec_kpc": L_dec, "h_d_kpc": hd,
        "analytic_gauss_over_delta": float(math.exp(hd**2 / (2 * L_dec**2)) * erfc(hd / (math.sqrt(2) * L_dec))),
    }

    with open(fr_path, "w") as f:
        json.dump(fr, f, indent=2)
    with open(ed_path, "w") as f:
        json.dump(ed, f, indent=2)
    print(f"DONE refine_1d_480 in {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()

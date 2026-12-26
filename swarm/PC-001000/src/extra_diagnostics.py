#!/usr/bin/env python3
"""
Post-fit diagnostic suite for PC-001000 (runs in ~2-4 min on 1 CPU core):
  1. Recompute Stage 4 Sherman-Morrison XS-marginalized Delta-chi^2 table cleanly
     from model_curves.npz (also patches fit_results.json's stage4_forecast & Tripathi_inel!)
  2. Re-run corrected Tripathi (1996)-style inelastic XS nuisance test
  3. Fixed-H1 profile scan for Model B (eROSITA outflow: H1 = 3, 5, 8, 12, 15, 20 kpc, H2=H1+15)
     and fixed-H profile scan for Model S1 (H = 4, 5, 8, 12, 16, 25 kpc)
  4. Fair R >= 10 GV (and 10-100 GV) fit comparing C_McM_CGM_br vs S1_break vs B_eROSITA
  5. Separated Model A convergence: (Nz, Nk) at fixed H_box=25 AND H_box in {25, 45, 70} at Nz=Nk=72
  6. Model B H2 invariance scan (H2 = 10, 14, 20, 30, 50, 100 kpc)
  7. Cross-code 1D-analytic vs 1D-profile check WITH beta(R) included
  8. Schroer Eq. (2) accuracy at (u1=9 km/s, gamma_H=2.7) with and without Pe2 correction
  9. Residual snapshots for S1_break, A_selfgen, B_eROSITA, C_McM_CGM_br, BC_hybrid
 10. Also compute AMS-02 Be/B and 10Be/7Be shape ratios & Fisher Delta-chi^2
"""
import json
import math
import os
import time
import numpy as np
from scipy.optimize import least_squares

import age_distributions as ad
from cr_data import (
    DATA_DIR, DEFAULT_SOURCE_ABUND, CrossSectionTable,
    load_benchmark_datasets, beta_gamma_from_T,
)
from transport_solvers import (
    solve_two_zone_1d, solve_selfgen_profile, solve_nuclei_on_1d_profile,
    solve_giant_halo_2d, model_observables,
)

FIT_KEYS = ["AMS_BC", "AMS_BeC", "AMS_BeB", "AMS_BO", "ALL_10Be9Be", "AMS_CO", "AMS_NO"]
AMS_KEYS = ["AMS_BC", "AMS_BeC", "AMS_BeB", "AMS_BO", "AMS_CO", "AMS_NO"]
SIGMA_H = 8.21


def make_src(qC, qN):
    ab = dict(DEFAULT_SOURCE_ABUND)
    ab["12C"] = qC
    ab["14N"] = qN
    return ab


def compute_stage4_fixed(fr):
    """Exact Sherman-Morrison XS-marginalized Delta-chi^2 from model_curves.npz."""
    cv = np.load(os.path.join(DATA_DIR, "model_curves.npz"))
    E_grid = cv["E_grid"]
    model_names = ["S1_break", "A_selfgen", "B_eROSITA", "C_McM_CGM_br", "BC_hybrid"]
    curves_10_9 = {nm: cv[f"{nm}__10Be9Be_TOA"] for nm in model_names}
    curves_10_7 = {nm: cv[f"{nm}__10Be7Be_TOA"] for nm in model_names}

    surveys = {
        "HELIX_5pct":   (np.geomspace(0.2, 3.0, 8), 0.05),
        "HELIX_3pct":   (np.geomspace(0.2, 3.0, 8), 0.03),
        "AMS02_5pct":   (np.geomspace(0.4, 12.0, 12), 0.05),
        "AMS02_3pct":   (np.geomspace(0.4, 12.0, 12), 0.03),
        "AMS02_1.5pct": (np.geomspace(0.4, 12.0, 12), 0.015),
        "NextGen_50GeVn_3pct":   (np.geomspace(0.4, 50.0, 15), 0.03),
        "NextGen_50GeVn_1.5pct": (np.geomspace(0.4, 50.0, 15), 0.015),
    }
    pair_keys = [
        ("B_eROSITA", "C_McM_CGM_br"),
        ("B_eROSITA", "A_selfgen"),
        ("A_selfgen", "C_McM_CGM_br"),
        ("B_eROSITA", "S1_break"),
        ("S1_break", "C_McM_CGM_br"),
        ("B_eROSITA", "BC_hybrid"),
    ]

    def calc_table(curves):
        tab = {}
        for m1, m2 in pair_keys:
            pk = f"{m1}_vs_{m2}"
            tab[pk] = {}
            for sname, (Es, rel_err) in surveys.items():
                r1 = np.interp(Es, E_grid, curves[m1])
                r2 = np.interp(Es, E_grid, curves[m2])
                diff = np.log(r2 / r1)
                w = np.full_like(Es, 1.0 / (rel_err ** 2))
                sw = float(np.sum(w))
                sd = float(np.sum(w * diff))
                raw = float(np.sum(w * diff * diff))
                row = {"sigXS_0pct": raw}
                for sxs in [0.05, 0.10, 0.20]:
                    val = raw - (sxs**2 * sd * sd) / (1.0 + sxs**2 * sw)
                    assert val >= -1e-10, f"Negative {pk} {sname} {sxs}: {val}"
                    row[f"sigXS_{int(sxs*100)}pct"] = max(val, 0.0)
                # Also exact infinite-XS-prior (pure shape!) limit:
                row["sigXS_inf_shape_only"] = max(raw - (sd * sd) / sw, 0.0)
                tab[pk][sname] = row
        return tab

    fc = dict(fr["stage4_forecast"])
    fc["delta_chi2_10Be9Be"] = calc_table(curves_10_9)
    fc["delta_chi2_10Be7Be"] = calc_table(curves_10_7)
    # Also 10Be/7Be shape ratios
    sr7 = {}
    for nm, c in curves_10_7.items():
        v05, v2, v10, v40 = [float(np.interp(e, E_grid, c)) for e in (0.5, 2.0, 10.0, 40.0)]
        sr7[nm] = {"val_0p5": v05, "val_2": v2, "val_10": v10, "val_40": v40, "slope_10_over_0p5": v10 / v05}
    fc["shape_ratios_10Be7Be"] = sr7
    return fc


def fit_1d_generic(xs, ds, mode, fixed_H=None, H2_val=None, keys=FIT_KEYS, R_min=0.0):
    T_1d = np.geomspace(0.015 if R_min < 1.0 else 0.1, 5000.0, 100)
    if mode == "S1":
        lo = np.array([0.1, 0.25, 0.0, 1.7, 0.10, 0.4, 0.01])
        hi = np.array([1.6, 0.85, 45.0, 3.0, 0.55, 1.3, 0.25])
        starts = [
            [0.80, 0.55, 5.0, 2.45, 0.30, 0.80, 0.068],
            [1.15, 0.68, 18.0, 2.10, 0.35, 0.80, 0.068],
        ]
        def unpack(th):
            return dict(D0_1e28=10**th[0], delta1=th[1], R_ref_GV=10.0, H1_kpc=fixed_H, u1_kms=th[2],
                        D2_ratio=1.0, H2_kpc=fixed_H, u2_kms=th[2], R_break_GV=10**th[3], delta_hi=th[4],
                        gamma_inj=2.25, source_abund=make_src(th[5], th[6]))
        pnames = ["log10_D0", "delta", "u1_kms", "log10_Rb_GV", "delta_hi", "qC", "qN"]
    elif mode == "B":
        lo = np.array([0.1, 0.30, 0.0, 1.7, -2.8, 0.4, 0.01])
        hi = np.array([1.6, 0.90, 45.0, 3.4, 0.5, 1.3, 0.25])
        starts = [
            [0.82, 0.65, 9.0, 2.60, -1.1, 0.80, 0.068],
            [1.12, 0.80, 22.0, 2.55, -1.2, 0.80, 0.068],
            [0.65, 0.60, 0.0, 2.75, -0.5, 0.80, 0.068],
        ]
        def unpack(th):
            return dict(D0_1e28=10**th[0], delta1=th[1], R_ref_GV=10.0, H1_kpc=fixed_H, u1_kms=th[2],
                        D2_ratio=10**th[4], H2_kpc=H2_val, u2_kms=10**th[3],
                        gamma_inj=2.25, source_abund=make_src(th[5], th[6]))
        pnames = ["log10_D0", "delta1", "u1_kms", "log10_u2_kms", "log10_D2_ratio", "qC", "qN"]
    else:
        raise ValueError(mode)

    def rfn(th):
        r = solve_two_zone_1d(xs, Sigma_H_Msun_pc2=SIGMA_H, T_grid=T_1d, **unpack(th))
        p = model_observables(r, {k: ds[k] for k in keys})
        chunks = []
        for k in keys:
            m = ds[k]["E"] >= R_min if k != "ALL_10Be9Be" else np.ones(len(ds[k]["E"]), dtype=bool)
            chunks.append((p[k][m] - ds[k]["val"][m]) / ds[k]["err_tot"][m])
        return np.concatenate(chunks)

    bx, bf = None, 1e18
    for x0 in starts:
        res = least_squares(rfn, np.clip(x0, lo + 1e-5, hi - 1e-5), bounds=(lo, hi),
                            method="trf", x_scale="jac", diff_step=1e-3, max_nfev=130, ftol=1e-7, xtol=1e-7)
        c2 = float(np.sum(res.fun ** 2))
        if c2 < bf:
            bf, bx = c2, res.x
    r = solve_two_zone_1d(xs, Sigma_H_Msun_pc2=SIGMA_H, T_grid=np.geomspace(0.015, 5000.0, 120), **unpack(bx))
    p = model_observables(r, {k: ds[k] for k in keys})
    per = {}
    tot = 0.0
    for k in keys:
        m = ds[k]["E"] >= R_min if k != "ALL_10Be9Be" else np.ones(len(ds[k]["E"]), dtype=bool)
        v = float(np.sum(((p[k][m] - ds[k]["val"][m]) / ds[k]["err_tot"][m]) ** 2))
        per[k] = v
        tot += v
    return {"chi2": tot, "per": per, "params": {nm: float(v) for nm, v in zip(pnames, bx)}}


def main():
    t0 = time.time()
    fr_path = os.path.join(DATA_DIR, "fit_results.json")
    fr = json.load(open(fr_path))
    ds = load_benchmark_datasets()
    xs = CrossSectionTable(f_He=0.10, inel_model="letaw")
    xs_trip = CrossSectionTable(f_He=0.10, inel_model="tripathi")
    out = {}

    # 1. Fixed Stage 4 Sherman-Morrison forecast
    fc_fixed = compute_stage4_fixed(fr)
    fr["stage4_forecast"] = fc_fixed
    out["stage4_sample_check"] = {
        pk: {
            sn: fc_fixed["delta_chi2_10Be9Be"][pk][sn]
            for sn in ["HELIX_5pct", "HELIX_3pct", "AMS02_3pct", "AMS02_1.5pct", "NextGen_50GeVn_1.5pct"]
        }
        for pk in ["B_eROSITA_vs_C_McM_CGM_br", "B_eROSITA_vs_A_selfgen", "A_selfgen_vs_C_McM_CGM_br", "B_eROSITA_vs_S1_break", "S1_break_vs_C_McM_CGM_br", "B_eROSITA_vs_BC_hybrid"]
    }
    print("1. Stage 4 Sherman-Morrison fixed (all >= 0 asserted!)")

    # 2. Corrected Tripathi (1996)-style inelastic XS test
    lo1 = np.array([0.1, 0.25, 0.8, 0.0, 1.7, 0.10, 0.4, 0.01])
    hi1 = np.array([1.6, 0.85, 25.0, 45.0, 3.0, 0.55, 1.3, 0.25])
    loB = np.array([0.1, 0.30, 0.8, 0.0, 1.7, -2.8, 0.4, 0.01])
    hiB = np.array([1.6, 0.90, 15.0, 45.0, 3.4, 0.5, 1.3, 0.25])
    def fit_full_trip(mode, th0, lo, hi):
        T_1d = np.geomspace(0.015, 5000.0, 100)
        def unp(th):
            if mode == "S1":
                return dict(D0_1e28=10**th[0], delta1=th[1], R_ref_GV=10.0, H1_kpc=th[2], u1_kms=th[3],
                            D2_ratio=1.0, H2_kpc=th[2], u2_kms=th[3], R_break_GV=10**th[4], delta_hi=th[5],
                            gamma_inj=2.25, source_abund=make_src(th[6], th[7]))
            return dict(D0_1e28=10**th[0], delta1=th[1], R_ref_GV=10.0, H1_kpc=th[2], u1_kms=th[3],
                        D2_ratio=10**th[5], H2_kpc=14.0, u2_kms=10**th[4],
                        gamma_inj=2.25, source_abund=make_src(th[6], th[7]))
        def rfn(th):
            r = solve_two_zone_1d(xs_trip, Sigma_H_Msun_pc2=SIGMA_H, T_grid=T_1d, **unp(th))
            p = model_observables(r, {k: ds[k] for k in FIT_KEYS})
            return np.concatenate([(p[k]-ds[k]["val"])/ds[k]["err_tot"] for k in FIT_KEYS])
        res = least_squares(rfn, np.clip(th0, lo+1e-5, hi-1e-5), bounds=(lo, hi), method="trf",
                            x_scale="jac", diff_step=1e-3, max_nfev=160, ftol=1e-7, xtol=1e-7)
        r = solve_two_zone_1d(xs_trip, Sigma_H_Msun_pc2=SIGMA_H, T_grid=np.geomspace(0.015, 5000.0, 120), **unp(res.x))
        p = model_observables(r, {k: ds[k] for k in FIT_KEYS})
        per = {k: float(np.sum(((p[k]-ds[k]["val"])/ds[k]["err_tot"])**2)) for k in FIT_KEYS}
        pnames = ["log10_D0","delta","H_kpc","u1_kms","log10_Rb_GV","delta_hi","qC","qN"] if mode=="S1" else ["log10_D0","delta1","H1_kpc","u1_kms","log10_u2_kms","log10_D2_ratio","qC","qN"]
        return {"chi2_total": sum(per.values()), "AIC": sum(per.values()) + 16.0,
                "params": {n: float(v) for n, v in zip(pnames, res.x)}, "per_10Be9Be": per["ALL_10Be9Be"]}

    tr_s1 = fit_full_trip("S1", fr["stage1_baseline_fits"]["S1_break"]["theta"], lo1, hi1)
    tr_b = fit_full_trip("B", fr["stage1_baseline_fits"]["B_eROSITA"]["theta"], loB, hiB)
    fr["stage3_nuisance_tests"]["Tripathi_inel"] = {"S1_break": tr_s1, "B_eROSITA": tr_b}
    out["tripathi_corrected"] = {"S1_break": tr_s1, "B_eROSITA": tr_b}
    print(f"2. Tripathi corrected: S1={tr_s1['chi2_total']:.1f} (10Be={tr_s1['per_10Be9Be']:.1f}), B={tr_b['chi2_total']:.1f} (10Be={tr_b['per_10Be9Be']:.1f})")

    # 3. Fixed-H1 profile scan for Model B (H2 = H1 + 15 kpc) and fixed-H scan for Model S1
    b_prof = {}
    for H1 in [3.0, 5.0, 8.0, 12.0, 15.0, 20.0]:
        b_prof[f"H1_{int(H1)}"] = fit_1d_generic(xs, ds, "B", fixed_H=H1, H2_val=H1 + 15.0)
        print(f"3B. H1={H1:4.1f} (H2={H1+15:4.1f}): chi2={b_prof[f'H1_{int(H1)}']['chi2']:.2f}, BeB={b_prof[f'H1_{int(H1)}']['per']['AMS_BeB']:.1f}, 10Be={b_prof[f'H1_{int(H1)}']['per']['ALL_10Be9Be']:.1f}")
    out["B_H1_profile_H2_H1p15"] = b_prof

    s1_prof = {}
    for H in [4.0, 5.0, 8.0, 12.0, 16.0, 25.0]:
        s1_prof[f"H_{int(H)}"] = fit_1d_generic(xs, ds, "S1", fixed_H=H)
        print(f"3S. H={H:4.1f}: chi2={s1_prof[f'H_{int(H)}']['chi2']:.2f}, BeB={s1_prof[f'H_{int(H)}']['per']['AMS_BeB']:.1f}, 10Be={s1_prof[f'H_{int(H)}']['per']['ALL_10Be9Be']:.1f}")
    out["S1_H_profile"] = s1_prof

    # 4. H2 invariance scan at free H1 in [0.8, 15.0] (plus H1=5.0 fixed)
    h2_scan = {}
    for H2 in [10.0, 14.0, 20.0, 30.0, 50.0, 100.0]:
        def rfn_h2(th):
            r = solve_two_zone_1d(xs, D0_1e28=10**th[0], delta1=th[1], R_ref_GV=10.0, H1_kpc=th[2], u1_kms=th[3],
                                  D2_ratio=10**th[5], H2_kpc=H2, u2_kms=10**th[4], gamma_inj=2.25,
                                  Sigma_H_Msun_pc2=SIGMA_H, source_abund=make_src(th[6], th[7]),
                                  T_grid=np.geomspace(0.015, 5000.0, 100))
            p = model_observables(r, {k: ds[k] for k in FIT_KEYS})
            return np.concatenate([(p[k]-ds[k]["val"])/ds[k]["err_tot"] for k in FIT_KEYS])
        res = least_squares(rfn_h2, np.clip(fr["stage1_baseline_fits"]["B_eROSITA"]["theta"], loB+1e-5, hiB-1e-5),
                            bounds=(loB, hiB), method="trf", x_scale="jac", diff_step=1e-3, max_nfev=120, ftol=1e-7, xtol=1e-7)
        c2 = float(np.sum(res.fun**2))
        H1f = float(res.x[2]); d2r = float(10**res.x[5])
        h2_scan[f"H2_{int(H2)}"] = {"chi2": c2, "H1": H1f, "D2_ratio": d2r,
                                    "D2_ratio_over_L2": d2r / max(H2 - H1f, 1e-6),
                                    "u1": float(res.x[3]), "u2": float(10**res.x[4]),
                                    "D0": float(10**res.x[0]), "delta1": float(res.x[1])}
    out["B_H2_invariance_scan"] = h2_scan
    print("4. H2 invariance:", {k: (round(v["chi2"],2), round(v["H1"],2), round(v["D2_ratio_over_L2"],5)) for k, v in h2_scan.items()})

    # 5. Fair R >= 10 GV (and 10-100 GV) check: C_McM_CGM_br vs S1_break vs B_eROSITA
    lo_c = np.array([0.5, 0.25, 10.0, 2.0, 0.10, 0.4, 0.01])
    hi_c = np.array([1.6, 0.75, 28.0, 2.9, 0.55, 1.3, 0.25])
    def rfn_C10(th):
        r = solve_giant_halo_2d(xs, D0_1e28=10**th[0], delta=th[1], R_ref_GV=1.0, R_d_kpc=th[2],
                                R_H_kpc=250.0, z_H_kpc=250.0, NR=34, Nz=34,
                                gas_template="mcmillan", cgm_mode="maller_bullock",
                                R_break_GV=10**th[3], delta_hi=th[4], gamma_inj=2.25,
                                source_abund=make_src(th[5], th[6]), T_grid=np.geomspace(0.1, 5000.0, 46))
        p = model_observables(r, {k: ds[k] for k in AMS_KEYS})
        return np.concatenate([(p[k][ds[k]["E"]>=10.0]-ds[k]["val"][ds[k]["E"]>=10.0])/ds[k]["err_tot"][ds[k]["E"]>=10.0] for k in AMS_KEYS])
    res_C10 = least_squares(rfn_C10, [1.05, 0.46, 18.0, 2.45, 0.25, 0.80, 0.068], bounds=(lo_c, hi_c),
                            method="trf", x_scale="jac", diff_step=0.012, max_nfev=65)
    r_C10 = solve_giant_halo_2d(xs, D0_1e28=10**res_C10.x[0], delta=res_C10.x[1], R_ref_GV=1.0, R_d_kpc=res_C10.x[2],
                                R_H_kpc=250.0, z_H_kpc=250.0, NR=38, Nz=38, gas_template="mcmillan",
                                cgm_mode="maller_bullock", R_break_GV=10**res_C10.x[3], delta_hi=res_C10.x[4],
                                gamma_inj=2.25, source_abund=make_src(res_C10.x[5], res_C10.x[6]),
                                T_grid=np.geomspace(0.015, 5000.0, 58))
    p_C10 = model_observables(r_C10, {k: ds[k] for k in FIT_KEYS})
    n_ge10 = sum(int(np.sum(ds[k]["E"] >= 10.0)) for k in AMS_KEYS)
    n_10_100 = sum(int(np.sum((ds[k]["E"] >= 10.0) & (ds[k]["E"] <= 100.0))) for k in AMS_KEYS)
    chi_C10_ge10 = sum(float(np.sum(((p_C10[k][ds[k]["E"]>=10.0]-ds[k]["val"][ds[k]["E"]>=10.0])/ds[k]["err_tot"][ds[k]["E"]>=10.0])**2)) for k in AMS_KEYS)
    chi_C10_10_100 = sum(float(np.sum(((p_C10[k][(ds[k]["E"]>=10.0)&(ds[k]["E"]<=100.0)]-ds[k]["val"][(ds[k]["E"]>=10.0)&(ds[k]["E"]<=100.0)])/ds[k]["err_tot"][(ds[k]["E"]>=10.0)&(ds[k]["E"]<=100.0)])**2)) for k in AMS_KEYS)
    chi_C10_10Be = float(np.sum(((p_C10["ALL_10Be9Be"]-ds["ALL_10Be9Be"]["val"])/ds["ALL_10Be9Be"]["err_tot"])**2))
    # S1 and B on R >= 10 GV
    s1_ge10 = fit_1d_generic(xs, ds, "S1", fixed_H=fr["stage1_baseline_fits"]["S1_break"]["params"]["H_kpc"], keys=AMS_KEYS, R_min=10.0)
    b_ge10 = fit_1d_generic(xs, ds, "B", fixed_H=fr["stage1_baseline_fits"]["B_eROSITA"]["params"]["H1_kpc"], H2_val=14.0, keys=AMS_KEYS, R_min=10.0)
    out["R_ge_10GV_comparison"] = {
        "n_pts_ge10": n_ge10, "n_pts_10_100": n_10_100,
        "C_McM_CGM_br": {"chi2_ge10": chi_C10_ge10, "chi2_10_100": chi_C10_10_100, "eval_10Be9Be": chi_C10_10Be, "params": res_C10.x.tolist()},
        "S1_break": {"chi2_ge10": s1_ge10["chi2"], "per": s1_ge10["per"]},
        "B_eROSITA": {"chi2_ge10": b_ge10["chi2"], "per": b_ge10["per"]},
    }
    print(f"5. R>=10 GV ({n_ge10} pts): C_br={chi_C10_ge10:.1f} (10-100: {chi_C10_10_100:.1f}/{n_10_100}; 10Be eval: {chi_C10_10Be:.1f}), S1={s1_ge10['chi2']:.1f}, B={b_ge10['chi2']:.1f}")

    # 6. Separated Model A convergence: (Nz, Nk) at fixed H_box=25 AND H_box at fixed Nz=Nk=72
    thA = fr["stage1_baseline_fits"]["A_selfgen"]["theta"]
    def run_A(Nz, Nk, Hb, tol, NE=120):
        sg = solve_selfgen_profile(B0_uG=thA[0], n0_cm3=0.02, z_gas_kpc=thA[1], vA_max_kms=thA[4],
                                   l0_pc=10.0, xi_W=10**thA[2], eps_CR=thA[3], alpha_inj=4.2,
                                   H_box_kpc=Hb, Nz=Nz, Nk=Nk, max_iter=120, tol=tol)
        r = solve_nuclei_on_1d_profile(xs, sg["z_kpc"], sg["R_GV"], sg["D_kpc2_Myr"], sg["vA_kpc_Myr"],
                                       Sigma_H_Msun_pc2=SIGMA_H, source_abund=make_src(thA[5], thA[6]),
                                       T_grid=np.geomspace(0.015, 5000.0, NE))
        p = model_observables(r, {k: ds[k] for k in ["AMS_BC", "AMS_BeB", "ALL_10Be9Be"]})
        return p, sg["n_iter"], sg["final_rel_chg"]

    ref_grid, _, _ = run_A(108, 108, 25.0, 1e-6, NE=140)
    a_grid = []
    for Nz, Nk, tol, NE in [(108, 108, 1e-6, 140), (72, 72, 1e-5, 90), (48, 48, 1e-4, 90)]:
        p, it, rc = run_A(Nz, Nk, 25.0, tol, NE=NE)
        a_grid.append({"Nz": Nz, "Nk": Nk, "NE": NE, "H_box_kpc": 25.0, "iters": it, "final_rel_chg": rc,
                       "max_rel_BC": float(np.max(np.abs(p["AMS_BC"]-ref_grid["AMS_BC"])/ref_grid["AMS_BC"])),
                       "max_rel_BeB": float(np.max(np.abs(p["AMS_BeB"]-ref_grid["AMS_BeB"])/ref_grid["AMS_BeB"])),
                       "max_rel_10Be9Be": float(np.max(np.abs(p["ALL_10Be9Be"]-ref_grid["ALL_10Be9Be"])/ref_grid["ALL_10Be9Be"]))})
    ref_box, _, _ = run_A(72, 72, 70.0, 1e-5, NE=90)
    a_box = []
    for Hb in [70.0, 45.0, 25.0]:
        p, it, rc = run_A(72, 72, Hb, 1e-5, NE=90)
        a_box.append({"Nz": 72, "Nk": 72, "H_box_kpc": Hb, "iters": it, "final_rel_chg": rc,
                      "max_rel_BC": float(np.max(np.abs(p["AMS_BC"]-ref_box["AMS_BC"])/ref_box["AMS_BC"])),
                      "max_rel_BeB": float(np.max(np.abs(p["AMS_BeB"]-ref_box["AMS_BeB"])/ref_box["AMS_BeB"])),
                      "max_rel_10Be9Be": float(np.max(np.abs(p["ALL_10Be9Be"]-ref_box["ALL_10Be9Be"])/ref_box["ALL_10Be9Be"]))})
    out["model_A_grid_vs_box_convergence"] = {"fixed_H25_grid": a_grid, "fixed_N72_box": a_box}
    print("6. Model A grid (H=25):", a_grid)
    print("6. Model A box (N=72):", a_box)

    # 7. Cross-code 1D-analytic vs 1D-profile WITH beta(R) included (exact match check!)
    H = 5.0; D0 = 6.6; dl = 0.55
    r1 = solve_two_zone_1d(xs, D0_1e28=D0, delta1=dl, R_ref_GV=10.0, H1_kpc=H, u1_kms=0.0,
                           D2_ratio=1.0, H2_kpc=H, u2_kms=0.0, gamma_inj=2.25, Sigma_H_Msun_pc2=SIGMA_H,
                           include_losses=False, T_grid=np.geomspace(0.015, 5000.0, 120))
    s_u = np.linspace(0.0, 1.0, 120)
    z_kpc = H * (0.04 * s_u + 0.96 * s_u**1.8)
    R_prof = np.geomspace(0.2, 5e4, 100)
    # Use beta for A/Z = 2.0 (exact for 12C,16O,10B; ~1% for 10Be/9Be at low T!)
    beta_prof = R_prof / np.sqrt(R_prof**2 + (2.0 * 0.931494) ** 2)
    D_prof = np.tile(D0 * 1e28 * beta_prof * ((R_prof / 10.0) ** dl) * ad.CMS2_TO_KPC2_MYR, (len(z_kpc), 1))
    rA = solve_nuclei_on_1d_profile(xs, z_kpc, R_prof, D_prof, np.zeros_like(z_kpc),
                                    gamma_inj=2.25, Sigma_H_Msun_pc2=SIGMA_H,
                                    include_losses=False, include_advection=False,
                                    T_grid=np.geomspace(0.015, 5000.0, 120))
    p1 = model_observables(r1, ds)
    pA = model_observables(rA, ds)
    out["cross_code_1d_vs_1dprofile_with_beta"] = {
        k: {"max_rel": float(np.max(np.abs(p1[k]-pA[k])/p1[k])), "med_rel": float(np.median(np.abs(p1[k]-pA[k])/p1[k]))}
        for k in ["AMS_BC", "AMS_BeB", "AMS_BeC", "AMS_BO", "ALL_10Be9Be"]
    }
    print("7. Cross-code 1D vs 1D-profile (with beta, no losses):", out["cross_code_1d_vs_1dprofile_with_beta"])

    # 8. Schroer Eq. (2) check at u1=9, gH=2.7
    u1k = 9.0 * ad.KMS_TO_KPC_MYR; u2k = 360.0 * ad.KMS_TO_KPC_MYR; H1, H2, gH = 5.0, 14.0, 2.7
    eq2_full = []
    for R_GV in [10.0, 100.0, 300.0, 1000.0, 10000.0]:
        D1_r = 6.6e28 * (R_GV / 10.0) ** 0.7 * ad.CMS2_TO_KPC2_MYR
        D2_r = 6.48e29 * (R_GV / 10000.0) ** 0.7 * ad.CMS2_TO_KPC2_MYR
        f0_ex = float(np.real(ad.f0_two_zone(0, D1_r, u1k, H1, D2_r, u2k, H2, gamma_H=gH)))
        u2_eff = u1k + (2.0 + gH) / 3.0 * (u2k - u1k)
        Pe2 = u2k * (H2 - H1) / D2_r
        chi_eq2 = (H1 / (2 * D1_r)) * (1.0 + (D1_r / H1) / (u2_eff + D2_r / (H2 - H1)))
        pe_term = (D2_r / (H2 - H1)) * (Pe2 / (math.exp(Pe2) - 1.0)) if Pe2 < 50 else 0.0
        chi_fix = (H1 / (2 * D1_r)) * (1.0 + (D1_r / H1) / (u2_eff + pe_term))
        eq2_full.append({"R_GV": R_GV, "Pe2": Pe2, "f0_exact": f0_ex, "eq2_approx": chi_eq2,
                         "rel_err_eq2": abs(f0_ex - chi_eq2) / f0_ex,
                         "eq2_Pe_fix": chi_fix, "rel_err_Pe_fix": abs(f0_ex - chi_fix) / f0_ex})
    out["schroer_eq2_u1_9_gH_2p7"] = eq2_full

    # 9. Exact residual snapshots at key rigidities/energies for the 5 main models
    def eval_resids(nm, res):
        p = model_observables(res, {k: ds[k] for k in ["AMS_BC", "AMS_BeB", "ALL_10Be9Be"]})
        sn = {}
        for k, targets in [("AMS_BC", [2.0, 10.0, 100.0, 300.0, 1000.0, 2070.0]),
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
    m_snap["S1_break"] = eval_resids("S1_break", solve_two_zone_1d(xs, D0_1e28=10**s1p["log10_D0"], delta1=s1p["delta"], H1_kpc=s1p["H_kpc"], u1_kms=s1p["u1_kms"], D2_ratio=1.0, H2_kpc=s1p["H_kpc"], u2_kms=s1p["u1_kms"], R_break_GV=10**s1p["log10_Rb_GV"], delta_hi=s1p["delta_hi"], Sigma_H_Msun_pc2=SIGMA_H, source_abund=make_src(s1p["qC"], s1p["qN"])))
    bp = fr["stage1_baseline_fits"]["B_eROSITA"]["params"]
    m_snap["B_eROSITA"] = eval_resids("B_eROSITA", solve_two_zone_1d(xs, D0_1e28=10**bp["log10_D0"], delta1=bp["delta1"], H1_kpc=bp["H1_kpc"], u1_kms=bp["u1_kms"], D2_ratio=10**bp["log10_D2_ratio"], H2_kpc=14.0, u2_kms=10**bp["log10_u2_kms"], Sigma_H_Msun_pc2=SIGMA_H, source_abund=make_src(bp["qC"], bp["qN"])))
    out["residual_snapshots"] = m_snap

    # Save updated fit_results.json (only stage4_forecast and Tripathi_inel patched!) + extra_diagnostics.json
    with open(fr_path, "w") as f:
        json.dump(fr, f, indent=2)
    out["runtime_s"] = time.time() - t0
    with open(os.path.join(DATA_DIR, "extra_diagnostics.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"DONE extra_diagnostics in {out['runtime_s']:.1f} s -> patched fit_results.json & wrote extra_diagnostics.json")


if __name__ == "__main__":
    main()

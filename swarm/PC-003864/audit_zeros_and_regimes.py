#!/usr/bin/env python3
"""
Exact audit of:
  1. Fitted regime classifications for UK DESNZ domestic/buildings benchmarks (MSOA & LTLA)
     across all six estimators and all boundary zones -> results/bottom_up_domestic_regime_audit.csv
  2. Unit-level and city-level zero-value drops (M vs M_pos) across every system, cube, zone,
     and indicator (gridded + bottom-up, including US Vulcan) -> results/zero_value_audit.csv
  3. Full-population (N >= N_min, Y >= 0, no positive filter) vs positive-only (Y > 0)
     classifications using strictly zero-admitting, globally convex, scale-invariant quasi-GLMs
     (Person_QPM [p=1.0] and Tweedie_QGLM [p=1.5]) across all zero-containing indicators,
     including electricity (graced_Power and vulcan_Elec) -> results/zero_admitting_full_pop_summary.csv
  4. Higher-weight Tweedie p-spectrum (p=1.75, 1.85) and Two-Part Hurdle logistic extensive-margin
     elasticity decomposition P(Y > 0 | N) for UK/FR GRACED Total4 and UK/FR/US electricity
     -> results/zero_admitting_p_spectrum_and_hurdle.csv
  5. Deterministic 16-block spatial bootstrap (B=400) for flagged domestic non-linear cells
     -> results/bottom_up_domestic_flagged_bootstrap.csv
  6. Heteroskedastic Gaussian zero-variance collapse diagnostic on zero-inflated Power/Electricity cubes
     -> results/gaussian_zero_singularity_audit.csv
"""
import os, sys, time
import numpy as np
import pandas as pd
from scipy import optimize

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from city_delineation import UrbanSystem
from scaling_models import fit_ln_free, fit_gauss, fit_person_qpm, fit_tweedie_qglm, classify_scaling
from validate_bottom_up import load_uk_msoa_with_energy, load_uk_ltla_with_desnz, load_us_county_with_vulcan

BASE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(BASE, "data")
RES = os.path.join(BASE, "results")
os.makedirs(RES, exist_ok=True)


def run_domestic_regime_audit():
    print("\n================ 1. UK DESNZ DOMESTIC/BUILDINGS REGIME AUDIT ================")
    df_m = pd.concat([
        pd.read_csv(f"{RES}/cube_uk_msoa.csv.gz").query("y_key == 'graced_Residential'"),
        pd.read_csv(f"{RES}/cube_uk_msoa_desnz_energy.csv.gz"),
    ], ignore_index=True)
    df_l = pd.read_csv(f"{RES}/cube_uk_ltla_desnz.csv.gz")

    models = ["LN_OLS", "LN_free", "Gauss_d1", "Gauss_free", "Gamma_GLM", "Person_QPM"]
    rows = []

    for sys_name, df, ykeys, dc in [
        ("UK_MSOA", df_m, ["desnz_msoa_DomGasElec", "desnz_msoa_DomGas", "desnz_msoa_DomElec", "desnz_msoa_AllGas", "graced_Residential"], 125.0),
        ("UK_LTLA", df_l, ["desnz_Domestic_Total", "desnz_Domestic_Direct", "desnz_Buildings_Direct", "graced_Residential"], 125.0),
    ]:
        z2_m = (df["d_min"] >= dc) & df["c_min"].between(0.05, 0.30) & (df["N_min"] >= 50_000)
        z3a_m = (df["d_min"] >= dc) & (df["c_min"] >= 0.50) & (df["N_min"] >= 50_000)
        z3b_m = (df["d_min"] >= dc) & (df["N_min"] <= 10_000)
        z1_m = df["d_min"] < dc
        z4_m = (df["d_min"] >= dc) & ~(z2_m | z3a_m | z3b_m)
        zones = [
            ("FullCube", np.ones(len(df), dtype=bool)),
            ("Z1_SubPercolation", z1_m),
            ("Z2_FunctionalMetro", z2_m),
            ("Z3a_MorphCore_Large", z3a_m),
            ("Z3b_SmallTowns_LowNmin", z3b_m),
            ("Z4_Transition", z4_m),
        ]
        for yk in ykeys:
            for zname, zm in zones:
                sub = df[zm & (df["y_key"] == yk)]
                if len(sub) == 0:
                    continue
                for m in models:
                    vc = sub[f"reg_{m}"].value_counts()
                    n = len(sub)
                    n_sub = int(vc.get("sublinear", 0))
                    n_lin = int(vc.get("linear", 0))
                    n_inc = int(vc.get("inconclusive", 0))
                    n_sup = int(vc.get("superlinear", 0))
                    rows.append({
                        "system": sys_name, "y_key": yk, "zone": zname, "model": m, "n_cells": n,
                        "beta_med": float(sub[f"beta_{m}"].median()),
                        "beta_iqr": float(sub[f"beta_{m}"].quantile(0.75) - sub[f"beta_{m}"].quantile(0.25)),
                        "n_sub": n_sub, "n_lin": n_lin, "n_inc": n_inc, "n_sup": n_sup,
                        "frac_sub": n_sub / n, "frac_lin": n_lin / n, "frac_inc": n_inc / n, "frac_sup": n_sup / n,
                    })
    out = pd.DataFrame(rows)
    out.to_csv(f"{RES}/bottom_up_domestic_regime_audit.csv", index=False)
    # Key printout
    for yk in ["desnz_msoa_DomGasElec", "desnz_Domestic_Total", "desnz_Domestic_Direct", "desnz_Buildings_Direct"]:
        s = out[(out["y_key"] == yk) & (out["zone"].isin(["FullCube", "Z2_FunctionalMetro", "Z3a_MorphCore_Large"]))]
        print(f"\n  {yk}:")
        print(s[["zone", "model", "n_cells", "beta_med", "n_sub", "n_lin", "n_inc", "n_sup"]].to_string(index=False))
    return out


def run_zero_audit_and_full_pop(uk_m, uk_l, fr_c, fr_e, us):
    print("\n================ 2. ZERO-VALUE AUDIT & FULL-POPULATION ZERO-ADMITTING CHECK ================")
    df_uk_m = pd.concat([
        pd.read_csv(f"{RES}/cube_uk_msoa.csv.gz"),
        pd.read_csv(f"{RES}/cube_uk_msoa_desnz_energy.csv.gz"),
    ], ignore_index=True)
    df_uk_l = pd.read_csv(f"{RES}/cube_uk_ltla_desnz.csv.gz")
    df_fr_c = pd.read_csv(f"{RES}/cube_fr_commune.csv.gz")
    df_fr_e = pd.read_csv(f"{RES}/cube_fr_epci.csv.gz")
    df_us_p = pd.read_csv(f"{RES}/cube_us_county.csv.gz")
    df_us_v = pd.read_csv(f"{RES}/cube_us_county_vulcan.csv.gz")
    df_us = pd.concat([df_us_p, df_us_v], ignore_index=True)

    # Part A: Complete unit-level + city-level zero audit across ALL cubes
    c_grid = [0.01, 0.03, 0.05, 0.10, 0.15, 0.20, 0.30, 0.40, 0.50, 0.70, 1.00]
    n_grid = [1_000, 5_000, 10_000, 20_000, 50_000, 100_000, 200_000]
    c_ltla = [0.01, 0.05, 0.10, 0.15, 0.20, 0.30, 0.40, 0.50, 0.70, 1.00]
    n_ltla = [5_000, 10_000, 20_000, 50_000, 100_000, 200_000]

    cube_specs = [
        ("UK_MSOA", uk_m, df_uk_m, 125.0,
         [25, 50, 100, 150, 200, 300, 400, 500, 750, 1000, 1500, 2000, 3000, 4000], c_grid, n_grid),
        ("UK_LTLA", uk_l, df_uk_l, 125.0,
         [25, 50, 100, 150, 200, 300, 400, 500, 750, 1000, 1500, 2000], c_ltla, n_ltla),
        ("FR_Commune", fr_c, df_fr_c, 40.0,
         [15, 25, 50, 100, 150, 200, 300, 400, 500, 750, 1000, 1500, 2000, 3000], c_grid, n_grid),
        ("FR_EPCI", fr_e, df_fr_e, 40.0,
         [15, 25, 40, 50, 75, 100, 150, 200, 300, 400, 500, 750, 1000], c_ltla, n_ltla),
        ("US_County", us, df_us, 35.0,
         [5, 10, 15, 25, 40, 50, 75, 100, 150, 200, 300, 400, 500, 750, 1000], c_grid, n_grid),
    ]

    audit_rows = []
    affected_specs = []
    for sys_name, sys_obj, df_cube, dc, d_g, c_g, n_g in cube_specs:
        # Total cells with M >= 20 (from any always-positive indicator in this cube)
        ref_yk = df_cube["y_key"].value_counts().idxmax()
        n_cells_all = int((df_cube["y_key"] == ref_yk).sum())
        affected_yks = []
        for yk in sorted(df_cube["y_key"].unique()):
            sub = df_cube[df_cube["y_key"] == yk]
            y_unit = sys_obj.emissions[yk]
            n_u_zero = int((y_unit <= 0).sum())
            drop = sub["M"] - sub["M_pos"]
            n_drop_cells = int((drop > 0).sum())
            n_omitted_cells = n_cells_all - len(sub)
            z2 = sub[(sub["d_min"] >= dc) & sub["c_min"].between(0.05, 0.30) & (sub["N_min"] >= 50_000)]
            z3a = sub[(sub["d_min"] >= dc) & (sub["c_min"] >= 0.50) & (sub["N_min"] >= 50_000)]
            z3b = sub[(sub["d_min"] >= dc) & (sub["N_min"] <= 10_000)]
            audit_rows.append({
                "system": sys_name, "y_key": yk, "U_units": sys_obj.U,
                "unit_zeros": n_u_zero, "unit_zero_frac": n_u_zero / sys_obj.U,
                "n_cells_Mge20": n_cells_all, "n_cells_Mposge20": len(sub),
                "n_cells_omitted_Mposlt20": n_omitted_cells,
                "n_cells_with_drops": n_drop_cells,
                "frac_cells_with_drops": n_drop_cells / len(sub),
                "max_cities_dropped": int(drop.max()),
                "max_frac_dropped": float((drop / sub["M"]).max()),
                "med_dropped_when_pos": float(drop[drop > 0].median()) if n_drop_cells > 0 else 0.0,
                "z2_n_cells_pos": len(z2),
                "z2_cells_with_drops": int(((z2["M"] - z2["M_pos"]) > 0).sum()),
                "z2_max_dropped": int((z2["M"] - z2["M_pos"]).max()) if len(z2) else 0,
                "z3a_n_cells_pos": len(z3a),
                "z3a_cells_with_drops": int(((z3a["M"] - z3a["M_pos"]) > 0).sum()),
                "z3b_n_cells_pos": len(z3b),
                "z3b_cells_with_drops": int(((z3b["M"] - z3b["M_pos"]) > 0).sum()),
            })
            if n_drop_cells > 0 or n_omitted_cells > 0:
                affected_yks.append(yk)
        if affected_yks:
            affected_specs.append((sys_name, sys_obj, df_cube, dc, d_g, c_g, n_g, affected_yks))

    df_audit = pd.DataFrame(audit_rows)
    df_audit.to_csv(f"{RES}/zero_value_audit.csv", index=False)
    print("Saved results/zero_value_audit.csv:")
    print(df_audit[df_audit["n_cells_with_drops"] > 0][
        ["system", "y_key", "unit_zeros", "n_cells_Mposge20", "n_cells_with_drops", "max_cities_dropped", "max_frac_dropped", "z2_cells_with_drops"]
    ].to_string(index=False))

    # Part B: Full-population (Y >= 0) vs positive-only (Y > 0) checks with Person_QPM & Tweedie_QGLM (p=1.5)
    # plus Gaussian zero-variance singularity check on zero-containing cells.
    def fit_tw(N, Y):
        r0 = fit_tweedie_qglm(N, Y, p=1.5, fixed_beta=None)
        r1 = fit_tweedie_qglm(N, Y, p=1.5, fixed_beta=1.0)
        db = (r1["qdev"] - r0["qdev"]) / max(r0["phi"], 1e-12) - np.log(r0["M"])
        return r0["beta"], classify_scaling(r0["beta"], r0["se_robust"], db)

    def fit_qp(N, Y):
        r0 = fit_person_qpm(N, Y, fixed_beta=None)
        r1 = fit_person_qpm(N, Y, fixed_beta=1.0)
        db = (r1["qdev"] - r0["qdev"]) / max(r0["phi_qp"], 1e-12) - np.log(r0["M"])
        return r0["beta"], classify_scaling(r0["beta"], r0["se_robust"], db)

    cell_rows = []
    for sys_name, sys_obj, df_cube, dc, d_g, c_g, n_g, yks in affected_specs:
        print(f"  Evaluating full-pop zero-admitting models for {sys_name} ({len(yks)} indicators)...", flush=True)
        for d_min in d_g:
            cs = sys_obj.build_density_cores(d_min)
            if cs is None:
                continue
            for c_min in c_g:
                base = sys_obj.delineate(cs, c_min, y_key=yks[0])
                N_all = base["N"]
                assign = base["assign"]; valid = assign >= 0; av = assign[valid]; nc = cs["n_cores"]
                ys = {yk: np.bincount(av, weights=sys_obj.emissions[yk][valid], minlength=nc) for yk in yks}
                for n_min in n_g:
                    idx = np.where(N_all >= n_min)[0]
                    if len(idx) < 20:
                        continue
                    N = N_all[idx]
                    if np.var(np.log(N)) < 1e-6:
                        continue
                    M = len(N)
                    is_z2 = (d_min >= dc) and (0.05 <= c_min <= 0.30) and (n_min >= 50_000)
                    is_z3a = (d_min >= dc) and (c_min >= 0.50) and (n_min >= 50_000)
                    is_z3b = (d_min >= dc) and (n_min <= 10_000)
                    for yk in yks:
                        Y = ys[yk][idx]
                        pos = Y > 0
                        M_pos = int(pos.sum())
                        if Y.sum() <= 0 or M_pos < 2:
                            continue
                        bt_a, rt_a = fit_tw(N, Y)
                        bp_a, rp_a = fit_qp(N, Y)
                        if M == M_pos:
                            bt_p, rt_p, bp_p, rp_p, has_pos = bt_a, rt_a, bp_a, rp_a, True
                        elif M_pos >= 20:
                            bt_p, rt_p = fit_tw(N[pos], Y[pos])
                            bp_p, rp_p = fit_qp(N[pos], Y[pos])
                            has_pos = True
                        else:
                            bt_p, rt_p, bp_p, rp_p, has_pos = np.nan, "", np.nan, "", False
                        cell_rows.append({
                            "system": sys_name, "y_key": yk, "d_min": d_min, "c_min": c_min, "N_min": n_min,
                            "is_z2": is_z2, "is_z3a": is_z3a, "is_z3b": is_z3b,
                            "M": M, "M_pos": M_pos, "n_zero": M - M_pos, "has_pos": has_pos,
                            "beta_tw_pos": bt_p, "reg_tw_pos": rt_p, "beta_tw_all": bt_a, "reg_tw_all": rt_a,
                            "beta_qp_pos": bp_p, "reg_qp_pos": rp_p, "beta_qp_all": bp_a, "reg_qp_all": rp_a,
                        })

    df_cells = pd.DataFrame(cell_rows)
    sum_rows = []
    for (sys_name, yk), sub in df_cells.groupby(["system", "y_key"], sort=False):
        scopes = [("FullCube", sub), ("Z2_FunctionalMetro", sub[sub["is_z2"]])]
        if "Power" in yk or "Elec" in yk:
            scopes += [("Z3a_MorphCore_Large", sub[sub["is_z3a"]]), ("Z3b_SmallTowns_LowNmin", sub[sub["is_z3b"]])]
        for sc_name, sc in scopes:
            if len(sc) == 0:
                continue
            sc_p = sc[sc["has_pos"]]
            for model_name, bpre, rpre in [("Person_QPM", "beta_qp", "reg_qp"), ("Tweedie_p1.5", "beta_tw", "reg_tw")]:
                bp, ba = sc_p[f"{bpre}_pos"], sc[f"{bpre}_all"]
                rp, ra = sc_p[f"{rpre}_pos"], sc[f"{rpre}_all"]
                diff = sc_p[f"{bpre}_all"] - sc_p[f"{bpre}_pos"]
                agree = float((sc_p[f"{rpre}_all"] == sc_p[f"{rpre}_pos"]).mean())
                sum_rows.append({
                    "system": sys_name, "y_key": yk, "scope": sc_name, "model": model_name,
                    "n_all": len(sc), "n_pos": len(sc_p), "n_with_zeros": int((sc["n_zero"] > 0).sum()),
                    "beta_pos_med": float(bp.median()), "beta_all_med": float(ba.median()),
                    "d_beta_med": float(diff.median()), "d_beta_max_abs": float(diff.abs().max()),
                    "pos_sub": float((rp == "sublinear").mean()),
                    "pos_lin": float((rp == "linear").mean()),
                    "pos_sup": float((rp == "superlinear").mean()),
                    "all_sub": float((ra == "sublinear").mean()),
                    "all_lin": float((ra == "linear").mean()),
                    "all_sup": float((ra == "superlinear").mean()),
                    "regime_agree": agree,
                })
    df_sum = pd.DataFrame(sum_rows)
    df_sum.to_csv(f"{RES}/zero_admitting_full_pop_summary.csv", index=False)
    print(f"Saved results/zero_admitting_full_pop_summary.csv ({len(df_sum)} rows)")
    return df_audit, df_sum


def run_tweedie_p_spectrum_and_hurdle(uk_m, fr_c, us):
    print("\n================ 3. TWEEDIE p-SPECTRUM (p=1.75, 1.85) & HURDLE DECOMPOSITION ================")
    def fit_logistic_presence(N, Y):
        ybin = (Y > 0).astype(np.float64)
        if ybin.mean() == 1.0 or ybin.mean() == 0.0:
            return np.nan, 0.0, float(ybin.mean()), 0.0
        lnN = np.log(N)
        z = lnN - lnN.mean()
        def nll_grad(th):
            g0, g1 = th
            eta = np.clip(g0 + g1 * z, -30.0, 30.0)
            p = 1.0 / (1.0 + np.exp(-eta))
            nll = -float(np.sum(ybin * np.log(np.maximum(p, 1e-15)) + (1.0 - ybin) * np.log(np.maximum(1.0 - p, 1e-15)))) + 1e-6 * (g0 * g0 + g1 * g1)
            g = np.array([float(np.sum(p - ybin)) + 2e-6 * g0, float(np.dot(p - ybin, z)) + 2e-6 * g1])
            return nll, g
        res = optimize.minimize(nll_grad, np.array([np.log(ybin.mean() / (1.0 - ybin.mean())), 0.5]), jac=True, method="L-BFGS-B")
        g0, g1 = res.x
        p_hat = 1.0 / (1.0 + np.exp(-np.clip(g0 + g1 * z, -30.0, 30.0)))
        return float(g1), float(np.mean(g1 * (1.0 - p_hat))), float(ybin.mean()), float(np.average(g1 * (1.0 - p_hat), weights=N))

    def tw_pair(N, Y, p):
        r0 = fit_tweedie_qglm(N, Y, p=p, fixed_beta=None)
        r1 = fit_tweedie_qglm(N, Y, p=p, fixed_beta=1.0)
        db = (r1["qdev"] - r0["qdev"]) / max(r0["phi"], 1e-12) - np.log(r0["M"])
        return r0["beta"], classify_scaling(r0["beta"], r0["se_robust"], db)

    c_grid = [0.01, 0.03, 0.05, 0.10, 0.15, 0.20, 0.30, 0.40, 0.50, 0.70, 1.00]
    n_grid = [1_000, 5_000, 10_000, 20_000, 50_000, 100_000, 200_000]
    specs = [
        ("UK_MSOA", uk_m, 125.0, [25, 50, 100, 150, 200, 300, 400, 500, 750, 1000, 1500, 2000, 3000, 4000], ["graced_Total4", "graced_Power"]),
        ("FR_Commune", fr_c, 40.0, [15, 25, 50, 100, 150, 200, 300, 400, 500, 750, 1000, 1500, 2000, 3000], ["graced_Total4", "graced_Power"]),
        ("US_County", us, 35.0, [5, 10, 15, 25, 40, 50, 75, 100, 150, 200, 300, 400, 500, 750, 1000], ["graced_Power", "vulcan_Elec"]),
    ]

    cell_rows = []
    for sys_name, sys_obj, dc, d_g, yks in specs:
        for d_min in d_g:
            cs = sys_obj.build_density_cores(d_min)
            if cs is None:
                continue
            for c_min in c_grid:
                base = sys_obj.delineate(cs, c_min, y_key=yks[0])
                N_all = base["N"]
                assign = base["assign"]; valid = assign >= 0; av = assign[valid]; nc = cs["n_cores"]
                ys = {yk: np.bincount(av, weights=sys_obj.emissions[yk][valid], minlength=nc) for yk in yks}
                for n_min in n_grid:
                    idx = np.where(N_all >= n_min)[0]
                    if len(idx) < 20:
                        continue
                    N = N_all[idx]
                    if np.var(np.log(N)) < 1e-6:
                        continue
                    M = len(N)
                    is_z2 = (d_min >= dc) and (0.05 <= c_min <= 0.30) and (n_min >= 50_000)
                    for yk in yks:
                        Y = ys[yk][idx]
                        pos = Y > 0
                        M_pos = int(pos.sum())
                        if Y.sum() <= 0 or M_pos < 2:
                            continue
                        b175_a, r175_a = tw_pair(N, Y, 1.75)
                        b185_a, r185_a = tw_pair(N, Y, 1.85)
                        if M == M_pos:
                            b175_p, r175_p, b185_p, r185_p, has_pos = b175_a, r175_a, b185_a, r185_a, True
                        elif M_pos >= 20:
                            b175_p, r175_p = tw_pair(N[pos], Y[pos], 1.75)
                            b185_p, r185_p = tw_pair(N[pos], Y[pos], 1.85)
                            has_pos = True
                        else:
                            b175_p, r175_p, b185_p, r185_p, has_pos = np.nan, "", np.nan, "", False
                        g1, bext_mean, p_pos, bext_wN = fit_logistic_presence(N, Y)
                        cell_rows.append({
                            "system": sys_name, "y_key": yk, "is_z2": is_z2, "has_pos": has_pos,
                            "p_pos": p_pos, "beta_ext_mean": bext_mean, "beta_ext_wN": bext_wN,
                            "b175_pos": b175_p, "r175_pos": r175_p, "b175_all": b175_a, "r175_all": r175_a,
                            "b185_pos": b185_p, "r185_pos": r185_p, "b185_all": b185_a, "r185_all": r185_a,
                        })
    df_c = pd.DataFrame(cell_rows)
    out_rows = []
    for (sys_name, yk), sub in df_c.groupby(["system", "y_key"], sort=False):
        for sc_name, sc in [("FullCube", sub), ("Z2_FunctionalMetro", sub[sub["is_z2"]])]:
            sc_p = sc[sc["has_pos"]]
            for p_val, col in [(1.75, "175"), (1.85, "185")]:
                bp, ba = sc_p[f"b{col}_pos"], sc[f"b{col}_all"]
                rp, ra = sc_p[f"r{col}_pos"], sc[f"r{col}_all"]
                diff = sc_p[f"b{col}_all"] - sc_p[f"b{col}_pos"]
                out_rows.append({
                    "system": sys_name, "y_key": yk, "scope": sc_name, "tweedie_p": p_val,
                    "n_all": len(sc), "n_pos": len(sc_p),
                    "p_pos_med": float(sc["p_pos"].median()), "p_pos_min": float(sc["p_pos"].min()),
                    "hurdle_beta_ext_mean_med": float(sc["beta_ext_mean"].median()),
                    "hurdle_beta_ext_wN_med": float(sc["beta_ext_wN"].median()),
                    "beta_pos_med": float(bp.median()), "beta_all_med": float(ba.median()),
                    "d_beta_med": float(diff.median()), "d_beta_max_abs": float(diff.abs().max()),
                    "pos_sub": float((rp == "sublinear").mean()), "pos_lin": float((rp == "linear").mean()), "pos_sup": float((rp == "superlinear").mean()),
                    "all_sub": float((ra == "sublinear").mean()), "all_lin": float((ra == "linear").mean()), "all_sup": float((ra == "superlinear").mean()),
                    "regime_agree": float((sc_p[f"r{col}_all"] == sc_p[f"r{col}_pos"]).mean()),
                })
    df_out = pd.DataFrame(out_rows)
    df_out.to_csv(f"{RES}/zero_admitting_p_spectrum_and_hurdle.csv", index=False)
    print(f"Saved results/zero_admitting_p_spectrum_and_hurdle.csv ({len(df_out)} rows)")
    return df_out


def run_domestic_flagged_bootstrap(uk_m, uk_l):
    print("\n================ 4. FLAGGED DOMESTIC NON-LINEAR CELLS: 16-BLOCK SPATIAL BOOTSTRAP ================")
    rng = np.random.default_rng(2026)
    B = 400
    targets = [
        ("UK_MSOA", uk_m, "desnz_msoa_DomGasElec", "LN_free", 200, 0.05, 50_000, "Z2_FunctionalMetro"),
        ("UK_MSOA", uk_m, "desnz_msoa_DomGasElec", "LN_free", 200, 0.10, 50_000, "Z2_FunctionalMetro"),
        ("UK_MSOA", uk_m, "desnz_msoa_DomGasElec", "LN_free", 300, 0.10, 50_000, "Z2_FunctionalMetro"),
        ("UK_LTLA", uk_l, "desnz_Domestic_Total", "Person_QPM", 1500, 0.01, 5_000, "Z3b_SmallTowns_LowNmin"),
        ("UK_LTLA", uk_l, "desnz_Domestic_Total", "Person_QPM", 1500, 0.01, 10_000, "Z3b_SmallTowns_LowNmin"),
        ("UK_LTLA", uk_l, "desnz_Domestic_Total", "Person_QPM", 1500, 0.01, 20_000, "Z4_Transition"),
        ("UK_LTLA", uk_l, "desnz_Domestic_Total", "Person_QPM", 1500, 0.01, 50_000, "Z4_Transition"),
        ("UK_LTLA", uk_l, "desnz_Domestic_Total", "Person_QPM", 1500, 0.01, 100_000, "Z4_Transition"),
        ("UK_LTLA", uk_l, "desnz_Domestic_Total", "Person_QPM", 1500, 0.01, 200_000, "Z4_Transition"),
    ]
    rows = []
    for sys_name, sys_obj, yk, model_name, d0, c0, n0, zone in targets:
        cs = sys_obj.build_density_cores(d0)
        res = sys_obj.delineate(cs, c0, y_key=yk)
        assign = res["assign"]; valid = assign >= 0; nc = cs["n_cores"]
        clon = np.bincount(assign[valid], weights=sys_obj.lon[valid] * sys_obj.pop[valid], minlength=nc) / np.maximum(res["N"], 1.0)
        clat = np.bincount(assign[valid], weights=sys_obj.lat[valid] * sys_obj.pop[valid], minlength=nc) / np.maximum(res["N"], 1.0)
        m = (res["N"] >= n0) & (res["Y"] > 0)
        N, Y, lon_c, lat_c = res["N"][m], res["Y"][m], clon[m], clat[m]
        M = len(N)
        bx = np.digitize(lon_c, np.quantile(lon_c, [0.25, 0.5, 0.75]))
        by = np.digitize(lat_c, np.quantile(lat_c, [0.25, 0.5, 0.75]))
        blk = bx * 4 + by
        blk_indices = [np.where(blk == b)[0] for b in np.unique(blk)]
        fit_fn = fit_ln_free if model_name == "LN_free" else fit_person_qpm
        f0 = fit_fn(N, Y)
        boots = []
        for _ in range(B):
            sb = rng.integers(0, len(blk_indices), len(blk_indices))
            jj = np.concatenate([blk_indices[b] for b in sb])
            boots.append(fit_fn(N[jj], Y[jj])["beta"])
        boots = np.asarray(boots, dtype=np.float64)
        ci_lo, ci_hi = float(np.quantile(boots, 0.025)), float(np.quantile(boots, 0.975))
        rows.append({
            "system": sys_name, "y_key": yk, "model": model_name, "zone": zone,
            "d_min": d0, "c_min": c0, "N_min": n0, "M": M,
            "beta": float(f0["beta"]), "se_asym": float(f0["se"]),
            "se_block_boot": float(np.std(boots)),
            "ci95_block_lo": ci_lo, "ci95_block_hi": ci_hi,
            "includes_1": bool(ci_lo <= 1.0 <= ci_hi),
        })
    df_b = pd.DataFrame(rows)
    df_b.to_csv(f"{RES}/bottom_up_domestic_flagged_bootstrap.csv", index=False)
    print(df_b[["system", "y_key", "model", "d_min", "c_min", "N_min", "M", "beta", "ci95_block_lo", "ci95_block_hi", "includes_1"]].to_string(index=False))
    return df_b


def run_gaussian_zero_singularity_audit(uk_m, fr_c, us):
    print("\n================ 5. GAUSSIAN ZERO-VARIANCE COLLAPSE DIAGNOSTIC ================")
    c_grid = [0.01, 0.03, 0.05, 0.10, 0.15, 0.20, 0.30, 0.40, 0.50, 0.70, 1.00]
    n_grid = [1_000, 5_000, 10_000, 20_000, 50_000, 100_000, 200_000]
    specs = [
        ("UK_MSOA", uk_m, [25, 50, 100, 150, 200, 300, 400, 500, 750, 1000, 1500, 2000, 3000, 4000], ["graced_Power"]),
        ("FR_Commune", fr_c, [15, 25, 50, 100, 150, 200, 300, 400, 500, 750, 1000, 1500, 2000, 3000], ["graced_Power"]),
        ("US_County", us, [5, 10, 15, 25, 40, 50, 75, 100, 150, 200, 300, 400, 500, 750, 1000], ["graced_Power", "vulcan_Elec"]),
    ]
    rows = []
    for sys_name, sys_obj, d_g, yks in specs:
        for yk in yks:
            n_all_zero, n_eval, g1_hit5_all, g1_hit5, g1_gt2, g1_div05, gf_hit5, gf_div05 = 0, 0, 0, 0, 0, 0, 0, 0
            g1_max, gf_max = 0.0, 0.0
            for d_min in d_g:
                cs = sys_obj.build_density_cores(d_min)
                if cs is None:
                    continue
                for c_min in c_grid:
                    base = sys_obj.delineate(cs, c_min, y_key=yk)
                    N_all, Y_all = base["N"], base["Y"]
                    for n_min in n_grid:
                        idx = np.where(N_all >= n_min)[0]
                        if len(idx) < 20:
                            continue
                        N, Y = N_all[idx], Y_all[idx]
                        pos = Y > 0
                        if np.var(np.log(N)) < 1e-6 or pos.all() or int(pos.sum()) < 2:
                            continue
                        n_all_zero += 1
                        g1_a = fit_gauss(N, Y, fixed_delta=1.0)["beta"]
                        if g1_a >= 4.99:
                            g1_hit5_all += 1
                        if g1_a > 2.0:
                            g1_gt2 += 1
                        g1_max = max(g1_max, g1_a)
                        if int(pos.sum()) < 20:
                            continue
                        n_eval += 1
                        g1_p = fit_gauss(N[pos], Y[pos], fixed_delta=1.0)["beta"]
                        gf_a = fit_gauss(N, Y, fixed_delta=None)["beta"]
                        gf_p = fit_gauss(N[pos], Y[pos], fixed_delta=None)["beta"]
                        if g1_a >= 4.99:
                            g1_hit5 += 1
                        if abs(g1_a - g1_p) > 0.5:
                            g1_div05 += 1
                        if gf_a >= 4.99:
                            gf_hit5 += 1
                        if abs(gf_a - gf_p) > 0.5:
                            gf_div05 += 1
                        gf_max = max(gf_max, abs(gf_a - gf_p))
            rows.append({
                "system": sys_name, "y_key": yk,
                "n_zero_cells_all": n_all_zero, "n_zero_cells_with_Mposge20": n_eval,
                "gauss_d1_hit_upper5_all": g1_hit5_all, "gauss_d1_hit_upper5_Mposge20": g1_hit5,
                "gauss_d1_gt_2p0": g1_gt2, "gauss_d1_abs_diff_gt_0p5": g1_div05,
                "gauss_free_hit_upper5": gf_hit5, "gauss_free_abs_diff_gt_0p5": gf_div05,
                "gauss_d1_max_beta": g1_max, "gauss_free_max_abs_diff": gf_max,
            })
    df_g = pd.DataFrame(rows)
    df_g.to_csv(f"{RES}/gaussian_zero_singularity_audit.csv", index=False)
    print(df_g.to_string(index=False))
    print(f"  TOTAL Gauss_d1 hit beta=5.0 (all): {df_g['gauss_d1_hit_upper5_all'].sum()} | "
          f"Gauss_d1 >2.0: {df_g['gauss_d1_gt_2p0'].sum()} | "
          f"Gauss_d1 |db|>0.5: {df_g['gauss_d1_abs_diff_gt_0p5'].sum()} | "
          f"Gauss_free |db|>0.5: {df_g['gauss_free_abs_diff_gt_0p5'].sum()}")
    return df_g


if __name__ == "__main__":
    t0 = time.time()
    run_domestic_regime_audit()
    uk_m = load_uk_msoa_with_energy()
    uk_l = load_uk_ltla_with_desnz()
    fr_c = UrbanSystem.from_npz("FR_Commune", f"{DATA}/fr_commune.npz")
    fr_e = fr_c.coarsen("FR_EPCI")
    us = load_us_county_with_vulcan()
    run_zero_audit_and_full_pop(uk_m, uk_l, fr_c, fr_e, us)
    run_tweedie_p_spectrum_and_hurdle(uk_m, fr_c, us)
    run_domestic_flagged_bootstrap(uk_m, uk_l)
    run_gaussian_zero_singularity_audit(uk_m, fr_c, us)
    print(f"\n[DONE] Zero-value & regime audits completed in {time.time() - t0:.1f}s")

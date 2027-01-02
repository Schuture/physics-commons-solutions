#!/usr/bin/env python3
"""
Bottom-up locally resolved 2021 CO2 and metered energy validation for PC-003864.

Compares the proxy-based gridded emissions products (ODIAC v2024 1 km nighttime-lights/CARMA
and GRACED 2021 0.1 deg EDGAR/Carbon-Monitor) against three bottom-up locally resolved 2021
datasets:
  1. UK DESNZ Local Authority and Regional GHG Emissions (2005-2021 CSV, 331 England & Wales
     LTLAs: metered gas/electricity consumption, DfT link-level road traffic counts, UK-ETS/PI
     industrial installations) against the UK_LTLA 3D boundary cube.
  2. UK DESNZ Sub-national MSOA Metered Gas & Electricity Consumption (2021, all 7,264
     England & Wales MSOAs) against the primary UK_MSOA 3D boundary cube.
  3. US Vulcan v4.0 County Annual Fossil Fuel CO2 (2021, 3,108 Contiguous US Counties:
     EPA NEI/CEMS continuous monitoring, FHWA HPMS/MOVES onroad traffic, EIA/Census building
     stock & fuel mix) against the full US_County 3D boundary cube.

Outputs compact summary tables to results/:
  - bottom_up_unit_audit.csv
  - cube_uk_ltla_desnz.csv.gz
  - cube_uk_msoa_desnz_energy.csv.gz
  - cube_us_county_vulcan.csv.gz
  - bottom_up_cube_summary.csv
  - bottom_up_msoa_summary.csv
  - bottom_up_cell_agreement.csv
  - bottom_up_estimator_shift.csv
  - bottom_up_cross_inventory_transfer.csv
  - bottom_up_direct_transfer.csv
  - bottom_up_zero_shot_transfer.csv
  - bottom_up_grid_convergence.csv (with --fine)
  - bottom_up_bootstrap_uncertainty.csv
"""
import os, sys, time
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from city_delineation import UrbanSystem
from scaling_models import fit_all_models, fit_ln_ols, fit_ln_free, fit_gamma_glm, fit_person_qpm
from run_boundary_cube import run_grid_for_system
from predictive_theory import compute_exact_geometry_and_estimator_terms
from cross_system_and_regimes import add_weighted_geometry, A0_GRID

BASE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(BASE, "data")
RES = os.path.join(BASE, "results")
os.makedirs(RES, exist_ok=True)


def load_uk_msoa_with_energy():
    uk_msoa = UrbanSystem.from_npz("UK_MSOA", f"{DATA}/uk_msoa.npz")
    df_m = pd.read_csv(f"{DATA}/uk_msoa_desnz_energy_2021.csv").set_index("msoa_code")
    for col in df_m.columns:
        uk_msoa.emissions[col] = df_m.loc[uk_msoa.codes, col].to_numpy(dtype=np.float64)
    return uk_msoa


def load_uk_ltla_with_desnz():
    uk_ltla = UrbanSystem.from_npz("UK_MSOA", f"{DATA}/uk_msoa.npz").coarsen("UK_LTLA")
    df_d = pd.read_csv(f"{DATA}/uk_ltla_desnz_2021.csv").set_index("ltla_name")
    for col in df_d.columns:
        uk_ltla.emissions[col] = df_d.loc[uk_ltla.codes, col].to_numpy(dtype=np.float64)
    return uk_ltla


def load_us_county_with_vulcan():
    us = UrbanSystem.from_npz("US_County", f"{DATA}/us_county.npz")
    df_v = pd.read_csv(f"{DATA}/us_county_vulcan_2021.csv", dtype={"geoid": str}).set_index("geoid")
    for col in df_v.columns:
        us.emissions[col] = df_v.loc[us.codes, col].to_numpy(dtype=np.float64)
    return us


def run_unit_audit(uk_msoa, uk_ltla, us):
    print("\n================ 1. BOTTOM-UP UNIT-LEVEL AUDIT ================")
    rows = []
    uk_msoa_pairs = [
        ("graced_Residential", "desnz_msoa_DomGas"),
        ("graced_Residential", "desnz_msoa_DomElec"),
        ("graced_Residential", "desnz_msoa_DomGasElec"),
        ("graced_Residential", "desnz_msoa_AllGas"),
    ]
    uk_pairs = [
        ("odiac_annual", "desnz_Total_exLULUCF"),
        ("odiac_annual", "desnz_DirectFuel"),
        ("graced_Total4", "desnz_Total_exLULUCF"),
        ("graced_Total4", "desnz_DirectFuel"),
        ("graced_GroundTransport", "desnz_RoadTransport"),
        ("graced_Residential", "desnz_Domestic_Direct"),
        ("graced_Residential", "desnz_Buildings_Direct"),
        ("graced_Residential", "desnz_Domestic_Total"),
        ("graced_Industry", "desnz_Industry_Direct"),
    ]
    us_pairs = [
        ("odiac_annual", "vulcan_Total"),
        ("graced_Total4", "vulcan_Total"),
        ("graced_Total4", "vulcan_Total4"),
        ("graced_GroundTransport", "vulcan_Onroad"),
        ("graced_Residential", "vulcan_Res"),
        ("graced_Residential", "vulcan_ResCom"),
        ("graced_Industry", "vulcan_IndCmt"),
        ("graced_Power", "vulcan_Elec"),
    ]

    def micro_stats(sys_obj, yk):
        y = sys_obj.emissions[yk]
        m = (sys_obj.pop > 0) & (sys_obj.area_km2 > 0) & (y > 0)
        lr = np.log(sys_obj.density[m])
        le = np.log(y[m] / sys_obj.pop[m])
        w = sys_obj.pop[m]
        mr = np.average(lr, weights=w)
        me = np.average(le, weights=w)
        g = float(np.average((lr - mr) * (le - me), weights=w) / np.average((lr - mr) ** 2, weights=w))
        return float(y.sum() * 44.0 / 12.0 / 1e6), int(np.sum(y <= 0)), g, float(np.std(le))

    for sys_name, sys_obj, pairs in [
        ("UK_MSOA", uk_msoa, uk_msoa_pairs),
        ("UK_LTLA", uk_ltla, uk_pairs),
        ("US_County", us, us_pairs),
    ]:
        print(f"\n--- {sys_name} (U={sys_obj.U}) ---")
        for kp, kb in pairs:
            mt_p, z_p, gp, sp = micro_stats(sys_obj, kp)
            mt_b, z_b, gb, sb = micro_stats(sys_obj, kb)
            yp, yb = sys_obj.emissions[kp], sys_obj.emissions[kb]
            m = (sys_obj.pop > 0) & (yp > 0) & (yb > 0)
            r_lne = float(np.corrcoef(np.log(yp[m] / sys_obj.pop[m]), np.log(yb[m] / sys_obj.pop[m]))[0, 1])
            r_lnY = float(np.corrcoef(np.log(yp[m]), np.log(yb[m]))[0, 1])
            rows.append({
                "system": sys_name, "proxy_key": kp, "bottomup_key": kb, "n_pos_both": int(m.sum()),
                "proxy_MtCO2": mt_p, "bottomup_MtCO2": mt_b,
                "proxy_zeros": z_p, "bottomup_zeros": z_b,
                "proxy_gamma_micro": gp, "bottomup_gamma_micro": gb,
                "proxy_std_lne": sp, "bottomup_std_lne": sb,
                "r_lne": r_lne, "r_lnY": r_lnY,
            })
            print(f"  {kp:22s} vs {kb:22s}: r(ln e)={r_lne:+.3f} | "
                  f"gamma({gp:+.3f} vs {gb:+.3f}) | std({sp:.3f} vs {sb:.3f}) | MtCO2({mt_p:.1f} vs {mt_b:.1f})")
    df_out = pd.DataFrame(rows)
    df_out.to_csv(f"{RES}/bottom_up_unit_audit.csv", index=False)
    return df_out


def run_cubes_and_comparisons(uk_msoa, uk_ltla, us, reuse_existing=False):
    print("\n================ 2. BOTTOM-UP 3D BOUNDARY CUBES ================")
    uk_cube_path = f"{RES}/cube_uk_ltla_desnz.csv.gz"
    uk_msoa_cube_path = f"{RES}/cube_uk_msoa_desnz_energy.csv.gz"
    us_cube_path = f"{RES}/cube_us_county_vulcan.csv.gz"

    uk_keys = [
        "odiac_annual", "graced_Total4", "graced_GroundTransport", "graced_Residential", "graced_Industry",
        "desnz_Total_exLULUCF", "desnz_DirectFuel", "desnz_ScopeLA",
        "desnz_Domestic_Total", "desnz_Domestic_Direct", "desnz_Buildings_Direct",
        "desnz_RoadTransport", "desnz_Industry_Direct",
    ]
    uk_msoa_keys = [
        "desnz_msoa_DomGas", "desnz_msoa_DomElec", "desnz_msoa_DomGasElec", "desnz_msoa_AllGas",
    ]
    us_v_keys = [
        "vulcan_Total", "vulcan_Total4", "vulcan_Onroad",
        "vulcan_Res", "vulcan_ResCom", "vulcan_IndCmt", "vulcan_Elec",
    ]

    if reuse_existing and os.path.exists(uk_cube_path):
        print(f"  Reusing {uk_cube_path}")
        df_uk = pd.read_csv(uk_cube_path)
    else:
        c_grid_ltla = [0.01, 0.05, 0.10, 0.15, 0.20, 0.30, 0.40, 0.50, 0.70, 1.00]
        n_grid_ltla = [5_000, 10_000, 20_000, 50_000, 100_000, 200_000]
        d_ltla = [25, 50, 100, 150, 200, 300, 400, 500, 750, 1000, 1500, 2000]
        df_uk = run_grid_for_system(
            uk_ltla, d_ltla, c_grid_ltla, n_grid_ltla,
            y_keys=uk_keys, min_cities=20, compute_no_top1=False, label="UK_LTLA_desnz",
        )
        df_uk.to_csv(uk_cube_path, index=False)

    if reuse_existing and os.path.exists(uk_msoa_cube_path):
        print(f"  Reusing {uk_msoa_cube_path}")
        df_uk_m = pd.read_csv(uk_msoa_cube_path)
    else:
        d_uk = [25, 50, 100, 150, 200, 300, 400, 500, 750, 1000, 1500, 2000, 3000, 4000]
        c_grid = [0.01, 0.03, 0.05, 0.10, 0.15, 0.20, 0.30, 0.40, 0.50, 0.70, 1.00]
        n_grid = [1_000, 5_000, 10_000, 20_000, 50_000, 100_000, 200_000]
        df_uk_m = run_grid_for_system(
            uk_msoa, d_uk, c_grid, n_grid,
            y_keys=uk_msoa_keys, min_cities=20, compute_no_top1=False, label="UK_MSOA_desnz",
        )
        df_uk_m.to_csv(uk_msoa_cube_path, index=False)

    if reuse_existing and os.path.exists(us_cube_path):
        print(f"  Reusing {us_cube_path}")
        df_us_v = pd.read_csv(us_cube_path)
    else:
        c_grid = [0.01, 0.03, 0.05, 0.10, 0.15, 0.20, 0.30, 0.40, 0.50, 0.70, 1.00]
        n_grid = [1_000, 5_000, 10_000, 20_000, 50_000, 100_000, 200_000]
        d_us = [5, 10, 15, 25, 40, 50, 75, 100, 150, 200, 300, 400, 500, 750, 1000]
        df_us_v = run_grid_for_system(
            us, d_us, c_grid, n_grid,
            y_keys=us_v_keys, min_cities=20, compute_no_top1=False, label="US_County_vulcan",
        )
        df_us_v.to_csv(us_cube_path, index=False)

    df_us_p = pd.read_csv(f"{RES}/cube_us_county.csv.gz")
    df_us = pd.concat([df_us_p, df_us_v], ignore_index=True)

    # Summary table (Full Cube + Z2 FunctionalMetro) for UK_LTLA and US_County
    sum_rows = []
    for sys_name, df_c, dc, keys in [
        ("UK_LTLA", df_uk, 125.0, uk_keys),
        ("US_County", df_us, 35.0, [
            "odiac_annual", "graced_Total4", "vulcan_Total", "vulcan_Total4",
            "graced_GroundTransport", "vulcan_Onroad",
            "graced_Residential", "vulcan_Res", "vulcan_ResCom",
            "graced_Industry", "vulcan_IndCmt",
            "graced_Power", "vulcan_Elec",
        ]),
    ]:
        z2_mask = (df_c["d_min"] >= dc) & (df_c["c_min"].between(0.05, 0.30)) & (df_c["N_min"] >= 50_000)
        for scope_name, sub_scope in [("FullCube", df_c), ("Z2_FunctionalMetro", df_c[z2_mask])]:
            for yk in keys:
                s = sub_scope[sub_scope["y_key"] == yk]
                if len(s) == 0:
                    continue
                sum_rows.append({
                    "system": sys_name, "scope": scope_name, "y_key": yk, "n_cells": len(s),
                    "OLS_med": float(s["beta_LN_OLS"].median()),
                    "OLS_iqr": float(s["beta_LN_OLS"].quantile(0.75) - s["beta_LN_OLS"].quantile(0.25)),
                    "OLS_sub": float((s["reg_LN_OLS"] == "sublinear").mean()),
                    "OLS_lin": float((s["reg_LN_OLS"] == "linear").mean()),
                    "OLS_sup": float((s["reg_LN_OLS"] == "superlinear").mean()),
                    "LNf_med": float(s["beta_LN_free"].median()),
                    "LNf_iqr": float(s["beta_LN_free"].quantile(0.75) - s["beta_LN_free"].quantile(0.25)),
                    "LNf_sub": float((s["reg_LN_free"] == "sublinear").mean()),
                    "LNf_lin": float((s["reg_LN_free"] == "linear").mean()),
                    "LNf_sup": float((s["reg_LN_free"] == "superlinear").mean()),
                    "Gam_med": float(s["beta_Gamma_GLM"].median()),
                    "Gam_sup": float((s["reg_Gamma_GLM"] == "superlinear").mean()),
                    "Per_med": float(s["beta_Person_QPM"].median()),
                    "Per_sub": float((s["reg_Person_QPM"] == "sublinear").mean()),
                    "Per_sup": float((s["reg_Person_QPM"] == "superlinear").mean()),
                    "delta_LN_med": float(s["delta_LN_free"].median()),
                    "ols_bic_rej": float((s["best_bic_model"] != "LN_OLS").mean()),
                    "flip_ols_lnf": float((s["reg_LN_OLS"] != s["reg_LN_free"]).mean()),
                })
    pd.DataFrame(sum_rows).to_csv(f"{RES}/bottom_up_cube_summary.csv", index=False)

    # UK_MSOA fine-scale metered residential summary across FullCube, Z2, Z3a, Z3b
    df_uk_orig = pd.read_csv(f"{RES}/cube_uk_msoa.csv.gz")
    df_m_both = pd.concat([df_uk_orig[df_uk_orig["y_key"] == "graced_Residential"], df_uk_m], ignore_index=True)
    msoa_rows = []
    zone_defs = [
        ("FullCube", np.ones(len(df_m_both), dtype=bool)),
        ("Z2_FunctionalMetro", (df_m_both["d_min"] >= 125.0) & df_m_both["c_min"].between(0.05, 0.30) & (df_m_both["N_min"] >= 50_000)),
        ("Z3a_MorphCore_Large", (df_m_both["d_min"] >= 125.0) & (df_m_both["c_min"] >= 0.50) & (df_m_both["N_min"] >= 50_000)),
        ("Z3b_SmallTowns_LowNmin", (df_m_both["d_min"] >= 125.0) & (df_m_both["N_min"] <= 10_000)),
    ]
    for zname, zmask in zone_defs:
        sub_z = df_m_both[zmask]
        for yk in ["graced_Residential"] + uk_msoa_keys:
            s = sub_z[sub_z["y_key"] == yk]
            msoa_rows.append({
                "zone": zname, "y_key": yk, "n_cells": len(s),
                "OLS_med": float(s["beta_LN_OLS"].median()),
                "OLS_iqr": float(s["beta_LN_OLS"].quantile(0.75) - s["beta_LN_OLS"].quantile(0.25)),
                "OLS_sub": float((s["reg_LN_OLS"] == "sublinear").mean()),
                "OLS_lin": float((s["reg_LN_OLS"] == "linear").mean()),
                "OLS_sup": float((s["reg_LN_OLS"] == "superlinear").mean()),
                "LNf_med": float(s["beta_LN_free"].median()),
                "LNf_iqr": float(s["beta_LN_free"].quantile(0.75) - s["beta_LN_free"].quantile(0.25)),
                "LNf_sub": float((s["reg_LN_free"] == "sublinear").mean()),
                "LNf_lin": float((s["reg_LN_free"] == "linear").mean()),
                "LNf_sup": float((s["reg_LN_free"] == "superlinear").mean()),
                "Gam_med": float(s["beta_Gamma_GLM"].median()),
                "Gam_sub": float((s["reg_Gamma_GLM"] == "sublinear").mean()),
                "Gam_lin": float((s["reg_Gamma_GLM"] == "linear").mean()),
                "Gam_sup": float((s["reg_Gamma_GLM"] == "superlinear").mean()),
                "Per_med": float(s["beta_Person_QPM"].median()),
                "Per_sub": float((s["reg_Person_QPM"] == "sublinear").mean()),
                "Per_lin": float((s["reg_Person_QPM"] == "linear").mean()),
                "Per_sup": float((s["reg_Person_QPM"] == "superlinear").mean()),
                "Gauss_free_sub": float((s["reg_Gauss_free"] == "sublinear").mean()),
                "Gauss_free_lin": float((s["reg_Gauss_free"] == "linear").mean()),
                "Gauss_free_sup": float((s["reg_Gauss_free"] == "superlinear").mean()),
                "Gauss_d1_sub": float((s["reg_Gauss_d1"] == "sublinear").mean()),
                "Gauss_d1_lin": float((s["reg_Gauss_d1"] == "linear").mean()),
                "Gauss_d1_sup": float((s["reg_Gauss_d1"] == "superlinear").mean()),
                "delta_LN_med": float(s["delta_LN_free"].median()),
            })
    pd.DataFrame(msoa_rows).to_csv(f"{RES}/bottom_up_msoa_summary.csv", index=False)

    # Cell-by-cell proxy vs bottom-up agreement
    ag_rows = []
    for sys_name, df_c, pairs in [
        ("UK_MSOA", df_m_both, [
            ("graced_Residential", "desnz_msoa_DomGas"),
            ("graced_Residential", "desnz_msoa_DomElec"),
            ("graced_Residential", "desnz_msoa_DomGasElec"),
            ("graced_Residential", "desnz_msoa_AllGas"),
        ]),
        ("UK_LTLA", df_uk, [
            ("odiac_annual", "desnz_Total_exLULUCF"),
            ("odiac_annual", "desnz_DirectFuel"),
            ("graced_Total4", "desnz_Total_exLULUCF"),
            ("graced_Total4", "desnz_DirectFuel"),
            ("graced_GroundTransport", "desnz_RoadTransport"),
            ("graced_Residential", "desnz_Domestic_Direct"),
            ("graced_Residential", "desnz_Buildings_Direct"),
            ("graced_Industry", "desnz_Industry_Direct"),
        ]),
        ("US_County", df_us, [
            ("odiac_annual", "vulcan_Total"),
            ("graced_Total4", "vulcan_Total"),
            ("graced_Total4", "vulcan_Total4"),
            ("graced_GroundTransport", "vulcan_Onroad"),
            ("graced_Residential", "vulcan_Res"),
            ("graced_Residential", "vulcan_ResCom"),
            ("graced_Industry", "vulcan_IndCmt"),
            ("graced_Power", "vulcan_Elec"),
        ]),
    ]:
        for kp, kb in pairs:
            sp = df_c[df_c["y_key"] == kp].set_index(["d_min", "c_min", "N_min"])
            sb = df_c[df_c["y_key"] == kb].set_index(["d_min", "c_min", "N_min"])
            idx = sp.index.intersection(sb.index)
            for m in ["LN_OLS", "LN_free", "Gamma_GLM", "Person_QPM"]:
                x, y = sp.loc[idx, f"beta_{m}"], sb.loc[idx, f"beta_{m}"]
                ag_rows.append({
                    "system": sys_name, "proxy_key": kp, "bottomup_key": kb, "model": m, "n_cells": len(idx),
                    "r": float(x.corr(y)),
                    "mean_bias_proxy_minus_bu": float((x - y).mean()),
                    "rmse": float(np.sqrt(((x - y) ** 2).mean())),
                    "regime_agree": float((sp.loc[idx, f"reg_{m}"] == sb.loc[idx, f"reg_{m}"]).mean()),
                })
    pd.DataFrame(ag_rows).to_csv(f"{RES}/bottom_up_cell_agreement.csv", index=False)
    return df_uk, df_uk_m, df_us_v


def run_decompositions_and_transfers(uk_ltla, us, df_uk, df_us_v):
    print("\n================ 3. BOTTOM-UP ESTIMATOR SHIFT & TRANSFERS ================")
    desnz_keys = [
        "desnz_Total_exLULUCF", "desnz_DirectFuel", "desnz_ScopeLA",
        "desnz_Domestic_Direct", "desnz_RoadTransport", "desnz_Industry_Direct",
    ]
    vulc_keys = [
        "vulcan_Total", "vulcan_Total4", "vulcan_Onroad",
        "vulcan_Res", "vulcan_ResCom", "vulcan_IndCmt", "vulcan_Elec",
    ]
    df_uk_en = compute_exact_geometry_and_estimator_terms(
        uk_ltla, df_uk[df_uk["y_key"].isin(desnz_keys)].copy(), y_keys=desnz_keys,
    )
    df_us_ven = compute_exact_geometry_and_estimator_terms(
        us, df_us_v.copy(), y_keys=vulc_keys,
    )

    est_rows = []
    for sys_name, df_en, keys in [("UK_LTLA", df_uk_en, desnz_keys), ("US_County", df_us_ven, vulc_keys)]:
        for yk in keys:
            sub = df_en[df_en["y_key"] == yk].dropna(subset=["term_jensen_plus_curv"])
            emp = sub["beta_LN_OLS"] - sub["beta_LN_free"]
            j_only = sub["term_jensen"]
            jw = sub["term_total_est_shift"]
            jc = sub["term_jensen_plus_curv"]
            est_rows.append({
                "system": sys_name, "y_key": yk, "n": len(sub),
                "frac_delta_05": float((sub["delta_LN_free"] <= 0.501).mean()),
                "med_emp": float(emp.median()), "med_curv": float(sub["curv_ln_e"].median()),
                "r_jensen": float(emp.corr(j_only)),
                "r_smooth_jc": float(emp.corr(jc)),
                "r2_smooth_jc": float(1.0 - ((emp - jc) ** 2).sum() / ((emp - emp.mean()) ** 2).sum()),
                "rmse_smooth_jc": float(np.sqrt(((emp - jc) ** 2).mean())),
                "r_wls_jw": float(emp.corr(jw)),
                "r2_wls_jw": float(1.0 - ((emp - jw) ** 2).sum() / ((emp - emp.mean()) ** 2).sum()),
                "rmse_wls_jw": float(np.sqrt(((emp - jw) ** 2).mean())),
            })
    pd.DataFrame(est_rows).to_csv(f"{RES}/bottom_up_estimator_shift.csv", index=False)

    # (A) Cross-country + cross-inventory structural transfer (Proxy -> Bottom-Up)
    dfs_en = []
    for tag, npz_fn, csv_fn in [
        ("UK_MSOA", "uk_msoa.npz", "cube_uk_msoa_enriched.csv.gz"),
        ("FR_Commune", "fr_commune.npz", "cube_fr_commune_enriched.csv.gz"),
        ("US_County", "us_county.npz", "cube_us_county_enriched.csv.gz"),
    ]:
        s = UrbanSystem.from_npz(tag, f"{DATA}/{npz_fn}")
        dfs_en.append(add_weighted_geometry(s, pd.read_csv(f"{RES}/{csv_fn}")))
    df_all_en = pd.concat(dfs_en, ignore_index=True)
    df_us_ven_w = add_weighted_geometry(us, df_us_ven)
    df_uk_desnz_w = add_weighted_geometry(uk_ltla, df_uk_en)

    tr_rows = []
    specs = [
        ("US_County", "US_County", df_us_ven_w, [
            ("odiac_annual", "vulcan_Total"),
            ("graced_Total4", "vulcan_Total"),
            ("graced_Total4", "vulcan_Total4"),
            ("graced_GroundTransport", "vulcan_Onroad"),
            ("graced_Residential", "vulcan_ResCom"),
        ]),
        ("UK_LTLA", "UK_MSOA", df_uk_desnz_w, [
            ("odiac_annual", "desnz_Total_exLULUCF"),
            ("odiac_annual", "desnz_DirectFuel"),
            ("graced_Total4", "desnz_Total_exLULUCF"),
            ("graced_GroundTransport", "desnz_RoadTransport"),
            ("graced_Residential", "desnz_Domestic_Direct"),
        ]),
    ]
    for target_sys, excl_sys, te_df, pairs in specs:
        df_tr_pool = df_all_en[df_all_en["system"] != excl_sys]
        for tr_yk, te_yk in pairs:
            tr = df_tr_pool[df_tr_pool["y_key"] == tr_yk]
            te = te_df[te_df["y_key"] == te_yk]
            w_tr = np.zeros(len(tr))
            for s in tr["system"].unique():
                sm = (tr["system"] == s).values
                w_tr[sm] = 1.0 / sm.sum()
            sw = np.sqrt(w_tr)
            for tcol, acol, cpre in [
                ("beta_LN_OLS", "alpha_rho_g", "clip_g_A"),
                ("beta_LN_free", "alpha_rho_ws", "clip_ws_A"),
                ("beta_Person_QPM", "alpha_rho_wN", "clip_wN_A"),
            ]:
                y_tr = (tr[tcol] - 1.0).values
                y_te = te[tcol].values
                best = (1e30, None, None)
                for A0 in A0_GRID:
                    X = tr[[acol, f"{cpre}{A0}"]].values
                    c, _, _, _ = np.linalg.lstsq(X * sw[:, None], y_tr * sw, rcond=None)
                    loss = float(np.sum(w_tr * (y_tr - X @ c) ** 2))
                    if loss < best[0]:
                        best = (loss, A0, c)
                _, a0, c = best
                pred = 1.0 + te[[acol, f"{cpre}{a0}"]].values @ c
                r = float(np.corrcoef(y_te, pred)[0, 1])
                rmse = float(np.sqrt(np.mean((y_te - pred) ** 2)))
                r2_raw = float(1.0 - np.sum((y_te - pred) ** 2) / np.sum((y_te - y_te.mean()) ** 2))
                y_dm, p_dm = y_te - y_te.mean(), pred - pred.mean()
                r2_w = float(1.0 - np.sum((y_dm - p_dm) ** 2) / np.sum(y_dm ** 2))
                sacc = float(np.mean((y_te > 1.0) == (pred > 1.0)))
                tr_rows.append({
                    "target_sys": target_sys, "train_proxy_key": tr_yk, "target_bottomup_key": te_yk,
                    "model": tcol, "A0": a0, "gamma_eff": float(c[0]), "lam_clip": float(c[1]),
                    "r": r, "r2_raw": r2_raw, "r2_within": r2_w, "rmse": rmse, "sign_acc": sacc,
                })
    pd.DataFrame(tr_rows).to_csv(f"{RES}/bottom_up_cross_inventory_transfer.csv", index=False)

    # (B) Direct Bottom-Up <-> Bottom-Up Cross-Country Transfer (UK DESNZ <-> US Vulcan v4.0, ZERO proxy data!)
    print("\n--- Direct Bottom-Up <-> Bottom-Up Cross-Country Transfer (Zero Proxy Data) ---")
    direct_rows = []
    direct_pairs = [
        ("Total_DirectFuel", "desnz_DirectFuel", "vulcan_Total"),
        ("Total_ExLULUCF", "desnz_Total_exLULUCF", "vulcan_Total"),
        ("Transport", "desnz_RoadTransport", "vulcan_Onroad"),
        ("Industry", "desnz_Industry_Direct", "vulcan_IndCmt"),
        ("Buildings", "desnz_Domestic_Direct", "vulcan_ResCom"),
    ]
    for sector, uk_k, us_k in direct_pairs:
        for direction, tr_df, te_df, tr_k, te_k in [
            ("UK_DESNZ->US_Vulcan", df_uk_desnz_w, df_us_ven_w, uk_k, us_k),
            ("US_Vulcan->UK_DESNZ", df_us_ven_w, df_uk_desnz_w, us_k, uk_k),
        ]:
            tr = tr_df[tr_df["y_key"] == tr_k]
            te = te_df[te_df["y_key"] == te_k]
            for tcol, acol, cpre in [
                ("beta_LN_OLS", "alpha_rho_g", "clip_g_A"),
                ("beta_LN_free", "alpha_rho_ws", "clip_ws_A"),
                ("beta_Person_QPM", "alpha_rho_wN", "clip_wN_A"),
            ]:
                y_tr = (tr[tcol] - 1.0).values
                y_te = te[tcol].values
                # 1-parameter density law
                X1 = tr[[acol]].values
                c1, _, _, _ = np.linalg.lstsq(X1, y_tr, rcond=None)
                p1 = 1.0 + te[[acol]].values @ c1
                r1 = float(np.corrcoef(y_te, p1)[0, 1])
                rmse1 = float(np.sqrt(np.mean((y_te - p1) ** 2)))
                r2_1 = float(1.0 - np.sum((y_te - p1) ** 2) / np.sum((y_te - y_te.mean()) ** 2))
                r2w_1 = float(1.0 - np.sum(((y_te - y_te.mean()) - (p1 - p1.mean())) ** 2) / np.sum((y_te - y_te.mean()) ** 2))
                s1 = float(np.mean((y_te > 1.0) == (p1 > 1.0)))
                # 2-parameter density + clipping law
                best = (1e30, None, None)
                for a0 in A0_GRID:
                    X2 = tr[[acol, f"{cpre}{a0}"]].values
                    c2, _, _, _ = np.linalg.lstsq(X2, y_tr, rcond=None)
                    loss = float(np.sum((y_tr - X2 @ c2) ** 2))
                    if loss < best[0]:
                        best = (loss, a0, c2)
                _, a0, c2 = best
                p2 = 1.0 + te[[acol, f"{cpre}{a0}"]].values @ c2
                r2 = float(np.corrcoef(y_te, p2)[0, 1])
                rmse2 = float(np.sqrt(np.mean((y_te - p2) ** 2)))
                r2_2 = float(1.0 - np.sum((y_te - p2) ** 2) / np.sum((y_te - y_te.mean()) ** 2))
                r2w_2 = float(1.0 - np.sum(((y_te - y_te.mean()) - (p2 - p2.mean())) ** 2) / np.sum((y_te - y_te.mean()) ** 2))
                s2 = float(np.mean((y_te > 1.0) == (p2 > 1.0)))
                direct_rows.append({
                    "sector": sector, "direction": direction, "train_key": tr_k, "target_key": te_k, "model": tcol,
                    "gamma_1p": float(c1[0]), "r_1p": r1, "r2_raw_1p": r2_1, "r2_within_1p": r2w_1, "rmse_1p": rmse1, "sign_1p": s1,
                    "A0_2p": a0, "gamma_2p": float(c2[0]), "lam_2p": float(c2[1]),
                    "r_2p": r2, "r2_raw_2p": r2_2, "r2_within_2p": r2w_2, "rmse_2p": rmse2, "sign_2p": s2,
                })
                if sector in ("Total_ExLULUCF", "Total_DirectFuel", "Transport"):
                    print(f"  {sector:16s} | {direction:19s} | {tcol:15s}: "
                          f"1p(r={r1:+.3f}, R2={r2_1:+.3f}, R2w={r2w_1:+.3f}, RMSE={rmse1:.3f}) | "
                          f"2p(r={r2:+.3f}, R2={r2_2:+.3f}, R2w={r2w_2:+.3f}, RMSE={rmse2:.3f})")
    pd.DataFrame(direct_rows).to_csv(f"{RES}/bottom_up_direct_transfer.csv", index=False)


def run_bottom_up_bootstrap(uk_ltla, us):
    print("\n================ 4. BOTTOM-UP BOOTSTRAP SE CALIBRATION AUDIT ================")
    rng = np.random.default_rng(2026)
    B = 400
    configs = [
        ("UK_LTLA", uk_ltla, "desnz_DirectFuel", 400, 0.15, 50_000, "DESNZ DirectFuel Functional"),
        ("UK_LTLA", uk_ltla, "desnz_Total_exLULUCF", 400, 0.15, 50_000, "DESNZ Total ex-LULUCF Functional"),
        ("UK_LTLA", uk_ltla, "desnz_RoadTransport", 400, 0.15, 50_000, "DESNZ RoadTransport Functional"),
        ("US_County", us, "vulcan_Total", 50, 0.15, 50_000, "Vulcan Total Functional"),
        ("US_County", us, "vulcan_Total", 100, 1.00, 50_000, "Vulcan Total MorphCore"),
        ("US_County", us, "vulcan_Onroad", 50, 0.15, 50_000, "Vulcan Onroad Functional"),
    ]
    rows = []
    for tag, s, yk, d0, c0, n0, desc in configs:
        cs = s.build_density_cores(d0)
        res = s.delineate(cs, c0, y_key=yk)
        assign = res["assign"]; valid = assign >= 0; nc = cs["n_cores"]
        clon = np.bincount(assign[valid], weights=s.lon[valid] * s.pop[valid], minlength=nc) / np.maximum(res["N"], 1.0)
        clat = np.bincount(assign[valid], weights=s.lat[valid] * s.pop[valid], minlength=nc) / np.maximum(res["N"], 1.0)
        m = (res["N"] >= n0) & (res["Y"] > 0)
        N, Y, lon_c, lat_c = res["N"][m], res["Y"][m], clon[m], clat[m]
        M = len(N)
        bx = np.digitize(lon_c, np.quantile(lon_c, [0.25, 0.5, 0.75]))
        by = np.digitize(lat_c, np.quantile(lat_c, [0.25, 0.5, 0.75]))
        blk = bx * 4 + by
        blk_indices = [np.where(blk == b)[0] for b in np.unique(blk)]
        f0 = fit_all_models(N, Y)
        bp = {k: [] for k in ["LN_OLS", "LN_free", "Gamma_GLM", "Person_QPM"]}
        bb = {k: [] for k in ["LN_OLS", "LN_free", "Gamma_GLM", "Person_QPM"]}
        for _ in range(B):
            ii = rng.integers(0, M, M)
            bp["LN_OLS"].append(fit_ln_ols(N[ii], Y[ii])["beta"])
            bp["LN_free"].append(fit_ln_free(N[ii], Y[ii])["beta"])
            bp["Gamma_GLM"].append(fit_gamma_glm(N[ii], Y[ii])["beta"])
            bp["Person_QPM"].append(fit_person_qpm(N[ii], Y[ii])["beta"])
            sb = rng.integers(0, len(blk_indices), len(blk_indices))
            jj = np.concatenate([blk_indices[b] for b in sb])
            bb["LN_OLS"].append(fit_ln_ols(N[jj], Y[jj])["beta"])
            bb["LN_free"].append(fit_ln_free(N[jj], Y[jj])["beta"])
            bb["Gamma_GLM"].append(fit_gamma_glm(N[jj], Y[jj])["beta"])
            bb["Person_QPM"].append(fit_person_qpm(N[jj], Y[jj])["beta"])
        for k in ["LN_OLS", "LN_free", "Gamma_GLM", "Person_QPM"]:
            se_a = float(f0[k]["se"])
            se_r = float(f0[k].get("se_hc3", f0[k].get("se_robust", se_a)))
            sp = float(np.std(bp[k]))
            sbk = float(np.std(bb[k]))
            rows.append({
                "system": tag, "y_key": yk, "desc": desc, "d_min": d0, "c_min": c0, "N_min": n0, "M": M, "model": k,
                "beta": float(f0[k]["beta"]), "se_asym": se_a, "se_rob": se_r,
                "se_pair_boot": sp, "se_block_boot": sbk, "ratio_blk_asym": sbk / max(se_a, 1e-12),
            })
        print(f"  {desc}: LN_free blk/asym={rows[-3]['ratio_blk_asym']:.2f}x, Person blk/asym={rows[-1]['ratio_blk_asym']:.2f}x")
    pd.DataFrame(rows).to_csv(f"{RES}/bottom_up_bootstrap_uncertainty.csv", index=False)


def run_bottom_up_zero_shot_transfer(uk_ltla, us, df_uk, df_us_v):
    """Zero-shot micro-unit transfer purely between bottom-up UK DESNZ <-> US Vulcan v4.0
    (0 city-level parameters, 0 proxy data).
    """
    print("\n================ 5. BOTTOM-UP ZERO-SHOT MICRO-UNIT TRANSFER ================")
    def g_micro(s, yk):
        y = s.emissions[yk]
        m = (s.pop > 0) & (s.area_km2 > 0) & (y > 0)
        lr = np.log(s.density[m]); le = np.log(y[m] / s.pop[m]); w = s.pop[m]
        mr = np.average(lr, weights=w); me = np.average(le, weights=w)
        return float(np.average((lr - mr) * (le - me), weights=w) / np.average((lr - mr) ** 2, weights=w))

    rows = []
    specs = [
        ("Total_DirectFuel", "UK_DESNZ->US_Vulcan", uk_ltla, "desnz_DirectFuel", us, "vulcan_Total", df_us_v),
        ("Total_DirectFuel", "US_Vulcan->UK_DESNZ", us, "vulcan_Total", uk_ltla, "desnz_DirectFuel", df_uk),
        ("Total_ExLULUCF", "UK_DESNZ->US_Vulcan", uk_ltla, "desnz_Total_exLULUCF", us, "vulcan_Total", df_us_v),
        ("Total_ExLULUCF", "US_Vulcan->UK_DESNZ", us, "vulcan_Total", uk_ltla, "desnz_Total_exLULUCF", df_uk),
        ("Transport", "UK_DESNZ->US_Vulcan", uk_ltla, "desnz_RoadTransport", us, "vulcan_Onroad", df_us_v),
        ("Transport", "US_Vulcan->UK_DESNZ", us, "vulcan_Onroad", uk_ltla, "desnz_RoadTransport", df_uk),
    ]
    for sec, direc, s_tr, k_tr, s_te, k_te, df_te in specs:
        g_tr = g_micro(s_tr, k_tr)
        g_self = g_micro(s_te, k_te)
        y_syn = s_te.pop * (np.maximum(s_te.density, 1e-3) ** g_tr)
        sub = df_te[df_te["y_key"] == k_te]
        cc, cd = {}, {}
        preds = []
        for _, row in sub.iterrows():
            d0, c0, n0 = row["d_min"], row["c_min"], row["N_min"]
            if d0 not in cc:
                cc[d0] = s_te.build_density_cores(d0)
            if (d0, c0) not in cd:
                cs = cc[d0]
                base = s_te.delineate(cs, c0, y_key=k_te)
                assign = base["assign"]; valid = assign >= 0
                Y_syn_c = np.bincount(assign[valid], weights=y_syn[valid], minlength=cs["n_cores"])
                cd[(d0, c0)] = (base["N"], Y_syn_c)
            Nc, Yc = cd[(d0, c0)]
            m = (Nc >= n0) & (Yc > 0)
            preds.append(fit_ln_ols(Nc[m], Yc[m])["beta"])
        preds = np.array(preds)
        obs = sub["beta_LN_OLS"].values
        r = float(np.corrcoef(obs, preds)[0, 1])
        rmse = float(np.sqrt(np.mean((obs - preds) ** 2)))
        r2_raw = float(1.0 - np.sum((obs - preds) ** 2) / np.sum((obs - obs.mean()) ** 2))
        r2_w = float(1.0 - np.sum(((obs - obs.mean()) - (preds - preds.mean())) ** 2) / np.sum((obs - obs.mean()) ** 2))
        rows.append({
            "sector": sec, "direction": direc, "train_key": k_tr, "target_key": k_te,
            "g_train": g_tr, "g_self": g_self, "r_ols": r, "r2_raw": r2_raw, "r2_within": r2_w, "rmse": rmse,
        })
        print(f"  {sec:16s} | {direc:19s}: g_tr={g_tr:+.3f} (self={g_self:+.3f}) | "
              f"r={r:+.3f}, R2_raw={r2_raw:+.3f}, R2_w={r2_w:+.3f}, RMSE={rmse:.3f}")
    pd.DataFrame(rows).to_csv(f"{RES}/bottom_up_zero_shot_transfer.csv", index=False)


def run_bottom_up_fine_convergence(uk_msoa, uk_ltla, us, df_uk_m, df_uk, df_us_v):
    """2x finer threshold-grid convergence check across all three bottom-up benchmarks."""
    print("\n================ 6. 2x FINE GRID CONVERGENCE ON BOTTOM-UP BENCHMARKS ================")
    c_fine = [0.01, 0.02, 0.03, 0.05, 0.075, 0.10, 0.125, 0.15, 0.175, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.60, 0.70, 0.85, 1.00]
    n_fine = [1_000, 2_500, 5_000, 7_500, 10_000, 15_000, 20_000, 35_000, 50_000, 75_000, 100_000, 150_000, 200_000]
    n_fine_ltla = [5_000, 7_500, 10_000, 15_000, 20_000, 35_000, 50_000, 75_000, 100_000, 150_000, 200_000]
    d_fine_ltla = [25, 35, 50, 75, 100, 125, 150, 175, 200, 250, 300, 350, 400, 450, 500, 625, 750, 875, 1000, 1250, 1500, 1750, 2000]
    d_fine_uk = [25, 35, 50, 75, 100, 125, 150, 175, 200, 250, 300, 350, 400, 450, 500, 625, 750, 875, 1000, 1250, 1500, 1750, 2000, 2500, 3000, 3500, 4000]
    d_fine_us = [5, 7.5, 10, 12.5, 15, 20, 25, 32.5, 40, 45, 50, 62.5, 75, 87.5, 100, 125, 150, 175, 200, 250, 300, 350, 400, 450, 500, 625, 750, 875, 1000]

    specs = [
        ("UK_LTLA", uk_ltla, d_fine_ltla, c_fine, n_fine_ltla, ("desnz_Total_exLULUCF", "desnz_DirectFuel"), df_uk, "UK_DESNZ_fine"),
        ("UK_MSOA", uk_msoa, d_fine_uk, c_fine, n_fine, ("desnz_msoa_DomGasElec",), df_uk_m, "UK_MSOA_DESNZ_fine"),
        ("US_County", us, d_fine_us, c_fine, n_fine, ("vulcan_Total",), df_us_v, "US_Vulcan_fine"),
    ]
    rows = []
    for sys_name, sys_obj, d_f, c_f, n_f, y_keys, df_base_all, lbl in specs:
        df_f = run_grid_for_system(sys_obj, d_f, c_f, n_f, y_keys=y_keys, min_cities=20, compute_no_top1=False, label=lbl)
        for yk in y_keys:
            b_sub = df_base_all[df_base_all["y_key"] == yk]
            f_sub = df_f[df_f["y_key"] == yk]
            for m in ["LN_OLS", "LN_free", "Gamma_GLM", "Person_QPM"]:
                b0, b1 = float(b_sub[f"beta_{m}"].median()), float(f_sub[f"beta_{m}"].median())
                rows.append({
                    "system": sys_name, "y_key": yk, "model": m,
                    "n_base": len(b_sub), "n_fine": len(f_sub),
                    "med_base": b0, "med_fine": b1, "d_med": b1 - b0,
                    "sub_base": float((b_sub[f"reg_{m}"] == "sublinear").mean()),
                    "sub_fine": float((f_sub[f"reg_{m}"] == "sublinear").mean()),
                    "sup_base": float((b_sub[f"reg_{m}"] == "superlinear").mean()),
                    "sup_fine": float((f_sub[f"reg_{m}"] == "superlinear").mean()),
                })
                print(f"  {sys_name:9s} {yk:22s} {m:10s}: n={len(b_sub):4d}->{len(f_sub):4d} | med={b0:.4f}->{b1:.4f} ({b1-b0:+.4f}) | "
                      f"sub={rows[-1]['sub_base']*100:.1f}%->{rows[-1]['sub_fine']*100:.1f}%, "
                      f"sup={rows[-1]['sup_base']*100:.1f}%->{rows[-1]['sup_fine']*100:.1f}%")
    pd.DataFrame(rows).to_csv(f"{RES}/bottom_up_grid_convergence.csv", index=False)


if __name__ == "__main__":
    t0 = time.time()
    reuse = "--reuse-cubes" in sys.argv
    run_fine = "--fine" in sys.argv
    uk_msoa = load_uk_msoa_with_energy()
    uk_ltla = load_uk_ltla_with_desnz()
    us = load_us_county_with_vulcan()
    run_unit_audit(uk_msoa, uk_ltla, us)
    df_uk, df_uk_m, df_us_v = run_cubes_and_comparisons(uk_msoa, uk_ltla, us, reuse_existing=reuse)
    run_decompositions_and_transfers(uk_ltla, us, df_uk, df_us_v)
    run_bottom_up_bootstrap(uk_ltla, us)
    run_bottom_up_zero_shot_transfer(uk_ltla, us, df_uk, df_us_v)
    if run_fine:
        run_bottom_up_fine_convergence(uk_msoa, uk_ltla, us, df_uk_m, df_uk, df_us_v)
    print(f"\n[DONE] Bottom-up benchmark validation completed in {time.time() - t0:.1f}s")

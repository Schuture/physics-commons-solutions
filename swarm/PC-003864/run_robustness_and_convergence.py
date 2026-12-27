#!/usr/bin/env python3
"""
Phase 4: Comprehensive Convergence, Granularity (MAUP), Extraction, Delineation,
and Bootstrap Uncertainty Audit for PC-003864.
"""
import os, sys, time, json
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from city_delineation import UrbanSystem
from scaling_models import fit_all_models, fit_ln_ols, fit_ln_free, fit_gamma_glm, fit_person_qpm
from run_boundary_cube import run_grid_for_system

BASE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(BASE, "data")
RES = os.path.join(BASE, "results")
os.makedirs(RES, exist_ok=True)


def check_granularity_coarsening():
    print("\n================ 1. GRANULARITY (MAUP) COARSENING CHECK ================")
    c_grid = [0.01, 0.05, 0.10, 0.15, 0.20, 0.30, 0.40, 0.50, 0.70, 1.00]
    n_grid = [5_000, 10_000, 20_000, 50_000, 100_000, 200_000]
    y_keys = ["odiac_annual", "graced_Total4", "graced_GroundTransport", "graced_Residential"]

    uk = UrbanSystem.from_npz("UK_MSOA", f"{DATA}/uk_msoa.npz")
    uk_ltla = uk.coarsen("UK_LTLA")
    print(f"UK_LTLA: U={uk_ltla.U}, med_area={np.median(uk_ltla.area_km2):.1f} km^2, med_pop={np.median(uk_ltla.pop):.0f}")
    d_ltla = [25, 50, 100, 150, 200, 300, 400, 500, 750, 1000, 1500, 2000]
    df_uk_c = run_grid_for_system(uk_ltla, d_ltla, c_grid, n_grid, y_keys=y_keys, min_cities=20, compute_no_top1=False)
    df_uk_c.to_csv(f"{RES}/cube_uk_ltla.csv.gz", index=False)

    fr = UrbanSystem.from_npz("FR_Commune", f"{DATA}/fr_commune.npz")
    fr_epci = fr.coarsen("FR_EPCI")
    print(f"FR_EPCI: U={fr_epci.U}, med_area={np.median(fr_epci.area_km2):.1f} km^2, med_pop={np.median(fr_epci.pop):.0f}")
    d_epci = [15, 25, 40, 50, 75, 100, 150, 200, 300, 400, 500, 750, 1000]
    df_fr_c = run_grid_for_system(fr_epci, d_epci, c_grid, n_grid, y_keys=y_keys, min_cities=20, compute_no_top1=False)
    df_fr_c.to_csv(f"{RES}/cube_fr_epci.csv.gz", index=False)

    for tag, df in [("UK_LTLA", df_uk_c), ("FR_EPCI", df_fr_c)]:
        print(f"\n--- Coarsened {tag} ---")
        for yk, sub in df.groupby("y_key"):
            print(f"  {yk:23s} (n={len(sub):3d}): OLS={sub['beta_LN_OLS'].median():.3f} [{sub['beta_LN_OLS'].quantile(0.25):.3f}..{sub['beta_LN_OLS'].quantile(0.75):.3f}], "
                  f"LNf={sub['beta_LN_free'].median():.3f} [{sub['beta_LN_free'].quantile(0.25):.3f}..{sub['beta_LN_free'].quantile(0.75):.3f}], "
                  f"Gam={sub['beta_Gamma_GLM'].median():.3f}, Per={sub['beta_Person_QPM'].median():.3f}, "
                  f"med_bA={sub['beta_A'].median():.2f}, J_r={sub['jensen_emp'].corr(sub['jensen_pred']):.3f}")


def check_grid_refinement():
    print("\n================ 2. 2x FINER THRESHOLD-GRID CONVERGENCE CHECK (ODIAC 1km) ================")
    c_fine = [0.01, 0.02, 0.03, 0.05, 0.075, 0.10, 0.125, 0.15, 0.175, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.60, 0.70, 0.85, 1.00]
    n_fine = [1_000, 2_500, 5_000, 7_500, 10_000, 15_000, 20_000, 35_000, 50_000, 75_000, 100_000, 150_000, 200_000]
    specs = [
        ("UK_MSOA", "uk_msoa.npz", "cube_uk_msoa.csv.gz",
         [25, 35, 50, 75, 100, 125, 150, 175, 200, 250, 300, 350, 400, 450, 500, 625, 750, 875, 1000, 1250, 1500, 1750, 2000, 2500, 3000, 3500, 4000]),
        ("FR_Commune", "fr_commune.npz", "cube_fr_commune.csv.gz",
         [15, 20, 25, 35, 50, 75, 100, 125, 150, 175, 200, 250, 300, 350, 400, 450, 500, 625, 750, 875, 1000, 1250, 1500, 1750, 2000, 2500, 3000]),
        ("US_County", "us_county.npz", "cube_us_county.csv.gz",
         [5, 7.5, 10, 12.5, 15, 20, 25, 32.5, 40, 45, 50, 62.5, 75, 87.5, 100, 125, 150, 175, 200, 250, 300, 350, 400, 450, 500, 625, 750, 875, 1000]),
    ]
    rows = []
    for tag, npz_fn, base_csv, d_fine in specs:
        sys_obj = UrbanSystem.from_npz(tag, f"{DATA}/{npz_fn}")
        df_base = pd.read_csv(f"{RES}/{base_csv}")
        df_base = df_base[df_base["y_key"] == "odiac_annual"]
        df_fine = run_grid_for_system(sys_obj, d_fine, c_fine, n_fine, y_keys=("odiac_annual",), min_cities=20, compute_no_top1=False, label=f"{tag}_fine")
        df_fine.to_csv(f"{RES}/cube_{tag.lower()}_fine_odiac.csv.gz", index=False)
        for m in ["LN_OLS", "LN_free", "Gamma_GLM", "Person_QPM"]:
            b_med_0, b_iqr_0 = df_base[f"beta_{m}"].median(), df_base[f"beta_{m}"].quantile(0.75) - df_base[f"beta_{m}"].quantile(0.25)
            b_med_1, b_iqr_1 = df_fine[f"beta_{m}"].median(), df_fine[f"beta_{m}"].quantile(0.75) - df_fine[f"beta_{m}"].quantile(0.25)
            s_sub0 = (df_base[f"reg_{m}"] == "sublinear").mean()
            s_sub1 = (df_fine[f"reg_{m}"] == "sublinear").mean()
            s_sup0 = (df_base[f"reg_{m}"] == "superlinear").mean()
            s_sup1 = (df_fine[f"reg_{m}"] == "superlinear").mean()
            rows.append({
                "system": tag, "model": m,
                "n_base": len(df_base), "n_fine": len(df_fine),
                "med_base": b_med_0, "med_fine": b_med_1, "d_med": b_med_1 - b_med_0,
                "iqr_base": b_iqr_0, "iqr_fine": b_iqr_1,
                "sub_base": s_sub0, "sub_fine": s_sub1,
                "sup_base": s_sup0, "sup_fine": s_sup1,
            })
            print(f"  {tag:10s} {m:10s}: n={len(df_base):4d}->{len(df_fine):4d} | "
                  f"med={b_med_0:.4f}->{b_med_1:.4f} (diff={b_med_1-b_med_0:+.4f}) | "
                  f"sub={s_sub0*100:.1f}%->{s_sub1*100:.1f}%, sup={s_sup0*100:.1f}%->{s_sup1*100:.1f}%")
    pd.DataFrame(rows).to_csv(f"{RES}/grid_convergence.csv", index=False)


def check_methodological_variants():
    print("\n================ 3. METHODOLOGICAL & EXTRACTION SENSITIVITY CHECKS ================")
    c_grid = [0.05, 0.15, 0.30, 0.50, 1.00]
    n_grid = [10_000, 20_000, 50_000, 100_000]
    specs = [
        ("UK_MSOA", "uk_msoa.npz", [150, 300, 500, 1000, 2000]),
        ("FR_Commune", "fr_commune.npz", [100, 200, 500, 1000, 2000]),
        ("US_County", "us_county.npz", [25, 50, 100, 200, 500]),
    ]
    rows = []
    for tag, npz_fn, d_sub in specs:
        s = UrbanSystem.from_npz(tag, f"{DATA}/{npz_fn}")
        df_base = run_grid_for_system(s, d_sub, c_grid, n_grid, y_keys=("odiac_annual", "odiac_seasonal4", "odiac_1x"), min_cities=20, compute_no_top1=False, label=f"{tag}_var")
        df_contig = run_grid_for_system(s, d_sub, c_grid, n_grid, y_keys=("odiac_annual",), min_cities=20, contiguous_commuting=True, compute_no_top1=False, label=f"{tag}_contig")

        b0 = df_base[df_base["y_key"] == "odiac_annual"].set_index(["d_min", "c_min", "N_min"])
        b_s4 = df_base[df_base["y_key"] == "odiac_seasonal4"].set_index(["d_min", "c_min", "N_min"])
        b_1x = df_base[df_base["y_key"] == "odiac_1x"].set_index(["d_min", "c_min", "N_min"])
        b_cg = df_contig.set_index(["d_min", "c_min", "N_min"])

        for vname, bv in [("4-season_vs_12mo", b_s4), ("1x_vs_4x_zonal", b_1x), ("contiguous_commuting", b_cg)]:
            common = b0.index.intersection(bv.index)
            for m in ["LN_OLS", "LN_free", "Person_QPM"]:
                diff = bv.loc[common, f"beta_{m}"] - b0.loc[common, f"beta_{m}"]
                agree = (bv.loc[common, f"reg_{m}"] == b0.loc[common, f"reg_{m}"]).mean()
                rows.append({
                    "system": tag, "variant": vname, "model": m, "n": len(common),
                    "mean_diff": float(diff.mean()), "max_abs_diff": float(diff.abs().max()),
                    "rmse": float(np.sqrt(np.mean(diff ** 2))), "regime_agree": float(agree),
                })
                print(f"  {tag:10s} | {vname:21s} | {m:10s}: mean_diff={diff.mean():+.4f}, "
                      f"RMSE={np.sqrt(np.mean(diff**2)):.4f}, max|d|={diff.abs().max():.4f}, reg_agree={agree*100:.1f}%")

        # UK all-workers (incl. WFH) commuting denominator check
        if tag == "UK_MSOA":
            df_wfh = run_grid_for_system(s, d_sub, c_grid, n_grid, y_keys=("odiac_annual",), min_cities=20, use_all_workers_denom=True, compute_no_top1=False, label="UK_allw")
            b_wf = df_wfh.set_index(["d_min", "c_min", "N_min"])
            common = b0.index.intersection(b_wf.index)
            for m in ["LN_OLS", "LN_free", "Person_QPM"]:
                diff = b_wf.loc[common, f"beta_{m}"] - b0.loc[common, f"beta_{m}"]
                agree = (b_wf.loc[common, f"reg_{m}"] == b0.loc[common, f"reg_{m}"]).mean()
                rows.append({
                    "system": tag, "variant": "all_workers_incl_WFH", "model": m, "n": len(common),
                    "mean_diff": float(diff.mean()), "max_abs_diff": float(diff.abs().max()),
                    "rmse": float(np.sqrt(np.mean(diff ** 2))), "regime_agree": float(agree),
                })
                print(f"  {tag:10s} | {'all_workers_incl_WFH':21s} | {m:10s}: mean_diff={diff.mean():+.4f}, "
                      f"RMSE={np.sqrt(np.mean(diff**2)):.4f}, reg_agree={agree*100:.1f}%")

    pd.DataFrame(rows).to_csv(f"{RES}/method_variants.csv", index=False)


def check_bootstrap_ci():
    print("\n================ 4. BOOTSTRAP (PAIRS & SPATIAL-BLOCK) vs ASYMPTOTIC SE CHECK ================")
    rng = np.random.default_rng(2026)
    configs = [
        ("UK_MSOA", "uk_msoa.npz", 300, 0.15, 50_000, "OECD-like functional"),
        ("UK_MSOA", "uk_msoa.npz", 500, 1.00, 50_000, "Morphological core"),
        ("FR_Commune", "fr_commune.npz", 300, 0.15, 50_000, "OECD-like functional"),
        ("FR_Commune", "fr_commune.npz", 500, 1.00, 50_000, "Morphological core"),
        ("US_County", "us_county.npz", 50, 0.15, 50_000, "Functional metro"),
        ("US_County", "us_county.npz", 100, 1.00, 50_000, "Morphological core"),
    ]
    rows = []
    B = 400
    for tag, npz_fn, d0, c0, n0, desc in configs:
        s = UrbanSystem.from_npz(tag, f"{DATA}/{npz_fn}")
        cs = s.build_density_cores(d0)
        res = s.delineate(cs, c0, y_key="odiac_annual")
        # Compute city centroids for 2x2x2 spatial blocking (quadrants/grid blocks)
        assign = res["assign"]
        valid = assign >= 0
        nc = cs["n_cores"]
        clon = np.bincount(assign[valid], weights=s.lon[valid] * s.pop[valid], minlength=nc) / np.maximum(res["N"], 1.0)
        clat = np.bincount(assign[valid], weights=s.lat[valid] * s.pop[valid], minlength=nc) / np.maximum(res["N"], 1.0)

        m = (res["N"] >= n0) & (res["Y"] > 0)
        N, Y, lon_c, lat_c = res["N"][m], res["Y"][m], clon[m], clat[m]
        M = len(N)
        # Spatial blocks: 4x4 quantile grid (~16 geographic blocks)
        bx = np.digitize(lon_c, np.quantile(lon_c, [0.25, 0.5, 0.75]))
        by = np.digitize(lat_c, np.quantile(lat_c, [0.25, 0.5, 0.75]))
        blk = bx * 4 + by
        uniq_blks = np.unique(blk)
        blk_indices = [np.where(blk == b)[0] for b in uniq_blks]

        f0 = fit_all_models(N, Y)
        boot_pairs = {k: [] for k in ["LN_OLS", "LN_free", "Gamma_GLM", "Person_QPM"]}
        boot_block = {k: [] for k in ["LN_OLS", "LN_free", "Gamma_GLM", "Person_QPM"]}
        for _ in range(B):
            ii = rng.integers(0, M, M)
            boot_pairs["LN_OLS"].append(fit_ln_ols(N[ii], Y[ii])["beta"])
            boot_pairs["LN_free"].append(fit_ln_free(N[ii], Y[ii])["beta"])
            boot_pairs["Gamma_GLM"].append(fit_gamma_glm(N[ii], Y[ii])["beta"])
            boot_pairs["Person_QPM"].append(fit_person_qpm(N[ii], Y[ii])["beta"])

            sb = rng.integers(0, len(blk_indices), len(blk_indices))
            jj = np.concatenate([blk_indices[b] for b in sb])
            boot_block["LN_OLS"].append(fit_ln_ols(N[jj], Y[jj])["beta"])
            boot_block["LN_free"].append(fit_ln_free(N[jj], Y[jj])["beta"])
            boot_block["Gamma_GLM"].append(fit_gamma_glm(N[jj], Y[jj])["beta"])
            boot_block["Person_QPM"].append(fit_person_qpm(N[jj], Y[jj])["beta"])

        print(f"\n  {tag} ({desc}: d={d0}, c={c0}, N>={n0}, M={M}, n_blocks={len(uniq_blks)}):")
        for k in ["LN_OLS", "LN_free", "Gamma_GLM", "Person_QPM"]:
            bp = np.array(boot_pairs[k])
            bb = np.array(boot_block[k])
            se_asym = f0[k]["se"]
            se_rob = f0[k].get("se_hc3", f0[k].get("se_robust", se_asym))
            print(f"    {k:10s}: beta={f0[k]['beta']:.3f} | se_asym={se_asym:.3f}, se_rob={se_rob:.3f}, "
                  f"se_pairBoot={bp.std():.3f} [{np.percentile(bp,2.5):.3f},{np.percentile(bp,97.5):.3f}], "
                  f"se_blkBoot={bb.std():.3f} [{np.percentile(bb,2.5):.3f},{np.percentile(bb,97.5):.3f}]")
            rows.append({
                "system": tag, "desc": desc, "d_min": d0, "c_min": c0, "N_min": n0, "M": M, "model": k,
                "beta": f0[k]["beta"], "se_asym": se_asym, "se_rob": se_rob,
                "se_pair_boot": float(bp.std()), "ci_pair_lo": float(np.percentile(bp, 2.5)), "ci_pair_hi": float(np.percentile(bp, 97.5)),
                "se_block_boot": float(bb.std()), "ci_block_lo": float(np.percentile(bb, 2.5)), "ci_block_hi": float(np.percentile(bb, 97.5)),
            })
    pd.DataFrame(rows).to_csv(f"{RES}/bootstrap_uncertainty.csv", index=False)


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "all"
    if mode in ("all", "gran"):
        check_granularity_coarsening()
    if mode in ("all", "fine"):
        check_grid_refinement()
    if mode in ("all", "var"):
        check_methodological_variants()
    if mode in ("all", "boot"):
        check_bootstrap_ci()

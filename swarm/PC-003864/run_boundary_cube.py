#!/usr/bin/env python3
"""
Phase 2: Run full 3D (d_min, c_min, N_min) boundary-cube x 6 fluctuation models across:
  - England & Wales (7,264 MSOAs + 331 LTLA coarsened check)
  - Metropolitan France (34,735 Communes + 1,234 EPCI coarsened check)
  - Contiguous United States (3,108 Counties)
across BOTH CO2 inventories:
  - ODIAC v2024 1 km annual 2021 (primary + 4-season & 1x-extraction robustness checks)
  - GRACED 2021 0.1 deg (Total4 + Power, Industry, Residential, GroundTransport)

Saves compact summary CSVs to ./.tmp/urban/results/ and prints key physics findings.
"""
import os, sys, time
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from city_delineation import UrbanSystem
from scaling_models import fit_all_models, fit_ln_ols, fit_ln_free, fit_gamma_glm, fit_person_qpm

BASE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(BASE, "data")
RES = os.path.join(BASE, "results")
os.makedirs(RES, exist_ok=True)


def run_grid_for_system(
    sys_obj,
    d_grid,
    c_grid,
    n_grid,
    y_keys=("odiac_annual",),
    min_cities=20,
    contiguous_commuting=False,
    use_all_workers_denom=False,
    compute_no_top1=True,
    label=None,
):
    tag = label or sys_obj.name
    t0 = time.time()
    records = []
    tot_pop = sys_obj.pop.sum()

    for di, d_min in enumerate(d_grid):
        core_state = sys_obj.build_density_cores(
            d_min,
            use_all_workers_denom=use_all_workers_denom,
            contiguous_commuting=contiguous_commuting,
        )
        if core_state is None:
            continue
        print(f"  [{tag}] d_min={d_min} ({di+1}/{len(d_grid)}, n_cores={core_state['n_cores']}, elapsed={time.time()-t0:.1f}s)", flush=True)

        for c_min in c_grid:
            # First get geometry & population once (independent of y_key!)
            base = sys_obj.delineate(core_state, c_min, y_key=y_keys[0])
            N_all = base["N"]
            A_all = base["A"]
            Nc_all = base["N_core"]

            # Precompute city totals for all requested y_keys
            y_dict = {y_keys[0]: (base["Y"], base["Y_core"])}
            assign = base["assign"]
            valid_u = assign >= 0
            a_v = assign[valid_u]
            c_mask = core_state["core_of"] >= 0
            c_v = core_state["core_of"][c_mask]
            n_cores = core_state["n_cores"]
            for yk in y_keys[1:]:
                yu = sys_obj.emissions[yk]
                y_dict[yk] = (
                    np.bincount(a_v, weights=yu[valid_u], minlength=n_cores),
                    np.bincount(c_v, weights=yu[c_mask], minlength=n_cores),
                )

            for n_min in n_grid:
                idx = np.where(N_all >= n_min)[0]
                if len(idx) < min_cities:
                    continue
                N = N_all[idx]
                A = A_all[idx]
                Nc = Nc_all[idx]
                M = len(N)
                lnN = np.log(N)
                lnA = np.log(np.maximum(A, 1e-6))
                var_lnN = float(np.var(lnN))
                if var_lnN < 1e-6:
                    continue
                beta_A = float(np.cov(lnN, lnA, ddof=0)[0, 1] / var_lnN)
                top1_share = float(N.max() / N.sum())
                pop_cov = float(N.sum() / tot_pop)
                ring_pop_frac = (N - Nc) / np.maximum(N, 1.0)
                mean_ring_frac = float(np.mean(ring_pop_frac))
                slope_ring_frac = float(np.cov(lnN, ring_pop_frac, ddof=0)[0, 1] / var_lnN)

                for yk in y_keys:
                    Y_all, Yc_all = y_dict[yk]
                    Y = Y_all[idx]
                    Yc = Yc_all[idx]
                    pos = Y > 0
                    M_pos = int(np.sum(pos))
                    if M_pos < min_cities:
                        continue
                    y_cov = float(Y.sum() / max(sys_obj.emissions[yk].sum(), 1e-12))

                    # Core vs ring per-capita emission contrast
                    sum_Nc = float(Nc.sum())
                    sum_Nr = float((N - Nc).sum())
                    sum_Yc = float(Yc.sum())
                    sum_Yr = float((Y - Yc).sum())
                    e_core = sum_Yc / max(sum_Nc, 1.0)
                    e_ring = sum_Yr / max(sum_Nr, 1.0) if sum_Nr > 1.0 else np.nan
                    ring_core_ratio = float(e_ring / max(e_core, 1e-12)) if np.isfinite(e_ring) else np.nan

                    # Fit all 6 fluctuation models!
                    fits = fit_all_models(N[pos], Y[pos])

                    rec = {
                        "system": tag,
                        "y_key": yk,
                        "d_min": float(d_min),
                        "c_min": float(c_min),
                        "N_min": float(n_min),
                        "M": M,
                        "M_pos": M_pos,
                        "pop_cov": pop_cov,
                        "y_cov": y_cov,
                        "log10_Nrange": float(np.log10(N.max() / N.min())),
                        "var_lnN": var_lnN,
                        "top1_share": top1_share,
                        "beta_A": beta_A,
                        "alpha_rho": 1.0 - beta_A,
                        "mean_ring_frac": mean_ring_frac,
                        "slope_ring_frac": slope_ring_frac,
                        "ring_core_e_ratio": ring_core_ratio,
                        "best_bic_model": fits["_best_bic_model"],
                        "best_bic_beta": fits["_best_bic_beta"],
                        "best_bic_regime": fits["_best_bic_regime"],
                        "dbic_hetero_ln": fits["_delta_bic_hetero_ln"],
                        "jensen_pred": fits["LN_free"]["jensen_shift_pred"],
                        "jensen_emp": fits["LN_OLS"]["beta"] - fits["LN_free"]["beta"],
                    }
                    for m in ["LN_OLS", "LN_free", "Gauss_d1", "Gauss_free", "Gamma_GLM", "Person_QPM"]:
                        fm = fits[m]
                        rec[f"beta_{m}"] = fm["beta"]
                        rec[f"se_{m}"] = fm["se"]
                        rec[f"dbic_{m}"] = fm["delta_bic"]
                        rec[f"reg_{m}"] = fm["regime"]
                        if "bic" in fm:
                            rec[f"bic_{m}"] = fm["bic"]
                        if m in ("LN_free", "Gauss_free"):
                            rec[f"delta_{m}"] = fm["delta"]
                    rec["se_hc3_LN_OLS"] = fits["LN_OLS"]["se_hc3"]
                    rec["se_rob_Gamma_GLM"] = fits["Gamma_GLM"]["se_robust"]
                    rec["se_rob_Person_QPM"] = fits["Person_QPM"]["se_robust"]
                    rec["sigma2_ln_OLS"] = fits["LN_OLS"]["sigma2_ln"]

                    # Leave-largest-city-out ("no dragon-king") check on total CO2 indicators
                    if compute_no_top1 and yk in ("odiac_annual", "graced_Total4") and M_pos > min_cities:
                        N_p, Y_p = N[pos], Y[pos]
                        i_max = int(np.argmax(N_p))
                        m_no1 = np.ones(len(N_p), dtype=bool)
                        m_no1[i_max] = False
                        rec["beta_LN_OLS_no1"] = fit_ln_ols(N_p[m_no1], Y_p[m_no1])["beta"]
                        rec["beta_LN_free_no1"] = fit_ln_free(N_p[m_no1], Y_p[m_no1])["beta"]
                        rec["beta_Gamma_no1"] = fit_gamma_glm(N_p[m_no1], Y_p[m_no1])["beta"]
                        rec["beta_Person_no1"] = fit_person_qpm(N_p[m_no1], Y_p[m_no1])["beta"]

                    records.append(rec)

    df = pd.DataFrame(records)
    print(f"[{tag}] {len(df)} grid cells evaluated in {time.time()-t0:.1f}s")
    return df


def summarize_cube(df, name):
    print(f"\n==================== SUMMARY: {name} ====================")
    for yk, sub in df.groupby("y_key"):
        print(f"  --- Indicator: {yk} (n_cells={len(sub)}) ---")
        for m in ["LN_OLS", "LN_free", "Gauss_d1", "Gauss_free", "Gamma_GLM", "Person_QPM"]:
            b = sub[f"beta_{m}"]
            reg = sub[f"reg_{m}"].value_counts(normalize=True).to_dict()
            rstr = ", ".join(f"{k[:4]}:{v*100:.0f}%" for k, v in sorted(reg.items()))
            print(f"    {m:11s}: beta med={b.median():.3f} [IQR {b.quantile(0.25):.3f}..{b.quantile(0.75):.3f}, "
                  f"full {b.min():.3f}..{b.max():.3f}] | {rstr}")
        bm = sub["best_bic_model"].value_counts(normalize=True).to_dict()
        print("    Best BIC model shares:", {k: f"{v*100:.1f}%" for k, v in bm.items()})
        print(f"    LN_free delta median={sub['delta_LN_free'].median():.3f} [IQR {sub['delta_LN_free'].quantile(0.25):.3f}..{sub['delta_LN_free'].quantile(0.75):.3f}]")
        print(f"    Jensen shift (OLS - LN_free): emp med={sub['jensen_emp'].median():+.4f}, pred med={sub['jensen_pred'].median():+.4f}, "
              f"corr={sub['jensen_emp'].corr(sub['jensen_pred']):.3f}")


if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "all"

    c_grid = [0.01, 0.03, 0.05, 0.10, 0.15, 0.20, 0.30, 0.40, 0.50, 0.70, 1.00]
    n_grid = [1_000, 5_000, 10_000, 20_000, 50_000, 100_000, 200_000]
    all_y = ["odiac_annual", "graced_Total4", "graced_Power", "graced_Industry", "graced_Residential", "graced_GroundTransport"]

    if which in ("all", "uk"):
        uk = UrbanSystem.from_npz("UK_MSOA", f"{DATA}/uk_msoa.npz")
        d_uk = [25, 50, 100, 150, 200, 300, 400, 500, 750, 1000, 1500, 2000, 3000, 4000]
        print("UK percolation curve (d_min, n_cores, giant_share, tot_pop_share, n_ge50k):")
        for r in uk.percolation_curve(d_uk):
            print(" ", r)
        df_uk = run_grid_for_system(uk, d_uk, c_grid, n_grid, y_keys=all_y, min_cities=20)
        df_uk.to_csv(f"{RES}/cube_uk_msoa.csv.gz", index=False)
        summarize_cube(df_uk, "UK_MSOA")

    if which in ("all", "fr"):
        fr = UrbanSystem.from_npz("FR_Commune", f"{DATA}/fr_commune.npz")
        d_fr = [15, 25, 50, 100, 150, 200, 300, 400, 500, 750, 1000, 1500, 2000, 3000]
        print("FR percolation curve:")
        for r in fr.percolation_curve(d_fr):
            print(" ", r)
        df_fr = run_grid_for_system(fr, d_fr, c_grid, n_grid, y_keys=all_y, min_cities=20)
        df_fr.to_csv(f"{RES}/cube_fr_commune.csv.gz", index=False)
        summarize_cube(df_fr, "FR_Commune")

    if which in ("all", "us"):
        us = UrbanSystem.from_npz("US_County", f"{DATA}/us_county.npz")
        d_us = [5, 10, 15, 25, 40, 50, 75, 100, 150, 200, 300, 400, 500, 750, 1000]
        print("US percolation curve:")
        for r in us.percolation_curve(d_us):
            print(" ", r)
        df_us = run_grid_for_system(us, d_us, c_grid, n_grid, y_keys=all_y, min_cities=20)
        df_us.to_csv(f"{RES}/cube_us_county.csv.gz", index=False)
        summarize_cube(df_us, "US_County")

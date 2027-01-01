#!/usr/bin/env python3
"""
Bias-free (Arnett-free) outer-ejecta gamma-ray heating ratio bootstrap (Ic / Ib)
and cross-catalog Spearman correlation checks across Rodriguez+2023, Liu+2016,
and Taddia+2018.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    python3 heating_and_crossmatch.py --seed 42 --out heating_and_crossmatch.json
"""
import argparse
import json
import os
import time
import numpy as np
import pandas as pd
from scipy import stats
import analyze_sesn_continuum as mod


def norm_sn(s):
    return str(s).strip().upper().replace("SN", "").replace(" ", "")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nboot", type=int, default=5000)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--out", default="heating_and_crossmatch.json")
    args = ap.parse_args()
    t0_s = time.time()

    dd = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
    liu_ew = pd.read_csv(os.path.join(dd, "liu2016_table4.csv"))
    liu_ew["Type"] = liu_ew["Type"].replace({"IB": "Ib", "IIB": "IIb"})
    rod = pd.read_csv(os.path.join(dd, "rodriguez2023_snsamp.csv"))
    t18 = pd.read_csv(os.path.join(dd, "taddia2018_table8.csv"))

    out = {"gamma_heating_ratio": {}, "arnett_hydro_mix_bias": {}, "crossmatch_correlations": {}}

    # Bias-free outer-ejecta gamma-ray heating ratios (Ic / Ib), avoiding Arnett M_ej bias
    rng = np.random.default_rng(args.seed)
    # 1) Paired Taddia+18 hydrodynamical models (same catalog, same SNe, bias-free Mej_hydro)
    t18_h = t18[t18["Mej_hydro"].notna() & t18["MNi_hydro"].notna() & t18["Ni56_mix"].notna()].copy()
    t18_h["MNi_Mej_h"] = t18_h["MNi_hydro"] / t18_h["Mej_hydro"]
    t18_h["eps_outer_h"] = t18_h["MNi_Mej_h"] * t18_h["Ni56_mix"]
    ib_h_mnimej = t18_h[t18_h["Type"] == "Ib"]["MNi_Mej_h"].values
    ic_h_mnimej = t18_h[t18_h["Type"] == "Ic"]["MNi_Mej_h"].values
    ib_h_eps = t18_h[t18_h["Type"] == "Ib"]["eps_outer_h"].values
    ic_h_eps = t18_h[t18_h["Type"] == "Ic"]["eps_outer_h"].values
    _, p_mw_h_mnimej = stats.mannwhitneyu(ib_h_mnimej, ic_h_mnimej)
    _, p_mw_h_eps = stats.mannwhitneyu(ib_h_eps, ic_h_eps)

    # 2) Rodriguez+23 tail-calibrated unbiased M_Ni (with flat t_esc ratio 1.00x across Ib/Ic) x Taddia+18 f_mix
    rod["Type_clean"] = rod["Type"].replace({"Ic (BL)": "Ic-bl"})
    ib_r_mni = rod[rod["Type_clean"] == "Ib"]["MNi"].dropna().values
    ic_r_mni = rod[rod["Type_clean"] == "Ic"]["MNi"].dropna().values
    ib_m = t18[t18["Type"] == "Ib"]["Ni56_mix"].dropna().values
    ic_m = t18[t18["Type"] == "Ic"]["Ni56_mix"].dropna().values
    _, p_mw_r_mni = stats.mannwhitneyu(ib_r_mni, ic_r_mni)
    _, p_mw_mix = stats.mannwhitneyu(ib_m, ic_m)

    b_h_mnimej, b_h_eps, b_r_mni, b_mix, b_unb_prod = [], [], [], [], []
    for _ in range(args.nboot):
        b_h_mnimej.append(
            np.median(rng.choice(ic_h_mnimej, len(ic_h_mnimej), replace=True))
            / np.median(rng.choice(ib_h_mnimej, len(ib_h_mnimej), replace=True))
        )
        b_h_eps.append(
            np.median(rng.choice(ic_h_eps, len(ic_h_eps), replace=True))
            / np.median(rng.choice(ib_h_eps, len(ib_h_eps), replace=True))
        )
        r_mni = np.median(rng.choice(ic_r_mni, len(ic_r_mni), replace=True)) / np.median(
            rng.choice(ib_r_mni, len(ib_r_mni), replace=True)
        )
        r_mix = np.median(rng.choice(ic_m, len(ic_m), replace=True)) / np.median(
            rng.choice(ib_m, len(ib_m), replace=True)
        )
        b_r_mni.append(r_mni)
        b_mix.append(r_mix)
        b_unb_prod.append(r_mni * r_mix)

    out["gamma_heating_ratio"] = {
        "nboot": int(args.nboot),
        "t18_hydro_paired_N_Ib_Ic": [int(len(ib_h_eps)), int(len(ic_h_eps))],
        "t18_hydro_MNi_Mej_Ib_Ic_med": [float(np.median(ib_h_mnimej)), float(np.median(ic_h_mnimej))],
        "t18_hydro_MNi_Mej_ratio": float(np.median(ic_h_mnimej) / np.median(ib_h_mnimej)),
        "t18_hydro_MNi_Mej_ci95": [float(np.quantile(b_h_mnimej, 0.025)), float(np.quantile(b_h_mnimej, 0.975))],
        "t18_hydro_MNi_Mej_MW_p": float(p_mw_h_mnimej),
        "t18_hydro_paired_eps_outer_Ib_Ic_med": [float(np.median(ib_h_eps)), float(np.median(ic_h_eps))],
        "t18_hydro_paired_eps_outer_ratio": float(np.median(ic_h_eps) / np.median(ib_h_eps)),
        "t18_hydro_paired_eps_outer_ci95": [float(np.quantile(b_h_eps, 0.025)), float(np.quantile(b_h_eps, 0.975))],
        "t18_hydro_paired_eps_outer_MW_p": float(p_mw_h_eps),
        "rod_full_MNi_N_Ib_Ic": [int(len(ib_r_mni)), int(len(ic_r_mni))],
        "rod_full_MNi_Ib_Ic_med": [float(np.median(ib_r_mni)), float(np.median(ic_r_mni))],
        "rod_full_MNi_ratio": float(np.median(ic_r_mni) / np.median(ib_r_mni)),
        "rod_full_MNi_ci95": [float(np.quantile(b_r_mni, 0.025)), float(np.quantile(b_r_mni, 0.975))],
        "rod_full_MNi_MW_p": float(p_mw_r_mni),
        "t18_Ni56_mix_ratio": float(np.median(ic_m) / np.median(ib_m)),
        "t18_Ni56_mix_ci95": [float(np.quantile(b_mix, 0.025)), float(np.quantile(b_mix, 0.975))],
        "t18_Ni56_mix_MW_p": float(p_mw_mix),
        "unbiased_MNi_times_fmix_ratio": float(
            (np.median(ic_r_mni) / np.median(ib_r_mni)) * (np.median(ic_m) / np.median(ib_m))
        ),
        "unbiased_MNi_times_fmix_ci95": [float(np.quantile(b_unb_prod, 0.025)), float(np.quantile(b_unb_prod, 0.975))],
    }
    print("Bias-free outer-ejecta gamma heating ratios (Ic / Ib):", json.dumps(out["gamma_heating_ratio"], indent=2))

    # Direct per-SN test of Arnett/Hydro M_ej bias vs Ni56_mix in Taddia+2018
    t18_ah = t18[t18["Mej_arnett"].notna() & t18["Mej_hydro"].notna() & t18["Ni56_mix"].notna()].copy()
    t18_ah["ratio_AH"] = t18_ah["Mej_arnett"] / t18_ah["Mej_hydro"]
    rho_ah_all, p_ah_all = stats.spearmanr(t18_ah["Ni56_mix"], t18_ah["ratio_AH"])
    t18_ah_norm = t18_ah[t18_ah["Type"].isin(["IIb", "Ib", "Ic"])]
    rho_ah_norm, p_ah_norm = stats.spearmanr(t18_ah_norm["Ni56_mix"], t18_ah_norm["ratio_AH"])
    _, p_kw_ah = stats.kruskal(*[t18_ah_norm[t18_ah_norm["Type"] == tp]["ratio_AH"].values for tp in ["IIb", "Ib", "Ic"]])
    by_tp_ah = {}
    for tp in ["IIb", "Ib", "Ic"]:
        vals = t18_ah_norm[t18_ah_norm["Type"] == tp]["ratio_AH"].values
        by_tp_ah[tp] = {
            "N": int(len(vals)),
            "median": float(np.median(vals)),
            "iqr": [float(np.quantile(vals, 0.25)), float(np.quantile(vals, 0.75))],
        }
    out["arnett_hydro_mix_bias"] = {
        "all_paired_N": int(len(t18_ah)),
        "all_spearman_rho": float(rho_ah_all),
        "all_spearman_p": float(p_ah_all),
        "normal_paired_N": int(len(t18_ah_norm)),
        "normal_spearman_rho": float(rho_ah_norm),
        "normal_spearman_p": float(p_ah_norm),
        "normal_KW_p": float(p_kw_ah),
        "by_type_ratio_Mej_arnett_over_hydro": by_tp_ah,
    }
    print(f"Direct Arnett/Hydro M_ej vs Ni56_mix: ALL(N={len(t18_ah)}) rho={rho_ah_all:+.3f} (p={p_ah_all:.4f}), Normal(N={len(t18_ah_norm)}) rho={rho_ah_norm:+.3f} (p={p_ah_norm:.4f}), KW p={p_kw_ah:.4f}")

    # Cross-catalog correlations (Rodriguez+2023 x Liu+2016 x Taddia+2018)
    rod["key"] = rod["SN"].map(norm_sn)
    t18["key"] = t18["SN"].map(norm_sn)
    for label, col, ecol, ep in [
        ("EWHeI5_t0", "EWHeI5", "e_EWHeI5", 0.0),
        ("EWHeI5_t10", "EWHeI5", "e_EWHeI5", 10.0),
        ("EWHa_t0", "EWHa", "e_EWHa", 0.0),
        ("EWHa_t10", "EWHa", "e_EWHa", 10.0),
    ]:
        pm = mod.phase_match_series(liu_ew, "ID", "Type", "Phase", col, ecol, t0=ep, half_win=7.0)
        pm["key"] = pm["SN"].map(norm_sn)
        jr = pm.merge(rod[["key", "Mej", "vpk", "MNi", "tLpk", "tesc", "l_vpk"]], on="key", how="inner")
        jrm = jr[jr["l_vpk"].isna() & jr["Mej"].notna()]
        jt = pm.merge(t18[["key", "Mej_hydro", "Ni56_mix"]], on="key", how="inner")
        entry = {"N_rod_all": int(len(jr)), "N_rod_exact": int(len(jrm)), "N_t18": int(len(jt)), "corrs": {}}
        for c in ["Mej", "MNi", "tLpk"]:
            if len(jrm) >= 6:
                rho, p = stats.spearmanr(jrm["val"], jrm[c])
                entry["corrs"][f"all_vs_{c}"] = {"N": int(len(jrm)), "rho": float(rho), "p": float(p)}
        j_ib = jrm[jrm["Type"] == "Ib"]
        if len(j_ib) >= 6:
            rho, p = stats.spearmanr(j_ib["val"], j_ib["MNi"] / j_ib["Mej"])
            entry["corrs"]["Ib_vs_MNi_over_Mej"] = {"N": int(len(j_ib)), "rho": float(rho), "p": float(p)}
        if len(jt) >= 6:
            rho, p = stats.spearmanr(jt["val"], jt["Ni56_mix"])
            entry["corrs"]["all_vs_Ni56_mix"] = {"N": int(len(jt)), "rho": float(rho), "p": float(p)}
        out["crossmatch_correlations"][label] = entry
        print(f"Crossmatch {label}: N_rod={len(jr)}(exact={len(jrm)}), N_t18={len(jt)} | {entry['corrs']}")

    out["runtime_sec"] = round(time.time() - t0_s, 2)
    with open(args.out, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE in {out['runtime_sec']}s -> {args.out}")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Merge two independent-start PT production runs (init_mode=hot and init_mode=anneal)
into a single pooled summary CSV & spectra CSV with honest combined uncertainties:
    SE_combined = max(SE_within, SE_between)
where SE_within = 0.5 * sqrt(SE_hot^2 + SE_ann^2) (block-aware within-run SE)
and SE_between = 0.5 * |mean_hot - mean_ann| (independent-start dispersion).
Also preserves explicit hot-vs-anneal columns and half-run aging columns for
direct equilibration verification in analyze_all.py.
"""
import os
import sys
import numpy as np
import pandas as pd


def merge_pair(hot_prefix, ann_prefix, out_prefix, ti_prefix=None):
    hot_sum = hot_prefix + "_summary.csv"
    ann_sum = ann_prefix + "_summary.csv"
    hot_spec = hot_prefix + "_spectra.csv"
    ann_spec = ann_prefix + "_spectra.csv"

    with open(hot_sum) as f:
        hdr_hot = f.readline().strip()
    with open(ann_sum) as f:
        hdr_ann = f.readline().strip()

    dh = pd.read_csv(hot_sum, comment="#").sort_values("T").reset_index(drop=True)
    da = pd.read_csv(ann_sum, comment="#").sort_values("T").reset_index(drop=True)
    assert len(dh) == len(da), f"Row mismatch: {len(dh)} vs {len(da)}"
    assert np.allclose(dh["T"].values, da["T"].values, rtol=1e-5), "Temperature grid mismatch"

    out = pd.DataFrame()
    cols = list(dh.columns)
    err_cols = {c for c in cols if c.endswith("_err")}

    warm_cols = {"e_anh", "s_anh", "G_fluct", "esc_frac"}
    for c in cols:
        if c in err_cols:
            base = c[:-4]
            if base in warm_cols:
                h_has = dh["G_fluct"].values > 0
                a_has = da["G_fluct"].values > 0
                se_both = np.maximum(
                    0.5 * np.sqrt(dh[c].values ** 2 + da[c].values ** 2),
                    0.5 * np.abs(dh[base].values - da[base].values),
                )
                out[c] = np.where(h_has & a_has, se_both, np.where(h_has, dh[c].values, da[c].values))
            else:
                se_within = 0.5 * np.sqrt(dh[c].values ** 2 + da[c].values ** 2)
                se_between = 0.5 * np.abs(dh[base].values - da[base].values)
                out[c] = np.maximum(se_within, se_between)
        elif c in warm_cols:
            h_has = dh["G_fluct"].values > 0
            a_has = da["G_fluct"].values > 0
            out[c] = np.where(h_has & a_has, 0.5 * (dh[c].values + da[c].values), np.where(h_has, dh[c].values, da[c].values))
        elif c == "n_neg_tot":
            out[c] = (dh[c].values + da[c].values).astype(int)
        elif c == "nve_dE":
            out[c] = np.maximum(dh[c].values, da[c].values)
        elif c == "Fs_min":
            out[c] = np.maximum(dh[c].values, da[c].values)  # conservative worst-case residual F_s
        elif c == "tau_alpha":
            # Only report finite tau_alpha if BOTH runs measured a finite crossing (>0)
            th = dh[c].values
            ta = da[c].values
            out[c] = np.where((th > 0) & (ta > 0), 0.5 * (th + ta), 0.0)
        elif c == "t_prod_lj":
            out[c] = dh[c].values + da[c].values
        elif c == "t_equil_lj":
            out[c] = 0.5 * (dh[c].values + da[c].values)
        else:
            out[c] = 0.5 * (dh[c].values + da[c].values)

    # Append explicit hot-vs-anneal columns for independent-start & amorphousness audit
    for col, tag in [
        ("epot", "epot"), ("htot", "htot"), ("rho", "rho"),
        ("e_IS", "eIS"), ("G_IS", "GIS"), ("s_harm", "sharm"), ("tau_alpha", "tau")
    ]:
        out[f"{tag}_hot"] = dh[col].values
        out[f"{tag}_ann"] = da[col].values
        if f"{col}_err" in dh.columns:
            out[f"{tag}_se_indep"] = np.sqrt(dh[f"{col}_err"].values ** 2 + da[f"{col}_err"].values ** 2)
    if "Q6_IS" in dh.columns and "Q6_IS" in da.columns:
        out["Q6_hot"] = dh["Q6_IS"].values
        out["Q6_ann"] = da["Q6_IS"].values
        out["Q6_max_indep"] = np.maximum(dh["Q6_IS"].values, da["Q6_IS"].values)

    ti_hdr = ""
    if ti_prefix is not None:
        ti_sum = ti_prefix + "_summary.csv"
        with open(ti_sum) as f:
            ti_hdr = " | ti_leg=(" + f.readline().lstrip("# ").strip() + ")"
        dti = pd.read_csv(ti_sum, comment="#").sort_values("T").reset_index(drop=True)
        # Keep only strictly higher temperatures than window max
        T_wmax = out["T"].max()
        dti = dti[dti["T"] > T_wmax + 1e-5].copy()
        for col, tag in [
            ("epot", "epot"), ("htot", "htot"), ("rho", "rho"),
            ("e_IS", "eIS"), ("G_IS", "GIS"), ("s_harm", "sharm"), ("tau_alpha", "tau")
        ]:
            dti[f"{tag}_hot"] = dti[col].values
            dti[f"{tag}_ann"] = dti[col].values
            if f"{col}_err" in dti.columns:
                dti[f"{tag}_se_indep"] = dti[f"{col}_err"].values
        if "Q6_IS" in dti.columns:
            dti["Q6_hot"] = dti["Q6_IS"].values
            dti["Q6_ann"] = dti["Q6_IS"].values
            dti["Q6_max_indep"] = dti["Q6_IS"].values
        out = pd.concat([out, dti[out.columns]], ignore_index=True).sort_values("T").reset_index(drop=True)

    out_sum = out_prefix + "_summary.csv"
    os.makedirs(os.path.dirname(out_sum) or ".", exist_ok=True)
    with open(out_sum, "w") as f:
        f.write(f"{hdr_hot} | merged_with_anneal=true ({hdr_ann.lstrip('# ').strip()}){ti_hdr}\n")
        out.to_csv(f, index=False, float_format="%.9g")

    # Merge spectra CSV
    if os.path.exists(hot_spec) and os.path.exists(ann_spec):
        sh = pd.read_csv(hot_spec)
        sa = pd.read_csv(ann_spec)
        sm = sh.copy()
        for c in ("G_NA_bin", "cnt_bin", "lnw_bin"):
            sm[c] = 0.5 * (sh[c].values + sa[c].values)
        if ti_prefix is not None and os.path.exists(ti_prefix + "_spectra.csv"):
            sti = pd.read_csv(ti_prefix + "_spectra.csv")
            T_wmax = dh["T"].max()
            sti = sti[sti["T"] > T_wmax + 1e-5]
            sm = pd.concat([sm, sti], ignore_index=True)
        sm.to_csv(out_prefix + "_spectra.csv", index=False, float_format="%.9g")

    print(f"Merged {hot_prefix} + {ann_prefix}" + (f" + {ti_prefix}" if ti_prefix else "") + f" -> {out_prefix} ({len(out)} Ts)")


if __name__ == "__main__":
    if len(sys.argv) not in (4, 5):
        print("Usage: merge_runs.py <hot_prefix> <anneal_prefix> <out_prefix> [ti_prefix]")
        sys.exit(1)
    merge_pair(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4] if len(sys.argv) == 5 else None)

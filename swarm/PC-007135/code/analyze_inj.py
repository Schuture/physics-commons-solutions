"""Comprehensive analysis and data-table builder for PC-007135.

Supports two modes:
  1. Single-run inspection (backward compatible):
       python3 analyze_inj.py --t_min 25.0 <run_dir> [<run_dir2> ...]
  2. Full dataset aggregation into submission/data/ (reads raw PIC run dirs plus
     fallback original CSVs for runs not re-executed):
       python3 analyze_inj.py --build-data --runs-dir runs --data-dir data --orig-dir data
"""
import argparse
import json
import os
import sys
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit


def ratio_sem(num, den):
    n = len(num)
    if n < 2:
        return 0.0
    m = np.mean(num) / max(1e-30, np.mean(den))
    r = (num - m * den) / max(1e-30, np.mean(den))
    return float(np.std(r, ddof=1) / np.sqrt(n))


def compute_thresh_row(ht, thr, t_min=0.0, z_min=0.75, use_is_up=True):
    m = (ht["thr_Te"] == thr) & (ht["eps0_Te"] <= 2.0) & (ht["t_ci"] >= t_min)
    if "z0_di" in ht.columns:
        m = m & (ht["z0_di"].abs() >= z_min)
    elif use_is_up:
        m = m & (ht["is_up"] == 1)
    s = ht[m]
    if len(s) < 5:
        return None
    dE = (s["eps_Te"] - s["eps0_Te"]).values
    Wt = (s["Wid_Te"] + s["Wni_Te"]).values
    mW = float(np.mean(Wt))
    fni_p = s["Wni_Te"].values / np.maximum(1e-12, Wt)
    fnie_p = s["Wnie_Te"].values / np.maximum(1e-12, Wt)
    fpar_p = s["Wpar_Te"].values / np.maximum(1e-12, Wt)
    return {
        "thr_Te": float(thr),
        "n_up": int(len(s)),
        "t_med": float(s["t_ci"].median()),
        "mean_dE": float(np.mean(dE)),
        "mean_Wid": float(np.mean(s["Wid_Te"])),
        "mean_Wni": float(np.mean(s["Wni_Te"])),
        "mean_Wnie": float(np.mean(s["Wnie_Te"])),
        "mean_Whall": float(np.mean(s["Whall_Te"])),
        "mean_Wpar": float(np.mean(s["Wpar_Te"])),
        "mean_Wperp": float(np.mean(s["Wperp_Te"])),
        "mean_Wniperp": float(np.mean(s["Wniperp_Te"])),
        "f_ni": float(np.mean(s["Wni_Te"]) / mW),
        "f_ni_se": ratio_sem(s["Wni_Te"].values, Wt),
        "f_id": float(np.mean(s["Wid_Te"]) / mW),
        "f_id_se": ratio_sem(s["Wid_Te"].values, Wt),
        "f_nie": float(np.mean(s["Wnie_Te"]) / mW),
        "f_nie_se": ratio_sem(s["Wnie_Te"].values, Wt),
        "f_hall": float(np.mean(s["Whall_Te"]) / mW),
        "f_hall_se": ratio_sem(s["Whall_Te"].values, Wt),
        "f_par": float(np.mean(s["Wpar_Te"]) / mW),
        "f_par_se": ratio_sem(s["Wpar_Te"].values, Wt),
        "f_perp": float(np.mean(s["Wperp_Te"]) / mW),
        "f_perp_se": ratio_sem(s["Wperp_Te"].values, Wt),
        "f_niperp": float(np.mean(s["Wniperp_Te"]) / mW),
        "f_nieperp": float((np.mean(s["Wnie_Te"]) - np.mean(s["Wpar_Te"])) / mW),
        "med_f_ni": float(np.median(fni_p)),
        "med_f_nie": float(np.median(fnie_p)),
        "med_f_par": float(np.median(fpar_p)),
        "p_ni_ge_09": float(np.mean(fni_p >= 0.9)),
        "p_ni_ge_05": float(np.mean(fni_p >= 0.5)),
        "p_nie_ge_09": float(np.mean(fnie_p >= 0.9)),
        "p_par_ge_05": float(np.mean(fpar_p >= 0.5)),
        "closure_max": float(np.max(np.abs(Wt - dE))),
    }


def analyze_run(outdir, t_min_ci=0.0):
    p = json.load(open(os.path.join(outdir, "params.json")))
    ts = pd.read_csv(os.path.join(outdir, "timeseries.csv"))
    ht = pd.read_csv(os.path.join(outdir, "tracers_thresh.csv"))
    sp = pd.read_csv(os.path.join(outdir, "spectra.csv"))

    er = np.gradient(ts["psi_rec"].values, ts["t_ci"].values)
    er_pk = float(np.max(er))
    er_mean_late = float(np.mean(er[ts["t_ci"].values >= 0.3 * ts["t_ci"].iloc[-1]]))
    rel_dE = float(np.max(np.abs(ts["rel_dE"].values)))
    Ke0 = float(ts["K_e"].iloc[0])
    dE_Ke0 = float(np.max(np.abs(ts["E_tot"].values - ts["E_tot"].iloc[0])) / Ke0)
    max_divE = float(np.max(ts["divE_err"].values))

    ebin = np.array([float(c) for c in sp.columns[1:]])
    f0 = sp.iloc[0, 1:].values.astype(float)
    ff = sp.iloc[-1, 1:].values.astype(float)
    dN_tot = np.sum(ff)
    E_tot_e = np.sum(ff * ebin)
    fE_10 = float(np.sum((ff * ebin)[ebin >= 10.0]) / E_tot_e)
    fE_14 = float(np.sum((ff * ebin)[ebin >= 14.0]) / E_tot_e)
    fE_20 = float(np.sum((ff * ebin)[ebin >= 20.0]) / E_tot_e)

    rows = []
    for thr in sorted(ht["thr_Te"].unique()):
        st = compute_thresh_row(ht, float(thr), t_min=t_min_ci, z_min=0.75)
        if st is not None:
            rows.append(st)

    print(f"\n=== {os.path.basename(outdir)} (Bg/B0={p['bg_ratio']}, beta_e={p['beta_e']}, mi={p['mi']}, Lx={p['Lx_di']}, dx={p['dx']}, ppc={p['ppc']}, ms={p['mom_smooth']}) ===")
    print(f"  ER_pk={er_pk:.4f}, psi_f={ts['psi_rec'].iloc[-1]:.4f}, max|dE/E0|={rel_dE:.3e}, max|dE/Ke0|={dE_Ke0:.3e}, closure_Te={p['max_closure_err_Te']:.2e}")
    print(f"  fE(>=10/14/20 Te) = {100*fE_10:.1f}% / {100*fE_14:.1f}% / {100*fE_20:.1f}%")
    if rows:
        df = pd.DataFrame(rows)
        cols = ["thr_Te", "n_up", "t_med", "f_ni", "f_ni_se", "f_id", "f_par", "f_perp", "f_niperp", "f_nie", "f_hall", "med_f_ni", "p_ni_ge_09"]
        print(df[cols].to_string(index=False, float_format=lambda x: f"{x:.3f}"))
    return {"name": os.path.basename(outdir), "params": p, "er_pk": er_pk, "er_late": er_mean_late,
            "psi_f": float(ts["psi_rec"].iloc[-1]), "rel_dE": rel_dE, "dE_Ke0": dE_Ke0, "rows": rows}


def fit_dahlin(bgs, f_id, f_perp):
    bgs = np.asarray(bgs, dtype=float)
    f_id = np.asarray(f_id, dtype=float)
    f_perp = np.asarray(f_perp, dtype=float)
    # 1-param Dahlin+16 Eq. (5): f_id = A / (1 + bg^2)
    g = 1.0 / (1.0 + bgs ** 2)
    A1 = float(np.sum(f_id * g) / np.sum(g ** 2))
    rmse1 = float(np.sqrt(np.mean((f_id - A1 * g) ** 2)))
    # 2-param: A / (1 + c * bg^2)
    p2, _ = curve_fit(lambda x, A, c: A / (1.0 + c * x ** 2), bgs, f_id, p0=[A1, 1.0], bounds=([0, 0], [2, 10]))
    rmse2 = float(np.sqrt(np.mean((f_id - p2[0] / (1.0 + p2[1] * bgs ** 2)) ** 2)))
    # f_perp: A / (1 + c * bg * sqrt(1 + bg^2))
    pp, _ = curve_fit(lambda x, A, c: A / (1.0 + c * x * np.sqrt(1.0 + x ** 2)),
                      bgs, f_perp, p0=[f_perp[0], 1.5], bounds=([0, 0], [2, 20]))
    rmsep = float(np.sqrt(np.mean((f_perp - pp[0] / (1.0 + pp[1] * bgs * np.sqrt(1.0 + bgs ** 2))) ** 2)))
    return {
        "fid_1param_A": A1, "fid_1param_rmse": rmse1,
        "fid_2param_A": float(p2[0]), "fid_2param_c": float(p2[1]), "fid_2param_rmse": rmse2,
        "fperp_A": float(pp[0]), "fperp_c": float(pp[1]), "fperp_rmse": rmsep,
        "bg": bgs.tolist(), "f_id": f_id.tolist(), "f_ni": (1.0 - f_id).tolist(), "f_perp": f_perp.tolist(),
    }


def build_all_data(runs_dir, data_dir, orig_dir):
    """Aggregate raw runs into compact reproducible CSV/JSON files inside data_dir."""
    os.makedirs(data_dir, exist_ok=True)
    orig_master = pd.read_csv(os.path.join(orig_dir, "master_summary.csv"))

    all_tags = ["ff_bg00", "ff_bg02", "ff_bg05", "ff_bg10", "ff_bg20",
                "conv_bg02_ms0", "conv_bg02_beta08", "conv_bg02_Lx38", "gate_bg02"]

    master_rows = []
    thresh_rows = []
    thermal_rows = []
    hist_rows = []
    time_rows = []

    for tag in all_tags:
        rdir = os.path.join(runs_dir, tag)
        has_raw = os.path.exists(os.path.join(rdir, "params.json"))
        if has_raw:
            p = json.load(open(os.path.join(rdir, "params.json")))
            ts = pd.read_csv(os.path.join(rdir, "timeseries.csv"))
            sp = pd.read_csv(os.path.join(rdir, "spectra.csv"))
            ht = pd.read_csv(os.path.join(rdir, "tracers_thresh.csv"))
            tf = pd.read_csv(os.path.join(rdir, "tracers_final.csv"))
            # Save compact timeseries & spectra into data_dir
            ts.to_csv(os.path.join(data_dir, f"{tag}_ts.csv"), index=False)
            sp.to_csv(os.path.join(data_dir, f"{tag}_spectra.csv"), index=False)
            sp_layer_path = os.path.join(rdir, "spectra_layer.csv")
            if os.path.exists(sp_layer_path):
                pd.read_csv(sp_layer_path).to_csv(os.path.join(data_dir, f"{tag}_spectra_layer.csv"), index=False)
            if tag == "ff_bg02" and os.path.exists(os.path.join(rdir, "fields_end.csv")):
                pd.read_csv(os.path.join(rdir, "fields_end.csv")).to_csv(
                    os.path.join(data_dir, "ff_bg02_fields_end.csv"), index=False)

            eb = np.array([float(c) for c in sp.columns[1:]])
            ff = sp.iloc[-1, 1:].values.astype(float)
            er = np.gradient(ts["psi_rec"].values, ts["t_ci"].values)
            thr_z = round(0.4 / p["beta_e"], 1)
            thr_use = 5.0 if abs(thr_z - 5.0) < 0.5 else 10.0

            st_all = compute_thresh_row(ht, thr_use, t_min=0.0, z_min=0.75)
            st_mat = compute_thresh_row(ht, thr_use, t_min=25.0, z_min=0.75)

            row = {
                "run": tag, "bg": p["bg_ratio"], "beta_e": p["beta_e"], "Lx_di": p["Lx_di"],
                "delta_di": p["delta_di"], "dx": p["dx"], "ppc": p["ppc"], "mom_smooth": p["mom_smooth"],
                "thr_zhang_Te": thr_use, "ER_pk": float(er.max()), "psi_f": float(ts["psi_rec"].iloc[-1]),
                "max_dE_E0": float(ts["rel_dE"].abs().max()),
                "max_dE_Ke0": float((ts["E_tot"] - ts["E_tot"].iloc[0]).abs().max() / ts["K_e"].iloc[0]),
                "max_divE": float(ts["divE_err"].max()), "max_divB": float(ts["divB_err"].max()),
                "closure_Te": p["max_closure_err_Te"], "parperp_Te": p["max_parperp_err_Te"],
                "fN_thr": float(ff[eb >= thr_use].sum() / ff.sum()),
                "fE_thr": float((ff * eb)[eb >= thr_use].sum() / (ff * eb).sum()),
            }
            for pref, st in [("all_", st_all), ("mat_", st_mat)]:
                if st:
                    for k in ["n_up", "t_med", "f_ni", "f_ni_se", "f_id", "f_id_se",
                              "f_nie", "f_nie_se", "f_hall", "f_hall_se", "f_par", "f_par_se",
                              "f_perp", "f_perp_se", "f_niperp", "f_nieperp",
                              "med_f_ni", "p_ni_ge_09", "p_ni_ge_05", "p_nie_ge_09"]:
                        col_k = "n" if k == "n_up" else k
                        row[pref + col_k] = st[k]
            master_rows.append(row)

            # Full threshold scan (mature + all_t)
            for win_name, tmin in [("mat", 25.0), ("all", 0.0)]:
                for thr in sorted(ht["thr_Te"].unique()):
                    st = compute_thresh_row(ht, float(thr), t_min=tmin, z_min=0.75)
                    if st is None:
                        continue
                    trow = {"run": tag, "bg": p["bg_ratio"], "beta_e": p["beta_e"], "window": win_name}
                    trow.update(st)
                    thresh_rows.append(trow)

            # Thermal bias control (|z0| > 2.5 d_i, epsmax < 2.5 Te)
            thc = tf[(tf["z0_di"].abs() > 2.5) & (tf["epsmax_Te"] < 2.5)]
            t_end_ci = float(ts["t_ci"].iloc[-1])
            for thr_eval in ([5.0, 10.0] if abs(p["beta_e"] - 0.08) < 1e-3 else [10.0, 14.0, 16.0, 20.0]):
                st_e = compute_thresh_row(ht, thr_eval, t_min=25.0, z_min=0.75)
                if st_e is None:
                    continue
                scale = st_e["t_med"] / t_end_ci
                dE_m = st_e["mean_dE"]
                b_ni = float(thc["Wni_Te"].mean())
                b_nie = float(thc["Wnie_Te"].mean())
                b_hall = float(thc["Whall_Te"].mean())
                thermal_rows.append({
                    "run": tag, "bg": p["bg_ratio"], "beta_e": p["beta_e"], "thr_Te": thr_eval,
                    "n_th": int(len(thc)), "t_med": st_e["t_med"], "mean_dE": dE_m,
                    "bias_Wni_Te": b_ni, "bias_Wnie_Te": b_nie, "bias_Whall_Te": b_hall,
                    "raw_f_ni": st_e["f_ni"], "corr_f_ni": st_e["f_ni"] - scale * b_ni / dE_m,
                    "raw_f_nie": st_e["f_nie"], "corr_f_nie": st_e["f_nie"] - scale * b_nie / dE_m,
                    "raw_f_hall": st_e["f_hall"], "corr_f_hall": st_e["f_hall"] - scale * b_hall / dE_m,
                })

            # Histograms for 5-point bg sweep at thr in {10, 14, 16, 20}
            if tag.startswith("ff_bg"):
                bins = np.linspace(-0.5, 1.4, 28)
                bc = 0.5 * (bins[:-1] + bins[1:])
                for thr_h in [10.0, 14.0, 16.0, 20.0]:
                    sub = ht[(ht["thr_Te"] == thr_h) & (ht["z0_di"].abs() >= 0.75) & (ht["eps0_Te"] <= 2.0) & (ht["t_ci"] >= 25.0)]
                    fni_p = sub["Wni_Te"].values / np.maximum(1e-12, (sub["Wid_Te"] + sub["Wni_Te"]).values)
                    hist, _ = np.histogram(fni_p, bins=bins, density=True)
                    for xval, hval in zip(bc, hist):
                        hist_rows.append({"run": tag, "bg": p["bg_ratio"], "thr_Te": thr_h,
                                          "f_ni_bin": float(xval), "density": float(hval)})

            # Time-binned reversal for ff_bg02 at thr in {10, 14, 16, 20}
            if tag == "ff_bg02":
                for thr_t in [10.0, 14.0, 16.0, 20.0]:
                    sub0 = ht[(ht["thr_Te"] == thr_t) & (ht["z0_di"].abs() >= 0.75) & (ht["eps0_Te"] <= 2.0)].copy()
                    sub0["Wt"] = sub0["Wid_Te"] + sub0["Wni_Te"]
                    for a, b in [(0, 15), (15, 20), (20, 25), (25, 30), (30, 36)]:
                        sub = sub0[(sub0["t_ci"] >= a) & (sub0["t_ci"] < b)]
                        if len(sub) < 10:
                            continue
                        wt = float(sub["Wt"].mean())
                        fni_p = sub["Wni_Te"].values / np.maximum(1e-12, sub["Wt"].values)
                        time_rows.append({
                            "thr_Te": thr_t, "t_lo": a, "t_hi": b, "t_mid": 10.0 if a == 0 else 0.5 * (a + b),
                            "n_up": int(len(sub)),
                            "f_ni": float(sub["Wni_Te"].mean() / wt),
                            "f_id": float(sub["Wid_Te"].mean() / wt),
                            "f_nie": float(sub["Wnie_Te"].mean() / wt),
                            "f_hall": float(sub["Whall_Te"].mean() / wt),
                            "f_par": float(sub["Wpar_Te"].mean() / wt),
                            "f_perp": float(sub["Wperp_Te"].mean() / wt),
                            "f_niperp": float(sub["Wniperp_Te"].mean() / wt),
                            "p_ni_ge_09": float(np.mean(fni_p >= 0.9)),
                        })
        else:
            # Keep original master_summary row and original ts/spectra
            orow = orig_master[orig_master["run"] == tag]
            if len(orow) > 0:
                master_rows.append(orow.iloc[0].to_dict())

    mdf = pd.DataFrame(master_rows)
    mdf.to_csv(os.path.join(data_dir, "master_summary.csv"), index=False)

    tdf = pd.DataFrame(thresh_rows)
    tdf.to_csv(os.path.join(data_dir, "threshold_scan.csv"), index=False)

    if thermal_rows:
        pd.DataFrame(thermal_rows).to_csv(os.path.join(data_dir, "thermal_bias_control.csv"), index=False)
    if hist_rows:
        pd.DataFrame(hist_rows).to_csv(os.path.join(data_dir, "hist_fni_mature.csv"), index=False)
    if time_rows:
        pd.DataFrame(time_rows).to_csv(os.path.join(data_dir, "time_bins_bg02.csv"), index=False)

    # Fit Dahlin+16 scaling across thresholds for the 5-point bg sweep
    sweep_tags = ["ff_bg00", "ff_bg02", "ff_bg05", "ff_bg10", "ff_bg20"]
    fits_out = {"esirkepov_s0_check": json.load(open(os.path.join(orig_dir, "fits_summary.json")))["esirkepov_s0_check"]}
    for win in ["mat", "all"]:
        fits_out[f"{win}_by_thr"] = {}
        for thr in [6.0, 8.0, 10.0, 12.0, 14.0, 15.0, 16.0, 18.0, 20.0, 25.0]:
            sub = tdf[(tdf["run"].isin(sweep_tags)) & (tdf["window"] == win) & (tdf["thr_Te"] == thr)].sort_values("bg")
            if len(sub) == 5:
                fits_out[f"{win}_by_thr"][str(int(thr))] = fit_dahlin(sub["bg"].values, sub["f_id"].values, sub["f_perp"].values)
                fits_out[f"{win}_by_thr"][str(int(thr))]["p90"] = sub["p_ni_ge_09"].tolist()
                fits_out[f"{win}_by_thr"][str(int(thr))]["f_par"] = sub["f_par"].tolist()
                fits_out[f"{win}_by_thr"][str(int(thr))]["f_niperp"] = sub["f_niperp"].tolist()
        # Keep top-level 'mat' and 'all' keys at 10 Te for backward compatibility, plus 'mat_14Te' and 'mat_16Te'
        if "10" in fits_out[f"{win}_by_thr"]:
            fits_out[win] = fits_out[f"{win}_by_thr"]["10"]
    with open(os.path.join(data_dir, "fits_summary.json"), "w") as f:
        json.dump(fits_out, f, indent=2)
    print(f"Built master_summary.csv ({len(mdf)} runs), threshold_scan.csv ({len(tdf)} rows), "
          f"thermal_bias_control.csv ({len(thermal_rows)} rows), fits_summary.json in {data_dir}")


if __name__ == "__main__":
    if "--build-data" in sys.argv:
        ap = argparse.ArgumentParser()
        ap.add_argument("--build-data", action="store_true")
        ap.add_argument("--runs-dir", default="runs")
        ap.add_argument("--data-dir", default="data")
        ap.add_argument("--orig-dir", default="data")
        args = ap.parse_args()
        build_all_data(args.runs_dir, args.data_dir, args.orig_dir)
    else:
        t0 = 0.0
        args = sys.argv[1:]
        if len(args) >= 2 and args[0] == "--t_min":
            t0 = float(args[1])
            args = args[2:]
        for d in args:
            if os.path.exists(os.path.join(d, "params.json")):
                analyze_run(d, t_min_ci=t0)

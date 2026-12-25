#!/usr/bin/env python3
"""Comprehensive summary, statistical tests, and plots for PC-003908."""
import argparse, os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import spearmanr, linregress


def boot_mean_ci(df, col, n_boot=1000, seed=0):
    rng = np.random.default_rng(seed)
    cids = df["cfg_id"].unique()
    grp = [df.loc[df["cfg_id"] == c, col].values for c in cids]
    vals = df[col].values
    if len(vals) == 0:
        return np.nan, np.nan, np.nan
    m = float(np.mean(vals))
    if len(cids) < 2:
        return m, m, m
    bs = [np.mean(np.concatenate([grp[i] for i in rng.integers(0, len(cids), size=len(cids))]))
          for _ in range(n_boot)]
    return m, float(np.quantile(bs, 0.025)), float(np.quantile(bs, 0.975))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prefixes", nargs="+", required=True, help="label:prefix")
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    metrics = [
        "f_pw", "f_pw_exc", "f_T", "f_L", "f_res",
        "K_cc", "K_eff_cc", "K_ws", "K_eff_ws",
        "K_cc_abs", "K_eff_cc_abs", "K_ws_abs", "K_eff_ws_abs",
        "K_omp", "K_eff_omp", "K_omp_abs", "K_eff_omp_abs", "K_omp_1pct",
        "f_qlv_omp", "f_unexpl_omp", "K_cr", "K_eff_cr", "PR", "N_PR", "pr_res",
    ]

    summary_rows, tail_rows, noL_rows = [], [], []
    all_data = {}
    for spec in args.prefixes:
        label, pref = spec.split(":", 1)
        mpath = pref + "_modes.csv"
        if not os.path.exists(mpath):
            print("Missing", mpath)
            continue
        df = pd.read_csv(mpath)
        all_data[label] = (df, pref)
        N = int(df["N"].iloc[0])

        dt = df[df["is_lowest_tail"] == 1]
        if len(dt):
            tr = dict(label=label, N=N, n_cfg=int(dt["cfg_id"].nunique()), n_modes=len(dt),
                      om_over_wBP=float(dt["om_over_wBP"].mean()))
            for col in metrics:
                if col in dt.columns:
                    m, lo, hi = boot_mean_ci(dt, col)
                    tr[col] = m; tr[col + "_lo"] = lo; tr[col + "_hi"] = hi
            tail_rows.append(tr)

        for b in sorted([b for b in df["bin_fb"].unique() if b > 0]):
            db = df[df["bin_fb"] == b]
            row = dict(label=label, N=N, bin_fb=b, n_cfg=int(db["cfg_id"].nunique()), n_modes=len(db),
                       om_mean=float(db["omega"].mean()), om_over_wBP_mean=float(db["om_over_wBP"].mean()),
                       M_pw_frac=float(db["f_pw_null"].mean()))
            for col in metrics:
                if col in db.columns:
                    m, lo, hi = boot_mean_ci(db, col)
                    row[col] = m; row[col + "_lo"] = lo; row[col + "_hi"] = hi
            for kc in ("K_cc", "K_ws", "K_cc_abs", "K_ws_abs", "K_omp", "K_omp_abs", "K_eff_ws", "K_eff_omp"):
                if kc in row:
                    row[kc + "_per_N"] = row[kc] / N
            summary_rows.append(row)

            # Transverse-dominated subset (f_L < 0.05) — separates discrete L-phonon shell spikes!
            dnb = db[db["f_L"] < 0.05]
            if len(dnb) >= 10:
                rn = dict(label=label, N=N, bin_fb=b, n_modes=len(dnb))
                for col in ("f_pw", "f_T", "f_L", "f_res", "K_cc", "K_cc_abs", "K_ws", "K_ws_abs",
                            "K_omp", "K_omp_abs", "f_qlv_omp", "f_unexpl_omp", "N_PR"):
                    if col in dnb.columns:
                        m, lo, hi = boot_mean_ci(dnb, col)
                        rn[col] = m; rn[col + "_lo"] = lo; rn[col + "_hi"] = hi
                noL_rows.append(rn)

    df_sum = pd.DataFrame(summary_rows)
    df_sum.to_csv(os.path.join(args.outdir, "freq_summary.csv"), index=False)
    df_tail = pd.DataFrame(tail_rows)
    df_tail.to_csv(os.path.join(args.outdir, "tail_summary.csv"), index=False)
    df_noL = pd.DataFrame(noL_rows)
    df_noL.to_csv(os.path.join(args.outdir, "freq_summary_noL.csv"), index=False)

    print("\n=== AT BOSON PEAK (bin_fb = 1.00) ===")
    bp = df_sum[np.isclose(df_sum["bin_fb"], 1.0)]
    cols = ["label", "N", "n_modes", "f_pw", "f_T", "f_L", "K_cc", "K_cc_abs",
            "K_ws", "K_ws_abs", "K_omp", "K_omp_abs", "K_omp_1pct", "f_qlv_omp", "K_cr", "N_PR"]
    print(bp[[c for c in cols if c in bp.columns]].to_string(index=False, float_format=lambda v: f"{v:.3f}"))

    print("\n=== AT BOSON PEAK, TRANSVERSE-DOMINATED (f_L < 0.05) ===")
    bpn = df_noL[np.isclose(df_noL["bin_fb"], 1.0)]
    if len(bpn):
        c2 = ["label", "N", "n_modes", "f_pw", "f_res", "K_cc", "K_cc_abs", "K_ws_abs", "K_omp", "K_omp_abs", "f_qlv_omp", "N_PR"]
        print(bpn[[c for c in c2 if c in bpn.columns]].to_string(index=False, float_format=lambda v: f"{v:.3f}"))

    print("\n=== LOWEST TAIL MODES ===")
    if len(df_tail):
        tcols = ["label", "N", "om_over_wBP", "f_pw", "K_cc", "K_cc_abs", "K_ws_abs", "K_omp", "K_omp_abs", "f_qlv_omp", "K_cr", "N_PR"]
        print(df_tail[[c for c in tcols if c in df_tail.columns]].to_string(index=False, float_format=lambda v: f"{v:.3f}"))

    # System-size scaling fits at bin_fb = 1.00 (and 1.18, 0.85) for pipl_lo
    print("\n=== SYSTEM-SIZE SCALING K(w_BP) ~ N^gamma (pipl_lo) ===")
    lo_bp = bp[bp["label"].str.startswith("pipl_lo")].sort_values("N")
    if len(lo_bp) >= 3:
        logN = np.log(lo_bp["N"].values)
        for col in ("K_cc", "K_cc_abs", "K_ws", "K_ws_abs", "K_omp", "K_omp_abs", "K_eff_ws", "K_eff_omp", "f_res", "f_qlv_omp", "N_PR"):
            if col in lo_bp.columns and np.all(lo_bp[col].values > 0):
                lr = linregress(logN, np.log(lo_bp[col].values))
                print(f"  {col:14s}: gamma = {lr.slope:+.3f} ± {lr.stderr:.3f} (R^2={lr.rvalue**2:.3f})  vals={np.round(lo_bp[col].values, 3).tolist()}")
    print("\n=== SYSTEM-SIZE SCALING K(w=1.18 w_BP) ~ N^gamma (pipl_lo) ===")
    lo_118 = df_sum[np.isclose(df_sum["bin_fb"], 1.18) & df_sum["label"].str.startswith("pipl_lo")].sort_values("N")
    if len(lo_118) >= 3:
        logN = np.log(lo_118["N"].values)
        for col in ("K_cc", "K_cc_abs", "K_ws", "K_ws_abs", "K_omp", "K_omp_abs", "K_eff_omp", "f_res", "f_qlv_omp", "N_PR"):
            if col in lo_118.columns and np.all(lo_118[col].values > 0):
                lr = linregress(logN, np.log(lo_118[col].values))
                print(f"  {col:14s}: gamma = {lr.slope:+.3f} ± {lr.stderr:.3f} (R^2={lr.rvalue**2:.3f})  vals={np.round(lo_118[col].values, 3).tolist()}")
    print("\n=== SYSTEM-SIZE SCALING K(w_BP) ~ N^gamma (pipl_hi) ===")
    hi_bp = bp[bp["label"].str.startswith("pipl_hi")].sort_values("N")
    if len(hi_bp) >= 3:
        logN = np.log(hi_bp["N"].values)
        for col in ("K_cc", "K_cc_abs", "K_ws", "K_ws_abs", "K_omp", "K_omp_abs", "f_res", "f_qlv_omp", "N_PR"):
            if col in hi_bp.columns and np.all(hi_bp[col].values > 0):
                lr = linregress(logN, np.log(hi_bp[col].values))
                print(f"  {col:14s}: gamma = {lr.slope:+.3f} ± {lr.stderr:.3f} (R^2={lr.rvalue**2:.3f})  vals={np.round(hi_bp[col].values, 3).tolist()}")

    # Full frequency sweep printout for pipl_lo_4096, pipl_lo_2048, pipl_hi_2048, ka_1024
    for lab in ("pipl_lo_4096", "pipl_lo_2048", "pipl_hi_2048", "pipl_hi_1024", "pipl_lo_1024", "ka_1024"):
        sub = df_sum[df_sum["label"] == lab]
        if len(sub):
            print(f"\n--- SWEEP {lab} ---")
            scols = ["bin_fb", "n_modes", "f_pw", "f_T", "f_L", "K_cc", "K_cc_abs", "K_ws_abs",
                     "K_omp", "K_omp_abs", "K_eff_omp_abs", "f_qlv_omp", "f_unexpl_omp", "K_cr", "N_PR"]
            print(sub[[c for c in scols if c in sub.columns]].to_string(index=False, float_format=lambda v: f"{v:.3f}"))

    # Synthetic validation summary
    ss_rows = []
    for label, (_, pref) in all_data.items():
        sp = pref + "_synth.csv"
        if not os.path.exists(sp):
            continue
        ds = pd.read_csv(sp)
        for test, g in ds.groupby("test"):
            if test in ("pure_pw_packet", "single_T_pw", "random_gauss"):
                ss_rows.append(dict(
                    label=label, test=test, n=len(g),
                    f_pw_est=float(g["f_pw_est"].mean()),
                    FPR_cc=float((g["K_cc"] > 0).mean()),
                    FPR_ws=float((g["K_ws"] > 0).mean()),
                    FPR_omp=float((g["K_omp"] > 0).mean()),
                    FPR_cr=float((g["K_cr"] > 0).mean()),
                    mean_K_ws=float(g["K_ws"].mean()),
                    mean_K_cr=float(g["K_cr"].mean()),
                    p99_max_s=float(np.quantile(g["max_s_res"], 0.99)),
                    p99_omp2=float(np.quantile(g["max_omp_corr2"], 0.99)),
                ))
            else:
                ss_rows.append(dict(
                    label=label, test=test, n=len(g),
                    f_pw_mae=float(np.mean(np.abs(g["f_pw_est"] - g["f_pw_true"]))),
                    K_ws_mae=float(np.mean(np.abs(g["K_ws"] - g["K_true"]))),
                    K_ws_rho=float(spearmanr(g["K_true"], g["K_ws"]).statistic),
                    K_omp_mae=float(np.mean(np.abs(g["K_omp"] - g["K_true"]))),
                    K_omp_rho=float(spearmanr(g["K_true"], g["K_omp"]).statistic),
                    K_cr_rho=float(spearmanr(g["K_true"], g["K_cr"]).statistic),
                    recall=float(g["center_recall"].mean()),
                    precision=float(g["center_prec"].mean()),
                ))
                if "K_ws_abs" in g.columns and g["K_ws_abs"].notna().any():
                    ss_rows[-1]["K_ws_abs_rho"] = float(spearmanr(g["K_true"], g["K_ws_abs"]).statistic)
                    ss_rows[-1]["K_cc_abs_rho"] = float(spearmanr(g["K_true"], g["K_cc_abs"]).statistic)
                    ss_rows[-1]["K_omp_abs_rho"] = float(spearmanr(g["K_true"], g["K_omp_abs"]).statistic)
        ds.to_csv(os.path.join(args.outdir, f"synth_{label}.csv"), index=False)
    if ss_rows:
        df_ss = pd.DataFrame(ss_rows)
        df_ss.to_csv(os.path.join(args.outdir, "synth_summary.csv"), index=False)
        print("\n=== PLANTED-TRUTH SYNTHETIC VALIDATION (v2) ===")
        print(df_ss.to_string(index=False, float_format=lambda v: f"{v:.3f}"))

    # Sensitivity summary
    sens_rows = []
    for label, (_, pref) in all_data.items():
        sp = pref + "_sens.csv"
        if not os.path.exists(sp):
            continue
        ds = pd.read_csv(sp)
        for (bfb, ap_, tv), g in ds.groupby(["bin_fb", "alpha_pw", "tau"]):
            sens_rows.append(dict(
                label=label, bin_fb=bfb, alpha_pw=ap_, tau=tv,
                f_pw=float(g["f_pw"].mean()), M_pw=float(g["M_pw"].mean()),
                K_cc=float(g["K_cc"].mean()), K_ws=float(g["K_ws"].mean()),
            ))
    if sens_rows:
        df_se = pd.DataFrame(sens_rows)
        df_se.to_csv(os.path.join(args.outdir, "sens_summary.csv"), index=False)
        print("\n=== SENSITIVITY AT w_BP (pipl_lo_1024) ===")
        print(df_se[(df_se["label"] == "pipl_lo_1024") & (np.isclose(df_se["bin_fb"], 1.0))].to_string(index=False, float_format=lambda v: f"{v:.3f}"))

    # Publication 2x2 plot
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.8))
    ax = axes[0, 0]
    for lab in ("pipl_lo_512", "pipl_lo_1024", "pipl_lo_2048", "pipl_lo_4096"):
        sub = df_sum[df_sum["label"] == lab].sort_values("bin_fb")
        if len(sub):
            ax.errorbar(sub["bin_fb"], sub["K_ws_abs"],
                        yerr=[sub["K_ws_abs"] - sub["K_ws_abs_lo"], sub["K_ws_abs_hi"] - sub["K_ws_abs"]],
                        marker="o", capsize=3, label=f"N={int(sub['N'].iloc[0])}")
    ax.axvline(1.0, ls="--", c="k", alpha=0.5, label=r"$\omega_{\rm BP}$")
    ax.set_xlabel(r"$\omega / \omega_{\rm BP}$")
    ax.set_ylabel(r"Absolute QLV core count $K_{\rm WS,abs}(\omega)$")
    ax.set_title(r"Stable PIPL2D ($T_p=0.06$): Size scaling of QLV cores")
    ax.legend(fontsize=8)

    ax = axes[0, 1]
    for lab in ("pipl_lo_512", "pipl_lo_1024", "pipl_lo_2048", "pipl_lo_4096"):
        sub = df_sum[df_sum["label"] == lab].sort_values("bin_fb")
        if len(sub):
            ax.plot(sub["bin_fb"], sub["K_ws_abs_per_N"], marker="o", label=f"WS_abs/N (N={int(sub['N'].iloc[0])})")
            ax.plot(sub["bin_fb"], sub["K_omp_abs_per_N"], marker="s", ls="--", alpha=0.8, label=f"OMP_abs/N (N={int(sub['N'].iloc[0])})")
    ax.axvline(1.0, ls="--", c="k", alpha=0.5)
    ax.set_xlabel(r"$\omega / \omega_{\rm BP}$")
    ax.set_ylabel(r"Intensive QLV density $K_{\rm abs}(\omega) / N$")
    ax.set_title(r"Finite-size collapse of $K_{\rm abs}(\omega)/N$")
    ax.legend(fontsize=6.5, ncol=2)

    ax = axes[1, 0]
    for lab, sty in (("pipl_lo_2048", "o-"), ("pipl_hi_2048", "s-"), ("ka_1024", "^-")):
        sub = df_sum[df_sum["label"] == lab].sort_values("bin_fb")
        if len(sub):
            ax.plot(sub["bin_fb"], sub["f_qlv_omp"], sty, label=f"{lab} $f_{{\\rm QLV,OMP}}$")
            ax.plot(sub["bin_fb"], sub["f_res"], sty[0] + ":", alpha=0.65, label=f"{lab} $f_{{\\rm res}}$")
    ax.axvline(1.0, ls="--", c="k", alpha=0.5)
    ax.set_xlabel(r"$\omega / \omega_{\rm BP}$")
    ax.set_ylabel("Non-acoustic / QLV energy fraction")
    ax.set_title("Annealing & potential comparison of QLV fraction")
    ax.legend(fontsize=7, ncol=2)

    ax = axes[1, 1]
    for lab in ("pipl_lo_1024", "pipl_hi_1024", "ka_1024"):
        sub = df_sum[df_sum["label"] == lab].sort_values("bin_fb")
        if len(sub):
            ax.plot(sub["bin_fb"], sub["K_omp_abs"], marker="o", label=f"{lab} OMP_abs")
            ax.plot(sub["bin_fb"], sub["K_cc_abs"], marker="^", ls="--", label=f"{lab} CC_abs")
    ax.axvline(1.0, ls="--", c="k", alpha=0.5)
    ax.set_xlabel(r"$\omega / \omega_{\rm BP}$")
    ax.set_ylabel(r"Active QLV count $K_{\rm abs}(\omega)$")
    ax.set_title("Method agreement: M1-CC vs M2-OMP (N=1024)")
    ax.legend(fontsize=7)

    plt.tight_layout()
    plt.savefig(os.path.join(args.outdir, "bp_decomposition_v2.png"), dpi=150)
    plt.close()


if __name__ == "__main__":
    main()

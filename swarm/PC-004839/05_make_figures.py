#!/usr/bin/env python3
"""
05_make_figures.py
Generate 6 compact, publication-quality figures for PC-004839 in ./figures/.
"""
import os
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(BASE_DIR, "data")
FIG = os.path.join(BASE_DIR, "figures")
os.makedirs(FIG, exist_ok=True)

plt.rcParams.update({
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "legend.fontsize": 7.8,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 150,
})

IPB98 = dict(C=0.0562, ip=0.93, bt=0.15, ne=0.41, P=-0.69, R=1.97, kappa_a=0.78, eps=0.58, M=0.19)


def fig1_diiid_replication_confounders(d3d_res):
    fig = plt.figure(figsize=(14.5, 4.6))
    gs = GridSpec(1, 3, width_ratios=[1.15, 1.15, 1.15], wspace=0.30)

    # (a) Forest plot of 4 engineering exponents
    ax = fig.add_subplot(gs[0])
    params = ["$I_p$", "$B_T$", "$\\bar{n}_e$", "$P$"]
    y0 = np.arange(len(params))[::-1]
    lr = d3d_res["lunia_replication"]
    bh = d3d_res["bayesian"]["base"]
    vr_row = [r for r in d3d_res["omitted_predictors"]["single_additions"] if "v_rot" in r["added"]][0]
    models = [
        ("Lunia 2025 Tab.1", [1.02, 0.11, 0.51, -0.91], [0.12, 0.16, 0.14, 0.05], "#1f77b4", "s"),
        ("Our KDE-lin (n=260)", lr["kde_lin"]["beta"][1:5], lr["boot_kde_lin50_5k"]["2sd"][1:5], "#2ca02c", "^"),
        ("Our OLS CR1 (n=260)", lr["ols"]["beta"][1:5], [2*x for x in lr["ols"]["se_cr1"][1:5]], "#7f7f7f", "o"),
        ("Bayes Hier (ICC=0.81)", bh["mean"][1:5], [2*x for x in bh["sd"][1:5]], "#d62728", "D"),
        ("OLS + $\\ln v_{\\rm rot}$ (n=244)", [vr_row["alpha_I"], vr_row["alpha_B"], vr_row["alpha_n"], vr_row["alpha_P"]],
         [2*vr_row["se_alpha_I"], 2*vr_row["se_alpha_B"], 2*vr_row["se_alpha_n"], 2*vr_row["se_alpha_P"]], "#9467bd", "P"),
    ]
    offs = np.linspace(0.26, -0.26, len(models))
    for (lbl, vals, errs, col, mk), dy in zip(models, offs):
        ax.errorbar(vals, y0 + dy, xerr=errs, fmt=mk, color=col, ms=5, lw=1.3, capsize=2.5, label=lbl)
    # IPB98 reference ticks
    ipb_v = [IPB98["ip"], IPB98["bt"], IPB98["ne"], IPB98["P"]]
    for yk, rv in zip(y0, ipb_v):
        ax.plot([rv, rv], [yk - 0.38, yk + 0.38], "k--", lw=1.2, alpha=0.8)
    ax.plot([], [], "k--", lw=1.2, label="IPB98(y,2)")
    ax.set_yticks(y0); ax.set_yticklabels(params)
    ax.set_xlabel("Exponent value (error bars: $\\pm 2\\sigma$ / 95%)")
    ax.set_title("(a) Lunia 2025 Replication & Hierarchy Shift")
    ax.grid(axis="x", alpha=0.25)
    ax.set_xlim(-1.25, 1.48)
    ax.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=6.9)

    # (b) Frisch-Waugh decomposition of Delta alpha_P
    ax = fig.add_subplot(gs[1])
    fw = pd.read_csv(os.path.join(DATA, "diiid_frisch_waugh_alphaP.csv"))
    base_ap = float(d3d_res["omitted_predictors"]["single_additions"][0]["alpha_P"])
    labels_fw = ["Base\n(4 eng)"] + [
        {"log_vrot": "+ln($v_{\\rm rot}$)", "f_fast": "+$W_{\\rm fast}/W_{\\rm MHD}$*",
         "f_ech": "+$P_{\\rm ECH}/P_{\\rm tot}$", "log_zeff": "+ln($Z_{\\rm eff}$)",
         "log_n1": "+ln($n_1$)*", "log_teti": "+ln($T_e/T_i$)"}[v] for v in fw["var"]
    ] + ["Full\nmodel"]
    deltas = -fw["d_alpha_P_contribution"].values  # exact step: aP_full - aP_base (positive softens aP toward -0.69!)
    cum = base_ap
    xs = np.arange(len(labels_fw))
    ax.bar(0, base_ap, color="#4e79a7", width=0.68, edgecolor="k", lw=0.6)
    ax.text(0, base_ap - 0.045, f"{base_ap:.3f}", ha="center", va="top", fontsize=7.5, fontweight="bold")
    for i, dl in enumerate(deltas, start=1):
        col = "#2ca02c" if dl > 0 else "#d62728"
        ax.bar(i, dl, bottom=cum, color=col, width=0.68, edgecolor="k", lw=0.6, alpha=0.88)
        ytxt = cum + dl + (0.018 if dl >= 0 else -0.045)
        ax.text(i, ytxt, f"{dl:+.3f}", ha="center", va="bottom" if dl>=0 else "top", fontsize=6.7)
        cum += dl
    ax.bar(len(labels_fw)-1, cum, color="#76b7b2", width=0.68, edgecolor="k", lw=0.6)
    ax.text(len(labels_fw)-1, cum - 0.045, f"{cum:.3f}", ha="center", va="top", fontsize=7.5, fontweight="bold")
    ax.axhline(IPB98["P"], color="k", ls="--", lw=1.1, label="IPB98 $\\alpha_P = -0.69$")
    ax.set_xticks(xs); ax.set_xticklabels(labels_fw, rotation=32, ha="right", fontsize=7.4)
    ax.set_ylabel("Power exponent $\\alpha_P$")
    ax.set_ylim(-1.05, 0.05)
    ax.set_title("(b) Exact Frisch–Waugh $\\Delta\\alpha_P$ ($n=244$)\n*causal caveats (see text)")
    ax.legend(loc="upper right", fontsize=7.2)
    ax.grid(axis="y", alpha=0.25)

    # (c) Broken f_GW regime check
    ax = fig.add_subplot(gs[2])
    df_d = pd.read_csv(os.path.join(DATA, "diiid_nt_clean.csv"))
    v = df_d[df_d["valid_tauth"]].copy()
    fg = d3d_res["fgw_regime"]
    b_s = np.array(fg["single_all"]["beta"])
    sf = v["kappa_a"]**IPB98["kappa_a"] * v["eps"]**IPB98["eps"] * v["rsurf"]**IPB98["R"] * 2.0**IPB98["M"]
    yv = np.log(v["tauth"] / sf)
    Xv = np.column_stack([np.ones(len(v)), np.log(v["ip"]), np.log(v["bcentr"]), np.log(v["density"]), np.log(v["ptot"])])
    res_s = yv - Xv @ b_s
    sc = ax.scatter(v["f_gw"], res_s, c=v["v_rot,core"].fillna(0), cmap="plasma", s=20, alpha=0.72, edgecolors="none")
    cb = plt.colorbar(sc, ax=ax, pad=0.02); cb.set_label("$v_{\\rm rot,core}$ [km/s]", fontsize=7.8)
    # Overlay best hinge curve (relative to single law baseline ~ mean density shift)
    fg_df = pd.read_csv(os.path.join(DATA, "diiid_fgw_changepoint.csv"))
    best_fc = fg["best_hinge"]["f_c"]
    bh_b = np.array(fg["best_hinge"]["beta"])
    # Residual of hinge vs single law at median (I, B, P)
    fgrid = np.linspace(0.33, 1.92, 200)
    hinge_diff = (bh_b[3] - b_s[3]) * np.log(fgrid / 0.66) + bh_b[5] * np.maximum(0.0, np.log(fgrid / best_fc))
    hinge_diff -= np.interp(0.66, fgrid, hinge_diff)
    ax.plot(fgrid, hinge_diff, "k-", lw=2.0, label=f"Best hinge $f_c={best_fc:.3f}$\n($\\Delta$BIC$={fg['best_hinge']['dBIC']:.1f}$)")
    ax.axvline(1.0, color="#d62728", ls="--", lw=1.1, label="$f_{\\rm GW}=1.0$ ($n_{>1}=23$)")
    ax.axhline(0.0, color="gray", ls=":", lw=0.9)
    ax.set_xlabel("Greenwald fraction $f_{\\rm GW}$")
    ax.set_ylabel("Single-law residual $\\ln(\\tau_{\\rm th}/\\hat{\\tau}_{\\rm single})$")
    ax.set_title("(c) Broken $f_{\\rm GW}$ Density Regime ($n=283$)")
    ax.legend(loc="upper right", fontsize=7.0, frameon=True, framealpha=0.92)
    ax.grid(alpha=0.2)

    plt.savefig(os.path.join(FIG, "fig1_diiid_replication_confounders.png"), bbox_inches="tight")
    plt.close()


def fig2_collinearity_cv_bayesian(d3d_res):
    fig = plt.figure(figsize=(14.5, 4.5))
    gs = GridSpec(1, 3, width_ratios=[1.1, 1.15, 1.1], wspace=0.30)

    # (a) Free-shape 95% CIs inside DIII-D
    ax = fig.add_subplot(gs[0])
    fsh = pd.read_csv(os.path.join(DATA, "diiid_free_shape_identifiability.csv"))
    fsh = fsh[fsh["param"] != "lnC"].copy().reset_index(drop=True)
    y0 = np.arange(len(fsh))[::-1]
    for i, r in fsh.iterrows():
        col = "#d62728" if r["param"] in ("R", "kappa_a", "eps") else "#1f77b4"
        ax.errorbar(r["coef"], y0[i], xerr=np.array([[r["coef"]-r["ci95_lo"]], [r["ci95_hi"]-r["coef"]]]),
                    fmt="o", color=col, ms=5.5, lw=1.6, capsize=3)
        if not np.isnan(r["ipb98"]):
            ax.plot(r["ipb98"], y0[i], "k*", ms=8, zorder=5)
        ax.text(22.2, y0[i], f"±{r['rel_spread_pct']/2:.1f}%", va="center", ha="right", fontsize=7.0, color="#444")
    ax.axvline(0, color="gray", ls=":", lw=0.9)
    ax.set_xlim(-4.5, 22.8)
    ax.set_yticks(y0)
    ax.set_yticklabels(["$I_p$", "$B_T$", "$\\bar{n}_e$", "$P_{\\rm tot}$", "$R_0$", "$\\kappa_a$", "$\\epsilon$"])
    ax.set_xlabel("Exponent (shot-cluster 95% CI, $N=5000$)")
    ax.set_title("(a) Shape Unidentifiability in DIII-D\n($\\star$ = IPB98; right = half-spread)")
    ax.grid(axis="x", alpha=0.25)

    # (b) Ridge path & shot-grouped vs row-level CV leakage
    ax = fig.add_subplot(gs[1])
    rp = pd.read_csv(os.path.join(DATA, "diiid_ridge_path.csv"))
    lp = pd.read_csv(os.path.join(DATA, "diiid_lasso_path.csv"))
    ax.plot(rp["df_eff"], rp["grp_rmse"], "o-", color="#1f77b4", ms=3.5, lw=1.5, label="Ridge (shot-grouped CV)")
    ax.plot(rp["df_eff"], rp["row_rmse"], "s--", color="#1f77b4", ms=3.0, lw=1.1, alpha=0.65, label="Ridge (row-level CV, leaky)")
    ax.plot(lp["nnz"], lp["grp_rmse"], "^-", color="#d62728", ms=3.5, lw=1.3, alpha=0.85, label="Lasso (shot-grouped CV)")
    # Add horizontal ref for Base 4-eng shot-grouped CV
    base_cv = d3d_res["omitted_predictors"]["single_additions"][0]["cv_grp_rmse"]
    ax.axhline(base_cv, color="k", ls="--", lw=1.1, label=f"4-eng base ({base_cv:.3f})")
    ax.set_xlabel("Effective degrees of freedom ($\\mathrm{df}_{\\rm eff}$ / Lasso $nnz$)")
    ax.set_ylabel("10-fold CV log-RMSE")
    ax.set_title("(b) Regularization Path & CV Leakage\n(15 std predictors, $n=244$)")
    ax.set_ylim(0.055, 0.25)
    ax.legend(loc="upper right", fontsize=7.0)
    ax.grid(alpha=0.25)

    # (c) Bayesian Hierarchical Posterior vs Lunia Table 1 & Shot ICC note
    ax = fig.add_subplot(gs[2])
    bh_ext = pd.read_csv(os.path.join(DATA, "diiid_bayesian_hierarchical.csv"))
    keep = ["ip", "bt", "ne", "ptot", "ln_vrot", "f_ech", "ln_n1", "ln_teti", "ln_kappa_a", "ln_eps"]
    sub = bh_ext[bh_ext["param"].isin(keep)].copy()
    sub["ord"] = sub["param"].map({k: i for i, k in enumerate(keep)})
    sub = sub.sort_values("ord").reset_index(drop=True)
    yy = np.arange(len(sub))[::-1]
    lbls = ["$I_p$", "$B_T$", "$\\bar{n}_e$", "$P_{\\rm tot}$", "$\\ln v_{\\rm rot}$",
            "$f_{\\rm ECH}$", "$\\ln n_1$", "$\\ln(T_e/T_i)$", "$\\ln \\kappa_a$", "$\\ln \\epsilon$"]
    ax.errorbar(sub["mean"].values, yy + 0.14, xerr=np.vstack([sub["mean"].values-sub["q025"].values, sub["q975"].values-sub["mean"].values]),
                fmt="D", color="#d62728", ms=4.5, lw=1.3, capsize=2.5, label="Prior SD = 5")
    ax.errorbar(sub["mean_prior1"], yy - 0.14, xerr=1.96*sub["sd_prior1"],
                fmt="o", color="#2ca02c", ms=4.0, lw=1.2, capsize=2.0, label="Prior SD = 1")
    ax.axvline(0, color="gray", ls=":", lw=0.9)
    ax.set_yticks(yy); ax.set_yticklabels(lbls)
    ax.set_xlabel("Posterior mean & 95% CrI (4$\\times$5000 Gibbs)")
    bh_e = d3d_res["bayesian"]["ext_prior5"]
    ax.set_title(f"(c) Hierarchical Shot-Intercept Model\n($\\hat{{R}}_{{\\max}}={bh_e['max_rhat']:.4f}$, ICC={bh_e['icc_mean']:.2f})")
    ax.legend(loc="upper left", fontsize=7.2)
    ax.grid(axis="x", alpha=0.25)

    plt.savefig(os.path.join(FIG, "fig2_diiid_collinearity_cv_bayesian.png"), bbox_inches="tight")
    plt.close()


def fig3_dimensionless_marinoni(d3d_res):
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.4), gridspec_kw={"width_ratios": [1.35, 1.0], "wspace": 0.28})
    ct = d3d_res["dimensionless"]["connor_taylor"]

    ax = axes[0]
    pnames = ["$\\rho_*$", "$\\nu_*$", "$\\beta$", "$q$"]
    y0 = np.arange(4)[::-1]
    entries = [
        ("IPB98(y,2) [Marinoni ref]",  [-2.69, -0.08, -0.90, -3.00], [0]*4, "k", "s"),
        ("ITER97-L [Marinoni ref]",    [-1.85, +0.21, -1.41, -3.56], [0]*4, "#7f7f7f", "^"),
        ("Marinoni 2026 DIII-D eng",   [-1.97, -0.05, -2.25, -4.81], [0]*4, "#1f77b4", "o"),
        ("Our KDE-WLS (log space)",    [ct["Lunia_2025_KDE_WLS"][k] for k in ["rho_star","nu_star","beta","q"]],
                                       [ct["Lunia_2025_KDE_WLS"][f"sd_{k}"] for k in ["rho_star","nu_star","beta","q"]], "#ff7f0e", "v"),
        ("Bayes Hier (n=260)",         [ct["DIIID_Bayes_Hier_n260"][k] for k in ["rho_star","nu_star","beta","q"]],
                                       [ct["DIIID_Bayes_Hier_n260"][f"sd_{k}"] for k in ["rho_star","nu_star","beta","q"]], "#d62728", "D"),
        ("DIII-D + $\\ln v_{\\rm rot}$",[ct["DIIID_plus_vrot"][k] for k in ["rho_star","nu_star","beta","q"]],
                                       [ct["DIIID_plus_vrot"][f"sd_{k}"] for k in ["rho_star","nu_star","beta","q"]], "#9467bd", "P"),
    ]
    offs = np.linspace(0.28, -0.28, len(entries))
    for (lbl, vals, errs, col, mk), dy in zip(entries, offs):
        if max(errs) > 0:
            ax.errorbar(vals, y0 + dy, xerr=errs, fmt=mk, color=col, ms=5.2, lw=1.3, capsize=2.5, label=lbl)
        else:
            ax.plot(vals, y0 + dy, mk, color=col, ms=5.8, label=lbl)
    # Highlight Marinoni 2026 dedicated DIII-D rho* = -2.0+-0.7 and nu*=+0.04+-0.05!
    ax.axvspan(-2.7, -1.3, ymin=0.73, ymax=0.98, color="#1f77b4", alpha=0.10, label="Marinoni $\\rho_*$ scan ($-2.0\\pm0.7$)")
    ax.axvline(-3.0, color="k", ls=":", lw=0.9); ax.axvline(-2.0, color="k", ls="--", lw=0.8)
    ax.text(-3.0, 3.43, "GB", ha="center", fontsize=7.0)
    ax.text(-2.0, 3.43, "Bohm", ha="center", fontsize=7.0)
    ax.set_yticks(y0); ax.set_yticklabels(pnames)
    ax.set_xlabel("Dimensionless exponent in $B_T \\tau_E \\propto \\rho_*^{x_\\rho} \\nu_*^{x_\\nu} \\beta^{x_\\beta} q^{x_q}$ ($1\\sigma$ bars)")
    ax.set_title("(a) Connor–Taylor Exponents vs Marinoni (2026)")
    ax.set_xlim(-12.5, 1.5)
    ax.legend(loc="upper left", fontsize=6.6, frameon=True, framealpha=0.92)
    ax.grid(axis="x", alpha=0.25)

    # (b) Kadomtsev residual & 1/(1+alpha_P) leverage amplification
    ax = axes[1]
    kkeys = ["IPB98", "Lunia_2025_KDE_WLS", "DIIID_OLS_n260", "DIIID_Bayes_Hier_n260", "DIIID_plus_vrot", "Marinoni2026_eng_rounded"]
    klbls = ["IPB98\n(ref)", "KDE-WLS\n(log)", "OLS\n(n=260)", "Bayes\nHier", "DIII-D\n+$v_{\\rm rot}$", "Marinoni\neng"]
    kvals = [d3d_res["sanity_connor_taylor"]["IPB98"]["kadomtsev_res_a"]] + [ct[k]["kadomtsev_res_a"] for k in kkeys[1:]]
    cols = ["#4e79a7" if abs(v)<0.4 else "#e15759" for v in kvals]
    bars = ax.bar(np.arange(len(klbls)), kvals, color=cols, edgecolor="k", lw=0.6, width=0.65)
    for i, v in enumerate(kvals):
        ax.text(i, v + (0.06 if v>=0 else -0.09), f"{v:+.2f}", ha="center", va="bottom" if v>=0 else "top", fontsize=7.5, fontweight="bold")
    ax.axhline(0, color="k", lw=1.0)
    ax.set_xticks(np.arange(len(klbls))); ax.set_xticklabels(klbls, fontsize=7.8)
    ax.set_ylabel("Kadomtsev residual in $a$-exponent\n(borrowing IPB98 $R_0^{1.97}$)")
    ax.set_title("(b) Size-Scaling Consistency (Kadomtsev Residual)")
    ax.set_ylim(-1.45, 2.05)
    ax.grid(axis="y", alpha=0.25)

    plt.savefig(os.path.join(FIG, "fig3_dimensionless_marinoni.png"), bbox_inches="tight")
    plt.close()


def fig4_multimachine_digitization_aug():
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.6))
    f3 = pd.read_csv(os.path.join(DATA, "vanovac_aug_fig3.csv"))
    f9 = pd.read_csv(os.path.join(DATA, "vanovac_aug_fig9.csv"))
    f10 = pd.read_csv(os.path.join(DATA, "vanovac_aug_fig10.csv"))
    f11 = pd.read_csv(os.path.join(DATA, "vanovac_aug_fig11.csv"))
    tr = pd.read_csv(os.path.join(DATA, "loo_diiid_to_aug_transfer.csv"))
    d3d_res = json.load(open(os.path.join(DATA, "diiid_reanalysis_summary.json")))

    # (a) delta_bot vs delta_top across devices!
    ax = axes[0, 0]
    sc = ax.scatter(f3["delta_bot"], f3["delta_top"], c=f3["P_MW"], cmap="viridis", s=38, edgecolors="k", lw=0.4, label=f"AUG 2025 ($n={len(f3)}$)")
    cb = plt.colorbar(sc, ax=ax, pad=0.02); cb.set_label("$P$ [MW]")
    ax.scatter([-0.50], [-0.50], s=140, marker="*", color="#d62728", edgecolors="k", zorder=6, label="DIII-D armor (~$-0.5,-0.5$)")
    ax.scatter([-0.273, -0.251], [-0.276, -0.192], s=75, marker="D", color="#ff7f0e", edgecolors="k", zorder=6, label="TCV #85531/#86414")
    ax.scatter([0.275], [-0.223], s=85, marker="s", color="#17becf", edgecolors="k", zorder=6, label="JET #105835")
    ax.plot([-0.6, 0.35], [-0.6, 0.35], "k:", lw=0.9, label="Up-down symmetric")
    ax.set_xlabel("Lower triangularity $\\delta_{\\rm bot}$ (LCFS)")
    ax.set_ylabel("Upper triangularity $\\delta_{\\rm top}$ (LCFS)")
    ax.set_title("(a) Multi-Machine $(\\delta_{\\rm bot}, \\delta_{\\rm top})$ Shape Gap")
    ax.legend(loc="upper left", fontsize=6.8, frameon=True)
    ax.grid(alpha=0.22)

    # (b) AUG H98 vs delta_top colored by P
    ax = axes[0, 1]
    sc = ax.scatter(f9["delta_top"], f9["H98"], c=f9["P_MW"], cmap="viridis", s=40, edgecolors="k", lw=0.4)
    cb = plt.colorbar(sc, ax=ax, pad=0.02); cb.set_label("$P$ [MW]")
    ax.axhline(1.0, color="k", ls="--", lw=1.0, label="IPB98(y,2) = 1.0")
    ax.axhline(1.20, color="#d62728", ls=":", lw=1.1, label="DIII-D median (1.20)")
    ax.set_xlabel("$\\delta_{\\rm top}$ (AUG 2025, Vanovac Fig. 9)")
    ax.set_ylabel("$H_{98(y,2)}$")
    ax.set_title(f"(b) AUG Power–Shape Confounding ($n={len(f9)}$)")
    ax.set_ylim(0.40, 1.30)
    ax.legend(loc="upper right", fontsize=7.2)
    ax.grid(alpha=0.22)

    # (c) AUG W_fi/W_mhd vs delta_top colored by P
    ax = axes[1, 0]
    sc = ax.scatter(f11["delta_top"], f11["Wfi_Wmhd_pct"], c=f11["P_MW"], cmap="viridis", s=40, edgecolors="k", lw=0.4)
    cb = plt.colorbar(sc, ax=ax, pad=0.02); cb.set_label("$P$ [MW]")
    ax.axhline(15.0, color="#d62728", ls=":", lw=1.1, label="DIII-D median $W_{\\rm fast}/W_{\\rm MHD}$ (15%)")
    ax.set_xlabel("$\\delta_{\\rm top}$ (AUG 2025, Vanovac Fig. 11)")
    ax.set_ylabel("$W_{\\rm fi}/W_{\\rm MHD}$ [%]")
    ax.set_title(f"(c) High Fast-Ion Fraction in AUG ($n={len(f11)}$)")
    ax.legend(loc="upper left", fontsize=7.2)
    ax.grid(alpha=0.22)

    # (d) AUG tau_E vs P_net + ZERO-PARAMETER DIII-D transfer curves!
    ax = axes[1, 1]
    cmap_b = {"ne_3_4": ("#1f77b4", "$\\bar{n}_e\\in[3,4]$"), "ne_4_5": ("#ff7f0e", "$\\bar{n}_e\\in[4,5]$"), "ne_5_6": ("#2ca02c", "$\\bar{n}_e\\in[5,6]$")}
    for nb, (col, lbl) in cmap_b.items():
        g = f10[f10["ne_bin"] == nb]
        ax.scatter(g["P_net_MW"], g["tau_E_s"], c=col, s=36, edgecolors="k", lw=0.5, label=f"{lbl} ($n={len(g)}$)")
    Pg = np.linspace(1.0, 9.0, 120)
    Ip, Bt, R, ka, eps, ne = 0.6, 2.5, 1.634, 1.480, 0.2814, 4.5
    sf = R**IPB98["R"] * ka**IPB98["kappa_a"] * eps**IPB98["eps"] * 2.0**IPB98["M"]
    t_ipb = IPB98["C"] * Ip**IPB98["ip"] * Bt**IPB98["bt"] * ne**IPB98["ne"] * Pg**IPB98["P"] * sf
    b_lun = [np.log(0.0821), 1.02, 0.11, 0.51, -0.91]
    t_lun = np.exp(b_lun[0]) * Ip**b_lun[1] * Bt**b_lun[2] * ne**b_lun[3] * Pg**b_lun[4] * (sf / 2.0**IPB98["M"])
    b_kde_lin = d3d_res["lunia_replication"]["kde_lin"]["beta"]
    t_kde_lin = np.exp(b_kde_lin[0]) * Ip**b_kde_lin[1] * Bt**b_kde_lin[2] * ne**b_kde_lin[3] * Pg**b_kde_lin[4] * sf
    b_bh = d3d_res["bayesian"]["base"]["mean"]
    t_bh = np.exp(b_bh[0]) * Ip**b_bh[1] * Bt**b_bh[2] * ne**b_bh[3] * Pg**b_bh[4] * sf
    ax.plot(Pg, t_ipb, "k--", lw=1.6, label="IPB98(y,2) ($R^2_{\\log}=0.522$)")
    ax.plot(Pg, t_kde_lin, color="#2ca02c", ls=":", lw=1.8, label="DIII-D KDE-lin ($R^2_{\\log}=0.565$)")
    ax.plot(Pg, t_lun, "r-", lw=1.5, label="Lunia 2025 ($R^2_{\\log}=0.456$)")
    ax.plot(Pg, t_bh, "m-.", lw=1.5, label="DIII-D Bayes Hier ($R^2_{\\log}=0.455$)")
    ax.set_xlabel("$P_{\\rm net}$ [MW]")
    ax.set_ylabel("$\\tau_E$ [s]")
    ax.set_title("(d) Zero-Fit Transfer: DIII-D $\\to$ AUG Fig. 10\n(curves at $\\bar{n}_e=4.5\\times 10^{19}\\,\\mathrm{m}^{-3}$)")
    ax.set_ylim(0.01, 0.19)
    ax.legend(loc="upper right", fontsize=6.7, frameon=True)
    ax.grid(alpha=0.22)

    plt.tight_layout()
    plt.savefig(os.path.join(FIG, "fig4_multimachine_digitization_aug.png"), bbox_inches="tight")
    plt.close()


def fig5_geometric_proxies():
    fig, axes = plt.subplots(1, 3, figsize=(14.6, 4.5), gridspec_kw={"width_ratios": [1.05, 1.15, 1.1], "wspace": 0.30})

    # (a) Analytic Miller vs Balestri Fig. 1
    ax = axes[0]
    df_v = pd.read_csv(os.path.join(DATA, "proxy_validation_balestri_fig1.csv")).drop_duplicates("kappa").sort_values("kappa")
    for col_m, col_r, lbl, c in [
        ("model_rel_vDy", "ref_rel_vDy", "$\\langle v_{Dy}\\rangle$", "#1f77b4"),
        ("model_rel_dvDy_dz", "ref_rel_dvDy_dz", "$\\langle|dv_{Dy}/dz|\\rangle$", "#d62728"),
        ("model_rel_gyy", "ref_rel_gyy", "$\\langle g^{yy}\\rangle$", "#e6a800"),
    ]:
        ax.plot(df_v["kappa"], df_v[col_r], "-", color=c, lw=2.0, label=f"Balestri {lbl}")
        ax.plot(df_v["kappa"], df_v[col_m], "--", color=c, lw=1.4, marker="o", ms=3, label=f"Our Miller {lbl}")
    ax.axhline(0, color="k", lw=0.9)
    ax.axvline(0.764, color="gray", ls=":", lw=0.9)
    ax.set_xlabel("Elongation $\\kappa$ (TCV #68145 base)")
    ax.set_ylabel("$1 - a_{\\rm NT}/a_{\\rm PT}$  (neg = NT better)")
    ax.set_ylim(-1.45, 1.10)
    ax.set_title("(a) Miller Proxy Solver vs Balestri Fig. 1")
    ax.legend(loc="lower right", fontsize=6.5, ncol=2)
    ax.grid(alpha=0.22)

    # (b) 2D (delta_u, delta_l) proxy stabilization surface
    ax = axes[1]
    sf = pd.read_csv(os.path.join(DATA, "proxy_surface_du_dl.csv"))
    du_u = np.sort(sf["du"].unique()); dl_u = np.sort(sf["dl"].unique())
    Z = sf.pivot(index="du", columns="dl", values="stab_mean3").values
    im = ax.contourf(dl_u, du_u, Z, levels=16, cmap="RdYlBu")
    cs = ax.contour(dl_u, du_u, Z, levels=[0.0, 0.2, 0.4, 0.6, 0.8], colors="k", linewidths=0.7, alpha=0.6)
    ax.clabel(cs, fontsize=6.5, fmt="%.1f")
    cb = plt.colorbar(im, ax=ax, pad=0.02); cb.set_label("Mean proxy stab. $S_{\\rm Bal}$ vs $\\delta=+0.3$", fontsize=7.8)
    # Overlay machines
    pts_m = [
        (-0.35, -0.35, "DIII-D\narmor", "w", "*", (0.025, 0.02)),
        (-0.16, -0.16, "DIII-D\n171421", "lime", "o", (0.03, 0.03)),
        (-0.22, -0.22, "TCV\nk=1.5", "cyan", "D", (-0.19, +0.03)),
        (+0.128, -0.353, "AUG\n43493", "yellow", "^", (0.025, -0.08)),
        (+0.198, -0.177, "JET\n105835", "magenta", "s", (0.02, 0.03)),
    ]
    for dl_p, du_p, txt, fc, mk, (dx, dy) in pts_m:
        ax.scatter([dl_p], [du_p], s=85, marker=mk, color=fc, edgecolors="k", lw=0.8, zorder=6)
        ax.text(dl_p + dx, du_p + dy, txt, fontsize=6.6, color="k",
                bbox=dict(boxstyle="round,pad=0.12", fc="w", alpha=0.78, lw=0))
    ax.set_xlabel("$\\delta_{\\rm lower}$ (X-point side)")
    ax.set_ylabel("$\\delta_{\\rm upper}$ (non-X-point side)")
    ax.set_title("(b) Symmetric $(50/50)$ Proxy Response ($\\kappa=1.5$)")

    # (c) AUG #43493 vs #36157 radial proxy reversal (Balestri Fig. 18 vector)
    ax = axes[2]
    bp = pd.read_csv(os.path.join(DATA, "balestri_profiles_proxies.csv"))
    for case_nt, case_pt, lbl, col, ls in [
        ("AUG_43493_NT", "AUG_36157_PT", "AUG #43493 vs #36157", "#d62728", "-"),
        ("TCV_85531_NT_k150", "TCV_85520_PT_k150", "TCV #85531 ($\\kappa=1.5$)", "#1f77b4", "-"),
        ("TCV_86414_NT_k095", "TCV_86284_PT_k095", "TCV #86414 ($\\kappa=0.95$)", "#1f77b4", "--"),
        ("DIIID_171421_NT", "DIIID_171421_PT", "DIII-D #171421", "#2ca02c", "-"),
    ]:
        # Interpolate NT/PT ratio - 1 on common rho grid for mean of 3 proxies
        rho_g = np.linspace(0.65, 0.99, 60)
        vals = []
        ok = True
        for qn in ["vDy", "dvDy_dz", "gyy"]:
            gn = bp[(bp["case"]==case_nt) & (bp["qty"]==qn)].sort_values("rho_tor")
            gp = bp[(bp["case"]==case_pt) & (bp["qty"]==qn)].sort_values("rho_tor")
            if len(gn) < 2 or len(gp) < 2: ok = False; break
            rmax = min(gn["rho_tor"].max(), gp["rho_tor"].max())
            rmin = max(gn["rho_tor"].min(), gp["rho_tor"].min())
            vn = np.where((rho_g>=rmin)&(rho_g<=rmax), np.interp(rho_g, gn["rho_tor"], gn["value"]), np.nan)
            vp = np.where((rho_g>=rmin)&(rho_g<=rmax), np.interp(rho_g, gp["rho_tor"], gp["value"]), np.nan)
            vals.append(vn / vp - 1.0)
        if ok:
            arr = np.vstack(vals)
            valid_mask = np.any(~np.isnan(arr), axis=0)
            mean3 = np.full(len(rho_g), np.nan)
            mean3[valid_mask] = np.nanmean(arr[:, valid_mask], axis=0)
            ax.plot(rho_g, mean3, ls=ls, color=col, lw=1.8, label=lbl)
    ax.axhline(0, color="k", lw=0.9)
    ax.axvline(0.97, color="#d62728", ls=":", lw=1.0, label="AUG reversal ($\\rho\\approx0.97$)")
    ax.set_xlabel("$\\rho_{\\rm tor}$")
    ax.set_ylabel("Balestri mean proxy stab. $S_{\\rm Bal}$")
    ax.set_ylim(-0.6, 1.4)
    ax.set_title("(c) Vector-Extracted Radial Proxies (Figs. 14/16/18)")
    ax.legend(loc="upper left", fontsize=6.7)
    ax.grid(alpha=0.22)

    plt.savefig(os.path.join(FIG, "fig5_geometric_proxies_validation.png"), bbox_inches="tight")
    plt.close()


def fig6_loo_transfer_overfit():
    fig, axes = plt.subplots(1, 3, figsize=(15.4, 4.9), gridspec_kw={"width_ratios": [1.30, 1.02, 1.12], "wspace": 0.30})

    # (a) Zero-fit DIII-D -> AUG transfer: paired bootstrap Delta R^2_OOS vs IPB98(y,2)
    ax = axes[0]
    tr = pd.read_csv(os.path.join(DATA, "loo_diiid_to_aug_transfer.csv"))
    tr0 = tr[tr["aug_geom"] == "Balestri_43493_Ip0.6"].set_index("model")
    bt = pd.read_csv(os.path.join(DATA, "loo_diiid_to_aug_bootstrap.csv"))
    bt0 = bt[bt["aug_geom"] == "Balestri_43493_Ip0.6"].set_index("model")
    r2_ipb = float(tr0.loc["IPB98(y,2)_PT_ref", "r2_oos"])

    order = [
        ("DIIID_KDE_lin_M2",     "DIII-D KDE-lin"),
        ("DIIID+vrot(30km/s)",   "+$v_{\\rm rot}$ (30 km/s)"),
        ("Lunia2025_Tab1(noM)",  "Lunia 2025 Tab.1"),
        ("DIIID_BayesHier_n260", "Bayes Hier."),
        ("DIIID_OLS_n260",       "DIII-D OLS"),
        ("DIIID+vrot(66km/s)",   "+$v_{\\rm rot}$ (66 km/s)"),
    ]
    yy = np.arange(len(order))[::-1]
    ax.axvline(0.0, color="#333333", ls="--", lw=1.3, zorder=2, label=f"IPB98(y,2) ref ($R^2={r2_ipb:.3f}$)")
    added_blue = False
    added_red = False
    added_joint = False
    for idx_m, (mkey, mlbl) in enumerate(order):
        rb = bt0.loc[mkey]
        rt = tr0.loc[mkey]
        dr2 = float(rb["delta_r2"])
        lo_a, hi_a = float(rb["dr2_iid_lo"]), float(rb["dr2_iid_hi"])
        if "joint_dr2_lo" in rb and pd.notna(rb["joint_dr2_lo"]):
            lo_j, hi_j = float(rb["joint_dr2_lo"]), float(rb["joint_dr2_hi"])
            ax.plot([lo_j, hi_j], [yy[idx_m], yy[idx_m]], color="#888888", lw=1.6, alpha=0.55, zorder=3,
                    label="Joint DIII-D + AUG 95% CI" if not added_joint else None)
            ax.plot([lo_j, hi_j], [yy[idx_m], yy[idx_m]], "|", color="#888888", ms=5, alpha=0.65, zorder=3)
            added_joint = True
        spans_zero = (lo_a <= 0.0 <= hi_a)
        col = "#1f77b4" if spans_zero else "#d62728"
        lbl_err = None
        if spans_zero and not added_blue:
            lbl_err = "39-pt AUG boot CI (spans 0)"
            added_blue = True
        elif (not spans_zero) and not added_red:
            lbl_err = "39-pt AUG boot CI ($<0$)"
            added_red = True
        ax.errorbar(dr2, yy[idx_m], xerr=[[dr2 - lo_a], [hi_a - dr2]], fmt="o",
                    color=col, ms=5.5, lw=2.0, capsize=3.2, zorder=5, label=lbl_err)
        ax.text(0.355, yy[idx_m], f"$R^2_{{\\log}}={rt['r2_oos']:.3f}$", va="center", ha="left", fontsize=7.2, color="#222222")
    ax.set_yticks(yy)
    ax.set_yticklabels([lbl for _, lbl in order], fontsize=8.0)
    ax.set_xlim(-0.76, 0.62)
    ax.set_ylim(-1.95, len(order) - 0.35)
    ax.set_xlabel("Log-space $\\Delta R^2_{\\rm OOS} = R^2_{\\rm model} - R^2_{\\rm IPB98}$ (AUG Fig. 10, $n=39$)")
    ax.set_title("(a) Zero-Fit Transfer vs IPB98(y,2)\n(0 AUG fits; KDE-lin margin not robust)", pad=10)
    ax.grid(axis="x", alpha=0.22)
    ax.legend(loc="lower left", ncol=2, columnspacing=0.9, handlelength=1.4, fontsize=6.1, frameon=True, framealpha=0.94)

    # (b) Zero-parameter geometric-proxy LOO skill (gain & H98)
    ax = axes[1]
    lg = pd.read_csv(os.path.join(DATA, "loo_proxy_gain.csv"))
    lh = pd.read_csv(os.path.join(DATA, "loo_proxy_h98.csv"))
    keep = ["neg_delta_avg", "neg_delta_nonX", "neg_delta_min", "stab_vDy", "stab_dvDy", "stab_gyy", "stab_mean3"]
    lbls = ["$-\\delta_{\\rm avg}$", "$-\\delta_{\\rm nonX}$", "$-\\delta_{\\rm min}$", "$S_{v_{Dy}}$", "$S_{|dv_{Dy}|}$", "$S_{g^{yy}}$", "$S_{\\rm mean3}$"]
    lg_k = lg.set_index("predictor").loc[keep]
    lh_k = lh.set_index("predictor").loc[keep]
    x = np.arange(len(keep)); w = 0.36
    ax.bar(x - w/2, lg_k["skill_vs_null"], width=w, color="#1f77b4", edgecolor="k", lw=0.5, label="Matched NT/PT gain ($n=6$)")
    ax.bar(x + w/2, lh_k["skill_vs_null"], width=w, color="#ff7f0e", edgecolor="k", lw=0.5, label="Exp. $\\ln H_{98}$ ($n=7$)")
    ax.axhline(0, color="k", lw=0.9)
    ax.set_xticks(x); ax.set_xticklabels(lbls, rotation=32, ha="right", fontsize=7.6)
    ax.set_ylabel("LOO skill ($1 - \\mathrm{RMSE}/\\mathrm{RMSE}_{\\rm null}$)")
    ax.set_title("(b) 1-Slope Proxy LOO Skill (4 Devices)", pad=10)
    ax.legend(loc="upper left", fontsize=6.9, frameon=True)
    ax.grid(axis="y", alpha=0.22)

    # (c) Regularized cross-machine Ridge LOO-by-device blow-up!
    ax = axes[2]
    mm = pd.read_csv(os.path.join(DATA, "multimachine_ridge_loo_path.csv"))
    me = mm[mm["weight_mode"] == "equal_device"]
    ax.plot(me["df_eff"], me["loo_rmse_all"], "k-", lw=2.2, label="Weighted LOO (all 4)")
    ax.plot(me["df_eff"], me["loo_rmse_AUG"], "--", color="#d62728", lw=1.4, label="Hold out AUG ($n=50$)")
    ax.plot(me["df_eff"], me["loo_rmse_TCV"], "--", color="#1f77b4", lw=1.4, label="Hold out TCV ($n=2$)")
    ax.plot(me["df_eff"], me["loo_rmse_DIIID"], ":", color="#2ca02c", lw=1.5, label="Hold out DIII-D ($n=260$)")
    ax.plot(me["df_eff"], me["loo_rmse_JET"], ":", color="#9467bd", lw=1.5, label="Hold out JET ($n=1$)")
    ax.set_xlabel("Effective degrees of freedom $\\mathrm{df}_{\\rm eff}(\\lambda)$")
    ax.set_ylabel("LOO-by-device $\\ln H_{98}$ RMSE")
    ax.set_ylim(0, 2.0)
    ax.set_title("(c) Cross-Machine Overfit Diagnostic\n(Equal-dev; $R^2_{\\rm dev}(\\delta_l)=0.986$)", pad=10)
    ax.legend(loc="upper left", fontsize=6.7, frameon=True)
    ax.grid(alpha=0.22)

    plt.savefig(os.path.join(FIG, "fig6_loo_transfer_overfit.png"), bbox_inches="tight")
    plt.close()


def main():
    d3d_res = json.load(open(os.path.join(DATA, "diiid_reanalysis_summary.json")))
    fig1_diiid_replication_confounders(d3d_res)
    fig2_collinearity_cv_bayesian(d3d_res)
    fig3_dimensionless_marinoni(d3d_res)
    fig4_multimachine_digitization_aug()
    fig5_geometric_proxies()
    fig6_loo_transfer_overfit()
    print("Generated all 6 figures in", FIG)


if __name__ == "__main__":
    main()

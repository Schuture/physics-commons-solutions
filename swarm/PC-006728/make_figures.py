#!/usr/bin/env python3
"""Generate publication-quality summary figures for PC-006728."""
import json
import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)

RES_DIR = os.path.join(ROOT, "results")
FIG_DIR = os.path.join(ROOT, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "legend.fontsize": 8.2,
    "figure.dpi": 150,
    "axes.spines.top": False,
    "axes.spines.right": False,
})


def main():
    with open(os.path.join(RES_DIR, "stage1_brazil_aids_2010.json")) as f:
        s1 = json.load(f)
    with open(os.path.join(RES_DIR, "stage1c_polish.json")) as f:
        s1c = json.load(f)
    with open(os.path.join(RES_DIR, "stage2a_aids_panel.json")) as f:
        s2a = json.load(f)
    with open(os.path.join(RES_DIR, "stage2b_ext_us_cont.json")) as f:
        s2b = json.load(f)
    with open(os.path.join(RES_DIR, "stage3_cv_boot_sbc_conv.json")) as f:
        s3 = json.load(f)

    br = pd.read_csv(os.path.join(ROOT, "data", "brazil_2010.csv"))
    x, y = br["pop"].values.astype(float), br["aids"].values.astype(float)
    x0 = s1["x0"]
    xg = np.array(s1["slope_curves"]["x_grid"])

    # ------------------------------------------------------------------
    # Fig 1: Brazil AIDS 2010 — Rate, local slope beta(x), zero calibration
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(15.2, 4.4))
    bins = np.geomspace(1000, 1.2e7, 15)
    tmp = pd.DataFrame({"x": x, "y": y, "b": pd.cut(x, bins=bins)})
    g = tmp.groupby("b", observed=True).agg(mx=("x", "mean"), sy=("y", "sum"), sx=("x", "sum"))
    rate_b = 1e5 * g["sy"] / g["sx"]
    se_r = 1e5 * np.sqrt(np.maximum(g["sy"], 1.0)) / g["sx"]

    ax = axes[0]
    ax.errorbar(g["mx"], rate_b, yerr=1.96 * se_r, fmt="o", color="black", ms=5, capsize=2, label="All 5,565 mun. (binned ±1.96 SE)")
    for ms, col, ls, lbl in [
        ("power", "#888888", "--", "Power law (NB2-het)"),
        ("quadratic", "#d95f02", "-.", "Quadratic in log x"),
        ("piecewise", "#1b9e77", ":", "Piecewise (xc=196k)"),
        ("rate_logistic", "#7570b3", "-", "Rate-logistic (xc=79k)"),
    ]:
        m_c = np.array(s1["slope_curves"][f"nb2_het_{ms}"]["mean"])
        ax.plot(xg, 1e5 * m_c / xg, color=col, ls=ls, lw=2.0, label=lbl)
    ax.set_xscale("log")
    ax.set_xlabel("Municipality population $x$")
    ax.set_ylabel("AIDS deaths per 100,000 ($10^5 m(x)/x$)")
    ax.set_title("(A) Brazil AIDS 2010: per-capita rate")
    ax.legend(frameon=False, loc="upper left")
    ax.set_ylim(0, 14.5)

    ax = axes[1]
    ax.axhline(1.0, color="gray", lw=0.8, ls="--")
    for ms, col, ls, lbl in [
        ("power", "#888888", "--", "Power (NB2-het)"),
        ("quadratic", "#d95f02", "-.", "Quadratic (NB2-het)"),
        ("piecewise", "#1b9e77", ":", "Piecewise (NB2-het)"),
        ("rate_logistic", "#7570b3", "-", "Rate-logistic (NB2-het)"),
        ("lrGP400_rate_logistic", "#000000", "-", "Rate-logistic (lrGP400)"),
        ("lrGP400_quadratic", "#e7298a", "--", "Quadratic (lrGP400)"),
    ]:
        b_c = np.array(s1["slope_curves"][ms if ms.startswith("lrGP") else f"nb2_het_{ms}"]["beta"])
        ax.plot(xg, b_c, color=col, ls=ls, lw=2.0 if "lrGP" in ms else 1.6, label=lbl)
    pts = np.array(s3["block_bootstrap_uf27"]["x_pts"])
    lo = [d["q025"] for d in s3["block_bootstrap_uf27"]["beta_rl_pts"]]
    hi = [d["q975"] for d in s3["block_bootstrap_uf27"]["beta_rl_pts"]]
    ax.fill_between(pts, lo, hi, color="#7570b3", alpha=0.16, label="95% UF block-boot band")
    ax.set_xscale("log")
    ax.set_xlabel("Municipality population $x$")
    ax.set_ylabel(r"Local scaling slope $\beta(x) = d\log m / d\log x$")
    ax.set_title(r"(B) Local slope $\beta(x)$ across models")
    ax.set_ylim(0.75, 1.80)
    ax.legend(frameon=False, loc="lower left", fontsize=7.4)

    ax = axes[2]
    bcal_pois = s1["diagnostics"]["poisson|power"]["bin_calibration"]
    bcal_rl = s1["diagnostics"]["nb2_het|rate_logistic"]["bin_calibration"]
    bcal_pw = s1["diagnostics"]["nb2_het|power"]["bin_calibration"]
    bx = np.arange(len(bcal_rl))
    blbls = ["<5k", "5-10k", "10-20k", "20-50k", "50-100k", "100-300k", "300k-1M", ">1M"]
    ax.plot(bx, [r["zero_obs"] for r in bcal_rl], "ko-", lw=2, ms=6, label="Observed $P(y=0)$")
    ax.plot(bx, [r["zero_pred"] for r in bcal_pois], "^--", color="#d95f02", lw=1.4, label="Poisson power")
    ax.plot(bx, [r["zero_pred"] for r in bcal_pw], "s:", color="#1b9e77", lw=1.4, label="NB2-het power")
    ax.plot(bx, [r["zero_pred"] for r in bcal_rl], "d-", color="#7570b3", lw=1.6, label="NB2-het rate-logistic")
    ax.set_xticks(bx); ax.set_xticklabels(blbls, rotation=30, ha="right")
    ax.set_ylabel("Fraction of municipalities with $y = 0$")
    ax.set_title("(C) Zero-count calibration (no zero inflation)")
    ax.legend(frameon=False, loc="upper right")

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig1_brazil_aids_2010.png"), bbox_inches="tight")
    plt.close(fig)

    # ------------------------------------------------------------------
    # Fig 2: Temporal stability (1996-2012) & Cross-indicator / Cross-country
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(15.4, 4.5))
    ax = axes[0]
    yrs = ["1996", "2000", "2005", "2008", "2009", "2010", "2011", "2012"]
    cmap = plt.cm.viridis(np.linspace(0.05, 0.92, len(yrs)))
    for yr, col in zip(yrs, cmap):
        sc = s2a["brazil_aids_panel"][yr]["summary_curve"]
        ax.plot(sc["x_grid"], sc["beta_ratelog"], color=col, lw=2.1 if yr == "2010" else 1.5,
                ls="--" if yr == "2010" else "-", label=yr)
    ax.axhline(1.0, color="gray", lw=0.8, ls=":")
    ax.set_xscale("log"); ax.set_ylim(0.85, 2.05)
    ax.set_xlabel("Municipality population $x$")
    ax.set_ylabel(r"Local slope $\beta(x)$ (rate-logistic)")
    ax.set_title("(A) Brazil AIDS 1996–2012 stability")
    ax.legend(frameon=False, ncol=2, fontsize=7.5)

    ax = axes[1]
    ft_nbh = {r["mean_spec"]: r for r in s1["factorial_table"] if r["family"] == "nb2_het"}
    ds_labels = [
        "BR AIDS 2010\n(67% z)", "BR AIDS 96–12\n(21% z)", "BR Ext 2010\n(5% z)",
        "US COV May20\n(53% z)", "US COV Dec20\n(3% z)", "US COV Dec22\n(1% z)",
        "BR GDP 2010*\n(cont. U)", "US Roads 13*\n(cont.)", "US GDP 13*\n(cont.)",
    ]
    lrt_ns = [
        2 * (ft_nbh["rate_logistic"]["loglik"] - ft_nbh["power"]["loglik"]),
        s2a["brazil_aids_panel"]["pool_1996_2012"]["summary_curve"]["lrt_rl_nb2het"],
        s2b["brazil_ext"]["2010"]["summary_curve"]["lrt_rl_nb2het"],
        s2b["us_covid"]["deaths_2020_05_01"]["summary_curve"]["lrt_rl_nb2het"],
        s2b["us_covid"]["deaths_2020_12_31"]["summary_curve"]["lrt_rl_nb2het"],
        s2b["us_covid"]["deaths_2022_12_31"]["summary_curve"]["lrt_rl_nb2het"],
        s2b["continuous"]["brazil_gdp_2010"]["summary"]["lrt_quad_ns"],
        s2b["continuous"]["usa_roads_2013"]["summary"]["lrt_quad_ns"],
        s2b["continuous"]["usa_gdp_2013"]["summary"]["lrt_quad_ns"],
    ]
    lrt_sp = [
        2 * (s1["lowrank_gp"]["M400_rate_logistic"]["loglik"] - s1["lowrank_gp"]["M400_power"]["loglik"]),
        s2a["brazil_aids_panel"]["pool_1996_2012"]["summary_curve"]["lrt_rl_gp"],
        s2b["brazil_ext"]["2010"]["summary_curve"]["lrt_rl_gp"],
        s2b["us_covid"]["deaths_2020_05_01"]["summary_curve"]["lrt_rl_gp"],
        s2b["us_covid"]["deaths_2020_12_31"]["summary_curve"]["lrt_rl_gp"],
        s2b["us_covid"]["deaths_2022_12_31"]["summary_curve"]["lrt_rl_gp"],
        s2b["continuous"]["brazil_gdp_2010"]["summary"]["lrt_quad_sp"],
        s2b["continuous"]["usa_roads_2013"]["summary"]["lrt_quad_sp"],
        s2b["continuous"]["usa_gdp_2013"]["summary"]["lrt_quad_sp"],
    ]
    xi = np.arange(len(ds_labels)); w = 0.36
    ax.bar(xi - w / 2, lrt_ns, width=w, color="#7570b3", label="Non-spatial (NB2-het / LN-het)")
    ax.bar(xi + w / 2, lrt_sp, width=w, color="#1b9e77", label="Spatial Matérn GP")
    ax.axhline(5.99, color="red", ls="--", lw=1.0, label=r"$\chi^2_2$ 95% (5.99)")
    ax.set_xticks(xi); ax.set_xticklabels(ds_labels, rotation=38, ha="right", fontsize=7.2)
    ax.set_ylabel("LRT vs constant power law")
    ax.set_yscale("symlog", linthresh=10.0)
    ax.set_title("(B) Curvature LRT (*continuous = quad)")
    ax.legend(frameon=False, fontsize=7.3)

    ax = axes[2]
    us = pd.read_csv(os.path.join(ROOT, "data", "us_covid_counties.csv"))
    us = us[us["contig"] == 1]
    bins_us = np.geomspace(1000, 1e7, 11)
    for col_d, lbl, color, ls in [
        ("deaths_2020_05_01", "US COVID May 2020 (53% z)", "#e7298a", "-"),
        ("deaths_2020_10_01", "US COVID Oct 2020 (15% z)", "#d95f02", "-."),
        ("deaths_2020_12_31", "US COVID Dec 2020 (3% z)", "#66a61e", "--"),
        ("deaths_2022_12_31", "US COVID Dec 2022 (1% z)", "#1f78b4", "-"),
    ]:
        t = pd.DataFrame({"x": us["pop"].values, "y": us[col_d].values, "b": pd.cut(us["pop"].values, bins=bins_us)})
        gg = t.groupby("b", observed=True).agg(mx=("x", "mean"), sy=("y", "sum"), sx=("x", "sum"))
        r = 1e5 * gg["sy"] / gg["sx"]
        r = r / r.iloc[0]
        ax.plot(gg["mx"], r, "o", ls=ls, color=color, lw=1.8, ms=4, label=lbl)
    # Add BR AIDS 2010 & BR GDP 2010 normalized
    for lbl, ya, col, ls in [("BR AIDS 2010 (67% z)", br["aids"].values, "#7570b3", "-"),
                              ("BR GDP 2010 (0% z)", br["gdp"].values, "#000000", ":")]:
        t = pd.DataFrame({"x": br["pop"].values, "y": ya, "b": pd.cut(br["pop"].values, bins=np.geomspace(1000, 1.2e7, 12))})
        gg = t.groupby("b", observed=True).agg(mx=("x", "mean"), sy=("y", "sum"), sx=("x", "sum"))
        r = gg["sy"] / gg["sx"]
        r = r / r.iloc[0]
        ax.plot(gg["mx"], r, "s", ls=ls, color=col, lw=1.8, ms=3.5, label=lbl)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.axhline(1.0, color="gray", lw=0.7, ls=":")
    ax.set_xlabel("Population $x$")
    ax.set_ylabel("Per-capita ratio (relative to smallest bin)")
    ax.set_title("(C) No single curve across indicators/countries")
    ax.legend(frameon=False, fontsize=7.0, loc="upper left")

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig2_panel_and_multicountry.png"), bbox_inches="tight")
    plt.close(fig)

    # ------------------------------------------------------------------
    # Fig 3: Ablation, Piecewise Profiles (NS vs Spatial), Spatial CV
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(15.2, 4.3))
    ax = axes[0]
    labels_ab = ["y > 0 only\n(N=1,812)", "in aids.dat\n(N=4,372)", "Full census\n(N=5,565)"]
    keys_ab = ["pos_only_1812", "in_aids_dat_4372", "full_5565"]
    b_pois = [s1["ablation"][k]["poisson_power"]["params"][1] for k in keys_ab]
    b_nb = [s1["ablation"][k]["nb2_het_power"]["params"][1] for k in keys_ab]
    xa = np.arange(3)
    ax.bar(xa - 0.18, b_pois, width=0.35, color="#d95f02", label="Poisson power")
    ax.bar(xa + 0.18, b_nb, width=0.35, color="#7570b3", label="NB2-het power")
    ax.axhline(1.0, color="gray", ls="--", lw=0.9)
    ax.plot(-0.18, 0.61, "kv", ms=8, label="Leitão (2016) city (0.61)")
    ax.plot(-0.18, 1.04, "k^", ms=8, label="Leitão (2016) person (1.04)")
    ax.set_xticks(xa); ax.set_xticklabels(labels_ab)
    ax.set_ylabel(r"Estimated constant exponent $\hat{\beta}$")
    ax.set_title("(A) Effect of dropping zero municipalities")
    ax.set_ylim(0.4, 1.68)
    ax.legend(frameon=False, fontsize=7.3, loc="upper left")

    ax = axes[1]
    prof = s1["piecewise_profile"]
    mx_ns = max(prof["loglik"])
    ax.plot(prof["xc"], [ll - mx_ns for ll in prof["loglik"]], "o-", color="#1b9e77", ms=4, lw=1.8, label="Non-spatial NB2-het")
    pg = s1c["lrGP100_piecewise_profile"]
    mx_sp = max(pg["loglik"])
    ax.plot(pg["xc"], [ll - mx_sp for ll in pg["loglik"]], "s--", color="#7570b3", ms=4, lw=1.8, label="Spatial lrGP100")
    ax.axhline(-1.92, color="red", ls="--", lw=1.0, label="95% profile CI (-1.92)")
    ax.axvline(10090, color="gray", ls=":", lw=1.2, label="Barthelemy (2019) $P_c$=10,090")
    ax.set_xscale("log")
    ax.set_xlabel("Breakpoint population $x_c$")
    ax.set_ylabel(r"$\ell(x_c) - \ell_{\max}$")
    ax.set_title("(B) Piecewise breakpoint profile log-lik")
    ax.set_ylim(-16.5, 1.3)
    ax.legend(frameon=True, facecolor="white", framealpha=0.92, edgecolor="none", fontsize=7.1, loc="center left")

    ax = axes[2]
    cv_uf = s3["spatial_cv_brazil_aids"]["uf_27"]["models"]
    cv_km = s3["spatial_cv_brazil_aids"]["kmeans_20"]["models"]
    ms_c = ["quadratic", "cubic", "piecewise", "rate_logistic", "spline_5"]
    xcv = np.arange(len(ms_c))
    ax.bar(xcv - 0.18, [cv_uf[m]["delta_oos_ll_vs_power"] for m in ms_c], width=0.35, color="#7570b3", label="27-UF LOSO CV")
    ax.bar(xcv + 0.18, [cv_km[m]["delta_oos_ll_vs_power"] for m in ms_c], width=0.35, color="#1b9e77", label="20-block k-means CV")
    ax.axhline(0.0, color="black", lw=0.8)
    ax.set_xticks(xcv); ax.set_xticklabels(ms_c, rotation=28, ha="right", fontsize=8)
    ax.set_ylabel(r"$\Delta$ OOS log-lik vs power law")
    ax.set_title("(C) Brazil AIDS 2010 spatial block CV")
    ax.legend(frameon=False, fontsize=8)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig3_ablation_profile_cv.png"), bbox_inches="tight")
    plt.close(fig)

    # ------------------------------------------------------------------
    # Fig 4: Spatial GP knot convergence + SBC null inflation + IS check
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(15.2, 4.2))
    ax = axes[0]
    Ms = [50, 100, 200, 400, 600]
    lrt_q_m = [2 * (s1["lowrank_gp"][f"M{m}_quadratic"]["loglik"] - s1["lowrank_gp"][f"M{m}_power"]["loglik"]) for m in Ms]
    lrt_r_m = [2 * (s1["lowrank_gp"][f"M{m}_rate_logistic"]["loglik"] - s1["lowrank_gp"][f"M{m}_power"]["loglik"]) for m in Ms]
    ax.plot(Ms, lrt_q_m, "o-", color="#d95f02", lw=2, label="Quadratic vs power")
    ax.plot(Ms, lrt_r_m, "s-", color="#7570b3", lw=2, label="Rate-logistic vs power")
    ax.axhline(16.34, color="#d95f02", ls=":", lw=1.2, label="Non-spatial quad (16.3)")
    ax.axhline(33.98, color="#7570b3", ls=":", lw=1.2, label="Non-spatial RL (34.0)")
    ax.set_xlabel("Spatial Matérn-3/2 knots $M$")
    ax.set_ylabel("LRT ($2\\Delta\\ell$) vs power law")
    ax.set_title("(A) Knot convergence of spatial LRT")
    ax.legend(frameon=True, facecolor="white", framealpha=0.92, edgecolor="none", fontsize=7.4, loc="center right")

    ax = axes[1]
    cats = ["Quad\n(non-sp H0)", "Quad\n(spatial H0)", "Quad\n(obs NS)", "Quad\n(lrGP400)",
            "RL\n(non-sp H0)", "RL\n(spatial H0)", "RL\n(obs NS)", "RL\n(lrGP400)"]
    vals = [
        s3["sbc"]["null_nonspatial"]["quad_q95"],
        s3["sbc"]["null_spatial_gp_naive_test"]["quad_q95"],
        s3["sbc"]["observed_lrt"]["quad"],
        lrt_q_m[3],
        s3["sbc"]["null_nonspatial"]["rl_q95"],
        s3["sbc"]["null_spatial_gp_naive_test"]["rl_q95"],
        s3["sbc"]["observed_lrt"]["rl"],
        lrt_r_m[3],
    ]
    cols = ["#bbbbbb", "#e41a1c", "#fdae6b", "#d95f02", "#bbbbbb", "#e41a1c", "#bcbddc", "#7570b3"]
    ax.bar(np.arange(len(cats)), vals, color=cols)
    ax.set_xticks(np.arange(len(cats))); ax.set_xticklabels(cats, rotation=32, ha="right", fontsize=7.2)
    ax.set_ylabel("LRT statistic (or 95th pct null)")
    ax.set_title("(B) SBC null thresholds vs observed LRT")

    ax = axes[2]
    isr = s3["convergence"]["laplace_vs_is_M100"]
    Ss = [r["S"] for r in isr]
    diffs = [r["diff_is_minus_lap"] for r in isr]
    ses = [r["is_se"] for r in isr]
    ax.errorbar(Ss, diffs, yerr=[1.96 * s for s in ses], fmt="o-", color="#1b9e77", lw=1.8, capsize=3, label="IS − Laplace (±1.96 SE)")
    ax.axhline(0.0, color="gray", ls="--", lw=0.9)
    ax.set_xscale("log")
    ax.set_xlabel("Importance sampling draws $S$ (M=100)")
    ax.set_ylabel(r"$\hat{\ell}_{\mathrm{IS}} - \hat{\ell}_{\mathrm{Laplace}}$")
    ax.set_title("(C) Laplace accuracy via importance sampling")
    ax.legend(frameon=False, loc="lower right")
    ax.set_ylim(-0.04, 0.14)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig4_convergence_and_sbc.png"), bbox_inches="tight")
    plt.close(fig)
    print("Generated 4 figures in", FIG_DIR)


if __name__ == "__main__":
    main()

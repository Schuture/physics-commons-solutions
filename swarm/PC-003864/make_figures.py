#!/usr/bin/env python3
"""
Generate 4 publication-grade figures and compute within-country sensitivity R^2
and full summary JSON tables for PC-003864.
"""
import os, sys, json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from city_delineation import UrbanSystem

BASE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(BASE, "data")
RES = os.path.join(BASE, "results")
FIG = os.path.join(BASE, "figures")
os.makedirs(FIG, exist_ok=True)

plt.rcParams.update({
    "font.size": 9,
    "axes.titlesize": 10,
    "axes.labelsize": 9,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "legend.fontsize": 8,
    "figure.dpi": 180,
})


def load_all():
    dfs = []
    for fn in ["cube_uk_msoa_enriched.csv.gz", "cube_fr_commune_enriched.csv.gz", "cube_us_county_enriched.csv.gz"]:
        dfs.append(pd.read_csv(f"{RES}/{fn}"))
    return pd.concat(dfs, ignore_index=True)


def fig1_boundary_phase_maps(df):
    """2x3 phase maps of beta(d_min, c_min) at N_min=50,000 for UK, FR, US (ODIAC 1km):
    Top row = LN_OLS, Bottom row = LN_free, with BIC>=6 significance markers (- sub, + sup).
    """
    fig, axes = plt.subplots(2, 3, figsize=(13.5, 7.2), constrained_layout=True)
    systems = [("UK_MSOA", "England & Wales (7,264 MSOAs)", 125.0),
               ("FR_Commune", "Metropolitan France (34,735 Communes)", 40.0),
               ("US_County", "Contiguous US (3,108 Counties)", 35.0)]
    norm = TwoSlopeNorm(vmin=0.72, vcenter=1.00, vmax=1.28)
    cmap = plt.cm.RdBu_r

    for col, (sname, title, dc) in enumerate(systems):
        sub = df[(df["system"] == sname) & (df["y_key"] == "odiac_annual") & (df["N_min"] == 50000)]
        d_vals = sorted(sub["d_min"].unique())
        c_vals = sorted(sub["c_min"].unique())
        for row, (m, mlabel) in enumerate([("LN_OLS", "OLS (Log-Normal $\\delta=2$)"),
                                           ("LN_free", "Heteroskedastic MLE (LN free-$\\delta$)")]):
            ax = axes[row, col]
            grid = np.full((len(c_vals), len(d_vals)), np.nan)
            reg_grid = np.full((len(c_vals), len(d_vals)), "", dtype=object)
            for _, r in sub.iterrows():
                i = c_vals.index(r["c_min"])
                j = d_vals.index(r["d_min"])
                grid[i, j] = r[f"beta_{m}"]
                reg_grid[i, j] = r[f"reg_{m}"]
            im = ax.imshow(grid, origin="lower", aspect="auto", cmap=cmap, norm=norm)
            # Mark robust sublinear (-) and superlinear (+) where delta_BIC >= 6
            for i in range(len(c_vals)):
                for j in range(len(d_vals)):
                    rg = reg_grid[i, j]
                    if rg == "sublinear":
                        ax.text(j, i, "−", ha="center", va="center", color="white", fontsize=9, fontweight="bold")
                    elif rg == "superlinear":
                        ax.text(j, i, "+", ha="center", va="center", color="white", fontsize=9, fontweight="bold")
            # Mark percolation threshold d_c
            dc_idx = np.searchsorted(d_vals, dc) - 0.5
            if 0 <= dc_idx <= len(d_vals) - 1:
                ax.axvline(dc_idx, color="black", ls="--", lw=1.3, label="$d_c$ (percolation)")
            # Highlight Z2 functional commuting band [0.05, 0.30]
            c_lo = c_vals.index(0.05) - 0.5
            c_hi = c_vals.index(0.30) + 0.5
            ax.axhline(c_lo, color="lime", ls=":", lw=1.2)
            ax.axhline(c_hi, color="lime", ls=":", lw=1.2)

            ax.set_xticks(range(0, len(d_vals), 2))
            ax.set_xticklabels([f"{int(d_vals[k])}" for k in range(0, len(d_vals), 2)], rotation=45, ha="right")
            ax.set_yticks(range(len(c_vals)))
            ax.set_yticklabels([f"{c:.2f}" for c in c_vals])
            if row == 0:
                ax.set_title(title, fontweight="bold")
            if col == 0:
                ax.set_ylabel(f"{mlabel}\nCommuting threshold $c_{{\\min}}$")
            if row == 1:
                ax.set_xlabel("Density threshold $d_{\\min}$ (persons/km$^2$)")

    cbar = fig.colorbar(im, ax=axes, shrink=0.88, pad=0.02)
    cbar.set_label("CO$_2$ scaling exponent $\\hat{\\beta}$ (ODIAC 1 km, $N_{\\min}=50\\mathrm{k}$)\n[+ / − denote $\\Delta\\mathrm{BIC} \\geq 6$ super/sublinear; dashed = $d_c$; dotted = $Z_2$]")
    fig.savefig(f"{FIG}/fig1_boundary_phase_maps.png", bbox_inches="tight")
    plt.close(fig)
    print("Saved fig1_boundary_phase_maps.png")


def fig2_jensen_and_inverted_u(df):
    """Left: Exact Two-Term Estimator-Shift Identity (OLS - LN_free = Jensen + Reweight).
    Right: Universal inverted-U per-capita CO2 profile (mean vs median) across UK, FR, US.
    """
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.8), constrained_layout=True)

    # Panel A: First-order WLS/Jensen decomposition (dynamically computed R^2)
    ax = axes[0]
    specs_a = [
        ("odiac_annual", "#1f77b4", "ODIAC 1 km Total"),
        ("graced_Total4", "#2ca02c", "GRACED Total4"),
        ("graced_GroundTransport", "#ff7f0e", "GRACED Transport"),
        ("graced_Industry", "#9467bd", "GRACED Industry"),
        ("graced_Power", "#d62728", "GRACED Power"),
    ]
    n_tot_a = 0
    for yk, col, name in specs_a:
        sub = df[df["y_key"] == yk]
        emp = sub["beta_LN_OLS"] - sub["beta_LN_free"]
        pred = sub["term_total_est_shift"]
        r2 = 1.0 - np.sum((emp - pred) ** 2) / np.sum((emp - emp.mean()) ** 2)
        n_tot_a += len(sub)
        ax.scatter(pred, emp, s=7, alpha=0.22, color=col, label=f"{name} ($R^2={r2:.3f}$)", rasterized=True)
    lims = [-0.25, 1.35]
    ax.plot(lims, lims, "k--", lw=1.2, label="$y=x$ (zero variance-score limit)")
    ax.set_xlim(lims); ax.set_ylim(lims)
    ax.set_xlabel("First-order WLS/Jensen decomposition $\\Delta\\beta_{\\mathrm{Jensen}} + \\Delta\\beta_{\\mathrm{Reweight}}$")
    ax.set_ylabel("Empirical estimator shift $\\hat{\\beta}_{\\mathrm{OLS}} - \\hat{\\beta}_{\\mathrm{LN\\text{-}free}}$")
    ax.set_title(f"(A) First-Order WLS/Jensen Estimator Shift ($n = {n_tot_a:,}$ cells)", fontweight="bold")
    ax.legend(loc="upper left", frameon=True, markerscale=2.0)
    ax.grid(alpha=0.25)

    # Panel B: Mean vs Median per-capita CO2 (normalized to bin-max) vs City Population N
    ax = axes[1]
    bins = np.array([1e3, 1e4, 3e4, 1e5, 3e5, 1e6, 3e6, 1e8])
    b_mid = np.sqrt(bins[:-1] * bins[1:])
    b_mid[-1] = 6e6
    specs = [
        ("UK_MSOA", "uk_msoa.npz", 500, "#1f77b4", "UK ($d=500, c=0.15$)"),
        ("FR_Commune", "fr_commune.npz", 500, "#2ca02c", "France ($d=500, c=0.15$)"),
        ("US_County", "us_county.npz", 100, "#d62728", "US ($d=100, c=0.15$)"),
    ]
    for sname, npz_fn, d0, col, lbl in specs:
        s = UrbanSystem.from_npz(sname, f"{DATA}/{npz_fn}")
        cs = s.build_density_cores(d0)
        res = s.delineate(cs, 0.15, "odiac_annual")
        N, Y = res["N"], res["Y"]
        xs, means, meds = [], [], []
        for b0, b1 in zip(bins[:-1], bins[1:]):
            m = (N >= b0) & (N < b1) & (Y > 0)
            if np.sum(m) >= 3 or (b0 >= 3e6 and np.sum(m) >= 1):
                e = Y[m] / N[m]
                xs.append(np.median(N[m]))
                means.append(np.mean(e))
                meds.append(np.median(e))
        means = np.array(means); meds = np.array(meds)
        scale = meds[np.argmax(np.array(xs) >= 1e5)] if any(np.array(xs) >= 1e5) else meds.max()
        ax.plot(xs, means / scale, "-o", color=col, lw=2.0, ms=5, label=f"{lbl} — Mean $\\mathbb{{E}}[Y/N]$")
        ax.plot(xs, meds / scale, "--s", color=col, lw=1.4, ms=4, alpha=0.75, label=f"{lbl} — Median (OLS)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.axvline(5e4, color="gray", ls=":", lw=1.2)
    ax.text(5.8e4, 0.34, "$N_{\\min}=50\\mathrm{k}$\n(hump peak)", fontsize=8, color="dimgray")
    ax.set_xlabel("City resident population $N$")
    ax.set_ylabel("Per-capita ODIAC CO$_2$ (normalized to $N\\approx 10^5$ median)")
    ax.set_title("(B) Three-Country Inverted-U Profile & Mean–Median Divergence", fontweight="bold")
    ax.legend(loc="lower right", fontsize=7.2, ncol=1, frameon=True)
    ax.grid(alpha=0.25, which="both")

    fig.savefig(f"{FIG}/fig2_jensen_and_inverted_u.png", bbox_inches="tight")
    plt.close(fig)
    print("Saved fig2_jensen_and_inverted_u.png")


def fig3_sectoral_and_estimators(df):
    """Compare all 6 statistical fluctuation models across all 6 CO2 indicators in Z2_FunctionalMetro
    for UK, France, and US — showing universal estimator hierarchy and sectoral physics.
    """
    dc = {"UK_MSOA": 125.0, "FR_Commune": 40.0, "US_County": 35.0}
    z2 = df[df.apply(lambda r: r["d_min"] >= dc[r["system"]], axis=1)
            & df["c_min"].between(0.05, 0.30) & (df["N_min"] >= 50000)]

    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.8), sharey=True, constrained_layout=True)
    indicators = [
        ("odiac_annual", "ODIAC\n1 km"),
        ("graced_Total4", "GRACED\nTotal4"),
        ("graced_GroundTransport", "Ground\nTransp."),
        ("graced_Residential", "Resid."),
        ("graced_Industry", "Industry"),
        ("graced_Power", "Power"),
    ]
    models = [
        ("LN_OLS", "LN_OLS ($\\delta=2$)", "#d62728", "o"),
        ("Gamma_GLM", "Gamma GLM", "#ff7f0e", "s"),
        ("Gauss_free", "Gauss free-$\\delta$", "#9467bd", "^"),
        ("LN_free", "LN free-$\\delta$", "#1f77b4", "D"),
        ("Person_QPM", "Person QPM", "#2ca02c", "v"),
    ]
    systems = [("UK_MSOA", "England & Wales (MSOA)"),
               ("FR_Commune", "Metropolitan France (Commune)"),
               ("US_County", "Contiguous US (County)")]

    x = np.arange(len(indicators))
    offsets = np.linspace(-0.26, 0.26, len(models))

    for ax, (sname, title) in zip(axes, systems):
        sub_s = z2[z2["system"] == sname]
        ax.axhline(1.0, color="black", ls="--", lw=1.1, alpha=0.8)
        for (m, mlbl, col, mk), off in zip(models, offsets):
            meds, q25s, q75s = [], [], []
            for yk, _ in indicators:
                vals = sub_s[sub_s["y_key"] == yk][f"beta_{m}"]
                meds.append(vals.median())
                q25s.append(vals.quantile(0.25))
                q75s.append(vals.quantile(0.75))
            meds, q25s, q75s = np.array(meds), np.array(q25s), np.array(q75s)
            ax.errorbar(
                x + off, meds, yerr=[meds - q25s, q75s - meds],
                fmt=mk, color=col, ms=5.5, elinewidth=1.4, capsize=2.5, label=mlbl,
            )
        ax.set_xticks(x)
        ax.set_xticklabels([lbl for _, lbl in indicators])
        ax.set_title(title, fontweight="bold")
        ax.set_ylim(0.50, 1.95)
        ax.grid(axis="y", alpha=0.25)
    axes[0].set_ylabel("Scaling exponent $\\hat{\\beta}$ in $Z_2$ Functional Metros (median & IQR)")
    axes[0].legend(loc="upper left", frameon=True, fontsize=7.8)
    fig.savefig(f"{FIG}/fig3_sectoral_and_estimators.png", bbox_inches="tight")
    plt.close(fig)
    print("Saved fig3_sectoral_and_estimators.png")


def fig4_cross_system_prediction():
    """Strict Leave-One-Country-Out (LOCO) observed vs predicted beta across UK, FR, US
    for ODIAC 1km (LN_OLS), GRACED Total4 (Person_QPM), GRACED GroundTransport (Person_QPM),
    plus strict Cross-Country + Cross-Granularity prediction of held-out UK_LTLA and FR_EPCI.
    """
    from cross_system_and_regimes import add_weighted_geometry, A0_GRID

    dfs = []
    for tag, npz_fn, csv_fn in [
        ("UK_MSOA", "uk_msoa.npz", "cube_uk_msoa_enriched.csv.gz"),
        ("FR_Commune", "fr_commune.npz", "cube_fr_commune_enriched.csv.gz"),
        ("US_County", "us_county.npz", "cube_us_county_enriched.csv.gz"),
    ]:
        s = UrbanSystem.from_npz(tag, f"{DATA}/{npz_fn}")
        dfs.append(add_weighted_geometry(s, pd.read_csv(f"{RES}/{csv_fn}")))
    df_all = pd.concat(dfs, ignore_index=True)

    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.3), constrained_layout=True)
    panels = [
        ("odiac_annual", "beta_LN_OLS", "alpha_rho_g", "clip_g_A", "(A) ODIAC 1 km — OLS\n(Strict LOCO, 2 params)"),
        ("graced_Total4", "beta_Person_QPM", "alpha_rho_wN", "clip_wN_A", "(B) GRACED Total4 — Person QPM\n(Strict LOCO, matched weights)"),
        ("graced_GroundTransport", "beta_Person_QPM", "alpha_rho_wN", "clip_wN_A", "(C) GRACED Ground Transport — Person QPM\n(Strict LOCO, matched weights)"),
    ]
    sys_colors = {"UK_MSOA": ("#1f77b4", "UK (MSOA)"), "FR_Commune": ("#2ca02c", "France (Commune)"), "US_County": ("#d62728", "US (County)")}

    within_stats = []
    for ax, (yk, tcol, acol, cprefix, title) in zip(axes, panels):
        sub_y = df_all[df_all["y_key"] == yk].copy()
        preds = np.zeros(len(sub_y))
        for test_sys in ["UK_MSOA", "FR_Commune", "US_County"]:
            tr = sub_y[sub_y["system"] != test_sys]
            te = sub_y[sub_y["system"] == test_sys]
            te_m = (sub_y["system"] == test_sys).values
            w_tr = np.zeros(len(tr))
            for s in tr["system"].unique():
                sm = (tr["system"] == s).values
                w_tr[sm] = 1.0 / np.sum(sm)
            sw = np.sqrt(w_tr)
            y_tr = (tr[tcol] - 1.0).values
            best_a0, best_loss, best_c = None, 1e30, None
            for A0 in A0_GRID:
                X_tr = tr[[acol, f"{cprefix}{A0}"]].values
                c, _, _, _ = np.linalg.lstsq(X_tr * sw[:, None], y_tr * sw, rcond=None)
                loss = float(np.sum(w_tr * (y_tr - X_tr @ c) ** 2))
                if loss < best_loss:
                    best_loss, best_a0, best_c = loss, A0, c
            p_te = 1.0 + te[[acol, f"{cprefix}{best_a0}"]].values @ best_c
            preds[te_m] = p_te

            y_te = te[tcol].values
            r_s = float(np.corrcoef(y_te, p_te)[0, 1])
            # Within-country sensitivity R^2 (after removing single country-mean offset)
            p_dm = p_te - p_te.mean()
            y_dm = y_te - y_te.mean()
            r2_sens = 1.0 - float(np.sum((y_dm - p_dm) ** 2) / np.sum(y_dm ** 2))
            within_stats.append((yk, tcol, test_sys, r_s, r2_sens, float(np.sqrt(np.mean((y_te - p_te) ** 2)))))
            col, lbl = sys_colors[test_sys]
            ax.scatter(p_te, y_te, s=8, alpha=0.25, color=col, label=f"{lbl} ($r={r_s:.2f}$)", rasterized=True)

        y_all = sub_y[tcol].values
        r2_all = 1.0 - np.sum((y_all - preds) ** 2) / np.sum((y_all - y_all.mean()) ** 2)
        rmse_all = np.sqrt(np.mean((y_all - preds) ** 2))
        sacc = np.mean((y_all > 1.0) == (preds > 1.0))
        lo = min(preds.min(), y_all.min()) - 0.03
        hi = max(preds.max(), y_all.max()) + 0.03
        ax.plot([lo, hi], [lo, hi], "k--", lw=1.2)
        ax.axvline(1.0, color="gray", ls=":", lw=0.9)
        ax.axhline(1.0, color="gray", ls=":", lw=0.9)
        ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
        ax.set_xlabel("Out-of-sample predicted $\\hat{\\beta}$")
        ax.set_ylabel("Observed $\\hat{\\beta}$")
        ax.set_title(f"{title}\n$R^2={r2_all:.2f}$, RMSE$={rmse_all:.3f}$, Sign$={sacc*100:.1f}\\%$", fontweight="bold")
        ax.legend(loc="upper left", frameon=True, markerscale=2.0)
        ax.grid(alpha=0.25)

    fig.savefig(f"{FIG}/fig4_cross_system_prediction.png", bbox_inches="tight")
    plt.close(fig)
    print("Saved fig4_cross_system_prediction.png")
    print("\nWithin-country sensitivity R^2 (demeaned LOCO):")
    for w in within_stats:
        print(f"  {w[0]:22s} {w[1]:15s} {w[2]:10s}: r={w[3]:.3f}, R2_within={w[4]:+.3f}, RMSE={w[5]:.3f}")


if __name__ == "__main__":
    df = load_all()
    fig1_boundary_phase_maps(df)
    fig2_jensen_and_inverted_u(df)
    fig3_sectoral_and_estimators(df)
    fig4_cross_system_prediction()

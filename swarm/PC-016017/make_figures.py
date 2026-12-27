#!/usr/bin/env python3
"""
Generate publication-grade summary figures for PC-016017 (ARISE-SAI-1.5 vs SSP2-4.5
across CESM2-WACCM6 [n=10] and UKESM1-0-LL [n=5], 2050-2069).
"""
import argparse
import json
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))


def plot_vpd_decomp(summary, out_path):
    """Fig 1: Exact Shapley decomposition of DRY3 delta VPD (T vs q) across Basin & 4 subregions."""
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6), sharey=True)
    regs = ["Basin", "NW", "NE", "SW", "SE"]
    x = np.arange(len(regs))
    w = 0.28

    for ax, mod, title in zip(axes, ["cesm2", "ukesm1"],
                              ["CESM2-WACCM6 (n=10 pairs, 2050–2069)", "UKESM1-0-LL (n=5 pairs, 2050–2069)"]):
        d = summary["models"][mod]["regional"]
        dT = [d[r]["vpd_decomp"]["DRY3"]["dVPD_T"] for r in regs]
        dq = [d[r]["vpd_decomp"]["DRY3"]["dVPD_q"] for r in regs]
        dv = [d[r]["vpd_decomp"]["DRY3"]["dVPD_tqp"] for r in regs]
        dT_se = [d[r]["vpd_decomp"]["DRY3"]["dVPD_T_se"] for r in regs]
        dq_se = [d[r]["vpd_decomp"]["DRY3"]["dVPD_q_se"] for r in regs]

        ax.bar(x - w, dT, width=w, color="#2b6cb0", label=r"$\Delta\mathrm{VPD}_T$ (cooling demand)")
        ax.bar(x, dq, width=w, color="#c05621", label=r"$\Delta\mathrm{VPD}_q$ (humidity shift)")
        ax.bar(x + w, dv, width=w, color="#1a202c", label=r"Net $\Delta\mathrm{VPD}$")
        ax.errorbar(x - w, dT, yerr=[1.96 * s for s in dT_se], fmt="none", ecolor="black", capsize=3, lw=1)
        ax.errorbar(x, dq, yerr=[1.96 * s for s in dq_se], fmt="none", ecolor="black", capsize=3, lw=1)
        ax.axhline(0, color="#4a5568", lw=0.9)
        ax.set_xticks(x)
        ax.set_xticklabels(regs, fontsize=10)
        ax.set_title(title, fontsize=11, fontweight="bold")
        ax.grid(axis="y", alpha=0.3, ls="--")
        ax.set_ylabel(r"DRY3 $\Delta\mathrm{VPD}$ (kPa)  [SAI $-$ SSP2-4.5]", fontsize=10)
        if mod == "cesm2":
            ax.legend(frameon=True, fontsize=8.5, loc="lower left")

    fig.suptitle("Exact Thermodynamic Decomposition of Amazon Dry-Season VPD Change Under ARISE-SAI-1.5",
                 fontsize=12.5, fontweight="bold", y=1.01)
    fig.tight_layout()
    fig.savefig(out_path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def plot_spatial_maps(data_dir, out_path):
    """Fig 2: Spatial maps (SAI - SSP2-4.5) of dP_DRY3, dVPD_DRY3, dSM_root_DRY3, and ecosystem response."""
    fig, axes = plt.subplots(2, 4, figsize=(16, 7.6), sharex=False, sharey=False)
    specs = [
        ("P_DRY3_diff", "P_DRY3_sig", r"DRY3 $\Delta P$ (mm/mo)", "BrBG", 40),
        ("VPD_DRY3_diff", "VPD_DRY3_sig", r"DRY3 $\Delta\mathrm{VPD}$ (kPa)", "PuOr_r", 0.45),
        ("sm_root_DRY3_diff", "sm_root_DRY3_sig", r"DRY3 $\Delta$SM$_{\rm root}$", "BrBG", None),
        ("extra", "extra_sig", "Fire / TreeFrac", "RdBu_r", None),
    ]
    for row, (mod, mlabel) in enumerate([("cesm2", "CESM2-WACCM6"), ("ukesm1", "UKESM1-0-LL")]):
        z = np.load(os.path.join(data_dir, f"{mod}_maps_2050_2069.npz"))
        lat, lon, lf = z["lat"], z["lon"], z["land_frac"]
        ocean = lf < 0.5
        for col, (key, skey, title, cmap, vlim) in enumerate(specs):
            ax = axes[row, col]
            if key == "extra":
                if mod == "cesm2":
                    arr = z["fire_area_DRY3_diff"] * 100.0  # %/mo
                    sig = z["fire_area_DRY3_sig"]
                    tstr = r"DRY3 $\Delta$Burned Area (%/mo)"
                    cm = "RdBu_r"
                else:
                    arr = z["treeFrac_ANN_diff"]  # %
                    sig = z["treeFrac_ANN_sig"]
                    tstr = r"ANN $\Delta$Tree Fraction (%)"
                    cm = "BrBG"
            else:
                arr = z[key].copy()
                sig = z[skey]
                tstr = f"{title}" + (" (mm TWS)" if (mod == "cesm2" and key == "sm_root_DRY3_diff") else (" (kg/m²)" if key == "sm_root_DRY3_diff" else ""))
                cm = cmap
            arr = np.where(ocean, np.nan, arr)
            if vlim is None:
                sub = arr[(lat[:, None] >= -15) & (lat[:, None] <= 5) & (lon[None, :] >= -78) & (lon[None, :] <= -48)]
                v = float(np.nanpercentile(np.abs(sub), 96)) if np.any(np.isfinite(sub)) else 1.0
                v = max(v, 1e-6)
            else:
                v = vlim
            im = ax.pcolormesh(lon, lat, arr, cmap=cm, vmin=-v, vmax=v, shading="auto")
            # Hatch/stipple FDR < 0.05 cells
            yy, xx = np.where(sig & (~ocean))
            ax.scatter(lon[xx], lat[yy], s=4, c="k", marker=".", alpha=0.55, linewidths=0)
            ax.add_patch(Rectangle((-78, -15), 30, 20, fill=False, ec="k", lw=1.1, ls="--"))
            ax.plot([-78, -48], [-5, -5], "k:", lw=0.8)
            ax.plot([-63, -63], [-15, 5], "k:", lw=0.8)
            ax.set_xlim(-83, -42)
            ax.set_ylim(-20, 10)
            ax.set_title(f"{mlabel}: {tstr}", fontsize=9.5, fontweight="bold")
            fig.colorbar(im, ax=ax, shrink=0.82, pad=0.02)
            if col == 0:
                ax.set_ylabel("Latitude (°N)", fontsize=9)
            if row == 1:
                ax.set_xlabel("Longitude (°E)", fontsize=9)

    fig.suptitle("Spatial Patterns of ARISE-SAI-1.5 − SSP2-4.5 (2050–2069); dots = FDR q < 0.05 inside Basin box",
                 fontsize=12.5, fontweight="bold", y=1.01)
    fig.tight_layout()
    fig.savefig(out_path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def plot_mcwd_comparison(summary, out_path):
    """Fig 3: Comparing MCWD_100 (rainfall-only) vs MCWD_ET (actual ET) vs MCWD_PET (VPD+energy demand)."""
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.5), sharey=True)
    regs = ["Basin", "NW", "NE", "SW", "SE"]
    x = np.arange(len(regs))
    w = 0.26
    for ax, mod, title in zip(axes, ["cesm2", "ukesm1"], ["CESM2-WACCM6 (n=10)", "UKESM1-0-LL (n=5)"]):
        d = summary["models"][mod]["regional"]
        for i, (key, lbl, col) in enumerate([
            ("MCWD_100", r"$\mathrm{MCWD}_{100}$ (const E=100)", "#718096"),
            ("MCWD_ET", r"$\mathrm{MCWD}_{ET}$ (P − actual ET)", "#319795"),
            ("MCWD_PET", r"$\mathrm{MCWD}_{PET}$ (P − Penman-Monteith)", "#2b6cb0"),
        ]):
            vals = [d[r]["indices"][key]["diff_mean"] for r in regs]
            ses = [1.96 * d[r]["indices"][key]["diff_se"] for r in regs]
            ax.bar(x + (i - 1) * w, vals, width=w, color=col, label=lbl)
            ax.errorbar(x + (i - 1) * w, vals, yerr=ses, fmt="none", ecolor="k", capsize=2.5, lw=0.9)
        ax.axhline(0, color="#1a202c", lw=0.9)
        ax.set_xticks(x)
        ax.set_xticklabels(regs)
        ax.set_title(title, fontsize=11, fontweight="bold")
        ax.set_ylabel(r"$\Delta\mathrm{MCWD}$ (mm; + = wetter/less deficit)", fontsize=9.5)
        ax.grid(axis="y", alpha=0.3, ls="--")
        if mod == "cesm2":
            ax.legend(fontsize=8.2, frameon=True)
    fig.suptitle("Why Water-Deficit Metric Choice Changes the Sign/Magnitude of SAI Relief (2050–2069)",
                 fontsize=12, fontweight="bold", y=1.01)
    fig.tight_layout()
    fig.savefig(out_path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def plot_coupled_ablation(coupled, out_path):
    """Fig 4: M0->M4 factorial ablation + deforestation-cascade curve D_c."""
    fig, axes = plt.subplots(2, 2, figsize=(12, 8.2))
    modes = ["M0", "M1", "M2", "M3", "M4", "M4_noVPD"]
    labels = ["M0\nVPD\nonly", "M1\nP+VPD\nonly", "M2\n+Rec", "M3\n+Fire", "M4\nFull", "M4\nnoVPD"]
    x = np.arange(len(modes))
    w = 0.36

    for col, (mod, mtitle) in enumerate([("cesm2", "CESM2-WACCM6"), ("ukesm1", "UKESM1-0-LL")]):
        ax = axes[0, col]
        d0 = [coupled[mod]["ablations"]["def0"][m]["dT_intact"] for m in modes]
        d20 = [coupled[mod]["ablations"]["def20"][m]["dT_intact"] for m in modes]
        ax.bar(x - w / 2, d0, width=w, color="#2c7a7b", label="0% extra defor.")
        ax.bar(x + w / 2, d20, width=w, color="#dd6b20", label="20% extra arc defor.")
        ax.axhline(0, color="k", lw=0.9)
        ax.set_xticks(x)
        ax.set_xticklabels(labels, fontsize=8.5)
        ax.set_ylabel(r"Intact-forest $\Delta T$ (SAI $-$ SSP2-4.5)", fontsize=9.5)
        ax.set_title(f"{mtitle}: Factorial Ablation (250-yr eq.)", fontsize=10.5, fontweight="bold")
        ax.grid(axis="y", alpha=0.3, ls="--")
        ax.legend(fontsize=8.5)

        ax2 = axes[1, col]
        dc = coupled[mod]["deforestation_curve"]
        g = np.array(dc["ssp245"]["grid"]) * 100.0
        ax2.plot(g, np.array(dc["ssp245"]["intact_loss"]) * 100.0, "o-", color="#c53030", lw=2, label="SSP2-4.5 (D=0)")
        ax2.plot(g, np.array(dc["arise_sai"]["intact_loss"]) * 100.0, "s-", color="#2b6cb0", lw=2, label="ARISE-SAI-1.5 (D=0)")
        ax2.plot(g, np.array(dc["ssp245_D1500"]["intact_loss"]) * 100.0, "o--", color="#c53030", lw=1.2, alpha=0.65, label="SSP2-4.5 (D=1500)")
        ax2.plot(g, np.array(dc["arise_sai_D1500"]["intact_loss"]) * 100.0, "s--", color="#2b6cb0", lw=1.2, alpha=0.65, label="SAI (D=1500)")
        ax2.axhline(25, color="#718096", ls=":", lw=1, label="25% intact collapse ref.")
        ax2.set_xlabel("Additional arc-of-deforestation (% basin land)", fontsize=9.5)
        ax2.set_ylabel("Remaining intact forest collapsed (%)", fontsize=9.5)
        ax2.set_title(f"{mtitle}: Deforestation Cascade Curve (M4 Full)", fontsize=10.5, fontweight="bold")
        ax2.grid(alpha=0.3, ls="--")
        if mod == "cesm2":
            ax2.legend(fontsize=7.6, loc="center", frameon=True, bbox_to_anchor=(0.55, 0.42))
        else:
            ax2.set_ylim(-2, 48)
            ax2.legend(fontsize=7.3, loc="center right", frameon=True, bbox_to_anchor=(0.98, 0.25))

    fig.suptitle("2D Coupled Amazon Forest–Moisture-Recycling–Fire Model Forced by ARISE-SAI-1.5 vs SSP2-4.5",
                 fontsize=12.5, fontweight="bold", y=1.01)
    fig.tight_layout()
    fig.savefig(out_path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def plot_phase_diagram(summary, coupled, out_path):
    """Fig 5: Exact (P_fold_for, P_Maxwell, P_fold_sav) vs V/V0 phase space with CESM2 & UKESM1 subregions."""
    if SCRIPT_DIR not in sys.path:
        sys.path.insert(0, SCRIPT_DIR)
    import coupled_stability_model as csm
    vs = np.linspace(0.65, 1.25, 25)
    pf, pm, ps = [], [], []
    for v in vs:
        b = csm.compute_bifurcation_points(csm.DEFAULT_PARAMS, float(v))
        pf.append(b["P_forest_fold_mm_yr"])
        pm.append(b["P_maxwell_mm_yr"])
        ps.append(b["P_savanna_fold_mm_yr"])
    pf, pm, ps = np.array(pf), np.array(pm), np.array(ps)

    fig, ax = plt.subplots(figsize=(8.6, 5.4))
    ax.fill_between(vs, 500, pf, color="#fed7d7", alpha=0.55, label="Savanna-only regime")
    ax.fill_between(vs, pf, ps, color="#fefcbf", alpha=0.45, label="Bistable (fire-trap) regime")
    ax.fill_between(vs, ps, 3300, color="#c6f6d5", alpha=0.45, label="Rainforest-only regime")
    ax.plot(vs, pf, "r-", lw=2, label=r"$P_{\rm fold}^{\rm forest}$")
    ax.plot(vs, pm, "k--", lw=1.8, label=r"$P_{\rm Maxwell}$ (front stall)")
    ax.plot(vs, ps, "g-", lw=2, label=r"$P_{\rm fold}^{\rm savanna}$")

    # Plot subregion shifts from SSP2-4.5 (V/V0=1, MAP_ssp) -> ARISE-SAI-1.5 (V_sai/V_ssp, MAP_sai)
    cols = {"NW": "#2b6cb0", "NE": "#319795", "SW": "#d69e2e", "SE": "#c53030"}
    markers = {"cesm2": "o", "ukesm1": "s"}
    for mod in ["cesm2", "ukesm1"]:
        d = summary["models"][mod]["regional"]
        for rn in ["NW", "NE", "SW", "SE"]:
            p0 = d[rn]["vars"]["ANN"]["P"]["ssp_mean"] * 12.0
            p1 = d[rn]["vars"]["ANN"]["P"]["sai_mean"] * 12.0
            v0 = d[rn]["vars"]["DRY3"]["VPD"]["ssp_mean"]
            v1 = d[rn]["vars"]["DRY3"]["VPD"]["sai_mean"]
            vr = v1 / max(v0, 1e-6)
            ax.annotate("", xy=(vr, p1), xytext=(1.0, p0),
                        arrowprops=dict(arrowstyle="->", color=cols[rn], lw=1.8, ls="-" if mod == "cesm2" else "--"))
            ax.scatter([1.0], [p0], marker=markers[mod], s=55, fc="white", ec=cols[rn], zorder=5, lw=1.4)
            ax.scatter([vr], [p1], marker=markers[mod], s=55, fc=cols[rn], ec="k", zorder=6, lw=0.6,
                       label=f"{mod.upper()} {rn}")

    ax.set_xlim(0.66, 1.22)
    ax.set_ylim(900, 3250)
    ax.set_xlabel(r"Relative DRY3 VPD  ($V_{\rm SAI} / V_{\rm SSP2\text{-}4.5}$)", fontsize=10.5)
    ax.set_ylabel("Mean Annual Precipitation (mm/yr)", fontsize=10.5)
    ax.set_title("Subregional SAI Trajectories on the Calibrated Forest–Savanna Stability Phase Diagram",
                 fontsize=11.5, fontweight="bold")
    ax.legend(ncol=4, fontsize=7.6, loc="upper center", bbox_to_anchor=(0.5, -0.14), frameon=True)
    ax.grid(alpha=0.25, ls="--")
    fig.tight_layout()
    fig.savefig(out_path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def plot_robustness_audit(coupled, out_path):
    """Fig 6: Resolution, grid-phase, and dense deforestation sign-robustness audit (CESM2 vs UKESM1)."""
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.7))

    # Panel A: Grid resolution convergence (D=0: def0, def20, def35)
    ax = axes[0]
    grids = [2.5, 1.25, 0.625]
    x = np.arange(len(grids))
    styles = [
        ("cesm2", "D0_def0", "CESM2 def0", "#c53030", "o-", 2.0),
        ("cesm2", "D0_def20", "CESM2 def20", "#dd6b20", "s--", 2.0),
        ("cesm2", "D0_def35", "CESM2 def35", "#975a16", "^:", 1.8),
        ("ukesm1", "D0_def0", "UKESM1 def0", "#2b6cb0", "o-", 2.0),
        ("ukesm1", "D0_def20", "UKESM1 def20", "#319795", "s--", 2.0),
        ("ukesm1", "D0_def35", "UKESM1 def35", "#2f855a", "^:", 1.8),
    ]
    for mod, ckey, lbl, col, fmt, lw in styles:
        rows = coupled[mod]["convergence"]["grid_by_case"][ckey]
        ys = [r["dT"] for r in rows]
        ax.plot(x, ys, fmt, color=col, lw=lw, ms=6.5, label=lbl)
    ax.axhline(0, color="k", lw=1.0)
    ax.set_xticks(x)
    ax.set_xticklabels(["2.5°\n(~93 land)", "1.25°\n(~369 land)", "0.625°\n(~1475 land)"], fontsize=9)
    ax.set_ylabel(r"Intact-forest $\Delta T$ (SAI $-$ SSP2-4.5, M4, $D=0$)", fontsize=9.5)
    ax.set_title("(a) Grid-Resolution Convergence (def0, def20, def35)", fontsize=10.5, fontweight="bold")
    ax.grid(alpha=0.3, ls="--")
    ax.legend(ncol=2, fontsize=8.0, loc="center right", frameon=True)

    # Panel B: Dense deforestation sweep (0..35%) + 4 half-cell grid-phase shifts at def0/def20
    ax2 = axes[1]
    for mod, lbl, col, mk in [("cesm2", "CESM2 (0–35% defor.)", "#c53030", "o"),
                              ("ukesm1", "UKESM1 (0–35% defor.)", "#2b6cb0", "s")]:
        drows = coupled[mod]["robustness_audit"]["dense_deforestation_125"]
        xs = [r["deforest_frac"] * 100.0 for r in drows]
        ys = [r["dT"] for r in drows]
        ax2.plot(xs, ys, f"{mk}-", color=col, lw=2.0, ms=6.0, label=lbl)
        # Overlay the 4 half-cell grid-phase shifts at 0% and 20%
        ph = coupled[mod]["robustness_audit"]["grid_phase_shifts_125"]
        for xp, ptag in [(0.0, "def0"), (20.0, "def20")]:
            py = [r["dT"] for r in ph[ptag]]
            ax2.scatter([xp] * len(py), py, marker="x", s=45, color=col, alpha=0.85, zorder=6,
                        label=(f"{mod.upper()} 4 half-cell phases" if ptag == "def0" else None))
    ax2.axhline(0, color="k", lw=1.0)
    ax2.set_xlabel("Additional arc-of-deforestation (% basin land, 1.25°)", fontsize=9.5)
    ax2.set_ylabel(r"Intact-forest $\Delta T$ (SAI $-$ SSP2-4.5, M4, $D=0$)", fontsize=9.5)
    ax2.set_title("(b) Deforestation Sweep (0–35%) & Half-Cell Phase Shifts", fontsize=10.5, fontweight="bold")
    ax2.grid(alpha=0.3, ls="--")
    ax2.legend(fontsize=8.0, loc="center right", frameon=True)

    fig.suptitle("Sign-Robustness Audit of 2D Coupled Model: No Robust Sign in CESM2 vs Robust Gain in UKESM1",
                 fontsize=12.0, fontweight="bold", y=1.02)
    fig.tight_layout()
    fig.savefig(out_path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--data-dir", default=os.path.join(SCRIPT_DIR, "data"))
    p.add_argument("--fig-dir", default=os.path.join(SCRIPT_DIR, "figures"))
    args = p.parse_args()
    data_dir = args.data_dir
    fig_dir = args.fig_dir
    os.makedirs(fig_dir, exist_ok=True)
    summary = json.load(open(os.path.join(data_dir, "esm_aridity_summary.json")))
    coupled = json.load(open(os.path.join(data_dir, "coupled_stability_results.json")))
    plot_vpd_decomp(summary, os.path.join(fig_dir, "fig1_vpd_shapley_decomp.png"))
    plot_spatial_maps(data_dir, os.path.join(fig_dir, "fig2_spatial_maps.png"))
    plot_mcwd_comparison(summary, os.path.join(fig_dir, "fig3_mcwd_comparison.png"))
    plot_coupled_ablation(coupled, os.path.join(fig_dir, "fig4_coupled_ablation_dc.png"))
    plot_phase_diagram(summary, coupled, os.path.join(fig_dir, "fig5_maxwell_phase_diagram.png"))
    plot_robustness_audit(coupled, os.path.join(fig_dir, "fig6_cesm2_robustness_audit.png"))
    print("[saved] 6 figures in", fig_dir)


if __name__ == "__main__":
    main()

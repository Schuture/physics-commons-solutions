#!/usr/bin/env python3
"""Generate publication-quality diagnostic figures for PC-001262."""
import csv
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def load_csv(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def main():
    d = os.path.dirname(os.path.abspath(__file__))
    fig_dir = os.path.join(d, "figures")
    os.makedirs(fig_dir, exist_ok=True)

    with open(os.path.join(d, "trajectories_baseline.json")) as f:
        traj = json.load(f)
    with open(os.path.join(d, "results_summary.json")) as f:
        res = json.load(f)

    # Figure 1: Matched baseline time series across regimes
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.6), sharex=True)
    sol = traj["solid_control"]
    t_s = np.array(sol["t_gyr"])
    specs = [
        ("solid_control",     "Solid control (no BMO)",       "#111111", "-",  2.2),
        ("M1_tbl_Drad1",      "M1 TBL (D_rad=1)",             "#1f77b4", "-",  1.8),
        ("M1_tbl_Drad0p05",   "M1 TBL (D_rad=0.05)",          "#1f77b4", "--", 1.8),
        ("M2a_f3_Drad1",      "M2a PC (f_pc=3, D_rad=1)",     "#2ca02c", "-",  1.8),
        ("M2a_f4_Drad1",      "M2a PC (f_pc=4, D_rad=1)",     "#d62728", "-",  1.8),
        ("M2a_f4_pile",       "M2a PC (f_pc=4 + FeO piles)",  "#ff7f0e", "-.", 1.8),
        ("M3_strat_Drad1",    "M3 stratified BMO",            "#9467bd", ":",  2.0),
    ]
    for key, label, col, ls, lw in specs:
        tr = traj[key]
        t = np.array(tr["t_gyr"])
        axes[0, 0].plot(t, np.array(tr["Q_cmb"]) / 1e12, color=col, ls=ls, lw=lw, label=label)
        axes[0, 1].plot(t, np.array(tr["T_cmb"]), color=col, ls=ls, lw=lw)
        if key != "solid_control":
            axes[1, 0].plot(t, np.array(tr["h_b"]) / 1e3, color=col, ls=ls, lw=lw)
        axes[1, 1].plot(t, np.array(tr["E_Phi"]) / 1e6, color=col, ls=ls, lw=lw)

    axes[0, 0].axhline(0.0, color="gray", lw=0.8, ls=":")
    axes[0, 0].set_ylabel("Q_CMB (TW)")
    axes[0, 0].set_title("(a) Core-Mantle Boundary Heat Flow")
    axes[0, 0].set_ylim(-15, 85)
    axes[0, 0].legend(fontsize=7.2, loc="upper right", frameon=True)

    axes[0, 1].set_ylabel("T_CMB (K)")
    axes[0, 1].set_title("(b) Core-Mantle Boundary Temperature")

    axes[1, 0].set_ylabel("h_BMO (km)")
    axes[1, 0].set_xlabel("Time since 4.5 Ga (Gyr)")
    axes[1, 0].set_title("(c) BMO Thickness")

    axes[1, 1].axhline(0.0, color="gray", lw=0.8, ls=":")
    axes[1, 1].set_ylabel("E_Phi,c (MW/K)")
    axes[1, 1].set_xlabel("Time since 4.5 Ga (Gyr)")
    axes[1, 1].set_title("(d) Core Dynamo Dissipation Entropy (k_c=70 W/m/K)")

    for ax in axes.flat:
        ax.grid(alpha=0.25)
    plt.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig1_matched_trajectories.png"), dpi=160)
    plt.close(fig)

    # Figure 2: 2D phase diagrams (f_pc, h_b0) and (h_b0, D_rad)
    map_fh = load_csv(os.path.join(d, "phase_map_fpc_hb0.csv"))
    map_dr = load_csv(os.path.join(d, "phase_map_hb0_drad.csv"))
    fig = plt.figure(figsize=(14.2, 4.4))
    gs = fig.add_gridspec(1, 5, width_ratios=[1.0, 1.0, 0.045, 0.16, 1.0], wspace=0.18)
    ax0 = fig.add_subplot(gs[0, 0])
    ax1 = fig.add_subplot(gs[0, 1], sharey=ax0)
    cax1 = fig.add_subplot(gs[0, 2])
    ax_sp = fig.add_subplot(gs[0, 3]); ax_sp.axis("off")
    ax2 = fig.add_subplot(gs[0, 4])
    axes = [ax0, ax1, ax2]

    def plot_grid(ax, rows, xkey, ykey, zkey, title, xlabel, ylabel, logy=False, vmin=0.0, vmax=2.0, logx=False):
        xs = sorted({float(r[xkey]) for r in rows})
        ys = sorted({float(r[ykey]) for r in rows})
        Z = np.full((len(ys), len(xs)), np.nan)
        for r in rows:
            ix = xs.index(float(r[xkey]))
            iy = ys.index(float(r[ykey]))
            val = float(r[zkey]) if r[zkey] not in ("", "None", "nan") else np.nan
            Z[iy, ix] = val
        im = ax.pcolormesh(xs, ys, Z, shading="nearest", cmap="RdBu_r", vmin=vmin, vmax=vmax)
        try:
            cs = ax.contour(xs, ys, Z, levels=[1.0], colors="k", linewidths=1.8)
            ax.clabel(cs, fmt="R=1", fontsize=8)
        except Exception:
            pass
        if logx:
            ax.set_xscale("log")
        if logy:
            ax.set_yscale("log")
        ax.set_title(title, fontsize=10)
        ax.set_xlabel(xlabel)
        if ylabel:
            ax.set_ylabel(ylabel)
        return im

    sub_d1 = [r for r in map_fh if float(r["D_rad"]) == 1.0]
    sub_d05 = [r for r in map_fh if float(r["D_rad"]) == 0.05]
    sub_dr_m2 = [r for r in map_dr if r["regime"] == "M2a_pc"]

    plot_grid(axes[0], sub_d1, "f_pc_total", "h_b_0_km", "R_life_mean",
              "(a) M2a <R>_life (D_rad = 1.0)", "Phase-change factor f_pc", "Initial BMO thickness h_b,0 (km)")
    im1 = plot_grid(axes[1], sub_d05, "f_pc_total", "h_b_0_km", "R_life_mean",
                    "(b) M2a <R>_life (D_rad = 0.05)", "Phase-change factor f_pc", "")
    plt.setp(axes[1].get_yticklabels(), visible=False)
    im2 = plot_grid(axes[2], sub_dr_m2, "D_rad", "h_b_0_km", "min_Qcmb_life_TW",
                    "(c) M2a min Q_CMB (TW), f_pc=3", "HPE partition coeff D_rad", "Initial BMO thickness h_b,0 (km)",
                    logx=True, vmin=-20.0, vmax=20.0)
    fig.colorbar(im1, cax=cax1, label="<Q_CMB,BMO> / <Q_CMB,solid>")
    fig.colorbar(im2, ax=axes[2], label="Min Q_CMB (TW)", fraction=0.05, pad=0.04)
    fig.subplots_adjust(left=0.06, right=0.94, top=0.88, bottom=0.14)
    fig.savefig(os.path.join(fig_dir, "fig2_phase_diagrams.png"), dpi=160)
    plt.close(fig)

    # Figure 3: Ensemble distributions of R_0 and R_life_mean + Spearman drivers
    fig, axes = plt.subplots(1, 2, figsize=(10.6, 4.3))
    for reg, lab, col in [("M1_tbl", "M1 TBL (f_pc=1)", "#1f77b4"),
                          ("M2a_pc", "M2a Phase-change (f_pc∈[1.5,5])", "#2ca02c"),
                          ("M3_strat", "M3 Stratified/conductive", "#9467bd")]:
        rows = load_csv(os.path.join(d, f"ensemble_{reg}.csv"))
        rl = np.array([float(r["R_life_mean"]) for r in rows if r["R_life_mean"] not in ("", "nan", "None")])
        rl = rl[(rl > -1.0) & (rl < 4.0)]
        axes[0].hist(rl, bins=40, density=True, alpha=0.45, color=col, label=lab, edgecolor=col, lw=0.8)
    axes[0].axvline(1.0, color="k", ls="--", lw=1.6, label="R = 1 (neutral)")
    axes[0].set_xlabel("Lifetime-mean R_life = <Q_CMB,BMO> / <Q_CMB,solid>")
    axes[0].set_ylabel("Density")
    axes[0].set_title("(a) Early-Earth Ensemble Distribution (N=4000 each)")
    axes[0].legend(fontsize=8)
    axes[0].grid(alpha=0.25)

    sp = res["ensemble_summary"]["M2a_pc"]["spearman_R_life"]
    items = sorted(sp.items(), key=lambda kv: abs(kv[1]["rho"]))
    names = [k for k, _ in items]
    rhos = [v["rho"] for _, v in items]
    cols = ["#2ca02c" if x > 0 else "#d62728" for x in rhos]
    axes[1].barh(names, rhos, color=cols, alpha=0.85)
    axes[1].axvline(0.0, color="k", lw=0.9)
    axes[1].set_xlabel("Spearman ρ with R_life_mean (M2a_pc, N=4000)")
    axes[1].set_title("(b) Dominant Controls on Core-Cooling Ratio")
    axes[1].grid(alpha=0.25, axis="x")
    plt.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig3_ensemble_and_drivers.png"), dpi=160)
    plt.close(fig)
    print("Saved PC-001262 figures to", fig_dir)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Generate publication-quality diagnostic figures for PC-001262."""
import csv
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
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
    with open(os.path.join(d, "extra_checks.json")) as f:
        ext = json.load(f)

    # Figure 1: Matched baseline time series across regimes
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.6), sharex=True)
    specs = [
        ("solid_control",     "Solid control (no BMO)",          "#111111", "-",  2.2),
        ("M1_tbl_Drad1",      "M1 TBL (D_rad=1)",                "#1f77b4", "-",  1.8),
        ("M1_tbl_Drad0p05",   "M1 TBL (D_rad=0.05)",             "#1f77b4", "--", 1.8),
        ("M2a_f3_Drad1",      "M2a PC (f_pc=3, D_rad=1)",        "#2ca02c", "-",  1.8),
        ("M2a_f4_Drad1",      "M2a PC (f_pc=4, D_rad=1)",        "#d62728", "-",  1.8),
        ("M2a_f4_pile",       "M2a PC (f_pc=4 + FeO piles)",     "#ff7f0e", "-.", 1.8),
        ("M3_strat_Drad1",    "M3 stratified PDE (k_b=8)",       "#9467bd", "-",  1.9),
        ("M3_strat_h0p2",     "M3 partial strat PDE (f_st=0.2)", "#9467bd", ":",  1.8),
    ]
    for key, label, col, ls, lw in specs:
        if key not in traj:
            continue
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
    axes[0, 0].set_ylim(-10, 82)
    axes[0, 0].legend(fontsize=7.0, loc="upper right", frameon=True)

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

    # Figure 3: Ensemble distributions of R_life_mean + Spearman drivers (M2a_pc)
    fig, axes = plt.subplots(1, 2, figsize=(10.8, 4.4))
    for reg, lab, col in [("M1_tbl", "M1 TBL (f_pc=1)", "#1f77b4"),
                          ("M2a_pc", "M2a Phase-change (f_pc∈[1.5,5])", "#2ca02c"),
                          ("M3_strat", "M3 Stratified PDE (k_b∈[4,16])", "#9467bd")]:
        rows = load_csv(os.path.join(d, f"ensemble_{reg}.csv"))
        rl = np.array([float(r["R_life_mean"]) for r in rows if r["R_life_mean"] not in ("", "nan", "None")])
        rl = rl[(rl > -0.5) & (rl < 3.0)]
        axes[0].hist(rl, bins=45, density=True, alpha=0.45, color=col, label=lab, edgecolor=col, lw=0.8)
    axes[0].axvline(0.0, color="gray", ls=":", lw=1.2, label="R = 0 (basal heating)")
    axes[0].axvline(1.0, color="k", ls="--", lw=1.6, label="R = 1 (neutral)")
    axes[0].set_xlim(-0.25, 2.8)
    axes[0].set_xlabel("Lifetime-mean R_life = <Q_CMB,BMO> / <Q_CMB,solid>")
    axes[0].set_ylabel("Density")
    axes[0].set_title("(a) Early-Earth Ensemble Distribution (N=4000 each)")
    axes[0].legend(fontsize=7.6)
    axes[0].grid(alpha=0.25)

    sp = res["ensemble_summary"]["M2a_pc"]["spearman_R_life"]
    items = sorted(sp.items(), key=lambda kv: abs(kv[1]["rho"]))
    names = [k for k, _ in items]
    rhos = [v["rho"] for _, v in items]
    cols = ["#2ca02c" if x > 0 else "#d62728" for x in rhos]
    axes[1].barh(names, rhos, color=cols, alpha=0.85)
    axes[1].axvline(0.0, color="k", lw=0.9)
    axes[1].set_xlabel("Spearman ρ with R_life_mean (M2a_pc, N=4000)")
    axes[1].set_title("(b) Dominant Controls in M2a_pc")
    axes[1].grid(alpha=0.25, axis="x")
    plt.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig3_ensemble_and_drivers.png"), dpi=160)
    plt.close(fig)

    # Figure 4: Dedicated 2x3 M3_strat time-dependent conduction PDE diagnostics
    fig, axes = plt.subplots(2, 3, figsize=(14.4, 8.2))
    m3s = ext["m3_strat_sensitivity"]
    m1_row = [r for r in res["baseline_table"] if r["case"] == "M1_tbl_Drad1"][0]

    # (a) Evolving radial T(r, t) profiles inside 600-km conductive BMO (k_b=8)
    ax = axes[0, 0]
    snaps = m3s["temp_profile_snapshots"]
    show_t = [0.0, 0.8, 1.5, 2.2, 2.8, 3.2]
    snap_cols = ["#111111", "#d62728", "#ff7f0e", "#9467bd", "#1f77b4", "#17becf"]
    liq_z, liq_T = [], []
    for sn in snaps:
        liq_z.append(sn["h_b_km"])
        liq_T.append(sn["T_liq_K"])
    for tg, col in zip(show_t, snap_cols):
        cand = [s for s in snaps if abs(s["t_gyr"] - tg) < 1e-6]
        if not cand:
            continue
        sn = cand[0]
        ls = "--" if tg == 0.0 else "-"
        lw = 1.6 if tg == 0.0 else 1.9
        lab = "t=0.0 Gyr (adiabat)" if tg == 0.0 else f"t={tg:.1f} Gyr (h={sn['h_b_km']:.0f} km)"
        ax.plot(sn["z_km"], sn["T_K"], color=col, ls=ls, lw=lw, label=lab)
        if tg > 0.0:
            ax.plot(sn["h_b_km"], sn["T_liq_K"], "o", color=col, ms=4.5)
    ax.plot(liq_z, liq_T, "k:", lw=1.3, label="Liquidus T_L(r_b, xi_b)")
    sn08 = [s for s in snaps if abs(s["t_gyr"] - 0.8) < 1e-6]
    if sn08:
        s08 = sn08[0]
        imax = int(np.argmax(s08["T_K"]))
        ax.annotate(f"+{s08['max_T_minus_Tcmb_K']:.0f} K bulge\n(Q_CMB < 0)",
                    xy=(s08["z_km"][imax], s08["T_K"][imax]),
                    xytext=(240, 5435), fontsize=7.2, color="#b2182b",
                    arrowprops=dict(arrowstyle="->", color="#b2182b", lw=1.0))
    ax.set_xlabel("Height above CMB, r - R_c (km)")
    ax.set_ylabel("Temperature T (K)")
    ax.set_title("(a) Evolving T(r, t) in Conductive BMO (k_b=8)")
    ax.set_xlim(0, 620)
    ax.set_ylim(4720, 5530)
    ax.legend(fontsize=6.6, loc="lower right", frameon=True, framealpha=0.92)
    ax.grid(alpha=0.25)

    # (b) Q_CMB(t) for k_b = 4, 8, 16, partial f_st=0.2 vs M1_tbl, solid control, and static cap ref
    ax = axes[0, 1]
    m3_specs = [
        ("solid_control",   "Solid control",            "#111111", "--", 1.8),
        ("M1_tbl_Drad1",    "M1 TBL (well-mixed)",      "#1f77b4", "-",  1.7),
        ("M3_strat_h0p2",   "M3 PDE (f_st=0.2, k_b=8)", "#17becf", "-.", 1.8),
        ("M3_strat_kb16",   "M3 PDE (k_b=16 W/m/K)",    "#e377c2", "-",  1.8),
        ("M3_strat_Drad1",  "M3 PDE (k_b=8 W/m/K)",     "#9467bd", "-",  2.0),
        ("M3_strat_kb4",    "M3 PDE (k_b=4 W/m/K)",     "#5e3c99", ":",  2.0),
    ]
    for key, lab, col, ls, lw in m3_specs:
        if key not in traj:
            continue
        tr = traj[key]
        ax.plot(np.array(tr["t_gyr"]), np.array(tr["Q_cmb"]) / 1e12, color=col, ls=ls, lw=lw, label=lab)
    st_ref = m3s["static_adiabatic_cap_ref"]
    ax.plot(st_ref["t_gyr"], st_ref["Q_cmb_TW"], color="#777777", ls=(0, (3, 2, 1, 2)), lw=1.4,
            label=f"Static adiabatic cap ref (R_same={st_ref['R_same']:.3f})")
    ax.axhline(0.0, color="gray", lw=0.8, ls=":")
    ax.set_xlim(0.0, 4.5)
    ax.set_ylim(-3.2, 36.5)
    ax.set_xlabel("Time since 4.5 Ga (Gyr)")
    ax.set_ylabel("Q_CMB (TW)")
    ax.set_title("(b) M3_strat Conduction PDE vs Static Cap")
    ax.legend(fontsize=6.4, loc="upper right", frameon=True, framealpha=0.92)
    ax.grid(alpha=0.25)

    # (c) 2D (k_b, h_b_0) Conductive-vs-Radiogenic Phase Map
    ax = axes[0, 2]
    pmap = m3s["kb_hb0_phase_map"]
    kbs = sorted({float(r["k_b"]) for r in pmap})
    hbs = sorted({float(r["h_b_0_km"]) for r in pmap})
    Z_rs = np.full((len(hbs), len(kbs)), np.nan)
    Z_mq = np.full((len(hbs), len(kbs)), np.nan)
    for r in pmap:
        ix = kbs.index(float(r["k_b"]))
        iy = hbs.index(float(r["h_b_0_km"]))
        Z_rs[iy, ix] = float(r["R_same"])
        Z_mq[iy, ix] = float(r["min_Qcmb_TW"])
    norm = TwoSlopeNorm(vmin=min(-0.04, float(np.nanmin(Z_rs))), vcenter=0.0, vmax=max(0.28, float(np.nanmax(Z_rs))))
    im = ax.pcolormesh(kbs, hbs, Z_rs, shading="nearest", cmap="RdBu_r", norm=norm)
    try:
        cs0 = ax.contour(kbs, hbs, Z_rs, levels=[0.0], colors="k", linewidths=1.8)
        ax.clabel(cs0, fmt="<R>=0", fontsize=7.5)
    except Exception:
        pass
    try:
        csq = ax.contour(kbs, hbs, Z_mq, levels=[0.0], colors="#222222", linestyles="--", linewidths=1.4)
        ax.clabel(csq, fmt="minQ=0", fontsize=7.2)
    except Exception:
        pass
    ax.set_xticks(kbs)
    ax.set_yticks(hbs)
    ax.set_xlabel("Melt thermal conductivity k_b (W/m/K)")
    ax.set_ylabel("Initial BMO thickness h_b,0 (km)")
    ax.set_title("(c) Conductive-vs-Radiogenic Map (<R_same>)")
    fig.colorbar(im, ax=ax, label="<R_same>_life", fraction=0.048, pad=0.03)

    # (d) Smooth bridge to M1_tbl via partial stratification h_strat / h_b
    ax = axes[1, 0]
    hs_sw = m3s["h_strat_frac_sweep"]
    ax.plot([r["h_strat_frac"] for r in hs_sw], [r["R_same"] for r in hs_sw],
            "o-", color="#9467bd", lw=2.0, label="R_same vs h_strat/h_b (k_b=8)")
    ax.plot([r["h_strat_frac"] for r in hs_sw], [r["R_life"] for r in hs_sw],
            "s--", color="#5e3c99", lw=1.6, label="R_traj vs h_strat/h_b (k_b=8)")
    ax.axhline(m1_row["R_same_mean"], color="#1f77b4", ls=":", lw=1.4, label=f"M1_tbl R_same ({m1_row['R_same_mean']:.3f})")
    ax.axhline(m1_row["R_life_mean"], color="#1f77b4", ls="--", lw=1.2, label=f"M1_tbl R_traj ({m1_row['R_life_mean']:.3f})")
    ax.set_xlabel("Stratified basal fraction h_strat / h_b")
    ax.set_ylabel("Lifetime-mean core heat-flow ratio")
    ax.set_title("(d) Partial Stratification Bridges M3 to M1")
    ax.set_ylim(0.0, 0.42)
    ax.legend(fontsize=6.9, loc="lower left", frameon=True)
    ax.grid(alpha=0.25)

    # (e) Laneuville (2018 Eq. 7) MLT compositional stability bridge vs dxi_strat
    ax = axes[1, 1]
    mlt_sw = [r for r in m3s["mlt_ledoux_sweep"] if r["dxi_strat"] != "inf"]
    mlt_inf = [r for r in m3s["mlt_ledoux_sweep"] if r["dxi_strat"] == "inf"][0]
    mlt_sw = sorted(mlt_sw, key=lambda r: float(r["dxi_strat"]))
    xs_wt = [100.0 * float(r["dxi_strat"]) for r in mlt_sw]
    ax.plot(xs_wt, [r["R_same"] for r in mlt_sw], "o-", color="#9467bd", lw=2.0, label="MLT R_same (Eq. 7)")
    ax.plot(xs_wt, [r["R_life"] for r in mlt_sw], "s--", color="#5e3c99", lw=1.6, label="MLT R_traj (Eq. 7)")
    ax.axhline(m1_row["R_same_mean"], color="#1f77b4", ls=":", lw=1.3, label=f"M1_tbl R_same ({m1_row['R_same_mean']:.3f})")
    ax.axhline(mlt_inf["R_same"], color="#888888", ls="-.", lw=1.2, label=f"Pure cond R_same ({mlt_inf['R_same']:.3f})")
    dxi_bulk_wt = 100.0 * float(mlt_inf["min_bulk_dxi_to_stabilize"])
    ax.axvline(dxi_bulk_wt, color="#d62728", ls=":", lw=1.3, label=f"Ledoux bulk dxi={dxi_bulk_wt:.2f} wt%")
    ax.set_xlabel("FeO stratification barrier dxi_strat (wt%)")
    ax.set_ylabel("Lifetime-mean core heat-flow ratio")
    ax.set_title("(e) Laneuville Eq. 7 MLT Bridge vs dxi_strat")
    ax.set_xlim(-0.15, 5.2)
    ax.set_ylim(0.0, 0.42)
    ax.legend(fontsize=6.6, loc="upper right", frameon=True)
    ax.grid(alpha=0.25)

    # (f) M3_strat PDE Spearman drivers (N=4000)
    ax = axes[1, 2]
    sp3 = res["ensemble_summary"]["M3_strat"]["spearman_R_life"]
    items3 = sorted(sp3.items(), key=lambda kv: abs(kv[1]["rho"]))
    names3 = [k for k, _ in items3]
    rhos3 = [v["rho"] for _, v in items3]
    cols3 = ["#2ca02c" if x > 0 else "#d62728" for x in rhos3]
    ax.barh(names3, rhos3, color=cols3, alpha=0.85)
    ax.axvline(0.0, color="k", lw=0.9)
    ax.set_xlabel("Spearman ρ with R_life_mean (M3_strat PDE)")
    ax.set_title("(f) Dominant Controls in M3_strat PDE")
    ax.grid(alpha=0.25, axis="x")

    plt.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig4_m3_conduction_pde.png"), dpi=160)
    plt.close(fig)

    print("Saved PC-001262 figures to", fig_dir)


if __name__ == "__main__":
    main()

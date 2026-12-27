"""Generate 3 updated publication-quality figures for PC-002282 (revised):
  fig1_hydro_benchmarks_and_morphology.png
  fig2_phase_diagram_Pi_j.png
  fig3_duty_cycle_and_bh_growth.png
"""
from __future__ import annotations

import csv
import json
import math
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

HERE = os.path.dirname(os.path.abspath(__file__))
plt.rcParams.update({
    "font.size": 9.3,
    "axes.labelsize": 9.8,
    "axes.titlesize": 10.2,
    "legend.fontsize": 7.6,
    "figure.dpi": 180,
})


def load_csv(name: str) -> list[dict]:
    with open(os.path.join(HERE, name)) as f:
        return list(csv.DictReader(f))


def load_snap_grid(name: str):
    rows = load_csv(name)
    r = np.array([float(x["r"]) for x in rows])
    th = np.array([float(x["theta"]) for x in rows])
    rho = np.array([float(x["rho"]) for x in rows])
    tr = np.array([float(x["tr"]) for x in rows])
    ur, ut = np.unique(r), np.unique(th)
    nr, nt = len(ur), len(ut)
    R = r.reshape(nr, nt)
    TH = th.reshape(nr, nt)
    RHO = rho.reshape(nr, nt)
    TR = tr.reshape(nr, nt)
    return R * np.sin(TH), R * np.cos(TH), RHO, TR


def make_fig1():
    bench = json.load(open(os.path.join(HERE, "hydro_benchmarks.json")))
    sod = load_csv("bench_sod_snap.csv")
    bi = load_csv("bench_bubble_iso.csv")
    bj = load_csv("bench_bubble_jet.csv")

    fig, axes = plt.subplots(2, 2, figsize=(11.4, 8.6), constrained_layout=True)

    # (a) 1D Sod shock tube
    ax = axes[0, 0]
    xs = np.array([float(r["x"]) for r in sod])
    ax.plot(xs, [float(r["rho"]) for r in sod], label=r"$\rho$", lw=1.6, color="#1f77b4")
    ax.plot(xs, [float(r["vx"]) for r in sod], label=r"$v_x$", lw=1.6, color="#ff7f0e")
    ax.plot(xs, [float(r["p"]) for r in sod], label=r"$P$", lw=1.6, color="#2ca02c")
    s_err = bench["sod_N400"]
    ax.set_title(f"(a) 1D Sod shock tube ($N=400$, $t=0.2$)\n"
                 f"$L_1$: $\\rho$={s_err['L1_rho']:.3e}, $v_x$={s_err['L1_vx']:.3e}, $P$={s_err['L1_p']:.3e}")
    ax.set_xlabel("$x$")
    ax.set_ylabel("State variable")
    ax.legend(loc="upper right", frameon=True)
    ax.grid(alpha=0.25)

    # (b) Uniform-ambient self-similar scaling
    ax = axes[0, 1]
    ti = np.array([float(r["t"]) for r in bi])
    ri = np.array([float(r["r_head"]) for r in bi])
    tj = np.array([float(r["t"]) for r in bj])
    rj = np.array([float(r["r_head"]) for r in bj])
    mi = (ti >= 0.5) & (ri < 35.0)
    mj = (tj >= 0.5) & (rj < 34.0)
    ax.loglog(ti[mi], ri[mi], "o-", ms=3, lw=1.5, color="#1f77b4",
              label=f"Iso. wind bubble: slope = {bench['bubble_iso_128x32']['slope_R']:.3f} (0.600)")
    ax.loglog(tj[mj], rj[mj], "s-", ms=3, lw=1.5, color="#d62728",
              label=f"Collim. jet ($15^\\circ$): slope = {bench['bubble_jet_128x64']['slope_zh']:.3f} (0.600)")
    tref = np.geomspace(1.5, 9.0, 40)
    ax.loglog(tref, 1.65 * tref**0.6, "k--", lw=1.1, label=r"Exact $t^{3/5}$ scaling")
    ax.loglog(tref, 4.35 * tref**0.6, "k--", lw=1.1)
    ax.text(0.04, 0.06,
            f"Sedov 128×16: $R_s\\propto t^{{{bench['sedov_128x16']['slope_Rs']:.3f}}}$, "
            f"$\\Delta E/E={bench['sedov_128x16']['E_drift']:.1e}$\n"
            f"Bondi 128×8 ($\\gamma=1.5$): $|\\Delta\\dot{{M}}|/\\dot{{M}}={100*bench['bondi_128x8_gam15']['Mdot_rel_err']:.2f}\\%$, "
            f"max $|\\Delta\\rho|/\\rho={100*bench['bondi_128x8_gam15']['max_rel_err_rho']:.2f}\\%$",
            transform=ax.transAxes, fontsize=7.5,
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="0.7", alpha=0.9))
    ax.set_xlabel("Time $t$ [$t_{\\rm ff}$]")
    ax.set_ylabel("Shock / jet-head radius [$r_0$]")
    ax.set_title("(b) Self-similar expansion & static-gravity benchmarks")
    ax.legend(loc="upper left", frameon=True)
    ax.grid(alpha=0.25, which="both")

    # (c) Heavy ballistic jet at v_j=25, Pi_j=69.7 (f_same=0.663) vs (d) Light choked cocoon at v_j=50, Pi_j=70.6 (f_same=0.350)
    for ax, fname, title in [
        (axes[1, 0], "snap_heavy_v25.csv",
         "(c) Heavy ballistic breakout ($v_j=25, 30^\\circ, \\Pi_j=69.7$)\n"
         "$\\rho_j/\\rho_p=1.30,\\; f_{\\rm same}(r_0)=0.663$"),
        (axes[1, 1], "snap_choked_v50.csv",
         "(d) Light cocoon choking ($v_j=50, 45^\\circ, \\Pi_j=70.6$)\n"
         "$\\rho_j/\\rho_p=0.15,\\; f_{\\rm same}(r_0)=0.350$"),
    ]:
        X, Z, RHO, TR = load_snap_grid(fname)
        pcm = ax.pcolormesh(X, Z, np.clip(RHO, 1e-3, 3.0), norm=LogNorm(vmin=1e-3, vmax=3.0),
                            cmap="viridis", shading="auto")
        ax.pcolormesh(-X, Z, np.clip(RHO, 1e-3, 3.0), norm=LogNorm(vmin=1e-3, vmax=3.0),
                      cmap="viridis", shading="auto")
        if TR.max() > 0.05:
            ax.contour(X, Z, TR, levels=[0.05, 0.5], colors=["white", "#ff9999"], linewidths=0.9)
            ax.contour(-X, Z, TR, levels=[0.05, 0.5], colors=["white", "#ff9999"], linewidths=0.9)
        ax.set_xlim(-18, 18)
        ax.set_ylim(0, 24)
        ax.set_aspect("equal")
        ax.set_xlabel("Cylindrical radius $R$ [$r_0$]")
        ax.set_ylabel("Height $z$ [$r_0$]")
        ax.set_title(title, fontsize=9.2)
        cb = fig.colorbar(pcm, ax=ax, shrink=0.88, pad=0.02)
        cb.set_label(r"Density $\rho / \rho_0$")

    fig.suptitle("2D Axisymmetric HLLC Validation & Heavy-Jet Breakout vs Light-Jet Cocoon Choking", fontsize=11.3)
    fig.savefig(os.path.join(HERE, "fig1_hydro_benchmarks_and_morphology.png"))
    plt.close(fig)


def make_fig2():
    hyd = load_csv("hydro_grid_summary.csv")
    conv = load_csv("hydro_convergence.csv")
    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.5), constrained_layout=True)

    # (a) Same-solid-angle survival f_in(r0, theta > theta_j) vs Pi_j across v_j = 25, 50, 100 (H/R=0.25, adiabatic)
    ax = axes[0]
    series = [
        (25.0,  15.0, "o-",  "#1f77b4", r"$v_j=25, 15^\circ$ (no 50% cross)"),
        (25.0,  30.0, "s-",  "#d62728", r"$v_j=25, 30^\circ$ (no 50% cross)"),
        (25.0,  45.0, "^-",  "#ff7f0e", r"$v_j=25, 45^\circ$ (no 50% cross)"),
        (50.0,  30.0, "s--", "#9467bd", r"$v_j=50, 30^\circ$ ($\Pi_{50}\approx 38$)"),
        (50.0,  45.0, "^--", "#8c564b", r"$v_j=50, 45^\circ$ ($\Pi_{50}\approx 34$)"),
        (100.0, 15.0, "o:",  "#17becf", r"$v_j=100, 15^\circ$ ($\Pi_{50}\approx 3.5$)"),
        (100.0, 30.0, "s:",  "#2ca02c", r"$v_j=100, 30^\circ$ ($\Pi_{50}\approx 6.9$)"),
    ]
    for vj, th, fmt, col, lab in series:
        pts = sorted(
            [(float(r["Pi_j"]), float(r["f_in_same_r0"]))
             for r in hyd if float(r["L_j"]) > 0 and abs(float(r["v_j"]) - vj) < 0.1
             and abs(float(r["theta_j_deg"]) - th) < 0.1 and abs(float(r["hr"]) - 0.25) < 0.01
             and r["chi_cool"] == "inf"],
            key=lambda x: x[0],
        )
        ax.semilogx([p[0] for p in pts], [p[1] for p in pts], fmt, color=col, ms=6.2, lw=1.6, mec="k", mew=0.4, label=lab)
    ax.axhline(0.5, color="k", ls="--", lw=1.0, alpha=0.7)
    ax.set_xlabel(r"Jet-to-inflow thrust ratio $\Pi_j = F_1 / \dot{P}_{\rm eq,0}$")
    ax.set_ylabel(r"Same-angle inflow survival $f_{\rm in}(r_0, \theta>\theta_j)$")
    ax.set_title(r"(a) Direct 2D HLLC runs ($H/R=0.25$, adiabatic)")
    ax.set_ylim(0.04, 1.04)
    ax.set_xlim(0.3, 800.0)
    ax.legend(loc="lower left", fontsize=6.4, frameon=True, ncol=2, columnspacing=0.8)
    ax.grid(alpha=0.25, which="both")

    # (b) Same-angle time evolution at r_0: fixed Pi_j ~ 70 comparing v_j=25 vs v_j=50 & cooling/geometry
    ax = axes[1]
    off = load_csv("ts_off_hr025.csv")
    t_off = np.array([float(r["t"]) for r in off])
    o_gt15 = np.array([float(r["Mdot_in_r0_gt15"]) for r in off])
    o_gt30 = np.array([float(r["Mdot_in_r0_gt30"]) for r in off])
    o_gt45 = np.array([float(r["Mdot_in_r0_gt45"]) for r in off])
    for fname, obase, lab, col, ls in [
        ("ts_L50_t15_hr25.csv",       o_gt15, r"$v_j=25, 15^\circ, \Pi_j=2.0$", "#1f77b4", "-"),
        ("ts_L1715_t30_hr25.csv",     o_gt30, r"$v_j=25, 30^\circ, \Pi_j=69.7$ (heavy)", "#d62728", "-"),
        ("ts_L800_t45_hr25.csv",      o_gt45, r"$v_j=25, 45^\circ, \Pi_j=32.5$", "#ff7f0e", "-."),
        ("ts_v50_Pi69p7_t30_hr25.csv",o_gt30, r"$v_j=50, 30^\circ, \Pi_j=69.7$ (light)", "#9467bd", "--"),
        ("ts_v50_Pi70p6_t45_hr25.csv",o_gt45, r"$v_j=50, 45^\circ, \Pi_j=70.6$ (choked)", "#8c564b", "--"),
    ]:
        rows = load_csv(fname)
        t = np.array([float(r["t"]) for r in rows])
        m0 = np.array([float(r["Mdot_in_r0_gt_thj"]) for r in rows])
        mo = np.interp(t, t_off, obase)
        ax.plot(t, m0 / np.maximum(mo, 1e-6), color=col, ls=ls, lw=1.8, label=lab)
    ax.axhline(1.0, color="0.5", lw=0.8, ls="--")
    ax.axhline(0.5, color="k", lw=0.9, ls=":")
    ax.set_xlabel("Time $t$ [$t_{\\rm ff}(r_0)$]")
    ax.set_ylabel(r"$\dot{M}_{\rm in}(r_0, \theta>\theta_j) / \dot{M}_{\rm off}(r_0, \theta>\theta_j)$")
    ax.set_title(r"(b) Same-angle inflow at fixed $\Pi_j \approx 70$: $v_j=25$ vs $50$")
    ax.set_ylim(0.15, 1.12)
    ax.set_xlim(0.0, 6.0)
    ax.legend(loc="lower left", frameon=True, fontsize=7.0)
    ax.grid(alpha=0.25)

    # (c) Convergence: 3-level L300_t30_hr25 + 2-level choked v50_Pi69p7_t30_hr25
    ax = axes[2]
    c1 = [r for r in conv if r["case"] == "L300_t30_hr25_v25"]
    c2 = [r for r in conv if r["case"] == "v50_Pi69p7_t30_hr25"]
    labels = [f"v25\n{r['grid']}" for r in c1] + [f"v50 choked\n{r['grid']}" for r in c2]
    x = np.arange(len(labels))
    md = [float(r["Mdot_r0_mean"]) for r in c1 + c2]
    ec = [float(r["E_coc_end"]) / (100.0 if r["case"] == "L300_t30_hr25_v25" else 500.0) for r in c1 + c2]
    w = 0.34
    ax.bar(x - w / 2, md, width=w, color="#1f77b4", label=r"$\langle\dot{M}_{\rm in}(r_0)\rangle$")
    ax.bar(x + w / 2, ec, width=w, color="#2ca02c", label=r"$E_{\rm coc}$ (/100 v25, /500 v50)")
    for i in range(len(labels)):
        ax.text(i - w / 2, md[i] + 0.12, f"{md[i]:.2f}", ha="center", fontsize=6.8)
        ax.text(i + w / 2, ec[i] + 0.12, f"{ec[i]:.1f}", ha="center", fontsize=6.8)
    ax.axvline(2.5, color="0.5", ls="--", lw=0.9)
    ax.text(3.5, 9.6, r"$f_{\rm same}$: 0.484 vs 0.490" + "\n(1.3% diff)", ha="center", fontsize=7.2,
            bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="0.7"))
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=7.6)
    ax.set_ylabel("Diagnostic value (code units)")
    ax.set_title("(c) Resolution convergence (v25 & choked v50)")
    ax.set_ylim(0, 11.4)
    ax.legend(loc="upper left", fontsize=7.0, frameon=True)
    ax.grid(alpha=0.25, axis="y")

    fig.suptitle("Same-Solid-Angle Inflow Survival, Velocity/Density-Contrast Dependence & Convergence", fontsize=11.3)
    fig.savefig(os.path.join(HERE, "fig2_phase_diagram_Pi_j.png"))
    plt.close(fig)


def make_fig3():
    res = json.load(open(os.path.join(HERE, "ode_and_growth_results.json")))
    sp = res["special_growth_cases"]

    fig, axes = plt.subplots(1, 2, figsize=(11.6, 4.8), constrained_layout=True)

    tracks = [
        ("Edd_nojet",                 r"Eddington no-jet ($f_{\rm eff}=1.00$)", "0.35", ":", 1.8),
        ("v25_origVel_t30_r0",        r"$v_j=25$ hydro, $30^\circ$ ($f_{\rm eff}=6.61$)", "#1f77b4", "-", 2.0),
        ("v25_origVel_t45_r0",        r"$v_j=25$ hydro, $45^\circ$ ($f_{\rm eff}=6.15$)", "#17becf", "--", 1.8),
        ("v50_deep_t30_r0",           r"$v_j=50$ deep $(0.3, 0.003), 30^\circ$ ($5.30$)", "#2ca02c", "-", 1.9),
        ("v50_lowvin_t30_r0_direct",  r"$v_j=50$ low-$v_{\rm in}$, direct $30^\circ$ ($4.41$)", "#ff7f0e", "-.", 1.9),
        ("v50_lowvin_t30_r0_fb",      r"$v_j=50$ low-$v_{\rm in}$, fallback $30^\circ$ ($1.78$)", "#d62728", "-", 2.1),
        ("v50_lowvin_t45_r0_fb",      r"$v_j=50$ low-$v_{\rm in}$, fallback $45^\circ$ ($1.52$)", "#8c564b", "--", 1.8),
        ("v100_lowvin_t15_r0_fb",     r"$v_j=100$ low-$v_{\rm in}$, fallback $15^\circ$ ($1.30$)", "#9467bd", ":", 1.9),
    ]
    ax = axes[0]
    for key, lab, col, ls, lw in tracks:
        if key not in sp:
            continue
        d = sp[key]
        ax.semilogy(d["t_hist_ds"], d["M_hist_cap1e10_ds"], color=col, ls=ls, lw=lw, label=lab)
    ax.axhline(1e9, color="k", ls="--", lw=0.9, alpha=0.7)
    ax.text(280, 1.35e9, "$10^9\\,M_\\odot$ quasar target", fontsize=8.0, color="k")
    ax.set_xlabel("Cosmic time $t$ [Myr] ($z=15 \\to 6$)")
    ax.set_ylabel(r"Black hole mass $M_{\rm BH}$ [$M_\odot$] (capped at $10^{10}$)")
    ax.set_title(r"(a) Illustrative direct-hydro ODE growth ($f_{\rm supply}=10$, $M_0=10^4$)")
    ax.set_ylim(6e3, 2.2e10)
    ax.set_xlim(269, 930)
    ax.legend(loc="lower right", fontsize=6.8, frameon=True)
    ax.grid(alpha=0.25, which="both")

    ax2 = ax.twiny()
    zticks = [15, 12, 10, 8, 7, 6]
    def z_to_t(z):
        H0_s = 67.4e5 / (1e6 * 3.08567758e18)
        om, ol = 0.315, 0.685
        a = 1.0 / (1.0 + z)
        return (2.0 / (3.0 * H0_s * math.sqrt(ol))) * math.asinh(math.sqrt(ol / om) * a**1.5) / (1e6 * 365.25 * 86400.0)
    ax2.set_xlim(ax.get_xlim())
    ax2.set_xticks([z_to_t(z) for z in zticks])
    ax2.set_xticklabels([f"{z}" for z in zticks])
    ax2.set_xlabel("Redshift $z$")

    # (b) Effective Eddington ratio f_eff across regimes & prescriptions (bar summary showing model sensitivity!)
    ax = axes[1]
    bar_specs = [
        ("v25\n(0.1,0.003)\n30°",         "v25_origVel_t30_r0",        "#1f77b4"),
        ("v25\n(0.1,0.003)\n45°",         "v25_origVel_t45_r0",        "#17becf"),
        ("v50 deep\n(0.3,0.003)\n30°",    "v50_deep_t30_r0",           "#2ca02c"),
        ("v50 low-v\ndirect\n30°",        "v50_lowvin_t30_r0_direct",  "#ff7f0e"),
        ("v50 low-v\nfallback\n30°",      "v50_lowvin_t30_r0_fb",      "#d62728"),
        ("v50 low-v\nfallback\n45°",      "v50_lowvin_t45_r0_fb",      "#8c564b"),
        ("v50 low-v\nf_eff mode\n30°",    "v50_lowvin_t30_r0_feff_fb", "#e377c2"),
        ("v100 low-v\nfallback\n15°",     "v100_lowvin_t15_r0_fb",     "#9467bd"),
    ]
    xs = np.arange(len(bar_specs))
    vals = [sp[k]["f_eff_eq"] for _, k, _ in bar_specs]
    cols = [c for _, _, c in bar_specs]
    ax.bar(xs, vals, color=cols, edgecolor="k", lw=0.6)
    for i, v in enumerate(vals):
        ax.text(i, v + 0.15, f"{v:.2f}", ha="center", fontsize=7.6, fontweight="bold")
    ax.axhline(1.0, color="0.4", ls=":", lw=1.0, label=r"Eddington ($f_{\rm eff}=1$)")
    ax.set_xticks(xs)
    ax.set_xticklabels([l for l, _, _ in bar_specs], fontsize=6.9)
    ax.set_ylabel(r"Equilibrium effective accretion $f_{\rm eff,eq}$ [$\dot{M}_{\rm Edd}$]")
    ax.set_title(r"(b) Sensitivity of $f_{\rm eff,eq}$ to $(v_j/c, v_{\rm in}/c)$ & fallback model")
    ax.set_ylim(0, 8.0)
    ax.legend(loc="upper right", fontsize=7.5, frameon=True)
    ax.grid(alpha=0.25, axis="y")

    fig.suptitle("Illustrative Direct-Hydro Spin-Regulated BH Growth: Strong Sensitivity to Velocity & Fallback Regime", fontsize=11.0)
    fig.savefig(os.path.join(HERE, "fig3_duty_cycle_and_bh_growth.png"))
    plt.close(fig)


def main():
    make_fig1()
    make_fig2()
    make_fig3()
    print("Generated updated fig1..fig3 PNGs in", HERE)


if __name__ == "__main__":
    main()

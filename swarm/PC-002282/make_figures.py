"""Generate 3 publication-quality figures for PC-002282 (Round-2 Revised, 2.5D rotating disk):
  fig1_hydro_benchmarks_and_morphology.png
  fig2_phase_diagram_Pi_j.png
  fig3_duty_cycle_and_bh_growth.png
"""
from __future__ import annotations

import csv
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

HERE = os.path.dirname(os.path.abspath(__file__))
plt.rcParams.update({
    "font.size": 9.2,
    "axes.labelsize": 9.6,
    "axes.titlesize": 10.0,
    "legend.fontsize": 7.4,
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
    fig, axes = plt.subplots(2, 2, figsize=(11.6, 8.8), constrained_layout=True)

    # (a) Rotating flattened disk equilibrium maintenance (t = 0 -> 40 t_ff)
    ax = axes[0, 0]
    for fname, lab, col, ls in [
        ("ts_off_hr015.csv",     r"$H/R=0.15$ ad: $\rho_{\rm eq}/\rho_{45^\circ}$", "#1f77b4", "-"),
        ("ts_off_hr025.csv",     r"$H/R=0.25$ ad: $\rho_{\rm eq}/\rho_{45^\circ}$", "#d62728", "-"),
        ("ts_off_hr040.csv",     r"$H/R=0.40$ ad: $\rho_{\rm eq}/\rho_{45^\circ}$", "#2ca02c", "-"),
        ("ts_off_hr025_c01.csv", r"$H/R=0.25, \chi=0.1$: $\rho_{\rm eq}/\rho_{45^\circ}$", "#9467bd", "--"),
    ]:
        rows = load_csv(fname)
        t = np.array([float(r["t"]) for r in rows])
        rat = np.array([float(r["rho_eq_r0"]) / max(float(r["rho_45_r0"]), 1e-9) for r in rows])
        ax.plot(t, rat, color=col, ls=ls, lw=1.8, label=lab)
    ax.axhline(1.0, color="0.4", ls=":", lw=1.0, label="Isotropic limit ($\\rho_{\\rm eq}=\\rho_{45^\\circ}$)")
    # Show old non-rotating collapsed control reference points from Round 1/2
    ax.plot([0, 2, 6], [9.7, 1.23, 0.47], "kx--", ms=5.5, lw=1.2, label=r"Prior non-rotating $H/R=0.25$ (collapsed)")
    s_err = bench["sod_N400"]
    ax.text(0.03, 0.50,
            f"Analytic benchmarks (unchanged):\n"
            f"Sod $N=400$: $L_1(\\rho,v_x,P)=({s_err['L1_rho']:.1e},{s_err['L1_vx']:.1e},{s_err['L1_p']:.1e})$\n"
            f"Sedov: $R_s\\propto t^{{{bench['sedov_128x16']['slope_Rs']:.3f}}}$, $\\Delta E/E={bench['sedov_128x16']['E_drift']:.1e}$\n"
            f"Bondi: $|\\Delta\\dot{{M}}|/\\dot{{M}}={100*bench['bondi_128x8_gam15']['Mdot_rel_err']:.2f}\\%$\n"
            f"Bubbles: iso $t^{{{bench['bubble_iso_128x32']['slope_R']:.3f}}}$, $15^\\circ$ jet $t^{{{bench['bubble_jet_128x64']['slope_zh']:.3f}}}$",
            transform=ax.transAxes, fontsize=6.9,
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="0.7", alpha=0.92))
    ax.set_xlabel(r"Time $t$ [$t_{\rm ff}(r_0)$]")
    ax.set_ylabel(r"Flattening ratio $\rho_{\rm eq}(r_0) / \rho_{45^\circ}(r_0)$")
    ax.set_title(r"(a) Equilibrium disk stratification vs collapsed non-rotating baseline")
    ax.set_xlim(0, 40)
    ax.set_ylim(0, 11.4)
    ax.legend(loc="upper right", fontsize=6.7, frameon=True)
    ax.grid(alpha=0.25)

    # (b, c, d) 2D density + tracer snapshots at t = 40 t_ff
    for ax, fname, title in [
        (axes[0, 1], "snap_off_hr025.csv",
         "(b) Rotating jet-off control ($H/R=0.25$, $t=40\\,t_{\\rm ff}$)\n"
         "Preserved disk structure ($\\rho_{\\rm eq}/\\rho_{45^\\circ}\\approx 8.8$ at $t=20$)"),
        (axes[1, 0], "snap_heavy_v25.csv",
         "(c) Heavy jet ($v_j/v_{\\rm in}=50, 30^\\circ, \\Pi_j=69.7$, $t=40$)\n"
         "Narrow polar channel; rotating equatorial disk survives"),
        (axes[1, 1], "snap_choked_v50.csv",
         "(d) Light jet ($v_j/v_{\\rm in}=100, 45^\\circ, \\Pi_j=70.6$, $t=40$)\n"
         "Wide cocoon strongly disrupts equatorial inflow"),
    ]:
        X, Z, RHO, TR = load_snap_grid(fname)
        pcm = ax.pcolormesh(X, Z, np.clip(RHO, 1e-3, 1.5), norm=LogNorm(vmin=1e-3, vmax=1.5),
                            cmap="viridis", shading="auto")
        ax.pcolormesh(-X, Z, np.clip(RHO, 1e-3, 1.5), norm=LogNorm(vmin=1e-3, vmax=1.5),
                      cmap="viridis", shading="auto")
        if TR.max() > 0.05:
            ax.contour(X, Z, TR, levels=[0.05, 0.5], colors=["white", "#ff9999"], linewidths=0.85)
            ax.contour(-X, Z, TR, levels=[0.05, 0.5], colors=["white", "#ff9999"], linewidths=0.85)
        ax.set_xlim(-18, 18)
        ax.set_ylim(0, 24)
        ax.set_aspect("equal")
        ax.set_xlabel("Cylindrical radius $R$ [$r_0$]")
        ax.set_ylabel("Height $z$ [$r_0$]")
        ax.set_title(title, fontsize=9.1)
        cb = fig.colorbar(pcm, ax=ax, shrink=0.88, pad=0.02)
        cb.set_label(r"Density $\rho / \rho_0$")

    fig.suptitle("2.5D Rotating-Disk Equilibrium Validation & Late-Time ($t=40\\,t_{\\rm ff}$) Jet Morphology", fontsize=11.2)
    fig.savefig(os.path.join(HERE, "fig1_hydro_benchmarks_and_morphology.png"))
    plt.close(fig)


def make_fig2():
    hyd = load_csv("hydro_grid_summary.csv")
    conv = load_csv("hydro_convergence.csv")
    fig, axes = plt.subplots(1, 3, figsize=(13.8, 4.6), constrained_layout=True)

    # (a) Same-angle survival vs Pi_j (H/R=0.25 adiabatic, [12,20] solid & [6,12] faint)
    ax = axes[0]
    series = [
        (50.0,  15.0, "o-",  "#1f77b4", r"$v_j/v_{\rm in}=50, 15^\circ$"),
        (50.0,  30.0, "s-",  "#d62728", r"$v_j/v_{\rm in}=50, 30^\circ$"),
        (50.0,  45.0, "^-",  "#ff7f0e", r"$v_j/v_{\rm in}=50, 45^\circ$"),
        (100.0, 30.0, "s--", "#9467bd", r"$v_j/v_{\rm in}=100, 30^\circ$"),
        (100.0, 45.0, "^--", "#8c564b", r"$v_j/v_{\rm in}=100, 45^\circ$"),
        (200.0, 15.0, "o:",  "#17becf", r"$v_j/v_{\rm in}=200, 15^\circ$"),
        (200.0, 30.0, "s:",  "#2ca02c", r"$v_j/v_{\rm in}=200, 30^\circ$"),
    ]
    for vr, th, fmt, col, lab in series:
        pts = sorted(
            [(float(r["Pi_j"]), float(r["f_same_r0_12_20"]), float(r["f_same_r0_6_12"]))
             for r in hyd if float(r["L_j"]) > 0 and abs(float(r["v_j_over_v_in"]) - vr) < 0.5
             and abs(float(r["theta_j_deg"]) - th) < 0.5 and abs(float(r["hr"]) - 0.25) < 0.01
             and r["chi_cool"] == "inf"],
            key=lambda x: x[0],
        )
        if not pts:
            continue
        ax.semilogx([p[0] for p in pts], [p[1] for p in pts], fmt, color=col, ms=5.8, lw=1.6, mec="k", mew=0.4, label=lab)
        # Show [6,12] dip as hollow markers connected by vertical bar where dip differs notably
        for pi, f12, f6 in pts:
            ax.plot([pi, pi], [f6, f12], color=col, lw=0.8, alpha=0.45)
            ax.semilogx(pi, f6, fmt[0], color="white", mec=col, ms=3.8, mew=0.9, alpha=0.75)
    ax.axhline(0.5, color="k", ls="--", lw=1.0, alpha=0.75)
    ax.set_xlabel(r"Jet-to-inflow thrust ratio $\Pi_j = F_1 / \dot{P}_{\rm in,0}$")
    ax.set_ylabel(r"Same-angle survival $f_{\rm in}(r_0, \theta>\theta_j)$")
    ax.set_title(r"(a) $H/R=0.25$ ad: $[12,20]$ (filled) vs $[6,12]$ (open)")
    ax.set_ylim(0.05, 1.05)
    ax.set_xlim(0.7, 700.0)
    ax.legend(loc="lower left", fontsize=6.5, frameon=True, ncol=2, columnspacing=0.6)
    ax.grid(alpha=0.25, which="both")

    # (b) Disk thickness H/R & cooling dependence on the steady rotating disk (30 deg)
    ax = axes[1]
    geom_series = [
        (50.0,  0.15, "inf", "o-",  "#1f77b4", r"$H/R=0.15$, ad ($v_r=50$)"),
        (50.0,  0.25, "inf", "s-",  "#d62728", r"$H/R=0.25$, ad ($v_r=50$)"),
        (50.0,  0.40, "inf", "^-",  "#ff7f0e", r"$H/R=0.40$, ad ($v_r=50$)"),
        (50.0,  0.25, "0.1", "D-",  "#2ca02c", r"$H/R=0.25, \chi=0.1$ ($v_r=50$)"),
        (100.0, 0.15, "inf", "o--", "#17becf", r"$H/R=0.15$, ad ($v_r=100$)"),
        (100.0, 0.25, "inf", "s--", "#9467bd", r"$H/R=0.25$, ad ($v_r=100$)"),
        (100.0, 0.40, "inf", "^--", "#8c564b", r"$H/R=0.40$, ad ($v_r=100$)"),
        (100.0, 0.25, "0.1", "D--", "#e377c2", r"$H/R=0.25, \chi=0.1$ ($v_r=100$)"),
    ]
    for vr, hr, chi, fmt, col, lab in geom_series:
        pts = sorted(
            [(float(r["Pi_j"]), float(r["f_same_r0_6_20"]))
             for r in hyd if float(r["L_j"]) > 0 and abs(float(r["v_j_over_v_in"]) - vr) < 0.5
             and abs(float(r["theta_j_deg"]) - 30.0) < 0.5 and abs(float(r["hr"]) - hr) < 0.01
             and r["chi_cool"] == chi],
            key=lambda x: x[0],
        )
        if not pts:
            continue
        ax.semilogx([p[0] for p in pts], [p[1] for p in pts], fmt, color=col, ms=6.0, lw=1.6, mec="k", mew=0.4, label=lab)
    ax.axhline(0.5, color="k", ls="--", lw=1.0, alpha=0.75)
    ax.set_xlabel(r"Thrust ratio $\Pi_j$ (at $\theta_j=30^\circ$)")
    ax.set_ylabel(r"Same-angle survival $f_{\rm in}(r_0, \theta>30^\circ)$ over $[6,20]$")
    ax.set_title(r"(b) Disk thickness $H/R$ & cooling $\chi_{\rm cool}$ (steady disk)")
    ax.set_ylim(0.15, 1.05)
    ax.set_xlim(3.0, 400.0)
    ax.legend(loc="lower left", fontsize=6.4, frameon=True, ncol=2, columnspacing=0.6)
    ax.grid(alpha=0.25, which="both")

    # (c) Resolution convergence (96x48 vs 128x64) & outer-boundary check (r_out=25 vs 50)
    ax = axes[2]
    labels, f612, f_sec, sec_lbls = [], [], [], []
    for r in conv:
        if r["case"] == "v12p5_Pi69p7_t30_hr25":
            labels.append(f"v50 30°\n{r['grid']}")
        elif r["case"] == "v25_Pi69p7_t30_hr25":
            labels.append(f"v100 30°\n{r['grid']}")
        else:
            labels.append(f"45° r_out={int(float(r['r_out']))}\n{r['grid']}")
        f612.append(float(r["f_same_r0_6_12"]))
        v12 = float(r["f_same_r0_12_20"])
        if v12 > 0:
            f_sec.append(v12)
            sec_lbls.append(f"{v12:.3f}")
        else:
            v26 = float(r["f_same_r0_2_6"])
            f_sec.append(v26)
            sec_lbls.append(f"{v26:.3f}*")
    x = np.arange(len(labels))
    w = 0.35
    ax.bar(x - w / 2, f612, width=w, color="#ff7f0e", edgecolor="k", lw=0.5, label=r"$f_{\rm same}$ over $[6,12]$")
    ax.bar(x + w / 2, f_sec, width=w, color="#1f77b4", edgecolor="k", lw=0.5, label=r"$f_{\rm same}$ over $[12,20]$ (*$[2,6]$)")
    for i in range(len(labels)):
        ax.text(i - w / 2, f612[i] + 0.015, f"{f612[i]:.3f}", ha="center", fontsize=6.4)
        ax.text(i + w / 2, f_sec[i] + 0.015, sec_lbls[i], ha="center", fontsize=6.4)
    ax.axhline(0.5, color="k", ls="--", lw=0.9, alpha=0.7)
    ax.axvline(1.5, color="0.5", ls=":", lw=0.9)
    ax.axvline(3.5, color="0.5", ls=":", lw=0.9)
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=7.0)
    ax.set_ylabel(r"Same-angle survival $f_{\rm in}(r_0, \theta>\theta_j)$")
    ax.set_title("(c) Resolution & outer-boundary checks")
    ax.set_ylim(0.0, 0.85)
    ax.legend(loc="upper right", fontsize=7.0, frameon=True)
    ax.grid(alpha=0.25, axis="y")

    fig.suptitle("Same-Angle Inflow Survival Across Jet Velocity, Disk Thickness, Cooling & Numerical Checks", fontsize=11.1)
    fig.savefig(os.path.join(HERE, "fig2_phase_diagram_Pi_j.png"))
    plt.close(fig)


def make_fig3():
    hyd = load_csv("hydro_grid_summary.csv")
    res = json.load(open(os.path.join(HERE, "ode_and_growth_results.json")))
    off25 = load_csv("ts_off_hr025.csv")
    off40 = load_csv("ts_off_hr040.csv")
    offc1 = load_csv("ts_off_hr025_c01.csv")
    t25 = np.array([float(r["t"]) for r in off25])
    t40 = np.array([float(r["t"]) for r in off40])
    tc1 = np.array([float(r["t"]) for r in offc1])
    o25 = {k: np.array([float(r[f"Mdot_in_r0_gt{k}"]) for r in off25]) for k in (15, 30, 45)}
    o40 = {30: np.array([float(r["Mdot_in_r0_gt30"]) for r in off40])}
    oc1 = {30: np.array([float(r["Mdot_in_r0_gt30"]) for r in offc1])}

    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.9), constrained_layout=True)

    # (a) Full t = 0 -> 40 t_ff stationarity trajectories (directly addressing Reviewer Point 2)
    ax = axes[0]
    ax.axvspan(2, 6, color="#e0e0e0", alpha=0.45, label="Prompt $[2,6]$")
    ax.axvspan(6, 12, color="#ffe6cc", alpha=0.45, label="Dip $[6,12]$")
    ax.axvspan(12, 20, color="#d9edf7", alpha=0.38, label="Recovery $[12,20]$")
    ax.axvspan(20, 40, color="#e8f5e9", alpha=0.30, label="Late $[20,40]$")

    curves = [
        ("ts_v12p5_Pi440p7_t15_hr25.csv",  t25, o25[15], r"$v_r=50, 15^\circ, \Pi=441$ (heavy)",     "#1f77b4", "-"),
        ("ts_v12p5_Pi69p7_t30_cool01.csv", tc1, oc1[30], r"$v_r=50, 30^\circ, \Pi=70, \chi=0.1$",     "#2ca02c", "-"),
        ("ts_v12p5_Pi69p7_t30_hr25.csv",   t25, o25[30], r"$v_r=50, 30^\circ, \Pi=70$ (heavy)",       "#d62728", "-"),
        ("ts_v12p5_Pi70p6_t45_hr25.csv",   t25, o25[45], r"$v_r=50, 45^\circ, \Pi=71$ (heavy)",       "#ff7f0e", "-."),
        ("ts_v12p5_Pi203p2_t45_hr25.csv",  t25, o25[45], r"$v_r=50, 45^\circ, \Pi=203$ (heavy)",      "#bcbd22", ":"),
        ("ts_v12p5_Pi25p7_t30_hr40.csv",   t40, o40[30], r"$v_r=50, 30^\circ, H/R=0.40, \Pi=26$",     "#17becf", "-."),
        ("ts_v25_Pi69p7_t30_hr25.csv",     t25, o25[30], r"$v_r=100, 30^\circ, \Pi=70$ (light)",      "#9467bd", "--"),
        ("ts_v25_Pi70p6_t45_hr25.csv",     t25, o25[45], r"$v_r=100, 45^\circ, \Pi=71$ (light)",      "#8c564b", "--"),
    ]
    for fname, to, ob, lab, col, ls in curves:
        path = os.path.join(HERE, fname)
        if not os.path.exists(path):
            continue
        rows = load_csv(fname)
        t = np.array([float(r["t"]) for r in rows])
        m = np.array([float(r["Mdot_in_r0_gt_thj"]) for r in rows])
        ax.plot(t, m / np.maximum(np.interp(t, to, ob), 1e-9), color=col, ls=ls, lw=1.65, label=lab)
    ax.axhline(0.5, color="k", ls="--", lw=1.1, alpha=0.8)
    ax.set_xlabel(r"Time $t$ [$t_{\rm ff}(r_0)$]")
    ax.set_ylabel(r"Same-angle survival $f_{\rm in}(r_0, \theta>\theta_j)$")
    ax.set_title(r"(a) Long-time ($t \leq 40\,t_{\rm ff}$) stationarity & multi-orbital variability")
    ax.set_xlim(0, 40)
    ax.set_ylim(0.12, 1.08)
    ax.legend(loc="lower left", fontsize=6.1, frameon=True, ncol=2, columnspacing=0.6)
    ax.grid(alpha=0.25)

    # (b) High-z MAD/SANE thrust mapping onto the (v_j/v_in, Pi_j) hydro phase plane (no 660 Myr extrapolation)
    ax = axes[1]
    ad25 = [r for r in hyd if float(r["L_j"]) > 0 and abs(float(r["hr"]) - 0.25) < 0.01 and r["chi_cool"] == "inf"]
    markers = {15.0: "o", 30.0: "s", 45.0: "^"}
    sc = None
    for th, mk in markers.items():
        sub = [r for r in ad25 if abs(float(r["theta_j_deg"]) - th) < 0.5]
        if not sub:
            continue
        # Small horizontal jitter by opening angle so 15/30/45 deg points don't overlap
        jfac = {15.0: 0.90, 30.0: 1.00, 45.0: 1.11}[th]
        xs = [float(r["v_j_over_v_in"]) * jfac for r in sub]
        ys = [float(r["Pi_j"]) for r in sub]
        cs = [float(r["f_same_r0_6_20"]) for r in sub]
        sc = ax.scatter(xs, ys, c=cs, cmap="RdYlBu", vmin=0.25, vmax=0.85,
                        marker=mk, s=75, edgecolors="k", linewidths=0.7, zorder=4,
                        label=f"Hydro $H/R=0.25$ ad ($\\theta_j={int(th)}^\\circ$)")
    if sc is not None:
        cb = fig.colorbar(sc, ax=ax, pad=0.02)
        cb.set_label(r"Mean $[6,20]$ survival $f_{\rm in}(r_0, \theta>\theta_j)$")

    # Overlay instantaneous high-z MAD/SANE equilibrium points (Husko+2025)
    hmap = {row["state"]: row for row in res["highz_instantaneous_thrust_mapping"]}
    m10 = hmap["MAD_f10"]
    m30 = hmap["MAD_f30"]
    s10 = hmap["SANE_phi10_f10"]
    pts_mad = [
        (50.0,  m10["Pi_vr50_deep_0p15_0p003"],  "MAD $f=10$\n$(0.15,0.003)$"),
        (100.0, m10["Pi_vr100_deep_0p30_0p003"], "MAD $f=10$\n$(0.30,0.003)$"),
        (100.0, m10["Pi_vr100_lowv_0p10_0p001"], "MAD $f=10$\n$(0.10,0.001)$"),
        (200.0, m10["Pi_vr200_lowv_0p20_0p001"], "MAD $f=10$\n$(0.20,0.001)$"),
    ]
    ax.scatter([p[0] for p in pts_mad], [p[1] for p in pts_mad], marker="*", s=160,
               color="gold", edgecolors="k", linewidths=0.9, zorder=6, label="MAD eq. ($f_{\\rm Edd}=10$, Huško+25)")
    for xv, yv, txt in pts_mad:
        dx = 1.07 if xv < 180 else 0.72
        dy = 1.18 if yv < 150 else 0.72
        ax.annotate(txt, (xv, yv), xytext=(xv * dx, yv * dy), fontsize=6.5,
                    bbox=dict(boxstyle="round,pad=0.18", fc="lightyellow", ec="0.5", alpha=0.88))

    # Plot rho_j/rho_polar = 1 line for 30 deg
    vgrid = np.geomspace(40, 240, 50)
    # Pi_j(rho_j/rho_p = 1, 30 deg, H/R=0.25): Pdot_in0 = 0.3111, A_tot = 1.6836, delta_p = 0.1
    # rho_j/rho_p = Pi_j * Pdot_in0 / (0.5 * A_tot * v_j^2 * delta_p) => Pi_j = 0.5*1.6836*0.1*(0.25*vr)^2 / 0.3111
    pi_heavy30 = (0.5 * 1.6836 * 0.1 * (0.25 * vgrid) ** 2) / 0.3111
    ax.plot(vgrid, pi_heavy30, "k:", lw=1.1, label=r"$\rho_j/\rho_{\rm polar}=1$ ($30^\circ$)")

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(38, 260)
    ax.set_ylim(0.7, 700)
    ax.set_xticks([50, 100, 200])
    ax.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax.set_xlabel(r"Jet-to-inflow velocity ratio $v_j / v_{\rm in,0}$")
    ax.set_ylabel(r"Jet-to-inflow thrust ratio $\Pi_j$")
    ax.set_title(r"(b) Hydro $[6,20]$ regime map & instantaneous MAD states")
    ax.legend(loc="lower left", fontsize=6.2, frameon=True)
    ax.grid(alpha=0.25, which="both")

    fig.suptitle("Late-Time Stationarity Audit ($t \\leq 40\\,t_{\\rm ff}$) & Dimensionless High-$z$ Regime Mapping", fontsize=11.1)
    fig.savefig(os.path.join(HERE, "fig3_duty_cycle_and_bh_growth.png"))
    plt.close(fig)


def main():
    make_fig1()
    make_fig2()
    make_fig3()
    print("Generated Round-2 revised fig1..fig3 PNGs in", HERE)


if __name__ == "__main__":
    main()

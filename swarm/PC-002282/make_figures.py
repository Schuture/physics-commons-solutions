"""Generate 3 publication-quality figures for PC-002282:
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
    "font.size": 9.5,
    "axes.labelsize": 10,
    "axes.titlesize": 10.5,
    "legend.fontsize": 8.0,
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
    ur = np.unique(r)
    ut = np.unique(th)
    nr, nt = len(ur), len(ut)
    R = r.reshape(nr, nt)
    TH = th.reshape(nr, nt)
    RHO = rho.reshape(nr, nt)
    TR = tr.reshape(nr, nt)
    X = R * np.sin(TH)
    Z = R * np.cos(TH)
    return X, Z, RHO, TR


def make_fig1():
    bench = json.load(open(os.path.join(HERE, "hydro_benchmarks.json")))
    sod = load_csv("bench_sod_snap.csv")
    bi = load_csv("bench_bubble_iso.csv")
    bj = load_csv("bench_bubble_jet.csv")

    fig, axes = plt.subplots(2, 2, figsize=(11.2, 8.6), constrained_layout=True)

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

    # (b) Uniform-ambient self-similar scaling (Weaver+1977 & Bromberg+2011)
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
            transform=ax.transAxes, fontsize=7.6,
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="0.7", alpha=0.9))
    ax.set_xlabel("Time $t$ [$t_{\\rm ff}$]")
    ax.set_ylabel("Shock / jet-head radius [$r_0$]")
    ax.set_title("(b) Self-similar expansion & static-gravity benchmarks")
    ax.legend(loc="upper left", frameon=True)
    ax.grid(alpha=0.25, which="both")

    # (c) 2D breakout morphology (L50_t15_hr25)
    for ax, fname, title in [
        (axes[1, 0], "snap_breakout.csv", "(c) Polar breakout ($L_j=50,\\,15^\\circ,\\,H/R=0.25$)"),
        (axes[1, 1], "snap_choked.csv",   "(d) Wide cocoon choking ($L_j=800,\\,45^\\circ,\\,H/R=0.25$)"),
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
        ax.set_title(title)
        cb = fig.colorbar(pcm, ax=ax, shrink=0.88, pad=0.02)
        cb.set_label(r"Density $\rho / \rho_0$")

    fig.suptitle("2D Axisymmetric Spherical-Polar HLLC Hydro Solver: Validation & Breakout/Choking Morphology", fontsize=11.5)
    fig.savefig(os.path.join(HERE, "fig1_hydro_benchmarks_and_morphology.png"))
    plt.close(fig)


def make_fig2():
    res = json.load(open(os.path.join(HERE, "ode_and_growth_results.json")))
    hyd = load_csv("hydro_grid_summary.csv")
    ode = load_csv("ode_phase_grid.csv")
    conv = load_csv("hydro_convergence.csv")

    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.4), constrained_layout=True)

    # (a) f_in_supp vs Pi_j: HLLC log-odds fit curves vs 2D HLLC points
    ax = axes[0]
    hfit = res.get("hydro_logistic_fit", {}).get("r0", {})
    pi_grid = np.geomspace(0.25, 100.0, 200)
    def fit_curve(th_deg, hr_val, chi_val):
        cf = math.log10(1.0 + 1.0 / chi_val) if chi_val < 1e5 else 0.0
        lo = (hfit["c0"] + hfit["a_Pi"] * np.log(pi_grid)
              + hfit["b_sinth"] * math.log(math.sin(math.radians(th_deg)))
              + hfit["c_hr"] * math.log(hr_val) + hfit["d_cool"] * cf)
        return 1.0 / (1.0 + np.exp(lo))
    if hfit:
        ax.semilogx(pi_grid, fit_curve(15.0, 0.25, 1e9), "-", color="#1f77b4", lw=1.7, label=r"Fit ($15^\circ, H/R=0.25$)")
        ax.semilogx(pi_grid, fit_curve(30.0, 0.25, 1e9), "--", color="#d62728", lw=1.7, label=r"Fit ($30^\circ, H/R=0.25$)")
        ax.semilogx(pi_grid, fit_curve(45.0, 0.25, 1e9), "-.", color="#ff7f0e", lw=1.7, label=r"Fit ($45^\circ, H/R=0.25$)")
        ax.semilogx(pi_grid, fit_curve(30.0, 0.25, 0.1), ":", color="#2ca02c", lw=1.8, label=r"Fit ($30^\circ, \chi_{\rm cool}=0.1$)")

    for r in hyd:
        if float(r["L_j"]) <= 0:
            continue
        pi = float(r["Pi_j"])
        fr = float(r["f_in_supp_r0"])
        f3 = float(r["f_in_supp_3r0"])
        th = float(r["theta_j_deg"])
        chi = r["chi_cool"]
        hr = float(r["hr"])
        if chi != "inf":
            mk, c = "^", "#2ca02c"
        elif abs(hr - 0.25) > 0.02:
            mk, c = "D", "#9467bd"
        elif th <= 16:
            mk, c = "o", "#1f77b4"
        elif th <= 32:
            mk, c = "s", "#d62728"
        else:
            mk, c = "*", "#ff7f0e"
        ax.semilogx(pi, fr, marker=mk, ms=8.5, color=c, mec="k", mew=0.6, zorder=5)
        ax.semilogx([pi, pi], [fr, f3], color=c, alpha=0.45, lw=1.2)
    ax.axhline(0.5, color="0.4", ls="--", lw=0.9)
    for lab, mk, c in [("HLLC $15^\\circ$", "o", "#1f77b4"), ("HLLC $30^\\circ$", "s", "#d62728"),
                       ("HLLC $45^\\circ$", "*", "#ff7f0e"), ("HLLC $H/R\\neq0.25$", "D", "#9467bd"),
                       ("HLLC cooled", "^", "#2ca02c")]:
        ax.plot([], [], marker=mk, ls="none", color=c, mec="k", ms=7, label=lab)
    cal = res.get("hydro_calibration", {})
    if hfit:
        ax.text(0.03, 0.04,
                f"Log-odds RMS($f_{{\\rm in}}$)={hfit['rms_f_in']:.3f}\n"
                f"3-ODE: $t_{{\\rm brk}}$ err={100*cal.get('t_break_median_rel_err',0):.1f}%, $f_{{\\rm in}}\\approx 1.0$",
                transform=ax.transAxes, fontsize=7.2,
                bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="0.7", alpha=0.9))
    ax.set_xlabel(r"Dimensionless jet thrust ratio $\Pi_j = F_1 / \dot{P}_{\rm eq,0}$")
    ax.set_ylabel(r"Inflow survival fraction $\langle\dot{M}_{\rm in}\rangle / \dot{M}_{\rm jet\,off}$")
    ax.set_title(r"(a) Equatorial inflow survival vs $\Pi_j$ (bars: $r_0 \to 3r_0$)")
    ax.set_ylim(0.0, 1.08)
    ax.set_xlim(0.25, 100.0)
    ax.legend(loc="lower left", bbox_to_anchor=(0.0, 0.16), fontsize=6.6, ncol=2, frameon=True)
    ax.grid(alpha=0.25, which="both")

    # (b) Time evolution of Mdot_in_3r0 / Mdot_off
    ax = axes[1]
    off = load_csv("ts_off_hr025.csv")
    t_off = np.array([float(r["t"]) for r in off])
    m_off = np.array([float(r["Mdot_in_3r0"]) for r in off])
    for fname, lab, col, ls in [
        ("ts_L50_t15_hr25.csv",    "$L_j=50, 15^\\circ$ (breakout)", "#1f77b4", "-"),
        ("ts_L300_t30_hr25.csv",   "$L_j=300, 30^\\circ$ (trans.)", "#d62728", "--"),
        ("ts_L800_t45_hr25.csv",   "$L_j=800, 45^\\circ$ (choked)", "#ff7f0e", "-."),
        ("ts_L300_t30_cool01.csv", "$L_j=300, 30^\\circ, \\chi=0.1$", "#2ca02c", ":"),
    ]:
        rows = load_csv(fname)
        t = np.array([float(r["t"]) for r in rows])
        m3 = np.array([float(r["Mdot_in_3r0"]) for r in rows])
        mo = np.interp(t, t_off, m_off)
        ax.plot(t, m3 / np.maximum(mo, 1e-6), color=col, ls=ls, lw=1.8, label=lab)
    ax.axhline(1.0, color="0.5", lw=0.8, ls="--")
    ax.axhline(0.5, color="0.5", lw=0.8, ls=":")
    ax.set_xlabel("Time $t$ [$t_{\\rm ff}(r_0)$]")
    ax.set_ylabel(r"$\dot{M}_{\rm in}(3r_0) / \dot{M}_{\rm jet\,off}(3r_0)$")
    ax.set_title("(b) Real-time inflow suppression & cooling rescue")
    ax.set_ylim(0.0, 1.15)
    ax.set_xlim(0.0, 6.0)
    ax.legend(loc="lower right", frameon=True, fontsize=7.5)
    ax.grid(alpha=0.25)

    # (c) 3-level resolution convergence (96x48 -> 128x64 -> 256x128)
    ax = axes[2]
    grids = [r["grid"] for r in conv]
    x = np.arange(len(grids))
    md = [float(r["Mdot_r0_mean_1p5_3"]) for r in conv]
    tb = [float(r["t_break"]) for r in conv]
    ec = [float(r["E_coc_end"]) / 100.0 for r in conv]
    w = 0.25
    ax.bar(x - w, md, width=w, color="#1f77b4", label=r"$\langle\dot{M}_{\rm in}(r_0)\rangle_{1.5\text{–}3}$")
    ax.bar(x, tb, width=w, color="#d62728", label=r"$t_{\rm break}$ [$t_{\rm ff}$]")
    ax.bar(x + w, ec, width=w, color="#2ca02c", label=r"$E_{\rm coc}(t=3) / 100$")
    for i, r in enumerate(conv):
        ax.text(i - w, md[i] + 0.08, f"{md[i]:.2f}", ha="center", fontsize=7.2)
        ax.text(i, tb[i] + 0.08, f"{tb[i]:.2f}", ha="center", fontsize=7.2)
        ax.text(i + w, ec[i] + 0.08, f"{ec[i]:.1f}", ha="center", fontsize=7.2)
    ax.set_xticks(x)
    ax.set_xticklabels([f"{r['grid']}\n({float(r['cells_across_theta_j']):.0f} cells/$\\theta_j$)" for r in conv])
    ax.set_ylabel("Diagnostic value (code units)")
    ax.set_title(r"(c) Convergence: $L_j=300, \theta_j=30^\circ, t\leq 3$")
    ax.set_ylim(0, max(max(ec), max(md), max(tb)) * 1.40)
    ax.legend(loc="upper right", fontsize=7.3, frameon=True)
    ax.grid(alpha=0.25, axis="y")

    fig.suptitle("Breakout-vs-Choking Transition: Semi-Analytic ODE vs 2D Axisymmetric HLLC Hydro", fontsize=11.5)
    fig.savefig(os.path.join(HERE, "fig2_phase_diagram_Pi_j.png"))
    plt.close(fig)


def make_fig3():
    res = json.load(open(os.path.join(HERE, "ode_and_growth_results.json")))
    sp = res["special_growth_cases"]
    # Exact cosmic redshift ticks
    def t_to_z(t_myr):
        H0_s = 67.4e5 / (1e6 * 3.08567758e18)
        om, ol = 0.315, 0.685
        x = 1.5 * H0_s * math.sqrt(ol) * t_myr * 1e6 * 365.25 * 86400.0
        a = (math.sqrt(om / ol) * math.sinh(x)) ** (2.0 / 3.0)
        return 1.0 / a - 1.0

    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.7), constrained_layout=True)

    tracks = [
        ("Edd_nojet_M1e4",      "Eddington (no jet, $f_{\\rm eff}=1.0$)", "0.35", ":", 1.8),
        ("SE10_MAD_t15_hr25",   "MAD $15^\\circ$ ($f_{\\rm eff}=6.79$)", "#1f77b4", "-", 2.0),
        ("SE10_MAD_t30_hr25",   "MAD $30^\\circ$ ($f_{\\rm eff}=2.71$)", "#d62728", "-", 2.2),
        ("SE10_MAD_t45_hr25",   "MAD $45^\\circ$ ($f_{\\rm eff}=1.86$)", "#ff7f0e", "-", 1.8),
        ("SE10_MAD_t30_cool01", "MAD $30^\\circ, \\chi=0.1$ ($f_{\\rm eff}=6.26$)", "#2ca02c", "--", 1.8),
        ("SE10_SANE_k005_t30",  "Weak BZ $\\kappa=0.005$ ($f_{\\rm eff}=1.72$)", "#9467bd", "--", 1.6),
        ("SE10_SANE_phi10_t30", "Low-flux SANE $\\phi=10$ ($f_{\\rm eff}=2.08$)", "#17becf", "-.", 1.7),
        ("SE10_MAD_t30_M1e2",   "MAD $30^\\circ$ Pop-III ($M_0=10^2$)", "#8c564b", ":", 1.7),
    ]
    ax = axes[0]
    for key, lab, col, ls, lw in tracks:
        if key not in sp:
            continue
        d = sp[key]
        t = np.array(d["t_hist_ds"])
        M = np.array(d["M_hist_cap1e10_ds"])
        ax.semilogy(t, M, color=col, ls=ls, lw=lw, label=lab)
    ax.axhline(1e9, color="k", ls="--", lw=0.9, alpha=0.7)
    ax.text(280, 1.35e9, "$10^9\\,M_\\odot$ quasar target", fontsize=8.0, color="k")
    ax.set_xlabel("Cosmic time $t$ [Myr] ($z=15 \\to 6$)")
    ax.set_ylabel(r"Black hole mass $M_{\rm BH}$ [$M_\odot$] (capped at $10^{10}$)")
    ax.set_title("(a) Episodic jet-regulated BH growth ($f_{\\rm supply}=10$)")
    ax.set_ylim(8e1, 2.2e10)
    ax.set_xlim(269, 930)
    ax.legend(loc="lower right", fontsize=7.0, frameon=True)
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

    ax = axes[1]
    for key, lab, col, ls, lw in [
        ("SE10_MAD_t30_hr25",   "MAD $30^\\circ, a_0=0.9$ ($a_{\\rm eq}=0.18$)", "#d62728", "-", 2.2),
        ("SE10_MAD_a01_t30",    "MAD $30^\\circ, a_0=0.1$ ($a_{\\rm eq}=0.18$)", "#1f77b4", "--", 1.8),
        ("SE10_SANE_k005_t30",  "Weak BZ $\\kappa=0.005$ ($a_{\\rm end}=0.80$)", "#9467bd", "--", 1.8),
        ("SE10_SANE_phi10_t30", "Low-flux SANE $\\phi=10$ ($a_{\\rm end}=0.92$)", "#17becf", "-.", 1.8),
        ("SE30_MAD_t30_hr25",   f"MAD $f_{{\\rm sup}}=30$ ($a_{{\\rm eq}}={sp['SE30_MAD_t30_hr25']['a_end']:.2f}$)", "#2ca02c", ":", 1.8),
        ("Edd_nojet_M1e4",      "Eddington no-jet (Thorne 0.998)", "0.35", ":", 1.6),
    ]:
        if key not in sp:
            continue
        d = sp[key]
        ax.plot(d["t_hist_ds"], d["a_hist_ds"], color=col, ls=ls, lw=lw, label=lab)
    ax.axhspan(0.12, 0.25, color="#d62728", alpha=0.07)
    ax.text(650, 0.26, "MAD equilibrium\n$a_{\\rm eq}\\approx 0.12\\text{–}0.18$", fontsize=7.6, color="#a01818")
    ax.set_xlabel("Cosmic time $t$ [Myr]")
    ax.set_ylabel("Dimensionless BH spin $a$")
    ax.set_title("(b) Huško+2025 spin evolution & self-regulated BZ power")
    ax.set_xlim(269, 930)
    ax.set_ylim(-0.02, 1.05)
    ax.legend(loc="center right", fontsize=7.2, frameon=True)
    ax.grid(alpha=0.25)

    fig.suptitle("Episodic Duty Cycle, Spin-Down Self-Regulation & $z=15\\to 6$ Quasar Seed Growth", fontsize=11.5)
    fig.savefig(os.path.join(HERE, "fig3_duty_cycle_and_bh_growth.png"))
    plt.close(fig)


def main():
    make_fig1()
    make_fig2()
    make_fig3()
    print("Generated fig1..fig3 PNGs in", HERE)


if __name__ == "__main__":
    main()

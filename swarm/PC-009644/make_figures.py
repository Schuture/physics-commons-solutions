#!/usr/bin/env python3
"""Generate publication-quality summary figures for PC-009644 from saved JSON/NPZ."""
import json
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import theory
from verify_claims import readout, late_step_model

from project_paths import RESULTS as RES, FIGURES as FIG

os.makedirs(FIG, exist_ok=True)

plt.rcParams.update({
    "font.size": 9.5, "axes.labelsize": 10, "axes.titlesize": 10.5,
    "legend.fontsize": 8, "figure.dpi": 160, "axes.grid": True, "grid.alpha": 0.25,
})


def mean_se(vals):
    v = np.array([x for x in vals if x is not None and np.isfinite(x)], dtype=float)
    if len(v) == 0:
        return np.nan, np.nan
    return float(v.mean()), float(v.std(ddof=1) / np.sqrt(len(v))) if len(v) > 1 else 0.0


def main():
    A = json.load(open(os.path.join(RES, "partA_msweep.json")))
    B = json.load(open(os.path.join(RES, "partB_controls.json")))
    C = json.load(open(os.path.join(RES, "partC_convergence.json")))
    D_path = os.path.join(RES, "partD_lif2d.json")
    D = json.load(open(D_path)) if os.path.exists(D_path) else None

    ms = sorted(list({r["meta"]["m_target"] for r in A}))
    by_m = {m: [r for r in A if r["meta"]["m_target"] == m] for m in ms}

    # --- FIGURE 1: The Overlap Reversal & Filter-Pole Theorem ---
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.0))

    # 1a: MR[1..30] vs m_true across modalities
    ax = axes[0]
    ax.plot([0.84, 1.0], [0.84, 1.0], "k--", lw=1.2, label="Identity ($\\hat{m}=m$)")
    ms_nz = [m for m in ms if m > 0]
    curves = [
        ("Population spikes", lambda r: r["spikes"]["pop_A"]["mr_m_30"], "#111111", "o-"),
        ("64 random spikes", lambda r: r["spikes"]["sub_64"]["mr_m_30"], "#1f77b4", "s-"),
        ("Unfiltered disjoint tiles", lambda r: r["lfp_cont"]["no_overlap"]["none"]["mr_m_30"], "#2ca02c", "^-"),
        ("Unfiltered $1/r$", lambda r: r["lfp_cont"]["unscreened_1r"]["none"]["mr_m_30"], "#d62728", "D-"),
        ("$1/r$ + 20 ms low-pass", lambda r: r["lfp_cont"]["unscreened_1r"]["syn_20"]["mr_m_30"], "#ff7f0e", "v--"),
        ("$1/r$ + 4–40 Hz", lambda r: r["lfp_cont"]["unscreened_1r"]["bp_4_40"]["mr_m_30"], "#9467bd", "x:"),
    ]
    for lbl, fn, col, fmt in curves:
        ys, es = zip(*[mean_se([fn(r) for r in by_m[m]]) for m in ms_nz])
        ax.errorbar(ms_nz, ys, yerr=es, fmt=fmt, color=col, ms=4.5, lw=1.4, label=lbl, capsize=2)
    ax.set_xlabel("True branching ratio $m$")
    ax.set_ylabel("Estimated $\\hat{m}_{\\mathrm{MR}}$ (lags 2–60 ms)")
    ax.set_title("A. Continuous MR estimator across modalities")
    ax.set_xlim(0.84, 1.002)
    ax.set_ylim(0.71, 1.005)
    ax.legend(loc="lower right", frameon=False, fontsize=7.1)

    # 1b: Overlap reversal at m=0.95 vs lambda/dE: continuous MR vs thresholded LFP avalanche alpha
    ax = axes[1]
    klist = ["no_overlap", "screened_0.20", "screened_0.50", "screened_1.00", "screened_2.00", "unscreened_1r"]
    x_pos = np.arange(len(klist))
    x_lbl = ["none\n(tile)", "$\\lambda=0.2$", "$\\lambda=0.5$", "$\\lambda=1.0$", "$\\lambda=2.0$", "$1/r$\n($\\infty$)"]
    mr_y, mr_e = zip(*[mean_se([r["lfp_cont"][k]["none"]["mr_m_30"] for r in by_m[0.95]]) for k in klist])
    mr_th = [mean_se([r["lfp_cont"][k]["none"]["th_mr_30"] for r in by_m[0.95]])[0] for k in klist]
    ax.errorbar(x_pos, mr_y, yerr=mr_e, fmt="o-", color="#1f77b4", lw=1.8, ms=6, label="Cont. LFP $\\hat{m}_{\\mathrm{MR}}$ (sim)")
    ax.plot(x_pos, mr_th, "--", color="#1f77b4", lw=1.2, alpha=0.8, label="Linear theory (Thm. 2)")
    ax.axhline(0.95, color="k", ls=":", lw=1.0, label="True $m=0.95$")
    ax.set_xticks(x_pos); ax.set_xticklabels(x_lbl, fontsize=8)
    ax.set_ylabel("Continuous LFP $\\hat{m}_{\\mathrm{MR}}$", color="#1f77b4")
    ax.set_ylim(0.925, 0.960)
    ax2 = ax.twinx()
    al_y, al_e = zip(*[mean_se([r["lfp_thr"][k]["bp_0.1_200__peak_exc__3.0__4ms"]["alpha"] for r in by_m[0.95]]) for k in klist])
    ax2.errorbar(x_pos, al_y, yerr=al_e, fmt="s-", color="#d62728", lw=1.8, ms=5.5, label="Thr. LFP $\\alpha$ (sim)")
    ax2.axhline(1.5, color="#d62728", ls=":", lw=1.0, alpha=0.7)
    ax2.set_ylabel("Thresholded LFP avalanche $\\alpha$ (bp 0.1–200, 3 SD)", color="#d62728")
    ax2.set_ylim(1.2, 2.2)
    ax2.grid(False)
    ax.set_title("B. Spatial weighting ($m=0.95$, $\\lambda$ in mm)")
    lines1, lab1 = ax.get_legend_handles_labels()
    lines2, lab2 = ax2.get_legend_handles_labels()
    ax.legend(lines1 + lines2, lab1 + lab2, loc="upper left", fontsize=7.2, frameon=False)

    # 1c: Exact filter-pole theorem: lag-resolved m_eff(k) for syn_20
    ax = axes[2]
    ks = np.arange(0, 60)
    for m_v, col in [(0.00, "#7f7f7f"), (0.90, "#2ca02c"), (0.95, "#1f77b4"), (0.99, "#d62728")]:
        a = np.exp(-2.0 / 20.0)
        r = theory.ar1_exp_filter_acf(ks, m_v, a)
        r = r / r[0]
        meff = r[1:] / r[:-1]
        ax.plot(ks[:-1] * 2.0, meff, color=col, lw=1.8, label=f"$m={m_v:.2f}$ (asymp={max(m_v,a):.3f})")
        ax.axhline(max(m_v, a), color=col, ls=":", lw=0.9, alpha=0.7)
    ax.axhline(np.exp(-2.0 / 20.0), color="k", ls="--", lw=1.0, label="Syn. pole $a=0.905$")
    ax.set_xlabel("Lag $k\\,\\delta t$ (ms)")
    ax.set_ylabel("Instantaneous $m_{\\mathrm{eff}}(k) = r_Y(k+1)/r_Y(k)$")
    ax.set_title("C. Filter-pole upward bias (Thm. 2, $\\tau_s=20$ ms)")
    ax.set_ylim(0.865, 1.005)
    ax.legend(loc="lower left", ncols=2, fontsize=6.8, frameon=False, columnspacing=0.8, handlelength=1.1)

    plt.tight_layout()
    plt.savefig(os.path.join(FIG, "fig1_overlap_reversal_and_mr.png"))
    plt.close()

    # Figure 2. DCC must be computed within a run before averaging.
    fig, axarr = plt.subplots(2, 2, figsize=(10.8, 7.5), layout="constrained")
    ax_a, ax_b, ax_c, ax_d = axarr.flat
    xp = np.arange(len(ms))
    xl = [f"{m:g}" if m > 0 else "0" for m in ms]
    base = "bp_0.1_200__peak_exc__3.0__4ms"
    grid, tile, screened, field = "#222630", "#007e68", "#4266af", "#c34220"
    series = [
        ("64 grid spikes", lambda r: r["spikes"]["raster64_grid"]["aval_4ms"], grid, "o-"),
        ("Disjoint tiles", lambda r: r["lfp_thr"]["no_overlap"][base], tile, "^-"),
        (r"Screened $1/r$ ($\lambda=0.5$ mm)", lambda r: r["lfp_thr"]["screened_0.50"][base], screened, "s-"),
        ("Overlapping $1/r$", lambda r: r["lfp_thr"]["unscreened_1r"][base], field, "D-"),
    ]

    def seed_bars(ax, key, curves):
        for label, get, color, fmt in curves:
            stats = [mean_se([get(r)[key] for r in by_m[m]]) for m in ms]
            ys, es = zip(*stats)
            ax.errorbar(xp, ys, yerr=es, fmt=fmt, color=color, ms=5.0,
                        lw=1.6, label=label, capsize=2.5, elinewidth=1.1)
        ax.set_xticks(xp, xl)
        ax.set_xlim(-0.35, len(ms) - 0.65)
        ax.set_xlabel("Branching ratio $m$")

    seed_bars(ax_a, "alpha", series)
    ax_a.axhline(1.5, color="#69707a", ls=":", lw=1.25, label=r"Reference $\alpha=1.5$")
    ax_a.set_ylabel(r"Size exponent $\alpha$")
    ax_a.set_title("A   Avalanche sizes", loc="left", fontweight="bold")
    ax_a.set_ylim(0, 3.95)
    ax_a.legend(loc="upper right", frameon=False)

    seed_bars(ax_b, "dcc", series)
    ax_b.set_ylabel(r"DCC $= |(\tau-1)/(\alpha-1)-\gamma_{\rm fit}|$")
    ax_b.set_title("B   Size–duration mismatch", loc="left", fontweight="bold")
    ax_b.set_ylim(0, 2.4)
    ax_b.legend(loc="upper right", frameon=False)
    ax_b.text(0.19, 0.69, "Tile DCC unavailable\nat $m=0$ and $0.85$",
              transform=ax_b.transAxes, color=tile, va="top", fontsize=8)

    curves = [
        ("Population spikes", lambda r: r["spikes"]["pop_A"], grid, "o-"),
        ("64 grid spikes", lambda r: r["spikes"]["raster64_grid"], screened, "s-"),
        ("Unfiltered $1/r$", lambda r: r["lfp_cont"]["unscreened_1r"]["none"], field, "D-"),
        ("$1/r$ + 20 ms low-pass", lambda r: r["lfp_cont"]["unscreened_1r"]["syn_20"], "#c47905", "v--"),
        ("$1/r$ + 4–40 Hz", lambda r: r["lfp_cont"]["unscreened_1r"]["bp_4_40"], "#78519b", "x:"),
        ("$1/r$ events", lambda r: r["lfp_thr"]["unscreened_1r"][base]["second_order"], tile, "^-"),
    ]
    seed_bars(ax_c, "dfa_long", curves)
    ax_c.axhline(0.5, color="#69707a", ls=":", lw=1.25)
    ax_c.set_title("C   Detrended fluctuation analysis", loc="left", fontweight="bold")
    ax_c.set_ylabel("DFA exponent (158 ms to 3.06 s)")
    ax_c.set_ylim(0, 1.4)
    ax_c.legend(frameon=False, loc="upper left")

    # The close-up retains individual seed values and the pairing by seed.
    zoom_ms = [m for m in ms if m >= 0.95]
    zx = np.arange(len(zoom_ms))
    for i, m in enumerate(zoom_ms):
        for r in by_m[m]:
            pair = [get(r)["dcc"] for _, get, _, _ in series[:2]]
            ax_d.plot([i - 0.09, i + 0.09], pair, color="#b3b9bf", lw=1.0, zorder=1)
    for j, (label, get, color, fmt) in enumerate(series[:2]):
        x = zx + (2 * j - 1) * 0.09
        for i, m in enumerate(zoom_ms):
            vals = [get(r)["dcc"] for r in by_m[m]]
            ax_d.scatter([x[i]] * len(vals), vals, marker=fmt[0], s=26, edgecolor=color,
                         facecolor="white", zorder=3)
        ys = [np.mean([get(r)["dcc"] for r in by_m[m]]) for m in zoom_ms]
        ax_d.plot(x + (2 * j - 1) * 0.09, ys, fmt[0], ms=7.5, color=color, label=label, zorder=4)
    ax_d.set_xticks(zx, [f"{m:g}" for m in zoom_ms])
    ax_d.set_xlim(-0.48, len(zoom_ms) - 0.52)
    ax_d.set_ylim(0, 0.28)
    ax_d.set_xlabel("Branching ratio $m$")
    ax_d.set_ylabel("DCC")
    ax_d.set_title("D   Grid spikes and disjoint tiles at high $m$", loc="left", fontweight="bold")
    ax_d.legend(loc="upper right", frameon=False)
    ax_d.text(0.41, 0.68, "Open markers pair each seed\nFilled markers show means",
              transform=ax_d.transAxes, ha="left", va="center", fontsize=8.5, color="#474b52")
    for ax in axarr.flat:
        ax.spines[["right", "top"]].set_visible(False)
        ax.grid(False, axis="x")
        ax.set_axisbelow(True)
    fig.savefig(os.path.join(FIG, "fig2_avalanches_crackling_dfa.png"))
    plt.close(fig)

    # Figure 3. Single trace illustration vs separate response benchmarks.
    E = json.load(open(os.path.join(RES, "partE_followup.json")))
    e1 = E["high_snr_perturb"]
    fig, axes = plt.subplots(2, 2, figsize=(10.8, 7.6), layout="constrained")
    a, b, c, d = axes.flat
    r0 = next(r for r in by_m[0.95] if r["meta"]["seed"] == 41)
    with np.load(os.path.join(RES, "traces_m0.950.npz")) as tr:
        obs = tr["p_glob_A"]
    meta = r0["meta"]
    pre, on, dt = meta["T_pre"], meta["T_on"], meta["dt_ms"]
    steps = np.arange(len(obs)) - pre + 1
    t = (steps - 1) * dt
    a.axvspan(0, dt * on, color="#b5c4d1", alpha=.24)
    a.plot(t, obs / obs[:pre].mean() - 1, color=grid, lw=1.25, alpha=.88,
           label="Population response")
    curves = [
        ("64 random spikes", "sub_64", screened, "-.", "s"),
        (r"Unfiltered $1/r$", "none", field, "-", "D"),
        (r"$1/r$ + 20 ms low-pass", "syn_20", "#bc7402", "--", "v"),
        (r"$1/r$ + 4–40 Hz", "bp_4_40", "#78519b", ":", "x"),
    ]
    nominal = np.array([r["tau_true"] for r in e1])
    b.plot(nominal, nominal, ls="--", lw=1.1, color="#747983", label="Nominal time")
    b.scatter(nominal, [r["pop_A"]["tau_rel"] for r in e1], color=grid, s=35,
              label="Population response", zorder=4)
    for label, key, color, line, marker in curves:
        # Panel A uses just the seed providing the plotted trace. Panel B
        # transforms the seed-mean MR estimate, as in the MAPE calculation.
        m0 = readout(r0, key)["mr_m_30"]
        predicted = meta["dh_glob"] / meta["s_bar"] * (1 - m0**steps.clip(0, on)) / (1 - m0)
        predicted *= m0**((steps - on).clip(min=0))
        a.plot(t, predicted, color=color, ls=line, lw=1.65, label=label)
        means = [np.mean([readout(r, key)["mr_m_30"] for r in by_m[row["m"]]]) for row in e1]
        b.plot(nominal, -dt / np.log(means), ls=line, marker=marker, color=color,
               ms=5, lw=1.5, label=label)
    a.set_title(r"A   Example step at $m=0.95$ (Part A)", loc="left", fontweight="bold")
    a.set_xlabel("Time from step onset (ms)")
    a.set_ylabel(r"Relative population change $\Delta A/A_0$")
    a.set_ylim(-.07, .39)
    a.legend(loc="upper left", ncols=2, frameon=False, fontsize=8)
    b.set_title("B   Relaxation after the step (E1)", loc="left", fontweight="bold")
    b.set_xscale("log")
    b.set_yscale("log")
    b.set_xlabel(r"Nominal $-\delta t/\log m$ (ms)")
    b.set_ylabel("Measured or predicted time (ms)")
    b.set_ylim(5, 620)
    for setter, vals in [(b.set_xticks, [10, 20, 50, 100, 200, 400]),
                         (b.set_yticks, [5, 10, 20, 50, 100, 200, 500])]:
        setter(vals, [str(v) for v in vals])
    b.legend(loc="upper left", frameon=False, fontsize=7.6)

    # Retain the sign of every late-step gain. The bandpass reference can
    # be tiny, so its ratios are displayed separately from the other gains.
    ix = np.arange(len(e1))
    ref = next(r for r in e1 if r["m"] == 0.9)
    c.plot(ix, late_step_model(e1), "--", color="#525861", lw=1.4, label="Finite-step model")
    for panel, key, label, color, fmt in [
        (c, "pop_A", "Population response", grid, "o-"),
        (c, "lfp_1r_none", r"Unfiltered $1/r$", field, "D-"),
        (c, "lfp_1r_syn20", r"$1/r$ + 20 ms low-pass", "#bc7402", "v--"),
        (d, "lfp_1r_bp1", r"$1/r$ + causal 1–100 Hz", tile, "^-"),
        (d, "lfp_1r_bp4", r"$1/r$ + causal 4–40 Hz", "#78519b", "s-"),
    ]:
        ratios = [r[key]["chi_late"] / ref[key]["chi_late"] for r in e1]
        panel.plot(ix, ratios, fmt, color=color, lw=1.45, ms=5.5, label=label)
    c.set_title("C   Late-step gain (E1)", loc="left", fontweight="bold")
    c.set_yscale("log")
    c.set_yticks([0.5, 1, 2, 5, 10, 20], ["0.5", "1", "2", "5", "10", "20"])
    c.set_ylim(0.48, 24)
    d.set_title("D   Late-step ratios with causal bandpasses (E1)", loc="left", fontweight="bold")
    d.axhline(0, color="#6d7178", lw=1.1, ls=":")
    d.set_yscale("symlog", linthresh=1)
    d.set_ylim(-60, 40)
    d.set_yticks([-40, -10, -2, -1, 0, 1, 2, 10, 40], ["−40", "−10", "−2", "−1", "0", "1", "2", "10", "40"])
    for ax in [c, d]:
        ax.set_xticks(ix, [f"{r['m']:g}" for r in e1])
        ax.set_xlabel("Branching ratio $m$")
        ax.set_ylabel(r"Ratio to late-step gain at $m=0.90$")
        ax.legend(loc="upper left", frameon=False)
    for ax in axes.flat:
        ax.spines[["right", "top"]].set_visible(False)
        ax.grid(False, axis="x")
        ax.set_axisbelow(True)
    fig.savefig(os.path.join(FIG, "fig3_perturbation_and_susceptibility.png"))
    plt.close(fig)

    # --- FIGURE 4: Convergence (L, T, dt) & Cross-Model E/I LIF Check ---
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.0))

    # 4a: System size L convergence at m=0.95 & 0.99
    ax = axes[0]
    L_rows = C["L_conv"]
    for m_v, col in [(0.95, "#1f77b4"), (0.99, "#d62728")]:
        sub = sorted([r for r in L_rows if abs(r["meta"]["m_target"] - m_v) < 1e-4], key=lambda r: r["meta"]["L_mm"])
        Ls = [r["meta"]["L_mm"] for r in sub]
        ax.plot(Ls, [r["lfp_cont"]["unscreened_1r"]["none"]["mr_m_30"] for r in sub], "o-", color=col, lw=1.6, label=f"LFP $1/r$ $\\hat{{m}}_{{\\mathrm{{MR}}}}$ ($m={m_v}$)")
        ax.plot(Ls, [r["spikes"]["sub_64"]["mr_m_30"] for r in sub], "s--", color=col, lw=1.2, alpha=0.7, label=f"64 random spikes $\\hat{{m}}_{{\\mathrm{{MR}}}}$ ($m={m_v}$)")
        ax.axhline(m_v, color=col, ls=":", lw=0.9)
    ax.set_xticks(Ls)
    ax.set_xlabel("System linear size $L$ (mm)")
    ax.set_ylabel("Estimated $\\hat{m}_{\\mathrm{MR}}$")
    ax.set_title("A. System size ($L=10\\to 60$ mm)")
    ax.set_ylim(0.77, 1.005)
    ax.legend(fontsize=6.8, frameon=True, loc="lower left")

    # 4b: dt convergence (physical tau_net = 40 ms, tau_syn = 20 ms)
    ax = axes[1]
    dt_rows = sorted(C["dt_conv"], key=lambda r: r["dt_ms"])
    dts = [r["dt_ms"] for r in dt_rows]
    ax.plot(dts, [r["pop_tau_ms"] for r in dt_rows], "ko-", label="pop_A $\\hat{\\tau}$")
    ax.plot(dts, [r["lfp1r_none_tau_ms"] for r in dt_rows], "D-", color="#d62728", label="LFP $1/r$ unfilt. $\\hat{\\tau}$")
    ax.plot(dts, [r["lfp1r_syn20_tau_ms"] for r in dt_rows], "v-", color="#ff7f0e", label="LFP $1/r$ syn 20 (sim)")
    ax.plot(dts, [r["th_lfp1r_syn20_tau_ms"] for r in dt_rows], "--", color="#ff7f0e", label="LFP $1/r$ syn 20 (Thm. 2)")
    ax.axhline(40.0, color="k", ls=":", lw=1.0, label="True $\\tau_{\\mathrm{net}}=40$ ms")
    ax.set_xticks(dts)
    ax.set_xlabel("Simulation step $\\delta t$ (ms)")
    ax.set_ylabel("Inferred timescale $\\hat{\\tau}$ (ms)")
    ax.set_title("B. Simulation step ($\\tau_{\\mathrm{net}}=40$ ms)")
    ax.legend(fontsize=7.2, frameon=True)

    # 4c: E/I LIF cross-model check (if available)
    ax = axes[2]
    if D is not None:
        tags = [r["tag"] for r in D if "dt025" not in r["tag"]]
        rows = [r for r in D if "dt025" not in r["tag"]]
        xp = np.arange(len(rows))
        ax.plot(xp, [r["spikes"]["pop_A"]["mr_m_30"] for r in rows], "ko-", label="Population spikes")
        ax.plot(xp, [r["spikes"]["sub_64"]["mr_m_30"] for r in rows], "s-", color="#1f77b4", label="64 random spikes")
        ax.plot(xp, [r["lfp_cont"]["spike_lfp"]["unscreened_1r"]["none"]["mr_m_30"] for r in rows], "D-", color="#d62728", label="Spike-LFP $1/r$")
        ax.plot(xp, [r["lfp_cont"]["abs_curr"]["unscreened_1r"]["none"]["mr_m_30"] for r in rows], "v--", color="#ff7f0e", label="$|I_E|+|I_I|$ LFP $1/r$")
        ax.plot(xp, [r["lfp_cont"]["net_curr"]["unscreened_1r"]["none"]["mr_m_30"] for r in rows], "^:", color="#9467bd", label="$I_E-|I_I|$ LFP $1/r$")
        ax.set_xticks(xp); ax.set_xticklabels([t.replace("_", "\n") for t in tags], fontsize=7)
        ax.set_ylabel("Estimated $\\hat{m}_{\\mathrm{MR}}$ (2–60 ms)")
        ax.set_title("C. E/I LIF readouts")
        ax.legend(fontsize=6.8, frameon=True)
    else:
        ax.text(0.5, 0.5, "LIF data pending", ha="center", va="center")

    plt.tight_layout()
    plt.savefig(os.path.join(FIG, "fig4_convergence_and_lif.png"))
    plt.close()

    # Figure 5. Separate the single-mode statement from finite-record errors.
    if E is not None:
        E2 = E["thm2b_xcorr"]
        fig, axes = plt.subplots(2, 2, figsize=(10.8, 7.1), layout="constrained",
                                 gridspec_kw={"height_ratios": [1.15, 1]})
        mvals = np.array([r["m"] for r in E2])
        x = np.arange(len(mvals))
        readings = [("pop_A", "Population", "#235ba3", "o"),
                    ("raster64", "64 grid", "#007e68", "s"),
                    ("sub_640", "640 random", "#c34220", "D")]
        for j, (key, title) in enumerate([("syn_40", "40 ms low-pass"),
                                         ("bp_causal_4_40", "Causal 4–40 Hz bandpass")]):
            ax = axes[0, j]
            err = axes[1, j]
            ax.plot(x, mvals, "--", lw=1.5, color="#161b22", label="True $m$")
            ax.plot(x, [r[key]["lfp_auto_mr30"] for r in E2], "v-", color="#b57b04",
                    ms=5.5, lw=1.5, label="Field autocorrelation")
            ax.plot(x, [r[key]["pop_A"]["mr_pos"] for r in E2], "^:", color="#774b9e",
                    ms=5.5, lw=1.5, label="Population, positive lag")
            for i, (source, label, color, marker) in enumerate(readings):
                estimates = np.array([r[key][source]["mr_neg"] for r in E2])
                delta = np.abs(estimates - mvals)
                ax.plot(x, estimates, color=color, marker=marker, ms=5.5, lw=1.4,
                        label=label + ", negative lag")
                err.bar(x + (i - 1) * 0.25, delta, width=0.23, label=label, color=color)
            if j:
                worst = int(np.argmax(delta))  # last series is sub_640
                err.annotate(f"{delta[worst]:.5f}", (x[worst] + 0.25, delta[worst]),
                             xytext=(0, 4), textcoords="offset points", ha="center",
                             color=color, fontsize=9, fontweight="bold")
            for panel in (ax, err):
                panel.set_xticks(x, [f"{m:g}" for m in mvals])
                panel.set_xlim(-0.45, len(mvals) - 0.55)
                panel.spines[["right", "top"]].set_visible(False)
                panel.grid(False, axis="x")
                panel.set_axisbelow(True)
            ax.set_title(("A" if j == 0 else "B") + "   " + title,
                         loc="left", fontweight="bold")
            ax.set_ylabel(r"Estimated $\hat m$ (2–60 ms)")
            ax.set_ylim(-0.04, 1.05)
            ax.legend(fontsize=8, loc="lower right", frameon=False)
            err.set_title(("C" if j == 0 else "D") + "   Negative-lag errors",
                          loc="left", fontweight="bold")
            err.set_ylabel(r"Absolute error $|\hat m-m|$")
            err.set_xlabel("Branching ratio $m$")
            err.set_ylim(0, 0.032)
            err.legend(fontsize=8, frameon=False, loc="upper left")
        fig.savefig(os.path.join(FIG, "fig5_theorem2b_xcorr.png"))
        plt.close(fig)

    print("Saved 5 figures to", FIG)


if __name__ == "__main__":
    main()

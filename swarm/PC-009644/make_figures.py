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

RES = os.path.abspath("submission/PC-009644/results")
FIG = os.path.abspath("submission/PC-009644/figures")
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
        ("pop_A ($f=1$)", lambda r: r["spikes"]["pop_A"]["mr_m_30"], "#111111", "o-"),
        ("Spikes $f=0.0016$ (64)", lambda r: r["spikes"]["sub_64"]["mr_m_30"], "#1f77b4", "s-"),
        ("LFP no-overlap (unfilt.)", lambda r: r["lfp_cont"]["no_overlap"]["none"]["mr_m_30"], "#2ca02c", "^-"),
        ("LFP $1/r$ (unfilt.)", lambda r: r["lfp_cont"]["unscreened_1r"]["none"]["mr_m_30"], "#d62728", "D-"),
        ("LFP $1/r$ + syn 20 ms", lambda r: r["lfp_cont"]["unscreened_1r"]["syn_20"]["mr_m_30"], "#ff7f0e", "v--"),
        ("LFP $1/r$ + bp 4–40 Hz", lambda r: r["lfp_cont"]["unscreened_1r"]["bp_4_40"]["mr_m_30"], "#9467bd", "x:"),
    ]
    for lbl, fn, col, fmt in curves:
        ys, es = zip(*[mean_se([fn(r) for r in by_m[m]]) for m in ms_nz])
        ax.errorbar(ms_nz, ys, yerr=es, fmt=fmt, color=col, ms=4.5, lw=1.4, label=lbl, capsize=2)
    ax.set_xlabel("True branching ratio $m$")
    ax.set_ylabel("Estimated $\\hat{m}_{\\mathrm{MR}}$ (lags 2–60 ms)")
    ax.set_title("A. Continuous MR estimator across modalities")
    ax.set_xlim(0.84, 1.002)
    ax.set_ylim(0.71, 1.005)
    ax.legend(loc="lower right", frameon=True)

    # 1b: Overlap reversal at m=0.95 vs lambda/dE: continuous MR vs thresholded LFP avalanche alpha
    ax = axes[1]
    klist = ["no_overlap", "screened_0.20", "screened_0.50", "screened_1.00", "screened_2.00", "unscreened_1r"]
    x_pos = np.arange(len(klist))
    x_lbl = ["none\n(tile)", "$\\lambda=0.2$", "$\\lambda=0.5$", "$\\lambda=1.0$", "$\\lambda=2.0$", "$1/r$\n($\\infty$)"]
    mr_y, mr_e = zip(*[mean_se([r["lfp_cont"][k]["none"]["mr_m_30"] for r in by_m[0.95]]) for k in klist])
    mr_th = [mean_se([r["lfp_cont"][k]["none"]["th_mr_30"] for r in by_m[0.95]])[0] for k in klist]
    ax.errorbar(x_pos, mr_y, yerr=mr_e, fmt="o-", color="#1f77b4", lw=1.8, ms=6, label="Cont. LFP $\\hat{m}_{\\mathrm{MR}}$ (sim)")
    ax.plot(x_pos, mr_th, "--", color="#1f77b4", lw=1.2, alpha=0.8, label="Exact theory (Thm. 2)")
    ax.axhline(0.95, color="k", ls=":", lw=1.0, label="True $m=0.95$")
    ax.set_xticks(x_pos); ax.set_xticklabels(x_lbl, fontsize=8)
    ax.set_ylabel("Continuous LFP $\\hat{m}_{\\mathrm{MR}}$", color="#1f77b4")
    ax.set_ylim(0.925, 0.955)
    ax2 = ax.twinx()
    al_y, al_e = zip(*[mean_se([r["lfp_thr"][k]["bp_0.1_200__peak_exc__3.0__4ms"]["alpha"] for r in by_m[0.95]]) for k in klist])
    ax2.errorbar(x_pos, al_y, yerr=al_e, fmt="s-", color="#d62728", lw=1.8, ms=5.5, label="Thr. LFP $\\alpha$ (sim)")
    ax2.axhline(1.5, color="#d62728", ls=":", lw=1.0, alpha=0.7)
    ax2.set_ylabel("Thresholded LFP avalanche $\\alpha$ (bp 0.1–200, 3 SD)", color="#d62728")
    ax2.set_ylim(1.2, 2.2)
    ax2.grid(False)
    ax.set_title("B. Opposite overlap effect ($m=0.95$)")
    lines1, lab1 = ax.get_legend_handles_labels()
    lines2, lab2 = ax2.get_legend_handles_labels()
    ax.legend(lines1 + lines2, lab1 + lab2, loc="upper left", fontsize=7.2, frameon=True)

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
    ax.set_ylim(0.88, 1.005)
    ax.legend(loc="lower right", fontsize=7.5, frameon=True)

    plt.tight_layout()
    plt.savefig(os.path.join(FIG, "fig1_overlap_reversal_and_mr.png"))
    plt.close()

    # --- FIGURE 2: Avalanche Exponents, Crackling Noise, DFA & Poisson Null ---
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.0))

    # 2a: alpha vs m for spikes vs thresholded LFP (including m=0 Poisson null!)
    ax = axes[0]
    xp = np.arange(len(ms))
    xl = [f"{m:.3f}".rstrip("0").rstrip(".") if m > 0 else "0\n(Poisson)" for m in ms]
    for lbl, fn, col, fmt in [
        ("Spikes 64 (grid)", lambda r: r["spikes"]["raster64_grid"]["aval_4ms"]["alpha"], "#111111", "o-"),
        ("LFP no-overlap (3 SD)", lambda r: r["lfp_thr"]["no_overlap"]["bp_0.1_200__peak_exc__3.0__4ms"]["alpha"], "#2ca02c", "^-"),
        ("LFP $\\lambda=0.5$ mm (3 SD)", lambda r: r["lfp_thr"]["screened_0.50"]["bp_0.1_200__peak_exc__3.0__4ms"]["alpha"], "#1f77b4", "s-"),
        ("LFP $1/r$ (3 SD, bp 0.1–200)", lambda r: r["lfp_thr"]["unscreened_1r"]["bp_0.1_200__peak_exc__3.0__4ms"]["alpha"], "#d62728", "D-"),
    ]:
        ys, es = zip(*[mean_se([fn(r) for r in by_m[m]]) for m in ms])
        ax.errorbar(xp, ys, yerr=es, fmt=fmt, color=col, ms=4.5, lw=1.4, label=lbl, capsize=2)
    ax.axhline(1.5, color="k", ls=":", lw=1.0, label="MF critical $\\alpha=1.5$")
    ax.set_xticks(xp); ax.set_xticklabels(xl, fontsize=8)
    ax.set_xlabel("True branching ratio $m$")
    ax.set_ylabel("Avalanche size exponent $\\alpha$")
    ax.set_title("A. Avalanche size exponent $\\alpha$")
    ax.legend(fontsize=7.3, frameon=True)

    # 2b: DCC = |gamma_pred - gamma_fit| vs m
    ax = axes[1]
    for lbl, fn, col, fmt in [
        ("Spikes 64 (grid)", lambda r: r["spikes"]["raster64_grid"]["aval_4ms"]["dcc"], "#111111", "o-"),
        ("LFP no-overlap (3 SD)", lambda r: r["lfp_thr"]["no_overlap"]["bp_0.1_200__peak_exc__3.0__4ms"]["dcc"], "#2ca02c", "^-"),
        ("LFP $\\lambda=0.5$ mm (3 SD)", lambda r: r["lfp_thr"]["screened_0.50"]["bp_0.1_200__peak_exc__3.0__4ms"]["dcc"], "#1f77b4", "s-"),
        ("LFP $1/r$ (3 SD)", lambda r: r["lfp_thr"]["unscreened_1r"]["bp_0.1_200__peak_exc__3.0__4ms"]["dcc"], "#d62728", "D-"),
    ]:
        ys, es = zip(*[mean_se([fn(r) for r in by_m[m]]) for m in ms])
        ax.errorbar(xp, ys, yerr=es, fmt=fmt, color=col, ms=4.5, lw=1.4, label=lbl, capsize=2)
    ax.axhline(0.2, color="k", ls=":", lw=1.0, label="Typical DCC threshold (0.2)")
    ax.set_xticks(xp); ax.set_xticklabels(xl, fontsize=8)
    ax.set_xlabel("True branching ratio $m$")
    ax.set_ylabel("Crackling DCC $= |\\gamma_{\\mathrm{pred}} - \\gamma_{\\mathrm{fit}}|$")
    ax.set_title("B. Crackling noise violation (DCC)")
    ax.legend(fontsize=7.3, frameon=True)

    # 2c: DFA (long window, 128 ms - 4.1 s) across modalities & filters
    ax = axes[2]
    for lbl, fn, col, fmt in [
        ("pop_A ($f=1$)", lambda r: r["spikes"]["pop_A"]["dfa_long"], "#111111", "o-"),
        ("Spikes 64 (grid)", lambda r: r["spikes"]["raster64_grid"]["dfa_long"], "#1f77b4", "s-"),
        ("LFP $1/r$ (unfilt.)", lambda r: r["lfp_cont"]["unscreened_1r"]["none"]["dfa_long"], "#d62728", "D-"),
        ("LFP $1/r$ + syn 20 ms", lambda r: r["lfp_cont"]["unscreened_1r"]["syn_20"]["dfa_long"], "#ff7f0e", "v--"),
        ("LFP $1/r$ + bp 4–40 Hz", lambda r: r["lfp_cont"]["unscreened_1r"]["bp_4_40"]["dfa_long"], "#9467bd", "x:"),
        ("Thr. LFP $1/r$ (3 SD)", lambda r: r["lfp_thr"]["unscreened_1r"]["bp_0.1_200__peak_exc__3.0__4ms"]["second_order"]["dfa_long"], "#2ca02c", "^-"),
    ]:
        ys, es = zip(*[mean_se([fn(r) for r in by_m[m]]) for m in ms])
        ax.errorbar(xp, ys, yerr=es, fmt=fmt, color=col, ms=4.5, lw=1.4, label=lbl, capsize=2)
    ax.axhline(0.5, color="k", ls=":", lw=1.0, label="White noise ($0.5$)")
    ax.set_xticks(xp); ax.set_xticklabels(xl, fontsize=8)
    ax.set_xlabel("True branching ratio $m$")
    ax.set_ylabel("DFA exponent (128 ms – 4.1 s)")
    ax.set_title("C. DFA long-range correlation transfer")
    ax.legend(fontsize=6.8, frameon=True, loc="upper left")

    plt.tight_layout()
    plt.savefig(os.path.join(FIG, "fig2_avalanches_crackling_dfa.png"))
    plt.close()

    # --- FIGURE 3: Held-Out Perturbation Prediction & Susceptibility ---
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.0))

    # 3a: Global step response trace at m=0.95 (data vs spontaneous-fit MR predictions)
    ax = axes[0]
    tr_path = os.path.join(RES, "traces_m0.950.npz")
    if os.path.exists(tr_path):
        tr = np.load(tr_path)
        pA = tr["p_glob_A"]
        r0 = by_m[0.95][0]
        Tp, Ton = r0["meta"]["T_pre"], r0["meta"]["T_on"]
        dt = r0["meta"]["dt_ms"]
        dh = r0["meta"]["dh_glob"]
        N = r0["meta"]["N"]
        t_ms = (np.arange(len(pA)) - Tp) * dt
        base = pA[:Tp].mean()
        d_obs = (pA - base) / base
        ax.plot(t_ms, d_obs, color="#111111", lw=1.5, alpha=0.85, label="Held-out true $\\Delta A/A_0$")
        # Predict from spontaneous m_hat in each modality: dY/Y0 = (dh/s_bar) * (1 - m_hat^t)/(1 - m_hat)
        s_bar = r0["meta"]["s_bar"]
        for lbl, m_hat, col, ls in [
            ("Pred. from LFP $1/r$ (unfilt.)", r0["lfp_cont"]["unscreened_1r"]["none"]["mr_m_30"], "#d62728", "--"),
            ("Pred. from spikes 64", r0["spikes"]["sub_64"]["mr_m_30"], "#1f77b4", "-."),
            ("Pred. from LFP $1/r$ + syn 20", r0["lfp_cont"]["unscreened_1r"]["syn_20"]["mr_m_30"], "#ff7f0e", ":"),
            ("Pred. from LFP $1/r$ + bp 4–40", r0["lfp_cont"]["unscreened_1r"]["bp_4_40"]["mr_m_30"], "#9467bd", ":"),
        ]:
            pred = np.zeros(len(t_ms), dtype=np.float64)
            for idx_t in range(len(t_ms)):
                n_on = idx_t - Tp + 1
                if 1 <= n_on <= Ton:
                    pred[idx_t] = (dh / s_bar) * (1.0 - m_hat ** n_on) / (1.0 - m_hat)
                elif n_on > Ton:
                    p_end = (dh / s_bar) * (1.0 - m_hat ** Ton) / (1.0 - m_hat)
                    pred[idx_t] = p_end * (m_hat ** (n_on - Ton))
            ax.plot(t_ms, pred, color=col, ls=ls, lw=1.6, label=f"{lbl} ($\\hat{{m}}={m_hat:.3f}$)")
        ax.axvspan(0, Ton * dt, color="#cccccc", alpha=0.25)
        ax.set_xlabel("Time from perturbation onset (ms)")
        ax.set_ylabel("Relative response $\\Delta R / R_0$")
        ax.set_title("A. Held-out step response ($m=0.95$)")
        ax.legend(fontsize=7.0, frameon=True)

    # 3b: Relaxation time tau_rel predicted (spontaneous MR) vs measured (Part E high-SNR!)
    ax = axes[1]
    E_path = os.path.join(RES, "partE_followup.json")
    E = json.load(open(E_path)) if os.path.exists(E_path) else None
    tau_true = [-2.0 / np.log(m) for m in ms_nz]
    ax.plot(tau_true, tau_true, "k--", lw=1.2, label="Exact $-\\delta t/\\ln m$")
    if E is not None:
        E1 = E["high_snr_perturb"]
        ax.plot([r["tau_true"] for r in E1], [r["pop_A"]["tau_rel"] for r in E1], "ko", ms=6, label="Held-out $\\tau_{\\mathrm{rel}}$ (E1, 800 tr.)")
    else:
        tau_meas_A = [mean_se([r["perturb"]["glob_pop_A"]["tau_rel"] for r in by_m[m]])[0] for m in ms_nz]
        ax.plot(tau_true, tau_meas_A, "ko", ms=6, label="Held-out $\\tau_{\\mathrm{rel}}$ (true pop.)")
    for lbl, fn, col, fmt in [
        ("Spikes 64 $\\hat{\\tau}_{\\mathrm{MR}}$", lambda r: r["spikes"]["sub_64"]["mr_tau_30"], "#1f77b4", "s-"),
        ("LFP $1/r$ unfilt. $\\hat{\\tau}_{\\mathrm{MR}}$", lambda r: r["lfp_cont"]["unscreened_1r"]["none"]["mr_tau_30"], "#d62728", "D-"),
        ("LFP $1/r$ syn 20 $\\hat{\\tau}_{\\mathrm{MR}}$", lambda r: r["lfp_cont"]["unscreened_1r"]["syn_20"]["mr_tau_30"], "#ff7f0e", "v--"),
        ("LFP $1/r$ bp 4–40 $\\hat{\\tau}_{\\mathrm{MR}}$", lambda r: r["lfp_cont"]["unscreened_1r"]["bp_4_40"]["mr_tau_30"], "#9467bd", "x:"),
    ]:
        ys = [mean_se([fn(r) for r in by_m[m]])[0] for m in ms_nz]
        ax.plot(tau_true, ys, fmt, color=col, ms=4.5, lw=1.4, label=lbl)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("True $\\tau_{\\mathrm{net}} = -\\delta t/\\ln m$ (ms)")
    ax.set_ylabel("Predicted / measured $\\tau$ (ms)")
    ax.set_title("B. Out-of-sample relaxation time prediction")
    ax.legend(fontsize=6.8, frameon=True)

    # 3c: DC Susceptibility ratio chi(m)/chi(0.90) from Part E high-SNR!
    ax = axes[2]
    ref_m = 0.90
    if E is not None:
        E1 = E["high_snr_perturb"]
        e_ref = [x for x in E1 if abs(x["m"] - ref_m) < 1e-6][0]
        ms_c = [x["m"] for x in E1]
        th_chi = [(1.0 - ref_m) / (1.0 - m) for m in ms_c]
        ax.plot(ms_c, th_chi, "k--", lw=1.2, label="Exact $(1-m_0)/(1-m)$")
        ax.plot(ms_c, [x["pop_A"]["chi_late"] / e_ref["pop_A"]["chi_late"] for x in E1], "ko", label="pop_A $\\chi_{\\mathrm{DC}}$")
        ax.plot(ms_c, [x["lfp_1r_none"]["chi_late"] / e_ref["lfp_1r_none"]["chi_late"] for x in E1], "D-", color="#d62728", ms=4.5, label="LFP $1/r$ unfilt.")
        ax.plot(ms_c, [x["lfp_1r_syn20"]["chi_late"] / e_ref["lfp_1r_syn20"]["chi_late"] for x in E1], "v--", color="#ff7f0e", ms=4.5, label="LFP $1/r$ syn 20")
        ax.plot(ms_c, [x["lfp_1r_bp01"]["chi_late"] / e_ref["lfp_1r_bp01"]["chi_late"] for x in E1], "^:", color="#2ca02c", ms=4.5, label="LFP $1/r$ bp 0.1–200")
        ax.plot(ms_c, [max(0.05, abs(x["lfp_1r_bp1"]["chi_late"] / e_ref["lfp_1r_bp1"]["chi_late"])) for x in E1], "x:", color="#9467bd", ms=5.5, label="|bp 1–100| (collapses)")
    ax.set_yscale("log")
    ax.set_xlabel("True branching ratio $m$")
    ax.set_ylabel("Normalized gain $\\chi(m) / \\chi(0.90)$")
    ax.set_title("C. Perturbation susceptibility transfer (E1)")
    ax.legend(fontsize=6.8, frameon=True, loc="upper left")

    plt.tight_layout()
    plt.savefig(os.path.join(FIG, "fig3_perturbation_and_susceptibility.png"))
    plt.close()

    # --- FIGURE 4: Convergence (L, T, dt) & Cross-Model E/I LIF Check ---
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.0))

    # 4a: System size L convergence at m=0.95 & 0.99
    ax = axes[0]
    L_rows = C["L_conv"]
    for m_v, col in [(0.95, "#1f77b4"), (0.99, "#d62728")]:
        sub = sorted([r for r in L_rows if abs(r["meta"]["m_target"] - m_v) < 1e-4], key=lambda r: r["meta"]["L_mm"])
        Ls = [r["meta"]["L_mm"] for r in sub]
        ax.plot(Ls, [r["lfp_cont"]["unscreened_1r"]["none"]["mr_m_30"] for r in sub], "o-", color=col, lw=1.6, label=f"LFP $1/r$ $\\hat{{m}}_{{\\mathrm{{MR}}}}$ ($m={m_v}$)")
        ax.plot(Ls, [r["spikes"]["sub_64"]["mr_m_30"] for r in sub], "s--", color=col, lw=1.2, alpha=0.7, label=f"Spk 64 $\\hat{{m}}_{{\\mathrm{{MR}}}}$ ($m={m_v}$)")
        ax.axhline(m_v, color=col, ls=":", lw=0.9)
    ax.set_xlabel("System linear size $L$ (mm)")
    ax.set_ylabel("Estimated $\\hat{m}_{\\mathrm{MR}}$")
    ax.set_title("A. System-size convergence ($L=10\\to 60$ mm)")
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
    ax.set_xlabel("Simulation step $\\delta t$ (ms)")
    ax.set_ylabel("Inferred timescale $\\hat{\\tau}$ (ms)")
    ax.set_title("B. Time-step convergence ($\\tau_{\\mathrm{net}}=40$ ms)")
    ax.legend(fontsize=7.2, frameon=True)

    # 4c: E/I LIF cross-model check (if available)
    ax = axes[2]
    if D is not None:
        tags = [r["tag"] for r in D if "dt025" not in r["tag"]]
        rows = [r for r in D if "dt025" not in r["tag"]]
        xp = np.arange(len(rows))
        ax.plot(xp, [r["spikes"]["pop_A"]["mr_m_30"] for r in rows], "ko-", label="pop_A spikes")
        ax.plot(xp, [r["spikes"]["sub_64"]["mr_m_30"] for r in rows], "s-", color="#1f77b4", label="Spikes 64")
        ax.plot(xp, [r["lfp_cont"]["spike_lfp"]["unscreened_1r"]["none"]["mr_m_30"] for r in rows], "D-", color="#d62728", label="Spike-LFP $1/r$")
        ax.plot(xp, [r["lfp_cont"]["abs_curr"]["unscreened_1r"]["none"]["mr_m_30"] for r in rows], "v--", color="#ff7f0e", label="$|I_E|+|I_I|$ LFP $1/r$")
        ax.plot(xp, [r["lfp_cont"]["net_curr"]["unscreened_1r"]["none"]["mr_m_30"] for r in rows], "^:", color="#9467bd", label="$I_E-|I_I|$ LFP $1/r$")
        ax.set_xticks(xp); ax.set_xticklabels([t.replace("_", "\n") for t in tags], fontsize=7)
        ax.set_ylabel("Estimated $\\hat{m}_{\\mathrm{MR}}$ (2–60 ms)")
        ax.set_title("C. 2D E/I LIF cross-model verification")
        ax.legend(fontsize=6.8, frameon=True)
    else:
        ax.text(0.5, 0.5, "LIF data pending", ha="center", va="center")

    plt.tight_layout()
    plt.savefig(os.path.join(FIG, "fig4_convergence_and_lif.png"))
    plt.close()

    # --- FIGURE 5: Theorem 2B Causal Negative-Lag Spike-LFP Cross-Covariance ---
    E_path = os.path.join(RES, "partE_followup.json")
    if os.path.exists(E_path):
        E2 = json.load(open(E_path))["thm2b_xcorr"]
        fig, axes = plt.subplots(1, 2, figsize=(10.2, 4.0))
        ms_e = [r["m"] for r in E2]
        xp = np.arange(len(ms_e))
        xl = [f"{m:.2f}" if m > 0 else "0\n(Poisson)" for m in ms_e]

        ax = axes[0]
        ax.plot(xp, ms_e, "k--", lw=1.4, label="True $m$")
        ax.plot(xp, [r["syn_40"]["lfp_auto_mr30"] for r in E2], "v-", color="#ff7f0e", ms=6, lw=1.6, label="LFP auto $\\hat{m}_{\\mathrm{MR}}$ (syn 40 ms)")
        ax.plot(xp, [r["syn_40"]["pop_A"]["mr_pos"] for r in E2], "^:", color="#d62728", ms=5, lw=1.3, label="Pos-lag $C_{s,V}(+k)$ (pop)")
        ax.plot(xp, [r["syn_40"]["pop_A"]["mr_neg"] for r in E2], "o-", color="#1f77b4", ms=6, lw=1.7, label="Neg-lag $C_{s,V}(-k)$ (pop, Thm 2B)")
        ax.plot(xp, [r["syn_40"]["raster64"]["mr_neg"] for r in E2], "s--", color="#2ca02c", ms=5, lw=1.5, label="Neg-lag $C_{s,V}(-k)$ (64 spikes)")
        ax.set_xticks(xp); ax.set_xticklabels(xl)
        ax.set_xlabel("True branching ratio $m$")
        ax.set_ylabel("Estimated $\\hat{m}$ (lags 2–60 ms)")
        ax.set_title("A. Pole cancellation under $\\tau_s=40$ ms filter")
        ax.set_ylim(-0.04, 1.04)
        ax.legend(fontsize=7.3, frameon=True, loc="lower right")

        ax = axes[1]
        ax.plot(xp, ms_e, "k--", lw=1.4, label="True $m$")
        ax.plot(xp, [r["bp_causal_4_40"]["lfp_auto_mr30"] for r in E2], "v-", color="#9467bd", ms=6, lw=1.6, label="LFP auto $\\hat{m}_{\\mathrm{MR}}$ (causal 4–40 Hz)")
        ax.plot(xp, [r["bp_causal_4_40"]["pop_A"]["mr_pos"] for r in E2], "^:", color="#d62728", ms=5, lw=1.3, label="Pos-lag $C_{s,V}(+k)$ (pop)")
        ax.plot(xp, [r["bp_causal_4_40"]["pop_A"]["mr_neg"] for r in E2], "o-", color="#1f77b4", ms=6, lw=1.7, label="Neg-lag $C_{s,V}(-k)$ (pop, Thm 2B)")
        ax.plot(xp, [r["bp_causal_4_40"]["raster64"]["mr_neg"] for r in E2], "s--", color="#2ca02c", ms=5, lw=1.5, label="Neg-lag $C_{s,V}(-k)$ (64 spikes)")
        ax.set_xticks(xp); ax.set_xticklabels(xl)
        ax.set_xlabel("True branching ratio $m$")
        ax.set_ylabel("Estimated $\\hat{m}$ (lags 2–60 ms)")
        ax.set_title("B. Pole cancellation under causal 4–40 Hz bandpass")
        ax.set_ylim(-0.04, 1.04)
        ax.legend(fontsize=7.3, frameon=True, loc="lower right")

        plt.tight_layout()
        plt.savefig(os.path.join(FIG, "fig5_theorem2b_xcorr.png"))
        plt.close()

    print("Saved 5 figures to", FIG)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Generate publication-quality figures for PC-005922 directly from submission/data/.
Produces 4 multi-panel PNG figures in submission/figures/:
  - fig1_spatial_delocalization.png    (Structureless Gaussian/surrogate baseline vs intermittent current-sheet excess)
  - fig2_echo_and_mechanism.png        (Local flux sign-reversal ratio, advection weakening in intermittent sheets, & resolution scaling)
  - fig3_adkins_M_limit_and_beta.png   (Finite-M net Hermite fluxes and dissipation shares at beta=1 vs beta=25 & beta scan)
  - fig4_validation_and_convergence.png (Faddeeva linear KAW validation, sub-ion vs trans-ion E_B/E_J spectra, & excess vs kurtosis)
"""
import os
import sys
import json
import numpy as np
from scipy.special import erfc, erfcinv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data")
FIG_DIR = os.path.join(HERE, "figures")

GAUSS_V1 = float(erfc(1.0 / np.sqrt(2.0)))
GAUSS_FG1_T1 = float(erfc(1.0 / np.sqrt(2.0)) + np.exp(-0.5) / np.sqrt(2.0 * np.pi))
TH_Q10 = float(np.sqrt(2.0) * erfcinv(0.10))
GAUSS_FG1_Q10 = float(0.10 + TH_Q10 * np.exp(-0.5 * TH_Q10**2) / np.sqrt(2.0 * np.pi))


def load_run(data_dir, name):
    od = os.path.join(data_dir, name)
    if not os.path.exists(os.path.join(od, "summary.json")):
        return None
    out = dict(
        summary=json.load(open(os.path.join(od, "summary.json"))),
        hf=np.atleast_1d(np.genfromtxt(os.path.join(od, "hermite_flux.csv"), delimiter=",", names=True)),
        cs=np.atleast_1d(np.genfromtxt(os.path.join(od, "cs_thresholds.csv"), delimiter=",", names=True)),
        cq=np.atleast_1d(np.genfromtxt(os.path.join(od, "cs_quantiles.csv"), delimiter=",", names=True)),
        tb=np.atleast_1d(np.genfromtxt(os.path.join(od, "cs_transport_budget.csv"), delimiter=",", names=True)),
        mb=np.atleast_1d(np.genfromtxt(os.path.join(od, "mechanism_bins.csv"), delimiter=",", names=True, dtype=None, encoding="utf-8")),
        sp=np.atleast_1d(np.genfromtxt(os.path.join(od, "kperp_spectra.csv"), delimiter=",", names=True)),
        st=np.atleast_1d(np.genfromtxt(os.path.join(od, "snap_trace.csv"), delimiter=",", names=True)),
    )
    for k, fn in [
        ("surr_thr", "cs_surrogate_thresholds.csv"),
        ("surr_q", "cs_surrogate_quantiles.csv"),
        ("surr_st", "surrogate_snap_trace.csv"),
    ]:
        p = os.path.join(od, fn)
        if os.path.exists(p) and os.path.getsize(p) > 0:
            out[k] = np.atleast_1d(np.genfromtxt(p, delimiter=",", names=True))
    return out


def style_axes(ax):
    ax.grid(True, alpha=0.25, linestyle="--", linewidth=0.6)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def make_fig1(data_dir, fig_dir):
    """Fig 1: Structureless surrogate baseline on low-K runs vs genuine positive excess in intermittent sheets."""
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.4), dpi=160)

    # Panel (a): Low-kurtosis sub-ion runs match their phase-randomized surrogate S2 (zero excess)
    ax = axes[0]
    s25 = load_run(data_dir, "Surr_S25_64_M32")
    adk = load_run(data_dir, "Surr_Adk_b1_64_M32")
    for d, lab, col, mk in [
        (s25, r"Sub-ion $\beta=25$ ($K=3.04$)", "#1f77b4", "o"),
        (adk, r"Sub-ion $\beta=1$ ($K=3.17$)", "#d62728", "s"),
    ]:
        if d is None or "surr_thr" not in d:
            continue
        st = d["surr_thr"]
        sel = np.isclose(st["thresh"], 1.0)
        ms = st["m"][sel]
        ax.plot(ms, st["F_Gamma_true"][sel], color=col, marker=mk, ms=4.5, lw=1.8, label=f"{lab} (true)")
        ax.plot(ms, st["F_Gamma_surr"][sel], color=col, linestyle="--", marker=mk, ms=3.2, mfc="none", lw=1.3, alpha=0.85, label=f"{lab} (surrogate S2)")
    ax.scatter([1.0], [GAUSS_FG1_T1], marker="*", s=150, color="k", zorder=6, label=f"Exact Gaussian $m=1$ ({100*GAUSS_FG1_T1:.1f}%)")
    ax.axhline(GAUSS_V1, color="k", linestyle=":", lw=1.1, alpha=0.7, label=f"Gaussian volume ({100*GAUSS_V1:.1f}%)")
    ax.set_xscale("log")
    ax.set_xlim(0.9, 34)
    ax.set_ylim(0.26, 0.64)
    ax.set_xlabel("Hermite order $m$", fontsize=10.5)
    ax.set_ylabel(r"Flux fraction inside $|J_z| > J_{\rm rms}$", fontsize=10.5)
    ax.set_title(r"(a) Low-$K$ Sub-Ion Runs Match Surrogate", fontsize=10.8, fontweight="bold")
    ax.legend(fontsize=7.2, loc="upper right", frameon=True, framealpha=0.92)
    style_axes(ax)

    # Panel (b): Equal-volume Lorenz curves on highest-resolution intermittent sheet run vs surrogate S2
    ax = axes[1]
    ref = load_run(data_dir, "CS_OT_128_M16") or load_run(data_dir, "CS_OT_96_M16") or load_run(data_dir, "CS_OT_64_M16")
    if ref is not None and "surr_q" in ref:
        sq = ref["surr_q"]
        K_val = ref["summary"]["Jz_kurtosis"]
        grid_lab = f"{ref['summary']['nx']}^2\\times{ref['summary']['nz']}"
        ax.plot([0, 1], [0, 1], "k:", lw=1.1, alpha=0.65, label="Uniform ($F=q$)")
        colors_m = {1: "#d62728", 3: "#9467bd", 7: "#1f77b4", 15: "#2ca02c"}
        for m in [1, 3, 7, 15]:
            sub = sq[sq["m"] == m]
            if len(sub) == 0:
                continue
            idx = np.argsort(sub["top_vol_frac"])
            qs = np.concatenate([[0.0], sub["top_vol_frac"][idx], [1.0]])
            ft = np.concatenate([[0.0], sub["F_Gamma_true"][idx], [1.0]])
            fs = np.concatenate([[0.0], sub["F_Gamma_surr"][idx], [1.0]])
            ax.plot(qs, ft, color=colors_m[m], marker="o", ms=3.5, lw=1.8, label=f"$\\Gamma_{{{m}+1/2}}$ true")
            ax.plot(qs, fs, color=colors_m[m], linestyle="--", lw=1.2, alpha=0.75, label=f"$\\Gamma_{{{m}+1/2}}$ surr" if m in (1, 7) else None)
        sub1 = sq[sq["m"] == 1]
        idx = np.argsort(sub1["top_vol_frac"])
        qs = np.concatenate([[0.0], sub1["top_vol_frac"][idx], [1.0]])
        fdt = np.concatenate([[0.0], sub1["F_diss_true"][idx], [1.0]])
        fds = np.concatenate([[0.0], sub1["F_diss_surr"][idx], [1.0]])
        ax.plot(qs, fdt, "k-", lw=1.7, marker="x", ms=4.5, label=r"Heating $D_\nu$ true")
        ax.plot(qs, fds, "k--", lw=1.2, alpha=0.65, label=r"Heating $D_\nu$ surr")
        ax.set_xlabel(r"Top volume fraction $q$ ranked by $|J_z|$", fontsize=10.5)
        ax.set_ylabel("Cumulative fraction of flux / heating", fontsize=10.5)
        ax.set_title(rf"(b) Intermittent Sheets (${grid_lab}, K={K_val:.1f}$) vs Surr", fontsize=10.4, fontweight="bold")
        ax.legend(fontsize=7.0, loc="lower right", ncol=2, frameon=True, framealpha=0.92)
        style_axes(ax)

    # Panel (c): Excess over phase-randomized surrogate Delta_F(top 10%) vs Hermite order m
    ax = axes[2]
    ax.axhline(0.0, color="k", linestyle="--", lw=1.1, alpha=0.7)
    series = [
        ("Surr_S25_64_M32", r"Low-$K$ sub-ion $\beta=25$ ($K=3.0$)", "#7f7f7f", "o", ":"),
        ("CS_F_64_M16", r"Forced trans-ion $64^2$", "#ff7f0e", "^", "-."),
        ("CS_F_96_M16", r"Forced trans-ion $96^2$", "#d62728", "s", "-"),
        ("CS_OT_64_M32", r"Coherent OT $64^2, M=32$", "#9467bd", "v", "--"),
        ("CS_OT_96_M16", r"Coherent OT $96^2, M=16$", "#1f77b4", "D", "-"),
        ("CS_OT_128_M16", r"Coherent OT $128^2, M=16$", "#08306b", "o", "-"),
    ]
    for rname, base_lab, col, mk, ls in series:
        d = load_run(data_dir, rname)
        if d is None or "surr_q" not in d:
            continue
        sq = d["surr_q"]
        sel = np.isclose(sq["top_vol_frac"], 0.10)
        ms = sq["m"][sel]
        exc = sq["excess_Gamma"][sel]
        K_v = d["summary"]["Jz_kurtosis"]
        lab = base_lab if "K=" in base_lab else f"{base_lab} ($K={K_v:.1f}$)"
        ax.plot(ms, 100.0 * exc, color=col, marker=mk, linestyle=ls, ms=4.5, lw=1.7, label=lab)
        # Mark heating excess cleanly to the right of m=30
        exc_d = float(sq["excess_diss"][sel][0])
        ax.scatter([43.0], [100.0 * exc_d], color=col, marker=mk, s=48, edgecolors="k", linewidths=0.6, zorder=5)
    ax.axvline(35.0, color="gray", linestyle=":", lw=0.9, alpha=0.7)
    ax.text(43.0, 11.2, r"$D_\nu$", ha="center", fontsize=9.2, fontweight="bold")
    ax.set_xscale("log")
    ax.set_xlim(0.9, 54)
    ax.set_xlabel(r"Hermite order $m$  (right marker: $D_\nu$)", fontsize=10.5)
    ax.set_ylabel(r"Excess over surrogate $\Delta F_{\rm top\,10\%}$ (%)", fontsize=10.5)
    ax.set_title(r"(c) True Excess $\Delta F = F_{\rm true} - F_{\rm surr}$ vs $m$", fontsize=10.8, fontweight="bold")
    ax.legend(fontsize=7.0, loc="upper right", frameon=True, framealpha=0.92)
    style_axes(ax)

    fig.tight_layout()
    out = os.path.join(fig_dir, "fig1_spatial_delocalization.png")
    fig.savefig(out)
    plt.close(fig)
    print(f"Saved {out}")


def make_fig2(data_dir, fig_dir):
    """Fig 2: Local flux sign-reversal ratio, advection weakening in intermittent sheets, & resolution scaling."""
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.4), dpi=160)

    # Panel (a): R_loc_in vs R_loc_out vs m (low-K sub-ion AND intermittent trans-ion)
    ax = axes[0]
    specs = [
        (r"Low-$K$ $\beta=1$ ($M=64$)", load_run(data_dir, "C_adkins_M64"), "#d62728"),
        (r"Low-$K$ $\beta=25$ ($96^2$)", load_run(data_dir, "S25_96_M32") or load_run(data_dir, "S25_64_M32"), "#1f77b4"),
        (r"Forced trans-ion ($96^2$)", load_run(data_dir, "CS_F_96_M16") or load_run(data_dir, "CS_F_64_M16"), "#ff7f0e"),
        (r"Intermittent OT ($96^2/128^2$)", load_run(data_dir, "CS_OT_128_M16") or load_run(data_dir, "CS_OT_96_M16"), "#2ca02c"),
    ]
    for label, d, col in specs:
        if d is None:
            continue
        cs = d["cs"]
        sel = np.isclose(cs["thresh"], 1.0)
        ms = cs["m"][sel]
        ax.plot(ms, cs["R_loc_in"][sel], "-o", ms=3.8, lw=1.7, color=col, label=f"{label} in")
        ax.plot(ms, cs["R_loc_out"][sel], "--s", ms=3.2, lw=1.3, color=col, alpha=0.8, label=f"{label} bulk")
    ax.set_xscale("log")
    ax.set_xlim(0.9, 48)
    ax.set_ylim(0.0, 0.47)
    ax.set_xlabel("Hermite order $m$", fontsize=10.5)
    ax.set_ylabel(r"Local sign-reversal ratio $R_{\rm loc} = |\Gamma^-|/\Gamma^+$", fontsize=10.2)
    ax.set_title(r"(a) Local Sign-Reversal Ratio $R_{\rm loc}$ in Bulk & Sheets", fontsize=10.3, fontweight="bold")
    ax.legend(fontsize=6.6, ncol=2, loc="upper right", frameon=True, framealpha=0.92)
    style_axes(ax)

    # Panel (b): Theorem 3 mechanism breakdown vs |J_z|/J_rms at m=7 (low-K flat vs intermittent drop!)
    ax = axes[1]
    d_low = load_run(data_dir, "S25_96_M32") or load_run(data_dir, "S25_64_M32")
    d_int = load_run(data_dir, "CS_OT_128_M16") or load_run(data_dir, "CS_OT_96_M16")
    d_fint = load_run(data_dir, "CS_F_96_M16") or load_run(data_dir, "CS_F_64_M16")
    x_centers = np.array([0.25, 0.75, 1.25, 1.75, 2.5, 3.5, 4.3])
    if d_low is not None:
        sub = d_low["mb"][d_low["mb"]["m"] == 7]
        n = min(len(sub), len(x_centers))
        ax.plot(x_centers[:n], sub["chi_geom"][:n], "o--", color="#7f7f7f", lw=1.6, label=r"Low-$K$ $\beta=25$: $\chi_{\rm geom}$ (flat)")
    if d_fint is not None:
        sub = d_fint["mb"][d_fint["mb"]["m"] == 7]
        n = min(len(sub), len(x_centers))
        ax.plot(x_centers[:n], sub["chi_geom"][:n], "^-", color="#ff7f0e", lw=1.8, label=r"Forced trans-ion: $\chi_{\rm geom}$")
    if d_int is not None:
        sub = d_int["mb"][d_int["mb"]["m"] == 7]
        n = min(len(sub), len(x_centers))
        ax.plot(x_centers[:n], sub["chi_geom"][:n], "D-", color="#1f77b4", lw=2.0, label=r"Intermittent OT: $\chi_{\rm geom}$")
        ax.plot(x_centers[:n], sub["ratio_means"][:n], "s-.", color="#1f77b4", lw=1.5, alpha=0.85, label=r"Intermittent OT: $\langle{\rm adv}\rangle/\langle{\rm pm}\rangle$")
    ax.axhline(1.0, color="k", linestyle=":", lw=1.1, alpha=0.7)
    ax.set_ylim(0.55, 2.78)
    ax.set_xlabel(r"$|J_z|/J_{\rm rms}$ bin center", fontsize=10.5)
    ax.set_ylabel(r"Advection / phase-mixing ratio ($m=7$)", fontsize=10.5)
    ax.set_title("(b) Advection Weakening in Intermittent Sheets", fontsize=10.6, fontweight="bold")
    ax.legend(fontsize=7.1, loc="upper right", frameon=True, framealpha=0.92)
    style_axes(ax)

    # Panel (c): Resolution check of K_Jz and excess over surrogate (top 10% |J_z|)
    ax = axes[2]
    res_items = [
        ("Surr_S25_64_M32", "Sub-ion\n64²"),
        ("CS_F_96_M16", "Forced\n96²"),
        ("CS_F_r08_64_M16", "Forced\n$\\rho_i$=.08"),
        ("CS_OT_64_M16", "OT 64²\nz16 M16"),
        ("CS_OT_64_nz32_M16", "OT 64²\nz32 M16"),
        ("CS_OT_64_M32", "OT 64²\nz16 M32"),
        ("CS_OT_96_M16", "OT 96²\nz16 M16"),
        ("CS_OT_128_M16", "OT 128²\nz16 M16"),
    ]
    labs, ks, e1, e1s, e7, e7s, ed, eds = [], [], [], [], [], [], [], []
    for rname, lab in res_items:
        d = load_run(data_dir, rname)
        if d is None or "surr_st" not in d:
            continue
        sst = d["surr_st"]
        n = max(len(sst), 1)
        def mean_se(a):
            return float(np.mean(a)), float(np.std(a, ddof=1) / np.sqrt(n)) if n > 1 else 0.0
        m1, s1 = mean_se(100.0 * (sst["FG1_q10"] - sst["FG1_q10_s"]))
        m7, s7 = mean_se(100.0 * (sst["FG7_q10"] - sst["FG7_q10_s"]))
        md, sd = mean_se(100.0 * (sst["Fd_q10"] - sst["Fd_q10_s"]))
        labs.append(f"{lab}\n($K={d['summary']['Jz_kurtosis']:.1f}$)")
        ks.append(d["summary"]["Jz_kurtosis"])
        e1.append(m1); e1s.append(s1)
        e7.append(m7); e7s.append(s7)
        ed.append(md); eds.append(sd)
    if labs:
        x = np.arange(len(labs))
        w = 0.26
        ax.bar(x - w, e1, yerr=e1s, width=w, capsize=2.5, color="#d62728", label=r"$\Delta F_{\Gamma}(m=1)$")
        ax.bar(x,     e7, yerr=e7s, width=w, capsize=2.5, color="#1f77b4", label=r"$\Delta F_{\Gamma}(m=7)$")
        ax.bar(x + w, ed, yerr=eds, width=w, capsize=2.5, color="#2ca02c", label=r"$\Delta F_{\rm diss}$")
        ax.axhline(0.0, color="k", lw=0.9)
        ax.set_xticks(x)
        ax.set_xticklabels(labs, fontsize=6.2)
        ax.set_ylabel(r"Top-10% excess over surrogate (%)", fontsize=10.5)
        ax.set_title("(c) Resolution ($N_\\perp, N_z, M$) Check of Excess", fontsize=10.4, fontweight="bold")
        ax.legend(fontsize=7.6, loc="upper left", frameon=True, framealpha=0.92)
        style_axes(ax)

    fig.tight_layout()
    out = os.path.join(fig_dir, "fig2_echo_and_mechanism.png")
    fig.savefig(out)
    plt.close(fig)
    print(f"Saved {out}")


def make_fig3(data_dir, fig_dir):
    """Fig 3: Finite-M net Hermite fluxes and dissipation shares at beta=1 vs beta=25, & beta/imbalance scan."""
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.3), dpi=160)

    ax = axes[0]
    adk_runs = [
        ("Adk_b1_64_M16", r"$\beta=1, M=16$", "#ff9896", ":"),
        ("Adk_b1_64_M32", r"$\beta=1, M=32$", "#d62728", "--"),
        ("C_adkins_M64", r"$\beta=1, M=64$", "#a50f15", "-."),
        ("Adk_b1_64_M128", r"$\beta=1, M=128$", "#67000d", "-"),
    ]
    s25_runs = [
        ("S25_64_M32", r"$\beta=25, M=32$", "#6baed6", "--"),
        ("S25_64_M64", r"$\beta=25, M=64$", "#2171b5", "-."),
    ]
    for rname, lab, col, ls in adk_runs + s25_runs:
        d = load_run(data_dir, rname)
        if d is None:
            continue
        hf = d["hf"]
        Dtot = d["summary"]["avg_Dfl_perp"] + d["summary"]["avg_Dkin_perp"] + d["summary"]["avg_Dcoll"]
        denom = Dtot if Dtot > 0 else d["summary"]["avg_eps_inj"]
        ax.loglog(hf["m"], np.maximum(hf["Gamma_m"] / denom, 1e-4), color=col, linestyle=ls, lw=1.9, label=lab)
    ax.set_xlim(1, 130)
    ax.set_ylim(2e-3, 1.2)
    ax.set_xlabel("Hermite order $m$", fontsize=10.5)
    ax.set_ylabel(r"Normalized flux $\Gamma_{m+1/2} / D_{\rm tot}$", fontsize=10.5)
    ax.set_title(r"(a) Hermite Flux Decay ($\beta=1$) vs Plateau ($\beta=25$)", fontsize=10.5, fontweight="bold")
    ax.legend(fontsize=7.3, loc="lower left", ncol=2, frameon=True, framealpha=0.9)
    style_axes(ax)

    ax = axes[1]
    for grp_lab, items, col, mk in [
        (r"$\beta=1$: $D_{\rm coll}/D_{\rm tot}$", [("Adk_b1_64_M16", 16), ("Adk_b1_64_M32", 32), ("C_adkins_M64", 64), ("Adk_b1_64_M128", 128)], "#d62728", "o"),
        (r"$\beta=1$: $D_{\perp}^{\rm kin}/D_{\rm tot}$", [("Adk_b1_64_M16", 16), ("Adk_b1_64_M32", 32), ("C_adkins_M64", 64), ("Adk_b1_64_M128", 128)], "#ff7f0e", "s"),
        (r"$\beta=25$: $D_{\rm coll}/D_{\rm tot}$", [("S25_64_M16", 16), ("S25_64_M32", 32), ("S25_64_M64", 64)], "#1f77b4", "^"),
        (r"$\beta=25$: $D_{\perp}^{\rm kin}/D_{\rm tot}$", [("S25_64_M16", 16), ("S25_64_M32", 32), ("S25_64_M64", 64)], "#2ca02c", "v"),
    ]:
        ms, ys = [], []
        for rname, Mv in items:
            d = load_run(data_dir, rname)
            if d is None:
                continue
            s = d["summary"]
            Dtot = s["avg_Dfl_perp"] + s["avg_Dkin_perp"] + s["avg_Dcoll"]
            y = s["avg_Dcoll"] / Dtot if "coll" in grp_lab else s["avg_Dkin_perp"] / Dtot
            ms.append(Mv)
            ys.append(y)
        if ms:
            ls = "-" if "coll" in grp_lab else "--"
            ax.plot(ms, ys, color=col, marker=mk, linestyle=ls, lw=1.9, markersize=6, label=grp_lab)
    d96 = load_run(data_dir, "Adk_b1_96_M32")
    if d96 is not None:
        s = d96["summary"]
        Dtot = s["avg_Dfl_perp"] + s["avg_Dkin_perp"] + s["avg_Dcoll"]
        ax.scatter([32], [s["avg_Dcoll"] / Dtot], marker="*", s=130, color="k", zorder=5, label=r"$\beta=1, 96^2\times 24, M=32$ ($\nu_\perp=2.2\times 10^{-11}$)")
    ax.set_xscale("log", base=2)
    ax.set_xticks([16, 32, 64, 128])
    ax.set_xticklabels(["16", "32", "64", "128"])
    ax.set_ylim(0, 0.95)
    ax.set_xlabel("Hermite truncation $M$", fontsize=10.5)
    ax.set_ylabel("Dissipation fraction of $D_{\\rm tot}$", fontsize=10.5)
    ax.set_title(r"(b) Measured Finite-$M$ Dissipation Shares", fontsize=10.5, fontweight="bold")
    ax.legend(fontsize=6.8, loc="upper right", frameon=True, framealpha=0.92)
    style_axes(ax)

    ax = axes[2]
    beta_items = [
        ("P_b0p5_64_M32", 0.5),
        ("Adk_b1_64_M32", 1.0),
        ("P_b4_64_M32", 4.0),
        ("S25_64_M32", 25.0),
        ("OT_b100_64_M32", 100.0),
        ("A_zhou20", 400.0),
    ]
    bs, dc_v, dk_v, df_v = [], [], [], []
    for rname, bv in beta_items:
        d = load_run(data_dir, rname)
        if d is None:
            continue
        s = d["summary"]
        Dtot = s["avg_Dfl_perp"] + s["avg_Dkin_perp"] + s["avg_Dcoll"]
        bs.append(bv)
        dc_v.append(s["avg_Dcoll"] / Dtot)
        dk_v.append(s["avg_Dkin_perp"] / Dtot)
        df_v.append(s["avg_Dfl_perp"] / Dtot)
    if bs:
        ax.semilogx(bs, dc_v, "o-", color="#1f77b4", lw=2.0, label=r"$D_{\rm coll}/D_{\rm tot}$")
        ax.semilogx(bs, dk_v, "s--", color="#ff7f0e", lw=1.7, label=r"$D_\perp^{\rm kin}/D_{\rm tot}$")
        ax.semilogx(bs, df_v, "^:", color="#2ca02c", lw=1.6, label=r"$D_\perp^{\rm fl}/D_{\rm tot}$")
    dimb = load_run(data_dir, "S25_64_imb07")
    if dimb is not None:
        s = dimb["summary"]
        Dtot = s["avg_Dfl_perp"] + s["avg_Dkin_perp"] + s["avg_Dcoll"]
        ax.scatter([25.0], [s["avg_Dcoll"] / Dtot], marker="*", s=140, color="purple", zorder=6, label=r"Imbalanced $\sigma_\varepsilon=0.7$ ($\beta=25$)")
    ax.set_ylim(0, 1.05)
    ax.set_xlabel(r"$\beta_e (m_i/m_e) = \Lambda^2$", fontsize=10.5)
    ax.set_ylabel("Dissipation fraction", fontsize=10.5)
    ax.set_title(r"(c) Regime Scan: $\beta_e m_i/m_e \in [0.5, 400]$", fontsize=10.5, fontweight="bold")
    ax.legend(fontsize=7.6, loc="upper left", frameon=True, framealpha=0.9)
    style_axes(ax)

    fig.tight_layout()
    out = os.path.join(fig_dir, "fig3_adkins_M_limit_and_beta.png")
    fig.savefig(out)
    plt.close(fig)
    print(f"Saved {out}")


def make_fig4(data_dir, fig_dir):
    """Fig 4: Faddeeva linear KAW validation, sub-ion vs trans-ion E_J spectra, and excess vs kurtosis."""
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.4), dpi=160)

    # Panel (a): Linear KAW dispersion & Landau damping vs Faddeeva Z(zeta)
    ax = axes[0]
    val_path = os.path.join(data_dir, "validation_results.json")
    if os.path.exists(val_path):
        vr = json.load(open(val_path))
        lin = [r for r in vr.get("linear_kaw", []) if r["M"] == 64]
        if lin:
            kd = [r["kp_de"] for r in lin]
            ax.loglog(kd, [r["w_exact"] for r in lin], "k-", lw=1.6, label=r"Exact Faddeeva $\omega_{\rm KAW}$")
            ax.loglog(kd, [r["w_num"] for r in lin], "o", color="#1f77b4", ms=7, label=r"KREHM3D $\omega_{\rm num}$ ($M=64$)")
            ax.loglog(kd, [r["g_exact"] for r in lin], "r--", lw=1.6, label=r"Exact Faddeeva $\gamma_{\rm LD}$")
            ax.loglog(kd, [r["g_num"] for r in lin], "s", color="#d62728", ms=6.5, label=r"KREHM3D $\gamma_{\rm num}$ ($M=64$)")
            ax.set_xlabel(r"$k_\perp d_e$", fontsize=10.5)
            ax.set_ylabel(r"Frequency / damping rate ($\Lambda=20, k_z=1$)", fontsize=10.5)
            ax.set_title(r"(a) Exact Linear KAW Validation ($\leq 1.8\times 10^{-3}$)", fontsize=10.5, fontweight="bold")
            ax.legend(fontsize=7.6, loc="lower right", frameon=True, framealpha=0.9)
            style_axes(ax)

    # Panel (b): Normalized current spectrum E_J(k) = k^2 E_B(k) explaining why trans-ion cascades are intermittent
    ax = axes[1]
    sp_runs = [
        ("S25_96_M32", r"Sub-ion forced $96^2$ ($k_f\rho_i>1, K=3.0$)", "#7f7f7f", ":"),
        ("CS_F_96_M16", r"Trans-ion forced $96^2$ ($k_f\rho_i<1$)", "#ff7f0e", "-."),
        ("CS_OT_64_M16", r"Trans-ion OT $64^2$ ($K=5.7$)", "#6baed6", "--"),
        ("CS_OT_96_M16", r"Trans-ion OT $96^2$ ($K=6.8$)", "#2171b5", "-"),
        ("CS_OT_128_M16", r"Trans-ion OT $128^2$", "#08306b", "-"),
    ]
    for rname, lab, col, ls in sp_runs:
        d = load_run(data_dir, rname)
        if d is None:
            continue
        sp = d["sp"]
        kp = sp["kperp"]
        ej = (kp**2) * sp["EB"]
        ok = (kp >= 1) & (ej > 1e-12 * np.max(ej))
        if not np.any(ok):
            continue
        ej_norm = ej[ok] / np.sum(ej[ok])
        if rname == "CS_OT_128_M16":
            lab = f"Trans-ion OT $128^2$ ($K={d['summary']['Jz_kurtosis']:.1f}$)"
        elif rname == "CS_F_96_M16":
            lab = f"Trans-ion forced $96^2$ ($K={d['summary']['Jz_kurtosis']:.1f}$)"
        ax.loglog(kp[ok], ej_norm, color=col, linestyle=ls, lw=1.8, label=lab)
    ax.axvline(1.0 / 0.12, color="#2171b5", linestyle=":", lw=1.0, alpha=0.6)
    ax.text(1.0 / 0.12 * 1.08, 2e-5, r"$k_\perp\rho_i=1$", fontsize=8.0, color="#2171b5")
    ax.axvline(1.0 / 0.03, color="#08306b", linestyle=":", lw=1.0, alpha=0.6)
    ax.text(1.0 / 0.03 * 0.72, 2e-5, r"$k_\perp d_e=1$", fontsize=8.0, color="#08306b")
    ax.set_xlim(1, 55)
    ax.set_ylim(1e-6, 0.8)
    ax.set_xlabel(r"Perpendicular wavenumber $k_\perp$", fontsize=10.5)
    ax.set_ylabel(r"Normalized current spectrum $E_J(k_\perp)/\sum E_J$", fontsize=10.0)
    ax.set_title("(b) IR-Peaked Sub-Ion vs Kinetic-Scale Trans-Ion $E_J$", fontsize=10.2, fontweight="bold")
    ax.legend(fontsize=6.9, loc="lower left", frameon=True, framealpha=0.92)
    style_axes(ax)

    # Panel (c): Excess over phase-randomized surrogate vs J_z kurtosis across all surrogate-enabled runs
    ax = axes[2]
    all_surr = [
        "Surr_S25_64_M32", "Surr_Adk_b1_64_M32", "CS_F_96_M16", "CS_F_64_M16", "CS_F_r08_64_M16",
        "CS_OT_64_M16", "CS_OT_64_nz32_M16", "CS_OT_64_M32", "CS_OT_96_M16", "CS_OT_128_M16",
    ]
    ks, e1s_m, e1s_e, e7s_m, e7s_e, eds_m, eds_e = [], [], [], [], [], [], []
    for rname in all_surr:
        d = load_run(data_dir, rname)
        if d is None or "surr_st" not in d:
            continue
        sst = d["surr_st"]
        n = max(len(sst), 1)
        ks.append(d["summary"]["Jz_kurtosis"])
        for arr, ml, el in [
            (100.0 * (sst["FG1_q10"] - sst["FG1_q10_s"]), e1s_m, e1s_e),
            (100.0 * (sst["FG7_q10"] - sst["FG7_q10_s"]), e7s_m, e7s_e),
            (100.0 * (sst["Fd_q10"] - sst["Fd_q10_s"]), eds_m, eds_e),
        ]:
            ml.append(float(np.mean(arr)))
            el.append(float(np.std(arr, ddof=1) / np.sqrt(n)) if n > 1 else 0.0)
    if ks:
        ax.errorbar(ks, e1s_m, yerr=e1s_e, fmt="o", color="#d62728", ms=6.5, capsize=3, label=r"$\Delta F_\Gamma(m=1)$ top 10%")
        ax.errorbar(ks, e7s_m, yerr=e7s_e, fmt="s", color="#1f77b4", ms=6.0, capsize=3, label=r"$\Delta F_\Gamma(m=7)$ top 10%")
        ax.errorbar(ks, eds_m, yerr=eds_e, fmt="^", color="#2ca02c", ms=6.5, capsize=3, label=r"$\Delta F_{\rm diss}$ top 10%")
        ax.axvline(3.0, color="k", linestyle=":", lw=1.1, alpha=0.7, label="Gaussian $K=3$")
        ax.axhline(0.0, color="k", linestyle="--", lw=1.0, alpha=0.7)
        ax.set_xlabel(r"Current-density kurtosis $K_{J_z} = \langle J_z^4\rangle/\langle J_z^2\rangle^2$", fontsize=10.2)
        ax.set_ylabel(r"Excess over surrogate $\Delta F_{\rm top\,10\%}$ (%)", fontsize=10.2)
        ax.set_title("(c) Excess Concentration Scales with Intermittency", fontsize=10.4, fontweight="bold")
        ax.legend(fontsize=7.3, loc="upper left", frameon=True, framealpha=0.92)
        style_axes(ax)

    fig.tight_layout()
    out = os.path.join(fig_dir, "fig4_validation_and_convergence.png")
    fig.savefig(out)
    plt.close(fig)
    print(f"Saved {out}")


def main():
    data_dir = sys.argv[1] if len(sys.argv) > 1 else DATA_DIR
    fig_dir = sys.argv[2] if len(sys.argv) > 2 else FIG_DIR
    os.makedirs(fig_dir, exist_ok=True)
    make_fig1(data_dir, fig_dir)
    make_fig2(data_dir, fig_dir)
    make_fig3(data_dir, fig_dir)
    make_fig4(data_dir, fig_dir)


if __name__ == "__main__":
    main()

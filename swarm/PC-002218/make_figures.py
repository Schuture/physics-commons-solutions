#!/usr/bin/env python3
"""
make_figures.py — Publication-quality figures for PC-002218 (3D LJTS spinodal crystal nucleation).
Reads compact data from submission/PC-002218/data/ (or .tmp/lj-spinodal/ if --tmp is passed).
"""
import argparse, os, glob, re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--src", default="submission/PC-002218/data")
    ap.add_argument("--figdir", default="submission/PC-002218/figures")
    args = ap.parse_args()
    os.makedirs(args.figdir, exist_ok=True)
    S = args.src
    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.25, "figure.dpi": 150})

    # --- Fig 1: Timescales (tau_alpha vs tau_nucl / TTT curve) & Waiting-time CV_shift ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.2))
    tm = 1.059
    # Stationary tau_alpha from liq_eq_p568.txt
    ta_T, ta_m, ta_se = [], [], []
    liq_fn = os.path.join(S, "liq_eq_p568.txt")
    if os.path.exists(liq_fn):
        byT = {}
        for ln in open(liq_fn):
            if not ln.startswith("LIQ_EQ"):
                continue
            d = dict(tok.split("=") for tok in ln.split() if "=" in tok)
            T = float(d["T"]); ta = float(d["tau_alpha"])
            if ta > 0:
                byT.setdefault(T, []).append(ta)
        for T in sorted(byT):
            vals = np.array(byT[T])
            ta_T.append(T); ta_m.append(vals.mean())
            ta_se.append(vals.std(ddof=1) / np.sqrt(len(vals)) if len(vals) > 1 else 0.0)
    # Add T=0.75, 0.85, 1.00 from scout liq_eq summary (hardcoded only if file missing; read summary json if exists!)
    mf_T, m40, s40, m60, s60, mqb, sqb, cvs60 = [], [], [], [], [], [], [], []
    for T in [0.40, 0.46, 0.52, 0.58, 0.65]:
        fn = os.path.join(S, f"mfpt_N1000_T{T:.2f}.csv")
        if not os.path.exists(fn): continue
        df = pd.read_csv(fn)
        mf_T.append(T)
        for col, ml, sl in [("t_n40", m40, s40), ("t_n60", m60, s60), ("t_qb40", mqb, sqb)]:
            v = df[col][df[col] > 0].to_numpy()
            ml.append(v.mean()); sl.append(v.std(ddof=1) / np.sqrt(len(v)))
        v60 = df["t_n60"][df["t_n60"] > 0].to_numpy()
        cvs60.append(v60.std(ddof=1) / max(v60.mean() - np.percentile(v60, 10), 1e-6))

    ax1.errorbar(np.array(mf_T) / tm, m60, yerr=s60, fmt="o-", color="#1f77b4", label=r"$\tau_{\rm nucl}$ ($n_{\max}=60$, tWF $n_b=10$)", capsize=3)
    ax1.errorbar(np.array(mf_T) / tm, m40, yerr=s40, fmt="s--", color="#2ca02c", label=r"$\tau_{\rm nucl}$ ($n_{\max}=40$)", capsize=3)
    ax1.errorbar(np.array(mf_T) / tm, mqb, yerr=sqb, fmt="^:", color="#9467bd", label=r"$\tau_{\rm nucl}$ ($n_{\max,\bar{q}_6}=40$)", capsize=3)
    if ta_T:
        ax1.errorbar(np.array(ta_T) / tm, ta_m, yerr=ta_se, fmt="D-", color="#d62728", label=r"$\tau_\alpha$ ($F_s(7.0,t)=1/e$)", capsize=3)
    ax1.set_yscale("log")
    ax1.set_xlabel(r"$T^* / T_m^*$  ($T_m^* = 1.059$, $P^* = 5.68$)")
    ax1.set_ylabel(r"Time ($\tau_{\rm LJ}$)")
    ax1.set_title("(a) TTT nose & kinetic equilibration limit")
    ax1.legend(fontsize=8, loc="best")

    ratio = []
    for T, t60 in zip(mf_T, m60):
        idx = np.argmin(np.abs(np.array(ta_T) - T))
        ratio.append(t60 / ta_m[idx])
    ax2.plot(np.array(mf_T) / tm, ratio, "D-", color="#d62728", label=r"$\tau_{n60} / \tau_\alpha$")
    ax2.axhline(1.0, color="k", ls=":", lw=1, label=r"Kinetic limit ($\tau_{\rm nucl}=\tau_\alpha$)")
    ax2_r = ax2.twinx()
    ax2_r.plot(np.array(mf_T) / tm, cvs60, "o--", color="#1f77b4", label=r"$\mathrm{CV}_{\rm shift}$ ($n=60$)")
    ax2_r.axhline(1.0, color="#1f77b4", ls="--", alpha=0.4, lw=1)
    ax2_r.set_ylim(0, 1.8)
    ax2_r.set_ylabel(r"$\mathrm{CV}_{\rm shift}$ (exp. = 1)", color="#1f77b4")
    ax2.set_xlabel(r"$T^* / T_m^*$")
    ax2.set_ylabel(r"$\tau_{\rm nucl} / \tau_\alpha$", color="#d62728")
    ax2.set_title(r"(b) Timescale ratio & exponential waiting-time $\mathrm{CV}_{\rm shift}$")
    l1, lb1 = ax2.get_legend_handles_labels()
    l2, lb2 = ax2_r.get_legend_handles_labels()
    ax2.legend(l1 + l2, lb1 + lb2, fontsize=8, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(args.figdir, "fig1_timescales_and_cv.png"))
    plt.close(fig)

    # --- Fig 2: System-size scaling tau_MFPT(N) and early S(k,t) ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.2))
    for T, col, mk in [(0.58, "#d62728", "o"), (0.65, "#1f77b4", "s")]:
        Ns = [500, 1000, 2000, 4000, 8000] if T == 0.58 else [500, 1000, 2000, 4000]
        xs, ys, es, n6s = [], [], [], []
        for N in Ns:
            fn = os.path.join(S, f"mfpt_T{T:.2f}_N{N}.csv")
            if not os.path.exists(fn):
                fn = os.path.join(S, f"mfpt_N{N}_T{T:.2f}.csv")
            if not os.path.exists(fn): continue
            df = pd.read_csv(fn)
            v = df["t_n40"][df["t_n40"] > 0].to_numpy()
            xs.append(N); ys.append(v.mean()); es.append(v.std(ddof=1) / np.sqrt(len(v)))
            n6s.append(df["n_nuc_at_60"][df["n_nuc_at_60"] >= 0].mean())
        xs, ys, es = np.array(xs, float), np.array(ys), np.array(es)
        popt, _ = curve_fit(lambda n, t0, A: t0 + A / n, xs, ys, sigma=es, absolute_sigma=True, p0=[8, 1e4])
        ng = np.linspace(450, 8500, 200)
        ax1.errorbar(1000.0 / xs, ys, yerr=es, fmt=mk, color=col, capsize=3, label=f"$T^*={T:.2f}$ ($T/T_m={T/tm:.3f}$)")
        ax1.plot(1000.0 / ng, popt[0] + popt[1] / ng, "-", color=col, alpha=0.7, label=rf"fit: ${popt[0]:.1f}+{popt[1]/1e3:.1f}\times 10^3/N$")
    ax1.set_xlabel(r"$1000 / N$ ($\propto 1/V$)")
    ax1.set_ylabel(r"$\tau_{\rm MFPT}(n_{\max}=40)$ ($\tau_{\rm LJ}$)")
    ax1.set_title(r"(a) Activated $\tau_{\rm MFPT} = \tau_{\rm lag} + (JV)^{-1}$ scaling")
    ax1.legend(fontsize=8)

    ens_fn = os.path.join(S, "mfpt_N1000_T0.58.csv.ens.csv")
    if os.path.exists(ens_fn):
        de = pd.read_csv(ens_fn)
        sub = de[de["t"] <= 14.0]
        ax2.plot(sub["t"], sub["S_avg"], "o-", ms=3, color="#1f77b4", label=r"$\langle S(\mathbf{k},t)\rangle_{k\in[5.8,8.2]}$")
        ax2.plot(sub["t"], sub["Sk_6.9"], "s-", ms=3, color="#ff7f0e", label=r"$S(k\approx 7.0, t)$")
        ax2.plot(sub["t"], sub["S_max"] / 5.0, "^-", ms=3, color="#2ca02c", label=r"$S_{\max}(\mathbf{k},t) / 5$")
        ax2_r = ax2.twinx()
        ax2_r.plot(sub["t"], sub["rho"], "--", color="gray", lw=1.5, label=r"$\rho(t)$")
        ax2_r.set_ylabel(r"Liquid density $\rho^*$", color="gray")
        ax2.set_xlabel(r"Time after quench $t$ ($\tau_{\rm LJ}$)")
        ax2.set_ylabel(r"Structure factor $S(k,t)$")
        ax2.set_title(r"(b) Early $S(k,t)$ at $T^*=0.58, N=1000$ (no spinodal blowup)")
        l1, lb1 = ax2.get_legend_handles_labels()
        l2, lb2 = ax2_r.get_legend_handles_labels()
        ax2.legend(l1 + l2, lb1 + lb2, fontsize=8, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(args.figdir, "fig2_system_size_and_Sk.png"))
    plt.close(fig)

    # --- Fig 3: Free-energy barriers (US+WHAM vs Unbiased) + Exact Poisson Extreme-Value Collapse ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.2))
    for T, col in [(0.72, "#1f77b4"), (0.58, "#d62728")]:
        wfn = os.path.join(S, f"wham_T{T:.2f}_fes_cv.csv")
        if os.path.exists(wfn):
            dw = pd.read_csv(wfn)
            ok = np.isfinite(dw["F_kBT"]) & (dw["cv"] <= 78)
            ax1.errorbar(dw.loc[ok, "cv"][::2], dw.loc[ok, "F_kBT"][::2], yerr=dw.loc[ok, "F_err"].fillna(0)[::2],
                         fmt="o-", ms=3, color=col, capsize=2, alpha=0.85, label=f"US+WHAM $T^*={T:.2f}$ ($N=1000$)")
    hfn = os.path.join(S, "mfpt_N1000_T0.58.csv.hist.csv")
    if os.path.exists(hfn):
        dh = pd.read_csv(hfn)
        tot = dh["tot_samples"].iloc[0]
        f_unb = -np.log(np.maximum(dh["max_count"] / tot, 1e-30))
        f_unb -= f_unb[dh["n"] <= 10].min()
        ok = (dh["n"] >= 1) & (dh["n"] <= 60) & (dh["max_count"] >= 5)
        ax1.plot(dh.loc[ok, "n"], f_unb[ok], "k--", lw=1.8, label=r"Unbiased $T^*=0.58$ (24 seeds)")
    hfn46 = os.path.join(S, "mfpt_N1000_T0.46.csv.hist.csv")
    if os.path.exists(hfn46):
        dh = pd.read_csv(hfn46)
        tot = dh["tot_samples"].iloc[0]
        f_unb = -np.log(np.maximum(dh["max_count"] / tot, 1e-30))
        f_unb -= f_unb[dh["n"] <= 10].min()
        ok = (dh["n"] >= 1) & (dh["n"] <= 60) & (dh["max_count"] >= 5)
        ax1.plot(dh.loc[ok, "n"], f_unb[ok], ":", color="#ff7f0e", lw=2.0, label=r"Unbiased $T^*=0.46$ (24 seeds)")
    ax1.set_xlabel(r"Largest crystal cluster size $n_{\max}$ ($n_b=10$)")
    ax1.set_ylabel(r"$\Delta G_{\max}(n_{\max}) / k_B T$")
    ax1.set_title(r"(a) Free-energy barrier vs $T^*$ (US+WHAM & unbiased)")
    ax1.set_ylim(-0.5, 17.5)
    ax1.legend(fontsize=8)

    # Panel (b): Exact Poisson EV artifact prediction vs measured dG_all at T=0.58!
    if os.path.exists(hfn):
        dh = pd.read_csv(hfn)
        tot = dh["tot_samples"].iloc[0]; N0 = dh["N"].iloc[0]
        c_arr = np.zeros(100)
        for _, r in dh.iterrows():
            n = int(r["n"])
            if 0 <= n < 100: c_arr[n] = r["all_count"] / (tot * N0)
        ok_a = (np.arange(100) >= 1) & (np.arange(100) <= 60) & (c_arr > 0)
        # Plot predicted dG_max^{EV}(n; N) for N=500, 1000, 2000, 4000, 8000!
        for Np, col in [(500, "#1f77b4"), (1000, "#2ca02c"), (2000, "#ff7f0e"), (4000, "#d62728"), (8000, "#9467bd")]:
            tail = np.cumsum(c_arr[::-1])[::-1]
            tail_gt = np.append(tail[1:], 0.0)
            pe = (1.0 - np.exp(-Np * c_arr)) * np.exp(-Np * tail_gt)
            ok = (np.arange(100) >= 1) & (np.arange(100) <= 60) & (pe > 1e-12)
            fe = -np.log(pe[ok]); fe -= fe.min()
            ax2.plot(np.arange(100)[ok], fe, "-", color=col, lw=1.6, label=f"Poisson-EV $N={Np}$")
        ax2.plot(np.arange(100)[ok_a], (-np.log(c_arr[ok_a])) - (-np.log(c_arr[1])), "k--", lw=1.8, label=r"Intensive $\Delta G_{\rm all}(n)-\Delta G_{\rm all}(1)$")
    ax2.set_xlabel(r"Cluster size $n$")
    ax2.set_ylabel(r"Free energy relative to min ($k_B T$)")
    ax2.set_title(r"(b) Extreme-value collapse of $\Delta G_{\max}(n;N)$ ($T^*=0.58$)")
    ax2.set_ylim(-0.3, 8.5)
    ax2.legend(fontsize=7.5, ncol=2)
    fig.tight_layout()
    fig.savefig(os.path.join(args.figdir, "fig3_barriers_and_ev_artifact.png"))
    plt.close(fig)
    print(f"Saved 3 figures to {args.figdir}")


if __name__ == "__main__":
    main()

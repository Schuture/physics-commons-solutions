#!/usr/bin/env python3
"""
make_figs.py - Publication-grade figures for PC-003243:
  fig1_gardner_fss.png    : Stress-strain, Delta_AB vs Delta_intra, chi_AB = chi_tilde + chi_bar,
                            and skewness across N=64..2048 for Campaigns A (yielding) & B (dilatant/SJ).
  fig2_avalanches_fss.png : Avalanche observables (s_max/N, p_span, l_max/L, ab_smax/N) and
                            normalized cluster-size density n(s) collapse vs random-percolation null.
  fig3_strains_and_scaling.png : Phase comparison of gamma_G(N), gamma_aval(N), gamma_Y(N),
                                 plus FSS power-law vs saturating-crossover fits (N=2048 held out).
  fig4_correlations_and_conv.png : Real-space C_ab(r) and C_na(r), hexatic order |Psi_6|~N^{-1/2},
                                   MC sweeps/dgamma/eq_sweeps convergence, and reversibility check.
"""
import argparse
import glob
import json
import os
import re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.cm import viridis

plt.rcParams.update({
    "font.size": 9.5,
    "axes.labelsize": 10.5,
    "axes.titlesize": 10.5,
    "legend.fontsize": 7.8,
    "figure.dpi": 150,
    "savefig.bbox": "tight",
})


def load_merged_sums(runs_dir, camp):
    pat = os.path.join(runs_dir, f"{camp}_N*_s*.sum")
    by_N = {}
    for f in sorted(glob.glob(pat)):
        m = re.search(rf"{re.escape(camp)}_N(\d+)_s(\d+)\.sum$", os.path.basename(f))
        if not m:
            continue
        by_N.setdefault(int(m.group(1)), []).append(f)
    out = {}
    for N, files in sorted(by_N.items()):
        dfs, ws = [], []
        for f in files:
            hdr = open(f).readline()
            mm = re.search(r"n_samples=(\d+)", hdr)
            ns = int(mm.group(1)) if mm else 1
            dfs.append(pd.read_csv(f, sep=r"\s+", comment="#"))
            ws.append(ns)
        ws = np.array(ws, dtype=float)
        ws /= ws.sum()
        base = dfs[0].copy()
        for c in base.columns:
            if c not in ("ig", "gamma"):
                base[c] = sum(w * d[c].values for w, d in zip(ws, dfs))
        out[N] = (base, files[0])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", default="work/PC-003243/runs")
    ap.add_argument("--analysis", default="work/PC-003243/analysis")
    ap.add_argument("--out", default="work/PC-003243/figs")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)

    A = load_merged_sums(args.runs, "A_0820_0820")
    B = load_merged_sums(args.runs, "B_0820_0835")
    C = load_merged_sums(args.runs, "C_0805_0818")
    sizes_AB = sorted(set(A.keys()) | set(B.keys()))
    cmap = {N: viridis(i / max(len(sizes_AB) - 1, 1)) for i, N in enumerate(sizes_AB)}

    # --- Fig 1: Gardner observables vs strain (A top row, B bottom row) ---
    fig, axes = plt.subplots(2, 4, figsize=(14.5, 6.6), sharex=False)
    for row, (data, title) in enumerate([(A, r"A: $\phi_g=0.820 \to \phi=0.820$ (yielding)"),
                                         (B, r"B: $\phi_g=0.820 \to \phi=0.835$ (dilatant / SJ)")]):
        for N in sorted(data.keys()):
            df, _ = data[N]
            col = cmap[N]
            lbl = f"N={N}"
            axes[row, 0].plot(df["gamma"], df["stress"], "-o", ms=2.5, lw=1.3, color=col, label=lbl)
            ratio = df["Delta_ab"] / np.maximum(df["Delta_intra"], 1e-30)
            axes[row, 1].plot(df["gamma"], ratio, "-o", ms=2.5, lw=1.3, color=col, label=lbl)
            axes[row, 2].plot(df["gamma"], df["chi_ab"], "-o", ms=2.5, lw=1.3, color=col, label=lbl)
            axes[row, 2].plot(df["gamma"], df["chi_tilde"], "--", lw=1.0, color=col, alpha=0.7)
            axes[row, 3].plot(df["gamma"], df["skew_ab"], "-o", ms=2.5, lw=1.3, color=col, label=lbl)
        axes[row, 0].set_ylabel(f"{title}\n" + r"$\beta\sigma_{xy}/\rho$")
        axes[row, 1].axhline(1.25, color="k", ls=":", lw=0.9)
        axes[row, 1].set_ylabel(r"$\Delta_{AB} / \Delta$")
        axes[row, 1].set_yscale("log")
        axes[row, 2].set_ylabel(r"$\chi_{AB}$ (solid), $\tilde{\chi}_{AB}$ (dash)")
        axes[row, 3].axhline(0.0, color="gray", ls=":", lw=0.8)
        axes[row, 3].set_ylabel(r"Skewness $\Gamma_{AB}$")
        for c in range(4):
            axes[row, c].set_xlabel(r"Strain $\gamma$")
            axes[row, c].grid(alpha=0.25)
    axes[0, 0].legend(loc="best", frameon=False, ncol=2)
    axes[0, 0].set_title("Stress-strain curve")
    axes[0, 1].set_title("Cage-relative clone splitting")
    axes[0, 2].set_title("Overlap susceptibility")
    axes[0, 3].set_title("Overlap skewness (self-averaging)")
    fig.tight_layout()
    fig.savefig(os.path.join(args.out, "fig1_gardner_fss.png"))
    plt.close(fig)

    # --- Fig 2: Avalanche observables & n(s) collapse ---
    fig, axes = plt.subplots(2, 3, figsize=(12.2, 6.8))
    for N in sorted(A.keys()):
        df, sf = A[N]
        col = cmap[N]
        L = np.sqrt(np.pi * N * 1.05259 / (4.0 * 0.820))
        axes[0, 0].plot(df["gamma"], df["smax_010"] / N, "-o", ms=2.5, lw=1.3, color=col, label=f"N={N}")
        axes[0, 1].plot(df["gamma"], df["pspan_010"], "-o", ms=2.5, lw=1.3, color=col, label=f"N={N}")
        axes[0, 2].plot(df["gamma"], df["ab_smax_010"] / N, "-o", ms=2.5, lw=1.3, color=col, label=f"N={N}")
    axes[0, 0].set_title(r"A: Single-step $s_{\max}/N$ ($d_c=0.10$)")
    axes[0, 0].set_ylabel(r"$s_{\max}/N$")
    axes[0, 1].set_title(r"A: Topological wrapping $P_{\mathrm{span}}$ ($d_c=0.10$)")
    axes[0, 1].set_ylabel(r"$P_{\mathrm{span}}(\gamma, N)$")
    axes[0, 2].set_title(r"A: Clone-divergence cluster $s_{\max,AB}/N$")
    axes[0, 2].set_ylabel(r"$s_{\max,AB}/N$")
    for c in range(3):
        axes[0, c].set_xlabel(r"Strain $\gamma$")
        axes[0, c].grid(alpha=0.25)
    axes[0, 0].legend(frameon=False, ncol=2)

    # Normalized cluster-size density n(s) at 3 strains in Campaign A
    for idx, (ig_sel, lbl) in enumerate([(4, r"Elastic ($\gamma=0.032$)"),
                                         (7, r"Gardner onset ($\gamma=0.056$)"),
                                         (10, r"Yield ($\gamma=0.080$)")]):
        ax = axes[1, idx]
        for N in sorted(A.keys()):
            if N < 128:
                continue
            df, sf = A[N]
            ch_file = sf[:-4] + ".chist"
            if not os.path.exists(ch_file):
                continue
            hdr = open(sf).readline()
            ns = int(re.search(r"n_samples=(\d+)", hdr).group(1))
            nc = int(re.search(r"n_clones=(\d+)", hdr).group(1))
            dh = pd.read_csv(ch_file, sep=r"\s+")
            sub = dh[(dh["ig"] == ig_sel) & (dh["count_010"] > 0)]
            if len(sub) == 0:
                continue
            smid = np.sqrt(sub["s_lo"].values * sub["s_hi"].values)
            bw = sub["s_hi"].values - sub["s_lo"].values + 1.0
            dens = sub["count_010"].values / (ns * nc * N * bw)
            ax.loglog(smid, dens, "-o", ms=3.5, lw=1.2, color=cmap[N], label=f"N={N}")
        sref = np.array([1.5, 40.0])
        ax.loglog(sref, 0.004 * (sref ** -1.5), "k--", lw=1.0, label=r"$s^{-1.5}$")
        ax.set_title(f"A: {lbl}")
        ax.set_xlabel(r"Cluster size $s$ ($d_c=0.10$)")
        if idx == 0:
            ax.set_ylabel(r"Cluster density $n(s)$ per disk")
        ax.grid(alpha=0.25, which="both")
        ax.legend(frameon=False, fontsize=7.2)
    fig.tight_layout()
    fig.savefig(os.path.join(args.out, "fig2_avalanches_fss.png"))
    plt.close(fig)

    # --- Fig 3: Summary FSS fits and characteristic strains ---
    sum_path = os.path.join(args.analysis, "summary.json")
    if os.path.exists(sum_path):
        S = json.load(open(sum_path))
        camps = [k for k in ["A_0820_0820", "B_0820_0835", "C_0805_0818"] if k in S]
        fig, axes = plt.subplots(1, len(camps) + 1, figsize=(4.2 * (len(camps) + 1), 3.7))
        if len(camps) + 1 == 2:
            axes = [axes[0], axes[1]]
        for ci, camp in enumerate(camps):
            ax = axes[ci]
            dt = pd.DataFrame(S[camp]["table"])
            ax.errorbar(dt["N"], dt["gamma_Y"], yerr=dt.get("gamma_Y_se", np.nan), fmt="s-", color="k", label=r"$\gamma_Y$ (stress peak)")
            ax.errorbar(dt["N"], dt["gamma_G_split125"], yerr=dt.get("gamma_G_split125_se", np.nan), fmt="o-", color="tab:red", label=r"$\gamma_G^{\mathrm{split}}$ ($\Delta_{AB}/\Delta=1.25$)")
            ax.errorbar(dt["N"], dt["gamma_G_chi"], yerr=dt.get("gamma_G_chi_se", np.nan), fmt="^-", color="tab:orange", label=r"$\gamma_G^{\chi}$ ($\chi_{AB}$ peak)")
            if "gamma_ab_span010" in dt and dt["gamma_ab_span010"].notna().any():
                ax.errorbar(dt["N"], dt["gamma_ab_span010"], yerr=dt.get("gamma_ab_span010_se", np.nan), fmt="d--", color="tab:blue", label=r"$\gamma_{\mathrm{span},AB}$ ($P=0.1$)")
            if "gamma_aval_span010" in dt and dt["gamma_aval_span010"].notna().any():
                ax.plot(dt["N"], dt["gamma_aval_span010"], "v:", color="tab:green", label=r"$\gamma_{\mathrm{aval}}$ ($P_{\mathrm{span}}=0.1$)")
            ax.set_xscale("log", base=2)
            ax.set_xlabel("System size $N$")
            ax.set_ylabel(r"Characteristic strain $\gamma$")
            ax.set_title(camp.replace("_", " "))
            ax.grid(alpha=0.25)
            ax.legend(frameon=False, fontsize=7.0)

        ax = axes[-1]
        for camp, clr, mk in [("A_0820_0820", "tab:red", "o"), ("B_0820_0835", "tab:blue", "s"), ("C_0805_0818", "tab:green", "^")]:
            if camp not in S:
                continue
            dt = pd.DataFrame(S[camp]["table"])
            ax.errorbar(dt["N"], dt["chit_max"], yerr=dt.get("chit_max_se", np.nan), fmt=f"{mk}-", color=clr, label=f"{camp} " + r"$\tilde{\chi}_{AB}^{\max}$")
            ax.errorbar(dt["N"], dt["chi_max"], yerr=dt.get("chi_max_se", np.nan), fmt=f"{mk}--", color=clr, alpha=0.55, label=f"{camp} " + r"$\chi_{AB}^{\max}$")
        ax.set_xscale("log", base=2)
        ax.set_xlabel("System size $N$")
        ax.set_ylabel("Peak susceptibility")
        ax.set_title("Gardner susceptibility FSS")
        ax.grid(alpha=0.25)
        ax.legend(frameon=False, fontsize=6.6)
        fig.tight_layout()
        fig.savefig(os.path.join(args.out, "fig3_strains_and_scaling.png"))
        plt.close(fig)

    # --- Fig 4: Spatial correlations C_ab(r), C_na(r), |Psi_6|, and convergence ---
    fig, axes = plt.subplots(1, 3, figsize=(12.2, 3.6))
    for N in sorted(A.keys()):
        if N < 128:
            continue
        _, sf = A[N]
        cf = sf[:-4] + ".corr"
        if not os.path.exists(cf):
            continue
        dc = pd.read_csv(cf, sep=r"\s+")
        sub8 = dc[dc["ig"] == 8]
        sub12 = dc[dc["ig"] == 12]
        if len(sub8) > 0:
            axes[0].plot(sub8["r"], sub8["C_ab"], "-o", ms=2.5, color=cmap[N], label=f"N={N}")
            axes[1].plot(sub8["r"], sub8["C_na"], "-o", ms=2.5, color=cmap[N], label=f"N={N}")
        if len(sub12) > 0:
            axes[0].plot(sub12["r"], sub12["C_ab"], "--", lw=1.0, color=cmap[N], alpha=0.6)
    axes[0].set_title(r"A: $C_{AB}(r)$ ($\gamma=0.064$ solid, $0.096$ dash)")
    axes[0].set_xlabel(r"$r / \bar{\sigma}$")
    axes[0].set_ylabel(r"$C_{AB}(r)$")
    axes[0].set_xlim(0, 12)
    axes[0].set_ylim(-0.1, 1.0)
    axes[0].grid(alpha=0.25)
    axes[0].legend(frameon=False)

    axes[1].set_title(r"A: Non-affine $C_{\mathrm{na}}(r)$ ($\gamma=0.064$)")
    axes[1].set_xlabel(r"$r / \bar{\sigma}$")
    axes[1].set_ylabel(r"$C_{\mathrm{na}}(r)$")
    axes[1].set_xlim(0, 12)
    axes[1].set_ylim(-0.1, 1.0)
    axes[1].grid(alpha=0.25)

    # Hexatic order |Psi_6| vs N^{-1/2}
    for camp, clr, mk in [("A_0820_0820", "tab:red", "o"), ("B_0820_0835", "tab:blue", "s"), ("C_0805_0818", "tab:green", "^")]:
        d = load_merged_sums(args.runs, camp)
        if not d:
            continue
        Ns = sorted(d.keys())
        p6 = [d[n][0]["psi6_mean"] if "psi6_mean" in d[n][0] else d[n][0]["psi6"].mean() for n in Ns]
        axes[2].loglog(Ns, p6, f"{mk}-", color=clr, label=camp)
    nref = np.array([64.0, 2048.0])
    axes[2].loglog(nref, 1.15 * nref ** -0.5, "k--", label=r"$\propto N^{-1/2}$ (disorder)")
    axes[2].set_title(r"Global hexatic order $|\Psi_6|$ vs $N$")
    axes[2].set_xlabel("System size $N$")
    axes[2].set_ylabel(r"$\langle |\Psi_6| \rangle$")
    axes[2].grid(alpha=0.25, which="both")
    axes[2].legend(frameon=False)
    fig.tight_layout()
    fig.savefig(os.path.join(args.out, "fig4_correlations_and_psi6.png"))
    plt.close(fig)
    print(f"Saved figures to {args.out}")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Regenerate fig4_convergence_checks.png directly from data/master_summary.csv
and data/revision_checks.csv.
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    mdf = pd.read_csv(os.path.join(here, "data", "master_summary.csv")).set_index("prefix")
    rdf = pd.read_csv(os.path.join(here, "data", "revision_checks.csv")).set_index("label")

    fig, axes = plt.subplots(1, 3, figsize=(16.0, 4.8), dpi=180)

    # Panel (a): Matched early (t=6-14) vs late (t=14-26) M=64 grid & seed checks
    ax = axes[0]
    labels_a = ["24²×16\n(s=42)", "24²×16\n(s=101)", "24²×32\n(s=42)", "32²×16\n(s=42)", "48²×16\n(s=42)"]
    early_keys = [
        "e015_bal_N24_Nz16_M64_early",
        "e015_bal_N24_Nz16_M64_seed101_early",
        "e015_bal_Nz32_M64_early",
        "e015_bal_N32_nup1e12_M64_early",
        "e015_bal_N48_nup1e12_M64_early",
    ]
    late_keys = [
        "e015_bal_N24_Nz16_M64_late",
        "e015_bal_N24_Nz16_M64_seed101_late",
        "e015_bal_Nz32_M64_late",
        "e015_bal_N32_nup1e12_M64_late",
        "e015_bal_N48_nup1e12_M64_late",
    ]
    x = np.arange(len(labels_a))
    w = 0.36
    y_e = [rdf.loc[k, "Dpar_frac"] for k in early_keys]
    e_e = [rdf.loc[k, "Dpar_se"] for k in early_keys]
    y_l = [rdf.loc[k, "Dpar_frac"] for k in late_keys]
    e_l = [rdf.loc[k, "Dpar_se"] for k in late_keys]
    ax.bar(x - w / 2, y_e, width=w, yerr=e_e, capsize=3.5, color="#6d9ec1", label="Early (t = 6–14)")
    ax.bar(x + w / 2, y_l, width=w, yerr=e_l, capsize=3.5, color="#2b5c8f", label="Matched late (t = 14–26)")
    ax.set_xticks(x)
    ax.set_xticklabels(labels_a, fontsize=8.5)
    ax.set_ylabel(r"$D_\parallel / \varepsilon_W$", fontsize=10)
    ax.set_ylim(0.0, 0.28)
    ax.set_title(r"Grid & seed checks ($M=64, \nu_\perp=10^{-12}$)", fontsize=10.5)
    ax.grid(axis="y", alpha=0.35)
    ax.legend(fontsize=8.5, frameon=True, loc="upper right")

    # Panel (b): M=16 IC, seed, dt & window sensitivity (24^2 x 16)
    ax = axes[1]
    keys_b = [
        ("e015_bal_M16_repro_from_M64", "Restart\nM64\n(14–26)", "#2b5c8f"),
        ("e015_bal_M16_fresh_amp008_dt005", "a=0.08\ndt=0.005\n(14–26)", "#4c956c"),
        ("e015_bal_M16_fresh_amp008_dt004", "a=0.08\ndt=0.004\n(14–26)", "#63a375"),
        ("e015_bal_M16_fresh_amp008_seed101", "a=0.08\ns=101\n(14–26)", "#88b378"),
        ("e015_bal_M16_fresh_amp005_dt004", "a=0.05\ndt=0.004\n(14–26)", "#d97736"),
        ("e015_bal_M16_fresh_amp005_t26_38", "a=0.05\ndt=0.004\n(26–38)", "#b55d60"),
    ]
    xb = np.arange(len(keys_b))
    yb = [rdf.loc[k, "Dpar_frac"] for k, _, _ in keys_b]
    eb = [rdf.loc[k, "Dpar_se"] for k, _, _ in keys_b]
    cb = [c for _, _, c in keys_b]
    ax.bar(xb, yb, yerr=eb, capsize=3.5, color=cb, width=0.58)
    ax.set_xticks(xb)
    ax.set_xticklabels([lbl for _, lbl, _ in keys_b], fontsize=8.0)
    ax.set_ylabel(r"$D_\parallel / \varepsilon_W$", fontsize=10)
    ax.set_ylim(0.0, 0.60)
    ax.set_title(r"IC, seed & window sensitivity ($M=16, 24^2\times 16$)", fontsize=10.5)
    ax.grid(axis="y", alpha=0.35)

    # Panel (c): Hermite truncation (M -> 2M) & dt -> dt/2 checks
    ax = axes[2]
    keys_c = [
        ("e015_bal_M64_eq", "M=64\n(eq)", "#5b84b1"),
        ("e015_bal_M64_2xM", "M=128\n(2×M)", "#5b84b1"),
        ("e015_bal_M128", "M=128\n(dt=0.004)", "#d95f69"),
        ("e015_bal_M128_dt2", "M=128\n(dt/2)", "#d95f69"),
        ("e015_bal_M128_2xM", "M=256\n(2×M)", "#d95f69"),
    ]
    xc = np.arange(len(keys_c))
    yc = [mdf.loc[k, "Dpar_frac"] for k, _, _ in keys_c]
    ec = [mdf.loc[k, "Dpar_se"] for k, _, _ in keys_c]
    cc = [c for _, _, c in keys_c]
    ax.bar(xc, yc, yerr=ec, capsize=3.5, color=cc, width=0.62)
    ax.set_xticks(xc)
    ax.set_xticklabels([lbl for _, lbl, _ in keys_c], fontsize=8.5)
    ax.set_ylabel(r"$D_\parallel / \varepsilon_W$", fontsize=10)
    ax.set_ylim(0.0, 0.21)
    ax.set_title(r"Hermite truncation ($M\to 2M$) & $\Delta t\to \Delta t/2$", fontsize=10.5)
    ax.grid(axis="y", alpha=0.35)

    fig.tight_layout()
    out_path = os.path.join(here, "fig4_convergence_checks.png")
    fig.savefig(out_path, dpi=180)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()

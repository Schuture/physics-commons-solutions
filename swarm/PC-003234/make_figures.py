#!/usr/bin/env python3
"""Generate publication-quality diagnostic figures for PC-003234."""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import argparse
import csv
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import load_roskilde as lr
import analyze_roskilde as ar

ROOT = Path(__file__).resolve().parent
RES = ROOT / "results"
FIG = ROOT / "figures"
FIG.mkdir(parents=True, exist_ok=True)


def fig1_theory(data_dir: Path):
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.6))
    lib = ar.ModelLibrary(cache_path=data_dir / "model_lib_cache.npz")

    # (a) Spectral shape comparison
    ax = axes[0]
    m = (lib.dl >= -1.8) & (lib.dl <= 3.0)
    x = lib.dl[m]
    ax.plot(x, lib.gg_050[m], "k-", lw=2.3, label=r"GG($\alpha=2,\beta=0.50$)")
    ax.plot(x, lib.kww_067[m], "r--", lw=1.9, label=r"KWW($\beta_K=0.67$) [PRX 2026]")
    ax.plot(x, lib.cd_050[m], "b-.", lw=1.6, label=r"CD($\beta_{CD}=0.50$)")
    ax.plot(x, lib.kww_050[m], "g:", lw=1.8, label=r"KWW($\beta_K=0.50$)")
    cd39 = lib.eval_cd(x, 0.39)
    ax.plot(x, cd39, color="tab:orange", ls="--", lw=1.4, label=r"CD($\beta_{CD}=0.39$)")
    ax.set_xlim(-1.8, 3.0)
    ax.set_ylim(-2.2, 0.1)
    ax.set_xlabel(r"$\log_{10}(\nu / \nu_{\max})$")
    ax.set_ylabel(r"$\log_{10}(\chi'' / \chi''_{\max})$")
    ax.set_title("(a) Model Line Shapes (Peak-Normalized)")
    ax.legend(fontsize=7.8, loc="lower left")
    ax.grid(alpha=0.25)

    # (b) Estimator bias: beta_min(Omega_max) vs nominal beta_param
    ax = axes[1]
    rows = list(csv.DictReader(open(RES / "estimator_table.csv")))
    for fam, col, ls, lbl in [
        ("GG_a2", "k", "-", r"GG($\alpha=2,\beta$): $\Omega=2.0$"),
        ("CD", "tab:blue", "-.", r"CD($\beta$): $\Omega=2.0$"),
        ("KWW", "tab:red", "--", r"KWW($\beta$): $\Omega=2.0$"),
    ]:
        sub = [r for r in rows if r["family"] == fam]
        bx = [float(r["beta_param"]) for r in sub]
        by = [float(r["beta_min_2.0"]) for r in sub]
        ax.plot(bx, by, color=col, ls=ls, marker="o", ms=3.5, lw=1.7, label=lbl)
    sub_gg = [r for r in rows if r["family"] == "GG_a2"]
    ax.plot([float(r["beta_param"]) for r in sub_gg], [float(r["beta_min_5.0"]) for r in sub_gg],
            color="gray", ls=":", lw=1.5, label=r"GG($\alpha=2,\beta$): $\Omega=5.0$")
    ax.plot([0.35, 1.0], [0.35, 1.0], "k:", alpha=0.35, lw=1.0)
    ax.axhline(0.5, color="gray", ls="--", alpha=0.4, lw=1.0)
    ax.set_xlabel(r"Nominal parameter $\beta$")
    ax.set_ylabel(r"$-\min\, d\log_{10}\chi'' / d\log_{10}\nu$")
    ax.set_title(r"(b) Finite-Window Slope Bias ($\Omega_{\max}=2.0$ dec)")
    ax.legend(fontsize=7.8, loc="upper left")
    ax.grid(alpha=0.25)

    # (c) Self + cross-correlation phase diagram
    ax = axes[2]
    prows = list(csv.DictReader(open(RES / "self_cross_phase.csv")))
    gks = sorted(set(float(r["g_K"]) for r in prows if float(r["g_K"]) >= 1.0))
    rs = sorted(set(float(r["r_wc_ws"]) for r in prows))
    Z = np.full((len(rs), len(gks)), np.nan)
    P = np.zeros((len(rs), len(gks)))
    for r in prows:
        gk = float(r["g_K"])
        if gk < 1.0 or r["beta_min_2.0"] == "":
            continue
        i = rs.index(float(r["r_wc_ws"]))
        j = gks.index(gk)
        Z[i, j] = float(r["beta_min_2.0"])
        P[i, j] = int(r["n_peaks"])
    im = ax.pcolormesh(np.arange(len(gks)), np.arange(len(rs)), Z, vmin=0.45, vmax=1.0,
                       cmap="viridis", shading="nearest")
    cbar = fig.colorbar(im, ax=ax)
    cbar.set_label(r"$\beta_{\min}(\Omega_{\max}=2.0)$")
    # Mark bimodal points
    bi_y, bi_x = np.where(P >= 2)
    ax.scatter(bi_x, bi_y, s=22, facecolors="none", edgecolors="red", lw=1.1, label="Bimodal (2 peaks)")
    ax.set_xticks(np.arange(len(gks))[::2])
    ax.set_xticklabels([f"{g:.1f}" for g in gks[::2]])
    ax.set_yticks(np.arange(len(rs))[::2])
    ax.set_yticklabels([f"{rv:.2g}" for rv in rs[::2]])
    ax.set_xlabel(r"Kirkwood factor $g_K$")
    ax.set_ylabel(r"Frequency ratio $r = \omega_c / \omega_s$")
    ax.set_title(r"(c) Self GG(2,0.5) + Debye Cross-Mode")
    ax.legend(fontsize=7.8, loc="lower left")

    fig.tight_layout()
    fig.savefig(FIG / "fig1_theory_audit.png", dpi=180)
    plt.close(fig)


def fig2_paired(data_dir: Path):
    lib = ar.ModelLibrary(cache_path=data_dir / "model_lib_cache.npz")
    recs = lr.load_all(data_dir / "extracted")
    by_lm = defaultdict(list)
    for r in recs:
        if r.modality in ("diel", "shear_G"):
            meta, st = ar.extract_peak_and_metrics(r)
            if st == "ok" and ar.peak_coverage_reason(meta) == "ok":
                by_lm[(r.liquid, r.modality)].append((r, meta))

    show = ["DC704", "5PPE", "DC705", "Squalane", "TPE", "DHIQ", "DEP", "PG", "126HT", "Glycerol", "2-butanol", "2E1H"]
    fig, axes = plt.subplots(3, 4, figsize=(14.5, 9.5), sharex=True, sharey=True)
    for ax, liq in zip(axes.ravel(), show):
        ds = by_lm.get((liq, "diel"), [])
        ss = by_lm.get((liq, "shear_G"), [])
        if ds and ss:
            do, so = min(((d, s) for d in ds for s in ss),
                         key=lambda p: abs(p[0][1]["log10_fmax"] - p[1][1]["log10_fmax"]) + 0.03 * abs(p[0][1]["log10_fmax"] - 0.5))
            ax.plot(do[1]["_dl"], do[1]["_lyn"], "b-", lw=1.7, label=f"Diel ({do[0].temp_K:.0f}K)")
            ax.plot(so[1]["_dl"], so[1]["_lyn"], "r-", lw=1.7, alpha=0.85, label=f"Shear G'' ({so[0].temp_K:.0f}K)")
        ax.plot(lib.dl, lib.gg_050, "k--", lw=1.2, alpha=0.8, label="GG(2,0.5)")
        ax.plot(lib.dl, lib.kww_067, "g:", lw=1.2, alpha=0.85, label="KWW(0.67)")
        ax.set_title(liq, fontsize=10, fontweight="bold")
        ax.set_xlim(-1.5, 2.8)
        ax.set_ylim(-2.1, 0.12)
        ax.grid(alpha=0.2)
        ax.legend(fontsize=6.5, loc="lower left")
    for ax in axes[-1]:
        ax.set_xlabel(r"$\log_{10}(\nu / \nu_{\max})$")
    for ax in axes[:, 0]:
        ax.set_ylabel(r"$\log_{10}(\chi'' / \chi''_{\max})$")
    fig.suptitle("Matched-Time-Scale Dielectric vs Shear Modulus Loss Peaks (Roskilde Open Data)", fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(FIG / "fig2_paired_diel_shear.png", dpi=180)
    plt.close(fig)


def fig3_octanol(data_dir: Path):
    lib = ar.ModelLibrary(cache_path=data_dir / "model_lib_cache.npz")
    recs = lr.load_all(data_dir / "extracted")
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6), sharey=True)
    colors = plt.cm.plasma(np.linspace(0.1, 0.85, 5))
    for k, col in zip([2, 3, 4, 5, 6], colors):
        liq = f"{k}M3H"
        for ax, mod in zip(axes, ["diel", "shear_G"]):
            cand = [r for r in recs if r.dataset == "JCP141_2014" and r.liquid == liq and r.modality == mod]
            if not cand:
                continue
            meta, st = ar.extract_peak_and_metrics(cand[0])
            if st == "ok":
                ax.plot(meta["_dl"], meta["_lyn"], color=col, lw=1.8, label=liq)
    for ax, ttl in zip(axes, [r"(a) Dielectric $\varepsilon''$ (182.5 K): ring $\to$ chain",
                              r"(b) Shear Modulus $G''$ (182.5 K): nearly invariant"]):
        ax.plot(lib.dl, lib.gg_050, "k--", lw=1.4, label="GG(2,0.5)")
        ax.plot(lib.dl, lib.kww_067, "g:", lw=1.4, label="KWW(0.67)")
        ax.set_xlim(-1.5, 2.5)
        ax.set_ylim(-2.0, 0.12)
        ax.set_xlabel(r"$\log_{10}(\nu / \nu_{\max})$")
        ax.set_title(ttl)
        ax.grid(alpha=0.25)
        ax.legend(fontsize=8, loc="lower left")
    axes[0].set_ylabel(r"$\log_{10}(\chi'' / \chi''_{\max})$")
    fig.suptitle(r"Octanol Structural Isomers $x$-methyl-3-heptanol ($T=182.5$ K, JCP 141, 101104)", fontsize=11.5)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(FIG / "fig3_octanol_isomers.png", dpi=180)
    plt.close(fig)


def fig4_landscape_and_tts():
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 6.5))
    lrows = list(csv.DictReader(open(RES / "liquid_modality_summary.csv")))
    erows = list(csv.DictReader(open(RES / "estimator_table.csv")))

    # (a) (w_1/2, beta_min_2.0) map
    ax = axes[0]
    for fam, col, ls, lbl in [
        ("GG_a2", "k", "-", r"GG($2,\beta$)"),
        ("CD", "tab:blue", "-.", r"CD($\beta$)"),
        ("KWW", "tab:red", "--", r"KWW($\beta$)"),
    ]:
        sub = [r for r in erows if r["family"] == fam]
        ax.plot([float(r["w_half_dec"]) for r in sub], [float(r["beta_min_2.0"]) for r in sub],
                color=col, ls=ls, lw=1.6, label=lbl, zorder=2)

    cmap_cls = {
        "apolar": ("tab:green", "apolar/weakly polar vdW"),
        "polar": ("tab:blue", "polar vdW / phthalates / phosphates"),
        "H_bonded": ("tab:purple", "H-bonded polyols / phenols / amines"),
        "mono": ("tab:red", "monoalcohols"),
        "other": ("tab:orange", "oligomers / mixtures"),
    }
    seen = set()
    for r in lrows:
        if r["med_beta_min_2.0"] == "" or r["modality"] == "bulk_K":
            continue
        cc = r["chem_class"]
        if cc.startswith("apolar") or cc.startswith("weakly"):
            key = "apolar"
        elif cc.startswith("polar"):
            key = "polar"
        elif cc.startswith("mono"):
            key = "mono"
        elif cc.startswith("H_bonded") and "mixture" not in cc:
            key = "H_bonded"
        else:
            key = "other"
        col, clbl = cmap_cls[key]
        mk = "o" if r["modality"] == "diel" else "^"
        lbl = f"{clbl} (○ diel, △ shear)" if key not in seen else None
        seen.add(key)
        ax.scatter(float(r["med_w_half"]), float(r["med_beta_min_2.0"]), c=col, marker=mk,
                   s=45, alpha=0.82, edgecolors="k", linewidths=0.4, zorder=4, label=lbl)
    # Highlight GG(2,0.5) and KWW(0.67)
    ax.scatter([1.9666], [0.468], s=140, marker="*", c="gold", edgecolors="k", zorder=6, label="GG(2,0.50)")
    ax.scatter([1.6497], [0.646], s=110, marker="D", c="crimson", edgecolors="k", zorder=6, label="KWW(0.67)")
    ax.set_xlim(1.05, 5.25)
    ax.set_ylim(0.05, 1.02)
    ax.set_xlabel(r"Full width at half maximum $w_{1/2}$ [decades]")
    ax.set_ylabel(r"$\beta_{\min}(\Omega_{\max}=2.0)$")
    ax.set_title("(a) Survey medians and model curves")
    ax.legend(fontsize=6.4, ncol=2, loc="upper center", bbox_to_anchor=(0.5, -0.20))
    ax.grid(alpha=0.25)

    # (b) Same dielectric selection as Fig. 5d. Shear uses nominal QC.
    ax = axes[1]
    prows = list(csv.DictReader(open(RES / "per_spectrum_metrics.csv")))
    with (RES / "band_limited_dielectric.csv").open() as f:
        band = list(csv.DictReader(f))
    tracks = [
        ("DC704", "diel", "tab:green", "o", "DC704 diel"),
        ("DC704", "shear_G", "tab:green", "^", "DC704 shear"),
        ("5PPE", "diel", "tab:olive", "o", "5PPE diel"),
        ("Glycerol", "diel", "tab:purple", "o", "Glycerol diel"),
        ("Glycerol", "shear_G", "tab:purple", "^", "Glycerol shear"),
        ("PG", "diel", "tab:blue", "o", "PG diel"),
        ("DEP", "diel", "tab:cyan", "o", "DEP diel"),
        ("Xylitol", "diel", "tab:pink", "o", "Xylitol diel"),
        ("Sorbitol", "diel", "tab:brown", "o", "Sorbitol diel"),
        ("TolPyr", "diel", "tab:gray", "o", "TolPyr diel"),
        ("2E1H", "shear_G", "tab:red", "^", "2E1H shear"),
    ]
    for liq, mod, col, mk, lbl in tracks:
        if mod == "diel":
            sub = [r for r in band if r["liquid"] == liq]
        else:
            sub = [r for r in prows if r["liquid"] == liq and r["modality"] == mod]
        if len(sub) < 3:
            continue
        sub.sort(key=lambda r: float(r["log10_fmax"]))
        ax.plot([float(r["log10_fmax"]) for r in sub], [float(r["beta_GG2_free"]) for r in sub],
                color=col, marker=mk, ms=4.0, lw=1.3, alpha=0.85, label=lbl)
    ax.axhline(0.50, color="k", ls="--", lw=1.3, label=r"GG(2, 0.50)")
    ax.set_xlabel(r"$\log_{10}(\nu_{\max}\ /\ \mathrm{Hz})$   (cooler $\leftarrow$ | $\rightarrow$ warmer)")
    ax.set_ylabel(r"Best-fit $\beta_{\mathrm{GG}}(\alpha=2)$ on $[-0.8, 1.5]$")
    ax.set_title(r"(b) Dielectric (full window at ≤100 kHz) and shear")
    ax.set_ylim(0.15, 1.36)
    ax.legend(fontsize=6.8, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.20))
    ax.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(FIG / "fig4_landscape_and_tts.png", dpi=180)
    plt.close(fig)


def fig6_dc704_residuals():
    """Two coordinate systems for the same residuals around the cutoff."""
    import json

    with (RES / "dc704_residuals.csv").open() as f:
        rows = list(csv.DictReader(f))
    info = json.loads((RES / "frequency_audit.json").read_text())
    cap = info["cap_Hz_inclusive"]
    panels = (("freq_Hz", "(a) Absolute frequency", r"$\nu$  (kHz)"),
              ("x_from_full_peak", "(b) Frequency relative to the peak",
               r"$\log_{10}(\nu/\nu_{\max})$"))
    fig, axes = plt.subplots(1, 2, sharey=True, figsize=(11.8, 4.75))
    fig.subplots_adjust(left=0.10, right=0.985, bottom=0.21, top=0.78, wspace=0.095)
    colors = ("#004f72", "#088176", "#b05f00", "#913b74")
    markers = ("o", "s", "^", "D")
    for ax, (key, title, xlabel) in zip(axes, panels):
        ax.set_title(title, fontsize=11.5, loc="left", pad=9)
        ax.set_xlabel(xlabel)
        ax.axhline(0, lw=0.8, color="#455567", ls="--")
        ax.grid(axis="y", alpha=0.22)
        ax.spines[["right", "top"]].set_visible(False)
        if key == "freq_Hz":
            ax.axvspan(53, cap/1e3, facecolor="#e7eef3", zorder=-2)
            ax.axvline(cap/1e3, color="#667c8d", lw=1, zorder=-1)
            ax.set_xticks([60, 100, 150, 200, 250, 300])
            ax.set_xlim(53, 307)
            ax.text(76, -0.020, "In fit", ha="center", fontsize=9, color="#456073")
            ax.text(119, -0.020, "Held out", ha="center", fontsize=9, color="#456073")
        ax.set_ylim(-0.025, 0.005)
        for diag, color, mk in zip(info["DC704_held_out"], colors, markers):
            temp = diag["temp_K"]
            sub = [r for r in rows if float(r["temp_K"]) == temp
                   and 60_000 <= float(r["freq_Hz"]) <= 300_000]
            x = np.array([float(r[key]) for r in sub])
            if key == "freq_Hz":
                x = x / 1e3
            y = np.array([float(r["log10_obs_minus_model"]) for r in sub])
            test = np.array([r["held_out"] == "1" for r in sub])
            ax.plot(x, y, lw=1.5, color=color)
            ax.plot(x[~test], y[~test], ls="none", marker=mk, ms=4.6, mfc="white", mec=color)
            ax.plot(x[test], y[test], ls="none", marker=mk, ms=5, color=color, label=f"{temp:.1f} K")
            hit = diag["first_pair_below_minus_2_RMSE"]
            if hit:
                i = next(i for i, row in enumerate(sub) if float(row["freq_Hz"]) == hit["freq_Hz"])
                ax.scatter(x[i], y[i], marker="o", s=120, linewidths=0.9, facecolors="none",
                           edgecolors=color, zorder=4)
    axes[0].set_ylabel(r"$\log_{10}(\mathrm{observed\ loss}\,/\,\mathrm{predicted\ loss})$")
    fig.suptitle("DC704 dielectric loss near the 100 kHz cutoff", y=0.976, fontsize=13.5)
    fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center", ncol=4,
               bbox_to_anchor=(0.5, 0.923), frameon=False, fontsize=9.5, handletextpad=0.2)
    fig.text(0.54, 0.04, "Open symbols enter the fit. Rings mark the first of two held-out residuals below −2 times the fit RMSE.",
             ha="center", fontsize=9, color="#33465a")
    fig.savefig(FIG / "fig6_dc704_residuals.png", dpi=180)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", type=Path, default=Path(".tmp/PC-003234"))
    args = ap.parse_args()
    fig1_theory(args.data_dir)
    fig2_paired(args.data_dir)
    fig3_octanol(args.data_dir)
    fig4_landscape_and_tts()
    fig6_dc704_residuals()
    print(f"Generated Figures 1–4 and 6 in {FIG}")


if __name__ == "__main__":
    main()

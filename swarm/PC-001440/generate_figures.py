"""Generate publication-quality figures for PC-001440 from saved Stage 2 CSV/JSON outputs."""

from __future__ import annotations

import csv
import json
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

EV_A2_TO_JM2 = 16.02176634

DATA_DIR = Path(__file__).resolve().parent / "data"
FIG_DIR = Path(__file__).resolve().parent / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

POT_STYLE = {
    "pace": ("Fe-H_PACE", "#1f4e79", "o", "-"),
    "nqc": ("Fe-H_NQC-PACE", "#c0392b", "s", "--"),
    "wen": ("Wen 2021 EAM", "#2e7d32", "^", "-."),
    "kumar": ("Kumar 2023 EAM", "#d97706", "D", ":"),
}

# Exact text values (solid) and visually read points (open, ~ approximate) from opened arXiv:2403.04741 PDF
DFT_S5_WSEP = np.array([
    [0.00, 3.40],   # text p.5
    [0.08, 3.25],   # Fig. 4a visual
    [0.16, 2.90],   # Fig. 4a visual
    [0.24, 2.40],   # Fig. 4a visual
    [0.31, 1.20],   # text p.5
])
DFT_S3_WSEP = np.array([
    [0.00, 4.80],   # Fig. 12a visual
    [0.10, 4.10],   # Fig. 12a visual
    [0.15, 3.50],   # Fig. 12a visual
    [0.20, 2.80],   # Fig. 12a visual
])
DFT_S5_ESOL = np.array([
    [0.08, -0.27], [0.12, -0.20], [0.16, -0.16], [0.24, -0.16], [0.31, -0.10],
])
DFT_S3_ESOL = np.array([
    [0.10, -0.10], [0.15, 0.01], [0.20, 0.13],
])

GB_SHORT = {
    "Sigma5_310_STGB": r"$\Sigma5$(310)",
    "Sigma3_112_STGB": r"$\Sigma3$(112)",
    "Sigma5_210_STGB": r"$\Sigma5$(210)",
    "Sigma5_001_Twist": r"$\Sigma5$ Twist",
    "Sigma5_Asym_100_430": r"$\Sigma5$ Asym",
    "Sigma17_410_STGB": r"$\Sigma17$(410)",
    "Sigma29_Asym_100_21_20_0": r"$\Sigma29$ Asym",
}


def load_csv(name: str):
    with open(DATA_DIR / name) as f:
        return list(csv.DictReader(f))


def main() -> None:
    plt.rcParams.update({
        "font.size": 9.5,
        "axes.labelsize": 10,
        "axes.titlesize": 10.5,
        "legend.fontsize": 8,
        "axes.grid": True,
        "grid.alpha": 0.25,
        "figure.dpi": 150,
    })

    res = json.load(open(DATA_DIR / "general_gb_results.json"))
    bulks = res["bulk"]
    surfs = res["surfaces"]
    clean = load_csv("gb_clean_summary.csv")
    sites = load_csv("gb_site_dEQ.csv")
    hrows = load_csv("gb_h_decohesion.csv")
    lrows = load_csv("gb_large_cells.csv")
    trows = load_csv("timing_scaling.csv")
    curves = res["curves"]

    surf_map = {(r["pot"], r["surface"]): r for r in surfs}
    clean_map = {(r["gb"], r["pot"]): r for r in clean}

    # Helper: gather (gamma_H, W_sep) curve including gamma_H=0
    def get_curve(gb: str, pot: str):
        w0 = float(clean_map[(gb, pot)]["W_sep_relax_Jm2"])
        pts = [(0.0, w0)]
        for r in hrows:
            if r["gb"] == gb and r["pot"] == pot:
                pts.append((float(r["gamma_H_A2"]), float(r["W_sep_relax_Jm2"])))
        pts.sort()
        arr = np.array(pts)
        return arr[:, 0], arr[:, 1]

    # ------------------------------------------------------------------
    # Fig 1: STGB Validation vs DFT (arXiv:2403.04741)
    # ------------------------------------------------------------------
    fig, axs = plt.subplots(2, 2, figsize=(10.6, 8.0))
    for ax, gb, dft, title in [
        (axs[0, 0], "Sigma5_310_STGB", DFT_S5_WSEP, r"(a) $\Sigma5(310)[001]$: $W_{\rm sep}(\Gamma_H)$ vs DFT"),
        (axs[0, 1], "Sigma3_112_STGB", DFT_S3_WSEP, r"(b) $\Sigma3(112)[1\bar10]$: $W_{\rm sep}(\Gamma_H)$ vs DFT"),
    ]:
        for pot in ("pace", "nqc", "wen", "kumar"):
            lbl, col, mk, ls = POT_STYLE[pot]
            gx, wy = get_curve(gb, pot)
            ax.plot(gx, wy, color=col, marker=mk, linestyle=ls, linewidth=1.7, markersize=5, label=lbl)
        # DFT anchor points (exact text vs Fig. visual)
        exact_mask = np.zeros(len(dft), dtype=bool)
        if gb == "Sigma5_310_STGB":
            exact_mask[[0, -1]] = True
        ax.plot(dft[:, 0], dft[:, 1], "k--", linewidth=1.2, alpha=0.7, zorder=4)
        if exact_mask.any():
            ax.scatter(dft[exact_mask, 0], dft[exact_mask, 1], c="black", marker="*", s=95, zorder=5, label="DFT text (2403.04741)")
        if (~exact_mask).any():
            ax.scatter(dft[~exact_mask, 0], dft[~exact_mask, 1], facecolors="none", edgecolors="black", marker="o", s=45, zorder=5, label="DFT Fig. (approx.)")
        ax.set_xlabel(r"H areal coverage $\Gamma_H$ ($\mathrm{\AA}^{-2}$)")
        ax.set_ylabel(r"Relaxed $W_{\rm sep}$ ($\mathrm{J/m^2}$)")
        ax.set_title(title)
        ax.set_ylim(0.15, 5.1)
        ax.legend(loc="lower left", ncol=2, frameon=True, fontsize=7.5)

    # (c) Opening cohesive energy curves: Sigma5(310) & Sigma3(112) clean vs max-H (pace vs nqc)
    ax = axs[1, 0]
    for gb, col, lbl_gb in [("Sigma5_310_STGB", "#1f4e79", r"$\Sigma5$(310)"), ("Sigma3_112_STGB", "#2e7d32", r"$\Sigma3$(112)")]:
        k0 = f"{gb}|pace|nH0"
        if k0 in curves:
            d = curves[k0]
            ax.plot(d["deltas_A"], d["e_relax_Jm2"], color=col, lw=1.8, ls="-", label=f"{lbl_gb} clean (PACE/NQC)")
        # Highest nH curve
        h_keys = sorted([k for k in curves if k.startswith(f"{gb}|pace|nH") and not k.endswith("nH0")],
                        key=lambda s: int(s.split("nH")[1]))
        if h_keys:
            kh = h_keys[-1]
            nh = kh.split("nH")[1]
            dp = curves[kh]
            ax.plot(dp["deltas_A"], dp["e_relax_Jm2"], color=col, lw=1.6, ls="--", marker="o", ms=3.5, label=f"{lbl_gb} nH={nh} PACE")
            kn = kh.replace("|pace|", "|nqc|")
            if kn in curves:
                dn = curves[kn]
                ax.plot(dn["deltas_A"], dn["e_relax_Jm2"], color=col, lw=1.4, ls=":", marker="s", ms=3.2, alpha=0.9, label=f"{lbl_gb} nH={nh} NQC")
    ax.set_xlabel(r"Opening displacement $\delta$ ($\mathrm{\AA}$)")
    ax.set_ylabel(r"Excess energy $\Delta E/A$ ($\mathrm{J/m^2}$)")
    ax.set_title("(c) Kinematic cohesive-zone opening curves")
    ax.legend(loc="upper left", fontsize=7.3, frameon=True)

    # (d) GB H solution energy rel. 0.5 H2 vs DFT Fig. 6
    ax = axs[1, 1]
    for gb, col, mk, dft_e, nm in [
        ("Sigma5_310_STGB", "#1f4e79", "o", DFT_S5_ESOL, r"$\Sigma5$(310)"),
        ("Sigma3_112_STGB", "#2e7d32", "^", DFT_S3_ESOL, r"$\Sigma3$(112)"),
    ]:
        for pot, ls, alpha in [("pace", "-", 1.0), ("nqc", "--", 0.9)]:
            esol_T = float(bulks[pot]["E_sol_T_eV"])
            xs, ys = [], []
            for r in hrows:
                if r["gb"] == gb and r["pot"] == pot:
                    xs.append(float(r["gamma_H_A2"]))
                    ys.append(esol_T - float(r["E_trap_GB_avg_eV"]))
            ax.plot(xs, ys, color=col, ls=ls, marker=mk, ms=4.5, lw=1.5, alpha=alpha,
                    label=f"{nm} {pot.upper()}")
        ax.scatter(dft_e[:, 0], dft_e[:, 1], facecolors="none", edgecolors=col, marker="s", s=50, lw=1.4,
                   label=f"{nm} DFT Fig. 6")
    ax.axhline(0.0, color="gray", lw=0.9, ls="--")
    ax.set_xlabel(r"H areal coverage $\Gamma_H$ ($\mathrm{\AA}^{-2}$)")
    ax.set_ylabel(r"$E_{\rm sol,GB}^{\rm H}$ rel. $\frac{1}{2}\mathrm{H}_2$ (eV/H)")
    ax.set_title(r"(d) GB H solution energy vs DFT Fig. 6")
    ax.legend(loc="upper left", fontsize=7.3, ncol=2, frameon=True)

    fig.suptitle("PC-001440 Stage 1: STGB Validation vs VASP-PBE DFT (arXiv:2403.04741)", fontweight="bold", y=0.99)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(FIG_DIR / "fig1_stgb_dft_validation.png", dpi=180)
    plt.close(fig)

    # ------------------------------------------------------------------
    # Fig 2: Free-Surface & Site-Resolved NQE Shifts + Rice-Wang Identity
    # ------------------------------------------------------------------
    fig, axs = plt.subplots(1, 3, figsize=(13.2, 4.4))

    # (a) Facet-dependent dEQ_FS
    ax = axs[0]
    facets = ["(100)", "(111)", "(112)", "(210)", "(410)", "(310)", "(430)", "(110)"]
    dEQ_fs_vals = [
        (surf_map[("nqc", s)]["E_trap_FS_eV"] - surf_map[("pace", s)]["E_trap_FS_eV"]) * 1e3
        for s in facets
    ]
    colors_fs = ["#c0392b" if s == "(100)" else ("#d97706" if s in ("(111)", "(112)") else "#1f4e79") for s in facets]
    x = np.arange(len(facets))
    bars = ax.bar(x, dEQ_fs_vals, color=colors_fs, width=0.68, edgecolor="black", linewidth=0.5)
    for b, v in zip(bars, dEQ_fs_vals):
        ax.text(b.get_x() + b.get_width() / 2, v + 1.1, f"{v:.1f}", ha="center", va="bottom", fontsize=7.3)
    ax.set_xticks(x)
    ax.set_xticklabels(facets, rotation=30, ha="right")
    ax.set_ylabel(r"$\Delta E_Q^{\rm FS} = E_{\rm trap}^{\rm FS}({\rm NQC}) - E_{\rm trap}^{\rm FS}({\rm PACE})$ (meV)")
    ax.set_title("(a) Facet-dependent surface NQE shift")
    ax.set_ylim(0, 77)

    # (b) Site-resolved dEQ_GB across all 7 GBs vs cleaved facet dEQ_FS_avg
    ax = axs[1]
    gb_order = list(GB_SHORT.keys())
    gb_facets = {
        "Sigma5_310_STGB": ("(310)", "(310)"),
        "Sigma3_112_STGB": ("(112)", "(112)"),
        "Sigma5_210_STGB": ("(210)", "(210)"),
        "Sigma5_001_Twist": ("(100)", "(100)"),
        "Sigma5_Asym_100_430": ("(100)", "(430)"),
        "Sigma17_410_STGB": ("(410)", "(410)"),
        "Sigma29_Asym_100_21_20_0": ("(100)", "(110)"),
    }
    by_gb = defaultdict(list)
    for r in sites:
        by_gb[r["gb"]].append(float(r["dEQ_GB_eV"]) * 1e3)
    rng = np.random.default_rng(0)
    for i, gb in enumerate(gb_order):
        vals = np.array(by_gb[gb])
        jit = rng.uniform(-0.14, 0.14, size=len(vals))
        ax.scatter(np.full_like(vals, i) + jit, vals, s=18, color="#1f4e79", alpha=0.65, label="Single-H GB site" if i == 0 else None)
        ax.plot([i - 0.24, i + 0.24], [vals.mean(), vals.mean()], color="#1f4e79", lw=2.3, label="Site mean" if i == 0 else None)
        s1, s2 = gb_facets[gb]
        fs_avg = 0.5 * (
            (surf_map[("nqc", s1)]["E_trap_FS_eV"] - surf_map[("pace", s1)]["E_trap_FS_eV"])
            + (surf_map[("nqc", s2)]["E_trap_FS_eV"] - surf_map[("pace", s2)]["E_trap_FS_eV"])
        ) * 1e3
        ax.scatter([i], [fs_avg], color="#c0392b", marker="_", s=180, lw=2.6, zorder=5, label=r"Cleaved-facet $\overline{\Delta E_Q^{\rm FS}}$" if i == 0 else None)
    ax.set_xticks(range(len(gb_order)))
    ax.set_xticklabels([GB_SHORT[g] for g in gb_order], rotation=32, ha="right", fontsize=8)
    ax.set_ylabel(r"Quantum stabilization $\Delta E_Q$ (meV/H)")
    ax.set_title(r"(b) Site-resolved $\Delta E_Q^{\rm GB}$ vs $\overline{\Delta E_Q^{\rm FS}}$")
    ax.set_ylim(0, 134)
    ax.legend(loc="upper left", fontsize=7.0, frameon=True, ncol=2)

    # (c) Fixed-Gamma_H Rice-Wang NQE test: observed W_sep(NQC) - W_sep(PACE) vs single-H RW prediction
    ax = axs[2]
    h_idx = {(r["gb"], r["pot"], int(r["n_h"])): r for r in hrows}
    obs_dw, pred_1h, pred_exact, c_gb = [], [], [], []
    palette = plt.cm.tab10(np.linspace(0, 0.7, len(gb_order)))
    for gi, gb in enumerate(gb_order):
        s1, s2 = gb_facets[gb]
        fs_avg_ev = 0.5 * (
            (surf_map[("nqc", s1)]["E_trap_FS_eV"] - surf_map[("pace", s1)]["E_trap_FS_eV"])
            + (surf_map[("nqc", s2)]["E_trap_FS_eV"] - surf_map[("pace", s2)]["E_trap_FS_eV"])
        )
        mean_gb_ev = np.mean(by_gb[gb]) * 1e-3
        ox, px, ex = [], [], []
        for r in hrows:
            if r["gb"] == gb and r["pot"] == "pace":
                nh = int(r["n_h"])
                if (gb, "nqc", nh) not in h_idx:
                    continue
                rn = h_idx[(gb, "nqc", nh)]
                gam = float(r["gamma_H_A2"])
                dw = float(rn["W_sep_relax_Jm2"]) - float(r["W_sep_relax_Jm2"])
                # Exact sign under dE_Q = E_trap(NQC) - E_trap(PACE) > 0: dW = +Gamma_H * (dEQ_GB - dEQ_FS)
                p1 = gam * (mean_gb_ev - fs_avg_ev) * EV_A2_TO_JM2
                # Exact algebraic decomposition check
                if r.get("pe_split_minus_clean_eV") not in (None, ""):
                    d_split = (float(rn["pe_split_minus_clean_eV"]) - float(r["pe_split_minus_clean_eV"])) / nh
                    d_eq = (float(rn["pe_eq_minus_clean_eV"]) - float(r["pe_eq_minus_clean_eV"])) / nh
                    pex = gam * (d_split - d_eq) * EV_A2_TO_JM2
                else:
                    pex = dw
                ox.append(dw); px.append(p1); ex.append(pex)
        ax.scatter(px, ox, color=palette[gi], s=36, edgecolor="black", linewidth=0.4, label=GB_SHORT[gb])
    lim = 0.30
    ax.plot([-lim, lim], [-lim, lim], "k--", lw=1.0, label="1:1 line")
    ax.axhline(0, color="gray", lw=0.7, alpha=0.6)
    ax.axvline(0, color="gray", lw=0.7, alpha=0.6)
    ax.set_xlabel(r"Single-H RW pred.: $\Gamma_H(\overline{\Delta E_Q^{\rm GB}} - \overline{\Delta E_Q^{\rm FS}})$ ($\mathrm{J/m^2}$)")
    ax.set_ylabel(r"Observed $W_{\rm sep}^{\rm NQC} - W_{\rm sep}^{\rm PACE}$ ($\mathrm{J/m^2}$)")
    ax.set_title(r"(c) Fixed-$\Gamma_H$ NQE shift vs single-H RW")
    ax.set_ylim(-0.36, 0.28)
    ax.legend(loc="lower left", fontsize=6.6, frameon=True, ncol=2)

    fig.suptitle(r"PC-001440: Unreported NQE Shift on Free Surfaces & Rice–Wang Decohesion", fontweight="bold", y=1.01)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_nqe_rice_wang.png", dpi=180, bbox_inches="tight")
    plt.close(fig)

    # ------------------------------------------------------------------
    # Fig 3: General / Asymmetric / Twist / High-Sigma GBs & Fixed-mu_H Amplification
    # ------------------------------------------------------------------
    fig, axs = plt.subplots(2, 3, figsize=(13.2, 7.6))
    gen_gbs = [
        "Sigma5_210_STGB",
        "Sigma5_001_Twist",
        "Sigma5_Asym_100_430",
        "Sigma17_410_STGB",
        "Sigma29_Asym_100_21_20_0",
    ]
    for idx, gb in enumerate(gen_gbs):
        ax = axs.flat[idx]
        for pot in ("pace", "nqc", "wen", "kumar"):
            lbl, col, mk, ls = POT_STYLE[pot]
            gx, wy = get_curve(gb, pot)
            ax.plot(gx, wy, color=col, marker=mk, ls=ls, lw=1.6, ms=4.5, label=lbl)
        ax.set_xlabel(r"$\Gamma_H$ ($\mathrm{\AA}^{-2}$)")
        ax.set_ylabel(r"Relaxed $W_{\rm sep}$ ($\mathrm{J/m^2}$)")
        ax.set_title(f"({'abcde'[idx]}) " + GB_SHORT[gb] + f" (clean PACE: {float(clean_map[(gb, 'pace')]['W_sep_relax_Jm2']):.2f} J/m²)")
        if idx == 0:
            ax.legend(loc="lower left", fontsize=7.5, frameon=True)

    # Panel (f): Exact arXiv:2608.16652 300 K density: 0.96 -> 2.40 at/nm^2 = 0.0096 -> 0.0240 at/A^2 (dilute linear interp)
    ax = axs.flat[5]
    bar_gbs = list(gb_order)
    dw_pace_fixed_mu, dw_nqc_fixed_mu = [], []
    for gb in bar_gbs:
        gp, wp = get_curve(gb, "pace")
        gn, wn = get_curve(gb, "nqc")
        w_p_ref = np.interp(0.0096, gp, wp) - wp[0]
        w_n_ref = np.interp(0.0240, gn, wn) - wn[0]
        dw_pace_fixed_mu.append(w_p_ref)
        dw_nqc_fixed_mu.append(w_n_ref)
    xi = np.arange(len(bar_gbs))
    w = 0.36
    ax.bar(xi - w / 2, dw_pace_fixed_mu, width=w, color="#1f4e79", label=r"PACE ($0.96\ \mathrm{nm}^{-2} = 0.0096\ \mathrm{\AA}^{-2}$)")
    ax.bar(xi + w / 2, dw_nqc_fixed_mu, width=w, color="#c0392b", label=r"NQC ($2.40\ \mathrm{nm}^{-2} = 0.0240\ \mathrm{\AA}^{-2}$)")
    ax.set_xticks(xi)
    ax.set_xticklabels([GB_SHORT[g] for g in bar_gbs], rotation=30, ha="right", fontsize=7.6)
    ax.set_ylabel(r"$\Delta W_{\rm sep} = W_{\rm sep}(\Gamma_H) - W_{\rm sep}(0)$ ($\mathrm{J/m^2}$)")
    ax.set_ylim(-0.23, 0.0)
    ax.set_title(r"(f) Slow-fracture ($\mu_H$-fixed, arXiv:2608.16652)")
    ax.legend(loc="lower right", fontsize=6.7, frameon=True)

    fig.suptitle(r"PC-001440: HEDE Across Twist, Asymmetric, High-$\Sigma$ Fe GBs (4 Open Potentials)", fontweight="bold", y=0.99)
    fig.tight_layout(rect=(0, 0, 1, 0.965))
    fig.savefig(FIG_DIR / "fig3_general_gb_hede.png", dpi=180)
    plt.close(fig)

    # ------------------------------------------------------------------
    # Fig 4: Large-Cell Convergence (1,320-3,456 Atoms) & Steady-State Cost
    # ------------------------------------------------------------------
    fig, axs = plt.subplots(1, 2, figsize=(11.2, 4.4))

    # (a) Small vs Large clean W_sep(0) difference (and H-loaded large cells)
    ax = axs[0]
    large_map = {(r["gb"], r["pot"]): r for r in lrows}
    xi = np.arange(len(gb_order))
    bw = 0.25
    for pi, pot in enumerate(("pace", "wen", "kumar")):
        lbl, col, mk, _ = POT_STYLE[pot]
        diffs = []
        for gb in gb_order:
            ws = float(clean_map[(gb, pot)]["W_sep_relax_Jm2"])
            wl = float(large_map[(gb, pot)]["W_sep_relax_0_Jm2"])
            diffs.append(wl - ws)
        ax.bar(xi + (pi - 1) * bw, diffs, width=bw, color=col, label=lbl, edgecolor="black", linewidth=0.35)
    ax.axhline(0, color="black", lw=0.9)
    ax.set_xticks(xi)
    nfe_labels = [f"{GB_SHORT[g]}\n({large_map[(g, 'pace')]['n_fe']})" for g in gb_order]
    ax.set_xticklabels(nfe_labels, rotation=26, ha="right", fontsize=7.6)
    ax.set_ylabel(r"$W_{\rm sep}^{\rm large}(0) - W_{\rm sep}^{\rm small}(0)$ ($\mathrm{J/m^2}$)")
    ax.set_title("(a) Finite-size convergence (1,320–1,920 Fe atoms)")
    ax.legend(loc="best", fontsize=7.8, frameon=True)

    # (b) Steady-state single-core ms/atom/eval (scatter + median dashed line)
    ax = axs[1]
    for pot in ("pace", "nqc", "wen", "kumar"):
        lbl, col, mk, _ = POT_STYLE[pot]
        pts = [(int(r["n_fe"]), float(r["ms_per_atom"])) for r in trows if r["pot"] == pot]
        xs_p = np.array([p[0] for p in pts])
        ys_p = np.array([p[1] for p in pts])
        med = float(np.median(ys_p))
        ax.scatter(xs_p, ys_p, color=col, marker=mk, s=42, alpha=0.85, edgecolor="black", linewidth=0.35, label=f"{lbl} (med {med:.4f})")
        ax.axhline(med, color=col, lw=1.0, ls="--", alpha=0.6)
    ax.set_yscale("log")
    ax.set_ylim(0.0028, 0.14)
    ax.set_xlabel("System size (Fe atoms)")
    ax.set_ylabel("Steady-state cost (ms / atom / eval)")
    ax.set_title("(b) Single-core force/energy eval scaling (log scale)")
    ax.legend(loc="center left", bbox_to_anchor=(0.01, 0.62), fontsize=7.2, frameon=True, ncol=2)

    fig.suptitle("PC-001440: Large-Cell Convergence & Single-Core Scaling", fontweight="bold", y=1.01)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig4_large_cell_and_scaling.png", dpi=180, bbox_inches="tight")
    plt.close(fig)
    print("Generated 4 figures in", FIG_DIR)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Analyze PC-004829 3D resistive-viscous MHD energy-partition matrix & generate figures."""
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def load_run(runs_dir, tag):
    fp = runs_dir / f"{tag}.csv"
    if not fp.exists():
        return None
    rows = list(csv.DictReader(open(fp)))
    if len(rows) < 2:
        return None
    d = {k: np.array([float(r[k]) for r in rows]) for k in rows[0].keys()}
    mp = runs_dir / f"{tag}.meta"
    meta = {}
    if mp.exists():
        for tok in mp.read_text().strip().split():
            if "=" in tok:
                k, v = tok.split("=", 1)
                meta[k] = v
    d["meta"] = meta
    d["tag"] = tag
    return d


def summarize_run(d):
    m = d["meta"]
    t = d["t"]
    eb0, ek0, ei0 = d["EB"][0], d["EK"][0], d["Eint"][0]
    etot0 = eb0 + ek0 + ei0
    deb = d["EB"][-1] - eb0
    dek = d["EK"][-1] - ek0
    dei = d["Eint"][-1] - ei0
    ho = float(d["H_ohm"][-1])
    hv = float(d["H_visc"][-1])
    htot = ho + hv
    wb = float(d["W_bndy"][-1])
    det = float((d["Etot"][-1] - etot0) - wb)
    e_src = max(abs(-deb), wb, htot, 1e-12)
    return {
        "tag": d["tag"],
        "geom": m.get("geom", "?"),
        "mode": m.get("mode", "?"),
        "nx": int(m.get("nx", 0)),
        "beta": float(m.get("beta", 0)),
        "eta": float(m.get("eta", 0)),
        "nu": float(m.get("nu", 0)),
        "Pr_m": float(m.get("nu", 0)) / max(float(m.get("eta", 1)), 1e-30),
        "t_end": float(t[-1]),
        "EB0": float(eb0),
        "Ei0": float(ei0),
        "dEB": float(deb),
        "EK_end": float(dek),
        "EK_peak": float(np.max(d["EK"])),
        "dEint": float(dei),
        "H_ohm": ho,
        "H_visc": hv,
        "H_tot": htot,
        "adiab_work": float(dei - htot),
        "f_visc_heat": float(hv / htot) if htot > 0 else 0.0,
        "Hv_over_Ho": float(hv / ho) if ho > 0 else 0.0,
        "f_ohm_dEB": float(ho / (-deb)) if deb < 0 else float("nan"),
        "f_visc_dEB": float(hv / (-deb)) if deb < 0 else float("nan"),
        "f_ekpk_dEB": float(np.max(d["EK"]) / (-deb)) if deb < 0 else float("nan"),
        "E_wave_peak": float(np.max(d["E_wave_core"])),
        "E_wave_end": float(d["E_wave_core"][-1]),
        "W_bndy": wb,
        "Jmax_peak": float(np.max(d["Jmax"])),
        "Phi_peak": float(np.max(d["Phi_max"])),
        "P_ohm_peak": float(np.max(d["P_ohm"])),
        "P_visc_peak": float(np.max(d["P_visc"])),
        "dEtot": det,
        "dEtot_rel": float(d["dEtot_rel"][-1]),
        "dEtot_over_H": float(abs(det) / max(htot, 1e-12)),
        "dEtot_over_src": float(abs(det) / max(e_src, 1e-12)),
        "divB_max": float(np.max(d["divB_max"])),
        "umax_peak": float(np.max(d["umax"])),
    }


def main():
    runs_dir = Path(".tmp/pc004829/runs")
    out_dir = Path("submission/PC-004829")
    out_dir.mkdir(parents=True, exist_ok=True)

    tags = sorted(p.stem for p in runs_dir.glob("*.csv"))
    data = {}
    rows = []
    for tag in tags:
        d = load_run(runs_dir, tag)
        if d is not None:
            data[tag] = d
            rows.append(summarize_run(d))

    print(f"{'Tag':<28} {'nx':>3} {'b':>5} {'Pr':>5} {'dEB':>8} {'Ho':>7} {'Hv':>7} {'f_v%':>6} {'Hv/Ho':>6} {'EKpk':>7} {'EwPk':>7} {'dE/S%':>6} {'divB':>8}")
    for r in rows:
        print(f"{r['tag']:<28} {r['nx']:3d} {r['beta']:5.2f} {r['Pr_m']:5.2f} {r['dEB']:+8.4f} {r['H_ohm']:7.4f} {r['H_visc']:7.4f} "
              f"{100*r['f_visc_heat']:5.1f}% {r['Hv_over_Ho']:6.2f} {r['EK_peak']:7.4f} {r['E_wave_peak']:7.4f} "
              f"{100*r['dEtot_over_src']:5.2f}% {r['divB_max']:8.1e}")

    (out_dir / "summary_pc004829.json").write_text(json.dumps(rows, indent=2))

    # Power-law fit on separator Pr_m & beta grid: log(Hv/Ho) = c0 + alpha*log(Pr_m) + gamma*log(beta)
    sep_fit = [r for r in rows if r["tag"].startswith("sep_b") and r["nx"] == 48 and r["mode"] == "relax"]
    if len(sep_fit) >= 5:
        X = np.column_stack([np.ones(len(sep_fit)),
                             np.log([r["Pr_m"] for r in sep_fit]),
                             np.log([r["beta"] for r in sep_fit])])
        y = np.log([r["Hv_over_Ho"] for r in sep_fit])
        coef, *_ = np.linalg.lstsq(X, y, rcond=None)
        pred = X @ coef
        rmse = float(np.sqrt(np.mean((y - pred) ** 2)))
        c0, alpha, gamma = [float(v) for v in coef]
        # Crossover Pr_m where Hv/Ho = 1: c0 + alpha*log(Pr*) + gamma*log(beta) = 0
        pr_star = {f"beta={b}": float(np.exp(-(c0 + gamma * np.log(b)) / alpha)) for b in [0.05, 0.2, 1.0, 4.0]}
        fit_info = {"model": "Hv/Ho = A * Pr_m^alpha * beta^gamma", "A": float(np.exp(c0)),
                    "alpha": alpha, "gamma": gamma, "log_rmse": rmse, "Pr_m_crossover": pr_star}
        (out_dir / "scaling_fit.json").write_text(json.dumps(fit_info, indent=2))
        print("\nScaling fit:", json.dumps(fit_info, indent=2))

    # Figure 1: Beta & Pr_m heating partition
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.3))
    ax = axes[0]
    bt = ["sep_b005_p1", "sep_b02_p1", "sep_b1_p1", "sep_b4_p1"]
    rb = [summarize_run(data[t]) for t in bt if t in data]
    if rb:
        xs = [r["beta"] for r in rb]
        ax.semilogx(xs, [100 * r["f_visc_heat"] for r in rb], "o-", lw=2, ms=6, color="#d62728", label=r"$H_{\mathrm{visc}}/(H_\Omega+H_{\mathrm{visc}})$")
        ax.semilogx(xs, [100 * (1 - r["f_visc_heat"]) for r in rb], "s--", lw=2, ms=5.5, color="#1f77b4", label=r"$H_\Omega/(H_\Omega+H_{\mathrm{visc}})$")
        ax.semilogx(xs, [100 * r["f_ekpk_dEB"] for r in rb], "^:", lw=1.6, ms=5.5, color="#2ca02c", label=r"$E_{K,\mathrm{peak}}/|\Delta E_B|$")
        ax.axhline(50, color="gray", ls=":", lw=1)
        ax.set_xlabel(r"Plasma $\beta$")
        ax.set_ylabel("Energy share [%]")
        ax.set_title(r"Separator $\beta$ scan ($\mathrm{Pr}_m=1$, $48^3$, $t=2.0$)")
        ax.grid(alpha=0.25)
        ax.legend(fontsize=8)

    ax = axes[1]
    for beta_tag, lbl, col, mk in [("b005", r"$\beta=0.05$ (relax)", "#d62728", "o-"),
                                   ("b4", r"$\beta=4.0$ (relax)", "#1f77b4", "s--")]:
        pt = [t for t in [f"sep_{beta_tag}_p025", f"sep_{beta_tag}_p05", f"sep_{beta_tag}_p1", f"sep_{beta_tag}_p3", f"sep_{beta_tag}_p10"] if t in data]
        rp = [summarize_run(data[t]) for t in pt]
        if rp:
            ax.loglog([r["Pr_m"] for r in rp], [r["Hv_over_Ho"] for r in rp], mk, lw=2, ms=6, color=col, label=lbl)
    # Driven overlay if present
    for beta_tag, lbl, col, mk in [("b005", r"$\beta=0.05$ (driven)", "#ff7f0e", "^-.")]:
        pt = [t for t in [f"drv_{beta_tag}_p1", f"drv_{beta_tag}_p10"] if t in data]
        rp = [summarize_run(data[t]) for t in pt]
        if rp:
            ax.loglog([r["Pr_m"] for r in rp], [r["Hv_over_Ho"] for r in rp], mk, lw=2, ms=6, color=col, label=lbl)
    ax.axhline(1.0, color="k", ls=":", lw=1.2, label=r"$H_{\mathrm{visc}} = H_\Omega$")
    ax.set_xlabel(r"Magnetic Prandtl number $\mathrm{Pr}_m = \nu/\eta$")
    ax.set_ylabel(r"$H_{\mathrm{visc}} / H_\Omega$")
    ax.set_title(r"Viscous-to-Ohmic heating ratio vs $\mathrm{Pr}_m$")
    ax.grid(alpha=0.25, which="both")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(out_dir / "fig1_beta_prm_partition.png", dpi=150)
    plt.close(fig)

    # Figure 2: Matched geometry comparison (beta=0.1, Pr_m=1, B_rms_core=1)
    gtags = [("null_b01_p1", "Null"), ("sep_b01_p1", "Sep"),
             ("qsl_bg03_b01", "QSL\n($b_g=0.3$)"), ("qsl_bg10_b01", "QSL\n($b_g=1.0$)"), ("qsl_bg30_b01", "QSL\n($b_g=3.0$)")]
    rg = [(lbl, summarize_run(data[t])) for t, lbl in gtags if t in data]
    if rg:
        fig, axes = plt.subplots(1, 3, figsize=(12.0, 3.8))
        x = np.arange(len(rg))
        lbls = [a for a, _ in rg]
        axes[0].bar(x - 0.18, [r["H_ohm"] for _, r in rg], 0.36, color="#1f77b4", label=r"$H_\Omega$")
        axes[0].bar(x + 0.18, [r["H_visc"] for _, r in rg], 0.36, color="#d62728", label=r"$H_{\mathrm{visc}}$")
        axes[0].set_xticks(x); axes[0].set_xticklabels(lbls, fontsize=8.5)
        axes[0].set_ylabel("Cumulative heat [code units]")
        axes[0].set_title(r"Heating ($\beta=0.1, \mathrm{Pr}_m=1$)")
        axes[0].legend(fontsize=8); axes[0].grid(axis="y", alpha=0.25)

        axes[1].bar(x, [100 * r["f_visc_heat"] for _, r in rg], 0.55, color="#9467bd")
        axes[1].axhline(50, color="gray", ls=":", lw=1)
        axes[1].set_xticks(x); axes[1].set_xticklabels(lbls, fontsize=8.5)
        axes[1].set_ylabel(r"$H_{\mathrm{visc}} / (H_\Omega + H_{\mathrm{visc}})$ [%]")
        axes[1].set_title("Viscous heating fraction")
        axes[1].grid(axis="y", alpha=0.25)

        axes[2].bar(x, [r["Phi_peak"] * 1e2 for _, r in rg], 0.55, color="#2ca02c")
        axes[2].set_xticks(x); axes[2].set_xticklabels(lbls, fontsize=8.5)
        axes[2].set_ylabel(r"Peak $\Phi_{\max}$ [$10^{-2}$ code units]")
        axes[2].set_title(r"Peak $\max|\int E_\parallel dl|$ (fixed sign)")
        axes[2].grid(axis="y", alpha=0.25)
        fig.tight_layout()
        fig.savefig(out_dir / "fig2_geom_comparison.png", dpi=150)
        plt.close(fig)

    # Figure 3: Time evolution (sep_b005_p1, sep_b005_p10, sep_b4_p1, null_b01_p1)
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.0), sharex=True)
    for tag, lbl, col, ls in [("sep_b005_p1", r"Sep $\beta=0.05,\mathrm{Pr}_m=1$", "#1f77b4", "-"),
                              ("sep_b005_p10", r"Sep $\beta=0.05,\mathrm{Pr}_m=10$", "#d62728", "-"),
                              ("sep_b4_p1", r"Sep $\beta=4.0,\mathrm{Pr}_m=1$", "#17becf", "--"),
                              ("null_b01_p1", r"Null $\beta=0.1,\mathrm{Pr}_m=1$", "#2ca02c", ":"),
                              ("qsl_bg10_b01", r"QSL($b_g=1$) $\beta=0.1,\mathrm{Pr}_m=1$", "#ff7f0e", "-.")]:
        if tag not in data:
            continue
        d = data[tag]
        axes[0, 0].plot(d["t"], d["P_ohm"], ls, color=col, lw=1.8, label=lbl)
        axes[0, 1].plot(d["t"], d["P_visc"], ls, color=col, lw=1.8, label=lbl)
        axes[1, 0].plot(d["t"], d["EK"], ls, color=col, lw=1.8, label=lbl)
        axes[1, 1].plot(d["t"], d["E_wave_core"], ls, color=col, lw=1.8, label=lbl)
    axes[0, 0].set_ylabel(r"$P_\Omega(t)$"); axes[0, 0].set_title("Ohmic heating rate")
    axes[0, 1].set_ylabel(r"$P_{\mathrm{visc}}(t)$"); axes[0, 1].set_title("Viscous heating rate")
    axes[1, 0].set_ylabel(r"$E_K(t)$"); axes[1, 0].set_title("Kinetic energy"); axes[1, 0].set_xlabel(r"$t / t_A$")
    axes[1, 1].set_ylabel(r"$E_{\mathrm{wave,core}}(t)$"); axes[1, 1].set_title("Cumulative core wave Poynting flux"); axes[1, 1].set_xlabel(r"$t / t_A$")
    for ax in axes.ravel():
        ax.grid(alpha=0.25)
    axes[0, 0].legend(fontsize=7.5, loc="best")
    fig.tight_layout()
    fig.savefig(out_dir / "fig3_time_evolution.png", dpi=150)
    plt.close(fig)

    # Figure 4: Convergence (32^3 -> 48^3 -> 64^3 -> 80^3/96^3)
    ctags = [(32, "conv_sep_b005_p1_32"), (48, "sep_b005_p1"), (64, "conv_sep_b005_p1_64"),
             (80, "conv_sep_b005_p1_80"), (96, "conv_sep_b005_p1_96")]
    rc = [(n, summarize_run(data[t])) for n, t in ctags if t in data]
    if len(rc) >= 2:
        fig, axes = plt.subplots(1, 2, figsize=(9.5, 3.8))
        ns = np.array([n for n, _ in rc], dtype=float)
        axes[0].plot(ns, [100 * r["f_visc_heat"] for _, r in rc], "o-", lw=2, ms=6, color="#d62728", label=r"$H_{\mathrm{visc}}/(H_\Omega+H_{\mathrm{visc}})$")
        axes[0].set_xlabel(r"Grid size $N$ ($N^3$ stretched)")
        axes[0].set_ylabel("Viscous heating fraction [%]")
        axes[0].set_title(r"Grid convergence ($\beta=0.05, \mathrm{Pr}_m=1$)")
        axes[0].grid(alpha=0.25); axes[0].set_ylim(25, 45)
        axes[1].loglog(ns, [abs(r["dEtot_rel"]) for _, r in rc], "s-", lw=2, ms=6, color="#1f77b4", label=r"$|\Delta E_{\mathrm{tot}}|/E_{\mathrm{tot},0}$")
        ref = abs(rc[0][1]["dEtot_rel"]) * (ns[0] / ns) ** 2
        axes[1].loglog(ns, ref, "k:", lw=1.2, label=r"$O(N^{-2})$ reference")
        axes[1].set_xlabel(r"Grid size $N$")
        axes[1].set_ylabel(r"Relative energy residual $|\Delta E_{\mathrm{tot}}|/E_{\mathrm{tot},0}$")
        axes[1].set_title("Total-energy residual convergence")
        axes[1].grid(alpha=0.25, which="both"); axes[1].legend(fontsize=8)
        fig.tight_layout()
        fig.savefig(out_dir / "fig4_convergence.png", dpi=150)
        plt.close(fig)
    print(f"Wrote outputs to {out_dir}")


if __name__ == "__main__":
    main()

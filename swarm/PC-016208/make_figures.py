"""Generate summary figures and diagnostic markdown tables from results/*.json."""
from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
FIG = HERE / "figures"


def style():
    plt.rcParams.update({
        "font.size": 10,
        "axes.grid": True,
        "grid.alpha": 0.25,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.dpi": 150,
    })


def fig1_mismatch_hierarchy():
    survey = json.loads((RES / "multires_survey.json").read_text())
    rows = [r for r in survey if r["is_top_pair"] and r["M_det"] == 1.0e6]
    # Sort by category order / M_bf11
    rows.sort(key=lambda r: r["M_tphi"])
    labels = [f"{r['sxs_id'].replace('SXS:BBH:','')}\n({r['category'].replace('_marsat','')})" for r in rows]
    x = np.arange(len(rows))
    fig, ax = plt.subplots(figsize=(12.5, 5.2))
    ax.semilogy(x, [r["M_raw"] for r in rows], "o-", label=r"Raw $\mathcal{M}_{\mathrm{raw}}$ (fixed params)", lw=1.4, ms=5)
    ax.semilogy(x, [r["M_tphi"] for r in rows], "s-", label=r"$(t,\phi)$-aligned $\mathcal{M}_{t,\phi}$", lw=1.4, ms=5)
    ax.semilogy(x, [r["M_extM_nl"] for r in rows], "^-", label=r"Exact 8D ext+$M$ $\mathcal{M}_{\mathrm{ext,NL}}$ (GN)", lw=1.4, ms=5)
    ax.semilogy(x, [r["M_bf11_lin"] for r in rows], "D-", label=r"11D ext+$M$+int $\mathcal{M}_{\mathrm{bf},11}$ (PN-aug.)", lw=1.4, ms=4.5)
    # SNR thresholds: M_req = 1/(2 rho^2)
    for rho, ls, col in [(1e2, "--", "#2ca02c"), (1e3, "--", "#ff7f0e"), (1e4, "--", "#d62728")]:
        ax.axhline(1.0 / (2.0 * rho ** 2), color=col, ls=ls, lw=1.1, alpha=0.8,
                   label=rf"$\rho_{{\mathrm{{res}}}}=1$ @ SNR=${rho:.0f}$ ({1/(2*rho**2):.0e})")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=40, ha="right", fontsize=8)
    ax.set_ylabel("LISA TDI-2.0 Mismatch (A, E, T)")
    ax.set_title(r"SXS v3 Highest-Resolution Pair Mismatches at $M_{\mathrm{det}}=10^6\,M_\odot$, $z=1$ (SciRDv1 + 4 yr WD fg)")
    ax.legend(ncol=3, fontsize=7.5, loc="upper left", frameon=True, framealpha=0.9)
    fig.tight_layout()
    fig.savefig(FIG / "fig1_mismatch_hierarchy_1e6.png")
    plt.close(fig)


def fig2_improvement_vs_mass():
    summary = json.loads((RES / "improvement_summary.json").read_text())
    rep = [
        ("SXS:BBH:1154", "q=1 ns (39 orb)"),
        ("SXS:BBH:1107", "q=10 ns"),
        ("SXS:BBH:0172", r"q=1 $\chi_{\mathrm{eff}}=+0.98$"),
        ("SXS:BBH:1205", r"q=1 prec ($\chi_\perp=0.84$)"),
        ("SXS:BBH:0165", r"q=6 prec ($\chi_\perp=0.90$)"),
        ("SXS:BBH:1360", "q=1 ecc (e=0.27)"),
        ("SXS:BBH:1415", "q=1.5 aligned (147 orb)"),
        ("SXS:BBH:1110", "q=7 ns (174 orb)"),
    ]
    fig, axes = plt.subplots(1, 2, figsize=(12.0, 4.6), sharey=True)
    for ax, rho in zip(axes, (1000.0, 10000.0)):
        for sid, lab in rep:
            sub = sorted([r for r in summary if r["sxs_id"] == sid and r["rho"] == rho], key=lambda r: r["M_det"])
            if sub:
                ax.loglog([r["M_det"] for r in sub], [r["F_h_bf11"] for r in sub], "o-", label=lab, lw=1.6, ms=5)
        ax.axhline(1.0, color="k", ls=":", lw=1.1, label="Adequate ($F_h=1$)")
        ax.axhline(10.0, color="gray", ls="--", lw=1.1, label=r"SpEC Oct 2026 ($\sim 10\times$ amp.)")
        ax.set_xlabel(r"$M_{\mathrm{det}}\,[M_\odot]$")
        ax.set_title(rf"SNR $\rho = {int(rho):,}$ ($\rho_{{\mathrm{{res}}}}<1$)")
    axes[0].set_ylabel(r"Required Waveform-Error Improvement $F_h = \rho\sqrt{2\mathcal{M}_{\mathrm{bf,11}}}$")
    axes[1].legend(fontsize=7.5, loc="best", frameon=True)
    fig.suptitle("Required NR Amplitude/Phase Accuracy Improvement Over Current SXS v3 Highest Pair", y=1.01)
    fig.tight_layout()
    fig.savefig(FIG / "fig2_improvement_vs_mass.png", bbox_inches="tight")
    plt.close(fig)


def fig3_length_scaling():
    d = json.loads((RES / "length_scaling.json").read_text())
    rows = d["rows"]
    fits = d["fits"]
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.1), sharey=True)
    for ax, sid in zip(axes, ("SXS:BBH:1110", "SXS:BBH:1415", "SXS:BBH:2265")):
        sub = sorted([r for r in rows if r["sxs_id"] == sid and r["M_det"] == 3.0e5], key=lambda r: r["n_orbits_trunc"])
        if not sub:
            continue
        ns = np.array([r["n_orbits_trunc"] for r in sub])
        ax.loglog(ns, [r["M_flat_raw"] for r in sub], "o--", label=r"Flat PSD raw", lw=1.3, ms=5)
        ax.loglog(ns, [r["M_raw"] for r in sub], "s-", label=r"TDI-2.0 raw", lw=1.4, ms=5)
        ax.loglog(ns, [r["M_tphi"] for r in sub], "^-", label=r"TDI-2.0 $(t,\phi)$", lw=1.4, ms=5)
        ax.loglog(ns, [r["M_bf11_lin"] for r in sub], "D-", label=r"TDI-2.0 11D bf", lw=1.4, ms=4.5)
        # Reference N^2 line
        ref_y = sub[0]["M_flat_raw"] * (ns / ns[0]) ** 2
        ax.loglog(ns, ref_y, "k:", lw=1.0, alpha=0.7, label=r"$\propto N_{\mathrm{orb}}^2$")
        f_row = [x for x in fits if x["sxs_id"] == sid and x["M_det"] == 3.0e5]
        ttl = f"{sid}"
        if f_row:
            fr = f_row[0]
            ttl += f"\n" + rf"$\beta_{{\mathrm{{flat}}}}={fr.get('beta_M_flat_raw',0):.2f}$, $\beta_{{\mathrm{{bf11}}}}={fr.get('beta_M_bf11_lin',0):.2f}$"
        ax.set_title(ttl, fontsize=9.5)
        ax.set_xlabel(r"Orbits before merger $N_{\mathrm{orb}}$")
    axes[0].set_ylabel("Mismatch")
    axes[0].legend(fontsize=7.5, loc="best")
    fig.suptitle(r"Waveform-Length Scaling of Mismatch at $M_{\mathrm{det}}=3\times 10^5\,M_\odot$ (cf. Mitman et al. 2025)", y=1.03)
    fig.tight_layout()
    fig.savefig(FIG / "fig3_length_scaling.png", bbox_inches="tight")
    plt.close(fig)


def fig4_inclination_hm():
    rows = json.loads((RES / "inclination_hm_ablation.json").read_text())
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4))
    for ax, sid in zip(axes, ("SXS:BBH:1107", "SXS:BBH:0165")):
        sub = [r for r in rows if r["sxs_id"] == sid and r["M_det"] == 1.0e6]
        for io_deg, col in [(0.0, "#1f77b4"), (30.0, "#2ca02c"), (60.0, "#ff7f0e"), (90.0, "#d62728")]:
            s = sorted([r for r in sub if abs(r["iota_deg"] - io_deg) < 1.0], key=lambda r: r["ell_max"])
            if not s:
                continue
            ls = [r["ell_max"] for r in s]
            ax.semilogy(ls, [r["M_nr_tphi"] for r in s], "o-", color=col, lw=1.5, ms=4.5, label=rf"NR err $\iota={io_deg:.0f}^\circ$")
            s_hm = [r for r in s if r["ell_max"] < 8 and r["M_hm_omit_tphi"] > 0]
            if s_hm:
                ax.semilogy([r["ell_max"] for r in s_hm], [r["M_hm_omit_tphi"] for r in s_hm], "x--", color=col, lw=1.0, alpha=0.7)
        ax.set_xlabel(r"$\ell_{\max}$")
        ax.set_title(f"{sid} ($M=10^6 M_\\odot$)\nsolid: NR truncation, dashed: omitted $\\ell>\\ell_{{\\max}}$")
        ax.axhline(5e-7, color="k", ls=":", lw=0.9, label=r"SNR $10^3$ threshold")
    axes[0].set_ylabel(r"$(t,\phi)$-aligned TDI-2.0 Mismatch")
    axes[1].legend(fontsize=7.5, loc="best")
    fig.tight_layout()
    fig.savefig(FIG / "fig4_inclination_hm.png")
    plt.close(fig)


def fig5_multilev_convergence():
    conv = json.loads((RES / "multires_convergence.json").read_text())
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 7.2), sharex="col")
    grp_a = ["SXS:BBH:0304", "SXS:BBH:1107", "SXS:BBH:0172", "SXS:BBH:2128", "SXS:BBH:2160"]
    grp_b = ["SXS:BBH:0165", "SXS:BBH:1357", "SXS:BBH:1360", "SXS:BBH:1415", "SXS:BBH:1110"]
    for row_i, (key, ylab) in enumerate([
        ("consec_M_tphi_1e6", r"Consecutive $\mathcal{M}_{t,\phi}$ ($10^6\,M_\odot$)"),
        ("consec_M_bf11_1e6", r"Consecutive $\mathcal{M}_{\mathrm{bf,11}}$ ($10^6\,M_\odot$)"),
    ]):
        for col_i, (grp, ttl) in enumerate([(grp_a, "Non-precessing (4–5 Levs)"), (grp_b, "Precessing / Eccentric / Long")]):
            ax = axes[row_i, col_i]
            for c in conv:
                if c["sxs_id"] not in grp:
                    continue
                ys = c[key]
                xs = np.arange(len(ys))
                ax.semilogy(xs, ys, "o-", lw=1.5, ms=5.5, label=f"{c['sxs_id'].replace('SXS:BBH:','')} ({c['levs'][0]}..{c['levs'][-1]})")
            if row_i == 0:
                ax.set_title(ttl)
                ax.legend(fontsize=8, loc="best")
            else:
                ax.set_xlabel("Consecutive resolution pair index (low → high)")
            if col_i == 0:
                ax.set_ylabel(ylab)
    fig.suptitle("Empirical Multi-Resolution Convergence Across Real SXS Catalog v3 Simulations", y=1.01)
    fig.tight_layout()
    fig.savefig(FIG / "fig5_multilev_convergence.png", bbox_inches="tight")
    plt.close(fig)


def main():
    style()
    FIG.mkdir(parents=True, exist_ok=True)
    for fn in (fig1_mismatch_hierarchy, fig2_improvement_vs_mass, fig3_length_scaling, fig4_inclination_hm, fig5_multilev_convergence):
        try:
            fn()
            print(f"Generated {fn.__name__}")
        except Exception as exc:
            print(f"Skipped {fn.__name__}: {exc}")


if __name__ == "__main__":
    main()

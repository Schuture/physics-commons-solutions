"""Generate publication-quality figures for PC-001699 from kstar_results.json
and cauchy_and_gl_validation.json.
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

OUT = Path("work/PC-001699")


def main() -> None:
    prod = json.loads((OUT / "kstar_results.json").read_text())
    cval = json.loads((OUT / "cauchy_and_gl_validation.json").read_text())
    sfix_p = OUT / "streaming_fix_results.json"
    sfix = json.loads(sfix_p.read_text()) if sfix_p.exists() else {}
    masses = np.array(prod["masses_g"])

    plt.rcParams.update({
        "font.size": 10,
        "axes.labelsize": 11,
        "legend.fontsize": 8.0,
        "figure.dpi": 150,
    })

    # ---- Figure 1: 4-Mode Ablation across 4 key environments ----
    fig, axes = plt.subplots(2, 2, figsize=(12.0, 8.6), sharex=True)
    panel_envs = [
        ("Dwarf_np1", r"Dwarf ($n_p=1\,\mathrm{pc}^{-3},\,\sigma_{\rm DM}=\sigma_*=9\,\mathrm{km/s}$)"),
        ("MW_disk_star30", r"MW disk ($n_p=0.14\,\mathrm{pc}^{-3},\,\sigma_{\rm DM}=150,\,\sigma_*=30\,\mathrm{km/s}$)"),
        ("MW_disk_hgs_sig150", r"MW disk HGS ($\sigma_{\rm DM}=\sigma_*=150\,\mathrm{km/s}$)"),
        ("GC_47Tuc_np1e4_s10", r"47 Tuc-like GC ($n_p=10^4\,\mathrm{pc}^{-3},\,\sigma=10\,\mathrm{km/s}$)"),
    ]
    for ax, (ekey, title) in zip(axes.flat, panel_envs):
        e = prod["envs"][ekey]
        r0 = e["modes"]["M0_HGS25_1orb"]
        r1 = e["modes"]["M1_K1_static_multi"]
        r2 = e["modes"]["M2_K30_static_multi"]
        r3 = e["modes"]["M3_K30_moving_multi"]
        nop = np.array([x["Gamma_nopert"] for x in r0])
        g0 = np.array([x["Gamma_mrg"] for x in r0])
        g1 = np.array([x["Gamma_mrg"] for x in r1])
        g2 = np.array([x["Gamma_mrg"] for x in r2])
        g3 = np.array([x["Gamma_mrg"] for x in r3])
        s3 = np.array([x["sigma_mrg"] for x in r3])
        eq30 = np.array([x["Gamma_Eq30"] for x in r0])

        ax.loglog(masses, np.where(nop > 0, nop, np.nan), "k--", lw=1.3, label="No perturber")
        ax.loglog(masses, np.where(eq30 > 0, eq30, np.nan), color="gray", ls=":", lw=1.2, label=r"HGS25 Eq. (30) ($\propto m^{7/2}$)")
        ax.loglog(masses, np.where(g0 > 0, g0, np.nan), "s-", color="#1f77b4", ms=4, lw=1.5, label="M0: HGS25 1-star, 1-orb")
        ax.loglog(masses, np.where(g1 > 0, g1, np.nan), "^--", color="#ff7f0e", ms=3.5, lw=1.3, label="M1: 1-star static multi-orb")
        ax.loglog(masses, np.where(g2 > 0, g2, np.nan), "v-", color="#9467bd", ms=4, lw=1.6, label=r"M2: $K=30$ static (collective)")
        mask3 = g3 > 0
        ax.errorbar(masses[mask3], g3[mask3], yerr=s3[mask3], fmt="o-", color="#d62728", ms=4.0, lw=1.7, alpha=0.65, capsize=2, label=r"M3: $K=30$ moving (end-respawn)")
        if "ns_streaming" in sfix and ekey in sfix["ns_streaming"]:
            sm = np.array([x["m_g"] for x in sfix["ns_streaming"][ekey]])
            sg = np.array([x["Gamma_stream"] for x in sfix["ns_streaming"][ekey]])
            ss = np.array([x["sigma_stream"] for x in sfix["ns_streaming"][ekey]])
            ms = sg > 0
            if np.any(ms):
                ax.errorbar(sm[ms], sg[ms], yerr=ss[ms], fmt="*", color="black", ms=9.5, mew=0.6, mec="yellow", capsize=2.5, zorder=6, label="Exact Poisson-chord stream")

        ax.axvline(e["m_pert_Eq29_g"], color="#1f77b4", ls="--", alpha=0.35, lw=1.0)
        ax.axvline(e["m_P1_eq_tenc_g"], color="#d62728", ls="-.", alpha=0.45, lw=1.0)
        ymax = max(float(np.nanmax(nop)), 1e-30)
        ax.set_xlim(1e18, 2e23)
        ax.set_ylim(ymax * 1e-4, ymax * 5.0)
        ax.set_title(title, fontsize=9.8)
        ax.set_ylabel(r"$\Gamma_{\rm mrg}$ [s$^{-1}$ at $1\,\mathrm{GeV\,cm^{-3}}$]")
        ax.grid(True, which="both", alpha=0.2)
    for ax in axes[1]:
        ax.set_xlabel(r"PBH mass $m$ [g]")
    axes[0, 0].legend(loc="lower right", frameon=True, fontsize=7.3)
    fig.suptitle(r"Collective $K$-Star Suppression vs Moving-Perturber Relief ($M=1.52\,M_\odot, R=11.6\,\mathrm{km}$)", fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(OUT / "fig1_rates_ablation.png")
    plt.close(fig)

    # ---- Figure 2: Exact 2D Cauchy-Levy Theorem & K_mean Convergence + M3/M0 Sign Flip ----
    fig, axes = plt.subplots(1, 3, figsize=(13.8, 4.3))
    # (a) 2D Cauchy-Levy theorem vs K=200 MC vs 1-star HGS25
    ax = axes[0]
    cr = cval["cauchy_2d_theorem"]["cdf_comparison"]
    u = np.array([x["S0_over_gammaC"] for x in cr])
    pe = np.array([x["P_exact_Cauchy2D"] for x in cr])
    pm = np.array([x["P_MC_K200"] for x in cr])
    p1 = np.array([x["P_1star_HGS25"] for x in cr])
    u_dense = np.logspace(-2, 0.8, 100)
    ax.loglog(u_dense, 1.0 - 1.0 / np.sqrt(1.0 + u_dense ** 2), "k-", lw=1.8, label=r"Exact 2D Cauchy: $1-(1+u^2)^{-1/2}$")
    ax.loglog(u, pm, "ro", ms=5, label=r"$K=200$ Poisson MC")
    ax.loglog(u, p1, "bs--", ms=4, lw=1.2, label="1-star nearest (HGS25)")
    ax.loglog(u_dense[:50], 0.5 * u_dense[:50] ** 2, "r:", lw=1.1, label=r"Asymptotic $\propto u^2 \propto m^7$")
    ax.set_xlabel(r"$u = S_0 / \gamma_C$ ($\propto m^{7/2}/(n_p\langle M_p\rangle)$)")
    ax.set_ylabel(r"$P(|\delta\mathbf{L}| < L_1)$")
    ax.set_title("(a) 2D Cauchy–Lévy Static Tidal Law")
    ax.grid(True, which="both", alpha=0.2)
    ax.legend(fontsize=7.2)

    # (b) K_mean convergence
    ax = axes[1]
    if "convergence" in prod:
        for key, col, lbl in [
            ("Dwarf_3.16e21g", "#1f77b4", r"Dwarf $3.16\times 10^{21}\,$g (end-resp.)"),
            ("GC_47Tuc_3.16e22g", "#d62728", r"47 Tuc $3.16\times 10^{22}\,$g (end-resp.)"),
            ("MW_disk_s150_1e21g", "#2ca02c", r"MW ($\sigma_*=150$) $10^{21}\,$g (depleted!)"),
        ]:
            if key in prod["convergence"]:
                ks, gs, ss = [], [], []
                for row in prod["convergence"][key]:
                    if row["test"].startswith("K_mean="):
                        ks.append(float(row["test"].split("=")[1]))
                        gs.append(row["Gamma_mrg"])
                        ss.append(row["sigma_mrg"])
                ks = np.array(ks); gs = np.array(gs); ss = np.array(ss)
                ref = gs[-1] if gs[-1] > 0 else 1.0
                ax.errorbar(ks, gs / ref, yerr=ss / ref, fmt="o-", color=col, lw=1.5, ms=4, capsize=2, label=lbl)
    if "mw_s150_invariance" in sfix:
        sr = [x for x in sfix["mw_s150_invariance"] if x["m_g"] > 2e21]
        if sr:
            ks = np.array([x["K_mean"] for x in sr])
            gs = np.array([x["Gamma_mrg"] for x in sr])
            ss = np.array([x["sigma_mrg"] for x in sr])
            ref = gs[-1] if gs[-1] > 0 else 1.0
            ax.errorbar(ks, gs / ref, yerr=ss / ref, fmt="*-", color="black", lw=1.8, ms=8.5, capsize=2.5, label=r"MW $3.16\times 10^{21}\,$g (chord-stream)")
    ax.set_xscale("log")
    ax.axhline(1.0, color="k", ls=":", lw=1.0)
    ax.set_xlabel(r"Poisson field mean $K_{\rm mean}$")
    ax.set_ylabel(r"$\Gamma_{\rm mrg}(K_{\rm mean}) / \Gamma_{\rm mrg}(120)$")
    ax.set_title(r"(b) Convergence in $K_{\rm mean}$")
    ax.grid(True, which="both", alpha=0.2)
    ax.legend(fontsize=7.5)

    # (c) M3 / M0 Ratio across environments
    ax = axes[2]
    for ekey, col, lbl in [
        ("Dwarf_np1", "#1f77b4", "Dwarf (9 km/s)"),
        ("MW_disk_star30", "#2ca02c", "MW disk (30 km/s)"),
        ("MW_disk_hgs_sig150", "#17becf", "MW disk (150 km/s)"),
        ("GC_M4_np1e3_s5", "#ff7f0e", "M4 GC (5 km/s)"),
        ("GC_47Tuc_np1e4_s10", "#d62728", "47 Tuc GC (10 km/s)"),
        ("GC_Ter5_np1e5_s15", "#9467bd", "Ter 5 GC (15 km/s)"),
    ]:
        e = prod["envs"][ekey]
        g0 = np.array([x["Gamma_mrg"] for x in e["modes"]["M0_HGS25_1orb"]])
        g3 = np.array([x["Gamma_mrg"] for x in e["modes"]["M3_K30_moving_multi"]])
        mask = (g0 > 0) & (g3 > 0)
        if mask.any():
            # Replace depleted end-respawn points with exact Poisson-chord streaming values where available
            g_use = g3.copy()
            if "ns_streaming" in sfix and ekey in sfix["ns_streaming"]:
                for x in sfix["ns_streaming"][ekey]:
                    idx = int(np.argmin(np.abs(np.log10(masses) - np.log10(x["m_g"]))))
                    g_use[idx] = x["Gamma_stream"]
            m_use = (g0 > 0) & (g_use > 0)
            if np.any(m_use):
                ax.loglog(masses[m_use], g_use[m_use] / g0[m_use], "o-", color=col, lw=1.6, ms=4, label=lbl)
    ax.axhline(1.0, color="k", ls="--", lw=1.0)
    ax.set_xlabel(r"PBH mass $m$ [g]")
    ax.set_ylabel(r"$\Gamma_{\rm mrg}^{\rm K30\,mov\,(stream)} / \Gamma_{\rm mrg}^{\rm HGS25}$")
    ax.set_title("(c) Regime Flip: Collective vs Impulsive")
    ax.grid(True, which="both", alpha=0.2)
    ax.legend(fontsize=7.0)
    fig.tight_layout()
    fig.savefig(OUT / "fig2_cauchy_convergence_ratio.png")
    plt.close(fig)

    # ---- Figure 3: EOS/Drag/t_cons Brackets & 95% CL f_PBH Bounds + WD ----
    fig, axes = plt.subplots(1, 3, figsize=(13.8, 4.3))
    ax = axes[0]
    gc_b = prod["eos_drag_cons_brackets"]["GC_47Tuc_np1e4_s10"]
    for ckey, ls, col, lbl in [
        ("NS_BSk20_local_v", "-", "#1f77b4", "TOV BSk-20 proxy"),
        ("NS_BSk20_coll_Mach", "--", "#d62728", "Collisional Mach DF"),
        ("NS_BSk20_bind0.1", ":", "#9467bd", "Binding-suppressed (0.1x)"),
        ("NS_BSk20_boost2.0", "-.", "#2ca02c", "Drag boost (2x)"),
        ("NS_heavy_212_local_v", "-", "#ff7f0e", "Heavy TOV 2.12 Msun"),
        ("NS_BSk20_tcons100x", "--", "#8c564b", "t_cons 100x delayed"),
    ]:
        gm = np.array([x["Gamma_mrg"] for x in gc_b[ckey]])
        ax.loglog(masses, np.where(gm > 0, gm, np.nan), ls, marker="o", ms=3.5, color=col, lw=1.6, label=lbl)
    ax.set_xlabel(r"PBH mass $m$ [g]")
    ax.set_ylabel(r"$\Gamma_{\rm mrg}$ [s$^{-1}$ at $1\,\mathrm{GeV\,cm^{-3}}$]")
    ax.set_title(r"(a) 47 Tuc GC: EOS / Drag / $t_{\rm cons}$")
    ax.grid(True, which="both", alpha=0.2)
    ax.legend(fontsize=7.2)

    ax = axes[1]
    gc47 = prod["envs"]["GC_47Tuc_np1e4_s10"]["modes"]
    t_age = 10.0 * 1e9 * 3.15576e7
    g3 = np.array([x["Gamma_mrg"] for x in gc47["M3_K30_moving_multi"]])
    g0 = np.array([x["Gamma_mrg"] for x in gc47["M0_HGS25_1orb"]])
    for rho_gev, col in [(100.0, "#2ca02c"), (1e3, "#ff7f0e"), (1e4, "#d62728")]:
        f3 = np.where(g3 > 0, np.minimum(1.0, np.log(20.0) / np.where(g3 > 0, 25.0 * g3 * rho_gev * t_age, 1.0)), np.nan)
        f0 = np.where(g0 > 0, np.minimum(1.0, np.log(20.0) / np.where(g0 > 0, 25.0 * g0 * rho_gev * t_age, 1.0)), np.nan)
        ax.loglog(masses, f3, "o-", color=col, lw=1.8, ms=4.0, label=rf"47 Tuc ($N=25$), $\rho={rho_gev:g}$")
        ax.loglog(masses, f0, ":", color=col, lw=1.2, alpha=0.75)
    gm4 = np.array([x["Gamma_mrg"] for x in prod["envs"]["GC_M4_np1e3_s5"]["modes"]["M3_K30_moving_multi"]])
    f_m4 = np.where(gm4 > 0, np.minimum(1.0, np.log(20.0) / np.where(gm4 > 0, gm4 * 1e4 * t_age, 1.0)), np.nan)
    ax.loglog(masses, f_m4, "s--", color="#1f77b4", lw=1.7, ms=4.0, label=r"M4 ($N=1$), $\rho=10^4$")
    ax.axhline(1.0, color="k", ls="-", lw=0.8)
    ax.set_xlim(8e21, 1.3e23)
    ax.set_ylim(2e-2, 1.5)
    ax.set_xlabel(r"PBH mass $m$ [g]")
    ax.set_ylabel(r"95% CL $f_{\rm PBH}$ ($t=10\,\mathrm{Gyr}$, $\rho$ in $\mathrm{GeV/cm^3}$)")
    ax.set_title("(b) Bounds: Solid=K30 mov, Dot=HGS25")
    ax.grid(True, which="both", alpha=0.2)
    ax.legend(fontsize=7.5)

    ax = axes[2]
    wd10 = prod["white_dwarfs"]["WD_CO_100"]["GC_M4_np1e3_s5"]
    wd06 = prod["white_dwarfs"]["WD_CO_060"]["GC_M4_np1e3_s5"]
    g_w10_n = np.array([x["Gamma_nopert"] for x in wd10["M0_HGS25"]])
    g_w10_m = np.array([x["Gamma_mrg"] for x in wd10["M3_K30_moving"]])
    g_w06_n = np.array([x["Gamma_nopert"] for x in wd06["M0_HGS25"]])
    g_w06_m = np.array([x["Gamma_mrg"] for x in wd06["M3_K30_moving"]])
    g_ns_m = np.array([x["Gamma_mrg"] for x in prod["envs"]["GC_M4_np1e3_s5"]["modes"]["M3_K30_moving_multi"]])
    ax.loglog(masses, np.where(g_ns_m > 0, g_ns_m, np.nan), "k-", lw=1.8, label=r"NS $1.52\,M_\odot$ M4 (K30 mov)")
    ax.loglog(masses, np.where(g_w10_n > 0, g_w10_n, np.nan), "--", color="#1f77b4", lw=1.3, label=r"WD $1.0\,M_\odot$ M4 (no pert)")
    ax.loglog(masses, np.where(g_w10_m > 0, g_w10_m, np.nan), "o-", color="#1f77b4", lw=1.7, ms=3.5, label=r"WD $1.0\,M_\odot$ M4 (K30 mov)")
    ax.loglog(masses, np.where(g_w06_n > 0, g_w06_n, np.nan), "--", color="#d62728", lw=1.3, label=r"WD $0.6\,M_\odot$ M4 (no pert)")
    ax.loglog(masses, np.where(g_w06_m > 0, g_w06_m, np.nan), "s-", color="#d62728", lw=1.7, ms=3.5, label=r"WD $0.6\,M_\odot$ M4 (K30 mov)")
    ax.set_xlabel(r"PBH mass $m$ [g]")
    ax.set_ylabel(r"$\Gamma_{\rm mrg}$ [s$^{-1}$ at $1\,\mathrm{GeV\,cm^{-3}}$]")
    ax.text(0.04, 0.42, "WD K30 mov = 0\nfor all m ≤ 10²³ g", transform=ax.transAxes, fontsize=7.8,
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="gray", alpha=0.85))
    ax.set_title("(c) M4 GC: NS vs Old CO White Dwarfs")
    ax.grid(True, which="both", alpha=0.2)
    ax.legend(fontsize=7.2)
    fig.tight_layout()
    fig.savefig(OUT / "fig3_brackets_fpbh_wd.png")
    plt.close(fig)

    print("Saved fig1_rates_ablation.png, fig2_cauchy_convergence_ratio.png, fig3_brackets_fpbh_wd.png")


if __name__ == "__main__":
    main()

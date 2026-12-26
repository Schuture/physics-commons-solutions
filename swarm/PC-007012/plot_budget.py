"""Generate diagnostic figures for PC-007012 from satgen_budget_results.json."""

from __future__ import annotations

import json
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))


def main() -> None:
    res = json.load(open(os.path.join(SCRIPT_DIR, "satgen_budget_results.json")))
    ens = res["ensembles"]
    eb = res["error_budget"]
    rec = res["reconciled_estimate"]
    pre = {r["mode"]: r for r in res["preinfall_toggle"]}
    rad = res["radial_profile"]
    dis = res["disruption_toggle"]
    cn = res["convergence_n_trees"]
    cr = res["convergence_resolution"]

    plt.rcParams.update({"font.size": 9.5, "axes.grid": True, "grid.alpha": 0.25})

    # --- Figure 1: Error budget & reconciled f_s * Sigma_sub ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.4, 5.2), gridspec_kw={"width_ratios": [1.3, 1.0]})

    # Extract factors cleanly
    rows = [
        ("Central galaxy (10–20 kpc)\n[Gannon+25 Sec. III.3]", 0.85, 0.85, "lit"),
        ("Cosmology + M_host (50 kpc)\n[P18/10¹³ vs Chin/10¹³·¹²]", eb[0]["ratio_50kpc"], eb[0]["ratio_50kpc"], "satgen"),
        ("He+25 Eq. 4 vs DASH (50 kpc)\n[m/m_in → (m/m_in)⁰·⁶⁵]", eb[3]["ratio_50kpc_he25_vs_dash"], eb[3]["ratio_50kpc_he25_vs_dash"], "satgen"),
        ("Indirect pre-infall (w=0 / twostage)\n[SatGen paired, <50 kpc]", eb[4]["ratio_50kpc_w0_over_twostage"], eb[4]["ratio_50kpc_w0_over_twostage"], "satgen"),
        ("Indirect pre-infall (w=0 / w=0.25)\n[SatGen paired, <50 kpc]", eb[4]["ratio_50kpc_w0_over_w025"], eb[4]["ratio_50kpc_w0_over_w025"], "satgen"),
        ("Pre-infall (Du+25 <30 kpc)\n[2503.07728 Eq. 18]", 1.40, 1.40, "lit"),
        ("Order ≥ 2 subhalos (50 kpc)\n[SatGen all / direct-only]", eb[5]["ratio_50kpc_all_over_direct"], eb[5]["ratio_50kpc_all_over_direct"], "satgen"),
        ("Caterpillar / Symphony (<R_vir)\n[Nadler+23 Sec. V.3]", 1.25, 1.25, "lit"),
        ("Symfind / Rockstar (MW, R_vir)\n[2308.10926 Fig. 10, m_peak]", 1.15, 1.40, "lit"),
        ("Symfind / Rockstar (MW, R_vir/4)\n[2308.10926 Fig. 10, m_peak]", 1.35, 2.20, "lit"),
        ("Art. disruption (100p, 0.1 r_v)\n[Benson&Du22 Sec. 3.2]", 1.80, 1.80, "lit"),
        ("Art. disruption (100p, 0.02 r_v)\n[Benson&Du22 Sec. 3.2]", 2.80, 2.80, "lit"),
    ]
    y = np.arange(len(rows))
    for i, (lbl, lo, hi, kind) in enumerate(rows):
        col = "#1f77b4" if kind == "satgen" else "#d95f02"
        if abs(hi - lo) < 1e-6:
            ax1.plot([1.0, lo], [i, i], color=col, lw=3.0, solid_capstyle="round")
            ax1.scatter([lo], [i], color=col, s=42, zorder=4)
            ax1.text(max(1.0, lo) * 1.04, i, f"{lo:.2f}×", va="center", fontsize=8.0)
        else:
            ax1.plot([lo, hi], [i, i], color=col, lw=6.0, alpha=0.75, solid_capstyle="round")
            ax1.scatter([lo, hi], [i, i], color=col, s=28, zorder=4)
            ax1.text(hi * 1.04, i, f"{lo:.2f}–{hi:.2f}×", va="center", fontsize=8.0)
    ax1.axvline(1.0, color="k", lw=1.0, ls="--")
    ax1.set_xscale("log")
    ax1.set_xlim(0.7, 3.8)
    ax1.set_yticks(y)
    ax1.set_yticklabels([r[0] for r in rows], fontsize=7.8)
    ax1.set_xlabel("Multiplicative factor (log scale)")
    ax1.set_title("A. Discrepancy Factor Decomposition")
    # Legend proxies
    ax1.plot([], [], color="#1f77b4", lw=3, label="Measured here (SatGen)")
    ax1.plot([], [], color="#d95f02", lw=3, label="Opened-paper values")
    ax1.legend(loc="lower right", fontsize=8.0, framealpha=0.92)

    # Panel B: f_s * Sigma_sub [10^-3 kpc^-2]
    b_rows = [
        ("Gannon+25 Galacticus\n(Table 2, 10–20 kpc, ±1σ host)", 10.7, 10.7 - 3.81, 10.7 + 3.81, "#2ca02c"),
        ("Symphony raw\n(Gannon+25 Table 3, scaled)", 5.75, 5.0, 6.0, "#7f7f7f"),
        ("Galacticus × pre-infall\n(Du+25 [0.70–1.00]×)", 0.5 * 1e3 * sum(rec["galacticus_preinfall_corrected_range_kpc2"]),
         1e3 * rec["galacticus_preinfall_corrected_range_kpc2"][0],
         1e3 * rec["galacticus_preinfall_corrected_range_kpc2"][1], "#2ca02c"),
        ("Symphony × Symfind\n([1.15–2.20]×, m_peak upper)", 0.5 * 1e3 * sum(rec["symphony_symfind_corrected_range_kpc2"]),
         1e3 * rec["symphony_symfind_corrected_range_kpc2"][0],
         1e3 * rec["symphony_symfind_corrected_range_kpc2"][1], "#d95f02"),
        ("SatGen w_eff=0.0 (<50 kpc)\n(no pre-infall strip)", pre["w_eff=0.00"]["fs_Sigma_50_e3"],
         pre["w_eff=0.00"]["fs_Sigma_50_e3"], pre["w_eff=0.00"]["fs_Sigma_50_e3"], "#9467bd"),
        ("SatGen twostage (<50 kpc)\n(baseline, 224 trees)", ens["base_P18_13p0_z0p5_224trees_ge1e8"]["fs_Sigma_sub_50_e3"],
         ens["base_P18_13p0_z0p5_224trees_ge1e8"]["fs_Sigma_sub_50_e3"] - ens["base_P18_13p0_z0p5_224trees_ge1e8"]["fs_Sigma_sub_50_se_e3"],
         ens["base_P18_13p0_z0p5_224trees_ge1e8"]["fs_Sigma_sub_50_e3"] + ens["base_P18_13p0_z0p5_224trees_ge1e8"]["fs_Sigma_sub_50_se_e3"], "#1f77b4"),
        ("SatGen twostage (10–20 kpc)\n(baseline, 224 trees)", ens["base_P18_13p0_z0p5_224trees_ge1e8"]["fs_Sigma_sub_1020_e3"],
         ens["base_P18_13p0_z0p5_224trees_ge1e8"]["fs_Sigma_sub_1020_e3"] - ens["base_P18_13p0_z0p5_224trees_ge1e8"]["fs_Sigma_sub_1020_se_e3"],
         ens["base_P18_13p0_z0p5_224trees_ge1e8"]["fs_Sigma_sub_1020_e3"] + ens["base_P18_13p0_z0p5_224trees_ge1e8"]["fs_Sigma_sub_1020_se_e3"], "#1f77b4"),
    ]
    ol_lo = 1e3 * rec["overlap_band_kpc2"][0]
    ol_hi = 1e3 * rec["overlap_band_kpc2"][1]
    ax2.axvspan(ol_lo, ol_hi, color="#bcbd22", alpha=0.18, label=f"Overlap [{ol_lo:.1f}, {ol_hi:.1f}]")
    yb = np.arange(len(b_rows))
    for i, (lbl, mid, lo, hi, col) in enumerate(b_rows):
        ax2.errorbar([mid], [i], xerr=[[mid - lo], [hi - mid]], fmt="o", color=col, capsize=4, lw=2.2, ms=6)
    ax2.set_yticks(yb)
    ax2.set_yticklabels([r[0] for r in b_rows], fontsize=8.0)
    ax2.set_xlabel(r"$f_s \cdot \Sigma_{\mathrm{sub}}$ [$10^{-3}\,\mathrm{kpc}^{-2}$]")
    ax2.set_title(r"B. Reconciled Evolved Amplitude ($10^{13}\,M_\odot, z=0.5$)")
    ax2.set_xlim(0, 24.0)
    ax2.legend(loc="upper right", fontsize=8.0, framealpha=0.92)

    fig.tight_layout()
    fig.savefig(os.path.join(SCRIPT_DIR, "fig_discrepancy_budget.png"), dpi=160, bbox_inches="tight")
    plt.close(fig)

    # --- Figure 2: Radial profile, disruption toggles, convergence ---
    fig, (a1, a2, a3) = plt.subplots(1, 3, figsize=(13.5, 4.3))

    rm = [r["r_mid_kpc"] for r in rad]
    a1.errorbar(rm, [r["fs_Sigma_all_1e8_e3"] for r in rad], yerr=[r["fs_Sigma_all_1e8_se_e3"] for r in rad],
                fmt="-o", label=r"Baseline ($m\geq 10^8$)", capsize=3)
    a1.plot(rm, [r["fs_Sigma_all_9p9e8_e3"] for r in rad], "-s", label=r"$m\geq 9.9\times 10^8$ (300p)")
    a1.plot(rm, [r["fs_Sigma_direct_1e8_e3"] for r in rad], "--^", label=r"Direct only (order 1)")
    a1.plot(rm, [r["fs_Sigma_rmin0p05_1e8_e3"] for r in rad], ":d", label=r"$r_{\min}\geq 0.05\,r_v$")
    a1.axhspan(10.7 - 3.81, 10.7 + 3.81, color="#2ca02c", alpha=0.12, label="Gannon+25 (10–20 kpc)")
    a1.set_xscale("log")
    a1.set_xlabel(r"Projected radius $R$ [kpc]")
    a1.set_ylabel(r"$f_s \cdot \Sigma_{\mathrm{sub}}(R)$ [$10^{-3}\,\mathrm{kpc}^{-2}$]")
    a1.set_title("A. Projected Radial Profile (224 trees)")
    a1.set_ylim(1.0, 16.0)
    a1.set_ylim(0.5, 16.0)
    a1.legend(fontsize=7.0, loc="lower left", ncol=1, framealpha=0.9)

    # Panel B: Disruption toggles
    dt_keep = dis[:8]
    xd = np.arange(len(dt_keep))
    w = 0.27
    a2.bar(xd - w, [r["vir_ratio"] for r in dt_keep], w, label=r"$<R_{\rm vir}$")
    a2.bar(xd, [r["p50_ratio"] for r in dt_keep], w, label=r"$<50$ kpc")
    a2.bar(xd + w, [r["p1020_ratio"] for r in dt_keep], w, label="10–20 kpc")
    a2.set_xticks(xd)
    a2.set_xticklabels([r["cut"].replace("none (baseline, >=1e8)", "none").replace("r_min", r"$r_{\min}$")
                        for r in dt_keep], rotation=35, ha="right", fontsize=7.0)
    a2.set_ylim(0, 1.15)
    a2.set_ylabel("Ratio to baseline")
    a2.set_title("B. Disruption / Stripping Cuts")
    a2.legend(fontsize=7.5)

    # Panel C: Convergence in N_tree and psi_res
    nt = [r["n_trees"] for r in cn]
    a3.errorbar(nt, [r["fs_Sigma_50_e3"] for r in cn], yerr=[r["fs_Sigma_50_se_e3"] for r in cn],
                fmt="-o", capsize=3, label=r"$<50$ kpc ($\psi_{\rm res}=10^{-5.0}$)")
    a3.plot(nt, [r["fs_Sigma_1020_e3"] for r in cn], "--s", label=r"10–20 kpc ($\psi_{\rm res}=10^{-5.0}$)")
    for r in cr:
        if r["fs_Sigma_50_ge1e8_e3"] is not None and r["psi_res"] == "10^-5.3":
            a3.axhline(r["fs_Sigma_50_ge1e8_e3"], color="#d95f02", ls=":", lw=1.6,
                       label=rf"$\psi_{{\rm res}}=10^{{-5.3}}$ ({r['n_trees']} trees)")
    a3.set_xlabel("Number of merger trees $N_{\\rm tree}$")
    a3.set_ylabel(r"$f_s \cdot \Sigma_{\mathrm{sub}}$ [$10^{-3}\,\mathrm{kpc}^{-2}$]")
    a3.set_title("C. Tree-Count & Resolution Convergence")
    a3.legend(fontsize=7.3, loc="best")

    fig.tight_layout()
    fig.savefig(os.path.join(SCRIPT_DIR, "fig_toggles_convergence.png"), dpi=160, bbox_inches="tight")
    plt.close(fig)
    print("Saved fig_discrepancy_budget.png and fig_toggles_convergence.png")


if __name__ == "__main__":
    main()

"""Generate publication-quality summary figures for PC-008604."""

import json
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    df_sw = pd.read_csv(os.path.join(HERE, "sweep_results.csv"))
    df_sc = pd.read_csv(os.path.join(HERE, "pop_scenarios.csv"))
    df_tau = pd.read_csv(os.path.join(HERE, "verify_tau_reprocessing.csv"))
    seds = np.load(os.path.join(HERE, "sweep_representative_seds.npz"))

    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.25})

    # Fig 1: L_nu/L_GeV and L_CR_esc/L_GeV vs f_had_GeV across classes & regimes
    fig, axes = plt.subplots(2, 4, figsize=(16, 8), sharex=True)
    panels = [("FSRQ_Q_3C279", "FSRQ Quiescent (3C 279)"),
              ("LBL_Q_PKS0426", "LBL Quiescent (PKS 0426-380)"),
              ("HBL_Q_Mkn421", "HBL Quiescent (Mkn 421)"),
              ("HBL_F_Mkn421", "HBL Flaring (Mkn 421)")]
    styles = {
        "A_hybrid_pgBH": ("#1f77b4", "o-", "Hybrid pγ+BH"),
        "C_opaque_core": ("#d62728", "s--", "γ-Opaque Core"),
        "B_proton_synch": ("#2ca02c", "^", "p-Synchrotron (B=30–100 G)"),
    }
    ok_col = "sed_allowed_2s_conv" if "sed_allowed_2s_conv" in df_sw.columns else "sed_allowed_3x"
    for col, (sid, title) in enumerate(panels):
        sub = df_sw[df_sw["state_id"] == sid]
        for reg, (clr, fmt, lbl) in styles.items():
            g = sub[sub["regime"] == reg].sort_values("f_had_GeV")
            if len(g) == 0:
                continue
            gpos = g[g["f_had_GeV"] > 1e-4]
            if len(gpos):
                axes[0, col].plot(gpos["f_had_GeV"], gpos["L_nu_over_L_GeV"], fmt, color=clr, label=lbl, lw=1.8, ms=6)
                axes[1, col].plot(gpos["f_had_GeV"], gpos["L_CR_over_L_GeV"], fmt, color=clr, label=lbl, lw=1.8, ms=6)
                ok = gpos[gpos[ok_col]]
                if len(ok):
                    axes[0, col].plot(ok["f_had_GeV"], ok["L_nu_over_L_GeV"], "o", mfc="none", mec="k", ms=10, mew=1.2)
                    axes[1, col].plot(ok["f_had_GeV"], ok["L_CR_over_L_GeV"], "o", mfc="none", mec="k", ms=10, mew=1.2)
        axes[0, col].set_yscale("log")
        axes[1, col].set_yscale("log")
        axes[0, col].set_title(title, fontweight="bold")
        axes[1, col].set_xlabel(r"$f_{\mathrm{had},\gamma}$ (0.1–100 GeV)")
        axes[0, col].set_ylim(1e-5, 1e2)
        axes[1, col].set_ylim(1e-1, 1e7)
    axes[0, 0].plot([], [], "o", mfc="none", mec="k", ms=9, mew=1.2, label="Converged, 2-sided SED-allowed")
    axes[0, 0].set_ylabel(r"$L_{\nu,\mathrm{all}} / L_{\gamma,\mathrm{GeV}}$")
    axes[1, 0].set_ylabel(r"$L_{\mathrm{CR,esc}} / L_{\gamma,\mathrm{GeV}}$")
    axes[0, 0].legend(fontsize=7.5, loc="lower right")
    fig.suptitle("PC-008604: Neutrino and Escaping CR Output vs Hadronic γ-Ray Fraction (Fixed GeV Flux)", fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(os.path.join(HERE, "fig1_mechanism_scaling.png"), dpi=160)
    plt.close(fig)

    # Fig 2: Representative SEDs comparing pure-lep, hybrid, p-synch, opaque core on LBL PKS 0426-380 & tau_gg reprocessing
    fig, axes = plt.subplots(1, 2, figsize=(13, 5))
    E = seds["LBL_Q_PKS0426_E"]
    ax = axes[0]
    ax.loglog(E, np.maximum(seds["LBL_Q_PKS0426_lep_tot"], 1e-20), "k-", lw=1.8, label="Pure Leptonic (γ)")
    for reg, clr, lbl in [("A_hybrid_pgBH", "#1f77b4", "Hybrid pγ+BH"),
                          ("B_proton_synch", "#2ca02c", "p-Synchrotron (B=40 G)"),
                          ("C_opaque_core", "#d62728", "γ-Opaque Core")]:
        k = f"LBL_Q_PKS0426_{reg}_tot"
        if k in seds:
            ax.loglog(E, np.maximum(seds[k], 1e-20), color=clr, lw=1.6, label=f"{lbl} (γ)")
            ax.loglog(E, np.maximum(seds[f"LBL_Q_PKS0426_{reg}_nu"], 1e-20), color=clr, lw=1.3, ls="--", label=f"{lbl} (ν all)")
    ax.set_xlim(1e-5, 1e17)
    ax.set_ylim(1e-16, 2e-10)
    ax.set_xlabel("Observer Energy [eV]")
    ax.set_ylabel(r"$\nu F_\nu$ [erg cm$^{-2}$ s$^{-1}$]")
    ax.set_title("PKS 0426-380 (LBL): Fixed GeV Flux, Different Mechanisms", fontweight="bold")
    ax.legend(fontsize=7.2, ncol=2, loc="upper left")

    ax2 = axes[1]
    dft = df_tau.sort_values("R_blob", ascending=False)
    ax2.loglog(dft["R_blob"], dft["X_boost"], "o-", color="#1f77b4", lw=1.8, label="X-ray boost (2–10 keV)")
    ax2.loglog(dft["R_blob"], dft["MeV_boost"], "s-", color="#ff7f0e", lw=1.8, label="MeV boost (0.1–100 MeV)")
    ax2.loglog(dft["R_blob"], dft["L_nu_over_L_GeV_on"] / np.maximum(dft["L_nu_over_L_GeV_off"], 1e-99),
               "^-", color="#d62728", lw=1.8, label=r"$(L_\nu/L_{\rm GeV})_{\rm cascade} / (L_\nu/L_{\rm GeV})_{\rm no\text{-}reinj}$")
    ax2.invert_xaxis()
    for _, rr in dft.iterrows():
        if rr["R_blob"] in (1e14, 5e13):
            ox = -38 if rr["R_blob"] == 5e13 else -24
            oy = -16 if rr["R_blob"] == 5e13 else 9
            ax2.annotate(rf"$\tau_{{10}}={rr['tau_gg_10GeV']:.1f}$",
                         (rr["R_blob"], rr["X_boost"]), textcoords="offset points",
                         xytext=(ox, oy), fontsize=7.5, color="#1f77b4")
    ax2.set_xlabel(r"Comoving Blob Radius $R'$ [cm] (more compact → right)")
    ax2.set_ylabel("Cascade Reprocessing Factor")
    ax2.set_title("Internal γγ Pair-Cascade Reprocessing (PKS 2345-16)", fontweight="bold")
    ax2.legend(fontsize=8, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig2_seds_and_cascades.png"), dpi=160)
    plt.close(fig)

    # Fig 3: Population consistency vs IceCube limits (2507.03989, 1611.03874, 2510.16585, 2507.17908)
    fig, ax = plt.subplots(figsize=(9.5, 5.5))
    for sc_name, clr, fmt, lbl, fcap in [
        ("S1_hybrid_3C279ref", "#1f77b4", "o-", "Hybrid (3C 279 FSRQ ref, uncapped)", 1.0),
        ("S1_hybrid_3C279ref_EddCap", "#1f77b4", "o--", "Hybrid (3C 279 ref, $P_j \\leq L_{\\rm Edd}$)", 1.0),
        ("S1c_hybrid_PKS2345ref", "#9467bd", "d-", "Hybrid (PKS 2345-16 ref, uncapped)", 1.0),
        ("S3_opaque_core", "#d62728", "s-", "γ-Opaque Core (sub-runaway, uncapped)", 0.16),
        ("S3_opaque_core_EddCap", "#d62728", "s--", "γ-Opaque Core ($P_j \\leq L_{\\rm Edd}$)", 0.16),
    ]:
        g = df_sc[(df_sc["scenario"] == sc_name) & (df_sc["f_had_GeV"] <= fcap)].sort_values("f_had_GeV")
        if len(g):
            ax.plot(g["f_had_GeV"], g["pct_IC_Fermi_x4"], fmt, color=clr, lw=1.8, ms=5, label=lbl)
    g_ps = df_sc[df_sc["scenario"] == "S2_proton_synch"]
    if len(g_ps):
        ax.scatter([1.0], g_ps["pct_IC_Fermi_x4"].values, s=90, marker="^", color="#2ca02c", zorder=5, label="p-Synchrotron (f_had=1)")
    g_r24 = df_sc[df_sc["scenario"] == "S0_R24_bestfit"]
    if len(g_r24):
        ax.axhline(g_r24["pct_IC_Fermi_x4"].iloc[0], color="gray", ls=":", lw=1.5, label="Rodrigues+2024 best fit (~20%)")
    ax.axhline(5.0, color="#2ca02c", ls="--", lw=1.2, label="IceCube/ACT (2507.03989): ~5% mm-corr.")
    ax.axhline(8.0, color="#17becf", ls="-.", lw=1.2, label="Kouch+2026 (2510.16585): ≲8% opt. flares")
    ax.axhline(27.0, color="#ff7f0e", ls="--", lw=1.4, label="IceCube 2LAC (1611.03874): ≤27% (γ=-2.5)")
    ax.axhline(50.0, color="#8c564b", ls=":", lw=1.4, label="IceCube 2LAC (1611.03874): ≤50% (γ=-2.2)")
    ax.axhline(60.0, color="#e377c2", ls="--", lw=1.4, label="Moretti & Caccianiga 2025: >60% FSRQs")
    ax.set_yscale("log")
    ax.set_ylim(1e-3, 1e4)
    ax.set_xlim(0, 1.03)
    ax.set_xlabel(r"Population-Average Hadronic γ-Ray Fraction $f_{\mathrm{had},\gamma}$ (0.1–100 GeV)")
    ax.set_ylabel("Extrapolated Fermi-LAT Blazar Diffuse ν Fraction [%]")
    ax.set_title("324-Blazar Population Extrapolation vs Published IceCube Bounds", fontweight="bold")
    ax.legend(fontsize=7.5, loc="lower right", ncol=2)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig3_population_bounds.png"), dpi=160)
    plt.close(fig)
    print("Saved fig1, fig2, fig3 cleanly.")


if __name__ == "__main__":
    main()

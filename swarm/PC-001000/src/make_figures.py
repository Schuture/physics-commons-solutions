#!/usr/bin/env python3
"""Generate publication-quality diagnostic figures for PC-001000 (revised non-redundant, matched-extent fits)."""
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from cr_data import DATA_DIR, load_benchmark_datasets, CrossSectionTable, DEFAULT_SOURCE_ABUND
from transport_solvers import solve_two_zone_1d, solve_selfgen_profile, solve_nuclei_on_1d_profile, solve_giant_halo_2d, model_observables

OUT_DIR = os.path.dirname(DATA_DIR)
SIGMA_H_FERRIERE = 8.21


def make_src(qC, qN):
    ab = dict(DEFAULT_SOURCE_ABUND)
    ab["12C"] = qC
    ab["14N"] = qN
    return ab


def main():
    fr = json.load(open(os.path.join(DATA_DIR, "fit_results.json")))
    ac = json.load(open(os.path.join(DATA_DIR, "age_comparison.json")))
    cv = np.load(os.path.join(DATA_DIR, "model_curves.npz"))
    ds = load_benchmark_datasets()
    xs = CrossSectionTable()

    plt.rcParams.update({"font.size": 9.5, "axes.grid": True, "grid.alpha": 0.25, "legend.framealpha": 0.9})
    colors = {
        "S0_unbroken": "#888888",
        "S1_break": "#1f77b4",
        "A_selfgen": "#2ca02c",
        "B_eROSITA_H2_30": "#d62728",
        "B_eROSITA_H2_14": "#e377c2",
        "C_McM_CGM_br": "#9467bd",
        "BC_hybrid": "#ff7f0e",
    }

    # --- Fig 1: Age distributions G(t) & 10Be survival fraction ---
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.0))
    t = np.array(ac["t_Myr"])
    for ax, key, title in [(axes[0], "models_10GV", "Age dist. at R = 10 GV"), (axes[1], "models_300GV", "Age dist. at R = 300 GV")]:
        d = ac[key]
        ax.loglog(t, np.maximum(d["G_S1"], 1e-12), label="S1 small halo", color=colors["S1_break"], lw=1.8)
        ax.loglog(t, np.maximum(d["G_B30"], 1e-12), label=r"B ($H_2=30$, matched)", color=colors["B_eROSITA_H2_30"], lw=1.8)
        ax.loglog(t, np.maximum(d["G_B30_D2eq1"], 1e-12), label=r"B ($H_2=30, D_2=D_1$)", color=colors["B_eROSITA_H2_30"], ls="--", lw=1.3)
        ax.loglog(t, np.maximum(d["G_B14"], 1e-12), label=r"B ($H_2=14$, geom-lim)", color=colors["B_eROSITA_H2_14"], ls=":", lw=1.5)
        ax.loglog(t, np.maximum(d["G_A_alpha43"], 1e-12), label=r"A proxy ($\alpha=4/3$)", color=colors["A_selfgen"], lw=1.6)
        ax.loglog(t, np.maximum(d["G_C_giant"], 1e-12), label="C giant CGM (3D)", color=colors["C_McM_CGM_br"], lw=1.8)
        ax.axvline(2.001, color="k", ls=":", lw=1.0, label=r"$\tau_{^{10}\mathrm{Be}}=2.00$ Myr")
        ax.set_ylim(1e-6, 2.0)
        ax.set_xlim(0.03, 500)
        ax.set_xlabel("CR Age $t$ [Myr]")
        ax.set_ylabel("$G(t)$ [Myr$^{-1}$]")
        ax.set_title(title)
    axes[0].legend(fontsize=7.0, loc="lower left")

    sf = ac["survival_fraction"]
    E = np.array(sf["E_GeVn"])
    axes[2].semilogx(E, sf["F_S1"], color=colors["S1_break"], lw=1.8, label="S1 small halo")
    axes[2].semilogx(E, sf["F_B_H2_30"], color=colors["B_eROSITA_H2_30"], lw=1.8, label=r"B ($H_2=30$, matched)")
    axes[2].semilogx(E, sf["F_B_H2_30_D2eq1"], color=colors["B_eROSITA_H2_30"], ls="--", lw=1.3, label=r"B ($H_2=30, D_2=D_1$)")
    axes[2].semilogx(E, sf["F_B_H2_14"], color=colors["B_eROSITA_H2_14"], ls=":", lw=1.5, label=r"B ($H_2=14$, geom-lim)")
    axes[2].semilogx(E, sf["F_A_alpha43"], color=colors["A_selfgen"], lw=1.6, label=r"A ($\alpha=4/3$)")
    axes[2].semilogx(E, sf["F_C_giant"], color=colors["C_McM_CGM_br"], lw=1.8, label="C giant CGM")
    axes[2].set_xlabel(r"$^{10}$Be Kinetic Energy [GeV/n]")
    axes[2].set_ylabel(r"Survival fraction $\tilde{G}(1/\gamma\tau_d)$")
    axes[2].set_title(r"$^{10}$Be Survival Fraction")
    axes[2].legend(fontsize=7.0, loc="lower right")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig1_age_distributions.png"), dpi=160)
    plt.close(fig)

    # --- Fig 2: Data vs best-fit models (fitted B/O, Be/C + derived B/C, Be/B) ---
    s0p = fr["stage1_baseline_fits"]["S0_unbroken"]["params"]
    s1p = fr["stage1_baseline_fits"]["S1_break"]["params"]
    b30p = fr["stage1_baseline_fits"]["B_eROSITA_H2_30"]["params"]
    b14p = fr["stage1_baseline_fits"]["B_eROSITA_H2_14"]["params"]
    ap = fr["stage1_baseline_fits"]["A_selfgen"]["params"]
    cp = fr["stage1_baseline_fits"]["C_McM_CGM_br"]["params"]
    bcp = fr["stage1_baseline_fits"]["BC_hybrid"]["params"]

    r_s0 = solve_two_zone_1d(xs, D0_1e28=10**s0p["log10_D0"], delta1=s0p["delta"], H1_kpc=s0p["H_kpc"], u1_kms=s0p["u1_kms"],
                             D2_ratio=1.0, H2_kpc=s0p["H_kpc"], u2_kms=s0p["u1_kms"], Sigma_H_Msun_pc2=SIGMA_H_FERRIERE,
                             source_abund=make_src(s0p["qC"], s0p["qN"]), T_grid=np.geomspace(0.015, 5000.0, 480), n_z_quad=32)
    r_s1 = solve_two_zone_1d(xs, D0_1e28=10**s1p["log10_D0"], delta1=s1p["delta"], H1_kpc=s1p["H_kpc"], u1_kms=s1p["u1_kms"],
                             D2_ratio=1.0, H2_kpc=s1p["H_kpc"], u2_kms=s1p["u1_kms"], R_break_GV=10**s1p["log10_Rb_GV"],
                             delta_hi=s1p["delta_hi"], Sigma_H_Msun_pc2=SIGMA_H_FERRIERE,
                             source_abund=make_src(s1p["qC"], s1p["qN"]), T_grid=np.geomspace(0.015, 5000.0, 480), n_z_quad=32)
    r_b30 = solve_two_zone_1d(xs, D0_1e28=10**b30p["log10_D0"], delta1=b30p["delta1"], H1_kpc=b30p["H1_kpc"], u1_kms=b30p["u1_kms"],
                              D2_ratio=10**b30p["log10_D2_ratio"], H2_kpc=30.0, u2_kms=10**b30p["log10_u2_kms"],
                              Sigma_H_Msun_pc2=SIGMA_H_FERRIERE, source_abund=make_src(b30p["qC"], b30p["qN"]),
                              T_grid=np.geomspace(0.015, 5000.0, 480), n_z_quad=32)
    r_b14 = solve_two_zone_1d(xs, D0_1e28=10**b14p["log10_D0"], delta1=b14p["delta1"], H1_kpc=b14p["H1_kpc"], u1_kms=b14p["u1_kms"],
                              D2_ratio=10**b14p["log10_D2_ratio"], H2_kpc=14.0, u2_kms=10**b14p["log10_u2_kms"],
                              Sigma_H_Msun_pc2=SIGMA_H_FERRIERE, source_abund=make_src(b14p["qC"], b14p["qN"]),
                              T_grid=np.geomspace(0.015, 5000.0, 480), n_z_quad=32)
    sg_a = solve_selfgen_profile(B0_uG=ap["B0_uG"], n0_cm3=0.02, z_gas_kpc=ap["z_gas_kpc"], vA_max_kms=ap["vA_max_kms"],
                                 l0_pc=10.0, xi_W=10**ap["log10_xi_W"], eps_CR=ap["eps_CR"],
                                 H_box_kpc=70.0, Nz=72, Nk=96, max_iter=120, tol=1e-6, R_d_kpc=10.0)
    r_a = solve_nuclei_on_1d_profile(xs, sg_a["z_kpc"], sg_a["R_GV"], sg_a["D_kpc2_Myr"], sg_a["vA_kpc_Myr"],
                                     Sigma_H_Msun_pc2=SIGMA_H_FERRIERE, source_abund=make_src(ap["qC"], ap["qN"]),
                                     T_grid=np.geomspace(0.015, 5000.0, 240), R_d_kpc=sg_a["R_d_kpc"])
    r_c = solve_giant_halo_2d(xs, D0_1e28=10**cp["log10_D0_1GV"], delta=cp["delta"], R_ref_GV=1.0, R_d_kpc=cp["R_d_kpc"],
                              R_break_GV=10**cp["log10_Rb_GV"], delta_hi=cp["delta_hi"], gas_template="mcmillan",
                              cgm_mode="maller_bullock", NR=38, Nz=38, T_grid=np.geomspace(0.015, 5000.0, 58),
                              gamma_inj=2.25, source_abund=make_src(cp["qC"], cp["qN"]))
    r_bc = solve_giant_halo_2d(xs, D0_1e28=10**bcp["log10_D0_1GV"], delta=bcp["delta"], R_ref_GV=1.0, R_d_kpc=bcp["R_d_kpc"],
                               H1_kpc=bcp["H1_kpc"], u2_kms=10**bcp["log10_u2_kms"], gas_template="mcmillan",
                               cgm_mode="maller_bullock", NR=38, Nz=38, T_grid=np.geomspace(0.015, 5000.0, 58),
                               gamma_inj=2.25, source_abund=make_src(bcp["qC"], bcp["qN"]))

    mlist = [
        ("S0_unbroken", "S0 unbroken", r_s0),
        ("S1_break", "S1 break", r_s1),
        ("A_selfgen", "A self-gen", r_a),
        ("B_eROSITA_H2_30", r"B ($H_2=30$, matched)", r_b30),
        ("B_eROSITA_H2_14", r"B ($H_2=14$, geom-lim)", r_b14),
        ("C_McM_CGM_br", "C giant CGM+br", r_c),
        ("BC_hybrid", "B+C hybrid", r_bc),
    ]
    pdict = {nm: model_observables(rr, ds) for nm, _, rr in mlist}

    fig, axes = plt.subplots(2, 2, figsize=(11.4, 8.0))
    panels = [
        ("AMS_BO",  "B/O (AMS-02, fitted)", axes[0, 0]),
        ("AMS_BeC", "Be/C (AMS-02, fitted)", axes[0, 1]),
        ("AMS_BC",  "B/C (derived check + DAMPE/CALET OOS)", axes[1, 0]),
        ("AMS_BeB", "Be/B (derived check, 5-yr AMS-02)", axes[1, 1]),
    ]
    for dk, ttl, ax in panels:
        d = ds[dk]
        ax.errorbar(d["E"], d["val"], yerr=d["err_tot"], fmt="o", ms=2.8, color="k", elinewidth=0.8, capsize=0, label="AMS-02 (CRDB v4.2)", zorder=5)
        for nm, lbl, _ in mlist:
            ls = "--" if nm == "S0_unbroken" else (":" if nm == "B_eROSITA_H2_14" else "-")
            ax.plot(d["E"], pdict[nm][dk], color=colors[nm], lw=1.5, ls=ls, label=lbl)
        if dk == "AMS_BC":
            for oos_k, mk, col in [("DAMPE_BC", "s", "#444444"), ("CALET_BC", "^", "#777777")]:
                dd = ds[oos_k]
                ax.errorbar(dd["E"] * 2.1, dd["val"], yerr=dd["err_tot"], fmt=mk, ms=2.8, color=col, alpha=0.65, label=oos_k.replace("_BC", " (OOS)"))
        ax.set_xscale("log")
        if dk != "AMS_BeB":
            ax.set_yscale("log")
        ax.set_xlabel("Rigidity $R$ [GV]")
        ax.set_ylabel(ttl.split(" ")[0])
        ax.set_title(ttl)
    axes[0, 0].legend(fontsize=7.0, loc="lower left", ncol=2)
    axes[1, 0].legend(fontsize=6.8, loc="lower left", ncol=2)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig2_model_fits.png"), dpi=160)
    plt.close(fig)

    # Load digitized PROVISIONAL AMS-02 Be ratios (PoS(ECRS2026)015, unfitted)
    prov_csv = os.path.join(DATA_DIR, "provisional_AMS02_ECRS2026_Be_ratios.csv")
    prov = np.loadtxt(prov_csv, delimiter=",", comments="#", skiprows=5)

    # --- Fig 3: 10Be/9Be predictions + published CRDB data + provisional AMS-02 overlay ---
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.4))
    Eg = cv["E_grid"]
    d10 = ds["ALL_10Be9Be"]
    ax = axes[0]
    ax.axvspan(0.2, 3.0, color="#cfe2f3", alpha=0.35, label="HELIX band (0.2–3 GeV/n)")
    ax.axvspan(0.4, 12.0, color="#fce5cd", alpha=0.35, label="AMS-02 band (0.4–12 GeV/n)")
    ax.errorbar(d10["E"], d10["val"], yerr=d10["err_tot"], fmt="o", ms=3.8, color="k", elinewidth=0.9, capsize=2, label="CRDB v4.2 pub. (17 pts, fitted)", zorder=5)
    ax.errorbar(prov[:, 0], prov[:, 1], yerr=prov[:, 2], fmt="D", ms=3.6, color="#0097a7", mfc="none", mew=1.2, elinewidth=0.9, capsize=1.5, label="AMS-02 prov. (PoS(ECRS2026)015, unfitted)", zorder=6)
    for nm, lbl, ls in [
        ("S1_break", "S1 break", "-"),
        ("A_selfgen", r"A self-gen ($R_d=10$)", "-"),
        ("B_eROSITA_H2_30", r"B ($H_2=30$, matched)", "-"),
        ("B_eROSITA_H2_14", r"B ($H_2=14$, geom-lim)", ":"),
        ("C_McM_CGM_br", "C giant CGM+br", "-"),
        ("BC_hybrid", "B+C hybrid", "-"),
    ]:
        ax.plot(Eg, cv[f"{nm}__10Be9Be_TOA"], color=colors[nm], lw=1.8, ls=ls, label=lbl)
    ax.set_xscale("log")
    ax.set_xlim(0.05, 60.0)
    ax.set_ylim(0.0, 0.72)
    ax.set_xlabel("Kinetic Energy per Nucleon $T$ [GeV/n]")
    ax.set_ylabel(r"$^{10}\mathrm{Be}/^9\mathrm{Be}$ ($\phi = 600$ MV)")
    ax.set_title(r"$^{10}\mathrm{Be}/^9\mathrm{Be}$ Predictions vs CRDB & Prov. AMS-02")
    ax.legend(fontsize=6.5, loc="upper left")

    ax2 = axes[1]
    ax2.axvspan(0.2, 3.0, color="#cfe2f3", alpha=0.35)
    ax2.axvspan(0.4, 12.0, color="#fce5cd", alpha=0.35)
    ref = cv["B_eROSITA_H2_30__10Be9Be_TOA"]
    for nm, lbl, ls in [
        ("S1_break", "S1 break", "-"),
        ("A_selfgen", r"A self-gen ($R_d=10$)", "-"),
        ("B_eROSITA_H2_30", r"B ($H_2=30$, matched)", "-"),
        ("B_eROSITA_H2_14", r"B ($H_2=14$, geom-lim)", ":"),
        ("C_McM_CGM_br", "C giant CGM+br", "-"),
        ("BC_hybrid", "B+C hybrid", "-"),
    ]:
        rr = cv[f"{nm}__10Be9Be_TOA"] / ref
        rr0 = np.interp(0.5, Eg, rr)
        ax2.plot(Eg, rr / rr0, color=colors[nm], lw=1.8, ls=ls, label=lbl)
    # Also overlay provisional AMS-02 normalized at 0.5 GeV/n
    prov_ref = np.interp(prov[:, 0], Eg, ref)
    prov_r = prov[:, 1] / prov_ref
    prov_r0 = np.interp(0.5, prov[:, 0], prov_r)
    ax2.errorbar(prov[:, 0], prov_r / prov_r0, yerr=(prov[:, 2] / prov_ref) / prov_r0,
                 fmt="D", ms=3.4, color="#0097a7", mfc="none", mew=1.1, elinewidth=0.8, alpha=0.85,
                 label="AMS-02 prov. (unfitted)", zorder=6)
    ax2.set_xscale("log")
    ax2.set_xlim(0.1, 60.0)
    ax2.set_xlabel("Kinetic Energy per Nucleon $T$ [GeV/n]")
    ax2.set_ylabel(r"Shape ratio relative to B ($H_2=30$, norm. at 0.5 GeV/n)")
    ax2.set_title(r"Normalization-Free $^{10}\mathrm{Be}/^9\mathrm{Be}$ Shape Diagnostic")
    ax2.legend(fontsize=6.6, loc="best")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig3_10be9be_forecast.png"), dpi=160)
    plt.close(fig)

    # --- Fig 4: Emergent self-generated D_zz(z,R) + 10Be/7Be diagnostic ---
    fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.2))
    ax = axes[0]
    for Rv, col in [(1.0, "#1f77b4"), (10.0, "#2ca02c"), (100.0, "#ff7f0e"), (300.0, "#d62728"), (1000.0, "#9467bd")]:
        j = int(np.argmin(np.abs(sg_a["R_GV"] - Rv)))
        ax.loglog(sg_a["z_kpc"][1:], sg_a["D_cms2"][1:, j], color=col, lw=1.8, label=f"R = {sg_a['R_GV'][j]:.0f} GV")
    ax.set_xlabel("Height above disk $z$ [kpc]")
    ax.set_ylabel(r"$D_{zz}(z, R)$ [cm$^2$ s$^{-1}$]")
    ax.set_title(r"Model (A) Converged $D_{zz}(z, R)$ ($R_d=10$, $H_{\rm box}=70$ kpc)")
    ax.legend(fontsize=7.8)

    ax2 = axes[1]
    ax2.errorbar(prov[:, 0], prov[:, 3], yerr=prov[:, 4], fmt="D", ms=3.4, color="#0097a7", mfc="none", mew=1.1, elinewidth=0.8,
                 label="AMS-02 prov. (PoS(ECRS2026)015, unfitted)", zorder=6)
    for nm, lbl, ls in [
        ("S1_break", "S1 break", "-"),
        ("A_selfgen", r"A self-gen ($R_d=10$)", "-"),
        ("B_eROSITA_H2_30", r"B ($H_2=30$, matched)", "-"),
        ("B_eROSITA_H2_14", r"B ($H_2=14$, geom-lim)", ":"),
        ("C_McM_CGM_br", "C giant CGM+br", "-"),
        ("BC_hybrid", "B+C hybrid", "-"),
    ]:
        ax2.plot(Eg, cv[f"{nm}__10Be7Be_TOA"], color=colors[nm], lw=1.8, ls=ls, label=lbl)
    ax2.set_xscale("log")
    ax2.set_xlim(0.1, 60.0)
    ax2.set_xlabel("Kinetic Energy per Nucleon $T$ [GeV/n]")
    ax2.set_ylabel(r"$^{10}\mathrm{Be}/^7\mathrm{Be}$ ($\phi=600$ MV)")
    ax2.set_title(r"$^{10}\mathrm{Be}/^7\mathrm{Be}$ Diagnostic vs Prov. AMS-02")
    ax2.legend(fontsize=6.6, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig4_selfgen_and_10be7be.png"), dpi=160)
    plt.close(fig)
    print("Generated fig1..fig4 in", OUT_DIR)


if __name__ == "__main__":
    main()

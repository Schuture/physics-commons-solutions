#!/usr/bin/env python3
"""
Generate 4 publication-quality diagnostic figures from results_summary.json
for PC-008167 ("Can photon-axion conversion brighten supernovae enough to
violate optical distance duality?").

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
      python3 make_figures.py
"""

import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from alp_propagation import (
    C_KM_S, E_lcdm, N_E_VOID_CM3, P_ag_cell_integral,
    comoving_distance_mpc, omega_p_ev,
)
from constraints_analysis import (
    load_desi_dr2, load_firas, load_pantheon_compressed, load_sn_pol_catalog,
)

HERE = os.path.dirname(os.path.abspath(__file__))
FIG_DIR = os.path.join(HERE, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    "font.size": 10,
    "axes.labelsize": 11,
    "axes.titlesize": 11,
    "legend.fontsize": 8.0,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "figure.dpi": 150,
    "savefig.bbox": "tight",
})


def fig1_parameter_space(res):
    sc = res["scan"]["curves"]
    ma = np.array(sc["ma_eV"])
    g_cons = np.array(sc["g_cons_limit"])
    g_str = np.array(sc["g_str_limit"])
    ma_f = np.array(sc["ma_firas_eV"])
    g_f = np.array(sc["g_firas_1nG_1Mpc_95"])
    g_f2 = np.array(sc["g_firas_1nG_1Mpc_95_2xsig"])
    g_f_nh = np.array(sc["g_firas_nohi_1nG_1Mpc_95"])
    g_f_47 = np.array(sc["g_firas_47pG_1Mpc_95"])

    fig, ax = plt.subplots(figsize=(8.6, 5.8))

    # Shaded exclusions
    ax.fill_between(ma, g_cons, 1e-8, color="#888888", alpha=0.22,
                    label="Conservative ICM-free bounds (CAST24, HB22, MWD22, SN1987A, SSC20)")
    ax.plot(ma, g_cons, color="#444444", lw=1.8)
    ax.fill_between(ma, g_str, g_cons, color="#4C72B0", alpha=0.20,
                    label="Cluster X-ray bounds (Chandra M87/NGC1275/H1821+643)")
    ax.plot(ma, g_str, color="#4C72B0", lw=1.5, ls="--")

    # FIRAS primordial B=1 nG, s=1 Mpc (exact LZ+smooth, with & without HI)
    ax.plot(ma_f, g_f, color="#C44E52", lw=2.0, ls="-",
            label="COBE/FIRAS 95% (prim. $B_0=1$ nG, LZ+HI)")
    ax.plot(ma_f, g_f2, color="#C44E52", lw=1.2, ls=":",
            label="COBE/FIRAS 95% ($2\\times$ inflated $\\sigma$)")
    ax.plot(ma_f, g_f_nh, color="#8C564B", lw=1.4, ls="--",
            label="COBE/FIRAS 95% (plasma only, no HI)")
    ax.plot(ma_f, g_f_47, color="#E377C2", lw=1.4, ls="-.",
            label="COBE/FIRAS 95% (prim. $B_0=47$ pG, LZ+HI)")

    # Required curves (exact non-linearized, evolving-density, optimized over physical s <= D_c(0.05))
    ax.plot(ma, sc["void_1nG_caseI_z005"], color="#D62728", lw=2.1,
            label="Req. Case I ($P_{a\\gamma}\\geq0.60$, $z=0.05$, void 1 nG, opt. $s$)")
    ax.plot(ma, sc["void_1nG_caseI_ceil_z005"], color="#D62728", lw=1.6, ls="--",
            label="Req. Case I ceil. ($P_{a\\gamma}\\geq0.40$, $r_0=1$, void 1 nG)")
    ax.plot(ma, sc["void_1nG_r7p42_z005"], color="#FF7F0E", lw=2.0, ls="-.",
            label="Req. Case II ($r_0=7.42$, $^{56}$Ni EM decay budget, void 1 nG)")
    ax.plot(ma, sc["void_1nG_r140_z005"], color="#2CA02C", lw=1.7, ls=":",
            label="Req. Case II ($r_0=140$, total C/O fusion ceiling, void 1 nG)")
    ax.plot(ma, sc["fil_50nG_caseI_z005"], color="#9467BD", lw=1.6, ls="--",
            label="Req. Case I (expanding filaments 50 nG, $n_{e,0}=10^{-5}$, $f=0.05$)")
    ax.plot(ma, sc["sheet_10nG_caseI_z005"], color="#17BECF", lw=1.6, ls="-.",
            label="Req. Case I (expanding sheets 10 nG, $n_{e,0}=3\\times10^{-8}$, $f=0.40$)")

    # Vertical markers
    wp_v = omega_p_ev(N_E_VOID_CM3)
    wp_v_005 = wp_v * (1.05**1.5)
    ax.axvspan(wp_v, wp_v_005, color="#FFD700", alpha=0.22, lw=0)
    ax.axvline(wp_v, color="#333333", lw=0.8, ls=":", alpha=0.6)
    ax.text(wp_v * 1.22, 1.5e-15, "$\\omega_p^{\\rm void}$ (0–0.05)", fontsize=8, rotation=90, va="bottom")
    ax.axvline(1e-11, color="#555555", lw=0.8, ls="--", alpha=0.6)
    ax.text(1.15e-11, 1.5e-15, "Host ISM res.", fontsize=8, rotation=90, va="bottom")
    ax.axvline(3.7e-6, color="#555555", lw=0.8, ls="--", alpha=0.6)
    ax.text(4.3e-6, 1.5e-15, "SN Ia ej. res.", fontsize=8, rotation=90, va="bottom")

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(1e-18, 1e-4)
    ax.set_ylim(1e-15, 1e-8)
    ax.set_xlabel(r"ALP mass $m_a$ [eV]")
    ax.set_ylabel(r"ALP–photon coupling $g_{a\gamma}$ [GeV$^{-1}$]")
    ax.set_title("PC-008167: Exact Evolving-Density Optimal-$s$ Coupling Map ($z=0.05$)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=2,
              frameon=True, framealpha=0.95, fontsize=7.6)
    ax.grid(True, which="both", ls=":", alpha=0.25)
    fig.savefig(os.path.join(FIG_DIR, "fig1_parameter_space_nogo.png"))
    plt.close(fig)


def fig2_eta_z_and_data(res):
    zHD, zHEL, mb, scov, _, _ = load_pantheon_compressed()
    dz, dval, dtyp, dcov, _ = load_desi_dr2()
    fit_ae = res["cosmo_fits"]["LCDM_alpha_eps"]["params"]
    om_ref, h0_ref, rd_ref, mb_ref = fit_ae[0], fit_ae[1], 147.09, -19.253

    zg = np.linspace(0.0, 2.5, 1000)
    invE = 1.0 / E_lcdm(zg, om=om_ref, o_r=0.0)
    Iz = np.zeros_like(zg)
    Iz[1:] = np.cumsum(0.5 * (invE[:-1] + invE[1:]) * np.diff(zg))

    # Pantheon+ residuals vs Planck-anchored LCDM (with SH0ES M_B)
    # Use H0 from BAO+Planck (68.66 in +alpha fit)
    om_b = res["cosmo_fits"]["LCDM_alpha"]["params"][0]
    h0_b = res["cosmo_fits"]["LCDM_alpha"]["params"][1]
    invEb = 1.0 / E_lcdm(zg, om=om_b, o_r=0.0)
    Izb = np.zeros_like(zg)
    Izb[1:] = np.cumsum(0.5 * (invEb[:-1] + invEb[1:]) * np.diff(zg))
    mu_lcdm = 25.0 + 5.0 * np.log10((C_KM_S / h0_b) * (1.0 + zHEL) * np.interp(zHD, zg, Izb))
    dmu_sn = mb - (mu_lcdm + mb_ref)
    sig_sn = np.sqrt(np.diag(scov))

    # Convert to effective eta_i = 10^(dmu/5)
    eta_sn = 10.0**(dmu_sn / 5.0)
    eta_se = eta_sn * (np.log(10.0) / 5.0) * sig_sn

    zplot = np.linspace(0.01, 2.25, 300)
    eta_ae = fit_ae[4] * (1.0 + zplot)**fit_ae[5]
    eta_const = np.full_like(zplot, 0.91)
    eta_lin = 1.0 / np.sqrt(1.0 + 0.20 * zplot / 0.5)
    eta_lz_drop = 1.0 / np.sqrt(1.0 + 0.20 * 1.02 / (1.0 + zplot))
    eta_lz_drop = np.where(zplot > 0.02, eta_lz_drop, 1.0)
    eta_fast = 1.0 / np.sqrt(1.0 + 0.20 / (1.0 + zplot)**2)

    # One real filament curve (extreme B=100 nG, f=0.1, m=0, r0=0.85)
    p_fil = np.array([P_ag_cell_integral(zz, 3.6e-12, 0.0, 2.5, B0_G=1e-7, s_Mpc=0.05,
                                         n_e0_cm3=1e-6, f_fill=0.1, n_steps=150) for zz in zplot])
    eta_fil = 1.0 / np.sqrt(1.0 + p_fil * (0.85 - 0.5))

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8.2, 6.4), sharex=True,
                                   gridspec_kw={"height_ratios": [2.2, 1.0]})
    ax1.errorbar(zHD, eta_sn, yerr=eta_se, fmt="o", ms=4, color="#222222", alpha=0.8,
                 label="Pantheon+ (30-bin GLS) vs. DESI DR2+Planck $r_d$+SH0ES $M_B$")
    ax1.axhline(1.0, color="#777777", lw=1.0, ls=":", label="Standard CDDR ($\\eta=1$)")
    ax1.plot(zplot, eta_ae, color="#1F77B4", lw=2.2,
             label=f"Power-law fit: $\\alpha={fit_ae[4]:.3f},\\,\\varepsilon={fit_ae[5]:.3f}$")
    ax1.plot(zplot, eta_const, color="#D62728", lw=1.5, ls="--", label="Target constant $\\eta=0.91$")
    ax1.plot(zplot, eta_lin, color="#2CA02C", lw=1.6, ls="-.", label="Weak-mixing rising ($\\Delta F/F \\propto z$)")
    ax1.plot(zplot, eta_lz_drop, color="#FF7F0E", lw=1.6, ls="-", label="IGM resonance rest-frame $B$ ($\\propto (1+z)^{-1}$)")
    ax1.plot(zplot, eta_fast, color="#8C564B", lw=1.4, ls=":", label="Fast-osc. / MW ($\\propto (1+z)^{-2}$)")
    ax1.plot(zplot, eta_fil, color="#9467BD", lw=1.6, ls="--", label="Extreme filament (100 nG, $r_0=0.85$)")
    ax1.set_ylim(0.75, 1.06)
    ax1.set_ylabel(r"Effective $\eta(z) = d_L / [(1+z)^2 d_A]$")
    ax1.set_title("Required Distance-Duality Violation vs. Frequency-Dependent ALP Profiles")
    ax1.legend(loc="lower left", ncol=2, frameon=True, framealpha=0.92, fontsize=7.6)
    ax1.grid(True, ls=":", alpha=0.3)

    # Bottom panel: flux ratio R(z) = eta^-2
    ax2.errorbar(zHD, eta_sn**(-2), yerr=2.0 * eta_sn**(-3) * eta_se,
                 fmt="o", ms=3.5, color="#222222", alpha=0.75)
    ax2.axhline(1.0, color="#777777", lw=1.0, ls=":")
    ax2.plot(zplot, eta_ae**(-2), color="#1F77B4", lw=2.0)
    ax2.plot(zplot, eta_const**(-2), color="#D62728", lw=1.5, ls="--")
    ax2.plot(zplot, eta_lin**(-2), color="#2CA02C", lw=1.6, ls="-.")
    ax2.plot(zplot, eta_lz_drop**(-2), color="#FF7F0E", lw=1.6, ls="-")
    ax2.set_xscale("log")
    ax2.set_xlim(0.01, 2.3)
    ax2.set_ylim(0.92, 1.55)
    ax2.set_xlabel("Redshift $z$")
    ax2.set_ylabel(r"Flux ratio $R(z) = \eta^{-2}$")
    ax2.grid(True, which="both", ls=":", alpha=0.3)
    fig.savefig(os.path.join(FIG_DIR, "fig2_eta_z_and_data.png"))
    plt.close(fig)


def fig3_diagnostics(res):
    firas = load_firas()
    l1 = res["loopholes"]["L1_IGM_MSW_resonance"][0]  # g=6.3e-13, B=1 nG
    l1_ssc = res["loopholes"]["L1_IGM_MSW_resonance"][1]  # g=3.6e-12, B=1 nG

    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.1))

    # (a) Chromaticity & NIR H0 for L1 IGM resonance vs Galbany+23
    ax = axes[0]
    bands = ["B\n(2.82 eV)", "V\n(2.25 eV)", "J\n(1.02 eV)", "H\n(0.75 eV)"]
    xb = np.arange(len(bands))
    dm_raw = [l1["dm_B"], l1["dm_V"], l1["dm_J"], l1["dm_H"]]
    dm_s_b = l1["dm_B"]
    ax.bar(xb - 0.18, dm_raw, width=0.34, color="#FF7F0E", alpha=0.85, label="L1 raw ($R_B=1.20$)")
    ax.bar(xb + 0.18, [l1["dm_SALT2_after_beta_c"], np.nan, np.nan, np.nan], width=0.34,
           color="#1F77B4", alpha=0.85, label="After SALT2 $\\beta\\Delta c$ ($\\beta=3.1$)")
    ax.axhline(-0.20, color="#D62728", ls="--", lw=1.2, label="Target $-0.20$ mag")
    ax.axhline(0.0, color="#444444", lw=0.8)
    ax.set_xticks(xb); ax.set_xticklabels(bands)
    ax.set_ylabel(r"Magnitude shift $\Delta m$ [mag]")
    ax.set_title("(a) L1 Chromaticity & SALT2 Cancellation")
    ax.set_ylim(-0.25, 0.03)
    ax.legend(fontsize=7.3, loc="lower right")
    ax.grid(True, axis="y", ls=":", alpha=0.3)

    # (b) COBE/FIRAS 43-channel residuals vs L1 resonant & primordial loss
    ax = axes[1]
    nu = firas["nu_cm"]
    frac_r = firas["res_kJy"] / firas["B_kJy"] * 1e5
    frac_s = firas["sig_kJy"] / firas["B_kJy"] * 1e5
    ax.errorbar(nu, frac_r, yerr=frac_s, fmt="o", ms=3, color="#222222", alpha=0.7,
                label="COBE/FIRAS Table 4")
    # Model curve for L1 g=3.6e-12 (single resonance at z*=0.02)
    z_star = 0.02
    from alp_propagation import delta_ag_ev, MPC_TO_EV_INV, C_KM_S, H0_FID
    ma_lz = l1_ssc["m_a_eV"]
    Hn_eV = ((C_KM_S / H0_FID) / (3.0 * float(E_lcdm(z_star)))) * MPC_TO_EV_INV
    for g, col, lbl in [(3.6e-12, "#D62728", "L1 $g=3.6\\times10^{-12}$, 1 nG"),
                        (6.3e-13, "#2CA02C", "L1 $g=6.3\\times10^{-13}$, 1 nG")]:
        dag = delta_ag_ev(g, 1e-9 * (1.0 + z_star)**2)
        om = firas["omega_eV"] * (1.0 + z_star)
        dD = ma_lz**2 / (2.0 * om * Hn_eV)
        pl = 0.5 * (1.0 - np.exp(-2.0 * np.pi * dag**2 / dD))
        dI = -pl * firas["B_kJy"]
        X = np.vstack([firas["dBdT"], firas["gal_kJy"]]).T / firas["sig_kJy"][:, None]
        th = np.linalg.lstsq(X, dI / firas["sig_kJy"], rcond=None)[0]
        dI_net = dI - (X * firas["sig_kJy"][:, None]) @ th
        ax.plot(nu, dI_net / firas["B_kJy"] * 1e5, color=col, lw=1.8, label=lbl)
    ax.set_xlabel(r"Frequency $\tilde{\nu}$ [cm$^{-1}$]")
    ax.set_ylabel(r"Net $\Delta I_\nu / B_\nu$ [$\times 10^{-5}$]")
    ax.set_title("(b) FIRAS Residuals (after $\\Delta T$, Gal.)")
    ax.set_ylim(-25, 20)
    ax.legend(fontsize=7.3, loc="lower left")
    ax.grid(True, ls=":", alpha=0.3)

    # (c) L2 super-coherent cancellation scatter vs observed Hubble residual RMS
    ax = axes[2]
    l2 = res["loopholes"]["L2_void_plasma_cancellation"]
    labels_l2 = ["$s=1211$ Mpc\n$6.3\\times10^{-13}$\n$r_0=0.85$",
                 "$s=212$ Mpc\n$3.6\\times10^{-12}$\n$r_0=0.85$",
                 "$s=212$ Mpc\n$3.6\\times10^{-12}$\n$r_0=7.42$",
                 "$s=10$ Mpc\n$3.6\\times10^{-12}$\n$r_0=0.85$"]
    x2 = np.arange(len(l2))
    s005 = [d["z005_dm_std"] for d in l2]
    s050 = [d["z050_dm_std"] for d in l2]
    ax.bar(x2 - 0.18, s005, width=0.34, color="#9467BD", label="$z=0.05$ sightline $\\sigma_{\\Delta m}$")
    ax.bar(x2 + 0.18, s050, width=0.34, color="#17BECF", label="$z=0.50$ sightline $\\sigma_{\\Delta m}$")
    ax.axhline(0.10, color="#D62728", ls="--", lw=1.2, label="Max allowed extra $\\sigma\\sim0.10$ mag")
    ax.set_xticks(x2); ax.set_xticklabels(labels_l2, fontsize=7.0)
    ax.set_ylim(0.0, 0.205)
    ax.set_ylabel(r"Sightline scatter $\sigma_{\Delta m}$ [mag]")
    ax.set_title("(c) L2 Void-Cancellation Scatter")
    ax.legend(fontsize=7.3, loc="upper left")
    ax.grid(True, axis="y", ls=":", alpha=0.3)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig3_color_firas_scatter.png"))
    plt.close(fig)


def fig4_convergence(res):
    cv = res["convergence"]
    fig, axes = plt.subplots(2, 2, figsize=(9.6, 6.8))

    # (a) N_mc convergence vs analytic
    ax = axes[0, 0]
    mc = cv["cell_N_mc"]
    nm = [r["N_mc"] for r in mc]
    pa = [r["P_ag"] for r in mc]
    se = [r["P_ag_se"] for r in mc]
    ax.errorbar(nm, pa, yerr=se, fmt="o-", color="#1F77B4", capsize=3, label="3x3 unitary MC")
    ax.axhline(mc[0]["P_analytic"], color="#D62728", ls="--", label="Exact discrete cell formula")
    ax.set_xscale("log")
    ax.set_xlabel("Monte Carlo realizations $N_{\\rm MC}$")
    ax.set_ylabel(r"$\langle P_{a\to\gamma}(z=0.5) \rangle$")
    ax.set_title("(a) 3-State Unitary MC Convergence")
    ax.legend(); ax.grid(True, which="both", ls=":", alpha=0.3)

    # (b) Kolmogorov modes convergence
    ax = axes[0, 1]
    km = cv["kolmogorov_N_modes"]
    nk = [r["N_modes"] for r in km]
    pk = [r["P_ag"] for r in km]
    sk = [r["P_ag_se"] for r in km]
    ax.errorbar(nk, pk, yerr=sk, fmt="s-", color="#2CA02C", capsize=3, label="Kolmogorov GRF ($N_{\\rm sub}=4$)")
    ax.set_xscale("log")
    ax.set_xlabel("Fourier modes $N_k$")
    ax.set_ylabel(r"$\langle P_{a\to\gamma}(z=0.2) \rangle$")
    ax.set_title("(b) Continuous Turbulent Field Convergence")
    ax.legend(); ax.grid(True, which="both", ls=":", alpha=0.3)

    # (c) Landau-Zener & Evolving-density ODE vs. analytic / transfer matrix
    ax = axes[1, 0]
    lz = cv["landau_zener_span"]
    hs = [r["half_span"] for r in lz]
    er = [r["abs_err"] for r in lz]
    ax.loglog(hs, er, "D-", color="#FF7F0E", label="$|P_{\\rm DOP853} - P_{\\rm LZ}|$ vs. span")
    ev = cv["evolving_N_sub_vs_DOP853"]
    ax.loglog([r["n_sub_total"] for r in ev], [r["abs_diff"] for r in ev], "o--", color="#1F77B4",
              label="$|P_{\\rm TM}(N_{\\rm sub}) - P_{\\rm DOP853}|$ (evolving $n_e$)")
    ax.set_xlabel("Half-span [$\\times w$] or sub-steps $N_{\\rm sub}$")
    ax.set_ylabel("Absolute error")
    ax.set_title("(c) ODE vs. Analytic LZ & Evolving TM")
    ax.legend(fontsize=7.5); ax.grid(True, which="both", ls=":", alpha=0.3)

    # (d) FIRAS z-grid convergence
    ax = axes[1, 1]
    fr = cv["firas_n_steps"]
    ns = [r["n_steps"] for r in fr]
    pf = [r["P_loss_300GHz_g1e13"] for r in fr]
    ref = pf[-1]
    rel = [max(abs(v - ref) / max(ref, 1e-30), 1e-12) for v in pf[:-1]]
    ax.loglog(ns[:-1], rel, "^-", color="#9467BD", label=f"Rel. diff vs. $n_z={ns[-1]}$")
    ax.set_xlabel("Redshift integration steps $n_z$")
    ax.set_ylabel("Relative error at 300 GHz ($g=10^{-13}$)")
    ax.set_title("(d) FIRAS LZ+Smooth Integral Convergence")
    ax.legend(); ax.grid(True, which="both", ls=":", alpha=0.3)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig4_convergence.png"))
    plt.close(fig)


def fig5_polarization_redshift(res):
    pol_cat = load_sn_pol_catalog()
    pm = res["polarization_redshift_matched"]
    b_ssc = pm["benchmarks"]["SSC_r0_0p88"]
    b_clu = pm["benchmarks"]["Cluster_r0_7p42"]
    lim95 = pm["stokes_95cl_limits_vs_zstar"]

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(15.4, 4.6))

    # (a) Observed B-band polarization vs redshift + void-resonance predictions (z* = 0.0247)
    chu_nonE = [x for x in pol_cat if x["sample"] == "Chu22_IPOL" and x["morph"] != "E"]
    chu_E = [x for x in pol_cat if x["sample"] == "Chu22_IPOL" and x["morph"] == "E"]
    cik = [x for x in pol_cat if x["sample"] == "Cikota19_SPEC"]

    ax1.errorbar([x["z"] for x in cik], [x["p_raw"] for x in cik],
                 yerr=[x["e_raw"] for x in cik], fmt="^", ms=4.0, color="#777777",
                 alpha=0.75, elinewidth=0.75, label="Cikota+19 archival specpol ($N=35$, med $z=0.010$)")
    ax1.errorbar([x["z"] for x in chu_nonE], [x["p_corr"] for x in chu_nonE],
                 yerr=[x["e_corr"] for x in chu_nonE], fmt="o", ms=4.0, color="#1F77B4",
                 alpha=0.80, elinewidth=0.75, label="Chu+22 IPOL $B$-band, non-E ($N=58$, ISP-corr)")
    ax1.errorbar([x["z"] for x in chu_E], [x["p_corr"] for x in chu_E],
                 yerr=[x["e_corr"] for x in chu_E], fmt="s", ms=4.8, color="#0B2D6B",
                 alpha=0.95, elinewidth=0.85, label="Chu+22 IPOL $B$-band, dust-poor E ($N=10$)")

    zc = np.array(b_ssc["plot_curve"]["z"])
    ax1.fill_between(zc, b_ssc["plot_curve"]["Pi_3D_p10_pct"], b_ssc["plot_curve"]["Pi_3D_p90_pct"],
                     color="#D62728", alpha=0.18)
    ax1.plot(zc, b_ssc["plot_curve"]["Pi_fix_pct"], color="#D62728", lw=1.9,
             label="Void res. $g=3.6\\times10^{-12},\\,r_0=0.88$ (fixed $B_\\perp$ & 10–90%)")
    ax1.fill_between(zc, b_clu["plot_curve"]["Pi_3D_p10_pct"], b_clu["plot_curve"]["Pi_3D_p90_pct"],
                     color="#FF7F0E", alpha=0.18)
    ax1.plot(zc, b_clu["plot_curve"]["Pi_fix_pct"], color="#FF7F0E", lw=1.9, ls="--",
             label="Void res. $g=6.3\\times10^{-13},\\,r_0=7.42$ ($^{56}$Ni; 10–90%)")
    ax1.axvline(0.0247, color="#444444", lw=0.9, ls=":", alpha=0.7)
    ax1.text(0.0238, 12.6, "$z_*=0.025$\ncrossing", fontsize=7.6, color="#333333", ha="right", va="center")
    ax1.set_xlim(0.002, 0.076)
    ax1.set_ylim(-0.4, 28.5)
    ax1.set_xlabel("Redshift $z$")
    ax1.set_ylabel(r"Broadband $B$-band linear polarization $p_B$ [%]")
    ax1.set_title("(a) Redshift-Matched $B$-Band Data ($m_a=4.87\\times10^{-15}$ eV)")
    ax1.legend(loc="upper left", fontsize=6.5, framealpha=0.94)
    ax1.grid(True, ls=":", alpha=0.3)

    # (b) Crossing-redshift scan z_* in [0.005, 0.065]
    sc = [r for r in pm["zstar_scan"] if r["N_post"] > 0]
    zs = [r["z_star"] for r in sc]
    med_ssc = [r["SSC_R1p20"]["Pi_fix_med_pct"] for r in sc]
    med_clu = [r["Cluster_56Ni_r0_7p42"]["Pi_fix_med_pct"] for r in sc]
    obs_raw = [r["obs_post_raw_max_pct"] for r in sc]
    obs_cor = [r["obs_post_corr_max_pct"] for r in sc]
    n_post = [r["N_post"] for r in sc]

    ax2.plot(zs, med_ssc, "o-", color="#D62728", lw=1.9, ms=4.2,
             label="Pred. median $\\Pi_B$ ($g=3.6\\times10^{-12},\\,R_B=1.20$)")
    ax2.plot(zs, med_clu, "s--", color="#FF7F0E", lw=1.9, ms=4.2,
             label="Pred. median $\\Pi_B$ ($g=6.3\\times10^{-13},\\,r_0=7.42$)")
    ax2.plot(zs, obs_raw, "^-", color="#444444", lw=1.35, ms=4.2,
             label="Max observed raw $p_B$ ($z > z_*+0.005$)")
    ax2.plot(zs, obs_cor, "v:", color="#1F77B4", lw=1.35, ms=4.2,
             label="Max observed ISP-corr $p_B$ ($z > z_*+0.005$)")
    ax2.axvspan(0.055, 0.070, color="#CCCCCC", alpha=0.32,
                label="$z_*>0.055$: $N_{\\rm post}\\leq 2$ (shape/colour close)")
    for zv, mv, np_v in zip(zs[::2], med_ssc[::2], n_post[::2]):
        if zv < 0.008:
            ax2.annotate(f"$N={np_v}$", (zv, mv), textcoords="offset points", xytext=(-3, -13),
                         ha="left", fontsize=6.7, color="#8B0000")
        elif abs(zv - 0.0247) < 0.002:
            ax2.annotate(f"$N={np_v}$", (zv, mv), textcoords="offset points", xytext=(6, 4),
                         ha="left", fontsize=6.7, color="#8B0000")
        else:
            ax2.annotate(f"$N={np_v}$", (zv, mv), textcoords="offset points", xytext=(0, 6),
                         ha="center", fontsize=6.7, color="#8B0000")
    ax2.set_xlim(0.003, 0.068)
    ax2.set_ylim(0.0, 26.8)
    ax2.set_xlabel(r"Void resonance crossing redshift $z_*$")
    ax2.set_ylabel(r"Post-crossing $B$-band polarization [%]")
    ax2.set_title(r"(b) Post-Crossing Scan ($z > z_*+0.005$)")
    ax2.legend(loc="upper right", fontsize=6.6, framealpha=0.94)
    ax2.grid(True, ls=":", alpha=0.3)

    # (c) Cutoff-free 103-SN 2D Stokes 95% C.L. upper bound on coherent brightening dR_95(z_*)
    z95 = [r["z_star"] for r in lim95]
    dR_prf = [r["dR95_corr_prof_pct"] for r in lim95]
    dR_raw = [r["dR95_raw_pct"] for r in lim95]

    ax3.axhspan(18.0, 22.0, color="#D62728", alpha=0.18, label="Target brightening ($+18$–$22\\%$)")
    ax3.axhline(20.0, color="#D62728", lw=1.4, ls="--")
    ax3.semilogy(z95, dR_prf, "o-", color="#0B2D6B", lw=2.0, ms=4.5,
                 label="95% C.L. cap $\\Delta R_{95}$ (103 SNe, ISP-corr, prof. dust)")
    ax3.semilogy(z95, dR_raw, "^--", color="#555555", lw=1.5, ms=4.2,
                 label="95% C.L. cap $\\Delta R_{95}$ (103 SNe, raw unsubtracted)")
    ax3.axvspan(0.055, 0.070, color="#CCCCCC", alpha=0.32, label="$z_*>0.055$ ($N_{\\rm post}\\leq 2$)")
    ax3.annotate("$0.25\\%$ at $z_*=0.025$\n($\\sim 80\\times$ below target)",
                 xy=(0.0247, 0.254), xytext=(0.011, 2.2),
                 arrowprops=dict(arrowstyle="->", color="#0B2D6B", lw=1.0),
                 fontsize=7.2, color="#0B2D6B", ha="left")
    ax3.set_xlim(0.003, 0.068)
    ax3.set_ylim(0.04, 40.0)
    ax3.set_xlabel(r"Void resonance crossing redshift $z_*$")
    ax3.set_ylabel(r"Max coherent $B$-band brightening $\Delta R_{95}$ [%]")
    ax3.set_title(r"(c) Cutoff-Free 103-SN 2D Stokes 95% C.L. Limit")
    ax3.legend(loc="lower right", fontsize=6.5, framealpha=0.94)
    ax3.grid(True, which="both", ls=":", alpha=0.3)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig5_polarization_redshift.png"))
    plt.close(fig)


def main():
    with open(os.path.join(HERE, "results_summary.json")) as f:
        res = json.load(f)
    fig1_parameter_space(res)
    fig2_eta_z_and_data(res)
    fig3_diagnostics(res)
    fig4_convergence(res)
    fig5_polarization_redshift(res)
    print("Generated 5 figures in", FIG_DIR)


if __name__ == "__main__":
    main()

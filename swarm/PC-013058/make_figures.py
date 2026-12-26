#!/usr/bin/env python3
"""Generate 4 publication-quality summary figures for PC-013058."""
import json
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
FIG_DIR = os.path.join(HERE, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "legend.fontsize": 8.5,
    "figure.dpi": 150,
    "savefig.bbox": "tight",
})


def main():
    r1 = json.load(open(os.path.join(HERE, "results.json")))
    r2 = json.load(open(os.path.join(HERE, "results_followup.json")))
    df = pd.read_csv(os.path.join(HERE, "data", "Pantheon+SH0ES.dat"), sep=r"\s+")

    cal = df[df["IS_CALIBRATOR"] == 1].copy()
    cal["PHYS_CID"] = cal["CID"].replace({"2005df_ANU": "2005df"})
    sib_mass = float(cal.loc[cal["CID"] == "2001el", "HOST_LOGMASS"].iloc[0])
    cal["HOST_LOGMASS_FIXED"] = np.where(cal["CID"] == "2021pit", sib_mass, cal["HOST_LOGMASS"].values)
    cal_u = cal.loc[cal.groupby("PHYS_CID")["mBERR"].idxmin()].reset_index(drop=True)
    hf_u = df[df["USED_IN_SH0ES_HF"] == 1].copy()
    hf_u = hf_u.loc[hf_u.groupby("CID")["mBERR"].idxmin()].reset_index(drop=True)

    # ------------------------------------------------------------------
    # Fig 1: Sample disparities (HOST_LOGMASS, c, x1)
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 3.8))
    # (a) Host mass
    ax = axes[0]
    bins_m = np.linspace(7.0, 12.0, 21)
    ax.hist(hf_u["HOST_LOGMASS"], bins=bins_m, density=True, alpha=0.45, color="tab:blue", label="SH0ES HF (N=238)")
    ax.hist(cal_u["HOST_LOGMASS_FIXED"], bins=bins_m, density=True, alpha=0.55, color="tab:orange", label="Calibrators (N=42)")
    ax.axvline(10.0, color="k", ls="--", lw=1.2, label=r"$\log M_\star = 10$")
    dm = r1["partB"]["disparities_uniq"]["HOST_LOGMASS_FIXED"]
    ax.set_title(rf"Host Mass (KS={dm['ks_stat']:.2f}, $p$={dm['ks_p']:.1e})")
    ax.set_xlabel(r"$\log_{10}(M_\star / M_\odot)$")
    ax.set_ylabel("Density")
    ax.legend(frameon=False)

    # (b) Color c
    ax = axes[1]
    bins_c = np.linspace(-0.20, 0.20, 21)
    ax.hist(hf_u["c"], bins=bins_c, density=True, alpha=0.45, color="tab:blue", label="SH0ES HF")
    ax.hist(cal_u["c"], bins=bins_c, density=True, alpha=0.55, color="tab:orange", label="Calibrators")
    ax.axvline(-0.15, color="k", ls=":", lw=1.1)
    ax.axvline(+0.15, color="k", ls=":", lw=1.1, label=r"$|c| = 0.15$")
    dc = r1["partB"]["disparities_uniq"]["c"]
    ax.set_title(rf"SALT2 Color $c$ (KS={dc['ks_stat']:.2f}, $p$={dc['ks_p']:.2f})")
    ax.set_xlabel(r"SALT2 $c$")
    ax.set_ylim(0, 8.2)
    ax.legend(frameon=False, loc="upper left", fontsize=8)

    # (c) Stretch x1
    ax = axes[2]
    bins_x = np.linspace(-2.8, 2.2, 21)
    ax.hist(hf_u["x1"], bins=bins_x, density=True, alpha=0.45, color="tab:blue", label="SH0ES HF")
    ax.hist(cal_u["x1"], bins=bins_x, density=True, alpha=0.55, color="tab:orange", label="Calibrators")
    ax.axvline(0.0, color="k", ls="--", lw=1.1, label=r"$x_1 = 0$")
    dx = r1["partB"]["disparities_uniq"]["x1"]
    ax.set_title(rf"SALT2 Stretch $x_1$ (KS={dx['ks_stat']:.2f}, $p$={dx['ks_p']:.2f})")
    ax.set_xlabel(r"SALT2 $x_1$")
    ax.legend(frameon=False)

    fig.suptitle("Pantheon+SH0ES Sample Disparities: Calibrators vs. Hubble Flow (Deduplicated Physical SNe)")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig1_sample_disparities.png"))
    plt.close(fig)

    # ------------------------------------------------------------------
    # Fig 2: Dust vs intrinsic origin of the host-mass step
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.3))
    ax = axes[0]
    labels_m = ["M1b: Dust-only\n" + r"($\Delta M_B \equiv 0$)", "M1a: Full\n(dust + int.)",
                "M1c: Int.-only\n" + r"($\Delta R_B \equiv 0$)", "M1d: Full\n" + r"($\sigma_R \equiv 0$)",
                "M0: Single pop.\n(no mass split)"]
    keys_m = ["dust_only", "full", "int_only", "no_sigR", "single"]
    daics = [r1["partC"]["host_mass_models"][k]["dAIC_vs_full"] for k in keys_m]
    colors_m = ["tab:green", "tab:blue", "tab:orange", "tab:red", "gray"]
    y_pos = np.arange(len(keys_m))
    ax.barh(y_pos, daics, color=colors_m, alpha=0.8)
    ax.axvline(0, color="k", lw=0.8)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels_m)
    ax.set_xscale("symlog", linthresh=10.0)
    ax.set_xticks([-2.5, 0, 10, 30, 200])
    ax.set_xticklabels(["-2.5", "0", "10", "30", "200"])
    ax.set_xlabel(r"$\Delta \mathrm{AIC}$ relative to M1a (full) [lower is better]")
    ax.set_title(r"Pantheon+ ($N=1309, z>0.023$): Model Selection")
    for yp, val in zip(y_pos, daics):
        ax.text(val + (1.2 if val >= 0 else -0.4), yp, f"{val:+.1f}", va="center",
                ha="left" if val >= 0 else "right", fontsize=8.5)
    ax.invert_yaxis()

    ax = axes[1]
    pa = r2["mcmc_post"]["M1a_4x24k"]
    pb = r2["mcmc_post"]["M1b_4x12k"]
    pc = r2["mcmc_post"]["M1c_4x12k"]
    ax.errorbar(pa["dRB_LM_minus_HM"]["mean"], pa["dMB_HM_minus_LM"]["mean"],
                xerr=pa["dRB_LM_minus_HM"]["std"], yerr=pa["dMB_HM_minus_LM"]["std"],
                fmt="o", ms=7, color="tab:blue", label="P+ M1a Full (4x24k MCMC)")
    ax.errorbar(pb["dRB_LM_minus_HM"]["mean"], 0.0,
                xerr=pb["dRB_LM_minus_HM"]["std"], fmt="s", ms=7, color="tab:green", label=r"P+ M1b Dust-only ($\Delta$AIC=-2.5)")
    ax.errorbar(0.0, pc["dMB_HM_minus_LM"]["mean"],
                yerr=pc["dMB_HM_minus_LM"]["std"], fmt="^", ms=7, color="tab:orange", label=r"P+ M1c Int.-only ($\Delta$AIC=+9.0)")
    # Low-z and |c|<0.15 MLEs
    for lbl, sk, mk, col in [("P+ low-z (0.023–0.15)", "lowz_0.023_0.15", "D", "tab:purple"),
                             (r"P+ $|c|<0.15$ trunc.", "c_lt_0.15_trunc", "v", "tab:brown")]:
        sp = r1["partC"]["sensitivity_fits"][sk]["params"]
        ax.plot(sp["dRB_LM_minus_HM"], sp["dMB_HM_minus_LM"], marker=mk, ms=7, color=col, ls="none", label=lbl)
    # ZTF DR2 BayeSN (arXiv:2605.06799, global mass: Delta E(R_V)=0.146+-0.139, step=-0.103+-0.018)
    ax.errorbar(0.146, -0.103, xerr=0.139, yerr=0.018, fmt="*", ms=10, color="crimson",
                label="ZTF DR2 BayeSN (Ginolin+26)")
    ax.axhline(0, color="k", ls=":", lw=0.9)
    ax.axvline(0, color="k", ls=":", lw=0.9)
    ax.set_xlabel(r"$\Delta R_B = \hat{R}_{B,\mathrm{LM}} - \hat{R}_{B,\mathrm{HM}}$ (or $\Delta\mathbb{E}[R_V]$)")
    ax.set_ylabel(r"$\Delta M_B = \hat{M}_{B,\mathrm{HM}} - \hat{M}_{B,\mathrm{LM}}$ [mag]")
    ax.set_title("Dust-Law vs. Intrinsic Step: Pantheon+ vs. ZTF DR2")
    ax.legend(frameon=False, fontsize=7.8, loc="lower right")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig2_host_mass_dust_vs_intrinsic.png"))
    plt.close(fig)

    # ------------------------------------------------------------------
    # Fig 3: M2 two-population stretch mixture profile vs f_o,cal
    # ------------------------------------------------------------------
    prof = r2["M2_r22_and_profile"]["profile_f_o_cal"]
    fos = np.array([x["f_o_cal"] for x in prof])
    ll_s = np.array([x["ll_cal_sharedX1"] for x in prof])
    ll_h = np.array([x["ll_cal_HF_X1"] for x in prof])
    h0_s = np.array([x["H0_hier_sharedX1"] for x in prof])
    h0_h = np.array([x["H0_hier_HF_X1"] for x in prof])
    h0_g = np.array([x["H0_gls"] for x in prof])

    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.1))
    ax = axes[0]
    ax.plot(fos, 2.0 * (ll_s - np.max(ll_s)), "o-", color="tab:blue", label=r"Shared $X_{1,\mathrm{cal}}$ (W&H25 style)")
    ax.plot(fos, 2.0 * (ll_h - np.max(ll_h)), "s--", color="tab:orange", label=r"HF $X_{1,o}, X_{1,y}$ priors")
    ax.axhline(-4.0, color="gray", ls=":", lw=1.0, label=r"$2\sigma$ ($\Delta 2\ln L = -4$)")
    ax.axvline(0.0, color="crimson", ls="-.", lw=1.0, alpha=0.7, label=r"W&H25 assumption ($f_{o,\mathrm{cal}} \equiv 0$)")
    ax.set_xlabel(r"Calibrator old-population fraction $f_{o,\mathrm{cal}}$")
    ax.set_ylabel(r"$\Delta (2 \ln \mathcal{L}_{\mathrm{cal}})$ from profile peak")
    ax.set_title("Calibrator Likelihood vs. Old-Population Fraction")
    ax.legend(frameon=False, fontsize=8)

    ax = axes[1]
    ax.plot(fos, h0_s, "o-", color="tab:blue", label=r"Hier. $H_0$ (shared $X_{1,\mathrm{cal}}$)")
    ax.plot(fos, h0_h, "s--", color="tab:orange", label=r"Hier. $H_0$ (HF $X_{1,o}, X_{1,y}$)")
    ax.plot(fos, h0_g, "^:", color="tab:green", label=r"Full-cov GLS $H_0$ (mixture weights)")
    ax.axhspan(73.53 - 1.05, 73.53 + 1.05, color="gray", alpha=0.18, label=r"Pantheon+SH0ES ($73.53 \pm 1.05$)")
    ax.axhspan(67.4 - 0.5, 67.4 + 0.5, color="crimson", alpha=0.15, label=r"Planck $\Lambda$CDM ($67.4 \pm 0.5$)")
    ax.set_xlabel(r"Calibrator old-population fraction $f_{o,\mathrm{cal}}$")
    ax.set_ylabel(r"$H_0\ [\mathrm{km\,s^{-1}\,Mpc^{-1}}]$")
    ax.set_title(r"Inferred $H_0$ vs. $f_{o,\mathrm{cal}}$ (Pantheon+ Two-Pop.)")
    ax.set_ylim(66.2, 76.0)
    ax.legend(frameon=False, fontsize=7.8, loc="lower right")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig3_stretch_mixture_fo_cal.png"))
    plt.close(fig)

    # ------------------------------------------------------------------
    # Fig 4: H0 forest plot + GH & bootstrap convergence
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.6), gridspec_kw={"width_ratios": [1.35, 1.0]})
    ax = axes[0]
    rows = [
        ("Planck 2018 ΛCDM", 67.4, 0.5, "crimson"),
        ("S2: Pantheon+SH0ES m_b_corr", r1["partA"]["baseline_gls"]["STAT+SYS"]["H0"], r1["partA"]["baseline_gls"]["STAT+SYS"]["H0_err"], "k"),
        ("S0: Raw Tripp (free α, β)", r1["partA"]["S0_raw_tripp_full_cov"]["H0"], r1["partA"]["S0_raw_tripp_full_cov"]["H0_err"], "gray"),
        ("S1: Raw Tripp + mass step", r1["partA"]["S1_raw_tripp_massstep_full_cov"]["H0"], r1["partA"]["S1_raw_tripp_massstep_full_cov"]["H0_err"], "gray"),
        ("M1a: Host-mass full (TotVar)", r2["total_variance_H0"]["M1a_full"]["H0_mean"], r2["total_variance_H0"]["M1a_full"]["H0_err_total"], "tab:blue"),
        ("M1b: Host-mass dust-only", r2["total_variance_H0"]["M1b_dust_only"]["H0_mean"], r2["total_variance_H0"]["M1b_dust_only"]["H0_err_total"], "tab:green"),
        ("M1c: Host-mass int.-only", r2["total_variance_H0"]["M1c_int_only"]["H0_mean"], r2["total_variance_H0"]["M1c_int_only"]["H0_err_total"], "tab:orange"),
        ("M1d: Host-mass σ_R=0", r1["partD"]["models_H0"]["no_sigR"]["gls_STAT_SYS"]["H0"], r1["partD"]["models_H0"]["no_sigR"]["gls_STAT_SYS"]["H0_err"], "tab:purple"),
        ("M1a + free CAL (R_B, τ_E)", r1["partD"]["M1a_plus_CAL_free_dust"]["gls"]["H0"], r1["partD"]["M1a_plus_CAL_free_dust"]["gls"]["H0_err"], "tab:cyan"),
        ("Joint Hier. XC (M_B marg.)", r2["joint_hier_MB_marg_crosscheck"]["M1a_ccut_cal"]["H0_mean"], r2["joint_hier_MB_marg_crosscheck"]["M1a_ccut_cal"]["H0_std"], "navy"),
        ("Common surveys (9 surveys)", r1["partB"]["common_survey_gls"]["H0"], r1["partB"]["common_survey_gls"]["H0_err"], "teal"),
        ("M2: Stretch mix f_o,cal=0", r1["partD"]["M2_stretch_H0_gls"]["Pplus_ModelA_fo0"]["H0"], r1["partD"]["M2_stretch_H0_gls"]["Pplus_ModelA_fo0"]["H0_err"], "tab:red"),
        ("M2: Stretch mix free f_o,cal", r1["partD"]["M2_stretch_H0_gls"]["Pplus_free_fo_cal"]["H0"], r1["partD"]["M2_stretch_H0_gls"]["Pplus_free_fo_cal"]["H0_err"], "tab:olive"),
    ]
    ys = np.arange(len(rows))
    for y, (lbl, m, e, col) in zip(ys, rows):
        ax.errorbar(m, y, xerr=e, fmt="o", ms=5.5, color=col, capsize=3)
    ax.axvline(r1["partA"]["baseline_gls"]["STAT+SYS"]["H0"], color="k", ls=":", lw=0.9, alpha=0.6)
    ax.set_yticks(ys)
    ax.set_yticklabels([r[0] for r in rows], fontsize=8.3)
    ax.set_xlabel(r"$H_0\ [\mathrm{km\,s^{-1}\,Mpc^{-1}}]$")
    ax.set_title(r"$H_0$ Across Standardization, Dust, and Population Models")
    ax.invert_yaxis()

    ax = axes[1]
    gh = r1["partC"]["gh_fixed_opt_convergence"]
    nqs = np.array([g["N_q"] for g in gh[:-1]])
    ll_ref = gh[-1]["ll_at_opt"]
    errs = np.array([max(abs(g["ll_at_opt"] - ll_ref), 1e-12) for g in gh[:-1]])
    ax.loglog(nqs, errs, "o-", color="tab:blue", label=r"$|\ln\mathcal{L}(N_q) - \ln\mathcal{L}(128)|$ at MLE")
    ax.set_xlabel(r"Gauss-Hermite order $N_q$")
    ax.set_ylabel(r"Quadrature error in $\ln \mathcal{L}$")
    ax.set_title("Numerical Convergence (M1a Full, N=1309)")
    ax.grid(True, which="both", alpha=0.3)
    # Inset text for MCMC & bootstrap convergence
    dm = r2["mcmc_diag"]["M1a_4x24k"]
    bc = r1["partD"]["host_bootstrap_convergence"]["M1a_full"]
    txt = (f"M1a MCMC (4×24k, $N_q$=64):\n"
           f"  max $\\hat{{R}}$ = {dm['max_split_rhat']:.4f}\n"
           f"  min ESS = {dm['min_ess']:.0f}\n"
           f"Host bootstrap $\\sigma(H_0)$:\n"
           f"  B=200: {bc[0]['H0_std']:.3f}\n"
           f"  B=1000: {bc[1]['H0_std']:.3f}\n"
           f"  B=5000: {bc[2]['H0_std']:.3f}")
    ax.text(0.05, 0.06, txt, transform=ax.transAxes, fontsize=8, va="bottom",
            bbox=dict(boxstyle="round", facecolor="whitesmoke", alpha=0.9))
    ax.legend(frameon=False, loc="upper right", fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig4_h0_decomposition_and_convergence.png"))
    plt.close(fig)
    print("Saved 4 figures to", FIG_DIR)


if __name__ == "__main__":
    main()

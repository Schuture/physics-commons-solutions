#!/usr/bin/env python3
"""Generate 4 publication-quality summary figures for the revised PC-013058 submission."""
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
    "axes.titlesize": 10.5,
    "axes.labelsize": 10,
    "legend.fontsize": 8.0,
    "figure.dpi": 150,
    "savefig.bbox": "tight",
})


def main():
    r1 = json.load(open(os.path.join(HERE, "results.json")))
    r2 = json.load(open(os.path.join(HERE, "results_followup.json")))
    rr = json.load(open(os.path.join(HERE, "results_revised.json")))
    rv = json.load(open(os.path.join(HERE, "results_verification.json")))
    df = pd.read_csv(os.path.join(HERE, "data", "Pantheon+SH0ES.dat"), sep=r"\s+")
    delta_mass = rr["meta"]["delta_mass_hoyt"]

    cal = df[df["IS_CALIBRATOR"] == 1].copy()
    cal["PHYS_CID"] = cal["CID"].replace({"2005df_ANU": "2005df"})
    sib_mass = float(cal.loc[cal["CID"] == "2001el", "HOST_LOGMASS"].iloc[0])
    cal["HOST_LOGMASS_HOYT"] = np.where(cal["CID"] == "2021pit", sib_mass, cal["HOST_LOGMASS"].values)
    cal["HOST_LOGMASS_CLEAN"] = cal["HOST_LOGMASS_HOYT"].values.copy()
    cal.loc[cal["CID"] == "2008fv_comb", "HOST_LOGMASS_CLEAN"] = 11.702
    cal.loc[cal["CID"] == "2021hpr", "HOST_LOGMASS_CLEAN"] = 11.702
    cal.loc[cal["CID"] == "2005df_ANU", "HOST_LOGMASS_CLEAN"] = 10.375
    cal_u = cal.loc[cal.groupby("PHYS_CID")["mBERR"].idxmin()].reset_index(drop=True)

    hf_u = df[df["USED_IN_SH0ES_HF"] == 1].copy()
    hf_u = hf_u.loc[hf_u.groupby("CID")["mBERR"].idxmin()].reset_index(drop=True)
    hf_u["HOST_LOGMASS_HOYT"] = hf_u["HOST_LOGMASS"].values + delta_mass

    # ------------------------------------------------------------------
    # Fig 1: Original vs Hoyt+26 corrected host masses + external scale check
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(13.6, 3.9))
    bins_m = np.linspace(7.0, 12.6, 23)

    ax = axes[0]
    ax.hist(hf_u["HOST_LOGMASS"], bins=bins_m, density=True, alpha=0.45, color="tab:blue", label="SH0ES HF orig (N=238)")
    ax.hist(cal_u["HOST_LOGMASS_HOYT"], bins=bins_m, density=True, alpha=0.55, color="tab:orange", label="Calibrators (N=42)")
    ax.axvline(10.0, color="k", ls="--", lw=1.1)
    dm0 = rr["mass_disparities"]["HOST_LOGMASS_ORIG"]
    ax.set_title(rf"Original P+ Masses ($\Delta$={dm0['gap_mean']:+.2f} dex)")
    ax.set_xlabel(r"$\log_{10}(M_\star / M_\odot)$")
    ax.set_ylabel("Density")
    ax.legend(frameon=False, loc="upper left")

    ax = axes[1]
    ax.hist(hf_u["HOST_LOGMASS_HOYT"], bins=bins_m, density=True, alpha=0.45, color="tab:blue", label="SH0ES HF +0.60 dex")
    ax.hist(cal_u["HOST_LOGMASS_HOYT"], bins=bins_m, density=True, alpha=0.55, color="tab:orange", label="Calibrators (Hoyt)")
    ax.axvline(10.0, color="k", ls="--", lw=1.1, label=r"$\log M_\star = 10$")
    dm1 = rr["mass_disparities"]["HOST_LOGMASS_HOYT"]
    ax.set_title(rf"Hoyt+26 Corrected ($\Delta$={dm1['gap_mean']:+.2f} dex, $p$={dm1['ks_p']:.2f})")
    ax.set_xlabel(r"$\log_{10}(M_\star / M_\odot)$")
    ax.legend(frameon=False, loc="upper left")

    ax = axes[2]
    aud = rr["calibrator_mass_scale_audit"]
    cats = ["z0MGS\n(Leroy+19)", "Neill+09\n(PEGASE.2)", "CSP-I\n(Uddin+20)"]
    cal_med = [aud["z0mgs_cal_unique_hosts_at_r22_dist"]["median"], aud["neill09"]["cal_clean"]["median"], aud["uddin20_csp1"]["cal_clean"]["median"]]
    cal_lo = [cal_med[0] - aud["z0mgs_cal_unique_hosts_at_r22_dist"]["iqr_25"],
              cal_med[1] - aud["neill09"]["cal_clean"]["iqr_25"],
              cal_med[2] - aud["uddin20_csp1"]["cal_clean"]["iqr_25"]]
    cal_hi = [aud["z0mgs_cal_unique_hosts_at_r22_dist"]["iqr_75"] - cal_med[0],
              aud["neill09"]["cal_clean"]["iqr_75"] - cal_med[1],
              aud["uddin20_csp1"]["cal_clean"]["iqr_75"] - cal_med[2]]
    lz_med = [aud["z0mgs_noncal_0.01_0.15"]["median"], aud["neill09"]["shoes_hf"]["median"], aud["uddin20_csp1"]["shoes_hf"]["median"]]
    lz_lo = [lz_med[0] - aud["z0mgs_noncal_0.01_0.15"]["iqr_25"],
             lz_med[1] - aud["neill09"]["shoes_hf"]["iqr_25"],
             lz_med[2] - aud["uddin20_csp1"]["shoes_hf"]["iqr_25"]]
    lz_hi = [aud["z0mgs_noncal_0.01_0.15"]["iqr_75"] - lz_med[0],
             aud["neill09"]["shoes_hf"]["iqr_75"] - lz_med[1],
             aud["uddin20_csp1"]["shoes_hf"]["iqr_75"] - lz_med[2]]
    x = np.arange(len(cats))
    ax.errorbar(x - 0.14, cal_med, yerr=[cal_lo, cal_hi], fmt="o", color="tab:orange", ms=7, capsize=4, label="P+ Calibrators (lines 1–45)")
    ax.errorbar(x + 0.14, lz_med, yerr=[lz_lo, lz_hi], fmt="s", color="tab:blue", ms=7, capsize=4, label="P+ Low-z / SH0ES HF")
    ax.axhline(0.0, color="k", ls=":", lw=0.9)
    ax.set_xticks(x)
    ax.set_xticklabels(cats)
    ax.set_ylabel(r"Median $\log M_\star^{\mathrm{P+}} - \log M_\star^{\mathrm{ext}}$ [dex] (IQR)")
    ax.set_title("Calibrator vs. Low-z Scale Audit")
    ax.set_ylim(-1.68, 1.08)
    imp = aud.get("implied_Pplus_cal_minus_Prospector", {})
    if imp:
        note = (
            "Implied P+ − Prospector (cal):\n"
            f"z0MGS (N=36): {imp['via_z0mgs_median']:+.2f} dex\n"
            f"Neill+09 (N=17): {imp['via_neill09_median']:+.2f} dex\n"
            f"Uddin+20 (N=5): {imp['via_uddin20_median']:+.2f} med / {imp['via_uddin20_mean']:+.2f} mean"
        )
        ax.text(0.97, 0.03, note, transform=ax.transAxes, fontsize=6.7, va="bottom", ha="right",
                bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="0.75", alpha=0.92))
    ax.legend(frameon=False, loc="upper right", fontsize=7.4)

    fig.suptitle("Pantheon+SH0ES Low-z Host-Mass Correction (Hoyt+26) and Calibrator Mass-Scale Audit")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig1_sample_disparities.png"))
    plt.close(fig)

    # ------------------------------------------------------------------
    # Fig 2: Dust vs intrinsic host-mass step (selection + Hoyt corrected)
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.3))
    ax = axes[0]
    labels_m = ["M1b: Dust-only\n" + r"($\Delta M_B \equiv 0$)", "M1a: Full\n(dust + int.)",
                "M1c: Int.-only\n" + r"($\Delta R_B \equiv 0$)", "M1d: Full\n" + r"($\sigma_R \equiv 0$)",
                "M0: Single pop.\n(no mass split)"]
    keys_m = ["dust_only", "full", "int_only", "no_sigR", "single"]
    daics = [rr["selcorr_hoyt_models_Nq64"][k]["dAIC_vs_full"] for k in keys_m]
    colors_m = ["tab:green", "tab:blue", "tab:orange", "tab:red", "gray"]
    y_pos = np.arange(len(keys_m))
    ax.barh(y_pos, daics, color=colors_m, alpha=0.82)
    ax.axvline(0, color="k", lw=0.8)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels_m)
    ax.set_xscale("symlog", linthresh=10.0)
    ax.set_xticks([0, 10, 30, 250])
    ax.set_xticklabels(["0", "10", "30", "250"])
    ax.set_xlabel(r"$\Delta \mathrm{AIC}$ relative to M1a (full) [lower is better]")
    ax.set_title(r"Selection+Hoyt-Corrected P+ ($N=1309$): Model Selection")
    for yp, val in zip(y_pos, daics):
        ax.text(val + (1.2 if val >= 0 else -0.2), yp, f"{val:+.1f}", va="center",
                ha="left" if val >= 0 else "right", fontsize=8.5)
    ax.invert_yaxis()

    ax = axes[1]
    post_key = "mcmc_post_sel_tuned" if "mcmc_post_sel_tuned" in rr else "mcmc_post_sel"
    ka = "M1a_4x36k" if "M1a_4x36k" in rr[post_key] else "M1a_4x24k"
    kb = "M1b_4x24k" if "M1b_4x24k" in rr[post_key] else "M1b_4x16k"
    kc = "M1c_4x24k" if "M1c_4x24k" in rr[post_key] else "M1c_4x16k"
    pa = rr[post_key][ka]; pb = rr[post_key][kb]; pc = rr[post_key][kc]
    pa_old = r2["mcmc_post"]["M1a_4x24k"]
    ax.errorbar(pa_old["dRB_LM_minus_HM"]["mean"], pa_old["dMB_HM_minus_LM"]["mean"],
                xerr=pa_old["dRB_LM_minus_HM"]["std"], yerr=pa_old["dMB_HM_minus_LM"]["std"],
                fmt="o", ms=6, mfc="none", color="gray", label="Orig. P+ M1a (uncorr. mass/sel)")
    ax.errorbar(pa["dRB_LM_minus_HM"]["mean"], pa["dMB_HM_minus_LM"]["mean"],
                xerr=pa["dRB_LM_minus_HM"]["std"], yerr=pa["dMB_HM_minus_LM"]["std"],
                fmt="o", ms=7.5, color="tab:blue", label="Revised M1a (Hoyt+sel MCMC)")
    ax.errorbar(pb["dRB_LM_minus_HM"]["mean"], 0.0,
                xerr=pb["dRB_LM_minus_HM"]["std"], fmt="s", ms=7, color="tab:green", label=r"Revised M1b Dust-only ($\Delta$AIC=-0.4)")
    ax.errorbar(0.0, pc["dMB_HM_minus_LM"]["mean"],
                yerr=pc["dMB_HM_minus_LM"]["std"], fmt="^", ms=7, color="tab:orange", label=r"Revised M1c Int.-only ($\Delta$AIC=+8.2)")
    ax.errorbar(0.146, -0.103, xerr=0.139, yerr=0.018, fmt="*", ms=10, color="crimson",
                label="ZTF DR2 BayeSN (Ginolin+26)")
    ax.axhline(0, color="k", ls=":", lw=0.9)
    ax.axvline(0, color="k", ls=":", lw=0.9)
    ax.set_xlabel(r"$\Delta R_B = \hat{R}_{B,\mathrm{LM}} - \hat{R}_{B,\mathrm{HM}}$ (or $\Delta\mathbb{E}[R_V]$)")
    ax.set_ylabel(r"$\Delta M_B = \hat{M}_{B,\mathrm{HM}} - \hat{M}_{B,\mathrm{LM}}$ [mag]")
    ax.set_title("Dust-Law vs. Intrinsic Step: Revised P+ vs. ZTF DR2")
    ax.legend(frameon=False, fontsize=7.6, loc="lower right")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig2_host_mass_dust_vs_intrinsic.png"))
    plt.close(fig)

    # ------------------------------------------------------------------
    # Fig 3: Exact H0 <-> Delta M_resid degeneracy & M2 f_o,cal profile
    # ------------------------------------------------------------------
    tv_key = "total_variance_H0_sel_tuned" if "total_variance_H0_sel_tuned" in rr else "total_variance_H0_sel"
    h0_h = rr[tv_key]["M1a_hoyt_cal"]["H0_mean"]
    e0_h = rr[tv_key]["M1a_hoyt_cal"]["H0_err_total"]
    h0_c = rr[tv_key]["M1a_clean_cal"]["H0_mean"]

    fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.2))
    ax = axes[0]
    dm_g = np.linspace(-0.08, 0.22, 200)
    h_curve = h0_h * 10.0 ** (-dm_g / 5.0)
    h_lo = (h0_h - e0_h) * 10.0 ** (-dm_g / 5.0)
    h_hi = (h0_h + e0_h) * 10.0 ** (-dm_g / 5.0)
    ax.fill_between(dm_g, h_lo, h_hi, color="tab:blue", alpha=0.22, label=r"M1a (Hoyt+sel) $\pm 1\sigma$")
    ax.plot(dm_g, h_curve, color="tab:blue", lw=2.0, label=r"$H_0(\Delta M_{\mathrm{resid}}) = H_0(0)\cdot 10^{-\Delta M/5}$")
    ax.plot(dm_g, h0_c * 10.0 ** (-dm_g / 5.0), "--", color="tab:green", lw=1.4, label="M1a (Clean cal +N3147/05df)")
    ax.axhspan(67.4 - 0.5, 67.4 + 0.5, color="crimson", alpha=0.16, label=r"Planck $\Lambda$CDM ($67.4 \pm 0.5$)")
    ax.axvline(0.0, color="k", ls=":", lw=1.0)
    dm_pl = rr["degeneracy_and_residual"]["dM_resid_needed_for_Planck"]["dM"]
    ax.axvline(dm_pl, color="crimson", ls="-.", lw=1.0, alpha=0.8, label=rf"$\Delta M$ for Planck: {dm_pl:+.3f} mag")
    ax.set_xlabel(r"Unmodeled residual offset $\Delta M_{\mathrm{resid}}$ [mag]")
    ax.set_ylabel(r"Inferred $H_0\ [\mathrm{km\,s^{-1}\,Mpc^{-1}}]$")
    ax.set_title(r"Exact $H_0$–$\Delta M_{\mathrm{resid}}$ Degeneracy ($\max|\Delta\ln\mathcal{L}| < 10^{-12}$)")
    ax.set_ylim(65.5, 76.5)
    ax.legend(frameon=False, fontsize=7.6, loc="upper right")

    prof = r2["M2_r22_and_profile"]["profile_f_o_cal"]
    fos = np.array([x["f_o_cal"] for x in prof])
    ll_s = np.array([x["ll_cal_sharedX1"] for x in prof])
    ll_h = np.array([x["ll_cal_HF_X1"] for x in prof])
    ax = axes[1]
    ax.plot(fos, 2.0 * (ll_s - np.max(ll_s)), "o-", color="tab:blue", label=r"Shared $X_{1,\mathrm{cal}}$ (W&H25 style)")
    ax.plot(fos, 2.0 * (ll_h - np.max(ll_h)), "s--", color="tab:orange", label=r"HF $X_{1,o}, X_{1,y}$ priors")
    ax.axhline(-4.0, color="gray", ls=":", lw=1.0, label=r"$2\sigma$ ($\Delta 2\ln L = -4$)")
    ax.axvline(0.0, color="crimson", ls="-.", lw=1.0, alpha=0.7, label=r"W&H25 $f_{o,\mathrm{cal}}\equiv 0$ (rejected)")
    ax.set_xlabel(r"Calibrator old-population fraction $f_{o,\mathrm{cal}}$")
    ax.set_ylabel(r"$\Delta (2 \ln \mathcal{L}_{\mathrm{cal}})$ from profile peak")
    ax.set_title(r"M2 Two-Pop. Stretch Mixture ($\Delta 2\ln L_{\mathrm{sel}} = 11.4$)")
    ax.legend(frameon=False, fontsize=7.8)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig3_stretch_mixture_fo_cal.png"))
    plt.close(fig)

    # ------------------------------------------------------------------
    # Fig 4: Selection- & mass-corrected H0 forest plot + breakdown
    # ------------------------------------------------------------------
    sa = rr["selection_audit_and_baselines"]
    tv = rr[tv_key]
    sc = rr["calibrator_shift_scan_S2_and_M1a"]
    s2_p036 = [r for r in sc["RAW_Pplus"] if abs(r["dcal_dex"] - 0.36) < 1e-3][0]
    ext_comp = rv["per_host_37_calibrator_audit"]["external_prospector_composite"]
    jhc = rr["degeneracy_and_residual"]["joint_hier_37host_MB_marg_dM0"]
    m2s = rr["M2_sel_summary"]

    fig, axes = plt.subplots(1, 2, figsize=(12.8, 5.9), gridspec_kw={"width_ratios": [1.45, 1.0]})
    ax = axes[0]
    rows = [
        ("Planck 2018 ΛCDM", 67.4, 0.5, "crimson"),
        ("S0_fixedT: Raw Tripp (no sel/mass)", sa["S0_fixedT_raw"]["H0"], sa["S0_fixedT_raw"]["H0_err"], "gray"),
        ("S0_sel: Tripp + δ_sel (baseline-cond.)", sa["S0_sel_exg"]["H0"], sa["S0_sel_exg"]["H0_err"], "dimgray"),
        ("S2_orig: P+SH0ES (biased low-z mass)", sa["S2_orig"]["H0"], sa["S2_orig"]["H0_err"], "silver"),
        ("S2_Hoyt: P+SH0ES (Hoyt+26 low-z mass)", sa["S2_hoyt"]["H0"], sa["S2_hoyt"]["H0_err"], "black"),
        ("S2_Hoyt (cal +0.36 dex, Uddin med.)", s2_p036["S2_Hoyt_H0"], s2_p036["S2_Hoyt_err"], "saddlebrown"),
        ("M1a (Hoyt+sel, TotVar, benchmark)", tv["M1a_hoyt_cal"]["H0_mean"], tv["M1a_hoyt_cal"]["H0_err_total"], "tab:blue"),
        ("M1a (Hoyt cal +0.36 dex, TotVar)", tv["M1a_hoyt_cal_p036"]["H0_mean"], tv["M1a_hoyt_cal_p036"]["H0_err_total"], "peru"),
        ("M1a (Clean cal +N3147/05df)", tv["M1a_clean_cal"]["H0_mean"], tv["M1a_clean_cal"]["H0_err_total"], "tab:cyan"),
        ("M1a (Clean cal +0.36 dex, TotVar)", tv["M1a_clean_cal_p036"]["H0_mean"], tv["M1a_clean_cal_p036"]["H0_err_total"], "darkgoldenrod"),
        ("M1a (Leroy+19 z0MGS cal masses)", tv["M1a_z0mgs_cal"]["H0_mean"], tv["M1a_z0mgs_cal"]["H0_err_total"], "dodgerblue"),
        ("M1a (z0MGS cal +0.19 dex -> Prosp.)", tv["M1a_z0mgs_cal_p019"]["H0_mean"], tv["M1a_z0mgs_cal_p019"]["H0_err_total"], "steelblue"),
        ("M1a (Ext. Prosp.-bridged composite)", ext_comp["M1a_sel_H0"], ext_comp["M1a_sel_err"], "darkorange"),
        ("M1b (Dust-only, Hoyt+sel)", tv["M1b_hoyt_cal"]["H0_mean"], tv["M1b_hoyt_cal"]["H0_err_total"], "tab:green"),
        ("M1c (Int.-only, Hoyt+sel)", tv["M1c_hoyt_cal"]["H0_mean"], tv["M1c_hoyt_cal"]["H0_err_total"], "tab:orange"),
        ("Joint Hier. XC (37 hosts, M_B marg.)", jhc["M1a_sel_hoyt_all42"]["H0_mean"], jhc["M1a_sel_hoyt_all42"]["H0_std"], "navy"),
        ("S2_Hoyt 9 common surveys", sa["S2_hoyt_9surveys"]["H0"], sa["S2_hoyt_9surveys"]["H0_err"], "teal"),
        ("M2_sel: Stretch mix f_o,cal=0", m2s["H0_gls_fo0"], m2s["H0_gls_fo0_err"], "tab:red"),
        ("M2_sel: Stretch mix free f_o,cal", m2s["H0_gls_free_fo"], m2s["H0_gls_free_fo_err"], "tab:olive"),
    ]
    ys = np.arange(len(rows))
    ax.axvspan(tv["M1a_hoyt_cal_m018"]["H0_mean"], tv["M1a_hoyt_cal_p036"]["H0_mean"],
               color="peru", alpha=0.12, label=r"Cal. zero-pt $[-0.18,+0.36]$ dex")
    for y, (lbl, m, e, col) in zip(ys, rows):
        ax.errorbar(m, y, xerr=e, fmt="o", ms=5.0, color=col, capsize=3)
    ax.axvline(sa["S2_hoyt"]["H0"], color="k", ls=":", lw=0.9, alpha=0.6)
    ax.set_yticks(ys)
    ax.set_yticklabels([r[0] for r in rows], fontsize=7.6)
    ax.set_xlabel(r"$H_0\ [\mathrm{km\,s^{-1}\,Mpc^{-1}}]$")
    ax.set_title(r"$H_0$ Across Selection, Corrected-Mass, Calibrator-Scale & Dust Models")
    ax.legend(frameon=False, fontsize=7.4, loc="lower left")
    ax.invert_yaxis()

    # Right panel: step-by-step H0 shift waterfall from S0_fixedT (73.869) -> M1a_sel + calibrator zero-point sensitivity
    ax = axes[1]
    d_sel = sa["S0_sel_exg"]["H0"] - sa["S0_fixedT_raw"]["H0"]
    d_int = -tv["M1a_hoyt_cal"]["dM_gls_int"]["mean"] * (sa["S0_sel_exg"]["H0"] * np.log(10.0) / 5.0)
    d_dust = -tv["M1a_hoyt_cal"]["dM_gls_dust"]["mean"] * (sa["S0_sel_exg"]["H0"] * np.log(10.0) / 5.0)
    d_clean = tv["M1a_clean_cal"]["H0_mean"] - tv["M1a_hoyt_cal"]["H0_mean"]
    d_p036 = tv["M1a_hoyt_cal_p036"]["H0_mean"] - tv["M1a_hoyt_cal"]["H0_mean"]
    d_9sv = rr["selcorr_M1a_subsets"]["9_common_surveys"]["H0"] - tv["M1a_hoyt_cal"]["H0_mean"]
    bars = [
        ("Selection δ_sel\n(baseline-conditional)", d_sel, "dimgray"),
        ("Host-mass intrinsic\n(M1a, Hoyt benchmark)", d_int, "tab:orange"),
        ("Host-mass dust\n(M1a, Hoyt benchmark)", d_dust, "tab:green"),
        ("Cal. NGC 3147/05df\ncatalog fixes", d_clean, "tab:cyan"),
        ("Cal. zero-point\n(+0.36 dex upward)", d_p036, "peru"),
        ("9 common surveys\nsubset (phot.)", d_9sv, "teal"),
    ]
    yb = np.arange(len(bars))
    ax.barh(yb, [b[1] for b in bars], color=[b[2] for b in bars], alpha=0.82)
    ax.axvline(0.0, color="k", lw=0.9)
    ax.set_yticks(yb)
    ax.set_yticklabels([b[0] for b in bars], fontsize=8.2)
    ax.set_xlabel(r"$\Delta H_0\ [\mathrm{km\,s^{-1}\,Mpc^{-1}}]$")
    ax.set_title("GLS Shift Budget & Calibrator-Scale Sensitivity")
    for y, (_, val, _) in zip(yb, bars):
        ax.text(val + (0.02 if val >= 0 else -0.02), y, f"{val:+.2f}", va="center",
                ha="left" if val >= 0 else "right", fontsize=8.2)
    ax.set_xlim(-0.82, 0.42)
    ax.invert_yaxis()

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig4_h0_decomposition_and_convergence.png"))
    plt.close(fig)
    print("Saved 4 revised figures to", FIG_DIR)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Generate publication-quality figures for PC-003861 from cleaned data and analysis tables.
"""
from __future__ import annotations

import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
SUB_DIR = os.path.abspath(os.path.join(SCRIPT_DIR, ".."))
DATA_DIR = os.path.join(SUB_DIR, "data")
TAB_DIR = os.path.join(SUB_DIR, "tables")
FIG_DIR = os.path.join(SUB_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

IL_SPLIT_FHWA = {
    "Alton, IL--MO",
    "Round Lake Beach--McHenry--Grayslake, IL--WI",
}

plt.rcParams.update({
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.0,
    "figure.dpi": 180,
    "axes.spines.top": False,
    "axes.spines.right": False,
})


def make_fig1(res: dict) -> None:
    koko = pd.read_csv(os.path.join(DATA_DIR, "bio_kolokotrones2010.csv"))
    ua22 = pd.read_csv(os.path.join(DATA_DIR, "fhwa_ua_2022.csv"))
    ua22 = ua22[~ua22["ua_name"].isin(IL_SPLIT_FHWA)].copy()
    gap = pd.read_csv(os.path.join(TAB_DIR, "delta_beta_matrix.csv"))

    fig, axes = plt.subplots(1, 3, figsize=(14.6, 4.4))

    # Panel A: Mammalian BMR vs Mass (Kolokotrones 2010)
    ax = axes[0]
    marsup = {"Diprotodontia", "Dasyuromorphia", "Didelphimorphia", "Peramelemorphia", "Paucituberculata", "Microbiotheria", "Monotremata"}
    is_m = koko["order"].isin(marsup)
    ax.scatter(koko.loc[~is_m, "mass_g"], koko.loc[~is_m, "bmr_W"], s=10, alpha=0.45, color="#1f77b4", label="Eutheria (n=527)")
    ax.scatter(koko.loc[is_m, "mass_g"], koko.loc[is_m, "bmr_W"], s=14, alpha=0.65, color="#ff7f0e", marker="^", label="Marsupialia/Monotremata (n=73)")
    xgrid = np.logspace(np.log10(koko["mass_g"].min()), np.log10(koko["mass_g"].max()), 200)
    b_pgls = [r for r in res["biology"]["main_datasets"] if r["dataset"] == "Kolokotrones_2010_expMass"][0]
    xm = np.median(koko["mass_g"])
    ym = np.exp(np.mean(np.log(koko["bmr_W"])) + b_pgls["ols_beta"] * (np.log(xm) - np.mean(np.log(koko["mass_g"]))))
    ax.plot(xgrid, ym * (xgrid / xm) ** b_pgls["pgls_lam_beta"], color="#d62728", lw=2.0,
            label=f"PGLS ($\\lambda$={b_pgls['pgls_lam_val']:.2f}): $\\beta_B$={b_pgls['pgls_lam_beta']:.3f}")
    ax.plot(xgrid, ym * (xgrid / xm) ** 0.75, color="black", ls="--", lw=1.1, label="WBE/Kleiber $3/4=0.750$")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("Body Mass $M$ (g)")
    ax.set_ylabel("Basal Metabolic Rate $B$ (W)")
    ax.set_title("(A) Mammalian BMR Scaling (n=600)")
    ax.legend(frameon=False, loc="upper left")

    # Panel B: US Urbanized Areas Road Lane-Miles vs Population (FHWA 2022, clean n=490)
    ax = axes[1]
    ax.scatter(ua22["pop"], ua22["lane_mi_state_class"], s=11, alpha=0.45, color="#2ca02c", label="Total Lane-Miles (State-Calib., n=490)")
    fwy = ua22[(ua22["mi_fwy"] > 0) & (ua22["fwy_lane_miles"] > 0)]
    ax.scatter(fwy["pop"], fwy["fwy_lane_miles"], s=9, alpha=0.35, color="#9467bd", marker="s", label=f"Direct Freeway Lane-Miles (HM-72, n={len(fwy)})")
    ngrid = np.logspace(np.log10(ua22["pop"].min()), np.log10(ua22["pop"].max()), 200)
    obs_map = {r["metric"]: r for r in res["urban"]["fhwa2022_observables"]}
    nm = np.median(ua22["pop"])
    lm_m = np.exp(np.mean(np.log(ua22["lane_mi_state_class"])) + obs_map["UA22_LaneMiles_StateClass"]["ols_beta"] * (np.log(nm) - np.mean(np.log(ua22["pop"]))))
    ax.plot(ngrid, lm_m * (ngrid / nm) ** obs_map["UA22_LaneMiles_StateClass"]["ols_beta"], color="#1b7837", lw=2.0,
            label=f"Lane OLS: $\\beta_U$={obs_map['UA22_LaneMiles_StateClass']['ols_beta']:.3f}")
    ax.plot(ngrid, lm_m * (ngrid / nm) ** obs_map["UA22_LaneMiles_StateClass"]["leitao_ln_free_beta"], color="#e6550d", lw=1.8, ls="-.",
            label=f"Leitão MLE: $\\beta_U$={obs_map['UA22_LaneMiles_StateClass']['leitao_ln_free_beta']:.3f}")
    ax.plot(ngrid, lm_m * (ngrid / nm) ** 0.75, color="black", ls=":", lw=1.2, label="Bio $3/4$ ref.")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("Urbanized Area Population $N$")
    ax.set_ylabel("Total Road Lane Length (lane-miles)")
    ax.set_title("(B) US Urban Road Lane Scaling (FHWA 2022, n=490)")
    ax.legend(frameon=False, loc="upper left")

    # Panel C: Forest Plot of Delta_beta = beta_U - beta_B
    ax = axes[2]
    sub_g = gap[gap["bio_spec"] == "Koko2010_PGLS_lam (primary)"].copy()
    labels_clean = {
        "US_UA22_Clean490_Lane_StateClass (primary)": "US UA Lane (OLS, n=490)",
        "US_UA22_Clean490_Lane_LeitaoMLE": "US UA Lane (Leitão MLE)",
        "US_UA22_Clean490_CenterlineMiles": "US UA Centerline",
        "US_UA22_Clean490_Lane_UpperWiden": "US UA Lane (Upper Widen)",
        "US_UA22_Clean490_FreewayLane_Direct": "US UA Freeway Lane (Direct)",
        "US_MSA22_AggUAs_vs_UApop_Lane": "US MSA Agg (vs UA pop)",
        "US_MSA22_AggUAs_vs_MSApop_Lane": "US MSA Agg (vs MSA pop)",
        "US_MSA22_PrincipalUA_vs_MSApop_Lane": "US MSA Principal UA",
        "US_CSA22_Hybrid_vs_CSApop_Lane": "US CSA Megaregion",
        "UK_UrbanLA70_EstLaneKm": "UK Urban LAs (≥70% urb.)",
    }
    sub_g = sub_g[sub_g["urb_spec"].isin(labels_clean.keys())].copy()
    sub_g["lbl"] = sub_g["urb_spec"].map(labels_clean)
    y_pos = np.arange(len(sub_g))
    ax.errorbar(sub_g["delta_beta"], y_pos, xerr=1.96 * sub_g["se_delta_beta"], fmt="o", color="#1f77b4", capsize=3, ms=5)
    ax.axvline(0.0, color="gray", lw=0.9, ls="-")
    ax.axvline(1.0 / 12.0, color="#2ca02c", lw=1.3, ls="--", label="$+1/12$ ($5/6-3/4$)")
    ax.axvline(-1.0 / 12.0, color="#d62728", lw=1.3, ls=":", label="$-1/12$ (Banavar $2/3-3/4$)")
    ax.set_yticks(y_pos)
    ax.set_yticklabels(sub_g["lbl"], fontsize=7.9)
    ax.invert_yaxis()
    ax.set_xlabel("$\\Delta\\beta = \\beta_U - \\beta_B$ (vs Koko PGLS $\\lambda$)")
    ax.set_title("(C) Gap $\\Delta\\beta$ Across Delineations (95% CI)")
    ax.legend(frameon=False, loc="upper left", fontsize=7.3)

    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "fig1_empirical_scaling_and_gap.png"), bbox_inches="tight")
    plt.close(fig)


def make_fig2(res: dict) -> None:
    delin = pd.read_csv(os.path.join(TAB_DIR, "urban_boundary_delineations.csv"))
    obs_map = {r["metric"]: r for r in res["urban"]["fhwa2022_observables"]}
    tti_map = {r["metric"]: r for r in res["mechanisms"]["tti_congestion"] if r["panel"] == "TTI_2024_clean"}
    pipe_map = {r["network"]: r for r in res["mechanisms"]["assad_pipes"]}
    bio_k = [r for r in res["biology"]["main_datasets"] if r["dataset"] == "Kolokotrones_2010_expMass"][0]

    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.5))

    # Panel A: Observable Homology & Flux-Capacity Sign Inversion
    ax = axes[0]
    cats = ["Spatial\nExtent", "Delivered\nFlux / Work", "Network\nCapacity / Len", "Load Ratio\n($F/V$ or $Q/L$)"]
    bio_vals = [1.000, bio_k["pgls_lam_beta"], 1.000, bio_k["pgls_lam_beta"] - 1.000]
    bio_errs = [0.02, bio_k["pgls_lam_se"], 0.02, bio_k["pgls_lam_se"]]
    road_vals = [
        obs_map["UA22_Net_Land_Area_sqmi"]["ols_beta"],
        obs_map["UA22_Total_DVMT_ServiceWork"]["ols_beta"],
        obs_map["UA22_LaneMiles_StateClass"]["ols_beta"],
        obs_map["UA22_Load_DVMT_per_LaneMi"]["ols_beta"],
    ]
    road_errs = [
        obs_map["UA22_Net_Land_Area_sqmi"]["ols_se_hc3"],
        obs_map["UA22_Total_DVMT_ServiceWork"]["ols_se_hc3"],
        obs_map["UA22_LaneMiles_StateClass"]["ols_se_hc3"],
        obs_map["UA22_Load_DVMT_per_LaneMi"]["ols_se_hc3"],
    ]
    pipe_vals = [
        np.nan,
        pipe_map["SNIS18_Water_VolConsumed_Flux_vs_Served"]["ols_beta"],
        pipe_map["SNIS18_Water_Len_vs_ServedPop"]["ols_beta"],
        pipe_map["SNIS18_Water_FluxPerKmPipe_vs_Served"]["ols_beta"],
    ]
    pipe_errs = [
        0.0,
        pipe_map["SNIS18_Water_VolConsumed_Flux_vs_Served"]["ols_se_hc3"],
        pipe_map["SNIS18_Water_Len_vs_ServedPop"]["ols_se_hc3"],
        pipe_map["SNIS18_Water_FluxPerKmPipe_vs_Served"]["ols_se_hc3"],
    ]
    x = np.arange(len(cats))
    w = 0.26
    ax.bar(x - w, bio_vals, w, yerr=1.96 * np.array(bio_errs), color="#d62728", alpha=0.85, capsize=2, label="Mammalian Vascular")
    ax.bar(x, road_vals, w, yerr=1.96 * np.array(road_errs), color="#1f77b4", alpha=0.85, capsize=2, label="US Urban Roads (FHWA, n=490)")
    valid_p = ~np.isnan(pipe_vals)
    ax.bar(x[valid_p] + w, np.array(pipe_vals)[valid_p], w, yerr=1.96 * np.array(pipe_errs)[valid_p], color="#2ca02c", alpha=0.85, capsize=2, label="Brazil Water Pipes (SNIS)")
    ax.axhline(0.0, color="black", lw=0.8)
    ax.axhline(1.0, color="gray", lw=0.8, ls="--")
    ax.set_xticks(x)
    ax.set_xticklabels(cats, fontsize=8.3)
    ax.set_ylabel("Scaling Exponent $\\beta$")
    ax.set_title("(A) Homologous Observables: Flux-Capacity Inversion")
    ax.legend(frameon=False, loc="upper right", fontsize=7.3)
    ax.set_ylim(-0.38, 1.22)

    # Panel B: Falsification of Bettencourt Space-Filling Identity & Accidental Cancellation
    ax = axes[1]
    sub_d = delin[~delin["delineation"].str.contains("CountyArea|Raw492")].copy()
    ax.errorbar(sub_d["alpha_area_ols"], sub_d["beta_centerline_ols"],
                xerr=1.96 * sub_d["se_area_hc3"], yerr=1.96 * sub_d["se_centerline_hc3"],
                fmt="o", color="#1f77b4", ms=6, capsize=3, label="Observed US Delineations")
    a_line = np.linspace(0.62, 1.00, 100)
    ax.plot(a_line, 0.5 * (1.0 + a_line), "k--", lw=1.6, label="Bettencourt $(1+\\alpha_A)/2$")
    u0 = res["mechanisms"]["unified_model_tests"]
    ax.plot(a_line, u0["UA22_mv_gamma_A"] * a_line + u0["UA22_mv_gamma_N"], color="#e6550d", lw=1.8,
            label=f"Empirical ${u0['UA22_mv_gamma_A']:.3f}\\alpha_A+{u0['UA22_mv_gamma_N']:.3f}$")
    ax.scatter([2.0 / 3.0], [5.0 / 6.0], marker="*", s=160, color="#d62728", zorder=5, label="Bettencourt point $(2/3, 5/6)$")
    ax.set_xlabel("Urbanized Land Area Exponent $\\alpha_A$")
    ax.set_ylabel("Road Centerline Exponent $\\beta_L$")
    ax.set_title("(B) Space-Filling Test & Accidental Cancellation")
    ax.legend(frameon=False, loc="upper left", fontsize=7.5)

    # Panel C: Congestion Consequence in Matched FHWA22 + TTI24 (explicit n=490/492 vs n=101 labels!)
    ax = axes[2]
    m_names = [
        "Lane-Miles\n(n=490)", "Total DVMT\n(n=490)", "Total CO$_2$\n(n=101)",
        "Excess Fuel\n(n=492)", "Excess CO$_2$\n(n=101)", "Annual Delay\n(n=492)",
    ]
    m_vals = [
        obs_map["UA22_LaneMiles_StateClass"]["ols_beta"],
        obs_map["UA22_Total_DVMT_ServiceWork"]["ols_beta"],
        tti_map["Total_Travel_CO2"]["ols_beta"],
        tti_map["Excess_Fuel_Congestion"]["ols_beta"],
        tti_map["Excess_CO2_Congestion"]["ols_beta"],
        tti_map["Annual_Congestion_Delay_hrs"]["ols_beta"],
    ]
    m_errs = [
        obs_map["UA22_LaneMiles_StateClass"]["ols_se_hc3"],
        obs_map["UA22_Total_DVMT_ServiceWork"]["ols_se_hc3"],
        tti_map["Total_Travel_CO2"]["ols_se_hc3"],
        tti_map["Excess_Fuel_Congestion"]["ols_se_hc3"],
        tti_map["Excess_CO2_Congestion"]["ols_se_hc3"],
        tti_map["Annual_Congestion_Delay_hrs"]["ols_se_hc3"],
    ]
    cols = ["#2ca02c", "#1f77b4", "#17becf", "#ff7f0e", "#e6550d", "#d62728"]
    xpos = np.arange(len(m_names))
    ax.bar(xpos, m_vals, yerr=1.96 * np.array(m_errs), color=cols, alpha=0.88, capsize=3)
    ax.axhline(1.0, color="black", ls="--", lw=1.0)
    ax.axhline(0.7254, color="#d62728", ls=":", lw=1.0, label="Mammalian $\\beta_B=0.725$")
    ax.set_xticks(xpos)
    ax.set_xticklabels(m_names, fontsize=7.5)
    ax.set_ylabel("Scaling Exponent $\\beta$")
    ax.set_title("(C) Urban Capacity Lag Drives Superlinear Congestion")
    ax.set_ylim(0.55, 1.32)
    ax.legend(frameon=False, loc="upper left", fontsize=7.5)

    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "fig2_mechanistic_falsification.png"), bbox_inches="tight")
    plt.close(fig)


def make_fig3(res: dict) -> None:
    mc = pd.read_csv(os.path.join(TAB_DIR, "bio_mass_cutoffs.csv"))
    pc = pd.read_csv(os.path.join(TAB_DIR, "urban_pop_cutoffs.csv"))
    obs = pd.read_csv(os.path.join(TAB_DIR, "urban_fhwa2022_observables.csv"))
    obs_map = {r["metric"]: r for r in res["urban"]["fhwa2022_observables"]}

    fig, axes = plt.subplots(1, 3, figsize=(14.6, 4.3))

    # Panel A: Phylogenetic Curvature Collapse in Mammals
    ax = axes[0]
    mc_lo = mc[mc["mass_window"].isin(["All (no cutoff)", "M >= 10 g", "M >= 100 g", "M >= 1,000 g (1 kg)", "M >= 5,000 g (5 kg)", "M >= 10,000 g (10 kg)"])].copy()
    x = np.arange(len(mc_lo))
    ax.errorbar(x - 0.08, mc_lo["ols_beta"], yerr=1.96 * mc_lo["ols_se_hc3"], fmt="s-", color="#ff7f0e", capsize=3, label="Naive OLS (apparent steepening)")
    ax.errorbar(x + 0.08, mc_lo["pgls_lam_beta"], yerr=1.96 * mc_lo["pgls_lam_se"], fmt="o-", color="#1f77b4", capsize=3, label="PGLS ($\\lambda$ MLE, phylogeny-adjusted)")
    ax.axhline(0.75, color="black", ls="--", lw=1.0, label="3/4 Kleiber")
    ax.axhline(obs_map["UA22_LaneMiles_StateClass"]["leitao_ln_free_beta"], color="#2ca02c", ls=":", lw=1.2,
               label=f"US UA Lane (Leitão={obs_map['UA22_LaneMiles_StateClass']['leitao_ln_free_beta']:.3f})")
    ax.set_xticks(x)
    ax.set_xticklabels(["All", "≥10g", "≥100g", "≥1kg", "≥5kg", "≥10kg"], fontsize=8.0)
    ax.set_ylabel("Mammalian $\\beta_B$ (95% CI)")
    ax.set_title("(A) Phylogenetic Control Collapses High-Mass Curvature")
    ax.legend(frameon=False, loc="upper left", fontsize=7.4)

    # Panel B: Urban Population-Cutoff Sweep (UA22 clean & MSA22)
    ax = axes[1]
    pc_ua = pc[pc["delineation"] == "UA22_clean"]
    pc_msa = pc[pc["delineation"] == "MSA22_MSApop"]
    ax.errorbar(pc_ua["N_min"], pc_ua["beta_lane"], yerr=1.96 * pc_ua["se_lane"], fmt="o-", color="#1f77b4", capsize=3, label="US UA Lane (OLS, clean)")
    ax.plot(pc_ua["N_min"], pc_ua["beta_lane_leitao"], "s--", color="#e6550d", label="US UA Lane (Leitão MLE)")
    ax.plot(pc_ua["N_min"], pc_ua["alpha_A"], "^:", color="#9467bd", label="US UA Land Area $\\alpha_A$")
    ax.errorbar(pc_msa["N_min"], pc_msa["beta_lane"], yerr=1.96 * pc_msa["se_lane"], fmt="d-", color="#2ca02c", capsize=3, label="US MSA Lane (vs MSA pop)")
    ax.axhline(5.0 / 6.0, color="black", ls="--", lw=0.9, label="$5/6=0.833$")
    ax.set_xscale("log")
    ax.set_xlabel("Minimum Population Cutoff $N_{\\min}$")
    ax.set_ylabel("Urban Scaling Exponent")
    ax.set_title("(B) Urban Population-Cutoff & Boundary Sensitivity")
    ax.legend(frameon=False, loc="lower left", fontsize=7.2)

    # Panel C: 7-Tier US Road Hierarchy
    ax = axes[2]
    tiers = [
        ("UA22_Tier_Miles_local", "Local\n(72% mi)"),
        ("UA22_Tier_Miles_maj_coll", "Maj. Coll.\n(10% mi)"),
        ("UA22_Tier_Miles_minor_art", "Min. Art.\n(9% mi)"),
        ("UA22_Tier_Miles_opa", "Princ. Art.\n(5% mi)"),
        ("UA22_Freeway_Centerline_Miles", "Freeway\nCenterline"),
        ("UA22_Freeway_LaneMiles_Direct", "Freeway\nLane-Mi"),
        ("UA22_Freeway_DVMT_ServiceWork", "Freeway\nDVMT"),
    ]
    obs_m = obs.set_index("metric")
    vals = [obs_m.loc[k, "ols_beta"] for k, _ in tiers]
    errs = [obs_m.loc[k, "ols_se_hc3"] for k, _ in tiers]
    lvals = [obs_m.loc[k, "leitao_ln_free_beta"] for k, _ in tiers]
    x = np.arange(len(tiers))
    ax.errorbar(x - 0.1, vals, yerr=1.96 * np.array(errs), fmt="o", color="#1f77b4", capsize=3, label="OLS (HC3 95% CI)")
    ax.scatter(x + 0.1, lvals, marker="s", color="#e6550d", s=28, label="Leitão Free-$\\delta$ MLE")
    ax.axhline(0.7254, color="#d62728", ls=":", lw=1.1, label="Mammalian $\\beta_B=0.725$")
    ax.axhline(1.0, color="gray", ls="--", lw=0.9)
    ax.set_xticks(x)
    ax.set_xticklabels([lbl for _, lbl in tiers], fontsize=7.4)
    ax.set_ylabel("Scaling Exponent $\\beta$")
    ax.set_title("(C) Decoupling of Coverage Grid vs Trunk Freeways")
    ax.legend(frameon=False, loc="upper left", fontsize=7.4)

    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "fig3_robustness_and_hierarchy.png"), bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    with open(os.path.join(SUB_DIR, "results_summary.json")) as f:
        res = json.load(f)
    make_fig1(res)
    make_fig2(res)
    make_fig3(res)
    print("Generated all 3 updated figures in submission/PC-003861/figures/.")

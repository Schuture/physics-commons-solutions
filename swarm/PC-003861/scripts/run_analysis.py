#!/usr/bin/env python3
"""
Complete empirical + theoretical analysis pipeline for PC-003861:
"Transport-network explanations for differences between metabolic and urban infrastructure scaling"

Audit-hardened version incorporating all independent verification refinements:
  - Excludes two documented Illinois-split FHWA/TTI border reporting artifacts
    (Alton, IL--MO; Round Lake Beach--McHenry--Grayslake, IL--WI) in primary UA analysis
    (n=490), while preserving raw n=492 as an explicit sensitivity benchmark.
  - Excludes the PanTHERIA 1,000x transcription outlier (Acrobates_pygmaeus, 83.4 W for 14 g)
    in primary PanTHERIA analysis (n=572), while preserving raw n=573 as sensitivity.
  - Uses exact 1-to-1 FHWA22 x TTI24 matching (490/490 clean UAs, 0 duplicates).
  - Treats commuter counts (TTI Auto_Commuters; Census ACS auto and all-mode commuters)
    and DVMT per commuter explicitly as proxies for delivered vehicle-trip flux and mean
    trip distance, makes the centralized spanning-tree trip-flux bound and routing
    inference conditional on commuter-to-total-trip proportionality, and quantifies the
    exact TTI vs. ACS proxy sensitivity on the same 490 UAs (DVMT per commuter: +0.0643
    TTI vs. -0.0055 ACS auto against FHWA population) without claiming a measured routing
    exponent.
  - Limits Test B's DVMT/L_lane result strictly to daily traffic load per lane and TTI
    Travel Time Index strictly to relative peak congestion (dropping the mixed-population
    DVMT-per-auto-commuter divided by all-mode commute time ratio).
  - Reproduces earlier US road/area benchmarks (Bettencourt 2013 Fig. 1A; Louf &
    Barthelemy 2014 Table 1, including L / sqrt(A) ~ N^{0.42} vs naive 2D grid N^{0.50}),
    decomposes built-up area vs population elasticities ln L = c + gamma_A ln A + gamma_N ln N
    with joint HC3 Wald chi^2(2) tests vs (0.5, 0.5), checks Bettencourt (2013) Table 1
    directly comparable centerline/lane relations without conflating built-up and
    circumscribing area, and computes country-clustered CR1 SEs for IBNET.
"""
from __future__ import annotations

import json
import math
import os
import re
import sys
import unicodedata
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from scipy import linalg, stats

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
SUB_DIR = os.path.abspath(os.path.join(SCRIPT_DIR, ".."))
DATA_DIR = os.path.join(SUB_DIR, "data")
TAB_DIR = os.path.join(SUB_DIR, "tables")
os.makedirs(TAB_DIR, exist_ok=True)

sys.path.insert(0, SCRIPT_DIR)
import stats_engine as se

# Documented Illinois DOT border-split reporting artifacts in FHWA HM-71/72 & TTI UMR:
# Illinois folded its portions into St. Louis and Chicago across 2015-2022, leaving tiny
# residual non-IL tails (Alton: 4 mi / 1 sq mi for 83,890 pop; Round Lake Beach: 306 mi for 290,373 pop).
IL_SPLIT_FHWA = {
    "Alton, IL--MO",
    "Round Lake Beach--McHenry--Grayslake, IL--WI",
}
IL_SPLIT_TTI = {
    "Alton IL-MO",
    "Round Lake Bch-McHenry-Grayslake IL-WI",
}


def _strip_accents_norm(s: str) -> str:
    s = unicodedata.normalize("NFKD", str(s)).encode("ascii", "ignore").decode("ascii")
    return re.sub(r"[^a-z0-9]+", " ", s.lower()).strip()


def match_fhwa_tti_exact(ua_df: pd.DataFrame, tti_df: pd.DataFrame) -> pd.DataFrame:
    """
    Strictly 1-to-1 exact match between FHWA Urbanized Areas and TTI Urban Areas
    with explicit verified alias handling for hyphenation/abbreviations/typos.
    Asserts zero duplicate matches on both sides.
    """
    ua = ua_df.copy()
    tti = tti_df.copy()

    def ua_k(name: str) -> Tuple[str, str]:
        city = name.rsplit(",", 1)[0].split("--")[0].strip()
        st = name.rsplit(",", 1)[1].strip()[:2]
        return (_strip_accents_norm(city), st)

    def tti_k(name: str, st: str) -> Tuple[str, str]:
        city = re.sub(r"\s+[A-Z]{2}(?:-[A-Z]{2})*$", "", str(name).strip())
        city = city.split("-")[0].strip()
        return (_strip_accents_norm(city), str(st).strip()[:2])

    # Explicit 1-to-1 verified canonical aliases for the 15 hyphenated/abbreviated/accented UAs
    explicit_aliases = {
        ("louisville jefferson county", "KY"): ("louisville", "KY"),
        ("nashville davidson", "TN"): ("nashville", "TN"),
        ("urban honolulu", "HI"): ("honolulu", "HI"),
        ("winston salem", "NC"): ("winston", "NC"),
        ("augusta richmond county", "GA"): ("augusta", "GA"),
        ("boise city", "ID"): ("boise", "ID"),
        ("round lake beach", "IL"): ("round lake bch", "WI"),
        ("lexington fayette", "KY"): ("lexington", "KY"),
        ("athens clarke county", "GA"): ("athens", "GA"),
        ("homosassa springs", "FL"): ("homosassa spr", "FL"),
        ("el paso de robles paso robles", "CA"): ("el paso de robles", "CA"),
        ("east stroudsburg", "PA"): ("east stoudsburg", "PA"),
    }

    ua["mkey"] = ua["ua_name"].map(lambda s: explicit_aliases.get(ua_k(s), ua_k(s)))
    tti["mkey"] = [tti_k(n, s) for n, s in zip(tti["urban_area"], tti["state"])]

    assert ua["mkey"].nunique() == len(ua), "Duplicate mkey in FHWA UA table!"
    assert tti["mkey"].nunique() == len(tti), "Duplicate mkey in TTI table!"

    m = ua.merge(tti, on="mkey", how="inner", suffixes=("_fhwa", "_tti"))
    assert len(m) == m["ua_name"].nunique() == m["urban_area"].nunique(), "FHWA-TTI merge is not strictly 1-to-1!"
    # Sanity check population ratios (no cross-city mismatches like SF->SD!)
    pr = m["pop_fhwa"] / m["pop_tti"]
    assert float(pr.min()) > 0.45 and float(pr.max()) < 2.2, f"Population mismatch in FHWA-TTI join: [{pr.min():.2f}, {pr.max():.2f}]"
    return m


# =============================================================================
# PART 1: MAMMALIAN METABOLIC SCALING (beta_B)
# =============================================================================

def analyze_biology() -> Tuple[Dict, Dict[str, np.ndarray]]:
    print("\n================ PART 1: MAMMALIAN METABOLIC SCALING ================")
    out: Dict = {}
    boot_draws: Dict[str, np.ndarray] = {}

    koko = pd.read_csv(os.path.join(DATA_DIR, "bio_kolokotrones2010.csv"))
    wm = pd.read_csv(os.path.join(DATA_DIR, "bio_white_mamm.csv"))
    pan_raw = pd.read_csv(os.path.join(DATA_DIR, "bio_pantheria_bmr.csv"))
    # Exclude PanTHERIA 1,000x typo: Acrobates_pygmaeus (14,938 mL O2/hr = 83.4 W for 14 g; Koko=0.0833 W, AnAge=0.084 W)
    pan_clean = pan_raw[pan_raw["species"] != "Acrobates_pygmaeus"].copy()
    an = pd.read_csv(os.path.join(DATA_DIR, "bio_anage_bmr.csv"))
    vert = pd.read_csv(os.path.join(DATA_DIR, "bio_white_vertebrates.csv"))

    koko_root = se.parse_newick(open(os.path.join(DATA_DIR, "kolokotronesTree.tre")).read())
    full_root = se.parse_newick(open(os.path.join(DATA_DIR, "fullnewmammal.tre")).read())

    def run_bio_dataset(
        name: str,
        df: pd.DataFrame,
        mass_col: str,
        bmr_col: str,
        tree_root=None,
        inv_temp_col: Optional[str] = None,
        store_boot_key: Optional[str] = None,
    ) -> Dict:
        sub = df.dropna(subset=[mass_col, bmr_col]).copy()
        sub = sub[(sub[mass_col] > 0) & (sub[bmr_col] > 0)].drop_duplicates(subset=["species"]).copy()
        x = sub[mass_col].to_numpy(dtype=float)
        y = sub[bmr_col].to_numpy(dtype=float)
        ols_res = se.fit_power_law_ols_and_curvature(x, y)
        leit = se.leitao_mle_suite(x, y)

        rec = {
            "dataset": name,
            "n": int(len(sub)),
            "mass_col": mass_col,
            "mass_min_g": float(x.min()),
            "mass_max_g": float(x.max()),
            "mass_median_g": float(np.median(x)),
            "mass_decades": ols_res["x_decades"],
            "ols_beta": ols_res["beta"],
            "ols_se": ols_res["se_ols"],
            "ols_se_hc3": ols_res["se_hc3"],
            "ols_r2": ols_res["r2"],
            "ols_quad_b2": ols_res["quad_b2"],
            "ols_quad_p": ols_res["quad_p_ftest"],
            "ols_delta_bic_quad": ols_res["delta_bic_quad_minus_lin"],
            "ols_local_p10": ols_res["local_beta_p10"],
            "ols_local_p50": ols_res["local_beta_p50"],
            "ols_local_p90": ols_res["local_beta_p90"],
            "leitao_ln_free_beta": leit["LN_free_d"]["beta"],
            "leitao_ln_free_se": leit["LN_free_d"]["se_beta"],
            "leitao_ln_free_delta": leit["LN_free_d"]["delta"],
            "leitao_delta_bic_free_vs_fixed": leit["LN_free_d"]["bic"] - leit["LN_fixed_d2"]["bic"],
        }

        if store_boot_key:
            boot_draws[f"{store_boot_key}_ols"] = se.bootstrap_ols_slope(x, y, B=10000, seed=101)

        if tree_root is not None:
            taxa, C = se.tree_to_vcv(tree_root, sub["species"].tolist())
            sub_t = sub.set_index("species").loc[taxa].reset_index()
            lx = np.log(sub_t[mass_col].to_numpy(dtype=float))
            ly = np.log(sub_t[bmr_col].to_numpy(dtype=float))
            X_lin = np.column_stack([np.ones(len(lx)), lx])
            z = lx - lx.mean()
            X_quad = np.column_stack([np.ones(len(lx)), z, z ** 2])

            p_ols = se.pgls_fit(X_lin, ly, C, model="ols")
            p_bm = se.pgls_fit(X_lin, ly, C, model="bm")
            p_lam = se.pgls_fit(X_lin, ly, C, model="lambda")
            p_ou = se.pgls_fit(X_lin, ly, C, model="ou")
            p_lam_quad = se.pgls_fit(X_quad, ly, C, model="lambda")
            p_lam_reml = se.pgls_fit(X_lin, ly, C, model="lambda", reml=True)

            t_b2_p = float(p_lam_quad["beta"][2] / p_lam_quad["se"][2])
            p_b2_p = float(2.0 * stats.t.sf(abs(t_b2_p), df=len(lx) - 3))
            q10, q50, q90 = np.percentile(lx, [10, 50, 90])

            rec.update({
                "n_phylo": int(len(taxa)),
                "phylo_ols_beta": float(p_ols["beta"][1]),
                "pgls_bm_beta": float(p_bm["beta"][1]),
                "pgls_bm_se": float(p_bm["se"][1]),
                "pgls_bm_bic": float(p_bm["bic"]),
                "pgls_lam_beta": float(p_lam["beta"][1]),
                "pgls_lam_se": float(p_lam["se"][1]),
                "pgls_lam_val": float(p_lam["phylo_param"]),
                "pgls_lam_bic": float(p_lam["bic"]),
                "pgls_lam_reml_beta": float(p_lam_reml["beta"][1]),
                "pgls_lam_reml_val": float(p_lam_reml["phylo_param"]),
                "pgls_ou_beta": float(p_ou["beta"][1]),
                "pgls_ou_se": float(p_ou["se"][1]),
                "pgls_ou_alpha": float(p_ou["phylo_param"]),
                "pgls_ou_bic": float(p_ou["bic"]),
                "pgls_delta_bic_ols_minus_lam": float(p_ols["bic"] - p_lam["bic"]),
                "pgls_quad_b1": float(p_lam_quad["beta"][1]),
                "pgls_quad_b2": float(p_lam_quad["beta"][2]),
                "pgls_quad_se_b2": float(p_lam_quad["se"][2]),
                "pgls_quad_p_b2": p_b2_p,
                "pgls_delta_bic_quad_minus_lin": float(p_lam_quad["bic"] - p_lam["bic"]),
                "pgls_local_p10": float(p_lam_quad["beta"][1] + 2.0 * p_lam_quad["beta"][2] * (q10 - lx.mean())),
                "pgls_local_p50": float(p_lam_quad["beta"][1] + 2.0 * p_lam_quad["beta"][2] * (q50 - lx.mean())),
                "pgls_local_p90": float(p_lam_quad["beta"][1] + 2.0 * p_lam_quad["beta"][2] * (q90 - lx.mean())),
            })
            if store_boot_key:
                boot_draws[f"{store_boot_key}_pgls_lam"] = se.bootstrap_pgls_slope(
                    X_lin, ly, C, float(p_lam["phylo_param"]), B=10000, seed=202
                )
                if store_boot_key == "koko":
                    reest = se.bootstrap_pgls_reest_lambda(X_lin, ly, C, B=1000, seed=777)
                    boot_draws["koko_pgls_reest_lam"] = reest["beta_draws"]
                    rec["pgls_reest_boot_beta_mean"] = reest["beta_mean"]
                    rec["pgls_reest_boot_beta_sd"] = reest["beta_sd"]
                    rec["pgls_reest_boot_ci95_lo"] = reest["beta_ci95_lo"]
                    rec["pgls_reest_boot_ci95_hi"] = reest["beta_ci95_hi"]
                    rec["pgls_reest_boot_lam_sd"] = reest["lam_sd"]
                    rec["pgls_reest_boot_lam_ci95_lo"] = reest["lam_ci95_lo"]
                    rec["pgls_reest_boot_lam_ci95_hi"] = reest["lam_ci95_hi"]

            if inv_temp_col is not None and inv_temp_col in sub_t.columns:
                st_t = sub_t.dropna(subset=[inv_temp_col]).copy()
                if len(st_t) >= 30:
                    taxa_t, C_t = se.tree_to_vcv(tree_root, st_t["species"].tolist())
                    st_t = st_t.set_index("species").loc[taxa_t].reset_index()
                    lxt = np.log(st_t[mass_col].to_numpy(dtype=float))
                    lyt = np.log(st_t[bmr_col].to_numpy(dtype=float))
                    inv_kT = -st_t[inv_temp_col].to_numpy(dtype=float) / 8.617333e-5
                    Xt = np.column_stack([np.ones(len(lxt)), lxt, inv_kT])
                    ols_t = se.ols_hc3(Xt, lyt)
                    pgls_t = se.pgls_fit(Xt, lyt, C_t, model="lambda")
                    zt = lxt - lxt.mean()
                    Xt_q = np.column_stack([np.ones(len(lxt)), zt, zt ** 2, inv_kT])
                    pgls_tq = se.pgls_fit(Xt_q, lyt, C_t, model="lambda")
                    rec.update({
                        "n_temp": int(len(taxa_t)),
                        "temp_ols_beta": float(ols_t["beta"][1]),
                        "temp_ols_se_hc3": float(ols_t["se_hc3"][1]),
                        "temp_ols_Ea_eV": float(ols_t["beta"][2]),
                        "temp_pgls_lam_beta": float(pgls_t["beta"][1]),
                        "temp_pgls_lam_se": float(pgls_t["se"][1]),
                        "temp_pgls_lam_val": float(pgls_t["phylo_param"]),
                        "temp_pgls_Ea_eV": float(pgls_t["beta"][2]),
                        "temp_pgls_quad_b2": float(pgls_tq["beta"][2]),
                        "temp_pgls_quad_se_b2": float(pgls_tq["se"][2]),
                    })
                    if store_boot_key:
                        boot_draws[f"{store_boot_key}_pgls_temp"] = se.bootstrap_pgls_slope(
                            Xt, lyt, C_t, float(pgls_t["phylo_param"]), B=10000, seed=303
                        )
        return rec

    wm["inv_temp_K"] = 1.0 / (wm["temp"] + 273.15)
    an["inv_temp_K"] = 1.0 / an["temp_K"]

    bio_rows = [
        run_bio_dataset("Kolokotrones_2010_expMass", koko, "mass_g", "bmr_W", koko_root, "inv_temp_K", "koko"),
        run_bio_dataset("White_Mamm_rawMR", wm, "mass", "MR", full_root, "inv_temp_K", "white"),
        run_bio_dataset("White_Mamm_Q10SMR", wm, "mass", "q10smr", full_root, None, None),
        run_bio_dataset("PanTHERIA_expMass_clean572", pan_clean, "bmr_mass_g", "bmr_W", full_root, None, "pan_exp"),
        run_bio_dataset("PanTHERIA_adultMass_clean572", pan_clean, "adult_mass_g", "bmr_W", full_root, None, "pan_adult"),
        run_bio_dataset("PanTHERIA_expMass_raw573", pan_raw, "bmr_mass_g", "bmr_W", full_root, None, None),
        run_bio_dataset("PanTHERIA_adultMass_raw573", pan_raw, "adult_mass_g", "bmr_W", full_root, None, None),
        run_bio_dataset("AnAge_bodyMass", an, "body_mass_g", "bmr_W", full_root, "inv_temp_K", "anage_bm"),
        run_bio_dataset("AnAge_adultWeight", an, "adult_weight_g", "bmr_W", full_root, "inv_temp_K", "anage_aw"),
        run_bio_dataset("AnAge_highQualOnly", an[an["data_quality"] == "high"], "body_mass_g", "bmr_W", full_root, "inv_temp_K", None),
    ]
    pd.DataFrame(bio_rows).to_csv(os.path.join(TAB_DIR, "bio_main_estimates.csv"), index=False)
    out["main_datasets"] = bio_rows

    for r in bio_rows:
        print(f"  {r['dataset']:28s} n={r['n']:3d}(ph={r.get('n_phylo',0):3d},dec={r['mass_decades']:.2f}) | "
              f"OLS={r['ols_beta']:.4f}+/-{r['ols_se_hc3']:.4f} | "
              f"PGLS(lam={r.get('pgls_lam_val', np.nan):.2f})={r.get('pgls_lam_beta', np.nan):.4f}+/-{r.get('pgls_lam_se', np.nan):.4f} | "
              f"Temp-PGLS={r.get('temp_pgls_lam_beta', np.nan):.4f}(nT={r.get('n_temp',0)})")

    # Taxonomic stratification on Kolokotrones (n=600)
    marsup_orders = {"Diprotodontia", "Dasyuromorphia", "Didelphimorphia", "Peramelemorphia", "Paucituberculata", "Microbiotheria", "Notoryctemorphia"}
    mono_orders = {"Monotremata"}
    subsets = {
        "All_Mammalia": koko,
        "Eutheria_Placentals": koko[~koko["order"].isin(marsup_orders | mono_orders)],
        "Marsupialia": koko[koko["order"].isin(marsup_orders)],
        "Excl_Chiroptera_bats": koko[koko["order"] != "Chiroptera"],
        "Excl_Rodentia": koko[koko["order"] != "Rodentia"],
        "Excl_Chiroptera_and_Marsupials": koko[~koko["order"].isin(marsup_orders | mono_orders | {"Chiroptera"})],
    }
    for ord_name, cnt in koko["order"].value_counts().items():
        if cnt >= 15 and ord_name != "Unknown":
            subsets[f"Order_{ord_name}"] = koko[koko["order"] == ord_name]

    tax_rows = []
    for sname, sdf in subsets.items():
        res = se.fit_power_law_ols_and_curvature(sdf["mass_g"], sdf["bmr_W"])
        taxa, C = se.tree_to_vcv(koko_root, sdf["species"].tolist())
        st = sdf.set_index("species").loc[taxa].reset_index()
        lx = np.log(st["mass_g"].to_numpy())
        ly = np.log(st["bmr_W"].to_numpy())
        pl = se.pgls_fit(np.column_stack([np.ones(len(lx)), lx]), ly, C, model="lambda")
        tax_rows.append({
            "subset": sname, "n": int(len(st)), "mass_decades": res["x_decades"],
            "ols_beta": res["beta"], "ols_se_hc3": res["se_hc3"],
            "pgls_lam_beta": float(pl["beta"][1]), "pgls_lam_se": float(pl["se"][1]),
            "pgls_lam": float(pl["phylo_param"]),
            "quad_b2_ols": res["quad_b2"], "quad_p_ols": res["quad_p_ftest"],
        })
    pd.DataFrame(tax_rows).to_csv(os.path.join(TAB_DIR, "bio_taxonomic_subsets.csv"), index=False)
    out["taxonomic_subsets"] = tax_rows

    # Body-mass cutoff sweeps on Kolokotrones 2010
    cutoff_specs = [
        ("All (no cutoff)", 0.0, 1e12),
        ("M >= 10 g", 10.0, 1e12),
        ("M >= 100 g", 100.0, 1e12),
        ("M >= 1,000 g (1 kg)", 1e3, 1e12),
        ("M >= 5,000 g (5 kg)", 5e3, 1e12),
        ("M >= 10,000 g (10 kg)", 1e4, 1e12),
        ("M <= 1,000 g (small)", 0.0, 1e3),
        ("M <= 10,000 g (small+med)", 0.0, 1e4),
        ("100 g <= M <= 100 kg", 100.0, 1e5),
    ]
    mc_rows = []
    for lbl, mlo, mhi in cutoff_specs:
        sdf = koko[(koko["mass_g"] >= mlo) & (koko["mass_g"] <= mhi)].copy()
        res = se.fit_power_law_ols_and_curvature(sdf["mass_g"], sdf["bmr_W"])
        taxa, C = se.tree_to_vcv(koko_root, sdf["species"].tolist())
        st = sdf.set_index("species").loc[taxa].reset_index()
        lx = np.log(st["mass_g"].to_numpy())
        ly = np.log(st["bmr_W"].to_numpy())
        pl = se.pgls_fit(np.column_stack([np.ones(len(lx)), lx]), ly, C, model="lambda")
        mc_rows.append({
            "mass_window": lbl, "n": int(len(st)), "mass_decades": res["x_decades"],
            "ols_beta": res["beta"], "ols_se_hc3": res["se_hc3"],
            "pgls_lam_beta": float(pl["beta"][1]), "pgls_lam_se": float(pl["se"][1]),
            "pgls_lam": float(pl["phylo_param"]),
        })
    pd.DataFrame(mc_rows).to_csv(os.path.join(TAB_DIR, "bio_mass_cutoffs.csv"), index=False)
    out["mass_cutoffs"] = mc_rows

    vert_rows = []
    for grp, gdf in vert.groupby("group"):
        res = se.fit_power_law_ols_and_curvature(gdf["mass"], gdf["MR"])
        vert_rows.append({"group": grp, "n": int(len(gdf)), "mass_decades": res["x_decades"],
                          "ols_beta": res["beta"], "ols_se_hc3": res["se_hc3"], "quad_b2": res["quad_b2"]})
    pd.DataFrame(vert_rows).to_csv(os.path.join(TAB_DIR, "bio_vertebrate_controls.csv"), index=False)
    out["vertebrate_controls"] = vert_rows

    # Direct species-level PGLS verification of mammalian cardiovascular/respiratory capacity
    # & paired metabolic flux per unit heart/lung mass (Navarrete et al. 2011, Nature 480:91-93)
    nav = pd.read_csv(os.path.join(DATA_DIR, "bio_navarrete2011_organs.csv"))
    nav_ex = nav[(nav["bmr_mlo2h"] > 0) & (nav["has_substitute_bmr"] == 0)].copy()
    nav_ex["bmr_per_heart"] = (nav_ex["bmr_mlo2h"] / nav_ex["bm_bmr_g"]) / (nav_ex["heart_g"] / nav_ex["bm_org_g"])
    nav_ex["bmr_per_lungs"] = (nav_ex["bmr_mlo2h"] / nav_ex["bm_bmr_g"]) / (nav_ex["lungs_g"] / nav_ex["bm_org_g"])
    nav_koko = nav.merge(koko, on="species", how="inner")
    nav_koko["bmr_per_heart"] = (nav_koko["bmr_W"] / nav_koko["mass_g"]) / (nav_koko["heart_g"] / nav_koko["bm_org_g"])
    nav_koko["bmr_per_lungs"] = (nav_koko["bmr_W"] / nav_koko["mass_g"]) / (nav_koko["lungs_g"] / nav_koko["bm_org_g"])

    nav_specs = [
        ("Nav2011_HeartMass_vs_BodyMass", nav, "bm_org_g", "heart_g"),
        ("Nav2011_HeartMass_vs_FatFreeMass", nav, "ffbm_g", "heart_g"),
        ("Nav2011_LungsMass_vs_BodyMass", nav, "bm_org_g", "lungs_g"),
        ("Nav2011_Exact55_BMR_vs_BMBMR", nav_ex, "bm_bmr_g", "bmr_mlo2h"),
        ("Nav2011_Exact55_Paired_BMR_over_Heart", nav_ex, "bm_org_g", "bmr_per_heart"),
        ("Nav2011_Exact55_Paired_BMR_over_Lungs", nav_ex, "bm_org_g", "bmr_per_lungs"),
        ("Nav2011_x_Koko41_HeartMass_vs_BodyMass", nav_koko, "bm_org_g", "heart_g"),
        ("Nav2011_x_Koko41_Paired_BMR_over_Heart", nav_koko, "bm_org_g", "bmr_per_heart"),
        ("Nav2011_x_Koko41_Paired_BMR_over_Lungs", nav_koko, "bm_org_g", "bmr_per_lungs"),
    ]
    nav_rows = []
    print("  --- Navarrete et al. (2011, Nature) Mammalian Heart/Lung Capacity & Paired BMR/Organ ---")
    for nlbl, ndf, xcol, ycol in nav_specs:
        sub = ndf.dropna(subset=[xcol, ycol]).copy()
        sub = sub[(sub[xcol] > 0) & (sub[ycol] > 0)].drop_duplicates("species")
        ols = se.fit_power_law_ols_and_curvature(sub[xcol], sub[ycol])
        taxa, C = se.tree_to_vcv(full_root, sub["species"].tolist())
        st = sub.set_index("species").loc[taxa].reset_index()
        lx = np.log(st[xcol].to_numpy(dtype=float))
        ly = np.log(st[ycol].to_numpy(dtype=float))
        pl = se.pgls_fit(np.column_stack([np.ones(len(lx)), lx]), ly, C, model="lambda")
        nav_rows.append({
            "metric": nlbl,
            "n": int(len(sub)),
            "n_phylo": int(len(taxa)),
            "mass_decades": float(ols["x_decades"]),
            "ols_beta": float(ols["beta"]),
            "ols_se_hc3": float(ols["se_hc3"]),
            "ols_r2": float(ols["r2"]),
            "pgls_lam_beta": float(pl["beta"][1]),
            "pgls_lam_se": float(pl["se"][1]),
            "pgls_lam_val": float(pl["phylo_param"]),
            "pgls_z_vs_0": float(pl["beta"][1] / pl["se"][1]),
        })
        print(f"    {nlbl:40s} n={len(sub):3d}(ph={len(taxa):3d}) | OLS={ols['beta']:+.4f}+/-{ols['se_hc3']:.4f} | "
              f"PGLS(lam={pl['phylo_param']:.2f})={pl['beta'][1]:+.4f}+/-{pl['se'][1]:.4f}")
    pd.DataFrame(nav_rows).to_csv(os.path.join(TAB_DIR, "bio_navarrete_cardiorespiratory.csv"), index=False)
    out["navarrete_cardiorespiratory"] = nav_rows

    return out, boot_draws


# =============================================================================
# PART 2: URBAN ROAD, LANE-LENGTH, BOUNDARY & FLUX SCALING (beta_U)
# =============================================================================

def analyze_urban() -> Tuple[Dict, Dict[str, np.ndarray]]:
    print("\n================ PART 2: URBAN INFRASTRUCTURE & FLUX SCALING ================")
    out: Dict = {}
    boot_draws: Dict[str, np.ndarray] = {}

    ua22_raw = pd.read_csv(os.path.join(DATA_DIR, "fhwa_ua_2022.csv"))
    ua21_raw = pd.read_csv(os.path.join(DATA_DIR, "fhwa_ua_2021.csv"))
    ua19_raw = pd.read_csv(os.path.join(DATA_DIR, "fhwa_ua_2019.csv"))
    ua15_raw = pd.read_csv(os.path.join(DATA_DIR, "fhwa_ua_2015.csv"))

    # Primary clean UA tables excluding the 2 documented Illinois-split border reporting artifacts
    ua22 = ua22_raw[~ua22_raw["ua_name"].isin(IL_SPLIT_FHWA)].copy()
    ua21 = ua21_raw[~ua21_raw["ua_name"].isin(IL_SPLIT_FHWA)].copy()
    ua19 = ua19_raw[~ua19_raw["ua_name"].isin(IL_SPLIT_FHWA)].copy()
    ua15 = ua15_raw[~ua15_raw["ua_name"].isin(IL_SPLIT_FHWA)].copy()

    # Note: MSA & CSA tables automatically heal Alton (into St. Louis) and Round Lake Beach (into Chicago)
    msa_agg = pd.read_csv(os.path.join(DATA_DIR, "us_msa_agg_2022.csv"))
    msa_prin = pd.read_csv(os.path.join(DATA_DIR, "us_msa_principal_2022.csv"))
    csa_hyb = pd.read_csv(os.path.join(DATA_DIR, "us_csa_hybrid_2022.csv"))
    csa_only = pd.read_csv(os.path.join(DATA_DIR, "us_csa_only_2022.csv"))
    uk = pd.read_csv(os.path.join(DATA_DIR, "uk_dft_roads_2025.csv"))

    # Compute exact 490-UA & HM-20/HM-60 road shares for programmatic reporting
    lr = pd.read_csv(os.path.join(DATA_DIR, "fhwa_state_lane_ratios_2022.csv"))
    nat_r = lr[lr["state"] == "NAT_AVG"].iloc[0]
    out["road_shares"] = {
        "hm20_local_mi_share": float(nat_r["local_mi"] / nat_r["urban_total_mi"]),
        "hm20_fwy_mi_share": float((nat_r["interstate_mi"] + nat_r["ofe_mi"]) / nat_r["urban_total_mi"]),
        "hm60_fwy_lmi_share": float((nat_r["interstate_lmi"] + nat_r["ofe_lmi"]) / nat_r["urban_total_lmi"]),
        "ua490_local_mi_share": float(ua22["mi_local"].sum() / ua22["mi_total"].sum()),
        "ua490_fwy_mi_share": float(ua22["mi_fwy"].sum() / ua22["mi_total"].sum()),
        "ua490_fwy_lmi_share": float(ua22["fwy_lane_miles"].sum() / ua22["lane_mi_state_class"].sum()),
        "ua490_fwy_dvmt_share": float(ua22["dvmt_fwy"].sum() / ua22["dvmt_total"].sum()),
        "ua490_top10_fwy_dvmt_share_min": float((ua22.nlargest(10, "pop")["dvmt_fwy"] / ua22.nlargest(10, "pop")["dvmt_total"]).min()),
        "ua490_top10_fwy_dvmt_share_max": float((ua22.nlargest(10, "pop")["dvmt_fwy"] / ua22.nlargest(10, "pop")["dvmt_total"]).max()),
    }

    def fit_urban_pair(label: str, N_arr: np.ndarray, Y_arr: np.ndarray, boot_key: Optional[str] = None) -> Dict:
        N_a = np.asarray(N_arr, dtype=float)
        Y_a = np.asarray(Y_arr, dtype=float)
        m = (N_a > 0) & (Y_a > 0) & np.isfinite(N_a) & np.isfinite(Y_a)
        N_a, Y_a = N_a[m], Y_a[m]
        ols = se.fit_power_law_ols_and_curvature(N_a, Y_a)
        leit = se.leitao_mle_suite(N_a, Y_a)
        if boot_key:
            boot_draws[boot_key] = se.bootstrap_ols_slope(N_a, Y_a, B=10000, seed=404)
        return {
            "metric": label,
            "n": int(len(N_a)),
            "pop_decades": ols["x_decades"],
            "ols_beta": ols["beta"],
            "ols_se": ols["se_ols"],
            "ols_se_hc3": ols["se_hc3"],
            "ols_r2": ols["r2"],
            "quad_b2": ols["quad_b2"],
            "quad_p": ols["quad_p_ftest"],
            "delta_bic_quad": ols["delta_bic_quad_minus_lin"],
            "local_beta_p10": ols["local_beta_p10"],
            "local_beta_p90": ols["local_beta_p90"],
            "leitao_ln_free_beta": leit["LN_free_d"]["beta"],
            "leitao_ln_free_se": leit["LN_free_d"]["se_beta"],
            "leitao_ln_free_delta": leit["LN_free_d"]["delta"],
            "leitao_delta_bic_free_vs_fixed": leit["LN_free_d"]["bic"] - leit["LN_fixed_d2"]["bic"],
            "leitao_delta_bic_beta1_vs_free": leit["LN_beta1"]["delta_bic_vs_free"],
            "gauss_free_beta": leit["Gauss_free_d"]["beta"],
            "gauss_free_se": leit["Gauss_free_d"]["se_beta"],
            "delta_bic_gauss_minus_ln": leit["Gauss_free_d"]["bic"] - leit["LN_free_d"]["bic"],
        }

    # 2a. Primary FHWA 2022 Urbanized Areas (clean n=490 + raw n=492 sensitivity rows!)
    print("\n  --- FHWA 2022 Urbanized Areas (Clean n=490 primary + Raw n=492 sensitivity) ---")
    fwy_valid = ua22[(ua22["mi_fwy"] > 0) & (ua22["fwy_lane_miles"] > 0)].copy()
    fwy_valid_5 = ua22[(ua22["mi_fwy"] >= 5.0) & (ua22["fwy_lane_miles"] > 0)].copy()
    ua_metrics = [
        fit_urban_pair("UA22_Centerline_Miles", ua22["pop"], ua22["mi_total"], "ua22_centerline"),
        fit_urban_pair("UA22_LaneMiles_StateClass", ua22["pop"], ua22["lane_mi_state_class"], "ua22_lane_state"),
        fit_urban_pair("UA22_LaneMiles_NatClass", ua22["pop"], ua22["lane_mi_nat_class"], "ua22_lane_nat"),
        fit_urban_pair("UA22_LaneMiles_UpperWiden", ua22["pop"], ua22["lane_mi_upper_widen"], "ua22_lane_upper"),
        fit_urban_pair("UA22_Raw492_Centerline_Miles", ua22_raw["pop"], ua22_raw["mi_total"], None),
        fit_urban_pair("UA22_Raw492_LaneMiles_StateClass", ua22_raw["pop"], ua22_raw["lane_mi_state_class"], "ua22_raw492_lane"),
        fit_urban_pair("UA22_Freeway_Centerline_Miles", fwy_valid["pop"], fwy_valid["mi_fwy"], None),
        fit_urban_pair("UA22_Freeway_LaneMiles_Direct", fwy_valid["pop"], fwy_valid["fwy_lane_miles"], "ua22_fwy_lane"),
        fit_urban_pair("UA22_Freeway_AvgLanes_Direct", fwy_valid_5["pop"], fwy_valid_5["fwy_avg_lanes"], "ua22_fwy_w"),
        fit_urban_pair("UA22_MeanLanes_StateClass", ua22["pop"], ua22["mean_lanes_state_class"], "ua22_mean_w"),
        fit_urban_pair("UA22_Net_Land_Area_sqmi", ua22["pop"], ua22["land_area_sqmi"], "ua22_area"),
        fit_urban_pair("UA22_Total_DVMT_ServiceWork", ua22["pop"], ua22["dvmt_total"], "ua22_dvmt"),
        fit_urban_pair("UA22_Freeway_DVMT_ServiceWork", fwy_valid["pop"], fwy_valid["dvmt_fwy"], None),
        fit_urban_pair("UA22_Load_DVMT_per_LaneMi", ua22["pop"], ua22["dvmt_total"] * 1000.0 / ua22["lane_mi_state_class"], "ua22_load"),
        fit_urban_pair("UA22_ADT_per_FreewayLane_Direct", fwy_valid_5["pop"], fwy_valid_5["adt_per_fwy_lane"], "ua22_adt_fwylane"),
        fit_urban_pair("UA22_L_road_over_sqrtA", ua22["pop"], ua22["mi_total"] / np.sqrt(ua22["land_area_sqmi"]), None),
        fit_urban_pair("UA22_L_lane_over_sqrtA", ua22["pop"], ua22["lane_mi_state_class"] / np.sqrt(ua22["land_area_sqmi"]), None),
        fit_urban_pair("UA22_DVMT_over_sqrtA", ua22["pop"], ua22["dvmt_total"] / np.sqrt(ua22["land_area_sqmi"]), None),
        fit_urban_pair("UA22_L_road_over_A", ua22["pop"], ua22["mi_total"] / ua22["land_area_sqmi"], None),
        fit_urban_pair("UA22_L_lane_over_A", ua22["pop"], ua22["lane_mi_state_class"] / ua22["land_area_sqmi"], None),
    ]
    for fc in ["interstate", "ofe", "opa", "minor_art", "maj_coll", "min_coll", "local"]:
        sub_fc = ua22[ua22[f"mi_{fc}"] > 0]
        ua_metrics.append(fit_urban_pair(f"UA22_Tier_Miles_{fc}", sub_fc["pop"], sub_fc[f"mi_{fc}"], None))
    pd.DataFrame(ua_metrics).to_csv(os.path.join(TAB_DIR, "urban_fhwa2022_observables.csv"), index=False)
    out["fhwa2022_observables"] = ua_metrics
    for r in ua_metrics[:20]:
        print(f"    {r['metric']:34s} n={r['n']:3d} | OLS={r['ols_beta']:.4f}+/-{r['ols_se_hc3']:.4f} | "
              f"Leit={r['leitao_ln_free_beta']:.4f}+/-{r['leitao_ln_free_se']:.4f} (d={r['leitao_ln_free_delta']:.2f}, "
              f"dBIC_f={r['leitao_delta_bic_free_vs_fixed']:+.1f}, G-LN={r['delta_bic_gauss_minus_ln']:+.1f}) | R2={r['ols_r2']:.3f}")

    # 2b. Multi-boundary delineations (naive 2D grid L/sqrt(A) check & bivariate (gamma_A, gamma_N) decomposition)
    print("\n  --- Multi-Boundary Delineation Comparison (2022 US + 2025 UK) ---")
    uk_urb = uk[uk["urban_road_share"] >= 0.70].copy()
    uk_urb85 = uk[uk["urban_road_share"] >= 0.85].copy()
    delin_specs = [
        ("US_UA_2022_Clean490", ua22["pop"], ua22["mi_total"], ua22["lane_mi_state_class"], ua22["lane_mi_upper_widen"], ua22["land_area_sqmi"], ua22["dvmt_total"], "delin_ua"),
        ("US_UA_2022_Raw492", ua22_raw["pop"], ua22_raw["mi_total"], ua22_raw["lane_mi_state_class"], ua22_raw["lane_mi_upper_widen"], ua22_raw["land_area_sqmi"], ua22_raw["dvmt_total"], None),
        ("US_MSA_AggUAs_vs_UApop", msa_agg["ua_pop_sum"], msa_agg["mi_total"], msa_agg["lane_mi_state_class"], msa_agg["lane_mi_upper_widen"], msa_agg["ua_area_sum"], msa_agg["dvmt_total"], "delin_msa_uapop"),
        ("US_MSA_AggUAs_vs_MSApop2022", msa_agg["msa_pop_2022"], msa_agg["mi_total"], msa_agg["lane_mi_state_class"], msa_agg["lane_mi_upper_widen"], msa_agg["ua_area_sum"], msa_agg["dvmt_total"], "delin_msa_msapop"),
        ("US_MSA_AggUAs_vs_MSApop2010", msa_agg["msa_pop_2010"], msa_agg["mi_total"], msa_agg["lane_mi_state_class"], msa_agg["lane_mi_upper_widen"], msa_agg["ua_area_sum"], msa_agg["dvmt_total"], None),
        ("US_MSA_AggUAs_CountyArea", msa_agg["msa_pop_2022"], msa_agg["mi_total"], msa_agg["lane_mi_state_class"], msa_agg["lane_mi_upper_widen"], msa_agg["msa_area_sqmi"], msa_agg["dvmt_total"], None),
        ("US_MSA_PrincipalUA_vs_MSApop", msa_prin["msa_pop_2022"], msa_prin["mi_total"], msa_prin["lane_mi_state_class"], msa_prin["lane_mi_upper_widen"], msa_prin["land_area_sqmi"], msa_prin["dvmt_total"], "delin_msa_prin"),
        ("US_CSA_Hybrid_vs_UApop", csa_hyb["ua_pop_sum"], csa_hyb["mi_total"], csa_hyb["lane_mi_state_class"], csa_hyb["lane_mi_upper_widen"], csa_hyb["ua_area_sum"], csa_hyb["dvmt_total"], "delin_csa_uapop"),
        ("US_CSA_Hybrid_vs_CSApop2022", csa_hyb["msa_pop_2022"], csa_hyb["mi_total"], csa_hyb["lane_mi_state_class"], csa_hyb["lane_mi_upper_widen"], csa_hyb["ua_area_sum"], csa_hyb["dvmt_total"], "delin_csa_csapop"),
        ("US_CSA_Only_vs_UApop", csa_only["ua_pop_sum"], csa_only["mi_total"], csa_only["lane_mi_state_class"], csa_only["lane_mi_upper_widen"], csa_only["ua_area_sum"], csa_only["dvmt_total"], None),
        ("US_CSA_Only_vs_CSApop2022", csa_only["msa_pop_2022"], csa_only["mi_total"], csa_only["lane_mi_state_class"], csa_only["lane_mi_upper_widen"], csa_only["ua_area_sum"], csa_only["dvmt_total"], None),
    ]
    # Also compute exact ua_pop_sum ~ msa_pop_2022 scaling to diagnose MSA boundary-mismatch steepening
    msa_pop_diag = se.fit_power_law_ols_and_curvature(msa_agg["msa_pop_2022"], msa_agg["ua_pop_sum"])
    msa_pop_diag_10 = se.fit_power_law_ols_and_curvature(msa_agg["msa_pop_2010"], msa_agg["ua_pop_sum"])
    out["msa_boundary_mismatch_diag"] = {
        "beta_uapop_vs_msapop2022": msa_pop_diag["beta"], "se_2022": msa_pop_diag["se_hc3"],
        "beta_uapop_vs_msapop2010": msa_pop_diag_10["beta"], "se_2010": msa_pop_diag_10["se_hc3"],
        "n_cbsa_fallback_2010": int(msa_agg["POPESTIMATE2022"].isna().sum()),
    }

    delin_rows = []
    for dname, N_s, Lc, Ll, Lu, A_s, Q_s, btag in delin_specs:
        fc = fit_urban_pair(dname + "_L", N_s, Lc, f"{btag}_L" if btag else None)
        fl = fit_urban_pair(dname + "_Lane", N_s, Ll, f"{btag}_Lane" if btag else None)
        fu = fit_urban_pair(dname + "_LaneUpper", N_s, Lu, None)
        fa = fit_urban_pair(dname + "_Area", N_s, A_s, f"{btag}_Area" if btag else None)
        fq = fit_urban_pair(dname + "_DVMT", N_s, Q_s, f"{btag}_DVMT" if btag else None)
        fw = fit_urban_pair(dname + "_MeanW", N_s, Ll / Lc, None)

        pred_L = 0.5 * (1.0 + fa["ols_beta"])
        pred_lane = pred_L + fw["ols_beta"]

        valid_mv = (N_s > 0) & (Lc > 0) & (A_s > 0) & np.isfinite(N_s) & np.isfinite(Lc) & np.isfinite(A_s)
        lnN_v = np.log(np.asarray(N_s[valid_mv], dtype=float))
        lnA_v = np.log(np.asarray(A_s[valid_mv], dtype=float))
        lnL_v = np.log(np.asarray(Lc[valid_mv], dtype=float))
        lnLl_v = np.log(np.asarray(Ll[valid_mv], dtype=float))
        lnQ_v = np.log(np.asarray(Q_s[valid_mv], dtype=float))

        # Exact paired naive 2D nearest-neighbor grid test (Louf & Barthelemy 2014 Table 1):
        # L_road / sqrt(A) ~ N^{0.5}  <=>  ln(L / sqrt(A*N)) ~ 0
        paired_L_sqrtA = se.ols_hc3(np.column_stack([np.ones(len(lnN_v)), lnN_v]), lnL_v - 0.5 * lnA_v)
        paired_sf = se.ols_hc3(np.column_stack([np.ones(len(lnN_v)), lnN_v]), lnL_v - 0.5 * (lnA_v + lnN_v))
        paired_sf_b = float(paired_sf["beta"][1])
        paired_sf_se = float(paired_sf["se_hc3"][1])
        paired_sf_z = paired_sf_b / paired_sf_se

        # Exact paired Banavar DVMT service-work bound: ln(DVMT / L_lane) ~ ln N
        paired_load = se.ols_hc3(np.column_stack([np.ones(len(lnN_v)), lnN_v]), lnQ_v - lnLl_v)
        paired_load_b = float(paired_load["beta"][1])
        paired_load_se = float(paired_load["se_hc3"][1])
        paired_load_z = paired_load_b / paired_load_se

        # Multivariate geometric decomposition: ln(L) = c + gamma_A * ln(A) + gamma_N * ln(N) + joint Wald chi^2(2) vs (0.5, 0.5)
        mv = se.ols_hc3(np.column_stack([np.ones(len(lnN_v)), lnA_v, lnN_v]), lnL_v)
        diff_vec = mv["beta"][1:3] - np.array([0.5, 0.5])
        cov_2 = mv["cov_hc3"][1:3, 1:3]
        wald_chi2 = float(diff_vec @ linalg.inv(cov_2) @ diff_vec)
        wald_p = float(stats.chi2.sf(wald_chi2, df=2))

        mv_lane = se.ols_hc3(np.column_stack([np.ones(len(lnN_v)), lnA_v, lnN_v]), lnLl_v)

        row = {
            "delineation": dname,
            "n": fc["n"],
            "beta_centerline_ols": fc["ols_beta"], "se_centerline_hc3": fc["ols_se_hc3"],
            "beta_centerline_leitao": fc["leitao_ln_free_beta"], "se_centerline_leitao": fc["leitao_ln_free_se"],
            "beta_lane_ols": fl["ols_beta"], "se_lane_hc3": fl["ols_se_hc3"],
            "beta_lane_leitao": fl["leitao_ln_free_beta"], "se_lane_leitao": fl["leitao_ln_free_se"],
            "beta_lane_upper_ols": fu["ols_beta"],
            "alpha_area_ols": fa["ols_beta"], "se_area_hc3": fa["ols_se_hc3"],
            "beta_w_ols": fw["ols_beta"], "se_w_hc3": fw["ols_se_hc3"],
            "beta_dvmt_ols": fq["ols_beta"], "se_dvmt_hc3": fq["ols_se_hc3"],
            "beta_L_over_sqrtA_ols": float(paired_L_sqrtA["beta"][1]),
            "se_L_over_sqrtA_hc3": float(paired_L_sqrtA["se_hc3"][1]),
            "pred_beta_L_naive_grid": pred_L,
            "resid_L_naive_grid": paired_sf_b,
            "paired_grid_se_hc3": paired_sf_se,
            "paired_grid_z": paired_sf_z,
            "pred_beta_lane_naive_grid": pred_lane,
            "resid_lane_naive_grid": fl["ols_beta"] - pred_lane,
            "paired_load_dvmt_minus_lane": paired_load_b,
            "paired_load_se_hc3": paired_load_se,
            "paired_load_z": paired_load_z,
            "mv_gamma_A": float(mv["beta"][1]), "mv_se_gamma_A": float(mv["se_hc3"][1]),
            "mv_gamma_N": float(mv["beta"][2]), "mv_se_gamma_N": float(mv["se_hc3"][2]),
            "mv_sum_gamma": float(mv["beta"][1] + mv["beta"][2]),
            "mv_r2": float(mv["r2"]),
            "wald_chi2_05_05": wald_chi2, "wald_p_05_05": wald_p,
            "mv_lane_gamma_A": float(mv_lane["beta"][1]), "mv_lane_gamma_N": float(mv_lane["beta"][2]),
        }
        delin_rows.append(row)
        print(f"    {dname:30s} n={fc['n']:3d} | L={fc['ols_beta']:.4f} | Lane={fl['ols_beta']:.4f} (Leit={fl['leitao_ln_free_beta']:.4f}) | "
              f"A={fa['ols_beta']:.4f} | L/sqrtA={paired_L_sqrtA['beta'][1]:.4f} (err={paired_sf_b:+.4f},z={paired_sf_z:+.1f}) | mv=({mv['beta'][1]:.3f},{mv['beta'][2]:.3f}) R2={mv['r2']:.3f} W={wald_chi2:.1f}")

    # UK DfT 2025 cross-national check (FIX: set lcol=None for urban-roads-only rows where lane-km is unavailable!)
    uk_rows = []
    for ulabel, udf, rcol, lcol, bkey in [
        ("UK_All_LAs_TotalRoads", uk, "total_road_km", "est_lane_km", None),
        ("UK_All_LAs_UrbanRoadsOnly", uk, "urban_road_km", None, None),
        ("UK_UrbanLAs_70pct_TotalRoads", uk_urb, "total_road_km", "est_lane_km", "uk_urb70"),
        ("UK_UrbanLAs_70pct_UrbanRoads", uk_urb, "urban_road_km", None, None),
        ("UK_UrbanLAs_85pct_TotalRoads", uk_urb85, "total_road_km", "est_lane_km", "uk_urb85"),
    ]:
        f_r = fit_urban_pair(ulabel + "_Centerline", udf["pop_2025"], udf[rcol], f"{bkey}_L" if bkey else None)
        if lcol is not None:
            f_l = fit_urban_pair(ulabel + "_EstLaneKm", udf["pop_2025"], udf[lcol], f"{bkey}_Lane" if bkey else None)
            f_w = fit_urban_pair(ulabel + "_MeanLanes", udf["pop_2025"], udf["mean_lanes"], None)
            b_lane, se_lane, leit_lane, bw, r2_l = f_l["ols_beta"], f_l["ols_se_hc3"], f_l["leitao_ln_free_beta"], f_w["ols_beta"], f_l["ols_r2"]
        else:
            b_lane, se_lane, leit_lane, bw, r2_l = np.nan, np.nan, np.nan, np.nan, np.nan
        uk_rows.append({
            "subset": ulabel, "n": f_r["n"],
            "beta_centerline_ols": f_r["ols_beta"], "se_centerline_hc3": f_r["ols_se_hc3"],
            "beta_centerline_leitao": f_r["leitao_ln_free_beta"],
            "beta_lane_ols": b_lane, "se_lane_hc3": se_lane,
            "beta_lane_leitao": leit_lane,
            "beta_w_ols": bw, "r2_lane": r2_l,
        })
        print(f"    {ulabel:30s} n={f_r['n']:3d} | L={f_r['ols_beta']:.4f}+/-{f_r['ols_se_hc3']:.4f} | Lane={b_lane:.4f} (Leit={leit_lane:.4f})")

    pd.DataFrame(delin_rows).to_csv(os.path.join(TAB_DIR, "urban_boundary_delineations.csv"), index=False)
    pd.DataFrame(uk_rows).to_csv(os.path.join(TAB_DIR, "urban_uk_dft_2025.csv"), index=False)
    out["boundary_delineations"] = delin_rows
    out["uk_dft_2025"] = uk_rows

    # 2c. Multi-year temporal stability (FHWA 2015, 2019, 2021, 2022 clean excluding IL-split)
    print("\n  --- FHWA Multi-Year Stability (2015-2022, excluding IL-split border artifacts) ---")
    yr_rows = []
    for yr, dfy in [(2015, ua15), (2019, ua19), (2021, ua21), (2022, ua22)]:
        fc = fit_urban_pair(f"FHWA_{yr}_L", dfy["pop"], dfy["mi_total"])
        fl = fit_urban_pair(f"FHWA_{yr}_Lane", dfy["pop"], dfy["lane_mi_state_class"])
        fa = fit_urban_pair(f"FHWA_{yr}_Area", dfy["pop"], dfy["land_area_sqmi"])
        fq = fit_urban_pair(f"FHWA_{yr}_DVMT", dfy["pop"], dfy["dvmt_total"])
        fw_df = dfy[(dfy["mi_fwy"] >= 5.0) & (dfy["fwy_lane_miles"] > 0)]
        ffw = fit_urban_pair(f"FHWA_{yr}_FwyLane", fw_df["pop"], fw_df["fwy_lane_miles"])
        ffww = fit_urban_pair(f"FHWA_{yr}_FwyW", fw_df["pop"], fw_df["fwy_avg_lanes"])
        pred_L = 0.5 * (1.0 + fa["ols_beta"])
        yr_rows.append({
            "year": yr, "n": fc["n"],
            "beta_L": fc["ols_beta"], "se_L": fc["ols_se_hc3"],
            "beta_lane": fl["ols_beta"], "se_lane": fl["ols_se_hc3"],
            "beta_lane_leitao": fl["leitao_ln_free_beta"],
            "alpha_A": fa["ols_beta"], "se_A": fa["ols_se_hc3"],
            "beta_L_over_sqrtA": fc["ols_beta"] - 0.5 * fa["ols_beta"],
            "pred_beta_L_naive_grid": pred_L, "resid_L_naive_grid": fc["ols_beta"] - pred_L,
            "beta_DVMT": fq["ols_beta"], "se_DVMT": fq["ols_se_hc3"],
            "beta_fwy_lane": ffw["ols_beta"], "beta_w_fwy": ffww["ols_beta"],
        })
        print(f"    FHWA {yr}: n={fc['n']} | L={fc['ols_beta']:.4f} | Lane={fl['ols_beta']:.4f} (Leit={fl['leitao_ln_free_beta']:.4f}) | "
              f"A={fa['ols_beta']:.4f} | predL={pred_L:.4f} | DVMT={fq['ols_beta']:.4f} | FwyLane={ffw['ols_beta']:.4f}")
    pd.DataFrame(yr_rows).to_csv(os.path.join(TAB_DIR, "urban_fhwa_multiyear.csv"), index=False)
    out["fhwa_multiyear"] = yr_rows

    # 2d. Population-cutoff sweeps on clean FHWA 2022 UAs & MSA_agg
    pc_rows = []
    for base_lbl, bdf, pcol, lcol, ccol, acol in [
        ("UA22_clean", ua22, "pop", "lane_mi_state_class", "mi_total", "land_area_sqmi"),
        ("MSA22_MSApop", msa_agg, "msa_pop_2022", "lane_mi_state_class", "mi_total", "ua_area_sum"),
    ]:
        for nmin in [50_000, 100_000, 200_000, 300_000, 500_000, 1_000_000]:
            sub = bdf[bdf[pcol] >= nmin]
            if len(sub) < 20:
                continue
            fl = fit_urban_pair(f"{base_lbl}_{nmin}_Lane", sub[pcol], sub[lcol])
            fc = fit_urban_pair(f"{base_lbl}_{nmin}_L", sub[pcol], sub[ccol])
            fa = fit_urban_pair(f"{base_lbl}_{nmin}_A", sub[pcol], sub[acol])
            pc_rows.append({
                "delineation": base_lbl, "N_min": nmin, "n": fl["n"],
                "beta_L": fc["ols_beta"], "se_L": fc["ols_se_hc3"],
                "beta_lane": fl["ols_beta"], "se_lane": fl["ols_se_hc3"],
                "beta_lane_leitao": fl["leitao_ln_free_beta"],
                "alpha_A": fa["ols_beta"],
                "beta_L_over_sqrtA": fc["ols_beta"] - 0.5 * fa["ols_beta"],
                "pred_beta_L_naive_grid": 0.5 * (1.0 + fa["ols_beta"]),
            })
    pd.DataFrame(pc_rows).to_csv(os.path.join(TAB_DIR, "urban_pop_cutoffs.csv"), index=False)
    out["pop_cutoffs"] = pc_rows

    return out, boot_draws


# =============================================================================
# PART 3: HARMONIZED GAP Delta_beta = beta_U - beta_B & BOOTSTRAP CONVERGENCE
# =============================================================================

def analyze_gap_and_convergence(bio_out: Dict, urb_out: Dict, bio_boots: Dict, urb_boots: Dict) -> Dict:
    print("\n================ PART 3: GAP Delta_beta & BOOTSTRAP CONVERGENCE ================")
    out: Dict = {}

    bio_map = {r["dataset"]: r for r in bio_out["main_datasets"]}
    delin_map = {r["delineation"]: r for r in urb_out["boundary_delineations"]}
    obs_map = {r["metric"]: r for r in urb_out["fhwa2022_observables"]}
    uk_map = {r["subset"]: r for r in urb_out["uk_dft_2025"]}

    bio_specs = [
        ("Koko2010_PGLS_lam (primary)", bio_map["Kolokotrones_2010_expMass"]["pgls_lam_beta"], bio_map["Kolokotrones_2010_expMass"]["pgls_lam_se"], "koko_pgls_lam"),
        ("Koko2010_PGLS_lam_Temp", bio_map["Kolokotrones_2010_expMass"]["temp_pgls_lam_beta"], bio_map["Kolokotrones_2010_expMass"]["temp_pgls_lam_se"], "koko_pgls_temp"),
        ("Koko2010_OLS", bio_map["Kolokotrones_2010_expMass"]["ols_beta"], bio_map["Kolokotrones_2010_expMass"]["ols_se_hc3"], "koko_ols"),
        ("WhiteMamm_PGLS_lam", bio_map["White_Mamm_rawMR"]["pgls_lam_beta"], bio_map["White_Mamm_rawMR"]["pgls_lam_se"], "white_pgls_lam"),
        ("PanTHERIA_AdultMass_PGLS", bio_map["PanTHERIA_adultMass_clean572"]["pgls_lam_beta"], bio_map["PanTHERIA_adultMass_clean572"]["pgls_lam_se"], "pan_adult_pgls_lam"),
        ("AnAge_AdultWt_PGLS", bio_map["AnAge_adultWeight"]["pgls_lam_beta"], bio_map["AnAge_adultWeight"]["pgls_lam_se"], "anage_aw_pgls_lam"),
    ]
    urb_specs = [
        ("US_UA22_Clean490_Lane_StateClass (primary)", obs_map["UA22_LaneMiles_StateClass"]["ols_beta"], obs_map["UA22_LaneMiles_StateClass"]["ols_se_hc3"], "ua22_lane_state"),
        ("US_UA22_Clean490_Lane_LeitaoMLE", obs_map["UA22_LaneMiles_StateClass"]["leitao_ln_free_beta"], obs_map["UA22_LaneMiles_StateClass"]["leitao_ln_free_se"], None),
        ("US_UA22_Raw492_Lane_StateClass", obs_map["UA22_Raw492_LaneMiles_StateClass"]["ols_beta"], obs_map["UA22_Raw492_LaneMiles_StateClass"]["ols_se_hc3"], "ua22_raw492_lane"),
        ("US_UA22_Clean490_CenterlineMiles", obs_map["UA22_Centerline_Miles"]["ols_beta"], obs_map["UA22_Centerline_Miles"]["ols_se_hc3"], "ua22_centerline"),
        ("US_UA22_Clean490_Lane_UpperWiden", obs_map["UA22_LaneMiles_UpperWiden"]["ols_beta"], obs_map["UA22_LaneMiles_UpperWiden"]["ols_se_hc3"], "ua22_lane_upper"),
        ("US_UA22_Clean490_FreewayLane_Direct", obs_map["UA22_Freeway_LaneMiles_Direct"]["ols_beta"], obs_map["UA22_Freeway_LaneMiles_Direct"]["ols_se_hc3"], "ua22_fwy_lane"),
        ("US_MSA22_AggUAs_vs_UApop_Lane", delin_map["US_MSA_AggUAs_vs_UApop"]["beta_lane_ols"], delin_map["US_MSA_AggUAs_vs_UApop"]["se_lane_hc3"], "delin_msa_uapop_Lane"),
        ("US_MSA22_AggUAs_vs_MSApop_Lane", delin_map["US_MSA_AggUAs_vs_MSApop2022"]["beta_lane_ols"], delin_map["US_MSA_AggUAs_vs_MSApop2022"]["se_lane_hc3"], "delin_msa_msapop_Lane"),
        ("US_MSA22_PrincipalUA_vs_MSApop_Lane", delin_map["US_MSA_PrincipalUA_vs_MSApop"]["beta_lane_ols"], delin_map["US_MSA_PrincipalUA_vs_MSApop"]["se_lane_hc3"], "delin_msa_prin_Lane"),
        ("US_CSA22_Hybrid_vs_UApop_Lane", delin_map["US_CSA_Hybrid_vs_UApop"]["beta_lane_ols"], delin_map["US_CSA_Hybrid_vs_UApop"]["se_lane_hc3"], "delin_csa_uapop_Lane"),
        ("US_CSA22_Hybrid_vs_CSApop_Lane", delin_map["US_CSA_Hybrid_vs_CSApop2022"]["beta_lane_ols"], delin_map["US_CSA_Hybrid_vs_CSApop2022"]["se_lane_hc3"], "delin_csa_csapop_Lane"),
        ("UK_UrbanLA70_EstLaneKm", uk_map["UK_UrbanLAs_70pct_TotalRoads"]["beta_lane_ols"], uk_map["UK_UrbanLAs_70pct_TotalRoads"]["se_lane_hc3"], "uk_urb70_Lane"),
    ]

    gap_rows = []
    for blbl, bB, seB, bbk in bio_specs:
        for ulbl, bU, seU, ubk in urb_specs:
            db = bU - bB
            se_db = math.hypot(seU, seB)
            z_zero = db / se_db
            z_12th = (db - 1.0 / 12.0) / se_db
            ci_lo, ci_hi = db - 1.96 * se_db, db + 1.96 * se_db
            boot_lo, boot_hi = np.nan, np.nan
            if bbk in bio_boots and ubk in urb_boots:
                diff_draws = urb_boots[ubk] - bio_boots[bbk]
                boot_lo, boot_hi = np.percentile(diff_draws, [2.5, 97.5])
            gap_rows.append({
                "bio_spec": blbl, "urb_spec": ulbl,
                "beta_B": bB, "se_B": seB,
                "beta_U": bU, "se_U": seU,
                "delta_beta": db, "se_delta_beta": se_db,
                "ci95_lo": ci_lo, "ci95_hi": ci_hi,
                "boot95_lo": float(boot_lo), "boot95_hi": float(boot_hi),
                "z_vs_0": z_zero,
                "z_vs_plus_1_12": z_12th,
            })
    pd.DataFrame(gap_rows).to_csv(os.path.join(TAB_DIR, "delta_beta_matrix.csv"), index=False)
    out["delta_beta_matrix"] = gap_rows

    print("  --- Primary Bio (Kolokotrones PGLS lambda) vs Urban Delineations ---")
    for r in gap_rows:
        if r["bio_spec"] == "Koko2010_PGLS_lam (primary)":
            print(f"    {r['urb_spec']:42s} | bU={r['beta_U']:.4f} - bB={r['beta_B']:.4f} = {r['delta_beta']:+.4f} +/- {r['se_delta_beta']:.4f} "
                  f"(z0={r['z_vs_0']:+.1f}, z_+1/12={r['z_vs_plus_1_12']:+.1f})")

    conv_rows = []
    pairs_to_check = [
        ("beta_B_Koko_PGLS_lam", bio_boots["koko_pgls_lam"]),
        ("beta_B_Koko_OLS", bio_boots["koko_ols"]),
        ("beta_U_UA22_Clean490_LaneState", urb_boots["ua22_lane_state"]),
        ("beta_U_UA22_Clean490_Centerline", urb_boots["ua22_centerline"]),
        ("Delta_beta_Primary_UA22CleanLane_minus_KokoPGLS", urb_boots["ua22_lane_state"] - bio_boots["koko_pgls_lam"]),
        ("Delta_beta_MSA22MSApop_minus_KokoPGLS", urb_boots["delin_msa_msapop_Lane"] - bio_boots["koko_pgls_lam"]),
    ]
    for pname, arr in pairs_to_check:
        for B in [1000, 2000, 5000, 10000]:
            sub = arr[:B]
            ci_lo, ci_hi = np.percentile(sub, [2.5, 97.5])
            conv_rows.append({
                "quantity": pname, "B": B,
                "mean": float(sub.mean()), "sd": float(sub.std(ddof=1)),
                "ci95_lo": float(ci_lo), "ci95_hi": float(ci_hi),
                "ci95_width": float(ci_hi - ci_lo),
            })
    if "koko_pgls_reest_lam" in bio_boots:
        r_arr = bio_boots["koko_pgls_reest_lam"]
        ci_lo, ci_hi = np.percentile(r_arr, [2.5, 97.5])
        conv_rows.append({
            "quantity": "beta_B_Koko_PGLS_reest_lam", "B": int(len(r_arr)),
            "mean": float(r_arr.mean()), "sd": float(r_arr.std(ddof=1)),
            "ci95_lo": float(ci_lo), "ci95_hi": float(ci_hi),
            "ci95_width": float(ci_hi - ci_lo),
        })
    pd.DataFrame(conv_rows).to_csv(os.path.join(TAB_DIR, "bootstrap_convergence.csv"), index=False)
    out["bootstrap_convergence"] = conv_rows
    for r in conv_rows:
        if r["quantity"] == "Delta_beta_Primary_UA22CleanLane_minus_KokoPGLS":
            print(f"    B={r['B']:5d}: mean={r['mean']:+.5f}, sd={r['sd']:.5f}, 95% CI=[{r['ci95_lo']:+.5f}, {r['ci95_hi']:+.5f}]")

    return out


# =============================================================================
# PART 4: CONGESTION (TTI UMR 2025) & TREE-LIKE PIPED FLUID NETWORKS (ASSAD 2025)
# =============================================================================

def analyze_mechanisms(urb_out: Dict) -> Dict:
    print("\n================ PART 4: MECHANISTIC TESTS (TTI CONGESTION & ASSAD PIPED NETWORKS) ================")
    out: Dict = {}

    tti24_raw = pd.read_csv(os.path.join(DATA_DIR, "tti_umr_2024.csv"))
    tti23_raw = pd.read_csv(os.path.join(DATA_DIR, "tti_umr_2023.csv"))
    tti101 = pd.read_csv(os.path.join(DATA_DIR, "tti_umr_101_panel.csv"))

    # Exclude the same 2 Illinois-split border artifacts in primary TTI cross-sections (n=492 clean)
    tti24 = tti24_raw[~tti24_raw["urban_area"].isin(IL_SPLIT_TTI)].copy()
    tti23 = tti23_raw[~tti23_raw["urban_area"].isin(IL_SPLIT_TTI)].copy()

    tti24["tot_fwy_art_dvmt"] = tti24["fwy_dvmt_k"].fillna(0) + tti24["art_dvmt_k"].fillna(0)
    tti23["tot_fwy_art_dvmt"] = tti23["fwy_dvmt_k"].fillna(0) + tti23["art_dvmt_k"].fillna(0)

    print("\n  --- Texas A&M TTI 2025 UMR Cross-Section (2024 clean n=492 & 101-area CO2/VMT) ---")
    tti_rows = []
    for yr_lbl, tdf in [("TTI_2024_clean", tti24), ("TTI_2023_clean", tti23)]:
        for col, mname in [
            ("auto_commuters", "Auto_Commuters"),
            ("tot_fwy_art_dvmt", "Fwy_plus_Art_DVMT"),
            ("fwy_dvmt_k", "Freeway_DVMT"),
            ("art_dvmt_k", "Arterial_DVMT"),
            ("annual_delay_khrs", "Annual_Congestion_Delay_hrs"),
            ("excess_fuel_kgal", "Excess_Fuel_Congestion"),
            ("excess_co2_tons", "Excess_CO2_Congestion"),
            ("total_co2_tons", "Total_Travel_CO2"),
            ("travel_time_index", "Travel_Time_Index"),
        ]:
            sub = tdf[(tdf["pop"] > 0) & (tdf[col] > 0)].dropna(subset=["pop", col])
            ols = se.fit_power_law_ols_and_curvature(sub["pop"], sub[col])
            leit = se.leitao_mle_suite(sub["pop"], sub[col])
            tti_rows.append({
                "panel": yr_lbl, "metric": mname, "n": int(len(sub)),
                "ols_beta": ols["beta"], "ols_se_hc3": ols["se_hc3"], "ols_r2": ols["r2"],
                "leitao_beta": leit["LN_free_d"]["beta"], "leitao_se": leit["LN_free_d"]["se_beta"],
                "leitao_delta": leit["LN_free_d"]["delta"],
                "quad_b2": ols["quad_b2"], "quad_p": ols["quad_p_ftest"],
            })
            if yr_lbl == "TTI_2024_clean":
                print(f"    {mname:28s} n={len(sub):3d} | OLS={ols['beta']:.4f}+/-{ols['se_hc3']:.4f} | Leit={leit['LN_free_d']['beta']:.4f} | R2={ols['r2']:.3f}")

    tti_time_rows = []
    for yr in [1985, 1995, 2005, 2015, 2019, 2024]:
        sub = tti101[tti101["year"] == yr].copy()
        sub["tot_dvmt"] = sub["fwy_dvmt_k"].fillna(0) + sub["art_dvmt_k"].fillna(0)
        fd = se.fit_power_law_ols_and_curvature(sub["pop"], sub["annual_delay_khrs"])
        fq = se.fit_power_law_ols_and_curvature(sub["pop"], sub["tot_dvmt"])
        tti_time_rows.append({
            "year": yr, "n": int(len(sub)),
            "beta_DVMT_101": fq["beta"], "se_DVMT": fq["se_hc3"],
            "beta_delay_101": fd["beta"], "se_delay": fd["se_hc3"],
        })
    pd.DataFrame(tti_rows).to_csv(os.path.join(TAB_DIR, "tti_umr_congestion_scaling.csv"), index=False)
    pd.DataFrame(tti_time_rows).to_csv(os.path.join(TAB_DIR, "tti_umr_101_longitudinal.csv"), index=False)
    out["tti_congestion"] = tti_rows
    out["tti_longitudinal"] = tti_time_rows

    # 4b. Assad et al. (2025, RSOS) Tree-Like Urban Water & Sewer Piped Fluid Networks
    print("\n  --- Assad et al. (2025, RSOS) Tree-Like Urban Water & Sewer Networks ---")
    ib_w = pd.read_csv(os.path.join(DATA_DIR, "assad_ibnet_water.csv"))
    ib_s = pd.read_csv(os.path.join(DATA_DIR, "assad_ibnet_sewer.csv"))
    sn_w = pd.read_csv(os.path.join(DATA_DIR, "assad_snis_water_2018.csv"))
    sn_s = pd.read_csv(os.path.join(DATA_DIR, "assad_snis_sewer_2018.csv"))

    pipe_specs = [
        ("IBNET_Water_Len_vs_TotalPop", ib_w, "Total Population", "Water Length"),
        ("IBNET_Water_Len_vs_ServedPop", ib_w, "Served Population", "Water Length"),
        ("IBNET_Water_Len_HighAccess90_vs_Served", ib_w[ib_w["Percent Served"] >= 0.90], "Served Population", "Water Length"),
        ("IBNET_Sewer_Len_vs_TotalPop", ib_s, "Total Population", "Sewer Length"),
        ("IBNET_Sewer_Len_vs_ServedPop", ib_s, "Served Population", "Sewer Length"),
        ("IBNET_Sewer_Len_HighAccess90_vs_Served", ib_s[ib_s["Percent Served"] >= 0.90], "Served Population", "Sewer Length"),
        ("SNIS18_Water_Len_vs_TotalPop", sn_w, "Total Population", "Water Length"),
        ("SNIS18_Water_Len_vs_ServedPop", sn_w, "Served Population", "Water Length"),
        ("SNIS18_Water_Len_HighAccess90_vs_Served", sn_w[sn_w["Percent Served"] >= 0.90], "Served Population", "Water Length"),
        ("SNIS18_Water_VolConsumed_Flux_vs_Served", sn_w, "Served Population", "Water Volume Consumed"),
        ("SNIS18_Water_VolProduced_Flux_vs_Served", sn_w, "Served Population", "Water Volume Produced"),
        ("SNIS18_Water_VolConsumed_vs_TotalPop", sn_w, "Total Population", "Water Volume Consumed"),
        ("SNIS18_Sewer_Len_vs_TotalPop", sn_s, "Total Population", "Sewer Length"),
        ("SNIS18_Sewer_Len_vs_ServedPop", sn_s, "Served Population", "Sewer Length"),
        ("SNIS18_Sewer_Vol_Flux_vs_Served", sn_s, "Served Population", "Sewer Volume"),
        ("SNIS18_Water_FluxPerKmPipe_vs_Served", sn_w.assign(flux_per_km=sn_w["Water Volume Consumed"] / sn_w["Water Length"]), "Served Population", "flux_per_km"),
        ("SNIS18_Water_Len_N50k_vs_Served", sn_w[sn_w["Served Population"] >= 50000], "Served Population", "Water Length"),
        ("SNIS18_Water_VolConsumed_N50k_vs_Served", sn_w[sn_w["Served Population"] >= 50000], "Served Population", "Water Volume Consumed"),
        ("SNIS18_Sewer_Len_N50k_vs_Served", sn_s[sn_s["Served Population"] >= 50000], "Served Population", "Sewer Length"),
        ("IBNET_Water_Len_N50k_vs_Served", ib_w[ib_w["Served Population"] >= 50000], "Served Population", "Water Length"),
    ]
    pipe_rows = []
    for plbl, pdf, xcol, ycol in pipe_specs:
        sub = pdf.dropna(subset=[xcol, ycol]).copy()
        sub = sub[(sub[xcol] > 0) & (sub[ycol] > 0)]
        ols = se.fit_power_law_ols_and_curvature(sub[xcol], sub[ycol])
        leit = se.leitao_mle_suite(sub[xcol], sub[ycol])
        pipe_rows.append({
            "network": plbl, "n": int(len(sub)), "pop_decades": ols["x_decades"],
            "ols_beta": ols["beta"], "ols_se_hc3": ols["se_hc3"], "ols_r2": ols["r2"],
            "leitao_beta": leit["LN_free_d"]["beta"], "leitao_se": leit["LN_free_d"]["se_beta"],
            "leitao_delta": leit["LN_free_d"]["delta"],
        })
    pd.DataFrame(pipe_rows).to_csv(os.path.join(TAB_DIR, "urban_assad_water_sewer.csv"), index=False)
    out["assad_pipes"] = pipe_rows

    # 4b-ii. IBNET within-country fixed-effects with country-clustered CR1 robust SE!
    fe_rows = []
    for lbl, pdf, ycol in [("IBNET_Water_CountryFE", ib_w, "Water Length"), ("IBNET_Sewer_CountryFE", ib_s, "Sewer Length")]:
        sub = pdf.dropna(subset=["Served Population", ycol]).copy()
        sub = sub[(sub["Served Population"] > 0) & (sub[ycol] > 0)]
        cnts = sub["Country"].value_counts()
        keep = cnts[cnts >= 5].index
        sub = sub[sub["Country"].isin(keep)].copy()
        sub["lx"] = np.log(sub["Served Population"])
        sub["ly"] = np.log(sub[ycol])
        sub["lx_dm"] = sub["lx"] - sub.groupby("Country")["lx"].transform("mean")
        sub["ly_dm"] = sub["ly"] - sub.groupby("Country")["ly"].transform("mean")
        sxx = float((sub["lx_dm"] ** 2).sum())
        b_fe = float((sub["lx_dm"] * sub["ly_dm"]).sum() / sxx)
        sub["resid"] = sub["ly_dm"] - b_fe * sub["lx_dm"]
        n_obs = len(sub)
        G = len(keep)
        se_iid = math.sqrt(float((sub["resid"] ** 2).sum()) / (n_obs - G - 1) / sxx)
        # Country-clustered CR1 sandwich variance: (G/(G-1)) * ((n-1)/(n-G-1)) * sum_g (sum_{i in g} x_dm_i * e_i)^2 / sxx^2
        score_g = sub.groupby("Country").apply(lambda g: float((g["lx_dm"] * g["resid"]).sum()), include_groups=False)
        var_cr1 = (G / (G - 1.0)) * ((n_obs - 1.0) / (n_obs - G - 1.0)) * float((score_g ** 2).sum()) / (sxx ** 2)
        se_cr1 = math.sqrt(var_cr1)
        fe_rows.append({"network": lbl, "n": int(n_obs), "n_countries": int(G),
                        "beta_country_fe": b_fe, "se_iid": se_iid, "se_cluster_cr1": se_cr1})
        print(f"    {lbl:25s}: n={n_obs}, G={G} | beta_FE={b_fe:.4f} +/- {se_cr1:.4f} (CR1 cluster SE; iid={se_iid:.4f})")
    out["ibnet_country_fe"] = fe_rows

    # 4b-iii. Exact 1-to-1 Matched FHWA 2022 x TTI 2024 x ACS 2017-2021 (clean n=490):
    # Commuter-Proxy Sensitivity, Conditional Spanning-Tree Bound, Traffic Load & Relative Congestion
    ua22_clean = pd.read_csv(os.path.join(DATA_DIR, "fhwa_ua_2022.csv"))
    ua22_clean = ua22_clean[~ua22_clean["ua_name"].isin(IL_SPLIT_FHWA)].copy()
    mt = match_fhwa_tti_exact(ua22_clean, tti24)
    assert len(mt) == 490, f"Expected 490 clean 1-to-1 FHWA-TTI matches, got {len(mt)}"
    acs21 = pd.read_csv(os.path.join(DATA_DIR, "census_acs2021_ua_commute_housing.csv"))
    mt = mt.merge(acs21.drop(columns=["UACE10"]), on="ua_name", how="inner")
    assert len(mt) == 490, f"Expected 490 clean 1-to-1 FHWA-TTI-ACS matches, got {len(mt)}"

    p_fhwa = mt["pop_fhwa"].to_numpy(dtype=float)
    p_tti = mt["pop_tti"].to_numpy(dtype=float)
    p_acs = mt["pop_acs21"].to_numpy(dtype=float)
    st_mt = mt["primary_state"].to_numpy()
    area_arr = mt["land_area_sqmi"].to_numpy(dtype=float)
    dvmt_arr = mt["dvmt_total"].to_numpy(dtype=float)
    lane_arr = mt["lane_mi_state_class"].to_numpy(dtype=float)
    lane_up_arr = mt["lane_mi_upper_widen"].to_numpy(dtype=float)
    road_arr = mt["mi_total"].to_numpy(dtype=float)
    q_tti_arr = mt["auto_commuters"].to_numpy(dtype=float)
    q_acs_auto_arr = mt["commuters_auto"].to_numpy(dtype=float)
    q_acs_all_arr = mt["commuters_all"].to_numpy(dtype=float)
    tti_idx_arr = mt["travel_time_index"].to_numpy(dtype=float)

    lnN = np.log(p_fhwa)
    lnN_tti = np.log(p_tti)
    lnA = np.log(area_arr)
    lnL_road = np.log(road_arr)
    lnQ_dvmt = np.log(dvmt_arr)  # Daily vehicle-miles traveled (service work / load numerator)
    lnL_lane = np.log(lane_arr)
    lnL_lane_up = np.log(lane_up_arr)
    lnQ_comm_tti = np.log(q_tti_arr)  # TTI modeled auto-commuter proxy
    lnQ_comm_acs_auto = np.log(q_acs_auto_arr)  # Census ACS surveyed auto-commuter proxy
    lnQ_comm_acs_all = np.log(q_acs_all_arr)  # Census ACS all-mode commuter proxy
    lnDelay = np.log(mt["annual_delay_khrs"].to_numpy(dtype=float))
    lnTTI = np.log(tti_idx_arr)

    # 0. Commuter proxies for delivered trip flux & commuters per lane (Test A proxies)
    reg_comm_tti_fhwa = se.ols_hc3(np.column_stack([np.ones(len(mt)), lnN]), lnQ_comm_tti)
    leit_comm_tti_fhwa = se.leitao_mle_suite(p_fhwa, q_tti_arr)
    reg_comm_acs_auto_fhwa = se.ols_hc3(np.column_stack([np.ones(len(mt)), lnN]), lnQ_comm_acs_auto)
    leit_comm_acs_auto_fhwa = se.leitao_mle_suite(p_fhwa, q_acs_auto_arr)
    reg_comm_acs_all_fhwa = se.ols_hc3(np.column_stack([np.ones(len(mt)), lnN]), lnQ_comm_acs_all)

    reg_comm_tti_per_lane = se.ols_hc3(np.column_stack([np.ones(len(mt)), lnN]), lnQ_comm_tti - lnL_lane)
    leit_comm_tti_per_lane = se.leitao_mle_suite(p_fhwa, q_tti_arr / lane_arr)
    reg_comm_tti_per_lane_tti = se.ols_hc3(np.column_stack([np.ones(len(mt)), lnN_tti]), lnQ_comm_tti - lnL_lane)
    reg_comm_tti_per_lane_up = se.ols_hc3(np.column_stack([np.ones(len(mt)), lnN]), lnQ_comm_tti - lnL_lane_up)
    reg_comm_tti_per_road = se.ols_hc3(np.column_stack([np.ones(len(mt)), lnN]), lnQ_comm_tti - lnL_road)
    reg_comm_acs_auto_per_lane = se.ols_hc3(np.column_stack([np.ones(len(mt)), lnN]), lnQ_comm_acs_auto - lnL_lane)
    leit_comm_acs_auto_per_lane = se.leitao_mle_suite(p_fhwa, q_acs_auto_arr / lane_arr)
    reg_comm_acs_auto_per_lane_up = se.ols_hc3(np.column_stack([np.ones(len(mt)), lnN]), lnQ_comm_acs_auto - lnL_lane_up)
    reg_comm_acs_all_per_lane = se.ols_hc3(np.column_stack([np.ones(len(mt)), lnN]), lnQ_comm_acs_all - lnL_lane)
    reg_comm_acs_all_per_lane_up = se.ols_hc3(np.column_stack([np.ones(len(mt)), lnN]), lnQ_comm_acs_all - lnL_lane_up)

    reg_F_per_lane_up = se.ols_hc3(np.column_stack([np.ones(len(mt)), lnN]), lnQ_dvmt - lnL_lane_up)
    # TTI Travel Time Index: peak-to-free-flow travel-time ratio (relative peak congestion only)
    reg_tti_rel_cong = se.ols_hc3(np.column_stack([np.ones(len(mt)), lnN]), lnTTI)
    # Transit-mode-share / TTI modeling check: Auto_Commuters / pop_tti & TTI / ACS auto ratio
    reg_ac_share = se.ols_hc3(np.column_stack([np.ones(len(mt)), lnN_tti]), lnQ_comm_tti - lnN_tti)
    reg_tti_over_acs_auto = se.ols_hc3(np.column_stack([np.ones(len(mt)), lnN]), lnQ_comm_tti - lnQ_comm_acs_auto)
    mt_no10 = mt.sort_values("pop_fhwa", ascending=False).iloc[10:]
    reg_comm_tti_per_lane_no10 = se.ols_hc3(
        np.column_stack([np.ones(len(mt_no10)), np.log(mt_no10["pop_fhwa"].to_numpy())]),
        np.log(mt_no10["auto_commuters"].to_numpy()) - np.log(mt_no10["lane_mi_state_class"].to_numpy()),
    )

    # 1. Direct daily traffic load per lane: paired ln(DVMT / L_lane) ~ ln N (Test B)
    reg_banavar_F = se.ols_hc3(np.column_stack([np.ones(len(mt)), lnN]), lnQ_dvmt - lnL_lane)
    # 2. Conditional centralized spanning-tree constant-load bound evaluated with road-mode auto-commuter proxies:
    #    conditional on Q_trips / Q_comm ~ N^0, centralized spanning requires ln(Q_comm * sqrt(A) / L_lane) <= const
    reg_cond_bound_tti = se.ols_hc3(np.column_stack([np.ones(len(mt)), lnN]), lnQ_comm_tti + 0.5 * lnA - lnL_lane)
    reg_cond_bound_acs_auto = se.ols_hc3(np.column_stack([np.ones(len(mt)), lnN]), lnQ_comm_acs_auto + 0.5 * lnA - lnL_lane)
    # 3. DVMT per auto commuter proxy sensitivity (same 490 UAs, FHWA pop): TTI (+0.0643) vs ACS auto (-0.0055).
    #    Because this ratio is a proxy sensitive to the commuter definition, we do not claim a measured routing exponent tau_trip.
    reg_dvmt_per_tti = se.ols_hc3(np.column_stack([np.ones(len(mt)), lnN]), lnQ_dvmt - lnQ_comm_tti)
    leit_dvmt_per_tti = se.leitao_mle_suite(p_fhwa, dvmt_arr / q_tti_arr)
    reg_dvmt_per_acs_auto = se.ols_hc3(np.column_stack([np.ones(len(mt)), lnN]), lnQ_dvmt - lnQ_comm_acs_auto)
    leit_dvmt_per_acs_auto = se.leitao_mle_suite(p_fhwa, dvmt_arr / q_acs_auto_arr)
    reg_dvmt_per_tti_over_sqrtA = se.ols_hc3(np.column_stack([np.ones(len(mt)), lnN]), lnQ_dvmt - lnQ_comm_tti - 0.5 * lnA)
    reg_dvmt_per_acs_auto_over_sqrtA = se.ols_hc3(np.column_stack([np.ones(len(mt)), lnN]), lnQ_dvmt - lnQ_comm_acs_auto - 0.5 * lnA)
    mt_nopr = mt[mt["primary_state"] != "PR"]
    reg_tti_over_acs_auto_nopr = se.ols_hc3(
        np.column_stack([np.ones(len(mt_nopr)), np.log(mt_nopr["pop_fhwa"].to_numpy(dtype=float))]),
        np.log(mt_nopr["auto_commuters"].to_numpy(dtype=float)) - np.log(mt_nopr["commuters_auto"].to_numpy(dtype=float)),
    )

    # 3b. Root-cause decomposition of TTI vs ACS auto commuter divergence (-0.0699):
    #     TTI splits areas into area_group=101 (directly studied, med Auto_Commuters/pop=0.474)
    #     vs area_group=393 ("Other", med Auto_Commuters/pop=0.542), creating a discrete downward tier jump.
    is_tti101 = (mt["area_group"].astype(int) == 101).to_numpy(dtype=float)
    reg_tti_pop_tier = se.ols_hc3(np.column_stack([np.ones(len(mt)), lnN, is_tti101]), lnQ_comm_tti - lnN_tti)
    reg_tti_acs_tier = se.ols_hc3(np.column_stack([np.ones(len(mt)), lnN, is_tti101]), lnQ_comm_tti - lnQ_comm_acs_auto)
    mt101 = mt[mt["area_group"].astype(int) == 101].copy()
    mt393 = mt[mt["area_group"].astype(int) != 101].copy()

    # Build comprehensive commuter-proxy sensitivity table on the exact same 490 UAs (+ TTI 101/393 tier splits)
    # Note: Test B road-DVMT and spanning-tree bound rows use strictly road-mode auto commuters (TTI & ACS auto)
    # to avoid mixing non-road transit/active commuters with road vehicle-miles.
    proxy_specs = [
        ("TTI_AutoCommuters_vs_PopFHWA", p_fhwa, q_tti_arr, st_mt),
        ("ACS_AutoCommuters_vs_PopFHWA", p_fhwa, q_acs_auto_arr, st_mt),
        ("ACS_AllCommuters_vs_PopFHWA", p_fhwa, q_acs_all_arr, st_mt),
        ("ACS_AutoCommuters_vs_PopACS21", p_acs, q_acs_auto_arr, st_mt),
        ("ACS_AllCommuters_vs_PopACS21", p_acs, q_acs_all_arr, st_mt),
        ("ACS_Workers_per_PopACS21", p_acs, mt["workers_all"].to_numpy(dtype=float) / p_acs, st_mt),
        ("ACS_Auto_per_PopACS21", p_acs, q_acs_auto_arr / p_acs, st_mt),
        ("TTI_Auto_per_PopTTI", p_tti, q_tti_arr / p_tti, st_mt),
        ("TTI_over_ACS_Auto_Ratio_vs_PopFHWA", p_fhwa, q_tti_arr / q_acs_auto_arr, st_mt),
        ("TTI101_TTI_over_ACS_Auto_vs_PopFHWA", mt101["pop_fhwa"].to_numpy(dtype=float), mt101["auto_commuters"].to_numpy(dtype=float) / mt101["commuters_auto"].to_numpy(dtype=float), mt101["primary_state"].to_numpy()),
        ("TTI393_TTI_over_ACS_Auto_vs_PopFHWA", mt393["pop_fhwa"].to_numpy(dtype=float), mt393["auto_commuters"].to_numpy(dtype=float) / mt393["commuters_auto"].to_numpy(dtype=float), mt393["primary_state"].to_numpy()),
        ("TTI_Auto_over_Lane_vs_PopFHWA", p_fhwa, q_tti_arr / lane_arr, st_mt),
        ("TTI_Auto_over_LaneUp_vs_PopFHWA", p_fhwa, q_tti_arr / lane_up_arr, st_mt),
        ("ACS_Auto_over_Lane_vs_PopFHWA", p_fhwa, q_acs_auto_arr / lane_arr, st_mt),
        ("ACS_Auto_over_LaneUp_vs_PopFHWA", p_fhwa, q_acs_auto_arr / lane_up_arr, st_mt),
        ("ACS_All_over_Lane_vs_PopFHWA", p_fhwa, q_acs_all_arr / lane_arr, st_mt),
        ("ACS_All_over_LaneUp_vs_PopFHWA", p_fhwa, q_acs_all_arr / lane_up_arr, st_mt),
        ("ACS_Auto_over_Lane_vs_PopACS21", p_acs, q_acs_auto_arr / lane_arr, st_mt),
        ("ACS_All_over_Lane_vs_PopACS21", p_acs, q_acs_all_arr / lane_arr, st_mt),
        ("CondBound_TTI_Auto_vs_PopFHWA", p_fhwa, q_tti_arr * np.sqrt(area_arr) / lane_arr, st_mt),
        ("CondBound_TTI_Auto_LaneUp_vs_PopFHWA", p_fhwa, q_tti_arr * np.sqrt(area_arr) / lane_up_arr, st_mt),
        ("CondBound_ACS_Auto_vs_PopFHWA", p_fhwa, q_acs_auto_arr * np.sqrt(area_arr) / lane_arr, st_mt),
        ("CondBound_ACS_Auto_LaneUp_vs_PopFHWA", p_fhwa, q_acs_auto_arr * np.sqrt(area_arr) / lane_up_arr, st_mt),
        ("CondBound_ACS_Auto_vs_PopACS21", p_acs, q_acs_auto_arr * np.sqrt(area_arr) / lane_arr, st_mt),
        ("DVMT_per_TTI_Auto_vs_PopFHWA", p_fhwa, dvmt_arr / q_tti_arr, st_mt),
        ("DVMT_per_ACS_Auto_vs_PopFHWA", p_fhwa, dvmt_arr / q_acs_auto_arr, st_mt),
        ("DVMT_per_TTI_Auto_vs_PopTTI", p_tti, dvmt_arr / q_tti_arr, st_mt),
        ("DVMT_per_ACS_Auto_vs_PopACS21", p_acs, dvmt_arr / q_acs_auto_arr, st_mt),
        ("DVMT_per_TTI_Auto_vs_BuiltAreaA", area_arr, dvmt_arr / q_tti_arr, st_mt),
        ("DVMT_per_ACS_Auto_vs_BuiltAreaA", area_arr, dvmt_arr / q_acs_auto_arr, st_mt),
        ("TTI101_DVMT_per_TTI_Auto_vs_PopFHWA", mt101["pop_fhwa"].to_numpy(dtype=float), mt101["dvmt_total"].to_numpy(dtype=float) / mt101["auto_commuters"].to_numpy(dtype=float), mt101["primary_state"].to_numpy()),
        ("TTI101_DVMT_per_ACS_Auto_vs_PopFHWA", mt101["pop_fhwa"].to_numpy(dtype=float), mt101["dvmt_total"].to_numpy(dtype=float) / mt101["commuters_auto"].to_numpy(dtype=float), mt101["primary_state"].to_numpy()),
        ("TTI393_DVMT_per_TTI_Auto_vs_PopFHWA", mt393["pop_fhwa"].to_numpy(dtype=float), mt393["dvmt_total"].to_numpy(dtype=float) / mt393["auto_commuters"].to_numpy(dtype=float), mt393["primary_state"].to_numpy()),
        ("TTI393_DVMT_per_ACS_Auto_vs_PopFHWA", mt393["pop_fhwa"].to_numpy(dtype=float), mt393["dvmt_total"].to_numpy(dtype=float) / mt393["commuters_auto"].to_numpy(dtype=float), mt393["primary_state"].to_numpy()),
        ("DVMT_per_TTI_Auto_over_sqrtA_vs_PopFHWA", p_fhwa, (dvmt_arr / q_tti_arr) / np.sqrt(area_arr), st_mt),
        ("DVMT_per_ACS_Auto_over_sqrtA_vs_PopFHWA", p_fhwa, (dvmt_arr / q_acs_auto_arr) / np.sqrt(area_arr), st_mt),
        ("DVMT_over_Lane_Load_vs_PopFHWA", p_fhwa, dvmt_arr / lane_arr, st_mt),
        ("DVMT_over_LaneUp_Load_vs_PopFHWA", p_fhwa, dvmt_arr / lane_up_arr, st_mt),
        ("Travel_Time_Index_RelCong_vs_PopFHWA", p_fhwa, tti_idx_arr, st_mt),
    ]
    proxy_rows = []
    for plbl, xarr, yarr, garr in proxy_specs:
        o = se.fit_power_law_ols_and_curvature(xarr, yarr)
        c = se.ols_cluster_cr1(np.log(xarr), np.log(yarr), garr)
        l = se.leitao_mle_suite(xarr, yarr)["LN_free_d"]
        proxy_rows.append({
            "metric": plbl, "n": int(len(xarr)),
            "ols_beta": float(o["beta"]), "ols_se_hc3": float(o["se_hc3"]),
            "ols_se_state_cr1": float(c["se_cluster_cr1"]),
            "ols_z_hc3": float(o["beta"] / o["se_hc3"]),
            "ols_r2": float(o["r2"]),
            "leitao_beta": float(l["beta"]), "leitao_se": float(l["se_beta"]),
        })
    pd.DataFrame(proxy_rows).to_csv(os.path.join(TAB_DIR, "urban_commuter_proxy_sensitivity.csv"), index=False)
    out["commuter_proxy_sensitivity"] = proxy_rows

    # Bettencourt (2013) Table 1 internal D=2 identity check (directly comparable centerline vs lane-miles,
    # without conflating built-up area with circumscribing area):
    # Table 1 gives lambda = 2/(2+H) and nu = 1 - H/(2(2+H)) = (1 + lambda)/2 for all H.
    reg_bett_nu_lam_sc = se.ols_hc3(np.column_stack([np.ones(len(mt)), lnN]), lnL_lane - 0.5 * (lnL_road + lnN))
    reg_bett_nu_lam_up = se.ols_hc3(np.column_stack([np.ones(len(mt)), lnN]), lnL_lane_up - 0.5 * (lnL_road + lnN))

    # 4. Matched congestion-load regressions (n=490 all; n_fwy5 for direct freeway ADT/lane)
    y_del_q = lnDelay - lnQ_dvmt
    x_load = np.log(mt["dvmt_total"].to_numpy() * 1000.0 / mt["lane_mi_state_class"].to_numpy())
    reg_load = se.ols_hc3(np.column_stack([np.ones(len(mt)), x_load]), y_del_q)
    reg_ql = se.ols_hc3(np.column_stack([np.ones(len(mt)), lnQ_dvmt, lnL_lane]), lnDelay)

    mt_fw = mt[(mt["adt_per_fwy_lane"] > 0) & (mt["mi_fwy"] >= 5.0)].dropna(subset=["adt_per_fwy_lane"]).copy()
    reg_fw = se.ols_hc3(
        np.column_stack([np.ones(len(mt_fw)), np.log(mt_fw["adt_per_fwy_lane"].to_numpy())]),
        np.log(mt_fw["annual_delay_khrs"].to_numpy() / mt_fw["dvmt_total"].to_numpy()),
    )
    reg_fw_N = se.ols_hc3(
        np.column_stack([np.ones(len(mt_fw)), np.log(mt_fw["adt_per_fwy_lane"].to_numpy()), np.log(mt_fw["pop_fhwa"].to_numpy())]),
        np.log(mt_fw["annual_delay_khrs"].to_numpy() / mt_fw["dvmt_total"].to_numpy()),
    )

    # 5. Outlier robustness (clean UA22 n=490 drop top-5, Theil-Sen; Koko Theil-Sen & trimmed)
    ua_no_top5 = ua22_clean.sort_values("pop", ascending=False).iloc[5:]
    f_no_top5 = se.fit_power_law_ols_and_curvature(ua_no_top5["pop"], ua_no_top5["lane_mi_state_class"])
    ts_ua = stats.theilslopes(np.log(ua22_clean["lane_mi_state_class"]), np.log(ua22_clean["pop"]))
    koko = pd.read_csv(os.path.join(DATA_DIR, "bio_kolokotrones2010.csv"))
    ts_bio = stats.theilslopes(np.log(koko["bmr_W"]), np.log(koko["mass_g"]))
    koko_trim = koko[(koko["mass_g"] >= koko["mass_g"].quantile(0.05)) & (koko["mass_g"] <= koko["mass_g"].quantile(0.95))]
    f_bio_trim = se.fit_power_law_ols_and_curvature(koko_trim["mass_g"], koko_trim["bmr_W"])

    out["matched_congestion_and_robustness"] = {
        "n_matched_fhwa_tti_acs_clean": int(len(mt)),
        "beta_commuters_tti_vs_pop_fhwa": float(reg_comm_tti_fhwa["beta"][1]),
        "se_commuters_tti_hc3": float(reg_comm_tti_fhwa["se_hc3"][1]),
        "leitao_commuters_tti_vs_pop_fhwa": float(leit_comm_tti_fhwa["LN_free_d"]["beta"]),
        "beta_commuters_acs_auto_vs_pop_fhwa": float(reg_comm_acs_auto_fhwa["beta"][1]),
        "se_commuters_acs_auto_hc3": float(reg_comm_acs_auto_fhwa["se_hc3"][1]),
        "leitao_commuters_acs_auto_vs_pop_fhwa": float(leit_comm_acs_auto_fhwa["LN_free_d"]["beta"]),
        "beta_commuters_acs_all_vs_pop_fhwa": float(reg_comm_acs_all_fhwa["beta"][1]),
        "se_commuters_acs_all_hc3": float(reg_comm_acs_all_fhwa["se_hc3"][1]),
        "beta_tti_over_acs_auto_ratio_vs_pop_fhwa": float(reg_tti_over_acs_auto["beta"][1]),
        "se_tti_over_acs_auto_ratio_hc3": float(reg_tti_over_acs_auto["se_hc3"][1]),
        "beta_tti_over_acs_auto_ratio_excl_pr": float(reg_tti_over_acs_auto_nopr["beta"][1]),
        "se_tti_over_acs_auto_ratio_excl_pr_hc3": float(reg_tti_over_acs_auto_nopr["se_hc3"][1]),
        "tti_tier101_jump_on_ac_per_pop": float(reg_tti_pop_tier["beta"][2]),
        "se_tti_tier101_jump_on_ac_per_pop": float(reg_tti_pop_tier["se_hc3"][2]),
        "t_tti_tier101_jump_on_ac_per_pop": float(reg_tti_pop_tier["beta"][2] / reg_tti_pop_tier["se_hc3"][2]),
        "tti_tier101_jump_on_tti_over_acs": float(reg_tti_acs_tier["beta"][2]),
        "se_tti_tier101_jump_on_tti_over_acs": float(reg_tti_acs_tier["se_hc3"][2]),
        "t_tti_tier101_jump_on_tti_over_acs": float(reg_tti_acs_tier["beta"][2] / reg_tti_acs_tier["se_hc3"][2]),
        "beta_tti_over_acs_within_tier": float(reg_tti_acs_tier["beta"][1]),
        "se_tti_over_acs_within_tier": float(reg_tti_acs_tier["se_hc3"][1]),
        "t_tti_over_acs_within_tier": float(reg_tti_acs_tier["beta"][1] / reg_tti_acs_tier["se_hc3"][1]),
        "med_tti_ac_per_pop_393": float((mt393["auto_commuters"] / mt393["pop_tti"]).median()),
        "med_tti_ac_per_pop_101": float((mt101["auto_commuters"] / mt101["pop_tti"]).median()),
        "paired_commuters_tti_per_lane": float(reg_comm_tti_per_lane["beta"][1]),
        "se_commuters_tti_per_lane_hc3": float(reg_comm_tti_per_lane["se_hc3"][1]),
        "z_commuters_tti_per_lane": float(reg_comm_tti_per_lane["beta"][1] / reg_comm_tti_per_lane["se_hc3"][1]),
        "leitao_commuters_tti_per_lane": float(leit_comm_tti_per_lane["LN_free_d"]["beta"]),
        "se_leitao_commuters_tti_per_lane": float(leit_comm_tti_per_lane["LN_free_d"]["se_beta"]),
        "paired_commuters_tti_per_lane_vs_pop_tti": float(reg_comm_tti_per_lane_tti["beta"][1]),
        "se_commuters_tti_per_lane_vs_pop_tti": float(reg_comm_tti_per_lane_tti["se_hc3"][1]),
        "paired_commuters_tti_per_lane_upper_widen": float(reg_comm_tti_per_lane_up["beta"][1]),
        "se_commuters_tti_per_lane_upper_widen": float(reg_comm_tti_per_lane_up["se_hc3"][1]),
        "z_commuters_tti_per_lane_upper_widen": float(reg_comm_tti_per_lane_up["beta"][1] / reg_comm_tti_per_lane_up["se_hc3"][1]),
        "paired_commuters_tti_per_centerline": float(reg_comm_tti_per_road["beta"][1]),
        "se_commuters_tti_per_centerline_hc3": float(reg_comm_tti_per_road["se_hc3"][1]),
        "paired_commuters_acs_auto_per_lane_vs_pop_fhwa": float(reg_comm_acs_auto_per_lane["beta"][1]),
        "se_commuters_acs_auto_per_lane_hc3": float(reg_comm_acs_auto_per_lane["se_hc3"][1]),
        "z_commuters_acs_auto_per_lane": float(reg_comm_acs_auto_per_lane["beta"][1] / reg_comm_acs_auto_per_lane["se_hc3"][1]),
        "leitao_commuters_acs_auto_per_lane": float(leit_comm_acs_auto_per_lane["LN_free_d"]["beta"]),
        "paired_commuters_acs_auto_per_lane_upper_widen": float(reg_comm_acs_auto_per_lane_up["beta"][1]),
        "se_commuters_acs_auto_per_lane_upper_widen": float(reg_comm_acs_auto_per_lane_up["se_hc3"][1]),
        "paired_commuters_acs_all_per_lane_vs_pop_fhwa": float(reg_comm_acs_all_per_lane["beta"][1]),
        "se_commuters_acs_all_per_lane_hc3": float(reg_comm_acs_all_per_lane["se_hc3"][1]),
        "paired_commuters_acs_all_per_lane_upper_widen": float(reg_comm_acs_all_per_lane_up["beta"][1]),
        "paired_F_dvmt_per_lane_upper_widen": float(reg_F_per_lane_up["beta"][1]),
        "se_F_dvmt_per_lane_upper_widen": float(reg_F_per_lane_up["se_hc3"][1]),
        "z_F_dvmt_per_lane_upper_widen": float(reg_F_per_lane_up["beta"][1] / reg_F_per_lane_up["se_hc3"][1]),
        "beta_auto_commuter_share_vs_pop_tti": float(reg_ac_share["beta"][1]),
        "se_auto_commuter_share_hc3": float(reg_ac_share["se_hc3"][1]),
        "paired_commuters_tti_per_lane_excl_top10": float(reg_comm_tti_per_lane_no10["beta"][1]),
        "se_commuters_tti_per_lane_excl_top10": float(reg_comm_tti_per_lane_no10["se_hc3"][1]),
        "beta_tti_travel_time_index_rel_cong_vs_pop_fhwa": float(reg_tti_rel_cong["beta"][1]),
        "se_tti_travel_time_index_hc3": float(reg_tti_rel_cong["se_hc3"][1]),
        "z_tti_travel_time_index": float(reg_tti_rel_cong["beta"][1] / reg_tti_rel_cong["se_hc3"][1]),
        "dvmt_load_per_lane_paired": float(reg_banavar_F["beta"][1]),
        "dvmt_load_per_lane_se_hc3": float(reg_banavar_F["se_hc3"][1]),
        "dvmt_load_per_lane_z": float(reg_banavar_F["beta"][1] / reg_banavar_F["se_hc3"][1]),
        "conditional_centralized_bound_excess_tti": float(reg_cond_bound_tti["beta"][1]),
        "conditional_centralized_bound_excess_tti_se": float(reg_cond_bound_tti["se_hc3"][1]),
        "conditional_centralized_bound_excess_tti_z": float(reg_cond_bound_tti["beta"][1] / reg_cond_bound_tti["se_hc3"][1]),
        "conditional_centralized_bound_excess_acs_auto": float(reg_cond_bound_acs_auto["beta"][1]),
        "conditional_centralized_bound_excess_acs_auto_se": float(reg_cond_bound_acs_auto["se_hc3"][1]),
        "conditional_centralized_bound_excess_acs_auto_z": float(reg_cond_bound_acs_auto["beta"][1] / reg_cond_bound_acs_auto["se_hc3"][1]),
        "beta_dvmt_per_tti_auto_commuter_vs_pop_fhwa": float(reg_dvmt_per_tti["beta"][1]),
        "se_dvmt_per_tti_auto_commuter_hc3": float(reg_dvmt_per_tti["se_hc3"][1]),
        "leitao_dvmt_per_tti_auto_commuter": float(leit_dvmt_per_tti["LN_free_d"]["beta"]),
        "beta_dvmt_per_acs_auto_commuter_vs_pop_fhwa": float(reg_dvmt_per_acs_auto["beta"][1]),
        "se_dvmt_per_acs_auto_commuter_hc3": float(reg_dvmt_per_acs_auto["se_hc3"][1]),
        "leitao_dvmt_per_acs_auto_commuter": float(leit_dvmt_per_acs_auto["LN_free_d"]["beta"]),
        "paired_dvmt_per_tti_over_sqrtA": float(reg_dvmt_per_tti_over_sqrtA["beta"][1]),
        "se_dvmt_per_tti_over_sqrtA": float(reg_dvmt_per_tti_over_sqrtA["se_hc3"][1]),
        "paired_dvmt_per_acs_auto_over_sqrtA": float(reg_dvmt_per_acs_auto_over_sqrtA["beta"][1]),
        "se_dvmt_per_acs_auto_over_sqrtA": float(reg_dvmt_per_acs_auto_over_sqrtA["se_hc3"][1]),
        "gamma_load_all": float(reg_load["beta"][1]), "se_gamma_load_all": float(reg_load["se_hc3"][1]), "r2_load_all": float(reg_load["r2"]),
        "mv_delay_a_Q": float(reg_ql["beta"][1]), "se_a_Q": float(reg_ql["se_hc3"][1]),
        "mv_delay_b_Lane": float(reg_ql["beta"][2]), "se_b_Lane": float(reg_ql["se_hc3"][2]),
        "mv_delay_p_Lane": float(2.0 * stats.t.sf(abs(reg_ql["beta"][2] / reg_ql["se_hc3"][2]), df=len(mt) - 3)),
        "r2_delay_QL": float(reg_ql["r2"]),
        "n_matched_fwy5": int(len(mt_fw)),
        "gamma_fwy_adt_per_lane": float(reg_fw["beta"][1]), "se_gamma_fwy_adt": float(reg_fw["se_hc3"][1]), "r2_fwy_adt": float(reg_fw["r2"]),
        "gamma_fwy_adt_ctrl_N": float(reg_fw_N["beta"][1]), "se_gamma_fwy_ctrl_N": float(reg_fw_N["se_hc3"][1]),
        "t_fwy_adt_ctrl_N": float(reg_fw_N["beta"][1] / reg_fw_N["se_hc3"][1]),
        "eta_N_ctrl_fwy": float(reg_fw_N["beta"][2]), "se_eta_N_ctrl_fwy": float(reg_fw_N["se_hc3"][2]), "r2_fwy_adt_N": float(reg_fw_N["r2"]),
        "ua22_lane_drop_top5_beta": float(f_no_top5["beta"]), "ua22_lane_drop_top5_se": float(f_no_top5["se_hc3"]),
        "ua22_lane_theilsen": float(ts_ua.slope),
        "bio_koko_theilsen": float(ts_bio.slope),
        "bio_koko_trim5_95_ols": float(f_bio_trim["beta"]), "bio_koko_trim5_95_se": float(f_bio_trim["se_hc3"]),
    }
    print("\n  --- Exact 1-to-1 Matched FHWA22 x TTI24 x ACS21 (n=490) Proxy Sensitivity & Congestion ---")
    for k, v in out["matched_congestion_and_robustness"].items():
        print(f"    {k:50s}: {v}")

    # 4c. Formal Summary of Prior Reproductions & Mechanistic Model Tests (clean n=490)
    d22 = {r["delineation"]: r for r in urb_out["boundary_delineations"]}["US_UA_2022_Clean490"]
    obs22 = {r["metric"]: r for r in urb_out["fhwa2022_observables"]}
    tti24_map = {r["metric"]: r for r in out["tti_congestion"] if r["panel"] == "TTI_2024_clean"}

    prior_rows = [
        {
            "observable": "Built-up UA land area A",
            "prior_source": "Louf & Barthelemy (2014, arXiv:1401.8200, Table 1/2; 2010 Census n=3540)",
            "prior_beta": 0.853, "prior_uncert": "0.011 (r2=0.93)",
            "our_n": obs22["UA22_Net_Land_Area_sqmi"]["n"],
            "our_ols_beta": obs22["UA22_Net_Land_Area_sqmi"]["ols_beta"],
            "our_ols_se_hc3": obs22["UA22_Net_Land_Area_sqmi"]["ols_se_hc3"],
            "our_ols_r2": obs22["UA22_Net_Land_Area_sqmi"]["ols_r2"],
            "our_leitao_beta": obs22["UA22_Net_Land_Area_sqmi"]["leitao_ln_free_beta"],
            "our_leitao_se": obs22["UA22_Net_Land_Area_sqmi"]["leitao_ln_free_se"],
        },
        {
            "observable": "Total road lane-miles L_lane",
            "prior_source": "Bettencourt (2013, Science 340:1438, Fig. 1A; 2006 FHWA n=415)",
            "prior_beta": 0.849, "prior_uncert": "0.038 (95% CI, R2=0.65)",
            "our_n": obs22["UA22_LaneMiles_StateClass"]["n"],
            "our_ols_beta": obs22["UA22_LaneMiles_StateClass"]["ols_beta"],
            "our_ols_se_hc3": obs22["UA22_LaneMiles_StateClass"]["ols_se_hc3"],
            "our_ols_r2": obs22["UA22_LaneMiles_StateClass"]["ols_r2"],
            "our_leitao_beta": obs22["UA22_LaneMiles_StateClass"]["leitao_ln_free_beta"],
            "our_leitao_se": obs22["UA22_LaneMiles_StateClass"]["leitao_ln_free_se"],
        },
        {
            "observable": "Road length / lane-miles L_N",
            "prior_source": "Louf & Barthelemy (2014, Table 1; 2011 FHWA n=441)",
            "prior_beta": 0.86, "prior_uncert": "0.02 (r2=0.92)",
            "our_n": obs22["UA22_Centerline_Miles"]["n"],
            "our_ols_beta": obs22["UA22_Centerline_Miles"]["ols_beta"],
            "our_ols_se_hc3": obs22["UA22_Centerline_Miles"]["ols_se_hc3"],
            "our_ols_r2": obs22["UA22_Centerline_Miles"]["ols_r2"],
            "our_leitao_beta": obs22["UA22_Centerline_Miles"]["leitao_ln_free_beta"],
            "our_leitao_se": obs22["UA22_Centerline_Miles"]["leitao_ln_free_se"],
        },
        {
            "observable": "Road length / sqrt(Area) [naive grid = 0.50]",
            "prior_source": "Louf & Barthelemy (2014, Table 1; 2011 FHWA n=441)",
            "prior_beta": 0.42, "prior_uncert": "0.02 (r2=0.83)",
            "our_n": obs22["UA22_L_road_over_sqrtA"]["n"],
            "our_ols_beta": obs22["UA22_L_road_over_sqrtA"]["ols_beta"],
            "our_ols_se_hc3": obs22["UA22_L_road_over_sqrtA"]["ols_se_hc3"],
            "our_ols_r2": obs22["UA22_L_road_over_sqrtA"]["ols_r2"],
            "our_leitao_beta": obs22["UA22_L_road_over_sqrtA"]["leitao_ln_free_beta"],
            "our_leitao_se": obs22["UA22_L_road_over_sqrtA"]["leitao_ln_free_se"],
        },
        {
            "observable": "Lane-miles / sqrt(Area) [naive grid = 0.50]",
            "prior_source": "Louf & Barthelemy (2014, Table 1; 2011 FHWA n=441)",
            "prior_beta": 0.42, "prior_uncert": "0.02 (r2=0.83)",
            "our_n": obs22["UA22_L_lane_over_sqrtA"]["n"],
            "our_ols_beta": obs22["UA22_L_lane_over_sqrtA"]["ols_beta"],
            "our_ols_se_hc3": obs22["UA22_L_lane_over_sqrtA"]["ols_se_hc3"],
            "our_ols_r2": obs22["UA22_L_lane_over_sqrtA"]["ols_r2"],
            "our_leitao_beta": obs22["UA22_L_lane_over_sqrtA"]["leitao_ln_free_beta"],
            "our_leitao_se": obs22["UA22_L_lane_over_sqrtA"]["leitao_ln_free_se"],
        },
        {
            "observable": "Total daily vehicle-miles (DVMT / L_tot)",
            "prior_source": "Louf & Barthelemy (2014, Table 2; 2011 FHWA n=441)",
            "prior_beta": 1.03, "prior_uncert": "0.03 (r2=0.95)",
            "our_n": obs22["UA22_Total_DVMT_ServiceWork"]["n"],
            "our_ols_beta": obs22["UA22_Total_DVMT_ServiceWork"]["ols_beta"],
            "our_ols_se_hc3": obs22["UA22_Total_DVMT_ServiceWork"]["ols_se_hc3"],
            "our_ols_r2": obs22["UA22_Total_DVMT_ServiceWork"]["ols_r2"],
            "our_leitao_beta": obs22["UA22_Total_DVMT_ServiceWork"]["leitao_ln_free_beta"],
            "our_leitao_se": obs22["UA22_Total_DVMT_ServiceWork"]["leitao_ln_free_se"],
        },
        {
            "observable": "DVMT / sqrt(Area)",
            "prior_source": "Louf & Barthelemy (2014, Table 1; 2011 FHWA n=441)",
            "prior_beta": 0.60, "prior_uncert": "0.03 (r2=0.90)",
            "our_n": obs22["UA22_DVMT_over_sqrtA"]["n"],
            "our_ols_beta": obs22["UA22_DVMT_over_sqrtA"]["ols_beta"],
            "our_ols_se_hc3": obs22["UA22_DVMT_over_sqrtA"]["ols_se_hc3"],
            "our_ols_r2": obs22["UA22_DVMT_over_sqrtA"]["ols_r2"],
            "our_leitao_beta": obs22["UA22_DVMT_over_sqrtA"]["leitao_ln_free_beta"],
            "our_leitao_se": obs22["UA22_DVMT_over_sqrtA"]["leitao_ln_free_se"],
        },
        {
            "observable": "Annual congestion delay (TTI UMR)",
            "prior_source": "Louf & Barthelemy (2014, Table 2; 2012 TTI n=97)",
            "prior_beta": 1.270, "prior_uncert": "0.067 (r2=0.97)",
            "our_n": tti24_map["Annual_Congestion_Delay_hrs"]["n"],
            "our_ols_beta": tti24_map["Annual_Congestion_Delay_hrs"]["ols_beta"],
            "our_ols_se_hc3": tti24_map["Annual_Congestion_Delay_hrs"]["ols_se_hc3"],
            "our_ols_r2": tti24_map["Annual_Congestion_Delay_hrs"]["ols_r2"],
            "our_leitao_beta": tti24_map["Annual_Congestion_Delay_hrs"]["leitao_beta"],
            "our_leitao_se": tti24_map["Annual_Congestion_Delay_hrs"]["leitao_se"],
        },
        {
            "observable": "Excess congestion CO2 (TTI UMR 101-area)",
            "prior_source": "Louf & Barthelemy (2014, Table 2; 2010 TTI n=101)",
            "prior_beta": 1.262, "prior_uncert": "0.089 (r2=0.94)",
            "our_n": tti24_map["Excess_CO2_Congestion"]["n"],
            "our_ols_beta": tti24_map["Excess_CO2_Congestion"]["ols_beta"],
            "our_ols_se_hc3": tti24_map["Excess_CO2_Congestion"]["ols_se_hc3"],
            "our_ols_r2": tti24_map["Excess_CO2_Congestion"]["ols_r2"],
            "our_leitao_beta": tti24_map["Excess_CO2_Congestion"]["leitao_beta"],
            "our_leitao_se": tti24_map["Excess_CO2_Congestion"]["leitao_se"],
        },
    ]
    pd.DataFrame(prior_rows).to_csv(os.path.join(TAB_DIR, "prior_us_reproduction_comparison.csv"), index=False)
    out["prior_us_reproduction"] = prior_rows

    out["unified_model_tests"] = {
        "UA22_n_clean": d22["n"],
        "UA22_alpha_A_builtup": d22["alpha_area_ols"],
        "UA22_se_alpha_A_builtup": d22["se_area_hc3"],
        "UA22_beta_L_obs": d22["beta_centerline_ols"],
        "UA22_se_beta_L_obs": d22["se_centerline_hc3"],
        "UA22_beta_L_leitao": d22["beta_centerline_leitao"],
        "UA22_beta_L_over_sqrtA_obs": d22["beta_L_over_sqrtA_ols"],
        "UA22_se_L_over_sqrtA_hc3": d22["se_L_over_sqrtA_hc3"],
        "UA22_beta_L_pred_naive_grid": d22["pred_beta_L_naive_grid"],
        "UA22_paired_naive_grid_resid": d22["resid_L_naive_grid"],
        "UA22_paired_naive_grid_se_hc3": d22["paired_grid_se_hc3"],
        "UA22_paired_naive_grid_z": d22["paired_grid_z"],
        "UA22_beta_w_stateclass": d22["beta_w_ols"],
        "UA22_beta_lane_obs": d22["beta_lane_ols"],
        "UA22_beta_lane_leitao": d22["beta_lane_leitao"],
        "UA22_mv_gamma_A": d22["mv_gamma_A"],
        "UA22_mv_se_gamma_A": d22["mv_se_gamma_A"],
        "UA22_mv_gamma_N": d22["mv_gamma_N"],
        "UA22_mv_se_gamma_N": d22["mv_se_gamma_N"],
        "UA22_mv_r2": d22["mv_r2"],
        "UA22_wald_chi2_05_05": d22["wald_chi2_05_05"],
        "UA22_wald_p_05_05": d22["wald_p_05_05"],
        "UA22_L_road_over_A_ols": obs22["UA22_L_road_over_A"]["ols_beta"],
        "UA22_L_road_over_A_se": obs22["UA22_L_road_over_A"]["ols_se_hc3"],
        "bettencourt_table1_lambda_diff_vs_2_3": float(d22["beta_centerline_ols"] - 2.0 / 3.0),
        "bettencourt_table1_lambda_z_vs_2_3": float((d22["beta_centerline_ols"] - 2.0 / 3.0) / d22["se_centerline_hc3"]),
        "bettencourt_table1_generalH_paired_resid_stateclass": float(reg_bett_nu_lam_sc["beta"][1]),
        "bettencourt_table1_generalH_se_stateclass": float(reg_bett_nu_lam_sc["se_hc3"][1]),
        "bettencourt_table1_generalH_z_stateclass": float(reg_bett_nu_lam_sc["beta"][1] / reg_bett_nu_lam_sc["se_hc3"][1]),
        "bettencourt_table1_generalH_paired_resid_upperwiden": float(reg_bett_nu_lam_up["beta"][1]),
        "bettencourt_table1_generalH_se_upperwiden": float(reg_bett_nu_lam_up["se_hc3"][1]),
        "bettencourt_table1_generalH_z_upperwiden": float(reg_bett_nu_lam_up["beta"][1] / reg_bett_nu_lam_up["se_hc3"][1]),
        "UA22_beta_commuters_tti_proxy": out["matched_congestion_and_robustness"]["beta_commuters_tti_vs_pop_fhwa"],
        "UA22_beta_commuters_acs_auto_proxy": out["matched_congestion_and_robustness"]["beta_commuters_acs_auto_vs_pop_fhwa"],
        "UA22_paired_commuters_tti_per_lane": out["matched_congestion_and_robustness"]["paired_commuters_tti_per_lane"],
        "UA22_paired_commuters_tti_per_lane_se": out["matched_congestion_and_robustness"]["se_commuters_tti_per_lane_hc3"],
        "UA22_paired_commuters_tti_per_lane_z": out["matched_congestion_and_robustness"]["z_commuters_tti_per_lane"],
        "UA22_paired_commuters_acs_auto_per_lane": out["matched_congestion_and_robustness"]["paired_commuters_acs_auto_per_lane_vs_pop_fhwa"],
        "UA22_paired_commuters_acs_auto_per_lane_se": out["matched_congestion_and_robustness"]["se_commuters_acs_auto_per_lane_hc3"],
        "UA22_paired_commuters_acs_auto_per_lane_z": out["matched_congestion_and_robustness"]["z_commuters_acs_auto_per_lane"],
        "UA22_beta_DVMT_service_work_obs": d22["beta_dvmt_ols"],
        "UA22_se_DVMT": d22["se_dvmt_hc3"],
        "UA22_DVMT_load_per_lane_paired": d22["paired_load_dvmt_minus_lane"],
        "UA22_DVMT_load_per_lane_se": d22["paired_load_se_hc3"],
        "UA22_DVMT_load_per_lane_z": d22["paired_load_z"],
        "UA22_TTI_rel_congestion_beta": out["matched_congestion_and_robustness"]["beta_tti_travel_time_index_rel_cong_vs_pop_fhwa"],
        "UA22_TTI_rel_congestion_se": out["matched_congestion_and_robustness"]["se_tti_travel_time_index_hc3"],
        "UA22_cond_centralized_bound_excess_tti": out["matched_congestion_and_robustness"]["conditional_centralized_bound_excess_tti"],
        "UA22_cond_centralized_bound_excess_tti_z": out["matched_congestion_and_robustness"]["conditional_centralized_bound_excess_tti_z"],
        "UA22_cond_centralized_bound_excess_acs_auto": out["matched_congestion_and_robustness"]["conditional_centralized_bound_excess_acs_auto"],
        "UA22_cond_centralized_bound_excess_acs_auto_z": out["matched_congestion_and_robustness"]["conditional_centralized_bound_excess_acs_auto_z"],
        "UA22_dvmt_per_tti_auto_vs_pop_fhwa": out["matched_congestion_and_robustness"]["beta_dvmt_per_tti_auto_commuter_vs_pop_fhwa"],
        "UA22_dvmt_per_acs_auto_vs_pop_fhwa": out["matched_congestion_and_robustness"]["beta_dvmt_per_acs_auto_commuter_vs_pop_fhwa"],
    }
    print("\n  --- Unified Transport Model Test Summary (Clean FHWA 2022 UA, n=490) ---")
    for k, v in out["unified_model_tests"].items():
        print(f"    {k:52s}: {v}")

    return out


# =============================================================================
# PART 5: PROPERLY MATCHED BETTENCOURT (2013) TEST WITH TRUE CIRCUMSCRIBING AREAS
# =============================================================================

def analyze_circumscribing_bettencourt() -> Dict:
    print("\n================ PART 5: TRUE CIRCUMSCRIBING-AREA TEST OF BETTENCOURT (2013) ================")
    ua_raw = pd.read_csv(os.path.join(DATA_DIR, "fhwa_ua_2022.csv"))
    ua_geom = pd.read_csv(os.path.join(DATA_DIR, "census_ua2010_circumscribing_areas.csv"))
    ua_m = ua_raw.merge(ua_geom, on="ua_name", how="inner")
    assert len(ua_m) == len(ua_raw), f"Expected {len(ua_raw)} UA geometry matches, got {len(ua_m)}"
    ua_c = ua_m[~ua_m["ua_name"].isin(IL_SPLIT_FHWA)].copy()
    ua_conus = ua_c[~ua_c["primary_state"].isin(["AK", "HI", "PR"])].copy()

    msa_agg = pd.read_csv(os.path.join(DATA_DIR, "us_msa_agg_2022.csv"))
    msa_geom = pd.read_csv(os.path.join(DATA_DIR, "census_msa2010_circumscribing_areas.csv"))
    msa_agg["CBSA_int"] = msa_agg["CBSA"].astype(int)
    msa_geom["CBSA_int"] = msa_geom["CBSA"].astype(int)
    msa_m = msa_agg.merge(msa_geom.drop(columns=["CBSA"]), on="CBSA_int", how="inner")
    assert len(msa_m) == len(msa_agg), f"Expected {len(msa_agg)} MSA geometry matches, got {len(msa_m)}"

    specs = [
        ("UA22_BuiltUp_Area", ua_c, "pop", "land_area_sqmi", "land_area_sqmi", "mi_total", "lane_mi_state_class", "lane_mi_upper_widen"),
        ("UA22_ConvexHull_Full", ua_c, "pop", "hull_area_sqmi", "land_area_sqmi", "mi_total", "lane_mi_state_class", "lane_mi_upper_widen"),
        ("UA22_MinRotatedRect_Full", ua_c, "pop", "mrr_area_sqmi", "land_area_sqmi", "mi_total", "lane_mi_state_class", "lane_mi_upper_widen"),
        ("UA22_MinBoundingCircle_Full", ua_c, "pop", "mbc_area_sqmi", "land_area_sqmi", "mi_total", "lane_mi_state_class", "lane_mi_upper_widen"),
        ("UA22_ConvexHull_MainPart", ua_c, "pop", "hull_main_sqmi", "land_area_sqmi", "mi_total", "lane_mi_state_class", "lane_mi_upper_widen"),
        ("UA22_MinBoundingCircle_MainPart", ua_c, "pop", "mbc_main_sqmi", "land_area_sqmi", "mi_total", "lane_mi_state_class", "lane_mi_upper_widen"),
        ("UA22_CONUS474_ConvexHull", ua_conus, "pop", "hull_area_sqmi", "land_area_sqmi", "mi_total", "lane_mi_state_class", "lane_mi_upper_widen"),
        ("UA22_CONUS474_MinBoundingCircle", ua_conus, "pop", "mbc_area_sqmi", "land_area_sqmi", "mi_total", "lane_mi_state_class", "lane_mi_upper_widen"),
        ("UA22_Pop200k_ConvexHull", ua_c[ua_c["pop"] >= 200000], "pop", "hull_area_sqmi", "land_area_sqmi", "mi_total", "lane_mi_state_class", "lane_mi_upper_widen"),
        ("UA22_Pop200k_MinBoundingCircle", ua_c[ua_c["pop"] >= 200000], "pop", "mbc_area_sqmi", "land_area_sqmi", "mi_total", "lane_mi_state_class", "lane_mi_upper_widen"),
        ("UA22_Pop300k_ConvexHull", ua_c[ua_c["pop"] >= 300000], "pop", "hull_area_sqmi", "land_area_sqmi", "mi_total", "lane_mi_state_class", "lane_mi_upper_widen"),
        ("UA22_Pop300k_MinBoundingCircle", ua_c[ua_c["pop"] >= 300000], "pop", "mbc_area_sqmi", "land_area_sqmi", "mi_total", "lane_mi_state_class", "lane_mi_upper_widen"),
        ("MSA22_vs_UApop_ConvexHull", msa_m, "ua_pop_sum", "msa_hull_sqmi", "ua_area_sum", "mi_total", "lane_mi_state_class", "lane_mi_upper_widen"),
        ("MSA22_vs_UApop_MinBoundingCircle", msa_m, "ua_pop_sum", "msa_mbc_sqmi", "ua_area_sum", "mi_total", "lane_mi_state_class", "lane_mi_upper_widen"),
        ("MSA22_vs_MSApop2022_ConvexHull", msa_m, "msa_pop_2022", "msa_hull_sqmi", "ua_area_sum", "mi_total", "lane_mi_state_class", "lane_mi_upper_widen"),
        ("MSA22_vs_MSApop2022_MinBoundingCircle", msa_m, "msa_pop_2022", "msa_mbc_sqmi", "ua_area_sum", "mi_total", "lane_mi_state_class", "lane_mi_upper_widen"),
    ]

    rows = []
    for lbl, df, ncol, acol, bcol, lcol, lanecol, laneupcol in specs:
        N = df[ncol].to_numpy(dtype=float)
        Ac = df[acol].to_numpy(dtype=float)
        Ab = df[bcol].to_numpy(dtype=float)
        Lr = df[lcol].to_numpy(dtype=float)
        Ll = df[lanecol].to_numpy(dtype=float)
        Lu = df[laneupcol].to_numpy(dtype=float)

        ols_a = se.fit_power_law_ols_and_curvature(N, Ac)
        leit_a = se.leitao_mle_suite(N, Ac)
        a_ols, se_a = float(ols_a["beta"]), float(ols_a["se_hc3"])
        a_leit, se_al = float(leit_a["LN_free_d"]["beta"]), float(leit_a["LN_free_d"]["se_beta"])

        lnN = np.log(N)
        lnAc = np.log(Ac)
        lnAb = np.log(Ab)
        lnLr = np.log(Lr)
        lnLl = np.log(Ll)
        lnLu = np.log(Lu)
        X1 = np.column_stack([np.ones(len(lnN)), lnN])

        # Filling fraction A_built / A_circ ~ N^delta (Bettencourt D=2, H=1 predicts +1/6)
        if acol == bcol:
            fill_beta, fill_se, fill_z = 0.0, 0.0, 0.0
            fill_leit, fill_leit_se, fill_leit_z = 0.0, 0.0, 0.0
        else:
            r_fill = se.ols_hc3(X1, lnAb - lnAc)
            fill_beta = float(r_fill["beta"][1])
            fill_se = float(r_fill["se_hc3"][1])
            fill_z = fill_beta / fill_se if fill_se > 0 else 0.0
            lf_fill = se.leitao_mle_suite(N, Ab / Ac)["LN_free_d"]
            fill_leit = float(lf_fill["beta"])
            fill_leit_se = float(lf_fill["se_beta"])
            fill_leit_z = fill_leit / fill_leit_se if fill_leit_se > 0 else 0.0
        # Bettencourt network area A_n ~ sqrt(A_circ * N) tested on lane-miles (state_class & upper_widen) and built-up area
        r_lane = se.ols_hc3(X1, lnLl - 0.5 * (lnAc + lnN))
        r_lane_up = se.ols_hc3(X1, lnLu - 0.5 * (lnAc + lnN))
        r_built = se.ols_hc3(X1, lnAb - 0.5 * (lnAc + lnN))
        lf_lane = se.leitao_mle_suite(N, Ll / np.sqrt(Ac * N))["LN_free_d"]
        lf_lane_up = se.leitao_mle_suite(N, Lu / np.sqrt(Ac * N))["LN_free_d"]
        lf_built = se.leitao_mle_suite(N, Ab / np.sqrt(Ac * N))["LN_free_d"]
        # Bivariate lane-mile regression ln(L_lane) = c + gA*ln(A_circ) + gN*ln(N) + Wald test vs (0.5, 0.5)
        mv_lane = se.ols_hc3(np.column_stack([np.ones(len(lnN)), lnAc, lnN]), lnLl)
        dv = mv_lane["beta"][1:3] - np.array([0.5, 0.5])
        w_chi2 = float(dv @ linalg.inv(mv_lane["cov_hc3"][1:3, 1:3]) @ dv)
        w_p = float(stats.chi2.sf(w_chi2, df=2))
        # Bettencourt Table 1 network length L_n ~ A_circ (lambda = alpha_circ)
        r_len_ac = se.ols_hc3(X1, lnLr - lnAc)
        lf_len_ac = se.leitao_mle_suite(N, Lr / Ac)["LN_free_d"]

        row = {
            "area_spec": lbl,
            "n": int(len(df)),
            "alpha_ols": a_ols,
            "se_alpha_hc3": se_a,
            "r2_alpha": float(ols_a["r2"]),
            "alpha_leitao": a_leit,
            "se_alpha_leitao": se_al,
            "z_alpha_vs_2_3_ols": (a_ols - 2.0 / 3.0) / se_a,
            "z_alpha_vs_2_3_leitao": (a_leit - 2.0 / 3.0) / se_al,
            "implied_H_ols": 2.0 * (1.0 - a_ols) / a_ols,
            "implied_H_leitao": 2.0 * (1.0 - a_leit) / a_leit,
            "filling_frac_beta": fill_beta,
            "filling_frac_se": fill_se,
            "filling_frac_z": fill_z,
            "filling_frac_leitao": fill_leit,
            "filling_frac_leitao_se": fill_leit_se,
            "filling_frac_leitao_z": fill_leit_z,
            "pred_nu_sqrt_AcN": 0.5 * (1.0 + a_ols),
            "paired_lane_resid": float(r_lane["beta"][1]),
            "paired_lane_se": float(r_lane["se_hc3"][1]),
            "paired_lane_z": float(r_lane["beta"][1] / r_lane["se_hc3"][1]),
            "paired_lane_leitao": float(lf_lane["beta"]),
            "paired_lane_leitao_se": float(lf_lane["se_beta"]),
            "paired_lane_leitao_z": float(lf_lane["beta"] / lf_lane["se_beta"]),
            "paired_lane_upper_resid": float(r_lane_up["beta"][1]),
            "paired_lane_upper_se": float(r_lane_up["se_hc3"][1]),
            "paired_lane_upper_z": float(r_lane_up["beta"][1] / r_lane_up["se_hc3"][1]),
            "paired_lane_upper_leitao": float(lf_lane_up["beta"]),
            "paired_lane_upper_leitao_se": float(lf_lane_up["se_beta"]),
            "paired_lane_upper_leitao_z": float(lf_lane_up["beta"] / lf_lane_up["se_beta"]),
            "paired_built_resid": float(r_built["beta"][1]),
            "paired_built_se": float(r_built["se_hc3"][1]),
            "paired_built_z": float(r_built["beta"][1] / r_built["se_hc3"][1]),
            "paired_built_leitao": float(lf_built["beta"]),
            "paired_built_leitao_se": float(lf_built["se_beta"]),
            "paired_built_leitao_z": float(lf_built["beta"] / lf_built["se_beta"]),
            "mv_lane_gamma_A": float(mv_lane["beta"][1]),
            "mv_lane_se_A": float(mv_lane["se_hc3"][1]),
            "mv_lane_gamma_N": float(mv_lane["beta"][2]),
            "mv_lane_se_N": float(mv_lane["se_hc3"][2]),
            "mv_lane_r2": float(mv_lane["r2"]),
            "mv_lane_wald_05_05": w_chi2,
            "mv_lane_wald_p": w_p,
            "paired_Lroad_over_Acirc": float(r_len_ac["beta"][1]),
            "paired_Lroad_over_Acirc_se": float(r_len_ac["se_hc3"][1]),
            "paired_Lroad_over_Acirc_z": float(r_len_ac["beta"][1] / r_len_ac["se_hc3"][1]),
            "paired_Lroad_over_Acirc_leitao": float(lf_len_ac["beta"]),
            "paired_Lroad_over_Acirc_leitao_se": float(lf_len_ac["se_beta"]),
            "paired_Lroad_over_Acirc_leitao_z": float(lf_len_ac["beta"] / lf_len_ac["se_beta"]),
        }
        rows.append(row)
        print(f"    {lbl:38s} n={len(df):3d} | a={a_ols:.4f} (Leit={a_leit:.4f}, H={row['implied_H_ols']:.2f}) | "
              f"fill={row['filling_frac_beta']:+.4f} | Lane/sqrt(AcN)={row['paired_lane_resid']:+.4f}(Leit={row['paired_lane_leitao']:+.4f}) | "
              f"MV_lane=({row['mv_lane_gamma_A']:.3f},{row['mv_lane_gamma_N']:.3f}) | L/Ac={row['paired_Lroad_over_Acirc']:+.4f}")

    pd.DataFrame(rows).to_csv(os.path.join(TAB_DIR, "urban_circumscribing_area_bettencourt.csv"), index=False)

    # 5b. 2020 Census Urban Area Validation (full-res TIGER/Line 2022, eliminating 2010 hop/jump corridors)
    print("\n  --- 2020 Census Urban Area Circumscribing-Area Validation (TIGER/Line 2022, no hop/jump) ---")
    ua20 = pd.read_csv(os.path.join(DATA_DIR, "census_ua2020_circumscribing_areas.csv"))
    c20_rows = []
    for sub_lbl, sub in [
        ("Census2020_Pop50k", ua20[ua20["POP20"] >= 50000]),
        ("Census2020_Pop100k", ua20[ua20["POP20"] >= 100000]),
        ("Census2020_Pop200k", ua20[ua20["POP20"] >= 200000]),
        ("Census2020_Pop300k", ua20[ua20["POP20"] >= 300000]),
        ("Census2020_Pop25k", ua20[ua20["POP20"] >= 25000]),
        ("Census2020_Pop5k", ua20[ua20["POP20"] >= 5000]),
        ("Census2020_All2644", ua20),
    ]:
        N20 = sub["POP20"].to_numpy(dtype=float)
        Ab20 = sub["census_aland_sqmi"].to_numpy(dtype=float)
        for m_lbl, col in [
            ("BuiltUp_Land", "census_aland_sqmi"),
            ("ConvexHull_Full", "hull_area_sqmi"),
            ("MinRotatedRect_Full", "mrr_area_sqmi"),
            ("MinBoundingCircle_Full", "mbc_area_sqmi"),
            ("ConvexHull_MainPart", "hull_main_sqmi"),
        ]:
            Ac20 = sub[col].to_numpy(dtype=float)
            o20 = se.fit_power_law_ols_and_curvature(N20, Ac20)
            l20 = se.leitao_mle_suite(N20, Ac20)["LN_free_d"]
            if col == "census_aland_sqmi":
                fo_b, fo_se, fl_b = 0.0, 0.0, 0.0
            else:
                fo = se.fit_power_law_ols_and_curvature(N20, Ab20 / Ac20)
                fl = se.leitao_mle_suite(N20, Ab20 / Ac20)["LN_free_d"]
                fo_b, fo_se, fl_b = float(fo["beta"]), float(fo["se_hc3"]), float(fl["beta"])
            c20_rows.append({
                "sample": sub_lbl,
                "area_metric": m_lbl,
                "n": int(len(sub)),
                "pop_decades": float(o20["x_decades"]),
                "alpha_ols": float(o20["beta"]),
                "se_alpha_hc3": float(o20["se_hc3"]),
                "alpha_leitao": float(l20["beta"]),
                "se_alpha_leitao": float(l20["se_beta"]),
                "z_alpha_vs_2_3_ols": float((o20["beta"] - 2.0 / 3.0) / o20["se_hc3"]),
                "z_alpha_vs_2_3_leitao": float((l20["beta"] - 2.0 / 3.0) / l20["se_beta"]),
                "implied_H_ols": float(2.0 * (1.0 - o20["beta"]) / o20["beta"]),
                "implied_H_leitao": float(2.0 * (1.0 - l20["beta"]) / l20["beta"]),
                "filling_frac_ols": fo_b,
                "filling_frac_se": fo_se,
                "filling_frac_leitao": fl_b,
                "quad_b2_ols": float(o20["quad_b2"]),
            })
            if sub_lbl in ("Census2020_Pop50k", "Census2020_Pop5k"):
                print(f"    {sub_lbl:18s} {m_lbl:22s} n={len(sub):4d} | OLS={o20['beta']:.4f}+/-{o20['se_hc3']:.4f} | Leit={l20['beta']:.4f} | fill={fo_b:+.4f}")
    pd.DataFrame(c20_rows).to_csv(os.path.join(TAB_DIR, "urban_census2020_circumscribing_validation.csv"), index=False)

    # 5c. Contemporaneous 2024 TTI Population & State-Clustered CR1 (G=51) Sensitivity (n=490)
    print("\n  --- Contemporaneous 2024 TTI Population & State-Clustered CR1 SE Sensitivity (n=490) ---")
    tti24 = pd.read_csv(os.path.join(DATA_DIR, "tti_umr_2024.csv"))
    mt = match_fhwa_tti_exact(ua_c, tti24)
    st_arr = mt["primary_state"].to_numpy()
    p10 = mt["pop_fhwa"].to_numpy(dtype=float)
    p24 = mt["pop_tti"].to_numpy(dtype=float)
    sens_specs = [
        ("LaneMiles_StateClass", mt["lane_mi_state_class"].to_numpy(dtype=float), False),
        ("LaneMiles_UpperWiden", mt["lane_mi_upper_widen"].to_numpy(dtype=float), False),
        ("Centerline_Miles", mt["mi_total"].to_numpy(dtype=float), False),
        ("BuiltUp_Land_Area", mt["land_area_sqmi"].to_numpy(dtype=float), False),
        ("ConvexHull_Area", mt["hull_area_sqmi"].to_numpy(dtype=float), False),
        ("MBC_Area", mt["mbc_area_sqmi"].to_numpy(dtype=float), False),
        ("Total_DVMT", mt["dvmt_total"].to_numpy(dtype=float), False),
        ("L_road_over_sqrtA_built", mt["mi_total"].to_numpy(dtype=float) / np.sqrt(mt["land_area_sqmi"].to_numpy(dtype=float)), False),
        ("L_lane_over_sqrtA_built", mt["lane_mi_state_class"].to_numpy(dtype=float) / np.sqrt(mt["land_area_sqmi"].to_numpy(dtype=float)), False),
        ("L_lane_over_sqrt_Ahull_N", mt["lane_mi_state_class"].to_numpy(dtype=float) / np.sqrt(mt["hull_area_sqmi"].to_numpy(dtype=float) * p10), True),
        ("L_lane_over_sqrt_AMBC_N", mt["lane_mi_state_class"].to_numpy(dtype=float) / np.sqrt(mt["mbc_area_sqmi"].to_numpy(dtype=float) * p10), True),
        ("A_built_over_A_hull", mt["land_area_sqmi"].to_numpy(dtype=float) / mt["hull_area_sqmi"].to_numpy(dtype=float), False),
        ("TTI_AutoCommuters_over_L_lane", mt["auto_commuters"].to_numpy(dtype=float) / mt["lane_mi_state_class"].to_numpy(dtype=float), False),
        ("DVMT_over_L_lane", mt["dvmt_total"].to_numpy(dtype=float) / mt["lane_mi_state_class"].to_numpy(dtype=float), False),
        ("Travel_Time_Index", mt["travel_time_index"].to_numpy(dtype=float), False),
    ]
    sens_rows = []
    for slbl, y10, uses_N_in_denom in sens_specs:
        if uses_N_in_denom:
            if "Ahull" in slbl:
                y24 = mt["lane_mi_state_class"].to_numpy(dtype=float) / np.sqrt(mt["hull_area_sqmi"].to_numpy(dtype=float) * p24)
            else:
                y24 = mt["lane_mi_state_class"].to_numpy(dtype=float) / np.sqrt(mt["mbc_area_sqmi"].to_numpy(dtype=float) * p24)
        else:
            y24 = y10
        c10 = se.ols_cluster_cr1(np.log(p10), np.log(y10), st_arr)
        c24 = se.ols_cluster_cr1(np.log(p24), np.log(y24), st_arr)
        l10 = se.leitao_mle_suite(p10, y10)["LN_free_d"]
        l24 = se.leitao_mle_suite(p24, y24)["LN_free_d"]
        sens_rows.append({
            "observable": slbl,
            "n": int(len(mt)),
            "n_states": int(c10["n_clusters"]),
            "beta_pop2010_ols": c10["beta"],
            "se_pop2010_hc3": c10["se_hc3"],
            "se_pop2010_state_cr1": c10["se_cluster_cr1"],
            "cr1_over_hc3": c10["se_cluster_cr1"] / c10["se_hc3"],
            "beta_pop2010_leitao": float(l10["beta"]),
            "beta_pop2024_ols": c24["beta"],
            "se_pop2024_hc3": c24["se_hc3"],
            "se_pop2024_state_cr1": c24["se_cluster_cr1"],
            "beta_pop2024_leitao": float(l24["beta"]),
            "delta_beta_2024_minus_2010": c24["beta"] - c10["beta"],
        })
        print(f"    {slbl:26s}: b10={c10['beta']:+.4f} (HC3={c10['se_hc3']:.4f}, CR1={c10['se_cluster_cr1']:.4f}) | "
              f"b24={c24['beta']:+.4f} (Leit24={l24['beta']:+.4f}, d={c24['beta']-c10['beta']:+.4f})")
    pd.DataFrame(sens_rows).to_csv(os.path.join(TAB_DIR, "urban_pop_and_cluster_sensitivity.csv"), index=False)

    # 5d. Official US Census ACS 2017-2021 All-Mode Commuting, Commute Time & Vertical Housing Structure (n=490)
    print("\n  --- US Census ACS 2017-2021 All-Mode Commuting, Commute Time & Vertical Housing (n=490) ---")
    acs = pd.read_csv(os.path.join(DATA_DIR, "census_acs2021_ua_commute_housing.csv"))
    ma = ua_c.merge(acs.drop(columns=["UACE10"]), on="ua_name", how="inner")
    assert len(ma) == 490, f"Expected 490 clean ACS matches, got {len(ma)}"
    p_acs = ma["pop_acs21"].to_numpy(dtype=float)
    p_f = ma["pop"].to_numpy(dtype=float)
    hu_5p = (ma["hu_5_19"] + ma["hu_20_49"] + ma["hu_50plus"]).to_numpy(dtype=float)
    hu_20p = (ma["hu_20_49"] + ma["hu_50plus"]).to_numpy(dtype=float)
    mean_comm = ma["agg_commute_min"].to_numpy(dtype=float) / ma["commuters_all"].to_numpy(dtype=float)
    share_1det = ma["hu_1det"].to_numpy(dtype=float) / ma["hu_total"].to_numpy(dtype=float)

    acs_specs = [
        ("ACS21_LaneMiles_vs_PopACS21", p_acs, ma["lane_mi_state_class"].to_numpy(dtype=float)),
        ("ACS21_Commuters_AllModes_vs_PopACS21", p_acs, ma["commuters_all"].to_numpy(dtype=float)),
        ("ACS21_Commuters_Auto_vs_PopACS21", p_acs, ma["commuters_auto"].to_numpy(dtype=float)),
        ("ACS21_Commuters_Transit_vs_PopACS21", p_acs, ma["commuters_transit"].to_numpy(dtype=float)),
        ("ACS21_Agg_Commute_Min_vs_PopACS21", p_acs, ma["agg_commute_min"].to_numpy(dtype=float)),
        ("ACS21_Mean_Commute_Min_vs_PopACS21", p_acs, mean_comm),
        ("ACS21_Commuters_AllModes_over_L_lane_vs_PopACS21", p_acs, ma["commuters_all"].to_numpy(dtype=float) / ma["lane_mi_state_class"].to_numpy(dtype=float)),
        ("ACS21_Commuters_AllModes_over_L_lane_up_vs_PopACS21", p_acs, ma["commuters_all"].to_numpy(dtype=float) / ma["lane_mi_upper_widen"].to_numpy(dtype=float)),
        ("ACS21_Commuters_Auto_over_L_lane_vs_PopACS21", p_acs, ma["commuters_auto"].to_numpy(dtype=float) / ma["lane_mi_state_class"].to_numpy(dtype=float)),
        ("ACS21_Commuters_Auto_over_L_lane_up_vs_PopACS21", p_acs, ma["commuters_auto"].to_numpy(dtype=float) / ma["lane_mi_upper_widen"].to_numpy(dtype=float)),
        ("ACS21_Commuters_AllModes_over_L_lane_vs_PopFHWA", p_f, ma["commuters_all"].to_numpy(dtype=float) / ma["lane_mi_state_class"].to_numpy(dtype=float)),
        ("ACS21_Commuters_Auto_over_L_lane_vs_PopFHWA", p_f, ma["commuters_auto"].to_numpy(dtype=float) / ma["lane_mi_state_class"].to_numpy(dtype=float)),
        ("ACS21_HU_Total_vs_PopACS21", p_acs, ma["hu_total"].to_numpy(dtype=float)),
        ("ACS21_HU_1Detached_vs_PopACS21", p_acs, ma["hu_1det"].to_numpy(dtype=float)),
        ("ACS21_Res_Buildings_Est_vs_PopACS21", p_acs, ma["res_bldg_est"].to_numpy(dtype=float)),
        ("ACS21_HU_5plus_Multifam_vs_PopACS21", p_acs, hu_5p),
        ("ACS21_HU_20plus_HighRise_vs_PopACS21", p_acs, hu_20p),
        ("ACS21_HU_50plus_HighRise_vs_PopACS21", p_acs, ma["hu_50plus"].to_numpy(dtype=float)),
        ("ACS21_Share_1Detached_vs_PopACS21", p_acs, share_1det),
        ("ACS21_L_road_over_sqrt_A_Nacs", p_acs, ma["mi_total"].to_numpy(dtype=float) / np.sqrt(ma["land_area_sqmi"].to_numpy(dtype=float) * p_acs)),
        ("ACS21_L_road_over_sqrt_A_Bres", p_acs, ma["mi_total"].to_numpy(dtype=float) / np.sqrt(ma["land_area_sqmi"].to_numpy(dtype=float) * ma["res_bldg_est"].to_numpy(dtype=float))),
        ("ACS21_L_road_over_Bres", p_acs, ma["mi_total"].to_numpy(dtype=float) / ma["res_bldg_est"].to_numpy(dtype=float)),
        ("ACS21_BuiltArea_per_ResBldg", p_acs, ma["land_area_sqmi"].to_numpy(dtype=float) / ma["res_bldg_est"].to_numpy(dtype=float)),
        ("ACS21_DVMT_per_AutoCommuter_vs_PopACS21", p_acs, ma["dvmt_total"].to_numpy(dtype=float) / ma["commuters_auto"].to_numpy(dtype=float)),
        ("ACS21_DVMT_per_AutoCommuter_vs_PopFHWA", p_f, ma["dvmt_total"].to_numpy(dtype=float) / ma["commuters_auto"].to_numpy(dtype=float)),
        ("ACS21_Agg_Pers_Income_All490", p_acs, ma["agg_inc_pers"].to_numpy(dtype=float)),
        ("ACS21_Agg_HH_Income_All490", p_acs, ma["agg_inc_hh"].to_numpy(dtype=float)),
        ("ACS21_Bett_G_Lane_All490", p_acs, (ma["agg_inc_pers"].to_numpy(dtype=float) / p_acs) * (ma["lane_mi_state_class"].to_numpy(dtype=float) / p_acs)),
        ("ACS21_Bett_G_LaneUp_All490", p_acs, (ma["agg_inc_pers"].to_numpy(dtype=float) / p_acs) * (ma["lane_mi_upper_widen"].to_numpy(dtype=float) / p_acs)),
        ("ACS21_Bett_G_Built_All490", p_acs, (ma["agg_inc_pers"].to_numpy(dtype=float) / p_acs) * (ma["land_area_sqmi"].to_numpy(dtype=float) / p_acs)),
        ("ACS21_Agg_Pers_Income_50States", ma.loc[ma["primary_state"] != "PR", "pop_acs21"].to_numpy(dtype=float), ma.loc[ma["primary_state"] != "PR", "agg_inc_pers"].to_numpy(dtype=float)),
        ("ACS21_Bett_G_Lane_50States", ma.loc[ma["primary_state"] != "PR", "pop_acs21"].to_numpy(dtype=float), (ma.loc[ma["primary_state"] != "PR", "agg_inc_pers"].to_numpy(dtype=float) / ma.loc[ma["primary_state"] != "PR", "pop_acs21"].to_numpy(dtype=float)) * (ma.loc[ma["primary_state"] != "PR", "lane_mi_state_class"].to_numpy(dtype=float) / ma.loc[ma["primary_state"] != "PR", "pop_acs21"].to_numpy(dtype=float))),
        ("ACS21_Bett_G_Built_50States", ma.loc[ma["primary_state"] != "PR", "pop_acs21"].to_numpy(dtype=float), (ma.loc[ma["primary_state"] != "PR", "agg_inc_pers"].to_numpy(dtype=float) / ma.loc[ma["primary_state"] != "PR", "pop_acs21"].to_numpy(dtype=float)) * (ma.loc[ma["primary_state"] != "PR", "land_area_sqmi"].to_numpy(dtype=float) / ma.loc[ma["primary_state"] != "PR", "pop_acs21"].to_numpy(dtype=float))),
    ]
    # Also replicate Bettencourt (2013, Fig. 1A inset) at the MSA scale using official BEA 2022 GDP & ACS MSA income
    bea_msa = pd.read_csv(os.path.join(DATA_DIR, "bea_msa2022_gdp_acs_income.csv"))
    bea_msa["CBSA_int"] = bea_msa["CBSA"].astype(int)
    mg = msa_m.merge(bea_msa.drop(columns=["CBSA"]), on="CBSA_int", how="inner")
    mg_bea = mg[(mg["n_cnty"] == mg["n_cnty_bea"]) & (mg["gdp_2022_k"] > 0)].copy()
    mg_acs = mg[(mg["acs_inc_msa"] > 0) & (mg["acs_pop_msa"] > 0)].copy()
    p_m = mg_bea["msa_pop_2022"].to_numpy(dtype=float)
    y_m = mg_bea["gdp_2022_k"].to_numpy(dtype=float)
    l_m = mg_bea["lane_mi_state_class"].to_numpy(dtype=float)
    a_m = mg_bea["ua_area_sum"].to_numpy(dtype=float)
    p_ma = mg_acs["acs_pop_msa"].to_numpy(dtype=float)
    y_ma = mg_acs["acs_inc_msa"].to_numpy(dtype=float)
    l_ma = mg_acs["lane_mi_state_class"].to_numpy(dtype=float)
    acs_specs.extend([
        ("MSA_BEA22_GDP_vs_MSApop", p_m, y_m),
        ("MSA_BEA22_LaneMiles_vs_MSApop", p_m, l_m),
        ("MSA_BEA22_Bett_G_GDP_Lane", p_m, (y_m / p_m) * (l_m / p_m)),
        ("MSA_BEA22_Bett_G_GDP_Built", p_m, (y_m / p_m) * (a_m / p_m)),
        ("MSA_ACS21_PersInc_vs_ACSpop", p_ma, y_ma),
        ("MSA_ACS21_Bett_G_Inc_Lane", p_ma, (y_ma / p_ma) * (l_ma / p_ma)),
    ])
    acs_rows = []
    for albl, xarr, yarr in acs_specs:
        ok = (xarr > 0) & (yarr > 0) & np.isfinite(xarr) & np.isfinite(yarr)
        o = se.fit_power_law_ols_and_curvature(xarr[ok], yarr[ok])
        l = se.leitao_mle_suite(xarr[ok], yarr[ok])["LN_free_d"]
        acs_rows.append({
            "metric": albl, "n": int(ok.sum()),
            "ols_beta": float(o["beta"]), "ols_se_hc3": float(o["se_hc3"]),
            "ols_z": float(o["beta"] / o["se_hc3"]), "ols_r2": float(o["r2"]),
            "leitao_beta": float(l["beta"]), "leitao_se": float(l["se_beta"]),
        })
    pd.DataFrame(acs_rows).to_csv(os.path.join(TAB_DIR, "urban_acs2021_commute_housing.csv"), index=False)

    lnL_a = np.log(ma["mi_total"].to_numpy(dtype=float))
    lnA_a = np.log(ma["land_area_sqmi"].to_numpy(dtype=float))
    lnN_a = np.log(p_acs)
    lnB_a = np.log(ma["res_bldg_est"].to_numpy(dtype=float))
    lnS1_a = np.log(share_1det)
    mv0 = se.ols_hc3(np.column_stack([np.ones(len(ma)), lnA_a, lnN_a]), lnL_a)
    mv1 = se.ols_hc3(np.column_stack([np.ones(len(ma)), lnA_a, lnN_a, lnS1_a]), lnL_a)
    mv2 = se.ols_hc3(np.column_stack([np.ones(len(ma)), lnA_a, lnB_a]), lnL_a)
    acs_mv = {
        "m0_gA": float(mv0["beta"][1]), "m0_gN": float(mv0["beta"][2]), "m0_r2": float(mv0["r2"]),
        "m1_gA": float(mv1["beta"][1]), "m1_gN": float(mv1["beta"][2]),
        "m1_g_share1det": float(mv1["beta"][3]), "m1_se_share1det": float(mv1["se_hc3"][3]),
        "m1_t_share1det": float(mv1["beta"][3] / mv1["se_hc3"][3]), "m1_r2": float(mv1["r2"]),
        "m2_gA": float(mv2["beta"][1]), "m2_se_gA": float(mv2["se_hc3"][1]),
        "m2_gBres": float(mv2["beta"][2]), "m2_se_gBres": float(mv2["se_hc3"][2]), "m2_r2": float(mv2["r2"]),
    }
    print(f"    ACS21 MV vertical test: g_share1det={acs_mv['m1_g_share1det']:+.4f}+/-{acs_mv['m1_se_share1det']:.4f} (t={acs_mv['m1_t_share1det']:+.1f}); "
          f"Bres model=({acs_mv['m2_gA']:.3f}, {acs_mv['m2_gBres']:.3f}), R2={acs_mv['m2_r2']:.4f}")

    return {
        "max_laea_rel_err_vs_census_2010": float(ua_geom["laea_rel_err_vs_census"].max()),
        "max_laea_rel_err_vs_census_2020": float(ua20["laea_rel_err_vs_census"].max()),
        "rows": rows,
        "census2020_validation": c20_rows,
        "pop_and_cluster_sensitivity": sens_rows,
        "acs2021_commute_housing": acs_rows,
        "acs2021_vertical_housing_mv": acs_mv,
    }


def main() -> None:
    synth = se.run_synthetic_validation()
    bio_out, bio_boots = analyze_biology()
    urb_out, urb_boots = analyze_urban()
    gap_out = analyze_gap_and_convergence(bio_out, urb_out, bio_boots, urb_boots)
    mech_out = analyze_mechanisms(urb_out)
    circ_out = analyze_circumscribing_bettencourt()

    summary = {
        "synthetic_validation": synth,
        "biology": bio_out,
        "urban": urb_out,
        "gap_and_convergence": gap_out,
        "mechanisms": mech_out,
        "circumscribing_area_bettencourt": circ_out,
    }
    with open(os.path.join(SUB_DIR, "results_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print("\nSaved complete results to results_summary.json and tables/*.csv.")


if __name__ == "__main__":
    main()

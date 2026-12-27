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
  - Separates Banavar service work F (DVMT) from trip flux Q (Auto_Commuters), testing exact
    paired bounds (DVMT <= L_lane; Auto_Commuters <= L_lane / A^0.5) and direct routing
    locality tau_trip = 2 * beta(DVMT / Auto_Commuters) / alpha_A.
  - Computes exact paired Bettencourt residuals ln(L / sqrt(A*N)) ~ ln N, joint HC3 Wald
    chi^2(2) tests of (gamma_A, gamma_N) = (0.5, 0.5), and country-clustered CR1 SEs for IBNET.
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
    ]
    for fc in ["interstate", "ofe", "opa", "minor_art", "maj_coll", "min_coll", "local"]:
        sub_fc = ua22[ua22[f"mi_{fc}"] > 0]
        ua_metrics.append(fit_urban_pair(f"UA22_Tier_Miles_{fc}", sub_fc["pop"], sub_fc[f"mi_{fc}"], None))
    pd.DataFrame(ua_metrics).to_csv(os.path.join(TAB_DIR, "urban_fhwa2022_observables.csv"), index=False)
    out["fhwa2022_observables"] = ua_metrics
    for r in ua_metrics[:15]:
        print(f"    {r['metric']:34s} n={r['n']:3d} | OLS={r['ols_beta']:.4f}+/-{r['ols_se_hc3']:.4f} | "
              f"Leit={r['leitao_ln_free_beta']:.4f}+/-{r['leitao_ln_free_se']:.4f} (d={r['leitao_ln_free_delta']:.2f}, "
              f"dBIC_f={r['leitao_delta_bic_free_vs_fixed']:+.1f}, G-LN={r['delta_bic_gauss_minus_ln']:+.1f}) | R2={r['ols_r2']:.3f}")

    # 2b. Multi-boundary delineations (with exact paired Bettencourt test & joint Wald chi2(2) test!)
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

        # Exact paired Bettencourt space-filling test: ln(L / sqrt(A*N)) ~ ln N
        paired_sf = se.ols_hc3(np.column_stack([np.ones(len(lnN_v)), lnN_v]), lnL_v - 0.5 * (lnA_v + lnN_v))
        paired_sf_b = float(paired_sf["beta"][1])
        paired_sf_se = float(paired_sf["se_hc3"][1])
        paired_sf_z = paired_sf_b / paired_sf_se

        # Exact paired Banavar DVMT service-work bound: ln(DVMT / L_lane) ~ ln N
        paired_load = se.ols_hc3(np.column_stack([np.ones(len(lnN_v)), lnN_v]), lnQ_v - lnLl_v)
        paired_load_b = float(paired_load["beta"][1])
        paired_load_se = float(paired_load["se_hc3"][1])
        paired_load_z = paired_load_b / paired_load_se

        # Multivariate geometric test: ln(L) = c + gamma_A * ln(A) + gamma_N * ln(N) + joint Wald chi^2(2) vs (0.5, 0.5)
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
            "pred_beta_L_geom": pred_L,
            "resid_L_obs_minus_pred": paired_sf_b,
            "paired_sf_se_hc3": paired_sf_se,
            "paired_sf_z": paired_sf_z,
            "pred_beta_lane_geom": pred_lane,
            "resid_lane_obs_minus_pred": fl["ols_beta"] - pred_lane,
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
              f"A={fa['ols_beta']:.4f} | sf_err={paired_sf_b:+.4f}(z={paired_sf_z:+.1f}) | mv=({mv['beta'][1]:.3f},{mv['beta'][2]:.3f}) R2={mv['r2']:.3f} W={wald_chi2:.1f}")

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
            "pred_beta_L": pred_L, "resid_L": fc["ols_beta"] - pred_L,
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
                "pred_beta_L": 0.5 * (1.0 + fa["ols_beta"]),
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
            z_dim = (db - (-1.0 / 12.0)) / se_db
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
                "z_vs_minus_1_12_BanavarDim": z_dim,
            })
    pd.DataFrame(gap_rows).to_csv(os.path.join(TAB_DIR, "delta_beta_matrix.csv"), index=False)
    out["delta_beta_matrix"] = gap_rows

    print("  --- Primary Bio (Kolokotrones PGLS lambda) vs Urban Delineations ---")
    for r in gap_rows:
        if r["bio_spec"] == "Koko2010_PGLS_lam (primary)":
            print(f"    {r['urb_spec']:42s} | bU={r['beta_U']:.4f} - bB={r['beta_B']:.4f} = {r['delta_beta']:+.4f} +/- {r['se_delta_beta']:.4f} "
                  f"(z0={r['z_vs_0']:+.1f}, z_dim={r['z_vs_minus_1_12_BanavarDim']:+.1f})")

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

    # 4b-iii. Exact 1-to-1 Matched FHWA 2022 x TTI 2024 (clean n=490): Congestion Physics, Trip-Flux & tau_trip
    ua22_clean = pd.read_csv(os.path.join(DATA_DIR, "fhwa_ua_2022.csv"))
    ua22_clean = ua22_clean[~ua22_clean["ua_name"].isin(IL_SPLIT_FHWA)].copy()
    mt = match_fhwa_tti_exact(ua22_clean, tti24)
    assert len(mt) == 490, f"Expected 490 clean 1-to-1 FHWA-TTI matches, got {len(mt)}"

    lnN = np.log(mt["pop_fhwa"].to_numpy())
    lnA = np.log(mt["land_area_sqmi"].to_numpy())
    lnQ_dvmt = np.log(mt["dvmt_total"].to_numpy())  # Banavar service work F = sum q_e l_e (thousands veh*mi/day)
    lnL_lane = np.log(mt["lane_mi_state_class"].to_numpy())
    lnQ_trips = np.log(mt["auto_commuters"].to_numpy())  # Proxy for delivered trip flux Q (commuters/day)
    lnDelay = np.log(mt["annual_delay_khrs"].to_numpy())

    # 1. Dimensionally exact Banavar service-work bound on DVMT: beta_DVMT <= beta_lane (paired test)
    reg_banavar_F = se.ols_hc3(np.column_stack([np.ones(len(mt)), lnN]), lnQ_dvmt - lnL_lane)
    # 2. Dimensionally exact centralized spanning-tree Banavar trip-flux bound on Auto_Commuters:
    #    beta_Q_trips <= beta_lane - alpha_A / 2  <=>  ln(Auto_Commuters * sqrt(A) / L_lane) <= const
    reg_banavar_Q = se.ols_hc3(np.column_stack([np.ones(len(mt)), lnN]), lnQ_trips + 0.5 * lnA - lnL_lane)
    # 3. Direct empirical mean trip-length scaling & routing-locality exponent tau_trip:
    #    l_trip ~ DVMT / Auto_Commuters ~ N^{beta_trip} = A^{tau_trip / 2}  =>  tau_trip = 2 * beta_trip / alpha_A
    reg_trip_len = se.ols_hc3(np.column_stack([np.ones(len(mt)), lnN]), lnQ_dvmt - lnQ_trips)
    reg_area_m = se.ols_hc3(np.column_stack([np.ones(len(mt)), lnN]), lnA)
    b_trip = float(reg_trip_len["beta"][1])
    se_trip = float(reg_trip_len["se_hc3"][1])
    a_area = float(reg_area_m["beta"][1])
    se_area = float(reg_area_m["se_hc3"][1])
    tau_trip = 2.0 * b_trip / a_area
    # Direct regression of ln(DVMT / Auto_Commuters) on ln(A) also checks tau_trip/2 directly
    reg_trip_on_A = se.ols_hc3(np.column_stack([np.ones(len(mt)), lnA]), lnQ_dvmt - lnQ_trips)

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
        "n_matched_fhwa_tti_clean": int(len(mt)),
        "banavar_F_dvmt_minus_lane": float(reg_banavar_F["beta"][1]),
        "banavar_F_se_hc3": float(reg_banavar_F["se_hc3"][1]),
        "banavar_F_z": float(reg_banavar_F["beta"][1] / reg_banavar_F["se_hc3"][1]),
        "banavar_Q_trips_excess_over_centralized_bound": float(reg_banavar_Q["beta"][1]),
        "banavar_Q_trips_se_hc3": float(reg_banavar_Q["se_hc3"][1]),
        "banavar_Q_trips_z": float(reg_banavar_Q["beta"][1] / reg_banavar_Q["se_hc3"][1]),
        "beta_trip_len_dvmt_per_commuter": b_trip,
        "se_trip_len_hc3": se_trip,
        "tau_trip_implied": tau_trip,
        "tau_trip_direct_on_A": float(2.0 * reg_trip_on_A["beta"][1]),
        "se_tau_trip_direct_on_A": float(2.0 * reg_trip_on_A["se_hc3"][1]),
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
    print("\n  --- Exact 1-to-1 Matched FHWA22 x TTI24 (n=490) Banavar & Congestion Physics ---")
    for k, v in out["matched_congestion_and_robustness"].items():
        print(f"    {k:46s}: {v}")

    # 4c. Formal Summary of Unified Transport Model Tests (clean n=490)
    d22 = {r["delineation"]: r for r in urb_out["boundary_delineations"]}["US_UA_2022_Clean490"]
    out["unified_model_tests"] = {
        "UA22_n_clean": d22["n"],
        "UA22_alpha_A": d22["alpha_area_ols"],
        "UA22_se_alpha_A": d22["se_area_hc3"],
        "UA22_beta_L_obs": d22["beta_centerline_ols"],
        "UA22_beta_L_pred_spacefilling": d22["pred_beta_L_geom"],
        "UA22_paired_sf_resid": d22["resid_L_obs_minus_pred"],
        "UA22_paired_sf_se_hc3": d22["paired_sf_se_hc3"],
        "UA22_paired_sf_z": d22["paired_sf_z"],
        "UA22_beta_w_stateclass": d22["beta_w_ols"],
        "UA22_beta_lane_obs": d22["beta_lane_ols"],
        "UA22_beta_lane_pred_spacefilling_plus_w": d22["pred_beta_lane_geom"],
        "UA22_mv_gamma_A": d22["mv_gamma_A"],
        "UA22_mv_se_gamma_A": d22["mv_se_gamma_A"],
        "UA22_mv_gamma_N": d22["mv_gamma_N"],
        "UA22_mv_se_gamma_N": d22["mv_se_gamma_N"],
        "UA22_mv_r2": d22["mv_r2"],
        "UA22_wald_chi2_05_05": d22["wald_chi2_05_05"],
        "UA22_wald_p_05_05": d22["wald_p_05_05"],
        "UA22_beta_DVMT_service_work_obs": d22["beta_dvmt_ols"],
        "UA22_se_DVMT": d22["se_dvmt_hc3"],
        "UA22_Banavar_F_bound_beta_lane": d22["beta_lane_ols"],
        "UA22_Banavar_F_excess_paired": d22["paired_load_dvmt_minus_lane"],
        "UA22_Banavar_F_se_paired": d22["paired_load_se_hc3"],
        "UA22_Banavar_F_z_paired": d22["paired_load_z"],
        "UA22_Banavar_Q_trips_excess_paired": out["matched_congestion_and_robustness"]["banavar_Q_trips_excess_over_centralized_bound"],
        "UA22_Banavar_Q_trips_z_paired": out["matched_congestion_and_robustness"]["banavar_Q_trips_z"],
        "UA22_tau_trip_implied": tau_trip,
    }
    print("\n  --- Unified Transport Model Test Summary (Clean FHWA 2022 UA, n=490) ---")
    for k, v in out["unified_model_tests"].items():
        print(f"    {k:44s}: {v}")

    return out


def main() -> None:
    synth = se.run_synthetic_validation()
    bio_out, bio_boots = analyze_biology()
    urb_out, urb_boots = analyze_urban()
    gap_out = analyze_gap_and_convergence(bio_out, urb_out, bio_boots, urb_boots)
    mech_out = analyze_mechanisms(urb_out)

    summary = {
        "synthetic_validation": synth,
        "biology": bio_out,
        "urban": urb_out,
        "gap_and_convergence": gap_out,
        "mechanisms": mech_out,
    }
    with open(os.path.join(SUB_DIR, "results_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print("\nSaved complete audit-hardened results to submission/PC-003861/results_summary.json and tables/*.csv.")


if __name__ == "__main__":
    main()

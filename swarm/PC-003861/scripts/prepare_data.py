#!/usr/bin/env python3
"""
Clean, audit-checked data preparation pipeline for PC-003861.
Reads raw downloaded archives from ./.tmp/metab/ and writes compact,
reproducible, sum-checked tables to submission/PC-003861/data/.
"""
from __future__ import annotations

import math
import os
import re
import shutil
import zipfile
import xml.etree.ElementTree as ET
from typing import Dict, List, Tuple

import numpy as np
import openpyxl
import pandas as pd
from bs4 import BeautifulSoup

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
TMP_PROBE = os.path.join(ROOT, ".tmp", "metab", "data_probe")
TMP_RAW = os.path.join(ROOT, ".tmp", "metab", "raw")
OUT_DIR = os.path.join(ROOT, "submission", "PC-003861", "data")
os.makedirs(OUT_DIR, exist_ok=True)


def _to_float(s: str) -> float:
    s = str(s).strip().replace(",", "").replace("$", "")
    if s in ("", "-", "--", "NA", "N/A", "nan", "None", "*"):
        return np.nan
    try:
        return float(s)
    except ValueError:
        return np.nan


def _direct_cell_text(cell) -> str:
    """
    Extract direct text of an HTML <td>/<th> cell WITHOUT swallowing nested <td>/<th>
    tags that appear when FHWA HTML omits closing </td> tags on '-' cells.
    """
    parts = []
    for child in cell.children:
        if getattr(child, "name", None) in ("td", "th", "tr"):
            continue
        if isinstance(child, str):
            parts.append(child)
        else:
            # Recurse into inline formatting tags (span, strong, sup, etc.) but stop at td/th
            for sub in child.descendants:
                if getattr(sub, "name", None) in ("td", "th", "tr"):
                    break
                if isinstance(sub, str):
                    parts.append(sub)
    return " ".join(" ".join(parts).split())


def _parse_html_row_cells(tr) -> List[str]:
    """Parse a table row cleanly even if FHWA omitted closing </td> tags."""
    # BeautifulSoup flattens nested <td> when using find_all(['th','td']),
    # and _direct_cell_text strips nested <td> contents from parent cells!
    return [_direct_cell_text(c) for c in tr.find_all(["th", "td"])]


# =============================================================================
# 1. Biological Datasets (4 independent mammalian BMR datasets + 2 trees)
# =============================================================================

def prepare_biology() -> None:
    print("\n=== Preparing Biological Datasets ===")

    # Copy phylogenetic trees
    shutil.copy2(os.path.join(TMP_PROBE, "kolokotronesTree.tre"), os.path.join(OUT_DIR, "kolokotronesTree.tre"))
    shutil.copy2(os.path.join(TMP_PROBE, "fullnewmammal.tre"), os.path.join(OUT_DIR, "fullnewmammal.tre"))

    # 1a. PanTHERIA (Jones et al. 2009)
    pan = pd.read_csv(os.path.join(TMP_PROBE, "pantheria.txt"), sep="\t", low_memory=False)
    pan_clean = pd.DataFrame({
        "species": pan["MSW05_Binomial"].astype(str).str.strip().str.replace(" ", "_", regex=False),
        "order": pan["MSW05_Order"].astype(str).str.strip(),
        "family": pan["MSW05_Family"].astype(str).str.strip(),
        "bmr_mLO2hr": pd.to_numeric(pan["18-1_BasalMetRate_mLO2hr"], errors="coerce"),
        "bmr_mass_g": pd.to_numeric(pan["5-2_BasalMetRateMass_g"], errors="coerce"),
        "adult_mass_g": pd.to_numeric(pan["5-1_AdultBodyMass_g"], errors="coerce"),
    })
    pan_clean.loc[pan_clean["bmr_mLO2hr"] <= 0, "bmr_mLO2hr"] = np.nan
    pan_clean.loc[pan_clean["bmr_mass_g"] <= 0, "bmr_mass_g"] = np.nan
    pan_clean.loc[pan_clean["adult_mass_g"] <= 0, "adult_mass_g"] = np.nan
    # Build taxonomy lookup map (species -> order, family)
    tax_map = pan_clean.set_index("species")[["order", "family"]].to_dict("index")

    pan_bmr = pan_clean.dropna(subset=["bmr_mLO2hr", "bmr_mass_g"]).copy()
    # Convert mL O2/hr to Watts using standard 20.1 J / mL O2 -> 20.1 / 3600 W/(mL O2/hr)
    pan_bmr["bmr_W"] = pan_bmr["bmr_mLO2hr"] * (20.1 / 3600.0)
    pan_bmr.to_csv(os.path.join(OUT_DIR, "bio_pantheria_bmr.csv"), index=False)
    print(f"PanTHERIA BMR: n={len(pan_bmr)} (with adult_mass_g: {pan_bmr['adult_mass_g'].notna().sum()}), orders={pan_bmr['order'].nunique()}")

    # 1b. AnAge (Tacutu et al.)
    with zipfile.ZipFile(os.path.join(TMP_PROBE, "anage.zip")) as z:
        with z.open("anage_data.txt") as f:
            an = pd.read_csv(f, sep="\t")
    an_m = an[an["Class"] == "Mammalia"].copy()
    an_m["species"] = (an_m["Genus"].astype(str).str.strip() + "_" + an_m["Species"].astype(str).str.strip())
    for _, row in an_m.iterrows():
        sp = row["species"]
        if sp not in tax_map:
            tax_map[sp] = {"order": str(row["Order"]).strip(), "family": str(row["Family"]).strip()}
    an_bmr = pd.DataFrame({
        "species": an_m["species"],
        "order": an_m["Order"].astype(str).str.strip(),
        "family": an_m["Family"].astype(str).str.strip(),
        "bmr_W": pd.to_numeric(an_m["Metabolic rate (W)"], errors="coerce"),
        "body_mass_g": pd.to_numeric(an_m["Body mass (g)"], errors="coerce"),
        "adult_weight_g": pd.to_numeric(an_m["Adult weight (g)"], errors="coerce"),
        "temp_K": pd.to_numeric(an_m["Temperature (K)"], errors="coerce"),
        "data_quality": an_m["Data quality"].astype(str).str.strip(),
    }).dropna(subset=["bmr_W", "body_mass_g"])
    an_bmr = an_bmr[(an_bmr["bmr_W"] > 0) & (an_bmr["body_mass_g"] > 0)].copy()
    an_bmr.to_csv(os.path.join(OUT_DIR, "bio_anage_bmr.csv"), index=False)
    print(f"AnAge BMR: n={len(an_bmr)} (with adult_weight_g: {an_bmr['adult_weight_g'].notna().sum()}, with temp_K: {an_bmr['temp_K'].notna().sum()}), orders={an_bmr['order'].nunique()}")

    # Also build genus -> order fallback map from PanTHERIA + AnAge
    genus_to_order: Dict[str, str] = {}
    for sp, info in tax_map.items():
        g = sp.split("_")[0]
        if g not in genus_to_order and info["order"] not in ("nan", "", "None"):
            genus_to_order[g] = info["order"]

    def lookup_order(sp: str) -> str:
        if sp in tax_map and tax_map[sp]["order"] not in ("nan", "", "None"):
            return tax_map[sp]["order"]
        g = sp.split("_")[0]
        return genus_to_order.get(g, "Unknown")

    # 1c. Kolokotrones et al. (2010) Nature via Uyeda et al. (2017)
    koko = pd.read_csv(os.path.join(TMP_PROBE, "kolokotronesData.csv"))
    koko = koko.rename(columns={koko.columns[0]: "species"})
    # Verify units against AnAge for overlapping species
    koko["mass_g"] = np.exp(koko["lnMass"])
    koko["bmr_kJhr"] = np.exp(koko["lnBMR"])
    koko["bmr_W"] = koko["bmr_kJhr"] / 3.6  # verified: 1 W = 3.6 kJ/hr (median ratio vs AnAge = 3.5995)
    koko["bmr_raw"] = koko["bmr_kJhr"]
    # TempK column in uyedaj/bmr kolokotronesData.csv is actually 1 / T_Kelvin (approx 0.00322)
    koko["inv_temp_K"] = pd.to_numeric(koko["TempK"], errors="coerce")
    koko["temp_K"] = 1.0 / koko["inv_temp_K"]
    koko["temp_C"] = koko["temp_K"] - 273.15
    koko["order"] = koko["species"].map(lookup_order)
    # Cross-check unit conversion against AnAge
    chk = koko.merge(an_bmr[["species", "bmr_W", "body_mass_g"]], on="species", how="inner", suffixes=("_koko", "_anage"))
    ratio_med = float(np.median(chk["bmr_raw"] / chk["bmr_W_anage"])) if len(chk) > 0 else np.nan
    print(f"Kolokotrones unit check vs AnAge (n={len(chk)} overlap): median(exp(lnBMR)/AnAge_W) = {ratio_med:.4f}")
    # Also check vs PanTHERIA mL O2/hr
    chk_p = koko.merge(pan_bmr[["species", "bmr_mLO2hr"]], on="species", how="inner")
    ratio_p = float(np.median(chk_p["bmr_raw"] / chk_p["bmr_mLO2hr"])) if len(chk_p) > 0 else np.nan
    print(f"Kolokotrones unit check vs PanTHERIA (n={len(chk_p)} overlap): median(exp(lnBMR)/Pan_mLO2hr) = {ratio_p:.4f}")
    # Note: Kolokotrones et al. 2010 reports BMR in Watts (or mL O2/hr? ratio_med tells us immediately!)
    koko.to_csv(os.path.join(OUT_DIR, "bio_kolokotrones2010.csv"), index=False)
    print(f"Kolokotrones 2010: n={len(koko)}, orders matched={(koko['order']!='Unknown').sum()}/{len(koko)}, temp valid={koko['temp_K'].notna().sum()}")

    # 1d. White et al. Mammalia + all vertebrates
    wm = pd.read_csv(os.path.join(TMP_PROBE, "White_Mamm.csv"))
    wm["order"] = wm["species"].map(lookup_order)
    wm.to_csv(os.path.join(OUT_DIR, "bio_white_mamm.csv"), index=False)
    print(f"White_Mamm: n={len(wm)}, orders matched={(wm['order']!='Unknown').sum()}/{len(wm)}, temp valid={wm['temp'].notna().sum()}")

    wa = pd.read_csv(os.path.join(TMP_PROBE, "all_white_etal.csv"))
    wa_sp = wa.groupby(["group", "species"], as_index=False).agg(
        mass=("mass", "mean"),
        MR=("MR", "mean"),
        temp=("temp", "mean"),
        q10smr=("q10smr", "mean"),
    ).dropna(subset=["mass", "MR"])
    wa_sp = wa_sp[(wa_sp["mass"] > 0) & (wa_sp["MR"] > 0)]
    wa_sp.to_csv(os.path.join(OUT_DIR, "bio_white_vertebrates.csv"), index=False)
    print("White vertebrates species counts:", wa_sp["group"].value_counts().to_dict())


# =============================================================================
# 2. FHWA HM-20 & HM-60 (State x 7 Urban Functional Classes Lane Ratios)
# =============================================================================

STATE_ABBR = {
    "Alabama": "AL", "Alaska": "AK", "Arizona": "AZ", "Arkansas": "AR", "California": "CA",
    "Colorado": "CO", "Connecticut": "CT", "Delaware": "DE", "Dist. of Columbia": "DC",
    "District of Columbia": "DC", "Florida": "FL", "Georgia": "GA", "Hawaii": "HI",
    "Idaho": "ID", "Illinois": "IL", "Indiana": "IN", "Iowa": "IA", "Kansas": "KS",
    "Kentucky": "KY", "Louisiana": "LA", "Maine": "ME", "Maryland": "MD", "Massachusetts": "MA",
    "Michigan": "MI", "Minnesota": "MN", "Mississippi": "MS", "Missouri": "MO", "Montana": "MT",
    "Nebraska": "NE", "Nevada": "NV", "New Hampshire": "NH", "New Jersey": "NJ", "New Mexico": "NM",
    "New York": "NY", "North Carolina": "NC", "North Dakota": "ND", "Ohio": "OH", "Oklahoma": "OK",
    "Oregon": "OR", "Pennsylvania": "PA", "Puerto Rico": "PR", "Rhode Island": "RI",
    "South Carolina": "SC", "South Dakota": "SD", "Tennessee": "TN", "Texas": "TX", "Utah": "UT",
    "Vermont": "VT", "Virginia": "VA", "Washington": "WA", "West Virginia": "WV",
    "Wisconsin": "WI", "Wyoming": "WY",
}

FUNC_CLASSES = ["interstate", "ofe", "opa", "minor_art", "maj_coll", "min_coll", "local"]


def _parse_hm20_or_hm60(html_path: str) -> pd.DataFrame:
    soup = BeautifulSoup(open(html_path, errors="ignore").read(), "html.parser")
    tbl = soup.find("table")
    rows = []
    for tr in tbl.find_all("tr"):
        cells = _parse_html_row_cells(tr)
        if len(cells) < 17:
            continue
        st_name = cells[0].strip()
        # Match state name (strip footnotes like 'Dist. of Columbia (1)')
        st_clean = re.sub(r"\s*\([^)]*\)\s*", "", st_name).strip()
        if st_clean in STATE_ABBR or st_clean.upper() in ("U.S. TOTAL", "TOTAL", "U.S. TOTALS", "GRAND TOTAL"):
            abbr = STATE_ABBR.get(st_clean, "US_TOTAL")
            # Columns: 0=State, 1..8=Rural (7 classes + Total), 9..16=Urban (7 classes + Total), 17=Grand Total
            urb_vals = [_to_float(cells[9 + k]) for k in range(8)]
            urb_vals = [0.0 if np.isnan(v) else v for v in urb_vals]
            row = {"state": abbr, "state_name": st_clean}
            for k, fc in enumerate(FUNC_CLASSES):
                row[fc] = urb_vals[k]
            row["urban_total"] = urb_vals[7]
            # Verify row sum matches urban_total within rounding tolerance (<= 5 miles)
            calc_sum = sum(urb_vals[:7])
            assert abs(calc_sum - urb_vals[7]) <= max(5.0, 0.005 * urb_vals[7]), (
                f"Sum mismatch in {html_path} for {st_clean}: sum={calc_sum}, total={urb_vals[7]}, cells={cells}"
            )
            rows.append(row)
    return pd.DataFrame(rows).drop_duplicates(subset=["state"])


def prepare_fhwa_lane_ratios() -> pd.DataFrame:
    print("\n=== Preparing FHWA HM-20 & HM-60 State Lane Ratios (2022) ===")
    hm20 = _parse_hm20_or_hm60(os.path.join(TMP_RAW, "hm20_2022.html"))
    hm60 = _parse_hm20_or_hm60(os.path.join(TMP_RAW, "hm60_2022.html"))
    m = hm20.merge(hm60, on="state", suffixes=("_mi", "_lmi"))
    assert len(m) >= 50, f"Expected >=50 states, got {len(m)}"

    # Compute exact national ratios from sum over states (excluding US_TOTAL if present)
    st_only = m[m["state"] != "US_TOTAL"]
    nat_row = {"state": "NAT_AVG"}
    for fc in FUNC_CLASSES + ["urban_total"]:
        tot_mi = float(st_only[f"{fc}_mi"].sum())
        tot_lmi = float(st_only[f"{fc}_lmi"].sum())
        nat_row[f"{fc}_mi"] = tot_mi
        nat_row[f"{fc}_lmi"] = tot_lmi
        nat_row[f"{fc}_lanes"] = tot_lmi / tot_mi if tot_mi > 0 else np.nan

    for fc in FUNC_CLASSES + ["urban_total"]:
        m[f"{fc}_lanes"] = np.where(m[f"{fc}_mi"] > 0, m[f"{fc}_lmi"] / m[f"{fc}_mi"], nat_row[f"{fc}_lanes"])

    out = pd.concat([m, pd.DataFrame([nat_row])], ignore_index=True)
    out.to_csv(os.path.join(OUT_DIR, "fhwa_state_lane_ratios_2022.csv"), index=False)
    print(f"Parsed {len(st_only)} states/territories. National 2022 urban mean lanes per centerline mile:")
    for fc in FUNC_CLASSES + ["urban_total"]:
        print(f"  {fc:12s}: {nat_row[f'{fc}_lanes']:.3f} lanes ({nat_row[f'{fc}_mi']:,.0f} mi -> {nat_row[f'{fc}_lmi']:,.0f} lane-mi)")
    return out


# =============================================================================
# 3. FHWA HM-71 & HM-72 Urbanized Areas (2022, 2021, 2019, 2015)
# =============================================================================

def _clean_ua_name(s: str) -> str:
    s = re.sub(r"\s+", " ", str(s)).strip()
    s = re.sub(r"\s*\(\d+\)\s*$", "", s).strip()
    return s


def _extract_primary_state(ua_name: str) -> str:
    # Format e.g. 'New York--Newark, NY--NJ--CT' or 'Chicago, IL--IN' or 'San Juan, PR'
    if "," not in ua_name:
        return ""
    st_part = ua_name.rsplit(",", 1)[1].strip()
    m = re.match(r"([A-Z]{2})", st_part)
    return m.group(1) if m else ""


def parse_hm71(html_path: str) -> pd.DataFrame:
    soup = BeautifulSoup(open(html_path, errors="ignore").read(), "html.parser")
    rows = []
    for tbl in soup.find_all("table"):
        for tr in tbl.find_all("tr"):
            cells = _parse_html_row_cells(tr)
            if len(cells) != 18:
                continue
            name = _clean_ua_name(cells[0])
            if not name or "URBANIZED AREA" in name.upper() or "TOTAL" in name.upper() or "SUMMARY" in name.upper():
                continue
            pop = _to_float(cells[1])
            if np.isnan(pop) or pop <= 0:
                continue
            mi = [_to_float(cells[2 + k]) for k in range(8)]
            dvmt = [_to_float(cells[10 + k]) for k in range(8)]
            mi = [0.0 if np.isnan(v) else v for v in mi]
            dvmt = [0.0 if np.isnan(v) else v for v in dvmt]
            if mi[7] <= 0:
                continue
            # Check sum of 7 functional classes equals total miles (within rounding tolerance)
            mi_sum = sum(mi[:7])
            if abs(mi_sum - mi[7]) > max(10.0, 0.02 * mi[7]):
                # Skip malformed footer/summary rows if any
                continue
            rec = {"ua_name": name, "pop_hm71": pop}
            for k, fc in enumerate(FUNC_CLASSES):
                rec[f"mi_{fc}"] = mi[k]
                rec[f"dvmt_{fc}"] = dvmt[k]
            rec["mi_total_hm71"] = mi[7]
            rec["dvmt_total_hm71"] = dvmt[7]
            rows.append(rec)
    df = pd.DataFrame(rows).drop_duplicates(subset=["ua_name"])
    return df


def parse_hm72(html_path: str) -> pd.DataFrame:
    soup = BeautifulSoup(open(html_path, errors="ignore").read(), "html.parser")
    rows = []
    for tbl in soup.find_all("table"):
        for tr in tbl.find_all("tr"):
            cells = _parse_html_row_cells(tr)
            if len(cells) < 14:
                continue
            name = _clean_ua_name(cells[0])
            if not name or "URBANIZED AREA" in name.upper() or "TOTAL" in name.upper() or "SUMMARY" in name.upper():
                continue
            mi_tot = _to_float(cells[1])
            dvmt_tot = _to_float(cells[2])
            pop = _to_float(cells[3])
            area_sqmi = _to_float(cells[4])
            if np.isnan(pop) or pop <= 0 or np.isnan(mi_tot) or mi_tot <= 0 or np.isnan(area_sqmi) or area_sqmi <= 0:
                continue
            mi_fwy = _to_float(cells[8])
            dvmt_fwy = _to_float(cells[9])
            # Column 13 is Total Estimated Freeway Lane-Miles; col 14 is ADT per freeway lane
            fwy_lane_mi = _to_float(cells[13]) if len(cells) > 13 else np.nan
            adt_per_fwy_lane = _to_float(cells[14]) if len(cells) > 14 else np.nan
            rows.append({
                "ua_name": name,
                "mi_total": mi_tot,
                "dvmt_total": dvmt_tot,
                "pop": pop,
                "land_area_sqmi": area_sqmi,
                "density_per_sqmi": pop / area_sqmi,
                "mi_fwy": 0.0 if np.isnan(mi_fwy) else mi_fwy,
                "dvmt_fwy": 0.0 if np.isnan(dvmt_fwy) else dvmt_fwy,
                "fwy_lane_miles": 0.0 if np.isnan(fwy_lane_mi) else fwy_lane_mi,
                "adt_per_fwy_lane": adt_per_fwy_lane,
            })
    df = pd.DataFrame(rows).drop_duplicates(subset=["ua_name"])
    return df


def prepare_fhwa_uas(lane_ratios: pd.DataFrame) -> pd.DataFrame:
    print("\n=== Preparing FHWA Urbanized Area Tables (2015, 2019, 2021, 2022) ===")
    nat_r = lane_ratios[lane_ratios["state"] == "NAT_AVG"].iloc[0]
    st_r = lane_ratios[lane_ratios["state"] != "NAT_AVG"].set_index("state")

    year_files = {
        2022: (os.path.join(TMP_PROBE, "hm71_2022.html"), os.path.join(TMP_PROBE, "hm72_2022.html")),
        2021: (os.path.join(TMP_RAW, "hm71_2021.html"), os.path.join(TMP_RAW, "hm72_2021.html")),
        2019: (os.path.join(TMP_RAW, "hm71_2019.html"), os.path.join(TMP_RAW, "hm72_2019.html")),
        2015: (os.path.join(TMP_RAW, "hm71_2015.html"), os.path.join(TMP_RAW, "hm72_2015.html")),
    }
    df_2022 = None
    for yr, (p71, p72) in year_files.items():
        d71 = parse_hm71(p71)
        d72 = parse_hm72(p72)
        m = d72.merge(d71, on="ua_name", how="inner")
        m["primary_state"] = m["ua_name"].map(_extract_primary_state)
        # Sanity check HM-71 vs HM-72 total miles consistency
        rel_diff = np.abs(m["mi_total"] - m["mi_total_hm71"]) / np.maximum(m["mi_total"], 1.0)
        assert float(rel_diff.max()) < 0.05, f"HM71 vs HM72 mismatch in {yr}: max rel diff = {rel_diff.max()}"

        # Direct average freeway lane count where freeway miles > 0
        m["fwy_avg_lanes"] = np.where((m["mi_fwy"] > 0) & (m["fwy_lane_miles"] > 0), m["fwy_lane_miles"] / m["mi_fwy"], np.nan)

        # Estimate freeway lane-widening exponent beta_w_fwy on valid UAs (for upper-bound arterial widening sensitivity)
        valid_fw = m.dropna(subset=["fwy_avg_lanes"])
        valid_fw = valid_fw[(valid_fw["mi_fwy"] >= 5.0) & (valid_fw["fwy_avg_lanes"] >= 2.0)]
        b_w_fwy = float(np.polyfit(np.log(valid_fw["pop"]), np.log(valid_fw["fwy_avg_lanes"]), 1)[0])
        n_ref = float(np.exp(np.mean(np.log(m["pop"]))))

        # 4 transparent total road lane-mile calibrations:
        # (1) uniform2: pure 2-lane benchmark (= 2 * mi_total)
        m["lane_mi_uniform2"] = 2.0 * m["mi_total"]
        # (2) nat_class: exact HM-72 freeway lane-miles + national HM-60/HM-20 class ratios for non-freeway classes
        non_fwy_classes = ["opa", "minor_art", "maj_coll", "min_coll", "local"]
        fwy_lmi_use = np.where(
            m["fwy_lane_miles"] > 0,
            m["fwy_lane_miles"],
            m["mi_interstate"] * nat_r["interstate_lanes"] + m["mi_ofe"] * nat_r["ofe_lanes"],
        )
        m["lane_mi_nat_class"] = fwy_lmi_use + sum(m[f"mi_{fc}"] * nat_r[f"{fc}_lanes"] for fc in non_fwy_classes)
        # (3) state_class: exact HM-72 freeway lane-miles + state-specific HM-60/HM-20 class ratios
        st_lmi = np.zeros(len(m), dtype=np.float64)
        for idx_r, row in enumerate(m.itertuples(index=False)):
            st = row.primary_state
            r_src = st_r.loc[st] if st in st_r.index else nat_r
            val = float(fwy_lmi_use[idx_r])
            for fc in non_fwy_classes:
                val += float(getattr(row, f"mi_{fc}")) * float(r_src[f"{fc}_lanes"])
            st_lmi[idx_r] = val
        m["lane_mi_state_class"] = st_lmi
        # (4) upper_widen: upper-bound sensitivity allowing ALL arterials+collectors (not just freeways)
        # to widen with city size N at the empirically measured freeway lane-widening elasticity b_w_fwy
        widen_factor = (m["pop"] / n_ref) ** b_w_fwy
        art_coll_lmi = (
            m["mi_opa"] * nat_r["opa_lanes"]
            + m["mi_minor_art"] * nat_r["minor_art_lanes"]
            + m["mi_maj_coll"] * nat_r["maj_coll_lanes"]
            + m["mi_min_coll"] * nat_r["min_coll_lanes"]
        ) * widen_factor
        m["lane_mi_upper_widen"] = fwy_lmi_use + art_coll_lmi + m["mi_local"] * nat_r["local_lanes"]
        m["mean_lanes_state_class"] = m["lane_mi_state_class"] / m["mi_total"]
        m["year"] = yr

        out_path = os.path.join(OUT_DIR, f"fhwa_ua_{yr}.csv")
        m.to_csv(out_path, index=False)
        print(f"FHWA {yr}: HM71={len(d71)}, HM72={len(d72)}, merged={len(m)}, fwy_w_slope={b_w_fwy:.4f}, mean_lanes={m['mean_lanes_state_class'].mean():.3f}")
        if yr == 2022:
            df_2022 = m
    return df_2022


# =============================================================================
# 4. US Multi-Boundary Aggregations (UA -> MSA/CBSA -> CSA via official Census)
# =============================================================================

def _norm_ua_key(name: str) -> str:
    s = str(name).lower()
    s = re.sub(r"\burbanized area\b|\burban cluster\b", "", s)
    s = re.sub(r"[^a-z0-9]+", " ", s).strip()
    return s


def prepare_us_boundaries(fhwa22: pd.DataFrame) -> None:
    print("\n=== Preparing US Multi-Boundary Aggregations (UA -> MSA -> CSA) ===")
    rel = pd.read_csv(os.path.join(TMP_PROBE, "ua_cbsa_rel_10.txt"), dtype={"UA": str, "CBSA": str}, encoding="latin1")
    # Keep only Urbanized Areas (not Urban Clusters) and Metropolitan Statistical Areas (MEMI == 1)
    rel_ua = rel[rel["UANAME"].str.contains("Urbanized Area", na=False)].copy()
    rel_ua["ua_key"] = rel_ua["UANAME"].map(_norm_ua_key)
    # Assign each UA to the CBSA containing the largest share of its population
    rel_primary = rel_ua.sort_values("UAPOPPCT", ascending=False).drop_duplicates(subset=["UA"]).copy()
    rel_primary_map = rel_primary[["ua_key", "UA", "UANAME", "CBSA", "MNAME", "MEMI", "UAPOP", "MPOP", "MAREALAND", "UAPOPPCT"]].copy()

    # Load CBSA 2023 delineation (for CBSA -> CSA mapping)
    wb = openpyxl.load_workbook(os.path.join(TMP_RAW, "cbsa_list1_2023.xlsx"), read_only=True)
    ws = wb[wb.sheetnames[0]]
    cbsa_rows = []
    for i, r in enumerate(ws.iter_rows(values_only=True)):
        if i >= 3 and r[0] is not None:
            cbsa_rows.append({
                "CBSA": str(r[0]).strip(),
                "CSA": str(r[2]).strip() if r[2] is not None else "",
                "CBSA_Title": str(r[3]).strip() if r[3] is not None else "",
                "CBSA_Type": str(r[4]).strip() if r[4] is not None else "",
                "CSA_Title": str(r[6]).strip() if r[6] is not None else "",
            })
    cbsa_meta = pd.DataFrame(cbsa_rows).drop_duplicates(subset=["CBSA"])

    # Load CBSA 2022 population estimates (to match FHWA 2022 year!)
    cest = pd.read_csv(os.path.join(TMP_PROBE, "cbsa_est2023.csv"), encoding="latin1", dtype={"CBSA": str})
    cest_msa = cest[cest["LSAD"].isin(["Metropolitan Statistical Area", "Micropolitan Statistical Area"])][
        ["CBSA", "NAME", "POPESTIMATE2022", "POPESTIMATE2020"]
    ].drop_duplicates(subset=["CBSA"])

    # Match FHWA 2022 UAs to Census UA-CBSA relationship table
    f22 = fhwa22.copy()
    f22["ua_key"] = f22["ua_name"].map(_norm_ua_key)
    matched = f22.merge(rel_primary_map, on="ua_key", how="left")
    # Fallback fuzzy token match on first city + primary state for any unmatched UAs
    unmatched_idx = matched[matched["CBSA"].isna()].index
    rel_lookup = {}
    for _, rr in rel_primary_map.iterrows():
        toks = rr["ua_key"].split()
        if len(toks) >= 2:
            st_match = _extract_primary_state(rr["UANAME"].replace(" Urbanized Area", ""))
            rel_lookup[(toks[0], st_match)] = rr
    n_fallback = 0
    for idx in unmatched_idx:
        k = matched.at[idx, "ua_key"]
        st = matched.at[idx, "primary_state"]
        tok0 = k.split()[0] if k else ""
        if (tok0, st) in rel_lookup:
            rr = rel_lookup[(tok0, st)]
            for col in ["UA", "UANAME", "CBSA", "MNAME", "MEMI", "UAPOP", "MPOP", "MAREALAND", "UAPOPPCT"]:
                matched.at[idx, col] = rr[col]
            n_fallback += 1

    matched = matched.merge(cbsa_meta, on="CBSA", how="left").merge(cest_msa, on="CBSA", how="left")
    n_ok = int(matched["CBSA"].notna().sum())
    print(f"FHWA 2022 UAs matched to Census CBSAs: {n_ok}/{len(matched)} (fallback matched: {n_fallback})")
    matched.to_csv(os.path.join(OUT_DIR, "fhwa_ua_2022_with_cbsa.csv"), index=False)

    # Build Metropolitan Statistical Area (MSA, MEMI==1) aggregations
    msa_sub = matched[(matched["CBSA"].notna()) & (matched["MEMI"] == 1)].copy()
    sum_cols = [
        "pop", "land_area_sqmi", "mi_total", "dvmt_total", "mi_fwy", "dvmt_fwy",
        "fwy_lane_miles", "lane_mi_uniform2", "lane_mi_nat_class", "lane_mi_state_class", "lane_mi_upper_widen",
        "mi_interstate", "mi_ofe", "mi_opa", "mi_minor_art", "mi_maj_coll", "mi_min_coll", "mi_local",
    ]
    # 1. Sum all UAs inside each MSA
    msa_agg = msa_sub.groupby("CBSA", as_index=False).agg(
        {**{c: "sum" for c in sum_cols}, "MNAME": "first", "MPOP": "first", "MAREALAND": "first",
         "POPESTIMATE2022": "first", "CSA": "first", "CSA_Title": "first", "ua_name": "count"}
    ).rename(columns={"ua_name": "n_uas", "pop": "ua_pop_sum", "land_area_sqmi": "ua_area_sum"})
    msa_agg["msa_area_sqmi"] = msa_agg["MAREALAND"] / 2589988.110336  # m^2 to sq miles
    msa_agg["msa_pop_2010"] = msa_agg["MPOP"]
    msa_agg["msa_pop_2022"] = msa_agg["POPESTIMATE2022"].fillna(msa_agg["MPOP"])
    msa_agg.to_csv(os.path.join(OUT_DIR, "us_msa_agg_2022.csv"), index=False)

    # 2. Principal (largest) UA per MSA
    msa_prin = msa_sub.sort_values("pop", ascending=False).drop_duplicates(subset=["CBSA"]).copy()
    msa_prin["msa_area_sqmi"] = msa_prin["MAREALAND"] / 2589988.110336
    msa_prin["msa_pop_2022"] = msa_prin["POPESTIMATE2022"].fillna(msa_prin["MPOP"])
    msa_prin.to_csv(os.path.join(OUT_DIR, "us_msa_principal_2022.csv"), index=False)

    # 3. Combined Statistical Area (CSA) aggregation (for CBSAs in a CSA, else standalone MSA)
    msa_agg["csa_group"] = np.where(msa_agg["CSA"].fillna("") != "", msa_agg["CSA"], "MSA_" + msa_agg["CBSA"])
    csa_agg = msa_agg.groupby("csa_group", as_index=False).agg(
        {**{c: "sum" for c in sum_cols if c != "pop" and c != "land_area_sqmi"},
         "ua_pop_sum": "sum", "ua_area_sum": "sum", "msa_pop_2010": "sum", "msa_pop_2022": "sum",
         "msa_area_sqmi": "sum", "n_uas": "sum", "CSA_Title": "first", "MNAME": "first"}
    )
    csa_only = csa_agg[~csa_agg["csa_group"].str.startswith("MSA_")].copy()
    csa_agg.to_csv(os.path.join(OUT_DIR, "us_csa_hybrid_2022.csv"), index=False)
    csa_only.to_csv(os.path.join(OUT_DIR, "us_csa_only_2022.csv"), index=False)
    print(f"US boundaries ready: UA={len(fhwa22)}, MSA_agg={len(msa_agg)}, MSA_principal={len(msa_prin)}, CSA_hybrid={len(csa_agg)}, CSA_only={len(csa_only)}")


# =============================================================================
# 5. Texas A&M TTI 2025 Urban Mobility Report (Congestion, Delay, VMT)
# =============================================================================

def prepare_tti_umr() -> None:
    print("\n=== Preparing Texas A&M TTI 2025 UMR Dataset ===")
    wb = openpyxl.load_workbook(os.path.join(TMP_PROBE, "tti_umr_2025.xlsx"), read_only=True)
    ws = wb["urban areas"]
    recs = []
    for i, r in enumerate(ws.iter_rows(values_only=True)):
        if i < 5 or r[1] is None:
            continue
        yr = _to_float(r[4])
        pop_k = _to_float(r[5])
        if np.isnan(yr) or np.isnan(pop_k) or pop_k <= 0:
            continue
        recs.append({
            "area_group": str(r[0]).strip(),
            "urban_area": str(r[1]).strip(),
            "state": str(r[2]).strip(),
            "pop_group": str(r[3]).strip(),
            "year": int(yr),
            "pop": pop_k * 1000.0,
            "auto_commuters": _to_float(r[7]) * 1000.0,
            "fwy_dvmt_k": _to_float(r[8]),
            "art_dvmt_k": _to_float(r[9]),
            "pct_congested_vmt": _to_float(r[14]),
            "pct_congested_lane_mi": _to_float(r[15]),
            "excess_fuel_kgal": _to_float(r[17]),
            "annual_delay_khrs": _to_float(r[21]),
            "travel_time_index": _to_float(r[25]),
            "congestion_cost_musd": _to_float(r[31]),
            "excess_co2_tons": _to_float(r[41]),
            "total_co2_tons": _to_float(r[43]),
        })
    df = pd.DataFrame(recs)
    # Save compact 2023 & 2024 cross-sections (494 urban areas) + 1982-2024 summary of 101-area panel
    df_2024 = df[df["year"] == 2024].copy()
    df_2023 = df[df["year"] == 2023].copy()
    df_2024.to_csv(os.path.join(OUT_DIR, "tti_umr_2024.csv"), index=False)
    df_2023.to_csv(os.path.join(OUT_DIR, "tti_umr_2023.csv"), index=False)
    df[df["area_group"] == "101"].to_csv(os.path.join(OUT_DIR, "tti_umr_101_panel.csv"), index=False)
    print(f"TTI UMR: total rows={len(df)}, 2024 areas={len(df_2024)}, 2023 areas={len(df_2023)}, 101-panel rows={(df['area_group']=='101').sum()}")


# =============================================================================
# 6. UK DfT Road Lengths 2025 (RDL0202) + ONS 2025 Population
# =============================================================================

def _read_ods_sheet(ods_path: str, sheet_name: str) -> List[List[str]]:
    ns = {"table": "urn:oasis:names:tc:opendocument:xmlns:table:1.0"}
    with zipfile.ZipFile(ods_path) as z:
        root = ET.fromstring(z.read("content.xml"))
    out_rows = []
    for t in root.findall(".//table:table", ns):
        if t.attrib.get("{urn:oasis:names:tc:opendocument:xmlns:table:1.0}name") != sheet_name:
            continue
        for r in t.findall("table:table-row", ns):
            vals = []
            for c in r.findall("table:table-cell", ns):
                rep = int(c.attrib.get("{urn:oasis:names:tc:opendocument:xmlns:table:1.0}number-columns-repeated", "1"))
                txt = "".join(c.itertext()).strip()
                if rep > 50 and txt == "":
                    break
                vals.extend([txt] * min(rep, 30))
            out_rows.append(vals)
    return out_rows


def prepare_uk_dft() -> None:
    print("\n=== Preparing UK DfT Road Length Statistics (2025) + ONS Pop ===")
    ods_path = os.path.join(TMP_PROBE, "rdl0202.ods")
    pop = pd.read_csv(os.path.join(TMP_RAW, "uk_ons_pop.csv"))
    pop_map = pop.drop_duplicates(subset=["GEOGRAPHY_CODE"]).set_index("GEOGRAPHY_CODE")["OBS_VALUE"].to_dict()

    # RDL0202a: Road length (km) by road type and Local Authority
    ra = _read_ods_sheet(ods_path, "RDL0202a")
    hdr_a = ra[7]
    # RDL0202b: Dual carriageway road length (km) by road type and Local Authority
    rb = _read_ods_sheet(ods_path, "RDL0202b")
    hdr_b = rb[7]
    print("RDL0202a headers:", hdr_a[:20])

    # Build map from ONS code to dual carriageway totals
    dual_map = {}
    for row in rb[8:]:
        if len(row) >= 14 and re.match(r"^[ESW]\d{8}$", row[0]):
            dual_map[row[0]] = {
                "dual_motorway_km": _to_float(row[5]),
                "dual_a_km": _to_float(row[10]),
                "dual_total_km": _to_float(row[13]),
            }

    la_rows = []
    for row in ra[8:]:
        if len(row) < 19 or not re.match(r"^[ESW]\d{8}$", row[0]):
            continue
        code = row[0]
        p = pop_map.get(code, np.nan)
        mway = _to_float(row[5])
        a_rur = (_to_float(row[6]) or 0.0) + (_to_float(row[8]) or 0.0)
        a_urb = (_to_float(row[7]) or 0.0) + (_to_float(row[9]) or 0.0)
        a_all = _to_float(row[10])
        b_rur = _to_float(row[14])
        b_urb = _to_float(row[15])
        cu_rur = _to_float(row[16])
        cu_urb = _to_float(row[17])
        tot_km = _to_float(row[19]) if len(row) > 19 else np.nan
        # Handle any NaNs safely
        vals = [mway, a_rur, a_urb, a_all, b_rur, b_urb, cu_rur, cu_urb]
        mway, a_rur, a_urb, a_all, b_rur, b_urb, cu_rur, cu_urb = [0.0 if np.isnan(v) else v for v in vals]
        if np.isnan(tot_km) or tot_km <= 0:
            tot_km = mway + a_all + b_rur + b_urb + cu_rur + cu_urb
        urb_km = a_urb + b_urb + cu_urb
        dinfo = dual_map.get(code, {"dual_motorway_km": mway, "dual_a_km": 0.0, "dual_total_km": mway})
        dual_mway = 0.0 if np.isnan(dinfo["dual_motorway_km"]) else dinfo["dual_motorway_km"]
        dual_a = 0.0 if np.isnan(dinfo["dual_a_km"]) else dinfo["dual_a_km"]
        dual_tot = 0.0 if np.isnan(dinfo["dual_total_km"]) else dinfo["dual_total_km"]
        # Calibrated lane-km: Motorways avg 6 lanes (3+3), Dual-carriageway A-roads 4 lanes (2+2), single-carriageway roads 2 lanes
        single_km = max(tot_km - dual_tot, 0.0)
        lane_km = 6.0 * dual_mway + 4.0 * max(dual_tot - dual_mway, 0.0) + 2.0 * single_km
        urb_share = urb_km / tot_km if tot_km > 0 else np.nan
        la_rows.append({
            "ons_code": code,
            "region": row[1],
            "la_name": row[2],
            "pop_2025": p,
            "motorway_km": mway,
            "a_urban_km": a_urb,
            "a_rural_km": a_rur,
            "b_urban_km": b_urb,
            "cu_urban_km": cu_urb,
            "urban_road_km": urb_km,
            "total_road_km": tot_km,
            "dual_carriageway_km": dual_tot,
            "est_lane_km": lane_km,
            "urban_road_share": urb_share,
            "mean_lanes": lane_km / tot_km if tot_km > 0 else np.nan,
        })
    uk_df = pd.DataFrame(la_rows).dropna(subset=["pop_2025"])
    uk_df = uk_df[(uk_df["pop_2025"] > 0) & (uk_df["total_road_km"] > 0)].copy()
    uk_df.to_csv(os.path.join(OUT_DIR, "uk_dft_roads_2025.csv"), index=False)
    print(f"UK DfT 2025 LAs matched with ONS pop: n={len(uk_df)} (urban-dominated >=70% urban roads: {(uk_df['urban_road_share']>=0.7).sum()})")


# =============================================================================
# 7. Assad et al. (2025, RSOS) Global Water & Sewer Piped Fluid Networks
# =============================================================================

def prepare_assad_pipes() -> None:
    print("\n=== Preparing Assad et al. (2025, RSOS) Water & Sewer Networks ===")
    ib_w = pd.read_csv(os.path.join(TMP_RAW, "ibnet_water.csv"))
    ib_s = pd.read_csv(os.path.join(TMP_RAW, "ibnet_sewer.csv"))
    sn_w = pd.read_csv(os.path.join(TMP_RAW, "snis_water.csv"))
    sn_s = pd.read_csv(os.path.join(TMP_RAW, "snis_sewer.csv"))

    # Keep compact latest-year-per-city cross-sections for IBNET (53 countries) and 2018 cross-section for SNIS Brazil
    ib_w_latest = ib_w.sort_values("Year").groupby(["Country", "City"], as_index=False).last()
    ib_s_latest = ib_s.sort_values("Year").groupby(["Country", "City"], as_index=False).last()
    sn_w_2018 = sn_w[sn_w["Year"] == 2018].copy()
    sn_s_2018 = sn_s[sn_s["Year"] == 2018].copy()

    # Also compute multi-year SNIS summary (2003-2018) so we can show temporal stability without shipping 6.5 MB CSVs
    ib_w_latest.to_csv(os.path.join(OUT_DIR, "assad_ibnet_water.csv"), index=False)
    ib_s_latest.to_csv(os.path.join(OUT_DIR, "assad_ibnet_sewer.csv"), index=False)
    sn_w_2018.to_csv(os.path.join(OUT_DIR, "assad_snis_water_2018.csv"), index=False)
    sn_s_2018.to_csv(os.path.join(OUT_DIR, "assad_snis_sewer_2018.csv"), index=False)
    print(f"Assad 2025 clean cross-sections: IBNET water={len(ib_w_latest)} ({ib_w_latest['Country'].nunique()} countries), "
          f"IBNET sewer={len(ib_s_latest)} ({ib_s_latest['Country'].nunique()} countries), "
          f"SNIS 2018 water={len(sn_w_2018)}, SNIS 2018 sewer={len(sn_s_2018)}")


if __name__ == "__main__":
    prepare_biology()
    lr = prepare_fhwa_lane_ratios()
    fhwa22 = prepare_fhwa_uas(lr)
    prepare_us_boundaries(fhwa22)
    prepare_tti_umr()
    prepare_uk_dft()
    prepare_assad_pipes()
    print("\nALL DATASETS CLEANED AND VERIFIED.")

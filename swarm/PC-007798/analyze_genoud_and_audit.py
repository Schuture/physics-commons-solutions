#!/usr/bin/env python3
"""
PC-007798 (Part 2): Corrected Genoud et al. (2018) audited mammalian BMR analysis,
Griebeler & Werner (2016) Table S1-S20 nested-ML audit, exact FWL-corrected mixing
decomposition, equal-slopes F-test (M5 vs M3), and diagnostic figures.

Data source for Genoud et al. (2018):
  Supplementary Table S1 of Gavrilov, Golubeva & Bushuev (2023), ZooKeys 1148:1-27
  (PMC10208811, downloaded from official NCBI PMC OA S3 bucket), reproducing the
  817-row compilation of Genoud, Isler & Martin (2018), Biol. Rev. 93:404-438.
  Taxonomic audit: 1 unnamed row (row 398, RodHystricomorpha, 140.7 g) dropped;
  9 Dasypodidae (Cingulata, up to Priodontes maximus 45,190 g) mislabeled
  'RodSciuromorpha' in the spreadsheet are reassigned to their authoritative Upham (2019)
  order & family!
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import sys
import time
import zipfile
import xml.etree.ElementTree as ET
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from scipy import stats

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
import pgls  # noqa: E402
import analyze_bmr as ab  # noqa: E402

# Verified exact taxonomic synonyms & spelling fixes existing in Upham et al. (2019)
GENOUD_SYNONYMS_VERIFIED = {
    **ab.SYNONYMS,
    "taurotragus oryx": "tragelaphus oryx",
    "equus asinus": "equus africanus",
    "hydrochoeris hydrochaeris": "hydrochoerus hydrochaeris",
    "zaglossus bruijni": "zaglossus bruijnii",
    "puma yagouaroundi": "herpailurus yagouaroundi",
    "lycalopex culpaeus": "pseudalopex culpaeus",
    "manis tricuspis": "phataginus tricuspis",
    "manis tetradactyla": "phataginus tetradactyla",
    "sphiggurus villosus": "coendou spinosus",
    "galerella sanguinea": "herpestes sanguineus",
    "cryptomys mechowi": "fukomys mechowi",
    "cryptomys damarensis": "fukomys damarensis",
    "cryptomys bocagei": "fukomys bocagei",
    "cryptomys anselli": "fukomys anselli",
    "cryptomys amatus": "fukomys amatus",
    "cryptomys darlingi": "fukomys darlingi",
    "callithrix pygmaea": "cebuella pygmaea",
    "myotomys sloggetti": "otomys sloggetti",
    "myotomys unisulcatus": "otomys unisulcatus",
    "galago demidoff": "galagoides demidovii",
    "micaelamys namaquensis": "aethomys namaquensis",
    "dipodillus campestris": "gerbillus campestris",
    "dipodillus dasyurus": "gerbillus dasyurus",
    "oryzomys talamancae": "transandinomys talamancae",
    "ningaui yvonnae": "ningaui yvonneae",
    "reithrodontomys humilis": "reithrodontomys humulis",
    "erethizon dorsata": "erethizon dorsatum",
}

MARINE_SPECIES_ALL = {
    "enhydra lutris", "phoca vitulina", "pagophilus groenlandicus", "pusa hispida",
    "halichoerus grypus", "leptonychotes weddellii", "mirounga angustirostris",
    "mirounga leonina", "zalophus californianus", "callorhinus ursinus",
    "eumetopias jubatus", "arctocephalus gazella", "arctocephalus forsteri",
    "arctocephalus pusillus", "odobenus rosmarus", "cystophora cristata",
    "erignathus barbatus", "histriophoca fasciata", "monachus schauinslandi",
    "neomonachus schauinslandi", "phoca largha", "lobodon carcinophaga",
    "orcinus orca", "delphinapterus leucas", "phocoena phocoena", "tursiops truncatus",
    "trichechus manatus", "trichechus inunguis",
}

MARSUPIAL_ORDERS = {
    "Dasyuromorphia", "Didelphimorphia", "Diprotodontia", "Peramelemorphia",
    "Microbiotheria", "Notoryctemorphia", "Paucituberculata",
}


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def extract_upham_taxonomy(tips_u: List[pgls.Node]) -> Dict[str, Tuple[str, str]]:
    """Extract authoritative (Family, Order) from Upham 2019 tip label Genus_species_FAMILY_ORDER."""
    tax = {}
    for nd in tips_u:
        parts = nd.name.lstrip("_").split("_")
        if len(parts) >= 4:
            sp = f"{parts[0].lower()} {parts[1].lower()}"
            fam = parts[-2].title()
            ord_ = parts[-1].title()
            tax[sp] = (fam, ord_)
    return tax


def load_genoud_cleaned(data_dir: str, upham_tips: List[pgls.Node]) -> Tuple[pd.DataFrame, Dict]:
    gp = os.path.join(data_dir, "genoud_2018.xlsx")
    raw = pd.read_excel(gp, header=2)
    raw.columns = ["Class", "HighTaxon", "Taxon", "Species", "mass_g", "bmr_mlO2h"]
    n_raw = len(raw)
    n_null_sp = int(raw["Species"].isna().sum())
    g = raw[raw["Species"].notna()].copy()
    g["sp"] = g["Species"].astype(str).str.strip().str.lower().str.replace(r"\s+", " ", regex=True)
    g["tx_sheet"] = g["Taxon"].astype(str).str.strip().str.replace("\xa0", "", regex=False).replace({
        "Chirootera": "Chiroptera", "RodAnomaluromorphal": "RodAnomaluromorpha",
    })
    g["mass_g"] = g["mass_g"].astype(float)
    g["bmr_mlO2h"] = g["bmr_mlO2h"].astype(float)
    g["bmr_w"] = g["bmr_mlO2h"] * ab.MLO2HR_TO_W
    g = g[(g["mass_g"] > 0) & (g["bmr_w"] > 0)].drop_duplicates("sp").reset_index(drop=True)

    # Map to Upham taxonomy for authoritative Family & Order
    sp_u_set = {pgls.normalize_species_label(nd.name) for nd in upham_tips}
    u_tax = extract_upham_taxonomy(upham_tips)

    def resolve_u(sp: str) -> Optional[str]:
        if sp in sp_u_set:
            return sp
        syn = GENOUD_SYNONYMS_VERIFIED.get(sp)
        return syn if (syn and syn in sp_u_set) else None

    g["upham_sp"] = g["sp"].map(resolve_u)
    g["family"] = g["upham_sp"].map(lambda s: u_tax[s][0] if pd.notna(s) and s in u_tax else None)
    g["order_upham"] = g["upham_sp"].map(lambda s: u_tax[s][1] if pd.notna(s) and s in u_tax else None)

    # Also build MSW05-style order (splitting Cetartiodactyla -> Artiodactyla/Cetacea and Eulipotyphla -> Soricomorpha/Erinaceomorpha)
    def msw05_order(row) -> Optional[str]:
        ou = row["order_upham"]
        fm = row["family"]
        if ou is None:
            return None
        if ou == "Cetartiodactyla":
            return "Cetacea" if fm in {"Delphinidae", "Phocoenidae", "Monodontidae", "Balaenopteridae", "Physeteridae", "Iniidae", "Ziphiidae"} else "Artiodactyla"
        if ou == "Eulipotyphla":
            return "Erinaceomorpha" if fm == "Erinaceidae" else "Soricomorpha"
        return ou

    g["order"] = g.apply(msw05_order, axis=1)

    # Count sheet-vs-Upham order mismatches (catching the 9 mislabeled armadillos!)
    def sheet_ord_check(t: str) -> str:
        if t.startswith("Rod"): return "Rodentia"
        if t in ("Soricidae", "Erinaceidae"): return "Eulipotyphla"
        if t in ("Artiodactyla", "Cetacea"): return "Cetartiodactyla"
        if t == "Microbiotheriidae": return "Microbiotheria"
        return t
    mm = g[g["order_upham"].notna() & (g["tx_sheet"].map(sheet_ord_check) != g["order_upham"])]
    mislabeled_rows = mm[["sp", "tx_sheet", "family", "order_upham"]].to_dict("records")

    # Attach measured Tb from AnAge Build 15 (check BOTH raw sp and upham_sp!)
    an_path = os.path.join(data_dir, "anage", "anage_data.txt")
    an = pd.read_csv(an_path, sep="\t", low_memory=False)
    atb = an[(an["Class"] == "Mammalia") & an["Temperature (K)"].notna()].copy()
    atb["sp"] = (atb["Genus"].str.strip() + " " + atb["Species"].str.strip()).str.lower()
    atb["upham_sp"] = atb["sp"].map(resolve_u)
    tb_by_sp = atb.drop_duplicates("sp").set_index("sp")["Temperature (K)"].to_dict()
    tb_by_usp = atb[atb["upham_sp"].notna()].drop_duplicates("upham_sp").set_index("upham_sp")["Temperature (K)"].to_dict()
    g["tb_k"] = g["sp"].map(tb_by_sp)
    miss_tb = g["tb_k"].isna() & g["upham_sp"].notna()
    g.loc[miss_tb, "tb_k"] = g.loc[miss_tb, "upham_sp"].map(tb_by_usp)

    # Also attach AnAge Data quality where available
    g["data_quality"] = "genoud2018"
    g["source"] = "genoud2018"
    g["x"] = np.log10(g["mass_g"].values)
    g["y"] = np.log10(g["bmr_w"].values)

    audit = {
        "n_rows_raw": n_raw,
        "n_dropped_null_species": n_null_sp,
        "n_unique_named_species": len(g),
        "n_matched_upham2019": int(g["upham_sp"].notna().sum()),
        "n_unmatched_upham2019": int(g["upham_sp"].isna().sum()),
        "unmatched_species": sorted(g[g["upham_sp"].isna()]["sp"].tolist()),
        "n_with_measured_AnAge_Tb": int(g["tb_k"].notna().sum()),
        "n_sheet_order_mismatches_fixed": len(mislabeled_rows),
        "mislabeled_rows_fixed": mislabeled_rows,
        "sha256_genoud_2018_xlsx": sha256_file(gp),
    }
    return g, audit


def audit_griebeler_2016(docx_path: str) -> Dict:
    """Parse Tables S1-S20 from Griebeler & Werner (2016) ECE3-6-8352-s001.docx and flag nested-ML AICc violations."""
    z = zipfile.ZipFile(docx_path)
    root = ET.fromstring(z.read("word/document.xml"))
    ns = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
    body = root.find("w:body", ns)

    def fnum(s: str) -> Optional[float]:
        s = s.replace(" ", "").replace("−", "-").replace("–", "-").replace(",", ".")
        try:
            return float(s)
        except Exception:
            return None

    cur_title = ""
    records = []
    for el in body:
        tag = el.tag.split("}")[-1]
        if tag == "p":
            t = "".join(el.itertext()).strip()
            if t.startswith("Supporting Information Table") or t.startswith("Table S"):
                cur_title = t[:120]
        elif tag == "tbl" and "S21" not in cur_title:
            rows = [["".join(tc.itertext()).strip() for tc in tr.findall("w:tc", ns)] for tr in el.findall(".//w:tr", ns)]
            d = {}
            for r in rows[1:]:
                if len(r) >= 17:
                    m = re.sub(r"\s+", "", r[0])
                    d[m] = {
                        "N": r[1], "b2": r[8], "b2_ci": r[9], "b2_p": r[10],
                        "lam": r[14], "rse": r[15], "aicc": r[16], "daicc": r[17] if len(r) > 17 else "",
                    }
            # Extract taxon label
            m_t = re.search(r"Table (S\d+)\.\s*Metabolic scaling in ([^.]+)\.", cur_title)
            tab_id = m_t.group(1) if m_t else cur_title[:10]
            taxon = m_t.group(2).strip() if m_t else cur_title[:40]
            for lin, quad in [("LPGLS", "CPGLS"), ("LT,PGLS", "CT,PGLS")]:
                if lin in d and quad in d:
                    dl, dq = d[lin], d[quad]
                    al, aq = fnum(dl["aicc"]), fnum(dq["aicc"])
                    n_val = fnum(dl["N"])
                    k_lin = 4 if lin == "LPGLS" else 5
                    if al is not None and aq is not None and n_val is not None:
                        # Necessary nested-ML upper bound: AICc(quad) - AICc(lin) <= penalty_diff
                        def pen(k, n):
                            return 2.0 * k + 2.0 * k * (k + 1.0) / max(0.5, n - k - 1.0)
                        bound = pen(k_lin + 1, n_val) - pen(k_lin, n_val)
                        diff = aq - al
                        status = "VIOLATES_NESTED_ML" if diff > bound + 0.5 else "consistent"
                    elif dq["daicc"].strip():
                        diff = None
                        bound = None
                        status = dq["daicc"].strip()
                    else:
                        diff = None
                        bound = None
                        status = "missing"
                    records.append({
                        "table": tab_id, "taxon": taxon, "pair": f"{lin}->{quad}",
                        "N": int(n_val) if n_val else None,
                        "lam_lin": dl["lam"], "lam_quad": dq["lam"],
                        "b2": dq["b2"], "b2_p": dq["b2_p"],
                        "aicc_lin": dl["aicc"], "aicc_quad": dq["aicc"],
                        "daicc_quad_minus_lin": float(diff) if diff is not None else None,
                        "nested_ml_max_daicc": float(bound) if bound is not None else None,
                        "status": status,
                    })
    n_viol = sum(1 for r in records if r["status"] == "VIOLATES_NESTED_ML")
    n_div = sum(1 for r in records if "div" in r["status"].lower())
    n_inf = sum(1 for r in records if r["aicc_quad"] and "inf" in r["aicc_quad"].lower())
    return {
        "total_pgls_lin_vs_quad_pairs": len(records),
        "n_violates_nested_ml_bound": n_viol,
        "n_div": n_div,
        "n_lam_outside_0_1": sum(
            1 for r in records
            for lv in (fnum(r["lam_lin"]), fnum(r["lam_quad"]))
            if lv is not None and (lv < 0.0 or lv > 1.0)
        ),
        "records": records,
    }


def equal_slopes_test(d: pd.DataFrame, C: np.ndarray, t_mode: str) -> Dict:
    """Compare M3 (order int + common slope + x^2) vs M5 (order int + order slopes + x^2)."""
    X3, n3 = ab.design_matrix(d, mode="M3", t_mode=t_mode)
    X5, n5 = ab.design_matrix(d, mode="M5", t_mode=t_mode)
    f3 = pgls.fit_pgls(d["y"].values, X3, C, model="lambda", col_names=n3)
    f5 = pgls.fit_pgls(d["y"].values, X5, C, model="lambda", col_names=n5)
    s_idx = [i for i, nm in enumerate(n5) if nm.startswith("slope_")]
    L = np.zeros((len(s_idx) - 1, len(n5)))
    for k in range(len(s_idx) - 1):
        L[k, s_idx[0]] = 1.0
        L[k, s_idx[k + 1]] = -1.0
    F_s, q_s, df2_s, p_s = pgls.wald_f_test(f5, L)
    lrt = 2.0 * (f5["loglik"] - f3["loglik"])
    lrt_p = float(stats.chi2.sf(max(0.0, lrt), df=len(s_idx) - 1))
    return {
        "M3_aicc": f3["aicc"], "M5_aicc": f5["aicc"],
        "daicc_M5_minus_M3": float(f5["aicc"] - f3["aicc"]),
        "M3_b2": float(f3["beta"][n3.index("x2")]), "M3_b2_se": float(f3["se"][n3.index("x2")]), "M3_b2_p": float(f3["pval"][n3.index("x2")]),
        "M5_b2": float(f5["beta"][n5.index("x2")]), "M5_b2_se": float(f5["se"][n5.index("x2")]), "M5_b2_p": float(f5["pval"][n5.index("x2")]),
        "wald_F_equal_slopes": {"F": F_s, "q": q_s, "df2": df2_s, "p": p_s},
        "lrt_equal_slopes": {"stat": float(lrt), "df": len(s_idx) - 1, "p": lrt_p},
    }


def make_figures(out_dir: str, d_an: pd.DataFrame, C_an: np.ndarray, d_gn: pd.DataFrame, C_gn: np.ndarray, d_gt: pd.DataFrame, C_gt: np.ndarray, pwr_an: Dict, pwr_gn: Dict) -> None:
    """Create 3 compact, publication-grade diagnostic figures."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig_dir = os.path.join(out_dir, "figures")
    os.makedirs(fig_dir, exist_ok=True)

    # Fig 1: Within-order residual curve (M4 residuals + binned means + quadratic curve) for AnAge-Tb & Genoud-Tb & Genoud-All
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.2), sharey=True)
    panels = [
        (axes[0], d_an, C_an, "invT", "AnAge Build 15 + Tb\n(N=%d, K=%d)" % (len(d_an), d_an["order"].nunique())),
        (axes[1], d_gt, C_gt, "invT", "Genoud (2018) + AnAge Tb\n(N=%d, K=%d)" % (len(d_gt), d_gt["order"].nunique())),
        (axes[2], d_gn, C_gn, "none", "Genoud (2018) All (no Tb)\n(N=%d, K=%d)" % (len(d_gn), d_gn["order"].nunique())),
    ]
    for ax, d_cur, C_cur, tm, title in panels:
        X5, n5 = ab.design_matrix(d_cur, mode="M5", t_mode=tm)
        f5 = pgls.fit_pgls(d_cur["y"].values, X5, C_cur, model="lambda", col_names=n5)
        j2 = n5.index("x2")
        b2, se2, p2 = f5["beta"][j2], f5["se"][j2], f5["pval"][j2]
        # Partial residual for x^2 relative to linear M4 terms inside M5
        x = d_cur["x"].values
        r_part = d_cur["y"].values - X5 @ f5["beta"] + b2 * (x - x.mean()) ** 2
        ax.scatter(x, r_part, s=9, alpha=0.35, color="#3b6ea5", edgecolors="none")
        # Binned means (0.5 dex bins with n>=5)
        bins = np.arange(0.0, 6.5, 0.5)
        bx, by, bs = [], [], []
        for lo, hi in zip(bins[:-1], bins[1:]):
            m = (x >= lo) & (x < hi)
            if m.sum() >= 5:
                bx.append(x[m].mean()); by.append(r_part[m].mean()); bs.append(r_part[m].std() / np.sqrt(m.sum()))
        ax.errorbar(bx, by, yerr=1.96 * np.array(bs), fmt="o", color="#111111", ms=4.5, capsize=2, lw=1.1, label="0.5-dex bin mean (±95% CI)")
        xg = np.linspace(x.min(), x.max(), 200)
        xc = xg - x.mean()
        yg = b2 * xc ** 2
        ax.plot(xg, yg, color="#c0392b", lw=2.0, label=f"M5: β₂={b2:+.4f}±{se2:.4f}\n(p={p2:.3g}, λ={f5['param']:.2f})")
        ax.fill_between(xg, (b2 - 1.96 * se2) * xc ** 2, (b2 + 1.96 * se2) * xc ** 2, color="#c0392b", alpha=0.14)
        ax.axhline(0.0, color="#777777", ls="--", lw=0.8)
        ax.set_xlabel("log₁₀[Body mass (g)]")
        ax.set_title(title, fontsize=10)
        ax.legend(fontsize=7.5, loc="upper left", frameon=True)
        ax.set_ylim(-0.55, 0.65)
    axes[0].set_ylabel("Partial residual (dex) around order lines")
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "within_order_curvature.png"), dpi=160)
    plt.close(fig)

    # Fig 2: Individual order β₂ forest plot (Genoud 2018 noT vs AnAge+Tb) + power curve
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.0, 5.2))
    # Select orders with n>=10 and span>=1.4 in Genoud
    ord_rows = []
    for o in sorted(d_gn["order"].unique()):
        sub = d_gn[d_gn["order"] == o].reset_index(drop=True)
        span = sub["x"].max() - sub["x"].min()
        if len(sub) < 10 or span < 1.4:
            continue
        idx = np.where(d_gn["order"].values == o)[0]
        xm = sub["x"].values - sub["x"].mean()
        f = pgls.fit_pgls(sub["y"].values, np.column_stack([np.ones(len(sub)), xm, xm ** 2]), C_gn[np.ix_(idx, idx)], model="lambda")
        ord_rows.append((o, len(sub), span, f["beta"][2], f["se"][2]))
    ord_rows.sort(key=lambda t: t[3])
    yy = np.arange(len(ord_rows))
    ax1.errorbar([r[3] for r in ord_rows], yy, xerr=[1.96 * r[4] for r in ord_rows], fmt="o", color="#2c3e50", capsize=3, lw=1.3, label="Genoud (2018), PGLS(λ)")
    ax1.axvline(0.0, color="#777777", ls="--", lw=1.0)
    ax1.axvline(0.0294, color="#c0392b", ls=":", lw=1.3, label="Kolokotrones (2010) β₂=0.0294")
    ax1.set_yticks(yy)
    ax1.set_yticklabels([f"{r[0]} (n={r[1]}, {r[2]:.1f} dex)" for r in ord_rows], fontsize=8.5)
    ax1.set_xlabel("Within-order quadratic coefficient β₂ (±95% CI)")
    ax1.set_title("Per-order curvature estimates (wide orders)", fontsize=10)
    ax1.legend(fontsize=7.5, loc="lower right")
    ax1.set_xlim(-0.22, 0.35)

    # Power comparison: individual orders vs pooled M5 at true β₂ = 0.0294
    pw_items = [("POOLED M5 (all orders)", pwr_gn["pooled"]["all_orders_M5"]["results"]["0.0294"]["power_exact_t"], "#c0392b")]
    for o, info in sorted(pwr_gn["groups"].items(), key=lambda kv: kv[1]["results"]["0.0294"]["power_exact_t"], reverse=True):
        pw_items.append((f"{o} ({info['n']}, {info['span_decades']:.1f}d)", info["results"]["0.0294"]["power_exact_t"], "#3b6ea5"))
    yp = np.arange(len(pw_items))[::-1]
    ax2.barh(yp, [x[1] for x in pw_items], color=[x[2] for x in pw_items], alpha=0.88)
    ax2.axvline(0.80, color="#111111", ls="--", lw=0.9, label="80% power threshold")
    ax2.set_yticks(yp)
    ax2.set_yticklabels([x[0] for x in pw_items], fontsize=7.5)
    ax2.set_xlabel("Exact power to detect β₂ = 0.0294 (α = 0.05)")
    ax2.set_title("Statistical power: single order vs pooled M5\n(Genoud 2018, Upham 2019, PGLS λ)", fontsize=10)
    ax2.set_xlim(0.0, 1.02)
    ax2.legend(fontsize=8, loc="lower right")
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "order_forest_and_power.png"), dpi=160)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-dir", default=".tmp/PC-007798/data")
    parser.add_argument("--out-dir", default="submission/PC-007798")
    parser.add_argument("--n-sim", type=int, default=500)
    args = parser.parse_args()

    t0 = time.time()
    print("[1/5] Loading trees & cleaned Genoud (2018) + AnAge + PanTHERIA...")
    trees = ab.load_trees(args.data_dir)
    r_u, tips_u, sp_u, _ = trees["upham2019"]
    r_a, tips_a, sp_a, _ = trees["alvarez2022"]

    gen, gen_audit = load_genoud_cleaned(args.data_dir, tips_u)
    gen.to_csv(os.path.join(args.out_dir, "data", "genoud2018_cleaned_with_anage_tb.csv"), index=False)

    # Also patch SYNONYMS in ab for prepare_sample to use verified Genoud synonyms
    ab.SYNONYMS.update(GENOUD_SYNONYMS_VERIFIED)

    out: Dict = {"genoud_audit": gen_audit}

    print("[2/5] Running Griebeler & Werner (2016) Table S1-S20 nested-ML audit...")
    out["griebeler_2016_audit"] = audit_griebeler_2016(os.path.join(args.data_dir, "griebeler_s001.docx"))

    print("[3/5] Running full Genoud (2018) PGLS suites (all-noT, +AnAgeTb, both trees, Upham-orders vs MSW05-orders)...")
    # A) Genoud ALL (no Tb, Upham 2019, MSW05 orders n>=5)
    d_gn, C_gn, info_gn = ab.prepare_sample(gen, trees["upham2019"], group_col="order", min_group_n=5, require_tb=False)
    out["genoud_all_noT_upham"] = {
        "n": len(d_gn), "n_orders": int(d_gn["order"].nunique()), "tree_info": info_gn,
        "models": ab.run_model_summary(d_gn, C_gn, t_mode="none"),
        "equal_slopes_M5_vs_M3": equal_slopes_test(d_gn, C_gn, t_mode="none"),
        "mixing_lambda": ab.curvature_mixing_decomposition(d_gn, C_gn, t_mode="none"),
        "mixing_ols": ab.curvature_mixing_decomposition(d_gn, C_gn, t_mode="none", lam=0.0),
    }

    # B) Genoud + measured AnAge Tb (Upham 2019, MSW05 orders n>=5)
    d_gt, C_gt, info_gt = ab.prepare_sample(gen, trees["upham2019"], group_col="order", min_group_n=5, require_tb=True)
    out["genoud_tb_upham"] = {
        "n": len(d_gt), "n_orders": int(d_gt["order"].nunique()), "tree_info": info_gt,
        "models_withT": ab.run_model_summary(d_gt, C_gt, t_mode="invT"),
        "models_noT": ab.run_model_summary(d_gt, C_gt, t_mode="none", pgls_models=("ols", "lambda"), compute_reml=False, compute_ci=False),
        "equal_slopes_M5_vs_M3": equal_slopes_test(d_gt, C_gt, t_mode="invT"),
        "mixing_lambda": ab.curvature_mixing_decomposition(d_gt, C_gt, t_mode="invT"),
        "mixing_ols": ab.curvature_mixing_decomposition(d_gt, C_gt, t_mode="invT", lam=0.0),
    }

    # C) Genoud on Alvarez-Carretero (2022) + Upham Cetartiodactyla/Eulipotyphla orders check
    cross_g = {}
    for label, gcol, tree_k, req_t, tm in [
        ("genoud_all_upham_orderUpham", "order_upham", "upham2019", False, "none"),
        ("genoud_all_alvarez_orderMSW05", "order", "alvarez2022", False, "none"),
        ("genoud_tb_upham_orderUpham", "order_upham", "upham2019", True, "invT"),
        ("genoud_tb_alvarez_orderMSW05", "order", "alvarez2022", True, "invT"),
        ("genoud_tb_alvarez_orderUpham", "order_upham", "alvarez2022", True, "invT"),
        ("genoud_all_noMarine_upham", "order", "upham2019", False, "none"),
        ("genoud_tb_noMarine_upham", "order", "upham2019", True, "invT"),
    ]:
        src_df = gen[~gen["sp"].isin(MARINE_SPECIES_ALL)] if "noMarine" in label else gen
        dc, Cc, _ = ab.prepare_sample(src_df, trees[tree_k], group_col=gcol, min_group_n=5, require_tb=req_t)
        X1, n1 = ab.design_matrix(dc, group_col=gcol, mode="M1", t_mode=tm)
        X4, _ = ab.design_matrix(dc, group_col=gcol, mode="M4", t_mode=tm)
        X5, n5 = ab.design_matrix(dc, group_col=gcol, mode="M5", t_mode=tm)
        f1 = pgls.fit_pgls(dc["y"].values, X1, Cc, model="lambda", col_names=n1)
        f4 = pgls.fit_pgls(dc["y"].values, X4, Cc, model="lambda")
        f5 = pgls.fit_pgls(dc["y"].values, X5, Cc, model="lambda", col_names=n5)
        f5_ou = pgls.fit_pgls(dc["y"].values, X5, Cc, model="ou", col_names=n5)
        j1, j5 = n1.index("x2"), n5.index("x2")
        cross_g[label] = {
            "n": len(dc), "n_orders": int(dc[gcol].nunique()),
            "M1_lam": f1["param"], "M1_b2": float(f1["beta"][j1]), "M1_se": float(f1["se"][j1]), "M1_p": float(f1["pval"][j1]),
            "M5_lam": f5["param"], "M5_b2": float(f5["beta"][j5]), "M5_se": float(f5["se"][j5]), "M5_p": float(f5["pval"][j5]),
            "M5_dAICc_vs_M4": float(f5["aicc"] - f4["aicc"]),
            "M5_OU_alpha": f5_ou["param"], "M5_OU_b2": float(f5_ou["beta"][j5]), "M5_OU_se": float(f5_ou["se"][j5]), "M5_OU_p": float(f5_ou["pval"][j5]),
        }
    out["genoud_cross_checks"] = cross_g

    # D) Genoud Rodentia suborders (cleanly fixed — no armadillos!) & Carnivora marine vs terrestrial & Artiodactyla
    sub_res = {}
    # Rodentia suborders (from tx_sheet, restricted to true Upham RODENTIA!)
    rod = d_gn[d_gn["order"] == "Rodentia"].copy()
    rod_rows = []
    for tx in ["RodMyomorpha", "RodSciuromorpha", "RodHystricomorpha", "RodCastorimorpha"]:
        sub = rod[rod["tx_sheet"] == tx].reset_index(drop=True)
        idx = np.where((d_gn["order"].values == "Rodentia") & (d_gn["tx_sheet"].values == tx))[0]
        xm = sub["x"].values - sub["x"].mean()
        f = pgls.fit_pgls(sub["y"].values, np.column_stack([np.ones(len(sub)), xm, xm ** 2]), C_gn[np.ix_(idx, idx)], model="lambda")
        rod_rows.append({"suborder": tx, "n": len(sub), "min_g": float(sub["mass_g"].min()), "max_g": float(sub["mass_g"].max()), "span": float(xm.max() - xm.min()), "lam": f["param"], "b2": float(f["beta"][2]), "se": float(f["se"][2]), "p": float(f["pval"][2])})
    sub_res["rodentia_suborders_genoud_noT"] = rod_rows
    # Also pooled within-Rodentia suborder M5
    rod_all = d_gn[(d_gn["order"] == "Rodentia") & d_gn["tx_sheet"].isin(["RodMyomorpha", "RodSciuromorpha", "RodHystricomorpha", "RodCastorimorpha"])].reset_index(drop=True)
    idx_r = np.where((d_gn["order"].values == "Rodentia") & d_gn["tx_sheet"].isin(["RodMyomorpha", "RodSciuromorpha", "RodHystricomorpha", "RodCastorimorpha"]).values)[0]
    Xr, nr = ab.design_matrix(rod_all, group_col="tx_sheet", mode="M5", t_mode="none")
    fr = pgls.fit_pgls(rod_all["y"].values, Xr, C_gn[np.ix_(idx_r, idx_r)], model="lambda", col_names=nr)
    jr = nr.index("x2")
    sub_res["rodentia_pooled_suborders_M5"] = {"n": len(rod_all), "lam": fr["param"], "b2": float(fr["beta"][jr]), "se": float(fr["se"][jr]), "p": float(fr["pval"][jr])}

    # Carnivora: all vs terrestrial vs terrestrial-no-bears (Ursidae hibernate!)
    car = d_gn[d_gn["order"] == "Carnivora"].reset_index(drop=True)
    car_rows = []
    for lbl, sub in [
        ("all_Carnivora", car),
        ("terrestrial_drop_marine", car[~car["sp"].isin(MARINE_SPECIES_ALL)]),
        ("terrestrial_drop_Ursidae", car[~car["sp"].isin(MARINE_SPECIES_ALL) & (car["family"] != "Ursidae")]),
        ("drop_Mustelidae_and_marine", car[~car["sp"].isin(MARINE_SPECIES_ALL) & (car["family"] != "Mustelidae")]),
        ("Caniformia_terrestrial", car[~car["sp"].isin(MARINE_SPECIES_ALL) & (car["family"].isin(["Canidae","Mustelidae","Procyonidae","Mephitidae","Ailuridae","Ursidae"]))]),
        ("Feliformia", car[car["family"].isin(["Felidae","Herpestidae","Viverridae","Hyaenidae","Eupleridae","Nandiniidae"])]),
    ]:
        sub = sub.reset_index(drop=True)
        Cs, _ = pgls.build_vcv_matrix(r_u, tips_u, sp_u, sub["tree_sp"].tolist())
        xm = sub["x"].values - sub["x"].mean()
        f1 = pgls.fit_pgls(sub["y"].values, np.column_stack([np.ones(len(sub)), xm]), Cs, model="lambda")
        f2 = pgls.fit_pgls(sub["y"].values, np.column_stack([np.ones(len(sub)), xm, xm ** 2]), Cs, model="lambda")
        car_rows.append({"subset": lbl, "n": len(sub), "span": float(xm.max() - xm.min()), "lam": f2["param"], "b1": float(f1["beta"][1]), "b2": float(f2["beta"][2]), "se": float(f2["se"][2]), "p": float(f2["pval"][2])})
    sub_res["carnivora_checks_genoud_noT"] = car_rows

    # Artiodactyla (with & without Camelus dromedarius, and with Cetacea = Cetartiodactyla)
    art_rows = []
    for lbl, sub in [
        ("Artiodactyla_all", d_gn[d_gn["order"] == "Artiodactyla"]),
        ("Artiodactyla_drop_Camelus", d_gn[(d_gn["order"] == "Artiodactyla") & (d_gn["sp"] != "camelus dromedarius")]),
        ("Cetartiodactyla_all", d_gn[d_gn["order_upham"] == "Cetartiodactyla"]),
    ]:
        sub = sub.reset_index(drop=True)
        Cs, _ = pgls.build_vcv_matrix(r_u, tips_u, sp_u, sub["tree_sp"].tolist())
        xm = sub["x"].values - sub["x"].mean()
        f = pgls.fit_pgls(sub["y"].values, np.column_stack([np.ones(len(sub)), xm, xm ** 2]), Cs, model="lambda")
        art_rows.append({"subset": lbl, "n": len(sub), "span": float(xm.max() - xm.min()), "lam": f["param"], "b2": float(f["beta"][2]), "se": float(f["se"][2]), "p": float(f["pval"][2])})
    sub_res["artiodactyla_checks_genoud_noT"] = art_rows
    out["genoud_subclade_checks"] = sub_res

    print("[4/5] Running Genoud LOO, individual orders, heterogeneity, family/clade, robust, hinge/RCS-4 & power...")
    def full_extras(d_cur: pd.DataFrame, C_cur: np.ndarray, t_mode: str) -> Dict:
        orders = sorted(d_cur["order"].unique().tolist())
        loo = []
        for drop_o in orders:
            msk = d_cur["order"].values != drop_o
            sub = d_cur[msk].reset_index(drop=True)
            idx = np.where(msk)[0]
            X5s, n5s = ab.design_matrix(sub, mode="M5", t_mode=t_mode)
            fs = pgls.fit_pgls(sub["y"].values, X5s, C_cur[np.ix_(idx, idx)], model="lambda", col_names=n5s)
            j = n5s.index("x2")
            loo.append({"dropped": drop_o, "n": len(sub), "lam": fs["param"], "b2": float(fs["beta"][j]), "se": float(fs["se"][j]), "p": float(fs["pval"][j])})
        # Individual orders
        ind = []
        for o in orders:
            msk = d_cur["order"].values == o
            sub = d_cur[msk].reset_index(drop=True)
            idx = np.where(msk)[0]
            xm = sub["x"].values - sub["x"].mean()
            c1 = [np.ones(len(sub)), xm]
            c2 = [np.ones(len(sub)), xm, xm ** 2]
            if t_mode == "invT":
                tc = sub["invT_c"].values - sub["invT_c"].mean()
                c1.append(tc); c2.append(tc)
            f1 = pgls.fit_pgls(sub["y"].values, np.column_stack(c1), C_cur[np.ix_(idx, idx)], model="lambda")
            f2 = pgls.fit_pgls(sub["y"].values, np.column_stack(c2), C_cur[np.ix_(idx, idx)], model="lambda")
            ind.append({
                "order": o, "n": len(sub), "min_g": float(sub["mass_g"].min()), "max_g": float(sub["mass_g"].max()),
                "span_dec": float(xm.max() - xm.min()), "lam_lin": f1["param"], "b1": float(f1["beta"][1]), "b1_se": float(f1["se"][1]),
                "lam_quad": f2["param"], "b2": float(f2["beta"][2]), "b2_se": float(f2["se"][2]), "b2_p": float(f2["pval"][2]),
                "daicc": float(f2["aicc"] - f1["aicc"]),
            })
        # Heterogeneity across wide orders (n>=10, span>=1.5)
        wq = [r["order"] for r in ind if r["n"] >= 10 and r["span_dec"] >= 1.5]
        Xh, nh = ab.design_matrix(d_cur, mode="M5_het", t_mode=t_mode, order_quad_groups=wq)
        X5, n5 = ab.design_matrix(d_cur, mode="M5", t_mode=t_mode)
        f5 = pgls.fit_pgls(d_cur["y"].values, X5, C_cur, model="lambda", col_names=n5)
        fh = pgls.fit_pgls(d_cur["y"].values, Xh, C_cur, model="lambda", col_names=nh)
        qi = [i for i, nm in enumerate(nh) if nm.startswith("quad_")]
        Leq = np.zeros((len(qi) - 1, len(nh)))
        for k in range(len(qi) - 1):
            Leq[k, qi[0]] = 1.0; Leq[k, qi[k + 1]] = -1.0
        Feq, qeq, df2eq, peq = pgls.wald_f_test(fh, Leq)
        # Drop Rodentia+Carnivora & wide orders >=2.5 & >=3.0 & Eutheria/Marsupialia & Family n>=5
        subs = {}
        for nm_s, msk in [
            ("drop_Rodentia+Carnivora", ~d_cur["order"].isin(["Rodentia", "Carnivora"]).values),
            ("drop_Chiroptera+Soricomorpha", ~d_cur["order"].isin(["Chiroptera", "Soricomorpha"]).values),
            ("Eutheria_only", ~d_cur["order"].isin(MARSUPIAL_ORDERS | {"Monotremata"}).values),
            ("Marsupialia_only", d_cur["order"].isin(MARSUPIAL_ORDERS).values),
            ("wide_span>=2.5", d_cur["order"].isin([r["order"] for r in ind if r["span_dec"] >= 2.5]).values),
            ("wide_span>=3.0", d_cur["order"].isin([r["order"] for r in ind if r["span_dec"] >= 3.0]).values),
        ]:
            sub = d_cur[msk].copy()
            kg = sub["order"].value_counts()[lambda s: s >= 5].index.tolist()
            km = msk & d_cur["order"].isin(kg).values
            sub = d_cur[km].reset_index(drop=True)
            if len(sub) < 20 or len(kg) < 2: continue
            idx = np.where(km)[0]
            X5s, n5s = ab.design_matrix(sub, mode="M5", t_mode=t_mode)
            fs = pgls.fit_pgls(sub["y"].values, X5s, C_cur[np.ix_(idx, idx)], model="lambda", col_names=n5s)
            j = n5s.index("x2")
            subs[nm_s] = {"n": len(sub), "n_orders": len(kg), "lam": fs["param"], "b2": float(fs["beta"][j]), "se": float(fs["se"][j]), "p": float(fs["pval"][j])}
        # Family n>=5
        dfam, Cfam, _ = ab.prepare_sample(gen, trees["upham2019"], group_col="family", min_group_n=5, require_tb=(t_mode != "none"))
        X5f, n5f = ab.design_matrix(dfam, group_col="family", mode="M5", t_mode=t_mode)
        ff = pgls.fit_pgls(dfam["y"].values, X5f, Cfam, model="lambda", col_names=n5f)
        jf = n5f.index("x2")
        subs["families_n>=5"] = {"n": len(dfam), "n_groups": int(dfam["family"].nunique()), "lam": ff["param"], "b2": float(ff["beta"][jf]), "se": float(ff["se"][jf]), "p": float(ff["pval"][jf])}
        # Huber IRLS
        bh, seh = ab.huber_gls(d_cur["y"].values, X5, C_cur, f5["param"])
        j5 = n5.index("x2")
        th = float(bh[j5] / seh[j5])
        ph = float(2.0 * stats.t.sf(abs(th), df=len(d_cur) - X5.shape[1]))
        # Hinge scan
        X4, _ = ab.design_matrix(d_cur, mode="M4", t_mode=t_mode)
        f4 = pgls.fit_pgls(d_cur["y"].values, X4, C_cur, model="lambda")
        hinges = []
        for mc in [15, 30, 50, 100, 150, 300, 500, 1000, 3000, 10000, 30000]:
            xc = float(np.log10(mc))
            if (d_cur["x"] < xc).sum() < 10 or (d_cur["x"] > xc).sum() < 10: continue
            Xh2, nh2 = ab.design_matrix(d_cur, mode="hinge", t_mode=t_mode, knot_x=xc)
            fh2 = pgls.fit_pgls(d_cur["y"].values, Xh2, C_cur, model="lambda", col_names=nh2)
            jh = nh2.index("hinge")
            hinges.append({"knot_g": mc, "gamma": float(fh2["beta"][jh]), "se": float(fh2["se"][jh]), "p": float(fh2["pval"][jh]), "daicc_vs_M4": float(fh2["aicc"] - f4["aicc"])})
        # Piecewise quad at 150g
        xc150 = float(np.log10(150.0))
        Xpq = np.column_stack([X4, np.minimum(0.0, d_cur["x"].values - xc150) ** 2, np.maximum(0.0, d_cur["x"].values - xc150) ** 2])
        fpq = pgls.fit_pgls(d_cur["y"].values, Xpq, C_cur, model="lambda")
        # Nonlinear Ballesteros & Packard
        nl = {
            "M2_aicc": pgls.fit_pgls(d_cur["y"].values, ab.design_matrix(d_cur, mode="M2", t_mode=t_mode)[0], C_cur, model="lambda")["aicc"],
            "M3_aicc": pgls.fit_pgls(d_cur["y"].values, ab.design_matrix(d_cur, mode="M3", t_mode=t_mode)[0], C_cur, model="lambda")["aicc"],
            "M4_aicc": f4["aicc"],
            "M5_aicc": f5["aicc"],
            "ballesteros": ab.fit_nonlinear_scaling(d_cur, C_cur, kind="ballesteros", t_mode=t_mode),
            "packard75": ab.fit_nonlinear_scaling(d_cur, C_cur, kind="packard75", t_mode=t_mode),
        }
        return {
            "loo": loo, "individual_orders": ind,
            "heterogeneity": {"wide_orders": wq, "F_equal_b2": Feq, "q": qeq, "df2": df2eq, "p": peq, "daicc_vs_M5": float(fh["aicc"] - f5["aicc"])},
            "subsets": subs, "huber_M5": {"b2": float(bh[j5]), "se": float(seh[j5]), "p": ph},
            "hinges": hinges,
            "piecewise_quad_150g": {"b2_lo": float(fpq["beta"][-2]), "se_lo": float(fpq["se"][-2]), "p_lo": float(fpq["pval"][-2]), "b2_hi": float(fpq["beta"][-1]), "se_hi": float(fpq["se"][-1]), "p_hi": float(fpq["pval"][-1]), "daicc_vs_M4": float(fpq["aicc"] - f4["aicc"])},
            "nonlinear": nl,
        }

    out["genoud_all_extras"] = full_extras(d_gn, C_gn, "none")
    out["genoud_tb_extras"] = full_extras(d_gt, C_gt, "invT")

    # Equal-slopes test on AnAge-Tb too, plus power analysis on Genoud-All & Genoud-Tb!
    ds = ab.load_datasets(args.data_dir)
    d_an, C_an, _ = ab.prepare_sample(ds["anage_tb"], trees["upham2019"], min_group_n=5, require_tb=True)
    out["anage_tb_equal_slopes_M5_vs_M3"] = equal_slopes_test(d_an, C_an, t_mode="invT")

    print(f"[5/5] Power analysis (Genoud all & Genoud+Tb, B={args.n_sim}) + figures...")
    pwr_gn = ab.power_analysis(d_gn, C_gn, t_mode="none", n_sim=args.n_sim)
    pwr_gt = ab.power_analysis(d_gt, C_gt, t_mode="invT", n_sim=args.n_sim)
    pwr_an = ab.power_analysis(d_an, C_an, t_mode="invT", n_sim=args.n_sim)
    out["power_genoud_all_noT"] = pwr_gn
    out["power_genoud_tb"] = pwr_gt

    # Also compute exact AnAge-Tb + Genoud-All matched species table for verification
    d_gn[["sp", "tree_sp", "order", "order_upham", "family", "tx_sheet", "mass_g", "bmr_w", "tb_k"]].to_csv(
        os.path.join(args.out_dir, "data", "genoud2018_matched_upham.csv"), index=False
    )

    make_figures(args.out_dir, d_an, C_an, d_gn, C_gn, d_gt, C_gt, pwr_an, pwr_gn)

    # Also compute exact meta-summary of order-by-order slopes (M5) across AnAge-Tb, Genoud-Tb, Genoud-All
    # Plus exact pooled M1 & M5 predictions of local slope beta(M) = b1 + 2*b2*log10(M) at 5g, 50g, 150g, 1kg, 10kg, 100kg!
    def slope_summary(d_cur: pd.DataFrame, C_cur: np.ndarray, t_mode: str) -> Dict:
        X1, n1 = ab.design_matrix(d_cur, mode="M1", t_mode=t_mode)
        f1 = pgls.fit_pgls(d_cur["y"].values, X1, C_cur, model="lambda", col_names=n1)
        b1, b2 = float(f1["beta"][n1.index("x")]), float(f1["beta"][n1.index("x2")])
        cov1 = f1["cov_beta"][np.ix_([n1.index("x"), n1.index("x2")], [n1.index("x"), n1.index("x2")])]
        out_m = {}
        for mg in [5, 10, 50, 150, 1000, 10000, 100000, 300000]:
            xv = float(np.log10(mg))
            g = np.array([1.0, 2.0 * xv])
            out_m[f"{mg}g"] = {"beta": float(g @ np.array([b1, b2])), "se": float(np.sqrt(g @ cov1 @ g))}
        X5, n5 = ab.design_matrix(d_cur, mode="M5", t_mode=t_mode)
        f5 = pgls.fit_pgls(d_cur["y"].values, X5, C_cur, model="lambda", col_names=n5)
        b2_5 = float(f5["beta"][n5.index("x2")]); se2_5 = float(f5["se"][n5.index("x2")])
        return {"M1_b1": b1, "M1_b2": b2, "M1_local_slopes": out_m, "M5_b2": b2_5, "M5_b2_se": se2_5, "M5_slope_shift_per_decade": 2.0 * b2_5, "M5_slope_shift_over_4dec": 8.0 * b2_5, "M5_slope_shift_over_4dec_se": 8.0 * se2_5}

    out["local_slope_summaries"] = {
        "anage_tb_upham": slope_summary(d_an, C_an, "invT"),
        "genoud_tb_upham": slope_summary(d_gt, C_gt, "invT"),
        "genoud_all_noT_upham": slope_summary(d_gn, C_gn, "none"),
    }

    out_json = os.path.join(args.out_dir, "results_genoud_and_audit.json")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"[DONE] Wrote {out_json} and figures in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()

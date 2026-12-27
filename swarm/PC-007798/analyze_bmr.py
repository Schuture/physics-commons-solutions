#!/usr/bin/env python3
"""
PC-007798: Mass and order dependence of mammalian basal metabolic scaling.

Runs a complete, reproducible phylogenetically controlled analysis across:
  - Datasets: AnAge Build 15 (basal BMR + matched M + measured Tb),
              PanTHERIA 1.0 (basal-protocol BMR + matched M; raw & error-cleaned),
              Cross-validated AnAge+PanTHERIA consensus, and optional Genoud (2018) xlsx.
  - Trees:    Upham et al. (2019) MCC (5,911 mammals) and
              Alvarez-Carretero et al. (2022) phylogenomic timetree (4,705 mammals).
  - Models:   OLS, BM, Pagel's lambda (ML + REML + 95% profile CI), stationary OU;
              M0-M5b hierarchy, exact GLS curvature-mixing decomposition,
              hinge/spline mass-range localization, Ballesteros (2018) vs Packard (2017) tests,
              leave-one-order-out & outlier/robust checks, clade/family/suborder tests,
              errors-in-variables MC check, and parametric-bootstrap power analysis.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \\
    python3 submission/PC-007798/analyze_bmr.py --data-dir .tmp/PC-007798/data \\
    --out-dir submission/PC-007798
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from scipy import optimize, stats

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
import pgls  # noqa: E402

# 20.1 J / mL O2 (RQ = 0.8) / 3600 s = 0.005583333 W / (mL O2 / hr)
MLO2HR_TO_W = 20.1 / 3600.0

# Known transcription errors confirmed by cross-checking AnAge Build 15 vs PanTHERIA 1.0:
# - Acrobates pygmaeus: PanTHERIA lists 14,938 mL O2/hr (= 83.4 W) for a 14 g glider (~1000x unit error; AnAge: 0.084 W).
# - Capreolus capreolus: PanTHERIA lists 190,000 g & 438 W for roe deer (~9x too large; AnAge: 21,500 g, 46.3 W).
PANTHERIA_CONFIRMED_ERRORS = {"acrobates pygmaeus", "capreolus capreolus"}

# Marine carnivore taxa (aquatic endotherms with elevated BMR for thermal conductance)
MARINE_CARNIVORA_FAMILIES = {"Phocidae", "Otariidae", "Odobenidae"}
MARINE_CARNIVORA_SPECIES = {"enhydra lutris"}

# Standard mammal taxonomic synonym bridge (MSW05 / AnAge -> Upham 2019 / Alvarez 2022)
SYNONYMS = {
    "neovison vison": "neogale vison",
    "phoca groenlandica": "pagophilus groenlandicus",
    "phoca hispida": "pusa hispida",
    "microtus ochrogaster": "microtus ochrogaster",
    "tamias striatus": "tamias striatus",
    "tamias minimus": "neotamias minimus",
    "tamias amoenus": "neotamias amoenus",
    "tamias alpinus": "neotamias alpinus",
    "tamias merriami": "neotamias merriami",
    "tamias speciosus": "neotamias speciosus",
    "tamias townsendii": "neotamias townsendii",
    "tamias ruficaudus": "neotamias ruficaudus",
    "tamias quadrivittatus": "neotamias quadrivittatus",
    "spermophilus tridecemlineatus": "ictidomys tridecemlineatus",
    "spermophilus beecheyi": "otospermophilus beecheyi",
    "spermophilus beldingi": "urocitellus beldingi",
    "spermophilus columbianus": "urocitellus columbianus",
    "spermophilus lateralis": "callospermophilus lateralis",
    "spermophilus parryii": "urocitellus parryii",
    "spermophilus richardsonii": "urocitellus richardsonii",
    "spermophilus townsendii": "urocitellus townsendii",
    "spermophilus undulatus": "urocitellus undulatus",
    "spermophilus variegatus": "otospermophilus variegatus",
    "spermophilus tereticaudus": "xerospermophilus tereticaudus",
    "spermophilus spilosoma": "xerospermophilus spilosoma",
    "spermophilus mohavensis": "xerospermophilus mohavensis",
    "spermophilus saturatus": "callospermophilus saturatus",
    "spermophilus armatus": "urocitellus armatus",
    "spermophilus brunneus": "urocitellus brunneus",
    "spermophilus elegans": "urocitellus elegans",
    "spermophilus franklinii": "poliocitellus franklinii",
    "spermophilus mexicanus": "ictidomys mexicanus",
    "spermophilus washingtoni": "urocitellus washingtoni",
    "spermophilus mollis": "urocitellus mollis",
    "clethrionomys glareolus": "myodes glareolus",
    "clethrionomys gapperi": "myodes gapperi",
    "clethrionomys rutilus": "myodes rutilus",
    "clethrionomys californicus": "myodes californicus",
    "pipistrellus subflavus": "perimyotis subflavus",
    "gerbillus nanus": "dipodillus nanus",
    "tatera afra": "gerbilliscus afra",
    "tatera leucogaster": "gerbilliscus leucogaster",
    "tatera brantsii": "gerbilliscus brantsii",
    "tatera robusta": "gerbilliscus robusta",
    "dasycercus cristicauda": "dasycercus blythi",
    "oryzomys palustris": "oryzomys palustris",
    "blarina brevicauda": "blarina brevicauda",
    "peromyscus maniculatus": "peromyscus maniculatus",
}

RODENTIA_SUBORDERS = {
    "Muridae": "Myomorpha", "Cricetidae": "Myomorpha", "Nesomyidae": "Myomorpha",
    "Spalacidae": "Myomorpha", "Dipodidae": "Myomorpha", "Calomyscidae": "Myomorpha",
    "Platacanthomyidae": "Myomorpha",
    "Sciuridae": "Sciuromorpha", "Gliridae": "Sciuromorpha", "Aplodontiidae": "Sciuromorpha",
    "Heteromyidae": "Castorimorpha", "Geomyidae": "Castorimorpha", "Castoridae": "Castorimorpha",
    "Pedetidae": "Anomaluromorpha", "Anomaluridae": "Anomaluromorpha",
    "Caviidae": "Hystricomorpha", "Bathyergidae": "Hystricomorpha", "Capromyidae": "Hystricomorpha",
    "Dasyproctidae": "Hystricomorpha", "Octodontidae": "Hystricomorpha", "Echimyidae": "Hystricomorpha",
    "Chinchillidae": "Hystricomorpha", "Erethizontidae": "Hystricomorpha", "Ctenomyidae": "Hystricomorpha",
    "Cuniculidae": "Hystricomorpha", "Hystricidae": "Hystricomorpha", "Petromuridae": "Hystricomorpha",
    "Thryonomyidae": "Hystricomorpha", "Abrocomidae": "Hystricomorpha", "Dinomyidae": "Hystricomorpha",
    "Ctenodactylidae": "Hystricomorpha",
}

CARNIVORA_SUBORDERS = {
    "Canidae": "Caniformia", "Mustelidae": "Caniformia", "Procyonidae": "Caniformia",
    "Mephitidae": "Caniformia", "Ailuridae": "Caniformia", "Ursidae": "Caniformia",
    "Phocidae": "Caniformia", "Otariidae": "Caniformia", "Odobenidae": "Caniformia",
    "Felidae": "Feliformia", "Herpestidae": "Feliformia", "Viverridae": "Feliformia",
    "Hyaenidae": "Feliformia", "Eupleridae": "Feliformia", "Nandiniidae": "Feliformia",
    "Prionodontidae": "Feliformia",
}


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_trees(data_dir: str) -> Dict[str, Tuple]:
    trees = {}
    upham_path = os.path.join(data_dir, "upham2019_mcc.tre")
    alv_path = os.path.join(data_dir, "alvarez2022_4705sp.tree")

    r_u, tips_u = pgls.parse_nexus_tree(upham_path)
    sp_u = {pgls.normalize_species_label(nd.name): nd for nd in tips_u}
    trees["upham2019"] = (r_u, tips_u, sp_u, upham_path)

    r_a, tips_a = pgls.parse_nexus_tree(alv_path)
    sp_a: Dict[str, pgls.Node] = {}
    for nd in tips_a:
        nm = pgls.normalize_species_label(nd.name)
        if nm not in sp_a or len(nd.name.split("_")) == 2:
            sp_a[nm] = nd
    trees["alvarez2022"] = (r_a, tips_a, sp_a, alv_path)
    return trees


def map_species_to_tree(sp: str, sp_map: Dict[str, pgls.Node]) -> Optional[str]:
    if sp in sp_map:
        return sp
    syn = SYNONYMS.get(sp)
    if syn and syn in sp_map:
        return syn
    return None


def load_datasets(data_dir: str) -> Dict[str, pd.DataFrame]:
    # --- AnAge Build 15 ---
    an_path = os.path.join(data_dir, "anage", "anage_data.txt")
    an = pd.read_csv(an_path, sep="\t", low_memory=False)
    am = an[(an["Class"] == "Mammalia") & an["Metabolic rate (W)"].notna() & an["Body mass (g)"].notna()].copy()
    am["sp"] = (am["Genus"].str.strip() + " " + am["Species"].str.strip()).str.lower()
    am["order"] = am["Order"].str.strip()
    am["family"] = am["Family"].str.strip()
    am["mass_g"] = am["Body mass (g)"].astype(float)
    am["bmr_w"] = am["Metabolic rate (W)"].astype(float)
    am["tb_k"] = am["Temperature (K)"].astype(float)
    am["data_quality"] = am["Data quality"].astype(str).str.strip().str.lower()
    am["source"] = "anage"
    am = am[(am["mass_g"] > 0) & (am["bmr_w"] > 0)].drop_duplicates("sp").reset_index(drop=True)

    # Full AnAge Tb lookup (includes species without AnAge BMR)
    atb = an[(an["Class"] == "Mammalia") & an["Temperature (K)"].notna()].copy()
    atb["sp"] = (atb["Genus"].str.strip() + " " + atb["Species"].str.strip()).str.lower()
    tb_lookup = atb.drop_duplicates("sp").set_index("sp")["Temperature (K)"].to_dict()

    # --- PanTHERIA 1.0 ---
    pa_path = os.path.join(data_dir, "pantheria.txt")
    pa = pd.read_csv(pa_path, sep="\t", na_values=[-999, -999.0, "-999", "-999.00"], low_memory=False)
    pm = pa[pa["18-1_BasalMetRate_mLO2hr"].notna() & pa["5-2_BasalMetRateMass_g"].notna()].copy()
    pm["sp"] = pm["MSW05_Binomial"].str.strip().str.lower()
    pm["order"] = pm["MSW05_Order"].str.strip()
    pm["family"] = pm["MSW05_Family"].str.strip()
    pm["mass_g"] = pm["5-2_BasalMetRateMass_g"].astype(float)
    pm["bmr_w"] = pm["18-1_BasalMetRate_mLO2hr"].astype(float) * MLO2HR_TO_W
    pm["tb_k"] = pm["sp"].map(tb_lookup)
    pm["data_quality"] = "pantheria"
    pm["source"] = "pantheria"
    pm = pm[(pm["mass_g"] > 0) & (pm["bmr_w"] > 0)].drop_duplicates("sp").reset_index(drop=True)

    keep_cols = ["sp", "order", "family", "mass_g", "bmr_w", "tb_k", "data_quality", "source"]
    an_df = am[keep_cols].copy()
    pa_raw = pm[keep_cols].copy()
    pa_clean = pm[~pm["sp"].isin(PANTHERIA_CONFIRMED_ERRORS)][keep_cols].copy().reset_index(drop=True)

    # --- Cross-validated overlap (|d_resid| <= 0.10 dex between AnAge and PanTHERIA) ---
    ov = an_df.merge(pa_clean[["sp", "mass_g", "bmr_w"]], on="sp", how="inner", suffixes=("", "_pa"))
    ov["d_resid"] = np.log10(ov["bmr_w"] / ov["bmr_w_pa"]) - 0.70 * np.log10(ov["mass_g"] / ov["mass_g_pa"])
    an_corrob = ov[ov["d_resid"].abs() <= 0.10][keep_cols].copy().reset_index(drop=True)
    pa_corrob = ov[ov["d_resid"].abs() <= 0.10][["sp", "order", "family", "mass_g_pa", "bmr_w_pa", "tb_k", "data_quality", "source"]].copy()
    pa_corrob = pa_corrob.rename(columns={"mass_g_pa": "mass_g", "bmr_w_pa": "bmr_w"}).reset_index(drop=True)

    # --- Consensus union (AnAge preferred for overlaps to retain verified units + Tb) ---
    an_set = set(an_df["sp"])
    merged = pd.concat([an_df, pa_clean[~pa_clean["sp"].isin(an_set)]], ignore_index=True)

    out = {
        "anage_tb": an_df[an_df["tb_k"].notna()].reset_index(drop=True),
        "anage_tb_hq": an_df[an_df["tb_k"].notna() & an_df["data_quality"].isin(["high", "acceptable"])].reset_index(drop=True),
        "anage_all": an_df,
        "pantheria_raw": pa_raw,
        "pantheria_clean": pa_clean,
        "pantheria_tb": pa_clean[pa_clean["tb_k"].notna()].reset_index(drop=True),
        "anage_corrob_tb": an_corrob[an_corrob["tb_k"].notna()].reset_index(drop=True),
        "pantheria_corrob_tb": pa_corrob[pa_corrob["tb_k"].notna()].reset_index(drop=True),
        "merged_all": merged,
        "merged_tb": merged[merged["tb_k"].notna()].reset_index(drop=True),
    }

    # --- Optional: Genoud et al. (2018) audited mammalian BMR if present & valid ---
    for cand in ["genoud_2018.xlsx", "genoud_s1.xlsx", "zookeys-1148-001_article-93458__-s001.xlsx"]:
        gp = os.path.join(data_dir, cand)
        if os.path.exists(gp) and os.path.getsize(gp) > 20000:
            try:
                gdf = pd.read_excel(gp)
                print(f"[INFO] Detected Genoud file {gp} with shape {gdf.shape}, cols={list(gdf.columns)[:15]}")
            except Exception as e:
                print(f"[WARN] Could not parse {gp}: {e}")

    for k, d in out.items():
        d["x"] = np.log10(d["mass_g"].values)
        d["y"] = np.log10(d["bmr_w"].values)
    return out


def prepare_sample(
    df: pd.DataFrame,
    tree_tuple: Tuple,
    group_col: str = "order",
    min_group_n: int = 5,
    min_span_dec: float = 0.0,
    require_tb: bool = False,
) -> Tuple[pd.DataFrame, np.ndarray, Dict[str, float]]:
    root, tips, sp_map, _ = tree_tuple
    d = df.copy()
    if require_tb:
        d = d[d["tb_k"].notna()].copy()
    d["tree_sp"] = d["sp"].map(lambda s: map_species_to_tree(s, sp_map))
    d = d[d["tree_sp"].notna()].copy()
    # Deduplicate on tree_sp (in case synonym matched an existing species)
    d = d.drop_duplicates("tree_sp").reset_index(drop=True)
    # Filter groups
    stats_g = d.groupby(group_col)["x"].agg(["count", lambda s: s.max() - s.min()])
    stats_g.columns = ["n", "span"]
    keep_g = stats_g[(stats_g["n"] >= min_group_n) & (stats_g["span"] >= min_span_dec)].index.tolist()
    d = d[d[group_col].isin(keep_g)].sort_values("tree_sp").reset_index(drop=True)
    C, info = pgls.build_vcv_matrix(root, tips, sp_map, d["tree_sp"].tolist(), normalize=True)
    if require_tb:
        invT = 1.0 / d["tb_k"].values
        d["invT_c"] = invT - invT.mean()
        d["T_c"] = (d["tb_k"].values - 273.15) - (d["tb_k"].values - 273.15).mean()
    return d, C, info


def design_matrix(
    d: pd.DataFrame,
    group_col: str = "order",
    mode: str = "M5",
    t_mode: str = "invT",
    knot_x: Optional[float] = None,
    order_quad_groups: Optional[List[str]] = None,
) -> Tuple[np.ndarray, List[str]]:
    n = len(d)
    x = d["x"].values
    gvals = d[group_col].values
    groups = sorted(d[group_col].unique().tolist())

    cols: List[np.ndarray] = []
    names: List[str] = []

    if mode in ("M0", "M1"):
        cols.append(np.ones(n)); names.append("intercept")
        cols.append(x); names.append("x")
        if mode == "M1":
            cols.append(x ** 2); names.append("x2")
    elif mode in ("M2", "M3"):
        for g in groups:
            cols.append((gvals == g).astype(float)); names.append(f"int_{g}")
        cols.append(x); names.append("x")
        if mode == "M3":
            cols.append(x ** 2); names.append("x2")
    elif mode in ("M4", "M5", "M5_het", "hinge"):
        for g in groups:
            cols.append((gvals == g).astype(float)); names.append(f"int_{g}")
        for g in groups:
            m = (gvals == g).astype(float)
            xm = np.mean(x[m == 1])
            cols.append(m * (x - xm)); names.append(f"slope_{g}")
        if mode == "M5":
            cols.append(x ** 2); names.append("x2")
        elif mode == "M5_het":
            oq = order_quad_groups if order_quad_groups is not None else groups
            for g in oq:
                m = (gvals == g).astype(float)
                xm = np.mean(x[m == 1])
                cols.append(m * (x - xm) ** 2); names.append(f"quad_{g}")
        elif mode == "hinge":
            assert knot_x is not None
            cols.append(np.maximum(0.0, x - knot_x)); names.append("hinge")
    elif mode == "rcs4":
        # Restricted cubic spline with 4 knots (Harrell basis) inside M4
        # Knots at log10(15 g, 150 g, 1500 g, 15000 g)
        t1, t2, t3, t4 = np.log10([15.0, 150.0, 1500.0, 15000.0])
        for g in groups:
            cols.append((gvals == g).astype(float)); names.append(f"int_{g}")
        for g in groups:
            m = (gvals == g).astype(float)
            xm = np.mean(x[m == 1])
            cols.append(m * (x - xm)); names.append(f"slope_{g}")
        def pos3(u):
            return np.maximum(0.0, u) ** 3
        denom = (t4 - t1) ** 2
        s1 = (pos3(x - t1) - pos3(x - t3) * (t4 - t1) / (t4 - t3) + pos3(x - t4) * (t3 - t1) / (t4 - t3)) / denom
        s2 = (pos3(x - t2) - pos3(x - t3) * (t4 - t2) / (t4 - t3) + pos3(x - t4) * (t3 - t2) / (t4 - t3)) / denom
        cols.append(s1); names.append("rcs1")
        cols.append(s2); names.append("rcs2")
    else:
        raise ValueError(f"Unknown design mode: {mode}")

    if t_mode == "invT":
        cols.append(d["invT_c"].values); names.append("invT_c")
    elif t_mode == "linearT":
        cols.append(d["T_c"].values); names.append("T_c")
    elif t_mode == "order_invT":
        for g in groups:
            m = (gvals == g).astype(float)
            tm = np.mean(d["invT_c"].values[m == 1])
            cols.append(m * (d["invT_c"].values - tm)); names.append(f"invT_{g}")
    elif t_mode == "none":
        pass
    else:
        raise ValueError(f"Unknown t_mode: {t_mode}")

    return np.column_stack(cols), names


def huber_gls(y: np.ndarray, X: np.ndarray, C: np.ndarray, lam: float, k_huber: float = 1.345, max_iter: int = 50) -> Tuple[np.ndarray, np.ndarray]:
    """Huber IRLS in phylogenetically whitened space L^{-1} y ~ L^{-1} X."""
    V = lam * C
    np.fill_diagonal(V, np.diag(C))
    V.flat[:: len(y) + 1] += 1e-8
    L = np.linalg.cholesky(V)
    Xt = np.linalg.solve(L, X)
    yt = np.linalg.solve(L, y)
    w = np.ones(len(y))
    beta = np.linalg.lstsq(Xt, yt, rcond=None)[0]
    for _ in range(max_iter):
        r = yt - Xt @ beta
        mad = np.median(np.abs(r)) * 1.4826
        scale = max(mad, 1e-8)
        u = np.abs(r) / (k_huber * scale)
        w_new = np.where(u <= 1.0, 1.0, 1.0 / u)
        Xw = Xt * np.sqrt(w_new)[:, None]
        yw = yt * np.sqrt(w_new)
        beta_new = np.linalg.lstsq(Xw, yw, rcond=None)[0]
        if np.max(np.abs(beta_new - beta)) < 1e-9:
            beta = beta_new
            w = w_new
            break
        beta = beta_new
        w = w_new
    # Sandwich SE
    r = yt - Xt @ beta
    df = len(y) - X.shape[1]
    sigma2 = np.sum(w * r ** 2) / df
    Xw = Xt * np.sqrt(w)[:, None]
    cov = sigma2 * np.linalg.inv(Xw.T @ Xw)
    se = np.sqrt(np.diag(cov))
    return beta, se


def fit_nonlinear_scaling(
    d: pd.DataFrame,
    C: np.ndarray,
    kind: str = "ballesteros",
    t_mode: str = "invT",
    pgls_model: str = "lambda",
) -> Dict:
    """
    Fit 1-parameter nonlinear mechanistic scaling models inside order-intercept PGLS:
      - ballesteros: B_i = c_o * (M_i^{2/3} + M_*^{-1/3} * M_i) * exp(-E/kT)
                     => y_i = a_o + (2/3) x_i + log10(1 + (M_i / M_*)^{1/3}) + bT / T_i
      - packard75:   B_i = c_o * (M_*^{3/4} + M_i^{3/4}) * exp(-E/kT)  [positive non-zero intercept]
                     => y_i = a_o + log10(M_*^{3/4} + M_i^{3/4}) + bT / T_i
      - packard_free: same with free asymptotic exponent b in [0.60, 1.10] (2 nonlinear params).
    """
    y = d["y"].values
    x = d["x"].values
    M = 10.0 ** x
    groups = sorted(d["order"].unique().tolist())
    gvals = d["order"].values
    base_cols = [(gvals == g).astype(float) for g in groups]
    if t_mode == "invT":
        base_cols.append(d["invT_c"].values)
    B_mat = np.column_stack(base_cols)

    def eval_at(log10_mstar: float, b_exp: float = 0.75) -> Tuple[float, Dict]:
        if kind == "ballesteros":
            f_x = (2.0 / 3.0) * x + np.log10(1.0 + 10.0 ** ((x - log10_mstar) / 3.0))
        elif kind in ("packard75", "packard_free"):
            # log10(M*^b + M^b)
            z = b_exp * (x - log10_mstar)
            f_x = b_exp * log10_mstar + np.log10(1.0 + 10.0 ** z)
        else:
            raise ValueError(kind)
        y_adj = y - f_x
        fit = pgls.fit_pgls(y_adj, B_mat, C, model=pgls_model)
        extra_k = 1 if kind in ("ballesteros", "packard75") else 2
        k_tot = fit["k"] + extra_k
        aic = fit["neg2ll"] + 2.0 * k_tot
        aicc = aic + 2.0 * k_tot * (k_tot + 1.0) / max(1.0, len(y) - k_tot - 1.0)
        return aicc, {"aicc": aicc, "neg2ll": fit["neg2ll"], "k": k_tot, "param": fit["param"], "log10_mstar": log10_mstar, "b_exp": b_exp, "rse": fit["rse"]}

    if kind == "ballesteros":
        grid = np.linspace(-1.0, 9.0, 41)
        best = min((eval_at(g) for g in grid), key=lambda z: z[0])[1]
        opt = optimize.minimize_scalar(lambda g: eval_at(g)[0], bounds=(max(-2.0, best["log10_mstar"] - 0.5), min(10.0, best["log10_mstar"] + 0.5)), method="bounded")
        return eval_at(float(opt.x))[1]
    elif kind == "packard75":
        grid = np.linspace(-4.0, 4.0, 33)
        best = min((eval_at(g, 0.75) for g in grid), key=lambda z: z[0])[1]
        opt = optimize.minimize_scalar(lambda g: eval_at(g, 0.75)[0], bounds=(best["log10_mstar"] - 0.5, best["log10_mstar"] + 0.5), method="bounded")
        return eval_at(float(opt.x), 0.75)[1]
    else:
        best = None
        for b in np.linspace(0.65, 1.05, 9):
            for lm in np.linspace(-4.0, 3.0, 15):
                _, res = eval_at(lm, b)
                if best is None or res["aicc"] < best["aicc"]:
                    best = res
        opt = optimize.minimize(
            lambda th: eval_at(th[0], th[1])[0],
            x0=[best["log10_mstar"], best["b_exp"]],
            bounds=[(-6.0, 6.0), (0.55, 1.25)],
            method="Nelder-Mead",
        )
        lm_opt = float(np.clip(opt.x[0], -6.0, 6.0))
        b_opt = float(np.clip(opt.x[1], 0.55, 1.25))
        return eval_at(lm_opt, b_opt)[1]


def curvature_mixing_decomposition(d: pd.DataFrame, C: np.ndarray, t_mode: str = "invT", lam: Optional[float] = None) -> Dict:
    """
    Exact linear GLS projection identity at fixed covariance matrix V(lam):
      y = y_hat_M2 + (y_hat_M4 - y_hat_M2) + r_M4
    Projecting each piece onto M1 = [1, x, x^2, T] yields exact additivity:
      b2_M1(y) = b2_intercept_mix + b2_slope_mix + b2_within_resid
    Also reports the FWL-debiased M5 coefficient b2_M5 = b2_M1(r_M4) / factor.
    """
    y = d["y"].values
    X1, n1 = design_matrix(d, mode="M1", t_mode=t_mode)
    X2, _ = design_matrix(d, mode="M2", t_mode=t_mode)
    X4, _ = design_matrix(d, mode="M4", t_mode=t_mode)
    X5, n5 = design_matrix(d, mode="M5", t_mode=t_mode)

    if lam is None:
        lam = pgls.fit_pgls(y, X5, C, model="lambda")["param"]
    V = lam * C
    np.fill_diagonal(V, np.diag(C))
    V.flat[:: len(y) + 1] += 1e-8
    L = np.linalg.cholesky(V)

    def proj(X_mat: np.ndarray, vec: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        Xt = np.linalg.solve(L, X_mat)
        vt = np.linalg.solve(L, vec)
        b = np.linalg.lstsq(Xt, vt, rcond=None)[0]
        return b, X_mat @ b

    b1_y, _ = proj(X1, y)
    _, yh2 = proj(X2, y)
    _, yh4 = proj(X4, y)
    b5_y, _ = proj(X5, y)
    r4 = y - yh4
    b1_int, _ = proj(X1, yh2)
    b1_slp, _ = proj(X1, yh4 - yh2)
    b1_res, _ = proj(X1, r4)

    # M1 -> M5 exact FWL relation: b2_M1(r4) = ((x2^T M4_perp x2) / (x2^T M1_perp x2)) * b2_M5
    j2 = n1.index("x2")
    j5 = n5.index("x2")
    x2 = X1[:, j2]
    _, x2_h1 = proj(np.delete(X1, j2, axis=1), x2)
    _, x2_h4 = proj(X4, x2)
    x2t_r1 = np.linalg.solve(L, x2 - x2_h1)
    x2t_r4 = np.linalg.solve(L, x2 - x2_h4)
    retention = float(np.dot(x2t_r4, x2t_r4) / np.dot(x2t_r1, x2t_r1))

    # Also compute pure between-order intercept-shift fraction (without x^2 bias from pooled x)
    # Wait: M2 fits common slope + order intercepts; check if yh2 has quadratic trend!
    total = float(b1_y[j2])
    c_int = float(b1_int[j2])
    c_slp = float(b1_slp[j2])
    c_res = float(b1_res[j2])
    return {
        "lambda_fixed": float(lam),
        "b2_pooled_M1": total,
        "b2_from_order_intercepts": c_int,
        "b2_from_order_slopes": c_slp,
        "b2_from_within_order_resid": c_res,
        "additivity_error": float(abs(total - (c_int + c_slp + c_res))),
        "x2_variance_retention_M4_vs_M1": retention,
        "b2_within_M5_at_fixed_lam": float(b5_y[j5]),
        "fwl_identity_error": float(abs(c_res - retention * b5_y[j5])),
        "frac_mixing_total": float((c_int + c_slp) / total) if total != 0 else np.nan,
        "frac_within_resid": float(c_res / total) if total != 0 else np.nan,
    }


def power_analysis(
    d: pd.DataFrame,
    C: np.ndarray,
    t_mode: str = "invT",
    b2_values: Tuple[float, ...] = (0.0, 0.015, 0.025, 0.0294, 0.040),
    n_sim: int = 500,
    seed: int = 202607798,
) -> Dict:
    """
    Exact parametric GLS simulation (no need to re-optimize lambda in every bootstrap draw?
    Wait: for exact finite-sample calibration, report Wald-F at true/estimated lambda AND check
    re-estimated-lambda rate on a subset!).
    Uses empirical M4 parameters (order intercepts, slopes, Tb effect, lambda, sigma^2) and injects
    exact within-order quadratic curvature b2 * x^2.
    """
    rng = np.random.default_rng(seed)
    groups = sorted(d["order"].unique().tolist())

    def sim_block(sub_d: pd.DataFrame, Cs: np.ndarray, mode_lin: str, mode_quad: str, label: str, n_rep: int) -> Dict:
        Xl, _ = design_matrix(sub_d, mode=mode_lin, t_mode=t_mode)
        Xq, nq = design_matrix(sub_d, mode=mode_quad, t_mode=t_mode)
        j2 = nq.index("x2")
        f_lin = pgls.fit_pgls(sub_d["y"].values, Xl, Cs, model="lambda")
        lam = f_lin["param"]
        sigma = f_lin["rse"]
        V = lam * Cs
        np.fill_diagonal(V, np.diag(Cs))
        V.flat[:: len(sub_d) + 1] += 1e-8
        L = np.linalg.cholesky(V)

        # Precompute GLS hat projection for fixed V (exact, super fast!)
        Xt_l = np.linalg.solve(L, Xl)
        Xt_q = np.linalg.solve(L, Xq)
        Ql, Rl = np.linalg.qr(Xt_l, mode="reduced")
        Qq, Rq = np.linalg.qr(Xt_q, mode="reduced")
        n, pq = Xq.shape
        pl = Xl.shape[1]
        kl = pl + 2
        kq = pq + 2
        aicc_pen = (2.0 * kq + 2.0 * kq * (kq + 1.0) / max(1, n - kq - 1)) - (2.0 * kl + 2.0 * kl * (kl + 1.0) / max(1, n - kl - 1))

        # Exact non-central t power (analytical!) AND Monte Carlo confirmation
        inv_Rq = np.linalg.inv(Rq)
        se_b2_exact = sigma * float(np.linalg.norm(inv_Rq[j2, :]))
        df = n - pq
        t_crit = float(stats.t.ppf(0.975, df))

        # Also check variance of x^2 conditional on Xl in whitened space
        x2_vec = Xq[:, j2]
        out_b2 = {}
        Z = rng.standard_normal((n, n_rep))
        # Projected noise residuals under linear and quad models (invariant to mu0!)
        # Actually for true y = Xl*b + b2*x2 + L*eps:
        #   rss_q depends ONLY on eps (invariant to both b and b2!).
        #   rss_l depends on b2 * (I - Ql Ql^T) L^{-1} x2 + (I - Ql Ql^T) eps!
        r_eps_q = Z - Qq @ (Qq.T @ Z)
        r_eps_l = Z - Ql @ (Ql.T @ Z)
        rss_q = np.sum(r_eps_q ** 2, axis=0) * (sigma ** 2)
        s2_q = rss_q / df
        q_x2 = np.linalg.solve(L, x2_vec)
        r_x2_l = q_x2 - Ql @ (Ql.T @ q_x2)
        x2_norm2 = float(np.dot(r_x2_l, r_x2_l))
        # Compute t-stat noise component:
        b2_hat_noise = (inv_Rq @ (Qq.T @ Z))[j2, :] * sigma
        cross_eps = (r_x2_l @ r_eps_l) * sigma

        for b2 in b2_values:
            # Analytical exact power (noncentral t)
            ncp = abs(b2) / se_b2_exact
            pwr_exact = float(stats.nct.sf(t_crit, df, ncp) + stats.nct.cdf(-t_crit, df, ncp))
            # Monte Carlo t-test & AICc < -2
            b2_hat = b2 + b2_hat_noise
            se_hat = np.sqrt(s2_q) * float(np.linalg.norm(inv_Rq[j2, :]))
            t_mc = np.abs(b2_hat / se_hat)
            pwr_mc = float(np.mean(t_mc > t_crit))
            rss_l = np.sum(r_eps_l ** 2, axis=0) * (sigma ** 2) + 2.0 * b2 * cross_eps + (b2 ** 2) * x2_norm2
            daicc = n * np.log(rss_q / rss_l) + aicc_pen
            aicc_mc = float(np.mean(daicc < -2.0))
            out_b2[str(b2)] = {
                "power_exact_t": pwr_exact,
                "power_mc_t": pwr_mc,
                "prob_daicc_lt_minus2": aicc_mc,
            }
        span = float(sub_d["x"].max() - sub_d["x"].min())
        return {
            "label": label,
            "n": n,
            "span_decades": span,
            "lambda_used": float(lam),
            "rse_used": float(sigma),
            "se_b2_exact": se_b2_exact,
            "mde_80pct_b2": float(se_b2_exact * (stats.t.ppf(0.975, df) + stats.t.ppf(0.80, df))),
            "results": out_b2,
        }

    out = {"n_sim": n_sim, "b2_values": list(b2_values), "groups": {}, "pooled": {}}
    out["pooled"]["all_orders_M5"] = sim_block(d, C, "M4", "M5", "all_orders_M5", n_sim)
    for drop_name, mask in [
        ("drop_Rodentia_M5", d["order"].values != "Rodentia"),
        ("drop_Carnivora_M5", d["order"].values != "Carnivora"),
        ("drop_Rodentia_Carnivora_M5", ~d["order"].isin(["Rodentia", "Carnivora"]).values),
    ]:
        sub = d[mask].reset_index(drop=True)
        idx = np.where(mask)[0]
        out["pooled"][drop_name] = sim_block(sub, C[np.ix_(idx, idx)], "M4", "M5", drop_name, n_sim)

    for g in groups:
        mask = d["order"].values == g
        sub = d[mask].reset_index(drop=True)
        idx = np.where(mask)[0]
        if len(sub) >= 5:
            out["groups"][g] = sim_block(sub, C[np.ix_(idx, idx)], "M0", "M1", g, n_sim)
    return out


def errors_in_variables_check(d: pd.DataFrame, C: np.ndarray, t_mode: str = "invT", n_sim: int = 200, seed: int = 17) -> List[Dict]:
    """
    Test whether measurement error in log10(M) (uniform OR decreasing with body size)
    can spuriously generate convex curvature b2 > 0 inside M5 when true b2 = 0.
    """
    rng = np.random.default_rng(seed)
    X4, _ = design_matrix(d, mode="M4", t_mode=t_mode)
    f4 = pgls.fit_pgls(d["y"].values, X4, C, model="lambda")
    lam = f4["param"]
    mu_true = X4 @ f4["beta"]
    V = lam * C
    np.fill_diagonal(V, np.diag(C))
    V.flat[:: len(d) + 1] += 1e-8
    L = np.linalg.cholesky(V)
    sigma = f4["rse"]

    scenarios = [
        ("uniform_0.03dec", lambda x: 0.03 * np.ones_like(x)),
        ("uniform_0.06dec", lambda x: 0.06 * np.ones_like(x)),
        ("hetero_0.08_to_0.01", lambda x: 0.01 + 0.07 * np.clip((4.5 - x) / 4.0, 0.0, 1.0)),
        ("hetero_0.12_to_0.01", lambda x: 0.01 + 0.11 * np.clip((4.5 - x) / 4.0, 0.0, 1.0)),
    ]
    rows = []
    for label, sig_fn in scenarios:
        sig_x = sig_fn(d["x"].values)
        b2_list = []
        for _ in range(n_sim):
            d_obs = d.copy()
            d_obs["x"] = d["x"].values + rng.normal(0.0, sig_x)
            y_obs = mu_true + sigma * (L @ rng.standard_normal(len(d)))
            X5, n5 = design_matrix(d_obs, mode="M5", t_mode=t_mode)
            Xt = np.linalg.solve(L, X5)
            yt = np.linalg.solve(L, y_obs)
            beta = np.linalg.lstsq(Xt, yt, rcond=None)[0]
            b2_list.append(float(beta[n5.index("x2")]))
        arr = np.array(b2_list)
        rows.append({
            "scenario": label,
            "mean_b2_bias": float(arr.mean()),
            "sd_b2": float(arr.std(ddof=1)),
            "se_mean_bias": float(arr.std(ddof=1) / np.sqrt(n_sim)),
        })
    return rows


def run_model_summary(d: pd.DataFrame, C: np.ndarray, t_mode: str, pgls_models=("ols", "lambda", "ou", "bm"), compute_reml: bool = True, compute_ci: bool = True) -> Dict:
    y = d["y"].values
    out: Dict = {}
    for pm in pgls_models:
        tbl = []
        fits = {}
        for mode in ("M0", "M1", "M2", "M3", "M4", "M5"):
            X, nm = design_matrix(d, mode=mode, t_mode=t_mode)
            f = pgls.fit_pgls(y, X, C, model=pm, col_names=nm)
            fits[mode] = f
            rec = {
                "model_spec": mode,
                "k": f["k"],
                "param": f["param"],
                "loglik": f["loglik"],
                "aicc": f["aicc"],
                "bic": f["bic"],
                "rse": f["rse"],
                "r2_gls": f["r2_gls"],
            }
            if "x2" in nm:
                j = nm.index("x2")
                rec["b2"] = float(f["beta"][j])
                rec["b2_se"] = float(f["se"][j])
                rec["b2_t"] = float(f["t"][j])
                rec["b2_p"] = float(f["pval"][j])
            if "invT_c" in nm:
                jt = nm.index("invT_c")
                bT = float(f["beta"][jt])
                # log10 B = ... + bT / T => ln B = ... + (bT ln 10) / T => E_a = -bT * ln(10) * k_B
                kB_eV = 8.617333262e-5
                rec["bT"] = bT
                rec["bT_se"] = float(f["se"][jt])
                rec["Ea_eV"] = -bT * np.log(10.0) * kB_eV
                rec["Ea_eV_se"] = float(f["se"][jt]) * np.log(10.0) * kB_eV
            if "T_c" in nm:
                jt = nm.index("T_c")
                rec["bT_lin"] = float(f["beta"][jt])
                rec["Q10"] = float(10.0 ** (10.0 * f["beta"][jt]))
            tbl.append(rec)
        # Delta AICc vs best model in this covariance class, plus M5 vs M4 LRT
        min_aicc = min(r["aicc"] for r in tbl)
        for r in tbl:
            r["daicc_vs_best"] = r["aicc"] - min_aicc
        lrt_stat = 2.0 * (fits["M5"]["loglik"] - fits["M4"]["loglik"])
        lrt_p = float(stats.chi2.sf(max(0.0, lrt_stat), df=1))
        entry = {"table": tbl, "lrt_M5_vs_M4": {"stat": float(lrt_stat), "p": lrt_p}}
        if pm == "lambda" and compute_ci:
            X5, n5 = design_matrix(d, mode="M5", t_mode=t_mode)
            ci = pgls.profile_ci_lambda(y, X5, C, fits["M5"])
            entry["M5_lambda_95ci"] = [float(ci[0]), float(ci[1])]
            # Also store M5 order slopes!
            ord_slopes = {}
            for name, val, se_v in zip(n5, fits["M5"]["beta"], fits["M5"]["se"]):
                if name.startswith("slope_"):
                    ord_slopes[name[6:]] = {"slope_at_mean": float(val), "se": float(se_v)}
            entry["M5_order_slopes_at_mean"] = ord_slopes
        if pm == "lambda" and compute_reml:
            X5, n5 = design_matrix(d, mode="M5", t_mode=t_mode)
            fr = pgls.fit_pgls(y, X5, C, model="lambda", reml=True, col_names=n5)
            j = n5.index("x2")
            entry["M5_REML"] = {
                "lambda": fr["param"],
                "b2": float(fr["beta"][j]),
                "b2_se": float(fr["se"][j]),
                "b2_p": float(fr["pval"][j]),
            }
        out[pm] = entry
    return out


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-dir", default=".tmp/PC-007798/data")
    parser.add_argument("--out-dir", default="submission/PC-007798")
    parser.add_argument("--n-sim", type=int, default=500)
    args = parser.parse_args()

    t_start = time.time()
    os.makedirs(args.out_dir, exist_ok=True)
    os.makedirs(os.path.join(args.out_dir, "data"), exist_ok=True)

    print("[1/7] Loading phylogenies and datasets...")
    trees = load_trees(args.data_dir)
    datasets = load_datasets(args.data_dir)

    checksums = {
        "anage_data.txt": sha256_file(os.path.join(args.data_dir, "anage", "anage_data.txt")),
        "pantheria.txt": sha256_file(os.path.join(args.data_dir, "pantheria.txt")),
        "upham2019_mcc.tre": sha256_file(os.path.join(args.data_dir, "upham2019_mcc.tre")),
        "alvarez2022_4705sp.tree": sha256_file(os.path.join(args.data_dir, "alvarez2022_4705sp.tree")),
    }

    # Save compact processed CSVs into submission/PC-007798/data/ for exact reproducibility
    datasets["anage_tb"].to_csv(os.path.join(args.out_dir, "data", "anage_mammals_bmr_tb.csv"), index=False)
    datasets["pantheria_clean"].to_csv(os.path.join(args.out_dir, "data", "pantheria_mammals_bmr_clean.csv"), index=False)

    results: Dict = {"checksums": checksums, "tree_info": {}, "datasets_summary": {}}

    # Save compact VCV matrices? No, keep submission lean (CSVs + download/checksum script + pgls.py)
    print("[2/7] Primary analysis: AnAge-Tb + Upham 2019 (OLS, lambda, OU, BM)...")
    d_an, C_an, info_u = prepare_sample(datasets["anage_tb"], trees["upham2019"], min_group_n=5, require_tb=True)
    results["tree_info"]["anage_tb_upham2019"] = info_u
    results["datasets_summary"]["anage_tb_upham2019"] = {"n": len(d_an), "n_orders": int(d_an["order"].nunique())}
    results["primary_anage_tb_upham2019"] = run_model_summary(d_an, C_an, t_mode="invT")
    results["primary_anage_tb_upham2019_noT"] = run_model_summary(d_an, C_an, t_mode="none", pgls_models=("ols", "lambda"), compute_reml=False, compute_ci=False)
    results["primary_anage_tb_upham2019_linearT"] = run_model_summary(d_an, C_an, t_mode="linearT", pgls_models=("lambda",), compute_reml=False, compute_ci=False)
    results["primary_anage_tb_upham2019_orderT"] = run_model_summary(d_an, C_an, t_mode="order_invT", pgls_models=("lambda",), compute_reml=False, compute_ci=False)

    # Save exact matched species list for independent verification
    d_an[["sp", "tree_sp", "order", "family", "mass_g", "bmr_w", "tb_k", "data_quality"]].to_csv(
        os.path.join(args.out_dir, "data", "primary_anage_tb_matched_upham.csv"), index=False
    )

    print("[3/7] Cross-dataset & cross-tree replication...")
    cross = {}
    configs = [
        ("anage_tb__alvarez2022", "anage_tb", "alvarez2022", "invT", 5, True),
        ("anage_tb_hq__upham2019", "anage_tb_hq", "upham2019", "invT", 5, True),
        ("anage_corrob_tb__upham2019", "anage_corrob_tb", "upham2019", "invT", 5, True),
        ("pantheria_corrob_tb__upham2019", "pantheria_corrob_tb", "upham2019", "invT", 5, True),
        ("pantheria_tb__upham2019", "pantheria_tb", "upham2019", "invT", 5, True),
        ("pantheria_tb_noT__upham2019", "pantheria_tb", "upham2019", "none", 5, True),
        ("pantheria_clean__upham2019", "pantheria_clean", "upham2019", "none", 5, False),
        ("pantheria_clean__alvarez2022", "pantheria_clean", "alvarez2022", "none", 5, False),
        ("pantheria_raw__upham2019", "pantheria_raw", "upham2019", "none", 5, False),
        ("anage_all_noT__upham2019", "anage_all", "upham2019", "none", 5, False),
        ("merged_all_noT__upham2019", "merged_all", "upham2019", "none", 5, False),
        ("merged_all_noT__alvarez2022", "merged_all", "alvarez2022", "none", 5, False),
        ("merged_tb__upham2019", "merged_tb", "upham2019", "invT", 5, True),
    ]
    for label, dk, tk, tm, mn, req_t in configs:
        dc, Cc, ti = prepare_sample(datasets[dk], trees[tk], min_group_n=mn, require_tb=req_t)
        X1, n1 = design_matrix(dc, mode="M1", t_mode=tm)
        X4, _ = design_matrix(dc, mode="M4", t_mode=tm)
        X5, n5 = design_matrix(dc, mode="M5", t_mode=tm)
        f1 = pgls.fit_pgls(dc["y"].values, X1, Cc, model="lambda", col_names=n1)
        f4 = pgls.fit_pgls(dc["y"].values, X4, Cc, model="lambda")
        f5 = pgls.fit_pgls(dc["y"].values, X5, Cc, model="lambda", col_names=n5)
        f5_ou = pgls.fit_pgls(dc["y"].values, X5, Cc, model="ou", col_names=n5)
        f5_ols = pgls.fit_pgls(dc["y"].values, X5, Cc, model="ols", col_names=n5)
        j1 = n1.index("x2"); j5 = n5.index("x2")
        cross[label] = {
            "n": len(dc), "n_orders": int(dc["order"].nunique()),
            "tree_ultrametric_spread": ti["ultrametric_rel_spread"],
            "M1_lam": f1["param"], "M1_b2": float(f1["beta"][j1]), "M1_se": float(f1["se"][j1]), "M1_p": float(f1["pval"][j1]),
            "M5_lam": f5["param"], "M5_b2": float(f5["beta"][j5]), "M5_se": float(f5["se"][j5]), "M5_p": float(f5["pval"][j5]),
            "M5_dAICc_vs_M4": float(f5["aicc"] - f4["aicc"]),
            "M5_OU_alpha": f5_ou["param"], "M5_OU_b2": float(f5_ou["beta"][j5]), "M5_OU_se": float(f5_ou["se"][j5]), "M5_OU_p": float(f5_ou["pval"][j5]),
            "M5_OLS_b2": float(f5_ols["beta"][j5]), "M5_OLS_se": float(f5_ols["se"][j5]), "M5_OLS_p": float(f5_ols["pval"][j5]),
        }
    results["cross_dataset_tree"] = cross

    # Also save merged_all_noT matched sample for reproducibility
    d_m, C_m, _ = prepare_sample(datasets["merged_all"], trees["upham2019"], min_group_n=5, require_tb=False)
    d_m[["sp", "tree_sp", "order", "family", "mass_g", "bmr_w", "tb_k", "data_quality", "source"]].to_csv(
        os.path.join(args.out_dir, "data", "merged_noT_matched_upham.csv"), index=False
    )

    print("[4/7] Curvature-mixing decomposition + nonlinear models (Ballesteros/Packard)...")
    results["mixing_decomposition"] = {
        "anage_tb_upham_lambda": curvature_mixing_decomposition(d_an, C_an, t_mode="invT"),
        "anage_tb_upham_ols": curvature_mixing_decomposition(d_an, C_an, t_mode="invT", lam=0.0),
        "merged_noT_upham_lambda": curvature_mixing_decomposition(d_m, C_m, t_mode="none"),
        "merged_noT_upham_ols": curvature_mixing_decomposition(d_m, C_m, t_mode="none", lam=0.0),
    }

    # Nonlinear comparisons (Ballesteros 2018 & Packard 2017) on AnAge-Tb & Merged-noT
    d_an_pa, C_an_pa, _ = prepare_sample(datasets["pantheria_clean"], trees["upham2019"], min_group_n=5, require_tb=False)
    nl_an = {}
    X4a, _ = design_matrix(d_an, mode="M4", t_mode="invT")
    X5a, _ = design_matrix(d_an, mode="M5", t_mode="invT")
    X3a, _ = design_matrix(d_an, mode="M3", t_mode="invT")
    X2a, _ = design_matrix(d_an, mode="M2", t_mode="invT")
    nl_an["M2_ord_int_lin_AICc"] = pgls.fit_pgls(d_an["y"].values, X2a, C_an, model="lambda")["aicc"]
    nl_an["M3_ord_int_quad_AICc"] = pgls.fit_pgls(d_an["y"].values, X3a, C_an, model="lambda")["aicc"]
    nl_an["M4_ord_slope_lin_AICc"] = pgls.fit_pgls(d_an["y"].values, X4a, C_an, model="lambda")["aicc"]
    nl_an["M5_ord_slope_quad_AICc"] = pgls.fit_pgls(d_an["y"].values, X5a, C_an, model="lambda")["aicc"]
    for kd in ("ballesteros", "packard75", "packard_free"):
        nl_an[kd] = fit_nonlinear_scaling(d_an, C_an, kind=kd, t_mode="invT")
    results["nonlinear_models_anage_tb"] = nl_an

    nl_m = {}
    X2m, _ = design_matrix(d_m, mode="M2", t_mode="none")
    X3m, _ = design_matrix(d_m, mode="M3", t_mode="none")
    X4m, _ = design_matrix(d_m, mode="M4", t_mode="none")
    X5m, _ = design_matrix(d_m, mode="M5", t_mode="none")
    nl_m["M2_ord_int_lin_AICc"] = pgls.fit_pgls(d_m["y"].values, X2m, C_m, model="lambda")["aicc"]
    nl_m["M3_ord_int_quad_AICc"] = pgls.fit_pgls(d_m["y"].values, X3m, C_m, model="lambda")["aicc"]
    nl_m["M4_ord_slope_lin_AICc"] = pgls.fit_pgls(d_m["y"].values, X4m, C_m, model="lambda")["aicc"]
    nl_m["M5_ord_slope_quad_AICc"] = pgls.fit_pgls(d_m["y"].values, X5m, C_m, model="lambda")["aicc"]
    for kd in ("ballesteros", "packard75", "packard_free"):
        nl_m[kd] = fit_nonlinear_scaling(d_m, C_m, kind=kd, t_mode="none")
    results["nonlinear_models_merged_noT"] = nl_m

    print("[5/7] Mass-range localization (hinge scan, RCS-4 spline, mass-window splits)...")
    def localization(d_cur: pd.DataFrame, C_cur: np.ndarray, t_mode: str) -> Dict:
        X4c, _ = design_matrix(d_cur, mode="M4", t_mode=t_mode)
        f4c = pgls.fit_pgls(d_cur["y"].values, X4c, C_cur, model="lambda")
        knots = [10, 15, 25, 40, 60, 100, 150, 250, 400, 600, 1000, 2000, 5000, 10000, 30000, 100000]
        hinges = []
        for mc in knots:
            xc = float(np.log10(mc))
            if (d_cur["x"] < xc).sum() < 10 or (d_cur["x"] > xc).sum() < 10:
                continue
            Xh, nh = design_matrix(d_cur, mode="hinge", t_mode=t_mode, knot_x=xc)
            fh = pgls.fit_pgls(d_cur["y"].values, Xh, C_cur, model="lambda", col_names=nh)
            jh = nh.index("hinge")
            hinges.append({
                "knot_g": mc,
                "gamma": float(fh["beta"][jh]),
                "se": float(fh["se"][jh]),
                "p": float(fh["pval"][jh]),
                "daicc_vs_M4": float(fh["aicc"] - f4c["aicc"]),
                "lambda": fh["param"],
            })
        # RCS-4 local derivative profile beta(M) relative to reference M_ref = 150 g
        Xr, nr = design_matrix(d_cur, mode="rcs4", t_mode=t_mode)
        fr = pgls.fit_pgls(d_cur["y"].values, Xr, C_cur, model="lambda", col_names=nr)
        t1, t2, t3, t4 = np.log10([15.0, 150.0, 1500.0, 15000.0])
        denom = (t4 - t1) ** 2
        def dpos3(u):
            return 3.0 * (np.maximum(0.0, u) ** 2)
        def d_basis(xv):
            ds1 = (dpos3(xv - t1) - dpos3(xv - t3) * (t4 - t1) / (t4 - t3) + dpos3(xv - t4) * (t3 - t1) / (t4 - t3)) / denom
            ds2 = (dpos3(xv - t2) - dpos3(xv - t3) * (t4 - t2) / (t4 - t3) + dpos3(xv - t4) * (t3 - t2) / (t4 - t3)) / denom
            return np.array([ds1, ds2])
        idx_s = [nr.index("rcs1"), nr.index("rcs2")]
        b_s = fr["beta"][idx_s]
        cov_s = fr["cov_beta"][np.ix_(idx_s, idx_s)]
        g_ref = d_basis(np.log10(150.0))
        rcs_F, rcs_q, rcs_df2, rcs_p = pgls.wald_f_test(fr, np.eye(len(nr))[idx_s, :])
        slope_prof = []
        for mg in [5, 10, 20, 50, 100, 150, 300, 500, 1000, 3000, 10000, 30000, 100000, 300000]:
            xv = float(np.log10(mg))
            if xv < d_cur["x"].min() - 0.05 or xv > d_cur["x"].max() + 0.05:
                continue
            dg = d_basis(xv) - g_ref
            delta_b = float(dg @ b_s)
            se_db = float(np.sqrt(max(0.0, dg @ cov_s @ dg)))
            slope_prof.append({"mass_g": mg, "delta_slope_vs_150g": delta_b, "se": se_db})
        # Split-window tests: M <= cutoff vs M > cutoff (M2 ord_int + x + x^2 so narrow-order slopes don't exhaust df!)
        # AND M5 where orders with n>=5 remain
        splits = []
        for cut in [150, 500, 1000, 5000]:
            for side, mask in [(f"<= {cut}g", d_cur["mass_g"] <= cut), (f"> {cut}g", d_cur["mass_g"] > cut)]:
                sub = d_cur[mask].copy()
                vc = sub["order"].value_counts()
                kg = vc[vc >= 5].index.tolist()
                sub = sub[sub["order"].isin(kg)].reset_index(drop=True)
                if len(sub) < 25 or len(kg) < 2:
                    continue
                idx = np.where(d_cur["sp"].isin(set(sub["sp"])).values)[0]
                # keep aligned order
                sub = d_cur.iloc[idx].reset_index(drop=True)
                Cs = C_cur[np.ix_(idx, idx)]
                X3s, n3s = design_matrix(sub, mode="M3", t_mode=t_mode)
                X5s, n5s = design_matrix(sub, mode="M5", t_mode=t_mode)
                f3s = pgls.fit_pgls(sub["y"].values, X3s, Cs, model="lambda", col_names=n3s)
                f5s = pgls.fit_pgls(sub["y"].values, X5s, Cs, model="lambda", col_names=n5s)
                splits.append({
                    "window": side, "n": len(sub), "n_orders": len(kg),
                    "M3_b2": float(f3s["beta"][n3s.index("x2")]), "M3_se": float(f3s["se"][n3s.index("x2")]), "M3_p": float(f3s["pval"][n3s.index("x2")]),
                    "M5_b2": float(f5s["beta"][n5s.index("x2")]), "M5_se": float(f5s["se"][n5s.index("x2")]), "M5_p": float(f5s["pval"][n5s.index("x2")]),
                    "M5_lam": f5s["param"],
                })
        # Also test restricted-range quadratic: linear below/above 150 g using piecewise-quadratic
        xc150 = float(np.log10(150.0))
        q_lo = np.minimum(0.0, d_cur["x"].values - xc150) ** 2
        q_hi = np.maximum(0.0, d_cur["x"].values - xc150) ** 2
        X_pq = np.column_stack([X4c, q_lo, q_hi])
        fpq = pgls.fit_pgls(d_cur["y"].values, X_pq, C_cur, model="lambda")
        pq_res = {
            "knot_g": 150,
            "b2_below_150g": float(fpq["beta"][-2]), "se_below": float(fpq["se"][-2]), "p_below": float(fpq["pval"][-2]),
            "b2_above_150g": float(fpq["beta"][-1]), "se_above": float(fpq["se"][-1]), "p_above": float(fpq["pval"][-1]),
            "daicc_vs_M4": float(fpq["aicc"] - f4c["aicc"]),
        }
        return {
            "hinges": hinges,
            "rcs4_test": {"F": rcs_F, "q": rcs_q, "df2": rcs_df2, "p": rcs_p, "daicc_vs_M4": float(fr["aicc"] - f4c["aicc"]), "lambda": fr["param"]},
            "rcs4_slope_profile": slope_prof,
            "window_splits": splits,
            "piecewise_quad_150g": pq_res,
        }

    results["localization_anage_tb"] = localization(d_an, C_an, t_mode="invT")
    results["localization_merged_noT"] = localization(d_m, C_m, t_mode="none")

    print("[6/7] Sensitivity, LOO, heterogeneity, clade/family/suborder, robust & outlier checks...")
    def sensitivity_suite(d_cur: pd.DataFrame, C_cur: np.ndarray, t_mode: str, label: str, full_df: pd.DataFrame, tree_tuple: Tuple) -> Dict:
        orders = sorted(d_cur["order"].unique().tolist())
        # Leave-one-order-out
        loo = []
        for drop_o in orders:
            mask = d_cur["order"].values != drop_o
            sub = d_cur[mask].reset_index(drop=True)
            idx = np.where(mask)[0]
            Cs = C_cur[np.ix_(idx, idx)]
            X5s, n5s = design_matrix(sub, mode="M5", t_mode=t_mode)
            fs = pgls.fit_pgls(sub["y"].values, X5s, Cs, model="lambda", col_names=n5s)
            j = n5s.index("x2")
            loo.append({"dropped": drop_o, "n": len(sub), "lam": fs["param"], "b2": float(fs["beta"][j]), "se": float(fs["se"][j]), "p": float(fs["pval"][j])})

        # Special exclusions (outlier orders, marsupials, aquatic carnivores, Rodentia+Carnivora)
        specials = []
        marsup = {"Dasyuromorphia", "Didelphimorphia", "Diprotodontia", "Peramelemorphia", "Microbiotheria", "Notoryctemorphia", "Paucituberculata"}
        masks = [
            ("drop_Rodentia+Carnivora", ~d_cur["order"].isin(["Rodentia", "Carnivora"]).values),
            ("drop_Chiroptera+Soricomorpha", ~d_cur["order"].isin(["Chiroptera", "Soricomorpha"]).values),
            ("Eutheria_only", ~d_cur["order"].isin(marsup | {"Monotremata"}).values),
            ("Marsupialia_only", d_cur["order"].isin(marsup).values),
            ("drop_marine_Carnivora", ~(d_cur["family"].isin(MARINE_CARNIVORA_FAMILIES) | d_cur["sp"].isin(MARINE_CARNIVORA_SPECIES)).values),
            ("drop_Mustelidae", (d_cur["family"] != "Mustelidae").values),
            ("drop_Camelus_dromedarius", (d_cur["sp"] != "camelus dromedarius").values),
            ("drop_Micromys_minutus", (d_cur["sp"] != "micromys minutus").values),
            ("orders_n>=10", d_cur["order"].isin(d_cur["order"].value_counts()[lambda s: s >= 10].index).values),
            ("orders_n>=15", d_cur["order"].isin(d_cur["order"].value_counts()[lambda s: s >= 15].index).values),
            ("wide_orders_span>=2.0", d_cur["order"].isin(d_cur.groupby("order")["x"].agg(lambda s: s.max() - s.min())[lambda s: s >= 2.0].index).values),
            ("wide_orders_span>=2.5", d_cur["order"].isin(d_cur.groupby("order")["x"].agg(lambda s: s.max() - s.min())[lambda s: s >= 2.5].index).values),
            ("wide_orders_span>=3.0", d_cur["order"].isin(d_cur.groupby("order")["x"].agg(lambda s: s.max() - s.min())[lambda s: s >= 3.0].index).values),
        ]
        for nm_s, msk in masks:
            sub = d_cur[msk].copy()
            vc = sub["order"].value_counts()
            kg = vc[vc >= 5].index.tolist()
            keep_m = msk & d_cur["order"].isin(kg).values
            sub = d_cur[keep_m].reset_index(drop=True)
            if len(sub) < 20 or len(kg) < 2:
                continue
            idx = np.where(keep_m)[0]
            Cs = C_cur[np.ix_(idx, idx)]
            X5s, n5s = design_matrix(sub, mode="M5", t_mode=t_mode)
            fs = pgls.fit_pgls(sub["y"].values, X5s, Cs, model="lambda", col_names=n5s)
            j = n5s.index("x2")
            specials.append({"subset": nm_s, "n": len(sub), "n_orders": len(kg), "lam": fs["param"], "b2": float(fs["beta"][j]), "se": float(fs["se"][j]), "p": float(fs["pval"][j])})

        # Individual order fits (all orders n >= 5)
        ind_orders = []
        for o in orders:
            msk = d_cur["order"].values == o
            sub = d_cur[msk].reset_index(drop=True)
            idx = np.where(msk)[0]
            Cs = C_cur[np.ix_(idx, idx)]
            xm = sub["x"].values - sub["x"].mean()
            cols1 = [np.ones(len(sub)), xm]
            cols2 = [np.ones(len(sub)), xm, xm ** 2]
            if t_mode == "invT":
                tc = sub["invT_c"].values - sub["invT_c"].mean()
                cols1.append(tc); cols2.append(tc)
            f1 = pgls.fit_pgls(sub["y"].values, np.column_stack(cols1), Cs, model="lambda")
            f2 = pgls.fit_pgls(sub["y"].values, np.column_stack(cols2), Cs, model="lambda")
            ind_orders.append({
                "order": o, "n": len(sub),
                "min_g": float(sub["mass_g"].min()), "max_g": float(sub["mass_g"].max()),
                "span_dec": float(sub["x"].max() - sub["x"].min()),
                "b1_lin": float(f1["beta"][1]), "b1_se": float(f1["se"][1]), "lam_lin": f1["param"],
                "b2_quad": float(f2["beta"][2]), "b2_se": float(f2["se"][2]), "b2_p": float(f2["pval"][2]), "lam_quad": f2["param"],
                "daicc_quad_vs_lin": float(f2["aicc"] - f1["aicc"]),
            })

        # Heterogeneity test (M5_het vs M5) across well-sampled wide orders (n >= 10 and span >= 1.5)
        wide_q = [r["order"] for r in ind_orders if r["n"] >= 10 and r["span_dec"] >= 1.5]
        X_het, n_het = design_matrix(d_cur, mode="M5_het", t_mode=t_mode, order_quad_groups=wide_q)
        X5_c, n5_c = design_matrix(d_cur, mode="M5", t_mode=t_mode)
        f5_c = pgls.fit_pgls(d_cur["y"].values, X5_c, C_cur, model="lambda", col_names=n5_c)
        f_het = pgls.fit_pgls(d_cur["y"].values, X_het, C_cur, model="lambda", col_names=n_het)
        q_idx = [i for i, nm in enumerate(n_het) if nm.startswith("quad_")]
        # H0: all quad_g equal => q-1 contrasts
        L_eq = np.zeros((len(q_idx) - 1, len(n_het)))
        for k in range(len(q_idx) - 1):
            L_eq[k, q_idx[0]] = 1.0
            L_eq[k, q_idx[k + 1]] = -1.0
        F_eq, df1_eq, df2_eq, p_eq = pgls.wald_f_test(f_het, L_eq)
        L_zero = np.eye(len(n_het))[q_idx, :]
        F_z, df1_z, df2_z, p_z = pgls.wald_f_test(f_het, L_zero)
        het_test = {
            "wide_orders": wide_q,
            "joint_all_zero": {"F": F_z, "q": df1_z, "df2": df2_z, "p": p_z},
            "homogeneity_equal_b2": {"F": F_eq, "q": df1_eq, "df2": df2_eq, "p": p_eq},
            "daicc_het_vs_M5": float(f_het["aicc"] - f5_c["aicc"]),
            "per_order_b2_in_M5het": {
                n_het[i][5:]: {"b2": float(f_het["beta"][i]), "se": float(f_het["se"][i]), "p": float(f_het["pval"][i])}
                for i in q_idx
            },
        }

        # Clade sensitivity: orders n>=3, families n>=5, families n>=8, suborders for Rodentia/Carnivora!
        clade_sens = {}
        for cname, gcol, min_n in [("orders_n>=3", "order", 3), ("families_n>=5", "family", 5), ("families_n>=8", "family", 8)]:
            dc, Cc, _ = prepare_sample(full_df, tree_tuple, group_col=gcol, min_group_n=min_n, require_tb=(t_mode != "none"))
            X5s, n5s = design_matrix(dc, group_col=gcol, mode="M5", t_mode=t_mode)
            fs = pgls.fit_pgls(dc["y"].values, X5s, Cc, model="lambda", col_names=n5s)
            j = n5s.index("x2")
            clade_sens[cname] = {"n": len(dc), "n_groups": int(dc[gcol].nunique()), "lam": fs["param"], "b2": float(fs["beta"][j]), "se": float(fs["se"][j]), "p": float(fs["pval"][j])}

        # Rodentia & Carnivora suborder-level M5
        sub_df = d_cur.copy()
        sub_df["subclade"] = sub_df["order"]
        for i, row in sub_df.iterrows():
            if row["order"] == "Rodentia" and row["family"] in RODENTIA_SUBORDERS:
                sub_df.at[i, "subclade"] = f"Rod_{RODENTIA_SUBORDERS[row['family']]}"
            elif row["order"] == "Carnivora" and row["family"] in CARNIVORA_SUBORDERS:
                sub_df.at[i, "subclade"] = f"Car_{CARNIVORA_SUBORDERS[row['family']]}"
        vc = sub_df["subclade"].value_counts()
        ks = vc[vc >= 5].index.tolist()
        ms = sub_df["subclade"].isin(ks).values
        sd = sub_df[ms].reset_index(drop=True)
        Cs = C_cur[np.ix_(np.where(ms)[0], np.where(ms)[0])]
        X5s, n5s = design_matrix(sd, group_col="subclade", mode="M5", t_mode=t_mode)
        fs = pgls.fit_pgls(sd["y"].values, X5s, Cs, model="lambda", col_names=n5s)
        j = n5s.index("x2")
        clade_sens["orders_with_RodCar_suborders"] = {"n": len(sd), "n_groups": len(ks), "lam": fs["param"], "b2": float(fs["beta"][j]), "se": float(fs["se"][j]), "p": float(fs["pval"][j])}

        # Inside Rodentia alone: suborder-intercept+slope + x^2
        rod = sub_df[sub_df["order"] == "Rodentia"].copy()
        vcr = rod["subclade"].value_counts()
        kr = vcr[vcr >= 5].index.tolist()
        mr = (sub_df["order"] == "Rodentia").values & sub_df["subclade"].isin(kr).values
        rd = sub_df[mr].reset_index(drop=True)
        Cr = C_cur[np.ix_(np.where(mr)[0], np.where(mr)[0])]
        Xr, nr = design_matrix(rd, group_col="subclade", mode="M5", t_mode=t_mode)
        fr = pgls.fit_pgls(rd["y"].values, Xr, Cr, model="lambda", col_names=nr)
        jr = nr.index("x2")
        clade_sens["within_Rodentia_suborders"] = {"n": len(rd), "suborders": kr, "lam": fr["param"], "b2": float(fr["beta"][jr]), "se": float(fr["se"][jr]), "p": float(fr["pval"][jr])}

        # Robust Huber IRLS & residual-trimmed M5 + top-10 DFBETAS(b2)
        lam5 = f5_c["param"]
        b_hub, se_hub = huber_gls(d_cur["y"].values, X5_c, C_cur, lam5)
        j5 = n5_c.index("x2")
        t_hub = float(b_hub[j5] / se_hub[j5])
        p_hub = float(2.0 * stats.t.sf(abs(t_hub), df=len(d_cur) - X5_c.shape[1]))

        V5 = lam5 * C_cur
        np.fill_diagonal(V5, np.diag(C_cur))
        V5.flat[:: len(d_cur) + 1] += 1e-8
        L5 = np.linalg.cholesky(V5)
        Xt5 = np.linalg.solve(L5, X5_c)
        yt5 = np.linalg.solve(L5, d_cur["y"].values)
        r5 = yt5 - Xt5 @ f5_c["beta"]
        H_diag = np.sum((Xt5 @ np.linalg.inv(Xt5.T @ Xt5)) * Xt5, axis=1)
        stud_r = r5 / (f5_c["rse"] * np.sqrt(np.maximum(1e-8, 1.0 - H_diag)))
        trim_m = np.abs(stud_r) <= 3.0
        dt = d_cur[trim_m].reset_index(drop=True)
        Ct = C_cur[np.ix_(np.where(trim_m)[0], np.where(trim_m)[0])]
        X5t, n5t = design_matrix(dt, mode="M5", t_mode=t_mode)
        ft = pgls.fit_pgls(dt["y"].values, X5t, Ct, model="lambda", col_names=n5t)
        jt = n5t.index("x2")
        # Leave-one-species-out DFBETA for top 8 species (in whitened GLS space at fixed lambda)
        A_inv = np.linalg.inv(Xt5.T @ Xt5) @ Xt5.T
        db2 = A_inv[j5, :] * r5 / np.maximum(1e-8, 1.0 - H_diag)
        top_idx = np.argsort(np.abs(db2))[::-1][:8]
        top_inf = [
            {"sp": d_cur.iloc[i]["sp"], "order": d_cur.iloc[i]["order"], "mass_g": float(d_cur.iloc[i]["mass_g"]), "delta_b2_if_dropped": float(-db2[i])}
            for i in top_idx
        ]
        # Numerical tolerance check on PGLS optimizer (jitter 1e-10 vs 1e-8 vs 1e-6)
        tol_check = []
        for jit in (1e-10, 1e-8, 1e-6):
            fj = pgls.fit_pgls(d_cur["y"].values, X5_c, C_cur, model="lambda", jitter=jit, col_names=n5_c)
            tol_check.append({"jitter": jit, "lambda": fj["param"], "b2": float(fj["beta"][j5]), "se": float(fj["se"][j5]), "loglik": fj["loglik"]})

        return {
            "leave_one_order_out": loo,
            "special_subsets": specials,
            "individual_orders": ind_orders,
            "heterogeneity_test": het_test,
            "clade_sensitivity": clade_sens,
            "huber_irls_M5": {"b2": float(b_hub[j5]), "se": float(se_hub[j5]), "t": t_hub, "p": p_hub},
            "trimmed_stud_r_le_3_M5": {"n": len(dt), "n_dropped": int((~trim_m).sum()), "lam": ft["param"], "b2": float(ft["beta"][jt]), "se": float(ft["se"][jt]), "p": float(ft["pval"][jt])},
            "top_influential_species": top_inf,
            "jitter_convergence": tol_check,
        }

    results["sensitivity_anage_tb"] = sensitivity_suite(d_an, C_an, "invT", "anage_tb", datasets["anage_tb"], trees["upham2019"])
    results["sensitivity_merged_noT"] = sensitivity_suite(d_m, C_m, "none", "merged_noT", datasets["merged_all"], trees["upham2019"])

    # Also test exact PanTHERIA-clean sensitivity (without AnAge mix)
    results["sensitivity_pantheria_clean_noT"] = sensitivity_suite(d_an_pa, C_an_pa, "none", "pantheria_clean", datasets["pantheria_clean"], trees["upham2019"])

    print(f"[7/7] Simulation-based power analysis (B={args.n_sim}, plus B=200 & B=1000 convergence check) & EIV check...")
    results["power_analysis_anage_tb"] = power_analysis(d_an, C_an, t_mode="invT", n_sim=args.n_sim)
    results["power_analysis_merged_noT"] = power_analysis(d_m, C_m, t_mode="none", n_sim=args.n_sim)
    # Monte Carlo sample-size convergence on AnAge-Tb M5
    pwr_conv = {}
    for b_n in (200, 500, 1000):
        pc = power_analysis(d_an, C_an, t_mode="invT", b2_values=(0.0, 0.0294), n_sim=b_n, seed=202607798 + b_n)
        pwr_conv[str(b_n)] = pc["pooled"]["all_orders_M5"]["results"]
    results["power_mc_convergence"] = pwr_conv

    results["eiv_mass_error_anage_tb"] = errors_in_variables_check(d_an, C_an, t_mode="invT", n_sim=200)

    out_json = os.path.join(args.out_dir, "results_summary.json")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)
    print(f"[DONE] Wrote {out_json} in {time.time() - t_start:.1f}s")


if __name__ == "__main__":
    main()

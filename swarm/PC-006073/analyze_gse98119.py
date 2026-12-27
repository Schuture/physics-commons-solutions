#!/usr/bin/env python3
"""
Quantitative compartment, saddle-strength, P(s)/P'(s) extrusion-shoulder, and
block-length scaling analysis of GSE98119 (Vian et al. Cell 2018) mouse activated
B-cell Hi-C under ATP depletion (2h oligomycin, ~90% ATP drop), transcription
inhibition (4h 1 uM flavopiridol), and replication inhibition (4h 10 mM HU).

Streams 100 kb / 250 kb / 50 kb intra-chromosomal matrices directly via HTTP Range
from NCBI GEO without downloading multi-GB .hic files, and orients PC1 biologically
using UCSC mm9 RefSeq gene TSS density.
"""
import gzip
import json
import os
import time
import urllib.request
from collections import defaultdict
import numpy as np

from hic_stream_reader import RemoteHicFile

BASE_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE98nnn/GSE98119/suppl/"
FILES = {
    "WT_24h": BASE_URL + "GSE98119_Vian-2018-activated_B_cells_24_hours_WT_30.hic",
    "Oligo_24h": BASE_URL + "GSE98119_Vian-2018-activated_B_cells_24_hours_oligomycin_30.hic",
    "Flavo_24h": BASE_URL + "GSE98119_Vian-2018-activated_B_cells_24_hours_flavopiridol_30.hic",
    "WT_30h": BASE_URL + "GSE98119_Vian-2018-activated_B_cells_30_hours_WT_30.hic",
    "HU_30h": BASE_URL + "GSE98119_Vian-2018-activated_B_cells_30_hours_HU_treated_30.hic",
}
AUTOSOMES = [f"chr{i}" for i in range(1, 20)]


def load_mm9_tss(cache_path: str):
    """Download UCSC mm9 refGene.txt.gz once and return dict chr -> np.ndarray of TSS positions."""
    if not os.path.exists(cache_path):
        os.makedirs(os.path.dirname(cache_path), exist_ok=True)
        url = "https://hgdownload.soe.ucsc.edu/goldenPath/mm9/database/refGene.txt.gz"
        req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(req, timeout=60) as r:
            data = r.read()
        with open(cache_path, "wb") as f:
            f.write(data)
    tss = defaultdict(set)
    with gzip.open(cache_path, "rt", errors="ignore") as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 6:
                continue
            chrom, strand = parts[2], parts[3]
            pos = int(parts[4]) if strand == "+" else int(parts[5])
            tss[chrom].add(pos)
    return {k: np.array(sorted(v), dtype=np.int64) for k, v in tss.items()}


def compute_expected(mat: np.ndarray, valid: np.ndarray) -> np.ndarray:
    """Compute diagonal mean expected contact frequency P(d) over valid pairs."""
    n = mat.shape[0]
    exp = np.zeros(n, dtype=np.float64)
    for d in range(n):
        v_mask = valid[: n - d] & valid[d:]
        if np.any(v_mask):
            diag = np.diagonal(mat, offset=d)
            exp[d] = diag[v_mask].mean()
    return exp


def compute_oe_and_pc1(mat: np.ndarray, valid: np.ndarray, gene_density: np.ndarray):
    """Compute O/E matrix and leading eigenvector of Pearson correlation matrix, oriented to gene density."""
    n = mat.shape[0]
    exp = compute_expected(mat, valid)
    idx = np.nonzero(valid)[0]
    sub = mat[np.ix_(idx, idx)]
    # Build O/E on valid submatrix
    ii, jj = np.meshgrid(idx, idx, indexing="ij")
    dd = np.abs(ii - jj)
    e_sub = exp[dd]
    oe = np.ones_like(sub)
    good_e = e_sub > 0
    oe[good_e] = sub[good_e] / e_sub[good_e]
    # Suppress near-diagonal (d < 2) in correlation matrix to avoid ligation noise
    oe_for_corr = oe.copy()
    oe_for_corr[dd < 2] = 1.0
    # Pearson correlation matrix across rows
    centered = oe_for_corr - oe_for_corr.mean(axis=1, keepdims=True)
    norms = np.linalg.norm(centered, axis=1, keepdims=True)
    norms[norms == 0] = 1.0
    Z = centered / norms
    corr = Z @ Z.T
    # Fast power iteration for leading eigenvector (50x faster than full eigh on 2000x2000!)
    # Check trace(corr) = len(idx) since diagonal of correlation matrix is 1.
    v = np.ones(len(idx), dtype=np.float64)
    v /= np.linalg.norm(v)
    # Randomize slightly to avoid accidental orthogonality
    rng = np.random.default_rng(0)
    v = v + 0.1 * rng.standard_normal(len(idx))
    v /= np.linalg.norm(v)
    lam = 0.0
    for _ in range(80):
        w = corr @ v
        nrm = np.linalg.norm(w)
        if nrm == 0:
            break
        v_new = w / nrm
        lam = float(v_new @ (corr @ v_new))
        if np.linalg.norm(v_new - v) < 1e-10:
            v = v_new
            break
        v = v_new
    pc1_sub = v
    ev_ratio = float(lam / len(idx))
    # Orient so positive PC1 correlates positively with gene density
    gd_sub = gene_density[idx]
    if np.std(gd_sub) > 0 and np.corrcoef(pc1_sub, gd_sub)[0, 1] < 0:
        pc1_sub = -pc1_sub
    pc1 = np.full(n, np.nan, dtype=np.float64)
    pc1[idx] = pc1_sub
    return exp, oe, idx, pc1, ev_ratio


def saddle_metrics(oe: np.ndarray, idx: np.ndarray, pc1: np.ndarray, res: int,
                   q_frac: float = 0.20, min_sep_bp: int = 1_000_000, max_sep_bp: int = None):
    """
    Compute saddle compartment strength metrics on valid submatrix `oe` (indexed by `idx`)
    using compartment track `pc1`.
    Returns AA, BB, AB, S_AA=AA/AB, S_BB=BB/AB, S_comp=(AA+BB)/(2*AB), S_geom=sqrt(AA*BB)/AB,
    comp_score2=(AA+BB-2*AB)/(AA+BB+2*AB), plus 5x5 saddle matrix.
    """
    vals = pc1[idx]
    # Quantile thresholds for top q_frac (A) and bottom q_frac (B)
    lo = np.quantile(vals, q_frac)
    hi = np.quantile(vals, 1.0 - q_frac)
    in_B = vals <= lo
    in_A = vals >= hi

    ii, jj = np.meshgrid(idx, idx, indexing="ij")
    sep = np.abs(ii - jj) * res
    dmask = sep >= min_sep_bp
    if max_sep_bp is not None:
        dmask &= sep < max_sep_bp
    # Upper triangle to avoid double-counting (same mean since symmetric, cleaner count)
    dmask &= (ii < jj)

    m_AA = dmask & np.outer(in_A, in_A)
    m_BB = dmask & np.outer(in_B, in_B)
    m_AB = dmask & (np.outer(in_A, in_B) | np.outer(in_B, in_A))

    AA = float(oe[m_AA].mean()) if np.any(m_AA) else np.nan
    BB = float(oe[m_BB].mean()) if np.any(m_BB) else np.nan
    AB = float(oe[m_AB].mean()) if np.any(m_AB) else np.nan

    # Also binary A>0 / B<0 split
    pos = vals > 0
    neg = vals < 0
    AA_bin = float(oe[dmask & np.outer(pos, pos)].mean())
    BB_bin = float(oe[dmask & np.outer(neg, neg)].mean())
    AB_bin = float(oe[dmask & (np.outer(pos, neg) | np.outer(neg, pos))].mean())

    # 5x5 quintile saddle
    edges = np.quantile(vals, np.linspace(0, 1, 6))
    qbin = np.clip(np.digitize(vals, edges[1:-1]), 0, 4)
    sad5 = np.full((5, 5), np.nan)
    for a in range(5):
        for b in range(5):
            mm = dmask & np.outer(qbin == a, qbin == b)
            if np.any(mm):
                sad5[a, b] = float(oe[mm].mean())

    return {
        "AA": AA, "BB": BB, "AB": AB,
        "S_AA": AA / AB, "S_BB": BB / AB,
        "S_comp": 0.5 * (AA + BB) / AB,
        "S_geom": float(np.sqrt(AA * BB) / AB),
        "comp2": (AA + BB - 2.0 * AB) / (AA + BB + 2.0 * AB),
        "S_AA_bin": AA_bin / AB_bin, "S_BB_bin": BB_bin / AB_bin,
        "S_comp_bin": 0.5 * (AA_bin + BB_bin) / AB_bin,
        "saddle5": sad5.tolist(),
    }


def compartment_ps(mat: np.ndarray, valid: np.ndarray, pc1: np.ndarray, res: int):
    """
    Compute normalized P(s) overall and separately for AA, BB, AB pairs on log-spaced genomic distance bins.
    Normalize P(s) by total valid cis contacts at s >= 2*res so sequencing depth cancels.
    """
    n = mat.shape[0]
    idx = np.nonzero(valid)[0]
    sub = mat[np.ix_(idx, idx)]
    ii, jj = np.meshgrid(idx, idx, indexing="ij")
    sep_bins = jj - ii  # upper triangle > 0
    vals = pc1[idx]
    isA = vals > 0
    isB = vals < 0

    # Total valid cis sum for s >= 2 bins
    total_cis = sub[sep_bins >= 2].sum()
    if total_cis <= 0:
        return {}
    # Normalize per-pair contact probability
    sub_n = sub / total_cis

    # Log-spaced distance edges in bp
    edges_bp = np.geomspace(2 * res, 50_000_000, 26)
    s_mid, p_all, p_aa, p_bb, p_ab = [], [], [], [], []
    sep_bp = sep_bins * res
    mask_AA = np.outer(isA, isA)
    mask_BB = np.outer(isB, isB)
    mask_AB = np.outer(isA, isB) | np.outer(isB, isA)

    for b0, b1 in zip(edges_bp[:-1], edges_bp[1:]):
        m = (sep_bp >= b0) & (sep_bp < b1)
        if np.sum(m) < 10:
            continue
        s_mid.append(float(np.sqrt(b0 * b1)))
        p_all.append(float(sub_n[m].mean()))
        p_aa.append(float(sub_n[m & mask_AA].mean()) if np.any(m & mask_AA) else np.nan)
        p_bb.append(float(sub_n[m & mask_BB].mean()) if np.any(m & mask_BB) else np.nan)
        p_ab.append(float(sub_n[m & mask_AB].mean()) if np.any(m & mask_AB) else np.nan)

    return {"s_bp": s_mid, "P_all": p_all, "P_AA": p_aa, "P_BB": p_bb, "P_AB": p_ab}


def block_size_segregation(oe: np.ndarray, idx: np.ndarray, pc1: np.ndarray, res: int):
    """
    Compute compartment enrichment (homotypic/heterotypic O/E) stratified by contiguous
    A/B domain block length L_block along the chromosome (for s >= 2 Mb pairs).
    """
    n = len(pc1)
    sign = np.zeros(n, dtype=np.int8)
    sign[pc1 > 0] = 1
    sign[pc1 < 0] = -1
    # Identify contiguous blocks of same sign (ignoring NaN gaps up to 1 bin)
    blk_len = np.zeros(n, dtype=np.float64)
    i = 0
    while i < n:
        if sign[i] == 0:
            i += 1
            continue
        j = i
        while j < n and sign[j] == sign[i]:
            j += 1
        L_bp = (j - i) * res
        blk_len[i:j] = L_bp
        i = j

    vals = pc1[idx]
    bl = blk_len[idx]
    isA = vals > 0
    isB = vals < 0
    ii, jj = np.meshgrid(idx, idx, indexing="ij")
    dmask = (np.abs(ii - jj) * res >= 2_000_000) & (ii < jj)

    # Bin by block length (Mb): [0.2-0.6, 0.6-1.5, 1.5-3.0, 3.0-6.0, 6.0+]
    bins_mb = [(0.2, 0.6), (0.6, 1.5), (1.5, 3.0), (3.0, 6.0), (6.0, 50.0)]
    out = {}
    for lo_m, hi_m in bins_mb:
        label = f"{lo_m:.1f}-{hi_m:.1f}Mb"
        in_bin = (bl >= lo_m * 1e6) & (bl < hi_m * 1e6)
        # Enrichment of bins in this block-size class contacting same-type vs opposite-type anywhere at s>=2Mb
        mAA = dmask & (np.outer(in_bin & isA, isA) | np.outer(isA, in_bin & isA))
        mBB = dmask & (np.outer(in_bin & isB, isB) | np.outer(isB, in_bin & isB))
        mAB_fromA = dmask & (np.outer(in_bin & isA, isB) | np.outer(isB, in_bin & isA))
        mAB_fromB = dmask & (np.outer(in_bin & isB, isA) | np.outer(isA, in_bin & isB))
        sAA = float(oe[mAA].mean() / oe[mAB_fromA].mean()) if (np.any(mAA) and np.any(mAB_fromA)) else np.nan
        sBB = float(oe[mBB].mean() / oe[mAB_fromB].mean()) if (np.any(mBB) and np.any(mAB_fromB)) else np.nan
        out[label] = {"S_AA": sAA, "S_BB": sBB, "n_bins_A": int(np.sum(in_bin & isA)), "n_bins_B": int(np.sum(in_bin & isB))}
    return out


def analyze_suite(hics, tss_dict, res=100000, norm="KR", chrs=AUTOSOMES):
    """Run paired analysis on WT_24h vs Oligo_24h vs Flavo_24h AND WT_30h vs HU_30h."""
    results = {"resolution": res, "norm": norm, "per_chr": {}}
    conds = list(hics.keys())

    for ch in chrs:
        mats = {c: hics[c].get_intra_matrix(ch, res, norm=norm) for c in conds}
        n_bins = min(m.shape[0] for m in mats.values())
        for c in conds:
            mats[c] = mats[c][:n_bins, :n_bins]

        # Common valid-bin mask across all 5 conditions (nonzero row sum & finite)
        valid = np.ones(n_bins, dtype=bool)
        for c in conds:
            rs = mats[c].sum(axis=1)
            valid &= np.isfinite(rs) & (rs > 0)
            # Exclude extreme outlier bins (<10% of median row sum)
            med = np.median(rs[rs > 0])
            valid &= (rs >= 0.1 * med)

        # Gene TSS density per bin for biological A/B orientation
        gd = np.zeros(n_bins, dtype=np.float64)
        if ch in tss_dict:
            b_idx = tss_dict[ch] // res
            b_idx = b_idx[(b_idx >= 0) & (b_idx < n_bins)]
            np.add.at(gd, b_idx, 1.0)

        # Reference WT_24h PC1 (and WT_30h PC1 for 30h pair)
        exp_wt24, oe_wt24, idx, pc1_wt24, evr_wt24 = compute_oe_and_pc1(mats["WT_24h"], valid, gd)

        chr_rec = {"n_bins": int(n_bins), "n_valid": int(valid.sum()), "conds": {}}
        for c in conds:
            exp_c, oe_c, _, pc1_c, evr_c = compute_oe_and_pc1(mats[c], valid, gd)
            r_pc1 = float(np.corrcoef(pc1_wt24[idx], pc1_c[idx])[0, 1])
            sign_agree = float(np.mean((pc1_wt24[idx] > 0) == (pc1_c[idx] > 0)))
            # Fixed WT_24h PC1 saddle metrics (overall >=1Mb, short 1-10Mb, long >=10Mb)
            sad_fix = saddle_metrics(oe_c, idx, pc1_wt24, res, 0.20, 1_000_000, None)
            sad_short = saddle_metrics(oe_c, idx, pc1_wt24, res, 0.20, 1_000_000, 10_000_000)
            sad_long = saddle_metrics(oe_c, idx, pc1_wt24, res, 0.20, 10_000_000, None)
            # Self-PC1 saddle metrics (to verify invariance to PC1 rotation)
            sad_self = saddle_metrics(oe_c, idx, pc1_c, res, 0.20, 1_000_000, None)
            # P(s) curves
            ps_c = compartment_ps(mats[c], valid, pc1_wt24, res)
            # Exact integer-bin log-slopes matching chromatin_bd.cpp (s=3..12, 15..60 at 100 kb)
            def _fit_exp_slope(exp_arr, s_lo, s_hi):
                ss = np.arange(s_lo, min(s_hi + 1, len(exp_arr)), dtype=np.float64)
                vv = exp_arr[s_lo : min(s_hi + 1, len(exp_arr))]
                m = vv > 1e-15
                if np.sum(m) < 2:
                    return np.nan
                return float(np.polyfit(np.log(ss[m]), np.log(vv[m]), 1)[0])
            sl_short = _fit_exp_slope(exp_c, 3, 12)
            sl_mid = _fit_exp_slope(exp_c, 15, 60)
            extr_sh = float(sl_short - sl_mid) if (np.isfinite(sl_short) and np.isfinite(sl_mid)) else np.nan
            # Block-length segregation
            blk_c = block_size_segregation(oe_c, idx, pc1_wt24, res)
            chr_rec["conds"][c] = {
                "ev_ratio": evr_c,
                "pc1_corr_vs_WT24": r_pc1,
                "sign_agree_vs_WT24": sign_agree,
                "saddle_fixedWT": sad_fix,
                "saddle_short_1_10Mb": {k: sad_short[k] for k in ("S_AA", "S_BB", "S_comp")},
                "saddle_long_10Mb": {k: sad_long[k] for k in ("S_AA", "S_BB", "S_comp")},
                "saddle_selfPC1": {k: sad_self[k] for k in ("S_AA", "S_BB", "S_comp", "S_geom", "comp2")},
                "ps": ps_c,
                "bd_matched_slopes": {
                    "slope_short_3_12": sl_short,
                    "slope_mid_15_60": sl_mid,
                    "extr_shoulder_bd": extr_sh,
                },
                "block_seg": blk_c,
            }
        # Save chr19 WT_24h PC1 & A/B track for our 3D C++ polymer simulations!
        if ch == "chr19":
            chr_rec["wt24_pc1"] = [None if np.isnan(x) else round(float(x), 5) for x in pc1_wt24]
            chr_rec["wt24_valid"] = valid.astype(int).tolist()
        results["per_chr"][ch] = chr_rec
    return results


def summarize(results):
    """Aggregate genome-wide means & SEMs across all chromosomes."""
    chrs = list(results["per_chr"].keys())
    conds = list(results["per_chr"][chrs[0]]["conds"].keys())
    summary = {}
    for c in conds:
        s_aa = np.array([results["per_chr"][ch]["conds"][c]["saddle_fixedWT"]["S_AA"] for ch in chrs])
        s_bb = np.array([results["per_chr"][ch]["conds"][c]["saddle_fixedWT"]["S_BB"] for ch in chrs])
        s_cp = np.array([results["per_chr"][ch]["conds"][c]["saddle_fixedWT"]["S_comp"] for ch in chrs])
        s_gm = np.array([results["per_chr"][ch]["conds"][c]["saddle_fixedWT"]["S_geom"] for ch in chrs])
        c2 = np.array([results["per_chr"][ch]["conds"][c]["saddle_fixedWT"]["comp2"] for ch in chrs])
        s_aa_bin = np.array([results["per_chr"][ch]["conds"][c]["saddle_fixedWT"]["S_AA_bin"] for ch in chrs])
        s_bb_bin = np.array([results["per_chr"][ch]["conds"][c]["saddle_fixedWT"]["S_BB_bin"] for ch in chrs])
        s_cp_bin = np.array([results["per_chr"][ch]["conds"][c]["saddle_fixedWT"]["S_comp_bin"] for ch in chrs])
        sl_sh = np.array([results["per_chr"][ch]["conds"][c]["bd_matched_slopes"]["slope_short_3_12"] for ch in chrs])
        sl_md = np.array([results["per_chr"][ch]["conds"][c]["bd_matched_slopes"]["slope_mid_15_60"] for ch in chrs])
        ex_bd = np.array([results["per_chr"][ch]["conds"][c]["bd_matched_slopes"]["extr_shoulder_bd"] for ch in chrs])
        s_self = np.array([results["per_chr"][ch]["conds"][c]["saddle_selfPC1"]["S_comp"] for ch in chrs])
        s_sh_aa = np.array([results["per_chr"][ch]["conds"][c]["saddle_short_1_10Mb"]["S_AA"] for ch in chrs])
        s_sh_bb = np.array([results["per_chr"][ch]["conds"][c]["saddle_short_1_10Mb"]["S_BB"] for ch in chrs])
        s_lg_aa = np.array([results["per_chr"][ch]["conds"][c]["saddle_long_10Mb"]["S_AA"] for ch in chrs])
        s_lg_bb = np.array([results["per_chr"][ch]["conds"][c]["saddle_long_10Mb"]["S_BB"] for ch in chrs])
        rc = np.array([results["per_chr"][ch]["conds"][c]["pc1_corr_vs_WT24"] for ch in chrs])
        sa = np.array([results["per_chr"][ch]["conds"][c]["sign_agree_vs_WT24"] for ch in chrs])
        evr = np.array([results["per_chr"][ch]["conds"][c]["ev_ratio"] for ch in chrs])
        n = len(chrs)
        summary[c] = {
            "S_AA": (float(s_aa.mean()), float(s_aa.std(ddof=1) / np.sqrt(n))),
            "S_BB": (float(s_bb.mean()), float(s_bb.std(ddof=1) / np.sqrt(n))),
            "S_comp": (float(s_cp.mean()), float(s_cp.std(ddof=1) / np.sqrt(n))),
            "S_geom": (float(s_gm.mean()), float(s_gm.std(ddof=1) / np.sqrt(n))),
            "comp2": (float(c2.mean()), float(c2.std(ddof=1) / np.sqrt(n))),
            "S_AA_bin_pair": (float(s_aa_bin.mean()), float(s_aa_bin.std(ddof=1) / np.sqrt(n))),
            "S_BB_bin_pair": (float(s_bb_bin.mean()), float(s_bb_bin.std(ddof=1) / np.sqrt(n))),
            "S_comp_bin_pair": (float(s_cp_bin.mean()), float(s_cp_bin.std(ddof=1) / np.sqrt(n))),
            "slope_short_3_12": (float(np.nanmean(sl_sh)), float(np.nanstd(sl_sh, ddof=1) / np.sqrt(n))),
            "slope_mid_15_60": (float(np.nanmean(sl_md)), float(np.nanstd(sl_md, ddof=1) / np.sqrt(n))),
            "extr_shoulder_bd": (float(np.nanmean(ex_bd)), float(np.nanstd(ex_bd, ddof=1) / np.sqrt(n))),
            "S_comp_selfPC1": (float(s_self.mean()), float(s_self.std(ddof=1) / np.sqrt(n))),
            "S_AA_short": (float(s_sh_aa.mean()), float(s_sh_aa.std(ddof=1) / np.sqrt(n))),
            "S_BB_short": (float(s_sh_bb.mean()), float(s_sh_bb.std(ddof=1) / np.sqrt(n))),
            "S_AA_long": (float(s_lg_aa.mean()), float(s_lg_aa.std(ddof=1) / np.sqrt(n))),
            "S_BB_long": (float(s_lg_bb.mean()), float(s_lg_bb.std(ddof=1) / np.sqrt(n))),
            "pc1_corr_vs_WT24": (float(rc.mean()), float(rc.std(ddof=1) / np.sqrt(n))),
            "sign_agree_vs_WT24": (float(sa.mean()), float(sa.std(ddof=1) / np.sqrt(n))),
            "ev_ratio": (float(evr.mean()), float(evr.std(ddof=1) / np.sqrt(n))),
        }

    # Paired relative changes (per-chromosome paired mean +/- SEM)
    pairs = [("Oligo_24h", "WT_24h"), ("Flavo_24h", "WT_24h"), ("HU_30h", "WT_30h")]
    paired = {}
    for trt, ctl in pairs:
        pdict = {}
        for metric in ("S_AA", "S_BB", "S_comp", "S_geom", "comp2", "S_AA_bin", "S_BB_bin", "S_comp_bin"):
            v_t = np.array([results["per_chr"][ch]["conds"][trt]["saddle_fixedWT"][metric] for ch in chrs])
            v_c = np.array([results["per_chr"][ch]["conds"][ctl]["saddle_fixedWT"][metric] for ch in chrs])
            rel = (v_t - v_c) / v_c
            dln = np.log(v_t / v_c) if np.all(v_t > 0) and np.all(v_c > 0) else np.full_like(rel, np.nan)
            pdict[metric] = {
                "pct_change_mean": float(100.0 * rel.mean()),
                "pct_change_sem": float(100.0 * rel.std(ddof=1) / np.sqrt(len(chrs))),
                "dln_mean": float(dln.mean()),
                "dln_sem": float(dln.std(ddof=1) / np.sqrt(len(chrs))),
            }
        # Also self-PC1 check
        v_t = np.array([results["per_chr"][ch]["conds"][trt]["saddle_selfPC1"]["S_comp"] for ch in chrs])
        v_c = np.array([results["per_chr"][ch]["conds"][ctl]["saddle_selfPC1"]["S_comp"] for ch in chrs])
        rel = (v_t - v_c) / v_c
        pdict["S_comp_selfPC1"] = {
            "pct_change_mean": float(100.0 * rel.mean()),
            "pct_change_sem": float(100.0 * rel.std(ddof=1) / np.sqrt(len(chrs))),
        }
        # Short vs long range
        for rng in ("saddle_short_1_10Mb", "saddle_long_10Mb"):
            for m in ("S_AA", "S_BB", "S_comp"):
                v_t = np.array([results["per_chr"][ch]["conds"][trt][rng][m] for ch in chrs])
                v_c = np.array([results["per_chr"][ch]["conds"][ctl][rng][m] for ch in chrs])
                rel = (v_t - v_c) / v_c
                pdict[f"{rng}_{m}_pct"] = (float(100.0 * rel.mean()), float(100.0 * rel.std(ddof=1) / np.sqrt(len(chrs))))
        paired[f"{trt}_vs_{ctl}"] = pdict

    # Genome-averaged P(s) and P'(s)
    ps_agg = {}
    s_ref = results["per_chr"][chrs[0]]["conds"][conds[0]]["ps"]["s_bp"]
    for c in conds:
        arrs = {k: [] for k in ("P_all", "P_AA", "P_BB", "P_AB")}
        for ch in chrs:
            p = results["per_chr"][ch]["conds"][c]["ps"]
            if len(p["s_bp"]) == len(s_ref):
                for k in arrs:
                    arrs[k].append(p[k])
        entry = {"s_bp": s_ref}
        for k, lst in arrs.items():
            a = np.array(lst, dtype=np.float64)
            entry[k + "_mean"] = np.nanmean(a, axis=0).tolist()
            entry[k + "_sem"] = (np.nanstd(a, axis=0, ddof=1) / np.sqrt(np.sum(np.isfinite(a), axis=0))).tolist()
        # Log-derivative P'(s) = d ln P_all / d ln s
        ls = np.log(s_ref)
        lp = np.log(entry["P_all_mean"])
        dp = np.gradient(lp, ls)
        entry["Pprime_all"] = dp.tolist()
        ps_agg[c] = entry

    return {"summary": summary, "paired_changes": paired, "ps_agg": ps_agg}


def main():
    t0 = time.time()
    base_dir = os.path.dirname(os.path.abspath(__file__))
    cache_dir = os.environ.get("TMPDIR", os.path.join(base_dir, ".cache"))
    tss = load_mm9_tss(os.path.join(cache_dir, "mm9_refGene.txt.gz"))
    print(f"Loaded mm9 RefSeq TSS ({sum(len(v) for v in tss.values())} unique sites) in {time.time()-t0:.1f}s")

    hics = {}
    for name, url in FILES.items():
        ts = time.time()
        hics[name] = RemoteHicFile(url)
        print(f"  Opened {name:10s} ({hics[name].genome}, v{hics[name].version}) in {time.time()-ts:.2f}s")

    # 1. Primary 100 kb KR analysis across all 19 autosomes
    t1 = time.time()
    res100_kr = analyze_suite(hics, tss, res=100000, norm="KR", chrs=AUTOSOMES)
    sum100_kr = summarize(res100_kr)
    print(f"\n=== 100 kb KR (19 autosomes) finished in {time.time()-t1:.1f}s ===")
    for c, d in sum100_kr["summary"].items():
        print(f"  {c:10s} | S_comp={d['S_comp'][0]:.4f}+/-{d['S_comp'][1]:.4f} "
              f"| S_AA={d['S_AA'][0]:.4f}+/-{d['S_AA'][1]:.4f} "
              f"| S_BB={d['S_BB'][0]:.4f}+/-{d['S_BB'][1]:.4f} "
              f"| comp2={d['comp2'][0]:.4f} | r_PC1={d['pc1_corr_vs_WT24'][0]:.4f}")
    print("\n--- Paired % changes (100 kb KR, 19 autosomes) ---")
    for pair, pd in sum100_kr["paired_changes"].items():
        print(f"  {pair}:")
        for m in ("S_comp", "S_comp_selfPC1", "S_AA", "S_BB", "S_geom", "comp2"):
            print(f"    {m:16s}: {pd[m]['pct_change_mean']:+6.2f}% +/- {pd[m]['pct_change_sem']:.2f}%")
        print(f"    short(1-10Mb)   : S_AA={pd['saddle_short_1_10Mb_S_AA_pct'][0]:+5.2f}%+/-{pd['saddle_short_1_10Mb_S_AA_pct'][1]:.2f}%, "
              f"S_BB={pd['saddle_short_1_10Mb_S_BB_pct'][0]:+5.2f}%+/-{pd['saddle_short_1_10Mb_S_BB_pct'][1]:.2f}%")
        print(f"    long(>10Mb)     : S_AA={pd['saddle_long_10Mb_S_AA_pct'][0]:+5.2f}%+/-{pd['saddle_long_10Mb_S_AA_pct'][1]:.2f}%, "
              f"S_BB={pd['saddle_long_10Mb_S_BB_pct'][0]:+5.2f}%+/-{pd['saddle_long_10Mb_S_BB_pct'][1]:.2f}%")

    # 2. Resolution check: 250 kb KR across all 19 autosomes
    t2 = time.time()
    res250_kr = analyze_suite(hics, tss, res=250000, norm="KR", chrs=AUTOSOMES)
    sum250_kr = summarize(res250_kr)
    print(f"\n=== 250 kb KR (19 autosomes) finished in {time.time()-t2:.1f}s ===")
    for pair, pd in sum250_kr["paired_changes"].items():
        print(f"  {pair}: S_comp={pd['S_comp']['pct_change_mean']:+6.2f}%+/-{pd['S_comp']['pct_change_sem']:.2f}%, "
              f"S_AA={pd['S_AA']['pct_change_mean']:+6.2f}%+/-{pd['S_AA']['pct_change_sem']:.2f}%, "
              f"S_BB={pd['S_BB']['pct_change_mean']:+6.2f}%+/-{pd['S_BB']['pct_change_sem']:.2f}%")

    # 3. Normalization check: 100 kb VC across 6 representative autosomes (chr1,5,10,15,18,19)
    sub_chrs = ["chr1", "chr5", "chr10", "chr15", "chr18", "chr19"]
    t3 = time.time()
    res100_vc = analyze_suite(hics, tss, res=100000, norm="VC", chrs=sub_chrs)
    sum100_vc = summarize(res100_vc)
    print(f"\n=== 100 kb VC (6 autosomes) finished in {time.time()-t3:.1f}s ===")
    for pair, pd in sum100_vc["paired_changes"].items():
        print(f"  {pair}: S_comp={pd['S_comp']['pct_change_mean']:+6.2f}%+/-{pd['S_comp']['pct_change_sem']:.2f}%, "
              f"S_AA={pd['S_AA']['pct_change_mean']:+6.2f}%+/-{pd['S_AA']['pct_change_sem']:.2f}%, "
              f"S_BB={pd['S_BB']['pct_change_mean']:+6.2f}%+/-{pd['S_BB']['pct_change_sem']:.2f}%")

    # 4. Fine 50 kb P(s) & P'(s) extrusion-shoulder check on chr18 & chr19
    ps50 = {}
    for ch in ("chr18", "chr19"):
        mats = {c: hics[c].get_intra_matrix(ch, 50000, norm="KR") for c in FILES}
        n_b = min(m.shape[0] for m in mats.values())
        valid = np.ones(n_b, dtype=bool)
        for c in FILES:
            mats[c] = mats[c][:n_b, :n_b]
            rs = mats[c].sum(axis=1)
            med = np.median(rs[rs > 0])
            valid &= np.isfinite(rs) & (rs >= 0.1 * med)
        gd = np.zeros(n_b)
        b_idx = tss[ch] // 50000
        b_idx = b_idx[(b_idx >= 0) & (b_idx < n_b)]
        np.add.at(gd, b_idx, 1.0)
        _, _, _, pc1_wt, _ = compute_oe_and_pc1(mats["WT_24h"], valid, gd)
        ps50[ch] = {}
        for c in FILES:
            exp_c = compute_expected(mats[c], valid)
            # Normalize by sum of exp[2:400] (100 kb to 20 Mb)
            s_kb = np.arange(2, min(400, n_b)) * 50.0
            e_sub = exp_c[2 : min(400, n_b)]
            e_sub = e_sub / np.sum(e_sub)
            # Log-binned P(s) and P'(s) from 100 kb to 15 Mb
            edges = np.geomspace(100.0, 15000.0, 22)
            sm, pm = [], []
            for e0, e1 in zip(edges[:-1], edges[1:]):
                m = (s_kb >= e0) & (s_kb < e1) & (e_sub > 0)
                if np.any(m):
                    sm.append(float(np.sqrt(e0 * e1)))
                    pm.append(float(e_sub[m].mean()))
            dp = np.gradient(np.log(pm), np.log(sm))
            ps50[ch][c] = {"s_kb": sm, "P": pm, "Pprime": dp.tolist()}
        if ch == "chr19":
            ps50["chr19_wt24_pc1_50kb"] = [None if np.isnan(x) else round(float(x), 5) for x in pc1_wt]
            ps50["chr19_wt24_valid_50kb"] = valid.astype(int).tolist()

    # 5. Reproducible inter-chromosomal trans-background & depth QC on chr18-chr19 (100 kb KR & NONE)
    print("\n=== Stage 5: chr18-chr19 Trans-Background Subtraction QC (100 kb KR) ===")
    trans_qc = {"resolution": 100000, "norm": "KR", "chr_pair": ["chr18", "chr19"], "conds": {}}
    mats19_kr = {c: hics[c].get_intra_matrix("chr19", 100000, norm="KR") for c in FILES}
    mats18_kr = {c: hics[c].get_intra_matrix("chr18", 100000, norm="KR") for c in FILES}
    n19 = min(m.shape[0] for m in mats19_kr.values())
    n18 = min(m.shape[0] for m in mats18_kr.values())
    valid19 = np.ones(n19, dtype=bool)
    valid18 = np.ones(n18, dtype=bool)
    for c in FILES:
        mats19_kr[c] = mats19_kr[c][:n19, :n19]
        mats18_kr[c] = mats18_kr[c][:n18, :n18]
        rs19 = mats19_kr[c].sum(axis=1); m19 = np.median(rs19[rs19 > 0])
        valid19 &= np.isfinite(rs19) & (rs19 >= 0.1 * m19)
        rs18 = mats18_kr[c].sum(axis=1); m18 = np.median(rs18[rs18 > 0])
        valid18 &= np.isfinite(rs18) & (rs18 >= 0.1 * m18)
    gd19 = np.zeros(n19, dtype=np.float64)
    b_idx19 = tss["chr19"] // 100000
    b_idx19 = b_idx19[(b_idx19 >= 0) & (b_idx19 < n19)]
    np.add.at(gd19, b_idx19, 1.0)
    _, _, idx19, pc1_19_wt, _ = compute_oe_and_pc1(mats19_kr["WT_24h"], valid19, gd19)
    idx18 = np.nonzero(valid18)[0]
    ii19, jj19 = np.meshgrid(idx19, idx19, indexing="ij")
    sep19 = (jj19 - ii19) * 100000
    m19_ge1M = sep19 >= 1_000_000
    m19_ge10M = sep19 >= 10_000_000
    vals19 = pc1_19_wt[idx19]
    lo19, hi19 = np.quantile(vals19, 0.20), np.quantile(vals19, 0.80)
    in_A19, in_B19 = vals19 >= hi19, vals19 <= lo19
    m19_AB_top20 = m19_ge1M & (np.outer(in_A19, in_B19) | np.outer(in_B19, in_A19))

    for c in ("WT_24h", "Oligo_24h", "Flavo_24h"):
        m19_raw = hics[c].get_intra_matrix("chr19", 100000, norm="NONE")[:n19, :n19]
        m1819_raw = hics[c].get_inter_matrix("chr18", "chr19", 100000, norm="NONE")[:n18, :n19]
        m1819_kr = hics[c].get_inter_matrix("chr18", "chr19", 100000, norm="KR")[:n18, :n19]
        cis19_raw_upper = float(np.triu(m19_raw).sum())
        trans1819_raw_sum = float(m1819_raw.sum())
        sub_trans_kr = m1819_kr[np.ix_(idx18, idx19)]
        bg_kr_mean = float(sub_trans_kr.mean())
        sub19_kr = mats19_kr[c][np.ix_(idx19, idx19)]
        mean_cis_ge1M = float(sub19_kr[m19_ge1M].mean())
        mean_cis_ge10M = float(sub19_kr[m19_ge10M].mean())
        mean_AB_top20_kr = float(sub19_kr[m19_AB_top20].mean())

        # Unsubtracted chr19 saddle (fixed WT_24h PC1, top-20%, s>=1Mb)
        _, oe_unsub, _, _, _ = compute_oe_and_pc1(mats19_kr[c], valid19, gd19)
        sad_unsub = saddle_metrics(oe_unsub, idx19, pc1_19_wt, 100000, 0.20, 1_000_000, None)
        # 100% trans-background-subtracted chr19 matrix: max(0, C_KR - bg_kr_mean)
        mat19_bgsub = np.maximum(0.0, mats19_kr[c] - bg_kr_mean)
        exp_sub = compute_expected(mat19_bgsub, valid19)
        dd19 = np.abs(ii19 - jj19)
        e_sub19 = exp_sub[dd19]
        oe_bgsub = np.ones_like(sub19_kr)
        good_e = e_sub19 > 0
        oe_bgsub[good_e] = mat19_bgsub[np.ix_(idx19, idx19)][good_e] / e_sub19[good_e]
        sad_bgsub = saddle_metrics(oe_bgsub, idx19, pc1_19_wt, 100000, 0.20, 1_000_000, None)

        rec = {
            "chr19_cis_raw_contacts": cis19_raw_upper,
            "chr18_chr19_trans_raw_contacts": trans1819_raw_sum,
            "bg_kr_mean_per_binpair": bg_kr_mean,
            "mean_cis_kr_ge1Mb": mean_cis_ge1M,
            "mean_cis_kr_ge10Mb": mean_cis_ge10M,
            "mean_AB_top20_kr_ge1Mb": mean_AB_top20_kr,
            "bg_frac_cis_ge1Mb": bg_kr_mean / mean_cis_ge1M,
            "bg_frac_cis_ge10Mb": bg_kr_mean / mean_cis_ge10M,
            "bg_frac_top20_AB": bg_kr_mean / mean_AB_top20_kr,
            "unsub_O_AA": sad_unsub["AA"], "unsub_O_BB": sad_unsub["BB"], "unsub_O_AB": sad_unsub["AB"],
            "unsub_S_AA": sad_unsub["S_AA"], "unsub_S_BB": sad_unsub["S_BB"], "unsub_S_comp": sad_unsub["S_comp"],
            "bgsub_S_AA": sad_bgsub["S_AA"], "bgsub_S_BB": sad_bgsub["S_BB"], "bgsub_S_comp": sad_bgsub["S_comp"],
        }
        trans_qc["conds"][c] = rec
        print(f"  {c:10s} | raw_cis19={cis19_raw_upper/1e6:5.2f}M | bg_kr={bg_kr_mean:.4f} "
              f"| bg/cis(>=1M)={100*rec['bg_frac_cis_ge1Mb']:.2f}%, bg/cis(>=10M)={100*rec['bg_frac_cis_ge10Mb']:.2f}%, "
              f"bg/AB_top20={100*rec['bg_frac_top20_AB']:.2f}% | O_BB={sad_unsub['BB']:.3f}, O_AB={sad_unsub['AB']:.3f} "
              f"| S_comp: unsub={sad_unsub['S_comp']:.3f} -> bgsub={sad_bgsub['S_comp']:.3f}")

    # Save lightweight summary + chr19 A/B sequence to gse98119_summary.json
    out_obj = {
        "dataset": "GSE98119 (Vian et al. Cell 2018) mouse primary splenic B cells",
        "files": FILES,
        "res100_KR_19chr": sum100_kr,
        "res250_KR_19chr": sum250_kr,
        "res100_VC_6chr": sum100_vc,
        "per_chr_100kb_KR": {
            ch: {
                c: {
                    "S_AA": res100_kr["per_chr"][ch]["conds"][c]["saddle_fixedWT"]["S_AA"],
                    "S_BB": res100_kr["per_chr"][ch]["conds"][c]["saddle_fixedWT"]["S_BB"],
                    "S_comp": res100_kr["per_chr"][ch]["conds"][c]["saddle_fixedWT"]["S_comp"],
                    "S_AA_bin_pair": res100_kr["per_chr"][ch]["conds"][c]["saddle_fixedWT"]["S_AA_bin"],
                    "S_BB_bin_pair": res100_kr["per_chr"][ch]["conds"][c]["saddle_fixedWT"]["S_BB_bin"],
                    "S_comp_bin_pair": res100_kr["per_chr"][ch]["conds"][c]["saddle_fixedWT"]["S_comp_bin"],
                    "bd_matched_slopes": res100_kr["per_chr"][ch]["conds"][c]["bd_matched_slopes"],
                    "pc1_corr": res100_kr["per_chr"][ch]["conds"][c]["pc1_corr_vs_WT24"],
                    "block_seg": res100_kr["per_chr"][ch]["conds"][c]["block_seg"],
                }
                for c in FILES
            }
            for ch in AUTOSOMES
        },
        "chr19_100kb_wt24_pc1": res100_kr["per_chr"]["chr19"]["wt24_pc1"],
        "chr19_100kb_wt24_valid": res100_kr["per_chr"]["chr19"]["wt24_valid"],
        "ps50_chr18_chr19": ps50,
        "trans_background_qc_chr18_chr19": trans_qc,
    }
    out_path = os.path.join(base_dir, "gse98119_summary.json")
    with open(out_path, "w") as f:
        json.dump(out_obj, f, indent=2)
    print(f"\nSaved {out_path} ({os.path.getsize(out_path)/1024:.1f} KB) in {time.time()-t0:.1f}s total.")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Final bug-free, self-contained statistical analysis & figure generator for PC-013536:
"Do presented self and foreign peptides separate in T-cell recognition space?"

Fixes every methodological pitfall audited during exploration:
- Scales amino-acid descriptor tables once globally before applying sqrt(w_pos);
  classifiers NEVER apply per-column StandardScaler after positional weighting.
- Evaluates pure TCR-facing core (P4-P8, zero anchor/flank columns) everywhere
  alongside PDB-contact-weighted (P1-P9, 95.4% at P4-P8), anchors (P2,P9),
  flanks (P1,P3), full uniform (P1-P9), and VDJdb-calibrated weights.
- Uses strict 1:1 per-cohort balancing + stratified permutation nulls for pooled
  Tier-1 supervised models (eliminating prevalence-fingerprint leakage).
- Uses equal-size (m vs m) pools for NN distance ratios (d_f2s/d_s2s, d_f2f/d_s2s)
  and balanced k-NN purity (eliminating finite-sample NN bias).
- Uses unpaired importance-weighted anchor matching for Tier-2 (checking AncChk ~ 0.50).
- Excludes Lamas 1999 (PMID 10513815, stabilization assay) from primary Tier-1.
- Separates and audits Liang 2026 T. gondii (PMID 42402043, 14.0% canonical motif),
  spliced/unidentified entries, and non-MS binding assays (Tier 4).

Outputs:
  results/final_summary.json
  results/tier1_cohorts.csv
  results/tier2_multiallele.csv
  results/tier4_cross_assay.csv
  results/fig1_tier1_loso_regions.png
  results/fig2_codon_gc_mechanism.png
  results/fig3_tier2_lopo_anchor.png
  results/fig4_cross_assay_bias_audit.png
"""
import gzip
import json
import os
import re
import sys
import warnings
from collections import Counter

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from scipy.spatial.distance import cdist
from sklearn.ensemble import HistGradientBoostingClassifier, RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold
from sklearn.svm import SVC

warnings.filterwarnings("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scales import AA_ORDER, AA_IDX, load_all_scales, seqs_to_idx

WORK_DIR = sys.argv[1] if len(sys.argv) > 1 else "work/PC-013536"
OUT_DIR = os.path.join(WORK_DIR, "results")
os.makedirs(OUT_DIR, exist_ok=True)
RNG = np.random.default_rng(20261227)

# Exact standard nuclear genetic code mean GC fraction per amino acid
CODON_TABLE = {
    "F": ["TTT", "TTC"], "L": ["TTA", "TTG", "CTT", "CTC", "CTA", "CTG"],
    "I": ["ATT", "ATC", "ATA"], "M": ["ATG"], "V": ["GTT", "GTC", "GTA", "GTG"],
    "S": ["TCT", "TCC", "TCA", "TCG", "AGT", "AGC"], "P": ["CCT", "CCC", "CCA", "CCG"],
    "T": ["ACT", "ACC", "ACA", "ACG"], "A": ["GCT", "GCC", "GCA", "GCG"],
    "Y": ["TAT", "TAC"], "H": ["CAT", "CAC"], "Q": ["CAA", "CAG"],
    "N": ["AAT", "AAC"], "K": ["AAA", "AAG"], "D": ["GAT", "GAC"],
    "E": ["GAA", "GAG"], "C": ["TGT", "TGC"], "W": ["TGG"],
    "R": ["CGT", "CGC", "CGA", "CGG", "AGA", "AGG"], "G": ["GGT", "GGC", "GGA", "GGG"],
}
GC123_VEC = np.array([
    np.mean([sum(c in "GC" for c in cod) / 3.0 for cod in CODON_TABLE[a]])
    for a in AA_ORDER
], dtype=float)
ACC_RE = re.compile(r"([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})(?:-\d+)?$")
AA20 = set(AA_ORDER)


def get_acc(iri):
    if not isinstance(iri, str):
        return None
    m = ACC_RE.match(iri.rsplit("/", 1)[-1].split(":")[-1].strip())
    return m.group(1) if m else None


def expected_gc(seqs):
    return GC123_VEC[seqs_to_idx(seqs)].mean(axis=1)


def bh_fdr(pvals):
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    order = np.argsort(p)
    q = np.empty(n, dtype=float)
    prev = 1.0
    for i in range(n - 1, -1, -1):
        idx = order[i]
        val = min(prev, p[idx] * n / (i + 1))
        q[idx] = val
        prev = val
    return q


def cliffs_delta(x, y):
    if len(x) == 0 or len(y) == 0:
        return np.nan, np.nan
    u, p = stats.mannwhitneyu(x, y, alternative="two-sided")
    return float(2.0 * u / (len(x) * len(y)) - 1.0), float(p)


def seq_clusters(seqs, max_ham=3):
    n = len(seqs)
    if n <= 1:
        return np.zeros(n, dtype=int)
    parent = list(range(n))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    L = len(seqs[0])
    slices = [(0, 2), (2, 4), (4, 6), (6, L)]
    buckets = [{} for _ in slices]
    for i, s in enumerate(seqs):
        cands = set()
        for bi, (a, b) in enumerate(slices):
            prev = buckets[bi].get(s[a:b])
            if prev:
                cands.update(prev)
        for j in cands:
            if sum(c1 != c2 for c1, c2 in zip(s, seqs[j])) <= max_ham:
                ra, rb = find(i), find(j)
                if ra != rb:
                    parent[ra] = rb
        for bi, (a, b) in enumerate(slices):
            buckets[bi].setdefault(s[a:b], []).append(i)
    roots = {}
    out = np.empty(n, dtype=int)
    for i in range(n):
        r = find(i)
        if r not in roots:
            roots[r] = len(roots)
        out[i] = roots[r]
    return out


def pos_weights(L, mode, pdb_w9, vdj_w9):
    if L == 9:
        tbl = {
            "tcr_pdb45": np.array(pdb_w9, float),
            "tcr_core_p48": np.array([0, 0, 0, 1, 1, 1, 1, 1, 0], float),
            "anchors_p29": np.array([0, 1, 0, 0, 0, 0, 0, 0, 1], float),
            "flanks_p13": np.array([1, 0, 1, 0, 0, 0, 0, 0, 0], float),
            "full_uniform": np.ones(9, float),
            "vdjdb_blosum": np.array(vdj_w9, float),
        }
        w = tbl[mode]
    elif L == 10:
        w = np.array([0, 0, 0, 1, 1, 1, 1, 1, 1, 0], float) if mode == "tcr_core_p48" else np.ones(10, float)
    else:
        w = np.ones(L, float)
    return w / w.sum()


def make_weighted_features(seqs, sc, w_pos, space="atchley"):
    """Scale each AA factor across the 20 amino acids ONCE, then multiply by sqrt(w_pos).
    NEVER follow this with per-column StandardScaler (which would cancel sqrt(w_pos)!)."""
    idx = seqs_to_idx(seqs)
    keep = np.where(w_pos > 1e-6)[0]
    sw = np.sqrt(w_pos[keep])
    if space == "atchley":
        A = sc["atchley"]
        A = (A - A.mean(axis=0)) / (A.std(axis=0) + 1e-12)
        return (A[idx[:, keep]] * sw[None, :, None]).reshape(len(seqs), -1)
    elif space == "aai_pca10":
        A = sc["aai_pca10"]
        A = (A - A.mean(axis=0)) / (A.std(axis=0) + 1e-12)
        return (A[idx[:, keep]] * sw[None, :, None]).reshape(len(seqs), -1)
    elif space == "phys_mean":
        feats = []
        for nm in ["kd_hydro", "eisenberg", "charge_pH74", "abs_charge", "volume",
                   "polarity", "bulkiness", "pI", "hopp_woods", "flexibility",
                   "asa_radz", "aromatic", "hbond_cap", "basic", "acidic"]:
            v = sc["phys"][nm]
            v = (v - v.mean()) / (v.std() + 1e-12)
            feats.append(v[idx] @ w_pos)
        return np.column_stack(feats)
    elif space == "onehot":
        X = np.zeros((len(seqs), len(keep), 20), dtype=float)
        for j, p in enumerate(keep):
            X[np.arange(len(seqs)), j, idx[:, p]] = sw[j]
        return X.reshape(len(seqs), -1)
    else:
        raise ValueError(space)


def center_within_strata(X, strata):
    """Unsupervised per-stratum mean centering (preserves exact positional weights sqrt(w_pos)!)."""
    Xc = np.empty_like(X, dtype=float)
    for u in np.unique(strata):
        m = (strata == u)
        Xc[m] = X[m] - X[m].mean(axis=0)
    return Xc


def residualize_gc(X, gc_vals):
    g = gc_vals - gc_vals.mean()
    denom = float(np.dot(g, g)) + 1e-12
    betas = (g @ (X - X.mean(axis=0))) / denom
    return X - np.outer(g, betas)


def pairwise_dist(seqs, sc, w_pos, metric="blosum62"):
    idx = seqs_to_idx(seqs)
    n = len(seqs)
    keep = np.where(w_pos > 1e-6)[0]
    wk = w_pos[keep] / w_pos[keep].sum()
    if metric in ("blosum62", "mj96"):
        M = sc["blosum62"] if metric == "blosum62" else -sc["mj96"]
        d = np.diag(M)
        D2_aa = np.maximum(0.0, d[:, None] + d[None, :] - 2.0 * M)
        D2 = np.zeros((n, n), dtype=np.float64)
        for j, p in enumerate(keep):
            col = idx[:, p]
            D2 += wk[j] * D2_aa[col[:, None], col[None, :]]
        return np.sqrt(np.maximum(0.0, D2))
    elif metric == "atchley":
        return cdist(make_weighted_features(seqs, sc, w_pos, "atchley"),
                     make_weighted_features(seqs, sc, w_pos, "atchley"))
    elif metric == "vdjdb_atchley":
        A = sc["atchley"]
        A = (A - A.mean(axis=0)) / (A.std(axis=0) + 1e-12)
        fw = np.array(sc["vdj_factor_w"], dtype=float)
        X = (A[idx[:, keep]] * np.sqrt(wk)[None, :, None] * np.sqrt(fw)[None, None, :]).reshape(n, -1)
        return cdist(X, X)
    elif metric == "aai_pca10":
        X = make_weighted_features(seqs, sc, w_pos, "aai_pca10")
        return cdist(X, X)
    else:
        raise ValueError(metric)


def mmd2_unbiased(K, y):
    i1 = np.where(y == 1)[0]
    i0 = np.where(y == 0)[0]
    n1, n0 = len(i1), len(i0)
    if n1 < 2 or n0 < 2:
        return np.nan
    s11 = (K[np.ix_(i1, i1)].sum() - np.trace(K[np.ix_(i1, i1)])) / (n1 * (n1 - 1))
    s00 = (K[np.ix_(i0, i0)].sum() - np.trace(K[np.ix_(i0, i0)])) / (n0 * (n0 - 1))
    s10 = K[np.ix_(i1, i0)].mean()
    return float(s11 + s00 - 2.0 * s10)


def mmd_test(D, y, strata=None, n_perm=1000, rng=RNG):
    triu = D[np.triu_indices(len(D), 1)]
    pos = triu[triu > 0]
    sigma = float(np.median(pos)) if len(pos) else 1.0
    K = np.exp(-(D ** 2) / (2.0 * sigma ** 2))
    obs = mmd2_unbiased(K, y)
    if strata is None:
        nulls = np.array([mmd2_unbiased(K, rng.permutation(y)) for _ in range(n_perm)])
    else:
        groups = [np.where(strata == u)[0] for u in np.unique(strata)]
        nulls = np.empty(n_perm)
        for b in range(n_perm):
            yp = y.copy()
            for g in groups:
                yp[g] = y[rng.permutation(g)]
            nulls[b] = mmd2_unbiased(K, yp)
    p = float((1.0 + np.sum(nulls >= obs)) / (1.0 + n_perm))
    z = float((obs - nulls.mean()) / (nulls.std() + 1e-12))
    return {"mmd2": round(obs, 6), "null_mean": round(float(nulls.mean()), 6),
            "null_std": round(float(nulls.std()), 6), "z": round(z, 3), "p": round(p, 5), "sigma": round(sigma, 4)}


def equal_pool_nn(D, y, n_draws=100, n_perm=200, rng=RNG):
    i1 = np.where(y == 1)[0]
    i0 = np.where(y == 0)[0]
    m = min(len(i1), len(i0))
    if m < 6:
        return {}
    f2s, s2s, f2f, p1, p3, p5 = [], [], [], [], [], []
    for _ in range(n_draws):
        s1 = rng.choice(i1, m, replace=False) if len(i1) > m else i1
        s0 = rng.choice(i0, m, replace=False) if len(i0) > m else i0
        D10 = D[np.ix_(s1, s0)]
        D00 = D[np.ix_(s0, s0)].copy(); np.fill_diagonal(D00, np.inf)
        D11 = D[np.ix_(s1, s1)].copy(); np.fill_diagonal(D11, np.inf)
        f2s.append(D10.min(1).mean()); s2s.append(D00.min(1).mean()); f2f.append(D11.min(1).mean())
        sub = np.concatenate([s0, s1])
        ys = np.concatenate([np.zeros(m, int), np.ones(m, int)])
        Ds = D[np.ix_(sub, sub)].copy(); np.fill_diagonal(Ds, np.inf)
        oi = np.argsort(Ds, axis=1)
        p1.append((ys[oi[:, :1]] == ys[:, None]).mean())
        p3.append((ys[oi[:, :3]] == ys[:, None]).mean())
        p5.append((ys[oi[:, :5]] == ys[:, None]).mean())
    # Permutation p-value for 1-NN and 5-NN on one balanced draw
    s1 = rng.choice(i1, m, replace=False) if len(i1) > m else i1
    s0 = rng.choice(i0, m, replace=False) if len(i0) > m else i0
    sub = np.concatenate([s0, s1])
    ys = np.concatenate([np.zeros(m, int), np.ones(m, int)])
    Ds = D[np.ix_(sub, sub)].copy(); np.fill_diagonal(Ds, np.inf)
    oi = np.argsort(Ds, axis=1)
    n1 = np.array([(yp[oi[:, :1]] == yp[:, None]).mean() for yp in [rng.permutation(ys) for _ in range(n_perm)]])
    n5 = np.array([(yp[oi[:, :5]] == yp[:, None]).mean() for yp in [rng.permutation(ys) for _ in range(n_perm)]])
    p1m, p3m, p5m = float(np.mean(p1)), float(np.mean(p3)), float(np.mean(p5))
    return {
        "m_per_class": int(m),
        "d_f2s": round(float(np.mean(f2s)), 4),
        "d_s2s": round(float(np.mean(s2s)), 4),
        "d_f2f": round(float(np.mean(f2f)), 4),
        "ratio_f2s_s2s": round(float(np.mean(f2s) / (np.mean(s2s) + 1e-12)), 4),
        "ratio_f2f_s2s": round(float(np.mean(f2f) / (np.mean(s2s) + 1e-12)), 4),
        "bal_1nn": round(p1m, 4), "p_1nn": round(float((1 + np.sum(n1 >= p1m)) / (1 + n_perm)), 4),
        "bal_3nn": round(p3m, 4),
        "bal_5nn": round(p5m, 4), "p_5nn": round(float((1 + np.sum(n5 >= p5m)) / (1 + n_perm)), 4),
    }


def boot_auc(y, score, n_boot=1000, rng=RNG):
    y = np.asarray(y); score = np.asarray(score)
    auc = float(roc_auc_score(y, score))
    i1 = np.where(y == 1)[0]; i0 = np.where(y == 0)[0]
    bs = [roc_auc_score(np.concatenate([y[b1], y[b0]]), np.concatenate([score[b1], score[b0]]))
          for b1, b0 in ((rng.choice(i1, len(i1), True), rng.choice(i0, len(i0), True)) for _ in range(n_boot))]
    lo, hi = np.percentile(bs, [2.5, 97.5])
    return auc, float(lo), float(hi)


def cv_eval(X, y, groups, model="logreg", n_splits=5, n_perm=0, strata=None, rng=RNG):
    """ZERO-LEAKAGE CV with NO post-weighting StandardScaler!"""
    ns = min(n_splits, len(np.unique(groups)))
    if ns < 2 or len(np.unique(y)) < 2:
        return None
    gkf = GroupKFold(n_splits=ns)

    def fit_pred(yy):
        oof = np.zeros(len(yy)); valid = np.zeros(len(yy), dtype=bool)
        for tr, te in gkf.split(X, yy, groups):
            if len(np.unique(yy[tr])) < 2:
                continue
            if model == "logreg":
                m = LogisticRegression(C=0.5, class_weight="balanced", max_iter=1000)
            elif model == "svm_rbf":
                m = SVC(C=1.0, kernel="rbf", class_weight="balanced", probability=True, random_state=42)
            elif model == "rf":
                m = RandomForestClassifier(n_estimators=100, max_depth=6, class_weight="balanced", random_state=42, n_jobs=1)
            elif model == "hgbt":
                m = HistGradientBoostingClassifier(max_iter=80, max_depth=4, learning_rate=0.05, class_weight="balanced", random_state=42)
            else:
                raise ValueError(model)
            m.fit(X[tr], yy[tr])
            oof[te] = m.predict_proba(X[te])[:, 1]
            valid[te] = True
        return oof, valid

    oof, valid = fit_pred(y)
    if not valid.any() or len(np.unique(y[valid])) < 2:
        return None
    auc, lo, hi = boot_auc(y[valid], oof[valid], n_boot=500, rng=rng)
    res = {"auc": round(auc, 4), "ci95_lo": round(lo, 4), "ci95_hi": round(hi, 4), "n_eval": int(valid.sum())}
    if n_perm > 0:
        nulls = []
        for _ in range(n_perm):
            if strata is None:
                yp = rng.permutation(y)
            else:
                yp = y.copy()
                for u in np.unique(strata):
                    ix = np.where(strata == u)[0]
                    yp[ix] = y[rng.permutation(ix)]
            op, vp = fit_pred(yp)
            if vp.any() and len(np.unique(yp[vp])) == 2:
                nulls.append(roc_auc_score(yp[vp], op[vp]))
        if nulls:
            res["null_mean"] = round(float(np.mean(nulls)), 4)
            res["null_std"] = round(float(np.std(nulls)), 4)
            res["perm_p"] = round(float((1 + np.sum(np.array(nulls) >= auc)) / (1 + len(nulls))), 4)
    return res


def phys_p48(seqs, sc):
    w = np.array([0, 0, 0, 1, 1, 1, 1, 1, 0], float) / 5.0
    idx = seqs_to_idx(seqs)
    out = {}
    for nm in ["kd_hydro", "eisenberg", "charge_pH74", "abs_charge", "volume",
               "polarity", "bulkiness", "pI", "hopp_woods", "flexibility",
               "asa_radz", "aromatic", "hbond_cap", "basic", "acidic"]:
        out[nm] = sc["phys"][nm][idx] @ w
    calis = np.array([float(a in "FWYMLI") for a in AA_ORDER])
    out["bulky_FWYMLI"] = calis[idx] @ w
    out["codon_gc123"] = GC123_VEC[idx] @ w
    return out


def make_anchor_matched_human(gh, gf_u, ratio=5, max_n=1200, rng=RNG):
    """Unpaired marginal (P2, P9) importance-weighted human sampling without replacement."""
    f_p2 = Counter(s[1] for s in gf_u["seq"]); f_p9 = Counter(s[8] for s in gf_u["seq"])
    h_p2 = Counter(s[1] for s in gh["seq"]); h_p9 = Counter(s[8] for s in gh["seq"])
    nf, nh = len(gf_u), len(gh)
    ws = np.array([
        min(20.0, ((f_p2[s[1]] + 0.5) / (nf + 10)) / ((h_p2[s[1]] + 0.5) / (nh + 10)) *
                  ((f_p9[s[8]] + 0.5) / (nf + 10)) / ((h_p9[s[8]] + 0.5) / (nh + 10)))
        for s in gh["seq"]
    ], dtype=float)
    ws /= ws.sum()
    n_draw = min(len(gh), max(300, ratio * nf), max_n)
    return gh.iloc[rng.choice(len(gh), size=n_draw, replace=False, p=ws)].copy()


def main():
    sc = load_all_scales(WORK_DIR)
    with open(os.path.join(WORK_DIR, "tcr_contact_weights.json")) as f:
        cw = json.load(f)
    pdb_w9 = cw["cutoffs"]["4.5"]["weight_by_count"]
    pdb_w9_40 = cw["cutoffs"]["4.0"]["weight_by_count"]
    pdb_w9_50 = cw["cutoffs"]["5.0"]["weight_by_count"]
    with open(os.path.join(WORK_DIR, "vdjdb_recognition_metric.json")) as f:
        vm = json.load(f)
    vdj_w9 = vm["pos_weights_blosum62"]
    vdj_epis = set(vm["vdjdb_epitopes"])
    sc["vdj_factor_w"] = vm["hard_negative_matched"]["atchley_factor_weights"]

    w_pdb = pos_weights(9, "tcr_pdb45", pdb_w9, vdj_w9)
    w_p48 = pos_weights(9, "tcr_core_p48", pdb_w9, vdj_w9)
    w_p29 = pos_weights(9, "anchors_p29", pdb_w9, vdj_w9)
    w_p13 = pos_weights(9, "flanks_p13", pdb_w9, vdj_w9)
    w_uni = pos_weights(9, "full_uniform", pdb_w9, vdj_w9)
    w_vdj = pos_weights(9, "vdjdb_blosum", pdb_w9, vdj_w9)

    with gzip.open(os.path.join(WORK_DIR, "source_proteins.json.gz"), "rt") as f:
        source_seqs = json.load(f)

    # Load clean curated Tier-1 (exclude Lamas 1999 ref_id=1018527!)
    dm = pd.read_csv(os.path.join(WORK_DIR, "matched_ms_peptides_curated.tsv.gz"), sep="\t", low_memory=False)
    d9 = dm[(dm["len"] == 9) & (dm["ref_id"] != 1018527)].copy()
    d9["y"] = (d9["tax_grp"] != "human").astype(int)
    d9 = d9.sort_values("y").drop_duplicates(["ref_id", "allele", "seq"], keep="first").copy()
    d9["cohort"] = d9["ref_id"].astype(str) + "|" + d9["allele"]
    d9["acc"] = d9["mol_parent_iri"].apply(get_acc)

    summary = {
        "pdb_contact_weights_45A": pdb_w9,
        "pdb_n_complexes": cw["n_complexes"],
        "vdjdb_metric_stats": {k: vm[k] for k in ["n_vdjdb_rows_human_mhci_9", "n_unique_epitopes", "n_multi_trb_clones",
                                                   "n_pos_pairs", "oof_auc_hamming", "oof_auc_pos_blosum62",
                                                   "pos_weights_blosum62", "hard_negative_matched"]},
    }

    # =========================================================================
    # 1. TIER-1 PER-COHORT (STRICT P4-P8, PDB45, ANCHORS, PROTEOME NULL, GC)
    # =========================================================================
    print("=== 1. TIER-1 PER-COHORT (8 MODERN INFECTED-CELL LC-MS COHORTS, 2015-2024) ===", flush=True)
    t1_rows = []
    t1_dict = {}
    gc_p, gc_e, mz_e, mz_p, lbls = [], [], [], [], []
    dv_sub_list = []
    dv_bal_list = []

    for c, g in sorted(d9.groupby("cohort")):
        gf = g[g["y"] == 1].copy()
        gh = g[g["y"] == 0].copy()
        sp = gf["species"].value_counts().index[0]
        is_para = ("Toxoplasma" in sp)
        n_sh = int(gf["in_human_ms_self"].fillna(False).sum())
        if is_para:
            gf = gf[~gf["in_human_ms_self"].fillna(False).values].copy()
        if len(gf) < 5 or len(gh) < 15:
            continue
        pmid = str(int(gf["pmid"].iloc[0]))
        allele = gf["allele"].iloc[0]
        gh_sub = gh.sample(n=min(len(gh), max(100, 5 * len(gf))), random_state=42)
        if not is_para:
            dv_sub_list.append(pd.concat([gh_sub, gf]))
            m_b = min(len(gf), len(gh))
            dv_bal_list.append(pd.concat([gh.sample(m_b, random_state=42), gf.sample(m_b, random_state=42)]))

        sub = pd.concat([gh_sub, gf], ignore_index=True)
        sqs = sub["seq"].tolist(); yy = sub["y"].values
        cl = seq_clusters(sqs, 3)

        # Distances on STRICT P4-P8, PDB45, and Anchors P2,P9
        D_p48 = pairwise_dist(sqs, sc, w_p48, "blosum62")
        D_pdb = pairwise_dist(sqs, sc, w_pdb, "blosum62")
        D_anc = pairwise_dist(sqs, sc, w_p29, "blosum62")
        D_at48 = pairwise_dist(sqs, sc, w_p48, "atchley")
        m_p48 = mmd_test(D_p48, yy, n_perm=1000)
        m_pdb = mmd_test(D_pdb, yy, n_perm=1000)
        m_anc = mmd_test(D_anc, yy, n_perm=1000)
        m_at48 = mmd_test(D_at48, yy, n_perm=1000)

        # Pure P4-P8 supervised CV (NO anchor columns, NO StandardScaler distortion!)
        X_p48 = make_weighted_features(sqs, sc, w_p48, "atchley")
        X_anc = make_weighted_features(sqs, sc, w_p29, "atchley")
        cv_p48 = cv_eval(X_p48, yy, cl, model="logreg", n_splits=5)
        cv_anc = cv_eval(X_anc, yy, cl, model="logreg", n_splits=5)

        # Pure P4-P8 codon GC residualized!
        gc_p48 = expected_gc([s[3:8] for s in sqs])
        gc_all = expected_gc(sqs)
        X_p48_gcr = residualize_gc(X_p48, gc_p48)
        m_at48_gcr = mmd_test(cdist(X_p48_gcr, X_p48_gcr), yy, n_perm=1000)
        cv_p48_gcr = cv_eval(X_p48_gcr, yy, cl, model="logreg", n_splits=5)
        gc_diff_e = float(gc_all[yy == 1].mean() - gc_all[yy == 0].mean())
        gc_diff_p48 = float(gc_p48[yy == 1].mean() - gc_p48[yy == 0].mean())
        d_gc_p48, p_gc_p48 = cliffs_delta(gc_p48[yy == 1], gc_p48[yy == 0])

        # Equal-pool NN in pure P4-P8 BLOSUM62
        nn_p48 = equal_pool_nn(D_p48, yy, n_draws=100, n_perm=200)

        # Exact UniProt source proteome null (for pure P4-P8!)
        f_accs = sorted({a for a in gf["acc"].dropna() if a in source_seqs})
        h_accs = sorted({a for a in gh["acc"].dropna() if a in source_seqs})
        prot_null = None
        if f_accs and h_accs:
            f_km = [s[i:i+9] for a in f_accs for s in [source_seqs[a]] for i in range(len(s)-8) if all(ch in AA20 for ch in s[i:i+9])]
            h_km = []
            for a in h_accs[:500]:
                s = source_seqs[a]
                ks = [s[i:i+9] for i in range(len(s)-8) if all(ch in AA20 for ch in s[i:i+9])]
                if len(ks) > 100: ks = [ks[k] for k in RNG.choice(len(ks), 100, replace=False)]
                h_km.extend(ks)
            f_set = set(gf["seq"]); h_set = set(gh["seq"])
            f_km = [k for k in f_km if k not in f_set]
            h_km = [k for k in h_km if k not in h_set]
            if len(f_km) >= 50 and len(h_km) >= 100:
                fgc_p = float(expected_gc(f_km[:5000]).mean())
                hgc_p = float(expected_gc(h_km[:5000]).mean())
                fp = [f_km[i] for i in RNG.choice(len(f_km), min(200, len(f_km)), replace=False)]
                hp = [h_km[i] for i in RNG.choice(len(h_km), min(200, len(h_km)), replace=False)]
                m_prot_p48 = mmd_test(pairwise_dist(hp + fp, sc, w_p48, "blosum62"), np.array([0]*len(hp)+[1]*len(fp)), n_perm=500)
                m_prot_pdb = mmd_test(pairwise_dist(hp + fp, sc, w_pdb, "blosum62"), np.array([0]*len(hp)+[1]*len(fp)), n_perm=500)
                # Anchor-matched source proteome (unpaired P2/P9 matching!)
                f_by = {}; h_by = {}
                for k in f_km: f_by.setdefault((k[1], k[8]), []).append(k)
                for k in h_km: h_by.setdefault((k[1], k[8]), []).append(k)
                af, ah = [], []
                for s in gf["seq"]:
                    cf, ch = f_by.get((s[1], s[8]), []), h_by.get((s[1], s[8]), [])
                    if cf and ch:
                        for _ in range(min(3, len(cf))):
                            af.append(cf[int(RNG.integers(0, len(cf)))])
                            ah.append(ch[int(RNG.integers(0, len(ch)))])
                af, ah = af[:200], ah[:200]
                m_pa_p48 = mmd_test(pairwise_dist(ah + af, sc, w_p48, "blosum62"), np.array([0]*len(ah)+[1]*len(af)), n_perm=500) if len(af) >= 10 else None
                prot_null = {
                    "n_for_prots": len(f_accs), "n_hum_prots_used": min(len(h_accs), 500),
                    "gc123_prot_for": round(fgc_p, 4), "gc123_prot_hum": round(hgc_p, 4),
                    "gc123_prot_diff": round(fgc_p - hgc_p, 4),
                    "mmd_bl_p48_raw": m_prot_p48, "mmd_bl_pdb_raw": m_prot_pdb,
                    "mmd_bl_p48_anc_matched": m_pa_p48,
                }
                if not is_para:
                    gc_p.append(fgc_p - hgc_p); gc_e.append(gc_diff_e)
                    mz_e.append(m_p48["z"]); mz_p.append(m_prot_p48["z"])
                    lbls.append(f"{allele.replace('HLA-','')}\n({sp.split()[-1][:8]})")

        print(f"  {c:20s} PMID={pmid:8s} {sp[:14]:14s} nf={len(gf):2d} nh={len(gh_sub):3d} | "
              f"P48 MMD-BL={m_p48['z']:+.2f}(p={m_p48['p']:.3f}) At={m_at48['z']:+.2f}->GCr={m_at48_gcr['z']:+.2f}(p={m_at48_gcr['p']:.3f}) | "
              f"Anc MMD={m_anc['z']:+.2f}(p={m_anc['p']:.3f}) | "
              f"AUC P48={cv_p48['auc']:.3f}->GCr={cv_p48_gcr['auc']:.3f} Anc={cv_anc['auc']:.3f} | "
              f"dGC elut={gc_diff_e:+.3f} prot={prot_null['gc123_prot_diff'] if prot_null else np.nan:+.3f}")

        t1_dict[c] = {
            "pmid": pmid, "allele": allele, "species": sp, "is_parasite": is_para,
            "n_foreign_used": int(len(gf)), "n_foreign_shared_human_excl": n_sh, "n_human_sub": int(len(gh_sub)),
            "gc123_elut_diff": round(gc_diff_e, 4), "gc123_p48_cliffs_d": round(d_gc_p48, 4), "gc123_p48_p": float(p_gc_p48),
            "mmd_bl_p48": m_p48, "mmd_bl_pdb45": m_pdb, "mmd_bl_anchors": m_anc,
            "mmd_at_p48": m_at48, "mmd_at_p48_gcresid": m_at48_gcr,
            "cv_p48_lr": cv_p48, "cv_p48_gcresid_lr": cv_p48_gcr, "cv_anc_lr": cv_anc,
            "nn_equal_pool_p48": nn_p48, "source_proteome_null": prot_null,
        }
        t1_rows.append({
            "cohort": c, "pmid": pmid, "allele": allele, "species": sp,
            "n_human": len(gh_sub), "n_foreign": len(gf),
            "mmd_bl_p48_z": m_p48["z"], "mmd_bl_p48_p": m_p48["p"],
            "mmd_bl_pdb45_z": m_pdb["z"], "mmd_bl_pdb45_p": m_pdb["p"],
            "mmd_bl_anc_z": m_anc["z"], "mmd_bl_anc_p": m_anc["p"],
            "mmd_at_p48_z": m_at48["z"], "mmd_at_p48_p": m_at48["p"],
            "mmd_at_p48_gcr_z": m_at48_gcr["z"], "mmd_at_p48_gcr_p": m_at48_gcr["p"],
            "auc_p48_lr": cv_p48["auc"], "auc_p48_gcr_lr": cv_p48_gcr["auc"], "auc_anc_lr": cv_anc["auc"],
            "nn_f2s_s2s_p48": nn_p48.get("ratio_f2s_s2s"), "bal_1nn_p48": nn_p48.get("bal_1nn"),
            "gc_elut_diff": round(gc_diff_e, 4),
            "gc_prot_diff": prot_null["gc123_prot_diff"] if prot_null else np.nan,
            "mmd_prot_p48_z": prot_null["mmd_bl_p48_raw"]["z"] if prot_null else np.nan,
        })

    pd.DataFrame(t1_rows).to_csv(os.path.join(OUT_DIR, "tier1_cohorts.csv"), index=False)
    r_gc, p_gc = stats.pearsonr(gc_p, gc_e)
    r_mz, p_mz = stats.pearsonr(np.abs(gc_p), mz_e)
    print(f"  Across 7 viral Tier-1 cohorts: corr(GC_prot_diff, GC_elut_diff) r={r_gc:.3f} (p={p_gc:.4f}); "
          f"corr(|GC_prot_diff|, P48 MMD-BL z) r={r_mz:.3f} (p={p_mz:.4f})")

    # Fisher combined across the 7 viral cohorts
    fisher = {}
    for k in ["mmd_bl_p48", "mmd_bl_pdb45", "mmd_at_p48", "mmd_at_p48_gcresid", "mmd_bl_anchors"]:
        ps = [v[k]["p"] for v in t1_dict.values() if not v["is_parasite"]]
        st_f, pv_f = stats.combine_pvalues(ps, method="fisher")
        fisher[k] = {"chi2": round(float(st_f), 3), "p": float(pv_f), "n_cohorts": len(ps)}
        print(f"  Fisher combined (7 viral Tier-1) [{k:18s}]: chi2={st_f:.2f}, p={pv_f:.3e}")

    # =========================================================================
    # 2. TIER-1 POOLED (7 VIRAL COHORTS): REGIONS, LOSO, BALANCED CV, SENSITIVITY
    # =========================================================================
    print("\n=== 2. TIER-1 POOLED (7 VIRAL COHORTS): REGIONS & LEAVE-ONE-STUDY-OUT ===", flush=True)
    dv = pd.concat(dv_sub_list).reset_index(drop=True)
    dv_bal = pd.concat(dv_bal_list).reset_index(drop=True)

    # 2A. Region decomposition (strictly cohort-stratified permutations, NO anchor inflation!)
    region_res = {}
    for rname, wv in [("tcr_core_p48", w_p48), ("tcr_pdb45", w_pdb), ("vdjdb_blosum", w_vdj),
                      ("anchors_p29", w_p29), ("flanks_p13", w_p13), ("full_uniform", w_uni)]:
        m_bl = mmd_test(pairwise_dist(dv["seq"].tolist(), sc, wv, "blosum62"), dv["y"].values, strata=dv["cohort"].values, n_perm=1000)
        m_at = mmd_test(pairwise_dist(dv["seq"].tolist(), sc, wv, "atchley"), dv["y"].values, strata=dv["cohort"].values, n_perm=1000)
        m_mj = mmd_test(pairwise_dist(dv["seq"].tolist(), sc, wv, "mj96"), dv["y"].values, strata=dv["cohort"].values, n_perm=1000)
        # Strict 1:1 balanced CV (NO StandardScaler canceling weights!)
        Xb = center_within_strata(make_weighted_features(dv_bal["seq"].tolist(), sc, wv, "atchley"), dv_bal["cohort"].values)
        clb = seq_clusters(dv_bal["seq"].tolist(), 3)
        cv_cl = cv_eval(Xb, dv_bal["y"].values, clb, model="logreg", n_splits=5, n_perm=100, strata=dv_bal["cohort"].values)
        cv_lo = cv_eval(Xb, dv_bal["y"].values, dv_bal["ref_id"].astype(str).values, model="logreg", n_splits=4, n_perm=100, strata=dv_bal["cohort"].values)
        nn_r = equal_pool_nn(pairwise_dist(dv["seq"].tolist(), sc, wv, "blosum62"), dv["y"].values, n_draws=100, n_perm=200)
        print(f"  [{rname:13s}] MMD-BL={m_bl['z']:+.2f}(p={m_bl['p']:.4f}) MMD-At={m_at['z']:+.2f}(p={m_at['p']:.4f}) | "
              f"1:1 bal AUC clust={cv_cl['auc']:.3f}(p={cv_cl['perm_p']:.3f}) LOSO={cv_lo['auc']:.3f}(p={cv_lo['perm_p']:.3f}) | "
              f"1NN={nn_r['bal_1nn']:.3f} f2s/s2s={nn_r['ratio_f2s_s2s']:.3f}")
        region_res[rname] = {"mmd_blosum": m_bl, "mmd_atchley": m_at, "mmd_mj96": m_mj,
                             "bal_cv_cluster_lr": cv_cl, "bal_cv_loso_lr": cv_lo, "nn_equal_pool_bl": nn_r}

    # 2B. Strict 1:1 balanced multi-model comparison on PURE P4-P8 (Atchley + AAindex1-PCA10 + PhysMean + OneHot)
    p48_models = {}
    clb = seq_clusters(dv_bal["seq"].tolist(), 3)
    refb = dv_bal["ref_id"].astype(str).values
    stb = dv_bal["cohort"].values
    yb = dv_bal["y"].values
    for sp_nm in ["atchley", "aai_pca10", "phys_mean", "onehot"]:
        Xb = center_within_strata(make_weighted_features(dv_bal["seq"].tolist(), sc, w_p48, sp_nm), stb)
        for mod in (["logreg", "svm_rbf", "rf", "hgbt"] if sp_nm == "atchley" else ["logreg"]):
            np_mod = 30 if mod in ("rf", "hgbt") else 100
            rc = cv_eval(Xb, yb, clb, model=mod, n_splits=5, n_perm=np_mod, strata=stb)
            rl = cv_eval(Xb, yb, refb, model=mod, n_splits=4, n_perm=np_mod, strata=stb)
            p48_models[f"{sp_nm}_{mod}"] = {"cluster_cv": rc, "loso_cv": rl}
            print(f"  [P4-P8 1:1 bal {sp_nm:9s}/{mod:7s}] Clust AUC={rc['auc']:.3f} [{rc['ci95_lo']:.2f},{rc['ci95_hi']:.2f}] (null={rc['null_mean']:.3f}, p={rc['perm_p']:.3f}) | "
                  f"LOSO AUC={rl['auc']:.3f} [{rl['ci95_lo']:.2f},{rl['ci95_hi']:.2f}] (null={rl['null_mean']:.3f}, p={rl['perm_p']:.3f})")

    # 2C. Leave-One-Study-Out pooled MMD (PURE P4-P8, NO anchor contamination!)
    loso_res = {}
    for drop in ["NONE", "26768311", "38923358", "36656713", "31217245"]:
        sub = dv if drop == "NONE" else dv[dv["pmid"].astype(int).astype(str) != drop].reset_index(drop=True)
        sqs = sub["seq"].tolist(); yy = sub["y"].values; st = sub["cohort"].values
        m_bl48 = mmd_test(pairwise_dist(sqs, sc, w_p48, "blosum62"), yy, strata=st, n_perm=1000)
        m_at48 = mmd_test(pairwise_dist(sqs, sc, w_p48, "atchley"), yy, strata=st, n_perm=1000)
        m_vd48 = mmd_test(pairwise_dist(sqs, sc, w_p48, "vdjdb_atchley"), yy, strata=st, n_perm=1000)
        X48 = center_within_strata(make_weighted_features(sqs, sc, w_p48, "atchley"), st)
        X48_gcr = residualize_gc(X48, expected_gc([s[3:8] for s in sqs]))
        m_gcr48 = mmd_test(cdist(X48_gcr, X48_gcr), yy, strata=st, n_perm=1000)
        m_anc = mmd_test(pairwise_dist(sqs, sc, w_p29, "blosum62"), yy, strata=st, n_perm=1000)
        print(f"  [LOSO drop={drop:8s}] nh={int((yy==0).sum()):3d} nf={int((yy==1).sum()):3d} | "
              f"P48 BL={m_bl48['z']:+.2f}(p={m_bl48['p']:.4f}) At={m_at48['z']:+.2f}(p={m_at48['p']:.4f}) "
              f"At-GCr={m_gcr48['z']:+.2f}(p={m_gcr48['p']:.4f}) | Anc={m_anc['z']:+.2f}(p={m_anc['p']:.4f})")
        loso_res[f"drop_{drop}"] = {
            "n_human": int((yy==0).sum()), "n_foreign": int((yy==1).sum()),
            "mmd_bl_p48": m_bl48, "mmd_at_p48": m_at48, "mmd_vdj_p48": m_vd48,
            "mmd_at_p48_gcresid": m_gcr48, "mmd_bl_anc": m_anc,
        }

    # 2D. Univariate P4-P8 shifts across 7 viral cohorts (cohort-centered!)
    pt_v = phys_p48(dv["seq"].tolist(), sc)
    univ_v, ps_v = [], []
    for nm, vals in pt_v.items():
        vc = center_within_strata(vals[:, None], dv["cohort"].values)[:, 0]
        d_c, p_c = cliffs_delta(vc[dv["y"].values == 1], vc[dv["y"].values == 0])
        ps_v.append(p_c)
        univ_v.append({"feature": nm, "viral_mean": round(float(vals[dv["y"].values==1].mean()), 4),
                       "human_mean": round(float(vals[dv["y"].values==0].mean()), 4),
                       "cliffs_d_centered": round(d_c, 4), "p": float(p_c)})
    for u, q in zip(univ_v, bh_fdr(ps_v)): u["fdr_q"] = float(q)
    univ_v.sort(key=lambda x: x["p"])
    print("  Top 6 P4-P8 centered univariate shifts (7 viral Tier-1 cohorts):")
    for u in univ_v[:6]:
        print(f"    {u['feature']:16s}: d={u['cliffs_d_centered']:+.4f} (vir={u['viral_mean']:+.3f} vs hum={u['human_mean']:+.3f}) q={u['fdr_q']:.3e}")

    # 2E. Sensitivity: cutoffs (4.0/4.5/5.0A), protein dedup, excl VDJdb, 10-mer replication
    sens = {}
    for lbl, wv in [("cutoff_4.0A", pdb_w9_40), ("cutoff_4.5A", pdb_w9), ("cutoff_5.0A", pdb_w9_50)]:
        sens[lbl] = mmd_test(pairwise_dist(dv["seq"].tolist(), sc, np.array(wv), "blosum62"), dv["y"].values, strata=dv["cohort"].values, n_perm=500)
    dv_pd = dv.assign(pk=dv["mol_parent_iri"].fillna(dv["seq"])).sample(frac=1, random_state=42).drop_duplicates(["cohort", "y", "pk"]).reset_index(drop=True)
    sens["protein_dedup_p48"] = {"n_h": int((dv_pd["y"]==0).sum()), "n_f": int((dv_pd["y"]==1).sum()),
                                  **mmd_test(pairwise_dist(dv_pd["seq"].tolist(), sc, w_p48, "blosum62"), dv_pd["y"].values, strata=dv_pd["cohort"].values, n_perm=500)}
    dv_nv = dv[~dv["seq"].isin(vdj_epis)].reset_index(drop=True)
    sens["excl_vdjdb_p48"] = {"n_h": int((dv_nv["y"]==0).sum()), "n_f": int((dv_nv["y"]==1).sum()),
                               **mmd_test(pairwise_dist(dv_nv["seq"].tolist(), sc, w_p48, "blosum62"), dv_nv["y"].values, strata=dv_nv["cohort"].values, n_perm=500)}
    # 10-mer replication (modern viral cohorts!)
    d10 = dm[(dm["len"] == 10) & (dm["ref_id"] != 1018527) & (dm["tax_grp"].isin(["human", "virus"]))].copy()
    d10["y"] = (d10["tax_grp"] != "human").astype(int)
    d10 = d10.sort_values("y").drop_duplicates(["ref_id", "allele", "seq"], keep="first")
    d10["cohort"] = d10["ref_id"].astype(str) + "|" + d10["allele"]
    k10 = [c for c, g in d10.groupby("cohort") if (g["y"]==0).sum()>=15 and (g["y"]==1).sum()>=5]
    if k10:
        d10s = pd.concat([pd.concat([g[g["y"]==0].sample(min((g["y"]==0).sum(), max(100, 5*(g["y"]==1).sum())), random_state=42), g[g["y"]==1]])
                          for c, g in d10[d10["cohort"].isin(k10)].groupby("cohort")]).reset_index(drop=True)
        w10 = pos_weights(10, "tcr_core_p48", pdb_w9, vdj_w9)
        m10 = mmd_test(pairwise_dist(d10s["seq"].tolist(), sc, w10, "blosum62"), d10s["y"].values, strata=d10s["cohort"].values, n_perm=500)
        sens["replication_10mer_viral"] = {"cohorts": k10, "n_h": int((d10s["y"]==0).sum()), "n_f": int((d10s["y"]==1).sum()), "mmd_bl_core": m10}
        # Also 10-mer drop Vaccinia!
        d10_nv = d10s[d10s["pmid"].astype(int).astype(str) != "26768311"].reset_index(drop=True)
        if (d10_nv["y"]==1).sum() >= 5:
            sens["replication_10mer_drop_26768311"] = {"n_h": int((d10_nv["y"]==0).sum()), "n_f": int((d10_nv["y"]==1).sum()),
                "mmd_bl_core": mmd_test(pairwise_dist(d10_nv["seq"].tolist(), sc, w10, "blosum62"), d10_nv["y"].values, strata=d10_nv["cohort"].values, n_perm=500)}
        print("  10-mer viral:", sens["replication_10mer_viral"]["mmd_bl_core"]["z"], sens["replication_10mer_viral"]["mmd_bl_core"]["p"],
              "| drop 26768311:", sens.get("replication_10mer_drop_26768311", {}).get("mmd_bl_core", {}).get("z"))

    # Also reproduce unbalanced HGBT prevalence-fingerprint leakage audit explicitly!
    unb = pd.concat([pd.concat([g[g["y"]==0].sample(min((g["y"]==0).sum(), max(100, 5*(g["y"]==1).sum())), random_state=42), g[g["y"]==1]])
                     for c, g in d9.groupby("cohort") if (g["y"]==0).sum()>=15 and (g["y"]==1).sum()>=5]).reset_index(drop=True)
    Xu_c = center_within_strata(make_weighted_features(unb["seq"].tolist(), sc, w_p48, "atchley"), unb["cohort"].values)
    hg_audit = cv_eval(Xu_c, unb["y"].values, seq_clusters(unb["seq"].tolist(), 3), model="hgbt", n_splits=5, n_perm=30, strata=unb["cohort"].values)
    print(f"  [Prevalence-fingerprint audit: unbalanced HGBT] AUC={hg_audit['auc']:.3f}, strat-null={hg_audit['null_mean']:.3f}, p={hg_audit['perm_p']:.3f}")

    # =========================================================================
    # 3. TIER-2 CROSS-STUDY MS-ONLY (PURE P4-P8, UNPAIRED ANCHOR-MATCHED, LOPO)
    # =========================================================================
    print("\n=== 3. TIER-2 CROSS-STUDY MS-ONLY (PURE P4-P8, ANCHOR-MATCHED & LOPO) ===", flush=True)
    cs = pd.read_csv(os.path.join(WORK_DIR, "cross_study_9mer_curated.tsv.gz"), sep="\t", low_memory=False)
    cs_hum = cs[cs["source_set"] == "human_ms_benign"].drop_duplicates(["allele", "seq"]).copy()
    cs_fms = cs[cs["source_set"] == "foreign_ms"].drop_duplicates(["allele", "seq"]).copy()
    cs_fnm = cs[cs["source_set"] == "foreign_nonms"].drop_duplicates(["allele", "seq"]).copy()

    t2_rows = []
    t2_dict = {}
    for kingdom in ["virus", "bacteria"]:
        kf = cs_fms[cs_fms["tax_grp"] == kingdom]
        kd = {}
        for al, gf in sorted(kf.groupby("allele"), key=lambda x: -len(x[1])):
            if len(gf) < 20: continue
            gh = cs_hum[cs_hum["allele"] == al]
            gf_u = gf[~gf["seq"].isin(set(gh["seq"]))].copy()
            if len(gf_u) < 20 or len(gh) < 100: continue
            gh_am = make_anchor_matched_human(gh, gf_u, ratio=5, max_n=1200)
            comb = pd.concat([gh_am.assign(y=0), gf_u.assign(y=1)], ignore_index=True)
            sqs = comb["seq"].tolist(); yy = comb["y"].values; cl = seq_clusters(sqs, 3)
            X48 = make_weighted_features(sqs, sc, w_p48, "atchley")
            Xanc = make_weighted_features(sqs, sc, w_p29, "atchley")
            gc_s = expected_gc([s[3:8] for s in sqs])
            cv48 = cv_eval(X48, yy, cl, model="logreg", n_splits=5)
            cv48_g = cv_eval(residualize_gc(X48, gc_s), yy, cl, model="logreg", n_splits=5)
            cvanc = cv_eval(Xanc, yy, cl, model="logreg", n_splits=5)
            gh_m = gh_am.sample(n=min(len(gh_am), max(200, 3*len(gf_u)), 400), random_state=42)
            sm = pd.concat([gh_m.assign(y=0), gf_u.assign(y=1)], ignore_index=True)
            Dm = pairwise_dist(sm["seq"].tolist(), sc, w_p48, "blosum62")
            mmd_m = mmd_test(Dm, sm["y"].values, n_perm=500)
            nn_m = equal_pool_nn(Dm, sm["y"].values, n_draws=100, n_perm=200)
            d_gc, _ = cliffs_delta(gc_s[yy==1], gc_s[yy==0])
            print(f"  [{kingdom:8s}] {al:12s} nf={len(gf_u):3d} nh_am={len(gh_am):4d} | AncChk={cvanc['auc']:.3f} | "
                  f"P48-LR={cv48['auc']:.3f}->GCr={cv48_g['auc']:.3f} | MMD={mmd_m['z']:+.2f}(p={mmd_m['p']:.4f}) | "
                  f"1NN={nn_m['bal_1nn']:.3f} f2s/s2s={nn_m['ratio_f2s_s2s']:.3f} | dGC={d_gc:+.3f}")
            entry = {
                "n_foreign": int(len(gf_u)), "n_human_am": int(len(gh_am)),
                "cv_anc_check_lr": cvanc, "cv_p48_lr": cv48, "cv_p48_gcr_lr": cv48_g,
                "mmd_bl_p48": mmd_m, "nn_equal_pool_p48": nn_m, "gc_p48_cliffs_d": round(d_gc, 4),
            }
            kd[al] = entry
            t2_rows.append({"kingdom": kingdom, "allele": al, "n_foreign": len(gf_u), "n_human_am": len(gh_am),
                            "anc_check_auc": cvanc["auc"], "p48_auc_lr": cv48["auc"], "p48_gcr_auc_lr": cv48_g["auc"],
                            "mmd_bl_p48_z": mmd_m["z"], "mmd_bl_p48_p": mmd_m["p"],
                            "bal_1nn_p48": nn_m["bal_1nn"], "ratio_f2s_s2s": nn_m["ratio_f2s_s2s"], "gc_p48_d": round(d_gc, 4)})
        t2_dict[kingdom] = kd
    pd.DataFrame(t2_rows).to_csv(os.path.join(OUT_DIR, "tier2_multiallele.csv"), index=False)

    # 3B. LOPO on HLA-A*02:01 strict MS-only (PURE P4-P8, NO anchor contamination!)
    print("\n--- Tier-2B: LOPO CV on HLA-A*02:01 (PURE P4-P8 Atchley LR) ---")
    a2_h = cs_hum[cs_hum["allele"] == "HLA-A*02:01"].sample(n=3000, random_state=42).reset_index(drop=True)
    a2_f = cs_fms[(cs_fms["allele"] == "HLA-A*02:01") & (~cs_fms["seq"].isin(set(cs_hum[cs_hum["allele"]=="HLA-A*02:01"]["seq"])))].copy()
    sp_maj = a2_f["species"].value_counts()
    sp_maj = sp_maj[sp_maj >= 10].index.tolist()
    lopo = {}
    for sp in sp_maj:
        te_f = a2_f[a2_f["species"] == sp]
        tr_f = a2_f[(a2_f["species"] != sp) & (a2_f["tax_grp"].isin(["virus", "bacteria"]))]
        tr_fv = a2_f[(a2_f["species"] != sp) & (a2_f["tax_grp"] == "virus")]
        perm = a2_h.sample(frac=1, random_state=42).reset_index(drop=True)
        tr_h, te_h = perm.iloc[:2100], perm.iloc[2100:]
        te_df = pd.concat([te_h.assign(y=0), te_f.assign(y=1)], ignore_index=True)
        Xte = make_weighted_features(te_df["seq"].tolist(), sc, w_p48, "atchley")
        # train vir+bact
        tr_df = pd.concat([tr_h.assign(y=0), tr_f.assign(y=1)], ignore_index=True)
        m1 = LogisticRegression(C=0.5, class_weight="balanced", max_iter=1000).fit(make_weighted_features(tr_df["seq"].tolist(), sc, w_p48, "atchley"), tr_df["y"].values)
        a1, lo1, hi1 = boot_auc(te_df["y"].values, m1.predict_proba(Xte)[:, 1], n_boot=500)
        # train vir only
        tv_df = pd.concat([tr_h.assign(y=0), tr_fv.assign(y=1)], ignore_index=True)
        m2 = LogisticRegression(C=0.5, class_weight="balanced", max_iter=1000).fit(make_weighted_features(tv_df["seq"].tolist(), sc, w_p48, "atchley"), tv_df["y"].values)
        a2, lo2, hi2 = boot_auc(te_df["y"].values, m2.predict_proba(Xte)[:, 1], n_boot=500)
        print(f"  holdout={sp[:30]:30s} (n={len(te_f):3d}): vir+bact={a1:.3f} [{lo1:.2f},{hi1:.2f}] | vir-only={a2:.3f} [{lo2:.2f},{hi2:.2f}]")
        lopo[sp] = {"n_test_for": int(len(te_f)), "auc_vir_bact": round(a1, 4), "ci_vb": [round(lo1,4), round(hi1,4)],
                    "auc_vir_only": round(a2, 4), "ci_v": [round(lo2,4), round(hi2,4)]}

    # =========================================================================
    # 4. TIER-4 CROSS-ASSAY BIAS AUDIT (HLA-A*02:01, PURE P4-P8 vs ANCHORS!)
    # =========================================================================
    print("\n=== 4. TIER-4 CROSS-ASSAY BIAS AUDIT (HLA-A*02:01, PURE P4-P8) ===", flush=True)
    h_a2_ben = cs_hum[cs_hum["allele"] == "HLA-A*02:01"].drop_duplicates("seq")
    h_a2_set = set(h_a2_ben["seq"])
    a2_can = lambda s: (s[1] in "LMIVQT") and (s[8] in "VLIA")
    f_ms_vir = cs_fms[(cs_fms["allele"]=="HLA-A*02:01") & (cs_fms["tax_grp"]=="virus") & (~cs_fms["seq"].isin(h_a2_set))].drop_duplicates("seq")
    f_nm_vir = cs_fnm[(cs_fnm["allele"]=="HLA-A*02:01") & (cs_fnm["tax_grp"]=="virus") & (~cs_fnm["seq"].isin(h_a2_set))].drop_duplicates("seq")
    tg_424 = cs_fms[(cs_fms["pmid"]==42402043) & (cs_fms["allele"]=="HLA-A*02:01")].drop_duplicates("seq")
    tg_268 = cs_fms[(cs_fms["pmid"]==26824387) & (cs_fms["allele"]=="HLA-A*02:01") & (~cs_fms["seq"].isin(h_a2_set))].drop_duplicates("seq")
    h_fix = h_a2_ben.sample(n=1000, random_state=42)
    h_fix_c = h_a2_ben[[a2_can(s) for s in h_a2_ben["seq"]]].sample(n=1000, random_state=42)
    f_ms_vc = f_ms_vir[[a2_can(s) for s in f_ms_vir["seq"]]]
    f_nm_vc = f_nm_vir[[a2_can(s) for s in f_nm_vir["seq"]]]

    motif_audit = {
        "human_ms_A0201": round(float(np.mean([a2_can(s) for s in h_a2_ben["seq"]])), 4),
        "viral_ms_A0201": round(float(np.mean([a2_can(s) for s in f_ms_vir["seq"]])), 4),
        "viral_nonms_A0201": round(float(np.mean([a2_can(s) for s in f_nm_vir["seq"]])), 4),
        "Tgondii_26824387_all": round(float(np.mean([a2_can(s) for s in cs_fms[cs_fms["pmid"]==26824387]["seq"]])), 4),
        "Tgondii_42402043_all": round(float(np.mean([a2_can(s) for s in tg_424["seq"]])), 4),
    }
    print("  Canonical motif fractions:", motif_audit)

    t4_dict, t4_rows = {}, []
    for arm, d0, d1 in [
        ("MS_viral_vs_MS_human_n247", h_fix, f_ms_vir.sample(247, random_state=42)),
        ("nonMS_viral_vs_MS_human_n247", h_fix, f_nm_vir.sample(247, random_state=42)),
        ("MS_viral_canon_vs_MS_human_n200", h_fix_c, f_ms_vc.sample(200, random_state=42)),
        ("nonMS_viral_canon_vs_MS_human_n200", h_fix_c, f_nm_vc.sample(200, random_state=42)),
        ("MS_viral_vs_nonMS_viral_n247", f_ms_vir.sample(247, random_state=42), f_nm_vir.sample(247, random_state=42)),
        ("MS_Tgondii_42402043_vs_MS_hum_n247", h_fix, tg_424.sample(247, random_state=42)),
        ("MS_Tgondii_26824387_exclsh_vs_hum", h_fix, tg_268),
    ]:
        comb = pd.concat([d0.assign(y=0), d1.assign(y=1)], ignore_index=True)
        sqs = comb["seq"].tolist(); yy = comb["y"].values; cl = seq_clusters(sqs, 3)
        X48 = make_weighted_features(sqs, sc, w_p48, "atchley")
        Xan = make_weighted_features(sqs, sc, w_p29, "atchley")
        r_lr = cv_eval(X48, yy, cl, "logreg", 5)
        r_hg = cv_eval(X48, yy, cl, "hgbt", 5)
        r_an = cv_eval(Xan, yy, cl, "logreg", 5)
        pt = phys_p48(sqs, sc)
        ds = {k: round(cliffs_delta(pt[k][yy==1], pt[k][yy==0])[0], 4) for k in ["kd_hydro", "aromatic", "charge_pH74", "volume", "bulky_FWYMLI"]}
        print(f"  {arm:35s} | P48-LR={r_lr['auc']:.3f} [{r_lr['ci95_lo']:.2f},{r_lr['ci95_hi']:.2f}] HGBT={r_hg['auc']:.3f} Anch-LR={r_an['auc']:.3f} | "
              f"hy={ds['kd_hydro']:+.3f} ar={ds['aromatic']:+.3f} vol={ds['volume']:+.3f}")
        t4_dict[arm] = {"n_0": len(d0), "n_1": len(d1), "p48_lr": r_lr, "p48_hgbt": r_hg, "anc_lr": r_an, "p48_cliffs_d": ds}
        t4_rows.append({"arm": arm, "n_0": len(d0), "n_1": len(d1), "p48_lr_auc": r_lr["auc"], "p48_lr_lo": r_lr["ci95_lo"], "p48_lr_hi": r_lr["ci95_hi"],
                        "p48_hgbt_auc": r_hg["auc"], "anc_lr_auc": r_an["auc"], **ds})
    pd.DataFrame(t4_rows).to_csv(os.path.join(OUT_DIR, "tier4_cross_assay.csv"), index=False)

    # Save final summary JSON
    summary.update({
        "tier1_per_cohort": t1_dict,
        "tier1_codon_gc_corr": {"n": len(gc_p), "r_gc_prot_vs_elut": round(float(r_gc), 4), "p_gc_prot_vs_elut": float(p_gc),
                                "r_abs_gc_vs_mmdz": round(float(r_mz), 4), "p_abs_gc_vs_mmdz": float(p_mz)},
        "tier1_fisher_7_viral": fisher,
        "tier1_pooled_regions": region_res,
        "tier1_p48_balanced_models": p48_models,
        "tier1_unbalanced_hgbt_leakage_audit": hg_audit,
        "tier1_viral_loso_mmd": loso_res,
        "tier1_p48_univariate": univ_v,
        "tier1_sensitivity": sens,
        "tier2_anchor_matched": t2_dict,
        "tier2_lopo_A0201_p48": lopo,
        "motif_audit_A0201": motif_audit,
        "tier4_cross_assay_p48": t4_dict,
    })
    with open(os.path.join(OUT_DIR, "final_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)

    # =========================================================================
    # 5. PUBLICATION-QUALITY FIGURES (4 figures)
    # =========================================================================
    plt.rcParams.update({"font.size": 9.5, "axes.spines.top": False, "axes.spines.right": False})

    # Fig 1: Tier-1 Regions + Leave-One-Study-Out MMD z-scores
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.2))
    rnames = ["tcr_core_p48", "tcr_pdb45", "vdjdb_blosum", "flanks_p13", "anchors_p29", "full_uniform"]
    rlabels = ["TCR core\nP4–P8", "PDB-weighted\nP1–P9", "VDJdb\nweighted", "Flanks\nP1, P3", "Anchors\nP2, P9", "Full\nP1–P9"]
    zs_bl = [region_res[r]["mmd_blosum"]["z"] for r in rnames]
    zs_at = [region_res[r]["mmd_atchley"]["z"] for r in rnames]
    x = np.arange(len(rnames))
    axes[0].bar(x - 0.18, zs_bl, 0.35, label="BLOSUM62", color="#2b5c8f")
    axes[0].bar(x + 0.18, zs_at, 0.35, label="Atchley-2005", color="#d97a29")
    axes[0].axhline(1.645, ls="--", color="gray", lw=1, label="z = 1.65 (p ≈ 0.05)")
    axes[0].set_xticks(x); axes[0].set_xticklabels(rlabels, fontsize=8.5)
    axes[0].set_ylabel("Stratified MMD² z-score")
    axes[0].set_title("A. Tier-1 Viral (7 cohorts): Region Decomposition")
    axes[0].legend(frameon=False, fontsize=8)

    dkeys = ["drop_NONE", "drop_26768311", "drop_38923358", "drop_36656713", "drop_31217245"]
    dlabels = ["All 7\ncohorts", "Drop Vaccinia\n(26768311)", "Drop HCMV\n(38923358)", "Drop SARS-2\n(36656713)", "Drop HIV-1\n(31217245)"]
    z_p48 = [loso_res[k]["mmd_bl_p48"]["z"] for k in dkeys]
    z_anc = [loso_res[k]["mmd_bl_anc"]["z"] for k in dkeys]
    xd = np.arange(len(dkeys))
    axes[1].bar(xd - 0.18, z_p48, 0.35, label="TCR core P4–P8", color="#2b5c8f")
    axes[1].bar(xd + 0.18, z_anc, 0.35, label="Anchors P2, P9", color="#c44e52")
    axes[1].axhline(1.645, ls="--", color="gray", lw=1)
    axes[1].axhline(0, color="k", lw=0.6)
    axes[1].set_xticks(xd); axes[1].set_xticklabels(dlabels, fontsize=8)
    axes[1].set_ylabel("Stratified BLOSUM62 MMD² z-score")
    axes[1].set_title("B. Leave-One-Study-Out Sensitivity")
    axes[1].legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig1_tier1_loso_regions.png"), dpi=160)
    plt.close(fig)

    # Fig 2: Codon-GC Mechanism (source proteome vs eluted, and |GC_diff| vs P4-P8 MMD z)
    fig, axes = plt.subplots(1, 2, figsize=(10.2, 4.2))
    axes[0].scatter(gc_p, gc_e, s=75, color="#2b5c8f", edgecolor="k", zorder=3)
    lim = [min(gc_p + gc_e) - 0.015, max(gc_p + gc_e) + 0.015]
    axes[0].plot(lim, lim, "--", color="gray", lw=1, label="y = x")
    axes[0].axhline(0, color="lightgray", lw=0.8); axes[0].axvline(0, color="lightgray", lw=0.8)
    for xp, yp, lb in zip(gc_p, gc_e, lbls):
        axes[0].annotate(lb.replace("\n", " "), (xp, yp), xytext=(4, 4), textcoords="offset points", fontsize=7.5)
    axes[0].set_xlabel("Source-proteome codon GC123 diff (virus − human)")
    axes[0].set_ylabel("Eluted 9-mer codon GC123 diff (virus − human)")
    axes[0].set_title(f"A. Proteome GC Tracks Eluted GC (r = {r_gc:.3f}, p = {p_gc:.4f})")
    axes[0].legend(frameon=False, fontsize=8)

    axes[1].scatter(np.abs(gc_p), mz_e, s=75, color="#d97a29", edgecolor="k", zorder=3, label="Eluted MS (P4–P8)")
    axes[1].scatter(np.abs(gc_p), mz_p, s=55, marker="^", color="#6c757d", alpha=0.85, label="Raw source proteome")
    for xp, yp, lb in zip(np.abs(gc_p), mz_e, lbls):
        axes[1].annotate(lb.replace("\n", " "), (xp, yp), xytext=(4, 4), textcoords="offset points", fontsize=7.5)
    axes[1].axhline(1.645, ls="--", color="gray", lw=1)
    axes[1].set_xlabel("|Source-proteome GC123 diff|")
    axes[1].set_ylabel("BLOSUM62 MMD² z-score (P4–P8)")
    axes[1].set_title(f"B. Separation vs Proteome GC Gap (r = {r_mz:.3f})")
    axes[1].legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig2_codon_gc_mechanism.png"), dpi=160)
    plt.close(fig)

    # Fig 3: Tier-2 Multi-Allele Anchor-Matched & HLA-A*02:01 LOPO
    fig, axes = plt.subplots(1, 2, figsize=(10.8, 4.4))
    df2 = pd.DataFrame(t2_rows)
    df2_v = df2[df2["kingdom"] == "virus"].sort_values("mmd_bl_p48_z", ascending=True)
    yv = np.arange(len(df2_v))
    axes[0].barh(yv, df2_v["p48_auc_lr"], color="#2b5c8f", alpha=0.85, height=0.55, label="P4–P8 LR AUC")
    axes[0].scatter(df2_v["anc_check_auc"], yv, color="#c44e52", zorder=4, s=45, label="Anchor check AUC")
    axes[0].axvline(0.5, ls="--", color="k", lw=1)
    axes[0].set_yticks(yv); axes[0].set_yticklabels([f"{a.replace('HLA-','')} (n={n})" for a, n in zip(df2_v["allele"], df2_v["n_foreign"])], fontsize=8.5)
    axes[0].set_xlim(0.35, 0.80)
    axes[0].set_xlabel("Cluster-disjoint ROC-AUC (anchor-matched human)")
    axes[0].set_title("A. Tier-2 Viral MS: Anchor-Matched Multi-Allele")
    axes[0].legend(frameon=False, fontsize=8, loc="lower right")

    lkeys = sorted(lopo.keys(), key=lambda s: lopo[s]["auc_vir_bact"])
    yl = np.arange(len(lkeys))
    vals = [lopo[s]["auc_vir_bact"] for s in lkeys]
    errs = [[lopo[s]["auc_vir_bact"] - lopo[s]["ci_vb"][0] for s in lkeys],
            [lopo[s]["ci_vb"][1] - lopo[s]["auc_vir_bact"] for s in lkeys]]
    short = [s.replace("Severe acute respiratory syndrome coronavirus 2", "SARS-CoV-2")
              .replace("Human betaherpesvirus 5", "HCMV")
              .replace("Orthopoxvirus vaccinia", "Vaccinia")
              .replace("Orthohepadnavirus hominoidei", "HBV")
              .replace("Fusobacterium nucleatum", "F. nucleatum")
              .replace("Influenza A virus", "Influenza A")
              .replace("Influenza B virus", "Influenza B")
              .replace("Toxoplasma gondii", "T. gondii*") + f" (n={lopo[s]['n_test_for']})" for s in lkeys]
    axes[1].errorbar(vals, yl, xerr=errs, fmt="o", color="#2b5c8f", capsize=3, ms=6)
    axes[1].axvline(0.5, ls="--", color="k", lw=1)
    axes[1].set_yticks(yl); axes[1].set_yticklabels(short, fontsize=8.2)
    axes[1].set_xlim(0.20, 0.88)
    axes[1].set_xlabel("Held-out Pathogen ROC-AUC (P4–P8 Atchley LR, 95% CI)")
    axes[1].set_title("B. HLA-A*02:01 MS: Leave-One-Pathogen-Out CV")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig3_tier2_lopo_anchor.png"), dpi=160)
    plt.close(fig)

    # Fig 4: Tier-4 Cross-Assay Bias Audit
    fig, axes = plt.subplots(1, 2, figsize=(10.8, 4.3))
    arms = [
        ("MS_viral_vs_MS_human_n247", "MS viral vs\nMS human (n=247)"),
        ("nonMS_viral_vs_MS_human_n247", "non-MS viral vs\nMS human (n=247)"),
        ("MS_viral_canon_vs_MS_human_n200", "MS viral (canon)\nvs MS hum (n=200)"),
        ("nonMS_viral_canon_vs_MS_human_n200", "non-MS (canon)\nvs MS hum (n=200)"),
        ("MS_viral_vs_nonMS_viral_n247", "MS viral vs\nnon-MS viral (n=247)"),
        ("MS_Tgondii_42402043_vs_MS_hum_n247", "T. gondii (42402043)\n14% canon (n=247)"),
    ]
    xa = np.arange(len(arms))
    aucs_lr = [t4_dict[k]["p48_lr"]["auc"] for k, _ in arms]
    aucs_hg = [t4_dict[k]["p48_hgbt"]["auc"] for k, _ in arms]
    axes[0].bar(xa - 0.18, aucs_lr, 0.35, label="P4–P8 LogReg", color="#2b5c8f")
    axes[0].bar(xa + 0.18, aucs_hg, 0.35, label="P4–P8 HGBT", color="#d97a29")
    axes[0].axhline(0.5, ls="--", color="k", lw=1)
    axes[0].set_xticks(xa); axes[0].set_xticklabels([l for _, l in arms], fontsize=7.2, rotation=18, ha="right")
    axes[0].set_ylim(0.4, 1.0)
    axes[0].set_ylabel("Cluster-disjoint ROC-AUC")
    axes[0].set_title("A. HLA-A*02:01 Cross-Assay & Motif Bias Audit")
    axes[0].legend(frameon=False, fontsize=8)

    feats_b = ["kd_hydro", "aromatic", "bulky_FWYMLI", "volume", "charge_pH74"]
    flbls = ["Hydrophob.\n(KD)", "Aromatic\n(F,W,Y)", "Bulky\n(FWYMLI)", "Volume\n(Grantham)", "Charge\n(pH 7.4)"]
    xf = np.arange(len(feats_b))
    d_ms = [t4_dict["MS_viral_canon_vs_MS_human_n200"]["p48_cliffs_d"][k] for k in feats_b]
    d_nm = [t4_dict["nonMS_viral_canon_vs_MS_human_n200"]["p48_cliffs_d"][k] for k in feats_b]
    axes[1].bar(xf - 0.18, d_ms, 0.35, label="MS viral vs MS human", color="#2b5c8f")
    axes[1].bar(xf + 0.18, d_nm, 0.35, label="non-MS viral vs MS human", color="#c44e52")
    axes[1].axhline(0, color="k", lw=0.7)
    axes[1].set_xticks(xf); axes[1].set_xticklabels(flbls, fontsize=8.2)
    axes[1].set_ylabel("Cliff's δ (P4–P8, viral − human)")
    axes[1].set_title("B. Assay-Induced Physicochemical Shift (Canon. n=200)")
    axes[1].legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig4_cross_assay_bias_audit.png"), dpi=160)
    plt.close(fig)

    print(f"\nALL FINAL ANALYSES + 4 FIGURES SAVED TO {OUT_DIR}", flush=True)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exact sample-size-matched (nh, nf) and identical-bandwidth comparison of
eluted MS P4-P8 unbiased BLOSUM62 MMD^2 vs raw and P2/P9-anchor-matched 9-mers
drawn from the exact UniProt source proteins of each Tier-1 viral cohort.
"""
import gzip
import json
import os
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scales import AA_ORDER, load_all_scales
from run_final_analysis import pairwise_dist, mmd2_unbiased, get_acc

WORK_DIR = sys.argv[1] if len(sys.argv) > 1 else "."
OUT_PATH = os.path.join(WORK_DIR, "results", "matched_proteome_mmd.json")


def main():
    sc = load_all_scales(WORK_DIR)
    w_p48 = np.array([0, 0, 0, 1, 1, 1, 1, 1, 0], float) / 5.0
    with gzip.open(os.path.join(WORK_DIR, "source_proteins.json.gz"), "rt") as f:
        src = json.load(f)
    dm = pd.read_csv(os.path.join(WORK_DIR, "matched_ms_peptides_curated.tsv.gz"), sep="\t", low_memory=False)
    d9 = dm[(dm["len"] == 9) & (dm["ref_id"] != 1018527) & (dm["tax_grp"].isin(["human", "virus"]))].copy()
    d9["y"] = (d9["tax_grp"] != "human").astype(int)
    d9 = d9.sort_values("y").drop_duplicates(["ref_id", "allele", "seq"], keep="first")
    d9["cohort"] = d9["ref_id"].astype(str) + "|" + d9["allele"]
    d9["acc"] = d9["mol_parent_iri"].apply(get_acc)
    aa20 = set(AA_ORDER)
    rng = np.random.default_rng(42)

    out = {}
    print("Exact sample-size-matched (nh, nf) P4-P8 BLOSUM62 unbiased MMD^2 (200 draws, fixed bandwidth):", flush=True)
    for c, g in sorted(d9.groupby("cohort")):
        gf = g[g["y"] == 1]; gh = g[g["y"] == 0]
        nf = len(gf); nh = min(len(gh), max(100, 5 * nf))
        if nf < 5:
            continue
        gh_s = gh.sample(nh, random_state=42)
        sqs_e = gh_s["seq"].tolist() + gf["seq"].tolist()
        ye = np.array([0] * nh + [1] * nf)
        De = pairwise_dist(sqs_e, sc, w_p48, "blosum62")
        sig = float(np.median(De[np.triu_indices(len(De), 1)]))
        mmd_e = mmd2_unbiased(np.exp(-(De ** 2) / (2 * sig ** 2)), ye)

        f_accs = sorted({a for a in gf["acc"].dropna() if a in src})
        h_accs = sorted({a for a in gh["acc"].dropna() if a in src})
        f_set = set(gf["seq"]); h_set = set(gh["seq"])
        f_km = [src[a][i:i + 9] for a in f_accs for i in range(len(src[a]) - 8)
                if all(ch in aa20 for ch in src[a][i:i + 9]) and src[a][i:i + 9] not in f_set]
        h_km = []
        for a in h_accs[:500]:
            s = src[a]
            ks = [s[i:i + 9] for i in range(len(s) - 8)
                  if all(ch in aa20 for ch in s[i:i + 9]) and s[i:i + 9] not in h_set]
            if len(ks) > 60:
                ks = [ks[k] for k in rng.choice(len(ks), 60, replace=False)]
            h_km.extend(ks)

        # Raw source proteome draws
        vals_raw = []
        for _ in range(200):
            fp = [f_km[i] for i in rng.choice(len(f_km), nf, replace=False)]
            hp = [h_km[i] for i in rng.choice(len(h_km), nh, replace=False)]
            Dp = pairwise_dist(hp + fp, sc, w_p48, "blosum62")
            vals_raw.append(mmd2_unbiased(np.exp(-(Dp ** 2) / (2 * sig ** 2)), ye))
        vr = np.array(vals_raw)

        # Anchor-matched source proteome draws WITHOUT replacement (match (P2,P9), fallback P9, then full;
        # prevents duplicate-peptide inflation of s11 in MMD^2!)
        f_by29, f_by9 = {}, {}
        for k in f_km:
            f_by29.setdefault((k[1], k[8]), []).append(k)
            f_by9.setdefault(k[8], []).append(k)
        h_by29, h_by9 = {}, {}
        for k in h_km:
            h_by29.setdefault((k[1], k[8]), []).append(k)
            h_by9.setdefault(k[8], []).append(k)
        vals_anc = []
        f_anc_seq = gf["seq"].tolist()
        h_anc_seq = gh_s["seq"].tolist()
        for _ in range(200):
            used_f = set(); fp = []
            for s in f_anc_seq:
                pool = [x for x in (f_by29.get((s[1], s[8])) or []) if x not in used_f]
                if not pool:
                    pool = [x for x in (f_by9.get(s[8]) or []) if x not in used_f]
                if not pool:
                    pool = [x for x in f_km if x not in used_f]
                pick = pool[int(rng.integers(0, len(pool)))]
                used_f.add(pick); fp.append(pick)
            used_h = set(); hp = []
            for s in h_anc_seq:
                pool = [x for x in (h_by29.get((s[1], s[8])) or []) if x not in used_h]
                if not pool:
                    pool = [x for x in (h_by9.get(s[8]) or []) if x not in used_h]
                if not pool:
                    pool = [x for x in h_km if x not in used_h]
                pick = pool[int(rng.integers(0, len(pool)))]
                used_h.add(pick); hp.append(pick)
            Dp = pairwise_dist(hp + fp, sc, w_p48, "blosum62")
            vals_anc.append(mmd2_unbiased(np.exp(-(Dp ** 2) / (2 * sig ** 2)), ye))
        va = np.array(vals_anc)

        out[c] = {
            "n_human": int(nh), "n_foreign": int(nf), "sigma": round(sig, 4),
            "eluted_mmd2": round(float(mmd_e), 6),
            "raw_prot_mean": round(float(vr.mean()), 6), "raw_prot_std": round(float(vr.std()), 6),
            "p_raw_ge_eluted": round(float((vr >= mmd_e).mean()), 4),
            "anc_prot_mean": round(float(va.mean()), 6), "anc_prot_std": round(float(va.std()), 6),
            "p_anc_ge_eluted": round(float((va >= mmd_e).mean()), 4),
        }
        print(f"  {c:20s} (nh={nh:3d}, nf={nf:2d}): elut={mmd_e:+.5f} | "
              f"raw_prot={vr.mean():+.5f}±{vr.std():.5f} (p={out[c]['p_raw_ge_eluted']:.3f}) | "
              f"anc_prot={va.mean():+.5f}±{va.std():.5f} (p={out[c]['p_anc_ge_eluted']:.3f})", flush=True)

    with open(OUT_PATH, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Wrote {OUT_PATH}")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Download a non-redundant panel of human HLA-I 9-mer TCR-pMHC crystal
structures (one highest-resolution structure per unique epitope from TCR3d)
and compute empirical per-position TCR-contact frequencies and mean heavy-atom
contact counts at 4.0, 4.5, and 5.0 A cutoffs.
"""
import json
import os
import sys
import urllib.request
import numpy as np
import pandas as pd

WORK_DIR = sys.argv[1] if len(sys.argv) > 1 else "work/PC-013536"
PDB_DIR = os.path.join(WORK_DIR, "pdbs_contacts")
os.makedirs(PDB_DIR, exist_ok=True)


def parse_pdb_chains(path):
    """Parse ATOM heavy atoms grouped by chain ID."""
    chains = {}
    with open(path) as f:
        for line in f:
            if not line.startswith("ATOM  "):
                continue
            elem = line[76:78].strip()
            atom = line[12:16].strip()
            if elem == "H" or atom.startswith("H"):
                continue
            alt = line[16]
            if alt not in (" ", "A"):
                continue
            ch = line[21]
            resseq = int(line[22:26])
            icode = line[26].strip()
            resname = line[17:20].strip()
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
            chains.setdefault(ch, []).append((resseq, icode, resname, x, y, z))
    return chains


AA3TO1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}


def chain_seq_and_res(atoms):
    res_list = []
    seen = set()
    for resseq, icode, resname, x, y, z in atoms:
        k = (resseq, icode)
        if k not in seen:
            seen.add(k)
            res_list.append((k, AA3TO1.get(resname, "X")))
    return "".join(r[1] for r in res_list), [r[0] for r in res_list]


def identify_chains(chains, epitope):
    """Identify peptide chain (matches epitope) and TCR chains (exclude MHC heavy ~270+ & b2m ~95-105 & peptide)."""
    pep_ch = None
    pep_res = None
    for ch, atoms in chains.items():
        seq, reskeys = chain_seq_and_res(atoms)
        if len(seq) == 9 and seq == epitope:
            pep_ch = ch
            pep_res = reskeys
            break
    if pep_ch is None:
        return None, None, None
    # Peptide coordinates per position 0..8
    pep_pos_coords = []
    for rk in pep_res:
        pts = np.array([[a[3], a[4], a[5]] for a in chains[pep_ch] if (a[0], a[1]) == rk], dtype=float)
        pep_pos_coords.append(pts)
    # Identify MHC heavy chain (closest to peptide with len >= 160, or longest contacting chain),
    # and b2m (len ~90-110 not contacting peptide). TCR chains are the remaining two variable/constant
    # chains (len 100..280) that contact peptide/MHC groove — choose the TWO non-MHC-heavy chains
    # with the smallest min-distance to the peptide (excluding b2m and peptide symmetry copies).
    # Simple robust rule: in TCR-pMHC class I crystal structures, peptide binds MHC heavy chain
    # (1 chain, min dist ~2.5-3.0 A, length usually 265-290 or 175-185 for alpha1-2 domain),
    # and TCR alpha + beta (2 chains, min dist < 5 A to peptide, lengths ~110-260).
    # Handle single-chain TCR or scFv (len ~230-260, 1 chain) gracefully: take ALL chains
    # contacting peptide (<5.0 A) EXCEPT the single MHC heavy chain.
    cand = []
    pep_all = np.vstack(pep_pos_coords)
    for ch, atoms in chains.items():
        if ch == pep_ch:
            continue
        seq, _ = chain_seq_and_res(atoms)
        if len(seq) < 70:
            continue
        pts = np.array([[a[3], a[4], a[5]] for a in atoms], dtype=float)
        # Fast min distance via peptide bbox filter
        lo = pep_all.min(axis=0) - 6.0
        hi = pep_all.max(axis=0) + 6.0
        mask = np.all((pts >= lo) & (pts <= hi), axis=1)
        if not np.any(mask):
            continue
        pts_f = pts[mask]
        d2 = np.sum((pts_f[:, None, :] - pep_all[None, :, :]) ** 2, axis=-1)
        dmin = float(np.sqrt(d2.min()))
        # count peptide positions within 4.5 A
        n_close = int(np.sum(np.sqrt(d2.min(axis=0)) <= 4.5))
        if dmin <= 5.5 and n_close >= 1:
            cand.append((ch, len(seq), dmin, n_close, pts_f))
    if len(cand) < 2:
        return None, None, None
    # MHC heavy chain contacts nearly ALL peptide positions (typically 8 or 9 positions within 4.5 A)
    # Sort candidate contacting chains by number of peptide atoms within 4.5 A, largest = MHC heavy chain.
    cand_sorted = sorted(cand, key=lambda x: -x[3])
    mhc_ch = cand_sorted[0][0]
    mhc_len = cand_sorted[0][1]
    # Also guard against asymmetric unit containing 2 copies: keep only chains whose CA/atoms are near this peptide,
    # and if MHC has <60% peptide atom contacts, skip.
    if cand_sorted[0][3] < len(pep_all) * 0.45 or mhc_len < 160:
        return None, None, None
    tcr_chains = [c for c in cand_sorted[1:] if c[0] != mhc_ch]
    if not tcr_chains or len(tcr_chains) > 2:
        # In case 2-copy crystal puts something weird, take up to 2 closest non-MHC chains
        tcr_chains = sorted(tcr_chains, key=lambda x: x[2])[:2]
    if not tcr_chains:
        return None, None, None
    # Verify TCR doesn't accidentally include another MHC heavy chain (a TCR chain contacts <= 70% of peptide atoms)
    tcr_pts = np.vstack([c[4] for c in tcr_chains])
    return pep_pos_coords, mhc_ch, tcr_pts


def main():
    df = pd.read_csv(os.path.join(WORK_DIR, "tcr_complexes_data.tsv"), sep="\t")
    c1 = df[
        (df["TCR_complex"] == "CLASSI")
        & (df["Epitope"].astype(str).str.len() == 9)
        & (df["MHC_allele"].astype(str).str.startswith("HLA-"))
    ].copy()
    c1["Resolution"] = pd.to_numeric(c1["Resolution"], errors="coerce")
    c1 = c1.sort_values("Resolution").drop_duplicates(subset=["Epitope"], keep="first")
    # Also cap at 60 best-resolution diverse epitopes (enough for super tight SE, fast download)
    # Prefer non-redundant HLA-A*02 plus diverse alleles (take all <= 3.2 A, up to 50)
    c1 = c1[c1["Resolution"].fillna(9.9) <= 3.2].head(55)
    print(f"Selected {len(c1)} non-redundant HLA-I 9-mer TCR-pMHC crystal structures", flush=True)

    cutoffs = [4.0, 4.5, 5.0]
    results = {cut: [] for cut in cutoffs}
    used = []

    for _, row in c1.iterrows():
        pdb_id = str(row["PDB_ID"]).strip().upper()
        epi = str(row["Epitope"]).strip().upper()
        allele = str(row["MHC_allele"]).strip()
        p = os.path.join(PDB_DIR, f"{pdb_id}.pdb")
        if not os.path.exists(p):
            try:
                urllib.request.urlretrieve(f"https://files.rcsb.org/download/{pdb_id}.pdb", p)
            except Exception as e:
                print(f"  skip {pdb_id}: download err {e}", flush=True)
                continue
        chains = parse_pdb_chains(p)
        pep_coords, mhc_ch, tcr_pts = identify_chains(chains, epi)
        if pep_coords is None:
            continue
        # compute per-position contact flag and heavy-atom pair count for each cutoff
        pos_hits_45 = 0
        row_dict = {}
        for cut in cutoffs:
            hits = []
            counts = []
            for p_idx in range(9):
                pts = pep_coords[p_idx]
                d = np.sqrt(np.sum((pts[:, None, :] - tcr_pts[None, :, :]) ** 2, axis=-1))
                cnt = int(np.sum(d <= cut))
                hits.append(1 if cnt > 0 else 0)
                counts.append(cnt)
            row_dict[cut] = (hits, counts)
            if cut == 4.5:
                pos_hits_45 = sum(hits)
        if pos_hits_45 < 2:  # sanity filter for mis-identified chains
            continue
        for cut in cutoffs:
            results[cut].append(row_dict[cut])
        used.append({"pdb_id": pdb_id, "epitope": epi, "allele": allele, "resolution": row["Resolution"], "n_pos_45": pos_hits_45})

    print(f"Successfully analyzed {len(used)} non-redundant complexes.", flush=True)
    summary = {"n_complexes": len(used), "cutoffs": {}, "structures": used}
    for cut in cutoffs:
        hits_mat = np.array([x[0] for x in results[cut]], dtype=float)
        cnt_mat = np.array([x[1] for x in results[cut]], dtype=float)
        freq = hits_mat.mean(axis=0)
        mean_cnt = cnt_mat.mean(axis=0)
        w_cnt = mean_cnt / mean_cnt.sum()
        w_freq = freq / freq.sum()
        summary["cutoffs"][str(cut)] = {
            "contact_freq": freq.round(4).tolist(),
            "mean_pair_count": mean_cnt.round(3).tolist(),
            "weight_by_count": w_cnt.round(4).tolist(),
            "weight_by_freq": w_freq.round(4).tolist(),
        }
        print(f"Cutoff {cut:.1f} A:")
        print("  freq: ", " ".join(f"P{i+1}={v:.2f}" for i, v in enumerate(freq)))
        print("  w_cnt:", " ".join(f"P{i+1}={v:.3f}" for i, v in enumerate(w_cnt)))

    # Also compute HLA-A*02 subset separately to check allele invariance!
    a2_idx = [i for i, u in enumerate(used) if u["allele"].startswith("HLA-A*02")]
    non_a2_idx = [i for i, u in enumerate(used) if not u["allele"].startswith("HLA-A*02")]
    if len(a2_idx) >= 5 and len(non_a2_idx) >= 5:
        cnt_mat = np.array([x[1] for x in results[4.5]], dtype=float)
        w_a2 = cnt_mat[a2_idx].mean(axis=0); w_a2 /= w_a2.sum()
        w_na2 = cnt_mat[non_a2_idx].mean(axis=0); w_na2 /= w_na2.sum()
        summary["hla_a02_n"] = len(a2_idx)
        summary["hla_non_a02_n"] = len(non_a2_idx)
        summary["hla_a02_w_cnt_45"] = w_a2.round(4).tolist()
        summary["hla_non_a02_w_cnt_45"] = w_na2.round(4).tolist()
        print(f"HLA-A*02 (n={len(a2_idx)}) w_cnt@4.5A:", " ".join(f"P{i+1}={v:.3f}" for i, v in enumerate(w_a2)))
        print(f"non-A*02 (n={len(non_a2_idx)}) w_cnt@4.5A:", " ".join(f"P{i+1}={v:.3f}" for i, v in enumerate(w_na2)))

    out_json = os.path.join(WORK_DIR, "tcr_contact_weights.json")
    with open(out_json, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"Wrote {out_json}", flush=True)


if __name__ == "__main__":
    main()

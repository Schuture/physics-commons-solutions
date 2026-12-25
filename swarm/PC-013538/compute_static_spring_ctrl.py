#!/usr/bin/env python3
"""
Compute exact uncoupled parallel-spring interface stiffness controls
  C_static_par = 1 / sum_{e in IF} w_e
for both uniform ANM-15 (w_e = 1) and heavy-atom ENM (hv_rc = 4.0, 4.5, 5.0 A),
plus exact PRODIGY-style contact-class & non-interacting-surface (NIS) features,
for all 43 TCR-pMHC cores and 98 non-TCR SKEMPI 2.0 shell28 complexes.
"""
import os
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
import extract_features as ef

BASE = os.path.dirname(os.path.abspath(__file__))

POLAR_AA = {"ASN", "GLN", "SER", "THR", "CYS", "TYR", "TRP"}
CHARGED_AA = {"ARG", "LYS", "ASP", "GLU", "HIS"}
APOLAR_AA = {"ALA", "VAL", "ILE", "LEU", "MET", "PHE", "PRO", "GLY"}

def aa_class(rn):
    if rn in CHARGED_AA: return "C"
    if rn in POLAR_AA: return "P"
    return "A"

def compute_controls(pdb_path, chains_p1, chains_p2, pep_chain=None, pep_res_max=-1,
                     tcra_chain=None, tcrb_chain=None, core_mode=False, mhc_class="I",
                     shell_radius=None):
    data = ef.parse_pdb_atoms(
        pdb_path, chains_p1, chains_p2, pep_chain, pep_res_max,
        tcra_chain, tcrb_chain, core_mode=core_mode, mhc_class=mhc_class,
        shell_radius=shell_radius,
    )
    ca = data["ca"]
    part = data["res_partner"]
    n = len(ca)
    diff = ca[:, None, :] - ca[None, :, :]
    dist = np.linalg.norm(diff, axis=-1)
    is_inter = part[:, None] != part[None, :]

    # 1. Static uncoupled parallel-spring compliance for ANM-15 (C_par = 1 / n_ca_edges_if)
    n_ca15 = int(np.sum((dist > 1e-6) & (dist <= 15.0) & is_inter) // 2)
    n_ca8 = int(np.sum((dist > 1e-6) & (dist <= 8.0) & is_inter) // 2)
    # 2. Static uncoupled parallel-spring compliance for hv-ENM (w_e = n_hv_pairs between res i,j)
    xyz = data["atom_xyz"]
    apart = data["atom_partner"]
    ares = data["atom_res"]
    tree = cKDTree(xyz)
    hv_sum = {}
    for rc in (4.0, 4.5, 5.0):
        pairs = tree.query_pairs(r=rc, output_type="ndarray")
        if len(pairs):
            inter = apart[pairs[:, 0]] != apart[pairs[:, 1]]
            hv_sum[rc] = int(np.sum(inter))
        else:
            hv_sum[rc] = 0

    # 3. PRODIGY-like (Vangone & Bonvin 2015) 6 residue-pair IC classes (heavy-atom <= 5.5 A)
    #    and NIS (non-interacting surface) residue class fractions
    pairs55 = tree.query_pairs(r=5.5, output_type="ndarray")
    ic_pairs = set()
    if_res = set()
    if len(pairs55):
        inter = apart[pairs55[:, 0]] != apart[pairs55[:, 1]]
        p_in = pairs55[inter]
        for a, b in p_in:
            r1, r2 = int(ares[a]), int(ares[b])
            if r1 > r2:
                r1, r2 = r2, r1
            ic_pairs.add((r1, r2))
            if_res.add(r1); if_res.add(r2)
    rnames = data["res_name"]
    ic_cnt = {"CC": 0, "CP": 0, "CA": 0, "PP": 0, "PA": 0, "AA": 0}
    for r1, r2 in ic_pairs:
        c1, c2 = aa_class(rnames[r1]), aa_class(rnames[r2])
        key = "".join(sorted([c1, c2], key=lambda x: {"C": 0, "P": 1, "A": 2}[x]))
        ic_cnt[key] += 1
    nis_res = [i for i in range(n) if i not in if_res]
    if nis_res:
        nis_cls = [aa_class(rnames[i]) for i in nis_res]
        nis_apolar = float(np.mean([c == "A" for c in nis_cls]))
        nis_charged = float(np.mean([c == "C" for c in nis_cls]))
    else:
        nis_apolar = nis_charged = np.nan

    return {
        "n_ca_if_15": n_ca15,
        "n_ca_if_8": n_ca8,
        "anm15_log_C_par": float(-np.log10(max(n_ca15, 1))),
        "hvenm40_log_C_par": float(-np.log10(max(hv_sum[4.0], 1))),
        "hvenm45_log_C_par": float(-np.log10(max(hv_sum[4.5], 1))),
        "hvenm50_log_C_par": float(-np.log10(max(hv_sum[5.0], 1))),
        "prodigy_ic_CC": ic_cnt["CC"],
        "prodigy_ic_CP": ic_cnt["CP"],
        "prodigy_ic_CA": ic_cnt["CA"],
        "prodigy_ic_PP": ic_cnt["PP"],
        "prodigy_ic_PA": ic_cnt["PA"],
        "prodigy_ic_AA": ic_cnt["AA"],
        "prodigy_nis_apolar": nis_apolar,
        "prodigy_nis_charged": nis_charged,
    }

def main():
    tdf = pd.read_csv(os.path.join(BASE, "features_tcr_core.csv"))
    rows = []
    for _, r in tdf.iterrows():
        c = compute_controls(
            os.path.join(BASE, "pdbs", f"{r['pdb']}.pdb"),
            r["mhc_chains"], r["tcr_alpha"] + r["tcr_beta"],
            r["pep_chain"], int(r["pep_res_max"]),
            r["tcr_alpha"], r["tcr_beta"],
            core_mode=True, mhc_class=r["mhc_class"],
        )
        c["pdb"] = r["pdb"]
        rows.append(c)
    pd.DataFrame(rows).to_csv(os.path.join(BASE, "controls_tcr_core.csv"), index=False)
    print(f"Saved controls_tcr_core.csv ({len(rows)} rows)")

    ndf = pd.read_csv(os.path.join(BASE, "features_nontcr_shell28.csv"))
    rows_n = []
    for _, r in ndf.iterrows():
        c = compute_controls(
            os.path.join(BASE, "pdbs_nontcr", f"{r['pdb']}.pdb"),
            str(r["chains_A"]), str(r["chains_B"]),
            core_mode=False, shell_radius=28.0,
        )
        c["pdb_tag"] = r["pdb_tag"]
        rows_n.append(c)
    pd.DataFrame(rows_n).to_csv(os.path.join(BASE, "controls_nontcr_shell28.csv"), index=False)
    print(f"Saved controls_nontcr_shell28.csv ({len(rows_n)} rows)")

if __name__ == "__main__":
    main()

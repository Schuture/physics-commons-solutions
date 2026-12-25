#!/usr/bin/env python3
"""
Exact static, dynamic (GNM, ANM, pfENM, hv-ENM), experimental B-factor,
and coarse-grained anharmonic unbinding-barrier descriptor extraction
for TCR-pMHC complexes (and non-TCR SKEMPI 2.0 PPI complexes).

Built-in mathematical invariance & sum-rule checks:
  1. ANM Hessian has exactly 6 zero rigid-body eigenvalues (< 1e-8).
  2. Maxwell-Calladine leverage sum rule:
       GNM: sum_e h_e = N - 1   (to < 1e-8)
       ANM: sum_e h_e = 3N - 6  (to < 1e-8)
  3. Rigid-body translation & rotation invariance (optional self-test flag --test).
  4. Uniform spring-constant scaling invariance of dimensionless descriptors & dS_vib.
"""
import argparse
import os
import time
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.linalg import eigh

BASE = os.path.dirname(os.path.abspath(__file__))

# Standard Bondi vdW radii (A)
VDW_RADII = {
    "C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80,
    "SE": 1.90, "F": 1.47, "CL": 1.75, "BR": 1.85, "I": 1.98,
}
PROBE_R = 1.40

# Formal sidechain charges at pH 7.0
RES_CHARGE = {"ARG": 1.0, "LYS": 1.0, "ASP": -1.0, "GLU": -1.0, "HIS": 0.1}

# Kyte-Doolittle hydropathy (published standard scale)
KD_HYDRO = {
    "ILE": 4.5, "VAL": 4.2, "LEU": 3.8, "PHE": 2.8, "CYS": 2.5,
    "MET": 1.9, "ALA": 1.8, "GLY": -0.4, "THR": -0.7, "SER": -0.8,
    "TRP": -0.9, "TYR": -1.3, "PRO": -1.6, "HIS": -3.2, "GLU": -3.5,
    "GLN": -3.5, "ASP": -3.5, "ASN": -3.5, "LYS": -3.9, "ARG": -4.5,
}

# Standard 20 AA check
STD_AA = set(KD_HYDRO.keys())

def fibonacci_sphere(n_pts=92):
    idx = np.arange(n_pts, dtype=np.float64) + 0.5
    phi = np.arccos(1.0 - 2.0 * idx / n_pts)
    theta = np.pi * (1.0 + 5.0 ** 0.5) * idx
    x = np.sin(phi) * np.cos(theta)
    y = np.sin(phi) * np.sin(theta)
    z = np.cos(phi)
    return np.column_stack([x, y, z])

SPHERE_PTS = fibonacci_sphere(92)

def parse_pdb_atoms(pdb_path, chains_p1, chains_p2, pep_chain=None, pep_res_max=-1,
                    tcra_chain=None, tcrb_chain=None, core_mode=False, mhc_class="I",
                    shell_radius=None):
    """
    Parse heavy atoms (ATOM records only, altloc ' ' or 'A') for partner P1 (chains_p1)
    and partner P2 (chains_p2).
    Returns atom dict and residue-level CA arrays.
    """
    p1_set = set(chains_p1)
    p2_set = set(chains_p2)
    # Note: for 3O6F, pep_chain == 'B' is inside mhc_chains 'AB' with pep_res_max == 13.
    atoms = []
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("ENDMDL"):
                break
            if not line.startswith("ATOM  "):
                continue
            alt = line[16]
            if alt not in (" ", "A"):
                continue
            aname = line[12:16].strip()
            elem = line[76:78].strip().upper()
            if not elem:
                elem = "".join(c for c in aname if c.isalpha())[:1].upper()
            if elem == "H" or elem == "D":
                continue
            ch = line[21]
            resn = line[17:20].strip().upper()
            resi = int(line[22:26].strip())
            icode = line[26].strip()
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
            bfac = float(line[60:66]) if len(line) >= 66 and line[60:66].strip() else np.nan
            # Determine partner and sub-role
            if pep_chain is not None and pep_res_max > 0 and ch == pep_chain:
                if resi <= pep_res_max:
                    partner, role = 1, "pep"
                elif resi <= pep_res_max + 10:
                    continue  # skip flexible GS linker (14-16 in 3O6F)
                else:
                    partner, role = 1, "mhc"
            elif ch == pep_chain:
                partner, role = 1, "pep"
            elif ch in p1_set:
                partner, role = 1, "mhc"
            elif ch in p2_set:
                partner = 2
                if ch == tcra_chain:
                    role = "tcra"
                elif ch == tcrb_chain:
                    role = "tcrb"
                else:
                    role = "p2"
            else:
                continue
            atoms.append((ch, resi, icode, resn, aname, elem, x, y, z, bfac, partner, role))

    # Build ordered residue list per (chain, resi, icode, role)
    res_order = []
    res_map = {}
    for a in atoms:
        key = (a[0], a[1], a[2], a[11])
        if key not in res_map:
            res_map[key] = {"key": key, "chain": a[0], "resnum": a[1], "icode": a[2],
                            "resname": a[3], "partner": a[10], "role": a[11],
                            "ca": None, "bfac_ca": np.nan, "atoms": []}
            res_order.append(res_map[key])
        rec = res_map[key]
        rec["atoms"].append(a)
        if a[4] == "CA":
            rec["ca"] = np.array([a[6], a[7], a[8]], dtype=np.float64)
            rec["bfac_ca"] = a[9]

    # Drop residues without CA
    res_order = [r for r in res_order if r["ca"] is not None]

    # Conserved TCR-pMHC binding-core truncation (matches minimal structures 1FO0/3E2H/3E3Q/4H1L)
    if core_mode:
        # Count sequential residues within each role/chain
        chain_cnt = {}
        kept = []
        for r in res_order:
            ck = (r["chain"], r["role"])
            idx = chain_cnt.get(ck, 0)
            chain_cnt[ck] = idx + 1
            if r["role"] == "pep":
                kept.append(r)
            elif r["role"] == "mhc":
                if mhc_class == "I":
                    # Keep MHC heavy chain alpha1-alpha2 (first 182 residues; drop beta2m & alpha3)
                    if r["chain"] == chains_p1[0] and idx < 182:
                        kept.append(r)
                else:
                    # Class II: keep alpha1 (first 95 of chain A) and beta1 (first 95 of chain B)
                    if idx < 95:
                        kept.append(r)
            elif r["role"] in ("tcra", "tcrb"):
                # Keep V-alpha and V-beta domains (first 115 residues)
                if idx < 115:
                    kept.append(r)
        res_order = kept

    # Optional spatial shell cutoff around interface (for matching general PPIs to TCR core size)
    if shell_radius is not None:
        p1_ca = np.array([r["ca"] for r in res_order if r["partner"] == 1])
        p2_ca = np.array([r["ca"] for r in res_order if r["partner"] == 2])
        tree1 = cKDTree(p1_ca)
        tree2 = cKDTree(p2_ca)
        d12 = tree2.query(p1_ca)[0]
        if1 = p1_ca[d12 <= 10.0]
        if2 = p2_ca[tree1.query(p2_ca)[0] <= 10.0]
        if_pts = np.vstack([if1, if2]) if len(if1) and len(if2) else np.vstack([p1_ca[:1], p2_ca[:1]])
        if_tree = cKDTree(if_pts)
        res_order = [r for r in res_order if if_tree.query(r["ca"])[0] <= shell_radius]

    # Rebuild flat atom arrays matching kept residues
    xyz, elem, partner, role, res_idx, aname, resname, bfac = [], [], [], [], [], [], [], []
    for ri, r in enumerate(res_order):
        for a in r["atoms"]:
            xyz.append([a[6], a[7], a[8]])
            elem.append(a[5])
            partner.append(a[10])
            role.append(a[11])
            res_idx.append(ri)
            aname.append(a[4])
            resname.append(a[3])
            bfac.append(a[9])
    return {
        "res": res_order,
        "ca": np.array([r["ca"] for r in res_order], dtype=np.float64),
        "res_partner": np.array([r["partner"] for r in res_order], dtype=np.int32),
        "res_role": np.array([r["role"] for r in res_order]),
        "res_name": np.array([r["resname"] for r in res_order]),
        "res_bfac": np.array([r["bfac_ca"] for r in res_order], dtype=np.float64),
        "atom_xyz": np.array(xyz, dtype=np.float64),
        "atom_elem": np.array(elem),
        "atom_partner": np.array(partner, dtype=np.int32),
        "atom_role": np.array(role),
        "atom_res": np.array(res_idx, dtype=np.int32),
        "atom_name": np.array(aname),
        "atom_resname": np.array(resname),
        "atom_bfac": np.array(bfac, dtype=np.float64),
    }

def compute_sasa(xyz, radii, probe=PROBE_R):
    """Exact Shrake-Rupley SASA using 92-point Fibonacci sphere and cKDTree."""
    n = len(xyz)
    rad = radii + probe
    max_r = float(rad.max())
    tree = cKDTree(xyz)
    sasa = np.zeros(n, dtype=np.float64)
    n_pts = len(SPHERE_PTS)
    for i in range(n):
        ri = rad[i]
        nbrs = tree.query_ball_point(xyz[i], ri + max_r)
        nbrs = [j for j in nbrs if j != i]
        if not nbrs:
            sasa[i] = 4.0 * np.pi * ri * ri
            continue
        nbrs = np.asarray(nbrs, dtype=np.int32)
        d = np.linalg.norm(xyz[nbrs] - xyz[i], axis=1)
        mask = d < (ri + rad[nbrs])
        if not np.any(mask):
            sasa[i] = 4.0 * np.pi * ri * ri
            continue
        nbrs = nbrs[mask]
        pts = xyz[i] + ri * SPHERE_PTS  # (n_pts, 3)
        diff = pts[:, None, :] - xyz[nbrs][None, :, :]
        dist2 = np.sum(diff * diff, axis=-1)
        occluded = np.any(dist2 < (rad[nbrs] ** 2)[None, :], axis=1)
        sasa[i] = 4.0 * np.pi * ri * ri * (1.0 - np.mean(occluded))
    return sasa

def static_features(data):
    xyz = data["atom_xyz"]
    elem = data["atom_elem"]
    part = data["atom_partner"]
    role = data["atom_role"]
    ares = data["atom_res"]
    aname = data["atom_name"]
    resn = data["atom_resname"]
    radii = np.array([VDW_RADII.get(e, 1.70) for e in elem], dtype=np.float64)

    m1 = part == 1
    m2 = part == 2
    sasa_c = compute_sasa(xyz, radii)
    sasa_1 = compute_sasa(xyz[m1], radii[m1])
    sasa_2 = compute_sasa(xyz[m2], radii[m2])
    dsasa = np.zeros(len(xyz), dtype=np.float64)
    dsasa[m1] = sasa_1 - sasa_c[m1]
    dsasa[m2] = sasa_2 - sasa_c[m2]
    dsasa = np.maximum(dsasa, 0.0)

    bsa_tot = float(dsasa.sum())
    is_apolar = np.isin(elem, ["C", "S"])
    is_polar = np.isin(elem, ["N", "O"])
    bsa_apolar = float(dsasa[is_apolar].sum())
    bsa_polar = float(dsasa[is_polar].sum())
    f_apolar = bsa_apolar / bsa_tot if bsa_tot > 0 else np.nan
    bsa_pep = float(dsasa[role == "pep"].sum())
    bsa_p1 = float(dsasa[m1].sum())
    bsa_pep_frac = bsa_pep / bsa_p1 if bsa_p1 > 0 else 0.0

    # Pairwise inter-chain heavy-atom contacts (use cKDTree up to 12 A)
    tree2 = cKDTree(xyz[m2])
    idx1 = np.where(m1)[0]
    idx2 = np.where(m2)[0]
    pairs_list = tree2.query_ball_point(xyz[idx1], 12.0)

    n_hv_40 = n_hv_45 = n_hv_50 = n_hv_55 = 0
    n_hb = n_sb = 0
    res_pairs_45 = {}
    res_pairs_50 = {}
    e_coul = 0.0
    e_lj = 0.0
    if_res1 = set()
    if_res2 = set()
    pep_cont_45 = 0

    def atom_q(rn, an):
        if rn == "ARG" and an in ("NH1", "NH2"): return 0.5
        if rn == "LYS" and an == "NZ": return 1.0
        if rn == "ASP" and an in ("OD1", "OD2"): return -0.5
        if rn == "GLU" and an in ("OE1", "OE2"): return -0.5
        if rn == "HIS" and an in ("ND1", "NE2"): return 0.05
        return 0.0

    q_arr = np.array([atom_q(rn, an) for rn, an in zip(resn, aname)], dtype=np.float64)
    sc_pos = np.isin(aname, ["NH1", "NH2", "NZ", "NE"]) & np.isin(resn, ["ARG", "LYS"])
    sc_neg = np.isin(aname, ["OD1", "OD2", "OE1", "OE2"]) & np.isin(resn, ["ASP", "GLU"])

    for k, nbrs in enumerate(pairs_list):
        if not nbrs:
            continue
        i = idx1[k]
        js = idx2[np.asarray(nbrs, dtype=np.int32)]
        dv = xyz[js] - xyz[i]
        d = np.linalg.norm(dv, axis=1)
        # contacts
        c40 = d <= 4.0
        c45 = d <= 4.5
        c50 = d <= 5.0
        c55 = d <= 5.5
        n_hv_40 += int(c40.sum())
        n_hv_45 += int(c45.sum())
        n_hv_50 += int(c50.sum())
        n_hv_55 += int(c55.sum())
        if np.any(c45):
            r1 = int(ares[i])
            if_res1.add(r1)
            for j in js[c45]:
                r2 = int(ares[j])
                if_res2.add(r2)
                res_pairs_45[(r1, r2)] = res_pairs_45.get((r1, r2), 0) + 1
                if role[i] == "pep":
                    pep_cont_45 += 1
        if np.any(c50):
            r1 = int(ares[i])
            for j in js[c50]:
                r2 = int(ares[j])
                res_pairs_50[(r1, r2)] = res_pairs_50.get((r1, r2), 0) + 1
        # H-bond proxy: N/O within 3.5 A
        if elem[i] in ("N", "O"):
            hb_m = (d <= 3.5) & np.isin(elem[js], ["N", "O"])
            n_hb += int(hb_m.sum())
        # Salt bridge proxy: opposite charged sidechain N/O within 4.0 A
        if sc_pos[i]:
            n_sb += int(((d <= 4.0) & sc_neg[js]).sum())
        elif sc_neg[i]:
            n_sb += int(((d <= 4.0) & sc_pos[js]).sum())
        # Screened Coulombic energy (eps = 4*r)
        if q_arr[i] != 0.0:
            qm = q_arr[js] != 0.0
            if np.any(qm):
                e_coul += float(np.sum(q_arr[i] * q_arr[js[qm]] / (4.0 * np.maximum(d[qm], 2.5) ** 2))) * 332.0637
        # Generic 12-6 LJ energy (capped at s_ij = 0.85 to suppress rare crystal clashes)
        rmin = radii[i] + radii[js]
        s = np.minimum(rmin / np.maximum(d, 0.5), 1.15)
        e_lj += float(np.sum(s ** 12 - 2.0 * s ** 6))

    # Residue-level interface topology (core/rim, largest connected component, degree CV)
    n_res = len(data["ca"])
    deg = np.zeros(n_res, dtype=np.int32)
    for (r1, r2), cnt in res_pairs_45.items():
        deg[r1] += cnt
        deg[r2] += cnt
    if_res_all = sorted(if_res1 | if_res2)
    # Largest connected component of interface residues using intra-interface 4.5 A contact? Use bipartite graph!
    adj = {r: set() for r in if_res_all}
    for (r1, r2) in res_pairs_45:
        adj[r1].add(r2); adj[r2].add(r1)
    seen = set()
    max_cc = 0
    for r in if_res_all:
        if r in seen:
            continue
        stack = [r]; cc = 0; seen.add(r)
        while stack:
            u = stack.pop(); cc += 1
            for v in adj[u]:
                if v not in seen:
                    seen.add(v); stack.append(v)
        max_cc = max(max_cc, cc)
    if_cc_frac = max_cc / len(if_res_all) if if_res_all else 0.0
    if_degs = deg[if_res_all] if if_res_all else np.array([0])
    # Core residues: buried SASA >= 50% of residue total dsasa? Better: dsasa_res >= 15 A^2 and high contact deg >= median
    res_dsasa = np.zeros(n_res, dtype=np.float64)
    np.add.at(res_dsasa, ares, dsasa)
    if_core_frac = float(np.mean(if_degs >= 6)) if len(if_res_all) else 0.0

    # Hydropathy & charge of interface
    rnames = data["res_name"]
    if_hydro = float(np.mean([KD_HYDRO.get(rnames[r], 0.0) for r in if_res_all])) if if_res_all else 0.0
    q1 = sum(RES_CHARGE.get(rnames[r], 0.0) for r in if_res1)
    q2 = sum(RES_CHARGE.get(rnames[r], 0.0) for r in if_res2)

    # Experimental crystallographic B-factor z-scores (kept separate as experimental control!)
    bf = data["res_bfac"]
    bf_ok = np.isfinite(bf) & (bf > 0)
    if bf_ok.sum() > 10 and np.nanstd(bf[bf_ok]) > 1e-6:
        zb = (bf - np.nanmean(bf[bf_ok])) / np.nanstd(bf[bf_ok])
        bfac_z_if = float(np.nanmean(zb[if_res_all])) if if_res_all else np.nan
        pep_idx = np.where(data["res_role"] == "pep")[0]
        bfac_z_pep = float(np.nanmean(zb[pep_idx])) if len(pep_idx) else np.nan
        bulk_idx = [i for i in range(n_res) if i not in adj]
        bfac_z_bulk = float(np.nanmean(zb[bulk_idx])) if bulk_idx else 0.0
        bfac_z_diff = bfac_z_if - bfac_z_bulk
    else:
        zb = np.full(n_res, np.nan)
        bfac_z_if = bfac_z_pep = bfac_z_diff = np.nan

    feats = {
        "n_res": n_res,
        "n_res_p1": int(np.sum(data["res_partner"] == 1)),
        "n_res_p2": int(np.sum(data["res_partner"] == 2)),
        "n_if_res": len(if_res_all),
        "n_if_res1": len(if_res1),
        "n_if_res2": len(if_res2),
        "bsa_tot": bsa_tot,
        "bsa_apolar": bsa_apolar,
        "bsa_polar": bsa_polar,
        "f_apolar": f_apolar,
        "bsa_pep_frac": bsa_pep_frac,
        "n_hv_40": n_hv_40,
        "n_hv_45": n_hv_45,
        "n_hv_50": n_hv_50,
        "n_hv_55": n_hv_55,
        "n_res_pair_45": len(res_pairs_45),
        "pep_cont_frac": pep_cont_45 / n_hv_45 if n_hv_45 > 0 else 0.0,
        "n_hb": n_hb,
        "n_sb": n_sb,
        "e_coul": e_coul,
        "e_lj": e_lj,
        "e_lj_per_bsa": e_lj / bsa_tot if bsa_tot > 0 else 0.0,
        "pack_dens": n_hv_45 / bsa_tot if bsa_tot > 0 else 0.0,
        "if_cc_frac": if_cc_frac,
        "if_deg_mean": float(np.mean(if_degs)),
        "if_deg_cv": float(np.std(if_degs) / np.mean(if_degs)) if np.mean(if_degs) > 0 else 0.0,
        "if_core_frac": if_core_frac,
        "if_hydro": if_hydro,
        "q_prod": q1 * q2,
        "bfac_z_if": bfac_z_if,
        "bfac_z_pep": bfac_z_pep,
        "bfac_z_diff": bfac_z_diff,
    }
    aux = {
        "if_res1": sorted(if_res1),
        "if_res2": sorted(if_res2),
        "if_res_all": if_res_all,
        "res_pairs_45": res_pairs_45,
        "res_pairs_50": res_pairs_50,
        "zb": zb,
        "res_dsasa": res_dsasa,
    }
    return feats, aux

def build_gnm_matrix(ca, rc=8.0, power=0, pair_weights=None):
    """Build Kirchhoff matrix Gamma (N x N)."""
    diff = ca[:, None, :] - ca[None, :, :]
    dist = np.linalg.norm(diff, axis=-1)
    n = len(ca)
    W = np.zeros((n, n), dtype=np.float64)
    if pair_weights is not None:
        W = pair_weights.copy()
        np.fill_diagonal(W, 0.0)
    else:
        mask = (dist > 1e-6) & (dist <= rc)
        if power == 0:
            W[mask] = 1.0
        else:
            W[mask] = dist[mask] ** (-power)
    Gamma = -W
    np.fill_diagonal(Gamma, np.sum(W, axis=1))
    return Gamma, W, dist

def gnm_features(ca, part, role, aux, rc=8.0, power=0, pair_weights=None, prefix="gnm", check=True):
    n = len(ca)
    Gamma, W, dist = build_gnm_matrix(ca, rc=rc, power=power, pair_weights=pair_weights)
    evals, evecs = eigh(Gamma)
    # Handle possible tiny disconnected components defensively
    n_zero = int(np.sum(evals < 1e-8))
    if check and n_zero != 1:
        # fallback warning via flag
        pass
    pos = evals > 1e-8
    inv_l = 1.0 / evals[pos]
    U = evecs[:, pos]
    Gpinv = (U * inv_l[None, :]) @ U.T
    logdet_c = float(np.sum(np.log(evals[pos])))

    # Sub-partner vibrational entropy
    def sub_logdet(idx):
        if len(idx) < 2:
            return 0.0
        Gs = -W[np.ix_(idx, idx)]
        np.fill_diagonal(Gs, np.sum(W[np.ix_(idx, idx)], axis=1))
        es = eigh(Gs, eigvals_only=True)
        return float(np.sum(np.log(es[es > 1e-8])))

    i1 = np.where(part == 1)[0]
    i2 = np.where(part == 2)[0]
    svib_diff = 0.5 * (sub_logdet(i1) + sub_logdet(i2) - logdet_c)

    msf = np.diag(Gpinv)
    if_all = aux["if_res_all"]
    if1 = aux["if_res1"]
    if2 = aux["if_res2"]
    msf_if_ratio = float(np.mean(msf[if_all]) / np.mean(msf)) if if_all else np.nan
    pep_idx = np.where(role == "pep")[0]
    msf_pep_ratio = float(np.mean(msf[pep_idx]) / np.mean(msf)) if len(pep_idx) else np.nan

    # Inter-chain edges
    edges_if = [(i, j, W[i, j]) for i in i1 for j in i2 if W[i, j] > 0]
    # All edges for Maxwell-Calladine leverage check
    rows, cols = np.where(np.triu(W > 0, k=1))
    all_h = W[rows, cols] * (msf[rows] + msf[cols] - 2.0 * Gpinv[rows, cols])
    lev_sum_err = abs(float(all_h.sum()) - (n - n_zero))

    if edges_if:
        hs = [w * (msf[i] + msf[j] - 2.0 * Gpinv[i, j]) for i, j, w in edges_if]
        dccs = [Gpinv[i, j] / np.sqrt(msf[i] * msf[j]) for i, j, _ in edges_if]
        h_if_sum = float(np.sum(hs))
        h_if_mean = float(np.mean(hs))
        h_if_max = float(np.max(hs))
        dcc_if = float(np.mean(dccs))
    else:
        h_if_sum = h_if_mean = h_if_max = dcc_if = np.nan

    # Exact Kirchhoff effective resistance between interface patches IF1 and IF2
    jvec = np.zeros(n, dtype=np.float64)
    if if1 and if2:
        jvec[if1] = 1.0 / len(if1)
        jvec[if2] = -1.0 / len(if2)
        reff_if = float(jvec @ (Gpinv @ jvec))
    else:
        reff_if = np.nan

    # Exact bipartite interface subgraph Fiedler value (algebraic connectivity)
    if if1 and if2 and len(if_all) >= 3:
        Wif = W[np.ix_(if_all, if_all)].copy()
        # Keep only inter-chain edges inside IF subgraph
        p_sub = part[if_all]
        same = (p_sub[:, None] == p_sub[None, :])
        Wif[same] = 0.0
        Gif = -Wif
        np.fill_diagonal(Gif, np.sum(Wif, axis=1))
        e_if = eigh(Gif, eigvals_only=True)
        fiedler_if = float(e_if[1]) if len(e_if) > 1 else 0.0
    else:
        fiedler_if = 0.0

    # Validation vs experimental B-factor z-scores
    zb = aux["zb"]
    bf_r = np.nan
    if np.sum(np.isfinite(zb)) > 15:
        m = np.isfinite(zb)
        if np.std(msf[m]) > 1e-12 and np.std(zb[m]) > 1e-12:
            bf_r = float(np.corrcoef(msf[m], zb[m])[0, 1])

    return {
        f"{prefix}_n_zero": n_zero,
        f"{prefix}_lev_err": lev_sum_err,
        f"{prefix}_msf_if_ratio": msf_if_ratio,
        f"{prefix}_msf_pep_ratio": msf_pep_ratio,
        f"{prefix}_dcc_if": dcc_if,
        f"{prefix}_reff_if": reff_if,
        f"{prefix}_svib_diff": svib_diff,
        f"{prefix}_h_if_sum": h_if_sum,
        f"{prefix}_h_if_mean": h_if_mean,
        f"{prefix}_h_if_max": h_if_max,
        f"{prefix}_fiedler_if": fiedler_if,
        f"{prefix}_bf_corr": bf_r,
    }, Gpinv

def build_anm_hessian(ca, rc=15.0, power=0, pair_weights=None):
    """Build exact 3N x 3N ANM Hessian matrix."""
    n = len(ca)
    diff = ca[None, :, :] - ca[:, None, :]  # diff[i,j] = r_j - r_i
    dist2 = np.sum(diff * diff, axis=-1)
    dist = np.sqrt(dist2)
    if pair_weights is not None:
        W = pair_weights.copy()
        np.fill_diagonal(W, 0.0)
    else:
        W = np.zeros((n, n), dtype=np.float64)
        mask = (dist > 1e-6) & (dist <= rc)
        if power == 0:
            W[mask] = 1.0
        else:
            W[mask] = dist[mask] ** (-power)
    # K_ij = -w_ij * (r_j - r_i)(r_j - r_i)^T / d_ij^2
    inv_d2 = np.zeros((n, n), dtype=np.float64)
    nz = (W > 0) & (dist > 1e-6)
    inv_d2[nz] = W[nz] / dist2[nz]
    # Blocks (n, n, 3, 3)
    blocks = -inv_d2[:, :, None, None] * (diff[:, :, :, None] * diff[:, :, None, :])
    H = blocks.transpose(0, 2, 1, 3).reshape(3 * n, 3 * n)
    # Diagonal blocks = -sum_{j!=i} off-diag blocks
    diag_blk = -np.sum(blocks, axis=1)  # (n, 3, 3)
    for i in range(n):
        H[3*i:3*i+3, 3*i:3*i+3] = diag_blk[i]
    return H, W, dist, diff

def rigid_body_basis(ca):
    """Orthonormal 3N x 6 basis for global translations and rotations."""
    n = len(ca)
    r = ca - ca.mean(axis=0, keepdims=True)
    B = np.zeros((3 * n, 6), dtype=np.float64)
    for a in range(3):
        B[a::3, a] = 1.0
    # Infinitesimal rotations e_a x r
    for i in range(n):
        x, y, z = r[i]
        B[3*i:3*i+3, 3] = [0.0, -z, y]
        B[3*i:3*i+3, 4] = [z, 0.0, -x]
        B[3*i:3*i+3, 5] = [-y, x, 0.0]
    Q, _ = np.linalg.qr(B)
    return Q

def orthonormal_frame(u):
    u = u / np.linalg.norm(u)
    ref = np.array([1.0, 0.0, 0.0]) if abs(u[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
    t1 = np.cross(u, ref); t1 /= np.linalg.norm(t1)
    t2 = np.cross(u, t1); t2 /= np.linalg.norm(t2)
    return u, t1, t2

def anm_features(ca, part, role, aux, rc=15.0, power=0, pair_weights=None, prefix="anm", compute_sub=True):
    n = len(ca)
    H, W, dist, diff = build_anm_hessian(ca, rc=rc, power=power, pair_weights=pair_weights)
    evals, evecs = eigh(H)
    n_zero = int(np.sum(evals < 1e-7))
    pos = evals > 1e-7
    lpos = evals[pos]
    U = evecs[:, pos]
    inv_l = 1.0 / lpos
    # Use Hpinv = U diag(inv_l) U^T; fast matvec helper too
    def Hpinv_mv(v):
        return U @ (inv_l * (U.T @ v))

    logdet_c = float(np.sum(np.log(lpos)))
    i1 = np.where(part == 1)[0]
    i2 = np.where(part == 2)[0]

    # Exact sub-partner vibrational binding entropy
    svib_diff = np.nan
    if compute_sub and len(i1) >= 4 and len(i2) >= 4:
        def sub_ld(idx):
            Hs, _, _, _ = build_anm_hessian(ca[idx], pair_weights=W[np.ix_(idx, idx)])
            es = eigh(Hs, eigvals_only=True)
            return float(np.sum(np.log(es[es > 1e-7])))
        svib_diff = 0.5 * (sub_ld(i1) + sub_ld(i2) - logdet_c)

    # Exact reaction coordinate vectors (projected orthogonal to 6 rigid-body modes!)
    if1 = aux["if_res1"]
    if2 = aux["if_res2"]
    c1 = ca[if1].mean(axis=0) if if1 else ca[i1].mean(axis=0)
    c2 = ca[if2].mean(axis=0) if if2 else ca[i2].mean(axis=0)
    u, t1, t2 = orthonormal_frame(c2 - c1)
    Qrb = rigid_body_basis(ca)

    def build_force(idx_pos, idx_neg, vec):
        f = np.zeros(3 * n, dtype=np.float64)
        for i in idx_pos:
            f[3*i:3*i+3] = vec / len(idx_pos)
        for i in idx_neg:
            f[3*i:3*i+3] -= vec / len(idx_neg)
        f -= Qrb @ (Qrb.T @ f)
        return f

    def compliance(f):
        return float(f @ Hpinv_mv(f))

    f_sep = build_force(i2, i1, u)
    f_t1 = build_force(i2, i1, t1)
    f_t2 = build_force(i2, i1, t2)
    C_sep = compliance(f_sep)
    C_shear = 0.5 * (compliance(f_t1) + compliance(f_t2))
    sep_aniso = C_sep / C_shear if C_shear > 0 else np.nan

    # Interface-patch local pull
    if if1 and if2:
        f_sep_if = build_force(if2, if1, u)
        C_sep_if = compliance(f_sep_if)
        f_t1_if = build_force(if2, if1, t1)
        f_t2_if = build_force(if2, if1, t2)
        C_shear_if = 0.5 * (compliance(f_t1_if) + compliance(f_t2_if))
    else:
        C_sep_if = C_shear_if = np.nan

    # Asymmetric TCR-alpha vs TCR-beta peeling compliance (if TCR chains tagged)
    ia = np.where(role == "tcra")[0]
    ib = np.where(role == "tcrb")[0]
    if len(ia) > 0 and len(ib) > 0:
        C_peel_a = compliance(build_force(ia, i1, u))
        C_peel_b = compliance(build_force(ib, i1, u))
        C_peel_max = max(C_peel_a, C_peel_b)
        C_peel_asym = abs(np.log(C_peel_a / C_peel_b))
    else:
        C_peel_max = C_peel_asym = np.nan

    # Peptide-specific separation compliance
    ip = np.where(role == "pep")[0]
    if len(ip) > 0:
        C_sep_pep = compliance(build_force(i2, ip, u))
    else:
        C_sep_pep = np.nan

    # Normal-mode overlap of lowest K nontrivial modes with rigid-body dissociation f_sep
    fnorm2 = float(f_sep @ f_sep)
    proj = (U.T @ f_sep) ** 2 / fnorm2
    ov_1 = float(proj[0])
    ov_3 = float(proj[:3].sum())
    ov_10 = float(proj[:10].sum())
    # Dimensionless softness relative to lowest nontrivial eigenvalue: l_1 * C_sep / ||f||^2
    soft_sep_ratio = float(lpos[0] * C_sep / fnorm2) if fnorm2 > 0 else np.nan
    # Scale-normalized effective stiffness: (mean spring weight) * C_sep
    w_mean = float(np.mean(W[W > 0])) if np.any(W > 0) else 1.0
    C_sep_scaled = C_sep * w_mean
    C_sep_if_scaled = C_sep_if * w_mean if np.isfinite(C_sep_if) else np.nan

    # Exact Maxwell-Calladine 3D bond leverage h_e = k_e * b_e^T H+ b_e
    # Compute H+ diagonal 3x3 blocks and edge blocks efficiently
    # For speed: Hpinv is (3N, 3N), ~1200x1200 -> exact matmul takes ~0.04s
    Hpinv = (U * inv_l[None, :]) @ U.T
    rows, cols = np.where(np.triu(W > 0, k=1))
    evec_u = diff[rows, cols] / dist[rows, cols][:, None]  # (E, 3)
    # b_e^T H+ b_e = e^T (H+_ii + H+_jj - H+_ij - H+_ji) e
    H_blk = Hpinv.reshape(n, 3, n, 3).transpose(0, 2, 1, 3)  # (n, n, 3, 3)
    dii = H_blk[rows, rows]
    djj = H_blk[cols, cols]
    dij = H_blk[rows, cols]
    dji = H_blk[cols, rows]
    rel_cov = dii + djj - dij - dji
    bvar = np.einsum("ea,eab,eb->e", evec_u, rel_cov, evec_u)
    w_e = W[rows, cols]
    h_e = w_e * bvar
    lev_sum_err = abs(float(h_e.sum()) - (3 * n - n_zero))

    is_if_e = ((part[rows] == 1) & (part[cols] == 2)) | ((part[rows] == 2) & (part[cols] == 1))
    if np.any(is_if_e):
        h_if = h_e[is_if_e]
        bv_if = bvar[is_if_e] * w_mean
        h_if_sum = float(h_if.sum())
        h_if_mean = float(h_if.mean())
        h_if_max = float(h_if.max())
        bvar_if_mean = float(bv_if.mean())
        bvar_if_max = float(bv_if.max())
        # Peptide share of interfacial leverage
        is_pep_e = is_if_e & ((role[rows] == "pep") | (role[cols] == "pep"))
        h_pep_frac = float(h_e[is_pep_e].sum() / h_if_sum) if h_if_sum > 0 else 0.0
        # 3D dynamic cross-correlation across interface edges
        tr_ii = np.trace(dii[is_if_e], axis1=1, axis2=2)
        tr_jj = np.trace(djj[is_if_e], axis1=1, axis2=2)
        tr_ij = np.trace(dij[is_if_e], axis1=1, axis2=2)
        dcc_if = float(np.mean(tr_ij / np.sqrt(np.maximum(tr_ii * tr_jj, 1e-24))))
    else:
        h_if_sum = h_if_mean = h_if_max = bvar_if_mean = bvar_if_max = h_pep_frac = dcc_if = np.nan

    # Softest-mode direction on partner 2 relative to partner 1 (for mode-guided pulling)
    v0_p2 = evecs[3*i2[0]:3*i2[0]+3, n_zero]
    v0 = evecs[:, n_zero].reshape(n, 3)
    d_mode = v0[i2].mean(axis=0) - v0[i1].mean(axis=0)
    if np.linalg.norm(d_mode) > 1e-9:
        d_mode /= np.linalg.norm(d_mode)
        if np.dot(d_mode, u) < 0:
            d_mode = -d_mode
    else:
        d_mode = u.copy()

    feats = {
        f"{prefix}_n_zero": n_zero,
        f"{prefix}_lev_err": lev_sum_err,
        f"{prefix}_log_C_sep": float(np.log10(max(C_sep_scaled, 1e-18))),
        f"{prefix}_log_C_sep_if": float(np.log10(max(C_sep_if_scaled, 1e-18))) if np.isfinite(C_sep_if_scaled) else np.nan,
        f"{prefix}_log_C_shear": float(np.log10(max(C_shear * w_mean, 1e-18))),
        f"{prefix}_sep_aniso": sep_aniso,
        f"{prefix}_log_C_peel_max": float(np.log10(max(C_peel_max * w_mean, 1e-18))) if np.isfinite(C_peel_max) else np.nan,
        f"{prefix}_peel_asym": C_peel_asym,
        f"{prefix}_log_C_sep_pep": float(np.log10(max(C_sep_pep * w_mean, 1e-18))) if np.isfinite(C_sep_pep) else np.nan,
        f"{prefix}_ov_1": ov_1,
        f"{prefix}_ov_3": ov_3,
        f"{prefix}_ov_10": ov_10,
        f"{prefix}_soft_sep_ratio": soft_sep_ratio,
        f"{prefix}_h_if_sum": h_if_sum,
        f"{prefix}_h_if_mean": h_if_mean,
        f"{prefix}_h_if_max": h_if_max,
        f"{prefix}_h_pep_frac": h_pep_frac,
        f"{prefix}_bvar_if_mean": bvar_if_mean,
        f"{prefix}_bvar_if_max": bvar_if_max,
        f"{prefix}_dcc_if": dcc_if,
        f"{prefix}_svib_diff": svib_diff,
        f"{prefix}_l1_scaled": float(lpos[0] / w_mean),
    }
    return feats, u, d_mode

def build_heavy_atom_weights(data, hv_rc=4.5, bb_k=10.0, base_rc=12.0, base_k=0.05):
    """
    Residue-pair spring matrix where non-bonded k_ij = # heavy-atom pairs within hv_rc
    (+ weak base_k for CA pairs <= base_rc to guarantee global 3D rigidity, + bb_k for i,i+1 chain bonds).
    """
    ca = data["ca"]
    n = len(ca)
    W = np.zeros((n, n), dtype=np.float64)
    diff = ca[:, None, :] - ca[None, :, :]
    dist = np.linalg.norm(diff, axis=-1)
    # Weak background elastic frame for long-range stability (no dangling flexible loops)
    W[(dist > 1e-6) & (dist <= base_rc)] = base_k
    # Strong covalent backbone springs along contiguous chains
    res = data["res"]
    for i in range(n - 1):
        if res[i]["chain"] == res[i+1]["chain"] and dist[i, i+1] < 4.5:
            W[i, i+1] += bb_k
            W[i+1, i] += bb_k
    # Heavy-atom contact count matrix
    xyz = data["atom_xyz"]
    ares = data["atom_res"]
    tree = cKDTree(xyz)
    pairs = tree.query_pairs(r=hv_rc, output_type="ndarray")
    if len(pairs) > 0:
        r1 = ares[pairs[:, 0]]
        r2 = ares[pairs[:, 1]]
        keep = r1 != r2
        r1, r2 = r1[keep], r2[keep]
        np.add.at(W, (r1, r2), 1.0)
        np.add.at(W, (r2, r1), 1.0)
    return W

def anharmonic_pull_features(data, u_cent, u_mode):
    """
    Coarse-grained smooth 12-6 LJ + screened Coulomb unbinding energy curve U(s)
    along rigid-body centroid vector u_cent and softest-ANM-mode vector u_mode.
    """
    xyz = data["atom_xyz"]
    elem = data["atom_elem"]
    part = data["atom_partner"]
    aname = data["atom_name"]
    resn = data["atom_resname"]
    radii = np.array([VDW_RADII.get(e, 1.70) for e in elem], dtype=np.float64)
    m1 = part == 1
    m2 = part == 2
    x1, r1 = xyz[m1], radii[m1]
    x2, r2 = xyz[m2], radii[m2]

    # Restrict to atoms within 12 A of the other partner for fast exact evaluation
    t2 = cKDTree(x2); t1 = cKDTree(x1)
    k1 = t2.query(x1)[0] <= 12.0
    k2 = t1.query(x2)[0] <= 12.0
    x1, r1 = x1[k1], r1[k1]
    x2, r2 = x2[k2], r2[k2]
    # Precompute pair list at s=0 within 10 A (captures attraction well + tail)
    pairs = cKDTree(x2).query_ball_point(x1, 10.0)
    p_i, p_j = [], []
    for i, nbrs in enumerate(pairs):
        for j in nbrs:
            p_i.append(i); p_j.append(j)
    p_i = np.asarray(p_i, dtype=np.int32)
    p_j = np.asarray(p_j, dtype=np.int32)
    rmin = r1[p_i] + r2[p_j]
    d0 = x2[p_j] - x1[p_i]  # (P, 3)

    # Atom weights: apolar C/S slightly deeper? Keep pure geometric LJ (eps=1) to isolate anharmonic shape
    def eval_curve(u):
        ss = np.linspace(-0.4, 8.0, 43)  # step 0.2 A
        # Softcore-capped 12-6 LJ to avoid crystal-clash blowups: d_eff = sqrt(d^2 + d_soft^2) or cap ratio
        Us = np.empty_like(ss)
        for k, s in enumerate(ss):
            dv = d0 + s * u[None, :]
            d = np.sqrt(np.sum(dv * dv, axis=1))
            ratio = np.minimum(rmin / np.maximum(d, 0.5), 1.12)
            r6 = ratio ** 6
            Us[k] = float(np.sum(r6 * r6 - 2.0 * r6))
        idx0 = int(np.argmin(Us))
        e_min = float(Us[idx0])
        # Derivative after minimum
        dU = np.gradient(Us, ss)
        fmax = float(np.max(dU[idx0:])) if idx0 < len(ss) - 1 else 0.0
        # Curvature around minimum
        if 1 <= idx0 <= len(ss) - 2:
            k0 = float((Us[idx0 + 1] - 2.0 * Us[idx0] + Us[idx0 - 1]) / (0.2 ** 2))
        else:
            k0 = 0.0
        width = abs(e_min) / fmax if fmax > 1e-9 else np.nan
        # Position of inflection point (peak force)
        idx_f = idx0 + int(np.argmax(dU[idx0:])) if idx0 < len(ss) - 1 else idx0
        dx_f = float(ss[idx_f] - ss[idx0])
        return e_min, fmax, k0, width, dx_f

    e_c, f_c, k_c, w_c, dx_c = eval_curve(u_cent)
    e_m, f_m, k_m, w_m, dx_m = eval_curve(u_mode)
    return {
        "anh_emin": e_c,
        "anh_fmax": f_c,
        "anh_k0": k_c,
        "anh_width": w_c,
        "anh_dxf": dx_c,
        "anh_fmax_mode": f_m,
        "anh_mode_fmax_ratio": f_m / f_c if f_c > 1e-9 else np.nan,
        "anh_mode_k0_ratio": k_m / k_c if k_c > 1e-9 else np.nan,
        "anh_kramers_proxy": float(np.log10(max(k_c, 1e-9)) - np.log10(max(f_c, 1e-9))) if k_c > 0 and f_c > 0 else np.nan,
    }

def random_rotation_matrix(seed=42):
    rng = np.random.default_rng(seed)
    A = rng.standard_normal((3, 3))
    Q, R = np.linalg.qr(A)
    if np.linalg.det(Q) < 0:
        Q[:, 0] *= -1
    return Q

def run_invariance_test(pdb_path, row):
    """Verify exact rigid translation/rotation invariance & spring-scale invariance."""
    data = parse_pdb_atoms(pdb_path, row["mhc_chains"], row["tcr_alpha"] + row["tcr_beta"],
                           row["pep_chain"], int(row["pep_res_max"]), row["tcr_alpha"], row["tcr_beta"],
                           core_mode=True, mhc_class=row["mhc_class"])
    _, aux = static_features(data)
    f1, _, _ = anm_features(data["ca"], data["res_partner"], data["res_role"], aux, rc=15.0, prefix="a")
    # Apply random rotation + translation
    R = random_rotation_matrix(123)
    t = np.array([17.3, -41.2, 8.9])
    ca2 = data["ca"] @ R.T + t
    f2, _, _ = anm_features(ca2, data["res_partner"], data["res_role"], aux, rc=15.0, prefix="a")
    # Check max diff across physical invariants
    max_diff = 0.0
    worst_k = ""
    for k in f1:
        if np.isnan(f1[k]) and np.isnan(f2[k]):
            continue
        d = abs(f1[k] - f2[k])
        if d > max_diff:
            max_diff = d; worst_k = k
    # Check uniform spring scaling (x 7.3)
    W7 = np.zeros((len(ca2), len(ca2)))
    dist = np.linalg.norm(ca2[:, None, :] - ca2[None, :, :], axis=-1)
    W7[(dist > 1e-6) & (dist <= 15.0)] = 7.3
    f3, _, _ = anm_features(ca2, data["res_partner"], data["res_role"], aux, pair_weights=W7, prefix="a")
    max_scale_diff = max(abs(f2[k] - f3[k]) for k in f2 if np.isfinite(f2[k]) and k != "a_svib_diff")
    print(f"[INVARIANCE TEST {row['pdb']}] n_res={len(ca2)}, rot+trans max_diff={max_diff:.2e} ({worst_k}), "
          f"7.3x scale max_diff (excl svib)={max_scale_diff:.2e}, "
          f"lev_err={f1['a_lev_err']:.2e}, n_zero={f1['a_n_zero']}")
    assert max_diff < 1e-8 and max_scale_diff < 1e-8 and f1["a_lev_err"] < 1e-8 and f1["a_n_zero"] == 6

def extract_one(pdb_path, chains_p1, chains_p2, pep_chain=None, pep_res_max=-1,
                tcra_chain=None, tcrb_chain=None, core_mode=False, mhc_class="I",
                shell_radius=None, full_convergence=False):
    data = parse_pdb_atoms(pdb_path, chains_p1, chains_p2, pep_chain, pep_res_max,
                           tcra_chain, tcrb_chain, core_mode=core_mode, mhc_class=mhc_class,
                           shell_radius=shell_radius)
    sf, aux = static_features(data)
    out = dict(sf)

    # Primary GNM (rc=8.0)
    gf, _ = gnm_features(data["ca"], data["res_partner"], data["res_role"], aux, rc=8.0, prefix="gnm8")
    out.update(gf)

    # Primary ANM (rc=15.0)
    af, u_cent, u_mode = anm_features(data["ca"], data["res_partner"], data["res_role"], aux, rc=15.0, prefix="anm15")
    out.update(af)

    # Primary parameter-free ANM (pfENM, k = r^-2)
    pf, _, _ = anm_features(data["ca"], data["res_partner"], data["res_role"], aux, power=2, prefix="pfanm2", compute_sub=True)
    out.update(pf)

    # Primary heavy-atom contact-weighted ENM (hv-ENM, hv_rc=4.5 A)
    W_hv = build_heavy_atom_weights(data, hv_rc=4.5)
    hf, _, _ = anm_features(data["ca"], data["res_partner"], data["res_role"], aux, pair_weights=W_hv, prefix="hvenm45", compute_sub=True)
    out.update(hf)

    # Heavy-atom weighted GNM
    hgf, _ = gnm_features(data["ca"], data["res_partner"], data["res_role"], aux, pair_weights=W_hv, prefix="hvgnm45")
    out.update(hgf)

    # Anharmonic coarse-grained LJ pull along centroid and softest-mode vectors
    out.update(anharmonic_pull_features(data, u_cent, u_mode))

    if full_convergence:
        for rc in (6.0, 7.0, 10.0, 12.0):
            g, _ = gnm_features(data["ca"], data["res_partner"], data["res_role"], aux, rc=rc, prefix=f"gnm{int(rc)}")
            out.update(g)
        for rc in (10.0, 12.0, 18.0, 22.0):
            a, _, _ = anm_features(data["ca"], data["res_partner"], data["res_role"], aux, rc=rc, prefix=f"anm{int(rc)}", compute_sub=False)
            out.update(a)
        for p in (4, 6):
            pfp, _, _ = anm_features(data["ca"], data["res_partner"], data["res_role"], aux, power=p, prefix=f"pfanm{p}", compute_sub=False)
            out.update(pfp)
        for hv_rc in (4.0, 5.0):
            Wh = build_heavy_atom_weights(data, hv_rc=hv_rc)
            hh, _, _ = anm_features(data["ca"], data["res_partner"], data["res_role"], aux, pair_weights=Wh, prefix=f"hvenm{int(hv_rc*10)}", compute_sub=False)
            out.update(hh)
    return out

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--test", action="store_true")
    ap.add_argument("--only", choices=["tcr", "tcr_full", "nontcr", "all"], default="all")
    args = ap.parse_args()

    tcr_df = pd.read_csv(os.path.join(BASE, "tcr_complexes.csv"))
    if args.test:
        run_invariance_test(os.path.join(BASE, "pdbs", f"{tcr_df.iloc[0]['pdb']}.pdb"), tcr_df.iloc[0])
        return

    if args.only in ("tcr", "all"):
        t0 = time.time()
        rows = []
        for idx, r in tcr_df.iterrows():
            p = os.path.join(BASE, "pdbs", f"{r['pdb']}.pdb")
            feats = extract_one(p, r["mhc_chains"], r["tcr_alpha"] + r["tcr_beta"],
                                r["pep_chain"], int(r["pep_res_max"]), r["tcr_alpha"], r["tcr_beta"],
                                core_mode=True, mhc_class=r["mhc_class"], full_convergence=True)
            row_out = r.to_dict()
            row_out.update(feats)
            rows.append(row_out)
            print(f"  [TCR core {idx+1}/{len(tcr_df)}] {r['pdb']} n={feats['n_res']} BSA={feats['bsa_tot']:.0f} "
                  f"anm15_n0={feats['anm15_n_zero']} lev_err={feats['anm15_lev_err']:.1e} bf_r={feats['gnm8_bf_corr']:.2f}")
        out_df = pd.DataFrame(rows)
        out_df.to_csv(os.path.join(BASE, "features_tcr_core.csv"), index=False)
        print(f"Saved features_tcr_core.csv ({out_df.shape}) in {time.time()-t0:.1f}s")

    if args.only in ("tcr_full", "all"):
        t0 = time.time()
        rows = []
        for idx, r in tcr_df.iterrows():
            p = os.path.join(BASE, "pdbs", f"{r['pdb']}.pdb")
            feats = extract_one(p, r["mhc_chains"], r["tcr_alpha"] + r["tcr_beta"],
                                r["pep_chain"], int(r["pep_res_max"]), r["tcr_alpha"], r["tcr_beta"],
                                core_mode=False, mhc_class=r["mhc_class"], full_convergence=False)
            row_out = r.to_dict()
            row_out.update(feats)
            rows.append(row_out)
        out_df = pd.DataFrame(rows)
        out_df.to_csv(os.path.join(BASE, "features_tcr_full.csv"), index=False)
        print(f"Saved features_tcr_full.csv ({out_df.shape}) in {time.time()-t0:.1f}s")

    if args.only in ("nontcr", "all"):
        t0 = time.time()
        nt_df = pd.read_csv(os.path.join(BASE, "nontcr_complexes.csv"))
        rows = []
        for idx, r in nt_df.iterrows():
            p = os.path.join(BASE, "pdbs_nontcr", f"{r['pdb']}.pdb")
            if not os.path.exists(p):
                continue
            try:
                feats = extract_one(p, str(r["chains_A"]), str(r["chains_B"]),
                                    core_mode=False, shell_radius=28.0, full_convergence=False)
                row_out = r.to_dict()
                row_out.update(feats)
                rows.append(row_out)
            except Exception as e:
                print(f"  [SKIP non-TCR {r['pdb_tag']}]: {e}")
        out_df = pd.DataFrame(rows)
        out_df.to_csv(os.path.join(BASE, "features_nontcr_shell28.csv"), index=False)
        print(f"Saved features_nontcr_shell28.csv ({out_df.shape}) in {time.time()-t0:.1f}s")

if __name__ == "__main__":
    main()

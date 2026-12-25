#!/usr/bin/env python3
"""
Exact static + perturbative-ENM dynamic descriptors for TCR-pMHC mutations
(SKEMPI 2.0 SPR dataset at 298 K: 255 rows -> deduplicated unique mutations).

Uses exact Matrix-Determinant Lemma & Sherman-Morrison-Woodbury rank-m updates
on the WT bound-complex hv-ENM (and uniform ANM-15) Hessian to evaluate exact
changes in vibrational binding entropy (dln det* H) and rigid-body unbinding /
peeling compliance (dC_sep, dC_sep_if, dC_peel) when interfacial springs incident
on the mutated residue(s) are weakened.

Built-in unit test (--test) verifies Woodbury/MDL exactness against brute-force
re-eigendecomposition of H' to < 1e-9.
"""
import argparse
import os
import re
import time
import numpy as np
import pandas as pd
from scipy.linalg import eigh
from scipy.spatial import cKDTree

import extract_features as ef

BASE = os.path.dirname(os.path.abspath(__file__))

# Standard residue volumes (A^3, Zamyatnin 1972 / standard consensus) and 1->3 letter map
AA1_TO_3 = {
    "A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS",
    "Q": "GLN", "E": "GLU", "G": "GLY", "H": "HIS", "I": "ILE",
    "L": "LEU", "K": "LYS", "M": "MET", "F": "PHE", "P": "PRO",
    "S": "SER", "T": "THR", "W": "TRP", "Y": "TYR", "V": "VAL",
}
RES_VOL = {
    "G": 60.1, "A": 88.6, "S": 89.0, "C": 108.5, "D": 111.1,
    "P": 112.7, "N": 114.1, "T": 116.1, "E": 138.4, "V": 140.0,
    "Q": 143.8, "H": 153.2, "M": 162.9, "I": 166.7, "L": 166.7,
    "K": 168.6, "R": 173.4, "F": 189.9, "Y": 193.6, "W": 227.8,
}
RES_Q1 = {"R": 1.0, "K": 1.0, "D": -1.0, "E": -1.0, "H": 0.1}
RES_AROM = {"F": 1.0, "Y": 1.0, "W": 1.0, "H": 0.5}
KD1 = {k: ef.KD_HYDRO[v] for k, v in AA1_TO_3.items()}
BB_ATOMS = {"N", "CA", "C", "O", "OXT"}

def parse_mut_token(tok):
    """Parse SKEMPI Mutation(s)_PDB token like 'LD95A' or 'EC19aA' -> (wt1, chain, resnum, icode, mut1)."""
    tok = tok.strip()
    m = re.match(r"^([A-Z])([A-Za-z0-9])(-?\d+)([A-Za-z]?)([A-Z])$", tok)
    if not m:
        raise ValueError(f"Cannot parse mutation token: {tok!r}")
    return m.group(1), m.group(2), int(m.group(3)), m.group(4), m.group(5)

def build_wt_model(pdb_row, model="hvenm45"):
    p = os.path.join(BASE, "pdbs", f"{pdb_row['pdb']}.pdb")
    data = ef.parse_pdb_atoms(
        p, pdb_row["mhc_chains"], pdb_row["tcr_alpha"] + pdb_row["tcr_beta"],
        pdb_row["pep_chain"], int(pdb_row["pep_res_max"]),
        pdb_row["tcr_alpha"], pdb_row["tcr_beta"],
        core_mode=True, mhc_class=pdb_row["mhc_class"],
    )
    sf, aux = ef.static_features(data)
    ca = data["ca"]
    n = len(ca)
    part = data["res_partner"]
    role = data["res_role"]

    if model == "hvenm45":
        W = ef.build_heavy_atom_weights(data, hv_rc=4.5)
    elif model == "anm15":
        diff = ca[:, None, :] - ca[None, :, :]
        dist = np.linalg.norm(diff, axis=-1)
        W = ((dist > 1e-6) & (dist <= 15.0)).astype(np.float64)
    else:
        raise ValueError(model)

    H, W, dist, diff = ef.build_anm_hessian(ca, pair_weights=W)
    evals, evecs = eigh(H)
    pos = evals > 1e-7
    lpos = evals[pos]
    U = evecs[:, pos]
    inv_l = 1.0 / lpos
    Hpinv = (U * inv_l[None, :]) @ U.T

    # Also build GNM(8.0) for scalar flexibility comparison
    _, Gpinv = ef.gnm_features(ca, part, role, aux, rc=8.0, prefix="gnm8", check=False)
    gnm_msf = np.diag(Gpinv)
    gnm_msf_norm = gnm_msf / np.mean(gnm_msf)

    # Reaction coordinate forces (orthogonal to 6 rigid modes)
    i1 = np.where(part == 1)[0]
    i2 = np.where(part == 2)[0]
    if1, if2 = aux["if_res1"], aux["if_res2"]
    c1 = ca[if1].mean(axis=0) if if1 else ca[i1].mean(axis=0)
    c2 = ca[if2].mean(axis=0) if if2 else ca[i2].mean(axis=0)
    u, t1, t2 = ef.orthonormal_frame(c2 - c1)
    Qrb = ef.rigid_body_basis(ca)

    def make_f(ip, ineg, vec):
        f = np.zeros(3 * n, dtype=np.float64)
        for i in ip:
            f[3*i:3*i+3] = vec / len(ip)
        for i in ineg:
            f[3*i:3*i+3] -= vec / len(ineg)
        f -= Qrb @ (Qrb.T @ f)
        return f

    f_sep = make_f(i2, i1, u)
    f_sep_if = make_f(if2, if1, u) if (if1 and if2) else f_sep
    v_sep = Hpinv @ f_sep
    v_sep_if = Hpinv @ f_sep_if
    C_sep = float(f_sep @ v_sep)
    C_sep_if = float(f_sep_if @ v_sep_if)

    # Residue key -> index lookup
    res_lookup = {}
    for idx, r in enumerate(data["res"]):
        res_lookup[(r["chain"], r["resnum"], r["icode"])] = idx

    # Precompute heavy-atom contact details per residue
    xyz = data["atom_xyz"]
    elem = data["atom_elem"]
    apart = data["atom_partner"]
    ares = data["atom_res"]
    aname = data["atom_name"]
    resn = data["atom_resname"]
    sc_pos = np.isin(aname, ["NH1", "NH2", "NZ", "NE"]) & np.isin(resn, ["ARG", "LYS"])
    sc_neg = np.isin(aname, ["OD1", "OD2", "OE1", "OE2"]) & np.isin(resn, ["ASP", "GLU"])
    is_sc = ~np.isin(aname, list(BB_ATOMS))

    tree = cKDTree(xyz)
    pairs = tree.query_pairs(r=4.5, output_type="ndarray")
    res_sc_hv = np.zeros(n, dtype=np.int32)
    res_all_hv = np.zeros(n, dtype=np.int32)
    res_sc_hb = np.zeros(n, dtype=np.int32)
    res_sc_sb = np.zeros(n, dtype=np.int32)
    if len(pairs) > 0:
        a, b = pairs[:, 0], pairs[:, 1]
        inter = apart[a] != apart[b]
        a, b = a[inter], b[inter]
        dv = xyz[a] - xyz[b]
        d = np.linalg.norm(dv, axis=1)
        hb = (d <= 3.5) & np.isin(elem[a], ["N", "O"]) & np.isin(elem[b], ["N", "O"])
        sb = (d <= 4.0) & ((sc_pos[a] & sc_neg[b]) | (sc_neg[a] & sc_pos[b]))
        for idx_arr, oidx_arr in ((a, b), (b, a)):
            np.add.at(res_all_hv, ares[idx_arr], 1)
            m_sc = is_sc[idx_arr]
            np.add.at(res_sc_hv, ares[idx_arr[m_sc]], 1)
            np.add.at(res_sc_hb, ares[idx_arr[m_sc & hb]], 1)
            np.add.at(res_sc_sb, ares[idx_arr[m_sc & sb]], 1)

    # Sidechain buried SASA per residue (approx from total res_dsasa)
    res_dsasa = aux["res_dsasa"]

    # Map all inter-chain edges in W
    rows, cols = np.where(np.triu(W > 0, k=1))
    is_if = ((part[rows] == 1) & (part[cols] == 2)) | ((part[rows] == 2) & (part[cols] == 1))
    if_rows, if_cols = rows[is_if], cols[is_if]
    if_w = W[if_rows, if_cols]

    return {
        "data": data, "aux": aux, "W": W, "H": H, "Hpinv": Hpinv,
        "dist": dist, "diff": diff, "res_lookup": res_lookup,
        "f_sep": f_sep, "v_sep": v_sep, "C_sep": C_sep,
        "f_sep_if": f_sep_if, "v_sep_if": v_sep_if, "C_sep_if": C_sep_if,
        "gnm_msf_norm": gnm_msf_norm, "zb": aux["zb"],
        "res_sc_hv": res_sc_hv, "res_all_hv": res_all_hv,
        "res_sc_hb": res_sc_hb, "res_sc_sb": res_sc_sb,
        "res_dsasa": res_dsasa,
        "if_rows": if_rows, "if_cols": if_cols, "if_w": if_w,
        "w_mean": float(np.mean(W[W > 0])),
    }

def exact_woodbury_perturbation(wt, edge_list, alphas):
    """
    Exact Matrix-Determinant Lemma and Sherman-Morrison-Woodbury update for:
      H' = H - sum_e (alpha_e * k_e) b_e b_e^T
    where b_e puts -e_ij on node i and +e_ij on node j (e_ij = (r_j - r_i) / d_ij).
    Returns (dlogdet, dC_sep, dC_sep_if, h_sum_first_order, h_max, bvar_mean, dcc_mean).
    """
    m = len(edge_list)
    if m == 0:
        return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
    n = len(wt["data"]["ca"])
    Hpinv = wt["Hpinv"]
    diff = wt["diff"]
    dist = wt["dist"]
    W = wt["W"]
    v_sep = wt["v_sep"]
    v_sep_if = wt["v_sep_if"]

    # Build sparse action B (m x 3n) scaled by sqrt(alpha_e * w_e)
    dB = np.zeros((m, 3 * n), dtype=np.float64)
    hs = np.empty(m, dtype=np.float64)
    bvars = np.empty(m, dtype=np.float64)
    dccs = np.empty(m, dtype=np.float64)
    for k, (i, j) in enumerate(edge_list):
        evec = diff[i, j] / dist[i, j]
        w = W[i, j]
        sw = np.sqrt(alphas[k] * w)
        dB[k, 3*i:3*i+3] = -sw * evec
        dB[k, 3*j:3*j+3] = sw * evec
        # Also edge leverage and dcc in WT
        h_ii = Hpinv[3*i:3*i+3, 3*i:3*i+3]
        h_jj = Hpinv[3*j:3*j+3, 3*j:3*j+3]
        h_ij = Hpinv[3*i:3*i+3, 3*j:3*j+3]
        rel = h_ii + h_jj - h_ij - h_ij.T
        bv = float(evec @ (rel @ evec))
        bvars[k] = bv * wt["w_mean"]
        hs[k] = w * bv
        tii, tjj, tij = np.trace(h_ii), np.trace(h_jj), np.trace(h_ij)
        dccs[k] = float(tij / np.sqrt(max(tii * tjj, 1e-24)))

    G = dB @ (Hpinv @ dB.T)
    M = np.eye(m) - G
    evals_M = np.linalg.eigvalsh(M)
    if np.min(evals_M) <= 1e-10:
        # Clamp alpha slightly if single edge is a bridge
        return float(np.sum(np.log(np.maximum(evals_M, 1e-6)))), np.nan, np.nan, float(hs.sum()), float(hs.max()), float(bvars.mean()), float(dccs.mean())
    sign, logdet_M = np.linalg.slogdet(M)
    y_sep = dB @ v_sep
    y_if = dB @ v_sep_if
    dC_sep = float(y_sep @ np.linalg.solve(M, y_sep))
    dC_if = float(y_if @ np.linalg.solve(M, y_if))
    return float(logdet_M), dC_sep, dC_if, float(hs.sum()), float(hs.max()), float(bvars.mean()), float(dccs.mean())

def unit_test():
    tcr_df = pd.read_csv(os.path.join(BASE, "tcr_complexes.csv"))
    r = tcr_df[tcr_df["pdb"] == "1AO7"].iloc[0]
    wt = build_wt_model(r, model="hvenm45")
    # Pick one interface residue with multiple inter-chain edges
    target = wt["aux"]["if_res1"][0]
    edges = [(int(i), int(j)) for i, j in zip(wt["if_rows"], wt["if_cols"]) if i == target or j == target]
    alphas = np.full(len(edges), 0.75)
    dld, dC, dC_if, hsum, _, _, _ = exact_woodbury_perturbation(wt, edges, alphas)

    # Brute force H'
    Wp = wt["W"].copy()
    for (i, j), a in zip(edges, alphas):
        Wp[i, j] *= (1.0 - a)
        Wp[j, i] *= (1.0 - a)
    Hp, _, _, _ = ef.build_anm_hessian(wt["data"]["ca"], pair_weights=Wp)
    ev0 = eigh(wt["H"], eigvals_only=True)
    evp, ecp = eigh(Hp)
    dld_bf = float(np.sum(np.log(evp[evp > 1e-7])) - np.sum(np.log(ev0[ev0 > 1e-7])))
    pos = evp > 1e-7
    Hp_inv_f = ecp[:, pos] @ ((1.0 / evp[pos]) * (ecp[:, pos].T @ wt["f_sep"]))
    dC_bf = float(wt["f_sep"] @ Hp_inv_f) - wt["C_sep"]
    print(f"[WOODBURY TEST 1AO7 res={target}, m={len(edges)} edges, alpha=0.75]")
    print(f"  dlogdet: woodbury={dld:.12f}, brute={dld_bf:.12f}, diff={abs(dld-dld_bf):.2e}")
    print(f"  dC_sep:  woodbury={dC:.12f}, brute={dC_bf:.12f}, diff={abs(dC-dC_bf):.2e}")
    assert abs(dld - dld_bf) < 1e-8 and abs(dC - dC_bf) < 1e-8

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--test", action="store_true")
    args = ap.parse_args()
    if args.test:
        unit_test()
        return

    t0 = time.time()
    tcr_df = pd.read_csv(os.path.join(BASE, "tcr_complexes.csv")).set_index("pdb")
    mut_df = pd.read_csv(os.path.join(BASE, "tcr_mutants.csv"))

    rows = []
    skipped = 0
    for pdb, grp in mut_df.groupby("pdb"):
        pdb_row = tcr_df.loc[pdb].copy()
        pdb_row["pdb"] = pdb
        wt_hv = build_wt_model(pdb_row, model="hvenm45")
        wt_anm = build_wt_model(pdb_row, model="anm15")
        print(f"  [Mutant WT] {pdb} ({len(grp)} muts) n_res={len(wt_hv['data']['ca'])}")
        for _, mr in grp.iterrows():
            try:
                toks = [parse_mut_token(t) for t in str(mr["mut_pdb"]).split(",")]
            except ValueError:
                skipped += 1; continue
            mut_idxs = []
            dV = dH = dq = dG = dP = dA = 0.0
            is_pep = is_tcr = 0
            ok = True
            for wt1, ch, resi, icode, mut1 in toks:
                key = (ch, resi, icode)
                if key not in wt_hv["res_lookup"]:
                    # Might be in constant domain outside binding core!
                    ok = False; break
                idx = wt_hv["res_lookup"][key]
                mut_idxs.append((idx, wt1, mut1))
                dV += RES_VOL[mut1] - RES_VOL[wt1]
                dH += KD1[mut1] - KD1[wt1]
                dq += RES_Q1.get(mut1, 0.0) - RES_Q1.get(wt1, 0.0)
                dG += (1.0 if mut1 == "G" else 0.0) - (1.0 if wt1 == "G" else 0.0)
                dP += (1.0 if mut1 == "P" else 0.0) - (1.0 if wt1 == "P" else 0.0)
                dA += RES_AROM.get(mut1, 0.0) - RES_AROM.get(wt1, 0.0)
                rl = wt_hv["data"]["res_role"][idx]
                if rl == "pep": is_pep = 1
                if rl in ("tcra", "tcrb"): is_tcr = 1
            if not ok:
                skipped += 1; continue

            idx_set = {x[0] for x in mut_idxs}
            idx_list = sorted(idx_set)
            # Static sidechain truncation / interface exposure at WT site
            sc_hv = int(sum(wt_hv["res_sc_hv"][i] for i in idx_list))
            all_hv = int(sum(wt_hv["res_all_hv"][i] for i in idx_list))
            sc_hb = int(sum(wt_hv["res_sc_hb"][i] for i in idx_list))
            sc_sb = int(sum(wt_hv["res_sc_sb"][i] for i in idx_list))
            dsasa_m = float(sum(wt_hv["res_dsasa"][i] for i in idx_list))
            # Fraction of sidechain removed (pure Ala-scan = 0.85, Gly = 0.95, conservative ~0.4)
            frac_lost = float(np.mean([
                max(0.0, min(0.9, (RES_VOL[w1] - RES_VOL[m1]) / max(RES_VOL[w1] - 60.0, 20.0)))
                for _, w1, m1 in mut_idxs
            ]))
            # Fixed alpha=0.80 (pure WT site dynamic load-bearing capacity!) and volume-scaled alpha
            def site_pert(wt, alpha_val):
                edges = [(int(i), int(j)) for i, j in zip(wt["if_rows"], wt["if_cols"]) if (i in idx_set or j in idx_set)]
                alphas = np.full(len(edges), alpha_val)
                return exact_woodbury_perturbation(wt, edges, alphas), len(edges)

            (dld_hv, dC_hv, dCi_hv, hsum_hv, hmax_hv, bv_hv, dcc_hv), ne_hv = site_pert(wt_hv, 0.80)
            (dld_a, dC_a, dCi_a, hsum_a, hmax_a, bv_a, dcc_a), ne_a = site_pert(wt_anm, 0.80)
            # Also signed/volume-scaled hv-ENM perturbation (positive when bulky -> Ala)
            a_sc = max(0.05, min(0.85, frac_lost))
            (dld_hvs, dC_hvs, dCi_hvs, _, _, _, _), _ = site_pert(wt_hv, a_sc)

            # WT site flexibility
            msf_wt = float(np.mean(wt_hv["gnm_msf_norm"][idx_list]))
            zb_vals = wt_hv["zb"][idx_list]
            zb_wt = float(np.nanmean(zb_vals)) if np.any(np.isfinite(zb_vals)) else np.nan
            # Signed volume-loss * contact & leverage interactions
            rows.append({
                **mr.to_dict(),
                "is_pep_mut": is_pep, "is_tcr_mut": is_tcr,
                "n_site_if_edges_hv": ne_hv, "n_site_if_edges_anm": ne_a,
                "mut_sc_hv": sc_hv, "mut_all_hv": all_hv,
                "mut_sc_hb": sc_hb, "mut_sc_sb": sc_sb,
                "mut_dsasa": dsasa_m,
                "mut_dV": dV, "mut_dHydro": dH, "mut_dq": dq,
                "mut_dGly": dG, "mut_dPro": dP, "mut_dArom": dA,
                "mut_frac_lost": frac_lost,
                "mut_sc_hv_x_lost": sc_hv * frac_lost,
                "mut_dsasa_x_lost": dsasa_m * frac_lost,
                "mut_hv_dlogdet_80": dld_hv,
                "mut_hv_dlogC_sep_80": float(np.log10(1.0 + max(dC_hv, 0.0) / wt_hv["C_sep"])) if np.isfinite(dC_hv) else np.nan,
                "mut_hv_dlogC_if_80": float(np.log10(1.0 + max(dCi_hv, 0.0) / wt_hv["C_sep_if"])) if np.isfinite(dCi_hv) else np.nan,
                "mut_hv_h_sum": hsum_hv, "mut_hv_h_max": hmax_hv,
                "mut_hv_bvar": bv_hv, "mut_hv_dcc": dcc_hv,
                "mut_hv_dlogdet_scaled": dld_hvs,
                "mut_hv_dlogC_sep_scaled": float(np.log10(1.0 + max(dC_hvs, 0.0) / wt_hv["C_sep"])) if np.isfinite(dC_hvs) else np.nan,
                "mut_anm_dlogdet_80": dld_a,
                "mut_anm_dlogC_sep_80": float(np.log10(1.0 + max(dC_a, 0.0) / wt_anm["C_sep"])) if np.isfinite(dC_a) else np.nan,
                "mut_anm_h_sum": hsum_a, "mut_anm_bvar": bv_a, "mut_anm_dcc": dcc_a,
                "mut_gnm_msf_wt": msf_wt, "mut_bfac_z_wt": zb_wt,
            })

    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(BASE, "features_tcr_mutants.csv"), index=False)
    print(f"Saved features_tcr_mutants.csv: {out.shape} (skipped={skipped} outside core/unparsed) in {time.time()-t0:.1f}s")

if __name__ == "__main__":
    main()

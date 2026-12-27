#!/usr/bin/env python3
"""
Coupled multi-species 3D periodic grain-boundary co-segregation solver (PC-003429).

Reads:  gb_site_graphs.json (in the same directory as this script)
Solves: Two-sublattice 3D grand-canonical lattice gas with hard-core steric/Switendick
        exclusion + finite short-range pair interactions across all 6 CSL alpha-Fe GBs
        and 6 solutes X in {B, C, N, O, P, S} co-segregating with H.

Key features:
  1. Exact detailed-balance Numba GCMC (80% single-site flip + 20% uniform-pair hop,
     active-site restriction for frozen-X protocol).
  2. Exact brute-force partition function validation on 16-site nontrivial fluctuating
     subgraphs for BOTH simultaneous annealed and quenched-X/annealed-H protocols.
  3. Analytical Bethe-Peierls-Quasichemical (BPQ) cavity solver on the 3D GB graph
     (exact McLean, competitive Langmuir-McLean, and Fowler-Guggenheim limits).
  4. Both additive and plane-resolved weakest-link Rice-Wang W_sep, exact 3-channel
     decomposition (intrinsic X cohesion + steric H-exclusion + pair chemistry),
     cleavage-plane shunting |z_cleave|, and independent DDEC6 ANSBO cross-check.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
    python3 coseg_solver.py --mode [validate|full|audit]
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import math
import os
import time
import numpy as np
from numba import njit

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

KB_EV = 8.617333262e-5  # eV / K
EV_PER_A2_TO_J_M2 = 16.02176634

SOLUTES = ["B", "C", "N", "O", "P", "S"]
GB_ORDER = [
    "S3_RA110_S1_12",
    "S3_RA110_S1_11",
    "S5_RA001_S210",
    "S5_RA001_S310",
    "S9_RA110_S2_21",
    "S11_RA110_S3_32",
]

# Assumed illustrative nominal short-range pair energies Omega_XH (eV) for r_excl <= r <= r_cut.
# IMPORTANT: These six numbers are ASSUMED model parameters, NOT derived from a specific
# pair-DFT table or figure in any cited paper. Hachet et al. (Nat. Commun. 16:11032, 2025)
# report total H segregation energies at a doped GB relative to bulk (>+0.5 eV for B,
# +0.2 to +0.5 eV for C), which is a different quantity; Subramanyam et al. (Metals 9:291,
# 2019) report only a weak adjacent-unit C-H interaction on Sigma5(310); Boakye & Deng
# (arXiv:2611.32701, 2026) report ~+9-11 kJ/mol (~+0.10 eV) repulsion for non-H light-light
# pairs (P-P, N-P, C-P), used below for omega_XX. Every nominal result is therefore paired
# with the parameter-free steric-only baseline (Omega_XH = 0) and explicit Omega_XH sweeps.
OMEGA_XH_NOMINAL = {
    "B": 0.12,
    "C": 0.06,
    "N": 0.08,
    "O": 0.05,
    "P": 0.05,
    "S": 0.05,
}

DEFAULT_PARAMS = {
    "r_excl_HH": 2.10,       # Switendick H-H exclusion in bcc Fe (A)
    "r_excl_XX": 2.20,       # Same-species steric exclusion (A)
    "r_excl_XH_ii": 2.00,    # Interstitial X - Interstitial H same-cage exclusion (A)
    "r_excl_XH_si": 1.40,    # Substitutional X - Interstitial H (adjacent cage allowed) (A)
    "r_cut": 3.20,           # Short-range pair interaction cutoff (A)
    "omega_HH": 0.02,        # Weak H-H repulsion beyond Switendick (eV, Subramanyam 2019 Table A1)
    "omega_XX": 0.10,        # Light-light neighbor repulsion (~10 kJ/mol, Boakye & Deng 2026 Sec. 3.3)
}


def mu_from_bulk_x(x_bulk, r_mult, T):
    """Dilute-solution chemical potential mu (eV) for bulk atomic fraction x_bulk and bulk multiplicity r_mult."""
    occ = min(max(x_bulk / float(r_mult), 1e-18), 1.0 - 1e-12)
    return KB_EV * T * math.log(occ / (1.0 - occ))


def build_supercell_graph(gb_info, X_elem, Lx, Ly, omega_XH, params=None, include_H_sub=False):
    """Construct the Lx x Ly periodic 3D GB site graph for species (X, H) in CSR arrays."""
    p = dict(DEFAULT_PARAMS)
    if params:
        p.update(params)

    M_unit = np.array(gb_info["lattice_matrix"], dtype=np.float64)
    M_sup = M_unit.copy()
    M_sup[0] *= Lx
    M_sup[1] *= Ly
    area_A2 = float(gb_info["area_A2"]) * Lx * Ly
    area_nm2 = area_A2 / 100.0

    La = float(np.linalg.norm(M_sup[0]))
    Lb = float(np.linalg.norm(M_sup[1]))
    if min(La, Lb) <= 2.0 * p["r_cut"]:
        raise ValueError(f"Supercell ({La:.2f}, {Lb:.2f}) A too small for r_cut={p['r_cut']} A")

    x_unit = gb_info["sites"][X_elem]
    h_unit = [s for s in gb_info["sites"]["H"] if (include_H_sub or s["site_type"] == "int")]
    n_planes = len(gb_info["cleavage_planes"])
    w0_planes = np.array([pp["Wsep0_Jm2"] for pp in gb_info["cleavage_planes"]], dtype=np.float64)
    z_planes = np.array([pp["z_A"] for pp in gb_info["cleavage_planes"]], dtype=np.float64)
    w0_min = float(gb_info["Wsep0_min_Jm2"])

    fcs, species, stypes, esegs, dg_seps, d_ansbo, z_As = [], [], [], [], [], [], []
    plane_shifts_list = []

    for ix in range(Lx):
        for iy in range(Ly):
            for s in x_unit:
                fcs.append([(s["fc"][0] + ix) / Lx, (s["fc"][1] + iy) / Ly, s["fc"][2]])
                species.append(0)
                stypes.append(0 if s["site_type"] == "int" else 1)
                esegs.append(s["Eseg_eV"])
                dg_seps.append(s["dg_sep_eV"])
                d_ansbo.append(s["eta_ANSBO"] / (Lx * Ly))
                z_As.append(s["z_A"])
                plane_shifts_list.append([v / (Lx * Ly) for v in s["plane_shifts_Jm2"]])
    nX = len(fcs)

    for ix in range(Lx):
        for iy in range(Ly):
            for s in h_unit:
                fcs.append([(s["fc"][0] + ix) / Lx, (s["fc"][1] + iy) / Ly, s["fc"][2]])
                species.append(1)
                stypes.append(0 if s["site_type"] == "int" else 1)
                esegs.append(s["Eseg_eV"])
                dg_seps.append(s["dg_sep_eV"])
                d_ansbo.append(s["eta_ANSBO"] / (Lx * Ly))
                z_As.append(s["z_A"])
                plane_shifts_list.append([v / (Lx * Ly) for v in s["plane_shifts_Jm2"]])
    N = len(fcs)
    nH = N - nX

    fcs = np.array(fcs, dtype=np.float64)
    species = np.array(species, dtype=np.int8)
    stypes = np.array(stypes, dtype=np.int8)
    esegs = np.array(esegs, dtype=np.float64)
    dg_seps = np.array(dg_seps, dtype=np.float64)
    d_ansbo = np.array(d_ansbo, dtype=np.float64)
    z_As = np.array(z_As, dtype=np.float64)
    plane_shifts = np.array(plane_shifts_list, dtype=np.float64)

    excl_lists = [[] for _ in range(N)]
    pair_lists = [[] for _ in range(N)]
    pval_lists = [[] for _ in range(N)]

    r_cut = p["r_cut"]
    r_cut2 = r_cut * r_cut
    r_HH, r_XX = p["r_excl_HH"], p["r_excl_XX"]
    r_XH_ii, r_XH_si = p["r_excl_XH_ii"], p["r_excl_XH_si"]
    o_HH, o_XX, o_XH = p["omega_HH"], p["omega_XX"], float(omega_XH)

    fc_x, fc_y, fc_z = fcs[:, 0], fcs[:, 1], fcs[:, 2]
    m0, m1, m2 = M_sup[0], M_sup[1], M_sup[2]

    for i in range(N - 1):
        dz_A = np.abs(z_As[i + 1:] - z_As[i])
        cand_rel = np.where(dz_A <= r_cut)[0]
        if cand_rel.size == 0:
            continue
        js = cand_rel + (i + 1)
        dx = fc_x[js] - fc_x[i]
        dx -= np.round(dx)
        dy = fc_y[js] - fc_y[i]
        dy -= np.round(dy)
        dz = fc_z[js] - fc_z[i]
        rx = dx * m0[0] + dy * m1[0] + dz * m2[0]
        ry = dx * m0[1] + dy * m1[1] + dz * m2[1]
        rz = dx * m0[2] + dy * m1[2] + dz * m2[2]
        d2 = rx * rx + ry * ry + rz * rz
        close = np.where(d2 <= r_cut2)[0]
        if close.size == 0:
            continue
        sp_i, st_i = species[i], stypes[i]
        for k in close:
            j = int(js[k])
            r = math.sqrt(float(d2[k]))
            sp_j, st_j = species[j], stypes[j]
            if sp_i == 0 and sp_j == 0:
                rexc, om = r_XX, o_XX
            elif sp_i == 1 and sp_j == 1:
                rexc, om = r_HH, o_HH
            else:
                rexc = r_XH_ii if (st_i == 0 and st_j == 0) else r_XH_si
                om = o_XH
            if r < rexc:
                excl_lists[i].append(j)
                excl_lists[j].append(i)
            elif om != 0.0:
                pair_lists[i].append(j)
                pval_lists[i].append(om)
                pair_lists[j].append(i)
                pval_lists[j].append(om)

    excl_ptr = np.zeros(N + 1, dtype=np.int32)
    pair_ptr = np.zeros(N + 1, dtype=np.int32)
    for i in range(N):
        excl_ptr[i + 1] = excl_ptr[i] + len(excl_lists[i])
        pair_ptr[i + 1] = pair_ptr[i] + len(pair_lists[i])
    excl_idx = np.zeros(excl_ptr[N], dtype=np.int32)
    pair_idx = np.zeros(pair_ptr[N], dtype=np.int32)
    pair_val = np.zeros(pair_ptr[N], dtype=np.float64)
    for i in range(N):
        if excl_lists[i]:
            excl_idx[excl_ptr[i]:excl_ptr[i + 1]] = excl_lists[i]
        if pair_lists[i]:
            pair_idx[pair_ptr[i]:pair_ptr[i + 1]] = pair_lists[i]
            pair_val[pair_ptr[i]:pair_ptr[i + 1]] = pval_lists[i]

    return {
        "N": N, "nX": nX, "nH": nH, "Lx": Lx, "Ly": Ly,
        "area_A2": area_A2, "area_nm2": area_nm2,
        "species": species, "stypes": stypes, "esegs": esegs,
        "dg_seps": dg_seps, "d_ansbo": d_ansbo, "z_As": z_As,
        "plane_shifts": plane_shifts, "w0_planes": w0_planes,
        "z_planes": z_planes, "w0_min": w0_min,
        "excl_ptr": excl_ptr, "excl_idx": excl_idx,
        "pair_ptr": pair_ptr, "pair_idx": pair_idx, "pair_val": pair_val,
        "omega_XH": o_XH, "params": p,
    }


@njit
def _gcmc_active_sweeps(
    occ,
    active_sites,
    eff_esegs,
    mu,
    beta,
    excl_ptr,
    excl_idx,
    pair_ptr,
    pair_idx,
    pair_val,
    active_min_idx,
    n_sweeps,
    seed,
):
    """
    EXACT detailed-balance Grand Canonical Metropolis updates on `active_sites`:
      - With prob 0.80: single-site flip (0->1 or 1->0), symmetric proposal 0.80 / M.
      - With prob 0.20: uniform ordered pair (i, j) hop if occ[i]==1 and occ[j]==0,
                        symmetric reverse proposal (j, i) with prob 0.20 / (M*(M-1)).
    Sites outside `active_sites` are held fixed (their contributions are already baked
    into `eff_esegs` and exclusion of active_sites; only intra-active pair terms with
    nb >= active_min_idx are summed dynamically when active_min_idx >= 0, or all pair
    terms when active_min_idx == -1).
    """
    np.random.seed(seed)
    M = len(active_sites)
    if M <= 0:
        return
    for _ in range(n_sweeps):
        for _step in range(M):
            if M > 1 and np.random.random() < 0.20:
                a = np.random.randint(0, M)
                b = np.random.randint(0, M - 1)
                if b >= a:
                    b += 1
                i = active_sites[a]
                j = active_sites[b]
                if occ[i] == 1 and occ[j] == 0:
                    blocked = False
                    for p in range(excl_ptr[j], excl_ptr[j + 1]):
                        nb = excl_idx[p]
                        if nb != i and occ[nb] == 1:
                            blocked = True
                            break
                    if blocked:
                        continue
                    dE = eff_esegs[j] - eff_esegs[i]
                    for p in range(pair_ptr[i], pair_ptr[i + 1]):
                        nb = pair_idx[p]
                        if (active_min_idx < 0 or nb >= active_min_idx) and occ[nb] == 1:
                            dE -= pair_val[p]
                    for p in range(pair_ptr[j], pair_ptr[j + 1]):
                        nb = pair_idx[p]
                        if (active_min_idx < 0 or nb >= active_min_idx) and nb != i and occ[nb] == 1:
                            dE += pair_val[p]
                    if dE <= 0.0 or np.random.random() < math.exp(-beta * dE):
                        occ[i] = 0
                        occ[j] = 1
            else:
                i = active_sites[np.random.randint(0, M)]
                if occ[i] == 0:
                    blocked = False
                    for p in range(excl_ptr[i], excl_ptr[i + 1]):
                        if occ[excl_idx[p]] == 1:
                            blocked = True
                            break
                    if blocked:
                        continue
                    dE = eff_esegs[i] - mu
                    for p in range(pair_ptr[i], pair_ptr[i + 1]):
                        nb = pair_idx[p]
                        if (active_min_idx < 0 or nb >= active_min_idx) and occ[nb] == 1:
                            dE += pair_val[p]
                    if dE <= 0.0 or np.random.random() < math.exp(-beta * dE):
                        occ[i] = 1
                else:
                    dE = -(eff_esegs[i] - mu)
                    for p in range(pair_ptr[i], pair_ptr[i + 1]):
                        nb = pair_idx[p]
                        if (active_min_idx < 0 or nb >= active_min_idx) and occ[nb] == 1:
                            dE -= pair_val[p]
                    if dE <= 0.0 or np.random.random() < math.exp(-beta * dE):
                        occ[i] = 0


@njit
def _gcmc_measure_H(
    occ,
    nX,
    N,
    esegs,
    dg_seps,
    d_ansbo,
    plane_shifts,
    w0_planes,
    z_planes,
    w0_min,
    area_A2,
    mu_H,
    beta_H,
    excl_ptr,
    excl_idx,
    pair_ptr,
    pair_idx,
    pair_val,
    n_eq_sweeps,
    n_meas_sweeps,
    meas_stride,
    seed,
):
    """Equilibrate and measure exact H observables on unblocked active H sites at fixed X config."""
    n_planes = len(w0_planes)
    dgX = 0.0
    ansboX = 0.0
    w_planes_X = w0_planes.copy()
    for i in range(nX):
        if occ[i] == 1:
            dgX += dg_seps[i]
            ansboX += d_ansbo[i]
            for pp in range(n_planes):
                w_planes_X[pp] += plane_shifts[i, pp]

    M_all = N - nX
    eff_esegs = esegs.copy()
    h_npairs_X = np.zeros(M_all, dtype=np.int32)
    active_buf = np.empty(M_all, dtype=np.int32)
    n_active = 0
    min_unb_E = 10.0
    sum_unb_E = 0.0
    n_unb_deep = 0

    for h_loc in range(M_all):
        i = nX + h_loc
        blocked_X = False
        for p in range(excl_ptr[i], excl_ptr[i + 1]):
            nb = excl_idx[p]
            if nb < nX and occ[nb] == 1:
                blocked_X = True
                break
        if blocked_X:
            continue
        shift = 0.0
        npairs = 0
        for p in range(pair_ptr[i], pair_ptr[i + 1]):
            nb = pair_idx[p]
            if nb < nX and occ[nb] == 1:
                shift += pair_val[p]
                npairs += 1
        ee = esegs[i] + shift
        eff_esegs[i] = ee
        h_npairs_X[h_loc] = npairs
        active_buf[n_active] = i
        n_active += 1
        sum_unb_E += ee
        if ee < min_unb_E:
            min_unb_E = ee
        if ee < -0.20:
            n_unb_deep += 1

    active_sites = active_buf[:n_active]
    mean_unb_E = sum_unb_E / n_active if n_active > 0 else 0.0

    # If zero unblocked sites remain, return exact deterministic values immediately
    if n_active == 0:
        w_min = w_planes_X[0]
        p_min = 0
        for pp in range(1, n_planes):
            if w_planes_X[pp] < w_min:
                w_min = w_planes_X[pp]
                p_min = pp
        w_add = w0_min + dgX / area_A2 * EV_PER_A2_TO_J_M2
        return (0.0, 0.0, 0.0, w_add, w_min, abs(z_planes[p_min]), ansboX, 0.0, dgX, 0.0, 0.0, 0.0, 10.0, 0.0)

    # Equilibrate H on active unblocked sites
    _gcmc_active_sweeps(
        occ, active_sites, eff_esegs, mu_H, beta_H,
        excl_ptr, excl_idx, pair_ptr, pair_idx, pair_val,
        nX, n_eq_sweeps, seed
    )

    n_samples = max(1, n_meas_sweeps // meas_stride)
    sum_NH = 0.0
    sum_NH2 = 0.0
    sum_EH_eff = 0.0
    n_occ_samples = 0
    sum_Wadd = 0.0
    sum_Wplane = 0.0
    sum_zcleave = 0.0
    sum_dANSBO = 0.0
    sum_nXH_pairs = 0.0
    sum_dgH = 0.0
    w_planes_cur = np.empty(n_planes, dtype=np.float64)

    for s_idx in range(n_samples):
        _gcmc_active_sweeps(
            occ, active_sites, eff_esegs, mu_H, beta_H,
            excl_ptr, excl_idx, pair_ptr, pair_idx, pair_val,
            nX, meas_stride, seed + 1000003 + 97 * s_idx
        )
        nh = 0
        e_h_tot = 0.0
        dgH = 0.0
        ansboH = 0.0
        n_xh_p = 0
        for pp in range(n_planes):
            w_planes_cur[pp] = w_planes_X[pp]
        for k in range(n_active):
            i = active_sites[k]
            if occ[i] == 1:
                nh += 1
                e_h_tot += eff_esegs[i]
                dgH += dg_seps[i]
                ansboH += d_ansbo[i]
                n_xh_p += h_npairs_X[i - nX]
                for pp in range(n_planes):
                    w_planes_cur[pp] += plane_shifts[i, pp]

        w_add = w0_min + (dgX + dgH) / area_A2 * EV_PER_A2_TO_J_M2
        w_min = w_planes_cur[0]
        p_min = 0
        for pp in range(1, n_planes):
            if w_planes_cur[pp] < w_min:
                w_min = w_planes_cur[pp]
                p_min = pp

        sum_NH += nh
        sum_NH2 += nh * nh
        if nh > 0:
            sum_EH_eff += e_h_tot / nh
            n_occ_samples += 1
        sum_Wadd += w_add
        sum_Wplane += w_min
        sum_zcleave += abs(z_planes[p_min])
        sum_dANSBO += (ansboX + ansboH)
        sum_nXH_pairs += n_xh_p
        sum_dgH += dgH

    inv_s = 1.0 / n_samples
    mean_NH = sum_NH * inv_s
    var_NH = max(0.0, sum_NH2 * inv_s - mean_NH * mean_NH)
    mean_EH_occ = sum_EH_eff / n_occ_samples if n_occ_samples > 0 else 0.0
    return (
        mean_NH, var_NH, mean_EH_occ,
        sum_Wadd * inv_s, sum_Wplane * inv_s, sum_zcleave * inv_s,
        sum_dANSBO * inv_s, sum_nXH_pairs * inv_s, dgX, sum_dgH * inv_s,
        float(n_active) / M_all, float(n_unb_deep), min_unb_E, mean_unb_E,
    )


@njit
def _gcmc_annealed_XH(
    nX,
    N,
    esegs,
    dg_seps,
    plane_shifts,
    w0_planes,
    w0_min,
    area_A2,
    mu_X,
    mu_H,
    beta,
    excl_ptr,
    excl_idx,
    pair_ptr,
    pair_idx,
    pair_val,
    n_eq_sweeps,
    n_meas_sweeps,
    meas_stride,
    seed,
):
    """Exact detailed-balance simultaneous equilibrium GCMC for (X, H) at common T."""
    np.random.seed(seed)
    occ = np.zeros(N, dtype=np.int8)
    n_planes = len(w0_planes)
    total_sweeps = n_eq_sweeps + n_meas_sweeps
    n_samples = max(1, n_meas_sweeps // meas_stride)
    sum_NX = 0.0
    sum_NH = 0.0
    sum_Wadd = 0.0
    sum_Wplane = 0.0
    w_cur = np.empty(n_planes, dtype=np.float64)

    for sw in range(total_sweeps):
        for _ in range(N):
            i = np.random.randint(0, N)
            mu_i = mu_X if i < nX else mu_H
            if occ[i] == 0:
                blocked = False
                for p in range(excl_ptr[i], excl_ptr[i + 1]):
                    if occ[excl_idx[p]] == 1:
                        blocked = True
                        break
                if blocked:
                    continue
                dE = esegs[i] - mu_i
                for p in range(pair_ptr[i], pair_ptr[i + 1]):
                    if occ[pair_idx[p]] == 1:
                        dE += pair_val[p]
                if dE <= 0.0 or np.random.random() < math.exp(-beta * dE):
                    occ[i] = 1
            else:
                dE = -(esegs[i] - mu_i)
                for p in range(pair_ptr[i], pair_ptr[i + 1]):
                    if occ[pair_idx[p]] == 1:
                        dE -= pair_val[p]
                if dE <= 0.0 or np.random.random() < math.exp(-beta * dE):
                    occ[i] = 0

        if sw >= n_eq_sweeps and ((sw - n_eq_sweeps) % meas_stride == 0):
            nx, nh = 0, 0
            dg_tot = 0.0
            for pp in range(n_planes):
                w_cur[pp] = w0_planes[pp]
            for i in range(N):
                if occ[i] == 1:
                    if i < nX:
                        nx += 1
                    else:
                        nh += 1
                    dg_tot += dg_seps[i]
                    for pp in range(n_planes):
                        w_cur[pp] += plane_shifts[i, pp]
            w_min = w_cur[0]
            for pp in range(1, n_planes):
                if w_cur[pp] < w_min:
                    w_min = w_cur[pp]
            sum_NX += nx
            sum_NH += nh
            sum_Wadd += w0_min + dg_tot / area_A2 * EV_PER_A2_TO_J_M2
            sum_Wplane += w_min

    inv_s = 1.0 / n_samples
    return sum_NX * inv_s, sum_NH * inv_s, sum_Wadd * inv_s, sum_Wplane * inv_s


def solve_bpq_cavity(g, mu_X, mu_H, T_X, T_H, quenched=False, max_iter=400, tol=1e-7, damp=0.5):
    """Analytical Bethe-Peierls-Quasichemical (BPQ) cavity equations on the 3D GB site graph."""
    N, nX = g["N"], g["nX"]
    esegs = g["esegs"]
    excl_ptr, excl_idx = g["excl_ptr"], g["excl_idx"]
    pair_ptr, pair_idx, pair_val = g["pair_ptr"], g["pair_idx"], g["pair_val"]

    def _run_bp(active_mask, z_vec, beta_val):
        active_nodes = np.where(active_mask)[0]
        node_to_local = {int(u): idx for idx, u in enumerate(active_nodes)}
        M = len(active_nodes)
        adj = [[] for _ in range(M)]
        edge_f, edge_src, edge_dst = [], [], []
        rev_idx = {}
        for u_loc, u in enumerate(active_nodes):
            for p in range(excl_ptr[u], excl_ptr[u + 1]):
                v = int(excl_idx[p])
                if v in node_to_local:
                    v_loc = node_to_local[v]
                    eid = len(edge_src)
                    edge_src.append(u_loc); edge_dst.append(v_loc); edge_f.append(-1.0)
                    adj[u_loc].append((v_loc, eid)); rev_idx[(u_loc, v_loc)] = eid
            for p in range(pair_ptr[u], pair_ptr[u + 1]):
                v = int(pair_idx[p])
                if v in node_to_local:
                    v_loc = node_to_local[v]
                    eid = len(edge_src)
                    edge_src.append(u_loc); edge_dst.append(v_loc)
                    edge_f.append(math.exp(-beta_val * float(pair_val[p])) - 1.0)
                    adj[u_loc].append((v_loc, eid)); rev_idx[(u_loc, v_loc)] = eid

        nE = len(edge_src)
        rev_map = np.array([rev_idx[(edge_dst[e], edge_src[e])] for e in range(nE)], dtype=np.int32) if nE else np.zeros(0, dtype=np.int32)
        m = np.full(nE, 0.1, dtype=np.float64)
        z_loc = z_vec[active_nodes]
        converged = False
        for _ in range(max_iter):
            m_new = np.empty_like(m)
            for u_loc in range(M):
                nbs = adj[u_loc]
                k_deg = len(nbs)
                if k_deg == 0:
                    continue
                inc = np.empty(k_deg, dtype=np.float64)
                for idx_k, (v_loc, eid) in enumerate(nbs):
                    inc[idx_k] = max(1.0 + edge_f[eid] * m[rev_map[eid]], 1e-15)
                pref = np.ones(k_deg + 1, dtype=np.float64)
                for idx_k in range(k_deg):
                    pref[idx_k + 1] = pref[idx_k] * inc[idx_k]
                suff = 1.0
                for idx_k in range(k_deg - 1, -1, -1):
                    prod_excl = pref[idx_k] * suff
                    suff *= inc[idx_k]
                    eid = nbs[idx_k][1]
                    zp = z_loc[u_loc] * prod_excl
                    m_new[eid] = zp / (1.0 + zp) if zp < 1e12 else 1.0
            diff = float(np.max(np.abs(m_new - m))) if nE else 0.0
            m = damp * m_new + (1.0 - damp) * m
            if diff < tol:
                converged = True
                break

        theta_loc = np.zeros(M, dtype=np.float64)
        for u_loc in range(M):
            prod_all = 1.0
            for v_loc, eid in adj[u_loc]:
                prod_all *= max(1.0 + edge_f[eid] * m[rev_map[eid]], 1e-15)
            zp = z_loc[u_loc] * prod_all
            theta_loc[u_loc] = zp / (1.0 + zp) if zp < 1e12 else 1.0
        theta_full = np.zeros(N, dtype=np.float64)
        theta_full[active_nodes] = theta_loc
        return theta_full, converged

    if not quenched:
        beta = 1.0 / (KB_EV * T_H)
        z = np.zeros(N, dtype=np.float64)
        z[:nX] = np.exp(np.clip(-beta * (esegs[:nX] - mu_X), -80.0, 80.0))
        z[nX:] = np.exp(np.clip(-beta * (esegs[nX:] - mu_H), -80.0, 80.0))
        theta, conv = _run_bp(np.ones(N, dtype=bool), z, beta)
        return theta[:nX], theta[nX:], conv
    else:
        beta_X, beta_H = 1.0 / (KB_EV * T_X), 1.0 / (KB_EV * T_H)
        zX = np.zeros(N, dtype=np.float64)
        zX[:nX] = np.exp(np.clip(-beta_X * (esegs[:nX] - mu_X), -80.0, 80.0))
        maskX = np.zeros(N, dtype=bool); maskX[:nX] = True
        thX_full, convX = _run_bp(maskX, zX, beta_X)

        zH = np.zeros(N, dtype=np.float64)
        for i in range(nX, N):
            fac = 1.0
            for p in range(excl_ptr[i], excl_ptr[i + 1]):
                nb = excl_idx[p]
                if nb < nX:
                    fac *= max(1.0 - thX_full[nb], 1e-12)
            for p in range(pair_ptr[i], pair_ptr[i + 1]):
                nb = pair_idx[p]
                if nb < nX:
                    fac *= max(1.0 + (math.exp(-beta_H * float(pair_val[p])) - 1.0) * thX_full[nb], 1e-12)
            zH[i] = math.exp(max(min(-beta_H * (esegs[i] - mu_H), 80.0), -80.0)) * fac
        maskH = np.zeros(N, dtype=bool); maskH[nX:] = True
        thH_full, convH = _run_bp(maskH, zH, beta_H)
        return thX_full[:nX], thH_full[nX:], (convX and convH)


def run_quenched_point(
    g, mu_X, T_X, mu_H_list, T_H,
    n_cfg=16, x_eq_sweeps=2500, x_decorr_sweeps=300,
    h_eq_sweeps=800, h_meas_sweeps=2400, h_stride=10, base_seed=42
):
    """Protocol I: Quenched-X at (mu_X, T_X) + Annealed-H at (mu_H, T_H)."""
    N, nX = g["N"], g["nX"]
    beta_X = 1.0 / (KB_EV * T_X)
    beta_H = 1.0 / (KB_EV * T_H)
    area_nm2 = g["area_nm2"]

    occ = np.zeros(N, dtype=np.int8)
    x_active = np.arange(0, nX, dtype=np.int32)
    x_configs = []
    if mu_X is None:
        for _ in range(n_cfg):
            x_configs.append(np.zeros(nX, dtype=np.int8))
    else:
        _gcmc_active_sweeps(
            occ, x_active, g["esegs"], mu_X, beta_X,
            g["excl_ptr"], g["excl_idx"], g["pair_ptr"], g["pair_idx"], g["pair_val"],
            -1, x_eq_sweeps, base_seed
        )
        for c_idx in range(n_cfg):
            if c_idx > 0:
                _gcmc_active_sweeps(
                    occ, x_active, g["esegs"], mu_X, beta_X,
                    g["excl_ptr"], g["excl_idx"], g["pair_ptr"], g["pair_idx"], g["pair_val"],
                    -1, x_decorr_sweeps, base_seed + 1009 * c_idx
                )
            x_configs.append(occ[:nX].copy())

    gamma_X_arr = np.array([np.sum(cfg) / area_nm2 for cfg in x_configs], dtype=np.float64)
    out = {
        "Gamma_X_mean": float(np.mean(gamma_X_arr)),
        "Gamma_X_se": float(np.std(gamma_X_arr, ddof=1) / math.sqrt(n_cfg)) if n_cfg > 1 else 0.0,
        "by_muH": [],
    }

    for m_idx, mu_H in enumerate(mu_H_list):
        vals = []
        for c_idx, cfgX in enumerate(x_configs):
            occ_run = np.zeros(N, dtype=np.int8)
            occ_run[:nX] = cfgX
            seed_run = base_seed + 100000 * (m_idx + 1) + 7919 * c_idx
            res_tuple = _gcmc_measure_H(
                occ_run, nX, N,
                g["esegs"], g["dg_seps"], g["d_ansbo"],
                g["plane_shifts"], g["w0_planes"], g["z_planes"], g["w0_min"], g["area_A2"],
                mu_H, beta_H,
                g["excl_ptr"], g["excl_idx"], g["pair_ptr"], g["pair_idx"], g["pair_val"],
                h_eq_sweeps, h_meas_sweeps, h_stride, seed_run
            )
            vals.append(res_tuple)
        arr = np.array(vals, dtype=np.float64)
        gH = arr[:, 0] / area_nm2
        rho_pairs = arr[:, 7] / area_nm2
        dgX_Jm2 = arr[:, 8] / g["area_A2"] * EV_PER_A2_TO_J_M2
        dgH_Jm2 = arr[:, 9] / g["area_A2"] * EV_PER_A2_TO_J_M2
        out["by_muH"].append({
            "mu_H_eV": float(mu_H),
            "Gamma_H_mean": float(np.mean(gH)),
            "Gamma_H_se": float(np.std(gH, ddof=1) / math.sqrt(n_cfg)) if n_cfg > 1 else 0.0,
            "E_H_occ_mean_eV": float(np.mean(arr[:, 2])),
            "Wadd_mean_Jm2": float(np.mean(arr[:, 3])),
            "Wadd_se_Jm2": float(np.std(arr[:, 3], ddof=1) / math.sqrt(n_cfg)) if n_cfg > 1 else 0.0,
            "Wplane_mean_Jm2": float(np.mean(arr[:, 4])),
            "Wplane_se_Jm2": float(np.std(arr[:, 4], ddof=1) / math.sqrt(n_cfg)) if n_cfg > 1 else 0.0,
            "zcleave_abs_A": float(np.mean(arr[:, 5])),
            "dANSBO_mean": float(np.mean(arr[:, 6])),
            "rho_pairs_XH_nm2": float(np.mean(rho_pairs)),
            "dW_direct_X_Jm2": float(np.mean(dgX_Jm2)),
            "dW_H_Jm2": float(np.mean(dgH_Jm2)),
            "frac_H_unblocked": float(np.mean(arr[:, 10])),
            "n_H_deep_unblocked_nm2": float(np.mean(arr[:, 11]) / area_nm2),
            "E_H_deepest_unblocked_eV": float(np.mean(arr[:, 12])),
            "E_H_avail_mean_eV": float(np.mean(arr[:, 13])),
        })
    return out


def validate_exact_enumeration(gb_info):
    """
    Exact brute-force partition function checks on a 16-site nontrivial fluctuating
    interacting subgraph (8 B + 8 H) of Sigma5(210), verifying BOTH:
      (A) Simultaneous annealed equilibrium (T=400 K, mu_B=-2.50, mu_H=-0.38 eV)
      (B) Quenched-X (T_X=800 K, mu_B=-2.45) + Annealed-H (T_H=300 K, mu_H=-0.37 eV)
    """
    sub_gb = dict(gb_info)
    # Pick 8 B sites and 8 H sites with nontrivial mutual exclusion & pair overlaps
    b_sites = gb_info["sites"]["B"][:8]
    h_int = [s for s in gb_info["sites"]["H"] if s["site_type"] == "int"]
    # Pick 4 midplane H sites (overlapping B) and 4 slightly deeper/flanking H sites
    h_sites = h_int[:4] + h_int[10:14]
    sub_gb["sites"] = {"B": b_sites, "H": h_sites}
    g = build_supercell_graph(sub_gb, "B", 1, 1, omega_XH=0.12, params={"r_cut": 2.75})
    N, nX = g["N"], g["nX"]
    assert N == 16 and nX == 8
    excl_ptr, excl_idx = g["excl_ptr"], g["excl_idx"]
    pair_ptr, pair_idx, pair_val = g["pair_ptr"], g["pair_idx"], g["pair_val"]
    esegs, dg_seps = g["esegs"], g["dg_seps"]
    w0_min, area_A2 = g["w0_min"], g["area_A2"]

    excl_mask = [0] * N
    for i in range(N):
        m = 0
        for p in range(excl_ptr[i], excl_ptr[i + 1]):
            m |= (1 << int(excl_idx[p]))
        excl_mask[i] = m

    # --- Test A: Simultaneous Annealed Equilibrium ---
    T_ann = 500.0
    beta_ann = 1.0 / (KB_EV * T_ann)
    mu_X_a, mu_H_a = -2.42, -0.35
    Z = e_NX = e_NH = e_W = 0.0
    for state in range(1 << N):
        ok = True
        for i in range(N):
            if ((state >> i) & 1) and (state & excl_mask[i]):
                ok = False; break
        if not ok: continue
        E = dg = 0.0; nx = nh = 0
        for i in range(N):
            if (state >> i) & 1:
                if i < nX: nx += 1; E += esegs[i] - mu_X_a
                else: nh += 1; E += esegs[i] - mu_H_a
                dg += dg_seps[i]
                for p in range(pair_ptr[i], pair_ptr[i + 1]):
                    j = int(pair_idx[p])
                    if j > i and ((state >> j) & 1):
                        E += pair_val[p]
        w = math.exp(-beta_ann * E)
        Z += w; e_NX += w * nx; e_NH += w * nh
        e_W += w * (w0_min + dg / area_A2 * EV_PER_A2_TO_J_M2)
    exA = (e_NX / Z, e_NH / Z, e_W / Z)

    gA = [_gcmc_annealed_XH(nX, N, esegs, dg_seps, g["plane_shifts"], g["w0_planes"], w0_min, area_A2,
                            mu_X_a, mu_H_a, beta_ann, excl_ptr, excl_idx, pair_ptr, pair_idx, pair_val,
                            4000, 80000, 10, 100 + s) for s in range(8)]
    gA = np.array(gA)
    thX_bp, thH_bp, conv_bp = solve_bpq_cavity(g, mu_X_a, mu_H_a, T_ann, T_ann, quenched=False)

    # --- Test B: Quenched-X (800 K) + Annealed-H (300 K) ---
    T_X_q, T_H_q = 800.0, 300.0
    beta_X_q, beta_H_q = 1.0 / (KB_EV * T_X_q), 1.0 / (KB_EV * T_H_q)
    mu_X_q, mu_H_q = -2.42, -0.35
    ZX = 0.0; q_NX = q_NH = q_W = 0.0
    for sX in range(1 << nX):
        okX = True
        for i in range(nX):
            if ((sX >> i) & 1) and (sX & (excl_mask[i] & ((1 << nX) - 1))):
                okX = False; break
        if not okX: continue
        EX = dgX = 0.0; nx = 0
        for i in range(nX):
            if (sX >> i) & 1:
                nx += 1; EX += esegs[i] - mu_X_q; dgX += dg_seps[i]
                for p in range(pair_ptr[i], pair_ptr[i + 1]):
                    j = int(pair_idx[p])
                    if i < j < nX and ((sX >> j) & 1):
                        EX += pair_val[p]
        wX = math.exp(-beta_X_q * EX)
        # Exact H partition function given frozen sX
        ZH = h_NH = h_W = 0.0
        for sH in range(1 << (N - nX)):
            full = sX | (sH << nX)
            okH = True
            for h_loc in range(N - nX):
                i = nX + h_loc
                if ((sH >> h_loc) & 1) and (full & excl_mask[i]):
                    okH = False; break
            if not okH: continue
            EH = dgH = 0.0; nh = 0
            for h_loc in range(N - nX):
                i = nX + h_loc
                if (sH >> h_loc) & 1:
                    nh += 1; EH += esegs[i] - mu_H_q; dgH += dg_seps[i]
                    for p in range(pair_ptr[i], pair_ptr[i + 1]):
                        j = int(pair_idx[p])
                        if j < nX and ((sX >> j) & 1):
                            EH += pair_val[p]
                        elif j > i and ((full >> j) & 1):
                            EH += pair_val[p]
            wH = math.exp(-beta_H_q * EH)
            ZH += wH; h_NH += wH * nh
            h_W += wH * (w0_min + (dgX + dgH) / area_A2 * EV_PER_A2_TO_J_M2)
        ZX += wX
        q_NX += wX * nx
        q_NH += wX * (h_NH / ZH)
        q_W += wX * (h_W / ZH)
    exB = (q_NX / ZX, q_NH / ZX, q_W / ZX)

    resB = run_quenched_point(g, mu_X_q, T_X_q, [mu_H_q], T_H_q,
                              n_cfg=1000, x_eq_sweeps=4000, x_decorr_sweeps=500,
                              h_eq_sweeps=800, h_meas_sweeps=2000, h_stride=10, base_seed=555)
    rB0 = resB["by_muH"][0]
    gB_NX = resB["Gamma_X_mean"] * g["area_nm2"]
    gB_NX_se = resB["Gamma_X_se"] * g["area_nm2"]
    gB_NH = rB0["Gamma_H_mean"] * g["area_nm2"]
    gB_NH_se = rB0["Gamma_H_se"] * g["area_nm2"]

    # --- Test C: Automated Limiting-Case Checks ---
    # (C1) Non-interacting McLean limit (r_excl = 0, Omega = 0)
    g_mc = build_supercell_graph(
        sub_gb, "B", 1, 1, omega_XH=0.0,
        params={"r_excl_HH": 0.0, "r_excl_XX": 0.0, "r_excl_XH_ii": 0.0, "r_excl_XH_si": 0.0,
                "r_cut": 2.75, "omega_HH": 0.0, "omega_XX": 0.0}
    )
    thX_ex_mc = 1.0 / (1.0 + np.exp(beta_ann * (g_mc["esegs"][:nX] - mu_X_a)))
    thH_ex_mc = 1.0 / (1.0 + np.exp(beta_ann * (g_mc["esegs"][nX:] - mu_H_a)))
    ex_mc_NX = float(np.sum(thX_ex_mc))
    ex_mc_NH = float(np.sum(thH_ex_mc))
    ex_mc_W = float(w0_min + (np.dot(thX_ex_mc, g_mc["dg_seps"][:nX]) + np.dot(thH_ex_mc, g_mc["dg_seps"][nX:])) / area_A2 * EV_PER_A2_TO_J_M2)
    thX_bp_mc, thH_bp_mc, conv_bp_mc = solve_bpq_cavity(g_mc, mu_X_a, mu_H_a, T_ann, T_ann, quenched=False)
    g_mc_runs = np.array([
        _gcmc_annealed_XH(nX, N, g_mc["esegs"], g_mc["dg_seps"], g_mc["plane_shifts"], g_mc["w0_planes"],
                          w0_min, area_A2, mu_X_a, mu_H_a, beta_ann,
                          g_mc["excl_ptr"], g_mc["excl_idx"], g_mc["pair_ptr"], g_mc["pair_idx"], g_mc["pair_val"],
                          2000, 40000, 10, 300 + s) for s in range(8)
    ])

    # (C2) Pure-H limit (mu_X -> -infty = -50 eV)
    ZH0 = h0_NH = h0_W = 0.0
    for sH in range(1 << (N - nX)):
        full = sH << nX
        okH = True
        for h_loc in range(N - nX):
            i = nX + h_loc
            if ((sH >> h_loc) & 1) and (full & excl_mask[i]):
                okH = False; break
        if not okH: continue
        EH = dgH = 0.0; nh = 0
        for h_loc in range(N - nX):
            i = nX + h_loc
            if (sH >> h_loc) & 1:
                nh += 1; EH += esegs[i] - mu_H_a; dgH += dg_seps[i]
                for p in range(pair_ptr[i], pair_ptr[i + 1]):
                    j = int(pair_idx[p])
                    if j > i and ((full >> j) & 1):
                        EH += pair_val[p]
        w = math.exp(-beta_ann * EH)
        ZH0 += w; h0_NH += w * nh; h0_W += w * (w0_min + dgH / area_A2 * EV_PER_A2_TO_J_M2)
    g_pH = np.array([
        _gcmc_annealed_XH(nX, N, esegs, dg_seps, g["plane_shifts"], g["w0_planes"], w0_min, area_A2,
                          -50.0, mu_H_a, beta_ann, excl_ptr, excl_idx, pair_ptr, pair_idx, pair_val,
                          2000, 40000, 10, 400 + s) for s in range(8)
    ])

    # (C3) Pure-X limit (mu_H -> -infty = -50 eV)
    ZX0 = x0_NX = x0_W = 0.0
    for sX in range(1 << nX):
        okX = True
        for i in range(nX):
            if ((sX >> i) & 1) and (sX & (excl_mask[i] & ((1 << nX) - 1))):
                okX = False; break
        if not okX: continue
        EX = dgX = 0.0; nx = 0
        for i in range(nX):
            if (sX >> i) & 1:
                nx += 1; EX += esegs[i] - mu_X_a; dgX += dg_seps[i]
                for p in range(pair_ptr[i], pair_ptr[i + 1]):
                    j = int(pair_idx[p])
                    if i < j < nX and ((sX >> j) & 1):
                        EX += pair_val[p]
        w = math.exp(-beta_ann * EX)
        ZX0 += w; x0_NX += w * nx; x0_W += w * (w0_min + dgX / area_A2 * EV_PER_A2_TO_J_M2)
    g_pX = np.array([
        _gcmc_annealed_XH(nX, N, esegs, dg_seps, g["plane_shifts"], g["w0_planes"], w0_min, area_A2,
                          mu_X_a, -50.0, beta_ann, excl_ptr, excl_idx, pair_ptr, pair_idx, pair_val,
                          2000, 40000, 10, 500 + s) for s in range(8)
    ])

    def _z(val, exact, se):
        return round((val - exact) / se, 3) if se > 1e-12 else 0.0

    mA_NX, sA_NX = float(np.mean(gA[:, 0])), float(np.std(gA[:, 0], ddof=1) / math.sqrt(8))
    mA_NH, sA_NH = float(np.mean(gA[:, 1])), float(np.std(gA[:, 1], ddof=1) / math.sqrt(8))
    mA_W, sA_W = float(np.mean(gA[:, 2])), float(np.std(gA[:, 2], ddof=1) / math.sqrt(8))

    return {
        "annealed_16site": {
            "exact_NX": round(exA[0], 5), "gcmc_NX": round(mA_NX, 5), "gcmc_NX_se": round(sA_NX, 5),
            "z_NX": _z(mA_NX, exA[0], sA_NX), "bpq_NX": round(float(np.sum(thX_bp)), 5),
            "exact_NH": round(exA[1], 5), "gcmc_NH": round(mA_NH, 5), "gcmc_NH_se": round(sA_NH, 5),
            "z_NH": _z(mA_NH, exA[1], sA_NH), "bpq_NH": round(float(np.sum(thH_bp)), 5),
            "exact_Wadd": round(exA[2], 5), "gcmc_Wadd": round(mA_W, 5), "gcmc_Wadd_se": round(sA_W, 5),
            "z_Wadd": _z(mA_W, exA[2], sA_W), "bpq_conv": bool(conv_bp),
        },
        "quenched_16site": {
            "n_cfg": 1000, "x_decorr_sweeps": 500,
            "exact_NX": round(exB[0], 5), "gcmc_NX": round(gB_NX, 5), "gcmc_NX_se": round(gB_NX_se, 5),
            "z_NX": _z(gB_NX, exB[0], gB_NX_se),
            "exact_NH": round(exB[1], 5), "gcmc_NH": round(gB_NH, 5), "gcmc_NH_se": round(gB_NH_se, 5),
            "z_NH": _z(gB_NH, exB[1], gB_NH_se),
            "exact_Wadd": round(exB[2], 5), "gcmc_Wadd": round(rB0["Wadd_mean_Jm2"], 5),
            "gcmc_Wadd_se": round(rB0["Wadd_se_Jm2"], 5),
            "z_Wadd": _z(rB0["Wadd_mean_Jm2"], exB[2], rB0["Wadd_se_Jm2"]),
        },
        "limit_mclean": {
            "exact_NX": round(ex_mc_NX, 5), "bpq_NX": round(float(np.sum(thX_bp_mc)), 5),
            "bpq_err_NX": float(abs(np.sum(thX_bp_mc) - ex_mc_NX)),
            "gcmc_NX": round(float(np.mean(g_mc_runs[:, 0])), 5),
            "gcmc_NX_se": round(float(np.std(g_mc_runs[:, 0], ddof=1) / math.sqrt(8)), 5),
            "exact_NH": round(ex_mc_NH, 5), "bpq_NH": round(float(np.sum(thH_bp_mc)), 5),
            "bpq_err_NH": float(abs(np.sum(thH_bp_mc) - ex_mc_NH)),
            "gcmc_NH": round(float(np.mean(g_mc_runs[:, 1])), 5),
            "gcmc_NH_se": round(float(np.std(g_mc_runs[:, 1], ddof=1) / math.sqrt(8)), 5),
            "exact_Wadd": round(ex_mc_W, 5),
            "gcmc_Wadd": round(float(np.mean(g_mc_runs[:, 2])), 5),
            "gcmc_Wadd_se": round(float(np.std(g_mc_runs[:, 2], ddof=1) / math.sqrt(8)), 5),
            "bpq_conv": bool(conv_bp_mc),
        },
        "limit_pure_H": {
            "exact_NX": 0.0, "gcmc_NX": round(float(np.mean(g_pH[:, 0])), 6),
            "exact_NH": round(h0_NH / ZH0, 5), "gcmc_NH": round(float(np.mean(g_pH[:, 1])), 5),
            "gcmc_NH_se": round(float(np.std(g_pH[:, 1], ddof=1) / math.sqrt(8)), 5),
            "exact_Wadd": round(h0_W / ZH0, 5), "gcmc_Wadd": round(float(np.mean(g_pH[:, 2])), 5),
            "gcmc_Wadd_se": round(float(np.std(g_pH[:, 2], ddof=1) / math.sqrt(8)), 5),
        },
        "limit_pure_X": {
            "exact_NX": round(x0_NX / ZX0, 5), "gcmc_NX": round(float(np.mean(g_pX[:, 0])), 5),
            "gcmc_NX_se": round(float(np.std(g_pX[:, 0], ddof=1) / math.sqrt(8)), 5),
            "exact_NH": 0.0, "gcmc_NH": round(float(np.mean(g_pX[:, 1])), 6),
            "exact_Wadd": round(x0_W / ZX0, 5), "gcmc_Wadd": round(float(np.mean(g_pX[:, 2])), 5),
            "gcmc_Wadd_se": round(float(np.std(g_pX[:, 2], ddof=1) / math.sqrt(8)), 5),
        },
    }


def run_convergence_study(db):
    """Supercell size L={2,4,6,8}, sweep counts, and BPQ vs GCMC convergence tables at nontrivial fluctuating states."""
    t0 = time.time()
    T_X, T_H = 800.0, 300.0
    mu_H_10 = mu_from_bulk_x(10e-6, 6, T_H)
    conv_rows = []
    # Nontrivial intermediate coverages where BOTH Gamma_X and Gamma_H fluctuate significantly
    for gb, el, muX in [("S5_RA001_S210", "B", -2.42), ("S9_RA110_S2_21", "P", -1.20)]:
        ginfo = db["grain_boundaries"][gb]
        om = OMEGA_XH_NOMINAL[el]
        for L in [2, 4, 6, 8]:
            g = build_supercell_graph(ginfo, el, L, L, omega_XH=om)
            res = run_quenched_point(
                g, muX, T_X, [mu_H_10], T_H,
                n_cfg=12, x_eq_sweeps=1200, x_decorr_sweeps=200,
                h_eq_sweeps=400, h_meas_sweeps=1200, h_stride=10, base_seed=700 + L
            )
            r0 = res["by_muH"][0]
            conv_rows.append({
                "test": "size", "GB": gb, "X": el, "L": L, "N_sites": g["N"],
                "area_nm2": round(g["area_nm2"], 3), "h_sweeps": 1200, "n_cfg": 12,
                "Gamma_X": round(res["Gamma_X_mean"], 4), "Gamma_X_se": round(res["Gamma_X_se"], 4),
                "Gamma_H": round(r0["Gamma_H_mean"], 4), "Gamma_H_se": round(r0["Gamma_H_se"], 4),
                "Wadd": round(r0["Wadd_mean_Jm2"], 4), "Wadd_se": round(r0["Wadd_se_Jm2"], 4),
                "Wplane": round(r0["Wplane_mean_Jm2"], 4), "Wplane_se": round(r0["Wplane_se_Jm2"], 4),
            })
        g2 = build_supercell_graph(ginfo, el, 2, 2, omega_XH=om)
        thX, thH, ok = solve_bpq_cavity(g2, muX, mu_H_10, T_X, T_H, quenched=True)
        w_bpq = g2["w0_min"] + (np.dot(thX, g2["dg_seps"][:g2["nX"]]) + np.dot(thH, g2["dg_seps"][g2["nX"]:])) / g2["area_A2"] * EV_PER_A2_TO_J_M2
        conv_rows.append({
            "test": "BPQ_analytic", "GB": gb, "X": el, "L": 2, "N_sites": g2["N"],
            "area_nm2": round(g2["area_nm2"], 3), "h_sweeps": 0, "n_cfg": 0,
            "Gamma_X": round(float(np.sum(thX) / g2["area_nm2"]), 4), "Gamma_X_se": 0.0,
            "Gamma_H": round(float(np.sum(thH) / g2["area_nm2"]), 4), "Gamma_H_se": 0.0,
            "Wadd": round(float(w_bpq), 4), "Wadd_se": 0.0,
            "Wplane": None, "Wplane_se": 0.0, "bpq_conv": ok,
        })

    # Sweep & config convergence at L=6 on Sigma5(210) B+H
    g6 = build_supercell_graph(db["grain_boundaries"]["S5_RA001_S210"], "B", 6, 6, omega_XH=OMEGA_XH_NOMINAL["B"])
    for h_sw, n_c in [(400, 6), (800, 8), (2400, 16), (6000, 24)]:
        res = run_quenched_point(
            g6, -2.42, T_X, [mu_H_10], T_H,
            n_cfg=n_c, x_eq_sweeps=1500, x_decorr_sweeps=200,
            h_eq_sweeps=max(200, h_sw // 3), h_meas_sweeps=h_sw, h_stride=10, base_seed=900 + h_sw
        )
        r0 = res["by_muH"][0]
        conv_rows.append({
            "test": "sweeps", "GB": "S5_RA001_S210", "X": "B", "L": 6, "N_sites": g6["N"],
            "area_nm2": round(g6["area_nm2"], 3), "h_sweeps": h_sw, "n_cfg": n_c,
            "Gamma_X": round(res["Gamma_X_mean"], 4), "Gamma_X_se": round(res["Gamma_X_se"], 4),
            "Gamma_H": round(r0["Gamma_H_mean"], 4), "Gamma_H_se": round(r0["Gamma_H_se"], 4),
            "Wadd": round(r0["Wadd_mean_Jm2"], 4), "Wadd_se": round(r0["Wadd_se_Jm2"], 4),
            "Wplane": round(r0["Wplane_mean_Jm2"], 4), "Wplane_se": round(r0["Wplane_se_Jm2"], 4),
        })
    print(f"Convergence study finished in {time.time() - t0:.1f}s", flush=True)
    return conv_rows


def _worker_gb_production(args_tuple):
    """Per-GB worker for parallel (max 2 cores) production sweep + sensitivity + Hachet benchmark."""
    gb, ginfo, r_bulk_map, L_prod, T_X, T_H, pure_H_gb = args_tuple
    t_gb = time.time()
    cH_prod = [1.0, 10.0, 50.0]
    muH_prod = [mu_from_bulk_x(c * 1e-6, 6, T_H) for c in cH_prod]
    muH_10 = muH_prod[1]

    gb_curves = {}
    for el in SOLUTES:
        esegs_X = [s["Eseg_eV"] for s in ginfo["sites"][el]]
        e_min_X = min(esegs_X)
        muX_hi = min(-0.05, e_min_X + 1.45)
        muX_grid = np.linspace(e_min_X - 0.30, muX_hi, 9).tolist()
        el_res = {"muX_grid_eV": [round(m, 4) for m in muX_grid], "cH_appm": cH_prod, "steric": [], "nominal": []}
        for mode_name, om_val in [("steric", 0.0), ("nominal", OMEGA_XH_NOMINAL[el])]:
            g = build_supercell_graph(ginfo, el, L_prod, L_prod, omega_XH=om_val)
            for idx_m, muX in enumerate(muX_grid):
                r_pt = run_quenched_point(
                    g, muX, T_X, muH_prod, T_H,
                    n_cfg=8, x_eq_sweeps=1000, x_decorr_sweeps=150,
                    h_eq_sweeps=300, h_meas_sweeps=900, h_stride=10,
                    base_seed=2000 + 100 * SOLUTES.index(el) + 17 * idx_m
                )
                r_mult = r_bulk_map[el]
                exp_arg = muX / (KB_EV * T_X)
                x_bulk_eq = r_mult * (math.exp(exp_arg) / (1.0 + math.exp(exp_arg))) if exp_arg < 50 else r_mult
                r_pt["mu_X_eV"] = round(muX, 4)
                r_pt["x_bulk_800K"] = float(x_bulk_eq)
                el_res[mode_name].append(r_pt)
        gb_curves[el] = el_res

    # Omega_XH sensitivity sweep at mid-high coverage (idx 4 of 9)
    omega_rows = []
    gH0 = pure_H_gb["points"][3]["Gamma_H_mean"]
    w0_add = pure_H_gb["points"][3]["Wadd_mean_Jm2"]
    w0_pl = pure_H_gb["points"][3]["Wplane_mean_Jm2"]
    for el in SOLUTES:
        muX_mid = gb_curves[el]["muX_grid_eV"][4]
        for om in [-0.10, 0.00, 0.06, 0.12, 0.20]:
            g = build_supercell_graph(ginfo, el, L_prod, L_prod, omega_XH=om)
            r = run_quenched_point(
                g, muX_mid, T_X, [muH_10], T_H,
                n_cfg=8, x_eq_sweeps=1000, x_decorr_sweeps=150,
                h_eq_sweeps=300, h_meas_sweeps=900, h_stride=10, base_seed=5000
            )
            r0 = r["by_muH"][0]
            omega_rows.append({
                "GB": gb, "X": el, "mu_X": muX_mid, "omega_XH": om,
                "Gamma_X": round(r["Gamma_X_mean"], 4),
                "Gamma_H": round(r0["Gamma_H_mean"], 4),
                "R_H": round(r0["Gamma_H_mean"] / gH0, 4) if gH0 > 1e-6 else None,
                "Wadd": round(r0["Wadd_mean_Jm2"], 4),
                "Wplane": round(r0["Wplane_mean_Jm2"], 4),
                "dWadd_vs_pureH": round(r0["Wadd_mean_Jm2"] - w0_add, 4),
                "dWpl_vs_pureH": round(r0["Wplane_mean_Jm2"] - w0_pl, 4),
                "rho_pairs_XH_nm2": round(r0["rho_pairs_XH_nm2"], 4),
            })

    # Simultaneous equilibrium (400 K, 600 K) vs BPQ
    ann_rows = []
    for el in ["B", "C", "P", "S"]:
        muX_mid = gb_curves[el]["muX_grid_eV"][4]
        g = build_supercell_graph(ginfo, el, L_prod, L_prod, omega_XH=OMEGA_XH_NOMINAL[el])
        g2 = build_supercell_graph(ginfo, el, 2, 2, omega_XH=OMEGA_XH_NOMINAL[el])
        for T_eq in [400.0, 600.0]:
            muH_eq = mu_from_bulk_x(10e-6, 6, T_eq)
            beta_eq = 1.0 / (KB_EV * T_eq)
            nx_a, nh_a, w_a, wp_a = _gcmc_annealed_XH(
                g["nX"], g["N"], g["esegs"], g["dg_seps"], g["plane_shifts"], g["w0_planes"],
                g["w0_min"], g["area_A2"], muX_mid, muH_eq, beta_eq,
                g["excl_ptr"], g["excl_idx"], g["pair_ptr"], g["pair_idx"], g["pair_val"],
                1000, 2000, 10, 7700
            )
            _, nh0_a, w0_a, _ = _gcmc_annealed_XH(
                g["nX"], g["N"], g["esegs"], g["dg_seps"], g["plane_shifts"], g["w0_planes"],
                g["w0_min"], g["area_A2"], -50.0, muH_eq, beta_eq,
                g["excl_ptr"], g["excl_idx"], g["pair_ptr"], g["pair_idx"], g["pair_val"],
                600, 1200, 10, 7701
            )
            thX_bp, thH_bp, ok_bp = solve_bpq_cavity(g2, muX_mid, muH_eq, T_eq, T_eq, quenched=False)
            ann_rows.append({
                "GB": gb, "X": el, "T_eq_K": T_eq, "mu_X": muX_mid,
                "Gamma_X_ann": round(nx_a / g["area_nm2"], 4),
                "Gamma_H_ann": round(nh_a / g["area_nm2"], 4),
                "Gamma_H0_ann": round(nh0_a / g["area_nm2"], 4),
                "R_H_ann": round(nh_a / nh0_a, 4) if nh0_a > 1e-6 else None,
                "Wadd_ann": round(w_a, 4), "Wplane_ann": round(wp_a, 4),
                "Gamma_X_bpq": round(float(np.sum(thX_bp) / g2["area_nm2"]), 4),
                "Gamma_H_bpq": round(float(np.sum(thH_bp) / g2["area_nm2"]), 4),
                "bpq_conv": bool(ok_bp),
            })

    # Critical threshold Omega_XH sensitivity curves for B and C on the 5 RGS-embrittled GBs
    # Sweep Omega_XH in {0.00, +0.02, +0.04, +0.06, +0.08, +0.12} eV at c_H = 10 appm (300 K)
    # Uses the exact unrounded muX_grid from gb_curves so quenched X configs are bit-for-bit
    # identical across every Omega_XH, and reuses steric (0.00) and nominal directly.
    thresh_omega_curves = {}
    if gb != "S5_RA001_S310":
        omega_grid_thresh = [0.00, 0.02, 0.04, 0.06, 0.08, 0.12]
        for el in ["B", "C"]:
            esegs_X = [s["Eseg_eV"] for s in ginfo["sites"][el]]
            e_min_X = min(esegs_X)
            muX_hi = min(-0.05, e_min_X + 1.45)
            muX_grid_exact = np.linspace(e_min_X - 0.30, muX_hi, 9).tolist()
            thresh_omega_curves[el] = {}
            for om_val in omega_grid_thresh:
                om_key = f"{om_val:.2f}"
                if abs(om_val) < 1e-9:
                    src = gb_curves[el]["steric"]
                    thresh_omega_curves[el][om_key] = [
                        {
                            "mu_X_eV": pt["mu_X_eV"],
                            "Gamma_X_mean": pt["Gamma_X_mean"],
                            "Gamma_H_10appm": pt["by_muH"][1]["Gamma_H_mean"],
                            "Wadd_10appm": pt["by_muH"][1]["Wadd_mean_Jm2"],
                            "Wplane_10appm": pt["by_muH"][1]["Wplane_mean_Jm2"],
                            "Wplane_se_10appm": pt["by_muH"][1]["Wplane_se_Jm2"],
                        }
                        for pt in src
                    ]
                elif abs(om_val - OMEGA_XH_NOMINAL[el]) < 1e-9:
                    src = gb_curves[el]["nominal"]
                    thresh_omega_curves[el][om_key] = [
                        {
                            "mu_X_eV": pt["mu_X_eV"],
                            "Gamma_X_mean": pt["Gamma_X_mean"],
                            "Gamma_H_10appm": pt["by_muH"][1]["Gamma_H_mean"],
                            "Wadd_10appm": pt["by_muH"][1]["Wadd_mean_Jm2"],
                            "Wplane_10appm": pt["by_muH"][1]["Wplane_mean_Jm2"],
                            "Wplane_se_10appm": pt["by_muH"][1]["Wplane_se_Jm2"],
                        }
                        for pt in src
                    ]
                else:
                    g_om = build_supercell_graph(ginfo, el, L_prod, L_prod, omega_XH=om_val)
                    pts_om = []
                    for idx_m, muX in enumerate(muX_grid_exact):
                        r_pt = run_quenched_point(
                            g_om, muX, T_X, [muH_10], T_H,
                            n_cfg=8, x_eq_sweeps=1000, x_decorr_sweeps=150,
                            h_eq_sweeps=300, h_meas_sweeps=900, h_stride=10,
                            base_seed=2000 + 100 * SOLUTES.index(el) + 17 * idx_m
                        )
                        m0 = r_pt["by_muH"][0]
                        pts_om.append({
                            "mu_X_eV": round(muX, 4),
                            "Gamma_X_mean": r_pt["Gamma_X_mean"],
                            "Gamma_H_10appm": m0["Gamma_H_mean"],
                            "Wadd_10appm": m0["Wadd_mean_Jm2"],
                            "Wplane_10appm": m0["Wplane_mean_Jm2"],
                            "Wplane_se_10appm": m0["Wplane_se_Jm2"],
                        })
                    thresh_omega_curves[el][om_key] = pts_om

    # Like-for-like Hachet et al. (2025) comparison at reported APT excesses:
    #   - PAGB B excess 3.3 (LC+B, 800 K)
    #   - Martensite-boundary C excess 9.0 (untempered LC+B, checked at both 433 K and 800 K)
    #     and 14.0 (tempered LC+B+LTT, 433 K), reported as 9.00 and 13.91 at% nm^-2 in Fig. 2i.
    hachet_rows = []
    p10_0 = pure_H_gb["points"][3]
    p50_0 = pure_H_gb["points"][4]
    for el, T_seg, targets in [("B", 800.0, [3.3]), ("C", 433.0, [9.0, 14.0]), ("C", 800.0, [9.0])]:
        g = build_supercell_graph(ginfo, el, L_prod, L_prod, omega_XH=OMEGA_XH_NOMINAL[el])
        g_st = build_supercell_graph(ginfo, el, L_prod, L_prod, omega_XH=0.0)
        esegs_X = [s["Eseg_eV"] for s in ginfo["sites"][el]]
        for targ in targets:
            lo, hi = min(esegs_X) - 0.5, -0.02
            best_mu = hi
            for _ in range(11):
                mid_mu = 0.5 * (lo + hi)
                # Quenched-X bisection does not depend on H; evaluate X only with n_cfg=16
                r_try = run_quenched_point(g, mid_mu, T_seg, [], T_H,
                                           n_cfg=16, x_eq_sweeps=1000, x_decorr_sweeps=150,
                                           base_seed=8100)
                if r_try["Gamma_X_mean"] < targ:
                    lo = mid_mu
                else:
                    hi = mid_mu
                best_mu = mid_mu
            r_nom = run_quenched_point(g, best_mu, T_seg, muH_prod, T_H,
                                       n_cfg=12, x_eq_sweeps=1200, x_decorr_sweeps=200,
                                       h_eq_sweeps=400, h_meas_sweeps=1200, base_seed=8200)
            r_st = run_quenched_point(g_st, best_mu, T_seg, muH_prod, T_H,
                                      n_cfg=12, x_eq_sweeps=1200, x_decorr_sweeps=200,
                                      h_eq_sweeps=400, h_meas_sweeps=1200, base_seed=8200)
            hachet_rows.append({
                "GB": gb, "X": el, "T_seg_K": T_seg, "target_Gamma_X": targ,
                "mu_X_eV": round(best_mu, 4),
                "Gamma_X_achieved": round(r_nom["Gamma_X_mean"], 3),
                "R_H_10appm_steric": round(r_st["by_muH"][1]["Gamma_H_mean"] / p10_0["Gamma_H_mean"], 4) if p10_0["Gamma_H_mean"] > 1e-6 else None,
                "R_H_10appm_nominal": round(r_nom["by_muH"][1]["Gamma_H_mean"] / p10_0["Gamma_H_mean"], 4) if p10_0["Gamma_H_mean"] > 1e-6 else None,
                "R_H_50appm_steric": round(r_st["by_muH"][2]["Gamma_H_mean"] / p50_0["Gamma_H_mean"], 4) if p50_0["Gamma_H_mean"] > 1e-6 else None,
                "R_H_50appm_nominal": round(r_nom["by_muH"][2]["Gamma_H_mean"] / p50_0["Gamma_H_mean"], 4) if p50_0["Gamma_H_mean"] > 1e-6 else None,
                "Wadd_10appm_steric": round(r_st["by_muH"][1]["Wadd_mean_Jm2"], 3),
                "Wplane_10appm_steric": round(r_st["by_muH"][1]["Wplane_mean_Jm2"], 3),
                "Wadd_10appm_nominal": round(r_nom["by_muH"][1]["Wadd_mean_Jm2"], 3),
                "Wplane_10appm_nominal": round(r_nom["by_muH"][1]["Wplane_mean_Jm2"], 3),
                "W0_pure_GB": ginfo["Wsep0_min_Jm2"],
                "W_pureH_10appm_plane": round(p10_0["Wplane_mean_Jm2"], 3),
            })

    print(f"  [worker] Completed {gb} in {time.time() - t_gb:.1f}s", flush=True)
    return gb, gb_curves, omega_rows, ann_rows, hachet_rows, thresh_omega_curves


def run_full_production(db, L_prod=4):
    """
    Full 6-GB x 6-solute production matrix:
      1. Pure-H baselines across c_H in {0.01, 0.1, 1, 10, 50, 100} appm at 300 K
      2. Quenched-X (T_X=800 K) + Annealed-H (T_H=300 K, c_H in {1, 10, 50} appm) across
         10 coverage levels per (GB, X), for BOTH steric-only (Omega_XH=0) and nominal Omega_XH
      3. Pair-interaction sensitivity sweep Omega_XH in {-0.10, 0.00, +0.06, +0.12, +0.20} eV,
         plus exclusion-radius sensitivity (r_excl +/- 0.20 A) and r_cut in {2.8, 3.2, 3.6} A
      4. Simultaneous equilibrium (T=400 K, 600 K) comparison on all 36 (GB, X) pairs
      5. Hachet 2025 benchmark (Gamma_B = 3.3 nm^-2, Gamma_C = 9-14 nm^-2 at T_LTT=433 K)
         and Subramanyam 2019 Sigma5(310) C+H benchmark
    """
    t0 = time.time()
    T_X = 800.0
    T_H = 300.0
    r_bulk_map = db["metadata"]["bulk_site_multiplicities"]

    # 1. Pure-H baselines across all 6 GBs
    cH_grid = [0.01, 0.1, 1.0, 10.0, 50.0, 100.0]
    muH_grid = [mu_from_bulk_x(c * 1e-6, 6, T_H) for c in cH_grid]
    pure_H_baselines = {}
    print("\n=== Production Part 1: Pure-H Baselines (300 K, L=%d) ===" % L_prod)
    for gb in GB_ORDER:
        ginfo = db["grain_boundaries"][gb]
        g = build_supercell_graph(ginfo, "B", L_prod, L_prod, omega_XH=0.0)
        res = run_quenched_point(
            g, None, T_X, muH_grid, T_H,
            n_cfg=12, h_eq_sweeps=800, h_meas_sweeps=2400, h_stride=10, base_seed=101
        )
        pure_H_baselines[gb] = {
            "Wsep0_min_Jm2": ginfo["Wsep0_min_Jm2"],
            "gamma_GB_Jm2": ginfo["gamma_GB_Jm2"],
            "area_nm2_unit": ginfo["area_nm2"],
            "cH_appm": cH_grid,
            "points": res["by_muH"],
        }
        p10 = res["by_muH"][3]  # 10 appm
        p50 = res["by_muH"][4]  # 50 appm
        print(f"  {gb:16s} W0={ginfo['Wsep0_min_Jm2']:.2f} | "
              f"10 appm: GH={p10['Gamma_H_mean']:5.2f} nm-2, Wadd={p10['Wadd_mean_Jm2']:.2f}, Wpl={p10['Wplane_mean_Jm2']:.2f}, E_occ={p10['E_H_occ_mean_eV']:.3f} | "
              f"50 appm: GH={p50['Gamma_H_mean']:5.2f} nm-2, Wadd={p50['Wadd_mean_Jm2']:.2f}, Wpl={p50['Wplane_mean_Jm2']:.2f}")

    # 2. Parallel 2-worker execution of all 6 GBs (36-pair quenched curves + omega sweep + annealed + Hachet comparison)
    print(f"\n=== Production Part 2-3: 6 GBs x 6 Solutes (2 workers, L={L_prod}) ===", flush=True)
    quenched_curves = {}
    sensitivity = {
        "omega_sweep": [],
        "threshold_omega_curves": {},
        "radius_sweep": [],
        "hachet_2025_benchmark": [],
        "annealed_vs_quenched": [],
    }
    tasks = [
        (gb, db["grain_boundaries"][gb], r_bulk_map, L_prod, T_X, T_H, pure_H_baselines[gb])
        for gb in GB_ORDER
    ]
    with ProcessPoolExecutor(max_workers=2) as pool:
        for gb, gb_curves, om_rows, ann_rows, hach_rows, th_om in pool.map(_worker_gb_production, tasks):
            quenched_curves[gb] = gb_curves
            sensitivity["omega_sweep"].extend(om_rows)
            sensitivity["annealed_vs_quenched"].extend(ann_rows)
            sensitivity["hachet_2025_benchmark"].extend(hach_rows)
            if th_om:
                sensitivity["threshold_omega_curves"][gb] = th_om

    # 3b. Exclusion radius & r_cut sensitivity on Sigma5(210) (B, C, P, S) and Sigma9(2-21) (B, P)
    muH_10 = mu_from_bulk_x(10e-6, 6, T_H)
    geom_variants = [
        ("nominal", {}),
        ("r_excl_minus0.2", {"r_excl_HH": 1.90, "r_excl_XX": 2.00, "r_excl_XH_ii": 1.80, "r_excl_XH_si": 1.20}),
        ("r_excl_plus0.2", {"r_excl_HH": 2.30, "r_excl_XX": 2.40, "r_excl_XH_ii": 2.20, "r_excl_XH_si": 1.60}),
        ("r_cut_2.8", {"r_cut": 2.80}),
        ("r_cut_3.6", {"r_cut": 3.60}),
    ]
    for gb, el_list in [("S5_RA001_S210", ["B", "C", "P", "S"]), ("S9_RA110_S2_21", ["B", "P"])]:
        ginfo = db["grain_boundaries"][gb]
        for el in el_list:
            muX_mid = quenched_curves[gb][el]["muX_grid_eV"][4]
            for vname, vp in geom_variants:
                g0 = build_supercell_graph(ginfo, el, L_prod, L_prod, omega_XH=OMEGA_XH_NOMINAL[el], params=vp)
                r_pure = run_quenched_point(g0, None, T_X, [muH_10], T_H, n_cfg=6, h_eq_sweeps=300, h_meas_sweeps=900, base_seed=6100)
                r_co = run_quenched_point(g0, muX_mid, T_X, [muH_10], T_H, n_cfg=8, x_eq_sweeps=1000, x_decorr_sweeps=150, h_eq_sweeps=300, h_meas_sweeps=900, base_seed=6200)
                gH0_v = r_pure["by_muH"][0]["Gamma_H_mean"]
                r0 = r_co["by_muH"][0]
                sensitivity["radius_sweep"].append({
                    "GB": gb, "X": el, "variant": vname,
                    "Gamma_H0": round(gH0_v, 4),
                    "Gamma_X": round(r_co["Gamma_X_mean"], 4),
                    "Gamma_H": round(r0["Gamma_H_mean"], 4),
                    "R_H": round(r0["Gamma_H_mean"] / gH0_v, 4) if gH0_v > 1e-6 else None,
                    "Wadd": round(r0["Wadd_mean_Jm2"], 4),
                    "Wplane": round(r0["Wplane_mean_Jm2"], 4),
                    "dWadd_vs_pureH": round(r0["Wadd_mean_Jm2"] - r_pure["by_muH"][0]["Wadd_mean_Jm2"], 4),
                })

    print(f"Full production matrix finished in {time.time() - t0:.1f}s", flush=True)
    return {
        "L_prod": L_prod,
        "T_X_K": T_X,
        "T_H_K": T_H,
        "omega_XH_nominal": OMEGA_XH_NOMINAL,
        "default_params": DEFAULT_PARAMS,
        "pure_H_baselines": pure_H_baselines,
        "quenched_curves": quenched_curves,
        "sensitivity": sensitivity,
    }


def _find_crossing_dense(gxs, ws, W0):
    """Linear-interpolation crossing where Wplane >= W0, plus max Wplane and coverage at max."""
    order = np.argsort(gxs)
    gxs_s = [gxs[i] for i in order]
    ws_s = [ws[i] for i in order]
    imax = int(np.argmax(ws_s))
    for i in range(1, len(gxs_s)):
        if ws_s[i] >= W0:
            dw = ws_s[i] - ws_s[i - 1]
            frac = (W0 - ws_s[i - 1]) / dw if abs(dw) > 1e-12 else 1.0
            return round(gxs_s[i - 1] + frac * (gxs_s[i] - gxs_s[i - 1]), 3), round(ws_s[imax], 4), round(gxs_s[imax], 2), imax
    return None, round(ws_s[imax], 4), round(gxs_s[imax], 2), imax


def _worker_dense_audit(args_tuple):
    """Per-GB worker for 25-point (n_cfg=16) B/C threshold audit and +0.20 eV N/O/P/S check."""
    gb, ginfo, pure_H_w10, L_prod = args_tuple
    t0 = time.time()
    T_X, T_H = 800.0, 300.0
    muH_10 = mu_from_bulk_x(10e-6, 6, T_H)
    W0 = ginfo["Wsep0_min_Jm2"]
    out = {"GB": gb, "display": ginfo["display_name"], "W0_Jm2": W0, "BC_dense_25pt": {}, "NOPS_omega_020": {}}

    for el in ["B", "C"]:
        esegs_X = [s["Eseg_eV"] for s in ginfo["sites"][el]]
        e_min = min(esegs_X)
        mu_hi = min(-0.05, e_min + 1.45)
        mu_grid = np.linspace(e_min - 0.30, mu_hi, 25).tolist()
        out["BC_dense_25pt"][el] = {}
        for mode, om in [("steric", 0.0), ("nominal", OMEGA_XH_NOMINAL[el])]:
            g = build_supercell_graph(ginfo, el, L_prod, L_prod, omega_XH=om)
            gxs, ws, wses = [0.0], [pure_H_w10], [0.0]
            for idx, muX in enumerate(mu_grid):
                r = run_quenched_point(
                    g, muX, T_X, [muH_10], T_H,
                    n_cfg=16, x_eq_sweeps=1000, x_decorr_sweeps=150,
                    h_eq_sweeps=300, h_meas_sweeps=900, h_stride=10,
                    base_seed=90000 + 1000 * SOLUTES.index(el) + 19 * idx
                )
                gxs.append(r["Gamma_X_mean"])
                ws.append(r["by_muH"][0]["Wplane_mean_Jm2"])
                wses.append(r["by_muH"][0]["Wplane_se_Jm2"])
            order = np.argsort(gxs)
            wses_s = [wses[i] for i in order]
            gs, wmax, gmax, imax = _find_crossing_dense(gxs, ws, W0)
            out["BC_dense_25pt"][el][mode] = {
                "Gamma_X_star_pl": gs,
                "Wpl_max_Jm2": wmax,
                "Wpl_max_se_Jm2": round(wses_s[imax], 4),
                "gap_to_W0_Jm2": round(wmax - W0, 4),
                "Gamma_X_at_max": gmax,
            }

    for el in ["N", "O", "P", "S"]:
        esegs_X = [s["Eseg_eV"] for s in ginfo["sites"][el]]
        e_min = min(esegs_X)
        mu_hi = min(-0.05, e_min + 1.45)
        mu_grid = np.linspace(e_min - 0.30, mu_hi, 9).tolist()
        g = build_supercell_graph(ginfo, el, L_prod, L_prod, omega_XH=0.20)
        gxs, ws = [0.0], [pure_H_w10]
        for idx, muX in enumerate(mu_grid):
            r = run_quenched_point(
                g, muX, T_X, [muH_10], T_H,
                n_cfg=8, x_eq_sweeps=1000, x_decorr_sweeps=150,
                h_eq_sweeps=300, h_meas_sweeps=900, h_stride=10,
                base_seed=2000 + 100 * SOLUTES.index(el) + 17 * idx
            )
            gxs.append(r["Gamma_X_mean"])
            ws.append(r["by_muH"][0]["Wplane_mean_Jm2"])
        gs, wmax, _, _ = _find_crossing_dense(gxs, ws, W0)
        out["NOPS_omega_020"][el] = {
            "Gamma_X_star_pl": gs,
            "Wpl_max_Jm2": wmax,
            "gap_to_W0_Jm2": round(wmax - W0, 4),
        }

    print(f"  [audit worker] Completed {gb} in {time.time() - t0:.1f}s", flush=True)
    return out


def run_threshold_audit(db, L_prod=4):
    """
    Focused ~3.5-min reproducibility audit:
      1. 25-point mu_X grid (n_cfg=16) check of B and C Gamma_X* on the 5 RGS-embrittled GBs.
      2. Full coverage curves for N, O, P, S at strong repulsion Omega_XH = +0.20 eV.
      3. High-fugacity (c_H = 100 appm) check at exact Hachet benchmark mu_X points (if coseg_results.json exists).
    """
    t0 = time.time()
    T_H = 300.0
    res_path = os.path.join(SCRIPT_DIR, "coseg_results.json")
    if os.path.isfile(res_path):
        with open(res_path) as f:
            res_prod = json.load(f)["production"]
        pureH = res_prod["pure_H_baselines"]
        hach_rows = res_prod["sensitivity"]["hachet_2025_benchmark"]
    else:
        pureH = {}
        muH_10 = mu_from_bulk_x(10e-6, 6, T_H)
        for gb in GB_ORDER:
            g = build_supercell_graph(db["grain_boundaries"][gb], "B", L_prod, L_prod, omega_XH=0.0)
            r = run_quenched_point(g, None, 800.0, [muH_10], T_H, n_cfg=12, h_eq_sweeps=800, h_meas_sweeps=2400, base_seed=101)
            pureH[gb] = {"points": [None, None, None, r["by_muH"][0]]}
        hach_rows = []

    gb5 = [gb for gb in GB_ORDER if gb != "S5_RA001_S310"]
    tasks = [(gb, db["grain_boundaries"][gb], pureH[gb]["points"][3]["Wplane_mean_Jm2"], L_prod) for gb in gb5]
    gb_audits = []
    with ProcessPoolExecutor(max_workers=2) as pool:
        for row in pool.map(_worker_dense_audit, tasks):
            gb_audits.append(row)

    hachet_100appm = []
    if hach_rows and len(pureH[GB_ORDER[0]]["points"]) >= 6:
        muH_100 = mu_from_bulk_x(100e-6, 6, T_H)
        seen = []
        for r in hach_rows:
            key = (r["X"], r["T_seg_K"], r["target_Gamma_X"])
            if key not in seen:
                seen.append(key)
        for el, T_seg, targ in seen:
            om_nom = OMEGA_XH_NOMINAL[el]
            rh_st_l, rh_nm_l = [], []
            for row in [r for r in hach_rows if (r["X"], r["T_seg_K"], r["target_Gamma_X"]) == (el, T_seg, targ)]:
                gb = row["GB"]
                ginfo = db["grain_boundaries"][gb]
                muX = row["mu_X_eV"]
                gH0_100 = pureH[gb]["points"][5]["Gamma_H_mean"]
                g_nm = build_supercell_graph(ginfo, el, L_prod, L_prod, omega_XH=om_nom)
                g_st = build_supercell_graph(ginfo, el, L_prod, L_prod, omega_XH=0.0)
                r_nm = run_quenched_point(g_nm, muX, T_seg, [muH_100], T_H,
                                          n_cfg=12, x_eq_sweeps=1200, x_decorr_sweeps=200,
                                          h_eq_sweeps=400, h_meas_sweeps=1200, base_seed=8200)
                r_st = run_quenched_point(g_st, muX, T_seg, [muH_100], T_H,
                                          n_cfg=12, x_eq_sweeps=1200, x_decorr_sweeps=200,
                                          h_eq_sweeps=400, h_meas_sweeps=1200, base_seed=8200)
                rh_st_l.append(r_st["by_muH"][0]["Gamma_H_mean"] / gH0_100)
                rh_nm_l.append(r_nm["by_muH"][0]["Gamma_H_mean"] / gH0_100)
            hachet_100appm.append({
                "X": el, "T_seg_K": T_seg, "target_Gamma_X": targ,
                "mean_R_H_100appm_steric": round(float(np.mean(rh_st_l)), 4),
                "mean_R_H_100appm_nominal": round(float(np.mean(rh_nm_l)), 4),
            })

    rcut_threshold_check = []
    T_X = 800.0
    muH_10 = mu_from_bulk_x(10e-6, 6, T_H)
    for gb, el in [
        ("S3_RA110_S1_12", "B"),
        ("S5_RA001_S210", "B"),
        ("S5_RA001_S210", "C"),
        ("S9_RA110_S2_21", "B"),
        ("S9_RA110_S2_21", "C"),
    ]:
        ginfo = db["grain_boundaries"][gb]
        W0 = ginfo["Wsep0_min_Jm2"]
        esegs_X = [s["Eseg_eV"] for s in ginfo["sites"][el]]
        e_min = min(esegs_X)
        mu_grid = np.linspace(e_min - 0.30, min(-0.05, e_min + 1.45), 9).tolist()
        om = OMEGA_XH_NOMINAL[el]
        by_rc = {}
        for rc in [2.8, 3.2, 3.6]:
            g_rc = build_supercell_graph(ginfo, el, L_prod, L_prod, omega_XH=om, params={"r_cut": rc})
            rp = run_quenched_point(g_rc, None, T_X, [muH_10], T_H, n_cfg=12, h_eq_sweeps=800, h_meas_sweeps=2400, base_seed=101)
            gxs, ws = [0.0], [rp["by_muH"][0]["Wplane_mean_Jm2"]]
            for idx, muX in enumerate(mu_grid):
                r = run_quenched_point(
                    g_rc, muX, T_X, [muH_10], T_H,
                    n_cfg=8, x_eq_sweeps=1000, x_decorr_sweeps=150,
                    h_eq_sweeps=300, h_meas_sweeps=900, h_stride=10,
                    base_seed=2000 + 100 * SOLUTES.index(el) + 17 * idx
                )
                gxs.append(r["Gamma_X_mean"])
                ws.append(r["by_muH"][0]["Wplane_mean_Jm2"])
            gs, wmax, _, _ = _find_crossing_dense(gxs, ws, W0)
            by_rc[f"{rc:.1f}"] = {"Gamma_X_star_pl": gs, "Wpl_max_Jm2": wmax, "gap_to_W0_Jm2": round(wmax - W0, 4)}
        rcut_threshold_check.append({"GB": gb, "display": ginfo["display_name"], "X": el, "omega_XH": om, "W0_Jm2": W0, "by_rcut_A": by_rc})

    # L=6 finite-size check on the two critical steric-vs-nominal peaks (Sigma3(1-12) B & Sigma5(210) C)
    l6_peak_check = []
    for gb, el, muX, om_list in [
        ("S3_RA110_S1_12", "B", -0.178, [0.00, 0.12]),
        ("S5_RA001_S210", "C", -0.501, [0.00, 0.06]),
    ]:
        ginfo = db["grain_boundaries"][gb]
        W0 = ginfo["Wsep0_min_Jm2"]
        for om in om_list:
            for L_chk in [4, 6]:
                g_l = build_supercell_graph(ginfo, el, L_chk, L_chk, omega_XH=om)
                r_l = run_quenched_point(
                    g_l, muX, T_X, [muH_10], T_H,
                    n_cfg=12, x_eq_sweeps=1000, x_decorr_sweeps=150,
                    h_eq_sweeps=300, h_meas_sweeps=900, base_seed=7777
                )
                m0 = r_l["by_muH"][0]
                l6_peak_check.append({
                    "GB": gb, "display": ginfo["display_name"], "X": el,
                    "mu_X_eV": muX, "omega_XH": om, "L": L_chk, "N_sites": g_l["N"],
                    "Gamma_X": round(r_l["Gamma_X_mean"], 3),
                    "Gamma_H": round(m0["Gamma_H_mean"], 3),
                    "Wpl_Jm2": round(m0["Wplane_mean_Jm2"], 4),
                    "Wpl_se_Jm2": round(m0["Wplane_se_Jm2"], 4),
                    "W0_Jm2": W0,
                    "gap_to_W0_Jm2": round(m0["Wplane_mean_Jm2"] - W0, 4),
                })

    print(f"Threshold, r_cut, L=6 peak & high-fugacity audit finished in {time.time() - t0:.1f}s", flush=True)
    return {
        "L_prod": L_prod,
        "gb_threshold_audit": gb_audits,
        "rcut_threshold_check": rcut_threshold_check,
        "l6_critical_peak_check": l6_peak_check,
        "hachet_100appm_check": hachet_100appm,
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mode", choices=["validate", "full", "audit"], default="validate")
    parser.add_argument("--L", type=int, default=4)
    args = parser.parse_args()

    with open(os.path.join(SCRIPT_DIR, "gb_site_graphs.json")) as f:
        db = json.load(f)

    if args.mode == "audit":
        print("=== Dense 25-point Threshold, +0.20 eV N/O/P/S, and 100 appm Hachet Audit ===")
        aud = run_threshold_audit(db, L_prod=args.L)
        out_aud = os.path.join(SCRIPT_DIR, "threshold_audit.json")
        with open(out_aud, "w") as f:
            json.dump(aud, f, indent=2)
        print(f"Saved {out_aud}: {os.path.getsize(out_aud)/1024:.1f} KB")
        return

    print("=== 1. Exact 16-site Partition Function & Limiting-Case Validation ===")
    val = validate_exact_enumeration(db["grain_boundaries"]["S5_RA001_S210"])
    print(json.dumps(val, indent=2))
    for k in ["annealed_16site", "quenched_16site", "limit_mclean"]:
        d = val[k]
        assert abs(d["exact_NX"] - d["gcmc_NX"]) < 3.0 * max(d["gcmc_NX_se"], 2e-3), f"{k} NX mismatch!"
        assert abs(d["exact_NH"] - d["gcmc_NH"]) < 3.0 * max(d["gcmc_NH_se"], 2e-3), f"{k} NH mismatch!"
        assert abs(d["exact_Wadd"] - d["gcmc_Wadd"]) < 3.0 * max(d["gcmc_Wadd_se"], 2e-3), f"{k} Wadd mismatch!"
    assert val["limit_mclean"]["bpq_err_NX"] < 1e-9 and val["limit_mclean"]["bpq_err_NH"] < 1e-9, "McLean BPQ limit mismatch!"
    assert val["limit_pure_H"]["gcmc_NX"] == 0.0 and abs(val["limit_pure_H"]["exact_NH"] - val["limit_pure_H"]["gcmc_NH"]) < 3.0 * max(val["limit_pure_H"]["gcmc_NH_se"], 2e-3)
    assert val["limit_pure_X"]["gcmc_NH"] == 0.0 and abs(val["limit_pure_X"]["exact_NX"] - val["limit_pure_X"]["gcmc_NX"]) < 3.0 * max(val["limit_pure_X"]["gcmc_NX_se"], 2e-3)
    print("PASS: Annealed, quenched, McLean, pure-H, and pure-X exact validations all passed!")

    print("\n=== 2. Convergence Study (L=2,4,6,8; sweeps; BPQ vs GCMC) ===")
    conv = run_convergence_study(db)
    for row in conv:
        wpl = f"{row['Wplane']:6.3f}" if row["Wplane"] is not None else "   N/A"
        print(f"  {row['test']:12s} {row['GB']:16s} {row['X']} L={row['L']} N={row['N_sites']:4d} sw={row['h_sweeps']:5d} cfg={row['n_cfg']:2d} | "
              f"GX={row['Gamma_X']:6.3f}+/-{row['Gamma_X_se']:.3f} GH={row['Gamma_H']:6.3f}+/-{row['Gamma_H_se']:.3f} "
              f"Wadd={row['Wadd']:6.3f}+/-{row['Wadd_se']:.3f} Wpl={wpl}")

    if args.mode == "validate":
        print("\nValidation mode complete (no production file overwritten).")
        return

    prod = run_full_production(db, L_prod=args.L)
    out_all = {"exact_enum": val, "convergence": conv, "production": prod}
    out_path = os.path.join(SCRIPT_DIR, "coseg_results.json")
    with open(out_path, "w") as f:
        json.dump(out_all, f, indent=2)
    print(f"\nSaved {out_path}: {os.path.getsize(out_path)/1024:.1f} KB")


if __name__ == "__main__":
    main()

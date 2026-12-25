#!/usr/bin/env python3
"""Lean, complete benchmark & verification suite for PC-006980:
Primitive-cell second-order Sternheimer DFPT2 vs exact BvK supercell FD
across nonpolar semiconductor (diamond), polar insulator (LiF), and semimetal (graphite).

Usage (respecting 2-core cap):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    python3 -u submission/PC-006980/run_all.py
"""
from __future__ import annotations

import json
import math
import os
import time
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy.linalg import eigh

from pw_dfpt2 import (
    ANG_TO_BOHR,
    HA_TO_CM1,
    HA_TO_EV,
    PWCrystal,
    build_g2_from_cart,
    build_sc_reference,
    fast_displaced_sc_v,
    make_wave_disps,
    merge_disps,
    supercell_matrix_element_V,
    wrap_q_frac,
    wrap_q_sym,
)

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
N_THREADS = 2


def make_diamond(kmesh=(2, 2, 2), ecut_ry=30.0) -> PWCrystal:
    a0 = 3.567 * ANG_TO_BOHR
    a = 0.5 * a0 * np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]], dtype=float)
    atoms = [("C", (0.0, 0.0, 0.0)), ("C", (0.25, 0.25, 0.25))]
    return PWCrystal(a, atoms, [12.011, 12.011], kmesh=kmesh, ecut_ry=ecut_ry, pseudo="gth-pade", sigma_ha=0.0, n_threads=N_THREADS)


def make_lif(kmesh=(2, 2, 2), ecut_ry=30.0) -> PWCrystal:
    a0 = 4.03 * ANG_TO_BOHR
    a = 0.5 * a0 * np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]], dtype=float)
    atoms = [("Li", (0.0, 0.0, 0.0)), ("F", (0.5, 0.5, 0.5))]
    return PWCrystal(a, atoms, [6.941, 18.9984], kmesh=kmesh, ecut_ry=ecut_ry, pseudo="gth-pade", sigma_ha=0.0, n_threads=N_THREADS)


def make_graphite(kmesh=(2, 2, 1), ecut_ry=30.0, sigma_ha=0.015) -> PWCrystal:
    a0 = 2.461 * ANG_TO_BOHR
    c0 = 6.708 * ANG_TO_BOHR
    a = np.array([
        [a0, 0.0, 0.0],
        [-0.5 * a0, 0.5 * math.sqrt(3.0) * a0, 0.0],
        [0.0, 0.0, c0],
    ], dtype=float)
    atoms = [
        ("C", (0.0, 0.0, 0.0)),
        ("C", (1.0 / 3.0, 2.0 / 3.0, 0.0)),
        ("C", (0.0, 0.0, 0.5)),
        ("C", (2.0 / 3.0, 1.0 / 3.0, 0.5)),
    ]
    return PWCrystal(a, atoms, [12.011] * 4, kmesh=kmesh, ecut_ry=ecut_ry, pseudo="gth-pade", sigma_ha=sigma_ha, n_threads=N_THREADS)


def k_to_idx(uc: PWCrystal, k_frac: np.ndarray) -> int:
    N = np.array(uc.kmesh, dtype=int)
    kf = wrap_q_frac(k_frac)
    t = tuple((np.round(kf * N).astype(int) % N).tolist())
    return uc.k_index_map[t]


def fd_monochromatic_d2(
    uc: PWCrystal,
    sc_ref: Dict,
    N: Tuple[int, int, int],
    ia1: int, a1: int, q1: np.ndarray,
    ia2: int, a2: int, q2: np.ndarray,
    k_frac: np.ndarray,
    nbnd: int,
    delta: float = 0.01,
    sc_cache: Optional[Dict] = None,
) -> Tuple[np.ndarray, Dict]:
    if sc_cache is None:
        sc_cache = {}
    q1w, q2w = wrap_q_sym(q1), wrap_q_sym(q2)
    ik0 = k_to_idx(uc, k_frac)
    ik12 = k_to_idx(uc, k_frac + q1w + q2w)
    psi_l = sc_ref["psi_all"][ik12][:, :nbnd]
    psi_r = sc_ref["psi_all"][ik0][:, :nbnd]

    def get_M(key, disps):
        if key not in sc_cache:
            if not disps:
                sc_cache[key] = (sc_ref["sc"], sc_ref["v0"])
            else:
                t0 = time.time()
                scd, vd, info = fast_displaced_sc_v(uc, sc_ref, disps, tol=1e-9, eig_tol=1e-10)
                print(f"    [sc #{len(sc_cache)+1:2d}] it={info['it']:2d} err={info['err']:.1e} t={time.time()-t0:.1f}s")
                sc_cache[key] = (scd, vd)
        scd, vd = sc_cache[key]
        return supercell_matrix_element_V(scd, vd, psi_l, psi_r)

    def dkey(ia, al, q, mode, mult):
        return (ia, al, tuple(np.round(q, 8).tolist()), mode, round(mult, 8))

    def eval_pair(m1, m2):
        u1 = make_wave_disps(uc, N, ia1, a1, q1w, delta, mode=m1)
        u2 = make_wave_disps(uc, N, ia2, a2, q2w, delta, mode=m2)
        if not u1 or not u2:
            return np.zeros((nbnd, nbnd), dtype=complex)
        d1d = {(i, a): v for i, a, v in u1}
        d2d = {(i, a): v for i, a, v in u2}
        if set(d1d) == set(d2d) and all(abs(d1d[k] - d2d[k]) < 1e-14 for k in d1d):
            M0 = get_M((), [])
            Mp = get_M((dkey(ia1, a1, q1w, m1, +1.0),), u1)
            Mm = get_M((dkey(ia1, a1, q1w, m1, -1.0),), [(i, a, -v) for i, a, v in u1])
            return (Mp + Mm - 2.0 * M0) / (delta * delta)
        if set(d1d) == set(d2d) and all(abs(d1d[k] + d2d[k]) < 1e-14 for k in d1d):
            M0 = get_M((), [])
            Mp = get_M((dkey(ia1, a1, q1w, m1, +1.0),), u1)
            Mm = get_M((dkey(ia1, a1, q1w, m1, -1.0),), [(i, a, -v) for i, a, v in u1])
            return -(Mp + Mm - 2.0 * M0) / (delta * delta)

        def peval(s1, s2):
            key = tuple(sorted([dkey(ia1, a1, q1w, m1, s1), dkey(ia2, a2, q2w, m2, s2)]))
            dl = merge_disps([(i, a, s1 * v) for i, a, v in u1], [(i, a, s2 * v) for i, a, v in u2])
            return get_M(key, dl)

        return (peval(+1, +1) + peval(-1, -1) - peval(+1, -1) - peval(-1, +1)) / (4.0 * delta * delta)

    has_s1 = len(make_wave_disps(uc, N, ia1, a1, q1w, 1.0, mode="sin")) > 0
    has_s2 = len(make_wave_disps(uc, N, ia2, a2, q2w, 1.0, mode="sin")) > 0
    cc = eval_pair("cos", "cos")
    ss = eval_pair("sin", "sin") if (has_s1 and has_s2) else 0.0
    cs = eval_pair("cos", "sin") if has_s2 else 0.0
    sc_m = eval_pair("sin", "cos") if has_s1 else 0.0
    return (cc - ss) + 1j * (cs + sc_m), sc_cache


def err_stats(a: np.ndarray, b: np.ndarray) -> Dict[str, float]:
    diff = a - b
    maxe = float(np.max(np.abs(diff)))
    mae = float(np.mean(np.abs(diff)))
    maxref = float(np.max(np.abs(b)))
    mask = np.abs(b) > 1e-3 * max(maxref, 1e-12)
    mare = float(np.mean(np.abs(diff[mask]) / np.abs(b[mask]))) if np.any(mask) else 0.0
    return {
        "max_abs_Ha": maxe,
        "mae_Ha": mae,
        "max_abs_meV": maxe * HA_TO_EV * 1e3,
        "mae_meV": mae * HA_TO_EV * 1e3,
        "max_ref_Ha": maxref,
        "rel_max": maxe / max(maxref, 1e-16),
        "mare": mare,
    }


def save_json(name: str, data: Dict):
    p = os.path.join(OUT_DIR, name)
    with open(p, "w") as f:
        json.dump(data, f, indent=2)
    print(f"  -> saved {p}")


def run_suite(name: str, uc: PWCrystal, N: Tuple[int, int, int], nbnd_cmp: int, pairs: List[Tuple], delta: float = 0.01) -> Dict:
    t0 = time.time()
    nbnd_scf = max(nbnd_cmp, uc.nocc + (8 if uc.sigma > 0 else 4))
    scf = uc.run_scf(nbnd=nbnd_scf, tol=1e-12, eig_tol=1e-12)
    t_scf = time.time() - t0
    gap_ev = (min(ev[uc.nocc] for ev in scf["evals"]) - max(ev[uc.nocc - 1] for ev in scf["evals"])) * HA_TO_EV if uc.sigma == 0.0 else 0.0
    print(f"\n=== {name} {N} (ecut={uc.ecut_ry} Ry, fft={uc.fft_mesh}, npw0={uc.kbasis[0]['npw']}, sigma={uc.sigma} Ha) ===")
    print(f"  SCF: E_tot={scf['e_tot']:.8f} Ha, ef={scf['ef']:.6f} Ha, gap={gap_ev:.4f} eV, t={t_scf:.2f}s")

    d1_cache = {}
    def get_d1(ia, al, q):
        qs = wrap_q_sym(q)
        k = (ia, al, tuple(np.round(qs, 8).tolist()))
        if k not in d1_cache:
            d1_cache[k] = uc.solve_dfpt1(scf, ia, al, qs, tol=1e-11, st_tol=1e-11)
        return d1_cache[k]

    sc_ref = build_sc_reference(uc, scf, N, nbnd_cmp)
    sc_cache = {}
    rows = []
    t_dfpt = 0.0
    t_fd = 0.0
    pcg_vs_ex = None

    for idx_p, (ia1, a1, q1, ia2, a2, q2, k_list, label) in enumerate(pairs):
        q1, q2 = np.asarray(q1, float), np.asarray(q2, float)
        ts = time.time()
        d1 = get_d1(ia1, a1, q1)
        d2 = get_d1(ia2, a2, q2)
        d2_res = uc.solve_dfpt2(scf, d1, d2, tol=1e-10, st_tol=1e-11)
        dt_d = time.time() - ts
        t_dfpt += dt_d

        # Cross-check matrix-free PCG vs exact spectral resolvent on the first pair
        if idx_p == 0 and uc.kbasis[0]["npw"] <= 700:
            uc.cache_full_spectrum(scf)
            d1e = uc.solve_dfpt1(scf, ia1, a1, q1, tol=1e-11, st_tol=1e-11)
            d2e = uc.solve_dfpt1(scf, ia2, a2, q2, tol=1e-11, st_tol=1e-11)
            re = uc.solve_dfpt2(scf, d1e, d2e, tol=1e-10, st_tol=1e-11)
            uc.clear_full_spectrum()
            Mp = uc.matrix_element_d2(scf, d2_res, np.asarray(k_list[0], float), nbnd_cmp)
            Me = uc.matrix_element_d2(scf, re, np.asarray(k_list[0], float), nbnd_cmp)
            pcg_vs_ex = float(np.max(np.abs(Mp - Me)))
            print(f"  [PCG vs exact spectral resolvent check on pair 0]: {pcg_vs_ex:.2e} Ha/Bohr^2")

        for kf in k_list:
            kf = np.asarray(kf, float)
            M_df = uc.matrix_element_d2(scf, d2_res, kf, nbnd_cmp)
            tf = time.time()
            M_fd, sc_cache = fd_monochromatic_d2(uc, sc_ref, N, ia1, a1, q1, ia2, a2, q2, kf, nbnd_cmp, delta=delta, sc_cache=sc_cache)
            t_fd += time.time() - tf
            st = err_stats(M_df, M_fd)
            diag_st = err_stats(np.diag(M_df), np.diag(M_fd)) if np.allclose(wrap_q_sym(q1 + q2), 0.0, atol=1e-10) else None
            off_mask = ~np.eye(nbnd_cmp, dtype=bool)
            off_st = err_stats(M_df[off_mask], M_fd[off_mask])
            rows.append({
                "label": label, "ia1": ia1, "a1": a1, "q1": q1.tolist(),
                "ia2": ia2, "a2": a2, "q2": q2.tolist(), "k": kf.tolist(),
                "ef12_Ha": float(d2_res["ef12"]), "t_dfpt2_s": dt_d,
                "all": st, "diag": diag_st, "offdiag_bands": off_st,
            })
            ef_s = f" d2Ef={d2_res['ef12']:+.2e}" if uc.sigma > 0 else ""
            print(f"  [{label:24s}] k={kf} max={st['max_abs_Ha']:.2e} ({st['max_abs_meV']:.3f} meV) ref={st['max_ref_Ha']:.3f} rel={st['rel_max']:.2e} mare={st['mare']:.2e}{ef_s}")

    return {
        "name": name, "kmesh": list(uc.kmesh), "supercell": list(N),
        "ecut_ry": uc.ecut_ry, "fft_mesh": list(uc.fft_mesh), "npw_gamma": int(uc.kbasis[0]["npw"]),
        "sigma_ha": uc.sigma, "e_tot_ha": float(scf["e_tot"]), "ef_ha": float(scf["ef"]),
        "gap_ev": float(gap_ev), "delta_bohr": delta,
        "t_scf_s": t_scf, "t_dfpt_s": t_dfpt, "t_fd_s": t_fd,
        "n_unique_sc_scf": len(sc_cache), "pcg_vs_exact_ha": pcg_vs_ex,
        "comparisons": rows,
    }


def run_all_checks():
    out = {}
    # 1. ASR, Incommensurate Exchange & Hermiticity, Exact Degenerate-Subspace Gauge Invariance, Frozen Diamond Gamma-TO
    print("\n=== Self-Consistency Checks (Diamond 2x2x2, 30 Ry) ===")
    uc = make_diamond((2, 2, 2), 30.0)
    scf = uc.run_scf(nbnd=8, tol=1e-13, eig_tol=1e-13)
    uc.cache_full_spectrum(scf)
    # Align scf['evecs'] with cached full spectrum so degenerate subspaces share one identical basis!
    for ik in range(uc.nk):
        _, ec_f = uc.kbasis[ik]["_eig_full"]
        scf["evecs"][ik] = ec_f[:, :8].copy()

    d1_0 = {(ia, al): uc.solve_dfpt1(scf, ia, al, np.zeros(3), tol=1e-12, st_tol=1e-12) for ia in range(2) for al in range(3)}
    k_t = np.array([0.5, 0.0, 0.0])
    kb_t, _, U_t, _ = uc.get_k_states(scf, k_t, 8)
    asr_diag_tot = []
    asr_tot, asr_row = [], []
    for a1 in range(3):
        for a2 in range(3):
            M_sum = np.zeros((8, 8), dtype=complex)
            for ia2 in range(2):
                M_row = np.zeros((8, 8), dtype=complex)
                for ia1 in range(2):
                    r = uc.solve_dfpt2(scf, d1_0[(ia1, a1)], d1_0[(ia2, a2)], tol=1e-11, st_tol=1e-12)
                    M_row += uc.matrix_element_d2(scf, r, k_t, 8)
                M_sum += M_row
                d1c = d1_0[(ia2, a2)]
                HU = uc._apply_pert(U_t, kb_t, kb_t, np.zeros(3, int), d1c["v1_r"], "d1", (ia2, a2))
                HKpU = uc._apply_pert((1j * kb_t["K"][:, a1])[:, None] * U_t, kb_t, kb_t, np.zeros(3, int), d1c["v1_r"], "d1", (ia2, a2))
                M_comm = U_t.conj().T @ (((-1j * kb_t["K"][:, a1])[:, None] * HU) + HKpU)
                asr_row.append(float(np.max(np.abs(M_row - M_comm))))
            # Double commutator: sum_{ia1, ia2} d^2 H = [nabla_{a1}, [nabla_{a2}, V_0]] (diagonal == 0!)
            def apply_v0(X):
                return uc.r_to_pw(scf["v_tot"] * uc.pw_to_r(X, kb_t), kb_t) + uc.apply_vnl(X, kb_t)
            K1 = (1j * kb_t["K"][:, a1])[:, None]
            K2 = (1j * kb_t["K"][:, a2])[:, None]
            d2_comm = U_t.conj().T @ (
                K1 * K2 * apply_v0(U_t)
                - K1 * apply_v0(K2 * U_t)
                - K2 * apply_v0(K1 * U_t)
                + apply_v0(K1 * K2 * U_t)
            )
            asr_tot.append(float(np.max(np.abs(M_sum - d2_comm))))
            asr_diag_tot.append(float(np.max(np.abs(np.diag(M_sum)))))
    # Also q'=X ASR
    qx = np.array([0.5, 0.0, 0.0])
    d1_x = uc.solve_dfpt1(scf, 0, 0, qx, tol=1e-12, st_tol=1e-12)
    M_asr_q = sum(uc.matrix_element_d2(scf, uc.solve_dfpt2(scf, d1_0[(ia1, 0)], d1_x, tol=1e-11, st_tol=1e-12), np.zeros(3), 8) for ia1 in range(2))
    kb0, _, U0, _ = uc.get_k_states(scf, np.zeros(3), 8)
    kbx, _, Ux, _ = uc.get_k_states(scf, qx, 8)
    HUx = uc._apply_pert(U0, kb0, kbx, np.zeros(3, int), d1_x["v1_r"], "d1", (0, 0))
    HKpUx = uc._apply_pert((1j * kb0["K"][:, 0])[:, None] * U0, kb0, kbx, np.zeros(3, int), d1_x["v1_r"], "d1", (0, 0))
    asr_q = float(np.max(np.abs(M_asr_q - Ux.conj().T @ (((-1j * kbx["K"][:, 0])[:, None] * HUx) + HKpUx))))
    print(f"  ASR tot vs [d,[d,V0]] (q=q'=0): {max(asr_tot):.2e} | ASR diag(M_sum): {max(asr_diag_tot):.2e} | ASR row(q'=0): {max(asr_row):.2e} | ASR row(q'=X): {asr_q:.2e}")
    out["asr"] = {"tot_vs_d2comm_q0_ha": max(asr_tot), "diag_tot_q0_ha": max(asr_diag_tot), "row_q0_max_ha": max(asr_row), "row_qX_ha": asr_q}

    # Incommensurate exchange & Hermiticity
    qi1, qi2, ki = np.array([0.17, 0.23, 0.09]), np.array([-0.11, 0.31, -0.07]), np.array([0.07, -0.19, 0.13])
    d1i1 = uc.solve_dfpt1(scf, 0, 1, qi1, tol=1e-11, st_tol=1e-11)
    d1i2 = uc.solve_dfpt1(scf, 1, 2, qi2, tol=1e-11, st_tol=1e-11)
    d1i1m = uc.solve_dfpt1(scf, 0, 1, -qi1, tol=1e-11, st_tol=1e-11)
    d1i2m = uc.solve_dfpt1(scf, 1, 2, -qi2, tol=1e-11, st_tol=1e-11)
    r12 = uc.solve_dfpt2(scf, d1i1, d1i2, tol=1e-10, st_tol=1e-11)
    r21 = uc.solve_dfpt2(scf, d1i2, d1i1, tol=1e-10, st_tol=1e-11)
    rm = uc.solve_dfpt2(scf, d1i2m, d1i1m, tol=1e-10, st_tol=1e-11)
    M12 = uc.matrix_element_d2(scf, r12, ki, 8)
    M21 = uc.matrix_element_d2(scf, r21, ki, 8)
    Mm = uc.matrix_element_d2(scf, rm, ki + qi1 + qi2, 8)
    exch_e, herm_e = float(np.max(np.abs(M12 - M21))), float(np.max(np.abs(M12 - Mm.conj().T)))
    print(f"  Incommensurate exchange: {exch_e:.2e} | Hermiticity: {herm_e:.2e} (max|M12|={np.max(np.abs(M12)):.3f})")
    out["incommensurate_sym"] = {"q1": qi1.tolist(), "q2": qi2.tolist(), "k": ki.tolist(), "max_M12_ha": float(np.max(np.abs(M12))), "exchange_err_ha": exch_e, "hermiticity_err_ha": herm_e}

    # Exact gauge invariance: rotate ONLY within degenerate VBM triplet [1:4] & CBM triplet [4:7] at Gamma!
    rng = np.random.default_rng(123)
    Qv, _ = np.linalg.qr(rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))
    Qc, _ = np.linalg.qr(rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))
    rG = uc.solve_dfpt2(scf, d1_0[(0, 0)], d1_0[(1, 1)], tol=1e-11, st_tol=1e-12)
    MG = uc.matrix_element_d2(scf, rG, np.zeros(3), 8)
    scf_r = dict(scf); scf_r["evecs"] = [ec.copy() for ec in scf["evecs"]]
    scf_r["evecs"][0][:, 1:4] = scf["evecs"][0][:, 1:4] @ Qv
    scf_r["evecs"][0][:, 4:7] = scf["evecs"][0][:, 4:7] @ Qc
    # Also update cached _eig_full[1] cols 1:4 and 4:7 consistently for exact resolvent mode
    ev_g, ec_g = kb0["_eig_full"]
    ec_g_r = ec_g.copy(); ec_g_r[:, 1:4] = ec_g[:, 1:4] @ Qv; ec_g_r[:, 4:7] = ec_g[:, 4:7] @ Qc
    kb0["_eig_full"] = (ev_g, ec_g_r)
    dr0 = uc.solve_dfpt1(scf_r, 0, 0, np.zeros(3), tol=1e-11, st_tol=1e-12)
    dr1 = uc.solve_dfpt1(scf_r, 1, 1, np.zeros(3), tol=1e-11, st_tol=1e-12)
    rGr = uc.solve_dfpt2(scf_r, dr0, dr1, tol=1e-11, st_tol=1e-12)
    MGr = uc.matrix_element_d2(scf_r, rGr, np.zeros(3), 8)
    kb0["_eig_full"] = (ev_g, ec_g)
    g_n12 = float(np.max(np.abs(rG["nq12"] - rGr["nq12"])))
    g_v12 = float(np.max(np.abs(rG["v12_r"] - rGr["v12_r"])))
    g_frob = abs(float(np.linalg.norm(MG[4:7, 1:4])) - float(np.linalg.norm(MGr[4:7, 1:4])))
    g_cov = float(np.max(np.abs(MGr[4:7, 1:4] - Qc.conj().T @ MG[4:7, 1:4] @ Qv)))
    print(f"  Gauge inv (deg U(3)xU(3) at Gamma): |dn12|={g_n12:.2e} |dv12|={g_v12:.2e} |dFrob|={g_frob:.2e} |cov_err|={g_cov:.2e}")
    out["gauge_invariance"] = {"dn12_max": g_n12, "dv12_max": g_v12, "dFrob_vbm_cbm": g_frob, "covariance_err": g_cov}

    # Frozen Diamond Gamma-TO band-0 (DW + Fan vs direct SCF)
    freqs0, vecs0, d1_q0_l, _, _ = uc.dynamical_matrix_and_modes(scf, np.zeros(3), tol=1e-12)
    inv_sm = np.repeat([1.0 / math.sqrt(at.mass) for at in uc.atoms], 3)
    um = np.real(vecs0[:, 5]) * inv_sm; um /= np.linalg.norm(um)
    M2_m = np.zeros((8, 8), dtype=complex)
    evGf, ecGf = kb0["_eig_full"]
    H1f = np.zeros((kb0["npw"], len(evGf)), dtype=complex)
    for i1 in range(6):
        if abs(um[i1]) < 1e-12: continue
        H1f += um[i1] * uc._apply_pert(ecGf, kb0, kb0, np.zeros(3, int), d1_q0_l[i1]["v1_r"], "d1", (i1 // 3, i1 % 3))
        for i2 in range(6):
            if abs(um[i2]) < 1e-12: continue
            r = uc.solve_dfpt2(scf, d1_q0_l[i1], d1_q0_l[i2], tol=1e-11, st_tol=1e-12)
            M2_m += um[i1] * um[i2] * uc.matrix_element_d2(scf, r, np.zeros(3), 8)
    h1_0m = ecGf[:, 0].conj().T @ H1f
    fan_pt = float(np.sum(np.abs(h1_0m[1:]) ** 2 / (evGf[0] - evGf[1:])))
    dw_pt = 0.5 * float(np.real(M2_m[0, 0]))
    c2_df = dw_pt + fan_pt
    et = 0.01
    def d_e0(s):
        td = uc.tau.copy(); td[0] += s * et * um[:3]; td[1] += s * et * um[3:]
        fd = td @ np.linalg.inv(uc.a)
        ud = PWCrystal(uc.a, [("C", tuple(fd[0])), ("C", tuple(fd[1]))], [12.011, 12.011], kmesh=(2, 2, 2), ecut_ry=30.0, fft_mesh=uc.fft_mesh, n_threads=N_THREADS)
        return float(ud.run_scf(nbnd=8, tol=1e-13, eig_tol=1e-13)["evals"][0][0])
    c2_fd = (d_e0(+1) + d_e0(-1) - 2.0 * float(scf["evals"][0][0])) / (2.0 * et * et)
    print(f"  Diamond Gamma-TO (cm^-1): {np.round(freqs0*HA_TO_CM1, 2)} | band-0 d2E: DFPT={c2_df:.8f} (DW={dw_pt:.6f}, Fan={fan_pt:.6f}) FD={c2_fd:.8f} diff={abs(c2_df-c2_fd):.2e}")
    out["frozen_gamma_to_diamond"] = {"gamma_freqs_cm1": (freqs0 * HA_TO_CM1).tolist(), "dw_pt": dw_pt, "fan_pt": fan_pt, "c2_dfpt": c2_df, "c2_fd": c2_fd, "diff": abs(c2_df - c2_fd)}

    # 2. LiF Gamma-TO VBM shift (ALL in SAME ecGl basis!) + Full vs RIA!
    print("\n=== LiF Gamma-TO VBM Shift (Same Basis, Full DFPT2 vs RIA vs Direct DFT) ===")
    uc_l = make_lif((2, 2, 2), 40.0)
    scf_l = uc_l.run_scf(nbnd=10, tol=1e-13, eig_tol=1e-13)
    uc_l.cache_full_spectrum(scf_l)
    # CRITICAL: align scf_l['evecs'] with cached _eig_full so degenerate VBM [2:5] shares ONE basis!
    for ik in range(uc_l.nk):
        _, ecl = uc_l.kbasis[ik]["_eig_full"]
        scf_l["evecs"][ik] = ecl[:, :10].copy()
    freqs_l, _, d1_l0, _, _ = uc_l.dynamical_matrix_and_modes(scf_l, np.zeros(3), tol=1e-12)
    m_li, m_f = uc_l.atoms[0].mass, uc_l.atoms[1].mass
    u_to = np.array([1.0, 0.0, 0.0, -m_li / m_f, 0.0, 0.0])
    kbGl = uc_l.kbasis[0]
    evGl, ecGl = kbGl["_eig_full"]
    H1_l = np.zeros((kbGl["npw"], len(evGl)), dtype=complex)
    M2_lf = np.zeros((10, 10), dtype=complex)
    M2_lr = np.zeros((10, 10), dtype=complex)
    for i1 in range(6):
        if abs(u_to[i1]) < 1e-12: continue
        H1_l += u_to[i1] * uc_l._apply_pert(ecGl, kbGl, kbGl, np.zeros(3, int), d1_l0[i1]["v1_r"], "d1", (i1 // 3, i1 % 3))
        for i2 in range(6):
            if abs(u_to[i2]) < 1e-12: continue
            r12 = uc_l.solve_dfpt2(scf_l, d1_l0[i1], d1_l0[i2], tol=1e-11, st_tol=1e-12)
            m12 = uc_l.matrix_element_d2(scf_l, r12, np.zeros(3), 10)
            M2_lf += u_to[i1] * u_to[i2] * m12
            if (i1 // 3) == (i2 // 3):
                M2_lr += u_to[i1] * u_to[i2] * m12
    h1_v = ecGl[:, 2:5].conj().T @ H1_l
    other = [m for m in range(len(evGl)) if m not in (2, 3, 4)]
    Ev0 = float(np.mean(evGl[2:5]))
    fan_v = (h1_v[:, other] / (Ev0 - evGl[other])[None, :]) @ h1_v[:, other].conj().T
    c2_full = np.sort(np.real(np.linalg.eigvalsh(0.5 * M2_lf[2:5, 2:5] + fan_v)))
    c2_ria = np.sort(np.real(np.linalg.eigvalsh(0.5 * M2_lr[2:5, 2:5] + fan_v)))
    # Verify M2_lf directly vs direct FD of LiF V_tot at et = 0.01 Bohr!
    et_l = 0.01
    def lif_at(s):
        td = uc_l.tau.copy(); td[0] += s * et_l * u_to[:3]; td[1] += s * et_l * u_to[3:]
        fd = td @ np.linalg.inv(uc_l.a)
        ud = PWCrystal(uc_l.a, [("Li", tuple(fd[0])), ("F", tuple(fd[1]))], [6.941, 18.9984], kmesh=(2, 2, 2), ecut_ry=40.0, fft_mesh=uc_l.fft_mesh, n_threads=N_THREADS)
        sd = ud.run_scf(nbnd=10, tol=1e-13, eig_tol=1e-13)
        return ud, sd
    up, sp = lif_at(+1.0); um_, sm = lif_at(-1.0)
    c2_dft = np.sort(np.real(sp["evals"][0][2:5] - evGl[2:5]) / (et_l * et_l))
    def mV(uu, vv):
        kbu = uu.kbasis[0]
        u_r = uu.pw_to_r(ecGl[:, :10], kbu)
        return ecGl[:, :10].conj().T @ (uu.r_to_pw(vv * u_r, kbu) + uu.apply_vnl(ecGl[:, :10], kbu))
    M2_lfd = (mV(up, sp["v_tot"]) + mV(um_, sm["v_tot"]) - 2.0 * mV(uc_l, scf_l["v_tot"])) / (et_l * et_l)
    m2_vbm_err = float(np.max(np.abs(M2_lf[2:5, 2:5] - M2_lfd[2:5, 2:5])))
    m2_ria_err = float(np.max(np.abs(M2_lr[2:5, 2:5] - M2_lfd[2:5, 2:5])))
    print(f"  LiF Gamma freqs (cm^-1, E=0): {np.round(freqs_l*HA_TO_CM1, 2)}")
    print(f"  M2_vbm vs FD: full err={m2_vbm_err:.2e} | RIA err={m2_ria_err:.2e} (max|M2|={np.max(np.abs(M2_lfd[2:5,2:5])):.3f})")
    print(f"  VBM 3-triplet c2 (Ha/Bohr^2): DFT={np.round(c2_dft, 6)} | DFPT2_full={np.round(c2_full, 6)} | RIA={np.round(c2_ria, 6)}")
    print(f"  Max |c2_full - c2_dft|={np.max(np.abs(c2_full - c2_dft)):.2e} | Max |c2_ria - c2_dft|={np.max(np.abs(c2_ria - c2_dft)):.2e}")
    out["lif_gamma_to"] = {
        "gamma_freqs_cm1": (freqs_l * HA_TO_CM1).tolist(),
        "m2_vbm_full_vs_fd_ha": m2_vbm_err, "m2_vbm_ria_vs_fd_ha": m2_ria_err,
        "c2_dft": c2_dft.tolist(), "c2_full": c2_full.tolist(), "c2_ria": c2_ria.tolist(),
        "err_full_ha": float(np.max(np.abs(c2_full - c2_dft))),
        "err_ria_ha": float(np.max(np.abs(c2_ria - c2_dft))),
    }
    uc_l.clear_full_spectrum()

    # 3. Quick FD step-size convergence (Diamond 2x2x2, 30 Ry, X,-X -> only 2 SCFs per delta!)
    print("\n=== FD Step-Size & 4th-Order Richardson Convergence (Diamond 2x2x2, 30 Ry, X,-X) ===")
    uc.clear_full_spectrum()
    qx = np.array([0.5, 0.0, 0.0])
    d1x = uc.solve_dfpt1(scf, 0, 0, qx, tol=1e-12, st_tol=1e-12)
    d1xm = uc.solve_dfpt1(scf, 0, 0, -qx, tol=1e-12, st_tol=1e-12)
    rdx = uc.solve_dfpt2(scf, d1x, d1xm, tol=1e-11, st_tol=1e-12)
    Mdx = uc.matrix_element_d2(scf, rdx, np.zeros(3), 8)
    sc_ref = build_sc_reference(uc, scf, (2, 2, 2), 8)
    dconv = []
    M_by_d = {}
    for dlt in [0.02, 0.01, 0.005]:
        M_fd, _ = fd_monochromatic_d2(uc, sc_ref, (2, 2, 2), 0, 0, qx, 0, 0, -qx, np.zeros(3), 8, delta=dlt)
        M_by_d[dlt] = M_fd
        st = err_stats(Mdx, M_fd)
        dconv.append({"delta_bohr": dlt, "stencil": 2, **st})
        print(f"  delta={dlt:.4f} (2nd): max={st['max_abs_Ha']:.2e} rel={st['rel_max']:.2e} mare={st['mare']:.2e}")
    M_rich = (4.0 * M_by_d[0.01] - M_by_d[0.02]) / 3.0
    st_r = err_stats(Mdx, M_rich)
    dconv.append({"delta_bohr": "0.01+0.02", "stencil": 4, **st_r})
    print(f"  Richardson (4th):   max={st_r['max_abs_Ha']:.2e} rel={st_r['rel_max']:.2e} mare={st_r['mare']:.2e}")
    M_rich2 = (4.0 * M_by_d[0.005] - M_by_d[0.01]) / 3.0
    st_r2 = err_stats(Mdx, M_rich2)
    dconv.append({"delta_bohr": "0.005+0.01", "stencil": 4, **st_r2})
    print(f"  Richardson2 (4th):  max={st_r2['max_abs_Ha']:.2e} rel={st_r2['rel_max']:.2e} mare={st_r2['mare']:.2e}")
    out["delta_convergence"] = dconv

    # 4. Primitive-cell DFPT2 convergence tables (ecut & kmesh & graphite sigma!)
    print("\n=== Primitive-Cell Convergence Tables (Diamond, LiF, Graphite) ===")
    q1, q2 = np.array([0.5, 0.0, 0.0]), np.array([0.0, 0.5, 0.0])
    dia_ec = []
    for ec in [30.0, 40.0, 50.0, 60.0]:
        u = make_diamond((2, 2, 2), ec)
        ts = time.time()
        s = u.run_scf(nbnd=8, tol=1e-12, eig_tol=1e-12)
        da = u.solve_dfpt1(s, 0, 0, q1, tol=1e-11, st_tol=1e-11)
        db = u.solve_dfpt1(s, 1, 1, q2, tol=1e-11, st_tol=1e-11)
        dc = u.solve_dfpt1(s, 0, 0, -q1, tol=1e-11, st_tol=1e-11)
        Md = u.matrix_element_d2(s, u.solve_dfpt2(s, da, dc, tol=1e-10, st_tol=1e-11), np.zeros(3), 8)
        Mo = u.matrix_element_d2(s, u.solve_dfpt2(s, da, db, tol=1e-10, st_tol=1e-11), np.zeros(3), 8)
        dt = time.time() - ts
        row = {"ecut_ry": ec, "npw0": int(u.kbasis[0]["npw"]), "e_tot_ha": float(s["e_tot"]), "Md00": float(np.real(Md[0, 0])), "Md_frob_occ": float(np.linalg.norm(Md[:4, :4])), "Mo_frob": float(np.linalg.norm(Mo)), "time_s": dt}
        dia_ec.append(row)
        print(f"  Diamond ecut={ec:2.0f} Ry (npw={row['npw0']:3d}): E={row['e_tot_ha']:.6f} Md00={row['Md00']:.6f} |Md|={row['Md_frob_occ']:.6f} |Mo|={row['Mo_frob']:.6f} t={dt:.1f}s")
    out["diamond_ecut_conv"] = dia_ec

    dia_k = []
    for km in [(2, 2, 2), (3, 3, 3), (4, 4, 4)]:
        u = make_diamond(km, 40.0)
        ts = time.time()
        s = u.run_scf(nbnd=8, tol=1e-12, eig_tol=1e-12)
        da = u.solve_dfpt1(s, 0, 0, q1, tol=1e-11, st_tol=1e-11)
        dc = u.solve_dfpt1(s, 0, 0, -q1, tol=1e-11, st_tol=1e-11)
        Md = u.matrix_element_d2(s, u.solve_dfpt2(s, da, dc, tol=1e-10, st_tol=1e-11), np.zeros(3), 8)
        dt = time.time() - ts
        row = {"kmesh": list(km), "e_tot_ha": float(s["e_tot"]), "Md00": float(np.real(Md[0, 0])), "Md_frob_occ": float(np.linalg.norm(Md[:4, :4])), "time_s": dt}
        dia_k.append(row)
        print(f"  Diamond kmesh={km}: E={row['e_tot_ha']:.6f} Md00={row['Md00']:.6f} |Md|={row['Md_frob_occ']:.6f} t={dt:.1f}s")
    out["diamond_kmesh_conv"] = dia_k

    lif_ec = []
    for ec in [30.0, 40.0, 50.0, 60.0, 80.0]:
        u = make_lif((2, 2, 2), ec)
        ts = time.time()
        s = u.run_scf(nbnd=10, tol=1e-12, eig_tol=1e-12)
        da = u.solve_dfpt1(s, 1, 2, q1, tol=1e-11, st_tol=1e-11)
        dc = u.solve_dfpt1(s, 1, 2, -q1, tol=1e-11, st_tol=1e-11)
        Md = u.matrix_element_d2(s, u.solve_dfpt2(s, da, dc, tol=1e-10, st_tol=1e-11), np.zeros(3), 10)
        gap = (min(ev[5] for ev in s["evals"]) - max(ev[4] for ev in s["evals"])) * HA_TO_EV
        dt = time.time() - ts
        row = {"ecut_ry": ec, "npw0": int(u.kbasis[0]["npw"]), "e_tot_ha": float(s["e_tot"]), "gap_ev": float(gap), "Md00": float(np.real(Md[0, 0])), "Md_frob_occ": float(np.linalg.norm(Md[:5, :5])), "time_s": dt}
        lif_ec.append(row)
        print(f"  LiF     ecut={ec:2.0f} Ry (npw={row['npw0']:3d}): E={row['e_tot_ha']:.6f} gap={gap:.3f} eV Md00={row['Md00']:.6f} |Md|={row['Md_frob_occ']:.6f} t={dt:.1f}s")
    out["lif_ecut_conv"] = lif_ec

    gr_sig = []
    for sg in [0.03, 0.015, 0.0075]:
        u = make_graphite((2, 2, 1), 30.0, sigma_ha=sg)
        ts = time.time()
        s = u.run_scf(nbnd=16, tol=1e-12, eig_tol=1e-12)
        da = u.solve_dfpt1(s, 0, 0, q1, tol=1e-11, st_tol=1e-11)
        dc = u.solve_dfpt1(s, 0, 0, -q1, tol=1e-11, st_tol=1e-11)
        rd = u.solve_dfpt2(s, da, dc, tol=1e-10, st_tol=1e-11)
        Md = u.matrix_element_d2(s, rd, np.zeros(3), 12)
        dt = time.time() - ts
        row = {"sigma_ha": sg, "e_tot_ha": float(s["e_tot"]), "ef_ha": float(s["ef"]), "ef12_ha": float(rd["ef12"]), "Md00": float(np.real(Md[0, 0])), "Md_frob_occ": float(np.linalg.norm(Md[:8, :8])), "time_s": dt}
        gr_sig.append(row)
        print(f"  Graphite sigma={sg:.4f} Ha: E={row['e_tot_ha']:.6f} ef={row['ef_ha']:.6f} d2Ef={row['ef12_ha']:+.4e} Md00={row['Md00']:.6f} t={dt:.1f}s")
    out["graphite_sigma_conv"] = gr_sig

    save_json("results_checks.json", out)
    return out


def main():
    # 1) All checks & convergence tables first (primitive cell fast!)
    run_all_checks()

    # 2) Diamond 2x2x2 (30 Ry) DFPT2 vs exact BvK supercell FD (diag, off-diag, Umklapp)
    dia_pairs = [
        (0, 0, [0.5, 0.0, 0.0], 0, 0, [-0.5, 0.0, 0.0], [[0, 0, 0], [0.5, 0, 0], [0.5, 0.5, 0]], "X,-X C0x-C0x diag"),
        (0, 0, [0.5, 0.0, 0.0], 1, 2, [-0.5, 0.0, 0.0], [[0, 0, 0], [0, 0.5, 0.5]], "X,-X C0x-C1z q+q'=0"),
        (0, 0, [0.5, 0.0, 0.0], 1, 1, [0.0, 0.5, 0.0], [[0, 0, 0], [0.5, 0, 0.5]], "X1,X2 C0x-C1y offdiag"),
        (0, 0, [0.5, 0.5, 0.5], 0, 0, [0.5, 0.5, 0.5], [[0, 0, 0]], "L,L Umklapp q+q'=b"),
    ]
    save_json("results_diamond.json", run_suite("diamond_2x2x2", make_diamond((2, 2, 2), 30.0), (2, 2, 2), 8, dia_pairs, delta=0.01))

    # 3) LiF 2x2x2 (30 Ry) DFPT2 vs exact BvK supercell FD (polar insulator, Li+F)
    lif_pairs = [
        (0, 0, [0.5, 0.0, 0.0], 0, 0, [-0.5, 0.0, 0.0], [[0, 0, 0], [0.5, 0, 0]], "X,-X Li_x-Li_x diag"),
        (1, 2, [0.5, 0.0, 0.0], 1, 2, [-0.5, 0.0, 0.0], [[0, 0, 0], [0, 0.5, 0.5]], "X,-X F_z-F_z diag"),
        (0, 0, [0.0, 0.0, 0.0], 1, 0, [0.0, 0.0, 0.0], [[0, 0, 0], [0.5, 0.5, 0.5]], "G,G Li_x-F_x polar"),
        (0, 0, [0.5, 0.0, 0.0], 1, 1, [0.0, 0.5, 0.0], [[0, 0, 0]], "X1,X2 Li_x-F_y offdiag"),
    ]
    save_json("results_lif.json", run_suite("lif_2x2x2", make_lif((2, 2, 2), 30.0), (2, 2, 2), 10, lif_pairs, delta=0.01))

    # 4) Graphite 2x2x1 (30 Ry, sigma=0.015 Ha) DFPT2 vs exact BvK supercell FD (semimetal, d2Ef != 0!)
    gr_pairs = [
        (0, 0, [0.5, 0.0, 0.0], 0, 0, [-0.5, 0.0, 0.0], [[0, 0, 0], [0.5, 0, 0], [0.5, 0.5, 0]], "M,-M C0x-C0x (d2Ef)"),
        (0, 2, [0.5, 0.0, 0.0], 2, 2, [-0.5, 0.0, 0.0], [[0, 0, 0], [0, 0.5, 0]], "M,-M C0z-C2z (d2Ef)"),
        (0, 0, [0.5, 0.0, 0.0], 1, 1, [0.0, 0.5, 0.0], [[0, 0, 0], [0.5, 0.5, 0]], "M1,M2 C0x-C1y offdiag"),
        (0, 0, [0.5, 0.0, 0.0], 0, 0, [0.5, 0.0, 0.0], [[0, 0, 0]], "M,M Umklapp (d2Ef)"),
    ]
    save_json("results_graphite.json", run_suite("graphite_2x2x1", make_graphite((2, 2, 1), 30.0, 0.015), (2, 2, 1), 12, gr_pairs, delta=0.01))
    print("\nALL BENCHMARKS COMPLETE!")


if __name__ == "__main__":
    main()

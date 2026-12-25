#!/usr/bin/env python3
"""
Complete self-contained reproduction script for PC-001393:
"Effect of mobile doublons and holes on KPZ flavour spreading in a 1D SU(N >= 3) Mott insulator"

Reproduces all analytic verifications, exact 2-body S-matrices, SU(3) highest-weight level statistics,
large-L Chebyshev Green-Kubo correlators (J=0 and finite J/t), and open-chain domain-wall quenches, saving all outputs to data_pc001393.json.

Recommended invocation (<=2 CPU threads, ~9 min total):
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 reproduce_pc001393.py
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")

import json
import time
import numpy as np
import scipy.sparse as sp
from scipy.special import jv, iv, erf


# =============================================================================
# HELPER: COMOVING-FRAME 1-DEFECT OPERATORS ON PERIODIC RING OF LENGTH L
# =============================================================================
def build_comoving_R(L, N, defect_type="doublon"):
    """
    Build exact comoving-frame right-hop operators R_H and R_q on a periodic ring of length L
    with 1 defect (hole or doublon) and L-1 singlons, in the ordered fermionic basis:
      |x; d; a_1,...,a_{L-1}> = c^dag_{x,d} c^dag_{x+1,a_1} ... c^dag_{x+L-1,a_{L-1}} |0>.
    At total momentum K:
      H_hop(K) = e^{-iK} R_H + e^{iK} R_H^dag
      J_c(K)   = (-i e^{-iK} R_H + i e^{iK} R_H^dag) * (-1 if hole else +1)
      J_q(K)   = i (e^{-iK} R_q - e^{iK} R_q^dag)
    for Cartan charge q = diag(+1, 0, ..., 0, -1).
    """
    pairs = [(a, b) for a in range(N) for b in range(a + 1, N)]
    pair_to_idx = {p: idx for idx, p in enumerate(pairs)}
    n_def = 1 if defect_type == "hole" else len(pairs)
    n_sing = N ** (L - 1)
    dim = n_def * n_sing
    s_wrap = 1.0 if (L % 2 == 0) else -1.0

    q_flav = np.zeros(N)
    q_flav[0] = 1.0
    q_flav[N - 1] = -1.0

    scodes = np.arange(n_sing, dtype=np.int64)
    p_top = N ** (L - 2)
    a1_arr = scodes // p_top
    rem_arr = (scodes % p_top) * N

    rows_H, cols_H, vals_H = [], [], []
    rows_q, cols_q, vals_q = [], [], []

    if defect_type == "hole":
        new_scode = rem_arr + a1_arr
        rows_H.append(new_scode); cols_H.append(scodes)
        vals_H.append(-s_wrap * np.ones(n_sing))
        qa1 = q_flav[a1_arr]
        nz = qa1 != 0
        rows_q.append(new_scode[nz]); cols_q.append(scodes[nz])
        vals_q.append(-s_wrap * qa1[nz])
    else:
        for d_idx, (a, b) in enumerate(pairs):
            src_all = d_idx * n_sing + scodes
            for g in range(N):
                if g != a:
                    m = (a1_arr == g)
                    nd, sgn = (pair_to_idx[(a, g)], -1.0) if a < g else (pair_to_idx[(g, a)], +1.0)
                    dst = nd * n_sing + rem_arr[m] + b
                    src = src_all[m]
                    rows_H.append(dst); cols_H.append(src)
                    vals_H.append(-s_wrap * sgn * np.ones(len(src)))
                    if q_flav[a] != 0:
                        rows_q.append(dst); cols_q.append(src)
                        vals_q.append(+s_wrap * sgn * q_flav[a] * np.ones(len(src)))
                if g != b:
                    m = (a1_arr == g)
                    nd, sgn = (pair_to_idx[(b, g)], +1.0) if b < g else (pair_to_idx[(g, b)], -1.0)
                    dst = nd * n_sing + rem_arr[m] + a
                    src = src_all[m]
                    rows_H.append(dst); cols_H.append(src)
                    vals_H.append(-s_wrap * sgn * np.ones(len(src)))
                    if q_flav[b] != 0:
                        rows_q.append(dst); cols_q.append(src)
                        vals_q.append(+s_wrap * sgn * q_flav[b] * np.ones(len(src)))

    R_H = sp.coo_matrix((np.concatenate(vals_H), (np.concatenate(rows_H), np.concatenate(cols_H))),
                        shape=(dim, dim)).tocsr()
    R_q = sp.coo_matrix((np.concatenate(vals_q), (np.concatenate(rows_q), np.concatenate(cols_q))),
                        shape=(dim, dim)).tocsr()
    return R_H, R_q, dim


def cheb_coeffs(E_bound, dt):
    a = E_bound * dt
    m_max = max(14, int(2.5 * a + 18))
    c = np.array([jv(0, a)] + [2.0 * ((-1j) ** k) * jv(k, a) for k in range(1, m_max + 1)])
    last = int(np.max(np.nonzero(np.abs(c) > 1e-15)[0]))
    return c[:last + 1]


def cheb_step(H_sc, v, coeffs):
    t0 = v
    t1 = H_sc @ v
    out = coeffs[0] * t0 + coeffs[1] * t1
    for k in range(2, len(coeffs)):
        t2 = 2.0 * (H_sc @ t1) - t0
        out += coeffs[k] * t2
        t0, t1 = t1, t2
    return out


# =============================================================================
# SECTION 1: THEOREM 1 — EXACT J=0 HOLE SUBORDINATION & GAUSSIAN CROSSOVER
# =============================================================================
def run_section1_holes():
    print("\n" + "=" * 82)
    print("SECTION 1: EXACT J=0 HOLE-ONLY SPIN-CHARGE SUBORDINATION (THEOREM 1)")
    print("=" * 82)
    out = {"microscopic_ed_checks": [], "largeL_crossover": {}, "spatial_profile_check": {}}
    mu = 0.05
    N = 3

    # 1A: Exact microscopic 4^L ED vs Halmos/Klich determinant for L=4, 6
    for L_mic in [4, 6]:
        dim_f = 4 ** L_mic
        states = np.arange(dim_f, dtype=np.int64)
        digits = np.zeros((dim_f, L_mic), dtype=np.int64)
        tmp = states.copy()
        for pos in range(L_mic - 1, -1, -1):
            digits[:, pos] = tmp % 4
            tmp //= 4
        pow4 = [4 ** (L_mic - 1 - pos) for pos in range(L_mic)]
        rows, cols, vals = [], [], []
        for i in range(L_mic - 1):
            di = digits[:, i]; dj = digits[:, i + 1]
            m1 = (di > 0) & (dj == 0)
            s1 = states[m1]
            d1 = s1 - di[m1] * pow4[i] + di[m1] * pow4[i + 1]
            rows.extend([d1, s1]); cols.extend([s1, d1])
            vals.extend([-np.ones(len(s1)), -np.ones(len(s1))])
        H_mic = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                              shape=(dim_f, dim_f)).tocsr()
        q_map = np.array([0.0, 1.0, 0.0, -1.0])
        QR_diag = np.sum(q_map[digits[:, L_mic // 2:]], axis=1)

        h_s = np.zeros((L_mic, L_mic))
        for i in range(L_mic - 1):
            h_s[i, i + 1] = h_s[i + 1, i] = -1.0
        es, vs = np.linalg.eigh(h_s)
        PL = np.diag([1.0] * (L_mic // 2) + [0.0] * (L_mic // 2))

        def halmos_P(n_h, t_val):
            u = (vs * np.exp(-1j * es * t_val)) @ vs.T
            X = PL @ (np.eye(L_mic) - u.conj().T @ PL @ u) @ PL
            pa = np.clip(np.real(np.linalg.eigvalsh(X)), 0.0, 1.0)
            Mg = 2 * L_mic + 1
            lams = 2.0 * np.pi * np.arange(Mg) / Mg
            chi = np.ones(Mg, dtype=np.complex128)
            for p in pa:
                chi *= (1.0 - 4.0 * n_h * (1.0 - n_h) * (np.sin(lams / 2.0) ** 2) * p)
            probs = np.real(np.fft.ifft(chi))
            ms = np.where(np.arange(Mg) <= Mg // 2, np.arange(Mg), np.arange(Mg) - Mg)
            return float((2.0 * mu / N) * np.sum(np.abs(ms) * probs))

        if L_mic == 4:
            ev, ec = np.linalg.eigh(H_mic.toarray())
            for n_h in [0.05, 0.25, 0.50]:
                p_L = np.array([n_h, (1 - n_h) * (1 + mu) / 3, (1 - n_h) / 3, (1 - n_h) * (1 - mu) / 3])
                p_R = np.array([n_h, (1 - n_h) * (1 - mu) / 3, (1 - n_h) / 3, (1 - n_h) * (1 + mu) / 3])
                rho0 = np.ones(dim_f)
                for pos in range(L_mic):
                    rho0 *= (p_L if pos < L_mic // 2 else p_R)[digits[:, pos]]
                QR0 = np.sum(rho0 * QR_diag)
                max_err = 0.0
                for t_val in [0.2, 0.7, 1.5, 3.0]:
                    U = (ec * np.exp(-1j * ev * t_val)) @ ec.T
                    P_ed = float(np.sum(QR_diag * ((np.abs(U) ** 2) @ rho0)) - QR0)
                    max_err = max(max_err, abs(P_ed - halmos_P(n_h, t_val)))
                print(f"  L={L_mic} (4^L={dim_f}, n_h={n_h:.2f}): max|P_ED - P_Halmos| = {max_err:.3e}")
                out["microscopic_ed_checks"].append({"L": L_mic, "dim": dim_f, "n_h": n_h, "max_err": max_err})
        else:
            n_h = 0.25
            p_L = np.array([n_h, (1 - n_h) * (1 + mu) / 3, (1 - n_h) / 3, (1 - n_h) * (1 - mu) / 3])
            p_R = np.array([n_h, (1 - n_h) * (1 - mu) / 3, (1 - n_h) / 3, (1 - n_h) * (1 + mu) / 3])
            rho0 = np.ones(dim_f)
            for pos in range(L_mic):
                rho0 *= (p_L if pos < L_mic // 2 else p_R)[digits[:, pos]]
            QR0 = np.sum(rho0 * QR_diag)
            n_comp, labels = sp.csgraph.connected_components(H_mic, directed=False)
            max_err = 0.0
            for t_val in [0.5, 1.5]:
                QR_t = 0.0
                for c in range(n_comp):
                    idxs = np.nonzero(labels == c)[0]
                    if len(idxs) == 1:
                        QR_t += QR_diag[idxs[0]] * rho0[idxs[0]]
                    else:
                        ev, ec = np.linalg.eigh(H_mic[idxs][:, idxs].toarray())
                        Uc = (ec * np.exp(-1j * ev * t_val)) @ ec.T
                        QR_t += np.sum(QR_diag[idxs] * ((np.abs(Uc) ** 2) @ rho0[idxs]))
                max_err = max(max_err, abs(float(QR_t - QR0) - halmos_P(n_h, t_val)))
            print(f"  L={L_mic} (4^L={dim_f}, {n_comp} blocks, n_h={n_h:.2f}): max|P_ED - P_Halmos| = {max_err:.3e}")
            out["microscopic_ed_checks"].append({"L": L_mic, "dim": dim_f, "n_h": n_h, "max_err": max_err})

    # 1B: Large-L (L=300) exact Halmos/Klich Skellam ballistic -> Gaussian diffusive crossover
    L = 300
    h_sp = np.zeros((L, L))
    for i in range(L - 1):
        h_sp[i, i + 1] = h_sp[i + 1, i] = -1.0
    ev_sp, ec_sp = np.linalg.eigh(h_sp)
    PL = np.diag([1.0] * (L // 2) + [0.0] * (L // 2))
    ts = [1.0, 2.0, 5.0, 10.0, 20.0, 40.0, 60.0]
    pa_list = []
    for tv in ts:
        u = (ec_sp * np.exp(-1j * ev_sp * tv)) @ ec_sp.T
        X = PL @ (np.eye(L) - u.conj().T @ PL @ u) @ PL
        pa = np.clip(np.real(np.linalg.eigvalsh(X)), 0.0, 1.0)
        pa_list.append(pa[pa > 1e-14])

    for n_h in [0.01, 0.05, 0.25, 0.50]:
        D_h = (2.0 / np.pi) * (n_h / (1.0 - n_h))
        tau_coll = np.pi / (4.0 * n_h * (1.0 - n_h))
        rows = []
        for it, tv in enumerate(ts):
            pa = pa_list[it]
            Mg = 512
            lams = 2.0 * np.pi * np.arange(Mg) / Mg
            chi = np.ones(Mg, dtype=np.complex128)
            fac = 4.0 * n_h * (1.0 - n_h)
            for p in pa:
                chi *= (1.0 - fac * (np.sin(lams / 2.0) ** 2) * p)
            probs = np.real(np.fft.ifft(chi))
            ms = np.where(np.arange(Mg) <= Mg // 2, np.arange(Mg), np.arange(Mg) - Mg)
            P_norm = float(np.sum(np.abs(ms) * probs) / (1.0 - n_h))
            P_diff = float(np.sqrt(4.0 * D_h * tv / np.pi))
            Lam = float(n_h * (1.0 - n_h) * np.sum(pa))
            P_skel = float((2.0 * Lam * np.exp(-2.0 * Lam) * (iv(0, 2.0 * Lam) + iv(1, 2.0 * Lam))) / (1.0 - n_h))
            P_ball = float((4.0 / np.pi) * (n_h / (1.0 - n_h)) * tv)
            rows.append({
                "t": tv, "Lambda": Lam, "P_over_q0": P_norm, "P_skellam": P_skel,
                "P_diff": P_diff, "P_ball": P_ball, "ratio_to_diff": P_norm / P_diff
            })
        out["largeL_crossover"][f"nh={n_h:.2f}"] = {"D_h": D_h, "tau_coll": tau_coll, "rows": rows}
        r_last = rows[-1]
        print(f"  L=300 n_h={n_h:.2f}: D_h/t={D_h:.5f}, tau_coll*t={tau_coll:.2f} | "
              f"at t=60: P/q0={r_last['P_over_q0']:.4f}, Skel={r_last['P_skellam']:.4f}, "
              f"Diff={r_last['P_diff']:.4f} (ratio={r_last['ratio_to_diff']:.4f})")

    # 1C: Exact spatial profile check via exact Klich determinant at BOTH n_h=0.25 (asymmetric) and n_h=0.50
    # Telescopic exact identity (Eq. 6):
    #   q(r, t) = (2*mu/N) * ( E[|N_{>r-1}(t) - N_{>0}(0)|] - E[|N_{>r}(t) - N_{>0}(0)|] )
    # where chi_r(lam) = det[ n_h * I + (1 - n_h) * e^{-i lam P_{>0}} e^{i lam P_{>r}(t)} ].
    # First verify Eq. (6) against exact L=4 full 4^4 microscopic ED at asymmetric n_h=0.25
    L4 = 4; dim4 = 4 ** L4
    st4 = np.arange(dim4, dtype=np.int64); dig4 = np.zeros((dim4, L4), dtype=np.int64); tmp4 = st4.copy()
    for pos in range(L4 - 1, -1, -1): dig4[:, pos] = tmp4 % 4; tmp4 //= 4
    pow4_4 = [4 ** (L4 - 1 - pos) for pos in range(L4)]
    r4, c4, v4 = [], [], []
    for i in range(L4 - 1):
        di, dj = dig4[:, i], dig4[:, i + 1]; m1 = (di > 0) & (dj == 0); s1 = st4[m1]
        d1 = s1 - di[m1] * pow4_4[i] + di[m1] * pow4_4[i + 1]
        r4.extend([d1, s1]); c4.extend([s1, d1]); v4.extend([-np.ones(len(s1)), -np.ones(len(s1))])
    H4 = sp.coo_matrix((np.concatenate(v4), (np.concatenate(r4), np.concatenate(c4))), shape=(dim4, dim4)).toarray()
    ev4, ec4 = np.linalg.eigh(H4)
    nh4 = 0.25; t4 = 1.2
    pL4 = np.array([nh4, (1 - nh4) * (1 + mu) / 3, (1 - nh4) / 3, (1 - nh4) * (1 - mu) / 3])
    pR4 = np.array([nh4, (1 - nh4) * (1 - mu) / 3, (1 - nh4) / 3, (1 - nh4) * (1 + mu) / 3])
    rho4 = np.ones(dim4)
    for pos in range(L4): rho4 *= (pL4 if pos < 2 else pR4)[dig4[:, pos]]
    U4 = (ec4 * np.exp(-1j * ev4 * t4)) @ ec4.T
    prob4 = (np.abs(U4) ** 2) @ rho4
    q_map4 = np.array([0.0, 1.0, 0.0, -1.0])
    q_ed_R = np.array([np.sum(q_map4[dig4[:, 2 + r]] * prob4) for r in range(2)])
    # Klich Eq. (6) for L=4, n_h=0.25
    hs4 = np.zeros((L4, L4))
    for i in range(L4 - 1): hs4[i, i + 1] = hs4[i + 1, i] = -1.0
    es4, vs4 = np.linalg.eigh(hs4); u4 = (vs4 * np.exp(-1j * es4 * t4)) @ vs4.T
    Mg4 = 16; lams4 = 2.0 * np.pi * np.arange(Mg4) / Mg4
    ms4 = np.where(np.arange(Mg4) <= Mg4 // 2, np.arange(Mg4), np.arange(Mg4) - Mg4)
    Eabs4 = np.zeros(3)
    for r in range(3):
        Pr = np.diag([0.0] * (2 + r) + [1.0] * (2 - r)); Pr_t = u4.conj().T @ Pr @ u4
        chi4 = np.zeros(Mg4, dtype=np.complex128); chi4[0] = 1.0
        for il in range(1, Mg4 // 2 + 1):
            lam = lams4[il]; d0 = np.ones(L4, dtype=np.complex128); d0[2:] = np.exp(-1j * lam)
            Mk4 = nh4 * np.eye(L4, dtype=np.complex128) + (1.0 - nh4) * (d0[:, None] * (np.eye(L4) + (np.exp(1j * lam) - 1.0) * Pr_t))
            val = np.linalg.det(Mk4); chi4[il] = val
            if il < Mg4 // 2: chi4[Mg4 - il] = np.conj(val)
        Eabs4[r] = np.sum(np.abs(ms4) * np.real(np.fft.ifft(chi4)))
    q_kl_R = (2.0 * mu / N) * (Eabs4[:-1] - Eabs4[1:])
    prof_ed_err = float(np.max(np.abs(q_ed_R - q_kl_R)))
    assert prof_ed_err < 1e-14
    print(f"  L=4 Exact spatial profile Eq. (6) vs 4^4 ED (n_h=0.25, t=1.2): max_err = {prof_ed_err:.3e}")

    L_p = 160
    h_p = np.zeros((L_p, L_p))
    for i in range(L_p - 1):
        h_p[i, i + 1] = h_p[i + 1, i] = -1.0
    ev_p, ec_p = np.linalg.eigh(h_p)
    t_prof = 35.0
    u_p = (ec_p * np.exp(-1j * ev_p * t_prof)) @ ec_p.T
    r_max = 24
    Mg_p = 128
    lams_p = 2.0 * np.pi * np.arange(Mg_p) / Mg_p
    ms_p = np.where(np.arange(Mg_p) <= Mg_p // 2, np.arange(Mg_p), np.arange(Mg_p) - Mg_p)
    rs = np.arange(1, r_max + 1) - 0.5

    out["spatial_profile_check"] = {"L4_ED_nh0.25_max_err": prof_ed_err, "largeL_profiles": {}}
    for n_h_p in [0.25, 0.50]:
        D_h_p = (2.0 / np.pi) * (n_h_p / (1.0 - n_h_p))
        E_abs = np.zeros(r_max + 1)
        for r in range(r_max + 1):
            P_gtr = np.diag([0.0] * (L_p // 2 + r) + [1.0] * (L_p // 2 - r))
            P_gtr_t = u_p.conj().T @ P_gtr @ u_p
            chi = np.zeros(Mg_p, dtype=np.complex128)
            chi[0] = 1.0
            for il in range(1, Mg_p // 2 + 1):
                lam = lams_p[il]
                d0 = np.ones(L_p, dtype=np.complex128)
                d0[L_p // 2:] = np.exp(-1j * lam)
                M_k = n_h_p * np.eye(L_p, dtype=np.complex128) + (1.0 - n_h_p) * (d0[:, None] * (np.eye(L_p) + (np.exp(1j * lam) - 1.0) * P_gtr_t))
                val = np.linalg.det(M_k)
                chi[il] = val
                if il < Mg_p // 2:
                    chi[Mg_p - il] = np.conj(val)
            probs = np.real(np.fft.ifft(chi))
            E_abs[r] = np.sum(np.abs(ms_p) * probs)
        q_exact = (E_abs[:-1] - E_abs[1:]) / (1.0 - n_h_p)
        q_erf = -erf(rs / np.sqrt(4.0 * D_h_p * t_prof))
        rel_err_prof = float(np.linalg.norm(q_exact - q_erf) / np.linalg.norm(q_erf))
        print(f"  L={L_p} Exact spatial profile (n_h={n_h_p:.2f}, t=35) vs -erf((r-1/2)/sqrt(4 D_h t)): L2_rel_err = {rel_err_prof:.5f}")
        out["spatial_profile_check"]["largeL_profiles"][f"nh={n_h_p:.2f}"] = {
            "L": L_p, "t": t_prof, "n_h": n_h_p, "D_h": D_h_p,
            "r_sites": list(range(1, r_max + 1)),
            "q_exact_over_q0": [float(x) for x in q_exact],
            "q_erf_over_q0": [float(x) for x in q_erf],
            "L2_rel_err": rel_err_prof
        }
    return out


# =============================================================================
# SECTION 2: THEOREM 2 — DOUBLON DICHOTOMY, EXACT MOMENTS, CHAOS, & KAPPA_D(N)
# =============================================================================
def run_section2_doublons():
    print("\n" + "=" * 82)
    print("SECTION 2: EXACT N>=3 vs N=2 DOUBLON DICHOTOMY AT J=0 (THEOREM 2)")
    print("=" * 82)
    out = {"bond_identity_max_err": {}, "exact_moments": [], "level_stats": [], "cheb_J0_correlators": {}}

    # 2A: Exact verification of H^{(1)}_{i,i+1}|_{(2,1)->(1,2)} = t * S * (I - 3 P_{Lambda^3}) for N=2..5
    for N in [2, 3, 4, 5]:
        pairs = [(a, b) for a in range(N) for b in range(a + 1, N)]
        p_idx = {p: i for i, p in enumerate(pairs)}
        n_p = len(pairs)
        dim2 = n_p * N
        # Matrix M_{out, in} mapping |ab>_i |g>_{i+1} -> |g'>_i |a'b'>_{i+1}
        # Index (d, g) for in, (g', d') for out; canonical swap S maps (d, g) -> (g, d)
        H_hop = np.zeros((dim2, dim2))
        S_swap = np.zeros((dim2, dim2))
        P_L3 = np.zeros((dim2, dim2))
        for di, (a, b) in enumerate(pairs):
            for g in range(N):
                col = di * N + g
                S_swap[g * n_p + di, col] = 1.0
                # Exact fermionic hop -t (c^dag_{i+1,s} c_{i,s}) on c^dag_{i,a} c^dag_{i,b} c^dag_{i+1,g}|0>
                if a != g:
                    nd, sgn = (p_idx[(a, g)], -1.0) if a < g else (p_idx[(g, a)], +1.0)
                    H_hop[b * n_p + nd, col] += -sgn
                if b != g:
                    nd, sgn = (p_idx[(b, g)], +1.0) if b < g else (p_idx[(g, b)], -1.0)
                    H_hop[a * n_p + nd, col] += -sgn
                # Projector onto totally antisymmetric Lambda^3 in (2,1) space:
                if g != a and g != b:
                    # 3 cyclic permutations of (a,b,g) with signs
                    cyc = [(a, b, g, +1.0), (b, g, a, +1.0), (g, a, b, +1.0)]
                    for u, v, w, cs in cyc:
                        if u < v:
                            duv, s2 = p_idx[(u, v)], +1.0
                        else:
                            duv, s2 = p_idx[(v, u)], -1.0
                        P_L3[duv * N + w, col] += (cs * s2) / 3.0
        rhs = S_swap @ (np.eye(dim2) - 3.0 * P_L3)
        err = float(np.linalg.norm(H_hop - rhs))
        out["bond_identity_max_err"][f"N={N}"] = err
        assert err < 1e-13
    print(f"  Exact bond identity H^(1) = t S (I - 3 P_Lambda3) max_err (N=2..5): {max(out['bond_identity_max_err'].values()):.2e}")

    # 2B: Exact rational short-time moments mu0, mu2 of Cc(t) and Cq(t) for N=2..7
    print("  Exact short-time moments (per doublon, J=0, t=1):")
    for N in [2, 3, 4, 5, 6, 7]:
        L = 4 if N == 7 else 5
        R_H, R_q, dim = build_comoving_R(L, N, "doublon")
        chi_q = 2.0 / N
        mu0_c = mu2_c = mu0_q = mu2_q = 0.0
        nK = 6
        for mk in range(nK):
            K = 2.0 * np.pi * mk / nK; ph = np.exp(-1j * K)
            H = ph * R_H + np.conj(ph) * R_H.getH()
            Jc = -1j * ph * R_H + 1j * np.conj(ph) * R_H.getH()
            Jq = 1j * (ph * R_q - np.conj(ph) * R_q.getH())
            c1 = H @ Jc - Jc @ H; q1 = H @ Jq - Jq @ H
            mu0_c += np.sum(np.abs(Jc.data) ** 2); mu2_c += np.sum(np.abs(c1.data) ** 2)
            mu0_q += np.sum(np.abs(Jq.data) ** 2); mu2_q += np.sum(np.abs(q1.data) ** 2)
        mu0_c /= (nK * dim); mu2_c /= (nK * dim)
        mu0_q /= (nK * dim * chi_q); mu2_q /= (nK * dim * chi_q)
        th0 = 4.0 * (N - 1) / N
        th2c = 16.0 * (N - 2) * (N + 1) / (N ** 2)
        th2q = 8.0 * (2 * N**3 - 4 * N**2 + N + 4) / (N**2 * (N - 1))
        err = max(abs(mu0_c - th0), abs(mu0_q - th0), abs(mu2_c - th2c), abs(mu2_q - th2q))
        assert err < 1e-11
        print(f"    N={N}: mu0={mu0_c:.6f}, mu2_c={mu2_c:.6f} (Gamma_c^2={mu2_c/mu0_c:.5f}), "
              f"mu2_q={mu2_q:.6f} (Gamma_q^2={mu2_q/mu0_q:.5f}) | max_err={err:.2e}")
        out["exact_moments"].append({
            "N": N, "mu0": float(mu0_c), "mu2_c": float(mu2_c), "mu2_q": float(mu2_q),
            "Gamma_c2": float(mu2_c / mu0_c), "Gamma_q2": float(mu2_q / mu0_q), "max_err": float(err)
        })

    # 2C: Exact SU(3) highest-weight level statistics <r>
    print("  Exact SU(3) single-irrep highest-weight level statistics <r>:")
    # (i) 1 hole in SU(3) t-J at L=9
    L = 9
    R_H, _, _ = build_comoving_R(L, 3, "hole")
    n_sing = 3 ** (L - 1)
    scodes = np.arange(n_sing, dtype=np.int64)
    digits = np.zeros((n_sing, L - 1), dtype=np.int64)
    tmp = scodes.copy()
    for pos in range(L - 2, -1, -1):
        digits[:, pos] = tmp % 3; tmp //= 3
    counts = np.stack([(digits == f).sum(axis=1) for f in range(3)], axis=1)
    pow3 = [3 ** (L - 2 - pos) for pos in range(L - 1)]
    r_ex, c_ex, v_ex = [], [], []
    for pos in range(L - 2):
        a = digits[:, pos]; b = digits[:, pos + 1]
        dst = scodes + (b - a) * pow3[pos] + (a - b) * pow3[pos + 1]
        r_ex.append(dst); c_ex.append(scodes); v_ex.append(np.ones(n_sing))
    H_ex = sp.coo_matrix((np.concatenate(v_ex), (np.concatenate(r_ex), np.concatenate(c_ex))),
                         shape=(n_sing, n_sing)).tocsr()
    src = np.nonzero((counts[:, 0] == 4) & (counts[:, 1] == 3) & (counts[:, 2] == 1))[0]
    def build_Eh(u, v):
        rs, cs, vs = [], [], []
        for pos in range(L - 1):
            m = (digits[src, pos] == v)
            if np.any(m):
                rs.append(src[m] + (u - v) * pow3[pos]); cs.append(np.nonzero(m)[0]); vs.append(np.ones(m.sum()))
        ra = np.concatenate(rs); ca = np.concatenate(cs); va = np.concatenate(vs)
        ur, ir = np.unique(ra, return_inverse=True)
        return sp.coo_matrix((va, (ir, ca)), shape=(len(ur), len(src))).toarray()
    M = np.vstack([build_Eh(0, 1), build_Eh(1, 2)])
    _, sv, Vt = np.linalg.svd(M, full_matrices=True)
    Q_hw = Vt[np.sum(sv > 1e-10):].T
    R_hw = Q_hw.T @ R_H[src][:, src].toarray() @ Q_hw
    Ex_hw = Q_hw.T @ H_ex[src][:, src].toarray() @ Q_hw
    for Jv in [0.2, 0.5, 1.0, -1.0, 2.0]:
        rl = []
        for mk in range(1, (L + 1) // 2):
            K = 2.0 * np.pi * mk / L
            ev = np.linalg.eigvalsh(np.exp(-1j * K) * R_hw + np.exp(1j * K) * R_hw.conj().T + Jv * Ex_hw)
            de = np.diff(ev[int(0.1 * len(ev)):int(0.9 * len(ev))])
            de = de[de > 1e-9]
            rl.append(np.mean(np.minimum(de[:-1], de[1:]) / np.maximum(de[:-1], de[1:])))
        rm = float(np.mean(rl))
        print(f"    1 hole (L=9, irrep (1,2), HW=70, J/t={Jv:+4.1f}): <r> = {rm:.4f}")
        out["level_stats"].append({"system": "1_hole_SU3_tJ", "L": 9, "irrep": "(1,2)", "HW_dim": int(Q_hw.shape[1]), "J_over_t": Jv, "r_mean": rm})

    # (ii) 1 doublon at J=0 across L=8, 9, 10
    pairs = [(0, 1), (0, 2), (1, 2)]
    p_idx = {p: i for i, p in enumerate(pairs)}
    for L, tgt in [(8, (4, 3, 2)), (9, (5, 3, 2)), (10, (5, 4, 2))]:
        R_H, _, _ = build_comoving_R(L, 3, "doublon")
        n_sing = 3 ** (L - 1)
        scodes = np.arange(n_sing, dtype=np.int64)
        dig = np.zeros((n_sing, L - 1), dtype=np.int64)
        tmp = scodes.copy()
        for pos in range(L - 2, -1, -1):
            dig[:, pos] = tmp % 3; tmp //= 3
        cnt_s = np.stack([(dig == f).sum(axis=1) for f in range(3)], axis=1)
        pow3 = [3 ** (L - 2 - pos) for pos in range(L - 1)]
        src_l = []
        for di, (a, b) in enumerate(pairs):
            need = list(tgt); need[a] -= 1; need[b] -= 1
            m = (cnt_s[:, 0] == need[0]) & (cnt_s[:, 1] == need[1]) & (cnt_s[:, 2] == need[2])
            src_l.append(di * n_sing + np.nonzero(m)[0])
        src = np.concatenate(src_l)
        def build_Ed(u, v):
            ds = src // n_sing; ss = src % n_sing
            rs, cs, vs = [], [], []
            for pos in range(L - 1):
                m = (dig[ss, pos] == v)
                if np.any(m):
                    rs.append(ds[m] * n_sing + ss[m] + (u - v) * pow3[pos])
                    cs.append(np.nonzero(m)[0]); vs.append(np.ones(m.sum()))
            for di, (a, b) in enumerate(pairs):
                m = (ds == di)
                if not np.any(m): continue
                if v == a and u != b:
                    nd, sgn = (p_idx[(u, b)], 1.0) if u < b else (p_idx[(b, u)], -1.0)
                    rs.append(nd * n_sing + ss[m]); cs.append(np.nonzero(m)[0]); vs.append(sgn * np.ones(m.sum()))
                elif v == b and u != a:
                    nd, sgn = (p_idx[(a, u)], 1.0) if a < u else (p_idx[(u, a)], -1.0)
                    rs.append(nd * n_sing + ss[m]); cs.append(np.nonzero(m)[0]); vs.append(sgn * np.ones(m.sum()))
            ra = np.concatenate(rs); ca = np.concatenate(cs); va = np.concatenate(vs)
            ur, ir = np.unique(ra, return_inverse=True)
            return sp.coo_matrix((va, (ir, ca)), shape=(len(ur), len(src))).toarray()
        M = np.vstack([build_Ed(0, 1), build_Ed(1, 2)])
        _, sv, Vt = np.linalg.svd(M, full_matrices=True)
        Q_hw = Vt[np.sum(sv > 1e-10):].T
        R_sub = R_H[src][:, src].toarray()
        R_hw = Q_hw.T @ R_sub @ Q_hw
        leak = float(np.linalg.norm(R_sub @ Q_hw - Q_hw @ R_hw) / np.linalg.norm(R_sub @ Q_hw))
        rl = []
        for mk in range(1, (L + 1) // 2):
            K = 2.0 * np.pi * mk / L
            ev = np.linalg.eigvalsh(np.exp(-1j * K) * R_hw + np.exp(1j * K) * R_hw.conj().T)
            de = np.diff(ev[int(0.1 * len(ev)):int(0.9 * len(ev))])
            de = de[de > 1e-9]
            rl.append(np.mean(np.minimum(de[:-1], de[1:]) / np.maximum(de[:-1], de[1:])))
        rm = float(np.mean(rl))
        irrep = f"({tgt[0]-tgt[1]},{tgt[1]-tgt[2]})"
        print(f"    1 doublon (L={L:2d}, irrep {irrep}, HW={Q_hw.shape[1]:3d}, leak={leak:.1e}, J=0): <r> = {rm:.4f}")
        out["level_stats"].append({"system": "1_doublon_SU3_J0", "L": L, "irrep": irrep, "HW_dim": int(Q_hw.shape[1]), "leak": leak, "J_over_t": 0.0, "r_mean": rm})

    # (iii) Multi-defect L=6 open chain (2 doublons & 1 hole + 1 doublon, parity resolved)
    occ_f = [(), (0,), (1,), (2,), (0, 1), (0, 2), (1, 2)]
    n_occ = [len(x) for x in occ_f]
    Lm = 6
    pair_st = {(0, 1): 4, (0, 2): 5, (1, 2): 6}; sing_st = {0: 1, 1: 2, 2: 3}
    for name, Nh, Nd, tgt, Jlist in [
        ("2_doublons_SU3", 0, 2, (4, 3, 1), [0.0, 0.2]),
        ("1hole_1doublon_SU3", 1, 1, (3, 2, 1), [0.0, 0.2]),
    ]:
        states = []
        def rec(pos, ch, cd, c0, c1, c2, cur):
            rem = Lm - pos
            if ch > Nh or cd > Nd or ch + rem < Nh or cd + rem < Nd: return
            if c0 > tgt[0] or c1 > tgt[1] or c2 > tgt[2]: return
            if pos == Lm:
                if (c0, c1, c2) == tgt and ch == Nh and cd == Nd: states.append(tuple(cur))
                return
            for st in range(7):
                fs = occ_f[st]
                rec(pos + 1, ch + (st == 0), cd + (st >= 4), c0 + (0 in fs), c1 + (1 in fs), c2 + (2 in fs), cur + [st])
        rec(0, 0, 0, 0, 0, 0, [])
        st_idx = {s: i for i, s in enumerate(states)}
        # Raising ops E12, E23
        def build_Em(u, v):
            tmap = {}; rs, cs, vs = [], [], []
            for col, st in enumerate(states):
                for i in range(Lm):
                    fs = occ_f[st[i]]
                    if len(fs) == 1 and fs[0] == v:
                        ns = list(st); ns[i] = sing_st[u]
                        rs.append(tmap.setdefault(tuple(ns), len(tmap))); cs.append(col); vs.append(1.0)
                    elif len(fs) == 2:
                        a, b = fs
                        if v == a and u != b:
                            nd, sgn = (pair_st[(u, b)], 1.0) if u < b else (pair_st[(b, u)], -1.0)
                            ns = list(st); ns[i] = nd
                            rs.append(tmap.setdefault(tuple(ns), len(tmap))); cs.append(col); vs.append(sgn)
                        elif v == b and u != a:
                            nd, sgn = (pair_st[(a, u)], 1.0) if a < u else (pair_st[(u, a)], -1.0)
                            ns = list(st); ns[i] = nd
                            rs.append(tmap.setdefault(tuple(ns), len(tmap))); cs.append(col); vs.append(sgn)
            return sp.coo_matrix((vs, (rs, cs)), shape=(len(tmap), len(states))).toarray()
        M = np.vstack([build_Em(0, 1), build_Em(1, 2)])
        _, sv, Vt = np.linalg.svd(M, full_matrices=True)
        Q_hw = Vt[np.sum(sv > 1e-10):].T
        P_mat = np.zeros((len(states), len(states)))
        for col, st in enumerate(states):
            na = [n_occ[x] for x in st]
            sw = sum(na[i] * na[j] for i in range(Lm) for j in range(i + 1, Lm))
            P_mat[st_idx[tuple(st[::-1])], col] = -1.0 if (sw % 2 == 1) else 1.0
        ep, vp = np.linalg.eigh(Q_hw.T @ P_mat @ Q_hw)
        Q_p, Q_m = Q_hw @ vp[:, ep > 0], Q_hw @ vp[:, ep < 0]
        for Jv in Jlist:
            rs, cs, vs = [], [], []
            for idx, st in enumerate(states):
                for i in range(Lm - 1):
                    sL, sR = st[i], st[i + 1]; fL, fR = occ_f[sL], occ_f[sR]
                    if len(fL) == 1 and len(fR) == 0:
                        ns = list(st); ns[i] = 0; ns[i + 1] = sL; j = st_idx[tuple(ns)]
                        rs.extend([j, idx]); cs.extend([idx, j]); vs.extend([-1.0, -1.0])
                    elif len(fL) == 2 and len(fR) == 1:
                        a, b = fL; g = fR[0]
                        if a != g:
                            ns = list(st); ns[i] = sing_st[b]
                            ns[i + 1], sgn = (pair_st[(a, g)], -1.0) if a < g else (pair_st[(g, a)], +1.0)
                            j = st_idx[tuple(ns)]; rs.extend([j, idx]); cs.extend([idx, j]); vs.extend([-sgn, -sgn])
                        if b != g:
                            ns = list(st); ns[i] = sing_st[a]
                            ns[i + 1], sgn = (pair_st[(b, g)], +1.0) if b < g else (pair_st[(g, b)], -1.0)
                            j = st_idx[tuple(ns)]; rs.extend([j, idx]); cs.extend([idx, j]); vs.extend([-sgn, -sgn])
                    elif Jv != 0.0:
                        if len(fL) == 1 and len(fR) == 1 and sL != sR:
                            ns = list(st); ns[i] = sR; ns[i + 1] = sL; j = st_idx[tuple(ns)]
                            rs.extend([j, idx]); cs.extend([idx, idx]); vs.extend([Jv, -Jv])
                        elif (len(fL) == 2 and len(fR) == 0) or (len(fL) == 0 and len(fR) == 2):
                            ns = list(st); ns[i] = sR; ns[i + 1] = sL; j = st_idx[tuple(ns)]
                            rs.extend([j, idx]); cs.extend([idx, idx]); vs.extend([Jv, Jv])
            H = sp.coo_matrix((vs, (rs, cs)), shape=(len(states), len(states))).toarray()
            rp = []
            for Qs in [Q_p, Q_m]:
                ev = np.linalg.eigvalsh(Qs.T @ H @ Qs)
                de = np.diff(ev[int(0.1 * len(ev)):int(0.9 * len(ev))])
                de = de[de > 1e-9]
                rp.append(float(np.mean(np.minimum(de[:-1], de[1:]) / np.maximum(de[:-1], de[1:]))))
            print(f"    {name:18s} (L=6, HW={Q_hw.shape[1]}, J/t={Jv:.1f}): <r> = {np.mean(rp):.4f} (P+:{rp[0]:.4f}, P-:{rp[1]:.4f})")
            out["level_stats"].append({"system": name, "L": 6, "HW_dim": int(Q_hw.shape[1]), "J_over_t": Jv, "r_mean": float(np.mean(rp)), "r_plus": rp[0], "r_minus": rp[1]})

    # 2D: Large-L Chebyshev typicality for 1-doublon J=0 bare diffusivity kappa_D(N) with SEs
    print("  Large-L Chebyshev typicality for 1-doublon J=0 (per-defect Cc(t), Cq(t)/chi, Iq(t) -> kappa_D(N)):")
    runs_J0 = [
        (2, 10, 6.0, 16, 11),
        (3, 8,  6.0, 24, 12),
        (3, 10, 6.0, 16, 13),
        (3, 11, 6.0, 10, 14),
        (4, 7,  4.0, 16, 15),
        (5, 6,  4.0, 16, 16),
    ]
    for N, L, tmax, ns, seed in runs_J0:
        t0 = time.time()
        R_H, R_q, dim = build_comoving_R(L, N, "doublon")
        R_Hd, R_qd = R_H.getH().tocsr(), R_q.getH().tocsr()
        Eb = 4.2 if N >= 3 else 2.2
        dt = 0.05; nst = int(round(tmax / dt))
        ts = np.arange(nst + 1) * dt
        coeffs = cheb_coeffs(Eb, dt)
        chi_q = 2.0 / N
        rng = np.random.default_rng(seed)
        Ks = 2.0 * np.pi * (np.arange(ns) + rng.uniform(0, 1)) / ns
        Cc_s = np.zeros((ns, nst + 1)); Cq_s = np.zeros((ns, nst + 1))
        for s in range(ns):
            ph = np.exp(-1j * Ks[s])
            HK = (ph * R_H + np.conj(ph) * R_Hd) * (1.0 / Eb)
            JcK = -1j * ph * R_H + 1j * np.conj(ph) * R_Hd
            JqK = 1j * (ph * R_q - np.conj(ph) * R_qd)
            v = np.exp(1j * rng.uniform(0, 2 * np.pi, dim)) / np.sqrt(dim)
            wc, wq = JcK @ v, JqK @ v
            Cc_s[s, 0] = np.real(np.vdot(v, JcK @ wc))
            Cq_s[s, 0] = np.real(np.vdot(v, JqK @ wq)) / chi_q
            for it in range(1, nst + 1):
                v = cheb_step(HK, v, coeffs)
                wc = cheb_step(HK, wc, coeffs)
                wq = cheb_step(HK, wq, coeffs)
                Cc_s[s, it] = np.real(np.vdot(v, JcK @ wc))
                Cq_s[s, it] = np.real(np.vdot(v, JqK @ wq)) / chi_q
        Iq_s = np.array([[np.trapezoid(Cq_s[s, :k + 1], ts[:k + 1]) for k in range(nst + 1)] for s in range(ns)])
        Cc_m, Cc_se = np.mean(Cc_s, axis=0), np.std(Cc_s, axis=0, ddof=1) / np.sqrt(ns)
        Cq_m, Cq_se = np.mean(Cq_s, axis=0), np.std(Cq_s, axis=0, ddof=1) / np.sqrt(ns)
        Iq_m, Iq_se = np.mean(Iq_s, axis=0), np.std(Iq_s, axis=0, ddof=1) / np.sqrt(ns)
        t_chk = [0.0, 1.0, 2.0, 3.0, 4.0] + ([5.0, 6.0] if tmax >= 6.0 else [])
        idxs = [int(round(tc / dt)) for tc in t_chk]
        print(f"    N={N} L={L:2d} (dim={dim:6d}, {time.time()-t0:4.1f}s): "
              f"Cc(0,2,{int(tmax)})=({Cc_m[0]:.3f},{Cc_m[40]:.3f},{Cc_m[-1]:.3f}) | "
              f"Iq(2,4,{int(tmax)})=({Iq_m[40]:.3f}±{Iq_se[40]:.3f}, {Iq_m[80]:.3f}±{Iq_se[80]:.3f}, {Iq_m[-1]:.3f}±{Iq_se[-1]:.3f})")
        out["cheb_J0_correlators"][f"N={N}_L={L}"] = {
            "N": N, "L": L, "dim": dim, "n_samp": ns, "t_grid": t_chk,
            "Cc": [float(Cc_m[i]) for i in idxs], "Cc_se": [float(Cc_se[i]) for i in idxs],
            "Cq_over_chi": [float(Cq_m[i]) for i in idxs], "Cq_se": [float(Cq_se[i]) for i in idxs],
            "Iq": [float(Iq_m[i]) for i in idxs], "Iq_se": [float(Iq_se[i]) for i in idxs],
        }
    return out


# =============================================================================
# SECTION 3: THEOREM 3 — EXACT 2-BODY QUANTUM SCATTERING MATRICES
# =============================================================================
def run_section3_scattering():
    print("\n" + "=" * 82)
    print("SECTION 3: EXACT 2-BODY DEFECT-MAGNON QUANTUM S-MATRIX (THEOREM 3)")
    print("=" * 82)
    out = {"doublon_fock_err": None, "doublon_S_max_err": None, "doublon_averages": {}, "hole_magnon_R": []}

    # 3A: Verify 2-body doublon-magnon H(P) vs full comoving Fock space at L=5
    L_ring = 5; P_mom = 0.7; dim = 2 * L_ring - 1; s_wrap = -1.0
    R = np.zeros((dim, dim), dtype=np.complex128)
    R[2 * L_ring - 2, 0] = -s_wrap; R[L_ring - 1, 0] = +s_wrap
    for m in range(2, L_ring):
        R[m - 1, m] = +s_wrap
        R[(L_ring - 1) + (m - 1), (L_ring - 1) + m] = +s_wrap
    R[2 * L_ring - 2, 1] = +s_wrap; R[0, 1] = +s_wrap
    R[L_ring - 1, L_ring] = +s_wrap; R[0, L_ring] = -s_wrap
    H_2b = np.exp(-1j * P_mom) * R + np.exp(1j * P_mom) * R.conj().T

    R_full, _, _ = build_comoving_R(5, 3, "doublon")
    H_full = np.exp(-1j * P_mom) * R_full + np.exp(1j * P_mom) * R_full.getH()
    n_sing = 3 ** 4
    idx_l = [2 * n_sing] + [1 * n_sing + 1 * (3 ** (4 - m)) for m in range(1, 5)] + [0 * n_sing + 2 * (3 ** (4 - m)) for m in range(1, 5)]
    err_fock = float(np.linalg.norm(H_full[idx_l][:, idx_l].toarray() - H_2b))
    out["doublon_fock_err"] = err_fock
    assert err_fock < 1e-13

    # 3B: Exact arbitrary-(k_d, k_m) doublon-magnon S-matrix at J=0 (retaining exact total momentum P = k_d + k_m)
    # In the comoving frame (m = x_m - x_d, even-L convention s_wrap = +1):
    #   H = e^{-iP} R + e^{iP} R^dag,  <m-1|H|m> = e^{-iP},  <m+1|H|m> = e^{iP}.
    #   Incident wave from m < 0 moving right in m (k_d in (0, pi), v_m = +2 sin k_d > 0):
    #     z_in = e^{i k_m},  z_ref = e^{i(2 k_d + k_m)},  E = 2 cos(k_d).
    #   Symmetric (+) channel: t_+(k_d, k_m) = e^{-i k_m}, r_+ = 0.
    #   Antisymmetric (-) channel: solved by exact 3x3 system and exact closed-form (t_-, r_-, D).
    def solve_doublon_S_2D(kd, km):
        P = kd + km; E = 2.0 * np.cos(kd)
        zi = np.exp(1j * km); zr = np.exp(1j * (2.0 * kd + km))
        A = np.array([
            [1.0, zi, -np.sqrt(2)],
            [1.0 / zr, 1.0, -np.sqrt(2)],
            [np.sqrt(2) * np.exp(1j * P) / zr, np.sqrt(2) * np.exp(-1j * P) * zi, -E]
        ], dtype=np.complex128)
        b = np.array([-1.0, -1.0 / zi, -np.sqrt(2) * np.exp(1j * P) / zi], dtype=np.complex128)
        rm, tm, _ = np.linalg.solve(A, b)
        tp = np.exp(-1j * km)
        D = (np.exp(1j * (3 * kd + km)) * np.cos(kd) + np.exp(1j * (2 * kd + 2 * km))
             - 2.0 * np.exp(1j * (2 * kd + km)) - np.exp(1j * (kd + km)) * np.cos(kd) + 1.0)
        rm_cl = -(np.exp(1j * (2 * kd + km)) - 1.0) * (np.exp(1j * km) - 1.0) * np.exp(2j * kd) / D
        tm_cl = (np.exp(1j * (kd + km)) - np.cos(kd)) * (np.exp(2j * kd) - 1.0) * np.exp(1j * kd) / D
        return tp, tm, rm, tm_cl, rm_cl

    max_s_err = 0.0
    max_unit_err = 0.0
    max_km0_err = 0.0
    for kd in np.linspace(0.15, np.pi - 0.15, 25):
        for km in [0.0, 0.001, 0.1, 0.5, -kd, 1.7, np.pi]:
            tp, tm, rm, tm_cl, rm_cl = solve_doublon_S_2D(kd, km)
            max_s_err = max(max_s_err, abs(tm - tm_cl), abs(rm - rm_cl))
            max_unit_err = max(max_unit_err, abs(abs(tm) ** 2 + abs(rm) ** 2 - 1.0))
            if km == 0.0:
                max_km0_err = max(max_km0_err, abs(tm - 1.0), abs(rm))
    out["doublon_S_max_err"] = float(max_s_err)
    out["doublon_unitarity_max_err"] = float(max_unit_err)
    out["doublon_km0_SU3_err"] = float(max_km0_err)
    assert max_s_err < 1e-13 and max_unit_err < 1e-13 and max_km0_err < 1e-13

    # Verify small-km Goldstone asymptotic expansion: |t21|^2 = km^2, P_refl = km^2/(2 sin^2 kd), P_swap = km^2(1 + 1/(4 sin^2 kd))
    goldstone_checks = []
    km_g = 1e-3
    for kd in [0.5, 1.0, np.pi / 2]:
        tp, tm, rm, _, _ = solve_doublon_S_2D(kd, km_g)
        t21 = 0.5 * (tp - tm); r11 = 0.5 * rm; r21 = -0.5 * rm
        P_sw = float(abs(t21) ** 2 + abs(r21) ** 2); P_rf = float(abs(r11) ** 2 + abs(r21) ** 2)
        sw_th = float(km_g ** 2 * (1.0 + 0.25 / (np.sin(kd) ** 2)))
        rf_th = float(km_g ** 2 * (0.5 / (np.sin(kd) ** 2)))
        goldstone_checks.append({
            "k_d": float(kd), "k_m": km_g,
            "t21_sq_over_km2": float(abs(t21) ** 2 / km_g ** 2),
            "P_refl_over_km2": P_rf / km_g ** 2, "P_refl_th": rf_th / km_g ** 2,
            "P_swap_over_km2": P_sw / km_g ** 2, "P_swap_th": sw_th / km_g ** 2,
        })
    out["doublon_goldstone_small_km"] = goldstone_checks

    # Localized magnon (km-average at kd=pi/2) AND P=0 counter-propagating slice (km = -kd)
    kms_loc = np.linspace(-np.pi, np.pi, 4000, endpoint=False)
    sw_loc, rf_loc = [], []
    for km in kms_loc:
        tp, tm, rm, _, _ = solve_doublon_S_2D(np.pi / 2, km)
        sw_loc.append(abs(0.5 * (tp - tm)) ** 2 + abs(0.5 * rm) ** 2)
        rf_loc.append(0.5 * abs(rm) ** 2)
    avg_sw_P0_u = 1.0 - 1.0 / (2.0 * np.sqrt(2.0))
    avg_sw_P0_f = 1.0 - np.arcsinh(1.0) / (2.0 * np.sqrt(2.0))
    out["doublon_averages"] = {
        "localized_kd_pi2_P_swap": float(np.mean(sw_loc)),
        "localized_kd_pi2_P_refl": float(np.mean(rf_loc)),
        "P0_slice_P_swap_uniform": float(avg_sw_P0_u),
        "P0_slice_P_refl_uniform": float(1.0 - avg_sw_P0_u),
        "P0_slice_P_swap_flux": float(avg_sw_P0_f),
        "P0_slice_P_refl_flux": float(1.0 - avg_sw_P0_f),
    }
    print(f"  2-body doublon-magnon Fock err = {err_fock:.2e}, exact 2D S-matrix err = {max_s_err:.2e}, SU(3) k_m=0 err = {max_km0_err:.2e}")
    print(f"  Goldstone k_m=1e-3 (k_d=pi/2): |t21|^2/k_m^2={goldstone_checks[-1]['t21_sq_over_km2']:.6f}, "
          f"P_swap/k_m^2={goldstone_checks[-1]['P_swap_over_km2']:.6f} (1.25), P_refl/k_m^2={goldstone_checks[-1]['P_refl_over_km2']:.6f} (0.50)")
    print(f"  Localized magnon (k_d=pi/2, k_m-avg): <P_swap>={np.mean(sw_loc):.6f}, <P_refl>={np.mean(rf_loc):.6f} | "
          f"P=0 slice: <P_swap>_unif={avg_sw_P0_u:.6f}, <P_swap>_flux={avg_sw_P0_f:.6f}")

    # 3C: Exact finite-J hole-magnon reflection probability R_hole(k_h, k_m)
    def exact_hole_R(k_h, k_m, Jv):
        P = k_h + k_m
        tau_L = -np.exp(-1j * P) + Jv
        tau_R = np.conj(tau_L)
        E = -2.0 * np.cos(k_h) + 2.0 * Jv * (np.cos(k_m) - 1.0)
        z1 = np.exp(1j * k_m)
        z2 = (tau_R / tau_L) * np.exp(-1j * k_m)
        A = np.array([
            [(E + Jv) * z2 - tau_L * z2**2, np.exp(1j * P)],
            [np.exp(-1j * P) * z2, (E + Jv) - tau_R / z1]
        ], dtype=np.complex128)
        b = np.array([-(E + Jv) * z1 + tau_L * z1**2, -np.exp(-1j * P) * z1], dtype=np.complex128)
        r_a, t_a = np.linalg.solve(A, b)
        assert abs(abs(r_a)**2 + abs(t_a)**2 - 1.0) < 1e-12
        return float(abs(r_a) ** 2)

    for Jv in [0.0, 0.05, 0.2, 0.5, 1.0]:
        for km in [0.5, 0.2, 0.1, 0.05]:
            R_ex = exact_hole_R(np.pi / 2, km, Jv)
            R_as = float(4.0 * (Jv ** 2) * (np.sin(km / 2.0) ** 2))
            out["hole_magnon_R"].append({"J_over_t": Jv, "k_m": km, "R_exact": R_ex, "R_asymptotic": R_as})
        R01 = exact_hole_R(np.pi / 2, 0.1, Jv)
        print(f"  Hole-magnon (k_h=pi/2, k_m=0.1, J/t={Jv:.2f}): R_exact={R01:.4e} vs 4(J/t)^2 sin^2(k_m/2)={4*Jv**2*np.sin(0.05)**2:.4e}")
    return out


# =============================================================================
# SECTION 4: MICROSCOPIC FINITE-J GREEN-KUBO, OPEN-CHAIN DW QUENCH
# =============================================================================
def build_clean_suN_exchange(L, N):
    dim = N ** L
    states = np.arange(dim, dtype=np.int64)
    digits = np.zeros((dim, L), dtype=np.int64)
    tmp = states.copy()
    for pos in range(L - 1, -1, -1):
        digits[:, pos] = tmp % N; tmp //= N
    powN = [N ** (L - 1 - pos) for pos in range(L)]
    q_flav = np.zeros(N); q_flav[0] = 1.0; q_flav[N - 1] = -1.0
    rH, cH, vH, rq, cq, vq = [], [], [], [], [], []
    for j in range(L):
        jn = (j + 1) % L
        a = digits[:, j]; b = digits[:, jn]
        dst = states + (b - a) * powN[j] + (a - b) * powN[jn]
        rH.append(dst); cH.append(states); vH.append(np.ones(dim))
        dq = q_flav[b] - q_flav[a]; nz = dq != 0
        rq.append(dst[nz]); cq.append(states[nz]); vq.append(1j * dq[nz])
    return (sp.coo_matrix((np.concatenate(vH), (np.concatenate(rH), np.concatenate(cH))), shape=(dim, dim)).tocsr(),
            sp.coo_matrix((np.concatenate(vq), (np.concatenate(rq), np.concatenate(cq))), shape=(dim, dim)).tocsr(), dim)


def build_open_0or1(L, N, mode, Jv):
    q_flav = np.zeros(N); q_flav[0] = 1.0; q_flav[N - 1] = -1.0
    if mode == "clean":
        dim = N ** L; states = np.arange(dim, dtype=np.int64)
        digits = np.zeros((dim, L), dtype=np.int64); tmp = states.copy()
        for pos in range(L - 1, -1, -1): digits[:, pos] = tmp % N; tmp //= N
        powN = [N ** (L - 1 - pos) for pos in range(L)]
        rs, cs, vs = [], [], []
        if Jv != 0.0:
            for i in range(L - 1):
                a = digits[:, i]; b = digits[:, i + 1]; m = (a != b); s = states[m]
                d = s + (b[m] - a[m]) * powN[i] + (a[m] - b[m]) * powN[i + 1]
                rs.extend([d, s]); cs.extend([s, s]); vs.extend([Jv * np.ones(len(s)), -Jv * np.ones(len(s))])
        H = sp.coo_matrix((np.concatenate(vs), (np.concatenate(rs), np.concatenate(cs))), shape=(dim, dim)).tocsr()
        return H, q_flav[digits], dim
    pairs = [(a, b) for a in range(N) for b in range(a + 1, N)]
    p_idx = {p: i for i, p in enumerate(pairs)}
    n_def = 1 if mode == "hole" else len(pairs); n_sing = N ** (L - 1); dim = L * n_def * n_sing
    powN = [N ** (L - 2 - m) for m in range(L - 1)]
    scodes = np.arange(n_sing, dtype=np.int64); s_dig = np.zeros((n_sing, L - 1), dtype=np.int64); tmp = scodes.copy()
    for m in range(L - 2, -1, -1): s_dig[:, m] = tmp % N; tmp //= N
    def idx_of(pos, dst, sc): return (pos * n_def + dst) * n_sing + sc
    rs, cs, vs = [], [], []
    for pos in range(L - 1):
        pN = powN[pos]; g_arr = s_dig[:, pos]; base_sc = scodes - g_arr * pN
        if mode == "hole":
            src = idx_of(pos, 0, scodes); dst = idx_of(pos + 1, 0, scodes)
            rs.extend([dst, src]); cs.extend([src, dst]); vs.extend([-np.ones(n_sing), -np.ones(n_sing)])
        else:
            for di, (a, b) in enumerate(pairs):
                s_all = idx_of(pos, di, scodes)
                for g in range(N):
                    if g != a:
                        m = (g_arr == g); nd, sgn = (p_idx[(a, g)], -1.0) if a < g else (p_idx[(g, a)], +1.0)
                        s2 = s_all[m]; d2 = idx_of(pos + 1, nd, base_sc[m] + b * pN)
                        rs.extend([d2, s2]); cs.extend([s2, d2]); vs.extend([-sgn * np.ones(len(s2)), -sgn * np.ones(len(s2))])
                    if g != b:
                        m = (g_arr == g); nd, sgn = (p_idx[(b, g)], +1.0) if b < g else (p_idx[(g, b)], -1.0)
                        s2 = s_all[m]; d2 = idx_of(pos + 1, nd, base_sc[m] + a * pN)
                        rs.extend([d2, s2]); cs.extend([s2, d2]); vs.extend([-sgn * np.ones(len(s2)), -sgn * np.ones(len(s2))])
    if Jv != 0.0:
        for pos in range(L):
            for i in range(L - 1):
                if i == pos or i + 1 == pos: continue
                m1 = i if i < pos else i - 1; m2 = m1 + 1
                a = s_dig[:, m1]; b = s_dig[:, m2]; mask = (a != b); sc_m = scodes[mask]
                sc_sw = sc_m + (b[mask] - a[mask]) * powN[m1] + (a[mask] - b[mask]) * powN[m2]
                for di in range(n_def):
                    si = idx_of(pos, di, sc_m); di_t = idx_of(pos, di, sc_sw)
                    rs.extend([di_t, si]); cs.extend([si, si]); vs.extend([Jv * np.ones(len(si)), -Jv * np.ones(len(si))])
    H = sp.coo_matrix((np.concatenate(vs), (np.concatenate(rs), np.concatenate(cs))), shape=(dim, dim)).tocsr()
    Q_s = np.zeros((dim, L)); q_s = q_flav[s_dig]
    q_d = np.array([0.0]) if mode == "hole" else np.array([q_flav[a] + q_flav[b] for a, b in pairs])
    for pos in range(L):
        for di in range(n_def):
            i0 = (pos * n_def + di) * n_sing; i1 = i0 + n_sing
            Q_s[i0:i1, pos] = q_d[di]
            if pos > 0: Q_s[i0:i1, :pos] = q_s[:, :pos]
            if pos < L - 1: Q_s[i0:i1, pos + 1:] = q_s[:, pos:]
    return H, Q_s, dim


def run_section4_finiteJ_and_dw():
    print("\n" + "=" * 82)
    print("SECTION 4: FINITE-J GREEN-KUBO, OPEN-CHAIN DW QUENCH")
    print("=" * 82)
    out = {"finiteJ_green_kubo": {}, "open_chain_dw": {}}

    # 4A: Finite-J Green-Kubo in comoving frame (t=1, J/t = 0.2 and 1.0)
    print("  4A. Finite-J Green-Kubo D_tot(t), D_hop(t), D_ex(t) [real-space per-site units]:")
    dt = 0.05; tmax = 10.0; nst = int(round(tmax / dt)); ts = np.arange(nst + 1) * dt
    t_pts = [2.0, 4.0, 6.0, 10.0]; t_idx = [int(round(x / dt)) for x in t_pts]

    # Clean SU(3) L=9 (matched size) and L=10 baselines
    for L_cl, ns_cl in [(9, 16), (10, 12)]:
        H_cl, Jq_cl, dim_cl = build_clean_suN_exchange(L_cl, 3)
        chi_cl = 2.0 / 3.0
        for Jv in [0.2, 1.0]:
            t0 = time.time()
            Eb = Jv * (L_cl + 0.5); coeffs = cheb_coeffs(Eb, dt)
            H_sc = H_cl * (Jv / Eb); Jq_sc = Jq_cl * Jv
            rng = np.random.default_rng(99 if L_cl == 10 else 98)
            D_s = np.zeros((ns_cl, nst + 1))
            for s in range(ns_cl):
                v = np.exp(1j * rng.uniform(0, 2 * np.pi, dim_cl)) / np.sqrt(dim_cl)
                w = Jq_sc @ v; cq = np.zeros(nst + 1)
                cq[0] = np.real(np.vdot(v, Jq_sc @ w))
                for it in range(1, nst + 1):
                    v = cheb_step(H_sc, v, coeffs); w = cheb_step(H_sc, w, coeffs)
                    cq[it] = np.real(np.vdot(v, Jq_sc @ w))
                cq /= (L_cl * chi_cl)
                D_s[s] = [np.trapezoid(cq[:k + 1], ts[:k + 1]) for k in range(nst + 1)]
            Dm, Dse = np.mean(D_s, axis=0), np.std(D_s, axis=0, ddof=1) / np.sqrt(ns_cl)
            print(f"    CLEAN SU(3) L={L_cl:2d} J={Jv:.1f} ({time.time()-t0:4.1f}s): "
                  f"D(2,4,6,10)=({Dm[40]:.4f}±{Dse[40]:.4f}, {Dm[80]:.4f}±{Dse[80]:.4f}, "
                  f"{Dm[120]:.4f}±{Dse[120]:.4f}, {Dm[200]:.4f}±{Dse[200]:.4f}) | sig(10)={chi_cl*Dm[200]:.4f}")
            out["finiteJ_green_kubo"][f"clean_SU3_L{L_cl}_J={Jv:.1f}"] = {
                "chi_q": float(chi_cl), "t_grid": t_pts,
                "D_tot": [float(Dm[i]) for i in t_idx], "D_tot_se": [float(Dse[i]) for i in t_idx],
                "sigma_tot": [float(chi_cl * Dm[i]) for i in t_idx], "sigma_tot_se": [float(chi_cl * Dse[i]) for i in t_idx],
            }

    # 1-defect finite-J runs (L=9 for SU(3), L=10 for SU(2))
    runs_fJ = [
        (9, 3, "hole",    0.0, 16, 71),
        (9, 3, "hole",    0.2, 16, 72),
        (9, 3, "hole",    1.0, 16, 73),
        (9, 3, "doublon", 0.0, 12, 74),
        (9, 3, "doublon", 0.2, 12, 75),
        (9, 3, "doublon", 1.0, 12, 76),
        (10, 2, "hole",   0.2, 16, 77),
        (10, 2, "doublon",0.2, 16, 78),
    ]
    for L, N, dtype, Jv, ns, seed in runs_fJ:
        t0 = time.time()
        R_H, R_q, dim = build_comoving_R(L, N, dtype)
        R_Hd, R_qd = R_H.getH().tocsr(), R_q.getH().tocsr()
        n_def = 1 if dtype == "hole" else N * (N - 1) // 2
        n_sing = N ** (L - 1)
        scodes = np.arange(n_sing, dtype=np.int64)
        digits = np.zeros((n_sing, L - 1), dtype=np.int64); tmp = scodes.copy()
        for pos in range(L - 2, -1, -1): digits[:, pos] = tmp % N; tmp //= N
        powN = [N ** (L - 2 - pos) for pos in range(L - 1)]
        q_flav = np.zeros(N); q_flav[0] = 1.0; q_flav[N - 1] = -1.0
        rex, cex, vex, rjq, cjq, vjq = [], [], [], [], [], []
        for pos in range(L - 2):
            a = digits[:, pos]; b = digits[:, pos + 1]
            dst = scodes + (b - a) * powN[pos] + (a - b) * powN[pos + 1]
            rex.append(dst); cex.append(scodes); vex.append(np.ones(n_sing))
            dq = q_flav[b] - q_flav[a]; nz = dq != 0
            rjq.append(dst[nz]); cjq.append(scodes[nz]); vjq.append(1j * dq[nz])
        H_ex = sp.kron(sp.eye(n_def, format="csr"),
                       sp.coo_matrix((np.concatenate(vex), (np.concatenate(rex), np.concatenate(cex))), shape=(n_sing, n_sing)).tocsr(),
                       format="csr")
        Jq_ex = sp.kron(sp.eye(n_def, format="csr"),
                        sp.coo_matrix((np.concatenate(vjq), (np.concatenate(rjq), np.concatenate(cjq))), shape=(n_sing, n_sing)).tocsr(),
                        format="csr")
        Eb = (4.2 if (dtype == "doublon" and N >= 3) else 2.2) + abs(Jv) * (L - 2) + 0.5
        coeffs = cheb_coeffs(Eb, dt)
        q2_def = 0.0 if dtype == "hole" else 4.0 * (N - 2) / (N * (N - 1))
        chi_q = ((L - 1) * (2.0 / N) + q2_def) / L
        rng = np.random.default_rng(seed)
        Ks = 2.0 * np.pi * (np.arange(ns) + rng.uniform(0, 1)) / ns
        Dt_s = np.zeros((ns, nst + 1)); Dh_s = np.zeros((ns, nst + 1)); De_s = np.zeros((ns, nst + 1))
        for s in range(ns):
            ph = np.exp(-1j * Ks[s])
            HK = (ph * R_H + np.conj(ph) * R_Hd + Jv * H_ex) * (1.0 / Eb)
            Jq_h = 1j * (ph * R_q - np.conj(ph) * R_qd); Jq_e = Jv * Jq_ex; Jq_t = Jq_h + Jq_e
            v = np.exp(1j * rng.uniform(0, 2 * np.pi, dim)) / np.sqrt(dim)
            wt, wh, we = Jq_t @ v, Jq_h @ v, Jq_e @ v
            ct, ch, ce = np.zeros(nst + 1), np.zeros(nst + 1), np.zeros(nst + 1)
            ct[0] = np.real(np.vdot(v, Jq_t @ wt)); ch[0] = np.real(np.vdot(v, Jq_h @ wh)); ce[0] = np.real(np.vdot(v, Jq_e @ we))
            for it in range(1, nst + 1):
                v = cheb_step(HK, v, coeffs); wt = cheb_step(HK, wt, coeffs)
                wh = cheb_step(HK, wh, coeffs); we = cheb_step(HK, we, coeffs)
                ct[it] = np.real(np.vdot(v, Jq_t @ wt)); ch[it] = np.real(np.vdot(v, Jq_h @ wh)); ce[it] = np.real(np.vdot(v, Jq_e @ we))
            ct /= (L * chi_q); ch /= (L * chi_q); ce /= (L * chi_q)
            Dt_s[s] = [np.trapezoid(ct[:k + 1], ts[:k + 1]) for k in range(nst + 1)]
            Dh_s[s] = [np.trapezoid(ch[:k + 1], ts[:k + 1]) for k in range(nst + 1)]
            De_s[s] = [np.trapezoid(ce[:k + 1], ts[:k + 1]) for k in range(nst + 1)]
        Dtm, Dtse = np.mean(Dt_s, axis=0), np.std(Dt_s, axis=0, ddof=1) / np.sqrt(ns)
        Dhm, Dhse = np.mean(Dh_s, axis=0), np.std(Dh_s, axis=0, ddof=1) / np.sqrt(ns)
        Dem, Dese = np.mean(De_s, axis=0), np.std(De_s, axis=0, ddof=1) / np.sqrt(ns)
        print(f"    SU({N}) L={L:2d} 1-{dtype:7s} J={Jv:.1f} ({time.time()-t0:4.1f}s) | "
              f"D_tot(2,4,6,10)=({Dtm[40]:.4f},{Dtm[80]:.4f},{Dtm[120]:.4f},{Dtm[200]:.4f}) | "
              f"D_ex(4,10)=({Dem[80]:.4f},{Dem[200]:.4f}) | sig_ex(4,10)=({chi_q*Dem[80]:.4f},{chi_q*Dem[200]:.4f})")
        out["finiteJ_green_kubo"][f"SU{N}_L{L}_1{dtype}_J={Jv:.1f}"] = {
            "chi_q": float(chi_q), "t_grid": t_pts,
            "D_tot": [float(Dtm[i]) for i in t_idx], "D_tot_se": [float(Dtse[i]) for i in t_idx],
            "D_hop": [float(Dhm[i]) for i in t_idx], "D_hop_se": [float(Dhse[i]) for i in t_idx],
            "D_ex": [float(Dem[i]) for i in t_idx], "D_ex_se": [float(Dese[i]) for i in t_idx],
            "sigma_tot": [float(chi_q * Dtm[i]) for i in t_idx], "sigma_tot_se": [float(chi_q * Dtse[i]) for i in t_idx],
            "sigma_hop": [float(chi_q * Dhm[i]) for i in t_idx], "sigma_hop_se": [float(chi_q * Dhse[i]) for i in t_idx],
            "sigma_ex": [float(chi_q * Dem[i]) for i in t_idx], "sigma_ex_se": [float(chi_q * Dese[i]) for i in t_idx],
        }

    # 4B: Open-chain domain-wall quench (SU(2) L=8 exact ED; SU(3) L=6, 7)
    print("\n  4B. Open-chain domain-wall quench P(t)/q0 and spatial profile q(r, t=2)/q0:")
    ts_dw = np.linspace(0.0, 4.0, 41); dt_dw = 0.1
    t_dw_pts = [0.5, 1.0, 2.0, 3.0, 4.0]; i_dw = [5, 10, 20, 30, 40]
    for N, L in [(2, 8), (3, 6), (3, 7)]:
        for Jv in [0.0, 0.2]:
            for mode in ["clean", "hole", "doublon"]:
                if mode == "clean" and Jv == 0.0: continue
                H, Q_s, dim = build_open_0or1(L, N, mode, Jv)
                Q_R = np.sum(Q_s[:, L // 2:], axis=1)
                Q_diff = np.sum(Q_s[:, :L // 2], axis=1) - Q_R
                chi_q = float(np.mean(Q_s ** 2)); QR2 = float(np.mean(Q_R ** 2))
                if dim <= 1500:
                    ev, ec = np.linalg.eigh(H.toarray())
                    W = (ec.T @ (Q_R[:, None] * ec)) ** 2; dE = ev[:, None] - ev[None, :]
                    P_q0 = np.array([2.0 * (QR2 - np.sum(W * np.cos(dE * tv)) / dim) / chi_q for tv in ts_dw])
                    P_se = np.zeros_like(P_q0)
                    U2 = (ec * np.exp(-1j * ev * 2.0)) @ ec.T
                    prof2 = (Q_s.T @ ((np.abs(U2) ** 2) @ Q_diff)) / (dim * chi_q)
                    meth = "exact"
                else:
                    Eb = (4.2 if (mode == "doublon" and N >= 3) else 2.2) + abs(Jv) * L + 0.5
                    H_sc = H * (1.0 / Eb); coeffs = cheb_coeffs(Eb, dt_dw)
                    rng = np.random.default_rng(101); ns = 24
                    Ps = np.zeros((ns, len(ts_dw))); profs = np.zeros((ns, L))
                    for s in range(ns):
                        v = np.exp(1j * rng.uniform(0, 2 * np.pi, dim)) / np.sqrt(dim)
                        w = Q_R * v; wd = Q_diff * v
                        c = np.zeros(len(ts_dw)); c[0] = np.real(np.vdot(v, Q_R * w))
                        for it in range(1, len(ts_dw)):
                            v = cheb_step(H_sc, v, coeffs); w = cheb_step(H_sc, w, coeffs); wd = cheb_step(H_sc, wd, coeffs)
                            c[it] = np.real(np.vdot(v, Q_R * w))
                            if it == 20:
                                profs[s] = np.real(np.sum(np.conj(v)[:, None] * Q_s * wd[:, None], axis=0)) / chi_q
                        Ps[s] = 2.0 * (QR2 - c) / chi_q
                    P_q0 = np.mean(Ps, axis=0); P_se = np.std(Ps, axis=0, ddof=1) / np.sqrt(ns)
                    prof2 = np.mean(profs, axis=0)
                    meth = f"Cheb({ns})"
                print(f"    SU({N}) L={L} J={Jv:.1f} {mode:7s} ({meth:8s}) | P/q0(1,2,4)=({P_q0[10]:.4f},{P_q0[20]:.4f},{P_q0[40]:.4f}) | q(t=2)={np.round(prof2,3)}")
                out["open_chain_dw"][f"SU{N}_L{L}_J={Jv:.1f}_{mode}"] = {
                    "method": meth, "t_grid": t_dw_pts,
                    "P_over_q0": [float(P_q0[i]) for i in i_dw], "P_se": [float(P_se[i]) for i in i_dw],
                    "profile_t2": [float(x) for x in prof2],
                }

    return out


def main():
    t_start = time.time()
    results = {
        "section1_holes": run_section1_holes(),
        "section2_doublons": run_section2_doublons(),
        "section3_scattering": run_section3_scattering(),
        "section4_finiteJ_and_dw": run_section4_finiteJ_and_dw(),
    }
    results["total_runtime_s"] = float(time.time() - t_start)
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data_pc001393.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nALL SECTIONS COMPLETE in {results['total_runtime_s']:.1f}s. Saved {out_path} ({os.path.getsize(out_path)/1e3:.1f} KB).")


if __name__ == "__main__":
    main()

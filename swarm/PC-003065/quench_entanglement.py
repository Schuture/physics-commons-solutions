#!/usr/bin/env python3
"""
Closed-system unitary quench entanglement dynamics and exact Haar-TL / Read-Saleur
entanglement structure in the matched all-mobile sector K_PF(empty) (PC-003065).

Compares:
  1. Exact Read-Saleur / Temperley-Lieb irrep decomposition of K_PF(empty) up to L=100
     (generating function, typical dot density 1/sqrt(2), link-state entropy density -> H_2((2+sqrt(2))/4) = 0.416495).
  2. Maximum-scrambling Haar-TL unitaries U = bigoplus_lambda (U_lambda x I_{V_lambda})
     and exact concavity upper bound S_1(Tr_B rho_Haar_TL(|psi_0>)) for L=4, 6, 8, 10.
  3. Matched unitary quench dynamics e^{-i H t}|psi_0> from uniformly sampled product states
     in K_PF(empty) for H_TL vs H_PF (identical bond Frobenius norm ||h_j||_F = 3|J_j|):
     - L=4, 6, 8, 10 via exact diagonalization (positive bounded J_j, uniform J_j=1,
       weakly disordered J_j, and zero-mean T=inf J_j).
     - L=12 (dim=23,823) via sparse Krylov expm_multiply (t = 5, 20, 80, 150).
  4. Non-fragmented staggered-SU(3) control in Q^a = 0 at L=4, 6.

Run with:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 quench_entanglement.py
"""
import json
import os
import time
from math import comb, log, sqrt

import numpy as np
from scipy.linalg import eigh, svd
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import expm_multiply
from scipy.stats import unitary_group


def D_tl(L, n):
    if n < 0 or n > L or (L - n) % 2 != 0:
        return 0
    k = (L - n) // 2
    return comb(L, k) - (comb(L, k - 1) if k >= 1 else 0)


def exact_link_state_asymptotics(Kmax=50):
    """Exact generating-function multiplicities d_emp[lambda] and link-state entropy density up to L=2*Kmax."""
    dp = {0: 1}
    D_pf = [1]
    for step in range(1, 2 * Kmax + 1):
        ndp = {}
        for d, c in dp.items():
            if d == 0:
                ndp[1] = ndp.get(1, 0) + 3 * c
            else:
                ndp[d - 1] = ndp.get(d - 1, 0) + c
                ndp[d + 1] = ndp.get(d + 1, 0) + 2 * c
        dp = ndp
        if step % 2 == 0:
            D_pf.append(dp.get(0, 0))
    d_emp = [0] * (Kmax + 1)
    for k in range(Kmax + 1):
        d_emp[k] = D_pf[k] - sum(D_tl(2 * k, 2 * l) * d_emp[l] for l in range(k))

    # Verify generating function 4 / (1 + u + 3*sqrt(1 - 6u + u^2)) numerically at u = 0.05
    u = 0.05
    gf_series = sum(d_emp[k] * (u ** k) for k in range(Kmax + 1))
    gf_exact = 4.0 / (1.0 + u + 3.0 * sqrt(1.0 - 6.0 * u + u * u))
    assert abs(gf_series - gf_exact) < 1e-12

    rows = []
    for k in [2, 3, 4, 5, 6, 10, 20, 30, 50]:
        L = 2 * k
        h = k
        link_ent = 0.0
        hq_ent = 0.0
        p_lams = []
        for l in range(k + 1):
            n = 2 * l
            D = D_tl(L, n)
            p_l = D * d_emp[l] / D_pf[k]
            p_lams.append(p_l)
            qs = []
            for a in range(h % 2, h + 1, 2):
                Da = D_tl(h, a)
                sumb = sum(D_tl(h, b) for b in range(abs(a - n), min(h, a + n) + 1, 2))
                qa = Da * sumb / D
                if qa > 0:
                    qs.append((qa, Da))
            hq_ent += p_l * (-sum(qa * log(qa) for qa, _ in qs))
            link_ent += p_l * sum(qa * log(Da) for qa, Da in qs)
        H_p = -sum(p * log(p) for p in p_lams if p > 0)
        rows.append({
            "L": L,
            "h": h,
            "D_PF_empty": int(D_pf[k]) if k <= 10 else float(D_pf[k]),
            "d_EFS": int(d_emp[k]) if k <= 10 else float(d_emp[k]),
            "EFS_fraction": float(d_emp[k] / D_pf[k]),
            "link_entropy_per_h": float(link_ent / h),
            "H_q_per_h": float(hq_ent / h),
            "H_p_lam_per_h": float(H_p / h),
        })
    p_asym = (2.0 + sqrt(2.0)) / 4.0
    s_link_inf = -(p_asym * log(p_asym) + (1.0 - p_asym) * log(1.0 - p_asym))
    return {
        "d_emp_first_11": [int(x) for x in d_emp[:11]],
        "gf_check_err_u005": abs(gf_series - gf_exact),
        "s_link_asymptotic": s_link_inf,
        "s_PF_page_asymptotic": log(2.0 * sqrt(2.0)),
        "s_SU3_page_asymptotic": log(3.0),
        "table": rows,
    }


def get_empty_pf_states(L):
    states, seq, stack = [], [0] * L, []

    def dfs(pos):
        rem = L - pos
        if len(stack) > rem:
            return
        if pos == L:
            states.append(tuple(seq))
            return
        for c in (0, 1, 2):
            seq[pos] = c
            if stack and stack[-1] == c:
                stack.pop()
                dfs(pos + 1)
                stack.append(c)
            elif len(stack) + 1 <= rem - 1:
                stack.append(c)
                dfs(pos + 1)
                stack.pop()

    dfs(0)
    return states


def bipartite_indices(states, L):
    h = L // 2
    dim = len(states)
    left_map, right_map = {}, {}
    left_idx = np.empty(dim, dtype=np.int32)
    right_idx = np.empty(dim, dtype=np.int32)
    for i, s in enumerate(states):
        ls, rs = s[:h], s[h:]
        if ls not in left_map:
            left_map[ls] = len(left_map)
        if rs not in right_map:
            right_map[rs] = len(right_map)
        left_idx[i] = left_map[ls]
        right_idx[i] = right_map[rs]
    return left_idx, right_idx, len(left_map), len(right_map)


def half_chain_EE(psi, left_idx, right_idx, nL, nR):
    M = np.zeros((nL, nR), dtype=psi.dtype)
    M[left_idx, right_idx] = psi
    s = np.linalg.svd(M, compute_uv=False)
    p = s * s
    p = p[p > 1e-15]
    S1 = float(-np.sum(p * np.log(p)))
    S2 = float(-np.log(np.sum(p * p)))
    return S1, S2


def vn_entropy(rho):
    ev = np.linalg.eigvalsh(rho)
    ev = ev[ev > 1e-14]
    return float(-np.sum(ev * np.log(ev)))


def build_dense_H_pair(states, L, rng, mode="positive"):
    idx_map = {s: i for i, s in enumerate(states)}
    dim = len(states)
    if mode == "zero_mean":
        signs = rng.choice([-1.0, 1.0], size=L - 1)
        J = signs * rng.uniform(0.6, 1.4, size=L - 1)
        Gs = []
        for j in range(L - 1):
            A = rng.normal(0.0, 1.0, size=(3, 3))
            G = 0.5 * (A + A.T)
            G *= (3.0 * abs(J[j])) / np.linalg.norm(G)
            Gs.append(G)
    else:
        J = rng.uniform(0.6, 1.4, size=L - 1)
        Gs = []
        for j in range(L - 1):
            A = rng.normal(0.0, 1.0, size=(3, 3))
            W = 0.5 * (A + A.T)
            G = np.ones((3, 3)) + 0.6 * W
            G *= (3.0 * J[j]) / np.linalg.norm(G)
            Gs.append(G)
    H_TL = np.zeros((dim, dim), dtype=np.float64)
    H_PF = np.zeros((dim, dim), dtype=np.float64)
    for i, s in enumerate(states):
        s_list = list(s)
        for j in range(L - 1):
            if s[j] == s[j + 1]:
                a = s[j]
                H_TL[i, i] += J[j]
                H_PF[i, i] += Gs[j][a, a]
                for b in (0, 1, 2):
                    if b != a:
                        s_list[j] = b
                        s_list[j + 1] = b
                        k = idx_map[tuple(s_list)]
                        H_TL[i, k] += J[j]
                        H_PF[i, k] += Gs[j][a, b]
                s_list[j] = a
                s_list[j + 1] = a
    return H_TL, H_PF


def build_dense_H_TL(states, L, J):
    idx_map = {s: i for i, s in enumerate(states)}
    dim = len(states)
    H = np.zeros((dim, dim), dtype=np.float64)
    for i, s in enumerate(states):
        s_list = list(s)
        for j in range(L - 1):
            if s[j] == s[j + 1]:
                a = s[j]
                H[i, i] += J[j]
                for b in (0, 1, 2):
                    if b != a:
                        s_list[j] = b
                        s_list[j + 1] = b
                        H[i, idx_map[tuple(s_list)]] += J[j]
                s_list[j] = a
                s_list[j + 1] = a
    return H


def build_sparse_H_pair(states, L, rng, mode="positive"):
    idx_map = {s: i for i, s in enumerate(states)}
    dim = len(states)
    if mode == "zero_mean":
        signs = rng.choice([-1.0, 1.0], size=L - 1)
        J = signs * rng.uniform(0.6, 1.4, size=L - 1)
        Gs = []
        for j in range(L - 1):
            A = rng.normal(0.0, 1.0, size=(3, 3))
            G = 0.5 * (A + A.T)
            G *= (3.0 * abs(J[j])) / np.linalg.norm(G)
            Gs.append(G)
    else:
        J = rng.uniform(0.6, 1.4, size=L - 1)
        Gs = []
        for j in range(L - 1):
            A = rng.normal(0.0, 1.0, size=(3, 3))
            W = 0.5 * (A + A.T)
            G = np.ones((3, 3)) + 0.6 * W
            G *= (3.0 * J[j]) / np.linalg.norm(G)
            Gs.append(G)
    rows, cols, dat_TL, dat_PF = [], [], [], []
    for i, s in enumerate(states):
        dT = 0.0
        dP = 0.0
        s_list = list(s)
        for j in range(L - 1):
            if s[j] == s[j + 1]:
                a = s[j]
                dT += J[j]
                dP += Gs[j][a, a]
                for b in (0, 1, 2):
                    if b != a:
                        s_list[j] = b
                        s_list[j + 1] = b
                        k = idx_map[tuple(s_list)]
                        rows.append(i)
                        cols.append(k)
                        dat_TL.append(J[j])
                        dat_PF.append(Gs[j][a, b])
                s_list[j] = a
                s_list[j + 1] = a
        rows.append(i)
        cols.append(i)
        dat_TL.append(dT)
        dat_PF.append(dP)
    H_TL = csr_matrix((dat_TL, (rows, cols)), shape=(dim, dim))
    H_PF = csr_matrix((dat_PF, (rows, cols)), shape=(dim, dim))
    return H_TL, H_PF


def run_ed_quenches_and_haar_tl():
    rng = np.random.default_rng(20260501)
    ed_results = {}
    for L in [4, 6, 8, 10]:
        t0 = time.time()
        states = get_empty_pf_states(L)
        dim = len(states)
        h = L // 2
        left_idx, right_idx, nL, nR = bipartite_indices(states, L)

        # 1. Haar random states in K_PF(empty) (exact Page benchmark)
        haar_pf = []
        for _ in range(10):
            z = rng.normal(size=dim) + 1j * rng.normal(size=dim)
            z /= np.linalg.norm(z)
            haar_pf.append(half_chain_EE(z, left_idx, right_idx, nL, nR)[0])

        # 2. Exact aligned TL irrep decomposition for Haar-TL & concavity UB
        J1 = rng.uniform(0.5, 1.5, size=L - 1)
        J2 = rng.uniform(0.5, 1.5, size=L - 1)
        H1 = build_dense_H_TL(states, L, J1)
        H2 = build_dense_H_TL(states, L, J2)
        H_mix = H2 + 0.37 * (H2 @ H1 + H1 @ H2) + 0.19 * (H2 @ H2)
        ev, ec = eigh(H1)
        groups = []
        i = 0
        while i < dim:
            j = i + 1
            while j < dim and abs(ev[j] - ev[i]) < 1e-8:
                j += 1
            groups.append(ec[:, i:j])
            i = j
        by_d = {}
        for V in groups:
            by_d.setdefault(V.shape[1], []).append(V)
        aligned = {}
        for d, Vs in by_d.items():
            V0 = Vs[0]
            al = [V0]
            for Vk in Vs[1:]:
                u, s, vt = svd(V0.T @ H_mix @ Vk)
                assert (s[0] - s[-1]) / s[0] < 1e-5
                al.append(Vk @ vt.T @ u.T)
            aligned[d] = np.stack(al, axis=0)

        nsamp_h = min(dim, 120 if L <= 8 else 60)
        pids_h = rng.choice(dim, size=nsamp_h, replace=False)
        s1_haar_tl, s2_haar_tl, s_ub_list, s_mix_list, s_sig_list = [], [], [], [], []
        for pid in pids_h:
            # 2 Haar-TL unitary draws per product state
            for _ in range(2):
                psi = np.zeros(dim, dtype=np.complex128)
                for d, Vstack in aligned.items():
                    D = Vstack.shape[0]
                    C = Vstack[:, pid, :]
                    C_rot = C if D == 1 else (unitary_group.rvs(D, random_state=rng) @ C)
                    psi += np.einsum("ra,ria->i", C_rot, Vstack)
                s1, s2 = half_chain_EE(psi, left_idx, right_idx, nL, nR)
                s1_haar_tl.append(s1)
                s2_haar_tl.append(s2)

            # Exact concavity UB: S_1(Tr_B rho_Haar_TL(|psi_0>))
            rhoA_tot = np.zeros((nL, nL))
            mix_bound = 0.0
            p_lams = []
            sig_ents = 0.0
            for d, Vstack in aligned.items():
                D = Vstack.shape[0]
                C = Vstack[:, pid, :]
                p_lam = float(np.sum(C * C))
                if p_lam < 1e-14:
                    continue
                p_lams.append(p_lam)
                _, sc, vct = svd(C, full_matrices=False)
                keep = sc > 1e-12
                sc = sc[keep]
                vct = vct[keep, :]
                ps = (sc * sc) / p_lam
                sig_ents += p_lam * float(-np.sum(ps * np.log(ps)))
                rhoA_lam = np.zeros((nL, nL))
                for r in range(D):
                    W = (Vstack[r] @ vct.T) * (sc[None, :] / sqrt(D))
                    for m_idx in range(W.shape[1]):
                        M = np.zeros((nL, nR))
                        M[left_idx, right_idx] = W[:, m_idx]
                        rhoA_lam += M @ M.T
                rhoA_tot += rhoA_lam
                mix_bound += p_lam * vn_entropy(rhoA_lam / p_lam)
            p_lams = np.array(p_lams)
            mix_bound += float(-np.sum(p_lams * np.log(p_lams)))
            s_ub_list.append(vn_entropy(rhoA_tot))
            s_mix_list.append(mix_bound)
            s_sig_list.append(sig_ents)

        # 3. Matched unitary quenches: positive, uniform J=1, and zero_mean modes
        times_late = [100.0, 250.0, 600.0]
        n_dis = 3 if L <= 8 else 2
        n_init = min(dim, 20 if L <= 8 else 12)
        modes_out = {}
        for mode in ["positive", "zero_mean"]:
            tl_vals, pf_vals = [], []
            for _ in range(n_dis):
                H_TL, H_PF = build_dense_H_pair(states, L, rng, mode=mode)
                evT, ecT = eigh(H_TL)
                evP, ecP = eigh(H_PF)
                pids = rng.choice(dim, size=n_init, replace=False)
                for pid in pids:
                    cT, cP = ecT[pid, :], ecP[pid, :]
                    tl_vals.append(float(np.mean([
                        half_chain_EE(ecT @ (cT * np.exp(-1j * evT * t)), left_idx, right_idx, nL, nR)[0]
                        for t in times_late
                    ])))
                    pf_vals.append(float(np.mean([
                        half_chain_EE(ecP @ (cP * np.exp(-1j * evP * t)), left_idx, right_idx, nL, nR)[0]
                        for t in times_late
                    ])))
            modes_out[mode] = {
                "PF_mean": float(np.mean(pf_vals)),
                "PF_se": float(np.std(pf_vals) / sqrt(len(pf_vals))),
                "TL_mean": float(np.mean(tl_vals)),
                "TL_se": float(np.std(tl_vals) / sqrt(len(tl_vals))),
                "ratio_TL_over_PF": float(np.mean(tl_vals) / np.mean(pf_vals)),
            }

        # Uniform J_j = 1 TL quench
        H_unif = build_dense_H_TL(states, L, np.ones(L - 1))
        evU, ecU = eigh(H_unif)
        unif_vals = []
        for pid in pids_h:
            cU = ecU[pid, :]
            unif_vals.append(float(np.mean([
                half_chain_EE(ecU @ (cU * np.exp(-1j * evU * t)), left_idx, right_idx, nL, nR)[0]
                for t in times_late
            ])))

        ed_results[L] = {
            "dim": dim,
            "h": h,
            "Haar_PF_S1": float(np.mean(haar_pf)),
            "Haar_TL_S1_mean": float(np.mean(s1_haar_tl)),
            "Haar_TL_S1_se": float(np.std(s1_haar_tl) / sqrt(len(s1_haar_tl))),
            "Haar_TL_S2_mean": float(np.mean(s2_haar_tl)),
            "concavity_UB_S1": float(np.mean(s_ub_list)),
            "concavity_UB_S1_se": float(np.std(s_ub_list) / sqrt(len(s_ub_list))),
            "mixture_UB_S1": float(np.mean(s_mix_list)),
            "avg_S_sigma_lam": float(np.mean(s_sig_list)),
            "avg_S_sigma_lam_se": float(np.std(s_sig_list) / sqrt(len(s_sig_list))),
            "nsamp_haar_tl": int(nsamp_h),
            "TL_uniform_J1_mean": float(np.mean(unif_vals)),
            "TL_uniform_J1_se": float(np.std(unif_vals) / sqrt(len(unif_vals))),
            "matched_quenches": modes_out,
        }
        print(
            f"L={L:2d} (h={h}, {time.time()-t0:.1f}s): Haar_PF/h={ed_results[L]['Haar_PF_S1']/h:.4f}, "
            f"PF_pos/h={modes_out['positive']['PF_mean']/h:.4f}, "
            f"TL_pos/h={modes_out['positive']['TL_mean']/h:.4f}, "
            f"Haar_TL/h={ed_results[L]['Haar_TL_S1_mean']/h:.4f}, "
            f"UB/h={ed_results[L]['concavity_UB_S1']/h:.4f}"
        )
    return ed_results


def run_L12_krylov():
    L = 12
    h = 6
    t0 = time.time()
    states = get_empty_pf_states(L)
    dim = len(states)
    left_idx, right_idx, nL, nR = bipartite_indices(states, L)
    rng = np.random.default_rng(1212)

    haar_pf = []
    for _ in range(5):
        z = rng.normal(size=dim) + 1j * rng.normal(size=dim)
        z /= np.linalg.norm(z)
        haar_pf.append(half_chain_EE(z, left_idx, right_idx, nL, nR)[0])

    out = {"L": L, "dim": dim, "h": h, "Haar_PF_S1": float(np.mean(haar_pf)), "modes": {}}
    dts = [5.0, 15.0, 60.0, 70.0]
    ts_cum = [5.0, 20.0, 80.0, 150.0]
    nsamp = 6

    for mode in ["positive", "zero_mean"]:
        t1 = time.time()
        H_TL, H_PF = build_sparse_H_pair(states, L, rng, mode=mode)
        pids = rng.choice(dim, size=nsamp, replace=False)
        sT = np.zeros((nsamp, len(dts)))
        sP = np.zeros((nsamp, len(dts)))
        for si, pid in enumerate(pids):
            psiT = np.zeros(dim, dtype=np.complex128)
            psiT[pid] = 1.0
            psiP = np.zeros(dim, dtype=np.complex128)
            psiP[pid] = 1.0
            for ti, dt in enumerate(dts):
                psiT = expm_multiply(-1j * dt * H_TL, psiT)
                psiP = expm_multiply(-1j * dt * H_PF, psiP)
                sT[si, ti] = half_chain_EE(psiT, left_idx, right_idx, nL, nR)[0]
                sP[si, ti] = half_chain_EE(psiP, left_idx, right_idx, nL, nR)[0]
        rows = []
        for ti, Tcum in enumerate(ts_cum):
            mP = float(sP[:, ti].mean())
            seP = float(sP[:, ti].std() / sqrt(nsamp))
            mT = float(sT[:, ti].mean())
            seT = float(sT[:, ti].std() / sqrt(nsamp))
            rows.append({
                "t": Tcum,
                "PF_mean": mP,
                "PF_se": seP,
                "TL_mean": mT,
                "TL_se": seT,
                "ratio_TL_over_PF": mT / mP,
            })
        out["modes"][mode] = rows
        print(f"L=12 mode={mode} ({time.time()-t1:.1f}s): t=150 PF={rows[-1]['PF_mean']:.4f}+/-{rows[-1]['PF_se']:.4f} "
              f"(s={rows[-1]['PF_mean']/h:.4f}), TL={rows[-1]['TL_mean']:.4f}+/-{rows[-1]['TL_se']:.4f} "
              f"(s={rows[-1]['TL_mean']/h:.4f}), ratio={rows[-1]['ratio_TL_over_PF']:.4f}")
    return out


def run_su3_quench_control():
    """Non-fragmented staggered-SU(3) control in Q^a = 0 (H = sum J_j e_{j,j+1} + sum K_j SWAP_{j,j+2}) at L=4, 6."""
    rng = np.random.default_rng(20260503)
    out = {}
    times_late = [100.0, 250.0, 600.0]
    for L in [4, 6]:
        h = L // 2
        # Build all states in Q^a = 0 sector (even and odd sublattices have identical color counts)
        states_q0 = []
        for idx in range(3 ** L):
            s = []
            x = idx
            for _ in range(L):
                s.append(x % 3)
                x //= 3
            s = tuple(reversed(s))
            q = [0, 0, 0]
            for j, c in enumerate(s):
                q[c] += 1 if (j % 2 == 0) else -1
            if q == [0, 0, 0]:
                states_q0.append(s)
        dim = len(states_q0)
        idx_map = {s: i for i, s in enumerate(states_q0)}
        left_idx, right_idx, nL, nR = bipartite_indices(states_q0, L)
        emp_states = get_empty_pf_states(L)
        emp_pids = [idx_map[s] for s in emp_states]

        vals = []
        for _ in range(3):
            J = rng.uniform(0.6, 1.4, size=L - 1)
            K = rng.uniform(0.6, 1.4, size=L - 2)
            H = np.zeros((dim, dim), dtype=np.float64)
            for i, s in enumerate(states_q0):
                sl = list(s)
                for j in range(L - 1):
                    if s[j] == s[j + 1]:
                        a = s[j]
                        H[i, i] += J[j]
                        for b in (0, 1, 2):
                            if b != a:
                                sl[j] = b
                                sl[j + 1] = b
                                H[i, idx_map[tuple(sl)]] += J[j]
                        sl[j] = a
                        sl[j + 1] = a
                for j in range(L - 2):
                    sl[j], sl[j + 2] = sl[j + 2], sl[j]
                    H[i, idx_map[tuple(sl)]] += K[j]
                    sl[j], sl[j + 2] = sl[j + 2], sl[j]
            ev, ec = eigh(H)
            pids = emp_pids if L == 4 else rng.choice(emp_pids, size=30, replace=False)
            for pid in pids:
                c = ec[pid, :]
                vals.append(float(np.mean([
                    half_chain_EE(ec @ (c * np.exp(-1j * ev * t)), left_idx, right_idx, nL, nR)[0]
                    for t in times_late
                ])))
        out[L] = {
            "dim_Q0": dim,
            "h": h,
            "SU3_S1_mean": float(np.mean(vals)),
            "SU3_S1_se": float(np.std(vals) / sqrt(len(vals))),
            "SU3_S1_per_h": float(np.mean(vals) / h),
            "SU3_S1_per_h_se": float(np.std(vals) / (sqrt(len(vals)) * h)),
        }
        print(f"SU(3) control L={L} (dim_Q0={dim}): S1/h = {out[L]['SU3_S1_per_h']:.4f} +/- {out[L]['SU3_S1_per_h_se']:.4f}")
    return out


def main():
    t0 = time.time()
    data = {}
    data["link_state_asymptotics"] = exact_link_state_asymptotics(50)
    print("Link-state asymptotic density:", data["link_state_asymptotics"]["s_link_asymptotic"],
          "vs PF Page:", data["link_state_asymptotics"]["s_PF_page_asymptotic"])
    data["ed_L4_to_L10"] = run_ed_quenches_and_haar_tl()
    data["krylov_L12"] = run_L12_krylov()
    data["su3_control_L4_L6"] = run_su3_quench_control()

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data_quench.json")
    with open(out_path, "w") as f:
        json.dump(data, f, indent=2)
    print(f"Saved {out_path} in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Exact Temperley-Lieb (m=3 spin-1 biquadratic) vs 3-state Pair-Flip Mazur bounds
and infinite-temperature local color autocorrelations (PC-003065).

Reproduces all exact algebraic tables, cross-checks, asymptotic constants,
staggered-SU(3) control checks, and K_PF(empty) sector-restricted autocorrelations.
Run with:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 tl_mazur_exact.py
"""
import json
import os
import time
from collections import defaultdict
from math import comb, lgamma, log, pi, sqrt

import numpy as np
from scipy.linalg import eigh, svd


def verify_biquadratic_mapping():
    """Verify (S_j . S_{j+1})^2 = I + e_{j,j+1} in the Cartesian spin-1 basis."""
    # Spin-1 operators in |+>, |0>, |-> basis
    Sx = (1.0 / sqrt(2.0)) * np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]], dtype=complex)
    Sy = (1.0 / sqrt(2.0)) * np.array([[0, -1j, 0], [1j, 0, -1j], [0, 1j, 0]], dtype=complex)
    Sz = np.array([[1, 0, 0], [0, 0, 0], [0, 0, -1]], dtype=complex)
    SdotS = np.kron(Sx, Sx) + np.kron(Sy, Sy) + np.kron(Sz, Sz)
    H_biq = SdotS @ SdotS

    # Unitary U mapping Cartesian {|x>, |y>, |z>} to {|+>, |0>, |->}
    # |x> = (|-> - |+>)/sqrt(2), |y> = i(|+> + |->)/sqrt(2), |z> = |0>
    U = np.array([
        [-1.0 / sqrt(2.0), 1j / sqrt(2.0), 0.0],
        [0.0, 0.0, 1.0],
        [1.0 / sqrt(2.0), 1j / sqrt(2.0), 0.0],
    ], dtype=complex)
    assert np.linalg.norm(U.conj().T @ U - np.eye(3)) < 1e-14
    U2 = np.kron(U, U)
    H_cart = U2.conj().T @ H_biq @ U2

    e_tl = np.zeros((9, 9), dtype=complex)
    for a in range(3):
        for b in range(3):
            e_tl[3 * a + a, 3 * b + b] = 1.0
    err = float(np.linalg.norm(H_cart - (np.eye(9) + e_tl)))
    assert err < 1e-14, f"Mapping error too large: {err}"
    # Also note: in Cartesian basis, |x><x| - |z><z| = (S^z)^2 - (S^x)^2 (quadrupolar)
    # and in alternating rotated Sz basis (U_odd = exp(i pi S^y)), |+><+| - |-><-| = S^z
    # Verify alternating rotation exp(i pi S^y) on odd sites maps S_1.S_2 singlet to (|++>+|00>+|-- >)/sqrt(3):
    U_odd = np.array([[0, 0, 1], [0, -1, 0], [1, 0, 0]], dtype=float)
    V2 = np.kron(U_odd, np.eye(3))
    H_alt = V2.T @ H_biq.real @ V2
    err_alt = float(np.linalg.norm(H_alt - (np.eye(9) + e_tl.real)))
    assert err_alt < 1e-14
    return {"cartesian_mapping_err": err, "alternating_Sz_mapping_err": err_alt}


def rho_seq(nmax, m=3.0):
    """Exact Chebyshev ratios rho[k] = [k]_q / [k+1]_q via 1/rho[k] = m - rho[k-1]."""
    rho = np.zeros(nmax + 5, dtype=np.float64)
    for k in range(1, nmax + 4):
        rho[k] = 1.0 / (m - rho[k - 1])
    return rho


def build_Phi_and_K(nmax, m=3.0):
    """
    Exact Jones-Wenzl partial-trace matrices Phi[n] (shape n x (n-1)) and
    normalized dot-operator correlation matrices G[n] (shape n x n):
      Tr_n(p_n O_r p_n) = sum_s Phi[n][r, s] M^(n-1)_s
      G[n][r, r'] = Tr(p_n O_r p_n O_{r'}) / (Tr(O^2) * [n+1]_q)
    for any traceless symmetric single-site operator O (O^T = O, Tr O = 0).
    """
    rho = rho_seq(nmax + 3, m)
    Phi = [None] * (nmax + 1)
    G = [None] * (nmax + 1)
    Phi[1] = np.zeros((1, 0), dtype=np.float64)
    G[0] = np.zeros((0, 0), dtype=np.float64)
    G[1] = np.array([[1.0 / m]], dtype=np.float64)
    for n in range(2, nmax + 1):
        k = n - 1
        rk = rho[k]
        rk1 = rho[k - 1]
        M = np.zeros((n, k), dtype=np.float64)
        for r in range(k):
            M[r, r] += m - 2.0 * rk
            if k >= 2:
                M[r, : k - 1] += (rk * rk) * Phi[k][r, :]
        M[k, k - 1] += -2.0 * rk
        if k >= 2:
            M[k, k - 2] += -(rk * rk) * rk1
        Phi[n] = M

        Gn = np.zeros((n, n), dtype=np.float64)
        Gn[:, :k] = rho[n] * (M @ G[k])
        Gn[:k, k] = Gn[k, :k]
        Gn[k, k] = Gn[0, 0]
        G[n] = Gn
    return Phi, G, rho


def log_D_tl(L, n):
    if n < 0 or n > L or (L - n) % 2 != 0:
        return -1e300
    k = (L - n) // 2
    return lgamma(L + 1) - lgamma(k + 1) - lgamma(L - k + 2) + log(n + 1)


def log_q_int(n, m=3.0):
    if n <= 0:
        return -1e300
    if abs(m - 2.0) < 1e-12:
        return log(n)
    q = (m + sqrt(m * m - 4.0)) / 2.0
    return n * log(q) + np.log1p(-q ** (-2 * n)) - log(q - 1.0 / q)


def exact_alpha_site(L, j, m, Phi, rho):
    """
    Compute rescaled coefficients a_hat[n] = alpha^{(L,n)}_{j, .} / 2^L for 1-indexed site j.
    """
    a_cur = {}
    for n in range(j % 2, j + 1, 2):
        if n == 0:
            continue
        vec = np.zeros(n, dtype=np.float64)
        v1 = np.exp(log_D_tl(j - 1, n - 1) - j * log(2.0)) if n - 1 <= j - 1 else 0.0
        v2 = (rho[n] * rho[n + 1]) * np.exp(log_D_tl(j - 1, n + 1) - j * log(2.0)) if n + 1 <= j - 1 else 0.0
        vec[n - 1] = v1 - v2
        a_cur[n] = vec
    for ell in range(j + 1, L + 1):
        a_nxt = {}
        for n in range(ell % 2, ell + 1, 2):
            if n == 0:
                continue
            vec = np.zeros(n, dtype=np.float64)
            if (n - 1) in a_cur:
                vec[: n - 1] += 0.5 * a_cur[n - 1]
            if (n + 1) in a_cur:
                vec += 0.5 * rho[n + 1] * (a_cur[n + 1] @ Phi[n + 1])
            a_nxt[n] = vec
        a_cur = a_nxt
    return a_cur


def exact_M_TL_site(L, j, m, Phi, G, rho):
    """Exact normalized Mazur bound M_TL(O_j) / <O_j^2>_inf and EFS-only contribution."""
    a_cur = exact_alpha_site(L, j, m, Phi, rho)
    total = 0.0
    efs = 0.0
    for n, vec in a_cur.items():
        quad = float(vec @ (G[n] @ vec))
        if quad == 0.0:
            continue
        log_w = 2 * L * log(2.0) - (L - 1) * log(m) + log_q_int(n + 1, m) - log_D_tl(L, n)
        val = float(np.exp(log_w) * quad)
        total += val
        if n == L:
            efs = val
    return total, efs


def exact_asymptotic_C_TL(m=3.0, Dmax=80):
    """
    Compute exact L->inf asymptotic constant C_TL(m) = lim_{L->inf} sqrt(L) * M_TL(L/2; m, L)
    by solving the exact boundary-layer absorption linear system (zero time-truncation error!)
    plus bulk correlation sums K_even, K_odd at n=80 (converged to <1e-15).
    """
    q = (m + sqrt(m * m - 4.0)) / 2.0
    u = 1.0 / q
    p_up = q / m
    p_dn = u / m

    # Solve for absorption amplitudes (f_same(d), f_opp(d)) = total signed weight absorbed at d -> +inf
    # starting from state (d, same), satisfying the exact backward Kolmogorov/transfer equation:
    #   f_s(d) = p_up f_s(d+1) + p_dn (1 - u^{2d}) f_s(d-1)
    #            + p_dn (-2 u^{2d+2}) f_o(d) + p_dn (-u^{2d+4}) f_s(d+1)
    #   f_o(d) = p_up f_o(d+1) + p_dn (1 - u^{2d}) f_o(d-1)
    #            + p_dn (-2 u^{2d+2}) f_s(d) + p_dn (-u^{2d+4}) f_o(d+1)
    # with boundary conditions at d = Dmax: f_s(Dmax) = 1, f_o(Dmax) = 0 (error ~ u^{2*Dmax} < 1e-60).
    # Note: let f_plus = f_s + f_o and f_minus = f_s - f_o — THEY COMPLETELY DECOUPLE
    #   f_minus(d) = (p_up - p_dn u^{2d+4}) f_minus(d+1) + p_dn (1 - u^{2d}) f_minus(d-1) + 2 p_dn u^{2d+2} f_minus(d)
    #   f_plus(d)  = (p_up - p_dn u^{2d+4}) f_plus(d+1)  + p_dn (1 - u^{2d}) f_plus(d-1)  - 2 p_dn u^{2d+2} f_plus(d)
    # with f_plus(Dmax) = f_minus(Dmax) = 1
    def solve_branch(sign):
        A = np.zeros((Dmax, Dmax), dtype=np.float64)
        rhs = np.zeros(Dmax, dtype=np.float64)
        for d in range(Dmax):
            u2d = u ** (2 * d)
            c_up = p_up - p_dn * (u ** 4) * u2d
            c_dn = p_dn * (1.0 - u2d) if d >= 1 else 0.0
            c_0 = sign * 2.0 * p_dn * (u ** 2) * u2d
            A[d, d] = 1.0 - c_0
            if d >= 1:
                A[d, d - 1] = -c_dn
            if d + 1 < Dmax:
                A[d, d + 1] = -c_up
            else:
                rhs[d] = c_up * 1.0
        sol = np.linalg.solve(A, rhs)
        return sol[0]

    # Initial weight at d=0 is w_init = (q - u^3) / m
    w_init = (q - u ** 3) / m
    f_minus_0 = solve_branch(+1.0)
    f_plus_0 = solve_branch(-1.0)
    A_minus = w_init * f_minus_0  # MUST equal v = sqrt(m^2-4)/m!
    A_plus = w_init * f_plus_0
    A_same = 0.5 * (A_plus + A_minus)
    A_opp = 0.5 * (A_plus - A_minus)
    v = sqrt(m * m - 4.0) / m
    assert abs(A_minus - v) < 1e-12, f"Staggered sum mismatch: {A_minus} vs {v}"

    # Bulk correlation sums K_even, K_odd at n=80
    _, G, _ = build_Phi_and_K(82, m)
    row = G[80][40, :]
    K_even = float(sum(row[r] for r in range(0, 80, 2)))
    K_odd = float(sum(row[r] for r in range(1, 80, 2)))
    assert abs((K_even - K_odd) - 1.0 / sqrt(m * m - 4.0)) < 1e-12

    C_TL = (m * m / sqrt(pi)) * ((A_same ** 2 + A_opp ** 2) * K_even + 2.0 * A_same * A_opp * K_odd)
    # Hart (2024) exact PF constant Eq. (54) of arXiv:2308.00738
    C_PF = sqrt((m - 1.0) / pi) * (m - 2.0) * (m ** 4 - 6 * m ** 3 + 16 * m ** 2 - 20 * m + 10) / (
        (m - 1.0) * (m * (m - 2.0) + 2.0) ** 2
    )
    edge_TL = (m * m - 4.0) / (m * m - 1.0)
    edge_PF = ((m - 2.0) / (m - 1.0)) ** 2
    return {
        "m": m,
        "q": q,
        "v_dot_density": v,
        "A_same": A_same,
        "A_opp": A_opp,
        "K_even": K_even,
        "K_odd": K_odd,
        "C_TL_bulk": C_TL,
        "C_PF_bulk": C_PF,
        "bulk_ratio_TL_over_PF": C_TL / C_PF,
        "edge_TL_inf": edge_TL,
        "edge_PF_inf": edge_PF,
        "edge_ratio_TL_over_PF": edge_TL / edge_PF,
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


def build_H_TL_sector(states, L, J):
    idx_map = {s: i for i, s in enumerate(states)}
    dim = len(states)
    H = np.zeros((dim, dim), dtype=np.float64)
    for i, s in enumerate(states):
        s_list = list(s)
        for j in range(L - 1):
            if s[j] == s[j + 1]:
                a = s[j]
                w = J[j]
                H[i, i] += w
                for b in (0, 1, 2):
                    if b != a:
                        s_list[j] = b
                        s_list[j + 1] = b
                        H[i, idx_map[tuple(s_list)]] += w
                s_list[j] = a
                s_list[j + 1] = a
    return H


def build_H_PF_sector(states, L, Gs):
    idx_map = {s: i for i, s in enumerate(states)}
    dim = len(states)
    H = np.zeros((dim, dim), dtype=np.float64)
    for i, s in enumerate(states):
        s_list = list(s)
        for j in range(L - 1):
            if s[j] == s[j + 1]:
                a = s[j]
                H[i, i] += Gs[j][a, a]
                for b in (0, 1, 2):
                    if b != a:
                        s_list[j] = b
                        s_list[j + 1] = b
                        H[i, idx_map[tuple(s_list)]] += Gs[j][a, b]
                s_list[j] = a
                s_list[j + 1] = a
    return H


def brute_force_pf_sector_check(L_list=(2, 4, 6, 8)):
    """Independently compute full-space M_TL and M_PF via PF-sector ED for cross-check."""
    def canon(seq):
        st = []
        for c in seq:
            if st and st[-1] == c:
                st.pop()
            else:
                st.append(c)
        return tuple(st)

    def relabel(ds):
        mp, out = {}, []
        for c in ds:
            if c not in mp:
                mp[c] = len(mp)
            out.append(mp[c])
        return tuple(out)

    rng = np.random.default_rng(42)
    maps = [np.array([1.0, -1.0, 0.0]), np.array([0.0, 1.0, -1.0]), np.array([-1.0, 0.0, 1.0])]
    out = {}
    for L in L_list:
        sectors = defaultdict(list)
        for idx in range(3 ** L):
            x = idx
            seq = [0] * L
            for i in range(L - 1, -1, -1):
                seq[i] = x % 3
                x //= 3
            ds = canon(seq)
            cds = relabel(ds)
            if ds == cds:
                sectors[cds].append(tuple(seq))
        tot_TL = np.zeros(L)
        tot_PF = np.zeros(L)
        for cds, states in sectors.items():
            mult = [1, 3, 6, 6][len(set(cds))]
            dim = len(states)
            J1 = rng.uniform(0.5, 1.5, size=L - 1)
            J2 = rng.uniform(0.5, 1.5, size=L - 1)
            H1 = build_H_TL_sector(states, L, J1)
            H2 = build_H_TL_sector(states, L, J2)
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
            ng = len(groups)
            vis = [False] * ng
            clusters = []
            for root in range(ng):
                if vis[root]:
                    continue
                vis[root] = True
                d = groups[root].shape[1]
                comp = [(root, groups[root])]
                q = [0]
                while q:
                    qi = q.pop(0)
                    _, Vu = comp[qi]
                    for v in range(ng):
                        if vis[v] or groups[v].shape[1] != d:
                            continue
                        u, s, vt = svd(Vu.T @ H_mix @ groups[v])
                        if s[0] > 1e-6:
                            assert (s[0] - s[-1]) / s[0] < 1e-5
                            vis[v] = True
                            comp.append((v, groups[v] @ vt.T @ u.T))
                            q.append(len(comp) - 1)
                clusters.append([V for _, V in comp])
            st_arr = np.array(states, dtype=np.int8)
            for site in range(L):
                col = st_arr[:, site]
                tl_acc = 0.0
                pf_acc = 0.0
                for mp in maps:
                    diag_O = mp[col]
                    pf_acc += (np.sum(diag_O) ** 2) / dim
                    for Vs in clusters:
                        D = len(Vs)
                        ptr = sum((Vr * diag_O[:, None]).T @ Vr for Vr in Vs)
                        tl_acc += np.sum(ptr * ptr) / D
                tot_TL[site] += mult * tl_acc / 2.0
                tot_PF[site] += mult * pf_acc / 2.0
        out[L] = {"M_TL_ED": (tot_TL / (3 ** L)).tolist(), "M_PF_ED": (tot_PF / (3 ** L)).tolist()}
    return out


def compute_staggered_su3_control(L_list=(4, 6)):
    """Compute exact Mazur bound of non-fragmented staggered-SU(3) chain <e_{j,j+1}, SWAP_{j,j+2}>."""
    def build_e(L, j):
        E2 = np.zeros((9, 9))
        for a in range(3):
            for b in range(3):
                E2[3 * a + a, 3 * b + b] = 1.0
        res = np.array([[1.0]])
        i = 0
        while i < L:
            if i == j:
                res = np.kron(res, E2)
                i += 2
            else:
                res = np.kron(res, np.eye(3))
                i += 1
        return res

    def build_swap_nnn(L, j):
        dim = 3 ** L
        H = np.zeros((dim, dim))
        for idx in range(dim):
            x = idx
            seq = [0] * L
            for k in range(L - 1, -1, -1):
                seq[k] = x % 3
                x //= 3
            seq[j], seq[j + 2] = seq[j + 2], seq[j]
            idx2 = 0
            for c in seq:
                idx2 = idx2 * 3 + c
            H[idx, idx2] = 1.0
        return H

    def build_O(L, site, O1):
        res = np.array([[1.0]])
        for k in range(L):
            res = np.kron(res, O1 if k == site else np.eye(3))
        return res

    Sz1 = np.diag([1.0, 0.0, -1.0])
    rng = np.random.default_rng(314)
    out = {}
    for L in L_list:
        ops = [build_e(L, j) for j in range(L - 1)] + [build_swap_nnn(L, j) for j in range(L - 2)]
        H1 = sum(rng.uniform(0.5, 1.5) * op for op in ops)
        H2 = sum(rng.uniform(0.5, 1.5) * op for op in ops)
        H_mix = H2 + 0.37 * (H2 @ H1 + H1 @ H2) + 0.19 * (H2 @ H2)
        ev, ec = eigh(H1)
        groups = []
        i = 0
        while i < len(ev):
            j = i + 1
            while j < len(ev) and abs(ev[j] - ev[i]) < 1e-8:
                j += 1
            groups.append(ec[:, i:j])
            i = j
        ng = len(groups)
        vis = [False] * ng
        clusters = []
        for root in range(ng):
            if vis[root]:
                continue
            vis[root] = True
            d = groups[root].shape[1]
            comp = [(root, groups[root])]
            q = [0]
            while q:
                qi = q.pop(0)
                _, Vu = comp[qi]
                for v in range(ng):
                    if vis[v] or groups[v].shape[1] != d:
                        continue
                    u, s, vt = svd(Vu.T @ H_mix @ groups[v])
                    if s[0] > 1e-5:
                        vis[v] = True
                        comp.append((v, groups[v] @ vt.T @ u.T))
                        q.append(len(comp) - 1)
            clusters.append([V for _, V in comp])
        vals = []
        for site in range(L):
            O = build_O(L, site, Sz1)
            val = 0.0
            for Vs in clusters:
                D = len(Vs)
                ptr = sum(Vr.T @ O @ Vr for Vr in Vs)
                val += np.sum(ptr * ptr) / D
            vals.append(float(val / (3 ** L * (2.0 / 3.0))))
        out[L] = {
            "M_SU3_exact": vals,
            "1_over_L": 1.0 / L,
            "excess_times_L2": (vals[0] - 1.0 / L) * (L * L),
        }
    return out


def compute_empty_sector_mazur_and_timeavg(Phi, rho):
    """
    Compute exact M_TL(j | K_PF(empty)) for L=2,4,6,8,10 via G_emp[n] + exact alpha^{(L,n)}_{j,r},
    AND compare with actual generic Hamiltonian time-averaged autocorrelations C_j(inf) in K_PF(empty)
    for H_TL vs H_PF!
    """
    G_emp = {}
    d_emp = {0: 1}
    D_pf_emp = {}
    O_map = np.array([1.0, -1.0, 0.0])  # <O^2> = 2/3, Tr(O^2) = 2; by S_3 symmetry of K_PF(empty) exact!

    rng = np.random.default_rng(777)
    time_avg_comp = {}

    for n in [2, 4, 6, 8, 10]:
        states = get_empty_pf_states(n)
        dim = len(states)
        D_pf_emp[n] = dim
        H_unif = build_H_TL_sector(states, n, np.ones(n - 1))
        ev, ec = eigh(H_unif)
        V = ec[:, ev < 1e-8]
        dn = V.shape[1]
        d_emp[n] = dn
        st_arr = np.array(states, dtype=np.int8)
        Ms = []
        for r in range(n):
            diag_O = O_map[st_arr[:, r]]
            Ms.append((V * diag_O[:, None]).T @ V)
        Gn = np.zeros((n, n), dtype=np.float64)
        for r in range(n):
            for r2 in range(r, n):
                val = float(np.sum(Ms[r] * Ms[r2])) / (2.0 * dn)
                Gn[r, r2] = Gn[r2, r] = val
        G_emp[n] = Gn

        # Actual infinite-time average C_j(inf) for generic H_TL vs generic H_PF inside K_PF(empty)
        if n >= 4:
            J = rng.uniform(0.6, 1.4, size=n - 1)
            Gs = []
            for j in range(n - 1):
                A = rng.normal(size=(3, 3))
                W = 0.5 * (A + A.T)
                G_mat = np.ones((3, 3)) + 0.6 * W
                G_mat *= (3.0 * J[j]) / np.linalg.norm(G_mat)
                Gs.append(G_mat)
            H_TL = build_H_TL_sector(states, n, J)
            H_PF = build_H_PF_sector(states, n, Gs)
            evT, ecT = eigh(H_TL)
            evP, ecP = eigh(H_PF)
            # Degenerate eigenspaces of H_TL
            tl_groups = []
            i = 0
            while i < dim:
                j = i + 1
                while j < dim and abs(evT[j] - evT[i]) < 1e-8:
                    j += 1
                tl_groups.append(ecT[:, i:j])
                i = j
            # For generic H_PF, check non-degeneracy
            min_gap_PF = float(np.min(np.diff(evP)))
            c_tl_edge_bulk = []
            c_pf_edge_bulk = []
            for site in [0, n // 2 - 1]:
                diag_O = O_map[st_arr[:, site]]
                norm_sec = float(np.sum(diag_O * diag_O))  # exact Tr_{K_PF}(O_j^2)
                c_tl = sum(float(np.sum(((Vg * diag_O[:, None]).T @ Vg) ** 2)) for Vg in tl_groups) / norm_sec
                # For non-degenerate H_PF: sum_alpha <alpha|O|alpha>^2 / norm_sec
                diag_me = np.sum((ecP * ecP) * diag_O[:, None], axis=0)
                c_pf = float(np.sum(diag_me * diag_me)) / norm_sec
                c_tl_edge_bulk.append(c_tl)
                c_pf_edge_bulk.append(c_pf)
            time_avg_comp[n] = {
                "dim_K_PF": dim,
                "min_gap_PF": min_gap_PF,
                "C_inf_TL_edge": c_tl_edge_bulk[0],
                "C_inf_TL_bulk": c_tl_edge_bulk[1],
                "C_inf_PF_edge": c_pf_edge_bulk[0],
                "C_inf_PF_bulk": c_pf_edge_bulk[1],
            }

    # Assemble exact M_TL(j | K_PF(empty)) for L = 2, 4, 6, 8, 10
    empty_mazur = {}
    for L in [2, 4, 6, 8, 10]:
        prof = []
        efs_prof = []
        for j in range(1, L // 2 + 1):
            a_cur = exact_alpha_site(L, j, 3.0, Phi, rho)
            tot = 0.0
            efs = 0.0
            for n, vec in a_cur.items():
                quad = float(vec @ (G_emp[n] @ vec))
                w = (3.0 / D_pf_emp[L]) * (d_emp[n] * np.exp(2 * L * log(2.0) - log_D_tl(L, n)))
                tot += w * quad
                if n == L:
                    efs = w * quad
            prof.append(float(tot))
            efs_prof.append(float(efs))
        empty_mazur[L] = {
            "dim_K_PF": D_pf_emp[L],
            "d_EFS": d_emp[L],
            "M_TL_half_profile": prof,
            "M_TL_EFS_half_profile": efs_prof,
            "M_TL_mobile_half_profile": [prof[i] - efs_prof[i] for i in range(len(prof))],
            "G_emp_edge_00": float(G_emp[L][0, 0]),
            "G_emp_bulk_mid": float(G_emp[L][L // 2, L // 2]),
        }
    return empty_mazur, time_avg_comp


def main():
    t0 = time.time()
    data = {}
    data["mapping_check"] = verify_biquadratic_mapping()
    print("Mapping check:", data["mapping_check"])

    # 1. Cross-check m=2 exact identity M_TL(j; 2, L) = 1/L
    Phi2, G2, rho2 = build_Phi_and_K(12, 2.0)
    m2_errs = {}
    for L in [2, 4, 6, 8]:
        errs = [abs(exact_M_TL_site(L, j, 2.0, Phi2, G2, rho2)[0] - 1.0 / L) for j in range(1, L + 1)]
        m2_errs[L] = float(max(errs))
    data["m2_su2_exact_check_max_err"] = m2_errs
    print("m=2 SU(2) check max err:", m2_errs)

    # 2. Exact recursion for m=3 up to L=240 + brute-force ED cross-check for L=2,4,6,8
    Lmax = 240
    Phi3, G3, rho3 = build_Phi_and_K(Lmax + 2, 3.0)
    ed_check = brute_force_pf_sector_check((2, 4, 6, 8))
    ed_diffs = {}
    for L in [2, 4, 6, 8]:
        rec = [exact_M_TL_site(L, j, 3.0, Phi3, G3, rho3)[0] for j in range(1, L + 1)]
        ed = ed_check[L]["M_TL_ED"]
        ed_diffs[L] = float(max(abs(rec[i] - ed[i]) for i in range(L)))
    data["ed_crosscheck_m3"] = {"max_abs_diff": ed_diffs, "ed_profiles": ed_check}
    print("m=3 ED cross-check max diff:", ed_diffs)

    # 3. Exact full-space scaling table L = 4 .. 240 (edge, bulk, EFS, and spatial profile at L=120)
    scaling_m3 = []
    for L in [4, 6, 8, 10, 12, 16, 20, 30, 40, 60, 80, 100, 120, 160, 200, 240]:
        me, efs_e = exact_M_TL_site(L, 1, 3.0, Phi3, G3, rho3)
        mb, efs_b = exact_M_TL_site(L, L // 2, 3.0, Phi3, G3, rho3)
        scaling_m3.append({
            "L": L,
            "M_edge": me,
            "M_edge_EFS": efs_e,
            "M_bulk": mb,
            "M_bulk_EFS": efs_b,
            "sqrtL_M_bulk": sqrt(L) * mb,
        })
    data["full_space_scaling_m3"] = scaling_m3

    # Spatial profile check at L=120 (xi = 1/4, 1/3, 1/2)
    spatial_L120 = {}
    for frac_name, j in [("1/4", 30), ("1/3", 40), ("1/2", 60)]:
        xi = j / 120.0
        val, _ = exact_M_TL_site(120, j, 3.0, Phi3, G3, rho3)
        spatial_L120[frac_name] = {
            "j": j,
            "xi": xi,
            "M_TL": val,
            "scaled_2sqrt_xi1mxi_L_M": 2.0 * sqrt(xi * (1.0 - xi) * 120.0) * val,
        }
    data["spatial_profile_L120"] = spatial_L120
    print("Spatial profile L=120 scaled (should approach C_TL(3)=0.76144):",
          {k: round(v["scaled_2sqrt_xi1mxi_L_M"], 6) for k, v in spatial_L120.items()})

    # 4. Exact asymptotic constants for m = 3, 4, 5, 6
    asymp = [exact_asymptotic_C_TL(m) for m in [3.0, 4.0, 5.0, 6.0]]
    data["asymptotics_by_m"] = asymp
    for a in asymp:
        print(f"m={int(a['m'])}: C_TL={a['C_TL_bulk']:.10f}, C_PF={a['C_PF_bulk']:.10f}, "
              f"ratio={a['bulk_ratio_TL_over_PF']:.6f}, edge_TL={a['edge_TL_inf']:.6f}, edge_PF={a['edge_PF_inf']:.6f}")

    # 5. Staggered-SU(3) conventional symmetry control
    data["staggered_su3_control"] = compute_staggered_su3_control((4, 6))
    print("Staggered SU(3) control:", data["staggered_su3_control"])

    # 6. Sector-restricted K_PF(empty) exact Mazur bounds + generic H time-averaged autocorrelations
    empty_mazur, time_avg = compute_empty_sector_mazur_and_timeavg(Phi3, rho3)
    data["empty_sector_mazur"] = empty_mazur
    data["empty_sector_time_avg"] = time_avg
    print("K_PF(empty) Mazur & time-avg:")
    for L in [4, 6, 8, 10]:
        em = empty_mazur[L]
        ta = time_avg[L]
        print(f"  L={L:2d}: M_TL(edge)={em['M_TL_half_profile'][0]:.6f} (C_inf_TL={ta['C_inf_TL_edge']:.6f}, C_inf_PF={ta['C_inf_PF_edge']:.6f}) | "
              f"M_TL(bulk)={em['M_TL_half_profile'][-1]:.6f} (C_inf_TL={ta['C_inf_TL_bulk']:.6f}, C_inf_PF={ta['C_inf_PF_bulk']:.6f})")

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data_mazur.json")
    with open(out_path, "w") as f:
        json.dump(data, f, indent=2)
    print(f"Saved {out_path} in {time.time()-t0:.2f}s")


if __name__ == "__main__":
    main()

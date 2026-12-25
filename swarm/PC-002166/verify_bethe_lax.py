#!/usr/bin/env python3
"""Self-contained numerical verification for PC-002166:
A microscopic Bethe-Lax correspondence for the Haldane-Shastry chain.

Run with:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python3 submission/PC-002166/verify_bethe_lax.py
"""
import json
import math
import time
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.linalg import expm


def pauli():
    I = np.eye(2, dtype=complex)
    sx = np.array([[0, 1], [1, 0]], dtype=complex)
    sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
    sz = np.array([[1, 0], [0, -1]], dtype=complex)
    return I, sx, sy, sz


def spin_op(L, site, mat):
    I = np.eye(2, dtype=complex)
    ops = [I] * L
    ops[site] = mat
    r = ops[0]
    for o in ops[1:]:
        r = np.kron(r, o)
    return r


def perm_op(L, i, j):
    if i == j:
        return np.eye(2**L, dtype=complex)
    _, sx, sy, sz = pauli()
    d = 2**L
    res = 0.5 * np.eye(d, dtype=complex)
    for s in (sx, sy, sz):
        res += 2.0 * (spin_op(L, i, 0.5 * s) @ spin_op(L, j, 0.5 * s))
    return res


def row_sum(mat, L, d):
    """Compute <u| mat |u> = sum_{x,y=1}^L mat_{xy} as a d x d spin operator."""
    return mat.reshape(L, d, L, d).sum(axis=(0, 2))


def build_full_system(L, J=1.0):
    d = 2**L
    q = 2.0 * np.pi / L
    z = np.array([np.exp(2j * np.pi * j / L) for j in range(L)])
    P = {}
    for i in range(L):
        for j in range(i, L):
            p = perm_op(L, i, j)
            P[(i, j)] = p
            P[(j, i)] = p
    _, sx, sy, sz = pauli()
    S = [[spin_op(L, i, 0.5 * m) for i in range(L)] for m in (sx, sy, sz)]
    Sblk = []
    for a in range(3):
        sb = np.zeros((L * d, L * d), dtype=complex)
        for i in range(L):
            sb[i * d:(i + 1) * d, i * d:(i + 1) * d] = S[a][i]
        Sblk.append(sb)
    Lb = np.zeros((L * d, L * d), dtype=complex)
    Lc = np.zeros((L * d, L * d), dtype=complex)
    Ms = np.zeros((L * d, L * d), dtype=complex)
    Pblk = np.zeros((L * d, L * d), dtype=complex)
    w = np.zeros((L, L), dtype=float)
    for i in range(L):
        dm = np.zeros((d, d), dtype=complex)
        for j in range(L):
            Pblk[i * d:(i + 1) * d, j * d:(j + 1) * d] = P[(i, j)]
            if i != j:
                wij = J * (np.pi / L)**2 / (np.sin(np.pi * (i - j) / L)**2)
                w[i, j] = wij
                Lb[i * d:(i + 1) * d, j * d:(j + 1) * d] = q * (z[i] / (z[i] - z[j])) * P[(i, j)]
                Lc[i * d:(i + 1) * d, j * d:(j + 1) * d] = -1j * (np.pi / L) / np.tan(np.pi * (i - j) / L) * P[(i, j)]
                blk = 0.5 * wij * P[(i, j)]
                Ms[i * d:(i + 1) * d, j * d:(j + 1) * d] = blk
                dm -= blk
        Ms[i * d:(i + 1) * d, i * d:(i + 1) * d] = dm
    H = np.zeros((d, d), dtype=complex)
    for i in range(L):
        for j in range(i + 1, L):
            H += w[i, j] * (0.5 * P[(i, j)] - 0.25 * np.eye(d))
    return dict(L=L, d=d, q=q, J=J, z=z, P=P, Pblk=Pblk, S=S, Sblk=Sblk, Lb=Lb, Lc=Lc, Ms=Ms, H=H, w=w)


def build_momentum_blocks(L, J=1.0, max_ndn=None):
    """Build exact translation-symmetry blocks of H for each (n_dn, Q)."""
    def rot(s, sh):
        return ((s << sh) | (s >> (L - sh))) & ((1 << L) - 1)

    def canon(s):
        best = s
        best_r = 0
        cur = s
        for sh in range(1, L):
            cur = ((cur << 1) | (cur >> (L - 1))) & ((1 << L) - 1)
            if cur < best:
                best = cur
                best_r = sh
        return best, best_r

    w_pair = np.zeros((L, L))
    for i in range(L):
        for j in range(i + 1, L):
            w_pair[i, j] = w_pair[j, i] = J * (np.pi / L)**2 / (np.sin(np.pi * (i - j) / L)**2)

    if max_ndn is None:
        max_ndn = L // 2
    sectors = {}
    for n_dn in range(max_ndn + 1):
        orbits = {}
        for comb in combinations(range(L), n_dn):
            s = 0
            for b in comb:
                s |= (1 << b)
            c, _ = canon(s)
            if c not in orbits:
                orbits[c] = next(k for k in range(1, L + 1) if rot(c, k) == c)
        rep_list = sorted(orbits.keys())
        sec_Q = {}
        for Qi in range(L):
            reps = [c for c in rep_list if (Qi * orbits[c]) % L == 0]
            if not reps:
                continue
            ridx = {c: i for i, c in enumerate(reps)}
            dim = len(reps)
            H = np.zeros((dim, dim), dtype=complex)
            phase_LUT = np.exp(-1j * 2 * np.pi * Qi * np.arange(L) / L)
            for a, c in enumerate(reps):
                pa = orbits[c]
                diag = 0.0
                for i in range(L):
                    bi = (c >> i) & 1
                    for j in range(i + 1, L):
                        bj = (c >> j) & 1
                        if bi == bj:
                            diag += 0.25 * w_pair[i, j]
                        else:
                            diag -= 0.25 * w_pair[i, j]
                            c2, r2 = canon(c ^ (1 << i) ^ (1 << j))
                            if c2 in ridx:
                                H[ridx[c2], a] += 0.5 * w_pair[i, j] * math.sqrt(pa / orbits[c2]) * phase_LUT[r2]
                H[a, a] += diag
            ev, ec = np.linalg.eigh(H)
            sec_Q[Qi] = (reps, ridx, ev, ec)
        sectors[n_dn] = (orbits, sec_Q)
    return sectors, w_pair, canon


def test1_lax_pair():
    print("[Test 1] Frozen Heisenberg-Lax pair & intertwining identities")
    out = {}
    for L, J in [(3, 1.3), (4, 1.3), (5, 0.7), (6, 1.1)]:
        sys = build_full_system(L, J)
        d, Lb, Lc, Ms, Pblk, H, S, Sblk, q = (
            sys["d"], sys["Lb"], sys["Lc"], sys["Ms"], sys["Pblk"],
            sys["H"], sys["S"], sys["Sblk"], sys["q"],
        )
        Hblk = np.kron(np.eye(L), H)
        err_L_herm = float(np.linalg.norm(Lb - Lb.conj().T))
        err_M_herm = float(np.linalg.norm(Ms - Ms.conj().T))
        err_M_row = float(np.max([np.linalg.norm(sum(Ms[i*d:(i+1)*d, j*d:(j+1)*d] for j in range(L))) for i in range(L)]))
        err_M_col = float(np.max([np.linalg.norm(sum(Ms[i*d:(i+1)*d, j*d:(j+1)*d] for i in range(L))) for j in range(L)]))
        err_lax_L = float(np.linalg.norm((Hblk @ Lb - Lb @ Hblk) - (Lb @ Ms - Ms @ Lb)))
        err_lax_P = float(np.linalg.norm((Hblk @ Pblk - Pblk @ Hblk) - (Pblk @ Ms - Ms @ Pblk)))
        err_lax_Lc = float(np.linalg.norm((Hblk @ Lc - Lc @ Hblk) - (Lc @ Ms - Ms @ Lc)))
        err_int_L = 0.0
        err_int_R = 0.0
        for i in range(L):
            comm_Sz = H @ S[2][i] - S[2][i] @ H
            lhs_r = sum(S[2][m] @ Ms[m*d:(m+1)*d, i*d:(i+1)*d] for m in range(L))
            rhs_l = -sum(Ms[i*d:(i+1)*d, k*d:(k+1)*d] @ S[2][k] for k in range(L))
            err_int_L = max(err_int_L, float(np.linalg.norm(comm_Sz - lhs_r)))
            err_int_R = max(err_int_R, float(np.linalg.norm(comm_Sz - rhs_l)))
        Q1z = row_sum(Sblk[2] @ Lb, L, d)
        Lam = sum((np.pi / L) / np.tan(np.pi * (i - j) / L) * (S[0][i] @ S[1][j] - S[1][i] @ S[0][j])
                  for i in range(L) for j in range(L) if i != j)
        Sztot = sum(S[2])
        err_Q1z_Lam = float(np.linalg.norm(Q1z - (0.5 * q * (L - 1) * Sztot - Lam)))
        out[f"L={L}"] = dict(
            J=J, err_L_herm=err_L_herm, err_M_herm=err_M_herm,
            err_M_row=err_M_row, err_M_col=err_M_col,
            err_lax_L=err_lax_L, err_lax_P=err_lax_P, err_lax_Lc=err_lax_Lc,
            err_int_left=err_int_L, err_int_right=err_int_R, err_Q1z_Lambda=err_Q1z_Lam,
        )
        print(f"  L={L} (J={J}): lax_L={err_lax_L:.2e}, lax_P={err_lax_P:.2e}, lax_Lc={err_lax_Lc:.2e}, "
              f"int=({err_int_L:.2e},{err_int_R:.2e}), Q1z-Lam={err_Q1z_Lam:.2e}")
    return out


def test2_raw_spectrum():
    print("[Test 2] Raw-spectrum obstruction for L_b (and contrast with L_c)")
    out = {"Lb_sectors": {}, "Lc_L4_distinct_evals": None, "Tr_CS4_check": None}
    for L in [3, 4, 5, 6, 7, 8, 9]:
        q = 2.0 * np.pi / L
        z = np.array([np.exp(2j * np.pi * j / L) for j in range(L)])
        th = np.array([[0.0j if i == j else q * z[i] / (z[i] - z[j]) for j in range(L)] for i in range(L)])
        ev_th = np.array([q * ((L + 1) / 2 - m) for m in range(1, L + 1)])
        ndn_list = [4] if L == 9 else list(range(L // 2 + 1))
        for n_dn in ndn_list:
            states = []
            for comb in combinations(range(L), n_dn):
                s = 0
                for b in comb:
                    s |= (1 << b)
                states.append(s)
            idx = {s: a for a, s in enumerate(states)}
            d = len(states)
            Lb = np.zeros((L * d, L * d), dtype=complex)
            for i in range(L):
                for j in range(L):
                    if i == j:
                        continue
                    t = th[i, j]
                    for a, s in enumerate(states):
                        bi = (s >> i) & 1
                        bj = (s >> j) & 1
                        b_idx = a if bi == bj else idx[s ^ (1 << i) ^ (1 << j)]
                        Lb[i * d + b_idx, j * d + a] = t
            ev = np.linalg.eigvalsh(Lb)
            pred = np.sort(np.repeat(ev_th, d))
            err = float(np.max(np.abs(ev - pred)))
            out["Lb_sectors"][f"L={L},n_dn={n_dn}"] = dict(dim=L * d, max_err=err)
            if n_dn == L // 2:
                print(f"  L={L}, n_dn={n_dn} (dim={L*d}): max|eig(L) - repeat(k_b, {d})| = {err:.2e}")
    # Contrast: L_c at L=4 has spin-dependent eigenvalues
    sys4 = build_full_system(4, 1.0)
    ev_lc = np.linalg.eigvalsh(sys4["Lc"] / (sys4["q"] / 2.0))
    distinct_lc = sorted(set(np.round(ev_lc, 4).tolist()))
    # Note: scalar cotangent matrix eigenvalues
    c0 = np.array([[0.0j if i == j else -1j / np.tan(np.pi * (i - j) / 4) for j in range(4)] for i in range(4)])
    ev_c0 = sorted(np.round(np.linalg.eigvalsh(c0), 4).tolist())
    out["Lc_L4_distinct_evals"] = dict(scaled_Lc=distinct_lc, scaled_scalar_c0=ev_c0)
    print(f"  L=4 L_c/(pi/4) distinct evals: {distinct_lc} vs scalar c0: {ev_c0}")
    return out


def test3_GT_and_TBA():
    print("[Test 3] Spin-weighted Lax resolvent T^{11}(u), GT bijection & 1D Ising TBA")
    out = {"GT": {}, "TBA_thermo": {}, "finite_L_Ising": {}, "zero_run_contrast": {}}
    u0 = 7.3
    for L in [3, 4, 5, 6]:
        sys = build_full_system(L, 1.0)
        d, q, Lb, H, S = sys["d"], sys["q"], sys["Lb"], sys["H"], sys["S"]
        Pup_blk = np.zeros((L * d, L * d), dtype=complex)
        for i in range(L):
            Pup_blk[i * d:(i + 1) * d, i * d:(i + 1) * d] = 0.5 * np.eye(d) + S[2][i]
        R = np.linalg.inv(u0 * np.eye(L * d) - Lb / q)
        T11 = np.eye(d, dtype=complex) + row_sum(Pup_blk @ R, L, d)
        err_herm = float(np.linalg.norm(T11 - T11.conj().T))
        evT, vecT = np.linalg.eigh(T11)
        # Match every eigenvector to unique bitstring s in {0,1}^L
        err_H_off = float(np.max(np.abs((vecT.conj().T @ H @ vecT) - np.diag(np.diag(vecT.conj().T @ H @ vecT)))))
        E_diag = np.diag(vecT.conj().T @ H @ vecT).real
        Sz_op = sum(S[2])
        Sz_diag = np.diag(vecT.conj().T @ Sz_op @ vecT).real
        E0 = (np.pi**2 / 24.0) * L * (1.0 - 1.0 / L**2)
        pred_map = {}
        for mask in range(1 << L):
            s = [(mask >> j) & 1 for j in range(L)]
            t_val = 1.0
            for j in range(1, L + 1):
                if s[j - 1] == 1:
                    t_val *= (u0 + (L + 3) / 2.0 - j) / (u0 + (L + 1) / 2.0 - j)
            dE = 0.0
            for j in range(1, L):
                if s[j - 1] == 1 and s[j] == 0:
                    kj = 2.0 * np.pi * j / L - np.pi
                    dE += 0.25 * (kj**2 - np.pi**2)
            pred_map[mask] = (t_val, E0 + dE, sum(s) - L / 2.0)
        used = set()
        max_dT = 0.0
        max_dE = 0.0
        max_dSz = 0.0
        for a in range(d):
            best = min((m for m in pred_map if m not in used), key=lambda m: abs(pred_map[m][0] - evT[a]))
            used.add(best)
            tp, ep, sp = pred_map[best]
            max_dT = max(max_dT, abs(evT[a] - tp))
            max_dE = max(max_dE, abs(E_diag[a] - ep))
            max_dSz = max(max_dSz, abs(Sz_diag[a] - sp))
        out["GT"][f"L={L}"] = dict(err_T11_herm=err_herm, err_H_offdiag=err_H_off,
                                   max_dT11=float(max_dT), max_dE=float(max_dE), max_dSz=float(max_dSz))
        print(f"  L={L}: |T11-pred|={max_dT:.2e}, |E-pred|={max_dE:.2e}, |Sz-pred|={max_dSz:.2e}, |H_off|={err_H_off:.2e}")

    # 1D classical Ising transfer matrix vs Bulchandani-Ha eqs. (37), (41), (42)
    ks = np.linspace(-np.pi, np.pi, 4001)
    dk = ks[1] - ks[0]
    for beta, h in [(1.3, 0.5), (0.7, 0.3)]:
        e0 = 0.25 * (ks**2 - np.pi**2)
        mu = np.arcsinh(np.exp(0.5 * beta * e0) * np.sinh(beta * h)) / (beta * h)
        # Transfer matrix M(k) = [[e^{-bh}, e^{-bh}], [e^{bh - b e0}, e^{bh}]]
        lam_p = np.cosh(beta * h) + np.sqrt(np.sinh(beta * h)**2 + np.exp(-beta * e0))
        lam_m = np.cosh(beta * h) - np.sqrt(np.sinh(beta * h)**2 + np.exp(-beta * e0))
        f_ising = np.pi**2 / 24.0 - (1.0 / beta) * float(np.trapezoid(np.log(lam_p), ks) / (2.0 * np.pi))
        # Exact algebra: lam_p(k) = e^{-beta e_0(k)/2} sinh(beta h (1+mu)) / sinh(beta h),
        # and -(1/2) int_{-pi}^{pi} e_0(k) dk/(2pi) = +pi^2/12, so +pi^2/24 - pi^2/12 = -pi^2/24,
        # matching Bulchandani & Ha (2024) Eq. (41) identically!
        f_bh = -np.pi**2 / 24.0 - (1.0 / beta) * float(
            np.trapezoid(np.log(np.sinh(beta * h * (1.0 + mu)) / np.sinh(beta * h)), ks) / (2.0 * np.pi)
        )
        # Check BH eq (37): varsigma = (1/2pi) tanh(beta h mu)
        # From M(k): p_1 = (e^{bh} - lam_m) / (lam_p - lam_m), wait check M v = lam_p v:
        #   left eigenvector l = (e^{bh - b e0}, lam_p - e^{-bh}), right eigenvector r = (e^{-bh}, lam_p - e^{-bh})^T
        w0 = np.exp(beta * h - beta * e0) * np.exp(-beta * h)
        w1 = (lam_p - np.exp(-beta * h))**2
        p1 = w1 / (w0 + w1)
        p0 = w0 / (w0 + w1)
        sig_ising = (p1 - p0) / (2.0 * np.pi)
        sig_bh = np.tanh(beta * h * mu) / (2.0 * np.pi)
        # P(10 | k) = l_1 * M_{10} * r_0 / (lam_p * (l . r))
        p10 = ((lam_p - np.exp(-beta * h)) * np.exp(beta * h - beta * e0) * np.exp(-beta * h)) / (lam_p * (w0 + w1))
        sum_rho_ising = p10 / (2.0 * np.pi)
        sum_rho_bh = np.sinh(beta * h) / (4.0 * np.pi * np.cosh(beta * h * mu) * np.sinh(beta * h * (1.0 + mu)))
        out["TBA_thermo"][f"beta={beta},h={h}"] = dict(
            f_ising=f_ising, f_bh=f_bh, diff_f=abs(f_ising - f_bh),
            max_diff_varsigma=float(np.max(np.abs(sig_ising - sig_bh))),
            max_diff_sum_rho=float(np.max(np.abs(sum_rho_ising - sum_rho_bh))),
        )
        print(f"  TBA (beta={beta},h={h}): |df|={abs(f_ising-f_bh):.2e}, "
              f"|d_sig|={np.max(np.abs(sig_ising-sig_bh)):.2e}, |d_sum_rho|={np.max(np.abs(sum_rho_ising-sum_rho_bh)):.2e}")

    # Contrast at beta=0, h=0: geometric 0-run P(1 0^n 1) = 2^{-(n+2)} vs TBA rho_n = 1/(2pi n(n+1)(n+2))
    # Verify BH eq. (28) limit beta->0, h->0: rho_n -> 1/(2pi * n(n+1)(n+2))!
    # Check: (sinh(eps)^2 * sinh(eps)) / (sinh(n*eps) * sinh((n+1)*eps) * sinh((n+2)*eps)) -> 1/(n(n+1)(n+2))!
    # Wait: include factor 1/(2pi) and sum_n n * rho_n = 1/(4pi): sum_{n=1}^inf 1/((n+1)(n+2)) = 1/2!
    # Exact match: 1/(2pi) * 1/2 = 1/(4pi)! And sum_n rho_n = 1/(8pi) = P(10)/(2pi) = (1/4)/(2pi)!
    out["zero_run_contrast"] = {
        str(n): dict(
            P_10n1_over_2pi=float((0.5**(n + 2)) / (2.0 * np.pi)),
            TBA_rho_n_infT=float(1.0 / (2.0 * np.pi * n * (n + 1) * (n + 2))),
        )
        for n in [1, 2, 3, 4]
    }
    print(f"  Contrast beta=0,h=0: sum_n n/(2pi n(n+1)(n+2)) = 1/(4pi), P(1 0^n 1)/(2pi) = 2^-(n+2)/(2pi) (geometric != O(n^-3))")

    # Finite-L Ising transfer matrix vs exact HS (beta=1.0, h=0.0) for L=4,6,8,10
    beta = 1.0
    for L in [4, 6, 8, 10]:
        # Exact HS via momentum blocks
        sectors, _, _ = build_momentum_blocks(L, 1.0)
        Z_ex = 0.0
        S2_ex = 0.0
        for n_dn, (_, sec_Q) in sectors.items():
            mult = 2.0 if n_dn < L - n_dn else 1.0
            sz_val = 0.5 * L - n_dn
            for Qi, (_, _, ev, _) in sec_Q.items():
                w_b = mult * float(np.sum(np.exp(-beta * ev)))
                Z_ex += w_b
                S2_ex += w_b * sz_val**2
        E0 = (np.pi**2 / 24.0) * L * (1.0 - 1.0 / L**2)
        f_ex = -math.log(Z_ex) / (L * beta)
        K0_ex = S2_ex / (L * Z_ex)
        # Finite-L Ising product over j=1..L-1 (boundary s_0 = 0? No: j=1..L, no wrap term e_0(k_L)=0!)
        # Sum over s_1..s_L with energy E0 + sum_{j=1}^{L-1} e_0(k_j) s_j (1 - s_{j+1})
        # Use 2x2 transfer matrix for exact open chain of L bits (with e_0(k_j) on link j -> j+1)!
        v = np.array([1.0, 1.0])
        # Track generating function for S^z with small h via finite diff
        def logZ_ising(h_val):
            M_tot = np.eye(2)
            for j in range(1, L):
                kj = 2.0 * np.pi * j / L - np.pi
                e0j = 0.25 * (kj**2 - np.pi**2)
                Mj = np.array([[math.exp(-beta * h_val), math.exp(-beta * h_val)],
                               [math.exp(beta * h_val - beta * e0j), math.exp(beta * h_val)]])
                M_tot = M_tot @ Mj
            vend = np.array([math.exp(-beta * h_val), math.exp(beta * h_val)])
            return -beta * E0 + math.log(float(np.ones(2) @ M_tot @ vend))
        lz0 = logZ_ising(0.0)
        f_is = -lz0 / (L * beta)
        eps = 1e-4
        K0_is = (logZ_ising(eps) - 2.0 * lz0 + logZ_ising(-eps)) / (4.0 * L * (beta * eps)**2)
        out["finite_L_Ising"][f"L={L}"] = dict(
            f_exact=f_ex, f_ising=f_is, diff_f=abs(f_ex - f_is),
            K0_exact=K0_ex, K0_ising=K0_is, diff_K0=abs(K0_ex - K0_is),
        )
        print(f"  Finite-L Ising L={L:2d}: |df|={abs(f_ex-f_is):.2e}, |dK0|={abs(K0_ex-K0_is):.2e}")
    return out


def test4_Zr_and_rank4():
    print("[Test 4] Exact Z^{-r} commutator identity & rank-4 closed equation")
    out = {"Zr_comm": {}, "rank4_eq": {}, "r2_n0_closure": {}}
    J = 1.3
    for L in [4, 5, 6]:
        sys = build_full_system(L, J)
        d, q, z, Lb, Ms, Pblk, H, S, Sblk = (
            sys["d"], sys["q"], sys["z"], sys["Lb"], sys["Ms"], sys["Pblk"],
            sys["H"], sys["S"], sys["Sblk"],
        )
        phi_L = expm(-1j * 0.37 * Lb)
        # Check rank-4 identity P = 0.5 |u><u| + 2 sum_a S^a |u><u| S^a - I
        uu = np.ones((L, L), dtype=complex)
        P_r4 = 0.5 * np.kron(uu, np.eye(d)) - np.eye(L * d)
        for a in range(3):
            P_r4 += 2.0 * (Sblk[a] @ np.kron(uu, np.eye(d)) @ Sblk[a])
        err_r4_P = float(np.linalg.norm(Pblk - P_r4))
        out["rank4_eq"][f"L={L}_P_id"] = err_r4_P
        for r in range(1, L):
            qr = r * q
            Zr = np.kron(np.diag(z**(-r)), np.eye(d))
            sum_P = np.zeros((L * d, L * d), dtype=complex)
            for b in range(1, r):
                Zb = np.kron(np.diag(z**b), np.eye(d))
                Zbi = np.kron(np.diag(z**(-b)), np.eye(d))
                sum_P += (1.0 - b / r) * (Zb @ Pblk @ Zbi)
            rhs_mat = -1j * qr * 0.5 * J * Zr @ (Lb - 0.5 * (qr - q) * np.eye(L * d) + q * sum_P)
            err_comm = float(np.linalg.norm(-1j * (Zr @ Ms - Ms @ Zr) - rhs_mat))
            out["Zr_comm"][f"L={L},r={r}"] = err_comm
            # Exact rank-4 closed equation for phi(L) = exp(-0.37i L)
            O_phi = row_sum(Zr @ Sblk[2] @ phi_L, L, d)
            O_kphi = row_sum(Zr @ Sblk[2] @ (Lb @ phi_L), L, d)
            lhs = 1j * (H @ O_phi - O_phi @ H) + 1j * qr * 0.5 * J * (O_kphi - (qr - q) * O_phi)
            rhs = np.zeros((d, d), dtype=complex)
            for b in range(1, r):
                S_rb = [sum(z[j]**(-(r - b)) * S[a][j] for j in range(L)) for a in range(3)]
                Zbi = np.kron(np.diag(z**(-b)), np.eye(d))
                sig_x = row_sum(Zbi @ Sblk[0] @ phi_L, L, d)
                sig_y = row_sum(Zbi @ Sblk[1] @ phi_L, L, d)
                sing_b = row_sum(Zbi @ phi_L, L, d)
                rhs += -1j * qr * 0.5 * J * q * (1.0 - b / r) * (
                    1j * (S_rb[1] @ sig_x - S_rb[0] @ sig_y) + 0.5 * S_rb[2] @ sing_b
                )
            err_eq = float(np.linalg.norm(lhs - rhs))
            out["rank4_eq"][f"L={L},r={r}"] = err_eq
            if r <= 2:
                print(f"  L={L}, r={r}: |Zr_comm|={err_comm:.2e}, |rank4_eq|={err_eq:.2e}, |P_id|={err_r4_P:.2e}")
        # Exact r=2, n=0 closure: <u| Z^{-2} S^z Z P Z^{-1} |u> == 0
        Z2 = np.kron(np.diag(z**(-2)), np.eye(d))
        Zp = np.kron(np.diag(z), np.eye(d))
        Zi = np.kron(np.diag(z**(-1)), np.eye(d))
        err_r2n0 = float(np.linalg.norm(row_sum(Z2 @ Sblk[2] @ Zp @ Pblk @ Zi, L, d)))
        out["r2_n0_closure"][f"L={L}"] = err_r2n0
        print(f"  L={L} r=2,n=0 closure: |<u|Z^-2 Sz Z P Z^-1|u>| = {err_r2n0:.2e}")
    return out


def test5_r1_exact_and_eq81():
    print("[Test 5] Exact r=1 streaming, A_m, fixed-M weights, Eq. (81) & finite-T K_m")
    out = {"op_evolution": {}, "A_m_and_T11": {}, "fixed_M_weights": {}, "finite_T_Km": {}, "eq81_mom": {}}
    J = 1.3
    t_test = 1.73
    for L in [3, 4, 5, 6]:
        sys = build_full_system(L, J)
        d, q, z, Lb, H, S, Sblk = sys["d"], sys["q"], sys["z"], sys["Lb"], sys["H"], sys["S"], sys["Sblk"]
        Zinv = np.kron(np.diag(z**(-1)), np.eye(d))
        Szq = sum(z[x]**(-1) * S[2][x] for x in range(L))
        Sq = sum(z[x] * S[2][x] for x in range(L))
        U = expm(1j * H * t_test)
        Szq_t = U @ Szq @ U.conj().T
        pred_t = row_sum(Zinv @ Sblk[2] @ expm(-1j * q * 0.5 * J * t_test * Lb), L, d)
        err_ev = float(np.linalg.norm(Szq_t - pred_t))
        out["op_evolution"][f"L={L}"] = err_ev
        # Eigenoperators A_m
        evL, ecL = np.linalg.eigh(Lb)
        evals_b = np.array([q * ((L + 1) / 2.0 - m) for m in range(1, L + 1)])
        Ams = []
        err_adH = 0.0
        for km in evals_b:
            mask = np.abs(evL - km) < 1e-8
            Pim = ecL[:, mask] @ ecL[:, mask].conj().T
            Am = row_sum(Zinv @ Sblk[2] @ Pim, L, d)
            Ams.append(Am)
            err_adH = max(err_adH, float(np.linalg.norm((H @ Am - Am @ H) + q * 0.5 * J * km * Am)))
        err_ortho = float(max(abs(np.trace(Ams[m] @ Ams[n].conj().T) / (L * d) - (1.0 / (4 * L) if m == n else 0.0))
                              for m in range(L) for n in range(L)))
        # T_q^{11} + T_q^{22} = 0
        Pup_blk = 0.5 * np.eye(L * d) + Sblk[2]
        Pdn_blk = 0.5 * np.eye(L * d) - Sblk[2]
        err_sum_T = float(np.linalg.norm(row_sum(Zinv @ (Pup_blk + Pdn_blk) @ expm(-1j * 0.37 * Lb), L, d)))
        # Finite h_tilde at beta=0
        ht = 0.7
        Sztot_d = np.diag(sum(S[2])).real
        rho_h = np.diag(np.exp(2.0 * ht * Sztot_d))
        rho_h /= np.trace(rho_h)
        err_ht = float(max(abs(np.trace(rho_h @ Sq @ Am) / L - 1.0 / (4.0 * L * math.cosh(ht)**2)) for Am in Ams))
        out["A_m_and_T11"][f"L={L}"] = dict(err_adH=err_adH, err_ortho=err_ortho, err_T11_plus_T22=err_sum_T, err_ht=err_ht)
        # Fixed-M weights for L = 4, 5, 6
        if L >= 4:
            fm = {}
            for M in range(1, L):
                diag_M = (np.abs(Sztot_d - (0.5 * L - M)) < 1e-6).astype(float)
                rho_M = np.diag(diag_M / diag_M.sum())
                pred = M * (L - M) / (L**2 * (L - 1.0))
                err_M = float(max(abs(np.trace(rho_M @ Sq @ Am).real / L - pred) for Am in Ams))
                fm[f"M={M}"] = err_M
            out["fixed_M_weights"][f"L={L}"] = fm
        print(f"  L={L}: |Szq(t)-pred|={err_ev:.2e}, |adH|={err_adH:.2e}, |ortho|={err_ortho:.2e}, "
              f"|T11+T22|={err_sum_T:.2e}, |ht_wt|={err_ht:.2e}")

    # Momentum blocks for L=6, 8, 10, 12 (finite-T K_m) and L=6, 8, 10, 12, 14 (Eq. 81 at t=1/q)
    beta = 1.0
    for L in [6, 8, 10, 12, 14]:
        sectors, _, _ = build_momentum_blocks(L, 1.0)
        q = 2.0 * np.pi / L
        z = np.array([np.exp(2j * np.pi * x / L) for x in range(L)])
        evals_b = np.array([q * ((L + 1) / 2.0 - m) for m in range(1, L + 1)])
        oms = q * 0.5 * evals_b
        # Eq. (81) at tau = q*t = 1.0
        t1 = 1.0 / q
        c_ex = 0.0
        Z = 0.0
        K_m = np.zeros(L)
        unm_wt = 0.0
        for n_dn, (_, sec_Q) in sectors.items():
            mult = 2.0 if n_dn < L - n_dn else 1.0
            for Qi, (repsA, _, evA, ecA) in sec_Q.items():
                Z += mult * float(np.sum(np.exp(-beta * evA)))
                Qprev = (Qi - 1) % L
                if Qprev not in sec_Q:
                    continue
                repsB, ridxB, evB, ecB = sec_Q[Qprev]
                Mmat = np.zeros((len(repsB), len(repsA)), dtype=complex)
                for a, c in enumerate(repsA):
                    if c in ridxB:
                        Mmat[ridxB[c], a] = sum(z[x] * (-0.5 if ((c >> x) & 1) else 0.5) for x in range(L))
                ME = ecB.conj().T @ Mmat @ ecA
                dE = evB[:, None] - evA[None, :]
                wt2 = np.abs(ME)**2
                c_ex += mult * float(np.sum(wt2 * np.cos(dE * t1))) / (L * (2**L))
                if L <= 12:
                    with np.errstate(divide="ignore", invalid="ignore"):
                        kfac = np.where(np.abs(dE) > 1e-10,
                                        (np.exp(-beta * evA)[None, :] - np.exp(-beta * evB)[:, None]) / (beta * dE),
                                        np.exp(-beta * evA)[None, :])
                    matched = np.zeros_like(wt2, dtype=bool)
                    for m in range(L):
                        mask = np.abs(dE - oms[m]) < 1e-7
                        matched |= mask
                        K_m[m] += mult * float(np.sum((kfac * wt2)[mask])) / L
                    unm_wt += mult * float(np.sum(wt2[~matched & (wt2 > 1e-20)]))
        c_emp = float(0.25 * np.mean(np.cos(oms * t1)))
        out["eq81_mom"][f"L={L}"] = dict(C_exact=c_ex, C_eq81=c_emp, diff=abs(c_ex - c_emp))
        if L <= 12:
            K_m /= Z
            e0_b = 0.25 * (evals_b**2 - np.pi**2)
            mu_b = np.exp(0.5 * beta * e0_b)
            bh_Km = mu_b / (4.0 * L)
            max_rel = float(np.max(np.abs(L * K_m - L * bh_Km) / (L * bh_Km)))
            out["finite_T_Km"][f"L={L}"] = dict(
                beta=beta, unmatched_wt=unm_wt,
                LK_mid=float(L * K_m[L // 2 - 1]), Lbh_mid=float(L * bh_Km[L // 2 - 1]),
                max_abs_diff_LK=float(np.max(np.abs(L * K_m - L * bh_Km))), max_rel_diff=max_rel,
            )
            print(f"  L={L:2d}: |C_ex-Eq81|={abs(c_ex-c_emp):.2e}, K_m unm={unm_wt:.2e}, "
                  f"max|L*Km - mu/4|={np.max(np.abs(L*K_m-L*bh_Km)):.5f}")
        else:
            print(f"  L={L:2d}: |C_ex-Eq81|={abs(c_ex-c_emp):.2e}")
    return out


def test6_Hq_Q3_and_controls():
    print("[Test 6] Exact H_{-q} & Q_{3,-q} theorem + negative controls")
    out = {"Lambda_Hq": {}, "Hq_weights": {}, "Q3_weights": {}, "Lambda_H2q": {}, "controls": {}}
    # 6a. [Lambda^z, H_{-q}] exact identity (full space L=3..6, generic J)
    for L, J in [(3, 1.7), (4, 1.3), (5, 0.7), (6, 1.1)]:
        sys = build_full_system(L, J)
        d, q, z, Lb, S, Sblk, P, w = sys["d"], sys["q"], sys["z"], sys["Lb"], sys["S"], sys["Sblk"], sys["P"], sys["w"]
        Lam = sum((np.pi / L) / np.tan(np.pi * (i - j) / L) * (S[0][i] @ S[1][j] - S[1][i] @ S[0][j])
                  for i in range(L) for j in range(L) if i != j)
        Hq = sum(z[x]**(-1) * 0.5 * w[x, y] * (0.5 * P[(x, y)] - 0.25 * np.eye(d))
                 for x in range(L) for y in range(L) if x != y)
        Zinv = np.kron(np.diag(z**(-1)), np.eye(d))
        rhs = -(q * J / 4.0) * row_sum(Zinv @ Sblk[2] @ (((np.pi - 0.5 * q)**2) * np.eye(L * d) - Lb @ Lb), L, d)
        err = float(np.linalg.norm((Lam @ Hq - Hq @ Lam) - rhs))
        out["Lambda_Hq"][f"L={L}"] = dict(J=J, err=err)
        print(f"  [Lam^z, H_{{-q}}] L={L} (J={J}): err={err:.2e}")
        # Check exact energy-current identity Q3_{-q} = (8i/q) (L/pi)^3 [H, H_{-q}] for L=5, 6 (with J=1)
        if L in (5, 6):
            Hq1 = Hq / J
            H1 = sys["H"] / J
            q3_q = np.zeros((d, d), dtype=complex)
            for x in range(L):
                for y in range(L):
                    if y == x:
                        continue
                    for u in range(L):
                        if u == x or u == y:
                            continue
                        den = math.sin(math.pi * (x - y) / L) * math.sin(math.pi * (y - u) / L) * math.sin(math.pi * (u - x) / L)
                        q3_q += z[x]**(-1) * (P[(x, y)] @ P[(y, u)]) / den
            dHq = 1j * (H1 @ Hq1 - Hq1 @ H1)
            # Check coeff: from check_H_Q3_relation.py, q3_q = c * i[H, Hq] with c * (-iq) = -8i * (L/pi)^3 => c = (8/q)*(L/pi)^3
            c_pred = (8.0 / q) * ((L / np.pi)**3)
            err_q3 = float(np.linalg.norm(q3_q - c_pred * dHq) / np.linalg.norm(q3_q))
            out["Q3_weights"][f"L={L}_comm_err"] = err_q3
            print(f"  Q3_{{-q}} = (8/q)(L/pi)^3 i[H, H_{{-q}}] L={L}: rel_err={err_q3:.2e}")
            # Also check r=2 identity [Lam^z, H_{-2q}]
            Hq2 = sum(z[x]**(-2) * 0.5 * w[x, y] * (0.5 * P[(x, y)] - 0.25 * np.eye(d))
                      for x in range(L) for y in range(L) if x != y)
            Z2 = np.kron(np.diag(z**(-2)), np.eye(d))
            Ls = Lb - 0.5 * q * np.eye(L * d)
            rhs2 = -(2.0 * q * J / 4.0) * row_sum(Z2 @ Sblk[2] @ (((np.pi - q)**2) * np.eye(L * d) - Ls @ Ls), L, d)
            err2 = float(np.linalg.norm((Lam @ Hq2 - Hq2 @ Lam) - rhs2))
            out["Lambda_H2q"][f"L={L}"] = dict(J=J, err=err2)
            print(f"  [Lam^z, H_{{-2q}}] L={L} (J={J}): err={err2:.2e}")

    # 6b. Momentum-block exact H_{-q} weights for L=4,5,6,7,8 (+ sample L=9) and Q3_{-q} for L=5,6,7
    for L in [4, 5, 6, 7, 8, 9]:
        ndn_cap = L // 2 if L <= 8 else 4
        sectors, w_pair, canon = build_momentum_blocks(L, 1.0)
        z = np.array([np.exp(2j * np.pi * x / L) for x in range(L)])
        q = 2.0 * np.pi / L
        evals_b = np.array([q * ((L + 1) / 2.0 - m) for m in range(1, L + 1)])
        oms = q * 0.5 * evals_b
        wt_by_m = np.zeros(L)
        wt_unm = 0.0
        n_tot = 0
        n_m = 0
        Q_list = list(range(L)) if L <= 8 else [0, 2]
        ndn_iter = range(L // 2 + 1) if L <= 8 else [2, 3, 4]
        for n_dn in ndn_iter:
            orbits, sec_Q = sectors[n_dn]
            mult = 2.0 if n_dn < L - n_dn else 1.0
            for Qi in Q_list:
                Qnext = (Qi + 1) % L
                if Qi not in sec_Q or Qnext not in sec_Q:
                    continue
                repsA, _, evA, ecA = sec_Q[Qi]
                repsB, ridxB, evB, ecB = sec_Q[Qnext]
                M = np.zeros((len(repsB), len(repsA)), dtype=complex)
                phase_B = np.exp(-1j * 2 * np.pi * Qnext * np.arange(L) / L)
                for a, c in enumerate(repsA):
                    pa = orbits[c]
                    for i in range(L):
                        bi = (c >> i) & 1
                        for j in range(i + 1, L):
                            bj = (c >> j) & 1
                            fac = 0.5 * (z[i]**(-1) + z[j]**(-1)) * w_pair[i, j]
                            if bi == bj:
                                if c in ridxB:
                                    M[ridxB[c], a] += 0.25 * fac * math.sqrt(pa / orbits[c])
                            else:
                                if c in ridxB:
                                    M[ridxB[c], a] -= 0.25 * fac * math.sqrt(pa / orbits[c])
                                c2, r2 = canon(c ^ (1 << i) ^ (1 << j))
                                if c2 in ridxB:
                                    M[ridxB[c2], a] += 0.5 * fac * math.sqrt(pa / orbits[c2]) * phase_B[r2]
                ME = ecB.conj().T @ M @ ecA
                dE = evA[None, :] - evB[:, None]
                nz = np.abs(ME) > 1e-8
                wt2 = np.abs(ME)**2
                n_tot += int(np.sum(nz))
                matched = np.zeros_like(nz)
                for m in range(L):
                    mask = nz & (np.abs(dE - oms[m]) < 1e-7)
                    matched |= mask
                    wt_by_m[m] += mult * float(np.sum(wt2[mask]))
                    n_m += int(np.sum(mask))
                wt_unm += mult * float(np.sum(wt2[nz & ~matched]))
        if L <= 8:
            # Exact unnormalized Tr[H_m H_m^dag]/(L 2^L) vs (1/16L) e_0(k_m) e_0(k_{m+1})
            w_abs = wt_by_m / (L * (2**L))
            pred_abs = np.array([0.0] + [((np.pi / L)**4) * m * (L - m) * (m + 1) * (L - m - 1) / (16.0 * L)
                                          for m in range(1, L - 1)] + [0.0])
            wn = wt_by_m / wt_by_m.sum()
            pn = pred_abs / pred_abs.sum()
            max_abs_err = float(np.max(np.abs(w_abs - pred_abs)))
            max_norm_err = float(np.max(np.abs(wn - pn)))
            out["Hq_weights"][f"L={L}"] = dict(matched=n_m, total=n_tot, unmatched_wt=wt_unm,
                                               max_abs_err=max_abs_err, max_norm_err=max_norm_err)
            print(f"  H_{{-q}} L={L}: {n_m}/{n_tot}, unm={wt_unm:.2e}, max|w_norm-pred|={max_norm_err:.2e}, max|w_abs-pred|={max_abs_err:.2e}")
        else:
            out["Hq_weights"][f"L={L}_sample_ndn234_Q02"] = dict(matched=n_m, total=n_tot, unmatched_wt=wt_unm)
            print(f"  H_{{-q}} L={L} (sample n_dn=2,3,4, Q=0,2): {n_m}/{n_tot}, unm={wt_unm:.2e}")

    # 6c. Q3_{-q} exact weights at L=5,6,7
    for L in [5, 6, 7]:
        sectors, _, canon = build_momentum_blocks(L, 1.0)
        z = np.array([np.exp(2j * np.pi * x / L) for x in range(L)])
        q = 2.0 * np.pi / L
        evals_b = np.array([q * ((L + 1) / 2.0 - m) for m in range(1, L + 1)])
        oms = q * 0.5 * evals_b
        s_mat = np.sin(np.pi * (np.arange(L)[:, None] - np.arange(L)[None, :]) / L)
        triples = []
        for x in range(L):
            for y in range(L):
                if y == x:
                    continue
                for u in range(L):
                    if u == x or u == y:
                        continue
                    if x < y and x < u:
                        den = s_mat[x, y] * s_mat[y, u] * s_mat[u, x]
                        triples.append((x, y, u, (z[x]**(-1) + z[y]**(-1) + z[u]**(-1)) / den))
        wt_by_m = np.zeros(L)
        wt_unm = 0.0
        n_tot = 0
        n_m = 0
        for n_dn in range(1, L // 2 + 1):
            orbits, sec_Q = sectors[n_dn]
            mult = 2.0 if n_dn < L - n_dn else 1.0
            for Qi in range(L):
                Qnext = (Qi + 1) % L
                if Qi not in sec_Q or Qnext not in sec_Q:
                    continue
                repsA, _, evA, ecA = sec_Q[Qi]
                repsB, ridxB, evB, ecB = sec_Q[Qnext]
                M = np.zeros((len(repsB), len(repsA)), dtype=complex)
                phase_B = np.exp(-1j * 2 * np.pi * Qnext * np.arange(L) / L)
                for a, c in enumerate(repsA):
                    pa = orbits[c]
                    for x, y, u, fac in triples:
                        bx = (c >> x) & 1
                        by = (c >> y) & 1
                        bu = (c >> u) & 1
                        if bx == by == bu:
                            s2 = c
                        else:
                            s2 = (c & ~((1 << x) | (1 << y) | (1 << u))) | (by << x) | (bu << y) | (bx << u)
                        c2, r2 = canon(s2)
                        if c2 in ridxB:
                            M[ridxB[c2], a] += fac * math.sqrt(pa / orbits[c2]) * phase_B[r2]
                ME = ecB.conj().T @ M @ ecA
                dE = evA[None, :] - evB[:, None]
                nz = np.abs(ME) > 1e-8
                wt2 = np.abs(ME)**2
                n_tot += int(np.sum(nz))
                matched = np.zeros_like(nz)
                for m in range(L):
                    mask = nz & (np.abs(dE - oms[m]) < 1e-7)
                    matched |= mask
                    wt_by_m[m] += mult * float(np.sum(wt2[mask]))
                    n_m += int(np.sum(mask))
                wt_unm += mult * float(np.sum(wt2[nz & ~matched]))
        wn = wt_by_m / wt_by_m.sum()
        pn = np.array([0.0] + [(evals_b[m]**2) * m * (L - m) * (m + 1) * (L - m - 1) for m in range(1, L - 1)] + [0.0])
        pn /= pn.sum()
        err_q3w = float(np.max(np.abs(wn - pn)))
        out["Q3_weights"][f"L={L}"] = dict(matched=n_m, total=n_tot, unmatched_wt=wt_unm, max_norm_err=err_q3w)
        print(f"  Q3_{{-q}} L={L}: {n_m}/{n_tot}, unm={wt_unm:.2e}, max|w_norm-pred|={err_q3w:.2e}")

    # 6d. Negative controls: (S_x.S_{x+1})_{-q} at L=6,7,8; NN chiral at L=6,7; H_{-2q} at L=5,6
    for L in [6, 7, 8]:
        sectors, _, canon = build_momentum_blocks(L, 1.0)
        z = np.array([np.exp(2j * np.pi * x / L) for x in range(L)])
        q = 2.0 * np.pi / L
        evals_b = np.array([q * ((L + 1) / 2.0 - m) for m in range(1, L + 1)])
        oms = q * 0.5 * evals_b
        n_dn = L // 2
        orbits, sec_Q = sectors[n_dn]
        wt_m = 0.0
        wt_unm = 0.0
        n_tot = 0
        n_m = 0
        for Qi in range(L):
            Qnext = (Qi + 1) % L
            if Qi not in sec_Q or Qnext not in sec_Q:
                continue
            repsA, _, evA, ecA = sec_Q[Qi]
            repsB, ridxB, evB, ecB = sec_Q[Qnext]
            M = np.zeros((len(repsB), len(repsA)), dtype=complex)
            phase_B = np.exp(-1j * 2 * np.pi * Qnext * np.arange(L) / L)
            for a, c in enumerate(repsA):
                pa = orbits[c]
                for x in range(L):
                    y = (x + 1) % L
                    bx = (c >> x) & 1
                    by = (c >> y) & 1
                    if bx == by:
                        if c in ridxB:
                            M[ridxB[c], a] += 0.25 * z[x]**(-1) * math.sqrt(pa / orbits[c])
                    else:
                        if c in ridxB:
                            M[ridxB[c], a] -= 0.25 * z[x]**(-1) * math.sqrt(pa / orbits[c])
                        c2, r2 = canon(c ^ (1 << x) ^ (1 << y))
                        if c2 in ridxB:
                            M[ridxB[c2], a] += 0.5 * z[x]**(-1) * math.sqrt(pa / orbits[c2]) * phase_B[r2]
            ME = ecB.conj().T @ M @ ecA
            dE = evA[None, :] - evB[:, None]
            nz = np.abs(ME) > 1e-8
            wt2 = np.abs(ME)**2
            n_tot += int(np.sum(nz))
            dists = np.min(np.abs(dE[nz][:, None] - oms[None, :]), axis=1)
            ok = dists < 1e-7
            n_m += int(np.sum(ok))
            wt_m += float(np.sum(wt2[nz][ok]))
            wt_unm += float(np.sum(wt2[nz][~ok]))
        frac = wt_m / (wt_m + wt_unm)
        out["controls"][f"NN_SS_L={L}_ndn={n_dn}"] = dict(matched=n_m, total=n_tot, frac=frac, unmatched_wt=wt_unm)
        print(f"  Control (S_x.S_{{x+1}})_{{-q}} L={L} (n_dn={n_dn}): {n_m}/{n_tot}, frac={frac:.6f}")

    for L in [6, 7]:
        sectors, _, canon = build_momentum_blocks(L, 1.0)
        z = np.array([np.exp(2j * np.pi * x / L) for x in range(L)])
        q = 2.0 * np.pi / L
        evals_b = np.array([q * ((L + 1) / 2.0 - m) for m in range(1, L + 1)])
        oms = q * 0.5 * evals_b
        orbits, sec_Q = sectors[3]
        wt_m = 0.0
        wt_unm = 0.0
        n_tot = 0
        n_m = 0
        for Qi in range(L):
            Qnext = (Qi + 1) % L
            if Qi not in sec_Q or Qnext not in sec_Q:
                continue
            repsA, _, evA, ecA = sec_Q[Qi]
            repsB, ridxB, evB, ecB = sec_Q[Qnext]
            M = np.zeros((len(repsB), len(repsA)), dtype=complex)
            phase_B = np.exp(-1j * 2 * np.pi * Qnext * np.arange(L) / L)
            for a, c in enumerate(repsA):
                pa = orbits[c]
                for x in range(L):
                    y = (x + 1) % L
                    u = (x + 2) % L
                    bx = (c >> x) & 1
                    by = (c >> y) & 1
                    bu = (c >> u) & 1
                    if not (bx == by == bu):
                        s1 = (c & ~((1 << x) | (1 << y) | (1 << u))) | (by << x) | (bu << y) | (bx << u)
                        c1, r1 = canon(s1)
                        if c1 in ridxB:
                            M[ridxB[c1], a] += z[x]**(-1) * math.sqrt(pa / orbits[c1]) * phase_B[r1]
                        s2 = (c & ~((1 << x) | (1 << y) | (1 << u))) | (bu << x) | (bx << y) | (by << u)
                        c2, r2 = canon(s2)
                        if c2 in ridxB:
                            M[ridxB[c2], a] -= z[x]**(-1) * math.sqrt(pa / orbits[c2]) * phase_B[r2]
            ME = ecB.conj().T @ M @ ecA
            dE = evA[None, :] - evB[:, None]
            nz = np.abs(ME) > 1e-8
            wt2 = np.abs(ME)**2
            n_tot += int(np.sum(nz))
            dists = np.min(np.abs(dE[nz][:, None] - oms[None, :]), axis=1)
            ok = dists < 1e-7
            n_m += int(np.sum(ok))
            wt_m += float(np.sum(wt2[nz][ok]))
            wt_unm += float(np.sum(wt2[nz][~ok]))
        frac = wt_m / (wt_m + wt_unm)
        out["controls"][f"NN_chiral_L={L}_ndn=3"] = dict(matched=n_m, total=n_tot, frac=frac)
        print(f"  Control NN chiral L={L} (n_dn=3): {n_m}/{n_tot}, frac={frac:.6f}")

    # H_{-2q} control at L=5, 6
    for L in [5, 6]:
        sys = build_full_system(L, 1.0)
        d, q, z, P, w, H = sys["d"], sys["q"], sys["z"], sys["P"], sys["w"], sys["H"]
        Hq2 = sum(z[x]**(-2) * 0.5 * w[x, y] * (0.5 * P[(x, y)] - 0.25 * np.eye(d))
                  for x in range(L) for y in range(L) if x != y)
        evH, ecH = np.linalg.eigh(H)
        dE = evH[:, None] - evH[None, :]
        evals_b = np.array([q * ((L + 1) / 2.0 - m) for m in range(1, L + 1)])
        oms2 = 2.0 * q * 0.5 * evals_b
        ME = ecH.conj().T @ Hq2 @ ecH
        nz = np.abs(ME) > 1e-8
        wt2 = np.abs(ME[nz])**2
        ok = np.min(np.abs(dE[nz][:, None] - oms2[None, :]), axis=1) < 1e-7
        frac = float(np.sum(wt2[ok]) / np.sum(wt2))
        out["controls"][f"H_-2q_L={L}"] = dict(matched=int(np.sum(ok)), total=int(np.sum(nz)), frac=frac)
        print(f"  Control H_{{-2q}} L={L}: {int(np.sum(ok))}/{int(np.sum(nz))}, frac={frac:.6f}")
    return out


def test7_r_ge_2_scaling():
    print("[Test 7] Long-wavelength r>=2 scaling (L_b vs L_c, C(q_r, t), Hutchinson R_{r,phi})")
    out = {"kernel_L2048": {}, "C_infT_qr": {}, "hutchinson_R": {}}
    L = 2048
    y = np.arange(1, L)
    zy = np.exp(2j * np.pi * y / L)
    th0y = 1.0 / (1.0 - zy)
    thy0 = zy / (zy - 1.0)
    cot0y = 0.5j / np.tan(np.pi * y / L)
    for denom in [4, 8, 16, 32, 64, 128]:
        r = L // denom
        qr = 2.0 * np.pi * r / L
        c_ex = (1.0 - zy**(-r)) * (np.pi**2 / (L**2 * np.sin(np.pi * y / L)**2))
        c_hy_b = (-1j * np.pi * qr / L) * 1j * (th0y - zy**(-r) * thy0)
        a_hy_b = (-1j * np.pi * qr / L) * 0.5 * np.sum(th0y + zy**(-r) * thy0)
        c_hy_c = (-1j * np.pi * qr / L) * 1j * (cot0y - zy**(-r) * (-cot0y))
        a_hy_c = (-1j * np.pi * qr / L) * 0.5 * np.sum(cot0y + zy**(-r) * (-cot0y))
        n_ex = math.sqrt(0.5 * float(np.sum(np.abs(c_ex)**2)) / 8.0)
        n_Eb = math.sqrt(0.5 * float(np.sum(np.abs(c_ex - c_hy_b)**2)) / 8.0 + abs(a_hy_b)**2 / 4.0)
        n_Ec = math.sqrt(0.5 * float(np.sum(np.abs(c_ex - c_hy_c)**2)) / 8.0 + abs(a_hy_c)**2 / 4.0)
        m2_ratio = float((np.pi**4 / L**4) * np.sum(np.sin(np.pi * r * y / L)**2 / np.sin(np.pi * y / L)**4) / ((np.pi**2 / 12.0) * qr**2))
        m2_pred = 1.0 - qr / np.pi + (qr / (2.0 * np.pi))**2
        out["kernel_L2048"][f"q=2pi/{denom}"] = dict(
            qr=qr, Eb_over_dS=n_Eb / n_ex, Eb_over_dS_sqrtq=(n_Eb / n_ex) / math.sqrt(qr),
            Ec_over_dS=n_Ec / n_ex, Ec_over_dS_sqrtq=(n_Ec / n_ex) / math.sqrt(qr),
            diag_b_over_dS=abs(a_hy_b) / (2.0 * n_ex), diag_c_over_dS=abs(a_hy_c) / (2.0 * n_ex),
            m2_ratio=m2_ratio, m2_pred=m2_pred,
        )
        print(f"  L=2048 q=2pi/{denom:3d}: Eb/dS={n_Eb/n_ex:.4f} (/sqrtq={n_Eb/n_ex/math.sqrt(qr):.3f}), "
              f"Ec/dS={n_Ec/n_ex:.4f} (/sqrtq={n_Ec/n_ex/math.sqrt(qr):.3f}), m2/hy={m2_ratio:.6f}")

    # Exact infinite-T C(q_r, t=1/q_r) for r=2, 3 at L=6,8,10,12,14
    c_hy = 0.25 * math.sin(0.5 * math.pi) / (0.5 * math.pi)
    for L in [6, 8, 10, 12, 14]:
        sectors, _, _ = build_momentum_blocks(L, 1.0)
        entry = {"hydro": c_hy}
        for r in [2, 3]:
            if r >= L // 2 and L >= 8:
                continue
            if r == 3 and L == 6:
                continue
            qr = 2.0 * np.pi * r / L
            t = 1.0 / qr
            zr = np.exp(1j * qr * np.arange(L))
            C_val = 0.0
            for n_dn, (_, sec_Q) in sectors.items():
                mult = 2.0 if n_dn < L - n_dn else 1.0
                for Qi, (repsA, _, evA, ecA) in sec_Q.items():
                    Qprev = (Qi - r) % L
                    if Qprev not in sec_Q:
                        continue
                    repsB, ridxB, evB, ecB = sec_Q[Qprev]
                    M = np.zeros((len(repsB), len(repsA)), dtype=complex)
                    for a, c in enumerate(repsA):
                        if c in ridxB:
                            M[ridxB[c], a] = sum(zr[x] * (-0.5 if ((c >> x) & 1) else 0.5) for x in range(L))
                    ME = ecB.conj().T @ M @ ecA
                    dE = evB[:, None] - evA[None, :]
                    C_val += mult * float(np.sum(np.abs(ME)**2 * np.cos(dE * t))) / (L * (2**L))
            ks = np.array([2.0 * np.pi * m / L - np.pi for m in range(L)])
            e0 = 0.25 * (ks**2 - np.pi**2)
            e0q = 0.25 * (((ks + qr + np.pi) % (2.0 * np.pi) - np.pi)**2 - np.pi**2)
            c_emp = float(0.25 * np.mean(np.cos((e0 - e0q) * t)))
            entry[f"r={r}"] = dict(C_exact=C_val, C_emp=c_emp, diff_ex_emp=C_val - c_emp, diff_ex_hydro=C_val - c_hy)
        out["C_infT_qr"][f"L={L}"] = entry
        msg = " | ".join(f"r={r}: ex={entry[f'r={r}']['C_exact']:.5f} emp={entry[f'r={r}']['C_emp']:.5f}"
                         for r in [2, 3] if f"r={r}" in entry)
        print(f"  C_infT L={L:2d} (hydro={c_hy:.5f}): {msg}")

    # Hutchinson scaling of ||R_{r, phi}||_0 / sqrt(L) and |<S_{q_r}^z, R_{r, phi}>_0| / L
    alpha = 0.5
    rng = np.random.default_rng(123)
    for L in [6, 8, 10]:
        d = 1 << L
        q = 2.0 * np.pi / L
        z = np.array([np.exp(2j * np.pi * j / L) for j in range(L)])
        idx = np.arange(d)
        Sz_i = np.array([np.where((idx >> i) & 1, -0.5, 0.5) for i in range(L)])
        flip_i = [idx ^ (1 << i) for i in range(L)]
        sy_sgn = np.array([np.where((idx >> i) & 1, -0.5j, 0.5j) for i in range(L)])
        pms = {}
        for i in range(L):
            for j in range(i + 1, L):
                bi = (idx >> i) & 1
                bj = (idx >> j) & 1
                pm = np.where(bi == bj, idx, idx ^ (1 << i) ^ (1 << j))
                pms[(i, j)] = pm
                pms[(j, i)] = pm

        def apply_L(V):
            res = np.zeros_like(V)
            for i in range(L):
                for j in range(L):
                    if i != j:
                        res[i] += (q * z[i] / (z[i] - z[j])) * V[j, pms[(i, j)], :]
            return res

        def apply_phi(V):
            res = V.copy()
            term = V.copy()
            for k in range(1, 20):
                term = (-1j * alpha / k) * apply_L(term)
                res += term
                if np.max(np.abs(term)) < 1e-11:
                    break
            return res

        def apply_Sq(a_idx, r_pow, A):
            res = np.zeros_like(A)
            for x in range(L):
                fac = z[x]**r_pow
                if a_idx == 0:
                    res += fac * 0.5 * A[flip_i[x], :]
                elif a_idx == 1:
                    res += fac * sy_sgn[x][:, None] * A[flip_i[x], :]
                else:
                    res += fac * Sz_i[x][:, None] * A
            return res

        ns = 32 if L == 6 else (16 if L == 8 else 6)
        B = (rng.normal(size=(d, ns)) + 1j * rng.normal(size=(d, ns))) / math.sqrt(2.0)
        Vp = apply_phi(np.broadcast_to(B[None, :, :], (L, d, ns)).copy())
        VLp = apply_L(Vp)
        for r in [2, 3]:
            qr = r * q
            def sig_vec(b, a_idx):
                res = np.zeros((d, ns), dtype=complex)
                for x in range(L):
                    fac = z[x]**(-b)
                    if a_idx == 0:
                        res += fac * 0.5 * Vp[x, flip_i[x], :]
                    elif a_idx == 1:
                        res += fac * sy_sgn[x][:, None] * Vp[x, flip_i[x], :]
                    else:
                        res += fac * Sz_i[x][:, None] * Vp[x]
                return res
            sig_r = sig_vec(r, 2)
            M_r = 0.5 * sum(z[x]**(-r) * Sz_i[x][:, None] * VLp[x] for x in range(L))
            R_r = -0.5 * (qr - q) * sig_r
            for b in range(1, r):
                wt = 0.5 * q * (1.0 - b / r)
                sx_b = sig_vec(b, 0)
                sy_b = sig_vec(b, 1)
                sg_b = np.einsum("x,xab->ab", z**(-b), Vp)
                R_r += wt * (1j * (apply_Sq(1, -(r - b), sx_b) - apply_Sq(0, -(r - b), sy_b))
                             + 0.5 * apply_Sq(2, -(r - b), sg_b))
            nR = float(np.linalg.norm(R_r) / math.sqrt(L * ns * d))
            nM = float(np.linalg.norm(M_r) / math.sqrt(L * ns * d))
            SqB = apply_Sq(2, -r, B)
            ovR = float(abs(np.sum(SqB.conj() * R_r) / (L * ns * d)))
            ovM = float(abs(np.sum(SqB.conj() * M_r) / (L * ns * d)))
            out["hutchinson_R"][f"L={L},r={r}"] = dict(
                qr=qr, nsamp=ns, norm_R_over_sqrtL=nR, norm_R_over_sqrtLq=nR / math.sqrt(qr),
                norm_R_over_norm_M=nR / nM, ov_Sz_R_over_L=ovR, ov_Sz_R_over_Lq=ovR / qr, ov_Sz_M_over_L=ovM,
            )
            print(f"  Hutch L={L:2d}, r={r}: ||R||/sqrt(Lq_r)={nR/math.sqrt(qr):.3f}, "
                  f"||R||/||M||={nR/nM:.4f}, |<Sz,R>|/(Lq_r)={ovR/qr:.4f}")
    return out


def test8_heap_and_hydro_bounds():
    import random
    print("[Test 8] Viennot heap-of-pieces (C[S_L]), sigma_{q,k^n}=0, fixed-M moments, r>=2 bounds")
    out = {
        "heap_closed_ARB": {},
        "heap_open_ZinvLb": {},
        "heap_fuzz": {},
        "sigma_q_kn": {},
        "fixed_M_moments": {},
        "sigma_qr_eq": {},
        "S_4norm_and_hoeffding": {},
        "thm6_r2_bounds": {},
        "thm6_general_r_bounds": {},
        "r2_spectral_weights": {},
    }

    def comp(p, q):
        return tuple(p[q[i]] for i in range(len(p)))

    def swap(i, j, L):
        a = list(range(L))
        a[i], a[j] = a[j], a[i]
        return tuple(a)

    def first_repeat(w):
        seen = {}
        for t, v in enumerate(w):
            if v in seen:
                return seen[v], t
            seen[v] = t
        return None

    def reduce_fr2_ord(w):
        cur = list(w)
        edges = []
        while True:
            fr = first_repeat(cur)
            if fr is None:
                break
            s1, s2 = fr
            if s2 - s1 >= 3:
                break
            edges.append(tuple(sorted((cur[s1], cur[s1 + 1]))))
            cur = cur[:s1 + 1] + cur[s2 + 1:]
        return tuple(cur), edges

    def ins_edge(w, e_pair):
        for t, v in enumerate(w):
            if v in e_pair:
                other = e_pair[1] if v == e_pair[0] else e_pair[0]
                return w[:t + 1] + (other, v) + w[t + 1:]
        raise RuntimeError(f"edge {e_pair} not in {w}")

    # 8a. Closed-walk (M^n)_{00} = (M_sc^n)_{00} e in C[S_L] for M_{ij} = a_i b_j / (x_i - x_j) s_{ij}
    rng = np.random.default_rng(2026)
    for L, ns in [(4, [1, 2, 3, 4, 5, 6]), (5, [1, 2, 3, 4])]:
        x = rng.normal(size=L) + 1j * rng.normal(size=L)
        a = rng.normal(size=L) + 1j * rng.normal(size=L)
        b = rng.normal(size=L) + 1j * rng.normal(size=L)
        Msc = np.array([[0.0 if i == j else a[i] * b[j] / (x[i] - x[j]) for j in range(L)] for i in range(L)], complex)
        e_id = tuple(range(L))
        cur = {(0, e_id): 1.0 + 0j}
        max_ne_all = 0.0
        max_err_e_all = 0.0
        for n in range(1, max(ns) + 1):
            nxt = {}
            for (v, p), val in cur.items():
                for w in range(L):
                    if w == v:
                        continue
                    key = (w, comp(p, swap(v, w, L)))
                    nxt[key] = nxt.get(key, 0.0) + val * Msc[v, w]
            cur = nxt
            if n in ns:
                Mn = np.linalg.matrix_power(Msc, n)
                ne = max([abs(val) for (v, p), val in cur.items() if v == 0 and p != e_id], default=0.0)
                rel_e = abs(cur.get((0, e_id), 0.0) - Mn[0, 0]) / max(1.0, abs(Mn[0, 0]))
                odd_err = abs(Mn[0, 0]) / max(1.0, float(np.linalg.norm(Mn))) if n % 2 == 1 else 0.0
                max_ne_all = max(max_ne_all, ne / max(1.0, abs(Mn[0, 0])))
                max_err_e_all = max(max_err_e_all, rel_e, odd_err)
        out["heap_closed_ARB"][f"L={L},n<={max(ns)}"] = dict(max_rel_non_e=max_ne_all, max_rel_err_e=max_err_e_all)
        print(f"  Heap closed A*R*B L={L}, n<={max(ns)}: max_rel_non_e={max_ne_all:.2e}, max_rel_err_e={max_err_e_all:.2e}")

    # 8b. Open-walk <u|Z^{-1} L_b^n|u> = (sum_i z_i^{-1} (Theta^n)_{ii}) e for arbitrary z, and = 0 for roots of unity
    for mode, L_list in [("arbitrary_z", [(4, 5), (5, 5)]), ("roots_of_unity", [(3, 5), (4, 5)])]:
        for L, maxn in L_list:
            if mode == "arbitrary_z":
                z = rng.normal(size=L) + 1j * rng.normal(size=L)
            else:
                z = np.exp(2j * np.pi * np.arange(L) / L)
            th = np.array([[0.0 if i == j else z[i] / (z[i] - z[j]) for j in range(L)] for i in range(L)], complex)
            e_id = tuple(range(L))
            cur = {(i, e_id): z[i]**(-1) for i in range(L)}
            max_ne = 0.0
            max_e = 0.0
            for n in range(1, maxn + 1):
                nxt = {}
                for (v, p), val in cur.items():
                    for w in range(L):
                        if w == v:
                            continue
                        key = (w, comp(p, swap(v, w, L)))
                        nxt[key] = nxt.get(key, 0.0) + val * th[v, w]
                cur = nxt
                tot = {}
                for (v, p), val in cur.items():
                    tot[p] = tot.get(p, 0.0) + val
                thn = np.linalg.matrix_power(th, n)
                pred_e = 0.0 if mode == "roots_of_unity" else sum(z[i]**(-1) * thn[i, i] for i in range(L))
                ne = max([abs(val) for p, val in tot.items() if p != e_id], default=0.0)
                er = abs(tot.get(e_id, 0.0) - pred_e)
                max_ne = max(max_ne, float(ne))
                max_e = max(max_e, float(er))
            out["heap_open_ZinvLb"][f"{mode}_L={L},n<={maxn}"] = dict(max_non_e=max_ne, max_err_e=max_e)
            print(f"  Heap open Z^-1 Lb^n ({mode}) L={L}, n<={maxn}: max_non_e={max_ne:.2e}, max_err_e={max_e:.2e}")

    # 8c. Fuzz test 1000 random valid heaps (both closed/open cycle and simple path, L=3..8, m=1..12)
    py_rng = random.Random(2026)
    fails = 0
    for _ in range(1000):
        L = py_rng.randint(3, 8)
        mode = py_rng.choice(["path", "cyc"])
        if mode == "path":
            d_len = py_rng.randint(1, L - 1)
            wstar = tuple(py_rng.sample(range(L), d_len + 1))
            V0 = set(wstar)
            rots = [wstar[r:] + wstar[:r] for r in range(d_len + 1)]
        else:
            k = py_rng.randint(3, min(L, 5))
            pref_len = py_rng.randint(0, L - k)
            verts = py_rng.sample(range(L), pref_len + k)
            pref = tuple(verts[:pref_len + 1])
            v = pref[-1]
            u = tuple(verts[pref_len + 1:])
            tail = []
            last = v
            for _t in range(py_rng.randint(0, 4)):
                nxt_v = py_rng.choice([a for a in range(L) if a != last])
                tail.append(nxt_v)
                last = nxt_v
            wstar = pref + u + (v,) + tuple(tail)
            V0 = set(pref) | set(u)
            rots = [pref + u[r:] + u[:r] + (v,) + tuple(tail) for r in range(k - 1)]
        m = py_rng.randint(1, 12)
        V = set(V0)
        edges = []
        for _m in range(m):
            aa = py_rng.choice(list(V))
            bb = py_rng.choice([xx for xx in range(L) if xx != aa])
            edges.append(tuple(sorted((aa, bb))))
            V.add(bb)
        u1 = wstar
        for ep in edges:
            u1 = ins_edge(u1, ep)
        wr = rots[py_rng.randrange(len(rots))]
        u2 = wr
        for ep in edges:
            u2 = ins_edge(u2, ep)
        r1, pop1 = reduce_fr2_ord(u1)
        r2, pop2 = reduce_fr2_ord(u2)
        u2_check = wr
        for ep in reversed(pop1):
            u2_check = ins_edge(u2_check, ep)
        if r1 != wstar or r2 != wr or sorted(pop1) != sorted(edges) or sorted(pop2) != sorted(edges) or u2_check != u2:
            fails += 1
    out["heap_fuzz"] = dict(trials=1000, L_range="3..8", m_range="1..12", fails=fails)
    print(f"  Heap fuzz test (1000 trials, L=3..8, m=1..12): fails={fails}")

    # 8d. Operator-level checks: sigma_{q,k^n}=0, fixed-M Vandermonde moments, sigma_{q_r} eq, Hoeffding, Thm 6 bounds, r=2 weights
    sx = np.array([[0, 1], [1, 0]], complex) / 2
    sy = np.array([[0, -1j], [1j, 0]], complex) / 2
    sz = np.array([[1, 0], [0, -1]], complex) / 2
    I2 = np.eye(2, dtype=complex)

    def kron_op(op, i, L):
        res = np.array([[1.0 + 0j]])
        for k in range(L):
            res = np.kron(res, op if k == i else I2)
        return res

    for L in [3, 4, 5, 6]:
        J = 1.3
        sys = build_full_system(L, J)
        d, q, z, P, w, H = sys["d"], sys["q"], sys["z"], sys["P"], sys["w"], sys["H"]
        S = [[kron_op(o, i, L) for i in range(L)] for o in (sx, sy, sz)]
        Lb = np.zeros((L * d, L * d), complex)
        th = np.zeros((L, L), complex)
        for i in range(L):
            for j in range(L):
                if i != j:
                    th[i, j] = z[i] / (z[i] - z[j])
                    Lb[i * d:(i + 1) * d, j * d:(j + 1) * d] = th[i, j] * P[(i, j)]
        # sigma_{q, k^n} = 0 for n=0..6
        Lb_n = np.eye(L * d, dtype=complex)
        max_sig = 0.0
        for n in range(7):
            sig = sum(z[i]**(-1) * sum(Lb_n[i * d:(i + 1) * d, j * d:(j + 1) * d] for j in range(L)) for i in range(L))
            max_sig = max(max_sig, float(np.linalg.norm(sig)))
            Lb_n = Lb_n @ Lb
        out["sigma_q_kn"][f"L={L}"] = max_sig

        # fixed-M moments (1/L)<S_q^z <u|Z^{-1} S^z L_b^n|u>>_M = M(L-M)/(L(L-1)) * (Th^n)_{00}
        if L >= 4:
            Sqz = sum(z[x] * S[2][x] for x in range(L))
            Szt = sum(S[2])
            mz = np.round(np.diag(Szt).real, 6)
            Lb_n = np.eye(L * d, dtype=complex)
            max_mom_err = 0.0
            for n in range(L):
                op_n = sum(z[i]**(-1) * (S[2][i] @ sum(Lb_n[i * d:(i + 1) * d, j * d:(j + 1) * d] for j in range(L))) for i in range(L))
                prod_n = Sqz @ op_n
                thn00 = np.linalg.matrix_power(th, n)[0, 0]
                for M in range(1, L):
                    mask = np.abs(mz - (L / 2.0 - M)) < 1e-6
                    val = np.trace(prod_n[np.ix_(mask, mask)]) / (mask.sum() * L)
                    pred = (M * (L - M) / (L * (L - 1))) * thn00
                    max_mom_err = max(max_mom_err, float(abs(val - pred)))
                Lb_n = Lb_n @ Lb
            out["fixed_M_moments"][f"L={L}"] = max_mom_err

        # exact sigma_{q_r} evolution equation for r=2 (L>=4) and r=3 (L>=5)
        s_par = 0.25
        phi_L = expm(-0.5j * J * s_par * q * Lb)
        for r in ([2, 3] if L >= 5 else ([2] if L >= 4 else [])):
            qr = r * q
            sig_r = sum(z[i]**(-r) * sum(phi_L[i * d:(i + 1) * d, j * d:(j + 1) * d] for j in range(L)) for i in range(L))
            lhs = 1j * (H @ sig_r - sig_r @ H)
            phi_sh = (q * Lb - (qr - q) * np.eye(L * d)) @ phi_L
            t1 = -1j * qr * 0.5 * J * sum(z[i]**(-r) * sum(phi_sh[i * d:(i + 1) * d, j * d:(j + 1) * d] for j in range(L)) for i in range(L))
            t2 = np.zeros((d, d), complex)
            for b in range(1, r):
                wt = -1j * qr * J * q * (1.0 - b / r)
                for a_i in range(3):
                    Sqa = sum(z[x]**(-(r - b)) * S[a_i][x] for x in range(L))
                    vsa = sum(z[i]**(-b) * (S[a_i][i] @ sum(phi_L[i * d:(i + 1) * d, j * d:(j + 1) * d] for j in range(L))) for i in range(L))
                    t2 += wt * (Sqa @ vsa)
            out["sigma_qr_eq"][f"L={L},r={r}"] = float(np.linalg.norm(lhs - (t1 + t2)))

        # ||S_{-q}^x||_4^4 = L(L-1)/8 (L>=3) and ||S_{-q}^{+-}||_{4,rho_{0,ht}}^4 = L^2/(2 cosh ht)
        ht = 0.7
        Szt = sum(S[2])
        r18 = np.diag(np.exp(0.25 * ht * np.diag(Szt).real)) / ((2.0 * math.cosh(ht))**(L / 8.0))
        r14 = r18 @ r18
        Sqx = sum(z[a]**(-1) * S[0][a] for a in range(L))
        n4_x = float(np.trace((Sqx.conj().T @ Sqx) @ (Sqx.conj().T @ Sqx)).real / d)
        Sp_mq = sum(z[a]**(-1) * (S[0][a] + 1j * S[1][a]) for a in range(L))
        Sm_mq = sum(z[a]**(-1) * (S[0][a] - 1j * S[1][a]) for a in range(L))
        Xp = r18 @ Sp_mq @ r18
        Xm = r18 @ Sm_mq @ r18
        n4_p = float(np.trace((Xp.conj().T @ Xp) @ (Xp.conj().T @ Xp)).real)
        n4_m = float(np.trace((Xm.conj().T @ Xm) @ (Xm.conj().T @ Xm)).real)
        pred_pm = (L**2) / (2.0 * math.cosh(ht))
        # Hoeffding check ||S_{-q_a}^x||_p <= sqrt(p*L) for p=2,4,8
        max_hoeff_ratio = 0.0
        for p in [2, 4, 8]:
            for a_r in range(1, L):
                Sa = sum(z[j]**(-a_r) * S[0][j] for j in range(L))
                M2 = Sa.conj().T @ Sa
                Mp = M2 if p == 2 else (M2 @ M2 if p == 4 else (M2 @ M2) @ (M2 @ M2))
                np_val = float((np.trace(Mp).real / d)**(1.0 / p))
                max_hoeff_ratio = max(max_hoeff_ratio, np_val / math.sqrt(p * L))
        out["S_4norm_and_hoeffding"][f"L={L}"] = dict(
            err_S4_infT=abs(n4_x - L * (L - 1) / 8.0),
            err_Sp4_ht=abs(n4_p - pred_pm),
            err_Sm4_ht=abs(n4_m - pred_pm),
            max_hoeff_ratio_p248=max_hoeff_ratio,
        )

        # Thm 6(1) r=2 bounds (ht=0 and ht=0.7) and Thm 6(2) general r=2,3 bound
        tau = 0.6
        phi0 = expm(-0.5j * J * s_par * q * Lb)
        phi_t2 = expm(-0.5j * J * ((s_par + tau) * q * Lb - q * tau * np.eye(L * d)))
        phi_tu = expm(-0.5j * J * (s_par + tau) * q * Lb)

        def varsig(pmat, r_val):
            return sum(z[i]**(-r_val) * (S[2][i] @ sum(pmat[i * d:(i + 1) * d, j * d:(j + 1) * d] for j in range(L))) for i in range(L))

        U2 = expm(1j * H * (tau / (2.0 * q)))
        d2_sh = U2 @ varsig(phi0, 2) @ U2.conj().T - varsig(phi_t2, 2)
        d2_un = U2 @ varsig(phi0, 2) @ U2.conj().T - varsig(phi_tu, 2)
        lhs0 = float(np.linalg.norm(d2_sh) / math.sqrt(d * L))
        rhs0 = (math.pi * J * tau / (2.0 * math.sqrt(2.0 * L))) * math.sqrt(1.0 - 1.0 / L)
        lhsh = float(np.linalg.norm(r14 @ d2_sh @ r14) / math.sqrt(L))
        rhsh = (math.pi * J * tau / (2.0 * math.sqrt(L))) * (math.cosh(ht / 2.0) / math.sqrt(2.0 * math.cosh(ht)))
        T = s_par + tau
        lhs2_un = float(np.linalg.norm(d2_un) / math.sqrt(d * L))
        rhs2_un = 26.0 * math.pi * J * T * 2.0 / math.sqrt(L)
        out["thm6_r2_bounds"][f"L={L}"] = dict(
            lhs_ht0=lhs0, rhs_ht0=rhs0, ratio_ht0=lhs0 / rhs0,
            lhs_ht07=lhsh, rhs_ht07=rhsh, ratio_ht07=lhsh / rhsh,
        )
        out["thm6_general_r_bounds"][f"L={L},r=2"] = dict(lhs_unsh=lhs2_un, rhs_unsh=rhs2_un, ratio=lhs2_un / rhs2_un)
        if L >= 4:
            U3 = expm(1j * H * (tau / (3.0 * q)))
            d3_un = U3 @ varsig(phi0, 3) @ U3.conj().T - varsig(phi_tu, 3)
            lhs3_un = float(np.linalg.norm(d3_un) / math.sqrt(d * L))
            rhs3_un = 26.0 * math.pi * J * T * 3.0 / math.sqrt(L)
            out["thm6_general_r_bounds"][f"L={L},r=3"] = dict(lhs_unsh=lhs3_un, rhs_unsh=rhs3_un, ratio=lhs3_un / rhs3_un)

        # r=2 infinite-T spectral weights: 1/(4L) + (delta_{m,0} - delta_{m,L-1})/(8(L-1))
        evals_L, evecs_L = np.linalg.eigh(Lb)
        thm = np.array([(L - 1) / 2.0 - m for m in range(L)])
        Sq2 = sum((z[x]**2) * S[2][x] for x in range(L))
        max_w2_err = 0.0
        for m in range(L):
            Vm = evecs_L[:, np.abs(evals_L - thm[m]) < 1e-6]
            Pim = Vm @ Vm.conj().T
            Am2 = sum(z[i]**(-2) * (S[2][i] @ sum(Pim[i * d:(i + 1) * d, j * d:(j + 1) * d] for j in range(L))) for i in range(L))
            wm = float(np.trace(Sq2 @ Am2).real / (d * L))
            pm = 1.0 / (4.0 * L) + (1.0 / (8.0 * (L - 1)) if m == 0 else (-1.0 / (8.0 * (L - 1)) if m == L - 1 else 0.0))
            max_w2_err = max(max_w2_err, abs(wm - pm))
        out["r2_spectral_weights"][f"L={L}"] = max_w2_err

    print(f"  sigma_{{q,k^n}}=0 (L=3..6, n=0..6): max={max(out['sigma_q_kn'].values()):.2e}")
    print(f"  fixed-M Vandermonde moments (L=4..6, M=1..L-1, n=0..L-1): max={max(out['fixed_M_moments'].values()):.2e}")
    print(f"  sigma_{{q_r}} eq (L=3..6, r=2,3): max={max(out['sigma_qr_eq'].values()):.2e}")
    print(f"  ||S_-q^x||_4^4 err={max(v['err_S4_infT'] for v in out['S_4norm_and_hoeffding'].values()):.2e}, "
          f"||S_-q^+-||_{{4,ht}}^4 err={max(max(v['err_Sp4_ht'], v['err_Sm4_ht']) for v in out['S_4norm_and_hoeffding'].values()):.2e}, "
          f"max_hoeff_ratio={max(v['max_hoeff_ratio_p248'] for v in out['S_4norm_and_hoeffding'].values()):.4f}")
    print(f"  Thm 6(1) r=2 max ratio: ht=0 {max(v['ratio_ht0'] for v in out['thm6_r2_bounds'].values()):.3f}, "
          f"ht=0.7 {max(v['ratio_ht07'] for v in out['thm6_r2_bounds'].values()):.3f}")
    print(f"  r=2 spectral weights max err (L=3..6): {max(out['r2_spectral_weights'].values()):.2e}")
    return out


def main():
    t0 = time.time()
    results = {
        "metadata": {
            "problem": "PC-002166",
            "script": "submission/PC-002166/verify_bethe_lax.py",
            "conventions": "H = J (pi/L)^2 sum_{x<y} S_x.S_y / sin^2[pi(x-y)/L], hbar=1, lattice spacing=1, S_x=sigma_x/2",
        },
        "test1_lax_pair": test1_lax_pair(),
        "test2_raw_spectrum": test2_raw_spectrum(),
        "test3_GT_and_TBA": test3_GT_and_TBA(),
        "test4_Zr_and_rank4": test4_Zr_and_rank4(),
        "test5_r1_exact_and_eq81": test5_r1_exact_and_eq81(),
        "test6_Hq_Q3_and_controls": test6_Hq_Q3_and_controls(),
        "test7_r_ge_2_scaling": test7_r_ge_2_scaling(),
        "test8_heap_and_hydro_bounds": test8_heap_and_hydro_bounds(),
    }
    results["metadata"]["elapsed_seconds"] = round(time.time() - t0, 2)
    out_path = Path(__file__).with_name("verification_data.json")
    out_path.write_text(json.dumps(results, indent=2) + "\n")
    print(f"\nWrote {out_path} in {results['metadata']['elapsed_seconds']:.2f}s")


if __name__ == "__main__":
    main()

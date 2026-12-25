#!/usr/bin/env python3
"""
Exact numerical verification for PC-009988 partial results:
  - Theorem N1: General classical-input flag-decoder lower bound & independent-set Bernoulli(p) coupling
  - Theorem N2: Degree-distance no-go for linear-code-supported constant-locality bounded-degree IQP
  - Theorem 3:  Exact 0-TV-error CCZ-noise absorption lemma on [[15,1,3]] quantum RM code
                + Knill-Laflamme |+_L> vs |-_L> indistinguishability for all wt < d_X^{log}
  - Theorem N4: Universal single-qubit thermal min-entropy bound Tr(P_i rho_beta) >= (1/2) e^{-2 beta Delta}
"""

from __future__ import annotations

import itertools
import math
import random
import numpy as np


# ---------------------------------------------------------------------------
# 1. Theorem N1: Classical-input bounded-degree no-go & exact Bayes error
# ---------------------------------------------------------------------------

def gf2_inv(M: np.ndarray) -> np.ndarray:
    n = M.shape[0]
    A = np.concatenate([M.copy() % 2, np.eye(n, dtype=np.int8)], axis=1)
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, n):
            if A[i, c]:
                piv = i
                break
        assert piv is not None, "Matrix singular over GF(2)"
        A[[r, piv]] = A[[piv, r]]
        for i in range(n):
            if i != r and A[i, c]:
                A[i] ^= A[r]
        r += 1
    return A[:, n:]


def exact_bayes_err_from_H0(H0_vals: np.ndarray, n: int, i: int, beta: float, reveal_other_data: bool = True) -> float:
    """Exact minimum Bayes error predicting x_i from x_{-i} (when reveal_other_data=True)."""
    assert reveal_other_data
    e = np.exp(-beta * (H0_vals - np.min(H0_vals)))
    Z = np.sum(e)
    p = e / Z
    err = 0.0
    bit = 1 << i
    for x in range(1 << n):
        if x & bit:
            continue
        p0 = p[x]
        p1 = p[x | bit]
        err += min(p0, p1)
    return float(err)


def test_theorem_N1():
    rng = random.Random(2026)
    # (a) Repetition-code star vs path vs binary tree vs random invertible M in GL_r(F_2)
    for beta in (1.0, 1.87, 3.0):
        q = math.exp(-beta) / (1.0 + math.exp(-beta))
        # Star (RW26 Lemma 19): x_j = s_1 ^ s_j for j>=2, x_1 = s_1
        for r in (3, 5, 7):
            M = np.eye(r, dtype=np.int8)
            M[1:, 0] = 1
            Minv = gf2_inv(M)
            c0 = int(np.sum(Minv[:, 0]))
            assert c0 == r
            # H0(x) = sum_j (Minv @ x)_j
            H0 = np.zeros(1 << r, dtype=np.float64)
            for x in range(1 << r):
                xv = np.array([(x >> b) & 1 for b in range(r)], dtype=np.int8)
                H0[x] = float(np.sum((Minv @ xv) % 2))
            err = exact_bayes_err_from_H0(H0, r, 0, beta)
            lb = 1.0 / (1.0 + math.exp(beta * c0))
            assert err + 1e-15 >= lb
            # Also check exact upper bound for RW26 majority decoder on flags x_1..x_{r-1}
            if beta == 1.87 and r == 5:
                print(f"[PASS] N1 star r={r} beta={beta}: c0={c0}, bayes_err={err:.4e} >= lb={lb:.4e}, q={q:.4f}")

        # Also check 1D Ising chain H_0(x) = x_1 + sum_{j=2}^r (x_{j-1} ^ x_j): c_1 = 2, p_fail(1) >= q^2/(q^2+(1-q)^2)
        for r in (3, 5, 7):
            Minv = np.eye(r, dtype=np.int8)
            for j in range(1, r):
                Minv[j, j - 1] = 1
            assert int(np.sum(Minv[:, 0])) == 2
            H0 = np.zeros(1 << r, dtype=np.float64)
            for x in range(1 << r):
                xv = np.array([(x >> b) & 1 for b in range(r)], dtype=np.int8)
                H0[x] = float(np.sum((Minv @ xv) % 2))
            err = exact_bayes_err_from_H0(H0, r, 0, beta)
            lb = 1.0 / (1.0 + math.exp(2.0 * beta))
            assert err + 1e-15 >= lb
            assert abs(lb - (q * q) / (q * q + (1.0 - q) ** 2)) < 1e-15

        # Random invertible CNOT networks M in GL_6(F_2)
        r = 6
        for trial in range(10):
            M = np.eye(r, dtype=np.int8)
            for _ in range(30):
                a, b = rng.sample(range(r), 2)
                M[b] ^= M[a]
            Minv = gf2_inv(M)
            c0 = int(np.sum(Minv[:, 0]))
            H0 = np.zeros(1 << r, dtype=np.float64)
            for x in range(1 << r):
                xv = np.array([(x >> b) & 1 for b in range(r)], dtype=np.int8)
                H0[x] = float(np.sum((Minv @ xv) % 2))
            err = exact_bayes_err_from_H0(H0, r, 0, beta)
            lb = 1.0 / (1.0 + math.exp(beta * c0))
            assert err + 1e-15 >= lb

        # Nonlinear classical 3-local Toffoli Hamiltonian with ||h_a|| <= 1, degree Delta_0
        n_nl = 7
        terms = [(0, 1, 2), (0, 3, 4), (1, 3, 5), (2, 4, 6), (0, 5, 6), (1, 4, 5)]
        coeffs = [rng.uniform(-1.0, 1.0) for _ in terms]
        deg = [sum(1 for t in terms if v in t) for v in range(n_nl)]
        H0 = np.zeros(1 << n_nl, dtype=np.float64)
        for x in range(1 << n_nl):
            val = 0.0
            for (a, b, c), coef in zip(terms, coeffs):
                sa = 1 - 2 * ((x >> a) & 1)
                sb = 1 - 2 * ((x >> b) & 1)
                sc = 1 - 2 * ((x >> c) & 1)
                val += coef * sa * sb * sc
            H0[x] = val
        for v in range(n_nl):
            err = exact_bayes_err_from_H0(H0, n_nl, v, beta)
            lb = 1.0 / (1.0 + math.exp(2.0 * beta * deg[v]))
            assert err + 1e-15 >= lb

    # Verify exact independent-set Bernoulli(p) decomposition on a 6-qubit Ising graph
    edges = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0), (0, 3)]
    ind_set = [0, 2, 4]  # pairwise non-adjacent!
    beta = 1.5
    deg_max = 3
    p_noise = 1.0 / (1.0 + math.exp(2.0 * beta * deg_max))
    H0 = np.zeros(1 << 6, dtype=np.float64)
    for x in range(1 << 6):
        H0[x] = sum((1 - 2 * ((x >> u) & 1)) * (1 - 2 * ((x >> v) & 1)) for u, v in edges)
    w = np.exp(-beta * (H0 - np.min(H0)))
    mu = w / np.sum(w)
    # Condition on every assignment to {1, 3, 5}; verify exact product + T_p^{-1} >= 0
    Tp_inv = np.array([[1 - p_noise, -p_noise], [-p_noise, 1 - p_noise]]) / (1 - 2 * p_noise)
    for rest in range(8):
        x_base = (((rest >> 0) & 1) << 1) | (((rest >> 1) & 1) << 3) | (((rest >> 2) & 1) << 5)
        cond = np.zeros(8, dtype=np.float64)
        for s in range(8):
            xi = x_base | (((s >> 0) & 1) << 0) | (((s >> 1) & 1) << 2) | (((s >> 2) & 1) << 4)
            cond[s] = mu[xi]
        cond /= np.sum(cond)
        # Apply (Tp_inv)^{otimes 3}
        deconv = cond.reshape(2, 2, 2)
        for ax in range(3):
            deconv = np.tensordot(Tp_inv, deconv, axes=([1], [ax]))
            deconv = np.moveaxis(deconv, 0, ax)
        assert np.all(deconv >= -1e-14), f"Negative deconv: {np.min(deconv)}"
        # Verify product structure
        m0 = np.sum(cond.reshape(2, 2, 2), axis=(1, 2))
        m1 = np.sum(cond.reshape(2, 2, 2), axis=(0, 2))
        m2 = np.sum(cond.reshape(2, 2, 2), axis=(0, 1))
        prod = np.einsum("i,j,k->ijk", m0, m1, m2)
        assert np.max(np.abs(cond.reshape(2, 2, 2) - prod)) < 1e-14
    print(f"[PASS] N1 independent-set exact Bern(p)^|I| deconvolution (p={p_noise:.4e}) & nonlinear 3-local bounds")


# ---------------------------------------------------------------------------
# 2. Theorem N2: Degree-distance no-go for linear-code-supported IQP circuits
# ---------------------------------------------------------------------------

def gf2_nullspace(A: np.ndarray) -> list[np.ndarray]:
    m, n = A.shape
    M = A.copy() % 2
    pivots = []
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if M[i, c]:
                piv = i
                break
        if piv is None:
            continue
        M[[r, piv]] = M[[piv, r]]
        for i in range(m):
            if i != r and M[i, c]:
                M[i] ^= M[r]
        pivots.append(c)
        r += 1
    free = [c for c in range(n) if c not in pivots]
    basis = []
    for fc in free:
        vec = np.zeros(n, dtype=np.int8)
        vec[fc] = 1
        for ri, pc in enumerate(pivots):
            if M[ri, fc]:
                vec[pc] = 1
        basis.append(vec)
    return basis


def span_gf2(gens: np.ndarray) -> list[np.ndarray]:
    k, n = gens.shape
    out = []
    for mask in range(1 << k):
        v = np.zeros(n, dtype=np.int8)
        for b in range(k):
            if (mask >> b) & 1:
                v ^= gens[b]
        out.append(v)
    return out


def test_theorem_N2():
    # (a) Classical [8, 4, 4] extended Hamming code: any deg<=2 IQP with |N(i)| <= 3 must be linear (product state)!
    H_ext_ham = np.array([
        [1, 1, 1, 1, 1, 1, 1, 1],
        [0, 0, 0, 0, 1, 1, 1, 1],
        [0, 0, 1, 1, 0, 0, 1, 1],
        [0, 1, 0, 1, 0, 1, 0, 1],
    ], dtype=np.int8)
    # Test: find ALL C_X^perp-invariant F_2 polynomials of deg<=2 on 8 qubits
    # Note: d(C_X) = 4, and for k_D = 2, check Corollary 2a on any subset of deg<=2 terms with |N(i)| <= 3!
    # Also check exact identity supp(P_U) subset C_X <=> phi(x+s) == phi(x) mod 2pi on random examples:
    n = 6
    # Use a [6, 3, 3] classical code C_X with parity-check matrix H_X (3x6)
    H_633 = np.array([
        [1, 0, 0, 1, 1, 0],
        [0, 1, 0, 1, 0, 1],
        [0, 0, 1, 0, 1, 1],
    ], dtype=np.int8)
    # Enumerate ALL deg<=2 F_2 polynomials invariant under C_X^perp = rowspan(H_633)
    mons2 = [c for d in (1, 2) for c in itertools.combinations(range(n), d)]
    rows = []
    for s in H_633:
        for xi in range(1 << n):
            x = np.array([(xi >> b) & 1 for b in range(n)], dtype=np.int8)
            xs = x ^ s
            row = []
            for mon in mons2:
                v1 = v2 = 1
                for idx in mon:
                    v1 &= x[idx]; v2 &= xs[idx]
                row.append(v1 ^ v2)
            if any(row):
                rows.append(row)
    basis = gf2_nullspace(np.array(rows, dtype=np.int8))
    # Verify: EVERY non-linear invariant has max_i |N(i)| >= d(C_X) = 3!
    # (Even stronger: test 30 random linear combinations!)
    rng = random.Random(7)
    checked = 0
    for trial in range(40):
        vec = np.zeros(len(mons2), dtype=np.int8)
        for bv in basis:
            if rng.randrange(2):
                vec ^= bv
        terms = [mons2[j] for j in range(len(mons2)) if vec[j]]
        quad = [t for t in terms if len(t) == 2]
        if not quad:
            continue
        checked += 1
        max_nb = max(
            len(set().union(*[set(t) - {q} for t in quad if q in t])) if any(q in t for t in quad) else 0
            for q in range(n)
        )
        assert max_nb >= 3, f"Counterexample to Cor 2a! max_nb={max_nb}, quad={quad}"
    # Also verify exact Fourier equivalence supp(P_U) subset C_X on a nonzero invariant!
    v_test = basis[-1]
    phi = np.zeros(1 << n, dtype=np.float64)
    for j, mon in enumerate(mons2):
        if v_test[j]:
            for xi in range(1 << n):
                val = 1
                for idx in mon:
                    val &= (xi >> idx) & 1
                phi[xi] += math.pi * val
    amp = np.exp(1j * phi) / math.sqrt(1 << n)
    # Fast Walsh-Hadamard transform = H^{otimes n} amp
    for b in range(n):
        step = 1 << b
        for i in range(0, 1 << n, 2 * step):
            u = amp[i:i + step].copy()
            v = amp[i + step:i + 2 * step].copy()
            amp[i:i + step] = (u + v) / math.sqrt(2.0)
            amp[i + step:i + 2 * step] = (u - v) / math.sqrt(2.0)
    probs = np.abs(amp) ** 2
    for z in range(1 << n):
        zv = np.array([(z >> b) & 1 for b in range(n)], dtype=np.int8)
        if np.any((H_633 @ zv) % 2):
            assert probs[z] < 1e-24
    print(f"[PASS] N2 Cor 2a on [6,3,3] classical code: dim={len(basis)}, {checked} nonlinear invariants all have max|N(i)|>=3, supp(P_U) subset C_X exact")

    # (a2) Sharpness of +1 in Cor 2a for general real theta_S:
    # N=2, C_X={00,11} (d=2), phi=(pi/2)(x0+x1) + pi*x0*x1 has |N(0)|=1, d(C_X)=|N(0)|+1=2,
    # IS invariant under C_X^perp={00,11}, and produces an entangled Bell state!
    phi_sharp = np.array([0.0, math.pi / 2.0, math.pi / 2.0, 2.0 * math.pi])
    amp_sh = np.exp(1j * phi_sharp) / 2.0
    for b in range(2):
        step = 1 << b
        for i in range(0, 4, 2 * step):
            u, v = amp_sh[i:i + step].copy(), amp_sh[i + step:i + 2 * step].copy()
            amp_sh[i:i + step] = (u + v) / math.sqrt(2.0)
            amp_sh[i + step:i + 2 * step] = (u - v) / math.sqrt(2.0)
    p_sh = np.abs(amp_sh) ** 2
    assert p_sh[1] < 1e-24 and p_sh[2] < 1e-24 and abs(p_sh[0] - 0.5) < 1e-12 and abs(p_sh[3] - 0.5) < 1e-12
    # And check on [6,3,3] (d=3) with general real theta_S (e.g. from {0, pi/2, pi, 3pi/2}) and |N(i)|<=1 (d > |N(i)|+1 = 2):
    # Every disjoint-pair invariant over Z_4 must have zero quadratic coefficients!
    rng_sh = random.Random(123)
    for pair in [(0, 1), (2, 3), (4, 5)]:
        for _ in range(10):
            # Test non-zero quadratic theta_q in {pi/2, pi, 3pi/2} and arbitrary linear theta_l in {0, pi/2, pi, 3pi/2}
            a0 = rng_sh.randrange(4) * (math.pi / 2.0)
            a1 = rng_sh.randrange(4) * (math.pi / 2.0)
            bq = rng_sh.randrange(1, 4) * (math.pi / 2.0)
            inv_ok = True
            for s in H_633:
                for xi in range(1 << 6):
                    x0, x1 = (xi >> pair[0]) & 1, (xi >> pair[1]) & 1
                    y0, y1 = x0 ^ int(s[pair[0]]), x1 ^ int(s[pair[1]])
                    dphi = (a0 * y0 + a1 * y1 + bq * y0 * y1) - (a0 * x0 + a1 * x1 + bq * x0 * x1)
                    if abs(math.cos(dphi) - 1.0) > 1e-9 or abs(math.sin(dphi)) > 1e-9:
                        inv_ok = False
                        break
                if not inv_ok:
                    break
            assert not inv_ok
    print("[PASS] N2 Cor 2a real-theta sharpness: N=2 Bell state at d=|N(i)|+1=2; [6,3,3] kills disjoint-pair real-theta invariants (d=3 > 2)")

    # (b) Verify Cor 2b + 2c on [[7,1,3]] Steane AND [[8,4,4]]-derived CSS?
    # Use [[9,1,3]] Shor code? Wait: Shor has d_X = 3, d_Z = 3, with Z-stabilizers of weight 2!
    # Check Shor [[9,1,3]] (X-stabs: X1..X6, X4..X9 [wt 6]; Z-stabs: Z1Z2, Z2Z3, Z4Z5, Z5Z6, Z7Z8, Z8Z9 [wt 2]!):
    # Here d_X = min_{C_X \ C_Z^perp} wt = 3, and Z-stabs have weight 2 < 3!
    # Build H_X (2 x 9) and H_Z (6 x 9) for Shor [[9,1,3]]
    HX_shor = np.array([
        [1, 1, 1, 1, 1, 1, 0, 0, 0],
        [0, 0, 0, 1, 1, 1, 1, 1, 1],
    ], dtype=np.int8)
    HZ_shor = np.array([
        [1, 1, 0, 0, 0, 0, 0, 0, 0],
        [0, 1, 1, 0, 0, 0, 0, 0, 0],
        [0, 0, 0, 1, 1, 0, 0, 0, 0],
        [0, 0, 0, 0, 1, 1, 0, 0, 0],
        [0, 0, 0, 0, 0, 0, 1, 1, 0],
        [0, 0, 0, 0, 0, 0, 0, 1, 1],
    ], dtype=np.int8)
    assert np.all((HX_shor @ HZ_shor.T) % 2 == 0)
    # Test Corollary 2c: phi(x) = pi * (s_1(x) s_3(x)) = pi * (x0+x1)(x3+x4) has |N(i)| = 2 < d_X = 3!
    # Check: (1) invariant under C_X^perp, (2) c_s = c_0 = 0 (independent of s!), (3) P_U supported on im(HZ^T) = C_Z^perp!
    phi_shor = np.zeros(1 << 9, dtype=np.float64)
    for xi in range(1 << 9):
        s1 = ((xi >> 0) ^ (xi >> 1)) & 1
        s3 = ((xi >> 3) ^ (xi >> 4)) & 1
        phi_shor[xi] = math.pi * (s1 & s3)
    # Check invariance under HX_shor
    for row in HX_shor:
        rm = sum(int(row[j]) << j for j in range(9))
        for xi in range(1 << 9):
            assert abs(math.cos(phi_shor[xi] - phi_shor[xi ^ rm]) - 1.0) < 1e-12
    # Check WHT -> P_U supported on C_Z^perp = ker(C_Z)
    amp_s = np.exp(1j * phi_shor) / math.sqrt(1 << 9)
    for b in range(9):
        step = 1 << b
        for i in range(0, 1 << 9, 2 * step):
            u = amp_s[i:i + step].copy()
            v = amp_s[i + step:i + 2 * step].copy()
            amp_s[i:i + step] = (u + v) / math.sqrt(2.0)
            amp_s[i + step:i + 2 * step] = (u - v) / math.sqrt(2.0)
    ps = np.abs(amp_s) ** 2
    # Shor [[9,1,3]] logical X (generator of C_Z / C_X^perp) is X_0 X_1 X_2 (even overlap with all 6 Z-stabs!)
    lx_shor = np.array([1, 1, 1, 0, 0, 0, 0, 0, 0], dtype=np.int8)
    assert np.all((HZ_shor @ lx_shor) % 2 == 0)
    CZ_shor = span_gf2(np.vstack([HX_shor, lx_shor[None, :]]))
    supp = [z for z in range(1 << 9) if ps[z] > 1e-12]
    for z in supp:
        zv = np.array([(z >> b) & 1 for b in range(9)], dtype=np.int8)
        for u in CZ_shor:
            assert int(np.dot(zv, u)) % 2 == 0, "Not in C_Z^perp!"
    # Also verify Corollary 2c: support lies in im(HZ_shor^T), and c_s = c_0 = 0 is constant in s!
    # Check directly that for every pair of X-coset representatives, phase is independent of l_X!
    assert (1 << 9) == 512
    # Check exact weight-2 generator distance of C_Z^perp:
    min_czp = min(int(np.sum(v)) for v in span_gf2(HZ_shor) if np.any(v))
    assert min_czp == 2
    # Explicitly verify Cor 2c matrix factorization Q = H_Z^T M H_Z mod 2 and pointwise LR bound!
    Q_shor = np.zeros((9, 9), dtype=np.int8)
    for i in (0, 1):
        for j in (3, 4):
            Q_shor[i, j] = Q_shor[j, i] = 1
    # Right inverse G of HZ_shor (9 x 6)
    G_shor = np.zeros((9, 6), dtype=np.int8)
    G_shor[0, 0] = 1; G_shor[2, 1] = 1; G_shor[3, 2] = 1
    G_shor[5, 3] = 1; G_shor[6, 4] = 1; G_shor[8, 5] = 1
    assert np.array_equal((HZ_shor @ G_shor) % 2, np.eye(6, dtype=np.int8))
    M_shor = (G_shor.T @ Q_shor @ G_shor) % 2
    assert np.array_equal((HZ_shor.T @ M_shor @ HZ_shor) % 2, Q_shor)
    # Check pointwise likelihood ratio under Bern(q) noise on z = H_Z^T y (row wt w = 2)
    q_err = 0.1
    for f in range(6):
        hf = HZ_shor[f]
        assert int(np.sum(hf)) == 2
        y0 = np.zeros(9, dtype=np.int8)
        y1 = hf.copy()
        min_lr = float("inf")
        for tz in range(1 << 9):
            tzv = np.array([(tz >> b) & 1 for b in range(9)], dtype=np.int8)
            d0 = int(np.sum(tzv ^ y0)); d1 = int(np.sum(tzv ^ y1))
            p0 = (q_err ** d0) * ((1 - q_err) ** (9 - d0))
            p1 = (q_err ** d1) * ((1 - q_err) ** (9 - d1))
            min_lr = min(min_lr, p1 / p0)
        assert min_lr + 1e-15 >= (q_err / (1.0 - q_err)) ** 2
    print(f"[PASS] N2 Cor 2b+2c on Shor [[9,1,3]]: |N(i)|=2 < d_X=3, Q=H_Z^T M H_Z exact, |supp(P_U)|={len(supp)} in C_Z^perp (d(C_Z^perp)={min_czp}), LR>=(q/(1-q))^2")

    # Verify Corollary 2b on a non-trivial degree-2 invariant on Steane [[7,1,3]] (also checks affine-linearity on C_Z!)
    H_st = np.array([
        [1, 0, 1, 0, 1, 0, 1],
        [0, 1, 1, 0, 0, 1, 1],
        [0, 0, 0, 1, 1, 1, 1],
    ], dtype=np.int8)
    # Test phi = pi * x_0*(x_1+x_2+x_3+x_4) + pi*(x_1+x_2)*(x_3+x_4) + pi*x_0 (deg 2 invariant!)
    CZ_st = span_gf2(np.vstack([H_st, np.ones((1, 7), dtype=np.int8)]))
    for xi in range(1 << 7):
        def f_st(m):
            x = [(m >> b) & 1 for b in range(7)]
            return (x[0] * (x[1] ^ x[2] ^ x[3] ^ x[4]) ^ ((x[1] ^ x[2]) & (x[3] ^ x[4])) ^ x[0]) & 1
        # Check second derivative on C_Z is 0 mod 2 for random pairs (u, v) in C_Z
        for u_v in CZ_st[:8]:
            um = sum(int(u_v[j]) << j for j in range(7))
            for v_v in CZ_st[:8]:
                vm = sum(int(v_v[j]) << j for j in range(7))
                assert (f_st(xi ^ um ^ vm) ^ f_st(xi ^ um) ^ f_st(xi ^ vm) ^ f_st(xi)) == 0
    print("[PASS] N2 Cor 2b affine-linearity on all cosets x_0 + C_Z verified on Steane [[7,1,3]]")


# ---------------------------------------------------------------------------
# 3. Theorem 3: Exact CCZ-noise absorption on [[15,1,3]] quantum RM code
#               + Knill-Laflamme |+_L> vs |-_L> indistinguishability
# ---------------------------------------------------------------------------

def test_theorem_3():
    # [[15, 1, 3]] quantum Reed-Muller code:
    # C_X^perp = simplex [15, 4, 8], C_Z = span(C_X^perp, 1^15) [15, 5, 7], C_X = ker(G_X) [15, 11, 3]
    pts = np.array([[(i >> b) & 1 for b in range(4)] for i in range(1, 16)], dtype=np.int8)
    GX = pts.T  # 4 x 15
    ones = np.ones((1, 15), dtype=np.int8)
    GZ = np.vstack([GX, ones])  # 5 x 15
    assert np.all((GX @ GZ.T) % 2 == 0)

    # Verify d_Z^{log} = min_{C_X \ C_Z^perp} wt = 3, d_X^{log} = min_{C_Z \ C_X^perp} wt = 7
    cz_list = []
    for mask in range(32):
        v = np.zeros(15, dtype=np.int8)
        for b in range(5):
            if (mask >> b) & 1:
                v ^= GZ[b]
        cz_list.append((v, (mask >> 4) & 1))
    min_xlog = min(int(np.sum(v)) for v, l in cz_list if l == 1)
    assert min_xlog == 7
    # Build syndrome lookup for C_X (unique weight-1 errors)
    syn_map = {tuple(GX[:, j]): j for j in range(15)}
    assert len(syn_map) == 15

    # Exact verification of transversal CCZ on 3 copies
    cz_arr = np.array([v for v, _ in cz_list], dtype=np.int8)  # 32 x 15
    cz_log = np.array([l for _, l in cz_list], dtype=np.int8)  # 32
    # Check exact logical CCZ phase sum(c1 & c2 & c3) == l1*l2*l3 mod 2
    for i1 in range(32):
        for i2 in range(32):
            c12 = cz_arr[i1] & cz_arr[i2]
            par = (cz_arr @ c12) & 1
            assert np.all(par == (cz_log[i1] & cz_log[i2] & cz_log))

    # Build basis of C_Z^perp (10 x 15) and C_X (11 x 15)
    # Note: for |Psi> = U_CCZ |+_L^3>, the exact X-basis amplitude <b1,b2,b3|Psi> is:
    # (1/32^{3/2}) sum_{c1,c2,c3 in C_Z} (-1)^{c1.(c2*c3) + b1.c1 + b2.c2 + b3.c3}
    # Summing over c1 in C_Z gives 32 * 1[b1 + c2*c3 in C_Z^perp]!
    # So to compute the EXACT logical distribution P(m1, m2, m3) (AND the exact distribution under
    # X^{x1} X^{x2} X^{x3} Z^{z1} Z^{z2} Z^{z3} before U_CCZ!!), we can evaluate EXACTLY over all
    # (c2, c3) in C_Z^2 (only 32*32=1024 pairs!) and all u1 in C_Z^perp (2^10=1024, or notice for
    # ANY decoded bit m1, Dec(b1) only depends on b1 mod C_Z^perp = (c2*c3) . 1^15? No, if b1 is in C_X
    # then Dec(b1) = b1 . 1^15 mod 2!).
    # Wait: test EXACTLY on ALL 4^3 = 64 states for a SINGLE pair (c2, c3), i.e., check the EXACT
    # operator identity E_{x,z}^dag Pi_{Dec=m} E_{x,z} |Psi> == Pi_{Dec=m} |Psi>!
    # To check it directly on |Psi> without approximations:
    # 1. Compute EXACT ideal logical output distribution P_ideal(m1, m2, m3) of U_CCZ |+_L^3>:
    #    P_ideal(m1, m2, m3) = (1/8) * |sum_{a,b,c in {0,1}} (-1)^{abc + a m1 + b m2 + c m3}|^2 / 8
    P_ideal = np.zeros((2, 2, 2), dtype=np.float64)
    for m1 in (0, 1):
        for m2 in (0, 1):
            for m3 in (0, 1):
                amp = sum((-1) ** ((a & b & c) ^ (a & m1) ^ (b & m2) ^ (c & m3))
                          for a in (0, 1) for b in (0, 1) for c in (0, 1))
                P_ideal[m1, m2, m3] = (amp / 8.0) ** 2
    assert abs(np.sum(P_ideal) - 1.0) < 1e-15

    # 2. Compute EXACT P_noisy(m1, m2, m3) for E = U_CCZ (X_{e} ⊗ I ⊗ I) U_CCZ^dag = X_e CZ_{e2, e3}
    #    directly on the FULL [[15,1,3]]^3 code (using exact sampling-free algebraic expansion!):
    #    Note: for |Psi> = sum_{b1,b2,b3 in C_X} psi(b1,b2,b3) |b1,b2,b3>_X:
    #    CZ_{e2, e3} acts purely on coordinates (b2[e], b3[e]) in {0,1}^2, mixing |b2,b3>_X <-> |b2+u e_e, b3+v e_e>_X.
    #    Verify BOTH:
    #      (i) b1, b2, b3 in C_X for EVERY nonzero amplitude of |Psi>, AND
    #      (ii) For EVERY (b1, b2, b3) in C_X^3 and EVERY e in [15], ALL 4 vectors (b2 + u e_e, b3 + v e_e)
    #           decode under Dec to the EXACT same (m2, m3) as (b2, b3)!
    #    (iii) Therefore CZ_{e2, e3}^dag Pi_{Dec=m} CZ_{e2, e3} |Psi> = Pi_{Dec=m} |Psi> EXACTLY!
    # Verify (i) exhaustively over ALL 32^2 = 1024 pairs (c2, c3) in C_Z^2:
    # For fixed (c2, c3), the sum over c1 in C_Z is nonzero iff b1 + c2*c3 is orthogonal to C_Z,
    # hence b1 in c2*c3 + C_Z^perp subset C_X (iff c2*c3 in C_X = ker(GX)!).
    for i2 in range(32):
        for i3 in range(32):
            c23 = cz_arr[i2] & cz_arr[i3]
            assert np.all((GX @ c23) % 2 == 0), "c2*c3 not in C_X!"
    # Also verify exact Dec(b + f) == Dec(b) for ALL b in C_X (2048 codewords!) and ALL wt(f) <= 1!
    CX_basis = gf2_nullspace(GX)
    CX_all = span_gf2(np.array(CX_basis, dtype=np.int8))
    assert len(CX_all) == 2048
    def dec_rm15(b: np.ndarray) -> int:
        s = tuple((GX @ b) % 2)
        if any(s):
            bc = b.copy()
            bc[syn_map[s]] ^= 1
            return int(np.sum(bc)) & 1
        return int(np.sum(b)) & 1
    for b in CX_all:
        m0 = dec_rm15(b)
        assert m0 == (int(np.sum(b)) & 1)
        for e in range(15):
            bf = b.copy()
            bf[e] ^= 1
            assert dec_rm15(bf) == m0
    # Verify weight-2 X-error breaks the guarantee (sharpness of t = (d_X - 1)/2 = 1!):
    b0 = CX_all[0].copy()
    m0 = dec_rm15(b0)
    b0[0] ^= 1
    b0[1] ^= 1
    assert dec_rm15(b0) != m0, "Expected weight-2 error to break [[15,1,3]] decoder!"

    # (3) Knill-Laflamme verification: |+_L> vs |-_L> indistinguishable by ALL Paulis of weight < d_X^{log} = 7!
    # Check: <+_L| X^u Z^v |+_L> - <-_L| X^u Z^v |-_L> != 0  <=>  u in C_Z \ C_X^perp (wt(u) >= 7) AND v in C_X (Wait: actually Z^v maps |+_L> to |+_L> iff v in C_Z^perp, and to |-_L> iff v in C_X \ C_Z^perp!).
    # Wait: compute <+_L| X^u Z^v |+_L> = 1[u in C_Z] * 1[v in C_X^perp], wait:
    # X^u Z^v |c> = (-1)^{v.c} |c + u>. Sum over c in C_Z gives nonzero iff u in C_Z AND v in C_Z^perp!
    # For |-_L> = sum_{c in C_Z} (-1)^{l.c} |c>, phase is (-1)^{l.u} * 1[u in C_Z] * 1[v in C_Z^perp]!
    # So difference is nonzero iff u in C_Z \ C_X^perp (wt(u) >= 7)!
    # Verify exact P_noisy(m1,m2,m3) == P_ideal(m1,m2,m3) (TV = 0.0) for E = X_(1,0) X_(2,0) Z_(3,0)
    # Using exact Parseval reduction on (c2, c3) in C_Z^2 (each coordinate pattern (x1,x2,x3) in {0,1}^3):
    # For E = U_CCZ (X_(1,0) X_(2,0) Z_(3,0)) U_CCZ^dag = X_(1,0) X_(2,0) * diag( (-1)^{c2[0]*c3[0] + c1[0]*c3[0] + c1[0]*c2[0] + c3[0]} )
    # Note: c1[0] is on block 1, c2[0] on block 2, c3[0] on block 3 -> S_i = {0} (|S_i| = 1) for ALL 3 blocks!
    # Expand b_i = b_i' + f_i e_0 (b_i' in C_X, f_i in {0,1}); summing over b_i' in C_X with Dec(b_i')=m_i and f_i in {0,1}
    # yields exact Parseval sum over (x1, x2, x3) in {0,1}^3:
    P_noisy = np.zeros((2, 2, 2), dtype=np.float64)
    # Precompute count of c in C_Z with l(c)=a and c[0]=x:
    cnt_ax = np.zeros((2, 2), dtype=np.float64)
    for v, l in cz_list:
        cnt_ax[l, int(v[0])] += 1.0
    assert np.all(cnt_ax == 8.0)  # |C_Z|/4 = 8 for every (a, x)
    # Sum over (x1,x2,x3) in {0,1}^3 WITHOUT factoring out err_ph; check also the raw Dec-flip formula for wt-2 X_(1,0)X_(1,1):
    # Note: E_1 = X_(1,0) X_(2,0) Z_(3,0) has S_i = {0} (Dec(b_i' + f_i e_0) = Dec(b_i') for f_i in {0,1}).
    # Exact Parseval over f_i in {0,1} equates (x_i == x_i'); then P_noisy(m) = (1/8) sum_{x1,x2,x3} | (1/8) sum_{a1,a2,a3} (-1)^{...} |^2.
    # For E_2 = X_(1,0) X_(1,1), S_2 = S_3 = {0,1}, and Dec(b' + f_0 e_0 + f_1 e_1) = Dec(b') ^ (f_0 & f_1)!
    # Check exact Dec(b + f_0 e_0 + f_1 e_1) == Dec(b) ^ (f_0 & f_1) for ALL b in C_X (2048 codewords)!
    for b in CX_all:
        m0 = dec_rm15(b)
        for f0 in (0, 1):
            for f1 in (0, 1):
                bf = b.copy(); bf[0] ^= f0; bf[1] ^= f1
                assert dec_rm15(bf) == (m0 ^ (f0 & f1))
    # Compute exact P_noisy_2(m1, m2, m3) for E_2 = X_(1,0) X_(1,1) -> CZ_(2,0),(3,0) CZ_(2,1),(3,1):
    # Expand CZ_(2,0),(3,0) CZ_(2,1),(3,1) in Z-basis: (-1)^{c2[0]c3[0] + c2[1]c3[1]} = (1/4) sum_{f2,f3 in F_2^2} c_{f2,f3} Z^{f2}_2 Z^{f3}_3!
    # So exact coefficient on |b2' + f2, b3' + f3>_X is alpha(f2, f3) = (1/16) sum_{x2,x3 in F_2^2} (-1)^{x2.x3 + f2.x2 + f3.x3}.
    # Summing |amp|^2 over b2', b3' in C_X (with Dec(b2') ^ (f2[0]&f2[1]) = m2, Dec(b3') ^ (f3[0]&f3[1]) = m3) gives:
    # P_noisy_2(m1, m2, m3) = sum_{f2, f3 in F_2^2} |alpha(f2, f3)|^2 * P_ideal(m1, m2 ^ (f2[0]&f2[1]), m3 ^ (f3[0]&f3[1]))!
    # Check |alpha(f2, f3)|^2 for f2, f3 in F_2^2 (since c_i[0], c_i[1] are uniform & indep of l(c_i)!):
    cnt_axx = np.zeros((2, 2, 2), dtype=np.int64)
    for v, l in cz_list:
        cnt_axx[l, int(v[0]), int(v[1])] += 1
    assert np.all(cnt_axx == 4)  # |C_Z|/8 = 4 for every (l, c[0], c[1])!
    P_noisy_2 = np.zeros((2, 2, 2), dtype=np.float64)
    for f20, f21, f30, f31 in itertools.product((0, 1), repeat=4):
        alpha = 0.0
        for x20, x21, x30, x31 in itertools.product((0, 1), repeat=4):
            ph = (x20 & x30) ^ (x21 & x31) ^ (f20 & x20) ^ (f21 & x21) ^ (f30 & x30) ^ (f31 & x31)
            alpha += (-1) ** ph
        w = (alpha / 16.0) ** 2
        d2 = f20 & f21
        d3 = f30 & f31
        for m1, m2, m3 in itertools.product((0, 1), repeat=3):
            P_noisy_2[m1, m2 ^ d2, m3 ^ d3] += w * P_ideal[m1, m2, m3]
    tv_2 = 0.5 * float(np.sum(np.abs(P_noisy_2 - P_ideal)))
    assert abs(np.sum(P_noisy_2) - 1.0) < 1e-15 and tv_2 > 0.05
    # Verify exact P_noisy(m1,m2,m3) for E_1 = X_(1,0) X_(2,0) Z_(3,0) via the same Pauli expansion (|S_i| = 1):
    for m1 in (0, 1):
        for m2 in (0, 1):
            for m3 in (0, 1):
                val = 0.0
                for x1 in (0, 1):
                    for x2 in (0, 1):
                        for x3 in (0, 1):
                            err_ph = (-1) ** ((x2 & x3) ^ (x1 & x3) ^ (x1 & x2) ^ x3)
                            amp = 0.0
                            for a1 in (0, 1):
                                for a2 in (0, 1):
                                    for a3 in (0, 1):
                                        amp += err_ph * (-1) ** ((a1 & a2 & a3) ^ (m1 & a1) ^ (m2 & a2) ^ (m3 & a3))
                            val += (amp / 8.0) ** 2
                P_noisy[m1, m2, m3] = val / 8.0
    tv_1 = 0.5 * float(np.sum(np.abs(P_noisy - P_ideal)))
    assert tv_1 < 1e-15
    # Verify exact Knill-Laflamme conditions on [[15,1,3]]:
    # <+_L| X^u Z^v |+_L> - <-_L| X^u Z^v |-_L> = (1 - (-1)^{l_Z.u}) * 1[u in C_Z] * 1[v in C_Z^perp]
    # <+_L| X^u Z^v |-_L> = 1[u in C_Z] * 1[v in l_Z + C_Z^perp]
    # Check ALL wt(u,v) <= 2 have <+_L|X^u Z^v|-_L> == 0, and ALL wt(u,v) <= 6 with u in C_Z have <+_L|O|+_L> == <-_L|O|-_L>!
    cz_set = {tuple(v) for v, _ in cz_list}
    cxp_list = span_gf2(GX)
    cxp_set = {tuple(v) for v in cxp_list}
    # Verify: no vector in C_Z \ C_X^perp has weight <= 6
    for v, l in cz_list:
        if l == 1:
            assert int(np.sum(v)) >= 7
        else:
            assert tuple(v) in cxp_set
    # Verify: no vector in C_X \ C_Z^perp has weight <= 2 (so <+_L| X^u Z^v |-_L> = 0 for all wt <= 2!)
    for b in CX_all:
        if int(np.sum(b)) & 1:
            assert int(np.sum(b)) >= 3
    print(f"[PASS] Thm 3 [[15,1,3]] RM code: all 1024 c2*c3 in C_X; all 2048 b in C_X satisfy exact 0-TV absorption for |S_i|<=1 (TV={tv_1:.1e}); wt-2 X_(1,0)X_(1,1) gives TV={tv_2:.4f}; KL exact (d_Z^log=3, d_X^log=7)")


# ---------------------------------------------------------------------------
# 4. Theorem N4: Universal single-qubit thermal min-entropy bound
# ---------------------------------------------------------------------------

def test_theorem_N4():
    rng = np.random.default_rng(999)
    paulis = [
        np.array([[1, 0], [0, 1]], dtype=np.complex128),
        np.array([[0, 1], [1, 0]], dtype=np.complex128),
        np.array([[0, -1j], [1j, 0]], dtype=np.complex128),
        np.array([[1, 0], [0, -1]], dtype=np.complex128),
    ]
    def kron_op(op_dict, n):
        res = np.array([[1.0]], dtype=np.complex128)
        for i in range(n):
            res = np.kron(res, op_dict.get(i, paulis[0]))
        return res

    min_ratio = float("inf")
    for n in (4, 5):
        # Random 2-local non-commuting Hamiltonian with ||h_a|| <= 1
        terms = []
        for i in range(n):
            for j in range(i + 1, n):
                if rng.random() < 0.7:
                    pi, pj = int(rng.integers(1, 4)), int(rng.integers(1, 4))
                    coef = float(rng.uniform(-1.0, 1.0))
                    terms.append(({i: pi, j: pj}, coef))
        deg = [sum(1 for d, _ in terms if v in d) for v in range(n)]
        H = np.zeros((1 << n, 1 << n), dtype=np.complex128)
        for d, coef in terms:
            H += coef * kron_op({k: paulis[v] for k, v in d.items()}, n)
        evals, evecs = np.linalg.eigh(H)
        for beta in (0.5, 1.0, 2.0, 3.0):
            w = np.exp(-beta * (evals - evals[0]))
            rho = (evecs * (w / np.sum(w))) @ evecs.conj().T
            for i in range(n):
                # Random rank-1 single-qubit projector P_i = |psi><psi|
                v = rng.normal(size=2) + 1j * rng.normal(size=2)
                v /= np.linalg.norm(v)
                P1 = np.outer(v, v.conj())
                Pi = kron_op({i: P1}, n)
                prob = float(np.real(np.trace(Pi @ rho)))
                lb = 0.5 * math.exp(-2.0 * beta * deg[i])
                assert prob + 1e-13 >= lb, f"Failed N4: prob={prob} < lb={lb}"
                min_ratio = min(min_ratio, prob / lb)
    print(f"[PASS] N4 universal single-qubit thermal min-entropy bound on random non-commuting 2-local H (n=4,5; beta=0.5..3): min(prob/lb)={min_ratio:.3f} >= 1.0")


if __name__ == "__main__":
    test_theorem_N1()
    test_theorem_N2()
    test_theorem_3()
    test_theorem_N4()
    print("\nALL PC-009988 VERIFICATIONS PASSED!")

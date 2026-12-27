#!/usr/bin/env python3
"""
Finite checks for the partial results in PC-009988. Use Python 3.10+ with NumPy.
  - Theorem N1: Individual physical input bits, an independent-set coupling,
                and a collective majority example on a ferromagnetic torus
  - Theorem N2: IQP outputs supported in a binary linear code
  - Theorem 3:  Correctable CCZ errors and logical matrix elements
                on the [[15,1,3]] quantum Reed-Muller code
  - Theorem N4: Explicit lower bound on local Gibbs marginals
"""

from __future__ import annotations

import itertools
import math
import random
from fractions import Fraction

import numpy as np


# ---------------------------------------------------------------------------
# Binary vectors store coordinate j in bit j of an integer.
# ---------------------------------------------------------------------------


def parity(x):
    return x.bit_count() % 2


def binary_span(rows):
    words = [0]
    for row in rows:
        words += [word ^ row for word in words]
    assert len(set(words)) == len(words), "Expected independent generators"
    return set(words)


def binary_kernel(rows, n):
    return {x for x in range(1 << n) if all(not parity(x & r) for r in rows)}


def walsh(values):
    """Unnormalized Walsh transform. Integer input stays exact."""
    y = list(values)
    assert len(y).bit_count() == 1
    half = 1
    while half < len(y):
        for start in range(0, len(y), 2 * half):
            for i in range(start, start + half):
                j = i + half
                y[i], y[j] = y[i] + y[j], y[i] - y[j]
        half *= 2
    return y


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


# ---------------------------------------------------------------------------
# 1. Theorem N1: Recovery of one physical data bit
# ---------------------------------------------------------------------------


def bayes_error(energies, i, beta, max_gap):
    """Enumerate the Bayes risk, checking every conditional energy gap."""
    w = np.exp(-beta * (energies - min(energies)))
    mask = 1 << i
    zeros = np.array([x for x in range(len(w)) if not x & mask])
    ones = zeros | mask
    assert np.max(abs(energies[zeros] - energies[ones])) <= max_gap + 1e-14
    lower = 1 / (1 + math.exp(beta * max_gap))
    errors = np.minimum(w[zeros], w[ones])
    assert np.min(errors / (w[zeros] + w[ones])) >= lower - 1e-14
    return float(errors.sum() / w.sum())


def test_torus_majority():
    """Section 2. Sum integer weights on a 4 x 4 torus at beta = ln(2)."""
    side = 4
    n = side**2

    def bit(a, b):
        return 1 << ((a % side) * side + b % side)

    # Each unordered edge is listed once, in the positive coordinate direction.
    sites = list(itertools.product(range(side), repeat=2))
    edges = [bit(a, b) | bit(a + da, b + db) for a, b in sites for da, db in [(1, 0), (0, 1)]]
    assert len(set(edges)) == len(edges) == 32
    assert all(sum(bool(edge & bit(*v)) for edge in edges) == 4 for v in sites)
    data = sum(bit(a, b) for a, b in sites if (a + b) % 2 == 0 and (a, b) != (0, 0))
    flags = ((1 << n) - 1) ^ data
    assert data.bit_count() == 7 and flags.bit_count() == 9
    assert all((edge & data).bit_count() <= 1 for edge in edges)

    total = wrong = majority_ones = flag_ones = 0
    weights = []
    for x in range(1 << n):
        # H0 = -sum Z_u Z_v. Multiplication by 2^32 clears all denominators.
        cut = sum((x & edge).bit_count() == 1 for edge in edges)
        weight = 4 ** (len(edges) - cut)
        weights.append(weight)
        target = 2 * (x & data).bit_count() > data.bit_count()
        guess = 2 * (x & flags).bit_count() > flags.bit_count()
        total += weight
        majority_ones += weight * target
        flag_ones += weight * guess
        wrong += weight * (target != guess)
    assert 2 * majority_ones == total == 2 * flag_ones
    majority_error = Fraction(wrong, total)

    # Compare with the optimal estimate of one physical spin, given all others.
    i = bit(0, 2)
    assert i & data
    bound = Fraction(1, 1 + 4**4)
    bayes_weight = 0
    for x, w0 in enumerate(weights):
        if x & i:
            continue
        w1 = weights[x | i]
        assert min(w0, w1) * bound.denominator >= w0 + w1
        bayes_weight += min(w0, w1)
    physical_error = Fraction(bayes_weight, total)
    assert majority_error < bound <= physical_error
    assert (total, wrong, bayes_weight) == torus_by_sublattice()
    print(
        f"[PASS] N1 torus: majority={wrong}/{total} ~ {float(majority_error):.10f}"
        f" < {bound} ~ {float(bound):.10f} <= physical Bayes ~ {float(physical_error):.10f}"
    )


def torus_by_sublattice():
    """Independent check by conditioning on the eight odd sites."""
    sites = list(itertools.product(range(4), repeat=2))
    odd = [(a, b) for a, b in sites if (a + b) % 2]
    even = sorted(set(sites) - set(odd))
    total = wrong = physical = 0
    for bits in itertools.product((0, 1), repeat=len(odd)):
        occupied = dict(zip(odd, bits, strict=True))
        # All edges have one endpoint on the even sublattice. Conditioned on
        # the odd sites, the weights for the even sites factor independently.
        factors = {}
        for a, b in even:
            neighbors = [(a - 1, b), (a + 1, b), (a, b - 1), (a, b + 1)]
            ones = sum(occupied[i % 4, j % 4] for i, j in neighbors)
            factors[a, b] = (4 ** (4 - ones), 4**ones)
        mass = math.prod(u + v for u, v in factors.values())
        total += mass
        w0, w1 = factors[0, 2]
        physical += (mass // (w0 + w1)) * min(w0, w1)

        # Variable degree in the product polynomial counts the data ones.
        flag_weights = factors.pop((0, 0))
        coeff = [1]
        for u, v in factors.values():
            coeff = [u * a + v * b for a, b in zip([*coeff, 0], [0, *coeff], strict=True)]
        assert sum(coeff) * sum(flag_weights) == mass
        for extra, weight in enumerate(flag_weights):
            guess = sum(bits) + extra >= 5
            wrong += weight * (sum(coeff[:4]) if guess else sum(coeff[4:]))
    return total, wrong, physical


def test_theorem_N1():
    def test_linear(inverse, beta):
        # Inputs are columns, ordered with bit zero least significant.
        r = len(inverse)
        inputs = np.array([[x >> b & 1 for x in range(1 << r)] for b in range(r)])
        energies = ((inverse @ inputs) % 2).sum(axis=0)
        risks = []
        for i, c in enumerate(inverse.sum(axis=0)):
            err = bayes_error(energies, i, beta, c)
            assert energies[0] == 0 and energies[1 << i] == c
            assert err >= 1 / (1 + math.exp(beta * c)) - 1e-14
            risks.append(err)
        return risks

    rng = random.Random(2026)
    for beta in (1.0, 1.87, 3.0):
        q = 1.0 / (1.0 + math.exp(beta))
        for r in (3, 5, 7):
            star = np.eye(r, dtype=int)
            star[1:, 0] = 1
            assert np.array_equal(gf2_inv(star), star)
            err = test_linear(star, beta)[0]
            tail = sum(
                math.comb(r, j) * q**j * (1 - q) ** (r - j) for j in range(r // 2 + 1, r + 1)
            )
            assert abs(err - tail) < 1e-14
            assert err <= (4 * q * (1 - q)) ** (r / 2) + 1e-14
            if beta == 1.87 and r == 5:
                bound = 1.0 / (1.0 + math.exp(beta * r))
                print(f"[PASS] N1 star r={r}, beta={beta}: Bayes={err:.4e} >= {bound:.4e}")

            for tree in (False, True):
                inverse = np.eye(r, dtype=int)
                for j in range(1, r):
                    parent = (j - 1) // 2 if tree else j - 1
                    inverse[j, parent] = 1
                assert inverse[:, 0].sum() == (3 if tree else 2)
                test_linear(inverse, beta)

        for _ in range(10):
            M = np.eye(6, dtype=int)
            for _ in range(30):
                a, b = rng.sample(range(6), 2)
                M[b] ^= M[a]
            inverse = gf2_inv(M)
            assert np.array_equal(M @ inverse % 2, np.eye(6))
            test_linear(inverse, beta)

        # Nonlinear diagonal three-spin interactions with bounded coefficients.
        terms = [(0, 1, 2), (0, 3, 4), (1, 3, 5), (2, 4, 6), (0, 5, 6), (1, 4, 5)]
        masks = [sum(1 << i for i in term) for term in terms]
        coeffs = [rng.uniform(-1, 1) for _ in terms]
        energies = np.array(
            [
                sum(a * (-1) ** parity(mask & x) for a, mask in zip(coeffs, masks, strict=True))
                for x in range(1 << 7)
            ]
        )
        for i in range(7):
            degree = sum(i in term for term in terms)
            bayes_error(energies, i, beta, 2 * degree)
    print("[PASS] N1 physical-bit bounds for paths, trees, linear maps and three-spin terms")


def test_iqp_noise():
    """Check the coupling before and after an IQP unitary, retaining the flags."""
    edges = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0), (0, 3)]
    # Coordinates in order of increasing bit significance: independent set,
    # one other data bit, two flags.
    independent = (0, 2, 4)
    order = (*independent, 1, 3, 5)
    assert all(i not in independent or j not in independent for i, j in edges)
    beta = 1.5
    delta = max(sum(i in edge for edge in edges) for i in order)
    p = 1 / (1 + math.exp(2 * beta * delta))
    energies = []
    for word in range(64):
        spins = {site: 1 - 2 * (word >> j & 1) for j, site in enumerate(order)}
        energies.append(sum(spins[i] * spins[j] for i, j in edges))
    mu = np.exp(-beta * np.array(energies)).reshape(8, 8)
    mu /= mu.sum()
    # Rows fix all variables outside the independent set.
    masses = mu.sum(axis=1, keepdims=True)
    cond = mu / masses
    bits = np.array([[x >> j & 1 for j in range(3)] for x in range(8)])
    params = cond @ bits

    def product_probs(prob):
        p1 = prob[:, None, :]
        return np.prod(np.where(bits[None, :, :], p1, 1 - p1), axis=2)

    assert np.max(abs(cond - product_probs(params))) < 1e-13
    base_params = (params - p) / (1 - 2 * p)
    assert base_params.min() >= -1e-13 and base_params.max() <= 1 + 1e-13
    latent = masses * product_probs(base_params.clip(0, 1))
    flip = np.array([[1 - p, p], [p, 1 - p]])
    noise = np.kron(np.kron(flip, flip), flip)
    assert np.max(abs(mu - latent @ noise.T)) < 1e-13
    assert np.linalg.solve(noise, cond.T).min() >= -1e-13

    # The IQP circuit acts on all four data sites. Check the full joint law
    # with the four values of the flags stored as separate rows.
    had = np.array([[(-1) ** parity(x & z) for x in range(16)] for z in range(16)]) / 4
    phases = [
        np.exp(1j * math.pi * ((x & 1) / 4 + ((x & 6) == 6) / 2 + ((x & 11) == 11)))
        for x in range(16)
    ]
    U = (had * phases) @ had
    assert np.max(abs(U @ U.conj().T - np.eye(16))) < 1e-13
    channel = abs(U) ** 2
    actual = mu.reshape(4, 16) @ channel.T
    unflipped = latent.reshape(4, 16) @ channel.T
    reconstructed = unflipped @ np.kron(np.eye(2), noise).T
    assert abs(unflipped.sum() - 1) < 1e-13 and unflipped.min() >= 0
    assert np.max(abs(actual - reconstructed)) < 1e-13
    print("[PASS] N1 independent noise coupling on the joint IQP output and flags")


# ---------------------------------------------------------------------------
# 2. Theorem N2: IQP outputs with exact linear-code support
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


def row_mask(row):
    return sum(int(value) << j for j, value in enumerate(row))


def test_theorem_N2():
    # Corollary 2a. Enumerate all invariant quadratic sign polynomials
    # without constant term, solving the linear period constraints over F_2.
    n = 6
    checks = [0b011001, 0b101010, 0b110100]
    cx = binary_kernel(checks, n)
    assert len(cx) == 8 and min(x.bit_count() for x in cx if x) == 3
    monomials = [
        sum(1 << i for i in t) for d in (1, 2) for t in itertools.combinations(range(n), d)
    ]
    # For each x, bit j gives the value of monomial j on x.
    truth = [row_mask((x & m) == m for m in monomials) for x in range(1 << n)]
    constraints = [
        [((a ^ truth[x ^ s]) >> j) & 1 for j in range(len(monomials))]
        for s in checks
        for x, a in enumerate(truth)
    ]
    basis = gf2_nullspace(np.array(constraints, dtype=np.int8))
    invariants = binary_span([row_mask(r) for r in basis])
    nonlinear = 0
    for v in invariants:
        signs = [(-1) ** parity(a & v) for a in truth]
        assert all(signs[x] == signs[x ^ s] for x in range(1 << n) for s in checks)
        assert {z for z, amp in enumerate(walsh(signs)) if amp} <= cx
        edges = [m for j, m in enumerate(monomials) if m.bit_count() == 2 and v >> j & 1]
        if edges:
            nonlinear += 1
            assert max(sum(e >> i & 1 for e in edges) for i in range(n)) >= 3
    assert len(invariants) == 64 and nonlinear == 56
    print(
        f"[PASS] N2a [6,3,3]: {len(invariants)} invariant sign polynomials,"
        f" {nonlinear} nonlinear, all nonlinear examples have max neighborhood >= 3"
    )

    # Real-phase boundary example. The unnormalized coefficients are divided
    # by 4 to obtain the amplitudes. The two off-code amplitudes vanish.
    assert walsh([1, 1j, 1j, 1]) == [2 + 2j, 0, 0, 2 - 2j]
    # On the [6,3,3] code test each single-pair phase in a pi/2 grid.
    for i, j in itertools.combinations(range(n), 2):
        for a, b, c in itertools.product(range(4), range(4), (1, 2, 3)):
            phase = []
            for x in range(1 << n):
                u, v = (x >> i) & 1, (x >> j) & 1
                phase.append((a * u + b * v + c * u * v) % 4)
            assert any(phase[x ^ s] != phase[x] for s in checks for x in range(1 << n))
    print("[PASS] N2a Bell boundary and single-pair pi/2 grid")

    # Corollaries 2b and 2c. Shor code, with logical X represented by
    # three Xs in the first block and logical Z by one Z in each block.
    hx = [0b000111111, 0b111111000]
    hz = [p << j for j in (0, 3, 6) for p in (0b011, 0b110)]
    cx = binary_kernel(hx, 9)
    cz = binary_kernel(hz, 9)
    cz_perp = binary_span(hz)
    assert cz_perp <= cx and binary_span(hx) <= cz
    assert min(x.bit_count() for x in cx - cz_perp) == 3
    assert min(z.bit_count() for z in cz_perp if z) == 2

    hz_matrix = np.array([[h >> j & 1 for j in range(9)] for h in hz])
    right_inv = np.eye(9, dtype=int)[:, [0, 2, 3, 5, 6, 8]]
    assert np.array_equal(hz_matrix @ right_inv % 2, np.eye(6))
    # First use a product of two syndrome bits. Then use a triangle with
    # a linear correction and a logical shift to test a nonzero character.
    logical_z = 0b001001001
    assert logical_z in cx - cz_perp
    examples = [
        ([(0, 3), (0, 4), (1, 3), (1, 4)], 0, 0),
        ([(0, 1), (0, 2), (1, 2)], 1 ^ logical_z, logical_z),
    ]
    for pairs, linear, character in examples:
        Q = np.zeros((9, 9), dtype=int)
        for i, j in pairs:
            Q[i, j] = Q[j, i] = 1
        assert Q.sum(axis=1).max() == 2
        M = right_inv.T @ Q @ right_inv % 2
        assert np.array_equal(M, M.T)
        assert np.array_equal(hz_matrix.T @ M @ hz_matrix % 2, Q)
        signs = []
        for x in range(1 << 9):
            exp = parity(x & linear) + sum((x >> i & 1) * (x >> j & 1) for i, j in pairs)
            signs.append((-1) ** exp)
        for x, sign in enumerate(signs):
            assert all(signs[x ^ h] == sign for h in hx)
            assert all(signs[x ^ u] == sign * (-1) ** parity(character & u) for u in cz)
        support = {z for z, v in enumerate(walsh(signs)) if v}
        assert len(support) == 4 and support <= cx
        assert {z ^ character for z in support} <= cz_perp

    # Translation invariance allows the first codeword of each pair to be
    # zero. At q=1/10 each BSC likelihood has common denominator 10^9.
    probs = [9 ** (9 - v.bit_count()) for v in range(1 << 9)]
    for h in hz:
        assert h.bit_count() == 2
        pair = [(p0, probs[v ^ h]) for v, p0 in enumerate(probs)]
        assert all(p0 <= 81 * p1 and p1 <= 81 * p0 for p0, p1 in pair)
        risk = Fraction(sum(min(p0, p1) for p0, p1 in pair), 2 * sum(probs))
        assert risk >= Fraction(1, 1 + 81)
    print(
        "[PASS] N2b/c Shor: two characters, factorization, exact support and pairwise likelihoods"
    )

    # The Steane example falls outside d_Z^log > max |N(i)|. Explicitly
    # check its coset restrictions on *all* words in C_Z, including the
    # nontrivial logical coset of C_X^perp.
    checks = [0b1010101, 0b1100110, 0b1111000]
    cz = binary_kernel(checks, 7)
    assert len(cz) == 16
    assert min(x.bit_count() for x in cz - binary_span(checks)) == 3
    a, b = 0b0000111, 0b0011001
    assert a in cz and b in cz
    f = [parity(x & a) & parity(x & b) for x in range(1 << 7)]
    assert all(f[x] == f[x ^ s] for x in range(1 << 7) for s in checks)
    for x in range(1 << 7):
        for u, v in itertools.product(cz, repeat=2):
            assert (f[x] ^ f[x ^ u] ^ f[x ^ v] ^ f[x ^ u ^ v]) == 0
    ones = (1 << 7) - 1
    assert ones in cz and (f[0] ^ f[ones]) != (f[2] ^ f[2 ^ ones])
    print("[PASS] Steane control outside the distance hypothesis: coset-dependent characters")


# ---------------------------------------------------------------------------
# 3. Transversal CCZ on three [[15,1,3]] quantum Reed-Muller blocks
# ---------------------------------------------------------------------------


def test_theorem_3():
    # X checks are rows of the matrix with columns 1,...,15 in binary.
    gx = [sum(((j + 1) >> b & 1) << j for j in range(15)) for b in range(4)]
    ones = (1 << 15) - 1
    cx_perp = binary_span(gx)
    cx = binary_kernel(gx, 15)
    cz = binary_span([*gx, ones])
    cz_perp = binary_kernel([*gx, ones], 15)
    assert cx_perp <= cz and cz_perp <= cx
    assert len(cx) == 2048 and len(cz) == 32
    assert min(b.bit_count() for b in cx if b) == 3
    z_logicals = cx - cz_perp
    assert min(b.bit_count() for b in z_logicals) == 3  # d_Z^log
    assert min(c.bit_count() for c in cz - cx_perp) == 7  # d_X^log

    # Transversality and ideal X support. The logical labels are parity.
    for c2, c3 in itertools.product(cz, repeat=2):
        assert (c2 & c3) in cx
        for c1 in cz:
            assert parity(c1 & c2 & c3) == (parity(c1) & parity(c2) & parity(c3))

    def decode(b):
        syndrome = sum(parity(b & row) << j for j, row in enumerate(gx))
        if syndrome:
            b ^= 1 << (syndrome - 1)
        return parity(b)

    # Fix how the decoder changes under each shift of weight <= 1, and
    # under shifts confined to the first two coordinates of a block.
    for b in cx:
        assert decode(b) == parity(b)
        for site in range(15):
            assert decode(b ^ (1 << site)) == parity(b)
        for shift in range(4):
            assert decode(b ^ shift) == parity(b) ^ int(shift == 3)

    def ccz(u):
        return -1 if u == 7 else 1

    # Ideal logical probabilities have denominator 8^2 = 64.
    ideal = [a * a for a in walsh([ccz(u) for u in range(8)])]
    assert ideal == [36] + [4] * 7
    assert all(sum(ideal[r ^ a] for a in range(8)) == 64 for r in range(8))

    # An independent decoded-law calculation applies the error BEFORE CCZ.
    # The five generator coefficients label words c in C_Z. For an X outcome
    # b, the Fourier index consists of the four syndrome bits and parity(b).
    words = np.array(
        [sum((parity(t & j) ^ (t >> 4)) << (j - 1) for j in range(1, 16)) for t in range(32)]
    )
    assert set(words) == cz
    parity_table = np.array([parity(v) for v in range(1 << 15)], dtype=np.int64)
    W = np.array([[(-1) ** parity(q & t) for t in range(32)] for q in range(32)], dtype=np.int64)
    label = np.array([(q >> 4) ^ int((q & 15) != 0) for q in range(32)])
    # All physical words with the same index receive the same logical label.
    for b in range(1 << 15):
        q = sum(parity(b & row) << j for j, row in enumerate([*gx, ones]))
        assert label[q] == decode(b)
    decoded = label[:, None, None] | (label[None, :, None] << 1) | (label[None, None, :] << 2)
    groups = [np.where(decoded == r) for r in range(8)]

    def direct_tv(x_masks, z_masks):
        """Exact TV from the unpropagated input errors, using 32^3 amplitudes."""
        u, v, w = words[:, None, None], words[None, :, None], words[None, None, :]
        x1, x2, x3 = x_masks
        z1, z2, z3 = z_masks
        # The X-basis overlap includes (-1)^(b.x), constant in this sum,
        # which disappears on squaring. The Z and CCZ phases remain inside.
        masks = ((u ^ x1) & (v ^ x2) & (w ^ x3)) ^ (z1 & u) ^ (z2 & v) ^ (z3 & w)
        amp = 1 - 2 * parity_table[masks]
        for axis in range(3):
            amp = np.moveaxis(np.tensordot(W, amp, axes=(1, axis)), 0, axis)
        # The unnormalized transform has entries <= 32^3 in absolute value.
        # Each index triple has 2^(3*10) physical preimages of equal probability.
        # Their combined mass is squared amplitude divided by (32^3)^2.
        denom = 32**6
        numerators = [int(np.sum(amp[group] ** 2)) for group in groups]
        assert sum(numerators) == denom
        distance = sum(abs(v - p * (denom // 64)) for v, p in zip(numerators, ideal, strict=True))
        return Fraction(distance, 2 * denom)

    # Verify each of the 64 masks X^x Z^z on a single transverse triple.
    # The diagonal factor is (-1)^(z.u) * CCZ(u) * CCZ(u xor x).
    # Compare the Walsh expansion with the direct 8 by 8 conjugation,
    # including the final X^x sign in the X basis.
    had = np.array([[(-1) ** parity(r & u) for u in range(8)] for r in range(8)])
    gate = np.diag([ccz(u) for u in range(8)])
    for x, z in itertools.product(range(8), repeat=2):
        phase = [(-1) ** parity(u & z) * ccz(u) * ccz(u ^ x) for u in range(8)]
        coeffs = walsh(phase)
        pauli = np.zeros((8, 8), dtype=int)
        for u in range(8):
            pauli[u ^ x, u] = (-1) ** parity(u & z)
        direct = had @ gate @ pauli @ gate @ had
        for r, b in itertools.product(range(8), repeat=2):
            assert direct[r, b] == (-1) ** parity(r & x) * coeffs[r ^ b]
        allowed = z
        for j in range(3):
            if x & (1 << j):
                allowed |= 7 ^ (1 << j)
        assert all(c == 0 or (f & ~allowed) == 0 for f, c in enumerate(coeffs))
        # The masks act at coordinate zero of the three blocks.
        x_masks = [(x >> j) & 1 for j in range(3)]
        z_masks = [(z >> j) & 1 for j in range(3)]
        assert direct_tv(x_masks, z_masks) == 0

    # Control outside the correction guarantee. X errors on sites 0 and 1
    # of block 1 induce two CZs on blocks 2 and 3. Use two bits per block.
    coeffs = walsh([(-1) ** parity((u & 3) & (u >> 2)) for u in range(16)])
    assert all(abs(c) == 4 for c in coeffs)
    tv2 = direct_tv([0b11, 0, 0], [0, 0, 0])
    assert tv2 == Fraction(7, 32)

    # For a Pauli X^u Z^v, a shift u outside C_Z makes the overlap zero.
    # For u in C_Z, the sums over c in C_Z reduce to these Fourier sums
    # evaluated at v or v xor ones. Test the support of both sums.
    char_sum = walsh([int(c in cz) for c in range(1 << 15)])
    for v in range(1 << 15):
        assert char_sum[v] == len(cz) * int(v in cz_perp)
        assert char_sum[v ^ ones] == len(cz) * int(v in z_logicals)
    assert {u for u in cz if parity(u)} == cz - cx_perp
    print(
        f"[PASS] Theorem 3: {len(cx)} codewords, d_Z=3, d_X=7,"
        f" 64 one-coordinate Pauli patterns give TV=0, two-site control TV={tv2}"
    )


# ---------------------------------------------------------------------------
# 4. Explicit lower bound on reduced Gibbs eigenvalues
# ---------------------------------------------------------------------------


def gibbs(H, beta):
    energies, vecs = np.linalg.eigh(H)
    weights = np.exp(-beta * (energies - energies[0]))
    return (vecs * (weights / weights.sum())) @ vecs.conj().T


def reduced_state(rho, keep, n):
    """Trace out the complement. Tensor site 0 is the first Kronecker factor."""
    order = list(keep) + [i for i in range(n) if i not in keep]
    axes = order + [i + n for i in order]
    d, env = 1 << len(keep), 1 << (n - len(keep))
    matrix = rho.reshape([2] * (2 * n)).transpose(axes).reshape(d, env, d, env)
    return np.trace(matrix, axis1=1, axis2=3)


def test_theorem_N4():
    identity = np.eye(2)
    X = np.array([[0, 1], [1, 0]])
    Y = np.array([[0, -1j], [1j, 0]])
    Z = np.diag([1, -1])

    # Positive coefficient on Z makes |0> the higher-energy eigenstate.
    for delta in (1, 2, 4):
        rho = gibbs(delta * Z, math.log(2))
        expected = Fraction(1, 1 + 4**delta)
        assert math.isclose(rho[0, 0], float(expected), rel_tol=1e-13)
        assert Fraction(1, 2 * 4**delta) <= expected < Fraction(1, 2)

    count = 0
    min_ratio = float("inf")
    argmin = None
    for n in (4, 5):

        def embed(operators, num_sites=n):
            op = np.array([[1]])
            for j in range(num_sites):
                op = np.kron(op, operators.get(j, identity))
            return op

        # Noncommuting ring with fields so that the single-site marginals
        # can be polarized. Each site belongs to its field and two edges.
        H = np.zeros((1 << n, 1 << n), dtype=complex)
        for i in range(n):
            H += ((n - i) / n) * embed({i: Z})
            H += ((-1) ** i * (i + 2) / (n + 1)) * embed({i: X, (i + 1) % n: Y})
        assert np.array_equal(H, H.conj().T)
        delta = 3
        for beta in (0.1, 0.5, 1.0, 2.0, 3.0):
            rho = gibbs(H, beta)
            assert abs(np.trace(rho) - 1) < 1e-12
            for t in (1, 2, 3):
                bound = 2.0 ** (-t) * math.exp(-2 * beta * t * delta)
                for keep in itertools.combinations(range(n), t):
                    red = reduced_state(rho, keep, n)
                    assert abs(np.trace(red) - 1) < 1e-12
                    assert np.max(abs(red - red.conj().T)) < 1e-12
                    # A check against a full-system trace for this site order.
                    obs = embed({j: Z for j in keep})
                    diag = np.array([(-1) ** parity(v) for v in range(1 << t)])
                    assert abs(np.trace(rho @ obs) - np.diag(red) @ diag) < 1e-12
                    smallest = float(np.linalg.eigvalsh(red)[0])
                    assert smallest >= bound, (n, beta, keep, smallest, bound)
                    if smallest / bound < min_ratio:
                        min_ratio = smallest / bound
                        argmin = n, beta, keep
                    count += 1
    assert count == 195 and argmin is not None
    print(
        f"[PASS] N4: positive-Z check and {count} reduced states (t=1,2,3),"
        f" min eigenvalue/bound={min_ratio:.6f} at (n, beta, sites)={argmin}"
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use Python without -O to run the assertions.")
    test_theorem_N1()
    test_iqp_noise()
    test_torus_majority()
    test_theorem_N2()
    test_theorem_3()
    test_theorem_N4()
    print("All finite checks passed.")

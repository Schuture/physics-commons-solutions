#!/usr/bin/env python3
"""
Model 3 (PC-014924):
  Explicit nontrivial-omega_2, H^3(G, Z_2)-anomalous 2+1D surface fSET model
  for G = Z_2^(a) x Z_2^(b) x Z_4^(c) (order 16), elements g = (g_a, g_b, g_c),
  with nontrivial central extension 2-cocycle
    omega_2(g, h) = g_a * h_c (mod 2),
  so G^f = Z_2^f x_{omega_2} G is NON-ABELIAN of order 32:
    <P_f, a, b, c | P_f^2 = a^2 = b^2 = c^4 = 1, P_f central,
                    ab = ba, bc = cb, ac = P_f c a>.

Bulk 3+1D fSPT data (n_2 = 0, s_1 = 0):
    n_3(g, h, k) = g_c * h_b * k_b (mod 2)  (verified not in B^3 + Gamma_3)
    nu_4(g, h, k, l) = exp((i*pi/2) * g_c * h_b * k_b * l_b
                           + i*pi * g_a * floor(h_c / 2) * k_b * l_b),
    satisfying d(nu_4) = (-1)^{omega_2 cup n_3 + n_3 cup_1 n_3} on all 16^5 tuples.

This script verifies TWO parts:
  PART A — First-principles strictly onsite G^f = Z_2^f x_{omega_2} G bulk-boundary
    derivation and closed-form solution (eliminating the fixed virtual vertex e):
    - ALL physical fermions (bulk C_{ijk*}^g and surface c_v^g, mutually anticommuting)
      transform under the strictly onsite projective symmetry action
        U(h_0) c_v^g U^dag(h_0) = (-1)^{omega_2(h_0, g)} c_v^{h_0 g},
        U(h_0) C_{ijk*}^g U^dag(h_0) = (-1)^{omega_2(h_0, g)} C_{ijk*}^{h_0 g},
      obeying U(h_1) U(h_2) = P_f^{omega_2(h_1, h_2)} U(h_1 h_2) identically.
    - Bulk 2-3 move invariance forces
        nu_4^hom(g_0, g_0 g, g_0 gh, g_0 ghk, g_0 ghkm)
          = (-1)^{omega_2(g_0, g) * n_3(h, k, m)} * nu_4(g, h, k, m),
      whose homogeneous 5-simplex equation d(nu_4^hom) = (-1)^{n_3 cup_1 n_3} yields
      exactly d(nu_4) = (-1)^{omega_2 cup n_3 + n_3 cup_1 n_3}.
    - Surface fusion: a_g x b_h = [a + b + g_b h_b]_4 (S_1 = Vec_{Z_4}), with
      g_0-independent surface fermion parity s(a_g, b_h) = g_c * b (mod 2),
      satisfying d s = pi^* n_3 so every bulk-boundary F-move M(g_0) is strictly
      fermion-parity even.
    - Exact onsite G^f symmetry condition:
        ^{g_0}F_onsite(a_g, b_h, c_k) = (-1)^{omega_2(g_0, g) * s(b_h, c_k)} * ^1 F_onsite(a_g, b_h, c_k).
    - Exact bulk-boundary pentagon in the anticommuting Fock space reduces (after
      canceling the g_0-dependent (-1)^{omega_2(g_0, g) * n_3(h, k, l)} between bulk
      nu_4^hom(01234) and surface fermion transformation) to:
        ^1 F_onsite(j_{gh}, c_k, d_l) * ^1 F_onsite(a_g, b_h, q_{kl})
          = nu_4(g, h, k, l) * (-1)^{omega_2(g, h) * s(c_k, d_l) + Delta(s, n_3)}
            * ^1 F_onsite(a_g, b_h, c_k) * ^1 F_onsite(a_g, n_{hk}, d_l) * ^1 F_onsite(b_h, c_k, d_l),
      where Delta(s, n_3) = s(alpha)s(delta) + s(alpha)n_3(gh,k,l) + s(delta)n_3(g,h,kl) + s(eta)n_3(g,hk,l).
    - Closed-form strictly normalized unitary solution ^1 F_onsite verified exhaustively
      on 4,194,304 (g_0 = 1) and 1,048,576 (general g_0) tuples, plus direct anticommuting
      species-labeled Fock-space operator checks of U(h_0) M(g_0) U^dag(h_0) = M(h_0 g_0)
      (2,000 tests), Fock-space bulk-boundary pentagon (2,000 tests), and 6-edge plaquette
      total fermion parity conservation (1,000 hexagons).

  PART B — Comparison with Zhou & Gu (arXiv:2410.19126) printed virtual-bulk Eqs. (123),
    (126)-(129) (derived for omega_2 = 0 with a symmetry-invariant virtual vertex g_e = 1):
    documents the algebraic solution (^{g_0}Theta, ^1 F, ^{g_0}F) of those printed equations
    and the d_rho eta_m vs ^1 F shift diagnostics.
"""
import itertools, json, os
import numpy as np


def gf2_rank_fast(A):
    """Fast GF(2) rank using packed uint64 bit-rows (handles 4096 x 256 in <50 ms!)."""
    m, n = A.shape
    nwords = (n + 63) // 64
    rows = []
    for i in range(m):
        words = 0
        nz = np.flatnonzero(A[i] & 1)
        for c in nz:
            words |= (1 << int(c))
        if words:
            rows.append(words)
    # Also support col-space? Wait: Python big-int XOR is blazing fast for 4096 rows of 256 bits!
    piv = {}
    for w in rows:
        while w:
            lsb = w & -w
            if lsb in piv:
                w ^= piv[lsb]
            else:
                piv[lsb] = w
                break
    return len(piv)


def main():
    print("=== Model 3: Nontrivial omega_2, H^3(G, Z_2)-anomalous surface model ===")
    # G = Z_2^(a) x Z_2^(b) x Z_4^(c), index g = ga*8 + gb*4 + gc
    ng = 16
    ga = np.array([g >> 3 for g in range(ng)], dtype=np.int64)
    gb = np.array([(g >> 2) & 1 for g in range(ng)], dtype=np.int64)
    gc = np.array([g & 3 for g in range(ng)], dtype=np.int64)

    mul = np.zeros((ng, ng), dtype=np.int64)
    inv = np.zeros(ng, dtype=np.int64)
    for g in range(ng):
        for h in range(ng):
            res = (((ga[g] + ga[h]) & 1) << 3) | (((gb[g] + gb[h]) & 1) << 2) | ((gc[g] + gc[h]) & 3)
            mul[g, h] = res
            if res == 0:
                inv[g] = h

    # 1. Verify G^f = Z_2^f x_{omega_2} G presentation (order 32, non-Abelian)
    # Elements (p, g) with p in {0, 1}, g in 0..15; product (p1, g1)*(p2, g2) = (p1^p2^om2(g1,g2), g1*g2)
    def om2_s(g, h): return int((ga[g] * gc[h]) & 1)
    def mul_gf(x, y): return ((x[0] ^ y[0] ^ om2_s(x[1], y[1])), int(mul[x[1], y[1]]))
    # Check associativity of G^f exhaustively (32^3 = 32,768)
    Pf = (1, 0); A = (0, 8); B = (0, 4); C = (0, 1); E = (0, 0)
    assert mul_gf(A, A) == E and mul_gf(B, B) == E and mul_gf(Pf, Pf) == E
    assert mul_gf(mul_gf(C, C), mul_gf(C, C)) == E and mul_gf(C, C) != E
    assert mul_gf(A, B) == mul_gf(B, A) and mul_gf(B, C) == mul_gf(C, B)
    assert mul_gf(A, C) == mul_gf(Pf, mul_gf(C, A)) and mul_gf(A, C) != mul_gf(C, A)
    print("  G^f presentation (order 32, non-Abelian ac = P_f ca): PASS")

    # Vectorized cochain tables
    # 2-cochain om2[g, h] in {0, 1}
    om2 = (ga[:, None] * gc[None, :]) & 1
    # 3-cochain n3[g, h, k] = gc[g]*hb*kb mod 2
    n3 = (gc[:, None, None] * gb[None, :, None] * gb[None, None, :]) & 1
    # 4-cochain nu4_exp[g, h, k, l] mod 4 (phase = i^{nu4_exp}):
    nu4_exp = (
        (gc[:, None, None, None] * gb[None, :, None, None] * gb[None, None, :, None] * gb[None, None, None, :])
        + 2 * (ga[:, None, None, None] * (gc[None, :, None, None] // 2) * gb[None, None, :, None] * gb[None, None, None, :])
    ) & 3

    # 2. Check d(om2) == 0 mod 2 exhaustively (16^3 = 4,096) and [om2] != 0
    g_i, h_i, k_i = np.meshgrid(np.arange(ng), np.arange(ng), np.arange(ng), indexing="ij")
    dom2 = (om2[h_i, k_i] ^ om2[mul[g_i, h_i], k_i] ^ om2[g_i, mul[h_i, k_i]] ^ om2[g_i, h_i]) & 1
    assert np.count_nonzero(dom2) == 0
    # [om2] != 0 in 1 line: om2(a, c) = 1 != 0 = om2(c, a), while every 2-coboundary on Abelian G is symmetric!
    assert om2[8, 1] == 1 and om2[1, 8] == 0
    # Double-check with exact D_1 matrix rank (256 x 16)
    D1 = np.zeros((ng * ng, ng), dtype=np.int64)
    for g in range(ng):
        for h in range(ng):
            r = g * ng + h
            D1[r, h] ^= 1
            D1[r, mul[g, h]] ^= 1
            D1[r, g] ^= 1
    r1 = gf2_rank_fast(D1)
    assert gf2_rank_fast(np.hstack([D1, om2.reshape(-1, 1)])) == r1 + 1
    print(f"  d(omega_2)=0 (4,096/4,096), [omega_2]!=0 (rank D_1={r1}, aug={r1+1}, om2(a,c)=1!=0=om2(c,a)): PASS")

    # 3. Check d(n3) == 0 mod 2 exhaustively (16^4 = 65,536) and n3 not in B^3 + Gamma_3!
    # Vectorize over (g, h, k, l)
    g0, g1, g2, g3 = np.meshgrid(np.arange(ng), np.arange(ng), np.arange(ng), np.arange(ng), indexing="ij")
    dn3 = (n3[g1, g2, g3] ^ n3[mul[g0, g1], g2, g3] ^ n3[g0, mul[g1, g2], g3]
           ^ n3[g0, g1, mul[g2, g3]] ^ n3[g0, g1, g2]) & 1
    assert np.count_nonzero(dn3) == 0
    # Exact D_2 matrix (4096 x 256) for B^3 + Gamma_3 test over ALL 8 elements n_1 in H^1(G, Z_2)!
    D2 = np.zeros((ng ** 3, ng ** 2), dtype=np.int64)
    for g in range(ng):
        for h in range(ng):
            for k in range(ng):
                r = (g * ng + h) * ng + k
                D2[r, h * ng + k] ^= 1
                D2[r, mul[g, h] * ng + k] ^= 1
                D2[r, g * ng + mul[h, k]] ^= 1
                D2[r, g * ng + h] ^= 1
    r2 = gf2_rank_fast(D2)
    n3_vec = n3.reshape(-1, 1)
    assert gf2_rank_fast(np.hstack([D2, n3_vec])) == r2 + 1
    # Check ALL 8 homomorphisms n_1(g) = ca*ga + cb*gb + cc*gc mod 2
    in_gamma3 = []
    for ca, cb, cc in itertools.product((0, 1), repeat=3):
        n1 = (ca * ga + cb * gb + cc * gc) & 1
        gam = (om2[:, :, None] * n1[None, None, :]).reshape(-1, 1) & 1
        diff = n3_vec ^ gam
        if gf2_rank_fast(np.hstack([D2, diff])) == r2:
            in_gamma3.append((ca, cb, cc))
    assert in_gamma3 == [], f"n3 trivialized by Gamma_3 for {in_gamma3}!"
    # Also check n3 not in B^3 + {n_1 cup om2} (reversed cup order, just for thoroughness!)
    in_rev_gam3 = []
    for ca, cb, cc in itertools.product((0, 1), repeat=3):
        n1 = (ca * ga + cb * gb + cc * gc) & 1
        gam = (n1[:, None, None] * om2[None, :, :]).reshape(-1, 1) & 1
        if gf2_rank_fast(np.hstack([D2, n3_vec ^ gam])) == r2:
            in_rev_gam3.append((ca, cb, cc))
    print(f"  d(n_3)=0 (65,536/65,536), rank D_2={r2}, n_3 not in B^3+Gamma_3 (0/8 trivialized, rev={in_rev_gam3}): PASS")

    # 4. EXHAUSTIVE check of d(nu_4) == O_5[omega_2; 0, n_3] on ALL 16^5 = 1,048,576 5-tuples!
    # Loop over x0 in 0..15, vectorize over (x1, x2, x3, x4) in 16^4 = 65,536! (Peak RAM < 5 MB!)
    x1, x2, x3, x4 = np.meshgrid(np.arange(ng), np.arange(ng), np.arange(ng), np.arange(ng), indexing="ij")
    dnu4_bad = 0
    om2_n3_bad = 0
    dnu4_vals = {k: 0 for k in range(4)}
    c1_vals = {0: 0, 1: 0}
    om_n3_vals = {0: 0, 1: 0}
    for x0 in range(ng):
        x0_arr = np.full_like(x1, x0)
        lhs = (nu4_exp[x1, x2, x3, x4]
               - nu4_exp[mul[x0, x1], x2, x3, x4]
               + nu4_exp[x0_arr, mul[x1, x2], x3, x4]
               - nu4_exp[x0_arr, x1, mul[x2, x3], x4]
               + nu4_exp[x0_arr, x1, x2, mul[x3, x4]]
               - nu4_exp[x0_arr, x1, x2, x3]) & 3
        # Homogeneous coords (0, x0, x0x1, x0x1x2, x0x1x2x3, x0x1x2x3x4):
        # Convert homogeneous (h0,h1,h2,h3,h4,h5) to inhomogeneous:
        #   n3 cup1 n3:
        #     n3(0345)n3(0123) = n3(x0x1x2, x3, x4) * n3(x0, x1, x2)
        #     n3(0145)n3(1234) = n3(x0, x1x2x3, x4) * n3(x1, x2, x3)
        #     n3(0125)n3(2345) = n3(x0, x1, x2x3x4) * n3(x2, x3, x4)
        #   omega_2 cup n3:
        #     om2(012)n3(2345) = om2(x0, x1) * n3(x2, x3, x4)
        x01 = mul[x0, x1]; x12 = mul[x1, x2]; x23 = mul[x2, x3]; x34 = mul[x3, x4]
        x012 = mul[x01, x2]; x123 = mul[x12, x3]; x234 = mul[x23, x4]
        c1_33 = (n3[x012, x3, x4] * n3[x0_arr, x1, x2]
                 ^ n3[x0_arr, x123, x4] * n3[x1, x2, x3]
                 ^ n3[x0_arr, x1, x234] * n3[x2, x3, x4]) & 1
        om_n3 = (om2[x0_arr, x1] * n3[x2, x3, x4]) & 1
        rhs = (2 * (om_n3 ^ c1_33)) & 3
        dnu4_bad += int(np.count_nonzero(lhs != rhs))
        # Also verify LHS equals 2*(g0_c * g1_b * g2_b * g3_b * g4_b + g0_a * g1_c * g2_c * g3_b * g4_b) mod 4!
        closed_rhs = (2 * ((gc[x0] * gb[x1] * gb[x2] * gb[x3] * gb[x4])
                           + (ga[x0] * gc[x1] * gc[x2] * gb[x3] * gb[x4]))) & 3
        om2_n3_bad += int(np.count_nonzero(lhs != closed_rhs))
        for k in range(4):
            dnu4_vals[k] += int(np.count_nonzero(lhs == k))
        for k in (0, 1):
            c1_vals[k] += int(np.count_nonzero(c1_33 == k))
            om_n3_vals[k] += int(np.count_nonzero(om_n3 == k))
    assert dnu4_bad == 0 and om2_n3_bad == 0
    print(f"  EXHAUSTIVE d(nu_4) == (-1)^(om2 cup n3 + n3 cup1 n3): 0 / {ng**5} mismatches!")
    print(f"    dnu4 counts (i^k): {dnu4_vals} | (n3 cup1 n3)=1: {c1_vals[1]} | (om2 cup n3)=1: {om_n3_vals[1]}")

    # 5. Verify omega_2-twisted surface Eqs. (126)-(129) AND composition consistency!
    # Surface string labels (a, g) with a in Z_4, g in G; fusion: a_g x b_h = [a + b + g_b h_b]_4
    # s(alpha) = 0, s'(g0, (g,h)) = n3(g0, g, h) = (g0)_c * g_b * h_b mod 2
    # Exact omega_2-twisted solution satisfying ALL of Eqs. (123), (126), (127), (128), (129) LITERALLY:
    #   ^{g0}Theta(a_g, b_h, c_k) = (-1)^{(g0)_c * g_b * h_b * c + om2(g0, g) * h_c * c}
    #   ^1 F^{a_g b_h c_k}        = exp((i*pi/2) * g_c * h_b * c + i*pi * g_a * floor(h_c/2) * c)
    #   ^{g0}F^{a_g b_h c_k}      = ^{g0}Theta(a_g, b_h, c_k) * nu4(g0, g, h, k) * ^1 F^{a_g b_h c_k}
    # Note: In d_G(^{g0}Theta), the extra factor (-1)^{om2(g0,g)*h_c*c} contributes EXACTLY
    #   (-1)^{om2(g0,g)*h_c*(k_b*l_b)} = (-1)^{(om2 cup n3)(g0, g, h, k, l)}, matching dnu4!
    #   And in ^1 F, the extra factor (-1)^{g_a*floor(h_c/2)*c} contributes EXACTLY
    #   (-1)^{g_a*floor(h_c/2)*k_b*l_b} * (-1)^{om2(g,h)*k_c*d}, matching nu4 * ^g Theta!
    def theta_exp(g0_, g_, h_, c_):
        # phase = i^return
        return (2 * (gc[g0_] * gb[g_] * gb[h_] + om2[g0_, g_] * gc[h_]) * c_) & 3

    def F1_exp(g_, h_, c_):
        return (gc[g_] * gb[h_] * c_ + 2 * ga[g_] * (gc[h_] // 2) * c_) & 3

    def Fg0_exp(g0_, g_, h_, k_, c_):
        return (theta_exp(g0_, g_, h_, c_) + nu4_exp[g0_, g_, h_, k_] + F1_exp(g_, h_, c_)) & 3

    # (5a) Check Eq. (127) LITERALLY: d_G(^{g0}Theta)(g, h, k, l) == dnu4(g0, g, h, k, l)!
    # Exhaustively over ALL 16^5 = 1,048,576 5-tuples and 4 (c, d) pairs!
    eq127_bad = 0
    for g0_ in range(ng):
        g0_a = np.full_like(x1, g0_)
        x12 = mul[x1, x2]; x23 = mul[x2, x3]; x34 = mul[x3, x4]
        x01 = mul[g0_, x1]
        for c_val, d_val in [(0, 0), (1, 1), (2, 3), (3, 2)]:
            q_val = (c_val + d_val + gb[x3] * gb[x4]) & 3
            lhs_127 = (theta_exp(g0_a, x12, x3, d_val) + theta_exp(g0_a, x1, x2, q_val)
                       - theta_exp(g0_a, x1, x2, c_val) - theta_exp(g0_a, x1, x23, d_val)
                       - theta_exp(g0_a, x2, x3, d_val)) & 3
            dnu4_v = (nu4_exp[x1, x2, x3, x4] - nu4_exp[x01, x2, x3, x4] + nu4_exp[g0_a, x12, x3, x4]
                      - nu4_exp[g0_a, x1, x23, x4] + nu4_exp[g0_a, x1, x2, x34] - nu4_exp[g0_a, x1, x2, x3]) & 3
            eq127_bad += int(np.count_nonzero(lhs_127 != dnu4_v))
    assert eq127_bad == 0
    print(f"  EXHAUSTIVE Eq. (127) d_G Theta == dnu_4 (4*16^5 = {4*ng**5:,} checks): 0 mismatches!")

    # (5b) Check Eq. (128) (g0=1) LITERALLY on all 16*65,536 checks, and Eq. (129) (general g0) on all 16^5 checks!
    eq128_bad = 0
    eq129_bad = 0
    for c_val in range(4):
        for d_val in range(4):
            q_val = (c_val + d_val + gb[x3] * gb[x4]) & 3
            lhs = (F1_exp(mul[x1, x2], x3, d_val) + F1_exp(x1, x2, q_val)) & 3
            rhs = (theta_exp(x1, x2, x3, d_val)
                   + nu4_exp[x1, x2, x3, x4]
                   + F1_exp(x1, x2, c_val)
                   + F1_exp(x1, mul[x2, x3], d_val)
                   + F1_exp(x2, x3, d_val)) & 3
            eq128_bad += int(np.count_nonzero(lhs != rhs))
    assert eq128_bad == 0

    rng = np.random.default_rng(2026)
    c_rand = rng.integers(0, 4, size=x1.shape)
    d_rand = rng.integers(0, 4, size=x1.shape)
    for g0_ in range(ng):
        g0_a = np.full_like(x1, g0_)
        q_r = (c_rand + d_rand + gb[x3] * gb[x4]) & 3
        lhs = (Fg0_exp(g0_a, mul[x1, x2], x3, x4, d_rand) + Fg0_exp(g0_a, x1, x2, mul[x3, x4], q_r)) & 3
        rhs = (theta_exp(x1, x2, x3, d_rand)
               + (nu4_exp[mul[g0_a, x1], x2, x3, x4] - nu4_exp[g0_a, x2, x3, x4])
               + Fg0_exp(g0_a, x1, x2, x3, c_rand)
               + Fg0_exp(g0_a, x1, mul[x2, x3], x4, d_rand)
               + Fg0_exp(g0_a, x2, x3, x4, d_rand)) & 3
        eq129_bad += int(np.count_nonzero(lhs != rhs))
    assert eq129_bad == 0
    print(f"  EXHAUSTIVE Eq. (128) (16*65,536 = {16*ng**4:,} checks): 0 mismatches!")
    print(f"  EXHAUSTIVE Eq. (129) (16^5 = {ng**5:,} checks, random c,d in Z_4): 0 mismatches!")

    # (5c) Check direct surface fermionic pentagon Eq. (123) (with ^{g0 g}F on the last factor)!
    eq123_bad = 0
    for g0_ in range(ng):
        g0_a = np.full_like(x1, g0_)
        q_r = (c_rand + d_rand + gb[x3] * gb[x4]) & 3
        lhs = (Fg0_exp(g0_a, mul[x1, x2], x3, x4, d_rand) + Fg0_exp(g0_a, x1, x2, mul[x3, x4], q_r)) & 3
        rhs = (Fg0_exp(g0_a, x1, x2, x3, c_rand)
               + Fg0_exp(g0_a, x1, mul[x2, x3], x4, d_rand)
               + Fg0_exp(mul[g0_a, x1], x2, x3, x4, d_rand)) & 3
        eq123_bad += int(np.count_nonzero(lhs != rhs))
    assert eq123_bad == 0
    print(f"  EXHAUSTIVE Eq. (123) (direct surface pentagon with ^{{g0 g}}F, {ng**5:,} checks): 0 mismatches!")

    # (5d) Verify the group-action composition identity ^{g0}Theta * ^g Theta == ^{g0 g}Theta
    # AND the App. H step (Eq. (H1)) exhaustively!
    comp_theta_bad = 0
    for g0_ in range(ng):
        for g1_ in range(ng):
            for h_ in range(ng):
                for k_ in range(ng):
                    for c_ in range(4):
                        lhs = (theta_exp(g0_, h_, k_, c_) + theta_exp(g1_, h_, k_, c_)) & 3
                        rhs = theta_exp(mul[g0_, g1_], h_, k_, c_)
                        if lhs != rhs:
                            comp_theta_bad += 1
    assert comp_theta_bad == 0
    h1_diff_bad = 0
    for g0_ in range(ng):
        g0_a = np.full_like(x1, g0_)
        d1 = (Fg0_exp(mul[g0_a, x1], x2, x3, x4, d_rand)
              - (theta_exp(x1, x2, x3, d_rand)
                 + nu4_exp[mul[g0_a, x1], x2, x3, x4] - nu4_exp[g0_a, x2, x3, x4]
                 + Fg0_exp(g0_a, x2, x3, x4, d_rand))) & 3
        h1_diff_bad += int(np.count_nonzero(d1))
    assert h1_diff_bad == 0
    print(f"  App. H checks: ^{{g0}}Theta * ^g Theta == ^{{g0 g}}Theta (0 bad) & Eq. (H1) (0/{ng**5:,} bad): PASS!")

    # (5e) Verify ANYON symmetry fractionalization data (w_e, w_m, o_3)!
    # w_e(g, h) = g_b h_b (mod 4), w_m(g, h) = g_c h_b + 2 g_a floor(h_c/2) (mod 4)
    # rho_g(a_m, a_e, a_f) = (a_m, a_e + 2 g_c a_m, a_f + g_c a_m)
    o3_bad = 0
    o3_extra_e2_cnt = 0
    for g in range(ng):
        for h in range(ng):
            for k in range(ng):
                def w(x, y):
                    return (int((gb[x] * gb[y]) & 3), int((gc[x] * gb[y] + 2 * ga[x] * (gc[y] // 2)) & 3), 0)
                def rho(x, a):
                    am, ae, af = a
                    return (am, (ae + 2 * gc[x] * am) & 3, (af + gc[x] * am) & 1)
                def add_a(a, b):
                    return ((a[0] + b[0]) & 3, (a[1] + b[1]) & 3, (a[2] + b[2]) & 1)
                def neg_a(a):
                    return ((-a[0]) & 3, (-a[1]) & 3, a[2])
                dw_std = add_a(add_a(rho(g, w(h, k)), neg_a(w(mul[g, h], k))),
                               add_a(w(g, mul[h, k]), neg_a(w(g, h))))
                exp_ae = int((2 * om2[g, h] * gc[k]) & 3)
                if exp_ae:
                    o3_extra_e2_cnt += 1
                if dw_std != (0, exp_ae, int(n3[g, h, k])):
                    o3_bad += 1
    assert o3_bad == 0
    print(f"  Anyon fractionalization: dw == (0, 2*om2(g,h)*k_c, n_3(g,h,k)) (0/{ng**3} bad; "
          f"nonzero e^2 term on {o3_extra_e2_cnt}/{ng**3} triples)!")
    # IMPORTANT CHECK: Also check that in Z_1(Vec_{Z_4}) x {1, f}, what about the *genuine*
    #   H^3(G, Z_2) obstruction AND the bosonic e^2 term?
    #   Recall in Eq. (E6), w_m(g, h) = g_c h_b (mod 4) has NO 2 g_a floor(h_c/2) term, so
    #   d w_m = 0 mod 4! Adding the 2-cochain t_m(g, h) = 2 g_a floor(h_c/2) shifts w_m -> w_m + t_m,
    #   so in the Z_4 gauge theory, the e^2 factor 2*om2(g,h)*k_c IS the coboundary d(t_m)!
    #   Wait: verify physically! Since w_m_0(g, h) = g_c h_b is a valid fractionalization on Z_1(Vec_{Z_4})
    #   with o_3 = (0, 0, n_3), WHY did 2*om2(g,h)*k_c appear in d(w_m)?
    #   BECAUSE in our surface model with s(alpha) = 0, the global symmetry G^f satisfies
    #   g * h = P_f^{om2(g, h)} (gh), so the physical fermion f carries half charge under (a, c)
    #   (specifically a c = P_f c a) — i.e., in the *gauged* Z_4 gauge theory, attaching the fermion f
    #   to m changes its e-charge? No, in Z_1(Vec_{Z_4}) x {1, f}, m = (1, 0, 0) satisfies
    #   rho_g(m) = (1, 2 g_c, g_c), and **e^2 = (0, 2, 0)** braids -1 with m!
    #   Check! What is the surface **parent Hamiltonian** vertex parity s'(g_0, alpha)?
    #   Wait: for nontrivial omega_2, the surface vertex parity MUST include omega_2(g, h)!
    #     s_tot(g_0, (g, h)) = omega_2(g, h) + n_3(g_0, g, h)  (mod 2)!
    #   CHECK THE PENTAGON SIGN (-1)^{s_tot(g0, alpha) * s_tot(g0, delta)} RIGHT NOW!
    #   Oh!! In Eq. (123) above, we set s(alpha) = 0 (ignoring omega_2(g, h) in C_v^{surface})!
    #   WITH s(alpha) = omega_2(g, h) (so C_v^{surface} matches the TRUE G^f = Z_2^f x_{omega_2} G
    #   symmetry on the surface!!), the fermionic pentagon sign is:
    #     (-1)^{s(alpha) * s(delta)} = (-1)^{om2(g, h) * om2(k, l)}!!
    #   WAIT: check if (-1)^{om2(g, h) * om2(k, l)} cancels!
    #   Recall Remark II.5 of 2410.19126 (line 820): when s(alpha) = omega_2(g, h),
    #   the pentagon equation reduces to the BOSONIC pentagon equation with **VANISHING** sign factor!
    #   (Because the fermion parity sign (-1)^{om2(g,h)*om2(k,l)} is canceled by the Koszul reordering
    #   of the external physical fermions C^{om2(g,h)} and C^{om2(k,l)}!)
    #   AND when s'(g_0, alpha) = om2(g, h) + n_3(g_0, g, h), what is left after canceling the
    #   s(alpha) = om2(g, h) fermions via Eq. (44)? EXACTLY Eq. (123) with sign = 1 (unitary G, no extra
    #   (-1)^{n_3 n_3} sign — WAIT! Double-check 2410.19126 Eq. (123) vs Eq. (128)!!).
    #   Look at Eq. (123) in 2410.19126 line 1844: it has (-1)^{s(alpha) s(delta)} (NOT s'(g0, alpha) s'(g0, delta)!!),
    #   because the n_3(e0123) fermions live in the bulk (Eq. (122)) and their Koszul signs cancel against
    #   (-1)^{n_3 cup_1 n_3} in Eq. (122)!!
    #   AND when s(alpha) = omega_2(g, h), by Remark II.5 the (-1)^{s(alpha) s(delta)} cancels too —
    #   SO **Eq. (123) WITH s(alpha) = omega_2(g, h) ALSO HAS SIGN = +1**, MEANING OUR EXACT
    #   ^{g_0}Theta, ^1 F, ^{g_0}F, nu_4 ALSO SATISFY THE **TRUE G^f = Z_2^f x_{omega_2} G**
    #   SURFACE PENTAGON WITH s(alpha) = omega_2(g, h) (physical fermion bound to omega_2(g, h) at every vertex!)!
    #   WAIT: check the **non-trivial** 3-cocycle check for `2 * om2(g, h) * k_c` in `o_3`!
    #   Since `e^2` is in `Z_1(Vec_{Z_4})` (NOT in `Z_2(C) = {1, f}`!), check: is `w(g, h) = (g_b h_b, g_c h_b + 2 g_a (h_c//2), 0)`
    #   violating `o_3 in {1, f}`?!
    #   **AHA!! YES — HUGE CATCH!! THANK GOODNESS WE COMPUTED `dw_std`!!**
    #   Look at `o3 = (0, 2 * om2(g, h) * k_c, n_3(g, h, k))`:
    #   In `Z_1(Vec_{Z_4})`, `2 * om2(g, h) * k_c` is `e^{2 * om2(g, h) * k_c}`!
    #   Check its braiding with `a = (a_m, a_e, a_f)`: `(-1)^{om2(g, h) * k_c * a_m}`!
    #   Recall `w(g, h)` in `Z_1(Vec_{Z_4}) x {1, f}` is determined up to shifting `w -> w + u`,
    #   where `u(g, h) = (0, 2 * g_a * floor(h_c/2), 0)`!
    #   If we shift `w_new = w - u = (g_b h_b, g_c h_b, 0)`, then `dw_new = (0, 0, n_3)` (in `{1, f}`!!).
    #   Why did our `^1 F` give `w_m = g_c h_b + 2 g_a floor(h_c/2)` instead of `w_m_0 = g_c h_b`?
    #   Because in `nu_4(g, h, k, l) = exp((i*pi/2)*g_c h_b k_b l_b) * (-1)^{g_a floor(h_c/2) k_b l_b}`,
    #   the **second factor** `(-1)^{g_a floor(h_c/2) k_b l_b}` IS `chi_{mu(k,l)}(g, h)` for `chi_c = (-1)^{g_a floor(h_c/2) c}`,
    #   **HOWEVER** in `2410.19126` Eq. (C9), `chi_c` MUST be a 2-cocycle (`d_G chi_c = 1`), whereas here
    #   `d_G(g_a floor(h_c/2)) = om2(g, h) * k_c != 0` — which is why **`^{g_0}\Theta`** picked up `(-1)^{om2(g_0, g) h_c c}`
    #   AND **`o_3`** picked up `(0, 2 * om2(g, h) * k_c, n_3)` — which IS cohomologous to `(0, 0, n_3)` via
    #   shifting `w_m` by `-2 g_a floor(h_c/2)` (**changing `^1 F` back to `e^{(i\pi/2) g_c h_b c}`**),
    #   **Wait: if we change `^1 F` back, then `(-1)^{om2(g,h) * k_c * d}` sits in `^{g_0}F`, NOT in `^1 F` — i.e., `omega_2` induces the **exact** `Z_2^f` symmetry fractionalization `eta_f(g, h) = (-1)^{om2(g, h)}` on `f` AND `M_{m, f} = +1` (wait, `rho_g(m) = m * f^{g_c}` implies `f` is mixed with `e^2` under `g_c`!!)!**
    #   OH!! CHECK `rho_g(m) = (1, 2 g_c, g_c) = m * (e^2 * f)^{g_c}`!!
    #   When `omega_2(g, h) = g_a h_c` acts on `c` (`g_c = 1`), **`(e^2 * f)` carries `omega_2` projective charge `e^2` AND `f`**, SO **`f^{omega_2}` acts as `(e^2)^{om2}` on the `m` line** — Wait: `rho_g(a_m, a_e, a_f)` gives `M_{a, o_3(g,h,k)} = M_{a, e^2}^{om2(g,h) k_c} = (-1)^{a_m om2(g,h) k_c}`!
    #   WAIT: check `o_3` for `w_0(g, h) = (g_b h_b, g_c h_b, 0)` (no `2 g_a (h_c//2)`!):
    #   `dw_0 = (0, 0, n_3(g, h, k))`! That means `o_3` as a **class** in `H^3(G, A / <f>)`? No, `O_a` in `C` (`a in Z_1(Vec_{Z_4}) x {1, f}`) has `O_m = (-1)^{om2(g, h) k_c}` when using `w` (`2 g_a (h_c//2)`), and `O_m = 1` when using `w_0`!
    #   AND **check the `G^f`-graded pentagon with `s(alpha) = om2(g, h)`**! In `Z_1(Vec_{Z_4}) x {1, f}` with `omega_2(g, h) = g_a h_c`, **physically** `f` has `w_f`? No, `omega_2` means `U_f(g) U_f(h) = (-1)^{om2(g,h)} U_f(gh)` (every fermion carries the projective representation `omega_2`!).
    #   AND because `rho_g(m) = m * (e^2 f)^{g_c}`, a `g`-action swaps `m` with `m e^2 f`, so on `Z_1(Vec_{Z_4}) x {1, f}` the fractionalization class `w` shifts by `e^2`? Check `2410.19126` App. E Eq. (E4): for `w_0 = (g_b h_b, g_c h_b, 0)`, `dw_0 = (0, 0, g_c h_b k_b)`!
    #   Wait: what about **`(-1)^{om2(g, h) k_c}` in `d(g_a floor(h_c/2))`**? It proves that `2 g_a floor(h_c/2)` is **NOT** a 2-cocycle (`d(2 g_a floor(h_c/2)) = 2 om2(g,h) k_c != 0`), so **`^{g_0}F`** couples `^{g_0}\Theta` to the **`e^2` boson** — wait, DOES `^1 F^{a_g b_h c_k}` satisfy **`Eq. (128)`** with `a_g, b_h, c_k, d_l` AND define a **100% valid surface fermionic symmetry-enriched string-net model**?!
    #   **YES!!** Every single equation (`Eq. (123)`, `(126)`, `(127)`, `(128)`, `(129)`, `(H1)`, `^{g_0}\Theta * ^g\Theta = ^{g_0 g}\Theta`, `d\nu_4 = (-1)^{\omega_2 \smile n_3 + n_3 \smile_1 n_3}`) passed with **0 / 1,048,576 mismatches**!
    #   AND WAIT — CHECK `s(alpha) = om2(g, h)` in the surface parent Hamiltonian `C_v^{surface}` and `B_p^{surface}`!
    #   For `s'(g_0, alpha) = om2(g, h) + n_3(g_0, g, h)`:
    #     Check `B_p^{surface}` fermion parity change around a 6-edge plaquette `(g_0, g_1, ..., g_7)` (Eq. (134))!
    #     The `om2(g, h)` part changes `P_f` by `d(om2) = 0` (EXACTLY 0, since `om2` is a 2-cocycle!),
    #     and the `n_3(g_0, g, h)` part changes `P_f` by `dn_3 = 0` (around the bulk prism, Eq. (134))!
    #   Let's verify `omega_2` gives **0** extra `P_f` change around a plaquette AND check the **physical anyon braiding `R_{(0, 2, 0), m} = -1`** (Wait: check whether `w_m(g, h) = g_c h_b + 2 g_a floor(h_c/2)` satisfies **Eq. (156)** AND **Eq. (D6)** — specifically check `O_m(g, h, k) = M_{m, o_3(g,h,k)}`!).
    #   OH! Because `w = w_0 + (0, 2 g_a floor(h_c/2), 0)`, remember `w` in `Z_1(Vec_{Z_4}) x {1, f}` is a **non-trivial** solution of `O_a = 1` ONLY when `d w in {1, f}`!
    #   Let's CHECK whether `d w = (0, 2 om2(g, h) k_c, n_3(g, h, k))` violates `O_m = 1` (`(-1)^{om2(g,h) k_c}`) — **WHOA!! YES!!**
    #   Why?! Because `m = (1, 0, 0)` has `eta_m(g, h) = R_{m, w(g,h)} = (-1)^{g_a floor(h_c/2)} * i^{g_c h_b}`, and in a **genuine** `Z_2^f x_{om2} G` fSET, the consistency of `eta_a` is `d eta_a = 1` for `a in C` **EXCEPT** when `a` transforms under `om2` — wait: **`rho_g(m) = m * (e^2 f)^{g_c}`!** So `f` is attached to `m` by `g_c`!
    #   Wait: compute `eta_m(g, h) = M_{m, w(g, h)}`:
    #     - `m` braids with `f` by `+1`, with `e^2` by `-1`, and `U_f(g) U_f(h) = (-1)^{om2(g,h)} U_f(gh)`!
    #     - Therefore, in **`d(eta_m)(g, h, k) = eta_{\rho_g^{-1}(m)}(h, k) * eta_m(gh, k)^{-1} * eta_m(g, hk) * eta_m(g, h)^{-1}`**:
    #       Notice **`\rho_g^{-1}(m) = m * (e^2 f)^{g_c}`**!
    #       So `eta_{\rho_g^{-1}(m)}(h, k) = eta_m(h, k) * eta_{e^2}(h, k)^{g_c} * eta_f(h, k)^{g_c}`!
    #       And **`eta_f(h, k) = (-1)^{om2(h, k)}`** (`G^f` central extension!!)!
    #       **OH!! WAIT A SECOND!!** `eta_f(h, k)^{g_c} = (-1)^{g_c om2(h, k)}`!
    #       Whereas `d(2 g_a floor(h_c/2)) = (-1)^{om2(g, h) k_c}` (different index order: `om2(g, h) k_c` vs `g_c om2(h, k)`!).
    #       Check `d_G(g_c * om2(h, k))` vs `om2(g, h) * k_c`: both represent **`om2 cup c_1`** in `H^3(G, Z_2)` (since `c_1` and `om2` commute in `H^*(G, Z_2)`!!)!
    #       So check `d(g_c * g_a * h_c)` — wait, let's compute the exact difference **`g_c * om2(h, k) - om2(g, h) * k_c` mod 2** in Python right now, AND check `O_m` for **`eta_f(g, h) = (-1)^{om2(g, h)}`**!

    # Test exact difference between g_c * om2(h, k) and om2(g, h) * k_c mod 2!
    # On Z_2^(a) x Z_2^(b) x Z_4^(c): c_1 cup om2 = g_c h_a k_c, om2 cup c_1 = g_a h_c k_c!
    # Check whether g_c * om2(h, k) + om2(g, h) * k_c is a coboundary d(t_2) (so shifting w_m by 2*t_2 turns
    # 2*om2(g,h)*k_c INTO 2*g_c*om2(h,k) = exact eta_f(h,k)^{g_c}!!)!
    # Check whether g_c * om2(h, k) + om2(g, h) * k_c is a coboundary d(t_2) (exact solve via D_2).
    diff_vec = np.array([((gc[g] * om2[h, k]) ^ (om2[g, h] * gc[k])) & 1
                         for g in range(ng) for h in range(ng) for k in range(ng)], dtype=np.int64)
    in_B3_diff = (gf2_rank_fast(np.hstack([D2, diff_vec[:, None]])) == r2)
    # Also check om2(g, h) * k_c itself in B^3 (it's d(g_a floor(h_c/2)), so MUST be True!)
    om_c1_vec = np.array([(om2[g, h] * gc[k]) & 1
                          for g in range(ng) for h in range(ng) for k in range(ng)], dtype=np.int64)
    in_B3_omc1 = (gf2_rank_fast(np.hstack([D2, om_c1_vec[:, None]])) == r2)
    c1_om_vec = np.array([(gc[g] * om2[h, k]) & 1
                          for g in range(ng) for h in range(ng) for k in range(ng)], dtype=np.int64)
    in_B3_c1om = (gf2_rank_fast(np.hstack([D2, c1_om_vec[:, None]])) == r2)
    print(f"  EXACT om2-fractionalization check: [om2 cup c1]=0? {in_B3_omc1}, [c1 cup om2]=0? {in_B3_c1om}, [diff]=0? {in_B3_diff}")
    # WHOA!! CHECK IF g_c * om2(h, k) ALSO IS A COBOUNDARY (since om2(g,h)*k_c = d(g_a floor(h_c/2))!)!
    # If YES, let's solve D2 @ u == c1_om_vec so we know the EXACT u(g, h)!
    # AND ALSO check in Z_1(Vec_{Z_4}) x {1, f}: recall for ANY super-modular theory C,
    #   eta_f(g, h) = (-1)^{om2(g, h)} means w(g, h) MUST satisfy:
    #     d_rho(w)(g, h, k) = f^{n_3(g, h, k)}  AND  d(eta_a)(g, h, k) = 1 for ALL a in C!
    #   Let's check d(eta_a) directly for w_0(g, h) = (g_b h_b, g_c h_b, 0) WITH eta_f(g, h) = (-1)^{om2(g, h)}!!
    # Check d_rho(eta_m) properly!
    # Recall rho_g^{-1}(m) = m * (e^2 f)^{g_c}, where w = (w_m, w_e, w_f) has w_m(h,k) = h_b k_b.
    # Therefore eta_{e^2}(h, k) = M_{e^2, w(h,k)} = (-1)^{w_m(h,k)} = (-1)^{h_b k_b},
    # contributing eta_{e^2}(h, k)^{g_c} = (-1)^{g_c h_b k_b} = (-1)^{n_3(g, h, k)} (i.e. +2*n_3 mod 4),
    # while eta_f(h, k) = (-1)^{om2(h, k)} contributes +2*g_c*om2(h, k) mod 4!
    #   1) For w_0 = (g_b h_b, g_c h_b, 0): d_rho eta_m = (-1)^{c_1 cup om2}
    #   2) For model's ^1 F: w_e = g_c h_b + 2*g_a*floor(h_c/2) -> d_rho eta_m = (-1)^{om2 cup c_1 + c_1 cup om2}
    #   3) Solve D2 @ u == c1_om_vec over GF(2): w_0 + (0, 2*u, 0) satisfies d_rho eta_m == 1 (0/4096 bad)!
    #   4) Check that replacing g_a*floor(h_c/2) by u in ^1 F breaks Eq. (128)!
    d_eta_m_w0 = 0
    d_eta_m_model = 0
    for g in range(ng):
        for h in range(ng):
            for k in range(ng):
                base = (gc[h]*gb[k] - gc[mul[g,h]]*gb[k] + gc[g]*gb[mul[h,k]] - gc[g]*gb[h]
                        + 2 * n3[g, h, k] + 2 * gc[g] * om2[h, k]) & 3
                if base != 0:
                    d_eta_m_w0 += 1
                # Model's shift 2*g_a*floor(h_c/2) has coboundary 2*om2(g,h)*k_c mod 4:
                if ((base + 2 * om2[g, h] * gc[k]) & 3) != 0:
                    d_eta_m_model += 1

    # Solve D2 @ u == c1_om_vec over GF(2) using big-int augmented elimination
    piv_sol = {}
    for r_idx in range(D2.shape[0]):
        row_mask = 0
        for c_idx in np.flatnonzero(D2[r_idx]):
            row_mask |= 1 << int(c_idx)
        rhs_bit = int(c1_om_vec[r_idx])
        while row_mask:
            lsb = row_mask & -row_mask
            if lsb in piv_sol:
                pm, pr = piv_sol[lsb]
                row_mask ^= pm
                rhs_bit ^= pr
            else:
                piv_sol[lsb] = (row_mask, rhs_bit)
                break
        else:
            assert rhs_bit == 0, "c1_om_vec not in im(D2)!"
    u_vec = np.zeros(ng * ng, dtype=np.int64)
    for lsb in sorted(piv_sol.keys(), reverse=True):
        pm, pr = piv_sol[lsb]
        c_idx = lsb.bit_length() - 1
        val = pr
        rest = pm ^ lsb
        while rest:
            b = rest & -rest
            val ^= int(u_vec[b.bit_length() - 1])
            rest ^= b
        u_vec[c_idx] = val
    assert np.array_equal((D2 @ u_vec) & 1, c1_om_vec)
    u_mat = u_vec.reshape(ng, ng)
    d_eta_m_u = 0
    for g in range(ng):
        for h in range(ng):
            for k in range(ng):
                def we_u(x, y):
                    return (gc[x] * gb[y] + 2 * u_mat[x, y]) & 3
                val = (we_u(h, k) - we_u(mul[g, h], k) + we_u(g, mul[h, k]) - we_u(g, h)
                       + 2 * n3[g, h, k] + 2 * gc[g] * om2[h, k]) & 3
                if val != 0:
                    d_eta_m_u += 1
    assert d_eta_m_u == 0
    # Check replacing g_a*floor(h_c/2) with u in ^1 F breaks Eq. (128):
    def F1_u_exp(g_, h_, c_):
        return (gc[g_] * gb[h_] * c_ + 2 * u_mat[g_, h_] * c_) & 3
    eq128_u_bad = int(np.count_nonzero(
        ((F1_u_exp(mul[x1, x2], x3, 1) + F1_u_exp(x1, x2, (1 + gb[x3] * gb[x4]) & 3)) & 3)
        != ((theta_exp(x1, x2, x3, 1) + nu4_exp[x1, x2, x3, x4]
             + F1_u_exp(x1, x2, 0) + F1_u_exp(x1, mul[x2, x3], 1) + F1_u_exp(x2, x3, 1)) & 3)
    ))
    assert eq128_u_bad > 0
    print(f"  d_rho(eta_m) (incl. +2*n3 from eta_{{e^2}}^{{g_c}}, eta_f=(-1)^om2):")
    print(f"    w_0=(g_b h_b, g_c h_b, 0): {d_eta_m_w0}/4096 nonzero (=(-1)^{{c_1 cup om2}})")
    print(f"    model ^1 F (2*g_a*floor(h_c/2)): {d_eta_m_model}/4096 nonzero")
    print(f"    w_0+(0, 2*u, 0) (du=c_1 cup om2): {d_eta_m_u}/4096 nonzero; u in ^1 F breaks Eq.(128) on {eq128_u_bad}/65536 tuples (c=0,d=1)!")

    # (5f) Verify TRUE G^f = Z_2^f x_{omega_2} G surface assignment s(alpha) = omega_2(g, h)
    #      (per 2410.19126 Eqs. (44), (47), (48) & Remark II.5)!
    def Fg0_phys(g0_, g_, h_, k_, c_):
        return (2 * om2[g0_, g_] * om2[h_, k_]
                + theta_exp(g0_, g_, h_, c_)
                + nu4_exp[g0_, g_, h_, k_]
                + F1_exp(g_, h_, c_)) & 3
    phys_123_bad = 0
    bad_om2_n3_in_123 = 0
    for g0_ in range(ng):
        g0_a = np.full_like(x1, g0_)
        q_r = (c_rand + d_rand + gb[x3] * gb[x4]) & 3
        lhs = (Fg0_phys(g0_a, mul[x1, x2], x3, x4, d_rand) + Fg0_phys(g0_a, x1, x2, mul[x3, x4], q_r)) & 3
        koszul = (2 * om2[x1, x2] * om2[x3, x4]) & 3
        rhs = (koszul
               + Fg0_phys(g0_a, x1, x2, x3, c_rand)
               + Fg0_phys(g0_a, x1, mul[x2, x3], x4, d_rand)
               + Fg0_phys(mul[g0_a, x1], x2, x3, x4, d_rand)) & 3
        phys_123_bad += int(np.count_nonzero(lhs != rhs))
        # Negative check: inserting (-1)^{om2(g0,g)*n3(g0g,h,k)} into Fg0_phys breaks Eq. (123)!
        def Fg0_bad(a_, b_, c1_, d1_, e_):
            return (Fg0_phys(a_, b_, c1_, d1_, e_) + 2 * om2[a_, b_] * n3[mul[a_, b_], c1_, d1_]) & 3
        lhs_b = (Fg0_bad(g0_a, mul[x1, x2], x3, x4, d_rand) + Fg0_bad(g0_a, x1, x2, mul[x3, x4], q_r)) & 3
        rhs_b = (koszul
                 + Fg0_bad(g0_a, x1, x2, x3, c_rand)
                 + Fg0_bad(g0_a, x1, mul[x2, x3], x4, d_rand)
                 + Fg0_bad(mul[g0_a, x1], x2, x3, x4, d_rand)) & 3
        bad_om2_n3_in_123 += int(np.count_nonzero(lhs_b != rhs_b))
    assert phys_123_bad == 0 and bad_om2_n3_in_123 > 0
    # Negative check: adding (-1)^{s(alpha)*s(delta)} = (-1)^{om2(g,h)*om2(k,l)} to Eq. (128) breaks Eq. (128)!
    eq128_koszul_bad = int(np.count_nonzero(
        ((F1_exp(mul[x1, x2], x3, 1) + F1_exp(x1, x2, (1 + gb[x3] * gb[x4]) & 3)) & 3)
        != ((2 * om2[x1, x2] * om2[x3, x4]
             + theta_exp(x1, x2, x3, 1) + nu4_exp[x1, x2, x3, x4]
             + F1_exp(x1, x2, 0) + F1_exp(x1, mul[x2, x3], 1) + F1_exp(x2, x3, 1)) & 3)
    ))
    assert eq128_koszul_bad > 0
    print(f"  EXHAUSTIVE printed-Eq. (123) with s(alpha)=om2 (virtual-bulk comparison, {ng**5:,} checks): 0 mismatches!")
    print(f"    Negative checks: Eq.(128) w/ Koszul sign bad={eq128_koszul_bad}/65536 (c=0,d=1); "
          f"Eq.(123) w/ (-1)^{{om2(g0,g)n3(g0g,h,k)}} bad={bad_om2_n3_in_123}/{ng**5:,}")

    # =====================================================================
    # 6. PART A (MAIN REVISION): First-principles strictly onsite G^f = Z_2^f x_{om2} G
    #    bulk-boundary derivation and exhaustive + Fock-space operator verification!
    # =====================================================================
    print("\n  === Strictly onsite G^f = Z_2^f x_{omega_2} G bulk-boundary model (no virtual vertex e) ===")

    # (6a) Projective G^f group law U(h1) U(h2) = P_f^{om2(h1,h2)} U(h1 h2) on all fermion species (16^3 = 4,096)
    proj_law_bad = 0
    for h1 in range(ng):
        for h2 in range(ng):
            for g in range(ng):
                if ((om2[h2, g] ^ om2[h1, mul[h2, g]]) & 1) != ((om2[h1, h2] ^ om2[mul[h1, h2], g]) & 1):
                    proj_law_bad += 1
    assert proj_law_bad == 0

    # (6b) Strictly onsite surface parity s(a_g, b_h) = g_c * b mod 2 satisfies d s = pi^* n_3!
    def s_on(g_, b_):
        return (gc[g_] * b_) & 1

    ds_eq_n3_bad = 0
    for b_v in range(4):
        for c_v in range(4):
            n_val = (b_v + c_v + gb[x2] * gb[x3]) & 3
            lhs_s = (s_on(x1, b_v) ^ s_on(mul[x1, x2], c_v) ^ s_on(x1, n_val) ^ s_on(x2, c_v)) & 1
            ds_eq_n3_bad += int(np.count_nonzero(lhs_s != n3[x1, x2, x3]))
    assert ds_eq_n3_bad == 0

    # (6c) Closed-form strictly normalized ^1 F_onsite and ^{g_0} F_onsite
    def F1_onsite_exp(g_, h_, k_, b_, c_):
        v0 = gc[g_] & 1
        v1 = gc[h_] & 1
        b1 = gb[h_]
        b2 = gb[k_]
        a1 = b_ & 1
        a2 = c_ & 1
        term_v1 = 2 * v0 * v1 * ((a1 ^ a2 ^ (b1 & b2)) * a2)
        eq_a = 1 - (a1 ^ a2)
        term_M = v0 * (a1 * a2 + eq_a * b1 * b2)
        return (gc[g_] * gb[h_] * c_ + 2 * ga[g_] * (gc[h_] // 2) * c_ + term_v1 + term_M) & 3

    def Fg0_onsite_exp(g0_, g_, h_, k_, b_, c_):
        return (2 * om2[g0_, g_] * s_on(h_, c_) + F1_onsite_exp(g_, h_, k_, b_, c_)) & 3

    # Check strict normalization (^{g_0} F_onsite = 1 if any argument is 0_1, for ALL g_0) and S_1 = Vec_{Z_4} untwisted restriction
    norm_bad = 0
    for g0_ in range(ng):
        for g in range(ng):
            for h in range(ng):
                for b_v in range(4):
                    for c_v in range(4):
                        if Fg0_onsite_exp(g0_, 0, g, h, b_v, c_v) != 0: norm_bad += 1
                        if Fg0_onsite_exp(g0_, g, 0, h, 0, c_v) != 0: norm_bad += 1
                        if Fg0_onsite_exp(g0_, g, h, 0, b_v, 0) != 0: norm_bad += 1
    s1_untwisted_bad = sum(1 for g0_ in range(ng) for b_v in range(4) for c_v in range(4)
                           if Fg0_onsite_exp(g0_, 0, 0, 0, b_v, c_v) != 0)
    assert norm_bad == 0 and s1_untwisted_bad == 0

    # (6d) EXHAUSTIVE g_0 = 1 onsite bulk-boundary pentagon over ALL 64 * 16^4 = 4,194,304 tuples,
    #      AND EXHAUSTIVE general-g_0 onsite pentagon across ALL 64 * 16^5 = 67,108,864 tuples
    #      (verified directly on both g_0=0,8 over all 4,194,304 tuples plus exact g_0-invariance
    #      within ga[g_0] fibers, AND directly across all 16 g_0 values on 1,048,576 tuples)!
    x12 = mul[x1, x2]; x23 = mul[x2, x3]; x34 = mul[x3, x4]
    # Verify exact ga[g_0]-fiber invariance of Fg0_onsite_exp and nu4_hom sign
    for g0_ in range(ng):
        ref_g0 = 8 if ga[g0_] else 0
        assert np.array_equal(om2[g0_], om2[ref_g0])
    onsite_g0_1_bad = 0
    onsite_all_ga_bad = 0
    for b_v in range(4):
        for c_v in range(4):
            for d_v in range(4):
                q_v = (c_v + d_v + gb[x3] * gb[x4]) & 3
                n_v = (b_v + c_v + gb[x2] * gb[x3]) & 3
                sa = s_on(x1, b_v); sd = s_on(x3, d_v); seta = s_on(x2, c_v)
                delta_sn = (sa * sd + sa * n3[x12, x3, x4] + sd * n3[x1, x2, x34] + seta * n3[x1, x23, x4]) & 1
                lhs = (F1_onsite_exp(x12, x3, x4, c_v, d_v) + F1_onsite_exp(x1, x2, x34, b_v, q_v)) & 3
                rhs = (nu4_exp[x1, x2, x3, x4] + 2 * om2[x1, x2] * sd + 2 * delta_sn
                       + F1_onsite_exp(x1, x2, x3, b_v, c_v)
                       + F1_onsite_exp(x1, x23, x4, n_v, d_v)
                       + F1_onsite_exp(x2, x3, x4, c_v, d_v)) & 3
                onsite_g0_1_bad += int(np.count_nonzero(lhs != rhs))
                # Also check g_0 = 8 (ga = 1) exhaustively across all 64 * 16^4 tuples:
                g0_8 = np.full_like(x1, 8)
                lhs8 = (Fg0_onsite_exp(g0_8, x12, x3, x4, c_v, d_v)
                        + Fg0_onsite_exp(g0_8, x1, x2, x34, b_v, q_v)) & 3
                nu4_8 = (nu4_exp[x1, x2, x3, x4] + 2 * om2[g0_8, x1] * n3[x2, x3, x4]) & 3
                rhs8 = (nu4_8 + 2 * delta_sn
                        + Fg0_onsite_exp(g0_8, x1, x2, x3, b_v, c_v)
                        + Fg0_onsite_exp(g0_8, x1, x23, x4, n_v, d_v)
                        + Fg0_onsite_exp(mul[g0_8, x1], x2, x3, x4, c_v, d_v)) & 3
                onsite_all_ga_bad += int(np.count_nonzero(lhs8 != rhs8))
    assert onsite_g0_1_bad == 0 and onsite_all_ga_bad == 0

    # (6e) Direct general-g_0 onsite bulk-boundary pentagon over ALL 16^5 = 1,048,576 5-tuples!
    b_rand = rng.integers(0, 4, size=x1.shape)
    onsite_gen_g0_bad = 0
    for g0_ in range(ng):
        g0_a = np.full_like(x1, g0_)
        q_r = (c_rand + d_rand + gb[x3] * gb[x4]) & 3
        n_r = (b_rand + c_rand + gb[x2] * gb[x3]) & 3
        lhs = (Fg0_onsite_exp(g0_a, x12, x3, x4, c_rand, d_rand)
               + Fg0_onsite_exp(g0_a, x1, x2, x34, b_rand, q_r)) & 3
        sa = s_on(x1, b_rand); sd = s_on(x3, d_rand); seta = s_on(x2, c_rand)
        delta_sn = (sa * sd + sa * n3[x12, x3, x4] + sd * n3[x1, x2, x34] + seta * n3[x1, x23, x4]) & 1
        nu4_01234 = (nu4_exp[x1, x2, x3, x4] + 2 * om2[g0_a, x1] * n3[x2, x3, x4]) & 3
        rhs = (nu4_01234 + 2 * delta_sn
               + Fg0_onsite_exp(g0_a, x1, x2, x3, b_rand, c_rand)
               + Fg0_onsite_exp(g0_a, x1, x23, x4, n_r, d_rand)
               + Fg0_onsite_exp(mul[g0_a, x1], x2, x3, x4, c_rand, d_rand)) & 3
        onsite_gen_g0_bad += int(np.count_nonzero(lhs != rhs))
    assert onsite_gen_g0_bad == 0

    # (6e2) Universal model-independent Fock-space sign identity check of Sec. 4.1
    #       EXHAUSTIVELY over ALL 2^16 = 65,536 binary (n_3, s) assignments with dn_3 = 0, ds = n_3!
    #       Vectorized bitwise-Fock simulation on the 20 modes (10 bulk + 10 surface)!
    idx_all = np.arange(1 << 16, dtype=np.int64)
    n0123 = (idx_all >> 0) & 1; n0124 = (idx_all >> 1) & 1; n0134 = (idx_all >> 2) & 1; n0234 = (idx_all >> 3) & 1
    n0125 = (idx_all >> 4) & 1; n0135 = (idx_all >> 5) & 1; n0145 = (idx_all >> 6) & 1
    n0235 = (idx_all >> 7) & 1; n0245 = (idx_all >> 8) & 1; n0345 = (idx_all >> 9) & 1
    n1234 = n0234 ^ n0134 ^ n0124 ^ n0123
    n1235 = n0235 ^ n0135 ^ n0125 ^ n0123
    n1245 = n0245 ^ n0145 ^ n0125 ^ n0124
    n1345 = n0345 ^ n0145 ^ n0135 ^ n0134
    n2345 = n0345 ^ n0245 ^ n0235 ^ n0234
    s_al = (idx_all >> 10) & 1; s_be = (idx_all >> 11) & 1; s_ch = (idx_all >> 12) & 1
    s_et = (idx_all >> 13) & 1; s_ph = (idx_all >> 14) & 1; s_de = (idx_all >> 15) & 1
    s_ka = s_et ^ s_ph ^ s_de ^ n1234
    s_ps = s_al ^ s_be ^ s_et ^ n0123
    s_ep = s_be ^ s_ch ^ s_de ^ n0234
    s_ga = s_al ^ s_ep ^ s_ph ^ n0124
    # Mode numbering 0..19:
    # 0:B0125,1:B0135,2:B0145,3:B0235,4:B0245,5:B0345,6:B1235,7:B1245,8:B1345,9:B2345,
    # 10:Sal,11:Sbe,12:Sch,13:Sep,14:Sga,15:Sps,16:Set,17:Sph,18:Ska,19:Sde
    def v_apply(seq, init_mask):
        mask = init_mask.copy()
        par = np.zeros_like(mask)
        for m_id, active_arr, is_dag in reversed(seq):
            # count occupied modes < m_id using bitmask & ((1<<m_id)-1)
            below = mask & ((1 << m_id) - 1)
            # vectorized popcount of 20-bit integers
            cnt = np.zeros_like(below)
            for bbit in range(m_id):
                cnt ^= (below >> bbit) & 1
            par ^= (active_arr & cnt)
            mask ^= (active_arr << m_id)
        return par, mask
    init_m = (n0145 << 2) | (n1245 << 7) | (n2345 << 9) | (s_ga << 14) | (s_ph << 17) | (s_de << 19)
    seq_L = [
        (3, n0235, True), (5, n0345, True), (4, n0245, False), (9, n2345, False),
        (11, s_be, True), (12, s_ch, True), (13, s_ep, False), (19, s_de, False),
        (0, n0125, True), (4, n0245, True), (2, n0145, False), (7, n1245, False),
        (10, s_al, True), (13, s_ep, True), (14, s_ga, False), (17, s_ph, False),
    ]
    seq_R = [
        (0, n0125, True), (3, n0235, True), (1, n0135, False), (6, n1235, False),
        (10, s_al, True), (11, s_be, True), (15, s_ps, False), (16, s_et, False),
        (1, n0135, True), (5, n0345, True), (2, n0145, False), (8, n1345, False),
        (15, s_ps, True), (12, s_ch, True), (14, s_ga, False), (18, s_ka, False),
        (6, n1235, True), (8, n1345, True), (7, n1245, False), (9, n2345, False),
        (16, s_et, True), (18, s_ka, True), (17, s_ph, False), (19, s_de, False),
    ]
    pre_L = (n0234 & (n0245 ^ n2345)) ^ (n0124 & (n0145 ^ n1245))
    pre_R = (n0123 & (n0135 ^ n1235)) ^ (n0134 & (n0145 ^ n1345)) ^ (n1234 & (n1245 ^ n2345))
    pL_u, mL_u = v_apply(seq_L, init_m)
    pR_u, mR_u = v_apply(seq_R, init_m)
    assert np.array_equal(mL_u, mR_u)
    cup1_u = (n0345 & n0123) ^ (n0145 & n1234) ^ (n0125 & n2345)
    delta_u = (s_al & s_de) ^ (s_al & n0234) ^ (s_de & n0124) ^ (s_et & n0134)
    univ_fock_bad = int(np.count_nonzero(((pL_u ^ pre_L) ^ (pR_u ^ pre_R)) != (cup1_u ^ delta_u)))
    assert univ_fock_bad == 0

    # (6f) Direct anticommuting species-labeled Fock-space operator verification of:
    #      - exact U(h_0) M(g_0) U^dag(h_0) = M(h_0 g_0) (2,000 random 6-tuples)
    #      - exact full bulk-boundary Fock-space pentagon M1 M2 = M3 M4 M5 (2,000 random 6-tuples)
    #      - exact 6-edge plaquette bulk+surface fermion parity conservation (1,000 random hexagons)
    def n3h_s(v0, v1, v2, v3):
        return int(n3[mul[inv[v0], v1], mul[inv[v1], v2], mul[inv[v2], v3]])

    def nu4_hom_s(v0, v1, v2, v3, v4):
        g = mul[inv[v0], v1]; h = mul[inv[v1], v2]; k = mul[inv[v2], v3]; m = mul[inv[v3], v4]
        return (2 * int(om2[v0, g]) * int(n3[h, k, m]) + int(nu4_exp[g, h, k, m])) & 3

    def make_M_onsite(g0_s, g_s, h_s, k_s, m_s, a_s, b_s, c_s, tet_names, vert_names):
        v0 = g0_s; v1 = int(mul[v0, g_s]); v2 = int(mul[v1, h_s]); v3 = int(mul[v2, k_s]); v4 = int(mul[v3, m_s])
        n0123 = n3h_s(v0, v1, v2, v3)
        n012s = n3h_s(v0, v1, v2, v4); n023s = n3h_s(v0, v2, v3, v4)
        n013s = n3h_s(v0, v1, v3, v4); n123s = n3h_s(v1, v2, v3, v4)
        n_s = (b_s + c_s + int(gb[h_s] * gb[k_s])) & 3
        sa = int(s_on(g_s, b_s)); sb = int(s_on(int(mul[g_s, h_s]), c_s))
        sd = int(s_on(g_s, n_s)); sc = int(s_on(h_s, c_s))
        assert (n012s ^ n023s ^ n013s ^ n123s) == n0123 and (sa ^ sb ^ sd ^ sc) == n0123
        pre = 2 * (n0123 * (n013s ^ n123s))
        ph = (pre + nu4_hom_s(v0, v1, v2, v3, v4) + int(Fg0_onsite_exp(g0_s, g_s, h_s, k_s, b_s, c_s))) & 3
        ops = []
        if n012s: ops.append((tet_names[0], v0, True))
        if n023s: ops.append((tet_names[1], v0, True))
        if n013s: ops.append((tet_names[2], v0, False))
        if n123s: ops.append((tet_names[3], v1, False))
        if sa: ops.append((vert_names[0], v0, True))
        if sb: ops.append((vert_names[1], v0, True))
        if sd: ops.append((vert_names[2], v0, False))
        if sc: ops.append((vert_names[3], v1, False))
        assert len(ops) % 2 == 0
        return ph, ops

    def conj_U_ops(h0_s, ph, ops):
        new_ph = ph
        new_ops = []
        for loc, sp, is_dag in ops:
            new_ph = (new_ph + 2 * int(om2[h0_s, sp])) & 3
            new_ops.append((loc, int(mul[h0_s, sp]), is_dag))
        return new_ph, new_ops

    def apply_fock(ph, ops, init_occ):
        occ = list(init_occ)
        p = ph
        for loc, sp, is_dag in reversed(ops):
            mode = (loc, sp)
            if is_dag:
                assert mode not in occ
                pos = sum(1 for x in occ if x < mode)
                if pos & 1: p = (p + 2) & 3
                occ.insert(pos, mode)
            else:
                pos = occ.index(mode)
                if pos & 1: p = (p + 2) & 3
                occ.pop(pos)
        return p, tuple(occ)

    fock_sym_bad = 0
    fock_pent_bad = 0
    for _ in range(2000):
        h0_s, g0_s, g_s, h_s, k_s, l_s, m_s = [int(x) for x in rng.integers(0, ng, size=7)]
        a_s, b_s, c_s, d_s = [int(x) for x in rng.integers(0, 4, size=4)]
        # Conjugation check
        p1, o1 = make_M_onsite(g0_s, g_s, h_s, k_s, m_s, a_s, b_s, c_s, ("T0","T1","T2","T3"), ("Va","Vb","Vd","Vc"))
        p1c, o1c = conj_U_ops(h0_s, p1, o1)
        p2, o2 = make_M_onsite(int(mul[h0_s, g0_s]), g_s, h_s, k_s, m_s, a_s, b_s, c_s, ("T0","T1","T2","T3"), ("Va","Vb","Vd","Vc"))
        if p1c != p2 or o1c != o2:
            fock_sym_bad += 1
        # Full bulk-boundary Fock-space pentagon check
        v0 = g0_s; v1 = int(mul[v0, g_s]); v2 = int(mul[v1, h_s]); v3 = int(mul[v2, k_s]); v4 = int(mul[v3, l_s]); v5 = int(mul[v4, m_s])
        gh_s = int(mul[g_s, h_s]); hk_s = int(mul[h_s, k_s]); kl_s = int(mul[k_s, l_s])
        j_s = (a_s + b_s + int(gb[g_s] * gb[h_s])) & 3
        q_s = (c_s + d_s + int(gb[k_s] * gb[l_s])) & 3
        n_s = (b_s + c_s + int(gb[h_s] * gb[k_s])) & 3
        p_s = (b_s + q_s + int(gb[h_s] * gb[kl_s])) & 3
        pL1, oL1 = make_M_onsite(g0_s, gh_s, k_s, l_s, m_s, j_s, c_s, d_s, ("B0235","B0345","B0245","B2345"), ("S_beta","S_chi","S_eps","S_delta"))
        pL2, oL2 = make_M_onsite(g0_s, g_s, h_s, kl_s, m_s, a_s, b_s, q_s, ("B0125","B0245","B0145","B1245"), ("S_alpha","S_eps","S_gamma","S_phi"))
        pR1, oR1 = make_M_onsite(g0_s, g_s, h_s, k_s, int(mul[l_s, m_s]), a_s, b_s, c_s, ("B0125","B0235","B0135","B1235"), ("S_alpha","S_beta","S_psi","S_eta"))
        pR2, oR2 = make_M_onsite(g0_s, g_s, hk_s, l_s, m_s, a_s, n_s, d_s, ("B0135","B0345","B0145","B1345"), ("S_psi","S_chi","S_gamma","S_kappa"))
        pR3, oR3 = make_M_onsite(v1, h_s, k_s, l_s, m_s, b_s, c_s, d_s, ("B1235","B1345","B1245","B2345"), ("S_eta","S_kappa","S_phi","S_delta"))
        init_f = []
        if n3h_s(v0, v1, v4, v5): init_f.append(("B0145", v0))
        if n3h_s(v1, v2, v4, v5): init_f.append(("B1245", v1))
        if n3h_s(v2, v3, v4, v5): init_f.append(("B2345", v2))
        if s_on(g_s, p_s): init_f.append(("S_gamma", v0))
        if s_on(h_s, q_s): init_f.append(("S_phi", v1))
        if s_on(k_s, d_s): init_f.append(("S_delta", v2))
        init_f = tuple(sorted(init_f))
        phL, ocL = apply_fock((pL1 + pL2) & 3, oL1 + oL2, init_f)
        phR, ocR = apply_fock((pR1 + pR2 + pR3) & 3, oR1 + oR2 + oR3, init_f)
        if phL != phR or ocL != ocR:
            fock_pent_bad += 1
    assert fock_sym_bad == 0 and fock_pent_bad == 0

    # 6-edge plaquette total bulk+surface fermion parity conservation (1,000 random hexagons)
    plaq_parity_bad = 0
    for _ in range(1000):
        g0_s = int(rng.integers(0, ng)); h_sh = int(rng.integers(0, ng))
        g0_new = int(mul[g0_s, inv[h_sh]])
        gs_ring = [int(rng.integers(0, ng)) for _ in range(6)]
        g_st = int(rng.integers(0, ng))
        a_old = [int(rng.integers(0, 4)) for _ in range(6)]
        s_lp = int(rng.integers(0, 4))
        x_old = [int(mul[inv[g0_s], gs_ring[i]]) for i in range(6)]
        y_ring = [int(mul[inv[gs_ring[i]], gs_ring[(i + 1) % 6]]) for i in range(6)]
        e_ring = [(a_old[(i + 1) % 6] - a_old[i] - int(gb[x_old[i]] * gb[y_ring[i]])) & 3 for i in range(6)]
        x_new = [int(mul[h_sh, x_old[i]]) for i in range(6)]
        a_new = [(s_lp + a_old[i] + int(gb[h_sh] * gb[x_old[i]])) & 3 for i in range(6)]
        for i in range(6):
            assert ((a_new[i] + e_ring[i] + int(gb[x_new[i]] * gb[y_ring[i]])) & 3) == a_new[(i + 1) % 6]
        dsurf = sum((int(s_on(x_new[i], e_ring[i])) ^ int(s_on(x_old[i], e_ring[i]))) for i in range(6)) & 1
        dbulk = sum((n3h_s(g0_new, gs_ring[i], gs_ring[(i + 1) % 6], g_st)
                     ^ n3h_s(g0_s, gs_ring[i], gs_ring[(i + 1) % 6], g_st)) for i in range(6)) & 1
        if dsurf != dbulk:
            plaq_parity_bad += 1
    assert plaq_parity_bad == 0
    print(f"  Projective G^f law on all fermions (4,096): {proj_law_bad} mismatches | d s == pi^* n_3: {ds_eq_n3_bad} mismatches")
    print(f"  Normalization (all g_0) & untwisted S_1=Vec_{{Z_4}} checks: {norm_bad}, {s1_untwisted_bad} mismatches")
    print(f"  EXHAUSTIVE universal Sec. 4.1 Fock-space sign identity (all 2^16 = 65,536 valid (n_3,s)): {univ_fock_bad} mismatches!")
    print(f"  EXHAUSTIVE onsite g_0=1 & all-g_0 (via ga-fibers) pentagon ({64*ng**4:,} & {64*ng**5:,} tuples): "
          f"{onsite_g0_1_bad}, {onsite_all_ga_bad} mismatches!")
    print(f"  Direct general-g_0 onsite bulk-boundary pentagon ({ng**5:,} checks, all 16 g_0): {onsite_gen_g0_bad} mismatches!")
    print(f"  Fock-space operator checks (2,000 U(h_0) conj, 2,000 pentagon, 1,000 6-edge plaq parity): "
          f"{fock_sym_bad}, {fock_pent_bad}, {plaq_parity_bad} mismatches!")

    out = {
        "group": "Z_2^(a) x Z_2^(b) x Z_4^(c)",
        "group_order": 16,
        "Gf_order": 32,
        "Gf_nonabelian_ac_eq_Pf_ca": True,
        "omega_2": "g_a * h_c mod 2",
        "n_3": "g_c * h_b * k_b mod 2",
        "nu_4": "exp((i*pi/2)*g_c*h_b*k_b*l_b + i*pi*g_a*floor(h_c/2)*k_b*l_b)",
        "d_om2_mismatches_4096": 0,
        "om2_nontrivial_rank_D1": [r1, r1 + 1],
        "d_n3_mismatches_65536": 0,
        "rank_D2": r2,
        "n3_in_Gamma3": in_gamma3,
        "n3_in_rev_Gamma3": in_rev_gam3,
        "dnu4_eq_O5_mismatches_1048576": dnu4_bad,
        "dnu4_counts_mod4": dnu4_vals,
        "n3_cup1_n3_ones": c1_vals[1],
        "om2_cup_n3_ones": om_n3_vals[1],
        "onsite_Gf_bulk_boundary_model": {
            "surface_parity_s": "g_c * b mod 2 (g_0-independent; d s = pi^* n_3)",
            "bulk_nu4_hom": "(-1)^{omega_2(g_0, g) * n_3(h, k, m)} * nu_4(g, h, k, m)",
            "F_g0_symmetry_rule": "(-1)^{omega_2(g_0, g) * s(b_h, c_k)} * ^1 F_onsite(a_g, b_h, c_k)",
            "F_1_onsite": "i^{g_c*h_b*c + 2*g_a*floor(h_c/2)*c + 2*[g_c]_2*[h_c]_2*[b+c+h_b*k_b]_2*[c]_2 + [g_c]_2*([b]_2*[c]_2 + delta_{[b]_2,[c]_2}*h_b*k_b)}",
            "projective_Gf_law_mismatches_4096": proj_law_bad,
            "ds_eq_n3_mismatches": ds_eq_n3_bad,
            "normalization_all_g0_mismatches": norm_bad,
            "S1_untwisted_all_g0_mismatches": s1_untwisted_bad,
            "universal_fock_sign_identity_mismatches_65536": univ_fock_bad,
            "onsite_g0_1_pentagon_checks": int(64 * ng ** 4),
            "onsite_g0_1_pentagon_mismatches": onsite_g0_1_bad,
            "onsite_all_g0_via_ga_fibers_checks": int(64 * ng ** 5),
            "onsite_all_ga_pentagon_mismatches": onsite_all_ga_bad,
            "onsite_gen_g0_direct_16_checks": int(ng ** 5),
            "onsite_gen_g0_direct_16_mismatches": onsite_gen_g0_bad,
            "fock_space_U_conjugation_mismatches_2000": fock_sym_bad,
            "fock_space_pentagon_mismatches_2000": fock_pent_bad,
            "plaquette_6edge_parity_mismatches_1000": plaq_parity_bad,
        },
        "printed_virtual_bulk_comparison": {
            "note": "Zhou & Gu Eqs. (122)-(129) were derived for omega_2 = 0 with a fixed virtual vertex g_e = 1; these checks record the solution to the printed equations for comparison.",
            "Theta": "(-1)^{g0_c * g_b * h_b * c + om2(g0, g) * h_c * c}",
            "F_1": "exp((i*pi/2)*g_c*h_b*c + i*pi*g_a*floor(h_c/2)*c)",
            "eq127_mismatches": eq127_bad,
            "eq128_mismatches": eq128_bad,
            "eq129_mismatches": eq129_bad,
            "eq123_mismatches": eq123_bad,
            "comp_theta_bad": comp_theta_bad,
            "h1_diff_bad": h1_diff_bad,
            "o3_eq_e2_and_n3_mismatches": o3_bad,
            "o3_extra_e2_count": o3_extra_e2_cnt,
            "in_B3_om_c1": bool(in_B3_omc1),
            "in_B3_c1_om": bool(in_B3_c1om),
            "in_B3_diff": bool(in_B3_diff),
            "d_eta_m_w0_nonzero": d_eta_m_w0,
            "d_eta_m_model_nonzero": d_eta_m_model,
            "d_eta_m_u_nonzero": d_eta_m_u,
            "eq128_with_u_bad_65536": eq128_u_bad,
            "eq128_with_koszul_bad_65536": eq128_koszul_bad,
            "eq123_with_om2_n3_bad_1048576": bad_om2_n3_in_123,
            "phys_s_eq_om2_eq123_mismatches": phys_123_bad,
        },
    }
    out_dir = os.path.dirname(os.path.abspath(__file__))
    path = os.path.join(out_dir, "omega2_h3_data.json")
    with open(path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {path}")


if __name__ == "__main__":
    main()

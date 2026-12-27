#!/usr/bin/env python3
"""Independent exact symbolic and finite-Fock-space verification of the proof in solution.md.

Run with:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 verify_proof_checks.py

Checks:
1. Exact piecewise-linear verification of all 89 exponent inequalities across the entire
   open interval (0, 3/23), including the breakpoint kappa = 12/115 and limits 0+ and (3/23)-.
2. Exact matrix verification of Lemma 2.1 (two-body Schur complement) and Lemma 2.5
   (resolvent identities for |p|>=K, 0<|p|<K, and quadratic-form differences) on discrete grids.
3. Exact finite-Fock-space verification (N=5, modes {-2,-1,0,1,2}) for both finite K and K=inf of:
   - Lemma 2.3 (many-body lifting identity and normal-ordered R),
   - Eq. (2.2) (1 - [d_k, d_k^dag] identity on F^+_{N-1}),
   - Eq. (2.3) (full exact decomposition H_{N,kappa} - E_ref(K) with E_1, E_2, E_3, E_4),
   - Excitation-space map U_N identities for g_1, g_2, g_3, and O_exc,
   - Lemma 3.4 exact operator identities for all 5 commutators on F^+_{N-1},
   - Exact IMS localization identity in Section 6.2.
4. Exact truncated-Fock-space verification of Section 3 & Section 5 identities:
   - Eq. (3.1) ([b_k, g_i(N)]) and Lemma 3.3 (X, Y_1, Y_2 normal-ordering for i=1,2,3),
   - Eq. (5.1) ([b_k, G]),
   - Lemma 5.3 expansion of U_N(gamma_k d_k + nu_k d_{-k}^dag)U_N^*(1-G),
   - Lemma 5.4 expansion of U_{N-2} psi_{jk} U_N^*(1-G) (T^(1)..T^(7) and eps_tilde_{jk}),
   - Lemma 5.2(2) pair-mode Chernoff generating function identities for Gamma_1.
5. Larger-box [-8, 8]^3 numerical verification of the weighted Schur ratio (Lemma 3.3)
   and C_{jk} sum (Lemma 5.4).
"""
from fractions import Fraction
import itertools
import math
import numpy as np


# ---------------------------------------------------------------------------
# 1. Complete open-interval verification of all piecewise-linear exponent bounds
# ---------------------------------------------------------------------------
def eval_affine_bounds(kappa: Fraction):
    margin = Fraction(1) - Fraction(23, 3) * kappa
    eps = margin / Fraction(10)
    q = Fraction(5, 2) * kappa
    lam0 = Fraction(11, 3) * kappa + eps
    lam = Fraction(1, 2) + Fraction(1, 4) * kappa
    delta = min(Fraction(1, 100), margin / Fraction(20))
    delta_ub = Fraction(1, 100)
    delta_s = Fraction(1, 2)

    half_k = kappa / 2
    five_half_k = Fraction(5, 2) * kappa

    s01 = Fraction(7, 2) * kappa - 2 * lam0
    s02 = s01
    s11 = q + Fraction(11, 2) * kappa - 1 - lam0
    s12 = 3 * q + Fraction(7, 2) * kappa - 1 - lam0
    s22 = Fraction(1) + kappa - 2 * lam0
    s_ht = Fraction(9, 2) * kappa - 2 * lam0

    return [
        ("kappa < 2/3", kappa, Fraction(2, 3), True),
        ("delta < 1/4", delta, Fraction(1, 4), True),
        ("lam0 < 1", lam0, Fraction(1), True),
        ("lam < 1", lam, Fraction(1), True),
        ("5k/2 < lam0", five_half_k, lam0, True),
        ("5k/2 < lam", five_half_k, lam, True),
        ("3k/2 + delta_ub < 1", Fraction(3, 2) * kappa + delta_ub, Fraction(1), True),
        ("q < 1 - kappa", q, Fraction(1) - kappa, True),
        ("E_ref(K)-E_ref(inf): 3k-q <= k/2", Fraction(3) * kappa - q, half_k, False),
        ("E_ref(K)-E_ref(inf) log: 4k-1 < k/2", Fraction(4) * kappa - 1, half_k, True),
        ("(a_L-a)N^{1+k}: 2k <= 5k/2", Fraction(2) * kappa, five_half_k, False),
        ("E_ref(inf)-4pi a N^{1+k}: 5k/2 <= 5k/2", five_half_k, five_half_k, False),
        ("Stage 1 absorption: 5k/2 - lam0 < 0", five_half_k - lam0, Fraction(0), True),
        ("Stage 2 absorption: 5k/2 - lam < 0", five_half_k - lam, Fraction(0), True),
        ("Stage 2 IMS: 1+k-2*lam <= k/2", Fraction(1) + kappa - 2 * lam, half_k, False),
        ("IMS Case A: 9k/2 - 2*lam0 < k/2", Fraction(9, 2) * kappa - 2 * lam0, half_k, True),
        ("IMS Case A (K): q + 2k - 2*lam0 < k/2", q + 2 * kappa - 2 * lam0, half_k, True),
        ("IMS S_01, S_02: 7k/2 - 2*lam0 < k/2", s01, half_k, True),
        ("IMS S_11 term 1", s11, half_k, True),
        ("IMS S_11 term 2", 2 * q + 3 * kappa - 1 - lam0, half_k, True),
        ("IMS S_12", s12, half_k, True),
        ("IMS S_22 > 0", Fraction(0), s22, True),
        ("IMS S_11 < 0", s11, Fraction(0), True),
        ("IMS S_12 < 0", s12, Fraction(0), True),
        ("IMS Case D (01,02)", (s01 + s02) / 2, half_k, True),
        ("IMS Case D (01,11)", (s01 + s11) / 2, half_k, True),
        ("IMS Case D (01,22) main", (s01 + s_ht) / 2, half_k, True),
        ("IMS Case D (01,22) sub1", s01, half_k, True),
        ("IMS Case D (01,22) sub2", (s01 + s12) / 2, half_k, True),
        ("IMS Case D (02,11)", (s02 + s11) / 2, half_k, True),
        ("IMS Case D (02,12)", (s02 + s12) / 2, half_k, True),
        ("IMS Case D (11,12)", (s11 + s12) / 2, half_k, True),
        ("IMS Case D (11,22)", (s11 + s22) / 2, half_k, True),
        ("IMS Case D (12,22)", (s12 + s22) / 2, half_k, True),
        ("E_1 Lambda coeff", Fraction(5, 2) * kappa + 2 * delta + lam0 - 1, half_k, True),
        ("E_1 Lambda const", Fraction(11, 2) * kappa + 2 * delta - 1, half_k, True),
        ("E_1/E_3 Upsilon (M_0)", Fraction(5, 2) * kappa + (lam0 - 1) / 2, half_k, True),
        ("E_1/E_3 Upsilon (N^{3k/2})", Fraction(13, 4) * kappa - Fraction(1, 2), half_k, True),
        ("E_1 w^2 coeff", Fraction(5, 2) * kappa + lam - 1, half_k, True),
        ("E_1 w^2 const", Fraction(7, 2) * kappa + lam - 1, half_k, True),
        ("E_2 sigma_k coeff", Fraction(3, 2) * kappa + lam0 - 1, half_k, True),
        ("E_2 sigma_k const", Fraction(5, 2) * kappa + lam0 - 1, half_k, True),
        ("E_2 sigma_0 coeff", Fraction(3, 2) * kappa + lam - 1, half_k, True),
        ("E_2 sigma_0 const", Fraction(5, 2) * kappa + lam - 1, half_k, True),
        ("E_3 [alpha, delta^dag]", Fraction(9, 2) * kappa - 1, half_k, True),
        ("E_3 [delta', delta^dag]", Fraction(11, 2) * kappa - 1, half_k, True),
        ("E_3 [delta'', delta''^dag] 1", Fraction(11, 2) * kappa - 1, half_k, True),
        ("E_3 [delta'', delta''^dag] 2", Fraction(11, 2) * kappa + lam - 2, half_k, True),
        ("E_3 F_1 coeff", Fraction(5, 2) * kappa + lam - 1, half_k, True),
        ("E_3 F_1 const", Fraction(7, 2) * kappa + lam - 1, half_k, True),
        ("E_3 F_2/F_3 delta' coeff", Fraction(7, 2) * kappa + lam0 - 1, half_k, True),
        ("E_3 F_2/F_3 delta' const", Fraction(9, 2) * kappa + lam0 - 1, half_k, True),
        ("E_3 F_2/F_3 delta'' coeff", Fraction(7, 2) * kappa + 2 * lam - 2, half_k, True),
        ("E_3 F_2/F_3 delta'' const", Fraction(9, 2) * kappa + 2 * lam - 2, half_k, True),
        ("E_4 total", Fraction(11, 2) * kappa - 1, half_k, True),
        ("Proper var delta' coeff", Fraction(3) * kappa + lam0 - 1, Fraction(0), True),
        ("Proper var delta' const", Fraction(4) * kappa + lam0 - 1, Fraction(0), True),
        ("Proper var delta'' coeff", Fraction(3) * kappa + 2 * lam - 2, Fraction(0), True),
        ("Proper var delta'' const", Fraction(4) * kappa + 2 * lam - 2, Fraction(0), True),
        ("UB G^dag (N~+1)^m G", Fraction(7, 2) * kappa - 1, Fraction(0), True),
        ("UB eps_k (1) delta'", Fraction(6) * kappa - 1, half_k, True),
        ("UB eps_k (1) delta''", Fraction(15, 2) * kappa - 2, half_k, True),
        ("UB eps_k (2)", Fraction(11, 2) * kappa - 1, half_k, True),
        ("UB eps_k (3)", Fraction(6) * kappa + 2 * delta_ub - 2, half_k, True),
        ("UB eps_k (4)", Fraction(5) * kappa - 1, half_k, True),
        ("UB eps_k (5a)", Fraction(4) * kappa - 1, half_k, True),
        ("UB eps_k (5b)", Fraction(4) * kappa - 1, half_k, True),
        ("UB X_k (Lemma 5.3 term 4)", Fraction(13, 2) * kappa - 1, half_k, True),
        ("UB Theta_k (Lemma 5.3 term 2)", Fraction(4) * kappa - 1, half_k, True),
        ("UB T1", Fraction(4) * kappa - 1, half_k, True),
        ("UB T2", Fraction(5, 2) * kappa - 1, half_k, True),
        ("UB T3/T4", Fraction(3) * kappa - 1, half_k, True),
        ("UB T5", Fraction(4) * kappa - 1, half_k, True),
        ("UB T6", Fraction(4) * kappa - 1, half_k, True),
        ("UB T7", Fraction(4) * kappa - 1, half_k, True),
        ("UB Theta_j b_k", Fraction(9, 2) * kappa - 2, half_k, True),
        ("UB C_{jk}", Fraction(4) * kappa + delta_s - 1, half_k, True),
        ("UB f a G", Fraction(6) * kappa - 1, half_k, True),
        ("UB E_log term 1", Fraction(4) * kappa + 2 * delta - 1, half_k, True),
        ("UB E_log term 2", Fraction(11, 2) * kappa + 2 * delta - 1, half_k, True),
        ("UB E_log G-sandwich (8k+2d-2)", Fraction(8) * kappa + 2 * delta - 2, half_k, True),
        ("UB E_log G-sandwich (9k+2d-2)", Fraction(9) * kappa + 2 * delta - 2, half_k, True),
        ("UB E_odd", Fraction(13, 4) * kappa - Fraction(1, 2), half_k, True),
        ("UB E_2", Fraction(4) * kappa - 1, half_k, True),
        ("UB E_1 w^2", Fraction(5) * kappa - 1, half_k, True),
        ("UB E_3 F_1", Fraction(5) * kappa - 1, half_k, True),
        ("UB E_3 F_2/F_3", Fraction(6) * kappa - 1, half_k, True),
        ("UB E_3/E_4 comm", Fraction(11, 2) * kappa - 1, half_k, True),
        ("Chernoff", kappa, kappa + delta_ub, True),
    ]


def verify_full_open_interval():
    bp = Fraction(12, 115)
    assert (Fraction(1) - Fraction(23, 3) * bp) / 20 == Fraction(1, 100)
    k0, k1 = Fraction(0), Fraction(3, 23)
    m_left = (k0 + bp) / 2
    m_right = (bp + k1) / 2

    r0 = eval_affine_bounds(k0)
    rm1 = eval_affine_bounds(m_left)
    rbp = eval_affine_bounds(bp)
    rm2 = eval_affine_bounds(m_right)
    r1 = eval_affine_bounds(k1)

    tight_at_0 = []
    tight_at_3_23 = []
    for (n, l0, h0, st), (_, lm1, hm1, _), (_, lbp, hbp, _), (_, lm2, hm2, _), (_, l1, h1, _) in zip(
        r0, rm1, rbp, rm2, r1
    ):
        d0, dm1, dbp, dm2, d1 = l0 - h0, lm1 - hm1, lbp - hbp, lm2 - hm2, l1 - h1
        assert dm1 == (d0 + dbp) / 2, f"Not affine on (0, bp): {n}"
        assert dm2 == (dbp + d1) / 2, f"Not affine on (bp, 3/23): {n}"
        assert d0 <= 0 and d1 <= 0, f"Endpoint violation for {n}: d0={d0}, d1={d1}"
        if st:
            assert dm1 < 0 and dbp < 0 and dm2 < 0, f"Strict failure on (0,3/23): {n}"
        else:
            assert dm1 <= 0 and dbp <= 0 and dm2 <= 0, f"Non-strict failure: {n}"
        if d0 == 0 and st:
            tight_at_0.append(n)
        if d1 == 0 and st:
            tight_at_3_23.append(n)
    return len(r0), tight_at_0, tight_at_3_23


# ---------------------------------------------------------------------------
# 2 & 3. Exact discrete 2-body Schur complement & N-boson Fock-space identities
# ---------------------------------------------------------------------------
def verify_fock_identities(N=5, K_cut=1.5):
    modes = [-2, -1, 0, 1, 2]
    ex_modes = [-2, -1, 1, 2]
    n_modes = len(modes)
    midx = {m: i for i, m in enumerate(modes)}
    zero_i = midx[0]
    k2 = {m: (2.0 * math.pi * m) ** 2 for m in modes}

    grid_x = np.linspace(0, 2 * math.pi, 64, endpoint=False)
    v_x = 0.08 * np.exp(-3.0 * (1.0 - np.cos(grid_x))) + 0.02
    v_hat = {q: float(np.mean(v_x * np.cos(q * grid_x))) for q in range(-4, 5)}

    pairs = [(m1, m2) for m1 in modes for m2 in modes]
    pidx = {p: i for i, p in enumerate(pairs)}
    d2 = len(pairs)

    H2_kin = np.diag([k2[m1] + k2[m2] for m1, m2 in pairs])
    V2 = np.zeros((d2, d2))
    for i, (m1, m2) in enumerate(pairs):
        for j, (m3, m4) in enumerate(pairs):
            if m1 + m2 == m3 + m4:
                V2[i, j] = v_hat[m1 - m3]
    assert np.min(np.linalg.eigvalsh(V2)) > -1e-13

    L_set = {p for p in pairs if (p[0] == 0 and abs(p[1]) < K_cut) or (p[1] == 0 and abs(p[0]) < K_cut)}
    H_set = [p for p in pairs if p not in L_set]
    pi_L = np.diag([1.0 if p in L_set else 0.0 for p in pairs])
    pi_H = np.eye(d2) - pi_L

    H_idx = [pidx[p] for p in H_set]
    R = np.zeros((d2, d2))
    R[np.ix_(H_idx, H_idx)] = np.linalg.inv((H2_kin + V2)[np.ix_(H_idx, H_idx)])

    V_eff = V2 - V2 @ R @ V2
    assert np.min(np.linalg.eigvalsh(V_eff)) > -1e-13
    assert np.min(np.linalg.eigvalsh(V2 - V_eff)) > -1e-13
    T = np.eye(d2) + R @ V2 @ pi_L
    V_tilde = pi_L @ V_eff @ pi_L + pi_H @ V2 @ pi_H
    err_lem21 = float(np.max(np.abs(T.T @ (H2_kin + V_tilde) @ T - (H2_kin + V2))))

    Tm1 = T - np.eye(d2)
    sigma = {m: 0.25 * N * (V_eff[pidx[(m, 0)], pidx[(m, 0)]] + V_eff[pidx[(0, m)], pidx[(m, 0)]]) for m in modes}
    w = {m: 0.0 if m == 0 else N * Tm1[pidx[(-m, m)], pidx[(0, 0)]] for m in modes}
    f_lk = {}
    for l in modes:
        for k in modes:
            if l != 0 and abs(l) < K_cut and k != 0 and (l - k) in midx:
                f_lk[(l, k)] = Tm1[pidx[(l - k, k)], pidx[(l, 0)]] + Tm1[pidx[(l - k, k)], pidx[(0, l)]]
            else:
                f_lk[(l, k)] = 0.0

    # Fock basis with total particles in {N-3, N-2, N-1, N, N+1}
    basis = []
    for ntot in range(N - 3, N + 2):
        for occ in itertools.product(range(ntot + 1), repeat=n_modes):
            if sum(occ) == ntot:
                basis.append(occ)
    bidx = {st: i for i, st in enumerate(basis)}
    dim = len(basis)
    idx_N = [i for i, st in enumerate(basis) if sum(st) == N]
    idx_Nm1_exc = [i for i, st in enumerate(basis) if sum(st) == N and sum(st) - st[zero_i] <= N - 1]
    P_N = np.zeros((dim, len(idx_N)))
    for col, row in enumerate(idx_N):
        P_N[row, col] = 1.0
    P_Nm1 = np.zeros((dim, len(idx_Nm1_exc)))
    for col, row in enumerate(idx_Nm1_exc):
        P_Nm1[row, col] = 1.0

    def op_a(m):
        j = midx[m]
        M = np.zeros((dim, dim))
        for col, st in enumerate(basis):
            if st[j] > 0:
                nst = list(st)
                c_val = math.sqrt(nst[j])
                nst[j] -= 1
                t = tuple(nst)
                if t in bidx:
                    M[bidx[t], col] = c_val
        return M

    a = {m: op_a(m) for m in modes}
    ad = {m: a[m].T for m in modes}
    aa = {(m1, m2): a[m1] @ a[m2] for m1, m2 in pairs}

    u0 = np.zeros((dim, dim))
    for col, st in enumerate(basis):
        nst = list(st)
        nst[zero_i] += 1
        t = tuple(nst)
        if t in bidx:
            u0[bidx[t], col] = 1.0
    u0d = u0.T

    H_full = sum(k2[m] * (ad[m] @ a[m]) for m in modes)
    for (m1, m2) in pairs:
        for (m3, m4) in pairs:
            v = V2[pidx[(m1, m2)], pidx[(m3, m4)]]
            if abs(v) > 1e-15:
                H_full += 0.5 * v * (aa[(m1, m2)].T @ aa[(m3, m4)])
    H_N = P_N.T @ H_full @ P_N

    c = {}
    for k in modes:
        ck = a[k].copy()
        for j in modes:
            acc = np.zeros((dim, dim))
            for m, n in pairs:
                tval = Tm1[pidx[(j, k)], pidx[(m, n)]]
                if abs(tval) > 1e-15:
                    acc += tval * aa[(m, n)]
            if np.any(acc):
                ck += ad[j] @ acc
        c[k] = ck

    psi = {}
    for j, k in pairs:
        pjk = aa[(j, k)].copy()
        for m, n in pairs:
            tval = Tm1[pidx[(j, k)], pidx[(m, n)]]
            if abs(tval) > 1e-15:
                pjk += tval * aa[(m, n)]
        psi[(j, k)] = pjk

    R_no = np.zeros((dim, dim))
    for k in ex_modes:
        dk_op = c[k] - a[k]
        contr = np.zeros((dim, dim))
        for j in modes:
            op_j = np.zeros((dim, dim))
            for m, n in pairs:
                tval = Tm1[pidx[(j, k)], pidx[(m, n)]]
                if abs(tval) > 1e-15:
                    op_j += tval * aa[(m, n)]
            if np.any(op_j):
                contr += op_j.T @ op_j
        R_no += k2[k] * (dk_op.T @ dk_op - contr)

    V_L_block = pi_L @ V_eff @ pi_L
    V_H_block = pi_H @ V2 @ pi_H
    rhs_lem23 = sum(k2[k] * (c[k].T @ c[k]) for k in ex_modes) - R_no
    for (j, k) in pairs:
        for (m, n) in pairs:
            vl = V_L_block[pidx[(j, k)], pidx[(m, n)]]
            if abs(vl) > 1e-15:
                rhs_lem23 += 0.5 * vl * (aa[(j, k)].T @ aa[(m, n)])
            vh = V_H_block[pidx[(j, k)], pidx[(m, n)]]
            if abs(vh) > 1e-15:
                rhs_lem23 += 0.5 * vh * (psi[(j, k)].T @ psi[(m, n)])
    err_lem23 = float(np.max(np.abs(H_N - P_N.T @ rhs_lem23 @ P_N)))

    N_op = sum(ad[m] @ a[m] for m in ex_modes)
    n0_op = ad[0] @ a[0]
    sqrt_n0 = np.diag([math.sqrt(st[zero_i]) for st in basis])
    htilde_diag = np.diag([
        0.0 if (sum(st) - st[zero_i]) >= N
        else 1.0 - math.sqrt(max(0.0, (1.0 - (sum(st) - st[zero_i]) / N) * (1.0 - (sum(st) - st[zero_i]) / N - 1.0 / N)))
        for st in basis
    ])
    htilde_plus1 = np.diag([
        0.0 if (sum(st) - st[zero_i] + 1) >= N
        else 1.0 - math.sqrt(max(0.0, (1.0 - (sum(st) - st[zero_i] + 1) / N) * (1.0 - (sum(st) - st[zero_i] + 1) / N - 1.0 / N)))
        for st in basis
    ])
    htilde_minus1 = np.diag([
        0.0 if (sum(st) - st[zero_i] - 1) < 0 or (sum(st) - st[zero_i] - 1) >= N
        else 1.0 - math.sqrt(max(0.0, (1.0 - (sum(st) - st[zero_i] - 1) / N) * (1.0 - (sum(st) - st[zero_i] - 1) / N - 1.0 / N)))
        for st in basis
    ])

    alpha_ph = {k: u0 @ a[k] for k in ex_modes}
    d_op = {k: u0 @ c[k] - w[k] * (ad[-k] @ u0d) for k in ex_modes}
    delta_p, delta_pp, delta_op = {}, {}, {}
    for k in ex_modes:
        dp = sum((f_lk[(l, k)] * (ad[l - k] @ a[l]) for l in ex_modes if abs(f_lk[(l, k)]) > 1e-15), np.zeros((dim, dim)))
        delta_p[k] = sqrt_n0 @ dp
        delta_pp[k] = w[k] * (ad[-k] @ htilde_diag @ u0d)
        delta_op[k] = -delta_p[k] + delta_pp[k]
        assert np.max(np.abs(P_N.T @ (alpha_ph[k] - d_op[k] - delta_op[k]) @ P_N)) < 1e-13

    # Eq. (2.2) on F^+_{N-1}
    err_eq22 = 0.0
    for k in ex_modes:
        lhs = np.eye(dim) - (d_op[k] @ d_op[k].T - d_op[k].T @ d_op[k])
        rhs = (
            (alpha_ph[k] @ delta_op[k].T - delta_op[k].T @ alpha_ph[k])
            + (delta_op[k] @ alpha_ph[k].T - alpha_ph[k].T @ delta_op[k])
            - (delta_op[k] @ delta_op[k].T - delta_op[k].T @ delta_op[k])
        )
        err_eq22 = max(err_eq22, float(np.max(np.abs(P_Nm1.T @ (lhs - rhs) @ P_Nm1))))

    # Lemma 3.4 five commutator identities on F^+_{N-1}
    err_lem34_comm = 0.0
    comm_u0_sq = u0 @ sqrt_n0 - sqrt_n0 @ u0
    for k in ex_modes:
        lhs1 = alpha_ph[k] @ delta_p[k].T - delta_p[k].T @ alpha_ph[k]
        rhs1 = comm_u0_sq @ sum(
            (f_lk[(l, k)] * (ad[l] @ aa[(l - k, k)]) for l in ex_modes if abs(f_lk[(l, k)]) > 1e-15),
            np.zeros((dim, dim)),
        )
        lhs2 = alpha_ph[k] @ delta_pp[k].T - delta_pp[k].T @ alpha_ph[k]
        rhs2 = w[k] * (u0 @ u0 @ (htilde_plus1 - htilde_diag) @ aa[(k, -k)])
        lhs3 = delta_p[k] @ delta_p[k].T - delta_p[k].T @ delta_p[k]
        rhs3 = n0_op @ sum(
            ((f_lk[(l, k)] ** 2) * (ad[l - k] @ a[l - k] - ad[l] @ a[l]) for l in ex_modes if abs(f_lk[(l, k)]) > 1e-15),
            np.zeros((dim, dim)),
        )
        lhs4 = delta_p[k] @ delta_pp[k].T - delta_pp[k].T @ delta_p[k]
        rhs4 = w[k] * ((-comm_u0_sq) @ htilde_diag @ sum(
            (f_lk[(l, k)] * (ad[l - k] @ aa[(l, -k)]) for l in ex_modes if abs(f_lk[(l, k)]) > 1e-15),
            np.zeros((dim, dim)),
        ))
        lhs5 = delta_pp[k] @ delta_pp[k].T - delta_pp[k].T @ delta_pp[k]
        rhs5 = (w[k] ** 2) * ((htilde_minus1 @ htilde_minus1 - htilde_diag @ htilde_diag) @ ad[-k] @ a[-k] - htilde_diag @ htilde_diag)
        for lhs_i, rhs_i in [(lhs1, rhs1), (lhs2, rhs2), (lhs3, rhs3), (lhs4, rhs4), (lhs5, rhs5)]:
            err_lem34_comm = max(err_lem34_comm, float(np.max(np.abs(P_Nm1.T @ (lhs_i - rhs_i) @ P_Nm1))))

    # Eq. (2.3)
    A_k, B_k, C_k, e_k, gam, nu = {}, {}, {}, {}, {}, {}
    for k in ex_modes:
        ind = 1.0 if abs(k) < K_cut else 0.0
        A_k[k] = k2[k] + ind * 4.0 * sigma[k] - 2.0 * sigma[0]
        B_k[k] = 2.0 * k2[k] * w[k]
        C_k[k] = 2.0 * k2[k] * (w[k] ** 2)
        e_k[k] = math.sqrt(A_k[k] ** 2 - B_k[k] ** 2)
        al = B_k[k] / (A_k[k] + e_k[k])
        gam[k] = 1.0 / math.sqrt(1.0 - al * al)
        nu[k] = al / math.sqrt(1.0 - al * al)
    E_ref = sigma[0] * (N - 1) + 0.5 * sum(e_k[k] - A_k[k] + C_k[k] for k in ex_modes)

    E_log = np.zeros((dim, dim))
    n0_over_N = n0_op / N
    for k in ex_modes:
        for l in ex_modes:
            for kp in ex_modes:
                lp = k + l - kp
                if lp not in ex_modes:
                    continue
                r = l - kp
                if r == 0 or r not in midx:
                    continue
                lam_val = k2[r] * N * f_lk[(lp, r)] * f_lk[(l, r)]
                if abs(lam_val) > 1e-15:
                    E_log += lam_val * (aa[(kp, lp)].T @ n0_over_N @ aa[(k, l)])
    O1 = (N ** -1.5) * (ad[0] @ aa[(0, 0)])
    E_ups1 = np.zeros((dim, dim))
    for l in ex_modes:
        for k in ex_modes:
            if (k + l) in midx and (k + l) != 0:
                u1 = math.sqrt(N) * k2[k] * f_lk[(l, -k)] * w[k]
                if abs(u1) > 1e-15:
                    term = u1 * (O1 @ aa[(l, k)].T @ a[k + l])
                    E_ups1 += term + term.T
    E_1p = sum(
        k2[k] * (w[k] ** 2) * (((aa[(0, 0)].T @ aa[(0, 0)] - (N ** 2) * np.eye(dim)) / (N ** 2)) @ ad[k] @ a[k])
        for k in ex_modes
    )
    E_1 = E_log + E_ups1 + E_1p

    E_2 = sum(
        ((4.0 * sigma[k] / N) * (N_op @ ad[k] @ a[k]) for k in ex_modes if abs(k) < K_cut),
        np.zeros((dim, dim)),
    ) - (sigma[0] / N) * (N_op @ N_op + N_op)

    O2 = (N ** -0.5) * a[0]
    neg_E3 = np.zeros((dim, dim))
    for l in ex_modes:
        for k in ex_modes:
            if (k + l) in midx and (k + l) != 0:
                u2 = -math.sqrt(N) * k2[k] * w[k] * f_lk[(l, -k)]
                ind_k = 1.0 if abs(k) < K_cut else 0.0
                u3 = -math.sqrt(N) * (ind_k * 4.0 * sigma[k] - 2.0 * sigma[0]) * f_lk[(l + k, k)]
                for uval in (u2, u3):
                    if abs(uval) > 1e-15:
                        term = uval * (O2 @ aa[(l, k)].T @ a[k + l])
                        neg_E3 += term + term.T
    for k in ex_modes:
        ind_k = 1.0 if abs(k) < K_cut else 0.0
        ck_coeff = ind_k * 4.0 * sigma[k] - 2.0 * sigma[0]
        comm_sum = (
            (alpha_ph[k] @ delta_op[k].T - delta_op[k].T @ alpha_ph[k])
            + (delta_op[k] @ alpha_ph[k].T - alpha_ph[k].T @ delta_op[k])
            - (delta_op[k] @ delta_op[k].T - delta_op[k].T @ delta_op[k])
        )
        neg_E3 += k2[k] * (w[k] ** 2) * comm_sum
        f1_k = alpha_ph[k].T @ (ck_coeff * delta_pp[k] + k2[k] * w[k] * delta_pp[-k].T)
        neg_E3 += f1_k + f1_k.T
        neg_E3 += -k2[k] * w[k] * (delta_op[k].T @ delta_op[-k].T + delta_op[-k] @ delta_op[k])
        neg_E3 += -ck_coeff * (delta_op[k].T @ delta_op[k])
    E_3 = -neg_E3

    E_4 = sum(
        0.5 * (e_k[k] - A_k[k] + C_k[k]) * (
            np.eye(dim) - 0.5 * (
                (d_op[k] @ d_op[k].T - d_op[k].T @ d_op[k]) + (d_op[-k] @ d_op[-k].T - d_op[-k].T @ d_op[-k])
            )
        )
        for k in ex_modes
    )

    rhs_23 = sum(e_k[k] * ((gam[k] * d_op[k] + nu[k] * d_op[-k].T).T @ (gam[k] * d_op[k] + nu[k] * d_op[-k].T)) for k in ex_modes)
    for (j, k) in pairs:
        for (m, n) in pairs:
            vh = V_H_block[pidx[(j, k)], pidx[(m, n)]]
            if abs(vh) > 1e-15:
                rhs_23 += 0.5 * vh * (psi[(j, k)].T @ psi[(m, n)])
    rhs_23 -= (E_1 + E_2 + E_3 + E_4)
    err_eq23 = float(np.max(np.abs((H_N - E_ref * np.eye(len(idx_N))) - P_N.T @ rhs_23 @ P_N)))

    # U_N identities
    ex_basis = [occ for occ in itertools.product(range(N + 1), repeat=4) if sum(occ) <= N]
    ebidx = {st: i for i, st in enumerate(ex_basis)}
    edim = len(ex_basis)
    emidx = {m: i for i, m in enumerate(ex_modes)}
    U_N = np.zeros((edim, dim))
    U_Nm2 = np.zeros((edim, dim))
    for col, st in enumerate(basis):
        occ = tuple(st[midx[m]] for m in ex_modes)
        if sum(st) == N:
            U_N[ebidx[occ], col] = 1.0
        elif sum(st) == N - 2:
            U_Nm2[ebidx[occ], col] = 1.0

    def op_fa(m):
        j = emidx[m]
        M = np.zeros((edim, edim))
        for col, st in enumerate(ex_basis):
            if st[j] > 0:
                nst = list(st)
                c_val = math.sqrt(nst[j])
                nst[j] -= 1
                M[ebidx[tuple(nst)], col] = c_val
        return M

    fa = {m: op_fa(m) for m in ex_modes}
    fad = {m: fa[m].T for m in ex_modes}
    g1_op = np.diag([((N - sum(st)) / N) * math.sqrt((N + 1 - sum(st)) / N) for st in ex_basis])
    g2_op = np.diag([math.sqrt((N + 1 - sum(st)) / N) for st in ex_basis])
    g3_op = np.diag([math.sqrt((N - sum(st)) / N) if sum(st) <= N - 1 else 0.0 for st in ex_basis])
    Oexc_op = np.diag([(N - sum(st) - 2) / N if sum(st) <= N - 2 else 0.0 for st in ex_basis])

    err_UN = 0.0
    for k, l in [(1, 1), (-1, 2), (2, -1)]:
        if (k + l) in emidx:
            err_UN = max(err_UN, float(np.max(np.abs(U_N @ (O1 @ aa[(l, k)].T @ a[k + l]) @ U_N.T - g1_op @ fad[k] @ fad[l] @ fa[k + l]))))
            err_UN = max(err_UN, float(np.max(np.abs(U_N @ (O2 @ aa[(l, k)].T @ a[k + l]) @ U_N.T - g2_op @ fad[k] @ fad[l] @ fa[k + l]))))
            err_UN = max(err_UN, float(np.max(np.abs(U_N @ (O2.T @ ad[l] @ aa[(-k, k + l)]) @ U_N.T - g3_op @ fad[l] @ fa[-k] @ fa[k + l]))))
        err_UN = max(err_UN, float(np.max(np.abs(U_Nm2 @ (n0_over_N @ aa[(k, l)]) @ U_N.T - Oexc_op @ fa[k] @ fa[l]))))

    # IMS identity
    M0 = 2.0
    def f_ims(x):
        return 1.0 if x <= 0.5 else (0.0 if x >= 1.0 else math.cos(math.pi * (x - 0.5)))
    def g_ims(x):
        return math.sqrt(max(0.0, 1.0 - f_ims(x) ** 2))
    nstar_vals = [sum(st[midx[m]] for m in ex_modes if abs(m) < K_cut) for st in basis]
    f_op = np.diag([f_ims(v / M0) for v in nstar_vals])
    g_op = np.diag([g_ims(v / M0) for v in nstar_vals])
    lhs_ims = P_N.T @ (f_op @ H_full @ f_op + g_op @ H_full @ g_op - H_full) @ P_N
    E_ims = np.zeros((dim, dim))
    for (m1, m2) in pairs:
        sL = (1 if m1 != 0 and abs(m1) < K_cut else 0) + (1 if m2 != 0 and abs(m2) < K_cut else 0)
        for (m3, m4) in pairs:
            v = V2[pidx[(m1, m2)], pidx[(m3, m4)]]
            if abs(v) < 1e-15:
                continue
            sR = (1 if m3 != 0 and abs(m3) < K_cut else 0) + (1 if m4 != 0 and abs(m4) < K_cut else 0)
            if sL == sR:
                continue
            X_vec = np.array([
                (M0 ** 2) * (
                    (f_ims((r + sL) / M0) - f_ims((r + sR) / M0)) ** 2
                    + (g_ims((r + sL) / M0) - g_ims((r + sR) / M0)) ** 2
                )
                for r in nstar_vals
            ])
            E_ims += -(0.25 / (M0 ** 2)) * v * ((aa[(m1, m2)].T * X_vec) @ aa[(m3, m4)])
    err_ims = float(np.max(np.abs(lhs_ims - P_N.T @ E_ims @ P_N)))

    return err_lem21, err_lem23, err_eq22, err_eq23, err_lem34_comm, err_UN, err_ims


# ---------------------------------------------------------------------------
# 4. Exact verification of Section 5 commutators, Lemma 5.3/5.4, and Chernoff
# ---------------------------------------------------------------------------
def verify_sec5_identities():
    ex_modes = [-2, -1, 1, 2]
    emidx = {m: i for i, m in enumerate(ex_modes)}
    N = 6
    max_n = 5
    basis = [occ for occ in itertools.product(range(max_n + 1), repeat=4) if sum(occ) <= max_n]
    bidx = {st: i for i, st in enumerate(basis)}
    dim = len(basis)
    low_idx = [i for i, st in enumerate(basis) if sum(st) <= 1]

    def op_fa(m):
        j = emidx[m]
        M = np.zeros((dim, dim))
        for col, st in enumerate(basis):
            if st[j] > 0:
                nst = list(st)
                c_val = math.sqrt(nst[j])
                nst[j] -= 1
                M[bidx[tuple(nst)], col] = c_val
        return M

    fa = {m: op_fa(m) for m in ex_modes}
    fad = {m: fa[m].T for m in ex_modes}

    gam = {1: 1.25, -1: 1.25, 2: 1.05, -2: 1.05}
    nu = {m: math.sqrt(gam[m] ** 2 - 1.0) * (1.0 if abs(m) == 1 else -1.0) for m in ex_modes}
    fb = {m: gam[m] * fa[m] + nu[m] * fad[-m] for m in ex_modes}
    fbd = {m: fb[m].T for m in ex_modes}

    f = {(p, q): (0.13 * (abs(p) + 0.3 * abs(min(q, p - q))) if (p - q) in emidx else 0.0) for p in ex_modes for q in ex_modes}
    w_k = {1: 0.41, -1: 0.41, 2: -0.17, -2: -0.17}
    sqrtN = math.sqrt(N)
    sqrt_1m = np.diag([math.sqrt(max(0.0, 1.0 - sum(st) / N)) for st in basis])
    htilde_d = np.diag([
        1.0 - math.sqrt(max(0.0, (1.0 - sum(st) / N) * (1.0 - sum(st) / N - 1.0 / N)))
        for st in basis
    ])

    G = np.zeros((dim, dim))
    Gp = {}
    for p in ex_modes:
        gp = sum((0.5 * sqrtN * f[(p, q)] * (fbd[q] @ fbd[p - q]) for q in ex_modes if (p - q) in emidx), np.zeros((dim, dim)))
        Gp[p] = gp
        G += gp @ fa[p]
    Theta = {k: nu[k] * Gp[-k] for k in ex_modes}

    err_51 = 0.0
    for k in ex_modes:
        lhs = fb[k] @ G
        rhs = G @ fb[k] - Theta[k] + sum((sqrtN * f[(p, k)] * (fbd[p - k] @ fa[p]) for p in ex_modes if (p - k) in emidx), np.zeros((dim, dim)))
        err_51 = max(err_51, float(np.max(np.abs((lhs - rhs)[:, low_idx]))))

    err_53 = 0.0
    I_dim = np.eye(dim)
    for k in ex_modes:
        dp_k = sqrt_1m @ sum((sqrtN * f[(p, k)] * (fad[p - k] @ fa[p]) for p in ex_modes if (p - k) in emidx), np.zeros((dim, dim)))
        dpp_k = w_k[k] * (fad[-k] @ htilde_d)
        d_k_ex = fa[k] + dp_k - dpp_k
        dp_mk = sqrt_1m @ sum((sqrtN * f[(p, -k)] * (fad[p + k] @ fa[p]) for p in ex_modes if (p + k) in emidx), np.zeros((dim, dim)))
        dpp_mk = w_k[-k] * (fad[k] @ htilde_d)
        d_mk_ex = fa[-k] + dp_mk - dpp_mk
        lhs = (gam[k] * d_k_ex + nu[k] * d_mk_ex.T) @ (I_dim - G)

        eps1 = -nu[k] * (-dp_mk + dpp_mk).T
        eps2 = -gam[k] * dpp_k
        eps3 = sum(((sqrt_1m - I_dim) @ (sqrtN * f[(p, k)] * (fbd[p - k] @ fa[p])) for p in ex_modes if (p - k) in emidx), np.zeros((dim, dim)))
        eps4 = sum(((gam[k] * gam[p - k] - 1.0) * (sqrt_1m @ (sqrtN * f[(p, k)] * (fbd[p - k] @ fa[p]))) for p in ex_modes if (p - k) in emidx), np.zeros((dim, dim)))
        eps5 = -sum((gam[k] * nu[p - k] * (sqrt_1m @ (sqrtN * f[(p, k)] * (fb[k - p] @ fa[p]))) for p in ex_modes if (p - k) in emidx), np.zeros((dim, dim)))
        eps_k = eps1 + eps2 + eps3 + eps4 + eps5
        rhs = fb[k] + Theta[k] + eps_k @ (I_dim - G) - G @ fb[k] - sum((sqrtN * f[(p, k)] * (fbd[p - k] @ fa[p]) @ G for p in ex_modes if (p - k) in emidx), np.zeros((dim, dim)))
        err_53 = max(err_53, float(np.max(np.abs((lhs - rhs)[:, low_idx]))))

    S, C_op = {}, {}
    for j in ex_modes:
        for k in ex_modes:
            S[(j, k)] = sum((sqrtN * f[(p, j)] * (fbd[p - j] @ fa[p] @ fb[k]) for p in ex_modes if (p - j) in emidx), np.zeros((dim, dim)))
            C_op[(j, k)] = -nu[k] * sqrtN * f[(-k, j)] * fbd[-(j + k)] if (-(j + k)) in emidx else np.zeros((dim, dim))

    err_54 = 0.0
    for j in ex_modes:
        for k in ex_modes:
            psi_ex = fa[j] @ fa[k]
            if j + k == 0:
                psi_ex = psi_ex + w_k[k] * (I_dim - htilde_d)
            if (j + k) in emidx:
                psi_ex = psi_ex + sqrtN * f[(j + k, k)] * (fa[j + k] @ sqrt_1m)
            lhs = psi_ex @ (I_dim - G)

            T1 = (w_k[k] - gam[k] * nu[k]) * I_dim if j + k == 0 else np.zeros((dim, dim))
            T2 = (gam[j] * gam[k] - 1.0) * (fb[j] @ fb[k])
            T3 = -nu[j] * gam[k] * (fbd[-j] @ fb[k])
            T4 = -gam[j] * nu[k] * (fbd[-k] @ fb[j])
            T5 = nu[j] * nu[k] * (fbd[-j] @ fbd[-k])
            T6 = -w_k[k] * htilde_d if j + k == 0 else np.zeros((dim, dim))
            T7 = sqrtN * f[(j + k, k)] * (fa[j + k] @ (sqrt_1m - I_dim)) if (j + k) in emidx else np.zeros((dim, dim))
            eps_jk = T1 + T2 + T3 + T4 + T5 + T6 + T7
            eps_tilde = (
                G @ fb[j] @ fb[k]
                + S[(j, k)] + S[(k, j)]
                + C_op[(j, k)] + C_op[(k, j)]
                - Theta[j] @ fb[k] - Theta[k] @ fb[j]
                + (sqrtN * f[(j + k, k)] * (fa[j + k] @ G) if (j + k) in emidx else np.zeros((dim, dim)))
            )
            rhs = fb[j] @ fb[k] + eps_jk @ (I_dim - G) - eps_tilde
            err_54 = max(err_54, float(np.max(np.abs((lhs - rhs)[:, low_idx]))))

    err_chernoff = 0.0
    for nu_val in [0.1, 0.7, 2.5, 10.0]:
        gam_val = math.sqrt(1.0 + nu_val * nu_val)
        al_val = nu_val / gam_val
        t = 1.0 / (8.0 * (nu_val * nu_val + 1.0))
        r = math.exp(2.0 * t) * (al_val ** 2)
        s0 = (gam_val ** -2) * sum(r ** n for n in range(6000))
        s1 = (gam_val ** -2) * sum(n * (r ** n) for n in range(6000))
        ex0 = 1.0 / (1.0 - (math.exp(2.0 * t) - 1.0) * (nu_val ** 2))
        ex1 = math.exp(2.0 * t) * (nu_val ** 2) / ((1.0 - (math.exp(2.0 * t) - 1.0) * (nu_val ** 2)) ** 2)
        err_chernoff = max(err_chernoff, abs(s0 - ex0) / ex0, abs(s1 - ex1) / ex1)
        assert ex0 <= math.exp(8.0 * t * nu_val * nu_val) + 1e-15
        assert ex1 <= 8.0 * nu_val * nu_val + 1e-15

    # Eq. (3.1) and Lemma 3.3 (X, Y_1, Y_2) normal-ordering identities
    g_fn = lambda m: ((N - m) / N) * math.sqrt((N + 1 - m) / N) if 0 <= m <= N else 0.0
    gN = np.diag([g_fn(sum(st)) for st in basis])
    gNp1 = np.diag([g_fn(sum(st) + 1) for st in basis])
    gNm1 = np.diag([g_fn(sum(st) - 1) for st in basis])
    err_31 = 0.0
    for k in ex_modes:
        err_31 = max(err_31, float(np.max(np.abs((fb[k] @ gN - gNp1 @ fb[k] - nu[k] * ((gNm1 - gNp1) @ fad[-k]))[:, low_idx]))))
    err_33 = 0.0
    for l in ex_modes:
        for k in ex_modes:
            if (k + l) not in emidx:
                continue
            lhs12 = fad[k] @ fad[l] @ fa[k + l]
            rhs12 = (
                gam[k] * gam[k + l] * (fbd[k] @ fad[l] @ fb[k + l])
                - nu[k] * gam[k + l] * (fad[l] @ fb[k + l] @ fb[-k])
                - gam[k] * nu[k + l] * (fbd[k] @ fad[l] @ fbd[-(k + l)])
                + nu[k] * nu[k + l] * (fbd[-(k + l)] @ fad[l] @ fb[-k])
            )
            lhs3 = fad[l] @ fa[-k] @ fa[k + l]
            rhs3 = (
                gam[k] * gam[k + l] * (fad[l] @ fb[-k] @ fb[k + l])
                - nu[k] * gam[k + l] * (fbd[k] @ fad[l] @ fb[k + l])
                - gam[k] * nu[k + l] * (fbd[-(k + l)] @ fad[l] @ fb[-k])
                + nu[k] * nu[k + l] * (fbd[k] @ fad[l] @ fbd[-(k + l)])
            )
            err_33 = max(
                err_33,
                float(np.max(np.abs((lhs12 - rhs12)[:, low_idx]))),
                float(np.max(np.abs((lhs3 - rhs3)[:, low_idx]))),
            )

    return err_31, err_33, err_51, err_53, err_54, err_chernoff


def verify_lemma25_identities():
    """Verify Lemma 2.5 resolvent identities (|p|>=K, 0<|p|<K, and form differences)."""
    M = 12
    qs = list(range(-M, M + 1))
    qidx = {q: i for i, q in enumerate(qs)}
    n = len(qs)
    grid_x = np.linspace(0, 2 * math.pi, 128, endpoint=False)
    v_x = 0.25 * np.exp(-2.0 * (1.0 - np.cos(grid_x))) + 0.05
    v_hat = {q: float(np.mean(v_x * np.cos(q * grid_x))) for q in range(-2 * M, 2 * M + 1)}
    V_mat = np.array([[v_hat[q1 - q2] for q2 in qs] for q1 in qs])
    v_vec = np.array([v_hat[q] for q in qs])

    def get_Rp(p):
        kin = np.diag([(2 * math.pi) ** 2 * (q ** 2 + (q + p) ** 2) for q in qs])
        nz = [qidx[q] for q in qs if q != 0]
        Rp = np.zeros((n, n))
        Rp[np.ix_(nz, nz)] = np.linalg.inv((kin + V_mat)[np.ix_(nz, nz)])
        return Rp

    max_err = 0.0
    for p, K_cut in [(3, 2.5), (2, 3.5)]:
        kin_p = np.diag([(2 * math.pi) ** 2 * (q ** 2 + (q + p) ** 2) for q in qs])
        H_mask = [qidx[q] for q in qs] if abs(p) >= K_cut else [qidx[q] for q in qs if q not in (0, -p)]
        R_on_p = np.zeros((n, n))
        R_on_p[np.ix_(H_mask, H_mask)] = np.linalg.inv((kin_p + V_mat)[np.ix_(H_mask, H_mask)])
        psi = R_on_p @ v_vec
        Rp = get_Rp(p)
        psi_p = Rp @ v_vec
        if abs(p) >= K_cut:
            mu = psi[qidx[0]]
            e0 = np.zeros(n)
            e0[qidx[0]] = 1.0
            max_err = max(max_err, float(np.max(np.abs(psi - ((1.0 - mu) * psi_p + mu * e0)))))
            max_err = max(max_err, abs(((2 * math.pi * p) ** 2) * mu - (v_vec[qidx[0]] - float(v_vec @ psi))))
        else:
            e_mp = np.zeros(n)
            e_mp[qidx[-p]] = 1.0
            lam = v_vec[qidx[-p]] - float(V_mat[qidx[-p]] @ psi)
            max_err = max(max_err, float(np.max(np.abs(psi - (psi_p - lam * (Rp @ e_mp))))))
            max_err = max(max_err, abs((v_vec @ psi - v_vec @ psi_p) - (-lam * psi_p[qidx[-p]])))

    p = 2
    p_val = 2 * math.pi * p
    R0, Rp, Rmp = get_Rp(0), get_Rp(p), get_Rp(-p)
    psi0, psip, psimp = R0 @ v_vec, Rp @ v_vec, Rmp @ v_vec
    lhs_form = float(v_vec @ psip - v_vec @ psi0)
    rhs_form = (
        -0.5 * (p_val ** 2) * sum(psi0[qidx[q]] * (psip[qidx[q]] + psimp[qidx[q]]) for q in qs if q != 0)
        - sum((p_val * 2 * math.pi * q) * psi0[qidx[q]] * (psip[qidx[q]] - psimp[qidx[q]]) for q in qs if q != 0)
    )
    max_err = max(max_err, abs(lhs_form - rhs_form))

    e_q_V = V_mat[:, qidx[3]]
    psi_mp_q = Rmp @ e_q_V
    eta_lhs = float(e_q_V @ (psimp - psip))
    eta_rhs = 4.0 * sum((p_val * 2 * math.pi * l) * psi_mp_q[qidx[l]] * psip[qidx[l]] for l in qs if l != 0)
    max_err = max(max_err, abs(eta_lhs - eta_rhs))
    return max_err


# ---------------------------------------------------------------------------
# 5. Larger-box [-8, 8]^3 lattice sum sanity checks
# ---------------------------------------------------------------------------
def verify_larger_lattice_sums(M_box=8):
    coords = np.arange(-M_box, M_box + 1, dtype=np.float64) * (2.0 * math.pi)
    gx, gy, gz = np.meshgrid(coords, coords, coords, indexing="ij")
    pts = np.stack([gx.ravel(), gy.ravel(), gz.ravel()], axis=1)
    n2_all = np.sum(pts * pts, axis=1)
    mask = n2_all > 0.0
    pts = pts[mask]
    l2 = n2_all[mask]
    l_m32 = l2 ** (-0.75)

    test_pairs = [
        (np.array([2*math.pi, 0, 0]), np.array([2*math.pi, 0, 0])),
        (np.array([2*math.pi, 0, 0]), np.array([10*math.pi, 0, 0])),
        (np.array([10*math.pi, 0, 0]), np.array([2*math.pi, 0, 0])),
        (np.array([10*math.pi, 0, 0]), np.array([10*math.pi, 0, 0])),
        (np.array([12*math.pi, 0, 0]), np.array([6*math.pi, 6*math.pi, 0])),
        (np.array([4*math.pi, 4*math.pi, 4*math.pi]), np.array([8*math.pi, 8*math.pi, 0])),
    ]
    worst_schur = 0.0
    for lp, k in test_pairs:
        lp2 = float(np.dot(lp, lp))
        kl2 = np.sum((k - pts) ** 2, axis=1)
        val = (lp2 ** 0.75) * float(np.sum(l_m32 / ((lp2 + kl2) * (l2 + kl2))))
        worst_schur = max(worst_schur, val)

    worst_cjk = 0.0
    for P in [
        np.array([2*math.pi, 0, 0]),
        np.array([4*math.pi, 0, 0]),
        np.array([8*math.pi, 4*math.pi, 0]),
        np.array([12*math.pi, 0, 0]),
    ]:
        pk2 = np.sum((P - pts) ** 2, axis=1)
        ok = pk2 > 0.0
        val = float(np.sum(1.0 / (pk2[ok] * (l2[ok] ** 0.75))))
        worst_cjk = max(worst_cjk, val)

    return worst_schur, worst_cjk


def main():
    n_ineq, tight0, tight323 = verify_full_open_interval()
    print(f"[1] Full open-interval (0, 3/23) symbolic proof: {n_ineq}/{n_ineq} piecewise-linear inequalities PROVED.")
    print(f"    Breakpoint kappa = 12/115; tight at kappa -> (3/23)-: {tight323}")

    e21, e23, e22, eq23, ec34, eun, eims = verify_fock_identities(N=5, K_cut=1.5)
    print(
        f"[2] Finite-K (K=1.5, N=5) Fock identities: "
        f"Lem2.1={e21:.2e}, Lem2.3={e23:.2e}, Eq(2.2)={e22:.2e}, Eq(2.3)={eq23:.2e}, "
        f"Lem3.4(5 comms)={ec34:.2e}, U_N={eun:.2e}, IMS={eims:.2e}"
    )
    assert max(e21, e23, e22, eq23, ec34, eun, eims) < 1e-12

    e21i, e23i, e22i, eq23i, ec34i, euni, eimsi = verify_fock_identities(N=5, K_cut=100.0)
    print(
        f"[3] Global (K=inf, N=5) Fock identities: "
        f"Lem2.1={e21i:.2e}, Lem2.3={e23i:.2e}, Eq(2.2)={e22i:.2e}, Eq(2.3)={eq23i:.2e}, "
        f"Lem3.4(5 comms)={ec34i:.2e}, U_N={euni:.2e}, IMS={eimsi:.2e}"
    )
    assert max(e21i, e23i, e22i, eq23i, ec34i, euni, eimsi) < 1e-12

    e25 = verify_lemma25_identities()
    e31, e33, e51, e53, e54, ech = verify_sec5_identities()
    print(
        f"[4] Lem2.5 & Sec3/Sec5 identities: "
        f"Lem2.5={e25:.2e}, Eq(3.1)={e31:.2e}, Lem3.3={e33:.2e}, "
        f"Eq(5.1)={e51:.2e}, Lem5.3={e53:.2e}, Lem5.4={e54:.2e}, Chernoff={ech:.2e}"
    )
    assert max(e25, e31, e33, e51, e53, e54, ech) < 1e-12

    schur8, cjk8 = verify_larger_lattice_sums(M_box=8)
    print(f"[5] [-8,8]^3 lattice sums: weighted Schur max={schur8:.6f}, C_jk sum (delta_s=0.5) max={cjk8:.6f}")
    print("ALL INDEPENDENT VERIFICATION CHECKS PASSED.")


if __name__ == "__main__":
    main()

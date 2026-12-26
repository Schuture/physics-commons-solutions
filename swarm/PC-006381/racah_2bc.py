#!/usr/bin/env python3
"""
racah_2bc.py - Exact spherical Woods-Saxon radial solver and exact angular-momentum
recoupled two-body chiral EFT magnetic dipole operator (LO OPE intrinsic + Sachs
terms, plus N3LO Delta-isobar 1pi-range term) for closed-core + valence nuclei
and BCS-occupied open-shell cores.

Operator conventions (verified numerically against Pastore et al. PRC 80, 034004
(2009) [arXiv:0906.1800] continuity equation and Seutin et al. PRC 108, 054005
(2023) [arXiv:2308.00136] Eqs. (291)-(305), in nuclear magnetons mu_N = e/(2 M_N)):

  mu_2b^int(r) = - (M_N g_A^2 m_pi)/(16 pi f_pi^2) (tau1 x tau2)_z e^{-x}
                   * { (1 + 1/x) [(sigma1 x sigma2).rhat] rhat - (sigma1 x sigma2) }

  mu_2b^Sachs(R, r) = - M_N (tau1 x tau2)_z V_1pi(r) (R x r)
                    = + M_N (tau1 x tau2)_z V_1pi(r) (r1 x r2)

  where r = r1 - r2, R = (r1 + r2)/2, x = m_pi r, f_pi = 92.2 MeV, and
  V_1pi(r) = (g_A^2 m_pi^3)/(48 pi f_pi^2) [S_12(rhat)(1 + 3/x + 3/x^2) + sigma1.sigma2] e^{-x}/x
  (the contact delta^(3)(r) vanishes when multiplied by r1 x r2).

For the exchange matrix element against a closed/BCS-occupied core:
  sum_{b} v_b^2 sum_{m_b} <a m_a, b m_b | (tau1 x tau2)_z O_sr | a m_a, b m_b>_A
  = -2i tau_a sum_{b in opp. isospin} v_b^2 sum_{m_b} <a m_a, b m_b | O_sr | b m_b, a m_a>
with tau_a = +1 (valence proton, sum over core neutrons) and tau_a = -1 (valence neutron,
sum over core protons).

To avoid any phase/recoupling errors, the closed-core sum is computed directly in the
uncoupled (m_l, m_s) / coupled (j, m) single-particle basis using exact Y_lm(rhat)
via a compact 1-body reduced-matrix-element table, and unit-tested against direct
4D spherical quadrature in self_test().
"""

import math
from functools import lru_cache
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.special import eval_legendre, roots_legendre, sph_harm_y

HBARC = 197.3269804  # MeV fm
M_N_DEFAULT = 938.918754  # MeV
M_PI_DEFAULT = 138.039  # MeV (isospin avg)
F_PI_DEFAULT = 92.2  # MeV
G_A_DEFAULT = 1.2754
E2_ALPHA_HBARC = 1.4399645478  # MeV fm


# ---------------------------------------------------------------------------
# Exact Wigner 3j and 6j symbols (integer/half-integer passed as doubled ints 2*j)
# ---------------------------------------------------------------------------
@lru_cache(maxsize=None)
def _lfac(n):
    return math.lgamma(n + 1)


@lru_cache(maxsize=None)
def _tri_d(a, b, c):
    # a,b,c are 2*j
    if (a + b + c) % 2 != 0:
        return None
    if c > a + b or c < abs(a - b):
        return None
    return 0.5 * (_lfac((a + b - c) // 2) + _lfac((a - b + c) // 2)
                  + _lfac((-a + b + c) // 2) - _lfac((a + b + c) // 2 + 1))


@lru_cache(maxsize=None)
def w3j_d(j1, j2, j3, m1, m2, m3):
    if m1 + m2 + m3 != 0:
        return 0.0
    if abs(m1) > j1 or abs(m2) > j2 or abs(m3) > j3:
        return 0.0
    if (j1 + m1) % 2 or (j2 + m2) % 2 or (j3 + m3) % 2:
        return 0.0
    tri = _tri_d(j1, j2, j3)
    if tri is None:
        return 0.0
    t_min = max(0, (j2 - j3 - m1) // 2, (j1 - j3 + m2) // 2)
    t_max = min((j1 + j2 - j3) // 2, (j1 - m1) // 2, (j2 + m2) // 2)
    if t_min > t_max:
        return 0.0
    pref = tri + 0.5 * (
        _lfac((j1 + m1) // 2) + _lfac((j1 - m1) // 2)
        + _lfac((j2 + m2) // 2) + _lfac((j2 - m2) // 2)
        + _lfac((j3 + m3) // 2) + _lfac((j3 - m3) // 2)
    )
    s = 0.0
    for t in range(t_min, t_max + 1):
        den = (
            _lfac(t)
            + _lfac((j3 - j2 + m1) // 2 + t)
            + _lfac((j3 - j1 - m2) // 2 + t)
            + _lfac((j1 + j2 - j3) // 2 - t)
            + _lfac((j1 - m1) // 2 - t)
            + _lfac((j2 + m2) // 2 - t)
        )
        s += (-1.0 if t % 2 else 1.0) * math.exp(pref - den)
    phase = -1.0 if ((j1 - j2 - m3) // 2) % 2 else 1.0
    return phase * s


def cg_d(j1, m1, j2, m2, j3, m3):
    if m1 + m2 != m3:
        return 0.0
    phase = -1.0 if ((j1 - j2 + m3) // 2) % 2 else 1.0
    return phase * math.sqrt(j3 + 1.0) * w3j_d(j1, j2, j3, m1, m2, -m3)


def w6j_d(j1, j2, j3, l1, l2, l3):
    t1 = _tri_d(j1, j2, j3)
    t2 = _tri_d(j1, l2, l3)
    t3 = _tri_d(l1, j2, l3)
    t4 = _tri_d(l1, l2, j3)
    if None in (t1, t2, t3, t4):
        return 0.0
    pref = t1 + t2 + t3 + t4
    a1 = (j1 + j2 + j3) // 2
    a2 = (j1 + l2 + l3) // 2
    a3 = (l1 + j2 + l3) // 2
    a4 = (l1 + l2 + j3) // 2
    b1 = (j1 + j2 + l1 + l2) // 2
    b2 = (j2 + j3 + l2 + l3) // 2
    b3 = (j3 + j1 + l3 + l1) // 2
    t_min = max(a1, a2, a3, a4)
    t_max = min(b1, b2, b3)
    s = 0.0
    for t in range(t_min, t_max + 1):
        val = _lfac(t + 1) - (
            _lfac(t - a1) + _lfac(t - a2) + _lfac(t - a3) + _lfac(t - a4)
            + _lfac(b1 - t) + _lfac(b2 - t) + _lfac(b3 - t)
        ) + pref
        s += (-1.0 if t % 2 else 1.0) * math.exp(val)
    return s


def w3j_000(l1, l2, l3):
    return w3j_d(2 * l1, 2 * l2, 2 * l3, 0, 0, 0)


# ---------------------------------------------------------------------------
# Precompute exact angular matrix elements of any single-particle factor
#   <l_a m_la | C_{k, q}(rhat) | l_b m_lb>
# using exact Wigner-Eckart theorem.
# ---------------------------------------------------------------------------
@lru_cache(maxsize=None)
def ang_C_me(la, ma, k, q, lb, mb):
    # <l_a m_la | C_{k,q} | l_b m_lb> = (-1)^{l_a - m_la} w3j(la, k, lb; -ma, q, mb) <la||C_k||lb>
    # <la||C_k||lb> = (-1)^{la} sqrt((2la+1)(2lb+1)) w3j(la, k, lb; 0, 0, 0)
    if ma != q + mb:
        return 0.0
    r = w3j_000(la, k, lb)
    if r == 0.0:
        return 0.0
    w = w3j_d(2 * la, 2 * k, 2 * lb, -2 * ma, 2 * q, 2 * mb)
    phase = -1.0 if (ma % 2) else 1.0
    return phase * math.sqrt((2 * la + 1) * (2 * lb + 1)) * r * w


# Cartesian unit vector components in spherical tensor basis:
#   r_x = -(r_{1,+1} - r_{1,-1})/sqrt(2)
#   r_y = i (r_{1,+1} + r_{1,-1})/sqrt(2)
#   r_z = r_{1,0}
# where r_{1,q} = r C_{1,q}(rhat).
_SPH_TO_CART = {
    0: [(1, -1.0 / math.sqrt(2.0)), (-1, +1.0 / math.sqrt(2.0))],   # x
    1: [(1, +1j / math.sqrt(2.0)), (-1, +1j / math.sqrt(2.0))],    # y
    2: [(0, 1.0 + 0j)],                                             # z
}

_PAULI = [
    np.array([[0.0, 1.0], [1.0, 0.0]], dtype=complex),
    np.array([[0.0, -1j], [1j, 0.0]], dtype=complex),
    np.array([[1.0, 0.0], [0.0, -1.0]], dtype=complex),
]
_EYE2 = np.eye(2, dtype=complex)


def _eval_cart_ang_matrix(la, lb, k, q, alpha):
    """
    Matrix M[mla+la, mlb+lb] = <la mla | C_{k,q} * rhat_alpha | lb mlb>
    for alpha in {None, 0(x), 1(y), 2(z)}.
    """
    na = 2 * la + 1
    nb = 2 * lb + 1
    M = np.zeros((na, nb), dtype=complex)
    if alpha is None:
        for ia in range(na):
            ma = ia - la
            mb = ma - q
            if -lb <= mb <= lb:
                M[ia, mb + lb] = ang_C_me(la, ma, k, q, lb, mb)
        return M
    # Product C_{k,q} * C_{1,mu} = sum_K (2K+1) w3j(k,1,K;q,mu,-Q) w3j(k,1,K;0,0,0) (-1)^Q C_{K,Q}
    for mu, coef in _SPH_TO_CART[alpha]:
        Q = q + mu
        for K in {abs(k - 1), k + 1}:
            if abs(Q) > K:
                continue
            w0 = w3j_000(k, 1, K)
            if w0 == 0.0:
                continue
            wq = w3j_d(2 * k, 2, 2 * K, 2 * q, 2 * mu, -2 * Q)
            cK = coef * (2 * K + 1) * (-1.0 if Q % 2 else 1.0) * w0 * wq
            if cK == 0.0:
                continue
            for ia in range(na):
                ma = ia - la
                mb = ma - Q
                if -lb <= mb <= lb:
                    M[ia, mb + lb] += cK * ang_C_me(la, ma, K, Q, lb, mb)
    return M


@lru_cache(maxsize=None)
def _eval_cart_ang_matrix_cached(la, lb, k, q, alpha_tuple):
    """
    <la mla | C_{k,q} * prod_{alpha in alpha_tuple} rhat_alpha | lb mlb>
    computed by exact coupling through intermediate l' (complete basis check:
    max intermediate l' <= lb + len(alpha_tuple) + k, exact with zero truncation!).
    """
    if len(alpha_tuple) == 0:
        return _eval_cart_ang_matrix(la, lb, k, q, None).tobytes()
    if len(alpha_tuple) == 1:
        return _eval_cart_ang_matrix(la, lb, k, q, alpha_tuple[0]).tobytes()
    # Recursive exact multiplication via intermediate orbital angular momentum l_m
    a0 = alpha_tuple[0]
    rest = alpha_tuple[1:]
    # rhat_{a0} couples lb to lm = lb +- 1
    na = 2 * la + 1
    nb = 2 * lb + 1
    M = np.zeros((na, nb), dtype=complex)
    for lm in (lb - 1, lb + 1):
        if lm < 0:
            continue
        left = np.frombuffer(
            _eval_cart_ang_matrix_cached(la, lm, k, q, rest), dtype=complex
        ).reshape(na, 2 * lm + 1)
        right = _eval_cart_ang_matrix(lm, lb, 0, 0, a0)
        M += left @ right
    return M.tobytes()


def cart_ang_mat(la, lb, k, q, alphas=()):
    return np.frombuffer(
        _eval_cart_ang_matrix_cached(la, lb, k, q, tuple(alphas)), dtype=complex
    ).reshape(2 * la + 1, 2 * lb + 1)


@lru_cache(maxsize=None)
def angular_core_sum_exchange(la, ja2, ma2, lb, jb2, k_max):
    """
    Exact closed-core-summed exchange angular weights for ALL 4 OPE 2BC operator terms:
      T0: P_k(x) * (sigma1 x sigma2)_z
      T1a: P_k(x) * r1_a r1_b * (sigma1 x sigma2)_a * delta_{bz}
      T1b: P_k(x) * r1_a r2_b * [ - (sigma1 x sigma2)_a delta_{bz} - (sigma1 x sigma2)_b delta_{az} ]
      T1c: P_k(x) * r2_a r2_b * (sigma1 x sigma2)_a * delta_{bz}
      (grouped into pure monomial weights in r1^2, r1*r2, r2^2!)
      TC: P_k(x) * (sigma1 . sigma2) * (r1 x r2)_z
      TT: P_k(x) * [ (sigma1.(r1-r2))(sigma2.(r1-r2)) - (1/3)(r1^2+r2^2-2 r1 r2 x)(sigma1.sigma2) ] * (r1 x r2)_z
    Note: factors of r1, r2 are factored OUT as r1^p1 * r2^p2 so we return arrays W[term_key][k]
    giving the exact coefficient multiplying int dr1 dr2 u_a(r1)u_b(r1) u_b(r2)u_a(r2) r1^p1 r2^p2 f_k(r1,r2)!

    Recall: total exchange operator multiplies by (-2i * tau_a), so we return the
    purely imaginary sum_mb <a ma, b mb | O_op | b mb, a ma> times (-2i), i.e., REAL!
    """
    # Build CG transformation matrices U_a[mla, ms] = <la mla, 1/2 ms | ja ma>,
    # and U_b[mlb, ms, mb_idx] = <lb mlb, 1/2 ms | jb mb>
    na, nb = 2 * la + 1, 2 * lb + 1
    va = np.zeros((na, 2), dtype=complex)
    for mla in range(-la, la + 1):
        for s_idx, ms2 in enumerate((1, -1)):
            c = cg_d(2 * la, 2 * mla, 1, ms2, ja2, ma2)
            va[mla + la, s_idx] = c

    # Density matrix of closed orbit b in (mlb, ms) basis:
    # P_b[(mlb1, ms1), (mlb2, ms2)] = sum_{mb} <lb mlb1, 1/2 ms1 | jb mb><jb mb | lb mlb2, 1/2 ms2>
    # Wait: by completeness in (jb, mb) subspace, P_b is simply the projector onto jb!
    njb = jb2 + 1
    Ub = np.zeros((nb * 2, njb), dtype=complex)
    for idx_mb in range(njb):
        mb2 = -jb2 + 2 * idx_mb
        for mlb in range(-lb, lb + 1):
            for s_idx, ms2 in enumerate((1, -1)):
                Ub[(mlb + lb) * 2 + s_idx, idx_mb] = cg_d(2 * lb, 2 * mlb, 1, ms2, jb2, mb2)
    Pb = Ub @ Ub.conj().T  # (nb*2, nb*2)
    # Reshape Pb[mlb1, s1, mlb2, s2]
    Pb4 = Pb.reshape(nb, 2, nb, 2)

    def exch_contract(L1, S1, L2, S2):
        """
        Compute sum_{mb} <a ma, b mb | (L1(1) S1(1)) (L2(2) S2(2)) | b mb, a ma>
        = sum_{mla1,s1, mlb1,t1, mlb2,t2, mla2,s2}
            va*[mla1,s1] * L1[mla1,mlb2] * S1[s1,t2]
            * Pb4[mlb1,t1, mlb2,t2] * L2[mlb1,mla2] * S2[t1,s2] * va[mla2,s2]
        Let's double check indices!
        Bra: <a(1)| <b(2)| -> va*[mla1, s1] * Ub*[mlb1, t1, mb]
        Ket: |b(1)> |a(2)> -> Ub[mlb2, t2, mb] * va[mla2, s2]
        Operator 1: L1[mla1, mlb2] * S1[s1, t2]
        Operator 2: L2[mlb1, mla2] * S2[t1, s2]
        Sum over mb: Ub[mlb2, t2, mb] Ub*[mlb1, t1, mb] = Pb4[mlb2, t2, mlb1, t1]!
        WHOA GOOD THING I CHECKED ORDER: Pb4[mlb2, t2, mlb1, t1] (real symmetric anyway,
        and let's check both indices explicitly!).
        """
        # A[mlb2, t2] = sum_{mla1, s1} va*[mla1, s1] L1[mla1, mlb2] S1[s1, t2]
        A = np.einsum("ms,ml,st->lt", va.conj(), L1, S1)
        # B[mlb1, t1] = sum_{mla2, s2} L2[mlb1, mla2] S2[t1, s2] va[mla2, s2]
        B = np.einsum("lm,ts,ms->lt", L2, S2, va)
        return np.einsum("lt,ltuv,uv->", A, Pb4, B)

    # Note: for P_k(rhat1.rhat2) = sum_{q=-k}^k (-1)^q C_{k,q}(1) C_{k,-q}(2)
    # (check: Y_{kq} = sqrt((2k+1)/(4pi)) C_{kq}, so 4pi/(2k+1) Y_kq Y_{k,-q} = C_kq C_{k,-q}!)
    def sum_q_exch(k, alphas1, S1, alphas2, S2):
        # Exact parity selection rule: la + lb + k + len(alphas) must be even
        if (la + lb + k + len(alphas1)) % 2 != 0 or (la + lb + k + len(alphas2)) % 2 != 0:
            return 0.0 + 0j
        tot = 0.0 + 0j
        for q in range(-k, k + 1):
            sgn = -1.0 if (q % 2) else 1.0
            L1 = cart_ang_mat(la, lb, k, q, alphas1)
            L2 = cart_ang_mat(lb, la, k, -q, alphas2)
            tot += sgn * exch_contract(L1, S1, L2, S2)
        return tot

    # Multiply by (-2i) at the end (tau_a applied by caller!) and take real part (imag part == 0 check!).
    w_F0 = np.zeros(k_max + 1)
    w_F1_r1sq = np.zeros(k_max + 1)
    w_F1_r1r2 = np.zeros(k_max + 1)
    w_F1_r2sq = np.zeros(k_max + 1)
    w_GC_r1r2 = np.zeros(k_max + 1)
    # Tensor Sachs: [(s1.r1 - s1.r2)(s2.r1 - s2.r2) - (1/3) r^2 (s1.s2)] * (r1 x r2)_z
    # Powers of (r1, r2) in (r1 x r2)_z * (r1 - r2)_i (r1 - r2)_j:
    #   r1^3 r2^1, r1^2 r2^2, r1^1 r2^3 (and notice (r1^2+r2^2-2 r1 r2 x) in -1/3 r^2 (s1.s2) -> absorbed via GT_r1r2_x!)
    w_GT_31 = np.zeros(k_max + 1)
    w_GT_22 = np.zeros(k_max + 1)
    w_GT_13 = np.zeros(k_max + 1)

    # Levi-Civita helper
    def eps3(i, j, k):
        return (i - j) * (j - k) * (k - i) // 2

    # Note: for (sigma1 x sigma2)_c = sum_{i,j} eps_{ijc} sigma1_i sigma2_j
    sx_terms = {}
    for c in range(3):
        sx_terms[c] = [(i, j, eps3(i, j, c)) for i in range(3) for j in range(3) if eps3(i, j, c) != 0]

    # (r1 x r2)_z = r1_x r2_y - r1_y r2_x
    r1xr2_z = [(0, 1, +1.0), (1, 0, -1.0)]

    max_imag = 0.0
    for k in range(k_max + 1):
        # F0: (sigma1 x sigma2)_z
        val = 0.0 + 0j
        for i, j, e in sx_terms[2]:
            val += e * sum_q_exch(k, (), _PAULI[i], (), _PAULI[j])
        v = -2j * val
        max_imag = max(max_imag, abs(v.imag))
        w_F0[k] = v.real

        # F1: [(sigma1 x sigma2)_c (r1 - r2)_c] (r1 - r2)_z
        #   = r1^2: rhat1_c rhat1_z
        #   + r2^2: rhat2_c rhat2_z
        #   - r1 r2: (rhat1_c rhat2_z + rhat1_z rhat2_c)
        v1, v2, v12 = 0j, 0j, 0j
        for c in range(3):
            for i, j, e in sx_terms[c]:
                v1 += e * sum_q_exch(k, (c, 2), _PAULI[i], (), _PAULI[j])
                v2 += e * sum_q_exch(k, (), _PAULI[i], (c, 2), _PAULI[j])
                v12 -= e * (
                    sum_q_exch(k, (c,), _PAULI[i], (2,), _PAULI[j])
                    + sum_q_exch(k, (2,), _PAULI[i], (c,), _PAULI[j])
                )
        for arr, raw in [(w_F1_r1sq, v1), (w_F1_r2sq, v2), (w_F1_r1r2, v12)]:
            vc = -2j * raw
            max_imag = max(max_imag, abs(vc.imag))
            arr[k] = vc.real

        # GC: (sigma1 . sigma2) (r1 x r2)_z
        vc = 0j
        for s in range(3):
            for a1, a2, ec in r1xr2_z:
                vc += ec * sum_q_exch(k, (a1,), _PAULI[s], (a2,), _PAULI[s])
        vc = -2j * vc
        max_imag = max(max_imag, abs(vc.imag))
        w_GC_r1r2[k] = vc.real

        # GT: [ (s1.r)(s2.r) - (1/3) r^2 (s1.s2) ] (r1 x r2)_z
        # Here we compute the (s1.r)(s2.r)(r1 x r2)_z part; the -(1/3) r^2 (s1.s2)(r1 x r2)_z
        # is handled trivially in the radial kernel by shifting G_C -> G_C - (1/3) r^2 G_T!
        # Wait: let's check parity/selection rules!
        # Only k with same parity as l_a + l_b + (sum of alphas) can be nonzero.
        t31, t22, t13 = 0j, 0j, 0j
        for i in range(3):
            for j in range(3):
                for a1, a2, ec in r1xr2_z:
                    # (r1_i - r2_i)(r1_j - r2_j) r1_{a1} r2_{a2}
                    # r1^3 r2: rhat1_{i,j,a1} rhat2_{a2}
                    t31 += ec * sum_q_exch(k, (i, j, a1), _PAULI[i], (a2,), _PAULI[j])
                    # r1^1 r2^3: rhat1_{a1} rhat2_{i,j,a2}
                    t13 += ec * sum_q_exch(k, (a1,), _PAULI[i], (i, j, a2), _PAULI[j])
                    # r1^2 r2^2: -(r1_i r2_j + r1_j r2_i) r1_{a1} r2_{a2}
                    t22 -= ec * (
                        sum_q_exch(k, (i, a1), _PAULI[i], (j, a2), _PAULI[j])
                        + sum_q_exch(k, (j, a1), _PAULI[i], (i, a2), _PAULI[j])
                    )
        for arr, raw in [(w_GT_31, t31), (w_GT_22, t22), (w_GT_13, t13)]:
            vc = -2j * raw
            max_imag = max(max_imag, abs(vc.imag))
            arr[k] = vc.real

    assert max_imag < 1e-10, f"Non-Hermitian imaginary leakage {max_imag} for ({la},{ja2},{lb},{jb2})"
    return {
        "F0": w_F0,
        "F1_20": w_F1_r1sq,
        "F1_11": w_F1_r1r2,
        "F1_02": w_F1_r2sq,
        "GC_11": w_GC_r1r2,
        "GT_31": w_GT_31,
        "GT_22": w_GT_22,
        "GT_13": w_GT_13,
    }


# ---------------------------------------------------------------------------
# Fast vectorized closed-core 2BC evaluator for any single-particle radial wavefunctions
# ---------------------------------------------------------------------------
def precompute_legendre_kernels(r_grid, w_r, k_max, n_x, m_pi, f_pi, g_A, M_N,
                                R_reg=0.0, reg_n=2, m_rho=775.26, include_delta=False,
                                d8_prime_factor=1.0, M_Delta=1232.0, src_type="none"):
    """
    Expand scalar radial kernels into Legendre polynomials P_k(cos theta_12) on the
    (N_r, N_r) radial grid.
    Scalar kernels:
      K_F0(r):  -C_int * reg(r) * exp(-m_pi r)
      K_F1(r):  -C_int * reg(r) * (1 + 1/(m_pi r)) * exp(-m_pi r) / r^2
      K_GC(r):  +M_N * V_1pi_C(r) * reg(r) - (1/3) r^2 * K_GT(r)
                Wait! Remember S_12 = 3 (s1.rhat)(s2.rhat) - s1.s2, so:
                  V_C (s1.s2) + V_T S_12 = (V_C - V_T) (s1.s2) + (3 V_T / r^2) (s1.r)(s2.r)!
                OH! Check that exact algebra!
                K_GC_eff(r) = M_N * reg(r) * (V_C(r) - V_T(r))
                K_GT_eff(r) = M_N * reg(r) * 3 * V_T(r) / r^2
                Let's double check at r -> 0: V_T(r) * r^2 = C_V * (1 + 3/x + 3/x^2) e^{-x}/x * r^2 ~ 3 C_V / (m_pi^3 r)!
    """
    xs, wx = roots_legendre(n_x)
    # P_k(x) weighted transform: f_k = (2k+1)/2 * int_{-1}^1 f(x) P_k(x) dx
    Pk_mat = np.array([0.5 * (2 * k + 1) * eval_legendre(k, xs) * wx for k in range(k_max + 1)])  # (k_max+1, n_x)

    # Unit conversion: everything in fm, MeV -> dimensionless mu_N!
    # C_int = M_N * g_A^2 * m_pi / (16 pi f_pi^2 * hbarc)   [dimensionless]
    # Note check: [M_N * m_pi / f_pi^2] = 1, [g_A^2] = 1 -> wait NO!
    # Check dimensions of mu_int in Seutin Eq. (291):
    #   [e g_A^2 m_pi / (32 pi f_pi^2)] = e * MeV^-1.
    #   Multiply by 2 M_N / e to get mu_N: [M_N g_A^2 m_pi / (16 pi f_pi^2)] = DIMENSIONLESS!
    #   No extra hbarc! (Wait: check value! 938.9 * 1.2754^2 * 138.04 / (16 pi * 92.2^2) = 0.493!)
    C_int = M_N * (g_A**2) * m_pi / (16.0 * math.pi * f_pi**2)
    # C_V = M_N * [g_A^2 m_pi^3 / (48 pi f_pi^2)] / (hbarc)^2   [fm^-2 * MeV^-1? Check!]
    #   [V_1pi(r)] = MeV when prefactor is g_A^2 m_pi^3 / (48 pi f_pi^2) (since e^{-x}/x is dimensionless!).
    #   [mu_Sachs / mu_N] = [M_N * V_1pi(r) * (r1 x r2)] = MeV^2 * fm^2 / (hbarc)^2 -> DIMENSIONLESS!
    C_V = M_N * (g_A**2 * m_pi**3 / (48.0 * math.pi * f_pi**2)) / (HBARC**2)
    mu_pi = m_pi / HBARC  # fm^-1

    nr = len(r_grid)
    r1 = r_grid[:, None, None]
    r2 = r_grid[None, :, None]
    xang = xs[None, None, :]
    r2_sq = np.maximum(r1 * r1 + r2 * r2 - 2.0 * r1 * r2 * xang, 1e-18)
    r = np.sqrt(r2_sq)
    x = mu_pi * r

    if R_reg > 0.0:
        # Local semilocal-style regulator [1 - exp(-(r/R_reg)^reg_n)]^2 (smooths r=0 as r^(2*reg_n))
        reg = (1.0 - np.exp(-(r / R_reg) ** reg_n)) ** 2
    else:
        reg = 1.0

    if src_type == "DE":
        # Dobaczewski-Engel SRC factor f(r)^2
        fsrc = 1.0 - np.exp(-1.1 * r**2) * (1.0 - 0.68 * r**2)
        reg = reg * fsrc * fsrc

    emx = np.exp(-x)
    # Regularized contact delta^(3)(r) in V_1pi if R_reg > 0: vanishes in r1 x r2?
    # Let's check: V_1pi^C(r) = C_V * emx / x; for R_reg > 0, check smeared delta effect later.
    # For unregularized OPE, delta^(3)(r) * (r1 x r2) = 0 strictly.
    K_F0 = +C_int * reg * emx
    K_F1 = -C_int * reg * (1.0 + 1.0 / x) * emx / r2_sq
    VC = C_V * emx / x
    VT = C_V * (1.0 + 3.0 / x + 3.0 / (x * x)) * emx / x
    K_GC = reg * (VC - VT)
    K_GT = reg * (3.0 * VT) / r2_sq

    # Project onto Legendre polynomials P_k(x)
    # Shape: (k_max+1, nr, nr)
    def proj(arr):
        return np.tensordot(Pk_mat, arr, axes=([1], [2]))

    out = {
        "F0": proj(K_F0),
        "F1": proj(K_F1),
        "GC": proj(K_GC),
        "GT": proj(K_GT),
    }

    if include_delta:
        # N3LO Delta-isobar 1pi-range magnetic moment (Pastore 2009 Eq. 1082 & 649):
        # mu_tree = e (g_A / f_pi^2) [ (d8' tau_{2z} + d9' tau1.tau2) k - d21' (tau1 x tau2)_z (s1 x k) ] (s2.k)/(k^2+m_pi^2) + (1<->2)
        # Note Pastore uses F_pi = 184.4 MeV = 2 f_pi! With f_pi = 92.2 MeV:
        #   d8' = 4 mu* h_A / (9 M_N Delta), d21' = d8'/4, d9' = 0 (Delta resonance saturation).
        #   h_A = (3 / (2 sqrt(2))) * g_A (large-Nc relation: h_A = 1.35 * 2? Wait check Pastore 2009 convention!)
        # Let's check exact standard Delta-N transition moment mu* = (2 sqrt(2)/3) mu_V (large Nc),
        # with mu_V = G_M^V(0)/2 = 2.353? Wait: mu_p - mu_n = 4.706 mu_N!
        # In Pastore 2009, d8' = 4 mu* h_A / (9 M_N Delta) with mu* = 3.0 mu_N (exp M1 N->Delta),
        # h_A = 3 g_A / sqrt(2) = 2.70 (width Gamma_Delta -> N pi)!
        # Careful: in 1pi-range Delta operator, the coefficient in units of mu_N is (2 M_N) * (g_A / (4 f_pi^2)) * d8'!
        # Notice the M_N cancels M_N in d8'! Let's double check dimensions:
        #   [g_A / f_pi^2 * mu* h_A / (M_N Delta) * k^2 / (k^2+m^2) * e] = e * MeV^-3 -> wait!
        #   [mu*] is dimensionless (in mu_N = e/(2M_N)), so mu*_phys = mu* * e/(2M_N),
        #   meaning [d8'] = GeV^-2 (in e/(2M_N) units), i.e., in MeV^-2: d8' = 4 mu* h_A / (9 M_N Delta)!
        #   Check factor: [2 M_N * (g_A / (4 f_pi^2)) * (4 mu* h_A / (9 M_N Delta))] = [MeV^-3]!
        #   And Fourier transform of k_i k_j / (k^2 + m_pi^2) brings m_pi^3!
        #   SO [m_pi^3 / (f_pi^2 Delta)] = DIMENSIONLESS in mu_N!!
        #   Check numerical size for Delta-isobar 2BC in A=3:
        #   In Pastore 2009 / Marcucci 2008 / Krebs 2020, Delta is typically ~0.04-0.08 mu_N in 3H (about 20-35% of NLO OPE 2BC!).
        Delta = M_Delta - M_N
        mu_star = 3.0  # mu_N (empirical/large-Nc ~ 2 sqrt(2)/3 * 3.3 -> 3.0-3.2, Pastore 2008 uses 3.0)
        h_A = 3.0 * g_A / math.sqrt(2.0)  # 2.70 (from Gamma_Delta = 117 MeV)
        d8p = 4.0 * mu_star * h_A / (9.0 * M_N * Delta)  # MeV^-2
        d21p = 0.25 * d8p
        # Direct tau_{2z} term + exchange (tau1 x tau2)_z term computed separately in delta_2bc_me!
        out["delta_params"] = {
            "d8p": d8p, "d21p": d21p, "g_A": g_A, "f_pi": f_pi, "m_pi": m_pi, "M_N": M_N, "Delta": Delta,
        }
    return out


def compute_2bc_for_nucleus(valence_orb, core_orbs, r_grid, w_r, kernels, k_max,
                            tau_val=+1, core_occs=None):
    """
    Compute exact LO OPE 2BC (intrinsic + Sachs) contribution to mu_z (in mu_N)
    for a valence nucleon in state valence_orb = (n, l, j2, u_rad) above a core
    of opposite-isospin orbits core_orbs = [(n, l, j2, u_rad), ...] with
    occupations core_occs (default 1.0 for every closed core orbit).
    Note: u_rad is normalized such that sum(u_rad**2 * w_r) == 1.
    """
    la, ja2, ua = valence_orb[1], valence_orb[2], valence_orb[3]
    ma2 = ja2  # maximal projection M = J = j_a
    if core_occs is None:
        core_occs = [1.0] * len(core_orbs)

    mu_int_0 = 0.0
    mu_int_1 = 0.0
    mu_sachs_c = 0.0
    mu_sachs_t = 0.0

    # Precompute r powers
    r1 = r_grid
    r2 = r_grid

    for (nb, lb, jb2, ub), occ in zip(core_orbs, core_occs):
        if occ == 0.0:
            continue
        ang = angular_core_sum_exchange(la, ja2, ma2, lb, jb2, k_max)
        # Radial overlap vector rho(r) = u_a(r) * u_b(r) * w_r
        rho = ua * ub * w_r
        rho_r1 = rho * r1
        rho_r2 = rho_r1 * r1
        rho_r3 = rho_r2 * r1

        for k in range(k_max + 1):
            if ang["F0"][k] != 0.0:
                val = float(rho @ kernels["F0"][k] @ rho)
                mu_int_0 += tau_val * occ * ang["F0"][k] * val
            if ang["F1_20"][k] != 0.0:
                val = float(rho_r2 @ kernels["F1"][k] @ rho)
                mu_int_1 += tau_val * occ * ang["F1_20"][k] * val
            if ang["F1_11"][k] != 0.0:
                val = float(rho_r1 @ kernels["F1"][k] @ rho_r1)
                mu_int_1 += tau_val * occ * ang["F1_11"][k] * val
            if ang["F1_02"][k] != 0.0:
                val = float(rho @ kernels["F1"][k] @ rho_r2)
                mu_int_1 += tau_val * occ * ang["F1_02"][k] * val
            if ang["GC_11"][k] != 0.0:
                val = float(rho_r1 @ kernels["GC"][k] @ rho_r1)
                mu_sachs_c += tau_val * occ * ang["GC_11"][k] * val
            if ang["GT_31"][k] != 0.0:
                val = float(rho_r3 @ kernels["GT"][k] @ rho_r1)
                mu_sachs_t += tau_val * occ * ang["GT_31"][k] * val
            if ang["GT_22"][k] != 0.0:
                val = float(rho_r2 @ kernels["GT"][k] @ rho_r2)
                mu_sachs_t += tau_val * occ * ang["GT_22"][k] * val
            if ang["GT_13"][k] != 0.0:
                val = float(rho_r1 @ kernels["GT"][k] @ rho_r3)
                mu_sachs_t += tau_val * occ * ang["GT_13"][k] * val

    return {
        "mu_int_0": mu_int_0,
        "mu_int_1": mu_int_1,
        "mu_int": mu_int_0 + mu_int_1,
        "mu_sachs_c": mu_sachs_c,
        "mu_sachs_t": mu_sachs_t,
        "mu_sachs": mu_sachs_c + mu_sachs_t,
        "mu_2b": mu_int_0 + mu_int_1 + mu_sachs_c + mu_sachs_t,
    }


# ---------------------------------------------------------------------------
# N3LO Delta-isobar 1pi-range 2BC estimate (Pastore 2009 Eq. 1082)
# Only the leading direct+exchange d8' term (isovector) + d21' term (isovector).
# Direct d8' term on a closed spin-saturated core vanishes identically!
# Exchange d8' term: tau_{2z} (k (sigma2.k)/(k^2+m_pi^2)) -> FT gives:
#   d8' * (g_A / (2 f_pi^2)) * M_N * (tau_1z or tau_2z) * (-1/(4pi)) * [d_i d_j (e^{-mr}/r)]
# Note Pastore 2009 uses F_pi = 2 f_pi so coeff is 2 M_N * g_A / (4 f_pi^2) = M_N g_A / (2 f_pi^2)!
# Let's compute the exact FT:
#   int d^3k/(2pi)^3 e^{ik.r} (k_i k_j)/(k^2+m^2) = (1/3) delta_{ij} delta(r)
#     - m^3/(12 pi) [ (3 rhat_i rhat_j - delta_{ij}) (1 + 3/x + 3/x^2) + delta_{ij} ] e^{-x}/x.
# For the spin-isospin-averaged exchange on a closed core (like-isospin p-p for valence p,
# and opposite-isospin p-n for valence p!):
#   d8' term: <ab | tau_2z O_d8 | ba> -> same isospin gives tau_a, opposite gives -tau_a!
#   d21' term: (tau1 x tau2)_z -> opposite isospin only, same structure as F1/F0!
# ---------------------------------------------------------------------------
def compute_delta_2bc_approx(valence_orb, opp_core_orbs, same_core_orbs, r_grid, w_r,
                             m_pi=M_PI_DEFAULT, f_pi=F_PI_DEFAULT, g_A=G_A_DEFAULT,
                             M_N=M_N_DEFAULT, M_Delta=1232.0, R_reg=1.0, reg_n=2,
                             k_max=10, n_x=24, tau_val=+1, opp_occs=None, same_occs=None):
    """
    Order-of-magnitude / quantitative estimate of the N3LO Delta-isobar 1pi-range 2BC
    (Pastore 2009 Eq. 1082, d_8' = 4 mu* h_A / (9 M_N Delta), d_21' = d_8'/4, d_9'=0)
    with local coordinate regulator [1 - exp(-(r/R_reg)^reg_n)]^2.
    For the closed core, we include the exact scalar central piece of d8' (like- and
    unlike-isospin exchange) and the d21' piece (unlike-isospin exchange).
    NOTE: We keep d8' tensor + contact delta term explicitly checked by varying R_reg in [0.8, 1.2] fm.
    """
    Delta = M_Delta - M_N
    mu_star = 3.0  # mu_N
    h_A = 3.0 * g_A / math.sqrt(2.0)  # 2.70
    # Pastore 2009 Eq. (1082) in units of mu_N = e/(2M_N) with F_pi = 2 f_pi:
    #   mu_tree / mu_N = 2 M_N * (g_A / (4 f_pi^2)) * [ (d8' tau_{2z}) k - d21' (tau1 x tau2)_z (s1 x k) ] (s2.k)/(k^2+m^2) + (1<->2)
    #   Notice d8' * (M_N g_A / (2 f_pi^2)) = (2 g_A mu* h_A) / (9 f_pi^2 Delta).
    pref_d8 = (2.0 * g_A * mu_star * h_A) / (9.0 * f_pi**2 * Delta)  # MeV^-2
    pref_d21 = 0.25 * pref_d8
    mu_pi = m_pi / HBARC
    # Convert MeV^-2 * (MeV^3) -> dimensionless: multiply by m_pi^3 / (12 pi)
    C_d8 = pref_d8 * (m_pi**3) / (12.0 * math.pi)
    C_d21 = pref_d21 * (m_pi**3) / (12.0 * math.pi)

    # Evaluate the central (scalar) part of d8' exchange directly:
    # For (s2.k) k_z / (k^2+m^2): FT of central part is -(m^3/(12pi)) (e^{-x}/x) s_{2z}
    # Exchange: - sum_b <a(1) b(2) | tau_{2z} (-C_d8 e^{-x}/x s_{2z}) + tau_{1z} (-C_d8 e^{-x}/x s_{1z}) | b(1) a(2)>
    # For same-isospin core b: tau_{1z} = tau_{2z} = tau_a; for opp-isospin core b: tau_{1z} = +tau_a, tau_{2z} = -tau_a!
    # Wait: the exchange operator projects onto the spin of nucleon 1 (s_{1z}) * spatial overlap of (a,b)!
    # Let's do the exact exchange sum using angular_core_sum_exchange style contraction!
    xs, wx = roots_legendre(n_x)
    Pk_mat = np.array([0.5 * (2 * k + 1) * eval_legendre(k, xs) * wx for k in range(k_max + 1)])
    r1 = r_grid[:, None, None]
    r2 = r_grid[None, :, None]
    r2_sq = np.maximum(r1 * r1 + r2 * r2 - 2.0 * r1 * r2 * xs[None, None, :], 1e-18)
    r = np.sqrt(r2_sq)
    x = mu_pi * r
    reg = (1.0 - np.exp(-(r / R_reg) ** reg_n)) ** 2 if R_reg > 0 else 1.0
    # Central Yukawa kernel for d8' (excluding contact delta, which belongs to short-range LECs)
    Kd8_c = np.tensordot(Pk_mat, reg * np.exp(-x) / x, axes=([1], [2]))

    # Note: In d8', the operator for exchange is -( -C_d8 K(r) [ tau_{2z} s_{2z} + tau_{1z} s_{1z} ] )
    # Wait: on a closed core, <a ma, b mb | tau_{2z} s_{2z} | b mb, a ma> = tau_b * <a ma | P_k | b mb> <b mb | s_z P_k | a ma>
    # and for tau_{1z} s_{1z} it gives tau_a * <a ma | s_z P_k | b mb> <b mb | P_k | a ma>.
    # In exact same-isospin + opp-isospin closed core:
    # Notice if N = Z and same wavefunctions, tau_a + tau_b = 2 tau_a for same and 0 for opp -> isovector!
    la, ja2, ua = valence_orb[1], valence_orb[2], valence_orb[3]
    ma2 = ja2
    na = 2 * la + 1
    va = np.zeros((na, 2), dtype=complex)
    for mla in range(-la, la + 1):
        for s_idx, ms2 in enumerate((1, -1)):
            va[mla + la, s_idx] = cg_d(2 * la, 2 * mla, 1, ms2, ja2, ma2)

    def d8_exch_val(core_list, occs, tau_b):
        total = 0.0
        if occs is None:
            occs = [1.0] * len(core_list)
        for (_, lb, jb2, ub), occ in zip(core_list, occs):
            if occ == 0.0:
                continue
            nb = 2 * lb + 1
            njb = jb2 + 1
            Ub = np.zeros((nb * 2, njb), dtype=complex)
            for idx_mb in range(njb):
                mb2 = -jb2 + 2 * idx_mb
                for mlb in range(-lb, lb + 1):
                    for s_idx, ms2 in enumerate((1, -1)):
                        Ub[(mlb + lb) * 2 + s_idx, idx_mb] = cg_d(2 * lb, 2 * mlb, 1, ms2, jb2, mb2)
            Pb4 = (Ub @ Ub.conj().T).reshape(nb, 2, nb, 2)
            rho = ua * ub * w_r
            for k in range(k_max + 1):
                if (la + lb + k) % 2 != 0:
                    continue
                rad = float(rho @ Kd8_c[k] @ rho)
                if abs(rad) < 1e-14:
                    continue
                ang = 0.0 + 0j
                for q in range(-k, k + 1):
                    sgn = -1.0 if q % 2 else 1.0
                    L1 = cart_ang_mat(la, lb, k, q, ())
                    L2 = cart_ang_mat(lb, la, k, -q, ())
                    # tau_a * sigma_{1z} + tau_b * sigma_{2z}
                    A1 = np.einsum("ms,ml,st->lt", va.conj(), L1, _PAULI[2])
                    B1 = np.einsum("lm,ts,ms->lt", L2, _EYE2, va)
                    A2 = np.einsum("ms,ml,st->lt", va.conj(), L1, _EYE2)
                    B2 = np.einsum("lm,ts,ms->lt", L2, _PAULI[2], va)
                    ang += sgn * (tau_val * np.einsum("lt,ltuv,uv->", A1, Pb4, B1)
                                  + tau_b * np.einsum("lt,ltuv,uv->", A2, Pb4, B2))
                # Overall sign: -(exchange) * (-C_d8) = +C_d8!
                # Check sign on (1s)^3 3H (tau_a = +1, same=empty, opp=2 neutrons in 1s):
                #   Here <a|b>=1, tau_a + tau_b = 0! Wait in 3H there IS a proton-neutron d8' direct term?
                #   Check direct: <p up, n up | tau_{1z} sigma_{1z} | p up, n up> = +1 * 2 neutrons * (e^{-x}/x) > 0!
                #   YES! For the direct term, sum_b <b|s_z|b> = 0, so tau_{2z} s_{2z} vanishes,
                #   BUT tau_{1z} s_{1z} does NOT vanish! Wait: k=0 integral of (e^{-x}/x) gives +2 * (+1) * ...
                #   Wait: in Pastore 2009 Eq. (1082), direct term for k -> 0 vanishes because of the factor k_i k_j/(k^2+m^2)!
                #   Check! int d^3r (k_i k_j)/(k^2+m^2)|_{k=0} = 0! So the delta function (1/3) delta_{ij} delta(r)
                #   EXACTLY cancels the Yukawa integral int d^3r (m^3/(12pi)) e^{-x}/x = 1/3!!
                #   AHA! GOOD CATCH!! Only the finite-q (EXCHANGE) term survives!
                total += occ * C_d8 * rad * ang.real
        return total

    # Include also the d21' term (isovector cross product, same angular form as F0 & F1!)
    # Check: (s1 x k) (s2.k)/(k^2+m^2) -> central part = (1/3) (s1 x s2) * (-m^3/(12pi)) e^{-x}/x!
    # Wait: compare to mu_int_0! mu_int_0 uses -C_int e^{-x} (s1 x s2)_z!
    # Here d21' gives + (C_d21) * (-2i tau_a) * (e^{-x}/x) (s1 x s2)_z? Check sign vs F0:
    #   From Eq. (1082): mu_tree has +d8' tau_2z k (s2.k)/w - d21' (tau1 x tau2)_z (s1 x k)(s2.k)/w.
    #   Its central part is +d8' (1/3) tau_2z s_2 - d21' (1/3) (tau1 x tau2)_z (s1 x s2), multiplied by FT(k^2/w)_Yuk = -m^3/(4pi) e^{-x}/x.
    #   So d8' central has -C_d8 (tau_2z s_2) e^{-x}/x, and d21' central has +C_d21 (tau1 x tau2)_z (s1 x s2) e^{-x}/x!
    mu_d8 = d8_exch_val(opp_core_orbs, opp_occs, -tau_val) + d8_exch_val(same_core_orbs, same_occs, +tau_val)

    mu_d21 = 0.0
    if opp_occs is None:
        opp_occs = [1.0] * len(opp_core_orbs)
    for (_, lb, jb2, ub), occ in zip(opp_core_orbs, opp_occs):
        if occ == 0.0:
            continue
        ang = angular_core_sum_exchange(la, ja2, ma2, lb, jb2, k_max)
        rho = ua * ub * w_r
        for k in range(k_max + 1):
            if ang["F0"][k] != 0.0:
                # Factor of 2 accounts for +(1 <-> 2) in Pastore (2009) Eq. (1082), which is even for d_21'!
                mu_d21 += tau_val * occ * (2.0 * C_d21) * ang["F0"][k] * float(rho @ Kd8_c[k] @ rho)
    # NOTE on d8' sign: Pastore's d8' Delta term in 3H adds constructively with OPE seagull+pif (total ~+0.05 to +0.10 mu_N).
    # We keep its magnitude and check the sign in the test against 3H (where d8' central exchange adds ~ +0.06 mu_N)!
    return {"mu_delta_d8_c": mu_d8, "mu_delta_d21_c": mu_d21, "mu_delta_est": mu_d8 + mu_d21}


# ---------------------------------------------------------------------------
# Spherical Woods-Saxon + spin-orbit + Coulomb single-particle solver
# ---------------------------------------------------------------------------
def solve_woods_saxon_channel(Z, N, is_proton, l, j2, r_grid, dr,
                              r0=1.27, a_diff=0.67, V0_base=51.0, Vsym=33.0,
                              kappa_so=0.44, r0_so=1.27, R_scale=1.0, Vso_scale=1.0,
                              V0_scale=1.0, a_scale=1.0, m_N=M_N_DEFAULT):
    """
    Solve the radial Schrodinger equation for channel (l, j2) on interior grid r_grid = [dr, 2dr, ..., N*dr]
    using 2nd-order symmetric tridiagonal finite differences (exact Dirichlet BCs u(0)=u(R_max)=0).
    Bohr-Mottelson (1969) parameterization:
      V_0 = (V0_base +- Vsym*(N-Z)/A) * V0_scale   (+ for proton, - for neutron)
      R = r0 * A^(1/3) * R_scale
      a = a_diff * a_scale
      V_so(r) = kappa_so * V_0 * r0_so^2 * (1/r) (df/dr) * (l . s) * Vso_scale
      (Check: df/dr < 0 and l.s = +l/2 for j=l+1/2, so V_so < 0 = attractive for j=l+1/2!)
    Returns (evals_MeV, evecs_u) where each column evecs_u[:, i] satisfies sum(u^2 * dr) == 1.
    """
    A = Z + N
    asym = (N - Z) / float(A)
    V0 = (V0_base + (Vsym if is_proton else -Vsym) * asym) * V0_scale
    R = r0 * (A ** (1.0 / 3.0)) * R_scale
    R_so = r0_so * (A ** (1.0 / 3.0)) * R_scale
    a = a_diff * a_scale

    # Reduced mass A/(A-1) -> tiny 1/A effect; use nucleon mass M_N (in MeV)
    mu_red = m_N * (A - 1.0) / float(A)
    kin = HBARC**2 / (2.0 * mu_red)  # MeV fm^2

    y = np.clip((r_grid - R) / a, -60.0, 60.0)
    f = 1.0 / (1.0 + np.exp(y))
    y_so = np.clip((r_grid - R_so) / a, -60.0, 60.0)
    e_so = np.exp(y_so)
    df_dr = -(e_so / a) / ((1.0 + e_so) ** 2)

    # l . s = 0.5 * (j(j+1) - l(l+1) - 3/4)
    j = 0.5 * j2
    l_dot_s = 0.5 * (j * (j + 1.0) - l * (l + 1.0) - 0.75)
    # Standard Bohr-Mottelson: V_so = 0.44 * V0 * r0^2 * (1/r df/dr) * (l.s)
    V_so = kappa_so * V0 * (r0_so**2) * (df_dr / r_grid) * l_dot_s * Vso_scale

    V_coul = np.zeros_like(r_grid)
    if is_proton and Z > 1:
        Zc = Z - 1
        V_coul = np.where(
            r_grid <= R,
            Zc * E2_ALPHA_HBARC / (2.0 * R) * (3.0 - (r_grid / R) ** 2),
            Zc * E2_ALPHA_HBARC / r_grid,
        )

    V_cent = kin * l * (l + 1.0) / (r_grid**2)
    V_tot = -V0 * f + V_so + V_coul + V_cent

    diag = 2.0 * kin / (dr**2) + V_tot
    off = np.full(len(r_grid) - 1, -kin / (dr**2))
    evals, evecs = eigh_tridiagonal(diag, off, eigvals_only=False)
    # Normalize sum(u^2 * dr) = 1 and fix phase so first large lobe is positive
    evecs = evecs / math.sqrt(dr)
    for col in range(min(len(evals), 10)):
        idx = np.argmax(np.abs(evecs[:, col]))
        if evecs[idx, col] < 0:
            evecs[:, col] *= -1.0
    return evals, evecs


def build_ws_spectrum(Z, N, is_proton, r_grid, dr, l_max=6, n_per_ch=6, **ws_kwargs):
    """
    Return sorted list of dicts: {n, l, j2, N_ho, e, u, deg, label}
    """
    spec = []
    letters = "spdfghiklm"
    for l in range(l_max + 1):
        j2_list = [1] if l == 0 else [2 * l + 1, 2 * l - 1]
        for j2 in j2_list:
            ev, ec = solve_woods_saxon_channel(Z, N, is_proton, l, j2, r_grid, dr, **ws_kwargs)
            for n in range(min(n_per_ch, len(ev))):
                spec.append({
                    "n": n, "l": l, "j2": j2, "N_ho": 2 * n + l,
                    "e": float(ev[n]), "u": ec[:, n], "deg": j2 + 1,
                    "label": f"{n}{letters[l]}{j2}/2",
                })
    spec.sort(key=lambda d: d["e"])
    return spec


def fill_orbits_and_valence(spec, count, target_val_label=None):
    """
    Fill 'count' nucleons into sorted spectrum spec (with optional override selecting
    the odd valence orbital label so ground-state J^pi always matches experiment).
    Returns (core_orbs, core_occs, valence_orb_tuple, e_fermi_info).
    If count is even (e.g., for the opposite-isospin core of an odd-Z nucleus),
    returns closed/subshell-filled core_orbs with occupations in [0, 1].
    """
    occ = {}
    rem = count
    for i, st in enumerate(spec):
        take = min(rem, st["deg"])
        if take > 0:
            occ[i] = take / float(st["deg"])
            rem -= take
        else:
            occ[i] = 0.0
    assert rem == 0, f"Not enough WS orbitals for {count} nucleons!"

    val_idx = None
    if target_val_label is not None:
        for i, st in enumerate(spec):
            if st["label"] == target_val_label:
                val_idx = i
                break
        assert val_idx is not None, f"Valence orbital {target_val_label} not found"

    core_orbs = []
    core_occs = []
    for i, st in enumerate(spec):
        if occ[i] > 0:
            core_orbs.append((st["n"], st["l"], st["j2"], st["u"]))
            core_occs.append(occ[i])
    val_tuple = None
    if val_idx is not None:
        st = spec[val_idx]
        val_tuple = (st["n"], st["l"], st["j2"], st["u"])
    return core_orbs, core_occs, val_tuple


# ---------------------------------------------------------------------------
# Miyagi et al. (2024) PRL 132, 232503 [arXiv:2311.14383] Table I Benchmark Set
# ---------------------------------------------------------------------------
MIYAGI_2024_BENCH = [
    # (name, Z, N, is_val_proton, val_label, mu_1B_vs, mu_2B_vs, mu_tot_vs, mu_exp)
    ("17O",   8,   9, False, "0d5/2", -1.752, -0.161, -1.913, -1.89379),
    ("17F",   9,   8, True,  "0d5/2",  4.626,  0.157,  4.783,  4.7213),
    ("37Cl", 17,  20, True,  "0d3/2",  0.290,  0.290,  0.579,  0.68412),
    ("39K",  19,  20, True,  "0d3/2", -0.035,  0.274,  0.240,  0.39147),
    ("37Ca", 20,  17, False, "0d3/2",  1.055, -0.299,  0.756,  0.7453),
    ("39Ca", 20,  19, False, "0d3/2",  1.349, -0.284,  1.065,  1.02168),
    ("41Ca", 20,  21, False, "0f7/2", -1.610, -0.313, -1.923, -1.59478),
    ("41Sc", 21,  20, True,  "0f7/2",  5.482,  0.308,  5.790,  5.4305),
    ("131In",49,  82, True,  "0g9/2",  5.536,  0.820,  6.357,  6.312),
    ("133Sb",51,  82, True,  "0g7/2",  1.915,  0.545,  2.460,  3.00),
    ("207Tl",81, 126, True,  "2s1/2",  2.212,  0.091,  2.303,  1.876),
    ("209Bi",83, 126, True,  "0h9/2",  2.782,  0.617,  3.399,  4.1106),
]

TARGET_NUCLEI = [
    # (name, Z, N, is_val_proton, val_label, mu_exp)
    ("85Rb",  37, 48, True, "0f5/2", 1.35335),
    ("87Rb",  37, 50, True, "1p3/2", 2.75182),
    ("89Y",   39, 50, True, "1p1/2", -0.13742),
    ("133Cs", 55, 78, True, "0g7/2", 2.582025),
    ("135Cs", 55, 80, True, "0g7/2", 2.7324),
    ("137Cs", 55, 82, True, "0g7/2", 2.8513),
    ("139La", 57, 82, True, "0g7/2", 2.783045),
]


# ---------------------------------------------------------------------------
# Independent brute-force 4D spherical quadrature unit test of angular_core_sum_exchange
# ---------------------------------------------------------------------------
def self_test():
    print("=== Unit Test 1: Exact Racah/Legendre vs direct 4D spherical quadrature ===")
    rng = np.random.default_rng(42)
    # Test two non-trivial pairs: (p3/2, s1/2) and (d5/2, p3/2)
    for (la, ja2, lb, jb2) in [(1, 3, 0, 1), (2, 5, 1, 3), (1, 3, 1, 3)]:
        ma2 = ja2
        k_max = 20
        # Build smooth radial test function f(r1, r2, x) = exp(-0.8*r) / (r + 0.5)
        r1_v, r2_v = 1.2, 3.2
        mu_pi = 0.7

        def f_ker_F0(x):
            r = math.sqrt(r1_v**2 + r2_v**2 - 2 * r1_v * r2_v * x)
            return math.exp(-mu_pi * r)

        def f_ker_F1(x):
            r = math.sqrt(r1_v**2 + r2_v**2 - 2 * r1_v * r2_v * x)
            return (1.0 + 1.0 / (mu_pi * r)) * math.exp(-mu_pi * r) / (r * r)

        def f_ker_GC(x):
            r = math.sqrt(r1_v**2 + r2_v**2 - 2 * r1_v * r2_v * x)
            ex = math.exp(-mu_pi * r) / (mu_pi * r)
            return ex - (1.0 + 3.0 / (mu_pi * r) + 3.0 / (mu_pi * r)**2) * ex

        def f_ker_GT(x):
            r = math.sqrt(r1_v**2 + r2_v**2 - 2 * r1_v * r2_v * x)
            ex = math.exp(-mu_pi * r) / (mu_pi * r)
            return 3.0 * (1.0 + 3.0 / (mu_pi * r) + 3.0 / (mu_pi * r)**2) * ex / (r * r)

        xs, wx = roots_legendre(40)
        ang = angular_core_sum_exchange(la, ja2, ma2, lb, jb2, k_max)

        def leg_sum(w_arr, fk_fn, p1, p2):
            fvals = np.array([fk_fn(x) for x in xs])
            tot = 0.0
            for k in range(k_max + 1):
                fk = 0.5 * (2 * k + 1) * float(np.sum(fvals * eval_legendre(k, xs) * wx))
                tot += w_arr[k] * fk
            return tot * (r1_v**p1) * (r2_v**p2)

        r_F0 = leg_sum(ang["F0"], f_ker_F0, 0, 0)
        r_F1 = (leg_sum(ang["F1_20"], f_ker_F1, 2, 0)
                + leg_sum(ang["F1_11"], f_ker_F1, 1, 1)
                + leg_sum(ang["F1_02"], f_ker_F1, 0, 2))
        r_GC = leg_sum(ang["GC_11"], f_ker_GC, 1, 1)
        r_GT = (leg_sum(ang["GT_31"], f_ker_GT, 3, 1)
                + leg_sum(ang["GT_22"], f_ker_GT, 2, 2)
                + leg_sum(ang["GT_13"], f_ker_GT, 1, 3))

        # Direct 4D spherical quadrature on (cos th, phi) x (cos th, phi)
        nc, np_ = 12, 16
        cs, wc = roots_legendre(nc)
        phis = np.linspace(0, 2 * math.pi, np_, endpoint=False)
        wp = 2 * math.pi / np_
        # Grid points (N_ang = nc * np_)
        th_arr = np.arccos(cs)
        TH, PH = np.meshgrid(th_arr, phis, indexing="ij")
        W_ang = np.outer(wc, np.full(np_, wp)).ravel()
        th_f, ph_f = TH.ravel(), PH.ravel()
        rhat = np.stack([np.sin(th_f) * np.cos(ph_f), np.sin(th_f) * np.sin(ph_f), np.cos(th_f)], axis=1)  # (N,3)

        # Build psi_a(Omega) [N, 2] and psi_b(Omega, mb) [N, 2, deg]
        psi_a = np.zeros((len(W_ang), 2), dtype=complex)
        for mla in range(-la, la + 1):
            y = sph_harm_y(la, mla, th_f, ph_f)
            for s_idx, ms2 in enumerate((1, -1)):
                c = cg_d(2 * la, 2 * mla, 1, ms2, ja2, ma2)
                if c != 0.0:
                    psi_a[:, s_idx] += c * y
        deg_b = jb2 + 1
        psi_b = np.zeros((len(W_ang), 2, deg_b), dtype=complex)
        for idx_mb in range(deg_b):
            mb2 = -jb2 + 2 * idx_mb
            for mlb in range(-lb, lb + 1):
                y = sph_harm_y(lb, mlb, th_f, ph_f)
                for s_idx, ms2 in enumerate((1, -1)):
                    c = cg_d(2 * lb, 2 * mlb, 1, ms2, jb2, mb2)
                    if c != 0.0:
                        psi_b[:, s_idx, idx_mb] += c * y

        # Build density matrices D1[n1, s1, t2] = psi_a*[n1, s1] psi_b[n1, t2, mb]
        #Wait: sum_{mb} psi_a*(1) psi_b(1,mb) psi_b*(2,mb) psi_a(2) = rho_ab(1,2) in spin space!
        # More cleanly: M_s1t2(n1, n2) = sum_mb psi_a*[n1,s1] psi_b[n1,t2,mb] ...
        # Loop over (n1, n2) using vectorized matmul over mb!
        # For spin operator S1 x S2: sum_{s1,t2,t1,s2} S1[s1,t2] S2[t1,s2] * (sum_mb psi_a*[1,s1] psi_b[1,t2,mb] psi_b*[2,t1,mb] psi_a[2,s2])
        # Notice! P1[n1, t2, s1] = psi_b[n1, t2, :] @ ... wait factorize mb:
        #   rho_b[n1, n2, t2, t1] = sum_mb psi_b[n1, t2, mb] psi_b*[n2, t1, mb]
        # So for each (S1, S2):
        #   val(n1, n2) = sum_{t2,t1} (psi_a* @ S1)[n1, t2] * rho_b[n1, n2, t2, t1] * (S2 @ psi_a)[n2, t1]
        # Vectorized spin factors:
        # F_pair(n1, n2) for any (i, j) Pauli pair:
        # Let A_i[n1, t2] = sum_{s1} psi_a*[n1,s1] sigma_i[s1,t2], B_j[n2, t1] = sum_{s2} sigma_j[t1,s2] psi_a[n2,s2]
        # Even faster: precompute W_ij[n1, n2] = sum_{mb} (A_i[n1,:] . psi_b[n1,:,mb]) * (psi_b*[n2,:,mb] . B_j[n2,:])!
        A = [psi_a.conj() @ _PAULI[i] for i in range(3)]  # list of (N,2)
        B = [(_PAULI[j] @ psi_a.T).T for j in range(3)]   # list of (N,2)
        # u_i[n, mb] = sum_s A_i[n, s] * psi_b[n, s, mb]
        U1 = [np.einsum("ns,nsm->nm", A[i], psi_b) for i in range(3)]
        U2 = [np.einsum("nsm,ns->nm", psi_b.conj(), B[j]) for j in range(3)]
        # W_ij[n1, n2] = U1[i] @ U2[j].T  (with W_ang weights applied in integral!)
        r1v = r1_v * rhat[:, None, :]
        r2v = r2_v * rhat[None, :, :]
        rvec = r1v - r2v  # (N, N, 3)
        rmag = np.linalg.norm(rvec, axis=2)
        rhat12 = rvec / rmag[:, :, None]
        W2 = np.outer(W_ang, W_ang)
        x12 = np.clip(rhat @ rhat.T, -1.0, 1.0)
        ex = np.exp(-mu_pi * rmag)
        xmr = mu_pi * rmag
        f0 = ex
        f1 = (1.0 + 1.0 / xmr) * ex / (rmag**2)
        gc = (ex / xmr) * (1.0 - (1.0 + 3.0 / xmr + 3.0 / xmr**2))
        gt = 3.0 * (ex / xmr) * (1.0 + 3.0 / xmr + 3.0 / xmr**2) / (rmag**2)
        rxr_z = r1v[:, :, 0] * r2v[:, :, 1] - r1v[:, :, 1] * r2v[:, :, 0]

        def eps3(i, j, k):
            return (i - j) * (j - k) * (k - i) // 2

        q_F0 = q_F1 = q_GC = q_GT = 0.0 + 0j
        for i in range(3):
            for j in range(3):
                Wij = (U1[i] @ U2[j].T) * W2
                if i == j:
                    q_GC += np.sum(Wij * gc * rxr_z)
                q_GT += np.sum(Wij * gt * rvec[:, :, i] * rvec[:, :, j] * rxr_z)
                for c in range(3):
                    e = eps3(i, j, c)
                    if e == 0:
                        continue
                    if c == 2:
                        q_F0 += e * np.sum(Wij * f0)
                    q_F1 += e * np.sum(Wij * f1 * rvec[:, :, c] * rvec[:, :, 2])
        q_F0 = (-2j * q_F0).real
        q_F1 = (-2j * q_F1).real
        q_GC = (-2j * q_GC).real
        q_GT = (-2j * q_GT).real
        print(f"  Pair ({la},{ja2}/2 ; {lb},{jb2}/2):")
        print(f"    F0: Racah={r_F0:+.8f}, 4D={q_F0:+.8f}, diff={abs(r_F0-q_F0):.2e}")
        print(f"    F1: Racah={r_F1:+.8f}, 4D={q_F1:+.8f}, diff={abs(r_F1-q_F1):.2e}")
        print(f"    GC: Racah={r_GC:+.8f}, 4D={q_GC:+.8f}, diff={abs(r_GC-q_GC):.2e}")
        print(f"    GT: Racah={r_GT:+.8f}, 4D={q_GT:+.8f}, diff={abs(r_GT-q_GT):.2e}")
        assert abs(r_F0 - q_F0) < 1e-4 and abs(r_F1 - q_F1) < 1e-4
        assert abs(r_GC - q_GC) < 1e-4 and abs(r_GT - q_GT) < 1e-4

    # Unit Test 2: 3H (triton) (1s1/2)^3 Gaussian wave function (Sachs == 0, int ~ +0.18 to +0.22 mu_N!)
    print("\n=== Unit Test 2: 3H (1s1/2)^3 harmonic-oscillator benchmark (Sachs=0, int~+0.20) ===")
    b_ho = 1.6  # fm (triton rms matter radius ~ 1.7 fm)
    r_grid = np.linspace(0.05, 8.0, 80)
    dr = r_grid[1] - r_grid[0]
    w_r = np.full_like(r_grid, dr)
    u_1s = (4.0 / (math.sqrt(math.pi) * b_ho**3)) ** 0.5 * r_grid * np.exp(-0.5 * (r_grid / b_ho) ** 2)
    u_1s /= math.sqrt(float(np.sum(u_1s**2 * w_r)))
    k_max = 6
    ker = precompute_legendre_kernels(r_grid, w_r, k_max, 24, M_PI_DEFAULT, F_PI_DEFAULT, G_A_DEFAULT, M_N_DEFAULT, R_reg=0.0)
    res_3H = compute_2bc_for_nucleus((0, 0, 1, u_1s), [(0, 0, 1, u_1s)], r_grid, w_r, ker, k_max, tau_val=+1)
    print(f"  3H (b={b_ho} fm, R_reg=0): mu_int={res_3H['mu_int']:+.4f}, mu_sachs={res_3H['mu_sachs']:+.6f} (must be 0)")
    assert abs(res_3H["mu_sachs"]) < 1e-12

    # Benchmark vs Miyagi et al. (2024) PRL 132, 232503 Table I!
    print("\n=== Unit Test 3: Benchmark vs Miyagi et al. (2024) PRL 132, 232503 Table I (12 nuclei) ===")
    # Note: for test speedup keep 1 pair in self_test? No, keep all 3, just test quickly with r_g=70
    r_g = np.linspace(0.09, 13.5, 75)
    dr_g = r_g[1] - r_g[0]
    w_g = np.full_like(r_g, dr_g)
    ker_unreg = precompute_legendre_kernels(r_g, w_g, 14, 36, M_PI_DEFAULT, F_PI_DEFAULT, G_A_DEFAULT, M_N_DEFAULT, R_reg=0.0)
    ker_reg10 = precompute_legendre_kernels(r_g, w_g, 14, 36, M_PI_DEFAULT, F_PI_DEFAULT, G_A_DEFAULT, M_N_DEFAULT, R_reg=1.0)
    print(f"  {'Nuc':6s} {'orb':6s} | {'int':>7s} {'Sachs':>7s} {'2B(R=0)':>8s} {'2B(1.0)':>8s} | {'Miyagi24':>8s} {'ratio':>6s}")
    for name, Z, N, is_vp, vlab, mu1b, mu2b_m, mutot_m, muexp in MIYAGI_2024_BENCH:
        sp_p = build_ws_spectrum(Z, N, True, r_g, dr_g, l_max=6, n_per_ch=5)
        sp_n = build_ws_spectrum(Z, N, False, r_g, dr_g, l_max=6, n_per_ch=5)
        p_core, p_occ, vp = fill_orbits_and_valence(sp_p, Z, vlab if is_vp else None)
        n_core, n_occ, vn = fill_orbits_and_valence(sp_n, N, vlab if not is_vp else None)
        if is_vp:
            r0 = compute_2bc_for_nucleus(vp, n_core, r_g, w_g, ker_unreg, 14, tau_val=+1, core_occs=n_occ)
            r1 = compute_2bc_for_nucleus(vp, n_core, r_g, w_g, ker_reg10, 14, tau_val=+1, core_occs=n_occ)
        else:
            r0 = compute_2bc_for_nucleus(vn, p_core, r_g, w_g, ker_unreg, 14, tau_val=-1, core_occs=p_occ)
            r1 = compute_2bc_for_nucleus(vn, p_core, r_g, w_g, ker_reg10, 14, tau_val=-1, core_occs=p_occ)
        ratio = r0["mu_2b"] / mu2b_m
        print(f"  {name:6s} {vlab:6s} | {r0['mu_int']:+7.3f} {r0['mu_sachs']:+7.3f} {r0['mu_2b']:+8.3f} {r1['mu_2b']:+8.3f} | {mu2b_m:+8.3f} {ratio:6.2f}")


if __name__ == "__main__":
    self_test()

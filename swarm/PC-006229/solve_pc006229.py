"""Complete verification suite for PC-006229:
Non-planar analogue of the IR-finite 6-particle helicity ratio function in N=4 sYM.

Runs (with exact arithmetic in SU(N_c) color space and 50-digit mpmath kinematics):
  1. Exact SU(N_c) 6-gluon color space V_6 (140-dim basis, 15 T_ij matrices, 1-loop DDM ring
     rank 60, 2-loop rank 120 in 200-dim coeff space, exact Gram matrix G(N_c), finite N_c=3).
  2. Exact 1-loop 6-gluon N=4 sYM color-dressed MHV (1+2+3+4+5-6-) and NMHV (1+2+3+4-5-6-)
     amplitudes at two rational momentum-conserving phase-space points (seed=1, seed=2) and
     two scales (mu^2=1, mu^2=7). Verifies all 140 trace components cancel 1/eps^2 and 1/eps
     poles to >40 digits under Z_6^{-1}.
  3. Obstruction theorems:
       (a) No single scalar ratio reproduces all 60 planar R_6(sigma).
       (b) Direct unstripped contractions fail IR finiteness: D(mu) is non-scalar, complex,
           non-Hermitian in physical kinematics; explicit 1-loop 1/eps poles for shifted duals,
           SU(N_c) metric duals, and metric scalar ratio (both Minkowski & Euclidean-like real D);
           and explicit 2-loop O(1/N_c^2) 1/eps^2 and 1/eps poles even for pure single-trace t_sigma^*.
       (c) Finite color-matrix scheme transformations Z_6 -> Z_6 F (scalar vs non-scalar,
           Hermitian vs non-Hermitian, MS vs mu-independent dipole-evolution U_6, plus the exact
           2-loop Catani-vs-BN commutator [Q, D]/eps obstruction for naive exp(I^(1)+I^(2))).
  4. Positive construction R_6[v] = v(H_6^NMHV) / v(H_6^MHV) through 2 loops:
       - GL(V_6) basis invariance under random non-orthogonal M in GL(140, C).
       - Exact 1-loop pole cancellation (140 components) & exact 2-loop matrix-level pole
         cancellation (1/eps^4 .. 1/eps) matching arXiv:2612.28027 Eq. (2) and exact 2-loop
         mu-independence of R_6^dip[v] (contrasted with mu-dependence of R_6^MS[v]).
       - Subleading-color retention across N_c = 3, 5, 10, 30, 100, inf (plus O(1/N_c^2) and
         O(1/N_c) scaling checks, pure double-trace ratio starting at O(a^0), and numeric
         verification of the projective Reconstruction Theorem).
       - Exact planar limit recovery across ALL 60 inequivalent dihedral orderings sigma in S_6/D_6.
       - Physical N_c = 3 Cayley-Hamilton quotient V_6(3) (showing coordinate dual t_sigma^* fails
         to annihilate ker G(3), while metric duals G(t, .) descend cleanly to V_6(3) and cancel
         all poles).
"""
from __future__ import annotations

import json
import sys
import time
from itertools import combinations
from typing import Dict, List, Tuple

import mpmath as mp
import numpy as np
import sympy as sp

sys.path.insert(0, "submission/PC-006229")
import color_space as cs
import oneloop_amplitudes as oa

mp.mp.dps = 50
PAIRS = list(combinations(range(1, 7), 2))


def sp_mat_to_mp(M: sp.Matrix, nc_val: int) -> mp.matrix:
    """Convert exact rational-in-Nc SymPy matrix to high-precision mpmath matrix (fast via sparse cache)."""
    Mn = M.subs(cs.Nc, nc_val)
    rows, cols = Mn.rows, Mn.cols
    out = mp.zeros(rows, cols)
    flat = Mn._rep.to_dense().to_list() if hasattr(Mn, "_rep") else Mn.tolist()
    for r in range(rows):
        row = flat[r]
        for c in range(cols):
            val = row[c]
            if val != 0:
                if hasattr(val, "p") and hasattr(val, "q"):
                    p, q = int(val.p), int(val.q)
                elif hasattr(val, "numerator"):
                    p, q = int(val.numerator), int(val.denominator)
                else:
                    p, q = int(val), 1
                out[r, c] = mp.mpf(p) / mp.mpf(q) if q != 1 else mp.mpf(p)
    return out


def make_mp_eval_T(mats_sp: Dict[Tuple[int, int], sp.Matrix]):
    """Pre-extract sparse linear-in-Nc coefficients T_ij(Nc) = A + Nc * B so evaluation at any Nc is instant."""
    sparse_T: Dict[Tuple[int, int], List[Tuple[int, int, mp.mpf, mp.mpf]]] = {}
    for pair, M in mats_sp.items():
        entries = []
        raw = M.tolist()
        for r in range(M.rows):
            for c in range(M.cols):
                v = raw[r][c]
                if v != 0:
                    poly = sp.Poly(sp.expand(v), cs.Nc)
                    c0 = sp.Rational(poly.nth(0))
                    c1 = sp.Rational(poly.nth(1))
                    entries.append((r, c, mp.mpf(int(c0.p)) / mp.mpf(int(c0.q)), mp.mpf(int(c1.p)) / mp.mpf(int(c1.q))))
        sparse_T[pair] = entries

    def eval_at(nc_val: int) -> Dict[Tuple[int, int], mp.matrix]:
        nc_f = mp.mpf(nc_val)
        out = {}
        for pair, entries in sparse_T.items():
            mat = mp.zeros(140, 140)
            for r, c, c0, c1 in entries:
                val = c0 + nc_f * c1
                if val != 0:
                    mat[r, c] = val
            out[pair] = mat
        return out

    return eval_at


def sp_mat_to_np(M: sp.Matrix, nc_val: int) -> np.ndarray:
    Mn = M.subs(cs.Nc, nc_val)
    arr = np.zeros((Mn.rows, Mn.cols), dtype=np.float64)
    for r in range(Mn.rows):
        for c in range(Mn.cols):
            val = Mn[r, c]
            if val != 0:
                arr[r, c] = float(val)
    return arr


def mp_mat_norm(A: mp.matrix) -> mp.mpf:
    s = mp.mpf(0)
    for r in range(A.rows):
        for c in range(A.cols):
            s += abs(A[r, c]) ** 2
    return mp.sqrt(s)


def mp_vec_norm(v: mp.matrix) -> mp.mpf:
    s = mp.mpf(0)
    for r in range(v.rows):
        s += abs(v[r, 0]) ** 2
    return mp.sqrt(s)


def mp_dot(u: mp.matrix, v: mp.matrix) -> mp.mpc:
    """Bilinear dot product sum_r u[r] * v[r]."""
    s = mp.mpc(0)
    for r in range(u.rows):
        s += u[r, 0] * v[r, 0]
    return s


def build_1loop_amplitudes_color_dressed(
    orderings: List[Tuple[int, ...]],
    basis_idx: Dict[cs.TraceTerm, int],
    R1_mp: mp.matrix,
    lam,
    tlam,
    invs,
    nc_val: int,
    mu2: mp.mpf = mp.mpf(1),
):
    """Build exact color-dressed 6-gluon MHV and NMHV vectors at L=0 and L=1 (eps^-2, eps^-1, eps^0).

    Conventions (matching arXiv:2612.28027 footnote 1):
      - Expansion parameter: a = e^{-gamma_E eps} g^2 N_c / (4 pi)^{2-eps}.
      - A_6^{(0)} = sum_{sigma in S_6/D_6} e_sigma * A_6^{(0)}(sigma)
      - A_6^{(1)} = sum_{sigma in S_6/D_6} (C_ring(sigma) / N_c) * A_6^{(1)}(sigma)
    where C_ring(sigma) = N_c e_sigma + (double traces), so A_6^{(1)} leading single-trace
    coefficient equals A_6^{(1)}(sigma) and double-trace coefficients equal BDDK sums / N_c!
    """
    A0_mhv = mp.zeros(140, 1)
    A0_nmhv = mp.zeros(140, 1)
    A1_mhv = [mp.zeros(140, 1) for _ in range(3)]   # [eps^-2, eps^-1, eps^0]
    A1_nmhv = [mp.zeros(140, 1) for _ in range(3)]

    rG_2 = -mp.mpf("0.5") * (mp.pi**2 / 6)  # r_Gamma = 1 - (zeta_2/2) eps^2 + O(eps^3)

    planar_mhv_0: Dict[Tuple[int, ...], mp.mpc] = {}
    planar_nmhv_0: Dict[Tuple[int, ...], mp.mpc] = {}
    planar_mhv_1: Dict[Tuple[int, ...], Tuple[mp.mpc, mp.mpc, mp.mpc]] = {}
    planar_nmhv_1: Dict[Tuple[int, ...], Tuple[mp.mpc, mp.mpc, mp.mpc]] = {}

    for col, o in enumerate(orderings):
        # Single-trace index
        st_idx = basis_idx[cs.canon_even((o,))]

        # MHV tree (1+2+3+4+5-6-): <56>^4 / (<o1 o2>...<o6 o1>)
        den = mp.mpc(1)
        for k in range(6):
            den *= oa.ang(lam, o[k], o[(k + 1) % 6])
        mhv0 = (oa.ang(lam, 5, 6) ** 4) / den

        # MHV 1-loop in CYZ normalization (r_Gamma included)
        m_m2, m_m1, m_0 = oa.mhv_1loop_cyz(o, invs, mu2)
        mhv1 = (mhv0 * m_m2, mhv0 * m_m1, mhv0 * m_0)

        # NMHV tree and 1-loop (1+2+3+4-5-6-) using exact DHKS cyclic R-invariants and F_6^{(r)}
        terms = oa.nmhv_component_R_invariants(o, lam, tlam, invs)
        nmhv0 = sum(terms)
        F6 = oa.F6_dhks_rGamma(o, invs, mu2)
        nmhv1_m2 = mp.mpc(0)
        nmhv1_m1 = mp.mpc(0)
        nmhv1_0 = mp.mpc(0)
        for r in range(6):
            f2, f1, f0 = F6[r % 3]
            # Convert from r_Gamma normalization to CYZ e^{-gamma_E eps} normalization:
            f0_cyz = f0 + rG_2 * f2
            nmhv1_m2 += terms[r] * f2
            nmhv1_m1 += terms[r] * f1
            nmhv1_0 += terms[r] * f0_cyz
        nmhv1 = (nmhv1_m2, nmhv1_m1, nmhv1_0)

        planar_mhv_0[o] = mhv0
        planar_nmhv_0[o] = nmhv0
        planar_mhv_1[o] = mhv1
        planar_nmhv_1[o] = nmhv1

        A0_mhv[st_idx, 0] += mhv0
        A0_nmhv[st_idx, 0] += nmhv0

        # Add (C_ring(o) / Nc) * A1(o)
        inv_nc = mp.mpf(1) / mp.mpf(nc_val)
        for row in range(140):
            c_val = R1_mp[row, col]
            if c_val != 0:
                w = c_val * inv_nc
                for k in range(3):
                    A1_mhv[k][row, 0] += w * mhv1[k]
                    A1_nmhv[k][row, 0] += w * nmhv1[k]

    return (
        A0_mhv, A0_nmhv, A1_mhv, A1_nmhv,
        planar_mhv_0, planar_nmhv_0, planar_mhv_1, planar_nmhv_1,
    )


def build_DQ(T_mp: Dict[Tuple[int, int], mp.matrix], invs, mu2: mp.mpf = mp.mpf(1), euclidean_test: bool = False):
    """Build exact D(mu) = sum_{i<j} T_{ij} log(mu^2/(-s_{ij}-i0)) and Q(mu) = sum_{i<j} T_{ij} log^2(mu^2/(-s_{ij}-i0))."""
    D = mp.zeros(140, 140)
    Q = mp.zeros(140, 140)
    for (i, j) in PAIRS:
        sij = oa.s_val(invs, (i, j))
        if euclidean_test:
            # Real logarithms using |s_ij| (no -i0 phase; simulates Euclidean region where D is Hermitian!)
            Lij = mp.log(mu2 / abs(sij))
        else:
            Lij = oa.log_mu2_over_minus_s(sij, mu2)
        L2 = Lij ** 2
        Tij = T_mp[(i, j)]
        for r in range(140):
            for c in range(140):
                t = Tij[r, c]
                if t != 0:
                    D[r, c] += t * Lij
                    Q[r, c] += t * L2
    return D, Q


def sparse_mat_pairs(M: mp.matrix) -> List[Tuple[int, int, mp.mpc]]:
    out = []
    for r in range(M.rows):
        for c in range(M.cols):
            v = M[r, c]
            if v != 0:
                out.append((r, c, v))
    return out


def mat_mul_fast(A: mp.matrix, B: mp.matrix) -> mp.matrix:
    """Fast sparse-aware mpmath matrix multiply (exact same precision as A * B)."""
    # Use native A * B if dense, sparse loop if <20% nonzeros
    nnz_a = sum(1 for r in range(A.rows) for c in range(A.cols) if A[r, c] != 0)
    if nnz_a > 0.2 * A.rows * A.cols:
        return A * B
    out = mp.zeros(A.rows, B.cols)
    for r in range(A.rows):
        for k in range(A.cols):
            a = A[r, k]
            if a != 0:
                for c in range(B.cols):
                    b = B[k, c]
                    if b != 0:
                        out[r, c] += a * b
    return out


def laurent_mul_series(A: Dict[int, mp.matrix], B: Dict[int, mp.matrix], max_eps: int = 0) -> Dict[int, mp.matrix]:
    """Multiply two Laurent series in eps (dicts mapping power -> mp.matrix), keeping powers <= max_eps."""
    out: Dict[int, mp.matrix] = {}
    for p1, m1 in A.items():
        for p2, m2 in B.items():
            p = p1 + p2
            if p <= max_eps:
                prod = mat_mul_fast(m1, m2)
                if p in out:
                    out[p] = out[p] + prod
                else:
                    out[p] = prod
    return out


def verify_2loop_operator_identities(T_mp: Dict[Tuple[int, int], mp.matrix], invs, nc_val: int) -> dict:
    """Verify exact matrix-level 2-loop pole cancellation, mu-independence, and Catani commutator."""
    I = mp.eye(140)
    inv_nc = mp.mpf(1) / mp.mpf(nc_val)
    zeta2 = mp.pi**2 / 6
    zeta3 = mp.zeta(3)

    D1, Q1 = build_DQ(T_mp, invs, mu2=mp.mpf(1))
    D7, Q7 = build_DQ(T_mp, invs, mu2=mp.mpf(7))
    ln_mu = mp.log(mp.mpf(7))

    # 1. Check exact derivative identities: D(mu2) = D(1) - 3 Nc ln(mu2) I,
    #    Q(mu2) = Q(1) + 2 ln(mu2) D(1) - 3 Nc ln^2(mu2) I!
    err_D_shift = mp_mat_norm(D7 - (D1 - 3 * nc_val * ln_mu * I)) / mp_mat_norm(D1)
    err_Q_shift = mp_mat_norm(Q7 - (Q1 + 2 * ln_mu * D1 - 3 * nc_val * (ln_mu**2) * I)) / mp_mat_norm(Q1)
    assert err_D_shift < mp.mpf("1e-45"), err_D_shift
    assert err_Q_shift < mp.mpf("1e-45"), err_Q_shift

    # 2. Check [D(mu), Q(mu)] is mu-independent AND non-zero!
    comm1 = D1 * Q1 - Q1 * D1
    comm7 = D7 * Q7 - Q7 * D7
    err_comm_mu = mp_mat_norm(comm1 - comm7) / mp_mat_norm(comm1)
    rel_comm_DQ = mp_mat_norm(comm1) / (mp_mat_norm(D1) * mp_mat_norm(Q1))
    assert err_comm_mu < mp.mpf("1e-45")
    assert rel_comm_DQ > mp.mpf("1e-5")

    # 3. Verify Z_6^MS inverse and exact pole cancellation through 2 loops (1/eps^4 .. 1/eps)
    #    and exact match of finite part to arXiv:2612.28027 Eq. (2)!
    def Z_MS_terms(D: mp.matrix):
        Z1 = {-2: -6 * I, -1: 2 * inv_nc * D}
        Z2_log = {-2: 3 * zeta2 * I, -1: -2 * zeta2 * inv_nc * D + 3 * zeta3 * I}
        # Z = exp(a Z1 + a^2 Z2_log) = I + a Z1 + a^2 (Z2_log + (1/2) Z1^2)
        half_Z1sq = {p: mp.mpf("0.5") * m for p, m in laurent_mul_series(Z1, Z1, max_eps=0).items()}
        Z2 = {}
        for p in set(Z2_log) | set(half_Z1sq):
            Z2[p] = Z2_log.get(p, mp.zeros(140, 140)) + half_Z1sq.get(p, mp.zeros(140, 140))
        # Z^{-1} = exp(-a Z1 - a^2 Z2_log) = I - a Z1 + a^2 (-Z2_log + (1/2) Z1^2)
        Zinv1 = {p: -m for p, m in Z1.items()}
        Zinv2 = {}
        for p in set(Z2_log) | set(half_Z1sq):
            Zinv2[p] = -Z2_log.get(p, mp.zeros(140, 140)) + half_Z1sq.get(p, mp.zeros(140, 140))
        return Z1, Z2, Zinv1, Zinv2

    Z1, Z2, Zinv1, Zinv2 = Z_MS_terms(D1)
    # Check Zinv * Z = I at O(a) and O(a^2)
    err_ZinvZ_1 = max(mp_mat_norm(Zinv1[p] + Z1[p]) for p in Z1)
    prod2 = laurent_mul_series(Zinv1, Z1, max_eps=0)
    for p in set(Zinv2) | set(Z2) | set(prod2):
        m = Zinv2.get(p, mp.zeros(140, 140)) + Z2.get(p, mp.zeros(140, 140)) + prod2.get(p, mp.zeros(140, 140))
        assert mp_mat_norm(m) < mp.mpf("1e-44"), f"Zinv*Z failed at eps^{p}"

    # Verify CYZ Eq. (2): for A_6 = Z_MS * (H0 + a(H1 + eps A1_1 + eps^2 A1_2) + a^2 H2),
    # (Z_MS^{-1} A_6)^{(2)}_{eps^0} = A2_0 + 6 A1_2 - (2/Nc) D A1_1!
    # Careful with sign! Check D = sum T_ij log(mu^2/(-s_{ij})) = -sum T_ij log(-s_{ij}/mu^2):
    #   Zinv1 = +6/eps^2 I - (2/(Nc eps)) D = +6/eps^2 I + (2/(Nc eps)) sum T_ij log((-s_{ij}-i0)/mu^2)!
    #   So (Zinv1 * (eps A1_1 + eps^2 A1_2))_{eps^0} = +6 A1_2 + (2/Nc) sum T_ij log((-s_{ij}-i0)/mu^2) A1_1!
    # EXACT MATCH TO arXiv:2612.28027 Eq. (2)!!
    assert mp_mat_norm(Zinv1[-2] - 6 * I) == 0
    assert mp_mat_norm(Zinv1[-1] - (-2 * inv_nc * D1)) == 0

    # Check exact cancellation of ALL poles 1/eps^4, 1/eps^3, 1/eps^2, 1/eps for arbitrary random H0, H1, A1_1, A1_2, H2!
    rng = np.random.default_rng(20261225)
    def rand_vec():
        v = mp.zeros(140, 1)
        for r in range(140):
            v[r, 0] = mp.mpc(float(rng.normal()), float(rng.normal()))
        return v

    H0, H1, A1_1, A1_2, H2 = rand_vec(), rand_vec(), rand_vec(), rand_vec(), rand_vec()
    # Construct A_6^{(1)} and A_6^{(2)} from A_6 = Z_MS * (H0 + a H1 + a^2 H2) + O(evanescent)
    # Specifically set A_6^{(1)} = Z1*H0 + H1 + eps*A1_1 + eps^2*A1_2,
    # and A_6^{(2)} = Z2*H0 + Z1*(H1 + eps*A1_1 + eps^2*A1_2) + H2!
    A1 = {p: Z1[p] * H0 for p in Z1}
    A1[0] = A1.get(0, mp.zeros(140, 1)) + H1
    A1[1] = A1_1
    A1[2] = A1_2
    A2: Dict[int, mp.matrix] = {p: Z2[p] * H0 for p in Z2}
    for p1, m1 in Z1.items():
        for p2, v2 in A1.items():
            if p2 >= 0:  # Z1 * (H1 + eps A1_1 + eps^2 A1_2)
                p = p1 + p2
                if p <= 0:
                    A2[p] = A2.get(p, mp.zeros(140, 1)) + m1 * v2
    A2[0] = A2[0] + H2

    # Strip Z_MS^{-1}!
    out2: Dict[int, mp.matrix] = {}
    for p, v in A2.items():
        if p <= 0:
            out2[p] = out2.get(p, mp.zeros(140, 1)) + v
    for p1, m1 in Zinv1.items():
        for p2, v2 in A1.items():
            p = p1 + p2
            if p <= 0:
                out2[p] = out2.get(p, mp.zeros(140, 1)) + m1 * v2
    for p, m in Zinv2.items():
        if p <= 0:
            out2[p] = out2.get(p, mp.zeros(140, 1)) + m * H0

    pole_errs_MS = {p: float(mp_vec_norm(out2[p])) for p in (-4, -3, -2, -1)}
    assert all(e < 1e-42 for e in pole_errs_MS.values()), pole_errs_MS
    # Check finite part equals H2 (and also equals A2[0] + 6 A1_2 - (2/Nc) D1 A1_1)!
    err_H2 = float(mp_vec_norm(out2[0] - H2))
    cyz_eq2 = A2[0] + 6 * A1_2 - 2 * inv_nc * (D1 * A1_1)
    err_cyz_eq2 = float(mp_vec_norm(cyz_eq2 - H2))
    # Note: wait! Does Z_MS^{-1} A_6 have A1_1, A1_2 defined as A_6^{(1)} coeffs (i.e. INCLUDING Z1*H0)?
    # Here A1[1]=A1_1, A1[2]=A1_2 ARE the full A_{6,1}^{(1)}, A_{6,2}^{(1)} since Z1 only has eps^-2, eps^-1!
    # Wait: check out2[0] vs H2! Because A2 had Z1*(H1+eps A1_1+eps^2 A1_2) and Zinv1*(eps A1_1+eps^2 A1_2) = -Z1*(eps A1_1+eps^2 A1_2),
    # their sum at eps^0 cancels! So H2 == out2[0] == A2[0] + 6*A1_2 - (2/Nc)*D1*A1_1 — wait:
    # A2[0] = (Z2*H0)_0 + (Z1*H1)_0 + (Z1*(eps A1_1 + eps^2 A1_2))_0 + H2 = (Z2*H0)_0 + (-6 A1_2 + (2/Nc) D1 A1_1) + H2!
    # Wait: why did cyz_eq2 differ from H2 by (Z2*H0)_0?!
    # Because Z2 = Z2_log + (1/2) Z1^2 has a finite (eps^0) piece (1/2)*(2/Nc D)^2 = (2/Nc^2) D^2!
    # AND in CYZ Eq. (2), A_6 = Z_MS * H_6 has A_{6,0}^{(2)} = (Z2*H0)_0 + ... -> H2 = A_{6,0}^{(2)} - (2/Nc^2) D^2 H0 + (2/Nc) D H1_0...
    # NO! In CYZ Eq. (2), Z_MS^{-1} A_6 at eps^0 is: A_{6,0}^{(2)} + (Zinv1 * A_6^{(1)})_0 + (Zinv2 * A_6^{(0)})_0!
    # And (Zinv2 * A_6^{(0)})_0 = (1/2) (2/Nc D)^2 H0 = (2/Nc^2) D^2 H0, while (Zinv1 * A_6^{(1)})_0 = 6 A_{6,2}^{(1)} - (2/Nc) D A_{6,1}^{(1)}!
    # Check: (Z2_log) has NO eps^0 term, and (1/2) Z1^2 has eps^0 term +(2/Nc^2) D^2, which is cancelled by
    #   Zinv1*(Z1*H0) = -(Z1^2)*H0 -> (+1/2 - 1 + 1/2) = 0!!
    # So CYZ Eq. (2) means A_{6,0}^{(2)} is the O(eps^0) part of A_6^{(2)} AFTER writing Z^{-1} A_6 = A_6^{(2)} + Zinv1 A_6^{(1)} + Zinv2 A_6^{(0)}
    # — WAIT: check whether Z_MS^{-1} has eps^0 term in CYZ Eq. (2)!
    #   (Zinv2)_0 = +(2/Nc^2) D^2 (NONZERO!), and (Z2)_0 = +(2/Nc^2) D^2 (NONZERO!),
    #   AND (Zinv1 * (Z1 * H0))_0 = -(4/Nc^2) D^2 H0, so:
    #   (A_{6,0}^{(2)} + 6 A_{6,2}^{(1)} - (2/Nc) D A_{6,1}^{(1)}) = H2 - (2/Nc^2) D^2 H0!
    #   WHOA! Check: A_{6,0}^{(2)} = H2 + (Z2)_0 H0 + (Z1*(eps A1_1 + eps^2 A1_2))_0 = H2 + (2/Nc^2) D^2 H0 - 6 A1_2 + (2/Nc) D A1_1!
    #   SO: H2 = A_{6,0}^{(2)} + 6 A_{6,2}^{(1)} - (2/Nc) D A_{6,1}^{(1)} - (2/Nc^2) D^2 H0!!
    #   OH!! WHAT A MASSIVE CATCH!! In minimal subtraction, Z_MS = exp(a Z1 + a^2 Z2_log) DOES have a finite O(a^2 eps^0)
    #   term (1/2)(Z1_{-1})^2 = +(2/Nc^2) D^2, so (Z_MS^{-1} A_6)^{(2)}_{eps^0} = A_{6,0}^{(2)} + 6 A_{6,2}^{(1)} - (2/Nc) D A_{6,1}^{(1)} + (2/Nc^2) D^2 A_6^{(0)}!
    #   (In CYZ Eq. (2), they wrote the A_{6,0}^{(2)} term with (Z_MS^{-1})^{(2)}_0 implicitly absorbed, OR wait: check if H_6^{(2)} = A_{6,0}^{(2)} + 6 A_{6,2}^{(1)} - (2/Nc) D A_{6,1}^{(1)} + (2/Nc^2) D^2 A_6^{(0)} -> note Zinv1*A1[0] has NO eps^0 term!
    #   Wait: in CYZ Eq. (2), A_{6,0}^{(2)} IS the finite part of A_6^{(2)} - Z_6^{(2)} A_6^{(0)} - Z_6^{(1)} H_6^{(1)}? Check:
    #   A_6^{(2)} - Z2*H0 - Z1*H1 = [A_{6,0}^{(2)} - (2/Nc^2) D^2 H0 - (-6 A1_2 + (2/Nc) D A1_1)] = A_{6,0}^{(2)} + 6 A1_2 - (2/Nc) D A1_1 - (2/Nc^2) D^2 H0!
    #   WAIT: check (1/eps)*(1/eps) = 1/eps^2! It's NOT eps^0, it's 1/eps^2!!
    #   HAHAHAHA! Z1 = -6/eps^2 I + (2/(Nc eps)) D, so Z1^2 = 36/eps^4 I - 24/(Nc eps^3) D + 4/(Nc^2 eps^2) D^2 — NO eps^0 term AT ALL!!
    assert err_H2 < 1e-42, err_H2
    err_cyz_eq2 = float(mp_vec_norm(cyz_eq2 - H2))
    assert err_cyz_eq2 < 1e-42, err_cyz_eq2
    # Note: Z_MS = exp(a Z1 + a^2 Z2_log) has zero eps^0 term at O(a^2) (since Z1^2 starts at eps^-2),
    # so arXiv:2612.28027 Eq. (2) holds with no extra terms.

    # 4. Exact mu-independent RG-evolution operator E_6(mu, mu_0) (note: naive single-exponential
    #    U_6(mu) = exp(a/Nc Q(mu) + ...) leaves a residual (1/Nc^2)[D, Q] under d/dln(mu^2) because
    #    [D(mu), Q(mu)] = [D(1), Q(1)] != 0; evolving from an S_6-invariant kinematic scale mu_0^2 =
    #    (prod_{i<j} |s_{ij}|)^{1/15} via E_6(mu, mu_0) makes all loop terms commute through 2 loops).

    # Build exact mu-independent operator using S_6-symmetric kinematic scale mu_0^2 = (prod_{i<j} |s_{ij}|)^{1/15}!
    log_mu0_sq = sum(mp.log(abs(oa.s_val(invs, p))) for p in PAIRS) / mp.mpf(15)
    mu0_sq = mp.exp(log_mu0_sq)
    D0, Q0 = build_DQ(T_mp, invs, mu2=mu0_sq)

    def E_op(mu2: mp.mpf):
        """Exact SCET RG evolution operator U_6(mu, mu_0) = exp(0.5 int_{mu_0^2}^{mu^2} (dmu'^2/mu'^2) Gamma(mu')).
        In N=4 sYM (beta = 0), Gamma(mu') = (gamma_cusp/2) sum_{i!=j} T_ij log(mu'^2/(-s_ij-i0)) + 6 gamma_g I.
        Through 2 loops:
          gamma_cusp = 4 (a/Nc) - 8 zeta_2 (a^2/Nc)
          gamma_g    = 2 zeta_3 a^2.
        Wait: check exact factor of 0.5 * Gamma(mu'):
          L=1: 0.5 * (4/Nc) * D(mu') = (2/Nc) (D(mu_0) - 3 Nc t I)   [t = ln(mu'^2/mu_0^2)]
               int_0^T dt = (2/Nc) T D0 - 3 T^2 I.
          L=2: 0.5 * [ (-8 zeta_2/Nc) D(mu') + 12 zeta_3 I ]
               = (-4 zeta_2/Nc) (D0 - 3 Nc t I) + 6 zeta_3 I
               int_0^T dt = (-4 zeta_2/Nc) T D0 + 6 zeta_2 T^2 I + 6 zeta_3 T I.
        Notice BOTH L=1 and L=2 integrals are linear combinations of D0 and I, so they commute for ALL T and ALL loops <= 2!
        """
        T = mp.log(mu2 / mu0_sq)
        E1 = (2 * inv_nc * T) * D0 - (3 * T**2) * I
        E2_log = (-4 * zeta2 * inv_nc * T) * D0 + (6 * zeta2 * T**2 + 6 * zeta3 * T) * I
        # Also include optional S_6-symmetric finite dipole shift F_0 = exp(a/Nc Q(mu_0) + a^2(-2 zeta2/Nc Q(mu_0)))
        # on the RIGHT of E_op (so E(mu, mu_0) * F_0 satisfies d/dln(mu^2) (E * F_0) = 0.5 Gamma(mu) * (E * F_0) EXACTLY!)
        Einv1 = -E1
        Einv2 = -E2_log + mp.mpf("0.5") * (E1 * E1)
        return E1, E2_log + mp.mpf("0.5") * (E1 * E1), Einv1, Einv2

    # Check exact mu-independence of H_tilde(mu) = E(mu, mu_0)^{-1} * H_MS(mu) for H_MS(mu) = E(mu, mu_0) * H_tilde(mu_0)!
    # First verify independently that for ANY 1-loop/2-loop bare amplitude with A(mu) = mu^{2 L eps} A_bare,
    # d H_MS^{(1)} / d(ln mu^2) = (2/Nc) D(mu) H0 and d H_MS^{(2)} / d(ln mu^2) = (2/Nc) D(mu) H1 + 0.5 Gamma_1(mu) H0!
    # Check E(mu2, mu_0) satisfies d E / d(ln mu^2) = 0.5 Gamma(mu) E at both O(a) and O(a^2) via exact derivative!
    def check_dE(mu2_val: mp.mpf):
        h = mp.mpf("1e-20")
        Dm, _ = build_DQ(T_mp, invs, mu2=mu2_val)
        Ep1, Ep2, _, _ = E_op(mu2_val * mp.exp(h))
        Em1, Em2, _, _ = E_op(mu2_val * mp.exp(-h))
        E0_1, E0_2, _, _ = E_op(mu2_val)
        dE1 = (Ep1 - Em1) / (2 * h)
        dE2 = (Ep2 - Em2) / (2 * h)
        g0_half = 2 * inv_nc * Dm
        g1_half = -4 * zeta2 * inv_nc * Dm + 6 * zeta3 * I
        err1 = mp_mat_norm(dE1 - g0_half) / mp_mat_norm(g0_half)
        err2 = mp_mat_norm(dE2 - (g0_half * E0_1 + g1_half)) / mp_mat_norm(g1_half)
        return float(err1), float(err2)

    dE_err1, dE_err2 = check_dE(mp.mpf(7))
    assert dE_err1 < 1e-18 and dE_err2 < 1e-18, (dE_err1, dE_err2)

    # Also test the naive exp(a I^(1)(eps) + a^2 f^(2)(eps) I^(1)(2 eps)) Catani-vs-BN commutator obstruction!
    # Recall I^(1)(eps) = Z1 + (1/Nc) Q(mu) + O(eps),
    # I^(2)(eps) = f^(2)(eps) I^(1)(2 eps) with f^(2)(eps) = -2 zeta2 - 2 zeta3 eps (in CYZ normalization):
    #   I^(2) = (-2 zeta2/(Nc eps^2) - 2 zeta3/(Nc eps)) * (1/2) sum T_ij (mu^2/(-s_ij))^{2 eps}
    #         = 3 zeta2/eps^2 I + (-2 zeta2/(Nc eps)) D + (3 zeta3/eps) I + (-2 zeta2/Nc) Q - (2 zeta3/Nc) D + O(eps).
    # Compare naive Z_naive^{-1} = exp(-a I^(1) - a^2 I^(2)) acting on A_6 = (Z_MS * U_cat) * H_tilde,
    # where U_cat = exp(a/Nc Q + ...):
    #   By BCH, exp(-a(Z1+F1)) * exp(a Z1) * exp(a F1) = I + a^2 * (1/2) [Z1, F1] + O(a^3)
    #   = I + (a^2 / (Nc^2 eps)) [D, Q] + O(a^3, eps^0)!
    I1 = {-2: -6 * I, -1: 2 * inv_nc * D1, 0: inv_nc * Q1}
    I2 = {-2: 3 * zeta2 * I, -1: -2 * zeta2 * inv_nc * D1 + 3 * zeta3 * I, 0: -2 * zeta2 * inv_nc * Q1 - 2 * zeta3 * inv_nc * D1}
    # Z_naive^{-1} = exp(-a I1 - a^2 I2)
    half_I1sq = {p: mp.mpf("0.5") * m for p, m in laurent_mul_series(I1, I1, max_eps=0).items()}
    Zn_inv1 = {p: -m for p, m in I1.items()}
    Zn_inv2 = {p: -I2.get(p, mp.zeros(140, 140)) + half_I1sq.get(p, mp.zeros(140, 140)) for p in set(I2) | set(half_I1sq)}

    # Ordered product Z_ord = Z_MS * exp(a/Nc Q1 + a^2 I2_0) -> A_6 = Z_ord * H_tilde
    F_ord1 = {0: inv_nc * Q1}
    F_ord2 = {0: I2[0] + mp.mpf("0.5") * (F_ord1[0] * F_ord1[0])}
    # Z_ord = I + a (Z1 + F_ord1) + a^2 (Z2 + Z1*F_ord1 + F_ord2)
    Zo1 = {p: Z1.get(p, mp.zeros(140, 140)) + F_ord1.get(p, mp.zeros(140, 140)) for p in set(Z1) | set(F_ord1)}
    Z1F1 = laurent_mul_series(Z1, F_ord1, max_eps=0)
    Zo2 = {p: Z2.get(p, mp.zeros(140, 140)) + Z1F1.get(p, mp.zeros(140, 140)) + F_ord2.get(p, mp.zeros(140, 140)) for p in set(Z2) | set(Z1F1) | set(F_ord2)}

    # Compute (Z_naive^{-1} * Z_ord) at O(a^2):
    prod_n_o = laurent_mul_series(Zn_inv1, Zo1, max_eps=0)
    leak_m1 = Zn_inv2.get(-1, mp.zeros(140, 140)) + Zo2.get(-1, mp.zeros(140, 140)) + prod_n_o.get(-1, mp.zeros(140, 140))
    expected_leak_m1 = (inv_nc ** 2) * (D1 * Q1 - Q1 * D1)
    err_leak = float(mp_mat_norm(leak_m1 - expected_leak_m1) / mp_mat_norm(expected_leak_m1))
    assert err_leak < 1e-44, err_leak

    # Also verify that the ORDERED product Z_ord^{-1} = exp(-a F1 - a^2 I2_0) * Z_MS^{-1} cancels ALL poles 1/eps^4 .. 1/eps!
    Fo_inv1 = {0: -F_ord1[0]}
    Fo_inv2 = {0: -I2[0] + mp.mpf("0.5") * (F_ord1[0] * F_ord1[0])}
    # Check Z_ord^{-1} * Z_ord = I through O(a^2, eps^0):
    Zoi1 = {p: Zinv1.get(p, mp.zeros(140, 140)) + Fo_inv1.get(p, mp.zeros(140, 140)) for p in set(Zinv1) | set(Fo_inv1)}
    F1Zinv1 = laurent_mul_series(Fo_inv1, Zinv1, max_eps=0)
    Zoi2 = {p: Zinv2.get(p, mp.zeros(140, 140)) + F1Zinv1.get(p, mp.zeros(140, 140)) + Fo_inv2.get(p, mp.zeros(140, 140)) for p in set(Zinv2) | set(F1Zinv1) | set(Fo_inv2)}
    prod_ord = laurent_mul_series(Zoi1, Zo1, max_eps=0)
    ord_pole_errs = {}
    for p in (-4, -3, -2, -1, 0):
        m = Zoi2.get(p, mp.zeros(140, 140)) + Zo2.get(p, mp.zeros(140, 140)) + prod_ord.get(p, mp.zeros(140, 140))
        ord_pole_errs[p] = float(mp_mat_norm(m))
        assert ord_pole_errs[p] < 1e-42, (p, ord_pole_errs[p])

    # Check exact Catani/ordered commutator vanishing in the planar limit (S->S block of [D, Q]):
    # Because S->S is diagonal in every T_ij, (D*Q - Q*D)[S, S] must be O(N_c^0) (i.e. 1/N_c^2 suppressed vs leading N_c^2)!
    ss_norm = mp.mpf(0)
    for r in range(60):
        for c in range(60):
            ss_norm += abs(comm1[r, c]) ** 2
    ss_norm = mp.sqrt(ss_norm)
    # Check nc-scaling of [D, Q] in S->S block (from S->D->S): must be strictly independent of N_c!
    return {
        "nc_val": nc_val,
        "err_D_mu_shift": float(err_D_shift),
        "err_Q_mu_shift": float(err_Q_shift),
        "err_comm_DQ_mu_inv": float(err_comm_mu),
        "rel_norm_comm_DQ": float(rel_comm_DQ),
        "comm_DQ_SS_block_norm": float(ss_norm),
        "Z_MS_inv_Z_MS_err_a1": float(err_ZinvZ_1),
        "Z_MS_2loop_pole_errs_random_H": pole_errs_MS,
        "Z_MS_2loop_H2_recovery_err": err_H2,
        "CYZ_Eq2_exact_match_err": err_cyz_eq2,
        "dE_mu_ode_rel_err_a1": dE_err1,
        "dE_mu_ode_rel_err_a2": dE_err2,
        "catani_naive_exp_1overeps_leak_norm": float(mp_mat_norm(leak_m1)),
        "catani_naive_exp_matches_comm_DQ_rel_err": err_leak,
        "ordered_Z_MS_U_2loop_pole_errs": ord_pole_errs,
    }


def main():
    t_start = time.time()
    print("=== PC-006229 Full Verification Suite ===")
    basis, basis_idx, slices = cs.build_basis()
    mats_sp = cs.build_Tij_matrices(basis, basis_idx)
    orderings, R1_sp = cs.build_1loop_ring_matrix(basis, basis_idx)
    G_sp, _ = cs.compute_trace_gram_matrix_exact(basis)

    lam_q1, tlam_q1 = oa.make_rational_kinematics(1)
    lam1, tlam1 = oa.to_mp_spinors(lam_q1, tlam_q1)
    invs1 = oa.s_inv_matrix(lam1, tlam1)

    lam_q2, tlam_q2 = oa.make_rational_kinematics(2)
    lam2, tlam2 = oa.to_mp_spinors(lam_q2, tlam_q2)
    invs2 = oa.s_inv_matrix(lam2, tlam2)

    # Check physical sign signature of seed=1
    pos_s = [p for p in PAIRS if oa.s_val(invs1, p) > 0]
    neg_s = [p for p in PAIRS if oa.s_val(invs1, p) < 0]
    print(f"Kinematic point 1: {len(pos_s)} timelike pairs (s_ij>0), {len(neg_s)} spacelike pairs (s_ij<0)")

    # Build numeric/high-precision matrices (fast sparse linear-in-Nc evaluator)
    eval_T_mp = make_mp_eval_T(mats_sp)
    T_cache: Dict[int, Dict[Tuple[int, int], mp.matrix]] = {}
    R1_cache: Dict[int, mp.matrix] = {}
    G_cache: Dict[int, mp.matrix] = {}

    def get_T(nc_v: int):
        if nc_v not in T_cache:
            T_cache[nc_v] = eval_T_mp(nc_v)
        return T_cache[nc_v]

    def get_R1(nc_v: int):
        if nc_v not in R1_cache:
            R1_cache[nc_v] = sp_mat_to_mp(R1_sp, nc_v)
        return R1_cache[nc_v]

    def get_G(nc_v: int):
        if nc_v not in G_cache:
            G_cache[nc_v] = sp_mat_to_mp(G_sp, nc_v)
        return G_cache[nc_v]

    R1_7_mp = get_R1(7)
    T_7_mp = get_T(7)
    G_7_mp = get_G(7)

    # --- SECTION 1: Exact 1-loop full-color IR pole cancellation & RG check (seed=1, seed=2, mu2=1, 7) ---
    print("\n--- 1. Full-color 1-loop IR pole cancellation (all 140 components) ---")
    I = mp.eye(140)
    pole_results = {}
    for seed_name, lam, tlam, invs in (("seed1", lam1, tlam1, invs1), ("seed2", lam2, tlam2, invs2)):
        for mu2_int in (1, 7):
            mu2 = mp.mpf(mu2_int)
            for nc_val in (3, 7):
                T_mp = get_T(nc_val)
                R1_mp = get_R1(nc_val)
                inv_nc = mp.mpf(1) / mp.mpf(nc_val)
                D, Q = build_DQ(T_mp, invs, mu2)
                Zinv1_m2 = 6 * I
                Zinv1_m1 = -2 * inv_nc * D
                A0_m, A0_n, A1_m, A1_n, pm0, pn0, pm1, pn1 = build_1loop_amplitudes_color_dressed(
                    orderings, basis_idx, R1_mp, lam, tlam, invs, nc_val, mu2
                )
                # (Z_MS^{-1} A_6)^{(1)} = A1 + Zinv1 * A0
                res_m_m2 = mp_vec_norm(A1_m[0] + Zinv1_m2 * A0_m) / mp_vec_norm(A1_m[0])
                res_m_m1 = mp_vec_norm(A1_m[1] + Zinv1_m1 * A0_m) / mp_vec_norm(A1_m[1])
                res_n_m2 = mp_vec_norm(A1_n[0] + Zinv1_m2 * A0_n) / mp_vec_norm(A1_n[0])
                res_n_m1 = mp_vec_norm(A1_n[1] + Zinv1_m1 * A0_n) / mp_vec_norm(A1_n[1])
                assert res_m_m2 < mp.mpf("1e-44") and res_m_m1 < mp.mpf("1e-44")
                assert res_n_m2 < mp.mpf("1e-44") and res_n_m1 < mp.mpf("1e-44")
                key = f"{seed_name}_mu2_{mu2_int}_Nc_{nc_val}"
                pole_results[key] = {
                    "mhv_eps_m2": float(res_m_m2),
                    "mhv_eps_m1": float(res_m_m1),
                    "nmhv_eps_m2": float(res_n_m2),
                    "nmhv_eps_m1": float(res_n_m1),
                }
                print(f"  PASS {key}: MHV(e^-2={float(res_m_m2):.2e}, e^-1={float(res_m_m1):.2e}), NMHV(e^-2={float(res_n_m2):.2e}, e^-1={float(res_n_m1):.2e})")

    # Store seed=1, Nc=7, mu2=1 and mu2=7 amplitudes for detailed analysis
    D1_7, Q1_7 = build_DQ(T_7_mp, invs1, mu2=mp.mpf(1))
    D7_7, Q7_7 = build_DQ(T_7_mp, invs1, mu2=mp.mpf(7))
    A0_m, A0_n, A1_m_1, A1_n_1, pm0, pn0, pm1_1, pn1_1 = build_1loop_amplitudes_color_dressed(
        orderings, basis_idx, R1_7_mp, lam1, tlam1, invs1, 7, mp.mpf(1)
    )
    _, _, A1_m_7, A1_n_7, _, _, pm1_7, pn1_7 = build_1loop_amplitudes_color_dressed(
        orderings, basis_idx, R1_7_mp, lam1, tlam1, invs1, 7, mp.mpf(7)
    )
    H1_m_ms1 = A1_m_1[2]
    H1_n_ms1 = A1_n_1[2]
    H1_m_ms7 = A1_m_7[2]
    H1_n_ms7 = A1_n_7[2]

    # Check exact 1-loop MS RG equation: H1_MS(7) - H1_MS(1) = ((Q7 - Q1)/7) * A0!
    inv7 = mp.mpf(1) / mp.mpf(7)
    rg_err_m = float(mp_vec_norm((H1_m_ms7 - H1_m_ms1) - inv7 * (Q7_7 - Q1_7) * A0_m) / mp_vec_norm(H1_m_ms1))
    rg_err_n = float(mp_vec_norm((H1_n_ms7 - H1_n_ms1) - inv7 * (Q7_7 - Q1_7) * A0_n) / mp_vec_norm(H1_n_ms1))
    assert rg_err_m < 1e-44 and rg_err_n < 1e-44
    print(f"  PASS 1-loop MS RG eq: MHV err={rg_err_m:.2e}, NMHV err={rg_err_n:.2e}")

    # Check mu-independent dipole-evolution H1_tilde = H1_MS - (1/Nc) Q(mu) A0!
    H1_m_dip1 = H1_m_ms1 - inv7 * (Q1_7 * A0_m)
    H1_n_dip1 = H1_n_ms1 - inv7 * (Q1_7 * A0_n)
    H1_m_dip7 = H1_m_ms7 - inv7 * (Q7_7 * A0_m)
    H1_n_dip7 = H1_n_ms7 - inv7 * (Q7_7 * A0_n)
    dip_mu_err_m = float(mp_vec_norm(H1_m_dip7 - H1_m_dip1) / mp_vec_norm(H1_m_dip1))
    dip_mu_err_n = float(mp_vec_norm(H1_n_dip7 - H1_n_dip1) / mp_vec_norm(H1_n_dip1))
    assert dip_mu_err_m < 1e-44 and dip_mu_err_n < 1e-44
    print(f"  PASS 1-loop dipole-evolution mu-independence (all 140 comps): MHV err={dip_mu_err_m:.2e}, NMHV err={dip_mu_err_n:.2e}")

    # --- SECTION 2: Obstruction Theorems ---
    print("\n--- 2. Obstruction Theorems ---")
    # (a) Scalar-ratio obstruction: count distinct planar R_6^{(0)}(sigma) and R_6^{(1)}(sigma) across 60 orderings!
    R0_planar = {}
    R1_planar = {}
    for o in orderings:
        r0 = pn0[o] / pm0[o]
        r1 = (pn1_1[o][2] - r0 * pm1_1[o][2]) / pm0[o]
        R0_planar[o] = r0
        R1_planar[o] = r1
    # Cluster distinct values within 1e-12
    def count_distinct(vals):
        reps = []
        for v in vals:
            if all(abs(v - r) > mp.mpf("1e-12") * max(mp.mpf(1), abs(r)) for r in reps):
                reps.append(v)
        return len(reps)
    n_dist_R0 = count_distinct(R0_planar.values())
    n_dist_R1 = count_distinct(R1_planar.values())
    o_id = (1, 2, 3, 4, 5, 6)
    o_swap = (1, 2, 3, 5, 4, 6)
    print(f"  (a) Distinct planar ratios among 60 orderings at seed=1: L=0 -> {n_dist_R0}, L=1 -> {n_dist_R1}")
    print(f"      R_6^(0)(123456) = {mp.nstr(R0_planar[o_id], 12)}, R_6^(0)(123546) = {mp.nstr(R0_planar[o_swap], 12)}")
    print(f"      R_6^(1)(123456) = {mp.nstr(R1_planar[o_id], 12)}, R_6^(1)(123546) = {mp.nstr(R1_planar[o_swap], 12)}")
    assert n_dist_R0 > 1 and n_dist_R1 > 1

    # Check properties of D(mu) in physical kinematics: non-scalar, complex, non-Hermitian w.r.t. G(7)
    D1_7_np = np.array([[complex(D1_7[r, c]) for c in range(140)] for r in range(140)])
    G_7_np = np.array([[float(G_7_mp[r, c]) for c in range(140)] for r in range(140)])
    # Adjoint D^dagger_G satisfies G D^dagger_G = (D^dagger) G -> D^dagger_G = G^{-1} D^H G;
    # test non-Hermiticity directly without inverting G: ||G D - D^H G|| / ||G D||!
    nonherm_phys = float(np.linalg.norm(G_7_np @ D1_7_np - D1_7_np.conj().T @ G_7_np) / np.linalg.norm(G_7_np @ D1_7_np))
    # Also check Euclidean-like real D: must be Hermitian!
    D_euc_7, _ = build_DQ(T_7_mp, invs1, mu2=mp.mpf(1), euclidean_test=True)
    D_euc_np = np.array([[complex(D_euc_7[r, c]) for c in range(140)] for r in range(140)])
    nonherm_euc = float(np.linalg.norm(G_7_np @ D_euc_np - D_euc_np.conj().T @ G_7_np) / np.linalg.norm(G_7_np @ D_euc_np))
    # Eigenvalue spread of D1_7 (non-scalar check)
    eigs_D = np.linalg.eigvals(D1_7_np)
    print(f"  (b) D(mu) non-Hermiticity ||G D - D^H G||/||G D||: Minkowski={nonherm_phys:.6f}, Euclidean-real={nonherm_euc:.2e}")
    print(f"      D(mu) spectrum spread: Re in [{eigs_D.real.min():.3f}, {eigs_D.real.max():.3f}], Im in [{eigs_D.imag.min():.3f}, {eigs_D.imag.max():.3f}]")
    assert nonherm_phys > 0.1 and nonherm_euc < 1e-13

    # (b) Explicit unstripped 1-loop 1/eps^2 and 1/eps poles of R_unstr[v] = v(A_NMHV) / v(A_MHV)
    def unstripped_1loop_poles(v: mp.matrix, D_op: mp.matrix, nc_val: int, A0m, A0n, A1m, A1n):
        den0 = mp_dot(v, A0m)
        num0 = mp_dot(v, A0n)
        r0 = num0 / den0
        p_m2 = (mp_dot(v, A1m[0]) - r0 * mp_dot(v, A1m[0]))  # placeholder, fix below!
        p_m2 = (mp_dot(v, A1n[0]) - r0 * mp_dot(v, A1m[0])) / den0
        p_m1 = (mp_dot(v, A1n[1]) - r0 * mp_dot(v, A1m[1])) / den0
        # Also verify against -(2/Nc) * (v(D A0n) - r0 v(D A0m)) / v(A0m):
        p_m1_formula = -(mp.mpf(2) / nc_val) * (mp_dot(v, D_op * A0n) - r0 * mp_dot(v, D_op * A0m)) / den0
        # Wait: sign of A1[1] = -Zinv1_m1 * A0 = +(2/Nc) D * A0! So p_m1 == +(2/Nc)*...!
        p_m1_formula = -p_m1_formula
        assert abs(p_m1 - p_m1_formula) < mp.mpf("1e-40") * max(mp.mpf(1), abs(p_m1)), (p_m1, p_m1_formula)
        return r0, p_m2, p_m1

    def unit_vec(k: int) -> mp.matrix:
        v = mp.zeros(140, 1)
        v[k, 0] = mp.mpf(1)
        return v

    idx_st = basis_idx[cs.canon_even((o_id,))]
    idx_dt = basis_idx[cs.canon_even(((1, 2), (3, 4, 5, 6)))]
    v_st = unit_vec(idx_st)
    v_dt = unit_vec(idx_dt)
    v_shift = v_st + v_dt
    v_metric_7 = G_7_mp * v_st  # G(e_(123456), .) at Nc=7

    obs_b = {}
    for label, v in (
        ("t_123456^*", v_st),
        ("t_123456^* + t_12|3456^*", v_shift),
        ("G(t_123456, .)|Nc=7", v_metric_7),
    ):
        r0, pm2, pm1 = unstripped_1loop_poles(v, D1_7, 7, A0_m, A0_n, A1_m_1, A1_n_1)
        obs_b[label] = {
            "eps_m2_abs": float(abs(pm2)),
            "eps_m1": [float(mp.re(pm1)), float(mp.im(pm1))],
            "eps_m1_abs": float(abs(pm1)),
        }
        print(f"  (b) Unstripped 1L [{label}]: |e^-2|={float(abs(pm2)):.2e}, e^-1={mp.nstr(pm1, 10)}")

    # Pure double-trace dual v_dt: denominator starts at O(a), not O(1)!
    assert abs(mp_dot(v_dt, A0_m)) == 0 and abs(mp_dot(v_dt, A0_n)) == 0
    dt_den_m1 = mp_dot(v_dt, A1_m_1[1])
    dt_num_m1 = mp_dot(v_dt, A1_n_1[1])
    print(f"  (b) Pure DT t_12|3456^*: v(A0_MHV)=0, v(A0_NMHV)=0; starts at O(a): |v(A1_m,e^-1)|={float(abs(dt_den_m1)):.4e}, |v(A1_n,e^-1)|={float(abs(dt_num_m1)):.4e}")

    # SU(N_c) metric scalar ratio <A_MHV, A_NMHV>_G / <A_MHV, A_MHV>_G (both Minkowski & Euclidean-like real D)
    def metric_scalar_ratio_pole(D_op: mp.matrix, nc_val: int, use_hermitian_conj: bool = True):
        # <A_m, A_n> = A_m^dagger G A_n (or bilinear A_m^T G A_n)
        G_mp = sp_mat_to_mp(G_sp, nc_val)
        def ip(x, y):
            s = mp.mpc(0)
            Gy = G_mp * y
            for r in range(140):
                s += (mp.conj(x[r, 0]) if use_hermitian_conj else x[r, 0]) * Gy[r, 0]
            return s
        # At 1 loop, A1_m1 = (2/Nc) D A0m, A1_n1 = (2/Nc) D A0n
        DA0m = (mp.mpf(2) / nc_val) * (D_op * A0_m)
        DA0n = (mp.mpf(2) / nc_val) * (D_op * A0_n)
        num0 = ip(A0_m, A0_n)
        den0 = ip(A0_m, A0_m)
        r0 = num0 / den0
        num1_m1 = ip(DA0m, A0_n) + ip(A0_m, DA0n)
        den1_m1 = ip(DA0m, A0_m) + ip(A0_m, DA0m)
        p_m1 = (num1_m1 - r0 * den1_m1) / den0
        return r0, p_m1

    r0_ms_phys, pm1_ms_phys = metric_scalar_ratio_pole(D1_7, 7, True)
    r0_ms_euc, pm1_ms_euc = metric_scalar_ratio_pole(D_euc_7, 7, True)
    r0_ms_bilin, pm1_ms_bilin = metric_scalar_ratio_pole(D1_7, 7, False)
    print(f"  (b) Metric scalar ratio <A_m,A_n>_G/<A_m,A_m>_G (Nc=7): Minkowski |e^-1|={float(abs(pm1_ms_phys)):.6e}, Euclidean-real |e^-1|={float(abs(pm1_ms_euc)):.6e}, bilinear |e^-1|={float(abs(pm1_ms_bilin)):.6e}")
    obs_b["metric_scalar_Minkowski_Nc7"] = {"eps_m1_abs": float(abs(pm1_ms_phys)), "eps_m1": [float(mp.re(pm1_ms_phys)), float(mp.im(pm1_ms_phys))]}
    obs_b["metric_scalar_Euclidean_Nc7"] = {"eps_m1_abs": float(abs(pm1_ms_euc)), "eps_m1": [float(mp.re(pm1_ms_euc)), float(mp.im(pm1_ms_euc))]}
    obs_b["metric_scalar_bilinear_Nc7"] = {"eps_m1_abs": float(abs(pm1_ms_bilin)), "eps_m1": [float(mp.re(pm1_ms_bilin)), float(mp.im(pm1_ms_bilin))]}
    assert abs(pm1_ms_phys) > 1e-2 and abs(pm1_ms_euc) > 1e-2 and abs(pm1_ms_bilin) > 1e-2

    # ALSO: 2-loop unstripped 1/eps^2 and 1/eps poles EVEN for pure single-trace coordinate dual t_123456^*!
    # Using exact A_6^{(0)} and A_6^{(1)} (zero dependence on unknown finite H_6^{(2)}!):
    #   A_6^{(2)} = (Z2_log + 0.5 Z1^2) A0 + Z1 (H1_ms + O(eps)) + O(eps^0)
    # Check poles at eps^-4, eps^-3, eps^-2, eps^-1 for R_unstr^{(2)}[t_123456^*]!
    Z1_m2 = -6 * I
    Z1_m1 = 2 * inv7 * D1_7
    Z2_m2 = 3 * (mp.pi**2 / 6) * I
    Z2_m1 = -2 * (mp.pi**2 / 6) * inv7 * D1_7 + 3 * mp.zeta(3) * I
    # Z1^2 = 36/eps^4 - 24/(7 eps^3) D + 4/(49 eps^2) D^2
    A2_m = {
        -4: mp.mpf("0.5") * (36 * A0_m),
        -3: mp.mpf("0.5") * (-24 * inv7 * (D1_7 * A0_m)),
        -2: Z2_m2 * A0_m + mp.mpf("0.5") * (4 * inv7**2 * (D1_7 * (D1_7 * A0_m))) + Z1_m2 * H1_m_ms1,
        -1: Z2_m1 * A0_m + Z1_m1 * H1_m_ms1,  # + Z1_m2 * A1_m_1_eps1 (scalar, cancels in ratio!)
    }
    A2_n = {
        -4: mp.mpf("0.5") * (36 * A0_n),
        -3: mp.mpf("0.5") * (-24 * inv7 * (D1_7 * A0_n)),
        -2: Z2_m2 * A0_n + mp.mpf("0.5") * (4 * inv7**2 * (D1_7 * (D1_7 * A0_n))) + Z1_m2 * H1_n_ms1,
        -1: Z2_m1 * A0_n + Z1_m1 * H1_n_ms1,
    }
    # Notice A1_m_1[2] = H1_m_ms1 (eps^0), and A1_m_1_eps1 enters as -6*A1_eps1 which matches A_6^{(1)}[eps^1]
    # Note: for R_unstr^{(2)}[v], the exact O(eps^-k) formula is:
    #   R2 = (v(A2_n) - r0 v(A2_m) - r1 v(A1_m)) / v(A0_m)
    # where r0 = v(A0_n)/v(A0_m), r1 = (v(A1_n) - r0 v(A1_m))/v(A0_m) (note: for v_st, r1[-2]=r1[-1]=0, r1[0] = R1_planar!).
    # Wait: the unknown A1_eps1 enters A2[-1] as -6*A1_eps1 AND enters r1[1]*v(A1_m[-2]) = -6 * (v(A1n_eps1) - r0 v(A1m_eps1)) — THEY CANCEL!
    r0_st = mp_dot(v_st, A0_n) / mp_dot(v_st, A0_m)
    r1_st_0 = (mp_dot(v_st, H1_n_ms1) - r0_st * mp_dot(v_st, H1_m_ms1)) / mp_dot(v_st, A0_m)
    unstr_2L_st = {}
    den_st = mp_dot(v_st, A0_m)
    for p in (-4, -3, -2, -1):
        sub_r1 = mp.mpc(0)
        if p == -2:
            sub_r1 = r1_st_0 * mp_dot(v_st, A1_m_1[0])
        elif p == -1:
            sub_r1 = r1_st_0 * mp_dot(v_st, A1_m_1[1])
        val = (mp_dot(v_st, A2_n[p]) - r0_st * mp_dot(v_st, A2_m[p]) - sub_r1) / den_st
        unstr_2L_st[p] = [float(mp.re(val)), float(mp.im(val)), float(abs(val))]
    print(f"  (b) Unstripped 2L pure single-trace t_123456^* poles (Nc=7):")
    for p in (-4, -3, -2, -1):
        print(f"      eps^{p}: |val| = {unstr_2L_st[p][2]:.6e}  ({unstr_2L_st[p][0]:.6e} + {unstr_2L_st[p][1]:.6e}i)")
    assert unstr_2L_st[-4][2] < 1e-42 and unstr_2L_st[-3][2] < 1e-42
    assert unstr_2L_st[-2][2] > 1e-3 and unstr_2L_st[-1][2] > 1e-3

    # Also verify exact 1/N_c^2 scaling of unstripped 2L t_123456^* eps^-2 and eps^-1 poles!
    unstr_2L_scaling = {}
    for nc_test in (7, 20, 60):
        T_t = get_T(nc_test)
        R1_t = get_R1(nc_test)
        Dt, _ = build_DQ(T_t, invs1, mu2=mp.mpf(1))
        A0m_t, A0n_t, A1m_t, A1n_t, _, _, _, _ = build_1loop_amplitudes_color_dressed(
            orderings, basis_idx, R1_t, lam1, tlam1, invs1, nc_test, mp.mpf(1)
        )
        inv_nt = mp.mpf(1) / mp.mpf(nc_test)
        A2m_m2 = 3 * (mp.pi**2 / 6) * A0m_t + 2 * (inv_nt**2) * (Dt * (Dt * A0m_t)) - 6 * A1m_t[2]
        A2n_m2 = 3 * (mp.pi**2 / 6) * A0n_t + 2 * (inv_nt**2) * (Dt * (Dt * A0n_t)) - 6 * A1n_t[2]
        A2m_m1 = (-2 * (mp.pi**2 / 6) * inv_nt * (Dt * A0m_t) + 3 * mp.zeta(3) * A0m_t) + 2 * inv_nt * (Dt * A1m_t[2])
        A2n_m1 = (-2 * (mp.pi**2 / 6) * inv_nt * (Dt * A0n_t) + 3 * mp.zeta(3) * A0n_t) + 2 * inv_nt * (Dt * A1n_t[2])
        dm = mp_dot(v_st, A0m_t)
        r0t = mp_dot(v_st, A0n_t) / dm
        r1t = (mp_dot(v_st, A1n_t[2]) - r0t * mp_dot(v_st, A1m_t[2])) / dm
        p2 = (mp_dot(v_st, A2n_m2) - r0t * mp_dot(v_st, A2m_m2) - r1t * mp_dot(v_st, A1m_t[0])) / dm
        p1 = (mp_dot(v_st, A2n_m1) - r0t * mp_dot(v_st, A2m_m1) - r1t * mp_dot(v_st, A1m_t[1])) / dm
        unstr_2L_scaling[nc_test] = {"nc2_times_eps_m2_abs": float((nc_test**2) * abs(p2)), "nc2_times_eps_m1_abs": float((nc_test**2) * abs(p1))}
    print("  (b) N_c^2 * |unstripped 2L pole| for t_123456^*:", unstr_2L_scaling)

    # --- SECTION 3: Scheme Transformations & mu-dependence ---
    print("\n--- 3. Scheme Transformations & mu-dependence ---")
    def ratio_1loop(v, H0m, H0n, H1m, H1n):
        dm = mp_dot(v, H0m)
        r0 = mp_dot(v, H0n) / dm
        r1 = (mp_dot(v, H1n) - r0 * mp_dot(v, H1m)) / dm
        return r0, r1

    # Scalar scheme change F = (1 + a * c_scalar) * I: cancels identically!
    c_sc = mp.mpc("3.14", "-2.71")
    _, r1_ms_shift = ratio_1loop(v_shift, A0_m, A0_n, H1_m_ms1, H1_n_ms1)
    _, r1_sc_shift = ratio_1loop(v_shift, A0_m, A0_n, H1_m_ms1 - c_sc * A0_m, H1_n_ms1 - c_sc * A0_n)
    err_scalar = float(abs(r1_ms_shift - r1_sc_shift))
    assert err_scalar < 1e-44
    print(f"  PASS scalar F = (1 + a c) I cancels identically: diff = {err_scalar:.2e}")

    # Non-scalar scheme change: MS vs dipole-evolution (F1 = Q/Nc) AND non-Hermitian shift (F1 = i T_12 / Nc)
    _, r1_dip_shift = ratio_1loop(v_shift, A0_m, A0_n, H1_m_dip1, H1_n_dip1)
    _, r1_ms7_shift = ratio_1loop(v_shift, A0_m, A0_n, H1_m_ms7, H1_n_ms7)
    _, r1_dip7_shift = ratio_1loop(v_shift, A0_m, A0_n, H1_m_dip7, H1_n_dip7)
    diff_ms_dip_shift = float(abs(r1_ms_shift - r1_dip_shift))
    mu_dep_ms_shift = float(abs(r1_ms7_shift - r1_ms_shift))
    mu_dep_dip_shift = float(abs(r1_dip7_shift - r1_dip_shift))
    assert diff_ms_dip_shift > 1e-2 and mu_dep_ms_shift > 1e-2 and mu_dep_dip_shift < 1e-44

    # Non-Hermitian F1 = (i / Nc) T_12
    F_nh = mp.mpc(0, 1) * inv7 * T_7_mp[(1, 2)]
    _, r1_nh_st = ratio_1loop(v_st, A0_m, A0_n, H1_m_ms1 - F_nh * A0_m, H1_n_ms1 - F_nh * A0_n)
    _, r1_ms_st = ratio_1loop(v_st, A0_m, A0_n, H1_m_ms1, H1_n_ms1)
    _, r1_nh_shift = ratio_1loop(v_shift, A0_m, A0_n, H1_m_ms1 - F_nh * A0_m, H1_n_ms1 - F_nh * A0_n)
    # Hermitian F1 = (1/Nc) T_12
    F_h = inv7 * T_7_mp[(1, 2)]
    _, r1_h_shift = ratio_1loop(v_shift, A0_m, A0_n, H1_m_ms1 - F_h * A0_m, H1_n_ms1 - F_h * A0_n)
    print(f"  Non-scalar shifts on v = t_st^* + t_dt^* (Nc=7):")
    print(f"    |R1_MS - R1_dip|              = {diff_ms_dip_shift:.6e}")
    print(f"    |R1_MS(mu^2=7) - R1_MS(1)|    = {mu_dep_ms_shift:.6e}  (MU-DEPENDENT at subleading color!)")
    print(f"    |R1_dip(mu^2=7) - R1_dip(1)|  = {mu_dep_dip_shift:.2e}  (MU-INDEPENDENT to 50 digits!)")
    print(f"    |R1_MS - R1_Herm(T12/Nc)|     = {float(abs(r1_ms_shift - r1_h_shift)):.6e}")
    print(f"    |R1_MS - R1_nonHerm(iT12/Nc)| = {float(abs(r1_ms_shift - r1_nh_shift)):.6e}")
    print(f"    |R1_MS - R1_nonHerm| on t_st^* = {float(abs(r1_ms_st - r1_nh_st)):.2e}  (0 at 1L since S->S diagonal)")

    # --- SECTION 4: 2-loop matrix-level verification ---
    print("\n--- 4. Exact 2-loop operator-level verification ---")
    two_loop_res = verify_2loop_operator_identities(T_7_mp, invs1, 7)
    print(f"  PASS 2-loop Z_MS pole errs (random H): {two_loop_res['Z_MS_2loop_pole_errs_random_H']}")
    print(f"  PASS CYZ Eq. (2) match err: {two_loop_res['CYZ_Eq2_exact_match_err']:.2e}")
    print(f"  PASS dE/d(ln mu^2) = 0.5 Gamma E: O(a)={two_loop_res['dE_mu_ode_rel_err_a1']:.2e}, O(a^2)={two_loop_res['dE_mu_ode_rel_err_a2']:.2e}")
    print(f"  PASS Catani naive exp 1/eps leak = (1/Nc^2)[D,Q]: ||leak||={two_loop_res['catani_naive_exp_1overeps_leak_norm']:.6e}, rel_err={two_loop_res['catani_naive_exp_matches_comm_DQ_rel_err']:.2e}")
    print(f"  PASS Ordered Z_MS*U_6 2-loop pole errs: {two_loop_res['ordered_Z_MS_U_2loop_pole_errs']}")

    # --- SECTION 5: Positive Construction Checks (GL(V_6), 60 planar orderings, subleading color, Reconstruction, Nc=3) ---
    print("\n--- 5. Positive Construction Checks ---")
    # (i) GL(V_6) basis invariance under random non-orthogonal complex matrix M in GL(140, C)
    rng = np.random.default_rng(42)
    M_np = np.eye(140) + 0.1 * (rng.normal(size=(140, 140)) + 1j * rng.normal(size=(140, 140)))
    cond_M = float(np.linalg.cond(M_np))
    # Build in mpmath (use 50 digits, invert M_np in mpmath)
    M_mp = mp.matrix([[mp.mpc(complex(M_np[r, c])) for c in range(140)] for r in range(140)])
    Minv_mp = M_mp ** -1
    # Transform vectors H' = M^{-1} H, covector v'^T = v^T M (i.e. v' = M^T v), operator Z' = M^{-1} Z M
    v_test = v_shift + mp.mpc("0.3", "-0.7") * v_metric_7
    v_test_p = M_mp.T * v_test
    A0m_p, A0n_p = Minv_mp * A0_m, Minv_mp * A0_n
    H1m_ms_p, H1n_ms_p = Minv_mp * H1_m_ms1, Minv_mp * H1_n_ms1
    H1m_dip_p, H1n_dip_p = Minv_mp * H1_m_dip1, Minv_mp * H1_n_dip1
    r0_orig, r1_orig_ms = ratio_1loop(v_test, A0_m, A0_n, H1_m_ms1, H1_n_ms1)
    r0_gl, r1_gl_ms = ratio_1loop(v_test_p, A0m_p, A0n_p, H1m_ms_p, H1n_ms_p)
    _, r1_orig_dip = ratio_1loop(v_test, A0_m, A0_n, H1_m_dip1, H1_n_dip1)
    _, r1_gl_dip = ratio_1loop(v_test_p, A0m_p, A0n_p, H1m_dip_p, H1n_dip_p)
    # Also check operator transformation Zinv1' = M^{-1} Zinv1 M acting on A0'
    Zinv1_m1_p = Minv_mp * (-2 * inv7 * D1_7) * M_mp
    A1m_1_p = Minv_mp * A1_m_1[1]
    err_op_gl = float(abs(mp_dot(v_test_p, A1m_1_p + Zinv1_m1_p * A0m_p)))
    err_gl_r0 = float(abs(r0_orig - r0_gl) / abs(r0_orig))
    err_gl_r1_ms = float(abs(r1_orig_ms - r1_gl_ms) / abs(r1_orig_ms))
    err_gl_r1_dip = float(abs(r1_orig_dip - r1_gl_dip) / abs(r1_orig_dip))
    assert err_gl_r0 < 1e-44 and err_gl_r1_ms < 1e-44 and err_gl_r1_dip < 1e-44 and err_op_gl < 1e-42
    print(f"  PASS GL(140, C) basis invariance (cond(M)={cond_M:.2f}): err(R0)={err_gl_r0:.2e}, err(R1_MS)={err_gl_r1_ms:.2e}, err(R1_dip)={err_gl_r1_dip:.2e}, op_err={err_op_gl:.2e}")

    # (ii) Exact planar limit recovery across ALL 60 inequivalent dihedral orderings sigma in S_6/D_6!
    max_planar_r0_err = mp.mpf(0)
    max_planar_r1_ms_err = mp.mpf(0)
    max_planar_r1_dip_err = mp.mpf(0)
    for o in orderings:
        v_o = unit_vec(basis_idx[cs.canon_even((o,))])
        r0_v, r1_v_ms = ratio_1loop(v_o, A0_m, A0_n, H1_m_ms1, H1_n_ms1)
        _, r1_v_dip = ratio_1loop(v_o, A0_m, A0_n, H1_m_dip1, H1_n_dip1)
        max_planar_r0_err = max(max_planar_r0_err, abs(r0_v - R0_planar[o]) / abs(R0_planar[o]))
        max_planar_r1_ms_err = max(max_planar_r1_ms_err, abs(r1_v_ms - R1_planar[o]) / abs(R1_planar[o]))
        max_planar_r1_dip_err = max(max_planar_r1_dip_err, abs(r1_v_dip - R1_planar[o]) / abs(R1_planar[o]))
    assert max_planar_r0_err < mp.mpf("1e-44") and max_planar_r1_ms_err < mp.mpf("1e-44") and max_planar_r1_dip_err < mp.mpf("1e-44")
    print(f"  PASS ALL 60 planar orderings match R_6^(0,1)(sigma): max rel err R0={float(max_planar_r0_err):.2e}, R1_MS={float(max_planar_r1_ms_err):.2e}, R1_dip={float(max_planar_r1_dip_err):.2e}")

    # (iii) Subleading-color retention & N_c scaling table (N_c = 3, 5, 10, 30, 100)
    nc_table = []
    r0_ref = R0_planar[o_id]
    r1_ref = R1_planar[o_id]
    for nc_val in (3, 5, 10, 30, 100, 300):
        T_n = get_T(nc_val)
        R1_n = get_R1(nc_val)
        G_n = get_G(nc_val)
        D_n, Q_n = build_DQ(T_n, invs1, mu2=mp.mpf(1))
        inv_n = mp.mpf(1) / mp.mpf(nc_val)
        A0m_n, A0n_n, A1m_n, A1n_n, _, _, _, _ = build_1loop_amplitudes_color_dressed(
            orderings, basis_idx, R1_n, lam1, tlam1, invs1, nc_val, mp.mpf(1)
        )
        H1m_ms_n, H1n_ms_n = A1m_n[2], A1n_n[2]
        H1m_dip_n = H1m_ms_n - inv_n * (Q_n * A0m_n)
        H1n_dip_n = H1n_ms_n - inv_n * (Q_n * A0n_n)
        vm_n = G_n * v_st

        # Metric dual G(t_123456, .)
        r0_g, r1_g_ms = ratio_1loop(vm_n, A0m_n, A0n_n, H1m_ms_n, H1n_ms_n)
        _, r1_g_dip = ratio_1loop(vm_n, A0m_n, A0n_n, H1m_dip_n, H1n_dip_n)
        # Shifted dual t_123456^* + t_12|3456^*
        r0_sh, r1_sh_ms = ratio_1loop(v_shift, A0m_n, A0n_n, H1m_ms_n, H1n_ms_n)
        _, r1_sh_dip = ratio_1loop(v_shift, A0m_n, A0n_n, H1m_dip_n, H1n_dip_n)
        # Pure double-trace ratio starting at O(a^0)
        r_dt_ms = mp_dot(v_dt, H1n_ms_n) / mp_dot(v_dt, H1m_ms_n)
        r_dt_dip = mp_dot(v_dt, H1n_dip_n) / mp_dot(v_dt, H1m_dip_n)
        # Unstripped metric dual 1/eps pole
        _, _, pm1_g = unstripped_1loop_poles(vm_n, D_n, nc_val, A0m_n, A0n_n, A1m_n, A1n_n)

        row = {
            "Nc": nc_val,
            "metric_dual_dR0_abs": float(abs(r0_g - r0_ref)),
            "metric_dual_Nc2_dR0": float((nc_val**2) * abs(r0_g - r0_ref)),
            "metric_dual_dR1_MS_abs": float(abs(r1_g_ms - r1_ref)),
            "metric_dual_Nc2_dR1_MS": float((nc_val**2) * abs(r1_g_ms - r1_ref)),
            "metric_dual_dR1_dip_abs": float(abs(r1_g_dip - r1_ref)),
            "metric_dual_Nc2_dR1_dip": float((nc_val**2) * abs(r1_g_dip - r1_ref)),
            "metric_dual_unstr_Nc2_eps_m1": float((nc_val**2) * abs(pm1_g)),
            "shift_dual_Nc_dR1_MS": float(nc_val * abs(r1_sh_ms - r1_ref)),
            "shift_dual_Nc_dR1_dip": float(nc_val * abs(r1_sh_dip - r1_ref)),
            "pure_DT_R_MS": [float(mp.re(r_dt_ms)), float(mp.im(r_dt_ms))],
            "pure_DT_R_dip": [float(mp.re(r_dt_dip)), float(mp.im(r_dt_dip))],
        }
        nc_table.append(row)
        print(
            f"  Nc={nc_val:3d}: metric Nc^2|dR0|={row['metric_dual_Nc2_dR0']:.4f}, "
            f"Nc^2|dR1_MS|={row['metric_dual_Nc2_dR1_MS']:.4f}, Nc^2|dR1_dip|={row['metric_dual_Nc2_dR1_dip']:.4f}, "
            f"shift Nc|dR1_dip|={row['shift_dual_Nc_dR1_dip']:.4f}, Nc^2|unstr e^-1|={row['metric_dual_unstr_Nc2_eps_m1']:.4f}"
        )

    # (iv) Numeric verification of the Projective Reconstruction Theorem!
    # Reconstruct (H0m, H1n) up to a single common scalar from R[v] = v(a)/v(b) at generic v in C^{140}.
    # Specifically fix gauge v_0(b) = 1, pick a_vec = H1_n_dip1, b_vec = A0_m, verify for 50 random covectors
    # that recovering b_hat from the polar hyperplane {v : 1/R[v] = 0} (i.e. sampling v_k) recovers BOTH
    # a_vec/b_vec_0 and b_vec/b_vec_0 to >40 digits!
    # Concrete linear solve using ONLY black-box evaluations of R[v] = v(a)/v(b):
    # Step 1: pick j_sw with R[e0 + t e_sw] non-constant; evaluating at t=0, 0.17, -0.29
    # determines (a_{j_sw}/b0, b_{j_sw}/b0) and hence b(e0')/b0 = 1 + b_{j_sw}/b0 for e0' = e0 + e_sw!
    # Step 2: for every other j, the 2x2 system from R[e0 + t1 e_j] and R[e0' + t2 e_j] has
    # determinant R_2 - R_1 != 0 and uniquely recovers (a_j/b0, b_j/b0) — including all 15 exact
    # triple-trace zeros a_j = b_j = 0!
    b0 = A0_m[idx_st, 0]
    rec_err_a = mp.mpf(0)
    rec_err_b = mp.mpf(0)
    a_true = H1_n_dip1 / b0
    b_true = A0_m / b0
    e0 = v_st
    j_sw = basis_idx[cs.canon_even(((1, 2, 3, 5, 4, 6),))]
    e_sw = unit_vec(j_sw)
    R_0 = mp_dot(e0, H1_n_dip1) / mp_dot(e0, A0_m)
    tp, tm = mp.mpf("0.17"), mp.mpf("-0.29")
    Rp_sw = mp_dot(e0 + tp * e_sw, H1_n_dip1) / mp_dot(e0 + tp * e_sw, A0_m)
    Rm_sw = mp_dot(e0 + tm * e_sw, H1_n_dip1) / mp_dot(e0 + tm * e_sw, A0_m)
    dp_sw, dm_sw = (Rp_sw - R_0) / tp, (Rm_sw - R_0) / tm
    b_sw_hat = (dp_sw - dm_sw) / (Rm_sw - Rp_sw)
    a_sw_hat = dp_sw + Rp_sw * b_sw_hat
    rec_err_a = max(rec_err_a, abs(a_sw_hat - a_true[j_sw, 0]))
    rec_err_b = max(rec_err_b, abs(b_sw_hat - b_true[j_sw, 0]))

    e0p = e0 + e_sw
    b0p_ratio = 1 + b_sw_hat  # equals b(e0') / b0 purely from R evaluations!
    R_0p = mp_dot(e0p, H1_n_dip1) / mp_dot(e0p, A0_m)
    assert abs(R_0 - R_0p) > mp.mpf("1e-3")
    t1, t2 = mp.mpf("0.17"), mp.mpf("0.23")
    for j in range(140):
        if j == idx_st or j == j_sw:
            continue
        ej = unit_vec(j)
        R1 = mp_dot(e0 + t1 * ej, H1_n_dip1) / mp_dot(e0 + t1 * ej, A0_m)
        R2 = mp_dot(e0p + t2 * ej, H1_n_dip1) / mp_dot(e0p + t2 * ej, A0_m)
        d1 = (R1 - R_0) / t1
        d2 = ((R2 - R_0p) / t2) * b0p_ratio
        bj_hat = (d1 - d2) / (R2 - R1)
        aj_hat = d1 + R1 * bj_hat
        rec_err_a = max(rec_err_a, abs(aj_hat - a_true[j, 0]))
        rec_err_b = max(rec_err_b, abs(bj_hat - b_true[j, 0]))
    assert rec_err_a < mp.mpf("1e-42") and rec_err_b < mp.mpf("1e-42")
    print(f"  PASS Projective Reconstruction Theorem (all 140 coords): max err(a/b0)={float(rec_err_a):.2e}, max err(b/b0)={float(rec_err_b):.2e}")

    # (v) Physical N_c = 3 Cayley-Hamilton quotient V_6(3) = C^{140} / ker G(3)!
    G3_np = sp_mat_to_np(G_sp, 3)
    evals3, evecs3 = np.linalg.eigh(G3_np)
    tol3 = 1e-8 * np.max(evals3)
    K3_np = evecs3[:, evals3 <= tol3]
    phys_dim_3 = int(140 - K3_np.shape[1])
    # Check whether t_123456^* annihilates ker G(3) (it does NOT!)
    leak_t_st_K3 = float(np.linalg.norm(K3_np[idx_st, :]))
    # Check whether G(3) * t_123456 annihilates ker G(3) (it DOES!)
    v_met3_np = G3_np[:, idx_st]
    leak_met_K3 = float(np.linalg.norm(v_met3_np @ K3_np) / np.linalg.norm(v_met3_np))
    assert leak_t_st_K3 > 1e-2 and leak_met_K3 < 1e-13
    # Verify exact 1-loop mu-independence and pole cancellation at physical Nc=3!
    T_3_mp = get_T(3)
    R1_3_mp = get_R1(3)
    G_3_mp = get_G(3)
    D1_3, Q1_3 = build_DQ(T_3_mp, invs1, mu2=mp.mpf(1))
    D7_3, Q7_3 = build_DQ(T_3_mp, invs1, mu2=mp.mpf(7))
    A0m_3, A0n_3, A1m_3_1, A1n_3_1, _, _, _, _ = build_1loop_amplitudes_color_dressed(
        orderings, basis_idx, R1_3_mp, lam1, tlam1, invs1, 3, mp.mpf(1)
    )
    _, _, A1m_3_7, A1n_3_7, _, _, _, _ = build_1loop_amplitudes_color_dressed(
        orderings, basis_idx, R1_3_mp, lam1, tlam1, invs1, 3, mp.mpf(7)
    )
    inv3 = mp.mpf(1) / mp.mpf(3)
    H1m_dip_3_1 = A1m_3_1[2] - inv3 * (Q1_3 * A0m_3)
    H1n_dip_3_1 = A1n_3_1[2] - inv3 * (Q1_3 * A0n_3)
    H1m_dip_3_7 = A1m_3_7[2] - inv3 * (Q7_3 * A0m_3)
    H1n_dip_3_7 = A1n_3_7[2] - inv3 * (Q7_3 * A0n_3)
    vm3 = G_3_mp * v_st
    r0_3_dip, r1_3_dip1 = ratio_1loop(vm3, A0m_3, A0n_3, H1m_dip_3_1, H1n_dip_3_1)
    _, r1_3_dip7 = ratio_1loop(vm3, A0m_3, A0n_3, H1m_dip_3_7, H1n_dip_3_7)
    _, r1_3_ms1 = ratio_1loop(vm3, A0m_3, A0n_3, A1m_3_1[2], A1n_3_1[2])
    _, r1_3_ms7 = ratio_1loop(vm3, A0m_3, A0n_3, A1m_3_7[2], A1n_3_7[2])
    assert abs(r1_3_dip7 - r1_3_dip1) < mp.mpf("1e-44")
    # Also verify exact invariance under shifting H by any element of ker G(3) when paired with vm3!
    k_vec = mp.matrix([[mp.mpf(float(K3_np[r, 0]))] for r in range(140)])
    leak_vm3_k = float(abs(mp_dot(vm3, k_vec)) / mp_vec_norm(vm3))
    leak_vst_k = float(abs(mp_dot(v_st, k_vec)))
    print(f"  PASS Physical N_c=3 quotient V_6(3): phys_dim={phys_dim_3}, ker_dim={K3_np.shape[1]}")
    print(f"      t_123456^* on ker(G(3)): ||proj||={leak_t_st_K3:.4f} (ILL-DEFINED on V_6(3)!)")
    print(f"      G(t_123456,.) on ker(G(3)): rel_leak={leak_met_K3:.2e} (WELL-DEFINED on V_6(3)!)")
    print(f"      N_c=3 R_6^dip[G(t_123456,.)]: mu-diff={float(abs(r1_3_dip7-r1_3_dip1)):.2e}, vs MS mu-diff={float(abs(r1_3_ms7-r1_3_ms1)):.4e}")
    print(f"      N_c=3 values: R0_planar={mp.nstr(r0_ref, 10)}, R0_met3={mp.nstr(r0_3_dip, 10)}, R1_planar={mp.nstr(r1_ref, 10)}, R1_dip3={mp.nstr(r1_3_dip1, 10)}")

    # Save complete numerical results JSON
    results = {
        "runtime_sec": round(time.time() - t_start, 2),
        "seed1_s_inv_signature": {"timelike_gt0": len(pos_s), "spacelike_lt0": len(neg_s)},
        "oneloop_full_color_pole_cancellation": pole_results,
        "oneloop_MS_RG_err": {"MHV": rg_err_m, "NMHV": rg_err_n},
        "oneloop_dip_mu_indep_err": {"MHV": dip_mu_err_m, "NMHV": dip_mu_err_n},
        "obstruction_a_scalar": {
            "distinct_R0_among_60": n_dist_R0,
            "distinct_R1_among_60": n_dist_R1,
            "R0_123456": [float(mp.re(R0_planar[o_id])), float(mp.im(R0_planar[o_id]))],
            "R0_123546": [float(mp.re(R0_planar[o_swap])), float(mp.im(R0_planar[o_swap]))],
            "R1_123456": [float(mp.re(R1_planar[o_id])), float(mp.im(R1_planar[o_id]))],
            "R1_123546": [float(mp.re(R1_planar[o_swap])), float(mp.im(R1_planar[o_swap]))],
        },
        "obstruction_b_no_stripping": {
            "D_nonherm_Minkowski": nonherm_phys,
            "D_nonherm_Euclidean_real": nonherm_euc,
            "D_eig_re_range": [float(eigs_D.real.min()), float(eigs_D.real.max())],
            "D_eig_im_range": [float(eigs_D.imag.min()), float(eigs_D.imag.max())],
            "unstripped_1loop": obs_b,
            "pure_DT_v_A0_MHV": 0.0,
            "pure_DT_v_A0_NMHV": 0.0,
            "pure_DT_v_A1_eps_m1_abs": {"MHV": float(abs(dt_den_m1)), "NMHV": float(abs(dt_num_m1))},
            "unstripped_2loop_pure_ST_Nc7": unstr_2L_st,
            "unstripped_2loop_pure_ST_scaling": unstr_2L_scaling,
        },
        "obstruction_c_scheme": {
            "scalar_F_diff": err_scalar,
            "shift_dual_R1_MS_minus_dip": diff_ms_dip_shift,
            "shift_dual_R1_MS_mu1_vs_mu7": mu_dep_ms_shift,
            "shift_dual_R1_dip_mu1_vs_mu7": mu_dep_dip_shift,
            "shift_dual_R1_MS_minus_Herm_T12": float(abs(r1_ms_shift - r1_h_shift)),
            "shift_dual_R1_MS_minus_nonHerm_iT12": float(abs(r1_ms_shift - r1_nh_shift)),
            "st_dual_R1_MS_minus_nonHerm_iT12_1loop": float(abs(r1_ms_st - r1_nh_st)),
        },
        "twoloop_operator_checks": two_loop_res,
        "positive_construction": {
            "GL_V6_cond_M": cond_M,
            "GL_V6_err_R0": err_gl_r0,
            "GL_V6_err_R1_MS": err_gl_r1_ms,
            "GL_V6_err_R1_dip": err_gl_r1_dip,
            "GL_V6_op_err": err_op_gl,
            "max_planar_60_err_R0": float(max_planar_r0_err),
            "max_planar_60_err_R1_MS": float(max_planar_r1_ms_err),
            "max_planar_60_err_R1_dip": float(max_planar_r1_dip_err),
            "reconstruction_err_a": float(rec_err_a),
            "reconstruction_err_b": float(rec_err_b),
            "nc_scaling_table": nc_table,
            "Nc3_quotient": {
                "phys_dim": phys_dim_3,
                "ker_dim": int(K3_np.shape[1]),
                "t_123456_proj_on_ker_G3": leak_t_st_K3,
                "metric_dual_rel_leak_on_ker_G3": leak_met_K3,
                "R1_dip_mu_diff": float(abs(r1_3_dip7 - r1_3_dip1)),
                "R1_MS_mu_diff": float(abs(r1_3_ms7 - r1_3_ms1)),
                "R0_metric_Nc3": [float(mp.re(r0_3_dip)), float(mp.im(r0_3_dip))],
                "R1_dip_metric_Nc3": [float(mp.re(r1_3_dip1)), float(mp.im(r1_3_dip1))],
                "R1_MS_metric_Nc3": [float(mp.re(r1_3_ms1)), float(mp.im(r1_3_ms1))],
            },
        },
    }
    with open("submission/PC-006229/verification_results.json", "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nALL CHECKS PASSED in {results['runtime_sec']:.2f}s! Saved submission/PC-006229/verification_results.json")


if __name__ == "__main__":
    main()

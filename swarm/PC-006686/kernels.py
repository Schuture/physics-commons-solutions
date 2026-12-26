"""Three-neutron relativistic kernels in the dimer-axis frame and J^P partial-wave basis:
- Exchange kernel G_inf^Q(p, k) with Fermi minus signs, Wigner rotations, and smooth cutoff H(k)
  [Draper et al. 2023 (2303.10219) Sec. 3.2.2 & 4.2; Schaaf & Sharpe 2025/2026 (2512.24508) Sec. 2.2 & 3.1]
- Singularity-subtracted 1D partial-wave projection G_inf^{Q, J^P}(p, k)
- Lab-to-dimer transformation matrix I^Q(k) and I'^Q(k) [2512.24508 Sec. 3.4 & App. A]
- Short-range three-neutron K-matrix terms K_A, K_B, K'_A [2512.24508 Sec. 3.4.2 & Apps. B-C]
- Cyclic 9-term antisymmetrization A[X^{(u,u)}] [2303.10219 App. B]
"""

from functools import lru_cache
import math
import numpy as np
from numpy.polynomial.legendre import leggauss

from kinematics import (
    EYE2, SIGMA_X, SIGMA_Y, SIGMA_Z, SIGMA_VEC, T_C_TO_R_4,
    boost_to_cmf, boost_from_cmf, cutoff_H,
    wigner_rotation_D_half, rotation_align_to_z, rotation_D_j_euler,
    calY_lm_complex, calY_conj_lm_complex, Y_lm_complex,
    basis_32_labels, basis_20_labels, build_C20_from_32,
    build_JP_channels, build_channel_couplings, clebsch_gordan,
)


# ---------------------------------------------------------------------------
# Dimer-axis frame spin-pair conversion matrices in the COMPLEX basis
# |s=0, mu=0> = (|up,dn> - |dn,up>)/sqrt(2) -> M_0 = i sigma_2 / sqrt(2)
# |s=1, mu=+1> = |up,up>, |1,0> = (|up,dn>+|dn,up>)/sqrt(2), |1,-1> = |dn,dn>
# ---------------------------------------------------------------------------

def _pair_spin_matrices_complex():
    """Return list of (s, mu_s, 2x2 matrix M_{m_a, m_b} = <1/2 m_a, 1/2 m_b | s mu_s>)."""
    mats = {}
    mats[(0, 0)] = np.array([[0.0, 1.0], [-1.0, 0.0]], dtype=np.complex128) / math.sqrt(2.0)
    mats[(1, 1)] = np.array([[1.0, 0.0], [0.0, 0.0]], dtype=np.complex128)
    mats[(1, 0)] = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128) / math.sqrt(2.0)
    mats[(1, -1)] = np.array([[0.0, 0.0], [0.0, 1.0]], dtype=np.complex128)
    return mats


PAIR_SPIN_MATS = _pair_spin_matrices_complex()


def G_spin_matrix_20(E, P_vec, p_vec, k_vec, m_n=1.0, lmax=1, include_wigner=True, fermi_sign=-1.0):
    """Compute exact spin factor (-G^spin)_{(s',mu_s',m_sp); (s,mu_s,m_sk)} in the COMPLEX {s, mu_s, m_sk} basis.

    Directly evaluates [2512.24508 eq. (2.11)-(2.14)]:
        G_{p;k} = D^{(p,k) dag} G^{lab}_{p;k} D^{(k,p)}
    where G^{lab} = fermi_sign * delta_{m_sp, m_sa} delta_{m_sa', m_sk} delta_{m_sb', m_sb}.
    Using exact matrix contraction (zero ambiguity in transpose/conjugation!):
        Let U1 = D(R_{k,p}^{-1}), U2 = D(R_{k,b}^{-1}), V1 = D(R_{p,k}^{-1}), V2 = D(R_{p,b}^{-1}).
        Then for pair spin matrices M_f (final) and M_i (initial):
            <s' mu_s' m_sp | D^{(p,k)dag} (-P_{12}) D^{(k,p)} | s mu_s m_sk>
            = fermi_sign * [ U1 @ M_i @ U2^T @ V2^* @ M_f^dag @ V1^* ]_{m_sp, m_sk}
        Check:
          indices of U1 @ M_i @ U2^T: row = m_sa (=m_sp), col = m_sb (=m_sb')
          indices of V2^* @ M_f^dag @ V1^*: row = m_sb', col = m_sa' (=m_sk)!
          WAIT: let's verify index by index!
          Sum_{m_sa, m_sb, m_sa', m_sb'} [D^{(p,k)dag}]_{(m_sa'*, m_sb'*),(m_sa', m_sb')}
             * delta_{m_sp, m_sa} delta_{m_sa', m_sk} delta_{m_sb', m_sb}
             * [D^{(k,p)}]_{(m_sa, m_sb),(m_sa*, m_sb*)}
             * (M_f^*)_{m_sa'*, m_sb'*} (M_i)_{m_sa*, m_sb*}
          = Sum_{m_sb} [ (V1^dag)_{m_sa'*, m_sk} (V2^dag)_{m_sb'*, m_sb} (M_f^*)_{m_sa'*, m_sb'*} ]
                     * [ (U1)_{m_sp, m_sa*} (U2)_{m_sb, m_sb*} (M_i)_{m_sa*, m_sb*} ]
          = [ (U1 M_i U2^T) @ (V2^* M_f^dag V1^*) ]_{m_sp, m_sk}!!
          Check M_f^dag = (M_f^*)^T: (V2^* M_f^dag V1^*)_{m_sb, m_sk}
            = sum_{a', b'} V2^*_{m_sb, b'} M_f^*_{a', b'} V1^*_{a', m_sk}
            = sum_{a', b'} (V2^dag)_{b', m_sb} M_f^*_{a', b'} (V1^dag)_{m_sk, a'}!
            WAIT: V1^dag_{m_sa'*, m_sk} = V1^*_{m_sk, m_sa'*} = (V1^T)^*!
            So V1^dag_{a', k} = V1^*_{k, a'} -> we need V1^T^*, i.e. V1^dag!
            Let's check: sum_{a', b'} M_f^*_{a', b'} V1^dag_{a', k} V2^dag_{b', b}
            = sum_{a', b'} V2^*_{b, b'} M_f^dag_{b', a'} V1^dag_{a', k} = (V2^* M_f^dag V1^dag)_{b, k}!
            Thank God we wrote out every index!! We'll ALSO verify against explicit 8x8 tensor contraction in tests!
    Wait: check for s=s'=0, R=I: U1=U2=V1=V2=I, M_i=M_f=i s2/sqrt(2), M_f^dag = -i s2/sqrt(2).
    M_i @ M_f^dag = (+1/2) I_2! Times fermi_sign = -1/2 I_2! EXACT MATCH!
    """
    p_vec = np.asarray(p_vec)
    k_vec = np.asarray(k_vec)
    P_vec = np.asarray(P_vec)
    wp = np.sqrt(np.sum(p_vec * p_vec) + m_n * m_n)
    wk = np.sqrt(np.sum(k_vec * k_vec) + m_n * m_n)
    b_vec = P_vec - p_vec - k_vec
    wb = np.sqrt(np.sum(b_vec * b_vec) + m_n * m_n)

    if include_wigner:
        beta_Pk = (P_vec - k_vec) / (E - wk)
        beta_Pp = (P_vec - p_vec) / (E - wp)
        beta_p = p_vec / wp
        beta_k = k_vec / wk
        beta_b = b_vec / wb
        # U1 = D(R_{k,p}^{-1}), U2 = D(R_{k,b}^{-1}), and holomorphic D(R_{p,k}^{-1})^dag = D(R_{p,k}),
        # D(R_{p,b}^{-1})^* = D(R_{p,b})^T (equals .conj().T / .conj() for real kinematics, AND stays
        # strictly holomorphic in E, p, k for Cauchy contour deformation!).
        U1 = wigner_rotation_D_half(beta_Pk, beta_p, inverse=True)
        U2 = wigner_rotation_D_half(beta_Pk, beta_b, inverse=True)
        V1_inv_dag = wigner_rotation_D_half(beta_Pp, beta_k, inverse=False)
        V2_inv_conj = wigner_rotation_D_half(beta_Pp, beta_b, inverse=False).T
    else:
        U1 = U2 = V1_inv_dag = V2_inv_conj = EYE2

    # Precompute left factors (U1 M_i U2^T) and right factors (V2^* M_f^dag V1^dag)
    keys = [(0, 0)] if lmax == 0 else [(0, 0), (1, 1), (1, 0), (1, -1)]
    U2T = U2.T
    left = {ki: U1 @ PAIR_SPIN_MATS[ki] @ U2T for ki in keys}
    right = {kf: V2_inv_conj @ PAIR_SPIN_MATS[kf].conj().T @ V1_inv_dag for kf in keys}

    # Block shape: (len(keys), 2, len(keys), 2) indexed (kf, m_sp, ki, m_sk)
    nk = len(keys)
    out = np.zeros((nk, 2, nk, 2), dtype=np.complex128)
    for ia, kf in enumerate(keys):
        rf = right[kf]
        for ib, ki in enumerate(keys):
            out[ia, :, ib, :] = fermi_sign * (left[ki] @ rf)
    return out


def G_inf_Q_dimer(E, P_vec, p_vec, k_vec, m_n=1.0, m_pi=0.15, eps_H=0.0,
                  lmax=1, include_wigner=True, fermi_sign=-1.0, include_cutoff=True):
    """Full Q-form exchange kernel G_inf^Q(p, k) in the complex 20-d (or 2-d for lmax=0) dimer-axis basis.

    Returns matrix of shape (dim, dim) with basis = basis_20_labels(lmax).
    Note: b^2 - m_n^2 denominator uses E directly (pass E + i*eps for regulated real-axis version!).
    """
    p_vec = np.asarray(p_vec, dtype=np.complex128)
    k_vec = np.asarray(k_vec, dtype=np.complex128)
    P_vec = np.asarray(P_vec, dtype=np.complex128)
    wp = np.sqrt(np.sum(p_vec * p_vec) + m_n * m_n)
    wk = np.sqrt(np.sum(k_vec * k_vec) + m_n * m_n)
    Pmk = P_vec - k_vec
    Pmp = P_vec - p_vec
    sig_k = (E - wk) ** 2 - np.sum(Pmk * Pmk)
    sig_p = (E - wp) ** 2 - np.sum(Pmp * Pmp)

    if include_cutoff:
        Hp = cutoff_H(sig_p, m_n=m_n, m_pi=m_pi, eps_H=eps_H)
        Hk = cutoff_H(sig_k, m_n=m_n, m_pi=m_pi, eps_H=eps_H)
        Hpk = Hp * Hk
    else:
        Hpk = 1.0

    b_vec = P_vec - p_vec - k_vec
    b2 = (E - wp - wk) ** 2 - np.sum(b_vec * b_vec)
    denom = b2 - m_n * m_n

    # Boost k -> k_p^* (in p-spectator pair CMF) and p -> p_k^* (in k-spectator pair CMF)
    beta_Pp = Pmp / (E - wp)
    beta_Pk = Pmk / (E - wk)
    k_4 = np.concatenate([[wk], k_vec])
    p_4 = np.concatenate([[wp], p_vec])
    kp_star = boost_to_cmf(k_4, beta_Pp)[1:]
    pk_star = boost_to_cmf(p_4, beta_Pk)[1:]

    spin_blk = G_spin_matrix_20(E, P_vec, p_vec, k_vec, m_n=m_n, lmax=lmax,
                                include_wigner=include_wigner, fermi_sign=fermi_sign)
    # Assemble 20x20 (or 2x2) matrix:
    # Note index mapping: keys = [(0,0)] or [(0,0),(1,1),(1,0),(1,-1)]
    # In basis_20_labels: (l, m, s, mu_s, m_sk)
    b20 = basis_20_labels(lmax=lmax)
    keys = [(0, 0)] if lmax == 0 else [(0, 0), (1, 1), (1, 0), (1, -1)]
    kidx = {k: i for i, k in enumerate(keys)}
    # Precompute harmonic polynomials: standard QM convention <l'm'|G|lm> = int Y*_{l'm'} G Y_{lm}
    # matches 2512.24508 I = int Y* D D Y and transforms as D^(l) x D^(s) x D^(1/2) under SO(3)!
    y_kp = {(l, m): calY_conj_lm_complex(l, m, kp_star) for l in range(lmax + 1) for m in range(l, -l - 1, -1)}
    y_pk = {(l, m): calY_lm_complex(l, m, pk_star) for l in range(lmax + 1) for m in range(l, -l - 1, -1)}

    dim = len(b20)
    G = np.zeros((dim, dim), dtype=np.complex128)
    pref = Hpk / denom
    for i, (lp, mp, sp, musp, msp) in enumerate(b20):
        ia = kidx[(sp, musp)]
        ima = 0 if msp > 0 else 1
        ylp = y_kp[(lp, mp)]
        for j, (l, m, s, mus, msk) in enumerate(b20):
            ib = kidx[(s, mus)]
            imb = 0 if msk > 0 else 1
            G[i, j] = pref * ylp * y_pk[(l, m)] * spin_blk[ia, ima, ib, imb]
    return G


def G_inf_Q_numerator_dimer(E, p_mag, k_mag, x, m_n=1.0, m_pi=0.15, eps_H=0.0,
                            lmax=1, include_wigner=True, fermi_sign=-1.0, include_cutoff=True):
    """Numerator N(p, k, x) = (b^2 - m_n^2) * G_inf^Q(p z_hat, k (sqrt(1-x^2), 0, x)) in CM frame P=0.

    Also returns alpha(p, k) = (E - wp - wk)^2 - p^2 - k^2 - m_n^2 so denom = alpha - 2 p k x.
    """
    p_mag = complex(p_mag)
    k_mag = complex(k_mag)
    sx = math.sqrt(max(0.0, 1.0 - x * x))
    p_vec = np.array([0.0, 0.0, p_mag], dtype=np.complex128)
    k_vec = np.array([k_mag * sx, 0.0, k_mag * x], dtype=np.complex128)
    P_vec = np.zeros(3, dtype=np.complex128)

    wp = np.sqrt(p_mag * p_mag + m_n * m_n)
    wk = np.sqrt(k_mag * k_mag + m_n * m_n)
    sig_p = (E - wp) ** 2 - p_mag * p_mag
    sig_k = (E - wk) ** 2 - k_mag * k_mag
    if include_cutoff:
        Hpk = cutoff_H(sig_p, m_n=m_n, m_pi=m_pi, eps_H=eps_H) * cutoff_H(sig_k, m_n=m_n, m_pi=m_pi, eps_H=eps_H)
    else:
        Hpk = 1.0

    alpha = (E - wp - wk) ** 2 - p_mag * p_mag - k_mag * k_mag - m_n * m_n
    beta_Pp = -p_vec / (E - wp)
    beta_Pk = -k_vec / (E - wk)
    kp_star = boost_to_cmf(np.concatenate([[wk], k_vec]), beta_Pp)[1:]
    pk_star = boost_to_cmf(np.concatenate([[wp], p_vec]), beta_Pk)[1:]

    spin_blk = G_spin_matrix_20(E, P_vec, p_vec, k_vec, m_n=m_n, lmax=lmax,
                                include_wigner=include_wigner, fermi_sign=fermi_sign)
    b20 = basis_20_labels(lmax=lmax)
    keys = [(0, 0)] if lmax == 0 else [(0, 0), (1, 1), (1, 0), (1, -1)]
    kidx = {k: i for i, k in enumerate(keys)}
    y_kp = {(l, m): calY_conj_lm_complex(l, m, kp_star) for l in range(lmax + 1) for m in range(l, -l - 1, -1)}
    y_pk = {(l, m): calY_lm_complex(l, m, pk_star) for l in range(lmax + 1) for m in range(l, -l - 1, -1)}

    dim = len(b20)
    N = np.zeros((dim, dim), dtype=np.complex128)
    for i, (lp, mp, sp, musp, msp) in enumerate(b20):
        ia = kidx[(sp, musp)]
        ima = 0 if msp > 0 else 1
        ylp = y_kp[(lp, mp)]
        for j, (l, m, s, mus, msk) in enumerate(b20):
            ib = kidx[(s, mus)]
            imb = 0 if msk > 0 else 1
            N[i, j] = Hpk * ylp * y_pk[(l, m)] * spin_blk[ia, ima, ib, imb]
    return N, alpha


def _log_int_exact(alpha, pk2):
    """Exact integral int_{-1}^{1} dx / (alpha - pk2 * x) where pk2 = 2 p k.

    Uses log((alpha + pk2)/(alpha - pk2)) / pk2 = 2 atanh(pk2/alpha) / pk2 for small |pk2/alpha|
    to prevent catastrophic cancellation when p or k -> 0!
    """
    if abs(pk2) < 1e-6 * abs(alpha) or abs(pk2) < 1e-14:
        r = pk2 / alpha
        return (2.0 / alpha) * (1.0 + r * r / 3.0 + (r ** 4) / 5.0 + (r ** 6) / 7.0)
    # Wait: check sign! int_{-1}^1 dx / (alpha - pk2 x) = [-(1/pk2) ln(alpha - pk2 x)]_{-1}^{1}
    #   = (1/pk2) [ln(alpha + pk2) - ln(alpha - pk2)] = -(1/pk2) ln((alpha - pk2)/(alpha + pk2)).
    # Check for alpha = 1 + i*0+, pk2 = 2:
    #   (alpha - pk2) = -1 + i*0+, (alpha + pk2) = +3 + i*0+
    #   ln((alpha - pk2)/(alpha + pk2)) = ln(1/3) + i pi -> -(1/2)[ln(1/3) + i pi] = +(1/2) ln 3 - i pi/2!
    # Check Im part: int dx / (1 - 2x + i eps) has Im = -pi delta(1-2x) = -pi/2! EXACT!
    # Use log(a - pk2) - log(a + pk2) separately to stay on the principal branch across the real cut!
    # Check: Im(alpha) > 0 => arg(alpha - pk2) in (0, pi), arg(alpha + pk2) in (0, pi),
    #   so arg(alpha - pk2) - arg(alpha + pk2) in (-pi, pi)!
    # Note: for Im(alpha) < 0 (complex contour k' with Im(k') < 0, wait: check Im(alpha)!),
    #   with E real+i*eps and Im(wk') < 0, Im(E - wp - wk') > 0!
    #   Wait: if alpha = (A + i B)^2 - ..., when A < 0 and B > 0, Im(alpha) = 2 A B < 0!
    #   WHOA!! THAT'S A HUGE CATCH! Check principal branch of (a-pk2)/(a+pk2) carefully!
    #   For real-axis E + i*eps, b^2 - m^2 + i*eps always has Im(b^2 - m^2) = +eps > 0!
    #   For complex contour, alpha(p, k') - 2 p k' x traverses a smooth curve C in the complex plane;
    #   its integral is simply log(alpha + pk2) - log(alpha - pk2) ONLY if the segment [alpha-pk2, alpha+pk2]
    #   does NOT cross the negative real axis!
    # Single log of ratio ((alpha - pk2)/(alpha + pk2)) avoids the 2*pi*i branch jump when
    # alpha < 0 and both (alpha - pk2), (alpha + pk2) lie near the negative real axis (e.g., on
    # complex contours below breakup threshold)!
    # Check: Im((alpha - pk2)/(alpha + pk2)) = 2 * Re(pk2) * Im(alpha) / |alpha + pk2|^2 > 0
    # whenever Im(alpha) > 0 and pk2 > 0 (causal +i*eps prescription).
    ratio = (alpha - pk2) / (alpha + pk2)
    return -np.log(ratio) / pk2


class GPartialWaveProjector:
    """Fast, exact singularity-subtracted 1D partial-wave projector for G_inf^{Q, J^P}(p, k)."""

    def __init__(self, J, P, lmax=1, n_x=24, m_n=1.0, m_pi=0.15, eps_H=0.0,
                 include_wigner=True, fermi_sign=-1.0, include_cutoff=True):
        self.J = J
        self.P = P
        self.lmax = lmax
        self.n_x = n_x
        self.m_n = m_n
        self.m_pi = m_pi
        self.eps_H = eps_H
        self.include_wigner = include_wigner
        self.fermi_sign = fermi_sign
        self.include_cutoff = include_cutoff

        self.chans = build_JP_channels(J, P, lmax=lmax)
        self.n_chan = len(self.chans)
        self.b20 = basis_20_labels(lmax=lmax)
        self.dim20 = len(self.b20)
        self.xs, self.ws = leggauss(n_x)

        # Precompute coupling matrices for all M_J and precompute Y_{L, M_L}(acos(x), 0)
        # Recall exact 1D reduction (CM frame P=0, p = p z_hat, k = k (sin th, 0, cos th)):
        #   O^J_{a', a}(p, k) = [2 pi / (2J+1)] sum_{M_J} sum_{i, j}
        #       C^{J M_J}_{a'}(M_L'=0, i)^* sqrt((2L'+1)/(4 pi))
        #       * [int_{-1}^1 dx O_{i, j}(x) Y_{L, M_L}(acos x, 0)] C^{J M_J}_a(M_L, j)
        # Collapse sum over M_J into sparse tensor W_{a', a, i, j}(x) so each x evaluation is one einsum!
        # Wait: even faster! For each (M_L), precompute Y_{L, M_L}(acos x, 0).
        j2 = int(round(2 * J))
        m_js = [J - k for k in range(j2 + 1)]
        # Build list of unique (L, M_L) appearing in couplings
        self.L_ML_list = []
        lml_map = {}
        # Precompute coefficient matrix A_mat[a', a, k_lml, i, j]
        #Wait: dim of A_mat for J=3/2, lmax=1: 9*9*~20*20*20 -> ~6M entries, too big if dense!
        # Instead, store left vector L_vec[(M_J, a')] -> array(dim20) for M_L'=0,
        # and right matrix R_mat[(M_J, a)] -> list of (idx20, M_L, coeff)!
        # Then build weight tensor T_W[n_x, n_chan, dim20] (tiny!) or contract per (M_J, x)!
        self.M_J_data = []
        for M_J in m_js:
            coups = build_channel_couplings(J, M_J, self.chans, lmax=lmax)
            # Left: only entries with M_L' == 0!
            L_mat = np.zeros((self.n_chan, self.dim20), dtype=np.float64)
            for ap, entries in enumerate(coups):
                Lp = self.chans[ap][0]
                norm_Lp = math.sqrt((2 * Lp + 1) / (4.0 * math.pi))
                for idx, M_L, c in entries:
                    if M_L == 0:
                        L_mat[ap, idx] += norm_Lp * c
            # Right: R_arr[n_x, n_chan, dim20] already multiplied by Y_{L, M_L}(acos x, 0)!
            R_arr = np.zeros((n_x, self.n_chan, self.dim20), dtype=np.float64)
            for a, entries in enumerate(coups):
                La = self.chans[a][0]
                for idx, M_L, c in entries:
                    yvals = np.array([Y_lm_complex(La, M_L, math.acos(float(xv)), 0.0).real for xv in self.xs])
                    R_arr[:, a, idx] += c * yvals
            self.M_J_data.append((L_mat, R_arr, coups))

        self.pref_J = 2.0 * math.pi / (2.0 * J + 1.0)
        # Precompute parity-reduced right evaluation at arbitrary x0 (for singularity subtraction!)
        self.all_LM_needed = sorted({(self.chans[a][0], M_L)
                                     for _, _, coups in self.M_J_data
                                     for a, entries in enumerate(coups)
                                     for _, M_L, _ in entries})

    def _contract_at_x(self, N_mat, x_val, R_arr_at_x=None, y_cache=None):
        """Return the n_chan x n_chan matrix [2pi/(2J+1)] sum_{M_J} L @ N @ R^T at a single x."""
        out = np.zeros((self.n_chan, self.n_chan), dtype=np.complex128)
        if R_arr_at_x is not None:
            for idx_mj, (L_mat, R_arr, _) in enumerate(self.M_J_data):
                out += (L_mat @ N_mat) @ R_arr[R_arr_at_x].T
        else:
            for L_mat, _, coups in self.M_J_data:
                R_mat = np.zeros((self.n_chan, self.dim20), dtype=np.float64)
                for a, entries in enumerate(coups):
                    La = self.chans[a][0]
                    for idx, M_L, c in entries:
                        R_mat[a, idx] += c * y_cache[(La, M_L)]
                out += (L_mat @ N_mat) @ R_mat.T
        return self.pref_J * out

    def project(self, E, p_mag, k_mag, use_subtraction=True):
        """Compute exact n_chan x n_chan matrix G_inf^{Q, J^P}(p_mag, k_mag) at energy E."""
        if self.n_chan == 0:
            return np.zeros((0, 0), dtype=np.complex128)

        # Quick cutoff check (real momenta only)
        if self.include_cutoff and np.isrealobj(p_mag) and np.isrealobj(k_mag):
            wp = math.sqrt(float(p_mag) ** 2 + self.m_n ** 2)
            wk = math.sqrt(float(k_mag) ** 2 + self.m_n ** 2)
            sp = (E.real - wp) ** 2 - float(p_mag) ** 2
            sk = (E.real - wk) ** 2 - float(k_mag) ** 2
            if cutoff_H(sp, self.m_n, self.m_pi, self.eps_H) == 0.0 or cutoff_H(sk, self.m_n, self.m_pi, self.eps_H) == 0.0:
                return np.zeros((self.n_chan, self.n_chan), dtype=np.complex128)

        p_c = complex(p_mag)
        k_c = complex(k_mag)
        wp = np.sqrt(p_c * p_c + self.m_n * self.m_n)
        wk = np.sqrt(k_c * k_c + self.m_n * self.m_n)
        alpha = (E - wp - wk) ** 2 - p_c * p_c - k_c * k_c - self.m_n * self.m_n
        pk2 = 2.0 * p_c * k_c

        # Evaluate contracted numerator F(x) on Gauss-Legendre grid xs
        F_vals = np.zeros((self.n_x, self.n_chan, self.n_chan), dtype=np.complex128)
        for ix, xv in enumerate(self.xs):
            N_mat, _ = G_inf_Q_numerator_dimer(
                E, p_c, k_c, float(xv), m_n=self.m_n, m_pi=self.m_pi, eps_H=self.eps_H,
                lmax=self.lmax, include_wigner=self.include_wigner,
                fermi_sign=self.fermi_sign, include_cutoff=self.include_cutoff,
            )
            F_vals[ix] = self._contract_at_x(N_mat, float(xv), R_arr_at_x=ix)

        # Check if pole x0 = alpha / pk2 is close to [-1, 1] -> use exact singularity subtraction!
        if use_subtraction and abs(pk2) > 1e-12:
            x0_c = alpha / pk2
            # Use subtraction when real part is in [-1.5, 1.5] and pole is close to real interval
            if -1.5 <= x0_c.real <= 1.5 and abs(x0_c.imag) < 0.5:
                x0_r = float(np.clip(x0_c.real, -1.0, 1.0))
                N0, _ = G_inf_Q_numerator_dimer(
                    E, p_c, k_c, x0_r, m_n=self.m_n, m_pi=self.m_pi, eps_H=self.eps_H,
                    lmax=self.lmax, include_wigner=self.include_wigner,
                    fermi_sign=self.fermi_sign, include_cutoff=self.include_cutoff,
                )
                y_cache = {(L, M): Y_lm_complex(L, M, math.acos(x0_r), 0.0).real for L, M in self.all_LM_needed}
                F0 = self._contract_at_x(N0, x0_r, y_cache=y_cache)
                log_i = _log_int_exact(alpha, pk2)
                # Integral = F0 * log_i + int_{-1}^1 (F(x) - F0) / (alpha - pk2 * x) dx
                # Note: (F(x) - F0)/(alpha - pk2*x) cancels the real part of the pole at x = x0_r;
                # if x0_c is NOT real, subtract the linear slope at x0_r? Better: for small imag(x0_c),
                # F(x) - F0 at x = x0_r vanishes identically so the integrand is smooth even as eps -> 0!
                denom = alpha - pk2 * self.xs
                rem = np.tensordot(self.ws / denom, F_vals - F0[None, :, :], axes=([0], [0]))
                return F0 * log_i + rem

        denom = alpha - pk2 * self.xs
        return np.tensordot(self.ws / denom, F_vals, axes=([0], [0]))

    def delta_G_project(self, E_real, p_mag, k_mag):
        """Exact on-shell discontinuity Delta_G^{Q, J^P}(p, k) for unitarity check!

        (G - G^dag)/(2i) = -Delta_G, where 1/(b^2 - m^2 + i eps) -> -i pi delta(alpha - 2 p k x).
        So Delta_G^{Q, J^P}(p, k) = (pi / (2 p k)) * F(x0) * theta(1 - |x0|), x0 = alpha / (2 p k).
        """
        if self.n_chan == 0 or p_mag <= 1e-14 or k_mag <= 1e-14:
            return np.zeros((self.n_chan, self.n_chan), dtype=np.complex128)
        wp = math.sqrt(p_mag * p_mag + self.m_n ** 2)
        wk = math.sqrt(k_mag * k_mag + self.m_n ** 2)
        alpha = (E_real - wp - wk) ** 2 - p_mag * p_mag - k_mag * k_mag - self.m_n ** 2
        pk2 = 2.0 * p_mag * k_mag
        x0 = alpha / pk2
        if abs(x0) >= 1.0:
            return np.zeros((self.n_chan, self.n_chan), dtype=np.complex128)
        N0, _ = G_inf_Q_numerator_dimer(
            E_real, p_mag, k_mag, x0, m_n=self.m_n, m_pi=self.m_pi, eps_H=self.eps_H,
            lmax=self.lmax, include_wigner=self.include_wigner,
            fermi_sign=self.fermi_sign, include_cutoff=self.include_cutoff,
        )
        y_cache = {(L, M): Y_lm_complex(L, M, math.acos(x0), 0.0).real for L, M in self.all_LM_needed}
        F0 = self._contract_at_x(N0, x0, y_cache=y_cache)
        return (math.pi / pk2) * F0


# ---------------------------------------------------------------------------
# Fast vectorized G_inf^{Q, J^P} matrix builder (note exact symmetry G(p,k) = G(k,p)^T for real E!)
# ---------------------------------------------------------------------------

def build_G_matrix_grid(proj, E, k_grid):
    """Build (N_k * n_chan, N_k * n_chan) matrix of G_inf^{Q, J^P}(k_i, k_j)."""
    Nk = len(k_grid)
    nc = proj.n_chan
    G = np.zeros((Nk * nc, Nk * nc), dtype=np.complex128)
    # Note: in complex dimer basis with Condon-Shortley, G_{a'a}(p,k) = G_{a a'}(k,p) when P=0 and real/symmetric?
    # Let's check: wait — for complex k_grid or spin, G(p,k) = G(k,p)^dag for real E below cut,
    # and G(p,k) = G(k,p)^T in time-reversal symmetric basis (here test explicitly, don't assume!).
    # Wait: compute full matrix for small Nk, or exploit symmetry only after verifying it in tests!
    for i in range(Nk):
        for j in range(Nk):
            G[i * nc:(i + 1) * nc, j * nc:(j + 1) * nc] = proj.project(E, k_grid[i], k_grid[j])
    return G


# ---------------------------------------------------------------------------
# Fast specialized s-wave (l=0, s=0, j=0, J^P = 1/2^+) G_S with exact Wigner factor!
# Note: even for l=0, s=0, G^spin_{m_sp, m_sk} has a NONTRIVIAL Wigner rotation!
# ---------------------------------------------------------------------------

def G_inf_S_exact_no_wigner(E, p, k, m_n=1.0, m_pi=0.15, eps_H=0.0, fermi_sign=-1.0, include_cutoff=True):
    """Analytic s-wave (l=0, s=0) exchange kernel with Wigner rotations switched off (G^spin = (fermi_sign/2) I).

    Matches Jackura et al. 2020 [2010.09820] eq. (2.11) when fermi_sign = +2.0 (spinless bosons: +1 in front of G^scal)!
    """
    p_c = complex(p)
    k_c = complex(k)
    wp = np.sqrt(p_c * p_c + m_n * m_n)
    wk = np.sqrt(k_c * k_c + m_n * m_n)
    sig_p = (E - wp) ** 2 - p_c * p_c
    sig_k = (E - wk) ** 2 - k_c * k_c
    Hpk = cutoff_H(sig_p, m_n, m_pi, eps_H) * cutoff_H(sig_k, m_n, m_pi, eps_H) if include_cutoff else 1.0
    alpha = (E - wp - wk) ** 2 - p_c * p_c - k_c * k_c - m_n * m_n
    pk2 = 2.0 * p_c * k_c
    # 0.5 from int_{-1}^1 dx/2, 0.5 from singlet spin factor -> fermi_sign / 4
    return (0.25 * fermi_sign) * Hpk * _log_int_exact(alpha, pk2)


# ---------------------------------------------------------------------------
# Lab-to-dimer matrix I'^Q(k) and I^Q(k) [2512.24508 Sec. 3.4 & App. A]
# ---------------------------------------------------------------------------

def I_prime_Q_numerical(E, P_vec, k_vec, m_n=1.0, n_theta=24, n_phi=16):
    """Direct 2D Gauss-Legendre evaluation of I'^Q(k) [2512.24508 eq. (A.8), (A.14)] in complex basis {(0,0),(1,1),(1,0),(1,-1)}."""
    P_vec = np.asarray(P_vec, dtype=np.float64)
    k_vec = np.asarray(k_vec, dtype=np.float64)
    wk = math.sqrt(float(np.dot(k_vec, k_vec)) + m_n * m_n)
    Pk_vec = P_vec - k_vec
    Pk = float(np.linalg.norm(Pk_vec))
    sig_k = (E - wk) ** 2 - Pk * Pk
    a_star2 = 0.25 * sig_k - m_n * m_n
    a_star = np.sqrt(complex(a_star2))
    if a_star.imag < 0 or (a_star.imag == 0 and a_star.real < 0):
        a_star = -a_star
    if Pk < 1e-14:
        return np.eye(16, dtype=np.complex128)

    beta_Pk_mag = Pk / (E - wk)
    beta_Pk_z = np.array([0.0, 0.0, beta_Pk_mag], dtype=np.float64)
    wa_star = np.sqrt(a_star2 + m_n * m_n)

    # Integrate over (cos theta, phi) with P_k aligned along z-axis
    ct_pts, ct_wts = leggauss(n_theta)
    phi_pts = np.linspace(0.0, 2.0 * math.pi, n_phi, endpoint=False)
    phi_wt = 2.0 * math.pi / n_phi
    lm_list = [(0, 0), (1, 1), (1, 0), (1, -1)]
    out = np.zeros((16, 16), dtype=np.complex128)

    for ct, wt in zip(ct_pts, ct_wts):
        st = math.sqrt(max(0.0, 1.0 - ct * ct))
        for phi in phi_pts:
            ahat = np.array([st * math.cos(phi), st * math.sin(phi), ct], dtype=np.float64)
            # Four-momenta of a*, b* in pair CMF, boosted to lab (with P_k along z)
            a_cmf = np.array([wa_star, a_star * ahat[0], a_star * ahat[1], a_star * ahat[2]], dtype=np.complex128)
            b_cmf = np.array([wa_star, -a_star * ahat[0], -a_star * ahat[1], -a_star * ahat[2]], dtype=np.complex128)
            a_lab = boost_from_cmf(a_cmf, beta_Pk_z)
            b_lab = boost_from_cmf(b_cmf, beta_Pk_z)
            beta_a = a_lab[1:] / a_lab[0]
            beta_b = b_lab[1:] / b_lab[0]
            Da = wigner_rotation_D_half(beta_Pk_z, beta_a, inverse=True)
            Db = wigner_rotation_D_half(beta_Pk_z, beta_b, inverse=True)
            Dab = np.kron(Da, Db)  # 4x4 on (m_sa, m_sb)
            # Y_{lm} / (a*)^l = cY_{lm}(ahat) / sqrt(4 pi)
            y_vec = np.array([Y_lm_complex(l, m, math.acos(ct), phi) for l, m in lm_list], dtype=np.complex128)
            # Weight factor (a*)^{l' - l} for Q-form!
            # Note: int dOmega / (4pi) * 4pi = int dOmega
            w_tot = wt * phi_wt
            for ip, (lp, mp) in enumerate(lm_list):
                for iq, (l, m) in enumerate(lm_list):
                    qfac = a_star ** (lp - l) if lp != l else 1.0
                    out[4 * ip:4 * ip + 4, 4 * iq:4 * iq + 4] += w_tot * np.conj(y_vec[ip]) * y_vec[iq] * qfac * Dab
    return out


def I_prime_Q_analytic(E, P_vec, k_vec, m_n=1.0):
    """Exact analytic I'^Q(k) from [2512.24508 Table 1 & eq. (A.15)] in complex basis {(0,0),(1,1),(1,0),(1,-1)}.

    Works smoothly for BOTH above-threshold (a*^2 > 0) and subthreshold (a*^2 < 0) via analytic continuation!
    """
    P_vec = np.asarray(P_vec, dtype=np.float64)
    k_vec = np.asarray(k_vec, dtype=np.float64)
    wk = math.sqrt(float(np.dot(k_vec, k_vec)) + m_n * m_n)
    Pk_vec = P_vec - k_vec
    Pk = float(np.linalg.norm(Pk_vec))
    sig_k = (E - wk) ** 2 - Pk * Pk
    a2 = 0.25 * sig_k - m_n * m_n
    if Pk < 1e-14:
        return np.eye(16, dtype=np.complex128)

    gk = (E - wk) / math.sqrt(sig_k)
    ga = math.sqrt(sig_k) / (2.0 * m_n)
    A = 1.0 + gk * ga
    B = gk + ga
    # d_k^2 = (gk^2 - 1)(ga^2 - 1) = (Pk^2 / sig_k) * (a2 / m_n^2)
    dk_over_a = Pk / (math.sqrt(sig_k) * m_n)
    d2 = (dk_over_a ** 2) * a2

    # When |d_k / A| is small (near threshold a^2 -> 0, or P_k -> 0), use exact Taylor series
    # to avoid cancellation in sqrt(tA^2 - 1) - tA^2 asin(1/tA)!
    # Let u = 1 / tA = d_k / A, and b_r = B / A.
    u2 = d2 / (A * A)
    br = B / A
    if abs(u2) < 1e-2:
        # Power series of f(u) = sqrt(1-u^2) and g(u) = asin(u)/u in u^2:
        # Use 12 terms (accurate to < 1e-24 for |u2| < 1e-2!)
        n_terms = 16
        # asin(u)/u = sum_{n>=0} c_n u^{2n}, c_0 = 1, c_{n+1} = c_n * (2n+1)^2 / ((2n+2)(2n+3))
        cs = np.zeros(n_terms)
        cs[0] = 1.0
        for n in range(n_terms - 1):
            cs[n + 1] = cs[n] * ((2 * n + 1) ** 2) / ((2 * n + 2) * (2 * n + 3))
        # sqrt(1 - u^2) = sum_{n>=0} s_n u^{2n}, s_0 = 1, s_{n+1} = s_n * (2n - 1) / (2n + 2)
        ss = np.zeros(n_terms)
        ss[0] = 1.0
        for n in range(n_terms - 1):
            ss[n + 1] = ss[n] * (2 * n - 1) / (2 * n + 2)
        # Note: sqrt(tA^2 - 1) = (1/u) sqrt(1 - u^2), sin^{-1}(1/tA) = u * (asin(u)/u)
        # Let S_0 = [sqrt(1-u^2) - asin(u)/u] / u^2 = sum_{n>=1} (s_n - c_n) u^{2n-2}
        # I1 = [ S_0 + 2 (1 + 2 br + br^2) (asin/u) ] ... let's compute exact combinations in u^2:
        asin_u = sum(cs[n] * (u2 ** n) for n in range(n_terms))
        # num1 = sqrt(1-u^2)/u + (1/u^2 + 4 br/u^2 + 2 br^2/u^2) * u * asin_u
        #      = (1/u) [ sqrt(1-u^2) + (1 + 4 br + 2 br^2) asin_u ]
        # denom1 = 4 (1 + br) / u -> factor 1/u cancels!!
        # Wait: check sign in Table 1: I1 = [sqrt(tA^2-1) + (tA^2 + 4 tA tB + 2 tB^2) asin(1/tA)] / [4(tA+tB)]
        # With u = 1/tA, tA^2 = 1/u^2: as u->0, sqrt(1-u^2) -> 1, asin(u) -> u,
        # numerator -> (1/u)[1 + (1+4br+2br^2) * 1] wait -> (1 + 1 + 4br + 2br^2) / (4(1+br))?
        # Wait: check threshold: br = B/A = (gk + ga)/(1 + gk ga) -> 1 as ga -> 1!
        # Then (1 + 1 + 4 + 2) / (4*2) = 8/8 = 1! YES!
        sq = sum(ss[n] * (u2 ** n) for n in range(n_terms))
        I1 = (sq + (1.0 + 4.0 * br + 2.0 * br * br) * asin_u) / (4.0 * (1.0 + br))
        # I2: numerator / u^3 = [(-1 - 8br - 4br^2 + 2 u^2) sq + (1 + 8br + 4br^2) asin_u] / u^2
        # denom = 16(1+br)
        # Coefficient of u^{2n} cancels at n=0!
        K2 = 1.0 + 8.0 * br + 4.0 * br * br
        num2 = sum((K2 * (cs[n] - ss[n]) + 2.0 * ss[n - 1]) * (u2 ** (n - 1)) for n in range(1, n_terms))
        I2 = num2 / (16.0 * (1.0 + br))
        # I3 / d_k: I3 = (1/4)[sq/u + (2 - 1/u^2) u asin_u] = (1/(4u))[sq - asin_u + 2 u^2 asin_u]
        # So I3 / d_k = I3 / (A u) = [ (sq - asin_u)/u^2 + 2 asin_u ] / (4 A)!
        num3 = sum((ss[n] - cs[n] + 2.0 * cs[n - 1]) * (u2 ** (n - 1)) for n in range(1, n_terms))
        I3_over_a = (dk_over_a / (4.0 * A)) * num3
        I3_times_a = a2 * I3_over_a
        # I4 = I8 = [(3 - 2 u^2) sq + (-3 + 4 u^2) asin_u] / [16 (1+br) u^2]
        # Check n=0: 3 - 3 = 0; n=1: 3(s1-c1) - 2 s0 + 4 c0 = 3(-1/2 - 1/6) - 2 + 4 = -2 + 2 = 0!!
        num4 = sum((3.0 * (ss[n] - cs[n]) - 2.0 * ss[n - 1] + 4.0 * cs[n - 1]) * (u2 ** (n - 1)) for n in range(1, n_terms))
        I4 = num4 / (16.0 * (1.0 + br))
        I7 = num3 * u2 / (4.0 * (1.0 + br))
        I8 = I4
    else:
        # General case (use complex tA = A / sqrt(d2) — works for both a2 > 0 and a2 < 0!)
        a_star = np.sqrt(complex(a2))
        dk = dk_over_a * a_star
        tA = A / dk
        tB = B / dk
        sq = np.sqrt(tA * tA - 1.0)
        # Choose sign of sq matching tA for |tA| -> inf
        if (sq / tA).real < 0:
            sq = -sq
        asinv = np.arcsin(1.0 / tA)
        den = 4.0 * (tA + tB)
        I1 = (sq + (tA ** 2 + 4 * tA * tB + 2 * tB ** 2) * asinv) / den
        I2 = (sq * (-tA ** 2 - 8 * tA * tB - 4 * tB ** 2 + 2) + tA ** 2 * (tA ** 2 + 8 * tA * tB + 4 * tB ** 2) * asinv) / (4 * den)
        I3 = 0.25 * (sq + (2.0 - tA ** 2) * asinv)
        I3_over_a = I3 / a_star
        I3_times_a = I3 * a_star
        I4 = ((3 * tA ** 2 - 2) * sq + (-3 * tA ** 4 + 4 * tA ** 2) * asinv) / (4 * den)
        I7 = (sq + (2.0 - tA ** 2) * asinv) / den
        I8 = I4

    # Assemble 16x16 matrix I'^Q from [2512.24508 eq. (A.15)]
    sp = SIGMA_X + 1.0j * SIGMA_Y
    sm = SIGMA_X - 1.0j * SIGMA_Y
    S11 = np.kron(EYE2, EYE2)
    Spp = np.kron(sp, sp)
    Smm = np.kron(sm, sm)
    Smp_p = np.kron(sm, sp) + np.kron(sp, sm)
    S1p_p = np.kron(EYE2, sp) + np.kron(sp, EYE2)
    S1m_p = np.kron(EYE2, sm) + np.kron(sm, EYE2)
    S1p_m = np.kron(EYE2, sp) - np.kron(sp, EYE2)
    S1m_m = np.kron(EYE2, sm) - np.kron(sm, EYE2)

    rt38 = math.sqrt(3.0 / 8.0)
    r3s8 = 3.0 / math.sqrt(8.0)
    out = np.zeros((16, 16), dtype=np.complex128)
    blocks = [
        [I1 * S11 + 0.25 * I7 * Smp_p,         -rt38 * I3_over_a * S1p_m,  0.0 * S11,                         -rt38 * I3_over_a * S1m_m],
        [rt38 * I3_times_a * S1m_m,            1.5 * (I1 - I2) * S11 + 0.375 * (I7 - I8) * Smp_p, r3s8 * I4 * S1m_p, 0.375 * (I7 - I8) * Smm],
        [0.0 * S11,                            -r3s8 * I4 * S1p_p,         3.0 * I2 * S11 + 0.75 * I8 * Smp_p, -r3s8 * I4 * S1m_p],
        [rt38 * I3_times_a * S1p_m,            0.375 * (I7 - I8) * Spp,    r3s8 * I4 * S1p_p,                 1.5 * (I1 - I2) * S11 + 0.375 * (I7 - I8) * Smp_p],
    ]
    for r in range(4):
        for c in range(4):
            out[4 * r:4 * r + 4, 4 * c:4 * c + 4] = blocks[r][c]
    return out


def I_Q_complex_32(E, P_vec, k_vec, m_n=1.0):
    """Full 32x32 matrix I^Q(k) in the complex basis basis_32_labels() [2512.24508 eq. (3.19)]."""
    P_vec = np.asarray(P_vec, dtype=np.float64)
    k_vec = np.asarray(k_vec, dtype=np.float64)
    Pk_vec = P_vec - k_vec
    if np.linalg.norm(Pk_vec) < 1e-14:
        return np.eye(32, dtype=np.complex128)

    alpha, beta, gamma = rotation_align_to_z(Pk_vec)
    D1_k = rotation_D_j_euler(1, alpha, beta, gamma)  # rows/cols: m = 1, 0, -1
    Dhalf_k = rotation_D_j_euler(0.5, alpha, beta, gamma)
    D4_k = np.eye(4, dtype=np.complex128)
    D4_k[1:, 1:] = D1_k
    Dbar = np.kron(D4_k, np.kron(Dhalf_k, Dhalf_k))  # 16x16 on (lm, m_sa, m_sb)
    Ip = I_prime_Q_analytic(E, P_vec, k_vec, m_n=m_n)
    I16 = Dbar.conj().T @ Ip @ Dbar  # 16x16 on (lm, m_sa, m_sb)

    # Expand to 32x32 inserting identity on m_sk between lm and (m_sa, m_sb):
    # basis_32 order is (lm, m_sk, m_sa, m_sb)
    I32 = np.zeros((32, 32), dtype=np.complex128)
    for lm_p in range(4):
        for lm in range(4):
            blk = I16[4 * lm_p:4 * lm_p + 4, 4 * lm:4 * lm + 4]
            for ms_k in range(2):
                rp = lm_p * 8 + ms_k * 4
                cp = lm * 8 + ms_k * 4
                I32[rp:rp + 4, cp:cp + 4] = blk
    return I32


# ---------------------------------------------------------------------------
# Short-range K_{df,3} terms K_A, K_B, K'_A [2512.24508 Sec. 3.4.2 & Apps. B-C]
# ---------------------------------------------------------------------------

def K_lab_direct_eval(p_vecs, k_vecs, kind="B"):
    """Evaluate exact 8x8 lab-frame matrix K_{m_p m_a' m_b'; m_k m_a m_b} for given 3-momenta.

    p_vecs = (p, a', b'), k_vecs = (k, a, b).
    Matches [2512.24508 eq. (3.27)-(3.30) and App. B, C]:
        K_B = A_bar[(p . k) (chi_p^dag chi_k)(chi_a'^dag chi_a)(chi_b'^dag chi_b)]
        K'_A = A_bar[(chi_p^dag i sigma.(p x k) chi_k)(chi_a'^dag chi_a)(chi_b'^dag chi_b)]
        K_A = K'_A + K_B
    Wait: check the factor of 2 in App. B!
      App. B writes (1/2) K_B = sum_{6 perms} sgn * (p1'.p1 + p2'.p2 + p3'.p3) * delta_spin.
      There are 36 pairs of (final perm, initial perm), grouped into 6 relative perms * 6 cyclic/same pairs.
      In each relative perm (say identity), 3 choices of which leg carries the dot product * 2 swaps of the other 2!
      Wait: sum_{p_perm in S3, k_perm in S3} sgn(p_perm) sgn(k_perm) (p_{p1}.k_{k1}) delta_spin
        = 2 * [ (p.k + a'.a + b'.b) delta - (p.k + a'.b + b'.a) delta_ab + ... ]!
      So the factor 1/2 in App. B matches the FULL 36-term sum A_bar[...]!
    """
    from itertools import permutations
    perms = [
        ((0, 1, 2), +1.0),
        ((0, 2, 1), -1.0),
        ((1, 2, 0), +1.0),
        ((1, 0, 2), -1.0),
        ((2, 0, 1), +1.0),
        ((2, 1, 0), -1.0),
    ]
    out = np.zeros((8, 8), dtype=np.complex128)
    for pf, sf in perms:
        for pi, si in perms:
            # First particle carries the momentum bilinear (p_{pf[0]}, k_{pi[0]})
            vp = p_vecs[pf[0]]
            vk = k_vecs[pi[0]]
            if kind == "B":
                M0 = float(np.dot(vp, vk)) * EYE2
            elif kind == "Ap":
                c = np.cross(vp, vk)
                M0 = 1.0j * (c[0] * SIGMA_X + c[1] * SIGMA_Y + c[2] * SIGMA_Z)
            elif kind == "A":
                c = np.cross(vp, vk)
                M0 = float(np.dot(vp, vk)) * EYE2 + 1.0j * (c[0] * SIGMA_X + c[1] * SIGMA_Y + c[2] * SIGMA_Z)
            else:
                raise ValueError(f"Unknown Kdf kind={kind}")
            # Map M0 onto particle indices (pf[0], pi[0]) and EYE2 onto (pf[1], pi[1]), (pf[2], pi[2])
            sgn = sf * si
            for mf0 in range(2):
                for mi0 in range(2):
                    val = M0[mf0, mi0]
                    if val == 0.0:
                        continue
                    for m1 in range(2):
                        for m2 in range(2):
                            idx_f = [0, 0, 0]
                            idx_i = [0, 0, 0]
                            idx_f[pf[0]], idx_i[pi[0]] = mf0, mi0
                            idx_f[pf[1]], idx_i[pi[1]] = m1, m1
                            idx_f[pf[2]], idx_i[pi[2]] = m2, m2
                            rf = idx_f[0] * 4 + idx_f[1] * 2 + idx_f[2]
                            ci = idx_i[0] * 4 + idx_i[1] * 2 + idx_i[2]
                            out[rf, ci] += sgn * val
    return out


def _build_kdf_spin_tensors():
    """Precompute exact constant 8x8 spin tensors for K_B and K'_A (100x speedup over 36-perm loop)."""
    perms = [
        ((0, 1, 2), +1.0), ((0, 2, 1), -1.0), ((1, 2, 0), +1.0),
        ((1, 0, 2), -1.0), ((2, 0, 1), +1.0), ((2, 1, 0), -1.0),
    ]
    sigmas = [SIGMA_X, SIGMA_Y, SIGMA_Z]
    SB = np.zeros((3, 3, 8, 8), dtype=np.complex128)
    SAp = np.zeros((3, 3, 3, 8, 8), dtype=np.complex128)
    for pf, sf in perms:
        for pi, si in perms:
            r0, c0 = pf[0], pi[0]
            sgn = sf * si
            for mf0 in range(2):
                for mi0 in range(2):
                    for m1 in range(2):
                        for m2 in range(2):
                            idx_f = [0, 0, 0]
                            idx_i = [0, 0, 0]
                            idx_f[pf[0]], idx_i[pi[0]] = mf0, mi0
                            idx_f[pf[1]], idx_i[pi[1]] = m1, m1
                            idx_f[pf[2]], idx_i[pi[2]] = m2, m2
                            rf = idx_f[0] * 4 + idx_f[1] * 2 + idx_f[2]
                            ci = idx_i[0] * 4 + idx_i[1] * 2 + idx_i[2]
                            if mf0 == mi0:
                                SB[r0, c0, rf, ci] += sgn
                            for mu in range(3):
                                v = sigmas[mu][mf0, mi0]
                                if v != 0.0:
                                    SAp[r0, c0, mu, rf, ci] += sgn * 1.0j * v
    return SB, SAp


_KDF_SB, _KDF_SAP = _build_kdf_spin_tensors()


def K_Q_lab_32_complex(E, P_vec, p_vec, k_vec, kind="B", m_n=1.0):
    """Exact 32x32 matrix [K^{Q, lab}]_{p lm m_sp m_sa' m_sb'; k lm m_sk m_sa m_sb} in COMPLEX basis!

    Uses exact algebraic projection (analogous to [2512.24508 Apps. B & C] — because K_A and K_B are
    at most linear in a'* and a*, 2-point Gauss-Legendre in cos(theta) and 3-point in phi is 100% EXACT
    to machine precision, OR we use the exact analytical linear projection directly!).
    Let's use the exact analytical linear projection:
        P_{00} [f] = c_0
        P_{1m} [v . a^*] = (1/sqrt(3)) a^* [V_c @ v]_m   (divided by a^* in Q-form!)
    Check sign/conjugation carefully using [2512.24508 eq. (2.25)]:
        P_{lm}^{a^*} f = (1/sqrt(4 pi)) int dOmega_{a^*} Y^*_{lm}(a^*) f
        Note: for f = v . a^*, [Y_{1m}(a^*)] = sqrt(3/(4pi)) (a^*_i / a^*) U_{m, i}
        where:
          cY_{1, +1}(a) = -sqrt(3/2) (a_x + i a_y)
          cY_{1,  0}(a) =  sqrt(3)    a_z
          cY_{1, -1}(a) =  sqrt(3/2) (a_x - i a_y)
        So (1/(4 pi)) int dOmega cY^*_{1m}(a_hat) (v . a_hat) = (1/3) sum_j v_j [cY^*_{1m}]_{coeff, j}!
        Check with cY_{1,0} = sqrt(3) z: (1/4pi) int dOmega sqrt(3) z^2 v_z = (sqrt(3)/3) v_z = (1/sqrt(3)) v_z!
        Check with cY_{1,+1} = -sqrt(3/2)(x+iy): (1/4pi) int dOmega (-sqrt(3/2))(x-iy)(v_x x + v_y y) = -(1/sqrt(6))(v_x - i v_y)!
        Check with cY_{1,-1} = +sqrt(3/2)(x-iy): +(1/sqrt(6))(v_x + i v_y)!
    And for the INITIAL state (ket): we project onto cY_{1m}(a_hat) (no star)!
        Check: f(a'^*, a^*) = C + V' . a^* + a'^* . V + a'^* . T . a^*
        = sum_{l'm', lm} cY_{l'm'}(a'_hat^*) [K^Q]_{l'm', lm} (a'^*)^l' (a^*)^l cY^*_{lm}(a_hat^*)!
        Check l'=l=1: if f = a'^* . a^* = (1/3) sum_m cY_{1m}(a'^*) cY^*_{1m}(a^*) (by addition theorem!),
        then [K^Q]_{1m', 1m} = (1/3) delta_{m'm}!
        Check! Our vector W_left[m, j] = (1/sqrt(4pi)) int dOmega Y^*_{1m} hat_j satisfies:
        sum_m cY_{1m}(a') W_left[m, j] = a'_j, wait: W_left[m, j] = coeff of a'_j in (1/3) cY^*_{1m}(a')!
        Let's verify: (1/3) sum_m cY_{1m}(a') cY^*_{1m}(a) = (1/3) [ (3/2)(a'_x+ia'_y)(a_x-ia_y) + 3 a'_z a_z + (3/2)(a'_x-ia'_y)(a_x+ia_y) ] = a' . a! YES!
    """
    P_vec = np.asarray(P_vec, dtype=np.float64)
    k_vec = np.asarray(k_vec, dtype=np.float64)
    p_vec = np.asarray(p_vec, dtype=np.float64)
    wp = math.sqrt(float(np.dot(p_vec, p_vec)) + m_n * m_n)
    wk = math.sqrt(float(np.dot(k_vec, k_vec)) + m_n * m_n)
    Pp = P_vec - p_vec
    Pk = P_vec - k_vec
    sig_p = (E - wp) ** 2 - float(np.dot(Pp, Pp))
    sig_k = (E - wk) ** 2 - float(np.dot(Pk, Pk))
    # Support subthreshold too!
    wa_p = 0.5 * math.sqrt(sig_p)
    wa_k = 0.5 * math.sqrt(sig_k)
    beta_p = Pp / (E - wp)
    beta_k = Pk / (E - wk)
    gp = (E - wp) / math.sqrt(sig_p)
    gk = (E - wk) / math.sqrt(sig_k)

    def _boost_mat(beta, gamma):
        b2 = float(np.dot(beta, beta))
        coef = gamma * gamma / (gamma + 1.0)
        return np.eye(3) + coef * np.outer(beta, beta)

    Bp = _boost_mat(beta_p, gp)
    Bk = _boost_mat(beta_k, gk)
    # a' = a'_0 + Bp @ a'^*,  b' = a'_0 - Bp @ a'^*
    ap_0 = wa_p * gp * beta_p
    ak_0 = wa_k * gk * beta_k

    # Evaluate K_lab on the 4-term bilinear basis: {1, e_0, e_1, e_2} in a'^* and {1, e_0, e_1, e_2} in a^*!
    # Because K_lab is affine-linear in a'^* and affine-linear in a^*, finite differences give EXACT coefficients:
    #   K(a'^*, a^*) = K00 + sum_j K0j a^*_j + sum_i Ki0 a'^*_i + sum_{i,j} Kij a'^*_i a^*_j
    def eval_ab(uv_p, uv_k):
        ap = ap_0 + Bp @ uv_p
        bp = ap_0 - Bp @ uv_p
        ak = ak_0 + Bk @ uv_k
        bk = ak_0 - Bk @ uv_k
        p_arr = np.stack((p_vec, ap, bp), axis=0)
        k_arr = np.stack((k_vec, ak, bk), axis=0)
        if kind == "B":
            return np.einsum("rc,rcij->ij", p_arr @ k_arr.T, _KDF_SB)
        if kind == "Ap":
            cross = np.cross(p_arr[:, None, :], k_arr[None, :, :])
            return np.einsum("rcm,rcmij->ij", cross, _KDF_SAP)
        if kind == "A":
            cross = np.cross(p_arr[:, None, :], k_arr[None, :, :])
            return np.einsum("rc,rcij->ij", p_arr @ k_arr.T, _KDF_SB) + np.einsum("rcm,rcmij->ij", cross, _KDF_SAP)
        raise ValueError(f"Unknown Kdf kind={kind}")

    z3 = np.zeros(3)
    eye3 = np.eye(3)
    K00 = eval_ab(z3, z3)
    Ki0 = [eval_ab(eye3[i], z3) - K00 for i in range(3)]
    K0j = [eval_ab(z3, eye3[j]) - K00 for j in range(3)]
    Kij = [[eval_ab(eye3[i], eye3[j]) - K00 - Ki0[i] - K0j[j] for j in range(3)] for i in range(3)]

    # Project onto cY_{lm} (l <= 1) using exact W_L (for final, Y*_{1m'}) and W_R (for initial, Y_{1m}):
    #   (1/sqrt(4pi)) int dOmega Y^*_{1m}(hat) (v . hat) = sum_j W_L[m_idx, j] v_j
    # For complex cY_{1,+1} = -sqrt(3/2)(x+iy), cY_{1,0} = sqrt(3) z, cY_{1,-1} = sqrt(3/2)(x-iy):
    # W_L = coeff of x,y,z in (1/3) cY^*_{1m}
    inv_rt6 = 1.0 / math.sqrt(6.0)
    inv_rt3 = 1.0 / math.sqrt(3.0)
    W_L = np.array([
        [-inv_rt6, +1.0j * inv_rt6, 0.0],
        [0.0, 0.0, inv_rt3],
        [+inv_rt6, +1.0j * inv_rt6, 0.0],
    ], dtype=np.complex128)
    W_R = W_L.conj()  # coeff of x,y,z in (1/3) cY_{1m}

    # Assemble 32x32 matrix in order (lm, m_sp, m_sa', m_sb') with lm in {(0,0),(1,1),(1,0),(1,-1)}
    out = np.zeros((32, 32), dtype=np.complex128)
    out[0:8, 0:8] = K00
    for mp in range(3):
        blk = sum(W_L[mp, i] * Ki0[i] for i in range(3))
        out[8 * (mp + 1):8 * (mp + 2), 0:8] = blk
    for m in range(3):
        blk = sum(K0j[j] * W_R[m, j] for j in range(3))
        out[0:8, 8 * (m + 1):8 * (m + 2)] = blk
    for mp in range(3):
        for m in range(3):
            blk = sum(W_L[mp, i] * Kij[i][j] * W_R[m, j] for i in range(3) for j in range(3))
            out[8 * (mp + 1):8 * (mp + 2), 8 * (m + 1):8 * (m + 2)] = blk
    return out


def K_Q_dimer_20(E, P_vec, p_vec, k_vec, kind="B", m_n=1.0, include_wigner=True, lmax=1):
    """Dimer-axis Q-form K_{df,3}^Q(p, k) in the complex 20-d (or 2-d) {l=s, m, mu_s, m_sk} basis!

    Implements [2512.24508 eq. (3.15) & (3.24)]:
        K^Q = C^{20<-32} I^Q(p)^dag K^{Q, lab}(p, k) I^Q(k) (C^{20<-32})^dag
    """
    Klab = K_Q_lab_32_complex(E, P_vec, p_vec, k_vec, kind=kind, m_n=m_n)
    if include_wigner:
        Ip = I_Q_complex_32(E, P_vec, p_vec, m_n=m_n)
        Ik = I_Q_complex_32(E, P_vec, k_vec, m_n=m_n)
        K32 = Ip.conj().T @ Klab @ Ik
    else:
        K32 = Klab
    C = build_C20_from_32(lmax=lmax)
    return C @ K32 @ C.conj().T


@lru_cache(maxsize=64)
def _k_proj_tables(J, P, lmax, n_x):
    """Cached angular coupling tables for project_K_Q_to_JP."""
    chans = build_JP_channels(J, P, lmax=lmax)
    nc = len(chans)
    j2 = int(round(2 * J))
    m_js = [J - idx for idx in range(j2 + 1)]
    xs, ws = leggauss(n_x)
    dim20 = len(basis_20_labels(lmax=lmax))
    M_J_data = []
    for M_J in m_js:
        coups = build_channel_couplings(J, M_J, chans, lmax=lmax)
        L_mat = np.zeros((nc, dim20), dtype=np.float64)
        for ap, entries in enumerate(coups):
            Lp = chans[ap][0]
            norm_Lp = math.sqrt((2 * Lp + 1) / (4.0 * math.pi))
            for idx, M_L, c in entries:
                if M_L == 0:
                    L_mat[ap, idx] += norm_Lp * c
        R_arr = np.zeros((n_x, nc, dim20), dtype=np.float64)
        for a, entries in enumerate(coups):
            La = chans[a][0]
            for idx, M_L, c in entries:
                yvals = np.array([Y_lm_complex(La, M_L, math.acos(float(xv)), 0.0).real for xv in xs])
                R_arr[:, a, idx] += c * yvals
        M_J_data.append((L_mat, R_arr))
    return nc, xs, ws, M_J_data


def project_K_Q_to_JP(E_star, p_mag, k_mag, J, P, kind="B", m_n=1.0, lmax=1,
                      include_wigner=True, n_x=8):
    """Exact 1D partial-wave projection of K_{df,3}^{Q} onto J^P channels!

    Since K_A, K_B are at most linear in p and k (and I^Q(k) gives smooth relativistic Wigner
    corrections in k/M_N), n_x = 8..16 Gauss-Legendre resolves it to ~1e-14!
    """
    nc, xs, ws, M_J_data = _k_proj_tables(float(J), int(P), int(lmax), int(n_x))
    if nc == 0:
        return np.zeros((0, 0), dtype=np.complex128)
    P_vec = np.zeros(3, dtype=np.float64)
    p_vec = np.array([0.0, 0.0, float(p_mag)], dtype=np.float64)

    out = np.zeros((nc, nc), dtype=np.complex128)
    for ix, (xv, wv) in enumerate(zip(xs, ws)):
        sx = math.sqrt(max(0.0, 1.0 - float(xv) ** 2))
        k_vec = np.array([float(k_mag) * sx, 0.0, float(k_mag) * float(xv)], dtype=np.float64)
        Kmat = K_Q_dimer_20(E_star, P_vec, p_vec, k_vec, kind=kind, m_n=m_n,
                            include_wigner=include_wigner, lmax=lmax)
        blk = np.zeros((nc, nc), dtype=np.complex128)
        for L_mat, R_arr in M_J_data:
            blk += (L_mat @ Kmat) @ R_arr[ix].T
        out += wv * blk
    return (2.0 * math.pi / (2.0 * J + 1.0)) * out


# ---------------------------------------------------------------------------
# Reconstruct unsymmetrized 6-momentum X^{(u,u)}(p',a',b' | k,a,b) from partial waves
# and apply exact 9-term cyclic antisymmetrization A[X^{(u,u)}] [2303.10219 App. B]
# ---------------------------------------------------------------------------

def eval_Xuu_from_JP(E_star, pw_dict, p_vec, a_p_vec, k_vec, a_vec,
                     m_n=1.0, lmax=1, include_wigner=True):
    """Evaluate 8x8 lab-frame matrix X^{(u,u)}(p, a', b' | k, a, b) from J^P partial-wave amplitudes.

    pw_dict maps (J, P) -> n_chan x n_chan matrix of X^{Q, (u,u), J^P}(|p|, |k|) (already interpolated
    at spectator magnitudes |p| and |k|!).
    Implements [2303.10219 eq. (B.5)]:
        X^{(u,u)}_{m'_s, m_s} = 4 pi Y^*_{l'm'}(a'_hat^*) D^{(p,a')}_{m'_s, m'^*_s}
            * (q_p^*)^{l'} X^{Q, (u,u)}_{p l' m' m'^*_s; k l m m^*_s} (q_k^*)^{l}
            * D^{(k,a)dag}_{m^*_s, m_s} Y_{lm}(a_hat^*)
    WAIT: check factor of 4 pi!
    Our partial-wave expansion is:
        X_{20}(p_vec, k_vec) = 4 pi sum_{J, P, M_J} sum_{a', a} Y_{L' M'_L}(p_hat) C_{a'}^{J M_J}
                                X^{Q, J^P}_{a', a}(|p|, |k|) C_{a}^{J M_J *} Y^*_{L M_L}(k_hat)
    And going from X_{20} to lab-frame 8x8 with a'_hat^*, a_hat^* multiplies by
        4 pi (a'^*)^{l'} Y^*_{l'm'}(a'_hat^*) (a^*)^l Y_{lm}(a_hat^*) = cY^*_{l'm'}(a'^*) cY_{lm}(a^*)
    (NO extra 4 pi beyond cY = sqrt(4pi) Y! Check l=l'=0, J=0: Y_{00}(p) Y^*_{00}(k) * 4pi = 1,
     and cY^*_{00}(a') cY_{00}(a) = 1! Check against K_B at P=0, l=l'=0:
     K_B^{Q, (u,u)}(p, k) has (1/9) factor? No, if X_Q = 1 constant, then X_{J=0} = int dOmega_p/4pi dOmega_k/4pi * 1 = 1,
     and reconstructing with 4pi Y_{00}(p) (1) Y^*_{00}(k) * cY^*_{00}(a') cY_{00}(a) = 1! EXACT!
     Check l=l'=1: in K_Q_lab_32_complex, addition theorem gives a'^* . a^* = (1/3) sum_m cY_{1m}(a'^*) cY^*_{1m}(a^*)
     so [K^Q]_{l'm', lm} = (1/3) delta_{m'm}; reconstructing with cY_{1m'}(a'^*) [K^Q] cY^*_{1m}(a^*) gives a'^* . a^*!
     WAIT — notice the conjugation convention of Y vs Y*!
     In K_Q_lab_32_complex:
         f(a'^*, a^*) = sum cY_{l'm'}(a'^*) K^Q_{l'm', lm} cY^*_{lm}(a^*)!
     In G_inf_Q_dimer:
         G(p, k) has cY_{l'm'}(k_p^*) cY^*_{lm}(p_k^*), i.e., final state is cY_{l'm'}(a'^*) and initial state is cY^*_{lm}(a^*)!
     EXACTLY CONSISTENT between G, K_df,3, and reconstruction!)
    """
    p_vec = np.asarray(p_vec, dtype=np.float64)
    a_p_vec = np.asarray(a_p_vec, dtype=np.float64)
    k_vec = np.asarray(k_vec, dtype=np.float64)
    a_vec = np.asarray(a_vec, dtype=np.float64)
    b_p_vec = -(p_vec + a_p_vec)
    b_vec = -(k_vec + a_vec)

    pmag = float(np.linalg.norm(p_vec))
    kmag = float(np.linalg.norm(k_vec))
    wp = math.sqrt(pmag * pmag + m_n * m_n)
    wk = math.sqrt(kmag * kmag + m_n * m_n)
    wa_p = math.sqrt(float(np.dot(a_p_vec, a_p_vec)) + m_n * m_n)
    wb_p = math.sqrt(float(np.dot(b_p_vec, b_p_vec)) + m_n * m_n)
    wa_k = math.sqrt(float(np.dot(a_vec, a_vec)) + m_n * m_n)
    wb_k = math.sqrt(float(np.dot(b_vec, b_vec)) + m_n * m_n)

    # Boost a', a to pair CMFs
    beta_Pp = -p_vec / (E_star - wp)
    beta_Pk = -k_vec / (E_star - wk)
    ap_star = boost_to_cmf(np.concatenate([[wa_p], a_p_vec]), beta_Pp)[1:].real
    ak_star = boost_to_cmf(np.concatenate([[wa_k], a_vec]), beta_Pk)[1:].real

    theta_p = math.acos(np.clip(p_vec[2] / pmag, -1.0, 1.0)) if pmag > 1e-14 else 0.0
    phi_p = math.atan2(p_vec[1], p_vec[0]) if pmag > 1e-14 else 0.0
    theta_k = math.acos(np.clip(k_vec[2] / kmag, -1.0, 1.0)) if kmag > 1e-14 else 0.0
    phi_k = math.atan2(k_vec[1], k_vec[0]) if kmag > 1e-14 else 0.0

    # Reconstruct 20x20 (or 2x2) dimer-axis matrix X20(p_vec, k_vec)
    b20 = basis_20_labels(lmax=lmax)
    dim20 = len(b20)
    X20 = np.zeros((dim20, dim20), dtype=np.complex128)
    for (J, P), Xjp in pw_dict.items():
        if Xjp.size == 0:
            continue
        chans = build_JP_channels(J, P, lmax=lmax)
        nc = len(chans)
        j2 = int(round(2 * J))
        for M_J in [J - idx for idx in range(j2 + 1)]:
            coups = build_channel_couplings(J, M_J, chans, lmax=lmax)
            U_p = np.zeros((nc, dim20), dtype=np.complex128)
            U_k = np.zeros((nc, dim20), dtype=np.complex128)
            for a, entries in enumerate(coups):
                La = chans[a][0]
                for idx, M_L, c in entries:
                    U_p[a, idx] += c * Y_lm_complex(La, M_L, theta_p, phi_p)
                    U_k[a, idx] += c * Y_lm_complex(La, M_L, theta_k, phi_k)
            X20 += U_p.T @ Xjp @ U_k.conj()
    X20 *= 4.0 * math.pi

    # Convert to 32-d basis and contract with cY_{l'm'}(ap_star) and cY^*_{lm}(ak_star)
    C = build_C20_from_32(lmax=lmax)
    X32 = C.conj().T @ X20 @ C  # (32, 32)
    # Contract lm indices into 8x8 dimer-axis spin matrix
    lm_list = [(0, 0), (1, 1), (1, 0), (1, -1)]
    yl = np.array([calY_lm_complex(l, m, ap_star) for l, m in lm_list], dtype=np.complex128)
    yr = np.array([calY_conj_lm_complex(l, m, ak_star) for l, m in lm_list], dtype=np.complex128)
    X8_dimer = np.zeros((8, 8), dtype=np.complex128)
    for ip in range(4):
        for iq in range(4):
            X8_dimer += yl[ip] * X32[8 * ip:8 * ip + 8, 8 * iq:8 * iq + 8] * yr[iq]

    if not include_wigner:
        return X8_dimer

    # Rotate dimer-axis spins to lab frame: D^{(p, a')} X8_dimer D^{(k, a)dag} [2303.10219 eq. (B.5)]
    Da_p = wigner_rotation_D_half(beta_Pp, a_p_vec / wa_p, inverse=True)
    Db_p = wigner_rotation_D_half(beta_Pp, b_p_vec / wb_p, inverse=True)
    D_pa = np.kron(EYE2, np.kron(Da_p, Db_p))
    Da_k = wigner_rotation_D_half(beta_Pk, a_vec / wa_k, inverse=True)
    Db_k = wigner_rotation_D_half(beta_Pk, b_vec / wb_k, inverse=True)
    D_ka = np.kron(EYE2, np.kron(Da_k, Db_k))
    return D_pa @ X8_dimer @ D_ka.conj().T


def _permute_spin_8x8(M, perm_f, perm_i):
    """Reorder particle indices of 8x8 matrix: new[p0, p1, p2] = M[orig] where orig[k] = new[perm[k]].

    Specifically, if cyclic set lists (p1, p2, p3) = (p[c0], p[c1], p[c2]), then passing
    row index of M in order (c0, c1, c2) maps back to canonical particle order (0, 1, 2).
    """
    out = np.zeros((8, 8), dtype=np.complex128)
    for mf0 in range(2):
        for mf1 in range(2):
            for mf2 in range(2):
                mf = (mf0, mf1, mf2)
                rf_new = mf0 * 4 + mf1 * 2 + mf2
                rf_old = mf[perm_f[0]] * 4 + mf[perm_f[1]] * 2 + mf[perm_f[2]]
                for mi0 in range(2):
                    for mi1 in range(2):
                        for mi2 in range(2):
                            mi = (mi0, mi1, mi2)
                            ci_new = mi0 * 4 + mi1 * 2 + mi2
                            ci_old = mi[perm_i[0]] * 4 + mi[perm_i[1]] * 2 + mi[perm_i[2]]
                            out[rf_new, ci_new] = M[rf_old, ci_old]
    return out


def antisymmetrize_3n(eval_uu_fn, p_vecs, k_vecs):
    """Exact 9-term cyclic antisymmetrization A[X^{(u,u)}] [2303.10219 eq. (B.6)-(B.7)].

    p_vecs = (p, a', b'), k_vecs = (k, a, b), all on-shell with sum(p_vecs) = sum(k_vecs) = 0.
    eval_uu_fn(p_spec, a_p, k_spec, a_k) returns 8x8 lab-frame matrix X^{(u,u)}.
    Returns 8x8 fully antisymmetric amplitude in canonical particle spin order (m0, m1, m2).
    """
    cyc = [(0, 1, 2), (1, 2, 0), (2, 0, 1)]
    out = np.zeros((8, 8), dtype=np.complex128)
    for pf in cyc:
        for pi in cyc:
            M = eval_uu_fn(p_vecs[pf[0]], p_vecs[pf[1]], k_vecs[pi[0]], k_vecs[pi[1]])
            out += _permute_spin_8x8(M, pf, pi)
    return out

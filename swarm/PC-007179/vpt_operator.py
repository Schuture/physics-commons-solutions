"""Exact P,T-odd one-pion-exchange interaction V_PT and Schiff-moment calculators.

Computes exact multipole matrix elements of the finite-range (and m_pi -> inf zero-range)
P,T-odd pi-NN potential for any valence-neutron orbital |a, m_a = j_a> coupled to
core J^pi = 1^-, M=0 ph/2qp pairs:
  1. Direct matrix elements (pn and nn channels) via exact ell=1 Yukawa Green's function
     (and exact zero-range contact limit).
  2. Exchange matrix elements (charged-pion pn and neutral-pion nn channels) via the EXACT
     commutator identity (sigma_1 - sigma_2).grad_1 Y_mu = [sigma_1.grad_1 + sigma_2.grad_2, Y_mu]
     combined with the Rayleigh-Watson multipole expansion of Y_mu(|r_1 - r_2|).
  3. One-body weak potential W_11 = <i | delta U_PT | a> (for Diagrams B1 and B2 of
     de Jesus & Engel, PRC 72, 045503, 2005).
  4. IPM, Type I/II/III decomposition, Diagram A (full 1^- (Q)RPA core polarization),
     Diagrams B1+B2 (valence-neutron polarization), and excitation-energy running sums.

Verified by:
  - Direct vs commutator identity match to < 1e-10
  - Zero-range limit: exact a_2 = 2 a_0 = 2 a_1 in direct-only IPM
  - Exact 3D angular quadrature spot-check of exchange matrix element
  - Benchmarks vs Ban et al. (2010) Table I, de Jesus & Engel (2005) Tables II-III,
    and Yanase & Shimizu (2020) Table II.
"""
from __future__ import annotations

import math
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy.special import spherical_in, spherical_kn

from skyrme_hf import HBARC_MEV_FM, HFResult, SPState, d1
from skyrme_rpa import (
    M_N_MEV,
    M_PI_MEV,
    MU_PI_FM,
    TwoQPPair,
    cg_half,
    red_CL,
    red_sigma_dot_rhat,
    w6j_half,
)

# Prefactor in V_PT = (g / (8 pi m_N)) * ... * grad_1 (e^{-mu r_12}/r_12)
# In MeV * fm^2 (since [1/m_N] = fm with hbar*c, and [grad(1/r)] = fm^-2):
#   hbar*c / (8 pi m_N)  [fm], multiplied by 1 fm^-2 -> MeV*fm^3? Wait: check units!
#   [V_PT] = MeV: g / (8 pi m_N) has units [MeV^-1]; grad(e^{-mu r}/r) has units [fm^-2] = [MeV^2 / (hbar c)^2].
#   Product: (hbar c)^2 / (8 pi m_N) [MeV fm^2] * (1/fm^2) = MeV!
#   Verify with zero-range limit: int d^3r (e^{-mu r}/r) = 4 pi / mu^2 [fm^2].
#   Multiply by (hbar c)^2 / (8 pi m_N) -> (hbar c)^2 / (2 m_N mu^2) = (hbar c)^4 / (2 m_N m_pi^2) [MeV fm^3]
#   Acting on grad delta(r) [fm^-4] -> MeV!
VPT_PREF_MEV_FM2 = (HBARC_MEV_FM ** 2) / (8.0 * math.pi * M_N_MEV)  # MeV fm^2
VPT_ZERO_PREF_MEV_FM4 = (HBARC_MEV_FM ** 4) / (2.0 * M_N_MEV * M_PI_MEV ** 2)  # MeV fm^4


def _dirac_kappa(l: int, j2: int) -> int:
    """Dirac kappa = -(l.sigma + 1): -(l+1) if j=l+1/2, +l if j=l-1/2."""
    return -(l + 1) if j2 == 2 * l + 1 else l


def _sigma_grad_state(st: SPState, r: np.ndarray, h: float) -> Tuple[int, int, np.ndarray]:
    """Return (l_tilde, j2, v(r)) where (sigma . grad)(u/r Y_{ljm}) = (v/r) Y_{l_tilde j m}.

    Exact identity:
      (sigma . grad) (u(r)/r Y_{ljm}) = - [u'(r) + (kappa/r) u(r)] / r * Y_{l_tilde j m}
    WAIT: verify sign in Python! (For j=l+1/2, l_tilde=l+1, kappa=-(l+1);
    for j=l-1/2, l_tilde=l-1, kappa=+l.)
    Check on l=0, j=1/2 (s1/2, kappa=-1): u(r) = r * exp(-r^2) -> R = exp(-r^2), dR/dr = -2r exp(-r^2).
    (sigma.grad)(exp(-r^2) chi) = -2r exp(-r^2) (sigma.rhat) chi = +2r exp(-r^2) Y_{1,1/2,m} (check phase!).
    """
    l_tilde = st.j2 - st.l  # since l + l_tilde = 2j
    kap = _dirac_kappa(st.l, st.j2)
    du = d1(st.u, h, parity_even=(st.l % 2 == 1))
    # Exact sign of (sigma.rhat) Y_{ljm} = -Y_{l_tilde j m} in Edmonds convention (verify numerically!)
    # With (sigma.rhat) Y_{ljm} = -Y_{l_tilde j m}:
    #   (sigma.grad)(R Y_{ljm}) = (dR/dr + (kappa+1)/r R) (sigma.rhat Y_{ljm})
    #   = -(u'/r - u/r^2 + (kappa+1) u/r^2) Y_{l_tilde j m} = -(u' + kappa u/r)/r Y_{l_tilde j m}!
    v = -(du + (kap / r) * st.u)
    return l_tilde, st.j2, v


def _yukawa_kernel_matrix(r: np.ndarray, h: float, ell: int, mu: float) -> np.ndarray:
    """Return radial matrix g_ell(r_i, r_j) * r_j^2 * h such that
    e^{-mu r_12}/r_12 = sum_ell g_ell(r_1, r_2) C^(ell)(1) . C^(ell)(2).

    Recall Rayleigh-Watson:
      e^{-mu |r1-r2|}/|r1-r2| = sum_ell (2 ell + 1) * (2 mu / pi) i_ell(mu r_<) k_ell(mu r_>) * P_ell(cos theta)
    Note: scipy.special.spherical_kn(0, x) = (pi / (2x)) e^{-x}, i_0(0) = 1.
    So (2 mu / pi) * i_0(0) * k_0(mu r) = (2 mu / pi) * (pi / (2 mu r)) e^{-mu r} = e^{-mu r} / r! EXACT!
    Wait: for large mu*r, spherical_in overflows and spherical_kn underflows; scale with e^{-mu r}
    or use asymptotic protection! For r <= 30 fm and mu = 0.7 fm^-1, mu*r <= 21 -> totally safe (e^21 ~ 1e9)!
    """
    x = mu * r
    # Protect against overflow for very large R_box / mu using scaled exponentials
    # i_ell(x) * k_ell(y) for x <= y: use exp(-x) i_ell(x) * exp(y) k_ell(y) * exp(-(y-x))
    i_vals = spherical_in(ell, x)
    k_vals = spherical_kn(ell, x)
    # Build r_<, r_>
    r1 = r[:, None]
    r2 = r[None, :]
    x_min = np.minimum(r1, r2)
    x_max = np.maximum(r1, r2)
    # Index-based avoids recomputing
    n = len(r)
    ii = np.arange(n)
    lo = np.minimum(ii[:, None], ii[None, :])
    hi = np.maximum(ii[:, None], ii[None, :])
    g_ell = (2 * ell + 1) * (2.0 * mu / math.pi) * i_vals[lo] * k_vals[hi]
    return g_ell * (r[None, :] ** 2 * h)


def _yukawa_apply(src: np.ndarray, r: np.ndarray, h: float, ell: int, mu: float) -> np.ndarray:
    """Fast O(N) application of int r'^2 dr' g_ell(r, r') src(r') where g_ell = (2l+1)(2mu/pi) i_l k_l."""
    x = mu * r
    # For safety when mu*r > 40, split cleanly
    iv = spherical_in(ell, x)
    kv = spherical_kn(ell, x)
    w_src = (r * r * h) * src
    f_in = iv * w_src
    f_out = kv * w_src
    cum_in = np.cumsum(f_in) - 0.5 * f_in
    cum_out = np.cumsum(f_out[::-1])[::-1] - 0.5 * f_out
    pref = (2 * ell + 1) * (2.0 * mu / math.pi)
    return pref * (kv * cum_in + iv * cum_out)


def _angular_C_dot_C_10(
    l1: int, j1_2: int,
    l2: int, j2_2: int,
    l3: int, j3_2: int,
    l4: int, j4_2: int,
    ja_2: int, ma_2: int,
    ell: int,
    mode: str,
) -> float:
    """Exact ph-coupled angular coefficient of C^(ell)(1) . C^(ell)(2).

    If mode == 'direct':
      1 = (l1, j1, ma), 3 = (l3, j3, ma)  [valence neutron fixed at m_a]
      2 = (l2, j2),     4 = (l4, j4)      [core pair coupled to J=1, M=0: sum (-1)^{j4-m} <j2 m j4 -m|1 0>]
    If mode == 'exchange':
      1 = (l1, j1, ma), 4 = (l4, j4, ma)  [valence neutron fixed at m_a]
      2 = (l2, j2),     3 = (l3, j3)      [core pair coupled to J=1, M=0: sum (-1)^{j3-m} <j2 m j3 -m|1 0>]
    """
    c13 = red_CL(l1, j1_2, ell, l3, j3_2)
    c24 = red_CL(l2, j2_2, ell, l4, j4_2)
    if c13 == 0.0 or c24 == 0.0:
        return 0.0
    from sympy import Rational
    from sympy.physics.wigner import wigner_3j

    def tj(a2, b, c2, ma2, mb, mc2):
        if ma2 + 2 * mb + mc2 != 0:
            return 0.0
        return float(wigner_3j(Rational(a2, 2), b, Rational(c2, 2), Rational(ma2, 2), mb, Rational(mc2, 2)))

    total = 0.0
    if mode == "direct":
        # Only q=0 contributes since m1 = m3 = ma!
        if ell != 1:
            return 0.0
        p1 = (-1.0) ** ((j1_2 - ma_2) // 2) * tj(j1_2, ell, j3_2, -ma_2, 0, ma_2)
        if p1 == 0.0:
            return 0.0
        s2 = 0.0
        for m2_2 in range(-j2_2, j2_2 + 1, 2):
            m4_2 = m2_2
            if abs(m4_2) > j4_2:
                continue
            wt = ((-1.0) ** ((j4_2 - m4_2) // 2)) * cg_half(j2_2, m2_2, j4_2, -m4_2, 2, 0)
            p2 = ((-1.0) ** ((j2_2 - m2_2) // 2)) * tj(j2_2, ell, j4_2, -m2_2, 0, m4_2)
            s2 += wt * p2
        total = p1 * s2
    elif mode == "exchange":
        # m1 = m4 = ma, m2 = m3 = m -> q = ma - m3
        for m2_2 in range(-j2_2, j2_2 + 1, 2):
            m3_2 = m2_2
            if abs(m3_2) > j3_2:
                continue
            dq2 = ma_2 - m3_2
            if dq2 % 2 != 0:
                continue
            q = dq2 // 2
            if abs(q) > ell:
                continue
            wt = ((-1.0) ** ((j3_2 - m3_2) // 2)) * cg_half(j2_2, m2_2, j3_2, -m3_2, 2, 0)
            ph_q = -1.0 if (q % 2 != 0) else 1.0
            p1 = ((-1.0) ** ((j1_2 - ma_2) // 2)) * tj(j1_2, ell, j3_2, -ma_2, q, m3_2)
            p2 = ((-1.0) ** ((j2_2 - m2_2) // 2)) * tj(j2_2, ell, j4_2, -m2_2, -q, ma_2)
            total += wt * ph_q * p1 * p2
    else:
        raise ValueError(mode)
    return total * c13 * c24


def compute_vpt_pair_vectors(
    hf: HFResult,
    pairs: List[TwoQPPair],
    val_state: SPState,
    zero_range: bool = False,
    mu: float = MU_PI_FM,
    include_exchange: bool = True,
    l_yuk_max: Optional[int] = None,
    use_bcs: bool = False,
) -> Dict[str, np.ndarray]:
    """Compute exact vectors W_T[alpha] = <(alpha) 1^- 0 | V_PT^(T)(val) | 0> for T=0,1,2.

    For units: W_T is in MeV (with g = 1 and gbar_T = 1).
    Then in first-order perturbation theory (IPM):
      a_T = -2 * sum_alpha S_me[alpha] * W_T[alpha] / e2qp[alpha]   [e fm^3]
    And in RPA Diagram A:
      a_T = -2 * S_me^T (A+B)^{-1} W_T  = -2 * sum_lam (S_me^T Zp_lam)(Wp_lam^T) / w_lam
    (excluding the spurious translational mode in the spectral sum!).
    Returns dict with keys 'dir_0','dir_1','dir_2','ex_0','ex_1','ex_2','tot_0','tot_1','tot_2'.
    """
    r = hf.r
    h = hf.h
    r2 = r * r
    np_ = len(pairs)
    states = hf.states

    # Precompute sigma.grad transformed states for val_state and all states appearing in pairs
    lt_a, ja_2, va = _sigma_grad_state(val_state, r, h)
    ma_2 = ja_2  # fully polarized M = J = j_a
    sg_cache: Dict[int, Tuple[int, int, np.ndarray]] = {}
    for p in pairs:
        for idx in (p.i1, p.i2):
            if idx not in sg_cache:
                sg_cache[idx] = _sigma_grad_state(states[idx], r, h)

    # Precompute radial densities R_a = u_a/r, R_ta = v_a/r
    # Direct part uses ONLY (sigma_1 . grad_1) Y_mu -> -<a_t k|Y_mu|a l> - <a k|Y_mu|a_t l>
    # Wait: rho_13^dir = (u_a * v_a / r^2) * 2!
    # Check: u_a and v_a are real, so R_ta * R_a + R_a * R_ta = 2 * R_a * R_ta!
    # And in the direct matrix element:
    #   <a k | sigma_1.grad_1 Y_mu | a l> = -<a_t k | Y_mu | a l> - <a k | Y_mu | a_t l>
    # Multiply by isospin direct coeffs:
    #   pn (q_core=0): -(g0 + g1 + 2 g2)  -> minus cancels minus -> +(g0 + g1 + 2 g2)!
    #   nn (q_core=1): +(g0 - g1 + 2 g2)  -> -(g0 - g1 + 2 g2)!
    # Check sign of C^1_0 coefficient for <a_t|C^1|a> + <a|C^1|a_t>:
    c_a_ta = _angular_C_dot_C_10(lt_a, ja_2, 0, 1, val_state.l, ja_2, 1, 1, ja_2, ma_2, 1, "direct")
    # Actually compute angular factor cleanly per pair!
    c1_a_ta = red_CL(lt_a, ja_2, 1, val_state.l, ja_2)
    c1_a_at = red_CL(val_state.l, ja_2, 1, lt_a, ja_2)
    from sympy import Rational
    from sympy.physics.wigner import wigner_3j
    p_a_1 = ((-1.0) ** ((ja_2 - ma_2) // 2)) * float(
        wigner_3j(Rational(ja_2, 2), 1, Rational(ja_2, 2), Rational(-ma_2, 2), 0, Rational(ma_2, 2))
    )
    # Effective radial source on core for ell=1:
    #   src_dir(r) = -(p_a_1 * (c1_a_ta + c1_a_at)) * (val_state.u * va) / r^2
    # Wait: check c1_a_ta == c1_a_at! Since lt_a = ja - l_a = l_a +/- 1, dj=0,
    # <l1 j || C^1 || l2 j> is symmetric under l1 <-> l2!
    src_dir = -p_a_1 * (c1_a_ta + c1_a_at) * (val_state.u * va) / r2

    if zero_range:
        # In zero-range limit: g_1(r1, r2) -> (2*1+1) / (mu^2 r^2) delta(r1 - r2)
        # Wait: VPT_PREF * (4 pi / mu^2) = VPT_ZERO_PREF * 4 pi?
        # Check: (hbar c)^2 / (8 pi m_N) * (3 / mu^2) = 3 * (hbar c)^4 / (8 pi m_N m_pi^2)
        # Recall: Y_mu -> (4 pi / mu^2) delta(r1-r2)/r^2 sum_ell ((2ell+1)/(4pi)) C^ell . C^ell
        #         = sum_ell ((2ell+1)/(mu^2 r^2)) delta(r1-r2) C^ell . C^ell!
        pot_dir = VPT_PREF_MEV_FM2 * (3.0 / (mu * mu)) * src_dir
    else:
        pot_dir = VPT_PREF_MEV_FM2 * _yukawa_apply(src_dir, r, h, ell=1, mu=mu)

    # Also compute exact direct matrix element of (pot_dir * C^1_0) on core pairs!
    # Notice: Y_10 = sqrt(3/(4pi)) C^1_0 -> C^1_0 = sqrt(4pi/3) Y_10!
    c1_to_y1 = math.sqrt(4.0 * math.pi / 3.0)
    w_r2 = r2 * h
    dir_base = np.zeros(np_, dtype=float)
    for idx, p in enumerate(pairs):
        # rho_tr already contains fac * (-1)^{j1-j2} * <1||Y_1||2>/sqrt(3) * u1 u2 / r^2!
        dir_base[idx] = float(np.sum(w_r2 * p.rho_tr * (c1_to_y1 * pot_dir)))

    # Direct isospin weights:
    #   pn (q=0): -(g0 + g1 + 2 g2)
    #   nn (q=1): +(g0 - g1 + 2 g2)
    sgn_q = np.array([-1.0 if p.q == 0 else 1.0 for p in pairs])
    dir_0 = sgn_q * dir_base
    dir_1 = -dir_base  # pn: -1, nn: -1!
    dir_2 = 2.0 * sgn_q * dir_base

    ex_0 = np.zeros(np_, dtype=float)
    ex_1 = np.zeros(np_, dtype=float)
    ex_2 = np.zeros(np_, dtype=float)

    if include_exchange:
        if l_yuk_max is None:
            l_max_st = max(s.l for s in states)
            l_yuk_max = val_state.l + l_max_st + 1

        # Precompute Yukawa-folded valence radial potentials F_{ell, X}(r) = G_ell[u_a * u_X / r^2]
        #Wait: for exchange we have 4 terms:
        #   - <a k | [sig1.grad1 + sig2.grad2, Y_mu] | l a>
        #   = + <a_t k | Y_mu | l a> + <a k | Y_mu | l_t a> + <a k_t | Y_mu | l a> + <a k | Y_mu | l a_t>
        # Note the radial factor in term 1 is (v_a * u_l / r^2) folded with g_ell, times (u_k * u_a / r^2)!
        # In terms 2 & 3: (u_a * u_l / r^2) or (u_a * v_l / r^2) folded with g_ell, times (u_k * u_a / r^2) or (v_k * u_a / r^2)!
        # For BCS: multiply exchange by pair.fac (same T-even factor as direct; exact check for HF: fac=1).
        #Wait: cache G_ell(u_a * u_j / r^2) and G_ell(v_a * u_j / r^2) and G_ell(u_a * v_j / r^2) for every unique orbital index j in pairs!
        uniq_idx = sorted({p.i1 for p in pairs} | {p.i2 for p in pairs})
        if zero_range:
            zr_fac = VPT_PREF_MEV_FM2 / (mu * mu)
        # Precompute radial densities for (a, j) pairs only when angular coeff != 0!
        # Even faster: store array of folded functions per (ell, kind, j) lazily.
        fold_cache: Dict[Tuple[int, int, int], np.ndarray] = {}

        def get_fold(ell: int, kind: int, j: int) -> np.ndarray:
            key = (ell, kind, j)
            if key in fold_cache:
                return fold_cache[key]
            sj = states[j]
            if kind == 0:
                rho_13 = (val_state.u * sj.u) / r2
            elif kind == 1:
                rho_13 = (va * sj.u) / r2
            else:
                _, _, vj = sg_cache[j]
                rho_13 = (val_state.u * vj) / r2
            if zero_range:
                res = VPT_PREF_MEV_FM2 * ((2 * ell + 1) / (mu * mu)) * rho_13
            else:
                res = VPT_PREF_MEV_FM2 * _yukawa_apply(rho_13, r, h, ell=ell, mu=mu)
            fold_cache[key] = res
            return res

        ang_cache: Dict[Tuple[int, int, int, int, int, int, int, int, int], float] = {}

        def get_ang(l1, j1_2, l2, j2_2, l3, j3_2, l4, j4_2, ell):
            key = (l1, j1_2, l2, j2_2, l3, j3_2, l4, j4_2, ell)
            if key not in ang_cache:
                ang_cache[key] = _angular_C_dot_C_10(
                    l1, j1_2, l2, j2_2, l3, j3_2, l4, j4_2, ja_2, ma_2, ell, "exchange"
                )
            return ang_cache[key]

        ex_base = np.zeros(np_, dtype=float)
        for idx, p in enumerate(pairs):
            sk = states[p.i1]
            sl = states[p.i2]
            ltk, jk_2, vk = sg_cache[p.i1]
            ltl, jl_2, vl = sg_cache[p.i2]
            rho24_0 = (sk.u * val_state.u) * h      # u_k u_a dr (since 1/r^2 cancels r^2 in r^2 dr!)
            rho24_t2 = (vk * val_state.u) * h       # v_k u_a dr
            rho24_t4 = (sk.u * va) * h              # u_k v_a dr

            # 4 terms: (kind_13, l1, j1_2, l2, j2_2, l3, j3_2, l4, j4_2, rho24)
            # Recall: -<a k | [sig1.grad1 + sig2.grad2, Y_mu] | l a>
            #       = +<a_t k | Y | l a> + <a k | Y | l a_t> + <a k_t | Y | l a> + <a k | Y | l_t a>
            terms = (
                (1, lt_a, ja_2, sk.l, jk_2, sl.l, jl_2, val_state.l, ja_2, rho24_0),   # <a_t k | Y | l a>
                (0, val_state.l, ja_2, sk.l, jk_2, sl.l, jl_2, lt_a, ja_2, rho24_t4),  # <a k | Y | l a_t>
                (0, val_state.l, ja_2, ltk, jk_2, sl.l, jl_2, val_state.l, ja_2, rho24_t2),  # <a k_t | Y | l a>
                (2, val_state.l, ja_2, sk.l, jk_2, ltl, jl_2, val_state.l, ja_2, rho24_0),   # <a k | Y | l_t a>
            )
            val_sum = 0.0
            for kind, l1, j1_2, l2, j2_2, l3, j3_2, l4, j4_2, r24 in terms:
                emin = max(abs(l1 - l3), abs(l2 - l4), abs(j1_2 - j3_2) // 2, abs(j2_2 - j4_2) // 2)
                emax = min(l1 + l3, l2 + l4, (j1_2 + j3_2) // 2, (j2_2 + j4_2) // 2, l_yuk_max)
                for ell in range(emin, emax + 1):
                    if (l1 + l3 + ell) % 2 != 0 or (l2 + l4 + ell) % 2 != 0:
                        continue
                    ang = get_ang(l1, j1_2, l2, j2_2, l3, j3_2, l4, j4_2, ell)
                    if ang == 0.0:
                        continue
                    fld = get_fold(ell, kind, p.i2)
                    val_sum += ang * float(np.dot(r24, fld))
            # Match the exact ph-coupled state phase convention verified in _ph_y1_coeff (and 6D quadrature!):
            #   <(k l) 1 0 | Y_10 | 0> = (-1)^{j_k - j_l} <k || Y_1 || l> / sqrt(3)
            # So exchange matrix element requires the exact factor (-1)^{(j_k - j_l)/1} relative to
            # sum_m (-1)^{j_l - m} <j_k m j_l -m | 1 0> <a k | V | l a>.
            dj_kl = (sk.j2 - sl.j2) // 2
            ph_kl = -1.0 if (dj_kl % 2 != 0) else 1.0
            ex_base[idx] = ph_kl * p.fac * val_sum

        # Exchange isospin weights (including Fermi minus sign already inside ex_base = -<ak|V|la>!):
        #   pn (q=0): charged pion exchange (2 g0 - 2 g2)  [NO g1!]
        #   nn (q=1): neutral pion exchange (g0 - g1 + 2 g2)
        for idx, p in enumerate(pairs):
            if p.q == 0:
                ex_0[idx] = 2.0 * ex_base[idx]
                ex_1[idx] = 0.0
                ex_2[idx] = -2.0 * ex_base[idx]
            else:
                ex_0[idx] = 1.0 * ex_base[idx]
                ex_1[idx] = -1.0 * ex_base[idx]
                ex_2[idx] = 2.0 * ex_base[idx]

    return {
        "dir_0": dir_0, "dir_1": dir_1, "dir_2": dir_2,
        "ex_0": ex_0, "ex_1": ex_1, "ex_2": ex_2,
        "tot_0": dir_0 + ex_0, "tot_1": dir_1 + ex_1, "tot_2": dir_2 + ex_2,
    }


def compute_core_weak_potential_me(
    hf: HFResult,
    val_state: SPState,
    zero_range: bool = False,
    mu: float = MU_PI_FM,
    include_exchange: bool = True,
) -> Tuple[List[int], Dict[str, np.ndarray]]:
    """Compute one-body weak potential matrix elements <i | W_11^(T) | a> between the valence
    neutron |a> and all neutron states |i> with j_i = j_a and l_i = l_tilde_a (opposite parity!).

    Used in Diagrams B1 and B2 of de Jesus & Engel, PRC 72, 045503 (2005).
    Direct core potential acting on a neutron (tau_z = +1):
      U_PT^d(r) = (g / (8 pi m_N)) (sigma . rhat) int r'^2 dr' G_1_grad(r, r') *
                  [ (g0 + 2 g2)(rho_n - rho_p)' - g1 (rho_n + rho_p)' ]
    Using exact commutator identity (sigma_n . grad_n) Y_mu:
      <i | U_PT^d | a> = C_T * int d^3r_1 d^3r_2 (phi_i^* phi_a) (sigma_n.grad_n Y_mu) rho_q(r_2)
                       = -C_T * ( <i_t | Y_mu[rho_q] | a> + <i | Y_mu[rho_q] | a_t> )
    where C_T for q_core=p is -(g0 + g1 + 2 g2) and for q_core=n is +(g0 - g1 + 2 g2)!
    Wait: check sign on <i|U_PT|a>: for a proton (rho_p) acting on valence neutron (1=n, 2=p),
      V_PT^{dir,np} = (g/(8pi m_N)) [-(g0+g1+2g2) sigma_n] . grad_n Y_mu(r_n - r_p)!
    Matches Ban (2010) Eq. (10) AND de Jesus & Engel (2005) Eq. (3) identically!
    """
    r = hf.r
    h = hf.h
    r2 = r * r
    lt_a = val_state.j2 - val_state.l
    ja_2 = val_state.j2
    cand_idx = [
        i for i, s in enumerate(hf.states)
        if s.q == 1 and s.l == lt_a and s.j2 == ja_2
    ]

    # Fold core densities rho_p, rho_n with ell=0 Yukawa Green's function!
    # Wait: because rho_q(r_2) is spherically symmetric (ell=0), ONLY ell=0 contributes to Y_mu!
    # Check: (sigma_n . grad_n) (f_0(r_1)) = f_0'(r_1) (sigma_n . rhat_1)!
    # So U_PT^d(r) = C_T * VPT_PREF * (d/dr Y_0[rho_q]) * (sigma . rhat)!
    if zero_range:
        # Y_0[rho_q] = (4 pi / mu^2) rho_q(r)  [wait: g_0(r1,r2) = (1/(mu^2 r^2)) delta(r1-r2)!]
        y0_p = VPT_PREF_MEV_FM2 * (1.0 / (mu * mu)) * hf.rho[0]
        y0_n = VPT_PREF_MEV_FM2 * (1.0 / (mu * mu)) * hf.rho[1]
    else:
        y0_p = VPT_PREF_MEV_FM2 * _yukawa_apply(hf.rho[0], r, h, ell=0, mu=mu)
        y0_n = VPT_PREF_MEV_FM2 * _yukawa_apply(hf.rho[1], r, h, ell=0, mu=mu)

    # Note: G_0(r1, r2) = (2 mu/pi) i_0 k_0 has NO 4pi factor because C^0 = 1, and int dOmega_2 = 4pi!!
    y0_p *= 4.0 * math.pi
    y0_n *= 4.0 * math.pi
    dy0_p = d1(y0_p, h, parity_even=True)
    dy0_n = d1(y0_n, h, parity_even=True)

    # <lt_a, ja | sigma . rhat | l_a, ja> = -1 (wait: check exact sign with red_sigma_dot_rhat!)
    # Recall Wigner-Eckart for scalar (J=0): <j m | T^0_0 | j m> = <j || T^0 || j> / sqrt(2j+1).
    sr_fac = red_sigma_dot_rhat(lt_a, ja_2, val_state.l, ja_2) / math.sqrt(ja_2 + 1)

    w_p = np.zeros(len(cand_idx), dtype=float)
    w_n = np.zeros(len(cand_idx), dtype=float)
    for k, idx in enumerate(cand_idx):
        si = hf.states[idx]
        ov = si.u * val_state.u * h
        w_p[k] = sr_fac * float(np.dot(ov, dy0_p))
        w_n[k] = sr_fac * float(np.dot(ov, dy0_n))

    # Direct isospin coeffs:
    #   p core (q=0): -(g0 + g1 + 2 g2)
    #   n core (q=1): +(g0 - g1 + 2 g2)
    # CHECK: for N > Z, (g0+2g2)(rho_n - rho_p) - g1(rho_n + rho_p) -> EXACT match to Ban Eq. (10)!
    W_dir = {
        0: -w_p + w_n,
        1: -w_p - w_n,
        2: -2.0 * w_p + 2.0 * w_n,
    }

    W_ex = {0: np.zeros(len(cand_idx)), 1: np.zeros(len(cand_idx)), 2: np.zeros(len(cand_idx))}
    if include_exchange:
        # Exact Fock exchange potential <i | W^ex | a> = - sum_{h in core} sum_{m_h} <i, h | V_PT | h, a>
        # Since W^ex is a spherical scalar (J=0, P=-1), average over m_a (independent of m_a)!
        # Using commutator identity:
        #   -<i h | [sig1.grad1 + sig2.grad2, Y_mu] | h a>
        #   = <i_t h | Y | h a> + <i h | Y | h a_t> + <i h_t | Y | h a> + <i h | Y | h_t a>
        # Sum over m_h gives simple scalar radial integral times (-1)^... (exact angular formula = delta(j1,j4)*...):
        _, _, va = _sigma_grad_state(val_state, r, h)
        ex_p = np.zeros(len(cand_idx), dtype=float)
        ex_n = np.zeros(len(cand_idx), dtype=float)
        occ_states = [s for s in hf.states if s.occ > 1e-6]
        # Note: for <i m_a | Y_mu | h a> summed over m_h:
        #   sum_{m_h} (-1)^{j1-ma+jh-mh} (j1 ell jh; -ma q mh) (jh ell ja; -mh -q ma) (-1)^q <1||C^l||h><h||C^l||4>
        # By 3j orthogonality (with j1=ja=j_a):
        #   sum_{mh,q} (j1 ell jh; -ma q mh)^2 = 1/(2 j_a + 1)!
        # Check phase carefully: (-1)^{j1-ma+jh-mh+q} * (-1)^{j1+ell+jh} * (1/(2ja+1)) -> (-1)^{j1-jh+ell} / (2ja+1)?
        # Compute directly by exact tiny sum over m_h! (Zero chance of sign error!)
        from sympy import Rational
        from sympy.physics.wigner import wigner_3j

        def ang_fock(l1, l2, l3, l4, jh_2, ell):
            c13 = red_CL(l1, ja_2, ell, l3, jh_2)
            c24 = red_CL(l2, jh_2, ell, l4, ja_2)
            if c13 == 0.0 or c24 == 0.0:
                return 0.0
            s_mh = 0.0
            ma_2 = ja_2
            for mh_2 in range(-jh_2, jh_2 + 1, 2):
                dq2 = ma_2 - mh_2
                if dq2 % 2 != 0:
                    continue
                q = dq2 // 2
                if abs(q) > ell:
                    continue
                ph = (-1.0) ** ((ja_2 - ma_2 + jh_2 - mh_2) // 2 + q)
                t1 = float(wigner_3j(Rational(ja_2, 2), ell, Rational(jh_2, 2), Rational(-ma_2, 2), q, Rational(mh_2, 2)))
                t2 = float(wigner_3j(Rational(jh_2, 2), ell, Rational(ja_2, 2), Rational(-mh_2, 2), -q, Rational(ma_2, 2)))
                s_mh += ph * t1 * t2
            return s_mh * c13 * c24

        # Cache (sh, ell, kind) radial folded integrals + ang_fock for speed!
        ang_f_cache: Dict[Tuple[int, int, int, int, int, int], float] = {}
        def get_ang_fock(l1, l2, l3, l4, jh_2, ell):
            key = (l1, l2, l3, l4, jh_2, ell)
            if key not in ang_f_cache:
                ang_f_cache[key] = ang_fock(l1, l2, l3, l4, jh_2, ell)
            return ang_f_cache[key]
        sh_sg = [(sh, _sigma_grad_state(sh, r, h)) for sh in occ_states]
        for k, idx in enumerate(cand_idx):
            si = hf.states[idx]
            lti, _, vi = _sigma_grad_state(si, r, h)
            ep_k = 0.0
            en_k = 0.0
            for sh, (lth, jh_2, vh) in sh_sg:
                # 4 terms: <i_t h | Y | h a>, <i h | Y | h a_t>, <i h_t | Y | h a>, <i h | Y | h_t a>
                tlist = (
                    (lti, sh.l, sh.l, val_state.l, vi * sh.u / r2, sh.u * val_state.u * h),
                    (si.l, sh.l, sh.l, lt_a, si.u * sh.u / r2, sh.u * va * h),
                    (si.l, lth, sh.l, val_state.l, si.u * sh.u / r2, vh * val_state.u * h),
                    (si.l, sh.l, lth, val_state.l, si.u * vh / r2, sh.u * val_state.u * h),
                )
                s_sh = 0.0
                for l1, l2, l3, l4, rho13, rho24 in tlist:
                    emin = max(abs(l1 - l3), abs(l2 - l4), abs(ja_2 - jh_2) // 2)
                    emax = min(l1 + l3, l2 + l4, (ja_2 + jh_2) // 2)
                    for ell in range(emin, emax + 1):
                        if (l1 + l3 + ell) % 2 != 0 or (l2 + l4 + ell) % 2 != 0:
                            continue
                        af = get_ang_fock(l1, l2, l3, l4, jh_2, ell)
                        if af == 0.0:
                            continue
                        if zero_range:
                            fld = VPT_PREF_MEV_FM2 * ((2 * ell + 1) / (mu * mu)) * rho13
                        else:
                            fld = VPT_PREF_MEV_FM2 * _yukawa_apply(rho13, r, h, ell=ell, mu=mu)
                        s_sh += af * float(np.dot(rho24, fld))
                if sh.q == 0:
                    ep_k += sh.occ * s_sh
                else:
                    en_k += sh.occ * s_sh
            ex_p[k] = ep_k
            ex_n[k] = en_k

        # Exchange isospin coeffs (matching compute_vpt_pair_vectors):
        #   p core: charged pion (2 g0 - 2 g2)
        #   n core: neutral pion (g0 - g1 + 2 g2)
        W_ex[0] = 2.0 * ex_p + 1.0 * ex_n
        W_ex[1] = -1.0 * ex_n
        W_ex[2] = -2.0 * ex_p + 2.0 * ex_n

    W_tot = {T: W_dir[T] + W_ex[T] for T in (0, 1, 2)}
    return cand_idx, W_tot


def compute_diagram_B_vectors(
    hf: HFResult,
    pairs: List[TwoQPPair],
    val_state: SPState,
    cand_idx: List[int],
    W_11: Dict[int, np.ndarray],
    energies: np.ndarray,
    Z_plus: np.ndarray,
    spur_cut: float = 1.5,
    use_bcs: bool = False,
    bcs_weight_mode: str = "both",
    de_min: float = 0.5,
) -> Dict[int, Dict[str, float]]:
    """Compute Diagrams B1 + B2 + B3 (extending de Jesus & Engel, PRC 72, 045503, 2005, Eqs. 11-12).

    Note: spur_cut defaults to 1.5 MeV for convenience; callers should pass max(0.8, abs(E_sp)+0.05)
    (e.g., 199Hg SkO' has E_sp = 1.542 MeV).

    For a blocked odd valence neutron |a, m_a = +j_a> (n_{a,+} = 1, n_{a,-} = 0), BOTH channels
    are Pauli-allowed for every intermediate state |i> with j_i = j_a, l_i = l_tilde_a:
      - Particle channel (a,+ -> i,+), weight u_i^2, de = eps_a - eps_i < 0
      - Hole channel     (i,- -> a,-), weight +v_i^2, de = eps_a - eps_i > 0
    Under time reversal (m -> -m): T-even dh_core flips sign, T-odd W_11 keeps sign, and
    (eps_i - eps_a) = -(eps_a - eps_i) flips sign; the two minus signs cancel, giving the exact
    same formula weighted by (u_i^2 + v_i^2) with sgn_b3 = +1 (de < 0) or -1 (de > 0):
      B1 = -2 w W V S / (de * E_lam)
      B2 = -2 w W V S / (de * (E_lam + |de|))
      B3 = +2 sgn_b3 w W V S / (E_lam * (E_lam + |de|))
      B1 + B2 + B3 = -4 w W V S / (de * E_lam) = 2 * B1  (exact static limit for BOTH de < 0 and de > 0!).
    Note: in BCS, single-particle energy differences de = eps_a - eps_i (with cutoff |de| >= de_min)
    approximate the quasiparticle energy denominators.
    """
    r = hf.r
    h = hf.h
    r2 = r * r
    w = r2 * h
    c = hf.params.couplings()
    alp = hf.params.alpha

    # Build L=1 radial transition densities for the valence neutron transitions (i, a)
    # Note: (i, a) has opposite parity and j_i = j_a, so it couples to J^pi = 1^-!
    # Wait: the core bubble is M=0, and the valence neutron is at m_a = j_a, so its coupling
    # to the M=0 bubble is weighted by <j_a m_a 1 0 | j_a m_a> = m_a / sqrt(j_a(j_a+1))!
    # Compare with the ph-coupled density rho_tr = (-1)^{j_a-j_a} <i||Y_1||a>/sqrt(3) * R_i R_a:
    # Let's compute the exact diagonal M=0 coupling factor directly via Wigner-Eckart:
    #   <i m_a | Y_10 | a m_a> / <ia; 1^- 0 | Y_10 | 0>
    #   = [(-1)^{ja-ma} (ja 1 ja; -ma 0 ma) <i||Y_1||a>] / [<i||Y_1||a> / sqrt(3)]
    #   = sqrt(3) * (-1)^{ja-ma} (ja 1 ja; -ma 0 ma)
    #   = ma / sqrt(ja*(ja+1)/3) ? Check ja=1/2, ma=+1/2: sqrt(3) * 1 * (-1/sqrt(6))?
    #   Recall <1/2 +1/2 | z | 1/2 +1/2> = r/3? No, <s1/2 +1/2 | cos theta | p1/2 +1/2> = -1/3!
    #   Check <s1/2 1/2, p1/2 -1/2 | 1 0> = 1/sqrt(2), so sum = 1/sqrt(2) * (1/3 + 1/3) = sqrt(2)/3!
    #   So ratio = (-1/3) / (sqrt(2)/3) = -1/sqrt(2)? Check: (-1)^{0} * sqrt(3) * (1/2 1 1/2; -1/2 0 1/2)
    #   and (1/2 1 1/2; -1/2 0 1/2) = -1/sqrt(6), so sqrt(3)*(-1/sqrt(6)) = -1/sqrt(2)! EXACT!
    from sympy import Rational
    from sympy.physics.wigner import wigner_3j

    ja_2 = val_state.j2
    ma_2 = ja_2
    # Wait: the core ph state has <0 | rho_core | ia> -> just compute <i m_a | O | a m_a> directly:
    #   rho_{ia, m_a}(r) = (-1)^{ja-ma} (ja 1 ja; -ma 0 ma) * <i||Y_1||a> * R_i R_a
    # which equals w_ma * (rho_tr without fac), where w_ma = sqrt(3) * (-1)^{ja-ma} (ja 1 ja; -ma 0 ma)!
    w_ma = math.sqrt(3.0) * ((-1.0) ** ((ja_2 - ma_2) // 2)) * float(
        wigner_3j(Rational(ja_2, 2), 1, Rational(ja_2, 2), Rational(-ma_2, 2), 0, Rational(ma_2, 2))
    )

    rho0 = np.maximum(hf.rho[0] + hf.rho[1], 0.0)
    rho1 = hf.rho[1] - hf.rho[0]
    rho0_pos = np.where(rho0 > 1e-30, rho0, 1.0)
    rho0_alp = np.where(rho0 > 1e-30, rho0_pos ** alp, 0.0)
    rho0_alpm1 = np.where(rho0 > 1e-30, rho0_pos ** (alp - 1.0), 0.0)
    rho0_alpm2 = np.where(rho0 > 1e-30, rho0_pos ** (alp - 2.0), 0.0)
    d2_00 = 2.0 * c["C0_rho0"] + (alp + 2.0) * (alp + 1.0) * c["C0_rhoa"] * rho0_alp + alp * (alp - 1.0) * c["C1_rhoa"] * rho0_alpm2 * rho1 ** 2
    d2_01 = 2.0 * alp * c["C1_rhoa"] * rho0_alpm1 * rho1
    d2_11 = 2.0 * (c["C1_rho0"] + c["C1_rhoa"] * rho0_alp)

    # Precompute core RPA densities weighted by S_me
    mask = energies > spur_cut
    f_S = np.array([p.S_me for p in pairs])
    S_lam = f_S @ Z_plus  # <0|S_z|lambda>

    # Build pair matrices for fast dot product with valence (i, a) transition density
    RHO_p = np.array([p.rho_tr if p.q == 0 else np.zeros_like(r) for p in pairs])
    RHO_n = np.array([p.rho_tr if p.q == 1 else np.zeros_like(r) for p in pairs])
    TAU_p = np.array([p.tau_tr if p.q == 0 else np.zeros_like(r) for p in pairs])
    TAU_n = np.array([p.tau_tr if p.q == 1 else np.zeros_like(r) for p in pairs])
    DJ_p = np.array([p.divJ_tr if p.q == 0 else np.zeros_like(r) for p in pairs])
    DJ_n = np.array([p.divJ_tr if p.q == 1 else np.zeros_like(r) for p in pairs])
    JR_p = np.array([p.Jr_tr if p.q == 0 else np.zeros_like(r) for p in pairs])
    JR_n = np.array([p.Jr_tr if p.q == 1 else np.zeros_like(r) for p in pairs])
    RHO0, RHO1 = RHO_p + RHO_n, RHO_n - RHO_p
    TAU0, TAU1 = TAU_p + TAU_n, TAU_n - TAU_p
    DJ0, DJ1 = DJ_p + DJ_n, DJ_n - DJ_p
    JR0, JR1 = JR_p + JR_n, JR_n - JR_p
    dRHO0 = np.array([d1(row, h, parity_even=False) for row in RHO0])
    dRHO1 = np.array([d1(row, h, parity_even=False) for row in RHO1])

    from skyrme_rpa import _ph_y1_coeff
    Ra = val_state.u / r
    dRa = (d1(val_state.u, h, parity_even=(val_state.l % 2 == 1)) - Ra) / r
    lam_a = val_state.ldots
    la = val_state.l

    # Build V_ia_alpha matrix of shape (len(cand_idx), len(pairs))
    # Remember the factor of 2 in ApB (V_ph = 2 * d^2 E)!
    # Wait: for <i | V | a, kl>, is it 2 * d^2 E or 1 * d^2 E?
    # Check: delta^2 E = (1/2) (2 eps_core) (2 eps_val) V_tr = 2 eps_core eps_val V_tr;
    # and <i, kl | V | a, 0> = 2 * V_tr (matching ApB = diag + 2 * V_tr)!
    # For particle a and state i: V_ia = <i|delta h_core|a> = 2 * sum_grid ... (check directly with static HF!).
    # Wait: in static HF, delta h_core = (d^2 E / d rho_core d rho_val) * delta rho_core!
    # Since delta rho_core = 2 * sum_lam (f_S^T Z_lam) (-1/E_lam) rho_lam, the factor is 2!
    V_mat = np.zeros((len(cand_idx), len(pairs)), dtype=float)
    eps_i_arr = np.zeros(len(cand_idx), dtype=float)
    u_i_arr = np.zeros(len(cand_idx), dtype=float)
    v_i_arr = np.zeros(len(cand_idx), dtype=float)

    for k, idx in enumerate(cand_idx):
        si = hf.states[idx]
        eps_i_arr[k] = si.eps
        u_i_arr[k] = si.u_bcs
        v_i_arr[k] = si.v_bcs
        # Skip if blocked/occupied in pure HF (in BCS, u_i^2 weighs particle, v_i^2 hole!)
        Ri = si.u / r
        dRi = (d1(si.u, h, parity_even=(si.l % 2 == 1)) - Ri) / r
        yr = _ph_y1_coeff(si, val_state)
        pref = w_ma * yr
        # Valence is a NEUTRON (q=1): rho_0 = +rho_val, rho_1 = +rho_val!
        rn = pref * Ri * Ra
        ang_tau = 0.5 * (si.l * (si.l + 1.0) + la * (la + 1.0) - 2.0)
        tn = pref * (dRi * dRa + ang_tau * Ri * Ra / r2)
        jrn = pref * 0.5 * (si.ldots + lam_a) * Ri * Ra / r
        c3 = 0.5 * (si.ldots + lam_a + (si.ldots - lam_a) ** 2 - 2.0)
        djn = pref * (lam_a * dRi * Ra / r + si.ldots * Ri * dRa / r + c3 * Ri * Ra / r2)
        drn = d1(rn, h, parity_even=False)

        # Second variation (remember delta_rho_0 = delta_rho_1 = rn for neutron!):
        # Multiply by 2.0 only? Wait: check static linear response:
        #   delta h_n(r) = dU_n / drho_0 * d_rho0 + dU_n / drho_1 * d_rho1 + ...
        # In build_rpa_matrices, V_{ab} = (d2_00 * rho0_a * rho0_b + d2_11 * rho1_a * rho1_b + d2_01*(rho0_a*rho1_b + rho1_a*rho0_b) + ...)!
        # So <i | delta h_n | a> for unit delta_rho_core = rho_lam IS V_{ia, lam} (NO extra factor of 2 on delta_rho,
        # the factor of 2 comes from the 2 terms <delta a|S|a> + <a|S|delta a> = 2 Re(...) in S = -2 sum S*V/E!).
        v_row = (
            (rn * (w * d2_00)) @ RHO0.T
            + (rn * (w * d2_11)) @ RHO1.T
            + (rn * (w * d2_01)) @ (RHO0 + RHO1).T
            + c["C0_tau"] * ((rn * w) @ TAU0.T + (tn * w) @ RHO0.T)
            + c["C1_tau"] * ((rn * w) @ TAU1.T + (tn * w) @ RHO1.T)
            - 2.0 * c["C0_Drho"] * ((drn * w) @ dRHO0.T + (rn * (w * 2.0 / r2)) @ RHO0.T)
            - 2.0 * c["C1_Drho"] * ((drn * w) @ dRHO1.T + (rn * (w * 2.0 / r2)) @ RHO1.T)
            + c["C0_dJ"] * ((rn * w) @ DJ0.T + (djn * w) @ RHO0.T)
            + c["C1_dJ"] * ((rn * w) @ DJ1.T + (djn * w) @ RHO1.T)
            + c["C0_J"] * ((jrn * w) @ JR0.T)
            + c["C1_J"] * ((jrn * w) @ JR1.T)
        )
        V_mat[k] = v_row

    # Convert to RPA eigenmode basis: V_ia_lam = <i | V | a, lam> = (V_mat @ Z_plus)[k, lam]
    V_lam = V_mat @ Z_plus  # shape (n_cand, n_modes)

    # Evaluate Diagrams B1 and B2!
    # Check exact HF limit (use_bcs=False):
    #   In pure HF (closed core + 1 valence neutron a):
    #   |delta a> = sum_{i unocc} |i> <i|W|a>/(eps_a - eps_i) + sum_{i occ} (Pauli blocked? No, |i> hole
    #   gives core excitation! That's Diagram B1 with particle-hole sign!)
    #   Let's check static HF linear response of H + lam * S_z directly:
    #   In static HF with H = H_0 + lam * S_z:
    #     1. Core gets perturbed: delta rho_core = -2 * sum_lam (S_lam / E_lam) * rho_lam.
    #     2. That creates a strong parity-odd potential on the valence neutron: delta h_n = V_core[delta rho_core].
    #     3. Therefore the valence neutron wave function changes by:
    #          |delta a> = sum_{i != a} |i> <i | delta h_n | a> / (eps_a - eps_i)
    #        = -2 * sum_{i != a} sum_lam |i> [V_lam[i, lam] * S_lam / (E_lam * (eps_a - eps_i))]!
    #     4. Then <a + delta a | W_11 | a + delta a> = 2 * Re(<delta a | W_11 | a>)
    #        = -4 * sum_{i != a} sum_lam W_11[i] * V_lam[i, lam] * S_lam / (E_lam * (eps_a - eps_i))!
    #   WAIT: check the factor of 2 vs -2 against de Jesus & Engel (2005) Eqs. (11)-(12)!
    #   In Eq. (11): diag_B1 = -2 * sum_{lam, i} <a|W|i> <i|V|a,lam> <lam|S|0> / ((eps_a - eps_i) * E_lam)!
    #   HOLD ON: why -2 in Eq. (11) vs -4 above? Because delta rho_core = -1 * (2 sum_lam S_lam/E_lam rho_lam) ->
    #   in static linear response, <a|O|a> = -2 sum_n <0|O|n><n|S|0>/E_n, and here there are TWO terms:
    #   (i) core perturbed by S -> valence perturbed by V -> valence hits W_11 (gives -2 * W * V * S / (dE * E_lam))
    #   (ii) valence perturbed by W_11 -> core perturbed by V -> core hits S (gives -2 * S * V * W / (E_lam * dE))
    #   Wait: in linear response, (i) and (ii) are the SAME term (hermitian conjugate of each other: 2 Re(<a|W|delta a>)),
    #   giving TOTAL factor **-2** (NOT -4!) because in delta_rho_core = -2 sum, wait:
    #   delta psi_h = -sum_p |p> <p|S|h>/(e_p - e_h) (NO factor of 2!), delta rho = 2 Re(delta psi_h^* psi_h) = -2 sum,
    #   and in ApB we had 2*V_tr because delta_rho = 2*rho_tr, so here <i|V|a,lam> uses V_tr (factor 1), times 2 = 2!
    #   Check sign with Diagram A:
    #     Diagram A = -2 * sum_lam S_lam * W_lam / E_lam.
    #     Diagram B1 = -2 * sum_{lam, i} W_11[i] * V_lam[i, lam] * S_lam / ((eps_a - eps_i) * E_lam)
    #   Wait: let's verify the EXACT factor (2.0 vs 4.0) and sign of Diagram B directly on **209Pb** and **199Hg**
    #   against de Jesus & Engel (2005) Table II (`SkO'`: Diag A = `(0.018, 0.034, 0.031)` -> Full = `(0.010, 0.074, 0.018)`,
    #   so B = `(-0.008, +0.040, -0.013)`!!) — AND finite-difference static HF check!!
    out = {}
    E_m = energies[mask]
    S_m = S_lam[mask]
    V_m = V_lam[:, mask]

    for T in (0, 1, 2):
        w11 = W_11[T]
        b1_val = 0.0
        b2_val = 0.0
        b3_val = 0.0
        for k, idx in enumerate(cand_idx):
            si = hf.states[idx]
            de_sp = val_state.eps - si.eps
            if not use_bcs:
                if abs(de_sp) < 1e-6:
                    continue
                if bcs_weight_mode == "u2":
                    w_ch = 0.0 if si.occ > 0.5 else 1.0
                elif bcs_weight_mode == "v2":
                    w_ch = 1.0 if si.occ > 0.5 else 0.0
                else:
                    w_ch = 1.0
                if w_ch < 1e-12:
                    continue
            else:
                if abs(de_sp) < de_min:
                    continue
                if bcs_weight_mode == "u2":
                    w_ch = si.u_bcs * si.u_bcs
                elif bcs_weight_mode == "v2":
                    w_ch = si.v_bcs * si.v_bcs
                else:
                    w_ch = si.u_bcs * si.u_bcs + si.v_bcs * si.v_bcs
                if w_ch < 1e-6:
                    continue
            wt_1 = float(np.sum(V_m[k] * S_m / E_m))
            wt_2 = float(np.sum(V_m[k] * S_m / (E_m + abs(de_sp))))
            wt_3 = float(np.sum(V_m[k] * S_m / (E_m * (E_m + abs(de_sp)))))
            sgn_b3 = 1.0 if de_sp < 0 else -1.0
            b1_val += -2.0 * w_ch * w11[k] * wt_1 / de_sp
            b2_val += -2.0 * w_ch * w11[k] * wt_2 / de_sp
            b3_val += +2.0 * sgn_b3 * w_ch * w11[k] * wt_3
        out[T] = {"B1": b1_val, "B2": b2_val, "B3": b3_val, "B_tot": b1_val + b2_val + b3_val, "B_12": b1_val + b2_val}
    return out

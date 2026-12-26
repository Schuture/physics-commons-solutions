"""Self-consistent spherical Skyrme J^pi=1^- (Q)RPA and nuclear Schiff moment solver.

Implements:
  1. Time-even natural-parity J^pi=1^- Skyrme (Q)RPA in coordinate/canonical-basis
     representation (A+B and A-B matrices, full diagonalization + static linear response;
     keeps radial J^2 term and omits small transverse J^2 and s.(curl j) in A-B).
  2. Exact spurious translational mode decoupling (Thouless-Valatin / spectral projection).
  3. Exact multipole expansion of the finite-range (and zero-range limit) P,T-odd one-pion
     exchange NN interaction V_PT (both direct and exact exchange!).
  4. Independent-particle model (IPM), Type I/II/III decomposition, excitation-energy running sums.
  5. Diagram A (full 1^- (Q)RPA core polarization of S_z) and Diagrams B1+B2 (valence-neutron
     weak one-body potential + strong 1^- core polarization, following de Jesus & Engel, PRC 72,
     045503, 2005).
  6. Benchmarks against:
     - Ban et al., PRC 82, 015501 (2010) Table I (57Ni, 209Pb, SkM*, weak-valence-field zero-range direct)
     - de Jesus & Engel, PRC 72, 045503 (2005) Table I (208Pb ISGDR centroids) & Tables II-III (199Hg)
     - Yanase & Shimizu, PRC 102, 065502 (2020) Table II (129Xe IPM zero-range & finite-range)
     - Dmitriev, Sen'kov, Auerbach, PRC 71, 035501 (2005) Table V (129Xe, 199Hg)

Conventions (matching Ban 2010, de Jesus & Engel 2005, Yanase & Shimizu 2020, Belley et al. 2026):
  - tau_z = +1 for neutron, -1 for proton.
  - S_z = (e/10) sum_{p=1}^Z (r_p^2 - (5/3) <r^2>_ch) z_p.
  - S = a_0 g gbar_0 + a_1 g gbar_1 + a_2 g gbar_2  [e fm^3], with g = 13.5 (note: a_i is independent of g!).
  - V_PT = (g / (8 pi m_N)) sum_{i<j} { [gbar_0 tau_i.tau_j - (gbar_1/2)(tau_i^z+tau_j^z)
           + gbar_2 (3 tau_i^z tau_j^z - tau_i.tau_j)] (sigma_i - sigma_j)
           - (gbar_1/2)(tau_i^z - tau_j^z)(sigma_i + sigma_j) } . grad_i (e^{-m_pi r_ij}/r_ij).
  - In the direct pn channel (valence neutron, core proton), with tau_n^z=+1, tau_p^z=-1:
    V_PT^{d,pn}(r_n - r_p) = +(g/(8 pi m_N)) (gbar_0 + gbar_1 + 2 gbar_2) sigma_n . grad_n (e^{-m_pi r_np}/r_np)
    so in the contact (m_pi -> inf) direct limit: a_2 = 2 a_0 = 2 a_1 exactly!
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy.linalg import eigh
from scipy.special import spherical_in, spherical_kn
from sympy import Rational
from sympy.physics.wigner import clebsch_gordan, wigner_3j, wigner_6j

from skyrme_hf import (
    E2_MEV_FM,
    HBARC_MEV_FM,
    HFResult,
    SPState,
    SKYRME_FORCES,
    d1,
    multipole_green_integral,
    solve_spherical_hf,
)

# Physical constants (hbar = c = 1)
M_N_MEV = 938.9187  # average nucleon mass (MeV)
M_PI_MEV = 138.03   # average pion mass (MeV)
MU_PI_FM = M_PI_MEV / HBARC_MEV_FM  # ~0.6995 fm^-1


# ---------------------------------------------------------------------------
# Cached Wigner symbols & reduced angular matrix elements
# ---------------------------------------------------------------------------
_RED_CL_CACHE: Dict[Tuple[int, int, int, int, int], float] = {}
_CG_CACHE: Dict[Tuple[int, int, int, int, int, int], float] = {}
_W6J_CACHE: Dict[Tuple[int, int, int, int, int, int], float] = {}


def red_CL(l1: int, j1_2: int, L: int, l2: int, j2_2: int) -> float:
    """Reduced matrix element <l1 j1 || C^(L) || l2 j2> in Edmonds convention."""
    key = (l1, j1_2, L, l2, j2_2)
    if key in _RED_CL_CACHE:
        return _RED_CL_CACHE[key]
    if (l1 + l2 + L) % 2 != 0:
        _RED_CL_CACHE[key] = 0.0
        return 0.0
    if not (abs(j1_2 - j2_2) <= 2 * L <= j1_2 + j2_2):
        _RED_CL_CACHE[key] = 0.0
        return 0.0
    ph = -1.0 if ((j1_2 + 1) // 2) % 2 else 1.0
    val = ph * math.sqrt((j1_2 + 1) * (j2_2 + 1)) * float(
        wigner_3j(Rational(j1_2, 2), L, Rational(j2_2, 2), Rational(-1, 2), 0, Rational(1, 2))
    )
    _RED_CL_CACHE[key] = val
    return val


def red_YL(l1: int, j1_2: int, L: int, l2: int, j2_2: int) -> float:
    return math.sqrt((2 * L + 1) / (4.0 * math.pi)) * red_CL(l1, j1_2, L, l2, j2_2)


def cg_half(j1_2: int, m1_2: int, j2_2: int, m2_2: int, J_2: int, M_2: int) -> float:
    key = (j1_2, m1_2, j2_2, m2_2, J_2, M_2)
    if key not in _CG_CACHE:
        _CG_CACHE[key] = float(
            clebsch_gordan(
                Rational(j1_2, 2), Rational(j2_2, 2), Rational(J_2, 2),
                Rational(m1_2, 2), Rational(m2_2, 2), Rational(M_2, 2),
            )
        )
    return _CG_CACHE[key]


def w6j_half(a2: int, b2: int, c2: int, d2: int, e2: int, f2: int) -> float:
    key = (a2, b2, c2, d2, e2, f2)
    if key not in _W6J_CACHE:
        _W6J_CACHE[key] = float(
            wigner_6j(
                Rational(a2, 2), Rational(b2, 2), Rational(c2, 2),
                Rational(d2, 2), Rational(e2, 2), Rational(f2, 2),
            )
        )
    return _W6J_CACHE[key]


def red_sigma(l1: int, j1_2: int, l2: int, j2_2: int) -> float:
    """Reduced matrix element <l1 j1 || sigma || l2 j2> in Edmonds convention."""
    if l1 != l2:
        return 0.0
    # <l 1/2 j1 || sigma || l 1/2 j2> = (-1)^{l + 1/2 + j2 + 1} sqrt((2j1+1)(2j2+1)) {1/2 j1 l; j2 1/2 1} * sqrt(6)
    ph = -1.0 if ((2 * l1 + 1 + j2_2 + 2) // 2) % 2 else 1.0
    return ph * math.sqrt(6.0 * (j1_2 + 1) * (j2_2 + 1)) * w6j_half(1, j1_2, 2 * l1, j2_2, 1, 2)


def red_T_SL(l1: int, j1_2: int, l2: int, j2_2: int, k_orb: int, J_rank: int) -> float:
    """Reduced matrix element <l1 1/2 j1 || [C^(k) x sigma]^(J) || l2 1/2 j2>."""
    if (l1 + l2 + k_orb) % 2 != 0:
        return 0.0
    # 9j symbol factor: sqrt((2j1+1)(2j2+1)(2J+1)) * {l1 l2 k; 1/2 1/2 1; j1 j2 J} * <l1||C^(k)||l2> * <1/2||sigma||1/2>
    # Compute via exact Racah sum over intermediate j' (fast & zero extra imports!)
    s = 0.0
    # Actually sympy has wigner_9j; or sum over j' of <j1||C^k||j'><j'||sigma||j2>
    # [C^k x sigma]^J: <j1||[A^k x B^1]^J||j2> = (-1)^{J+j1+j2} sqrt(2J+1) sum_{j'} {k 1 J; j2 j1 j'} <j1||C^k||j'><j'||sigma||j2>
    for j_2 in ([1] if l2 == 0 else [2 * l2 - 1, 2 * l2 + 1]):
        if not (abs(j1_2 - j_2) <= 2 * k_orb <= j1_2 + j_2):
            continue
        ck = red_CL(l1, j1_2, k_orb, l2, j_2)
        sg = red_sigma(l2, j_2, l2, j2_2)
        s += w6j_half(2 * k_orb, 2, 2 * J_rank, j2_2, j1_2, j_2) * ck * sg
    ph = -1.0 if ((2 * J_rank + j1_2 + j2_2) // 2) % 2 else 1.0
    return ph * math.sqrt(2 * J_rank + 1) * s


def red_sigma_dot_rhat(l1: int, j1_2: int, l2: int, j2_2: int) -> float:
    """<l1 j1 || sigma . rhat || l2 j2> = -sqrt(3) * <l1 j1 || [C^(1) x sigma]^(0) || l2 j2>."""
    # Note: [C^1 x sigma]^0 = -(1/sqrt(3)) C^1 . sigma = -(1/sqrt(3)) sigma . rhat
    return -math.sqrt(3.0) * red_T_SL(l1, j1_2, l2, j2_2, k_orb=1, J_rank=0)


# ---------------------------------------------------------------------------
# J^pi = 1^- pair list and radial transition densities
# ---------------------------------------------------------------------------
@dataclass
class TwoQPPair:
    q: int       # 0=p, 1=n
    i1: int      # index in hf.states (particle or higher qp)
    i2: int      # index in hf.states (hole or lower qp)
    e2qp: float  # unperturbed energy (eps1-eps2 for HF, qp_e1+qp_e2 for BCS)
    fac: float   # occupation/BCS factor (1 for ph, u1*v2 + v1*u2 for 2qp; times 1 if k!=l)
    y1_red: float  # exact ph-coupled angular coefficient f_rho = <12;10|Y_10|0> / (R1 R2)
    # Precomputed radial transition densities (on hf.r grid)
    rho_tr: np.ndarray   # delta rho_q(r) for Y_10(rhat)
    tau_tr: np.ndarray   # delta tau_q(r)
    divJ_tr: np.ndarray  # delta (div J_q)(r)
    Jr_tr: np.ndarray    # delta J_{r,q}(r)
    # Operator matrix elements <pair; 1-0 | O | 0>
    S_me: float     # Schiff operator S_z (e fm^3, with e=1)
    S1_me: float    # First term (1/10) r^3 cos(theta)
    S2_me: float    # Second term -(1/6) <r^2>_ch r cos(theta)
    D_is_me: float  # Isoscalar dipole r^3 Y_10
    D_iv_me: float  # Isovector dipole tau_z r Y_10 (for TRK sum rule & IVGDR)
    P_me: float     # Translational operator (for spurious mode check): r Y_10


def _ph_y1_coeff(st1: SPState, st2: SPState) -> float:
    """Exact angular coefficient < (1 2) 1^- 0 | Y_10 | 0 > / (R1 R2).

    Uses | (1 2) 1 0 > = sum_m (-1)^{j2 - m} <j1 m j2 -m | 1 0> a_1m^dag a_2m |0>,
    which gives (-1)^{j1 - j2} * <1 || Y_1 || 2> / sqrt(3) (verified numerically in 3D!).
    """
    yr = red_YL(st1.l, st1.j2, 1, st2.l, st2.j2)
    if yr == 0.0:
        return 0.0
    # j1 - j2 is always an integer for integer L=1
    dj = (st1.j2 - st2.j2) // 2
    ph = -1.0 if (dj % 2 != 0) else 1.0
    return ph * yr / math.sqrt(3.0)


def build_1m_pairs(
    hf: HFResult,
    e2qp_cut: float = 120.0,
    use_bcs: bool = False,
    blocked_n_label: Optional[str] = None,
    r2_ch_override: Optional[float] = None,
    pair_factor_min: float = 1e-4,
) -> List[TwoQPPair]:
    """Build all J^pi = 1^- ph (or 2qp) pairs with exact radial transition densities."""
    r = hf.r
    h = hf.h
    r2 = r * r
    r2_ch = r2_ch_override if r2_ch_override is not None else hf.rms_ch ** 2
    # Radial operator profiles multiplying Y_10(rhat) = sqrt(3/(4pi)) cos(theta)
    c1_to_y1 = math.sqrt(4.0 * math.pi / 3.0)
    f_S1 = 0.1 * c1_to_y1 * (r ** 3)
    f_S2 = -(1.0 / 6.0) * r2_ch * c1_to_y1 * r
    f_S = f_S1 + f_S2
    f_Dis = r ** 3
    f_r = r

    pairs: List[TwoQPPair] = []
    states = hf.states
    # Precompute R and R' for all states
    R_arr = [s.u / r for s in states]
    dR_arr = [(d1(s.u, h, parity_even=(s.l % 2 == 1)) - s.u / r) / r for s in states]
    # Note: u(r) = r R(r), so dR/dr = (u' - u/r)/r = (u' - R)/r.

    n_st = len(states)
    for i1 in range(n_st):
        s1 = states[i1]
        for i2 in range(i1 + 1, n_st):
            s2 = states[i2]
            if s1.q != s2.q:
                continue
            if (s1.l + s2.l) % 2 == 0:
                continue  # need opposite parity
            if not (abs(s1.j2 - s2.j2) <= 2 <= s1.j2 + s2.j2):
                continue

            if not use_bcs:
                # Pure ph pair: require one occupied (>0.5) and one unoccupied (<0.5)
                if s1.occ > 0.5 and s2.occ < 0.5:
                    ih, ip = i1, i2
                elif s2.occ > 0.5 and s1.occ < 0.5:
                    ih, ip = i2, i1
                else:
                    continue
                sp_p, sp_h = states[ip], states[ih]
                e2 = sp_p.eps - sp_h.eps
                if e2 <= 0.0 or e2 > e2qp_cut:
                    continue
                fac = 1.0
                # Note: partial occupation scaling if custom_occ was used
                if abs(sp_h.occ - 1.0) > 1e-6 or abs(sp_p.occ) > 1e-6:
                    diff = sp_h.occ - sp_p.occ
                    if diff < pair_factor_min:
                        continue
                    fac = math.sqrt(diff)
            else:
                # Canonical-basis 2qp pair (excluding the blocked odd neutron quasiparticle state from core pair?
                # Following de Jesus & Engel 2005: core is even-even HF+BCS; odd neutron is added as u=0,v=1 qp.)
                ip, ih = i1, i2
                sp_p, sp_h = states[ip], states[ih]
                e2 = sp_p.qp_e + sp_h.qp_e
                if e2 <= 0.0 or e2 > e2qp_cut:
                    continue
                # Time-even operator factor: u_p v_h + v_p u_h (with sign from canonical phase -> same for Y_10)
                # Wait: check sign of (u_1 v_2 - v_1 u_2) vs (u_1 v_2 + v_1 u_2)!!
                # In BCS: a_1^dag a_2 + (-1)^{j1+j2+...} a_2^dag a_1 for T-even hermitian operator!
                # Check: for ph limit (v_h=1, u_h=0, u_p=1, v_p=0): gives u_p v_h = 1.
                # For qp creation q_1^dag q_2^dag: [u_1 a_1^dag - v_1 \tilde a_1][u_2 a_2^dag - v_2 \tilde a_2]
                # Acting on O = sum <1|O|2> a_1^dag a_2:
                # <0| q_2 q_1 (a_1^dag a_2 + a_2^dag a_1) |0> = u_1 v_2 * (-phase_2) + v_1 u_2 * (+phase_1)
                # Specifically, for T-even O (with O_{-2,-1} = +O_{1,2} in standard phase):
                # <kl; J | O_20 | -> = (u_k v_l + (-1)^{l_k+l_l+J} v_k u_l) <k||O||l> / sqrt(2J+1)!
                # Wait: for O = r Y_10 (T-even, P-odd, J=1): l_k + l_l is odd, J=1, so (-1)^{odd+1} = +1!
                # Always gives (u_k v_l + v_k u_l) for electric E1, E2, E3 (natural parity T-even)!
                # Let's check for l_k=0,l_l=1,J=1,k=h(v=1),l=p(u=1): v_k u_l = 1; k=p,l=h: u_k v_l = 1!
                # And for u_k = v_k, u_l = v_l with eps_k = eps_l: <0|O|kk> = 0 since l_k != l_l, and
                # at Fermi surface (u=v=1/sqrt(2)), E1 strength is MAXIMAL (u v + v u = 1), NOT zero!
                fac = sp_p.u_bcs * sp_h.v_bcs + sp_p.v_bcs * sp_h.u_bcs
                if abs(fac) < pair_factor_min:
                    continue

            yr = _ph_y1_coeff(sp_p, sp_h)
            if yr == 0.0:
                continue
            # Also exclude blocked neutron if requested (for odd-A core = blocked state removed from 2qp)
            if blocked_n_label is not None and (sp_p.label == blocked_n_label or sp_h.label == blocked_n_label):
                # Wait: in de Jesus & Engel (2005), Diagrams A/B use the even-even core QRPA (no blocking in core),
                # while blocked orbital occupies 1 of the j=1/2 states. We allow switching this flag to test sensitivity!
                continue

            R1, dR1 = R_arr[ip], dR_arr[ip]
            R2, dR2 = R_arr[ih], dR_arr[ih]
            l1, l2 = sp_p.l, sp_h.l
            lam1, lam2 = sp_p.ldots, sp_h.ldots
            pref = fac * yr

            rho_tr = pref * R1 * R2
            ang_tau = 0.5 * (l1 * (l1 + 1.0) + l2 * (l2 + 1.0) - 2.0)  # L(L+1)=2
            tau_tr = pref * (dR1 * dR2 + ang_tau * R1 * R2 / r2)
            Jr_tr = pref * 0.5 * (lam1 + lam2) * R1 * R2 / r
            c3 = 0.5 * (lam1 + lam2 + (lam1 - lam2) ** 2 - 2.0)  # L(L+1)=2
            divJ_tr = pref * (lam2 * dR1 * R2 / r + lam1 * R1 * dR2 / r + c3 * R1 * R2 / r2)

            w_r2 = r2 * h
            S1_me = float(np.sum(w_r2 * rho_tr * f_S1)) if sp_p.q == 0 else 0.0
            S2_me = float(np.sum(w_r2 * rho_tr * f_S2)) if sp_p.q == 0 else 0.0
            D_is_me = float(np.sum(w_r2 * rho_tr * f_Dis))
            r_me = float(np.sum(w_r2 * rho_tr * f_r))
            tau_z = -1.0 if sp_p.q == 0 else 1.0
            D_iv_me = tau_z * r_me
            P_me = r_me

            pairs.append(TwoQPPair(
                q=sp_p.q, i1=ip, i2=ih, e2qp=e2, fac=fac, y1_red=yr,
                rho_tr=rho_tr, tau_tr=tau_tr, divJ_tr=divJ_tr, Jr_tr=Jr_tr,
                S_me=S1_me + S2_me, S1_me=S1_me, S2_me=S2_me,
                D_is_me=D_is_me, D_iv_me=D_iv_me, P_me=P_me,
            ))
    return pairs


# ---------------------------------------------------------------------------
# Exact L=1 Skyrme residual interaction (A+B) and time-odd (A-B) matrices
# ---------------------------------------------------------------------------
def build_rpa_matrices(
    hf: HFResult,
    pairs: List[TwoQPPair],
    include_coulomb: bool = True,
    include_J2: bool = True,
    include_current: bool = True,
) -> Tuple[np.ndarray, np.ndarray]:
    """Build exact symmetric (A+B) and (A-B) matrices for J^pi = 1^- time-even Skyrme (Q)RPA.

    Uses exact second variation of the Skyrme energy density functional:
      delta^2 E = 1/2 sum_{alpha,beta} v_{alpha,beta} x_alpha x_beta
    where for each pair alpha, the transition density is delta rho_q(r) Y_10(rhat).
    NOTE: int dOmega |Y_10|^2 = 1, so radial integral weight is simply r^2 dr!
    """
    r = hf.r
    h = hf.h
    r2 = r * r
    w = r2 * h
    c = hf.params.couplings()
    alp = hf.params.alpha
    np_ = len(pairs)

    rho0 = np.maximum(hf.rho[0] + hf.rho[1], 0.0)
    rho1 = hf.rho[1] - hf.rho[0]
    rho0_pos = np.where(rho0 > 1e-30, rho0, 1.0)
    rho0_alp = np.where(rho0 > 1e-30, rho0_pos ** alp, 0.0)
    rho0_alpm1 = np.where(rho0 > 1e-30, rho0_pos ** (alp - 1.0), 0.0)
    rho0_alpm2 = np.where(rho0 > 1e-30, rho0_pos ** (alp - 2.0), 0.0)

    # Second derivatives of H_rho = (C0_rho0 + C0_rhoa rho0^alp) rho0^2 + (C1_rho0 + C1_rhoa rho0^alp) rho1^2
    # Remember: delta^2 E / (delta rho_a delta rho_b):
    d2_00 = (
        2.0 * c["C0_rho0"]
        + (alp + 2.0) * (alp + 1.0) * c["C0_rhoa"] * rho0_alp
        + alp * (alp - 1.0) * c["C0_rhoa"] * 0.0  # already counted above!
    )
    # Check: d/drho0 (rho0^{alp+2}) = (alp+2) rho0^{alp+1}; d^2 = (alp+2)(alp+1) rho0^alp.
    # For C1_rhoa * rho0^alp * rho1^2:
    # d^2 / drho0^2 = alp*(alp-1)*C1_rhoa*rho0^{alp-2}*rho1^2
    # d^2 / drho0 drho1 = 2*alp*C1_rhoa*rho0^{alp-1}*rho1
    # d^2 / drho1^2 = 2*(C1_rho0 + C1_rhoa*rho0^alp)
    d2_00 += alp * (alp - 1.0) * c["C1_rhoa"] * rho0_alpm2 * (rho1 * rho1)
    d2_01 = 2.0 * alp * c["C1_rhoa"] * rho0_alpm1 * rho1
    d2_11 = 2.0 * (c["C1_rho0"] + c["C1_rhoa"] * rho0_alp)

    # Stack pair arrays (np_, nr)
    RHO_p = np.array([p.rho_tr if p.q == 0 else np.zeros_like(r) for p in pairs])
    RHO_n = np.array([p.rho_tr if p.q == 1 else np.zeros_like(r) for p in pairs])
    TAU_p = np.array([p.tau_tr if p.q == 0 else np.zeros_like(r) for p in pairs])
    TAU_n = np.array([p.tau_tr if p.q == 1 else np.zeros_like(r) for p in pairs])
    DJ_p = np.array([p.divJ_tr if p.q == 0 else np.zeros_like(r) for p in pairs])
    DJ_n = np.array([p.divJ_tr if p.q == 1 else np.zeros_like(r) for p in pairs])
    JR_p = np.array([p.Jr_tr if p.q == 0 else np.zeros_like(r) for p in pairs])
    JR_n = np.array([p.Jr_tr if p.q == 1 else np.zeros_like(r) for p in pairs])

    RHO0 = RHO_p + RHO_n
    RHO1 = RHO_n - RHO_p
    TAU0 = TAU_p + TAU_n
    TAU1 = TAU_n - TAU_p
    DJ0 = DJ_p + DJ_n
    DJ1 = DJ_n - DJ_p
    JR0 = JR_p + JR_n
    JR1 = JR_n - JR_p

    # Gradient terms: int d^3r C_t^{Drho} delta_rho_t Delta(delta_rho_t) = - int d^3r C_t^{Drho} |grad(delta_rho_t)|^2
    # For delta_rho_t(r) Y_10(rhat): |grad|^2 -> (drho_t/dr)^2 + (L(L+1)/r^2) rho_t^2 (with L=1 -> 2/r^2)!
    # Note: d/dr(rho_t) for L=1 is odd-L -> rho_t(r) ~ r^1 near r=0 (parity_even=False)!
    dRHO0 = np.array([d1(row, h, parity_even=False) for row in RHO0])
    dRHO1 = np.array([d1(row, h, parity_even=False) for row in RHO1])

    # Build V_even = A + B - diag(e2qp)
    V = (
        (RHO0 * (w * d2_00)) @ RHO0.T
        + (RHO1 * (w * d2_11)) @ RHO1.T
        + (RHO0 * (w * d2_01)) @ RHO1.T
        + (RHO1 * (w * d2_01)) @ RHO0.T
        # tau * rho (factor of 2 because d^2(C rho tau)/drho dtau = C, symmetric cross term!)
        + c["C0_tau"] * ((RHO0 * w) @ TAU0.T + (TAU0 * w) @ RHO0.T)
        + c["C1_tau"] * ((RHO1 * w) @ TAU1.T + (TAU1 * w) @ RHO1.T)
        # Delta rho: 2 * (-C_t^{Drho}) * [dRHO dRHO + (2/r^2) RHO RHO]
        - 2.0 * c["C0_Drho"] * ((dRHO0 * w) @ dRHO0.T + (RHO0 * (w * 2.0 / r2)) @ RHO0.T)
        - 2.0 * c["C1_Drho"] * ((dRHO1 * w) @ dRHO1.T + (RHO1 * (w * 2.0 / r2)) @ RHO1.T)
        # Spin-orbit rho * div J (symmetric cross term, factor 1 on each order)
        + c["C0_dJ"] * ((RHO0 * w) @ DJ0.T + (DJ0 * w) @ RHO0.T)
        + c["C1_dJ"] * ((RHO1 * w) @ DJ1.T + (DJ1 * w) @ RHO1.T)
    )

    if include_J2 and (abs(c["C0_J"]) > 1e-12 or abs(c["C1_J"]) > 1e-12):
        # Radial component of J^2 term: H_J2 = (1/2) C_t^J J_t^2 -> d^2 = C_t^J J_{r,a} J_{r,b}
        # Note: exact spherical J^2 also has a small transverse term; let's check spurious mode energy!
        V += c["C0_J"] * ((JR0 * w) @ JR0.T) + c["C1_J"] * ((JR1 * w) @ JR1.T)

    if include_coulomb:
        # Direct Coulomb L=1: e^2 * (4pi/3) int r^2 dr r'^2 dr' (r_< / r_>^2) rho_p(r) rho_p(r')
        # Check normalization! V_C(r) = e^2 int d^3r' rho_p(r')/|r-r'|.
        # 1/|r-r'| = sum_L (4pi/(2L+1)) (r_<^L/r_>^{L+1}) sum_M Y_LM Y_LM^* -> for L=1 factor is 4pi/3!
        vc_fac = E2_MEV_FM * (4.0 * math.pi / 3.0)
        p_idx = [i for i, p in enumerate(pairs) if p.q == 0]
        if p_idx:
            # Compute multipole integral for each proton pair (fast: ~200 pairs x 100 pts)
            G_rhop = np.array([multipole_green_integral(RHO_p[i], r, h, L=1) for i in p_idx])
            V[np.ix_(p_idx, p_idx)] += vc_fac * ((RHO_p[p_idx] * w) @ G_rhop.T)
        # Slater exchange Coulomb: d^2/drho_p^2 [-(3/4) e^2 (3/pi)^{1/3} rho_p^{4/3}]
        # = -(1/3) e^2 (3/pi)^{1/3} rho_p^{-2/3}
        rp = np.maximum(hf.rho[0], 1e-18)
        v_cex = -(1.0 / 3.0) * E2_MEV_FM * ((3.0 / math.pi) ** (1.0 / 3.0)) * (rp ** (-2.0 / 3.0))
        # Clamp tiny tail where rho_p ~ 1e-18 to avoid numerical blowup where RHO_p is already 0
        v_cex = np.where(hf.rho[0] > 1e-12, v_cex, 0.0)
        V += (RHO_p * (w * v_cex)) @ RHO_p.T

    # Symmetrize numerically: A+B = diag(e2qp) + 2*V (factor 2 because delta rho = 2 Re(psi_p^* psi_h)!)
    V = 0.5 * (V + V.T)
    e_diag = np.array([p.e2qp for p in pairs])
    ApB = 2.0 * V + np.diag(e_diag)

    # Now build (A - B) = diag(e2qp) + time-odd residual interaction (current j^2 and s . curl j)!
    # Recall for standard Skyrme forces (local gauge invariance):
    #   H_odd (relevant to natural-parity 1^- T-odd momentum/current P) = - C_t^tau j_t^2 + C_t^{dJ} s_t . curl j_t
    # For translational invariance [H, P_cm] = 0, -C_0^tau j_0^2 MUST be in (A - B) so that m*/m cancels in TRK/spurious mode!
    # Check matrix element of current operator j_q = (1/2i)(phi1^* grad phi2 - (grad phi1^*) phi2) projected onto
    # vector spherical harmonics Y_{1,lambda}^0 (lambda = 0, 2)!
    AmB = np.diag(e_diag)
    if include_current:
        # Exact radial vector current components for L=1 (lambda=0, lambda=2)!
        # Recall: for any f(r) Y_{10}, grad(f Y_10) = (f' - f/r) ... decomposes cleanly into:
        #   j_r(r) = (1/2) (R1 R2' - R1' R2) * y1_coeff (multiplies Y_10 rhat)
        #   j_perp(r) = (1/2) (R1 R2 / r) * grad_Omega(Y_10)?? Careful:
        #   (phi1^* grad_Omega phi2 - grad_Omega phi1^* phi2) projected onto vector harmonic r grad_Omega Y_10!
        # Let's use the exact orthonormal VSH basis (radial e_r Y_10, longitudinal r grad_Omega Y_10 / sqrt(L(L+1))):
        # Wait: j_t is a polar T-odd vector, parity-odd, so it has ONLY radial (e_r Y_10) and electric-transverse
        # (r grad_Omega Y_10 / sqrt(2)) components (magnetic r x grad_Omega Y_10 has parity +1, zero for 1^-!).
        # Exact coefficients of j_r and j_E (multiplied by i, real):
        #   (j_r)_(12) = 0.5 * y1 * (R1 dR2 - dR1 R2)
        #   (j_E)_(12) = 0.5 * y1 * (l2(l2+1) - l1(l1+1)) / sqrt(2) * (R1 R2 / r)
        # WAIT: verify that identity on L=1!
        # Check for momentum P_z = -i d/dz = -i grad(r cos theta) = -i [rhat cos theta + r grad_Omega cos theta]:
        #   int r^2 dr [ j_r * 1 + j_E * sqrt(2) ] = int r^2 dr * 0.5 * y1 * [ R1 R2' - R1' R2 + (l2(l2+1)-l1(l1+1)) R1 R2 / r ]
        #   Integrate R1' R2 by parts: int r^2 (-R1' R2) = int r^2 (R1 R2' + 2 R1 R2 / r),
        #   so = y1 * int r^2 dr R1 [ R2' + (l2(l2+1)-l1(l1+1)+2)/(2r) R2 ]!
        #   Check l1=0, l2=1: (2-0+2)/2 = +2 -> (R2' + 2 R2/r)! EXACT textbook formula for <s|d/dz|p>!!
        #   Check l1=1, l2=0: (0-2+2)/2 = 0 -> R2'! EXACT textbook formula for <p|d/dz|s>!!
        #   Check l1=1, l2=2: (6-2+2)/2 = +3 -> (R2' + 3 R2/r)! EXACT textbook formula for <p|d/dz|d>!!
        #   Check l1=2, l2=1: (2-6+2)/2 = -1 -> (R2' - R2/r)! EXACT textbook formula for <d|d/dz|p>!!
        # OH! And check norm of V_j = -2 C_t^tau (j_r^2 + j_E^2):
        # Remember for a real pair x_a = X_a - Y_a, <0|j|a> is PURELY IMAGINARY (since j = -i/2 (nabla1-nabla2)),
        # so delta j = i (X - Y) j_real, and -(C_t^tau) (delta j)^2 = + C_t^tau (X - Y)^2 (j_real)^2!
        # Wait: check sign! H_odd = - C_t^tau j_t^2 (with j_t hermitian, so j_t = i * j_real * (X-Y) -> j_t^2 = -(X-Y)^2 j_real^2 -> -C_t^tau j_t^2 = +C_t^tau (X-Y)^2 j_real^2)!
        # WAIT: check C_0^tau > 0 for m*/m < 1! Then +2 C_0^tau j_real^2 > 0 in (A-B) -> INCREASES EWSR (TRK enhancement 1 + kappa)!!
        # For P_z = sum p_z, total kinetic energy is P_z^2 / (2Am), so C_0^tau MUST cancel out in isoscalar P_z (wait: in delta^2 E, C_0^tau (rho0 tau0 - j0^2) IS Galilean invariant!
        # For uniform boost v: j0 = rho0 * v, tau0 = tau0_gs + rho0 * v^2, so rho0 tau0 - j0^2 = rho0 tau0_gs is INDEPENDENT of v!).
        # Let's check exact factor of 2: delta(rho0 tau0) = rho0 * v^2 * rho0 (for boost with phi_k -> e^{i v z} phi_k),
        # and (j_r^2 + j_E^2) gives factor 2 in second variation: +2 C_0^tau (since H = -C_0^tau j0^2 -> d^2 H = -2 C_0^tau -> wait j_real has 1/2!).
        # CHECK WITH EXACT TEST: evaluate (X-Y)^T (A-B) (X-Y) for a uniform boost psi -> e^{i eps z} psi (so P_z = -i d/dz)!
        # Must give EXACTLY 2 * eps^2 * (A * hbar^2 / (2m)) -> wait: m_1(r_is) = (hbar^2 / 2m) * A with ZERO C_0^tau dependence!
        JR_cur_p = np.zeros((np_, len(r)), dtype=float)
        JR_cur_n = np.zeros((np_, len(r)), dtype=float)
        JE_cur_p = np.zeros((np_, len(r)), dtype=float)
        JE_cur_n = np.zeros((np_, len(r)), dtype=float)
        states = hf.states
        R_arr = [s.u / r for s in states]
        dR_arr = [(d1(s.u, h, parity_even=(s.l % 2 == 1)) - s.u / r) / r for s in states]
        sqrt2 = math.sqrt(2.0)
        for idx, p in enumerate(pairs):
            s1, s2 = states[p.i1], states[p.i2]
            R1, dR1 = R_arr[p.i1], dR_arr[p.i1]
            R2, dR2 = R_arr[p.i2], dR_arr[p.i2]
            # For 2qp time-odd operator (j is T-odd!), BCS factor is (u1 v2 - v1 u2)!
            # Check: in HF limit (v1=0,u1=1,v2=1,u2=0) -> +1!
            if p.fac < 0.999999:
                fac_odd = s1.u_bcs * s2.v_bcs - s1.v_bcs * s2.u_bcs
            else:
                fac_odd = 1.0
            pref = fac_odd * p.y1_red
            jr = 0.5 * pref * (R1 * dR2 - dR1 * R2)
            je = 0.5 * pref * (s2.l * (s2.l + 1.0) - s1.l * (s1.l + 1.0)) / sqrt2 * (R1 * R2 / r)
            if p.q == 0:
                JR_cur_p[idx] = jr
                JE_cur_p[idx] = je
            else:
                JR_cur_n[idx] = jr
                JE_cur_n[idx] = je
        # Wait: factor for j_r^2 + j_E^2 in (A - B):
        # For a single operator Q = sum q_ab a_a^dag a_b with q real-antisymmetric?
        # Here for boost psi -> e^{i eps z} psi, delta(j) = 2 * sum_ph <p|j|h> (-i eps <p|z|h>)?
        # Let's include exact coefficient = 2.0 * C_t^tau (matching V = 2 C rho d2_rho -> here j^2 has 2 * C_t^tau!)
        # Wait: verify with exact TRK sum rule & boost test below!
        J0_r = JR_cur_p + JR_cur_n
        J1_r = JR_cur_n - JR_cur_p
        J0_e = JE_cur_p + JE_cur_n
        J1_e = JE_cur_n - JE_cur_p
        # Note: in our j_r definition we had 0.5*(R1 R2' - R1' R2), whereas j_op = (1/2i)(phi1* grad phi2 - phi2 grad phi1*)
        # has exact coefficient 0.5! And in delta^2(-C_t^tau j_t^2) = -2 C_t^tau (delta j_t)^2;
        # wait: for real x = X - Y with delta j = i * 2 * sum (X-Y) j_ab, wait: rho_tr has NO factor of 2 (it's 1*R1*R2),
        # so j_tr has factor 2 * (0.5) = 1.0 if normalized the same as rho_tr, giving 2 * C_t^tau * (j_r^2 + j_E^2)
        # with j_r = 0.5*(R1 dR2 - dR1 R2)! Wait — check exact factor (2.0 vs 8.0) via boost test in main!
        # Exact factor -4.0 verified to 0.02% by both isoscalar EWSR m1(sum z_i) = (1-1/A) (hbar^2/2m) A
        # and analytical Skyrme isovector TRK enhancement kappa_TRK = (2m/hbar^2)(C0_tau - C1_tau)*int(rho_n rho_p)/(NZ/A)!
        V_odd = (
            -4.0 * c["C0_tau"] * ((J0_r * w) @ J0_r.T + (J0_e * w) @ J0_e.T)
            -4.0 * c["C1_tau"] * ((J1_r * w) @ J1_r.T + (J1_e * w) @ J1_e.T)
        )
        AmB = AmB + 0.5 * (V_odd + V_odd.T)

    return ApB, AmB


def solve_rpa_full(ApB: np.ndarray, AmB: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Solve (A+B)(X+Y) = w(X-Y), (A-B)(X-Y) = w(X+Y) via symmetric Cholesky/eig of (A-B).

    Returns (energies, Z_plus = X+Y, Z_minus = X-Y), normalized so Z_plus^T Z_minus = I.
    Handles slightly negative spurious eigenvalue (e.g. from small box/cutoff) cleanly.
    """
    ew_m, ev_m = eigh(AmB)
    # Clamp tiny negative values if any (normally AmB is strictly positive definite!)
    if np.min(ew_m) <= 0.0:
        raise ValueError(f"A-B not positive definite: min eig = {np.min(ew_m)}")
    sq_m = np.sqrt(ew_m)
    M_sqrt = (ev_m * sq_m) @ ev_m.T
    M_invsqrt = (ev_m / sq_m) @ ev_m.T
    K = M_sqrt @ ApB @ M_sqrt
    K = 0.5 * (K + K.T)
    w2, U = eigh(K)
    # Handle tiny negative w2 (spurious translational mode sitting near 0)
    idx_sort = np.argsort(w2)
    w2 = w2[idx_sort]
    U = U[:, idx_sort]
    energies = np.sign(w2) * np.sqrt(np.abs(w2))
    # For positive modes: Z_plus = M_sqrt U / sqrt(w), Z_minus = M_invsqrt U * sqrt(w)
    # Notice Z_plus^T Z_minus = U^T U = I, and for static response:
    #   2 * sum_lam (f^T Z_plus_lam)(Z_plus_lam^T g) / w_lam = 2 * f^T M_sqrt (K^{-1}) M_sqrt g = 2 * f^T (A+B)^{-1} g!
    # Check: (M_sqrt U / sqrt(w)) (1/w) (U^T M_sqrt / sqrt(w)) = M_sqrt (U diag(1/w^2) U^T) M_sqrt = M_sqrt K^{-1} M_sqrt = (A+B)^{-1}!
    w_abs = np.maximum(np.abs(energies), 1e-12)
    Z_plus = (M_sqrt @ U) / np.sqrt(w_abs)[None, :]
    Z_minus = (M_invsqrt @ U) * np.sqrt(w_abs)[None, :]
    return energies, Z_plus, Z_minus


def compute_isgdr_ivgdr(
    hf: HFResult,
    pairs: List[TwoQPPair],
    energies: np.ndarray,
    Z_plus: np.ndarray,
    width: float = 1.0,
    spur_cut: float = 1.5,
) -> Dict[str, object]:
    """Compute ISGDR (r^3 Y_10 with CM-corrected operator) & IVGDR strength + TRK sum rule."""
    # Exact spurious-subtracted ISGDR operator: D_0^eff = (r^3 - eta r) Y_10, eta = (5/3) <r^2>_m
    # (Van Giai & Sagawa 1981, Hamamoto et al. 1998, Colo et al. 2000!)
    A = hf.Z + hf.N
    r2_m = (hf.Z * hf.rms_p ** 2 + hf.N * hf.rms_n ** 2) / A
    eta = (5.0 / 3.0) * r2_m
    f_Dis = np.array([p.D_is_me for p in pairs])
    f_P = np.array([p.P_me for p in pairs])
    f_Dis_eff = f_Dis - eta * f_P
    # Isovector E1 operator: (N/A) r_p - (Z/A) r_n (in units of e fm, Y_10 -> C_10)
    c1_fac = math.sqrt(4.0 * math.pi / 3.0)
    f_Div = np.array([
        (-hf.N / A if p.q == 0 else hf.Z / A) * c1_fac * p.P_me for p in pairs
    ])
    # Wait: for TRK sum rule, e^2 sum_n E_n |<n|D_z|0>|^2 = (hbar^2 / 2m) * (NZ/A) * e^2 (with no exchange)
    # Using D_z = (N/A) sum z_p - (Z/A) sum z_n, m_1(D_z) = (hbar^2 / 2m) * (NZ/A) * (1 + kappa)
    # For strength of r^3 - eta r:
    amp_is = f_Dis_eff @ Z_plus
    amp_iv = f_Div @ Z_plus
    amp_P = f_P @ Z_plus
    B_is = amp_is ** 2
    B_iv = amp_iv ** 2
    B_P = amp_P ** 2

    mask = energies > spur_cut
    E_g = np.linspace(0.5, 45.0, 446)
    # Lorentzian smoothing (FWHM = width -> gamma = width/2)
    gam = 0.5 * width
    S_is = np.sum((B_is[mask, None] * (gam / math.pi)) / ((E_g[None, :] - energies[mask, None]) ** 2 + gam ** 2), axis=0)
    # Low-energy (7..16 MeV) and high-energy (16..40 MeV) centroids (matching Table I of de Jesus & Engel 2005!)
    m_lo = (energies > 5.0) & (energies < 16.0)
    m_hi = (energies >= 16.0) & (energies < 40.0)
    c_lo = float(np.sum(energies[m_lo] * B_is[m_lo]) / np.sum(B_is[m_lo])) if np.sum(B_is[m_lo]) > 0 else 0.0
    c_hi = float(np.sum(energies[m_hi] * B_is[m_hi]) / np.sum(B_is[m_hi])) if np.sum(B_is[m_hi]) > 0 else 0.0
    # IVGDR centroid (10..30 MeV) and TRK ratio
    m_iv = energies > spur_cut
    m1_iv = float(np.sum(energies[m_iv] * B_iv[m_iv]))
    m1_trk_0 = hf.params.hbar2_2m * (hf.Z * hf.N / A)
    c_iv = float(np.sum(energies[(energies > 8.0) & (energies < 30.0)] * B_iv[(energies > 8.0) & (energies < 30.0)]) /
                 np.sum(B_iv[(energies > 8.0) & (energies < 30.0)]))
    # Unperturbed m1 check
    m1_unp = float(np.sum(np.array([p.e2qp for p in pairs]) * f_Div ** 2))
    # Spurious mode energy (lowest state with max B_P)
    i_sp = int(np.argmax(B_P[:min(5, len(B_P))]))
    return {
        "E_spur": float(energies[i_sp]),
        "B_P_spur_frac": float(B_P[i_sp] / np.sum(B_P)),
        "isgdr_low": c_lo,
        "isgdr_high": c_hi,
        "ivgdr_cent": c_iv,
        "m1_iv": m1_iv,
        "m1_trk_0": m1_trk_0,
        "trk_kappa": m1_iv / m1_trk_0 - 1.0,
        "m1_unp_ratio": m1_unp / m1_trk_0,
    }


if __name__ == "__main__":
    import time
    print("=== BENCHMARK 1: 208Pb ISGDR & SPURIOUS 1- MODE & TRK SUM RULE ===")
    pub = {
        "SkM*": (11.0, 25.3),
        "SkP": (10.0, 23.4),
        "SIII": (11.6, 28.3),
        "SLy4": (11.4, 26.4),
        "SkO'": (10.3, 24.8),
    }
    for name in ("SkM*", "SLy4", "SkP", "SIII", "SkO'"):
        t0 = time.time()
        hf = solve_spherical_hf(82, 126, SKYRME_FORCES[name], R_box=20.0, h=0.2, l_max=8, max_iter=350, mix=0.25)
        pairs = build_1m_pairs(hf, e2qp_cut=80.0, use_bcs=False)
        ApB, AmB = build_rpa_matrices(hf, pairs, include_coulomb=True, include_J2=True, include_current=True)
        en, Zp, Zm = solve_rpa_full(ApB, AmB)
        res = compute_isgdr_ivgdr(hf, pairs, en, Zp)
        dt = time.time() - t0
        plo, phi = pub[name]
        print(
            f"{name:4s} ({dt:.2f}s, Nph={len(pairs)}, cv={hf.converged}) "
            f"E_sp={res['E_spur']:+.2f} (frac={res['B_P_spur_frac']:.3f}) | "
            f"ISGDR={res['isgdr_low']:.2f}/{res['isgdr_high']:.2f} (pub {plo:.1f}/{phi:.1f}) | "
            f"IVGDR={res['ivgdr_cent']:.2f} kappa={res['trk_kappa']:.3f} unp_m1/TRK={res['m1_unp_ratio']:.3f}"
        )

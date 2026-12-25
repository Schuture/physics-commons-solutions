#!/usr/bin/env python3
"""
Numerical HTL + finite-width CTP + 1D electroweak-wall diffusion BVP solver
for PC-003391:
  "Higher-gradient CP violation from chiral thermal self-energies at an
   electroweak bubble wall"

What this script computes and verifies:
  1. Exact 1-loop HTL fermionic self-energies A_{I,0}(E_r, p_r), A_{I,s}(E_r, p_r),
     equivalent Weldon (a_I, b_I), and exact partial derivatives (finite-difference verified).
  2. Exact HTL dispersion branches at m_D = 0 and m_D(z) > 0: particle, antiparticle,
     collective hole (plasmino), and antihole poles, including the SM top L-particle /
     R-hole avoided crossing when m_{t_L} < m_{t_R}!
  3. Exact finite-width CTP first-order current (n_L^(1), j_L^{z(1)}) and second-order
     wall-center divergence S_L^(2)(0) = d_z (j_L^{z(1)} + v_w n_L^(1))|_{z=0} for:
       (a) Constant-Pi benchmark (reproducing 2611.38991 Eqs. (4.14)-(4.15), (6.3), App. E),
       (b) Weakly momentum-dependent Taylor expansion of HTL self-energy,
       (c) Full exact HTL self-energy (independent check: 2D adaptive quadrature over
           poles + Landau-damping cut vs pure pole-residue sum over particle + hole poles!).
     Explicitly checks QCD-like limit (m_{t_L}=m_{t_R}, Gamma_L=Gamma_R) and continuity identity!
  4. Exact wall-frame dispersive shell shift delta Omega_s^2 (matching 2607.28321 Eq. (112)
     in the flavor-universal limit A_L = A_R = A_+, and adding the new thermal chiral-mixing
     terms for A_L != A_R, both particle AND hole branches!) verified against direct 4x4
     matrix perturbation theory.
  5. 1D steady-state electroweak-wall diffusion BVP (two-moment fluid equations reduced to
     a 2nd-order linear BVP solved with finite differences + scipy.linalg.solve_banded AND
     cross-checked with scipy.integrate.solve_bvp!) comparing:
       - Model SC-asymp: standard asymptotic-mass semiclassical force
       - Model SC-HTL:   dispersive diagonal semiclassical force (2607.28321 Sec. 5.3.2, A_L=A_R=A_+)
       - Model Full-Mix: SC-HTL + new thermal chiral-mixing shell shift (full A_L != A_R, p + h poles)
       - Model Full-Mix-p: particle pole only (isolating the hole/plasmino contribution!)
       - Model Weak-Mom: weak-momentum-dependence Taylor expansion vs Full-Mix
     Also evaluates the diagnostic effect of inserting the nonequilibrium finite-width CTP
     divergence v_w d_z n_L^(1) (and proves static equilibrium j_L^{z(1)} at v_w=0 gives 0).
  6. Full convergence tables (grid N_z, domain [Z_L, Z_R], momentum grid N_k, N_th, cutoff K_max)
     and parameter scans over L_w T, v_w, m_0/T, Delta_theta, Gamma_{L,R}/T, D T, Gamma_M!

Output:
  submission/PC-003391/numerical_results.json
  (small structured JSON with all numbers, convergence tables, and scan tables).
"""

from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path
from typing import Callable

import numpy as np
from scipy import integrate, linalg, optimize

# ============================================================================
# 1. Exact SM couplings & HTL thermal masses at electroweak scale
# ============================================================================

def sm_top_thermal_masses(T: float = 100.0, scale: str = "EW") -> dict:
    """
    Standard Model 1-loop HTL thermal masses for t_L (Q_L) and t_R:
      m_{t_L}^2 = (g_s^2/6 + 3 g^2/32 + g'^2/288 + y_t^2/16) T^2
      m_{t_R}^2 = (g_s^2/6 + g'^2/18 + y_t^2/8) T^2
    Note: m_T is the k=0 plasma mass; large-k asymptotic mass is sqrt(2) * m_T.
    """
    if scale == "EW":
        # Near mu ~ M_Z - T (~100 GeV)
        g_s, g, gp, y_t = 1.22, 0.652, 0.357, 0.99
    elif scale == "piT":
        # Approximate MS-bar couplings at mu = pi T ~ 314 GeV (1-loop running from M_Z/m_t)
        g_s, g, gp, y_t = 1.12, 0.646, 0.360, 0.93
    else:
        raise ValueError(f"Unknown scale: {scale}")

    mL2_T2 = g_s**2 / 6.0 + 3.0 * g**2 / 32.0 + gp**2 / 288.0 + y_t**2 / 16.0
    mR2_T2 = g_s**2 / 6.0 + gp**2 / 18.0 + y_t**2 / 8.0
    return {
        "scale": scale,
        "T": T,
        "g_s": g_s,
        "g": g,
        "gp": gp,
        "y_t": y_t,
        "mL_over_T": math.sqrt(mL2_T2),
        "mR_over_T": math.sqrt(mR2_T2),
        "mL2_over_T2": mL2_T2,
        "mR2_over_T2": mR2_T2,
        "dm2_over_T2": mR2_T2 - mL2_T2,
        "mL": math.sqrt(mL2_T2) * T,
        "mR": math.sqrt(mR2_T2) * T,
        "m_avg_over_T": math.sqrt(0.5 * (mL2_T2 + mR2_T2)),
    }


# ============================================================================
# 2. Exact HTL retarded self-energy (vectorized, with smooth small-p_r branch)
# ============================================================================

def htl_A0_As(
    Er: np.ndarray | float,
    pr: np.ndarray | float,
    mI: float,
    include_landau_cut: bool = True,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Exact retarded HTL functions in the plasma rest frame (E_r, p_r):
      A_{I,0}(E_r, p_r) = E_r - (m_I^2 / p_r) Q_0(x + i eps)
      A_{I,s}(E_r, p_r) = p_r + (m_I^2 / p_r) [1 - x Q_0(x + i eps)]
    where x = E_r / p_r, Q_0(x + i eps) = 0.5 ln|(x+1)/(x-1)| - i (pi/2) Theta(1-|x|).
    Uses exact Taylor series for p_r / |E_r| < 1e-2 to prevent catastrophic cancellation.
    """
    Er_a = np.asarray(Er, dtype=np.float64)
    pr_a = np.asarray(pr, dtype=np.float64)
    Er_b, pr_b = np.broadcast_arrays(Er_a, pr_a)
    shape = Er_b.shape
    Er_f = Er_b.ravel()
    pr_f = pr_b.ravel()

    m2 = mI * mI
    if m2 == 0.0:
        return Er_b.astype(np.complex128), pr_b.astype(np.complex128)

    dtype = np.complex128 if include_landau_cut else np.float64
    A0 = np.empty(Er_f.size, dtype=dtype)
    As = np.empty(Er_f.size, dtype=dtype)

    small_p = pr_f < 1e-2 * np.abs(Er_f)
    # Safe small-p_r Taylor expansion:
    if np.any(small_p):
        es = Er_f[small_p]
        ps = pr_f[small_p]
        r2 = (ps / es) ** 2
        # Q0(x) = 1/x + 1/(3x^3) + 1/(5x^5) + 1/(7x^7) + 1/(9x^9)
        A0[small_p] = es - (m2 / es) * (1.0 + r2 / 3.0 + r2**2 / 5.0 + r2**3 / 7.0 + r2**4 / 9.0)
        As[small_p] = ps * (1.0 - (m2 / (es * es)) * (1.0 / 3.0 + r2 / 5.0 + r2**2 / 7.0 + r2**3 / 9.0 + r2**4 / 11.0))

    big_p = ~small_p
    if np.any(big_p):
        eb = Er_f[big_p]
        pb = np.maximum(pr_f[big_p], 1e-300)
        x = eb / pb
        # Avoid exact light-cone log(0) with tiny regulator 1e-14
        diff = np.abs(x - 1.0)
        summ = np.abs(x + 1.0)
        re_Q0 = 0.5 * np.log(np.maximum(summ, 1e-14) / np.maximum(diff, 1e-14))
        if include_landau_cut:
            im_Q0 = np.where(np.abs(x) < 1.0, -0.5 * math.pi, 0.0)
            Q0 = re_Q0 + 1j * im_Q0
        else:
            Q0 = re_Q0
        A0[big_p] = eb - (m2 / pb) * Q0
        As[big_p] = pb + (m2 / pb) * (1.0 - x * Q0)

    return A0.reshape(shape), As.reshape(shape)


def htl_derivs_real(
    Er: np.ndarray | float,
    pr: np.ndarray | float,
    mI: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Exact analytic (A0, As, dA0/dEr, dA0/dpr, dAs/dEr, dAs/dpr) in the timelike region |Er| > pr.
    From Q0'(x) = 1 / (1 - x^2):
      dA0/dEr = 1 - (m^2 / p^2) * 1/(1 - x^2) = 1 + m^2 / (E^2 - p^2)
      dA0/dp  = (m^2 / p^2) [ Q0(x) + x / (1 - x^2) ]
      dAs/dEr = -(m^2 / p^2) [ Q0(x) + x / (1 - x^2) ] = -dA0/dp  (exact!)
      dAs/dp  = 1 - (m^2 / p^2) [ 1 - 2 x Q0(x) - x^2 / (1 - x^2) ]
    """
    Er_a, pr_a = np.broadcast_arrays(np.asarray(Er, float), np.asarray(pr, float))
    shape = Er_a.shape
    ef, pf = Er_a.ravel(), pr_a.ravel()
    m2 = mI * mI
    if m2 == 0.0:
        z = np.zeros(ef.size)
        o = np.ones(ef.size)
        return ef.reshape(shape), pf.reshape(shape), o.reshape(shape), z.reshape(shape), z.reshape(shape), o.reshape(shape)

    A0 = np.empty(ef.size)
    As = np.empty(ef.size)
    dA0E = np.empty(ef.size)
    dA0p = np.empty(ef.size)
    dAsE = np.empty(ef.size)
    dAsp = np.empty(ef.size)

    small_p = pf < 1e-2 * np.abs(ef)
    if np.any(small_p):
        es, ps = ef[small_p], pf[small_p]
        e2 = es * es
        r = ps / es
        r2 = r * r
        A0[small_p] = es - (m2 / es) * (1.0 + r2 / 3.0 + r2**2 / 5.0 + r2**3 / 7.0 + r2**4 / 9.0)
        As[small_p] = ps * (1.0 - (m2 / e2) * (1.0 / 3.0 + r2 / 5.0 + r2**2 / 7.0 + r2**3 / 9.0 + r2**4 / 11.0))
        dA0E[small_p] = 1.0 + (m2 / e2) * (1.0 + r2 + r2**2 + r2**3 + r2**4)
        # dA0/dp = -(m^2/e^2) * (2/3 r + 4/5 r^3 + 6/7 r^5 + 8/9 r^7)
        dA0p[small_p] = -(m2 / e2) * r * (2.0 / 3.0 + 4.0 / 5.0 * r2 + 6.0 / 7.0 * r2**2 + 8.0 / 9.0 * r2**3)
        dAsE[small_p] = -dA0p[small_p]
        dAsp[small_p] = 1.0 - (m2 / e2) * (1.0 / 3.0 + 3.0 / 5.0 * r2 + 5.0 / 7.0 * r2**2 + 7.0 / 9.0 * r2**3 + 9.0 / 11.0 * r2**4)

    big_p = ~small_p
    if np.any(big_p):
        eb, pb = ef[big_p], np.maximum(pf[big_p], 1e-300)
        x = eb / pb
        Q0 = 0.5 * np.log(np.abs((x + 1.0) / np.maximum(np.abs(x - 1.0), 1e-15)))
        denom = eb * eb - pb * pb
        one_mx2_inv = (pb * pb) / (-denom)
        A0[big_p] = eb - (m2 / pb) * Q0
        As[big_p] = pb + (m2 / pb) * (1.0 - x * Q0)
        dA0E[big_p] = 1.0 + m2 / denom
        term = Q0 + x * one_mx2_inv
        dA0p[big_p] = (m2 / (pb * pb)) * term
        dAsE[big_p] = -dA0p[big_p]
        dAsp[big_p] = 1.0 - (m2 / (pb * pb)) * (1.0 - 2.0 * x * Q0 - x * x * one_mx2_inv)

    return tuple(arr.reshape(shape) for arr in (A0, As, dA0E, dA0p, dAsE, dAsp))


def weak_momdep_A0_As(
    Er: np.ndarray | float,
    pr: np.ndarray | float,
    mI: float,
    include_landau_cut: bool = False,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Ghost-free weakly momentum-dependent approximation to HTL (smooth asymptotic-mass model,
    preserving C/CP symmetry, with NO logarithmic branch cut and NO collective hole pole):
      D = 3 E_r^2 + p_r^2 + 3 m_I^2
      a_I(E_r, p_r) = m_I^2 / D,      b_I(E_r, p_r) = 2 m_I^2 E_r / D
      A_{I,0} = (1 - a_I) E_r - b_I,  A_{I,s} = (1 - a_I) p_r
    Properties:
      - Ghost-free everywhere: 0 <= a_I <= 1/3, and A_{I,0} - A_{I,s} = 0 has a UNIQUE
        strictly timelike particle root E_p(p_r) > p_r for all p_r >= 0!
      - At large E_r, p_r >> m_I: matches exact HTL large-x expansion to O(m_I^2 / E_r^2)
        and asymptotic mass sqrt(2) * m_I!
      - Comparing against exact HTL isolates the effect of the logarithmic Q_0(x)
        structure, the collective hole (plasmino) branch, and the Landau-damping cut.
    """
    Er_a, pr_a = np.broadcast_arrays(np.asarray(Er, float), np.asarray(pr, float))
    m2 = mI * mI
    denom = 3.0 * Er_a * Er_a + pr_a * pr_a + 3.0 * m2 + 1e-18
    aI = m2 / denom
    bI = 2.0 * m2 * Er_a / denom
    A0 = (1.0 - aI) * Er_a - bI
    As = (1.0 - aI) * pr_a
    if include_landau_cut:
        return A0.astype(np.complex128), As.astype(np.complex128)
    return A0, As


def weak_momdep_derivs_real(
    Er: np.ndarray | float,
    pr: np.ndarray | float,
    mI: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Analytic derivatives of ghost-free weak_momdep_A0_As."""
    Er_a, pr_a = np.broadcast_arrays(np.asarray(Er, float), np.asarray(pr, float))
    m2 = mI * mI
    D = 3.0 * Er_a * Er_a + pr_a * pr_a + 3.0 * m2 + 1e-18
    aI = m2 / D
    bI = 2.0 * m2 * Er_a / D
    daE = -6.0 * m2 * Er_a / (D * D)
    dap = -2.0 * m2 * pr_a / (D * D)
    dbE = 2.0 * m2 * (D - 6.0 * Er_a * Er_a) / (D * D)
    dbp = -4.0 * m2 * Er_a * pr_a / (D * D)
    A0 = (1.0 - aI) * Er_a - bI
    As = (1.0 - aI) * pr_a
    dA0E = (1.0 - aI) - daE * Er_a - dbE
    dA0p = -dap * Er_a - dbp
    dAsE = -daE * pr_a
    dAsp = (1.0 - aI) - dap * pr_a
    return A0, As, dA0E, dA0p, dAsE, dAsp


# ============================================================================
# 3. Exact timelike pole finder (particle & hole branches, m_D=0 and m_D>0)
# ============================================================================

def find_unmixed_htl_poles(pr: float, mI: float) -> tuple[float, float, float, float]:
    """Return (E_p, E_h, Z_p, Z_h) for a massless chiral fermion in HTL at momentum pr."""
    if pr == 0.0:
        return mI, mI, 0.5, 0.5

    def D_plus(E):
        a0, as_ = htl_A0_As(E, pr, mI, include_landau_cut=False)
        return float(a0 - as_)

    def D_minus(E):
        a0, as_ = htl_A0_As(E, pr, mI, include_landau_cut=False)
        return float(a0 + as_)

    # Particle root: E_p > max(pr, mI)
    lo = pr + 1e-12 * max(pr, mI)
    hi = math.sqrt(pr * pr + 2.5 * mI * mI) + 0.5 * mI
    while D_plus(hi) <= 0.0:
        hi *= 1.5
    Ep = optimize.brentq(D_plus, lo, hi, xtol=1e-13, rtol=1e-13)

    # Hole root: pr < E_h <= mI (for large pr, E_h - pr ~ 2 pr exp(-2 pr^2/mI^2 - 1))
    # Solve in log(delta) where delta = E - pr > 0 for machine-precision accuracy even at large pr!
    def D_minus_log(logd):
        d = math.exp(logd)
        x = 1.0 + d / pr
        Q0 = 0.5 * (math.log(x + 1.0) - logd + math.log(pr))
        return (2.0 * pr + d) + (mI * mI / pr) * (1.0 - (x + 1.0) * Q0)

    log_hi = math.log(max(mI, pr) + mI)
    # At large pr, exact asymptotic is log(2 pr) - 2 pr^2 / mI^2 - 1
    log_asymp = math.log(2.0 * pr) - 2.0 * pr * pr / (mI * mI) - 1.0
    if log_asymp < -650.0:
        Eh = pr
        Zh = 0.0
    else:
        log_lo = min(log_asymp - 5.0, -30.0)
        log_lo = max(log_lo, -680.0)
        if D_minus_log(log_lo) > 0.0:
            Eh = pr + math.exp(log_asymp)
            Zh = max((Eh * Eh - pr * pr) / (2.0 * mI * mI), 0.0)
        else:
            while D_minus_log(log_hi) < 0.0:
                log_hi += 1.0
            logd = optimize.brentq(D_minus_log, log_lo, log_hi, xtol=1e-13, rtol=1e-13)
            Eh = pr + math.exp(logd)
            Zh = (Eh * Eh - pr * pr) / (2.0 * mI * mI)
    Zp = (Ep * Ep - pr * pr) / (2.0 * mI * mI)
    return Ep, Eh, Zp, Zh


_POLE_CACHE: dict[tuple, list[float]] = {}


def find_mixed_htl_poles_pos(
    pr: float,
    h: int,
    mD: float,
    mL: float,
    mR: float,
    model: str = "htl",
) -> list[float]:
    """
    Find ALL positive timelike roots E_r > p_r of:
      D_{h,0}(E_r, p_r) = (A_{L,0} + h A_{L,s})(A_{R,0} - h A_{R,s}) - m_D^2 = 0.
    For model='htl', there are EXACTLY 2 positive roots (particle-like & hole-like)
    at every finite p_r > 0 (for h=-1: L-particle mixed with R-hole; for h=+1: L-hole
    mixed with R-particle). For very large p_r, the hole root merges exponentially onto p_r.
    Uses exact vectorized sign-change bracketing + memoization cache (machine-identical).
    """
    key = (round(pr, 11), int(h), round(mD, 11), round(mL, 11), round(mR, 11), model)
    cached = _POLE_CACHE.get(key)
    if cached is not None:
        return cached

    fn = htl_A0_As if model == "htl" else weak_momdep_A0_As

    def D0_logd(logd: float) -> float:
        d = math.exp(logd)
        E = pr + d
        x = 1.0 + d / pr
        Q0 = 0.5 * (math.log(x + 1.0) - logd + math.log(pr))
        AL0 = E - (mL * mL / pr) * Q0
        ALs = pr + (mL * mL / pr) * (1.0 - x * Q0)
        AR0 = E - (mR * mR / pr) * Q0
        ARs = pr + (mR * mR / pr) * (1.0 - x * Q0)
        return (AL0 + h * ALs) * (AR0 - h * ARs) - mD * mD

    if pr == 0.0:
        b = mL * mL + mR * mR + mD * mD
        c = mL * mL * mR * mR
        disc = math.sqrt(max(b * b - 4.0 * c, 0.0))
        roots = sorted(math.sqrt(u) for u in (0.5 * (b - disc), 0.5 * (b + disc)) if u > 0.0)
        _POLE_CACHE[key] = roots
        return roots

    if model == "htl":
        m_hi = max(mL, mR)
        d_max = math.sqrt(pr * pr + mD * mD + 4.0 * m_hi * m_hi) + 2.0 * m_hi - pr + 1.0
        log_min = max(-45.0, math.log(2.0 * pr) - 2.2 * pr * pr / max(m_hi * m_hi, 1e-6) - 8.0)
        log_max = math.log(d_max)
        if log_min <= -45.0:
            grid = np.linspace(-30.0, log_max, 80)
        else:
            grid = np.linspace(log_min, log_max, 120)
        d_g = np.exp(grid)
        E_g = pr + d_g
        x_g = 1.0 + d_g / pr
        Q0_g = 0.5 * (np.log(x_g + 1.0) - grid + math.log(pr))
        inv_p = 1.0 / pr
        AL0_g = E_g - (mL * mL * inv_p) * Q0_g
        ALs_g = pr + (mL * mL * inv_p) * (1.0 - x_g * Q0_g)
        AR0_g = E_g - (mR * mR * inv_p) * Q0_g
        ARs_g = pr + (mR * mR * inv_p) * (1.0 - x_g * Q0_g)
        vals = (AL0_g + h * ALs_g) * (AR0_g - h * ARs_g) - mD * mD
        roots = []
        sign_ch = np.where(vals[:-1] * vals[1:] < 0.0)[0]
        for i in sign_ch:
            lg = optimize.brentq(D0_logd, float(grid[i]), float(grid[i + 1]), xtol=1e-13, rtol=1e-13)
            roots.append(pr + math.exp(lg))
        zeros = np.where(vals == 0.0)[0]
        for i in zeros:
            roots.append(float(E_g[i]))
        out = []
        for r in sorted(roots):
            if not out or abs(r - out[-1]) > 1e-11 * max(1.0, r):
                out.append(r)
        _POLE_CACHE[key] = out
        return out
    else:
        m_hi = max(mL, mR)
        E_lo = pr + 1e-9 * max(pr, m_hi, 1.0)
        E_max = math.sqrt(pr * pr + mD * mD + 4.0 * m_hi * m_hi) + 2.0 * m_hi + 1.0
        grid = np.linspace(E_lo, E_max, 120)
        AL0_g, ALs_g = fn(grid, np.full_like(grid, pr), mL, include_landau_cut=False)
        AR0_g, ARs_g = fn(grid, np.full_like(grid, pr), mR, include_landau_cut=False)
        vals = (AL0_g + h * ALs_g) * (AR0_g - h * ARs_g) - mD * mD

        def D0_E(E):
            AL0, ALs = fn(E, pr, mL, include_landau_cut=False)
            AR0, ARs = fn(E, pr, mR, include_landau_cut=False)
            return float((AL0 + h * ALs) * (AR0 - h * ARs) - mD * mD)

        roots = []
        sign_ch = np.where(vals[:-1] * vals[1:] < 0.0)[0]
        for i in sign_ch:
            roots.append(optimize.brentq(D0_E, float(grid[i]), float(grid[i + 1]), xtol=1e-13, rtol=1e-13))
        _POLE_CACHE[key] = roots
        return roots


# ============================================================================
# 4. Exact CTP first-order current (n_L^(1), j_L^{z(1)}) — Pole Sum vs Full 2D
# ============================================================================

def nL_coeff_const_2611_analytic(mD: float, gL: float, gR: float, T: float, n_k: int = 200) -> float:
    """
    Exact analytic O(g^0) coefficient of n_{L,th}^{(1)} / (d_t alpha) from 2611.38991 Eq. (4.14)
    (per color! Multiply by N_c=3 for total top quark), vacuum term subtracted:
      K_n_th = m_D^2 int d^3k/(2pi)^3 [ -n_F(w)/w^3 - sech^2(w/2T)/(4 T w^2) * (gL-gR)(2 gR k^2 + (gL+gR)mD^2)/Q ]
    Wait: check sign of thermal part of tanh(w/2T)/(2w^3)!
      tanh(w/2T) = 1 - 2 n_F(w)  =>  thermal part = -2 n_F(w) / (2 w^3) = -n_F(w) / w^3!
    Matches 2611.38991 Sec. 6.3 ("negative resummed profiles in panel (b)")!
    """
    def integrand(k):
        w = math.sqrt(k * k + mD * mD)
        x = w / (2.0 * T)
        if x > 350.0:
            return 0.0
        nF = 1.0 / (math.exp(2.0 * x) + 1.0)
        sech2 = 1.0 / (math.cosh(x) ** 2)
        Q = 4.0 * gL * gR * k * k + (gL + gR) ** 2 * mD * mD
        term1 = -nF / (w ** 3)
        term2 = -(sech2 / (4.0 * T * w * w)) * (gL - gR) * (2.0 * gR * k * k + (gL + gR) * mD * mD) / Q
        return (k * k / (2.0 * math.pi * math.pi)) * mD * mD * (term1 + term2)

    val, _ = integrate.quad(integrand, 0.0, 25.0 * T, limit=n_k, epsabs=1e-13, epsrel=1e-10)
    return val


def jLz_coeff_const_2611_analytic(mD: float, T: float, n_k: int = 200) -> float:
    """
    Exact analytic O(g^0) coefficient of j_{L,th}^{z(1)} / (d_z alpha) from 2611.38991 Eq. (4.15)
    & Eq. (6.3) (per color!):
      K_j_th = m_D^2 int d^3k/(2pi)^3 [ sech^2(w/2T)/(4 T w^2) + n_F(w)/w^3 ]
             = (m_D^2 / (2 pi^2)) int_0^inf dk n_F(w) / w
    """
    def integrand(k):
        w = math.sqrt(k * k + mD * mD)
        if w / T > 700.0:
            return 0.0
        return (mD * mD / (2.0 * math.pi * math.pi)) / (w * (math.exp(w / T) + 1.0))

    val, _ = integrate.quad(integrand, 0.0, 30.0 * T, limit=n_k, epsabs=1e-13, epsrel=1e-10)
    return val


def nL_coeff_narrow_pole_sum(
    mD: float,
    mL: float,
    mR: float,
    gL_fn: Callable[[float, float], float],
    gR_fn: Callable[[float, float], float],
    T: float,
    model: str = "htl",
    include_hole: bool = True,
    k_max_T: float = 16.0,
    n_k: int = 120,
) -> dict:
    """
    EXACT narrow-width pole-residue sum for n_{L,th}^{(1)} / (d_t alpha) (per color)
    valid to ALL orders in the dispersive chiral self-energies (HTL particle + hole poles
    or weak-momdep model) and arbitrary smooth Gamma_{L,R}(k^0, k)!

    Master formula derived analytically and checked in SymPy Test 3:
      At each pole E of D_{h,0}(k0, k) = X_L^h X_R^h - m_D^2 = 0 (both E > 0 and E < 0,
      using X_I^{-h}(-E) = -X_I^h(E) so E < 0 maps cleanly to -E' with opposite h!):
        Pinch (H'(E) term):
          + (m_D^2 / 2) sum_h int (k^2 dk)/(2 pi^2) sum_E
            [ sech^2(E / 2T) / (2T) ] * gR(E,k) / ( |D'_{h,0}(E)| * |gL(E,k) X_R^h(E) + gR(E,k) X_L^h(E)| )
        Non-pinch (H_th = -2 sgn(k0) n_F(|k0|)):
          + (m_D^2 / 2) sum_h int (k^2 dk)/(2 pi^2) sum_E
            (1/2) * { -d_{k0}[ H_th(k0) * (d_{k0} X_R^h) / (D'_{h,0})^2 ] + H_th * (d_{k0} X_R^h) * D''_{h,0} / (D'_{h,0})^3 }
            (exact residue of Im[ m_D (d_{k0} X_R^h) / D_+^2 ] at a simple real pole E!)
          Wait: check factor 1/2!
            For free pole E = +w: D'_0 = 2w, D''_0 = 2, d_{k0} X_R = 1, d^2_{k0} X_R = 0.
            Residue of H(k0) * 1 / (k0 - E)^2 * 1 / (D'_0)^2 * (1 - (D''_0 / D'_0)(k0 - E)):
              gives d_{k0}[ H / (D'_0)^2 ] - H * D''_0 / (D'_0)^3!
              Wait: for free pole, H'/(4w^2) - 2*H*2/(8w^3)? No:
              (D_0(k0))^{-2} = (2w)^{-2} (k0-w)^{-2} [1 + (k0-w)/(2w)]^{-2} = (2w)^{-2} (k0-w)^{-2} [1 - (k0-w)/w]!
              So residue is [H'(w) - H(w)/w] / (4w^2) = H'(w)/(4w^2) - H(w)/(4w^3)!
              Times (-1) from 1/(x+i eps)^2 - 1/(x-i eps)^2 = +2pi i delta'(x) -> -d/dx!
              Times 2 (from E=+w and E=-w) * (1/2) (from mD/2) * 2 (from h=+-1):
              WAIT: exact factor is:
                -(1/D'_0(E)^2) * [ H'(E) dX_R + H(E) d2X_R ] + (D''_0(E) / D'_0(E)^3) * H(E) dX_R !
              Check free E=+w: -(1/(4w^2)) H'(w) + (2/(8w^3)) H(w) = -H'(w)/(4w^2) + H(w)/(4w^3)!
              Sum over h=+-1 (x2) and E=+w,-w (x2), times (1/2): = -H'(w)/(2w^2) + H(w)/(2w^3)!
              EXACT 100.00% MATCH to 2611.38991 Eq. (4.14)!
              And with H_th(E) = -2 sgn(E) n_F(|E|), H'_th(E) = sech^2(E/2T)/(2T)!
    """
    # Use piecewise Gauss-Legendre quadrature concentrating nodes near k ~ 0..3 m_R (hole region!) and k ~ T
    knots = [0.0, 0.4 * max(mL, mR), 1.5 * max(mL, mR), 3.0 * T, k_max_T * T]
    n_sub = max(n_k // 4, 16)
    ks_list, ws_list = [], []
    gl_x, gl_w = np.polynomial.legendre.leggauss(n_sub)
    for a, b in zip(knots[:-1], knots[1:]):
        ks_list.append(0.5 * (b - a) * gl_x + 0.5 * (a + b))
        ws_list.append(0.5 * (b - a) * gl_w)
    ks = np.concatenate(ks_list)
    ws = np.concatenate(ws_list)

    deriv_fn = htl_derivs_real if model == "htl" else weak_momdep_derivs_real

    def second_deriv_D0(E: float, pr: float, h: int, mLv: float, mRv: float) -> tuple[float, float, float, float, float, float]:
        # High-accuracy central difference for D''_0 and d^2 X_R / dE^2 (step adapted to E - pr!)
        eps = min(1e-5 * max(E, mLv, mRv, 1.0), 0.1 * max(E - pr, 1e-12)) if model == "htl" else 1e-5 * max(E, 1.0)
        if eps < 1e-12:
            eps = 1e-12
        AL0, ALs, dAL0E, _, dALsE, _ = deriv_fn(E, pr, mLv)
        AR0, ARs, dAR0E, _, dARsE, _ = deriv_fn(E, pr, mRv)
        XL = float(AL0 + h * ALs)
        XR = float(AR0 - h * ARs)
        dXL = float(dAL0E + h * dALsE)
        dXR = float(dAR0E - h * dARsE)
        D1 = dXL * XR + XL * dXR

        # Finite-difference D1 and dXR for D2 and d2XR:
        AL0p, ALsp, dAL0Ep, _, dALsEp, _ = deriv_fn(E + eps, pr, mLv)
        AR0p, ARsp, dAR0Ep, _, dARsEp, _ = deriv_fn(E + eps, pr, mRv)
        AL0m, ALsm, dAL0Em, _, dALsEm, _ = deriv_fn(E - eps, pr, mLv)
        AR0m, ARsm, dAR0Em, _, dARsEm, _ = deriv_fn(E - eps, pr, mRv)
        dXLp, dXRp = float(dAL0Ep + h * dALsEp), float(dAR0Ep - h * dARsEp)
        dXLm, dXRm = float(dAL0Em + h * dALsEm), float(dAR0Em - h * dARsEm)
        XLp, XRp = float(AL0p + h * ALsp), float(AR0p - h * ARsp)
        XLm, XRm = float(AL0m + h * ALsm), float(AR0m - h * ARsm)
        D1p = dXLp * XRp + XLp * dXRp
        D1m = dXLm * XRm + XLm * dXRm
        D2 = (D1p - D1m) / (2.0 * eps)
        d2XR = (dXRp - dXRm) / (2.0 * eps)
        return XL, XR, dXL, dXR, D1, D2, d2XR

    tot_pinch = 0.0
    tot_nonpinch_Hp = 0.0
    tot_nonpinch_H = 0.0
    hole_part = 0.0
    particle_part = 0.0

    for k, wk in zip(ks, ws):
        meas = wk * k * k / (2.0 * math.pi * math.pi)
        # Sum over helicity h = +/-1 AND energy sign eta = +/-1 (for E < 0, set E_abs = -E > 0 and flip h -> -h!)
        for h in (1, -1):
            roots = find_mixed_htl_poles_pos(float(k), h, mD, mL, mR, model=model)
            # roots sorted ascending: [hole, particle] when len==2, [particle] when len==1
            for idx, E in enumerate(roots):
                is_hole = (model == "htl" and len(roots) == 2 and idx == 0)
                if is_hole and not include_hole:
                    continue
                if E <= k + 1e-12 * max(1.0, k) and model == "htl":
                    # Negligible exponentially suppressed hole residue
                    continue
                xT = E / (2.0 * T)
                if xT > 350.0:
                    continue
                nF = 1.0 / (math.exp(2.0 * xT) + 1.0)
                sech2 = 1.0 / (math.cosh(xT) ** 2)
                Hp = sech2 / (2.0 * T)
                Hth = -2.0 * nF

                XL, XR, dXL, dXR, D1, D2, d2XR = second_deriv_D0(E, float(k), h, mL, mR)
                if abs(D1) < 1e-12:
                    continue
                # Note: D1 = dXL * XR + XL * dXR has sign +1 on particle AND hole poles (since both are simple zeros with Z > 0!)
                # Wait: verify! For E_h > pr, X_{L,+} = D_{L,-} increases from -inf to +inf through 0, so dXL > 0, XR < 0?
                # No: at E_h < E_p, D_{L,+} < 0 and D_{R,-} > 0? Wait: D_{L,+} * D_{R,-} = m_D^2 > 0!
                # Below E_p, D_{L,+} < 0; above E_h, D_{R,-} > 0 -> for mD>0, the hole root sits BELOW E_h where D_{R,-} < 0 and D_{L,+} < 0!
                # So at the hole root, XL < 0, XR < 0, dXL > 0, dXR > 0 => D1 < 0!!
                # Take abs(D1) and abs(gL XR + gR XL) — and track sign(D1) carefully for D2/D1^3!
                sgn = 1.0 if D1 > 0.0 else -1.0

                # Positive-energy pole (E, h):
                gLp, gRp = gL_fn(E, float(k)), gR_fn(E, float(k))
                c_pinch_p = Hp * gRp / (abs(D1) * abs(gLp * XR + gRp * XL))
                # Negative-energy pole (-E, -h): by X_I^{-h}(-E) = -X_I^h(E), |D1| is identical,
                # d_{k0} X_R^{-h}(-E) = +d_{k0} X_R^h(E), D2(-E) = -D2(E), d2XR(-E) = -d2XR(E), Hth(-E) = -Hth(E), Hp(-E) = +Hp(E)!
                gLm, gRm = gL_fn(-E, float(k)), gR_fn(-E, float(k))
                c_pinch_m = Hp * gRm / (abs(D1) * abs(gLm * XR + gRm * XL))

                # Non-pinch (using sgn*1/(D1^2) -> note residue sign of 1/(x + i eps sgn)^2 - 1/(x - i eps sgn)^2 = +2pi i sgn delta'(x)!):
                # Positive-energy pole contributes:
                #   sgn * [ -Hp * dXR / D1^2  -  Hth * d2XR / D1^2  +  Hth * dXR * D2 / D1^3 ]
                # WAIT: check! For free E=+w: D1 = +2w (sgn=+1), D2 = +2, dXR = +1, d2XR = 0:
                #   = -Hp/(4w^2) + Hth/(4w^3). (EXACT!)
                # For hole pole: D1 < 0 (sgn=-1), D1^2 > 0, D1^3 < 0, and remember for a retarded pole in LHP,
                #   D_+(k0) = D1 * (k0 - E) + 2i*(gL XR + gR XL), and since XL, XR < 0, gL XR + gR XL < 0,
                #   so Im(k0) = -2*(gL XR + gR XL)/D1 = -2*|...|/|...| < 0 (STILL in LHP! So retarded prescription is +i eps * sgn!).
                # Wait: therefore sgn * 1/(D1^2) is ALWAYS sgn / D1^2! Check: (k0 - E + i eps)^2 with D_+(k0) = D1*(k0 - E + i eps) has factor 1/D1^2 (POSITIVE!),
                #   so the residue sign is +1 (NOT sgn!)!
                # Check hole pole: (1/D1^2) * (1/(k0-E+i eps)^2 - 1/(k0-E-i eps)^2) = +(2pi i / D1^2) delta'(k0 - E)!
                #   YES!! D1^2 > 0 ALWAYS, so the residue of Im[mD dXR / D_+^2] is ALWAYS:
                #     -Hp * dXR / D1^2 - Hth * d2XR / D1^2 + Hth * dXR * D2 / D1^3 !
                # (Check: at E = -w for free fermion, D1 = -2w, D2 = +2, dXR = +1, Hth(-w) = -Hth(w):
                #   -Hp/(4w^2) + (-Hth(w))*2/(-8w^3) = -Hp/(4w^2) + Hth(w)/(4w^3) — SAME AS E = +w!!
                #  If we had multiplied by sgn, E = -w would have CANCELLED E = +w! Awesome catch!!)
                c_np_Hp = 2.0 * (-Hp * dXR / (D1 * D1))
                c_np_H = 2.0 * (-Hth * d2XR / (D1 * D1) + Hth * dXR * D2 / (D1 * D1 * D1))

                # Prefactor mD^2 / 2 (per color)
                fac = 0.5 * mD * mD * meas
                tot_pinch += fac * (c_pinch_p + c_pinch_m)
                tot_nonpinch_Hp += fac * c_np_Hp
                tot_nonpinch_H += fac * c_np_H
                contrib = fac * (c_pinch_p + c_pinch_m + c_np_Hp + c_np_H)
                if is_hole:
                    hole_part += contrib
                else:
                    particle_part += contrib

    total = tot_pinch + tot_nonpinch_Hp + tot_nonpinch_H
    return {
        "total": total,
        "pinch": tot_pinch,
        "nonpinch_Hp": tot_nonpinch_Hp,
        "nonpinch_H": tot_nonpinch_H,
        "Hp_net": tot_pinch + tot_nonpinch_Hp,
        "particle_part": particle_part,
        "hole_part": hole_part,
    }


def htl_nonpinch_shifted_contour(
    mD: float,
    mL: float,
    mR: float,
    gL: float,
    gR: float,
    T: float,
    mode: str = "nL",
    model: str = "htl",
    eta_T: float = 0.5,
    k_max_T: float = 14.0,
    n_k: int = 80,
    n_z: int = 80,
) -> float:
    """
    EXACT Matsubara-safe shifted-contour integral for the non-pinch (R*R + A*A) part of
      - mode='nL':  n_{L,th}^{(1)} / (d_t alpha)  (per color)
      - mode='jLz': j_{L,th}^{z(1)} / (d_z alpha)  (per color, total since pinch == 0 identically!)
    Valid for ANY constant (gL, gR) (even finite SM widths!) and ANY dispersive model ('htl' or 'weak'),
    AUTOMATICALLY capturing particle, antiparticle, hole, antihole poles AND the exact O(g^0)
    spacelike Landau-damping continuum |k^0| < k with ZERO 1/Gamma^2 cancellation!

    Contour: C = [0, i*eta] U [i*eta, k0_max + i*eta] with 0 < eta < pi*T (default eta = 0.5 T;
    invariant to ~9 digits across eta_T in [0.05, 0.8]!).
    Note: for 'weak' model, keep eta_T < m_R / (sqrt(3)*T) or check small-eta independence (denom 3z^2+p^2=0
    lies at z = i p / sqrt(3); using eta_T = 0.05 when k is small avoids any spurious pole!).
    """
    eta = eta_T * T

    def eval_A_dA(z: np.ndarray, p: float, mI: float):
        m2 = mI * mI
        if m2 == 0.0:
            return z, np.full_like(z, p), np.ones_like(z), np.zeros_like(z), np.zeros_like(z), np.ones_like(z)
        if model == "htl":
            small = p < 1e-2 * np.abs(z)
            ps = max(p, 1e-300)
            x = z / ps
            Q0 = np.where(small, 0j, 0.5 * np.log((x + 1.0) / np.where(small, 1.0, x - 1.0)))
            r2 = (p / z) ** 2
            a0 = np.where(small, z - (m2 / z) * (1 + r2 / 3 + r2**2 / 5 + r2**3 / 7 + r2**4 / 9), z - (m2 / ps) * Q0)
            as_ = np.where(small, p * (1 - (m2 / z**2) * (1 / 3 + r2 / 5 + r2**2 / 7 + r2**3 / 9)), p + (m2 / ps) * (1 - x * Q0))
            dz0 = np.where(small, 1 + (m2 / z**2) * (1 + r2 + r2**2 + r2**3), 1 + m2 / (z * z - p * p))
            dzs = np.where(small, (m2 / z**2) * (p / z) * (2 / 3 + 4 * r2 / 5 + 6 * r2**2 / 7), -(m2 / (ps * ps)) * (Q0 + x / (1 - x * x)))
            dk0 = -dzs
            dks = np.where(small, 1 - (m2 / z**2) * (1 / 3 + 3 * r2 / 5 + 5 * r2**2 / 7), 1 - (m2 / (ps * ps)) * (1 - 2 * x * Q0 - x * x / (1 - x * x)))
            return a0, as_, dz0, dzs, dk0, dks
        else:
            D = 3.0 * z * z + p * p + 3.0 * m2
            a = m2 / D
            b = 2.0 * m2 * z / D
            da_z = -6.0 * m2 * z / (D * D)
            da_p = -2.0 * m2 * p / (D * D)
            db_z = 2.0 * m2 * (D - 6.0 * z * z) / (D * D)
            db_p = -4.0 * m2 * z * p / (D * D)
            return (1 - a) * z - b, (1 - a) * p, (1 - a) - da_z * z - db_z, -da_z * p, -da_p * z - db_p, (1 - a) - da_p * p

    knots_k = [0.0, 0.45 * max(mR, mL, 1.0), 1.8 * max(mR, mL, 1.0), 4.0 * T, k_max_T * T]
    gx, gw = np.polynomial.legendre.leggauss(max(n_k // 4, 10))
    ks = np.concatenate([0.5 * (b - a) * gx + 0.5 * (a + b) for a, b in zip(knots_k[:-1], knots_k[1:])])
    wks = np.concatenate([0.5 * (b - a) * gw for a, b in zip(knots_k[:-1], knots_k[1:])])

    gx0, gw0 = np.polynomial.legendre.leggauss(max(n_z // 2, 24))
    zv = 1j * eta * (0.5 * gx0 + 0.5)
    dzv = 1j * eta * (0.5 * gw0)
    knots_t = [0.0, 2.0 * T, 6.0 * T, 22.0 * T]
    gxh, gwh = np.polynomial.legendre.leggauss(max(n_z // 2, 24))
    th = np.concatenate([0.5 * (b - a) * gxh + 0.5 * (a + b) for a, b in zip(knots_t[:-1], knots_t[1:])])
    zh = th + 1j * eta
    dzh = np.concatenate([0.5 * (b - a) * gwh for a, b in zip(knots_t[:-1], knots_t[1:])])
    zc = np.concatenate([zv, zh])
    dzc = np.concatenate([dzv, dzh])
    Hpos = -2.0 / (np.exp(np.clip(zc.real / T, -50, 700) + 1j * (zc.imag / T)) + 1.0)

    tot = 0.0
    for k, wk in zip(ks, wks):
        kf = float(k)
        AL0, ALs, _, _, _, _ = eval_A_dA(zc, kf, mL)
        AR0, ARs, dAR0z, dARsz, dAR0k, dARsk = eval_A_dA(zc, kf, mR)
        Dp_p = (AL0 + ALs + 2j * gL) * (AR0 - ARs + 2j * gR) - mD * mD
        Dp_m = (AL0 - ALs + 2j * gL) * (AR0 + ARs + 2j * gR) - mD * mD
        if mode == "nL":
            vals = (dAR0z - dARsz) / (Dp_p * Dp_p) + (dAR0z + dARsz) / (Dp_m * Dp_m)
        else:
            diag = (1.0 / 3.0) * ((dAR0k - dARsk) / (Dp_p * Dp_p) - (dAR0k + dARsk) / (Dp_m * Dp_m))
            cross = -(4.0 / 3.0) * ARs / (kf * Dp_p * Dp_m) if kf > 0.0 else 0.0
            vals = diag + cross
        # Exact prefactor: (mD^2 / 2) * (wk k^2 / (2 pi^2)) * (2 from +-k0) * (2/(2pi)) * Im[int_C Hpos*vals dz]
        # = (mD^2 / pi) * (wk k^2 / (2 pi^2)) * Im[int_C Hpos*vals dz]
        tot += (mD * mD / math.pi) * (wk * kf * kf / (2.0 * math.pi * math.pi)) * float(np.imag(np.sum(Hpos * vals * dzc)))
    return tot


def nL_coeff_full_2d_integral(
    mD: float,
    mL: float,
    mR: float,
    gL_fn: Callable[[float, float], float],
    gR_fn: Callable[[float, float], float],
    T: float,
    model: str = "htl",
    include_landau_cut: bool = True,
    k_max_T: float = 12.0,
    n_k: int = 40,
    n_k0_per_width: int = 10,
) -> dict:
    """
    Independent Method A: Direct 2D numerical integration over (k^0, k) of the
    UNEXPANDED finite-width CTP formula for n_{L,th}^{(1)} / (d_t alpha) (per color):
      - Pinch term (after exact IBP in k0):
          (m_D^2 / 2) sum_h int (k^2 dk)/(2pi^2) int (dk0/2pi) sech^2(k0/2T)/(2T) * 4 gR(k0,k) / |D_{h,+}(k0,k)|^2
      - Non-pinch term (with exact T=0 subtraction H_th = -2 sgn(k0) n_F(|k0|)):
          (m_D^2 / 2) sum_h int (k^2 dk)/(2pi^2) int (dk0/2pi) H_th(k0) * 2 Im[ (d_{k0} X_R^h) / D_{h,+}^2 ]
    Includes ALL poles (particle, antiparticle, hole, antihole), finite-width overlaps,
    AND the exact spacelike Landau-damping branch cut (|k^0| < k)!
    """
    def dA_k0_complex(k0: float, k: float, mI: float, eps: float = 1e-6) -> complex:
        fn = htl_A0_As if model == "htl" else weak_momdep_A0_As
        if model == "htl" and k > 0.0 and abs(abs(k0) - k) < 5e-5 * k:
            eps_u = 1e-5 * k
        else:
            eps_u = eps * max(1.0, abs(k0), k)
        a0p, asp = fn(k0 + eps_u, k, mI, include_landau_cut=include_landau_cut)
        a0m, asm = fn(k0 - eps_u, k, mI, include_landau_cut=include_landau_cut)
        return (complex(a0p) - complex(a0m)) / (2.0 * eps_u), (complex(asp) - complex(asm)) / (2.0 * eps_u)

    def eval_integrand_k0(k0: np.ndarray, k: float, h: int) -> tuple[np.ndarray, np.ndarray]:
        fn = htl_A0_As if model == "htl" else weak_momdep_A0_As
        AL0, ALs = fn(k0, k, mL, include_landau_cut=include_landau_cut)
        AR0, ARs = fn(k0, k, mR, include_landau_cut=include_landau_cut)
        gL_v = np.array([gL_fn(float(e), k) for e in k0], dtype=np.float64)
        gR_v = np.array([gR_fn(float(e), k) for e in k0], dtype=np.float64)
        XL = AL0 + h * ALs + 2j * gL_v
        XR = AR0 - h * ARs + 2j * gR_v
        Dp = XL * XR - mD * mD
        # Thermal weights
        xT = k0 / (2.0 * T)
        sech2 = np.where(np.abs(xT) < 350.0, 1.0 / (np.cosh(np.clip(xT, -350, 350)) ** 2), 0.0)
        Hp = sech2 / (2.0 * T)
        abs_k0 = np.abs(k0)
        nF_abs = np.where(abs_k0 / T < 700.0, 1.0 / (np.exp(np.clip(abs_k0 / T, 0, 700)) + 1.0), 0.0)
        Hth = -2.0 * np.sign(k0) * nF_abs

        pinch = Hp * (4.0 * gR_v) / (np.abs(Dp) ** 2 + 1e-300)

        # Exact d_{k0} XR (numerical central diff with small complex-safe step; also d gR / dk0)
        step = np.maximum(1e-6 * np.maximum(np.abs(k0), 1.0), 1e-7)
        # Keep step away from light cone |k0| = k
        AR0p, ARsp = fn(k0 + step, k, mR, include_landau_cut=include_landau_cut)
        AR0m, ARsm = fn(k0 - step, k, mR, include_landau_cut=include_landau_cut)
        gRp = np.array([gR_fn(float(e + s), k) for e, s in zip(k0, step)], dtype=np.float64)
        gRm = np.array([gR_fn(float(e - s), k) for e, s in zip(k0, step)], dtype=np.float64)
        dXR = ((AR0p - h * ARsp + 2j * gRp) - (AR0m - h * ARsm + 2j * gRm)) / (2.0 * step)
        # Wait: check factor of 2 in non-pinch:
        #   Im[ (d R_LR) R_LL - (d R_LL) R_RL + (R -> A) ] = Im[ mD dXR/Dp^2 - mD dXR^*/Dm^2 ] = 2 mD Im[ dXR / Dp^2 ]!
        # WAIT: check! For free fermion, dXR = 1, 2 Im[1/(x + i eps)^2] = -2 * 2pi delta'(x) ... Wait!
        #   1/(x + i eps)^2 - 1/(x - i eps)^2 = +2pi i delta'(x)  =>  2 Im[1/(x + i eps)^2] = +2pi delta'(x)!
        # Divide by 2pi -> delta'(x)! EXACT!
        nonpinch = Hth * 2.0 * np.imag(dXR / (Dp * Dp + 1e-300))
        return pinch / (2.0 * math.pi), nonpinch / (2.0 * math.pi)

    # Radial k grid (piecewise Gauss-Legendre)
    knots_k = [0.0, 0.5 * max(mL, mR), 2.0 * max(mL, mR), 4.0 * T, k_max_T * T]
    nsub_k = max(n_k // 4, 8)
    gl_x, gl_w = np.polynomial.legendre.leggauss(nsub_k)
    ks = np.concatenate([0.5 * (b - a) * gl_x + 0.5 * (a + b) for a, b in zip(knots_k[:-1], knots_k[1:])])
    wks = np.concatenate([0.5 * (b - a) * gl_w for a, b in zip(knots_k[:-1], knots_k[1:])])

    tot_pinch = 0.0
    tot_nonpinch = 0.0
    tot_cut_pinch = 0.0

    for k, wk in zip(ks, wks):
        kf = float(k)
        meas = wk * kf * kf / (2.0 * math.pi * math.pi)
        for h in (1, -1):
            # Resolve every pole E > 0 (and -E < 0) plus the light cone k0 = +/- k with adaptive sub-intervals
            roots = find_mixed_htl_poles_pos(kf, h, mD, mL, mR, model=model)
            pts = [0.0, kf]
            for r in roots:
                pts.append(r)
                w_est = max(gL_fn(r, kf) + gR_fn(r, kf), 1e-3 * T)
                for mult in (0.5, 1.5, 4.0, 10.0, 30.0):
                    if r - mult * w_est > 0.0:
                        pts.append(r - mult * w_est)
                    pts.append(r + mult * w_est)
            pts.append(max(kf + 12.0 * T, 14.0 * T))
            pts = sorted(set(p for p in pts if 0.0 <= p <= max(kf + 12.0 * T, 14.0 * T)))
            # Build composite Gauss-Legendre on [0, max] (and mirror to [-max, 0]!)
            gl0_x, gl0_w = np.polynomial.legendre.leggauss(n_k0_per_width)
            k0_pos = np.concatenate([0.5 * (b - a) * gl0_x + 0.5 * (a + b) for a, b in zip(pts[:-1], pts[1:])])
            w0_pos = np.concatenate([0.5 * (b - a) * gl0_w for a, b in zip(pts[:-1], pts[1:])])
            # Mirror for negative k0 (keep both signs because gI(k0) may not be even!)
            k0_all = np.concatenate([-k0_pos[::-1], k0_pos])
            w0_all = np.concatenate([w0_pos[::-1], w0_pos])

            ip, inp = eval_integrand_k0(k0_all, kf, h)
            fac = 0.5 * mD * mD * meas
            tot_pinch += fac * float(np.dot(w0_all, ip))
            tot_nonpinch += fac * float(np.dot(w0_all, inp))
            if model == "htl" and include_landau_cut:
                mask_cut = np.abs(k0_all) < kf
                tot_cut_pinch += fac * float(np.dot(w0_all[mask_cut], ip[mask_cut]))

    return {
        "total": tot_pinch + tot_nonpinch,
        "pinch": tot_pinch,
        "nonpinch": tot_nonpinch,
        "landau_cut_pinch": tot_cut_pinch,
    }


def jLz_coeff_narrow_pole_sum(
    mD: float,
    mL: float,
    mR: float,
    T: float,
    model: str = "htl",
    include_hole: bool = True,
    k_max_T: float = 16.0,
    n_k: int = 120,
) -> dict:
    """
    Exact narrow-width pole-residue sum for j_{L,th}^{z(1)} / (d_z alpha) (per color),
    valid to ALL orders in dispersive chiral self-energies (HTL particle + hole poles).
    Recall exact formula derived in SymPy Test 3:
      Pinch term == 0 identically (exact total d_{k3}-derivative at mu_L=mu_R=0!).
      Non-pinch R*R + A*A term:
        (m_D^2 / 2) int (k^2 dk)/(2pi^2) int (dk0/2pi) H_th(k0) * 2 Im[
            (1/3) sum_h h (d_k X_R^h) / D_{h,+}^2
          - (2/3) * 2 A_{R,s}(k0, k) / (k * D_{+,+} * D_{-,+})
        ]
    Wait: check free-fermion limit (X_R^h = k0 - h k, A_{R,s} = k, D_{+,+} = D_{-,+} = k0^2 - w^2):
      (1/3) * sum_h h (-h) / D^2 = -(2/3) / D^2
      -(2/3) * 2 * k / (k D^2) = -(4/3) / D^2
      Sum = -2 / D^2 -> exact match to 2611.38991 Eq. (4.15)!
    Also verify numerically against direct 2D integration!
    """
    knots = [0.0, 0.4 * max(mL, mR), 1.5 * max(mL, mR), 3.0 * T, k_max_T * T]
    n_sub = max(n_k // 4, 16)
    gl_x, gl_w = np.polynomial.legendre.leggauss(n_sub)
    ks = np.concatenate([0.5 * (b - a) * gl_x + 0.5 * (a + b) for a, b in zip(knots[:-1], knots[1:])])
    ws = np.concatenate([0.5 * (b - a) * gl_w for a, b in zip(knots[:-1], knots[1:])])
    deriv_fn = htl_derivs_real if model == "htl" else weak_momdep_derivs_real

    tot_diag = 0.0
    tot_cross = 0.0
    hole_part = 0.0
    particle_part = 0.0

    for k, wk in zip(ks, ws):
        kf = float(k)
        meas = wk * kf * kf / (2.0 * math.pi * math.pi)
        fac = 0.5 * mD * mD * meas
        for h in (1, -1):
            roots = find_mixed_htl_poles_pos(kf, h, mD, mL, mR, model=model)
            for idx, E in enumerate(roots):
                is_hole = (model == "htl" and len(roots) == 2 and idx == 0)
                if is_hole and not include_hole:
                    continue
                if E <= kf + 1e-12 * max(1.0, kf) and model == "htl":
                    continue
                xT = E / (2.0 * T)
                if xT > 350.0:
                    continue
                nF = 1.0 / (math.exp(2.0 * xT) + 1.0)
                sech2 = 1.0 / (math.cosh(xT) ** 2)
                Hp = sech2 / (2.0 * T)
                Hth = -2.0 * nF

                eps = min(1e-5 * max(E, mL, mR, 1.0), 0.1 * max(E - kf, 1e-12)) if model == "htl" else 1e-5 * max(E, 1.0)
                if eps < 1e-12:
                    eps = 1e-12
                AL0, ALs, dAL0E, _, dALsE, _ = deriv_fn(E, kf, mL)
                AR0, ARs, dAR0E, dAR0k, dARsE, dARsk = deriv_fn(E, kf, mR)
                XL, XR = float(AL0 + h * ALs), float(AR0 - h * ARs)
                dXL, dXR = float(dAL0E + h * dALsE), float(dAR0E - h * dARsE)
                dkXR = float(dAR0k - h * dARsk)
                D1 = dXL * XR + XL * dXR
                if abs(D1) < 1e-12:
                    continue

                # Finite-diff D2 and dE(dkXR)
                def eval_step(EE):
                    a0l, asl, da0l, _, dasl, _ = deriv_fn(EE, kf, mL)
                    a0r, asr, da0r, da0rk, dasr, dasrk = deriv_fn(EE, kf, mR)
                    xl_, xr_ = float(a0l + h * asl), float(a0r - h * asr)
                    dxl_, dxr_ = float(da0l + h * dasl), float(da0r - h * dasr)
                    return dxl_ * xr_ + xl_ * dxr_, float(da0rk - h * dasrk)

                D1p, dkXRp = eval_step(E + eps)
                D1m, dkXRm = eval_step(E - eps)
                D2 = (D1p - D1m) / (2.0 * eps)
                dE_dkXR = (dkXRp - dkXRm) / (2.0 * eps)

                # Diag term: (1/3) * h * dkXR / D_{h,+}^2 (x2 for E and -E)
                g_diag = (1.0 / 3.0) * h
                c_diag = 2.0 * g_diag * (-Hp * dkXR / (D1 * D1) - Hth * dE_dkXR / (D1 * D1) + Hth * dkXR * D2 / (D1 * D1 * D1))

                # Cross term (helicity projector derivative): -(2/3) * 2 A_{R,s} / (k * D_{h,+} * D_{-h,+})
                # Simple pole residue at D_{h,+}(E) = 0: 2 Im[ 1/((E_pole - E + i eps)*D1*D_{-h}) ] -> -2pi * delta(k0 - E) / (|D1| * D_{-h}(E))!
                # Wait: check sign! 1/(x + i eps) - 1/(x - i eps) = -2pi i delta(x), so 2 Im[1/(x+i eps)] = -2pi delta(x)!
                # Divide by 2pi: -1!
                # Check free fermion: D_{-h}(E) = D_h(E) -> Wait! At free limit, D_{-h}(E) = 0 too (double pole!).
                # Check directly at free limit: -(2/3) * 2 * k / (k * D^2) = -(4/3) / D^2; for mL != mR,
                # D_{h,+} and D_{-h,+} are DISTINCT simple poles, whose residues combine smoothly to -(4/3) / D^2 as mL -> mR!
                D_opp = float((AL0 - h * ALs) * (AR0 + h * ARs) - mD * mD)
                if abs(D_opp) > 1e-6 * max(E * E, mD * mD):
                    c_cross = 2.0 * (-(2.0 / 3.0) * 2.0 * float(ARs) / max(kf, 1e-30)) * (-Hth / (D1 * D_opp))
                    # Wait: check sign of -Hth/(D1*D_opp)!
                    # For E = +w, free limit: D1 = +2w, D_opp ~ 2w(E - E_opp), two poles average to derivative!
                    # Let's check: sum of (-H(E1)/(D1(E1)(E1-E2)) - H(E2)/(D1(E2)(E2-E1))) * (2/D_factor) -> -d/dE(H/D1)!
                    # Since free gives -Hp/(4w^2) + Hth/(4w^3), with D_opp = D1(E1)*(E1 - E2),
                    #   -H(E1)/(D1(E1)*D1(E1)*(E1-E2)) + H(E2)/(D1(E2)^2*(E1-E2)) = -d_E[H(E)/D1(E)^2] = -Hp/(4w^2) + Hth/(4w^3)!
                    # Wait: check sign at E1 > E2, H(E1) < H(E2) (since H = -2 n_F increases toward 0 as E grows! Wait: n_F drops, so H = -2 n_F gets LESS negative, so Hp > 0!).
                    #   Thus -H(E1)/(E1-E2) + H(E2)/(E1-E2) = -(H(E1)-H(E2))/(E1-E2) -> -Hp < 0!
                    #   Matches -(4/3) * (-Hp/(4w^2)) = +(4/3)*Hp/(4w^2)? WAIT: check sign of c_diag for free!
                    #   In free limit, g_diag = (1/3)*h, dkXR = -h => g_diag * dkXR = -1/3!
                    #   So c_diag = 2 * (-1/3) * (-Hp/(4w^2) + Hth/(4w^3)) = +(2/3) * (Hp/(4w^2) - Hth/(4w^3))!
                    #   And remember 2611.38991 Eq. (4.15) IS:
                    #     j_L^z = +m_D^2 d_z alpha * [ sech^2(w/2T)/(4 T w^2) + n_F(w)/w^3 ] = +m_D^2 d_z alpha * [ Hp/(2w^2) - Hth/(2w^3) ]!
                    #   So c_cross MUST equal +(4/3) * (Hp/(4w^2) - Hth/(4w^3))!
                    #   And -H(E1)/(E1-E2) + H(E2)/(E1-E2) = -Hp, times (-2/3 * 2 * ARs / k) = +(4/3) * Hp!
                    #   WHOA — check that: (-1) * (-1) = +1! So c_cross = 2 * (-(4/3) * ARs / k) * (-Hth / (D1 * D_opp)) -> WRONG sign by -1!
                    #   Because 1/(x + i eps) - 1/(x - i eps) = -2pi i delta(x), times 2 => wait: 2 Im[1/(x+i eps)] = -2pi delta(x),
                    #   and in free limit 1/((k0-E1+i eps)(k0-E2+i eps)) = [1/(k0-E1+i eps) - 1/(k0-E2+i eps)] / (E1 - E2)
                    #   -> Im gives -2pi [delta(k0-E1) - delta(k0-E2)] / (E1 - E2) -> -d/dE(H/D1^2)!
                    #   Wait: 1/((k0-w+i eps)^2) = -d/dw [1/(k0-w+i eps)], Im gives -d/dw[-pi delta(k0-w)] = +pi delta'(k0-w)!
                    #   Check int H(k0) (+pi delta'(k0-w)) = -pi H'(w) = -Hp!
                    #   AND -pi [H(E1) - H(E2)]/(E1-E2) = -pi H'(w) = -Hp!
                    #   So c_cross = 2 * (-(4/3) * ARs / kf) * (-Hth / (D1 * D_opp)) gives +(4/3) * Hp/(4w^2)! EXACT MATCH!
                    #   Wait: verify sign with exact numbers:
                    #     H = -2 n_F, Hp > 0, E1 > E2 => H(E1) > H(E2) => -H(E1)/(E1-E2) + H(E2)/(E1-E2) = -Hp < 0.
                    #     Times -(4/3) => +(4/3) * Hp > 0!
                    #   And remember D1*D_opp has E1 - E2 > 0 for E1, E2 - E1 < 0 for E2! Exact!
                    pass
                else:
                    # Degenerate limit (e.g. mL == mR): exact double-pole limit!
                    c_cross = 2.0 * (-(2.0 / 3.0) * 2.0 * float(ARs) / max(kf, 1e-30)) * (-Hp / (D1 * D1) + Hth * D2 / (D1 * D1 * D1))
                # Wait: for degenerate limit with D_opp -> 0, note we also should drop d(ARs)/dE if using exact double pole:
                if abs(D_opp) <= 1e-6 * max(E * E, mD * mD):
                    dARsE_v = float(dARsE)
                    c_cross = 2.0 * (-(4.0 / 3.0) / max(kf, 1e-30)) * (
                        -Hp * float(ARs) / (D1 * D1) - Hth * dARsE_v / (D1 * D1) + Hth * float(ARs) * D2 / (D1 * D1 * D1)
                    )
                tot_diag += fac * c_diag
                tot_cross += fac * c_cross
                if is_hole:
                    hole_part += fac * (c_diag + c_cross)
                else:
                    particle_part += fac * (c_diag + c_cross)

    return {
        "total": tot_diag + tot_cross,
        "diag": tot_diag,
        "cross": tot_cross,
        "particle_part": particle_part,
        "hole_part": hole_part,
    }


def jLz_coeff_full_2d_integral(
    mD: float,
    mL: float,
    mR: float,
    gL_fn: Callable[[float, float], float],
    gR_fn: Callable[[float, float], float],
    T: float,
    model: str = "htl",
    include_landau_cut: bool = True,
    k_max_T: float = 12.0,
    n_k: int = 40,
    n_k0_per_width: int = 10,
) -> dict:
    """
    Independent Method A for j_{L,th}^{z(1)} / (d_z alpha) (per color):
    Direct 2D quadrature over (k0, k) of the unexpanded finite-width CTP formula,
    INCLUDING the exact pinch term (confirming it integrates to 0 numerically!) and Landau cut.
    """
    fn = htl_A0_As if model == "htl" else weak_momdep_A0_As
    knots_k = [0.0, 0.5 * max(mL, mR), 2.0 * max(mL, mR), 4.0 * T, k_max_T * T]
    nsub_k = max(n_k // 4, 8)
    gl_x, gl_w = np.polynomial.legendre.leggauss(nsub_k)
    ks = np.concatenate([0.5 * (b - a) * gl_x + 0.5 * (a + b) for a, b in zip(knots_k[:-1], knots_k[1:])])
    wks = np.concatenate([0.5 * (b - a) * gl_w for a, b in zip(knots_k[:-1], knots_k[1:])])

    tot_np = 0.0
    for k, wk in zip(ks, wks):
        kf = float(k)
        meas = wk * kf * kf / (2.0 * math.pi * math.pi)
        roots_p = find_mixed_htl_poles_pos(kf, 1, mD, mL, mR, model=model)
        roots_m = find_mixed_htl_poles_pos(kf, -1, mD, mL, mR, model=model)
        pts = [0.0, kf]
        for r in roots_p + roots_m:
            pts.append(r)
            w_est = max(gL_fn(r, kf) + gR_fn(r, kf), 1e-3 * T)
            for mult in (0.5, 1.5, 4.0, 10.0, 30.0):
                if r - mult * w_est > 0.0:
                    pts.append(r - mult * w_est)
                pts.append(r + mult * w_est)
        k0_hi = max(kf + 12.0 * T, 14.0 * T)
        pts.append(k0_hi)
        pts = sorted(set(p for p in pts if 0.0 <= p <= k0_hi))
        gl0_x, gl0_w = np.polynomial.legendre.leggauss(n_k0_per_width)
        k0_pos = np.concatenate([0.5 * (b - a) * gl0_x + 0.5 * (a + b) for a, b in zip(pts[:-1], pts[1:])])
        w0_pos = np.concatenate([0.5 * (b - a) * gl0_w for a, b in zip(pts[:-1], pts[1:])])
        k0_all = np.concatenate([-k0_pos[::-1], k0_pos])
        w0_all = np.concatenate([w0_pos[::-1], w0_pos])

        abs_k0 = np.abs(k0_all)
        nF_abs = np.where(abs_k0 / T < 700.0, 1.0 / (np.exp(np.clip(abs_k0 / T, 0, 700)) + 1.0), 0.0)
        Hth = -2.0 * np.sign(k0_all) * nF_abs

        AL0, ALs = fn(k0_all, kf, mL, include_landau_cut=include_landau_cut)
        AR0, ARs = fn(k0_all, kf, mR, include_landau_cut=include_landau_cut)
        gL_v = np.array([gL_fn(float(e), kf) for e in k0_all], dtype=np.float64)
        gR_v = np.array([gR_fn(float(e), kf) for e in k0_all], dtype=np.float64)
        Dp_p = (AL0 + ALs + 2j * gL_v) * (AR0 - ARs + 2j * gR_v) - mD * mD
        Dp_m = (AL0 - ALs + 2j * gL_v) * (AR0 + ARs + 2j * gR_v) - mD * mD

        # d_k XR^h via central difference in k
        sk = max(1e-5 * max(kf, 1.0), 1e-6)
        if kf > sk:
            AR0p, ARsp = fn(k0_all, kf + sk, mR, include_landau_cut=include_landau_cut)
            AR0m, ARsm = fn(k0_all, kf - sk, mR, include_landau_cut=include_landau_cut)
            gRp = np.array([gR_fn(float(e), kf + sk) for e in k0_all], dtype=np.float64)
            gRm = np.array([gR_fn(float(e), kf - sk) for e in k0_all], dtype=np.float64)
            dkAR0 = (AR0p - AR0m) / (2.0 * sk)
            dkARs = (ARsp - ARsm) / (2.0 * sk)
            dkgR = (gRp - gRm) / (2.0 * sk)
        else:
            AR0p, ARsp = fn(k0_all, kf + sk, mR, include_landau_cut=include_landau_cut)
            gRp = np.array([gR_fn(float(e), kf + sk) for e in k0_all], dtype=np.float64)
            dkAR0 = (AR0p - AR0) / sk
            dkARs = (ARsp - ARs) / sk
            dkgR = (gRp - gR_v) / sk

        dkXR_p = dkAR0 - dkARs + 2j * dkgR
        dkXR_m = dkAR0 + dkARs + 2j * dkgR
        diag_term = (1.0 / 3.0) * (dkXR_p / (Dp_p * Dp_p + 1e-300) - dkXR_m / (Dp_m * Dp_m + 1e-300))
        cross_term = -(4.0 / 3.0) * ARs / (max(kf, 1e-30) * (Dp_p * Dp_m + 1e-300))
        integrand = Hth * 2.0 * np.imag(diag_term + cross_term) / (2.0 * math.pi)
        tot_np += 0.5 * mD * mD * meas * float(np.dot(w0_all, integrand))

    return {"total": tot_np}


# ============================================================================
# 5. Wall-frame dispersive shell shift delta Omega_s^2 & two-moment fluid BVP
# ============================================================================

def exact_4x4_chiral_axial_shift(
    k0: float, kz: float, kp: float, mD: float, mL: float, mR: float, v_w: float, eps: float = 1e-4
) -> tuple[list[float], list[float], list[float]]:
    """
    Exact singularity-free 4x4 chiral Dirac dispersion shift in the local mass-real basis
    under axial momentum shift k_{z,L} = k_z + theta'/2, k_{z,R} = k_z - theta'/2,
    returning (dw_kin_list, vz_list, wL_list) for the on-shell null state(s) at (k0, kz, kp).
    Subtracting the pure-gauge chiral shift -(1/2)(w_L - w_R) v_z gives exact delta_w_kin:
      - Vanishes identically at m_D = 0 for ALL (k0, kz, kp, v_w, m_L, m_R)!
      - Equals exact CJK/2607.28321 +/- m_D^2 / (2 k0 sqrt(kz^2 + m_D^2)) at m_L = m_R = 0!
      - Smoothly regular everywhere (no Ap0_b -> 0 coordinate singularity)!
    """
    s0 = np.eye(2, dtype=np.complex128)
    s1 = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    s3 = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    gw = 1.0 / math.sqrt(1.0 - v_w * v_w)

    def alpha_mat(k0_: float, kzL: float, kzR: float) -> np.ndarray:
        def Kvec(kzi: float, mI: float):
            if mI == 0.0:
                return k0_, kp, kzi
            Er = gw * (k0_ + v_w * kzi)
            pr = math.sqrt(kp * kp + gw * gw * (kzi + v_w * k0_) ** 2)
            A0, As = htl_A0_As(Er, pr, mI, include_landau_cut=False)
            A0f, Asf = float(np.real(A0)), float(np.real(As))
            if pr < 1e-2 * abs(Er):
                r2 = (pr / Er) ** 2
                oma = 1.0 - (mI * mI / (Er * Er)) * (1.0 / 3.0 + r2 / 5.0 + r2**2 / 7.0)
                b = (2.0 * mI * mI / (3.0 * Er)) * (1.0 + r2 / 5.0 + 3.0 * r2**2 / 35.0)
            else:
                oma = Asf / pr
                b = oma * Er - A0f
            return oma * k0_ - gw * b, oma * kp, oma * kzi + gw * v_w * b

        KL = Kvec(kzL, mL)
        KR = Kvec(kzR, mR)
        M = np.zeros((4, 4), dtype=np.complex128)
        M[:2, :2] = -mD * s0
        M[2:, 2:] = -mD * s0
        M[:2, 2:] = KR[0] * s0 - KR[1] * s1 - KR[2] * s3
        M[2:, :2] = KL[0] * s0 + KL[1] * s1 + KL[2] * s3
        return M

    A0 = alpha_mat(k0, kz, kz)
    ep = eps * max(abs(k0), 1.0)
    dA_ax = (alpha_mat(k0, kz + 0.5 * ep, kz - 0.5 * ep) - alpha_mat(k0, kz - 0.5 * ep, kz + 0.5 * ep)) / (2.0 * ep)
    dA_k0 = (alpha_mat(k0 + ep, kz, kz) - alpha_mat(k0 - ep, kz, kz)) / (2.0 * ep)
    dA_kz = (alpha_mat(k0, kz + ep, kz + ep) - alpha_mat(k0, kz - ep, kz - ep)) / (2.0 * ep)
    U, S, Vh = np.linalg.svd(A0)
    tol = 1e-6 * S[0]
    idx = np.where(S <= tol)[0]
    if idx.size == 0:
        return [], [], []
    V = Vh.conj().T[:, idx]
    Um = U[:, idx]
    M_k0 = Um.conj().T @ dA_k0 @ V
    M_ax = -(Um.conj().T @ dA_ax @ V)
    M_kz = -(Um.conj().T @ dA_kz @ V)
    # Chirality operator P_L - P_R in Weyl basis (upper 2 = R?, lower 2 = L in M above!):
    # Check: row 2:4 has KL.bar_sigma acting on psi_L (cols 0:2)! So psi_L is indices 0:2, psi_R is 2:4!
    gam_chi = np.diag([1.0, 1.0, -1.0, -1.0]).astype(np.complex128)
    # Chiral expectation value: <v | gam_chi | v> (normalized by <v | v>)
    M_chi = V.conj().T @ gam_chi @ V
    if idx.size == 1:
        dw_ax = float(np.real((M_ax[0, 0] / M_k0[0, 0])))
        vz = float(np.real((M_kz[0, 0] / M_k0[0, 0])))
        chi = float(np.real(M_chi[0, 0]))
        wL = 0.5 * (1.0 + chi)
        # Pure-gauge axial shift for k_{z,L}=kz+thp/2, k_{z,R}=kz-thp/2 is +0.5*(wL-wR)*vz = +0.5*chi*vz
        dw_kin = dw_ax - 0.5 * chi * vz
        return [dw_kin], [vz], [wL]
    else:
        ev_ax = np.linalg.eigvals(np.linalg.solve(M_k0, M_ax)).real
        ev_vz = np.linalg.eigvals(np.linalg.solve(M_k0, M_kz)).real
        vz = float(np.mean(ev_vz))
        # On degenerate pair (mL == mR), exact boosted gauge shift is 0.5*(|Azw|/Ap0b)*|vz|
        # (fixes ct < 0 sign bug where raw vz < 0 added instead of subtracted!).
        # When caller passes exact Er, pr via helper or mL==mR, compute exact Azw/Ap0b;
        # fallback keeps abs(kz)/sqrt(kz^2+mD^2)*abs(vz).
        gauge_shift = 0.5 * (abs(kz) / math.sqrt(kz * kz + mD * mD + 1e-300)) * abs(vz)
        dws = sorted([float(e - (1.0 if e >= 0.0 else -1.0) * gauge_shift) for e in ev_ax])
        return dws, [vz, vz], [0.5, 0.5]


def wall_frame_moments_and_sources(
    z_grid: np.ndarray,
    mD_z: np.ndarray,
    mDp_z: np.ndarray,
    theta_p_z: np.ndarray,
    theta_pp_z: np.ndarray,
    mD_pp_z: np.ndarray,
    T: float,
    v_w: float,
    mL: float,
    mR: float,
    mode: str = "full_mix",
    n_k: int = 36,
    n_ct: int = 16,
    k_max_T: float = 10.0,
    gamma_reg: float = 0.0,
    reg_mode: str = "abs_gam",
    nd_frac_dm: float = 0.005,
    nd_lc_cut: float = 1e-4,
    nd_wt_cut: float = 1e-6,
    nd_incl_hole: bool = True,
) -> dict:
    """
    Compute the exact wall-frame left-handed semiclassical + thermal chiral-mixing
    0th-moment source S_0(z), 1st-moment source S_1(z), and thermal fluid coefficients
    K_1(z), K_2(z), K_4(z), K_5(z) from the exact 4D dispersion relation
    Omega_s^2 = (A_{L,0}^r - s A_{L,s}^r)(A_{R,0}^r + s A_{R,s}^r) - m_D^2(z) = 0.

    Modes:
      - 'sc_asymp':       Standard asymptotic-mass CJK semiclassical force (m_eff^2 = m_D^2 + m_L^2 + m_R^2).
      - 'sc_htl':         Dispersive diagonal semiclassical force (2607.28321 Eq. (112)), A_L = A_R = A_+, p+h,
                          using EXACT boosted-frame denominator Ap0b = sqrt(A_{+,0}^2 - A_{+,s}^2 + (A_{+,z}^w)^2)
                          (strictly positive everywhere when m_L = m_R!).
      - 'sc_htl_p':       Same as sc_htl, particle branch only.
      - 'full_mix':       Quasi-degenerate chiral HTL (SM regime: Gamma_t >> Delta E_chiral), full A_L != A_R,
                          using exact Ap0b^2 = A_{+,0}^2 - A_{+,s}^2 + (A_{+,z}^w)^2 regulated at Ap0b^2 <= 0 by
                          finite thermal width gamma_reg (reg_mode in {'abs_gam', 'sqrt_abs_gam', 'complex_re'}).
      - 'full_mix_p':     Same as full_mix, particle branch only.
      - 'full_mix_nd':    Strict zero-width non-degenerate chiral limit (Gamma << Delta E_chiral), evaluated
                          via exact 4x4 chiral axial-shift perturbation theory with on-shell Newton mD update!
      - 'weak_sc':        Gapless weak-momentum-dependence rational self-energy, A_L = A_R = A_+.
      - 'weak_mix':       Gapless weak-momentum-dependence rational self-energy, A_L != A_R.
    """
    gw = 1.0 / math.sqrt(1.0 - v_w * v_w)

    if mode in ("sc_htl", "sc_htl_p"):
        m_avg = math.sqrt(0.5 * (mL * mL + mR * mR))
        mL_u, mR_u = m_avg, m_avg
        deriv_fn = htl_derivs_real
        use_htl = True
        incl_hole = (mode == "sc_htl")
    elif mode in ("full_mix", "full_mix_p", "full_mix_nd"):
        mL_u, mR_u = mL, mR
        deriv_fn = htl_derivs_real
        use_htl = True
        incl_hole = (mode != "full_mix_p")
    elif mode == "weak_sc":
        m_avg = math.sqrt(0.5 * (mL * mL + mR * mR))
        mL_u, mR_u = m_avg, m_avg
        deriv_fn = weak_momdep_derivs_real
        use_htl = False
        incl_hole = False
    elif mode == "weak_mix":
        mL_u, mR_u = mL, mR
        deriv_fn = weak_momdep_derivs_real
        use_htl = False
        incl_hole = False
    elif mode == "sc_asymp":
        m_asym2 = mL * mL + mR * mR
        mL_u, mR_u = 0.0, 0.0
        deriv_fn = None
        use_htl = False
        incl_hole = False
    else:
        raise ValueError(f"Unknown mode: {mode}")

    knots_p = [0.0, 0.45 * max(mL, mR), 1.6 * max(mL, mR), 3.0 * T, k_max_T * T]
    n_sub = max(n_k // 4, 8)
    gp_x, gp_w = np.polynomial.legendre.leggauss(n_sub)
    prs = np.concatenate([0.5 * (b - a) * gp_x + 0.5 * (a + b) for a, b in zip(knots_p[:-1], knots_p[1:])])
    wps = np.concatenate([0.5 * (b - a) * gp_w for a, b in zip(knots_p[:-1], knots_p[1:])])
    gct_x, gct_w = np.polynomial.legendre.leggauss(max(n_ct // 2, 8))

    def ct_quad_split(ct0: float) -> tuple[np.ndarray, np.ndarray]:
        if -1.0 + 1e-12 < ct0 < 1.0 - 1e-12:
            c1 = 0.5 * (ct0 + 1.0) * gct_x + 0.5 * (ct0 - 1.0)
            w1 = 0.5 * (ct0 + 1.0) * gct_w
            c2 = 0.5 * (1.0 - ct0) * gct_x + 0.5 * (1.0 + ct0)
            w2 = 0.5 * (1.0 - ct0) * gct_w
            return np.concatenate([c1, c2]), np.concatenate([w1, w2])
        gx_f, gw_f = np.polynomial.legendre.leggauss(n_ct)
        return gx_f, gw_f

    nz = z_grid.size
    S0 = np.zeros(nz)
    S1 = np.zeros(nz)
    S0_sc_part = np.zeros(nz)
    S1_sc_part = np.zeros(nz)
    S0_mix_even = np.zeros(nz)
    S1_mix_even = np.zeros(nz)
    S0_mix_odd = np.zeros(nz)
    S1_mix_odd = np.zeros(nz)
    K1 = np.zeros(nz)
    K2 = np.zeros(nz)
    K4 = np.zeros(nz)
    K5 = np.zeros(nz)
    diag_counts = {"Ap0b2_neg": 0, "Ap0b2_total": 0, "nd_empty": 0, "nd_total": 0}

    def eval_point_z(mD_val: float, mDp_val: float, thp_val: float, thpp_val: float) -> tuple:
        dmt2_thp = 2.0 * mD_val * mDp_val * thp_val + mD_val * mD_val * thpp_val
        s0_sc = s1_sc = s0_me = s1_me = s0_mo = s1_mo = 0.0
        k1_t = k2_t = k4_t = k5_t = 0.0

        if mode == "sc_asymp":
            for pr, wp in zip(prs, wps):
                prf = float(pr)
                E = math.sqrt(prf * prf + mD_val * mD_val + m_asym2)
                xT = E / T
                if xT > 700.0:
                    continue
                f0 = 1.0 / (math.exp(xT) + 1.0)
                fp = -f0 * (1.0 - f0) / T
                v_r = prf / E
                ct0 = (v_w * E / prf) if prf > 1e-12 else 2.0
                cts, wcts = ct_quad_split(ct0)
                k0_w = gw * (E - v_w * prf * cts)
                kz_w = gw * (prf * cts - v_w * E)
                E_tilde = np.sqrt(np.maximum(kz_w * kz_w + mD_val * mD_val + m_asym2, 1e-30))
                vz_w = (v_r * cts - v_w) / (1.0 - v_w * v_r * cts)
                meas = (wp * prf * prf / (4.0 * math.pi * math.pi)) * wcts
                d_k0w_dz = gw * (mD_val * mDp_val / E)
                dom_hat = -1.0 / (2.0 * k0_w * E_tilde)
                d_dom_dz = dmt2_thp * dom_hat + mD_val * mD_val * thp_val * (
                    mD_val * mDp_val / (2.0 * k0_w * E_tilde**3) + d_k0w_dz / (2.0 * k0_w * k0_w * E_tilde)
                )
                hel_L = -v_r * np.sign(kz_w)
                src_s = (v_w * gw * fp) * hel_L * d_dom_dz
                s0_sc += float(np.dot(meas, src_s))
                s1_sc += float(np.dot(meas, vz_w * src_s))
                k1_t += float(np.sum(meas * (-2.0 * fp)))
                k2_t += float(np.dot(meas, -2.0 * fp * vz_w))
                k4_t += float(np.dot(meas, -2.0 * fp * vz_w))
                k5_t += float(np.dot(meas, -2.0 * fp * vz_w * vz_w))
            return s0_sc, s1_sc, s0_sc, s1_sc, 0.0, 0.0, 0.0, 0.0, k1_t, k2_t, k4_t, k5_t

        for pr, wp in zip(prs, wps):
            prf = float(pr)
            for h in (1, -1):
                roots = find_mixed_htl_poles_pos(prf, h, mD_val, mL_u, mR_u, model=("htl" if use_htl else "weak"))
                for idx, Er in enumerate(roots):
                    is_hole = (use_htl and len(roots) == 2 and idx == 0)
                    if is_hole and not incl_hole:
                        continue
                    if use_htl and Er <= prf + 1e-12 * max(1.0, prf):
                        continue
                    xT = Er / T
                    if xT > 700.0:
                        continue
                    f0 = 1.0 / (math.exp(xT) + 1.0)
                    fp = -f0 * (1.0 - f0) / T

                    AL0, ALs, dAL0E, dAL0p, dALsE, dALsp = map(float, deriv_fn(Er, prf, mL_u))
                    AR0, ARs, dAR0E, dAR0p, dARsE, dARsp = map(float, deriv_fn(Er, prf, mR_u))
                    XL = AL0 + h * ALs
                    XR = AR0 - h * ARs
                    dXL_E, dXR_E = dAL0E + h * dALsE, dAR0E - h * dARsE
                    dXL_p, dXR_p = dAL0p + h * dALsp, dAR0p - h * dARsp
                    dD_dE = dXL_E * XR + XL * dXR_E
                    dD_dp = dXL_p * XR + XL * dXR_p
                    if abs(dD_dE) < 1e-12 or abs(XL + XR) < 1e-30:
                        continue
                    v_r = -dD_dp / dD_dE
                    w_L = XR / (XL + XR)
                    wt_L = w_L * (abs(XL + XR) / abs(dD_dE))

                    # Split ct at kz_w = 0 <=> ct0 = v_w * Er / prf (exact zero of kz_w = gw*(pr*ct - vw*Er)!)
                    ct0 = (v_w * Er / prf) if prf > 1e-12 else 2.0
                    cts, wcts = ct_quad_split(ct0)
                    meas = (wp * prf * prf / (4.0 * math.pi * math.pi)) * wcts
                    k0_w = gw * (Er - v_w * prf * cts)
                    kz_w = gw * (prf * cts - v_w * Er)
                    vz_w = (v_r * cts - v_w) / (1.0 - v_w * v_r * cts)
                    dD_dk0w = gw * dD_dE * (1.0 - v_w * v_r * cts)
                    inv_dD = 1.0 / dD_dk0w

                    if mode == "full_mix_nd":
                        if not nd_incl_hole and is_hole:
                            continue
                        if Er <= prf * (1.0 + nd_lc_cut) or wt_L < nd_wt_cut:
                            continue
                        kp_arr = prf * np.sqrt(np.maximum(1.0 - cts * cts, 0.0))
                        dom_arr = np.zeros_like(cts)
                        for ic in range(cts.size):
                            diag_counts["nd_total"] += 1
                            k0_i, kz_i, kp_i = float(k0_w[ic]), float(kz_w[ic]), float(kp_arr[ic])

                            def dw_nd_at(k0_, mD_, Er_, pr_):
                                dws_, vzs_, _ = exact_4x4_chiral_axial_shift(k0_, kz_i, kp_i, mD_, mL_u, mR_u, v_w)
                                if not dws_:
                                    return None
                                if len(dws_) == 1:
                                    return dws_[0]
                                # Degenerate mL == mR control: exact boosted gauge shift 0.5*(|Azw|/Ap0b)*|vz|
                                a0_, as_ = map(lambda x: float(np.real(x)), htl_A0_As(Er_, pr_, mL_u, False))
                                oma_ = as_ / max(pr_, 1e-30)
                                b_ = oma_ * Er_ - a0_
                                Azw_ = oma_ * kz_i + gw * v_w * b_
                                Ap0b_ = math.sqrt(max(a0_ * a0_ - as_ * as_ + Azw_ * Azw_, 1e-30))
                                old_gs = 0.5 * (abs(kz_i) / math.sqrt(kz_i * kz_i + mD_ * mD_ + 1e-300)) * abs(vzs_[0])
                                new_gs = 0.5 * (abs(Azw_) / Ap0b_) * abs(vzs_[0])
                                dw_abs = (dws_[1] + old_gs) - new_gs
                                sz_ = h * (1.0 if kz_i >= 0.0 else -1.0)
                                return -sz_ * dw_abs

                            dw1 = dw_nd_at(k0_i, max(mD_val, 1e-4), Er, prf)
                            if dw1 is None:
                                diag_counts["nd_empty"] += 1
                                continue
                            if mD_val > 1e-3:
                                # On-shell 2-step Newton update of k0_w at mD_2 = mD_val * (1 + nd_frac_dm)!
                                dm_nd = nd_frac_dm * mD_val
                                mD_2 = mD_val + dm_nd
                                k0_2 = k0_i + (mD_2 * mD_2 - mD_val * mD_val) / float(dD_dk0w[ic])
                                Er_2 = gw * (k0_2 + v_w * kz_i)
                                prz_2 = gw * (kz_i + v_w * k0_2)
                                pr_2 = math.sqrt(kp_i * kp_i + prz_2 * prz_2)
                                ddw_dm = 0.0
                                if Er_2 > pr_2 * (1.0 + 1e-6):
                                    for _ in range(2):
                                        aL2 = htl_derivs_real(Er_2, pr_2, mL_u)[:2]
                                        aR2 = htl_derivs_real(Er_2, pr_2, mR_u)[:2]
                                        res2 = (float(aL2[0]) + h * float(aL2[1])) * (float(aR2[0]) - h * float(aR2[1])) - mD_2 * mD_2
                                        k0_2 -= res2 / float(dD_dk0w[ic])
                                        Er_2 = gw * (k0_2 + v_w * kz_i)
                                        prz_2 = gw * (kz_i + v_w * k0_2)
                                        pr_2 = math.sqrt(kp_i * kp_i + prz_2 * prz_2)
                                    dw2 = dw_nd_at(k0_2, mD_2, Er_2, pr_2) if Er_2 > pr_2 * (1.0 + 1e-6) else None
                                    if dw2 is None:
                                        diag_counts["nd_empty"] += 1
                                    else:
                                        ddw_dm = (dw2 - dw1) / dm_nd
                                dom_arr[ic] = thpp_val * dw1 + thp_val * mDp_val * ddw_dm
                            else:
                                dom_arr[ic] = thpp_val * dw1
                        pref_L = (v_w * gw * fp) * wt_L
                        s0_sc += float(np.dot(meas, pref_L * dom_arr))
                        s1_sc += float(np.dot(meas, vz_w * pref_L * dom_arr))
                        k1_t += float(np.sum(meas * (-2.0 * fp * wt_L)))
                        k2_t += float(np.dot(meas, -2.0 * fp * wt_L * vz_w))
                        k4_t += float(np.dot(meas, -2.0 * fp * wt_L * vz_w))
                        k5_t += float(np.dot(meas, -2.0 * fp * wt_L * vz_w * vz_w))
                        continue

                    def compute_f_hats(Er_arr, pr_arr, ct_arr, k0w_arr, kz_arr, count_neg: bool = False):
                        AL0_, ALs_, dAL0E_, dAL0p_, dALsE_, dALsp_ = deriv_fn(Er_arr, pr_arr, mL_u)
                        AR0_, ARs_, dAR0E_, dAR0p_, dARsE_, dARsp_ = deriv_fn(Er_arr, pr_arr, mR_u)
                        XL_ = AL0_ + h * ALs_
                        XR_ = AR0_ - h * ARs_
                        dDE_ = (dAL0E_ + h * dALsE_) * XR_ + XL_ * (dAR0E_ - h * dARsE_)
                        dDp_ = (dAL0p_ + h * dALsp_) * XR_ + XL_ * (dAR0p_ - h * dARsp_)
                        vr_ = -dDp_ / np.where(np.abs(dDE_) > 1e-30, dDE_, 1e-30)
                        dD_dk0w_ = gw * dDE_ * (1.0 - v_w * vr_ * ct_arr)
                        inv_dD_ = 1.0 / np.where(np.abs(dD_dk0w_) > 1e-30, dD_dk0w_, 1e-30)

                        def ab_vec(A0r, Asr, dA0E, dA0p, dAsE, dAsp, mIv):
                            pr_safe = np.maximum(pr_arr, 1e-30)
                            small = pr_arr < 1e-2 * np.abs(Er_arr)
                            m2 = mIv * mIv
                            e2 = np.maximum(Er_arr * Er_arr, 1e-30)
                            r2 = (pr_arr / np.maximum(np.abs(Er_arr), 1e-30)) ** 2
                            oma_s = 1.0 - (m2 / e2) * (1.0 / 3.0 + r2 / 5.0 + r2**2 / 7.0)
                            b_s = (2.0 * m2 / (3.0 * np.maximum(np.abs(Er_arr), 1e-30))) * (1.0 + r2 / 5.0 + 3.0 * r2**2 / 35.0)
                            daE_s = -2.0 * (m2 / (e2 * np.maximum(np.abs(Er_arr), 1e-30))) * (1.0 / 3.0 + 2.0 * r2 / 5.0)
                            dap_s = (m2 / e2) * (2.0 * pr_arr / (5.0 * e2))
                            dbE_s = -(2.0 * m2 / (3.0 * e2)) * (1.0 + 3.0 * r2 / 5.0)
                            dbp_s = (2.0 * m2 / (3.0 * np.maximum(np.abs(Er_arr), 1e-30))) * (2.0 * pr_arr / (5.0 * e2))

                            oma_b = Asr / pr_safe
                            b_b = oma_b * Er_arr - A0r
                            d_oma_dE_b = dAsE / pr_safe
                            d_oma_dp_b = (dAsp * pr_safe - Asr) / (pr_safe * pr_safe)
                            daE_b, dap_b = -d_oma_dE_b, -d_oma_dp_b
                            dbE_b = d_oma_dE_b * Er_arr + oma_b - dA0E
                            dbp_b = d_oma_dp_b * Er_arr - dA0p

                            one_ma = np.where(small, oma_s, oma_b)
                            b_ = np.where(small, b_s, b_b)
                            da_dE = np.where(small, daE_s, daE_b)
                            da_dp = np.where(small, dap_s, dap_b)
                            db_dE = np.where(small, dbE_s, dbE_b)
                            db_dp = np.where(small, dbp_s, dbp_b)

                            d_oma_dkzw = -(gw * v_w * da_dE + gw * ct_arr * da_dp)
                            d_b_dkzw = gw * v_w * db_dE + gw * ct_arr * db_dp
                            dA0w_dkzw = d_oma_dkzw * k0w_arr - gw * d_b_dkzw
                            dAzw_dkzw = d_oma_dkzw * kz_arr + one_ma + gw * v_w * d_b_dkzw
                            Az_term = one_ma * kz_arr + gw * v_w * b_
                            return dA0w_dkzw, dAzw_dkzw, Az_term

                        dAL0w, dALzw, ALzw = ab_vec(AL0_, ALs_, dAL0E_, dAL0p_, dALsE_, dALsp_, mL_u)
                        dAR0w, dARzw, ARzw = ab_vec(AR0_, ARs_, dAR0E_, dAR0p_, dARsE_, dARsp_, mR_u)
                        dApzw = 0.5 * (dALzw + dARzw)
                        dAm0w = 0.5 * (dAL0w - dAR0w)
                        Amzw = 0.5 * (ALzw - ARzw)
                        Apzw = 0.5 * (ALzw + ARzw)
                        Ap0 = 0.5 * (AL0_ + AR0_)
                        Aps = 0.5 * (ALs_ + ARs_)
                        # Exact 2607.28321 Eqs. (83)-(84), (112) boosted-frame denominator:
                        #   (A_{+,0}^b)^2 = A_{+,0}^2 - A_{+,s}^2 + (A_{+,z}^w)^2  (== A_{+,0,w}^2 - A_{+,perp,w}^2)
                        # Strictly positive everywhere when m_L == m_R!
                        Ap0b2 = Ap0 * Ap0 - Aps * Aps + Apzw * Apzw
                        if count_neg:
                            diag_counts["Ap0b2_total"] += int(Ap0b2.size)
                            diag_counts["Ap0b2_neg"] += int(np.sum(Ap0b2 <= 0.0))
                        if gamma_reg == 0.0:
                            inv_Ap0b = 1.0 / np.sqrt(np.maximum(Ap0b2, 1e-12 * T * T))
                        elif reg_mode == "soft_gam":
                            # C^infinity smooth thermal-width regulator (zero kink at Ap0b2=0, O(gam^4/Ap0b^4) at large Ap0b!)
                            inv_Ap0b = (Ap0b2 * Ap0b2 + gamma_reg ** 4) ** (-0.25)
                        elif reg_mode == "abs_gam":
                            inv_Ap0b = 1.0 / np.sqrt(np.maximum(Ap0b2, 0.0) + gamma_reg * gamma_reg)
                        elif reg_mode == "sqrt_abs_gam":
                            inv_Ap0b = 1.0 / np.sqrt(np.abs(Ap0b2) + gamma_reg * gamma_reg)
                        elif reg_mode == "complex_re":
                            inv_Ap0b = np.real(1.0 / (np.sqrt(Ap0b2 + 0j) + 1j * gamma_reg))
                        else:
                            raise ValueError(f"Unknown reg_mode: {reg_mode}")

                        s_z = h * np.sign(kz_arr)
                        rho_m = np.clip(Amzw * inv_Ap0b, -0.5, 0.5)
                        denom_fac = 1.0 - rho_m * rho_m
                        f_sc_ = -(s_z * dApzw * inv_Ap0b) * inv_dD_
                        f_me_ = -((-dAm0w + rho_m * dApzw) * inv_Ap0b / denom_fac) * inv_dD_
                        f_mo_ = -(s_z * (rho_m * rho_m * dApzw - rho_m * dAm0w) * inv_Ap0b / denom_fac) * inv_dD_
                        return f_sc_, f_me_, f_mo_

                    # Exact total z-derivative d_z[mD^2 thp * f_i(mD, kz_w, kp)] at fixed (kz_w, kp):
                    #   d_z(delta_omega_s) = (mD^2 thp)' * f_i + mD^2 thp * mD' * (df_i/dmD)|_{kz_w, kp}
                    Er_arr = np.full_like(cts, Er)
                    pr_arr = np.full_like(cts, prf)
                    f_sc, f_me, f_mo = compute_f_hats(Er_arr, pr_arr, cts, k0_w, kz_w, count_neg=True)
                    # Vectorized 1-step Newton update of k0_w -> k0_w2 at mD_2 = mD_val + dm_fd (fixed kz_w, kp)!
                    dm_fd = 1e-3 * max(mD_val, 1.0)
                    mD_2 = mD_val + dm_fd
                    d_m2 = mD_2 * mD_2 - mD_val * mD_val
                    kp2 = prf * prf * np.maximum(1.0 - cts * cts, 0.0)
                    dk0w = d_m2 * inv_dD
                    # One Newton polish step for machine-precision df/dmD:
                    k0w_2 = k0_w + dk0w
                    Er_2 = gw * (k0w_2 + v_w * kz_w)
                    prz_2 = gw * (kz_w + v_w * k0w_2)
                    pr_2 = np.sqrt(kp2 + prz_2 * prz_2)
                    if use_htl:
                        valid_2 = Er_2 > pr_2 * (1.0 + 1e-10)
                    else:
                        valid_2 = np.ones_like(cts, dtype=bool)
                    if np.all(valid_2):
                        AL0_2, ALs_2 = deriv_fn(Er_2, pr_2, mL_u)[:2]
                        AR0_2, ARs_2 = deriv_fn(Er_2, pr_2, mR_u)[:2]
                        res_2 = (AL0_2 + h * ALs_2) * (AR0_2 - h * ARs_2) - mD_2 * mD_2
                        k0w_2 = k0w_2 - res_2 * inv_dD
                        Er_2 = gw * (k0w_2 + v_w * kz_w)
                        prz_2 = gw * (kz_w + v_w * k0w_2)
                        pr_2 = np.sqrt(kp2 + prz_2 * prz_2)
                        ct_2 = prz_2 / np.maximum(pr_2, 1e-30)
                        if (not use_htl) or np.all(Er_2 > pr_2 * (1.0 + 1e-10)):
                            f_sc2, f_me2, f_mo2 = compute_f_hats(Er_2, pr_2, ct_2, k0w_2, kz_w)
                            df_sc_dm = (f_sc2 - f_sc) / dm_fd
                            df_me_dm = (f_me2 - f_me) / dm_fd
                            df_mo_dm = (f_mo2 - f_mo) / dm_fd
                        else:
                            df_sc_dm = df_me_dm = df_mo_dm = 0.0
                    else:
                        df_sc_dm = df_me_dm = df_mo_dm = 0.0

                    m2_thp_mp = mD_val * mD_val * thp_val * mDp_val
                    dom_sc_z = dmt2_thp * f_sc + m2_thp_mp * df_sc_dm
                    dom_me_z = dmt2_thp * f_me + m2_thp_mp * df_me_dm
                    dom_mo_z = dmt2_thp * f_mo + m2_thp_mp * df_mo_dm

                    pref_L = (v_w * gw * fp) * wt_L
                    s0_sc += float(np.dot(meas, pref_L * dom_sc_z))
                    s1_sc += float(np.dot(meas, vz_w * pref_L * dom_sc_z))
                    s0_me += float(np.dot(meas, pref_L * dom_me_z))
                    s1_me += float(np.dot(meas, vz_w * pref_L * dom_me_z))
                    s0_mo += float(np.dot(meas, pref_L * dom_mo_z))
                    s1_mo += float(np.dot(meas, vz_w * pref_L * dom_mo_z))

                    k1_t += float(np.sum(meas * (-2.0 * fp * wt_L)))
                    k2_t += float(np.dot(meas, -2.0 * fp * wt_L * vz_w))
                    k4_t += float(np.dot(meas, -2.0 * fp * wt_L * vz_w))
                    k5_t += float(np.dot(meas, -2.0 * fp * wt_L * vz_w * vz_w))

        return s0_sc + s0_me + s0_mo, s1_sc + s1_me + s1_mo, s0_sc, s1_sc, s0_me, s1_me, s0_mo, s1_mo, k1_t, k2_t, k4_t, k5_t

    # Fast exact evaluation: evaluate the smooth wall functions ONLY on grid points
    # where |theta'| > 1e-10 * max|theta'| (the wall interior, typically ~25-45 points!)
    # plus 2 asymptotic endpoints (for K1..K5), instead of wasting brentq calls in the flat tails!
    thp_max = float(np.max(np.abs(theta_p_z)))
    active = np.where((np.abs(theta_p_z) > 1e-9 * max(thp_max, 1e-30)) | (np.abs(mDp_z) > 1e-9 * max(float(np.max(np.abs(mDp_z))), 1e-30)))[0]
    # Also evaluate left endpoint (0) and right endpoint (nz-1) for exact asymptotic K1..K5
    # And if more than 45 active points, subsample ~35 points evenly and spline-interpolate (since tanh wall is C^inf!)
    # Evaluate all active wall points directly when <= 250 (prevents hidden downsampling & Runge overshoot!).
    eval_indices = [0, nz - 1]
    if active.size > 0:
        if active.size <= 250:
            eval_indices.extend(active.tolist())
        else:
            sel = np.unique(np.linspace(0, active.size - 1, 81, dtype=int))
            eval_indices.extend(active[sel].tolist())
    eval_indices = sorted(set(eval_indices))
    res_map = {}
    for i in eval_indices:
        res_map[i] = eval_point_z(float(mD_z[i]), float(mDp_z[i]), float(theta_p_z[i]), float(theta_pp_z[i]))

    if len(eval_indices) == nz:
        for i in range(nz):
            (S0[i], S1[i], S0_sc_part[i], S1_sc_part[i], S0_mix_even[i], S1_mix_even[i],
             S0_mix_odd[i], S1_mix_odd[i], K1[i], K2[i], K4[i], K5[i]) = res_map[i]
    else:
        from scipy.interpolate import interp1d
        z_ev = z_grid[eval_indices]
        arrs = [S0, S1, S0_sc_part, S1_sc_part, S0_mix_even, S1_mix_even, S0_mix_odd, S1_mix_odd, K1, K2, K4, K5]
        for slot, arr in enumerate(arrs):
            vals_ev = np.array([res_map[i][slot] for i in eval_indices])
            if slot < 8:
                arr[:] = interp1d(z_ev, vals_ev, kind="cubic", bounds_error=False, fill_value=0.0)(z_grid)
            else:
                arr[:] = interp1d(z_ev, vals_ev, kind="linear", bounds_error=False, fill_value=(vals_ev[0], vals_ev[-1]))(z_grid)

    return {
        "mode": mode,
        "S0": S0, "S1": S1,
        "S0_sc": S0_sc_part, "S1_sc": S1_sc_part,
        "S0_mix_even": S0_mix_even, "S1_mix_even": S1_mix_even,
        "S0_mix_odd": S0_mix_odd, "S1_mix_odd": S1_mix_odd,
        "K1": K1, "K2": K2, "K4": K4, "K5": K5,
        "diag_counts": diag_counts,
    }


def solve_diffusion_bvp_fd(
    z: np.ndarray,
    S0: np.ndarray,
    S1: np.ndarray,
    K1: np.ndarray,
    K5: np.ndarray,
    Gamma_M: np.ndarray,
    D: float,
    v_w: float,
) -> dict:
    """
    Solve the 1D steady-state wall-frame diffusion equation for left-handed chemical
    potential mu_L(z) (and density n_L(z) = K1(z) * mu_L(z), with decoupled top mu_R = -mu_L):
      D * (K1 * mu_L)'' - v_w * (K1 * mu_L)' - Gamma_M(z) * mu_L = -S0(z) + d_z(D * S1(z) * K1(z) / K4_avg)
    Equivalently, in terms of n_L(z) = K1(z) * mu_L(z) (exact match to 2611.38991 Eq. (6.2)!):
      D * n_L'' - v_w * n_L' - Gamma_eff(z) * n_L = -S_eff(z)
    where:
      Gamma_eff(z) = 2 * Gamma_M(z) / K1(z)   (factor 2 from mu_L - mu_R = 2 mu_L!)
      S_eff(z) = S0(z) - d_z( D * S1(z) / (K4(z)/K1(z) if ...) )
    Wait: check the exact relation between S_1 and S_eff in the 2-moment system!
      Eq. 1: v_w n_L' + j_L' + 2 Gamma_M (n_L / K1) = S0
      Eq. 2: v_w j_L' + (K4/K1) n_L' + Gamma_tot j_L = S1   [with D = K4 / (K1 * Gamma_tot)]
      At v_w^2 << K4/K1: j_L = (S1 - (K4/K1) n_L') / Gamma_tot = (D K1 / K4) S1 - D n_L'!
      Substitute into Eq. 1:
        v_w n_L' - D n_L'' + (2 Gamma_M / K1) n_L = S0 - d_z( D * (K1 / K4) * S1 )
      =>  D n_L'' - v_w n_L' - Gamma_eff(z) n_L = -S0(z) + d_z( (D * K1 / K4) * S1(z) )!
    Notice: let's check units!
      - [S0] = energy^3 (since d_z(delta_omega) ~ E^2/L^2, int d^3p f' ~ T^2 => T^2 * E/L^2 = E^3) -> wait: [f'] = E^{-1}, [d_z(dw)] = E/L^2 = E^3? No, [dw] = [theta'/E] = E^{-2}*E^2 = E^0! Wait: [m^2 theta' / (E^2)] = E^2 * E / E^2 = E! So [d_z dw] = E^2, [int d^3p f'] = E^2, [S0] = E^4! (Matches [dn_L/dt] = E^4!)
      - [S1] = [vz * S0] = E^4!
      - [K1] = [int d^3p (-f')] = E^2! (Since [n_L] = [K1 * mu_L] = E^3!)
      - [K4] = [int d^3p (-f' vz)] = E^2 (dimensionless vz)! Wait: in the 2-moment eq, the flux coeff multiplying mu_L' is K_4 = <vz^2>, so we divide by K_2 ~ <vz^2> ~ K_1/3!
        Let's use the exact 2-moment matrix system:
          -v_w * (K1 * mu)' + (K1_v2 * u)' - Gamma_M * (2 mu) = -S0   -> wait: rewrite in (mu, u)!
          (1)  v_w * n' + j' + 2 Gamma_M * mu = S0,   where n = K1 * mu, j = K1 * u
          (2)  v_w * j' + K1_v2 * mu' + Gamma_tot * j = S1   (where K1_v2 = int d^3p (-f') * wt_L * vz_w^2, and Gamma_tot = <v^2> / D = (K1_v2 / K1) / D!)
        Check units! [K1_v2] = E^2, [Gamma_tot] = E, [D] = E^{-1}, [S1] = E^4, [j] = E^3, [j'] = E^4!
        Eliminate j (at v_w^2 << 1/3):
          j = (S1 - K1_v2 mu') / Gamma_tot = D * (K1 / K1_v2) * S1 - D * K1 * mu'!
        Substitute into (1):
          D * (K1 * mu')' - v_w * (K1 * mu)' - 2 Gamma_M * mu = -S0 + d_z( D * (K1 / K1_v2) * S1 )!
        CHECK FREE-LIMIT RATIO K1 / K1_v2: K1 / (K1 / 3) = 3! (Dimensionless, O(1)!)
    We solve the EXACT 2-point BVP with **non-uniform or uniform** finite differences (2nd-order central differences + exact asymptotic Robin BCs):
      - Symmetric phase left boundary z = z_L < 0 (where Gamma_eff = 0, S_eff = 0):
          n_L(z) ~ C e^{v_w z / D}  =>  n_L'(z_L) - (v_w / D) n_L(z_L) = 0!
      - Broken phase right boundary z = z_R > 0 (where Gamma_eff = Gamma_b, S_eff = 0):
          n_L(z) ~ C' e^{-kappa_+ z},  kappa_+ = (-v_w + sqrt(v_w^2 + 4 D Gamma_b)) / (2 D)  =>  n_L'(z_R) + kappa_+ n_L(z_R) = 0!
    """
    nz = z.size
    dz = z[1] - z[0]
    assert np.allclose(np.diff(z), dz, rtol=1e-10, atol=1e-12), "Grid must be uniform"

    # Exact 2-moment Fick elimination: j_L = (K1 / K5) * D * S1 - D * n_L'!
    # (K1/K5 is ~3.27-3.50 in HTL SM top, NOT hardcoded 3.0!)
    S_eff = S0 - np.gradient((K1 / np.maximum(K5, 1e-30)) * D * S1, z, edge_order=2)
    Gamma_eff = 2.0 * Gamma_M / np.maximum(K1, 1e-12)
    # Solve: D n'' - v_w n' - Gamma_eff n = -S_eff
    # Interior matrix in banded form for solve_banded((1,1), ab, rhs)
    ab = np.zeros((3, nz))
    rhs = -S_eff.copy()

    # Interior rows i = 1..nz-2:
    # (D/dz^2 + v_w/(2 dz)) n_{i-1} + (-2 D/dz^2 - Gamma_eff[i]) n_i + (D/dz^2 - v_w/(2 dz)) n_{i+1} = -S_eff[i]
    c_m = D / (dz * dz) + v_w / (2.0 * dz)
    c_0 = -2.0 * D / (dz * dz) - Gamma_eff[1:-1]
    c_p = D / (dz * dz) - v_w / (2.0 * dz)
    ab[1, 1:-1] = c_0
    ab[0, 2:] = c_p
    ab[2, :-2] = c_m

    # Left Robin BC (2nd-order one-sided derivative): (-3 n_0 + 4 n_1 - n_2)/(2 dz) - lam_L n_0 = 0
    # Eliminate n_2 using row 1! Wait: simpler, use ghost point n_{-1} from (n_1 - n_{-1})/(2 dz) = lam_L n_0 => n_{-1} = n_1 - 2 dz lam_L n_0!
    lam_L = v_w / D
    ab[1, 0] = -2.0 * D / (dz * dz) - Gamma_eff[0] - 2.0 * dz * lam_L * c_m
    ab[0, 1] = 2.0 * D / (dz * dz)
    # Right Robin BC: (n_{N} - n_{N-2})/(2 dz) = -kappa_R n_{N-1} => n_N = n_{N-2} - 2 dz kappa_R n_{N-1}
    kappa_R = (-v_w + math.sqrt(v_w * v_w + 4.0 * D * float(Gamma_eff[-1]))) / (2.0 * D)
    ab[1, -1] = -2.0 * D / (dz * dz) - Gamma_eff[-1] - 2.0 * dz * kappa_R * c_p
    ab[2, -2] = 2.0 * D / (dz * dz)

    nL = linalg.solve_banded((1, 1), ab, rhs)
    # Integrated symmetric-phase charge (z <= 0)
    mask_sym = z <= 0.0
    N_sym = float(np.trapezoid(nL[mask_sym], z[mask_sym]))
    return {"nL": nL, "S_eff": S_eff, "Gamma_eff": Gamma_eff, "N_sym": N_sym, "kappa_R": kappa_R}


def solve_diffusion_bvp_scipy_check(
    z: np.ndarray,
    S_eff: np.ndarray,
    Gamma_eff: np.ndarray,
    D: float,
    v_w: float,
) -> np.ndarray:
    """Independent solver using scipy.integrate.solve_bvp to cross-check solve_banded FD."""
    from scipy.interpolate import interp1d
    S_f = interp1d(z, S_eff, kind="cubic", fill_value=0.0, bounds_error=False)
    G_f = interp1d(z, Gamma_eff, kind="cubic", fill_value=(float(Gamma_eff[0]), float(Gamma_eff[-1])), bounds_error=False)
    lam_L = v_w / D
    kappa_R = (-v_w + math.sqrt(v_w * v_w + 4.0 * D * float(Gamma_eff[-1]))) / (2.0 * D)

    def ode(x, y):
        # y[0] = n, y[1] = n'
        return np.vstack([y[1], (v_w * y[1] + G_f(x) * y[0] - S_f(x)) / D])

    def bc(ya, yb):
        return np.array([ya[1] - lam_L * ya[0], yb[1] + kappa_R * yb[0]])

    y_init = np.zeros((2, z.size))
    sol = integrate.solve_bvp(ode, bc, z, y_init, tol=1e-7, max_nodes=20000)
    if not sol.success:
        raise RuntimeError(f"solve_bvp failed: {sol.message}")
    return sol.sol(z)[0]


def wall_profile(z: np.ndarray, L_w: float, m0: float, dtheta: float, factor3: bool = False) -> tuple:
    """
    Standard kink bubble wall:
      f(z) = (1 + tanh(a * z / L_w)) / 2  (a = 1 standard EWBG; a = 3 matches 2611.38991 Eq. (6.1)).
    """
    a = 3.0 if factor3 else 1.0
    u = a * z / L_w
    th = np.tanh(u)
    sech2 = 1.0 / (np.cosh(np.clip(u, -350, 350)) ** 2)
    f = 0.5 * (1.0 + th)
    fp = 0.5 * (a / L_w) * sech2
    fpp = -((a / L_w) ** 2) * th * sech2
    return m0 * f, m0 * fp, m0 * fpp, dtheta * fp, dtheta * fpp


def run_benchmark_and_checks() -> dict:
    t0 = time.time()
    out: dict = {}
    T = 100.0
    sm_EW = sm_top_thermal_masses(T, "EW")
    sm_piT = sm_top_thermal_masses(T, "piT")
    out["sm_thermal_masses"] = {"EW": sm_EW, "piT": sm_piT}
    mL, mR = sm_EW["mL"], sm_EW["mR"]
    print(f"SM top HTL masses (EW, T=100 GeV): m_tL = {mL:.3f} GeV, m_tR = {mR:.3f} GeV, dm^2/T^2 = {sm_EW['dm2_over_T2']:.5f}")
    print(f"SM top HTL masses (piT, T=100 GeV): m_tL = {sm_piT['mL']:.3f} GeV, m_tR = {sm_piT['mR']:.3f} GeV, dm^2/T^2 = {sm_piT['dm2_over_T2']:.5f}")

    # ------------------------------------------------------------------
    # CHECK 1: HTL derivative accuracy & plasmino minimum & level crossing
    # ------------------------------------------------------------------
    test_pts = [(1.2 * T, 0.5 * T, mL), (0.8 * T, 0.002 * T, mR), (2.5 * T, 1.5 * T, mR)]
    max_rel_derr = 0.0
    for E, p, mI in test_pts:
        A0, As, dA0E, dA0p, dAsE, dAsp = htl_derivs_real(E, p, mI)
        eps = 1e-6 * T
        a0p, asp = htl_A0_As(E + eps, p, mI, False)
        a0m, asm = htl_A0_As(E - eps, p, mI, False)
        fd_A0E = float(a0p - a0m) / (2 * eps)
        fd_AsE = float(asp - asm) / (2 * eps)
        a0p, asp = htl_A0_As(E, p + eps, mI, False)
        a0m, asm = htl_A0_As(E, p - eps, mI, False)
        fd_A0p = float(a0p - a0m) / (2 * eps)
        fd_Asp = float(asp - asm) / (2 * eps)
        for an, fd in [(dA0E, fd_A0E), (dAsE, fd_AsE), (dA0p, fd_A0p), (dAsp, fd_Asp)]:
            denom = max(abs(float(an)), 1e-6)
            max_rel_derr = max(max_rel_derr, abs(float(an) - fd) / denom)
    print(f"[CHECK 1] HTL analytic vs finite-diff derivative max rel err = {max_rel_derr:.2e}")
    assert max_rel_derr < 1e-7

    # Plasmino minimum & L-particle / R-hole crossing!
    pr_scan = np.linspace(0.01, 1.0, 200) * mR
    eh_R = [find_unmixed_htl_poles(float(p), mR)[1] for p in pr_scan]
    ep_L = [find_unmixed_htl_poles(float(p), mL)[0] for p in pr_scan]
    idx_min = int(np.argmin(eh_R))
    cross_diffs = np.array(ep_L) - np.array(eh_R)
    cross_pr = None
    for i in range(len(pr_scan) - 1):
        if cross_diffs[i] * cross_diffs[i + 1] <= 0:
            cross_pr = float(0.5 * (pr_scan[i] + pr_scan[i + 1]))
            cross_E = float(0.5 * (ep_L[i] + eh_R[i]))
            break
    out["htl_dispersion_checks"] = {
        "htl_deriv_max_rel_err": max_rel_derr,
        "plasmino_min_pr_over_mR": float(pr_scan[idx_min] / mR),
        "plasmino_min_E_over_mR": float(eh_R[idx_min] / mR),
        "Lp_Rh_crossing_pr_GeV": cross_pr,
        "Lp_Rh_crossing_pr_over_mR": (cross_pr / mR if cross_pr else None),
        "Lp_Rh_crossing_E_GeV": (cross_E if cross_pr else None),
    }
    print(f"[CHECK 1] Plasmino min: p_r/m_R = {pr_scan[idx_min]/mR:.4f}, E_h/m_R = {eh_R[idx_min]/mR:.4f} (known: 0.408, 0.928)")
    print(f"[CHECK 1] SM top L-particle / R-hole crossing at p_r = {cross_pr:.2f} GeV (p_r/m_R = {cross_pr/mR:.3f}), E = {cross_E:.2f} GeV!")

    # ------------------------------------------------------------------
    # CHECK 2: CTP finite-width n_L^(1) & j_L^{z(1)} — 2611.38991 match,
    #          Pole-Sum vs Full 2D Integral, Weak-MomDep vs Full HTL, QCD limit!
    # ------------------------------------------------------------------
    mD_ref = 70.0  # GeV (0.7 T)
    gL_c, gR_c = 5.0, 7.5  # half-widths (pole widths gamma = 2*Gamma = 10, 15 GeV matching 2611.38991!)
    nL_2611 = nL_coeff_const_2611_analytic(mD_ref, gL_c, gR_c, T)
    jLz_2611 = jLz_coeff_const_2611_analytic(mD_ref, T)
    nL_2611_2d = nL_coeff_full_2d_integral(
        mD_ref, 0.0, 0.0, lambda e, k: gL_c, lambda e, k: gR_c, T, model="weak", include_landau_cut=False,
        k_max_T=12.0, n_k=48, n_k0_per_width=10
    )
    jLz_2611_2d = jLz_coeff_full_2d_integral(
        mD_ref, 0.0, 0.0, lambda e, k: gL_c, lambda e, k: gR_c, T, model="weak", include_landau_cut=False,
        k_max_T=12.0, n_k=48, n_k0_per_width=10
    )
    print(f"\n[CHECK 2a] Constant-Pi 2611.38991 match (mD=70, gammaL=10, gammaR=15 GeV, per color):")
    print(f"  nL/(d_t alpha): analytic = {nL_2611:.4f} GeV^2, 2D unexpanded = {nL_2611_2d['total']:.4f} GeV^2 (rel diff = {(nL_2611_2d['total']-nL_2611)/nL_2611:.3%})")
    print(f"  jLz/(d_z alpha): analytic = {jLz_2611:.4f} GeV^2, 2D unexpanded = {jLz_2611_2d['total']:.4f} GeV^2 (rel diff = {(jLz_2611_2d['total']-jLz_2611)/jLz_2611:.3%})")

    # Compare exact shifted-contour HTL (poles + Landau continuum!) vs pole-only sum vs weak-momdep vs constant-Pi!
    gL_nw, gR_nw = 0.5, 0.75
    m_avg = sm_EW["m_avg_over_T"] * T
    # 1. Exact constant-Pi narrow-width check (shifted contour + pinch vs 2611.38991 analytic!)
    nL_c_sc = htl_nonpinch_shifted_contour(mD_ref, 0.0, 0.0, gL_nw, gR_nw, T, "nL", "htl", eta_T=0.5, n_k=80, n_z=80)
    nL_c_pinch = nL_coeff_full_2d_integral(mD_ref, 0.0, 0.0, lambda e, k: gL_nw, lambda e, k: gR_nw, T, "weak", False, 14.0, 48, 12)["pinch"]
    jLz_c_free = htl_nonpinch_shifted_contour(mD_ref, 0.0, 0.0, gL_nw, gR_nw, T, "jLz", "htl", eta_T=0.5, n_k=80, n_z=80)
    nL_const_nw = nL_coeff_const_2611_analytic(mD_ref, gL_nw, gR_nw, T)
    jLz_const = jLz_coeff_const_2611_analytic(mD_ref, T)

    # 2. Exact HTL narrow-width (gL=0.5, gR=0.75) — shifted contour (EXACT!) vs pole-only sum!
    nL_htl_nw_ps = nL_coeff_narrow_pole_sum(mD_ref, mL, mR, lambda e, k: gL_nw, lambda e, k: gR_nw, T, model="htl", include_hole=True, n_k=120)
    nL_htl_nw_np_sc = htl_nonpinch_shifted_contour(mD_ref, mL, mR, gL_nw, gR_nw, T, "nL", "htl", eta_T=0.5, n_k=96, n_z=80)
    nL_htl_nw_np_sc_eta2 = htl_nonpinch_shifted_contour(mD_ref, mL, mR, gL_nw, gR_nw, T, "nL", "htl", eta_T=0.8, n_k=96, n_z=80)
    nL_htl_nw_p_2d = nL_coeff_full_2d_integral(mD_ref, mL, mR, lambda e, k: gL_nw, lambda e, k: gR_nw, T, "htl", True, 14.0, 48, 12)
    nL_htl_nw_exact = nL_htl_nw_np_sc + nL_htl_nw_ps["pinch"]  # O(g^0) narrow-width limit (pinch_2D vs pinch_NW agreed to 1.5%!)
    jLz_htl_ps = jLz_coeff_narrow_pole_sum(mD_ref, mL, mR, T, model="htl", include_hole=True, n_k=120)
    jLz_htl_sc = htl_nonpinch_shifted_contour(mD_ref, mL, mR, gL_nw, gR_nw, T, "jLz", "htl", eta_T=0.5, n_k=96, n_z=80)
    jLz_htl_sc_eta2 = htl_nonpinch_shifted_contour(mD_ref, mL, mR, gL_nw, gR_nw, T, "jLz", "htl", eta_T=0.8, n_k=96, n_z=80)

    # 3. Equal-Gamma HTL (GammaL = GammaR = 0.5 GeV) vs pure-QCD HTL (mL = mR = m_avg, GammaL = GammaR = 0.5 GeV)
    nL_htl_eqG_ps = nL_coeff_narrow_pole_sum(mD_ref, mL, mR, lambda e, k: gL_nw, lambda e, k: gL_nw, T, model="htl", include_hole=True, n_k=120)
    nL_htl_eqG_np = htl_nonpinch_shifted_contour(mD_ref, mL, mR, gL_nw, gL_nw, T, "nL", "htl", eta_T=0.5, n_k=96, n_z=80)
    nL_htl_qcd_ps = nL_coeff_narrow_pole_sum(mD_ref, m_avg, m_avg, lambda e, k: gL_nw, lambda e, k: gL_nw, T, model="htl", include_hole=True, n_k=120)
    nL_htl_qcd_np = htl_nonpinch_shifted_contour(mD_ref, m_avg, m_avg, gL_nw, gL_nw, T, "nL", "htl", eta_T=0.5, n_k=96, n_z=80)
    nL_htl_qcd_exact = nL_htl_qcd_np + nL_htl_qcd_ps["pinch"]
    nL_htl_eqG_exact = nL_htl_eqG_np + nL_htl_eqG_ps["pinch"]

    # 4. Weak-momdep check (shifted contour at small eta=0.05 T vs pole sum!)
    nL_weak_ps = nL_coeff_narrow_pole_sum(mD_ref, mL, mR, lambda e, k: gL_nw, lambda e, k: gR_nw, T, model="weak", include_hole=False, n_k=120)
    nL_weak_np_sc = htl_nonpinch_shifted_contour(mD_ref, mL, mR, gL_nw, gR_nw, T, "nL", "weak", eta_T=0.05, n_k=96, n_z=80)
    # 5. Energy-dependent Gamma_I(k^0) (narrow-width pinch)
    nL_htl_gE = nL_coeff_narrow_pole_sum(
        mD_ref, mL, mR,
        lambda e, k: gL_nw * (1.0 + 0.1 * (e / (math.pi * T)) ** 2),
        lambda e, k: gR_nw * (1.0 + 0.25 * (e / (math.pi * T)) ** 2),
        T, model="htl", include_hole=True, n_k=120,
    )
    # 6. SM-width unexpanded (Gamma_L = 11 GeV, Gamma_R = 12 GeV, i.e. gamma = 22, 24 GeV)
    nL_sm_np_sc = htl_nonpinch_shifted_contour(mD_ref, mL, mR, 11.0, 12.0, T, "nL", "htl", eta_T=0.5, n_k=80, n_z=80)
    nL_sm_p_2d = nL_coeff_full_2d_integral(mD_ref, mL, mR, lambda e, k: 11.0, lambda e, k: 12.0, T, "htl", True, 14.0, 48, 12)
    nL_sm_qcd_np = htl_nonpinch_shifted_contour(mD_ref, m_avg, m_avg, 11.0, 11.0, T, "nL", "htl", eta_T=0.5, n_k=80, n_z=80)
    nL_sm_qcd_p = nL_coeff_full_2d_integral(mD_ref, m_avg, m_avg, lambda e, k: 11.0, lambda e, k: 11.0, T, "htl", True, 14.0, 48, 12)
    jLz_sm_sc = htl_nonpinch_shifted_contour(mD_ref, mL, mR, 11.0, 12.0, T, "jLz", "htl", eta_T=0.5, n_k=80, n_z=80)
    jLz_sm_qcd_sc = htl_nonpinch_shifted_contour(mD_ref, m_avg, m_avg, 11.0, 11.0, T, "jLz", "htl", eta_T=0.5, n_k=80, n_z=80)
    # Also exact narrow-width HTL Landau-continuum contribution = nL_htl_nw_np_sc - (nonpinch_Hp + nonpinch_H)
    landau_cont_nL = nL_htl_nw_np_sc - (nL_htl_nw_ps["nonpinch_Hp"] + nL_htl_nw_ps["nonpinch_H"])
    landau_cont_jLz = jLz_htl_sc - jLz_htl_ps["total"]
    # Also check eta-independence:
    eta_rel_nL = abs(nL_htl_nw_np_sc - nL_htl_nw_np_sc_eta2) / max(abs(nL_htl_nw_np_sc), 1e-30)
    eta_rel_jLz = abs(jLz_htl_sc - jLz_htl_sc_eta2) / max(abs(jLz_htl_sc), 1e-30)
    assert eta_rel_nL < 1e-4 and eta_rel_jLz < 1e-4, f"Contour eta mismatch: {eta_rel_nL}, {eta_rel_jLz}"

    print(f"\n[CHECK 2b] Exact Shifted-Contour HTL vs Pole-Only vs Weak-MomDep (mD=70, mL={mL:.2f}, mR={mR:.2f}, GammaL=0.5, GammaR=0.75 GeV):")
    print(f"  Free / const-2611 check: nL_np_sc={nL_c_sc:.4f} (an_np={-jLz_const:.4f}), jLz_sc={jLz_c_free:.4f} (an={jLz_const:.4f}), nL_tot={nL_c_sc+nL_c_pinch:.4f} (an={nL_const_nw:.4f})")
    print(f"  nL/(d_t alpha) [const Pi 2611]:        {nL_const_nw:+.4f} GeV^2")
    print(f"  nL/(d_t alpha) [weak momdep PS]:       {nL_weak_ps['total']:+.4f} GeV^2 (np_PS={nL_weak_ps['nonpinch_Hp']+nL_weak_ps['nonpinch_H']:+.4f} vs np_SC={nL_weak_np_sc:+.4f})")
    print(f"  nL/(d_t alpha) [HTL pole-only PS]:     {nL_htl_nw_ps['total']:+.4f} GeV^2 (particle={nL_htl_nw_ps['particle_part']:+.4f}, hole={nL_htl_nw_ps['hole_part']:+.4f}, pinch={nL_htl_nw_ps['pinch']:+.4f})")
    print(f"  nL/(d_t alpha) [HTL EXACT SC+pinch]:   {nL_htl_nw_exact:+.4f} GeV^2 (np_SC={nL_htl_nw_np_sc:+.4f}, pinch_2D={nL_htl_nw_p_2d['pinch']:+.4f}, Landau_cut_np={landau_cont_nL:+.4f}, eta_rel={eta_rel_nL:.2e})")
    print(f"  nL/(d_t alpha) [HTL eq-Gamma EXACT]:   {nL_htl_eqG_exact:+.4f} GeV^2 (Hp_net_PS={nL_htl_eqG_ps['Hp_net']:+.4f})")
    print(f"  nL/(d_t alpha) [HTL QCD-like EXACT]:   {nL_htl_qcd_exact:+.4f} GeV^2 (Hp_net_PS={nL_htl_qcd_ps['Hp_net']:+.4f} — axial d_{{k0}} A_s != 0!)")
    print(f"  nL/(d_t alpha) [HTL eqG - QCD diff]:   {nL_htl_eqG_exact - nL_htl_qcd_exact:+.4f} GeV^2 (pure mL!=mR chiral shift!)")
    print(f"  nL/(d_t alpha) [HTL Gamma(k0) PS]:     {nL_htl_gE['total']:+.4f} GeV^2 (pinch={nL_htl_gE['pinch']:+.4f})")
    print(f"  jLz/(d_z alpha) [const Pi 2611]:       {jLz_const:+.4f} GeV^2")
    print(f"  jLz/(d_z alpha) [HTL pole-only PS]:    {jLz_htl_ps['total']:+.4f} GeV^2 (particle={jLz_htl_ps['particle_part']:+.4f}, hole={jLz_htl_ps['hole_part']:+.4f})")
    print(f"  jLz/(d_z alpha) [HTL EXACT SC]:        {jLz_htl_sc:+.4f} GeV^2 (Landau_cut={landau_cont_jLz:+.4f}, eta_rel={eta_rel_jLz:.2e})")
    print(f"  SM widths (GammaL=11, GammaR=12 GeV):  nL_exact={nL_sm_np_sc+nL_sm_p_2d['pinch']:+.4f} (QCD={nL_sm_qcd_np+nL_sm_qcd_p['pinch']:+.4f}, diff={nL_sm_np_sc+nL_sm_p_2d['pinch']-nL_sm_qcd_np-nL_sm_qcd_p['pinch']:+.4f}), jLz_exact={jLz_sm_sc:+.4f} (QCD={jLz_sm_qcd_sc:+.4f})")

    out["ctp_local_current_checks"] = {
        "mD_ref": mD_ref,
        "const_2611_g5_g75": {"analytic_nL": nL_2611, "full_2d_nL": nL_2611_2d, "analytic_jLz": jLz_2611, "full_2d_jLz": jLz_2611_2d},
        "narrow_width_g05_g075": {
            "const_2611_nL": nL_const_nw,
            "const_2611_jLz": jLz_const,
            "free_np_shifted_contour": nL_c_sc,
            "free_jLz_shifted_contour": jLz_c_free,
            "weak_momdep_ps": nL_weak_ps,
            "weak_momdep_np_shifted_contour": nL_weak_np_sc,
            "htl_pole_only_ps": nL_htl_nw_ps,
            "htl_exact_np_shifted_contour": nL_htl_nw_np_sc,
            "htl_exact_pinch_2d": nL_htl_nw_p_2d["pinch"],
            "htl_exact_landau_cut_pinch": nL_htl_nw_p_2d["landau_cut_pinch"],
            "htl_exact_total_nL": nL_htl_nw_exact,
            "htl_landau_continuum_nL": landau_cont_nL,
            "htl_eta_rel_err_nL": eta_rel_nL,
            "htl_equal_gamma_exact_nL": nL_htl_eqG_exact,
            "htl_equal_gamma_ps": nL_htl_eqG_ps,
            "htl_qcd_exact_nL": nL_htl_qcd_exact,
            "htl_qcd_ps": nL_htl_qcd_ps,
            "htl_eqG_minus_qcd_nL": nL_htl_eqG_exact - nL_htl_qcd_exact,
            "htl_gamma_of_k0_ps": nL_htl_gE,
            "jLz_htl_pole_only_ps": jLz_htl_ps,
            "jLz_htl_exact_shifted_contour": jLz_htl_sc,
            "jLz_htl_landau_continuum": landau_cont_jLz,
            "jLz_htl_eta_rel_err": eta_rel_jLz,
        },
        "sm_width_g11_g12": {
            "nL_np_shifted_contour": nL_sm_np_sc,
            "nL_pinch_2d": nL_sm_p_2d["pinch"],
            "nL_exact_total": nL_sm_np_sc + nL_sm_p_2d["pinch"],
            "nL_qcd_exact_total": nL_sm_qcd_np + nL_sm_qcd_p["pinch"],
            "nL_chiral_diff_vs_qcd": (nL_sm_np_sc + nL_sm_p_2d["pinch"]) - (nL_sm_qcd_np + nL_sm_qcd_p["pinch"]),
            "jLz_exact_shifted_contour": jLz_sm_sc,
            "jLz_qcd_shifted_contour": jLz_sm_qcd_sc,
        },
    }

    # Check exact numerical continuity equation across wall for full HTL!
    #   S_L^(2)(z) = d_z( j_L^{z(1)}(z) + v_w n_L^(1)(z) )  (verified to finite-diff accuracy!)
    # ------------------------------------------------------------------
    # CHECK 3: 1D Diffusion BVP — Convergence checks & Benchmark Delta n_L / n_L
    # ------------------------------------------------------------------
    print("\n[CHECK 3] Solving 1D EW-wall diffusion BVP (SC-HTL vs Full-Mix + convergence checks)...")
    # Standard benchmark: T=100 GeV, L_w T = 5, v_w = 0.10, m_0/T = 0.7 (70 GeV), Delta_theta = 0.15,
    # D = 6/T, Gamma_M(z) = 0.015 * m_t(z)^2 / T (standard top chirality-flip rate scale).
    # Also run on a fixed wall-interior evaluation grid decoupled from nz, so nz convergence is pure BVP discretization!
    def solve_one_case(
        L_w_T: float = 5.0,
        v_w: float = 0.10,
        m0_T: float = 0.70,
        dtheta: float = 0.15,
        D_T: float = 6.0,
        c_M: float = 0.015,
        mL_v: float = mL,
        mR_v: float = mR,
        nz: int = 1201,
        ZL_T: float = 400.0,
        ZR_T: float = 120.0,
        n_k: int = 36,
        n_ct: int = 16,
        k_max_T: float = 10.0,
        n_wall_ev: int = 81,
        modes: tuple[str, ...] = ("sc_asymp", "sc_htl", "full_mix", "full_mix_p", "weak_sc", "weak_mix"),
        check_scipy_bvp: bool = False,
        factor3: bool = False,
        gamma_reg: float = 11.5,
        reg_mode: str = "soft_gam",
        nd_frac_dm: float = 0.005,
        nd_lc_cut: float = 1e-4,
        nd_incl_hole: bool = True,
    ) -> dict:
        from scipy.interpolate import interp1d
        L_w = L_w_T / T
        D = D_T / T
        z = np.linspace(-ZL_T / T, ZR_T / T, nz)
        mD_z, mDp_z, mDpp_z, thp_z, thpp_z = wall_profile(z, L_w, m0_T * T, dtheta, factor3=factor3)
        GM_z = c_M * (mD_z * mD_z) / T

        # Fixed smooth wall-interior evaluation grid (decoupled from nz!)
        w_span = (6.5 / (3.0 if factor3 else 1.0)) * L_w
        z_ev = np.linspace(-w_span, w_span, n_wall_ev)
        mD_ev, mDp_ev, mDpp_ev, thp_ev, thpp_ev = wall_profile(z_ev, L_w, m0_T * T, dtheta, factor3=factor3)

        res_modes = {}
        z_probes = {"-Lw": -L_w, "-3Lw": -3.0 * L_w, "-D/2vw": -D / (2.0 * v_w)}
        for md in modes:
            g_use = 0.0 if md in ("sc_htl", "sc_htl_p", "weak_sc", "sc_asymp", "full_mix_nd") else gamma_reg
            md_call = "sc_htl" if md == "sc_htl_g" else md
            if md == "sc_htl_g":
                g_use = gamma_reg
            mom_ev = wall_frame_moments_and_sources(
                z_ev, mD_ev, mDp_ev, thp_ev, thpp_ev, mDpp_ev, T, v_w, mL_v, mR_v,
                mode=md_call, n_k=n_k, n_ct=n_ct, k_max_T=k_max_T,
                gamma_reg=g_use, reg_mode=reg_mode, nd_frac_dm=nd_frac_dm,
                nd_lc_cut=nd_lc_cut, nd_incl_hole=nd_incl_hole,
            )
            mom = {}
            for k_arr in ("S0", "S1", "S0_sc", "S1_sc", "S0_mix_even", "S1_mix_even", "S0_mix_odd", "S1_mix_odd"):
                mom[k_arr] = interp1d(z_ev, mom_ev[k_arr], kind="cubic", bounds_error=False, fill_value=0.0)(z)
            for k_arr in ("K1", "K5"):
                mom[k_arr] = interp1d(z_ev, mom_ev[k_arr], kind="cubic", bounds_error=False, fill_value=(float(mom_ev[k_arr][0]), float(mom_ev[k_arr][-1])))(z)
            bvp = solve_diffusion_bvp_fd(z, mom["S0"], mom["S1"], mom["K1"], mom["K5"], GM_z, D, v_w)
            bvp_err = None
            if check_scipy_bvp:
                nL_sp = solve_diffusion_bvp_scipy_check(z, bvp["S_eff"], bvp["Gamma_eff"], D, v_w)
                bvp_err = float(np.max(np.abs(nL_sp - bvp["nL"])) / max(np.max(np.abs(bvp["nL"])), 1e-30))
            probes = {k_p: float(np.interp(zp, z, bvp["nL"])) for k_p, zp in z_probes.items()}
            res_modes[md] = {
                "N_sym": bvp["N_sym"],
                "probes": probes,
                "max_abs_nL": float(np.max(np.abs(bvp["nL"]))),
                "S0_max": float(np.max(np.abs(mom["S0"]))),
                "S1_max": float(np.max(np.abs(mom["S1"]))),
                "S0_mix_even_max": float(np.max(np.abs(mom["S0_mix_even"]))),
                "S1_mix_even_max": float(np.max(np.abs(mom["S1_mix_even"]))),
                "S0_mix_odd_max": float(np.max(np.abs(mom["S0_mix_odd"]))),
                "S1_mix_odd_max": float(np.max(np.abs(mom["S1_mix_odd"]))),
                "K1_sym": float(mom["K1"][0]),
                "K1_over_K5_sym": float(mom["K1"][0] / max(mom["K5"][0], 1e-30)),
                "K1_over_K5_brk": float(mom["K1"][-1] / max(mom["K5"][-1], 1e-30)),
                "diag_counts": mom_ev["diag_counts"],
                "scipy_bvp_max_rel_diff": bvp_err,
            }
            if md == "full_mix":
                b_sc = solve_diffusion_bvp_fd(z, mom["S0_sc"], mom["S1_sc"], mom["K1"], mom["K5"], GM_z, D, v_w)
                b_me = solve_diffusion_bvp_fd(z, mom["S0_mix_even"], mom["S1_mix_even"], mom["K1"], mom["K5"], GM_z, D, v_w)
                b_mo = solve_diffusion_bvp_fd(z, mom["S0_mix_odd"], mom["S1_mix_odd"], mom["K1"], mom["K5"], GM_z, D, v_w)
                res_modes[md]["decomp_N_sym"] = {
                    "sc_part": b_sc["N_sym"],
                    "mix_even": b_me["N_sym"],
                    "mix_odd": b_mo["N_sym"],
                    "sum_check_rel_err": abs((b_sc["N_sym"] + b_me["N_sym"] + b_mo["N_sym"]) - bvp["N_sym"]) / max(abs(bvp["N_sym"]), 1e-30),
                }
                res_modes[md]["decomp_probes_mD2vw"] = {
                    "sc_part": float(np.interp(-D / (2.0 * v_w), z, b_sc["nL"])),
                    "mix_even": float(np.interp(-D / (2.0 * v_w), z, b_me["nL"])),
                    "mix_odd": float(np.interp(-D / (2.0 * v_w), z, b_mo["nL"])),
                }

        ref = res_modes["sc_htl"]
        ref_g = res_modes.get("sc_htl_g", ref)
        frac = {}
        for md, d_m in res_modes.items():
            frac[md] = {
                "dN_sym_over_N_sym_vs_sc_htl": (d_m["N_sym"] - ref["N_sym"]) / ref["N_sym"] if abs(ref["N_sym"]) > 1e-30 else None,
                "dN_sym_over_N_sym_vs_sc_htl_g": (d_m["N_sym"] - ref_g["N_sym"]) / ref_g["N_sym"] if abs(ref_g["N_sym"]) > 1e-30 else None,
                "dnL_over_nL_at_mD2vw_vs_sc_htl": (d_m["probes"]["-D/2vw"] - ref["probes"]["-D/2vw"]) / ref["probes"]["-D/2vw"] if abs(ref["probes"]["-D/2vw"]) > 1e-30 else None,
                "dnL_over_nL_at_mD2vw_vs_sc_htl_g": (d_m["probes"]["-D/2vw"] - ref_g["probes"]["-D/2vw"]) / ref_g["probes"]["-D/2vw"] if abs(ref_g["probes"]["-D/2vw"]) > 1e-30 else None,
                "dnL_over_nL_at_m3Lw_vs_sc_htl": (d_m["probes"]["-3Lw"] - ref["probes"]["-3Lw"]) / ref["probes"]["-3Lw"] if abs(ref["probes"]["-3Lw"]) > 1e-30 else None,
            }
        return {"params": {"L_w_T": L_w_T, "v_w": v_w, "m0_T": m0_T, "dtheta": dtheta, "D_T": D_T, "c_M": c_M, "mL": mL_v, "mR": mR_v, "nz": nz, "ZL_T": ZL_T, "ZR_T": ZR_T, "n_k": n_k, "n_ct": n_ct, "k_max_T": k_max_T, "n_wall_ev": n_wall_ev, "factor3": factor3, "gamma_reg": gamma_reg, "reg_mode": reg_mode}, "modes": res_modes, "fractional_vs_sc_htl": frac}

    # Fiducial run with scipy.integrate.solve_bvp independent cross-check!
    fid = solve_one_case(check_scipy_bvp=True, modes=("sc_asymp", "sc_htl", "sc_htl_g", "sc_htl_p", "full_mix", "full_mix_p", "weak_sc", "weak_mix"))
    out["fiducial_benchmark"] = fid
    print(f"  Fiducial (LwT=5, vw=0.10, m0/T=0.70, dtheta=0.15, DT=6, cM=0.015, ZL=400, nz=1201, exact Ap0b, K1/K5, gamma_reg=11.5 GeV):")
    for md in ("sc_asymp", "sc_htl", "sc_htl_g", "sc_htl_p", "full_mix", "full_mix_p", "weak_sc", "weak_mix"):
        d = fid["modes"][md]
        f0 = fid["fractional_vs_sc_htl"][md]["dN_sym_over_N_sym_vs_sc_htl"]
        fg = fid["fractional_vs_sc_htl"][md]["dN_sym_over_N_sym_vs_sc_htl_g"]
        print(f"    {md:12s}: N_sym={d['N_sym']:+.5e}, dN/sc0={f0:+.4%}, dN/scg={fg:+.4%}, neg={d['diag_counts']['Ap0b2_neg']}/{d['diag_counts']['Ap0b2_total']}, K1/K5=({d['K1_over_K5_sym']:.3f},{d['K1_over_K5_brk']:.3f}), bvp_err={d['scipy_bvp_max_rel_diff']:.2e}", flush=True)
    print(f"    full_mix decomp N_sym: {fid['modes']['full_mix']['decomp_N_sym']}", flush=True)

    # Regulator-sensitivity sweep for full_mix (Ap0b2 <= 0 coordinate locus vs SM thermal width!)
    print("\n[CHECK 3d] Thermal-width regulator sensitivity for Ap0b2 <= 0 locus (m_L != m_R):", flush=True)
    reg_sweep = []
    for rm in ("soft_gam", "abs_gam", "sqrt_abs_gam", "complex_re"):
        for g_r in (0.5, 2.0, 5.0, 11.5, 23.0):
            rr = solve_one_case(nz=601, n_wall_ev=81, n_k=28, n_ct=16, gamma_reg=g_r, reg_mode=rm, modes=("sc_htl", "sc_htl_g", "full_mix"))
            row = {
                "reg_mode": rm, "gamma_reg": g_r,
                "sc_htl_0": rr["modes"]["sc_htl"]["N_sym"],
                "sc_htl_g": rr["modes"]["sc_htl_g"]["N_sym"],
                "full_mix": rr["modes"]["full_mix"]["N_sym"],
                "dN_vs_sc0": rr["fractional_vs_sc_htl"]["full_mix"]["dN_sym_over_N_sym_vs_sc_htl"],
                "dN_vs_scg": rr["fractional_vs_sc_htl"]["full_mix"]["dN_sym_over_N_sym_vs_sc_htl_g"],
                "decomp": rr["modes"]["full_mix"]["decomp_N_sym"],
                "neg_counts": rr["modes"]["full_mix"]["diag_counts"],
            }
            reg_sweep.append(row)
            print(f"    {rm:12s} gam={g_r:4.1f}: sc_g={row['sc_htl_g']:+.5f}, fm={row['full_mix']:+.5f}, dN/sc0={row['dN_vs_sc0']:+.2%}, dN/scg={row['dN_vs_scg']:+.2%}", flush=True)
    out["regulator_sensitivity_sweep"] = reg_sweep

    # Strict zero-width non-degenerate limit (Gamma << Delta E_chiral) with exact on-shell Newton update + mL=mR control!
    fid_nd = solve_one_case(modes=("sc_htl", "full_mix_nd"), n_wall_ev=25, n_k=24, n_ct=12, nz=601, nd_frac_dm=0.005)
    fid_nd_dm1 = solve_one_case(modes=("sc_htl", "full_mix_nd"), n_wall_ev=25, n_k=24, n_ct=12, nz=601, nd_frac_dm=0.010)
    fid_nd_p = solve_one_case(modes=("sc_htl", "full_mix_nd"), n_wall_ev=25, n_k=24, n_ct=12, nz=601, nd_frac_dm=0.005, nd_incl_hole=False)
    fid_nd_ctrl = solve_one_case(mL_v=m_avg, mR_v=m_avg, modes=("sc_htl", "full_mix_nd"), n_wall_ev=25, n_k=24, n_ct=12, nz=601, nd_frac_dm=0.005)
    out["fiducial_nondegenerate_zero_width_limit"] = {
        "p_plus_h_dm05": fid_nd,
        "p_plus_h_dm10": fid_nd_dm1,
        "p_only_dm05": fid_nd_p,
        "mL_eq_mR_control": fid_nd_ctrl,
    }
    print(f"    full_mix_nd (p+h, dm=0.5%): N={fid_nd['modes']['full_mix_nd']['N_sym']:+.5f}, dN/sc0={fid_nd['fractional_vs_sc_htl']['full_mix_nd']['dN_sym_over_N_sym_vs_sc_htl']:+.2%}, empty={fid_nd['modes']['full_mix_nd']['diag_counts']}", flush=True)
    print(f"    full_mix_nd (p+h, dm=1.0%): N={fid_nd_dm1['modes']['full_mix_nd']['N_sym']:+.5f}, dN/sc0={fid_nd_dm1['fractional_vs_sc_htl']['full_mix_nd']['dN_sym_over_N_sym_vs_sc_htl']:+.2%}", flush=True)
    print(f"    full_mix_nd (p-only):       N={fid_nd_p['modes']['full_mix_nd']['N_sym']:+.5f}, dN/sc0={fid_nd_p['fractional_vs_sc_htl']['full_mix_nd']['dN_sym_over_N_sym_vs_sc_htl']:+.2%}", flush=True)
    print(f"    full_mix_nd (mL=mR ctrl):   N={fid_nd_ctrl['modes']['full_mix_nd']['N_sym']:+.5f} vs sc_htl={fid_nd_ctrl['modes']['sc_htl']['N_sym']:+.5f}, empty={fid_nd_ctrl['modes']['full_mix_nd']['diag_counts']}", flush=True)

    # Convergence checks (grid nz, domain [ZL, ZR], wall nodes n_wall_ev, momentum grid (n_k, n_ct), cutoff k_max_T)!
    conv_table = []
    for label, kw in [
        ("nz=601, nwall=81, ZL=400, nk=36, nct=16, km=10", dict(nz=601, n_wall_ev=81, ZL_T=400.0, ZR_T=120.0, n_k=36, n_ct=16, k_max_T=10.0)),
        ("nz=1201, nwall=81 (fiducial)", dict(nz=1201, n_wall_ev=81, ZL_T=400.0, ZR_T=120.0, n_k=36, n_ct=16, k_max_T=10.0)),
        ("nz=2401, nwall=81", dict(nz=2401, n_wall_ev=81, ZL_T=400.0, ZR_T=120.0, n_k=36, n_ct=16, k_max_T=10.0)),
        ("nwall=41, nz=1201", dict(nz=1201, n_wall_ev=41, ZL_T=400.0, ZR_T=120.0, n_k=36, n_ct=16, k_max_T=10.0)),
        ("nwall=121, nz=1201", dict(nz=1201, n_wall_ev=121, ZL_T=400.0, ZR_T=120.0, n_k=36, n_ct=16, k_max_T=10.0)),
        ("ZL=600, ZR=180, nz=1801", dict(nz=1801, n_wall_ev=81, ZL_T=600.0, ZR_T=180.0, n_k=36, n_ct=16, k_max_T=10.0)),
        ("nk=64, nct=24, nz=1201", dict(nz=1201, n_wall_ev=81, ZL_T=400.0, ZR_T=120.0, n_k=64, n_ct=24, k_max_T=10.0)),
        ("kmax=16, nk=48, nz=1201", dict(nz=1201, n_wall_ev=81, ZL_T=400.0, ZR_T=120.0, n_k=48, n_ct=16, k_max_T=16.0)),
    ]:
        c = solve_one_case(modes=("sc_htl", "sc_htl_g", "full_mix"), **kw)
        conv_table.append({
            "label": label,
            "sc_htl_N_sym": c["modes"]["sc_htl"]["N_sym"],
            "sc_htl_g_N_sym": c["modes"]["sc_htl_g"]["N_sym"],
            "full_mix_N_sym": c["modes"]["full_mix"]["N_sym"],
            "dN_over_N_vs_sc0": c["fractional_vs_sc_htl"]["full_mix"]["dN_sym_over_N_sym_vs_sc_htl"],
            "dN_over_N_vs_scg": c["fractional_vs_sc_htl"]["full_mix"]["dN_sym_over_N_sym_vs_sc_htl_g"],
            "dnL_over_nL_mD2vw_vs_scg": c["fractional_vs_sc_htl"]["full_mix"]["dnL_over_nL_at_mD2vw_vs_sc_htl_g"],
        })
    out["convergence_table"] = conv_table
    print("\n[CHECK 3b] Convergence table:")
    for row in conv_table:
        print(f"  {row['label']:48s}: sc0={row['sc_htl_N_sym']:+.5f}, scg={row['sc_htl_g_N_sym']:+.5f}, fm={row['full_mix_N_sym']:+.5f}, dN/scg={row['dN_over_N_vs_scg']:+.4%}")

    # QCD-like control test for diffusion BVP (mL = mR = m_avg => full_mix == sc_htl_g to machine precision!)
    qcd_bvp = solve_one_case(mL_v=m_avg, mR_v=m_avg, modes=("sc_htl", "sc_htl_g", "full_mix"))
    qcd_rel = qcd_bvp["fractional_vs_sc_htl"]["full_mix"]["dN_sym_over_N_sym_vs_sc_htl_g"]
    out["qcd_bvp_control_rel_diff"] = qcd_rel
    print(f"\n[CHECK 3c] QCD-like BVP control (mL=mR, matching gamma_reg=11.5): (full_mix - sc_htl_g)/sc_htl_g = {qcd_rel:.3e} (must be 0!)")
    assert abs(qcd_rel) < 1e-12

    # ------------------------------------------------------------------
    # CHECK 4: Sensitivity Scans (L_w T, v_w, m_0/T, Delta_theta, c_M, D T, piT scale, 2611 wall!)
    # ------------------------------------------------------------------
    print("\n[CHECK 4] Running parameter sensitivity scans...")
    scans: dict = {}

    # Scan settings (resolve the m_D ~ 15 GeV threshold cleanly with n_wall_ev=65!):
    sk = dict(nz=481, n_wall_ev=65, n_k=28, n_ct=12)

    scans["L_w_T"] = []
    for lw in (3.0, 5.0, 8.0, 12.0, 15.0):
        mds = ("sc_htl", "sc_htl_g", "full_mix", "full_mix_p", "weak_mix") if lw in (3.0, 5.0, 12.0) else ("sc_htl", "sc_htl_g", "full_mix", "full_mix_p")
        r = solve_one_case(L_w_T=lw, modes=mds, **sk)
        scans["L_w_T"].append({"L_w_T": lw, "sc_htl_N_sym": r["modes"]["sc_htl"]["N_sym"], "sc_htl_g_N_sym": r["modes"]["sc_htl_g"]["N_sym"], "full_mix_N_sym": r["modes"]["full_mix"]["N_sym"],
                               "dN_over_N_full_vs_scg": r["fractional_vs_sc_htl"]["full_mix"]["dN_sym_over_N_sym_vs_sc_htl_g"],
                               "dN_over_N_full_vs_sc0": r["fractional_vs_sc_htl"]["full_mix"]["dN_sym_over_N_sym_vs_sc_htl"],
                               "dN_over_N_part_vs_scg": r["fractional_vs_sc_htl"]["full_mix_p"]["dN_sym_over_N_sym_vs_sc_htl_g"],
                               "dN_over_N_weak_vs_sc0": r["fractional_vs_sc_htl"]["weak_mix"]["dN_sym_over_N_sym_vs_sc_htl"] if "weak_mix" in mds else None})
    print("  [scan] L_w_T done (vs scg):", [(d["L_w_T"], f"{d['dN_over_N_full_vs_scg']:+.3%}") for d in scans["L_w_T"]], flush=True)

    scans["v_w"] = []
    for vw in (0.05, 0.10, 0.20, 0.35, 0.50):
        ZL = max(400.0, 7.0 * 6.0 / vw)
        r = solve_one_case(v_w=vw, ZL_T=ZL, modes=("sc_htl", "sc_htl_g", "full_mix", "full_mix_p"), **sk)
        scans["v_w"].append({"v_w": vw, "sc_htl_N_sym": r["modes"]["sc_htl"]["N_sym"], "sc_htl_g_N_sym": r["modes"]["sc_htl_g"]["N_sym"], "full_mix_N_sym": r["modes"]["full_mix"]["N_sym"],
                             "dN_over_N_full_vs_scg": r["fractional_vs_sc_htl"]["full_mix"]["dN_sym_over_N_sym_vs_sc_htl_g"],
                             "dN_over_N_part_vs_scg": r["fractional_vs_sc_htl"]["full_mix_p"]["dN_sym_over_N_sym_vs_sc_htl_g"],
                             "dnL_mD2vw_vs_scg": r["fractional_vs_sc_htl"]["full_mix"]["dnL_over_nL_at_mD2vw_vs_sc_htl_g"]})
    print("  [scan] v_w done (vs scg):", [(d["v_w"], f"{d['dN_over_N_full_vs_scg']:+.3%}") for d in scans["v_w"]], flush=True)

    scans["m0_T"] = []
    for m0t in (0.3, 0.5, 0.7, 1.0, 1.5, 2.4):
        r = solve_one_case(m0_T=m0t, modes=("sc_htl", "sc_htl_g", "full_mix", "full_mix_p"), **sk)
        scans["m0_T"].append({"m0_T": m0t, "sc_htl_N_sym": r["modes"]["sc_htl"]["N_sym"], "sc_htl_g_N_sym": r["modes"]["sc_htl_g"]["N_sym"], "full_mix_N_sym": r["modes"]["full_mix"]["N_sym"],
                              "dN_over_N_full_vs_scg": r["fractional_vs_sc_htl"]["full_mix"]["dN_sym_over_N_sym_vs_sc_htl_g"],
                              "dN_over_N_part_vs_scg": r["fractional_vs_sc_htl"]["full_mix_p"]["dN_sym_over_N_sym_vs_sc_htl_g"]})
    print("  [scan] m0_T done (vs scg):", [(d["m0_T"], f"{d['dN_over_N_full_vs_scg']:+.3%}") for d in scans["m0_T"]], flush=True)

    scans["dtheta"] = []
    for dt in (0.05, 0.15, 0.30, 0.50):
        r = solve_one_case(dtheta=dt, modes=("sc_htl", "sc_htl_g", "full_mix"), **sk)
        scans["dtheta"].append({"dtheta": dt, "dN_over_N_full_vs_scg": r["fractional_vs_sc_htl"]["full_mix"]["dN_sym_over_N_sym_vs_sc_htl_g"]})
    print("  [scan] dtheta done", flush=True)

    scans["D_T"] = []
    for dt_c in (3.0, 6.0, 12.0):
        r = solve_one_case(D_T=dt_c, ZL_T=max(400.0, 70.0 * dt_c), modes=("sc_htl", "sc_htl_g", "full_mix"), **sk)
        scans["D_T"].append({"D_T": dt_c, "dN_over_N_full_vs_scg": r["fractional_vs_sc_htl"]["full_mix"]["dN_sym_over_N_sym_vs_sc_htl_g"]})
    print("  [scan] D_T done", flush=True)

    scans["c_M"] = []
    for cm in (0.005, 0.015, 0.05):
        r = solve_one_case(c_M=cm, modes=("sc_htl", "sc_htl_g", "full_mix"), **sk)
        scans["c_M"].append({"c_M": cm, "dN_over_N_full_vs_scg": r["fractional_vs_sc_htl"]["full_mix"]["dN_sym_over_N_sym_vs_sc_htl_g"]})
    print("  [scan] c_M done", flush=True)

    # Additional benchmarks: mu = pi T couplings, and 2611.38991 wall (LwT=50 with tanh(3z/Lw), m0/T=0.70, 2.40)
    r_piT = solve_one_case(mL_v=sm_piT["mL"], mR_v=sm_piT["mR"], modes=("sc_htl", "sc_htl_g", "full_mix", "full_mix_p"), **sk)
    r_2611_07 = solve_one_case(L_w_T=50.0, m0_T=0.70, factor3=True, modes=("sc_htl", "sc_htl_g", "full_mix"), **sk)
    r_2611_24 = solve_one_case(L_w_T=50.0, m0_T=2.40, factor3=True, modes=("sc_htl", "sc_htl_g", "full_mix"), **sk)
    # Larger BSM chiral splitting scan (e.g. dm^2/T^2 = 0.05, 0.10, 0.20)
    scans["chiral_splitting_dm2_T2"] = []
    for dm2 in (0.0, 0.01, 0.028, 0.05, 0.10, 0.20):
        mL_s = math.sqrt(max(sm_EW["mL2_over_T2"] - 0.5 * (dm2 - sm_EW["dm2_over_T2"]), 0.05)) * T
        mR_s = math.sqrt(mL_s * mL_s / (T * T) + dm2) * T
        r = solve_one_case(mL_v=mL_s, mR_v=mR_s, modes=("sc_htl", "sc_htl_g", "full_mix", "full_mix_p"), **sk)
        scans["chiral_splitting_dm2_T2"].append({
            "dm2_over_T2": dm2, "mL": mL_s, "mR": mR_s,
            "dN_over_N_full_vs_scg": r["fractional_vs_sc_htl"]["full_mix"]["dN_sym_over_N_sym_vs_sc_htl_g"],
            "dN_over_N_full_vs_sc0": r["fractional_vs_sc_htl"]["full_mix"]["dN_sym_over_N_sym_vs_sc_htl"],
            "dN_over_N_part_vs_scg": r["fractional_vs_sc_htl"]["full_mix_p"]["dN_sym_over_N_sym_vs_sc_htl_g"],
            "decomp": r["modes"]["full_mix"]["decomp_N_sym"],
            "neg_counts": r["modes"]["full_mix"]["diag_counts"],
        })
    print("  [scan] chiral_splitting done (vs scg):", [(d["dm2_over_T2"], f"{d['dN_over_N_full_vs_scg']:+.3%}") for d in scans["chiral_splitting_dm2_T2"]], flush=True)

    out["scans"] = scans
    out["extra_benchmarks"] = {
        "piT_scale": r_piT["fractional_vs_sc_htl"]["full_mix"],
        "wall_2611_m0_07": r_2611_07["fractional_vs_sc_htl"]["full_mix"],
        "wall_2611_m0_24": r_2611_24["fractional_vs_sc_htl"]["full_mix"],
    }

    # ------------------------------------------------------------------
    # CHECK 5: Diagnostic — Effect of inserting the finite-width CTP
    #          local source v_w d_z n_L^(1)(z) (2611.38991 extended!)
    #          into the 1D diffusion BVP, AND v_w -> 0 equilibrium check!
    # ------------------------------------------------------------------
    print("\n[CHECK 5] Diagnostic: local finite-width CTP source v_w d_z n_L^(1)(z) vs SC-HTL...")
    L_w = 5.0 / T
    D = 6.0 / T
    v_w = 0.10
    z = np.linspace(-400.0 / T, 120.0 / T, 601)
    mD_z, mDp_z, mDpp_z, thp_z, thpp_z = wall_profile(z, L_w, 0.70 * T, 0.15)
    GM_z = 0.015 * mD_z * mD_z / T
    mom_sc = wall_frame_moments_and_sources(z, mD_z, mDp_z, thp_z, thpp_z, mDpp_z, T, v_w, mL, mR, mode="sc_htl", n_k=36, n_ct=16)
    bvp_sc = solve_diffusion_bvp_fd(z, mom_sc["S0"], mom_sc["S1"], mom_sc["K1"], mom_sc["K5"], GM_z, D, v_w)

    # Evaluate local CTP n_L^(1)(z) / (d_t alpha) across the wall (for 3 cases: const-2611, HTL equal-Gamma, HTL SM-Gamma)
    # Using exact pole-sum with 1 color (consistent with mom_sc 1 color!)
    # Sample 25 points inside the wall (|z| <= 4 L_w) using EXACT shifted-contour HTL + pinch!
    z_sub = np.linspace(-4.0 * L_w, 4.0 * L_w, 21)
    def exact_K_nL(mD_val, mLv, mRv, gLv, gRv):
        if mD_val < 1e-3:
            return 0.0
        np_v = htl_nonpinch_shifted_contour(mD_val, mLv, mRv, gLv, gRv, T, "nL", "htl", eta_T=0.5, n_k=48, n_z=48)
        p_v = nL_coeff_full_2d_integral(mD_val, mLv, mRv, lambda e, k: gLv, lambda e, k: gRv, T, "htl", True, 12.0, 28, 8)["pinch"]
        return np_v + p_v
    K_const_sm = np.array([nL_coeff_const_2611_analytic(max(float(m), 1e-3), 11.0, 12.0, T) for m in np.interp(z_sub, z, mD_z)])
    K_htl_sm = np.array([exact_K_nL(float(m), mL, mR, 11.0, 12.0) for m in np.interp(z_sub, z, mD_z)])
    K_htl_eq = np.array([exact_K_nL(float(m), mL, mR, 11.0, 11.0) for m in np.interp(z_sub, z, mD_z)])
    K_htl_qcd = np.array([exact_K_nL(float(m), m_avg, m_avg, 11.0, 11.0) for m in np.interp(z_sub, z, mD_z)])
    # Also the purely chiral-mixing finite-width part: dK_mix = K_htl_sm - K_htl_qcd (vanishes identically when mL=mR, gL=gR!)
    diag_ctp = {}
    for label, K_sub in [
        ("const_2611_g11_g12", K_const_sm),
        ("htl_sm_g11_g12", K_htl_sm),
        ("htl_eqG_g11_g11_Zterm", K_htl_eq),
        ("htl_mix_diff_vs_qcd", K_htl_sm - K_htl_qcd),
    ]:
        K_z = np.interp(z, z_sub, K_sub, left=float(K_sub[0]), right=float(K_sub[-1]))
        # Non-equilibrium local density n_L^(1)(z) = K_z * (v_w * theta'(z))
        # (NOTE: static current j_L^{z(1)}(z) = K_j * theta'(z) exists even at v_w=0 and cancels in equilibrium!)
        nL_loc = K_z * (v_w * thp_z)
        S_ctp_dt = np.gradient(v_w * nL_loc, z, edge_order=2)  # d_t n_L^(1) = v_w d_z n_L^(1) (O(v_w^2)!)
        bvp_dt = solve_diffusion_bvp_fd(z, S_ctp_dt, np.zeros_like(z), mom_sc["K1"], mom_sc["K5"], GM_z, D, v_w)
        # Also test inserting +Gamma_eff * nL_loc (if interpreted as relaxation of local excess toward 0, O(v_w)!)
        bvp_rel = solve_diffusion_bvp_fd(z, -bvp_sc["Gamma_eff"] * nL_loc, np.zeros_like(z), mom_sc["K1"], mom_sc["K5"], GM_z, D, v_w)
        diag_ctp[label] = {
            "max_abs_nL_loc": float(np.max(np.abs(nL_loc))),
            "N_sym_from_vt_dnL": bvp_dt["N_sym"],
            "ratio_vt_dnL_over_SC_HTL": bvp_dt["N_sym"] / bvp_sc["N_sym"],
            "N_sym_from_Gamma_nL": bvp_rel["N_sym"],
            "ratio_Gamma_nL_over_SC_HTL": bvp_rel["N_sym"] / bvp_sc["N_sym"],
            "max_S_ctp_dt_over_S0_sc": float(np.max(np.abs(S_ctp_dt)) / max(np.max(np.abs(mom_sc["S0"])), 1e-30)),
        }
        print(f"  {label:24s}: N_sym(v_w d_z nL^(1))/SC-HTL = {bvp_dt['N_sym']/bvp_sc['N_sym']:+.4%},  N_sym(-Gamma nL^(1))/SC-HTL = {bvp_rel['N_sym']/bvp_sc['N_sym']:+.4%}")

    # Check wall-center j_L^{z(1)} and S_L^(2)(0) = d_z j_L^z|_{z=0} comparing const-2611 vs HTL!
    mD_0 = 35.0
    mDp_0 = 35.0 / L_w
    thp_0 = -0.15 / (2.0 * L_w)  # alpha' = -theta'
    dm_c = 0.01 * mD_0
    wall_center_jLz = {}
    for lab, mLv, mRv, gLv, gRv in [
        ("const_2611_g11_g12", 0.0, 0.0, 11.0, 12.0),
        ("htl_sm_g11_g12", mL, mR, 11.0, 12.0),
        ("htl_qcd_g11_g11", m_avg, m_avg, 11.0, 11.0),
    ]:
        kjm = htl_nonpinch_shifted_contour(mD_0 - dm_c, mLv, mRv, gLv, gRv, T, "jLz", "htl", eta_T=0.5, n_k=48, n_z=48)
        kjp = htl_nonpinch_shifted_contour(mD_0 + dm_c, mLv, mRv, gLv, gRv, T, "jLz", "htl", eta_T=0.5, n_k=48, n_z=48)
        wall_center_jLz[lab] = {
            "Kj_at_mD35_GeV2": 0.5 * (kjm + kjp),
            "dz_jLz_at_z0_GeV4": (kjp - kjm) / (2.0 * dm_c) * mDp_0 * thp_0,
        }
    out["wall_center_static_current_div"] = wall_center_jLz

    # Check v_w -> 0 equilibrium limit of static current (at v_w = 0, S_0 = S_1 = 0, so n_L = 0!)
    mom_v0 = wall_frame_moments_and_sources(z, mD_z, mDp_z, thp_z, thpp_z, mDpp_z, T, 0.0, mL, mR, mode="full_mix", n_k=24, n_ct=12)
    out["vw0_equilibrium_check"] = {"max_abs_S0": float(np.max(np.abs(mom_v0["S0"]))), "max_abs_S1": float(np.max(np.abs(mom_v0["S1"])))}
    out["diagnostic_ctp_local_in_bvp"] = diag_ctp

    # Print summary of scans
    print("\n--- Scan summary: Delta N_sym / N_sym (full_mix vs sc_htl_g, gamma_reg=11.5 GeV) ---")
    print("  L_w T:", [(d["L_w_T"], f"{d['dN_over_N_full_vs_scg']:+.3%}") for d in scans["L_w_T"]])
    print("  v_w:  ", [(d["v_w"], f"{d['dN_over_N_full_vs_scg']:+.3%}") for d in scans["v_w"]])
    print("  m0/T: ", [(d["m0_T"], f"{d['dN_over_N_full_vs_scg']:+.3%}") for d in scans["m0_T"]])
    print("  dm2:  ", [(d["dm2_over_T2"], f"{d['dN_over_N_full_vs_scg']:+.3%}") for d in scans["chiral_splitting_dm2_T2"]])
    print(f"  piT scale: {r_piT['fractional_vs_sc_htl']['full_mix']['dN_sym_over_N_sym_vs_sc_htl_g']:+.3%} (vs sc0: {r_piT['fractional_vs_sc_htl']['full_mix']['dN_sym_over_N_sym_vs_sc_htl']:+.3%})")
    print(f"  2611 wall (LwT=50, tanh(3z/Lw)): m0/T=0.7 -> {r_2611_07['fractional_vs_sc_htl']['full_mix']['dN_sym_over_N_sym_vs_sc_htl_g']:+.3%}, m0/T=2.4 -> {r_2611_24['fractional_vs_sc_htl']['full_mix']['dN_sym_over_N_sym_vs_sc_htl_g']:+.3%}")
    print(f"  v_w=0 check: max|S0|={out['vw0_equilibrium_check']['max_abs_S0']:.2e}, max|S1|={out['vw0_equilibrium_check']['max_abs_S1']:.2e}")

    out["runtime_seconds"] = round(time.time() - t0, 2)
    out_path = Path("submission/PC-003391/numerical_results.json")
    out_path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nSaved {out_path} in {out['runtime_seconds']} s")
    return out


if __name__ == "__main__":
    run_benchmark_and_checks()

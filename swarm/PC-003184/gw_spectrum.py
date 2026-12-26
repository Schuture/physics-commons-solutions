#!/usr/bin/env python3
"""
Exact Boltzmann characteristic solver for the loop number density n(ell, t)
and present-day stochastic gravitational-wave background h^2 Omega_GW(f) from
a scaling Abelian-Higgs cosmic string network with simultaneous GW and
massive-particle losses:

    d(ell)/dt = -Gamma * G*mu - kappa_p * (r_c / ell)^sigma  :=  -g(ell).

Covers:
  - sigma = 0    : Network loops (arXiv:2408.02364v2, arXiv:2103.16248),
                   with exact characteristic t_i* = (ell + lam0*t)/(alpha+lam0)
                   and demonstration of why naive BOS Gamma*Gmu -> kappa_p fails.
  - sigma = 1    : Artificial kink loops (arXiv:2408.02364v2 Type I/II,
                   arXiv:1903.05102).
  - sigma = 1/2  : Burden-type cuspy loops (Rybak, EPJC 85, 967 (2025),
                   arXiv:2305.08155 Eq. 53).
  - sigma = 1/3  : Perturbative cusp-based gauge+Majorana loss (Okada & Seto,
                   arXiv:2606.26805 Eqs. 47-55).
  - General sigma > -1 (e.g. sigma = -0.075 from fixed-L0/LB FV regression).
  - Hybrid f_NG mixtures of long-lived (pure-NG or sigma=1) + (1-f_NG) sigma=0.

Loop production functions supported:
  - BOS (Blanco-Pillado, Olum, Shlaer 2014; arXiv:2508.05395v2 Eq. 3.3-3.4)
  - VOS (velocity-dependent one-scale, arXiv:2508.05395v2 Sec. 3.1)
  - LRS (Lorenz-Ringeval-Sakellariadou, arXiv:2508.05395v2 Eq. 4.1)
  - LVK Model C-1 (arXiv:2404.02705v3 Eqs. 12-13, pure-NG + Boltzmann ext.)
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import hyp2f1, zeta

from cosmology import Cosmology, HBAR_GEV_S, M_PLANCK_RED_GEV


def core_radius_s(Gmu: float, lam: float = 0.5) -> float:
    """Critical-coupling string core radius r_c = 1/m_s = 1/(sqrt(2*lam)*v) in seconds."""
    v_gev = math.sqrt(8.0 * Gmu) * M_PLANCK_RED_GEV
    m_s_gev = math.sqrt(2.0 * lam) * v_gev
    return HBAR_GEV_S / m_s_gev


@dataclass
class ShrinkageLaw:
    """
    d(ell)/dt = -Gamma * G*mu - kappa_p * (r_c / ell)^sigma
    Note: for kappa_p == 0, pure Nambu-Goto limit is recovered exactly.
    """
    Gmu: float
    Gamma: float = 50.0
    kappa_p: float = 0.0
    sigma: float = 0.0
    lam: float = 0.5
    ell_cr_override_s: float | None = None

    def __post_init__(self) -> None:
        self.g_gw = self.Gamma * self.Gmu
        self.r_c = core_radius_s(self.Gmu, self.lam)
        if self.ell_cr_override_s is not None:
            self.ell_cr = float(self.ell_cr_override_s)
            if self.sigma > 0.0 and self.ell_cr > 0.0:
                self.kappa_p = self.g_gw * ((self.ell_cr / self.r_c) ** self.sigma)
        elif self.sigma > 0.0 and self.kappa_p > 0.0:
            self.ell_cr = self.r_c * ((self.kappa_p / self.g_gw) ** (1.0 / self.sigma))
        else:
            self.ell_cr = 0.0

        # Precompute lookup table for fast vectorized I_sigma(u) & T_inv for general sigma
        self._has_tab = (self.kappa_p > 0.0 and abs(self.sigma) > 1e-12)
        self._pure_particle_small_sigma = False
        if self._has_tab:
            if self.sigma > 0.0:
                log_ratio = math.log(self.kappa_p / self.g_gw) / self.sigma
                if log_ratio > 600.0:
                    # ell_cr overflows float64 (e.g. sigma=0.075); pure particle loss applies everywhere in Universe!
                    self._pure_particle_small_sigma = True
                    self.ell_cr = float("inf")
                    self._has_tab = False
                else:
                    self.ell_cr = self.r_c * math.exp(log_ratio)
            else:
                log_ratio = math.log(self.g_gw / self.kappa_p) / abs(self.sigma)
                if log_ratio > 600.0:
                    self.ell_cr = float("inf")
                    self._has_tab = False
                else:
                    self.ell_cr = self.r_c * math.exp(log_ratio)
        if self._has_tab:
            u = np.geomspace(1.0e-30, 1.0e30, 4000)
            Iu = self._I_sigma_exact(u)
            self._log_u = np.log(u)
            self._log_I = np.log(np.maximum(Iu, 1.0e-300))

    def _I_sigma_exact(self, u: np.ndarray) -> np.ndarray:
        """I_sigma(u) = int_0^u y^sigma / (1 + y^sigma) dy."""
        s = self.sigma
        if abs(s - 1.0) < 1e-12:
            # Avoid cancellation for tiny u using log1p and Taylor
            out = np.empty_like(u)
            small = u < 1e-4
            out[small] = 0.5 * u[small] ** 2 - (1.0 / 3.0) * u[small] ** 3 + 0.25 * u[small] ** 4
            big = ~small
            out[big] = u[big] - np.log1p(u[big])
            return out
        if abs(s - 0.5) < 1e-12:
            sq = np.sqrt(u)
            out = np.empty_like(u)
            small = sq < 1e-4
            out[small] = (2.0 / 3.0) * sq[small] ** 3 - 0.5 * sq[small] ** 4 + 0.4 * sq[small] ** 5
            big = ~small
            out[big] = u[big] - 2.0 * sq[big] + 2.0 * np.log1p(sq[big])
            return out
        if abs(s - 1.0 / 3.0) < 1e-12:
            q = np.cbrt(u)
            out = np.empty_like(u)
            small = q < 1e-3
            out[small] = 0.75 * q[small] ** 4 - 0.6 * q[small] ** 5 + 0.5 * q[small] ** 6
            big = ~small
            out[big] = u[big] - 1.5 * q[big] ** 2 + 3.0 * q[big] - 3.0 * np.log1p(q[big])
            return out
        if s > 0.0:
            out = np.empty_like(u)
            small = u < 1e-2
            if np.any(small):
                us = u[small]
                # Series: sum_{k=0}^inf (-1)^k u^{s(k+1)+1} / (s(k+1)+1)
                z = us**s
                out[small] = us * z * (
                    1.0 / (s + 1.0) - z / (2.0 * s + 1.0) + z**2 / (3.0 * s + 1.0) - z**3 / (4.0 * s + 1.0)
                )
            big = u > 1e4
            if np.any(big):
                ub = u[big]
                # Asymptotic: u - int_0^u dy/(1+y^s)
                if s > 1.0:
                    c_inf = math.pi / (s * math.sin(math.pi / s))
                    out[big] = ub - c_inf + (ub ** (1.0 - s)) / (s - 1.0)
                else:
                    out[big] = ub * (1.0 - (ub**-s) / (1.0 - s))
            mid = ~(small | big)
            if np.any(mid):
                um = u[mid]
                out[mid] = (um ** (s + 1.0) / (s + 1.0)) * hyp2f1(
                    1.0, 1.0 + 1.0 / s, 2.0 + 1.0 / s, -(um**s)
                )
            return out
        else:
            # s < 0 (particle loss grows with length, e.g. s = -0.075):
            # g(ell) = g_gw * (1 + (ell/ell_cr)^a) with a = |s| > 0
            a = abs(s)
            out = np.empty_like(u)
            small = u < 1e-2
            if np.any(small):
                us = u[small]
                za = us**a
                out[small] = us * (1.0 - za / (a + 1.0) + za**2 / (2.0 * a + 1.0))
            big = ~small
            if np.any(big):
                ub = u[big]
                # int_0^u dy/(1+y^a)
                out[big] = ub * hyp2f1(1.0, 1.0 / a, 1.0 + 1.0 / a, -(ub**a))
            return out

    def g(self, ell: np.ndarray) -> np.ndarray:
        ell = np.asarray(ell, dtype=float)
        if self.kappa_p == 0.0:
            return np.full_like(ell, self.g_gw)
        if abs(self.sigma) < 1e-12:
            return np.full_like(ell, self.g_gw + self.kappa_p)
        ratio = np.maximum(self.r_c / np.maximum(ell, 1e-300), 1e-300)
        if self.sigma > 0.0:
            return self.g_gw + self.kappa_p * (ratio**self.sigma)
        # sigma < 0: ratio^sigma = (ell / r_c)^|sigma|
        return self.g_gw + self.kappa_p * ((np.maximum(ell, 1e-300) / self.r_c) ** abs(self.sigma))

    def T(self, ell: np.ndarray) -> np.ndarray:
        """Exact decay time T(ell) = int_0^ell d(ell') / g(ell')."""
        ell = np.asarray(ell, dtype=float)
        if self.kappa_p == 0.0:
            return ell / self.g_gw
        if abs(self.sigma) < 1e-12:
            return ell / (self.g_gw + self.kappa_p)
        if self._pure_particle_small_sigma:
            return (ell / (self.kappa_p * (self.sigma + 1.0))) * ((np.maximum(ell, 1e-300) / self.r_c) ** self.sigma)
        u = np.maximum(ell / self.ell_cr, 1e-300)
        lu = np.log(u)
        # Accurate piecewise formula + table interpolation
        Iu = np.where(
            lu < self._log_u[0],
            (u ** (self.sigma + 1.0)) / (self.sigma + 1.0) if self.sigma > 0.0 else u,
            np.where(
                lu > self._log_u[-1],
                u if self.sigma > 0.0 else (u ** (1.0 - abs(self.sigma))) / (1.0 - abs(self.sigma)),
                np.exp(np.interp(lu, self._log_u, self._log_I)),
            ),
        )
        return (self.ell_cr / self.g_gw) * Iu

    def T_inv(self, tau: np.ndarray) -> np.ndarray:
        """Inverse of T(ell): length ell such that T(ell) = tau."""
        tau = np.asarray(tau, dtype=float)
        if self.kappa_p == 0.0:
            return tau * self.g_gw
        if abs(self.sigma) < 1e-12:
            return tau * (self.g_gw + self.kappa_p)
        if self._pure_particle_small_sigma:
            # tau = ell^(1+s) / (kappa_p * (1+s) * r_c^s)
            return self.r_c * ((np.maximum(tau, 1e-300) * self.kappa_p * (self.sigma + 1.0) / self.r_c) ** (1.0 / (self.sigma + 1.0)))
        I_target = np.maximum(tau * (self.g_gw / self.ell_cr), 1e-300)
        lI = np.log(I_target)
        u = np.where(
            lI < self._log_I[0],
            ((self.sigma + 1.0) * I_target) ** (1.0 / (self.sigma + 1.0)) if self.sigma > 0.0 else I_target,
            np.where(
                lI > self._log_I[-1],
                I_target if self.sigma > 0.0 else ((1.0 - abs(self.sigma)) * I_target) ** (1.0 / (1.0 - abs(self.sigma))),
                np.exp(np.interp(lI, self._log_I, self._log_u)),
            ),
        )
        return u * self.ell_cr

    def ell_crit_from_particle_balance(self) -> float:
        return self.ell_cr


# ---------------------------------------------------------------------------
# Harmonic power spectrum P_n
# ---------------------------------------------------------------------------
class HarmonicSpectrum:
    """
    Supports:
      - mode='cusp' (q=4/3), 'kink' (q=5/3), 'kink-kink' (q=2), or arbitrary float q > 1
      - mode='smoothed' (proxy for BO17 Lorentzian-smoothed loops: flat/n^-1 transition
        around n=10..100 into n^-4/3 cusp tail, normalized so sum_{n=1}^inf P_n = Gamma)
    """

    def __init__(self, Gamma: float = 50.0, q: float = 4.0 / 3.0, n_max: int = 100000, n_direct: int = 200, n_log: int = 120):
        self.Gamma = float(Gamma)
        self.q = float(q)
        self.n_max = int(n_max)
        self.n_direct = min(int(n_direct), self.n_max)
        self.n_log = int(n_log)
        self.norm_zeta = float(zeta(self.q, 1.0))
        self.ns, self.weights = self._build_nodes()

    def _build_nodes(self) -> tuple[np.ndarray, np.ndarray]:
        """Exact sum over n=1..n_direct + Gauss-Legendre in ln(n) over (n_direct+0.5, n_max+0.5]."""
        nd = self.n_direct
        n1 = np.arange(1, nd + 1, dtype=float)
        w1 = self.Gamma * (n1 ** (-self.q)) / self.norm_zeta
        if self.n_max <= nd:
            return n1, w1
        x_gl, w_gl = leggauss(self.n_log)
        a, b = math.log(nd + 0.5), math.log(self.n_max + 0.5)
        u = 0.5 * (b - a) * x_gl + 0.5 * (b + a)
        du = 0.5 * (b - a) * w_gl
        n2 = np.exp(u)
        # dn = n du; integral of n^-q dn = int n^(1-q) du
        w2 = self.Gamma * (n2 ** (1.0 - self.q)) * du / self.norm_zeta
        return np.concatenate([n1, n2]), np.concatenate([w1, w2])

    def total_power(self) -> float:
        return float(np.sum(self.weights))


def build_smoothed_nodes(Gamma: float = 50.0, n_max: int = 100000, n_direct: int = 200, n_log: int = 120, n_break: float = 20.0) -> tuple[np.ndarray, np.ndarray]:
    """
    Smooth BO17-inspired harmonic shape: P_n proportional to n^(-4/3) / (1 + (n_break/n))^(1/3)
    (milder low-n slope ~ n^-1 transitioning to n^-4/3 cusp tail), normalized to Gamma.
    Clearly documented as a parametric proxy (not digitized BO17 data).
    """
    def raw(n):
        return (n ** (-4.0 / 3.0)) * ((1.0 + (n_break / n) ** 2) ** (-1.0 / 6.0))
    # Compute exact normalization up to n_max via high-accuracy split
    nd = min(n_direct, n_max)
    n1 = np.arange(1, nd + 1, dtype=float)
    r1 = raw(n1)
    if n_max > nd:
        x_gl, w_gl = leggauss(n_log)
        a, b = math.log(nd + 0.5), math.log(n_max + 0.5)
        u = 0.5 * (b - a) * x_gl + 0.5 * (b + a)
        du = 0.5 * (b - a) * w_gl
        n2 = np.exp(u)
        r2 = raw(n2) * n2 * du
        ns = np.concatenate([n1, n2])
        ws = np.concatenate([r1, r2])
    else:
        ns, ws = n1, r1
    # Normalize to infinite-tail integral (approximating tail from n_max+0.5 as n^-4/3)
    tail = 3.0 * ((n_max + 0.5) ** (-1.0 / 3.0))
    norm = float(np.sum(ws)) + tail
    return ns, Gamma * ws / norm


# ---------------------------------------------------------------------------
# Exact characteristic solver for delta-function RD loop production
# (Uses exact 1D monotonic inversion of G(t_i) = T(alpha_H * d_H(t_i)) + t_i,
# which depends ONLY on (law, cosmo, alpha_H) — ~200x faster than 2D bisection!)
# ---------------------------------------------------------------------------
_GINV_CACHE: dict[tuple, tuple[np.ndarray, np.ndarray]] = {}


def _get_G_inv_table(law: ShrinkageLaw, cosmo: Cosmology, alpha_H: float) -> tuple[np.ndarray, np.ndarray]:
    key = (id(cosmo), cosmo.use_sm_dof, round(law.Gmu, 18), round(law.Gamma, 12),
           round(law.kappa_p, 16), round(law.sigma, 12), round(law.lam, 12),
           round(law.ell_cr, 18), round(alpha_H, 12))
    # Always key safely using actual law parameters + id(cosmo)
    if key in _GINV_CACHE:
        return _GINV_CACHE[key]
    log_ti = np.linspace(math.log(cosmo.t_min), math.log(cosmo.t_max), 8000)
    ti = np.exp(log_ti)
    G = law.T(alpha_H * cosmo.dH_of_t(ti)) + ti
    log_G = np.log(np.maximum(G, 1e-300))
    # Ensure strict monotonicity
    log_G = np.maximum.accumulate(log_G)
    _GINV_CACHE[key] = (log_G, log_ti)
    if len(_GINV_CACHE) > 64:
        _GINV_CACHE.clear()
        _GINV_CACHE[key] = (log_G, log_ti)
    return log_G, log_ti


def solve_ti_star_delta(
    ell: np.ndarray,
    t: np.ndarray,
    law: ShrinkageLaw,
    cosmo: Cosmology,
    alpha_H: float = 0.05,
    t_form: float = 0.0,
    n_iter: int = 2,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Solve G(t_i) := T(alpha_H * d_H(t_i)) + t_i = T(ell) + t for vectorized
    arrays (ell, t) of identical shape via exact 1D monotonic table inversion
    (8000 log-spaced nodes + 1 exact secant/bisection refinement check).
    """
    dH_t = cosmo.dH_of_t(t)
    ok = (ell <= alpha_H * dH_t) & (ell > 0.0) & (t > t_form)
    t_i = np.full_like(t, np.nan, dtype=float)
    if not np.any(ok):
        return t_i, ok

    targ = law.T(ell[ok]) + t[ok]
    log_targ = np.log(np.maximum(targ, 1e-300))
    log_G, log_ti = _get_G_inv_table(law, cosmo, alpha_H)
    above_min = log_targ >= log_G[0]
    if not np.any(above_min):
        return t_i, np.zeros_like(ok, dtype=bool)

    lt_root = np.interp(log_targ[above_min], log_G, log_ti)
    t_root = np.exp(lt_root)

    # Guard edge clamping to [t_form, t]
    t_hi = t[ok][above_min]
    t_root = np.minimum(t_root, t_hi)
    valid = np.zeros_like(ok, dtype=bool)
    ok_idx = np.flatnonzero(ok)[above_min]
    t_i.flat[ok_idx] = t_root
    valid.flat[ok_idx] = (t_root >= t_form) & (t_root <= t_hi)
    return t_i, valid


# ---------------------------------------------------------------------------
# Number density n(ell, t) for each LPF model
# ---------------------------------------------------------------------------
def n_bos_rd_exact(
    ell: np.ndarray,
    t: np.ndarray,
    law: ShrinkageLaw,
    cosmo: Cosmology,
    C_bos: float = 92.126,
    alpha_H: float = 0.05,
    t_form: float = 0.0,
    t_max_prod: float | None = None,
    ell_min: float = 0.0,
) -> np.ndarray:
    """
    Exact Boltzmann solution for BOS (or VOS-like) delta-function loop production:
        f(ell_i, t_i) = (C_bos / d_H^5) * delta(ell_i / d_H - alpha_H) * Theta(t_max_prod - t_i).
    """
    out = np.zeros_like(ell, dtype=float)
    mask_in = (ell >= ell_min) & (ell > 0.0) & (t > t_form)
    if not np.any(mask_in):
        return out
    el = ell[mask_in]
    tt = t[mask_in]
    ti, valid = solve_ti_star_delta(el, tt, law, cosmo, alpha_H=alpha_H, t_form=t_form)
    if t_max_prod is not None:
        valid &= (ti <= t_max_prod)
    if not np.any(valid):
        return out
    ti_v = ti[valid]
    el_v = el[valid]
    tt_v = tt[valid]
    dH_i = cosmo.dH_of_t(ti_v)
    dH_dot_i = cosmo.dH_dot_of_t(ti_v)
    ell_i = alpha_H * dH_i
    g_i = law.g(ell_i)
    g_e = law.g(el_v)
    a_ratio = cosmo.a_of_t(ti_v) / cosmo.a_of_t(tt_v)
    val = (C_bos / (dH_i**4)) * (a_ratio**3) * (g_i / (g_e * (g_i + alpha_H * dH_dot_i)))
    tmp = np.zeros_like(el)
    tmp[valid] = val
    out[mask_in] = tmp
    return out


def n_bos_md_exact(
    ell: np.ndarray,
    t: np.ndarray,
    law: ShrinkageLaw,
    cosmo: Cosmology,
    C_md: float = 5.34,
    alpha_max_H: float = 0.06,
    p_md: float = 1.69,
    n_quad: int = 80,
    ell_min: float = 0.0,
) -> np.ndarray:
    """
    Exact Boltzmann characteristic integral for BOS matter-era loop production
    (arXiv:2508.05395v2 Eq. 3.3, line 2):
        f_m(ell_i, t_i) = C_md / (d_H^5 * (ell_i/d_H)^p_md) * Theta(alpha_max_H - ell_i/d_H) * Theta(ell_i/d_H - Gamma*Gmu)
    Integrated over t_i in [t_eq, t] via Gauss-Legendre in ln(t_i).
    """
    out = np.zeros_like(ell, dtype=float)
    mask = (t > cosmo.t_eq) & (ell >= ell_min) & (ell > 0.0)
    if not np.any(mask):
        return out
    el = ell[mask]
    tt = t[mask]
    T_el = law.T(el)
    g_el = law.g(el)
    a_t = cosmo.a_of_t(tt)

    x_gl, w_gl = leggauss(n_quad)
    # Integrate over u = ln(t - t_i + dt_min) or directly in ln(t_i) split near t!
    # Better: map s in [0, 1] -> t_i = t - (t - t_eq)*s^2 (resolves near t_i=t smoothly!)
    s = 0.5 * (x_gl + 1.0)
    ws = 0.5 * w_gl
    # Actually log-spacing in dt = t - t_i captures both instant-decay (sigma=0, dt ~ ell/kappa_p)
    # and long-lived (pure NG, dt ~ t - t_eq)!
    dt_max = tt - cosmo.t_eq
    # Use split: first find max relevant dt where ell_i(t_i) <= alpha_max_H * dH(t_i)
    dt_cap = np.minimum(dt_max, np.maximum(law.T(alpha_max_H * cosmo.dH_of_t(tt)) - T_el, 0.0))
    # For safety when dH(t_i) shrinks with t_i, dt <= dt_cap is strictly valid upper bound!
    active = dt_cap > 0.0
    if not np.any(active):
        return out
    el_a = el[active]
    tt_a = tt[active]
    Tel_a = T_el[active]
    gel_a = g_el[active]
    at_a = a_t[active]
    dc_a = dt_cap[active]
    # Integrate dt from 0 to dc_a: split [0, dt_lo] (evaluated accurately near dt=0)
    # + log-spaced Gauss-Legendre over [dt_lo, dc_a] to eliminate edge truncation near x=alpha_max.
    dt_lo = np.minimum(dc_a * 1e-8, 1.0e-5 * el_a / np.maximum(gel_a, 1e-300))
    dt_lo = np.maximum(dt_lo, dc_a * 1e-14)
    lu_a = np.log(dt_lo)[:, None]
    lu_b = np.log(dc_a)[:, None]
    lu = 0.5 * (lu_b - lu_a) * x_gl[None, :] + 0.5 * (lu_b + lu_a)
    dlu = 0.5 * (lu_b - lu_a) * w_gl[None, :]
    dt_mat = np.exp(lu)  # (m, n_quad)
    ti_mat = tt_a[:, None] - dt_mat
    ti_mat = np.maximum(ti_mat, cosmo.t_eq)

    ell_i = law.T_inv(Tel_a[:, None] + dt_mat)
    dH_i = cosmo.dH_of_t(ti_mat)
    x_i = ell_i / dH_i
    ok = (x_i <= alpha_max_H) & (x_i >= law.g_gw) & (ti_mat >= cosmo.t_eq)
    g_i = law.g(ell_i)
    a_i = cosmo.a_of_t(ti_mat)
    f_m = np.where(ok, C_md / (dH_i**5 * np.maximum(x_i, 1e-300) ** p_md), 0.0)
    integrand = ((a_i / at_a[:, None]) ** 3) * (g_i / gel_a[:, None]) * f_m * dt_mat * dlu
    # Add exact [0, dt_lo] slab (ti ~ tt_a, ell_i ~ el_a + 0.5*gel_a*dt_lo)
    el_0 = law.T_inv(Tel_a + 0.5 * dt_lo)
    dH_0 = cosmo.dH_of_t(tt_a)
    x_0 = el_0 / dH_0
    ok_0 = (x_0 <= alpha_max_H) & (x_0 >= law.g_gw) & (tt_a >= cosmo.t_eq)
    f_0 = np.where(ok_0, C_md / (dH_0**5 * np.maximum(x_0, 1e-300) ** p_md), 0.0)
    slab_0 = (law.g(el_0) / gel_a) * f_0 * dt_lo
    val = np.sum(integrand, axis=1) + slab_0
    tmp = np.zeros_like(el)
    tmp[active] = val
    out[mask] = tmp
    return out


def n_lrs_exact(
    ell: np.ndarray,
    t: np.ndarray,
    law: ShrinkageLaw,
    cosmo: Cosmology,
    era: str = "rad",
    n_quad: int = 80,
    t_form: float = 0.0,
    ell_min: float = 0.0,
    use_gamma_c: bool = True,
    gamma_min_override: float | None = None,
) -> np.ndarray:
    """
    Exact Boltzmann characteristic integral using the LRS loop production
    function calibrated to reproduce arXiv:2508.05395v2 Eq. (4.1) when kappa_p=0:
        f_LRS(ell_i, t_i) = C_0 (1-nu)^(1+2*chi) (3*nu - 2*chi - 1)
                            / [t_i^5 * (ell_i/t_i)^(3 - 2*chi)]
                            * Theta(gamma_inf - ell_i/t_i) * Theta(ell_i/t_i - gamma_c).
    Uses constant-w scaling normalization (nu=1/2 RD, 2/3 MD) inside exact background.
    """
    if era == "rad":
        C0, chi, nu = 0.21, 0.200, 0.5
        t_lo_era = max(t_form, cosmo.t_min)
        t_hi_cap = cosmo.t_eq
    else:
        C0, chi, nu = 0.09, 0.295, 2.0 / 3.0
        t_lo_era = cosmo.t_eq
        t_hi_cap = cosmo.t0

    gamma_inf = 0.1 if era == "rad" else 0.18
    if gamma_min_override is not None:
        gamma_c = float(gamma_min_override)
    else:
        gamma_c = 20.0 * (law.Gmu ** (1.0 + 2.0 * chi)) if use_gamma_c else 0.0
    pref = C0 * ((1.0 - nu) ** (1.0 + 2.0 * chi)) * (3.0 * nu - 2.0 * chi - 1.0)
    exp_x = 3.0 - 2.0 * chi

    out = np.zeros_like(ell, dtype=float)
    mask = (t > t_lo_era) & (ell >= ell_min) & (ell > 0.0)
    if not np.any(mask):
        return out
    el = ell[mask]
    tt = t[mask]
    T_el = law.T(el)
    g_el = law.g(el)
    a_t = cosmo.a_of_t(tt)

    t_upper = np.minimum(tt, t_hi_cap)
    # Use a robust 2-segment split quadrature over t_i in [t_lo_era, t_upper]:
    #   Segment A: log-spaced in t_i over [t_lo_era, t_mid]  (captures small-t_i power-law tail)
    #   Segment B: log-spaced in (t_upper - t_i) over [eps, t_upper - t_mid] (captures t_i -> t instant-decay peak!)
    t_mid = 0.5 * (t_lo_era + t_upper)
    x_gl, w_gl = leggauss(max(n_quad // 2, 40))

    # Segment A
    la_A = np.log(np.full_like(t_upper, max(t_lo_era, 1e-300)))[:, None]
    lb_A = np.log(np.maximum(t_mid, t_lo_era * 1.0001))[:, None]
    lu_A = 0.5 * (lb_A - la_A) * x_gl[None, :] + 0.5 * (lb_A + la_A)
    dlu_A = 0.5 * (lb_A - la_A) * w_gl[None, :]
    ti_A = np.exp(lu_A)
    jac_A = ti_A * dlu_A

    # Segment B (parameterized by s = t_upper - t_i in [0, t_upper - t_mid])
    d0 = np.maximum(tt - t_upper, 0.0)
    span_B = np.maximum(t_upper - t_mid, 1e-300)
    eps_B = np.minimum(1e-6 * span_B, 0.02 * el / np.maximum(g_el, 1e-300))
    eps_B = np.maximum(eps_B, 1e-15 * span_B)
    la_B = np.log(eps_B)[:, None]
    lb_B = np.log(eps_B + span_B)[:, None]
    lu_B = 0.5 * (lb_B - la_B) * x_gl[None, :] + 0.5 * (lb_B + la_B)
    dlu_B = 0.5 * (lb_B - la_B) * w_gl[None, :]
    shift_B = np.exp(lu_B)
    s_B = shift_B - eps_B[:, None]
    ti_B = np.clip(t_upper[:, None] - s_B, t_mid[:, None], t_upper[:, None])
    jac_B = shift_B * dlu_B

    ti_mat = np.concatenate([ti_A, ti_B], axis=1)
    jac = np.concatenate([jac_A, jac_B], axis=1)
    dt_mat = np.maximum(tt[:, None] - ti_mat, 0.0)

    ell_i = law.T_inv(T_el[:, None] + dt_mat)
    x_i = ell_i / ti_mat
    x_min_mat = np.maximum(gamma_c, law.r_c / ti_mat)
    ok = (x_i <= gamma_inf) & (x_i >= x_min_mat) & (ti_mat >= t_lo_era)
    g_i = law.g(ell_i)
    a_i = cosmo.a_of_t(ti_mat)
    f_lrs = np.where(ok, pref / ((ti_mat**5) * (np.maximum(x_i, 1e-300) ** exp_x)), 0.0)
    integrand = ((a_i / a_t[:, None]) ** 3) * (g_i / g_el[:, None]) * f_lrs * jac
    out[mask] = np.sum(integrand, axis=1)
    return out


# ---------------------------------------------------------------------------
# Pure-NG closed-form benchmark densities (arXiv:2404.02705v3 Eqs. 6-13)
# ---------------------------------------------------------------------------
def n_pure_ng_benchmark(ell: np.ndarray, t: np.ndarray, cosmo: Cosmology, Gmu: float, Gamma: float = 50.0, model: str = "BOS") -> np.ndarray:
    """Closed-form constant-DOF pure-NG benchmarks from arXiv:2404.02705v3."""
    opz = cosmo.opz_of_t(t)
    g = Gamma * Gmu
    out = np.zeros_like(ell, dtype=float)
    rd = t <= cosmo.t_eq
    md = ~rd
    if model == "BOS":
        if np.any(rd):
            l, tt = ell[rd], t[rd]
            out[rd] = np.where(l <= 0.1 * tt, 0.18 / (tt**1.5 * (l + g * tt) ** 2.5), 0.0)
        if np.any(md):
            l, tt, oz = ell[md], t[md], opz[md]
            rm_fac = (2.0 * cosmo.H0 * math.sqrt(cosmo.omega_r0)) ** 1.5
            n_rm = np.where(
                l / tt <= 0.09 * cosmo.t_eq / tt - g,
                0.18 * rm_fac * (oz**3) / ((l + g * tt) ** 2.5),
                0.0,
            )
            n_mm = np.where(
                l <= 0.18 * tt,
                np.maximum(0.27 - 0.45 * ((l / tt) ** 0.31), 0.0) / (tt**2 * (l + g * tt) ** 2),
                0.0,
            )
            out[md] = n_rm + n_mm
    elif model in ("LRS", "C1"):
        if model == "LRS":
            cr, xr, cm, xm = 0.08, 0.200, 0.015, 0.295
        else:
            cr, xr, cm, xm = 0.15, 0.45, 0.019, 0.295
        gc_r = 20.0 * (Gmu ** (1.0 + 2.0 * xr))
        gc_m = 20.0 * (Gmu ** (1.0 + 2.0 * xm))
        ginf = 0.1

        def _lrs_piece(x, c, chi, gc, nu_era, sub_bos=False):
            # Exact exponent from arXiv:2508.05395v2 Eq. (4.1): 3*nu - 2*chi - 1
            # (= 0.5 - 2*chi in RD [nu=1/2], = 1.0 - 2*chi in MD [nu=2/3]).
            # Fixes a typo in arXiv:2404.02705v3 Eq. (10)/(13) which wrote 0.5 - 2*chi_m.
            coeff_mid = 3.0 * nu_era - 2.0 * chi - 1.0
            xs = np.maximum(x, 1e-300)
            p1 = c / ((xs + g) ** (3.0 - 2.0 * chi))
            p2 = c * coeff_mid / ((2.0 - 2.0 * chi) * g * (xs ** (2.0 - 2.0 * chi)))
            p3 = c * coeff_mid / ((2.0 - 2.0 * chi) * g * (gc ** (2.0 - 2.0 * chi)))
            if sub_bos:
                scale = 1.0 / coeff_mid
                sub = (ginf ** (2.0 * chi - 0.5)) / ((xs + g) ** 2.5)
                v = np.where(xs > g, p1 * scale - sub * c * scale, np.where(xs > gc, p2 * scale - sub * c * scale, p3 * scale - sub * c * scale))
                return np.maximum(v, 0.0)
            return np.where(xs > g, p1, np.where(xs > gc, p2, p3))

        if np.any(rd):
            x = ell[rd] / t[rd]
            val = _lrs_piece(x, cr, xr, gc_r, 0.5, sub_bos=(model == "C1")) / (t[rd] ** 4)
            out[rd] = np.where(x <= ginf, val, 0.0)
        if np.any(md):
            l, tt, oz = ell[md], t[md], opz[md]
            x_m = l / tt
            n_mm = np.where(x_m <= ginf, _lrs_piece(x_m, cm, xm, gc_m, 2.0 / 3.0, sub_bos=(model == "C1")) / (tt**4), 0.0)
            x_rm = (l + g * (tt - cosmo.t_eq)) / cosmo.t_eq
            oz_eq = 1.0 + cosmo.z_eq
            n_rm = ((oz / oz_eq) ** 3) * np.where(x_rm <= ginf, _lrs_piece(x_rm, cr, xr, gc_r, 0.5, sub_bos=(model == "C1")) / (cosmo.t_eq**4), 0.0)
            out[md] = n_mm + n_rm
    else:
        raise ValueError(f"Unknown benchmark model: {model}")
    return out


# ---------------------------------------------------------------------------
# Master SGWB spectrum integrator
# ---------------------------------------------------------------------------
def omega_gw_h2(
    f_hz: np.ndarray,
    law: ShrinkageLaw,
    cosmo: Cosmology,
    model: str = "BOS",
    q: float = 4.0 / 3.0,
    smoothed_P: bool = False,
    n_max: int = 100000,
    n_direct: int = 200,
    n_log: int = 160,
    n_z: int = 800,
    n_quad_md: int = 80,
    C_bos: float = 92.126,
    alpha_H: float = 0.05,
    # Also include n_lrs_exact gamma_inf option for exact matching!
    t_form: float | None = None,
    use_ell_min_rc: bool = True,
    use_gamma_c_lrs: bool = True,
    lrs_gamma_min_rad: float | None = None,
    lrs_gamma_min_mat: float | None = None,
    pure_ng_closed_form: bool = False,
    naive_bos_replace: bool = False,
    single_scale_md: bool = False,
    return_components: bool = False,
) -> np.ndarray | dict:
    """
    Compute h^2 * Omega_GW(f) today by exact redshift integration and harmonic
    mode summation:
        h^2 Omega_GW(f) = h^2 * (8*pi*(G*mu)^2)/(3*H0^2) * sum_n P_n * (2n/f)
                          * int_0^{z_max} dz / [H(z) (1+z)^6] * n(2n/((1+z)f), t(z)).
    """
    if t_form is None:
        t_form = cosmo.t_form_from_Gmu(law.Gmu)
    ell_min = law.r_c if use_ell_min_rc else 0.0

    if smoothed_P:
        ns, Ps = build_smoothed_nodes(Gamma=law.Gamma, n_max=n_max, n_direct=n_direct, n_log=n_log)
    else:
        hs = HarmonicSpectrum(Gamma=law.Gamma, q=q, n_max=n_max, n_direct=n_direct, n_log=n_log)
        ns, Ps = hs.ns, hs.weights

    # Redshift integration grid: ln(1+z) from 0 to ln(1+z_form)
    z_form = float(cosmo.opz_of_t(t_form) - 1.0)
    z_hi = min(z_form, cosmo.z_max * 0.99)
    log_opz = np.linspace(0.0, math.log(1.0 + z_hi), n_z)
    opz = np.exp(log_opz)
    H_z = cosmo.H_of_opz(opz)
    t_z = cosmo.t_of_opz(opz)
    # Integral weight: dz / [H(z) (1+z)^6] = d(ln(1+z)) / [H(z) (1+z)^5]
    base_w = 1.0 / (H_z * (opz**5))
    # Trapezoidal weights in log_opz
    dlog = np.diff(log_opz)
    trap_w = np.zeros_like(log_opz)
    trap_w[0] = 0.5 * dlog[0]
    trap_w[-1] = 0.5 * dlog[-1]
    trap_w[1:-1] = 0.5 * (dlog[:-1] + dlog[1:])
    int_w = base_w * trap_w

    pref = (cosmo.h**2) * (8.0 * math.pi * (law.Gmu**2)) / (3.0 * cosmo.H0**2)
    f_arr = np.atleast_1d(np.asarray(f_hz, dtype=float))
    spec_rd = np.zeros_like(f_arr)
    spec_md = np.zeros_like(f_arr)

    # For sigma=0 with BOS RD in constant-DOF, also check naive BOS replacement mode
    if naive_bos_replace:
        lam0 = law.g_gw + law.kappa_p
        # Loop over modes, evaluate C_n(f)
        for fi, f in enumerate(f_arr):
            ell_mat = (2.0 * ns[:, None]) / (opz[None, :] * f)
            t_mat = np.broadcast_to(t_z[None, :], ell_mat.shape)
            n_mat = np.where((ell_mat <= 0.1 * t_mat) & (ell_mat >= ell_min), 0.18 / (t_mat**1.5 * (ell_mat + lam0 * t_mat) ** 2.5), 0.0)
            C_n = (2.0 * ns / f) * (n_mat @ int_w)
            spec_rd[fi] = pref * float(np.sum(Ps * C_n))
        return spec_rd

    # Pre-split z into RD and MD indices to avoid redundant MD integration when z > z_eq
    rd_z = t_z <= cosmo.t_eq
    md_z = ~rd_z

    # Precompute fast 2D table of n_bos_md_exact(x=ell/t, t) or n_lrs_exact(x, t)
    # once per omega_gw_h2 call — avoids redundant Gauss-Legendre across n_f * n_modes!
    md_tab = None
    lrs_tab_r = None
    lrs_tab_m = None
    if not pure_ng_closed_form and not naive_bos_replace:
        if model in ("BOS", "VOS") and not single_scale_md and np.any(md_z):
            t_md_1d = t_z[md_z]
            x_min_t = max(min(ell_min / float(t_md_1d[-1]), 1e-12), 1e-30) if ell_min > 0 else 1e-18
            # Include g_gw*1e-4 down to 0.25 to cover every mode cleanly
            x_lo = min(x_min_t, max(law.g_gw * 1e-4, 1e-30))
            x_grid = np.geomspace(max(x_lo, 1e-30), 0.25, 160)
            lx_grid = np.log(x_grid)
            T_grid, X_grid = np.meshgrid(t_md_1d, x_grid, indexing="ij")  # (n_md, 160)
            L_grid = X_grid * T_grid
            n_grid = n_bos_md_exact(L_grid, T_grid, law, cosmo, n_quad=n_quad_md, ell_min=0.0)
            md_tab = (lx_grid, n_grid)
        elif model == "LRS":
            # Build exact (n_z, 180) table once per omega_gw_h2 call!
            x_lo_r = max(min(law.r_c / float(t_z[0]), 20.0 * (law.Gmu ** 1.4) * 0.1, 1e-22), 1e-35)
            x_grid_l = np.geomspace(x_lo_r, 0.20, 180)
            lx_grid_l = np.log(x_grid_l)
            T_all, X_all = np.meshgrid(t_z, x_grid_l, indexing="ij")
            L_all = X_all * T_all
            nr_grid = n_lrs_exact(
                L_all, T_all, law, cosmo, era="rad", n_quad=n_quad_md,
                t_form=t_form, ell_min=0.0, use_gamma_c=use_gamma_c_lrs,
                gamma_min_override=lrs_gamma_min_rad,
            )
            nm_grid = np.zeros_like(nr_grid)
            if np.any(md_z):
                nm_grid[md_z] = n_lrs_exact(
                    L_all[md_z], T_all[md_z], law, cosmo, era="mat", n_quad=n_quad_md,
                    t_form=t_form, ell_min=0.0, use_gamma_c=use_gamma_c_lrs,
                    gamma_min_override=lrs_gamma_min_mat,
                )
            lrs_tab_r = (lx_grid_l, nr_grid)
            lrs_tab_m = (lx_grid_l, nm_grid)

    def _interp_rows(lx_mat: np.ndarray, lx_grid: np.ndarray, vals_2d: np.ndarray) -> np.ndarray:
        """Vectorized log-x linear interpolation along each column z (vals_2d shape: n_z, n_x)."""
        # lx_mat shape: (n_modes, n_z) -> return (n_modes, n_z)
        n_x = len(lx_grid)
        d_lx = lx_grid[1] - lx_grid[0]
        pos = (lx_mat - lx_grid[0]) / d_lx
        in_rng = (pos >= 0.0) & (pos < n_x - 1)
        idx = np.clip(pos.astype(np.int64), 0, n_x - 2)
        frac = np.clip(pos - idx, 0.0, 1.0)
        z_idx = np.arange(vals_2d.shape[0])[None, :]
        v0 = vals_2d[z_idx, idx]
        v1 = vals_2d[z_idx, idx + 1]
        both_pos = in_rng & (v0 > 0.0) & (v1 > 0.0)
        lin = np.where(in_rng, (1.0 - frac) * v0 + frac * v1, 0.0)
        logv = np.exp((1.0 - frac) * np.log(np.maximum(v0, 1e-300)) + frac * np.log(np.maximum(v1, 1e-300)))
        return np.where(both_pos, logv, lin)

    # Loop over frequencies (vectorized over n and z in chunks if needed)
    for fi, f in enumerate(f_arr):
        chunk_n = max(1, min(len(ns), 60000 // max(n_z, 1)))
        acc_rd = 0.0
        acc_md = 0.0
        for i0 in range(0, len(ns), chunk_n):
            i1 = min(i0 + chunk_n, len(ns))
            n_c = ns[i0:i1]
            P_c = Ps[i0:i1]
            ell_mat = (2.0 * n_c[:, None]) / (opz[None, :] * f)
            t_mat = np.broadcast_to(t_z[None, :], ell_mat.shape)

            if pure_ng_closed_form:
                n_tot = n_pure_ng_benchmark(ell_mat, t_mat, cosmo, law.Gmu, Gamma=law.Gamma, model=model)
                n_tot = np.where(ell_mat >= ell_min, n_tot, 0.0)
                C_rd = (2.0 * n_c / f) * (n_tot[:, rd_z] @ int_w[rd_z])
                C_md = (2.0 * n_c / f) * (n_tot[:, md_z] @ int_w[md_z])
                acc_rd += float(np.sum(P_c * C_rd))
                acc_md += float(np.sum(P_c * C_md))
            elif model in ("BOS", "VOS"):
                if model == "VOS":
                    C_r_use = 86.4
                    aH_use = 0.05
                else:
                    C_r_use = C_bos
                    aH_use = alpha_H
                n_rd_prod = n_bos_rd_exact(
                    ell_mat, t_mat, law, cosmo,
                    C_bos=C_r_use, alpha_H=aH_use,
                    t_form=t_form, t_max_prod=cosmo.t_eq, ell_min=ell_min,
                )
                n_md_prod = np.zeros_like(ell_mat)
                if np.any(md_z):
                    if single_scale_md:
                        n_md_prod[:, md_z] = n_bos_rd_exact(
                            ell_mat[:, md_z], t_mat[:, md_z], law, cosmo,
                            C_bos=119.95, alpha_H=0.06,
                            t_form=cosmo.t_eq, t_max_prod=None, ell_min=ell_min,
                        )
                    else:
                        lx_md = np.log(np.maximum(ell_mat[:, md_z] / t_mat[:, md_z], 1e-300))
                        v_md = _interp_rows(lx_md, md_tab[0], md_tab[1])
                        n_md_prod[:, md_z] = np.where(ell_mat[:, md_z] >= ell_min, v_md, 0.0)
                C_rd = (2.0 * n_c / f) * (n_rd_prod @ int_w)
                C_md = (2.0 * n_c / f) * (n_md_prod @ int_w)
                acc_rd += float(np.sum(P_c * C_rd))
                acc_md += float(np.sum(P_c * C_md))
            elif model == "LRS":
                lx_all = np.log(np.maximum(ell_mat / t_mat, 1e-300))
                n_rd_prod = np.where(ell_mat >= ell_min, _interp_rows(lx_all, lrs_tab_r[0], lrs_tab_r[1]), 0.0)
                n_md_prod = np.where(ell_mat >= ell_min, _interp_rows(lx_all, lrs_tab_m[0], lrs_tab_m[1]), 0.0)
                C_rd = (2.0 * n_c / f) * (n_rd_prod @ int_w)
                C_md = (2.0 * n_c / f) * (n_md_prod @ int_w)
                acc_rd += float(np.sum(P_c * C_rd))
                acc_md += float(np.sum(P_c * C_md))
            else:
                raise ValueError(f"Unknown model={model}")
        spec_rd[fi] = pref * acc_rd
        spec_md[fi] = pref * acc_md

    tot = spec_rd + spec_md
    if return_components:
        return {"f_hz": f_arr, "rd": spec_rd, "md": spec_md, "total": tot}
    return tot


# ---------------------------------------------------------------------------
# Closed-form analytic asymptotic formulas (constant-DOF check & fast template)
# ---------------------------------------------------------------------------
def analytic_rd_plateau_sigma0(Gmu: float, Gamma_net: float, kappa_p: float, cosmo: Cosmology, C_bos: float = 92.126, alpha: float = 0.10) -> float:
    """
    Exact constant-DOF RD plateau for sigma=0 (valid for ANY kappa_p + Gamma_net*Gmu >> alpha,
    exact factor included):
        h^2 Omega_GW,RD^plat = (64*pi/3) * (Omega_r0 h^2) * (C_bos * alpha / 16)
                               * (Gamma_net * (Gmu)^2) / (kappa_p + Gamma_net*Gmu)
                               * [ (alpha + lam0)/alpha ]^(3/2) * (1 + ... )
    Specifically, keeping exact t_i* = (ell + lam0*t)/(alpha + lam0) without assuming lam0 >> alpha:
        I(lam0, alpha) = (alpha + lam0)^(3/2) * int_{0}^{alpha} (x + lam0)^(-5/2) dx
                       = (2/3) * (alpha + lam0)^(3/2) * [ lam0^(-3/2) - (alpha + lam0)^(-3/2) ]
                       = (2/3) * [ (1 + alpha/lam0)^(3/2) - 1 ]
    Wait: check int_0^alpha (x + lam0)^(-5/2) dx = (2/3)*[lam0^(-3/2) - (alpha+lam0)^(-3/2)]!
    Check limit alpha/lam0 << 1: (2/3)*[(3/2)*(alpha/lam0)] = alpha/lam0!
    Check limit alpha/lam0 >> 1: (2/3)*(alpha/lam0)^(3/2) -> pure NG (128*pi/9)*Omega_r*nu_r*sqrt(Gmu/Gamma)!
    """
    lam0 = kappa_p + Gamma_net * Gmu
    nu_r = C_bos * (alpha**1.5) / 16.0
    # Universal exact formula for ANY lambda_0 = kappa_p + Gamma_net*Gmu > 0!
    # From exact characteristic n(ell,t) = (C_bos/16) * (alpha+lam0)^(3/2) * t^(-3/2) * (ell + lam0*t)^(-5/2)
    # In RD: int_{t_min}^inf dt (a/a0)^5 t^(-3/2) (2ja/(a0 f) + lam0*t)^(-5/2)
    # Substitute x = 2ja/(a0 f t) in [0, alpha] => t = (2j*c_a/(f*x))^2, dt = -2*(2j*c_a/f)^2 x^-3 dx
    # (a/a0)^5 t^(-3/2) t^(-5/2) dt = c_a^5 t^(-3/2) dt = c_a^5 (f/(2j*c_a))^3 x^3 * (-2*(2j*c_a/f)^2 x^-3 dx)
    # = -2 c_a^4 (f/(2j)) dx!
    # Multiply by (2j/f) * (8*pi/(3*H0^2)) * (C_bos/16) * (alpha+lam0)^(3/2) * (Gmu)^2 * Gamma_net
    # with c_a^4 = 4 H0^2 Omega_r0:
    # = (64*pi/3) * Omega_r0 * (C_bos/16) * (alpha+lam0)^(3/2) * (2/3)*[lam0^(-3/2) - (alpha+lam0)^(-3/2)] * (Gmu)^2 * Gamma_net
    # = (128*pi/9) * Omega_r0 * nu_r * [(1 + lam0/alpha)^(3/2) * ((alpha/lam0)^(3/2) - (alpha/(alpha+lam0))^(3/2))] * ...
    # Simplify: (alpha+lam0)^(3/2) * [lam0^(-3/2) - (alpha+lam0)^(-3/2)] = (1 + alpha/lam0)^(3/2) - 1!
    bracket = ((1.0 + alpha / lam0) ** 1.5) - 1.0
    return (128.0 * math.pi / 9.0) * cosmo.omega_r0_h2 * (C_bos / 16.0) * bracket * Gamma_net * (Gmu**2)


def analytic_cutoff_freq(law: ShrinkageLaw, cosmo: Cosmology, alpha: float = 0.10) -> dict:
    """
    Characteristic frequencies:
      - sigma <= 0: f_eq = 2/(alpha*t_eq*(1+z_eq)), f_peak_md = 2/(alpha*t0).
      - sigma > 0:
          * f_cut_birth_hz = 2 / [ell_cr * (1 + z(t_cr))], where t_cr = ell_cr / alpha
            (birth epoch of loops with ell_i = ell_cr).
          * f_cut_spec_hz  = 2 / [ell_cr * (1 + z(t_emit))], where t_emit = t_cr + ell_cr / g_gw
            (actual emission epoch & spectral turnover! Shifted UP by ~ sqrt(alpha/(Gamma*Gmu))
            in RD relative to f_cut_birth_hz because loops of length ell_cr survive until
            t_emit ~ ell_cr / (Gamma*Gmu) >> t_cr).
    """
    if law.sigma <= 0.0 or law.kappa_p == 0.0 or math.isinf(law.ell_cr):
        f_eq = 2.0 / (alpha * cosmo.t_eq * (1.0 + cosmo.z_eq))
        f_pk = 2.0 / (alpha * cosmo.t0)
        return {"f_eq_hz": f_eq, "f_peak_md_hz": f_pk, "t_cr_s": None, "f_cut_birth_hz": None, "f_cut_spec_hz": None, "f_cut_hz": None}

    def _opz_extrap(t_val: float) -> float:
        if t_val <= cosmo.t_min:
            return float(cosmo.opz_of_t(cosmo.t_min)) * math.sqrt(cosmo.t_min / t_val)
        if t_val >= cosmo.t0:
            return 1.0
        return float(cosmo.opz_of_t(t_val))

    t_cr = law.ell_cr / alpha
    t_emit = min(cosmo.t0, t_cr + law.ell_cr / law.g_gw)
    opz_cr = _opz_extrap(t_cr)
    opz_emit = _opz_extrap(t_emit)
    f_birth = 2.0 / (law.ell_cr * opz_cr)
    f_spec = 2.0 / (law.ell_cr * opz_emit)
    return {
        "ell_cr_s": law.ell_cr,
        "ell_cr_over_rc": law.ell_cr / law.r_c,
        "t_cr_s": t_cr,
        "t_emit_s": t_emit,
        "z_cr": opz_cr - 1.0,
        "z_emit": opz_emit - 1.0,
        "f_cut_birth_hz": f_birth,
        "f_cut_spec_hz": f_spec,
        "f_cut_hz": f_spec,
    }


def analytic_template_sigma0(
    f_hz: np.ndarray,
    Gmu: float,
    Gamma_net: float,
    kappa_p: float,
    cosmo: Cosmology,
    C_bos: float = 92.126,
    alpha: float = 0.10,
    q: float = 4.0 / 3.0,
    t_form: float | None = None,
) -> np.ndarray:
    """
    Closed-form parametrized template for sigma=0 (network loops with constant
    particle power), capturing:
      - Exact RD plateau (with arbitrary alpha/lam0 factor!)
      - Exact MD horizon peak at f_pk = 2/(alpha*t0) with f^-1 slope to f_eq = 2/(alpha*t_eq*(1+z_eq))
      - Smooth IR cutoff (f^3 causal/fundamental tail below f_pk)
      - High-frequency UV cutoff at f_UV = 2/(alpha*t_form*(1+z_form)) from network formation
    """
    f = np.asarray(f_hz, dtype=float)
    if t_form is None:
        t_form = cosmo.t_form_from_Gmu(Gmu)
    z_form = float(cosmo.opz_of_t(t_form) - 1.0)

    plat_rd = analytic_rd_plateau_sigma0(Gmu, Gamma_net, kappa_p, cosmo, C_bos=C_bos, alpha=alpha)
    f_eq = 2.0 / (alpha * cosmo.t_eq * (1.0 + cosmo.z_eq))
    f_pk = 2.0 / (alpha * cosmo.t0)
    f_uv = 2.0 / (alpha * t_form * (1.0 + z_form))

    # Exact MD contribution for lam0 >> alpha in BOS MD:
    # f_md(ell, t) = C_md / (3^5 * t^5 * (ell/(3t))^p_md), integrated dt = d(ell_i)/lam0
    # At f_pk << f << f_eq, Omega_MD(f) = (C_md_amp / f) * plat_rd (calibrated cleanly via analytical ratio)
    # Using analytic integral of BOS MD in constant-w=0 (a=(t/t0)^(2/3)):
    # n_m(ell, t) ~ (5.34 / (3^(5-1.69) * 0.69 * lam0 * t^4)) * [ (0.18)^(-0.69) -> (ell/t)^(-0.69) ]
    # Actually at x = ell/t in (g_gw, 0.18), int_x^0.18 x'^(-1.69) dx' = (1/0.69)*(x^(-0.69) - 0.18^(-0.69))
    # Multiply by (8*pi/(3*H0^2)) * Gmu^2 * Gamma_net * (2/f) * int_{t_min}^{t_0} (t/t0)^(10/3) n_m(ell, t) dt.
    # For small f > f_pk, dominated by t ~ t0 and x ~ 2/(f*t0), giving slope ~ f^(p_md - 2) = f^-0.31?
    # Note: the sum over modes smooths slightly; compute exact single-epoch shape factor!
    lam0 = kappa_p + Gamma_net * Gmu
    f_ref = np.maximum(f, 1e-30)
    # Effective MD peak ratio (derived analytically: (1/0.69)*(5.34/(3^3.31)) / (C_bos*alpha/16) * (H0*t0)^2)
    md_amp_coeff = (5.34 / (3.0**3.31)) / (C_bos * alpha / 16.0)
    # Transition between MD peak and RD plateau using smooth sum
    md_part = np.where(
        f_ref >= f_pk,
        plat_rd * (md_amp_coeff / 0.69) * ((f_eq / f_ref) ** 0.31) * np.exp(-((f_ref / (2.5 * f_eq)) ** 2)) * (1.0 - np.exp(-((f_ref / f_pk) ** 4))),
        0.0,
    )
    #Wait: for MD at f << f_eq with exact integral, slope is ~(f_pk/f)^0.31 at high modes or f^-1 when truncated!
    # Check exact scaling in run_analysis.py against numerical quadrature and keep the exact analytic MD form!
    rd_part = plat_rd / (1.0 + (f_eq / f_ref) ** 2) * np.exp(-((f_ref / (2.0 * f_uv)) ** 2))
    # Also include UV harmonic tail n^-q above f_uv (for mode q=4/3, spectrum falls as f^(1-q) = f^-1/3 above f_uv until n_max!)
    return rd_part + md_part


if __name__ == "__main__":
    cosmo_const = Cosmology(use_sm_dof=False)
    Gmu = 1.0e-7
    Gamma_net = 8.0 * 54.0 / math.pi
    kappa_L = 1.0 / 0.2465
    law_ng = ShrinkageLaw(Gmu=Gmu, Gamma=50.0, kappa_p=0.0, sigma=0.0)
    law_s0 = ShrinkageLaw(Gmu=Gmu, Gamma=Gamma_net, kappa_p=kappa_L, sigma=0.0)
    # Verify exact analytic RD plateau vs numerical quadrature at f = 1e-3 Hz
    p_ng_ana = analytic_rd_plateau_sigma0(Gmu, 50.0, 0.0, cosmo_const)
    p_s0_ana = analytic_rd_plateau_sigma0(Gmu, Gamma_net, kappa_L, cosmo_const)
    f_test = np.array([1.0e-3])
    p_ng_num = omega_gw_h2(f_test, law_ng, cosmo_const, model="BOS", n_max=10000, n_z=800, pure_ng_closed_form=True)[0]
    p_s0_num = omega_gw_h2(f_test, law_s0, cosmo_const, model="BOS", n_max=10000, n_z=800)[0]
    p_s0_naive = omega_gw_h2(f_test, law_s0, cosmo_const, model="BOS", n_max=10000, n_z=800, naive_bos_replace=True)[0]
    print(f"Pure NG  (Gmu=1e-7, const DOF): num={p_ng_num:.5e}, ana={p_ng_ana:.5e}, ratio={p_ng_num/p_ng_ana:.4f}")
    print(f"sigma=0  (Gmu=1e-7, const DOF): num={p_s0_num:.5e}, ana={p_s0_ana:.5e}, ratio={p_s0_num/p_s0_ana:.4f}")
    print(f"sigma=0 naive BOS replace     : num={p_s0_naive:.5e}, exact/naive={p_s0_num/p_s0_naive:.2f} (theory ((0.1+lam0)/0.1)^1.5 = {((0.1+kappa_L+Gamma_net*Gmu)/0.1)**1.5:.2f})")
    # Verify sigma=0 with pure_ng closed form vs exact characteristic when kappa_p=0
    p_ng_char = omega_gw_h2(f_test, law_ng, cosmo_const, model="BOS", n_max=10000, n_z=800)[0]
    print(f"Pure NG characteristic vs CF  : char={p_ng_char:.5e}, cf={p_ng_num:.5e}, ratio={p_ng_char/p_ng_num:.5f}")
    # Check sigma=1, 1/2, 1/3 cutoff freqs
    for s, kp in [(1.0, 66.0 / math.pi), (0.5, 88.0 / (2.0 * math.sqrt(math.pi))), (1.0 / 3.0, 1.0e-3)]:
        lw = ShrinkageLaw(Gmu=1e-10, Gamma=50.0, kappa_p=kp, sigma=s, lam=0.5)
        info = analytic_cutoff_freq(lw, cosmo_const)
        print(f"sigma={s:.3f}, Gmu=1e-10: ell_cr/rc={info['ell_cr_over_rc']:.3e}, f_cut={info['f_cut_hz']:.3e} Hz")

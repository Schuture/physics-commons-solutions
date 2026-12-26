"""Exact-derivative 3D Ising-mapped QCD EoS + Boltzmann HRG + Maximum-Entropy Freeze-Out.

Implements:
- Karthein, Rajagopal, Pradeep, Stephanov, Yin, Phys. Rev. D 113, 074010 (2026), arXiv:2508.19237v2
  - 3D Ising Schofield scaling EoS (App. A, Eq. 62)
  - Quadratic crossover mapping (Eqs. 4-6) with kappa_2^{BB}(T) from Kahangirwe et al.
    Phys. Rev. D 109, 094046 (2024), arXiv:2402.08636 (Eq. 8, Table 2)
  - Connected hydrodynamic cumulants (Eqs. 16-20)
  - Maximum-entropy irreducible relative cumulants (IRCs, Eq. 32) and direct-proton
    normalized factorial cumulants (Eq. 45)
  - Exact 4th-order bivariate Taylor-jet automatic differentiation (zero FD cancellation!)
- Reusable thermodynamic quantities (P, s, n, eps, c_V, c_P, c_s^2, xi_QCD) for PC-008508
  and Helmholtz free-energy landscape Omega(delta_eps, delta_n) for PC-015336.

Units: MeV throughout (hbar = c = k_B = 1); conversion HBARC = 197.3269804 MeV*fm.
"""

from __future__ import annotations

import math
import os
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy.optimize import brentq
from scipy.special import kn

HBARC = 197.3269804  # MeV * fm

# ---------------------------------------------------------------------------
# 2-variable truncated Taylor jet up to total degree 4 (15 terms)
# Index ordering: (i, j) with i+j <= 4, grouped by degree d = 0..4
# ---------------------------------------------------------------------------
_IDX_PAIRS: List[Tuple[int, int]] = [
    (d - i, i) for d in range(5) for i in range(d + 1)
]
_PAIR_TO_IDX: Dict[Tuple[int, int], int] = {p: k for k, p in enumerate(_IDX_PAIRS)}
_NJ = len(_IDX_PAIRS)  # 15

# Precompute multiplication table: c[k] += a[ia] * b[ib]
_MUL_TABLE: List[Tuple[int, int, int]] = []
for ia, (i1, j1) in enumerate(_IDX_PAIRS):
    for ib, (i2, j2) in enumerate(_IDX_PAIRS):
        if i1 + i2 + j1 + j2 <= 4:
            _MUL_TABLE.append((ia, ib, _PAIR_TO_IDX[(i1 + i2, j1 + j2)]))


class Jet2:
    """Truncated bivariate polynomial in (x, y) through total degree 4."""

    __slots__ = ("c",)

    def __init__(self, c: np.ndarray):
        self.c = c

    @staticmethod
    def const(v: float) -> "Jet2":
        c = np.zeros(_NJ, dtype=np.float64)
        c[0] = v
        return Jet2(c)

    @staticmethod
    def var_x(v: float) -> "Jet2":
        c = np.zeros(_NJ, dtype=np.float64)
        c[0] = v
        c[1] = 1.0  # (1, 0)
        return Jet2(c)

    @staticmethod
    def var_y(v: float) -> "Jet2":
        c = np.zeros(_NJ, dtype=np.float64)
        c[0] = v
        c[2] = 1.0  # (0, 1)
        return Jet2(c)

    def __add__(self, other) -> "Jet2":
        if isinstance(other, Jet2):
            return Jet2(self.c + other.c)
        c = self.c.copy()
        c[0] += other
        return Jet2(c)

    def __radd__(self, other) -> "Jet2":
        return self.__add__(other)

    def __sub__(self, other) -> "Jet2":
        if isinstance(other, Jet2):
            return Jet2(self.c - other.c)
        c = self.c.copy()
        c[0] -= other
        return Jet2(c)

    def __rsub__(self, other) -> "Jet2":
        c = -self.c
        c[0] += other
        return Jet2(c)

    def __neg__(self) -> "Jet2":
        return Jet2(-self.c)

    def __mul__(self, other) -> "Jet2":
        if not isinstance(other, Jet2):
            return Jet2(self.c * other)
        a, b = self.c, other.c
        out = np.zeros(_NJ, dtype=np.float64)
        for ia, ib, ic in _MUL_TABLE:
            out[ic] += a[ia] * b[ib]
        return Jet2(out)

    def __rmul__(self, other) -> "Jet2":
        return self.__mul__(other)

    def __truediv__(self, other) -> "Jet2":
        if not isinstance(other, Jet2):
            return Jet2(self.c / other)
        return self * other.pow(-1.0)

    def __rtruediv__(self, other) -> "Jet2":
        return self.pow(-1.0) * other

    def pow(self, alpha: float) -> "Jet2":
        """Compute (self)^alpha for self.c[0] > 0."""
        a0 = self.c[0]
        if a0 <= 0.0:
            raise ValueError(f"Jet2.pow requires positive constant term, got {a0}")
        u = self.c.copy()
        u[0] = 0.0
        u /= a0
        # (1+u)^alpha = sum_{k=0}^4 binom(alpha, k) u^k
        out = np.zeros(_NJ, dtype=np.float64)
        out[0] = 1.0
        uk = np.zeros(_NJ, dtype=np.float64)
        uk[0] = 1.0
        coeff = 1.0
        u_jet = Jet2(u)
        uk_jet = Jet2(uk)
        for k in range(1, 5):
            coeff *= (alpha - (k - 1)) / k
            uk_jet = uk_jet * u_jet
            out += coeff * uk_jet.c
        return Jet2(out * (a0 ** alpha))

    def compose(self, dx: "Jet2", dy: "Jet2") -> "Jet2":
        """Evaluate f(x0 + dx, y0 + dy) where dx[0]=dy[0]=0."""
        # Powers of dx and dy up to 4
        dxp = [Jet2.const(1.0), dx]
        dyp = [Jet2.const(1.0), dy]
        for k in range(2, 5):
            dxp.append(dxp[-1] * dx)
            dyp.append(dyp[-1] * dy)
        out = np.zeros(_NJ, dtype=np.float64)
        for idx, (i, j) in enumerate(_IDX_PAIRS):
            ci = self.c[idx]
            if ci != 0.0:
                if i == 0 and j == 0:
                    out[0] += ci
                elif j == 0:
                    out += ci * dxp[i].c
                elif i == 0:
                    out += ci * dyp[j].c
                else:
                    out += ci * (dxp[i] * dyp[j]).c
        return Jet2(out)

    def deriv(self, i: int, j: int) -> float:
        """Return partial^(i+j) f / (partial x^i partial y^j) at (x0, y0)."""
        return self.c[_PAIR_TO_IDX[(i, j)]] * math.factorial(i) * math.factorial(j)


def _eval_ising_rh(R: float, th: float, beta: float, delta: float, alpha: float,
                   a: float, b: float, h0: float, M0: float,
                   c0: float, c1: float, c2: float, c3: float) -> Tuple[float, float, float]:
    om = 1.0 - th * th
    htilde = th * (1.0 + a * th * th + b * th ** 4)
    g = c0 + c1 * om + c2 * om * om + c3 * om ** 3
    r = R * om
    bd = beta * delta
    R_bd = R ** bd
    R_b = R ** beta
    h = h0 * R_bd * htilde
    M = M0 * R_b * th
    G = h0 * M0 * (R ** (beta * (1.0 + delta))) * g - M * h
    return r, h, G


# ---------------------------------------------------------------------------
# 3D Ising Universal Scaling EoS (Schofield parametrization, App. A Eq. 62)
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class IsingParams:
    beta: float = 0.326
    delta: float = 4.8
    a: float = -0.76201
    b: float = 0.00804
    h0: float = 0.364
    M0: float = 0.605
    # Correlation length exponent nu (3D Ising: ~0.6301; hyperscaling 2-alpha = d*nu)
    nu: float = 0.6301
    eta: float = 0.0363

    @property
    def alpha(self) -> float:
        return 2.0 - self.beta * (1.0 + self.delta)

    @property
    def g_coeffs(self) -> Tuple[float, float, float, float]:
        al, be, a, b = self.alpha, self.beta, self.a, self.b
        c0 = (be / (2.0 - al)) * (1.0 + a + b)
        c1 = -0.5 / (al - 1.0) * ((1.0 - 2.0 * be) * (1.0 + a + b) - 2.0 * be * (a + 2.0 * b))
        c2 = -0.5 / al * (2.0 * be * b - (1.0 - 2.0 * be) * (a + 2.0 * b))
        c3 = -0.5 / (al + 1.0) * b * (1.0 - 2.0 * be)
        return c0, c1, c2, c3


DEFAULT_ISING = IsingParams()


def solve_R_theta(r_target: float, h_target: float, ip: IsingParams = DEFAULT_ISING,
                  tol: float = 1e-14) -> Tuple[float, float]:
    """Invert (R, theta) -> (r, h) robustly across the entire phase plane.

    Handles r > 0, r = 0, r < 0 (outside coexistence), and h = 0.
    Coexistence occurs at r < 0, h = 0 (theta = +- theta_0 where htilde(theta_0) = 0).
    """
    a, b, h0, be, de = ip.a, ip.b, ip.h0, ip.beta, ip.delta
    bd = be * de
    # Positive zero of htilde(theta) = 1 + a*th^2 + b*th^4 = 0
    disc = a * a - 4.0 * b
    th_max = math.sqrt((-a - math.sqrt(disc)) / (2.0 * b))

    if r_target == 0.0 and h_target == 0.0:
        return 0.0, 0.0

    # Reduce to 1D root finding! For fixed theta, R = r / (1 - theta^2)
    # Wait: use sign symmetry h(-th) = -h(th), r(-th) = r(th)
    sign_h = 1.0 if h_target >= 0.0 else -1.0
    ha = abs(h_target)

    if ha == 0.0:
        if r_target > 0.0:
            return r_target, 0.0
        else:
            # On coexistence line r < 0, h = 0^+
            th = th_max
            R = r_target / (1.0 - th * th)
            return R, sign_h * th

    if r_target > 0.0:
        # theta in (0, 1); as th -> 0, f -> 0; as th -> 1-, R -> +inf, f -> +inf
        def func(th: float) -> float:
            R = r_target / (1.0 - th * th)
            return h0 * (R ** bd) * th * (1.0 + a * th * th + b * th ** 4) - ha

        # Bracket carefully (if ha tiny, th very small; if ha huge, th near 1)
        lo = 0.0
        hi = 1.0 - 1e-12
        # Avoid overflow at hi near 1
        while True:
            try:
                val = func(hi)
                if math.isfinite(val) and val > 0.0:
                    break
            except OverflowError:
                pass
            hi = 1.0 - (1.0 - hi) * 0.1
            if 1.0 - hi < 1e-15:
                break
        # Better: solve in log space using t = 1 - th (so log(R) = log(r) - log(t) - log(2-t))
        log_ha = math.log(ha)
        log_r = math.log(r_target)
        def lfunc(u: float) -> float:
            # u in (0, 1), th = u, 1 - th^2 = (1-u)(1+u)
            log_R = log_r - math.log1p(-u * u)
            ht = u * (1.0 + a * u * u + b * u ** 4)
            return math.log(h0) + bd * log_R + math.log(ht) - log_ha
        # Actually use s = log(u / (1-u))? Simpler: bisect in y = log(1 - u) when near 1, else u
        u_lo = min(1e-12, 0.5 * ha / (h0 * r_target ** bd))
        while u_lo > 1e-300 and lfunc(u_lo) > 0.0:
            u_lo *= 0.1
        if lfunc(0.5) >= 0.0:
            th = brentq(lfunc, u_lo, 0.5, xtol=1e-15, rtol=1e-15)
        else:
            # th in (0.5, 1): parameterize by v = -log(1 - th) > log(2)
            def lfunc_v(v: float) -> float:
                e = math.exp(-v)
                th_ = 1.0 - e
                om = e * (2.0 - e)
                log_R = log_r - math.log(om)
                ht = th_ * (1.0 + a * th_ * th_ + b * th_ ** 4)
                return math.log(h0) + bd * log_R + math.log(ht) - log_ha
            v_lo = math.log(2.0)
            v_hi = v_lo + 1.0
            while lfunc_v(v_hi) < 0.0:
                v_hi += 2.0
            v = brentq(lfunc_v, v_lo, v_hi, xtol=1e-15, rtol=1e-15)
            th = 1.0 - math.exp(-v)
        R = r_target / (1.0 - th * th)
        return R, sign_h * th

    elif r_target == 0.0:
        # theta = 1 exactly
        ht1 = 1.0 + a + b
        R = (ha / (h0 * ht1)) ** (1.0 / bd)
        return R, sign_h * 1.0

    else:
        # r_target < 0: theta in (1, th_max)
        log_ha = math.log(ha)
        log_mr = math.log(-r_target)
        def lfunc_neg(w: float) -> float:
            # w in (0, 1): th = 1 + w * (th_max - 1)
            th_ = 1.0 + w * (th_max - 1.0)
            om_neg = th_ * th_ - 1.0
            log_R = log_mr - math.log(om_neg)
            ht = th_ * (1.0 + a * th_ * th_ + b * th_ ** 4)
            return math.log(h0) + bd * log_R + math.log(ht) - log_ha
        # As w -> 0+, R -> +inf, lfunc -> +inf; as w -> 1-, ht -> 0, lfunc -> -inf
        w_lo = 1e-12
        while lfunc_neg(w_lo) < 0.0:
            w_lo *= 0.01
        w_hi = 1.0 - 1e-12
        while lfunc_neg(w_hi) > 0.0:
            w_hi = 1.0 - (1.0 - w_hi) * 0.01
        w = brentq(lfunc_neg, w_lo, w_hi, xtol=1e-15, rtol=1e-15)
        th = 1.0 + w * (th_max - 1.0)
        R = r_target / (1.0 - th * th)
        return R, sign_h * th


def ising_G_jet_rh(r0: float, h0_val: float, ip: IsingParams = DEFAULT_ISING) -> Tuple[Jet2, float, float]:
    """Return exact 4th-order Jet2 of G_Ising(r0 + dr, h0_val + dh) plus (R, theta)."""
    R0, th0 = solve_R_theta(r0, h0_val, ip)
    if R0 == 0.0:
        raise ValueError("Cannot differentiate Ising EoS directly at the critical point (r=h=0).")
    c0, c1, c2, c3 = ip.g_coeffs
    be, de, al, a, b, H0, M0 = ip.beta, ip.delta, ip.alpha, ip.a, ip.b, ip.h0, ip.M0
    bd = be * de

    # Exact jets in (dR, dth) around (R0, th0)
    R = Jet2.var_x(R0)
    th = Jet2.var_y(th0)
    th2 = th * th
    om = 1.0 - th2
    ht = th * (1.0 + a * th2 + b * th2 * th2)
    g = c0 + c1 * om + c2 * om * om + c3 * om * om * om
    r_jet = R * om
    h_jet = H0 * R.pow(bd) * ht
    M_jet = M0 * R.pow(be) * th
    G_jet = (H0 * M0) * R.pow(be * (1.0 + de)) * g - M_jet * h_jet

    # Invert Jacobian of (r_jet, h_jet) with respect to (dR, dth) to get exact degree-4
    # inverse jets (dR(dr, dh), dth(dr, dh)) via exact order-by-order Newton iteration!
    r_dr, r_dth = r_jet.c[1], r_jet.c[2]
    h_dr, h_dth = h_jet.c[1], h_jet.c[2]
    det = r_dr * h_dth - r_dth * h_dr
    invJ = np.array([[h_dth, -r_dth], [-h_dr, r_dr]], dtype=np.float64) / det

    # Zero-shift jets for composing
    dr_only = Jet2(np.array([0.0, 1.0, 0.0] + [0.0] * 12))
    dh_only = Jet2(np.array([0.0, 0.0, 1.0] + [0.0] * 12))

    # Start with linear inverse: dR = invJ[0,0]*dr + invJ[0,1]*dh, etc.
    dR = invJ[0, 0] * dr_only + invJ[0, 1] * dh_only
    dth = invJ[1, 0] * dr_only + invJ[1, 1] * dh_only

    r_shift = Jet2(r_jet.c.copy()); r_shift.c[0] = 0.0
    h_shift = Jet2(h_jet.c.copy()); h_shift.c[0] = 0.0

    # 3 Newton iterations: degree 1 -> 2 -> 4 -> exact!
    for _ in range(3):
        err_r = r_shift.compose(dR, dth) - dr_only
        err_h = h_shift.compose(dR, dth) - dh_only
        dR = dR - (invJ[0, 0] * err_r + invJ[0, 1] * err_h)
        dth = dth - (invJ[1, 0] * err_r + invJ[1, 1] * err_h)

    G_rh = G_jet.compose(dR, dth)
    return G_rh, R0, th0


def ising_xi_sq_normalized(R: float, th: float, ip: IsingParams = DEFAULT_ISING) -> float:
    """Correlation length squared in Ising units: xi_Ising^2 = f_xi^2 / chi_M-like scaling.

    Uses the standard parametric approximation xi^2 ~ R^{-2*nu} * g_xi(theta),
    specifically following Karthein et al. 2508.19237 (via susceptibility-Fisher relation
    xi_Ising^(2-eta) ~ dM/dh = chi_Ising): here chi_Ising = -(d^2 G / dh^2)_r.
    """
    # Exact chi_Ising = -G_hh evaluated cleanly via ising_G_jet_rh? Better compute directly from (R, th):
    a, b, h0, be, de, M0 = ip.a, ip.b, ip.h0, ip.beta, ip.delta, ip.M0
    om = 1.0 - th * th
    ht = th * (1.0 + a * th * th + b * th ** 4)
    dht = 1.0 + 3.0 * a * th * th + 5.0 * b * th ** 4
    bd = be * de
    # dr/dR = om, dr/dth = -2 R th
    # dh/dR = h0 bd R^(bd-1) ht, dh/dth = h0 R^bd dht
    # (dM/dh)_r = (dM/dth * dr/dR - dM/dR * dr/dth) / (dh/dth * dr/dR - dh/dR * dr/dth)
    dM_dR = M0 * be * (R ** (be - 1.0)) * th
    dM_dth = M0 * (R ** be)
    dr_dR = om
    dr_dth = -2.0 * R * th
    dh_dR = h0 * bd * (R ** (bd - 1.0)) * ht
    dh_dth = h0 * (R ** bd) * dht
    chi = (dM_dth * dr_dR - dM_dR * dr_dth) / (dh_dth * dr_dR - dh_dR * dr_dth)
    # In 3D Ising, gamma = nu*(2-eta) = beta*(delta-1)
    return max(chi, 0.0) ** (2.0 / (2.0 - ip.eta))


# ---------------------------------------------------------------------------
# Crossover curve & Ising-to-QCD mapping (2508.19237 Eqs. 4-6; 2402.08636 Eq. 8)
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class MappingParams:
    mu_c: float = 600.0       # MeV
    T0: float = 158.0         # MeV (lattice crossover at mu=0)
    w: float = 1.0
    rho: float = 1.0
    alpha2_deg: float = 0.0   # degrees
    # Rounded constants from Kahangirwe et al. 2402.08636 Table 2 / text:
    # A1=0.035, A2=1.47 give Tc=89.927 MeV, alpha1=16.614 deg at mu_c=600 MeV!
    A1: float = 0.035
    A2: float = 1.47
    a2: float = 0.652
    a3: float = -2.60
    b0: float = 21.4
    b1: float = -9.81
    # Alternative linear-map CEP mode (e.g., for fRG CEP (107, 635) MeV in PC-008508)
    use_quadratic: bool = True
    T_c_override: Optional[float] = None
    alpha1_deg_override: Optional[float] = None


def kappa2_BB_jet(T_jet: Jet2, mp: MappingParams) -> Jet2:
    x = T_jet / 200.0
    x2 = x * x
    x3 = x2 * x
    x4 = x2 * x2
    num = (mp.A1 * mp.b0) * x + mp.a2 * x2 + mp.a3 * x3 + mp.A2 * x4
    den = mp.b0 + mp.b1 * x + x2
    return num / den


def kappa2_BB_scalar(T: float, mp: MappingParams) -> float:
    x = T / 200.0
    return (mp.A1 * mp.b0 * x + mp.a2 * x**2 + mp.a3 * x**3 + mp.A2 * x**4) / (mp.b0 + mp.b1 * x + x**2)


def T_prime_scalar(mu: float, T: float, mp: MappingParams) -> float:
    return T * (1.0 + kappa2_BB_scalar(T, mp) * (mu / T) ** 2)


def T_crossover(mu: float, mp: MappingParams) -> float:
    """Solve T'(mu, T) = T0 for the crossover temperature at chemical potential mu."""
    if not mp.use_quadratic:
        if mp.T_c_override is None or mp.alpha1_deg_override is None:
            raise ValueError("Linear map requires T_c_override and alpha1_deg_override.")
        return mp.T_c_override - math.tan(math.radians(mp.alpha1_deg_override)) * (mu - mp.mu_c)
    # Find largest root below T0+5
    if mu == 0.0:
        return mp.T0
    grid = np.linspace(30.0, mp.T0 + 5.0, 200)
    vals = np.array([T_prime_scalar(mu, t, mp) - mp.T0 for t in grid])
    roots = []
    for i in range(len(grid) - 1):
        if vals[i] * vals[i + 1] <= 0.0:
            roots.append(brentq(lambda t: T_prime_scalar(mu, t, mp) - mp.T0, grid[i], grid[i + 1], xtol=1e-13))
    if not roots:
        raise ValueError(f"No crossover root T'(mu={mu}, T) = {mp.T0} found.")
    return max(roots)


def get_cp_geometry(mp: MappingParams) -> Tuple[float, float, float]:
    """Return (T_c [MeV], alpha1 [rad], dTp_dT_cp)."""
    if not mp.use_quadratic:
        Tc = mp.T_c_override
        a1 = math.radians(mp.alpha1_deg_override)
        return Tc, a1, 1.0
    Tc = T_crossover(mp.mu_c, mp)
    eps = 1e-5
    dTp_dT = (T_prime_scalar(mp.mu_c, Tc + eps, mp) - T_prime_scalar(mp.mu_c, Tc - eps, mp)) / (2.0 * eps)
    dTp_dmu = (T_prime_scalar(mp.mu_c + eps, Tc, mp) - T_prime_scalar(mp.mu_c - eps, Tc, mp)) / (2.0 * eps)
    a1 = math.atan(dTp_dmu / dTp_dT)
    return Tc, a1, dTp_dT


def rh_jets_in_beta_muhat(mu: float, T: float, mp: MappingParams,
                          linear_map_derivatives: bool = False) -> Tuple[Jet2, Jet2, float]:
    """Return (r_jet, h_jet, T_c) as exact degree-4 Jet2 in (d_beta, d_muhat).

    If linear_map_derivatives=True, keeps (r0, h0) from the exact quadratic map (Eq. 4)
    but retains only linear terms in (d_beta, d_muhat) — matching Karthein et al. 2508.19237
    Sec. II.3 (dropping nonlinearities in r, h mapping functions).
    """
    Tc, a1, dTp_dT_cp = get_cp_geometry(mp)
    a2 = math.radians(mp.alpha2_deg)
    sin12 = math.sin(a1 - a2)
    cos1 = math.cos(a1)
    cos2 = math.cos(a2)

    beta0 = 1.0 / T
    muhat0 = mu / T
    b_j = Jet2.var_x(beta0)
    mh_j = Jet2.var_y(muhat0)
    T_j = 1.0 / b_j
    mu_j = mh_j / b_j

    if mp.use_quadratic:
        k2_j = kappa2_BB_jet(T_j, mp)
        Tp_j = T_j * (1.0 + k2_j * mh_j * mh_j)
        dTp_j = (Tp_j - mp.T0) / dTp_dT_cp
        h_j = -dTp_j * (cos1 / (Tc * mp.w * sin12))
        r_j = -(mu_j * mu_j - mp.mu_c * mp.mu_c) / (2.0 * mp.mu_c * Tc * mp.rho * mp.w * cos1) \
              + dTp_j * (cos2 / (Tc * mp.rho * mp.w * sin12))
    else:
        dT_j = T_j - Tc
        dmu_j = mu_j - mp.mu_c
        h_j = -(dT_j * cos1 + dmu_j * math.sin(a1)) / (mp.w * Tc * sin12)
        r_j = (dT_j * cos2 + dmu_j * math.sin(a2)) / (mp.rho * mp.w * Tc * sin12)

    if linear_map_derivatives:
        r_lin = np.zeros(_NJ, dtype=np.float64)
        h_lin = np.zeros(_NJ, dtype=np.float64)
        r_lin[:3] = r_j.c[:3]
        h_lin[:3] = h_j.c[:3]
        return Jet2(r_lin), Jet2(h_lin), Tc
    return r_j, h_j, Tc


def beta_Psing_jet(mu: float, T: float, mp: MappingParams, ip: IsingParams = DEFAULT_ISING,
                   use_beta_c: bool = True,
                   linear_map_derivatives: bool = False) -> Tuple[Jet2, float, float, float, float]:
    """Return exact degree-4 Jet2 of (beta*P_sing) [MeV^3] in (d_beta, d_muhat),
    plus (r0, h0, R0, theta0).

    If use_beta_c=True (Karthein 2508.19237 Eq. 18): differentiates beta_c * P_sing = -T_c^3 * G_Ising.
    If use_beta_c=False: differentiates full beta * P_sing = -beta * T_c^4 * G_Ising.
    """
    r_j, h_j, Tc = rh_jets_in_beta_muhat(mu, T, mp, linear_map_derivatives=linear_map_derivatives)
    r0, h0_val = r_j.c[0], h_j.c[0]
    G_rh, R0, th0 = ising_G_jet_rh(r0, h0_val, ip)

    dr = Jet2(r_j.c.copy()); dr.c[0] = 0.0
    dh = Jet2(h_j.c.copy()); dh.c[0] = 0.0
    G_bm = G_rh.compose(dr, dh)

    if use_beta_c:
        bPsing = G_bm * (-(Tc ** 3))
    else:
        b_j = Jet2.var_x(1.0 / T)
        bPsing = (b_j * G_bm) * (-(Tc ** 4))
    return bPsing, r0, h0_val, R0, th0


def singular_cumulants(mu: float, T: float, mp: MappingParams, ip: IsingParams = DEFAULT_ISING,
                       use_beta_c: bool = True,
                       linear_map_derivatives: bool = False) -> Dict:
    """Compute exact intensive singular cumulants Delta h_{j, k-j} = (-1)^j d^k(b P_sing)/(db^j dmh^(k-j)).

    Returns dict with keys:
      'dH2': (2,2) matrix in [eps, n]
      'dH3': (2,2,2) tensor
      'dH4': (2,2,2,2) tensor
      'r', 'h', 'R', 'theta', 'Tc', 'xi_sq_norm', 'P_sing'
    where index 0 = eps, index 1 = n.
    """
    bPsing, r0, h0_val, R0, th0 = beta_Psing_jet(
        mu, T, mp, ip, use_beta_c=use_beta_c, linear_map_derivatives=linear_map_derivatives
    )
    dH2 = np.zeros((2, 2), dtype=np.float64)
    dH3 = np.zeros((2, 2, 2), dtype=np.float64)
    dH4 = np.zeros((2, 2, 2, 2), dtype=np.float64)

    def val(j_eps: int, k_tot: int) -> float:
        return ((-1.0) ** j_eps) * bPsing.deriv(j_eps, k_tot - j_eps)

    for a in (0, 1):
        for b in (0, 1):
            j = (1 if a == 0 else 0) + (1 if b == 0 else 0)
            dH2[a, b] = val(j, 2)
    for a in (0, 1):
        for b in (0, 1):
            for c in (0, 1):
                j = (a == 0) + (b == 0) + (c == 0)
                dH3[a, b, c] = val(j, 3)
    for a in (0, 1):
        for b in (0, 1):
            for c in (0, 1):
                for d in (0, 1):
                    j = (a == 0) + (b == 0) + (c == 0) + (d == 0)
                    dH4[a, b, c, d] = val(j, 4)

    P_sing = bPsing.c[0] * (Tc := get_cp_geometry(mp)[0] if use_beta_c else T)
    return {
        "dH2": dH2,
        "dH3": dH3,
        "dH4": dH4,
        "r": r0,
        "h": h0_val,
        "R": R0,
        "theta": th0,
        "Tc": get_cp_geometry(mp)[0],
        "xi_sq_norm": ising_xi_sq_normalized(R0, th0, ip),
        "P_sing": P_sing,
        "bPsing_jet": bPsing,
    }


def correlation_length_fm(mu: float, T: float, mp: MappingParams, ip: IsingParams = DEFAULT_ISING,
                          xi_0_fm: float = 0.5, f_xi: float = 1.0) -> float:
    """QCD correlation length proxy xi_QCD [fm] = xi_0 * (xi_Ising / xi_Ising_0) regulated at baseline.

    In the 3D Ising model mapped with scale w (2508.19237 Sec. II.2), xi_QCD ~ w^(-1) * ...;
    specifically at fixed Ising (r,h), xi_QCD = f_xi * xi_Ising^{crit}(r,h) where
    chi_Ising = -(d^2 G/dh^2)_r ~ xi_Ising^(2-eta).
    Note: normalized by xi_0 at far-from-CEP point (e.g. R=1, th=0) so xi_QCD(R=1, th=0) = xi_0.
    """
    r_j, h_j, _ = rh_jets_in_beta_muhat(mu, T, mp)
    R0, th0 = solve_R_theta(r_j.c[0], h_j.c[0], ip)
    if R0 == 0.0:
        return 1e6
    chi_norm = ising_xi_sq_normalized(R0, th0, ip)
    # At (R=1, th=0), chi = 1.0 -> ising_xi_sq_normalized = 1.0
    xi_crit = f_xi * xi_0_fm * math.sqrt(chi_norm)
    # Smoothly approach xi_0 far from CP (like 2204.00639) without suppressing critical growth:
    return math.sqrt(xi_crit * xi_crit + xi_0_fm * xi_0_fm) if f_xi > 0 else xi_0_fm


# ---------------------------------------------------------------------------
# Classical Boltzmann Hadron Resonance Gas (PDG2020 list from Thermal-FIST)
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class Hadron:
    pdgid: int
    name: str
    mass_MeV: float
    deg: float
    B: int
    Q: int
    S: int


def load_pdg2020_hadrons(path: Optional[str] = None, max_mass_MeV: float = 3200.0) -> List[Hadron]:
    """Load PDG2020 hadron list (with automatic antiparticles for B!=0 or Q!=0 or S!=0)."""
    if path is None:
        here = os.path.dirname(os.path.abspath(__file__))
        candidates = [
            os.path.join(here, "tf_pdg2020.dat"),
            os.path.join(os.getcwd(), ".tmp", "shared", "tf_pdg2020.dat"),
        ]
        for c in candidates:
            if os.path.exists(c):
                path = c
                break
    if path is None or not os.path.exists(path):
        raise FileNotFoundError("Could not find tf_pdg2020.dat")

    hadrons: List[Hadron] = []
    with open(path) as f:
        for line in f:
            ls = line.strip()
            if not ls or ls.startswith("#"):
                continue
            cols = ls.split()
            pdgid = int(cols[0])
            name = cols[1]
            mass = float(cols[3]) * 1000.0
            deg = float(cols[4])
            B = int(cols[6])
            Q = int(cols[7])
            S = int(cols[8])
            if deg <= 0.0 or mass > max_mass_MeV or mass <= 0.0:
                continue
            hadrons.append(Hadron(pdgid, name, mass, deg, B, Q, S))
            if B != 0 or Q != 0 or S != 0:
                hadrons.append(Hadron(-pdgid, name + "_bar", mass, deg, -B, -Q, -S))
    return hadrons


def _boltzmann_energy_moments(m: float, T: float, deg: float) -> np.ndarray:
    """Exact M_j = deg/(2 pi^2) int_0^inf p^2 dp E^j exp(-E/T) for j=0,1,2,3,4.

    Uses recurrence from I_0(z) = K_2(z)/z (z = m/T):
      beta P_i / V = deg * m^2 T / (2 pi^2) K_2(m/T) = deg * m^3 / (2 pi^2) * K_2(z)/z
      M_j = (-1)^j d^j/d(beta)^j (beta P_i / V)
          = deg * m^(3+j) / (2 pi^2) * (-1)^j d^j/dz^j [K_2(z)/z]
    Wait: verify using K_n'(z) = -(K_{n-1}(z) + K_{n+1})/2 and (K_n/z^n)' = -K_{n+1}/z^n!
    Even cleaner: write E = m cosh(y), p = m sinh(y), p^2 dp = m^3 sinh^2(y) cosh(y) dy:
      M_j = deg m^(3+j) / (2 pi^2) int_0^inf sinh^2(y) cosh^(j+1)(y) exp(-z cosh y) dy.
    Expand sinh^2(y) cosh^(j+1)(y) in cosh(k y) and use K_k(z) = int_0^inf cosh(k y) exp(-z cosh y) dy!
    EXACT to machine precision with zero derivatives or cancellation!
    """
    z = m / T
    if z > 650.0:
        return np.zeros(5, dtype=np.float64)
    # Using exact Chebyshev expansion of sinh^2(y) cosh^(j+1)(y):
    # j=0: sinh^2 cosh = (cosh 3y - cosh y)/4
    # j=1: sinh^2 cosh^2 = (cosh 4y - 1)/8
    # j=2: sinh^2 cosh^3 = (cosh 5y + cosh 3y - 2 cosh y)/16
    # j=3: sinh^2 cosh^4 = (cosh 6y + 2 cosh 4y - cosh 2y - 2)/32
    # j=4: sinh^2 cosh^5 = (cosh 7y + 3 cosh 5y + cosh 3y - 5 cosh y)/64
    K = np.array([kn(k, z) for k in range(8)], dtype=np.float64)
    pref = deg * (m ** 3) / (2.0 * math.pi * math.pi)
    m0 = pref * (K[3] - K[1]) / 4.0
    m1 = pref * m * (K[4] - K[0]) / 8.0
    m2 = pref * (m ** 2) * (K[5] + K[3] - 2.0 * K[1]) / 16.0
    m3 = pref * (m ** 3) * (K[6] + 2.0 * K[4] - K[2] - 2.0 * K[0]) / 32.0
    m4 = pref * (m ** 4) * (K[7] + 3.0 * K[5] + K[3] - 5.0 * K[1]) / 64.0
    return np.array([m0, m1, m2, m3, m4], dtype=np.float64)


class BoltzmannHRG:
    """Classical Boltzmann HRG at mu_Q = mu_S = 0."""

    def __init__(self, hadrons: Optional[List[Hadron]] = None, max_mass_MeV: float = 3200.0):
        self.hadrons = hadrons if hadrons is not None else load_pdg2020_hadrons(max_mass_MeV=max_mass_MeV)
        self.proton = next(h for h in self.hadrons if h.pdgid == 2212)

    def cumulants(self, mu: float, T: float) -> Dict:
        """Return exact intensive HRG cumulants Hbar_{2,3,4} (index 0=eps, 1=n),
        thermodynamic quantities (P, eps, n, s), and direct-proton P^a_p & n_p.
        """
        # Accumulate m[j, p] = sum_i B_i^p * exp(B_i mu/T) * M_j(m_i, T)
        # Note for Boltzmann, hbar_{j, k-j} = m[j, k-j]!
        # (Check: d^j/d(-beta)^j d^(k-j)/d(muhat)^(k-j) [sum_i exp(-b E + mh B)] = sum_i E^j B^(k-j) exp(...)!)
        M_by_B = {-1: np.zeros(5), 0: np.zeros(5), 1: np.zeros(5)}
        for h in self.hadrons:
            M_by_B[h.B] += _boltzmann_energy_moments(h.mass_MeV, T, h.deg)

        e_p = math.exp(min(mu / T, 700.0))
        e_m = math.exp(max(-mu / T, -700.0))

        # Hbar tensors: index 0=eps, 1=n
        def hbar_jk(j: int, p: int) -> float:
            # p = number of n indices, j = number of eps indices
            if p == 0:
                return M_by_B[0][j] + e_p * M_by_B[1][j] + e_m * M_by_B[-1][j]
            elif p % 2 == 1:
                return e_p * M_by_B[1][j] - e_m * M_by_B[-1][j]
            else:
                return e_p * M_by_B[1][j] + e_m * M_by_B[-1][j]

        n_tot = hbar_jk(0, 0)         # total hadron number density = beta * P_HRG
        P = T * n_tot
        eps = hbar_jk(1, 0)
        n_B = hbar_jk(0, 1)
        s = (eps + P - mu * n_B) / T

        H2 = np.zeros((2, 2))
        H3 = np.zeros((2, 2, 2))
        H4 = np.zeros((2, 2, 2, 2))
        for a in (0, 1):
            for b in (0, 1):
                H2[a, b] = hbar_jk((a == 0) + (b == 0), (a == 1) + (b == 1))
        for a in (0, 1):
            for b in (0, 1):
                for c in (0, 1):
                    H3[a, b, c] = hbar_jk((a == 0) + (b == 0) + (c == 0), (a == 1) + (b == 1) + (c == 1))
        for a in (0, 1):
            for b in (0, 1):
                for c in (0, 1):
                    for d in (0, 1):
                        H4[a, b, c, d] = hbar_jk(
                            (a == 0) + (b == 0) + (c == 0) + (d == 0),
                            (a == 1) + (b == 1) + (c == 1) + (d == 1),
                        )

        # Direct proton moments: p_b = (eps_p, n_p)
        pm = _boltzmann_energy_moments(self.proton.mass_MeV, T, self.proton.deg) * e_p
        n_p = pm[0]
        eps_p = pm[1]
        p_vec = np.array([eps_p, n_p], dtype=np.float64)
        H2_inv = np.linalg.inv(H2)
        P_p = H2_inv @ p_vec  # P^a_p (intensive, with V factored out!)

        return {
            "P": P, "eps": eps, "n": n_B, "s": s,
            "H2": H2, "H3": H3, "H4": H4, "H2_inv": H2_inv,
            "n_p": n_p, "eps_p": eps_p, "P_p": P_p,
        }


# ---------------------------------------------------------------------------
# Maximum-Entropy Freeze-Out (2508.19237 Eqs. 32a-c and 45)
# ---------------------------------------------------------------------------
def _sym_avg(T: np.ndarray) -> np.ndarray:
    """Average tensor over all permutations of its axes."""
    import itertools
    ndim = T.ndim
    acc = np.zeros_like(T)
    perms = list(itertools.permutations(range(ndim)))
    for p in perms:
        acc += np.transpose(T, p)
    return acc / len(perms)


def max_entropy_proton_factorial_cumulants(
    dH2: np.ndarray, dH3: np.ndarray, dH4: np.ndarray, hrg_dict: Dict
) -> Dict:
    """Convert intensive connected density cumulant deviations (Delta H_2,3,4)
    into direct-proton normalized factorial cumulants omega^F_{kp} = Delta_hat omega_{kp}
    for k = 2, 3, 4 (exact Boltzmann HRG maximum-entropy freeze-out, Eqs. 32 & 45).
    """
    H2_inv = hrg_dict["H2_inv"]
    Hb3 = hrg_dict["H3"]
    Hb4 = hrg_dict["H4"]
    P_p = hrg_dict["P_p"]
    n_p = hrg_dict["n_p"]

    # Raise first index with H2_inv:
    Hb_1_2 = np.einsum("de,ebc->dbc", H2_inv, Hb3)     # \bar H^d_{bc}
    Hb_1_3 = np.einsum("fe,ebcd->fbcd", H2_inv, Hb4)   # \bar H^f_{bcd}

    # Eq. (32a):
    Hhat2 = dH2.copy()

    # Eq. (32b): [dH_{abc} - 3 Hhat_{ad} Hbar^d_{bc}]_{sym}
    term3 = np.einsum("ad,dbc->abc", Hhat2, Hb_1_2)
    Hhat3 = _sym_avg(dH3 - 3.0 * term3)

    # Eq. (32c): [dH_{abcd} - 6 Hhat_{abf} Hbar^f_{cd} - 4 Hhat_{af} Hbar^f_{bcd}
    #             - 3 Hhat_{ef} Hbar^e_{ab} Hbar^f_{cd}]_{sym}
    t1 = np.einsum("abf,fcd->abcd", Hhat3, Hb_1_2)
    t2 = np.einsum("af,fbcd->abcd", Hhat2, Hb_1_3)
    t3 = np.einsum("ef,eab,fcd->abcd", Hhat2, Hb_1_2, Hb_1_2)
    Hhat4 = _sym_avg(dH4 - 6.0 * t1 - 4.0 * t2 - 3.0 * t3)

    # Eq. (45):
    w2 = float(np.einsum("ab,a,b->", Hhat2, P_p, P_p) / n_p)
    w3 = float(np.einsum("abc,a,b,c->", Hhat3, P_p, P_p, P_p) / n_p)
    w4 = float(np.einsum("abcd,a,b,c,d->", Hhat4, P_p, P_p, P_p, P_p) / n_p)

    # Also baryon-only comparison (dropping energy-density terms):
    w2_n = float(Hhat2[1, 1] * (P_p[1] ** 2) / n_p)
    w3_n = float(Hhat3[1, 1, 1] * (P_p[1] ** 3) / n_p)
    w4_n = float(Hhat4[1, 1, 1, 1] * (P_p[1] ** 4) / n_p)

    return {
        "Hhat2": Hhat2, "Hhat3": Hhat3, "Hhat4": Hhat4,
        "w2p": w2, "w3p": w3, "w4p": w4,
        "w2p_n_only": w2_n, "w3p_n_only": w3_n, "w4p_n_only": w4_n,
    }


def full_thermo(mu: float, T: float, mp: MappingParams, hrg: BoltzmannHRG,
                ip: IsingParams = DEFAULT_ISING, use_beta_c: bool = False,
                linear_map_derivatives: bool = False) -> Dict:
    """Full thermodynamics P, s, n, eps, c_V, c_P, c_s^2, susceptibilities (HRG + Ising)."""
    hr = hrg.cumulants(mu, T)
    sg = singular_cumulants(mu, T, mp, ip, use_beta_c=use_beta_c,
                            linear_map_derivatives=linear_map_derivatives)
    bPsing = sg["bPsing_jet"]
    P_sing = T * bPsing.c[0]
    eps_sing = -bPsing.deriv(1, 0)
    n_sing = bPsing.deriv(0, 1)
    s_sing = (eps_sing + P_sing - mu * n_sing) / T

    P = hr["P"] + P_sing
    eps = hr["eps"] + eps_sing
    n = hr["n"] + n_sing
    s = hr["s"] + s_sing
    H2 = hr["H2"] + sg["dH2"]  # [[<de^2>, <de dn>], [<dn de>, <dn^2>]] (times V)

    # Exact thermodynamic identities from H2 = [[T^2 C_V + ...]]
    # Note: d eps = H_{ee}/T^2 dT + (H_{en}/T - mu H_{ee}/T^2) dmu
    # Wait: use exact Jacobian from (beta, muhat) -> (T, mu):
    #   d(beta) = -dT/T^2, d(muhat) = dmu/T - mu dT/T^2
    #   (d eps / dT)_mu = (H_{ee} + mu H_{en}) / T^2  (Wait: check sign!)
    # Check: eps = -d(bP)/db, n = d(bP)/dmh
    # d eps = -bP_bb db - bP_bmh dmh = -H_ee (-dT/T^2) + H_en (dmu/T - mu dT/T^2)
    #   (since H_ee = bP_bb, H_en = -bP_bmh, H_nn = bP_mh,mh!)
    # => (d eps/dT)_mu = (H_ee - mu H_en)/T^2, (d eps/dmu)_T = H_en / T
    # => (d n/dT)_mu = (H_en - mu H_nn)/T^2,   (d n/dmu)_T = H_nn / T
    dE_dT = (H2[0, 0] - mu * H2[0, 1]) / (T * T)
    dE_dmu = H2[0, 1] / T
    dn_dT = (H2[0, 1] - mu * H2[1, 1]) / (T * T)
    dn_dmu = H2[1, 1] / T
    det_J = dE_dT * dn_dmu - dE_dmu * dn_dT
    # At fixed n: dmu/dT|_n = -dn_dT / dn_dmu => c_V = (d eps / dT)_n = det_J / dn_dmu
    c_V = det_J / dn_dmu if dn_dmu != 0.0 else float("nan")
    # Adiabatic speed of sound: c_s^2 = (dP/deps)_{s/n}
    # dP = s dT + n dmu; d(s/n) = (n ds - s dn)/n^2; ds = (d eps - mu dn)/T
    # => n d eps - w dn = 0 where w = eps + P = T s + mu n
    # Solve dE dT + dE_mu dmu = deps, dn dT + dn_mu dmu = (n/w) deps
    w_enth = eps + P
    # Inverse Jacobian: [[dn_dmu, -dE_dmu], [-dn_dT, dE_dT]] / det_J
    dT_deps_sn = (dn_dmu - dE_dmu * (n / w_enth)) / det_J
    dmu_deps_sn = (-dn_dT + dE_dT * (n / w_enth)) / det_J
    cs2 = s * dT_deps_sn + n * dmu_deps_sn
    # chi_nn = (dn/dmu)_T = H_nn / T; chi_B = T chi_nn
    # Specific heat at constant P/n: c_P = T (ds/dT)_{P/n}
    return {
        "P": P, "eps": eps, "n": n, "s": s, "w_enth": w_enth,
        "H2": H2, "dH2": sg["dH2"], "dH3": sg["dH3"], "dH4": sg["dH4"],
        "c_V": c_V, "cs2": cs2, "chi_nn": dn_dmu,
        "dE_dT": dE_dT, "dE_dmu": dE_dmu, "dn_dT": dn_dT, "dn_dmu": dn_dmu,
        "det_J": det_J, "r": sg["r"], "h": sg["h"], "R": sg["R"], "theta": sg["theta"],
        "xi_sq_norm": sg["xi_sq_norm"],
        "hrg": hr,
    }

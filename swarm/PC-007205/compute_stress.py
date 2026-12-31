#!/usr/bin/env python3
"""
PC-007205: Quantitative wave-packet evaluation of the D(t)-generated local stress
tensor T_D^{ij}(x, t=0) for relativistic spin-0 hadrons and spin-averaged spin-1/2
nucleons across packet width, packet shape, form-factor multipole, mass/radius ratio,
and Lorentz boost / mean momentum.

Conventions (natural units hbar = c = 1, metric (+, -, -, -)):
  q = p' - p, P = (p + p')/2, t = q^2 = (E' - E)^2 - q^2 <= 0.
  Spin-0: <p'|T_D^{mu nu}(0)|p> = (1/2) (q^mu q^nu - g^{mu nu} q^2) D(t).
  Spin-1/2 (spin-averaged, ZAMF): multiplied by
      f_{1/2}(P, q) = [m + (E' + E)/2 - t/(4m)] / sqrt((E'+m)(E+m)).
  States normalized as <p'|p> = 2E (2 pi)^3 delta^3(p' - p); packet normalized as
      int d^3p |phi(p)|^2 = 1.
  D(0) = -1 throughout (all stresses are strictly linear in D(0)).

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \\
      python3 compute_stress.py
"""
from __future__ import annotations

import json
import math
import os
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy import integrate, interpolate, optimize, special

HBARC_GEV_FM = 0.1973269804
OUT_DIR = Path(__file__).resolve().parent / "data"


# =============================================================================
# 1. Exact kinematics (cancellation-free)
# =============================================================================
def minus_t_spherical(P: np.ndarray, q: float, mu: np.ndarray, m: float):
    """Exact cancellation-free -t = q^2 - (E_+ - E_-)^2 >= 0, plus E_+, E_-."""
    one_m_mu2 = np.maximum(0.0, 1.0 - mu * mu)
    P2 = P * P
    pmu = P * mu
    mperp2 = m * m + P2 * one_m_mu2
    pplus2 = (pmu + 0.5 * q) ** 2 + P2 * one_m_mu2
    pminus2 = (pmu - 0.5 * q) ** 2 + P2 * one_m_mu2
    Ep = np.sqrt(m * m + pplus2)
    Em = np.sqrt(m * m + pminus2)
    x = pmu * pmu - 0.25 * q * q
    denom_pos = mperp2 + Ep * Em + x
    denom_neg = mperp2 + mperp2 * (mperp2 + 2.0 * pmu * pmu + 0.5 * q * q) / (Ep * Em - x)
    denom = np.where(x >= 0.0, denom_pos, denom_neg)
    mt = 2.0 * mperp2 * q * q / denom
    return mt, Ep, Em


def minus_t_vec(P_dot_q: np.ndarray, P2: np.ndarray, q2: float, m: float):
    """Exact cancellation-free -t for general 3-vectors (P, q) given P.q, P^2, q^2."""
    if q2 == 0.0:
        E = np.sqrt(m * m + P2)
        return np.zeros_like(E), E, E
    q = math.sqrt(q2)
    mu = np.clip(P_dot_q / np.maximum(np.sqrt(P2) * q, 1e-300), -1.0, 1.0)
    P = np.sqrt(P2)
    return minus_t_spherical(P, q, mu, m)


# =============================================================================
# 2. Form factors and exact analytic Breit / 2D-LF / R->0 references
# =============================================================================
@dataclass(frozen=True)
class HadronModel:
    name: str
    m: float          # GeV
    kind: str         # 'multipole' or 'double_pole'
    Lam: float        # GeV (for multipole; for double_pole, reference scale m_sigma)
    n: int            # pole order (1,2,3) for multipole; 2 for double_pole
    m2: float = 0.0   # second pole mass for double_pole
    spin: str = "0"   # '0' or '1/2'
    D0: float = -1.0

    def eval_D(self, mt: np.ndarray) -> np.ndarray:
        if self.kind == "multipole":
            return self.D0 / (1.0 + mt / (self.Lam * self.Lam)) ** self.n
        return self.D0 / ((1.0 + mt / (self.Lam * self.Lam)) * (1.0 + mt / (self.m2 * self.m2)))

    def int_D_dt(self) -> float:
        """Exact integral int_{-inf}^0 dt D(t) (diverges for n=1)."""
        if self.kind == "multipole":
            if self.n <= 1:
                return math.nan
            return self.D0 * self.Lam * self.Lam / (self.n - 1)
        a2, b2 = self.Lam * self.Lam, self.m2 * self.m2
        return self.D0 * (a2 * b2 / (b2 - a2)) * math.log(b2 / a2)

    @property
    def D_prime_0(self) -> float:
        """dD/dt at t = 0 (negative for D0 < 0 since D(t) = D0 (1 - t/Lam^2)^-n)."""
        if self.kind == "multipole":
            return self.D0 * self.n / (self.Lam * self.Lam)
        return self.D0 * (1.0 / (self.Lam * self.Lam) + 1.0 / (self.m2 * self.m2))

    @property
    def R_D(self) -> float:
        """Slope radius sqrt(6 D'(0) / D(0)) in GeV^-1."""
        return math.sqrt(6.0 * self.D_prime_0 / self.D0)

    @property
    def R_mech(self) -> float:
        """Breit mechanical radius sqrt(6 D(0) / int_{-inf}^0 dt D(t)) in GeV^-1."""
        I = self.int_D_dt()
        if not math.isfinite(I):
            return math.nan
        return math.sqrt(6.0 * self.D0 / I)

    @property
    def lambda_C_bar(self) -> float:
        return 1.0 / self.m


MODELS: dict[str, HadronModel] = {
    "proton_tripole_s0": HadronModel("proton_tripole_s0", 0.938272, "multipole", 1.27, 3, spin="0"),
    "proton_tripole_s12": HadronModel("proton_tripole_s12", 0.938272, "multipole", 1.27, 3, spin="1/2"),
    "proton_dipole_s0": HadronModel("proton_dipole_s0", 0.938272, "multipole", 1.01, 2, spin="0"),
    "pion_dipole_s0": HadronModel("pion_dipole_s0", 0.139570, "multipole", 0.85, 2, spin="0"),
    "pion_dp_s0": HadronModel("pion_dp_s0", 0.139570, "double_pole", 0.63, 2, m2=1.27, spin="0"),
    "pion_monopole_s0": HadronModel("pion_monopole_s0", 0.139570, "multipole", 0.85, 1, spin="0"),
    "pion_tripole_s0": HadronModel("pion_tripole_s0", 0.139570, "multipole", 1.041033, 3, spin="0"),
    "heavy_m10_tripole": HadronModel("heavy_m10_tripole", 12.7, "multipole", 1.27, 3, spin="0"),
    "heavy_m30_tripole": HadronModel("heavy_m30_tripole", 38.1, "multipole", 1.27, 3, spin="0"),
}


def breit_nr_ps(r: np.ndarray, model: HadronModel):
    """Exact closed-form nonrelativistic/static Breit-frame p(r), s(r) for r > 0."""
    m, D0 = model.m, model.D0
    r = np.asarray(r, dtype=float)
    r_safe = np.maximum(r, 1e-30)
    if model.kind == "multipole":
        L = model.Lam
        x = L * r_safe
        ex = np.exp(-x)
        if model.n == 1:
            # p = D0 L^4/(24 pi m) e^{-Lr}/r (for r > 0; minus (D0 L^2/(6m)) delta^3(r) at r=0)
            p = D0 * L**4 / (24.0 * math.pi * m) * ex / r_safe
            s = -D0 * L**2 / (16.0 * math.pi * m) * ex * (3.0 + 3.0 * x + x * x) / (r_safe**3)
        elif model.n == 2:
            p = D0 * L**5 / (48.0 * math.pi * m) * ex * (1.0 - 2.0 / x)
            s = -D0 * L**5 / (32.0 * math.pi * m) * ex * (1.0 + 1.0 / x)
        elif model.n == 3:
            p = D0 * L**5 / (192.0 * math.pi * m) * ex * (x - 3.0)
            s = -D0 * L**5 / (128.0 * math.pi * m) * ex * x
        else:
            raise ValueError(model.n)
        return p, s
    # double pole = m1^2 m2^2 / (m2^2 - m1^2) * [mono(m1) - mono(m2)]
    m1, m2 = model.Lam, model.m2
    c = (m1 * m1 * m2 * m2) / (m2 * m2 - m1 * m1)
    p1, s1 = breit_nr_ps(r_safe, HadronModel("tmp1", m, "multipole", m1, 1, D0=D0))
    p2, s2 = breit_nr_ps(r_safe, HadronModel("tmp2", m, "multipole", m2, 1, D0=D0))
    return c * (p1 / (m1 * m1) - p2 / (m2 * m2)), c * (s1 / (m1 * m1) - s2 / (m2 * m2))


def D_2d_exact(b: np.ndarray, model: HadronModel):
    """Exact 2D FT D_tilde(b) = int d^2q/(2pi)^2 D(-q^2) e^{-iq.b} and d/db, d^2/db^2."""
    b = np.asarray(b, dtype=float)
    b_safe = np.maximum(b, 1e-30)
    D0 = model.D0

    def mono_derivs(L):
        x = L * b_safe
        k0 = special.kn(0, x)
        k1 = special.kn(1, x)
        # D_2d = D0 L^2 / (2 pi) K0(x)
        # d/dx K0 = -K1; d^2/dx^2 K0 = K0 + K1/x
        pref = D0 * L * L / (2.0 * math.pi)
        f0 = pref * k0
        f1 = -pref * L * k1
        f2 = pref * L * L * (k0 + k1 / x)
        return f0, f1, f2

    if model.kind == "multipole":
        L = model.Lam
        x = L * b_safe
        if model.n == 1:
            return mono_derivs(L)
        elif model.n == 2:
            # D_2d = D0 L^2 / (4 pi) x K1(x)
            # d/dx [x K1] = -x K0; d^2/dx^2 [x K1] = -K0 + x K1
            pref = D0 * L * L / (4.0 * math.pi)
            k0 = special.kn(0, x)
            k1 = special.kn(1, x)
            return pref * x * k1, -pref * L * x * k0, pref * L * L * (x * k1 - k0)
        elif model.n == 3:
            # D_2d = D0 L^2 / (16 pi) x^2 K2(x)
            # d/dx [x^2 K2] = -x^2 K1; d^2/dx^2 [x^2 K2] = x^2 K0 - x K1
            pref = D0 * L * L / (16.0 * math.pi)
            k0 = special.kn(0, x)
            k1 = special.kn(1, x)
            k2 = special.kn(2, x)
            return pref * x * x * k2, -pref * L * x * x * k1, pref * L * L * (x * x * k0 - x * k1)
        raise ValueError(model.n)
    m1, m2 = model.Lam, model.m2
    c = (m1 * m1 * m2 * m2) / (m2 * m2 - m1 * m1)
    a0, a1, a2 = mono_derivs(m1)
    b0, b1, b2 = mono_derivs(m2)
    return (
        c * (a0 / (m1 * m1) - b0 / (m2 * m2)),
        c * (a1 / (m1 * m1) - b1 / (m2 * m2)),
        c * (a2 / (m1 * m1) - b2 / (m2 * m2)),
    )


def lf_2d_ps(b: np.ndarray, model: HadronModel):
    """Exact 2D LF stress (divided by m, i.e. (P^+/m) int dx^- T_D^{ij} = (1/4m) FT[(q^i q^j - q^2 d^{ij})D]).
    p_LF(b) = (1/(8m)) (D'' + D'/b), s_LF(b) = -(1/(4m)) (D'' - D'/b).
    With T_LF^{ij} = d^{ij} p_LF + (b^i b^j/b^2 - d^{ij}/2) s_LF."""
    b_safe = np.maximum(np.asarray(b, dtype=float), 1e-30)
    _, d1, d2 = D_2d_exact(b_safe, model)
    p_lf = (d2 + d1 / b_safe) / (8.0 * model.m)
    s_lf = -(d2 - d1 / b_safe) / (4.0 * model.m)
    return p_lf, s_lf


def r0_zamf_reg_ps(r: np.ndarray, model: HadronModel, inv_P: float):
    """Exact Panteleeva et al. (2211.09596) R->0 ZAMF regular parts for r > 0.
    p_{R->0}(r) = c_inf delta^3(r) + (1/24) <1/P> (1/r) [2 D_2d''(r) + 3 D_2d'(r)/r],
    s_{R->0}(r) = (1/8)  <1/P> (1/r) [D_2d''(r) - 2 D_2d'(r)/r]  (check sign via FT!)."""
    # Let's double check s_{R->0}(r) formula from angular average of LF stress:
    # For n_hat = z_hat, T_D^{ij} = (1/2) <1/2P> [delta(z)(d^{ij} (-nabla_perp^2 D_2d) + d_i d_j D_2d) + ...].
    # Contract with (r^i r^j/r^2 - 1/3 d^{ij}) * 3/2, average over n_hat:
    # Use: (1/4) <1/P> int_0^1 dmu q^2 D(-q^2(1-mu^2)) (-j_2(qr)) -> evaluated by exact formula below!
    b_safe = np.maximum(np.asarray(r, dtype=float), 1e-30)
    _, d1, d2 = D_2d_exact(b_safe, model)
    p_reg = (inv_P / 24.0) * (2.0 * d2 + 3.0 * d1 / b_safe) / b_safe
    # Exact analytic s_{R->0}(r) for r > 0 via delta(r_par) back-projection:
    # For n_hat = z_hat, q^i q^j D(-q_perp^2) -> -d_i d_j (delta(z) D_2d(r_perp)).
    # Project onto (r_hat_i r_hat_j - 1/3 d_ij) * 3/2 at fixed r, average over eta = n_hat.r_hat:
    # r_hat_i r_hat_j d_i d_j = d^2/dr^2 at fixed angle; Laplacian = delta''(z) D_2d + delta(z) nabla_perp^2 D_2d.
    # Let's integrate over eta in [-1,1] with 1/2:
    #   delta(r eta) -> 1/(2 r) at eta=0, r_perp = r
    #   delta''(r eta) -> (1/(2 r^3)) d^2/deta^2 |_{eta=0}
    # On D_2d(r sqrt(1-eta^2)), d^2/deta^2 |_{eta=0} = -r D_2d'(r).
    # For r_hat_i r_hat_j (-d_i d_j)(delta(r eta) D_2d(r sqrt(1-eta^2))):
    #   = -d^2/dr^2 [delta(r eta) D_2d(r sqrt(1-eta^2))] -> average over eta:
    #   Wait: d/dr (f(r eta)) = eta f'(r eta); d^2/dr^2 = eta^2 f''(r eta); integrate eta^2 delta''(r eta) = 2/(2 r^3) = 1/r^3 -> wait:
    #   d^2/dr^2 [D_2d(r sin th) * delta(r cos th)]:
    #   Using 1/2 int d(cos th) -> -(1/2r) D_2d''(r) + 0 + ... wait: check exact coeff via Filon transform of K_s^{R->0}!
    # Exact derivation: let g(r) = int (d^2 n / 4pi) delta(n.r) D_2d(r_perp) = (1/(2r)) D_2d(r).
    # Since K_s^{R->0} = (1/4)<1/P> q^2 int_0^1 dmu D(-q^2(1-mu^2)), note that for ANY radial function h(r):
    #   int d^3q/(2pi)^3 (q_hat_i q_hat_j - d_ij/3) q^2 H(q) e^{-iq.r} = -(r_hat_i r_hat_j - d_ij/3) r (d/dr)((1/r) (d/dr) h(r)).
    # Here H(q) = int (d^2 n / 4pi) D(-q_perp^2), so h(r) = g(r) = D_2d(r) / (2r)!!
    # Check: (1/r) d/dr [D_2d/(2r)] = (r D_2d' - D_2d) / (2 r^3).
    # Differentiate again and multiply by r: (1/2) [D_2d''/r^2 - 3 D_2d'/r^3 + 3 D_2d/r^4]!
    # Multiply by -(1/4)<1/P> -> -(inv_P / 8) ... wait check sign: for D_2d < 0, at small r, 3 D_2d/r^4 < 0 so s > 0!
    d0 = D_2d_exact(b_safe, model)[0]
    s_reg = -(inv_P / 8.0) * (d2 / b_safe - 3.0 * d1 / (b_safe**2) + 3.0 * d0 / (b_safe**3))
    # Wait: check power of r! g = D_2d/(2r) has dim L^-1 * D_2d = L^-3 * D0.
    # d^2 g / dr^2 has dim L^-5 * D0 = GeV^5 * D0. Times <1/P> (GeV^-1) = GeV^4!
    # Check D_2d'' / r: dim L^-2 / L = L^-3? NO! D_2d has dim L^-2 * D0 (since d^2q D = L^-2)!
    # g = D_2d/(2r) has dim L^-3; g'' has dim L^-5!
    # Compute r * d/dr[(1/r) g'] with g = D_2d / (2r):
    #   g'  = (r D1 - D0) / (2 r^2)
    #   g'/r = (r D1 - D0) / (2 r^3)
    #   d/dr(g'/r) = [(D1 + r D2 - D1) r^3 - 3 r^2 (r D1 - D0)] / (2 r^6) = (r^2 D2 - 3 r D1 + 3 D0) / (2 r^4)
    #   r d/dr(g'/r) = (D2/r - 3 D1/r^2 + 3 D0/r^3) / 2! Wait: dim of D2/r = L^-4/L = L^-5! YES!
    #   Check p_reg dim: D2/r = L^-4/L = L^-5; times <1/P> = L^-4 = GeV^4! YES!
    return p_reg, s_reg


# =============================================================================
# 3. Spherical Bessel Filon quadrature (exact cubic-Hermite / spline-based)
# =============================================================================
def _int_uk_exp_i_w_u(u0: float, u1: float, w: np.ndarray):
    """Exact integrals I_k = int_{u0}^{u1} u^k exp(i w u) du for k = 0,1,2,3 (shifted to t = u - u0 in [0, h]).
    Returns array of shape (4, len(w)) for shifted t^k."""
    h = u1 - u0
    z = w * h  # real array
    # Use Taylor series for |z| < 0.5 to avoid catastrophic cancellation
    small = np.abs(z) < 0.5
    res = np.zeros((4, len(w)), dtype=np.complex128)
    if np.any(small):
        zs = z[small]
        for k in range(4):
            s = np.zeros_like(zs, dtype=np.complex128)
            term = np.ones_like(zs, dtype=np.complex128)
            for n in range(18):
                if n > 0:
                    term = term * (1j * zs) / n
                s += term / (n + k + 1)
            res[k, small] = (h ** (k + 1)) * s
    if np.any(~small):
        wb = w[~small]
        eb = np.exp(1j * wb * h)
        inv = 1.0 / (1j * wb)
        I0 = (eb - 1.0) * inv
        I1 = (h * eb - I0) * inv
        I2 = (h * h * eb - 2.0 * I1) * inv
        I3 = (h * h * h * eb - 3.0 * I2) * inv
        res[0, ~small] = I0
        res[1, ~small] = I1
        res[2, ~small] = I2
        res[3, ~small] = I3
    return res


def filon_j0_j2_from_spline(qs: np.ndarray, K: np.ndarray, rs: np.ndarray, ell: int):
    """
    Evaluate (1/(2 pi^2)) int_0^{qmax} q^2 K(q) j_ell(q r) dq for ell in {0, 2}
    using exact analytic integrals of the cubic spline of f(q) = K(q) * q (for ell=0)
    or K(q) / q (for ell=2) — avoiding any singularity at q=0!
    Wait:
      ell = 0: q^2 K(q) j_0(qr) = (1/r) [q K(q)] sin(qr)   (r > 0)
      ell = 2: q^2 K(q) j_2(qr) = (1/r) [q K(q)] [ (3/(qr)^2 - 1) sin(qr) - (3/(qr)) cos(qr) ].
    Since K(q) ~ q^2 as q -> 0, [K(q) / q^2] is smooth at q = 0!
    For robustness at arbitrary r (including r -> 0), use exact direct GL for qr < 8
    and cubic-spline Filon for intervals where max(r*(q_{i+1}-q_i)) > 0.3!
    """
    rs = np.asarray(rs, dtype=float)
    out = np.zeros_like(rs)
    cs = interpolate.CubicSpline(qs, K, bc_type="natural")
    # Build piecewise polynomial for K(q) on each interval [q_i, q_{i+1}]
    # K(q_i + t) = c3 t^3 + c2 t^2 + c1 t + c0
    c3, c2, c1, c0 = cs.c  # shape (len(qs)-1,)
    dq = np.diff(qs)
    q0 = qs[:-1]

    # Separate small r (where direct 8-pt GL per interval is exact and avoids 1/(qr)^3 cancellation)
    xgl, wgl = np.polynomial.legendre.leggauss(8)
    t_gl = 0.5 * (xgl + 1.0)  # [0, 1]
    w_gl = 0.5 * wgl

    for ir, r in enumerate(rs):
        if r == 0.0:
            if ell == 0:
                # Exact integral of cubic spline * q^2
                acc = 0.0
                for k in range(len(dq)):
                    h = dq[k]
                    a = q0[k]
                    # int_0^h (a+t)^2 (c0+c1 t+c2 t^2+c3 t^3) dt
                    ts = h * t_gl
                    val = ((a + ts) ** 2) * (c0[k] + ts * (c1[k] + ts * (c2[k] + ts * c3[k])))
                    acc += h * np.sum(w_gl * val)
                out[ir] = acc / (2.0 * math.pi**2)
            else:
                out[ir] = 0.0
            continue

        # Classify intervals: direct GL if h*r <= 0.6 or q0*r < 2.0 (for ell=2), else Filon
        if ell == 0:
            use_filon = (dq * r) > 0.5
        else:
            use_filon = ((dq * r) > 0.5) & ((q0 * r) > 2.5)
        acc = 0.0
        idx_gl = np.nonzero(~use_filon)[0]
        if len(idx_gl) > 0:
            h = dq[idx_gl][:, None]
            a = q0[idx_gl][:, None]
            ts = h * t_gl[None, :]
            qq = a + ts
            Kv = c0[idx_gl, None] + ts * (c1[idx_gl, None] + ts * (c2[idx_gl, None] + ts * c3[idx_gl, None]))
            jl = special.spherical_jn(ell, qq * r)
            acc += np.sum(h * w_gl[None, :] * qq * qq * Kv * jl)

        idx_f = np.nonzero(use_filon)[0]
        if len(idx_f) > 0:
            # Evaluate analytic int_0^h (a+t)^m (c0+c1 t+c2 t^2+c3 t^3) exp(i r t) dt
            # For ell=0: q K(q) sin(qr) / r
            # For ell=2: (1/r) [ -q K(q) sin(qr) - (3/r) K(q) cos(qr) + (3/r^2) (K(q)/q) sin(qr) ]
            # To avoid spline division by q, evaluate (K(q)/q) with its own cubic spline on q > 0!
            for k in idx_f:
                a = q0[k]
                h = dq[k]
                phase = np.exp(1j * r * a)
                # Compute shifted moments I_m = int_0^h t^m e^{i r t} dt for m=0..4
                z = r * h
                inv = 1.0 / (1j * r)
                eb = np.exp(1j * z)
                I = np.empty(5, dtype=np.complex128)
                I[0] = (eb - 1.0) * inv
                for m in range(1, 5):
                    I[m] = (h**m * eb - m * I[m - 1]) * inv
                # Polynomial coeffs of K(a+t)
                ck = (c0[k], c1[k], c2[k], c3[k])
                # int K(a+t) e^{i r (a+t)} dt
                int_K = phase * (ck[0]*I[0] + ck[1]*I[1] + ck[2]*I[2] + ck[3]*I[3])
                # int (a+t) K(a+t) e^{i r (a+t)} dt
                int_qK = a * int_K + phase * (ck[0]*I[1] + ck[1]*I[2] + ck[2]*I[3] + ck[3]*I[4])
                if ell == 0:
                    acc += int_qK.imag / r
                else:
                    # For K(q)/q on [a, a+h] (where a*r > 2.5 so a > 0), fit local cubic via 4 GL nodes or Taylor
                    u4 = a + np.array([0.0, h/3.0, 2.0*h/3.0, h])
                    K4 = ck[0] + (u4-a)*(ck[1] + (u4-a)*(ck[2] + (u4-a)*ck[3]))
                    y4 = K4 / u4
                    # Fit cubic in t = u - a
                    d0 = y4[0]
                    t1, t2, t3 = h/3.0, 2.0*h/3.0, h
                    # Vandermonde exact for 4 equally spaced points (0,1,2,3)*(h/3)
                    s1, s2, s3 = y4[1]-y4[0], y4[2]-y4[0], y4[3]-y4[0]
                    ds = h / 3.0
                    # Newton forward differences
                    d1 = s1
                    d2 = y4[2] - 2*y4[1] + y4[0]
                    d3 = y4[3] - 3*y4[2] + 3*y4[1] - y4[0]
                    # Expand d0 + d1*x + d2*x(x-1)/2 + d3*x(x-1)(x-2)/6 with x = t/ds
                    b0 = d0
                    b1 = (d1 - 0.5*d2 + d3/3.0) / ds
                    b2 = (0.5*d2 - 0.5*d3) / (ds*ds)
                    b3 = (d3 / 6.0) / (ds**3)
                    int_Kq = phase * (b0*I[0] + b1*I[1] + b2*I[2] + b3*I[3])
                    acc += (-int_qK.imag / r) - (3.0 * int_K.real / (r*r)) + (3.0 * int_Kq.imag / (r**3))

        out[ir] = acc / (2.0 * math.pi**2)
    return out


# =============================================================================
# 4. Packet shapes (all normalized int d^3p |phi(p)|^2 = 1)
# =============================================================================
# Precomputed exact constants for RMS matching sigma_R = sqrt(<R^2>/3)
def _compute_sgp_constants():
    I2 = integrate.quad(lambda u: u**2 * np.exp(-2 * u**4), 0, np.inf)[0]
    Ip2 = integrate.quad(lambda u: u**2 * (4 * u**3) ** 2 * np.exp(-2 * u**4), 0, np.inf)[0]
    a_sig = math.sqrt(3.0 * I2 / Ip2)
    norm_c = 1.0 / math.sqrt(4.0 * math.pi * I2)
    return a_sig, norm_c


_SGP_A_OVER_SIG, _SGP_NORM = _compute_sgp_constants()
_COMP_J0 = 128.0 / 315.0 * (1.0 / 11.0)  # wait: compute directly below!
_COMP_J0 = integrate.quad(lambda r: r**2 * (1.0 - r**2) ** 4, 0, 1)[0]
_COMP_J2 = integrate.quad(lambda r: r**4 * (1.0 - r**2) ** 4, 0, 1)[0]
_COMP_A_OVER_SIG = math.sqrt(3.0 * _COMP_J0 / _COMP_J2)  # sqrt(13)


def packet_phi(p: np.ndarray, sigma: float, shape: str) -> np.ndarray:
    """Normalized spherically symmetric momentum-space wave packet phi(|p|).
    For all shapes except 'lorentz_r', sigma = sqrt(<R^2>/3) is the per-axis RMS width.
    For 'lorentz_r' (psi ~ (1 + R^2/a^2)^-1, <R^2> = inf), we set a = sqrt(3)*sigma
    (matching the 'exp_p' scale parameter)."""
    p = np.asarray(p, dtype=float)
    if shape == "gauss":
        return (2.0 * sigma * sigma / math.pi) ** 0.75 * np.exp(-(sigma * sigma) * p * p)
    elif shape == "exp_r":
        # psi ~ e^{-R/a}, a = sigma, phi(p) = 2 sqrt(2) a^{3/2} / (pi (1 + a^2 p^2)^2)
        a = sigma
        u = a * p
        return (2.0 * math.sqrt(2.0) * a**1.5 / math.pi) / ((1.0 + u * u) ** 2)
    elif shape == "exp_p":
        # phi ~ e^{-a p}, psi ~ (1 + R^2/a^2)^-2, a = sqrt(3)*sigma
        a = math.sqrt(3.0) * sigma
        # int 4 pi p^2 e^{-2ap} dp = 4 pi * 2 / (2a)^3 = pi / a^3
        return (a**1.5 / math.sqrt(math.pi)) * np.exp(-a * p)
    elif shape == "yukawa_r":
        # psi ~ e^{-R/a}/R, <R^2>=a^2/2 => a = sqrt(6)*sigma
        a = math.sqrt(6.0) * sigma
        u = a * p
        return (a**1.5 / math.pi) / (1.0 + u * u)
    elif shape == "supergauss_p":
        # phi ~ exp(-(a p)^4)
        a = _SGP_A_OVER_SIG * sigma
        u = a * p
        return _SGP_NORM * (a**1.5) * np.exp(-(u**4))
    elif shape == "compact_r":
        # psi(R) = C (1 - R^2/a^2)^2 theta(a - R), a = sqrt(13)*sigma
        a = _COMP_A_OVER_SIG * sigma
        u = a * p
        small = u < 0.15
        ft = np.empty_like(u)
        if np.any(small):
            us = u[small]
            # Taylor of int_0^1 r^2 (1-r^2)^2 j_0(u r) dr
            s = np.zeros_like(us)
            for k in range(8):
                coeff = ((-1.0) ** k) / math.factorial(2 * k + 1)
                # int_0^1 r^{2k+2} (1-r^2)^2 dr = B(k+3/2, 3)/2 = 1/(2k+3) - 2/(2k+5) + 1/(2k+7)
                mom = 1.0 / (2 * k + 3) - 2.0 / (2 * k + 5) + 1.0 / (2 * k + 7)
                s += coeff * mom * (us ** (2 * k))
            ft[small] = s
        if np.any(~small):
            ub = u[~small]
            ft[~small] = 8.0 * ((15.0 - 6.0 * ub * ub) * np.sin(ub) - (15.0 * ub - ub**3) * np.cos(ub)) / (ub**7)
        # phi(p) = (a^3 / (2pi)^3)^{1/2} * 4 pi ft / sqrt(4 pi J0) = a^{3/2} / sqrt(2 pi^2 J0) * ft
        # Check: int d^3p |phi|^2 = 4 pi a^3 / (2 pi^2 J0) int p^2 ft^2 dp = (2/(pi J0)) int u^2 ft^2 du.
        # Since psi_tilde(p) = 4 pi a^3 ft, int d^3p/(2pi)^3 |psi_tilde|^2 = (4pi)^2 a^6 / (2pi)^3 * 4pi int p^2 ft^2 dp = 8 a^3 int u^2 ft^2 du = 4 pi a^3 J0
        # => int u^2 ft^2 du = (pi / 2) J0 => norm = sqrt(2 / (pi * J0)) / sqrt(4 pi)? Wait:
        # int 4 pi p^2 |C ft|^2 dp = 4 pi C^2 a^{-3} (pi/2) J0 = 2 pi^2 C^2 a^{-3} J0 = 1 => C = a^{3/2} / sqrt(2 pi^2 J0).
        return (a**1.5 / math.sqrt(2.0 * math.pi**2 * _COMP_J0)) * ft
    elif shape == "lorentz_r":
        # psi ~ (1 + R^2/a^2)^-1, phi(p) = sqrt(a/(2 pi)) * exp(-a p) / p
        # Check: int 4 pi p^2 (a/(2pi)) e^{-2ap}/p^2 dp = 2 a * (1/(2a)) = 1.
        a = math.sqrt(3.0) * sigma
        p_safe = np.maximum(p, 1e-300)
        return math.sqrt(a / (2.0 * math.pi)) * np.exp(-a * p) / p_safe
    else:
        raise ValueError(f"Unknown shape {shape}")


def packet_inv_P(sigma: float, shape: str, m: float | None = None) -> float:
    """Exact <1/P>_phi (returns inf for lorentz_r)."""
    if shape == "gauss":
        return 2.0 * sigma * math.sqrt(2.0 / math.pi)
    elif shape == "exp_r":
        return sigma * 16.0 / (3.0 * math.pi)
    elif shape == "exp_p":
        return math.sqrt(3.0) * sigma
    elif shape == "yukawa_r":
        return sigma * 2.0 * math.sqrt(6.0) / math.pi
    elif shape == "supergauss_p":
        I2 = integrate.quad(lambda u: u**2 * np.exp(-2 * u**4), 0, np.inf)[0]
        I1 = integrate.quad(lambda u: u * np.exp(-2 * u**4), 0, np.inf)[0]
        return sigma * _SGP_A_OVER_SIG * (I1 / I2)
    elif shape == "compact_r":
        val = integrate.quad(
            lambda u: 4.0 * math.pi * u * (packet_phi(u, 1.0, "compact_r")) ** 2,
            0.0,
            25.0,
            limit=400,
        )[0]
        return sigma * val
    elif shape == "lorentz_r":
        return math.inf
    raise ValueError(shape)


def packet_avg_sumrule(sigma: float, shape: str, m: float) -> float:
    """Exact wave-packet D-term moment factor <(1 - v_P^2/2)/E_P>_phi."""
    # Use log-spaced / piecewise GL quadrature in u = sigma * P
    if shape == "gauss":
        xk, wk = np.polynomial.legendre.leggauss(120)
        u = 3.5 * (xk + 1.0)
        wu = 3.5 * wk
        wP = 4.0 * math.pi * u * u * (packet_phi(u, 1.0, "gauss")) ** 2 * wu
    elif shape == "supergauss_p":
        xk, wk = np.polynomial.legendre.leggauss(120)
        u = 1.6 * (xk + 1.0)
        wu = 1.6 * wk
        wP = 4.0 * math.pi * u * u * (packet_phi(u, 1.0, "supergauss_p")) ** 2 * wu
    elif shape == "compact_r":
        # Oscillatory tail; break into panels of width pi / a
        a1 = _COMP_A_OVER_SIG
        edges = np.linspace(0.0, 20.0 / a1, 40)
        edges = np.concatenate([edges, np.geomspace(20.0 / a1, 80.0 / a1, 20)[1:]])
        u, wu = _panel_gl(edges, 16)
        wP = 4.0 * math.pi * u * u * (packet_phi(u, 1.0, "compact_r")) ** 2 * wu
    else:
        # Smooth algebraic or exponential tails: split [0, 1], [1, 10], [10, 1e4]
        edges = np.concatenate([[0.0], np.geomspace(1e-6, 1e4, 48)])
        u, wu = _panel_gl(edges, 12)
        wP = 4.0 * math.pi * u * u * (packet_phi(u, 1.0, shape)) ** 2 * wu
    P = u / sigma
    E = np.sqrt(m * m + P * P)
    v2 = (P * P) / (E * E)
    return float(np.sum(wP * (1.0 - 0.5 * v2) / E))


def _panel_gl(edges: np.ndarray, n_per_panel: int):
    x, w = np.polynomial.legendre.leggauss(n_per_panel)
    t = 0.5 * (x + 1.0)
    wt = 0.5 * w
    a = edges[:-1, None]
    h = np.diff(edges)[:, None]
    pts = (a + h * t[None, :]).ravel()
    wts = (h * wt[None, :]).ravel()
    return pts, wts


# =============================================================================
# 5. Momentum-space kernels K_p(q), K_s(q), K_cons(q) (zero mean momentum)
# =============================================================================
def _build_mu_grid(q: float, L_scale: float, nu: int):
    """3-panel adaptive angular grid on mu in [0, 1] resolving the collinear peak
    at u = sqrt(1-mu^2) ~ L_scale/q, intermediate u, and mu ~ 0 (even for monopole n=1)."""
    if q > 2.0 * L_scale:
        n1 = max(24, nu // 2)
        n2 = max(16, nu // 4)
        n3 = max(16, nu - n1 - n2)
        u_a = min(0.25, 6.0 * L_scale / q)
        x1, w1 = np.polynomial.legendre.leggauss(n1)
        alpha_max = math.atan(u_a * q / L_scale)
        alpha = 0.5 * (x1 + 1.0) * alpha_max
        wa = 0.5 * w1 * alpha_max
        u1 = (L_scale / q) * np.tan(alpha)
        du1 = (L_scale / q) / (np.cos(alpha) ** 2) * wa
        mu1 = np.sqrt(1.0 - u1 * u1)
        wmu1 = (u1 / mu1) * du1

        u_b = 0.7
        x2, w2 = np.polynomial.legendre.leggauss(n2)
        la, lb = math.log(u_a), math.log(u_b)
        u2 = np.exp(0.5 * (x2 + 1.0) * (lb - la) + la)
        du2 = 0.5 * w2 * (lb - la) * u2
        mu2 = np.sqrt(1.0 - u2 * u2)
        wmu2 = (u2 / mu2) * du2

        x3, w3 = np.polynomial.legendre.leggauss(n3)
        mu_top = math.sqrt(1.0 - u_b * u_b)
        mu3 = 0.5 * (x3 + 1.0) * mu_top
        wmu3 = 0.5 * w3 * mu_top
        return np.concatenate([mu1, mu2, mu3]), np.concatenate([wmu1, wmu2, wmu3])
    xmu, wmu = np.polynomial.legendre.leggauss(nu)
    return 0.5 * (xmu + 1.0), 0.5 * wmu


def _build_P_grid(q: float, sigma: float, shape: str, nP: int):
    """Adaptive radial P grid in [0, inf) capturing both P ~ 1/sigma and the
    kinematic collinear-onset kink at P = q/2 (critical for light hadrons m*sigma << 1!)."""
    if shape == "gauss":
        ks = 0.5 * q * sigma
        kmax = 6.5
        if ks <= 0.05 or ks >= kmax - 0.5:
            xk, wk = np.polynomial.legendre.leggauss(nP)
            k = 0.5 * kmax * (xk + 1.0)
            return k / sigma, 0.5 * kmax * wk / sigma
        pts = [0.0, max(0.0, ks - 0.3), max(0.0, ks - 0.05), ks, ks + 0.05, ks + 0.3, kmax]
        edges = np.unique([p for p in pts if 0.0 <= p <= kmax])
        npp = max(12, nP // max(1, len(edges) - 1) + 4)
        k, wk = _panel_gl(edges, npp)
        return k / sigma, wk / sigma
    if shape == "supergauss_p":
        kmax = 3.3 / _SGP_A_OVER_SIG
        ks = 0.5 * q * sigma
        if ks <= 0.05 or ks >= kmax - 0.3:
            xk, wk = np.polynomial.legendre.leggauss(nP)
            k = 0.5 * kmax * (xk + 1.0)
            return k / sigma, 0.5 * kmax * wk / sigma
        pts = [0.0, max(0.0, ks - 0.25), max(0.0, ks - 0.05), ks, ks + 0.05, ks + 0.25, kmax]
        edges = np.unique([p for p in pts if 0.0 <= p <= kmax])
        npp = max(12, nP // max(1, len(edges) - 1) + 4)
        k, wk = _panel_gl(edges, npp)
        return k / sigma, wk / sigma
    # Non-Gaussian general: geometric panels covering [0, max(100/sigma, 10*q)] + cluster near q/2
    P_sig = 1.0 / sigma
    if shape == "compact_r":
        a = _COMP_A_OVER_SIG * sigma
        # Resolve oscillations of period 2pi/a up to ~ 16/a, plus tail if q/2 is larger
        P_hi = max(40.0 / a, 1.5 * q + 15.0 / a)
        # Cluster near q/2 when q/2 > 2/a
        pts_list = [0.0, 2.0 / a, 4.0 / a, 6.0 / a, 8.0 / a, 10.0 / a, 12.0 / a, 16.0 / a, 24.0 / a, 40.0 / a]
        if q * 0.5 > 2.0 / a:
            c = 0.5 * q
            pts_list += [max(0.0, c - d / a) for d in (8.0, 4.0, 2.0, 1.0, 0.3)]
            pts_list += [c, c + 0.3 / a, c + 1.0 / a, c + 2.0 / a, c + 4.0 / a, c + 8.0 / a]
        if P_hi > 40.0 / a:
            pts_list += list(np.geomspace(40.0 / a, P_hi, 8))
        edges = np.unique(np.clip(pts_list, 0.0, P_hi))
        npp = max(12, nP // max(1, len(edges) - 1) + 4)
        return _panel_gl(edges, npp)

    # Smooth algebraic or exponential packets (exp_r, exp_p, yukawa_r, lorentz_r)
    tail_mult = 20000.0 if shape == "yukawa_r" else (400.0 if shape == "exp_r" else 35.0)
    P_hi = max(tail_mult * P_sig, 0.5 * q + tail_mult * P_sig)
    pts_list = [0.0] + list(np.geomspace(1e-4 * P_sig, P_hi, 22))
    if 0.5 * q > 1e-3 * P_sig:
        c = 0.5 * q
        # Resolve sharp peak/integrable singularity at p_- = |P - q/2| -> 0!
        for d in (10.0, 3.0, 1.0, 0.3, 0.1, 0.03, 0.01, 0.002, 0.0):
            if c - d * P_sig > 0.0:
                pts_list.append(c - d * P_sig)
            if d > 0.0 and c + d * P_sig < P_hi:
                pts_list.append(c + d * P_sig)
    edges = np.unique(pts_list)
    npp = max(8, min(20, int(round(2.5 * nP / max(1, len(edges) - 1)))))
    return _panel_gl(edges, npp)


def compute_K_at_q(
    qs: np.ndarray,
    sigma: float,
    model: HadronModel,
    shape: str = "gauss",
    nP: int = 48,
    nu: int = 48,
):
    """Compute K_p(q), K_s(q), and K_cons(q) on array qs (zero mean momentum).
    Convention:
      p(r) = (1/(2 pi^2)) int_0^inf q^2 dq K_p(q) j_0(qr)
      s(r) = -(1/(2 pi^2)) int_0^inf q^2 dq K_s(q) j_2(qr)
      p' + (2/3) s' + (2/r) s = (1/(2 pi^2)) int_0^inf q^3 dq K_cons(q) j_1(qr)
    where K_cons carries (1/2) (q^0)^2 D(q^2)."""
    L_scale = model.Lam
    Kp = np.empty(len(qs))
    Ks = np.empty(len(qs))
    Kc = np.empty(len(qs))
    m = model.m

    for iq, q in enumerate(qs):
        q = float(q)
        mu, wmu = _build_mu_grid(q, L_scale, nu)
        MU = mu[None, :]
        P_vec, wP_vec = _build_P_grid(q, sigma, shape, nP)
        Pc = P_vec[:, None]
        if shape == "gauss":
            k2 = (sigma * P_vec) ** 2
            norm_P = (8.0 * math.sqrt(2.0 / math.pi)) * (sigma**3) * P_vec * P_vec * np.exp(-2.0 * k2) * wP_vec
            mt, Ep, Em = minus_t_spherical(Pc, q, MU, m)
            W = norm_P[:, None] * wmu[None, :]
            env = math.exp(-0.5 * sigma * sigma * q * q)
        else:
            mt, Ep, Em = minus_t_spherical(Pc, q, MU, m)
            one_m_mu2 = np.maximum(0.0, 1.0 - MU * MU)
            pplus = np.sqrt((Pc * MU + 0.5 * q) ** 2 + Pc * Pc * one_m_mu2)
            pminus = np.sqrt((Pc * MU - 0.5 * q) ** 2 + Pc * Pc * one_m_mu2)
            # Factor 2 for evenness in mu in [-1, 1], and 2 pi for phi_P => 4 pi
            phi_prod = packet_phi(pplus, sigma, shape) * packet_phi(pminus, sigma, shape)
            W = (4.0 * math.pi * (P_vec * P_vec * wP_vec)[:, None]) * wmu[None, :] * phi_prod
            env = 1.0

        Dval = model.eval_D(mt)
        if model.spin == "0":
            S = 1.0
        else:
            S = (m + 0.5 * (Ep + Em) + 0.25 * mt / m) / np.sqrt((Ep + m) * (Em + m))
        pref = S / np.sqrt(4.0 * Ep * Em)
        common = W * pref * Dval
        q2 = q * q
        q0_sq = np.maximum(0.0, (Ep - Em) ** 2)
        Kp[iq] = env * np.sum(common * (-0.5 * mt + (1.0 / 6.0) * q2))
        Ks[iq] = env * np.sum(common * (0.5 * q2))
        Kc[iq] = env * np.sum(common * (0.5 * q0_sq))
    return Kp, Ks, Kc


def build_q_grid(model: HadronModel, sigma: float, shape: str, nq_base: int = 120):
    """Smooth monotonic linear+log q grid covering [0, qmax] resolving BOTH Lam and 1/sigma.
    (No post-hoc array merging, so neighboring panel ratios stay strictly bounded and cubic
    splines never suffer sliver overshoot.)"""
    L = model.Lam
    if shape in ("gauss", "supergauss_p"):
        qmax = max(35.0 * L, 9.0 / sigma)
    elif shape in ("exp_p", "lorentz_r"):
        qmax = max(35.0 * L, 18.0 / sigma)
    elif shape == "compact_r":
        qmax = max(35.0 * L, 18.0 * _COMP_A_OVER_SIG / sigma)
    elif shape == "exp_r":
        qmax = max(40.0 * L, 80.0 / sigma)
    else:  # yukawa_r (slow C/q^2 decay; combined with exact 1-term IBP tail!)
        qmax = max(40.0 * L, 600.0 / sigma)
    q_lo = min(0.05 * L, 0.05 / sigma)
    n_lin = max(12, nq_base // 10)
    n_log = max(90, nq_base)
    part1 = np.linspace(0.0, q_lo, n_lin, endpoint=False)
    part2 = np.geomspace(q_lo, qmax, n_log)
    return np.concatenate([part1, part2])


def compute_profiles_sph(
    rs: np.ndarray,
    sigma: float,
    model: HadronModel,
    shape: str = "gauss",
    nP: int = 48,
    nu: int = 48,
    nq_base: int = 120,
):
    qs = build_q_grid(model, sigma, shape, nq_base=nq_base)
    Kp, Ks, Kc = compute_K_at_q(qs, sigma, model, shape=shape, nP=nP, nu=nu)
    p = filon_j0_j2_from_spline(qs, Kp, rs, ell=0)
    s = -filon_j0_j2_from_spline(qs, Ks, rs, ell=2)
    # Exact 1-term integration-by-parts tail correction for algebraic-tail shapes at r > 0:
    #   int_Q^inf q^2 K(q) j_0(qr) dq / (2pi^2) ~ +Q K(Q) cos(Qr) / (2pi^2 r^2)
    #  -int_Q^inf q^2 K(q) j_2(qr) dq / (2pi^2) ~ +Q K(Q) cos(Qr) / (2pi^2 r^2) (since j_2(x) ~ -sin(x)/x)
    if shape in ("yukawa_r", "exp_r", "compact_r"):
        Q = float(qs[-1])
        pos = rs > 0.0
        if np.any(pos):
            rp = rs[pos]
            cQ = np.cos(Q * rp) / (2.0 * math.pi**2 * rp * rp)
            p = p.copy()
            s = s.copy()
            p[pos] += Q * float(Kp[-1]) * cQ
            s[pos] += Q * float(Ks[-1]) * cQ
    return qs, Kp, Ks, Kc, p, s


# =============================================================================
# 6. Error metrics (unnormalized & shape-normalized)
# =============================================================================
def profile_metrics(r: np.ndarray, f: np.ndarray, g: np.ndarray, r_lo: float, r_hi: float):
    """Compare f against reference g on [r_lo, r_hi] using spherical measure r^2 dr.
    Returns dict with rel L2, rel Linf, cosine similarity, shape-normalized L2 and Linf,
    and optimal scale alpha* minimizing ||alpha f - g||_L2."""
    mask = (r >= r_lo) & (r <= r_hi)
    rm = r[mask]
    fm = f[mask]
    gm = g[mask]
    w = rm * rm
    ng = math.sqrt(float(np.trapezoid(w * gm * gm, rm)))
    nf = math.sqrt(float(np.trapezoid(w * fm * fm, rm)))
    ip = float(np.trapezoid(w * fm * gm, rm))
    rel_l2 = math.sqrt(float(np.trapezoid(w * (fm - gm) ** 2, rm))) / max(ng, 1e-300)
    rel_linf = float(np.max(np.abs(fm - gm)) / max(np.max(np.abs(gm)), 1e-300))
    cos_sim = ip / max(nf * ng, 1e-300)
    alpha_opt = ip / max(nf * nf, 1e-300)
    # Shape-normalized (unit L2) error
    fn = fm / max(nf, 1e-300)
    gn = gm / max(ng, 1e-300)
    shape_l2 = math.sqrt(max(0.0, float(np.trapezoid(w * (fn - gn) ** 2, rm))))
    # Shape-normalized via optimal scalar alpha_opt = <f, g> / ||f||^2
    # (equals |sin theta| = sqrt(1 - cos^2 theta), symmetric in (f, g); alpha_opt > 0 whenever cos_sim > 0)
    shape_l2_opt = math.sqrt(max(0.0, float(np.trapezoid(w * (alpha_opt * fm - gm) ** 2, rm)))) / max(ng, 1e-300)
    shape_linf_opt = float(np.max(np.abs(alpha_opt * fm - gm)) / max(np.max(np.abs(gm)), 1e-300))
    return {
        "rel_L2": rel_l2,
        "rel_Linf": rel_linf,
        "cos_sim": cos_sim,
        "alpha_opt": alpha_opt,
        "shape_L2_unit": shape_l2,
        "shape_L2_opt": shape_l2_opt,
        "shape_Linf_opt": shape_linf_opt,
        "norm_ratio": nf / max(ng, 1e-300),
    }


def pairwise_spread_summary(
    r: np.ndarray,
    store: dict[str, np.ndarray],
    sh_list: list[str],
    r_lo: float,
    r_hi: float,
    ref_shape: str = "gauss",
) -> dict:
    """Compute strictly order-independent pairwise L2 spreads across sh_list on [r_lo, r_hi].
    Primary symmetric spread:
      d_max(f, g) = ||f - g||_L2 / max(||f||_L2, ||g||_L2).
    Also reports:
      d_rms(f, g) = ||f - g||_L2 / sqrt((||f||_L2^2 + ||g||_L2^2) / 2),
      d_min(f, g) = max(||f - g||_L2 / ||f||_L2, ||f - g||_L2 / ||g||_L2) = ||f - g||_L2 / min(||f||_L2, ||g||_L2),
      max_vs_gauss = max_a ||f_a - f_gauss||_L2 / ||f_gauss||_L2,
      shape_L2_opt = max_{a != b} sqrt(1 - cos^2 theta(f_a, f_b)),
      shape_L2_unit = max_{a != b} sqrt(2 (1 - cos theta(f_a, f_b))).
    """
    mask = (r >= r_lo) & (r <= r_hi)
    rm = r[mask]
    w = rm * rm
    f_map = {sh: store[sh][mask] for sh in sh_list}
    norms = {sh: math.sqrt(float(np.trapezoid(w * f_map[sh] ** 2, rm))) for sh in sh_list}

    best_dmax = (0.0, None)
    best_drms = (0.0, None)
    best_dmin = (0.0, None)
    best_sh_opt = (0.0, None)
    best_sh_unit = (0.0, None)
    min_cos = (2.0, None)

    n = len(sh_list)
    for i in range(n):
        a = sh_list[i]
        fa, na = f_map[a], norms[a]
        for j in range(i + 1, n):
            b = sh_list[j]
            fb, nb = f_map[b], norms[b]
            diff = math.sqrt(float(np.trapezoid(w * (fa - fb) ** 2, rm)))
            ip = float(np.trapezoid(w * fa * fb, rm))
            cos = max(-1.0, min(1.0, ip / max(na * nb, 1e-300)))
            pair_sorted = sorted([a, b])
            dmax = diff / max(na, nb, 1e-300)
            drms = diff / max(math.sqrt(0.5 * (na * na + nb * nb)), 1e-300)
            if nb <= na:
                dmin = diff / max(nb, 1e-300)
                dmin_pair = [a, b]  # a relative to b (smaller norm denominator)
            else:
                dmin = diff / max(na, 1e-300)
                dmin_pair = [b, a]  # b relative to a (smaller norm denominator)
            sh_opt = math.sqrt(max(0.0, 1.0 - cos * cos))
            sh_unit = math.sqrt(max(0.0, 2.0 * (1.0 - cos)))
            if dmax > best_dmax[0]:
                best_dmax = (dmax, pair_sorted)
            if drms > best_drms[0]:
                best_drms = (drms, pair_sorted)
            if dmin > best_dmin[0]:
                best_dmin = (dmin, dmin_pair)
            if sh_opt > best_sh_opt[0]:
                best_sh_opt = (sh_opt, pair_sorted)
            if sh_unit > best_sh_unit[0]:
                best_sh_unit = (sh_unit, pair_sorted)
            if cos < min_cos[0]:
                min_cos = (cos, pair_sorted)

    best_vs_ref = (0.0, None)
    if ref_shape in f_map:
        fref, nref = f_map[ref_shape], norms[ref_shape]
        for a in sh_list:
            if a == ref_shape:
                continue
            dref = math.sqrt(float(np.trapezoid(w * (f_map[a] - fref) ** 2, rm))) / max(nref, 1e-300)
            if dref > best_vs_ref[0]:
                best_vs_ref = (dref, a)

    return {
        "sym_max_norm_L2": best_dmax[0],
        "sym_max_norm_pair": best_dmax[1],
        "sym_rms_norm_L2": best_drms[0],
        "sym_rms_norm_pair": best_drms[1],
        "max_ordered_L2": best_dmin[0],
        "max_ordered_pair": best_dmin[1],
        "max_vs_gauss_L2": best_vs_ref[0],
        "max_vs_gauss_shape": best_vs_ref[1],
        "shape_L2_opt": best_sh_opt[0],
        "shape_L2_opt_pair": best_sh_opt[1],
        "shape_L2_unit": best_sh_unit[0],
        "shape_L2_unit_pair": best_sh_unit[1],
        "min_cos_sim": min_cos[0],
        "min_cos_pair": min_cos[1],
        "norms": norms,
    }


def find_node(r: np.ndarray, p: np.ndarray, r_min: float = 0.0) -> list[float]:
    """Find all zero-crossings of p(r) for r >= r_min by linear interpolation."""
    nodes = []
    for i in range(len(r) - 1):
        if r[i] < r_min:
            continue
        if p[i] == 0.0:
            nodes.append(float(r[i]))
        elif p[i] * p[i + 1] < 0.0:
            t = -p[i] / (p[i + 1] - p[i])
            nodes.append(float(r[i] + t * (r[i + 1] - r[i])))
    return nodes


def smeared_breit_nr(rs: np.ndarray, sigma: float, model: HadronModel, shape: str = "gauss"):
    """Exact broad-packet convolution (|psi_sigma|^2 * p_BF^{NR})(r) computed in q-space."""
    qs = build_q_grid(model, sigma, shape, nq_base=140)
    q2 = qs * qs
    # Fourier transform of |psi|^2: F_prob(q) = int d^3P phi(P+q/2) phi(P-q/2)
    if shape == "gauss":
        Fprob = np.exp(-0.5 * sigma * sigma * q2)
    else:
        Fprob = np.empty_like(qs)
        for iq, q in enumerate(qs):
            P_vec, wP_vec = _build_P_grid(q, sigma, shape, 48)
            mu, wmu = np.polynomial.legendre.leggauss(24)
            mu = 0.5 * (mu + 1.0)
            wmu = 0.5 * wmu
            Pc = P_vec[:, None]
            MU = mu[None, :]
            om2 = 1.0 - MU * MU
            pp = np.sqrt((Pc * MU + 0.5 * q) ** 2 + Pc * Pc * om2)
            pm = np.sqrt((Pc * MU - 0.5 * q) ** 2 + Pc * Pc * om2)
            W = (4.0 * math.pi * (P_vec * P_vec * wP_vec)[:, None]) * wmu[None, :]
            Fprob[iq] = np.sum(W * packet_phi(pp, sigma, shape) * packet_phi(pm, sigma, shape))
    Dval = model.eval_D(q2)
    Kp_bf = Fprob * (-q2 / (6.0 * model.m)) * Dval
    Ks_bf = Fprob * (q2 / (4.0 * model.m)) * Dval
    p = filon_j0_j2_from_spline(qs, Kp_bf, rs, ell=0)
    s = -filon_j0_j2_from_spline(qs, Ks_bf, rs, ell=2)
    return p, s


def breit_rel_ps(rs: np.ndarray, model: HadronModel):
    """Exact relativistic Breit-frame stress (P = 0, E = sqrt(m^2 + q^2/4)) for r > 0.
    For spin-1/2 (spin-averaged), E cancels so this equals breit_nr_ps identically!
    For spin-0 monopole (n=1), K_p ~ -D0*Lam^2/(3 q) is subtracted via c_p/sqrt(q^2+Lam^2),
    whose exact 3D FT is c_p * Lam * K_1(Lam*r) / (2 pi^2 r)."""
    if model.spin == "1/2":
        return breit_nr_ps(np.maximum(rs, 1e-30), model)
    L = model.Lam
    qmax = 600.0 * L
    qs = np.concatenate([np.linspace(0.0, 0.1 * L, 20, endpoint=False),
                         np.geomspace(0.1 * L, qmax, 260)])
    q2 = qs * qs
    E = np.sqrt(model.m * model.m + 0.25 * q2)
    pref = 1.0 / (2.0 * E)
    Dval = model.eval_D(q2)
    Kp = pref * (-q2 / 3.0) * Dval
    Ks = pref * (0.5 * q2) * Dval
    if model.kind == "multipole" and model.n == 1:
        c_p = -model.D0 * L * L / 3.0
        Kp_sub = Kp - c_p / np.sqrt(q2 + L * L)
        rs_s = np.maximum(rs, 1e-30)
        p = filon_j0_j2_from_spline(qs, Kp_sub, rs_s, ell=0) + c_p * (L / (2.0 * math.pi**2 * rs_s)) * special.kn(1, L * rs_s)
        # Subtract exact 1/q UV tail c_s * q^2 / (q^2 + L^2)^(3/2) whose 3D j_2 FT is -c_s * L^2 * K_2(L*r) / (2 pi^2)
        c_s = model.D0 * L * L / 2.0
        Ks_sub = Ks - c_s * q2 / ((q2 + L * L) ** 1.5)
        s = -filon_j0_j2_from_spline(qs, Ks_sub, rs_s, ell=2) - c_s * (L * L / (2.0 * math.pi**2)) * special.kn(2, L * rs_s)
        return p, s
    p = filon_j0_j2_from_spline(qs, Kp, rs, ell=0)
    s = -filon_j0_j2_from_spline(qs, Ks, rs, ell=2)
    return p, s


# =============================================================================
# 7. Exact conservation identity check: d_i T_D^{ij}(r,0) = -d_t T_D^{0j}(r,0)
# =============================================================================
def check_conservation(sigma: float, model: HadronModel, shape: str = "gauss", nP: int = 56, nu: int = 56):
    qs = build_q_grid(model, sigma, shape, nq_base=140)
    Kp, Ks, Kc = compute_K_at_q(qs, sigma, model, shape=shape, nP=nP, nu=nu)
    rs = np.array([0.2, 0.5, 1.0, 1.5, 2.5, 4.0]) / model.Lam
    # RHS = -d_t T_D^{0j}(r,0) projected onto r_hat^j:
    # From d_i [delta^{ij} p + (r_hat^i r_hat^j - d^{ij}/3) s] = r_hat^j [p' + 2/3 s' + 2/r s]
    # In q-space: (-i q_i) K^{ij}(q) = -i q_j (K_p + 2/3 K_s) = -i q_j [1/2 (q^0)^2 D(q^2)]!
    # FT of (-i q_j) f(q) e^{-iq.r}: d_j FT[f] = r_hat_j d/dr [1/(2pi^2) int q^2 f j_0(qr) dq]
    #                                         = -r_hat_j (1/(2pi^2)) int q^3 f j_1(qr) dq!
    # Direct verify: K_p + (2/3) K_s = (-1/2 mt + q^2/6 + q^2/3) = (q^2 - mt)/2 = (q^0)^2 / 2 = K_cons!
    max_q_rel = float(np.max(np.abs((Kp + (2.0 / 3.0) * Ks) - Kc)) / np.max(np.abs(Kc)))
    # Now check in r-space via finite-difference derivatives of p(r) and s(r) vs exact FT of Kc!
    dr = 1e-4 / model.Lam
    cs_c = interpolate.CubicSpline(qs, Kc, bc_type="natural")
    xgl, wgl = np.polynomial.legendre.leggauss(16)
    t_gl = 0.5 * (xgl + 1.0)
    w_gl = 0.5 * wgl
    rows = []
    for r in rs:
        r_pts = np.array([r - 2 * dr, r - dr, r, r + dr, r + 2 * dr])
        p_pts = filon_j0_j2_from_spline(qs, Kp, r_pts, ell=0)
        s_pts = -filon_j0_j2_from_spline(qs, Ks, r_pts, ell=2)
        dp = (-p_pts[4] + 8 * p_pts[3] - 8 * p_pts[1] + p_pts[0]) / (12.0 * dr)
        ds = (-s_pts[4] + 8 * s_pts[3] - 8 * s_pts[1] + s_pts[0]) / (12.0 * dr)
        lhs = dp + (2.0 / 3.0) * ds + (2.0 / r) * s_pts[2]
        # RHS = -(1/(2pi^2)) int q^3 Kc(q) j_1(qr) dq (using dense GL on spline)
        edges = qs
        dq = np.diff(edges)[:, None]
        qq = edges[:-1, None] + dq * t_gl[None, :]
        Kcv = cs_c(qq)
        rhs = -float(np.sum(dq * w_gl[None, :] * (qq**3) * Kcv * special.spherical_jn(1, qq * r))) / (2.0 * math.pi**2)
        rows.append({
            "r_Lam": float(r * model.Lam),
            "lhs_div_T": float(lhs),
            "rhs_minus_dt_T0j": float(rhs),
            "rel_err": float(abs(lhs - rhs) / max(abs(rhs), 1e-300)),
            "ratio_to_dp": float(abs(rhs) / max(abs(dp), 1e-300)),
        })
    return {"max_qspace_identity_rel": max_q_rel, "r_checks": rows}


# =============================================================================
# 8. Boosted packets (Lorentz-boosted Gaussian & displaced spherical Gaussian)
# =============================================================================
def compute_boosted_gauss(
    model: HadronModel,
    sigma0: float,
    gamma: float,
    boost_type: str = "lorentz",
    n_kperp: int = 32,
    n_kz: int = 44,
    n_phi: int = 16,
    nq_perp: int = 36,
    nq_z: int = 36,
):
    """Compute boosted Gaussian T_D^{ij}(x, 0) on x-axis, z-axis, and z-integrated 2D LF stress.
    boost_type:
      'lorentz': phi_v(p) = sqrt(gamma (1 - v p_z / E)) phi_0(p_perp, gamma(p_z - v E))
      'displaced': phi(p) = phi_0(|p - P0 z_hat|) with P0 = gamma m v.
    """
    m = model.m
    v = math.sqrt(max(0.0, 1.0 - 1.0 / (gamma * gamma)))
    P0 = gamma * m * v

    # Build P-space grid centered on P0 z_hat
    xk, wk = np.polynomial.legendre.leggauss(n_kperp)
    kp = 3.25 * (xk + 1.0) / sigma0
    wkp = 3.25 * wk / sigma0

    if boost_type == "displaced":
        xz, wz = np.polynomial.legendre.leggauss(n_kz)
        kz = 3.25 * xz / sigma0
        wkz = 3.25 * wz / sigma0
        Pz = P0 + kz
        norm_check = 1.0
        # Exact factorization phi(p_+) phi(p_-) = (2s^2/pi)^(3/2) exp(-2s^2((P-P0)^2) - 0.5s^2 q^2)
    else:
        # Lorentz-boosted: map from rest-frame k' -> P = (k'_perp, gamma(k'_z + v E'))
        # Jacobian cancels sqrt(gamma(1 - v p_z / E))^2 for q=0!
        # We integrate over rest-frame k'_perp, k'_z, phi', wait: evaluate phi_v(p_+) phi_v(p_-)
        # directly on (k'_perp, k'_z) where P_perp = k'_perp, P_z = gamma(k'_z + v E_{k'}).
        # Since dP_z = gamma(1 + v k'_z / E') dk'_z, this automatically clusters on the boosted support!
        xz, wz = np.polynomial.legendre.leggauss(n_kz)
        kzp = 3.6 * xz / sigma0
        wkzp = 3.6 * wz / sigma0
        kp_2d = kp[:, None]
        kzp_2d = kzp[None, :]
        Ek = np.sqrt(m * m + kp_2d * kp_2d + kzp_2d * kzp_2d)
        Pz_2d = gamma * (kzp_2d + v * Ek)
        jac_z = gamma * (1.0 + v * kzp_2d / Ek)
        # Check normalization on this grid!
        pref_0 = (2.0 * sigma0 * sigma0 / math.pi) ** 1.5
        E_P = np.sqrt(m * m + kp_2d * kp_2d + Pz_2d * Pz_2d)
        fac = gamma * (1.0 - v * Pz_2d / E_P)
        phi2 = pref_0 * fac * np.exp(-2.0 * sigma0 * sigma0 * (kp_2d * kp_2d + kzp_2d * kzp_2d))
        # 2 pi * kp * dkp * dPz = 2 pi * kp * jac_z * dkp * dkzp
        W_norm = 2.0 * math.pi * (kp * wkp)[:, None] * (wkzp[None, :] * jac_z)
        norm_check = float(np.sum(W_norm * phi2))

    # Azimuthal nodes on [0, pi] (even in phi_P!)
    xp, wp = np.polynomial.legendre.leggauss(n_phi)
    phi_p = 0.5 * math.pi * (xp + 1.0)
    wphi = math.pi * wp  # factor 2 for [-pi, pi]
    cphi = np.cos(phi_p)

    # Precompute flat arrays for P-space (use float64, keep modest size!)
    if boost_type == "displaced":
        KP, KZ = np.meshgrid(kp, Pz, indexing="ij")
        W_P = 2.0 * math.pi * (kp * wkp)[:, None] * wkz[None, :]
        pref_0 = (2.0 * sigma0 * sigma0 / math.pi) ** 1.5
        W_base = (W_P * pref_0 * np.exp(-2.0 * sigma0 * sigma0 * (KP**2 + (KZ - P0) ** 2)))
        # shape (n_kp, n_kz, n_phi)
        W3 = (W_base[:, :, None] * (wphi / (2.0 * math.pi))[None, None, :]).ravel()
        Px = (KP[:, :, None] * cphi[None, None, :]).ravel()
        Pperp2 = (KP[:, :, None] ** 2 * np.ones_like(cphi)[None, None, :]).ravel()
        Pz_f = (KZ[:, :, None] * np.ones_like(cphi)[None, None, :]).ravel()
        P2_f = Pperp2 + Pz_f * Pz_f
    else:
        KP, KZP = np.meshgrid(kp, kzp, indexing="ij")
        Ek = np.sqrt(m * m + KP * KP + KZP * KZP)
        KZ = gamma * (KZP + v * Ek)
        jac_z = gamma * (1.0 + v * KZP / Ek)
        W_P = (kp * wkp)[:, None] * (wkzp[None, :] * jac_z)
        W3 = (W_P[:, :, None] * wphi[None, None, :]).ravel()
        Px = (KP[:, :, None] * cphi[None, None, :]).ravel()
        Pperp2 = (KP[:, :, None] ** 2 * np.ones_like(cphi)[None, None, :]).ravel()
        Pz_f = (KZ[:, :, None] * np.ones_like(cphi)[None, None, :]).ravel()
        P2_f = Pperp2 + Pz_f * Pz_f

    pref_phi = (2.0 * sigma0 * sigma0 / math.pi) ** 0.75

    def eval_W0_Wt(qp: float, qz: float):
        # q = (qp, 0, qz)
        q2 = qp * qp + qz * qz
        P_dot_q = Px * qp + Pz_f * qz
        mt, Ep, Em = minus_t_vec(P_dot_q, P2_f, q2, m)
        Dval = model.eval_D(mt)
        if boost_type == "displaced":
            env = math.exp(-0.5 * sigma0 * sigma0 * q2)
            kern = W3 * env * Dval / np.sqrt(4.0 * Ep * Em)
        else:
            p_px = Px + 0.5 * qp
            p_pz = Pz_f + 0.5 * qz
            p_mx = Px - 0.5 * qp
            p_mz = Pz_f - 0.5 * qz
            pp_perp2 = p_px * p_px + (Pperp2 - Px * Px)
            pm_perp2 = p_mx * p_mx + (Pperp2 - Px * Px)
            bz_p = gamma * (p_pz - v * Ep)
            bz_m = gamma * (p_mz - v * Em)
            fac_p = np.maximum(0.0, gamma * (1.0 - v * p_pz / Ep))
            fac_m = np.maximum(0.0, gamma * (1.0 - v * p_mz / Em))
            phi_p_v = pref_phi * np.sqrt(fac_p) * np.exp(-sigma0 * sigma0 * (pp_perp2 + bz_p * bz_p))
            phi_m_v = pref_phi * np.sqrt(fac_m) * np.exp(-sigma0 * sigma0 * (pm_perp2 + bz_m * bz_m))
            kern = W3 * phi_p_v * phi_m_v * Dval / np.sqrt(4.0 * Ep * Em)
        return float(np.sum(kern)), float(np.sum(kern * (-mt)))

    # 1) Exact z-integrated 2D transverse stress (q_z = 0)
    qp_max_2d = max(35.0 * model.Lam, 9.0 / sigma0)
    qp_2d_pts = np.unique(np.concatenate([
        np.linspace(0.0, 0.05 * model.Lam, 10, endpoint=False),
        np.geomspace(0.05 * model.Lam, min(qp_max_2d, 8.0 * model.Lam), 36, endpoint=False),
        np.geomspace(min(qp_max_2d, 8.0 * model.Lam), qp_max_2d, 44),
    ]))
    W0_2d = np.empty_like(qp_2d_pts)
    Wt_2d = np.empty_like(qp_2d_pts)
    for i, qp in enumerate(qp_2d_pts):
        W0_2d[i], Wt_2d[i] = eval_W0_Wt(float(qp), 0.0)

    # 2D Hankel transforms on r_perp grid
    b_grid = np.array([0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0]) / model.Lam
    # Dense GL on cubic spline of W0_2d, Wt_2d
    cs_w0 = interpolate.CubicSpline(qp_2d_pts, W0_2d, bc_type="natural")
    cs_wt = interpolate.CubicSpline(qp_2d_pts, Wt_2d, bc_type="natural")
    edges_2d = np.unique(np.concatenate([qp_2d_pts, np.linspace(0.0, qp_max_2d, 80)]))
    xgl, wgl = np.polynomial.legendre.leggauss(12)
    qpg, wqpg = _panel_gl(edges_2d, 12)
    w0g = cs_w0(qpg)
    wtg = cs_wt(qpg)
    p2d = np.empty_like(b_grid)
    s2d = np.empty_like(b_grid)
    p2d_lf_smear = np.empty_like(b_grid)
    s2d_lf_smear = np.empty_like(b_grid)
    D_qpg = model.eval_D(qpg * qpg)
    env_lf = np.exp(-0.5 * sigma0 * sigma0 * qpg * qpg)
    for ib, b in enumerate(b_grid):
        j0 = special.j0(qpg * b)
        j2 = special.jv(2, qpg * b)
        meas = qpg * wqpg / (2.0 * math.pi)
        p2d[ib] = np.sum(meas * j0 * (0.25 * qpg * qpg * w0g + 0.5 * wtg))
        s2d[ib] = -np.sum(meas * j2 * (0.5 * qpg * qpg * w0g))
        # Exact smeared 2D LF stress / gamma (note: 1/(2 gamma m) * [q^2/4 - q^2/2] = -q^2/(8 gamma m))
        p2d_lf_smear[ib] = np.sum(meas * j0 * env_lf * (-qpg * qpg / (8.0 * gamma * m)) * D_qpg)
        s2d_lf_smear[ib] = -np.sum(meas * j2 * env_lf * (qpg * qpg / (4.0 * gamma * m)) * D_qpg)

    # 2) 3D on-axis profiles (x-axis and z-axis)
    if boost_type == "lorentz":
        qp_hi = max(14.0 * model.Lam, 6.0 / sigma0)
        qz_hi = max(14.0 * gamma * model.Lam, 6.0 * gamma / sigma0)
    else:
        qp_hi = max(14.0 * model.Lam, 6.0 / sigma0)
        qz_hi = max(14.0 * model.Lam, 6.0 / sigma0)
    # Use smooth log-mapped Gauss-Legendre grid in (qp, qz)
    xp1, wp1 = np.polynomial.legendre.leggauss(nq_perp)
    qp_edges = np.concatenate([[0.0], np.geomspace(0.05 * model.Lam, qp_hi, nq_perp)])
    qp_g, wqp_g = np.empty(nq_perp), np.empty(nq_perp)
    # Simpler: 2-panel GL (linear [0, 3 Lam], log [3 Lam, hi])
    def two_panel_q(hi, n):
        n1 = n // 2
        n2 = n - n1
        x1, w1 = np.polynomial.legendre.leggauss(n1)
        x2, w2 = np.polynomial.legendre.leggauss(n2)
        mid = min(hi * 0.5, max(3.0 * model.Lam, 1.5 / sigma0))
        if hi <= mid * 1.1:
            x, w = np.polynomial.legendre.leggauss(n)
            return 0.5 * (x + 1.0) * hi, 0.5 * w * hi
        q1 = 0.5 * (x1 + 1.0) * mid
        wq1 = 0.5 * w1 * mid
        la, lb = math.log(mid), math.log(hi)
        u2 = 0.5 * (x2 + 1.0) * (lb - la) + la
        q2 = np.exp(u2)
        wq2 = 0.5 * w2 * (lb - la) * q2
        return np.concatenate([q1, q2]), np.concatenate([wq1, wq2])

    qp_g, wqp_g = two_panel_q(qp_hi, nq_perp)
    qz_g, wqz_g = two_panel_q(qz_hi, nq_z)
    W0_3d = np.empty((len(qp_g), len(qz_g)))
    Wt_3d = np.empty((len(qp_g), len(qz_g)))
    for i, qp in enumerate(qp_g):
        for j, qz in enumerate(qz_g):
            W0_3d[i, j], Wt_3d[i, j] = eval_W0_Wt(float(qp), float(qz))

    # Build 2D tensor integrand weights
    QP, QZ = np.meshgrid(qp_g, qz_g, indexing="ij")
    M2 = (qp_g * wqp_g)[:, None] * wqz_g[None, :] / (2.0 * math.pi**2)
    Tzz_q = 0.5 * (QZ * QZ * W0_3d + Wt_3d)
    Txx_avg_q = 0.5 * (0.5 * QP * QP * W0_3d + Wt_3d)
    p_q = (1.0 / 6.0) * (QP * QP + QZ * QZ) * W0_3d + 0.5 * Wt_3d
    Txx_diff_q = 0.25 * QP * QP * W0_3d  # multiplies -J_2 on x-axis

    r_ax = np.array([0.0, 0.1, 0.2, 0.4, 0.6, 0.8, 1.0, 1.5, 2.0, 3.0, 4.0]) / model.Lam
    z_ax = r_ax / (gamma if boost_type == "lorentz" else 1.0)
    z_profiles = {"z": z_ax.tolist(), "p_z": [], "Tzz_z": [], "Txx_z": []}
    for z in z_ax:
        cz = np.cos(QZ * z)
        z_profiles["p_z"].append(float(np.sum(M2 * cz * p_q)))
        z_profiles["Tzz_z"].append(float(np.sum(M2 * cz * Tzz_q)))
        z_profiles["Txx_z"].append(float(np.sum(M2 * cz * Txx_avg_q)))

    x_profiles = {"x": r_ax.tolist(), "p_x": [], "Tzz_x": [], "Txx_x": [], "Tyy_x": []}
    for x in r_ax:
        j0 = special.j0(QP * x)
        j2 = special.jv(2, QP * x)
        x_profiles["p_x"].append(float(np.sum(M2 * j0 * p_q)))
        x_profiles["Tzz_x"].append(float(np.sum(M2 * j0 * Tzz_q)))
        x_profiles["Txx_x"].append(float(np.sum(M2 * (j0 * Txx_avg_q - j2 * Txx_diff_q))))
        x_profiles["Tyy_x"].append(float(np.sum(M2 * (j0 * Txx_avg_q + j2 * Txx_diff_q))))

    # Also compute exact 2D r_perp^2 moment & 3D r^2 moment via tiny q!
    w0_t, _ = eval_W0_Wt(1e-4 * model.Lam, 0.0)
    _, wt_xp = eval_W0_Wt(1e-4 * model.Lam, 0.0)
    _, wt_zp = eval_W0_Wt(0.0, 1e-4 * model.Lam)
    q_t = 1e-4 * model.Lam
    # int d^2 b b^2 p_2d = -nabla_{qp}^2 (0.25 qp^2 w0 + 0.5 wt)|_0 = -(w0 + 2 * wt_xp / q_t^2)
    r2_perp_num = -(w0_t + 2.0 * wt_xp / (q_t * q_t))
    # int d^3 r (x^2+y^2) p = -nabla_{qp}^2 (1/6 qp^2 w0 + 1/2 wt)|_0 = -(2/3 w0 + 2 wt_xp/q_t^2)
    # int d^3 r z^2 p = -d^2_{qz} (1/6 qz^2 w0 + 1/2 wt)|_0 = -(1/3 w0 + wt_zp/q_t^2)
    p_x2y2 = -(2.0 / 3.0 * w0_t + 2.0 * wt_xp / (q_t * q_t))
    p_z2 = -(1.0 / 3.0 * w0_t + wt_zp / (q_t * q_t))
    # Aspect ratio of |p| along z vs x using Lorentz-scaled coordinates (also store raw ratio of p_z2/(p_x2y2/2))
    # Exact LF prediction for int d^2 b b^2 p_LF/gamma = D0 / (2 gamma m)
    r2_perp_lf = model.D0 / (2.0 * gamma * m)

    # Exact <gamma m / E_P> normalization factor for Lorentz-boosted packets
    if boost_type == "lorentz":
        xk2, wk2 = np.polynomial.legendre.leggauss(56)
        kp2 = 3.5 * (xk2 + 1.0) / sigma0
        wkp2 = 3.5 * wk2 / sigma0
        xz2, wz2 = np.polynomial.legendre.leggauss(56)
        kz2 = 3.5 * xz2 / sigma0
        wkz2 = 3.5 * wz2 / sigma0
        KP2, KZ2 = np.meshgrid(kp2, kz2, indexing="ij")
        Ek2 = np.sqrt(m * m + KP2 * KP2 + KZ2 * KZ2)
        EP2 = gamma * (Ek2 + v * KZ2)
        Wn2 = 2.0 * math.pi * (kp2 * wkp2)[:, None] * wkz2[None, :] * ((2.0 * sigma0 * sigma0 / math.pi) ** 1.5) * np.exp(-2.0 * sigma0 * sigma0 * (KP2**2 + KZ2**2))
        gam_m_over_EP = float(np.sum(Wn2 * (gamma * m / EP2)))
    else:
        gam_m_over_EP = 1.0

    # Distance metrics vs smeared LF stress (raw and <gamma m / E_P>-rescaled) on b in [0.2 R_D, 2.0 R_D]
    b_lo, b_hi = 0.2 * model.R_D, 2.0 * model.R_D
    mask = (b_grid >= b_lo) & (b_grid <= b_hi)
    bm = b_grid[mask]
    wm = bm  # 2D measure b db
    def m2d(f, g):
        fm, gm = f[mask], g[mask]
        ng = math.sqrt(float(np.trapezoid(wm * gm * gm, bm)))
        nf = math.sqrt(float(np.trapezoid(wm * fm * fm, bm)))
        ip = float(np.trapezoid(wm * fm * gm, bm))
        rl2 = math.sqrt(float(np.trapezoid(wm * (fm - gm) ** 2, bm))) / max(ng, 1e-300)
        ao = ip / max(nf * nf, 1e-300)
        sl2 = math.sqrt(max(0.0, float(np.trapezoid(wm * (ao * fm - gm) ** 2, bm)))) / max(ng, 1e-300)
        return {"rel_L2": rl2, "shape_L2_opt": sl2, "norm_ratio": nf / max(ng, 1e-300), "alpha_opt": ao}

    return {
        "model": model.name,
        "sigma0": sigma0,
        "gamma": gamma,
        "v": v,
        "P0": P0,
        "boost_type": boost_type,
        "norm_check": norm_check,
        "gam_m_over_EP": gam_m_over_EP,
        "b_grid": b_grid.tolist(),
        "p2d": p2d.tolist(),
        "s2d": s2d.tolist(),
        "p2d_lf_smear": p2d_lf_smear.tolist(),
        "s2d_lf_smear": s2d_lf_smear.tolist(),
        "lf_p_metrics": m2d(p2d, p2d_lf_smear),
        "lf_s_metrics": m2d(s2d, s2d_lf_smear),
        "lf_p_rescaled_metrics": m2d(p2d, gam_m_over_EP * p2d_lf_smear),
        "lf_s_rescaled_metrics": m2d(s2d, gam_m_over_EP * s2d_lf_smear),
        "r2_perp_num": float(r2_perp_num),
        "r2_perp_lf": float(r2_perp_lf),
        "r2_perp_ratio_to_lf": float(r2_perp_num / r2_perp_lf),
        "r2_perp_ratio_to_lf_rescaled": float(r2_perp_num / (gam_m_over_EP * r2_perp_lf)),
        "p_x2y2_moment": float(p_x2y2),
        "p_z2_moment": float(p_z2),
        "p_z2_over_x2": float(p_z2 / (0.5 * p_x2y2)) if abs(p_x2y2) > 1e-300 else math.nan,
        "p_r2_sum": float(p_x2y2 + p_z2),
        "z_profiles": z_profiles,
        "x_profiles": x_profiles,
    }


# =============================================================================
# 9. Main driver
# =============================================================================
def minimize_breit_distances_continuous(
    mod: HadronModel,
    rs: np.ndarray,
    p_bf_nr: np.ndarray,
    s_bf_nr: np.ndarray,
    p_bf_rel: np.ndarray,
    s_bf_rel: np.ndarray,
    r_lo: float,
    r_hi: float,
    seed_rows: list[dict],
) -> dict:
    """Continuously minimize all 8 Gaussian Breit-frame distance metrics over sigma in (0, R_D)
    (unnormalized L2 and shape-normalized L2 against static and relativistic Breit p and s),
    plus exact sigma = R_D smeared-Breit values and 5% smeared-Breit threshold for light hadrons.
    Uses exact compute_profiles_sph / profile_metrics on the production radial grid and window."""
    cache: dict[float, dict] = {}

    def _pack(mp_nr, mp_rel, ms_nr, ms_rel):
        cos_nr = mp_nr["cos_sim"]
        sh_nr_nn = mp_nr["shape_L2_opt"] if cos_nr > 0.0 else 1.0
        return {
            "p_vs_BF_NR_L2": float(mp_nr["rel_L2"]),
            "p_vs_BF_NR_shape": float(mp_nr["shape_L2_opt"]),
            "p_vs_BF_NR_shape_nonneg": float(sh_nr_nn),
            "p_vs_BF_NR_cos": float(cos_nr),
            "p_vs_BF_rel_L2": float(mp_rel["rel_L2"]),
            "p_vs_BF_rel_shape": float(mp_rel["shape_L2_opt"]),
            "s_vs_BF_NR_L2": float(ms_nr["rel_L2"]),
            "s_vs_BF_NR_shape": float(ms_nr["shape_L2_opt"]),
            "s_vs_BF_rel_L2": float(ms_rel["rel_L2"]),
            "s_vs_BF_rel_shape": float(ms_rel["shape_L2_opt"]),
        }

    # Seed cache from already-computed width_scan rows with sigma <= R_D
    for row in seed_rows:
        sRD = float(row["sigma_over_R_D"])
        if 0.0 < sRD <= 1.0 + 1e-12:
            key = round(math.log(min(sRD, 1.0)), 10)
            cache[key] = _pack(
                row["p_vs_BF_NR"], row["p_vs_BF_rel"], row["s_vs_BF_NR"], row["s_vs_BF_rel"]
            )

    def eval_at_log_sRD(log_sRD: float) -> dict:
        key = round(float(log_sRD), 10)
        if key not in cache:
            sig = math.exp(log_sRD) * mod.R_D
            _, _, _, _, p, s = compute_profiles_sph(rs, sig, mod, shape="gauss", nP=48, nu=48, nq_base=120)
            mp_nr = profile_metrics(rs, p, p_bf_nr, r_lo, r_hi)
            ms_nr = profile_metrics(rs, s, s_bf_nr, r_lo, r_hi)
            if mod.spin == "1/2":
                mp_rel, ms_rel = mp_nr, ms_nr
            else:
                mp_rel = profile_metrics(rs, p, p_bf_rel, r_lo, r_hi)
                ms_rel = profile_metrics(rs, s, s_bf_rel, r_lo, r_hi)
            cache[key] = _pack(mp_nr, mp_rel, ms_nr, ms_rel)
        return cache[key]

    # Ensure dense log coverage on [1e-3, 1.0] R_D plus endpoints 1e-4 and 1.0
    seeded_logs = sorted(cache.keys())
    target_logs = [math.log(1e-4)] + [math.log(x) for x in np.geomspace(1e-3, 1.0, 26)]
    for lx in target_logs:
        if not any(abs(lx - sl) < 0.08 for sl in seeded_logs):
            eval_at_log_sRD(lx)
            seeded_logs.append(lx)
    grid_logs = sorted(cache.keys())

    metric_keys = [
        "p_vs_BF_NR_L2",
        "p_vs_BF_NR_shape",
        "s_vs_BF_NR_L2",
        "s_vs_BF_NR_shape",
    ]
    if mod.spin != "1/2":
        metric_keys += [
            "p_vs_BF_rel_L2",
            "p_vs_BF_rel_shape",
            "s_vs_BF_rel_L2",
            "s_vs_BF_rel_shape",
        ]
    if mod.n == 1:
        # Maximize cos_sim (equivalently minimize -cos_sim), since shape_L2_nonneg = sqrt(1 - max(0, cos)^2)
        # is smooth in cos_sim whereas clipped shape_L2_nonneg has flat 1.0 plateaus.
        metric_keys.append("p_vs_BF_NR_neg_cos")

    out_min: dict[str, dict] = {}
    for mk in metric_keys:
        if mk == "p_vs_BF_NR_neg_cos":
            get_val = lambda d: -d["p_vs_BF_NR_cos"]
        else:
            get_val = lambda d, k=mk: d[k]
        vals = [get_val(cache[lx]) for lx in grid_logs]
        cands = []
        for idx in range(len(vals)):
            left_ok = (idx == 0) or (vals[idx] <= vals[idx - 1])
            right_ok = (idx == len(vals) - 1) or (vals[idx] <= vals[idx + 1])
            strict = (idx > 0 and vals[idx] < vals[idx - 1]) or (idx < len(vals) - 1 and vals[idx] < vals[idx + 1])
            if left_ok and right_ok and (strict or len(vals) == 1):
                cands.append(idx)
        if not cands:
            cands = [int(np.argmin(vals))]
        best_val = float("inf")
        best_lx = grid_logs[0]
        for idx in cands:
            if vals[idx] < best_val:
                best_val = float(vals[idx])
                best_lx = grid_logs[idx]
            lo = grid_logs[max(0, idx - 1)]
            hi = grid_logs[min(len(grid_logs) - 1, idx + 1)]
            if hi - lo > 1e-6:
                res = optimize.minimize_scalar(
                    lambda x: get_val(eval_at_log_sRD(x)),
                    bounds=(lo, hi),
                    method="bounded",
                    options={"xatol": 2e-4, "maxiter": 30},
                )
                if float(res.fun) < best_val:
                    best_val = float(res.fun)
                    best_lx = float(res.x)
        best_sRD = math.exp(best_lx)
        best_slC = best_sRD * mod.R_D / mod.lambda_C_bar
        if mk == "p_vs_BF_NR_neg_cos":
            cos_max = -float(best_val)
            sh_nn = math.sqrt(max(0.0, 1.0 - max(0.0, cos_max) ** 2))
            out_min["p_vs_BF_NR_shape_nonneg"] = {
                "min_value": float(sh_nn),
                "cos_sim": float(cos_max),
                "sigma_over_R_D": float(best_sRD),
                "sigma_over_lC_bar": float(best_slC),
                "sigma_GeVinv": float(best_sRD * mod.R_D),
            }
        else:
            entry = {
                "min_value": float(best_val),
                "sigma_over_R_D": float(best_sRD),
                "sigma_over_lC_bar": float(best_slC),
                "sigma_GeVinv": float(best_sRD * mod.R_D),
            }
            if mk == "p_vs_BF_NR_shape":
                entry["cos_sim"] = float(eval_at_log_sRD(best_lx)["p_vs_BF_NR_cos"])
            out_min[mk] = entry

    if mod.spin == "1/2":
        for src, dst in [
            ("p_vs_BF_NR_L2", "p_vs_BF_rel_L2"),
            ("p_vs_BF_NR_shape", "p_vs_BF_rel_shape"),
            ("s_vs_BF_NR_L2", "s_vs_BF_rel_L2"),
            ("s_vs_BF_NR_shape", "s_vs_BF_rel_shape"),
        ]:
            out_min[dst] = dict(out_min[src])

    # Smeared Breit exact boundary at sigma = R_D (monotonically decreasing on (0, R_D])
    sig_RD = mod.R_D
    _, _, _, _, p_rd, s_rd = compute_profiles_sph(rs, sig_RD, mod, shape="gauss", nP=48, nu=48, nq_base=120)
    p_sm_rd, s_sm_rd = smeared_breit_nr(rs, sig_RD, mod, shape="gauss")
    sm_p_rd = profile_metrics(rs, p_rd, p_sm_rd, r_lo, r_hi)
    sm_s_rd = profile_metrics(rs, s_rd, s_sm_rd, r_lo, r_hi)
    sm_info = {
        "p_vs_smeared_BF_NR_L2_at_RD": float(sm_p_rd["rel_L2"]),
        "s_vs_smeared_BF_NR_L2_at_RD": float(sm_s_rd["rel_L2"]),
    }
    if not mod.name.startswith("heavy_") and mod.n >= 2:
        def sm_p_l2(slC: float) -> float:
            sig = slC * mod.lambda_C_bar
            _, _, _, _, pp, _ = compute_profiles_sph(rs, sig, mod, shape="gauss", nP=48, nu=48, nq_base=120)
            psm, _ = smeared_breit_nr(rs, sig, mod, shape="gauss")
            return profile_metrics(rs, pp, psm, r_lo, r_hi)["rel_L2"]

        slC_5pct = float(optimize.brentq(lambda x: sm_p_l2(x) - 0.05, 1.0, 20.0, xtol=1e-3))
        sm_info["sigma_5pct_crossing_over_lC_bar"] = slC_5pct
        sm_info["sigma_5pct_crossing_over_R_D"] = float(slC_5pct * mod.lambda_C_bar / mod.R_D)
    out_min["smeared_BF_NR"] = sm_info
    out_min["n_unique_evals"] = len(cache)
    return out_min


def main():
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    results: dict = {
        "hbarc_GeV_fm": HBARC_GEV_FM,
        "models": {},
    }
    for name, mod in MODELS.items():
        results["models"][name] = {
            "m_GeV": mod.m,
            "kind": mod.kind,
            "Lam_GeV": mod.Lam,
            "n": mod.n,
            "m2_GeV": mod.m2,
            "spin": mod.spin,
            "D0": mod.D0,
            "lambda_C_bar_fm": mod.lambda_C_bar * HBARC_GEV_FM,
            "R_D_fm": mod.R_D * HBARC_GEV_FM,
            "R_mech_fm": mod.R_mech * HBARC_GEV_FM if math.isfinite(mod.R_mech) else None,
            "m_R_D": mod.m * mod.R_D,
            "m_R_mech": mod.m * mod.R_mech if math.isfinite(mod.R_mech) else None,
            "m_over_Lam": mod.m / mod.Lam,
        }
    print(f"[1/7] Initialized {len(MODELS)} hadron models.", flush=True)

    # -------------------------------------------------------------------------
    # A. Exact conservation & sum-rule checks
    # -------------------------------------------------------------------------
    cons_checks = {}
    for mname, sig_fac in [
        ("proton_tripole_s0", 0.3),
        ("proton_tripole_s0", 1.0),
        ("proton_tripole_s12", 0.3),
        ("pion_dipole_s0", 0.3),
        ("pion_monopole_s0", 0.3),
    ]:
        mod = MODELS[mname]
        sig = sig_fac / mod.Lam
        key = f"{mname}_sigLam_{sig_fac}"
        cons_checks[key] = check_conservation(sig, mod, shape="gauss", nP=56, nu=56)
    results["conservation_checks"] = cons_checks
    max_q_err = max(v["max_qspace_identity_rel"] for v in cons_checks.values())
    max_r_err = max(max(rc["rel_err"] for rc in v["r_checks"]) for v in cons_checks.values())
    print(f"[2/7] Conservation verified: max q-space rel={max_q_err:.2e}, max r-space rel={max_r_err:.2e}", flush=True)

    # -------------------------------------------------------------------------
    # B. Width scan across models (Gaussian, P0 = 0)
    # -------------------------------------------------------------------------
    sig_over_lC_list = [0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0, 10.0, 20.0, 50.0]
    width_models = [
        "proton_tripole_s0",
        "proton_tripole_s12",
        "proton_dipole_s0",
        "pion_dipole_s0",
        "pion_dp_s0",
        "pion_monopole_s0",
        "pion_tripole_s0",
        "heavy_m10_tripole",
        "heavy_m30_tripole",
    ]
    width_scan = {}
    for mname in width_models:
        mod = MODELS[mname]
        # Radial grid in units of 1/Lam: dense near 0 and smooth out to 7/Lam (covers ~2 R_D)
        r_Lam = np.unique(np.concatenate([
            np.array([0.0]),
            np.geomspace(0.002, 0.3, 30),
            np.linspace(0.3, 3.5, 65),
            np.linspace(3.5, 8.0, 37),
        ]))
        rs = r_Lam / mod.Lam
        # Exact reference profiles
        p_bf_nr, s_bf_nr = breit_nr_ps(np.maximum(rs, 1e-12), mod)
        p_bf_rel, s_bf_rel = breit_rel_ps(rs, mod)
        # Window for hadronic profile comparisons: [0.2 R_D, 2.0 R_D] (capped at max r)
        r_lo = 0.2 * mod.R_D
        r_hi = min(2.0 * mod.R_D, rs[-1])
        # Choose sigma values spanning BOTH sigma/lC_bar AND sigma/R_D
        if mname.startswith("heavy_"):
            # Include both sigma ~ lC_bar and sigma ~ R_D!
            sig_vals = sorted(set(
                [s * mod.lambda_C_bar for s in (0.05, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0)]
                + [s * mod.R_D for s in (0.1, 0.25, 0.5, 1.0, 2.0, 5.0)]
            ))
        else:
            sig_vals = [s * mod.lambda_C_bar for s in sig_over_lC_list]
        rows = []
        profiles_keep = {}
        r0_unit_p, r0_unit_s = r0_zamf_reg_ps(np.maximum(rs, 1e-12), mod, 1.0)
        for sig in sig_vals:
            qs, Kp, Ks, Kc, p, s = compute_profiles_sph(rs, sig, mod, shape="gauss", nP=48, nu=48, nq_base=120)
            p_sm, s_sm = smeared_breit_nr(rs, sig, mod, shape="gauss")
            invP = packet_inv_P(sig, "gauss")
            p_r0 = invP * r0_unit_p
            s_r0 = invP * r0_unit_s

            # Exact r^2 moment check via tiny q = 1e-4 * Lam
            q_t = 1e-4 * mod.Lam
            Kp_t, _, _ = compute_K_at_q(np.array([q_t]), sig, mod, shape="gauss", nP=64, nu=32)
            r2_num = float(-6.0 * Kp_t[0] / (q_t * q_t))
            r2_ana = mod.D0 * packet_avg_sumrule(sig, "gauss", mod.m)
            r2_bf = mod.D0 / mod.m

            nodes = find_node(rs, p, r_min=0.0)
            # Peak shear magnitude and radius
            ismax = int(np.argmax(np.abs(s)))
            # Core peak pressure at r=0 and outer peak pressure for r >= 0.2 R_D
            mask_had = rs >= r_lo
            p_had_max = float(np.max(np.abs(p[mask_had])))
            s_had_max = float(np.max(np.abs(s[mask_had])))

            mp_bf_nr = profile_metrics(rs, p, p_bf_nr, r_lo, r_hi)
            ms_bf_nr = profile_metrics(rs, s, s_bf_nr, r_lo, r_hi)
            mp_bf_rel = profile_metrics(rs, p, p_bf_rel, r_lo, r_hi)
            ms_bf_rel = profile_metrics(rs, s, s_bf_rel, r_lo, r_hi)
            mp_sm = profile_metrics(rs, p, p_sm, r_lo, r_hi)
            ms_sm = profile_metrics(rs, s, s_sm, r_lo, r_hi)
            mp_r0 = profile_metrics(rs, p, p_r0, r_lo, r_hi) if mod.n >= 2 else None
            ms_r0 = profile_metrics(rs, s, s_r0, r_lo, r_hi) if mod.n >= 2 else None

            row = {
                "sigma_GeVinv": float(sig),
                "sigma_fm": float(sig * HBARC_GEV_FM),
                "sigma_over_lC_bar": float(sig / mod.lambda_C_bar),
                "sigma_over_R_D": float(sig / mod.R_D),
                "sigma_over_R_mech": float(sig / mod.R_mech) if math.isfinite(mod.R_mech) else None,
                "sigma_Lam": float(sig * mod.Lam),
                "R_D_moment_ratio": float(r2_num / r2_bf),
                "R_D_moment_ana": float(r2_ana / r2_bf),
                "R_D_moment_rel_err": float(abs(r2_num - r2_ana) / abs(r2_ana)),
                "p0": float(p[0]),
                "sig2_p0": float(sig * sig * p[0]),
                "p_had_max": p_had_max,
                "s_max": float(s[ismax]),
                "r_smax_over_RD": float(rs[ismax] / mod.R_D),
                "s_had_max": s_had_max,
                "p_nodes_over_RD": [float(nd / mod.R_D) for nd in nodes],
                "p_vs_BF_NR": mp_bf_nr,
                "s_vs_BF_NR": ms_bf_nr,
                "p_vs_BF_rel": mp_bf_rel,
                "s_vs_BF_rel": ms_bf_rel,
                "p_vs_smeared_BF_NR": mp_sm,
                "s_vs_smeared_BF_NR": ms_sm,
                "p_vs_R0": mp_r0,
                "s_vs_R0": ms_r0,
                "p_0p5Lam_over_sig": float(np.interp(0.5 / mod.Lam, rs, p) / sig),
            }
            rows.append(row)
            # Save representative full curves for proton_tripole_s0, pion_dipole_s0, pion_monopole_s0
            if mname in ("proton_tripole_s0", "pion_dipole_s0", "pion_monopole_s0"):
                ratio_rD = sig / mod.R_D
                if any(abs(math.log10(max(sig / mod.lambda_C_bar, 1e-9) / t)) < 0.08 for t in (0.01, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0, 20.0)):
                    profiles_keep[f"sig_lC_{sig/mod.lambda_C_bar:.3g}"] = {
                        "p": [float(x) for x in p],
                        "s": [float(x) for x in s],
                        "p_sm_NR": [float(x) for x in p_sm],
                    }

        cont_min = minimize_breit_distances_continuous(
            mod, rs, p_bf_nr, s_bf_nr, p_bf_rel, s_bf_rel, r_lo, r_hi, rows
        )
        width_scan[mname] = {
            "r_GeVinv": [float(x) for x in rs],
            "r_over_RD": [float(x / mod.R_D) for x in rs],
            "window_r_over_RD": [float(r_lo / mod.R_D), float(r_hi / mod.R_D)],
            "p_BF_NR": [float(x) for x in p_bf_nr],
            "s_BF_NR": [float(x) for x in s_bf_nr],
            "p_BF_rel": [float(x) for x in p_bf_rel],
            "s_BF_rel": [float(x) for x in s_bf_rel],
            "p_R0_unit_invP": [float(x) for x in r0_unit_p],
            "s_R0_unit_invP": [float(x) for x in r0_unit_s],
            "rows": rows,
            "continuous_breit_minima": cont_min,
            "sample_profiles": profiles_keep,
        }
        print(
            f"  width scan + continuous min done: {mname} ({len(rows)} grid, {cont_min['n_unique_evals']} opt evals; "
            f"p_NR={cont_min['p_vs_BF_NR_L2']['min_value']:.4f}, p_rel={cont_min['p_vs_BF_rel_L2']['min_value']:.4f}, "
            f"s_NR={cont_min['s_vs_BF_NR_L2']['min_value']:.4f}, s_rel={cont_min['s_vs_BF_rel_L2']['min_value']:.4f})",
            flush=True,
        )
    results["width_scan"] = width_scan
    results["continuous_breit_minima"] = {
        mname: width_scan[mname]["continuous_breit_minima"] for mname in width_models
    }
    print(f"[3/7] All width scans + continuous Breit minimizations complete ({time.time()-t0:.1f}s).", flush=True)

    # -------------------------------------------------------------------------
    # B2. Bounded two-sided width-interval spreads & sigma -> 0 unboundedness check
    # -------------------------------------------------------------------------
    width_interval_models = [
        "proton_tripole_s0",
        "proton_tripole_s12",
        "proton_dipole_s0",
        "pion_dipole_s0",
        "pion_dp_s0",
        "pion_tripole_s0",
    ]
    width_interval_summary = {
        "hadron_interval_over_RD": [0.1, 0.5],
        "hadron_interval_justification": (
            "Upper end sigma = 0.5 R_D is half the hadron slope radius (sub-hadronic localization before "
            "smearing washes out the profile); lower end sigma = 0.1 R_D is half the inner comparison "
            "window cutoff r_min = 0.2 R_D, remaining non-empty for both proton and pion (whereas "
            "[lambda_C_bar, 0.5 R_D] is empty for the pion since lambda_C_bar > R_D) and staying above "
            "the p(0) < 0 negative-core threshold for all five proton and pion dipole/double-pole models "
            "(pion_tripole_s0 crosses p(0) = 0 just inside near 0.12 R_D). Without a lower cutoff "
            "(sigma in (0, 0.5 R_D]), hadronic peak pressure, peak shear, and r^2-moment ratios are "
            "strictly unbounded (~ 1/sigma_min -> inf)."
        ),
        "models": {},
    }
    s_over_RD_dense = [0.10, 0.12, 0.13, 0.14, 0.15, 0.16, 0.17, 0.175, 0.20, 0.25, 0.30, 0.35, 0.40, 0.50]
    for mname in width_interval_models:
        mod = MODELS[mname]
        r_Lam = np.unique(np.concatenate([
            np.array([0.0]),
            np.geomspace(0.002, 0.3, 30),
            np.linspace(0.3, 3.5, 65),
            np.linspace(3.5, 8.0, 37),
        ]))
        rs = r_Lam / mod.Lam
        r_lo = 0.2 * mod.R_D
        mask_had = rs >= r_lo

        # 1) Exact R -> 0 linear-vanishing asymptotics + direct check at sigma = 0.001 lambda_C_bar
        p_r0_u, s_r0_u = r0_zamf_reg_ps(rs[mask_had], mod, 1.0)
        slope_p_per_slC = float(np.max(np.abs(p_r0_u))) * (2.0 * math.sqrt(2.0 / math.pi)) * mod.lambda_C_bar
        slope_s_per_slC = float(np.max(np.abs(s_r0_u))) * (2.0 * math.sqrt(2.0 / math.pi)) * mod.lambda_C_bar
        r0_nodes = find_node(rs[mask_had], p_r0_u)
        sig_001 = 0.001 * mod.lambda_C_bar
        _, _, _, _, p_001, s_001 = compute_profiles_sph(rs, sig_001, mod, shape="gauss", nP=48, nu=48, nq_base=120)
        p_had_001 = float(np.max(np.abs(p_001[mask_had])))
        s_had_001 = float(np.max(np.abs(s_001[mask_had])))
        rd_001 = float(mod.m * packet_avg_sumrule(sig_001, "gauss", mod.m))
        nodes_001 = [float(nd / mod.R_D) for nd in find_node(rs, p_001, r_min=0.0)]

        # 2) Bounded hadron-scale interval sigma in [0.1 R_D, 0.5 R_D]
        int_rows = []
        for sRD in s_over_RD_dense:
            sig = sRD * mod.R_D
            _, _, _, _, p, s = compute_profiles_sph(rs, sig, mod, shape="gauss", nP=48, nu=48, nq_base=120)
            rd_mom = float(mod.m * packet_avg_sumrule(sig, "gauss", mod.m))
            nodes = [float(nd / mod.R_D) for nd in find_node(rs, p, r_min=0.0)]
            int_rows.append({
                "sigma_over_R_D": float(sRD),
                "sigma_over_lC_bar": float(sig / mod.lambda_C_bar),
                "R_D_moment_ratio": rd_mom,
                "p_had_max": float(np.max(np.abs(p[mask_had]))),
                "s_had_max": float(np.max(np.abs(s[mask_had]))),
                "p0": float(p[0]),
                "p_nodes_over_RD": nodes,
            })

        def summarize_rows(rlist):
            pmaxs = [x["p_had_max"] for x in rlist]
            smaxs = [x["s_had_max"] for x in rlist]
            rds = [x["R_D_moment_ratio"] for x in rlist]
            p0s = [x["p0"] for x in rlist]
            onodes = [x["p_nodes_over_RD"][-1] for x in rlist if x["p_nodes_over_RD"]]
            return {
                "p_had_max_range": [min(pmaxs), max(pmaxs)],
                "p_had_max_ratio": max(pmaxs) / min(pmaxs),
                "s_had_max_range": [min(smaxs), max(smaxs)],
                "s_had_max_ratio": max(smaxs) / min(smaxs),
                "R_D_moment_range": [min(rds), max(rds)],
                "R_D_moment_ratio_span": max(rds) / min(rds),
                "p0_range": [min(p0s), max(p0s)],
                "outer_node_over_RD_range": [min(onodes), max(onodes)] if onodes else None,
            }

        had_summary = summarize_rows(int_rows)

        # Continuous maximization of p_had_max on [0.1, 0.5] R_D and global p/s peaks on (0, 0.5] R_D
        def _eval_had_peaks(sRD: float):
            _, _, _, _, pp, ss = compute_profiles_sph(rs, sRD * mod.R_D, mod, shape="gauss", nP=48, nu=48, nq_base=120)
            return float(np.max(np.abs(pp[mask_had]))), float(np.max(np.abs(ss[mask_had])))

        res_p_had = optimize.minimize_scalar(
            lambda x: -_eval_had_peaks(x)[0],
            bounds=(0.10, 0.30),
            method="bounded",
            options={"xatol": 2e-4, "maxiter": 25},
        )
        p_had_cont_peak = float(-res_p_had.fun)
        p_had_cont_peak_sRD = float(res_p_had.x)
        if p_had_cont_peak > had_summary["p_had_max_range"][1]:
            had_summary["p_had_max_range"][1] = p_had_cont_peak
            had_summary["p_had_max_ratio"] = p_had_cont_peak / had_summary["p_had_max_range"][0]
        had_summary["p_had_max_peak_sigma_over_RD"] = p_had_cont_peak_sRD

        res_s_glob = optimize.minimize_scalar(
            lambda x: -_eval_had_peaks(x)[1],
            bounds=(0.01, 0.15),
            method="bounded",
            options={"xatol": 2e-4, "maxiter": 25},
        )
        s_glob_cont_peak = float(-res_s_glob.fun)
        s_glob_cont_peak_sRD = float(res_s_glob.x)

        # Peak/min hadronic pressure, shear, & R_D over sigma in [0.001 lC_bar, 0.5 R_D]
        all_le_0p5 = [r for r in width_scan[mname]["rows"] if r["sigma_over_R_D"] <= 0.5] + int_rows
        p_global_peak = max(max(r["p_had_max"] for r in all_le_0p5), p_had_cont_peak)
        s_global_peak = max(max(r["s_had_max"] for r in all_le_0p5), s_glob_cont_peak)
        rd_global_peak = max(r["R_D_moment_ratio"] for r in all_le_0p5)
        p_min_001_to_0p5 = min([r["p_had_max"] for r in all_le_0p5] + [p_had_001])
        s_min_001_to_0p5 = min([r["s_had_max"] for r in all_le_0p5] + [s_had_001])
        rd_min_001_to_0p5 = min([r["R_D_moment_ratio"] for r in all_le_0p5] + [rd_001])
        s_at_0p5RD = [r["s_had_max"] for r in int_rows if abs(r["sigma_over_R_D"] - 0.5) < 1e-9][0]
        all_outer_nodes = [r["p_nodes_over_RD"][-1] for r in all_le_0p5 if r["p_nodes_over_RD"]]
        if r0_nodes:
            all_outer_nodes.append(float(r0_nodes[-1] / mod.R_D))

        # 3) Compton-limited sub-hadronic interval [lambda_C_bar, 0.5 R_D]
        lC_over_RD = mod.lambda_C_bar / mod.R_D
        if lC_over_RD < 0.5:
            comp_sRD = sorted(set([lC_over_RD, 0.35, 0.40, 0.45, 0.50]))
            comp_rows = []
            for sRD in comp_sRD:
                sig = sRD * mod.R_D
                _, _, _, _, p, s = compute_profiles_sph(rs, sig, mod, shape="gauss", nP=48, nu=48, nq_base=120)
                rd_mom = float(mod.m * packet_avg_sumrule(sig, "gauss", mod.m))
                nodes = [float(nd / mod.R_D) for nd in find_node(rs, p, r_min=0.0)]
                comp_rows.append({
                    "sigma_over_R_D": float(sRD),
                    "sigma_over_lC_bar": float(sig / mod.lambda_C_bar),
                    "R_D_moment_ratio": rd_mom,
                    "p_had_max": float(np.max(np.abs(p[mask_had]))),
                    "s_had_max": float(np.max(np.abs(s[mask_had]))),
                    "p0": float(p[0]),
                    "p_nodes_over_RD": nodes,
                })
            compton_interval = {
                "empty": False,
                "sigma_over_RD_range": [float(lC_over_RD), 0.5],
                "sigma_over_lC_bar_range": [1.0, float(0.5 / lC_over_RD)],
                "summary": summarize_rows(comp_rows),
                "rows": comp_rows,
            }
        else:
            compton_interval = {
                "empty": True,
                "lambda_C_bar_over_RD": float(lC_over_RD),
                "reason": "lambda_C_bar > R_D (every packet narrower than R_D is already sub-Compton)",
            }

        width_interval_summary["models"][mname] = {
            "unbounded_sigma_to_0": {
                "p_had_max_asymptotic_slope_per_slC": slope_p_per_slC,
                "s_had_max_asymptotic_slope_per_slC": slope_s_per_slC,
                "R_D_moment_asymptotic_slope_per_slC": math.sqrt(2.0 / math.pi),
                "s_below_0p5RD_crossover_slC": float(s_at_0p5RD / slope_s_per_slC),
                "outer_node_over_RD_R0_limit": float(r0_nodes[-1] / mod.R_D) if r0_nodes else None,
                "outer_node_over_RD_range_0_to_0p5RD": [min(all_outer_nodes), max(all_outer_nodes)],
                "check_at_sigma_0p001_lC_bar": {
                    "sigma_over_lC_bar": 0.001,
                    "sigma_over_R_D": float(sig_001 / mod.R_D),
                    "p_had_max": p_had_001,
                    "s_had_max": s_had_001,
                    "R_D_moment_ratio": rd_001,
                    "p0": float(p_001[0]),
                    "p_nodes_over_RD": nodes_001,
                    "p_peak_sigma_over_RD": p_had_cont_peak_sRD,
                    "s_peak_sigma_over_RD": s_glob_cont_peak_sRD,
                    "p_peak_over_p001_ratio": float(p_global_peak / p_had_001),
                    "p_max_over_min_ratio_0p001_to_0p5RD": float(p_global_peak / p_min_001_to_0p5),
                    "s_peak_over_s001_ratio": float(s_global_peak / s_had_001),
                    "s_max_over_min_ratio_0p001_to_0p5RD": float(s_global_peak / s_min_001_to_0p5),
                    "s_min_0p001_to_0p5RD_at_0p001": bool(s_had_001 <= s_min_001_to_0p5 * (1.0 + 1e-12)),
                    "RD_max_over_min_ratio_0p001_to_0p5RD": float(rd_global_peak / rd_min_001_to_0p5),
                },
            },
            "interval_0p1_to_0p5_RD": {
                "summary": had_summary,
                "rows": int_rows,
            },
            "interval_lC_bar_to_0p5_RD": compton_interval,
        }
        print(
            f"  interval summary {mname}: [0.1,0.5]R_D p={had_summary['p_had_max_ratio']:.2f}x, "
            f"s={had_summary['s_had_max_ratio']:.2f}x, RD={had_summary['R_D_moment_ratio_span']:.2f}x; "
            f"at 0.001 lC_bar p_ratio={p_global_peak/p_had_001:.1f}x",
            flush=True,
        )
    results["width_interval_summary"] = width_interval_summary
    print(f"[4/7] Width-interval summaries complete ({time.time()-t0:.1f}s).", flush=True)

    # -------------------------------------------------------------------------
    # C. Packet-shape scan (7 shapes across narrow, intermediate, broad widths)
    # -------------------------------------------------------------------------
    shapes = ["gauss", "exp_r", "exp_p", "supergauss_p", "compact_r", "yukawa_r", "lorentz_r"]
    shape_scan = {}
    for mname in ("proton_tripole_s0", "pion_dipole_s0"):
        mod = MODELS[mname]
        r_Lam = np.unique(np.concatenate([
            np.array([0.0]),
            np.geomspace(0.005, 0.3, 22),
            np.linspace(0.3, 3.5, 55),
            np.linspace(3.5, 8.0, 28),
        ]))
        rs = r_Lam / mod.Lam
        r_lo, r_hi = 0.2 * mod.R_D, min(2.0 * mod.R_D, rs[-1])
        sig_over_lC_targets = [0.02, 0.1, 0.3, 1.0, 3.0]
        if mname == "pion_dipole_s0":
            sig_over_lC_targets = [0.01, 0.05, 0.15, 0.3, 1.0]  # covers sigma/R_D ~ 0.017 to 1.76
        block = {
            "r_over_RD": [float(x / mod.R_D) for x in rs],
            "window_r_over_RD": [float(r_lo / mod.R_D), float(r_hi / mod.R_D)],
            "widths": {},
        }
        for slC in sig_over_lC_targets:
            sig = slC * mod.lambda_C_bar
            key = f"sig_lC_{slC}"
            wdata = {"sigma_over_lC_bar": slC, "sigma_over_R_D": float(sig / mod.R_D), "shapes": {}}
            p_store, s_store = {}, {}
            for sh in shapes:
                # Use higher P-quadrature for oscillatory/heavy-tailed shapes
                nP_sh = 96 if sh == "compact_r" else (72 if sh in ("yukawa_r", "exp_r", "lorentz_r") else 56)
                nu_sh = 56 if sh in ("yukawa_r", "lorentz_r", "exp_r") else 48
                nq_sh = 140
                qs, Kp, Ks, Kc, p, s = compute_profiles_sph(rs, sig, mod, shape=sh, nP=nP_sh, nu=nu_sh, nq_base=nq_sh)
                q_t = 1e-4 * mod.Lam
                Kp_t, _, _ = compute_K_at_q(np.array([q_t]), sig, mod, shape=sh, nP=max(nP_sh, 72), nu=32)
                r2_num = float(-6.0 * Kp_t[0] / (q_t * q_t))
                r2_ana = mod.D0 * packet_avg_sumrule(sig, sh, mod.m)
                invP = packet_inv_P(sig, sh)
                p_store[sh] = p
                s_store[sh] = s
                nodes = find_node(rs, p, r_min=0.0)
                wdata["shapes"][sh] = {
                    "invP_over_gauss": float(invP / packet_inv_P(sig, "gauss")) if math.isfinite(invP) else None,
                    "R_D_moment_ratio": float(r2_num / (mod.D0 / mod.m)),
                    "R_D_moment_ana": float(r2_ana / (mod.D0 / mod.m)),
                    "R_D_moment_rel_err": float(abs(r2_num - r2_ana) / abs(r2_ana)),
                    "p0": float(p[0]),
                    "p_nodes_over_RD": [float(nd / mod.R_D) for nd in nodes],
                    "p_sample_at_0p5RD": float(np.interp(0.5 * mod.R_D, rs, p)),
                    "s_sample_at_0p5RD": float(np.interp(0.5 * mod.R_D, rs, s)),
                }
            # Pairwise vs Gaussian & strictly symmetric spreads across the 6 finite-<R^2> shapes
            # (plus 5 smooth finite-dx*dp shapes excluding yukawa_r; lorentz_r reported separately).
            finite_shapes = [sh for sh in shapes if sh != "lorentz_r"]
            smooth_shapes = [sh for sh in finite_shapes if sh != "yukawa_r"]
            p_gauss, s_gauss = p_store["gauss"], s_store["gauss"]
            p_r0_unit, s_r0_unit = r0_zamf_reg_ps(np.maximum(rs, 1e-12), mod, 1.0)
            p_bf_nr, s_bf_nr = breit_nr_ps(np.maximum(rs, 1e-12), mod)
            for sh in shapes:
                mp = profile_metrics(rs, p_store[sh], p_gauss, r_lo, r_hi)
                ms = profile_metrics(rs, s_store[sh], s_gauss, r_lo, r_hi)
                wdata["shapes"][sh]["p_vs_gauss"] = mp
                wdata["shapes"][sh]["s_vs_gauss"] = ms
                wdata["shapes"][sh]["p_vs_BF_NR"] = profile_metrics(rs, p_store[sh], p_bf_nr, r_lo, r_hi)
                wdata["shapes"][sh]["s_vs_BF_NR"] = profile_metrics(rs, s_store[sh], s_bf_nr, r_lo, r_hi)
                invP_sh = packet_inv_P(sig, sh)
                if math.isfinite(invP_sh):
                    wdata["shapes"][sh]["p_vs_R0"] = profile_metrics(rs, p_store[sh], invP_sh * p_r0_unit, r_lo, r_hi)
                    wdata["shapes"][sh]["s_vs_R0"] = profile_metrics(rs, s_store[sh], invP_sh * s_r0_unit, r_lo, r_hi)
                else:
                    wdata["shapes"][sh]["p_vs_R0_shape"] = profile_metrics(rs, p_store[sh], p_r0_unit, r_lo, r_hi)["shape_L2_opt"]
                    wdata["shapes"][sh]["s_vs_R0_shape"] = profile_metrics(rs, s_store[sh], s_r0_unit, r_lo, r_hi)["shape_L2_opt"]

            p_sp6 = pairwise_spread_summary(rs, p_store, finite_shapes, r_lo, r_hi, ref_shape="gauss")
            s_sp6 = pairwise_spread_summary(rs, s_store, finite_shapes, r_lo, r_hi, ref_shape="gauss")
            p_sp5 = pairwise_spread_summary(rs, p_store, smooth_shapes, r_lo, r_hi, ref_shape="gauss")
            s_sp5 = pairwise_spread_summary(rs, s_store, smooth_shapes, r_lo, r_hi, ref_shape="gauss")
            wdata["max_pairwise_finiteR2_spread"] = {
                "definition": (
                    "Primary symmetric spread d_max(f,g) = ||f-g||_L2 / max(||f||_L2, ||g||_L2); "
                    "also reports d_rms = ||f-g||_L2 / sqrt((||f||^2+||g||^2)/2), "
                    "max_ordered d_min = ||f-g||_L2 / min(||f||_L2, ||g||_L2), "
                    "Gaussian-reference spread ||f-f_gauss||_L2 / ||f_gauss||_L2, and symmetric shape_L2_opt = sqrt(1-cos^2)."
                ),
                "p": p_sp6,
                "s": s_sp6,
                "p_sym_max_norm_L2": p_sp6["sym_max_norm_L2"],
                "p_sym_rms_norm_L2": p_sp6["sym_rms_norm_L2"],
                "p_max_ordered_L2": p_sp6["max_ordered_L2"],
                "p_max_vs_gauss_L2": p_sp6["max_vs_gauss_L2"],
                "p_shape_L2_opt": p_sp6["shape_L2_opt"],
                "s_sym_max_norm_L2": s_sp6["sym_max_norm_L2"],
                "s_sym_rms_norm_L2": s_sp6["sym_rms_norm_L2"],
                "s_max_ordered_L2": s_sp6["max_ordered_L2"],
                "s_max_vs_gauss_L2": s_sp6["max_vs_gauss_L2"],
                "s_shape_L2_opt": s_sp6["shape_L2_opt"],
            }
            wdata["max_pairwise_smooth_spread"] = {
                "shapes": smooth_shapes,
                "p": p_sp5,
                "s": s_sp5,
            }
            block["widths"][key] = wdata
            print(
                f"  shape scan done: {mname} {key} "
                f"(p d_max={p_sp6['sym_max_norm_L2']:.3f}, d_min={p_sp6['max_ordered_L2']:.3f}, "
                f"vsG={p_sp6['max_vs_gauss_L2']:.3f}, sh={p_sp6['shape_L2_opt']:.3f}; "
                f"s d_max={s_sp6['sym_max_norm_L2']:.3f}, d_min={s_sp6['max_ordered_L2']:.3f})",
                flush=True,
            )
        shape_scan[mname] = block
    results["shape_scan"] = shape_scan
    print(f"[5/7] Shape scans complete ({time.time()-t0:.1f}s).", flush=True)

    # -------------------------------------------------------------------------
    # D. Lorentz-boosted & displaced-packet scans
    # -------------------------------------------------------------------------
    boost_runs = []
    # Proton tripole: broad (sig0 = 1.5 lC_bar) and narrow (sig0 = 0.25 lC_bar)
    # Pion dipole: broad (sig0 = 2.0/Lam > lC? No, sig0 = 2.0 lC_bar!) and narrow (sig0 = 0.2 lC_bar = 0.34/Lam < R_D!)
    boost_configs = [
        ("proton_tripole_s0", 2.0 * MODELS["proton_tripole_s0"].lambda_C_bar, "lorentz", [1.0, 1.5, 2.0, 5.0, 10.0]),
        ("proton_tripole_s0", 0.25 * MODELS["proton_tripole_s0"].lambda_C_bar, "lorentz", [1.0, 1.5, 2.0, 5.0, 10.0]),
        ("pion_dipole_s0", 1.5 * MODELS["pion_dipole_s0"].lambda_C_bar, "lorentz", [1.0, 2.0, 5.0, 10.0]),
        ("pion_dipole_s0", 0.15 * MODELS["pion_dipole_s0"].lambda_C_bar, "lorentz", [1.0, 2.0, 5.0, 10.0]),
        ("proton_tripole_s0", 1.0 * MODELS["proton_tripole_s0"].lambda_C_bar, "displaced", [1.0, 1.5, 2.0, 5.0]),
    ]
    for mname, sig0, btype, gammas in boost_configs:
        mod = MODELS[mname]
        for gam in gammas:
            res = compute_boosted_gauss(
                mod, sig0, gam, boost_type=btype,
                n_kperp=26, n_kz=36, n_phi=14, nq_perp=30, nq_z=30,
            )
            boost_runs.append(res)
            print(f"  boost {mname} {btype} sig0/lC={sig0/mod.lambda_C_bar:.2f} gam={gam}: "
                  f"norm={res['norm_check']:.6f}, LF_p_relL2={res['lf_p_metrics']['rel_L2']:.3e}, "
                  f"LF_p_shape={res['lf_p_metrics']['shape_L2_opt']:.3e}, r2p/r2LF={res['r2_perp_ratio_to_lf']:.4f}",
                  flush=True)
    results["boost_scan"] = boost_runs
    print(f"[6/7] Boost scans complete ({time.time()-t0:.1f}s).", flush=True)

    # -------------------------------------------------------------------------
    # E. Convergence table (including one resolution/cutoff BEYOND production!)
    # -------------------------------------------------------------------------
    conv = {}
    conv_cases = [
        ("proton_gauss_narrow", MODELS["proton_tripole_s0"], 0.01 * MODELS["proton_tripole_s0"].lambda_C_bar, "gauss"),
        ("pion_dipole_narrow", MODELS["pion_dipole_s0"], 0.01 * MODELS["pion_dipole_s0"].lambda_C_bar, "gauss"),
        ("proton_yukawa_mid", MODELS["proton_tripole_s0"], 0.3 * MODELS["proton_tripole_s0"].lambda_C_bar, "yukawa_r"),
        ("pion_mono_mid", MODELS["pion_monopole_s0"], 0.2 * MODELS["pion_monopole_s0"].lambda_C_bar, "gauss"),
        ("proton_compact_mid", MODELS["proton_tripole_s0"], 0.3 * MODELS["proton_tripole_s0"].lambda_C_bar, "compact_r"),
    ]
    tiers = [
        ("coarse", 24, 24, 60),
        ("medium", 36, 36, 90),
        ("prod",   48, 48, 120),
        ("fine",   72, 72, 180),
        ("ultra", 104, 96, 240),
    ]
    for label, mod, sig, sh in conv_cases:
        rs = np.array([0.0, 0.05, 0.2, 0.5, 1.0, 2.0, 4.0]) / mod.Lam
        tier_out = {}
        for tname, nP, nu, nq in tiers:
            nP_eff = nP * 2 if sh == "compact_r" else nP
            _, _, _, _, p, s = compute_profiles_sph(rs, sig, mod, shape=sh, nP=nP_eff, nu=nu, nq_base=nq)
            tier_out[tname] = {"nP": nP_eff, "nu": nu, "nq_base": nq, "p": [float(x) for x in p], "s": [float(x) for x in s]}
        p_ref = np.array(tier_out["ultra"]["p"])
        s_ref = np.array(tier_out["ultra"]["s"])
        for tname in tier_out:
            dp = np.max(np.abs(np.array(tier_out[tname]["p"]) - p_ref)) / max(np.max(np.abs(p_ref)), 1e-300)
            ds = np.max(np.abs(np.array(tier_out[tname]["s"]) - s_ref)) / max(np.max(np.abs(s_ref)), 1e-300)
            # Also relative error excluding r=0
            dp_pos = np.max(np.abs(np.array(tier_out[tname]["p"])[1:] - p_ref[1:])) / max(np.max(np.abs(p_ref[1:])), 1e-300)
            tier_out[tname]["max_rel_err_p_vs_ultra"] = float(dp)
            tier_out[tname]["max_rel_err_p_pos_vs_ultra"] = float(dp_pos)
            tier_out[tname]["max_rel_err_s_vs_ultra"] = float(ds)
        conv[label] = {"r_Lam": [0.0, 0.05, 0.2, 0.5, 1.0, 2.0, 4.0], "tiers": tier_out}

    # Boost convergence table (hardest case: proton narrow gamma=10)
    mod = MODELS["proton_tripole_s0"]
    sig0 = 0.25 * mod.lambda_C_bar
    bt_tiers = [
        ("coarse", 18, 24, 10, 20, 20),
        ("prod",   26, 36, 14, 30, 30),
        ("fine",   36, 48, 18, 42, 42),
    ]
    bt_out = {}
    for tname, nkp, nkz, nph, nqp, nqz in bt_tiers:
        r_b = compute_boosted_gauss(mod, sig0, 10.0, "lorentz", nkp, nkz, nph, nqp, nqz)
        bt_out[tname] = {
            "grid": [nkp, nkz, nph, nqp, nqz],
            "norm_check": r_b["norm_check"],
            "p2d": r_b["p2d"],
            "s2d": r_b["s2d"],
            "p_z_0": r_b["z_profiles"]["p_z"][0],
            "Tzz_x": r_b["x_profiles"]["Tzz_x"],
        }
    p2_ref = np.array(bt_out["fine"]["p2d"])
    s2_ref = np.array(bt_out["fine"]["s2d"])
    tz_ref = np.array(bt_out["fine"]["Tzz_x"])
    for tname in bt_out:
        bt_out[tname]["p2d_rel_vs_fine"] = float(np.max(np.abs(np.array(bt_out[tname]["p2d"]) - p2_ref)) / np.max(np.abs(p2_ref)))
        bt_out[tname]["s2d_rel_vs_fine"] = float(np.max(np.abs(np.array(bt_out[tname]["s2d"]) - s2_ref)) / np.max(np.abs(s2_ref)))
        bt_out[tname]["Tzz_x_rel_vs_fine"] = float(np.max(np.abs(np.array(bt_out[tname]["Tzz_x"]) - tz_ref)) / np.max(np.abs(tz_ref)))
    conv["boost_proton_narrow_gam10"] = bt_out
    results["convergence"] = conv
    print(f"[7/7] Convergence tables complete ({time.time()-t0:.1f}s).", flush=True)

    # Save JSON + key compact summary CSV
    out_json = OUT_DIR / "results.json"
    with open(out_json, "w") as f:
        json.dump(results, f, indent=1)
    # Compact CSV of proton_tripole_s0 and pion_dipole_s0 width scans
    with open(OUT_DIR / "width_scan_summary.csv", "w") as f:
        f.write("model,sigma_over_lC_bar,sigma_over_R_D,RD_moment_ratio,p0,sig2_p0,p_vs_BF_NR_L2,p_vs_BF_NR_shapeL2,p_vs_smeared_L2,p_vs_R0_L2,p_vs_R0_shapeL2,s_vs_BF_NR_L2,s_vs_BF_NR_shapeL2,s_vs_R0_L2,s_vs_R0_shapeL2,r_smax_over_RD\n")
        for mname in width_models:
            for row in width_scan[mname]["rows"]:
                pr0_l2 = f"{row['p_vs_R0']['rel_L2']:.6e}" if row["p_vs_R0"] else "nan"
                pr0_sh = f"{row['p_vs_R0']['shape_L2_opt']:.6e}" if row["p_vs_R0"] else "nan"
                sr0_l2 = f"{row['s_vs_R0']['rel_L2']:.6e}" if row["s_vs_R0"] else "nan"
                sr0_sh = f"{row['s_vs_R0']['shape_L2_opt']:.6e}" if row["s_vs_R0"] else "nan"
                f.write(
                    f"{mname},{row['sigma_over_lC_bar']:.6g},{row['sigma_over_R_D']:.6g},"
                    f"{row['R_D_moment_ratio']:.8e},{row['p0']:.8e},{row['sig2_p0']:.8e},"
                    f"{row['p_vs_BF_NR']['rel_L2']:.6e},{row['p_vs_BF_NR']['shape_L2_opt']:.6e},"
                    f"{row['p_vs_smeared_BF_NR']['rel_L2']:.6e},{pr0_l2},{pr0_sh},"
                    f"{row['s_vs_BF_NR']['rel_L2']:.6e},{row['s_vs_BF_NR']['shape_L2_opt']:.6e},"
                    f"{sr0_l2},{sr0_sh},{row['r_smax_over_RD']:.6g}\n"
                )
    print(f"Saved {out_json} ({out_json.stat().st_size/1024:.1f} KB) and width_scan_summary.csv in {time.time()-t0:.1f}s.")


if __name__ == "__main__":
    main()

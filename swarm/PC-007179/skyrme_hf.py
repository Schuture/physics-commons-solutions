"""Self-consistent spherical Skyrme Hartree-Fock (+BCS) solver.

Supports standard Skyrme parameterizations (SkM*, SLy4, SkP, SIII, SkO')
with exact functional derivatives matching Reinhard et al. (PRC 60, 014316, 1999)
and Bender et al. (PRC 65, 054322, 2002), including:
  - Density-dependent central terms (t0, t3, x0, x3, alpha)
  - Momentum-dependent effective-mass and surface terms (t1, t2, x1, x2)
  - Generalized spin-orbit terms (b4, b4') and optional J^2 tensor term (theta_ls)
  - Direct Coulomb (exact spherical multipole) and Slater exchange Coulomb
  - 1-body center-of-mass kinetic recoil correction (1 - 1/A)
  - Optional BCS pairing with mixed/volume/surface zero-range delta force
  - Optional blocking of a single odd-nucleon orbital (u=0, v=1)
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy.linalg import eigh_tridiagonal, eigh

E2_MEV_FM = 1.4399644  # e^2 / (4 pi eps0) in MeV fm
HBARC_MEV_FM = 197.3269804


@dataclass(frozen=True)
class SkyrmeParams:
    name: str
    t0: float
    t1: float
    t2: float
    t3: float
    x0: float
    x1: float
    x2: float
    x3: float
    b4: float
    b4p: float
    alpha: float
    hbar2_2m: float
    theta_ls: int  # 1 includes J^2 term, 0 omits it
    theta_cm: int  # 0: 1-body (1-1/A) recoil, 1: full 1+2-body CM approx (kept simple here)
    # Optional mixed/volume pairing defaults (MeV fm^3)
    Vp_vol: float = 0.0
    Vn_vol: float = 0.0

    def couplings(self) -> Dict[str, float]:
        t0, t1, t2, t3 = self.t0, self.t1, self.t2, self.t3
        x0, x1, x2, x3 = self.x0, self.x1, self.x2, self.x3
        sw = float(self.theta_ls)
        c = {
            "C0_rho0": (3.0 / 8.0) * t0,
            "C0_rhoa": (3.0 / 48.0) * t3,
            "C1_rho0": -0.25 * t0 * (0.5 + x0),
            "C1_rhoa": -(1.0 / 24.0) * t3 * (0.5 + x3),
            "C0_tau": (3.0 / 16.0) * t1 + 0.25 * t2 * (1.25 + x2),
            "C1_tau": -0.125 * t1 * (0.5 + x1) + 0.125 * t2 * (0.5 + x2),
            "C0_Drho": -(9.0 / 64.0) * t1 + (1.0 / 16.0) * t2 * (1.25 + x2),
            "C1_Drho": (3.0 / 32.0) * t1 * (0.5 + x1) + (1.0 / 32.0) * t2 * (0.5 + x2),
            "C0_T": sw * (-0.125 * t1 * (0.5 - x1) + 0.125 * t2 * (0.5 + x2)),
            "C1_T": sw * (-(1.0 / 16.0) * t1 + (1.0 / 16.0) * t2),
            "C0_dJ": -(self.b4 + 0.5 * self.b4p),
            "C1_dJ": -0.5 * self.b4p,
            # Time-odd spin-spin couplings (from the exact two-body Skyrme force)
            "C0_s0": -0.25 * t0 * (0.5 - x0),
            "C0_sa": -(1.0 / 24.0) * t3 * (0.5 - x3),
            "C1_s0": -0.125 * t0,
            "C1_sa": -(1.0 / 48.0) * t3,
            "C0_Ds": (3.0 / 32.0) * t1 * (0.5 - x1) + (1.0 / 32.0) * t2 * (0.5 + x2),
            "C1_Ds": (3.0 / 64.0) * t1 + (1.0 / 64.0) * t2,
        }
        c["C0_J"] = -c["C0_T"]
        c["C1_J"] = -c["C1_T"]
        return c


# Exact parameters from Reinhard et al., PRC 60, 014316 (1999), Table I (arXiv:nucl-th/9903037),
# and SIII from Beiner et al., Nucl. Phys. A 238, 29 (1975).
SKYRME_FORCES: Dict[str, SkyrmeParams] = {
    "SkM*": SkyrmeParams(
        name="SkM*", t0=-2645.0, t1=410.0, t2=-135.0, t3=15595.0,
        x0=0.09, x1=0.0, x2=0.0, x3=0.0,
        b4=65.0, b4p=65.0, alpha=1.0 / 6.0, hbar2_2m=20.7525, theta_ls=0, theta_cm=0,
        Vp_vol=279.082, Vn_vol=258.962,
    ),
    "SLy4": SkyrmeParams(
        name="SLy4", t0=-2488.913, t1=486.818, t2=-546.395, t3=13777.0,
        x0=0.8340, x1=-0.3438, x2=-1.0, x3=1.3540,
        b4=61.5, b4p=61.5, alpha=1.0 / 6.0, hbar2_2m=20.73553, theta_ls=0, theta_cm=0,
        Vp_vol=295.369, Vn_vol=286.669,
    ),
    "SkP": SkyrmeParams(
        name="SkP", t0=-2931.70, t1=320.618, t2=-337.409, t3=18708.96,
        x0=0.29215, x1=0.65318, x2=-0.53732, x3=0.18103,
        b4=50.0, b4p=50.0, alpha=1.0 / 6.0, hbar2_2m=20.73, theta_ls=1, theta_cm=0,
        Vp_vol=252.619, Vn_vol=236.237,
    ),
    "SIII": SkyrmeParams(
        name="SIII", t0=-1128.75, t1=395.0, t2=-95.0, t3=14000.0,
        x0=0.45, x1=0.0, x2=0.0, x3=1.0,
        b4=60.0, b4p=60.0, alpha=1.0, hbar2_2m=20.73553, theta_ls=0, theta_cm=0,
        Vp_vol=280.0, Vn_vol=260.0,
    ),
    "SkO'": SkyrmeParams(
        name="SkO'", t0=-2099.419, t1=301.531, t2=154.781, t3=13526.464,
        x0=-0.029503, x1=-1.325732, x2=-2.323439, x3=-0.147404,
        b4=143.895, b4p=-82.8888, alpha=0.25, hbar2_2m=20.73553, theta_ls=1, theta_cm=1,
        Vp_vol=256.095, Vn_vol=258.122,
    ),
}


@dataclass
class SPState:
    q: int       # 0 = proton, 1 = neutron
    n: int       # radial node number (0, 1, 2, ...)
    l: int
    j2: int      # 2*j
    eps: float   # single-particle energy (MeV)
    u: np.ndarray  # normalized radial wavefunction u(r) = r*R(r), int |u|^2 dr = 1
    occ: float = 0.0    # v^2 in [0, 1]
    u_bcs: float = 1.0  # BCS u
    v_bcs: float = 0.0  # BCS v
    qp_e: float = 0.0   # quasiparticle energy sqrt((eps-lam)^2 + Delta^2)

    @property
    def degen(self) -> int:
        return self.j2 + 1

    @property
    def ldots(self) -> float:
        j = 0.5 * self.j2
        return j * (j + 1.0) - self.l * (self.l + 1.0) - 0.75

    @property
    def label(self) -> str:
        letters = "spdfghijklmno"
        ch = letters[self.l] if self.l < len(letters) else f"l{self.l}"
        return f"{'p' if self.q == 0 else 'n'}:{self.n}{ch}{self.j2}/2"


def d1(f: np.ndarray, h: float, parity_even: bool = True) -> np.ndarray:
    """4th-order central first derivative on uniform grid r_k = (k+0.5)*h with parity reflection at r=0."""
    n = len(f)
    sgn = 1.0 if parity_even else -1.0
    g = np.empty(n + 4, dtype=f.dtype)
    g[0] = sgn * f[1]
    g[1] = sgn * f[0]
    g[2:n + 2] = f
    g[n + 2] = 0.0
    g[n + 3] = 0.0
    # 4th-order central: (-f[i+2] + 8 f[i+1] - 8 f[i-1] + f[i-2]) / (12 h)
    idx = np.arange(2, n + 2)
    out = (-g[idx + 2] + 8.0 * g[idx + 1] - 8.0 * g[idx - 1] + g[idx - 2]) / (12.0 * h)
    # One-sided near outer box boundary (where density ~ 0 anyway)
    out[-2] = (f[-1] - f[-3]) / (2.0 * h)
    out[-1] = (3.0 * f[-1] - 4.0 * f[-2] + f[-3]) / (2.0 * h)
    return out


def laplacian_sph(f: np.ndarray, r: np.ndarray, h: float, parity_even: bool = True) -> np.ndarray:
    """4th-order spherical Laplacian (r*f)'' / r on r_k = (k+0.5)*h."""
    rf = r * f
    n = len(rf)
    # r*f has opposite parity to f
    sgn = -1.0 if parity_even else 1.0
    g = np.empty(n + 4, dtype=f.dtype)
    g[0] = sgn * rf[1]
    g[1] = sgn * rf[0]
    g[2:n + 2] = rf
    g[n + 2] = 0.0
    g[n + 3] = 0.0
    idx = np.arange(2, n + 2)
    d2 = (-g[idx + 2] + 16.0 * g[idx + 1] - 30.0 * g[idx] + 16.0 * g[idx - 1] - g[idx - 2]) / (12.0 * h * h)
    d2[-2] = (rf[-1] - 2.0 * rf[-2] + rf[-3]) / (h * h)
    d2[-1] = (2.0 * rf[-1] - 5.0 * rf[-2] + 4.0 * rf[-3] - rf[-4]) / (h * h)
    return d2 / r


def div_sph(J: np.ndarray, r: np.ndarray, h: float) -> np.ndarray:
    """Spherical divergence (r^2 J)' / r^2 for radial vector field J(r) rhat (J is odd in r)."""
    return d1(r * r * J, h, parity_even=False) / (r * r)


def coulomb_direct(rho_p: np.ndarray, r: np.ndarray, h: float) -> np.ndarray:
    """Exact direct Coulomb potential V_C(r) on staggered grid r_k = (k+0.5)*h."""
    # V_C(r) = e^2 * [ (1/r) int_0^r 4pi r'^2 rho_p dr' + int_r^inf 4pi r' rho_p dr' ]
    w = 4.0 * math.pi * h
    q_in = w * (r * r * rho_p)
    q_out = w * (r * rho_p)
    # Use cumulative trapezoidal-midpoint hybrid: exact for smooth density on half-grid
    cum_in = np.cumsum(q_in) - 0.5 * q_in
    cum_out = np.cumsum(q_out[::-1])[::-1] - 0.5 * q_out
    return E2_MEV_FM * (cum_in / r + cum_out)


def multipole_green_integral(src: np.ndarray, r: np.ndarray, h: float, L: int) -> np.ndarray:
    """Compute int_0^inf r'^2 dr' (r_<^L / r_>^{L+1}) src(r') on staggered grid."""
    rL = r ** L
    rLp1 = r ** (L + 1)
    # inner: (1/r^{L+1}) int_0^r r'^{L+2} src(r') dr'
    f_in = h * (r ** (L + 2)) * src
    f_out = h * (r ** (1 - L)) * src
    cum_in = np.cumsum(f_in) - 0.5 * f_in
    cum_out = np.cumsum(f_out[::-1])[::-1] - 0.5 * f_out
    return cum_in / rLp1 + rL * cum_out


def build_kinetic_matrix(B: np.ndarray, r: np.ndarray, h: float, l: int) -> Tuple[np.ndarray, np.ndarray]:
    """Symmetric tridiagonal matrix for -d/dr(B du/dr) + B l(l+1)/r^2 u on r_k=(k+0.5)h.

    Uses exact parity at r=0: u(-h/2) = (-1)^{l+1} u(+h/2), and B(-h/2) = B(+h/2).
    """
    n = len(r)
    # Midpoint effective masses B_{k+1/2} for k=0..n-2 (at r=(k+1)*h)
    B_half = 0.5 * (B[:-1] + B[1:])
    # Boundary at r=0: B_{-1/2} = B(0) extrapolated from B[0], B[1]
    B_0 = 1.5 * B[0] - 0.5 * B[1]
    # Boundary at r=R_box: u(R_box+h/2) = 0, B_{n-1/2} = B[-1]
    B_end = B[-1]

    inv_h2 = 1.0 / (h * h)
    diag = np.empty(n, dtype=float)
    off = -B_half * inv_h2

    diag[1:-1] = (B_half[:-1] + B_half[1:]) * inv_h2
    # k=0: -1/h^2 [ B_{1/2}(u_1 - u_0) - B_0 (u_0 - u_{-1}) ], u_{-1} = (-1)^{l+1} u_0
    sgn = -1.0 if (l % 2 == 0) else 1.0
    diag[0] = (B_half[0] + B_0 * (1.0 - sgn)) * inv_h2
    # k=n-1: u_n = 0
    diag[-1] = (B_half[-1] + B_end) * inv_h2

    diag += B * (l * (l + 1.0)) / (r * r)
    return diag, off


def build_kinetic_matrix_4th(B: np.ndarray, r: np.ndarray, h: float, l: int) -> np.ndarray:
    """Symmetric 4th-order finite-difference matrix for -d/dr(B du/dr) + B l(l+1)/r^2 u.

    Writes -d/dr(B du/dr) = -(B u')' using the symmetric variational form
    sum_{k} B(r_k) (D u)_k^2 h, wait: to avoid odd-even decoupling we use the exact
    compact symmetric 5-point stencil:
      -B u'' - B' u'  written in manifestly symmetric divergence form on half-grid:
      Using 4th-order staggeredflux F_{k+1/2} = B_{k+1/2} * (-u_{k+2} + 27 u_{k+1} - 27 u_k + u_{k-1})/(24 h)
      Wait: simplest symmetric positive-definite O(h^4) is (-1/12, 4/3, -5/2, 4/3, -1/12) for -B0 u''
      plus symmetric variable-mass term. Here we implement the exact symmetric 4th-order flux operator!
    """
    n = len(r)
    # Build first-derivative operator D at integer points m = 0..n (at r = m*h)
    # with 4th-order stencil: (D u)_m = (-u_{m+1} + 27 u_m - 27 u_{m-1} + u_{m-2}) / (24 h)
    # where u indices are cell centers k=0..n-1 at r = (k+0.5)*h, so m=k+1/2 lies at (k+1)*h.
    # For odd-l+1 parity: u[-1] = sgn * u[0], u[-2] = sgn * u[1]; outside box u[>=n] = 0.
    sgn = -1.0 if (l % 2 == 0) else 1.0
    D = np.zeros((n + 1, n), dtype=float)
    c0, c1 = 27.0 / (24.0 * h), -1.0 / (24.0 * h)
    for m in range(n + 1):
        # points m-2, m-1, m, m+1 correspond to u[m-2], u[m-1], u[m], u[m+1]
        for idx, coef in ((m - 2, -c1), (m - 1, -c0), (m, c0), (m + 1, c1)):
            if 0 <= idx < n:
                D[m, idx] += coef
            elif idx < 0:
                ref = -1 - idx
                if ref < n:
                    D[m, ref] += sgn * coef
    # B at r = m*h (m=0..n) via 4th-order interpolation (B is even)
    B_m = np.empty(n + 1, dtype=float)
    B_m[0] = (9.0 * (B[0] + B[0]) - (B[1] + B[1])) / 16.0
    B_m[1] = (9.0 * (B[0] + B[1]) - (B[0] + B[2])) / 16.0
    B_m[2:n - 1] = (9.0 * (B[1:n - 2] + B[2:n - 1]) - (B[0:n - 3] + B[3:n])) / 16.0
    B_m[n - 1] = 0.5 * (B[n - 2] + B[n - 1])
    B_m[n] = B[n - 1]
    # Note: symmetric variational form D^T diag(B_m) D gives exact -d/dr(B du/dr) to O(h^4)
    # Wait: check m=0 boundary: u is centered, so integer point m=0 is r=0, weight is 1/2?
    # Yes! Integral int_0^inf B |u'|^2 dr with trapezoidal rule at m=0..n has weight 1/2 at m=0 (and 1 at m=1..n-1)!
    # Because integrand is even, int_{-R}^{R} = 2 int_0^R, so weight at m=0 is 1/2.
    # For odd u (even l), u'(0) != 0 so m=0 contributes 0.5 * B_m[0] * (Du_0)^2!
    # For even u (odd l), Du_0 = 0 automatically by symmetry!
    w = np.ones(n + 1, dtype=float)
    w[0] = 0.5
    # wait: m=n is at r=R_box, weight 1 (or 0.5, negligible since u(R_box)=0).
    H = (D.T * (w * B_m)) @ D
    # Add centrifugal term
    idx = np.arange(n)
    H[idx, idx] += B * (l * (l + 1.0)) / (r * r)
    return H


def compute_fields(
    rho: np.ndarray,
    tau: np.ndarray,
    J: np.ndarray,
    r: np.ndarray,
    h: float,
    params: SkyrmeParams,
    A: int,
    include_coulomb: bool = True,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, Dict[str, np.ndarray]]:
    """Given proton/neutron (2, Nr) densities rho, tau, J, return B, U, W and energy density pieces."""
    c = params.couplings()
    alp = params.alpha

    rho0 = rho[0] + rho[1]
    rho1 = rho[1] - rho[0]  # tau_z = +1 for neutron, -1 for proton
    tau0 = tau[0] + tau[1]
    tau1 = tau[1] - tau[0]
    J0 = J[0] + J[1]
    J1 = J[1] - J[0]

    # Avoid 0**(alpha-1) warning and inf/NaN at large r
    rho0_safe = np.maximum(rho0, 0.0)
    rho0_pos = np.where(rho0_safe > 1e-30, rho0_safe, 1.0)
    rho0_alp = np.where(rho0_safe > 1e-30, rho0_pos ** alp, 0.0)
    rho0_alpm1 = np.where(rho0_safe > 1e-30, rho0_pos ** (alp - 1.0), 0.0)

    Drho0 = laplacian_sph(rho0, r, h, parity_even=True)
    Drho1 = laplacian_sph(rho1, r, h, parity_even=True)
    dJ0 = div_sph(J0, r, h)
    dJ1 = div_sph(J1, r, h)

    # Effective mass parameter B_q = hbar^2 / (2 m_q*)
    # theta_cm == 0: 1-body recoil correction (1 - 1/A)
    # theta_cm == 1: full 1+2-body CM subtraction (1-body kinetic energy is unrenormalized in HF equation;
    #                2-body subtraction applies to total energy E_cm = <P^2>/(2mA))
    hbar2_2m = params.hbar2_2m * (1.0 - 1.0 / A) if params.theta_cm == 0 else params.hbar2_2m
    B = np.empty_like(rho)
    B[0] = hbar2_2m + c["C0_tau"] * rho0 - c["C1_tau"] * rho1
    B[1] = hbar2_2m + c["C0_tau"] * rho0 + c["C1_tau"] * rho1

    # Central mean field U_q = delta E / delta rho_q
    C0_rho = c["C0_rho0"] + c["C0_rhoa"] * rho0_alp
    C1_rho = c["C1_rho0"] + c["C1_rhoa"] * rho0_alp
    rearr = alp * rho0_alpm1 * (c["C0_rhoa"] * rho0 * rho0 + c["C1_rhoa"] * rho1 * rho1)

    U_is = (
        2.0 * C0_rho * rho0
        + rearr
        + c["C0_tau"] * tau0
        + 2.0 * c["C0_Drho"] * Drho0
        + c["C0_dJ"] * dJ0
    )
    U_iv = (
        2.0 * C1_rho * rho1
        + c["C1_tau"] * tau1
        + 2.0 * c["C1_Drho"] * Drho1
        + c["C1_dJ"] * dJ1
    )

    U = np.empty_like(rho)
    U[0] = U_is - U_iv
    U[1] = U_is + U_iv

    Vc = np.zeros_like(r)
    Vc_ex = np.zeros_like(r)
    if include_coulomb:
        Vc = coulomb_direct(rho[0], r, h)
        Vc_ex = -E2_MEV_FM * ((3.0 / math.pi) ** (1.0 / 3.0)) * (np.maximum(rho[0], 0.0) ** (1.0 / 3.0))
        U[0] += Vc + Vc_ex

    # Spin-orbit field W_q = delta E / delta J_q (multiplies (1/r) l.sigma)
    drho0 = d1(rho0, h, parity_even=True)
    drho1 = d1(rho1, h, parity_even=True)
    # Note: int C_t^{dJ} rho_t div J_t = - int C_t^{dJ} (grad rho_t) . J_t
    # Tensor J^2: int C_t^J (1/2) J_t^2 -> var gives C_t^J J_t
    W_is = -c["C0_dJ"] * drho0 + c["C0_J"] * J0
    W_iv = -c["C1_dJ"] * drho1 + c["C1_J"] * J1
    W = np.empty_like(rho)
    W[0] = W_is - W_iv
    W[1] = W_is + W_iv

    # Energy density (for total energy evaluation)
    H_kin = hbar2_2m * tau0
    H_rho = C0_rho * rho0 * rho0 + C1_rho * rho1 * rho1
    H_tau = c["C0_tau"] * rho0 * tau0 + c["C1_tau"] * rho1 * tau1
    H_Drho = c["C0_Drho"] * rho0 * Drho0 + c["C1_Drho"] * rho1 * Drho1
    H_dJ = c["C0_dJ"] * rho0 * dJ0 + c["C1_dJ"] * rho1 * dJ1
    H_J2 = 0.5 * (c["C0_J"] * J0 * J0 + c["C1_J"] * J1 * J1)
    H_coul = 0.5 * Vc * rho[0] - 0.75 * E2_MEV_FM * ((3.0 / math.pi) ** (1.0 / 3.0)) * (np.maximum(rho[0], 0.0) ** (4.0 / 3.0))

    aux = {
        "rho0": rho0, "rho1": rho1, "tau0": tau0, "tau1": tau1, "J0": J0, "J1": J1,
        "Vc": Vc, "Vc_ex": Vc_ex, "H_kin": H_kin, "H_rho": H_rho, "H_tau": H_tau,
        "H_Drho": H_Drho, "H_dJ": H_dJ, "H_J2": H_J2, "H_coul": H_coul,
        "H_tot": H_kin + H_rho + H_tau + H_Drho + H_dJ + H_J2 + H_coul,
    }
    return B, U, W, Vc, aux


def compute_densities(
    states: List[SPState], r: np.ndarray, h: float
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute spherical densities rho_q(r), tau_q(r), J_q(r) from occupied states."""
    nr = len(r)
    rho = np.zeros((2, nr), dtype=float)
    tau = np.zeros((2, nr), dtype=float)
    J = np.zeros((2, nr), dtype=float)
    inv_4pi_r2 = 1.0 / (4.0 * math.pi * r * r)

    for st in states:
        if st.occ <= 1e-15:
            continue
        w = st.degen * st.occ
        u = st.u
        # R = u/r; R' = (u' - u/r)/r
        du = d1(u, h, parity_even=(st.l % 2 == 1))
        dR_r = du - u / r  # r * R'
        q = st.q
        rho[q] += w * (u * u) * inv_4pi_r2
        tau[q] += w * (dR_r * dR_r + st.l * (st.l + 1.0) * (u * u) / (r * r)) * inv_4pi_r2
        J[q] += w * st.ldots * (u * u) * (inv_4pi_r2 / r)
    return rho, tau, J


def solve_bcs_for_q(
    states_q: List[SPState],
    target_num: float,
    V0: float,
    rho0_tot: np.ndarray,
    r: np.ndarray,
    h: float,
    pairing_type: str = "mixed",
    rho_sat: float = 0.16,
    ecut_pair: float = 5.0,
    blocked_label: Optional[str] = None,
    smooth_width: float = 0.5,
) -> Tuple[float, float, float]:
    """Simple state-dependent or local-density BCS with smooth Fermi-window cutoff.

    Uses matrix elements G_{ab} = (V0 / 4pi) int r^2 dr g(r) R_a^2 R_b^2
    where g(r) = 1 - eta * (rho0/rho_sat).
    Returns (chemical_potential, average_gap, E_pair).
    """
    if V0 <= 0.0:
        # Fill strictly from lowest energy
        rem = target_num
        for st in sorted(states_q, key=lambda s: s.eps):
            if blocked_label is not None and st.label == blocked_label:
                st.occ = 1.0 / st.degen
                st.u_bcs = 0.0
                st.v_bcs = 1.0
                rem -= 1.0
        for st in sorted(states_q, key=lambda s: s.eps):
            if blocked_label is not None and st.label == blocked_label:
                continue
            take = min(rem, float(st.degen))
            st.occ = take / st.degen
            st.v_bcs = math.sqrt(st.occ)
            st.u_bcs = math.sqrt(max(0.0, 1.0 - st.occ))
            rem -= take
        lam = max(s.eps for s in states_q if s.occ > 0.5)
        for st in states_q:
            st.qp_e = abs(st.eps - lam)
        return lam, 0.0, 0.0

    # Local pairing profile g(r)
    if pairing_type == "volume":
        eta = 0.0
    elif pairing_type == "surface":
        eta = 1.0
    elif pairing_type == "mixed":
        eta = 0.5
    else:
        raise ValueError(f"Unknown pairing_type {pairing_type}")

    g_r = 1.0 - eta * (rho0_tot / rho_sat)
    # Build active states list (eps < ecut_pair + 15 MeV roughly)
    # First get initial lambda from sharp filling
    rem = target_num
    sorted_s = sorted(states_q, key=lambda s: s.eps)
    n_blk = 1.0 if (blocked_label is not None and any(s.label == blocked_label for s in sorted_s)) else 0.0
    rem_pair = target_num - n_blk
    lam = sorted_s[0].eps
    for st in sorted_s:
        cap = float(st.degen) - (2.0 if (blocked_label is not None and st.label == blocked_label) else 0.0)
        if cap <= 0:
            continue
        if rem_pair <= cap:
            lam = st.eps
            break
        rem_pair -= cap

    # Select window states with smooth cutoff weight f_a = 1 / (1 + exp((eps_a - lam - ecut)/d))
    # (and symmetric lower cutoff optional, standard HFBRAD uses upper cutoff at ecut above lam)
    # Use constant state-independent gap approximation with local Delta(r) = -(V0/2) g(r) rho_tilde(r)
    eps_arr = np.array([s.eps for s in states_q])
    deg_arr = np.array([float(s.degen) for s in states_q])
    pair_deg = deg_arr.copy()
    blk_idx = None
    for i, s in enumerate(states_q):
        if blocked_label is not None and s.label == blocked_label:
            pair_deg[i] -= 2.0  # block Kramers pair (m=+1/2, m=-1/2)
            blk_idx = i

    # Precompute radial densities R_a^2 / (4pi) = u_a^2 / (4pi r^2)
    inv_4pi_r2 = 1.0 / (4.0 * math.pi * r * r)
    phi2 = np.array([s.u * s.u * inv_4pi_r2 for s in states_q])
    # Initial Delta_a = 1.0 MeV
    delta = np.full(len(states_q), 1.0, dtype=float)
    w_cut = np.ones(len(states_q), dtype=float)

    for _it in range(80):
        # Smooth cutoff around lam + ecut_pair (and keep all bound + e < ecut_pair)
        w_cut = 1.0 / (1.0 + np.exp(np.clip((eps_arr - (lam + ecut_pair)) / smooth_width, -40.0, 40.0)))
        # Solve lambda for target particle number
        lo, hi = eps_arr.min() - 20.0, eps_arr.max() + 10.0
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            E_qp = np.sqrt((eps_arr - mid) ** 2 + (delta * w_cut) ** 2)
            v2 = 0.5 * (1.0 - (eps_arr - mid) / E_qp)
            ntot = np.sum(pair_deg * v2) + n_blk
            if ntot < target_num:
                lo = mid
            else:
                hi = mid
        lam = 0.5 * (lo + hi)
        w_cut = 1.0 / (1.0 + np.exp(np.clip((eps_arr - (lam + ecut_pair)) / smooth_width, -40.0, 40.0)))
        E_qp = np.sqrt((eps_arr - lam) ** 2 + (delta * w_cut) ** 2)
        uv = 0.5 * (delta * w_cut) / E_qp
        # Local abnormal density rho_tilde(r) = - sum_a pair_deg_a * w_cut_a * u_a v_a * |R_a|^2 / (4pi)
        # Pairing potential Delta(r) = (V0 / 2) * g(r) * sum_a pair_deg_a * w_cut_a * uv_a * phi2_a
        kappa = np.sum((pair_deg * w_cut * uv)[:, None] * phi2, axis=0)
        Delta_r = 0.5 * V0 * g_r * kappa
        # New state-dependent gaps Delta_a = int 4pi r^2 dr phi2_a(r) Delta_r(r)
        new_delta = (phi2 * (4.0 * math.pi * r * r * h)) @ Delta_r
        if np.max(np.abs(new_delta - delta)) < 1e-8:
            delta = new_delta
            break
        delta = 0.5 * delta + 0.5 * new_delta

    # Final update
    w_cut = 1.0 / (1.0 + np.exp(np.clip((eps_arr - (lam + ecut_pair)) / smooth_width, -40.0, 40.0)))
    E_qp = np.sqrt((eps_arr - lam) ** 2 + (delta * w_cut) ** 2)
    v2 = 0.5 * (1.0 - (eps_arr - lam) / E_qp)
    uv = 0.5 * (delta * w_cut) / E_qp

    # E_pair = - (V0/4) int 4pi r^2 g(r) kappa^2 dr = -0.5 * sum_a pair_deg_a * delta_a * w_cut_a * uv_a
    E_pair = -0.5 * float(np.sum(pair_deg * delta * w_cut * uv))
    denom = float(np.sum(pair_deg * w_cut * uv))
    avg_gap = float(np.sum(pair_deg * w_cut * uv * delta) / denom) if denom > 1e-12 else 0.0

    for i, st in enumerate(states_q):
        if blk_idx is not None and i == blk_idx:
            # Blocked orbital: odd nucleon occupies 1 of pair_deg+2 states; remaining pair_deg use v2
            # Wait: for even-core + 1 odd particle in EFA, total occ of orbital is (pair_deg*v2 + 1)/deg
            # For pure blocked level in HF+BCS (de Jesus & Engel 2005): for j=1/2 (deg=2), occ=0.5 (1 particle)
            st.occ = (pair_deg[i] * v2[i] + 1.0) / deg_arr[i]
            st.v_bcs = math.sqrt(max(0.0, min(1.0, v2[i])))
            st.u_bcs = math.sqrt(max(0.0, 1.0 - st.v_bcs ** 2))
            st.qp_e = float(E_qp[i])
        else:
            st.occ = float(v2[i])
            st.v_bcs = math.sqrt(max(0.0, min(1.0, v2[i])))
            st.u_bcs = math.sqrt(max(0.0, 1.0 - v2[i]))
            st.qp_e = float(E_qp[i])
    return lam, avg_gap, E_pair


@dataclass
class HFResult:
    params: SkyrmeParams
    Z: int
    N: int
    r: np.ndarray
    h: float
    rho: np.ndarray
    tau: np.ndarray
    J: np.ndarray
    B: np.ndarray
    U: np.ndarray
    W: np.ndarray
    Vc: np.ndarray
    states: List[SPState]
    E_tot: float
    E_kin: float
    E_skyrme: float
    E_coul: float
    E_pair: float
    rms_p: float
    rms_n: float
    rms_ch: float
    lam_p: float
    lam_n: float
    gap_p: float
    gap_n: float
    converged: bool
    n_iter: int


def solve_spherical_hf(
    Z: int,
    N: int,
    params: SkyrmeParams,
    R_box: float = 20.0,
    h: float = 0.2,
    l_max: int = 8,
    max_iter: int = 200,
    tol: float = 1e-9,
    mix: float = 0.35,
    use_4th: bool = True,
    Vp: float = 0.0,
    Vn: float = 0.0,
    pairing_type: str = "mixed",
    ecut_pair: float = 5.0,
    blocked_p: Optional[str] = None,
    blocked_n: Optional[str] = None,
    e_sp_max: float = 150.0,
    rho_sat: float = 0.16,
    custom_occ: Optional[Dict[str, float]] = None,
) -> HFResult:
    """Solve spherical Skyrme HF (or HF+BCS) in a box [0, R_box] with step h."""
    A = Z + N
    nr = int(round(R_box / h))
    r = (np.arange(nr) + 0.5) * h
    vol = 4.0 * math.pi * r * r * h

    # Woods-Saxon initial guess
    R0 = 1.2 * (A ** (1.0 / 3.0))
    a0 = 0.65
    f_ws = 1.0 / (1.0 + np.exp((r - R0) / a0))
    rho = np.empty((2, nr), dtype=float)
    rho[0] = f_ws * (Z / np.sum(vol * f_ws))
    rho[1] = f_ws * (N / np.sum(vol * f_ws))
    # Approximate Thomas-Fermi tau
    tau = 0.6 * ((3.0 * math.pi * math.pi) ** (2.0 / 3.0)) * (rho ** (5.0 / 3.0))
    J = np.zeros((2, nr), dtype=float)

    B, U, W, Vc, aux = compute_fields(rho, tau, J, r, h, params, A)
    # Use smooth WS potential for very first diagonalization to stabilize
    U[0] = -52.0 * f_ws + Vc
    U[1] = -46.0 * f_ws
    W[0] = -12.0 * d1(f_ws, h, parity_even=True)
    W[1] = -12.0 * d1(f_ws, h, parity_even=True)
    B[:] = params.hbar2_2m

    def diag_all(B_in, U_in, W_in, e_cap: float = e_sp_max) -> List[SPState]:
        out: List[SPState] = []
        for q in (0, 1):
            for l in range(l_max + 1):
                if use_4th:
                    H_kin = build_kinetic_matrix_4th(B_in[q], r, h, l)
                else:
                    d_k, o_k = build_kinetic_matrix(B_in[q], r, h, l)
                j2_list = [1] if l == 0 else [2 * l - 1, 2 * l + 1]
                for j2 in j2_list:
                    j = 0.5 * j2
                    ldots = j * (j + 1.0) - l * (l + 1.0) - 0.75
                    v_diag = U_in[q] + (W_in[q] / r) * ldots
                    if use_4th:
                        H_mat = H_kin.copy()
                        H_mat[np.arange(nr), np.arange(nr)] += v_diag
                        evals, evecs = eigh(H_mat)
                    else:
                        evals, evecs = eigh_tridiagonal(d_k + v_diag, o_k)
                    n_node = 0
                    for idx in range(len(evals)):
                        ev = float(evals[idx])
                        if ev > e_cap:
                            break
                        u = evecs[:, idx] / math.sqrt(h)
                        # Standard phase: positive near origin
                        if u[min(2, nr - 1)] < 0:
                            u = -u
                        out.append(SPState(q=q, n=n_node, l=l, j2=j2, eps=ev, u=u))
                        n_node += 1
        return out

    converged = False
    lam_p = lam_n = gap_p = gap_n = E_pair = 0.0
    E_prev = 1e30
    states: List[SPState] = []
    n_iter = 0
    e_iter_cap = max(25.0, ecut_pair + 15.0)

    for it in range(1, max_iter + 1):
        n_iter = it
        states = diag_all(B, U, W, e_cap=e_iter_cap)
        sp_p = [s for s in states if s.q == 0]
        sp_n = [s for s in states if s.q == 1]

        if custom_occ is not None:
            for st in states:
                st.occ = custom_occ.get(st.label, 0.0)
                st.v_bcs = math.sqrt(max(0.0, min(1.0, st.occ)))
                st.u_bcs = math.sqrt(max(0.0, 1.0 - st.occ))
            lam_p = max((s.eps for s in sp_p if s.occ > 0.5), default=0.0)
            lam_n = max((s.eps for s in sp_n if s.occ > 0.5), default=0.0)
            Ep = En = 0.0
            gap_p = gap_n = 0.0
        else:
            rho0_tot = rho[0] + rho[1]
            lam_p, gap_p, Ep = solve_bcs_for_q(
                sp_p, float(Z), Vp, rho0_tot, r, h, pairing_type, rho_sat, ecut_pair, blocked_p
            )
            lam_n, gap_n, En = solve_bcs_for_q(
                sp_n, float(N), Vn, rho0_tot, r, h, pairing_type, rho_sat, ecut_pair, blocked_n
            )
        E_pair = Ep + En

        rho_new, tau_new, J_new = compute_densities(states, r, h)
        B_new, U_new, W_new, Vc_new, aux = compute_fields(rho_new, tau_new, J_new, r, h, params, A)

        E_tot = float(np.sum(vol * aux["H_tot"])) + E_pair
        # Check residual on both energy and potentials
        diff_U = max(np.max(np.abs(U_new - U)), np.max(np.abs(B_new - B)))
        diff_E = abs(E_tot - E_prev)
        E_prev = E_tot

        # Mix densities (more stable than mixing potentials for density-dependent terms)
        rho = (1.0 - mix) * rho + mix * rho_new
        tau = (1.0 - mix) * tau + mix * tau_new
        J = (1.0 - mix) * J + mix * J_new
        B, U, W, Vc, aux = compute_fields(rho, tau, J, r, h, params, A)

        if it > 8 and diff_E < tol and diff_U < tol * 100.0:
            converged = True
            # Final consistent diagonalization with full e_sp_max
            states = diag_all(B, U, W, e_cap=e_sp_max)
            sp_p = [s for s in states if s.q == 0]
            sp_n = [s for s in states if s.q == 1]
            if custom_occ is not None:
                for st in states:
                    st.occ = custom_occ.get(st.label, 0.0)
                    st.v_bcs = math.sqrt(max(0.0, min(1.0, st.occ)))
                    st.u_bcs = math.sqrt(max(0.0, 1.0 - st.occ))
                Ep = En = 0.0
            else:
                rho0_tot = rho[0] + rho[1]
                lam_p, gap_p, Ep = solve_bcs_for_q(
                    sp_p, float(Z), Vp, rho0_tot, r, h, pairing_type, rho_sat, ecut_pair, blocked_p
                )
                lam_n, gap_n, En = solve_bcs_for_q(
                    sp_n, float(N), Vn, rho0_tot, r, h, pairing_type, rho_sat, ecut_pair, blocked_n
                )
            E_pair = Ep + En
            rho, tau, J = compute_densities(states, r, h)
            B, U, W, Vc, aux = compute_fields(rho, tau, J, r, h, params, A)
            E_tot = float(np.sum(vol * aux["H_tot"])) + E_pair
            break

    if not converged:
        # Still perform final diagonalization with full e_sp_max so caller gets complete basis
        states = diag_all(B, U, W, e_cap=e_sp_max)
        sp_p = [s for s in states if s.q == 0]
        sp_n = [s for s in states if s.q == 1]
        if custom_occ is not None:
            for st in states:
                st.occ = custom_occ.get(st.label, 0.0)
                st.v_bcs = math.sqrt(max(0.0, min(1.0, st.occ)))
                st.u_bcs = math.sqrt(max(0.0, 1.0 - st.occ))
            Ep = En = 0.0
        else:
            rho0_tot = rho[0] + rho[1]
            lam_p, gap_p, Ep = solve_bcs_for_q(
                sp_p, float(Z), Vp, rho0_tot, r, h, pairing_type, rho_sat, ecut_pair, blocked_p
            )
            lam_n, gap_n, En = solve_bcs_for_q(
                sp_n, float(N), Vn, rho0_tot, r, h, pairing_type, rho_sat, ecut_pair, blocked_n
            )
        E_pair = Ep + En
        rho, tau, J = compute_densities(states, r, h)
        B, U, W, Vc, aux = compute_fields(rho, tau, J, r, h, params, A)
        E_tot = float(np.sum(vol * aux["H_tot"])) + E_pair

    E_kin = float(np.sum(vol * aux["H_kin"]))
    E_coul = float(np.sum(vol * aux["H_coul"]))
    E_skyrme = float(np.sum(vol * (aux["H_rho"] + aux["H_tau"] + aux["H_Drho"] + aux["H_dJ"] + aux["H_J2"])))

    rms_p = math.sqrt(float(np.sum(vol * r * r * rho[0])) / Z)
    rms_n = math.sqrt(float(np.sum(vol * r * r * rho[1])) / N)
    # Charge radius: r_ch^2 = r_p^2 + 0.64 (proton finite size) - 0.116*(N/Z) (neutron) + ...
    # Use standard r_ch^2 = r_p^2 + 0.64 for comparison (note Schiff op uses r_ch^2)
    rms_ch = math.sqrt(rms_p * rms_p + 0.64)

    return HFResult(
        params=params, Z=Z, N=N, r=r, h=h,
        rho=rho, tau=tau, J=J, B=B, U=U, W=W, Vc=Vc,
        states=states, E_tot=E_tot, E_kin=E_kin, E_skyrme=E_skyrme,
        E_coul=E_coul, E_pair=E_pair, rms_p=rms_p, rms_n=rms_n, rms_ch=rms_ch,
        lam_p=lam_p, lam_n=lam_n, gap_p=gap_p, gap_n=gap_n,
        converged=converged, n_iter=n_iter,
    )


if __name__ == "__main__":
    import time
    for name in ("SkM*", "SLy4", "SkP", "SIII", "SkO'"):
        t0 = time.time()
        res208 = solve_spherical_hf(82, 126, SKYRME_FORCES[name], R_box=20.0, h=0.2, l_max=7)
        res56 = solve_spherical_hf(28, 28, SKYRME_FORCES[name], R_box=18.0, h=0.2, l_max=6)
        dt = time.time() - t0
        print(
            f"{name:4s} ({dt:.2f}s) | 56Ni: E={res56.E_tot:8.2f} r_ch={res56.rms_ch:.3f} (it={res56.n_iter},{res56.converged}) "
            f"| 208Pb: E={res208.E_tot:9.2f} r_p={res208.rms_p:.3f} r_n={res208.rms_n:.3f} r_ch={res208.rms_ch:.3f} "
            f"(it={res208.n_iter},{res208.converged})"
        )
        # Check last occupied neutron in 208Pb
        occ_n = sorted([s for s in res208.states if s.q == 1 and s.occ > 0.5], key=lambda s: -s.eps)[:3]
        print("   208Pb top n:", ", ".join(f"{s.label}={s.eps:.2f}" for s in occ_n))

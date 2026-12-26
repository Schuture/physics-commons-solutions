#!/usr/bin/env python3
"""
Linearized Bogoliubov spectrum, static Landau comparison and dynamical stability
for a thermalized 2D dye-microcavity photon BEC with:
  - retarded, nonlocal thermo-optic interaction (2D Yukawa, 3D Dirichlet cavity,
    or dye slab with glass substrates for the transfer-function checks),
  - direct Kerr contact interaction (optional baseline),
  - dye-molecule excited-state reservoir exchange (Wouters-Carusotto / Erglis 2025),
  - cavity mirror loss kappa,
  - Kennard-Stepanov thermalization damping eta_KS = hbar * Gamma_abs / (2 k_B T),
  - optional uniform background flow velocity v_0 (lab frame, solvent/dye at rest).

All units in the core solver are SI (frequencies in rad/s, wavevectors in m^-1,
densities in m^-2).

Sign & convention checks:
  Perturbation ~ exp(i*(k.r - omega*t)).
  Linear stability <=> Im(omega) <= 0 for all eigenmodes.
  Equivalently, setting s = -i*omega, stability <=> Re(s) <= 0.
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass, asdict
from pathlib import Path
from typing import Literal

import numpy as np

# Fundamental constants in SI units
HBAR = 1.054571817e-34  # J s
C_LIGHT = 2.99792458e8  # m / s
K_B = 1.380649e-23  # J / K
T_ROOM = 300.0  # K


@dataclass
class CavityParams:
    """Physical parameter set for a 2D dye-microcavity photon BEC."""

    name: str
    n_ref: float  # solvent refractive index
    L0: float  # mirror spacing (m)
    q_long: int  # longitudinal mode order
    lam_c: float  # cutoff wavelength (m)
    L_box: float  # transverse box size (m)
    n0_2d: float  # 2D condensate density (m^-2)
    kappa: float  # cavity photon loss rate (s^-1)
    gamma_R: float  # effective reservoir relaxation rate R_p + Gamma_down + R'*n0 (s^-1)
    Gamma_c: float  # stimulated exchange rate R'*n0 = (B_em+B_abs)*N0 (s^-1)
    D_th: float  # solvent thermal diffusivity (m^2/s)
    tau_th: float  # thermal relaxation time (s) [for 2D Yukawa; derived for 3D]
    k_th_solv: float  # solvent thermal conductivity (W/(m K))
    Cv_solv: float  # solvent volumetric heat capacity (J/(K m^3))
    beta_TO: float  # dn/dT (K^-1), negative for defocusing
    alpha_in: float  # inelastic absorption coeff (m^-1) = (1-eta)*alpha
    duty_cycle: float  # pump duty cycle sigma in (0, 1]
    g_tilde_override: float | None = None  # override dimensionless g_tilde = m g_2D / hbar^2
    g_tilde_K: float = 0.0  # Kerr dimensionless strength
    mu_R: float = 0.0  # reservoir-induced blueshift g_R*n0/hbar (s^-1)
    D_M: float = 0.0  # molecular diffusion (m^2/s)
    eta_KS: float = 0.0  # Kennard-Stepanov damping hbar*Gamma_abs/(2 k_B T)
    b_R: float = 0.0  # fraction of heating from n_R vs |psi|^2
    k_th_sub: float = 1.38  # fused silica substrate conductivity (W/(m K))
    D_th_sub: float = 8.3e-7  # fused silica diffusivity (m^2/s)
    L_sub_eff: float = 1.0e-3  # finite mirror transverse scale (m) for k->0 cutoff

    @property
    def omega_c(self) -> float:
        return 2.0 * math.pi * C_LIGHT / self.lam_c

    @property
    def m_eff(self) -> float:
        return HBAR * self.omega_c * (self.n_ref / C_LIGHT) ** 2

    @property
    def hbar_over_m(self) -> float:
        return HBAR / self.m_eff

    @property
    def B_2d(self) -> float:
        """2D heating coefficient [K m^2 / s] averaged over cavity thickness L0."""
        return (
            self.duty_cycle
            * self.alpha_in
            * (C_LIGHT / self.n_ref)
            * HBAR
            * self.omega_c
            / (self.L0 * self.Cv_solv)
        )

    @property
    def g_T(self) -> float:
        """Thermo-optic energy shift per Kelvin [J / K] (positive for beta_TO < 0)."""
        return -self.beta_TO * HBAR * self.omega_c / self.n_ref

    @property
    def g_tilde_T(self) -> float:
        if self.g_tilde_override is not None:
            return self.g_tilde_override
        g_eff = self.g_T * self.tau_th * self.B_2d
        return self.m_eff * g_eff / HBAR**2

    @property
    def mu_T(self) -> float:
        """Static thermo-optic interaction frequency g_T^eff * n0 / hbar (rad/s)."""
        return self.hbar_over_m * self.g_tilde_T * self.n0_2d

    @property
    def mu_K(self) -> float:
        return self.hbar_over_m * self.g_tilde_K * self.n0_2d

    @property
    def mu_tot(self) -> float:
        return self.mu_T + self.mu_K

    @property
    def l_th(self) -> float:
        return math.sqrt(self.D_th * self.tau_th)

    @property
    def tau_th_dirichlet(self) -> float:
        return self.L0**2 / (math.pi**2 * self.D_th)

    @property
    def c_s(self) -> float:
        return math.sqrt(max(self.mu_tot, 0.0) * self.hbar_over_m)

    @property
    def xi(self) -> float:
        if self.mu_tot <= 0.0:
            return math.inf
        return math.sqrt(self.hbar_over_m / (2.0 * self.mu_tot))

    @property
    def Gamma_eff(self) -> float:
        """Fast-reservoir adiabatic damping rate Gamma_c * kappa / gamma_R (s^-1)."""
        if self.gamma_R <= 0.0:
            return 0.0
        return self.Gamma_c * self.kappa / self.gamma_R

    @property
    def k_min_box(self) -> float:
        return math.pi / self.L_box

    @property
    def dT_ss_2d(self) -> float:
        return self.tau_th * self.B_2d * self.n0_2d


def g0_dirichlet_factor(q_long: int, n_max: int = 1601) -> float:
    """Dimensionless factor G_0 / L0 for the 3D Dirichlet cavity projection."""
    ns = np.arange(1, n_max + 1, 2, dtype=np.float64)
    wn = (8.0 * q_long**2 / (ns * np.pi * (ns**2 - 4.0 * q_long**2))) ** 2
    return float((2.0 / np.pi**2) * np.sum(wn / ns**2))


def dirichlet_modes(q_long: int, n_max: int = 401):
    """Return normalized weights alpha_j and eigenvalue ratios n_j^2 for 3D Dirichlet cavity."""
    ns = np.arange(1, n_max + 1, 2, dtype=np.float64)
    wn = (8.0 * q_long**2 / (ns * np.pi * (ns**2 - 4.0 * q_long**2))) ** 2
    norm = np.sum(wn / ns**2)
    alpha = (wn / ns**2) / norm  # sum alpha_j = 1 so F(0,0) = 1
    return ns, alpha


def thermal_kernel(
    k: np.ndarray | float,
    omega: np.ndarray | complex,
    p: CavityParams,
    model: Literal["yukawa2d", "dirichlet3d", "glass3d", "local"] = "yukawa2d",
    n_max: int = 1601,
) -> np.ndarray | complex:
    """
    Normalized dynamic nonlocal thermo-optic kernel F_th(k, omega) such that:
      - local instantaneous limit: F_th = 1
      - yukawa2d: F_th(0, 0) = 1
      - dirichlet3d: F_th(0, 0) = 1 (normalized to static k=0 value)
      - glass3d: divide by the static transfer at k=0 with the finite-size
                 term (pi/L_sub_eff)^2 included in the substrate only.
    """
    if model == "local":
        return (
            np.ones_like(k + omega, dtype=np.complex128)
            if isinstance(k, np.ndarray) or isinstance(omega, np.ndarray)
            else 1.0 + 0j
        )
    if model == "yukawa2d":
        if p.tau_th <= 0.0:
            return 1.0 / (1.0 + (p.l_th * k) ** 2)
        return 1.0 / (1.0 + p.D_th * p.tau_th * k**2 - 1j * omega * p.tau_th)
    if model == "dirichlet3d":
        tau1 = p.tau_th_dirichlet
        ns, alpha = dirichlet_modes(p.q_long, n_max=n_max)
        # alpha sums to 1, and each term has n^2 / (n^2 + (k L0/pi)^2 - i omega tau1)
        k_arr = np.asarray(k, dtype=np.complex128)
        w_arr = np.asarray(omega, dtype=np.complex128)
        b_shape = np.broadcast(k_arr, w_arr).shape
        k_b = np.broadcast_to(k_arr, b_shape)[..., None]
        w_b = np.broadcast_to(w_arr, b_shape)[..., None]
        denom = ns**2 + (k_b * p.L0 / np.pi) ** 2 - 1j * w_b * tau1
        res = np.sum(alpha * (ns**2) / denom, axis=-1)
        return res.item() if b_shape == () else res
    if model == "glass3d":
        # Exact 1D-slab + semi-infinite substrate Fourier-Laplace transfer function:
        # <dT>(k, w) / B_2d = (1 / (D_s q_s^2)) * [1 - tanh(x) / (x * (1 + ratio * tanh(x)))]
        # where x = q_s L0 / 2, ratio = (k_s q_s) / (k_g q_g).
        # Normalize at k=w=0 with the low-k cutoff in the substrate only.
        def raw_glass(kk, ww):
            qs2 = kk**2 - 1j * ww / p.D_th
            qg2 = kk**2 - 1j * ww / p.D_th_sub + (np.pi / p.L_sub_eff) ** 2
            qs = np.sqrt(qs2 + 0j)
            qg = np.sqrt(qg2 + 0j)
            # enforce Re >= 0
            qs = np.where(qs.real < 0, -qs, qs)
            qg = np.where(qg.real < 0, -qg, qg)
            x = 0.5 * qs * p.L0
            # Stable small-x expansion for (1 - tanh(x)/(x*(1+r*tanh(x)))) / qs^2
            r = (p.k_th_solv * qs) / (p.k_th_sub * qg)
            small = np.abs(x) < 1e-2
            out = np.empty_like(x, dtype=np.complex128)
            xs = x[~small]
            rs = r[~small]
            qss = qs2[~small]
            th = np.tanh(xs)
            out[~small] = (1.0 - th / (xs * (1.0 + rs * th))) / (p.D_th * qss)
            # For small |x|: tanh(x) = x - x^3/3 + 2x^5/15
            # Let c = k_s L0 / (2 k_g q_g). Then r * tanh(x) = c * qs^2 * (1 - x^2/3 + ...)
            xm = x[small]
            qsm = qs2[small]
            qgm = qg[small]
            c = p.k_th_solv * p.L0 / (2.0 * p.k_th_sub * qgm)
            # numerator = 1 + r*tanh(x) - tanh(x)/x = c*qs^2*(1 - x^2/3) + x^2/3 - 2x^4/15
            # Note x^2/3 = (L0^2/12) * qs^2, so qs^2 cancels cleanly!
            num_over_qs2 = c * (1.0 - xm**2 / 3.0) + (p.L0**2 / 12.0) * (1.0 - 2.0 * xm**2 / 5.0)
            den = 1.0 + c * qsm * (1.0 - xm**2 / 3.0)
            out[small] = num_over_qs2 / (p.D_th * den)
            return out

        k_arr = np.asarray(k, dtype=np.complex128)
        w_arr = np.asarray(omega, dtype=np.complex128)
        raw0 = raw_glass(np.array(0.0 + 0j), np.array(0.0 + 0j))
        res = raw_glass(k_arr, w_arr) / raw0
        return res.item() if np.ndim(res) == 0 else res
    raise ValueError(f"Unknown thermal model: {model}")


def glass3d_tau_eff(p: CavityParams) -> float:
    """Effective static thermal time scale <dT>(0,0) / B_2d for the glass3d model (s)."""
    qg0 = math.pi / p.L_sub_eff
    c = p.k_th_solv * p.L0 / (2.0 * p.k_th_sub * qg0)
    return (c + p.L0**2 / 12.0) / p.D_th


def interaction_kernels(
    k: np.ndarray | float,
    omega: np.ndarray | complex,
    p: CavityParams,
    model: Literal["yukawa2d", "dirichlet3d", "glass3d", "local"] = "yukawa2d",
    n_max: int = 1601,
):
    """Return (U_R, U_I) in rad/s multiplying delta_n / n0."""
    F_th = thermal_kernel(k, omega, p, model=model, n_max=n_max)
    if p.gamma_R > 0.0:
        res_denom = p.gamma_R + p.D_M * k**2 - 1j * omega
        res_fac = p.kappa / res_denom
    else:
        res_fac = 0.0
    U_R = p.mu_K + p.mu_T * F_th * (1.0 - p.b_R * res_fac) - p.mu_R * res_fac
    U_I = -0.5 * p.Gamma_c * res_fac
    return U_R, U_I


def dispersion_residual(
    k: float,
    omega: complex,
    p: CavityParams,
    model: Literal["yukawa2d", "dirichlet3d", "glass3d", "local"] = "yukawa2d",
    v0_dot_k: float = 0.0,
    n_max: int = 1601,
) -> complex:
    """Exact determinant of the 2x2 Schur-complement BdG matrix."""
    eps = 0.5 * p.hbar_over_m * k**2
    U_R, U_I = interaction_kernels(k, omega, p, model=model, n_max=n_max)
    Wp = (1.0 + 1j * p.eta_KS) * omega - v0_dot_k
    Wm = (1.0 - 1j * p.eta_KS) * omega - v0_dot_k
    # det([[Wp - eps - (U_R+i U_I), -(U_R+i U_I)],
    #      [U_R - i U_I,             Wm + eps + (U_R-i U_I)]])
    return (Wp - eps) * (Wm + eps) - (U_R + 1j * U_I) * (Wm + eps) + (U_R - 1j * U_I) * (Wp - eps)


def eigenmatrix_yukawa2d(k: float, p: CavityParams, v0_dot_k: float = 0.0) -> np.ndarray:
    """
    Linear matrix with omega * x = M @ x for x = (u, v, dR, dT).
    u and v are relative photon amplitudes, u+v = delta_n / n0,
    dR = delta_n_R / n0, dT = g_T * delta_T / hbar (frequency).
    Omit decoupled degrees of freedom and combine local instantaneous terms.
    """
    eps = 0.5 * p.hbar_over_m * k**2
    muK = p.mu_K
    has_R = p.gamma_R > 0.0 and (p.Gamma_c != 0.0 or p.mu_R != 0.0 or p.b_R != 0.0)
    has_T = p.mu_T != 0.0 and p.tau_th > 0.0
    if p.mu_T != 0.0 and p.tau_th == 0.0:
        # Instantaneous nonlocal thermo-optic
        muK = muK + p.mu_T / (1.0 + (p.l_th * k) ** 2)

    # Generalized eigenvalue problem: A x = omega B x (handles eta_KS exactly!)
    idx = ["u", "v"]
    if has_R:
        idx.append("R")
    if has_T:
        idx.append("T")
    n = len(idx)
    A = np.zeros((n, n), dtype=np.complex128)
    B = np.eye(n, dtype=np.complex128)
    B[0, 0] = 1.0 + 1j * p.eta_KS
    B[1, 1] = 1.0 - 1j * p.eta_KS

    # (1+i eta) w u = (v0.k + eps + muK) u + muK v + (mu_R + i Gamma_c/2) dR + dT
    A[0, 0] = v0_dot_k + eps + muK
    A[0, 1] = muK
    # (1-i eta) w v = -muK u + (v0.k - eps - muK) v - (mu_R - i Gamma_c/2) dR - dT
    A[1, 0] = -muK
    A[1, 1] = v0_dot_k - eps - muK

    if has_R:
        iR = idx.index("R")
        A[0, iR] = p.mu_R + 0.5j * p.Gamma_c
        A[1, iR] = -(p.mu_R - 0.5j * p.Gamma_c)
        # (-i w + gR_k) dR = -kappa * (u + v) => w dR = -i kappa (u + v) - i gR_k dR
        gR_k = p.gamma_R + p.D_M * k**2
        A[iR, 0] = -1j * p.kappa
        A[iR, 1] = -1j * p.kappa
        A[iR, iR] = -1j * gR_k

    if has_T:
        iT = idx.index("T")
        A[0, iT] = 1.0
        A[1, iT] = -1.0
        # (-i w + gT_k) dT = (mu_T / tau_th) * [(u + v) + b_R * dR]
        gT_k = 1.0 / p.tau_th + p.D_th * k**2
        heat_coeff = p.mu_T / p.tau_th
        A[iT, 0] = 1j * heat_coeff
        A[iT, 1] = 1j * heat_coeff
        if has_R and p.b_R != 0.0:
            iR = idx.index("R")
            A[iT, iR] = 1j * heat_coeff * p.b_R
        A[iT, iT] = -1j * gT_k

    return np.linalg.solve(B, A)


def exact_modes_yukawa2d(k: float, p: CavityParams, v0_dot_k: float = 0.0) -> np.ndarray:
    """Return all eigenfrequencies omega(k) sorted by descending Im(omega)."""
    M = eigenmatrix_yukawa2d(k, p, v0_dot_k=v0_dot_k)
    eigs = np.linalg.eigvals(M)
    order = np.argsort(-eigs.imag)
    return eigs[order]


def eigenmatrix_dirichlet3d(
    k: float, p: CavityParams, n_modes_T: int = 25, v0_dot_k: float = 0.0
) -> np.ndarray:
    """Linear matrix for the specified set of odd heat modes."""
    ns, alpha = dirichlet_modes(p.q_long, n_max=2 * n_modes_T - 1)
    # Re-normalize truncated set so static sum = 1 (checked against n_max=1601)
    alpha = alpha / np.sum(alpha)
    tau1 = p.tau_th_dirichlet
    eps = 0.5 * p.hbar_over_m * k**2
    has_R = p.gamma_R > 0.0 and (p.Gamma_c != 0.0 or p.mu_R != 0.0 or p.b_R != 0.0)
    nT = len(ns)
    n = 2 + (1 if has_R else 0) + nT
    A = np.zeros((n, n), dtype=np.complex128)
    B = np.eye(n, dtype=np.complex128)
    B[0, 0] = 1.0 + 1j * p.eta_KS
    B[1, 1] = 1.0 - 1j * p.eta_KS

    A[0, 0] = v0_dot_k + eps + p.mu_K
    A[0, 1] = p.mu_K
    A[1, 0] = -p.mu_K
    A[1, 1] = v0_dot_k - eps - p.mu_K

    offset = 2
    if has_R:
        iR = 2
        offset = 3
        A[0, iR] = p.mu_R + 0.5j * p.Gamma_c
        A[1, iR] = -(p.mu_R - 0.5j * p.Gamma_c)
        gR_k = p.gamma_R + p.D_M * k**2
        A[iR, 0] = -1j * p.kappa
        A[iR, 1] = -1j * p.kappa
        A[iR, iR] = -1j * gR_k

    for j in range(nT):
        iT = offset + j
        A[0, iT] = 1.0
        A[1, iT] = -1.0
        gTj = (ns[j] ** 2 + (k * p.L0 / np.pi) ** 2) / tau1
        hc = p.mu_T * alpha[j] * (ns[j] ** 2) / tau1
        A[iT, 0] = 1j * hc
        A[iT, 1] = 1j * hc
        if has_R and p.b_R != 0.0:
            A[iT, 2] = 1j * hc * p.b_R
        A[iT, iT] = -1j * gTj

    return np.linalg.solve(B, A)


def exact_modes_dirichlet3d(
    k: float, p: CavityParams, n_modes_T: int = 25, v0_dot_k: float = 0.0
) -> np.ndarray:
    """All eigenfrequencies of the truncated Dirichlet model."""
    eigs = np.linalg.eigvals(eigenmatrix_dirichlet3d(k, p, n_modes_T, v0_dot_k))
    return eigs[np.argsort(-eigs.imag)]


def routh_hurwitz_cubic_margin(k: float, p: CavityParams) -> float:
    """
    Exact Routh-Hurwitz stability margin a2*a1 - a0 for the adiabatic-reservoir
    (gamma_R >> |omega|, Gamma_eff = Gamma_c*kappa/gamma_R, eta_KS = 0, mu_R = 0)
    retarded yukawa2d model with b_R = D_M = 0 and no flow. For k>0
    with positive cubic coefficients strict damping requires margin > 0.
    The finite-reservoir, finite-KS window is tested in stability_window.py.
    """
    eps = 0.5 * p.hbar_over_m * k**2
    g0 = 1.0 / p.tau_th
    gk = g0 + p.D_th * k**2
    Ge = p.Gamma_eff
    a2 = gk + Ge
    a1 = gk * Ge + eps * (eps + 2.0 * p.mu_K)
    a0 = eps * (gk * (eps + 2.0 * p.mu_K) + 2.0 * g0 * p.mu_T)
    return a2 * a1 - a0


def static_bogoliubov_freq(k: float, p: CavityParams, model: str = "yukawa2d") -> float:
    """Most optimistic static (non-retarded, lossless, no-reservoir) Bogoliubov frequency."""
    eps = 0.5 * p.hbar_over_m * k**2
    F0 = float(np.real(thermal_kernel(k, 0.0, p, model=model)))
    mu_eff = p.mu_K + p.mu_T * F0
    if eps + 2.0 * mu_eff < 0:
        return 0.0
    return math.sqrt(eps * (eps + 2.0 * mu_eff))


def landau_critical_velocity(
    p: CavityParams, model: str = "yukawa2d", k_min: float = 0.0
) -> tuple[float, float]:
    """Return (v_c, k_c) for the optimistic static lossless Bogoliubov dispersion."""
    k_lo = max(k_min, 1e-2 / max(p.xi if math.isfinite(p.xi) else p.L_box, 1e-6))
    k_hi = 100.0 / min(p.xi if math.isfinite(p.xi) else p.L_box, p.l_th if p.l_th > 0 else p.L_box)
    ks = np.geomspace(k_lo, k_hi, 4000)
    vs = np.array([static_bogoliubov_freq(k, p, model=model) / k for k in ks])
    idx = int(np.argmin(vs))
    return float(vs[idx]), float(ks[idx])


def make_parameter_sets() -> dict[str, CavityParams]:
    """
    Build model scenarios using scales from the cited papers. Densities and
    rate combinations are illustrative. See solution.md, Section 2.3.
      1. Busley et al. (Science 2022, arXiv:2112.12787) — box trap, R6G/EG, g_tilde <= 1e-6
      2. Klaers / Stein et al. (NJP 2019, arXiv:1906.06214) — harmonic cumulative, g_tilde = 1e-4
      3. Erglis et al. (PRL 2025, arXiv:2502.14986) — bath-driving, 570 nm, pulsed & CW
      4. Alaeian et al. (NJP 2017, arXiv:1710.01706) — methanol, L=2 um, q=9, Dirichlet mirrors
      5. Kerr-only baseline (Stein & Pelster 2021, arXiv:2109.11211) — g_tilde_K = 1e-8
    """
    # Bonn EG box trap (Busley et al. 2022)
    n_eg = 1.44
    lam_box = 583e-9
    q_box = 7
    L0_box = q_box * lam_box / (2.0 * n_eg)  # 1.417 um
    D_eg = 9.16e-8  # Stein 2019
    k_eg = 0.258  # W/(m K)
    Cv_eg = k_eg / D_eg
    beta_eg = -4.68e-4  # K^-1
    Gamma_abs_box = 2.0e10  # (50 ps)^-1 from Busley 2022 SI
    alpha_in_box = 0.05 * Gamma_abs_box / (C_LIGHT / n_eg)
    eta_KS_box = HBAR * Gamma_abs_box / (2.0 * K_B * T_ROOM)

    # Erglis et al. 2025 rates at n_bar = 9000, M = 4.4e9, M_e = 9e7
    B_em = 23.3e3
    B_abs = 492.0
    n_bar = 9000.0
    G_down = 244e6
    kappa_erg = 7.4e9
    M_tot = 4.4e9
    M_e = 9.0e7
    M_g = M_tot - M_e
    R_pump = (G_down * M_e + kappa_erg * n_bar) / M_g
    Gamma_c_erg = (B_em + B_abs) * n_bar
    gamma_R_erg = R_pump + G_down + Gamma_c_erg
    Gamma_abs_erg = B_abs * M_g
    eta_KS_erg = HBAR * Gamma_abs_erg / (2.0 * K_B * T_ROOM)
    alpha_in_erg = 0.05 * Gamma_abs_erg / (C_LIGHT / n_eg)

    # Alaeian 2017 Table 1 (methanol)
    n_me = 1.33
    L0_al = 2.0e-6
    q_al = 9
    lam_al = 2.0 * n_me * L0_al / q_al
    k_me = 0.168
    Cv_me = 1.9e6
    D_me = k_me / Cv_me
    beta_me = -4.8e-4
    alpha_in_al = 0.63

    # Box trap density: Busley reports N up to ~1e4 in 40-80 um box -> n0 ~ 2-10 um^-2;
    # we also evaluate high-density box/harmonic n0 = 100-1000 um^-2 as optimistic bound.
    params = {
        "busley2022_box_stein": CavityParams(
            name="Busley 2022 box (g=1e-6, tau=0.1s, n0=10 um^-2)",
            n_ref=n_eg,
            L0=L0_box,
            q_long=q_box,
            lam_c=lam_box,
            L_box=80e-6,
            n0_2d=10e12,
            kappa=3.33e9,
            gamma_R=gamma_R_erg,
            Gamma_c=Gamma_c_erg,
            D_th=D_eg,
            tau_th=0.1,
            k_th_solv=k_eg,
            Cv_solv=Cv_eg,
            beta_TO=beta_eg,
            alpha_in=alpha_in_box,
            duty_cycle=500e-9 / (1 / 30),
            g_tilde_override=1e-6,
            g_tilde_K=1e-8,
            eta_KS=eta_KS_box,
        ),
        "busley2022_box_dirichlet": CavityParams(
            name="Busley 2022 box (g=1e-6, Dirichlet tau=2.22us, n0=10 um^-2)",
            n_ref=n_eg,
            L0=L0_box,
            q_long=q_box,
            lam_c=lam_box,
            L_box=80e-6,
            n0_2d=10e12,
            kappa=3.33e9,
            gamma_R=gamma_R_erg,
            Gamma_c=Gamma_c_erg,
            D_th=D_eg,
            tau_th=L0_box**2 / (math.pi**2 * D_eg),
            k_th_solv=k_eg,
            Cv_solv=Cv_eg,
            beta_TO=beta_eg,
            alpha_in=alpha_in_box,
            duty_cycle=500e-9 / (1 / 30),
            g_tilde_override=1e-6,
            g_tilde_K=1e-8,
            eta_KS=eta_KS_box,
        ),
        "busley2022_high_n": CavityParams(
            name="Busley 2022 optimistic high-density (g=1e-6, Dirichlet, n0=1000 um^-2)",
            n_ref=n_eg,
            L0=L0_box,
            q_long=q_box,
            lam_c=lam_box,
            L_box=80e-6,
            n0_2d=1000e12,
            kappa=3.33e9,
            gamma_R=gamma_R_erg,
            Gamma_c=Gamma_c_erg,
            D_th=D_eg,
            tau_th=L0_box**2 / (math.pi**2 * D_eg),
            k_th_solv=k_eg,
            Cv_solv=Cv_eg,
            beta_TO=beta_eg,
            alpha_in=alpha_in_box,
            duty_cycle=1.0,
            g_tilde_override=1e-6,
            g_tilde_K=1e-8,
            eta_KS=eta_KS_box,
        ),
        "stein2019_harmonic": CavityParams(
            name="Stein 2019 harmonic (g=1e-4, tau=0.1s, n0=100 um^-2)",
            n_ref=n_eg,
            L0=1.5e-6,
            q_long=7,
            lam_c=583e-9,
            L_box=40e-6,
            n0_2d=100e12,
            kappa=3.33e9,
            gamma_R=gamma_R_erg,
            Gamma_c=Gamma_c_erg,
            D_th=D_eg,
            tau_th=0.1,
            k_th_solv=k_eg,
            Cv_solv=Cv_eg,
            beta_TO=beta_eg,
            alpha_in=alpha_in_box,
            duty_cycle=1.0 / 16000.0,
            g_tilde_override=1e-4,
            g_tilde_K=1e-8,
            eta_KS=eta_KS_box,
        ),
        "klaers2010_upper": CavityParams(
            name="Klaers 2010 upper (g=7e-4, tau=0.1s, n0=500 um^-2)",
            n_ref=n_eg,
            L0=1.5e-6,
            q_long=7,
            lam_c=583e-9,
            L_box=40e-6,
            n0_2d=500e12,
            kappa=3.33e9,
            gamma_R=gamma_R_erg,
            Gamma_c=Gamma_c_erg,
            D_th=D_eg,
            tau_th=0.1,
            k_th_solv=k_eg,
            Cv_solv=Cv_eg,
            beta_TO=beta_eg,
            alpha_in=alpha_in_box,
            duty_cycle=1.0 / 16000.0,
            g_tilde_override=7e-4,
            g_tilde_K=1e-8,
            eta_KS=eta_KS_box,
        ),
        "erglis2025_pulsed": CavityParams(
            name="Erglis 2025 (570nm, pulsed, n0=80 um^-2)",
            n_ref=n_eg,
            L0=7 * 570e-9 / (2 * n_eg),
            q_long=7,
            lam_c=570e-9,
            L_box=40e-6,
            n0_2d=80e12,
            kappa=kappa_erg,
            gamma_R=gamma_R_erg,
            Gamma_c=Gamma_c_erg,
            D_th=D_eg,
            tau_th=0.1,
            k_th_solv=k_eg,
            Cv_solv=Cv_eg,
            beta_TO=beta_eg,
            alpha_in=alpha_in_erg,
            duty_cycle=600e-9 / 20e-3,
            g_tilde_override=None,
            g_tilde_K=1e-8,
            eta_KS=eta_KS_erg,
        ),
        "erglis2025_cw_dirichlet": CavityParams(
            name="Erglis 2025 hypothetical CW + Dirichlet (570nm, n0=80 um^-2)",
            n_ref=n_eg,
            L0=7 * 570e-9 / (2 * n_eg),
            q_long=7,
            lam_c=570e-9,
            L_box=40e-6,
            n0_2d=80e12,
            kappa=kappa_erg,
            gamma_R=gamma_R_erg,
            Gamma_c=Gamma_c_erg,
            D_th=D_eg,
            tau_th=(7 * 570e-9 / (2 * n_eg)) ** 2 / (math.pi**2 * D_eg),
            k_th_solv=k_eg,
            Cv_solv=Cv_eg,
            beta_TO=beta_eg,
            alpha_in=alpha_in_erg,
            duty_cycle=1.0,
            g_tilde_override=None,
            g_tilde_K=1e-8,
            eta_KS=eta_KS_erg,
        ),
        "alaeian2017_cw_dirichlet": CavityParams(
            name="Alaeian 2017 Table 1 CW Dirichlet (methanol, L=2um, q=9, N=6e4)",
            n_ref=n_me,
            L0=L0_al,
            q_long=q_al,
            lam_c=lam_al,
            L_box=40e-6,
            n0_2d=6e4 / (math.pi * (6e-6) ** 2),
            kappa=0.0,
            gamma_R=0.0,
            Gamma_c=0.0,
            D_th=D_me,
            tau_th=L0_al**2 / (math.pi**2 * D_me),
            k_th_solv=k_me,
            Cv_solv=Cv_me,
            beta_TO=beta_me,
            alpha_in=alpha_in_al,
            duty_cycle=1.0,
            g_tilde_override=None,
            g_tilde_K=0.0,
            eta_KS=0.0,
        ),
        "kerr_only_busley": CavityParams(
            name="Kerr-only baseline (g_K=1e-8, n0=100 um^-2)",
            n_ref=n_eg,
            L0=L0_box,
            q_long=q_box,
            lam_c=lam_box,
            L_box=80e-6,
            n0_2d=100e12,
            kappa=3.33e9,
            gamma_R=gamma_R_erg,
            Gamma_c=Gamma_c_erg,
            D_th=D_eg,
            tau_th=1e-12,
            k_th_solv=k_eg,
            Cv_solv=Cv_eg,
            beta_TO=0.0,
            alpha_in=0.0,
            duty_cycle=1.0,
            g_tilde_override=0.0,
            g_tilde_K=1e-8,
            eta_KS=eta_KS_box,
        ),
    }
    return params


def run_limiting_case_tests() -> dict:
    """Verify exact analytical limits of the spectrum solver."""
    results = {}
    base = CavityParams(
        name="test",
        n_ref=1.44,
        L0=1.4e-6,
        q_long=7,
        lam_c=583e-9,
        L_box=80e-6,
        n0_2d=100e12,
        kappa=3e9,
        gamma_R=5e8,
        Gamma_c=2e8,
        D_th=9e-8,
        tau_th=1e-6,
        k_th_solv=0.25,
        Cv_solv=2.8e6,
        beta_TO=-4.7e-4,
        alpha_in=1.0,
        duty_cycle=1.0,
        g_tilde_override=1e-4,
    )
    k = 2.0e4

    # 1. Ideal Bose gas
    p1 = CavityParams(
        **{
            **asdict(base),
            "g_tilde_override": 0.0,
            "g_tilde_K": 0.0,
            "kappa": 0.0,
            "gamma_R": 0.0,
            "Gamma_c": 0.0,
            "eta_KS": 0.0,
        }
    )
    eps = 0.5 * p1.hbar_over_m * k**2
    e1 = np.sort(exact_modes_yukawa2d(k, p1).real)
    err1 = float(np.max(np.abs(e1 - np.array([-eps, eps]))) / eps)
    results["ideal_bose_gas_rel_err"] = err1

    # 2. Lossless instantaneous GP
    p2 = CavityParams(
        **{
            **asdict(base),
            "g_tilde_override": 0.0,
            "g_tilde_K": 1e-4,
            "kappa": 0.0,
            "gamma_R": 0.0,
            "Gamma_c": 0.0,
            "eta_KS": 0.0,
        }
    )
    w_gp = math.sqrt(eps * (eps + 2.0 * p2.mu_K))
    e2 = np.sort(exact_modes_yukawa2d(k, p2).real)
    err2 = float(np.max(np.abs(e2 - np.array([-w_gp, w_gp]))) / w_gp)
    results["lossless_instant_GP_rel_err"] = err2

    # 3. Lossless instantaneous nonlocal GP (Yukawa)
    p3 = CavityParams(
        **{
            **asdict(base),
            "g_tilde_override": 1e-4,
            "g_tilde_K": 0.0,
            "tau_th": 0.0,
            "D_th": 9e-8,
            "kappa": 0.0,
            "gamma_R": 0.0,
            "Gamma_c": 0.0,
        }
    )
    # Note: l_th = sqrt(D_th*tau_th) requires keeping l_th fixed via a separate test of dispersion_residual
    # Test tau_th -> 1e-20 with D_th scaled so D_th*tau_th = (10 um)^2
    l_fix = 10e-6
    tau_fast = 1e-18
    p3 = CavityParams(
        **{
            **asdict(base),
            "g_tilde_override": 1e-4,
            "g_tilde_K": 0.0,
            "tau_th": tau_fast,
            "D_th": l_fix**2 / tau_fast,
            "kappa": 0.0,
            "gamma_R": 0.0,
            "Gamma_c": 0.0,
            "eta_KS": 0.0,
        }
    )
    w_nl = math.sqrt(eps * (eps + 2.0 * p3.mu_T / (1.0 + (l_fix * k) ** 2)))
    e3 = exact_modes_yukawa2d(k, p3)
    # Two photonic modes are the ones with small |Im|
    phot3 = np.sort(e3[np.abs(e3.imag) < 1e14].real)
    err3 = float(np.max(np.abs(phot3 - np.array([-w_nl, w_nl]))) / w_nl)
    results["lossless_nonlocal_GP_rel_err"] = err3

    # 4. Non-retarded dissipative GP (Wouters-Carusotto 2007 fast-reservoir limit)
    Gamma_eff = 2e9
    gR_big = 1e14
    kappa_wc = 4e9
    Gamma_c_wc = Gamma_eff * gR_big / kappa_wc
    p4 = CavityParams(
        **{
            **asdict(base),
            "g_tilde_override": 0.0,
            "g_tilde_K": 1e-4,
            "kappa": kappa_wc,
            "gamma_R": gR_big,
            "Gamma_c": Gamma_c_wc,
            "eta_KS": 0.0,
        }
    )
    disc = eps * (eps + 2.0 * p4.mu_K) - 0.25 * Gamma_eff**2
    w_wc = -0.5j * Gamma_eff + np.array([np.sqrt(disc + 0j), -np.sqrt(disc + 0j)])
    e4 = exact_modes_yukawa2d(k, p4)
    phot4 = e4[e4.imag > -1e12]
    # match sorted
    err4 = float(max(min(abs(a - b) for b in w_wc) for a in phot4) / abs(w_wc[0]))
    results["wouters_carusotto_fast_res_rel_err"] = err4

    # 5. Diffusive Goldstone mode check at low k in Wouters-Carusotto
    k_low = 1e2
    D_phase = p4.hbar_over_m * p4.mu_K / Gamma_eff
    e4_low = exact_modes_yukawa2d(k_low, p4)
    gold = e4_low[np.argmax(e4_low.imag)]
    err5 = float(abs(gold - (-1j * D_phase * k_low**2)) / (D_phase * k_low**2))
    results["wouters_carusotto_goldstone_diff_rel_err"] = err5

    # 6. Pitaevskii dGPE analytic formula
    eta = 0.05
    p6 = CavityParams(
        **{
            **asdict(base),
            "g_tilde_override": 0.0,
            "g_tilde_K": 1e-4,
            "kappa": 0.0,
            "gamma_R": 0.0,
            "Gamma_c": 0.0,
            "eta_KS": eta,
        }
    )
    muK = p6.mu_K
    w_pit = (
        -1j * eta * (eps + muK)
        + np.array([1.0, -1.0]) * np.sqrt(eps * (eps + 2 * muK) - eta**2 * muK**2 + 0j)
    ) / (1 + eta**2)
    e6 = exact_modes_yukawa2d(k, p6)
    err6 = float(max(min(abs(a - b) for b in w_pit) for a in e6) / abs(w_pit[0]))
    results["pitaevskii_dGPE_rel_err"] = err6

    # 7. Growth in the lossless single-pole model, without KS damping
    p7 = CavityParams(
        **{
            **asdict(base),
            "g_tilde_override": 1e-4,
            "g_tilde_K": 1e-3,
            "kappa": 0.0,
            "gamma_R": 0.0,
            "Gamma_c": 0.0,
            "eta_KS": 0.0,
        }
    )
    e7 = exact_modes_yukawa2d(k, p7)
    rh7 = routh_hurwitz_cubic_margin(k, p7)
    # Compare the sign of the mode growth with the cubic margin.
    results["retarded_lossless_max_Im_omega"] = float(np.max(e7.imag))
    results["retarded_lossless_RH_margin"] = float(rh7)
    results["retarded_lossless_unstable_confirmed"] = bool(np.max(e7.imag) > 0 and rh7 < 0)

    # 8. Erglis et al. 2025 k=0 collective resonance (with kappa_sp = B_em * M_e / n_bar)
    B_em, B_abs, n_bar, G_down, kappa_erg, M_tot, M_e = 23.3e3, 492.0, 9000.0, 244e6, 7.4e9, 4.4e9, 9.0e7
    Om0_sq = (B_em * (n_bar + 1) + B_abs * n_bar) * kappa_erg + B_em * M_e * G_down / n_bar
    Gam = B_em * (n_bar + 1) + B_abs * n_bar + B_em * M_e / n_bar + G_down
    results["erglis2025_Omega0_MHz"] = float(math.sqrt(Om0_sq) / (2 * math.pi * 1e6))
    results["erglis2025_Gamma_MHz"] = float(Gam / (2 * math.pi * 1e6))
    # Separately compare the k=0 photon-dye matrix and its own quadratic.
    Gamma_c_erg = (B_em + B_abs) * n_bar
    R_pump = (G_down * M_e + kappa_erg * n_bar) / (M_tot - M_e)
    gamma_R_erg = R_pump + G_down + Gamma_c_erg
    p8 = CavityParams(
        **{
            **asdict(base),
            "g_tilde_override": 0.0,
            "g_tilde_K": 0.0,
            "kappa": kappa_erg,
            "gamma_R": gamma_R_erg,
            "Gamma_c": Gamma_c_erg,
            "eta_KS": 0.0,
        }
    )
    e8 = exact_modes_yukawa2d(0.0, p8)
    # Non-zero modes satisfy w^2 + i*gamma_R*w - Gamma_c*kappa = 0
    w8_ana = -0.5j * gamma_R_erg + np.array([1.0, -1.0]) * np.sqrt(
        Gamma_c_erg * kappa_erg - 0.25 * gamma_R_erg**2 + 0j
    )
    e8_nz = e8[np.abs(e8) > 1.0]
    err8 = float(max(min(abs(a - b) for b in w8_ana) for a in e8_nz) / abs(w8_ana[0]))
    results["erglis2025_WC_k0_rel_err"] = err8

    # 9. Cross-check dirichlet3d matrix eigenvalues vs dispersion_residual AND convergence in n_modes_T
    p9 = make_parameter_sets()["alaeian2017_cw_dirichlet"]
    k9 = 1e5
    conv_d3 = {}
    for nM in [10, 25, 50, 100]:
        em = exact_modes_dirichlet3d(k9, p9, n_modes_T=nM)
        # Photonic growing mode (Im > 0)
        gp = em[np.argmax(em.imag)]
        res = abs(dispersion_residual(k9, gp, p9, model="dirichlet3d", n_max=2 * nM - 1)) / (
            abs(gp) ** 2 + 1.0
        )
        conv_d3[str(nM)] = {"omega_re": float(gp.real), "omega_im": float(gp.imag), "rel_det_res": float(res)}
    results["dirichlet3d_mode_convergence"] = conv_d3

    # 10. Cross-check Alaeian 2017 Eq. (18) (\label{delayed, non-local dispersion}) missing D_th at k = 1e5 m^-1, N_BEC = 6e4
    # In Alaeian 2017 Eq. (18), they put (n*pi/L)^2 - i*Omega instead of (n*pi/L)^2 - i*Omega/D_th
    eps9 = 0.5 * p9.hbar_over_m * k9**2
    w_est = math.sqrt(eps9 * (eps9 + 2 * p9.mu_T))
    # True corrected ratio |F_NLD(k9, w_est)| / |F_NL(k9, 0)|
    F_true = thermal_kernel(k9, w_est, p9, model="dirichlet3d", n_max=401)
    F_stat = thermal_kernel(k9, 0.0, p9, model="dirichlet3d", n_max=401)
    # Buggy Alaeian kernel (tau1_buggy = L0^2 / pi^2, missing 1/D_th)
    p9_bug = CavityParams(**{**asdict(p9), "D_th": 1.0})
    F_bug = thermal_kernel(k9, w_est, p9_bug, model="dirichlet3d", n_max=401)
    results["alaeian2017_k1e5_comparison"] = {
        "k_m_inv": k9,
        "w_static_rad_s": w_est,
        "abs_F_static": float(abs(F_stat)),
        "abs_F_corrected_NLD": float(abs(F_true)),
        "abs_F_buggy_missing_D": float(abs(F_bug)),
        "suppression_factor_true": float(abs(F_true) / abs(F_stat)),
        "suppression_factor_buggy": float(abs(F_bug) / abs(F_stat)),
        "D_th_m2_s": p9.D_th,
        "missing_factor_inv_D": float(1.0 / p9.D_th),
    }

    # 11. Glass kernel series matching and the infinite-conductivity static slab limit.
    p11_base = make_parameter_sets()["busley2022_box_stein"]
    p11_bigk = CavityParams(**{**asdict(p11_base), "k_th_sub": 1e12, "D_th_sub": 1e6})
    tau_g_bigk = glass3d_tau_eff(p11_bigk)
    tau_dir_slab = p11_bigk.L0**2 / (12.0 * p11_bigk.D_th)
    results["glass3d_to_dirichlet_slab_rel_err"] = float(abs(tau_g_bigk - tau_dir_slab) / tau_dir_slab)
    # At k=0, |x| = (L0/2)*sqrt(omega/D). Take nearby frequencies
    # just below and above the |x|=0.01 series switch. A percent-scale
    # frequency change would measure the physical slope at the same time.
    w_edge = p11_base.D_th * (0.02 / p11_base.L0) ** 2
    w_edge_lo, w_edge_hi = w_edge * (1 - 1.0e-12), w_edge * (1 + 1.0e-12)
    results["glass3d_patch_frequencies_s_inv"] = [w_edge_lo, w_edge_hi]
    Flo = thermal_kernel(0.0, w_edge_lo, p11_base, model="glass3d")
    Fhi = thermal_kernel(0.0, w_edge_hi, p11_base, model="glass3d")
    results["glass3d_patch_rel_jump"] = float(abs(Fhi - Flo) / abs(Flo))

    # 12. Compare a single-pole eigenmatrix with the reduced dispersion determinant.
    p12 = make_parameter_sets()["busley2022_box_dirichlet"]
    e12 = exact_modes_yukawa2d(1e5, p12)
    max_det_res = 0.0
    for w in e12:
        r = abs(dispersion_residual(1e5, w, p12, model="yukawa2d"))
        scale = max(abs(w) ** 2, (0.5 * p12.hbar_over_m * 1e10) ** 2, 1.0)
        max_det_res = max(max_det_res, r / scale)
    results["matrix_vs_det_max_rel_res"] = float(max_det_res)

    return results


def photonic_eigenmode(
    k: float, p: CavityParams, model: str = "yukawa2d", v0_dot_k: float = 0.0, n_modes_T: int = 25
) -> complex | None:
    """
    Return the positive-Re (or, if all Re<=0, slowest) eigenfrequency of a
    photonic branch selected by largest photonic eigenvector weight |u|^2 + |v|^2.
    This weight is a heuristic. finite_band_check tests all branches directly.
    """
    if model == "yukawa2d":
        M = eigenmatrix_yukawa2d(k, p, v0_dot_k=v0_dot_k)
        vals, vecs = np.linalg.eig(M)
    elif model == "dirichlet3d":
        vals, vecs = np.linalg.eig(eigenmatrix_dirichlet3d(k, p, n_modes_T, v0_dot_k))
    else:
        raise ValueError(model)

    # Normalize photonic weight w_ph = (|u|^2 + |v|^2) / sum(|x_i|^2)
    ph_w = np.abs(vecs[0, :]) ** 2 + np.abs(vecs[1, :]) ** 2
    # Prefer positive real part (above floating-point noise) with substantial photonic weight
    pos_idx = np.where(vals.real > 1e-6 * max(float(np.max(np.abs(vals))), 1.0))[0]
    if len(pos_idx) > 0:
        best = pos_idx[int(np.argmax(ph_w[pos_idx]))]
        return complex(vals[best])
    best = int(np.argmax(ph_w))
    return complex(vals[best])


def finite_band_check(p: CavityParams, model: str, n_k: int = 257, n_modes_T: int = 25) -> dict:
    """Branch-independent test on a closed, logarithmically sampled k band.

    A mode with Re omega > 1.25 eps is necessary under the acoustic diagnostic
    used here. Inspect *all* eigenvalues first, including purely damped modes.
    This avoids any dependence of a negative finding on eigenvector scaling.
    """
    ks = np.geomspace(p.k_min_box, 2.9e6, n_k)
    if model == "dirichlet3d":
        eigs = np.array([exact_modes_dirichlet3d(float(k), p, n_modes_T=n_modes_T) for k in ks])
    elif model == "yukawa2d":
        eigs = np.array([exact_modes_yukawa2d(float(k), p) for k in ks])
    else:
        raise ValueError(model)
    eps = 0.5 * p.hbar_over_m * ks**2
    projected = np.max(eigs.real, axis=1) / eps
    growth = np.max(eigs.imag, axis=1)
    j, peak = int(np.argmax(projected)), int(np.argmax(growth))
    return {
        "n_k": n_k,
        "k_min_m_inv": float(ks[0]),
        "k_max_m_inv": float(ks[-1]),
        "n_modes_T": n_modes_T if model == "dirichlet3d" else int(p.mu_T != 0 and p.tau_th > 0),
        "n_eigenvalues": int(eigs.size),
        "max_Re_over_eps": float(projected[j]),
        "k_at_max_Re_over_eps_m_inv": float(ks[j]),
        "modes_Re_above_1p25_eps": int(np.sum(eigs.real > 1.25 * eps[:, None])),
        "max_Im_s_inv": float(growth[peak]),
        "k_at_max_Im_m_inv": float(ks[peak]),
    }


def characterize_parameter_set(p: CavityParams, model: str = "yukawa2d") -> dict:
    """Compute all characteristic scales, stability, and acoustic/superfluid metrics."""
    k_box = p.k_min_box
    eps_box = 0.5 * p.hbar_over_m * k_box**2
    ks = np.geomspace(1e0, 1e7, 400)

    max_im_all = -np.inf
    max_im_box = -np.inf
    max_Q_sound_box = 0.0
    best_sound_info = None
    max_rel_shift_box = 0.0
    shift_at_kbox = 0.0

    # Helper to extract the main positive-Re photonic branch at wavevector k by photonic weight
    def ph_mode(kk: float, pp: CavityParams) -> complex | None:
        return photonic_eigenmode(kk, pp, model=model, n_modes_T=25)

    p_zero = CavityParams(**{**asdict(p), "g_tilde_override": 0.0, "g_tilde_K": 0.0, "mu_R": 0.0})

    # Collect spectrum on grid
    for k in ks:
        if model == "yukawa2d":
            eigs = exact_modes_yukawa2d(k, p)
        elif model == "dirichlet3d":
            eigs = exact_modes_dirichlet3d(k, p, n_modes_T=25)
        else:
            raise ValueError(model)
        max_im_all = max(max_im_all, float(np.max(eigs.imag)))
        if k >= k_box:
            max_im_box = max(max_im_box, float(np.max(eigs.imag)))
            eps_k = 0.5 * p.hbar_over_m * k**2
            w_ph = ph_mode(float(k), p)
            w_0 = ph_mode(float(k), p_zero)
            if w_ph is not None and w_ph.real > 0:
                rel_shift = abs(w_ph.real - eps_k) / eps_k
                max_rel_shift_box = max(max_rel_shift_box, float(rel_shift))
                w0_re = w_0.real if (w_0 is not None and w_0.real > 0) else eps_k
                shift_g0 = abs(w_ph.real - w0_re) / max(w0_re, eps_k)
                Q = w_ph.real / (2.0 * abs(w_ph.imag)) if abs(w_ph.imag) > 0 else math.inf
                # Sound-like check: >25% shift from free & g=0, underdamped Q > 0.5, acoustic slope
                if (
                    w_ph.real > 1.25 * eps_k
                    and shift_g0 >= 0.25
                    and Q > max(0.5, max_Q_sound_box)
                    and w_ph.imag <= 0
                ):
                    w_ph_p = ph_mode(float(k * 1.03), p)
                    if w_ph_p is not None and w_ph_p.real > 0:
                        slope = (math.log(w_ph_p.real) - math.log(w_ph.real)) / math.log(1.03)
                        if abs(slope - 1.0) < 0.25:
                            max_Q_sound_box = float(Q)
                            best_sound_info = {
                                "k": float(k),
                                "omega_re": float(w_ph.real),
                                "omega_im": float(w_ph.imag),
                                "eps_k": float(eps_k),
                                "rel_shift": float(rel_shift),
                                "Q": float(Q),
                                "slope": float(slope),
                            }

    # Shift at k_box directly
    w_kb = ph_mode(k_box, p)
    if w_kb is not None and w_kb.real > 0:
        shift_at_kbox = float(abs(w_kb.real - eps_box) / eps_box)
        w_kb_re, w_kb_im = float(w_kb.real), float(w_kb.imag)
    else:
        e_kb = (
            exact_modes_yukawa2d(k_box, p)
            if model == "yukawa2d"
            else exact_modes_dirichlet3d(k_box, p, n_modes_T=25)
        )
        w_kb_re, w_kb_im = 0.0, float(np.max(e_kb.imag))

    v_c_static, k_c_static = landau_critical_velocity(p, model=model, k_min=k_box)
    tau_eff = p.tau_th if model == "yukawa2d" else p.tau_th_dirichlet
    gamma_th0 = 1.0 / tau_eff if tau_eff > 0 else math.inf
    k_ret = gamma_th0 / p.c_s if p.c_s > 0 else math.inf
    v_th = p.l_th / tau_eff if (tau_eff > 0 and p.tau_th > 0) else math.inf

    # Check if linear sound exists even in bulk (k > 0) with model's retardation:
    # Requires (i) stable (Im<=0), (ii) underdamped (Q > 0.5),
    # (iii) genuinely interaction-shifted relative to BOTH free eps_k and g=0 baseline (>25%),
    # (iv) locally linear acoustic slope |d ln Re(w) / d ln k - 1| < 0.25.
    has_retarded_sound_bulk = False
    if p.c_s > 0 and math.isfinite(k_ret) and p.xi < math.inf:
        k_check_hi = min(k_ret, 1.0 / p.xi)
        if k_check_hi > 1e-2:
            k_test = np.geomspace(max(k_check_hi * 1e-3, 1e-3), k_check_hi, 30)
            for kt in k_test:
                wt = ph_mode(float(kt), p)
                w0 = ph_mode(float(kt), p_zero)
                wt_p = ph_mode(float(kt * 1.02), p)
                if wt is None or wt_p is None or wt.imag > 0 or wt.real <= 0 or wt_p.real <= 0:
                    continue
                eps_t = 0.5 * p.hbar_over_m * kt**2
                w0_re = w0.real if w0 is not None else eps_t
                Qt = wt.real / (2.0 * abs(wt.imag)) if abs(wt.imag) > 0 else math.inf
                slope = (math.log(wt_p.real) - math.log(wt.real)) / math.log(1.02)
                shift_eps = abs(wt.real - eps_t) / eps_t
                shift_g0 = abs(wt.real - w0_re) / max(w0_re, eps_t)
                if shift_eps > 0.25 and shift_g0 > 0.25 and abs(slope - 1.0) < 0.25 and Qt > 0.5:
                    has_retarded_sound_bulk = True
                    break

    # Mean free path at static sound speed (if Gamma_abs approximated via eta_KS)
    Gamma_abs_est = 2.0 * K_B * T_ROOM * p.eta_KS / HBAR if p.eta_KS > 0 else 0.0
    l_mfp = p.c_s / Gamma_abs_est if Gamma_abs_est > 0 else math.inf

    return {
        "name": p.name,
        "model": model,
        "m_eff_kg": p.m_eff,
        "hbar_over_m": p.hbar_over_m,
        "g_tilde_T": p.g_tilde_T,
        "g_tilde_K": p.g_tilde_K,
        "n0_um2": p.n0_2d * 1e-12,
        "L_box_um": p.L_box * 1e6,
        "mu_T_rad_s": p.mu_T,
        "mu_K_rad_s": p.mu_K,
        "kappa_s_inv": p.kappa,
        "gamma_R_s_inv": p.gamma_R,
        "Gamma_c_s_inv": p.Gamma_c,
        "Gamma_eff_s_inv": p.Gamma_eff,
        "eta_KS": p.eta_KS,
        "tau_th_s": tau_eff,
        "gamma_th0_s_inv": gamma_th0,
        "l_th_um": p.l_th * 1e6 if model == "yukawa2d" else (p.L0 / math.pi) * 1e6,
        "c_s_m_s": p.c_s,
        "xi_um": p.xi * 1e6 if math.isfinite(p.xi) else None,
        "xi_over_Lbox": p.xi / p.L_box if math.isfinite(p.xi) else None,
        "k_ret_m_inv": k_ret if math.isfinite(k_ret) else None,
        "lambda_ret_m": (2.0 * math.pi / k_ret) if (k_ret > 0 and math.isfinite(k_ret)) else None,
        "v_th_m_s": v_th if math.isfinite(v_th) else None,
        "v_th_over_cs": (v_th / p.c_s) if (p.c_s > 0 and math.isfinite(v_th)) else None,
        "v_c_static_m_s": v_c_static,
        "k_c_static_m_inv": k_c_static,
        "eps_kbox_rad_s": eps_box,
        "omega_ph_kbox_re": w_kb_re,
        "omega_ph_kbox_im": w_kb_im,
        "rel_shift_at_kbox": shift_at_kbox,
        "max_rel_shift_box": max_rel_shift_box,
        "max_Im_omega_all_k": max_im_all,
        "max_Im_omega_box_k": max_im_box,
        "dynamically_stable_box": bool(max_im_box <= 1e-6),
        "dynamically_stable_all_k": bool(max_im_all <= 1e-6),
        "max_Q_sound_box": max_Q_sound_box,
        "best_sound_mode_box": best_sound_info,
        "has_retarded_sound_bulk": has_retarded_sound_bulk,
        "dT_ss_2d_K": p.dT_ss_2d,
        "l_mfp_um": l_mfp * 1e6 if math.isfinite(l_mfp) else None,
        "l_mfp_over_xi": (l_mfp / p.xi) if (math.isfinite(l_mfp) and math.isfinite(p.xi)) else None,
    }


def main():
    out_dir = Path(__file__).resolve().parent
    tests = run_limiting_case_tests()
    print("=== LIMITING CASE & SELF-CONSISTENCY TESTS ===")
    for k, v in tests.items():
        print(f"  {k}: {v}")

    psets = make_parameter_sets()
    model_map = {
        k: ("dirichlet3d" if ("dirichlet" in k or k == "busley2022_high_n") else "yukawa2d") for k in psets
    }
    summaries = {}
    print("\n=== REALISTIC PARAMETER SETS ===")
    for key, p in psets.items():
        model = model_map[key]
        info = characterize_parameter_set(p, model=model)
        info["finite_band"] = finite_band_check(p, model)
        info["coarse_band"] = finite_band_check(p, model, n_k=129, n_modes_T=15)
        if model == "dirichlet3d":
            info["tau_dirichlet_exact_G0_over_D_s"] = float(g0_dirichlet_factor(p.q_long) * p.L0**2 / p.D_th)
        summaries[key] = info
        print(f"\n[{key}] {p.name}")
        print(
            f"  g_tilde_T={info['g_tilde_T']:.3e}, mu_T={info['mu_T_rad_s']:.3e} s^-1, kappa={p.kappa:.2e}, Gamma_eff={p.Gamma_eff:.2e}"
        )
        print(
            f"  tau_th={info['tau_th_s']:.3e} s, l_th={info['l_th_um']:.2f} um, xi={info['xi_um']} um (xi/L={info['xi_over_Lbox']})"
        )
        print(
            f"  c_s={info['c_s_m_s']:.3e} m/s, v_th={info['v_th_m_s']} m/s (v_th/c_s={info['v_th_over_cs']})"
        )
        print(
            f"  lambda_ret={info['lambda_ret_m']} m, rel_shift(k_box)={info['rel_shift_at_kbox']:.3e}, max_rel_shift(box)={info['max_rel_shift_box']:.3e}"
        )
        print(
            f"  stable_all={info['dynamically_stable_all_k']} (max Im={info['max_Im_omega_all_k']:.3e}), stable_box={info['dynamically_stable_box']} (max Im={info['max_Im_omega_box_k']:.3e})"
        )
        print(
            f"  max_Q_sound_box={info['max_Q_sound_box']:.3f}, retarded_sound_bulk={info['has_retarded_sound_bulk']}, dT_ss={info['dT_ss_2d_K']:.3e} K"
        )

    # Also test glass3d for busley2022_box_stein and erglis2025_pulsed static vs dynamic shift at k_box
    glass_checks = {}
    for key in ["busley2022_box_stein", "stein2019_harmonic", "erglis2025_cw_dirichlet"]:
        p = psets[key]
        k_box = p.k_min_box
        eps_b = 0.5 * p.hbar_over_m * k_box**2
        F_stat_g = thermal_kernel(k_box, 0.0, p, model="glass3d")
        F_dyn_g = thermal_kernel(k_box, eps_b, p, model="glass3d")
        tau_g = glass3d_tau_eff(p)
        glass_checks[key] = {
            "tau_glass_eff_s": float(tau_g),
            "abs_F_static_kbox": float(abs(F_stat_g)),
            "abs_F_dynamic_kbox": float(abs(F_dyn_g)),
            "dynamic_suppression_at_eps_kbox": float(abs(F_dyn_g) / max(abs(F_stat_g), 1e-300)),
        }
    print("\n=== 3D SEMI-INFINITE GLASS SUBSTRATE CHECK ===")
    for k, v in glass_checks.items():
        print(f"  {k}: {v}")

    # Test b_R > 0 sensitivity (non-radiative excited-molecule decay heating) on dirichlet3d.
    # Note: static k=0 kernel factor is (1 - b_R * kappa / gamma_R), where kappa/gamma_R = 15.97
    # for erglis2025_cw_dirichlet; physical spontaneous-decay ratio is b_R_phys ~ Gamma_down/Gamma_abs = 1.15e-4.
    p_br = make_parameter_sets()["erglis2025_cw_dirichlet"]
    bR_phys = 244e6 / (492.0 * (4.4e9 - 9.0e7))
    bR_checks = {}
    for bR in [0.0, bR_phys, 0.033, 0.5, 1.0]:
        pt = CavityParams(**{**asdict(p_br), "b_R": bR})
        ks_t = np.geomspace(pt.k_min_box, 1e6, 200)
        max_im = max(float(np.max(exact_modes_dirichlet3d(float(kt), pt, n_modes_T=15).imag)) for kt in ks_t)
        bR_checks[f"bR_{bR:.4g}"] = {
            "static_k0_factor": float(1.0 - bR * p_br.kappa / p_br.gamma_R),
            "max_Im_omega_box": max_im,
            "stable": bool(max_im <= 1e-6),
        }
    print("\n=== b_R (EXCITED-MOLECULE HEATING) SENSITIVITY (dirichlet3d) ===")
    print(" ", bR_checks)

    # Test mu_R > 0 sensitivity (direct dye-reservoir blueshift)
    muR_checks = {}
    for muR_frac in [0.0, 0.1, 1.0]:
        pt = CavityParams(
            **{
                **asdict(psets["busley2022_box_dirichlet"]),
                "mu_R": muR_frac * psets["busley2022_box_dirichlet"].mu_T,
            }
        )
        ks_t = np.geomspace(pt.k_min_box, 1e6, 200)
        max_im = max(float(np.max(exact_modes_dirichlet3d(float(kt), pt, n_modes_T=15).imag)) for kt in ks_t)
        muR_checks[f"muR_ratio_{muR_frac}"] = {"max_Im_omega_box": max_im, "stable": bool(max_im <= 1e-6)}
    print("\n=== mu_R (RESERVOIR BLUESHIFT) SENSITIVITY ===")
    print(" ", muR_checks)

    out = {
        "grid_note": (
            "Section 4 uses finite_band, sampled on [pi/L, 2.9e6] per m. "
            "Outside finite_band and coarse_band, the legacy survey uses 400 log-spaced k "
            "from 1 to 1e7 per m, filtered at pi/L for box flags. The stability flags "
            "are sample tests, and max_Q_sound_box is zero for an empty selection. "
            "The v_c_static fields refer to a hypothetical lossless static dispersion."
        ),
        "limiting_case_tests": tests,
        "parameter_sets": summaries,
        "glass3d_checks": glass_checks,
        "bR_sensitivity": bR_checks,
        "muR_sensitivity": muR_checks,
    }
    (out_dir / "spectrum_results.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    print(f"\nSaved {out_dir / 'spectrum_results.json'}")


if __name__ == "__main__":
    main()

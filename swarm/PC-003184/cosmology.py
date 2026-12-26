#!/usr/bin/env python3
"""
Standard-Model thermodynamics and flat Lambda-CDM background cosmology for
cosmic-string SGWB calculations, plus the exact LISA AA/EE TDI PLS curve.

Sources (all opened directly):
  - SM g_*rho(T), g_*s(T): Saikawa & Shirai (2018), arXiv:1803.01038v2, App. C
    (Eqs. C.1-C.9 and Table 1).
  - Cosmological parameters: Planck 2018 flat Lambda-CDM as used in
    Dimitriou, Figueroa, Simakachorn & Zaldivar (2026), arXiv:2508.05395v2.
  - LISA noise & PLS curve: arXiv:2508.05395v2, Eqs. (D.1)-(D.5) and (5.6).
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from scipy.integrate import cumulative_trapezoid

# Physical constants (CODATA / PDG exact values)
C_LIGHT = 2.99792458e8          # m / s
MPC_IN_M = 3.085677581491367e22 # m
HBAR_GEV_S = 6.582119569e-25    # GeV * s
K_B_GEV_K = 8.617333262e-14     # GeV / K
M_PLANCK_RED_GEV = 2.435e18     # GeV (matches arXiv:2408.02364 Sec. IV)
M_PLANCK_GEV = math.sqrt(8.0 * math.pi) * M_PLANCK_RED_GEV
YR_S = 365.25 * 86400.0

# Planck 2018 flat Lambda-CDM defaults
H_LITTLE = 0.674
H0_HZ = 100.0 * H_LITTLE * 1.0e3 / MPC_IN_M  # 2.18418e-18 Hz
T0_K = 2.7255
T0_GEV = T0_K * K_B_GEV_K
OMEGA_M0 = 0.308
OMEGA_DE0 = 0.692
OMEGA_R0_H2 = 4.183e-5          # photons + 3 neutrinos (N_eff = 3.046)
OMEGA_R0 = OMEGA_R0_H2 / (H_LITTLE**2)

# ---------------------------------------------------------------------------
# Saikawa & Shirai (2018) arXiv:1803.01038v2 Appendix C Table 1 & Eqs. (C.1)-(C.9)
# ---------------------------------------------------------------------------
_SS_A = np.array([
    1.0, 1.11724e0, 3.12672e-1, -4.68049e-2, -2.65004e-2, -1.19760e-3,
    1.82812e-4, 1.36436e-4, 8.55051e-5, 1.22840e-5, 3.82259e-7, -6.87035e-9,
])
_SS_B = np.array([
    1.43382e-2, 1.37559e-2, 2.92108e-3, -5.38533e-4, -1.62496e-4, -2.87906e-5,
    -3.84278e-6, 2.78776e-6, 7.40342e-7, 1.17210e-7, 3.72499e-9, -6.74107e-11,
])
_SS_C = np.array([
    1.0, 6.07869e-1, -1.54485e-1, -2.24034e-1, -2.82147e-2, 2.90620e-2,
    6.86778e-3, -1.00005e-3, -1.69104e-4, 1.06301e-5, 1.69528e-6, -9.33311e-8,
])
_SS_D = np.array([
    7.07388e1, 9.18011e1, 3.31892e1, -1.39779e0, -1.52558e0, -1.97857e-2,
    -1.60146e-1, 8.22615e-5, 2.02651e-2, -1.82134e-5, 7.83943e-5, 7.13518e-5,
])


def _horner(coeffs: np.ndarray, t: np.ndarray) -> np.ndarray:
    out = np.zeros_like(t, dtype=float)
    for c in coeffs[::-1]:
        out = out * t + c
    return out


def _f_rho(x: np.ndarray) -> np.ndarray:
    return np.exp(-1.04855 * x) * (1.0 + 1.03757 * x + 0.508630 * x**2 + 0.0893988 * x**3)


def _b_rho(x: np.ndarray) -> np.ndarray:
    return np.exp(-1.03149 * x) * (1.0 + 1.03317 * x + 0.398264 * x**2 + 0.0648056 * x**3)


def _f_s(x: np.ndarray) -> np.ndarray:
    return np.exp(-1.04190 * x) * (1.0 + 1.03400 * x + 0.456426 * x**2 + 0.0595248 * x**3)


def _b_s(x: np.ndarray) -> np.ndarray:
    return np.exp(-1.03365 * x) * (1.0 + 1.03397 * x + 0.342548 * x**2 + 0.0506182 * x**3)


def _S_fit(x: np.ndarray) -> np.ndarray:
    return 1.0 + 1.75 * np.exp(-1.0419 * x) * (1.0 + 1.034 * x + 0.456426 * x**2 + 0.0595249 * x**3)


def sm_gstar(T_gev: np.ndarray | float) -> tuple[np.ndarray, np.ndarray]:
    """Return (g_*rho(T), g_*s(T)) from Saikawa & Shirai (2018) App. C."""
    T = np.asarray(T_gev, dtype=float)
    scalar = (T.ndim == 0)
    T = np.atleast_1d(T)
    T_clamped = np.clip(T, 1.0e-15, 1.0e16)

    g_rho = np.empty_like(T_clamped)
    g_s = np.empty_like(T_clamped)

    hi = T_clamped >= 0.12
    if np.any(hi):
        lt = np.log(T_clamped[hi])
        gr = _horner(_SS_A, lt) / _horner(_SS_B, lt)
        ratio = 1.0 + _horner(_SS_C, lt) / _horner(_SS_D, lt)
        g_rho[hi] = gr
        g_s[hi] = gr / ratio

    lo = ~hi
    if np.any(lo):
        Tl = T_clamped[lo]
        me, mmu, mpi0, mpip = 511e-6, 0.1056, 0.135, 0.140
        m1, m2, m3, m4 = 0.5, 0.77, 1.2, 2.0
        # Guard large x to avoid overflow in polynomial * exp(-x)
        xe = np.minimum(me / Tl, 500.0)
        xmu = np.minimum(mmu / Tl, 500.0)
        xp0 = np.minimum(mpi0 / Tl, 500.0)
        xpp = np.minimum(mpip / Tl, 500.0)
        x1 = np.minimum(m1 / Tl, 500.0)
        x2 = np.minimum(m2 / Tl, 500.0)
        x3 = np.minimum(m3 / Tl, 500.0)
        x4 = np.minimum(m4 / Tl, 500.0)
        g_rho[lo] = (
            2.030 + 1.353 * (_S_fit(xe) ** (4.0 / 3.0))
            + 3.495 * _f_rho(xe) + 3.446 * _f_rho(xmu)
            + 1.05 * _b_rho(xp0) + 2.08 * _b_rho(xpp)
            + 4.165 * _b_rho(x1) + 30.55 * _b_rho(x2)
            + 89.4 * _b_rho(x3) + 8209.0 * _b_rho(x4)
        )
        g_s[lo] = (
            2.008 + 1.923 * _S_fit(xe)
            + 3.442 * _f_s(xe) + 3.468 * _f_s(xmu)
            + 1.034 * _b_s(xp0) + 2.068 * _b_s(xpp)
            + 4.16 * _b_s(x1) + 30.55 * _b_s(x2)
            + 90.0 * _b_s(x3) + 6209.0 * _b_s(x4)
        )

    if scalar:
        return float(g_rho[0]), float(g_s[0])
    return g_rho, g_s


@dataclass
class Cosmology:
    """Flat Lambda-CDM background with optional SM g_*(T), g_*s(T) evolution."""
    use_sm_dof: bool = True
    h: float = H_LITTLE
    omega_m0: float = OMEGA_M0
    omega_r0_h2: float = OMEGA_R0_H2
    n_grid: int = 8000
    z_max: float = 1.0e31

    def __post_init__(self) -> None:
        self.H0 = 100.0 * self.h * 1.0e3 / MPC_IN_M  # Hz (s^-1)
        self.omega_r0 = self.omega_r0_h2 / (self.h**2)
        self.omega_de0 = 1.0 - self.omega_m0 - self.omega_r0

        # Build exact T <-> (1+z) table via entropy conservation g_*s(T) T^3 = g_*s0 T0^3 (1+z)^3
        g_rho0, g_s0 = sm_gstar(T0_GEV)
        self.g_rho0 = float(g_rho0)
        self.g_s0 = float(g_s0)

        T_tab = np.geomspace(T0_GEV, 1.0e18, 6000)
        gr_tab, gs_tab = sm_gstar(T_tab)
        opz_tab = (T_tab / T0_GEV) * ((gs_tab / self.g_s0) ** (1.0 / 3.0))
        # Ensure strict monotonicity (tiny numerical wiggle possible near T=0.12 GeV)
        opz_tab = np.maximum.accumulate(opz_tab)
        self._log_opz_T = np.log(opz_tab)
        self._log_T_tab = np.log(T_tab)
        self._G_T_tab = (gr_tab / self.g_rho0) * ((self.g_s0 / gs_tab) ** (4.0 / 3.0))

        # Build 1+z grid spanning 1 .. 1+z_max
        opz = np.geomspace(1.0, 1.0 + self.z_max, self.n_grid)
        self._opz = opz
        self._log_opz = np.log(opz)
        G_z = self.G_of_opz(opz) if self.use_sm_dof else np.ones_like(opz)
        H_z = self.H0 * np.sqrt(self.omega_r0 * G_z * opz**4 + self.omega_m0 * opz**3 + self.omega_de0)
        self._log_H = np.log(H_z)

        # Integrate t(z) = int_z^inf dz' / [(1+z') H(z')] = int_{ln(1+z)}^inf d(ln(1+z')) / H
        # Analytic RD tail above z_max: t(z_max) = 1 / (2 H(z_max))
        t_tail = 0.5 / H_z[-1]
        dt_rev = cumulative_trapezoid(1.0 / H_z[::-1], self._log_opz[::-1], initial=0.0)
        t_z = t_tail - dt_rev[::-1]  # positive because log_opz[::-1] decreases
        self._log_t = np.log(t_z)
        self._log_t_asc = self._log_t[::-1]
        self._log_opz_asc = self._log_opz[::-1]

        # Particle horizon d_H(z) = (1+z)^(-1) * int_z^inf dz' / H(z')
        # = opz^(-1) * int_{ln(1+z)}^inf opz' d(ln opz') / H(opz')
        # Analytic RD tail above z_max: int_{z_max}^inf dz'/H = opz_max / H(z_max)
        # => d_H(z_max) = 1/H(z_max) = 2 t(z_max)!
        chi_tail = opz[-1] / H_z[-1]
        dchi_rev = cumulative_trapezoid((opz / H_z)[::-1], self._log_opz[::-1], initial=0.0)
        chi_z = chi_tail - dchi_rev[::-1]
        dH_z = chi_z / opz
        self._log_dH = np.log(dH_z)
        self._log_dH_asc = self._log_dH[::-1]

        # d(d_H)/dt = 1 + H d_H  (exact identity: d_H = a * int dt/a => d_H' = H d_H + 1)
        dH_dot_z = 1.0 + H_z * dH_z
        self._dH_dot_asc = dH_dot_z[::-1]

        # Key epoch numbers
        self.t0 = float(t_z[0])
        self.t_min = float(t_z[-1])
        self.t_max = float(t_z[0])
        self.z_eq = float(self.omega_m0 / self.omega_r0 - 1.0)
        self.t_eq = float(self.t_of_opz(1.0 + self.z_eq))
        # Exact equality where omega_r0 * G(z_eq) * (1+z_eq) = omega_m0
        rad_eq = self.omega_r0 * G_z * opz**4
        mat_eq = self.omega_m0 * opz**3
        idx_eq = int(np.argmin(np.abs(rad_eq / mat_eq - 1.0)))
        self.z_eq = float(opz[idx_eq] - 1.0)
        self.t_eq = float(t_z[idx_eq])
        self.dH_eq = float(dH_z[idx_eq])

    def G_of_opz(self, opz: np.ndarray | float) -> np.ndarray:
        if not self.use_sm_dof:
            return np.ones_like(np.asarray(opz, dtype=float))
        log_opz = np.log(np.asarray(opz, dtype=float))
        return np.interp(log_opz, self._log_opz_T, self._G_T_tab, left=1.0, right=self._G_T_tab[-1])

    def T_of_opz(self, opz: np.ndarray | float) -> np.ndarray:
        log_opz = np.log(np.asarray(opz, dtype=float))
        return np.exp(np.interp(log_opz, self._log_opz_T, self._log_T_tab))

    def opz_of_T(self, T_gev: np.ndarray | float) -> np.ndarray:
        T = np.asarray(T_gev, dtype=float)
        return np.exp(np.interp(np.log(T), self._log_T_tab, self._log_opz_T))

    def H_of_opz(self, opz: np.ndarray | float) -> np.ndarray:
        lo = np.log(np.asarray(opz, dtype=float))
        return np.exp(np.interp(lo, self._log_opz, self._log_H))

    def t_of_opz(self, opz: np.ndarray | float) -> np.ndarray:
        lo = np.log(np.asarray(opz, dtype=float))
        return np.exp(np.interp(lo, self._log_opz, self._log_t))

    def opz_of_t(self, t: np.ndarray | float) -> np.ndarray:
        lt = np.log(np.asarray(t, dtype=float))
        return np.exp(np.interp(lt, self._log_t_asc, self._log_opz_asc))

    def a_of_t(self, t: np.ndarray | float) -> np.ndarray:
        return 1.0 / self.opz_of_t(t)

    def dH_of_t(self, t: np.ndarray | float) -> np.ndarray:
        lt = np.log(np.asarray(t, dtype=float))
        return np.exp(np.interp(lt, self._log_t_asc, self._log_dH_asc))

    def dH_dot_of_t(self, t: np.ndarray | float) -> np.ndarray:
        lt = np.log(np.asarray(t, dtype=float))
        return np.interp(lt, self._log_t_asc, self._dH_dot_asc)

    def t_of_dH(self, dH: np.ndarray | float) -> np.ndarray:
        ld = np.log(np.asarray(dH, dtype=float))
        return np.exp(np.interp(ld, self._log_dH_asc, self._log_t_asc))

    def t_form_from_Gmu(self, Gmu: float) -> float:
        """
        Formation time t_PT when T ~ v = sqrt(8*Gmu)*m_p (end of phase transition).
        """
        v_gev = math.sqrt(8.0 * Gmu) * M_PLANCK_RED_GEV
        opz_pt = float(self.opz_of_T(v_gev))
        return float(self.t_of_opz(opz_pt))


def lisa_pls_curve(
    f_hz: np.ndarray | None = None,
    snr_th: float = 10.0,
    T_obs_yr: float = 3.0,
    A_P: float = 15.0,
    A_acc: float = 3.0,
    h: float = H_LITTLE,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Compute LISA AA-channel noise Omega_noise*h^2 and power-law integrated
    sensitivity (PLS) curve Omega_PLS*h^2 from arXiv:2508.05395v2 Eqs. (D.1)-(D.5)
    and Eq. (5.6), using the analytic response R_tilde_AA(x) = 9/(20 + 14*x^2).
    Returns (f, Omega_noise_h2, Omega_PLS_h2).
    """
    if f_hz is None:
        f_hz = np.geomspace(3.0e-5, 0.5, 400)
    H0 = 100.0 * h * 1.0e3 / MPC_IN_M
    L = 2.5e9
    xf = 2.0 * math.pi * f_hz * L / C_LIGHT

    P_ims = 1.6e-43 * (A_P**2) * (1.0 + (2.0e-3 / f_hz) ** 4) * (xf**2)
    P_acc = 7.7374e-46 * (A_acc**2) * (1.0 + (0.4e-3 / f_hz) ** 2) * (1.0 + (f_hz / 8.0e-3) ** 4) * (xf**-2)

    N_AA = 8.0 * (np.sin(xf) ** 2) * (
        4.0 * (1.0 + np.cos(xf) + np.cos(xf) ** 2) * P_acc + (2.0 + np.cos(xf)) * P_ims
    )
    R_AA = 9.0 / (20.0 + 14.0 * xf**2)
    # Note sin^2(xf) cancels between N_AA and denominator
    denom_no_sin = 16.0 * (xf**2) * R_AA
    N_AA_no_sin = 8.0 * (
        4.0 * (1.0 + np.cos(xf) + np.cos(xf) ** 2) * P_acc + (2.0 + np.cos(xf)) * P_ims
    )
    omega_noise = (4.0 * math.pi**2 * (f_hz**3) / (3.0 * H0**2)) * (N_AA_no_sin / denom_no_sin)

    # Note: 2 independent channels (AA + EE) enter as sqrt(2) improvement, but Eq. (5.6) uses single AA channel
    T_obs = T_obs_yr * YR_S
    betas = np.linspace(-5.0, 5.0, 101)
    log_f = np.log(f_hz)
    # Use log-frequency integration df = f d(ln f)
    omega_pls = np.zeros_like(f_hz)
    f_ref = 1.0e-3
    fr = f_hz / f_ref
    for b in betas:
        integrand = f_hz * ((fr**b) / omega_noise) ** 2
        I_b = float(np.trapezoid(integrand, log_f))
        if I_b > 0.0:
            amp = (snr_th / math.sqrt(T_obs)) * (I_b**-0.5)
            omega_pls = np.maximum(omega_pls, amp * (fr**b))

    return f_hz, (h**2) * omega_noise, (h**2) * omega_pls


if __name__ == "__main__":
    cosmo = Cosmology(use_sm_dof=True)
    gr120_hi, gs120_hi = sm_gstar(0.120001)
    gr120_lo, gs120_lo = sm_gstar(0.119999)
    gr_ew, gs_ew = sm_gstar(100.0)
    gr_hi, gs_hi = sm_gstar(1.0e16)
    print(f"g_*(T0={T0_GEV:.3e} GeV): g_rho={cosmo.g_rho0:.4f}, g_s={cosmo.g_s0:.4f}")
    print(f"Continuity at 120 MeV: g_rho {gr120_lo:.4f} vs {gr120_hi:.4f}; g_s {gs120_lo:.4f} vs {gs120_hi:.4f}")
    print(f"g_*(100 GeV): g_rho={gr_ew:.3f}, g_s={gs_ew:.3f} | g_*(1e16 GeV): g_rho={gr_hi:.3f}, g_s={gs_hi:.3f}")
    print(f"t0={cosmo.t0:.4e} s ({cosmo.t0/YR_S/1e9:.3f} Gyr), z_eq={cosmo.z_eq:.1f}, t_eq={cosmo.t_eq:.4e} s ({cosmo.t_eq/YR_S/1e3:.2f} kyr)")
    print(f"omega_r0={cosmo.omega_r0:.5e}, omega_de0={cosmo.omega_de0:.5f}")
    f, on, op = lisa_pls_curve()
    imin = int(np.argmin(op))
    print(f"LISA AA PLS (SNR=10, 3yr) min: h^2 Omega = {op[imin]:.3e} at f = {f[imin]:.3e} Hz")

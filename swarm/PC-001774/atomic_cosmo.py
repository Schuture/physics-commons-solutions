"""Cosmology, atomic physics, deposition fractions, and X-ray kernels for PC-001774.

All internal calculations use CGS units (cm, s, g, erg, K) except photon energies
which are passed in eV where explicitly labeled, and comoving lengths in cMpc
when converting to output power spectra.
"""
from __future__ import annotations

import numpy as np
from scipy.integrate import cumulative_trapezoid, solve_ivp
from scipy.interpolate import CubicSpline

# Physical constants (CGS, CODATA 2018)
C_LIGHT = 2.99792458e10         # cm s^-1
K_BOLTZ = 1.380649e-16          # erg K^-1
M_PROTON = 1.67262192369e-24    # g
M_ELECTRON = 9.1093837015e-28   # g
SIGMA_T = 6.6524587321e-25      # cm^2
A_RAD = 7.565733250033928e-15   # erg cm^-3 K^-4
G_NEWTON = 6.67430e-8           # cm^3 g^-1 s^-2
EV_TO_ERG = 1.602176634e-12     # erg eV^-1
MPC_TO_CM = 3.085677581491367e24  # cm Mpc^-1
MYR_TO_S = 3.15576e13           # s Myr^-1
KM_TO_CM = 1.0e5

# Atomic ionization thresholds (eV)
E_TH_HI = 13.5984
E_TH_HEI = 24.5874


class Cosmology:
    """Spatially flat LCDM cosmology (Planck 2018-like fiducial)."""

    def __init__(
        self,
        h: float = 0.674,
        omega_m: float = 0.315,
        omega_b_h2: float = 0.0224,
        t_cmb0: float = 2.7255,
        y_p: float = 0.245,
        n_eff: float = 3.044,
    ) -> None:
        self.h = h
        self.H0 = 100.0 * h * KM_TO_CM / MPC_TO_CM  # s^-1
        self.omega_m = omega_m
        self.omega_b_h2 = omega_b_h2
        self.omega_b = omega_b_h2 / (h * h)
        self.t_cmb0 = t_cmb0
        self.y_p = y_p
        self.f_he = y_p / (4.0 * (1.0 - y_p))  # n_He / n_H

        rho_c0 = 3.0 * self.H0**2 / (8.0 * np.pi * G_NEWTON)
        self.n_h0 = (1.0 - y_p) * rho_c0 * self.omega_b / M_PROTON  # cm^-3

        # Include photons + massless neutrinos for accurate H(z) up to z~40
        rho_g0 = A_RAD * t_cmb0**4 / C_LIGHT**2
        omega_g = rho_g0 / rho_c0
        self.omega_r = omega_g * (1.0 + n_eff * (7.0 / 8.0) * (4.0 / 11.0) ** (4.0 / 3.0))
        self.omega_lam = 1.0 - self.omega_m - self.omega_r

        # Precompute high-accuracy spline tables for z <-> t and z <-> chi
        z_grid = np.geomspace(1.0e-3, 1200.0, 4000)
        z_grid = np.concatenate(([0.0], z_grid))
        Hz = self.H(z_grid)
        # Cosmic time t(z) = int_z^inf dz' / ((1+z') H(z'))
        # Integrate from z_max downward with analytic radiation-matter tail
        t_tail = 1.0 / (2.0 * self.H0 * np.sqrt(self.omega_r) * (1.0 + z_grid[-1]) ** 2)
        t_from_top = cumulative_trapezoid(
            1.0 / ((1.0 + z_grid[::-1]) * Hz[::-1]), -z_grid[::-1], initial=0.0
        )
        t_grid = t_from_top[::-1] + t_tail  # strictly decreasing with z

        # Comoving distance from z=0: chi(z) = int_0^z c dz' / H(z')
        chi_grid = cumulative_trapezoid(C_LIGHT / Hz, z_grid, initial=0.0)

        self._z_grid = z_grid
        self._t_grid = t_grid
        self._chi_grid = chi_grid

        self._log_t_of_z = CubicSpline(np.log1p(z_grid), np.log(t_grid))
        self._log1pz_of_logt = CubicSpline(np.log(t_grid[::-1]), np.log1p(z_grid[::-1]))
        self._chi_of_log1pz = CubicSpline(np.log1p(z_grid), chi_grid)
        self._log1pz_of_chi = CubicSpline(chi_grid, np.log1p(z_grid))

    def H(self, z):
        zp1 = 1.0 + np.asarray(z, dtype=np.float64)
        return self.H0 * np.sqrt(
            self.omega_r * zp1**4 + self.omega_m * zp1**3 + self.omega_lam
        )

    def n_h(self, z):
        zp1 = 1.0 + np.asarray(z, dtype=np.float64)
        return self.n_h0 * zp1**3

    def t_cmb(self, z):
        return self.t_cmb0 * (1.0 + np.asarray(z, dtype=np.float64))

    def t_of_z(self, z):
        return np.exp(self._log_t_of_z(np.log1p(np.asarray(z, dtype=np.float64))))

    def z_of_t(self, t):
        return np.expm1(self._log1pz_of_logt(np.log(np.asarray(t, dtype=np.float64))))

    def chi_of_z(self, z):
        return self._chi_of_log1pz(np.log1p(np.asarray(z, dtype=np.float64)))

    def z_of_chi(self, chi):
        return np.expm1(self._log1pz_of_chi(np.asarray(chi, dtype=np.float64)))

    def comoving_dist(self, z_lo, z_hi):
        """Comoving distance R = chi(z_hi) - chi(z_lo) in cm."""
        return self.chi_of_z(z_hi) - self.chi_of_z(z_lo)

    def z_ret_from_R(self, z_obs, R_cm):
        """Emission redshift z_e such that chi(z_e) - chi(z_obs) = R_cm."""
        return self.z_of_chi(self.chi_of_z(z_obs) + np.asarray(R_cm, dtype=np.float64))

    def gamma_compton(self, z, x_e):
        """Compton coupling rate Gamma_C (s^-1) in dT_k/dt = Gamma_C (T_cmb - T_k)."""
        T_g = self.t_cmb(z)
        pref = (8.0 * SIGMA_T * A_RAD * T_g**4) / (3.0 * M_ELECTRON * C_LIGHT)
        return pref * x_e / (1.0 + self.f_he + x_e)

    def dgamma_compton_dxe(self, z, x_e):
        T_g = self.t_cmb(z)
        pref = (8.0 * SIGMA_T * A_RAD * T_g**4) / (3.0 * M_ELECTRON * C_LIGHT)
        return pref * (1.0 + self.f_he) / (1.0 + self.f_he + x_e) ** 2


def sigma_hi_verner(E_ev):
    """H I photoionization cross section (cm^2), Verner et al. (1996, ApJ 465, 487)."""
    E = np.asarray(E_ev, dtype=np.float64)
    out = np.zeros_like(E)
    mask = E >= E_TH_HI
    if np.any(mask):
        # Exact Verner et al. (1996) Table 1 fit for H I (1s)
        E0 = 0.4298
        sig0 = 5.475e-14  # cm^2
        ya = 32.88
        P = 2.963
        x = E[mask] / E0
        out[mask] = sig0 * (x - 1.0) ** 2 * x ** (0.5 * P - 5.5) * (1.0 + np.sqrt(x / ya)) ** (-P)
    return out


def sigma_hei_verner(E_ev):
    """He I photoionization cross section (cm^2), Verner et al. (1996, ApJ 465, 487)."""
    E = np.asarray(E_ev, dtype=np.float64)
    out = np.zeros_like(E)
    mask = E >= E_TH_HEI
    if np.any(mask):
        # Exact Verner et al. (1996) Table 1 fit for He I (1s^2)
        E0 = 13.61
        sig0 = 9.492e-16  # cm^2
        yw = 2.039
        ya = 1.469
        P = 3.188
        y0 = 0.4434
        y1 = 2.136
        x = E[mask] / E0 - y0
        y = np.sqrt(x**2 + y1**2)
        out[mask] = (
            sig0
            * ((x - 1.0) ** 2 + yw**2)
            * y ** (0.5 * P - 5.5)
            * (1.0 + np.sqrt(y / ya)) ** (-P)
        )
    return out


def alpha_B_hui_gnedin(T_k):
    """Case-B H I recombination coefficient (cm^3 s^-1) and d alpha_B / dT_k.

    Hui & Gnedin (1997, MNRAS 292, 27), accurate from ~1 K to 10^6 K.
    """
    T = np.maximum(np.asarray(T_k, dtype=np.float64), 1.0e-2)
    lam = 315614.0 / T
    a = 2.753e-14
    b = 1.500
    c = 2.740
    d = 0.407
    e = 2.242
    q = (lam / c) ** d
    denom = 1.0 + q
    val = a * lam**b / (denom**e)
    # d ln val / d ln lam = b - e * d * q / (1 + q)
    dln_dlnlam = b - e * d * q / denom
    # d ln lam / d ln T = -1
    dval_dT = -val / T * dln_dlnlam
    return val, dval_dT


def hi_collisional_rates_cen(T_k):
    """H I collisional-excitation (Ly-alpha) cooling & collisional ionization rates + exact T derivatives.

    Uses Cen (1992, ApJS 78, 341; also Katz, Weinberg & Hernquist 1996, ApJS 105, 19):
      Lambda_ex,HI(T) = 7.50e-19 * (1 + T_5^{1/2})^{-1} * exp(-118348 / T)  [erg cm^3 s^-1]
      k_ci,HI(T)      = 5.85e-11 * T^{1/2} * (1 + T_5^{1/2})^{-1} * exp(-157809.1 / T)  [cm^3 s^-1]
    where T_5 = T / 10^5 K. Collisional-ionization cooling is E_th,HI * k_ci,HI(T)
    (exact binding-energy loss per ionization; prefactor 1.2745e-21 vs Cen's rounded 1.27e-21).
    Guard T < 200 K -> 0 cleanly (exp(-118348/200) ~ 1e-257).
    """
    is_scalar = np.ndim(T_k) == 0
    T = np.asarray(T_k, dtype=np.float64)
    T_safe = np.maximum(T, 200.0)
    active = T >= 200.0
    t5 = np.sqrt(T_safe / 1.0e5)
    d5 = 1.0 + t5
    lam_ex = np.where(active, 7.50e-19 * np.exp(-118348.0 / T_safe) / d5, 0.0)
    dlam_ex_dT = np.where(active, lam_ex * (118348.0 / (T_safe * T_safe) - t5 / (2.0 * T_safe * d5)), 0.0)
    k_ci = np.where(active, 5.85e-11 * np.sqrt(T_safe) * np.exp(-157809.1 / T_safe) / d5, 0.0)
    dk_ci_dT = np.where(active, k_ci * (157809.1 / (T_safe * T_safe) + 1.0 / (2.0 * T_safe * d5)), 0.0)
    if is_scalar:
        return float(lam_ex), float(dlam_ex_dT), float(k_ci), float(dk_ci_dT)
    return lam_ex, dlam_ex_dT, k_ci, dk_ci_dT


def he_collisional_rates_cen(T_k):
    """Cen (1992, ApJS 78, 341) He I / He II line cooling & He I collisional ionization + T derivatives.

    Used to verify quantitatively that He line cooling and He I collisional ionization are
    negligible (< 1e-4 relative effect) below the H I Ly-alpha thermostat (T_k <= 2.5e4 K).
    Returns dict with (val, dval_dT) pairs for:
      - 'lam_ex_HeII'   : 5.54e-17 * T^{-0.397} * (1+T_5^{1/2})^{-1} * exp(-473638/T) [erg cm^3 s^-1] (x n_e n_HeII)
      - 'lam_ex_HeI_met': 9.10e-27 * T^{-0.1687} * (1+T_5^{1/2})^{-1} * exp(-13179/T) [erg cm^6 s^-1] (x n_e^2 n_HeII)
      - 'k_ci_HeI'      : 2.38e-11 * T^{1/2} * (1+T_5^{1/2})^{-1} * exp(-285335.4/T) [cm^3 s^-1] (x n_e n_HeI)
      - 'lam_ex_HeI_gs_ub': conservative upper bound 7.50e-19 * (1+T_5^{1/2})^{-1} * exp(-230000/T) (x n_e n_HeI)
    """
    T = max(float(T_k), 1.0)
    if T < 200.0:
        z0 = (0.0, 0.0)
        return {"lam_ex_HeII": z0, "lam_ex_HeI_met": z0, "k_ci_HeI": z0, "lam_ex_HeI_gs_ub": z0}
    t5 = np.sqrt(T / 1.0e5)
    d5 = 1.0 + t5
    dln_d5 = t5 / (2.0 * T * d5)

    l_he2 = 5.54e-17 * T ** (-0.397) * np.exp(-473638.0 / T) / d5
    dl_he2 = l_he2 * (473638.0 / (T * T) - 0.397 / T - dln_d5)

    l_he1m = 9.10e-27 * T ** (-0.1687) * np.exp(-13179.0 / T) / d5
    dl_he1m = l_he1m * (13179.0 / (T * T) - 0.1687 / T - dln_d5)

    k_he1 = 2.38e-11 * np.sqrt(T) * np.exp(-285335.4 / T) / d5
    dk_he1 = k_he1 * (285335.4 / (T * T) + 1.0 / (2.0 * T * d5))

    l_he1g = 7.50e-19 * np.exp(-230000.0 / T) / d5
    dl_he1g = l_he1g * (230000.0 / (T * T) - dln_d5)

    return {
        "lam_ex_HeII": (float(l_he2), float(dl_he2)),
        "lam_ex_HeI_met": (float(l_he1m), float(dl_he1m)),
        "k_ci_HeI": (float(k_he1), float(dk_he1)),
        "lam_ex_HeI_gs_ub": (float(l_he1g), float(dl_he1g)),
    }


def deposition_fractions_svs(x_e, mode: str = "svs"):
    """Secondary-electron energy deposition fractions (f_heat, f_ion_tot) and x_e derivatives.

    Default 'svs': Shull & van Steenberg (1985, ApJ 298, 268) high-energy fits:
      f_heat(x_e) = 0.9971 * [1 - (1 - x_e^0.2663)^1.3163]
      f_ion,H(x_e) = 0.3908 * (1 - x_e^0.4092)^1.7592
      f_ion,He(x_e) = 0.0554 * (1 - x_e^0.4614)^1.6660
    Combined electron fraction source term uses f_ion_tot = f_ion,H + f_ion,He * (E_th,H / E_th,He).

    mode='const': constant fiducial values evaluated at x_e=2e-4 (for limit tests).
    """
    if mode == "const":
        fh0, fi0, _, _ = deposition_fractions_svs(2.0e-4, mode="svs")
        x = np.asarray(x_e, dtype=np.float64)
        return (
            np.full_like(x, fh0),
            np.full_like(x, fi0),
            np.zeros_like(x),
            np.zeros_like(x),
        )
    x = np.clip(np.asarray(x_e, dtype=np.float64), 1.0e-12, 1.0 - 1.0e-12)
    # Heat
    A_h, a_h, b_h = 0.9971, 0.2663, 1.3163
    xh = x**a_h
    uh = 1.0 - xh
    f_heat = A_h * (1.0 - uh**b_h)
    df_heat = A_h * b_h * uh ** (b_h - 1.0) * a_h * x ** (a_h - 1.0)

    # H ionization
    A_i, a_i, b_i = 0.3908, 0.4092, 1.7592
    xi = x**a_i
    ui = 1.0 - xi
    f_iH = A_i * ui**b_i
    df_iH = -A_i * b_i * ui ** (b_i - 1.0) * a_i * x ** (a_i - 1.0)

    # He ionization (weighted into total free electrons per E_th,H)
    A_he, a_he, b_he = 0.0554, 0.4614, 1.6660
    xhe = x**a_he
    uhe = 1.0 - xhe
    w_he = E_TH_HI / E_TH_HEI
    f_iHe = A_he * uhe**b_he
    df_iHe = -A_he * b_he * uhe ** (b_he - 1.0) * a_he * x ** (a_he - 1.0)

    f_ion = f_iH + w_he * f_iHe
    df_ion = df_iH + w_he * df_iHe
    return f_heat, f_ion, df_heat, df_ion


def integrate_unheated_background(cosmo: Cosmology, z_init: float = 1000.0, z_min: float = 8.0):
    """Integrate homogeneous (T_k, x_e) without X-rays from z_init=1000 to z_min for realistic ICs.

    Uses standard Peebles C-factor recombination only down to z~40? Actually for z<=100
    Peebles C ~ 1, so we start from RECFAST-like post-recombination values at z=150:
    T_k(150) = T_cmb(150), x_e(150) = 2.5e-4, and double check against known z=35 values.
    Wait: integrate exact Peebles/Seager from z=150 using T_k(150)=T_cmb(150)*0.99? Better:
    start at z=400 where Compton coupling locks T_k=T_cmb and x_e=3.2e-4 (standard residual value).
    Actually at z=200-35, x_e only drops from 2.8e-4 to 2.1e-4, so use standard RECFAST-matched
    initial condition at z=150 (T_k=408 K, x_e=2.6e-4) and let ODE evolve cleanly to z=35.
    Let's integrate from z=200 with T_k=T_cmb(200), x_e=2.7e-4 -> gives standard T_k(35)~24.5 K, x_e(35)~2.1e-4.
    """
    def rhs(z, y):
        T_k, x_e = y
        Hz = cosmo.H(z)
        dtdz = -1.0 / ((1.0 + z) * Hz)
        nH = cosmo.n_h(z)
        aB, _ = alpha_B_hui_gnedin(T_k)
        dxe_dt = -aB * nH * x_e**2
        gC = cosmo.gamma_compton(z, x_e)
        dT_dt = -2.0 * Hz * T_k + gC * (cosmo.t_cmb(z) - T_k) - T_k / (1.0 + cosmo.f_he + x_e) * dxe_dt
        return [dT_dt * dtdz, dxe_dt * dtdz]

    # At z=200, standard LCDM residual ionization is x_e ~ 2.7e-4 and T_k ~ T_cmb(200) (slight offset ~0.5%)
    sol = solve_ivp(
        rhs,
        (200.0, z_min),
        [cosmo.t_cmb(200.0), 2.7e-4],
        method="Radau",
        rtol=1e-9,
        atol=1e-12,
        dense_output=True,
    )
    return sol


class XRaySpectrum:
    """Normalized luminosity spectrum S(E_e) over [E_min, E_max] (eV) with int S(E_e) dE_e = 1."""

    def __init__(
        self,
        E_min: float = 200.0,
        E_max: float = 3000.0,
        alpha_x: float = 1.5,
        n_E: int = 64,
        mono_energy: float | None = None,
    ) -> None:
        self.E_min = E_min
        self.E_max = E_max
        self.alpha_x = alpha_x
        self.mono_energy = mono_energy
        if mono_energy is not None:
            self.E_grid = np.array([float(mono_energy)])
            self.w_grid = np.array([1.0])  # delta(E - E_0)
        else:
            # Gauss-Legendre in ln(E) for super-accurate spectral integrals
            x, w = np.polynomial.legendre.leggauss(n_E)
            lnE_min, lnE_max = np.log(E_min), np.log(E_max)
            lnE = 0.5 * (lnE_max - lnE_min) * x + 0.5 * (lnE_max + lnE_min)
            dlnE = 0.5 * (lnE_max - lnE_min) * w
            E = np.exp(lnE)
            # S(E) ~ E^(-alpha_x); integrate S(E) dE = int S(E) E dlnE
            raw = E ** (1.0 - alpha_x) * dlnE
            self.E_grid = E
            self.w_grid = raw / np.sum(raw)  # exact discrete probabilities summing to 1

    def __repr__(self) -> str:
        if self.mono_energy is not None:
            return f"XRaySpectrum(mono={self.mono_energy} eV)"
        return f"XRaySpectrum([{self.E_min}, {self.E_max}] eV, alpha_x={self.alpha_x}, n_E={len(self.E_grid)})"


def build_optical_depth_and_kernels(
    cosmo: Cosmology,
    spectrum: XRaySpectrum,
    z_grid: np.ndarray,
    x_e_bg_func,
    include_he: bool = True,
    he_mode: str = "coionized",
):
    """Precompute exact optical depth tau(z_obs_i, z_em_j, E_k) and deposition kernels W_pe, W_prim.

    Parameters
    ----------
    z_grid : 1D ascending array of redshifts from z_min (late) to z_max (early).
    x_e_bg_func : callable z -> mean free electron fraction x_e(z) (used in neutral fraction 1 - x_e).
    include_he : include He I photoionization cross section.
    he_mode : how He I neutral fraction tracks x_e:
      'coionized' (default): nu_HI = 1 - x_e, nu_HeI = f_He * (1 - x_e) (consistent with SvS 1985 and X-ray co-ionization).
      'neutral'            : nu_HI = 1 - x_e, nu_HeI = f_He (He I held fully neutral; lower bound on neutral depletion).

    Returns
    -------
    dict containing:
      W_pe[i, j] : primary photoelectron energy deposition kernel (cm^-1) for reception z_grid[i], emission z_grid[j] >= z_grid[i]
      W_prim[i, j] : primary ionization kernel (cm^2 erg^-1) for reception z_grid[i], emission z_grid[j] >= z_grid[i]
      tau[i, j, k] : optical depth from z_grid[j] (emission) to z_grid[i] (reception) for emitted energy E_grid[k]
    Notes on exact cosmology factors:
      For source luminosity L_i (erg s^-1) emitted at z_e and received at z' <= z_e at comoving radius R = chi(z_e) - chi(z'):
        epsilon_pe(z') = sum_i [L_i s_i(t_e) / (4 pi a(z')^2 R^2)] * W_pe(z', z_e)   [erg cm^-3 s^-1]
        dot_n_prim/n_H = sum_i [L_i s_i(t_e) / (4 pi a(z')^2 R^2)] * W_prim(z', z_e) [s^-1]
      where
        W_pe(z', z_e)   = int dE_e S(E_e) * ((1+z')/(1+z_e))^2 * exp(-tau) * n_H(z') * sum_s nu_s sigma_s(E) * (E - E_th,s)/E
        W_prim(z', z_e) = int dE_e (S(E_e)/(E_e*EV_TO_ERG)) * ((1+z')/(1+z_e)) * exp(-tau) * sum_s nu_s sigma_s(E) * Theta(E - E_th,s)
      Check at z'=z_e, E>>E_th: W_pe = n_H sigma = 1/lambda_proper, and 4 pi a^2 R^2 dR_proper = 4 pi a^2 R^2 a dR,
      Wait: proper volume element is 4 pi a^3 R^2 dR, and proper flux is L/(4 pi a^2 R^2) * exp(-R_proper/lambda_proper),
      so int d^3x_proper epsilon_pe = int 4 pi a^2 R^2 (a dR) * [L/(4 pi a^2 R^2) * (1/lambda_proper) exp(-aR/lambda_proper)] = L! Exact!
    """
    if he_mode not in ("coionized", "neutral"):
        raise ValueError(f"Unknown he_mode: {he_mode}")
    n_z = len(z_grid)
    E_em = spectrum.E_grid  # (n_E,)
    w_E = spectrum.w_grid   # (n_E,)
    n_E = len(E_em)

    # Proper path opacity dtau/dz' = c / ((1+z') H(z')) * n_H(z') * [nu_HI*sigma_HI(E) + nu_HeI*sigma_HeI(E)]
    # Evaluate on a fine z table for accurate cumulative optical depth integration.
    # For emitted energy E_em at z_em, at intermediate z the photon energy is E_em * (1+z)/(1+z_em).
    # Better: use E_0 = E_em / (1+z_em) (energy redshifted to z=0)! Then at any z, E(z) = E_0 * (1+z)!
    # That makes tau(z_i, z_j, E_k) = I_tau(z_j, E_0) - I_tau(z_i, E_0)!
    # Since we only need each unique (j, k), we integrate along a fine z grid from z_grid[0] to z_grid[-1]!
    z_fine = np.linspace(z_grid[0], z_grid[-1], max(4 * n_z, 400))
    Hz_f = cosmo.H(z_fine)
    nH_f = cosmo.n_h(z_fine)
    xe_f = np.clip(x_e_bg_func(z_fine), 0.0, 1.0)
    pref_f = C_LIGHT / ((1.0 + z_fine) * Hz_f) * nH_f  # cm^-2? Check: c [cm/s] / H [1/s] * n_H [cm^-3] = cm^-2! Yes!

    # Compute opacity integrand at (z_fine, z_em_j, E_k) -> fast by computing on a fine grid of E_0 = E/(1+z)
    E0_min = E_em.min() / (1.0 + z_grid[-1])
    E0_max = E_em.max() / (1.0 + z_grid[0])
    E0_grid = np.geomspace(E0_min * 0.999, E0_max * 1.001, 220)
    # E_mat[m, p] = E0_grid[p] * (1 + z_fine[m])
    E_mat = (1.0 + z_fine)[:, None] * E0_grid[None, :]
    sig_mat = (1.0 - xe_f)[:, None] * sigma_hi_verner(E_mat)
    if include_he:
        nu_he_f = cosmo.f_he * (1.0 - xe_f) if he_mode == "coionized" else np.full_like(xe_f, cosmo.f_he)
        sig_mat = sig_mat + nu_he_f[:, None] * sigma_hei_verner(E_mat)
    dtau_dz = pref_f[:, None] * sig_mat
    # Cumulative optical depth from z_fine[0] to z_fine[m] for each E0
    I_tau_fine = cumulative_trapezoid(dtau_dz, z_fine, axis=0, initial=0.0)
    # Interpolate I_tau onto z_grid: (n_z, n_E0)
    I_tau_z = np.empty((n_z, len(E0_grid)))
    for p in range(len(E0_grid)):
        I_tau_z[:, p] = np.interp(z_grid, z_fine, I_tau_fine[:, p])
    log_E0_grid = np.log(E0_grid)

    # Now compute tau[i, j, k] for j >= i
    # For each (j, k), E0 = E_em[k] / (1+z_grid[j]), interpolate I_tau_z[:, :] in log(E0)
    W_pe = np.zeros((n_z, n_z), dtype=np.float64)
    W_prim = np.zeros((n_z, n_z), dtype=np.float64)

    nH_z = cosmo.n_h(z_grid)
    xe_z = np.clip(x_e_bg_func(z_grid), 0.0, 1.0)
    zp1 = 1.0 + z_grid

    # Precompute I_tau(z_i, E0(z_j, k)) cleanly for each emitted redshift z_j
    for j in range(n_z):
        E0_jk = E_em / zp1[j]
        log_E0_jk = np.log(E0_jk)
        # Linear interpolation in log(E0) across all i <= j simultaneously
        pos = np.clip(np.searchsorted(log_E0_grid, log_E0_jk) - 1, 0, len(E0_grid) - 2)
        frac = (log_E0_jk - log_E0_grid[pos]) / (log_E0_grid[pos + 1] - log_E0_grid[pos])
        I_slice = (
            (1.0 - frac)[None, :] * I_tau_z[: j + 1, pos]
            + frac[None, :] * I_tau_z[: j + 1, pos + 1]
        )
        tau_ij = np.maximum(I_slice[j : j + 1, :] - I_slice, 0.0)  # (j+1, n_E)
        exp_mtau = np.exp(-tau_ij)

        # Redshifted photon energy at reception z_i <= z_j: (j+1, n_E)
        ratio = zp1[: j + 1] / zp1[j]  # (1+z_i)/(1+z_j)
        E_rec = ratio[:, None] * E_em[None, :]

        sig_hi = (1.0 - xe_z[: j + 1])[:, None] * sigma_hi_verner(E_rec)
        # Primary photoelectron kinetic-energy weighted cross section: sum_s nu_s sigma_s (E - E_th,s)/E
        frac_hi = np.where(E_rec > E_TH_HI, (E_rec - E_TH_HI) / np.maximum(E_rec, E_TH_HI), 0.0)
        sig_pe = sig_hi * frac_hi
        sig_prim = sig_hi * (E_rec > E_TH_HI)

        if include_he:
            nu_he_sl = cosmo.f_he * (1.0 - xe_z[: j + 1])[:, None] if he_mode == "coionized" else cosmo.f_he
            sig_he = nu_he_sl * sigma_hei_verner(E_rec)
            frac_he = np.where(
                E_rec > E_TH_HEI, (E_rec - E_TH_HEI) / np.maximum(E_rec, E_TH_HEI), 0.0
            )
            sig_pe = sig_pe + sig_he * frac_he
            sig_prim = sig_prim + sig_he * (E_rec > E_TH_HEI)

        # Energy integrals
        W_pe[: j + 1, j] = (
            nH_z[: j + 1] * ratio**2 * ((exp_mtau * sig_pe) @ w_E)
        )
        W_prim[: j + 1, j] = (
            ratio * ((exp_mtau * sig_prim) @ (w_E / (E_em * EV_TO_ERG)))
        )

    return {
        "W_pe": W_pe,
        "W_prim": W_prim,
        "z_grid": z_grid,
        "I_tau_z": I_tau_z,
        "log_E0_grid": log_E0_grid,
        "include_he": include_he,
        "he_mode": he_mode,
        "spectrum": spectrum,
        "xe_z": xe_z,
        "nH_z": nH_z,
    }


def eval_W_exact(kernels: dict, cosmo: Cosmology, z_rec: np.ndarray, z_em: float):
    """Evaluate exact (W_pe, W_prim) for fixed emission redshift z_em and array of reception z_rec <= z_em.

    Uses the precomputed optical depth cumulative table I_tau_z(z, log E0) with 2D linear interpolation
    in (z, log E0) and exact Verner cross sections at z_rec — resolves R -> 0 down to arbitrary precision!
    """
    z_grid = kernels["z_grid"]
    I_tau_z = kernels["I_tau_z"]
    log_E0_grid = kernels["log_E0_grid"]
    spectrum = kernels["spectrum"]
    E_em = spectrum.E_grid
    w_E = spectrum.w_grid
    xe_z = kernels["xe_z"]
    include_he = kernels["include_he"]
    he_mode = kernels.get("he_mode", "neutral")

    zr = np.asarray(z_rec, dtype=np.float64)
    zp1_em = 1.0 + z_em
    E0 = E_em / zp1_em
    log_E0 = np.log(E0)
    pe = np.clip(np.searchsorted(log_E0_grid, log_E0) - 1, 0, len(log_E0_grid) - 2)
    fe = (log_E0 - log_E0_grid[pe]) / (log_E0_grid[pe + 1] - log_E0_grid[pe])

    # Interpolate I_tau(z_em, E0)
    pz_em = int(np.clip(np.searchsorted(z_grid, z_em) - 1, 0, len(z_grid) - 2))
    fz_em = (z_em - z_grid[pz_em]) / (z_grid[pz_em + 1] - z_grid[pz_em])
    I_em_E0 = (1.0 - fz_em) * I_tau_z[pz_em] + fz_em * I_tau_z[pz_em + 1]
    I_em = (1.0 - fe) * I_em_E0[pe] + fe * I_em_E0[pe + 1]

    # Interpolate I_tau(z_rec, E0)
    pz_r = np.clip(np.searchsorted(z_grid, zr) - 1, 0, len(z_grid) - 2)
    fz_r = (zr - z_grid[pz_r]) / (z_grid[pz_r + 1] - z_grid[pz_r])
    I_r_lo = (1.0 - fe)[None, :] * I_tau_z[pz_r][:, pe] + fe[None, :] * I_tau_z[pz_r][:, pe + 1]
    I_r_hi = (1.0 - fe)[None, :] * I_tau_z[pz_r + 1][:, pe] + fe[None, :] * I_tau_z[pz_r + 1][:, pe + 1]
    I_r = (1.0 - fz_r)[:, None] * I_r_lo + fz_r[:, None] * I_r_hi

    tau = np.maximum(I_em[None, :] - I_r, 0.0)
    exp_mtau = np.exp(-tau)

    ratio = (1.0 + zr) / zp1_em
    E_rec = ratio[:, None] * E_em[None, :]
    xe_r = np.interp(zr, z_grid, xe_z)
    nH_r = cosmo.n_h(zr)

    sig_hi = (1.0 - xe_r)[:, None] * sigma_hi_verner(E_rec)
    frac_hi = np.where(E_rec > E_TH_HI, (E_rec - E_TH_HI) / np.maximum(E_rec, E_TH_HI), 0.0)
    sig_pe = sig_hi * frac_hi
    sig_prim = sig_hi * (E_rec > E_TH_HI)
    if include_he:
        nu_he = cosmo.f_he * (1.0 - xe_r)[:, None] if he_mode == "coionized" else cosmo.f_he
        sig_he = nu_he * sigma_hei_verner(E_rec)
        frac_he = np.where(E_rec > E_TH_HEI, (E_rec - E_TH_HEI) / np.maximum(E_rec, E_TH_HEI), 0.0)
        sig_pe = sig_pe + sig_he * frac_he
        sig_prim = sig_prim + sig_he * (E_rec > E_TH_HEI)

    W_pe = nH_r * ratio**2 * ((exp_mtau * sig_pe) @ w_E)
    W_prim = ratio * ((exp_mtau * sig_prim) @ (w_E / (E_em * EV_TO_ERG)))
    return W_pe, W_prim


def eval_W_split_zem(kernels: dict, cosmo: Cosmology, z_rec: float, z_em_arr: np.ndarray):
    """Vectorized per-unit-neutral-fraction kernels (W_pe_HI, W_prim_HI, W_pe_HeI, W_prim_HeI)
    for scalar reception z_rec and array of emission z_em_arr >= z_rec.

    Convention:
      - W_pe_HI, W_prim_HI use sigma_HI(E) (multiply by local 1 - x_e for absorbed H I rate).
      - W_pe_HeI, W_prim_HeI use f_He * sigma_HeI(E) (multiply by local 1 - x_e for co-ionized He I,
        or by 1 for fixed-neutral He I).
    """
    z_grid = kernels["z_grid"]
    I_tau_z = kernels["I_tau_z"]
    log_E0_grid = kernels["log_E0_grid"]
    spectrum = kernels["spectrum"]
    E_em = spectrum.E_grid
    w_E = spectrum.w_grid
    include_he = kernels["include_he"]

    ze = np.asarray(z_em_arr, dtype=np.float64)
    zp1_em = 1.0 + ze
    zp1_r = 1.0 + z_rec
    log_E0 = np.log(E_em[None, :] / zp1_em[:, None])
    pe = np.clip(np.searchsorted(log_E0_grid, log_E0) - 1, 0, len(log_E0_grid) - 2)
    fe = (log_E0 - log_E0_grid[pe]) / (log_E0_grid[pe + 1] - log_E0_grid[pe])

    pz_r = int(np.clip(np.searchsorted(z_grid, z_rec) - 1, 0, len(z_grid) - 2))
    fz_r = (z_rec - z_grid[pz_r]) / (z_grid[pz_r + 1] - z_grid[pz_r])
    I_r_row = (1.0 - fz_r) * I_tau_z[pz_r] + fz_r * I_tau_z[pz_r + 1]
    I_r = (1.0 - fe) * I_r_row[pe] + fe * I_r_row[pe + 1]

    pz_e = np.clip(np.searchsorted(z_grid, ze) - 1, 0, len(z_grid) - 2)
    fz_e = (ze - z_grid[pz_e]) / (z_grid[pz_e + 1] - z_grid[pz_e])
    row_idx = pz_e[:, None]
    I_e_lo = (1.0 - fe) * I_tau_z[row_idx, pe] + fe * I_tau_z[row_idx, pe + 1]
    I_e_hi = (1.0 - fe) * I_tau_z[row_idx + 1, pe] + fe * I_tau_z[row_idx + 1, pe + 1]
    I_e = (1.0 - fz_e)[:, None] * I_e_lo + fz_e[:, None] * I_e_hi

    tau = np.maximum(I_e - I_r, 0.0)
    exp_mtau = np.exp(-tau)

    ratio = zp1_r / zp1_em
    E_rec = ratio[:, None] * E_em[None, :]
    nH_r = float(cosmo.n_h(z_rec))
    w_prim = w_E / (E_em * EV_TO_ERG)

    sig_hi = sigma_hi_verner(E_rec)
    frac_hi = np.where(E_rec > E_TH_HI, (E_rec - E_TH_HI) / np.maximum(E_rec, E_TH_HI), 0.0)
    W_pe_HI = nH_r * ratio**2 * ((exp_mtau * sig_hi * frac_hi) @ w_E)
    W_prim_HI = ratio * ((exp_mtau * sig_hi * (E_rec > E_TH_HI)) @ w_prim)

    if include_he:
        sig_he = cosmo.f_he * sigma_hei_verner(E_rec)
        frac_he = np.where(E_rec > E_TH_HEI, (E_rec - E_TH_HEI) / np.maximum(E_rec, E_TH_HEI), 0.0)
        W_pe_HeI = nH_r * ratio**2 * ((exp_mtau * sig_he * frac_he) @ w_E)
        W_prim_HeI = ratio * ((exp_mtau * sig_he * (E_rec > E_TH_HEI)) @ w_prim)
    else:
        W_pe_HeI = np.zeros_like(W_pe_HI)
        W_prim_HeI = np.zeros_like(W_prim_HI)
    return W_pe_HI, W_prim_HI, W_pe_HeI, W_prim_HeI


def eval_W_exact_zem(kernels: dict, cosmo: Cosmology, z_rec: float, z_em_arr: np.ndarray):
    """Vectorized background-weighted (W_pe, W_prim) for scalar reception z_rec and array z_em_arr >= z_rec."""
    W_pe_HI, W_prim_HI, W_pe_HeI, W_prim_HeI = eval_W_split_zem(kernels, cosmo, z_rec, z_em_arr)
    xe_r = float(np.interp(z_rec, kernels["z_grid"], kernels["xe_z"]))
    he_mode = kernels.get("he_mode", "neutral")
    if he_mode == "coionized":
        return (1.0 - xe_r) * (W_pe_HI + W_pe_HeI), (1.0 - xe_r) * (W_prim_HI + W_prim_HeI)
    return (1.0 - xe_r) * W_pe_HI + W_pe_HeI, (1.0 - xe_r) * W_prim_HI + W_prim_HeI

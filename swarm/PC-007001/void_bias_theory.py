"""First-principles theory for the effective bias of galaxy/halo tracers inside cosmic voids.

All inputs are standard flat-LambdaCDM cosmological parameters, published unconditional
halo mass functions (Press-Schechter 1974, Sheth-Tormen 1999/2002, Tinker et al. 2008/2010,
Watson et al. 2013 FoF), and optional published Halo Occupation Distributions (HODs).
ZERO parameters are tuned to cosmic void bias measurements or void simulations.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Callable, Optional

import numpy as np
from scipy import integrate, optimize, special
from scipy.interpolate import CubicSpline, RectBivariateSpline

RHO_CRIT_0_H2 = 2.77536627e11  # h^2 M_sun / Mpc^3
DELTA_SC_EDS = 3.0 / 20.0 * (12.0 * math.pi) ** (2.0 / 3.0)  # 1.6864701998


@dataclass(frozen=True)
class Cosmology:
    """Flat LambdaCDM cosmology."""
    name: str
    Omega_m: float
    Omega_b: float
    h: float
    n_s: float
    sigma_8: float
    T_cmb: float = 2.7255

    @property
    def Omega_L(self) -> float:
        return 1.0 - self.Omega_m

    @property
    def rho_m0(self) -> float:
        """Mean comoving matter density in h^2 M_sun / Mpc^3 (M in M_sun/h, R in Mpc/h)."""
        return self.Omega_m * RHO_CRIT_0_H2

    def E2(self, a: float) -> float:
        return self.Omega_m / (a ** 3) + self.Omega_L

    def Omega_m_z(self, z: float) -> float:
        a = 1.0 / (1.0 + z)
        return (self.Omega_m / (a ** 3)) / self.E2(a)

    def delta_sc_z(self, z: float) -> float:
        """Kitayama & Suto (1996) weak Omega_m(z) correction to EdS delta_sc."""
        return DELTA_SC_EDS * (1.0 + 0.0123 * math.log10(self.Omega_m_z(z)))

    def radius_from_mass(self, M_msun_h: np.ndarray | float) -> np.ndarray | float:
        return (3.0 * M_msun_h / (4.0 * math.pi * self.rho_m0)) ** (1.0 / 3.0)

    def mass_from_radius(self, R_mpc_h: np.ndarray | float) -> np.ndarray | float:
        return (4.0 / 3.0) * math.pi * self.rho_m0 * (R_mpc_h ** 3)


WMAP7_CODECS = Cosmology("WMAP7_CoDECS", 0.2711, 0.0451, 0.703, 0.96, 0.809)
PLANCK18_DESI = Cosmology("Planck18_DESI_2610", 0.31, 0.049, 0.678, 0.965, 0.81)
FLAGSHIP_EUCLID = Cosmology("Flagship_Euclid", 0.319, 0.049, 0.67, 0.96, 0.83)
L1000W_TINKER10 = Cosmology("L1000W_Tinker10", 0.27, 0.044, 0.70, 0.95, 0.79)


def growth_factor_and_rate(cosmo: Cosmology, z: float) -> tuple[float, float]:
    """Exact flat-LambdaCDM linear growth factor D(z) normalized to D(0)=1, and f(z)=dlnD/dlna."""
    def _unnorm(a: float) -> tuple[float, float]:
        E = math.sqrt(cosmo.E2(a))
        val, _ = integrate.quad(
            lambda x: 1.0 / (x * math.sqrt(cosmo.E2(x))) ** 3,
            0.0, a, epsabs=1e-13, epsrel=1e-12, limit=200,
        )
        D = 2.5 * cosmo.Omega_m * E * val
        dlnE_dlna = -1.5 * cosmo.Omega_m / (a ** 3 * cosmo.E2(a))
        f = dlnE_dlna + 2.5 * cosmo.Omega_m / (D * a ** 2 * cosmo.E2(a))
        return D, f

    D0, _ = _unnorm(1.0)
    Dz, fz = _unnorm(1.0 / (1.0 + z))
    return Dz / D0, fz


def eisenstein_hu_transfer_nowiggle(k_h_mpc: np.ndarray, cosmo: Cosmology) -> np.ndarray:
    """Eisenstein & Hu (1998, astro-ph/9709112) Eqs. (28)-(31) smooth transfer function."""
    om0, ob0, h = cosmo.Omega_m, cosmo.Omega_b, cosmo.h
    theta = cosmo.T_cmb / 2.7
    omh2, obh2, fb = om0 * h * h, ob0 * h * h, ob0 / om0
    s = 44.5 * math.log(9.83 / omh2) / math.sqrt(1.0 + 10.0 * (obh2 ** 0.75))
    alpha_gamma = (
        1.0
        - 0.328 * math.log(431.0 * omh2) * fb
        + 0.38 * math.log(22.3 * omh2) * (fb ** 2)
    )
    k_mpc = k_h_mpc * h
    gamma_eff = om0 * h * (alpha_gamma + (1.0 - alpha_gamma) / (1.0 + (0.43 * k_mpc * s) ** 4))
    q = k_h_mpc * (theta ** 2) / gamma_eff
    L0 = np.log(2.0 * math.e + 1.8 * q)
    C0 = 14.2 + 731.0 / (1.0 + 62.5 * q)
    return L0 / (L0 + C0 * (q ** 2))


def eisenstein_hu_transfer_wiggle(k_h_mpc: np.ndarray, cosmo: Cosmology) -> np.ndarray:
    """Eisenstein & Hu (1998, astro-ph/9709112) full BAO-wiggle transfer function (Eqs. 1-24)."""
    om0, ob0, h = cosmo.Omega_m, cosmo.Omega_b, cosmo.h
    oc0 = om0 - ob0
    omh2, obh2 = om0 * h * h, ob0 * h * h
    fb, fc = ob0 / om0, oc0 / om0
    theta = cosmo.T_cmb / 2.7
    k = k_h_mpc * h  # 1/Mpc

    z_eq = 2.50e4 * omh2 * (theta ** -4)
    k_eq = 7.46e-2 * omh2 * (theta ** -2)
    b1_d = 0.313 * (omh2 ** -0.419) * (1.0 + 0.607 * (omh2 ** 0.674))
    b2_d = 0.238 * (omh2 ** 0.223)
    z_d = 1291.0 * (omh2 ** 0.251) / (1.0 + 0.659 * (omh2 ** 0.828)) * (1.0 + b1_d * (obh2 ** b2_d))
    R_eq = 31.5 * obh2 * (theta ** -4) * (1000.0 / z_eq)
    R_d = 31.5 * obh2 * (theta ** -4) * (1000.0 / z_d)
    s = (2.0 / (3.0 * k_eq)) * math.sqrt(6.0 / R_eq) * math.log(
        (math.sqrt(1.0 + R_d) + math.sqrt(R_d + R_eq)) / (1.0 + math.sqrt(R_eq))
    )
    k_silk = 1.6 * (obh2 ** 0.52) * (omh2 ** 0.73) * (1.0 + (10.4 * omh2) ** -0.95)
    q = k / (13.41 * k_eq)

    def T0_tilde(a_c: float, b_c: float) -> np.ndarray:
        L = np.log(math.e + 1.8 * b_c * q)
        C = 14.2 / a_c + 386.0 / (1.0 + 69.9 * (q ** 1.08))
        return L / (L + C * q * q)

    a1 = (46.9 * omh2) ** 0.670 * (1.0 + (32.1 * omh2) ** -0.532)
    a2 = (12.0 * omh2) ** 0.424 * (1.0 + (45.0 * omh2) ** -0.582)
    alpha_c = (a1 ** (-fb)) * (a2 ** (-(fb ** 3)))
    b1_c = 0.944 / (1.0 + (458.0 * omh2) ** -0.708)
    b2_c = (0.395 * omh2) ** -0.0266
    beta_c = 1.0 / (1.0 + b1_c * ((fc ** b2_c) - 1.0))
    f = 1.0 / (1.0 + (k * s / 5.4) ** 4)
    Tc = f * T0_tilde(1.0, beta_c) + (1.0 - f) * T0_tilde(alpha_c, beta_c)

    y = (1.0 + z_eq) / (1.0 + z_d)
    sy = math.sqrt(1.0 + y)
    Gy = y * (-6.0 * sy + (2.0 + 3.0 * y) * math.log((sy + 1.0) / (sy - 1.0)))
    alpha_b = 2.07 * k_eq * s * ((1.0 + R_d) ** -0.75) * Gy
    beta_b = 0.5 + fb + (3.0 - 2.0 * fb) * math.sqrt((17.2 * omh2) ** 2 + 1.0)
    beta_node = 8.41 * (omh2 ** 0.435)
    ks = k * s
    s_tilde = s / ((1.0 + (beta_node / np.maximum(ks, 1e-12)) ** 3) ** (1.0 / 3.0))
    j0 = np.sinc(k * s_tilde / math.pi)
    Tb = (
        T0_tilde(1.0, 1.0) / (1.0 + (ks / 5.2) ** 2)
        + alpha_b / (1.0 + (beta_b / np.maximum(ks, 1e-12)) ** 3) * np.exp(-(k / k_silk) ** 1.4)
    ) * j0
    return fb * Tb + fc * Tc


def top_hat_window(x: np.ndarray) -> np.ndarray:
    x = np.asarray(x, dtype=float)
    out = np.empty_like(x)
    small = np.abs(x) < 1e-3
    xs = x[small]
    out[small] = 1.0 - xs ** 2 / 10.0 + xs ** 4 / 280.0 - xs ** 6 / 15120.0
    xl = x[~small]
    out[~small] = 3.0 * (np.sin(xl) - xl * np.cos(xl)) / (xl ** 3)
    return out


class LinearPowerSpectrum:
    """Normalized linear matter power spectrum at z=0 with fast splines for sigma^2(R) and S_cross."""

    def __init__(
        self,
        cosmo: Cosmology,
        k_min: float = 1e-5,
        k_max: float = 1e3,
        n_k: int = 4096,
        transfer: str = "eh98_nowiggle",
    ):
        self.cosmo = cosmo
        self.transfer = transfer
        self.lnk = np.linspace(math.log(k_min), math.log(k_max), n_k)
        self.k = np.exp(self.lnk)
        self.dlnk = self.lnk[1] - self.lnk[0]
        if transfer == "eh98_nowiggle":
            T = eisenstein_hu_transfer_nowiggle(self.k, cosmo)
        elif transfer == "eh98_wiggle":
            T = eisenstein_hu_transfer_wiggle(self.k, cosmo)
        else:
            raise ValueError(f"Unknown transfer: {transfer}")
        P_un = (self.k ** cosmo.n_s) * (T ** 2)
        Delta2_un = (self.k ** 3) * P_un / (2.0 * math.pi ** 2)
        w8 = top_hat_window(self.k * 8.0)
        sig8_un2 = np.trapezoid(Delta2_un * (w8 ** 2), self.lnk)
        self.norm = (cosmo.sigma_8 ** 2) / sig8_un2
        self.Delta2 = self.norm * Delta2_un
        self.P = self.norm * P_un
        self._w = self.Delta2 * self.dlnk
        self._w[0] *= 0.5
        self._w[-1] *= 0.5

        # Fast 1D spline for ln sigma^2(ln R)
        self._lnR = np.linspace(math.log(0.05), math.log(500.0), 260)
        Wg = top_hat_window(np.exp(self._lnR)[:, None] * self.k[None, :])
        sig2_g = (Wg ** 2) @ self._w
        self._cs_lnsig2 = CubicSpline(self._lnR, np.log(sig2_g))
        self._dln_sig2 = self._cs_lnsig2.derivative()

        # Fast 2D splines for S_cross(r=0; R1, R2) and volume-averaged S_cross_vol(R1, R2)
        self._lnR1 = np.linspace(math.log(0.05), math.log(40.0), 72)
        self._lnR2 = np.linspace(math.log(3.0), math.log(200.0), 60)
        W1 = top_hat_window(np.exp(self._lnR1)[:, None] * self.k[None, :])
        W2 = top_hat_window(np.exp(self._lnR2)[:, None] * self.k[None, :])
        self._sp_Sx0 = RectBivariateSpline(self._lnR1, self._lnR2, (W1 * self._w[None, :]) @ W2.T)
        self._sp_Sxv = RectBivariateSpline(self._lnR1, self._lnR2, (W1 * self._w[None, :]) @ (W2 ** 2).T)
        # Precompute compact 320-point k-grid for ultra-fast S_cross_shell (k in [1e-4, 8.0], exact to < 1e-5)
        self._lnk_sh = np.linspace(math.log(1e-4), math.log(8.0), 320)
        self._k_sh = np.exp(self._lnk_sh)
        dlnk_sh = self._lnk_sh[1] - self._lnk_sh[0]
        T_sh = eisenstein_hu_transfer_nowiggle(self._k_sh, cosmo) if transfer == "eh98_nowiggle" else eisenstein_hu_transfer_wiggle(self._k_sh, cosmo)
        D2_sh = self.norm * (self._k_sh ** 3) * (self._k_sh ** cosmo.n_s) * (T_sh ** 2) / (2.0 * math.pi ** 2)
        self._w_sh = D2_sh * dlnk_sh
        self._w_sh[0] *= 0.5
        self._w_sh[-1] *= 0.5

    def sigma2_exact(self, R: np.ndarray | float) -> np.ndarray | float:
        scalar = np.ndim(R) == 0
        Ra = np.atleast_1d(np.asarray(R, dtype=float))
        W = top_hat_window(Ra[:, None] * self.k[None, :])
        val = (W ** 2) @ self._w
        return float(val[0]) if scalar else val

    def sigma2(self, R: np.ndarray | float) -> np.ndarray | float:
        scalar = np.ndim(R) == 0
        Ra = np.atleast_1d(np.asarray(R, dtype=float))
        if np.all((Ra >= 0.05) & (Ra <= 500.0)):
            val = np.exp(self._cs_lnsig2(np.log(Ra)))
        else:
            val = self.sigma2_exact(Ra)
        return float(val[0]) if scalar else val

    def sigma_and_dlnsig_dlnM(self, M: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        R = self.cosmo.radius_from_mass(M)
        lnR = np.log(R)
        return np.sqrt(np.exp(self._cs_lnsig2(lnR))), np.abs(self._dln_sig2(lnR)) / 6.0

    def S_cross_r0(self, Rh: np.ndarray, RL: float) -> np.ndarray:
        if 3.0 <= RL <= 200.0 and np.all((Rh >= 0.05) & (Rh <= 40.0)):
            return self._sp_Sx0(np.log(Rh), math.log(RL), grid=False)
        km = (self._k_sh * RL) <= 35.0
        k_sub = self._k_sh[km]
        W1 = top_hat_window(np.asarray(Rh)[:, None] * k_sub[None, :])
        W2 = top_hat_window(RL * k_sub)
        return W1 @ (self._w_sh[km] * W2)

    def S_cross_vol(self, Rh: np.ndarray, RL: float) -> np.ndarray:
        if 3.0 <= RL <= 200.0 and np.all((Rh >= 0.05) & (Rh <= 40.0)):
            return self._sp_Sxv(np.log(Rh), math.log(RL), grid=False)
        km = (self._k_sh * RL) <= 35.0
        k_sub = self._k_sh[km]
        W1 = top_hat_window(np.asarray(Rh)[:, None] * k_sub[None, :])
        W2 = top_hat_window(RL * k_sub)
        return W1 @ (self._w_sh[km] * (W2 ** 2))

    def S_cross_shell(self, Rh: np.ndarray, RL: float, u_pts: np.ndarray) -> np.ndarray:
        """Exact <delta_L(r=u*RL; Rh) Delta_L(RL)> for u in [0,1]. Shape (len(u), len(Rh))."""
        km = (self._k_sh * RL) <= 35.0
        k_sub = self._k_sh[km]
        W1 = top_hat_window(np.asarray(Rh)[None, :] * k_sub[:, None])
        W2 = top_hat_window(RL * k_sub)
        j0 = np.sinc((u_pts * RL)[:, None] * k_sub[None, :] / math.pi)
        return (j0 * (self._w_sh[km] * W2)[None, :]) @ W1


# --- Exact flat-LambdaCDM spherical evolution ---

def spherical_delta_L_from_E_exact(delta_E: float, cosmo: Cosmology, z: float, a_init: float = 1e-4) -> float:
    """Exact flat-LambdaCDM spherical-shell mapping returning delta_L(z=0) for delta_E at z."""
    if abs(delta_E) < 1e-10:
        return delta_E / growth_factor_and_rate(cosmo, z)[0]
    a_target = 1.0 / (1.0 + z)
    Dz, _ = growth_factor_and_rate(cosmo, z)
    D0_unnorm, _ = integrate.quad(
        lambda x: 1.0 / (x * math.sqrt(cosmo.E2(x))) ** 3, 0.0, 1.0, epsabs=1e-13, epsrel=1e-12
    )
    D_ai_over_D0 = a_init / (2.5 * cosmo.Omega_m * D0_unnorm)
    om, ol = cosmo.Omega_m, cosmo.Omega_L

    def delta_E_of_dL0(dL0: float) -> float:
        di = dL0 * D_ai_over_D0
        R0 = a_init * (1.0 - di / 3.0)
        dR_da0 = 1.0 - (2.0 / 3.0) * di
        v0 = a_init * math.sqrt(cosmo.E2(a_init)) * dR_da0
        def rhs(u: float, st: np.ndarray) -> list[float]:
            R, v = st[0], st[1]
            a = math.exp(u)
            E = math.sqrt(om / (a ** 3) + ol)
            return [v / E, (-0.5 * om / (R * R) + ol * R) / E]
        sol = integrate.solve_ivp(rhs, (math.log(a_init), math.log(a_target)), [R0, v0],
                                method="DOP853", rtol=1e-10, atol=1e-12)
        Rf = sol.y[0, -1]
        return 1e9 if Rf <= 0 else (a_target / Rf) ** 3 - 1.0

    guess_L0 = 1.594 * (1.0 - (1.0 + delta_E) ** (-1.0 / 1.594)) / Dz
    if delta_E < 0:
        lo, hi = min(guess_L0 * 1.4, guess_L0 - 0.5), min(0.0, guess_L0 * 0.6 + 0.1)
        if delta_E_of_dL0(hi) < delta_E:
            hi = 0.0
        while delta_E_of_dL0(lo) > delta_E:
            lo *= 1.5
    else:
        lo, hi = max(0.0, guess_L0 * 0.6 - 0.1), max(guess_L0 * 1.4, guess_L0 + 0.5)
        while delta_E_of_dL0(hi) < delta_E:
            hi *= 1.3
    return optimize.brentq(lambda x: delta_E_of_dL0(x) - delta_E, lo, hi, xtol=1e-9, rtol=1e-9)


def spherical_delta_L_from_E_eds(delta_E: float) -> float:
    """Exact Einstein-de Sitter parametric spherical mapping delta_L(z) from delta_E at z."""
    if abs(delta_E) < 1e-8:
        return delta_E - (17.0 / 21.0) * delta_E ** 2
    if delta_E < 0:
        th = optimize.brentq(
            lambda t: 4.5 * (math.sinh(t) - t) ** 2 / (math.cosh(t) - 1.0) ** 3 - (1.0 + delta_E),
            1e-4, 25.0, xtol=1e-12,
        )
        return -0.15 * (6.0 * (math.sinh(th) - th)) ** (2.0 / 3.0)
    th = optimize.brentq(
        lambda t: 4.5 * (t - math.sin(t)) ** 2 / (1.0 - math.cos(t)) ** 3 - (1.0 + delta_E),
        1e-4, 2.0 * math.pi - 1e-6, xtol=1e-12,
    )
    return 0.15 * (6.0 * (th - math.sin(th))) ** (2.0 / 3.0)


def spherical_delta_L_from_E_bernardeau(delta_E: float, C: float = 1.594) -> float:
    return C * (1.0 - (1.0 + delta_E) ** (-1.0 / C))


def make_delta_L_interpolator(cosmo: Cosmology, z: float) -> CubicSpline:
    """Interpolator returning exact flat-LambdaCDM delta_L(z) = D(z) * delta_L0(delta_E, z)."""
    Dz, _ = growth_factor_and_rate(cosmo, z)
    dE_grid = np.concatenate([
        -1.0 + np.geomspace(0.015, 0.25, 24),
        np.linspace(-0.74, 0.0, 26),
        np.linspace(0.02, 2.0, 22),
    ])
    dL_grid = np.array([Dz * spherical_delta_L_from_E_exact(float(d), cosmo, z) for d in dE_grid])
    return CubicSpline(dE_grid, dL_grid)


# --- Published unconditional HMFs and linear PBS biases ---

def f_PS(nu: np.ndarray) -> np.ndarray:
    return np.sqrt(2.0 / math.pi) * np.exp(-0.5 * nu ** 2)


def f_ST(nu: np.ndarray, A: float = 0.3222, p: float = 0.3, q: float = 0.707) -> np.ndarray:
    return A * np.sqrt(2.0 * q / math.pi) * (1.0 + (q * nu ** 2) ** (-p)) * np.exp(-0.5 * q * nu ** 2)


def tinker08_fsigma(sigma: np.ndarray, z: float, Delta: float = 200.0) -> np.ndarray:
    """Tinker et al. (2008, arXiv:0803.2706) Table 2 parameters for Delta=200m."""
    if Delta == 200.0:
        A0, a0, b0, c0 = 0.186, 1.47, 2.57, 1.19
    elif Delta == 300.0:
        A0, a0, b0, c0 = 0.200, 1.52, 2.25, 1.27
    else:
        raise ValueError(f"Unsupported Delta={Delta}")
    alpha = 10.0 ** (-(0.75 / math.log10(Delta / 75.0)) ** 1.2)
    A = A0 * (1.0 + z) ** (-0.14)
    a = a0 * (1.0 + z) ** (-0.06)
    b = b0 * (1.0 + z) ** (-alpha)
    return A * ((sigma / b) ** (-a) + 1.0) * np.exp(-c0 / (sigma ** 2))


def watson13_fof_fsigma(sigma: np.ndarray) -> np.ndarray:
    """Watson et al. (2013, arXiv:1212.0095) universal FoF (b=0.2) multiplicity."""
    A, a, b, c = 0.282, 2.163, 1.406, 1.210
    return A * ((b / sigma) ** a + 1.0) * np.exp(-c / (sigma ** 2))


def tinker10_bias(nu: np.ndarray, delta_c: float = DELTA_SC_EDS, Delta: float = 200.0) -> np.ndarray:
    """Tinker et al. (2010, arXiv:1001.3162) Eq. (6) large-scale Eulerian halo bias."""
    y = math.log10(Delta)
    A = 1.0 + 0.24 * y * math.exp(-((4.0 / y) ** 4))
    a = 0.44 * y - 0.88
    B, b = 0.183, 1.5
    C = 0.019 + 0.107 * y + 0.19 * math.exp(-((4.0 / y) ** 4))
    c = 2.4
    return 1.0 - A * (nu ** a) / (nu ** a + delta_c ** a) + B * (nu ** b) + C * (nu ** c)


def hmf_fsigma_and_b1b2(
    sig_z: np.ndarray, z: float, delta_c: float, model: str
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return (f(sigma), b1_L, b2_L) for unconditional HMF model.

    Exact PBS derivatives:
      b1_L = -(1/dc) dln f(nu) / dln nu   (wait: for dn/dlnM = (rho/M) f_sig |dlnsig/dlnM|,
             where f_sig = nu f(nu), b1_L = -(1/dc) dln f_sig / dln nu = (1/dc) dln f_sig / dln sig!)
      b2_L = (1/f_sig) * d^2 f_sig / d(delta_L)^2 evaluated at delta_L=0, with sig_t = sig * dc/(dc - dL).
    """
    nu = delta_c / sig_z
    if model == "PS":
        fsig = nu * f_PS(nu)
        b1_L = (nu ** 2 - 1.0) / delta_c
        b2_L = (nu ** 4 - 3.0 * nu ** 2) / (delta_c ** 2)
    elif model == "ST99":
        p, q = 0.3, 0.707
        fsig = nu * f_ST(nu, p=p, q=q)
        qn2 = q * nu ** 2
        b1_L = (qn2 - 1.0) / delta_c + (2.0 * p / delta_c) / (1.0 + qn2 ** p)
        # Exact Sheth-Tormen (1999) / Scoccimarro et al. (2001) Eq. (17) b2_L:
        b2_L = (
            (qn2 ** 2 - 3.0 * qn2) / (delta_c ** 2)
            + (2.0 * p / (delta_c ** 2)) * (2.0 * qn2 + 2.0 * p - 1.0) / (1.0 + qn2 ** p)
        )
    elif model == "Tinker08":
        fsig = tinker08_fsigma(sig_z, z, 200.0)
        b1_L = tinker10_bias(DELTA_SC_EDS / sig_z, DELTA_SC_EDS, 200.0) - 1.0
        # Exact numerical PBS b2_L of Tinker08 f_sig(sig * dc/(dc - dL))
        eps = 1e-3
        fp = tinker08_fsigma(sig_z * delta_c / (delta_c - eps), z, 200.0)
        fm = tinker08_fsigma(sig_z * delta_c / (delta_c + eps), z, 200.0)
        b2_L = (fp - 2.0 * fsig + fm) / (eps ** 2 * fsig)
    elif model == "Watson13_FoF":
        fsig = watson13_fof_fsigma(sig_z)
        a, b, c = 2.163, 1.406, 1.210
        x = (b / sig_z) ** a
        b1_L = (-a * x / (x + 1.0) + 2.0 * c / (sig_z ** 2)) / delta_c
        eps = 1e-3
        fp = watson13_fof_fsigma(sig_z * delta_c / (delta_c - eps))
        fm = watson13_fof_fsigma(sig_z * delta_c / (delta_c + eps))
        b2_L = (fp - 2.0 * fsig + fm) / (eps ** 2 * fsig)
    else:
        raise ValueError(f"Unknown HMF model: {model}")
    return fsig, b1_L, b2_L


# --- HOD definitions ---

@dataclass(frozen=True)
class HOD:
    name: str
    M_min: float = 1e12          # M_sun / h
    sigma_logM: float = 0.0      # dex (0 = sharp threshold)
    M_1: float = 1e14            # M_sun / h
    alpha: float = 1.0
    kappa: float = 0.0
    has_satellites: bool = False
    f_ic: float = 1.0
    gamma_ab: float = 0.0        # optional assembly bias: d log10 M_cut = gamma_ab * delta_L(z)

    def n_cen_sat(self, M: np.ndarray, delta_L_z: float = 0.0) -> tuple[np.ndarray, np.ndarray]:
        M_cut = self.M_min * (10.0 ** (self.gamma_ab * delta_L_z))
        if self.sigma_logM <= 0.0:
            nc = np.where(M >= M_cut, self.f_ic, 0.0)
        else:
            nc = 0.5 * self.f_ic * special.erfc(np.log10(M_cut / M) / (math.sqrt(2.0) * self.sigma_logM))
        if self.has_satellites:
            diff = np.maximum(M - self.kappa * M_cut, 0.0)
            ns = nc * ((diff / self.M_1) ** self.alpha)
        else:
            ns = np.zeros_like(M)
        return nc, ns

    def mean_N(self, M: np.ndarray, delta_L_z: float = 0.0) -> np.ndarray:
        nc, ns = self.n_cen_sat(M, delta_L_z)
        return nc + ns

    def mean_N2(self, M: np.ndarray, delta_L_z: float = 0.0) -> np.ndarray:
        """Exact second moment for Zheng07: Bernoulli N_c, Poisson(lam) N_s given N_c=1."""
        nc, ns = self.n_cen_sat(M, delta_L_z)
        out = np.copy(nc)
        ok = nc > 0
        lam = np.zeros_like(M)
        lam[ok] = ns[ok] / nc[ok]
        out[ok] = nc[ok] * (1.0 + 3.0 * lam[ok] + lam[ok] ** 2)
        return out


# --- Core void tracer bias engine ---

def _mass_grid(hod: HOD, n_mass: int = 500, logM_max: float = 16.0) -> tuple[np.ndarray, np.ndarray]:
    if hod.sigma_logM <= 0.0 and hod.gamma_ab == 0.0:
        logM_lo = math.log10(hod.M_min)
    elif hod.sigma_logM <= 0.0:
        logM_lo = math.log10(hod.M_min) - max(0.5, abs(hod.gamma_ab) * 2.5)
    else:
        logM_lo = math.log10(hod.M_min) - 4.5 * hod.sigma_logM - 0.1 - abs(hod.gamma_ab) * 2.0
    lnM = np.linspace(logM_lo * math.log(10.0), logM_max * math.log(10.0), n_mass)
    return lnM, np.exp(lnM)


def compute_tracer_curve(
    lps: LinearPowerSpectrum,
    z: float,
    hod: HOD,
    dE_grid: np.ndarray,
    R_E: float,
    model: str = "Tinker08",
    cond_mode: str = "SU",
    dL_fn: Optional[CubicSpline] = None,
    n_mass: int = 500,
    n_u: int = 12,
    include_rsd: bool = False,
    rsd_mode: str = "nonlinear",
) -> dict[str, np.ndarray | float]:
    """Evaluate unconditional stats + conditional delta_tr(dE), F_shot(dE) on dE_grid."""
    if dL_fn is None:
        dL_fn = make_delta_L_interpolator(lps.cosmo, z)
    Dz, fz = growth_factor_and_rate(lps.cosmo, z)
    dc = lps.cosmo.delta_sc_z(z)
    rho = lps.cosmo.rho_m0
    lnM, M = _mass_grid(hod, n_mass=n_mass)
    Rh = lps.cosmo.radius_from_mass(M)
    sig0, dlnsig = lps.sigma_and_dlnsig_dlnM(M)
    sig = sig0 * Dz
    S = sig ** 2

    fs0, b1_L_M, b2_L_M = hmf_fsigma_and_b1b2(sig, z, dc, model)
    dn0 = (rho / M) * fs0 * dlnsig
    nc0, ns0 = hod.n_cen_sat(M, 0.0)
    N0 = nc0 + ns0
    N2_0 = hod.mean_N2(M, 0.0)
    n_bar = float(np.trapezoid(dn0 * N0, lnM))
    b1_L_eff = float(np.trapezoid(dn0 * N0 * b1_L_M, lnM) / n_bar)
    b2_L_eff = float(np.trapezoid(dn0 * N0 * b2_L_M, lnM) / n_bar)
    b1_E = 1.0 + b1_L_eff
    b2_E = b2_L_eff + (8.0 / 21.0) * b1_L_eff
    f_sat0 = float(np.trapezoid(dn0 * ns0, lnM) / n_bar)
    F_shot0 = float(np.trapezoid(dn0 * N2_0, lnM) / n_bar)

    def fs_of_nut(nu_t: np.ndarray) -> np.ndarray:
        if model == "PS":
            return nu_t * f_PS(nu_t)
        elif model == "ST99":
            return nu_t * f_ST(nu_t)
        elif model == "Tinker08":
            return tinker08_fsigma(dc / nu_t, z, 200.0)
        elif model == "Watson13_FoF":
            return watson13_fof_fsigma(dc / nu_t)
        raise ValueError(model)

    if cond_mode == "ES_TH_volavg":
        ug, wg = np.polynomial.legendre.leggauss(n_u)
        u_gl = 0.5 * (ug + 1.0)
        w_gl = 0.5 * wg * (3.0 * u_gl ** 2)

    dL_grid = dL_fn(dE_grid)
    n_cond = np.empty_like(dE_grid)
    n2_cond = np.empty_like(dE_grid)

    for i, (dE, dL) in enumerate(zip(dE_grid, dL_grid)):
        if dE <= -1.0:
            n_cond[i], n2_cond[i] = 0.0, 0.0
            continue
        N_i = hod.mean_N(M, float(dL))
        N2_i = hod.mean_N2(M, float(dL))
        if cond_mode == "SU":
            dc_eff = dc - dL
            if dc_eff <= 0:
                n_cond[i], n2_cond[i] = 0.0, 0.0
                continue
            dnc = (1.0 + dE) * (rho / M) * fs_of_nut(dc_eff / sig) * dlnsig
            n_cond[i] = float(np.trapezoid(dnc * N_i, lnM))
            n2_cond[i] = float(np.trapezoid(dnc * N2_i, lnM))
        elif cond_mode == "ES_SK":
            RL = R_E * (1.0 + dE) ** (1.0 / 3.0)
            Sv = float(lps.sigma2(RL)) * (Dz ** 2)
            Sc = S - Sv
            ok = (Sc > 1e-12) & (dc - dL > 0)
            if not np.any(ok):
                n_cond[i], n2_cond[i] = 0.0, 0.0
                continue
            nu_t = (dc - dL) / np.sqrt(Sc[ok])
            dnc = (1.0 + dE) * (rho / M[ok]) * fs_of_nut(nu_t) * (S[ok] / Sc[ok]) * dlnsig[ok]
            n_cond[i] = float(np.trapezoid(dnc * N_i[ok], lnM[ok]))
            n2_cond[i] = float(np.trapezoid(dnc * N2_i[ok], lnM[ok]))
        elif cond_mode == "ES_TH_r0":
            RL = R_E * (1.0 + dE) ** (1.0 / 3.0)
            Sv = float(lps.sigma2(RL)) * (Dz ** 2)
            Sx = lps.S_cross_r0(Rh, RL) * (Dz ** 2)
            Sc = S - (Sx ** 2) / Sv
            mu = (Sx / Sv) * dL
            ok = (Sc > 1e-12) & (dc - mu > 0)
            if np.sum(ok) < 5:
                n_cond[i], n2_cond[i] = 0.0, 0.0
                continue
            dlnsc = np.abs(np.gradient(np.log(Sc[ok]), lnM[ok])) * 0.5
            dnc = (1.0 + dE) * (rho / M[ok]) * fs_of_nut((dc - mu[ok]) / np.sqrt(Sc[ok])) * dlnsc
            n_cond[i] = float(np.trapezoid(dnc * N_i[ok], lnM[ok]))
            n2_cond[i] = float(np.trapezoid(dnc * N2_i[ok], lnM[ok]))
        elif cond_mode == "ES_TH_volavg":
            RL = R_E * (1.0 + dE) ** (1.0 / 3.0)
            Sv = float(lps.sigma2(RL)) * (Dz ** 2)
            Sx_u = lps.S_cross_shell(Rh, RL, u_gl) * (Dz ** 2)
            nc_acc, n2_acc = 0.0, 0.0
            for j in range(n_u):
                Sc = S - (Sx_u[j] ** 2) / Sv
                mu = (Sx_u[j] / Sv) * dL
                ok = (Sc > 1e-12) & (dc - mu > 0)
                if np.sum(ok) < 5:
                    continue
                dlnsc = np.abs(np.gradient(np.log(Sc[ok]), lnM[ok])) * 0.5
                dnc = (1.0 + dE) * (rho / M[ok]) * fs_of_nut((dc - mu[ok]) / np.sqrt(Sc[ok])) * dlnsc
                nc_acc += w_gl[j] * float(np.trapezoid(dnc * N_i[ok], lnM[ok]))
                n2_acc += w_gl[j] * float(np.trapezoid(dnc * N2_i[ok], lnM[ok]))
            n_cond[i], n2_cond[i] = nc_acc, n2_acc
        elif cond_mode == "LGF":
            om_z = lps.cosmo.Omega_m_z(z)
            ol_z = 1.0 - om_z
            om_e = om_z * (1.0 + dE)
            gl = om_e / (om_e ** (4.0 / 7.0) - ol_z + (1.0 + 0.5 * om_e) * (1.0 + ol_z / 70.0))
            gg = om_z / (om_z ** (4.0 / 7.0) - ol_z + (1.0 + 0.5 * om_z) * (1.0 + ol_z / 70.0))
            sig_loc = sig * (gl / gg)
            dnc = (1.0 + dE) * (rho / M) * fs_of_nut(dc / sig_loc) * dlnsig
            n_cond[i] = float(np.trapezoid(dnc * N_i, lnM))
            n2_cond[i] = float(np.trapezoid(dnc * N2_i, lnM))
        else:
            raise ValueError(f"Unknown cond_mode: {cond_mode}")

    if include_rsd:
        # Spherical outflow along the line of sight expands apparent volume by (1 - (1/3)*f*Delta_eff)
        if rsd_mode == "linear":
            d_eff = dE_grid
        elif rsd_mode == "nonlinear":
            d_eff = dL_grid
        else:
            raise ValueError(rsd_mode)
        jac_z = np.maximum(1.0 - (1.0 / 3.0) * fz * d_eff, 0.2)
        n_cond = n_cond / jac_z
        n2_cond = n2_cond / jac_z

    delta_tr = n_cond / n_bar - 1.0
    F_shot = np.where(n_cond > 1e-18, n2_cond / np.maximum(n_cond, 1e-18), 1.0)
    return {
        "n_bar": n_bar,
        "b1_L": b1_L_eff,
        "b2_L": b2_L_eff,
        "b1_E": b1_E,
        "b2_E": b2_E,
        "f_sat0": f_sat0,
        "F_shot0": F_shot0,
        "fz": fz,
        "Dz": Dz,
        "dE_grid": dE_grid,
        "dL_grid": dL_grid,
        "n_cond": n_cond,
        "delta_tr": delta_tr,
        "F_shot": F_shot,
    }


def predict_void_bias(
    lps: LinearPowerSpectrum,
    z: float,
    hod: HOD,
    delta_tr_target: float,
    R_E: float,
    model: str = "Tinker08",
    cond_mode: str = "SU",
    pdf_type: str = "sph_gauss",
    dL_fn: Optional[CubicSpline] = None,
    n_mass: int = 500,
    n_dE: int = 240,
    n_u: int = 12,
    include_rsd: bool = False,
    rsd_mode: str = "nonlinear",
) -> dict[str, float]:
    """Full zero-tuning prediction of Delta_m and b_eff^v = Delta_tr / Delta_m at fixed (R_E, z)."""
    if dL_fn is None:
        dL_fn = make_delta_L_interpolator(lps.cosmo, z)
    dE_grid = np.linspace(-0.96, 0.50, n_dE)
    tc = compute_tracer_curve(
        lps, z, hod, dE_grid, R_E, model=model, cond_mode=cond_mode, dL_fn=dL_fn,
        n_mass=n_mass, n_u=n_u, include_rsd=include_rsd, rsd_mode=rsd_mode,
    )
    n_bar = float(tc["n_bar"])
    Dz = float(tc["Dz"])
    dL_grid = tc["dL_grid"]
    n_cond = tc["n_cond"]
    delta_tr = tc["delta_tr"]
    F_shot = tc["F_shot"]

    # Noiseless inversion
    dE_nl = float(np.interp(delta_tr_target, delta_tr, dE_grid))
    b_nl = delta_tr_target / dE_nl

    # Prior P(delta_E | R_E, z)
    if pdf_type == "lognormal":
        sig_E2 = float(lps.sigma2(R_E)) * (Dz ** 2)
        s2 = math.log(1.0 + sig_E2)
        log_p = -np.log(1.0 + dE_grid) - 0.5 * ((np.log(1.0 + dE_grid) + 0.5 * s2) ** 2) / s2
    elif pdf_type == "sph_gauss":
        # Conservation of probability with Eulerian volume weighting (Lam & Sheth 2008, arXiv:0805.1238):
        # P_E(dE) = G(dL / sigL) * |d(dL / sigL) / d(dE)| / (1 + dE)
        RL_g = R_E * (1.0 + dE_grid) ** (1.0 / 3.0)
        sigL = np.sqrt(lps.sigma2(RL_g)) * Dz
        nu_L = dL_grid / sigL
        dnu_ddE = np.gradient(nu_L, dE_grid)
        log_p = -0.5 * (nu_L ** 2) + np.log(np.maximum(np.abs(dnu_ddE), 1e-30)) - np.log(1.0 + dE_grid)
    else:
        raise ValueError(f"Unknown pdf_type: {pdf_type}")

    V_E = (4.0 * math.pi / 3.0) * (R_E ** 3)
    N_bar = n_bar * V_E
    N_obs = N_bar * (1.0 + delta_tr_target)
    mu = n_cond * V_E

    # Likelihood: exact Poisson (F_shot <= 1.005) or Negative Binomial matching exact E[N], Var[N]
    ll = np.empty_like(dE_grid)
    for i, (m, F) in enumerate(zip(mu, F_shot)):
        if m <= 1e-12:
            ll[i] = -1e12
        elif F <= 1.005:
            ll[i] = N_obs * math.log(m) - m - special.gammaln(N_obs + 1.0)
        else:
            r = m / (F - 1.0)
            p = 1.0 / F
            ll[i] = (
                special.gammaln(N_obs + r) - special.gammaln(r) - special.gammaln(N_obs + 1.0)
                + r * math.log(p) + N_obs * math.log(1.0 - p)
            )
    log_post = log_p + ll
    log_post -= np.max(log_post)
    post = np.exp(log_post)
    Z = float(np.trapezoid(post, dE_grid))
    post /= Z
    dE_mean = float(np.trapezoid(post * dE_grid, dE_grid))
    dE_std = float(math.sqrt(max(0.0, np.trapezoid(post * (dE_grid - dE_mean) ** 2, dE_grid))))
    cdf = integrate.cumulative_trapezoid(post, dE_grid, initial=0.0)
    dE_med = float(np.interp(0.5, cdf, dE_grid))

    # Closed-form linear-Gaussian SNR_0 approximation using unconditional Poisson variance F_shot / N_bar
    sig_m2 = float(lps.sigma2(R_E)) * (Dz ** 2)
    Fs_star = float(np.interp(dE_nl, dE_grid, F_shot))
    snr2 = (b_nl ** 2) * sig_m2 * N_bar / Fs_star
    b_snr = b_nl * (1.0 + 1.0 / snr2)

    return {
        "n_bar": n_bar,
        "N_bar": N_bar,
        "N_obs": N_obs,
        "b1_E": float(tc["b1_E"]),
        "b1_L": float(tc["b1_L"]),
        "b2_E": float(tc["b2_E"]),
        "b2_L": float(tc["b2_L"]),
        "f_sat0": float(tc["f_sat0"]),
        "F_shot0": float(tc["F_shot0"]),
        "F_shot_star": Fs_star,
        "sigma_m": math.sqrt(sig_m2),
        "delta_m_noiseless": dE_nl,
        "b_noiseless": b_nl,
        "delta_m_bayes_mean": dE_mean,
        "delta_m_bayes_med": dE_med,
        "delta_m_bayes_std": dE_std,
        "b_bayes_mean": delta_tr_target / dE_mean,
        "b_bayes_med": delta_tr_target / dE_med,
        "SNR_void": math.sqrt(snr2),
        "b_snr_approx": b_snr,
    }


def predict_radial_bias_profile(
    lps: LinearPowerSpectrum,
    z: float,
    hod: HOD,
    delta_E_shell_fn: Callable[[float], float],
    R_E: float,
    u_pts: np.ndarray,
    model: str = "Tinker08",
    dL_fn: Optional[CubicSpline] = None,
    n_mass: int = 400,
) -> dict[str, np.ndarray]:
    """Predict radial tracer contrast delta_tr(r) and bias b(r) = delta_tr(r)/delta_m(r) inside a void."""
    if dL_fn is None:
        dL_fn = make_delta_L_interpolator(lps.cosmo, z)
    Dz, _ = growth_factor_and_rate(lps.cosmo, z)
    dc = lps.cosmo.delta_sc_z(z)
    rho = lps.cosmo.rho_m0
    lnM, M = _mass_grid(hod, n_mass=n_mass)
    Rh = lps.cosmo.radius_from_mass(M)
    sig0, dlnsig = lps.sigma_and_dlnsig_dlnM(M)
    sig = sig0 * Dz
    S = sig ** 2
    fs0, _, _ = hmf_fsigma_and_b1b2(sig, z, dc, model)
    N0 = hod.mean_N(M, 0.0)
    n_bar = float(np.trapezoid((rho / M) * fs0 * dlnsig * N0, lnM))

    def fs_of_nut(nu_t: np.ndarray) -> np.ndarray:
        if model == "ST99":
            return nu_t * f_ST(nu_t)
        elif model == "Tinker08":
            return tinker08_fsigma(dc / nu_t, z, 200.0)
        elif model == "PS":
            return nu_t * f_PS(nu_t)
        return watson13_fof_fsigma(dc / nu_t)

    dE_arr = np.array([delta_E_shell_fn(float(u)) for u in u_pts])
    dL_arr = dL_fn(dE_arr)
    # Volume-averaged enclosed void matter contrast within the underdense interior (up to zero-crossing r_s)
    u_int = np.linspace(0.0, 1.0, 201)
    dE_prof_int = np.array([delta_E_shell_fn(float(ui)) for ui in u_int])
    pos_idx = np.where(dE_prof_int >= 0.0)[0]
    u_max = float(u_int[pos_idx[0]]) if len(pos_idx) > 0 and pos_idx[0] > 5 else 1.0
    u_sub = u_int[u_int <= u_max]
    dE_sub = dE_prof_int[u_int <= u_max]
    dE_void = float(np.trapezoid((u_sub ** 2) * dE_sub, u_sub) / np.trapezoid(u_sub ** 2, u_sub))
    dL_void = float(dL_fn(dE_void))
    RL = (u_max * R_E) * (1.0 + dE_void) ** (1.0 / 3.0)
    Sv = float(lps.sigma2(RL)) * (Dz ** 2)
    Sx_u = lps.S_cross_shell(Rh, RL, np.minimum(u_pts / u_max, 1.0)) * (Dz ** 2)
    Sx_ratio = np.mean(Sx_u / Sv, axis=1)

    dtr_su = np.empty_like(u_pts)
    dtr_es = np.empty_like(u_pts)
    for j, (dE, dL) in enumerate(zip(dE_arr, dL_arr)):
        dnc = (1.0 + dE) * (rho / M) * fs_of_nut((dc - dL) / sig) * dlnsig
        dtr_su[j] = float(np.trapezoid(dnc * N0, lnM)) / n_bar - 1.0
        # Shell-conditioned ES using enclosed-void dL_void mapped via exact S_x(r; Rh, RL) / S_v
        Sc = S - (Sx_u[j] ** 2) / Sv
        mu = (Sx_u[j] / Sv) * dL_void
        ok = (Sc > 1e-12) & (dc - mu > 0)
        if np.sum(ok) >= 5:
            dlnsc = np.abs(np.gradient(np.log(Sc[ok]), lnM[ok])) * 0.5
            dnc2 = (1.0 + dE) * (rho / M[ok]) * fs_of_nut((dc - mu[ok]) / np.sqrt(Sc[ok])) * dlnsc
            dtr_es[j] = float(np.trapezoid(dnc2 * N0[ok], lnM[ok])) / n_bar - 1.0
        else:
            dtr_es[j] = -1.0

    return {
        "u": u_pts,
        "delta_m": dE_arr,
        "delta_tr_SU": dtr_su,
        "b_SU": np.where(np.abs(dE_arr) > 1e-3, dtr_su / dE_arr, np.nan),
        "delta_tr_ES_shell": dtr_es,
        "b_ES_shell": np.where(np.abs(dE_arr) > 1e-3, dtr_es / dE_arr, np.nan),
        "Sx_over_Sv_mean": Sx_ratio,
    }

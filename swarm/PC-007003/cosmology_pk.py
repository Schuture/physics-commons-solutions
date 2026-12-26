#!/usr/bin/env python3
"""
Flat LCDM (+ massive neutrino suppression) cosmology & linear power spectrum
(Eisenstein & Hu 1998 no-wiggle + Hu & Eisenstein 1998 neutrino damping,
exact linear growth factor D(z) via ODE/integral, comoving distance chi(z)).

Units: lengths in h^-1 Mpc, k in h Mpc^-1, masses in h^-1 M_sun.
"""

from __future__ import annotations

import math
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

C_OVER_H0 = 2997.92458  # h^-1 Mpc


class Cosmology:
    def __init__(
        self,
        Om: float = 0.3153,
        Ob: float = 0.0493,
        h: float = 0.6736,
        ns: float = 0.9649,
        sigma8: float = 0.8111,
        M_nu: float = 0.0,
    ):
        self.Om = float(Om)
        self.Ob = float(Ob)
        self.h = float(h)
        self.ns = float(ns)
        self.sigma8_target = float(sigma8)
        self.M_nu = float(M_nu)
        self.Onu = self.M_nu / (93.14 * self.h * self.h) if self.M_nu > 0 else 0.0
        self.Oc = self.Om - self.Ob - self.Onu
        self.OL = 1.0 - self.Om
        self.f_nu = self.Onu / self.Om
        self.Tcmb = 2.7255
        # Normalize P_lin(k, z=0) to sigma8_target
        self._norm = 1.0
        s8_raw = self.sigma_R(8.0, z=0.0, window="tophat")
        self._norm = (self.sigma8_target / s8_raw) ** 2

    def Ez(self, z: float | np.ndarray) -> float | np.ndarray:
        zp1 = 1.0 + z
        return np.sqrt(self.Om * zp1**3 + self.OL)

    def chi(self, z: float) -> float:
        """Comoving distance in h^-1 Mpc."""
        if z <= 0.0:
            return 0.0
        val, _ = quad(lambda zp: C_OVER_H0 / float(self.Ez(zp)), 0.0, z, epsrel=1e-9, limit=200)
        return val

    def z_of_chi(self, chi_val: float) -> float:
        if chi_val <= 0.0:
            return 0.0
        return brentq(lambda z: self.chi(z) - chi_val, 0.0, 10.0, xtol=1e-8)

    def growth_factor(self, z: float) -> float:
        """Linear growth factor D(z) normalized to D(0) = 1 (flat LCDM, Heath 1977)."""
        def _raw(zv: float) -> float:
            ez = float(self.Ez(zv))
            integ, _ = quad(lambda zp: (1.0 + zp) / (float(self.Ez(zp)) ** 3), zv, 1e4, epsrel=1e-8, limit=200)
            return ez * integ
        return _raw(z) / _raw(0.0)

    def growth_rate_f(self, z: float) -> float:
        dz = 1e-4
        dp = self.growth_factor(z + dz)
        dm = self.growth_factor(max(0.0, z - dz))
        if z == 0.0:
            return -(math.log(dp) - math.log(1.0)) / dz
        return -(1.0 + z) * (math.log(dp) - math.log(dm)) / (2.0 * dz)

    def _eh98_transfer_nw(self, k_h: np.ndarray) -> np.ndarray:
        """Eisenstein & Hu (1998) Eqs. (26)-(31) zero-baryon + baryon shape fitting transfer function."""
        k = np.asarray(k_h, dtype=float)
        h = self.h
        om_h2 = self.Om * h * h
        ob_h2 = self.Ob * h * h
        theta = self.Tcmb / 2.7
        fb = self.Ob / self.Om
        # Sound horizon Eq. (26) in Mpc (convert k from h/Mpc to 1/Mpc)
        k_mpc = k * h
        s_mpc = 44.5 * math.log(9.83 / om_h2) / math.sqrt(1.0 + 10.0 * (ob_h2 ** 0.75))
        alpha_g = 1.0 - 0.328 * math.log(431.0 * om_h2) * fb + 0.38 * math.log(22.3 * om_h2) * (fb**2)
        ks = k_mpc * s_mpc
        gamma_eff = self.Om * h * (alpha_g + (1.0 - alpha_g) / (1.0 + (0.43 * ks) ** 4))
        q = k * (theta**2) / gamma_eff
        L0 = np.log(2.0 * math.e + 1.8 * q)
        C0 = 14.2 + 731.0 / (1.0 + 62.5 * q)
        T0 = L0 / (L0 + C0 * q * q)

        if self.f_nu > 0.0:
            # Eisenstein & Hu (1999, ApJ 511, 5) / Hu & Eisenstein (1998) neutrino suppression:
            # Matches P_nu(k)/P_0(k) -> ~ (1 - 8 f_nu) in the free-streaming limit k >> k_fs
            # (Lesgourgues & Pastor 2006) and -> 1 for k << k_fs, calibrated to k_fs(z=0).
            fnu = self.f_nu
            k_fs = 0.0178 * math.sqrt(self.Om) * self.M_nu  # h/Mpc (approx at z=0)
            # Linear amplitude damping factor in T(k): (1 - 8 f_nu)^0.5 ~ 1 - 4 f_nu
            # Smooth transition across k ~ k_fs with EH99 logarithmic slope width
            x_fs = k / max(k_fs, 1e-6)
            sup_amp = math.sqrt(max(1.0 - 8.0 * fnu, 0.01))
            s_curve = (x_fs ** 1.5) / (1.0 + x_fs ** 1.5)
            T0 = T0 * (1.0 - (1.0 - sup_amp) * s_curve)
        return T0

    def pk_lin(self, k_h: np.ndarray, z: float = 0.0) -> np.ndarray:
        """Linear matter power spectrum P(k, z) in (h^-1 Mpc)^3."""
        k = np.asarray(k_h, dtype=float)
        T = self._eh98_transfer_nw(k)
        D = self.growth_factor(z) if z != 0.0 else 1.0
        return self._norm * (D**2) * (k ** self.ns) * (T**2)

    def _window(self, x: np.ndarray, kind: str) -> np.ndarray:
        if kind == "tophat":
            w = np.ones_like(x)
            m = x > 1e-3
            xm = x[m]
            w[m] = 3.0 * (np.sin(xm) - xm * np.cos(xm)) / (xm**3)
            # Taylor near 0
            s = ~m
            if np.any(s):
                xs = x[s]
                w[s] = 1.0 - xs**2 / 10.0 + xs**4 / 280.0
            return w
        elif kind == "gaussian":
            return np.exp(-0.5 * x * x)
        elif kind == "sharpk":
            return (x <= 1.0).astype(float)
        elif kind == "tophat2d":
            # 2 J_1(x) / x
            from scipy.special import j1
            w = np.ones_like(x)
            m = x > 1e-3
            w[m] = 2.0 * j1(x[m]) / x[m]
            s = ~m
            if np.any(s):
                w[s] = 1.0 - x[s]**2 / 8.0
            return w
        raise ValueError(kind)

    def sigma_j_sq(self, R: float, j: int = 0, z: float = 0.0, window: str = "tophat", kmin: float = 1e-4, kmax: float = 100.0, nk: int = 2000) -> float:
        """Spectral moment sigma_j^2(R) = (1 / 2 pi^2) int k^(2+2j) P(k,z) W^2(kR) dk."""
        lk = np.linspace(math.log(kmin), math.log(kmax), nk)
        k = np.exp(lk)
        W = self._window(k * R, window)
        pk = self.pk_lin(k, z=z)
        integ = (k ** (3 + 2 * j)) * pk * (W**2) / (2.0 * math.pi**2)
        return float(np.trapezoid(integ, lk))

    def sigma_R(self, R: float, z: float = 0.0, window: str = "tophat") -> float:
        return math.sqrt(self.sigma_j_sq(R, j=0, z=z, window=window))

    def xi_mm_lin(self, r: np.ndarray, z: float = 0.0, kmin: float = 1e-4, kmax: float = 20.0, nk: int = 3000) -> np.ndarray:
        """Linear matter 2-point correlation function xi_mm(r, z)."""
        r = np.asarray(r, dtype=float)
        lk = np.linspace(math.log(kmin), math.log(kmax), nk)
        k = np.exp(lk)
        pk = self.pk_lin(k, z=z) * np.exp(-(k / 8.0) ** 2)  # gentle UV regulator for numerical stability
        pref = (k**3) * pk / (2.0 * math.pi**2)
        # Compute sin(kr)/(kr) in vectorized chunks
        kr = r[:, None] * k[None, :]
        j0 = np.where(kr > 1e-4, np.sin(kr) / np.maximum(kr, 1e-30), 1.0 - kr**2 / 6.0)
        return np.trapezoid(pref[None, :] * j0, lk, axis=1)

    def xi_cross_W(self, r: np.ndarray, R: float, z: float = 0.0, window: str = "tophat", nk: int = 2500) -> np.ndarray:
        """Cross-correlation <delta(r) delta_R(0)> = (1/2pi^2) int k^2 P(k) W(kR) j_0(kr) dk."""
        r = np.asarray(r, dtype=float)
        lk = np.linspace(math.log(1e-4), math.log(max(30.0 / max(R, 0.5), 10.0)), nk)
        k = np.exp(lk)
        pk = self.pk_lin(k, z=z)
        W = self._window(k * R, window)
        pref = (k**3) * pk * W / (2.0 * math.pi**2)
        kr = r[:, None] * k[None, :]
        j0 = np.where(kr > 1e-4, np.sin(kr) / np.maximum(kr, 1e-30), 1.0 - kr**2 / 6.0)
        return np.trapezoid(pref[None, :] * j0, lk, axis=1)

    def xi_cross_lapW(self, r: np.ndarray, R: float, z: float = 0.0, window: str = "tophat", nk: int = 2500) -> np.ndarray:
        """Cross-correlation <delta(r) (-nabla^2 delta_R(0))> = (1/2pi^2) int k^4 P(k) W(kR) j_0(kr) dk."""
        r = np.asarray(r, dtype=float)
        lk = np.linspace(math.log(1e-4), math.log(max(30.0 / max(R, 0.5), 10.0)), nk)
        k = np.exp(lk)
        pk = self.pk_lin(k, z=z)
        W = self._window(k * R, window)
        pref = (k**5) * pk * W / (2.0 * math.pi**2)
        kr = r[:, None] * k[None, :]
        j0 = np.where(kr > 1e-4, np.sin(kr) / np.maximum(kr, 1e-30), 1.0 - kr**2 / 6.0)
        return np.trapezoid(pref[None, :] * j0, lk, axis=1)

    def rho_crit_0_msun_h(self) -> float:
        """Critical density at z=0 in (h^-1 M_sun) / (h^-1 Mpc)^3."""
        return 2.77536627e11

    def rho_m0_msun_h(self) -> float:
        return self.Om * self.rho_crit_0_msun_h()

    def sigma_crit_h(self, z_l: float, z_s: float) -> float:
        """Comoving critical surface density Sigma_c(z_l, z_s) in (h M_sun / Mpc^2)."""
        # Sigma_c,com = (c^2 / (4 pi G)) * chi_s / (chi_l (chi_s - chi_l) (1 + z_l))
        # Note c^2 / (4 pi G) = 1.6628e18 M_sun / Mpc = 1.6628e12 M_sun / (Mpc * ...):
        # Convert cleanly: 1 Mpc = 10^6 pc, G = 4.300917e-9 Mpc (km/s)^2 / M_sun
        # c^2 / (4 pi G) = (299792.458)^2 / (4 pi * 4.300917e-9) = 1.66292e18 M_sun / Mpc
        # In (h M_sun / Mpc^2) with chi in h^-1 Mpc:
        # Sigma_c,com = 1.66292e18 * (chi_s / (chi_l * (chi_s - chi_l))) / (1 + z_l)  [h M_sun / Mpc^2]
        chi_l = self.chi(z_l)
        chi_s = self.chi(z_s)
        if chi_s <= chi_l or chi_l <= 0.0:
            return float("inf")
        return 1.66292e18 * chi_s / (chi_l * (chi_s - chi_l) * (1.0 + z_l))


if __name__ == "__main__":
    c0 = Cosmology(M_nu=0.0)
    c4 = Cosmology(M_nu=0.4)
    print(f"Planck18: sigma8={c0.sigma_R(8.0):.5f}, chi(0.48)={c0.chi(0.48):.2f}, chi(0.50)={c0.chi(0.50):.2f} h^-1 Mpc, D(0.48)={c0.growth_factor(0.48):.4f}")
    k = np.array([0.005, 0.02, 0.05, 0.1, 0.2, 0.5])
    # Check neutrino suppression ratio at fixed A_s (not re-normalized to same sigma8!)
    c4_as = Cosmology(M_nu=0.4)
    c4_as._norm = c0._norm
    print("P(Mnu=0.4)/P(0) at fixed A_s (f_nu={:.4f}, -8 f_nu={:.3f}):".format(c4_as.f_nu, 1 - 8 * c4_as.f_nu))
    for ki, r in zip(k, c4_as.pk_lin(k) / c0.pk_lin(k)):
        print(f"  k={ki:5.3f}: ratio={r:.4f}")

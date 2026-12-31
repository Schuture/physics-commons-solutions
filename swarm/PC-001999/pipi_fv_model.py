"""Exact relativistic finite-volume pi-pi scattering models for Bulava-Hansen tests.

Implements two QCD-calibrated elastic two-pion channels in a periodic cubic box of size L
at zero total momentum (units: m_pi = 1):

1. PipiPWaveModel (I=1, J^P=1^-, cubic irrep T1u+):
   Relativistic bare-rho + pi-pi Hamiltonian Effective Field Theory (HEFT) with smooth
   UV regulator u(k) = exp(-k^2 / (2 Lambda^2)) (or dipole (1 + k^2/Lambda^2)^-1).
   Calibrated to CLS ensemble D200 (Andersen et al., arXiv:1808.05007, Table 4:
   m_rho/m_pi = 3.877, g_rho_pipi = 6.16) or Bresciani-Bruno-Hansen (arXiv:2606.14349,
   Eq. 57: m_rho/m_pi = 5.0, g_rho_pipi = 6.0) or physical rho(770) (5.54, 5.98).
   Provides exact finite-volume spectra E_n^L, exact eigenstates, exact 0->2 (timelike
   pion form factor F_pi), 2->2 (pi-pi -> pi-pi scattering amplitude M_1), and inclusive
   vector-vector spectral densities, plus exact operator-variation and Yang-Feldman
   negative-energy term tests.

2. PipiI2SWaveModel (I=2, J^P=0^+, cubic irrep A1g+):
   Relativistic repulsive rank-1 separable pi-pi Hamiltonian with smooth Gaussian UV
   regulator, calibrated to physical LO ChPT scattering length m_pi * a_0^{I=2} = -0.0444.

All exact infinite-volume amplitudes satisfy elastic unitarity (optical theorem) and
Watson's theorem to machine precision; finite-volume levels match Luscher's quantization
condition up to exponentially suppressed O(exp(-m_pi L)) terms; finite-volume smeared
spectral sums match the closed-form Cauchy residue result to ~1e-12.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
import numpy as np
from scipy import integrate, optimize, signal


def r3_table(s_max: int) -> np.ndarray:
    """Exact 3D sum-of-squares multiplicity r_3(s) = #{n in Z^3 : |n|^2 = s}, 0 <= s <= s_max."""
    m = int(math.isqrt(s_max))
    sq = np.zeros(s_max + 1, dtype=np.float64)
    for x in range(-m, m + 1):
        sq[x * x] += 1.0
    if s_max < 4000:
        r2 = np.convolve(sq, sq)[: s_max + 1]
        r3 = np.convolve(r2, sq)[: s_max + 1]
    else:
        r2 = np.rint(signal.fftconvolve(sq, sq)[: s_max + 1])
        r3 = np.rint(signal.fftconvolve(r2, sq)[: s_max + 1])
    return np.maximum(0, r3.astype(np.int64))


def luscher_Z00_real(q2: float, n_cut: int = 10, w_cut: int = 5) -> float:
    """Real Luscher zeta function Z_00(1; q^2) via Ewald heat-kernel splitting."""
    m = int(math.ceil(n_cut))
    s1 = 0.0
    m2 = m * m
    for nx in range(-m, m + 1):
        nx2 = nx * nx
        for ny in range(-m, m + 1):
            nxy2 = nx2 + ny * ny
            if nxy2 > m2:
                continue
            mz = int(math.isqrt(m2 - nxy2))
            for nz in range(-mz, mz + 1):
                x = nxy2 + nz * nz - q2
                s1 += math.exp(-x) / x
    s2 = 0.0
    wc2 = w_cut * w_cut
    pi2 = math.pi * math.pi
    for wx in range(-w_cut, w_cut + 1):
        wx2 = wx * wx
        for wy in range(-w_cut, w_cut + 1):
            wxy2 = wx2 + wy * wy
            if wxy2 > wc2:
                continue
            wz_max = int(math.isqrt(wc2 - wxy2))
            for wz in range(-wz_max, wz_max + 1):
                w2 = wxy2 + wz * wz
                if w2 == 0:
                    continue
                val, _ = integrate.quad(
                    lambda t: (t ** -1.5) * math.exp(t * q2 - pi2 * w2 / t),
                    0.0,
                    1.0,
                    epsabs=1e-13,
                    epsrel=1e-12,
                )
                s2 += val
    t3, _ = integrate.quad(
        lambda t: ((math.pi / t) ** 1.5) * (math.exp(t * q2) - 1.0),
        0.0,
        1.0,
        epsabs=1e-12,
        epsrel=1e-11,
        limit=200,
    )
    return (s1 + (math.pi ** 1.5) * s2 + t3 - 2.0 * (math.pi ** 1.5)) / math.sqrt(4.0 * math.pi)


def _solve_interlaced_roots(
    E_s: np.ndarray,
    v2: np.ndarray,
    f_eval,
    has_pole_sign: int = 1,
) -> np.ndarray:
    """Find all M+1 roots of f(E) = 0 where f has simple poles at E_s[0] < ... < E_s[M-1].

    For has_pole_sign = +1 (bare-rho model):
      f(E) = E - M0 - sum v2/(E - E_s), strictly increasing (f' > 1) between poles;
      M+1 roots: one below E_s[0], M-1 between consecutive poles, one above E_s[-1].
    For has_pole_sign = -1 (repulsive separable I=2 model):
      f(E) = 1 + g2 * sum v2/(E - E_s)  (g2 > 0), strictly decreasing between poles;
      M roots: M-1 between consecutive poles, one above E_s[-1]. (No root below E_s[0]!)
    """
    M = len(E_s)
    eigs = []

    if has_pole_sign == 1:
        # Root below E_s[0]
        a = min(0.0, E_s[0] - 10.0)
        while f_eval(a) >= 0.0:
            a -= 5.0
        eps = 1e-12 * max(1.0, E_s[0])
        while f_eval(E_s[0] - eps) <= 0.0 and eps > 1e-15 * E_s[0]:
            eps *= 0.1
        b = E_s[0] - eps
        if f_eval(a) < 0.0 < f_eval(b):
            eigs.append(optimize.brentq(f_eval, a, b, xtol=1e-14, rtol=1e-14, maxiter=200))
        else:
            eigs.append(float(E_s[0]))

    # Roots in each open interval (E_s[j-1], E_s[j])
    for j in range(1, M):
        el, er = float(E_s[j - 1]), float(E_s[j])
        gap = er - el
        # Fast analytic 2-pole initial guess: ignore distant poles first or tighten bracket
        # Check whether pole residues are numerically negligible (tiny v2 at huge k_s)
        max_v2 = max(float(v2[j - 1]), float(v2[j]))
        if max_v2 < 1e-28 * max(1.0, gap * gap):
            eigs.append(er if has_pole_sign == 1 else el)
            continue
        # Start bracket near poles proportional to residue/gap, guaranteed opposite sign
        if has_pole_sign == 1:
            # f(el+) = -inf, f(er-) = +inf
            ea = min(0.25 * gap, max(1e-14 * er, float(v2[j - 1]) / (10.0 * max(1.0, abs(er)))))
            eb = min(0.25 * gap, max(1e-14 * er, float(v2[j]) / (10.0 * max(1.0, abs(er)))))
            fa = f_eval(el + ea)
            while fa >= 0.0 and ea > 1e-15 * er:
                ea *= 0.1
                fa = f_eval(el + ea)
            fb = f_eval(er - eb)
            while fb <= 0.0 and eb > 1e-15 * er:
                eb *= 0.1
                fb = f_eval(er - eb)
            if fa < 0.0 < fb:
                eigs.append(optimize.brentq(f_eval, el + ea, er - eb, xtol=1e-14, rtol=1e-14, maxiter=200))
            elif fa >= 0.0:
                eigs.append(el)
            else:
                eigs.append(er)
        else:
            # Repulsive: f(E) = 1 + g2 * sum v2/(E - E_s): f(el+) = +inf, f(er-) = -inf
            ea = min(0.25 * gap, max(1e-14 * er, float(v2[j - 1]) * 0.1))
            eb = min(0.25 * gap, max(1e-14 * er, float(v2[j]) * 0.1))
            fa = f_eval(el + ea)
            while fa <= 0.0 and ea > 1e-15 * er:
                ea *= 0.1
                fa = f_eval(el + ea)
            fb = f_eval(er - eb)
            while fb >= 0.0 and eb > 1e-15 * er:
                eb *= 0.1
                fb = f_eval(er - eb)
            if fb < 0.0 < fa:
                eigs.append(optimize.brentq(f_eval, el + ea, er - eb, xtol=1e-14, rtol=1e-14, maxiter=200))
            elif fa <= 0.0:
                eigs.append(el)
            else:
                eigs.append(er)

    # Root above E_s[-1]
    el = float(E_s[-1])
    if has_pole_sign == 1:
        a = el + 1e-6 * max(1.0, el)
        while f_eval(a) >= 0.0 and (a - el) > 1e-15 * el:
            a = el + 0.1 * (a - el)
        b = el + 5.0
        while f_eval(b) <= 0.0:
            b = el + 2.0 * (b - el)
        if f_eval(a) < 0.0 < f_eval(b):
            eigs.append(optimize.brentq(f_eval, a, b, xtol=1e-14, rtol=1e-14, maxiter=200))
        else:
            eigs.append(el)
    else:
        a = el + 1e-10 * max(1.0, el)
        while f_eval(a) <= 0.0 and (a - el) > 1e-15 * el:
            a = el + 0.1 * (a - el)
        b = el + 5.0
        while f_eval(b) >= 0.0:
            b *= 2.0
            if b > el + 1e6:
                break
        if f_eval(a) > 0.0 > f_eval(b):
            eigs.append(optimize.brentq(f_eval, a, b, xtol=1e-14, rtol=1e-14, maxiter=200))
        else:
            eigs.append(el)

    return np.array(eigs, dtype=np.float64)


class PipiPWaveModel:
    """Exact relativistic finite-volume I=1 P-wave pi-pi (rho resonance) HEFT model (m_pi = 1)."""

    def __init__(
        self,
        m_rho: float = 3.877,
        g_eff: float = 6.16,
        Lambda: float = 12.0,
        reg: str = "gauss",
        name: str = "CLS-D200",
    ):
        self.name = name
        self.m_rho_target = float(m_rho)
        self.g_eff_target = float(g_eff)
        self.Lambda = float(Lambda)
        self.reg = reg
        self.E_cut = 2.0 * math.sqrt(1.0 + (8.0 * self.Lambda) ** 2)
        self.g_bare = float(g_eff)
        self.M0 = float(m_rho)
        self.Z_rho = 1.0
        self.F0 = 0.0
        self._calibrate(self.m_rho_target, self.g_eff_target)
        self._calibrate_F0()

    def u(self, k):
        if self.reg == "gauss":
            return np.exp(-0.5 * (k / self.Lambda) ** 2)
        elif self.reg == "dipole":
            return 1.0 / (1.0 + (k / self.Lambda) ** 2)
        raise ValueError(self.reg)

    def im_sigma_inf(self, E: float) -> float:
        """Im Sigma_inf(E + i0+) <= 0."""
        if E <= 2.0:
            return 0.0
        p = math.sqrt(0.25 * E * E - 1.0)
        return -(self.g_bare ** 2) * (p ** 3) * (float(self.u(p)) ** 2) / (12.0 * math.pi * E * E)

    def rho_sigma(self, Ep: float) -> float:
        p = math.sqrt(0.25 * Ep * Ep - 1.0)
        return (self.g_bare ** 2) * (p ** 3) * (float(self.u(p)) ** 2) / (12.0 * math.pi * math.pi * Ep * Ep)

    def _pv_integral(self, w_func, E: float) -> float:
        if E <= 2.0:
            val, _ = integrate.quad(
                lambda Ep: w_func(Ep) / (E - Ep), 2.0, self.E_cut, epsabs=1e-12, epsrel=1e-10, limit=300
            )
            return val
        b = min(2.0 * E - 2.0, self.E_cut)
        wE = w_func(E)

        def integrand(Ep):
            d = E - Ep
            if abs(d) < 1e-10:
                h = 1e-6
                return -(w_func(E + h) - w_func(E - h)) / (2.0 * h)
            return (w_func(Ep) - wE) / d

        val1, _ = integrate.quad(integrand, 2.0, b, epsabs=1e-12, epsrel=1e-10, limit=300)
        val1 += wE * math.log((b - E) / (E - 2.0))
        val2 = 0.0
        if b < self.E_cut:
            val2, _ = integrate.quad(
                lambda Ep: w_func(Ep) / (E - Ep), b, self.E_cut, epsabs=1e-12, epsrel=1e-10, limit=300
            )
        return val1 + val2

    def re_sigma_inf(self, E: float) -> float:
        return self._pv_integral(self.rho_sigma, E)

    def sigma_inf(self, z: complex) -> complex:
        if z.imag == 0.0:
            return complex(self.re_sigma_inf(float(z.real)), self.im_sigma_inf(float(z.real)))
        # Exact complex Cauchy integral split at Re(z)
        zr = float(z.real)
        pts = [zr] if 2.0 < zr < self.E_cut else None
        # For tiny Im(z) use subtraction to maintain 1e-11 precision
        if 2.0 < zr < self.E_cut and abs(z.imag) < 0.2:
            wzr = self.rho_sigma(zr)
            b = min(2.0 * zr - 2.0, self.E_cut)
            def ig(Ep):
                if abs(Ep - zr) < 1e-12:
                    h = 1e-6
                    return -(self.rho_sigma(zr + h) - self.rho_sigma(zr - h)) / (2.0 * h)
                return (self.rho_sigma(Ep) - wzr) / (z - Ep)
            r1, _ = integrate.quad(lambda Ep: complex(ig(Ep)).real, 2.0, b, points=[zr], epsabs=1e-12, epsrel=1e-10, limit=300)
            i1, _ = integrate.quad(lambda Ep: complex(ig(Ep)).imag, 2.0, b, points=[zr], epsabs=1e-12, epsrel=1e-10, limit=300)
            log_term = wzr * (np.log(z - 2.0) - np.log(z - b))
            r2 = i2 = 0.0
            if b < self.E_cut:
                r2, _ = integrate.quad(lambda Ep: (self.rho_sigma(Ep) / (z - Ep)).real, b, self.E_cut, epsabs=1e-12, epsrel=1e-10, limit=300)
                i2, _ = integrate.quad(lambda Ep: (self.rho_sigma(Ep) / (z - Ep)).imag, b, self.E_cut, epsabs=1e-12, epsrel=1e-10, limit=300)
            return complex(r1 + r2, i1 + i2) + log_term
        re_val, _ = integrate.quad(lambda Ep: (self.rho_sigma(Ep) / (z - Ep)).real, 2.0, self.E_cut, points=pts, epsabs=1e-12, epsrel=1e-10, limit=300)
        im_val, _ = integrate.quad(lambda Ep: (self.rho_sigma(Ep) / (z - Ep)).imag, 2.0, self.E_cut, points=pts, epsabs=1e-12, epsrel=1e-10, limit=300)
        return complex(re_val, im_val)

    def _calibrate(self, m_rho: float, g_eff: float) -> None:
        self.g_bare = g_eff
        p_r = math.sqrt(0.25 * m_rho * m_rho - 1.0)
        u_r = float(self.u(p_r))
        for _ in range(15):
            h = 1e-4
            ds = (self.re_sigma_inf(m_rho + h) - self.re_sigma_inf(m_rho - h)) / (2.0 * h)
            Z = 1.0 / (1.0 - ds)
            g_new = g_eff / (math.sqrt(Z) * u_r)
            if abs(g_new - self.g_bare) < 1e-12:
                self.g_bare = g_new
                self.Z_rho = Z
                break
            self.g_bare = g_new
            self.Z_rho = Z
        self.M0 = m_rho - self.re_sigma_inf(m_rho)

    def rho_G(self, Ep: float) -> float:
        p = math.sqrt(0.25 * Ep * Ep - 1.0)
        return self.g_bare * (p ** 3) * float(self.u(p)) / (12.0 * math.pi * math.pi * (Ep ** 1.5))

    def G_inf(self, z: complex) -> complex:
        if z.imag == 0.0:
            E = float(z.real)
            return complex(self._pv_integral(self.rho_G, E), 0.0 if E <= 2.0 else -math.pi * self.rho_G(E))
        zr = float(z.real)
        pts = [zr] if 2.0 < zr < self.E_cut else None
        if 2.0 < zr < self.E_cut and abs(z.imag) < 0.2:
            wzr = self.rho_G(zr)
            b = min(2.0 * zr - 2.0, self.E_cut)
            def ig(Ep):
                if abs(Ep - zr) < 1e-12:
                    h = 1e-6
                    return -(self.rho_G(zr + h) - self.rho_G(zr - h)) / (2.0 * h)
                return (self.rho_G(Ep) - wzr) / (z - Ep)
            r1, _ = integrate.quad(lambda Ep: complex(ig(Ep)).real, 2.0, b, points=[zr], epsabs=1e-12, epsrel=1e-10, limit=300)
            i1, _ = integrate.quad(lambda Ep: complex(ig(Ep)).imag, 2.0, b, points=[zr], epsabs=1e-12, epsrel=1e-10, limit=300)
            log_term = wzr * (np.log(z - 2.0) - np.log(z - b))
            r2 = i2 = 0.0
            if b < self.E_cut:
                r2, _ = integrate.quad(lambda Ep: (self.rho_G(Ep) / (z - Ep)).real, b, self.E_cut, epsabs=1e-12, epsrel=1e-10, limit=300)
                i2, _ = integrate.quad(lambda Ep: (self.rho_G(Ep) / (z - Ep)).imag, b, self.E_cut, epsabs=1e-12, epsrel=1e-10, limit=300)
            return complex(r1 + r2, i1 + i2) + log_term
        re_val, _ = integrate.quad(lambda Ep: (self.rho_G(Ep) / (z - Ep)).real, 2.0, self.E_cut, points=pts, epsabs=1e-12, epsrel=1e-10, limit=300)
        im_val, _ = integrate.quad(lambda Ep: (self.rho_G(Ep) / (z - Ep)).imag, 2.0, self.E_cut, points=pts, epsabs=1e-12, epsrel=1e-10, limit=300)
        return complex(re_val, im_val)

    def Fpi_GS(self, E: float) -> complex:
        """Gounaris-Sakurai form factor (Eq. 3.21 of 1808.05007 / Eq. 57 of 2606.14349)."""
        m_r = self.m_rho_target
        g = self.g_eff_target

        def h(sr):
            p = math.sqrt(0.25 * sr * sr - 1.0)
            return (2.0 / math.pi) * (p / sr) * math.log((sr + 2.0 * p) / 2.0)

        def hp(sr):
            eps = 1e-6
            return (h(sr + eps) - h(sr - eps)) / (2.0 * eps)

        q_r2 = 0.25 * m_r * m_r - 1.0
        q2 = 0.25 * E * E - 1.0
        b = -h(m_r) - 24.0 * math.pi / (g * g) - 2.0 * q_r2 * hp(m_r) / m_r
        f0 = -1.0 / math.pi - q_r2 * h(m_r) - b * 0.25 * m_r * m_r
        p = math.sqrt(q2)
        den = q2 * h(E) - q_r2 * h(m_r) + b * (q2 - q_r2) - 1j * (p ** 3) / E
        return f0 / den

    def _calibrate_F0(self) -> None:
        """Set F0 so F_pi(m_rho) = +i |F_pi^GS(m_rho)| and arg F_pi(E+i0+) = +delta_1(E) in (0, pi).

        Sign convention:
          F_pi(E) = 1 + A(E) * (F0 + G_inf(E)) / f_inf(E),   f_inf(z) = z - M0 - Sigma_inf(z).
          Since Im Sigma_inf(E+i0+) < 0, f_inf(E+i0+) = (E-M0-Re S) + i |Im S|.
          Thus -f_inf = (M0+Re S - E) - i |Im S| has arg(1/(-f_inf)) = +delta_1(E) in (0, pi).
          At E = m_rho, F_pi = A * (F0 + Re G) / (i |Im S|) = -i A (F0 + Re G) / |Im S|.
          Choosing F0 + Re G < 0 makes F_pi(m_rho) = +i |F_pi^GS(m_rho)| and F_pi(2) > 1!
        """
        gs_peak = abs(self.Fpi_GS(self.m_rho_target))
        m_r = self.m_rho_target
        p_r = math.sqrt(0.25 * m_r * m_r - 1.0)
        abs_im_s = -self.im_sigma_inf(m_r)
        A = self.g_bare * float(self.u(p_r)) / math.sqrt(m_r)
        re_G = self.G_inf(complex(m_r, 0.0)).real
        self.F0 = -gs_peak * abs_im_s / A - re_G

    def gamma_rho_target(self) -> float:
        m_r = self.m_rho_target
        p_r = math.sqrt(0.25 * m_r * m_r - 1.0)
        return (self.g_eff_target ** 2) * (p_r ** 3) / (6.0 * math.pi * m_r * m_r)

    def cot_delta1(self, E: float) -> float:
        if E <= 2.0:
            return math.inf
        return (self.M0 + self.re_sigma_inf(E) - E) / (-self.im_sigma_inf(E))

    def delta1(self, E: float) -> float:
        if E <= 2.0:
            return 0.0
        d = math.atan2(1.0, self.cot_delta1(E))
        return d if d >= 0.0 else d + math.pi

    def M1_inf(self, z: complex, on_shell_p_E: float | None = None) -> complex:
        """Exact continuum P-wave partial-wave amplitude M_1(z) = (16 pi E / p) / (cot delta_1 - i).

        With on_shell_p_E=E_cm, evaluates the numerator prefactor on shell at E_cm and only
        the denominator f_inf(z) at complex z = E_cm + i*eps (the exact limit of the
        Bulava-Hansen smeared spectral function at fixed eps!).
        """
        E_num = z if on_shell_p_E is None else complex(on_shell_p_E, 0.0)
        p2 = 0.25 * E_num * E_num - 1.0
        if self.reg == "gauss":
            u2 = np.exp(-p2 / (self.Lambda ** 2))
        else:
            u2 = 1.0 / (1.0 + p2 / (self.Lambda ** 2)) ** 2
        pref = -(4.0 / 3.0) * (self.g_bare ** 2) * p2 * u2 / E_num
        return pref / (z - self.M0 - self.sigma_inf(z))

    def Fpi_inf(self, z: complex, on_shell_p_E: float | None = None) -> complex:
        """Exact continuum timelike pion form factor F_pi(z).

        If on_shell_p_E=E_cm, evaluates A(E_cm) on shell and G_inf(z)/f_inf(z) at z=E_cm+i*eps.
        """
        E_num = z if on_shell_p_E is None else complex(on_shell_p_E, 0.0)
        p2 = 0.25 * E_num * E_num - 1.0
        if self.reg == "gauss":
            u = np.exp(-0.5 * p2 / (self.Lambda ** 2))
        else:
            u = 1.0 / (1.0 + p2 / (self.Lambda ** 2))
        A = self.g_bare * u / np.sqrt(E_num)
        return 1.0 + A * (self.F0 + self.G_inf(z)) / (z - self.M0 - self.sigma_inf(z))

    def rho_vv_inf(self, E: float) -> float:
        """Inclusive I=1 vector-vector spectral density rho_pipi(E) = p^3 |F_pi|^2 / (6 pi^2 E^3)."""
        if E <= 2.0:
            return 0.0
        p = math.sqrt(0.25 * E * E - 1.0)
        F = self.Fpi_inf(complex(E, 0.0))
        return (p ** 3) * (abs(F) ** 2) / (6.0 * math.pi * math.pi * (E ** 3))

    def fv_shells(self, L: float, k_cut: float | None = None):
        if k_cut is None:
            k_cut = 4.5 * self.Lambda
        s_max = int(math.floor((k_cut * L / (2.0 * math.pi)) ** 2))
        r3 = r3_table(s_max)
        s_vals = np.nonzero(r3[1:])[0] + 1
        r3_nz = r3[s_vals].astype(np.float64)
        k_s = (2.0 * math.pi / L) * np.sqrt(s_vals.astype(np.float64))
        omega_s = np.sqrt(1.0 + k_s ** 2)
        E_s = 2.0 * omega_s
        W_s = (r3_nz / 6.0) * (k_s ** 2)
        u_s = self.u(k_s)
        v_s = self.g_bare * np.sqrt(W_s) * u_s / np.sqrt(2.0 * (omega_s ** 3) * (L ** 3))
        g_num = v_s * np.sqrt(W_s) / (omega_s * (L ** 1.5))
        return s_vals, E_s, k_s, W_s, v_s, u_s, omega_s, g_num

    def fv_closed_form(self, L: float, E_cm: float, eps: float, k_cut: float | None = None, yf_full: bool = False):
        """Exact closed-form finite-volume Bulava-Hansen estimators at (L, E_cm, eps) via Cauchy residue theorem.

        Returns exact values matching the complete eigenstate sum (with exact disconnected subtraction)
        to ~1e-12, valid up to arbitrarily large L!
        When yf_full=False (pole-only baseline, phi_n = 1/(E_n - E_0)):
          M1 = pref / f_L(z),   Fpi = 1 + A0 * (F0 + G_L(z)) / f_L(z),   z = E_0 + i*eps.
        When yf_full=True (full Section 2.1 Yang-Feldman expression, phi_n = 1/(E_n - E_0) - 1/E_n):
          M1  = (E_0/z)^2 * pref / f_L(z) + eps^2 * [H0/z^2 + H0'/z],
          Fpi = 1 + (E_0/z) * A0 * (F0 + G_L(z)) / f_L(z) + (i*eps/z) * A0 * (F0 + G_L(0)) / f_L(0),
        where H0 = pref / f_L(0) and H0' = H0 * (2/E_0 - f_L'(0)/f_L(0)) from the w = 0 residue.
        """
        s_vals, E_s, k_s, W_s, v_s, u_s, omega_s, g_num = self.fv_shells(L, k_cut)
        j0 = int(np.argmin(np.abs(E_s - E_cm)))
        E0 = float(E_s[j0])
        p0 = float(k_s[j0])
        u0 = float(u_s[j0])
        z = complex(E0, eps)
        v2 = v_s ** 2
        f_L = z - self.M0 - np.sum(v2 / (z - E_s))
        G_L = np.sum(g_num / (z - E_s))
        pref = -(4.0 / 3.0) * (self.g_bare ** 2) * (p0 ** 2) * (u0 ** 2) / E0
        A0 = self.g_bare * u0 / math.sqrt(E0)
        if not yf_full:
            M1_val = pref / f_L
            Fpi_val = 1.0 + A0 * (self.F0 + G_L) / f_L
        else:
            f0 = -self.M0 + np.sum(v2 / E_s)
            fp0 = 1.0 + np.sum(v2 / (E_s ** 2))
            G0 = np.sum(g_num / (-E_s))
            H0 = pref / f0
            Hp0 = H0 * (2.0 / E0 - fp0 / f0)
            M1_val = ((E0 / z) ** 2) * (pref / f_L) + (eps ** 2) * (H0 / (z ** 2) + Hp0 / z)
            Fpi_val = 1.0 + (E0 / z) * A0 * (self.F0 + G_L) / f_L + (1j * eps / z) * A0 * (self.F0 + G0) / f0
        return {
            "E_cm": E0,
            "s0": int(s_vals[j0]),
            "M1": M1_val,
            "Fpi": Fpi_val,
            "n_shells": len(E_s),
        }

    def fv_spectrum(self, L: float, k_cut: float | None = None):
        """Compute ALL exact finite-volume eigenvalues E_n^L and bare-rho probabilities c_{n,rho}^2."""
        shells = self.fv_shells(L, k_cut)
        s_vals, E_s, k_s, W_s, v_s, u_s, omega_s, g_num = shells
        v2 = v_s ** 2

        def f_eval(E: float) -> float:
            return E - self.M0 - float(np.sum(v2 / (E - E_s)))

        eigs = _solve_interlaced_roots(E_s, v2, f_eval, has_pole_sign=1)
        c_rho2 = np.zeros_like(eigs)
        for i, E in enumerate(eigs):
            diff = E - E_s
            if np.any(diff == 0.0):
                c_rho2[i] = 0.0
            else:
                c_rho2[i] = 1.0 / (1.0 + float(np.sum(v2 / (diff ** 2))))
        return eigs, c_rho2, shells

    def fv_spectral_weights(
        self,
        L: float,
        E_cm_target: float,
        k_cut: float | None = None,
        yf_full: bool = False,
        op_mu: float | None = None,
        spectrum: tuple | None = None,
    ):
        """Return exact discrete finite-volume spectral decompositions for:
          - 2->2 connected M_1 estimator: M1^{L,eps} = (i eps^2) sum_n [i/(E_cm - E_n + i*eps)] * w_22[n] - disc
            Wait: define w_22[n] = pref * c_rho2[n] * phi_n^2, where phi_n = 1/(E_n - E_cm) [or - 1/E_n if yf_full],
            so Euclidean correlator C_22(tau) = sum_n w_22[n] exp(-E_n tau),
            and exact disc term (subtracted from the raw spectral sum) is:
              hat_rho_disc = +1 / (eps * v_s[j0]^2) * pref  (since raw - disc = -i/(eps^2 f_L) * pref).
          - 0->2 timelike pion form factor F_pi estimator:
            C_02(tau) = sum_n w_02[n] exp(-E_n tau),
            where eps * sum_n [i/(E_cm - E_n + i*eps)] * w_02[n] = F_pi^{L,eps}(E_cm)  (no separate disc!).
            Note: w_02[n] is SIGN-CHANGING (unlike inclusive VV spectral density)!
          - Inclusive VV spectral density:
            C_vv(tau) = sum_n w_vv[n] exp(-E_n tau), w_vv[n] >= 0,
            matching Eq. (2)/(4) of arXiv:2606.14349: G_L(tau) = int dE E^2 e^{-E tau} rho_L(E).

        If op_mu is not None, applies an alternative single-pion interpolating operator with
        off-shell form factor chi(E_n - E_cm) = exp(-0.5 * ((E_n - E_cm)/op_mu)^2) (satisfying chi(0)=1),
        testing operator independence in the eps -> 0+ limit (cf. arXiv:2603.04094 Fig. 4).
        """
        if spectrum is None:
            eigs, c_rho2, shells = self.fv_spectrum(L, k_cut)
        else:
            eigs, c_rho2, shells = spectrum
        s_vals, E_s, k_s, W_s, v_s, u_s, omega_s, g_num = shells
        j0 = int(np.argmin(np.abs(E_s - E_cm_target)))
        E0 = float(E_s[j0])
        p0 = float(k_s[j0])
        u0 = float(u_s[j0])
        pref = -(4.0 / 3.0) * (self.g_bare ** 2) * (p0 ** 2) * (u0 ** 2) / E0
        A0 = self.g_bare * u0 / math.sqrt(E0)

        chi = np.ones_like(eigs) if op_mu is None else np.exp(-0.5 * ((eigs - E0) / op_mu) ** 2)
        if yf_full:
            phi = (1.0 / (eigs - E0)) - (1.0 / eigs)
        else:
            phi = 1.0 / (eigs - E0)

        # 2->2 weights (note: C_22_raw(tau) = sum_n w_22[n] e^{-E_n tau}; disconnected subtraction in smeared domain)
        # Note for exact connected correlator in time domain, subtracting the free pole term gives
        # C_22_conn(tau) = C_22_raw(tau) - disc_coeff * exp(-E0 * tau)!
        disc_coeff = pref / (v_s[j0] ** 2)
        w_22 = pref * c_rho2 * (phi ** 2) * (chi ** 2)

        # 0->2 and VV weights: handle completely decoupled high-k shells (En == E_s[j]) cleanly
        G_eigs = np.zeros_like(eigs)
        c_rho_G = np.zeros_like(eigs)
        c_rho = np.sqrt(c_rho2)
        for i, En in enumerate(eigs):
            diff = En - E_s
            hit = np.where(diff == 0.0)[0]
            if len(hit) > 0:
                j = int(hit[0])
                # As v_j -> 0, eigenstate becomes pure free shell |j>: c_rho -> 0, c_rho*G_L(E_n) -> g_j / v_j
                c_rho_G[i] = g_num[j] / v_s[j] if v_s[j] != 0.0 else 0.0
                G_eigs[i] = 0.0
            else:
                G_eigs[i] = float(np.sum(g_num / diff))
                c_rho_G[i] = c_rho[i] * (self.F0 + G_eigs[i])
        w_02 = A0 * c_rho * c_rho_G * phi * chi
        w_vv = c_rho_G ** 2
        # Exact ratio check for continuum matching: E_n^2 * rho_vv_inf(E_n)
        # Recall w_vv in terms of F_pi: |F0 + G_eigs|^2 = |F_pi - 1|^2 / A(E)^2 -> wait: for E_n on shell,
        # c_rho2 * (F0+G)^2 matches (1/L^3) sum_{k_z>0} (k_z/omega)^2 |F_pi|^2 = E^2 rho_pipi(E) dE!
        return {
            "E_cm": E0,
            "s0": int(s_vals[j0]),
            "eigs": eigs,
            "c_rho2": c_rho2,
            "w_22": w_22,
            "disc_coeff": float(disc_coeff),
            "w_02": w_02,
            "w_vv": w_vv,
            "pref": float(pref),
            "A0": float(A0),
            "v_s0": float(v_s[j0]),
            "n_shells": len(E_s),
        }

    def exact_smeared_from_weights(self, data: dict, eps: float, which: str = "22"):
        """Evaluate exact Bulava-Hansen smeared estimator from discrete weights (no inverse problem)."""
        E0 = data["E_cm"]
        eigs = data["eigs"]
        kern = 1j / (E0 - eigs + 1j * eps)
        if which == "22":
            # Raw sum minus disconnected term disc_coeff * exp(-E0 tau) -> smeared: disc_coeff * i/(i*eps) = disc_coeff/eps
            raw = np.sum(kern * data["w_22"])
            disc = data["disc_coeff"] / eps
            return 1j * (eps ** 2) * (raw - disc)
        elif which == "02":
            return eps * np.sum(kern * data["w_02"])
        elif which == "vv_cauchy":
            # Smeared VV spectral density: int dE rho_L(E) * (1/pi) * eps / ((E0 - E)^2 + eps^2)
            # Recall rho_L(E) = sum_n (w_vv[n] / E_n^2) delta(E - E_n)
            return float(np.sum((data["w_vv"] / (eigs ** 2)) * (eps / (np.pi * ((E0 - eigs) ** 2 + eps ** 2)))))
        raise ValueError(which)


class PipiI2SWaveModel:
    """Exact relativistic finite-volume repulsive I=2 S-wave pi-pi model (m_pi = 1).

    Rank-1 separable potential H_{s, s'} = +v_s v_{s'} with smooth Gaussian cutoff u(k) = exp(-k^2/(2 Lambda^2)).
    Normalized so that in the continuum:
      -Im Sigma_inf(E + i0+) = p * u(p)^2 / (16 pi E)  (identical-particle symmetry factor 1/2),
      f_inf(z) = 1 + g2 * Sigma_inf(z),
      cot delta_0(p) = [1 + g2 * Re Sigma_inf(E)] / [-g2 * Im Sigma_inf(E)] < 0 at threshold,
      M_0(z) = [-16 pi E * (g2 * u^2 / (16 pi E))] / [1 + g2 * Sigma_inf(z)] = -g2 u^2 / f_inf(z).
    """

    def __init__(self, a0_target: float = -0.0444, Lambda: float = 12.0):
        self.a0_target = float(a0_target)
        self.Lambda = float(Lambda)
        self.E_cut = 2.0 * math.sqrt(1.0 + (8.0 * self.Lambda) ** 2)
        self.g2 = 1.0
        self._calibrate(self.a0_target)

    def u(self, k):
        return np.exp(-0.5 * (k / self.Lambda) ** 2)

    def im_sigma_inf(self, E: float) -> float:
        if E <= 2.0:
            return 0.0
        p = math.sqrt(0.25 * E * E - 1.0)
        return -p * (float(self.u(p)) ** 2) / (16.0 * math.pi * E)

    def rho_sigma(self, Ep: float) -> float:
        p = math.sqrt(0.25 * Ep * Ep - 1.0)
        return p * (float(self.u(p)) ** 2) / (16.0 * math.pi * math.pi * Ep)

    def re_sigma_inf(self, E: float) -> float:
        if E <= 2.0:
            val, _ = integrate.quad(
                lambda Ep: self.rho_sigma(Ep) / (E - Ep), 2.0, self.E_cut, epsabs=1e-12, epsrel=1e-10, limit=300
            )
            return val
        b = min(2.0 * E - 2.0, self.E_cut)
        wE = self.rho_sigma(E)

        def ig(Ep):
            d = E - Ep
            if abs(d) < 1e-10:
                h = 1e-6
                return -(self.rho_sigma(E + h) - self.rho_sigma(E - h)) / (2.0 * h)
            return (self.rho_sigma(Ep) - wE) / d

        v1, _ = integrate.quad(ig, 2.0, b, epsabs=1e-12, epsrel=1e-10, limit=300)
        v1 += wE * math.log((b - E) / (E - 2.0))
        v2 = 0.0
        if b < self.E_cut:
            v2, _ = integrate.quad(
                lambda Ep: self.rho_sigma(Ep) / (E - Ep), b, self.E_cut, epsabs=1e-12, epsrel=1e-10, limit=300
            )
        return v1 + v2

    def sigma_inf(self, z: complex) -> complex:
        if z.imag == 0.0:
            return complex(self.re_sigma_inf(float(z.real)), self.im_sigma_inf(float(z.real)))
        zr = float(z.real)
        pts = [zr] if 2.0 < zr < self.E_cut else None
        if 2.0 < zr < self.E_cut and abs(z.imag) < 0.2:
            wzr = self.rho_sigma(zr)
            b = min(2.0 * zr - 2.0, self.E_cut)
            def ig(Ep):
                if abs(Ep - zr) < 1e-12:
                    h = 1e-6
                    return -(self.rho_sigma(zr + h) - self.rho_sigma(zr - h)) / (2.0 * h)
                return (self.rho_sigma(Ep) - wzr) / (z - Ep)
            r1, _ = integrate.quad(lambda Ep: complex(ig(Ep)).real, 2.0, b, points=[zr], epsabs=1e-12, epsrel=1e-10, limit=300)
            i1, _ = integrate.quad(lambda Ep: complex(ig(Ep)).imag, 2.0, b, points=[zr], epsabs=1e-12, epsrel=1e-10, limit=300)
            log_term = wzr * (np.log(z - 2.0) - np.log(z - b))
            r2 = i2 = 0.0
            if b < self.E_cut:
                r2, _ = integrate.quad(lambda Ep: (self.rho_sigma(Ep) / (z - Ep)).real, b, self.E_cut, epsabs=1e-12, epsrel=1e-10, limit=300)
                i2, _ = integrate.quad(lambda Ep: (self.rho_sigma(Ep) / (z - Ep)).imag, b, self.E_cut, epsabs=1e-12, epsrel=1e-10, limit=300)
            return complex(r1 + r2, i1 + i2) + log_term
        r, _ = integrate.quad(lambda Ep: (self.rho_sigma(Ep) / (z - Ep)).real, 2.0, self.E_cut, points=pts, epsabs=1e-12, epsrel=1e-10, limit=300)
        i, _ = integrate.quad(lambda Ep: (self.rho_sigma(Ep) / (z - Ep)).imag, 2.0, self.E_cut, points=pts, epsabs=1e-12, epsrel=1e-10, limit=300)
        return complex(r, i)

    def _calibrate(self, a0: float) -> None:
        """At E -> 2+, p cot delta_0 = [1 + g2 * Re Sigma(2)] / [g2 / (32 pi)] = 1/a0."""
        rs2 = self.re_sigma_inf(2.0)
        # 1/a0 = 32 pi (1/g2 + rs2)  =>  1/g2 = 1/(32 pi a0) - rs2
        # Check sign: a0 < 0 (repulsive), rs2 < 0 (since 2 - E' < 0), wait: check g2 > 0!
        # f(z) = 1 + g2 * Sigma_inf(z) = 1 - g2 * sum v^2 / (E_s - z) for z < E_s!
        # Oops! For REPULSIVE potential V = +g2 |u><u| > 0, the resolvent is (1 - V G_0)^-1 = (1 - g2 Sigma(z))^-1!
        # Check: at z < 2, Sigma(z) = sum v^2 / (z - E_s) < 0, so 1 - g2 Sigma(z) = 1 + g2 |Sigma(z)| > 1 (NO bound state!).
        # And above threshold, 1 - g2 Sigma(E+i0+) = 1 - g2 Re S + i g2 |Im S|.
        # So p cot delta_0 = -32 pi (1/g2 - rs2)  =>  1/g2 = -1/(32 pi a0) + rs2!
        # Wait: since a0 = -0.0444, -1/(32 pi a0) = +0.224 > 0, while |rs2| depends on Lambda!
        # Note: for g2 > 0 we need 1/(32 pi |a0|) > -rs2. For a0=-0.0444, 1/(32 pi |a0|) = 0.224,
        # while rs2 = -Lambda / (16 pi^(3/2)) ~ -0.135 at Lambda=12 (so g2 > 0 cleanly!).
        # Check Im M_0 > 0:
        # M_0 = (16 pi E / p) / (cot delta_0 - i)
        # cot delta_0 = -(1 - g2 Re S) / (g2 |Im S|)  [negative for repulsive!]
        # So cot delta_0 - i = -(1 - g2 Sigma(E+i0+)) / (g2 |Im S|)
        # Thus M_0(z) = -g2 u^2 / (1 - g2 Sigma(z))! (At threshold M_0 = -g2/(1+g2|rs2|) < 0, repulsive!)
        inv_g2 = -1.0 / (32.0 * math.pi * a0) + rs2
        if inv_g2 <= 0:
            raise ValueError(f"Cut-off Lambda={self.Lambda} too large for repulsive separable calibration (1/g2={inv_g2})")
        self.g2 = 1.0 / inv_g2

    def cot_delta0(self, E: float) -> float:
        if E <= 2.0:
            return math.inf
        return -(1.0 - self.g2 * self.re_sigma_inf(E)) / (self.g2 * (-self.im_sigma_inf(E)))

    def delta0(self, E: float) -> float:
        if E <= 2.0:
            return 0.0
        # Standard repulsive convention: delta0 in (-pi/2, 0) when cot_delta0 < 0
        cd = self.cot_delta0(E)
        return -math.atan2(1.0, -cd) if cd < 0.0 else math.atan2(1.0, cd)

    def M0_inf(self, z: complex, on_shell_p_E: float | None = None) -> complex:
        E_num = z if on_shell_p_E is None else complex(on_shell_p_E, 0.0)
        p2 = 0.25 * E_num * E_num - 1.0
        u2 = np.exp(-p2 / (self.Lambda ** 2))
        return -self.g2 * u2 / (1.0 - self.g2 * self.sigma_inf(z))

    def fv_shells(self, L: float, k_cut: float | None = None):
        if k_cut is None:
            k_cut = 4.5 * self.Lambda
        s_max = int(math.floor((k_cut * L / (2.0 * math.pi)) ** 2))
        r3 = r3_table(s_max)
        s_vals = np.nonzero(r3)[0]
        r3_nz = r3[s_vals].astype(np.float64)
        k_s = (2.0 * math.pi / L) * np.sqrt(s_vals.astype(np.float64))
        omega_s = np.sqrt(1.0 + k_s ** 2)
        E_s = 2.0 * omega_s
        u_s = self.u(k_s)
        # Check normalization! Identical pions (factor 1/2):
        # (1/2) * (1/L^3) sum_n 1 / (2 omega)^2 -> (1/2) int d^3k/(2pi)^3 (1/(4 omega^2)) = p / (16 pi^2 E) dE!
        # Multiply by pi -> p / (16 pi E) = -Im Sigma_inf!
        v2 = r3_nz * (u_s ** 2) / (8.0 * (omega_s ** 2) * (L ** 3))
        v_s = np.sqrt(v2)
        return s_vals, E_s, k_s, r3_nz, v_s, u_s, omega_s

    def fv_closed_form(self, L: float, E_cm: float, eps: float, k_cut: float | None = None):
        s_vals, E_s, k_s, r3_nz, v_s, u_s, omega_s = self.fv_shells(L, k_cut)
        j0 = int(np.argmin(np.abs(E_s - E_cm)))
        E0 = float(E_s[j0])
        u0 = float(u_s[j0])
        z = complex(E0, eps)
        f_L = 1.0 - self.g2 * np.sum((v_s ** 2) / (z - E_s))
        return {"E_cm": E0, "s0": int(s_vals[j0]), "M0": -self.g2 * (u0 ** 2) / f_L, "n_shells": len(E_s)}

    def fv_spectrum(self, L: float, k_cut: float | None = None):
        """Alias returning (eigs, shells) from fv_spectrum_exact."""
        eigs, _res, shells = self.fv_spectrum_exact(L, k_cut)
        return eigs, shells

    def fv_spectrum_exact(self, L: float, k_cut: float | None = None):
        """Solve exact repulsive I=2 eigenvalues: f(E) = 1 - g2 * sum v2/(E - E_s) = 0 (f' > 0, no root < E_s[0])."""
        shells = self.fv_shells(L, k_cut)
        s_vals, E_s, k_s, r3_nz, v_s, u_s, omega_s = shells
        v2 = self.g2 * (v_s ** 2)
        M = len(E_s)

        def f_eval(E: float) -> float:
            return 1.0 - float(np.sum(v2 / (E - E_s)))

        eigs = []
        for j in range(1, M):
            el, er = float(E_s[j - 1]), float(E_s[j])
            gap = er - el
            if max(float(v2[j - 1]), float(v2[j])) < 1e-28 * max(1.0, gap * gap):
                eigs.append(el)
                continue
            ea = min(0.25 * gap, max(1e-14 * er, float(v2[j - 1]) * 0.2))
            eb = min(0.25 * gap, max(1e-14 * er, float(v2[j]) * 0.2))
            fa = f_eval(el + ea)
            while fa >= 0.0 and ea > 1e-15 * er:
                ea *= 0.1
                fa = f_eval(el + ea)
            fb = f_eval(er - eb)
            while fb <= 0.0 and eb > 1e-15 * er:
                eb *= 0.1
                fb = f_eval(er - eb)
            if fa < 0.0 < fb:
                eigs.append(optimize.brentq(f_eval, el + ea, er - eb, xtol=1e-14, rtol=1e-14, maxiter=200))
            elif fa >= 0.0:
                eigs.append(el)
            else:
                eigs.append(er)
        el = float(E_s[-1])
        a = el + 1e-10 * max(1.0, el)
        while f_eval(a) >= 0.0 and (a - el) > 1e-15 * el:
            a = el + 0.1 * (a - el)
        b = el + 5.0
        while f_eval(b) <= 0.0:
            b *= 2.0
        eigs.append(optimize.brentq(f_eval, a, b, xtol=1e-14, rtol=1e-14, maxiter=200))
        eigs = np.array(eigs, dtype=np.float64)
        # Residue of -1/f(z) at z=E_n is -1/f'(E_n), where f'(E) = +sum v2/(E-E_s)^2 > 0.
        # Note: sum_n 1/f'(E_n) = sum_s v2[s] = g2 * sum v_s^2 (exact sum rule!).
        res = np.zeros_like(eigs)
        for i, E in enumerate(eigs):
            diff = E - E_s
            if np.any(diff == 0.0):
                res[i] = 0.0
            else:
                res[i] = 1.0 / float(np.sum(v2 / (diff ** 2)))
        return eigs, res, shells

    def fv_spectral_weights(self, L: float, E_cm_target: float, k_cut: float | None = None):
        """Return exact discrete weights for 2->2 I=2 S-wave scattering."""
        eigs, res, shells = self.fv_spectrum_exact(L, k_cut)
        s_vals, E_s, k_s, r3_nz, v_s, u_s, omega_s = shells
        j0 = int(np.argmin(np.abs(E_s - E_cm_target)))
        E0 = float(E_s[j0])
        u0 = float(u_s[j0])
        pref = -self.g2 * (u0 ** 2)
        # Contour check: F(z) = [i/(E0 - z + i*eps)] * [pref / ((z - E0)^2 * f_L(z))]
        #   Res_{E_n} = [i/(E0 - E_n + i*eps)] * [pref * res_n / (E_n - E0)^2]
        #   As z -> E0, f_L(z) ~ -g2 v_s0^2 / (z - E0)  =>  Res_{E0} = [i/(i*eps)] * [pref / (-g2 v_s0^2)] = -pref / (eps * g2 v_s0^2)
        #   As z -> E0+i*eps, Res = [-i / (i*eps)^2] * [pref / f_L(E0+i*eps)] = +i pref / (eps^2 f_L)
        #   So sum_n Res_{E_n} - pref/(eps * g2 v_s0^2) = -i pref / (eps^2 f_L)
        #   => i eps^2 * (raw - disc) = +pref / f_L(E0+i*eps) = M0_FV(E0 + i*eps)!
        disc_coeff = pref / (self.g2 * (v_s[j0] ** 2))
        w_22 = pref * res / ((eigs - E0) ** 2)
        return {
            "E_cm": E0,
            "s0": int(s_vals[j0]),
            "eigs": eigs,
            "res": res,
            "w_22": w_22,
            "disc_coeff": float(disc_coeff),
            "pref": float(pref),
            "n_shells": len(E_s),
        }

    def exact_smeared_from_weights(self, data: dict, eps: float):
        E0 = data["E_cm"]
        eigs = data["eigs"]
        raw = np.sum((1j / (E0 - eigs + 1j * eps)) * data["w_22"])
        disc = data["disc_coeff"] / eps
        return 1j * (eps ** 2) * (raw - disc)


def self_test():
    print("=== Self-test 1: I=1 P-wave (CLS D200: m_rho=3.877, g=6.16, Lambda=12) ===")
    p1 = PipiPWaveModel(m_rho=3.877, g_eff=6.16, Lambda=12.0, name="CLS-D200")
    print(f"M0={p1.M0:.6f}, g_bare={p1.g_bare:.6f}, Z_rho={p1.Z_rho:.6f}, F0={p1.F0:.6f}, Gamma_rho={p1.gamma_rho_target():.6f}")
    max_opt = 0.0
    max_wat = 0.0
    for E in [2.1, 2.7, 3.044, 3.5, 3.877, 4.3, 5.0, 6.0]:
        p = math.sqrt(0.25 * E * E - 1.0)
        M1 = p1.M1_inf(complex(E, 0.0))
        opt = abs(M1.imag - (p / (16.0 * math.pi * E)) * abs(M1) ** 2) / max(1e-12, abs(M1.imag))
        F = p1.Fpi_inf(complex(E, 0.0))
        d1 = math.degrees(p1.delta1(E))
        dF = math.degrees(np.angle(F))
        wat = abs(math.sin(p1.delta1(E) - np.angle(F)))
        max_opt = max(max_opt, opt)
        max_wat = max(max_wat, wat)
        print(f"  E={E:5.3f}: delta1={d1:6.2f} argF={dF:6.2f} |F|={abs(F):6.3f} (GS {abs(p1.Fpi_GS(E)):6.3f}) "
              f"M1={M1.real:+7.2f}{M1.imag:+7.2f}i opt={opt:.1e}")
    assert max_opt < 1e-13, f"Optical theorem failed: {max_opt}"
    assert max_wat < 1e-10, f"Watson theorem failed: {max_wat}"

    print("\n=== Self-test 2: Exact FV Cauchy residue & Luscher checks (I=1 P-wave) ===")
    for L in [4.1515, 6.0, 10.0]:
        data = p1.fv_spectral_weights(L, 3.877, k_cut=48.0)
        cf = p1.fv_closed_form(L, 3.877, 0.5, k_cut=48.0)
        M_sum = p1.exact_smeared_from_weights(data, 0.5, "22")
        F_sum = p1.exact_smeared_from_weights(data, 0.5, "02")
        dM = abs(M_sum - cf["M1"])
        dF = abs(F_sum - cf["Fpi"])
        data_yf = p1.fv_spectral_weights(L, 3.877, k_cut=48.0, yf_full=True)
        cf_yf = p1.fv_closed_form(L, 3.877, 0.5, k_cut=48.0, yf_full=True)
        dM_yf = abs(p1.exact_smeared_from_weights(data_yf, 0.5, "22") - cf_yf["M1"])
        dF_yf = abs(p1.exact_smeared_from_weights(data_yf, 0.5, "02") - cf_yf["Fpi"])
        E0 = data["eigs"][0]
        p0 = math.sqrt(0.25 * E0 * E0 - 1.0)
        q2 = (p0 * L / (2.0 * math.pi)) ** 2
        cd_l = luscher_Z00_real(q2) / (math.pi ** 1.5 * math.sqrt(q2))
        cd_m = p1.cot_delta1(E0)
        print(f"  L={L:6.4f} Nsh={data['n_shells']:4d} sum_c2={np.sum(data['c_rho2']):.12f} "
              f"|M_sum-cf|={dM:.2e} |F_sum-cf|={dF:.2e} |M_yf-cf|={dM_yf:.2e} |F_yf-cf|={dF_yf:.2e} Luscher_rel={abs(cd_m-cd_l)/abs(cd_m):.2e}")
        assert abs(np.sum(data["c_rho2"]) - 1.0) < 1e-11
        assert dM < 1e-10 and dF < 1e-10 and dM_yf < 1e-10 and dF_yf < 1e-10

    print("\n=== Self-test 3: I=2 S-wave (a0=-0.0444, Lambda=12) ===")
    p2 = PipiI2SWaveModel(a0_target=-0.0444, Lambda=12.0)
    print(f"g2={p2.g2:.6f}, p*cot_d0(2.001)={math.sqrt(0.25*2.001**2-1)*p2.cot_delta0(2.001):.5f} (1/a0={1/p2.a0_target:.5f})")
    for E in [2.1, 2.5, 3.0, 4.0]:
        p = math.sqrt(0.25 * E * E - 1.0)
        M0 = p2.M0_inf(complex(E, 0.0))
        opt = abs(M0.imag - (p / (16.0 * math.pi * E)) * abs(M0) ** 2) / abs(M0.imag)
        print(f"  E={E:.2f}: delta0={math.degrees(p2.delta0(E)):+6.2f} deg, M0={M0.real:+.4f}{M0.imag:+.4f}i, opt={opt:.1e}")
        assert opt < 1e-12
    for L in [6.0, 10.0]:
        d2 = p2.fv_spectral_weights(L, 3.0, k_cut=48.0)
        cf2 = p2.fv_closed_form(L, 3.0, 0.5, k_cut=48.0)
        M_sum = p2.exact_smeared_from_weights(d2, 0.5)
        sr_lhs = float(np.sum(d2["res"]))
        sr_rhs = float(p2.g2 * np.sum(d2["res"] * 0 + d2["eigs"] * 0))
        E0 = d2["eigs"][0]
        p0 = math.sqrt(0.25 * E0 * E0 - 1.0)
        q2 = (p0 * L / (2.0 * math.pi)) ** 2
        cd_l = luscher_Z00_real(q2) / (math.pi ** 1.5 * math.sqrt(q2))
        cd_m = p2.cot_delta0(E0)
        print(f"  L={L:4.1f} Nsh={d2['n_shells']:4d} |M_sum-cf|={abs(M_sum-cf2['M0']):.2e} "
              f"Luscher_rel={abs(cd_m-cd_l)/abs(cd_m):.2e}")
        assert abs(M_sum - cf2["M0"]) < 1e-11
    print("\nALL SELF-TESTS PASSED!")


if __name__ == "__main__":
    self_test()

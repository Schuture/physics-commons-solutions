"""Exact CompOSE EOS loader, Maxwell-CSS weak-1PT builder, TOV + Love number (k2, Lambda),
and relativistic radial oscillation (f0) solver in geometric units (G = c = 1).

All internal computations use:
  length in km, mass in km (G M_sun / c^2 = 1.476625038050125 km),
  pressure and energy density in MeV/fm^3 converted via CONV_MEV_FM3_TO_KM2.
"""
from __future__ import annotations

import os
from dataclasses import dataclass
from typing import Optional, Tuple, List

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import PchipInterpolator, CubicSpline
from scipy.optimize import brentq

# Physical constants (CODATA 2018 / IAU 2015 nominal solar mass parameter)
C_LIGHT_M_S = 299792458.0
G_M_SUN_C2_KM = 1.476625038050125       # G M_sun / c^2 [km]
M_SUN_KG = 1.988409870698051e30
EV_J = 1.602176634e-19
MEV_FM3_TO_PA = 1e6 * EV_J * 1e45       # 1 MeV/fm^3 in Pa (= J/m^3)
G_SI = 6.67430e-11
# 1 MeV/fm^3 -> geometric km^-2: (G / c^4) * (MeV/fm^3 in Pa) * (1000 m/km)^2
CONV_MEV_FM3_TO_KM2 = (G_SI / C_LIGHT_M_S**4) * MEV_FM3_TO_PA * 1e6
# 1 MeV/fm^3 -> g/cm^3 (mass-energy equiv):
MEV_FM3_TO_G_CM3 = (1e6 * EV_J * 1e39) / (C_LIGHT_M_S**2) * 1e3  # 1.78266192e12 g/cm^3
# Wait: verify! 1 MeV = 1.602176634e-13 J; /c^2 = 1.78266192e-30 kg = 1.78266192e-27 g; /1e-39 cm^3 = 1.78266192e12 g/cm^3.
MEV_FM3_TO_G_CM3 = (1e6 * EV_J / C_LIGHT_M_S**2) * 1e3 / 1e-39
# Note: 1 km^-1 in Hz: c / (2*pi * 1000 m)
KM_INV_TO_HZ = C_LIGHT_M_S / 1000.0
HZ_TO_KM_INV = 1.0 / KM_INV_TO_HZ
# Nuclear saturation density
N0_FM3 = 0.16
# Reference nucleon mass for baryon mass (CompOSE standard QHC19/Togashi m_n = 939.565 MeV)
M_N_MEV = 939.565


@dataclass
class EOS:
    """Zero-temperature barotropic EOS with optional sharp Maxwell phase transition."""
    name: str
    nb: np.ndarray        # fm^-3 (strictly increasing, duplicate jump points nudged only if needed)
    eps: np.ndarray       # MeV/fm^3
    p: np.ndarray         # MeV/fm^3
    mu: np.ndarray        # MeV (baryon chemical potential = (eps+p)/nb)
    cs2: np.ndarray       # dimensionless (dP/deps)
    # Optional sharp Maxwell transition metadata (in MeV/fm^3 and fm^-3)
    has_1pt: bool = False
    p_trans: float = 0.0
    eps_h: float = 0.0
    eps_q: float = 0.0
    n_on: float = 0.0
    n_fin: float = 0.0
    mu_trans: float = 0.0
    # Smooth mixed-phase interval if softened Maxwell (Gibbs-like / finite slope)
    is_smooth_1pt: bool = False
    # Exact analytic CSS branch for quark phase (optional)
    css_cs2: Optional[float] = None
    css_eps0: Optional[float] = None

    def __post_init__(self):
        # Clean strictly increasing arrays for interpolation (separate hadronic and quark if has_1pt)
        self.log_p = np.log(np.maximum(self.p, 1e-30))
        self.log_eps = np.log(np.maximum(self.eps, 1e-30))
        self.log_nb = np.log(np.maximum(self.nb, 1e-30))

        # Monotonic p -> eps, nb, cs2 handling Maxwell plateau via left/right branches
        if self.has_1pt and not self.is_smooth_1pt:
            mask_h = (self.p < self.p_trans * (1.0 - 1e-10)) & (self.nb < self.n_on * (1.0 - 1e-10))
            mask_q = (self.p > self.p_trans * (1.0 + 1e-10)) & (self.nb > self.n_fin * (1.0 + 1e-10))
            # Ensure boundary points are included cleanly (zero quark-branch contamination in hadronic branch)
            p_h = np.append(self.p[mask_h], self.p_trans)
            e_h = np.append(self.eps[mask_h], self.eps_h)
            n_h = np.append(self.nb[mask_h], self.n_on)
            c_h = np.append(self.cs2[mask_h], self.cs2[mask_h][-1])

            p_q = np.insert(self.p[mask_q], 0, self.p_trans)
            e_q = np.insert(self.eps[mask_q], 0, self.eps_q)
            n_q = np.insert(self.nb[mask_q], 0, self.n_fin)
            c_q = np.insert(self.cs2[mask_q], 0, self.css_cs2 if self.css_cs2 is not None else self.cs2[mask_q][0])

            if np.any(e_h > self.eps_h * (1.0 + 1e-8)) or np.any(e_q < self.eps_q * (1.0 - 1e-8)):
                raise ValueError(f"EOS {self.name}: phase-branch contamination detected at Maxwell transition!")

            # Keep strictly increasing p
            self._lp_h, self._le_h, self._ln_h, self._cs2_h = _dedup_log(p_h, e_h, n_h, c_h)
            self._lp_q, self._le_q, self._ln_q, self._cs2_q = _dedup_log(p_q, e_q, n_q, c_q)

            self._interp_eh = PchipInterpolator(self._lp_h, self._le_h, extrapolate=True)
            self._interp_nh = PchipInterpolator(self._lp_h, self._ln_h, extrapolate=True)
            self._interp_ch = PchipInterpolator(self._lp_h, self._cs2_h, extrapolate=False)
            self._interp_eq = PchipInterpolator(self._lp_q, self._le_q, extrapolate=True)
            self._interp_nq = PchipInterpolator(self._lp_q, self._ln_q, extrapolate=True)
            self._interp_cq = PchipInterpolator(self._lp_q, self._cs2_q, extrapolate=False)
            self._interp_p_from_n = None
        else:
            # Remove non-strictly increasing p points
            lp, le, ln, cs = _dedup_log(self.p, self.eps, self.nb, self.cs2)
            self._lp = lp
            self._le = le
            self._ln = ln
            self._cs = cs
            self._interp_e = PchipInterpolator(lp, le, extrapolate=True)
            self._interp_n = PchipInterpolator(lp, ln, extrapolate=True)
            self._interp_c = PchipInterpolator(lp, cs, extrapolate=False)
            # Also direct p(nb) and eps(nb)
            self._interp_p_from_n = PchipInterpolator(ln, lp, extrapolate=True)
            self._interp_e_from_n = PchipInterpolator(ln, le, extrapolate=True)
            self._interp_c_from_n = PchipInterpolator(ln, cs, extrapolate=False)
            self._lp_min, self._lp_max = lp[0], lp[-1]
            # Fast dense lookup table for ODE integration (exact Pchip values evaluated once!)
            self._lp_lut = np.linspace(lp[0], lp[-1], 2000)
            self._le_lut = self._interp_e(self._lp_lut)
            self._ln_lut = self._interp_n(self._lp_lut)
            de_dl = self._interp_e.derivative()(self._lp_lut)
            p_l = np.exp(self._lp_lut)
            e_l = np.exp(self._le_lut)
            self._cs_lut = np.where(de_dl > 0, (p_l / e_l) / np.maximum(de_dl, 1e-30), np.interp(self._lp_lut, lp, cs))
            self._cs_lut = np.clip(self._cs_lut, 1e-8, 5.0)
            self._dlp_lut = self._lp_lut[1] - self._lp_lut[0]

        if self.has_1pt and not self.is_smooth_1pt:
            self._lph_lut = np.linspace(self._lp_h[0], self._lp_h[-1], 1200)
            self._leh_lut = self._interp_eh(self._lph_lut)
            self._lnh_lut = self._interp_nh(self._lph_lut)
            deh_dl = self._interp_eh.derivative()(self._lph_lut)
            ph_l = np.exp(self._lph_lut)
            eh_l = np.exp(self._leh_lut)
            self._csh_lut = np.where(deh_dl > 0, (ph_l / eh_l) / np.maximum(deh_dl, 1e-30), np.interp(self._lph_lut, self._lp_h, self._cs2_h))
            self._csh_lut = np.clip(self._csh_lut, 1e-8, 5.0)
            self._dlph_lut = self._lph_lut[1] - self._lph_lut[0]
            self._lpq_lut = np.linspace(self._lp_q[0], self._lp_q[-1], 800)
            self._leq_lut = self._interp_eq(self._lpq_lut)
            self._lnq_lut = self._interp_nq(self._lpq_lut)
            self._csq_lut = np.clip(np.interp(self._lpq_lut, self._lp_q, self._cs2_q), 1e-8, 5.0)
            self._dlpq_lut = self._lpq_lut[1] - self._lpq_lut[0]

    def eps_nb_cs2_of_p(self, p_mev: float) -> Tuple[float, float, float]:
        """Return (eps [MeV/fm^3], nb [fm^-3], cs2) for given p [MeV/fm^3] using fast linear lookup on Pchip grid."""
        if p_mev <= 0.0:
            return 0.0, 0.0, 0.0
        lp = float(np.log(p_mev))
        if self.has_1pt and not self.is_smooth_1pt:
            if p_mev <= self.p_trans:
                x = (lp - self._lph_lut[0]) / self._dlph_lut
                if x <= 0.0:
                    e = float(np.exp(self._interp_eh(lp)))
                    n = float(np.exp(self._interp_nh(lp)))
                    c = float(self._csh_lut[0])
                elif x >= len(self._lph_lut) - 1:
                    e = float(np.exp(self._leh_lut[-1]))
                    n = float(np.exp(self._lnh_lut[-1]))
                    c = float(self._csh_lut[-1])
                else:
                    i = int(x); f = x - i
                    e = float(np.exp(self._leh_lut[i] + f * (self._leh_lut[i+1] - self._leh_lut[i])))
                    n = float(np.exp(self._lnh_lut[i] + f * (self._lnh_lut[i+1] - self._lnh_lut[i])))
                    c = float(self._csh_lut[i] + f * (self._csh_lut[i+1] - self._csh_lut[i]))
            else:
                if self.css_cs2 is not None and self.css_eps0 is not None:
                    e = self.css_eps0 + p_mev / self.css_cs2
                    denom = self.css_cs2 * self.css_eps0 + (1.0 + self.css_cs2) * p_mev
                    denom0 = self.css_cs2 * self.css_eps0 + (1.0 + self.css_cs2) * self.p_trans
                    n = self.n_fin * (denom / denom0) ** (1.0 / (1.0 + self.css_cs2))
                    c = float(self.css_cs2)
                else:
                    e = float(np.exp(self._interp_eq(lp)))
                    n = float(np.exp(self._interp_nq(lp)))
                    c = float(self._interp_cq(np.clip(lp, self._lp_q[0], self._lp_q[-1])))
            return e, n, max(c, 1e-8)
        else:
            x = (lp - self._lp_lut[0]) / self._dlp_lut
            if x <= 0.0:
                e = float(np.exp(self._interp_e(lp)))
                n = float(np.exp(self._interp_n(lp)))
                c = float(self._cs_lut[0])
            elif x >= len(self._lp_lut) - 1:
                e = float(np.exp(self._interp_e(lp)))
                n = float(np.exp(self._interp_n(lp)))
                c = float(self._cs_lut[-1])
            else:
                i = int(x); f = x - i
                e = float(np.exp(self._le_lut[i] + f * (self._le_lut[i+1] - self._le_lut[i])))
                n = float(np.exp(self._ln_lut[i] + f * (self._ln_lut[i+1] - self._ln_lut[i])))
                c = float(self._cs_lut[i] + f * (self._cs_lut[i+1] - self._cs_lut[i]))
            return e, n, max(c, 1e-8)

    def p_eps_cs2_of_n(self, nb_fm3: float) -> Tuple[float, float, float]:
        """Return (p [MeV/fm^3], eps [MeV/fm^3], cs2) for given nb [fm^-3]."""
        if self.has_1pt and not self.is_smooth_1pt:
            if nb_fm3 <= self.n_on:
                ln = np.log(nb_fm3)
                lp = float(np.interp(ln, self._ln_h, self._lp_h))
                e, _, c = self.eps_nb_cs2_of_p(np.exp(lp))
                return float(np.exp(lp)), e, c
            elif nb_fm3 < self.n_fin:
                # Inside Maxwell plateau: interpolate eps linearly in n at fixed mu_trans
                e = self.eps_h + self.mu_trans * (nb_fm3 - self.n_on)
                return self.p_trans, e, 0.0
            else:
                # Invert analytic CSS n(P)
                if self.css_cs2 is not None and self.css_eps0 is not None:
                    denom0 = self.css_cs2 * self.css_eps0 + (1.0 + self.css_cs2) * self.p_trans
                    denom = denom0 * (nb_fm3 / self.n_fin) ** (1.0 + self.css_cs2)
                    p_mev = (denom - self.css_cs2 * self.css_eps0) / (1.0 + self.css_cs2)
                    e = self.css_eps0 + p_mev / self.css_cs2
                    return float(p_mev), float(e), float(self.css_cs2)
                ln = np.log(nb_fm3)
                lp = float(np.interp(ln, self._ln_q, self._lp_q))
                e, _, c = self.eps_nb_cs2_of_p(np.exp(lp))
                return float(np.exp(lp)), e, c
        else:
            ln = np.log(nb_fm3)
            p_mev = float(np.exp(self._interp_p_from_n(ln)))
            e_mev = float(np.exp(self._interp_e_from_n(ln)))
            dp_de = (p_mev / e_mev) * float(self._interp_p_from_n.derivative()(ln) / self._interp_e_from_n.derivative()(ln))
            return p_mev, e_mev, max(float(dp_de), 1e-8)

    def trace_anomaly(self, nb_arr: np.ndarray) -> np.ndarray:
        """Normalized trace anomaly Delta = 1/3 - P/eps."""
        out = np.empty_like(nb_arr, dtype=float)
        for i, n in enumerate(nb_arr):
            p, e, _ = self.p_eps_cs2_of_n(float(n))
            out[i] = 1.0 / 3.0 - p / e
        return out


def _dedup_log(p, eps, nb, cs2):
    """Keep strictly increasing p (and eps, nb) in log space."""
    order = np.argsort(p, kind="mergesort")
    p, eps, nb, cs2 = p[order], eps[order], nb[order], cs2[order]
    keep = [0]
    for i in range(1, len(p)):
        if p[i] > p[keep[-1]] * (1.0 + 1e-11) and eps[i] > eps[keep[-1]] * (1.0 + 1e-11):
            keep.append(i)
    keep = np.array(keep)
    return np.log(p[keep]), np.log(eps[keep]), np.log(nb[keep]), cs2[keep]


def load_compose_eos(eos_dir: str, name: Optional[str] = None, check_thermo: bool = False) -> EOS:
    """Load a 1D cold beta-equilibrated CompOSE EOS directory."""
    if name is None:
        name = os.path.basename(eos_dir.rstrip("/"))
    th_file = os.path.join(eos_dir, "eos.thermo.ns")
    nb_file = os.path.join(eos_dir, "eos.nb.ns")
    if not os.path.exists(th_file):
        th_file = os.path.join(eos_dir, "eos.thermo")
        nb_file = os.path.join(eos_dir, "eos.nb")

    nb_all = np.loadtxt(nb_file, skiprows=2)
    with open(th_file, "r") as f:
        hdr = f.readline().split()
        mn_mev = float(hdr[0])
        rows = []
        for line in f:
            parts = line.split()
            if len(parts) < 10:
                continue
            i_nb = int(parts[1])
            q1 = float(parts[3])  # p / n_B [MeV]
            q3 = float(parts[5])  # mu_B / m_n - 1
            q7 = float(parts[9])  # e / (n_B m_n) - 1
            rows.append((i_nb, q1, q3, q7))

    arr = np.array(rows)
    idx = arr[:, 0].astype(int) - 1
    nb = nb_all[idx]
    p = nb * arr[:, 1]
    eps = nb * mn_mev * (1.0 + arr[:, 3])
    mu_tab = mn_mev * (1.0 + arr[:, 2])
    mu_calc = (eps + p) / nb

    # Filter strictly positive pressure & energy density
    valid = (p > 0) & (eps > 0) & (nb > 0)
    nb, p, eps, mu_tab, mu_calc = nb[valid], p[valid], eps[valid], mu_tab[valid], mu_calc[valid]

    # Sort by nb
    ord_n = np.argsort(nb)
    nb, p, eps, mu_tab, mu_calc = nb[ord_n], p[ord_n], eps[ord_n], mu_tab[ord_n], mu_calc[ord_n]

    # Compute cs2 = dP/deps via finite differences on monotonic core grid
    # Remove non-increasing p (rare numerical noise in crust)
    keep = [0]
    for i in range(1, len(p)):
        if nb[i] > nb[keep[-1]] and p[i] > p[keep[-1]] and eps[i] > eps[keep[-1]]:
            keep.append(i)
    keep = np.array(keep)
    nb, p, eps, mu_tab, mu_calc = nb[keep], p[keep], eps[keep], mu_tab[keep], mu_calc[keep]

    lp_s = np.log(p)
    le_s = np.log(eps)
    cs2 = np.gradient(lp_s, le_s) * (p / eps)
    cs2 = np.clip(cs2, 1e-8, 5.0)

    if check_thermo:
        rel_mu = np.max(np.abs(mu_tab - mu_calc) / mu_calc)
        print(f"[EOS {name}] N={len(nb)}, nb=[{nb[0]:.2e}, {nb[-1]:.3f}] fm^-3, max|mu_tab-(e+P)/n|/mu = {rel_mu:.3e}")

    return EOS(name=name, nb=nb, eps=eps, p=p, mu=mu_calc, cs2=cs2)


def build_css_1pt_eos(
    had: EOS,
    n_on_n0: float,
    delta_n_n0: float,
    cs2_q: float,
    name: Optional[str] = None,
    smooth_width_n0: float = 0.0,
) -> EOS:
    """Build a thermodynamically consistent Maxwell CSS 1PT EOS on top of hadronic baseline `had`.

    Exact Maxwell construction:
      For n <= n_on: identical to `had`.
      At n = n_on: P_t = P_had(n_on), eps_h = eps_had(n_on), mu_t = (eps_h + P_t) / n_on.
      Jump to n_fin = n_on + delta_n at constant P_t and constant mu_t:
        eps_q = mu_t * n_fin - P_t = eps_h + mu_t * delta_n.
      For n >= n_fin: constant speed of sound cs2_q:
        eps(P) = eps_q + (P - P_t) / cs2_q = css_eps0 + P / cs2_q,
        n(P)   = n_fin * ((cs2_q*css_eps0 + (1+cs2_q)*P) / (cs2_q*css_eps0 + (1+cs2_q)*P_t))^(1/(1+cs2_q)).

    Verify thermodynamic identity:
      dP/dn = cs2_q * (eps + P) / n = cs2_q * mu  =>  (eps + P)/n = mu(P) matches!

    If smooth_width_n0 > 0, constructs a Gibbs-like smoothed finite-slope transition of
    half-width smooth_width_n0 (with continuous P(mu) via cubic/tanh interpolation of n(mu)
    matching n_H and n_Q at the boundaries, so dP = n dmu is exact!).
    """
    n_on = n_on_n0 * N0_FM3
    dn = delta_n_n0 * N0_FM3
    n_fin = n_on + dn
    if name is None:
        tag = f"sm{smooth_width_n0:.2f}" if smooth_width_n0 > 0 else "Max"
        name = f"{had.name}_1PT_{tag}_non{n_on_n0:.2f}_dn{delta_n_n0:.2f}_cs{cs2_q:.2f}"

    p_t, eps_h, cs2_h_on = had.p_eps_cs2_of_n(n_on)
    mu_t = (eps_h + p_t) / n_on
    eps_q = mu_t * n_fin - p_t
    css_eps0 = eps_q - p_t / cs2_q

    if smooth_width_n0 <= 0.0:
        # Sharp Maxwell table (with fine sampling near n_on and in quark phase)
        mask_h = (had.nb < n_on * (1.0 - 1e-8)) & (had.p < p_t * (1.0 - 1e-8))
        nb_h = np.concatenate([had.nb[mask_h], [n_on]])
        p_h = np.concatenate([had.p[mask_h], [p_t]])
        e_h = np.concatenate([had.eps[mask_h], [eps_h]])
        mu_h = (e_h + p_h) / nb_h
        c_h = np.concatenate([had.cs2[mask_h], [cs2_h_on]])

        n_q_grid = np.concatenate([[n_fin], np.geomspace(n_fin * (1.0 + 1e-7), max(2.2, n_fin * 4.0), 159)])
        denom0 = cs2_q * css_eps0 + (1.0 + cs2_q) * p_t
        denom = denom0 * (n_q_grid / n_fin) ** (1.0 + cs2_q)
        p_q = (denom - cs2_q * css_eps0) / (1.0 + cs2_q)
        e_q = css_eps0 + p_q / cs2_q
        p_q[0] = p_t
        e_q[0] = eps_q
        mu_q = (e_q + p_q) / n_q_grid
        mu_q[0] = mu_t
        c_q = np.full_like(n_q_grid, cs2_q)

        # Combine (note: duplicate p_t is handled by EOS.__post_init__ via has_1pt=True)
        nb_all = np.concatenate([nb_h, n_q_grid])
        p_all = np.concatenate([p_h, p_q])
        e_all = np.concatenate([e_h, e_q])
        mu_all = np.concatenate([mu_h, mu_q])
        c_all = np.concatenate([c_h, c_q])
        return EOS(
            name=name, nb=nb_all, eps=e_all, p=p_all, mu=mu_all, cs2=c_all,
            has_1pt=True, p_trans=p_t, eps_h=eps_h, eps_q=eps_q,
            n_on=n_on, n_fin=n_fin, mu_trans=mu_t,
            is_smooth_1pt=False, css_cs2=cs2_q, css_eps0=css_eps0,
        )
    else:
        # Gibbs-like / smooth finite-slope transition constructed EXACTLY in P(mu)!
        # Match hadronic branch at n_1 = n_on - w/2*n0 and quark branch at n_2 = n_fin + w/2*n0
        # Wait: simpler & thermodynamically EXACT: construct n(mu) linearly (or C1 Hermite)
        # between mu_1 = mu_H(n_1) and mu_2 = mu_Q(n_2) where n_1 = n_on, mu_1 = mu_t,
        # and mu_2 = mu_t + dmu_mix such that the pressure matches P_Q(mu_2) = P_H(mu_1) + int_{mu_1}^{mu_2} n_mix dmu!
        # Let n_1 = max(n_on - 0.5*smooth_width_n0*N0_FM3, 1.05*N0_FM3) and build exact P(mu) cubic Hermite
        # between mu_1 and mu_2 so dP/dmu = n(mu) >= 0 and d^2P/dmu^2 = dn/dmu > 0 everywhere!
        n1 = max(n_on - 0.5 * smooth_width_n0 * N0_FM3, 1.2 * N0_FM3)
        p1, e1, c1 = had.p_eps_cs2_of_n(n1)
        mu1 = (e1 + p1) / n1
        dn_dmu1 = n1 / (mu1 * c1)

        # Quark branch pressure as function of mu:
        # From n(P) and mu = (e+P)/n, note:
        #   mu(P) = (css_eps0 + (1+cs2_q)/cs2_q * P) / n(P)
        #   = mu_t * (denom/denom0)^(cs2_q/(1+cs2_q))
        # So P_Q(mu) = [denom0 * (mu/mu_t)^((1+cs2_q)/cs2_q) - cs2_q * css_eps0] / (1+cs2_q)
        denom0 = cs2_q * css_eps0 + (1.0 + cs2_q) * p_t

        def pq_nq_of_mu(mu):
            fac = (mu / mu_t) ** ((1.0 + cs2_q) / cs2_q)
            p_ = (denom0 * fac - cs2_q * css_eps0) / (1.0 + cs2_q)
            n_ = n_fin * (mu / mu_t) ** (1.0 / cs2_q)
            return p_, n_

        # Choose n2 = n_fin + 0.5*smooth_width_n0*N0_FM3 -> mu2
        n2 = n_fin + 0.5 * smooth_width_n0 * N0_FM3
        mu2 = mu_t * (n2 / n_fin) ** cs2_q
        p2, n2_chk = pq_nq_of_mu(mu2)
        dn_dmu2 = n2 / (mu2 * cs2_q)

        # Build exact C^1 cubic Hermite P(mu) on [mu1, mu2] matching (p1, n1) and (p2, n2):
        # Verify monotonicity & convexity (cs2 in (0, 1])!
        dmu = mu2 - mu1
        mu_m = np.linspace(mu1, mu2, 80)
        t = (mu_m - mu1) / dmu
        h00 = 2*t**3 - 3*t**2 + 1
        h10 = t**3 - 2*t**2 + t
        h01 = -2*t**3 + 3*t**2
        h11 = t**3 - t**2
        p_m = h00*p1 + h10*dmu*n1 + h01*p2 + h11*dmu*n2
        dh00 = (6*t**2 - 6*t) / dmu
        dh10 = (3*t**2 - 4*t + 1)
        dh01 = (-6*t**2 + 6*t) / dmu
        dh11 = (3*t**2 - 2*t)
        n_m = dh00*p1 + dh10*n1 + dh01*p2 + dh11*n2
        d2h00 = (12*t - 6) / dmu**2
        d2h10 = (6*t - 4) / dmu
        d2h01 = (-12*t + 6) / dmu**2
        d2h11 = (6*t - 2) / dmu
        dn_dmu_m = d2h00*p1 + d2h10*n1 + d2h01*p2 + d2h11*n2
        e_m = mu_m * n_m - p_m
        c_m = n_m / (mu_m * np.maximum(dn_dmu_m, 1e-30))

        # Check stability: if dn_dmu_m <= 0, widen slightly until convex (or fallback to linear P'(mu))
        if np.any(dn_dmu_m <= 0) or np.any(n_m <= 0):
            # Fallback: increase smooth_width_n0 iteratively — wait, use exact linear P_Q-P_H crossing?
            # Actually for a Gibbs mixed phase, P(mu) is strictly convex iff n_m is strictly increasing!
            # Use a 2-piece exact Legendre-stable quadratic/linear match in n(mu) matching area P2-P1:
            avg_n = (p2 - p1) / dmu
            if not (n1 < avg_n < n2):
                raise ValueError(f"Cannot build monotone smoothed 1PT: n1={n1}, avg={avg_n}, n2={n2}")
            # Two-segment piecewise linear n(mu) with knot at mu_k = mu1 + alpha*dmu, n_k = ...
            # Simplest C0-n (continuous n, P, mu; jump in cs2 = mixed phase!) matching integral:
            # Choose knot mu_k where slope switches: actually P_mix(mu) = p1 + n1*(mu-mu1) + A*(mu-mu1)^2 works when avg_n = (n1+n2)/2
            # Better: exact monotone blend n(mu) = n1 + (n2-n1)*t^beta, int_0^1 t^beta dt = 1/(1+beta) = (avg_n - n1)/(n2 - n1)!
            frac = (avg_n - n1) / (n2 - n1)
            beta = 1.0 / frac - 1.0
            n_m = n1 + (n2 - n1) * t**beta
            p_m = p1 + dmu * (n1 * t + (n2 - n1) * t**(beta + 1.0) / (beta + 1.0))
            dn_dmu_m = (n2 - n1) * beta * np.maximum(t, 1e-12)**(beta - 1.0) / dmu
            e_m = mu_m * n_m - p_m
            c_m = n_m / (mu_m * np.maximum(dn_dmu_m, 1e-30))

        # Assemble hadronic + smoothed mixed + quark
        mask_h = had.nb < n1 * (1.0 - 1e-6)
        nb_h = had.nb[mask_h]
        p_h = had.p[mask_h]
        e_h = had.eps[mask_h]
        mu_h = (e_h + p_h) / nb_h
        c_h = had.cs2[mask_h]

        mu_q = np.geomspace(mu2 * (1.0 + 1e-6), max(mu2 * 2.0, 2200.0), 140)
        p_q, n_q = pq_nq_of_mu(mu_q)
        e_q = mu_q * n_q - p_q
        c_q = np.full_like(mu_q, cs2_q)

        nb_all = np.concatenate([nb_h, n_m, n_q])
        p_all = np.concatenate([p_h, p_m, p_q])
        e_all = np.concatenate([e_h, e_m, e_q])
        mu_all = np.concatenate([mu_h, mu_m, mu_q])
        c_all = np.concatenate([c_h, c_m, c_q])
        return EOS(
            name=name, nb=nb_all, eps=e_all, p=p_all, mu=mu_all, cs2=np.clip(c_all, 1e-6, 5.0),
            has_1pt=True, p_trans=p_t, eps_h=eps_h, eps_q=eps_q,
            n_on=n_on, n_fin=n_fin, mu_trans=mu_t,
            is_smooth_1pt=True, css_cs2=cs2_q, css_eps0=css_eps0,
        )


def build_thermal_eos(cold: EOS, gamma_th: float, s_th_mev: float) -> EOS:
    """Create a constant-entropy-proxy / constant-thermal-energy-per-baryon effective hot barotrope:
    eps_th(n) = s_th_mev * n   [MeV/fm^3]  (so specific thermal energy = s_th_mev [MeV/baryon] = const)
    P_th(n)   = (gamma_th - 1) * eps_th(n) = (gamma_th - 1) * s_th_mev * n.
    Wait: for exact adiabatic index at constant entropy s, P_th(n) = K_th * n^gamma_th and
    eps_th(n) = P_th(n) / (gamma_th - 1). We use constant specific entropy K_th chosen so that
    at reference density n_ref = 3*n0, eps_th/n = s_th_mev!
    This satisfies the exact first law d(eps/n) = -P d(1/n) at constant entropy, so
      cs2_hot = d(P_c + P_th)/d(eps_c + eps_th) is thermodynamically exact!
    """
    n_ref = 3.0 * N0_FM3
    k_th = (gamma_th - 1.0) * s_th_mev / (n_ref ** (gamma_th - 1.0))

    nb = cold.nb.copy()
    eps_th = k_th * nb**gamma_th / (gamma_th - 1.0)
    p_th = k_th * nb**gamma_th
    eps = cold.eps + eps_th
    p = cold.p + p_th
    mu = (eps + p) / nb
    # Exact cs2 = ( (e_c+p_c)*cs2_c + gamma_th * p_th ) / (e + p)
    # Check: dP/dn = (e_c+p_c)/n * cs2_c + gamma_th * p_th / n; de/dn = (e_c+p_c)/n + (e_th+p_th)/n = (e+p)/n.
    cs2 = ((cold.eps + cold.p) * cold.cs2 + gamma_th * p_th) / (eps + p)
    return EOS(
        name=f"{cold.name}_Gth{gamma_th:.2f}_eth{s_th_mev:.0f}",
        nb=nb, eps=eps, p=p, mu=mu, cs2=cs2,
        has_1pt=cold.has_1pt, p_trans=cold.p_trans, eps_h=cold.eps_h, eps_q=cold.eps_q,
        n_on=cold.n_on, n_fin=cold.n_fin, mu_trans=cold.mu_trans,
        is_smooth_1pt=True,  # note: P_th rises with n across Maxwell plateau so P is strictly increasing!
        css_cs2=cold.css_cs2, css_eps0=cold.css_eps0,
    )


def build_thermal_eos_with_shift(cold: EOS, gamma_th: float, s_th_mev: float) -> EOS:
    """Exact isentropic hot barotrope for Maxwell 1PT preserving a flat P_trans plateau if desired,
    or continuous P_th = (gamma_th-1)*eps_th. Note: for cold.has_1pt=True and sharp Maxwell,
    P_cold is flat at n in [n_on, n_fin] while P_th = k_th * n^gamma_th increases with n,
    making P_total strictly increasing with small positive cs2 = gamma_th*P_th/(eps+P) ~ 0.05-0.12
    inside the coexistence region (physically analogous to a finite-T mixed phase)!"""
    if cold.has_1pt and not cold.is_smooth_1pt:
        # Build dense grid including plateau points!
        n_ref = 3.0 * N0_FM3
        k_th = (gamma_th - 1.0) * s_th_mev / (n_ref ** (gamma_th - 1.0))
        mask_h = cold.nb < cold.n_on * (1.0 - 1e-7)
        mask_q = cold.nb > cold.n_fin * (1.0 + 1e-7)
        n_plat = np.linspace(cold.n_on, cold.n_fin, 60)
        nb = np.concatenate([cold.nb[mask_h], n_plat, cold.nb[mask_q]])
        p_c = np.concatenate([cold.p[mask_h], np.full_like(n_plat, cold.p_trans), cold.p[mask_q]])
        e_c = np.concatenate([cold.eps[mask_h], cold.eps_h + cold.mu_trans * (n_plat - cold.n_on), cold.eps[mask_q]])
        c_c = np.concatenate([cold.cs2[mask_h], np.zeros_like(n_plat), cold.cs2[mask_q]])
        p_th = k_th * nb**gamma_th
        e_th = p_th / (gamma_th - 1.0)
        p = p_c + p_th
        eps = e_c + e_th
        mu = (eps + p) / nb
        cs2 = ((e_c + p_c) * c_c + gamma_th * p_th) / (eps + p)
        return EOS(
            name=f"{cold.name}_Gth{gamma_th:.2f}_eth{s_th_mev:.0f}",
            nb=nb, eps=eps, p=p, mu=mu, cs2=cs2,
            has_1pt=True, p_trans=cold.p_trans, eps_h=cold.eps_h, eps_q=cold.eps_q,
            n_on=cold.n_on, n_fin=cold.n_fin, mu_trans=cold.mu_trans,
            is_smooth_1pt=True, css_cs2=cold.css_cs2, css_eps0=cold.css_eps0,
        )
    return build_thermal_eos(cold, gamma_th, s_th_mev)


def _love_k2(C: float, yR: float) -> float:
    """Exact Hinderer (2008) / Damour & Nagar (2009) quadrupolar tidal Love number k2."""
    num = (8.0 / 5.0) * C**5 * (1.0 - 2.0 * C)**2 * (2.0 + 2.0 * C * (yR - 1.0) - yR)
    den = (
        2.0 * C * (6.0 - 3.0 * yR + 3.0 * C * (5.0 * yR - 8.0))
        + 4.0 * C**3 * (13.0 - 11.0 * yR + C * (3.0 * yR - 2.0) + 2.0 * C**2 * (1.0 + yR))
        + 3.0 * (1.0 - 2.0 * C)**2 * (2.0 - yR + 2.0 * C * (yR - 1.0)) * np.log(1.0 - 2.0 * C)
    )
    return num / den


@dataclass
class TOVSolution:
    M_msun: float
    Mb_msun: float
    R_km: float
    C: float
    k2: float
    Lambda: float
    pc_mev: float
    ec_mev: float
    nc_fm3: float
    r_grid: np.ndarray     # km
    m_grid: np.ndarray     # km
    p_grid: np.ndarray     # MeV/fm^3
    e_grid: np.ndarray     # MeV/fm^3
    n_grid: np.ndarray     # fm^-3
    nu_grid: np.ndarray    # dimensionless
    cs2_grid: np.ndarray   # dimensionless
    r_disc: Optional[float] = None
    p_disc: Optional[float] = None
    eh_disc: Optional[float] = None
    eq_disc: Optional[float] = None


def solve_tov(
    eos: EOS,
    pc_mev: float,
    dr_max_km: float = 0.05,
    rtol: float = 1e-8,
    atol: float = 1e-10,
    store_profile: bool = True,
) -> TOVSolution:
    """Integrate TOV + baryon mass + nu + tidal y(r) equations using RK45.

    Handles sharp Maxwell 1PT EXACTLY via event stopping at P = P_trans and applying the
    exact Takatsy & Kovacs (2020) PRD 102, 028501 (arXiv:2007.01139) junction condition on y(r)
    (correcting Postnikov et al. 2010 Eq. 15 by including the +4*pi*r_d^3*P(r_d) pressure term):
        y(r_d + 0) - y(r_d - 0) = -4*pi*r_d^3 * (eps_q - eps_h) / (m(r_d) + 4*pi*r_d^3*P(r_d)).
    Check against standard surface drop (P(R) -> 0, eps_q -> eps_surf, eps_h -> 0):
      y_out - y_in = -4*pi*R^3 * eps_surf / M   (negative! Matches Hinderer 2009 / Damour & Nagar 2009.)
    """
    conv = CONV_MEV_FM3_TO_KM2
    p_min = max(1e-12, float(eos.p[0]) * 1.01)
    ec_mev, nc_fm3, cs2_c = eos.eps_nb_cs2_of_p(pc_mev)
    ec_km = ec_mev * conv
    pc_km = pc_mev * conv

    # Small starting radius with analytic Taylor expansion
    r0 = 1e-4  # km
    m0 = (4.0 * np.pi / 3.0) * ec_km * r0**3
    p0_km = pc_km - (2.0 * np.pi / 3.0) * (ec_km + pc_km) * (ec_km + 3.0 * pc_km) * r0**2
    nu0 = 0.0  # shifted at surface
    mb0 = (4.0 * np.pi / 3.0) * nc_fm3 * r0**3  # in fm^-3 * km^3
    y0 = 2.0

    def rhs_maker(branch: str):
        def rhs(r, state):
            m, p_km, nu, mb, y = state
            if p_km <= 0.0:
                return [0.0, 0.0, 0.0, 0.0, 0.0]
            p_mev = p_km / conv
            # Query exact branch near discontinuity
            if branch == "q":
                p_use = max(p_mev, eos.p_trans * (1.0 + 1e-12))
                e_mev, n_fm3, cs2 = eos.eps_nb_cs2_of_p(p_use)
            elif branch == "h":
                p_use = min(p_mev, eos.p_trans * (1.0 - 1e-12)) if eos.has_1pt and not eos.is_smooth_1pt else p_mev
                e_mev, n_fm3, cs2 = eos.eps_nb_cs2_of_p(p_use)
            else:
                e_mev, n_fm3, cs2 = eos.eps_nb_cs2_of_p(p_mev)
            e_km = e_mev * conv
            f = 1.0 - 2.0 * m / r
            if f <= 1e-8:
                f = 1e-8
            dm = 4.0 * np.pi * r**2 * e_km
            dnu = (m + 4.0 * np.pi * r**3 * p_km) / (r * r * f)
            dp = -(e_km + p_km) * dnu
            dmb = 4.0 * np.pi * r**2 * n_fm3 / np.sqrt(f)
            # Hinderer (2008) / Damour & Nagar (2009) tidal perturbation equation
            F_y = (1.0 - 4.0 * np.pi * r**2 * (e_km - p_km)) / f
            Q_y = (
                4.0 * np.pi * r**2 * (5.0 * e_km + 9.0 * p_km + (e_km + p_km) / max(cs2, 1e-8)) / f
                - 6.0 / f
                - 4.0 * (m + 4.0 * np.pi * r**3 * p_km)**2 / (r * r * f * f)
            )
            dy = -(y * y + y * F_y + Q_y) / r
            return [dm, dp, dnu, dmb, dy]
        return rhs

    def make_p_event(p_target_km):
        def ev(r, state):
            return state[1] - p_target_km
        ev.terminal = True
        ev.direction = -1
        return ev

    sharp_1pt = eos.has_1pt and not eos.is_smooth_1pt and pc_mev > eos.p_trans
    p_min_km = p_min * conv

    r_all, m_all, p_all, nu_all, mb_all, y_all = [], [], [], [], [], []
    r_disc = None

    if sharp_1pt:
        pt_km = eos.p_trans * conv
        ev_pt = make_p_event(pt_km)
        sol1 = solve_ivp(
            rhs_maker("q"), [r0, 40.0], [m0, p0_km, nu0, mb0, y0],
            method="RK45", events=ev_pt, max_step=dr_max_km, rtol=rtol, atol=atol,
        )
        r_all.append(sol1.t)
        m_all.append(sol1.y[0])
        p_all.append(sol1.y[1])
        nu_all.append(sol1.y[2])
        mb_all.append(sol1.y[3])
        y_all.append(sol1.y[4])

        if len(sol1.t_events[0]) > 0:
            r_disc = float(sol1.t_events[0][0])
            st = sol1.y_events[0][0].copy()
            # Apply exact Takatsy & Kovacs (2020) PRD 102, 028501 junction condition on y(r)!
            # (Corrects Postnikov+10 Eq. 15 by including +4*pi*r_d^3*P_t in the denominator.)
            delta_e_km = (eos.eps_q - eos.eps_h) * conv
            st[4] = st[4] - 4.0 * np.pi * r_disc**3 * delta_e_km / (st[0] + 4.0 * np.pi * r_disc**3 * pt_km)
            st[1] = pt_km * (1.0 - 1e-12)
            ev_surf = make_p_event(p_min_km)
            sol2 = solve_ivp(
                rhs_maker("h"), [r_disc, 40.0], st,
                method="RK45", events=ev_surf, max_step=dr_max_km, rtol=rtol, atol=atol,
            )
            r_all.append(sol2.t[1:])
            m_all.append(sol2.y[0, 1:])
            p_all.append(sol2.y[1, 1:])
            nu_all.append(sol2.y[2, 1:])
            mb_all.append(sol2.y[3, 1:])
            y_all.append(sol2.y[4, 1:])
            R_km = float(sol2.t_events[0][0]) if len(sol2.t_events[0]) > 0 else float(sol2.t[-1])
            end_st = sol2.y_events[0][0] if len(sol2.t_events[0]) > 0 else sol2.y[:, -1]
        else:
            R_km = float(sol1.t[-1])
            end_st = sol1.y[:, -1]
    else:
        ev_surf = make_p_event(p_min_km)
        branch = "h" if (eos.has_1pt and not eos.is_smooth_1pt) else "all"
        sol = solve_ivp(
            rhs_maker(branch), [r0, 40.0], [m0, p0_km, nu0, mb0, y0],
            method="RK45", events=ev_surf, max_step=dr_max_km, rtol=rtol, atol=atol,
        )
        r_all.append(sol.t)
        m_all.append(sol.y[0])
        p_all.append(sol.y[1])
        nu_all.append(sol.y[2])
        mb_all.append(sol.y[3])
        y_all.append(sol.y[4])
        R_km = float(sol.t_events[0][0]) if len(sol.t_events[0]) > 0 else float(sol.t[-1])
        end_st = sol.y_events[0][0] if len(sol.t_events[0]) > 0 else sol.y[:, -1]

    M_km, _, nu_end, mb_tot_fm3_km3, yR = end_st
    M_msun = float(M_km / G_M_SUN_C2_KM)
    # Baryon mass: int 4 pi r^2 n_b e^lambda dr * m_n
    # 1 km^3 = 1e54 fm^3; m_n in kg = M_N_MEV * 1e6 * EV_J / c^2
    m_n_kg = M_N_MEV * 1e6 * EV_J / (C_LIGHT_M_S**2)
    Mb_msun = float(mb_tot_fm3_km3 * 1e54 * m_n_kg / M_SUN_KG)
    C = float(M_km / R_km)
    k2 = float(_love_k2(C, float(yR)))
    Lam = float((2.0 / 3.0) * k2 / (C**5))

    if store_profile:
        r_arr = np.concatenate(r_all)
        m_arr = np.concatenate(m_all)
        p_arr = np.maximum(np.concatenate(p_all) / conv, 1e-30)
        nu_shift = 0.5 * np.log(1.0 - 2.0 * C) - float(nu_end)
        nu_arr = np.concatenate(nu_all) + nu_shift
        e_arr = np.empty_like(r_arr)
        n_arr = np.empty_like(r_arr)
        c_arr = np.empty_like(r_arr)
        for i, (ri, pi) in enumerate(zip(r_arr, p_arr)):
            if r_disc is not None:
                if ri < r_disc or (i < len(r_all[0])):
                    pi_use = max(pi, eos.p_trans * (1.0 + 1e-12))
                else:
                    pi_use = min(pi, eos.p_trans * (1.0 - 1e-12))
            else:
                pi_use = pi
            ei, ni, ci = eos.eps_nb_cs2_of_p(float(pi_use))
            e_arr[i], n_arr[i], c_arr[i] = ei, ni, ci
    else:
        r_arr = m_arr = p_arr = e_arr = n_arr = nu_arr = c_arr = np.empty(0)

    return TOVSolution(
        M_msun=M_msun, Mb_msun=Mb_msun, R_km=R_km, C=C, k2=k2, Lambda=Lam,
        pc_mev=pc_mev, ec_mev=ec_mev, nc_fm3=nc_fm3,
        r_grid=r_arr, m_grid=m_arr, p_grid=p_arr, e_grid=e_arr, n_grid=n_arr,
        nu_grid=nu_arr, cs2_grid=c_arr,
        r_disc=r_disc,
        p_disc=eos.p_trans if r_disc is not None else None,
        eh_disc=eos.eps_h if r_disc is not None else None,
        eq_disc=eos.eps_q if r_disc is not None else None,
    )


def solve_tov_sequence(
    eos: EOS,
    nc_min_n0: float = 1.5,
    nc_max_n0: float = 9.0,
    n_pts: int = 80,
    dr_max_km: float = 0.05,
    rtol: float = 1e-8,
    atol: float = 1e-10,
) -> List[TOVSolution]:
    """Compute a sequence of TOV stars across central density nc in [nc_min_n0, nc_max_n0] * n0."""
    ncs = np.geomspace(nc_min_n0 * N0_FM3, nc_max_n0 * N0_FM3, n_pts)
    sols = []
    for nc in ncs:
        if eos.has_1pt and not eos.is_smooth_1pt and eos.n_on <= nc <= eos.n_fin:
            continue  # Maxwell plateau produces no equilibrium core
        pc, _, _ = eos.p_eps_cs2_of_n(float(nc))
        if pc <= 0:
            continue
        sol = solve_tov(eos, pc, dr_max_km=dr_max_km, rtol=rtol, atol=atol, store_profile=False)
        sols.append(sol)
    return sols


def find_star_by_mass(eos: EOS, target_m: float, dr_max_km: float = 0.04, store_profile: bool = True, seq: Optional[List[TOVSolution]] = None) -> TOVSolution:
    """Find the stable (rising M(nc)) TOV star with gravitational mass target_m [M_sun]."""
    if seq is None:
        seq = solve_tov_sequence(eos, nc_min_n0=1.2, nc_max_n0=10.0, n_pts=90, dr_max_km=0.06)
    ms = np.array([s.M_msun for s in seq])
    pcs = np.array([s.pc_mev for s in seq])
    imax = int(np.argmax(ms))
    if target_m > ms[imax]:
        raise ValueError(f"{eos.name}: target M={target_m:.4f} > M_max={ms[imax]:.4f}")
    # Take stable branch up to imax
    ms_s = ms[:imax + 1]
    pcs_s = pcs[:imax + 1]
    # Find bracket
    idx = np.searchsorted(ms_s, target_m)
    if idx == 0:
        raise ValueError(f"{eos.name}: target M={target_m} below min {ms_s[0]}")
    pc_lo, pc_hi = pcs_s[idx - 1], pcs_s[idx]
    pc_star = brentq(lambda pc: solve_tov(eos, pc, dr_max_km=dr_max_km, store_profile=False).M_msun - target_m,
                     pc_lo, pc_hi, xtol=1e-6, rtol=1e-7)
    return solve_tov(eos, pc_star, dr_max_km=dr_max_km, store_profile=store_profile)


def solve_radial_f0_hz(
    eos: EOS,
    sol: TOVSolution,
    conversion: str = "rapid",
    dr_max_km: float = 0.025,
    n_scan: int = 80,
) -> float:
    """Compute the fundamental relativistic radial oscillation frequency f0 [Hz] (exact Chandrasekhar /
    Gondek-Haensel-Zdunik 1997 / Chanmugam 1977 first-order ODE system in (xi = dr/r, dP = Delta P)).

    For a sharp Maxwell 1PT (sol.r_disc is not None):
      - conversion='rapid': exact Pereira et al. (2018) equilibrium transition junction:
            [Delta P] = 0,  [xi_r] = Delta P * (1/P'_+ - 1/P'_-).
        Passes through f0 = 0 identically at the maximum-mass turning point dM/d(eps_c) = 0!
      - conversion='slow': frozen composition junction:
            [Delta P] = 0,  [xi_r] = 0.

    Returns f0 [Hz] if stable (omega^2 > 0), or -sqrt(|omega^2|)/(2pi) [Hz] if unstable (omega^2 < 0).
    """
    conv = CONV_MEV_FM3_TO_KM2
    # Integrate background TOV on a tight uniform/adaptive profile first (to query accurately)
    r = sol.r_grid
    m = sol.m_grid
    p = sol.p_grid * conv
    e = sol.e_grid * conv
    nu = sol.nu_grid
    cs2 = sol.cs2_grid
    R = sol.R_km

    # Build smooth interpolants on inner (quark, if sharp 1PT) and outer (hadronic) segments
    has_disc = sol.r_disc is not None
    # Precompute dense uniform background segments (no re-integrating TOV for each omega^2!)
    r_arr = sol.r_grid
    m_arr = sol.m_grid
    p_arr = sol.p_grid * conv
    e_arr = sol.e_grid * conv
    nu_arr = sol.nu_grid
    cs2_arr = np.maximum(sol.cs2_grid, 1e-8)

    # Trim surface zero-pressure points and ensure strictly increasing r
    def make_seg(r_s, m_s, p_s, e_s, nu_s, c_s, n_sub: int = 400):
        keep = [0]
        for i in range(1, len(r_s)):
            if r_s[i] > r_s[keep[-1]] * (1.0 + 1e-12) and p_s[i] > 0:
                keep.append(i)
        keep = np.array(keep)
        r_s, m_s, p_s, e_s, nu_s, c_s = r_s[keep], m_s[keep], p_s[keep], e_s[keep], nu_s[keep], c_s[keep]
        rg = np.linspace(r_s[0], r_s[-1], n_sub + 1)
        # Midpoints for RK4:
        rm = 0.5 * (rg[:-1] + rg[1:])
        r_eval = np.empty(2 * n_sub + 1)
        r_eval[0::2] = rg
        r_eval[1::2] = rm
        mm = np.interp(r_eval, r_s, m_s)
        pp = np.interp(r_eval, r_s, p_s)
        ee = np.interp(r_eval, r_s, e_s)
        nn = np.interp(r_eval, r_s, nu_s)
        # Interpolate cs2 (and gamma) safely in r (no spline overshoot across steep jumps)
        cc = np.interp(r_eval, r_s, c_s)
        e2lam = 1.0 / np.maximum(1.0 - 2.0 * mm / r_eval, 1e-10)
        e2nu = np.exp(2.0 * nn)
        dnu = (mm + 4.0 * np.pi * r_eval**3 * pp) / (r_eval * r_eval) * e2lam
        dp = -(ee + pp) * dnu
        Gam = (ee + pp) / pp * cc
        # Linear ODE matrix coefficients:
        # d(xi)/dr = A11 * xi + A12 * dP
        # d(dP)/dr = (A21_0 + omega2 * A21_w) * xi + A22 * dP
        A11 = -3.0 / r_eval + dnu
        A12 = -1.0 / (r_eval * Gam * pp)
        A21_0 = r_eval * (-4.0 * dp / r_eval + dp * dp / (ee + pp) - 8.0 * np.pi * e2lam * pp * (ee + pp))
        A21_w = r_eval * (ee + pp) * (e2lam / e2nu)
        A22 = -(4.0 * np.pi * e2lam * (ee + pp) * r_eval + dnu)
        dr = rg[1] - rg[0]
        return {
            "n": n_sub, "dr": dr, "r0": rg[0], "r1": rg[-1],
            "p0": pp[0], "e0": ee[0], "Gam0": Gam[0], "m1": mm[-1], "p1": pp[-1],
            "dnu1": dnu[-1], "A11": A11, "A12": A12, "A21_0": A21_0, "A21_w": A21_w, "A22": A22,
        }

    # Build segments (note: use fine n_sub scaled by dr_max_km)
    n_tot = max(400, int(np.ceil(R / max(dr_max_km, 0.005))))
    if has_disc:
        rd = sol.r_disc
        # Locate discontinuity index strictly where r == rd (first occurrence)
        idxs = np.where(r_arr <= rd * (1.0 + 1e-12))[0]
        split = int(idxs[-1]) + 1
        nq = max(120, int(n_tot * (rd / R)))
        nh = max(300, n_tot - nq)
        seg_q = make_seg(r_arr[:split], m_arr[:split], p_arr[:split], e_arr[:split], nu_arr[:split], cs2_arr[:split], n_sub=nq)
        # Prepend exact outer point at r_d with eps_h, P_t, cs2_h!
        eh_d = sol.eh_disc * conv
        pt_d = sol.p_disc * conv
        _, _, csh_d = eos.eps_nb_cs2_of_p(sol.p_disc * (1.0 - 1e-12))
        r_h = np.insert(r_arr[split:], 0, rd)
        m_h = np.insert(m_arr[split:], 0, seg_q["m1"])
        p_h = np.insert(p_arr[split:], 0, pt_d)
        e_h = np.insert(e_arr[split:], 0, eh_d)
        nu_h = np.insert(nu_arr[split:], 0, nu_arr[split - 1])
        c_h = np.insert(cs2_arr[split:], 0, max(csh_d, 1e-8))
        seg_h = make_seg(r_h, m_h, p_h, e_h, nu_h, c_h, n_sub=nh)
        segs = [seg_q, seg_h]
        # Exact jump coefficient for rapid conversion: xi_r,+ = xi_r,- + dP * (1/dp_+ - 1/dp_-)
        eq_d = sol.eq_disc * conv
        dnu_d = seg_q["dnu1"]
        dp_minus = -(eq_d + pt_d) * dnu_d
        dp_plus = -(eh_d + pt_d) * dnu_d
        jump_coeff = (1.0 / dp_plus - 1.0 / dp_minus) / rd if conversion == "rapid" else 0.0
    else:
        segs = [make_seg(r_arr, m_arr, p_arr, e_arr, nu_arr, cs2_arr, n_sub=n_tot)]
        jump_coeff = 0.0

    pc = segs[0]["p0"]

    def integrate_seg_rk4(seg, xi, dP, omega2: float):
        dr = seg["dr"]
        n = seg["n"]
        A11, A12, A21_0, A21_w, A22 = seg["A11"], seg["A12"], seg["A21_0"], seg["A21_w"], seg["A22"]
        for i in range(n):
            j0 = 2 * i; jm = j0 + 1; j1 = j0 + 2
            a21 = A21_0[j0] + omega2 * A21_w[j0]
            k1x = A11[j0] * xi + A12[j0] * dP
            k1p = a21 * xi + A22[j0] * dP

            x2 = xi + 0.5 * dr * k1x; p2 = dP + 0.5 * dr * k1p
            a21m = A21_0[jm] + omega2 * A21_w[jm]
            k2x = A11[jm] * x2 + A12[jm] * p2
            k2p = a21m * x2 + A22[jm] * p2

            x3 = xi + 0.5 * dr * k2x; p3 = dP + 0.5 * dr * k2p
            k3x = A11[jm] * x3 + A12[jm] * p3
            k3p = a21m * x3 + A22[jm] * p3

            x4 = xi + dr * k3x; p4 = dP + dr * k3p
            a21_1 = A21_0[j1] + omega2 * A21_w[j1]
            k4x = A11[j1] * x4 + A12[j1] * p4
            k4p = a21_1 * x4 + A22[j1] * p4

            xi += (dr / 6.0) * (k1x + 2.0 * k2x + 2.0 * k3x + k4x)
            dP += (dr / 6.0) * (k1p + 2.0 * k2p + 2.0 * k3p + k4p)
        return xi, dP

    def integrate_bg_and_mode(omega2: float) -> float:
        xi = 1.0
        dP = -3.0 * segs[0]["Gam0"] * segs[0]["p0"]
        if has_disc:
            xi, dP = integrate_seg_rk4(segs[0], xi, dP, omega2)
            xi = xi + dP * jump_coeff
            xi, dP = integrate_seg_rk4(segs[1], xi, dP, omega2)
        else:
            xi, dP = integrate_seg_rk4(segs[0], xi, dP, omega2)
        return float(dP) / (pc * max(abs(float(xi)), 1e-30) + 1e-30)

    # Scan omega^2 in km^-2 (note: f = 0..5 kHz -> omega = 2pi*f*HZ_TO_KM_INV in [0, 0.105] km^-1 -> omega^2 in [0, 0.011] km^-2)
    # Include negative omega^2 to catch radial instability smoothly!
    # Typical stable NS fundamental mode is f0 in [0.5, 4.5] kHz; scan omega^2 from -0.002 to +0.012
    w2_max = (2.0 * np.pi * 5500.0 * HZ_TO_KM_INV) ** 2
    w2_min = -(2.0 * np.pi * 2500.0 * HZ_TO_KM_INV) ** 2
    grid = np.concatenate([
        -np.geomspace(abs(w2_min), 1e-7, 15),
        [0.0],
        np.geomspace(1e-7, w2_max, n_scan),
    ])
    vals = [integrate_bg_and_mode(float(w2)) for w2 in grid]
    # Find the FIRST (lowest omega^2) sign change (fundamental mode n=0!)
    w2_root = None
    for i in range(len(grid) - 1):
        if vals[i] == 0.0:
            w2_root = grid[i]
            break
        if np.isfinite(vals[i]) and np.isfinite(vals[i + 1]) and vals[i] * vals[i + 1] < 0:
            w2_root = brentq(integrate_bg_and_mode, grid[i], grid[i + 1], xtol=1e-12, rtol=1e-10)
            break
    if w2_root is None:
        return float("nan")
    if w2_root >= 0:
        return float(np.sqrt(w2_root) * KM_INV_TO_HZ / (2.0 * np.pi))
    else:
        return float(-np.sqrt(-w2_root) * KM_INV_TO_HZ / (2.0 * np.pi))


def build_polytrope_eos(K_geom: float = 100.0, gamma: float = 2.0, n_pts: int = 300) -> EOS:
    """Standard test polytrope P = K * rho^gamma (geometric units G=c=M_sun=1 -> K=100, Gamma=2
    is the classic Kokkotas & Ruoff 2001 benchmark: M=1.400 M_sun, R=14.15 km, f0=1.442 kHz!)."""
    # Convert K=100 in G=c=M_sun=1 to km units: [P] = [rho]^gamma
    # rho in km^-2 = rho_Msun * G_M_SUN_C2_KM^-2
    # P = K_km * rho_km^gamma with K_km = K_geom * G_M_SUN_C2_KM^(2*(gamma-1))
    k_km = K_geom * (G_M_SUN_C2_KM ** (2.0 * (gamma - 1.0)))
    rho_km = np.geomspace(1e-14, 2e-2, n_pts)
    p_km = k_km * rho_km**gamma
    e_km = rho_km + p_km / (gamma - 1.0)
    cs2 = gamma * p_km / (e_km + p_km)
    # Arbitrary baryon density scale (doesn't affect R, M, Lambda, f0!)
    nb = rho_km / CONV_MEV_FM3_TO_KM2 / M_N_MEV
    p_mev = p_km / CONV_MEV_FM3_TO_KM2
    e_mev = e_km / CONV_MEV_FM3_TO_KM2
    mu_mev = (e_mev + p_mev) / nb
    return EOS(name=f"Poly_K{K_geom}_G{gamma}", nb=nb, eps=e_mev, p=p_mev, mu=mu_mev, cs2=cs2)


if __name__ == "__main__":
    print("=== BENCHMARK 1: Kokkotas & Ruoff (2001) Polytrope K=100, Gamma=2 ===")
    poly = build_polytrope_eos(100.0, 2.0)
    # Test central density rho_c = 1.28e-3 (in G=c=M_sun=1) -> classic M=1.400 M_sun, R=14.15 km, f0=1.442 kHz
    rho_c_km = 1.28e-3 / (G_M_SUN_C2_KM**2)
    pc_mev = (100.0 * (G_M_SUN_C2_KM**2) * rho_c_km**2) / CONV_MEV_FM3_TO_KM2
    sol_p = solve_tov(poly, pc_mev, dr_max_km=0.025)
    f0_p = solve_radial_f0_hz(poly, sol_p, dr_max_km=0.025)
    print(f"  M={sol_p.M_msun:.5f} M_sun (ref 1.400), R={sol_p.R_km:.4f} km (ref 14.15), "
          f"k2={sol_p.k2:.5f}, Lambda={sol_p.Lambda:.2f}, f0={f0_p:.2f} Hz (ref ~1442 Hz)")

    # Verify zero-mode theorem f0 = 0 at exact M_max!
    seq_p = solve_tov_sequence(poly, nc_min_n0=1.0, nc_max_n0=10.0, n_pts=60, dr_max_km=0.04)
    ms_p = np.array([s.M_msun for s in seq_p])
    # Refine M_max
    from scipy.optimize import minimize_scalar
    imax = int(np.argmax(ms_p))
    res = minimize_scalar(lambda pc: -solve_tov(poly, pc, dr_max_km=0.025, store_profile=False).M_msun,
                          bounds=(seq_p[imax-1].pc_mev, seq_p[imax+1].pc_mev), method="bounded")
    sol_pmax = solve_tov(poly, res.x, dr_max_km=0.025)
    f0_pmax = solve_radial_f0_hz(poly, sol_pmax, dr_max_km=0.025)
    print(f"  M_max={sol_pmax.M_msun:.6f} M_sun (ref 1.637), R={sol_pmax.R_km:.4f} km, f0(M_max)={f0_pmax:.2f} Hz (should be ~0!)")

    print("\n=== BENCHMARK 2: CompOSE EOSs vs eos.mr & Huang+22 Table I ===")
    base = "submission/PC-005333/data/eos"
    for name in ["Togashi", "QHC19A", "QHC19B", "QHC19C", "QHC19D", "QHC21AT", "QHC21BT", "QHC21CT", "QHC21DT", "SFHo", "DD2", "RDF17"]:
        eos = load_compose_eos(os.path.join(base, name), name=name, check_thermo=True)
        mr_path = os.path.join(base, name, "eos.mr")
        mr = np.loadtxt(mr_path, comments="#")
        m_max_tab = float(np.max(mr[:, 1]))
        seq = solve_tov_sequence(eos, nc_min_n0=1.2, nc_max_n0=10.5, n_pts=80, dr_max_km=0.06)
        m_max_ours = max(s.M_msun for s in seq)
        try:
            s135 = find_star_by_mass(eos, 1.35, dr_max_km=0.04, store_profile=True, seq=seq)
            f0_135 = solve_radial_f0_hz(eos, s135, dr_max_km=0.04)
            print(f"  {name:10s} | M_max={m_max_ours:.4f} (tab {m_max_tab:.4f}) | "
                  f"M=1.35: R={s135.R_km:.3f} km, Lam={s135.Lambda:.2f}, nc={s135.nc_fm3/N0_FM3:.2f}n0, f0={f0_135:.1f} Hz")
        except Exception as exc:
            print(f"  {name:10s} | M_max={m_max_ours:.4f} (tab {m_max_tab:.4f}) | ERR: {exc}")

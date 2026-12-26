"""Lattice-QCD-matched 3D Ising EoS wrapper for Hydro+ / Model H evolution (PC-008508).

Combines:
1. Regular part P_lat(T, mu_B):
   - Zero-density continuum (2+1)-flavor lattice QCD trace anomaly from
     Borsanyi et al., Phys. Lett. B 730, 99 (2014) [arXiv:1309.5258], Eq. (2) & Table 1.
   - Finite-mu_B T'-expansion from Kahangirwe et al., Phys. Rev. D 109, 094046 (2024)
     [arXiv:2402.08636v3], Eqs. (4), (7), (8) and Tables 1-2:
       n_B^lat(T, mu_B) = T^2 * mu_B * chi2_lat(T'(T, mu_B)),
       P_lat(T, mu_B) = P_lat(T, 0) + int_0^{mu_B} n_B^lat(T, mu') dmu'.
2. Singular part P_sing(T, mu_B):
   - Reuses exact-derivative 3D Ising Schofield scaling EoS from `ising_eos.py`
     (Karthein et al., Phys. Rev. D 113, 074010 (2026) [arXiv:2508.19237v2]).
   - Correlation length xi_QCD(T, mu_B) uses both 2508.19237 Eqs. (7)-(10) (O(eps^2) g_xi)
     and chi_Ising^(1/(2-eta)) cross-check.
3. Also provides the toy c_V(T) EoS of Pradeep et al. 2204.00639 App. A for exact
   benchmarking against Fig. 7!

Units: MeV internally (hbar = c = k_B = 1), HBARC = 197.3269804 MeV*fm.
"""

from __future__ import annotations

import math
import os
import sys
from dataclasses import dataclass
from typing import Dict, Optional, Tuple

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

# Ensure shared ising_eos.py is importable (both in workspace and standalone submission)
_HERE = os.path.dirname(os.path.abspath(__file__))
for _cand in [_HERE, os.path.join(_HERE, "..", "shared")]:
    if os.path.exists(os.path.join(_cand, "ising_eos.py")) and _cand not in sys.path:
        sys.path.insert(0, _cand)

import ising_eos as ie  # noqa: E402

HBARC = ie.HBARC  # 197.3269804 MeV * fm

# ---------------------------------------------------------------------------
# Borsanyi et al. (2014) 1309.5258 Table 1 — continuum (2+1)-flavor QCD at mu_B=0
# ---------------------------------------------------------------------------
_WB_H0 = 0.1396
_WB_H1 = -0.1800
_WB_H2 = 0.0350
_WB_F0 = 1.05
_WB_F1 = 6.39
_WB_F2 = -4.72
_WB_G1 = -0.92
_WB_G2 = 0.57

# Kahangirwe et al. (2024) 2402.08636v3 Table 1 — chi_2^B(T) at mu_B=0
_K_D1 = 0.73
_K_D2 = 11.19
_K_D3 = 0.32
_K_D4 = 0.20
_K_D5 = 0.69
_MP_OVER_200 = 938.272 / 200.0

# 2508.19237 Eq. (9) integral I = int_0^1 ln(x(1-x))/(1-x(1-x)) dx
_I_EPS2 = -2.3439072386894589  # exact value: -2*pi*Cl_2(pi/3)/sqrt(3)? Verified numerically below.


def _verify_I_eps2() -> float:
    from scipy.integrate import quad
    val, _ = quad(lambda x: math.log(x * (1.0 - x)) / (1.0 - x * (1.0 - x)), 0.0, 1.0,
                  epsabs=1e-13, epsrel=1e-13)
    return val


def wb_trace_anomaly_over_T4(T: float) -> float:
    """I(T)/T^4 = (eps - 3P)/T^4 from Borsanyi et al. 2014 Eq. (2), T in MeV."""
    if T <= 5.0:
        return 0.0
    t = T / 200.0
    arg = -_WB_H1 / t - _WB_H2 / (t * t)
    if arg < -700.0:
        return 0.0
    return math.exp(arg) * (
        _WB_H0 + _WB_F0 * (math.tanh(_WB_F1 * t + _WB_F2) + 1.0) / (1.0 + _WB_G1 * t + _WB_G2 * t * t)
    )


def chi2_lat_scalar(T: float) -> float:
    """Dimensionless baryon susceptibility chi_2^B(T, 0) from 2402.08636v3 Eq. (7) Table 1."""
    if T <= 8.0:
        return 0.0
    x = T / 200.0
    r = x / _K_D1
    # Guard large exponent
    if r > 1.0:
        log_r = math.log(r)
        if _K_D2 * log_r > 700.0:
            term1 = 0.0
            f2 = 1.0
        else:
            rp = math.exp(_K_D2 * log_r)
            term1 = ((2.0 * _MP_OVER_200 / (math.pi * x)) ** 1.5) * math.exp(-_MP_OVER_200 / x) / (1.0 + rp)
            f2 = 1.0 / (1.0 + 1.0 / rp)
    else:
        rp = r ** _K_D2
        term1 = ((2.0 * _MP_OVER_200 / (math.pi * x)) ** 1.5) * math.exp(-min(_MP_OVER_200 / x, 700.0)) / (1.0 + rp)
        f2 = rp / (1.0 + rp)
    arg2 = -(_K_D4 / x) ** 2 - (_K_D5 / x) ** 4
    term2 = _K_D3 * (math.exp(arg2) if arg2 > -700.0 else 0.0) * f2
    return term1 + term2


class LatticeRegularEoS:
    """Smooth continuum (2+1)f lattice QCD regular EoS using T'-expansion."""

    def __init__(self, T_min: float = 10.0, T_max: float = 900.0, n_grid: int = 891):
        # Precompute P_0(T)/T^4 = int_0^T (I(u)/u^4) du/u on fine grid via Gauss-Legendre per segment
        from numpy.polynomial.legendre import leggauss
        gl_x, gl_w = leggauss(16)
        Ts = np.linspace(T_min, T_max, n_grid)
        vals = np.zeros(n_grid, dtype=np.float64)
        # Integrate from 1.0 MeV to T_min first
        u_prev = 5.0
        acc = 0.0
        for i, T in enumerate(Ts):
            mid = 0.5 * (u_prev + T)
            half = 0.5 * (T - u_prev)
            if half > 0:
                us = mid + half * gl_x
                integrand = np.array([wb_trace_anomaly_over_T4(float(u)) / u for u in us])
                acc += float(np.sum(gl_w * integrand) * half)
            vals[i] = acc
            u_prev = T
        self._P0_over_T4_spline = CubicSpline(Ts, vals)
        # Also precompute F_chi(T) = int_0^T chi2_lat(u) du [MeV] for exact fast P_lat(T, mu_B)!
        # Note: P_lat(T, mu) = P0(T) + T^3 / (2*k2(T)) * (F_chi(T'(T,mu)) - F_chi(T))
        # Use T_max_chi = 1600 MeV so T'(T, mu_B) stays inside table even at high (T, mu_B)!
        Tc_grid = np.linspace(10.0, 2200.0, 2191)
        fvals = np.zeros_like(Tc_grid)
        u_prev = 5.0
        acc = 0.0
        for i, T in enumerate(Tc_grid):
            mid = 0.5 * (u_prev + T)
            half = 0.5 * (T - u_prev)
            if half > 0:
                us = mid + half * gl_x
                acc += float(np.sum(gl_w * np.array([chi2_lat_scalar(float(u)) for u in us])) * half)
            fvals[i] = acc
            u_prev = T
        self._Fchi_spline = CubicSpline(Tc_grid, fvals)

    def P_mu0(self, T: float) -> float:
        return (T ** 4) * float(self._P0_over_T4_spline(T))

    def P_reg(self, T: float, mu: float, mp: ie.MappingParams) -> float:
        """Exact regular pressure P_lat(T, mu_B) [MeV^4]."""
        p0 = self.P_mu0(T)
        if abs(mu) < 1e-12:
            return p0
        k2 = ie.kappa2_BB_scalar(T, mp)
        if abs(k2) < 1e-12:
            return p0 + 0.5 * T * T * mu * mu * chi2_lat_scalar(T)
        Tp = T * (1.0 + k2 * (mu / T) ** 2)
        if Tp > 2190.0:
            raise ValueError(f"T'={Tp:.1f} MeV exceeded table range (T={T:.1f}, mu={mu:.1f})")
        dF = float(self._Fchi_spline(Tp)) - float(self._Fchi_spline(T))
        return p0 + (T ** 3) / (2.0 * k2) * dF


# ---------------------------------------------------------------------------
# Correlation length in 3D Ising mapped to QCD (2508.19237 Eqs. 7-10)
# ---------------------------------------------------------------------------
def g_xi_theta_eps2(th: float, eps: float = 1.0) -> float:
    """2508.19237 Eq. (9) correlation-length angular scaling function g_xi(theta)."""
    th2 = th * th
    c1 = -5.0 / 18.0
    c2_2 = (24.0 * _I_EPS2 - 25.0) / 972.0
    c2_4 = (4.0 * _I_EPS2 + 41.0) / 324.0
    return 1.0 + c1 * eps * th2 + (eps * eps) * (c2_2 * th2 + c2_4 * th2 * th2)


def xi_ising_sq_eps2(R: float, th: float, ip: ie.IsingParams = ie.DEFAULT_ISING) -> float:
    """2508.19237 Eq. (7)-(9): xi_Ising^2 = R^{-2 nu} g_xi(theta)."""
    if R <= 0.0:
        return 1e12
    g = g_xi_theta_eps2(th, eps=1.0)
    return (R ** (-2.0 * ip.nu)) * max(g, 1e-6)


# ---------------------------------------------------------------------------
# Full QCD + 3D Ising EOS wrapper
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class EoSConfig:
    name: str
    mp: ie.MappingParams
    ip: ie.IsingParams = ie.DEFAULT_ISING
    f_xi: float = 1.0          # Scale factor xi_QCD^crit = f_xi * xi_Ising [fm]
    xi_0_fm: float = 0.5       # Non-critical baseline correlation length [fm]
    # Note: for regular part, always use lattice T'-expansion with kappa2(T) matched to mp
    # (for linear-map fRG CEP (107,635), we still use lattice T'-expansion regular EoS
    #  with kappa2_reg from 2402.08636v3 so P_lat is always smooth & causal!)
    kappa_reg_mp: Optional[ie.MappingParams] = None
    subtract_mu0_ising: bool = False  # optionally subtract P_sing(T, 0) from P_lat (tiny at mu_c>=600)
    # Regularize xi_crit? xi_QCD = sqrt(xi_0^2 + (f_xi * xi_Ising)^2) or min(..., xi_cap)
    xi_cap_fm: float = 100.0
    # Use exact susceptibility-ratio definition of xi_Ising or Eq. (7)-(9)
    use_eps2_gxi: bool = True
    # Optional background-shift calibration: normalize P_sing amplitude by factor amp_sing (1.0 = exact 2508.19237)
    amp_sing: float = 1.0
    # Optional constant kappa2 override for crossover curve (used for fRG (107,635) sensitivity check)
    use_fRG_crossover: bool = False


class QCDIsingEoS:
    """Thermodynamically exact QCD (lattice T'-expansion) + 3D Ising EoS."""

    def __init__(self, cfg: EoSConfig, lat_eos: Optional[LatticeRegularEoS] = None):
        self.cfg = cfg
        self.lat = lat_eos if lat_eos is not None else LatticeRegularEoS()
        self.reg_mp = cfg.kappa_reg_mp if cfg.kappa_reg_mp is not None else ie.MappingParams(
            mu_c=600.0, T0=158.0, w=cfg.mp.w, rho=cfg.mp.rho, alpha2_deg=cfg.mp.alpha2_deg, use_quadratic=True
        )
        self.Tc, self.alpha1_rad, self.dTp_dT_cp = ie.get_cp_geometry(cfg.mp)

    def P_sing(self, T: float, mu: float) -> float:
        r_j, h_j, Tc = ie.rh_jets_in_beta_muhat(mu, T, self.cfg.mp, linear_map_derivatives=False)
        R0, th0 = ie.solve_R_theta(r_j.c[0], h_j.c[0], self.cfg.ip)
        if R0 == 0.0:
            return 0.0
        c0, c1, c2, c3 = self.cfg.ip.g_coeffs
        om = 1.0 - th0 * th0
        ht = th0 * (1.0 + self.cfg.ip.a * th0 * th0 + self.cfg.ip.b * th0 ** 4)
        g = c0 + c1 * om + c2 * om * om + c3 * om ** 3
        bd = self.cfg.ip.beta * self.cfg.ip.delta
        h = self.cfg.ip.h0 * (R0 ** bd) * ht
        M = self.cfg.ip.M0 * (R0 ** self.cfg.ip.beta) * th0
        G = self.cfg.ip.h0 * self.cfg.ip.M0 * (R0 ** (self.cfg.ip.beta * (1.0 + self.cfg.ip.delta))) * g - M * h
        return -self.cfg.amp_sing * (Tc ** 4) * G

    def P_total(self, T: float, mu: float) -> float:
        p_reg = self.lat.P_reg(T, mu, self.reg_mp)
        if self.cfg.subtract_mu0_ising:
            p_reg -= self.P_sing(T, 0.0)
        return p_reg + self.P_sing(T, mu)

    def _reg_thermo_fd(self, T: float, mu: float) -> Tuple[float, float, float, float, float, float]:
        """Return (P, P_T, P_mu, P_TT, P_Tmu, P_mumu) for smooth regular part via 4th-order stencil."""
        hT = max(0.05, 1e-3 * T)
        hM = max(0.05, 1e-3 * max(abs(mu), 50.0))

        def pr(t: float, m: float) -> float:
            val = self.lat.P_reg(t, m, self.reg_mp)
            if self.cfg.subtract_mu0_ising:
                val -= self.P_sing(t, 0.0)
            return val

        p0 = pr(T, mu)
        pTp = pr(T + hT, mu); pTm = pr(T - hT, mu)
        pT2p = pr(T + 2 * hT, mu); pT2m = pr(T - 2 * hT, mu)
        pMp = pr(T, mu + hM); pMm = pr(T, mu - hM)
        pM2p = pr(T, mu + 2 * hM); pM2m = pr(T, mu - 2 * hM)

        P_T = (-pT2p + 8 * pTp - 8 * pTm + pT2m) / (12.0 * hT)
        P_TT = (-pT2p + 16 * pTp - 30 * p0 + 16 * pTm - pT2m) / (12.0 * hT * hT)
        P_mu = (-pM2p + 8 * pMp - 8 * pMm + pM2m) / (12.0 * hM)
        P_mumu = (-pM2p + 16 * pMp - 30 * p0 + 16 * pMm - pM2m) / (12.0 * hM * hM)
        # Mixed 4th-order:
        p_pp = pr(T + hT, mu + hM); p_pm = pr(T + hT, mu - hM)
        p_mp = pr(T - hT, mu + hM); p_mm = pr(T - hT, mu - hM)
        P_Tmu = (p_pp - p_pm - p_mp + p_mm) / (4.0 * hT * hM)
        return p0, P_T, P_mu, P_TT, P_Tmu, P_mumu

    def _sing_thermo_exact(self, T: float, mu: float) -> Tuple[float, float, float, float, float, float, float, float, float, float]:
        """Exact Jet2 singular (P, P_T, P_mu, P_TT, P_Tmu, P_mumu, r, h, R, theta)."""
        bPsing, r0, h0_val, R0, th0 = ie.beta_Psing_jet(
            mu, T, self.cfg.mp, self.cfg.ip, use_beta_c=False, linear_map_derivatives=False
        )
        # Convert Jet2 in (beta, muhat) -> (P, P_T, P_mu, P_TT, P_Tmu, P_mumu) exactly!
        # Let H2_s = [[bP_bb, -bP_bmh], [-bP_bmh, bP_mhmh]]
        a = self.cfg.amp_sing
        P_s = a * T * bPsing.c[0]
        eps_s = -a * bPsing.deriv(1, 0)
        n_s = a * bPsing.deriv(0, 1)
        s_s = (eps_s + P_s - mu * n_s) / T
        # H2 = [[bP_bb, -bP_bmh], [-bP_bmh, bP_mhmh]]
        Hee = a * bPsing.deriv(2, 0)
        Hen = -a * bPsing.deriv(1, 1)
        Hnn = a * bPsing.deriv(0, 2)
        # Exact relations (verified above):
        #   P_mu = n, P_mumu = dn/dmu|_T = Hnn / T
        #   P_Tmu = dn/dT|_mu = (Hen - mu * Hnn) / T^2
        #   dE/dT|_mu = (Hee - mu * Hen) / T^2; since eps = T s - P + mu n,
        #   dE/dT|_mu = T P_TT + mu P_Tmu  => P_TT = (dE/dT|_mu - mu P_Tmu) / T
        #             = (Hee - 2 mu Hen + mu^2 Hnn) / T^3 !
        P_mumu = Hnn / T
        P_Tmu = (Hen - mu * Hnn) / (T * T)
        P_TT = (Hee - 2.0 * mu * Hen + mu * mu * Hnn) / (T ** 3)
        return P_s, s_s, n_s, P_TT, P_Tmu, P_mumu, r0, h0_val, R0, th0

    def xi_fm(self, R0: float, th0: float) -> Tuple[float, float]:
        """Return (xi_total [fm], xi_crit [fm])."""
        if self.cfg.use_eps2_gxi:
            xi_sq_I = xi_ising_sq_eps2(R0, th0, self.cfg.ip)
        else:
            xi_sq_I = ie.ising_xi_sq_normalized(R0, th0, self.cfg.ip)
        xi_crit = min(self.cfg.f_xi * math.sqrt(max(xi_sq_I, 0.0)), self.cfg.xi_cap_fm)
        xi_tot = math.sqrt(xi_crit * xi_crit + self.cfg.xi_0_fm ** 2)
        return xi_tot, xi_crit

    def state(self, T: float, mu: float) -> Dict:
        """Compute complete exact thermodynamic state & ABSY (1912.13456) coefficients.

        All thermodynamic quantities in MeV powers (P, eps, w in MeV^4; s, n, c_p, c_V in MeV^3;
        chi_nn in MeV^2); xi in fm.
        """
        Pr, sr, nr, PTr, PTmr, Pmmr = self._reg_thermo_fd(T, mu)
        Ps, ss, ns, PTs, PTms, Pmms, r0, h0_val, R0, th0 = self._sing_thermo_exact(T, mu)

        P = Pr + Ps
        s = sr + ss
        n = nr + ns
        P_TT = PTr + PTs
        P_Tmu = PTmr + PTms
        P_mumu = Pmmr + Pmms

        w = T * s + mu * n
        eps = w - P
        m = s / n if abs(n) > 1e-30 else float("inf")

        # Regular-only c_p for clean separation c_p = c_p^reg + c_p^sing
        cp_reg = T * (PTr - 2.0 * m * PTmr + m * m * Pmmr)
        cp_tot = T * (P_TT - 2.0 * m * P_Tmu + m * m * P_mumu)
        cp_sing = cp_tot - cp_reg

        # Exact H2 matrix in (eps, n) basis (units MeV^5, since beta*P has MeV^3 and d/db, d/dmh multiply by MeV^1, 1)
        #   Hnn = T * P_mumu
        #   Hen = T^2 * P_Tmu + mu * T * P_mumu
        #   Hee = T^3 * P_TT + 2 mu T^2 P_Tmu + mu^2 T P_mumu
        Hnn = T * P_mumu
        Hen = T * T * P_Tmu + mu * T * P_mumu
        Hee = (T ** 3) * P_TT + 2.0 * mu * T * T * P_Tmu + mu * mu * T * P_mumu
        H2 = np.array([[Hee, Hen], [Hen, Hnn]], dtype=np.float64)
        det_H2 = Hee * Hnn - Hen * Hen

        # Jacobian (T, mu) -> (s, n): det_sn = P_TT * P_mumu - P_Tmu^2 (= det_H2 / T^4)
        det_sn = P_TT * P_mumu - P_Tmu * P_Tmu

        # c_V = T * (ds/dT)_n = T * det_sn / P_mumu
        c_V = T * det_sn / P_mumu if P_mumu != 0.0 else float("nan")
        # Speed of sound c_s^2 = (dP/deps)_{s/n} = (n/w) * (dP/dn)_m = n^2 / (w * (dn/dP)_m)
        # Direct: solve [P_TT, P_Tmu; P_Tmu, P_mumu] [dT; dmu] = [m dn; dn] => dP = (m s + n) ...
        # Exact formula: dP = (s dT + n dmu) = w/T dT + n ... actually simplest:
        #   c_s^2 = (n^2 / w) * (dmu/dn)_m ... no: at fixed m, ds = m dn, dP = (s dT + n dmu)
        #   => P_TT dT + P_Tmu dmu = m dn, P_Tmu dT + P_mumu dmu = dn
        #   => dT/dn = (P_mumu - m P_Tmu)/det_sn, dmu/dn = (P_TT - m P_TT? no: -P_Tmu + m P_TT? wait)
        # Inverse of [[P_TT, P_Tmu],[P_Tmu, P_mumu]] is [[P_mumu, -P_Tmu],[-P_Tmu, P_TT]] / det_sn
        # Acting on [m; 1]:
        dT_dn_m = (m * P_mumu - P_Tmu) / det_sn
        dmu_dn_m = (-m * P_Tmu + P_TT) / det_sn
        dP_dn_m = s * dT_dn_m + n * dmu_dn_m
        # Since deps|_m = (w/n) dn, c_s^2 = (n/w) dP_dn_m
        cs2 = (n / w) * dP_dn_m
        # Note also: dT/dn|_m = (T/n) * dot_T! (since dot_T = (d ln T / d ln n)_m)
        dot_T = (n / T) * dT_dn_m

        # Exact ABSY (1912.13456) App. A derivatives:
        alpha_m = -w / (cp_tot * T)
        alpha_p = (1.0 - dot_T / cs2) / (T * n)
        eps_m = T * n * (1.0 - dot_T / cs2)
        eps_p = 1.0 / cs2
        n_m = -dot_T * T * n * n / (cs2 * w)
        n_p = n / (cs2 * w)

        # Verify consistency: n_m^2 * (cp_tot / n^2) + n_p^2 * (T * w * cs2) == Hnn !
        Hnn_check = (n_m * n_m) * (cp_tot / (n * n)) + (n_p * n_p) * (T * w * cs2)
        # Also regular vs singular share of Hnn (for isolating delta_n_crit!)
        xi_tot, xi_crit = self.xi_fm(R0, th0)

        # Thermodynamic stability flag
        stable = (
            P > 0.0 and s > 0.0 and w > 0.0
            and cp_tot > 0.0 and c_V > 0.0 and P_mumu > 0.0
            and det_sn > 0.0 and 0.0 < cs2 <= 1.0
        )

        # Check sign of cp_sing (near CEP it is strongly positive; far away tiny negative possible from non-Ising terms)
        return {
            "T": T, "mu": mu, "P": P, "s": s, "n": n, "w": w, "eps": eps, "m": m,
            "P_reg": Pr, "P_sing": Ps, "s_reg": sr, "n_reg": nr,
            "P_TT": P_TT, "P_Tmu": P_Tmu, "P_mumu": P_mumu,
            "cp": cp_tot, "cp_reg": cp_reg, "cp_sing": cp_sing,
            "cV": c_V, "cs2": cs2, "dot_T": dot_T,
            "chi_nn": P_mumu,  # (dn/dmu)_T = Hnn / T
            "H2": H2, "det_H2": det_H2, "det_sn": det_sn, "Hnn_check": Hnn_check,
            "alpha_m": alpha_m, "alpha_p": alpha_p,
            "eps_m": eps_m, "eps_p": eps_p,
            "n_m": n_m, "n_p": n_p,
            "r": r0, "h": h0_val, "R": R0, "theta": th0,
            "xi_fm": xi_tot, "xi_crit_fm": xi_crit,
            "stable": stable,
        }

    def _sing_sn_fast(self, T: float, mu: float) -> Tuple[float, float]:
        """Exact fast analytic (s_sing, n_sing) using 2x2 Schofield Jacobian (no degree-4 Jet2!)."""
        cfg = self.cfg
        mp = cfg.mp
        ip = cfg.ip
        Tc = self.Tc
        a1 = self.alpha1_rad
        a2 = math.radians(mp.alpha2_deg)
        sin12 = math.sin(a1 - a2)
        cos1, cos2 = math.cos(a1), math.cos(a2)
        if mp.use_quadratic:
            x = T / 200.0
            A1b0 = mp.A1 * mp.b0
            num = A1b0 * x + mp.a2 * x * x + mp.a3 * x ** 3 + mp.A2 * x ** 4
            den = mp.b0 + mp.b1 * x + x * x
            k2 = num / den
            dnum = A1b0 + 2.0 * mp.a2 * x + 3.0 * mp.a3 * x * x + 4.0 * mp.A2 * x ** 3
            dden = mp.b1 + 2.0 * x
            dk2_dT = ((dnum * den - num * dden) / (den * den)) / 200.0
            Tp = T + k2 * (mu * mu) / T
            dTp_dT = 1.0 + (mu * mu) * (dk2_dT / T - k2 / (T * T))
            dTp_dmu = 2.0 * k2 * mu / T
            fac = 1.0 / (Tc * mp.w * sin12 * self.dTp_dT_cp)
            dTpr = Tp - mp.T0
            h0v = -dTpr * cos1 * fac
            r0 = -(mu * mu - mp.mu_c * mp.mu_c) / (2.0 * mp.mu_c * Tc * mp.rho * mp.w * cos1) + dTpr * cos2 * fac / mp.rho
            dh_dT = -cos1 * fac * dTp_dT
            dh_dmu = -cos1 * fac * dTp_dmu
            dr_dT = (cos2 * fac / mp.rho) * dTp_dT
            dr_dmu = -mu / (mp.mu_c * Tc * mp.rho * mp.w * cos1) + (cos2 * fac / mp.rho) * dTp_dmu
        else:
            dT = T - Tc
            dmu = mu - mp.mu_c
            s1 = math.sin(a1); s2 = math.sin(a2)
            inv_w = 1.0 / (mp.w * Tc * sin12)
            h0v = -(dT * cos1 + dmu * s1) * inv_w
            r0 = (dT * cos2 + dmu * s2) * inv_w / mp.rho
            dh_dT, dh_dmu = -cos1 * inv_w, -s1 * inv_w
            dr_dT, dr_dmu = cos2 * inv_w / mp.rho, s2 * inv_w / mp.rho

        R0, th0 = ie.solve_R_theta(r0, h0v, ip)
        if R0 == 0.0:
            return 0.0, 0.0
        # Exact partial derivatives of G_Ising(r, h):
        #   -dG/dh = M = M0 R^beta th
        #   -dG/dr = S_ising (from dG = -S_I dr - M dh => dG/dR = -S_I dr/dR - M dh/dR, dG/dth = -S_I dr/dth - M dh/dth)
        c0, c1, c2, c3 = ip.g_coeffs
        be, de, a, b, H0, M0 = ip.beta, ip.delta, ip.a, ip.b, ip.h0, ip.M0
        om = 1.0 - th0 * th0
        th2 = th0 * th0
        ht = th0 * (1.0 + a * th2 + b * th2 * th2)
        dht = 1.0 + 3.0 * a * th2 + 5.0 * b * th2 * th2
        g = c0 + c1 * om + c2 * om * om + c3 * om ** 3
        dg_dth = -2.0 * th0 * (c1 + 2.0 * c2 * om + 3.0 * c3 * om * om)
        bd = be * de
        R_bd = R0 ** bd
        R_b = R0 ** be
        M = M0 * R_b * th0
        h = H0 * R_bd * ht
        # G = H0 M0 R^{b(1+d)} g - M h => f = H0 M0 R^{b(1+d)} g
        df_dR = H0 * M0 * (be * (1.0 + de)) * (R0 ** (be * (1.0 + de) - 1.0)) * g
        df_dth = H0 * M0 * (R0 ** (be * (1.0 + de))) * dg_dth
        dh_dR = H0 * bd * (R_bd / R0) * ht
        dh_dth = H0 * R_bd * dht
        dM_dR = M0 * be * (R_b / R0) * th0
        dM_dth = M0 * R_b
        dG_dR = df_dR - dM_dR * h - M * dh_dR
        dG_dth = df_dth - dM_dth * h - M * dh_dth
        # Check: dG_dth + M * dh_dth = -S_I * dr_dth => S_I = -(dG_dth + M * dh_dth) / dr_dth (or use dG_dR if th0==0)
        dr_dR = om
        dr_dth = -2.0 * R0 * th0
        if abs(dr_dth) > 1e-6:
            S_I = -(dG_dth + M * dh_dth) / dr_dth
        else:
            S_I = -(dG_dR + M * dh_dR) / dr_dR
        # P_sing = -amp * Tc^4 * G => dP_sing = amp * Tc^4 * (S_I dr + M dh)
        pref = cfg.amp_sing * (Tc ** 4)
        s_s = pref * (S_I * dr_dT + M * dh_dT)
        n_s = pref * (S_I * dr_dmu + M * dh_dmu)
        return s_s, n_s

    def solve_mu_for_m(self, T: float, m_target: float, mu_guess: float = 500.0,
                       mu_min: float = 1.0, mu_max: float = 950.0) -> float:
        """Find mu_B such that s(T, mu_B)/n(T, mu_B) = m_target."""
        hT = 0.02
        def f(mu: float) -> float:
            # Fast 2-point central diff for s_reg, exact analytic n_reg = T^2 mu chi2_lat(T')
            sr = (self.lat.P_reg(T + hT, mu, self.reg_mp) - self.lat.P_reg(T - hT, mu, self.reg_mp)) / (2.0 * hT)
            k2 = ie.kappa2_BB_scalar(T, self.reg_mp)
            Tp = T * (1.0 + k2 * (mu / T) ** 2)
            nr = T * T * mu * chi2_lat_scalar(Tp)
            if self.cfg.subtract_mu0_ising:
                sr -= (self.P_sing(T + hT, 0.0) - self.P_sing(T - hT, 0.0)) / (2.0 * hT)
            ss, ns = self._sing_sn_fast(T, mu)
            n = nr + ns
            if n <= 0.0:
                return 1e12
            return (sr + ss) / n - m_target

        # Local bracket around mu_guess first (important near coexistence where s/n can jump!)
        # Actually on the crossover side s/n decreases monotonically with mu at fixed T
        for width in [30.0, 80.0, 200.0, 450.0]:
            lo = max(mu_min, mu_guess - width)
            hi = min(mu_max, mu_guess + width)
            flo, fhi = f(lo), f(hi)
            if flo * fhi <= 0.0:
                return brentq(f, lo, hi, xtol=1e-10, rtol=1e-11)
        # Fallback scan
        grid = np.linspace(mu_min, mu_max, 120)
        vals = [f(float(mu)) for mu in grid]
        best = None
        for i in range(len(grid) - 1):
            if vals[i] * vals[i + 1] <= 0.0:
                r = brentq(f, float(grid[i]), float(grid[i + 1]), xtol=1e-10, rtol=1e-11)
                if best is None or abs(r - mu_guess) < abs(best - mu_guess):
                    best = r
        if best is None:
            raise ValueError(f"Could not find mu for T={T}, m={m_target}")
        return best

    def crossover_T(self, mu: float) -> float:
        """Pseudo-critical crossover temperature T_cross(mu_B)."""
        if self.cfg.use_fRG_crossover:
            # Fu-Pawlowski-Rennecke 1909.02991 crossover curve passing through (T0=156, 0) and (107, 635)
            # T_c(mu) = T0 * (1 - k2 * (mu/T0)^2 - k4 * (mu/T0)^4) with k2=0.0153, k4 fitted to hit (107, 635):
            T0 = 156.0
            k2 = 0.0153
            x2 = (635.0 / T0) ** 2
            k4 = ((1.0 - 107.0 / T0) - k2 * x2) / (x2 * x2)
            xm2 = (mu / T0) ** 2
            return T0 * (1.0 - k2 * xm2 - k4 * xm2 * xm2)
        return ie.T_crossover(mu, self.cfg.mp)

    def freezeout_T(self, mu: float, delta_Tf: float = 6.0) -> float:
        return self.crossover_T(mu) - delta_Tf


def build_benchmark_eos(which: str = "A_w5_r1", f_xi: float = 0.5, xi_0_fm: float = 0.5,
                        lat_eos: Optional[LatticeRegularEoS] = None) -> QCDIsingEoS:
    """Factory for the benchmark QCD-Ising EOS configurations."""
    lat = lat_eos if lat_eos is not None else LatticeRegularEoS()
    if which.startswith("A_"):
        # Karthein et al. 2508.19237 benchmark CEP: (T_c, mu_c) = (89.93, 600) MeV, alpha1=16.61 deg, alpha2=0
        # Parse w, rho, optional a2 from name like "A_w5_r1" or "A_w10_r2_a2_90"
        parts = which.split("_")
        w = float(parts[1][1:])
        rho = float(parts[2][1:])
        a2_deg = float(parts[4]) if len(parts) >= 5 and parts[3] == "a2" else 0.0
        mp = ie.MappingParams(mu_c=600.0, T0=158.0, w=w, rho=rho, alpha2_deg=a2_deg, use_quadratic=True)
        return QCDIsingEoS(EoSConfig(name=which, mp=mp, f_xi=f_xi, xi_0_fm=xi_0_fm), lat_eos=lat)
    elif which.startswith("B_"):
        # fRG-QCD benchmark CEP: Tan et al. 2512.03614 / Fu-Pawlowski-Rennecke 1909.02991:
        # (T_c, mu_c) = (107, 635) MeV!
        parts = which.split("_")
        w = float(parts[1][1:])
        rho = float(parts[2][1:])
        a2_deg = float(parts[4]) if len(parts) >= 5 and parts[3] == "a2" else 0.0
        # Crossover slope at (107, 635) from fRG curve T_c(mu) = 156*(1 - k2*(mu/156)^2 - k4*(mu/156)^4)
        T0, k2 = 156.0, 0.0153
        x2 = (635.0 / T0) ** 2
        k4 = ((1.0 - 107.0 / T0) - k2 * x2) / (x2 * x2)
        xm = 635.0 / T0
        dTdmu = -(2.0 * k2 * xm + 4.0 * k4 * xm ** 3)
        a1_deg = math.degrees(math.atan(-dTdmu))
        mp = ie.MappingParams(
            mu_c=635.0, T0=T0, w=w, rho=rho, alpha2_deg=a2_deg,
            use_quadratic=False, T_c_override=107.0, alpha1_deg_override=a1_deg,
        )
        return QCDIsingEoS(
            EoSConfig(name=which, mp=mp, f_xi=f_xi, xi_0_fm=xi_0_fm, use_fRG_crossover=True),
            lat_eos=lat,
        )
    elif which.startswith("C_"):
        # Higher-T sensitivity CEP: (T_c, mu_c) = (116, 500) MeV (from 2402.08636v3 Fig. 12!)
        parts = which.split("_")
        w = float(parts[1][1:])
        rho = float(parts[2][1:])
        a2_deg = float(parts[4]) if len(parts) >= 5 and parts[3] == "a2" else 0.0
        mp = ie.MappingParams(mu_c=500.0, T0=158.0, w=w, rho=rho, alpha2_deg=a2_deg, use_quadratic=True)
        return QCDIsingEoS(EoSConfig(name=which, mp=mp, f_xi=f_xi, xi_0_fm=xi_0_fm), lat_eos=lat)
    else:
        raise ValueError(f"Unknown EOS benchmark: {which}")


# ---------------------------------------------------------------------------
# Toy c_V(T) EOS from Pradeep et al. 2204.00639 App. A (for exact Fig. 7 check!)
# ---------------------------------------------------------------------------
class Toy2204EoS:
    """Exact reproduction of 2204.00639 App. A Eq. (65)-(71) EOS and Eq. (11) xi(T)."""

    def __init__(self, Tc: float = 160.0, xi_0: float = 0.5, xi_max: float = 3.0):
        self.Tc = Tc
        self.dT = Tc / 5.0
        self.TL = Tc - self.dT
        self.TH = Tc + self.dT
        self.xi_0 = xi_0  # fm
        self.xi_max = xi_max  # fm
        self.a_QGP = (4.0 * math.pi ** 2 * 8.0 + 21.0 * math.pi ** 2 * 3.0) / 15.0
        self.a_L = 0.1 * self.a_QGP
        self.a_H = 0.8 * self.a_QGP
        self.dT_co = 0.6 * Tc
        # Match c_V/T^3 and 1st, 2nd derivatives at TL, TH with sum_{n=0}^5 c_n ((T-Tc)/dT)^n
        # Wait: Eq. (67) adds polynomial to c_V^crit(T), matching c_V/T^3 at TL, TH
        # Let f(x) = (c_V^{no CP}(T) - c_V^{crit}(T)) / T^3 where x = (T-Tc)/dT in [-1, 1]
        #Wait: Eq (67) says poly is in c_V(T), continuity is for c_V(T)/T^3; equivalently match poly/T^3!
        def c_no_cp_over_T3(T: float) -> float:
            return 0.5 * (self.a_H + self.a_L) + 0.5 * (self.a_H - self.a_L) * math.tanh((T - Tc) / self.dT_co)

        def c_crit_over_T3(T: float) -> float:
            xi = self.xi_fm(T)
            # 1/xi_0^3 in MeV^3 = (HBARC / xi_0)^3
            return 0.5 * ((HBARC / xi_0) ** 3) * (xi / xi_0) / (T ** 3)

        def g_target(T: float) -> float:
            return (c_no_cp_over_T3(T) - c_crit_over_T3(T)) * (T ** 3)

        # Solve 6x6 linear system for c_n in c_V^{poly}(T) = sum c_n x^n matching g_target, g', g'' at TL, TH
        eps = 1e-3
        rows = []
        rhs = []
        for T_b, x_b in [(self.TL, -1.0), (self.TH, 1.0)]:
            g0 = g_target(T_b)
            g1 = (g_target(T_b + eps) - g_target(T_b - eps)) / (2.0 * eps) * self.dT
            g2 = (g_target(T_b + eps) - 2 * g0 + g_target(T_b - eps)) / (eps * eps) * (self.dT ** 2)
            rows.append([x_b ** n for n in range(6)])
            rows.append([n * (x_b ** (n - 1)) if n >= 1 else 0.0 for n in range(6)])
            rows.append([n * (n - 1) * (x_b ** (n - 2)) if n >= 2 else 0.0 for n in range(6)])
            rhs.extend([g0, g1, g2])
        self._cn = np.linalg.solve(np.array(rows), np.array(rhs))
        # Precompute s(T) = int_0^T c_V(T')/T' dT'
        from numpy.polynomial.legendre import leggauss
        gl_x, gl_w = leggauss(16)
        Ts = np.linspace(1.0, 350.0, 700)
        svals = np.zeros_like(Ts)
        prev = 0.0
        acc = 0.0
        for i, T in enumerate(Ts):
            mid = 0.5 * (prev + T)
            half = 0.5 * (T - prev)
            us = mid + half * gl_x
            acc += float(np.sum(gl_w * np.array([self.cV(float(u)) / u for u in us])) * half)
            svals[i] = acc
            prev = T
        self._s_spline = CubicSpline(Ts, svals)

    def xi_fm(self, T: float) -> float:
        r4 = (self.xi_max / self.xi_0) ** (-4.0)
        th = math.tanh((T - self.Tc) / self.dT)
        return self.xi_0 * ((th * th * (1.0 - r4) + r4) ** (-0.25))

    def cV(self, T: float) -> float:
        c_no = (T ** 3) * (
            0.5 * (self.a_H + self.a_L) + 0.5 * (self.a_H - self.a_L) * math.tanh((T - self.Tc) / self.dT_co)
        )
        if T <= self.TL or T >= self.TH:
            return c_no
        x = (T - self.Tc) / self.dT
        poly = float(np.polyval(self._cn[::-1], x))
        c_crit = 0.5 * ((HBARC / self.xi_0) ** 3) * (self.xi_fm(T) / self.xi_0)
        return c_crit + poly

    def s(self, T: float) -> float:
        return float(self._s_spline(T))

    def bjorken_T(self, tau: float, tau_i: float = 1.0, T_i: float = 235.0) -> float:
        s_target = self.s(T_i) * tau_i / tau
        return brentq(lambda T: self.s(T) - s_target, 20.0, 340.0, xtol=1e-10)

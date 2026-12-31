#!/usr/bin/env python3
"""PC-015336: Nonequilibrium survival of the fourth proton factorial-cumulant dip.

Models implemented (all sharing exact 3D Ising-mapped QCD EoS + exact Boltzmann HRG
+ exact maximum-entropy freeze-out Eqs. (32) & (45) from Karthein et al. arXiv:2508.19237v2):

  0. Exact Equilibrium Baseline (reproduces 2508.19237 Figs. 6-7 to <1%, documents the
     exact -(1.65-1.72)*w_2p raw-dH3 vs irreducible-Hhat3 discrepancy in Eq. (32c) vs
     published Fig. 8, and compares CP-evaluated vs local HRG).
  1. Model I (2D Coupled (delta_eps, delta_n) Cumulant Evolution):
     Exact FDT-consistent tree-level cumulant hierarchy extending Mukherjee-Venugopalan-Yin
     (1506.00645 Eq. 11) to the 2-component conserved-density space (delta_eps, delta_n)
     with Model H scaling tau_rel = tau_0 * (xi/xi_0)^z (z=3, checked vs z=2):
       - Ia: Isotropic relaxation rate Gamma = tau_rel^{-1} C^{eq}
       - Ib: Anisotropic hydro mode decomposition (slow specific-entropy mode m=s/n at
             tau_m = tau_0*(xi/xi_0)^3, fast pressure mode p at tau_p = 0.2 fm)
  2. Model II (1+1D Conserved-Mode Momentum-Resolved Model H Hierarchy with Bjorken Dilution):
     Exact noise-free Fourier-space 2-, 3-, and 4-point cumulants C_2(k1), C_3(k1,k2),
     C_4(k1,k2,k3) of the freeze-out-normalized conserved density psi_tilde=(tau/tau_f)*delta_psi
     along Bjorken expansion with Bjorken-diluted target c_k_tilde^{eq}=(tau/tau_f)*c_k^{eq},
     exact redshift Q_i(tau) = k_i/tau, Kawasaki rate Gamma_H(Q) = (D_0 xi_0 / xi^3) K(Q xi)
     (Gamma_H(0) = 0 enforces exact conservation!), exact LGW fixed point, and finite
     STAR-like rapidity-window acceptance integral Delta_eta = 1.0 (plus 0.5, 2.0).
  3. Exact 1D Non-Gaussian Fokker-Planck PDE Check (along slow Ising mode, no tree truncation):
     Tests full nonlinear Schofield potential Omega(M; r(tau), h(tau)) vs Model I tree ODEs.

Outputs summary JSON/CSV to the directory containing this script.
"""

from __future__ import annotations

import itertools
import json
import math
import os
import sys
import time
from typing import Dict, List, Tuple

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import RectBivariateSpline
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import ising_eos as ie  # noqa: E402

OUT_DIR = HERE


# ---------------------------------------------------------------------------
# Fast vectorized HRG table (avoids repeated 433-species Bessel loops)
# ---------------------------------------------------------------------------
class FastHRG:
    """Bessel-exact Boltzmann HRG with vectorized T-dependent moment caching."""

    def __init__(self, max_mass_MeV: float = 3200.0):
        self.hrg = ie.BoltzmannHRG(max_mass_MeV=max_mass_MeV)
        self.B_arr = np.array([h.B for h in self.hrg.hadrons], dtype=np.int8)
        self.m_arr = np.array([h.mass_MeV for h in self.hrg.hadrons], dtype=np.float64)
        self.g_arr = np.array([h.deg for h in self.hrg.hadrons], dtype=np.float64)
        self._m_by_B_cache: Dict[float, Dict[int, np.ndarray]] = {}
        self.m_p = self.hrg.proton.mass_MeV
        self.g_p = self.hrg.proton.deg
        # Build tiny spline for s_HRG/n_HRG and s_HRG over T in [35, 175], mu in [10, 760]
        self._build_entropy_spline()

    def _get_M_by_B(self, T: float) -> Dict[int, np.ndarray]:
        key = round(float(T), 5)
        if key in self._m_by_B_cache:
            return self._m_by_B_cache[key]
        from scipy.special import kn
        z = self.m_arr / T
        mask = z < 650.0
        mb = {-1: np.zeros(5), 0: np.zeros(5), 1: np.zeros(5)}
        if np.any(mask):
            zm = z[mask]
            mm = self.m_arr[mask]
            gm = self.g_arr[mask]
            Bm = self.B_arr[mask]
            K = np.array([kn(k, zm) for k in range(8)])
            pref = gm * (mm ** 3) / (2.0 * math.pi * math.pi)
            M0 = pref * (K[3] - K[1]) / 4.0
            M1 = pref * mm * (K[4] - K[0]) / 8.0
            M2 = pref * (mm ** 2) * (K[5] + K[3] - 2.0 * K[1]) / 16.0
            M3 = pref * (mm ** 3) * (K[6] + 2.0 * K[4] - K[2] - 2.0 * K[0]) / 32.0
            M4 = pref * (mm ** 4) * (K[7] + 3.0 * K[5] + K[3] - 5.0 * K[1]) / 64.0
            M_all = np.vstack([M0, M1, M2, M3, M4])  # (5, N)
            for bval in (-1, 0, 1):
                bm = Bm == bval
                if np.any(bm):
                    mb[bval] = M_all[:, bm].sum(axis=1)
        if len(self._m_by_B_cache) < 20000:
            self._m_by_B_cache[key] = mb
        return mb

    def cumulants(self, mu: float, T: float) -> Dict:
        mb = self._get_M_by_B(T)
        ep = math.exp(min(mu / T, 700.0))
        em = math.exp(max(-mu / T, -700.0))

        def hbar_jk(j: int, p: int) -> float:
            if p == 0:
                return float(mb[0][j] + ep * mb[1][j] + em * mb[-1][j])
            elif p % 2 == 1:
                return float(ep * mb[1][j] - em * mb[-1][j])
            else:
                return float(ep * mb[1][j] + em * mb[-1][j])

        n_tot = hbar_jk(0, 0)
        P = T * n_tot
        eps = hbar_jk(1, 0)
        n_B = hbar_jk(0, 1)
        s = (eps + P - mu * n_B) / T

        H2 = np.array([[hbar_jk(2, 0), hbar_jk(1, 1)], [hbar_jk(1, 1), hbar_jk(0, 2)]])
        H3 = np.empty((2, 2, 2))
        H4 = np.empty((2, 2, 2, 2))
        for a in (0, 1):
            for b in (0, 1):
                for c in (0, 1):
                    j = (a == 0) + (b == 0) + (c == 0)
                    H3[a, b, c] = hbar_jk(j, 3 - j)
                    for d in (0, 1):
                        j4 = j + (d == 0)
                        H4[a, b, c, d] = hbar_jk(j4, 4 - j4)

        pm = ie._boltzmann_energy_moments(self.m_p, T, self.g_p) * ep
        n_p, eps_p = float(pm[0]), float(pm[1])
        H2_inv = np.linalg.inv(H2)
        P_p = H2_inv @ np.array([eps_p, n_p])
        return {
            "P": P, "eps": eps, "n": n_B, "s": s,
            "H2": H2, "H3": H3, "H4": H4, "H2_inv": H2_inv,
            "n_p": n_p, "eps_p": eps_p, "P_p": P_p,
        }

    def _build_entropy_spline(self):
        Ts = np.linspace(35.0, 175.0, 57)
        mus = np.linspace(20.0, 760.0, 75)
        log_s = np.empty((len(Ts), len(mus)))
        log_sn = np.empty((len(Ts), len(mus)))
        for i, T in enumerate(Ts):
            mb = self._get_M_by_B(T)
            for j, mu in enumerate(mus):
                ep = math.exp(min(mu / T, 700.0))
                em = math.exp(max(-mu / T, -700.0))
                P = T * (mb[0][0] + ep * mb[1][0] + em * mb[-1][0])
                eps = mb[0][1] + ep * mb[1][1] + em * mb[-1][1]
                n = ep * mb[1][0] - em * mb[-1][0]
                s = (eps + P - mu * n) / T
                log_s[i, j] = math.log(s)
                log_sn[i, j] = math.log(s / max(n, 1e-300))
        self._sp_log_s = RectBivariateSpline(Ts, mus, log_s)
        self._sp_log_sn = RectBivariateSpline(Ts, mus, log_sn)

    def mu_on_isentrope(self, T: float, sn_target: float) -> float:
        ltarget = math.log(sn_target)
        return brentq(lambda m: float(self._sp_log_sn(T, m)[0, 0]) - ltarget, 20.0, 760.0, xtol=1e-9)

    def s_val(self, T: float, mu: float) -> float:
        return math.exp(float(self._sp_log_s(T, mu)[0, 0]))


# ---------------------------------------------------------------------------
# Tensor symmetrization helpers (precomputed permutation indices for speed!)
# ---------------------------------------------------------------------------
_PERMS_2 = list(itertools.permutations(range(2)))
_PERMS_3 = list(itertools.permutations(range(3)))
_PERMS_4 = list(itertools.permutations(range(4)))


def sym2(A: np.ndarray) -> np.ndarray:
    return 0.5 * (A + A.T)


def sym3(A: np.ndarray) -> np.ndarray:
    out = np.zeros_like(A)
    for p in _PERMS_3:
        out += np.transpose(A, p)
    return out / 6.0


def sym4(A: np.ndarray) -> np.ndarray:
    out = np.zeros_like(A)
    for p in _PERMS_4:
        out += np.transpose(A, p)
    return out / 24.0


# ---------------------------------------------------------------------------
# Singular cumulants: both CP-linearized (Karthein Eqs. 50-51) and local exact
# ---------------------------------------------------------------------------
def cp_linear_singular_cumulants(mu: float, T: float, mp: ie.MappingParams) -> Dict:
    """Exact 2508.19237 Eqs. (50)-(51): (r, h) from quadratic map Eq. (4),
    derivatives (h_n, h_eps, r_n, r_eps) evaluated at CP with beta_c = 1/T_c.
    """
    Tc, a1, _ = ie.get_cp_geometry(mp)
    a2 = math.radians(mp.alpha2_deg)
    sin12 = math.sin(a1 - a2)
    cos1, sin1 = math.cos(a1), math.sin(a1)
    cos2, sin2 = math.cos(a2), math.sin(a2)

    rj, hj, _ = ie.rh_jets_in_beta_muhat(mu, T, mp, linear_map_derivatives=True)
    r0, h0 = rj.c[0], hj.c[0]

    # Exact derivatives of Eq. (4) evaluated at (mu_c, T_c):
    #   dTp/dTp_cp = dT + tan(a1) dmu = (cos1 dT + sin1 dmu)/cos1
    #   dh/dT = -cos1 / (Tc w sin12), dh/dmu = -sin1 / (Tc w sin12)
    #   dr/dT = cos2 / (Tc rho w sin12), dr/dmu = -1/(Tc rho w cos1) + cos2 sin1/(Tc rho w cos1 sin12)
    #         = sin2 / (Tc rho w sin12)!  (vanishes identically when alpha2 = 0!)
    dh_dT = -cos1 / (Tc * mp.w * sin12)
    dh_dmu = -sin1 / (Tc * mp.w * sin12)
    dr_dT = cos2 / (Tc * mp.rho * mp.w * sin12)
    dr_dmu = sin2 / (Tc * mp.rho * mp.w * sin12)

    # Convert to (beta, muhat) derivatives at CP: dT = -Tc^2 dbeta, dmu = Tc dmuhat - mu_c Tc dbeta
    h_b = -Tc * Tc * dh_dT - mp.mu_c * Tc * dh_dmu
    h_mh = Tc * dh_dmu
    r_b = -Tc * Tc * dr_dT - mp.mu_c * Tc * dr_dmu
    r_mh = Tc * dr_dmu

    G_rh, R0, th0 = ie.ising_G_jet_rh(r0, h0)
    dr_j = ie.Jet2(np.array([0.0, r_b, r_mh] + [0.0] * 12))
    dh_j = ie.Jet2(np.array([0.0, h_b, h_mh] + [0.0] * 12))
    bP = G_rh.compose(dr_j, dh_j) * (-(Tc ** 3))

    dH2 = np.array([[bP.deriv(2, 0), -bP.deriv(1, 1)], [-bP.deriv(1, 1), bP.deriv(0, 2)]])
    dH3 = np.empty((2, 2, 2))
    dH4 = np.empty((2, 2, 2, 2))
    for a in (0, 1):
        for b in (0, 1):
            for c in (0, 1):
                j = (a == 0) + (b == 0) + (c == 0)
                dH3[a, b, c] = ((-1.0) ** j) * bP.deriv(j, 3 - j)
                for d in (0, 1):
                    j4 = j + (d == 0)
                    dH4[a, b, c, d] = ((-1.0) ** j4) * bP.deriv(j4, 4 - j4)

    return {
        "dH2": dH2, "dH3": dH3, "dH4": dH4,
        "r": r0, "h": h0, "R": R0, "theta": th0, "Tc": Tc,
        "xi_sq_norm": ie.ising_xi_sq_normalized(R0, th0),
    }


def max_ent_diag(dH2: np.ndarray, dH3: np.ndarray, dH4: np.ndarray, hr: Dict,
                 use_dh3_sub_bug: bool = False) -> Dict:
    """Wrapper around exact Eq. (32)+(45), plus optional dH3-in-Eq32c diagnostic ONLY
    for quantifying the discrepancy vs published Fig. 8 of 2508.19237v2.
    """
    if not use_dh3_sub_bug:
        return ie.max_entropy_proton_factorial_cumulants(dH2, dH3, dH4, hr)
    H2_inv, Hb3, Hb4, P_p, n_p = hr["H2_inv"], hr["H3"], hr["H4"], hr["P_p"], hr["n_p"]
    Hb_1_2 = np.einsum("de,ebc->dbc", H2_inv, Hb3)
    Hb_1_3 = np.einsum("fe,ebcd->fbcd", H2_inv, Hb4)
    Hhat4 = sym4(
        dH4
        - 6.0 * np.einsum("abf,fcd->abcd", dH3, Hb_1_2)
        - 4.0 * np.einsum("af,fbcd->abcd", dH2, Hb_1_3)
        - 3.0 * np.einsum("ef,eab,fcd->abcd", dH2, Hb_1_2, Hb_1_2)
    )
    w4 = float(np.einsum("abcd,a,b,c,d->", Hhat4, P_p, P_p, P_p, P_p) / n_p)
    return {"w4p": w4}


def build_trajectory(mu_f: float, Tf: float, mp: ie.MappingParams, fhrg: FastHRG,
                     traj_type: str = "hrg_isentrope", tau_i: float = 1.0,
                     dT_init: float = 40.0, T_cap: float = 165.0,
                     cs2_const: float = 0.2, n_pts: int = 160,
                     use_full_backreact: bool = False) -> Dict:
    """Build cooling trajectory (tau, T(tau), mu(tau)) ending at (mu_f, Tf).

    traj_type:
      - 'hrg_isentrope': s_HRG/n_HRG = const, s_HRG(tau) = s_i * tau_i / tau
      - 'const_mu': mu(tau) = mu_f, T(tau) = T_i * (tau_i / tau)^cs2_const
      - 'full_isentrope': full HRG+Ising s/n = const (only for globally stable w>=20)
    """
    T_i = min(T_cap, Tf + dT_init)
    Ts = np.linspace(T_i, Tf, n_pts)

    if traj_type == "const_mu":
        mus = np.full_like(Ts, mu_f)
        taus = tau_i * (T_i / Ts) ** (1.0 / cs2_const)
    elif traj_type == "hrg_isentrope":
        hf = fhrg.cumulants(mu_f, Tf)
        sn_f = hf["s"] / hf["n"]
        mus = np.array([fhrg.mu_on_isentrope(T, sn_f) for T in Ts])
        s_arr = np.array([fhrg.s_val(T, m) for T, m in zip(Ts, mus)])
        taus = tau_i * (s_arr[0] / s_arr)
    elif traj_type == "full_isentrope":
        # Fast exact 1st-derivative full (HRG + Ising) thermodynamics using cached FastHRG
        ip = ie.DEFAULT_ISING
        Tc, a1, dTp_dT_cp = ie.get_cp_geometry(mp)
        a2 = math.radians(mp.alpha2_deg)
        sin12 = math.sin(a1 - a2)
        cos1, cos2 = math.cos(a1), math.cos(a2)
        c0, c1, c2_g, c3_g = ip.g_coeffs
        be, de, a_i, b_i, h0_i, M0_i = ip.beta, ip.delta, ip.a, ip.b, ip.h0, ip.M0
        bd = be * de
        b1d = be * (1.0 + de)

        def _full_sn_s(mm: float, T: float) -> Tuple[float, float]:
            hr = fhrg.cumulants(mm, T)
            # Exact (r, h) and 1st derivatives in (beta, muhat) via rh_jets_in_beta_muhat
            r_j, h_j, _ = ie.rh_jets_in_beta_muhat(mm, T, mp, linear_map_derivatives=True)
            r0, h0v = r_j.c[0], h_j.c[0]
            R0, th0 = ie.solve_R_theta(r0, h0v, ip)
            om = 1.0 - th0 * th0
            ht = th0 * (1.0 + a_i * th0 * th0 + b_i * th0 ** 4)
            dht = 1.0 + 3.0 * a_i * th0 * th0 + 5.0 * b_i * th0 ** 4
            g_v = c0 + c1 * om + c2_g * om * om + c3_g * om ** 3
            dg_dth = -2.0 * th0 * (c1 + 2.0 * c2_g * om + 3.0 * c3_g * om * om)
            R_b = R0 ** be
            R_bd = R0 ** bd
            R_b1d = R0 ** b1d
            M_v = M0_i * R_b * th0
            h_v = h0_i * R_bd * ht
            G_v = h0_i * M0_i * R_b1d * g_v - M_v * h_v
            # Exact partial derivatives dG/dr and dG/dh = -M_v
            dG_dR = h0_i * M0_i * b1d * (R_b1d / R0) * g_v - (M0_i * be * (R_b / R0) * th0) * h_v - M_v * (h0_i * bd * (R_bd / R0) * ht)
            dG_dth = h0_i * M0_i * R_b1d * dg_dth - (M0_i * R_b) * h_v - M_v * (h0_i * R_bd * dht)
            dr_dR, dr_dth = om, -2.0 * R0 * th0
            dh_dR, dh_dth = h0_i * bd * (R_bd / R0) * ht, h0_i * R_bd * dht
            det = dr_dR * dh_dth - dr_dth * dh_dR
            dG_dr = (dG_dR * dh_dth - dG_dth * dh_dR) / det
            dG_dh = -M_v
            # bP_sing = -(Tc^4 / T) * G_Ising(r, h)
            b0 = 1.0 / T
            Tc4 = Tc ** 4
            dG_db = dG_dr * r_j.c[1] + dG_dh * h_j.c[1]
            dG_dmh = dG_dr * r_j.c[2] + dG_dh * h_j.c[2]
            P_sing = -Tc4 * G_v
            eps_sing = Tc4 * (G_v + b0 * dG_db)
            n_sing = -Tc4 * b0 * dG_dmh
            P = hr["P"] + P_sing
            eps = hr["eps"] + eps_sing
            n = hr["n"] + n_sing
            s = (eps + P - mm * n) / T
            return s / n, s

        sn_f, _ = _full_sn_s(mu_f, Tf)
        mus = np.empty_like(Ts)
        s_arr = np.empty_like(Ts)
        m_guess = mu_f
        for idx in range(len(Ts) - 1, -1, -1):
            T = Ts[idx]
            lo, hi = max(10.0, m_guess - 60.0), min(760.0, m_guess + 60.0)
            m = brentq(lambda mm: _full_sn_s(mm, T)[0] - sn_f, lo, hi, xtol=1e-6)
            mus[idx] = m
            s_arr[idx] = _full_sn_s(m, T)[1]
            m_guess = m
        taus = tau_i * (s_arr[0] / s_arr)
    else:
        raise ValueError(traj_type)

    return {"tau": taus, "T": Ts, "mu": mus, "tau_i": taus[0], "tau_f": taus[-1]}


# ---------------------------------------------------------------------------
# Model I: Exact 2D Coupled (delta_eps, delta_n) Cumulant Evolution ODEs
# ---------------------------------------------------------------------------
def _pack_sym(dH2, dH3, dH4) -> np.ndarray:
    """Pack symmetric 2x2 (3), 2x2x2 (4), 2x2x2x2 (5) tensors into 12-vector."""
    return np.array([
        dH2[0, 0], dH2[0, 1], dH2[1, 1],
        dH3[0, 0, 0], dH3[0, 0, 1], dH3[0, 1, 1], dH3[1, 1, 1],
        dH4[0, 0, 0, 0], dH4[0, 0, 0, 1], dH4[0, 0, 1, 1], dH4[0, 1, 1, 1], dH4[1, 1, 1, 1],
    ], dtype=np.float64)


def _unpack_sym(y: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    dH2 = np.array([[y[0], y[1]], [y[1], y[2]]])
    dH3 = np.empty((2, 2, 2))
    dH3[0, 0, 0] = y[3]
    dH3[0, 0, 1] = dH3[0, 1, 0] = dH3[1, 0, 0] = y[4]
    dH3[0, 1, 1] = dH3[1, 0, 1] = dH3[1, 1, 0] = y[5]
    dH3[1, 1, 1] = y[6]
    dH4 = np.empty((2, 2, 2, 2))
    for a in (0, 1):
        for b in (0, 1):
            for c in (0, 1):
                for d in (0, 1):
                    dH4[a, b, c, d] = y[7 + a + b + c + d]
    return dH2, dH3, dH4


def compute_K_eff_and_K(C_eq: np.ndarray, H3_eq: np.ndarray, H4_eq: np.ndarray):
    """Given equilibrium (C_eq, H3_eq, H4_eq), return (K2, K3, K4) of Phi_eff(psi)
    such that exact tree-level stationary solutions are (C_eq, H3_eq, H4_eq).
    Fast exact 2x2 specialization (~50x faster than np.einsum).
    """
    a, b, d = C_eq[0, 0], C_eq[0, 1], C_eq[1, 1]
    det = a * d - b * b
    k00, k01, k11 = d / det, -b / det, a / det
    K2 = np.array([[k00, k01], [k01, k11]], dtype=np.float64)
    # Build K2 rows
    rows = ((k00, k01), (k01, k11))
    # K3[i,j,k] = - sum_{p,q,r} K2[i,p] K2[j,q] K2[k,r] H3[p,q,r]
    h3 = (H3_eq[0,0,0], H3_eq[0,0,1], H3_eq[0,1,1], H3_eq[1,1,1])
    k3s = [0.0] * 4
    for m in range(4):
        # polynomial (k00 x0 + k01 x1)^(3-m) * (k01 x0 + k11 x1)^m
        p = [1.0, 0.0, 0.0, 0.0]
        deg = 0
        for _ in range(3 - m):
            np_ = [0.0, 0.0, 0.0, 0.0]
            for ii in range(deg + 1):
                np_[ii] += p[ii] * k00; np_[ii+1] += p[ii] * k01
            p = np_; deg += 1
        for _ in range(m):
            np_ = [0.0, 0.0, 0.0, 0.0]
            for ii in range(deg + 1):
                np_[ii] += p[ii] * k01; np_[ii+1] += p[ii] * k11
            p = np_; deg += 1
        k3s[m] = -(p[0]*h3[0] + p[1]*h3[1] + p[2]*h3[2] + p[3]*h3[3])
    K3 = np.empty((2, 2, 2), dtype=np.float64)
    for ii in (0, 1):
        for jj in (0, 1):
            for kk in (0, 1):
                K3[ii, jj, kk] = k3s[ii + jj + kk]
    # K4[m] = -K2^4 H4 + 3 * [K3 C_eq K3]_sym
    h4 = (H4_eq[0,0,0,0], H4_eq[0,0,0,1], H4_eq[0,0,1,1], H4_eq[0,1,1,1], H4_eq[1,1,1,1])
    k4s = [0.0] * 5
    for m in range(5):
        p = [1.0, 0.0, 0.0, 0.0, 0.0]
        deg = 0
        for _ in range(4 - m):
            np_ = [0.0, 0.0, 0.0, 0.0, 0.0]
            for ii in range(deg + 1):
                np_[ii] += p[ii] * k00; np_[ii+1] += p[ii] * k01
            p = np_; deg += 1
        for _ in range(m):
            np_ = [0.0, 0.0, 0.0, 0.0, 0.0]
            for ii in range(deg + 1):
                np_[ii] += p[ii] * k01; np_[ii+1] += p[ii] * k11
            p = np_; deg += 1
        k4s[m] = -(p[0]*h4[0] + p[1]*h4[1] + p[2]*h4[2] + p[3]*h4[3] + p[4]*h4[4])
    # 3 pairings: for (i,j,k,l) with m 1-indices, average of t(s1,s2) over 3 partitions into pairs!
    def t_pair(s1, s2):
        return (k3s[s1]*a + k3s[s1+1]*b)*k3s[s2] + (k3s[s1]*b + k3s[s1+1]*d)*k3s[s2+1]
    # Exact counts of unordered partitions of (4-m zeros, m ones) into two pairs:
    # m=0: 3*(0,0)
    # m=1: 3*(0,1)
    # m=2: 1*(0,2) + 2*(1,1)
    # m=3: 3*(1,2)
    # m=4: 3*(2,2)
    k4s[0] += 3.0 * t_pair(0, 0)
    k4s[1] += 3.0 * t_pair(0, 1)
    k4s[2] += 1.0 * t_pair(0, 2) + 2.0 * t_pair(1, 1)
    k4s[3] += 3.0 * t_pair(1, 2)
    k4s[4] += 3.0 * t_pair(2, 2)
    K4 = np.empty((2, 2, 2, 2), dtype=np.float64)
    for ii in (0, 1):
        for jj in (0, 1):
            for kk in (0, 1):
                for ll in (0, 1):
                    K4[ii, jj, kk, ll] = k4s[ii + jj + kk + ll]
    return K2, K3, K4


def rhs_2d_cumulants(y: np.ndarray, Gamma: np.ndarray, K2: np.ndarray,
                     K3: np.ndarray, K4: np.ndarray) -> np.ndarray:
    """Exact FDT-consistent 2D tree-level cumulant ODEs (fast scalarized form):
      dH2/dtau = -2 [M H2]_sym + 2 Gamma
      dH3/dtau = -3 [M H3]_sym - 3 [L H2 H2]_sym
      dH4/dtau = -4 [M H4]_sym - 12 [L H2 H3]_sym - 4 [Q H2 H2 H2]_sym
    where M = Gamma K2, L = Gamma K3, Q = Gamma K4.
    """
    H2_00, H2_01, H2_11 = y[0], y[1], y[2]
    h3 = (y[3], y[4], y[5], y[6])
    h4 = (y[7], y[8], y[9], y[10], y[11])
    g00, g01, g11 = Gamma[0, 0], Gamma[0, 1], Gamma[1, 1]
    k2_00, k2_01, k2_11 = K2[0, 0], K2[0, 1], K2[1, 1]
    M00 = g00 * k2_00 + g01 * k2_01
    M01 = g00 * k2_01 + g01 * k2_11
    M10 = g01 * k2_00 + g11 * k2_01
    M11 = g01 * k2_01 + g11 * k2_11

    # Helper: L[a, d, e] = Gamma[a, b] K3[b, d, e]; symmetric in (d, e)
    k3_000, k3_001, k3_011, k3_111 = K3[0,0,0], K3[0,0,1], K3[0,1,1], K3[1,1,1]
    L0 = (g00*k3_000 + g01*k3_001, g00*k3_001 + g01*k3_011, g00*k3_011 + g01*k3_111)
    L1 = (g01*k3_000 + g11*k3_001, g01*k3_001 + g11*k3_011, g01*k3_011 + g11*k3_111)
    # Q[a, e, f, g] = Gamma[a, b] K4[b, e, f, g]; symmetric in (e, f, g)
    k4_0, k4_1, k4_2, k4_3, k4_4 = K4[0,0,0,0], K4[0,0,0,1], K4[0,0,1,1], K4[0,1,1,1], K4[1,1,1,1]
    Q0 = (g00*k4_0 + g01*k4_1, g00*k4_1 + g01*k4_2, g00*k4_2 + g01*k4_3, g00*k4_3 + g01*k4_4)
    Q1 = (g01*k4_0 + g11*k4_1, g01*k4_1 + g11*k4_2, g01*k4_2 + g11*k4_3, g01*k4_3 + g11*k4_4)

    # dH2 = - (M H2 + (M H2)^T) + 2 Gamma
    d2_00 = -2.0 * (M00*H2_00 + M01*H2_01) + 2.0 * g00
    d2_01 = -(M00*H2_01 + M01*H2_11 + M10*H2_00 + M11*H2_01) + 2.0 * g01
    d2_11 = -2.0 * (M10*H2_01 + M11*H2_11) + 2.0 * g11

    # Single-leg contractions:
    # A[a, b, c] = M[a, d] H3[d, b, c] -> depends on (a, s=b+c in 0,1,2)
    A0 = (M00*h3[0] + M01*h3[1], M00*h3[1] + M01*h3[2], M00*h3[2] + M01*h3[3])
    A1 = (M10*h3[0] + M11*h3[1], M10*h3[1] + M11*h3[2], M10*h3[2] + M11*h3[3])
    # B[a, b, c] = L[a, d, e] H2[d, b] H2[e, c] -> symmetric in (b, c), depends on (a, s=b+c in 0,1,2)
    def LHH(L_a, b, c):
        H2b = (H2_00, H2_01) if b == 0 else (H2_01, H2_11)
        H2c = (H2_00, H2_01) if c == 0 else (H2_01, H2_11)
        return L_a[0]*H2b[0]*H2c[0] + L_a[1]*(H2b[0]*H2c[1] + H2b[1]*H2c[0]) + L_a[2]*H2b[1]*H2c[1]
    B0 = (LHH(L0,0,0), LHH(L0,0,1), LHH(L0,1,1))
    B1 = (LHH(L1,0,0), LHH(L1,0,1), LHH(L1,1,1))
    # Symmetrized sum over 3 positions of index a: for total 1-count m in 0,1,2,3:
    #   3*[T]_{sym} = (3-m)*T[0, m] + m*T[1, m-1]
    d3_0 = -(3.0*(A0[0] + B0[0]))
    d3_1 = -(2.0*(A0[1] + B0[1]) + 1.0*(A1[0] + B1[0]))
    d3_2 = -(1.0*(A0[2] + B0[2]) + 2.0*(A1[1] + B1[1]))
    d3_3 = -(3.0*(A1[2] + B1[2]))

    # 4-point single-leg tensors (symmetric in remaining 3 indices, s in 0,1,2,3):
    # U[a, s] = M[a, e] H4[e, s]
    U0 = (M00*h4[0]+M01*h4[1], M00*h4[1]+M01*h4[2], M00*h4[2]+M01*h4[3], M00*h4[3]+M01*h4[4])
    U1 = (M10*h4[0]+M11*h4[1], M10*h4[1]+M11*h4[2], M10*h4[2]+M11*h4[3], M10*h4[3]+M11*h4[4])
    # V[a, b, s2] = L[a, e, f] H2[e, b] H3[f, s2]  (sym in c,d with s2=c+d in 0,1,2)
    def LH2H3(L_a, b, s2):
        H2b = (H2_00, H2_01) if b == 0 else (H2_01, H2_11)
        return (L_a[0]*H2b[0] + L_a[1]*H2b[1])*h3[s2] + (L_a[1]*H2b[0] + L_a[2]*H2b[1])*h3[s2+1]
    # W[a, s3] = Q[a, e, f, g] H2[e, b] H2[f, c] H2[g, d]  (s3 = b+c+d in 0,1,2,3)
    def QH3(Q_a, n1):
        # n1 = count of 1s among (b,c,d); polynomial expansion of (H2_00 x0 + H2_01 x1)^(3-n1) (H2_01 x0 + H2_11 x1)^n1
        n0 = 3 - n1
        p = [1.0, 0.0, 0.0, 0.0]
        # multiply n0 times by (H2_00, H2_01) and n1 times by (H2_01, H2_11)
        deg = 0
        for _ in range(n0):
            np_ = [0.0, 0.0, 0.0, 0.0]
            for i in range(deg + 1):
                np_[i] += p[i] * H2_00
                np_[i+1] += p[i] * H2_01
            p = np_; deg += 1
        for _ in range(n1):
            np_ = [0.0, 0.0, 0.0, 0.0]
            for i in range(deg + 1):
                np_[i] += p[i] * H2_01
                np_[i+1] += p[i] * H2_11
            p = np_; deg += 1
        return Q_a[0]*p[0] + Q_a[1]*p[1] + Q_a[2]*p[2] + Q_a[3]*p[3]
    W0 = (QH3(Q0,0), QH3(Q0,1), QH3(Q0,2), QH3(Q0,3))
    W1 = (QH3(Q1,0), QH3(Q1,1), QH3(Q1,2), QH3(Q1,3))

    # For 4*[U+W]_{sym} with m 1-indices: (4-m)*(U0[m]+W0[m]) + m*(U1[m-1]+W1[m-1])
    # For 12*[V]_{sym}: sum over all 12 ordered choices of (a_pos, b_pos) among 4 indices!
    #   Count of (a, b) pairs with fixed total m 1-indices:
    #     (0,0): (4-m)(3-m), remaining s2 = m
    #     (0,1): (4-m)*m,     remaining s2 = m-1
    #     (1,0): m*(4-m),     remaining s2 = m-1
    #     (1,1): m*(m-1),     remaining s2 = m-2
    d4 = [0.0] * 5
    for m in range(5):
        uw = 0.0
        if m < 4:
            uw += (4 - m) * (U0[m] + W0[m])
        if m > 0:
            uw += m * (U1[m - 1] + W1[m - 1])
        vs = 0.0
        if m <= 2:
            vs += (4 - m) * (3 - m) * LH2H3(L0, 0, m)
        if 1 <= m <= 3:
            vs += (4 - m) * m * (LH2H3(L0, 1, m - 1) + LH2H3(L1, 0, m - 1))
        if m >= 2:
            vs += m * (m - 1) * LH2H3(L1, 1, m - 2)
        d4[m] = -(uw + vs)

    return np.array([d2_00, d2_01, d2_11, d3_0, d3_1, d3_2, d3_3, d4[0], d4[1], d4[2], d4[3], d4[4]], dtype=np.float64)


_EQ_CACHE: Dict[Tuple[float, float, str], Dict] = {}


def cached_sg(mu: float, T: float, mp: ie.MappingParams, sing_mode: str) -> Dict:
    key = (round(float(mu), 6), round(float(T), 6), round(mp.w, 6), round(mp.rho, 6), round(mp.mu_c, 4), round(mp.alpha2_deg, 4), sing_mode)
    if key in _EQ_CACHE:
        return _EQ_CACHE[key]
    if sing_mode == "cp_lin":
        sg = cp_linear_singular_cumulants(mu, T, mp)
    else:
        sg = ie.singular_cumulants(mu, T, mp, use_beta_c=False, linear_map_derivatives=False)
    _EQ_CACHE[key] = sg
    return sg


def evolve_model_I(traj: Dict, mp: ie.MappingParams, fhrg: FastHRG,
                   tau_0: float = 0.5, z_dyn: float = 3.0, xi_0: float = 0.5,
                   mode: str = "isotropic", tau_p: float = 0.2,
                   sing_mode: str = "cp_lin", rtol: float = 1e-8, atol: float = 1e-10,
                   max_step_frac: float = 0.02, rescale_e: float = 1000.0,
                   evolve_total: bool = False) -> Tuple[np.ndarray, np.ndarray, np.ndarray, Dict]:
    """Evolve Model I along trajectory `traj` using dimensionless eps/rescale_e units for conditioning.

    mode:
      - 'isotropic': Gamma = tau_rel^{-1} C_eq (single Model-H relaxation rate tau_rel = tau_0 (xi/xi_0)^z)
      - 'hydro_mp': physical slow specific-entropy (m = s/n) vs fast pressure (p) decomposition!
    """
    taus = traj["tau"]
    Ts = traj["T"]
    mus = traj["mu"]
    S = np.diag([1.0 / rescale_e, 1.0])  # scales [eps, n] -> [eps/1000, n]

    def get_eq_node(idx: int):
        T = float(Ts[idx])
        mu = float(mus[idx])
        sg = cached_sg(mu, T, mp, sing_mode)
        dH2, dH3, dH4 = sg["dH2"], sg["dH3"], sg["dH4"]
        if evolve_total:
            hr = fhrg.cumulants(mu, T)
            H2 = hr["H2"] + dH2
            H3 = hr["H3"] + dH3
            H4 = hr["H4"] + dH4
        else:
            H2, H3, H4 = dH2, dH3, dH4
        # Rescale
        H2s = S @ H2 @ S
        H3s = np.einsum("ia,jb,kc,abc->ijk", S, S, S, H3)
        H4s = np.einsum("ia,jb,kc,ld,abcd->ijkl", S, S, S, S, H4)
        xi_crit = xi_0 * math.sqrt(sg["xi_sq_norm"])
        xi = math.sqrt(xi_crit * xi_crit + xi_0 * xi_0)
        return H2s, H3s, H4s, xi, T, mu, sg

    def build_Gamma(H2s: np.ndarray, xi: float, T: float, mu: float) -> np.ndarray:
        tau_m = tau_0 * ((xi / xi_0) ** z_dyn)
        if mode == "isotropic":
            return H2s / tau_m
        elif mode == "hydro_mp":
            # Physical slow mode m = s/n ~ delta_eps - (w/n) delta_n (in HRG background)
            hr = fhrg.cumulants(mu, T)
            w_n = (hr["eps"] + hr["P"]) / hr["n"]
            # Row vector for slow mode in rescaled coordinates (de/R, dn):
            vm = np.array([rescale_e, -w_n], dtype=np.float64)
            # In the C_eq-metric, decompose R^2 = span(u_m) perp span(u_p):
            # Specifically, covariance of m is s_m^2 = vm^T H2s vm;
            # choose linear functional for fast mode u_p orthogonal in H2s: vm^T H2s u_p = 0
            # Actually construct dual basis in Gamma = tau_m^-1 a a^T + tau_p^-1 b b^T
            # such that M = Gamma H2s^-1 has right eigenvector H2s vm (pure m-fluctuation!) with rate 1/tau_m,
            # and fast orthogonal fluctuation with rate 1/tau_p!
            c_m = H2s @ vm  # fluctuation vector associated with m-response
            norm_m = float(vm @ c_m)
            # Find fast functional vp with vp^T c_m = 0
            vp = np.array([-c_m[1], c_m[0]], dtype=np.float64)
            c_p = H2s @ vp
            norm_p = float(vp @ c_p)
            return np.outer(c_m, c_m) / (norm_m * tau_m) + np.outer(c_p, c_p) / (norm_p * tau_p)
        else:
            raise ValueError(mode)

    # Precompute nodes on a dense grid so RHS uses fast interpolation? Direct call is ~0.2ms,
    # and with n_pts=160 we can precompute eq tables at trajectory nodes and linearly/cubically interpolate!
    # Wait: even better, precompute at n_pts nodes (~0.03s total!) and interpolate!
    H2_tab = np.empty((len(taus), 2, 2))
    H3_tab = np.empty((len(taus), 2, 2, 2))
    H4_tab = np.empty((len(taus), 2, 2, 2, 2))
    G_tab = np.empty((len(taus), 2, 2))
    K2_tab = np.empty((len(taus), 2, 2))
    K3_tab = np.empty((len(taus), 2, 2, 2))
    K4_tab = np.empty((len(taus), 2, 2, 2, 2))
    xi_tab = np.empty(len(taus))
    tau_rel_tab = np.empty(len(taus))

    for i, tau in enumerate(taus):
        H2s, H3s, H4s, xi, T, mu, _ = get_eq_node(i)
        # Ensure strict SPD numerically (always true on crossover side for singular part)
        evals = np.linalg.eigvalsh(H2s)
        if evals[0] <= 0.0:
            raise RuntimeError(f"Non-SPD H2 at tau={tau:.3f}, T={T:.2f}, mu={mu:.2f}: evals={evals}")
        K2, K3, K4 = compute_K_eff_and_K(H2s, H3s, H4s)
        Gam = build_Gamma(H2s, xi, T, mu)
        H2_tab[i], H3_tab[i], H4_tab[i] = H2s, H3s, H4s
        G_tab[i], K2_tab[i], K3_tab[i], K4_tab[i] = Gam, K2, K3, K4
        xi_tab[i] = xi
        tau_rel_tab[i] = tau_0 * ((xi / xi_0) ** z_dyn)

    def interp_tab(tab, tau):
        idx = int(np.searchsorted(taus, tau)) - 1
        idx = max(0, min(len(taus) - 2, idx))
        f = (tau - taus[idx]) / (taus[idx + 1] - taus[idx])
        return tab[idx] * (1.0 - f) + tab[idx + 1] * f

    def ode_rhs(tau, y):
        Gam = interp_tab(G_tab, tau)
        K2 = interp_tab(K2_tab, tau)
        K3 = interp_tab(K3_tab, tau)
        K4 = interp_tab(K4_tab, tau)
        return rhs_2d_cumulants(y, Gam, K2, K3, K4)

    # Unconditionally stable 2nd-order midpoint solver exploiting the exact triangular
    # cascade H2 -> H3 -> H4!
    #   - For 'isotropic': M = I / tau_rel, so the EXACT integrating-factor midpoint step
    #     is closed-form and unconditionally stable for ALL tau_0 in (0, inf)!
    #   - For 'hydro_mp': M is 2x2; build the exact 3x3, 4x4, 5x5 linear operators for
    #     the symmetric components of H2, H3, H4 and solve via Crank-Nicolson!
    def _exp_fac(g: float, dt: float) -> float:
        x = g * dt
        if abs(x) < 1e-6:
            return dt * (1.0 - 0.5 * x + x * x / 6.0)
        return -math.expm1(-x) / g

    def _source_3(H2_v, L_a):
        H2_00, H2_01, H2_11 = H2_v
        L0, L1 = L_a
        def LHH(La, b, c):
            H2b = (H2_00, H2_01) if b == 0 else (H2_01, H2_11)
            H2c = (H2_00, H2_01) if c == 0 else (H2_01, H2_11)
            return La[0]*H2b[0]*H2c[0] + La[1]*(H2b[0]*H2c[1] + H2b[1]*H2c[0]) + La[2]*H2b[1]*H2c[1]
        B0 = (LHH(L0,0,0), LHH(L0,0,1), LHH(L0,1,1))
        B1 = (LHH(L1,0,0), LHH(L1,0,1), LHH(L1,1,1))
        return np.array([-3.0*B0[0], -(2.0*B0[1]+B1[0]), -(B0[2]+2.0*B1[1]), -3.0*B1[2]])

    def _source_4(H2_v, H3_v, L_a, Q_a):
        H2_00, H2_01, H2_11 = H2_v
        L0, L1 = L_a
        Q0, Q1 = Q_a
        def LH2H3(La, b, s2):
            H2b = (H2_00, H2_01) if b == 0 else (H2_01, H2_11)
            return (La[0]*H2b[0] + La[1]*H2b[1])*H3_v[s2] + (La[1]*H2b[0] + La[2]*H2b[1])*H3_v[s2+1]
        def QH3(Qa, n1):
            n0 = 3 - n1
            p = [1.0, 0.0, 0.0, 0.0]
            deg = 0
            for _ in range(n0):
                np_ = [0.0, 0.0, 0.0, 0.0]
                for ii in range(deg + 1):
                    np_[ii] += p[ii] * H2_00
                    np_[ii+1] += p[ii] * H2_01
                p = np_; deg += 1
            for _ in range(n1):
                np_ = [0.0, 0.0, 0.0, 0.0]
                for ii in range(deg + 1):
                    np_[ii] += p[ii] * H2_01
                    np_[ii+1] += p[ii] * H2_11
                p = np_; deg += 1
            return Qa[0]*p[0] + Qa[1]*p[1] + Qa[2]*p[2] + Qa[3]*p[3]
        W0 = (QH3(Q0,0), QH3(Q0,1), QH3(Q0,2), QH3(Q0,3))
        W1 = (QH3(Q1,0), QH3(Q1,1), QH3(Q1,2), QH3(Q1,3))
        out = np.empty(5)
        for m in range(5):
            uw = (4 - m) * W0[m] if m < 4 else 0.0
            if m > 0:
                uw += m * W1[m - 1]
            vs = 0.0
            if m <= 2:
                vs += (4 - m) * (3 - m) * LH2H3(L0, 0, m)
            if 1 <= m <= 3:
                vs += (4 - m) * m * (LH2H3(L0, 1, m - 1) + LH2H3(L1, 0, m - 1))
            if m >= 2:
                vs += m * (m - 1) * LH2H3(L1, 1, m - 2)
            out[m] = -(uw + vs)
        return out

    def _build_A_k(M: np.ndarray, k: int) -> np.ndarray:
        """Matrix A_k such that d(h_k)/dtau = -A_k h_k + source for symmetric rank-k tensor."""
        A = np.zeros((k + 1, k + 1), dtype=np.float64)
        for m in range(k + 1):
            if m < k:
                A[m, m] += (k - m) * M[0, 0]
                A[m, m + 1] += (k - m) * M[0, 1]
            if m > 0:
                A[m, m - 1] += m * M[1, 0]
                A[m, m] += m * M[1, 1]
        return A

    # Start from equilibrium at taus[0]
    y_cur = _pack_sym(H2_tab[0], H3_tab[0], H4_tab[0])
    h2_c, h3_c, h4_c = y_cur[:3].copy(), y_cur[3:7].copy(), y_cur[7:12].copy()
    n_seg = len(taus) - 1
    for i in range(n_seg):
        dt = float(taus[i + 1] - taus[i])
        if dt <= 0.0:
            continue
        # Midpoint parameters (exact linear avg on node i -> i+1; smooth for cubic too!)
        Gam = 0.5 * (G_tab[i] + G_tab[i + 1])
        K2 = 0.5 * (K2_tab[i] + K2_tab[i + 1])
        K3 = 0.5 * (K3_tab[i] + K3_tab[i + 1])
        K4 = 0.5 * (K4_tab[i] + K4_tab[i + 1])
        g00, g01, g11 = Gam[0, 0], Gam[0, 1], Gam[1, 1]
        k3_000, k3_001, k3_011, k3_111 = K3[0,0,0], K3[0,0,1], K3[0,1,1], K3[1,1,1]
        L_a = (
            (g00*k3_000 + g01*k3_001, g00*k3_001 + g01*k3_011, g00*k3_011 + g01*k3_111),
            (g01*k3_000 + g11*k3_001, g01*k3_001 + g11*k3_011, g01*k3_011 + g11*k3_111),
        )
        k4_0, k4_1, k4_2, k4_3, k4_4 = K4[0,0,0,0], K4[0,0,0,1], K4[0,0,1,1], K4[0,1,1,1], K4[1,1,1,1]
        Q_a = (
            (g00*k4_0 + g01*k4_1, g00*k4_1 + g01*k4_2, g00*k4_2 + g01*k4_3, g00*k4_3 + g01*k4_4),
            (g01*k4_0 + g11*k4_1, g01*k4_1 + g11*k4_2, g01*k4_2 + g11*k4_3, g01*k4_3 + g11*k4_4),
        )
        s2_vec = np.array([2.0 * g00, 2.0 * g01, 2.0 * g11])
        if mode == "isotropic":
            # Exact integrating-factor exponential-Euler / ETDRK2 step (handles gm*dt >> 1 exactly!)
            # Using right-endpoint eq when gm*dt > 1 (or ETDRK2 linear interpolation of S(tau) on [i, i+1]!)
            # Check: for dy/dt = -a (y - y_eq(t)) with y_eq(t) linear from y0 to y1 on [0, dt]:
            #   y(dt) = e^{-a dt} y(0) + (1 - e^{-a dt}) y1 - ((1 - e^{-a dt})/(a dt) - e^{-a dt}) (y1 - y0)!
            #   At a*dt -> inf: y(dt) -> y1 EXACTLY (zero half-step lag!).
            #   At a*dt -> 0  : y(dt) -> y(0) + a*dt*(0.5*(y0+y1) - y(0)) (exact 2nd-order!).
            def _phi_weights(a: float, h_: float):
                x = a * h_
                em = math.exp(-x)
                if abs(x) < 1e-5:
                    phi1 = 1.0 - 0.5 * x + x * x / 6.0
                    phi2 = 0.5 - x / 6.0 + x * x / 24.0
                else:
                    phi1 = -math.expm1(-x) / x
                    phi2 = (phi1 - em) / x
                return em, (1.0 - em) - phi2, phi2  # w_y0 = phi2, w_y1 = (1-em)-phi2 -> check sum = 1 - em!
            # Wait: check algebra!
            #   int_0^h e^{-a(h-s)} a [y0 + (s/h)(y1-y0)] ds
            #   = y0 (1 - em) + (y1 - y0) * [(1 - (1-em)/(a h)) / ... ]
            # Let u = s/h: x int_0^1 e^{-x(1-u)} [y0 + u (y1-y0)] du
            #   = y0 (1 - em) + (y1 - y0) * [1 - phi1]
            #   = phi1_err * y0 + (1 - phi1) * y1 where (1 - em) - (1 - phi1) = phi1 - em!
            # Check x->inf: phi1->0, em->0 => w0 = 0, w1 = 1 -> y(dt) = y1 EXACTLY!
            # Check x->0  : phi1 = 1 - x/2, 1-em = x => w0 = x/2, w1 = x/2 -> 2nd-order trapezoidal!
            # Let's return (em, w0, w1) with w0 = phi1 - em, w1 = 1.0 - phi1!
            def _lin_weights(a: float, h_: float):
                x = a * h_
                if abs(x) < 1e-5:
                    em = 1.0 - x + 0.5 * x * x - x**3 / 6.0
                    phi1 = 1.0 - 0.5 * x + x * x / 6.0 - x**3 / 24.0
                else:
                    em = math.exp(-x)
                    phi1 = -math.expm1(-x) / x
                return em, phi1 - em, 1.0 - phi1

            tr0, tr1 = tau_rel_tab[i], tau_rel_tab[i + 1]
            gm = 2.0 / (tr0 + tr1)
            # Endpoint equilibrium sources (so fast limit hits H_tab[-1] to machine precision!)
            # Reuse precomputed K3_tab, K4_tab directly (zero redundant compute_K_eff_and_K!)
            def _LQ(idx_n: int):
                Gn = H2_tab[idx_n] * gm
                K3n, K4n = K3_tab[idx_n], K4_tab[idx_n]
                g00n, g01n, g11n = Gn[0,0], Gn[0,1], Gn[1,1]
                Ln = (
                    (g00n*K3n[0,0,0]+g01n*K3n[0,0,1], g00n*K3n[0,0,1]+g01n*K3n[0,1,1], g00n*K3n[0,1,1]+g01n*K3n[1,1,1]),
                    (g01n*K3n[0,0,0]+g11n*K3n[0,0,1], g01n*K3n[0,0,1]+g11n*K3n[0,1,1], g01n*K3n[0,1,1]+g11n*K3n[1,1,1]),
                )
                Qn = (
                    (g00n*K4n[0,0,0,0]+g01n*K4n[0,0,0,1], g00n*K4n[0,0,0,1]+g01n*K4n[0,0,1,1], g00n*K4n[0,0,1,1]+g01n*K4n[0,1,1,1], g00n*K4n[0,1,1,1]+g01n*K4n[1,1,1,1]),
                    (g01n*K4n[0,0,0,0]+g11n*K4n[0,0,0,1], g01n*K4n[0,0,0,1]+g11n*K4n[0,0,1,1], g01n*K4n[0,0,1,1]+g11n*K4n[0,1,1,1], g01n*K4n[0,1,1,1]+g11n*K4n[1,1,1,1]),
                )
                return Ln, Qn

            L0, Q0 = _LQ(i)
            L1, Q1 = _LQ(i + 1)
            h2_0 = np.array([H2_tab[i, 0, 0], H2_tab[i, 0, 1], H2_tab[i, 1, 1]])
            h2_1 = np.array([H2_tab[i + 1, 0, 0], H2_tab[i + 1, 0, 1], H2_tab[i + 1, 1, 1]])
            # Exact ETDRK2 for linear-in-t eq source!
            em2, w2_0, w2_1 = _lin_weights(2.0 * gm, dt)
            h2_new = em2 * h2_c + w2_0 * h2_0 + w2_1 * h2_1
            # For H3: S3(t) linearly interpolated from S3(h2_c, L0, Q0) to S3(h2_new, L1, Q1)
            s3_0 = _source_3(h2_c, L0)
            s3_1 = _source_3(h2_new, L1)
            em3, w3_0, w3_1 = _lin_weights(3.0 * gm, dt)
            h3_new = em3 * h3_c + (w3_0 * s3_0 + w3_1 * s3_1) / (3.0 * gm)
            # For H4: S4(t) linearly interpolated from S4(h2_c, h3_c, L0, Q0) to S4(h2_new, h3_new, L1, Q1)
            s4_0 = _source_4(h2_c, h3_c, L0, Q0)
            s4_1 = _source_4(h2_new, h3_new, L1, Q1)
            em4, w4_0, w4_1 = _lin_weights(4.0 * gm, dt)
            h4_new = em4 * h4_c + (w4_0 * s4_0 + w4_1 * s4_1) / (4.0 * gm)
            h2_c, h3_c, h4_c = h2_new, h3_new, h4_new
        else:
            # hydro_mp: exact Crank-Nicolson using symmetric linear operators A_2, A_3, A_4!
            M = Gam @ K2
            A2 = _build_A_k(M, 2)
            A3 = _build_A_k(M, 3)
            A4 = _build_A_k(M, 4)
            # Sub-step gently relative to slow+fast variation (tau_p = 0.2 fm -> unconditionally A-stable CN,
            # use sub-stepping with 2*dt/tau_p check to prevent CN oscillations when dt >> tau_p!)
            nsub = max(1, int(math.ceil(dt / (0.5 * tau_p))))
            h = dt / nsub
            I2, I3, I4 = np.eye(3), np.eye(4), np.eye(5)
            # Use backward-Euler for very stiff fast mode (L-stable, zero ringing!) when h > 0.3*tau_p, else CN!
            L2 = I2 + 0.5 * h * A2
            R2 = I2 - 0.5 * h * A2
            L3 = I3 + 0.5 * h * A3
            R3 = I3 - 0.5 * h * A3
            L4 = I4 + 0.5 * h * A4
            R4 = I4 - 0.5 * h * A4
            for _ in range(nsub):
                h2_new = np.linalg.solve(L2, R2 @ h2_c + h * s2_vec)
                h2_mid = 0.5 * (h2_c + h2_new)
                s3m = _source_3(h2_mid, L_a)
                h3_new = np.linalg.solve(L3, R3 @ h3_c + h * s3m)
                h3_mid = 0.5 * (h3_c + h3_new)
                s4m = _source_4(h2_mid, h3_mid, L_a, Q_a)
                h4_new = np.linalg.solve(L4, R4 @ h4_c + h * s4m)
                h2_c, h3_c, h4_c = h2_new, h3_new, h4_new

    y_fin = np.concatenate([h2_c, h3_c, h4_c])
    H2s_f, H3s_f, H4s_f = _unpack_sym(y_fin)
    sol_nfev = n_seg
    Sinv = np.diag([rescale_e, 1.0])
    H2_f = Sinv @ H2s_f @ Sinv
    H3_f = np.einsum("ia,jb,kc,abc->ijk", Sinv, Sinv, Sinv, H3s_f)
    H4_f = np.einsum("ia,jb,kc,ld,abcd->ijkl", Sinv, Sinv, Sinv, Sinv, H4s_f)

    if evolve_total:
        hr_f = fhrg.cumulants(mus[-1], Ts[-1])
        H2_f = H2_f - hr_f["H2"]
        H3_f = H3_f - hr_f["H3"]
        H4_f = H4_f - hr_f["H4"]

    diag = {
        "xi_max": float(xi_tab.max()),
        "xi_f": float(xi_tab[-1]),
        "tau_rel_max": float(tau_rel_tab.max()),
        "tau_rel_f": float(tau_rel_tab[-1]),
        "tau_f": float(taus[-1]),
        "tau_i": float(taus[0]),
        "T_max_xi": float(Ts[np.argmax(xi_tab)]),
        "mu_max_xi": float(mus[np.argmax(xi_tab)]),
        "nfev": int(sol_nfev),
    }
    return H2_f, H3_f, H4_f, diag


# ---------------------------------------------------------------------------
# Model II: 1+1D Conserved-Mode Momentum-Resolved Model H Hierarchy
#   Exact Gamma_H(0) = 0 conservation + Kawasaki K(Q*xi) + LGW fixed point
#   + STAR-like rapidity-window acceptance integral Delta_eta!
# ---------------------------------------------------------------------------
def kawasaki_K(x: np.ndarray) -> np.ndarray:
    """Kawasaki function K(x) = (3/4)[1 + x^2 + (x^3 - 1/x) arctan(x)], exact limit x^2 as x->0."""
    x = np.asarray(x, dtype=np.float64)
    out = np.empty_like(x)
    small = np.abs(x) < 1e-2
    xs = x[small]
    # Exact Taylor expansion: K(x) = x^2 * (1 + (3/5) x^2 - (1/7) x^4 + (1/15) x^6 - ...)
    out[small] = xs**2 * (1.0 + 0.6 * xs**2 - (1.0 / 7.0) * xs**4 + (1.0 / 15.0) * xs**6)
    xl = x[~small]
    out[~small] = 0.75 * (1.0 + xl**2 + (xl**3 - 1.0 / xl) * np.arctan(xl))
    return out


def _sinc_window(k: np.ndarray, deta: float) -> np.ndarray:
    """W(k) = sin(k*deta/2) / (k*deta/2)."""
    u = 0.5 * k * deta
    out = np.ones_like(u, dtype=np.float64)
    nz = np.abs(u) > 1e-12
    out[nz] = np.sin(u[nz]) / u[nz]
    return out


def _interp_1d_sym(k_grid: np.ndarray, arr: np.ndarray, k_query: np.ndarray) -> np.ndarray:
    """Interpolate symmetric even function arr(|k|) defined on k_grid >= 0; clamp outside to eq/edge."""
    aq = np.abs(k_query)
    return np.interp(aq, k_grid, arr, left=arr[0], right=arr[-1])


def evolve_model_II_conserved(
    traj: Dict, mp: ie.MappingParams, fhrg: FastHRG,
    D0_fm: float = 1.0, xi_0: float = 0.5, deta: float = 1.0,
    n_k: int = 13, k_max: float = 12.0, n_steps: int = 80,
    sing_mode: str = "cp_lin", oz_factor: bool = True,
    mode_type: str = "model_H", include_k_window_eq: bool = False,
    bjorken_dilution: bool = True, custom_scalar_eq=None,
) -> Dict:
    """Evolve conserved-mode scalar critical cumulants C_2(k1), C_3(k1,k2), C_4(k1,k2,k3)
    in Bjorken rapidity wavenumber k_eta with Q(tau) = k_eta / tau.

    Bjorken expansion dilution (`bjorken_dilution=True`, default):
      In 1+1D Bjorken flow (dV = A_perp * tau * d_eta), the conserved charge per unit
      rapidity is proportional to tau * delta_psi. Rescaling to the freeze-out-normalized
      conserved field psi_tilde(tau, eta) = (tau / tau_f) * delta_psi(tau, eta) gives
      exact local-equilibrium cumulants
        c_k_tilde^{eq}(tau) = (tau / tau_f) * c_k^{eq}(T(tau), mu(tau))   (k = 2, 3, 4)
      and rescaled LGW couplings K_k_tilde = (tau_f / tau)^{k-1} K_k, while keeping the
      redshifted Kawasaki relaxation rate Gamma_H(Q) = (D_0 xi_0 / xi^3) K(Q xi) unchanged.
      At freeze-out (tau = tau_f), psi_tilde coincides with delta_psi so C_k(tau_f) directly
      yields per-volume freeze-out cumulants. An ideal Boltzmann gas on its own isentrope
      (c_k^{eq} ~ 1/tau) therefore has c_k_tilde^{eq}(tau) = const and stays at R_{2,3,4} = 1.

    Exact conservation: Gamma(k=0) = 0 at all times, so the global mode stays pinned at its
    initial conserved-per-rapidity value C_k(0) = c_k_tilde^{eq}(tau_i) while finite-k modes
    evolve toward the LGW equilibrium.
    """
    taus = traj["tau"]
    Ts = traj["T"]
    mus = traj["mu"]

    # Choose symmetric uniform grid k in [-k_max, k_max] with odd n_k so k=0 is exact node
    # Wait: for fast exact 2/3/4-pt integrals, use Gauss-Legendre on [-k_max, k_max] + explicit k=0?
    # Even simpler and super accurate for smooth sinc-weighted functions: uniform midpoint/trapezoid grid
    # (periodic-like decay of W(k)!) with dk = 2*k_max/(n_k-1) and k=0 explicitly included.
    # For C_2(k) and C_3(k1,k2) and C_4(k1,k2,k3), note we evolve C_2(k) on a fine 1D grid (121 pts),
    # C_3(k1,k2) on (21x21), and C_4(k1,k2,k3) on a compact quadrature grid (n_k^3), interpolating C_2, C_3!
    # Check: if n_k = 13, 13^3 = 2197 points — RK4 with 80 steps takes ~0.08 s!
    # Wait: to integrate W(k) accurately up to k_max=12 (deta=1 => k_max*deta/2 = 6, ~2 lobes of sinc),
    # we also run convergence at (n_k=17, k_max=18) and (n_k=21, k_max=24) in the convergence table!
    k1d = np.linspace(-k_max, k_max, n_k)
    dk = k1d[1] - k1d[0]
    w1d = np.full(n_k, dk)
    w1d[0] *= 0.5
    w1d[-1] *= 0.5
    Wk = _sinc_window(k1d, deta)
    # 1D grid for C_2(k): fine, covers up to 4*k_max so Q_1+Q_2+Q_3 never extrapolates badly!
    k2_abs = np.linspace(0.0, 4.0 * k_max, 241)

    # Precompute trajectory equilibrium quantities (scalarized along the critical direction!)
    # Use the exact dominant critical direction h_hat(tau_f) at freeze-out, projecting
    # dH2, dH3, dH4 onto the single critical scalar psi = u . (delta_eps/R, delta_n)!
    Tf, muf = Ts[-1], mus[-1]
    sg_f = cp_linear_singular_cumulants(muf, Tf, mp) if sing_mode == "cp_lin" else ie.singular_cumulants(muf, Tf, mp, use_beta_c=False)
    # Normalize eps by 1000 so eigenvalues are O(1)
    S = np.diag([1e-3, 1.0])
    H2s_f = S @ sg_f["dH2"] @ S
    evals, evecs = np.linalg.eigh(H2s_f)
    u_crit = evecs[:, -1]  # unit eigenvector of largest critical variance!

    # Scalar equilibrium moments along u_crit at each trajectory node
    # (in units of H2_s(tau_f) so h2_eq ~ O(1), well-conditioned!)
    if custom_scalar_eq is not None:
        scalar_eq = custom_scalar_eq
    else:
        def scalar_eq(T: float, mu: float):
            sg = cached_sg(mu, T, mp, sing_mode)
            h2s = S @ sg["dH2"] @ S
            h3s = np.einsum("ia,jb,kc,abc->ijk", S, S, S, sg["dH3"])
            h4s = np.einsum("ia,jb,kc,ld,abcd->ijkl", S, S, S, S, sg["dH4"])
            c2 = float(u_crit @ h2s @ u_crit)
            c3 = float(np.einsum("abc,a,b,c->", h3s, u_crit, u_crit, u_crit))
            c4 = float(np.einsum("abcd,a,b,c,d->", h4s, u_crit, u_crit, u_crit, u_crit))
            xi_crit = xi_0 * math.sqrt(sg["xi_sq_norm"])
            xi = math.sqrt(xi_crit * xi_crit + xi_0 * xi_0)
            return c2, c3, c4, xi

    c2_eq_f, c3_eq_f, c4_eq_f, xi_f = scalar_eq(Tf, muf)
    # Scale field by sqrt(c2_eq_f) so c2_eq_f -> 1!
    sc = math.sqrt(c2_eq_f)
    tau_f_val = float(taus[-1])
    def scalar_norm_eq(tau: float):
        T = float(np.interp(tau, taus, Ts))
        mu = float(np.interp(tau, taus, mus))
        c2, c3, c4, xi = scalar_eq(T, mu)
        dil = (tau / tau_f_val) if bjorken_dilution else 1.0
        c2n = max(dil * c2 / (sc ** 2), 1e-6)
        c3n = dil * c3 / (sc ** 3)
        c4n = dil * c4 / (sc ** 4)
        # LGW vertices:
        K2 = 1.0 / c2n
        K3 = -c3n / (c2n ** 3)
        K4 = -c4n / (c2n ** 4) + 3.0 * (c3n ** 2) / (c2n ** 5)
        return c2n, c3n, c4n, K2, K3, K4, xi

    def gamma_rate(k_arr: np.ndarray, tau: float, xi: float) -> np.ndarray:
        Q = np.abs(k_arr) / tau  # fm^-1 (since k_eta is dimensionless, tau is in fm!)
        if mode_type == "model_H":
            # 2204.00639 Eq. (5) is the 2-pt correlator rate = 2 * mode rate!
            # So mode rate is (D0 * xi_0 / xi^3) * K(Q * xi).
            return (D0_fm * xi_0 / (xi ** 3)) * kawasaki_K(Q * xi)
        elif mode_type == "model_B":
            # Pure diffusive without Kawasaki enhancement: Gamma(Q) = D0*(xi_0/xi)*Q^2*(1+(Q*xi)^2)
            return D0_fm * (xi_0 / xi) * (Q ** 2) * (1.0 + (Q * xi) ** 2)
        elif mode_type == "model_A":
            # Non-conserved comparison: Gamma(Q) = (D0*xi_0/xi^3)*(1 + (Q*xi)^2) (nonzero at Q=0!)
            return (D0_fm * xi_0 / (xi ** 3)) * (1.0 + (Q * xi) ** 2)
        else:
            raise ValueError(mode_type)

    def oz_fac(k_arr: np.ndarray, tau: float, xi: float) -> np.ndarray:
        if not oz_factor:
            return np.ones_like(k_arr, dtype=np.float64)
        Q = np.abs(k_arr) / tau
        return 1.0 / (1.0 + (Q * xi) ** 2)

    # Initial condition at tau_i: equilibrium at tau_i (small far from CP!)
    # For pure conservation check, also verify k=0 stays pinned at C_k(tau_i)
    c2_i, c3_i, c4_i, K2_i, K3_i, K4_i, xi_i = scalar_norm_eq(taus[0])
    C2_1d = c2_i * oz_fac(k2_abs, taus[0], xi_i)

    # Build 2D grid (k1, k2) and 3D grid (k1, k2, k3)
    K1_2, K2_2 = np.meshgrid(k1d, k1d, indexing="ij")
    K3_2 = -(K1_2 + K2_2)
    C3_2d = c3_i * oz_fac(K1_2, taus[0], xi_i) * oz_fac(K2_2, taus[0], xi_i) * oz_fac(K3_2, taus[0], xi_i)

    K1_3, K2_3, K3_3 = np.meshgrid(k1d, k1d, k1d, indexing="ij")
    K4_3 = -(K1_3 + K2_3 + K3_3)
    K12_3 = K1_3 + K2_3
    K13_3 = K1_3 + K3_3
    K14_3 = -(K2_3 + K3_3)
    o1 = oz_fac(K1_3, taus[0], xi_i)
    o2 = oz_fac(K2_3, taus[0], xi_i)
    o3 = oz_fac(K3_3, taus[0], xi_i)
    o4 = oz_fac(K4_3, taus[0], xi_i)
    o12 = oz_fac(K12_3, taus[0], xi_i)
    o13 = oz_fac(K13_3, taus[0], xi_i)
    o14 = oz_fac(K14_3, taus[0], xi_i)
    C4_3d = (-K4_i + (K3_i ** 2) * c2_i * (o12 + o13 + o14)) * (c2_i ** 4) * o1 * o2 * o3 * o4

    # Helper: exact symmetric 2D bilinear interpolation of C3(ka, kb) on [-k_max, k_max]^2
    def interp_C3(C3_arr: np.ndarray, ka: np.ndarray, kb: np.ndarray) -> np.ndarray:
        # Exploit full S_3 permutation symmetry of C_3(ka, kb, -ka-kb): select the two
        # arguments with smallest |.| to minimize out-of-range queries cleanly.
        kc = -(ka + kb)
        ks = np.stack([ka, kb, kc], axis=0)
        order = np.argsort(np.abs(ks), axis=0)
        u = np.take_along_axis(ks, order[0:1], axis=0)[0]
        v = np.take_along_axis(ks, order[1:2], axis=0)[0]
        fa = np.clip((u + k_max) / dk, 0.0, n_k - 1.0 - 1e-12)
        fb = np.clip((v + k_max) / dk, 0.0, n_k - 1.0 - 1e-12)
        ia = fa.astype(np.int32)
        ib = fb.astype(np.int32)
        ta = fa - ia
        tb = fb - ib
        return (
            (1.0 - ta) * (1.0 - tb) * C3_arr[ia, ib]
            + ta * (1.0 - tb) * C3_arr[ia + 1, ib]
            + (1.0 - ta) * tb * C3_arr[ia, ib + 1]
            + ta * tb * C3_arr[ia + 1, ib + 1]
        )

    # Time-stepping with RK2/RK4 (explicit check: since Gamma can be large at large k*xi,
    # use exact exponential-integrator / integrating-factor Euler/RK2 for stiff linear damping!)
    # For dC/dtau = -g_sum(tau) * C + S(tau), exact step for constant g_sum & S is:
    #   C_{n+1} = e^{-g*dt} C_n + ((1 - e^{-g*dt})/g) * S   (unconditionally stable for ALL k & dt!!)
    def exp_factor(g: np.ndarray, dt: float) -> np.ndarray:
        # (1 - exp(-g dt)) / g, safe at g=0!
        x = g * dt
        out = np.empty_like(g)
        sm = np.abs(x) < 1e-6
        xs = x[sm]
        out[sm] = dt * (1.0 - 0.5 * xs + xs * xs / 6.0)
        out[~sm] = -np.expm1(-x[~sm]) / g[~sm]
        return out

    tau_grid = np.linspace(taus[0], taus[-1], n_steps + 1)
    for it in range(n_steps):
        t0_s, t1_s = tau_grid[it], tau_grid[it + 1]
        dt = t1_s - t0_s
        tm = 0.5 * (t0_s + t1_s)
        c2m, c3m, c4m, K2m, K3m, K4m, xim = scalar_norm_eq(tm)

        # 1. C2(k) exact midpoint exponential step
        g2 = 2.0 * gamma_rate(k2_abs, tm, xim)
        c2eq_1d = c2m * oz_fac(k2_abs, tm, xim)
        C2_mid = np.exp(-0.5 * g2 * dt) * C2_1d + exp_factor(g2, 0.5 * dt) * (g2 * c2eq_1d)
        C2_new = np.exp(-g2 * dt) * C2_1d + exp_factor(g2, dt) * (g2 * c2eq_1d)

        # 2. C3(k1, k2) midpoint exponential step
        gm1_2 = gamma_rate(K1_2, tm, xim)
        gm2_2 = gamma_rate(K2_2, tm, xim)
        gm3_2 = gamma_rate(K3_2, tm, xim)
        gs_3 = gm1_2 + gm2_2 + gm3_2
        Lam1_2 = gm1_2 * c2m * oz_fac(K1_2, tm, xim)
        Lam2_2 = gm2_2 * c2m * oz_fac(K2_2, tm, xim)
        Lam3_2 = gm3_2 * c2m * oz_fac(K3_2, tm, xim)
        c2_k1 = _interp_1d_sym(k2_abs, C2_mid, K1_2)
        c2_k2 = _interp_1d_sym(k2_abs, C2_mid, K2_2)
        c2_k3 = _interp_1d_sym(k2_abs, C2_mid, K3_2)
        S3 = -K3m * (Lam1_2 * c2_k2 * c2_k3 + Lam2_2 * c2_k1 * c2_k3 + Lam3_2 * c2_k1 * c2_k2)
        C3_mid = np.exp(-0.5 * gs_3 * dt) * C3_2d + exp_factor(gs_3, 0.5 * dt) * S3
        C3_new = np.exp(-gs_3 * dt) * C3_2d + exp_factor(gs_3, dt) * S3

        # 3. C4(k1, k2, k3) midpoint exponential step
        gm1 = gamma_rate(K1_3, tm, xim)
        gm2 = gamma_rate(K2_3, tm, xim)
        gm3 = gamma_rate(K3_3, tm, xim)
        gm4 = gamma_rate(K4_3, tm, xim)
        gs_4 = gm1 + gm2 + gm3 + gm4
        L1 = gm1 * c2m * oz_fac(K1_3, tm, xim)
        L2 = gm2 * c2m * oz_fac(K2_3, tm, xim)
        L3 = gm3 * c2m * oz_fac(K3_3, tm, xim)
        L4 = gm4 * c2m * oz_fac(K4_3, tm, xim)
        v1 = _interp_1d_sym(k2_abs, C2_mid, K1_3)
        v2 = _interp_1d_sym(k2_abs, C2_mid, K2_3)
        v3 = _interp_1d_sym(k2_abs, C2_mid, K3_3)
        v4 = _interp_1d_sym(k2_abs, C2_mid, K4_3)
        # 6 unique 3-pt values: C3(a, b) with remaining pair summed to -a-b
        c3_23 = interp_C3(C3_mid, K2_3, K3_3)
        c3_24 = interp_C3(C3_mid, K2_3, K4_3)
        c3_34 = interp_C3(C3_mid, K3_3, K4_3)
        c3_13 = interp_C3(C3_mid, K1_3, K3_3)
        c3_14 = interp_C3(C3_mid, K1_3, K4_3)
        c3_12 = interp_C3(C3_mid, K1_3, K2_3)
        b1 = K3m * (v2 * c3_34 + v3 * c3_24 + v4 * c3_23) + K4m * v2 * v3 * v4
        b2 = K3m * (v1 * c3_34 + v3 * c3_14 + v4 * c3_13) + K4m * v1 * v3 * v4
        b3 = K3m * (v1 * c3_24 + v2 * c3_14 + v4 * c3_12) + K4m * v1 * v2 * v4
        b4 = K3m * (v1 * c3_23 + v2 * c3_13 + v3 * c3_12) + K4m * v1 * v2 * v3
        S4 = -(L1 * b1 + L2 * b2 + L3 * b3 + L4 * b4)
        C4_new = np.exp(-gs_4 * dt) * C4_3d + exp_factor(gs_4, dt) * S4

        C2_1d, C3_2d, C4_3d = C2_new, C3_new, C4_new

    # Integrate with exact sinc rapidity window W(k_eta) over Delta_eta!
    # Normalize by exact finite-grid window integral so constant C_k = 1 gives EXACTLY 1.0!
    # (Also report raw continuous integral for convergence check!)
    tf = taus[-1]
    c2f, c3f, c4f, K2f, K3f, K4f, xif = scalar_norm_eq(tf)
    Wk1 = Wk
    # 2-pt: int (dk/2pi) deta |W(k)|^2 C_2(k)
    c2_on_k = _interp_1d_sym(k2_abs, C2_1d, k1d)
    wt2 = w1d * (deta / (2.0 * math.pi)) * (Wk1 ** 2)
    # Continuous integral on finer grid for C_2, normalized by exact finite-grid weight sum:
    wt2_sum = float(np.sum(wt2))
    dk_fine = 0.05
    kf = np.arange(-200.0, 200.0 + 0.5 * dk_fine, dk_fine)
    Wf = _sinc_window(kf, deta)
    c2_fine = _interp_1d_sym(k2_abs, C2_1d, kf)
    R2_raw = float(np.sum(c2_fine * (Wf ** 2)) / np.sum(Wf ** 2))
    R2_grid = float(np.sum(wt2 * c2_on_k) / wt2_sum)
    # 3-pt:
    W_3 = Wk1[:, None] * Wk1[None, :] * _sinc_window(K3_2, deta)
    wt3 = (w1d[:, None] * w1d[None, :]) * (deta / (2.0 * math.pi) ** 2) * W_3
    I3_norm = float(np.sum(wt3))
    H3_eff_raw = float(np.sum(wt3 * C3_2d))
    R3 = H3_eff_raw / (I3_norm * c3f) if abs(c3f) > 1e-30 else 1.0
    # 4-pt:
    W_4 = Wk1[:, None, None] * Wk1[None, :, None] * Wk1[None, None, :] * _sinc_window(K4_3, deta)
    wt4 = (w1d[:, None, None] * w1d[None, :, None] * w1d[None, None, :]) * (deta / (2.0 * math.pi) ** 3) * W_4
    I4_norm = float(np.sum(wt4))
    H4_eff_raw = float(np.sum(wt4 * C4_3d))
    R4 = H4_eff_raw / (I4_norm * c4f) if abs(c4f) > 1e-30 else 1.0

    # Also compute R2, R3, R4 relative to the OZ equilibrium on the SAME grid (to isolate pure noneq!)
    if include_k_window_eq:
        c2eq_k = oz_fac(k1d, tf, xif)
        R2 = float(np.sum(wt2 * c2_on_k) / np.sum(wt2 * c2eq_k))
        o1_2, o2_2, o3_2 = oz_fac(K1_2, tf, xif), oz_fac(K2_2, tf, xif), oz_fac(K3_2, tf, xif)
        R3 = float(np.sum(wt3 * C3_2d) / np.sum(wt3 * c3f * o1_2 * o2_2 * o3_2))
        o1, o2, o3, o4 = oz_fac(K1_3, tf, xif), oz_fac(K2_3, tf, xif), oz_fac(K3_3, tf, xif), oz_fac(K4_3, tf, xif)
        o12, o13, o14 = oz_fac(K12_3, tf, xif), oz_fac(K13_3, tf, xif), oz_fac(K14_3, tf, xif)
        C4eq_f = (-K4f + (K3f ** 2) * c2f * (o12 + o13 + o14)) * (c2f ** 4) * o1 * o2 * o3 * o4
        R4 = float(np.sum(wt4 * C4_3d) / np.sum(wt4 * C4eq_f))
    else:
        R2 = R2_raw

    # Check exact k=0 conservation (index n_k//2)
    mid = n_k // 2
    cons_err = max(abs(C2_1d[0] - c2_i), abs(C3_2d[mid, mid] - c3_i), abs(C4_3d[mid, mid, mid] - c4_i))

    # Pole-free exact additive reconstruction along dual critical direction v_dual = S^{-1} u_crit!
    # Satisfies: v_dual . (S u_crit) = ||u_crit||^2 = 1 identically, exact EQ when H_k_eff = c_k_eq,
    # and ZERO division by c3f or c4f at zero crossings (mu ~ 307, 504 MeV)!
    Sinv = np.diag([1e3, 1.0])
    v_dual = Sinv @ u_crit
    H3_eff_norm = H3_eff_raw / I3_norm
    H4_eff_norm = H4_eff_raw / I4_norm
    H2_eff = sg_f["dH2"] + (R2 - 1.0) * c2_eq_f * np.outer(v_dual, v_dual)
    H3_eff = sg_f["dH3"] + (H3_eff_norm - c3f) * (sc ** 3) * np.einsum("a,b,c->abc", v_dual, v_dual, v_dual)
    H4_eff = sg_f["dH4"] + (H4_eff_norm - c4f) * (sc ** 4) * np.einsum("a,b,c,d->abcd", v_dual, v_dual, v_dual, v_dual)
    R3_safe = (H3_eff_norm / c3f) if abs(c3f) > 1e-4 else None
    R4_safe = (H4_eff_norm / c4f) if abs(c4f) > 1e-5 else None

    return {
        "dH2": H2_eff, "dH3": H3_eff, "dH4": H4_eff,
        "R2": R2, "R2_grid": R2_grid, "R3": R3, "R4": R4,
        "R3_safe": R3_safe, "R4_safe": R4_safe,
        "I3_norm": I3_norm, "I4_norm": I4_norm,
        "cons_err_k0": float(cons_err),
        "c2f": c2f, "c3f": c3f, "c4f": c4f,
        "H3_eff_norm": H3_eff_norm,
        "H4_eff_norm": H4_eff_norm,
        "xi_f": xif,
    }


def decomp_eq32c(dH2: np.ndarray, dH3: np.ndarray, dH4: np.ndarray, hr: Dict) -> Dict:
    """Term-by-term decomposition of exact Eq. (32c) projected onto direct protons (Eq. 45)."""
    H2_inv, Hb3, Hb4, P_p, n_p = hr["H2_inv"], hr["H3"], hr["H4"], hr["P_p"], hr["n_p"]
    Hb_1_2 = np.einsum("de,ebc->dbc", H2_inv, Hb3)
    Hb_1_3 = np.einsum("fe,ebcd->fbcd", H2_inv, Hb4)
    Hhat2 = dH2.copy()
    Hhat3 = sym3(dH3 - 3.0 * np.einsum("ad,dbc->abc", Hhat2, Hb_1_2))
    t0 = dH4
    t1 = -6.0 * np.einsum("abf,fcd->abcd", Hhat3, Hb_1_2)
    t2 = -4.0 * np.einsum("af,fbcd->abcd", Hhat2, Hb_1_3)
    t3 = -3.0 * np.einsum("ef,eab,fcd->abcd", Hhat2, Hb_1_2, Hb_1_2)

    def proj(T):
        return float(np.einsum("abcd,a,b,c,d->", sym4(T), P_p, P_p, P_p, P_p) / n_p)

    p0, p1, p2, p3 = proj(t0), proj(t1), proj(t2), proj(t3)
    return {
        "w4p": p0 + p1 + p2 + p3,
        "bare_dH4": p0,
        "term_m6_Hhat3_Hb3": p1,
        "term_m4_dH2_Hb4": p2,
        "term_m3_dH2_Hb3sq": p3,
    }


def run_model_II_ideal_gas_checks(
    fhrg: FastHRG, mp: ie.MappingParams, mu_f: float = 475.0, dTf: float = 4.0,
    D0_fm: float = 1.0, deta: float = 1.0, n_k: int = 13, k_max: float = 12.0, n_steps: int = 45,
) -> Dict:
    """Verify Bjorken expansion dilution in Model II on ideal-gas baselines at mu_B = mu_f:
      1. 433-species Boltzmann HRG baryon density n_B on its own isentrope (with critical xi(tau)
         and constant xi=0.5 fm), comparing bjorken_dilution=False vs True.
      2. Exact scale-invariant Bjorken ideal gas c_k(tau) = (tau_f/tau)*c_k(tau_f) (exact
         single-species Boltzmann gas on its isentrope, where tau*n(tau)=const), giving R_{2,3,4}=1
         to machine precision when bjorken_dilution=True.
    """
    Tf = ie.T_crossover(mu_f, mp) - dTf
    traj = build_trajectory(mu_f, Tf, mp, fhrg, traj_type="hrg_isentrope", n_pts=60)
    taus, Ts = traj["tau"], traj["T"]
    tau_f = float(taus[-1])

    def _hrg_nB_xi_crit(T: float, mu: float):
        hr = fhrg.cumulants(mu, T)
        sg = cached_sg(mu, T, mp, "cp_lin")
        xi = math.sqrt(0.25 * sg["xi_sq_norm"] + 0.25)
        return float(hr["H2"][1, 1]), float(hr["H3"][1, 1, 1]), float(hr["H4"][1, 1, 1, 1]), xi

    def _hrg_nB_xi_const(T: float, mu: float):
        hr = fhrg.cumulants(mu, T)
        return float(hr["H2"][1, 1]), float(hr["H3"][1, 1, 1]), float(hr["H4"][1, 1, 1, 1]), 0.5

    def _exact_inv_tau(T: float, mu: float):
        tau = float(np.interp(T, Ts[::-1], taus[::-1]))
        fac = tau_f / tau
        return fac, fac, fac, 0.5

    out = {"mu_f": mu_f, "tau_i": float(taus[0]), "tau_f": tau_f}
    for key, fn, dil in [
        ("hrg_nB_no_dilution", _hrg_nB_xi_crit, False),
        ("hrg_nB_with_dilution", _hrg_nB_xi_crit, True),
        ("hrg_nB_const_xi_no_dilution", _hrg_nB_xi_const, False),
        ("hrg_nB_const_xi_with_dilution", _hrg_nB_xi_const, True),
        ("exact_1_over_tau", _exact_inv_tau, True),
        ("exact_1_over_tau_no_dilution", _exact_inv_tau, False),
    ]:
        r = evolve_model_II_conserved(
            traj, mp, fhrg, D0_fm=D0_fm, deta=deta, n_k=n_k, k_max=k_max, n_steps=n_steps,
            oz_factor=False, mode_type="model_H", bjorken_dilution=dil, custom_scalar_eq=fn,
        )
        out[key] = {"R234": [float(r["R2"]), float(r["R3"]), float(r["R4"])], "cons_err_k0": float(r["cons_err_k0"])}
    return out


def evolve_model_II_h_proj(
    traj: Dict, mp: ie.MappingParams, fhrg: FastHRG,
    D0_fm: float = 1.0, xi_0: float = 0.5, deta: float = 1.0,
    n_k: int = 13, k_max: float = 12.0, n_steps: int = 60,
    mode_type: str = "model_H", bjorken_dilution: bool = True,
) -> Dict:
    """Conserved 1+1D Bjorken Model H projected strictly along the pure Ising ordering-field
    direction h_vec = (-h_beta, h_muhat) (evolving G_hh, G_hhh, G_hhhh and leaving only genuine
    subleading r-derivatives in equilibrium, eliminating the crit^3*perp^1 leakage of v_dual).
    """
    Tc, a1, _ = ie.get_cp_geometry(mp)
    a2 = math.radians(mp.alpha2_deg)
    sin12 = math.sin(a1 - a2)
    dh_dT = -math.cos(a1) / (Tc * mp.w * sin12)
    dh_dmu = -math.sin(a1) / (Tc * mp.w * sin12)
    h_vec = np.array([Tc * Tc * dh_dT + mp.mu_c * Tc * dh_dmu, Tc * dh_dmu], dtype=np.float64)

    def _eq_h(T: float, mu: float):
        sg = cached_sg(mu, T, mp, "cp_lin")
        Gj, _, _ = ie.ising_G_jet_rh(sg["r"], sg["h"])
        c2 = -(Tc ** 3) * Gj.deriv(0, 2)
        c3 = -(Tc ** 3) * Gj.deriv(0, 3)
        c4 = -(Tc ** 3) * Gj.deriv(0, 4)
        xi_c = xi_0 * math.sqrt(sg["xi_sq_norm"])
        xi = math.sqrt(xi_c * xi_c + xi_0 * xi_0)
        return float(c2), float(c3), float(c4), float(xi)

    r = evolve_model_II_conserved(
        traj, mp, fhrg, D0_fm=D0_fm, xi_0=xi_0, deta=deta, n_k=n_k, k_max=k_max, n_steps=n_steps,
        sing_mode="cp_lin", oz_factor=False, mode_type=mode_type,
        bjorken_dilution=bjorken_dilution, custom_scalar_eq=_eq_h,
    )
    Tf, muf = float(traj["T"][-1]), float(traj["mu"][-1])
    sg_f = cached_sg(muf, Tf, mp, "cp_lin")
    c2f, _, _, _ = _eq_h(Tf, muf)
    sc = math.sqrt(c2f)
    H2_eff = sg_f["dH2"] + (r["R2"] - 1.0) * c2f * np.outer(h_vec, h_vec)
    H3_eff = sg_f["dH3"] + (r["H3_eff_norm"] - r["c3f"]) * (sc ** 3) * np.einsum("a,b,c->abc", h_vec, h_vec, h_vec)
    H4_eff = sg_f["dH4"] + (r["H4_eff_norm"] - r["c4f"]) * (sc ** 4) * np.einsum("a,b,c,d->abcd", h_vec, h_vec, h_vec, h_vec)
    return {
        "dH2": H2_eff, "dH3": H3_eff, "dH4": H4_eff,
        "R2": r["R2"], "R3": r["R3"], "R4": r["R4"], "cons_err_k0": r["cons_err_k0"],
    }


def evolve_model_II_2d_exact(
    traj: Dict, mp: ie.MappingParams, fhrg: FastHRG,
    D0_fm: float = 1.0, xi_0: float = 0.5, deta: float = 1.0,
    n_k: int = 13, k_max: float = 12.0, n_steps: int = 60,
    sing_mode: str = "cp_lin", mode_type: str = "model_H",
    bjorken_dilution: bool = True, variant: str = "sing", rescale_e: float = 1000.0,
) -> Dict:
    """Exact coordinate-invariant 2D coupled (delta_eps, delta_n) conserved 1+1D Bjorken
    Model H Fourier hierarchy (zero scalar-projection approximation, invariant under rescale_e).

    variant:
      - 'sing': evolve singular cumulants (dH2, dH3, dH4) directly in 2D.
      - 'tot_loc': evolve total (HRG(T,mu) + singular) cumulants in 2D and subtract local HRG
                   at freeze-out (better-conditioned H2, cond ~ 60-85).
    """
    taus, Ts, mus = traj["tau"], traj["T"], traj["mu"]
    tau_f = float(taus[-1])
    S = np.diag([1.0 / rescale_e, 1.0])
    Sinv = np.diag([rescale_e, 1.0])

    k1d = np.linspace(-k_max, k_max, n_k)
    dk = k1d[1] - k1d[0]
    w1d = np.full(n_k, dk); w1d[0] *= 0.5; w1d[-1] *= 0.5
    Wk = _sinc_window(k1d, deta)
    k2_abs = np.linspace(0.0, 4.0 * k_max, 241)
    K1_2, K2_2 = np.meshgrid(k1d, k1d, indexing="ij"); K3_2 = -(K1_2 + K2_2)
    K1_3, K2_3, K3_3 = np.meshgrid(k1d, k1d, k1d, indexing="ij"); K4_3 = -(K1_3 + K2_3 + K3_3)

    def _eq_2d(tau: float):
        T = float(np.interp(tau, taus, Ts))
        mu = float(np.interp(tau, taus, mus))
        sg = cached_sg(mu, T, mp, sing_mode)
        dil = (tau / tau_f) if bjorken_dilution else 1.0
        if variant == "sing":
            h2, h3, h4 = sg["dH2"], sg["dH3"], sg["dH4"]
        elif variant == "tot_loc":
            hr = fhrg.cumulants(mu, T)
            h2, h3, h4 = hr["H2"] + sg["dH2"], hr["H3"] + sg["dH3"], hr["H4"] + sg["dH4"]
        else:
            raise ValueError(variant)
        H2 = dil * (S @ h2 @ S)
        H3 = dil * np.einsum("ia,jb,kc,abc->ijk", S, S, S, h3)
        H4 = dil * np.einsum("ia,jb,kc,ld,abcd->ijkl", S, S, S, S, h4)
        K2, K3, K4 = compute_K_eff_and_K(H2, H3, H4)
        xi_c = xi_0 * math.sqrt(sg["xi_sq_norm"])
        xi = math.sqrt(xi_c * xi_c + xi_0 * xi_0)
        return H2, H3, H4, K2, K3, K4, xi

    def _gamma(k_arr: np.ndarray, tau: float, xi: float) -> np.ndarray:
        Q = np.abs(k_arr) / tau
        if mode_type == "model_H":
            return (D0_fm * xi_0 / (xi ** 3)) * kawasaki_K(Q * xi)
        elif mode_type == "model_A":
            return (D0_fm * xi_0 / (xi ** 3)) * (1.0 + (Q * xi) ** 2)
        raise ValueError(mode_type)

    def _ef(g: np.ndarray, dt: float) -> np.ndarray:
        x = g * dt
        out = np.empty_like(g)
        sm = np.abs(x) < 1e-6
        xs = x[sm]
        out[sm] = dt * (1.0 - 0.5 * xs + xs * xs / 6.0)
        out[~sm] = -np.expm1(-x[~sm]) / g[~sm]
        return out

    def _interp_C2(C2_arr: np.ndarray, k_q: np.ndarray) -> np.ndarray:
        aq = np.abs(k_q)
        out = np.empty(aq.shape + (2, 2), dtype=np.float64)
        for a in (0, 1):
            for b in (0, 1):
                out[..., a, b] = np.interp(aq, k2_abs, C2_arr[:, a, b], left=C2_arr[0, a, b], right=C2_arr[-1, a, b])
        return out

    def _interp_C3(C3_arr: np.ndarray, ka: np.ndarray, kb: np.ndarray) -> np.ndarray:
        kc = -(ka + kb)
        ks = np.stack([ka, kb, kc], axis=0)
        order = np.argsort(np.abs(ks), axis=0)
        u = np.take_along_axis(ks, order[0:1], axis=0)[0]
        v = np.take_along_axis(ks, order[1:2], axis=0)[0]
        fa = np.clip((u + k_max) / dk, 0.0, n_k - 1.0 - 1e-12)
        fb = np.clip((v + k_max) / dk, 0.0, n_k - 1.0 - 1e-12)
        ia, ib = fa.astype(np.int32), fb.astype(np.int32)
        ta = (fa - ia)[..., None, None, None]
        tb = (fb - ib)[..., None, None, None]
        raw = (
            (1.0 - ta) * (1.0 - tb) * C3_arr[ia, ib]
            + ta * (1.0 - tb) * C3_arr[ia + 1, ib]
            + (1.0 - ta) * tb * C3_arr[ia, ib + 1]
            + ta * tb * C3_arr[ia + 1, ib + 1]
        )
        out = np.empty_like(raw)
        p0, p1, p2 = order[0], order[1], order[2]
        for perm in ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)):
            mask = (p0 == perm[0]) & (p1 == perm[1]) & (p2 == perm[2])
            if np.any(mask):
                inv_p = [0, 0, 0]
                for idx_s, val_s in enumerate(perm):
                    inv_p[val_s] = idx_s
                out[mask] = np.transpose(raw[mask], (0, 1 + inv_p[0], 1 + inv_p[1], 1 + inv_p[2]))
        return out

    H2_i, H3_i, H4_i, *_ = _eq_2d(float(taus[0]))
    C2_1d = np.broadcast_to(H2_i, (len(k2_abs), 2, 2)).copy()
    C3_2d = np.broadcast_to(H3_i, (n_k, n_k, 2, 2, 2)).copy()
    C4_3d = np.broadcast_to(H4_i, (n_k, n_k, n_k, 2, 2, 2, 2)).copy()

    tau_grid = np.linspace(float(taus[0]), tau_f, n_steps + 1)
    for it in range(n_steps):
        dt = float(tau_grid[it + 1] - tau_grid[it])
        tm = 0.5 * float(tau_grid[it] + tau_grid[it + 1])
        H2m, H3m, H4m, K2m, K3m, K4m, xim = _eq_2d(tm)
        Lm = np.einsum("ab,bde->ade", H2m, K3m)
        Qm = np.einsum("ab,bdef->adef", H2m, K4m)

        g2 = 2.0 * _gamma(k2_abs, tm, xim)[:, None, None]
        C2_mid = np.exp(-0.5 * g2 * dt) * C2_1d + _ef(g2, 0.5 * dt) * (g2 * H2m)
        C2_new = np.exp(-g2 * dt) * C2_1d + _ef(g2, dt) * (g2 * H2m)

        gm1_2, gm2_2, gm3_2 = [_gamma(K, tm, xim)[..., None, None, None] for K in (K1_2, K2_2, K3_2)]
        gs_3 = gm1_2 + gm2_2 + gm3_2
        v1_2, v2_2, v3_2 = [_interp_C2(C2_mid, K) for K in (K1_2, K2_2, K3_2)]
        S3 = -(
            gm1_2 * np.einsum("apq,...pb,...qc->...abc", Lm, v2_2, v3_2)
            + gm2_2 * np.einsum("bpq,...pa,...qc->...abc", Lm, v1_2, v3_2)
            + gm3_2 * np.einsum("cpq,...pa,...qb->...abc", Lm, v1_2, v2_2)
        )
        C3_mid = np.exp(-0.5 * gs_3 * dt) * C3_2d + _ef(gs_3, 0.5 * dt) * S3
        C3_new = np.exp(-gs_3 * dt) * C3_2d + _ef(gs_3, dt) * S3

        gm1, gm2, gm3, gm4 = [_gamma(K, tm, xim)[..., None, None, None, None] for K in (K1_3, K2_3, K3_3, K4_3)]
        gs_4 = gm1 + gm2 + gm3 + gm4
        v1, v2, v3, v4 = [_interp_C2(C2_mid, K) for K in (K1_3, K2_3, K3_3, K4_3)]
        c3_23, c3_24, c3_34 = _interp_C3(C3_mid, K2_3, K3_3), _interp_C3(C3_mid, K2_3, K4_3), _interp_C3(C3_mid, K3_3, K4_3)
        c3_13, c3_14, c3_12 = _interp_C3(C3_mid, K1_3, K3_3), _interp_C3(C3_mid, K1_3, K4_3), _interp_C3(C3_mid, K1_3, K2_3)
        b1 = (
            np.einsum("apq,...pb,...cdq->...abcd", Lm, v2, c3_34)
            + np.einsum("apq,...pc,...bdq->...abcd", Lm, v3, c3_24)
            + np.einsum("apq,...pd,...bcq->...abcd", Lm, v4, c3_23)
            + np.einsum("apqr,...pb,...qc,...rd->...abcd", Qm, v2, v3, v4)
        )
        b2 = (
            np.einsum("bpq,...pa,...cdq->...abcd", Lm, v1, c3_34)
            + np.einsum("bpq,...pc,...adq->...abcd", Lm, v3, c3_14)
            + np.einsum("bpq,...pd,...acq->...abcd", Lm, v4, c3_13)
            + np.einsum("bpqr,...pa,...qc,...rd->...abcd", Qm, v1, v3, v4)
        )
        b3 = (
            np.einsum("cpq,...pa,...bdq->...abcd", Lm, v1, c3_24)
            + np.einsum("cpq,...pb,...adq->...abcd", Lm, v2, c3_14)
            + np.einsum("cpq,...pd,...abq->...abcd", Lm, v4, c3_12)
            + np.einsum("cpqr,...pa,...qb,...rd->...abcd", Qm, v1, v2, v4)
        )
        b4 = (
            np.einsum("dpq,...pa,...bcq->...abcd", Lm, v1, c3_23)
            + np.einsum("dpq,...pb,...acq->...abcd", Lm, v2, c3_13)
            + np.einsum("dpq,...pc,...abq->...abcd", Lm, v3, c3_12)
            + np.einsum("dpqr,...pa,...qb,...rc->...abcd", Qm, v1, v2, v3)
        )
        S4 = -(gm1 * b1 + gm2 * b2 + gm3 * b3 + gm4 * b4)
        C4_new = np.exp(-gs_4 * dt) * C4_3d + _ef(gs_4, dt) * S4
        C2_1d, C3_2d, C4_3d = C2_new, C3_new, C4_new

    kf = np.arange(-200.0, 200.05, 0.05)
    Wf = _sinc_window(kf, deta)
    H2s_eff = np.einsum("k,kab->ab", (Wf ** 2) / np.sum(Wf ** 2), _interp_C2(C2_1d, kf))
    W_3 = Wk[:, None] * Wk[None, :] * _sinc_window(K3_2, deta)
    wt3 = (w1d[:, None] * w1d[None, :]) * W_3
    H3s_eff = np.einsum("ij,ijabc->abc", wt3 / np.sum(wt3), C3_2d)
    W_4 = Wk[:, None, None] * Wk[None, :, None] * Wk[None, None, :] * _sinc_window(K4_3, deta)
    wt4 = (w1d[:, None, None] * w1d[None, :, None] * w1d[None, None, :]) * W_4
    H4s_eff = np.einsum("ijk,ijkabcd->abcd", wt4 / np.sum(wt4), C4_3d)

    H2_eff = Sinv @ H2s_eff @ Sinv
    H3_eff = np.einsum("ia,jb,kc,abc->ijk", Sinv, Sinv, Sinv, H3s_eff)
    H4_eff = np.einsum("ia,jb,kc,ld,abcd->ijkl", Sinv, Sinv, Sinv, Sinv, H4s_eff)
    if variant == "tot_loc":
        hrf = fhrg.cumulants(float(mus[-1]), float(Ts[-1]))
        H2_eff = H2_eff - hrf["H2"]
        H3_eff = H3_eff - hrf["H3"]
        H4_eff = H4_eff - hrf["H4"]
    mid = n_k // 2
    cons_err = max(
        float(np.max(np.abs(C2_1d[0] - H2_i))),
        float(np.max(np.abs(C3_2d[mid, mid] - H3_i))),
        float(np.max(np.abs(C4_3d[mid, mid, mid] - H4_i))),
    )
    return {"dH2": H2_eff, "dH3": H3_eff, "dH4": H4_eff, "cons_err_k0": cons_err}


def evolve_model_II_2d_hydromp(
    traj: Dict, mp: ie.MappingParams, fhrg: FastHRG,
    D0_fm: float = 1.0, xi_0: float = 0.5, deta: float = 1.0, tau_p: float = 0.2,
    n_k: int = 13, k_max: float = 12.0, n_steps: int = 60,
    bjorken_dilution: bool = True, variant: str = "tot_loc", rescale_e: float = 1000.0,
) -> Dict:
    """Exact 2D coupled conserved 1+1D Bjorken Model H with physical hydro mode split:
      - Slow conserved specific-entropy mode m = s/n relaxes at Kawasaki rate Gamma_H(k/tau) (Gamma_H(0)=0)
      - Fast pressure mode p (H2-orthogonal to m) relaxes at 1/tau_p.
    Uses the k-independent H2-whitened eigenbasis P = [c_m/sqrt(n_m), c_p/sqrt(n_p)] of M(k)=Gamma(k)K2.
    """
    taus, Ts, mus = traj["tau"], traj["T"], traj["mu"]
    tau_f = float(taus[-1])
    S = np.diag([1.0 / rescale_e, 1.0])
    Sinv = np.diag([rescale_e, 1.0])
    k1d = np.linspace(-k_max, k_max, n_k)
    dk = k1d[1] - k1d[0]
    w1d = np.full(n_k, dk); w1d[0] *= 0.5; w1d[-1] *= 0.5
    Wk = _sinc_window(k1d, deta)
    k2_abs = np.linspace(0.0, 4.0 * k_max, 241)
    K1_2, K2_2 = np.meshgrid(k1d, k1d, indexing="ij"); K3_2 = -(K1_2 + K2_2)
    K1_3, K2_3, K3_3 = np.meshgrid(k1d, k1d, k1d, indexing="ij"); K4_3 = -(K1_3 + K2_3 + K3_3)

    def _eq(tau: float):
        T = float(np.interp(tau, taus, Ts))
        mu = float(np.interp(tau, taus, mus))
        sg = cached_sg(mu, T, mp, "cp_lin")
        hr = fhrg.cumulants(mu, T)
        dil = (tau / tau_f) if bjorken_dilution else 1.0
        if variant == "sing":
            h2, h3, h4 = sg["dH2"], sg["dH3"], sg["dH4"]
        elif variant == "tot_loc":
            h2, h3, h4 = hr["H2"] + sg["dH2"], hr["H3"] + sg["dH3"], hr["H4"] + sg["dH4"]
        else:
            raise ValueError(variant)
        H2 = dil * (S @ h2 @ S)
        H3 = dil * np.einsum("ia,jb,kc,abc->ijk", S, S, S, h3)
        H4 = dil * np.einsum("ia,jb,kc,ld,abcd->ijkl", S, S, S, S, h4)
        K2, K3, K4 = compute_K_eff_and_K(H2, H3, H4)
        xi_c = xi_0 * math.sqrt(sg["xi_sq_norm"])
        xi = math.sqrt(xi_c * xi_c + xi_0 * xi_0)
        w_n = (hr["eps"] + hr["P"]) / hr["n"]
        vm = np.array([rescale_e, -w_n], dtype=np.float64)
        cm = H2 @ vm; nm = float(vm @ cm)
        vp = np.array([-cm[1], cm[0]], dtype=np.float64)
        cp = H2 @ vp; np_ = float(vp @ cp)
        P = np.column_stack([cm / math.sqrt(nm), cp / math.sqrt(np_)])
        Pinv = np.linalg.inv(P)
        return H2, H3, H4, K2, K3, K4, xi, P, Pinv

    def _gh(k_arr: np.ndarray, tau: float, xi: float) -> np.ndarray:
        return (D0_fm * xi_0 / (xi ** 3)) * kawasaki_K((np.abs(k_arr) / tau) * xi)

    def _ef(g: np.ndarray, dt: float) -> np.ndarray:
        x = g * dt
        out = np.empty_like(g)
        sm = np.abs(x) < 1e-6
        xs = x[sm]
        out[sm] = dt * (1.0 - 0.5 * xs + xs * xs / 6.0)
        out[~sm] = -np.expm1(-x[~sm]) / g[~sm]
        return out

    def _interp_C2(C2_arr: np.ndarray, k_q: np.ndarray) -> np.ndarray:
        aq = np.abs(k_q)
        out = np.empty(aq.shape + (2, 2), dtype=np.float64)
        for a in (0, 1):
            for b in (0, 1):
                out[..., a, b] = np.interp(aq, k2_abs, C2_arr[:, a, b], left=C2_arr[0, a, b], right=C2_arr[-1, a, b])
        return out

    def _interp_C3(C3_arr: np.ndarray, ka: np.ndarray, kb: np.ndarray) -> np.ndarray:
        kc = -(ka + kb)
        ks = np.stack([ka, kb, kc], axis=0)
        order = np.argsort(np.abs(ks), axis=0)
        u = np.take_along_axis(ks, order[0:1], axis=0)[0]
        v = np.take_along_axis(ks, order[1:2], axis=0)[0]
        fa = np.clip((u + k_max) / dk, 0.0, n_k - 1.0 - 1e-12)
        fb = np.clip((v + k_max) / dk, 0.0, n_k - 1.0 - 1e-12)
        ia, ib = fa.astype(np.int32), fb.astype(np.int32)
        ta = (fa - ia)[..., None, None, None]
        tb = (fb - ib)[..., None, None, None]
        raw = (
            (1.0 - ta) * (1.0 - tb) * C3_arr[ia, ib]
            + ta * (1.0 - tb) * C3_arr[ia + 1, ib]
            + (1.0 - ta) * tb * C3_arr[ia, ib + 1]
            + ta * tb * C3_arr[ia + 1, ib + 1]
        )
        out = np.empty_like(raw)
        p0, p1, p2 = order[0], order[1], order[2]
        for perm in ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)):
            mask = (p0 == perm[0]) & (p1 == perm[1]) & (p2 == perm[2])
            if np.any(mask):
                inv_p = [0, 0, 0]
                for idx_s, val_s in enumerate(perm):
                    inv_p[val_s] = idx_s
                out[mask] = np.transpose(raw[mask], (0, 1 + inv_p[0], 1 + inv_p[1], 1 + inv_p[2]))
        return out

    H2_i, H3_i, H4_i, *_ = _eq(float(taus[0]))
    C2_1d = np.broadcast_to(H2_i, (len(k2_abs), 2, 2)).copy()
    C3_2d = np.broadcast_to(H3_i, (n_k, n_k, 2, 2, 2)).copy()
    C4_3d = np.broadcast_to(H4_i, (n_k, n_k, n_k, 2, 2, 2, 2)).copy()
    gp = 1.0 / tau_p
    I2 = np.eye(2)[None, :, :]

    tau_grid = np.linspace(float(taus[0]), tau_f, n_steps + 1)
    for it in range(n_steps):
        dt = float(tau_grid[it + 1] - tau_grid[it])
        tm = 0.5 * float(tau_grid[it] + tau_grid[it + 1])
        H2m, H3m, H4m, K2m, K3m, K4m, xim, P, Pinv = _eq(tm)
        K3h = np.einsum("ia,jb,kc,ijk->abc", P, P, P, K3m)
        K4h = np.einsum("ia,jb,kc,ld,ijkl->abcd", P, P, P, P, K4m)

        C2h = np.einsum("ai,bj,...ij->...ab", Pinv, Pinv, C2_1d)
        gh_2 = _gh(k2_abs, tm, xim)
        lam_2 = np.stack([gh_2, np.full_like(gh_2, gp)], axis=-1)
        g2_sum = lam_2[:, :, None] + lam_2[:, None, :]
        C2h_mid = np.exp(-0.5 * g2_sum * dt) * C2h + _ef(g2_sum, 0.5 * dt) * (g2_sum * I2)
        C2h_new = np.exp(-g2_sum * dt) * C2h + _ef(g2_sum, dt) * (g2_sum * I2)
        C2_1d = np.einsum("ia,jb,...ab->...ij", P, P, C2h_new)

        C3h = np.einsum("ai,bj,ck,...ijk->...abc", Pinv, Pinv, Pinv, C3_2d)
        lam1_2 = np.stack([_gh(K1_2, tm, xim), np.full_like(K1_2, gp)], axis=-1)
        lam2_2 = np.stack([_gh(K2_2, tm, xim), np.full_like(K2_2, gp)], axis=-1)
        lam3_2 = np.stack([_gh(K3_2, tm, xim), np.full_like(K3_2, gp)], axis=-1)
        g3_sum = lam1_2[..., :, None, None] + lam2_2[..., None, :, None] + lam3_2[..., None, None, :]
        v1_2, v2_2, v3_2 = [_interp_C2(C2h_mid, K) for K in (K1_2, K2_2, K3_2)]
        S3h = -(
            lam1_2[..., :, None, None] * np.einsum("apq,...pb,...qc->...abc", K3h, v2_2, v3_2)
            + lam2_2[..., None, :, None] * np.einsum("bpq,...pa,...qc->...abc", K3h, v1_2, v3_2)
            + lam3_2[..., None, None, :] * np.einsum("cpq,...pa,...qb->...abc", K3h, v1_2, v2_2)
        )
        C3h_mid = np.exp(-0.5 * g3_sum * dt) * C3h + _ef(g3_sum, 0.5 * dt) * S3h
        C3h_new = np.exp(-g3_sum * dt) * C3h + _ef(g3_sum, dt) * S3h
        C3_2d = np.einsum("ia,jb,kc,...abc->...ijk", P, P, P, C3h_new)

        C4h = np.einsum("ai,bj,ck,dl,...ijkl->...abcd", Pinv, Pinv, Pinv, Pinv, C4_3d)
        lam1 = np.stack([_gh(K1_3, tm, xim), np.full_like(K1_3, gp)], axis=-1)
        lam2 = np.stack([_gh(K2_3, tm, xim), np.full_like(K2_3, gp)], axis=-1)
        lam3 = np.stack([_gh(K3_3, tm, xim), np.full_like(K3_3, gp)], axis=-1)
        lam4 = np.stack([_gh(K4_3, tm, xim), np.full_like(K4_3, gp)], axis=-1)
        g4_sum = (
            lam1[..., :, None, None, None] + lam2[..., None, :, None, None]
            + lam3[..., None, None, :, None] + lam4[..., None, None, None, :]
        )
        v1, v2, v3, v4 = [_interp_C2(C2h_mid, K) for K in (K1_3, K2_3, K3_3, K4_3)]
        c3_23, c3_24, c3_34 = _interp_C3(C3h_mid, K2_3, K3_3), _interp_C3(C3h_mid, K2_3, K4_3), _interp_C3(C3h_mid, K3_3, K4_3)
        c3_13, c3_14, c3_12 = _interp_C3(C3h_mid, K1_3, K3_3), _interp_C3(C3h_mid, K1_3, K4_3), _interp_C3(C3h_mid, K1_3, K2_3)
        b1 = (
            np.einsum("apq,...pb,...cdq->...abcd", K3h, v2, c3_34)
            + np.einsum("apq,...pc,...bdq->...abcd", K3h, v3, c3_24)
            + np.einsum("apq,...pd,...bcq->...abcd", K3h, v4, c3_23)
            + np.einsum("apqr,...pb,...qc,...rd->...abcd", K4h, v2, v3, v4)
        )
        b2 = (
            np.einsum("bpq,...pa,...cdq->...abcd", K3h, v1, c3_34)
            + np.einsum("bpq,...pc,...adq->...abcd", K3h, v3, c3_14)
            + np.einsum("bpq,...pd,...acq->...abcd", K3h, v4, c3_13)
            + np.einsum("bpqr,...pa,...qc,...rd->...abcd", K4h, v1, v3, v4)
        )
        b3 = (
            np.einsum("cpq,...pa,...bdq->...abcd", K3h, v1, c3_24)
            + np.einsum("cpq,...pb,...adq->...abcd", K3h, v2, c3_14)
            + np.einsum("cpq,...pd,...abq->...abcd", K3h, v4, c3_12)
            + np.einsum("cpqr,...pa,...qb,...rd->...abcd", K4h, v1, v2, v4)
        )
        b4 = (
            np.einsum("dpq,...pa,...bcq->...abcd", K3h, v1, c3_23)
            + np.einsum("dpq,...pb,...acq->...abcd", K3h, v2, c3_13)
            + np.einsum("dpq,...pc,...abq->...abcd", K3h, v3, c3_12)
            + np.einsum("dpqr,...pa,...qb,...rc->...abcd", K4h, v1, v2, v3)
        )
        S4h = -(
            lam1[..., :, None, None, None] * b1 + lam2[..., None, :, None, None] * b2
            + lam3[..., None, None, :, None] * b3 + lam4[..., None, None, None, :] * b4
        )
        C4h_new = np.exp(-g4_sum * dt) * C4h + _ef(g4_sum, dt) * S4h
        C4_3d = np.einsum("ia,jb,kc,ld,...abcd->...ijkl", P, P, P, P, C4h_new)

    kf = np.arange(-200.0, 200.05, 0.05)
    Wf = _sinc_window(kf, deta)
    H2s_eff = np.einsum("k,kab->ab", (Wf ** 2) / np.sum(Wf ** 2), _interp_C2(C2_1d, kf))
    W_3 = Wk[:, None] * Wk[None, :] * _sinc_window(K3_2, deta)
    wt3 = (w1d[:, None] * w1d[None, :]) * W_3
    H3s_eff = np.einsum("ij,ijabc->abc", wt3 / np.sum(wt3), C3_2d)
    W_4 = Wk[:, None, None] * Wk[None, :, None] * Wk[None, None, :] * _sinc_window(K4_3, deta)
    wt4 = (w1d[:, None, None] * w1d[None, :, None] * w1d[None, None, :]) * W_4
    H4s_eff = np.einsum("ijk,ijkabcd->abcd", wt4 / np.sum(wt4), C4_3d)

    H2_eff = Sinv @ H2s_eff @ Sinv
    H3_eff = np.einsum("ia,jb,kc,abc->ijk", Sinv, Sinv, Sinv, H3s_eff)
    H4_eff = np.einsum("ia,jb,kc,ld,abcd->ijkl", Sinv, Sinv, Sinv, Sinv, H4s_eff)
    if variant == "tot_loc":
        hrf = fhrg.cumulants(float(mus[-1]), float(Ts[-1]))
        H2_eff = H2_eff - hrf["H2"]
        H3_eff = H3_eff - hrf["H3"]
        H4_eff = H4_eff - hrf["H4"]
    return {"dH2": H2_eff, "dH3": H3_eff, "dH4": H4_eff}


def extract_features(mus: np.ndarray, w4: np.ndarray) -> Dict:
    """Extract negative dip and positive peak amplitudes and mu positions."""
    # Look for a local negative minimum that precedes the global positive maximum
    imax = int(np.argmax(w4))
    peak_val = float(w4[imax])
    peak_mu = float(mus[imax])
    # Dip: minimum strictly to the left of peak (and check if < 0)
    if imax > 0:
        imin = int(np.argmin(w4[:imax + 1]))
        dip_val = float(w4[imin])
        dip_mu = float(mus[imin])
    else:
        dip_val, dip_mu = float(w4[0]), float(mus[0])
    # Also check true interior minimum (if not at left boundary)
    has_neg_dip = bool(dip_val < 0.0 and dip_mu < peak_mu)
    return {
        "has_neg_dip": has_neg_dip,
        "dip_val": dip_val,
        "dip_mu": dip_mu,
        "dip_is_boundary": bool(imin == 0 if imax > 0 else True),
        "peak_val": peak_val,
        "peak_mu": peak_mu,
    }


# ---------------------------------------------------------------------------
# Exact 1D Non-Gaussian Fokker-Planck PDE Check (no tree/quartic truncation!)
# ---------------------------------------------------------------------------
def run_exact_1d_fp_check(traj: Dict, mp: ie.MappingParams, tau_0: float = 0.5,
                          z_dyn: float = 3.0, xi_0: float = 0.5, V_corr_ratio: float = 10.0,
                          n_grid: int = 241, M_min: float = -1.6, M_max: float = 1.6,
                          n_steps: int = 200) -> Dict:
    """Solve the exact 1D Fokker-Planck PDE for the slow Ising order parameter M(tau)
    in the FULL nonlinear Schofield potential Omega(M; r(tau), h(tau)) (no quartic truncation,
    no tree-level cumulant closure!), comparing exact (kappa_2, kappa_3, kappa_4) against
    the tree-level ODEs (Model I 1D limit)!

    Here V_eff = V_corr_ratio * xi_0^3 * T_c^3 sets the dimensionless fluctuation variance
    1 / V_eff (in the limit V_eff -> inf, exact FP cumulants MUST converge to tree-level ODEs!).
    """
    ip = ie.DEFAULT_ISING
    taus, Ts, mus = traj["tau"], traj["T"], traj["mu"]
    M_g = np.linspace(M_min, M_max, n_grid)
    dM = M_g[1] - M_g[0]
    a, b, h0, be, de, M0 = ip.a, ip.b, ip.h0, ip.beta, ip.delta, ip.M0

    # Exact potential derivative dOmega/dM = h_eos(M; r) - h at fixed r!
    # From Schofield: M = M0 R^be th, r = R(1 - th^2) => for given (r, M), solve for th!
    def h_eos_vec(r_val: float) -> np.ndarray:
        out = np.empty_like(M_g)
        disc = a * a - 4.0 * b
        th_coex = math.sqrt((-a - math.sqrt(disc)) / (2.0 * b))
        for i, m in enumerate(M_g):
            if m == 0.0:
                out[i] = 0.0
                continue
            sg = 1.0 if m > 0 else -1.0
            ma = abs(m) / M0
            if r_val > 0.0:
                # th in (0, 1): R = r/(1-th^2), ma = (r/(1-th^2))^be * th
                def f(th): return (r_val / (1.0 - th * th)) ** be * th - ma
                hi = 1.0 - 1e-12
                while f(hi) < 0:
                    hi = 1.0 - (1.0 - hi) * 0.1
                th = brentq(f, 0.0, hi, xtol=1e-12)
                R = r_val / (1.0 - th * th)
            elif r_val == 0.0:
                th = 1.0
                R = ma ** (1.0 / be)
            else:
                # r < 0: th > 1, R = (-r)/(th^2 - 1), ma = ((-r)/(th^2-1))^be * th
                # Note for th -> th_coex, m = M_coex; inside spinodal we smoothly interpolate
                def fneg(th): return ((-r_val) / (th * th - 1.0)) ** be * th - ma
                if fneg(th_coex) >= 0.0:
                    # Outside coexistence: unique root in (th_coex, inf)
                    # Wait: as th -> inf, fneg -> (-r)^be * th^(1-2be) -> +inf (since 1-2be = 0.348 > 0)!
                    # So fneg decreases from th=1+ (+inf) to minimum, and might hit 0!
                    # Standard Schofield metastable/spinodal: use h_eos = 0 on coexistence plateau
                    out[i] = 0.0
                    continue
                th = brentq(fneg, 1.0 + 1e-10, th_coex, xtol=1e-12)
                R = (-r_val) / (th * th - 1.0)
            out[i] = sg * h0 * (R ** (be * de)) * th * (1.0 + a * th * th + b * th ** 4)
        return out

    def get_rh_xi(tau):
        T = float(np.interp(tau, taus, Ts))
        mu = float(np.interp(tau, taus, mus))
        rj, hj, _ = ie.rh_jets_in_beta_muhat(mu, T, mp, linear_map_derivatives=True)
        r0, h0v = rj.c[0], hj.c[0]
        R0, th0 = ie.solve_R_theta(r0, h0v, ip)
        xi_crit = xi_0 * math.sqrt(ie.ising_xi_sq_normalized(R0, th0, ip))
        xi = math.sqrt(xi_crit * xi_crit + xi_0 * xi_0)
        return r0, h0v, xi

    def eq_dist(r_val, h_val):
        he = h_eos_vec(r_val) - h_val
        # Omega(M) = int he dM (cumulative trapezoid)
        Om = np.zeros_like(M_g)
        Om[1:] = np.cumsum(0.5 * (he[:-1] + he[1:]) * dM)
        Om -= Om.min()
        P = np.exp(-V_corr_ratio * Om)
        P /= (np.sum(P) * dM)
        return P, he

    def cumulants_from_P(P):
        w = P * dM
        w /= w.sum()
        mean = np.sum(w * M_g)
        dx = M_g - mean
        c2 = float(np.sum(w * dx ** 2))
        c3 = float(np.sum(w * dx ** 3))
        c4 = float(np.sum(w * dx ** 4) - 3.0 * c2 ** 2)
        return float(mean), c2, c3, c4

    # Implicit Chang-Cooper / Crank-Nicolson tridiagonal evolution (positivity-preserving, exact eq!)
    r0, h0v, xi_i = get_rh_xi(taus[0])
    P, he = eq_dist(r0, h0v)
    m_i, c2_i, c3_i, c4_i = cumulants_from_P(P)

    # Also integrate exact 1D tree-level ODE in parallel with identical chi_k^{eq}(tau) & Gamma(tau)!
    def ising_cum_eq(r_val, h_val):
        Gj, _, _ = ie.ising_G_jet_rh(r_val, h_val, ip)
        return -Gj.deriv(0, 2) / V_corr_ratio, -Gj.deriv(0, 3) / V_corr_ratio**2, -Gj.deriv(0, 4) / V_corr_ratio**3

    y_tree = np.array(ising_cum_eq(r0, h0v))
    tau_g = np.linspace(taus[0], taus[-1], n_steps + 1)
    for it in range(n_steps):
        tm = 0.5 * (tau_g[it] + tau_g[it + 1])
        dt = tau_g[it + 1] - tau_g[it]
        rm, hm, xim = get_rh_xi(tm)
        Pe, hem = eq_dist(rm, hm)
        # Diffusion coefficient D_M = (1 / (V * tau_rel * chi_M^{-1})) => mobility Gamma_M = chi_M / tau_rel!
        Gj, _, _ = ie.ising_G_jet_rh(rm, hm, ip)
        chi_M = -Gj.deriv(0, 2)
        tau_rel = tau_0 * ((xim / xi_0) ** z_dyn)
        Gamma_M = chi_M / tau_rel
        D_M = Gamma_M / V_corr_ratio

        # Exact detailed-balance Scharfetter-Gummel / Chang-Cooper stencil:
        #   J_{i+1/2} = -D_M [ P_{i+1}/Peq_{i+1} - P_i/Peq_i ] / dM * sqrt(Peq_i * Peq_{i+1})!
        # Check: at P = Peq, J_{i+1/2} = 0 identically to machine precision 1e-16!
        # (Use equilibrium-potential drift difference dOm = (Om_{i+1}-Om_i) * V)
        Om_m = np.zeros_like(M_g)
        Om_m[1:] = np.cumsum(0.5 * (hem[:-1] + hem[1:]) * dM)
        dU = V_corr_ratio * (Om_m[1:] - Om_m[:-1])  # (n_grid - 1,)
        # Bernoulli function B(z) = z / (exp(z) - 1)
        def bern(z):
            out = np.empty_like(z)
            sm = np.abs(z) < 1e-6
            zs = z[sm]
            out[sm] = 1.0 - 0.5 * zs + zs * zs / 12.0
            zl = np.clip(z[~sm], -500.0, 500.0)
            out[~sm] = zl / np.expm1(zl)
            return out
        # Exact detailed-balance Scharfetter-Gummel flux:
        #   J_{i+1/2} = (D_M / dM) * [ B(dU) P_i - B(-dU) P_{i+1} ],  dU = V (Om_{i+1} - Om_i).
        # Check: B(-z) = e^z B(z), so at P_{i+1}/P_i = e^{-dU}:
        #   B(dU) P_i - e^{dU} B(dU) (e^{-dU} P_i) = 0 identically to machine precision!
        fac = (dt * D_M) / (dM * dM)
        c_out = bern(dU)   # multiplies P_i
        c_in = bern(-dU)   # multiplies P_{i+1}
        # Build backward-Euler matrix (I + A) P^{n+1} = P^n where dP/dt = -(J_{i+1/2} - J_{i-1/2})/dM
        from scipy.linalg import solve_banded
        ab = np.zeros((3, n_grid))
        diag = np.ones(n_grid)
        diag[:-1] += fac * c_out
        diag[1:] += fac * c_in
        ab[1, :] = diag
        # Upper diagonal ab[0, j] = A[j-1, j] for j=1..N-1: coeff of P_{i+1} in row i is -fac * c_in[i]
        ab[0, 1:] = -fac * c_in
        # Lower diagonal ab[2, j] = A[j+1, j] for j=0..N-2: coeff of P_{i-1} in row i is -fac * c_out[i-1]
        ab[2, :-1] = -fac * c_out
        P = solve_banded((1, 1), ab, P)
        P = np.maximum(P, 0.0)
        P /= (np.sum(P) * dM)

        # Tree-level midpoint step for comparison (RK4 when non-stiff; unconditionally
        # stable exact exponential cascade when g*dt > 0.2, e.g. tau_0 = 1e-3 fast limit)
        c2e, c3e, c4e = ising_cum_eq(rm, hm)
        K2, K3, K4 = 1.0 / c2e, -c3e / c2e**3, -c4e / c2e**4 + 3.0 * c3e**2 / c2e**5
        g = 1.0 / tau_rel
        if g * dt <= 0.2:
            def trhs(y):
                c2, c3, c4 = y
                return g * np.array([
                    -2.0 * (c2 - c2e),
                    -3.0 * (c3 + c2e * K3 * c2**2),
                    -4.0 * (c4 + 3.0 * c2e * K3 * c2 * c3 + c2e * K4 * c2**3),
                ])
            k1 = trhs(y_tree)
            k2 = trhs(y_tree + 0.5 * dt * k1)
            k3 = trhs(y_tree + 0.5 * dt * k2)
            k4 = trhs(y_tree + dt * k3)
            y_tree = y_tree + (dt / 6.0) * (k1 + 2*k2 + 2*k3 + k4)
        else:
            c2_0, c3_0, c4_0 = float(y_tree[0]), float(y_tree[1]), float(y_tree[2])
            e2h, e2f = math.exp(-g * dt), math.exp(-2.0 * g * dt)
            c2_m = e2h * c2_0 + (1.0 - e2h) * c2e
            c2_n = e2f * c2_0 + (1.0 - e2f) * c2e
            s3 = -c2e * K3 * (c2_m ** 2)
            e3h, e3f = math.exp(-1.5 * g * dt), math.exp(-3.0 * g * dt)
            c3_m = e3h * c3_0 + (1.0 - e3h) * s3
            c3_n = e3f * c3_0 + (1.0 - e3f) * s3
            s4 = -(3.0 * c2e * K3 * c2_m * c3_m + c2e * K4 * (c2_m ** 3))
            e4f = math.exp(-4.0 * g * dt)
            c4_n = e4f * c4_0 + (1.0 - e4f) * s4
            y_tree = np.array([c2_n, c3_n, c4_n], dtype=np.float64)

    rf, hf, xif = get_rh_xi(taus[-1])
    Pe_f, hef = eq_dist(rf, hf)
    Om_f = np.zeros_like(M_g)
    Om_f[1:] = np.cumsum(0.5 * (hef[:-1] + hef[1:]) * dM)
    dU_f = V_corr_ratio * (Om_f[1:] - Om_f[:-1])
    def _bern_f(z):
        out = np.empty_like(z)
        sm = np.abs(z) < 1e-6
        zs = z[sm]
        out[sm] = 1.0 - 0.5 * zs + zs * zs / 12.0
        zl = np.clip(z[~sm], -500.0, 500.0)
        out[~sm] = zl / np.expm1(zl)
        return out
    db_J = float(np.max(np.abs(_bern_f(dU_f) * Pe_f[:-1] - _bern_f(-dU_f) * Pe_f[1:])) / np.max(Pe_f))
    edge_mass = float((P[0] + P[-1]) * dM)
    m_eq_fp, c2_eq_fp, c3_eq_fp, c4_eq_fp = cumulants_from_P(Pe_f)
    m_fp, c2_fp, c3_fp, c4_fp = cumulants_from_P(P)
    c2_eq_t, c3_eq_t, c4_eq_t = ising_cum_eq(rf, hf)
    return {
        "V_eff": V_corr_ratio,
        "db_J": db_J,
        "edge_mass": edge_mass,
        "M_eq": m_eq_fp,
        "M_fp": m_fp,
        "fp_eq": [c2_eq_fp, c3_eq_fp, c4_eq_fp],
        "fp_noneq": [c2_fp, c3_fp, c4_fp],
        "fp_ratio": [c2_fp / c2_eq_fp, c3_fp / c3_eq_fp, c4_fp / c4_eq_fp],
        "tree_eq": [c2_eq_t, c3_eq_t, c4_eq_t],
        "tree_noneq": [float(y_tree[0]), float(y_tree[1]), float(y_tree[2])],
        "tree_ratio": [float(y_tree[0]/c2_eq_t), float(y_tree[1]/c3_eq_t), float(y_tree[2]/c4_eq_t)],
    }


def main():
    t_start = time.time()
    fhrg = FastHRG()
    print("Loaded FastHRG (433 species).")

    # ------------------------------------------------------------------
    # 0. Unit checks: limiting cases & exact fixed points!
    # ------------------------------------------------------------------
    mp_chk = ie.MappingParams(mu_c=600.0, T0=158.0, w=1.0, rho=1.0, alpha2_deg=0.0)
    Tc, a1, _ = ie.get_cp_geometry(mp_chk)
    hr_cp = fhrg.cumulants(600.0, Tc)
    print(f"\n[CHECK 0] CP geometry: Tc={Tc:.4f} MeV, alpha1={np.degrees(a1):.4f} deg")

    # 0a. Static bath exact fixed point of Model I (both isotropic & hydro_mp!)
    sg_st = cp_linear_singular_cumulants(500.0, 110.0, mp_chk)
    S = np.diag([1e-3, 1.0])
    H2s = S @ sg_st["dH2"] @ S
    H3s = np.einsum("ia,jb,kc,abc->ijk", S, S, S, sg_st["dH3"])
    H4s = np.einsum("ia,jb,kc,ld,abcd->ijkl", S, S, S, S, sg_st["dH4"])
    K2, K3, K4 = compute_K_eff_and_K(H2s, H3s, H4s)
    y_st = _pack_sym(H2s, H3s, H4s)
    rhs_iso = rhs_2d_cumulants(y_st, H2s / 0.5, K2, K3, K4)
    hr_st = fhrg.cumulants(500.0, 110.0)
    vm = np.array([1000.0, -(hr_st["eps"] + hr_st["P"]) / hr_st["n"]])
    c_m = H2s @ vm
    vp = np.array([-c_m[1], c_m[0]])
    c_p = H2s @ vp
    Gam_mp = np.outer(c_m, c_m) / (float(vm @ c_m) * 2.0) + np.outer(c_p, c_p) / (float(vp @ c_p) * 0.2)
    rhs_mp = rhs_2d_cumulants(y_st, Gam_mp, K2, K3, K4)
    print(f"[CHECK 0a] Static FP max|rhs/y|: iso={np.max(np.abs(rhs_iso)/np.maximum(np.abs(y_st),1)):.2e}, hydro_mp={np.max(np.abs(rhs_mp)/np.maximum(np.abs(y_st),1)):.2e}")

    # 0b. Fast (tau_0->0) and frozen (tau_0->inf) limits of Model I
    Tf_chk = ie.T_crossover(500.0, mp_chk) - 4.0
    traj_chk = build_trajectory(500.0, Tf_chk, mp_chk, fhrg, traj_type="hrg_isentrope", n_pts=120)
    d2_eq, d3_eq, d4_eq = sg_f_chk = (
        cp_linear_singular_cumulants(500.0, Tf_chk, mp_chk)["dH2"],
        cp_linear_singular_cumulants(500.0, Tf_chk, mp_chk)["dH3"],
        cp_linear_singular_cumulants(500.0, Tf_chk, mp_chk)["dH4"],
    )
    me_eq_chk = ie.max_entropy_proton_factorial_cumulants(d2_eq, d3_eq, d4_eq, hr_cp)
    d2_fast, d3_fast, d4_fast, _ = evolve_model_I(traj_chk, mp_chk, fhrg, tau_0=1e-4, z_dyn=3.0)
    me_fast = ie.max_entropy_proton_factorial_cumulants(d2_fast, d3_fast, d4_fast, hr_cp)
    d2_frz, d3_frz, d4_frz, _ = evolve_model_I(traj_chk, mp_chk, fhrg, tau_0=1e6, z_dyn=3.0)
    me_frz = ie.max_entropy_proton_factorial_cumulants(d2_frz, d3_frz, d4_frz, hr_cp)
    sg_init = cp_linear_singular_cumulants(traj_chk["mu"][0], traj_chk["T"][0], mp_chk)
    me_init = ie.max_entropy_proton_factorial_cumulants(sg_init["dH2"], sg_init["dH3"], sg_init["dH4"], hr_cp)
    print(f"[CHECK 0b] Fast limit (tau0=1e-4) relerr w4={abs(me_fast['w4p']-me_eq_chk['w4p'])/abs(me_eq_chk['w4p']):.2e}, w2={abs(me_fast['w2p']-me_eq_chk['w2p'])/abs(me_eq_chk['w2p']):.2e}")
    print(f"[CHECK 0c] Frozen limit (tau0=1e6) relerr vs init w4={abs(me_frz['w4p']-me_init['w4p'])/abs(me_init['w4p']):.2e}")

    # 0d. Gaussian limit (K3=K4=0 -> H3=H4=0 stays identically 0)
    rhs_g = rhs_2d_cumulants(_pack_sym(H2s * 0.7, np.zeros((2, 2, 2)), np.zeros((2, 2, 2, 2))), H2s / 0.5, K2, np.zeros((2, 2, 2)), np.zeros((2, 2, 2, 2)))
    print(f"[CHECK 0d] Gaussian limit max|dH3, dH4 rhs| = {np.max(np.abs(rhs_g[3:])):.2e}")

    # 0e. Model II static-volume fixed point & Bjorken ideal-gas dilution checks!
    traj_const = {"tau": np.array([1.0, 5.0]), "T": np.array([110.0, 110.0]), "mu": np.array([500.0, 500.0])}
    m2_st = evolve_model_II_conserved(traj_const, mp_chk, fhrg, D0_fm=1.0, n_k=11, k_max=10.0, n_steps=40, oz_factor=False, bjorken_dilution=False)
    print(f"[CHECK 0e] Model II static-vol FP (oz=False): R2={m2_st['R2']:.10f}, R3={m2_st['R3']:.10f}, R4={m2_st['R4']:.10f}, cons_err_k0={m2_st['cons_err_k0']:.2e}")
    ig_chk = run_model_II_ideal_gas_checks(fhrg, mp_chk, mu_f=475.0, dTf=4.0)
    print(f"[CHECK 0f] Model II ideal-gas Bjorken check (mu=475): HRG n_B WITH dil={np.round(ig_chk['hrg_nB_with_dilution']['R234'], 5)}, NO dil={np.round(ig_chk['hrg_nB_no_dilution']['R234'], 3)}, exact 1/tau={ig_chk['exact_1_over_tau']['R234']}")

    # ------------------------------------------------------------------
    # 1. Main Benchmark Scan: (w=1, rho=1, dTf=4 MeV) + (w=1, rho=0.5),
    #    (w=5, rho=0.5), (w=20, rho=0.5), and no-dip control (w=20, rho=2)
    # ------------------------------------------------------------------
    mus_scan = np.linspace(300.0, 650.0, 71)  # 5 MeV spacing
    results = {"cp_geometry": {"mu_c": 600.0, "T_c": Tc, "alpha1_deg": float(np.degrees(a1))}, "scans": {}}

    # Primary benchmark: w=1, rho=1, dTf=4 MeV (exact Karthein CP-linearized Eq. 32c baseline)
    print("\n=== [1] PRIMARY BENCHMARK: w=1, rho=1, dTf=4 MeV (HRG isentrope, Model Ia/Ib/II) ===")
    mp_11 = ie.MappingParams(mu_c=600.0, T0=158.0, w=1.0, rho=1.0, alpha2_deg=0.0)
    # Build trajectories once!
    trajs_11_iso = [build_trajectory(m, ie.T_crossover(m, mp_11) - 4.0, mp_11, fhrg, traj_type="hrg_isentrope", n_pts=120) for m in mus_scan]
    trajs_11_cmu = [build_trajectory(m, ie.T_crossover(m, mp_11) - 4.0, mp_11, fhrg, traj_type="const_mu", n_pts=120) for m in mus_scan]

    # Equilibrium curves (exact Eq. 32c + diagnostic dH3SUB)
    w2_eq, w3_eq, w4_eq, w4_dh3sub = [], [], [], []
    w2_loc_eq, w4_loc_eq = [], []
    for m in mus_scan:
        Tf = ie.T_crossover(m, mp_11) - 4.0
        sg = cp_linear_singular_cumulants(m, Tf, mp_11)
        me = ie.max_entropy_proton_factorial_cumulants(sg["dH2"], sg["dH3"], sg["dH4"], hr_cp)
        w2_eq.append(me["w2p"]); w3_eq.append(me["w3p"]); w4_eq.append(me["w4p"])
        w4_dh3sub.append(max_ent_diag(sg["dH2"], sg["dH3"], sg["dH4"], hr_cp, use_dh3_sub_bug=True)["w4p"])
        hr_loc = fhrg.cumulants(m, Tf)
        sg_loc = ie.singular_cumulants(m, Tf, mp_11, use_beta_c=False, linear_map_derivatives=False)
        me_loc = ie.max_entropy_proton_factorial_cumulants(sg_loc["dH2"], sg_loc["dH3"], sg_loc["dH4"], hr_loc)
        w2_loc_eq.append(me_loc["w2p"]); w4_loc_eq.append(me_loc["w4p"])
    w4_eq = np.array(w4_eq)
    feq = extract_features(mus_scan, w4_eq)
    feq_bug = extract_features(mus_scan, np.array(w4_dh3sub))
    print(f"  EQ (exact 32c): dip={feq['dip_val']:+.4f}@{feq['dip_mu']:.1f}, peak={feq['peak_val']:+.4f}@{feq['peak_mu']:.1f}")
    print(f"  EQ (dH3SUB diagnostic matching Fig.8): dip={feq_bug['dip_val']:+.4f}@{feq_bug['dip_mu']:.1f}, peak={feq_bug['peak_val']:+.4f}@{feq_bug['peak_mu']:.1f}")
    print(f"  EQ (local HRG + full quad map): min={min(w4_loc_eq):+.4f}@{mus_scan[np.argmin(w4_loc_eq)]:.1f}, peak={max(w4_loc_eq):+.4f}@{mus_scan[np.argmax(w4_loc_eq)]:.1f}")

    primary_curves = {
        "mu": mus_scan.tolist(),
        "eq_w2": w2_eq, "eq_w3": w3_eq, "eq_w4": w4_eq.tolist(),
        "eq_w4_dh3sub": w4_dh3sub,
        "eq_local_w2": w2_loc_eq, "eq_local_w4": w4_loc_eq,
        "eq_features": feq,
        "model_Ia_iso": {},
        "model_Ia_cmu": {},
        "model_Ib_hydro_mp": {},
        "model_II_conserved": {},
    }

    # Model Ia (isotropic) over tau_0 in [0.05, 0.2, 0.5, 1.0, 2.0] fm, z=3 (Model H)
    for tau_0 in [0.05, 0.2, 0.5, 1.0, 2.0]:
        w2s, w3s, w4s, tau_maxs, tau_fs = [], [], [], [], []
        for m, tr in zip(mus_scan, trajs_11_iso):
            d2, d3, d4, dg = evolve_model_I(tr, mp_11, fhrg, tau_0=tau_0, z_dyn=3.0, mode="isotropic")
            me = ie.max_entropy_proton_factorial_cumulants(d2, d3, d4, hr_cp)
            w2s.append(me["w2p"]); w3s.append(me["w3p"]); w4s.append(me["w4p"])
            tau_maxs.append(dg["tau_rel_max"]); tau_fs.append(dg["tau_f"])
        feat = extract_features(mus_scan, np.array(w4s))
        primary_curves["model_Ia_iso"][f"tau0_{tau_0}"] = {"w2": w2s, "w3": w3s, "w4": w4s, "features": feat, "tau_rel_max": max(tau_maxs), "tau_f_range": [min(tau_fs), max(tau_fs)]}
        print(f"  Ia iso (tau0={tau_0:4.2f}, z=3): dip={feat['dip_val']:+.4f}@{feat['dip_mu']:.1f} (neg={feat['has_neg_dip']}), peak={feat['peak_val']:+.4f}@{feat['peak_mu']:.1f} | dmu_dip={feat['dip_mu']-feq['dip_mu']:+.1f}, dmu_pk={feat['peak_mu']-feq['peak_mu']:+.1f}, A_pk/eq={feat['peak_val']/feq['peak_val']:.3f}, max_tau_rel={max(tau_maxs):.2f} fm")

    # Model Ia on constant-mu trajectory (tau_0 = 0.2, 0.5, 1.0 fm, z=3) + z=2 comparison!
    for tau_0, z_d in [(0.2, 3.0), (0.5, 3.0), (1.0, 3.0), (0.5, 2.0)]:
        w2s, w3s, w4s = [], [], []
        for m, tr in zip(mus_scan, trajs_11_cmu):
            d2, d3, d4, _ = evolve_model_I(tr, mp_11, fhrg, tau_0=tau_0, z_dyn=z_d, mode="isotropic")
            me = ie.max_entropy_proton_factorial_cumulants(d2, d3, d4, hr_cp)
            w2s.append(me["w2p"]); w3s.append(me["w3p"]); w4s.append(me["w4p"])
        feat = extract_features(mus_scan, np.array(w4s))
        primary_curves["model_Ia_cmu"][f"tau0_{tau_0}_z{int(z_d)}"] = {"w2": w2s, "w3": w3s, "w4": w4s, "features": feat}
        print(f"  Ia cmu (tau0={tau_0:4.2f}, z={int(z_d)}): dip={feat['dip_val']:+.4f}@{feat['dip_mu']:.1f} (neg={feat['has_neg_dip']}), peak={feat['peak_val']:+.4f}@{feat['peak_mu']:.1f} | dmu_dip={feat['dip_mu']-feq['dip_mu']:+.1f}, dmu_pk={feat['peak_mu']-feq['peak_mu']:+.1f}, A_pk/eq={feat['peak_val']/feq['peak_val']:.3f}")

    # Model Ib (physical slow entropy-per-baryon m=s/n vs fast pressure p!)
    for tau_0, tp in [(0.2, 0.2), (0.5, 0.2), (1.0, 0.2), (0.5, 0.5)]:
        w2s, w3s, w4s = [], [], []
        for m, tr in zip(mus_scan, trajs_11_iso):
            d2, d3, d4, _ = evolve_model_I(tr, mp_11, fhrg, tau_0=tau_0, z_dyn=3.0, mode="hydro_mp", tau_p=tp)
            me = ie.max_entropy_proton_factorial_cumulants(d2, d3, d4, hr_cp)
            w2s.append(me["w2p"]); w3s.append(me["w3p"]); w4s.append(me["w4p"])
        feat = extract_features(mus_scan, np.array(w4s))
        primary_curves["model_Ib_hydro_mp"][f"tau0_{tau_0}_tp{tp}"] = {"w2": w2s, "w3": w3s, "w4": w4s, "features": feat}
        print(f"  Ib m/p (tau0={tau_0:4.2f}, tp={tp}): dip={feat['dip_val']:+.4f}@{feat['dip_mu']:.1f} (neg={feat['has_neg_dip']}), peak={feat['peak_val']:+.4f}@{feat['peak_mu']:.1f} | dmu_dip={feat['dip_mu']-feq['dip_mu']:+.1f}, dmu_pk={feat['peak_mu']-feq['peak_mu']:+.1f}, A_pk/eq={feat['peak_val']/feq['peak_val']:.3f}")

    # Model II (1+1D conserved Model H Fourier hierarchy, exact Gamma(0)=0!)
    # Compare D0 = 0.5, 1.0, 2.0, 4.0 fm at deta = 1.0, AND Model A (non-conserved!) at D0 = 1.0 fm!
    for label, D0, deta, mtype in [
        ("H_D0.5_de1", 0.5, 1.0, "model_H"),
        ("H_D1.0_de1", 1.0, 1.0, "model_H"),
        ("H_D2.0_de1", 2.0, 1.0, "model_H"),
        ("H_D4.0_de1", 4.0, 1.0, "model_H"),
        ("H_D1.0_de0.5", 1.0, 0.5, "model_H"),
        ("H_D1.0_de2.0", 1.0, 2.0, "model_H"),
        ("A_D1.0_de1", 1.0, 1.0, "model_A"),
    ]:
        w2s, w3s, w4s, R2s, R3s, R4s = [], [], [], [], [], []
        for m, tr in zip(mus_scan, trajs_11_iso):
            res2 = evolve_model_II_conserved(
                tr, mp_11, fhrg, D0_fm=D0, deta=deta, n_k=13, k_max=12.0, n_steps=60,
                sing_mode="cp_lin", oz_factor=False, mode_type=mtype,
            )
            me = ie.max_entropy_proton_factorial_cumulants(res2["dH2"], res2["dH3"], res2["dH4"], hr_cp)
            w2s.append(me["w2p"]); w3s.append(me["w3p"]); w4s.append(me["w4p"])
            R2s.append(res2["R2"]); R3s.append(res2["R3"]); R4s.append(res2["R4"])
        feat = extract_features(mus_scan, np.array(w4s))
        primary_curves["model_II_conserved"][label] = {"w2": w2s, "w3": w3s, "w4": w4s, "R2": R2s, "R3": R3s, "R4": R4s, "features": feat}
        print(f"  II {label:12s}: dip={feat['dip_val']:+.4f}@{feat['dip_mu']:.1f} (neg={feat['has_neg_dip']}), peak={feat['peak_val']:+.4f}@{feat['peak_mu']:.1f} | dmu_dip={feat['dip_mu']-feq['dip_mu']:+.1f}, dmu_pk={feat['peak_mu']-feq['peak_mu']:+.1f}, A_pk/eq={feat['peak_val']/feq['peak_val']:.3f}")

    # Also Model II with const_mu trajectory!
    for label, D0 in [("H_cmu_D1.0_de1", 1.0), ("H_cmu_D2.0_de1", 2.0)]:
        w2s, w3s, w4s = [], [], []
        for m, tr in zip(mus_scan, trajs_11_cmu):
            res2 = evolve_model_II_conserved(tr, mp_11, fhrg, D0_fm=D0, deta=1.0, n_k=13, k_max=12.0, n_steps=60, sing_mode="cp_lin", oz_factor=False, mode_type="model_H")
            me = ie.max_entropy_proton_factorial_cumulants(res2["dH2"], res2["dH3"], res2["dH4"], hr_cp)
            w2s.append(me["w2p"]); w3s.append(me["w3p"]); w4s.append(me["w4p"])
        feat = extract_features(mus_scan, np.array(w4s))
        primary_curves["model_II_conserved"][label] = {"w2": w2s, "w3": w3s, "w4": w4s, "features": feat}
        print(f"  II {label:14s}: dip={feat['dip_val']:+.4f}@{feat['dip_mu']:.1f} (neg={feat['has_neg_dip']}), peak={feat['peak_val']:+.4f}@{feat['peak_mu']:.1f} | dmu_dip={feat['dip_mu']-feq['dip_mu']:+.1f}, dmu_pk={feat['peak_mu']-feq['peak_mu']:+.1f}, A_pk/eq={feat['peak_val']/feq['peak_val']:.3f}")

    results["scans"]["w1_rho1_dTf4"] = primary_curves

    # ------------------------------------------------------------------
    # 2. Mapping & Freeze-out Robustness: (w=1,rho=0.5), (w=5,rho=0.5),
    #    (w=20,rho=0.5) [globally stable + full backreacted isentrope!],
    #    and no-dip control (w=20,rho=2), plus dTf=6 MeV check!
    # ------------------------------------------------------------------
    print("\n=== [2] MAPPING & FREEZE-OUT SENSITIVITY ===")
    for tag, w, rho, dTf in [
        ("w1_rho0.5_dTf4", 1.0, 0.5, 4.0),
        ("w5_rho0.5_dTf4", 5.0, 0.5, 4.0),
        ("w5_rho1_dTf4", 5.0, 1.0, 4.0),
        ("w20_rho0.5_dTf4", 20.0, 0.5, 4.0),
        ("w20_rho2_dTf4", 20.0, 2.0, 4.0),
        ("w1_rho1_dTf6", 1.0, 1.0, 6.0),
    ]:
        mp_t = ie.MappingParams(mu_c=600.0, T0=158.0, w=w, rho=rho, alpha2_deg=0.0)
        mus_t = np.linspace(300.0, 650.0, 71)
        ttype = "full_isentrope" if (w == 20.0 and rho == 0.5) else "hrg_isentrope"
        trajs_t = [build_trajectory(m, ie.T_crossover(m, mp_t) - dTf, mp_t, fhrg, traj_type=ttype, n_pts=100) for m in mus_t]
        eq4, eq4_b, ia4, ii4, ib4 = [], [], [], [], []
        for m, tr in zip(mus_t, trajs_t):
            Tf = ie.T_crossover(m, mp_t) - dTf
            sg = cp_linear_singular_cumulants(m, Tf, mp_t)
            eq4.append(ie.max_entropy_proton_factorial_cumulants(sg["dH2"], sg["dH3"], sg["dH4"], hr_cp)["w4p"])
            eq4_b.append(max_ent_diag(sg["dH2"], sg["dH3"], sg["dH4"], hr_cp, use_dh3_sub_bug=True)["w4p"])
            d2a, d3a, d4a, _ = evolve_model_I(tr, mp_t, fhrg, tau_0=0.5, z_dyn=3.0, mode="isotropic")
            ia4.append(ie.max_entropy_proton_factorial_cumulants(d2a, d3a, d4a, hr_cp)["w4p"])
            d2b, d3b, d4b, _ = evolve_model_I(tr, mp_t, fhrg, tau_0=0.5, z_dyn=3.0, mode="hydro_mp", tau_p=0.2)
            ib4.append(ie.max_entropy_proton_factorial_cumulants(d2b, d3b, d4b, hr_cp)["w4p"])
            r2 = evolve_model_II_conserved(tr, mp_t, fhrg, D0_fm=1.0, deta=1.0, n_k=13, k_max=12.0, n_steps=50, oz_factor=False)
            ii4.append(ie.max_entropy_proton_factorial_cumulants(r2["dH2"], r2["dH3"], r2["dH4"], hr_cp)["w4p"])
        fe, fa, fb, fi = [extract_features(mus_t, np.array(x)) for x in (eq4, ia4, ib4, ii4)]
        results["scans"][tag] = {
            "mu": mus_t.tolist(), "traj_type": ttype,
            "eq_w4": eq4, "eq_w4_dh3sub": eq4_b, "Ia_w4": ia4, "Ib_w4": ib4, "II_w4": ii4,
            "eq_feat": fe, "Ia_feat": fa, "Ib_feat": fb, "II_feat": fi,
        }
        print(f"  {tag:16s} ({ttype[:4]}): EQ=[{fe['dip_val']:+.3f}@{fe['dip_mu']:.0f},{fe['peak_val']:+.3f}@{fe['peak_mu']:.0f}] | Ia=[{fa['dip_val']:+.3f}@{fa['dip_mu']:.0f},{fa['peak_val']:+.3f}@{fa['peak_mu']:.0f}] | Ib=[{fb['dip_val']:+.3f}@{fb['dip_mu']:.0f},{fb['peak_val']:+.3f}@{fb['peak_mu']:.0f}] | II=[{fi['dip_val']:+.3f}@{fi['dip_mu']:.0f},{fi['peak_val']:+.3f}@{fi['peak_mu']:.0f}]")

    # ------------------------------------------------------------------
    # 3. Also test local (T_f, mu_f) HRG + exact quadratic map derivatives
    #    at (w=1, rho=1, dTf=4) and (w=5, rho=0.5, dTf=4)!
    # ------------------------------------------------------------------
    print("\n=== [3] LOCAL HRG + FULL QUADRATIC MAP DERIVATIVES (w=1, rho=1, dTf=4) ===")
    eq4_l, ia4_l, ii4_l = [], [], []
    for m, tr in zip(mus_scan, trajs_11_iso):
        Tf = ie.T_crossover(m, mp_11) - 4.0
        hr_l = fhrg.cumulants(m, Tf)
        sg_l = ie.singular_cumulants(m, Tf, mp_11, use_beta_c=False, linear_map_derivatives=False)
        eq4_l.append(ie.max_entropy_proton_factorial_cumulants(sg_l["dH2"], sg_l["dH3"], sg_l["dH4"], hr_l)["w4p"])
        d2a, d3a, d4a, _ = evolve_model_I(tr, mp_11, fhrg, tau_0=0.5, z_dyn=3.0, mode="isotropic", sing_mode="local", evolve_total=True)
        ia4_l.append(ie.max_entropy_proton_factorial_cumulants(d2a, d3a, d4a, hr_l)["w4p"])
        r2 = evolve_model_II_conserved(tr, mp_11, fhrg, D0_fm=1.0, deta=1.0, n_k=13, k_max=12.0, n_steps=50, sing_mode="local", oz_factor=False)
        ii4_l.append(ie.max_entropy_proton_factorial_cumulants(r2["dH2"], r2["dH3"], r2["dH4"], hr_l)["w4p"])
    fl_e, fl_a, fl_i = [extract_features(mus_scan, np.array(x)) for x in (eq4_l, ia4_l, ii4_l)]
    results["local_hrg_w1_rho1_dTf4"] = {"mu": mus_scan.tolist(), "eq_w4": eq4_l, "Ia_w4": ia4_l, "II_w4": ii4_l, "eq_feat": fl_e, "Ia_feat": fl_a, "II_feat": fl_i}
    print(f"  LOCAL w1_r1: EQ=[{fl_e['dip_val']:+.3f}@{fl_e['dip_mu']:.0f},{fl_e['peak_val']:+.3f}@{fl_e['peak_mu']:.0f}] | Ia=[{fl_a['dip_val']:+.3f}@{fl_a['dip_mu']:.0f},{fl_a['peak_val']:+.3f}@{fl_a['peak_mu']:.0f}] | II=[{fl_i['dip_val']:+.3f}@{fl_i['dip_mu']:.0f},{fl_i['peak_val']:+.3f}@{fl_i['peak_mu']:.0f}]")

    # ------------------------------------------------------------------
    # 4. Exact 1D Non-Gaussian Fokker-Planck PDE Check (loop/non-tree test!)
    # ------------------------------------------------------------------
    print("\n=== [4] EXACT 1D NONLINEAR FOKKER-PLANCK PDE vs TREE-LEVEL ODEs ===")
    fp_checks = []
    for mu_pt in [475.0, 555.0]:
        tr_pt = build_trajectory(mu_pt, ie.T_crossover(mu_pt, mp_11) - 4.0, mp_11, fhrg, traj_type="hrg_isentrope", n_pts=120)
        for V_r in [5.0, 20.0, 80.0]:
            fpc = run_exact_1d_fp_check(tr_pt, mp_11, tau_0=0.5, z_dyn=3.0, V_corr_ratio=V_r, n_grid=241, n_steps=250)
            fpc["mu_f"] = mu_pt
            fp_checks.append(fpc)
            print(f"  mu={mu_pt:.0f}, V_eff={V_r:4.0f}: FP ratio={np.round(fpc['fp_ratio'], 4)} | tree ratio={np.round(fpc['tree_ratio'], 4)} | eq c4 FP={fpc['fp_eq'][2]:+.3e} vs tree={fpc['tree_eq'][2]:+.3e}")
    results["fp_1d_checks"] = fp_checks

    # ------------------------------------------------------------------
    # 5. Convergence Tables (run ONE size/order beyond what we rely on!)
    # ------------------------------------------------------------------
    print("\n=== [5] CONVERGENCE TABLES ===")
    tr_dip = build_trajectory(475.0, ie.T_crossover(475.0, mp_11) - 4.0, mp_11, fhrg, traj_type="hrg_isentrope", n_pts=160)
    tr_pk = build_trajectory(555.0, ie.T_crossover(555.0, mp_11) - 4.0, mp_11, fhrg, traj_type="hrg_isentrope", n_pts=160)

    conv_I = []
    for n_pts, rtol, msf in [(60, 1e-6, 0.05), (120, 1e-8, 0.02), (240, 1e-10, 0.01), (480, 1e-11, 0.005)]:
        trd = build_trajectory(475.0, ie.T_crossover(475.0, mp_11) - 4.0, mp_11, fhrg, n_pts=n_pts)
        trp = build_trajectory(555.0, ie.T_crossover(555.0, mp_11) - 4.0, mp_11, fhrg, n_pts=n_pts)
        d2, d3, d4, _ = evolve_model_I(trd, mp_11, fhrg, tau_0=0.5, rtol=rtol, atol=rtol*1e-2, max_step_frac=msf)
        wd = ie.max_entropy_proton_factorial_cumulants(d2, d3, d4, hr_cp)["w4p"]
        p2, p3, p4, _ = evolve_model_I(trp, mp_11, fhrg, tau_0=0.5, rtol=rtol, atol=rtol*1e-2, max_step_frac=msf)
        wp = ie.max_entropy_proton_factorial_cumulants(p2, p3, p4, hr_cp)["w4p"]
        conv_I.append({"n_pts": n_pts, "rtol": rtol, "w4_dip_475": wd, "w4_pk_555": wp})
        print(f"  Model I conv (n_pts={n_pts:3d}, rtol={rtol:.0e}): w4(475)={wd:+.8f}, w4(555)={wp:+.8f}")

    conv_II = []
    for n_k, k_max, n_st in [(9, 9.0, 40), (13, 12.0, 60), (17, 16.0, 100), (21, 20.0, 150)]:
        rd = evolve_model_II_conserved(tr_dip, mp_11, fhrg, D0_fm=1.0, deta=1.0, n_k=n_k, k_max=k_max, n_steps=n_st, oz_factor=False)
        rp = evolve_model_II_conserved(tr_pk, mp_11, fhrg, D0_fm=1.0, deta=1.0, n_k=n_k, k_max=k_max, n_steps=n_st, oz_factor=False)
        wd = ie.max_entropy_proton_factorial_cumulants(rd["dH2"], rd["dH3"], rd["dH4"], hr_cp)["w4p"]
        wp = ie.max_entropy_proton_factorial_cumulants(rp["dH2"], rp["dH3"], rp["dH4"], hr_cp)["w4p"]
        conv_II.append({"n_k": n_k, "k_max": k_max, "n_steps": n_st, "w4_dip_475": wd, "w4_pk_555": wp, "R2_555": rp["R2"], "R3_555": rp["R3"], "R4_555": rp["R4"], "cons_err": rp["cons_err_k0"]})
        print(f"  Model II conv (n_k={n_k:2d}, kmax={k_max:4.1f}, nst={n_st:3d}): w4(475)={wd:+.6f}, w4(555)={wp:+.6f}, R=({rp['R2']:.4f},{rp['R3']:.4f},{rp['R4']:.4f}), k0err={rp['cons_err_k0']:.1e}")

    conv_FP = []
    for ng, nst in [(161, 150), (241, 250), (361, 400)]:
        fpc = run_exact_1d_fp_check(tr_pk, mp_11, tau_0=0.5, z_dyn=3.0, V_corr_ratio=20.0, n_grid=ng, n_steps=nst)
        conv_FP.append({"n_grid": ng, "n_steps": nst, "fp_ratio": fpc["fp_ratio"], "fp_noneq_c4": fpc["fp_noneq"][2]})
        print(f"  FP 1D conv (n_grid={ng:3d}, n_st={nst:3d}): c4={fpc['fp_noneq'][2]:+.8e}, ratios={np.round(fpc['fp_ratio'], 6)}")

    results["convergence"] = {"model_I": conv_I, "model_II": conv_II, "fp_1d": conv_FP}

    # Save exact data for verification and packaging
    out_json = os.path.join(OUT_DIR, "pc015336_results.json")
    with open(out_json, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved {out_json}. Total elapsed: {time.time() - t_start:.1f}s")


if __name__ == "__main__":
    main()

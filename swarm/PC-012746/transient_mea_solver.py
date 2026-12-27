"""1D finite-volume transient PDE solver for a two-phase,
non-isothermal, AEM zero-gap CO2 electrolyzer (AEM + CL + DM + dynamic CH).

Transient model based on Heydari et al., Chem. Eng. J. 532 (2026) 174240
(Eqs. 1-78). Uses strict SI units throughout.

State vector layout:
  [0 : n_ion]                  mu_w      [J mol^-1]   in AEM + CL ionomer
  [n_ion : 6*n_ion]            c_j       [mol m^-3]   5 dissolved species (CO2, H+, OH-, HCO3-, CO3^2-)
  [6*n_ion : 7*n_ion]          phi_L     [V]          electrolyte potential (cathode solid phi_S_cat = 0)
  [7*n_ion : 7*n_ion + n_por]  s         [-]          liquid saturation in CL + DM
  [... : ... + 4*n_por]        n_G       [mol m^-3]   conserved bulk gas molar density eps_G*c_G (CO2, H2O, CO, H2)
  [... : ... + n_tot]          T         [K]          temperature in AEM + CL + DM
  [... : ... + 4]              c_G_CH    [mol m^-3]   gas concentrations in cathode channel
  [-1]                         M_L_CH    [mol m^-2]   liquid water film hold-up in cathode channel
"""

from __future__ import annotations
import math
from dataclasses import dataclass
import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import lil_matrix
from scipy.special import erf

from model_params import (
    ModelParams,
    F, R, P_REF, T_REF,
    M_H2O, MOLAR_MASSES_GAS, FULLER_V,
    V_W, RHO_W, GAMMA_W, DH_VAP_W,
    ION_Z, D_WATER_298, D_K_298, M_ION, M_K,
    DH_RXN, DS_RXN,
)


# ---------------------------------------------------------------------------
# Thermophysical correlations (smooth C^inf helpers for robust Newton/BDF)
# ---------------------------------------------------------------------------

def _softplus(x, eps: float):
    z = np.asarray(x, dtype=float) / eps
    return np.where(z > 30.0, x, eps * np.log1p(np.exp(np.clip(z, -50.0, 30.0))))


def _sigmoid(x, eps: float):
    z = np.clip(np.asarray(x, dtype=float) / eps, -50.0, 50.0)
    return 1.0 / (1.0 + np.exp(-z))


def p_sat_water(T):
    Tc = np.asarray(T, dtype=float) - 273.15
    return 611.21 * np.exp((18.678 - Tc / 234.5) * (Tc / (257.14 + Tc)))


def mu_water_dyn(T):
    T = np.asarray(T, dtype=float)
    return 2.414e-5 * 10.0 ** (247.8 / np.maximum(T - 140.0, 50.0))


def mu_gas_dyn(T):
    T = np.asarray(T, dtype=float)
    return 1.48e-5 * (T / 298.15) ** 0.78


def henry_CO2(T, mult: float = 1.0):
    T = np.asarray(T, dtype=float)
    return mult * 3.35e-4 * np.exp(2400.0 * (1.0 / T - 1.0 / T_REF))


def buffer_constants(T: np.ndarray, p: ModelParams):
    """Forward/backward rate constants for R1..R5 in SI (Wegscheider-consistent)."""
    T = np.asarray(T, dtype=float)
    K = np.empty((5,) + T.shape, dtype=float)
    for n in range(5):
        K[n] = np.exp(DS_RXN[n] / R - DH_RXN[n] / (R * T))
    if not p.buffers_enabled:
        z = np.zeros_like(K)
        return z, z.copy(), K

    fs = p.k1_k3_fast_scale
    kb1 = np.full_like(T, fs * 1.4e8)                          # m^3 mol^-1 s^-1
    kf1 = K[0] * kb1                                            # mol m^-3 s^-1
    kf2 = 0.0371 * np.exp(-6300.0 * (1.0 / T - 1.0 / T_REF))   # s^-1 (physical slow CO2 hydration)
    kb2 = kf2 / K[1]                                            # m^3 mol^-1 s^-1
    kf3 = np.full_like(T, fs * 2.3)                             # s^-1
    kb3 = kf3 / K[2]                                            # m^3 mol^-1 s^-1
    # Pinsent et al. (1956): log10(k4 [M^-1 s^-1]) = 13.635 - 2895 / T
    kf4 = p.k4_mult * (10.0 ** (13.635 - 2895.0 / T)) / 1000.0  # m^3 mol^-1 s^-1
    kb4 = kf4 / K[3]                                            # s^-1
    kf5 = np.full_like(T, p.k5_mult * 6.0e6)                    # m^3 mol^-1 s^-1
    kb5 = kf5 / K[4]                                            # s^-1
    return np.array([kf1, kf2, kf3, kf4, kf5]), np.array([kb1, kb2, kb3, kb4, kb5]), K


def binary_gas_diffusivity_matrix(T: np.ndarray, p_G: np.ndarray) -> np.ndarray:
    n_por = len(T)
    p_atm = np.maximum(p_G, 1e3) / P_REF
    D = np.zeros((4, 4, n_por), dtype=float)
    pref = 1.0e-7 * (T ** 1.75) / p_atm
    for i in range(4):
        Mi = MOLAR_MASSES_GAS[i] * 1000.0
        vi = FULLER_V[i] ** (1.0 / 3.0)
        for j in range(i + 1, 4):
            Mj = MOLAR_MASSES_GAS[j] * 1000.0
            vj = FULLER_V[j] ** (1.0 / 3.0)
            dij = pref * math.sqrt(1.0 / Mi + 1.0 / Mj) / ((vi + vj) ** 2)
            D[i, j] = dij
            D[j, i] = dij
    return D


def membrane_water_state(mu_w: np.ndarray, T: np.ndarray, p: ModelParams):
    """Heydari (2026) Eqs. (43)-(44), (49)-(56), (60)-(61) with smooth C^inf transition at p_M=0."""
    eps_mu = 0.05
    mu_shift = mu_w + V_W * P_REF
    p_M = _softplus(mu_shift, eps_mu) / V_W
    a_w = np.exp(-_softplus(-mu_shift, eps_mu) / (R * T))
    a_w_clip = np.clip(a_w, 1e-6, 1.0)

    theta_rad = math.radians(p.theta_M_deg)
    num = -2.0 * GAMMA_W * math.cos(theta_rad)
    r_c = num / np.maximum(p_M, 1.0)
    r_0 = p.r_pore_M_scale
    inv_sig = 1.0 / (p.sigma_pore_M * math.sqrt(2.0))
    S_M = 0.5 * (1.0 - erf((np.log(np.maximum(r_c, 1e-18)) - math.log(r_0)) * inv_sig))

    a0, a1, a2, a3 = p.lambda_V_coeffs
    lam_V = a0 + a1 * a_w_clip + a2 * (a_w_clip ** 2) + a3 * (a_w_clip ** 3)
    lam = S_M * p.lambda_L + (1.0 - S_M) * lam_V

    V_M = p.V_M
    denom = V_M + lam * V_W
    eps_w = lam * V_W / denom
    x_w = lam / (1.0 + lam)
    kap = p.kappa_w_comp
    c_w = (lam / denom) * (1.0 + kap * (p_M - P_REF))

    # Partial derivative dc_w / dmu_w at fixed T, away from numerical floors
    sig_pos = _sigmoid(mu_shift, eps_mu)        # d(softplus(mu_shift))/dmu
    sig_neg = _sigmoid(-mu_shift, eps_mu)       # d(softplus(-mu_shift))/d(-mu)
    dpM_dmu = sig_pos / V_W
    daw_dmu = a_w * sig_neg / (R * T)
    # dS_M/dp_M = -0.5 * (2/sqrt(pi)) * exp(-arg^2) * d(arg)/dp_M; d(ln(r_c))/dp_M = -1/p_M
    arg_erf = (np.log(np.maximum(r_c, 1e-18)) - math.log(r_0)) * inv_sig
    dSM_dpM = (inv_sig / math.sqrt(math.pi)) * np.exp(-np.clip(arg_erf * arg_erf, 0.0, 100.0)) / np.maximum(p_M, 1.0)
    dSM_dmu = dSM_dpM * dpM_dmu
    dlamV_daw = a1 + 2.0 * a2 * a_w_clip + 3.0 * a3 * (a_w_clip ** 2)
    dlam_dmu = (p.lambda_L - lam_V) * dSM_dmu + (1.0 - S_M) * dlamV_daw * daw_dmu
    # d(lam/(V_M + lam*V_W))/dlam = V_M / (V_M + lam*V_W)^2
    c_w0 = lam / denom
    dcw_dmu = (V_M / (denom * denom)) * dlam_dmu * (1.0 + kap * (p_M - P_REF)) + c_w0 * kap * dpM_dmu
    dcw_dmu = np.maximum(dcw_dmu, 1e-10)

    T_fac = np.exp(-2000.0 * (1.0 / T - 1.0 / T_REF))
    alpha_L = p.alpha_scale * p.alpha_L_base * (eps_w / p.eps_w_max) ** 2 * (mu_water_dyn(293.15) / mu_water_dyn(T))
    f_V_hyd = np.clip(lam / 13.0, 0.08, 1.5)
    alpha_V = p.alpha_scale * p.alpha_V_base * f_V_hyd * T_fac * (293.15 / T)
    alpha_eff = S_M * alpha_L + (1.0 - S_M) * alpha_V
    xi_A = p.xi_scale * (p.xi_L_base * S_M + p.xi_V_base * (1.0 - S_M))
    return p_M, a_w, S_M, lam, eps_w, x_w, c_w, dcw_dmu, alpha_eff, xi_A


def cap_pressure(s: np.ndarray, is_DM: np.ndarray, p: ModelParams) -> np.ndarray:
    """Smooth capillary retention curve p_cap = p_L - p_G [Pa] (Zenyuk 2015 style)."""
    s_c = np.clip(s, 0.005, 0.99)
    pc_CL = p.p_c0_CL * ((s_c - p.s_0_CL) + 0.04 * (np.log(s_c / p.s_0_CL) - np.log((1.0 - s_c) / (1.0 - p.s_0_CL))))
    s_pos = _softplus(s - p.s_res_DM, 0.01)
    pc_DM = p.p_c0_DM * (s_pos ** p.pc_exp_DM) + p.p_c_shift_DM * (s_pos / (s_pos + 0.05))
    return np.where(is_DM, pc_DM, pc_CL)


_DONNAN_CACHE: dict = {}


def donnan_anode_bc(T_an: float, p: ModelParams):
    """Donnan-equilibrated anode/AEM concentrations (Heydari Eq. 76), cached to 1e-4 K."""
    key = (round(T_an, 4), p.c_KHCO3_an, p.c_KOH_an, p.V_M, p.lambda_L, p.buffers_enabled)
    hit = _DONNAN_CACHE.get(key)
    if hit is not None:
        return hit
    K = np.array([math.exp(DS_RXN[n] / R - DH_RXN[n] / (R * T_an)) for n in range(5)])
    K1, K2, K3 = K[0], K[1], K[2]
    if p.c_KOH_an > 0.0:
        cK_E = p.c_KOH_an
        c_OH_E = cK_E
        c_H_E = K1 / c_OH_E
        c_HCO3_E = 1.0e-3
        c_CO3_E = K3 * c_HCO3_E / c_H_E
        c_CO2_E = c_H_E * c_HCO3_E / K2
    else:
        cK_E = p.c_KHCO3_an
        def f_en(pH):
            cH = 10.0 ** (-pH) * 1000.0
            cOH = K1 / cH
            denom = cH * cH + K2 * cH + K2 * K3
            return cK_E + cH - cOH - cK_E * (K2 * cH + 2.0 * K2 * K3) / denom
        lo, hi = 6.0, 11.0
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if f_en(mid) > 0:
                lo = mid
            else:
                hi = mid
        c_H_E = 10.0 ** (-0.5 * (lo + hi)) * 1000.0
        c_OH_E = K1 / c_H_E
        denom = c_H_E * c_H_E + K2 * c_H_E + K2 * K3
        c_CO2_E = cK_E * (c_H_E * c_H_E) / denom
        c_HCO3_E = cK_E * (K2 * c_H_E) / denom
        c_CO3_E = cK_E * (K2 * K3) / denom

    c_M = 1.0 / (p.V_M + p.lambda_L * V_W)
    lo, hi = 1.0, 1e6
    def f_don(y):
        return c_M + (cK_E + c_H_E) / y - (c_OH_E + c_HCO3_E) * y - 2.0 * c_CO3_E * y * y
    while f_don(hi) > 0:
        hi *= 10.0
    for _ in range(80):
        mid = math.sqrt(lo * hi)
        if f_don(mid) > 0:
            lo = mid
        else:
            hi = mid
    y_D = math.sqrt(lo * hi)
    c_M_bc = np.array([c_CO2_E, c_H_E / y_D, c_OH_E * y_D, c_HCO3_E * y_D, c_CO3_E * y_D * y_D], dtype=float)
    cK_bc = cK_E / y_D
    dphi_D = (R * T_an / F) * math.log(y_D)
    res = (c_M_bc, cK_bc, dphi_D, np.array([c_CO2_E, c_H_E, c_OH_E, c_HCO3_E, c_CO3_E]))
    if len(_DONNAN_CACHE) > 20000:
        _DONNAN_CACHE.clear()
    _DONNAN_CACHE[key] = res
    return res


@dataclass
class Grid:
    n_M: int; n_CL: int; n_DM: int
    dx_M: float; dx_CL: float; dx_DM: float
    x: np.ndarray; dx: np.ndarray; x_faces: np.ndarray
    n_ion: int; n_por: int; n_tot: int
    is_DM: np.ndarray; eps_I: np.ndarray; eps_p_eff: np.ndarray
    k_sat: np.ndarray; r_pore: np.ndarray; s_res: np.ndarray
    rhoCp: np.ndarray; k_T_S: np.ndarray; C_dl_vol: np.ndarray

    @classmethod
    def build(cls, p: ModelParams, n_M: int = 20, n_CL: int = 10, n_DM: int = 20, graded: bool = False, stretch: float = 4.0) -> "Grid":
        if graded:
            # Exponentially cluster cells toward the AEM/CL interface (x = L_M) to resolve the
            # sub-micron CO2 + OH- reaction-diffusion boundary layer delta_R4 ~ sqrt(D_CO2/(k4*c_OH)).
            u_M = np.linspace(0.0, 1.0, n_M + 1)
            f_M = 1.0 - (np.exp(stretch * (1.0 - u_M)) - 1.0) / (math.exp(stretch) - 1.0)
            xf_M = p.L_M * f_M
            u_CL = np.linspace(0.0, 1.0, n_CL + 1)
            f_CL = (np.exp(stretch * u_CL) - 1.0) / (math.exp(stretch) - 1.0)
            xf_CL = p.L_M + p.L_CL * f_CL
            xf_DM = np.linspace(p.L_M + p.L_CL, p.L_tot, n_DM + 1)
            x_faces = np.concatenate([xf_M, xf_CL[1:], xf_DM[1:]])
            dx = np.diff(x_faces)
            dx_M, dx_CL, dx_DM = float(dx[n_M - 1]), float(dx[n_M]), float(dx[-1])
        else:
            dx_M = p.L_M / n_M
            dx_CL = p.L_CL / n_CL
            dx_DM = p.L_DM / n_DM
            dx = np.concatenate([np.full(n_M, dx_M), np.full(n_CL, dx_CL), np.full(n_DM, dx_DM)])
            x_faces = np.concatenate([[0.0], np.cumsum(dx)])
        x = 0.5 * (x_faces[:-1] + x_faces[1:])
        n_ion = n_M + n_CL; n_por = n_CL + n_DM; n_tot = n_M + n_CL + n_DM
        is_DM = np.concatenate([np.zeros(n_CL, dtype=bool), np.ones(n_DM, dtype=bool)])
        eps_I = np.concatenate([np.ones(n_M), np.full(n_CL, p.eps_I_CL)])
        eps_p_eff = np.concatenate([np.full(n_CL, p.eps_pore_CL), np.full(n_DM, p.eps0_DM)])
        k_sat = np.where(is_DM, p.k_sat_DM, p.k_sat_CL)
        r_pore = np.where(is_DM, p.r_pore_DM, p.r_pore_CL)
        s_res = np.where(is_DM, p.s_res_DM, p.s_res_CL)
        rhoCp = np.concatenate([np.full(n_M, p.rhoCp_M), np.full(n_CL, p.rhoCp_CL), np.full(n_DM, p.rhoCp_DM)])
        if p.C_th_extra_per_area > 0.0:
            rhoCp = rhoCp + p.C_th_extra_per_area / p.L_tot
        k_T_S = np.concatenate([np.zeros(n_M), np.full(n_CL, p.k_T_S_CL), np.full(n_DM, p.k_T_S_DM)])
        C_dl_vol = np.concatenate([np.full(n_M, p.C_geom_area_M / p.L_M), np.full(n_CL, p.C_dl_area_CL / p.L_CL)])
        return cls(
            n_M=n_M, n_CL=n_CL, n_DM=n_DM, dx_M=dx_M, dx_CL=dx_CL, dx_DM=dx_DM,
            x=x, dx=dx, x_faces=x_faces, n_ion=n_ion, n_por=n_por, n_tot=n_tot,
            is_DM=is_DM, eps_I=eps_I, eps_p_eff=eps_p_eff, k_sat=k_sat, r_pore=r_pore,
            s_res=s_res, rhoCp=rhoCp, k_T_S=k_T_S, C_dl_vol=C_dl_vol,
        )


def _harm_face(aL: np.ndarray, aR: np.ndarray, dxL: np.ndarray, dxR: np.ndarray) -> np.ndarray:
    return (dxL + dxR) / (dxL / np.maximum(aL, 1e-30) + dxR / np.maximum(aR, 1e-30))


class TransientMEASolver:
    def __init__(self, p: ModelParams, n_M: int = 20, n_CL: int = 10, n_DM: int = 20, graded: bool = False, stretch: float = 4.0):
        self.p = p
        self.g = Grid.build(p, n_M, n_CL, n_DM, graded=graded, stretch=stretch)
        n_ion, n_por, n_tot = self.g.n_ion, self.g.n_por, self.g.n_tot

        o = 0
        self.sl_mu = slice(o, o + n_ion); o += n_ion
        self.sl_c  = slice(o, o + 5 * n_ion); o += 5 * n_ion
        self.sl_phi = slice(o, o + n_ion); o += n_ion
        self.sl_s  = slice(o, o + n_por); o += n_por
        self.sl_nG = slice(o, o + 4 * n_por); o += 4 * n_por
        self.sl_T  = slice(o, o + n_tot); o += n_tot
        self.sl_CH = slice(o, o + 4); o += 4
        self.idx_ML = o; o += 1
        self.n_state = o

        M_M = 1.0 / p.IEC
        self._psi_fac = np.array([
            ((1.0 / (1.0 / M_ION[j] + 1.0 / M_M)) / (1.0 / (1.0 / M_ION[j] + 1.0 / M_H2O))) ** 0.5
            * ((p.V_M / V_W) ** (2.0 / 3.0))
            for j in range(5)
        ])
        self._psi_fac_K = (
            ((1.0 / (1.0 / M_K + 1.0 / M_M)) / (1.0 / (1.0 / M_K + 1.0 / M_H2O))) ** 0.5
            * ((p.V_M / V_W) ** (2.0 / 3.0))
        )
        self._z_arr = np.array(ION_Z)[:, None]
        self._M_gas = np.array(MOLAR_MASSES_GAS)[:, None]
        self._jac_sp = self._build_jac_sparsity()

    def unpack(self, y: np.ndarray):
        n_ion, n_por = self.g.n_ion, self.g.n_por
        return (
            y[self.sl_mu],
            y[self.sl_c].reshape(5, n_ion),
            y[self.sl_phi],
            y[self.sl_s],
            y[self.sl_nG].reshape(4, n_por),
            y[self.sl_T],
            y[self.sl_CH],
            y[self.idx_ML],
        )

    def pack(self, mu_w, c_ion, phi_L, s, n_G, T, c_CH, M_L_CH) -> np.ndarray:
        return np.concatenate([
            mu_w.ravel(), c_ion.ravel(), phi_L.ravel(), s.ravel(), n_G.ravel(),
            T.ravel(), c_CH.ravel(), np.array([float(M_L_CH)]),
        ])

    def initial_equilibrium_state(self, s_init_CL: float = 0.30, s_init_DM: float = 0.02, M_L_CH_init: float = 0.0) -> np.ndarray:
        p, g = self.p, self.g
        T = np.full(g.n_tot, p.T_op, dtype=float)
        mu_w = np.zeros(g.n_ion, dtype=float)
        c_bc, _, _, _ = donnan_anode_bc(p.T_op, p)
        c_ion = np.repeat(c_bc[:, None], g.n_ion, axis=1)
        # Initial guess only. This is not a current-conditioned or open-circuit solution.
        pH0 = -math.log10(max(c_bc[1], 1e-16) / 1000.0)
        Eeq0 = p.E0_COER - (2.303 * R * p.T_op / F) * pH0
        phi_L = np.full(g.n_ion, -Eeq0 + 0.5, dtype=float)
        s = np.where(g.is_DM, s_init_DM, s_init_CL)
        p_sat0 = float(p_sat_water(p.T_op))
        c_w_in = p.RH_in * p_sat0 / (R * p.T_op)
        c_tot = p.p_G_CH / (R * p.T_op)
        c_CO2_in = max(c_tot - c_w_in, 1e-6) * p.y_CO2_in_dry
        c_CH = np.array([c_CO2_in, c_w_in, 0.0, 0.0], dtype=float)
        eps_G = g.eps_p_eff * np.maximum(1.0 - s, 1e-3)
        n_G = c_CH[:, None] * eps_G[None, :]
        return self.pack(mu_w, c_ion, phi_L, s, n_G, T, c_CH, M_L_CH_init)

    def _ion_diffusivities(self, lam: np.ndarray, eps_w: np.ndarray, x_w: np.ndarray, T: np.ndarray):
        p, g = self.p, self.g
        T_fac = (T / T_REF) * (mu_water_dyn(T_REF) / mu_water_dyn(T))
        lam_pos = np.maximum(lam, 0.5)
        eps_w_pos = np.maximum(eps_w, 0.02)
        xw_pos = np.maximum(x_w, 0.05)
        geom = (eps_w_pos ** p.q_tort) * p.f_D_ion_scale
        cl_brugg = np.where(np.arange(g.n_ion) >= g.n_M, g.eps_I ** 1.5, 1.0)
        D_ion = np.empty((5, g.n_ion), dtype=float)
        for j in range(5):
            D_ion[j] = geom * cl_brugg * D_WATER_298[j] * T_fac / (xw_pos * (1.0 + self._psi_fac[j] / lam_pos))
        D_K = geom * cl_brugg * D_K_298 * T_fac / (xw_pos * (1.0 + self._psi_fac_K / lam_pos))
        return D_ion, D_K

    def evaluate_all(self, t: float, y: np.ndarray, i_app: float, RH_in: float | None = None, c_CO2_lim_mult: float | None = None):
        p, g = self.p, self.g
        if RH_in is None:
            RH_in = p.RH_in
        if c_CO2_lim_mult is None:
            c_CO2_lim_mult = p.c_CO2_limit_mult

        n_M, n_CL = g.n_M, g.n_CL
        n_ion, n_por, n_tot = g.n_ion, g.n_por, g.n_tot

        mu_w, c_ion, phi_L, s, n_G, T, c_CH, M_L_CH = self.unpack(y)
        T = np.clip(T, 250.0, 420.0)
        T_ion = T[:n_ion]
        T_por = T[n_M:]
        c_pos = np.maximum(c_ion, 1e-24)
        s_clip = np.clip(s, 0.0, 0.995)
        n_G_pos = np.maximum(n_G, 0.0)
        c_CH_pos = np.maximum(c_CH, 0.0)
        M_L_CH_pos = max(float(M_L_CH), 0.0)

        # 1. Membrane & CL ionomer water state
        p_M, a_w, S_M, lam, eps_w, x_w, c_w, dcw_dmu, alpha_eff, xi_A = membrane_water_state(mu_w, T_ion, p)
        alpha_eff_dom = np.where(np.arange(n_ion) >= n_M, alpha_eff * (g.eps_I ** 1.5), alpha_eff)

        # Fixed charge density (wet ionomer basis) & electroneutral K+
        c_M_cell = 1.0 / (p.V_M + np.maximum(lam, 1.0) * V_W)
        cK = np.maximum(-(c_M_cell + np.sum(self._z_arr * c_pos, axis=0)), 1e-12)

        # 2. Ionic diffusivities & Donnan anode BC
        D_ion, D_K = self._ion_diffusivities(lam, eps_w, x_w, T_ion)
        c_bc, cK_bc, dphi_D, c_E_an = donnan_anode_bc(float(T[0]), p)

        dx_ion = g.dx[:n_ion]
        dx0 = 0.5 * dx_ion[0]
        dxL = 0.5 * dx_ion[:-1]
        dxR = 0.5 * dx_ion[1:]
        dx_dist = dxL + dxR
        T_f = 0.5 * (T_ion[:-1] + T_ion[1:])
        dphi_f = phi_L[1:] - phi_L[:-1]

        # 3. Ionic fluxes N_j & ionic current i_L_f at faces 0..n_ion
        # A Bikerman-type term with smoothed denominator for ions only:
        #   N_j = -D_j * (dc_j/dx + (z_j F/RT) c_j dphi/dx + c_j/(c_max - c_tot) * dc_tot/dx)
        use_steric = (p.ion_mode == "steric")
        if use_steric:
            c_tot_ion = np.sum(c_pos[1:, :], axis=0) + cK
            c_tot_bc = float(np.sum(c_bc[1:]) + cK_bc)
            c_max = p.c_ion_max
            # Smooth positive solvent capacity (c_max - c_tot) with 200 mM transition for BDF stability
            c_free_cell = _softplus(c_max - c_tot_ion, 200.0)
            c_free_bc = float(_softplus(c_max - c_tot_bc, 200.0))
            c_free_0 = 0.5 * (c_free_bc + c_free_cell[0])
            dc_tot_0 = (c_tot_ion[0] - c_tot_bc) / dx0
            c_free_f = 0.5 * (c_free_cell[:-1] + c_free_cell[1:])
            dc_tot_f = (c_tot_ion[1:] - c_tot_ion[:-1]) / dx_dist
        else:
            c_free_0 = 1.0; dc_tot_0 = 0.0
            c_free_f = 1.0; dc_tot_f = 0.0

        N_ion = np.zeros((5, n_ion + 1), dtype=float)
        i_L_f = np.zeros(n_ion + 1, dtype=float)
        # Note: boundary face x=0 uses galvanostatic BC i_L(0) = i_app!
        sig_0 = 0.0
        idiff_0 = 0.0
        for j in range(5):
            zj = ION_Z[j]
            if zj != 0.0:
                c0 = 0.5 * (c_bc[j] + c_pos[j, 0])
                steric_0 = (c0 / c_free_0) * dc_tot_0 if use_steric else 0.0
                sig_0 += (F * F / (R * T_ion[0])) * (zj * zj) * D_ion[j, 0] * c0
                idiff_0 += -F * zj * D_ion[j, 0] * ((c_pos[j, 0] - c_bc[j]) / dx0 + steric_0)
        cK0 = 0.5 * (cK_bc + cK[0])
        steric_K0 = (cK0 / c_free_0) * dc_tot_0 if use_steric else 0.0
        sig_0 += (F * F / (R * T_ion[0])) * D_K[0] * cK0
        idiff_0 += -F * D_K[0] * ((cK[0] - cK_bc) / dx0 + steric_K0)
        if i_app > 1e-9:
            phi_L_an = phi_L[0] - (idiff_0 - i_app) * dx0 / max(sig_0, 1e-12)
            dphi_0 = phi_L[0] - phi_L_an
            i_L_f[0] = i_app
        else:
            # Open-circuit Dirichlet gauge phi_L(x=0) = 0 removes the Neumann-Neumann singular shift mode
            phi_L_an = 0.0
            dphi_0 = phi_L[0]
            i_L_f[0] = idiff_0 - sig_0 * (dphi_0 / dx0)

        for j in range(5):
            zj = ION_Z[j]
            c0 = 0.5 * (c_bc[j] + c_pos[j, 0])
            steric_0 = (c0 / c_free_0) * dc_tot_0 if (use_steric and zj != 0.0) else 0.0
            N_ion[j, 0] = -D_ion[j, 0] * ((c_pos[j, 0] - c_bc[j]) / dx0 + steric_0) - (zj * F / (R * T_ion[0])) * D_ion[j, 0] * c0 * (dphi_0 / dx0)
            Df = _harm_face(D_ion[j, :-1], D_ion[j, 1:], dxL, dxR)
            cf = 0.5 * (c_pos[j, :-1] + c_pos[j, 1:])
            steric_f = (cf / c_free_f) * dc_tot_f if (use_steric and zj != 0.0) else 0.0
            N_ion[j, 1:n_ion] = -Df * ((c_pos[j, 1:] - c_pos[j, :-1]) / dx_dist + steric_f) - (zj * F / (R * T_f)) * Df * cf * (dphi_f / dx_dist)
            if zj != 0.0:
                i_L_f[1:n_ion] += F * zj * N_ion[j, 1:n_ion]
        N_K = np.zeros(n_ion + 1, dtype=float)
        N_K[0] = -D_K[0] * ((cK[0] - cK_bc) / dx0 + steric_K0) - (F / (R * T_ion[0])) * D_K[0] * cK0 * (dphi_0 / dx0)
        DK_f = _harm_face(D_K[:-1], D_K[1:], dxL, dxR)
        cK_f = 0.5 * (cK[:-1] + cK[1:])
        steric_Kf = (cK_f / c_free_f) * dc_tot_f if use_steric else 0.0
        N_K[1:n_ion] = -DK_f * ((cK[1:] - cK[:-1]) / dx_dist + steric_Kf) - (F / (R * T_f)) * DK_f * cK_f * (dphi_f / dx_dist)
        i_L_f[1:n_ion] += F * N_K[1:n_ion]
        i_L_f[n_ion] = 0.0

        # 4. Cathode electrochemical kinetics in CL (cathode solid phi_S_cat = 0 -> eta = -phi_L - Eeq)
        T_CL = T_ion[n_M:]
        c_CO2_CL = np.maximum(c_pos[0, n_M:], 1e-12)
        c_H_CL = np.maximum(c_pos[1, n_M:], 1e-16)
        c_OH_CL = np.maximum(c_pos[2, n_M:], 1e-16)
        aw_CL = np.maximum(a_w[n_M:], 1e-6)
        s_CL = s_clip[:n_CL]
        pH_CL = -np.log10(c_H_CL / 1000.0)
        Eeq_COER = p.E0_COER - (2.303 * R * T_CL / F) * pH_CL
        Eeq_HER = p.E0_HER - (2.303 * R * T_CL / F) * pH_CL
        psi_CL = phi_L[n_M:]  # phi_L - phi_S_cat
        if i_app > 1e-9:
            i0_COER = p.i0_COER_298 * np.exp(-p.Ea_COER / R * (1.0 / T_CL - 1.0 / T_REF))
            i0_HER_b = p.i0_HER_base_298 * np.exp(-p.Ea_HER / R * (1.0 / T_CL - 1.0 / T_REF))
            i0_HER_a = p.i0_HER_acid_298 * np.exp(-p.Ea_HER / R * (1.0 / T_CL - 1.0 / T_REF))
            av_COER = p.a_v_CL * np.maximum(1.0 - s_CL, 1e-3)
            e1 = np.clip((p.alpha_c_COER * F / (R * T_CL)) * (psi_CL + Eeq_COER), -40.0, 45.0)
            e2 = np.clip((p.alpha_c_HER_base * F / (R * T_CL)) * (psi_CL + Eeq_HER), -40.0, 45.0)
            e3 = np.clip((p.alpha_c_HER_acid * F / (R * T_CL)) * (psi_CL + Eeq_HER), -40.0, 45.0)
            j_co = av_COER * i0_COER * ((c_CO2_CL / 1000.0) ** 1.5) * aw_CL * np.exp(e1)
            j_hb = p.a_v_CL * i0_HER_b * (aw_CL ** 2) * (c_OH_CL / 1000.0) * np.exp(e2)
            j_ha = p.a_v_CL * i0_HER_a * aw_CL * (c_H_CL / 1000.0) * np.exp(e3)
        else:
            j_co = np.zeros(n_CL, dtype=float)
            j_hb = np.zeros(n_CL, dtype=float)
            j_ha = np.zeros(n_CL, dtype=float)
        j_her = j_hb + j_ha

        # Charge conservation ODE for phi_L (quasi-static EDL relaxation, tau ~ 1e-4 s in CL, 1e-6 s in AEM)
        j_sink = np.zeros(n_ion, dtype=float)
        j_sink[n_M:] = j_co + j_her
        dphi_dt = (-(i_L_f[1:] - i_L_f[:-1]) / dx_ion - j_sink) / g.C_dl_vol

        # 5. Membrane + CL ionomer water flux N_w [mol m^-2 s^-1] (Heydari Eqs. 48, 66)
        N_w_diff = np.zeros(n_ion + 1, dtype=float)
        N_w_eod = np.zeros(n_ion + 1, dtype=float)
        N_w_Kdrag = np.zeros(n_ion + 1, dtype=float)
        N_w_diff[0] = -alpha_eff_dom[0] * mu_w[0] / dx0
        N_w_eod[0] = -xi_A[0] * i_L_f[0] / F
        N_w_Kdrag[0] = p.xi_K_drag * N_K[0]
        af = _harm_face(alpha_eff_dom[:-1], alpha_eff_dom[1:], dxL, dxR)
        xi_f = 0.5 * (xi_A[:-1] + xi_A[1:])
        N_w_diff[1:n_ion] = -af * (mu_w[1:] - mu_w[:-1]) / dx_dist
        N_w_eod[1:n_ion] = -xi_f * i_L_f[1:n_ion] / F
        N_w_Kdrag[1:n_ion] = p.xi_K_drag * N_K[1:n_ion]
        N_w = N_w_diff + N_w_eod + N_w_Kdrag

        # 6. Porous gas phase
        eps_G = g.eps_p_eff * np.maximum(1.0 - s_clip, 1e-3)
        c_G = n_G_pos / eps_G[None, :]
        c_G_tot = np.maximum(np.sum(c_G, axis=0), 1e-6)
        y_G = c_G / c_G_tot[None, :]
        p_G = R * T_por * c_G_tot
        M_mix = np.sum(y_G * self._M_gas, axis=0)
        rho_G = c_G_tot * M_mix
        omega_G = (c_G * self._M_gas) / np.maximum(rho_G[None, :], 1e-12)
        p_sat_por = p_sat_water(T_por)
        RH_por = (c_G[1] * R * T_por) / p_sat_por

        dx_por = g.dx[n_M:]
        mu_G = mu_gas_dyn(T_por)
        k_G_eff = g.k_sat * (np.maximum(1.0 - s_clip, 1e-3) ** 3)
        D_bin = binary_gas_diffusivity_matrix(T_por, p_G)
        D_G_eff = np.empty((4, n_por), dtype=float)
        for i in range(4):
            D_K_i = (2.0 * g.r_pore / 3.0) * np.sqrt(8.0 * R * T_por / (math.pi * MOLAR_MASSES_GAS[i]))
            denom_sm = np.zeros(n_por, dtype=float)
            for j in range(4):
                if j != i:
                    denom_sm += y_G[j] / np.maximum(D_bin[i, j], 1e-12)
            D_SM = np.where(denom_sm > 1e-12, (1.0 - omega_G[i]) / np.maximum(denom_sm, 1e-12), D_bin[i, (i + 1) % 4])
            D_G_eff[i] = (eps_G ** 1.5) / (1.0 / D_SM + 1.0 / D_K_i)

        N_G_diff = np.zeros((4, n_por + 1), dtype=float)
        N_G_conv = np.zeros((4, n_por + 1), dtype=float)
        dxLp = 0.5 * dx_por[:-1]
        dxRp = 0.5 * dx_por[1:]
        dxp_d = dxLp + dxRp
        kG_mu_f = _harm_face(k_G_eff[:-1] / mu_G[:-1], k_G_eff[1:] / mu_G[1:], dxLp, dxRp)
        u_G_int = -kG_mu_f * (p_G[1:] - p_G[:-1]) / dxp_d
        cG_tot_f = 0.5 * (c_G_tot[:-1] + c_G_tot[1:])
        for i in range(4):
            Df = _harm_face(D_G_eff[i, :-1], D_G_eff[i, 1:], dxLp, dxRp)
            N_G_diff[i, 1:n_por] = -cG_tot_f * Df * (y_G[i, 1:] - y_G[i, :-1]) / dxp_d
            N_G_conv[i, 1:n_por] = np.where(u_G_int >= 0.0, c_G[i, :-1], c_G[i, 1:]) * u_G_int
        dx_end = 0.5 * dx_por[-1]
        c_CH_tot = max(float(np.sum(c_CH_pos)), 1e-6)
        y_CH = c_CH_pos / c_CH_tot
        u_G_end = -(k_G_eff[-1] / mu_G[-1]) * (p.p_G_CH - p_G[-1]) / dx_end
        c_tot_end = 0.5 * (c_G_tot[-1] + c_CH_tot)
        for i in range(4):
            N_G_diff[i, n_por] = -c_tot_end * D_G_eff[i, -1] * (y_CH[i] - y_G[i, -1]) / dx_end
            N_G_conv[i, n_por] = (c_G[i, -1] if u_G_end >= 0.0 else c_CH_pos[i]) * u_G_end
        N_G_f = N_G_diff + N_G_conv

        # 7. Liquid capillary Darcy flow (EXACTLY ZERO mobile permeability when s <= s_res!)
        p_cap = cap_pressure(s_clip, g.is_DM, p)
        p_L = p_G + p_cap
        mu_L = mu_water_dyn(T_por)
        s_mob = np.maximum(s_clip - g.s_res, 0.0)
        k_L_eff = g.k_sat * (np.maximum(s_mob, 1e-4) ** 3)
        N_L_f = np.zeros(n_por + 1, dtype=float)
        kL_mu_f = _harm_face(k_L_eff[:-1] / mu_L[:-1], k_L_eff[1:] / mu_L[1:], dxLp, dxRp)
        # Upwind mobility gate so capillary flux cannot drain a cell below s_res
        dp_L = p_L[1:] - p_L[:-1]
        up_mob = np.where(dp_L <= 0.0, s_mob[:-1], s_mob[1:])
        mob_gate = (up_mob * up_mob) / (up_mob * up_mob + 1.0e-5)
        N_L_f[1:n_por] = -(RHO_W / M_H2O) * kL_mu_f * mob_gate * dp_L / dxp_d
        dp_break = _softplus(p_L[-1] - p.p_G_CH, 50.0)
        k_break = (1.0 / M_H2O) * ((s_mob[-1] * s_mob[-1]) / (s_mob[-1] * s_mob[-1] + 1.0e-4))
        k_break_lim = min(k_break, (RHO_W / M_H2O) * (k_L_eff[-1] / mu_L[-1]) / dx_end)
        N_L_f[n_por] = k_break_lim * dp_break

        # 8. Homogeneous buffer reactions R1..R5
        kf, kb, _ = buffer_constants(T_ion, p)
        cCO2, cH, cOH, cHCO3, cCO3 = c_pos[0], c_pos[1], c_pos[2], c_pos[3], c_pos[4]
        r_buf = np.empty((5, n_ion), dtype=float)
        r_buf[0] = kf[0] - kb[0] * cH * cOH
        r_buf[1] = kf[1] * cCO2 - kb[1] * cH * cHCO3
        r_buf[2] = kf[2] * cHCO3 - kb[2] * cH * cCO3
        r_buf[3] = kf[3] * cCO2 * cOH - kb[3] * cHCO3
        r_buf[4] = kf[4] * cHCO3 * cOH - kb[4] * cCO3
        R_B_ion = np.zeros((5, n_ion), dtype=float)
        R_B_ion[0] = g.eps_I * (-r_buf[1] - r_buf[3])
        R_B_ion[1] = g.eps_I * (r_buf[0] + r_buf[1] + r_buf[2])
        R_B_ion[2] = g.eps_I * (r_buf[0] - r_buf[3] - r_buf[4])
        R_B_ion[3] = g.eps_I * (r_buf[1] - r_buf[2] + r_buf[3] - r_buf[4])
        R_B_ion[4] = g.eps_I * (r_buf[2] + r_buf[4])
        R_B_w = g.eps_I * (-r_buf[0] - r_buf[1] + r_buf[4])

        # 9. Charge-transfer sources
        R_CT_ion = np.zeros((5, n_ion), dtype=float)
        R_CT_ion[0, n_M:] = -j_co / (2.0 * F)
        R_CT_ion[1, n_M:] = -j_ha / F
        R_CT_ion[2, n_M:] = (j_co + j_hb) / F
        R_CT_w = np.zeros(n_ion, dtype=float)
        R_CT_w[n_M:] = -(j_co / (2.0 * F) + j_hb / F)
        R_CT_gas = np.zeros((4, n_por), dtype=float)
        R_CT_gas[2, :n_CL] = j_co / (2.0 * F)
        R_CT_gas[3, :n_CL] = j_her / (2.0 * F)

        # 10. Phase transfer
        H_CO2_CL = henry_CO2(T_CL, mult=p.CO2_solubility_mult)
        p_CO2_CL = c_G[0, :n_CL] * R * T_CL * c_CO2_lim_mult
        av_COER = p.a_v_CL * np.maximum(1.0 - s_CL, 1e-3)
        R_PT_CO2_CL = av_COER * p.k_MT_CO2 * (p_CO2_CL * H_CO2_CL - c_pos[0, n_M:])
        R_PT_ion = np.zeros((5, n_ion), dtype=float)
        R_PT_ion[0, n_M:] = R_PT_CO2_CL

        R_w_GI_CL = p.a_v_CL * p.k_MT_V * (RH_por[:n_CL] - aw_CL)
        # Water L -> I in CL (Heydari Eq. 72; EXACTLY ZERO uptake when s_CL <= s_res_CL)
        dp_LI = p_L[:n_CL] - p_M[n_M:]
        s_ex = np.maximum(s_CL - g.s_res[:n_CL], 0.0)
        uptake_fac = (s_ex * s_ex) / (s_ex * s_ex + 4.0e-4)
        R_w_LI_CL = p.a_v_CL * (p.k_MT_L / (R * T_CL)) * (
            _softplus(dp_LI, 50.0) * uptake_fac - _softplus(-dp_LI, 50.0) * S_M[n_M:]
        )
        R_w_GI = np.zeros(n_ion, dtype=float); R_w_GI[n_M:] = R_w_GI_CL
        R_w_LI = np.zeros(n_ion, dtype=float); R_w_LI[n_M:] = R_w_LI_CL

        # Water G -> L in CL & DM (Heydari Eq. 73; EXACTLY ZERO evaporation when s <= s_res!)
        s_ex_all = np.maximum(s_clip - g.s_res, 0.0)
        evap_gate = ((s_ex_all * s_ex_all) / (s_ex_all * s_ex_all + 1.0e-4)) * _sigmoid(p_L, 100.0)
        R_w_GL = p.k_MT_GL * (_softplus(RH_por - 1.0, 0.002) - _softplus(1.0 - RH_por, 0.002) * evap_gate)
        R_PT_gas = np.zeros((4, n_por), dtype=float)
        R_PT_gas[0, :n_CL] = -R_PT_CO2_CL
        R_PT_gas[1, :] = -R_w_GL
        R_PT_gas[1, :n_CL] -= R_w_GI_CL

        # 11. Time derivatives. Ionomer storage uses the partial derivative
        # at fixed temperature; no explicit (dc_w/dT)_mu dT/dt term is used.
        dmu_dt = (-(N_w[1:] - N_w[:-1]) / dx_ion + R_CT_w + R_B_w + R_w_GI + R_w_LI) / (g.eps_I * dcw_dmu)
        dc_ion_dt = (-(N_ion[:, 1:] - N_ion[:, :-1]) / dx_ion[None, :] + R_CT_ion + R_B_ion + R_PT_ion) / g.eps_I[None, :]
        R_LI_por = np.zeros(n_por, dtype=float); R_LI_por[:n_CL] = R_w_LI_CL
        ds_dt = (-(N_L_f[1:] - N_L_f[:-1]) / dx_por + R_w_GL - R_LI_por) / (g.eps_p_eff * (RHO_W / M_H2O))
        dnG_dt = -(N_G_f[:, 1:] - N_G_f[:, :-1]) / dx_por[None, :] + R_CT_gas + R_PT_gas

        # 12. Heat transport
        k_T_M_all = eps_w * p.k_T_w + (1.0 - eps_w) * p.k_T_M_dry
        k_T_eff = np.empty(n_tot, dtype=float)
        k_T_eff[:n_M] = k_T_M_all[:n_M]
        eps_L_por = g.eps_p_eff * s_clip
        k_T_eff[n_M:n_ion] = g.k_T_S[n_M:n_ion] + eps_G[:n_CL] * p.k_T_G + eps_L_por[:n_CL] * p.k_T_w + g.eps_I[n_M:] * k_T_M_all[n_M:]
        k_T_eff[n_ion:] = g.k_T_S[n_ion:] + eps_G[n_CL:] * p.k_T_G + eps_L_por[n_CL:] * p.k_T_w

        if p.isothermal:
            dT_dt = np.zeros(n_tot, dtype=float)
        else:
            Q = np.zeros(n_tot, dtype=float)
            i_L_cell = 0.5 * (i_L_f[:-1] + i_L_f[1:])
            sig_cell = (F * F / (R * T_ion)) * D_K * cK
            for j in range(5):
                zj = ION_Z[j]
                if zj != 0.0:
                    sig_cell += (F * F / (R * T_ion)) * (zj * zj) * D_ion[j] * c_pos[j]
            Q[:n_ion] += (i_L_cell ** 2) / np.maximum(sig_cell, 1e-8)
            Q[n_M:n_ion] += ((i_app - i_L_cell[n_M:]) ** 2) / p.sigma_S_CL
            Q[n_ion:] += (i_app ** 2) / p.sigma_S_DM
            if i_app > 1e-9:
                eta_COER = -psi_CL - Eeq_COER
                eta_HER = -psi_CL - Eeq_HER
                Q[n_M:n_ion] += -j_co * eta_COER - j_her * eta_HER + j_co * p.Pi_COER + j_her * p.Pi_HER
            for n in range(5):
                Q[:n_ion] -= g.eps_I * DH_RXN[n] * r_buf[n]
            Q[n_M:] += DH_VAP_W * R_w_GL
            Q[n_M:n_ion] += DH_VAP_W * R_w_GI_CL

            q_T = np.zeros(n_tot + 1, dtype=float)
            q_T[0] = -p.h_T_an * (T[0] - p.T_op)
            if i_app > 1e-9:
                pH_an = -np.log10(max(c_E_an[1], 1e-16) / 1000.0)
                i0_OER = p.i0_OER_298 * math.exp(-p.Ea_OER / R * (1.0 / T[0] - 1.0 / T_REF))
                eta_OER = (R * T[0] / (p.alpha_a_OER * F)) * math.log(max(i_app / i0_OER, 1.0))
                q_T[0] += i_app * eta_OER + i_app * p.Pi_OER
            dxLT = 0.5 * g.dx[:-1]; dxRT = 0.5 * g.dx[1:]
            kTf = _harm_face(k_T_eff[:-1], k_T_eff[1:], dxLT, dxRT)
            q_T[1:n_tot] = -kTf * (T[1:] - T[:-1]) / (dxLT + dxRT)
            q_T[n_tot] = p.h_T_CH * (T[-1] - p.T_op)
            dT_dt = (-(q_T[1:] - q_T[:-1]) / g.dx + Q) / g.rhoCp

        # 13. Dynamic cathode gas channel (CH)
        p_sat_CH = float(p_sat_water(p.T_op))
        c_w_in = RH_in * p_sat_CH / (R * p.T_op)
        c_CO2_in = max(p.p_G_CH / (R * p.T_op) - c_w_in, 1e-6) * p.y_CO2_in_dry
        c_in = np.array([c_CO2_in, c_w_in, 0.0, 0.0], dtype=float)
        c_w_sat_CH = p_sat_CH / (R * p.T_op)
        film_gate = (M_L_CH_pos * M_L_CH_pos) / (M_L_CH_pos * M_L_CH_pos + 1.0e-8)
        R_evap_CH = p.k_evap_CH * (
            float(_softplus(c_w_sat_CH - c_CH_pos[1], 1e-4)) * film_gate
            - float(_softplus(c_CH_pos[1] - c_w_sat_CH, 1e-4))
        )
        dc_CH_dt = (c_in - c_CH_pos) / p.tau_res + N_G_f[:, n_por] / p.H_CH
        dc_CH_dt[1] += R_evap_CH / p.H_CH
        dML_CH_dt = N_L_f[n_por] - R_evap_CH - M_L_CH_pos / p.tau_drain

        dydt = self.pack(dmu_dt, dc_ion_dt, dphi_dt, ds_dt, dnG_dt, dT_dt, dc_CH_dt, dML_CH_dt)

        # Diagnostics
        pH_an = -np.log10(max(c_E_an[1], 1e-16) / 1000.0)
        Eeq_OER = p.E0_OER - (2.303 * R * T[0] / F) * pH_an
        if i_app > 1e-9:
            i0_OER = p.i0_OER_298 * math.exp(-p.Ea_OER / R * (1.0 / T[0] - 1.0 / T_REF))
            eta_OER = (R * T[0] / (p.alpha_a_OER * F)) * math.log(max(i_app / i0_OER, 1.0))
        else:
            eta_OER = 0.0
        V_cell = phi_L_an - dphi_D + Eeq_OER + eta_OER + i_app * p.R_contact

        I_CO = float(np.sum(g.dx[n_M:n_ion] * j_co))
        I_H2 = float(np.sum(g.dx[n_M:n_ion] * j_her))
        I_tot = I_CO + I_H2
        FE_CO = I_CO / I_tot if I_tot > 1e-9 else 0.0
        FE_H2 = I_H2 / I_tot if I_tot > 1e-9 else 0.0

        inv_I_M = float(np.sum(g.dx[:n_M] * g.eps_I[:n_M] * c_w[:n_M]))
        inv_I_CL = float(np.sum(g.dx[n_M:n_ion] * g.eps_I[n_M:] * c_w[n_M:]))
        inv_L_CL = float(np.sum(g.dx[n_M:n_ion] * g.eps_p_eff[:n_CL] * (RHO_W / M_H2O) * s_clip[:n_CL]))
        inv_L_DM = float(np.sum(g.dx[n_ion:] * g.eps_p_eff[n_CL:] * (RHO_W / M_H2O) * s_clip[n_CL:]))
        inv_V_CL = float(np.sum(g.dx[n_M:n_ion] * n_G_pos[1, :n_CL]))
        inv_V_DM = float(np.sum(g.dx[n_ion:] * n_G_pos[1, n_CL:]))
        inv_V_CH = p.H_CH * float(c_CH_pos[1])
        inv_L_CH = M_L_CH_pos

        diag = {
            "t": t, "i_app": i_app, "V_cell": V_cell, "FE_CO": FE_CO, "FE_H2": FE_H2,
            "I_tot_check": I_tot,
            "mu_w": mu_w, "p_M": p_M, "a_w": a_w, "S_M": S_M, "lam": lam, "c_w": c_w,
            "c_ion": c_pos, "cK": cK, "phi_L": phi_L, "c_bc": c_bc, "dphi_D": dphi_D,
            "s": s_clip, "p_L": p_L, "p_G": p_G, "p_cap": p_cap, "c_G": c_G, "RH_por": RH_por,
            "T": T, "c_CH": c_CH_pos, "RH_CH": float(c_CH_pos[1] * R * p.T_op / p_sat_CH), "M_L_CH": M_L_CH_pos,
            "N_w": N_w, "N_w_diff": N_w_diff, "N_w_eod": N_w_eod, "N_w_Kdrag": N_w_Kdrag,
            "N_ion": N_ion, "N_K": N_K, "i_L_f": i_L_f,
            "N_G_f": N_G_f, "N_G_diff": N_G_diff, "N_G_conv": N_G_conv, "N_L_f": N_L_f,
            "F_w_an": float(N_w[0]), "F_w_an_diff": float(N_w_diff[0]), "F_w_an_eod": float(N_w_eod[0]),
            "F_w_an_Kdrag": float(N_w_Kdrag[0]),
            "F_w_M_CL": float(N_w[n_M]), "F_w_M_CL_diff": float(N_w_diff[n_M]), "F_w_M_CL_eod": float(N_w_eod[n_M]),
            "F_w_DM_CH_vap": float(N_G_f[1, n_por]), "F_w_DM_CH_vap_diff": float(N_G_diff[1, n_por]),
            "F_w_DM_CH_vap_conv": float(N_G_conv[1, n_por]), "F_w_DM_CH_liq": float(N_L_f[n_por]),
            "F_w_DM_CH_tot": float(N_G_f[1, n_por] + N_L_f[n_por]),
            "F_w_CH_in": float(p.H_CH * c_in[1] / p.tau_res), "F_w_CH_out": float(p.H_CH * c_CH_pos[1] / p.tau_res),
            "R_evap_CH": R_evap_CH,
            "src_CT_w": float(np.sum(dx_ion * R_CT_w)),
            "src_B_w": float(np.sum(dx_ion * R_B_w)),
            "src_B_R5": float(np.sum(dx_ion * g.eps_I * r_buf[4])),
            "src_B_R12": float(np.sum(dx_ion * g.eps_I * (-r_buf[0] - r_buf[1]))),
            "src_GI": float(np.sum(dx_ion[n_M:] * R_w_GI_CL)),
            "src_LI": float(np.sum(dx_ion[n_M:] * R_w_LI_CL)),
            "src_GL_CL": float(np.sum(dx_por[:n_CL] * R_w_GL[:n_CL])),
            "src_GL_DM": float(np.sum(dx_por[n_CL:] * R_w_GL[n_CL:])),
            "stoich_w": float(np.sum(dx_ion[n_M:] * (j_co / (2.0 * F) + j_her / F))),
            "inv_I_M": inv_I_M, "inv_I_CL": inv_I_CL,
            "inv_L_CL": inv_L_CL, "inv_L_DM": inv_L_DM,
            "inv_V_CL": inv_V_CL, "inv_V_DM": inv_V_DM,
            "inv_V_CH": inv_V_CH, "inv_L_CH": inv_L_CH,
            "inv_MEA_tot": inv_I_M + inv_I_CL + inv_L_CL + inv_L_DM + inv_V_CL + inv_V_DM,
            "inv_ALL_tot": inv_I_M + inv_I_CL + inv_L_CL + inv_L_DM + inv_V_CL + inv_V_DM + inv_V_CH + inv_L_CH,
            "lam_avg": float(np.mean(lam[:n_M])), "lam_min": float(np.min(lam[:n_M])),
            "aw_CL_avg": float(np.mean(aw_CL)), "aw_CL_min": float(np.min(aw_CL)),
            "s_CL_avg": float(np.mean(s_CL)), "s_CL_max": float(np.max(s_CL)),
            "s_DM_avg": float(np.mean(s_clip[n_CL:])), "s_DM_max": float(np.max(s_clip[n_CL:])),
            "T_CL_max": float(np.max(T[n_M:n_ion])), "T_an": float(T[0]), "T_CH_face": float(T[-1]),
            "r_buf": r_buf, "j_co": j_co, "j_her": j_her,
        }
        return dydt, diag

    def _build_jac_sparsity(self):
        """Strictly local +/-1 stencil sparsity -> O(1) Jacobian colors for any grid size!"""
        g = self.g
        n_M, n_CL = g.n_M, g.n_CL
        n_ion, n_por, n_tot = g.n_ion, g.n_por, g.n_tot
        S = lil_matrix((self.n_state, self.n_state), dtype=int)

        i_mu, i_c, i_phi, i_s, i_nG, i_T, i_CH, i_ML = (
            self.sl_mu.start, self.sl_c.start, self.sl_phi.start,
            self.sl_s.start, self.sl_nG.start, self.sl_T.start,
            self.sl_CH.start, self.idx_ML,
        )

        # Ionomer cells: mu_w, c[0..4], phi_L, T couple within [k-1, k+1] (+ porous in CL)
        for k in range(n_ion):
            lo, hi = max(0, k - 1), min(n_ion, k + 2)
            rows = [i_mu + k, i_phi + k, i_T + k] + [i_c + j * n_ion + k for j in range(5)]
            cols = list(range(i_mu + lo, i_mu + hi)) + list(range(i_phi + lo, i_phi + hi)) + list(range(i_T + lo, i_T + hi))
            for j in range(5):
                cols += list(range(i_c + j * n_ion + lo, i_c + j * n_ion + hi))
            if k == n_M - 1:
                cols += [i_s] + [i_nG + gi * n_por for gi in range(4)]
            if k >= n_M:
                kp = k - n_M
                cols.append(i_s + kp)
                for gi in range(4):
                    cols.append(i_nG + gi * n_por + kp)
            for r in rows:
                S[r, cols] = 1
            # Boundary T[0] appears in anode Donnan BC
            if k == 0:
                for r in rows:
                    S[r, i_T] = 1

        # Porous cells: s, nG[0..3], T couple within [kp-1, kp+1] (+ ionomer in CL, CH at last DM)
        for kp in range(n_por):
            lo, hi = max(0, kp - 1), min(n_por, kp + 2)
            rows = [i_s + kp, i_T + n_M + kp] + [i_nG + gi * n_por + kp for gi in range(4)]
            cols = list(range(i_s + lo, i_s + hi)) + list(range(i_T + n_M + lo, i_T + n_M + hi))
            for gi in range(4):
                cols += list(range(i_nG + gi * n_por + lo, i_nG + gi * n_por + hi))
            if kp == 0:
                cols.append(i_mu + n_M - 1)
            if kp < n_CL:
                ki = n_M + kp
                cols += [i_mu + ki, i_phi + ki] + [i_c + j * n_ion + ki for j in range(5)]
            if kp == n_por - 1:
                cols += list(range(i_CH, i_CH + 4)) + [i_ML]
            for r in rows:
                S[r, cols] = 1

        # CH and M_L_CH
        ch_rows = list(range(i_CH, i_CH + 4)) + [i_ML]
        ch_cols = ch_rows + [i_s + n_por - 1, i_T + n_tot - 1] + [i_nG + gi * n_por + n_por - 1 for gi in range(4)]
        for r in ch_rows:
            S[r, ch_cols] = 1

        return S.tocsc()

    def solve_transient(
        self,
        y0: np.ndarray,
        t_span: tuple[float, float],
        i_func,
        RH_func=None,
        c_lim_func=None,
        t_eval: np.ndarray | None = None,
        rtol: float = 1e-6,
        atol: float = 1e-8,
        max_step: float = np.inf,
        # Optional wall-time limit per integration
        max_wall_s: float = 0.0,
        method: str = "BDF",
    ):
        import time as _time
        import os as _os
        # On slower machines the per-solve guard can be extended without
        # changing any time interval, coefficient or integrator tolerance.
        max_wall_s *= float(_os.environ.get("MEA_TIMEOUT_FACTOR", "1"))
        t_wall0 = _time.monotonic()
        def rhs(t, y):
            if max_wall_s > 0.0 and (_time.monotonic() - t_wall0) > max_wall_s:
                raise TimeoutError(f"solve_transient exceeded {max_wall_s}s at t={t:.3e}")
            i_app = float(i_func(t))
            RH = float(RH_func(t)) if RH_func is not None else self.p.RH_in
            clim = float(c_lim_func(t)) if c_lim_func is not None else self.p.c_CO2_limit_mult
            return self.evaluate_all(t, y, i_app, RH_in=RH, c_CO2_lim_mult=clim)[0]

        atol_vec = np.full(self.n_state, atol, dtype=float)
        atol_vec[self.sl_mu] = max(atol * 100.0, 1e-5)
        atol_vec[self.sl_c] = max(atol * 100.0, 1e-6)
        # Keep tight relative/absolute tolerance on H+ only via rtol; avoid over-resolving 1e-9 mol/m^3 H+
        n_ion = self.g.n_ion
        atol_vec[self.sl_c.start + 1 * n_ion : self.sl_c.start + 2 * n_ion] = 1e-8
        atol_vec[self.sl_phi] = max(atol * 10.0, 1e-7)
        atol_vec[self.sl_s] = min(atol, 1e-8)
        atol_vec[self.sl_nG] = max(atol * 10.0, 1e-7)
        atol_vec[self.sl_T] = max(atol * 10.0, 1e-6)
        atol_vec[self.sl_CH] = max(atol * 10.0, 1e-7)
        atol_vec[self.idx_ML] = max(atol, 1e-8)

        sol = solve_ivp(
            rhs, t_span, y0,
            method=method, t_eval=t_eval,
            rtol=rtol, atol=atol_vec, max_step=max_step,
            jac_sparsity=self._jac_sp,
        )
        if not sol.success:
            raise RuntimeError(f"Transient integration failed at t={sol.t[-1] if len(sol.t) else t_span[0]}: {sol.message}")
        return sol

    def solve_steady(self, i_app: float, y_guess: np.ndarray | None = None, t_end: float = 500.0, rtol: float = 1e-6, atol: float = 1e-8, method: str = "Radau"):
        if y_guess is None:
            y_guess = self.initial_equilibrium_state()
        sol = self.solve_transient(y_guess, (0.0, t_end), i_func=lambda _t: i_app, rtol=rtol, atol=atol, method=method)
        y_ss = sol.y[:, -1]
        dydt, diag = self.evaluate_all(t_end, y_ss, i_app)
        if np.max(np.abs(dydt[self.sl_s])) > 1e-5 or np.max(np.abs(dydt[self.sl_mu])) > 1e-2:
            sol2 = self.solve_transient(y_ss, (t_end, t_end * 5.0), i_func=lambda _t: i_app, rtol=rtol, atol=atol, method=method)
            y_ss = sol2.y[:, -1]
            dydt, diag = self.evaluate_all(t_end * 5.0, y_ss, i_app)
        diag["ss_max_dsdt"] = float(np.max(np.abs(dydt[self.sl_s])))
        diag["ss_max_dmudt"] = float(np.max(np.abs(dydt[self.sl_mu])))
        diag["ss_max_dcdt"] = float(np.max(np.abs(dydt[self.sl_c])))
        diag["ss_max_dTdt"] = float(np.max(np.abs(dydt[self.sl_T])))
        return y_ss, diag

    def solve_transient_be(self, y0: np.ndarray, t_grid: np.ndarray, i_func, RH_func=None, tol: float = 1e-8, max_it: int = 30):
        """Independent fixed-grid Backward-Euler solver (sparse finite-diff Newton)."""
        from scipy.optimize._numdiff import approx_derivative
        from scipy.sparse.linalg import spsolve
        from scipy.sparse import eye

        Y = np.empty((self.n_state, len(t_grid)), dtype=float)
        Y[:, 0] = y0
        I_sp = eye(self.n_state, format="csc")
        scale_floor = np.ones(self.n_state, dtype=float)
        scale_floor[self.sl_s] = 0.1
        scale_floor[self.sl_c] = 1.0
        n_ion = self.g.n_ion
        scale_floor[self.sl_c.start + 1 * n_ion : self.sl_c.start + 2 * n_ion] = 1e-3
        scale_floor[self.sl_nG] = 1e-2
        scale_floor[self.sl_CH] = 1e-2
        scale_floor[self.idx_ML] = 1e-3
        scale_floor[self.sl_phi] = 0.1

        def valid_state(yy: np.ndarray) -> bool:
            if not np.all(np.isfinite(yy)):
                return False
            if np.any(yy[self.sl_nG] < -1e-9) or np.any(yy[self.sl_CH] < -1e-9):
                return False
            if np.any(yy[self.sl_s] < -1e-6) or np.any(yy[self.sl_s] > 1.05):
                return False
            if np.any(yy[self.sl_T] < 200.0) or np.any(yy[self.sl_T] > 500.0):
                return False
            if np.any(yy[self.sl_c] < -1e-6):
                return False
            return True

        max_rel_res = 0.0
        max_iters_used = 0
        for n in range(len(t_grid) - 1):
            t_np1 = float(t_grid[n + 1])
            dt = t_np1 - float(t_grid[n])
            i_app = float(i_func(t_np1))
            RH = float(RH_func(t_np1)) if RH_func is not None else self.p.RH_in
            y_prev = Y[:, n]
            yk = y_prev.copy()
            converged = False
            for _it in range(max_it):
                sc = np.maximum(np.abs(yk), scale_floor)
                fk = self.evaluate_all(t_np1, yk, i_app, RH_in=RH)[0]
                res = yk - y_prev - dt * fk
                rel_inf = float(np.max(np.abs(res) / sc))
                if rel_inf < tol and np.all(np.isfinite(res)):
                    converged = True
                    max_rel_res = max(max_rel_res, rel_inf)
                    max_iters_used = max(max_iters_used, _it)
                    break
                J = approx_derivative(lambda yy: self.evaluate_all(t_np1, yy, i_app, RH_in=RH)[0], yk, sparsity=self._jac_sp)
                dy = spsolve(I_sp - dt * J.tocsc(), -res)
                if not np.all(np.isfinite(dy)):
                    raise RuntimeError(f"BE Newton singular at t={t_np1:.3f}, dt={dt}")
                # Positivity-preserving backtracking line search
                alpha = 1.0
                norm0 = float(np.linalg.norm(res / sc))
                accepted = False
                while alpha >= 1e-4:
                    y_try = yk + alpha * dy
                    if valid_state(y_try):
                        try:
                            f_try = self.evaluate_all(t_np1, y_try, i_app, RH_in=RH)[0]
                            r_try = y_try - y_prev - dt * f_try
                            if np.all(np.isfinite(r_try)) and float(np.linalg.norm(r_try / sc)) < norm0:
                                yk = y_try
                                accepted = True
                                break
                        except Exception:
                            pass
                    alpha *= 0.5
                if not accepted:
                    raise RuntimeError(f"BE line search failed at t={t_np1:.3f}, dt={dt}, rel_inf={rel_inf:.2e}")
            if not converged:
                raise RuntimeError(f"BE Newton did not converge at t={t_np1:.3f}, dt={dt}, rel_inf={rel_inf:.2e}")
            Y[:, n + 1] = yk
        self._last_be_stats = {"max_rel_res": max_rel_res, "max_iters": max_iters_used}
        return Y


def audit_water_budget(solver: TransientMEASolver, t_arr: np.ndarray, Y: np.ndarray, i_func, RH_func=None, c_lim_func=None):
    diags = []
    for k, tk in enumerate(t_arr):
        i_app = float(i_func(float(tk)))
        RH = float(RH_func(float(tk))) if RH_func is not None else solver.p.RH_in
        clim = float(c_lim_func(float(tk))) if c_lim_func is not None else solver.p.c_CO2_limit_mult
        _, d = solver.evaluate_all(float(tk), Y[:, k], i_app, RH_in=RH, c_CO2_lim_mult=clim)
        diags.append(d)

    def col(key):
        return np.array([d[key] for d in diags], dtype=float)

    net_MEA_rate = col("F_w_an") - col("F_w_DM_CH_tot") + col("src_CT_w") + col("src_B_w")
    net_ALL_rate = col("F_w_an") + col("F_w_CH_in") - col("F_w_CH_out") - col("M_L_CH") / solver.p.tau_drain + col("src_CT_w") + col("src_B_w")
    M_MEA = col("inv_MEA_tot")
    M_ALL = col("inv_ALL_tot")
    cum_MEA = np.concatenate([[0.0], np.cumsum(0.5 * (net_MEA_rate[:-1] + net_MEA_rate[1:]) * np.diff(t_arr))])
    cum_ALL = np.concatenate([[0.0], np.cumsum(0.5 * (net_ALL_rate[:-1] + net_ALL_rate[1:]) * np.diff(t_arr))])
    scale = max(float(np.trapezoid(np.abs(col("F_w_an")) + np.abs(col("F_w_DM_CH_tot")) + np.abs(col("src_CT_w")) + np.abs(col("src_B_w")), t_arr)), 1e-9)
    res_MEA = float((M_MEA[-1] - M_MEA[0]) - cum_MEA[-1])
    res_ALL = float((M_ALL[-1] - M_ALL[0]) - cum_ALL[-1])
    return {
        "diags": diags,
        "res_MEA_mol_m2": res_MEA,
        "rel_res_MEA": abs(res_MEA) / scale,
        "res_ALL_mol_m2": res_ALL,
        "rel_res_ALL": abs(res_ALL) / scale,
        "flux_scale_mol_m2": scale,
    }

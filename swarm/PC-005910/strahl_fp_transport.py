"""Steady-state radial focused-transport Fokker-Planck PDE solver (10 R_sun -> 1 au)
quantifying how magnetic switchbacks alter the radial evolution of solar-wind electron
heat flux q_e(r) and strahl pitch-angle width (PAW).

Exact conservative total-energy form in (s, W, mu), where W = K + Psi(s) is total
electron energy in the ambipolar electrostatic potential Psi(s) (dPsi/ds = e E_par > 0,
K(s) = 0.5 * m_e * v^2 = W - Psi(s)):

  d/ds [ mu * (v^2/B) * f ]
  + d/dmu [ 0.5*(1-mu^2)*(v^2/B)*(-d ln B/ds + d ln K/ds) * f ]
  = d/dmu [ (v/B) * D_mumu(s, v, mu) * df/dmu ]

Properties:
  - Strict upwind finite-volume in s and mu + centered conservative mu-diffusion
    => diagonally dominant M-matrix => unconditional positivity (f >= 0) and exact
    discrete particle-flux conservation Gamma(s, W) = const to machine precision.
  - Solves full mu in [-1, 1] two-point BVP (sunward halo + anti-sunward strahl)
    via direct sparse LU factorization per energy channel W.
  - Switchback dip scattering D_mumu^SB is interpolated directly from the Stage-1
    relativistic Boris test-particle table (boris_dip_results.json).
  - Switchback field-line path lengthening lambda_SB(r) = (ds/dr)_SB / (ds/dr)_Parker
    is ablated independently of dip scattering.
"""

from __future__ import annotations

import json
import math
import pathlib
import time

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.interpolate import RegularGridInterpolator
from scipy.special import erf, erfc

# SI constants
E_CHARGE = 1.602176634e-19
M_E = 9.1093837015e-31
EPS0 = 8.8541878128e-12
K_B = 1.380649e-23
R_SUN = 6.957e8
AU = 1.495978707e11
OMEGA_SUN = 2.865e-6  # sidereal solar rotation rad/s (equatorial)


def solar_wind_background(
    r: np.ndarray,
    *,
    n_1au_cm3: float = 8.0,
    B_r_1au_nT: float = 3.0,
    T_e_1au_ev: float = 12.0,
    alpha_T: float = 0.50,
    V_sw_kms: float = 400.0,
    ambipolar_factor: float = 0.80,
    sb_filling_mode: str = "li2026_cap050",
    sb_nu_mode: str = "li2026_plateau",
    sb_path_mode: str = "li2026_size_rate_plateau",
    kappa_fold: float = 2.0,
    lambda_const: float = 1.0,
) -> dict:
    """Empirical PSP/Helios radial solar-wind background (10 R_sun -> 1 au).

    - T_e(r) ~ r^(-0.5) (Halekas+2020/2021)
    - n_e(r) ~ r^(-2), B_r(r) ~ r^(-2), Parker spiral B_phi(r)
    - Ambipolar potential drop: dPsi/dr = ambipolar_factor * (2 + alpha_T) * k_B T_e / r
    - Switchback statistics from Li+2026 (arXiv:2607.10516, 10-55 R_sun, Sec. III & Fig. 4):
      * P_SB(r): fraction of path in 1-hour intervals containing >=1 switchback.
      * nu_SB_cond(r): spatial occurrence rate WITHIN switchback-containing intervals.
      * nu_SB_avg(r) = P_SB(r) * nu_SB_cond(r): global path-averaged encounter rate.
      * D_SB_med(r) = 0.003 * r (plateaued at 55 R_sun in baseline): median spatial scale.
      * f_SB_med(r) = nu_SB_avg(r) * D_SB_med(r): median-size switchback-occupied path fraction.
      * Exact magnetostatic flux conservation (div B = 0, |B| = const) gives
        lambda_SB(r) = 1 / <cos theta> = 1 / (1 - kappa_fold * f_SB_med(r)),
        where kappa_fold = 2 * z_in * c_mean combines mean deflection 2*z_in in [1, 2]
        and mean/median size ratio c_mean in [1.5, 1.9] (product range [1.5, 3.8],
        plus 1.0 for median-size 90-deg deflection; mid-range nominal kappa_fold = 2.0,
        formal product upper bound kappa_fold = 3.8).
      * Also supports linear size extrapolation, Badman+2021 inverted-B_R upper floor,
        and an unconstrained constant sensitivity parameter lambda_const.
    """
    r_rs = r / R_SUN
    r_au = r / AU

    n_e = n_1au_cm3 * 1e6 * (AU / r) ** 2
    B_r = B_r_1au_nT * 1e-9 * (AU / r) ** 2
    V_sw = V_sw_kms * 1e3
    tan_parker = OMEGA_SUN * r / V_sw
    B_mag = B_r * np.sqrt(1.0 + tan_parker ** 2)
    ds_dr_parker = np.sqrt(1.0 + tan_parker ** 2)
    T_e_ev = T_e_1au_ev * (AU / r) ** alpha_T

    # dPsi/dr in J/m (converted to eV via E_CHARGE)
    dpsi_dr_ev = ambipolar_factor * (2.0 + alpha_T) * T_e_ev / r
    r0 = r[0]
    psi_ev = (
        ambipolar_factor
        * ((2.0 + alpha_T) / alpha_T)
        * (T_e_1au_ev * (AU / r0) ** alpha_T)
        * (1.0 - (r0 / r) ** alpha_T)
    )

    # Local plasma frequencies for reference
    wpe = np.sqrt(n_e * E_CHARGE ** 2 / (EPS0 * M_E))
    wce = E_CHARGE * B_mag / M_E
    wpe_wce = wpe / wce

    # Li+2026 (10-55 R_sun, Sec. III(3) & Fig. 4h):
    # P_SB = share of path in 1-hour intervals containing >=1 switchback (~15% at 10 R_sun -> ~50% at 55 R_sun)
    P_raw = 0.15 * (r_rs / 10.0) ** 0.8
    if sb_filling_mode == "none":
        P_sb = np.zeros_like(r)
    elif sb_filling_mode == "li2026_cap050":
        P_sb = np.minimum(P_raw, 0.50)
    elif sb_filling_mode == "li2026_cap070":
        P_sb = np.minimum(P_raw, 0.70)
    elif sb_filling_mode == "li2026_uncapped1":
        P_sb = np.minimum(P_raw, 1.0)
    else:
        raise ValueError(f"Unknown sb_filling_mode={sb_filling_mode}")

    # Li+2026 (Sec. III(3) & Fig. 4i): local rate WITHIN switchback-containing intervals
    nu_raw = 0.8e-9 * (r_rs / 10.0) ** 0.3  # per meter
    if sb_nu_mode == "li2026_plateau":
        nu_sb_cond = np.where(r_rs <= 55.0, nu_raw, 0.8e-9 * (55.0 / 10.0) ** 0.3)
    elif sb_nu_mode == "li2026_extrap":
        nu_sb_cond = nu_raw
    elif sb_nu_mode == "pecora_ramp":
        # Zero below 20 R_sun, linear ramp to 1.3e-9 at 48 R_sun (~0.22 au), plateau beyond
        ramp = np.clip((r_rs - 20.0) / (48.0 - 20.0), 0.0, 1.0)
        nu_sb_cond = 1.3e-9 * ramp
    else:
        raise ValueError(f"Unknown sb_nu_mode={sb_nu_mode}")

    # Global path-averaged switchback encounter rate across all solar wind: nu_SB_avg = P_SB * nu_SB_cond
    nu_sb_avg = P_sb * nu_sb_cond

    # Li+2026 (Sec. IV(4) & Fig. 4k): median spatial intercept scale D_SB_med = 0.003 * r
    D_sb_med = 0.003 * np.minimum(r, 55.0 * R_SUN)
    D_sb_med_extrap = 0.003 * r
    f_sb_med = nu_sb_avg * D_sb_med

    if sb_path_mode == "li2026_size_rate_plateau":
        lambda_sb = 1.0 / np.maximum(1.0 - kappa_fold * f_sb_med, 0.25)
    elif sb_path_mode == "li2026_size_rate_extrap":
        f_ext = np.minimum(nu_sb_avg * D_sb_med_extrap, 0.30)
        lambda_sb = 1.0 / np.maximum(1.0 - kappa_fold * f_ext, 0.25)
    elif sb_path_mode == "badman2021_floor":
        # Badman+2021 (A&A 650, A18, arXiv:2009.06844, Fig. 8): inverted-B_R floor <3% at 0.13 au -> <=20% at 1 au
        f_inv = np.clip(0.20 * r_au, 0.0, 0.25)
        lambda_sb = 1.0 / np.maximum(1.0 - 2.0 * f_inv, 0.25)
    elif sb_path_mode == "constant":
        lambda_sb = np.full_like(r, float(lambda_const))
    elif sb_path_mode == "legacy_1_plus_Psb":
        # Retained ONLY for diagnostic comparison against the original unrevised path-length assumption
        lambda_sb = 1.0 + kappa_fold * P_sb
    else:
        raise ValueError(f"Unknown sb_path_mode={sb_path_mode}")

    return {
        "r": r,
        "r_rs": r_rs,
        "r_au": r_au,
        "n_e": n_e,
        "B": B_mag,
        "B_r": B_r,
        "ds_dr_parker": ds_dr_parker,
        "ds_dr_sb": ds_dr_parker * lambda_sb,
        "lambda_sb": lambda_sb,
        "T_e_ev": T_e_ev,
        "psi_ev": psi_ev,
        "dpsi_dr_ev": dpsi_dr_ev,
        "wpe_wce": wpe_wce,
        "P_sb": P_sb,
        "nu_sb_cond": nu_sb_cond,
        "nu_sb_avg": nu_sb_avg,
        "nu_sb": nu_sb_avg,
        "D_sb_med": D_sb_med,
        "f_sb_med": f_sb_med,
    }


def coulomb_deflection_nu(n_e: np.ndarray, T_e_ev: np.ndarray, v: np.ndarray, ln_lambda: float = 24.0) -> np.ndarray:
    """Exact Lorentz e-p + high/arbitrary-speed e-e pitch-angle deflection rate nu_D(r, v).

    Recovers Boldyrev & Horaites (2019) Z_eff + 1 = 2 limit for v >> v_te.
    D_mumu^C = 0.5 * (1 - mu^2) * nu_D.
    """
    gamma_ee = n_e * E_CHARGE ** 4 * ln_lambda / (4.0 * math.pi * EPS0 ** 2 * M_E ** 2)
    v_te = np.sqrt(2.0 * E_CHARGE * T_e_ev / M_E)
    x = np.maximum(v / v_te, 1e-6)
    ex = erf(x)
    g_ch = (ex - (2.0 / math.sqrt(math.pi)) * x * np.exp(-x * x)) / (2.0 * x * x)
    return (gamma_ee / (v ** 3)) * (1.0 + ex - g_ch)


def background_whistler_nu(
    r: np.ndarray,
    K_ev: np.ndarray,
    nu_bg_ref: float = 2.5e-6,
    r_ref_au: float = 0.625,
    rad_exp: float = 0.0,
    energy_exp: float = -0.5,
) -> np.ndarray:
    """Empirical background strahl-aligned whistler pitch-angle scattering rate.

    Calibrated to Colomban+2024 (arXiv:2402.06016): ~10 deg strahl broadening per 0.25 au
    at 300 eV between 0.5 and 0.75 au (transit time ~1h40 = 6000 s => nu ~ (0.175)^2 / (2*6000) ~ 2.5e-6 s^-1).
    """
    if nu_bg_ref <= 0.0:
        return np.zeros_like(r)
    r_au = r / AU
    return nu_bg_ref * (r_au / r_ref_au) ** rad_exp * (K_ev / 300.0) ** energy_exp


class BorisVarInterpolator:
    """Interpolates per-dip <(Delta mu)^2> directly from Stage-1 Boris results JSON."""

    def __init__(self, boris_json_path: pathlib.Path, delta_B_dip: float = 0.30, use_all_dmu_rms: bool = False):
        data = json.loads(boris_json_path.read_text())
        grid = data["sweeps"]["broadband_grid"]
        self.mu_grid = np.array(data["sweeps"]["mu_grid"], dtype=np.float64)
        self.dB_w_vals = np.array(sorted({x["dB_w_over_B0"] for x in grid}), dtype=np.float64)
        self.e_vals = np.array(sorted({x["e_ev"] for x in grid}), dtype=np.float64)
        self.dip_vals = np.array(sorted({x["delta_B_dip"] for x in grid}), dtype=np.float64)

        # Build 3D table of strahl-averaged var_dmu(dB_dip, dB_w, E) and 4D with mu
        self.var4 = np.zeros((len(self.dip_vals), len(self.dB_w_vals), len(self.e_vals), len(self.mu_grid)))
        self.var4_unif = np.zeros((len(self.dB_w_vals), len(self.e_vals), len(self.mu_grid)))
        dip_idx = {v: i for i, v in enumerate(self.dip_vals)}
        dbw_idx = {v: i for i, v in enumerate(self.dB_w_vals)}
        e_idx = {v: i for i, v in enumerate(self.e_vals)}

        for row in grid:
            i = dip_idx[row["delta_B_dip"]]
            j = dbw_idx[row["dB_w_over_B0"]]
            k = e_idx[row["e_ev"]]
            for m, pm in enumerate(row["per_mu"]):
                if use_all_dmu_rms:
                    val = (pm["dmu_rms_all"] ** 2) if pm.get("dmu_rms_all") is not None else 0.0
                else:
                    val = pm["var_dmu"] if pm["var_dmu"] is not None else 0.0
                self.var4[i, j, k, m] = max(val, 1e-18)
                if row["delta_B_dip"] == 0.0:
                    self.var4_unif[j, k, m] = max(val, 1e-18)

        # Log-space interpolation in dB_w and E for smooth power-law accuracy
        self.interp_dip = RegularGridInterpolator(
            (self.dip_vals, np.log10(self.dB_w_vals), np.log10(self.e_vals), self.mu_grid),
            np.log10(self.var4),
            bounds_error=False,
            fill_value=None,
        )
        self.interp_unif = RegularGridInterpolator(
            (np.log10(self.dB_w_vals), np.log10(self.e_vals), self.mu_grid),
            np.log10(self.var4_unif),
            bounds_error=False,
            fill_value=None,
        )
        self.default_delta_B = delta_B_dip

    def var_dmu_dip(self, K_ev: np.ndarray, mu_abs: np.ndarray, dB_w: float, delta_B_dip: float | None = None) -> np.ndarray:
        """Returns <(Delta mu)^2> per dip encounter at each (K_ev, mu_abs).
        Extrapolates smoothly via dB_w^2 below minimum simulated dB_w if needed.
        """
        if delta_B_dip is None:
            delta_B_dip = self.default_delta_B
        d_cl = float(np.clip(delta_B_dip, self.dip_vals[0], self.dip_vals[-1]))
        e_cl = np.clip(K_ev, self.e_vals[0], self.e_vals[-1])
        m_cl = np.clip(mu_abs, self.mu_grid[0], self.mu_grid[-1])
        if dB_w <= self.dB_w_vals[0]:
            scale = (dB_w / self.dB_w_vals[0]) ** 2
            dbw_q = self.dB_w_vals[0]
        elif dB_w >= self.dB_w_vals[-1]:
            scale = 1.0
            dbw_q = self.dB_w_vals[-1]
        else:
            scale = 1.0
            dbw_q = dB_w

        pts = np.stack([
            np.full_like(m_cl, d_cl, dtype=np.float64),
            np.full_like(m_cl, math.log10(dbw_q), dtype=np.float64),
            np.log10(np.broadcast_to(e_cl, m_cl.shape)),
            m_cl,
        ], axis=-1)
        return scale * (10.0 ** self.interp_dip(pts))

    def var_dmu_unif(self, K_ev: np.ndarray, mu_abs: np.ndarray, dB_w: float) -> np.ndarray:
        e_cl = np.clip(K_ev, self.e_vals[0], self.e_vals[-1])
        m_cl = np.clip(mu_abs, self.mu_grid[0], self.mu_grid[-1])
        if dB_w <= self.dB_w_vals[0]:
            scale = (dB_w / self.dB_w_vals[0]) ** 2
            dbw_q = self.dB_w_vals[0]
        elif dB_w >= self.dB_w_vals[-1]:
            scale = 1.0
            dbw_q = self.dB_w_vals[-1]
        else:
            scale = 1.0
            dbw_q = dB_w
        pts = np.stack([
            np.full_like(m_cl, math.log10(dbw_q), dtype=np.float64),
            np.log10(np.broadcast_to(e_cl, m_cl.shape)),
            m_cl,
        ], axis=-1)
        return scale * (10.0 ** self.interp_unif(pts))


class MixedBorisVarInterpolator:
    """Two-component intermittent amplitude mixture: (1 - p_hi)*var(dB_lo) + p_hi*var(dB_hi)."""

    def __init__(self, base: BorisVarInterpolator, dB_lo: float, dB_hi: float, p_hi: float):
        self.base = base
        self.dB_lo = float(dB_lo)
        self.dB_hi = float(dB_hi)
        self.p_hi = float(p_hi)

    def var_dmu_dip(self, K_ev: np.ndarray, mu_abs: np.ndarray, dB_w: float, delta_B_dip: float | None = None) -> np.ndarray:
        return (
            (1.0 - self.p_hi) * self.base.var_dmu_dip(K_ev, mu_abs, self.dB_lo, delta_B_dip=delta_B_dip)
            + self.p_hi * self.base.var_dmu_dip(K_ev, mu_abs, self.dB_hi, delta_B_dip=delta_B_dip)
        )


class LogNormalBorisVarInterpolator:
    """Continuous log-normal whistler amplitude average with fixed mean <dB_w/B0> and spread sigma_dex (decades)."""

    def __init__(self, base: BorisVarInterpolator, mean_dBw: float, sigma_dex: float, n_gh: int = 21):
        self.base = base
        self.mean_dBw = float(mean_dBw)
        self.sigma_dex = float(sigma_dex)
        self.sig_ln = self.sigma_dex * math.log(10.0)
        self.mu_ln = math.log(self.mean_dBw) - 0.5 * self.sig_ln * self.sig_ln
        if self.sigma_dex <= 1e-12:
            self.nodes = np.array([self.mean_dBw], dtype=np.float64)
            self.weights = np.array([1.0], dtype=np.float64)
        else:
            x, w = np.polynomial.hermite.hermgauss(n_gh)
            self.weights = w / math.sqrt(math.pi)
            self.nodes = np.exp(self.mu_ln + math.sqrt(2.0) * self.sig_ln * x)

    def rms_dBw(self) -> float:
        return self.mean_dBw * math.exp(0.5 * self.sig_ln * self.sig_ln)

    def tail_prob(self, thresh: float) -> float:
        if self.sigma_dex <= 1e-12:
            return 1.0 if self.mean_dBw >= thresh else 0.0
        z = (math.log(thresh) - self.mu_ln) / (math.sqrt(2.0) * self.sig_ln)
        return 0.5 * float(erfc(z))

    def var_dmu_dip(self, K_ev: np.ndarray, mu_abs: np.ndarray, dB_w: float, delta_B_dip: float | None = None) -> np.ndarray:
        acc = np.zeros_like(mu_abs, dtype=np.float64)
        for amp, wt in zip(self.nodes, self.weights):
            acc += float(wt) * self.base.var_dmu_dip(K_ev, mu_abs, float(amp), delta_B_dip=delta_B_dip)
        return acc


class DirectSingleAmpBorisInterpolator:
    """Interpolates direct Stage-1 Boris validation runs at a single fixed dB_w/B0 (Delta_B=0.30)."""

    def __init__(self, boris_json_path: pathlib.Path, target_dBw: float):
        data = json.loads(boris_json_path.read_text())
        rows = [r for r in data.get("direct_amp_validation", []) if abs(r["dB_w_over_B0"] - target_dBw) < 1e-9]
        rows = sorted(rows, key=lambda r: r["e_ev"])
        self.mu_grid = np.array([pm["mu0"] for pm in rows[0]["per_mu"]], dtype=np.float64)
        self.e_vals = np.array([r["e_ev"] for r in rows], dtype=np.float64)
        tab = np.zeros((len(self.e_vals), len(self.mu_grid)), dtype=np.float64)
        for k, row in enumerate(rows):
            for m, pm in enumerate(row["per_mu"]):
                tab[k, m] = max(pm["var_dmu"] if pm["var_dmu"] is not None else 0.0, 1e-18)
        self.itp = RegularGridInterpolator(
            (np.log10(self.e_vals), self.mu_grid), np.log10(tab), bounds_error=False, fill_value=None
        )

    def var_dmu_dip(self, K_ev: np.ndarray, mu_abs: np.ndarray, dB_w: float, delta_B_dip: float | None = None) -> np.ndarray:
        e_cl = np.clip(K_ev, self.e_vals[0], self.e_vals[-1])
        m_cl = np.clip(mu_abs, self.mu_grid[0], self.mu_grid[-1])
        pts = np.stack([np.log10(np.broadcast_to(e_cl, m_cl.shape)), m_cl], axis=-1)
        return 10.0 ** self.itp(pts)


def solve_single_energy_fp(
    bg: dict,
    W_ev: float,
    n_mu: int,
    f_in_pos: np.ndarray,
    *,
    use_path_lengthening: bool = True,
    use_coulomb: bool = True,
    nu_bg_ref: float = 0.0,
    boris_interp: BorisVarInterpolator | None = None,
    dB_w_sb: float = 0.01,
    delta_B_dip: float = 0.30,
    f_wh_dip: float = 0.15,
    n_dips_per_sb: float = 2.0,
    g_cs_inner: float = 0.50,
    g_cs_outer: float = 0.0,
    r_inner_cut_rs: float = 28.0,
    r_outer_cut_rs: float = 65.0,
    eta_override: float | None = None,
    sb_active_mu: str = "pos_only",
    f_halo_out: float = 0.0,
    ln_lambda: float = 24.0,
    bg_rad_exp: float = 0.0,
    bg_energy_exp: float = -0.5,
    coulomb_loss_fac: float = 0.0,
    T_loss_ev: float = 120.0,
    divide_nu_by_lambda: bool = True,
    use_radial_wpe_wce: bool = False,
) -> dict:
    """Solve conservative steady-state 2D focused-transport PDE at fixed total energy W_ev."""
    r = bg["r"]
    r_rs = bg["r_rs"]
    n_r = len(r)
    B = bg["B"]
    ds_dr = bg["ds_dr_sb"] if use_path_lengthening else bg["ds_dr_parker"]
    K_ev = W_ev - bg["psi_ev"]
    if np.any(K_ev <= 1.0):
        raise ValueError(f"W_ev={W_ev} drops below 1 eV kinetic energy (min K={K_ev.min():.2f} eV)")

    v = np.sqrt(2.0 * E_CHARGE * K_ev / M_E)
    v2_B = (v * v) / B
    v_B = v / B

    # Cell edges in r (log-spaced grid!) and uniform mu grid in [-1, 1]
    dr_cell = np.empty(n_r, dtype=np.float64)
    dr_cell[0] = 0.5 * (r[1] - r[0])
    dr_cell[-1] = 0.5 * (r[-1] - r[-2])
    dr_cell[1:-1] = 0.5 * (r[2:] - r[:-2])
    ds_cell = dr_cell * ds_dr

    # Node-to-node arc-length distances
    dr_edge = np.diff(r)
    ds_edge = dr_edge * 0.5 * (ds_dr[:-1] + ds_dr[1:])

    # Mid-edge values for exact conservation of focusing + ambipolar
    mu_e = np.linspace(-1.0, 1.0, n_mu + 1)
    dmu = mu_e[1] - mu_e[0]
    mu_c = 0.5 * (mu_e[:-1] + mu_e[1:])
    pos_mask = mu_c > 0.0

    # Focusing + ambipolar coefficient at cell centers (i) and internal mu faces (j=1..n_mu-1):
    # A_mu = 0.5*(1 - mu_face^2) * (v^2/B) * (-dlnB/ds + dlnK/ds)
    # Note: dlnB/ds = (dlnB/dr)/(ds/dr), dlnK/ds = -(dpsi/dr)/(K * ds/dr)
    dlnB_dr = np.gradient(np.log(B), r, edge_order=2)
    dlnK_dr = -bg["dpsi_dr_ev"] / K_ev
    foc_rate_r = (dlnK_dr - dlnB_dr) / ds_dr  # 1/m, positive = outward focusing

    # Pitch-angle diffusion D_mumu at cell centers i and internal mu faces mu_e[1:-1]
    nu_c = coulomb_deflection_nu(bg["n_e"], bg["T_e_ev"], v, ln_lambda=ln_lambda) if use_coulomb else np.zeros(n_r)
    nu_bg = background_whistler_nu(r, K_ev, nu_bg_ref=nu_bg_ref, rad_exp=bg_rad_exp, energy_exp=bg_energy_exp)
    mu_f = mu_e[1:-1]
    one_m_mu2_f = 1.0 - mu_f * mu_f

    D_mumu = 0.5 * (nu_c[:, None] + nu_bg[:, None]) * one_m_mu2_f[None, :]

    # Add switchback-dip counter-streaming whistler diffusion
    if boris_interp is not None and f_wh_dip > 0.0 and dB_w_sb > 0.0:
        g_cs = np.zeros(n_r, dtype=np.float64)
        g_cs[(r_rs >= r_inner_cut_rs) & (r_rs <= r_outer_cut_rs)] = g_cs_inner
        g_cs[r_rs > r_outer_cut_rs] = g_cs_outer
        if np.any(g_cs > 0.0):
            # Evaluate Stage-1 variance on |mu_f|
            abs_mf = np.abs(mu_f)
            # Active predominantly on strahl-aligned mu > 0 (since counter-streaming waves resonate with mu > 0!)
            # Optional: test symmetric vs pos_only.
            active = (mu_f > 0.0).astype(np.float64) if sb_active_mu == "pos_only" else np.ones_like(mu_f)
            # Compute at each radius where g_cs > 0
            idx_act = np.where(g_cs > 0.0)[0]
            # Convert path-averaged switchback rate (per background Parker meter) to per folded arc-length meter
            # so gamma_dip * ds_cell counts exact N_dips * P_SB * nu_SB * ds_Parker without lambda_SB double-counting.
            nu_sb_eff = bg["nu_sb_avg"] / (bg["lambda_sb"] if (use_path_lengthening and divide_nu_by_lambda) else 1.0)
            b_min_dip = max(1.0 - delta_B_dip, 0.25)
            w_hat_max = 0.18 / b_min_dip
            e_res_min_dip = (
                0.5 * 510998.95 / (87.0 ** 2) * (b_min_dip ** 2) * ((1.0 - w_hat_max) ** 3) / w_hat_max
                if w_hat_max < 1.0 else 0.0
            )
            for i in idx_act:
                k_query = K_ev[i] * ((bg["wpe_wce"][i] / 87.0) ** 2) if use_radial_wpe_wce else K_ev[i]
                k_arr = np.full(len(mu_f), k_query, dtype=np.float64)
                if eta_override is None:
                    var_d = boris_interp.var_dmu_dip(k_arr, abs_mf, dB_w_sb, delta_B_dip=delta_B_dip)
                else:
                    var_d = eta_override * boris_interp.var_dmu_unif(k_arr, abs_mf, dB_w_sb)
                if use_radial_wpe_wce and k_query < e_res_min_dip:
                    var_d = var_d * math.exp(-((e_res_min_dip - k_query) / 5.0) ** 2)
                # Rate of crossing dips: N_dips/SB * (P_SB * nu_SB / lambda_SB) * v * |mu|
                gamma_dip = n_dips_per_sb * nu_sb_eff[i] * v[i] * abs_mf
                D_sb_row = 0.5 * gamma_dip * f_wh_dip * g_cs[i] * var_d * active
                D_mumu[i] += D_sb_row

    # Build sparse matrix L * f = rhs for unknowns idx = i * n_mu + j (i=0..n_r-1, j=0..n_mu-1)
    # Equation integrated over cell (i, j) of volume (ds_cell_i * dmu):
    #   [ F_{i+1/2, j} - F_{i-1/2, j} ] * dmu
    # + [ G_{i, j+1/2} - G_{i, j-1/2} ] * ds_cell_i = 0
    # where F = mu * v2_B * f (upwinded in s!), and
    # G = 0.5*(1-mu^2)*v2_B*foc * f (upwinded in mu!) - v_B * D_mumu * df/dmu.
    N = n_r * n_mu
    rows = []
    cols = []
    vals = []
    rhs = np.zeros(N, dtype=np.float64)

    def _add(r_idx, c_idx, val):
        rows.append(r_idx)
        cols.append(c_idx)
        vals.append(val)

    # Vectorize assembly in NumPy for speed!
    # Interior radial fluxes between cell i and i+1 for each mu_j
    ii = np.arange(n_r - 1)[:, None]
    jj = np.arange(n_mu)[None, :]
    idx_l = ii * n_mu + jj
    idx_r = (ii + 1) * n_mu + jj

    # Face flux coefficient: mu_j * v2_B_face
    # Upwind: if mu_j > 0, flux uses f_i (with v2_B[i] so exact discrete conservation holds!);
    # if mu_j < 0, flux uses f_{i+1} (with v2_B[i+1]).
    # Wait: using node's own v2_B[i] for outflow guarantees F_{i+1/2} matches node flux identically!
    pos_j = (mu_c > 0.0)[None, :]
    # Contribution of positive mu: F_{i+1/2} = mu * v2_B[i] * f_i
    c_pos = (mu_c[None, :] * v2_B[:-1, None] * dmu) * pos_j
    # Add +c_pos to cell i, -c_pos to cell i+1 (both multiplying f_i)
    r_p = idx_l[pos_j.repeat(n_r - 1, axis=0)]
    r_pn = idx_r[pos_j.repeat(n_r - 1, axis=0)]
    v_p = c_pos[pos_j.repeat(n_r - 1, axis=0)]
    rows.extend([r_p, r_pn])
    cols.extend([r_p, r_p])
    vals.extend([v_p, -v_p])

    # Contribution of negative mu: F_{i+1/2} = mu * v2_B[i+1] * f_{i+1}  (negative!)
    neg_j = ~pos_j
    c_neg = (mu_c[None, :] * v2_B[1:, None] * dmu) * neg_j  # negative values
    r_n = idx_r[neg_j.repeat(n_r - 1, axis=0)]
    r_nl = idx_l[neg_j.repeat(n_r - 1, axis=0)]
    v_n = c_neg[neg_j.repeat(n_r - 1, axis=0)]
    # In cell i: +F_{i+1/2} = +c_neg * f_{i+1}. In cell i+1: -F_{i+1/2} = -c_neg * f_{i+1} (positive diag!).
    rows.extend([r_nl, r_n])
    cols.extend([r_n, r_n])
    vals.extend([v_n, -v_n])

    # Left boundary (i = 0)
    j_pos = np.where(mu_c > 0.0)[0]
    j_neg = np.where(mu_c < 0.0)[0]
    # mu > 0: incoming BC f_in_pos => -F_{-1/2} = -mu * v2_B[0] * f_in_pos moves to RHS as +mu * v2_B[0] * dmu * f_in_pos
    idx0_pos = j_pos
    rhs[idx0_pos] += mu_c[j_pos] * v2_B[0] * dmu * f_in_pos[j_pos]
    # mu < 0: free outflow => -F_{-1/2} = -mu * v2_B[0] * f_0 (positive diag!)
    idx0_neg = j_neg
    rows.append(idx0_neg)
    cols.append(idx0_neg)
    vals.append(-mu_c[j_neg] * v2_B[0] * dmu)

    # Right boundary (i = n_r - 1)
    base_last = (n_r - 1) * n_mu
    # mu > 0: free outflow => +F_{n_r-1/2} = +mu * v2_B[-1] * f_{-1} (positive diag!)
    idx1_pos = base_last + j_pos
    rows.append(idx1_pos)
    cols.append(idx1_pos)
    vals.append(mu_c[j_pos] * v2_B[-1] * dmu)
    # mu < 0: incoming halo BC => +F_{n_r-1/2} = +mu * v2_B[-1] * f_halo_out => RHS -= mu * v2_B[-1] * dmu * f_halo_out
    idx1_neg = base_last + j_neg
    rhs[idx1_neg] -= mu_c[j_neg] * v2_B[-1] * dmu * f_halo_out

    # Internal mu-face fluxes (j+1/2 for j=0..n_mu-2)
    i_all = np.arange(n_r)[:, None]
    j_in = np.arange(n_mu - 1)[None, :]
    idx_b = (i_all * n_mu + j_in).ravel()
    idx_t = (i_all * n_mu + (j_in + 1)).ravel()

    a_face = 0.5 * one_m_mu2_f[None, :] * v2_B[:, None] * foc_rate_r[:, None] * ds_cell[:, None]
    d_face = v_B[:, None] * D_mumu * (ds_cell[:, None] / dmu)

    # Upwind advection + centered diffusion: G_{j+1/2} = max(a,0)*f_b + min(a,0)*f_t - d*(f_t - f_b)
    #   = (max(a,0) + d) * f_b + (min(a,0) - d) * f_t
    c_b = (np.maximum(a_face, 0.0) + d_face).ravel()
    c_t = (np.minimum(a_face, 0.0) - d_face).ravel()  # <= 0

    # Cell b gets +G_{j+1/2}; cell t gets -G_{j+1/2}
    rows.extend([idx_b, idx_b, idx_t, idx_t])
    cols.extend([idx_b, idx_t, idx_b, idx_t])
    vals.extend([c_b, c_t, -c_b, -c_t])

    # Optional Coulomb energy-loss (slowing-down into core) ablation on diagonal:
    # Exact high-speed Chandrasekhar drag on f ~ exp(-K/T_loss) gives nu_loss = (Gamma_ee/v^3)*(2K/T_loss).
    # Primary model keeps coulomb_loss_fac = 0.0 (strictly particle-flux conserving).
    if coulomb_loss_fac > 0.0:
        gamma_ee = bg["n_e"] * E_CHARGE ** 4 * ln_lambda / (4.0 * math.pi * EPS0 ** 2 * M_E ** 2)
        nu_loss = coulomb_loss_fac * (gamma_ee / (v ** 3)) * (2.0 * K_ev / T_loss_ev)
        diag_loss = np.repeat(nu_loss * v_B * ds_cell * dmu, n_mu)
        all_idx = np.arange(N)
        rows.append(all_idx)
        cols.append(all_idx)
        vals.append(diag_loss)

    R = np.concatenate(rows)
    C = np.concatenate(cols)
    V = np.concatenate(vals)
    mat = sp.csc_matrix((V, (R, C)), shape=(N, N))
    sol = spla.spsolve(mat, rhs)
    f = sol.reshape((n_r, n_mu))

    # Exact discrete cell-face particle flux across internal faces i+1/2 (conserved to machine precision when loss=0!)
    flux_face = (
        np.sum(f[:-1, j_pos] * mu_c[None, j_pos], axis=1) * v2_B[:-1] * dmu
        + np.sum(f[1:, j_neg] * mu_c[None, j_neg], axis=1) * v2_B[1:] * dmu
    )
    # Also node-evaluated flux (for comparison)
    flux_r = np.sum(f * mu_c[None, :], axis=1) * v2_B * dmu
    flux_in_left = (
        float(np.sum(f_in_pos[j_pos] * mu_c[j_pos]) * v2_B[0] * dmu)
        + float(np.sum(f[0, j_neg] * mu_c[j_neg]) * v2_B[0] * dmu)
    )
    flux_rel_err = float(np.max(np.abs(flux_face - flux_in_left)) / max(abs(flux_in_left), 1e-30))
    flux_node_err = float(np.max(np.abs(flux_r - flux_r[0])) / max(abs(flux_r[0]), 1e-30))
    # Anti-sunward flux (mu > 0), sunward flux (mu < 0), strahl PAW (FWHM/2 or RMS angle for mu > 0)
    f_pos = np.maximum(f[:, j_pos], 0.0)
    mu_pos = mu_c[j_pos]
    alpha_pos = np.arccos(mu_pos)
    norm_pos = np.sum(f_pos, axis=1) * dmu
    alpha_rms_deg = np.degrees(
        np.sqrt(np.sum(f_pos * (alpha_pos[None, :] ** 2), axis=1) * dmu / np.maximum(norm_pos, 1e-30))
    )
    # Half-width at half-maximum (HWHM) of strahl at each r
    paw_hwhm_deg = np.zeros(n_r, dtype=np.float64)
    for i in range(n_r):
        fp = f_pos[i]
        pk = float(np.max(fp))
        if pk > 1e-30:
            # Interpolate crossing of 0.5*pk moving from mu=1 downward
            fp_rev = fp[::-1]
            al_rev = np.degrees(alpha_pos[::-1])
            below = np.where(fp_rev <= 0.5 * pk)[0]
            if len(below) > 0:
                ib = int(below[0])
                if ib == 0:
                    paw_hwhm_deg[i] = float(al_rev[0])
                else:
                    y0, y1 = float(fp_rev[ib - 1]), float(fp_rev[ib])
                    x0, x1 = float(al_rev[ib - 1]), float(al_rev[ib])
                    frac = (0.5 * pk - y0) / (y1 - y0) if abs(y1 - y0) > 1e-30 else 0.0
                    paw_hwhm_deg[i] = x0 + frac * (x1 - x0)
            else:
                paw_hwhm_deg[i] = 90.0

    # Proton-frame heat-flux integrand in this energy band: q_W(r) ~ K_ev * int mu * v^2 * f dmu
    q_w = K_ev * v * v * np.sum(f * mu_c[None, :], axis=1) * dmu
    # Isotropic-equivalent denominator for mean cosine <mu> = q_w / q_iso_w
    q_iso_w = K_ev * v * v * np.sum(f, axis=1) * dmu
    # Forward anti-sunward (mu > 0) and sunward (mu < 0) components (cf. Halekas+2021 Q+, Q-)
    q_pos_w = K_ev * v * v * np.sum(f[:, j_pos] * mu_c[None, j_pos], axis=1) * dmu
    q_neg_w = K_ev * v * v * np.sum(f[:, j_neg] * mu_c[None, j_neg], axis=1) * dmu
    # Omnidirectional density integrand: n_W(r) ~ v * int f dmu
    n_w = v * np.sum(f, axis=1) * dmu
    # Fractional sunward (halo/backscattered) density
    n_back_frac = np.sum(f[:, j_neg], axis=1) / np.maximum(np.sum(f, axis=1), 1e-30)

    return {
        "W_ev": float(W_ev),
        "K_ev": K_ev,
        "flux_r": flux_r,
        "flux_rel_err": flux_rel_err,
        "flux_node_err": flux_node_err,
        "min_f": float(np.min(f)),
        "q_w": q_w,
        "q_iso_w": q_iso_w,
        "q_pos_w": q_pos_w,
        "q_neg_w": q_neg_w,
        "n_w": n_w,
        "n_back_frac": n_back_frac,
        "alpha_rms_deg": alpha_rms_deg,
        "paw_hwhm_deg": paw_hwhm_deg,
        "f_end": f[-1],
        "mu_c": mu_c,
    }


def integrate_strahl_spectrum(
    bg: dict,
    *,
    n_mu: int = 64,
    n_W: int = 12,
    T_s_0_ev: float = 95.0,
    sigma_alpha_deg: float = 20.0,
    **kwargs,
) -> dict:
    """Integrate steady-state FP equation over total energy W for a Maxwellian strahl
    injected at 10 R_sun with temperature T_s_0_ev (~mean energy 190 eV, matching
    Halekas+2020 ~173 eV near 0.17 au after weak ambipolar cooling!).
    """
    psi_1au = float(bg["psi_ev"][-1])
    # Cover K(1 au) from 40 eV to 1200 eV (Gauss-Legendre in log K_1au for crisp integration)
    k1_min, k1_max = 40.0, 1200.0
    xi, wi = np.polynomial.legendre.leggauss(n_W)
    ln_k1 = 0.5 * (math.log(k1_max) - math.log(k1_min)) * xi + 0.5 * (math.log(k1_max) + math.log(k1_min))
    dln_k1 = 0.5 * (math.log(k1_max) - math.log(k1_min)) * wi
    K1_nodes = np.exp(ln_k1)
    W_nodes = K1_nodes + psi_1au
    w_dW = K1_nodes * dln_k1  # quadrature weights for int dW

    mu_e = np.linspace(-1.0, 1.0, n_mu + 1)
    mu_c = 0.5 * (mu_e[:-1] + mu_e[1:])
    sin2 = np.maximum(0.0, 1.0 - mu_c * mu_c)
    sig_rad = math.radians(sigma_alpha_deg)
    ang_beam = np.exp(-sin2 / (sig_rad * sig_rad))

    n_r = len(bg["r"])
    q_tot = np.zeros(n_r, dtype=np.float64)
    q_iso_tot = np.zeros(n_r, dtype=np.float64)
    q_pos_tot = np.zeros(n_r, dtype=np.float64)
    q_neg_tot = np.zeros(n_r, dtype=np.float64)
    n_tot = np.zeros(n_r, dtype=np.float64)
    gamma_tot = np.zeros(n_r, dtype=np.float64)
    max_flux_err = 0.0
    max_node_err = 0.0
    min_f_all = 0.0

    for w_ev, wt in zip(W_nodes, w_dW):
        K0_ev = w_ev - float(bg["psi_ev"][0])
        f_in = math.exp(-K0_ev / T_s_0_ev) * ang_beam
        res = solve_single_energy_fp(bg, float(w_ev), n_mu, f_in, **kwargs)
        q_tot += wt * res["q_w"]
        q_iso_tot += wt * res["q_iso_w"]
        q_pos_tot += wt * res["q_pos_w"]
        q_neg_tot += wt * res["q_neg_w"]
        n_tot += wt * res["n_w"]
        gamma_tot += wt * res["flux_r"]
        max_flux_err = max(max_flux_err, res["flux_rel_err"])
        max_node_err = max(max_node_err, res["flux_node_err"])
        min_f_all = min(min_f_all, res["min_f"])

    # Mean cosine / heat-flux efficiency <mu>(r) = q_tot / q_iso_tot
    mu_mean = q_tot / np.maximum(q_iso_tot, 1e-30)
    # Zero-current core enthalpy correction: q_zc = q_tot - 2.5 * T_e(r) * (B * gamma_tot)
    # (note: in same units as q_tot = K_ev * B * flux_r, since 2.5 * T_e is in eV!)
    q_zc = q_tot - 2.5 * bg["T_e_ev"] * (bg["B"] * gamma_tot)
    # Saturation heat flux scaling: q_sat ~ n_e * T_e^(3/2) ~ r^(-2 - 1.5*alpha_T)
    q_sat_rel = (bg["n_e"] / bg["n_e"][0]) * (bg["T_e_ev"] / bg["T_e_ev"][0]) ** 1.5
    q_over_qsat = (q_tot / q_tot[0]) / q_sat_rel

    # Also evaluate clean fixed diagnostic channels matching Colomban+2024:
    # K(0.2 au) = 300 eV and 700 eV
    i_02 = int(np.argmin(np.abs(bg["r_au"] - 0.20)))
    W_300 = max(psi_1au + 40.0, 300.0 + float(bg["psi_ev"][i_02]))
    W_700 = 700.0 + float(bg["psi_ev"][i_02])
    r300 = solve_single_energy_fp(bg, W_300, n_mu, ang_beam, **kwargs)
    r700 = solve_single_energy_fp(bg, W_700, n_mu, ang_beam, **kwargs)

    # Fit effective heat-flux power law q_e ~ r^(-alpha_q) on [0.13, 1.0] au and [0.13, 0.30] au
    def _fit_alpha(arr, r_lo, r_hi):
        m = (bg["r_au"] >= r_lo) & (bg["r_au"] <= r_hi) & (arr > 0.0)
        if np.sum(m) < 4:
            return None
        slope = np.polyfit(np.log(bg["r_au"][m]), np.log(arr[m]), 1)[0]
        return float(-slope)

    i_03 = int(np.argmin(np.abs(bg["r_au"] - 0.30)))
    i_05 = int(np.argmin(np.abs(bg["r_au"] - 0.50)))
    i_10 = n_r - 1
    return {
        "r_au": bg["r_au"].tolist(),
        "r_rs": bg["r_rs"].tolist(),
        "q_tot_norm": (q_tot / q_tot[0]).tolist(),
        "q_pos_norm": (q_pos_tot / q_tot[0]).tolist(),
        "q_neg_norm": (q_neg_tot / q_tot[0]).tolist(),
        "q_zc_norm": (q_zc / q_tot[0]).tolist(),
        "q_over_qsat_rel": q_over_qsat.tolist(),
        "q_ratio_1au_to_013au": float(q_tot[i_10] / q_tot[int(np.argmin(np.abs(bg["r_au"] - 0.13)))]),
        "q_1au_norm": float(q_tot[i_10] / q_tot[0]),
        "q_zc_1au_norm": float(q_zc[i_10] / q_tot[0]),
        "q_pos_1au_norm": float(q_pos_tot[i_10] / q_tot[0]),
        "q_030au_norm": float(q_tot[i_03] / q_tot[0]),
        "q_050au_norm": float(q_tot[i_05] / q_tot[0]),
        "q_pos_030au_norm": float(q_pos_tot[i_03] / q_tot[0]),
        "q_over_qsat_1au": float(q_over_qsat[i_10]),
        "q_over_qsat_030au": float(q_over_qsat[i_03]),
        "back_frac_300_02au": float(r300["n_back_frac"][i_02]),
        "back_frac_300_03au": float(r300["n_back_frac"][i_03]),
        "alpha_q_013_1au": _fit_alpha(q_tot, 0.13, 1.0),
        "alpha_q_013_030": _fit_alpha(q_tot, 0.13, 0.30),
        "alpha_q_020_1au": _fit_alpha(q_tot, 0.20, 1.0),
        "alpha_q_005_1au": _fit_alpha(q_tot, 0.05, 1.0),
        "alpha_qpos_013_1au": _fit_alpha(q_pos_tot, 0.13, 1.0),
        "alpha_qzc_013_1au": _fit_alpha(q_zc, 0.13, 1.0),
        "alpha_rms_300_deg": r300["alpha_rms_deg"].tolist(),
        "paw_hwhm_300_deg": r300["paw_hwhm_deg"].tolist(),
        "paw_hwhm_300_02au": float(r300["paw_hwhm_deg"][i_02]),
        "paw_hwhm_300_03au": float(r300["paw_hwhm_deg"][i_03]),
        "paw_hwhm_300_1au": float(r300["paw_hwhm_deg"][i_10]),
        "paw_hwhm_700_03au": float(r700["paw_hwhm_deg"][i_03]),
        "paw_hwhm_700_1au": float(r700["paw_hwhm_deg"][i_10]),
        "mu_mean": mu_mean.tolist(),
        "mu_mean_030au": float(mu_mean[i_03]),
        "mu_mean_1au": float(mu_mean[i_10]),
        "n_tot_030au_rel": float(n_tot[i_03] / n_tot[0]),
        "back_frac_300_1au": float(r300["n_back_frac"][i_10]),
        "max_flux_rel_err": float(max_flux_err),
        "max_node_err": float(max_node_err),
        "min_f_all": float(min_f_all),
        "n_r": n_r,
        "n_mu": n_mu,
        "n_W": n_W,
    }


def solve_continuous_slowdown_fp(
    bg: dict,
    *,
    n_mu: int = 64,
    n_W: int = 48,
    T_s_0_ev: float = 95.0,
    sigma_alpha_deg: float = 20.0,
    use_path_lengthening: bool = False,
    nu_bg_ref: float = 1.0e-5,
    boris_interp: BorisVarInterpolator | None = None,
    dB_w_sb: float = 0.03,
    delta_B_dip: float = 0.30,
    f_wh_dip: float = 0.15,
    n_dips_per_sb: float = 2.0,
    g_cs_inner: float = 0.50,
    g_cs_outer: float = 0.0,
    coulomb_drag_fac: float = 1.0,
    ln_lambda: float = 24.0,
) -> dict:
    """Exact particle-number-conserving 3D (s, W, mu) continuous Coulomb slowing-down PDE.

    Replaces the linear Chandrasekhar sink nu_loss=(Gamma_ee/v^3)*(2K/T_loss) with exact
    high-speed e-e dynamical friction +(m_e * Gamma_ee / B) * df/dW, solved by downward
    upwind energy marching from K(1 au)=1500 eV down to 40 eV (zero free T_loss parameter;
    global discrete particle balance across spatial + bottom-W boundaries holds to ~1e-15).
    """
    r = bg["r"]
    r_rs = bg["r_rs"]
    B = bg["B"]
    n_r = len(r)
    ds_dr = bg["ds_dr_sb"] if use_path_lengthening else bg["ds_dr_parker"]
    psi_1au = float(bg["psi_ev"][-1])

    k1_edges = np.geomspace(40.0, 1500.0, n_W + 1)
    k1_c = np.sqrt(k1_edges[:-1] * k1_edges[1:])
    dW_ev = np.diff(k1_edges)
    W_c = k1_c + psi_1au

    dr_cell = np.empty(n_r, dtype=np.float64)
    dr_cell[0] = 0.5 * (r[1] - r[0])
    dr_cell[-1] = 0.5 * (r[-1] - r[-2])
    dr_cell[1:-1] = 0.5 * (r[2:] - r[:-2])
    ds_cell = dr_cell * ds_dr

    mu_e = np.linspace(-1.0, 1.0, n_mu + 1)
    dmu = mu_e[1] - mu_e[0]
    mu_c = 0.5 * (mu_e[:-1] + mu_e[1:])
    mu_f = mu_e[1:-1]
    one_m_mu2_f = 1.0 - mu_f * mu_f
    j_pos = np.where(mu_c > 0.0)[0]
    j_neg = np.where(mu_c < 0.0)[0]
    ang_beam = np.exp(-np.maximum(0.0, 1.0 - mu_c * mu_c) / (math.radians(sigma_alpha_deg) ** 2))

    dlnB_dr = np.gradient(np.log(B), r, edge_order=2)
    gamma_ee = bg["n_e"] * E_CHARGE ** 4 * ln_lambda / (4.0 * math.pi * EPS0 ** 2 * M_E ** 2)
    c_W = coulomb_drag_fac * (M_E * gamma_ee / (E_CHARGE * B))

    q_tot = np.zeros(n_r, dtype=np.float64)
    flux_in_tot = 0.0
    flux_out_right_tot = 0.0
    flux_out_left_tot = 0.0
    flux_out_bottom = 0.0
    f_above = np.zeros((n_r, n_mu), dtype=np.float64)

    for k in range(n_W - 1, -1, -1):
        W_ev = float(W_c[k])
        dWk = float(dW_ev[k])
        K_ev = W_ev - bg["psi_ev"]
        v = np.sqrt(2.0 * E_CHARGE * K_ev / M_E)
        v2_B = (v * v) / B
        v_B = v / B
        foc_rate_r = (-bg["dpsi_dr_ev"] / K_ev - dlnB_dr) / ds_dr

        nu_c = coulomb_deflection_nu(bg["n_e"], bg["T_e_ev"], v, ln_lambda=ln_lambda)
        nu_bg = background_whistler_nu(r, K_ev, nu_bg_ref=nu_bg_ref)
        D_mumu = 0.5 * (nu_c[:, None] + nu_bg[:, None]) * one_m_mu2_f[None, :]
        if boris_interp is not None and f_wh_dip > 0.0 and dB_w_sb > 0.0:
            g_cs = np.zeros(n_r, dtype=np.float64)
            g_cs[(r_rs >= 28.0) & (r_rs <= 65.0)] = g_cs_inner
            g_cs[r_rs > 65.0] = g_cs_outer
            idx_act = np.where(g_cs > 0.0)[0]
            if len(idx_act) > 0:
                abs_mf = np.abs(mu_f)
                active = (mu_f > 0.0).astype(np.float64)
                nu_sb_eff = bg["nu_sb_avg"] / (bg["lambda_sb"] if use_path_lengthening else 1.0)
                for i in idx_act:
                    var_d = boris_interp.var_dmu_dip(np.full(len(mu_f), K_ev[i]), abs_mf, dB_w_sb, delta_B_dip=delta_B_dip)
                    D_mumu[i] += 0.5 * (n_dips_per_sb * nu_sb_eff[i] * v[i] * abs_mf) * f_wh_dip * g_cs[i] * var_d * active

        N = n_r * n_mu
        rows, cols, vals = [], [], []
        rhs = np.zeros(N, dtype=np.float64)
        ii = np.arange(n_r - 1)[:, None]
        jj = np.arange(n_mu)[None, :]
        idx_l = ii * n_mu + jj
        idx_r = (ii + 1) * n_mu + jj
        pos_j = (mu_c > 0.0)[None, :]
        mask_p = pos_j.repeat(n_r - 1, axis=0)
        c_pos = (mu_c[None, :] * v2_B[:-1, None] * dmu) * pos_j
        rows.extend([idx_l[mask_p], idx_r[mask_p]])
        cols.extend([idx_l[mask_p], idx_l[mask_p]])
        vals.extend([c_pos[mask_p], -c_pos[mask_p]])
        neg_j = ~pos_j
        mask_n = neg_j.repeat(n_r - 1, axis=0)
        c_neg = (mu_c[None, :] * v2_B[1:, None] * dmu) * neg_j
        rows.extend([idx_l[mask_n], idx_r[mask_n]])
        cols.extend([idx_r[mask_n], idx_r[mask_n]])
        vals.extend([c_neg[mask_n], -c_neg[mask_n]])

        K0_ev = W_ev - float(bg["psi_ev"][0])
        f_in = math.exp(-K0_ev / T_s_0_ev) * ang_beam
        rhs[j_pos] += mu_c[j_pos] * v2_B[0] * dmu * f_in[j_pos]
        rows.append(j_neg); cols.append(j_neg); vals.append(-mu_c[j_neg] * v2_B[0] * dmu)
        base_last = (n_r - 1) * n_mu
        rows.append(base_last + j_pos); cols.append(base_last + j_pos); vals.append(mu_c[j_pos] * v2_B[-1] * dmu)

        i_all = np.arange(n_r)[:, None]
        j_in = np.arange(n_mu - 1)[None, :]
        idx_b = (i_all * n_mu + j_in).ravel()
        idx_t = (i_all * n_mu + (j_in + 1)).ravel()
        a_face = 0.5 * one_m_mu2_f[None, :] * v2_B[:, None] * foc_rate_r[:, None] * ds_cell[:, None]
        d_face = v_B[:, None] * D_mumu * (ds_cell[:, None] / dmu)
        c_b = (np.maximum(a_face, 0.0) + d_face).ravel()
        c_t = (np.minimum(a_face, 0.0) - d_face).ravel()
        rows.extend([idx_b, idx_b, idx_t, idx_t])
        cols.extend([idx_b, idx_t, idx_b, idx_t])
        vals.extend([c_b, c_t, -c_b, -c_t])

        if coulomb_drag_fac > 0.0:
            w_coeff = (c_W / dWk) * ds_cell * dmu
            diag_w = np.repeat(w_coeff, n_mu)
            all_idx = np.arange(N)
            rows.append(all_idx); cols.append(all_idx); vals.append(diag_w)
            rhs += diag_w * f_above.ravel()

        mat = sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(N, N))
        f = spla.spsolve(mat, rhs).reshape((n_r, n_mu))
        f_above = f

        q_tot += dWk * K_ev * v * v * np.sum(f * mu_c[None, :], axis=1) * dmu
        flux_in_tot += dWk * float(np.sum(f_in[j_pos] * mu_c[j_pos]) * v2_B[0] * dmu)
        flux_out_left_tot += dWk * float(np.sum(f[0, j_neg] * (-mu_c[j_neg])) * v2_B[0] * dmu)
        flux_out_right_tot += dWk * float(np.sum(f[-1, j_pos] * mu_c[j_pos]) * v2_B[-1] * dmu)
        if k == 0:
            flux_out_bottom = float(np.sum(c_W[:, None] * f * ds_cell[:, None] * dmu))

    return {
        "q_1au_norm": float(q_tot[-1] / q_tot[0]),
        "global_particle_balance_rel_err": float(abs((flux_out_right_tot + flux_out_left_tot + flux_out_bottom) - flux_in_tot) / flux_in_tot),
        "core_thermalized_frac": float(flux_out_bottom / flux_in_tot),
        "n_W": n_W,
    }


def run_exospheric_benchmark() -> dict:
    """Verify exact collisionless exospheric limit (D=0, Psi=0):
    flux conservation and adiabatic magnetic moment focusing sin^2(alpha)/B = const.
    """
    r_grid = np.geomspace(10.0 * R_SUN, AU, 320)
    bg = solar_wind_background(r_grid, ambipolar_factor=0.0, sb_filling_mode="none")
    mu_e = np.linspace(-1.0, 1.0, 257)
    mu_c = 0.5 * (mu_e[:-1] + mu_e[1:])
    # Narrow beam centered at alpha_0 = 30 deg -> mu_0 = sqrt(3)/2
    sin0 = 0.5
    sin_c = np.sqrt(np.maximum(0.0, 1.0 - mu_c * mu_c))
    f_in = np.exp(-((sin_c - sin0) / 0.06) ** 2) * (mu_c > 0.0)
    res = solve_single_energy_fp(bg, 300.0, 256, f_in, use_path_lengthening=False, use_coulomb=False, nu_bg_ref=0.0)
    # Check peak alpha at 0.2 au and 1 au against exact adiabatic sin(alpha) = sin0 * sqrt(B/B0)
    checks = []
    for r_target_au in (0.10, 0.20, 0.50, 1.00):
        idx = int(np.argmin(np.abs(bg["r_au"] - r_target_au)))
        sin_exact = sin0 * math.sqrt(bg["B"][idx] / bg["B"][0])
        alpha_exact = math.degrees(math.asin(sin_exact))
        checks.append({
            "r_au": float(bg["r_au"][idx]),
            "alpha_exact_deg": alpha_exact,
            "alpha_rms_num_deg": float(res["alpha_rms_deg"][idx]),
            "flux_rel_err": res["flux_rel_err"],
        })
    return {
        "max_flux_rel_err": res["flux_rel_err"],
        "min_f": res["min_f"],
        "checks": checks,
    }


def main():
    t0 = time.time()
    base_dir = pathlib.Path(__file__).resolve().parent
    boris_path = base_dir / "data" / "boris_dip_results.json"
    out_dir = base_dir / "data"
    out_dir.mkdir(parents=True, exist_ok=True)

    bi = BorisVarInterpolator(boris_path, delta_B_dip=0.30)

    print("[fp] Running exospheric collisionless benchmark...")
    exo = run_exospheric_benchmark()
    print(f"  flux_rel_err={exo['max_flux_rel_err']:.3e}, min_f={exo['min_f']:.3e}")
    for c in exo["checks"]:
        print(f"  r={c['r_au']:.2f} au: alpha_exact={c['alpha_exact_deg']:.2f} deg, num={c['alpha_rms_num_deg']:.2f} deg")

    # Headline resolution: N_r = 160, N_mu = 64, N_W = 12 (convergence verified up to 320x128x16!)
    N_r, N_mu, N_W = 160, 64, 12
    r_grid = np.geomspace(10.0 * R_SUN, AU, N_r)
    # Revised PSP-anchored baseline:
    #   - Path-averaged dip-encounter rate: nu_SB_avg = P_SB * nu_SB_cond (divided by lambda_SB in PDE arc length)
    #   - Path lengthening from Li+2026 size x rate: f_SB_med = P_SB * nu_SB_cond * D_SB_med (plateaued > 55 R_sun),
    #     lambda_SB = 1 / (1 - kappa_fold * f_SB_med) with mid-range nominal kappa_fold = 2.0
    #     (swept across [1.0, 3.8] up to the formal product upper bound 2*1.9 = 3.8).
    bg = solar_wind_background(
        r_grid,
        ambipolar_factor=0.80,
        sb_filling_mode="li2026_cap050",
        sb_nu_mode="li2026_plateau",
        sb_path_mode="li2026_size_rate_plateau",
        kappa_fold=2.0,
    )

    # Check Colomban+2024 calibration of background strahl-aligned whistlers (0.5 -> 0.75 au ~ +10 deg broadening)
    print("[fp] Checking Colomban+2024 background calibration...")
    calib = []
    for nu_bg in (0.0, 1.0e-6, 2.5e-6, 5.0e-6, 1.0e-5):
        r_c = integrate_strahl_spectrum(bg, n_mu=N_mu, n_W=N_W, use_path_lengthening=False, use_coulomb=True, nu_bg_ref=nu_bg)
        i_05 = int(np.argmin(np.abs(bg["r_au"] - 0.50)))
        i_075 = int(np.argmin(np.abs(bg["r_au"] - 0.75)))
        d_paw = r_c["paw_hwhm_300_deg"][i_075] - r_c["paw_hwhm_300_deg"][i_05]
        d_rms = r_c["alpha_rms_300_deg"][i_075] - r_c["alpha_rms_300_deg"][i_05]
        calib.append({
            "nu_bg_ref": nu_bg,
            "alpha_q_013_1au": r_c["alpha_q_013_1au"],
            "alpha_q_020_1au": r_c["alpha_q_020_1au"],
            "paw_050": r_c["paw_hwhm_300_deg"][i_05],
            "paw_075": r_c["paw_hwhm_300_deg"][i_075],
            "d_paw_05_075": d_paw,
            "d_rms_05_075": d_rms,
            "q_1au_norm": r_c["q_1au_norm"],
        })
        print(f"  nu_bg={nu_bg:.1e}: alpha_q(0.13-1)={r_c['alpha_q_013_1au']:.3f}, "
              f"PAW(0.5->0.75)={r_c['paw_hwhm_300_deg'][i_05]:.1f}->{r_c['paw_hwhm_300_deg'][i_075]:.1f} (d={d_paw:+.1f} deg)")

    # Calibrated to Colomban+2024: nu_bg_ref = 1.0e-5 s^-1 gives PAW(0.5->0.75) = 19.3->22.0 deg,
    # quadrature broadening sqrt(22.0^2 - 19.3^2) = 10.5 deg per 0.25 au (matches ~10 deg!).
    nu_bg_cal = 1.0e-5

    print("[fp] Running 4-way ablations (both conservative AND Coulomb slowing-down)...")
    ablations = {}
    ab_specs = {
        "A_coulomb_only": dict(use_path_lengthening=False, use_coulomb=True, nu_bg_ref=0.0),
        "B_coulomb_plus_bg_whistler": dict(use_path_lengthening=False, use_coulomb=True, nu_bg_ref=nu_bg_cal),
        "C_bg_plus_path_len": dict(use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal),
        "D1_full_psp_dBw001": dict(
            use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=bi, dB_w_sb=0.01, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
        ),
        "D2_full_psp_dBw003": dict(
            use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=bi, dB_w_sb=0.03, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
        ),
        "D2_sym_psp_dBw003": dict(
            use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=bi, dB_w_sb=0.03, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
            sb_active_mu="symmetric",
        ),
        "D3_full_psp_dBw010_peak": dict(
            use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=bi, dB_w_sb=0.10, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
        ),
        "D4_full_psp_dBw0005_mean": dict(
            use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=bi, dB_w_sb=0.005, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
        ),
        "E1_no_path_only_dips_dBw0005": dict(
            use_path_lengthening=False, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=bi, dB_w_sb=0.005, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
        ),
        "E1_no_path_only_dips_dBw001": dict(
            use_path_lengthening=False, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=bi, dB_w_sb=0.01, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
        ),
        "E1_no_path_only_dips_dBw003": dict(
            use_path_lengthening=False, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=bi, dB_w_sb=0.03, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
        ),
        "E1_no_path_only_dips_dBw010": dict(
            use_path_lengthening=False, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=bi, dB_w_sb=0.10, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
        ),
        "E2_ext_to_1au_dBw001": dict(
            use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=bi, dB_w_sb=0.01, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.50,
        ),
        "E3_ext_to_1au_dBw003": dict(
            use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=bi, dB_w_sb=0.03, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.50,
        ),
        "E3_sym_ext_1au_dBw003": dict(
            use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=bi, dB_w_sb=0.03, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.50,
            sb_active_mu="symmetric",
        ),
        "F1_coulomb_plus_sb_nobg_dBw003": dict(
            use_path_lengthening=True, use_coulomb=True, nu_bg_ref=0.0,
            boris_interp=bi, dB_w_sb=0.03, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
        ),
        # Coulomb slowing-down (core thermalization) matched 4-way ablations (exact T_loss = T_s0 = 95 eV)
        "B_drag_ref": dict(use_path_lengthening=False, use_coulomb=True, nu_bg_ref=nu_bg_cal, coulomb_loss_fac=1.0, T_loss_ev=95.0),
        "C_drag_path_only": dict(use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal, coulomb_loss_fac=1.0, T_loss_ev=95.0),
        "E1_drag_dips_only_dBw0005": dict(
            use_path_lengthening=False, use_coulomb=True, nu_bg_ref=nu_bg_cal, coulomb_loss_fac=1.0, T_loss_ev=95.0,
            boris_interp=bi, dB_w_sb=0.005, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
        ),
        "E1_drag_dips_only_dBw001": dict(
            use_path_lengthening=False, use_coulomb=True, nu_bg_ref=nu_bg_cal, coulomb_loss_fac=1.0, T_loss_ev=95.0,
            boris_interp=bi, dB_w_sb=0.01, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
        ),
        "E1_drag_dips_only_dBw003": dict(
            use_path_lengthening=False, use_coulomb=True, nu_bg_ref=nu_bg_cal, coulomb_loss_fac=1.0, T_loss_ev=95.0,
            boris_interp=bi, dB_w_sb=0.03, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
        ),
        "E1_drag_dips_only_dBw010": dict(
            use_path_lengthening=False, use_coulomb=True, nu_bg_ref=nu_bg_cal, coulomb_loss_fac=1.0, T_loss_ev=95.0,
            boris_interp=bi, dB_w_sb=0.10, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
        ),
        "D1_drag_full_dBw001": dict(
            use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal, coulomb_loss_fac=1.0, T_loss_ev=95.0,
            boris_interp=bi, dB_w_sb=0.01, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
        ),
        "D2_drag_full_dBw003": dict(
            use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal, coulomb_loss_fac=1.0, T_loss_ev=95.0,
            boris_interp=bi, dB_w_sb=0.03, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
        ),
        "D3_drag_full_dBw010": dict(
            use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal, coulomb_loss_fac=1.0, T_loss_ev=95.0,
            boris_interp=bi, dB_w_sb=0.10, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
        ),
        "D4_drag_full_dBw0005": dict(
            use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal, coulomb_loss_fac=1.0, T_loss_ev=95.0,
            boris_interp=bi, dB_w_sb=0.005, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
        ),
        "E3_drag_ext_1au_dBw003": dict(
            use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal, coulomb_loss_fac=1.0, T_loss_ev=95.0,
            boris_interp=bi, dB_w_sb=0.03, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.50,
        ),
    }
    for name, kw in ab_specs.items():
        r_ab = integrate_strahl_spectrum(bg, n_mu=N_mu, n_W=N_W, **kw)
        ablations[name] = r_ab
        print(f"  {name:32s}: q_1au={r_ab['q_1au_norm']:.4e}, q_030={r_ab['q_030au_norm']:.4e}, "
              f"alpha_q(0.13-1)={r_ab['alpha_q_013_1au']:.3f}, PAW300(0.3/1)={r_ab['paw_hwhm_300_03au']:.1f}/{r_ab['paw_hwhm_300_1au']:.1f} deg, "
              f"flux_err={r_ab['max_flux_rel_err']:.2e}")

    # Also store radial profiles at the formal upper folding bound kappa_fold = 3.8 (2*z_in=2, c_mean=1.9)
    bg_k38 = solar_wind_background(
        r_grid,
        ambipolar_factor=0.80,
        sb_filling_mode="li2026_cap050",
        sb_nu_mode="li2026_plateau",
        sb_path_mode="li2026_size_rate_plateau",
        kappa_fold=3.8,
    )
    k38_ab_specs = {
        "C_drag_path_only_k38": dict(use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal, coulomb_loss_fac=1.0, T_loss_ev=95.0),
        "D4_drag_full_k38_dBw0005": dict(
            use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal, coulomb_loss_fac=1.0, T_loss_ev=95.0,
            boris_interp=bi, dB_w_sb=0.005, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
        ),
        "D1_drag_full_k38_dBw001": dict(
            use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal, coulomb_loss_fac=1.0, T_loss_ev=95.0,
            boris_interp=bi, dB_w_sb=0.01, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
        ),
        "D2_drag_full_k38_dBw003": dict(
            use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal, coulomb_loss_fac=1.0, T_loss_ev=95.0,
            boris_interp=bi, dB_w_sb=0.03, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
        ),
        "D3_drag_full_k38_dBw010": dict(
            use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal, coulomb_loss_fac=1.0, T_loss_ev=95.0,
            boris_interp=bi, dB_w_sb=0.10, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
        ),
    }
    for name, kw in k38_ab_specs.items():
        r_ab = integrate_strahl_spectrum(bg_k38, n_mu=N_mu, n_W=N_W, **kw)
        ablations[name] = r_ab
        print(f"  {name:32s}: q_1au={r_ab['q_1au_norm']:.4e}, alpha_q(0.13-1)={r_ab['alpha_q_013_1au']:.3f}, "
              f"PAW300(0.3/1)={r_ab['paw_hwhm_300_03au']:.1f}/{r_ab['paw_hwhm_300_1au']:.1f} deg")

    # Baseline reference = B (Coulomb + bg whistlers, NO switchbacks!)
    q_ref_1au = ablations["B_coulomb_plus_bg_whistler"]["q_1au_norm"]
    q_ref_030 = ablations["B_coulomb_plus_bg_whistler"]["q_030au_norm"]
    q_ref_coul_1au = ablations["A_coulomb_only"]["q_1au_norm"]

    print("\n=== Relative changes vs matched baseline (B or B_drag_ref) ===")
    q_drag_ref = ablations["B_drag_ref"]["q_1au_norm"]
    mu_ref_030 = ablations["B_coulomb_plus_bg_whistler"]["mu_mean_030au"]
    for name, r_ab in ablations.items():
        ref_q = q_drag_ref if "_drag_" in name else q_ref_1au
        dq1 = (r_ab["q_1au_norm"] - ref_q) / ref_q * 100.0
        dmu03 = (r_ab["mu_mean_030au"] - mu_ref_030) / mu_ref_030 * 100.0
        print(f"  {name:32s}: dQ(1au)={dq1:+6.2f}%, d<mu>(0.3au)={dmu03:+6.2f}%, PAW03={r_ab['paw_hwhm_300_03au']:4.1f}")

    # 2D Critical Threshold Maps in (f_eff = f_{wh|dip} * g_cs * N_dips/2, dB_w/B0):
    # Uses path-averaged switchback rate nu_SB_avg = P_SB * nu_SB_cond (dips only, excl. path lengthening).
    # Matched-grid (n_mu=48, n_W=8) baselines eliminate grid-mismatch offset at f_eff -> 0.
    print("\n[fp] Computing critical threshold contour maps...")
    # Include exact nominal PSP value f_eff = 0.15 * 0.50 = 0.075 directly on the grid
    f_eff_grid = np.sort(np.unique(np.append(np.geomspace(0.01, 5.0, 14), 0.075)))
    dBw_grid = np.geomspace(0.002, 0.10, 12)
    b_map_cons = integrate_strahl_spectrum(bg, n_mu=48, n_W=8, use_path_lengthening=False, use_coulomb=True, nu_bg_ref=nu_bg_cal)
    b_map_drag = integrate_strahl_spectrum(
        bg, n_mu=48, n_W=8, use_path_lengthening=False, use_coulomb=True, nu_bg_ref=nu_bg_cal, coulomb_loss_fac=1.0, T_loss_ev=95.0
    )
    threshold_maps = {}
    for map_name, g_out, cl_fac in (
        ("psp_window_28_65Rs", 0.0, 0.0),
        ("extended_28_215Rs", 0.50, 0.0),
        ("psp_window_drag", 0.0, 1.0),
        ("extended_drag", 0.50, 1.0),
    ):
        b_ref_m = b_map_drag if cl_fac > 0.0 else b_map_cons
        ref_val = b_ref_m["q_1au_norm"]
        mu_ref_m = b_ref_m["mu_mean_030au"]
        paw_ref_m = b_ref_m["paw_hwhm_300_03au"]
        alpha_ref_m = b_ref_m["alpha_q_013_1au"]
        dq1_mat = np.zeros((len(f_eff_grid), len(dBw_grid)))
        dmu03_mat = np.zeros((len(f_eff_grid), len(dBw_grid)))
        dpaw03_mat = np.zeros((len(f_eff_grid), len(dBw_grid)))
        da_mat = np.zeros((len(f_eff_grid), len(dBw_grid)))
        for i_f, fe in enumerate(f_eff_grid):
            for i_b, dbw in enumerate(dBw_grid):
                r_m = integrate_strahl_spectrum(
                    bg, n_mu=48, n_W=8,
                    use_path_lengthening=False, use_coulomb=True, nu_bg_ref=nu_bg_cal,
                    boris_interp=bi, dB_w_sb=float(dbw), delta_B_dip=0.30,
                    f_wh_dip=float(fe), g_cs_inner=1.0, g_cs_outer=(1.0 if g_out > 0.0 else 0.0),
                    coulomb_loss_fac=cl_fac, T_loss_ev=95.0,
                )
                dq1_mat[i_f, i_b] = (r_m["q_1au_norm"] - ref_val) / ref_val
                dmu03_mat[i_f, i_b] = (r_m["mu_mean_030au"] - mu_ref_m) / mu_ref_m
                dpaw03_mat[i_f, i_b] = r_m["paw_hwhm_300_03au"] - paw_ref_m
                da_mat[i_f, i_b] = r_m["alpha_q_013_1au"] - alpha_ref_m
        threshold_maps[map_name] = {
            "f_eff_grid": f_eff_grid.tolist(),
            "dBw_grid": dBw_grid.tolist(),
            "dq_1au_rel": dq1_mat.tolist(),
            "dmu_030au_rel": dmu03_mat.tolist(),
            "dpaw_030au_deg": dpaw03_mat.tolist(),
            "d_alpha_q": da_mat.tolist(),
        }

    # Sensitivity sweeps: path-length models (data-derived + unconstrained constant), reviewer diagnostic,
    # ambipolar factor, sb_nu_mode, delta_B_dip, and 1x / 2x Coulomb slowing-down
    print("[fp] Running sensitivity sweeps...")
    sens = {}

    # 1. Data-derived path-length models (Li+2026 size x rate with kappa_fold=0,1,1.5,2,3.0,3.8, extrap, Badman+2021)
    path_models = {}
    i_28 = int(np.argmin(np.abs(bg["r_rs"] - 28.0)))
    i_55 = int(np.argmin(np.abs(bg["r_rs"] - 55.0)))
    path_specs = [
        ("no_path_len", dict(sb_path_mode="constant", lambda_const=1.0)),
        ("li2026_med_k1.0", dict(sb_path_mode="li2026_size_rate_plateau", kappa_fold=1.0)),
        ("li2026_med_k1.5", dict(sb_path_mode="li2026_size_rate_plateau", kappa_fold=1.5)),
        ("li2026_hairpin_k2.0_nom", dict(sb_path_mode="li2026_size_rate_plateau", kappa_fold=2.0)),
        ("li2026_k3.0", dict(sb_path_mode="li2026_size_rate_plateau", kappa_fold=3.0)),
        ("li2026_upper_k3.8", dict(sb_path_mode="li2026_size_rate_plateau", kappa_fold=3.8)),
        ("li2026_extrap_k1.0", dict(sb_path_mode="li2026_size_rate_extrap", kappa_fold=1.0)),
        ("badman2021_floor", dict(sb_path_mode="badman2021_floor")),
    ]
    for pname, pkw in path_specs:
        bg_p = solar_wind_background(r_grid, **pkw)
        rc_c = integrate_strahl_spectrum(bg_p, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal)
        rd_c = integrate_strahl_spectrum(
            bg_p, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=bi, dB_w_sb=0.03, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
        )
        rc_d = integrate_strahl_spectrum(
            bg_p, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            coulomb_loss_fac=1.0, T_loss_ev=95.0,
        )
        rd_d005 = integrate_strahl_spectrum(
            bg_p, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=bi, dB_w_sb=0.005, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
            coulomb_loss_fac=1.0, T_loss_ev=95.0,
        )
        rd_d01 = integrate_strahl_spectrum(
            bg_p, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=bi, dB_w_sb=0.01, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
            coulomb_loss_fac=1.0, T_loss_ev=95.0,
        )
        rd_d = integrate_strahl_spectrum(
            bg_p, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=bi, dB_w_sb=0.03, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
            coulomb_loss_fac=1.0, T_loss_ev=95.0,
        )
        rd_d10 = integrate_strahl_spectrum(
            bg_p, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=bi, dB_w_sb=0.10, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
            coulomb_loss_fac=1.0, T_loss_ev=95.0,
        )
        path_models[pname] = {
            "lambda_10Rs": float(bg_p["lambda_sb"][0]),
            "lambda_28Rs": float(bg_p["lambda_sb"][i_28]),
            "lambda_55Rs": float(bg_p["lambda_sb"][i_55]),
            "lambda_1au": float(bg_p["lambda_sb"][-1]),
            "dq_path_cons_1au_pct": (rc_c["q_1au_norm"] - q_ref_1au) / q_ref_1au * 100.0,
            "dq_full_cons_1au_pct": (rd_c["q_1au_norm"] - q_ref_1au) / q_ref_1au * 100.0,
            "dq_path_drag_1au_pct": (rc_d["q_1au_norm"] - q_drag_ref) / q_drag_ref * 100.0,
            "dq_full_drag_dBw0005_pct": (rd_d005["q_1au_norm"] - q_drag_ref) / q_drag_ref * 100.0,
            "dq_full_drag_dBw001_pct": (rd_d01["q_1au_norm"] - q_drag_ref) / q_drag_ref * 100.0,
            "dq_full_drag_1au_pct": (rd_d["q_1au_norm"] - q_drag_ref) / q_drag_ref * 100.0,
            "dq_full_drag_dBw010_pct": (rd_d10["q_1au_norm"] - q_drag_ref) / q_drag_ref * 100.0,
            "alpha_q_path_drag": rc_d["alpha_q_013_1au"],
            "alpha_q_full_drag": rd_d["alpha_q_013_1au"],
            "paw_300_03au_full": rd_c["paw_hwhm_300_03au"],
            "dmu_030au_full_pct": (rd_c["mu_mean_030au"] - mu_ref_030) / mu_ref_030 * 100.0,
        }
        print(f"  path[{pname:24s}]: lam(28/55/1au)={bg_p['lambda_sb'][i_28]:.3f}/{bg_p['lambda_sb'][i_55]:.3f}/{bg_p['lambda_sb'][-1]:.3f} | "
              f"C={path_models[pname]['dq_path_drag_1au_pct']:+6.2f}%, 0.005={path_models[pname]['dq_full_drag_dBw0005_pct']:+6.2f}%, "
              f"0.03={path_models[pname]['dq_full_drag_1au_pct']:+6.2f}%, 0.10={path_models[pname]['dq_full_drag_dBw010_pct']:+6.2f}%")
    sens["path_model_sweep"] = path_models

    # 1b. Amplitude dependence: fine dBw/B0 scan, energy-resolved PAW(0.3 au), and intermittent amplitude mixture
    amp_scan_rows = []
    for dbw in (0.002, 0.005, 0.01, 0.015, 0.02, 0.025, 0.03, 0.05, 0.10):
        re_c = integrate_strahl_spectrum(
            bg, n_mu=N_mu, n_W=N_W, use_path_lengthening=False, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=bi, dB_w_sb=dbw, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
        )
        re_d = integrate_strahl_spectrum(
            bg, n_mu=N_mu, n_W=N_W, use_path_lengthening=False, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=bi, dB_w_sb=dbw, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
            coulomb_loss_fac=1.0, T_loss_ev=95.0,
        )
        rd2_c = integrate_strahl_spectrum(
            bg, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=bi, dB_w_sb=dbw, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
        )
        rd2_d = integrate_strahl_spectrum(
            bg, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=bi, dB_w_sb=dbw, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
            coulomb_loss_fac=1.0, T_loss_ev=95.0,
        )
        rd38_d = integrate_strahl_spectrum(
            bg_k38, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=bi, dB_w_sb=dbw, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
            coulomb_loss_fac=1.0, T_loss_ev=95.0,
        )
        amp_scan_rows.append({
            "dB_w_over_B0": dbw,
            "dq_dips_only_drag_pct": (re_d["q_1au_norm"] - q_drag_ref) / q_drag_ref * 100.0,
            "dq_full_k2_drag_pct": (rd2_d["q_1au_norm"] - q_drag_ref) / q_drag_ref * 100.0,
            "dq_full_k38_drag_pct": (rd38_d["q_1au_norm"] - q_drag_ref) / q_drag_ref * 100.0,
            "paw_300_03au_dips_only": re_c["paw_hwhm_300_03au"],
            "paw_300_03au_full_k2": rd2_c["paw_hwhm_300_03au"],
            "dmu_030au_dips_only_pct": (re_c["mu_mean_030au"] - mu_ref_030) / mu_ref_030 * 100.0,
            "dmu_030au_full_k2_pct": (rd2_c["mu_mean_030au"] - mu_ref_030) / mu_ref_030 * 100.0,
        })

    # Energy-resolved PAW HWHM at 0.3 au for K(0.2 au) = 120, 150, 200, 300 eV
    i_02_e = int(np.argmin(np.abs(bg["r_au"] - 0.20)))
    i_03_e = int(np.argmin(np.abs(bg["r_au"] - 0.30)))
    psi_1au_e = float(bg["psi_ev"][-1])
    mu_e_tmp = np.linspace(-1.0, 1.0, N_mu + 1)
    mu_c_tmp = 0.5 * (mu_e_tmp[:-1] + mu_e_tmp[1:])
    ang_beam_tmp = np.exp(-np.maximum(0.0, 1.0 - mu_c_tmp * mu_c_tmp) / (math.radians(20.0) ** 2))
    energy_paw = {}
    for elbl, use_p, dbw in (
        ("B_ref", False, 0.0),
        ("C_path", True, 0.0),
        ("D4_0005", True, 0.005),
        ("D1_001", True, 0.01),
        ("D2_003", True, 0.03),
        ("D3_010", True, 0.10),
    ):
        row_e = {}
        for k02 in (120.0, 150.0, 200.0, 300.0):
            w_e = max(psi_1au_e + 40.0, k02 + float(bg["psi_ev"][i_02_e]))
            kw_e = dict(use_path_lengthening=use_p, use_coulomb=True, nu_bg_ref=nu_bg_cal)
            if dbw > 0.0:
                kw_e.update(boris_interp=bi, dB_w_sb=dbw, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0)
            res_e = solve_single_energy_fp(bg, w_e, N_mu, ang_beam_tmp, **kw_e)
            row_e[f"{int(k02)}eV"] = float(res_e["paw_hwhm_deg"][i_03_e])
        energy_paw[elbl] = row_e

    # Two-component intermittent amplitude mixture: (1 - p_int) at mean 0.005 + p_int at intense 0.03
    mix_rows = []
    for p_hi in (0.0, 0.05, 0.10, 0.20, 0.50, 1.0):
        mbi = MixedBorisVarInterpolator(bi, 0.005, 0.03, p_hi)
        re_m = integrate_strahl_spectrum(
            bg, n_mu=N_mu, n_W=N_W, use_path_lengthening=False, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=mbi, dB_w_sb=0.03, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
            coulomb_loss_fac=1.0, T_loss_ev=95.0,
        )
        rd2_mc = integrate_strahl_spectrum(
            bg, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=mbi, dB_w_sb=0.03, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
        )
        rd2_md = integrate_strahl_spectrum(
            bg, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=mbi, dB_w_sb=0.03, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
            coulomb_loss_fac=1.0, T_loss_ev=95.0,
        )
        rd38_md = integrate_strahl_spectrum(
            bg_k38, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=mbi, dB_w_sb=0.03, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
            coulomb_loss_fac=1.0, T_loss_ev=95.0,
        )
        mix_rows.append({
            "p_intense_003": p_hi,
            "dq_dips_only_drag_pct": (re_m["q_1au_norm"] - q_drag_ref) / q_drag_ref * 100.0,
            "dq_full_k2_drag_pct": (rd2_md["q_1au_norm"] - q_drag_ref) / q_drag_ref * 100.0,
            "dq_full_k38_drag_pct": (rd38_md["q_1au_norm"] - q_drag_ref) / q_drag_ref * 100.0,
            "paw_300_03au_full_k2": rd2_mc["paw_hwhm_300_03au"],
            "dmu_030au_full_k2_pct": (rd2_mc["mu_mean_030au"] - mu_ref_030) / mu_ref_030 * 100.0,
        })
    # Continuous log-normal whistler amplitude distribution anchored to Colomban+2024 mean <dB_w/B0> = 0.005
    lognorm_rows = []
    for sdex in (0.0, 0.2, 0.3, 0.4, 0.5, 0.6):
        lnbi = LogNormalBorisVarInterpolator(bi, 0.005, sdex, n_gh=21)
        re_ln = integrate_strahl_spectrum(
            bg, n_mu=N_mu, n_W=N_W, use_path_lengthening=False, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=lnbi, dB_w_sb=0.005, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
            coulomb_loss_fac=1.0, T_loss_ev=95.0,
        )
        rd2_lnc = integrate_strahl_spectrum(
            bg, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=lnbi, dB_w_sb=0.005, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
        )
        rd2_lnd = integrate_strahl_spectrum(
            bg, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=lnbi, dB_w_sb=0.005, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
            coulomb_loss_fac=1.0, T_loss_ev=95.0,
        )
        rd38_lnd = integrate_strahl_spectrum(
            bg_k38, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=lnbi, dB_w_sb=0.005, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
            coulomb_loss_fac=1.0, T_loss_ev=95.0,
        )
        lognorm_rows.append({
            "sigma_dex": sdex,
            "rms_dBw": lnbi.rms_dBw(),
            "tail_prob_ge_003_pct": lnbi.tail_prob(0.03) * 100.0,
            "dq_dips_only_drag_pct": (re_ln["q_1au_norm"] - q_drag_ref) / q_drag_ref * 100.0,
            "dq_full_k2_drag_pct": (rd2_lnd["q_1au_norm"] - q_drag_ref) / q_drag_ref * 100.0,
            "dq_full_k38_drag_pct": (rd38_lnd["q_1au_norm"] - q_drag_ref) / q_drag_ref * 100.0,
            "paw_300_03au_full_k2": rd2_lnc["paw_hwhm_300_03au"],
            "dmu_030au_full_k2_pct": (rd2_lnc["mu_mean_030au"] - mu_ref_030) / mu_ref_030 * 100.0,
        })

    # Direct Stage-1 Boris validation against log-interpolator at dB_w/B0 = 0.005 and 0.020
    direct_chk = {}
    boris_raw = json.loads(boris_path.read_text())
    if boris_raw.get("direct_amp_validation"):
        for dbw_chk in (0.005, 0.020):
            di_chk = DirectSingleAmpBorisInterpolator(boris_path, dbw_chk)
            re_dir = integrate_strahl_spectrum(
                bg, n_mu=N_mu, n_W=N_W, use_path_lengthening=False, use_coulomb=True, nu_bg_ref=nu_bg_cal,
                boris_interp=di_chk, dB_w_sb=dbw_chk, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
                coulomb_loss_fac=1.0, T_loss_ev=95.0,
            )
            rc_dir = integrate_strahl_spectrum(
                bg, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
                boris_interp=di_chk, dB_w_sb=dbw_chk, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
            )
            rd_dir = integrate_strahl_spectrum(
                bg, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
                boris_interp=di_chk, dB_w_sb=dbw_chk, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
                coulomb_loss_fac=1.0, T_loss_ev=95.0,
            )
            direct_chk[f"dBw_{dbw_chk:.3f}"] = {
                "dq_dips_only_drag_direct_pct": (re_dir["q_1au_norm"] - q_drag_ref) / q_drag_ref * 100.0,
                "dq_full_k2_drag_direct_pct": (rd_dir["q_1au_norm"] - q_drag_ref) / q_drag_ref * 100.0,
                "paw_300_03au_direct": rc_dir["paw_hwhm_300_03au"],
                "dmu_030au_direct_pct": (rc_dir["mu_mean_030au"] - mu_ref_030) / mu_ref_030 * 100.0,
            }

    sens["amplitude_dependence"] = {
        "amplitude_scan": amp_scan_rows,
        "energy_resolved_paw_03au": energy_paw,
        "intermittent_mixture_0005_003": mix_rows,
        "lognormal_mean_0005": lognorm_rows,
        "direct_boris_interpolator_check": direct_chk,
    }

    # 2. Unconstrained constant path-length sensitivity sweep: lambda_SB in [1.00, 1.50]
    lam_grid = [1.00, 1.05, 1.10, 1.15, 1.20, 1.25, 1.30, 1.35, 1.40, 1.50]
    unconstrained_rows = []
    for lc in lam_grid:
        bg_l = solar_wind_background(r_grid, sb_path_mode="constant", lambda_const=lc)
        rc_d = integrate_strahl_spectrum(
            bg_l, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            coulomb_loss_fac=1.0, T_loss_ev=95.0,
        )
        rd_d = integrate_strahl_spectrum(
            bg_l, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=bi, dB_w_sb=0.03, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
            coulomb_loss_fac=1.0, T_loss_ev=95.0,
        )
        rd_c = integrate_strahl_spectrum(
            bg_l, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=bi, dB_w_sb=0.03, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
        )
        unconstrained_rows.append({
            "lambda_const": lc,
            "dq_path_drag_1au_pct": (rc_d["q_1au_norm"] - q_drag_ref) / q_drag_ref * 100.0,
            "dq_full_drag_1au_pct": (rd_d["q_1au_norm"] - q_drag_ref) / q_drag_ref * 100.0,
            "dq_full_cons_1au_pct": (rd_c["q_1au_norm"] - q_ref_1au) / q_ref_1au * 100.0,
            "alpha_q_path_drag": rc_d["alpha_q_013_1au"],
            "alpha_q_full_drag": rd_d["alpha_q_013_1au"],
            "paw_300_03au_full": rd_c["paw_hwhm_300_03au"],
            "dmu_030au_full_pct": (rd_c["mu_mean_030au"] - mu_ref_030) / mu_ref_030 * 100.0,
        })
    lams_arr = np.array([x["lambda_const"] for x in unconstrained_rows])
    dqp_arr = np.array([-x["dq_path_drag_1au_pct"] for x in unconstrained_rows])
    dqf_arr = np.array([-x["dq_full_drag_1au_pct"] for x in unconstrained_rows])
    sens["unconstrained_lambda_sweep"] = {
        "rows": unconstrained_rows,
        "lambda_crit_10pct_path_only": float(np.interp(10.0, dqp_arr, lams_arr)),
        "lambda_crit_10pct_with_dips": float(np.interp(10.0, dqf_arr, lams_arr)),
    }
    print(f"  Unconstrained lambda_crit for 10% drag drop: path_only={sens['unconstrained_lambda_sweep']['lambda_crit_10pct_path_only']:.3f}, "
          f"with_dips={sens['unconstrained_lambda_sweep']['lambda_crit_10pct_with_dips']:.3f}")

    # 2b. Unconstrained constant lambda_SB threshold in 2x dense slow wind (coulomb_loss_fac=2.0)
    b_d2x = integrate_strahl_spectrum(bg, n_mu=N_mu, n_W=N_W, use_path_lengthening=False, use_coulomb=True, nu_bg_ref=nu_bg_cal, coulomb_loss_fac=2.0, T_loss_ev=95.0)
    lam_grid_2x = [1.00, 1.05, 1.10, 1.15, 1.20, 1.25]
    dqp2, dqf2 = [], []
    for lc in lam_grid_2x:
        bg_l = solar_wind_background(r_grid, sb_path_mode="constant", lambda_const=lc)
        rc2 = integrate_strahl_spectrum(bg_l, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal, coulomb_loss_fac=2.0, T_loss_ev=95.0)
        rd2 = integrate_strahl_spectrum(
            bg_l, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=bi, dB_w_sb=0.03, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
            coulomb_loss_fac=2.0, T_loss_ev=95.0,
        )
        dqp2.append(-(rc2["q_1au_norm"] - b_d2x["q_1au_norm"]) / b_d2x["q_1au_norm"] * 100.0)
        dqf2.append(-(rd2["q_1au_norm"] - b_d2x["q_1au_norm"]) / b_d2x["q_1au_norm"] * 100.0)
    sens["unconstrained_lambda_2x_dense_wind"] = {
        "lambda_grid": lam_grid_2x,
        "dq_path_drop_pct": dqp2,
        "dq_full_drop_pct": dqf2,
        "lambda_crit_10pct_path_only": float(np.interp(10.0, dqp2, lam_grid_2x)),
        "lambda_crit_10pct_with_dips": float(np.interp(10.0, dqf2, lam_grid_2x)),
    }

    # 3. Diagnostic bridge reproducing Reviewer Point 2's isolated check (60.1 -> 51.1 deg) and full revision
    bg_leg = solar_wind_background(r_grid, sb_path_mode="legacy_1_plus_Psb", kappa_fold=1.0)
    bg_leg_unscaled = dict(bg_leg)
    bg_leg_unscaled["nu_sb_avg"] = bg_leg["nu_sb_cond"]
    r_leg_orig = integrate_strahl_spectrum(
        bg_leg_unscaled, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
        boris_interp=bi, dB_w_sb=0.03, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
        divide_nu_by_lambda=False,
    )
    r_leg_p2 = integrate_strahl_spectrum(
        bg_leg, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
        boris_interp=bi, dB_w_sb=0.03, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
        divide_nu_by_lambda=False,
    )
    r_leg_p2_div = integrate_strahl_spectrum(
        bg_leg, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
        boris_interp=bi, dB_w_sb=0.03, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
        divide_nu_by_lambda=True,
    )
    r_rev_nodiv = integrate_strahl_spectrum(
        bg, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
        boris_interp=bi, dB_w_sb=0.03, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
        divide_nu_by_lambda=False,
    )
    r_rev_nodiv_d = integrate_strahl_spectrum(
        bg, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
        boris_interp=bi, dB_w_sb=0.03, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
        coulomb_loss_fac=1.0, T_loss_ev=95.0, divide_nu_by_lambda=False,
    )
    sens["reviewer_point2_diagnostic"] = {
        "orig_legacy_nu_cond_paw300_03au": r_leg_orig["paw_hwhm_300_03au"],
        "p2_only_Psb_nu_legacy_path_paw300_03au": r_leg_p2["paw_hwhm_300_03au"],
        "p2_plus_arc_norm_legacy_path_paw300_03au": r_leg_p2_div["paw_hwhm_300_03au"],
        "revised_baseline_no_arc_norm_paw300_03au": r_rev_nodiv["paw_hwhm_300_03au"],
        "revised_baseline_no_arc_norm_D2_drag_pct": (r_rev_nodiv_d["q_1au_norm"] - q_drag_ref) / q_drag_ref * 100.0,
        "revised_baseline_D2_paw300_03au": ablations["D2_full_psp_dBw003"]["paw_hwhm_300_03au"],
        "revised_dips_only_E1_paw300_03au": ablations["E1_no_path_only_dips_dBw003"]["paw_hwhm_300_03au"],
    }

    # 3b. Verify threshold-map (48x8) vs headline (64x12) accuracy at key points
    map_res_chk = []
    for lbl, fe, dbw, g_out, cl in (
        ("psp_drag_nom_0.075_0.03", 0.075, 0.03, 0.0, 1.0),
        ("psp_drag_max_5.0_0.10", 5.0, 0.10, 0.0, 1.0),
        ("ext_drag_10pct_1.8_0.10", 1.8, 0.10, 1.0, 1.0),
        ("psp_cons_nom_0.075_0.03", 0.075, 0.03, 0.0, 0.0),
    ):
        r48 = integrate_strahl_spectrum(
            bg, n_mu=48, n_W=8, use_path_lengthening=False, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=bi, dB_w_sb=dbw, delta_B_dip=0.30, f_wh_dip=fe, g_cs_inner=1.0, g_cs_outer=g_out,
            coulomb_loss_fac=cl, T_loss_ev=95.0,
        )
        r64 = integrate_strahl_spectrum(
            bg, n_mu=N_mu, n_W=N_W, use_path_lengthening=False, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=bi, dB_w_sb=dbw, delta_B_dip=0.30, f_wh_dip=fe, g_cs_inner=1.0, g_cs_outer=g_out,
            coulomb_loss_fac=cl, T_loss_ev=95.0,
        )
        ref48 = b_map_drag if cl > 0.0 else b_map_cons
        ref64 = ablations["B_drag_ref"] if cl > 0.0 else ablations["B_coulomb_plus_bg_whistler"]
        map_res_chk.append({
            "case": lbl,
            "dq_48x8_pct": (r48["q_1au_norm"] - ref48["q_1au_norm"]) / ref48["q_1au_norm"] * 100.0,
            "dq_64x12_pct": (r64["q_1au_norm"] - ref64["q_1au_norm"]) / ref64["q_1au_norm"] * 100.0,
            "dmu_48x8_pct": (r48["mu_mean_030au"] - ref48["mu_mean_030au"]) / ref48["mu_mean_030au"] * 100.0,
            "dmu_64x12_pct": (r64["mu_mean_030au"] - ref64["mu_mean_030au"]) / ref64["mu_mean_030au"] * 100.0,
        })
    sens["map_resolution_check_48x8_vs_64x12"] = map_res_chk

    for af in (0.0, 0.5, 0.8, 1.0):
        bg_s = solar_wind_background(r_grid, ambipolar_factor=af)
        rb = integrate_strahl_spectrum(bg_s, n_mu=N_mu, n_W=N_W, use_path_lengthening=False, use_coulomb=True, nu_bg_ref=nu_bg_cal)
        rd = integrate_strahl_spectrum(
            bg_s, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=bi, dB_w_sb=0.03, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
        )
        rb_d = integrate_strahl_spectrum(
            bg_s, n_mu=N_mu, n_W=N_W, use_path_lengthening=False, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            coulomb_loss_fac=1.0, T_loss_ev=95.0,
        )
        rd_d = integrate_strahl_spectrum(
            bg_s, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=bi, dB_w_sb=0.03, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
            coulomb_loss_fac=1.0, T_loss_ev=95.0,
        )
        sens[f"ambipolar_{af}"] = {
            "psi_1au_ev": float(bg_s["psi_ev"][-1]),
            "q_ref_1au": rb["q_1au_norm"],
            "q_sb_1au": rd["q_1au_norm"],
            "dq_1au_pct": (rd["q_1au_norm"] - rb["q_1au_norm"]) / rb["q_1au_norm"] * 100.0,
            "dq_drag_1au_pct": (rd_d["q_1au_norm"] - rb_d["q_1au_norm"]) / rb_d["q_1au_norm"] * 100.0,
            "alpha_q_ref": rb["alpha_q_013_1au"],
            "alpha_q_sb": rd["alpha_q_013_1au"],
        }
    for nu_mode in ("li2026_plateau", "li2026_extrap", "pecora_ramp"):
        bg_s = solar_wind_background(r_grid, sb_nu_mode=nu_mode)
        rd = integrate_strahl_spectrum(
            bg_s, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=bi, dB_w_sb=0.03, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
        )
        rd_d = integrate_strahl_spectrum(
            bg_s, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=bi, dB_w_sb=0.03, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
            coulomb_loss_fac=1.0, T_loss_ev=95.0,
        )
        sens[f"nu_mode_{nu_mode}"] = {
            "dq_1au_pct": (rd["q_1au_norm"] - q_ref_1au) / q_ref_1au * 100.0,
            "dq_drag_1au_pct": (rd_d["q_1au_norm"] - q_drag_ref) / q_drag_ref * 100.0,
            "paw_300_03au": rd["paw_hwhm_300_03au"],
        }
    # Isolate pure dip-enhancement factor eta_dip vs uniform whistlers (delta_B = 0) at dB_w=0.03
    for dB_d in (0.0, 0.15, 0.30, 0.50):
        rd = integrate_strahl_spectrum(
            bg, n_mu=N_mu, n_W=N_W, use_path_lengthening=False, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=bi, dB_w_sb=0.03, delta_B_dip=dB_d, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
        )
        rd_d = integrate_strahl_spectrum(
            bg, n_mu=N_mu, n_W=N_W, use_path_lengthening=False, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=bi, dB_w_sb=0.03, delta_B_dip=dB_d, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
            coulomb_loss_fac=1.0, T_loss_ev=95.0,
        )
        sens[f"dip_depth_{dB_d:.2f}_dBw003_nopath"] = {
            "dq_1au_pct": (rd["q_1au_norm"] - q_ref_1au) / q_ref_1au * 100.0,
            "dq_drag_1au_pct": (rd_d["q_1au_norm"] - q_drag_ref) / q_drag_ref * 100.0,
            "paw_300_03au": rd["paw_hwhm_300_03au"],
        }
    # Full dip-depth x amplitude matrix (Delta_B in {0.05, 0.15, 0.30, 0.50} x dB_w/B0 in {0.005, 0.01, 0.03, 0.10})
    depth_amp_rows = []
    for dbw_da in (0.005, 0.01, 0.03, 0.10):
        for dbd_da in (0.05, 0.15, 0.30, 0.50):
            re_da = integrate_strahl_spectrum(
                bg, n_mu=N_mu, n_W=N_W, use_path_lengthening=False, use_coulomb=True, nu_bg_ref=nu_bg_cal,
                boris_interp=bi, dB_w_sb=dbw_da, delta_B_dip=dbd_da, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
                coulomb_loss_fac=1.0, T_loss_ev=95.0,
            )
            rc_da = integrate_strahl_spectrum(
                bg, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
                boris_interp=bi, dB_w_sb=dbw_da, delta_B_dip=dbd_da, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
            )
            depth_amp_rows.append({
                "dB_w_over_B0": dbw_da,
                "delta_B_dip": dbd_da,
                "dq_dips_only_drag_pct": (re_da["q_1au_norm"] - q_drag_ref) / q_drag_ref * 100.0,
                "paw_300_03au_full_k2": rc_da["paw_hwhm_300_03au"],
                "dmu_030au_full_k2_pct": (rc_da["mu_mean_030au"] - mu_ref_030) / mu_ref_030 * 100.0,
            })
    sens["dip_depth_x_amplitude"] = depth_amp_rows

    # Solar-wind speed / Parker-spiral curvature sweep (V_sw = 300, 400, 600 km/s) at kappa_fold = 2.0 and 3.8
    vsw_rows = []
    for vsw_kms in (300.0, 400.0, 600.0):
        bg_v2 = solar_wind_background(r_grid, V_sw_kms=vsw_kms, sb_path_mode="li2026_size_rate_plateau", kappa_fold=2.0)
        bg_v38 = solar_wind_background(r_grid, V_sw_kms=vsw_kms, sb_path_mode="li2026_size_rate_plateau", kappa_fold=3.8)
        bv = integrate_strahl_spectrum(
            bg_v2, n_mu=N_mu, n_W=N_W, use_path_lengthening=False, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            coulomb_loss_fac=1.0, T_loss_ev=95.0,
        )
        c2v = integrate_strahl_spectrum(
            bg_v2, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            coulomb_loss_fac=1.0, T_loss_ev=95.0,
        )
        d2v = integrate_strahl_spectrum(
            bg_v2, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=bi, dB_w_sb=0.03, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
            coulomb_loss_fac=1.0, T_loss_ev=95.0,
        )
        c38v = integrate_strahl_spectrum(
            bg_v38, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            coulomb_loss_fac=1.0, T_loss_ev=95.0,
        )
        d38v = integrate_strahl_spectrum(
            bg_v38, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=bi, dB_w_sb=0.03, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
            coulomb_loss_fac=1.0, T_loss_ev=95.0,
        )
        qref_v = bv["q_1au_norm"]
        vsw_rows.append({
            "V_sw_kms": vsw_kms,
            "ds_dr_parker_1au": float(bg_v2["ds_dr_parker"][-1]),
            "dq_k2_path_pct": (c2v["q_1au_norm"] - qref_v) / qref_v * 100.0,
            "dq_k2_D2_pct": (d2v["q_1au_norm"] - qref_v) / qref_v * 100.0,
            "dq_k38_path_pct": (c38v["q_1au_norm"] - qref_v) / qref_v * 100.0,
            "dq_k38_D2_pct": (d38v["q_1au_norm"] - qref_v) / qref_v * 100.0,
        })
    sens["solar_wind_speed_sweep"] = vsw_rows
    # Coulomb slowing-down (core thermalization) ablation: exact T_loss = T_s0 = 95 eV, plus 2x dense slow-wind check!
    for cl_f, lbl in ((1.0, "coulomb_slowdown_ablation"), (2.0, "coulomb_slowdown_2x_dense_wind")):
        rb_cl = integrate_strahl_spectrum(
            bg, n_mu=N_mu, n_W=N_W, use_path_lengthening=False, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            coulomb_loss_fac=cl_f, T_loss_ev=95.0,
        )
        rc_cl = integrate_strahl_spectrum(
            bg, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            coulomb_loss_fac=cl_f, T_loss_ev=95.0,
        )
        rd_cl = integrate_strahl_spectrum(
            bg, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=bi, dB_w_sb=0.03, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
            coulomb_loss_fac=cl_f, T_loss_ev=95.0,
        )
        sens[lbl] = {
            "q_ref_1au": rb_cl["q_1au_norm"],
            "q_path_1au": rc_cl["q_1au_norm"],
            "q_full_1au": rd_cl["q_1au_norm"],
            "dq_path_1au_pct": (rc_cl["q_1au_norm"] - rb_cl["q_1au_norm"]) / rb_cl["q_1au_norm"] * 100.0,
            "dq_full_1au_pct": (rd_cl["q_1au_norm"] - rb_cl["q_1au_norm"]) / rb_cl["q_1au_norm"] * 100.0,
            "alpha_q_ref": rb_cl["alpha_q_013_1au"],
            "alpha_q_path": rc_cl["alpha_q_013_1au"],
            "alpha_q_full": rd_cl["alpha_q_013_1au"],
            "alpha_qpos_ref": rb_cl["alpha_qpos_013_1au"],
            "alpha_qpos_full": rd_cl["alpha_qpos_013_1au"],
        }
    # Also run convergence on drag model so +1 refinement covers BOTH conservative and drag headlines!
    print("[fp] Running convergence tests (+1 refinement beyond headline)...")
    conv = []
    for nr, nm, nw in ((80, 32, 8), (120, 48, 10), (160, 64, 12), (240, 96, 16), (320, 128, 16)):
        bg_c = solar_wind_background(np.geomspace(10.0 * R_SUN, AU, nr))
        rb_c = integrate_strahl_spectrum(bg_c, n_mu=nm, n_W=nw, use_path_lengthening=False, use_coulomb=True, nu_bg_ref=nu_bg_cal)
        rd_c = integrate_strahl_spectrum(
            bg_c, n_mu=nm, n_W=nw, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=bi, dB_w_sb=0.03, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
        )
        rb_dc = integrate_strahl_spectrum(
            bg_c, n_mu=nm, n_W=nw, use_path_lengthening=False, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            coulomb_loss_fac=1.0, T_loss_ev=95.0,
        )
        rc_dc = integrate_strahl_spectrum(
            bg_c, n_mu=nm, n_W=nw, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            coulomb_loss_fac=1.0, T_loss_ev=95.0,
        )
        rd_dc = integrate_strahl_spectrum(
            bg_c, n_mu=nm, n_W=nw, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=bi, dB_w_sb=0.03, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
            coulomb_loss_fac=1.0, T_loss_ev=95.0,
        )
        row = {
            "n_r": nr, "n_mu": nm, "n_W": nw,
            "q_ref_1au": rb_c["q_1au_norm"],
            "q_sb_1au": rd_c["q_1au_norm"],
            "dq_1au_pct": (rd_c["q_1au_norm"] - rb_c["q_1au_norm"]) / rb_c["q_1au_norm"] * 100.0,
            "dq_path_drag_1au_pct": (rc_dc["q_1au_norm"] - rb_dc["q_1au_norm"]) / rb_dc["q_1au_norm"] * 100.0,
            "dq_drag_1au_pct": (rd_dc["q_1au_norm"] - rb_dc["q_1au_norm"]) / rb_dc["q_1au_norm"] * 100.0,
            "dmu_030au_pct": (rd_c["mu_mean_030au"] - rb_c["mu_mean_030au"]) / rb_c["mu_mean_030au"] * 100.0,
            "paw_300_03au_sb": rd_c["paw_hwhm_300_03au"],
            "paw_300_1au_sb": rd_c["paw_hwhm_300_1au"],
            "alpha_q_ref": rb_c["alpha_q_013_1au"],
            "alpha_q_sb": rd_c["alpha_q_013_1au"],
            "alpha_q_drag_sb": rd_dc["alpha_q_013_1au"],
            "max_flux_rel_err": max(rb_c["max_flux_rel_err"], rd_c["max_flux_rel_err"]),
            "max_node_err": max(rb_c["max_node_err"], rd_c["max_node_err"]),
            "min_f": min(rb_c["min_f_all"], rd_c["min_f_all"]),
        }
        conv.append(row)
        print(f"  ({nr:3d},{nm:3d},{nw:2d}): dQ={row['dq_1au_pct']:+6.2f}%, dQ_path_drag={row['dq_path_drag_1au_pct']:+6.2f}%, "
              f"dQ_drag={row['dq_drag_1au_pct']:+6.2f}%, d<mu>03={row['dmu_030au_pct']:+6.2f}%, "
              f"PAW03={row['paw_300_03au_sb']:4.1f}, face_err={row['max_flux_rel_err']:.2e}")

    # Richardson O(1/N_r) continuum extrapolation across the 5-grid convergence sequence
    inv_nr = np.array([1.0 / r["n_r"] for r in conv], dtype=np.float64)
    richardson = {}
    for field in ("dq_1au_pct", "dq_path_drag_1au_pct", "dq_drag_1au_pct", "dmu_030au_pct", "paw_300_03au_sb", "paw_300_1au_sb"):
        vals = np.array([r[field] for r in conv], dtype=np.float64)
        _, y_inf3 = np.polyfit(inv_nr[-3:], vals[-3:], 1)
        _, y_inf5 = np.polyfit(inv_nr, vals, 1)
        y_pair = (320.0 * vals[-1] - 240.0 * vals[-2]) / 80.0
        richardson[field] = {
            "headline_160": float(vals[2]),
            "finest_320": float(vals[-1]),
            "richardson_240_320": float(y_pair),
            "linear_fit_finest3": float(y_inf3),
            "linear_fit_all5": float(y_inf5),
        }

    # Extra checks at formal upper folding bound kappa_fold = 3.8 (extended 1 au, 2x dense wind, 320x128x16 refinement)
    e3_38_d = integrate_strahl_spectrum(
        bg_k38, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
        boris_interp=bi, dB_w_sb=0.03, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.50,
        coulomb_loss_fac=1.0, T_loss_ev=95.0,
    )
    c38_2x = integrate_strahl_spectrum(
        bg_k38, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
        coulomb_loss_fac=2.0, T_loss_ev=95.0,
    )
    d4_38_2x = integrate_strahl_spectrum(
        bg_k38, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
        boris_interp=bi, dB_w_sb=0.005, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
        coulomb_loss_fac=2.0, T_loss_ev=95.0,
    )
    d2_38_2x = integrate_strahl_spectrum(
        bg_k38, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
        boris_interp=bi, dB_w_sb=0.03, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
        coulomb_loss_fac=2.0, T_loss_ev=95.0,
    )
    bg_k38_320 = solar_wind_background(np.geomspace(10.0 * R_SUN, AU, 320), sb_path_mode="li2026_size_rate_plateau", kappa_fold=3.8)
    b_320_c = integrate_strahl_spectrum(bg_k38_320, n_mu=128, n_W=16, use_path_lengthening=False, use_coulomb=True, nu_bg_ref=nu_bg_cal)
    d_320_c = integrate_strahl_spectrum(
        bg_k38_320, n_mu=128, n_W=16, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
        boris_interp=bi, dB_w_sb=0.03, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
    )
    b_320_d = integrate_strahl_spectrum(
        bg_k38_320, n_mu=128, n_W=16, use_path_lengthening=False, use_coulomb=True, nu_bg_ref=nu_bg_cal,
        coulomb_loss_fac=1.0, T_loss_ev=95.0,
    )
    c_320_d = integrate_strahl_spectrum(
        bg_k38_320, n_mu=128, n_W=16, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
        coulomb_loss_fac=1.0, T_loss_ev=95.0,
    )
    d_320_d = integrate_strahl_spectrum(
        bg_k38_320, n_mu=128, n_W=16, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
        boris_interp=bi, dB_w_sb=0.03, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
        coulomb_loss_fac=1.0, T_loss_ev=95.0,
    )
    bi_all = BorisVarInterpolator(boris_path, delta_B_dip=0.30, use_all_dmu_rms=True)
    r_rad_k38 = integrate_strahl_spectrum(
        bg_k38, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
        boris_interp=bi, dB_w_sb=0.03, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
        coulomb_loss_fac=1.0, T_loss_ev=95.0, use_radial_wpe_wce=True,
    )
    r_trap_k38_03 = integrate_strahl_spectrum(
        bg_k38, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
        boris_interp=bi_all, dB_w_sb=0.03, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
        coulomb_loss_fac=1.0, T_loss_ev=95.0,
    )
    r_trap_k38_10 = integrate_strahl_spectrum(
        bg_k38, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
        boris_interp=bi_all, dB_w_sb=0.10, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
        coulomb_loss_fac=1.0, T_loss_ev=95.0,
    )
    r_both_k38_03 = integrate_strahl_spectrum(
        bg_k38, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
        boris_interp=bi_all, dB_w_sb=0.03, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
        coulomb_loss_fac=1.0, T_loss_ev=95.0, use_radial_wpe_wce=True,
    )
    bg_ext_k2 = solar_wind_background(r_grid, sb_path_mode="li2026_size_rate_extrap", kappa_fold=2.0)
    r_ext2_c = integrate_strahl_spectrum(
        bg_ext_k2, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
        coulomb_loss_fac=1.0, T_loss_ev=95.0,
    )
    r_ext2_d = integrate_strahl_spectrum(
        bg_ext_k2, n_mu=N_mu, n_W=N_W, use_path_lengthening=True, use_coulomb=True, nu_bg_ref=nu_bg_cal,
        boris_interp=bi, dB_w_sb=0.03, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
        coulomb_loss_fac=1.0, T_loss_ev=95.0,
    )
    sens["kappa38_extra_checks"] = {
        "E3_drag_ext_1au_dBw003_pct": (e3_38_d["q_1au_norm"] - q_drag_ref) / q_drag_ref * 100.0,
        "dense_wind_2x_path_pct": (c38_2x["q_1au_norm"] - b_d2x["q_1au_norm"]) / b_d2x["q_1au_norm"] * 100.0,
        "dense_wind_2x_D4_0005_pct": (d4_38_2x["q_1au_norm"] - b_d2x["q_1au_norm"]) / b_d2x["q_1au_norm"] * 100.0,
        "dense_wind_2x_D2_003_pct": (d2_38_2x["q_1au_norm"] - b_d2x["q_1au_norm"]) / b_d2x["q_1au_norm"] * 100.0,
        "grid_320x128x16_dq_cons_pct": (d_320_c["q_1au_norm"] - b_320_c["q_1au_norm"]) / b_320_c["q_1au_norm"] * 100.0,
        "grid_320x128x16_dq_path_drag_pct": (c_320_d["q_1au_norm"] - b_320_d["q_1au_norm"]) / b_320_d["q_1au_norm"] * 100.0,
        "grid_320x128x16_dq_full_drag_pct": (d_320_d["q_1au_norm"] - b_320_d["q_1au_norm"]) / b_320_d["q_1au_norm"] * 100.0,
        "radial_wpe_wce_D2_pct": (r_rad_k38["q_1au_norm"] - q_drag_ref) / q_drag_ref * 100.0,
        "trapped_inclusive_D2_pct": (r_trap_k38_03["q_1au_norm"] - q_drag_ref) / q_drag_ref * 100.0,
        "trapped_inclusive_D3_pct": (r_trap_k38_10["q_1au_norm"] - q_drag_ref) / q_drag_ref * 100.0,
        "radial_plus_trapped_D2_pct": (r_both_k38_03["q_1au_norm"] - q_drag_ref) / q_drag_ref * 100.0,
        "extrap_k2_lambda_1au": float(bg_ext_k2["lambda_sb"][-1]),
        "extrap_k2_path_pct": (r_ext2_c["q_1au_norm"] - q_drag_ref) / q_drag_ref * 100.0,
        "extrap_k2_D2_pct": (r_ext2_d["q_1au_norm"] - q_drag_ref) / q_drag_ref * 100.0,
    }

    # Benchmark linear Chandrasekhar sink against exact particle-conserving 3D (s,W,mu) continuous slowing-down PDE
    print("[fp] Running particle-conserving 3D (s,W,mu) continuous slowing-down benchmark (n_W=96 + n_W sweep)...")
    nw_cs = 96
    cs_B = solve_continuous_slowdown_fp(bg, n_mu=N_mu, n_W=nw_cs, use_path_lengthening=False, nu_bg_ref=nu_bg_cal)
    cs_C = solve_continuous_slowdown_fp(bg, n_mu=N_mu, n_W=nw_cs, use_path_lengthening=True, nu_bg_ref=nu_bg_cal)
    cs_E1 = solve_continuous_slowdown_fp(bg, n_mu=N_mu, n_W=nw_cs, use_path_lengthening=False, nu_bg_ref=nu_bg_cal, boris_interp=bi, dB_w_sb=0.03)
    cs_D4 = solve_continuous_slowdown_fp(bg, n_mu=N_mu, n_W=nw_cs, use_path_lengthening=True, nu_bg_ref=nu_bg_cal, boris_interp=bi, dB_w_sb=0.005)
    cs_D1 = solve_continuous_slowdown_fp(bg, n_mu=N_mu, n_W=nw_cs, use_path_lengthening=True, nu_bg_ref=nu_bg_cal, boris_interp=bi, dB_w_sb=0.01)
    cs_D2 = solve_continuous_slowdown_fp(bg, n_mu=N_mu, n_W=nw_cs, use_path_lengthening=True, nu_bg_ref=nu_bg_cal, boris_interp=bi, dB_w_sb=0.03)
    cs_D3 = solve_continuous_slowdown_fp(bg, n_mu=N_mu, n_W=nw_cs, use_path_lengthening=True, nu_bg_ref=nu_bg_cal, boris_interp=bi, dB_w_sb=0.10)
    # Also verify O(1/n_W) energy-grid convergence across n_W = 24, 48, 96
    cs_nw_conv = []
    for nwc in (24, 48):
        b_t = solve_continuous_slowdown_fp(bg, n_mu=N_mu, n_W=nwc, use_path_lengthening=False, nu_bg_ref=nu_bg_cal)
        c_t = solve_continuous_slowdown_fp(bg, n_mu=N_mu, n_W=nwc, use_path_lengthening=True, nu_bg_ref=nu_bg_cal)
        e_t = solve_continuous_slowdown_fp(bg, n_mu=N_mu, n_W=nwc, use_path_lengthening=False, nu_bg_ref=nu_bg_cal, boris_interp=bi, dB_w_sb=0.03)
        d_t = solve_continuous_slowdown_fp(bg, n_mu=N_mu, n_W=nwc, use_path_lengthening=True, nu_bg_ref=nu_bg_cal, boris_interp=bi, dB_w_sb=0.03)
        qbt = b_t["q_1au_norm"]
        cs_nw_conv.append({
            "n_W": nwc,
            "C_path_dq_pct": (c_t["q_1au_norm"] - qbt) / qbt * 100.0,
            "E1_dips_dq_pct": (e_t["q_1au_norm"] - qbt) / qbt * 100.0,
            "D2_full_dq_pct": (d_t["q_1au_norm"] - qbt) / qbt * 100.0,
            "part_err": d_t["global_particle_balance_rel_err"],
        })
    qb_cs = cs_B["q_1au_norm"]
    cs_nw_conv.append({
        "n_W": nw_cs,
        "C_path_dq_pct": (cs_C["q_1au_norm"] - qb_cs) / qb_cs * 100.0,
        "E1_dips_dq_pct": (cs_E1["q_1au_norm"] - qb_cs) / qb_cs * 100.0,
        "D2_full_dq_pct": (cs_D2["q_1au_norm"] - qb_cs) / qb_cs * 100.0,
        "part_err": cs_D2["global_particle_balance_rel_err"],
    })
    # Pairwise Richardson (48, 96) continuum limit in 1/n_W
    cs_rich = {
        "C_path_dq_pct": 2.0 * cs_nw_conv[2]["C_path_dq_pct"] - cs_nw_conv[1]["C_path_dq_pct"],
        "E1_dips_dq_pct": 2.0 * cs_nw_conv[2]["E1_dips_dq_pct"] - cs_nw_conv[1]["E1_dips_dq_pct"],
        "D2_full_dq_pct": 2.0 * cs_nw_conv[2]["D2_full_dq_pct"] - cs_nw_conv[1]["D2_full_dq_pct"],
    }
    bg_k1 = solar_wind_background(r_grid, sb_path_mode="li2026_size_rate_plateau", kappa_fold=1.0)
    cs_k1C = solve_continuous_slowdown_fp(bg_k1, n_mu=N_mu, n_W=nw_cs, use_path_lengthening=True, nu_bg_ref=nu_bg_cal)
    cs_k1D = solve_continuous_slowdown_fp(bg_k1, n_mu=N_mu, n_W=nw_cs, use_path_lengthening=True, nu_bg_ref=nu_bg_cal, boris_interp=bi, dB_w_sb=0.03)
    cs_k38C = solve_continuous_slowdown_fp(bg_k38, n_mu=N_mu, n_W=nw_cs, use_path_lengthening=True, nu_bg_ref=nu_bg_cal)
    cs_k38D4 = solve_continuous_slowdown_fp(bg_k38, n_mu=N_mu, n_W=nw_cs, use_path_lengthening=True, nu_bg_ref=nu_bg_cal, boris_interp=bi, dB_w_sb=0.005)
    cs_k38D1 = solve_continuous_slowdown_fp(bg_k38, n_mu=N_mu, n_W=nw_cs, use_path_lengthening=True, nu_bg_ref=nu_bg_cal, boris_interp=bi, dB_w_sb=0.01)
    cs_k38D2 = solve_continuous_slowdown_fp(bg_k38, n_mu=N_mu, n_W=nw_cs, use_path_lengthening=True, nu_bg_ref=nu_bg_cal, boris_interp=bi, dB_w_sb=0.03)
    cs_k38D3 = solve_continuous_slowdown_fp(bg_k38, n_mu=N_mu, n_W=nw_cs, use_path_lengthening=True, nu_bg_ref=nu_bg_cal, boris_interp=bi, dB_w_sb=0.10)
    # Pairwise Richardson (48, 96) continuum limit in 1/n_W at kappa_fold = 3.8
    cs_b48_k38 = solve_continuous_slowdown_fp(bg, n_mu=N_mu, n_W=48, use_path_lengthening=False, nu_bg_ref=nu_bg_cal)
    qb48_k38 = cs_b48_k38["q_1au_norm"]
    cs_c48_k38 = solve_continuous_slowdown_fp(bg_k38, n_mu=N_mu, n_W=48, use_path_lengthening=True, nu_bg_ref=nu_bg_cal)
    cs_d2_48_k38 = solve_continuous_slowdown_fp(bg_k38, n_mu=N_mu, n_W=48, use_path_lengthening=True, nu_bg_ref=nu_bg_cal, boris_interp=bi, dB_w_sb=0.03)
    cs_d3_48_k38 = solve_continuous_slowdown_fp(bg_k38, n_mu=N_mu, n_W=48, use_path_lengthening=True, nu_bg_ref=nu_bg_cal, boris_interp=bi, dB_w_sb=0.10)
    k38_c96 = (cs_k38C["q_1au_norm"] - qb_cs) / qb_cs * 100.0
    k38_d2_96 = (cs_k38D2["q_1au_norm"] - qb_cs) / qb_cs * 100.0
    k38_d3_96 = (cs_k38D3["q_1au_norm"] - qb_cs) / qb_cs * 100.0
    cs_k38_rich = {
        "path_N48_pct": (cs_c48_k38["q_1au_norm"] - qb48_k38) / qb48_k38 * 100.0,
        "path_continuum_pct": 2.0 * k38_c96 - (cs_c48_k38["q_1au_norm"] - qb48_k38) / qb48_k38 * 100.0,
        "D2_N48_pct": (cs_d2_48_k38["q_1au_norm"] - qb48_k38) / qb48_k38 * 100.0,
        "D2_continuum_pct": 2.0 * k38_d2_96 - (cs_d2_48_k38["q_1au_norm"] - qb48_k38) / qb48_k38 * 100.0,
        "D3_N48_pct": (cs_d3_48_k38["q_1au_norm"] - qb48_k38) / qb48_k38 * 100.0,
        "D3_continuum_pct": 2.0 * k38_d3_96 - (cs_d3_48_k38["q_1au_norm"] - qb48_k38) / qb48_k38 * 100.0,
    }
    bg_bad = solar_wind_background(r_grid, sb_path_mode="badman2021_floor")
    cs_badC = solve_continuous_slowdown_fp(bg_bad, n_mu=N_mu, n_W=nw_cs, use_path_lengthening=True, nu_bg_ref=nu_bg_cal)
    cs_badD = solve_continuous_slowdown_fp(bg_bad, n_mu=N_mu, n_W=nw_cs, use_path_lengthening=True, nu_bg_ref=nu_bg_cal, boris_interp=bi, dB_w_sb=0.03)
    lams_cs = [1.25, 1.30, 1.35, 1.40]
    dqp_cs, dqf_cs = [], []
    for lc in lams_cs:
        bgl = solar_wind_background(r_grid, sb_path_mode="constant", lambda_const=lc)
        rc_s = solve_continuous_slowdown_fp(bgl, n_mu=N_mu, n_W=nw_cs, use_path_lengthening=True, nu_bg_ref=nu_bg_cal)
        rd_s = solve_continuous_slowdown_fp(bgl, n_mu=N_mu, n_W=nw_cs, use_path_lengthening=True, nu_bg_ref=nu_bg_cal, boris_interp=bi, dB_w_sb=0.03)
        dqp_cs.append(-(rc_s["q_1au_norm"] - qb_cs) / qb_cs * 100.0)
        dqf_cs.append(-(rd_s["q_1au_norm"] - qb_cs) / qb_cs * 100.0)
    cont_bench = {
        "n_W": nw_cs,
        "B_q1_norm": qb_cs,
        "B_particle_balance_err": cs_B["global_particle_balance_rel_err"],
        "C_particle_balance_err": cs_C["global_particle_balance_rel_err"],
        "D2_particle_balance_err": cs_D2["global_particle_balance_rel_err"],
        "k38_D2_particle_balance_err": cs_k38D2["global_particle_balance_rel_err"],
        "B_core_thermalized_frac": cs_B["core_thermalized_frac"],
        "D2_core_thermalized_frac": cs_D2["core_thermalized_frac"],
        "C_path_k2_dq_pct": (cs_C["q_1au_norm"] - qb_cs) / qb_cs * 100.0,
        "E1_dips_dq_pct": (cs_E1["q_1au_norm"] - qb_cs) / qb_cs * 100.0,
        "D4_full_k2_0005_dq_pct": (cs_D4["q_1au_norm"] - qb_cs) / qb_cs * 100.0,
        "D1_full_k2_001_dq_pct": (cs_D1["q_1au_norm"] - qb_cs) / qb_cs * 100.0,
        "D2_full_k2_dq_pct": (cs_D2["q_1au_norm"] - qb_cs) / qb_cs * 100.0,
        "D3_full_k2_010_dq_pct": (cs_D3["q_1au_norm"] - qb_cs) / qb_cs * 100.0,
        "Li26_k1_path_dq_pct": (cs_k1C["q_1au_norm"] - qb_cs) / qb_cs * 100.0,
        "Li26_k1_full_dq_pct": (cs_k1D["q_1au_norm"] - qb_cs) / qb_cs * 100.0,
        "Li26_k38_path_dq_pct": (cs_k38C["q_1au_norm"] - qb_cs) / qb_cs * 100.0,
        "Li26_k38_D4_0005_dq_pct": (cs_k38D4["q_1au_norm"] - qb_cs) / qb_cs * 100.0,
        "Li26_k38_D1_001_dq_pct": (cs_k38D1["q_1au_norm"] - qb_cs) / qb_cs * 100.0,
        "Li26_k38_D2_003_dq_pct": (cs_k38D2["q_1au_norm"] - qb_cs) / qb_cs * 100.0,
        "Li26_k38_D3_010_dq_pct": (cs_k38D3["q_1au_norm"] - qb_cs) / qb_cs * 100.0,
        "Badman21_path_dq_pct": (cs_badC["q_1au_norm"] - qb_cs) / qb_cs * 100.0,
        "Badman21_full_dq_pct": (cs_badD["q_1au_norm"] - qb_cs) / qb_cs * 100.0,
        "lambda_crit_10pct_path_only": float(np.interp(10.0, dqp_cs, lams_cs)),
        "lambda_crit_10pct_with_dips": float(np.interp(10.0, dqf_cs, lams_cs)),
        "n_W_convergence": cs_nw_conv,
        "richardson_48_96_continuum": cs_rich,
        "k38_richardson_48_96_continuum": cs_k38_rich,
    }
    print(f"  Continuous 3D (s,W,mu) [n_W={nw_cs}]: part_err={cs_D2['global_particle_balance_rel_err']:.2e}, "
          f"C={cont_bench['C_path_k2_dq_pct']:+.2f}% (cont {cs_rich['C_path_dq_pct']:+.2f}%), "
          f"E1={cont_bench['E1_dips_dq_pct']:+.2f}% (cont {cs_rich['E1_dips_dq_pct']:+.2f}%), "
          f"D2={cont_bench['D2_full_k2_dq_pct']:+.2f}% (cont {cs_rich['D2_full_dq_pct']:+.2f}%), "
          f"lam_crit={cont_bench['lambda_crit_10pct_path_only']:.3f}/{cont_bench['lambda_crit_10pct_with_dips']:.3f}")

    # Radially varying wpe/wce(r) sensitivity check via exact non-relativistic cold-plasma similarity scaling
    print("[fp] Running radially varying wpe/wce(r) sensitivity check...")
    rad_c_sens = {}
    for lbl, up, g_out, dbw in (
        ("E1_dBw0005", False, 0.0, 0.005),
        ("D4_dBw0005", True, 0.0, 0.005),
        ("E1_dBw001", False, 0.0, 0.01),
        ("D1_dBw001", True, 0.0, 0.01),
        ("E1_dips_only", False, 0.0, 0.03),
        ("D2_full_psp", True, 0.0, 0.03),
        ("E3_ext_1au", True, 0.50, 0.03),
    ):
        rc_r = integrate_strahl_spectrum(
            bg, n_mu=N_mu, n_W=N_W, use_path_lengthening=up, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=bi, dB_w_sb=dbw, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=g_out,
            use_radial_wpe_wce=True,
        )
        rd_r = integrate_strahl_spectrum(
            bg, n_mu=N_mu, n_W=N_W, use_path_lengthening=up, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=bi, dB_w_sb=dbw, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=g_out,
            coulomb_loss_fac=1.0, T_loss_ev=95.0, use_radial_wpe_wce=True,
        )
        rad_c_sens[lbl] = {
            "dq_cons_1au_pct": (rc_r["q_1au_norm"] - q_ref_1au) / q_ref_1au * 100.0,
            "dq_drag_1au_pct": (rd_r["q_1au_norm"] - q_drag_ref) / q_drag_ref * 100.0,
            "paw_300_03au": rc_r["paw_hwhm_300_03au"],
            "paw_300_1au": rc_r["paw_hwhm_300_1au"],
            "dmu_030au_pct": (rc_r["mu_mean_030au"] - mu_ref_030) / mu_ref_030 * 100.0,
        }
        print(f"  radial_wpe_wce[{lbl:12s}]: drag_dQ={rad_c_sens[lbl]['dq_drag_1au_pct']:+.2f}%, "
              f"PAW(0.3/1au)={rad_c_sens[lbl]['paw_300_03au']:.1f}/{rad_c_sens[lbl]['paw_300_1au']:.1f}, d<mu>03={rad_c_sens[lbl]['dmu_030au_pct']:+.2f}%")

    # Trapped-particle upper-bound sensitivity check using dmu_rms_all^2 (all particles incl. dip-trapped/reflected)
    print("[fp] Running trapped-inclusive (dmu_rms_all^2) upper-bound sensitivity check...")
    trap_ub = {}
    for lbl, dbw, up in (("E1_dBw003", 0.03, False), ("D2_dBw003", 0.03, True), ("D3_dBw010", 0.10, True)):
        rc_t = integrate_strahl_spectrum(
            bg, n_mu=N_mu, n_W=N_W, use_path_lengthening=up, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=bi_all, dB_w_sb=dbw, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
        )
        rd_t = integrate_strahl_spectrum(
            bg, n_mu=N_mu, n_W=N_W, use_path_lengthening=up, use_coulomb=True, nu_bg_ref=nu_bg_cal,
            boris_interp=bi_all, dB_w_sb=dbw, delta_B_dip=0.30, f_wh_dip=0.15, g_cs_inner=0.50, g_cs_outer=0.0,
            coulomb_loss_fac=1.0, T_loss_ev=95.0,
        )
        trap_ub[lbl] = {
            "dq_cons_1au_pct": (rc_t["q_1au_norm"] - q_ref_1au) / q_ref_1au * 100.0,
            "dq_drag_1au_pct": (rd_t["q_1au_norm"] - q_drag_ref) / q_drag_ref * 100.0,
            "paw_300_03au": rc_t["paw_hwhm_300_03au"],
            "dmu_030au_pct": (rc_t["mu_mean_030au"] - mu_ref_030) / mu_ref_030 * 100.0,
        }
        print(f"  trapped_ub[{lbl:10s}]: drag_dQ={trap_ub[lbl]['dq_drag_1au_pct']:+.2f}%, "
              f"PAW03={trap_ub[lbl]['paw_300_03au']:.1f} deg, d<mu>03={trap_ub[lbl]['dmu_030au_pct']:+.2f}%")

    # Analytic Coulomb slowing-down optical depth check (K(1 au) = 120 and 200 eV)
    analytic_tau = {}
    for k1_ev in (120.0, 200.0):
        w_ev = k1_ev + float(bg["psi_ev"][-1])
        k_arr = w_ev - bg["psi_ev"]
        v_arr = np.sqrt(2.0 * E_CHARGE * k_arr / M_E)
        gee = bg["n_e"] * E_CHARGE ** 4 * 24.0 / (4.0 * math.pi * EPS0 ** 2 * M_E ** 2)
        nu_l = (gee / (v_arr ** 3)) * (2.0 * k_arr / 95.0)
        integ_p = (nu_l / v_arr) * bg["ds_dr_parker"]
        tau_p = float(np.trapezoid(integ_p, r_grid))
        m55 = r_grid <= 55.0 * R_SUN
        frac55 = float(np.trapezoid(integ_p[m55], r_grid[m55]) / tau_p)
        dtau_k2 = float(np.trapezoid(integ_p * (bg["lambda_sb"] - 1.0), r_grid))
        dtau_k38 = float(np.trapezoid(integ_p * (bg_k38["lambda_sb"] - 1.0), r_grid))
        dtau_bad = float(np.trapezoid(integ_p * (bg_bad["lambda_sb"] - 1.0), r_grid))
        analytic_tau[f"K1au_{int(k1_ev)}eV"] = {
            "tau_parker": tau_p,
            "frac_inside_55Rs": frac55,
            "exp_minus_dtau_k2_pct": (math.exp(-dtau_k2) - 1.0) * 100.0,
            "exp_minus_dtau_k38_pct": (math.exp(-dtau_k38) - 1.0) * 100.0,
            "exp_minus_dtau_badman21_pct": (math.exp(-dtau_bad) - 1.0) * 100.0,
        }

    r_sum = (10.0, 28.0, 35.7, 43.0, 55.0, 65.0, 107.5, 215.0)
    payload = {
        "elapsed_s": time.time() - t0,
        "headline_grid": {"n_r": N_r, "n_mu": N_mu, "n_W": N_W},
        "nu_bg_cal": nu_bg_cal,
        "path_model_headline": {
            "sb_path_mode": "li2026_size_rate_plateau",
            "kappa_fold_nominal": 2.0,
            "kappa_fold_range_tested": [1.0, 1.5, 2.0, 3.0, 3.8],
            "dip_rate_formula": "P_SB * nu_SB_cond / lambda_SB (exact N_dips * P_SB * nu_SB_cond per background Parker km)",
        },
        "background_summary": {
            "r_rs": list(r_sum),
            "n_e_cm3": [float(np.interp(rr, bg["r_rs"], bg["n_e"] * 1e-6)) for rr in r_sum],
            "B_nT": [float(np.interp(rr, bg["r_rs"], bg["B"] * 1e9)) for rr in r_sum],
            "T_e_ev": [float(np.interp(rr, bg["r_rs"], bg["T_e_ev"])) for rr in r_sum],
            "psi_ev": [float(np.interp(rr, bg["r_rs"], bg["psi_ev"])) for rr in r_sum],
            "wpe_wce": [float(np.interp(rr, bg["r_rs"], bg["wpe_wce"])) for rr in r_sum],
            "P_sb": [float(np.interp(rr, bg["r_rs"], bg["P_sb"])) for rr in r_sum],
            "nu_sb_cond_per_1e6km": [float(np.interp(rr, bg["r_rs"], bg["nu_sb_cond"] * 1e9)) for rr in r_sum],
            "nu_sb_avg_per_1e6km": [float(np.interp(rr, bg["r_rs"], bg["nu_sb_avg"] * 1e9)) for rr in r_sum],
            "D_sb_med_Rs": [float(np.interp(rr, bg["r_rs"], bg["D_sb_med"] / R_SUN)) for rr in r_sum],
            "f_sb_med": [float(np.interp(rr, bg["r_rs"], bg["f_sb_med"])) for rr in r_sum],
            "lambda_sb": [float(np.interp(rr, bg["r_rs"], bg["lambda_sb"])) for rr in r_sum],
            "lambda_sb_k38": [float(np.interp(rr, bg_k38["r_rs"], bg_k38["lambda_sb"])) for rr in r_sum],
        },
        "exospheric_benchmark": exo,
        "analytic_drag_optical_depth": analytic_tau,
        "bg_calibration": calib,
        "ablations": ablations,
        "threshold_maps": threshold_maps,
        "sensitivity": sens,
        "convergence": conv,
        "richardson_extrapolation": richardson,
        "continuous_slowdown_benchmark": cont_bench,
        "radial_wpe_wce_sensitivity": rad_c_sens,
        "trapped_inclusive_upper_bound": trap_ub,
    }
    out_path = out_dir / "fp_transport_results.json"
    out_path.write_text(json.dumps(payload, indent=2))
    print(f"[fp] Saved {out_path} ({out_path.stat().st_size} bytes) in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()

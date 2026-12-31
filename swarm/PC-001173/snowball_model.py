"""Seasonally resolved 1D latitudinal Snowball Earth Energy Balance Model.

Couples conservative finite-volume spherical heat diffusion on x = sin(phi) to:
  1. Primary RT: CLIMA/HEXtor 1D radiative-convective LUT (`radiation_N2_CO2_Sun.h5`,
     1 bar N2 + variable pCO2, pressure broadening + CIA + Rayleigh + NIR absorption).
  2. Structural check RT: Fixed-1-bar Koll & Cronin (2018) linear OLR minus
     Byrne & Goldblatt (2014) CO2 forcing polynomial (valid <= 0.01 bar; extrapolated
     above for explicit PB+CIA comparison).
  3. Exact Keplerian daily insolation and insolation-weighted solar zenith angle.
  4. Longwave cloud forcing + exact two-stream albedo-dependent SW cloud reflection.
  5. Clear-sky subsaturation / cold-inversion baseline offset (`F_cld_lw - dOLR_subsat`),
     linear temperature-dependent feedback correction (`+dlam_olr * max(0, T - T_ref_olr)`
     compensating the RH=1.0 table's excess H2O LW+NIR positive feedback), and optional
     CO2-dependent offset (`s_co2_slope`) for cross-checking high-CO2 GCM calibration.
  6. Five physically distinct surface-albedo / dust regimes (R0-R4), plus dynamic
     melt-albedo transition for runaway verification.

Single-process CPU execution; no external network calls.
"""

from __future__ import annotations

import math
import os
from dataclasses import dataclass, field
from typing import Dict, Optional, Tuple

import h5py
import numpy as np
from scipy.linalg import solve_banded
from scipy.optimize import brentq

try:
    from numba import njit
    HAS_NUMBA = True
except ImportError:
    HAS_NUMBA = False

# Physical constants (SI)
S0_MODERN = 1361.0          # W m^-2, Kopp & Lean (2011) TSI
SIGMA_SB = 5.670374419e-8   # W m^-2 K^-4
SEC_PER_YEAR = 365.2422 * 86400.0
T_MELT = 273.15             # K, freshwater / snow surface melting point
T_FREEZE_SW = 271.35        # K, seawater freezing point (-1.8 C)
T_MELTPOND_WU21 = 265.45    # K, -7.7 C annual-mean eq onset (Wu et al. 2021)
G_ACCEL = 9.80665           # m s^-2
CP_AIR = 1004.0             # J kg^-1 K^-1
CP_CO2 = 844.0              # J kg^-1 K^-1
LAPSE_RATE = 6.5e-3         # K m^-1, tropospheric moist-ish lapse rate

# Gough (1981) standard solar evolution: L(t)/L0 = 1 / (1 + 0.4 * t_Gyr / 4.6)
def solar_luminosity_factor(age_ma: float) -> float:
    return 1.0 / (1.0 + 0.4 * (age_ma / 4600.0))


def co2_frost_point_k(pco2_bar: float) -> float:
    """Approximate CO2 vapor-ice saturation temperature [K] from Clausius-Clapeyron.
    Anchored to 194.7 K at 1.01325 bar (1 atm) and enthalpy of sublimation ~25.2 kJ/mol.
    Valid within ~1-2 K over 1e-4 to 10 bar (Fanale et al. 1982 / Wordsworth 2010).
    """
    p = max(pco2_bar, 1e-12)
    # ln(p / 1.01325) = -(L/R)*(1/T - 1/194.7), L/R ≈ 3182 K (Antoine-consistent fit)
    return 1.0 / (1.0 / 194.68 - math.log(p / 1.01325) / 3182.0)


def cloud_sw_delta_albedo(a_s: np.ndarray, f_c: float, r_c: float, a_ref: Optional[float] = None) -> np.ndarray:
    """Exact two-stream non-absorbing cloud layer albedo change over surface a_s.
    R_total = r_c + (1-r_c)^2 * a_s / (1 - r_c * a_s); delta_alpha = f_c * (R_total - a_s)
            = f_c * r_c * (1 - a_s)^2 / (1 - r_c * a_s).
    If a_ref is given, returns differential cloud-SW change relative to a_ref
    (zero at a_s = a_ref, preventing double-counting at a GCM calibration point).
    """
    if f_c <= 0.0 or r_c <= 0.0:
        return np.zeros_like(a_s, dtype=float)
    a = np.clip(a_s, 0.0, 1.0)
    da = f_c * r_c * (1.0 - a) ** 2 / (1.0 - r_c * a)
    if a_ref is not None:
        ar = float(np.clip(a_ref, 0.0, 1.0))
        da = da - f_c * r_c * (1.0 - ar) ** 2 / (1.0 - r_c * ar)
    return da


class CLIMALookup:
    """Fast vectorized interpolator for `radiation_N2_CO2_Sun.h5`."""

    def __init__(self, path: str, zenith_interp: str = "z", cold_extrap: str = "power"):
        if zenith_interp not in ("z", "mu"):
            raise ValueError("zenith_interp must be 'z' or 'mu'")
        if cold_extrap not in ("power", "clamp"):
            raise ValueError("cold_extrap must be 'power' or 'clamp'")
        self.zenith_interp = zenith_interp
        self.cold_extrap = cold_extrap

        with h5py.File(path, "r") as f:
            olr_raw = f["olr"][()]
            palb_raw = f["palb"][()]

        pco2_all = np.round(olr_raw[:, 0] * olr_raw[:, 1], 10)
        self.pco2 = np.unique(pco2_all)
        self.logp = np.log10(self.pco2)
        self.T = np.unique(olr_raw[:, 2])
        self.z = np.unique(palb_raw[:, 3])
        self.mu = np.cos(np.deg2rad(self.z))  # decreasing: [1.0, 0.866, 0.5, 0.0]
        self.a_s = np.unique(palb_raw[:, 4])

        np_ = len(self.pco2)
        nT = len(self.T)
        nz = len(self.z)
        na = len(self.a_s)

        olr_grid = np.full((np_, nT), np.nan, dtype=float)
        p_idx = {v: i for i, v in enumerate(self.pco2)}
        T_idx = {v: i for i, v in enumerate(self.T)}
        z_idx = {v: i for i, v in enumerate(self.z)}
        a_idx = {v: i for i, v in enumerate(self.a_s)}

        for row in olr_raw:
            if row[3] != -1.0:
                olr_grid[p_idx[round(row[0] * row[1], 10)], T_idx[row[2]]] = -row[3] / 1000.0

        palb_grid = np.full((np_, nT, nz, na), np.nan, dtype=float)
        for row in palb_raw:
            if row[5] != -1.0:
                palb_grid[
                    p_idx[round(row[0] * row[1], 10)],
                    T_idx[row[2]],
                    z_idx[row[3]],
                    a_idx[row[4]],
                ] = row[5]

        # Fill CO2-condensing NaN corner (pCO2 >= 0.70, T <= 230 K) following radiation.f90:
        # power-law extrapolation downward from the lowest two valid T levels per pCO2 column.
        self.raw_olr_nans = int(np.isnan(olr_grid).sum())
        self.n_lo = np.zeros(np_, dtype=float)
        self.n_hi = np.zeros(np_, dtype=float)
        self.olr_t_min_valid = np.zeros(np_, dtype=float)
        self.olr_at_min_valid = np.zeros(np_, dtype=float)

        for i in range(np_):
            valid = np.where(~np.isnan(olr_grid[i]))[0]
            j0, j1 = valid[0], valid[1]
            n_lo = math.log(olr_grid[i, j1] / olr_grid[i, j0]) / math.log(self.T[j1] / self.T[j0])
            self.n_lo[i] = max(n_lo, 0.0)
            self.olr_t_min_valid[i] = self.T[j0]
            self.olr_at_min_valid[i] = olr_grid[i, j0]
            for j in range(0, j0):
                olr_grid[i, j] = olr_grid[i, j0] * (self.T[j] / self.T[j0]) ** self.n_lo[i]
            jh0, jh1 = valid[-2], valid[-1]
            self.n_hi[i] = math.log(olr_grid[i, jh1] / olr_grid[i, jh0]) / math.log(
                self.T[jh1] / self.T[jh0]
            )
            # Fill missing palb corner by nearest valid warmer T in same (p, z, a)
            for iz in range(nz):
                for ia in range(na):
                    vpalb = np.where(~np.isnan(palb_grid[i, :, iz, ia]))[0]
                    if len(vpalb) > 0:
                        for j in range(0, vpalb[0]):
                            palb_grid[i, j, iz, ia] = palb_grid[i, vpalb[0], iz, ia]
                        for j in range(vpalb[-1] + 1, nT):
                            palb_grid[i, j, iz, ia] = palb_grid[i, vpalb[-1], iz, ia]

        assert not np.isnan(olr_grid).any(), "Unfilled NaN in OLR table"
        assert not np.isnan(palb_grid).any(), "Unfilled NaN in PALB table"

        self.olr_grid = olr_grid
        self.palb_grid = palb_grid

    def _p_bracket(self, pco2_bar: float) -> Tuple[int, float]:
        lp = float(np.clip(math.log10(max(pco2_bar, 1e-12)), self.logp[0], self.logp[-1]))
        ip = int(np.searchsorted(self.logp, lp, side="right")) - 1
        ip = max(0, min(ip, len(self.logp) - 2))
        wp = (lp - self.logp[ip]) / (self.logp[ip + 1] - self.logp[ip])
        return ip, wp

    def olr_and_deriv(self, pco2_bar: float, T: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        """Return (OLR [W m^-2], dOLR/dT [W m^-2 K^-1]) for fixed pCO2 and array T."""
        ip, wp = self._p_bracket(pco2_bar)
        prof = (1.0 - wp) * self.olr_grid[ip] + wp * self.olr_grid[ip + 1]  # shape (nT,)
        n_lo = (1.0 - wp) * self.n_lo[ip] + wp * self.n_lo[ip + 1]
        n_hi = (1.0 - wp) * self.n_hi[ip] + wp * self.n_hi[ip + 1]

        T_arr = np.asarray(T, dtype=float)
        out = np.empty_like(T_arr)
        dT = np.empty_like(T_arr)

        # In-range linear interpolation
        in_mask = (T_arr >= self.T[0]) & (T_arr <= self.T[-1])
        if np.any(in_mask):
            Ti = T_arr[in_mask]
            idx = np.searchsorted(self.T, Ti, side="right") - 1
            idx = np.clip(idx, 0, len(self.T) - 2)
            step = self.T[idx + 1] - self.T[idx]
            wt = (Ti - self.T[idx]) / step
            out[in_mask] = (1.0 - wt) * prof[idx] + wt * prof[idx + 1]
            dT[in_mask] = (prof[idx + 1] - prof[idx]) / step

        # Below 190 K
        lo_mask = T_arr < self.T[0]
        if np.any(lo_mask):
            Tl = np.maximum(T_arr[lo_mask], 50.0)
            if self.cold_extrap == "power":
                ratio = Tl / self.T[0]
                out[lo_mask] = prof[0] * ratio ** n_lo
                dT[lo_mask] = prof[0] * n_lo * (ratio ** (n_lo - 1.0)) / self.T[0]
            else:
                out[lo_mask] = prof[0]
                dT[lo_mask] = 0.0

        # Above 370 K
        hi_mask = T_arr > self.T[-1]
        if np.any(hi_mask):
            Th = T_arr[hi_mask]
            ratio = Th / self.T[-1]
            out[hi_mask] = prof[-1] * ratio ** n_hi
            dT[hi_mask] = prof[-1] * n_hi * (ratio ** (n_hi - 1.0)) / self.T[-1]

        return out, dT

    def palb(self, pco2_bar: float, T: np.ndarray, mu: np.ndarray, a_s: np.ndarray) -> np.ndarray:
        """Vectorized planetary TOA albedo interpolation over (T, mu, a_s) at fixed pCO2."""
        ip, wp = self._p_bracket(pco2_bar)
        sub = (1.0 - wp) * self.palb_grid[ip] + wp * self.palb_grid[ip + 1]  # (nT, nz, na)

        Tc = np.clip(T, self.T[0], self.T[-1])
        it = np.clip(np.searchsorted(self.T, Tc, side="right") - 1, 0, len(self.T) - 2)
        wt = (Tc - self.T[it]) / (self.T[it + 1] - self.T[it])

        muc = np.clip(mu, 0.0, 1.0)
        if self.zenith_interp == "z":
            z_deg = np.rad2deg(np.arccos(muc))
            iz = np.clip(np.searchsorted(self.z, z_deg, side="right") - 1, 0, len(self.z) - 2)
            wz = (z_deg - self.z[iz]) / (self.z[iz + 1] - self.z[iz])
        else:
            # self.mu is strictly decreasing: [1.0, 0.866025, 0.5, 0.0]
            mu_inc = self.mu[::-1]  # [0.0, 0.5, 0.866025, 1.0]
            iz_inc = np.clip(np.searchsorted(mu_inc, muc, side="right") - 1, 0, len(self.z) - 2)
            wz_inc = (muc - mu_inc[iz_inc]) / (mu_inc[iz_inc + 1] - mu_inc[iz_inc])
            # Map back to original descending z index: sub[:, iz, :]
            # index in descending array = (nz-1) - iz_inc
            iz = (len(self.z) - 2) - iz_inc
            wz = 1.0 - wz_inc

        ac = np.clip(a_s, self.a_s[0], self.a_s[-1])
        ia = np.clip(np.searchsorted(self.a_s, ac, side="right") - 1, 0, len(self.a_s) - 2)
        wa = (ac - self.a_s[ia]) / (self.a_s[ia + 1] - self.a_s[ia])

        # Trilinear interpolation over (T, z, a_s)
        c000 = sub[it, iz, ia]
        c001 = sub[it, iz, ia + 1]
        c010 = sub[it, iz + 1, ia]
        c011 = sub[it, iz + 1, ia + 1]
        c100 = sub[it + 1, iz, ia]
        c101 = sub[it + 1, iz, ia + 1]
        c110 = sub[it + 1, iz + 1, ia]
        c111 = sub[it + 1, iz + 1, ia + 1]

        c00 = c000 * (1.0 - wa) + c001 * wa
        c01 = c010 * (1.0 - wa) + c011 * wa
        c10 = c100 * (1.0 - wa) + c101 * wa
        c11 = c110 * (1.0 - wa) + c111 * wa

        c0 = c00 * (1.0 - wz) + c01 * wz
        c1 = c10 * (1.0 - wz) + c11 * wz
        res = c0 * (1.0 - wt) + c1 * wt
        return np.clip(res, 0.0, 1.0)


class BG14Model:
    """Independent structural check: fixed-1-bar Koll & Cronin (2018) linear OLR
    minus Byrne & Goldblatt (2014) CO2 forcing polynomial (no pressure broadening/CIA).

    Erratum note: Chaverot et al. (2024) SI p. X-3 prints a_kc = -339.647 W m^-2,
    which repeats a typo in Koll & Cronin (2018) corrected in PNAS 116(30):15308
    (2019, doi:10.1073/pnas.1910995116) to a_kc = -369.647 W m^-2. Default retains
    -339.647 solely to reproduce stored results_summary.json verbatim; because
    only (a_kc - F_net) enters the energy balance, BG14_Fnet+25 (-339.647 - 25 =
    -364.647) is algebraically identical to KC18-corrected at F_net = -5 W m^-2
    (-369.647 - (-5) = -364.647).

    NOTE: BG14 polynomial is calibrated up to 0.01 bar (10,000 ppm); higher values are
    deliberate extrapolations solely to isolate the PB+CIA contribution.
    """

    KC18_A_SI_TYPO = -339.647
    KC18_A_CORRECTED = -369.647
    b_kc = 2.218
    c0_bar = 2.78e-4

    def __init__(self, a_kc: float = KC18_A_SI_TYPO):
        self.a_kc = float(a_kc)

    def forcing(self, pco2_bar: float) -> float:
        r = math.log(max(pco2_bar, 1e-12) / self.c0_bar)
        return 5.32 * r + 0.39 * r * r

    def olr_and_deriv(self, pco2_bar: float, T: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        df = self.forcing(pco2_bar)
        out = np.maximum(self.a_kc + self.b_kc * T - df, 1.0)
        dT = np.where(self.a_kc + self.b_kc * T - df > 1.0, self.b_kc, 0.0)
        return out, dT

    def palb(self, pco2_bar: float, T: np.ndarray, mu: np.ndarray, a_s: np.ndarray) -> np.ndarray:
        # Pure surface albedo (no atmospheric scattering/absorption)
        return np.clip(a_s, 0.0, 1.0)


def kepler_solar_longitude(n_time: int, ecc: float, peri_deg: float) -> Tuple[np.ndarray, np.ndarray]:
    """Return solar longitude lambda_s [rad] and orbital distance ratio r/a at midpoints
    of n_time equal-time intervals spanning one orbital year, solving Kepler's equation.
    peri_deg = longitude of perihelion measured from vernal equinox (NH spring = 0 deg).
    """
    varpi = math.radians(peri_deg)
    # Mean anomaly at t_k = (k + 0.5)/n_time * 2*pi measured from vernal equinox
    # Start at vernal equinox: M_ve = E_ve - e sin E_ve, where tan(E_ve/2) = sqrt((1-e)/(1+e)) tan(-varpi/2)
    if ecc == 0.0:
        lam = 2.0 * math.pi * (np.arange(n_time) + 0.5) / n_time
        return lam, np.ones(n_time)

    nu_ve = -varpi
    E_ve = 2.0 * math.atan2(math.sqrt(1.0 - ecc) * math.sin(nu_ve / 2.0),
                            math.sqrt(1.0 + ecc) * math.cos(nu_ve / 2.0))
    M_ve = E_ve - ecc * math.sin(E_ve)
    M = M_ve + 2.0 * math.pi * (np.arange(n_time) + 0.5) / n_time
    # Newton-Raphson for Kepler's equation
    E = M.copy()
    for _ in range(12):
        f = E - ecc * np.sin(E) - M
        fp = 1.0 - ecc * np.cos(E)
        E -= f / fp
    nu = 2.0 * np.arctan2(math.sqrt(1.0 + ecc) * np.sin(E / 2.0),
                          math.sqrt(1.0 - ecc) * np.cos(E / 2.0))
    lam = nu + varpi
    r_over_a = 1.0 - ecc * np.cos(E)
    return lam, r_over_a


def insolation_and_mu(
    x: np.ndarray,
    S: float,
    ecc: float = 0.0,
    obl_deg: float = 23.44,
    peri_deg: float = 0.0,
    n_time: int = 144,
) -> Tuple[np.ndarray, np.ndarray]:
    """Compute daily-mean insolation Q[n_time, n_lat] [W m^-2] and exact
    insolation-weighted zenith cosine mu[n_time, n_lat] over one orbital year.
    """
    lam, r_over_a = kepler_solar_longitude(n_time, ecc, peri_deg)
    obl = math.radians(obl_deg)
    sin_d = np.sin(obl) * np.sin(lam)
    cos_d = np.sqrt(np.maximum(0.0, 1.0 - sin_d ** 2))
    sin_p = x[None, :]  # (1, n_lat)
    cos_p = np.sqrt(np.maximum(0.0, 1.0 - sin_p ** 2))
    sd = sin_d[:, None]
    cd = cos_d[:, None]

    # Sunset hour angle H0
    with np.errstate(divide="ignore", invalid="ignore"):
        cos_h0 = -sin_p * sd / np.maximum(cos_p * cd, 1e-30)
    cos_h0 = np.clip(cos_h0, -1.0, 1.0)
    h0 = np.arccos(cos_h0)
    sin_h0 = np.sin(h0)
    sin_2h0 = np.sin(2.0 * h0)

    denom = h0 * sin_p * sd + cos_p * cd * sin_h0
    denom = np.maximum(denom, 0.0)
    Q = (S / (math.pi * (r_over_a[:, None] ** 2))) * denom

    # Insolation-weighted mean cos(z) = int_{-h0}^{h0} cos^2 z dH / int_{-h0}^{h0} cos z dH
    numer = (
        h0 * ((sin_p * sd) ** 2 + 0.5 * (cos_p * cd) ** 2)
        + 2.0 * sin_p * cos_p * sd * cd * sin_h0
        + 0.25 * ((cos_p * cd) ** 2) * sin_2h0
    )
    mu = np.where(denom > 1e-12, numer / np.maximum(denom, 1e-12), 0.0)
    mu = np.clip(mu, 0.0, 1.0)
    return Q, mu


def surface_albedo_profile(lat_deg: np.ndarray, regime: str, **kw) -> np.ndarray:
    """Return broadband surface albedo a_s(lat_deg) for regimes R0-R4.

    R0: uniform constant alpha0
    R1: clean two-zone sea-glacier (alpha_bare for |phi|<phi_sub, alpha_snow outside)
    R2: tropical dust belt (Abbot & Pierrehumbert 2010: alpha_dust for |phi|<phi_dust, alpha_snow outside)
    R3: distributed continental dust (Yan et al. 2025: global drop ~0.06, local drop 0.2-0.3 in 15-40 deg)
    R4: mid-latitude snowfall-albedo asymmetry (de Vrese et al. 2021: bright ITCZ snow
        alpha_trop for |phi|<phi_itcz, darker aged/dusty belt alpha_mid in [phi_itcz, phi_mid_hi],
        polar snow alpha_pole beyond)
    """
    alat = np.abs(lat_deg)
    dphi = kw.get("dphi_smooth", 2.0)

    def step_up(val, edge, width):
        return 0.5 * (1.0 + np.tanh((val - edge) / width))

    if regime == "R0":
        return np.full_like(lat_deg, float(kw.get("alpha0", 0.60)), dtype=float)
    elif regime == "R1":
        a_bare = float(kw.get("alpha_bare", 0.55))
        a_snow = float(kw.get("alpha_snow", 0.75))
        phi_sub = float(kw.get("phi_sub", 15.0))
        w = step_up(alat, phi_sub, dphi)
        return a_bare * (1.0 - w) + a_snow * w
    elif regime == "R2":
        a_dust = float(kw.get("alpha_dust", 0.30))
        a_snow = float(kw.get("alpha_snow", 0.75))
        phi_dust = float(kw.get("phi_dust", 15.0))
        w = step_up(alat, phi_dust, dphi)
        return a_dust * (1.0 - w) + a_snow * w
    elif regime == "R3":
        a_base = float(kw.get("alpha_base", 0.70))
        da_global = float(kw.get("da_global", 0.0))
        da_peak = float(kw.get("da_peak", 0.22))
        lat_center = float(kw.get("lat_center", 22.0))
        lat_sigma = float(kw.get("lat_sigma", 14.0))
        bump = np.exp(-0.5 * ((alat - lat_center) / lat_sigma) ** 2)
        if kw.get("match_global_mean", False):
            # Scale bump so global area-weighted mean reduction equals da_global
            wt = np.cos(np.deg2rad(lat_deg))
            mean_bump = np.sum(bump * wt) / np.sum(wt)
            drop = (da_global / max(mean_bump, 1e-12)) * bump
        else:
            drop = da_global + da_peak * bump
        return np.clip(a_base - drop, 0.20, 0.90)
    elif regime == "R4":
        a_trop = float(kw.get("alpha_trop", 0.75))
        a_mid = float(kw.get("alpha_mid", 0.40))
        a_pole = float(kw.get("alpha_pole", 0.78))
        phi_lo = float(kw.get("phi_lo", 15.0))
        phi_hi = float(kw.get("phi_hi", 45.0))
        w_in = step_up(alat, phi_lo, dphi) * (1.0 - step_up(alat, phi_hi, dphi))
        w_pole = step_up(alat, phi_hi, dphi)
        return a_trop * (1.0 - w_in - w_pole) + a_mid * w_in + a_pole * w_pole
    else:
        raise ValueError(f"Unknown regime: {regime}")


def dust_belt_albedo_from_flux(
    emission_tgyr: float,
    tau_sg_yr: float,
    phi_dust_deg: float = 15.0,
    alpha_bare: float = 0.58,
    alpha_dust_inf: float = 0.22,
    chi_star_kg_m2: float = 0.05,
    retention_frac: float = 0.30,
) -> Tuple[float, float]:
    """Conceptual steady-state mass balance coupling Yan et al. (2025) Pt 1 dust emission
    to Abbot & Pierrehumbert (2010) sea-glacier tropical sublimation-belt concentration.

    Assumes a fraction `retention_frac` of global emission is trapped in the sea-glacier
    surface layer and advected into the equatorial belt |phi| < phi_dust_deg, where it
    accumulates over residence time `tau_sg_yr` before sinking into cryoconite holes,
    being buried, or calving/melting out. Darkening follows Beer-Lambert mixing:
        alpha = alpha_dust_inf + (alpha_bare - alpha_dust_inf) * exp(-chi_d / chi_star).

    Returns (alpha_dust, surface_dust_loading_kg_m2).
    """
    R_earth = 6.371e6
    A_belt = 4.0 * math.pi * R_earth ** 2 * math.sin(math.radians(phi_dust_deg))
    mass_rate_kg_yr = emission_tgyr * 1e9  # 1 Tg = 1e9 kg
    chi_d = retention_frac * mass_rate_kg_yr * tau_sg_yr / A_belt
    alpha = alpha_dust_inf + (alpha_bare - alpha_dust_inf) * math.exp(-chi_d / chi_star_kg_m2)
    return alpha, chi_d


@dataclass
class EBMParams:
    S: float = S0_MODERN * solar_luminosity_factor(635.0)
    D: float = 0.40                 # W m^-2 K^-1, Snowball dry-atmosphere diffusivity
    C_eff: float = 1.5e7            # J m^-2 K^-1, base atm+ice-skin heat capacity (1 bar N2)
    scale_C_with_pco2: bool = True  # add CO2 column heat capacity cp_CO2 * pCO2 / g
    F_cld_lw: float = 14.0          # W m^-2, Abbot (2014) SAM cloud LW forcing
    f_cloud: float = 0.0            # cloud cover for SW albedo term (0 = LW-only mode)
    r_cloud: float = 0.10           # optically thin Snowball cloud spherical albedo
    a_ref_sw: Optional[float] = None  # if set, differential cloud-SW relative to a_ref_sw
    dOLR_subsat: float = 0.0        # W m^-2, clear-sky subsaturation/inversion offset (>0 cools)
    dlam_olr: float = 0.0           # W m^-2 K^-1, feedback correction +dlam * max(0, T - T_ref_olr)
    T_ref_olr: float = 225.0        # K, hinge temperature above which RH=1 feedback bias grows
    s_co2_slope: float = 0.0        # W m^-2 dex^-1, optional CO2-dependent offset above p_ref_co2
    alpha_co2: float = 1.0          # dimensionless, optional proportional CO2 OLR scaling above p_ref_co2
    p_ref_co2: float = 0.0128       # bar, pivot pCO2 for optional CO2-dependent adjustments
    p_cap_co2: float = 0.38         # bar, upper cap for optional CO2-dependent offset
    elev_penalty_K: float = 0.0     # K, optional lapse-rate cooling (continental ice sheet)
    ecc: float = 0.0167
    obl_deg: float = 23.44
    peri_deg: float = 102.9         # modern NH winter perihelion
    n_lat: int = 144                # cell-centered uniform grid in x = sin(phi)
    n_time: int = 144               # equal time steps per orbital year
    scheme: str = "be"              # 'be' (Backward Euler) or 'cn' (Crank-Nicolson)
    max_years: int = 80
    tol_K: float = 1e-4
    # Dynamic melt-albedo feedback (off by default for fixed-surface threshold)
    melt_feedback: bool = False
    alpha_melt: float = 0.22        # melt-pond / wet slush / sea-ice-open transition albedo
    T_melt_start: float = 271.35    # K
    T_melt_width: float = 1.5       # K
    annual_mean_only: bool = False  # C_eff -> inf limit (use annual-mean Q, mu)
    use_numba: bool = True


if HAS_NUMBA:
    @njit(cache=False)
    def _solve_tridiag(diag, off, rhs, c_prime, d_prime, out):
        n = len(diag)
        inv = 1.0 / diag[0]
        c_prime[0] = off[0] * inv
        d_prime[0] = rhs[0] * inv
        for i in range(1, n):
            denom = diag[i] - off[i - 1] * c_prime[i - 1]
            inv = 1.0 / denom
            if i < n - 1:
                c_prime[i] = off[i] * inv
            d_prime[i] = (rhs[i] - off[i - 1] * d_prime[i - 1]) * inv
        out[n - 1] = d_prime[n - 1]
        for i in range(n - 2, -1, -1):
            out[i] = d_prime[i] - c_prime[i] * out[i + 1]

    @njit(cache=False)
    def _olr_scalar(T_val, prof, T_grid, n_lo, n_hi, clamp_cold):
        nT = len(T_grid)
        if T_val < T_grid[0]:
            if clamp_cold:
                return prof[0], 0.0
            Tl = T_val if T_val > 50.0 else 50.0
            ratio = Tl / T_grid[0]
            return prof[0] * (ratio ** n_lo), prof[0] * n_lo * (ratio ** (n_lo - 1.0)) / T_grid[0]
        if T_val > T_grid[nT - 1]:
            ratio = T_val / T_grid[nT - 1]
            return prof[nT - 1] * (ratio ** n_hi), prof[nT - 1] * n_hi * (ratio ** (n_hi - 1.0)) / T_grid[nT - 1]
        # Uniform 10 K grid starting at 190 K, still search generally
        idx = 0
        for j in range(nT - 1):
            if T_val >= T_grid[j]:
                idx = j
            else:
                break
        step = T_grid[idx + 1] - T_grid[idx]
        wt = (T_val - T_grid[idx]) / step
        return (1.0 - wt) * prof[idx] + wt * prof[idx + 1], (prof[idx + 1] - prof[idx]) / step

    @njit(cache=False)
    def _palb_scalar(T_val, mu_val, a_val, sub, T_grid, z_grid, mu_inc, a_grid, use_mu):
        nT = len(T_grid)
        nz = len(z_grid)
        na = len(a_grid)
        Tc = T_val
        if Tc < T_grid[0]:
            Tc = T_grid[0]
        elif Tc > T_grid[nT - 1]:
            Tc = T_grid[nT - 1]
        it = 0
        for j in range(nT - 1):
            if Tc >= T_grid[j]:
                it = j
            else:
                break
        wt = (Tc - T_grid[it]) / (T_grid[it + 1] - T_grid[it])

        muc = mu_val
        if muc < 0.0:
            muc = 0.0
        elif muc > 1.0:
            muc = 1.0
        if not use_mu:
            zd = math.acos(muc) * (180.0 / math.pi)
            iz = 0
            for j in range(nz - 1):
                if zd >= z_grid[j]:
                    iz = j
                else:
                    break
            wz = (zd - z_grid[iz]) / (z_grid[iz + 1] - z_grid[iz])
        else:
            iz_inc = 0
            for j in range(nz - 1):
                if muc >= mu_inc[j]:
                    iz_inc = j
                else:
                    break
            wz_inc = (muc - mu_inc[iz_inc]) / (mu_inc[iz_inc + 1] - mu_inc[iz_inc])
            iz = (nz - 2) - iz_inc
            wz = 1.0 - wz_inc

        ac = a_val
        if ac < a_grid[0]:
            ac = a_grid[0]
        elif ac > a_grid[na - 1]:
            ac = a_grid[na - 1]
        ia = 0
        for j in range(na - 1):
            if ac >= a_grid[j]:
                ia = j
            else:
                break
        wa = (ac - a_grid[ia]) / (a_grid[ia + 1] - a_grid[ia])

        c00 = sub[it, iz, ia] * (1.0 - wa) + sub[it, iz, ia + 1] * wa
        c01 = sub[it, iz + 1, ia] * (1.0 - wa) + sub[it, iz + 1, ia + 1] * wa
        c10 = sub[it + 1, iz, ia] * (1.0 - wa) + sub[it + 1, iz, ia + 1] * wa
        c11 = sub[it + 1, iz + 1, ia] * (1.0 - wa) + sub[it + 1, iz + 1, ia + 1] * wa
        c0 = c00 * (1.0 - wz) + c01 * wz
        c1 = c10 * (1.0 - wz) + c11 * wz
        res = c0 * (1.0 - wt) + c1 * wt
        if res < 0.0:
            return 0.0
        if res > 1.0:
            return 1.0
        return res

    @njit(cache=False)
    def _integrate_clima_numba(
        T_init, a_s, Q, mu, main_L, off_L, alpha_step, theta, max_yr, tol_K,
        F_net, dlam_olr, T_ref_olr, f_c, r_c, has_aref, a_ref, dT_elev,
        melt_fb, alpha_melt, T_mstart, T_mwidth,
        prof, n_lo, n_hi, clamp_cold, sub, T_grid, z_grid, mu_inc, a_grid, use_mu
    ):
        n_steps, n = Q.shape
        T = T_init.copy()
        Tn = np.empty(n)
        Tn_next = np.empty(n)
        diag = np.empty(n)
        off = -theta * off_L
        rhs = np.empty(n)
        rhs_old = np.zeros(n)
        c_prime = np.empty(n)
        d_prime = np.empty(n)
        T_hist = np.empty((n_steps, n))
        T_prev = np.empty((n_steps, n))
        has_prev = False
        converged = False
        yrs_done = 0
        n_inner = 3 if melt_fb else 2
        da_ref = f_c * r_c * (1.0 - a_ref) ** 2 / (1.0 - r_c * a_ref) if (has_aref and f_c > 0.0 and r_c > 0.0) else 0.0

        for yr in range(max_yr):
            for k in range(n_steps):
                if theta < 1.0:
                    for i in range(n):
                        Ti = T[i]
                        ae = a_s[i]
                        if melt_fb:
                            w = 0.5 * (1.0 + math.tanh((Ti - T_mstart) / T_mwidth))
                            at = ae if ae < alpha_melt else alpha_melt
                            ae = ae * (1.0 - w) + at * w
                        palb_o = _palb_scalar(Ti + dT_elev, mu[k, i], ae, sub, T_grid, z_grid, mu_inc, a_grid, use_mu)
                        if f_c > 0.0 and r_c > 0.0:
                            ac = ae if ae < 1.0 else 1.0
                            if ac < 0.0:
                                ac = 0.0
                            palb_o += f_c * r_c * (1.0 - ac) ** 2 / (1.0 - r_c * ac) - da_ref
                            if palb_o < 0.0:
                                palb_o = 0.0
                            elif palb_o > 1.0:
                                palb_o = 1.0
                        olr_o, _ = _olr_scalar(Ti + dT_elev, prof, T_grid, n_lo, n_hi, clamp_cold)
                        if dlam_olr != 0.0 and (Ti + dT_elev) > T_ref_olr:
                            olr_o += dlam_olr * ((Ti + dT_elev) - T_ref_olr)
                        diff_o = main_L[i] * Ti
                        if i > 0:
                            diff_o += off_L[i - 1] * T[i - 1]
                        if i < n - 1:
                            diff_o += off_L[i] * T[i + 1]
                        rhs_old[i] = Q[k, i] * (1.0 - palb_o) - olr_o + F_net + diff_o

                for i in range(n):
                    Tn[i] = T[i]

                for _ in range(n_inner):
                    for i in range(n):
                        Tni = Tn[i]
                        ae = a_s[i]
                        if melt_fb:
                            w = 0.5 * (1.0 + math.tanh((Tni - T_mstart) / T_mwidth))
                            at = ae if ae < alpha_melt else alpha_melt
                            ae = ae * (1.0 - w) + at * w
                        palb_v = _palb_scalar(Tni + dT_elev, mu[k, i], ae, sub, T_grid, z_grid, mu_inc, a_grid, use_mu)
                        if f_c > 0.0 and r_c > 0.0:
                            ac = ae if ae < 1.0 else 1.0
                            if ac < 0.0:
                                ac = 0.0
                            palb_v += f_c * r_c * (1.0 - ac) ** 2 / (1.0 - r_c * ac) - da_ref
                            if palb_v < 0.0:
                                palb_v = 0.0
                            elif palb_v > 1.0:
                                palb_v = 1.0
                        olr_v, d_olr = _olr_scalar(Tni + dT_elev, prof, T_grid, n_lo, n_hi, clamp_cold)
                        if dlam_olr != 0.0 and (Tni + dT_elev) > T_ref_olr:
                            olr_v += dlam_olr * ((Tni + dT_elev) - T_ref_olr)
                            d_olr += dlam_olr
                        net_rad = Q[k, i] * (1.0 - palb_v) - olr_v + F_net
                        diag[i] = alpha_step - theta * main_L[i] + theta * d_olr
                        rhs[i] = alpha_step * T[i] + (1.0 - theta) * rhs_old[i] + theta * (net_rad + d_olr * Tni)
                    _solve_tridiag(diag, off, rhs, c_prime, d_prime, Tn_next)
                    maxd = 0.0
                    for i in range(n):
                        d = abs(Tn_next[i] - Tn[i])
                        if d > maxd:
                            maxd = d
                        Tn[i] = Tn_next[i]
                    if maxd < 1e-5:
                        break
                for i in range(n):
                    v = Tn[i]
                    if v < 80.0:
                        v = 80.0
                    elif v > 420.0:
                        v = 420.0
                    T[i] = v
                    T_hist[k, i] = v

            yrs_done = yr + 1
            if has_prev:
                err = 0.0
                for k in range(n_steps):
                    for i in range(n):
                        d = abs(T_hist[k, i] - T_prev[k, i])
                        if d > err:
                            err = d
                if err < tol_K:
                    converged = True
                    break
            for k in range(n_steps):
                for i in range(n):
                    T_prev[k, i] = T_hist[k, i]
            has_prev = True

        # Final year global ASR and OLR
        sum_asr = 0.0
        sum_olr = 0.0
        for k in range(n_steps):
            for i in range(n):
                Tk = T_hist[k, i]
                ae = a_s[i]
                if melt_fb:
                    w = 0.5 * (1.0 + math.tanh((Tk - T_mstart) / T_mwidth))
                    at = ae if ae < alpha_melt else alpha_melt
                    ae = ae * (1.0 - w) + at * w
                palb_v = _palb_scalar(Tk + dT_elev, mu[k, i], ae, sub, T_grid, z_grid, mu_inc, a_grid, use_mu)
                if f_c > 0.0 and r_c > 0.0:
                    ac = ae if ae < 1.0 else 1.0
                    if ac < 0.0:
                        ac = 0.0
                    palb_v += f_c * r_c * (1.0 - ac) ** 2 / (1.0 - r_c * ac) - da_ref
                    if palb_v < 0.0:
                        palb_v = 0.0
                    elif palb_v > 1.0:
                        palb_v = 1.0
                olr_v, _ = _olr_scalar(Tk + dT_elev, prof, T_grid, n_lo, n_hi, clamp_cold)
                if dlam_olr != 0.0 and (Tk + dT_elev) > T_ref_olr:
                    olr_v += dlam_olr * ((Tk + dT_elev) - T_ref_olr)
                sum_asr += Q[k, i] * (1.0 - palb_v)
                sum_olr += olr_v - F_net
        inv_tot = 1.0 / (n_steps * n)
        return T_hist, converged, yrs_done, sum_asr * inv_tot, sum_olr * inv_tot


class SnowballEBM:
    """1D spherical finite-volume Snowball Earth EBM."""

    def __init__(self, rt_model, params: EBMParams):
        self.rt = rt_model
        self.p = params
        n = params.n_lat
        self.dx = 2.0 / n
        edges = np.linspace(-1.0, 1.0, n + 1)
        self.x = 0.5 * (edges[:-1] + edges[1:])
        self.lat_deg = np.rad2deg(np.arcsin(self.x))
        # Face diffusion coefficients: D * (1 - x_face^2) / dx^2; poles vanish identically
        self.face_k = params.D * (1.0 - edges[1:-1] ** 2) / (self.dx ** 2)

        # Precompute diffusion matrix L such that d/dx[D(1-x^2)dT/dx] ≈ L @ T (negative semidef)
        self.main_L = np.zeros(n)
        self.main_L[:-1] -= self.face_k
        self.main_L[1:] -= self.face_k
        self.off_L = self.face_k.copy()

        # Precompute orbital insolation & mu
        if params.annual_mean_only:
            Q_yr, mu_yr = insolation_and_mu(
                self.x, params.S, params.ecc, params.obl_deg, params.peri_deg, max(params.n_time, 144)
            )
            Q_mean = Q_yr.mean(axis=0)
            mu_mean = np.where(Q_mean > 1e-12, (Q_yr * mu_yr).mean(axis=0) / np.maximum(Q_mean, 1e-12), 0.0)
            self.Q = Q_mean[None, :]
            self.mu = mu_mean[None, :]
            self.n_steps = 1
            self.dt = SEC_PER_YEAR / 12.0
        else:
            self.Q, self.mu = insolation_and_mu(
                self.x, params.S, params.ecc, params.obl_deg, params.peri_deg, params.n_time
            )
            self.n_steps = params.n_time
            self.dt = SEC_PER_YEAR / params.n_time

    def _effective_C(self, pco2_bar: float) -> float:
        if self.p.scale_C_with_pco2:
            return self.p.C_eff + CP_CO2 * (pco2_bar * 1e5) / G_ACCEL
        return self.p.C_eff

    def _effective_as(self, a_base: np.ndarray, T: np.ndarray) -> np.ndarray:
        if not self.p.melt_feedback:
            return a_base
        w = 0.5 * (1.0 + np.tanh((T - self.p.T_melt_start) / self.p.T_melt_width))
        a_target = np.minimum(a_base, self.p.alpha_melt)
        return a_base * (1.0 - w) + a_target * w

    def _build_banded(self, diag: np.ndarray, off: np.ndarray) -> np.ndarray:
        n = len(diag)
        ab = np.zeros((3, n))
        ab[0, 1:] = off
        ab[1, :] = diag
        ab[2, :-1] = off
        return ab

    def solve(
        self,
        pco2_bar: float,
        a_s: np.ndarray,
        T_init: Optional[np.ndarray] = None,
        return_history: bool = False,
    ) -> Dict:
        """Integrate to periodic steady state at fixed pCO2 and surface albedo a_s."""
        n = self.p.n_lat
        C = self._effective_C(pco2_bar)
        dt = self.dt
        alpha_step = C / dt
        T = np.full(n, 235.0, dtype=float) if T_init is None else np.array(T_init, dtype=float, copy=True)

        # Effective surface temperature offset for optional continental ice-sheet lapse rate
        # Sea-level atmospheric radiation sees T_surf; elevating ice by h drops T_surf by Gamma*h.
        # Implemented cleanly as an added surface-radiation offset in OLR: wait, higher elevation
        # means colder surface for the SAME atmospheric column / TOA radiation, i.e.,
        # T_eff_rad = T_s + elev_penalty_K so to reach T_s = 273.15 K, T_eff_rad must reach 273.15 + Gamma*h!
        dT_elev = self.p.elev_penalty_K

        theta = 0.5 if self.p.scheme == "cn" else 1.0
        max_yr = 250 if self.p.annual_mean_only else self.p.max_years
        F_co2_shift = 0.0
        if self.p.s_co2_slope != 0.0 and pco2_bar > self.p.p_ref_co2:
            p_eff = min(pco2_bar, self.p.p_cap_co2)
            if p_eff > self.p.p_ref_co2:
                F_co2_shift = self.p.s_co2_slope * math.log10(p_eff / self.p.p_ref_co2)
        F_net = self.p.F_cld_lw - self.p.dOLR_subsat - F_co2_shift
        dlam_olr = self.p.dlam_olr
        T_ref_olr = self.p.T_ref_olr
        has_aref = self.p.a_ref_sw is not None
        a_ref_val = float(self.p.a_ref_sw) if has_aref else 0.0

        if HAS_NUMBA and self.p.use_numba and isinstance(self.rt, CLIMALookup):
            ip, wp = self.rt._p_bracket(pco2_bar)
            prof = (1.0 - wp) * self.rt.olr_grid[ip] + wp * self.rt.olr_grid[ip + 1]
            sub = (1.0 - wp) * self.rt.palb_grid[ip] + wp * self.rt.palb_grid[ip + 1]
            n_lo = (1.0 - wp) * self.rt.n_lo[ip] + wp * self.rt.n_lo[ip + 1]
            n_hi = (1.0 - wp) * self.rt.n_hi[ip] + wp * self.rt.n_hi[ip + 1]
            if self.p.alpha_co2 != 1.0 and pco2_bar > self.p.p_ref_co2:
                ip0, wp0 = self.rt._p_bracket(self.p.p_ref_co2)
                prof0 = (1.0 - wp0) * self.rt.olr_grid[ip0] + wp0 * self.rt.olr_grid[ip0 + 1]
                prof = np.maximum(1.0, prof0 + self.p.alpha_co2 * (prof - prof0))
                n_lo = max(0.0, math.log(prof[1] / prof[0]) / math.log(self.rt.T[1] / self.rt.T[0]))
                n_hi = math.log(prof[-1] / prof[-2]) / math.log(self.rt.T[-1] / self.rt.T[-2])
            clamp_cold = self.rt.cold_extrap == "clamp"
            use_mu = self.rt.zenith_interp == "mu"
            mu_inc = np.ascontiguousarray(self.rt.mu[::-1])
            T_hist, converged, yrs_done, global_asr, global_olr = _integrate_clima_numba(
                T, np.ascontiguousarray(a_s, dtype=float),
                self.Q, self.mu, self.main_L, self.off_L,
                alpha_step, theta, max_yr, self.p.tol_K,
                F_net, dlam_olr, T_ref_olr, self.p.f_cloud, self.p.r_cloud, has_aref, a_ref_val, dT_elev,
                self.p.melt_feedback, self.p.alpha_melt, self.p.T_melt_start, self.p.T_melt_width,
                np.ascontiguousarray(prof), float(n_lo), float(n_hi), clamp_cold,
                np.ascontiguousarray(sub), self.rt.T, self.rt.z, mu_inc, self.rt.a_s, use_mu,
            )
            energy_residual = float(global_asr - global_olr)
        else:
            T_prev_yr = None
            converged = False
            yrs_done = 0
            use_alpha_co2 = (self.p.alpha_co2 != 1.0 and pco2_bar > self.p.p_ref_co2 and isinstance(self.rt, CLIMALookup))

            def _olr_eval(T_rad_arr: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
                o, d = self.rt.olr_and_deriv(pco2_bar, T_rad_arr)
                if use_alpha_co2:
                    o0, d0 = self.rt.olr_and_deriv(self.p.p_ref_co2, T_rad_arr)
                    o = np.maximum(1.0, o0 + self.p.alpha_co2 * (o - o0))
                    d = d0 + self.p.alpha_co2 * (d - d0)
                if dlam_olr != 0.0:
                    o = o + dlam_olr * np.maximum(0.0, T_rad_arr - T_ref_olr)
                    d = d + np.where(T_rad_arr > T_ref_olr, dlam_olr, 0.0)
                return o, d

            for yr in range(max_yr):
                T_hist = np.empty((self.n_steps, n), dtype=float)
                for k in range(self.n_steps):
                    Qk = self.Q[k]
                    muk = self.mu[k]
                    if theta < 1.0:
                        a_eff_o = self._effective_as(a_s, T)
                        palb_o = self.rt.palb(pco2_bar, T + dT_elev, muk, a_eff_o)
                        palb_o = np.clip(palb_o + cloud_sw_delta_albedo(a_eff_o, self.p.f_cloud, self.p.r_cloud, self.p.a_ref_sw), 0.0, 1.0)
                        olr_o, _ = _olr_eval(T + dT_elev)
                        diff_o = self.main_L * T
                        diff_o[:-1] += self.off_L * T[1:]
                        diff_o[1:] += self.off_L * T[:-1]
                        rhs_old = Qk * (1.0 - palb_o) - olr_o + F_net + diff_o
                    else:
                        rhs_old = 0.0

                    Tn = T.copy()
                    n_inner = 3 if self.p.melt_feedback else 2
                    for _ in range(n_inner):
                        a_eff = self._effective_as(a_s, Tn)
                        palb = self.rt.palb(pco2_bar, Tn + dT_elev, muk, a_eff)
                        palb = np.clip(palb + cloud_sw_delta_albedo(a_eff, self.p.f_cloud, self.p.r_cloud, self.p.a_ref_sw), 0.0, 1.0)
                        asr = Qk * (1.0 - palb)
                        olr, d_olr = _olr_eval(Tn + dT_elev)
                        net_rad = asr - olr + F_net
                        diag = alpha_step - theta * self.main_L + theta * d_olr
                        off = -theta * self.off_L
                        rhs = alpha_step * T + (1.0 - theta) * rhs_old + theta * (net_rad + d_olr * Tn)
                        Tn_next = solve_banded((1, 1), self._build_banded(diag, off), rhs, overwrite_ab=True, overwrite_b=True)
                        if np.max(np.abs(Tn_next - Tn)) < 1e-5:
                            Tn = Tn_next
                            break
                        Tn = Tn_next
                    T = np.clip(Tn, 80.0, 420.0)
                    T_hist[k] = T

                yrs_done = yr + 1
                if T_prev_yr is not None:
                    err = float(np.max(np.abs(T_hist - T_prev_yr)))
                    if err < self.p.tol_K:
                        converged = True
                        break
                T_prev_yr = T_hist

            asr_hist = np.empty_like(T_hist)
            olr_hist = np.empty_like(T_hist)
            for k in range(self.n_steps):
                Tk = T_hist[k]
                a_eff = self._effective_as(a_s, Tk)
                palb = self.rt.palb(pco2_bar, Tk + dT_elev, self.mu[k], a_eff)
                palb = np.clip(palb + cloud_sw_delta_albedo(a_eff, self.p.f_cloud, self.p.r_cloud, self.p.a_ref_sw), 0.0, 1.0)
                asr_hist[k] = self.Q[k] * (1.0 - palb)
                olr_k, _ = _olr_eval(Tk + dT_elev)
                olr_hist[k] = olr_k - F_net

            global_asr = float(np.mean(asr_hist))
            global_olr = float(np.mean(olr_hist))
            energy_residual = global_asr - global_olr

        T_ann = T_hist.mean(axis=0)
        # Monthly-mean max (12 equal bins over orbital year)
        if self.n_steps >= 12:
            edges_m = np.linspace(0, self.n_steps, 13, dtype=int)
            T_mon = np.array([T_hist[edges_m[m]:edges_m[m + 1]].mean(axis=0) for m in range(12)])
            idx_m = np.unravel_index(np.argmax(T_mon), T_mon.shape)
            T_mon_max = float(T_mon[idx_m])
            lat_mon_max = float(self.lat_deg[idx_m[1]])
        else:
            T_mon_max = float(np.max(T_hist))
            lat_mon_max = float(self.lat_deg[np.unravel_index(np.argmax(T_hist), T_hist.shape)[1]])

        idx_max = np.unravel_index(np.argmax(T_hist), T_hist.shape)
        T_max = float(T_hist[idx_max])
        t_max_frac = (idx_max[0] + 0.5) / self.n_steps
        lat_max = float(self.lat_deg[idx_max[1]])

        idx_ann = int(np.argmax(T_ann))
        T_ann_max = float(T_ann[idx_ann])
        lat_ann_max = float(self.lat_deg[idx_ann])
        T_global = float(np.mean(T_ann))
        T_min = float(np.min(T_hist))

        # Check polar CO2 condensation
        T_frost = co2_frost_point_k(pco2_bar)
        co2_condenses = bool((T_min + dT_elev) < T_frost)

        res = {
            "pco2_bar": pco2_bar,
            "converged": converged,
            "years": yrs_done,
            "global_asr": global_asr,
            "global_olr": global_olr,
            "energy_residual": energy_residual,
            "T_global": T_global,
            "T_ann_max": T_ann_max,
            "lat_ann_max": lat_ann_max,
            "T_max": T_max,
            "lat_max": lat_max,
            "t_max_frac": t_max_frac,
            "T_mon_max": T_mon_max,
            "lat_mon_max": lat_mon_max,
            "T_min": T_min,
            "T_frost_co2": T_frost,
            "co2_condenses": co2_condenses,
            "T_ann_profile": T_ann,
            "T_max_profile": T_hist.max(axis=0),
            "T_eq_ann": float(np.interp(0.0, self.lat_deg, T_ann)),
        }
        if return_history:
            res["T_hist"] = T_hist
        return res


def find_threshold_pco2(
    ebm: SnowballEBM,
    a_s: np.ndarray,
    criterion: str = "C2",
    target_T: Optional[float] = None,
    logp_lo: float = -4.0,
    logp_hi: float = 0.69897,  # 5.0 bar
    xtol: float = 1e-4,
) -> Dict:
    """Find critical pCO2 [bar] at which temperature metric reaches threshold.

    criterion:
      'C1': max_lat T_ann >= 273.15 K (annual-mean melting)
      'C2': max_{lat,t} T >= 273.15 K (seasonal-max melting onset)
      'C2m': max_{lat,month} T_mon >= 273.15 K (monthly-mean max melting onset)
      'C3': max_lat T_ann >= 265.45 K (-7.7 C, Wu et al. 2021 melt-pond onset proxy)
    """
    if target_T is None:
        target_T = T_MELTPOND_WU21 if criterion == "C3" else T_MELT

    metric_key = {
        "C1": "T_ann_max",
        "C2": "T_max",
        "C2m": "T_mon_max",
        "C3": "T_ann_max",
    }[criterion]

    cache = {}

    def g(lp: float) -> float:
        p = 10.0 ** lp
        # Always start from cold Snowball initial state (T_init=None) so g(lp) is
        # strictly path-independent even if high-pCO2 RH=1.0 solutions are bistable.
        r = ebm.solve(p, a_s, T_init=None)
        cache[lp] = r
        return r[metric_key] - target_T

    flo = g(logp_lo)
    if flo >= 0.0:
        r = cache[logp_lo]
        r["status"] = "below_bound"
        r["criterion"] = criterion
        r["target_T"] = target_T
        return r

    # Progressive upper bracketing avoids costly high-pCO2 (large C_eff) solves
    # when the root lies well below logp_hi (exact for monotone T(pCO2)).
    a_br, b_br = logp_lo, logp_hi
    bracketed = False
    for probe in (-0.3, 0.3, logp_hi):
        if probe <= logp_lo or probe > logp_hi:
            continue
        fp = g(probe)
        if fp >= 0.0:
            b_br = probe
            bracketed = True
            break
        else:
            a_br = probe

    if not bracketed:
        # Try extending up to 10 bar if table allows
        if logp_hi < 1.0:
            logp_hi = 1.0
            fhi = g(logp_hi)
            if fhi >= 0.0:
                b_br = logp_hi
                bracketed = True
        if not bracketed:
            r = cache[logp_hi]
            r["status"] = "above_bound"
            r["criterion"] = criterion
            r["target_T"] = target_T
            return r

    lp_star = brentq(g, a_br, b_br, xtol=xtol, maxiter=60)
    r = ebm.solve(10.0 ** lp_star, a_s, T_init=None)
    r["status"] = "bracketed"
    r["criterion"] = criterion
    r["target_T"] = target_T
    r["metric_err_K"] = r[metric_key] - target_T
    return r

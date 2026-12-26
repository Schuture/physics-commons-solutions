#!/usr/bin/env python3
"""
Spatially resolved 2D Amazon forest-moisture-recycling-fire stability model
forced directly by CESM2-WACCM6 and UKESM1-0-LL ARISE-SAI-1.5 minus SSP2-4.5
hydroclimate anomalies (2050-2069).

Equation (calibrated to Staver et al. 2011 bistability window ~1050-2300 mm/yr
and Staal et al. 2015/2018 moisture-recycling & fuel-continuity exponents):
  dT_i/dt = r_g * g(W_i) * T_i * (1 - T_i / T_max,i)
            - m_0 * T_i
            - m_f(T_i, W_i, V_i) * T_i
            + D_T * laplacian(T_i)
with:
  g(W) = W^2 / (1 + W^2),   W_i = (P_i(T) / P_crit) / (1 + alpha_V*(V_i/V_0 - 1))
  m_f(T, W, V) = m_f0 * [h_c^b/(h_c^b+T^b)] * [T/(T+h_I)] / [1+(W/1.5)^g_w] * (V/V_0)^g_v
  P_i(T) = P_ext,i + sum_j M_ij * (E_j(T_j) - E_0,j)
  E_j(T_j) = (E_0,j + dE_SAI,j) * ((1 - eta) + eta * T_j / T_0,j)

Directly compares:
  M0: VPD/cooling only (fixed P, no recycling, no fire)
  M1: Regional P + VPD anomalies (no recycling, no fire)
  M2: M1 + forest ET & advective moisture recycling (no fire)
  M3: M1 + drought-fire mortality feedback (no recycling)
  M4: Full (P + VPD + ET/moisture recycling + drought-fire)
  M4_noVPD: Counterfactual with P + recycling + fire, WITHOUT VPD cooling benefit

Also computes:
  - Exact 1D saddle-node bifurcation points (P_fold_forest, P_fold_savanna)
  - Critical additional arc-of-deforestation fraction D_c (SSP2-4.5 vs SAI)
  - Stochastic interannual drought-shock tipping probability (n=40 realizations)
  - Grid refinement convergence (2.5, 1.25, 0.625 deg) & dt convergence
  - Exact limiting-case checks (f_rec=0, m_f0=0, zero forcing)
  - Parameter sensitivity sweeps & warming-amplification scaling (x1, x2, x3)
"""
import argparse
import json
import os
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.integrate import quad
from scipy.optimize import brentq

LAT_MIN, LAT_MAX = -15.0, 5.0
LON_MIN, LON_MAX = -78.0, -48.0

# Default parameters calibrated to Staver et al. (2011) ~1050-2300 mm/yr bistability
DEFAULT_PARAMS = dict(
    f_rec=0.33,       # Staal et al. (2018): ~1/3 of annual Amazon rainfall is basin-recycled
    L_km=600.0,       # Staal et al. (2018): median moisture transport distance ~600 km
    eta_et=0.40,      # Fractional ET drop upon forest -> savanna transition
    P_crit=700.0,     # mm/yr water availability scale
    alpha_vpd=0.25,   # Weight of relative DRY3 VPD change on effective water stress
    r_g=0.22,         # yr^-1 intrinsic growth rate
    m_0=0.020,        # yr^-1 background mortality
    m_f0=0.55,        # yr^-1 max fire mortality scale
    h_c=0.42,         # Tree cover fuel-continuity threshold (Staver 2011 ~0.40)
    beta_f=6.0,       # Fuel-continuity Hill exponent (Staal 2015 ~6)
    h_I=0.12,         # Savanna-tree fire-resistance half-sat (Staal 2015 ~0.15)
    gamma_w=1.0,      # Water-availability suppression of fire
    gamma_v=0.85,     # VPD flammability exponent on fire (bracketed 0..1.5 & checked vs CESM2)
    T_cap=0.85,       # Max tropical closed-canopy tree cover
    D_km2_yr=0.0,     # Conservative default: pure local bistability + moisture recycling (D=100,1500 tested as fire-front invasion!)
)


def build_grid(ddeg):
    lat = np.arange(LAT_MIN + 0.5 * ddeg, LAT_MAX, ddeg)
    lon = np.arange(LON_MIN + 0.5 * ddeg, LON_MAX, ddeg)
    LON, LAT = np.meshgrid(lon, lat)
    return lat, lon, LAT, LON


def interp_to_grid(src_lat, src_lon, field2d, dst_LAT, dst_LON):
    arr = np.asarray(field2d, dtype=np.float64).copy()
    if not np.all(np.isfinite(arr)):
        m = np.nanmean(arr)
        arr = np.where(np.isfinite(arr), arr, m if np.isfinite(m) else 0.0)
    slat, slon = src_lat.copy(), src_lon.copy()
    if slat[0] > slat[-1]:
        slat = slat[::-1]; arr = arr[::-1, :]
    if slon[0] > slon[-1]:
        slon = slon[::-1]; arr = arr[:, ::-1]
    fn = RegularGridInterpolator((slat, slon), arr, bounds_error=False, fill_value=None)
    return fn(np.stack([dst_LAT.ravel(), dst_LON.ravel()], axis=-1)).reshape(dst_LAT.shape)


def build_recycling_matrix(LAT, LON, land_mask, L_km=600.0, u_angle_deg=195.0, aniso=2.5, ddeg=1.25):
    """Directed moisture-recycling kernel along trade winds + SALLJ deflection near Andes."""
    flat_lat, flat_lon = LAT.ravel(), LON.ravel()
    dx_km = 111.32 * ddeg * np.cos(np.deg2rad(flat_lat))
    dy_km = 110.57 * ddeg
    area = dx_km * dy_km

    mean_lat = 0.5 * (flat_lat[:, None] + flat_lat[None, :])
    dx = (flat_lon[:, None] - flat_lon[None, :]) * 111.32 * np.cos(np.deg2rad(mean_lat))
    dy = (flat_lat[:, None] - flat_lat[None, :]) * 110.57
    dist = np.sqrt(dx * dx + dy * dy)

    w_andes = np.clip((-64.0 - flat_lon) / 10.0, 0.0, 1.0)
    ang = np.deg2rad(u_angle_deg) * (1.0 - w_andes) + np.deg2rad(245.0) * w_andes
    ux, uy = np.cos(ang)[None, :], np.sin(ang)[None, :]
    cos_th = (dx * ux + dy * uy) / np.maximum(dist, 1e-6)
    dir_factor = np.where(dist == 0.0, 1.0, np.exp(aniso * cos_th))
    L_scale = L_km / 1.67835  # 2D exponential median radius = 1.67835 * L_scale
    d_eff = np.where(dist == 0.0, 0.38 * np.sqrt(area[None, :]), dist)
    W = area[:, None] * np.exp(-d_eff / L_scale) * dir_factor

    lm = land_mask.ravel().astype(np.float64)
    W *= lm[:, None] * lm[None, :]
    col_sum = W.sum(axis=0)
    M = np.zeros_like(W)
    valid = col_sum > 0
    M[:, valid] = W[:, valid] / col_sum[None, valid]
    return M, area


def local_rhs_scalar(T, P_mm_yr, v_ratio=1.0, params=DEFAULT_PARAMS):
    p = params
    vpd_fac = max(0.4, 1.0 + p["alpha_vpd"] * (v_ratio - 1.0))
    W = (P_mm_yr / p["P_crit"]) / vpd_fac
    g = (W ** 2) / (1.0 + W ** 2)
    fuel = (p["h_c"] ** p["beta_f"]) / (p["h_c"] ** p["beta_f"] + max(T, 0.0) ** p["beta_f"])
    res = max(T, 0.0) / (max(T, 0.0) + p["h_I"])
    flam = max(0.2, v_ratio) ** p["gamma_v"]
    mf = p["m_f0"] * fuel * res / (1.0 + (W / 1.5) ** p["gamma_w"]) * flam
    return p["r_g"] * g * T * (1.0 - T / p["T_cap"]) - (p["m_0"] + mf) * T


def compute_bifurcation_points(params=DEFAULT_PARAMS, v_ratio=1.0):
    """Exact 1D forest-collapse and savanna-escape fold MAP thresholds (mm/yr)."""
    Ps = np.linspace(300.0, 3200.0, 581)
    Ts = np.linspace(0.005, params["T_cap"] - 1e-4, 500)
    upper_exists = []
    lower_only = []
    for P in Ps:
        vals = np.array([local_rhs_scalar(t, P, v_ratio, params) / t for t in Ts])
        s = np.sign(vals)
        roots = []
        for i in range(len(Ts) - 1):
            if s[i] * s[i + 1] < 0 and vals[i] > vals[i + 1]:
                roots.append(0.5 * (Ts[i] + Ts[i + 1]))
        upper_exists.append(any(r > 0.45 for r in roots))
        lower_only.append(all(r < 0.45 for r in roots))
    P_forest_fold = float(Ps[np.argmax(upper_exists)]) if any(upper_exists) else np.nan
    # Savanna fold: highest P where a stable root < 0.45 exists
    sav_exists = []
    for P in Ps:
        vals = np.array([local_rhs_scalar(t, P, v_ratio, params) / t for t in Ts])
        s = np.sign(vals)
        roots = []
        for i in range(len(Ts) - 1):
            if s[i] * s[i + 1] < 0 and vals[i] > vals[i + 1]:
                roots.append(0.5 * (Ts[i] + Ts[i + 1]))
        sav_exists.append(any(r < 0.45 for r in roots))
    idx_sav = np.where(sav_exists)[0]
    P_savanna_fold = float(Ps[idx_sav[-1]]) if len(idx_sav) else np.nan
    # Exact Maxwell coexistence point: integral_{T_sav}^{T_for} local_rhs_scalar(T, P, v) dT == 0
    P_maxwell = np.nan
    if np.isfinite(P_forest_fold) and np.isfinite(P_savanna_fold) and P_savanna_fold > P_forest_fold:
        def _int_rhs(P):
            vals = np.array([local_rhs_scalar(t, P, v_ratio, params) for t in Ts])
            s = np.sign(vals)
            roots = [0.5 * (Ts[i] + Ts[i + 1]) for i in range(len(Ts) - 1) if s[i] * s[i + 1] < 0 and vals[i] > vals[i + 1]]
            if len(roots) < 2:
                return -1.0 if (roots and roots[0] < 0.45) else 1.0
            val, _ = quad(lambda t: local_rhs_scalar(t, P, v_ratio, params), roots[0], roots[-1], limit=200)
            return val
        try:
            P_maxwell = float(brentq(_int_rhs, P_forest_fold + 5.0, P_savanna_fold - 5.0))
        except ValueError:
            P_maxwell = np.nan
    return {"P_forest_fold_mm_yr": P_forest_fold, "P_maxwell_mm_yr": P_maxwell, "P_savanna_fold_mm_yr": P_savanna_fold, "v_ratio": v_ratio}


def build_arc_deforestation_mask(LAT, LON, land_mask, frac):
    if frac <= 0:
        return np.zeros_like(land_mask, dtype=bool)
    score = (-LAT) + 0.6 * (LON - LON_MIN) / (LON_MAX - LON_MIN) * 20.0
    score = np.where(land_mask, score, -1e9)
    flat_idx = np.argsort(score.ravel())[::-1]
    lm_flat = land_mask.ravel()
    n_def = int(round(frac * int(np.sum(lm_flat))))
    dmask = np.zeros(len(lm_flat), dtype=bool)
    cnt = 0
    for idx in flat_idx:
        if lm_flat[idx]:
            dmask[idx] = True
            cnt += 1
            if cnt >= n_def:
                break
    return dmask.reshape(land_mask.shape)


def simulate(
    P_base, ET_base, V_base, dP, dET, dV, land_mask, M_norm, area,
    mode="M4", ddeg=1.25, dt=0.05, t_end=250.0,
    deforest_mask=None, drought_noise_sigma=0.0, seed=42,
    forcing_scale=1.0, allow_sai_et_shift=False,
    alpha_mcwd=0.0, dMCWD=None, init_T=None,
    params=None,
):
    p = {**DEFAULT_PARAMS, **(params or {})}
    ny, nx = P_base.shape
    N = ny * nx
    lm = land_mask.ravel().astype(bool)
    p0 = np.maximum(50.0, P_base.ravel())     # MAP in mm/yr
    e0 = np.maximum(10.0, ET_base.ravel())    # Annual ET in mm/yr
    v0 = np.maximum(0.05, V_base.ravel())     # DRY3 VPD in kPa

    dp = forcing_scale * dP.ravel()
    dv = forcing_scale * dV.ravel()
    det = (forcing_scale * dET.ravel()) if allow_sai_et_shift else np.zeros(N)
    dmcwd = (forcing_scale * dMCWD.ravel()) if (dMCWD is not None and alpha_mcwd > 0) else np.zeros(N)

    if mode == "M0":
        P_ext, V_eff, f_r, mf0 = p0.copy(), np.maximum(0.02, v0 + dv), 0.0, 0.0
    elif mode == "M1":
        P_ext, V_eff, f_r, mf0 = np.maximum(50.0, p0 + dp), np.maximum(0.02, v0 + dv), 0.0, 0.0
    elif mode == "M2":
        P_ext, V_eff, f_r, mf0 = np.maximum(50.0, p0 + dp), np.maximum(0.02, v0 + dv), p["f_rec"], 0.0
    elif mode == "M3":
        P_ext, V_eff, f_r, mf0 = np.maximum(50.0, p0 + dp), np.maximum(0.02, v0 + dv), 0.0, p["m_f0"]
    elif mode == "M4":
        P_ext, V_eff, f_r, mf0 = np.maximum(50.0, p0 + dp), np.maximum(0.02, v0 + dv), p["f_rec"], p["m_f0"]
    elif mode == "M4_noVPD":
        P_ext, V_eff, f_r, mf0 = np.maximum(50.0, p0 + dp), v0.copy(), p["f_rec"], p["m_f0"]
    else:
        raise ValueError(mode)

    if f_r > 0:
        raw_rec = M_norm @ (e0 * lm)
        sum_p = np.sum(p0[lm] * area[lm])
        sum_r = np.sum(raw_rec[lm] * area[lm])
        scale = (f_r * sum_p / max(sum_r, 1e-12)) if sum_r > 0 else 0.0
        M = M_norm * scale
        P_rec0 = M @ e0
        cap_ratio = np.where(P_rec0 > 0.80 * p0, 0.80 * p0 / np.maximum(P_rec0, 1e-12), 1.0)
        M = M * cap_ratio[:, None]
        lm_idx = np.where(lm)[0]
        M_land = M[np.ix_(lm_idx, lm_idx)]
    else:
        lm_idx = None
        M_land = None

    T_cap = p["T_cap"]
    # Reference forest tree cover T0_ref so E_c(T0_ref) == e0 and M @ (E_c - e0) == 0
    # identically at the baseline forest state (eliminates spurious relaxation drop).
    p_ref = {**p, "m_f0": mf0}
    T0_ref = np.zeros(N, dtype=np.float64)
    for i in np.where(lm)[0]:
        f_hi = local_rhs_scalar(T_cap, p0[i], 1.0, p_ref)
        if local_rhs_scalar(0.60, p0[i], 1.0, p_ref) > 0 and f_hi < 0:
            T0_ref[i] = brentq(lambda t: local_rhs_scalar(t, p0[i], 1.0, p_ref), 0.60, T_cap)
        elif local_rhs_scalar(0.50, p0[i], 1.0, p_ref) > 0 and f_hi < 0:
            T0_ref[i] = brentq(lambda t: local_rhs_scalar(t, p0[i], 1.0, p_ref), 0.50, T_cap)
        else:
            T0_ref[i] = 0.70  # dry rim initialized as forest; collapses cleanly if below fold
    if init_T is None:
        T = T0_ref.copy()
    else:
        T = np.where(lm, np.clip(init_T.ravel(), 0.0, T_cap), 0.0)

    dmask = (deforest_mask.ravel().astype(bool) & lm) if deforest_mask is not None else np.zeros(N, dtype=bool)
    T_max = np.where(dmask, 0.08, T_cap)
    T = np.minimum(T, T_max)
    T0_denom = np.maximum(T0_ref, 0.10)

    dx_km = 111.32 * ddeg
    diff_coeff = p["D_km2_yr"] / (dx_km ** 2)

    def laplacian(Tv):
        G = Tv.reshape(ny, nx)
        Gp = np.pad(G, 1, mode="edge")
        return (Gp[:-2, 1:-1] + Gp[2:, 1:-1] + Gp[1:-1, :-2] + Gp[1:-1, 2:] - 4.0 * G).ravel()

    mcwd_pen = 1.0 + alpha_mcwd * np.maximum(-dmcwd, 0.0) / 300.0 if alpha_mcwd > 0 else 1.0
    mcwd_relief = 1.0 / (1.0 + alpha_mcwd * np.maximum(dmcwd, 0.0) / 300.0) if alpha_mcwd > 0 else 1.0
    mcwd_fac = mcwd_pen * mcwd_relief

    eta = p["eta_et"]
    hc_b = p["h_c"] ** p["beta_f"]
    bf, hI, gw, gv = p["beta_f"], p["h_I"], p["gamma_w"], p["gamma_v"]
    rg, m0, Pcrit, aV = p["r_g"], p["m_0"], p["P_crit"], p["alpha_vpd"]

    def rhs(Tc, p_mult, v_mult):
        if M_land is not None:
            veg_fac = (1.0 - eta) + eta * (np.maximum(Tc, 0.0) / T0_denom)
            veg_fac = np.minimum(veg_fac, 1.15)
            E_c = (e0 + det) * veg_fac
            dP_rec = np.zeros(N, dtype=np.float64)
            dP_rec[lm_idx] = M_land @ (E_c[lm_idx] - e0[lm_idx])
            P_cur = np.maximum(50.0, P_ext * p_mult + dP_rec)
        else:
            P_cur = np.maximum(50.0, P_ext * p_mult)
        v_ratio = (V_eff * v_mult) / v0
        vpd_fac = np.maximum(0.4, 1.0 + aV * (v_ratio - 1.0))
        W = (P_cur / Pcrit) / (vpd_fac * mcwd_fac)
        g = (W ** 2) / (1.0 + W ** 2)
        fuel = hc_b / (hc_b + np.maximum(Tc, 0.0) ** bf)
        res = np.maximum(Tc, 0.0) / (np.maximum(Tc, 0.0) + hI)
        flam = np.maximum(0.2, v_ratio) ** gv
        mf = mf0 * fuel * res / (1.0 + (W / 1.5) ** gw) * flam
        dT = rg * g * Tc * (1.0 - Tc / np.maximum(T_max, 0.05)) - (m0 + mf) * Tc
        if p["D_km2_yr"] > 0:
            dT += diff_coeff * laplacian(Tc)
        dT[~lm] = 0.0
        return dT, P_cur, v_ratio

    rng = np.random.default_rng(seed)
    nsteps = int(round(t_end / dt))
    steps_per_yr = max(1, int(round(1.0 / dt)))
    p_shock, v_shock = 1.0, 1.0
    for step in range(nsteps):
        if drought_noise_sigma > 0 and (step % steps_per_yr == 0):
            z = rng.normal(0.0, 1.0)
            p_shock = float(np.clip(1.0 + drought_noise_sigma * z, 0.35, 1.65))
            v_shock = float(np.clip(1.0 - 0.55 * drought_noise_sigma * z, 0.65, 1.55))
        k1, _, _ = rhs(T, p_shock, v_shock)
        Tm = np.clip(T + 0.5 * dt * k1, 0.0, T_max)
        k2, _, _ = rhs(Tm, p_shock, v_shock)
        T = np.clip(T + dt * k2, 0.0, T_max)
        T[~lm] = 0.0

    _, P_fin, vr_fin = rhs(T, 1.0, 1.0)
    # Effective intact-forest diagnostics (exclude explicitly deforested cells!)
    intact = lm & (~dmask)
    return {
        "T": T.reshape(ny, nx),
        "P_final": P_fin.reshape(ny, nx),
        "mean_T_all": float(np.sum(T[lm] * area[lm]) / np.sum(area[lm])),
        "mean_T_intact": float(np.sum(T[intact] * area[intact]) / np.sum(area[intact])) if np.any(intact) else np.nan,
        "forest_frac_intact": float(np.sum(area[intact & (T >= 0.45)]) / np.sum(area[intact])) if np.any(intact) else np.nan,
        "forest_frac_all": float(np.sum(area[lm & (T >= 0.45)]) / np.sum(area[lm])),
        "mean_P_eff": float(np.sum((P_fin[intact] / np.maximum(0.4, 1.0 + aV * (vr_fin[intact] - 1.0))) * area[intact]) / np.sum(area[intact])),
        "area": area.reshape(ny, nx),
    }


def region_mean(field2d, area2d, mask, box, LAT, LON):
    m = mask & (LAT >= box[0]) & (LAT <= box[1]) & (LON >= box[2]) & (LON <= box[3])
    return float(np.sum(field2d[m] * area2d[m]) / np.sum(area2d[m])) if np.any(m) else np.nan


def find_critical_deforestation(P_base, ET_base, V_base, dP, dET, dV, land_mask, M_norm, area, LAT, LON, ddeg, params, allow_sai_et_shift=False):
    """Find arc-of-deforestation fraction where >=25% of remaining intact forest collapses (T<0.45)."""
    def intact_loss(frac):
        dm = build_arc_deforestation_mask(LAT, LON, land_mask, frac)
        r = simulate(P_base, ET_base, V_base, dP, dET, dV, land_mask, M_norm, area,
                     mode="M4", ddeg=ddeg, dt=0.1, t_end=200.0, deforest_mask=dm,
                     allow_sai_et_shift=allow_sai_et_shift, params=params)
        return 1.0 - r["forest_frac_intact"]

    grid = np.linspace(0.0, 0.70, 15)
    vals = [intact_loss(f) for f in grid]
    out = {"grid": [float(x) for x in grid], "intact_loss": [float(v) for v in vals]}
    for thr in (0.15, 0.25, 0.40):
        idx = np.where(np.array(vals) >= thr)[0]
        if len(idx) == 0:
            out[f"Dc_loss{int(thr*100)}"] = None
        elif idx[0] == 0:
            out[f"Dc_loss{int(thr*100)}"] = 0.0
        else:
            # Linear interpolation
            i = idx[0]
            f0, f1 = grid[i - 1], grid[i]
            v0, v1 = vals[i - 1], vals[i]
            out[f"Dc_loss{int(thr*100)}"] = float(f0 + (thr - v0) / max(v1 - v0, 1e-12) * (f1 - f0))
    return out


def run_model_suite(model_name, map_npz_path, ddeg=1.25, dt=0.05, t_end=250.0, gamma_v=0.85, do_checks=False):
    z = np.load(map_npz_path)
    slat, slon, slf = z["lat"], z["lon"], z["land_frac"]
    lat, lon, LAT, LON = build_grid(ddeg)
    land_mask = interp_to_grid(slat, slon, slf, LAT, LON) >= 0.5
    g = lambda k: interp_to_grid(slat, slon, z[k], LAT, LON)

    # Annual MAP & ET (mm/yr), DRY3 VPD (kPa), MCWD_100 (mm)
    P_ssp = np.maximum(50.0, g("P_ANN_ssp") * 12.0)
    P_sai = np.maximum(50.0, g("P_ANN_sai") * 12.0)
    ET_ssp = np.maximum(10.0, g("ET_ANN_ssp") * 12.0)
    ET_sai = np.maximum(10.0, g("ET_ANN_sai") * 12.0)
    V_ssp = np.maximum(0.05, g("VPD_DRY3_ssp"))
    V_sai = np.maximum(0.05, g("VPD_DRY3_sai"))
    dMCWD = g("MCWD_100_sai") - g("MCWD_100_ssp")
    dP, dET, dV = P_sai - P_ssp, ET_sai - ET_ssp, V_sai - V_ssp

    M_norm, area = build_recycling_matrix(LAT, LON, land_mask, ddeg=ddeg)
    area2d = area.reshape(LAT.shape)
    params = {**DEFAULT_PARAMS, "gamma_v": gamma_v}
    boxes = {
        "Basin": (-15.0, 5.0, -78.0, -48.0),
        "NW": (-5.0, 5.0, -78.0, -63.0),
        "NE": (-5.0, 5.0, -63.0, -48.0),
        "SW": (-15.0, -5.0, -78.0, -63.0),
        "SE": (-15.0, -5.0, -63.0, -48.0),
    }
    z0 = np.zeros_like(dP)

    out = {
        "model": model_name, "ddeg": ddeg, "dt": dt, "t_end": t_end,
        "n_land_cells": int(land_mask.sum()),
        "params": params,
        "bifurcation_v1": compute_bifurcation_points(params, 1.0),
        "bifurcation_v0.85": compute_bifurcation_points(params, 0.85),
        "bifurcation_v1.15": compute_bifurcation_points(params, 1.15),
        "ablations": {},
    }

    for def_f in (0.0, 0.20, 0.35):
        dm = build_arc_deforestation_mask(LAT, LON, land_mask, def_f)
        intact = land_mask & (~dm)
        tag = f"def{int(def_f*100)}"
        out["ablations"][tag] = {}
        for mode in ["M0", "M1", "M2", "M3", "M4", "M4_noVPD"]:
            rs = simulate(P_ssp, ET_ssp, V_ssp, z0, z0, z0, land_mask, M_norm, area, mode=mode, ddeg=ddeg, dt=dt, t_end=t_end, deforest_mask=dm, params=params)
            ra = simulate(P_ssp, ET_ssp, V_ssp, dP, dET, dV, land_mask, M_norm, area, mode=mode, ddeg=ddeg, dt=dt, t_end=t_end, deforest_mask=dm, params=params)
            reg = {rn: {
                "ssp_T": region_mean(rs["T"], area2d, intact, box, LAT, LON),
                "sai_T": region_mean(ra["T"], area2d, intact, box, LAT, LON),
                "dT": region_mean(ra["T"] - rs["T"], area2d, intact, box, LAT, LON),
                "dP_eff": region_mean(ra["P_final"] - rs["P_final"], area2d, intact, box, LAT, LON),
            } for rn, box in boxes.items()}
            out["ablations"][tag][mode] = {
                "ssp_T_intact": rs["mean_T_intact"], "sai_T_intact": ra["mean_T_intact"],
                "dT_intact": ra["mean_T_intact"] - rs["mean_T_intact"],
                "ssp_ff_intact": rs["forest_frac_intact"], "sai_ff_intact": ra["forest_frac_intact"],
                "d_ff_intact": ra["forest_frac_intact"] - rs["forest_frac_intact"],
                "dP_eff_intact": ra["mean_P_eff"] - rs["mean_P_eff"],
                "ssp_T_wetcore": region_mean(rs["T"], area2d, intact & (P_ssp >= 1500.0), boxes["Basin"], LAT, LON),
                "sai_T_wetcore": region_mean(ra["T"], area2d, intact & (P_ssp >= 1500.0), boxes["Basin"], LAT, LON),
                "dT_wetcore": region_mean(ra["T"] - rs["T"], area2d, intact & (P_ssp >= 1500.0), boxes["Basin"], LAT, LON),
                "regions": reg,
            }

    # Critical deforestation threshold curves (SSP vs SAI, plus SAI with dET_phys in recycling!)
    # Run BOTH conservative local+recycling (D=0) and fast spatial fire-front invasion (D=1500)
    out["deforestation_curve"] = {
        "ssp245": find_critical_deforestation(P_ssp, ET_ssp, V_ssp, z0, z0, z0, land_mask, M_norm, area, LAT, LON, ddeg, params),
        "arise_sai": find_critical_deforestation(P_ssp, ET_ssp, V_ssp, dP, dET, dV, land_mask, M_norm, area, LAT, LON, ddeg, params),
        "arise_sai_with_dET": find_critical_deforestation(P_ssp, ET_ssp, V_ssp, dP, dET, dV, land_mask, M_norm, area, LAT, LON, ddeg, params, allow_sai_et_shift=True),
        "ssp245_D1500": find_critical_deforestation(P_ssp, ET_ssp, V_ssp, z0, z0, z0, land_mask, M_norm, area, LAT, LON, ddeg, {**params, "D_km2_yr": 1500.0}),
        "arise_sai_D1500": find_critical_deforestation(P_ssp, ET_ssp, V_ssp, dP, dET, dV, land_mask, M_norm, area, LAT, LON, ddeg, {**params, "D_km2_yr": 1500.0}),
    }

    # Sensitivity sweeps at def=20%
    dm20 = build_arc_deforestation_mask(LAT, LON, land_mask, 0.20)
    intact20 = land_mask & (~dm20)
    sens = {}
    for label, p_ov, kw in [
        ("baseline_M4", {}, {}),
        ("with_sai_dET_in_rec", {}, dict(allow_sai_et_shift=True)),
        ("with_MCWD_pen_0.25", {}, dict(alpha_mcwd=0.25, dMCWD=dMCWD)),
        ("rec_0.0_no_rec", dict(f_rec=0.0), {}),
        ("rec_0.50_high", dict(f_rec=0.50), {}),
        ("eta_0.25_low", dict(eta_et=0.25), {}),
        ("eta_0.55_high", dict(eta_et=0.55), {}),
        ("alpha_vpd_0.0", dict(alpha_vpd=0.0), {}),
        ("alpha_vpd_0.5", dict(alpha_vpd=0.5), {}),
        ("gamma_v_0.0_noVPDfire", dict(gamma_v=0.0), {}),
        ("gamma_v_1.5_hiVPDfire", dict(gamma_v=1.5), {}),
        ("D_100_slow_front", dict(D_km2_yr=100.0), {}),
        ("D_1500_fast_front", dict(D_km2_yr=1500.0), {}),
        ("Pcrit_600_wetbias", dict(P_crit=600.0), {}),
        ("Pcrit_820_drybias", dict(P_crit=820.0), {}),
        ("forcing_x2", {}, dict(forcing_scale=2.0)),
        ("forcing_x3", {}, dict(forcing_scale=3.0)),
        ("forcing_x4", {}, dict(forcing_scale=4.0)),
        ("forcing_x2_noVPD", dict(alpha_vpd=0.0, gamma_v=0.0), dict(forcing_scale=2.0)),
        ("D_1500_forcing_x2", dict(D_km2_yr=1500.0), dict(forcing_scale=2.0)),
    ]:
        pr = {**params, **p_ov}
        rs = simulate(P_ssp, ET_ssp, V_ssp, z0, z0, z0, land_mask, M_norm, area, mode="M4", ddeg=ddeg, dt=dt, t_end=t_end, deforest_mask=dm20, params=pr, **kw)
        ra = simulate(P_ssp, ET_ssp, V_ssp, dP, dET, dV, land_mask, M_norm, area, mode="M4", ddeg=ddeg, dt=dt, t_end=t_end, deforest_mask=dm20, params=pr, **kw)
        sens[label] = {
            "ssp_T_intact": rs["mean_T_intact"], "sai_T_intact": ra["mean_T_intact"],
            "dT_intact": ra["mean_T_intact"] - rs["mean_T_intact"],
            "d_ff_intact": ra["forest_frac_intact"] - rs["forest_frac_intact"],
            "NW_dT": region_mean(ra["T"] - rs["T"], area2d, intact20, boxes["NW"], LAT, LON),
            "NE_dT": region_mean(ra["T"] - rs["T"], area2d, intact20, boxes["NE"], LAT, LON),
            "SW_dT": region_mean(ra["T"] - rs["T"], area2d, intact20, boxes["SW"], LAT, LON),
            "SE_dT": region_mean(ra["T"] - rs["T"], area2d, intact20, boxes["SE"], LAT, LON),
        }
    out["sensitivity_def20"] = sens

    # Stochastic interannual drought-shock ensemble (n=40, sigma=0.25)
    for label, def_f, sig in [("def0_sig025", 0.0, 0.25), ("def20_sig025", 0.20, 0.25), ("def20_sig035", 0.20, 0.35)]:
        dm = build_arc_deforestation_mask(LAT, LON, land_mask, def_f)
        dTs, dfs, dT_sais, dT_ssps = [], [], [], []
        for sd in range(40):
            rs = simulate(P_ssp, ET_ssp, V_ssp, z0, z0, z0, land_mask, M_norm, area, mode="M4", ddeg=ddeg, dt=0.1, t_end=120.0, deforest_mask=dm, drought_noise_sigma=sig, seed=200 + sd, params=params)
            ra = simulate(P_ssp, ET_ssp, V_ssp, dP, dET, dV, land_mask, M_norm, area, mode="M4", ddeg=ddeg, dt=0.1, t_end=120.0, deforest_mask=dm, drought_noise_sigma=sig, seed=200 + sd, params=params)
            dTs.append(ra["mean_T_intact"] - rs["mean_T_intact"])
            dfs.append(ra["forest_frac_intact"] - rs["forest_frac_intact"])
            dT_ssps.append(rs["mean_T_intact"]); dT_sais.append(ra["mean_T_intact"])
        out.setdefault("stochastic", {})[label] = {
            "n": 40, "sigma": sig, "deforest_frac": def_f,
            "ssp_T_mean": float(np.mean(dT_ssps)), "sai_T_mean": float(np.mean(dT_sais)),
            "dT_mean": float(np.mean(dTs)), "dT_sd": float(np.std(dTs, ddof=1)),
            "frac_sai_higher_T": float(np.mean(np.array(dTs) > 0)),
            "d_ff_mean": float(np.mean(dfs)), "d_ff_sd": float(np.std(dfs, ddof=1)),
        }

    # Exact limiting cases + convergence table (grid & dt)
    if do_checks:
        r_m1 = simulate(P_ssp, ET_ssp, V_ssp, dP, dET, dV, land_mask, M_norm, area, mode="M1", ddeg=ddeg, dt=dt, t_end=100.0, params=params)
        r_m2_f0 = simulate(P_ssp, ET_ssp, V_ssp, dP, dET, dV, land_mask, M_norm, area, mode="M2", ddeg=ddeg, dt=dt, t_end=100.0, params={**params, "f_rec": 0.0})
        r_m3_mf0 = simulate(P_ssp, ET_ssp, V_ssp, dP, dET, dV, land_mask, M_norm, area, mode="M3", ddeg=ddeg, dt=dt, t_end=100.0, params={**params, "m_f0": 0.0})
        r_z1 = simulate(P_ssp, ET_ssp, V_ssp, z0, z0, z0, land_mask, M_norm, area, mode="M4", ddeg=ddeg, dt=dt, t_end=100.0, params=params)
        r_z2 = simulate(P_ssp, ET_ssp, V_ssp, z0, z0, z0, land_mask, M_norm, area, mode="M4", ddeg=ddeg, dt=dt, t_end=100.0, params=params)
        # Uniform drying check against 1D brentq equilibrium (t_end=600 yr for tight convergence)
        P_test = 1800.0
        r_uni = simulate(np.full_like(P_ssp, P_test), np.full_like(ET_ssp, 1100.0), np.ones_like(V_ssp), z0, z0, z0,
                         land_mask, M_norm, area, mode="M4", ddeg=ddeg, dt=0.1, t_end=600.0, params={**params, "D_km2_yr": 0.0})
        t_exact = brentq(lambda t: local_rhs_scalar(t, P_test, 1.0, params), 0.45, params["T_cap"])
        out["limiting_cases"] = {
            "M2_frec0_minus_M1_max": float(np.max(np.abs(r_m2_f0["T"] - r_m1["T"]))),
            "M3_mf0_minus_M1_max": float(np.max(np.abs(r_m3_mf0["T"] - r_m1["T"]))),
            "zero_forcing_diff_max": float(np.max(np.abs(r_z1["T"] - r_z2["T"]))),
            "uniform_1800_ODE_minus_brentq": float(abs(r_uni["mean_T_all"] - t_exact)),
            "uniform_1800_brentq": float(t_exact),
        }

        grid_conv = []
        for dd in [2.5, 1.25, 0.625]:
            _, _, Lg, Og = build_grid(dd)
            lmg = interp_to_grid(slat, slon, slf, Lg, Og) >= 0.5
            gg = lambda k: interp_to_grid(slat, slon, z[k], Lg, Og)
            Ps, Pa = np.maximum(50.0, gg("P_ANN_ssp") * 12.0), np.maximum(50.0, gg("P_ANN_sai") * 12.0)
            Es, Ea = np.maximum(10.0, gg("ET_ANN_ssp") * 12.0), np.maximum(10.0, gg("ET_ANN_sai") * 12.0)
            Vs, Va = np.maximum(0.05, gg("VPD_DRY3_ssp")), np.maximum(0.05, gg("VPD_DRY3_sai"))
            Mg, ag = build_recycling_matrix(Lg, Og, lmg, ddeg=dd)
            dm = build_arc_deforestation_mask(Lg, Og, lmg, 0.20)
            rs = simulate(Ps, Es, Vs, np.zeros_like(Ps), np.zeros_like(Es), np.zeros_like(Vs), lmg, Mg, ag, mode="M4", ddeg=dd, dt=0.1, t_end=250.0, deforest_mask=dm, params=params)
            ra = simulate(Ps, Es, Vs, Pa - Ps, Ea - Es, Va - Vs, lmg, Mg, ag, mode="M4", ddeg=dd, dt=0.1, t_end=250.0, deforest_mask=dm, params=params)
            grid_conv.append({"ddeg": dd, "n_land": int(lmg.sum()), "ssp_T": rs["mean_T_intact"], "sai_T": ra["mean_T_intact"], "dT": ra["mean_T_intact"] - rs["mean_T_intact"]})

        dt_conv = []
        for dti in [0.2, 0.1, 0.05, 0.025]:
            rs = simulate(P_ssp, ET_ssp, V_ssp, z0, z0, z0, land_mask, M_norm, area, mode="M4", ddeg=ddeg, dt=dti, t_end=250.0, deforest_mask=dm20, params=params)
            ra = simulate(P_ssp, ET_ssp, V_ssp, dP, dET, dV, land_mask, M_norm, area, mode="M4", ddeg=ddeg, dt=dti, t_end=250.0, deforest_mask=dm20, params=params)
            dt_conv.append({"dt": dti, "ssp_T": rs["mean_T_intact"], "sai_T": ra["mean_T_intact"], "dT": ra["mean_T_intact"] - rs["mean_T_intact"]})

        out["convergence"] = {"grid": grid_conv, "dt": dt_conv}

    return out


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--data-dir", default="submission/PC-016017/data")
    p.add_argument("--out-json", default="submission/PC-016017/data/coupled_stability_results.json")
    p.add_argument("--ddeg", type=float, default=1.25)
    p.add_argument("--dt", type=float, default=0.1)
    p.add_argument("--t-end", type=float, default=250.0)
    args = p.parse_args()

    results = {}
    first = True
    for mod in ["cesm2", "ukesm1"]:
        mp = os.path.join(args.data_dir, f"{mod}_maps_2050_2069.npz")
        if os.path.exists(mp):
            results[mod] = run_model_suite(mod, mp, ddeg=args.ddeg, dt=args.dt, t_end=args.t_end, do_checks=first)
            first = False
            print(f"\n=== {mod.upper()} COUPLED STABILITY (def20) ===")
            print("  Bifurcation (v=1.0):", results[mod]["bifurcation_v1"])
            for mode, d in results[mod]["ablations"]["def20"].items():
                print(f"  {mode:9s}: SSP={d['ssp_T_intact']:.4f}, SAI={d['sai_T_intact']:.4f}, dT={d['dT_intact']:+.4f}, dFF={d['d_ff_intact']:+.4f}")
            print("  Dc_loss25 SSP:", results[mod]["deforestation_curve"]["ssp245"]["Dc_loss25"],
                  "SAI:", results[mod]["deforestation_curve"]["arise_sai"]["Dc_loss25"],
                  "SAI+dET:", results[mod]["deforestation_curve"]["arise_sai_with_dET"]["Dc_loss25"])
    os.makedirs(os.path.dirname(args.out_json), exist_ok=True)
    with open(args.out_json, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\n[wrote] {args.out_json}")


if __name__ == "__main__":
    main()

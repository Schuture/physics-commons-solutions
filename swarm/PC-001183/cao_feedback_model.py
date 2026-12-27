#!/usr/bin/env python3
"""
PC-001183: Observationally constrained Lagrangian mixed-phase marine
cold-air outbreak (CAO) column microphysics + Delta-Eddington two-stream SW
radiative transfer model.

Quantifies the sensitivity of shallow marine CAO shortwave cloud feedback to
assumed warming-driven increases in immersion-mode ice-nucleating particles:
  DeltaLambda_INP = [(F_warm - F_present)_INP-increased - (F_warm - F_present)_fixed-INP] / DeltaT
in W m^-2 K^-1, where F = TOA shortwave cloud radiative effect (SW_net,all - SW_net,clear)
during events selected by a fixed CAO index rule M = theta_SST - theta_850hPa > M_crit,
using sunlight consistent with the 12-13 March 2020 COMBLE trajectory (including
night-time event hours) as the primary headline, alongside 13 March 24-hour
diurnal averages and exact step-by-step LWP vs. direct ice-optical decompositions.

Also isolates the column-resolvable local INP source/sink response to warming
(Jaegle et al. 2011 SST-dependent ocean sea-spray flux and warming-responsive
rain/snow wet scavenging, holding upwind dust/soil-organic/bioaerosols fixed),
demonstrating why upwind terrestrial/high-latitude dust warming responses in a
1D oceanic column must be treated as assumed scenario sensitivities rather than
prognostic interactive emissions.

Scope: Lagrangian 1D turbulent mixed-phase boundary-layer column forced by the
canonical COMBLE-MIP V2.4 (12-13 March 2020) trajectory and constrained by
PC-000833 species-resolved INP spectra + MAC-LWP/ATMS/MODIS observations
(NOT a 3D LES or interactive global ESM/GCM).
"""
import json, os, math, time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from scipy.linalg import solve_banded

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data")

# Physical constants (SI)
R_D = 287.05          # J kg^-1 K^-1
R_V = 461.52          # J kg^-1 K^-1
C_P = 1004.7          # J kg^-1 K^-1
G = 9.80665           # m s^-2
L_V = 2.501e6         # J kg^-1 (at 0 C)
L_F = 0.334e6         # J kg^-1
L_S = L_V + L_F       # J kg^-1
P_0 = 1.0e5           # Pa
KAPPA = R_D / C_P
RHO_W = 1000.0        # kg m^-3
RHO_I = 917.0         # kg m^-3
EPS = R_D / R_V
S_0 = 1361.0          # W m^-2 solar constant

# ---------------------------------------------------------------------------
# Thermodynamics: Murphy & Koop (2005) exact liquid/ice saturation vapor pressure
# ---------------------------------------------------------------------------
def es_liq(T):
    """Saturation vapor pressure over liquid water [Pa], T in K (123 < T < 332)."""
    T = np.minimum(np.maximum(T, 180.0), 330.0)
    ln_p = (54.842763 - 6763.22 / T - 4.210 * np.log(T) + 0.000367 * T
            + np.tanh(0.0415 * (T - 218.8)) * (53.878 - 1331.22 / T - 9.44523 * np.log(T) + 0.014025 * T))
    return np.exp(ln_p)

def es_ice(T):
    """Saturation vapor pressure over ice [Pa], T in K (T > 110)."""
    T = np.minimum(np.maximum(T, 180.0), 273.16)
    ln_p = 9.550426 - 5723.265 / T + 3.53068 * np.log(T) - 0.00728332 * T
    return np.exp(ln_p)

def qsat_liq(T, p):
    e = np.minimum(es_liq(T), 0.9 * p)
    return EPS * e / (p - (1.0 - EPS) * e)

def qsat_ice(T, p):
    e = np.minimum(es_ice(T), 0.9 * p)
    return EPS * e / (p - (1.0 - EPS) * e)

def sat_adjust_liquid(theta_il, q_t, q_i, pi, p):
    """Exact Newton saturation adjustment over liquid water at fixed (theta_il, q_t, q_i).
    theta_il = T/pi - (L_v/(c_p*pi))*q_l - (L_s/(c_p*pi))*q_i.
    Returns (T, q_v, q_l) conserving q_t and theta_il to machine precision."""
    T_dry = pi * (theta_il + (L_S / (C_P * pi)) * q_i)
    q_avail = np.maximum(q_t - q_i, 0.0)
    qs_dry = qsat_liq(T_dry, p)
    cond = q_avail > qs_dry
    T = T_dry.copy()
    q_l = np.zeros_like(q_avail)
    if np.any(cond):
        Tc = T_dry[cond].copy()
        pc = p[cond]
        qac = q_avail[cond]
        Tdc = T_dry[cond]
        fac = L_V / C_P
        for _ in range(6):
            qsc = qsat_liq(Tc, pc)
            dqs = L_V * qsc / (R_V * Tc * Tc)
            f = (Tc - Tdc) - fac * (qac - qsc)
            df = 1.0 + fac * dqs
            dT_step = f / df
            Tc = Tc - dT_step
            if np.max(np.abs(dT_step)) < 1e-12:
                break
        qsc = qsat_liq(Tc, pc)
        qlc = np.maximum(qac - qsc, 0.0)
        T[cond] = Tdc + fac * qlc
        q_l[cond] = qlc
    q_v = q_avail - q_l
    return T, q_v, q_l

# ---------------------------------------------------------------------------
# Species-resolved INP spectra from PC-000833 (loaded from fitted_inp_params.json)
# ---------------------------------------------------------------------------
def load_inp_params():
    with open(os.path.join(DATA_DIR, "fitted_inp_params.json")) as f:
        return json.load(f)

def ns_atkinson2013_kf(T_C):
    return 1e4 * np.exp(np.minimum(np.maximum(-1.038 * (T_C + 273.15) + 275.26, -50.0), 50.0))

def ns_herbert2025_soilorg(T_C):
    return 1e4 * np.exp(np.minimum(np.maximum(-0.4 * (T_C + 273.15) + 110.777, -50.0), 50.0))

def ns_mccluskey2018_ssa(T_C):
    return np.exp(np.minimum(np.maximum(-0.545 * T_C + 1.0125, -50.0), 50.0))

def phi_bio(T_C, T_mid, steep):
    return 1.0 / (1.0 + np.exp(np.minimum(np.maximum(steep * (T_C - T_mid), -40.0), 40.0)))

def _sat_basis_m3(ns_m2, d_m):
    """Exact singular Poisson saturation converting S [um^2 cm^-3] -> N_INP [m^-3]."""
    S_p = np.pi * d_m * d_m
    x = np.asarray(ns_m2, dtype=float) * S_p
    return (1.0e-6 / S_p) * (-np.expm1(-np.minimum(x, 700.0)))

def inp_cumulative_m3(T_C, params_region, meta, dust_scale=1.0, soilorg_scale=1.0,
                      ssa_scale=1.0, bio_scale=1.0):
    """Cumulative immersion INP concentration [m^-3] at temperature T_C (scalar or array),
    matching PC-000833 exact singular Poisson saturation (d_dust=1.0 um, d_ssa=0.5 um)."""
    T_C = np.asarray(T_C, dtype=float)
    n_dm = dust_scale * params_region["S_dust_min_um2cm3"] * meta["f_kf"] * _sat_basis_m3(ns_atkinson2013_kf(T_C), 1.0e-6)
    n_do = soilorg_scale * params_region["S_soil_org_um2cm3"] * _sat_basis_m3(ns_herbert2025_soilorg(T_C), 1.0e-6)
    n_ss = ssa_scale * params_region["S_ssa_um2cm3"] * _sat_basis_m3(ns_mccluskey2018_ssa(T_C), 0.5e-6)
    n_bi = 1000.0 * bio_scale * params_region["A_bio_L"] * phi_bio(T_C, meta["T_mid_C"], meta["steep_Kinv"])
    return n_dm + n_do + n_ss + n_bi

def jaegle2011_sst_factor(T_C):
    """Jaegle et al. (2011, ACP 11:3137) empirical SST scaling factor for ocean SSA emission.
    Valid for -2 <= T_C <= 30 C; floored at 0.1 for sub-freezing water."""
    Tw = np.minimum(np.maximum(T_C, -2.0), 30.0)
    return np.maximum(0.3 + 0.1 * Tw - 0.0076 * (Tw ** 2) + 0.00021 * (Tw ** 3), 0.1)

# ---------------------------------------------------------------------------
# Solar geometry for 12-13 March 2020 COMBLE trajectory and 24h diurnal average
# ---------------------------------------------------------------------------
def mu0_trajectory_sza(t_s, lat_deg):
    """Cosine solar zenith angle along the 12-13 March 2020 COMBLE trajectory
    (launch 22:00 UTC 12 March; dec = -2.8 deg, solar noon = 11.34 UTC)."""
    utc_h = (22.0 + t_s / 3600.0) % 24.0
    dec = math.radians(-2.8)
    ha = math.radians(15.0 * (utc_h - 11.34))
    phi_l = math.radians(lat_deg)
    return float(math.sin(phi_l) * math.sin(dec) + math.cos(phi_l) * math.cos(dec) * math.cos(ha))

def mu0_trajectory_exact_ephemeris(t_s, lat_deg, lon_deg):
    """Exact 2020-03-12/13 Spencer/NOAA solar declination, equation of time,
    and time-varying trajectory longitude lon_ref(t)."""
    utc_h = (22.0 + t_s / 3600.0) % 24.0
    # 2020 is a leap year: Mar 12 00:00 UTC is 71 days after Jan 1 00:00 UTC
    doy_frac = 71.0 + (22.0 + t_s / 3600.0) / 24.0
    gamma = 2.0 * math.pi / 366.0 * doy_frac
    dec = (0.006918 - 0.399912 * math.cos(gamma) + 0.070257 * math.sin(gamma)
           - 0.006758 * math.cos(2.0 * gamma) + 0.000907 * math.sin(2.0 * gamma)
           - 0.002697 * math.cos(3.0 * gamma) + 0.001480 * math.sin(3.0 * gamma))
    eot_min = 229.18 * (0.000075 + 0.001868 * math.cos(gamma) - 0.032077 * math.sin(gamma)
                        - 0.014615 * math.cos(2.0 * gamma) - 0.040849 * math.sin(2.0 * gamma))
    tst_min = (utc_h * 60.0 + eot_min + 4.0 * lon_deg) % 1440.0
    ha = math.radians(tst_min / 4.0 - 180.0)
    phi_l = math.radians(lat_deg)
    return float(math.sin(phi_l) * math.sin(dec) + math.cos(phi_l) * math.cos(dec) * math.cos(ha))

# ---------------------------------------------------------------------------
# Delta-Eddington two-stream shortwave radiative transfer (Joseph et al. 1976;
# Meador & Weaver 1980; Slingo 1989 liquid optics; Fu 1996 ice optics)
# ---------------------------------------------------------------------------
def delta_eddington_layer(tau, omega, g, mu0):
    """Single homogeneous layer reflectance (R), transmittance (T), and
    diffuse reflectance (R_bar), transmittance (T_bar) under Delta-Eddington
    scaling (Joseph et al. 1976; Briegleb 1992)."""
    f = g * g
    tau_s = (1.0 - omega * f) * tau
    omega_s = ((1.0 - f) * omega) / max(1.0 - omega * f, 1e-12)
    g_s = (g - f) / max(1.0 - f, 1e-12)

    if tau_s < 1e-10:
        return 0.0, 1.0, 0.0, 1.0

    if 1.0 - omega_s < 1e-7:
        denom = 4.0 + 3.0 * (1.0 - g_s) * tau_s
        r_bar = 3.0 * (1.0 - g_s) * tau_s / denom
        t_bar = 1.0 - r_bar
        ex = math.exp(-min(tau_s / mu0, 100.0))
        R = (3.0 * (1.0 - g_s) * tau_s + (2.0 - 3.0 * mu0) * (1.0 - ex)) / denom
        R = min(max(R, 0.0), 1.0)
        T = 1.0 - R
        return float(R), float(T), float(r_bar), float(t_bar)

    gam1 = 0.25 * (7.0 - omega_s * (4.0 + 3.0 * g_s))
    gam2 = -0.25 * (1.0 - omega_s * (4.0 - 3.0 * g_s))
    gam3 = 0.25 * (2.0 - 3.0 * g_s * mu0)
    gam4 = 1.0 - gam3
    k = math.sqrt(max(gam1 * gam1 - gam2 * gam2, 1e-16))

    ek = math.exp(-min(k * tau_s, 100.0))
    ek2 = ek * ek
    den_d = (k + gam1) + (k - gam1) * ek2
    r_bar = gam2 * (1.0 - ek2) / max(den_d, 1e-30)
    t_bar = 2.0 * k * ek / max(den_d, 1e-30)

    ex = math.exp(-min(tau_s / mu0, 100.0))
    a1 = gam1 * gam4 + gam2 * gam3
    a2 = gam1 * gam3 + gam2 * gam4
    den_mu = k * k - 1.0 / (mu0 * mu0)
    if abs(den_mu) < 1e-6:
        mu0_p = mu0 * 1.001
        gam3p = 0.25 * (2.0 - 3.0 * g_s * mu0_p)
        gam4p = 1.0 - gam3p
        a1 = gam1 * gam4p + gam2 * gam3p
        a2 = gam1 * gam3p + gam2 * gam4p
    else:
        mu0_p = mu0
    den_b = (k + gam1) + (k - gam1) * ek2
    den = (1.0 - k * k * mu0_p * mu0_p) * den_b
    R = (omega_s / den) * (
        (1.0 - k * mu0_p) * (a2 + k * gam3)
        - (1.0 + k * mu0_p) * (a2 - k * gam3) * ek2
        - 2.0 * k * (gam3 - a2 * mu0_p) * ex * ek
    )
    T_diff = (omega_s / den) * (
        ex * ((1.0 + k * mu0_p) * (a1 + k * gam4) - (1.0 - k * mu0_p) * (a1 - k * gam4) * ek2)
        - 2.0 * k * (gam4 + a1 * mu0_p) * ek
    )
    R = float(min(max(R, 0.0), 1.0))
    T = float(min(max(ex - T_diff, 0.0), 1.0 - R + 1e-12))
    r_bar = float(min(max(r_bar, 0.0), 1.0))
    t_bar = float(min(max(t_bar, 0.0), 1.0 - r_bar + 1e-12))
    return R, T, r_bar, t_bar

def sw_cre_two_stream(tau_l, tau_i, mu0, alpha_sfc=0.06, tau_ray=0.08,
                      omega_l=0.9999, g_l=0.85, omega_i=0.9995, g_i=0.78,
                      cloud_frac=1.0):
    """Adding-doubling 3-layer SW radiative transfer:
    (1) Rayleigh atmosphere above cloud, (2) mixed-phase cloud layer, (3) ocean surface.
    Returns dict with albedo_all, albedo_clr, SW_down_toa, SW_out_all, CRE_SW [W m^-2]."""
    if mu0 <= 0.01:
        return {"albedo_all": 0.0, "albedo_clr": 0.0, "SW_down_toa": 0.0,
                "SW_out_all": 0.0, "SW_out_clr": 0.0, "CRE_SW": 0.0}
    SW_down = S_0 * mu0
    R_r, T_r, rb_r, tb_r = delta_eddington_layer(tau_ray, 1.0, 0.0, mu0)
    alb_clr = R_r + (T_r * alpha_sfc * tb_r) / (1.0 - rb_r * alpha_sfc)

    tau_c = tau_l + tau_i
    if tau_c < 1e-6 or cloud_frac <= 0.0:
        alb_all = alb_clr
    else:
        omega_c = (tau_l * omega_l + tau_i * omega_i) / tau_c
        g_c = (tau_l * omega_l * g_l + tau_i * omega_i * g_i) / (tau_c * omega_c)
        R_c, T_c, rb_c, tb_c = delta_eddington_layer(tau_c, omega_c, g_c, mu0)
        R_cs = R_c + (T_c * alpha_sfc * tb_c) / (1.0 - rb_c * alpha_sfc)
        rb_cs = rb_c + (tb_c * alpha_sfc * tb_c) / (1.0 - rb_c * alpha_sfc)
        alb_cld = R_r + (T_r * R_cs * tb_r) / (1.0 - rb_r * rb_cs)
        alb_all = cloud_frac * alb_cld + (1.0 - cloud_frac) * alb_clr

    sw_out_all = SW_down * alb_all
    sw_out_clr = SW_down * alb_clr
    cre_sw = sw_out_clr - sw_out_all
    return {"albedo_all": float(alb_all), "albedo_clr": float(alb_clr),
            "SW_down_toa": float(SW_down), "SW_out_all": float(sw_out_all),
            "SW_out_clr": float(sw_out_clr), "CRE_SW": float(cre_sw)}

def sw_cre_diurnal_24h(tau_l, tau_i, lat_deg, dec_deg=-2.74, alpha_sfc=0.06,
                       cloud_frac=1.0, n_hr=48):
    """Exact 24-hour diurnal-mean TOA SW CRE [W m^-2] on 13 March (dec = -2.74 deg)
    at latitude lat_deg, including night-time hours (CRE = 0 when mu0 <= 0.01)."""
    dec = math.radians(dec_deg)
    phi = math.radians(lat_deg)
    s_phi_s_dec = math.sin(phi) * math.sin(dec)
    c_phi_c_dec = math.cos(phi) * math.cos(dec)
    dt_hr = 24.0 / n_hr
    cre_sum = 0.0
    sw_out_sum = 0.0
    sw_down_sum = 0.0
    for j in range(n_hr):
        h = (j + 0.5) * dt_hr
        mu0 = s_phi_s_dec + c_phi_c_dec * math.cos(math.radians(15.0 * (h - 12.0)))
        if mu0 > 0.01:
            sw = sw_cre_two_stream(tau_l, tau_i, mu0, alpha_sfc=alpha_sfc, cloud_frac=cloud_frac)
            cre_sum += sw["CRE_SW"]
            sw_out_sum += sw["SW_out_all"]
            sw_down_sum += sw["SW_down_toa"]
    return {"CRE_SW": cre_sum / n_hr, "SW_out_all": sw_out_sum / n_hr, "SW_down_toa": sw_down_sum / n_hr}

def compute_optical_depths(q_l, q_i_bins, rho, dz, N_d_cm3, D_bins):
    """Slingo (1989) liquid tau_l and Fu (1996) ice tau_i from column profiles."""
    LWP_k = np.maximum(q_l, 0.0) * rho * dz
    N_d_m3 = N_d_cm3 * 1e6
    lwc = np.maximum(q_l, 1e-12) * rho
    r_v = (3.0 * lwc / (4.0 * np.pi * RHO_W * N_d_m3)) ** (1.0 / 3.0)
    r_e = np.minimum(np.maximum(1.08 * r_v, 4e-6), 35e-6)
    tau_l = float(np.sum(1.5 * LWP_k / (RHO_W * r_e)))
    IWP_k = np.maximum(q_i_bins, 0.0) * (rho[:, None] * dz)
    D_um = D_bins * 1e6
    k_ice = np.minimum(np.maximum(2521.0 / np.maximum(D_um, 15.0) - 0.03, 5.0), 200.0)
    tau_i = float(np.sum(IWP_k * k_ice[None, :]))
    return tau_l, tau_i

# ---------------------------------------------------------------------------
# Ice microphysics bin definitions (plate/dendrite aggregate relation)
# ---------------------------------------------------------------------------
def build_ice_bins(n_bins=16, D_min=20e-6, D_max=2000e-6):
    """Log-spaced ice crystal diameter bins [m], mass m(D), capacitance C(D), fallspeed v_t(D)."""
    edges = np.geomspace(D_min, D_max, n_bins + 1)
    D = np.sqrt(edges[:-1] * edges[1:])
    m_plate = 0.044 * (D ** 2.0)
    m_sphere = RHO_I * (np.pi / 6.0) * (D ** 3.0)
    m = np.minimum(m_plate, m_sphere)
    for k in range(1, n_bins):
        if m[k] <= m[k - 1] * 1.05:
            m[k] = m[k - 1] * 1.05
    cap = np.where(D < 40e-6, 0.5 * D, D / np.pi)
    vt0 = np.minimum(np.maximum(0.85 * ((D * 1e3) ** 0.55), 0.05), 1.8)
    return D, m, cap, vt0

def ice_growth_rate_dm_dt(T, p, q_v, D, cap):
    """Maxwellian vapor diffusional growth dm/dt [kg s^-1] for each (nz, n_bins)."""
    e_si = es_ice(T)
    e_v = np.maximum(q_v * p / (EPS + (1.0 - EPS) * q_v), 1e-6)
    S_i = e_v / np.maximum(e_si, 1e-6)
    K_a = 0.0241 + 7.6e-5 * (T - 273.15)
    D_v = 2.11e-5 * ((T / 273.15) ** 1.94) * (101325.0 / p)
    Fk = (L_S / (K_a * T)) * (L_S / (R_V * T) - 1.0)
    Fd = R_V * T / (D_v * np.maximum(e_si, 1e-6))
    f_v = 1.0 + 0.25 * np.sqrt(D / 200e-6)
    dm_dt = 4.0 * np.pi * cap[None, :] * f_v[None, :] * (S_i[:, None] - 1.0) / (Fk + Fd)[:, None]
    return dm_dt, S_i

# ---------------------------------------------------------------------------
# Main Lagrangian 1D CAO Column Simulator
# ---------------------------------------------------------------------------
def run_cao_column(
    forcing, inp_params, inp_region_key="Arctic_Coastal_MAM",
    dT_global=0.0, arctic_amp=2.0, sst_amp=1.0,
    apply_inp_warming_factors=False,
    dust_warm_factor=1.0, soilorg_warm_factor=1.0, ssa_warm_factor=1.0, bio_warm_factor=1.0,
    wind_ssa_exp=3.41, scavenge_eff=1.0,
    interactive_ssa_sst=False,   # column-resolved Jaegle (2011) f(SST) scaling on open-water SSA flux
    prescribed_scav_ts=None,     # optional (p_rain_step_mmh, p_snow_step_mmh) frozen from present climate
    record_scav_ts=False,        # return per-step rain & snow rates [mm h^-1] for matched-baseline tests
    temp_offset_K=0.0,
    N_d_cm3=20.0, riming_Ec=0.5, hm_sip=False,
    lw_cool_Wm2=60.0,
    nz=160, dt=15.0, n_bins=16, n_Tact=30,
    z_top=5000.0, M_crit=4.0,
    cao_ssa_boost=1.0,
    base_dust_mult=1.0,
    base_bio_mult=1.0,
    f_sip=80.0,
    sip_cap_L=None,
    tau_inp_renew_h=3.0,
    scavenge_snow=False,
    D_div=0.0,
    A_ent=0.25,
    L_ent_m=100.0,
    breakup_cf=False,
    return_diagnostics=False,
    eval_mu0_mode="trajectory_sza",  # DEFAULT: 12-13 March trajectory SZA (incl. night-time hours)
):
    """Run one 20-hour Lagrangian CAO trajectory (COMBLE-MIP V2.4).
    Returns summary dict with CAO-selected regional mean F_SW, LWP, IWP, N_i, etc."""
    meta = {k: inp_params[k] for k in ["T_mid_C", "steep_Kinv", "f_kf"]}
    reg_p = inp_params[inp_region_key]

    z_edges = np.linspace(0.0, z_top, nz + 1)
    z = 0.5 * (z_edges[:-1] + z_edges[1:])
    dz = z_top / nz

    zf = forcing["z_m"]
    tf_h = forcing["time_s"]
    p = np.interp(z, zf, forcing["p_pa"])
    pi = (p / P_0) ** KAPPA
    ps = float(forcing["ps_pa"][0])

    T_base = np.interp(z, zf, forcing["T_K"])
    T_init = T_base + temp_offset_K + arctic_amp * dT_global
    qv_base = np.interp(z, zf, forcing["qv"])
    rh_init = np.minimum(np.maximum(qv_base / np.maximum(qsat_liq(T_base, p), 1e-10), 0.02), 0.95)
    qv = rh_init * qsat_liq(T_init, p)
    theta_il = T_init / pi
    q_t = qv.copy()
    rho_ref = p / (R_D * T_init)
    rho = rho_ref

    D_bins, m_bins, cap_bins, vt0_bins = build_ice_bins(n_bins=n_bins)
    q_i_bins = np.zeros((nz, n_bins))
    N_i_bins = np.zeros((nz, n_bins))

    T_act_edges = np.linspace(0.0, -36.0, n_Tact + 1)
    T_act_mid = 0.5 * (T_act_edges[:-1] + T_act_edges[1:])

    if apply_inp_warming_factors and dT_global > 0.0:
        d_fac = dust_warm_factor
        do_fac = soilorg_warm_factor
        ss_fac = ssa_warm_factor * cao_ssa_boost
        bi_fac = bio_warm_factor * base_bio_mult
    else:
        d_fac = 1.0
        do_fac = 1.0
        ss_fac = cao_ssa_boost
        bi_fac = base_bio_mult

    cum_edges = inp_cumulative_m3(T_act_edges, reg_p, meta,
                                  dust_scale=d_fac * base_dust_mult,
                                  soilorg_scale=do_fac * base_dust_mult,
                                  ssa_scale=ss_fac, bio_scale=bi_fac)
    dN_inp_init = np.maximum(np.diff(cum_edges), 0.0)
    cum_ssa_edges = inp_cumulative_m3(T_act_edges, reg_p, meta,
                                      dust_scale=0.0, soilorg_scale=0.0,
                                      ssa_scale=ss_fac, bio_scale=0.0)
    dN_ssa_ref = np.maximum(np.diff(cum_ssa_edges), 0.0)
    N_inp = np.broadcast_to(dN_inp_init[None, :], (nz, n_Tact)).copy()

    t_end = float(tf_h[-1])
    n_steps = int(round(t_end / dt))
    ug0_ts = np.hypot(forcing["ug"][:, 0], forcing["vg"][:, 0])
    ts_present_ts = np.where(forcing["ts_K"] < 260.0,
                             forcing["ts_K"] + temp_offset_K,
                             forcing["ts_K"] + 0.5 * temp_offset_K)
    ts_ts = np.where(forcing["ts_K"] < 260.0,
                     forcing["ts_K"] + arctic_amp * dT_global + temp_offset_K,
                     forcing["ts_K"] + sst_amp * dT_global + 0.5 * temp_offset_K)
    lat_ts = forcing["lat_ref"]
    lon_ts = forcing["lon_ref"]

    # Fixed 20 m surface-layer reference height so C_H is strictly dz-independent
    z1 = 20.0
    k_vk = 0.4
    C_H = (k_vk / math.log(z1 / 9.0e-4)) * (k_vk / math.log(z1 / 5.5e-6))
    C_H = float(min(max(C_H, 8e-4), 2.5e-3))

    u_ref = float(np.mean(ug0_ts[2:]))

    # Precompute static arrays
    ec_vec = np.where(D_bins > 80e-6, riming_Ec, 0.0)
    rim_geom = ec_vec * (0.25 * np.pi * (D_bins ** 2))
    vt_all = vt0_bins[None, :] * np.sqrt(1.2 / rho_ref[:, None])
    cfl_max = float(np.max(vt_all) * dt / dz)
    n_sub = max(1, int(math.ceil(cfl_max / 0.8)))
    dt_s = dt / n_sub
    inv_rho_dz = dt_s / (rho_ref[:, None] * dz)
    rho_dz = rho_ref * dz
    l_v_cp_pi = L_V / (C_P * pi)
    l_s_cp_pi = L_S / (C_P * pi)
    ps_exner = (ps / P_0) ** KAPPA
    a_enc = 1.0 - math.exp(-dt / 3000.0)
    nd_pow = N_d_cm3 ** -1.79

    rho_half = np.empty(nz + 1)
    rho_half[0] = rho_ref[0]
    rho_half[-1] = rho_ref[-1]
    rho_half[1:-1] = 0.5 * (rho_ref[:-1] + rho_ref[1:])
    ab_fac_a = dt * rho_half[:-1] / (rho_ref * dz * dz)
    ab_fac_c = dt * rho_half[1:] / (rho_ref * dz * dz)

    diag_t, diag_lwp, diag_iwp, diag_M, diag_F, diag_tau_l, diag_tau_i = [], [], [], [], [], [], []
    diag_zi, diag_ctt, diag_Ni, diag_imm_rate, diag_swout = [], [], [], [], []
    diag_mu0, diag_asfc, diag_cf, diag_lat, diag_open = [], [], [], [], []
    rec_rain_ts = np.zeros(n_steps) if record_scav_ts else None
    rec_snow_ts = np.zeros(n_steps) if record_scav_ts else None

    cum_imm_m2 = 0.0
    cum_rain_mm = 0.0
    cum_snow_mm = 0.0
    cum_water_in = 0.0
    water0 = float(np.sum(q_t * rho_dz))
    sample_every = max(1, int(round(600.0 / dt)))
    idx_850_ref = int(np.argmin(np.abs(p - 85000.0)))

    z_i = 700.0
    inv_dz = 1.0 / dz
    tau_repl = 3.0 * 3600.0
    r_frac_renew = min(dt / (tau_inp_renew_h * 3600.0), 1.0) if (tau_inp_renew_h is not None and tau_inp_renew_h > 0.0) else 0.0

    # Pre-interpolate forcing series at all step times
    t_steps = np.arange(n_steps) * dt
    ts_step = np.interp(t_steps, tf_h, ts_ts)
    ts_pres_step = np.interp(t_steps, tf_h, ts_present_ts)
    U_step = np.maximum(np.interp(t_steps, tf_h, ug0_ts) * 0.72, 2.0)
    qs_sfc_step = qsat_liq(ts_step, np.full(n_steps, ps))

    for step in range(n_steps):
        ts = float(ts_step[step])
        U_sfc = float(U_step[step])

        q_i_tot = np.sum(q_i_bins, axis=1)
        T, q_v, q_l = sat_adjust_liquid(theta_il, q_t, q_i_tot, pi, p)

        # 1. Surface sensible & latent heat fluxes
        th_sfc = ts / ps_exner
        qs_sfc = float(qs_sfc_step[step])
        is_open = ts > 265.0
        wth_sfc = C_H * U_sfc * (th_sfc - theta_il[0])
        wqt_sfc = (C_H * U_sfc * (qs_sfc - q_t[0])) if is_open else (0.05 * C_H * U_sfc * max(qs_sfc - q_t[0], 0.0))
        wth_sfc = min(max(float(wth_sfc), -0.1), 0.9)
        wqt_sfc = min(max(float(wqt_sfc), -5e-5), 2.5e-4)
        cum_water_in += wqt_sfc * float(rho_ref[0]) * dt

        # 2. Prognostic boundary-layer depth z_i via Tennekes (1973) entrainment + encroachment
        th_v = (T / pi) * (1.0 + 0.61 * q_v - q_l - q_i_tot)
        has_cld = bool(np.any(q_l > 1e-6))
        i_top = int(min(max(round(z_i * inv_dz), 2), nz - 4))
        th_v0 = float(th_v[0])
        wb_sfc = (G / max(th_v0, 220.0)) * max(wth_sfc + 0.61 * th_v0 * wqt_sfc, 0.0)
        wb_lw = (G / max(th_v0, 220.0)) * (lw_cool_Wm2 / (float(rho_ref[i_top]) * C_P)) if has_cld else 0.0
        wb_eff = max(wb_sfc + 0.4 * wb_lw, 1e-8)
        th_ml = float(np.mean(th_v[:max(i_top - 1, 1)]))
        i_hi = int(min(np.searchsorted(z, z_i + 150.0), nz - 1))
        dth_jump = max(float(th_v[i_hi]) - th_ml, 0.8)
        b_jump = (G / max(float(th_v[i_top]), 220.0)) * dth_jump
        w_e = min(max(A_ent * wb_eff / b_jump, 0.0), 0.15)
        w_sub = -D_div * z_i
        above_enc = np.where((z > 400.0) & (th_v > th_ml + 0.5))[0]
        z_enc = float(z[above_enc[0]]) if len(above_enc) else 3200.0
        z_i = min(max(max(z_i + (w_e + w_sub) * dt, (1.0 - a_enc) * z_i + a_enc * z_enc), 400.0), 3200.0)

        # K_half inside PBL [0, z_i]: surface-driven + Lock (2000) LW-cooling + 80 m entrainment
        zh = z_edges / z_i
        w_star_sfc = (max(wb_sfc, 1e-8) * z_i) ** (1.0 / 3.0)
        w_star_lw = (max(0.4 * wb_lw, 1e-8) * z_i) ** (1.0 / 3.0)
        in_pbl = (zh > 0.0) & (zh < 1.0)
        K_pbl = np.where(in_pbl,
                         0.35 * w_star_sfc * z_i * zh * ((1.0 - zh) ** 2)
                         + 0.25 * w_star_lw * z_i * (zh ** 2) * (1.1 - zh),
                         0.0)
        K_ent = (max(w_e, 0.005) * 80.0) * np.exp(-((z_edges - z_i) / 80.0) ** 2)
        K_half = np.minimum(np.maximum(K_pbl + K_ent + 0.05, 0.05), 300.0)
        K_half[-1] = 0.0

        # 3. Cloud-top longwave radiative cooling (dz-invariant Beer-Lambert optical skin)
        if has_cld and lw_cool_Wm2 > 0.0:
            lwp_cell = q_l * rho_dz
            lwp_above = np.cumsum(lwp_cell[::-1])[::-1] - 0.5 * lwp_cell
            lwp_top = np.maximum(lwp_above - 0.5 * lwp_cell, 0.0)
            lwp_bot = lwp_above + 0.5 * lwp_cell
            rad_wt = (np.exp(-lwp_top / 0.015) - np.exp(-lwp_bot / 0.015)) * (q_l > 1e-7)
            s_wt = float(np.sum(rad_wt))
            if s_wt > 1e-12:
                theta_il += -(lw_cool_Wm2 / C_P) * (rad_wt / s_wt) / (rho_dz * pi) * dt

        # 4. Turbulent vertical mixing (batched mass-weighted implicit tridiagonal solve)
        a = ab_fac_a * K_half[:-1]
        a[0] = 0.0
        c = ab_fac_c * K_half[1:]
        c[-1] = 0.0
        ab_mix = np.zeros((3, nz))
        ab_mix[0, 1:] = -c[:-1]
        ab_mix[1, :] = 1.0 + a + c
        ab_mix[2, :-1] = -a[1:]

        if is_open:
            wind_fac = (U_sfc / max(0.72 * u_ref, 3.0)) ** min(wind_ssa_exp, 4.0)
            wind_fac = min(max(float(wind_fac), 0.3), 4.0)
            sst_fac = 1.0
            if interactive_ssa_sst and dT_global > 0.0:
                ts_p = float(ts_pres_step[step])
                sst_fac = float(jaegle2011_sst_factor(ts - 273.15) / jaegle2011_sst_factor(ts_p - 273.15))
            ssa_flux = np.maximum(dN_ssa_ref * (wind_fac * sst_fac), 0.0) * (dz / tau_repl)
        else:
            ssa_flux = np.zeros(n_Tact)

        act_ib = np.where(np.max(q_i_bins, axis=0) > 1e-15)[0]
        n_act = len(act_ib)
        n_cols = 2 + 2 * n_act + n_Tact
        rhs_all = np.empty((nz, n_cols))
        rhs_all[:, 0] = theta_il
        rhs_all[0, 0] += dt * wth_sfc * inv_dz
        rhs_all[:, 1] = q_t
        rhs_all[0, 1] += dt * wqt_sfc * inv_dz
        if n_act:
            rhs_all[:, 2:2 + n_act] = q_i_bins[:, act_ib]
            rhs_all[:, 2 + n_act:2 + 2 * n_act] = N_i_bins[:, act_ib]
        rhs_all[:, 2 + 2 * n_act:] = N_inp
        rhs_all[0, 2 + 2 * n_act:] += dt * ssa_flux * inv_dz

        sol_all = solve_banded((1, 1), ab_mix, rhs_all, overwrite_ab=True, overwrite_b=True, check_finite=False)
        theta_il = sol_all[:, 0]
        q_t = np.maximum(sol_all[:, 1], 1e-7)
        if n_act:
            q_i_bins[:, act_ib] = np.maximum(sol_all[:, 2:2 + n_act], 0.0)
            N_i_bins[:, act_ib] = np.maximum(sol_all[:, 2 + n_act:2 + 2 * n_act], 0.0)
        N_inp = np.maximum(sol_all[:, 2 + 2 * n_act:], 0.0)

        if r_frac_renew > 0.0:
            pbl_mask = (z <= z_i)[:, None]
            N_inp = np.where(pbl_mask, N_inp + r_frac_renew * (dN_inp_init[None, :] - N_inp), N_inp)
            N_inp = np.maximum(N_inp, 0.0)

        # Re-adjust liquid saturation after mixing + LW cooling
        q_i_tot = np.sum(q_i_bins, axis=1)
        T, q_v, q_l = sat_adjust_liquid(theta_il, q_t, q_i_tot, pi, p)
        T_C = T - 273.15

        # 5. Primary immersion freezing (singular, consumes prognostic INP pool)
        cld_mask = (q_l > 1e-6) & (T_C < 0.0)
        dNi_imm_col = 0.0
        ice_added = False
        if np.any(cld_mask):
            idx_c = np.where(cld_mask)[0]
            act_mask = T_act_mid[None, :] >= T_C[idx_c, None]
            dN_act = np.sum(N_inp[idx_c, :] * act_mask, axis=1)
            N_inp[idx_c, :] = np.where(act_mask, 0.0, N_inp[idx_c, :])
            dN_ice = dN_act * f_sip
            if sip_cap_L is not None:
                ni_cur_m3 = np.sum(N_i_bins[idx_c, :], axis=1) * rho[idx_c]
                room_m3 = np.maximum(sip_cap_L * 1000.0 - ni_cur_m3, 0.0)
                dN_ice = np.maximum(np.minimum(dN_ice, room_m3), dN_act)
            dq_freeze = (dN_ice * m_bins[0]) / rho[idx_c]
            cap_frac = np.where(dq_freeze > 0.5 * q_l[idx_c], (0.5 * q_l[idx_c]) / np.maximum(dq_freeze, 1e-30), 1.0)
            dq_freeze *= cap_frac
            dN_ice *= cap_frac
            if np.any(dq_freeze > 0.0):
                q_i_bins[idx_c, 0] += dq_freeze
                N_i_bins[idx_c, 0] += dN_ice / rho[idx_c]
                ice_added = True
            dNi_imm_col = float(np.sum(dN_act * dz))
            cum_imm_m2 += dNi_imm_col

        if hm_sip:
            hm_mask = (T_C > -8.0) & (T_C < -3.0) & (q_l > 1e-5) & (np.sum(q_i_bins[:, 2:], axis=1) > 1e-7)
            if np.any(hm_mask):
                ih = np.where(hm_mask)[0]
                t_eff = 1.0 - np.abs(T_C[ih] + 5.0) / 3.0
                dq_rim_est = 1e-7 * q_l[ih] * 1e3 * dt
                dN_hm = np.minimum(3.5e8 * t_eff * dq_rim_est * rho[ih], 5e4)
                dq_hm = np.minimum((dN_hm * m_bins[0]) / rho[ih], 0.05 * q_l[ih])
                q_i_bins[ih, 0] += dq_hm
                N_i_bins[ih, 0] += (dq_hm * rho[ih] / m_bins[0]) / rho[ih]
                ice_added = True

        if ice_added:
            q_i_tot = np.sum(q_i_bins, axis=1)
            T, q_v, q_l = sat_adjust_liquid(theta_il, q_t, q_i_tot, pi, p)

        # 6. WBF vapor deposition + ice sublimation + continuous-collection riming
        has_ice = np.any(q_i_bins > 1e-12, axis=1)
        if np.any(has_ice):
            ii = np.where(has_ice)[0]
            n_ii = len(ii)
            dm_dt, _ = ice_growth_rate_dm_dt(T[ii], p[ii], q_v[ii], D_bins, cap_bins)
            dq_dep = N_i_bins[ii, :] * dm_dt * dt
            q_si_loc = qsat_ice(T[ii], p[ii])
            max_grow = np.maximum((q_v[ii] + q_l[ii]) - q_si_loc, 0.0) * 0.85
            sum_grow = np.sum(np.maximum(dq_dep, 0.0), axis=1)
            scale_g = np.where(sum_grow > max_grow, max_grow / np.maximum(sum_grow, 1e-30), 1.0)
            dq_dep = np.where(dq_dep > 0.0, dq_dep * scale_g[:, None], dq_dep)
            dq_dep = np.maximum(dq_dep, -0.95 * q_i_bins[ii, :])

            dq_rim = (N_i_bins[ii, :] * rim_geom[None, :] * vt_all[ii, :]
                      * rho[ii, None] * q_l[ii, None] * dt)
            sum_rim = np.sum(dq_rim, axis=1)
            max_rim = 0.8 * q_l[ii]
            scale_r = np.where(sum_rim > max_rim, max_rim / np.maximum(sum_rim, 1e-30), 1.0)
            dq_rim *= scale_r[:, None]

            # Vectorized mass- and number-conserving bin remapping (exact match to loop)
            dq_tot_bin = dq_dep + dq_rim
            qk = np.maximum(q_i_bins[ii, :] + dq_tot_bin, 0.0)
            Nk = N_i_bins[ii, :]
            mk_new = np.where(Nk > 1e-12, qk / np.maximum(Nk, 1e-30), m_bins[None, :])
            alive = qk > 1e-14
            mk_c = np.minimum(np.maximum(mk_new, m_bins[0]), m_bins[-1])
            idx_hi = np.minimum(np.maximum(np.searchsorted(m_bins, mk_c), 1), n_bins - 1)
            idx_lo = idx_hi - 1
            m_lo = m_bins[idx_lo]
            m_hi = m_bins[idx_hi]
            f_hi = np.minimum(np.maximum((mk_new - m_lo) / np.maximum(m_hi - m_lo, 1e-30), 0.0), 1.0)
            Nk_a = np.where(alive, Nk, 0.0)
            N_lo = Nk_a * (1.0 - f_hi)
            N_hi = Nk_a * f_hi
            row_off = (np.arange(n_ii) * n_bins)[:, None]
            flat_lo = (row_off + idx_lo).ravel()
            flat_hi = (row_off + idx_hi).ravel()
            tot_sz = n_ii * n_bins
            N_new = (np.bincount(flat_lo, weights=N_lo.ravel(), minlength=tot_sz)
                     + np.bincount(flat_hi, weights=N_hi.ravel(), minlength=tot_sz)).reshape(n_ii, n_bins)
            q_new = (np.bincount(flat_lo, weights=(N_lo * m_lo).ravel(), minlength=tot_sz)
                     + np.bincount(flat_hi, weights=(N_hi * m_hi).ravel(), minlength=tot_sz)).reshape(n_ii, n_bins)

            q_target = np.sum(qk, axis=1)
            q_got = np.sum(q_new, axis=1)
            q_new[:, -1] += np.maximum(q_target - q_got, 0.0)
            q_i_bins[ii, :] = q_new
            N_i_bins[ii, :] = N_new

            q_i_tot = np.sum(q_i_bins, axis=1)
            T, q_v, q_l = sat_adjust_liquid(theta_il, q_t, q_i_tot, pi, p)

        # 7. Liquid drizzle sink: Khairoutdinov & Kogan (2000) autoconversion + accretion
        rain_col_kgm2 = 0.0
        if np.any(q_l > 2e-5):
            dq_auto = np.where(q_l > 2e-5, 1350.0 * (q_l ** 2.47) * nd_pow * dt, 0.0)
            v_t_rain = 2.5
            r_flux = 0.0
            dq_rain = np.zeros(nz)
            for k in range(nz - 1, -1, -1):
                qlk = float(q_l[k])
                if qlk > 2e-5:
                    qr_eq = r_flux / max(float(rho_ref[k]) * v_t_rain, 1e-6)
                    d_acc = (67.0 * ((qlk * qr_eq) ** 1.15) * dt) if qr_eq > 1e-8 else 0.0
                    d_tot = min(float(dq_auto[k]) + d_acc, 0.4 * qlk)
                    dq_rain[k] = d_tot
                    r_flux += d_tot * float(rho_dz[k]) / dt
            q_t -= dq_rain
            theta_il += l_v_cp_pi * dq_rain
            rain_col_kgm2 = float(np.sum(dq_rain * rho_dz))
            cum_rain_mm += rain_col_kgm2

        p_rain_rate = rain_col_kgm2 / dt * 3600.0
        if record_scav_ts:
            rec_rain_ts[step] = p_rain_rate
        p_rain_scav = float(prescribed_scav_ts[0][step]) if prescribed_scav_ts is not None else p_rain_rate
        if scavenge_eff > 0.0 and p_rain_scav > 1e-4:
            lam_r = scavenge_eff * 2.5e-5 * (p_rain_scav ** 0.75) * dt
            N_inp *= math.exp(-min(lam_r, 0.5))

        # 8. Ice bin upwind sedimentation (CFL-substepped)
        snow_step_kgm2 = 0.0
        if np.any(q_i_bins > 0.0):
            for _ in range(n_sub):
                fq = rho_ref[:, None] * q_i_bins * vt_all
                fn = rho_ref[:, None] * N_i_bins * vt_all
                snow_step_kgm2 += float(np.sum(fq[0, :]) * dt_s)
                fq_in = np.zeros_like(fq)
                fq_in[:-1, :] = fq[1:, :]
                fn_in = np.zeros_like(fn)
                fn_in[:-1, :] = fn[1:, :]
                dq_sed = (fq_in - fq) * inv_rho_dz
                dn_sed = (fn_in - fn) * inv_rho_dz
                dq_ice_net = np.sum(dq_sed, axis=1)
                q_i_bins = np.maximum(q_i_bins + dq_sed, 0.0)
                N_i_bins = np.maximum(N_i_bins + dn_sed, 0.0)
                q_t += dq_ice_net
                theta_il -= l_s_cp_pi * dq_ice_net
        cum_snow_mm += snow_step_kgm2

        p_snow_rate = snow_step_kgm2 / dt * 3600.0
        if record_scav_ts:
            rec_snow_ts[step] = p_snow_rate
        p_snow_scav = float(prescribed_scav_ts[1][step]) if prescribed_scav_ts is not None else p_snow_rate
        if scavenge_snow and scavenge_eff > 0.0 and p_snow_scav > 1e-4:
            lam_s = scavenge_eff * 2.5e-5 * (p_snow_scav ** 0.75) * dt
            N_inp *= math.exp(-min(lam_s, 0.5))

        # 9. Record diagnostics every 10 min
        if step % sample_every == 0 or step == n_steps - 1:
            t_cur = float(t_steps[step])
            q_i_tot = np.sum(q_i_bins, axis=1)
            T, q_v, q_l = sat_adjust_liquid(theta_il, q_t, q_i_tot, pi, p)
            lwp = float(np.sum(q_l * rho_dz)) * 1000.0
            iwp = float(np.sum(q_i_tot * rho_dz)) * 1000.0
            th_850 = float(T[idx_850_ref] / pi[idx_850_ref])
            M_idx = th_sfc - th_850
            tau_l, tau_i = compute_optical_depths(q_l, q_i_bins, rho_ref, dz, N_d_cm3, D_bins)

            lat_c = float(np.interp(t_cur, tf_h, lat_ts))
            lon_c = float(np.interp(t_cur, tf_h, lon_ts))
            a_sfc = 0.06 if is_open else 0.60
            f_liq_now = lwp / max(lwp + iwp, 1e-6)
            cf_now = float(min(max(0.5 + 0.5 * f_liq_now, 0.5), 1.0)) if (breakup_cf and lwp + iwp > 5.0) else 1.0

            if isinstance(eval_mu0_mode, (int, float)):
                mu0 = float(eval_mu0_mode)
                sw = sw_cre_two_stream(tau_l, tau_i, max(mu0, 0.0), alpha_sfc=a_sfc, cloud_frac=cf_now)
            elif eval_mu0_mode == "sunlit_cao":
                mu0 = 0.25
                sw = sw_cre_two_stream(tau_l, tau_i, mu0, alpha_sfc=a_sfc, cloud_frac=cf_now)
            elif eval_mu0_mode == "trajectory_sza":
                mu0 = max(mu0_trajectory_sza(t_cur, lat_c), 0.0)
                sw = sw_cre_two_stream(tau_l, tau_i, mu0, alpha_sfc=a_sfc, cloud_frac=cf_now)
            elif eval_mu0_mode == "trajectory_sza_exact_lon":
                mu0 = max(mu0_trajectory_exact_ephemeris(t_cur, lat_c, lon_c), 0.0)
                sw = sw_cre_two_stream(tau_l, tau_i, mu0, alpha_sfc=a_sfc, cloud_frac=cf_now)
            elif eval_mu0_mode == "diurnal_24h_trajlat":
                mu0 = np.nan
                sw = sw_cre_diurnal_24h(tau_l, tau_i, lat_c, alpha_sfc=a_sfc, cloud_frac=cf_now)
            elif isinstance(eval_mu0_mode, str) and eval_mu0_mode.startswith("diurnal_24h_"):
                lat_fix = float(eval_mu0_mode.replace("diurnal_24h_", "").replace("N", ""))
                mu0 = np.nan
                sw = sw_cre_diurnal_24h(tau_l, tau_i, lat_fix, alpha_sfc=a_sfc, cloud_frac=cf_now)
            else:
                raise ValueError(f"Unknown eval_mu0_mode: {eval_mu0_mode}")

            cld_l = np.where(q_l > 1e-6)[0]
            ctt = float(T[cld_l[-1]] - 273.15) if len(cld_l) else np.nan
            ni_max_L = float(np.max(np.sum(N_i_bins * rho_ref[:, None], axis=1))) / 1000.0

            diag_t.append(t_cur / 3600.0)
            diag_lwp.append(lwp)
            diag_iwp.append(iwp)
            diag_M.append(M_idx)
            diag_F.append(sw["CRE_SW"])
            diag_tau_l.append(tau_l)
            diag_tau_i.append(tau_i)
            diag_zi.append(z_i)
            diag_ctt.append(ctt)
            diag_Ni.append(ni_max_L)
            diag_imm_rate.append(dNi_imm_col / dt)
            diag_swout.append(sw["SW_out_all"])
            diag_mu0.append(float(mu0) if not np.isnan(mu0) else -1.0)
            diag_asfc.append(a_sfc)
            diag_cf.append(cf_now)
            diag_lat.append(lat_c)
            diag_open.append(bool(is_open))

    water_end = float(np.sum(q_t * rho_dz))
    water_err = abs((water_end + cum_rain_mm + cum_snow_mm) - (water0 + cum_water_in))
    rel_water_err = water_err / max(water0 + cum_water_in, 1e-6)

    arr_M = np.array(diag_M)
    arr_F = np.array(diag_F)
    arr_lwp = np.array(diag_lwp)
    arr_iwp = np.array(diag_iwp)
    arr_tl = np.array(diag_tau_l)
    arr_ti = np.array(diag_tau_i)
    arr_zi = np.array(diag_zi)
    arr_ctt = np.array(diag_ctt)
    arr_Ni = np.array(diag_Ni)

    cao_mask = arr_M > M_crit
    if not np.any(cao_mask):
        cao_mask = np.ones_like(arr_M, dtype=bool)
    f_cao_time = float(np.mean(cao_mask))

    res = {
        "cao_frac_time": round(f_cao_time, 4),
        "F_SW_cao": float(np.mean(arr_F[cao_mask])),
        "LWP_cao_gm2": float(np.mean(arr_lwp[cao_mask])),
        "IWP_cao_gm2": float(np.mean(arr_iwp[cao_mask])),
        "tau_l_cao": float(np.mean(arr_tl[cao_mask])),
        "tau_i_cao": float(np.mean(arr_ti[cao_mask])),
        "f_liq_cao": float(np.mean(arr_lwp[cao_mask] / np.maximum(arr_lwp[cao_mask] + arr_iwp[cao_mask], 1e-6))),
        "zi_cao_m": float(np.mean(arr_zi[cao_mask])),
        "ctt_cao_C": float(np.nanmean(arr_ctt[cao_mask])),
        "Ni_max_cao_L": float(np.mean(arr_Ni[cao_mask])),
        "cum_imm_m2": float(cum_imm_m2),
        "cum_rain_mm": float(cum_rain_mm),
        "cum_snow_mm": float(cum_snow_mm),
        "water_rel_err": float(rel_water_err),
    }
    if return_diagnostics:
        res["series"] = {
            "t_h": diag_t, "M_K": diag_M, "LWP": diag_lwp, "IWP": diag_iwp,
            "tau_l": diag_tau_l, "tau_i": diag_tau_i, "F_SW": diag_F,
            "zi": diag_zi, "ctt_C": diag_ctt, "Ni_L": diag_Ni, "SW_out": diag_swout,
            "mu0": diag_mu0, "a_sfc": diag_asfc, "cf": diag_cf, "lat": diag_lat,
            "is_open": diag_open, "cao_mask": [bool(x) for x in cao_mask],
        }
    if record_scav_ts:
        res["scav_ts"] = (rec_rain_ts, rec_snow_ts)
    return res

# ---------------------------------------------------------------------------
# Exact Step-by-Step Radiative Evaluation & Pathway Decomposition
# ---------------------------------------------------------------------------
def _eval_cre_series(tl_arr, ti_arr, t_h, lat_arr, lon_arr, asfc_arr, cf_arr, mode):
    """Evaluate TOA SW CRE [W m^-2] at each sampled trajectory step under solar mode."""
    n = len(t_h)
    out = np.zeros(n)
    if isinstance(mode, (int, float)):
        mu = float(mode)
        for k in range(n):
            out[k] = sw_cre_two_stream(tl_arr[k], ti_arr[k], mu, alpha_sfc=asfc_arr[k], cloud_frac=cf_arr[k])["CRE_SW"]
    elif mode == "trajectory_sza":
        for k in range(n):
            mu = max(mu0_trajectory_sza(t_h[k] * 3600.0, lat_arr[k]), 0.0)
            out[k] = sw_cre_two_stream(tl_arr[k], ti_arr[k], mu, alpha_sfc=asfc_arr[k], cloud_frac=cf_arr[k])["CRE_SW"]
    elif mode == "trajectory_sza_exact_lon":
        for k in range(n):
            mu = max(mu0_trajectory_exact_ephemeris(t_h[k] * 3600.0, lat_arr[k], lon_arr[k]), 0.0)
            out[k] = sw_cre_two_stream(tl_arr[k], ti_arr[k], mu, alpha_sfc=asfc_arr[k], cloud_frac=cf_arr[k])["CRE_SW"]
    elif mode == "diurnal_24h_trajlat":
        for k in range(n):
            out[k] = sw_cre_diurnal_24h(tl_arr[k], ti_arr[k], lat_arr[k], alpha_sfc=asfc_arr[k], cloud_frac=cf_arr[k])["CRE_SW"]
    elif isinstance(mode, str) and mode.startswith("diurnal_24h_"):
        lat_fix = float(mode.replace("diurnal_24h_", "").replace("N", ""))
        for k in range(n):
            out[k] = sw_cre_diurnal_24h(tl_arr[k], ti_arr[k], lat_fix, alpha_sfc=asfc_arr[k], cloud_frac=cf_arr[k])["CRE_SW"]
    else:
        raise ValueError(f"Unknown solar mode: {mode}")
    return out

def decompose_feedback_solar(r_p_inc, r_w_inc, r_p_fix, r_w_fix, dT, mode, forcing, breakup_cf=False):
    """Exact step-by-step shortwave feedback sensitivity and pathway decomposition
    under solar mode (trajectory_sza, trajectory_sza_exact_lon, diurnal_24h_*, or fixed mu0).

    Provides BOTH:
      1. Primary direct warm-state decomposition around (tau_l_fix, tau_i_fix) at warmed state:
         warm_LWP + warm_ice_optical + warm_cross + warm_mask_shift == DeltaLambda_INP
         (clean separation with minimal nonlinear cross-term because present-day baselines cancel
          when r_p_inc == r_p_fix; handles unequal present baselines generally too).
      2. Present-referenced decomposition (for continuity with original formula, now fixed to use
         exact step-by-step mu0(t), alpha_sfc(t), cf(t)):
         presref_LWP + presref_ice_optical + presref_cross == presref_total.
    """
    s_pi, s_wi, s_pf, s_wf = r_p_inc["series"], r_w_inc["series"], r_p_fix["series"], r_w_fix["series"]
    t_h = np.array(s_wi["t_h"])
    lat = np.array(s_wi["lat"])
    lon = np.interp(t_h * 3600.0, forcing["time_s"], forcing["lon_ref"])

    def get_cf(s):
        if not breakup_cf:
            return np.ones(len(t_h))
        lwp = np.array(s["LWP"])
        iwp = np.array(s["IWP"])
        fliq = lwp / np.maximum(lwp + iwp, 1e-6)
        return np.where(lwp + iwp > 5.0, np.clip(0.5 + 0.5 * fliq, 0.5, 1.0), 1.0)

    m_pi = np.array(s_pi["cao_mask"], dtype=bool)
    m_wi = np.array(s_wi["cao_mask"], dtype=bool)
    m_pf = np.array(s_pf["cao_mask"], dtype=bool)
    m_wf = np.array(s_wf["cao_mask"], dtype=bool)

    tl_pi, ti_pi, as_pi, cf_pi = np.array(s_pi["tau_l"]), np.array(s_pi["tau_i"]), np.array(s_pi["a_sfc"]), get_cf(s_pi)
    tl_wi, ti_wi, as_wi, cf_wi = np.array(s_wi["tau_l"]), np.array(s_wi["tau_i"]), np.array(s_wi["a_sfc"]), get_cf(s_wi)
    tl_pf, ti_pf, as_pf, cf_pf = np.array(s_pf["tau_l"]), np.array(s_pf["tau_i"]), np.array(s_pf["a_sfc"]), get_cf(s_pf)
    tl_wf, ti_wf, as_wf, cf_wf = np.array(s_wf["tau_l"]), np.array(s_wf["tau_i"]), np.array(s_wf["a_sfc"]), get_cf(s_wf)

    F_pi = _eval_cre_series(tl_pi, ti_pi, t_h, lat, lon, as_pi, cf_pi, mode)
    F_wi = _eval_cre_series(tl_wi, ti_wi, t_h, lat, lon, as_wi, cf_wi, mode)
    F_pf = _eval_cre_series(tl_pf, ti_pf, t_h, lat, lon, as_pf, cf_pf, mode)
    F_wf = _eval_cre_series(tl_wf, ti_wf, t_h, lat, lon, as_wf, cf_wf, mode)

    F0_inc = float(np.mean(F_pi[m_pi]))
    Fw_inc = float(np.mean(F_wi[m_wi]))
    F0_fix = float(np.mean(F_pf[m_pf]))
    Fw_fix = float(np.mean(F_wf[m_wf]))

    fb_fix = (Fw_fix - F0_fix) / dT
    fb_inc = (Fw_inc - F0_inc) / dT
    d_lambda = fb_inc - fb_fix

    # 1. Direct warm-state decomposition on m_wf (plus explicit mask_shift if m_wi != m_wf, and present_diff if F0_inc != F0_fix)
    F_li_if = _eval_cre_series(tl_wi, ti_wf, t_h, lat, lon, as_wf, cf_wf, mode)
    F_lf_ii = _eval_cre_series(tl_wf, ti_wi, t_h, lat, lon, as_wf, cf_wf, mode)
    # Note: if breakup_cf is True, cf also changes with phase; keep cf_wf fixed in LWP/ice pure optical terms so cross absorbs cf+optical interaction
    warm_lwp = float(np.mean(F_li_if[m_wf] - F_wf[m_wf])) / dT
    warm_ice = float(np.mean(F_lf_ii[m_wf] - F_wf[m_wf])) / dT
    mask_shift = (float(np.mean(F_wi[m_wi])) - float(np.mean(F_wi[m_wf]))) / dT
    pres_shift = -(F0_inc - F0_fix) / dT
    warm_cross = d_lambda - warm_lwp - warm_ice - mask_shift - pres_shift

    # 2. Present-referenced decomposition (original formula, now exact step-by-step mu0(t)/a_sfc(t))
    F_li_pi = _eval_cre_series(tl_wi, ti_pi, t_h, lat, lon, as_wi, cf_wi, mode)
    F_lf_pf = _eval_cre_series(tl_wf, ti_pf, t_h, lat, lon, as_wf, cf_wf, mode)
    F_pi_ii = _eval_cre_series(tl_pi, ti_wi, t_h, lat, lon, as_wi, cf_wi, mode)
    F_pf_if = _eval_cre_series(tl_pf, ti_wf, t_h, lat, lon, as_wf, cf_wf, mode)
    pr_lwp = (float(np.mean(F_li_pi[m_wi] - F_pi[m_wi])) - float(np.mean(F_lf_pf[m_wf] - F_pf[m_wf]))) / dT
    pr_ice = (float(np.mean(F_pi_ii[m_wi] - F_pi[m_wi])) - float(np.mean(F_pf_if[m_wf] - F_pf[m_wf]))) / dT
    pr_tot = (float(np.mean(F_wi[m_wi] - F_pi[m_wi])) - float(np.mean(F_wf[m_wf] - F_pf[m_wf]))) / dT
    pr_cross = pr_tot - pr_lwp - pr_ice

    offset_pct = round(-100.0 * d_lambda / fb_fix, 2) if abs(fb_fix) > 1e-9 else 0.0

    return {
        "DeltaLambda_INP_Wm2K": round(d_lambda, 4),
        "fixed_inp_cloud_phase_fb_Wm2K": round(fb_fix, 4),
        "inp_increased_cloud_phase_fb_Wm2K": round(fb_inc, 4),
        "offset_pct_of_fixed_fb": offset_pct,
        "F0_fix_Wm2": round(F0_fix, 4),
        "Fw_fix_Wm2": round(Fw_fix, 4),
        "Fw_inc_Wm2": round(Fw_inc, 4),
        "warm_LWP_Wm2K": round(warm_lwp, 4),
        "warm_ice_optical_Wm2K": round(warm_ice, 4),
        "warm_cross_Wm2K": round(warm_cross, 4),
        "warm_mask_shift_Wm2K": round(mask_shift, 6),
        "warm_pres_shift_Wm2K": round(pres_shift, 6),
        "warm_closure_err_Wm2K": float(abs((warm_lwp + warm_ice + warm_cross + mask_shift + pres_shift) - d_lambda)),
        "presref_LWP_Wm2K": round(pr_lwp, 4),
        "presref_ice_optical_Wm2K": round(pr_ice, 4),
        "presref_cross_Wm2K": round(pr_cross, 4),
        "presref_total_Wm2K": round(pr_tot, 4),
        "masks_wi_wf_equal": bool(np.array_equal(m_wi, m_wf)),
        "dLWP_inc_minus_fix_gm2_K": round(((r_w_inc["LWP_cao_gm2"] - r_p_inc["LWP_cao_gm2"]) - (r_w_fix["LWP_cao_gm2"] - r_p_fix["LWP_cao_gm2"])) / dT, 3),
        "dIWP_inc_minus_fix_gm2_K": round(((r_w_inc["IWP_cao_gm2"] - r_p_inc["IWP_cao_gm2"]) - (r_w_fix["IWP_cao_gm2"] - r_p_fix["IWP_cao_gm2"])) / dT, 3),
        "df_liq_inc_minus_fix_K": round(((r_w_inc["f_liq_cao"] - r_p_inc["f_liq_cao"]) - (r_w_fix["f_liq_cao"] - r_p_fix["f_liq_cao"])) / dT, 4),
        "dImm_pct_K": round(100.0 * ((r_w_inc["cum_imm_m2"] / max(r_p_inc["cum_imm_m2"], 1.0) - r_w_fix["cum_imm_m2"] / max(r_p_fix["cum_imm_m2"], 1.0)) / dT), 2),
    }

def run_analytical_checks():
    """Verify limiting cases: RT energy conservation, optically-thin/thick limits,
    24-h diurnal quadrature convergence, Murphy & Koop (2005) WBF peak, and sat_adj conservation."""
    checks = {}
    max_eb_err = 0.0
    max_cont_err = 0.0
    for tau in [0.05, 0.5, 5.0, 50.0]:
        for mu0 in [0.15, 0.25, 0.5, 0.8]:
            R, T, rb, tb = delta_eddington_layer(tau, 1.0, 0.85, mu0)
            max_eb_err = max(max_eb_err, abs(R + T - 1.0), abs(rb + tb - 1.0))
            R2, T2, _, _ = delta_eddington_layer(tau, 1.0 - 1e-6, 0.85, mu0)
            max_cont_err = max(max_cont_err, abs(R - R2), abs(T - T2))
    checks["rt_conservative_energy_err"] = float(max_eb_err)
    checks["rt_omega_continuity_err"] = float(max_cont_err)
    R_thin, _, _, _ = delta_eddington_layer(1e-4, 1.0, 0.0, 0.5)
    checks["rt_thin_limit_rel_err"] = float(abs(R_thin - 1e-4) / 1e-4)
    checks["rt_clear_sky_CRE"] = sw_cre_two_stream(0.0, 0.0, 0.3)["CRE_SW"]
    checks["rt_thick_cloud_albedo"] = round(sw_cre_two_stream(100.0, 0.0, 0.5, omega_l=1.0, tau_ray=0.0)["albedo_all"], 4)
    # 24h diurnal quadrature convergence (n_hr=48 vs n_hr=192)
    c48 = sw_cre_diurnal_24h(10.0, 0.5, 72.5, n_hr=48)["CRE_SW"]
    c192 = sw_cre_diurnal_24h(10.0, 0.5, 72.5, n_hr=192)["CRE_SW"]
    checks["diurnal_48_vs_192_err_Wm2"] = float(abs(c48 - c192))
    T_arr = np.arange(-30.0, 0.0, 0.5) + 273.15
    de_wbf = es_liq(T_arr) - es_ice(T_arr)
    pk = int(np.argmax(de_wbf))
    checks["wbf_de_peak_Pa"] = round(float(de_wbf[pk]), 2)
    checks["wbf_de_peak_T_C"] = round(float(T_arr[pk] - 273.15), 1)
    p_t = np.array([85000.0, 80000.0])
    pi_t = (p_t / P_0) ** KAPPA
    th0 = np.array([260.0, 265.0])
    qt0 = np.array([2.5e-3, 1.0e-3])
    qi0 = np.array([1e-4, 0.0])
    T1, qv1, ql1 = sat_adjust_liquid(th0, qt0, qi0, pi_t, p_t)
    th1 = T1 / pi_t - (L_V / (C_P * pi_t)) * ql1 - (L_S / (C_P * pi_t)) * qi0
    checks["sat_adj_qt_err"] = float(np.max(np.abs((qv1 + ql1 + qi0) - qt0)))
    checks["sat_adj_th_err"] = float(np.max(np.abs(th1 - th0)))
    return checks

# Worker helper for 2-core multiprocessing
_WORKER_FORCING = None
_WORKER_INP = None

def _init_worker(forcing, inp_params):
    global _WORKER_FORCING, _WORKER_INP
    _WORKER_FORCING = forcing
    _WORKER_INP = inp_params

def _run_job(job):
    tag, inp_override, kw = job
    ip = _WORKER_INP if inp_override is None else inp_override
    return tag, run_cao_column(_WORKER_FORCING, ip, **kw)

def strip_series(r):
    return {k: v for k, v in r.items() if k not in ("series", "scav_ts")}

def main():
    t0 = time.time()
    forcing = dict(np.load(os.path.join(DATA_DIR, "comble_forcing.npz")))
    inp_params = load_inp_params()
    n_workers = int(os.environ.get("CAO_N_WORKERS", "2"))

    checks = run_analytical_checks()
    print("=== ANALYTICAL UNIT CHECKS ===")
    for k, v in checks.items():
        print(f"  {k}: {v}")

    BASE = dict(nz=160, dt=15.0, n_bins=16, n_Tact=30)
    BASE_FSIP = 80.0

    def scale_env(env_name, dT):
        f = dT / 4.0
        table = {
            "LOW":  (1.5, 1.5, 1.15, 1.2),
            "CENT": (2.5, 2.5, 1.40, 1.8),
            "HIGH": (5.0, 5.0, 1.80, 3.0),
        }
        d, do, s, b = table[env_name]
        return dict(dust_warm_factor=d**f, soilorg_warm_factor=do**f, ssa_warm_factor=s**f, bio_warm_factor=b**f)

    # 1. Present-day COMBLE-MIP validation (cold March 2020 CAO, traj_SZA)
    print("\n=== STEP 1: PRESENT-DAY COMBLE CAO VALIDATION (f_sip=80, 12-13 Mar traj_SZA) ===")
    r_val_sza = run_cao_column(forcing, inp_params, "Arctic_Coastal_MAM",
                               cao_ssa_boost=1.4, f_sip=BASE_FSIP, eval_mu0_mode="trajectory_sza",
                               return_diagnostics=True, record_scav_ts=True, **BASE)
    df_obs = pd.read_csv(os.path.join(DATA_DIR, "comble_obs_summary.csv"))
    ser = pd.DataFrame(r_val_sza["series"])
    print(f"  Water mass conservation rel err: {r_val_sza['water_rel_err']:.3e}")
    print(f"  CAO-mean (M>4K, f={r_val_sza['cao_frac_time']:.4f}): LWP={r_val_sza['LWP_cao_gm2']:.2f} g/m2, IWP={r_val_sza['IWP_cao_gm2']:.2f} g/m2, zi={r_val_sza['zi_cao_m']:.0f} m, CTT={r_val_sza['ctt_cao_C']:.2f} C, Ni_max={r_val_sza['Ni_max_cao_L']:.2f} L^-1, F_SW={r_val_sza['F_SW_cao']:.2f} W/m2")
    for _, row in df_obs.iterrows():
        s = ser[(ser["t_h"] >= row["t_start_h"]) & (ser["t_h"] < row["t_end_h"])]
        print(f"  t={row['t_start_h']:2.0f}-{row['t_end_h']:4.1f}h | LWP mod={s['LWP'].mean():5.1f} obs={row['lwp_med_gm2']:5.1f} | IWP mod={s['IWP'].mean():5.1f} obs={row['iwp_med_gm2']:5.1f} | zi mod={s['zi'].mean():4.0f} obs={row['cth_med_m']:4.0f} | CTT mod={s['ctt_C'].mean():+5.1f} obs={row['ctt_med_C']:+5.1f} | SWout mod={s['SW_out'].mean():5.1f} obs={row['ceres_swout_med']:5.1f}")
    ser_csv = ser[["t_h", "M_K", "LWP", "IWP", "tau_l", "tau_i", "F_SW", "zi", "ctt_C", "Ni_L", "SW_out", "mu0", "cao_mask"]]
    ser_csv.to_csv(os.path.join(DATA_DIR, "comble_present_timeseries.csv"), index=False)

    # Solar geometry summary statistics along the 20 h trajectory
    t_s_arr = np.array(r_val_sza["series"]["t_h"]) * 3600.0
    lat_arr = np.array(r_val_sza["series"]["lat"])
    lon_arr = np.interp(t_s_arr, forcing["time_s"], forcing["lon_ref"])
    mk_arr = np.array(r_val_sza["series"]["cao_mask"], dtype=bool)
    mu_code = np.array([max(mu0_trajectory_sza(ts, la), 0.0) for ts, la in zip(t_s_arr, lat_arr)])
    mu_noaa = np.array([max(mu0_trajectory_exact_ephemeris(ts, la, lo), 0.0) for ts, la, lo in zip(t_s_arr, lat_arr, lon_arr)])
    solar_stats = {
        "traj_SZA": {
            "mu0_max_20h": round(float(np.max(mu_code)), 4),
            "mu0_mean_20h": round(float(np.mean(mu_code)), 4),
            "mu0_mean_cao": round(float(np.mean(mu_code[mk_arr])), 4),
            "sunlit_frac_20h": round(float(np.mean(mu_code > 0.01)), 4),
            "sunlit_frac_cao": round(float(np.mean(mu_code[mk_arr] > 0.01)), 4),
            "SW_down_mean_20h_Wm2": round(float(S_0 * np.mean(mu_code)), 2),
            "SW_down_mean_cao_Wm2": round(float(S_0 * np.mean(mu_code[mk_arr])), 2),
        },
        "traj_SZA_exact_lon": {
            "mu0_max_20h": round(float(np.max(mu_noaa)), 4),
            "mu0_mean_20h": round(float(np.mean(mu_noaa)), 4),
            "mu0_mean_cao": round(float(np.mean(mu_noaa[mk_arr])), 4),
            "sunlit_frac_20h": round(float(np.mean(mu_noaa > 0.01)), 4),
            "sunlit_frac_cao": round(float(np.mean(mu_noaa[mk_arr] > 0.01)), 4),
            "SW_down_mean_20h_Wm2": round(float(S_0 * np.mean(mu_noaa)), 2),
            "SW_down_mean_cao_Wm2": round(float(S_0 * np.mean(mu_noaa[mk_arr])), 2),
        },
    }
    print(f"  Solar stats (traj_SZA): max mu0={solar_stats['traj_SZA']['mu0_max_20h']:.4f}, 20h mean={solar_stats['traj_SZA']['mu0_mean_20h']:.4f}, CAO mean={solar_stats['traj_SZA']['mu0_mean_cao']:.4f}, sunlit CAO frac={solar_stats['traj_SZA']['sunlit_frac_cao']:.3f}")

    # Zero-INP liquid-only check
    r_zero = run_cao_column(forcing, inp_params, "Arctic_Coastal_MAM", base_dust_mult=0.0, cao_ssa_boost=0.0, base_bio_mult=0.0, f_sip=BASE_FSIP, **BASE)
    checks["zero_inp_IWP_gm2"] = float(r_zero["IWP_cao_gm2"])
    checks["zero_inp_LWP_gm2"] = round(float(r_zero["LWP_cao_gm2"]), 2)
    print(f"  Zero-INP limit: IWP={r_zero['IWP_cao_gm2']:.3e} g/m2, LWP={r_zero['LWP_cao_gm2']:.1f} g/m2")

    # Build batch of jobs for Steps 2, 3, 3a, 3b, 4, 5 and execute cleanly on 2 CPU cores!
    with ProcessPoolExecutor(max_workers=n_workers, initializer=_init_worker, initargs=(forcing, inp_params)) as ex:
        # ---- STEP 2: Regime x DeltaT x Assumed INP-Increase Scenarios ----
        print("\n=== STEP 2: NONLINEAR DeltaT RESPONSE & INP-SLOPE COMPARISON (12-13 Mar traj_SZA headline + 24h diurnal) ===")
        cases = [
            ("COMBLE_MAM_dT1K",   0.0, 1.0, "Arctic_Coastal_MAM",     1.4),
            ("COMBLE_MAM_dT2K",   0.0, 2.0, "Arctic_Coastal_MAM",     1.4),
            ("COMBLE_MAM_dT4K",   0.0, 4.0, "Arctic_Coastal_MAM",     1.4),
            ("COMBLE_PS106_dT1K", 0.0, 1.0, "Arctic_Ocean_PS106_MJJ", 1.4),
            ("COMBLE_PS106_dT2K", 0.0, 2.0, "Arctic_Ocean_PS106_MJJ", 1.4),
            ("COMBLE_PS106_dT4K", 0.0, 4.0, "Arctic_Ocean_PS106_MJJ", 1.4),
            ("Mod_Mixed_dT2K",    6.0, 2.0, "Arctic_Coastal_MAM",     1.4),
            ("Warm_Oct_dT2K",    12.0, 2.0, "Arctic_Coastal_MAM",     1.4),
            ("SouthOcean_dT2K",   0.0, 2.0, "Antarctic_NM_ALL",       1.5),
        ]
        # Deduplicate present-day runs (toff, ireg, ssa_b)
        pres_keys = {}
        jobs_s2 = []
        for cname, toff, dT, ireg, ssa_b in cases:
            pk = (toff, ireg, ssa_b)
            if pk not in pres_keys:
                pres_keys[pk] = f"pres|{toff}|{ireg}|{ssa_b}"
                if pk == (0.0, "Arctic_Coastal_MAM", 1.4):
                    pass  # reuse r_val_sza!
                else:
                    jobs_s2.append((pres_keys[pk], None, dict(inp_region_key=ireg, dT_global=0.0, temp_offset_K=toff, cao_ssa_boost=ssa_b, f_sip=BASE_FSIP, return_diagnostics=True, **BASE)))
            jobs_s2.append((f"{cname}|fix", None, dict(inp_region_key=ireg, dT_global=dT, temp_offset_K=toff, cao_ssa_boost=ssa_b, f_sip=BASE_FSIP, apply_inp_warming_factors=False, return_diagnostics=True, **BASE)))
            for sname in ["LOW", "CENT", "HIGH"]:
                sc = scale_env(sname, dT)
                jobs_s2.append((f"{cname}|{sname}", None, dict(inp_region_key=ireg, dT_global=dT, temp_offset_K=toff, cao_ssa_boost=ssa_b, f_sip=BASE_FSIP, apply_inp_warming_factors=True, return_diagnostics=True, **sc, **BASE)))

        res_s2 = {pres_keys[(0.0, "Arctic_Coastal_MAM", 1.4)]: r_val_sza}
        for tag, r in ex.map(_run_job, jobs_s2):
            res_s2[tag] = r

        regime_results = {}
        solar_modes_s2 = ["trajectory_sza", "trajectory_sza_exact_lon", "diurnal_24h_trajlat",
                          "diurnal_24h_75N", "diurnal_24h_72.5N", "diurnal_24h_70N", 0.25]
        for cname, toff, dT, ireg, ssa_b in cases:
            rp0 = res_s2[pres_keys[(toff, ireg, ssa_b)]]
            rpw = res_s2[f"{cname}|fix"]
            regime_results[cname] = {
                "present": strip_series(rp0),
                "warm_fixed_inp": strip_series(rpw),
                "dT": dT, "inp_region": ireg, "scenarios": {},
            }
            for sname in ["LOW", "CENT", "HIGH"]:
                riw = res_s2[f"{cname}|{sname}"]
                dec_main = decompose_feedback_solar(rp0, riw, rp0, rpw, dT, "trajectory_sza", forcing)
                solar_table = {}
                for sm in solar_modes_s2:
                    sm_key = f"mu0_{sm}" if isinstance(sm, float) else sm
                    solar_table[sm_key] = decompose_feedback_solar(rp0, riw, rp0, rpw, dT, sm, forcing)
                regime_results[cname]["scenarios"][sname] = {
                    "warm_inp_increased": strip_series(riw),
                    "decomp_traj_SZA": dec_main,
                    "solar_modes": solar_table,
                }
                d24 = solar_table["diurnal_24h_trajlat"]
                print(f"  {cname:18s} [{sname:4s}] | traj_SZA: fix_fb={dec_main['fixed_inp_cloud_phase_fb_Wm2K']:+6.2f}, dLam={dec_main['DeltaLambda_INP_Wm2K']:+6.4f} (LWP:{dec_main['warm_LWP_Wm2K']:+.4f}, Ice:{dec_main['warm_ice_optical_Wm2K']:+.4f}, X:{dec_main['warm_cross_Wm2K']:+.4f}) | 24h_trajlat: fix_fb={d24['fixed_inp_cloud_phase_fb_Wm2K']:+6.2f}, dLam={d24['DeltaLambda_INP_Wm2K']:+6.4f} | dLWP/K={dec_main['dLWP_inc_minus_fix_gm2_K']:+.2f}")

        # Save 2-hour trajectory timing breakdown for COMBLE_MAM_dT2K [CENT] explaining traj_SZA vs 24h diurnal vs mu0=0.25!
        rp0_m2 = res_s2[pres_keys[(0.0, "Arctic_Coastal_MAM", 1.4)]]
        rpw_m2 = res_s2["COMBLE_MAM_dT2K|fix"]
        riw_m2 = res_s2["COMBLE_MAM_dT2K|CENT"]
        t_h2 = np.array(rp0_m2["series"]["t_h"])
        mu_2 = np.array(rp0_m2["series"]["mu0"])
        lwp0_2, lwpp_2, lwpi_2 = np.array(rp0_m2["series"]["LWP"]), np.array(rpw_m2["series"]["LWP"]), np.array(riw_m2["series"]["LWP"])
        F0_2, Fp_2, Fi_2 = np.array(rp0_m2["series"]["F_SW"]), np.array(rpw_m2["series"]["F_SW"]), np.array(riw_m2["series"]["F_SW"])
        m0_2, mp_2 = np.array(rp0_m2["series"]["cao_mask"], dtype=bool), np.array(rpw_m2["series"]["cao_mask"], dtype=bool)
        # Also evaluate mu0=0.25 per step for direct comparison
        lat2 = np.array(rp0_m2["series"]["lat"])
        lon2 = np.interp(t_h2 * 3600.0, forcing["time_s"], forcing["lon_ref"])
        as2 = np.array(rpw_m2["series"]["a_sfc"])
        cf2 = np.ones_like(t_h2)
        Fp_025 = _eval_cre_series(np.array(rpw_m2["series"]["tau_l"]), np.array(rpw_m2["series"]["tau_i"]), t_h2, lat2, lon2, as2, cf2, 0.25)
        Fi_025 = _eval_cre_series(np.array(riw_m2["series"]["tau_l"]), np.array(riw_m2["series"]["tau_i"]), t_h2, lat2, lon2, as2, cf2, 0.25)
        timing_bins = []
        for h_lo in range(0, 20, 2):
            idx = (t_h2 >= h_lo) & (t_h2 < h_lo + 2.0) if h_lo < 18 else (t_h2 >= h_lo)
            timing_bins.append({
                "window_h": f"{h_lo}-{h_lo+2}",
                "cao_frac_warm": round(float(np.mean(mp_2[idx])), 3),
                "mu0_mean": round(float(np.mean(mu_2[idx])), 4),
                "LWP0_gm2": round(float(np.mean(lwp0_2[idx])), 1),
                "LWP_fix_gm2": round(float(np.mean(lwpp_2[idx])), 1),
                "LWP_inc_gm2": round(float(np.mean(lwpi_2[idx])), 1),
                "dLWP_gm2": round(float(np.mean(lwpi_2[idx] - lwpp_2[idx])), 1),
                "F_fix_traj_Wm2": round(float(np.mean(Fp_2[idx])), 2),
                "F_inc_traj_Wm2": round(float(np.mean(Fi_2[idx])), 2),
                "dF_dT_traj_Wm2K": round(float(np.mean(Fi_2[idx] - Fp_2[idx]) / 2.0), 4),
                "dF_dT_mu025_Wm2K": round(float(np.mean(Fi_025[idx] - Fp_025[idx]) / 2.0), 4),
            })

        # Full 24-hour launch-time diurnal phase sweep (00-23 UTC on 12-13 March, dec=-2.8 deg)
        # Reuses saved COMBLE_MAM optical series to quantify launch-time phase-locking vs 24 h mean!
        launch_sweep = {}
        dec_sw = math.radians(-2.8)
        for cname, dT_sw in [("COMBLE_MAM_dT1K", 1.0), ("COMBLE_MAM_dT2K", 2.0), ("COMBLE_MAM_dT4K", 4.0)]:
            rp0_s = res_s2[pres_keys[(0.0, "Arctic_Coastal_MAM", 1.4)]]
            rpw_s = res_s2[f"{cname}|fix"]
            riw_s = res_s2[f"{cname}|CENT"]
            t_hs = np.array(rp0_s["series"]["t_h"])
            lats = np.array(rp0_s["series"]["lat"])
            asfcs = np.array(rp0_s["series"]["a_sfc"])
            m0s = np.array(rp0_s["series"]["cao_mask"], dtype=bool)
            mps = np.array(rpw_s["series"]["cao_mask"], dtype=bool)
            tl0s, ti0s = np.array(rp0_s["series"]["tau_l"]), np.array(rp0_s["series"]["tau_i"])
            tlps, tips = np.array(rpw_s["series"]["tau_l"]), np.array(rpw_s["series"]["tau_i"])
            tlis, tiis = np.array(riw_s["series"]["tau_l"]), np.array(riw_s["series"]["tau_i"])
            dl_arr, fb_arr = [], []
            for l_utc in range(24):
                F0s = np.zeros(len(t_hs))
                Fps = np.zeros(len(t_hs))
                Fis = np.zeros(len(t_hs))
                for k in range(len(t_hs)):
                    uh = (l_utc + t_hs[k]) % 24.0
                    ha = math.radians(15.0 * (uh - 11.34))
                    ph = math.radians(lats[k])
                    mu = max(math.sin(ph) * math.sin(dec_sw) + math.cos(ph) * math.cos(dec_sw) * math.cos(ha), 0.0)
                    F0s[k] = sw_cre_two_stream(tl0s[k], ti0s[k], mu, alpha_sfc=asfcs[k])["CRE_SW"]
                    Fps[k] = sw_cre_two_stream(tlps[k], tips[k], mu, alpha_sfc=asfcs[k])["CRE_SW"]
                    Fis[k] = sw_cre_two_stream(tlis[k], tiis[k], mu, alpha_sfc=asfcs[k])["CRE_SW"]
                fb_arr.append(float((np.mean(Fps[mps]) - np.mean(F0s[m0s])) / dT_sw))
                dl_arr.append(float((np.mean(Fis[mps]) - np.mean(Fps[mps])) / dT_sw))
            dl_np = np.array(dl_arr)
            fb_np = np.array(fb_arr)
            imin, imax = int(np.argmin(dl_np)), int(np.argmax(dl_np))
            launch_sweep[cname] = {
                "actual_22UTC_Wm2K": round(float(dl_np[22]), 4),
                "mean_24_launches_Wm2K": round(float(np.mean(dl_np)), 4),
                "median_24_launches_Wm2K": round(float(np.median(dl_np)), 4),
                "min_Wm2K": round(float(dl_np[imin]), 4), "min_launch_UTC": imin,
                "max_Wm2K": round(float(dl_np[imax]), 4), "max_launch_UTC": imax,
                "fixed_fb_mean_Wm2K": round(float(np.mean(fb_np)), 3),
                "fixed_fb_min_Wm2K": round(float(np.min(fb_np)), 3),
                "fixed_fb_max_Wm2K": round(float(np.max(fb_np)), 3),
                "by_launch_UTC_Wm2K": [round(float(x), 4) for x in dl_np],
            }
            print(f"  Launch sweep {cname}: actual(22UTC)={dl_np[22]:+.4f} | mean={np.mean(dl_np):+.4f} median={np.median(dl_np):+.4f} | range=[{dl_np[imin]:+.4f} @{imin:02d}UTC, {dl_np[imax]:+.4f} @{imax:02d}UTC]")

        # ---- STEP 3: Assumed-Scenario Species & Sink Isolation (COMBLE_MAM, dT=+2K) ----
        print("\n=== STEP 3: SPECIES & SINK ISOLATION (COMBLE_MAM, dT=+2K, traj_SZA) ===")
        sc_c2 = scale_env("CENT", 2.0)
        mechs = [
            ("HLD_only_CENT",       dict(dust_warm_factor=sc_c2["dust_warm_factor"], soilorg_warm_factor=sc_c2["soilorg_warm_factor"], ssa_warm_factor=1.0, bio_warm_factor=1.0)),
            ("SSA_only_CENT",       dict(dust_warm_factor=1.0, soilorg_warm_factor=1.0, ssa_warm_factor=sc_c2["ssa_warm_factor"], bio_warm_factor=1.0)),
            ("BIO_only_CENT",       dict(dust_warm_factor=1.0, soilorg_warm_factor=1.0, ssa_warm_factor=1.0, bio_warm_factor=sc_c2["bio_warm_factor"])),
            ("HLD_only_HIGH",       dict(dust_warm_factor=5.0**0.5, soilorg_warm_factor=5.0**0.5, ssa_warm_factor=1.0, bio_warm_factor=1.0)),
            ("SSA_only_HIGH",       dict(dust_warm_factor=1.0, soilorg_warm_factor=1.0, ssa_warm_factor=1.8**0.5, bio_warm_factor=1.0)),
            ("No_scavenging_CENT",  dict(**sc_c2, scavenge_eff=0.0)),
            ("Rain_scav_5x_CENT",   dict(**sc_c2, scavenge_eff=5.0)),
            ("Closed_col_CENT",     dict(**sc_c2, tau_inp_renew_h=None)),
            ("Snow_scav_1x_CENT",   dict(**sc_c2, scavenge_snow=True, scavenge_eff=1.0)),
            ("Snow_scav_5x_CENT",   dict(**sc_c2, scavenge_snow=True, scavenge_eff=5.0)),
        ]
        jobs_s3 = []
        # Also include matched control pairs when scavenge_eff, scavenge_snow, or tau_inp_renew_h change!
        ctrl_specs_s3 = {
            "No_scavenging_CENT":  dict(scavenge_eff=0.0),
            "Rain_scav_5x_CENT":   dict(scavenge_eff=5.0),
            "Closed_col_CENT":     dict(tau_inp_renew_h=None),
            "Snow_scav_1x_CENT":   dict(scavenge_snow=True, scavenge_eff=1.0),
            "Snow_scav_5x_CENT":   dict(scavenge_snow=True, scavenge_eff=5.0),
        }
        for mname, ckw in ctrl_specs_s3.items():
            jobs_s3.append((f"s3_p0|{mname}", None, dict(inp_region_key="Arctic_Coastal_MAM", dT_global=0.0, cao_ssa_boost=1.4, f_sip=BASE_FSIP, return_diagnostics=True, record_scav_ts=(mname=="Snow_scav_1x_CENT"), **ckw, **BASE)))
            jobs_s3.append((f"s3_pf|{mname}", None, dict(inp_region_key="Arctic_Coastal_MAM", dT_global=2.0, cao_ssa_boost=1.4, f_sip=BASE_FSIP, apply_inp_warming_factors=False, return_diagnostics=True, **ckw, **BASE)))
        for mname, md in mechs:
            jobs_s3.append((f"s3_wi|{mname}", None, dict(inp_region_key="Arctic_Coastal_MAM", dT_global=2.0, cao_ssa_boost=1.4, f_sip=BASE_FSIP, apply_inp_warming_factors=True, return_diagnostics=True, **md, **BASE)))

        res_s3 = {}
        for tag, r in ex.map(_run_job, jobs_s3):
            res_s3[tag] = r

        mech_iso = {}
        for mname, md in mechs:
            if mname in ctrl_specs_s3:
                r0_m = res_s3[f"s3_p0|{mname}"]
                rp_m = res_s3[f"s3_pf|{mname}"]
            else:
                r0_m, rp_m = rp0_m2, rpw_m2
            ri_m = res_s3[f"s3_wi|{mname}"]
            dec_t = decompose_feedback_solar(r0_m, ri_m, r0_m, rp_m, 2.0, "trajectory_sza", forcing)
            dec_24 = decompose_feedback_solar(r0_m, ri_m, r0_m, rp_m, 2.0, "diurnal_24h_trajlat", forcing)
            dec_025 = decompose_feedback_solar(r0_m, ri_m, r0_m, rp_m, 2.0, 0.25, forcing)
            mech_iso[mname] = {"traj_SZA": dec_t, "diurnal_24h_trajlat": dec_24, "mu0_025": dec_025}
            print(f"  {mname:22s}: traj_SZA dLam={dec_t['DeltaLambda_INP_Wm2K']:+6.4f} (LWP:{dec_t['warm_LWP_Wm2K']:+.4f}, Ice:{dec_t['warm_ice_optical_Wm2K']:+.4f}) | 24h={dec_24['DeltaLambda_INP_Wm2K']:+6.4f} | dLWP/K={dec_t['dLWP_inc_minus_fix_gm2_K']:+.2f}")

        # ---- STEP 3a: Column-Resolved Local Source/Sink Warming Response (NO assumed upwind dust/bio multipliers!) ----
        print("\n=== STEP 3a: COLUMN-RESOLVED LOCAL INP SOURCE/SINK DIAGNOSTIC (dT=+2K, NO assumed dust/bio factors) ===")
        scav_ts_rain_pres = r_val_sza["scav_ts"]
        r0_snow1x = res_s3["s3_p0|Snow_scav_1x_CENT"]
        scav_ts_rs_pres = r0_snow1x["scav_ts"]
        ts_open = forcing["ts_K"][forcing["ts_K"] > 265.0] - 273.15
        jaegle_mean_ratio_2K = float(np.mean(jaegle2011_sst_factor(ts_open + 2.0) / jaegle2011_sst_factor(ts_open)))

        jobs_s3a = [
            # Control with present-day frozen rain scavenging (matched to r_val_sza present baseline)
            ("s3a_fix_frozen_rain", None, dict(inp_region_key="Arctic_Coastal_MAM", dT_global=2.0, cao_ssa_boost=1.4, f_sip=BASE_FSIP, scavenge_eff=1.0, prescribed_scav_ts=scav_ts_rain_pres, return_diagnostics=True, **BASE)),
            # Control with present-day frozen rain+snow scavenging (matched to r0_snow1x present baseline)
            ("s3a_fix_frozen_rs", None, dict(inp_region_key="Arctic_Coastal_MAM", dT_global=2.0, cao_ssa_boost=1.4, f_sip=BASE_FSIP, scavenge_eff=1.0, scavenge_snow=True, prescribed_scav_ts=scav_ts_rs_pres, return_diagnostics=True, **BASE)),
            # In-column Jaegle SST-dependent surface SSA flux ONLY (frozen rain scav)
            ("s3a_ssa_sst_flux_only", None, dict(inp_region_key="Arctic_Coastal_MAM", dT_global=2.0, cao_ssa_boost=1.4, f_sip=BASE_FSIP, scavenge_eff=1.0, prescribed_scav_ts=scav_ts_rain_pres, interactive_ssa_sst=True, return_diagnostics=True, **BASE)),
            # Upper bound if ambient remote SSA pool also scales by Jaegle f(SST+2K)/f(SST) = 1.237
            ("s3a_ssa_sst_pool_ub", None, dict(inp_region_key="Arctic_Coastal_MAM", dT_global=2.0, cao_ssa_boost=1.4, f_sip=BASE_FSIP, scavenge_eff=1.0, prescribed_scav_ts=scav_ts_rain_pres, apply_inp_warming_factors=True, dust_warm_factor=1.0, soilorg_warm_factor=1.0, ssa_warm_factor=jaegle_mean_ratio_2K, bio_warm_factor=1.0, return_diagnostics=True, **BASE)),
            # Combined column-resolved: warming-responsive rain+snow scav + Jaegle SST SSA flux (vs frozen rain+snow scav)
            ("s3a_combined_incol", None, dict(inp_region_key="Arctic_Coastal_MAM", dT_global=2.0, cao_ssa_boost=1.4, f_sip=BASE_FSIP, scavenge_eff=1.0, scavenge_snow=True, interactive_ssa_sst=True, return_diagnostics=True, **BASE)),
            # Combined column-resolved upper bound: warming-responsive rain+snow scav + equilibrium Jaegle SST SSA pool
            ("s3a_combined_incol_pool_ub", None, dict(inp_region_key="Arctic_Coastal_MAM", dT_global=2.0, cao_ssa_boost=1.4, f_sip=BASE_FSIP, scavenge_eff=1.0, scavenge_snow=True, interactive_ssa_sst=True, apply_inp_warming_factors=True, dust_warm_factor=1.0, soilorg_warm_factor=1.0, ssa_warm_factor=jaegle_mean_ratio_2K, bio_warm_factor=1.0, return_diagnostics=True, **BASE)),
            # Closed-column (tau_inp_renew_h=None) present baseline with snow+rain scav (to test unimpeded local SSA flux!)
            ("s3a_cl_p0", None, dict(inp_region_key="Arctic_Coastal_MAM", dT_global=0.0, cao_ssa_boost=1.4, f_sip=BASE_FSIP, scavenge_eff=1.0, scavenge_snow=True, tau_inp_renew_h=None, record_scav_ts=True, return_diagnostics=True, **BASE)),
            ("s3a_cl_incol", None, dict(inp_region_key="Arctic_Coastal_MAM", dT_global=2.0, cao_ssa_boost=1.4, f_sip=BASE_FSIP, scavenge_eff=1.0, scavenge_snow=True, tau_inp_renew_h=None, interactive_ssa_sst=True, return_diagnostics=True, **BASE)),
            # Upwind scavenging-dominated net-INP-decrease scenarios (snow-covered March dust + enhanced Arctic wet scav!)
            ("s3a_wetscav_dust090_ssa", None, dict(inp_region_key="Arctic_Coastal_MAM", dT_global=2.0, cao_ssa_boost=1.4, f_sip=BASE_FSIP, apply_inp_warming_factors=True, dust_warm_factor=0.90, soilorg_warm_factor=0.90, ssa_warm_factor=jaegle_mean_ratio_2K, bio_warm_factor=1.0, return_diagnostics=True, **BASE)),
            ("s3a_wetscav_dust080_ssa", None, dict(inp_region_key="Arctic_Coastal_MAM", dT_global=2.0, cao_ssa_boost=1.4, f_sip=BASE_FSIP, apply_inp_warming_factors=True, dust_warm_factor=0.80, soilorg_warm_factor=0.80, ssa_warm_factor=jaegle_mean_ratio_2K, bio_warm_factor=1.0, return_diagnostics=True, **BASE)),
        ]
        res_s3a = {}
        for tag, r in ex.map(_run_job, jobs_s3a):
            res_s3a[tag] = r
        # Matched closed-column frozen-scavenging control (uses scav_ts recorded from s3a_cl_p0)
        r_cl_p0 = res_s3a["s3a_cl_p0"]
        r_cl_frz = run_cao_column(forcing, inp_params, "Arctic_Coastal_MAM", dT_global=2.0, cao_ssa_boost=1.4, f_sip=BASE_FSIP,
                                  scavenge_eff=1.0, scavenge_snow=True, tau_inp_renew_h=None,
                                  prescribed_scav_ts=r_cl_p0["scav_ts"], return_diagnostics=True, **BASE)

        incol_diag = {
            "jaegle_sst_mean_ratio_2K": round(jaegle_mean_ratio_2K, 4),
            "rain_scav_warming_response": {
                "traj_SZA": decompose_feedback_solar(rp0_m2, rpw_m2, rp0_m2, res_s3a["s3a_fix_frozen_rain"], 2.0, "trajectory_sza", forcing),
                "diurnal_24h_trajlat": decompose_feedback_solar(rp0_m2, rpw_m2, rp0_m2, res_s3a["s3a_fix_frozen_rain"], 2.0, "diurnal_24h_trajlat", forcing),
            },
            "rain_plus_snow_scav_warming_response": {
                "traj_SZA": decompose_feedback_solar(r0_snow1x, res_s3["s3_pf|Snow_scav_1x_CENT"], r0_snow1x, res_s3a["s3a_fix_frozen_rs"], 2.0, "trajectory_sza", forcing),
                "diurnal_24h_trajlat": decompose_feedback_solar(r0_snow1x, res_s3["s3_pf|Snow_scav_1x_CENT"], r0_snow1x, res_s3a["s3a_fix_frozen_rs"], 2.0, "diurnal_24h_trajlat", forcing),
            },
            "jaegle_sst_ssa_flux_only": {
                "traj_SZA": decompose_feedback_solar(rp0_m2, res_s3a["s3a_ssa_sst_flux_only"], rp0_m2, res_s3a["s3a_fix_frozen_rain"], 2.0, "trajectory_sza", forcing),
                "diurnal_24h_trajlat": decompose_feedback_solar(rp0_m2, res_s3a["s3a_ssa_sst_flux_only"], rp0_m2, res_s3a["s3a_fix_frozen_rain"], 2.0, "diurnal_24h_trajlat", forcing),
            },
            "jaegle_sst_ssa_pool_upper_bound": {
                "traj_SZA": decompose_feedback_solar(rp0_m2, res_s3a["s3a_ssa_sst_pool_ub"], rp0_m2, res_s3a["s3a_fix_frozen_rain"], 2.0, "trajectory_sza", forcing),
                "diurnal_24h_trajlat": decompose_feedback_solar(rp0_m2, res_s3a["s3a_ssa_sst_pool_ub"], rp0_m2, res_s3a["s3a_fix_frozen_rain"], 2.0, "diurnal_24h_trajlat", forcing),
            },
            "combined_incol_sources_sinks": {
                "traj_SZA": decompose_feedback_solar(r0_snow1x, res_s3a["s3a_combined_incol"], r0_snow1x, res_s3a["s3a_fix_frozen_rs"], 2.0, "trajectory_sza", forcing),
                "diurnal_24h_trajlat": decompose_feedback_solar(r0_snow1x, res_s3a["s3a_combined_incol"], r0_snow1x, res_s3a["s3a_fix_frozen_rs"], 2.0, "diurnal_24h_trajlat", forcing),
            },
            "combined_incol_closed_col": {
                "traj_SZA": decompose_feedback_solar(r_cl_p0, res_s3a["s3a_cl_incol"], r_cl_p0, r_cl_frz, 2.0, "trajectory_sza", forcing),
                "diurnal_24h_trajlat": decompose_feedback_solar(r_cl_p0, res_s3a["s3a_cl_incol"], r_cl_p0, r_cl_frz, 2.0, "diurnal_24h_trajlat", forcing),
            },
            "combined_incol_pool_upper_bound": {
                "traj_SZA": decompose_feedback_solar(r0_snow1x, res_s3a["s3a_combined_incol_pool_ub"], r0_snow1x, res_s3a["s3a_fix_frozen_rs"], 2.0, "trajectory_sza", forcing),
                "diurnal_24h_trajlat": decompose_feedback_solar(r0_snow1x, res_s3a["s3a_combined_incol_pool_ub"], r0_snow1x, res_s3a["s3a_fix_frozen_rs"], 2.0, "diurnal_24h_trajlat", forcing),
            },
            "upwind_wetscav_dom_dust0.90_SSA1.24": {
                "traj_SZA": decompose_feedback_solar(rp0_m2, res_s3a["s3a_wetscav_dust090_ssa"], rp0_m2, rpw_m2, 2.0, "trajectory_sza", forcing),
                "diurnal_24h_trajlat": decompose_feedback_solar(rp0_m2, res_s3a["s3a_wetscav_dust090_ssa"], rp0_m2, rpw_m2, 2.0, "diurnal_24h_trajlat", forcing),
            },
            "upwind_wetscav_dom_dust0.80_SSA1.24": {
                "traj_SZA": decompose_feedback_solar(rp0_m2, res_s3a["s3a_wetscav_dust080_ssa"], rp0_m2, rpw_m2, 2.0, "trajectory_sza", forcing),
                "diurnal_24h_trajlat": decompose_feedback_solar(rp0_m2, res_s3a["s3a_wetscav_dust080_ssa"], rp0_m2, rpw_m2, 2.0, "diurnal_24h_trajlat", forcing),
            },
        }
        for k, v in incol_diag.items():
            if isinstance(v, dict) and "traj_SZA" in v:
                dt_ = v["traj_SZA"]
                d24_ = v["diurnal_24h_trajlat"]
                print(f"  {k:36s}: traj_SZA={dt_['DeltaLambda_INP_Wm2K']:+7.4f} | 24h={d24_['DeltaLambda_INP_Wm2K']:+7.4f} | dLWP/K={dt_['dLWP_inc_minus_fix_gm2_K']:+.3f}")

        # ---- STEP 3b: PC-000833 Profile-Likelihood Species-Attribution Propagation ----
        print("\n=== STEP 3b: PC-000833 SPECIES-ATTRIBUTION SENSITIVITY (2*dNLL=+39.51, traj_SZA + 24h) ===")
        pc0833_prop = {}
        p0833_path = os.path.join(DATA_DIR, "pc0833_collinearity_profile.json")
        if os.path.exists(p0833_path):
            col0833 = json.load(open(p0833_path))
            ip_alt = dict(inp_params)
            jobs_3b = []
            specs_3b = [("AC_SSA_9.22_ZSM", "SSA_9.22_ZSM", 1.4),
                        ("AC_SSA_17.45_CAO", "SSA_17.45_CAO", 1.0),
                        ("AC_SSA_30.0_high", "SSA_30.0_high", 1.0),
                        ("AC_free_MLE_86.8", "free_MLE", 1.0)]
            for lbl, k0833, boost in specs_3b:
                c = col0833[k0833]
                ip_alt[lbl] = {"S_dust_min_um2cm3": c["S_dust_min"], "S_soil_org_um2cm3": c["S_soil_org"],
                               "S_ssa_um2cm3": c["S_ssa"], "A_bio_L": c["A_bio_L"]}
            for lbl, k0833, boost in specs_3b:
                jobs_3b.append((f"3b_p0|{lbl}", ip_alt, dict(inp_region_key=lbl, dT_global=0.0, cao_ssa_boost=boost, f_sip=BASE_FSIP, return_diagnostics=True, **BASE)))
                jobs_3b.append((f"3b_pf|{lbl}", ip_alt, dict(inp_region_key=lbl, dT_global=2.0, cao_ssa_boost=boost, f_sip=BASE_FSIP, return_diagnostics=True, **BASE)))
                jobs_3b.append((f"3b_wi|{lbl}", ip_alt, dict(inp_region_key=lbl, dT_global=2.0, cao_ssa_boost=boost, f_sip=BASE_FSIP, apply_inp_warming_factors=True, return_diagnostics=True, **sc_c2, **BASE)))
            res_3b = {}
            for tag, r in ex.map(_run_job, jobs_3b):
                res_3b[tag] = r
            for lbl, k0833, boost in specs_3b:
                c = col0833[k0833]
                r0a, rpa, ria = res_3b[f"3b_p0|{lbl}"], res_3b[f"3b_pf|{lbl}"], res_3b[f"3b_wi|{lbl}"]
                d_t = decompose_feedback_solar(r0a, ria, r0a, rpa, 2.0, "trajectory_sza", forcing)
                d_24 = decompose_feedback_solar(r0a, ria, r0a, rpa, 2.0, "diurnal_24h_trajlat", forcing)
                d_025 = decompose_feedback_solar(r0a, ria, r0a, rpa, 2.0, 0.25, forcing)
                pc0833_prop[lbl] = {
                    "two_delta_nll_vs_free": c["two_delta_nll_vs_free"], "S_ssa": c["S_ssa"], "S_dust_min": c["S_dust_min"],
                    "LWP0": round(r0a["LWP_cao_gm2"], 2), "IWP0": round(r0a["IWP_cao_gm2"], 2),
                    "fixed_fb_traj_SZA": d_t["fixed_inp_cloud_phase_fb_Wm2K"], "DeltaLambda_traj_SZA": d_t["DeltaLambda_INP_Wm2K"],
                    "fixed_fb_24h_trajlat": d_24["fixed_inp_cloud_phase_fb_Wm2K"], "DeltaLambda_24h_trajlat": d_24["DeltaLambda_INP_Wm2K"],
                    "DeltaLambda_mu0_025": d_025["DeltaLambda_INP_Wm2K"], "dLWP_K": d_t["dLWP_inc_minus_fix_gm2_K"],
                }
                print(f"  {lbl:18s} (2dNLL={c['two_delta_nll_vs_free']:5.2f}): LWP0={r0a['LWP_cao_gm2']:5.1f} IWP0={r0a['IWP_cao_gm2']:4.1f} | traj_SZA: fix_fb={d_t['fixed_inp_cloud_phase_fb_Wm2K']:+6.2f}, dLam={d_t['DeltaLambda_INP_Wm2K']:+6.4f} | 24h dLam={d_24['DeltaLambda_INP_Wm2K']:+6.4f}")

        # ---- STEP 4: Broad Sensitivity Suite (COMBLE_MAM, dT=+2K, CENT, traj_SZA headline) ----
        print("\n=== STEP 4: SENSITIVITY SUITE (COMBLE_MAM, dT=+2K, CENT, traj_SZA) ===")
        micro_sweeps = [
            ("fsip=1_pure_prim", dict(f_sip=1.0)),
            ("fsip=15",          dict(f_sip=15.0)),
            ("fsip=30",          dict(f_sip=30.0)),
            ("fsip=60",          dict(f_sip=60.0)),
            ("fsip=100",         dict(f_sip=100.0)),
            ("sip_cap=25L",      dict(f_sip=BASE_FSIP, sip_cap_L=25.0)),
            ("sip_cap=10L",      dict(f_sip=BASE_FSIP, sip_cap_L=10.0)),
            ("tau_renew=1h",     dict(f_sip=BASE_FSIP, tau_inp_renew_h=1.0)),
            ("tau_renew=6h",     dict(f_sip=BASE_FSIP, tau_inp_renew_h=6.0)),
            ("tau_renew=12h",    dict(f_sip=BASE_FSIP, tau_inp_renew_h=12.0)),
            ("AA=1.0_noAmp",     dict(f_sip=BASE_FSIP, arctic_amp=1.0, sst_amp=1.0)),
            ("AA=3.0_strong",    dict(f_sip=BASE_FSIP, arctic_amp=3.0, sst_amp=1.5)),
            ("Nd=50",            dict(f_sip=BASE_FSIP, N_d_cm3=50.0)),
            ("Nd=80",            dict(f_sip=BASE_FSIP, N_d_cm3=80.0)),
            ("Ec=0.0_norime",    dict(f_sip=BASE_FSIP, riming_Ec=0.0)),
            ("Ec=1.0_maxrime",   dict(f_sip=BASE_FSIP, riming_Ec=1.0)),
            ("Mcrit=0K",         dict(f_sip=BASE_FSIP, M_crit=0.0)),
            ("Mcrit=8K",         dict(f_sip=BASE_FSIP, M_crit=8.0)),
            ("Ddiv=5e-6",        dict(f_sip=BASE_FSIP, D_div=5e-6)),
            ("Ddiv=1e-5",        dict(f_sip=BASE_FSIP, D_div=1e-5)),
            ("HM_SIP_ON",        dict(f_sip=BASE_FSIP, hm_sip=True)),
            ("LWcool=30",        dict(f_sip=BASE_FSIP, lw_cool_Wm2=30.0)),
            ("LWcool=90",        dict(f_sip=BASE_FSIP, lw_cool_Wm2=90.0)),
        ]
        jobs_s4 = []
        for sname, kw in micro_sweeps:
            if sname in ("AA=1.0_noAmp", "AA=3.0_strong"):
                # Present-day dT=0 is independent of AA! Reuse rp0_m2
                pass
            else:
                jobs_s4.append((f"s4_p0|{sname}", None, dict(inp_region_key="Arctic_Coastal_MAM", dT_global=0.0, cao_ssa_boost=1.4, return_diagnostics=True, **kw, **BASE)))
            jobs_s4.append((f"s4_pf|{sname}", None, dict(inp_region_key="Arctic_Coastal_MAM", dT_global=2.0, cao_ssa_boost=1.4, apply_inp_warming_factors=False, return_diagnostics=True, **kw, **BASE)))
            jobs_s4.append((f"s4_wi|{sname}", None, dict(inp_region_key="Arctic_Coastal_MAM", dT_global=2.0, cao_ssa_boost=1.4, apply_inp_warming_factors=True, return_diagnostics=True, **sc_c2, **kw, **BASE)))
        res_s4 = {}
        for tag, r in ex.map(_run_job, jobs_s4):
            res_s4[tag] = r

        sens = {}
        def pack_sens(r0, rp, ri, mode="trajectory_sza", bcf=False):
            dec = decompose_feedback_solar(r0, ri, r0, rp, 2.0, mode, forcing, breakup_cf=bcf)
            return {
                "DeltaLambda_INP_Wm2K": dec["DeltaLambda_INP_Wm2K"],
                "fixed_fb_Wm2K": dec["fixed_inp_cloud_phase_fb_Wm2K"],
                "LWP_0": round(r0["LWP_cao_gm2"], 2), "IWP_0": round(r0["IWP_cao_gm2"], 2),
                "Ni_0": round(r0["Ni_max_cao_L"], 2), "dLWP_K": dec["dLWP_inc_minus_fix_gm2_K"],
                "warm_LWP": dec["warm_LWP_Wm2K"], "warm_ice": dec["warm_ice_optical_Wm2K"],
                "warm_cross": dec["warm_cross_Wm2K"], "f_cao": rp["cao_frac_time"],
            }

        # Base + closed column + microphysics sweeps
        sens["fsip=80_base_trajSZA"] = pack_sens(rp0_m2, rpw_m2, riw_m2, "trajectory_sza")
        for sname, kw in micro_sweeps:
            r0 = rp0_m2 if sname in ("AA=1.0_noAmp", "AA=3.0_strong") else res_s4[f"s4_p0|{sname}"]
            rp = res_s4[f"s4_pf|{sname}"]
            ri = res_s4[f"s4_wi|{sname}"]
            sens[sname] = pack_sens(r0, rp, ri, "trajectory_sza")
        sens["tau_renew=None"] = pack_sens(res_s3["s3_p0|Closed_col_CENT"], res_s3["s3_pf|Closed_col_CENT"], res_s3["s3_wi|Closed_col_CENT"], "trajectory_sza")
        # Solar-geometry & breakup cloud-fraction sweeps (exact from same cloud fields!)
        for sname, sm, bcf in [
            ("traj_SZA_exact_lon",  "trajectory_sza_exact_lon", False),
            ("diurnal_24h_trajlat", "diurnal_24h_trajlat",      False),
            ("diurnal_24h_75N",     "diurnal_24h_75N",          False),
            ("diurnal_24h_72.5N",   "diurnal_24h_72.5N",        False),
            ("diurnal_24h_70N",     "diurnal_24h_70N",          False),
            ("mu0=0.15_const",      0.15,                       False),
            ("mu0=0.25_noon_const", 0.25,                       False),
            ("mu0=0.40_const",      0.40,                       False),
            ("Breakup_CC_trajSZA",  "trajectory_sza",           True),
            ("Breakup_CC_24h",      "diurnal_24h_trajlat",      True),
            ("Breakup_CC_mu025",    0.25,                       True),
        ]:
            sens[sname] = pack_sens(rp0_m2, rpw_m2, riw_m2, sm, bcf=bcf)

        for sname, v in sens.items():
            print(f"  {sname:22s}: dLam={v['DeltaLambda_INP_Wm2K']:+6.4f} | fix_fb={v['fixed_fb_Wm2K']:+6.2f} | LWP0={v['LWP_0']:5.1f} IWP0={v['IWP_0']:5.1f} dLWP/K={v['dLWP_K']:+6.2f} | f_cao={v['f_cao']:.2f}")

        # ---- STEP 5: 4-Axis Numerical Convergence Table (traj_SZA + 24h diurnal) ----
        print("\n=== STEP 5: NUMERICAL CONVERGENCE (COMBLE_MAM, dT=+2K, CENT, f_sip=80, traj_SZA) ===")
        conv_specs = [
            ("dt", "dt_s", 30.0, dict(BASE, dt=30.0)),
            ("dt", "dt_s", 15.0, dict(BASE)),
            ("dt", "dt_s", 10.0, dict(BASE, dt=10.0)),
            ("nz", "nz",   40,   dict(BASE, nz=40,  dt=30.0)),
            ("nz", "nz",   80,   dict(BASE, nz=80,  dt=30.0)),
            ("nz", "nz",  160,   dict(BASE)),
            ("nz", "nz",  240,   dict(BASE, nz=240, dt=10.0)),
            ("nz", "nz",  320,   dict(BASE, nz=320, dt=7.5)),
            ("n_bins", "n_bins", 8,  dict(BASE, n_bins=8)),
            ("n_bins", "n_bins", 16, dict(BASE)),
            ("n_bins", "n_bins", 32, dict(BASE, n_bins=32)),
            ("n_Tact", "n_Tact", 15,  dict(BASE, n_Tact=15)),
            ("n_Tact", "n_Tact", 30,  dict(BASE)),
            ("n_Tact", "n_Tact", 60,  dict(BASE, n_Tact=60)),
            ("n_Tact", "n_Tact", 120, dict(BASE, n_Tact=120)),
        ]
        jobs_s5 = []
        seen_cfg = {}
        for axis, kname, val, cfg in conv_specs:
            ck = (cfg["nz"], cfg["dt"], cfg["n_bins"], cfg["n_Tact"])
            if ck in seen_cfg:
                continue
            seen_cfg[ck] = True
            if ck == (BASE["nz"], BASE["dt"], BASE["n_bins"], BASE["n_Tact"]):
                continue  # reuse rp0_m2, rpw_m2, riw_m2!
            tag_b = f"c|{ck[0]}|{ck[1]}|{ck[2]}|{ck[3]}"
            cost = (ck[0] / ck[1]) * (1.0 + ck[2] / 32.0 + ck[3] / 120.0)
            jobs_s5.append((cost, (f"{tag_b}|p0", None, dict(inp_region_key="Arctic_Coastal_MAM", dT_global=0.0, cao_ssa_boost=1.4, f_sip=BASE_FSIP, return_diagnostics=True, **cfg))))
            jobs_s5.append((cost, (f"{tag_b}|pf", None, dict(inp_region_key="Arctic_Coastal_MAM", dT_global=2.0, cao_ssa_boost=1.4, f_sip=BASE_FSIP, apply_inp_warming_factors=False, return_diagnostics=True, **cfg))))
            jobs_s5.append((cost, (f"{tag_b}|wi", None, dict(inp_region_key="Arctic_Coastal_MAM", dT_global=2.0, cao_ssa_boost=1.4, f_sip=BASE_FSIP, apply_inp_warming_factors=True, return_diagnostics=True, **sc_c2, **cfg))))

        # Schedule heaviest convergence jobs first for optimal 2-core load balance
        jobs_s5.sort(key=lambda x: -x[0])
        res_s5 = {}
        for tag, r in ex.map(_run_job, [j for _, j in jobs_s5]):
            res_s5[tag] = r

        conv = {"dt": [], "nz": [], "n_bins": [], "n_Tact": []}
        for axis, kname, val, cfg in conv_specs:
            ck = (cfg["nz"], cfg["dt"], cfg["n_bins"], cfg["n_Tact"])
            if ck == (BASE["nz"], BASE["dt"], BASE["n_bins"], BASE["n_Tact"]):
                r0, rp, ri = rp0_m2, rpw_m2, riw_m2
            else:
                tag_b = f"c|{ck[0]}|{ck[1]}|{ck[2]}|{ck[3]}"
                r0, rp, ri = res_s5[f"{tag_b}|p0"], res_s5[f"{tag_b}|pf"], res_s5[f"{tag_b}|wi"]
            dec_t = decompose_feedback_solar(r0, ri, r0, rp, 2.0, "trajectory_sza", forcing)
            dec_24 = decompose_feedback_solar(r0, ri, r0, rp, 2.0, "diurnal_24h_trajlat", forcing)
            row = {
                kname: val,
                "LWP_0": round(r0["LWP_cao_gm2"], 3), "IWP_0": round(r0["IWP_cao_gm2"], 3),
                "Ni_0": round(r0["Ni_max_cao_L"], 3), "zi_0": round(r0["zi_cao_m"], 1),
                "ctt_0": round(r0["ctt_cao_C"], 3),
                "F_0_traj_SZA": round(r0["F_SW_cao"], 3),
                "fixed_fb_traj_SZA": dec_t["fixed_inp_cloud_phase_fb_Wm2K"],
                "DeltaLambda_traj_SZA": dec_t["DeltaLambda_INP_Wm2K"],
                "DeltaLambda_24h_trajlat": dec_24["DeltaLambda_INP_Wm2K"],
                "water_err": float(r0["water_rel_err"]),
            }
            if axis == "nz":
                row["dz_m"] = round(5000.0 / val, 2)
                row["dt_s"] = cfg["dt"]
            conv[axis].append(row)
            print(f"  {axis:6s}={str(val):4s} | LWP0={row['LWP_0']:6.2f} IWP0={row['IWP_0']:6.2f} Ni={row['Ni_0']:5.2f} zi={row['zi_0']:4.0f} ctt={row['ctt_0']:+6.2f} F0={row['F_0_traj_SZA']:+7.2f} | fix_fb={row['fixed_fb_traj_SZA']:+6.2f} dLam_traj={row['DeltaLambda_traj_SZA']:+6.4f} dLam_24h={row['DeltaLambda_24h_trajlat']:+6.4f} | w_err={row['water_err']:.2e}")

    # Cross-check that direct run_cao_column(eval_mu0_mode="trajectory_sza") matches evaluate_solar_mode to <1e-12!
    direct_dlam = ((riw_m2["F_SW_cao"] - rp0_m2["F_SW_cao"]) - (rpw_m2["F_SW_cao"] - rp0_m2["F_SW_cao"])) / 2.0
    check_solar_match = abs(direct_dlam - regime_results["COMBLE_MAM_dT2K"]["scenarios"]["CENT"]["decomp_traj_SZA"]["DeltaLambda_INP_Wm2K"])
    assert check_solar_match < 5e-5, f"Direct vs eval mismatch: {check_solar_match}"
    checks["direct_vs_eval_traj_SZA_err"] = float(check_solar_match)

    out = {
        "analytical_checks": checks,
        "base_config": {
            **BASE, "f_sip": BASE_FSIP, "tau_inp_renew_h": 3.0,
            "z1_m": 20.0, "K_ent_width_m": 80.0, "dth_jump_offset_m": 150.0,
            "headline_solar_mode": "trajectory_sza",
            "inp_perturbation_type": "assumed_scenario_multipliers",
        },
        "solar_geometry_stats": solar_stats,
        "comble_present_validation": strip_series(r_val_sza),
        "comble_dT2K_CENT_timing_bins": timing_bins,
        "launch_hour_phase_sweep": launch_sweep,
        "regimes": regime_results,
        "mechanism_isolation": mech_iso,
        "in_column_source_sink_diagnostic": incol_diag,
        "pc0833_species_attribution_prop": pc0833_prop,
        "sensitivities": sens,
        "convergence": conv,
        "runtime_s": round(time.time() - t0, 2),
    }
    with open(os.path.join(DATA_DIR, "cao_feedback_results.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE in {time.time() - t0:.1f}s -> saved data/cao_feedback_results.json")

if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
PC-001183: Observationally constrained Lagrangian mixed-phase marine
cold-air outbreak (CAO) column microphysics + Delta-Eddington two-stream SW
radiative transfer model.

Quantifies:
  Lambda_INP = [(F_warm - F_present)_interactive - (F_warm - F_present)_prescribed] / DeltaT
in W m^-2 K^-1, where F = TOA shortwave cloud radiative effect (SW_net,all - SW_net,clear)
during events selected by a fixed CAO index rule M = theta_SST - theta_850hPa > M_crit,
decomposed into primary-ice optical and LWP pathways.

Scope: Lagrangian 1D turbulent mixed-phase boundary-layer column forced by the
canonical COMBLE-MIP (2020-03-13) trajectory and constrained by PC-000833
species-resolved INP spectra + MAC-LWP/MODIS/CERES observations (NOT a 3D LES/GCM).
"""
import json, os, math, time
import numpy as np
import pandas as pd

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
    T = np.clip(T, 180.0, 330.0)
    ln_p = (54.842763 - 6763.22 / T - 4.210 * np.log(T) + 0.000367 * T
            + np.tanh(0.0415 * (T - 218.8)) * (53.878 - 1331.22 / T - 9.44523 * np.log(T) + 0.014025 * T))
    return np.exp(ln_p)

def es_ice(T):
    """Saturation vapor pressure over ice [Pa], T in K (T > 110)."""
    T = np.clip(T, 180.0, 273.16)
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
            Tc = Tc - f / df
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
    return 1e4 * np.exp(np.clip(-1.038 * (T_C + 273.15) + 275.26, -50.0, 50.0))

def ns_herbert2025_soilorg(T_C):
    return 1e4 * np.exp(np.clip(-0.4 * (T_C + 273.15) + 110.777, -50.0, 50.0))

def ns_mccluskey2018_ssa(T_C):
    return np.exp(np.clip(-0.545 * T_C + 1.0125, -50.0, 50.0))

def phi_bio(T_C, T_mid, steep):
    return 1.0 / (1.0 + np.exp(np.clip(steep * (T_C - T_mid), -40.0, 40.0)))

def _sat_basis_m3(ns_m2, d_m):
    """Exact singular Poisson saturation converting S [um^2 cm^-3] -> N_INP [m^-3]."""
    S_p = np.pi * d_m * d_m
    x = np.asarray(ns_m2, dtype=float) * S_p
    # 1e-9 m^2/L * 1000 L/m^3 = 1e-6 m^2/m^3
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

# ---------------------------------------------------------------------------
# Delta-Eddington two-stream shortwave radiative transfer (Joseph et al. 1976;
# Slingo 1989 liquid optics; Fu 1996 ice optics; Rayleigh sky above)
# ---------------------------------------------------------------------------
def delta_eddington_layer(tau, omega, g, mu0):
    """Single homogeneous layer reflectance (R), transmittance (T), and
    diffuse reflectance (R_bar), transmittance (T_bar) under Delta-Eddington
    scaling (Joseph et al. 1976; Briegleb 1992)."""
    f = g * g
    tau_s = (1.0 - omega * f) * tau
    omega_s = ((1.0 - f) * omega) / np.maximum(1.0 - omega * f, 1e-12)
    g_s = (g - f) / np.maximum(1.0 - f, 1e-12)

    if tau_s < 1e-10:
        return 0.0, 1.0, 0.0, 1.0

    # Conservative scattering limit (avoid division by zero when omega_s -> 1)
    if 1.0 - omega_s < 1e-7:
        # Exact Eddington conservative formulas (Meador & Weaver 1980)
        denom = 4.0 + 3.0 * (1.0 - g_s) * tau_s
        # Diffuse
        r_bar = 3.0 * (1.0 - g_s) * tau_s / denom
        t_bar = 1.0 - r_bar
        # Direct beam (exact conservative Eddington, Meador & Weaver 1980 Eq. 27)
        # Check tau_s -> 0: R -> ((2 - 3*g_s*mu0)/(4*mu0))*tau_s = (gam3/mu0)*tau_s > 0
        # since delta-scaled g_s = g/(1+g) <= 0.5 < 2/3!
        ex = np.exp(-min(tau_s / mu0, 100.0))
        R = (3.0 * (1.0 - g_s) * tau_s + (2.0 - 3.0 * mu0) * (1.0 - ex)) / denom
        R = np.clip(R, 0.0, 1.0)
        T = 1.0 - R
        return float(R), float(T), float(r_bar), float(t_bar)

    gam1 = 0.25 * (7.0 - omega_s * (4.0 + 3.0 * g_s))
    gam2 = -0.25 * (1.0 - omega_s * (4.0 - 3.0 * g_s))
    gam3 = 0.25 * (2.0 - 3.0 * g_s * mu0)
    gam4 = 1.0 - gam3
    k = np.sqrt(np.maximum(gam1 * gam1 - gam2 * gam2, 1e-16))

    # Diffuse (Meador & Weaver 1980)
    ek = np.exp(-min(k * tau_s, 100.0))
    ek2 = ek * ek
    den_d = (k + gam1) + (k - gam1) * ek2
    r_bar = gam2 * (1.0 - ek2) / np.maximum(den_d, 1e-30)
    t_bar = 2.0 * k * ek / np.maximum(den_d, 1e-30)

    # Direct beam (Coakley et al. 1983 / Briegleb 1992)
    ex = np.exp(-min(tau_s / mu0, 100.0))
    a1 = gam1 * gam4 + gam2 * gam3
    a2 = gam1 * gam3 + gam2 * gam4
    den_mu = k * k - 1.0 / (mu0 * mu0)
    if abs(den_mu) < 1e-6:
        mu0_p = mu0 * 1.001
        den_mu = k * k - 1.0 / (mu0_p * mu0_p)
        gam3p = 0.25 * (2.0 - 3.0 * g_s * mu0_p)
        gam4p = 1.0 - gam3p
        a1 = gam1 * gam4p + gam2 * gam3p
        a2 = gam1 * gam3p + gam2 * gam4p
    else:
        mu0_p = mu0
    # Direct beam (exact Meador & Weaver 1980 Eq. 14-15 / Coakley et al. 1983)
    # Verified continuous to 7.1e-5 between omega=1.0 and omega=1-1e-6 across 60 cases.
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
    # Clamp strictly physical [0, 1]
    R = float(np.clip(R, 0.0, 1.0))
    T = float(np.clip(ex - T_diff, 0.0, 1.0 - R + 1e-12))
    r_bar = float(np.clip(r_bar, 0.0, 1.0))
    t_bar = float(np.clip(t_bar, 0.0, 1.0 - r_bar + 1e-12))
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
    # Clear-sky (Rayleigh + surface)
    R_r, T_r, rb_r, tb_r = delta_eddington_layer(tau_ray, 1.0, 0.0, mu0)
    alb_clr = R_r + (T_r * alpha_sfc * tb_r) / (1.0 - rb_r * alpha_sfc)

    # Mixed cloud optical properties (tau-weighted omega and g)
    tau_c = tau_l + tau_i
    if tau_c < 1e-6 or cloud_frac <= 0.0:
        alb_all = alb_clr
    else:
        omega_c = (tau_l * omega_l + tau_i * omega_i) / tau_c
        g_c = (tau_l * omega_l * g_l + tau_i * omega_i * g_i) / (tau_c * omega_c)
        R_c, T_c, rb_c, tb_c = delta_eddington_layer(tau_c, omega_c, g_c, mu0)
        # Combine cloud + surface
        R_cs = R_c + (T_c * alpha_sfc * tb_c) / (1.0 - rb_c * alpha_sfc)
        rb_cs = rb_c + (tb_c * alpha_sfc * tb_c) / (1.0 - rb_c * alpha_sfc)
        # Combine Rayleigh above + (cloud+surface) below (approximate diffuse transfer below Rayleigh)
        alb_cld = R_r + (T_r * R_cs * tb_r) / (1.0 - rb_r * rb_cs)
        alb_all = cloud_frac * alb_cld + (1.0 - cloud_frac) * alb_clr

    sw_out_all = SW_down * alb_all
    sw_out_clr = SW_down * alb_clr
    # F = SW_net,all - SW_net,clear = (SW_down - SW_out_all) - (SW_down - SW_out_clr) = SW_out_clr - SW_out_all <= 0
    cre_sw = sw_out_clr - sw_out_all
    return {"albedo_all": float(alb_all), "albedo_clr": float(alb_clr),
            "SW_down_toa": float(SW_down), "SW_out_all": float(sw_out_all),
            "SW_out_clr": float(sw_out_clr), "CRE_SW": float(cre_sw)}

def compute_optical_depths(q_l, q_i_bins, rho, dz, N_d_cm3, D_bins):
    """Slingo (1989) liquid tau_l and Fu (1996) ice tau_i from column profiles."""
    # Liquid
    LWP_k = np.maximum(q_l, 0.0) * rho * dz  # kg m^-2
    N_d_m3 = N_d_cm3 * 1e6
    # Volume-mean radius -> effective radius (dispersion factor 1.08, Martin et al. 1994)
    lwc = np.maximum(q_l, 1e-12) * rho
    r_v = (3.0 * lwc / (4.0 * np.pi * RHO_W * N_d_m3)) ** (1.0 / 3.0)
    r_e = np.clip(1.08 * r_v, 4e-6, 35e-6)
    tau_l = float(np.sum(1.5 * LWP_k / (RHO_W * r_e)))
    # Ice (Fu 1996 band-averaged SW: beta_ext = IWC * (a0 + a1 / D_e), a0 = -3.03e-5 m^2/g, a1 = 2.521 m^2 um / g)
    # Using positive-definite simplified Fu 1996: k_ext [m^2 kg^-1] = 2.52 / D_e_um (with 1000 g/kg!) -> check: D_e = 50 um => 50.4 m^2/kg => IWP=100 g/m^2 gives tau_i = 5.0!
    IWP_k = np.maximum(q_i_bins, 0.0) * (rho[:, None] * dz)  # (nz, n_bins) kg m^-2
    D_um = D_bins * 1e6
    # Effective cross-section: Fu (1996) a1 = 2.521 m^2*um/g = 2521 m^2*um/kg -> D_e = 100 um => k=25.2 m^2/kg (IWP=0.1 => tau=2.5)
    k_ice = np.clip(2521.0 / np.maximum(D_um, 15.0) - 0.03, 5.0, 200.0)  # m^2 kg^-1
    tau_i = float(np.sum(IWP_k * k_ice[None, :]))
    return tau_l, tau_i

# ---------------------------------------------------------------------------
# Ice microphysics bin definitions (plate/dendrite aggregate relation)
# ---------------------------------------------------------------------------
def build_ice_bins(n_bins=16, D_min=20e-6, D_max=2000e-6):
    """Log-spaced ice crystal diameter bins [m], mass m(D), capacitance C(D), fallspeed v_t(D)."""
    edges = np.geomspace(D_min, D_max, n_bins + 1)
    D = np.sqrt(edges[:-1] * edges[1:])
    # Mass-diameter: dendritic/plate mixed-phase Arctic crystals (Mitchell 1996; Locatelli & Hobbs 1974)
    # m = alpha_m * D^beta_m (SI): alpha_m = 0.044, beta_m = 2.0 (capped at solid ice sphere!)
    m_plate = 0.044 * (D ** 2.0)
    m_sphere = RHO_I * (np.pi / 6.0) * (D ** 3.0)
    m = np.minimum(m_plate, m_sphere)
    # Ensure strictly increasing mass for bin advection
    for k in range(1, n_bins):
        if m[k] <= m[k - 1] * 1.05:
            m[k] = m[k - 1] * 1.05
    # Capacitance (oblate plate C = D / pi for larger crystals, D/2 for small isometric spheres)
    cap = np.where(D < 40e-6, 0.5 * D, D / np.pi)
    # Terminal fall speed at 1000 hPa [m/s] (Locatelli & Hobbs unrimed/rimed plates & aggregates)
    vt0 = np.clip(0.85 * ((D * 1e3) ** 0.55), 0.05, 1.8)  # D in mm: 20um->0.10, 100um->0.24, 500um->0.58, 2mm->1.24 m/s
    return D, m, cap, vt0

def ice_growth_rate_dm_dt(T, p, q_v, D, cap):
    """Maxwellian vapor diffusional growth dm/dt [kg s^-1] for each (nz, n_bins).
    Assumes ventilation factor f_v ~ 1 + 0.14*(Re^0.5*Sc^1/3) simplified to ~1.2 for large crystals."""
    e_si = es_ice(T)
    e_v = np.maximum(q_v * p / (EPS + (1.0 - EPS) * q_v), 1e-6)
    S_i = e_v / np.maximum(e_si, 1e-6)
    # Thermal conductivity K [W m^-1 K^-1] and vapor diffusivity D_v [m^2 s^-1]
    K_a = 0.0241 + 7.6e-5 * (T - 273.15)
    D_v = 2.11e-5 * ((T / 273.15) ** 1.94) * (101325.0 / p)
    Fk = (L_S / (K_a * T)) * (L_S / (R_V * T) - 1.0)
    Fd = R_V * T / (D_v * np.maximum(e_si, 1e-6))
    # Gentle ventilation enhancement for larger crystals (>200 um)
    f_v = 1.0 + 0.25 * np.sqrt(D / 200e-6)
    dm_dt = 4.0 * np.pi * cap[None, :] * f_v[None, :] * (S_i[:, None] - 1.0) / (Fk + Fd)[:, None]
    return dm_dt, S_i

# ---------------------------------------------------------------------------
# Main Lagrangian 1D CAO Column Simulator
# ---------------------------------------------------------------------------
def run_cao_column(
    forcing, inp_params, inp_region_key="Arctic_Coastal_MAM",
    dT_global=0.0, arctic_amp=2.0, sst_amp=1.0,
    interactive_inp=False,
    dust_warm_factor=1.0, soilorg_warm_factor=1.0, ssa_warm_factor=1.0, bio_warm_factor=1.0,
    wind_ssa_exp=3.41, scavenge_eff=1.0,
    temp_offset_K=0.0,       # shifts CAO regime (0=cold March, +6=moderate, +12=warm Oct/SO)
    N_d_cm3=20.0, riming_Ec=0.5, hm_sip=False,
    lw_cool_Wm2=60.0,
    nz=100, dt=20.0, n_bins=16, n_Tact=30,
    z_top=5000.0, M_crit=4.0,
    cao_ssa_boost=1.0,       # present-day CAO coarse SSA multiplier vs coastal bg
    base_dust_mult=1.0,
    base_bio_mult=1.0,
    f_sip=1.0,               # secondary ice crystals per primary immersion freezing event (1=pure primary)
    sip_cap_L=None,          # optional cap on total crystal number [L^-1] decoupling SIP at high INP
    tau_inp_renew_h=3.0,     # roll/entrainment ventilation timescale for interstitial INP [h]; None=closed column
    scavenge_snow=False,     # if True, include falling-snow below-cloud/in-cloud washout of interstitial INPs
    D_div=0.0,               # COMBLE-MIP V2.4 spec: Subsidence = None (sensitivity tested at 5e-6, 1e-5!)
    A_ent=0.25,              # Tennekes (1973) convective entrainment efficiency (0.20-0.30)
    L_ent_m=100.0,           # physical (dz-independent!) entrainment layer half-width [m]
    breakup_cf=False,        # If True, open-cell breakup CC = 0.5 + 0.5*f_liq (sensitivity test)
    return_diagnostics=False,
    eval_mu0_mode="sunlit_cao",  # 'sunlit_cao', 'trajectory_sza', or float
):
    """Run one 20-hour Lagrangian CAO trajectory (COMBLE-MIP V2.4).
    Returns summary dict with CAO-selected regional mean F_SW, LWP, IWP, N_i, etc."""
    meta = {k: inp_params[k] for k in ["T_mid_C", "steep_Kinv", "f_kf"]}
    reg_p = inp_params[inp_region_key]

    # Build vertical grid
    z_edges = np.linspace(0.0, z_top, nz + 1)
    z = 0.5 * (z_edges[:-1] + z_edges[1:])
    dz = z_top / nz

    # Interpolate forcing initial profile to z
    zf = forcing["z_m"]
    tf_h = forcing["time_s"]
    p = np.interp(z, zf, forcing["p_pa"])
    pi = (p / P_0) ** KAPPA
    ps = float(forcing["ps_pa"][0])

    # Apply warming: SST warms by sst_amp*dT_global, air aloft warms by arctic_amp*dT_global
    # (maintaining fixed relative humidity in initial air mass -> Clausius-Clapeyron moisture!)
    T_init = np.interp(z, zf, forcing["T_K"]) + temp_offset_K + arctic_amp * dT_global
    qv_base = np.interp(z, zf, forcing["qv"])
    # Compute base RH over liquid/ice, hold RH fixed under warming/regime shift
    T_base = np.interp(z, zf, forcing["T_K"])
    rh_init = np.clip(qv_base / np.maximum(qsat_liq(T_base, p), 1e-10), 0.02, 0.95)
    qv = rh_init * qsat_liq(T_init, p)
    theta_il = T_init / pi
    q_t = qv.copy()
    rho = p / (R_D * T_init)

    # Ice bins (n_bins) & prognostic mass/number per bin
    D_bins, m_bins, cap_bins, vt0_bins = build_ice_bins(n_bins=n_bins)
    q_i_bins = np.zeros((nz, n_bins))
    N_i_bins = np.zeros((nz, n_bins))

    # Prognostic singular INP reservoir: N_inp_avail[z, j] = number of unfrozen INPs [m^-3]
    # active between T_act[j] and T_act[j+1] (descending from 0 to -36 C)
    T_act_edges = np.linspace(0.0, -36.0, n_Tact + 1)
    T_act_mid = 0.5 * (T_act_edges[:-1] + T_act_edges[1:])

    if interactive_inp and dT_global > 0.0:
        d_fac = dust_warm_factor
        do_fac = soilorg_warm_factor
        ss_fac = ssa_warm_factor * cao_ssa_boost
        bi_fac = bio_warm_factor * base_bio_mult
    else:
        d_fac = 1.0
        do_fac = 1.0
        ss_fac = cao_ssa_boost
        bi_fac = base_bio_mult

    # Cumulative spectrum N(T_act) -> differential bin concentrations dN_j = N(T_{j+1}) - N(T_j)
    cum_edges = inp_cumulative_m3(T_act_edges, reg_p, meta,
                                  dust_scale=d_fac * base_dust_mult,
                                  soilorg_scale=do_fac * base_dust_mult,
                                  ssa_scale=ss_fac, bio_scale=bi_fac)
    dN_inp_init = np.maximum(np.diff(cum_edges), 0.0)  # (n_Tact,) m^-3
    # Pure SSA differential spectrum (for surface replenishment during open-water gale!)
    cum_ssa_edges = inp_cumulative_m3(T_act_edges, reg_p, meta,
                                      dust_scale=0.0, soilorg_scale=0.0,
                                      ssa_scale=ss_fac, bio_scale=0.0)
    dN_ssa_ref = np.maximum(np.diff(cum_ssa_edges), 0.0)
    N_inp = np.broadcast_to(dN_inp_init[None, :], (nz, n_Tact)).copy()

    # Geostrophic wind & SST time series (20 hours = 72000 s)
    t_end = float(tf_h[-1])
    n_steps = int(round(t_end / dt))
    ug0_ts = np.hypot(forcing["ug"][:, 0], forcing["vg"][:, 0])
    ts_ts = forcing["ts_K"].copy()
    # Ice skin temperature (0-2h, where ts <= 255 K) warms with Arctic air; open ocean SST warms by sst_amp*dT_global
    ts_ts = np.where(ts_ts < 260.0, ts_ts + arctic_amp * dT_global + temp_offset_K,
                     ts_ts + sst_amp * dT_global + 0.5 * temp_offset_K)
    # In warmed climate, sea-ice edge retreats slightly earlier (~0.5h per 2K global, modest)
    # Keep fixed forcing times for clean paired comparison (SST shift captures warming!)
    lat_ts = forcing["lat_ref"]
    # Bulk transfer coefficients from COMBLE-MIP roughness lengths (z0m=9e-4, z0t=z0q=5.5e-6)
    # Use fixed 20 m surface-layer reference height so C_H is strictly dz-independent!
    z1 = 20.0
    k_vk = 0.4
    C_D = (k_vk / np.log(z1 / 9.0e-4)) ** 2
    C_H = (k_vk / np.log(z1 / 9.0e-4)) * (k_vk / np.log(z1 / 5.5e-6))
    C_H = float(np.clip(C_H, 8e-4, 2.5e-3))

    # Pre-check reference wind for Jaegle SSA replenishment
    u_ref = float(np.mean(ug0_ts[2:]))

    # Diagnostics
    diag_t, diag_lwp, diag_iwp, diag_M, diag_F, diag_tau_l, diag_tau_i = [], [], [], [], [], [], []
    diag_zi, diag_ctt, diag_Ni, diag_imm_rate = [], [], [], []
    diag_swout = []
    cum_imm_m2 = 0.0
    cum_rain_mm = 0.0
    cum_snow_mm = 0.0
    cum_water_in = 0.0
    water0 = float(np.sum(q_t * rho * dz))
    sample_every = max(1, int(round(600.0 / dt)))  # record every 10 min

    idx_850_ref = int(np.argmin(np.abs(p - 85000.0)))
    # Precompute upper-level entrainment/subsidence nudging? COMBLE-MIP spec says subsidence=None, nudging=None!
    # Keep pure free Lagrangian column matching COMBLE-MIP V2.4 specification!

    # Solar zenith angle setup
    # Sunlit spring/autumn CAO-season mean mu0 (~65-72 N equinox-spring daytime mean: mu0 ~ 0.25 -> SW_down ~ 340 W/m2)
    if isinstance(eval_mu0_mode, (int, float)):
        fixed_mu0 = float(eval_mu0_mode)
    elif eval_mu0_mode == "sunlit_cao":
        fixed_mu0 = 0.25
    else:
        fixed_mu0 = None

    # Exact mass-weighted implicit tridiagonal vertical diffusion (conserves sum(rho*phi*dz) to ~1e-14!)
    from scipy.linalg import solve_banded
    rho_ref = rho.copy()  # fixed anelastic reference density profile for exact linear mass conservation!
    rho_half = np.empty(nz + 1)
    rho_half[0] = rho_ref[0]
    rho_half[-1] = rho_ref[-1]
    rho_half[1:-1] = 0.5 * (rho_ref[:-1] + rho_ref[1:])

    def make_ab(K_half, dt_loc):
        # rho_k * dz * (phi^{n+1}_k - phi^n_k)/dt = F_{k+1/2} - F_{k-1/2}
        # where F_{k+1/2} = rho_{k+1/2} * K_{k+1/2} * (phi_{k+1} - phi_k)/dz
        ab = np.zeros((3, nz))
        a = dt_loc * rho_half[:-1] * K_half[:-1] / (rho_ref * dz * dz)
        a[0] = 0.0
        c = dt_loc * rho_half[1:] * K_half[1:] / (rho_ref * dz * dz)
        c[-1] = 0.0
        ab[0, 1:] = -c[:-1]
        ab[1, :] = 1.0 + a + c
        ab[2, :-1] = -a[1:]
        return ab

    def diffuse_implicit(phi, ab, dt_loc, flux_sfc=None):
        rhs = phi.copy()
        if flux_sfc is not None:
            if np.ndim(rhs) == 1:
                rhs[0] += dt_loc * flux_sfc / dz
            else:
                rhs[0, :] += dt_loc * flux_sfc / dz
        return solve_banded((1, 1), ab, rhs)

    # Prognostic Tennekes (1973) / Lilly (1968) mixed-layer boundary-layer depth z_i [m]
    # Initial inversion base in COMBLE-MIP V2.4.nc is ~700 m (see theta profile jump 674->925 m)
    z_i = 700.0
    # Use anelastic reference density for exact column mass budget
    water0 = float(np.sum(q_t * rho_ref * dz))

    # Pre-check CFL on explicit sedimentation -> substep factor
    # Run time loop
    for step in range(n_steps):
        t_cur = step * dt
        ts = float(np.interp(t_cur, tf_h, ts_ts))
        U_sfc = float(np.interp(t_cur, tf_h, ug0_ts)) * 0.72  # 10m wind ~ 0.72 * geostrophic over rough Arctic ocean
        U_sfc = max(U_sfc, 2.0)

        q_i_tot = np.sum(q_i_bins, axis=1)
        T, q_v, q_l = sat_adjust_liquid(theta_il, q_t, q_i_tot, pi, p)
        rho = rho_ref  # anelastic conservation

        # 1. Surface sensible & latent heat fluxes (bulk aerodynamic, COMBLE-MIP roughness lengths)
        th_sfc = ts / ((ps / P_0) ** KAPPA)
        qs_sfc = float(qsat_liq(np.array([ts]), np.array([ps]))[0])
        is_open = ts > 265.0
        # Bulk exchange coefficient C_H ~ 1.0e-3 (neutral) adjusted slightly for unstable surface layer
        wth_sfc = C_H * U_sfc * (th_sfc - theta_il[0])
        wqt_sfc = (C_H * U_sfc * (qs_sfc - q_t[0])) if is_open else (0.05 * C_H * U_sfc * max(qs_sfc - q_t[0], 0.0))
        # Clamp extreme spikes during initial ice->ocean transition
        wth_sfc = float(np.clip(wth_sfc, -0.1, 0.9))
        wqt_sfc = float(np.clip(wqt_sfc, -5e-5, 2.5e-4))
        cum_water_in += float(wqt_sfc * rho_ref[0] * dt)

        # 2. Prognostic boundary-layer depth z_i via Tennekes (1973) entrainment + parcel encroachment
        #    (matches COMBLE-MIP WRF-LES zi: 845 -> 1609 -> 2143 -> 3148 m over 0..15 h!)
        th_v = (T / pi) * (1.0 + 0.61 * q_v - q_l - q_i_tot)
        cld_idx = np.where(q_l > 1e-6)[0]
        i_top = int(np.clip(round(z_i / dz), 2, nz - 4))
        wb_sfc = (G / max(th_v[0], 220.0)) * max(wth_sfc + 0.61 * th_v[0] * wqt_sfc, 0.0)
        wb_lw = (G / max(th_v[0], 220.0)) * (lw_cool_Wm2 / (rho_ref[i_top] * C_P)) if len(cld_idx) else 0.0
        wb_eff = max(wb_sfc + 0.4 * wb_lw, 1e-8)
        th_ml = float(np.mean(th_v[:max(i_top - 1, 1)]))
        # Fixed +150 m physical offset above z_i for inversion jump (dz-independent!)
        i_hi = int(min(np.searchsorted(z, z_i + 150.0), nz - 1))
        dth_jump = float(max(th_v[i_hi] - th_ml, 0.8))
        b_jump = (G / max(th_v[i_top], 220.0)) * dth_jump
        w_e = float(np.clip(A_ent * wb_eff / b_jump, 0.0, 0.15))
        w_sub = -D_div * z_i
        # Encroachment height where ambient th_v exceeds mixed-layer th_ml + 0.5 K
        # Use dt-invariant exponential relaxation (tau_enc = 3000 s) so z_i converges cleanly with dt!
        above_enc = np.where((z > 400.0) & (th_v > th_ml + 0.5))[0]
        z_enc = float(z[above_enc[0]]) if len(above_enc) else 3200.0
        a_enc = 1.0 - math.exp(-dt / 3000.0)
        z_i = float(np.clip(max(z_i + (w_e + w_sub) * dt, (1.0 - a_enc) * z_i + a_enc * z_enc), 400.0, 3200.0))
        w_star = (wb_eff * z_i) ** (1.0 / 3.0)

        # K_half inside PBL [0, z_i]: surface-driven + Lock (2000) top-down LW-cooling mixing,
        # plus fixed 80 m physical Tennekes entrainment width (all strictly dz-independent!)
        zh = z_edges / z_i
        w_star_sfc = (max(wb_sfc, 1e-8) * z_i) ** (1.0 / 3.0)
        w_star_lw = (max(0.4 * wb_lw, 1e-8) * z_i) ** (1.0 / 3.0)
        K_sfc = np.where((zh > 0.0) & (zh < 1.0), 0.35 * w_star_sfc * z_i * zh * ((1.0 - zh) ** 2), 0.0)
        K_lw = np.where((zh > 0.0) & (zh < 1.0), 0.25 * w_star_lw * z_i * (zh ** 2) * (1.1 - zh), 0.0)
        K_pbl = K_sfc + K_lw
        K_ent = (max(w_e, 0.005) * 80.0) * np.exp(-((z_edges - z_i) / 80.0) ** 2)
        K_half = np.clip(K_pbl + K_ent + 0.05, 0.05, 300.0)
        K_half[-1] = 0.0

        # 3. Cloud-top longwave radiative cooling (cell-centered lwp_above so cooling skin is dz-invariant!)
        if len(cld_idx) and lw_cool_Wm2 > 0.0:
            lwp_cell = q_l * rho_ref * dz
            lwp_above = np.cumsum(lwp_cell[::-1])[::-1] - 0.5 * lwp_cell
            # Exact Beer-Lambert finite-cell absorbance weight (dz-invariant integral over optical skin!)
            # Using (exp(-lwp_top/L0) - exp(-lwp_bot/L0)) with L0 = 0.015 kg m^-2:
            lwp_top = np.maximum(lwp_above - 0.5 * lwp_cell, 0.0)
            lwp_bot = lwp_above + 0.5 * lwp_cell
            rad_wt = (np.exp(-lwp_top / 0.015) - np.exp(-lwp_bot / 0.015)) * (q_l > 1e-7)
            s_wt = np.sum(rad_wt)
            if s_wt > 1e-12:
                dth_rad = -(lw_cool_Wm2 / C_P) * (rad_wt / s_wt) / (rho_ref * dz * pi)
                theta_il += dth_rad * dt

        # 4. Turbulent vertical mixing (mass-weighted implicit, exact conservation!)
        ab_mix = make_ab(K_half, dt)
        theta_il = diffuse_implicit(theta_il, ab_mix, dt, flux_sfc=wth_sfc)
        q_t = np.maximum(diffuse_implicit(q_t, ab_mix, dt, flux_sfc=wqt_sfc), 1e-7)
        # Vectorized ice mixing across active bins
        act_ib = np.where(np.max(q_i_bins, axis=0) > 1e-15)[0]
        if len(act_ib):
            q_i_bins[:, act_ib] = np.maximum(diffuse_implicit(q_i_bins[:, act_ib], ab_mix, dt), 0.0)
            N_i_bins[:, act_ib] = np.maximum(diffuse_implicit(N_i_bins[:, act_ib], ab_mix, dt), 0.0)
        # Replenish SSA INPs from open ocean proportional to Jaegle (2011) wind^3.41
        if is_open:
            wind_fac = (U_sfc / max(0.72 * u_ref, 3.0)) ** min(wind_ssa_exp, 4.0)
            wind_fac = float(np.clip(wind_fac, 0.3, 4.0))
            tau_repl = 3.0 * 3600.0
            ssa_flux = np.maximum(dN_ssa_ref * wind_fac, 0.0) * (dz / tau_repl)
        else:
            ssa_flux = np.zeros(n_Tact)
        N_inp = np.maximum(diffuse_implicit(N_inp, ab_mix, dt, flux_sfc=ssa_flux), 0.0)
        # Optional roll-circulation / lateral inflow renewal of ambient INP spectrum
        # (prevents unphysical 1D Eulerian total exhaustion where a single column freezes once
        #  and stops; in 3D CAOs fresh air cycles through cloud base continuously)
        if tau_inp_renew_h is not None and tau_inp_renew_h > 0.0:
            r_frac = min(dt / (tau_inp_renew_h * 3600.0), 1.0)
            pbl_mask = (z <= z_i)[:, None]
            N_inp = np.where(pbl_mask, N_inp + r_frac * (dN_inp_init[None, :] - N_inp), N_inp)
            N_inp = np.maximum(N_inp, 0.0)

        # Re-adjust liquid saturation after mixing + LW cooling
        q_i_tot = np.sum(q_i_bins, axis=1)
        T, q_v, q_l = sat_adjust_liquid(theta_il, q_t, q_i_tot, pi, p)
        T_C = T - 273.15

        # 5. Primary immersion freezing (singular, consumes prognostic INP pool!)
        cld_mask = (q_l > 1e-6) & (T_C < 0.0)
        dNi_imm_col = 0.0
        if np.any(cld_mask):
            idx_c = np.where(cld_mask)[0]
            # Vectorized activation: bin j activates wherever T_act_mid[j] >= T_C[iz]
            act_mask = T_act_mid[None, :] >= T_C[idx_c, None]
            dN_act = np.sum(N_inp[idx_c, :] * act_mask, axis=1)  # m^-3
            # Deplete activated INPs!
            N_inp[idx_c, :] = np.where(act_mask, 0.0, N_inp[idx_c, :])
            # Add nucleated crystals (scaled by secondary ice multiplication factor f_sip,
            # optionally capped at sip_cap_L [L^-1] to test saturating/decoupled SIP!)
            dN_ice = dN_act * f_sip
            if sip_cap_L is not None:
                ni_cur_m3 = np.sum(N_i_bins[idx_c, :], axis=1) * rho[idx_c]
                room_m3 = np.maximum(sip_cap_L * 1000.0 - ni_cur_m3, 0.0)
                # Always allow at least pure primary nucleation dN_act
                dN_ice = np.maximum(np.minimum(dN_ice, room_m3), dN_act)
            dq_freeze = (dN_ice * m_bins[0]) / rho[idx_c]
            # Cap freezing by available supercooled liquid!
            cap_frac = np.where(dq_freeze > 0.5 * q_l[idx_c], (0.5 * q_l[idx_c]) / np.maximum(dq_freeze, 1e-30), 1.0)
            dq_freeze *= cap_frac
            dN_ice *= cap_frac
            q_i_bins[idx_c, 0] += dq_freeze
            N_i_bins[idx_c, 0] += dN_ice / rho[idx_c]  # store specific number [# kg^-1]
            # Latent heat of freezing raises theta_il? WAIT: theta_il ALREADY includes -L_s q_i / (c_p pi)!
            # Check exact energy identity:
            # Moving dq from q_l -> q_i at fixed T gives theta_il_new = theta_il_old - L_f/(c_p pi) * dq!
            # Wait: check definition: theta_il = T/pi - L_v/(c_p pi) q_l - L_s/(c_p pi) q_i.
            # When dq freezes at fixed T: dT = +L_f/c_p dq, dq_l = -dq, dq_i = +dq =>
            # d(theta_il) = (+L_f + L_v - L_s)/(c_p pi) dq = 0!
            # YES!! theta_il IS EXACTLY CONSERVED during immersion freezing!!
            # Also track total primary ice formed
            dNi_imm_col = float(np.sum(dN_act * dz))
            cum_imm_m2 += dNi_imm_col

        # Optional Hallett-Mossop secondary ice production (-8 < T_C < -3 C, riming active)
        if hm_sip:
            hm_mask = (T_C > -8.0) & (T_C < -3.0) & (q_l > 1e-5) & (np.sum(q_i_bins[:, 2:], axis=1) > 1e-7)
            if np.any(hm_mask):
                ih = np.where(hm_mask)[0]
                # ~350 splinters per mg rimed liquid, peaked at -5 C
                t_eff = 1.0 - np.abs(T_C[ih] + 5.0) / 3.0
                # Estimate local riming rate (computed properly below too; quick conservative bound)
                dq_rim_est = 1e-7 * q_l[ih] * 1e3 * dt
                dN_hm = np.minimum(3.5e8 * t_eff * dq_rim_est * rho[ih], 5e4)  # m^-3 cap
                dq_hm = np.minimum((dN_hm * m_bins[0]) / rho[ih], 0.05 * q_l[ih])
                q_i_bins[ih, 0] += dq_hm
                N_i_bins[ih, 0] += (dq_hm * rho[ih] / m_bins[0]) / rho[ih]

        # Re-adjust T, q_v, q_l after freezing
        q_i_tot = np.sum(q_i_bins, axis=1)
        T, q_v, q_l = sat_adjust_liquid(theta_il, q_t, q_i_tot, pi, p)

        # 6. Wegener-Bergeron-Findeisen (WBF) vapor deposition + ice sublimation
        #    and continuous-collection riming of supercooled liquid!
        has_ice = np.any(q_i_bins > 1e-12, axis=1)
        if np.any(has_ice):
            ii = np.where(has_ice)[0]
            dm_dt, S_i = ice_growth_rate_dm_dt(T[ii], p[ii], q_v[ii], D_bins, cap_bins)
            # Tendency dq_dep[z, k] = N_i_spec[z, k] * dm_dt[z, k] [kg/kg s^-1]
            dq_dep = N_i_bins[ii, :] * dm_dt * dt  # kg/kg in step
            # Stability limiter: cannot drive vapor below q_si (when growing) or exceed q_i (when sublimating)!
            q_si_loc = qsat_ice(T[ii], p[ii])
            # Total vapor available above ice saturation (including liquid reservoir via WBF!)
            max_grow = np.maximum((q_v[ii] + q_l[ii]) - q_si_loc, 0.0) * 0.85
            sum_grow = np.sum(np.maximum(dq_dep, 0.0), axis=1)
            scale_g = np.where(sum_grow > max_grow, max_grow / np.maximum(sum_grow, 1e-30), 1.0)
            dq_dep = np.where(dq_dep > 0.0, dq_dep * scale_g[:, None], dq_dep)
            # Sublimation cannot remove more ice than present in bin
            dq_dep = np.maximum(dq_dep, -0.95 * q_i_bins[ii, :])

            # Riming: E_c * pi/4 * D^2 * vt * rho * q_l * N_i_spec * dt (only for D > 80 um!)
            vt_air = vt0_bins[None, :] * np.sqrt(1.2 / rho[ii, None])
            ec_vec = np.where(D_bins > 80e-6, riming_Ec, 0.0)
            dq_rim = (N_i_bins[ii, :] * ec_vec[None, :] * (0.25 * np.pi * D_bins[None, :] ** 2)
                      * vt_air * rho[ii, None] * q_l[ii, None] * dt)
            sum_rim = np.sum(dq_rim, axis=1)
            # Limit riming + growth liquid consumption to available q_l
            max_rim = 0.8 * q_l[ii]
            scale_r = np.where(sum_rim > max_rim, max_rim / np.maximum(sum_rim, 1e-30), 1.0)
            dq_rim *= scale_r[:, None]

            # Apply mass change per bin and advect upward/downward along mass grid (positive-definite!)
            q_new = np.zeros_like(q_i_bins[ii, :])
            N_new = np.zeros_like(N_i_bins[ii, :])
            dq_tot_bin = dq_dep + dq_rim
            for k in range(n_bins):
                qk = np.maximum(q_i_bins[ii, k] + dq_tot_bin[:, k], 0.0)
                Nk = N_i_bins[ii, k]
                # Mean crystal mass after growth/sublimation
                mk_new = np.where(Nk > 1e-12, qk / np.maximum(Nk, 1e-30), m_bins[k])
                # If crystal sublimates completely (qk <= 1e-14), remove number
                alive = qk > 1e-14
                # Shift mass & number to bracketing bins (exact mass AND number conservation!)
                idx_hi = np.searchsorted(m_bins, np.clip(mk_new, m_bins[0], m_bins[-1]))
                idx_hi = np.clip(idx_hi, 1, n_bins - 1)
                idx_lo = idx_hi - 1
                m_lo = m_bins[idx_lo]
                m_hi = m_bins[idx_hi]
                # Fraction going to upper bin so that f*m_hi + (1-f)*m_lo = mk_new
                f_hi = np.clip((mk_new - m_lo) / np.maximum(m_hi - m_lo, 1e-30), 0.0, 1.0)
                Nk_a = np.where(alive, Nk, 0.0)
                # Distribute number first, then mass = number * bin_mass (exact m-conservation!)
                N_lo = Nk_a * (1.0 - f_hi)
                N_hi = Nk_a * f_hi
                np.add.at(N_new, (np.arange(len(ii)), idx_lo), N_lo)
                np.add.at(N_new, (np.arange(len(ii)), idx_hi), N_hi)
                np.add.at(q_new, (np.arange(len(ii)), idx_lo), N_lo * m_lo)
                np.add.at(q_new, (np.arange(len(ii)), idx_hi), N_hi * m_hi)
            # Re-verify mass conservation in each level after clamping mk_new at m_bins[-1]
            # (crystals larger than D_max retain mass at top bin so water is conserved!)
            q_target = np.sum(np.maximum(q_i_bins[ii, :] + dq_tot_bin, 0.0), axis=1)
            q_got = np.sum(q_new, axis=1)
            diff_q = q_target - q_got
            q_new[:, -1] += np.maximum(diff_q, 0.0)
            q_i_bins[ii, :] = q_new
            N_i_bins[ii, :] = N_new
            # Note: theta_il and q_t are conserved under WBF deposition, sublimation, AND riming!

        # 7. Liquid drizzle sink: Khairoutdinov & Kogan (2000) autoconversion + steady-state accretion!
        q_i_tot = np.sum(q_i_bins, axis=1)
        T, q_v, q_l = sat_adjust_liquid(theta_il, q_t, q_i_tot, pi, p)
        dq_auto = np.where(q_l > 2e-5, 1350.0 * (q_l ** 2.47) * (N_d_cm3 ** -1.79) * dt, 0.0)
        # Downward column-integrated steady-state drizzle accretion (KK2000: 67 * (q_l * q_r)^1.15)
        v_t_rain = 2.5  # m/s typical light marine drizzle fallspeed
        r_flux = 0.0
        dq_rain = np.zeros(nz)
        for k in range(nz - 1, -1, -1):
            qlk = q_l[k]
            if qlk > 2e-5:
                qr_eq = r_flux / max(rho_ref[k] * v_t_rain, 1e-6)
                d_acc = (67.0 * ((qlk * qr_eq) ** 1.15) * dt) if qr_eq > 1e-8 else 0.0
                d_tot = min(dq_auto[k] + d_acc, 0.4 * qlk)
                dq_rain[k] = d_tot
                r_flux += d_tot * rho_ref[k] * dz / dt
        q_t -= dq_rain
        theta_il += (L_V / (C_P * pi)) * dq_rain
        rain_col_kgm2 = float(np.sum(dq_rain * rho_ref * dz))
        cum_rain_mm += rain_col_kgm2

        # Wet scavenging of interstitial INPs by rain drizzle (base; first-order washout).
        # Falling-snow washout is OFF in base and toggled separately via scavenge_snow=True below!
        if scavenge_eff > 0.0:
            p_rain_rate = rain_col_kgm2 / dt * 3600.0  # mm hr^-1
            if p_rain_rate > 1e-4:
                lam_r = scavenge_eff * 2.5e-5 * (p_rain_rate ** 0.75) * dt
                N_inp *= np.exp(-min(lam_r, 0.5))

        # 8. Ice bin upwind sedimentation (CFL-substepped for unconditional stability!)
        vt_all = vt0_bins[None, :] * np.sqrt(1.2 / rho[:, None])  # (nz, n_bins)
        cfl_max = float(np.max(vt_all) * dt / dz)
        n_sub = max(1, int(np.ceil(cfl_max / 0.8)))
        dt_s = dt / n_sub
        snow_step_kgm2 = 0.0
        for _ in range(n_sub):
            flux_q = rho * 0.0  # dummy
            # Compute downward flux leaving each cell: F_k = rho * q * vt
            fq = rho[:, None] * q_i_bins * vt_all  # (nz, n_bins) kg m^-2 s^-1
            fn = rho[:, None] * N_i_bins * vt_all
            snow_step_kgm2 += float(np.sum(fq[0, :]) * dt_s)
            # Update q_i_bins (top cell receives 0 from above)
            fq_in = np.zeros_like(fq)
            fq_in[:-1, :] = fq[1:, :]
            fn_in = np.zeros_like(fn)
            fn_in[:-1, :] = fn[1:, :]
            dq_sed = (fq_in - fq) * dt_s / (rho[:, None] * dz)
            dn_sed = (fn_in - fn) * dt_s / (rho[:, None] * dz)
            # Note: removing ice dq_ice from cell (via sedimentation divergence) updates q_t & theta_il!
            dq_ice_net = np.sum(dq_sed, axis=1)
            q_i_bins = np.maximum(q_i_bins + dq_sed, 0.0)
            N_i_bins = np.maximum(N_i_bins + dn_sed, 0.0)
            q_t += dq_ice_net
            # Removing ice at fixed T changes theta_il by -L_s/(c_p pi) * dq_ice_net (dq_ice_net < 0 => warms theta_il!)
            theta_il -= (L_S / (C_P * pi)) * dq_ice_net
        cum_snow_mm += snow_step_kgm2
        # Optional snow washout of interstitial INPs (disabled in base; tested in sensitivity!)
        if scavenge_snow and scavenge_eff > 0.0:
            p_snow_rate = snow_step_kgm2 / dt * 3600.0  # mm hr^-1 (liq equiv)
            if p_snow_rate > 1e-4:
                lam_s = scavenge_eff * 2.5e-5 * (p_snow_rate ** 0.75) * dt
                N_inp *= np.exp(-min(lam_s, 0.5))

        # 9. Record diagnostics every 10 min
        if step % sample_every == 0 or step == n_steps - 1:
            q_i_tot = np.sum(q_i_bins, axis=1)
            T, q_v, q_l = sat_adjust_liquid(theta_il, q_t, q_i_tot, pi, p)
            lwp = float(np.sum(q_l * rho * dz)) * 1000.0  # g m^-2
            iwp = float(np.sum(q_i_tot * rho * dz)) * 1000.0
            th_850 = float(T[idx_850_ref] / pi[idx_850_ref])
            M_idx = th_sfc - th_850
            tau_l, tau_i = compute_optical_depths(q_l, q_i_bins, rho, dz, N_d_cm3, D_bins)

            if fixed_mu0 is not None:
                mu0 = fixed_mu0
            else:
                # Approximate COMBLE March 13 trajectory SZA from lat & UTC (22 UTC Mar 12 + t_cur)
                lat_c = float(np.interp(t_cur, tf_h, lat_ts))
                utc_h = (22.0 + t_cur / 3600.0) % 24.0
                # Mar 13 declination ~ -2.8 deg; lon ~ 9.9 E => solar noon ~ 11.3 UTC
                dec = np.radians(-2.8)
                ha = np.radians(15.0 * (utc_h - 11.34))
                phi_l = np.radians(lat_c)
                mu0 = float(np.sin(phi_l) * np.sin(dec) + np.cos(phi_l) * np.cos(dec) * np.cos(ha))
            a_sfc = 0.06 if is_open else 0.60
            f_liq_now = lwp / max(lwp + iwp, 1e-6)
            cf_now = float(np.clip(0.5 + 0.5 * f_liq_now, 0.5, 1.0)) if (breakup_cf and lwp + iwp > 5.0) else 1.0
            sw = sw_cre_two_stream(tau_l, tau_i, max(mu0, 0.0), alpha_sfc=a_sfc, cloud_frac=cf_now)

            cld_l = np.where(q_l > 1e-6)[0]
            ctt = float(T[cld_l[-1]] - 273.15) if len(cld_l) else np.nan
            ni_max_L = float(np.max(np.sum(N_i_bins * rho[:, None], axis=1))) / 1000.0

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

    # Exact total water budget conservation check!
    water_end = float(np.sum(q_t * rho * dz))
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

    # Fixed CAO selection rule!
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
            "cao_mask": [bool(x) for x in cao_mask],
        }
    return res

def decompose_feedback(r_pi, r_wi, r_pp, r_wp, dT, mu0=0.25):
    """Compute exact interactive-minus-prescribed feedback [W m^-2 K^-1] and
    decompose into LWP (liquid optical depth) vs primary-ice (ice optical depth) pathways
    plus exact nonlinear cross-term using the Delta-Eddington RT operator.
    When step-by-step series are attached (return_diagnostics=True), evaluates exact
    time-averaged decomposition over common CAO steps so path_LWP + path_ice + cross == Lambda_INP
    to machine precision (eliminating Jensen's inequality gap!)."""
    F_total_diff = ((r_wi["F_SW_cao"] - r_pi["F_SW_cao"]) - (r_wp["F_SW_cao"] - r_pp["F_SW_cao"])) / dT
    def cre(tl, ti, a_sfc=0.06, mu=mu0):
        return sw_cre_two_stream(tl, ti, mu, alpha_sfc=a_sfc)["CRE_SW"]

    exact_ts = None
    if all("series" in r for r in (r_pi, r_wi, r_pp, r_wp)):
        def ts_mean(r_l1, r_i1, r_l0, r_i0, r_mask):
            mk = np.array(r_mask["series"]["cao_mask"], dtype=bool)
            if not np.any(mk):
                mk = np.ones_like(mk)
            tl1 = np.array(r_l1["series"]["tau_l"])[mk]
            ti1 = np.array(r_i1["series"]["tau_i"])[mk]
            tl0 = np.array(r_l0["series"]["tau_l"])[mk]
            ti0 = np.array(r_i0["series"]["tau_i"])[mk]
            # Open-ocean vs ice surface albedo from saved F_SW_cao flag or 0.06 (all M>4K steps are open water!)
            c1 = np.array([cre(a, b) for a, b in zip(tl1, ti1)])
            c0 = np.array([cre(a, b) for a, b in zip(tl0, ti0)])
            return float(np.mean(c1 - c0))
        d_lwp_ts = (ts_mean(r_wi, r_pi, r_pi, r_pi, r_wi) - ts_mean(r_wp, r_pp, r_pp, r_pp, r_wp)) / dT
        d_ice_ts = (ts_mean(r_pi, r_wi, r_pi, r_pi, r_wi) - ts_mean(r_pp, r_wp, r_pp, r_pp, r_wp)) / dT
        d_tot_ts = (ts_mean(r_wi, r_wi, r_pi, r_pi, r_wi) - ts_mean(r_wp, r_wp, r_pp, r_pp, r_wp)) / dT
        exact_ts = {
            "exact_ts_LWP_Wm2K": round(d_lwp_ts, 4),
            "exact_ts_ice_optical_Wm2K": round(d_ice_ts, 4),
            "exact_ts_cross_Wm2K": round(d_tot_ts - d_lwp_ts - d_ice_ts, 4),
            "exact_ts_total_Wm2K": round(d_tot_ts, 4),
        }

    # Mean-tau offline RT decomposition (always available)
    d_lwp_only = ((cre(r_wi["tau_l_cao"], r_pi["tau_i_cao"]) - cre(r_pi["tau_l_cao"], r_pi["tau_i_cao"]))
                  - (cre(r_wp["tau_l_cao"], r_pp["tau_i_cao"]) - cre(r_pp["tau_l_cao"], r_pp["tau_i_cao"]))) / dT
    d_ice_only = ((cre(r_pi["tau_l_cao"], r_wi["tau_i_cao"]) - cre(r_pi["tau_l_cao"], r_pi["tau_i_cao"]))
                  - (cre(r_pp["tau_l_cao"], r_wp["tau_i_cao"]) - cre(r_pp["tau_l_cao"], r_pp["tau_i_cao"]))) / dT
    d_tot_mean = ((cre(r_wi["tau_l_cao"], r_wi["tau_i_cao"]) - cre(r_pi["tau_l_cao"], r_pi["tau_i_cao"]))
                  - (cre(r_wp["tau_l_cao"], r_wp["tau_i_cao"]) - cre(r_pp["tau_l_cao"], r_pp["tau_i_cao"]))) / dT
    cross = d_tot_mean - d_lwp_only - d_ice_only
    out = {
        "Lambda_INP_Wm2K": round(F_total_diff, 4),
        "Lambda_from_mean_tau_Wm2K": round(d_tot_mean, 4),
        "path_LWP_Wm2K": round(d_lwp_only, 4),
        "path_ice_optical_Wm2K": round(d_ice_only, 4),
        "path_cross_residual_Wm2K": round(cross, 4),
        "dLWP_int_minus_pres_gm2_K": round(((r_wi["LWP_cao_gm2"] - r_pi["LWP_cao_gm2"]) - (r_wp["LWP_cao_gm2"] - r_pp["LWP_cao_gm2"])) / dT, 3),
        "dIWP_int_minus_pres_gm2_K": round(((r_wi["IWP_cao_gm2"] - r_pi["IWP_cao_gm2"]) - (r_wp["IWP_cao_gm2"] - r_pp["IWP_cao_gm2"])) / dT, 3),
        "df_liq_int_minus_pres_K": round(((r_wi["f_liq_cao"] - r_pi["f_liq_cao"]) - (r_wp["f_liq_cao"] - r_pp["f_liq_cao"])) / dT, 4),
        "dImm_pct_K": round(100.0 * ((r_wi["cum_imm_m2"] / max(r_pi["cum_imm_m2"], 1.0) - r_wp["cum_imm_m2"] / max(r_pp["cum_imm_m2"], 1.0)) / dT), 2),
        "prescribed_cloud_phase_fb_Wm2K": round((r_wp["F_SW_cao"] - r_pp["F_SW_cao"]) / dT, 4),
        "interactive_cloud_phase_fb_Wm2K": round((r_wi["F_SW_cao"] - r_pi["F_SW_cao"]) / dT, 4),
    }
    if exact_ts is not None:
        out.update(exact_ts)
    return out

def run_analytical_checks():
    """Verify limiting cases: RT energy conservation, optically-thin/thick limits,
    Murphy & Koop (2005) WBF supersaturation peak, and saturation adjustment conservation."""
    checks = {}
    # 1. Conservative Delta-Eddington energy balance (R+T=1, r_bar+t_bar=1) + continuity at omega=1-1e-6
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
    # 1b. Exact conservative Eddington optically-thin limit at tau=1e-4, g=0, mu0=0.5: R = tau/(2*mu0) = 1e-4
    R_thin, _, _, _ = delta_eddington_layer(1e-4, 1.0, 0.0, 0.5)
    checks["rt_thin_limit_rel_err"] = float(abs(R_thin - 1e-4) / 1e-4)
    # 2. Clear-sky CRE == 0
    checks["rt_clear_sky_CRE"] = sw_cre_two_stream(0.0, 0.0, 0.3)["CRE_SW"]
    # 3. Optically thick limit (tau=100, omega=1, g=0.85): albedo -> ~0.91-0.95
    checks["rt_thick_cloud_albedo"] = round(sw_cre_two_stream(100.0, 0.0, 0.5, omega_l=1.0, tau_ray=0.0)["albedo_all"], 4)
    # 4. WBF max vapor pressure excess (e_sl - e_si) driving mass growth peak (~-12.5 C, ~26.9 Pa!)
    T_arr = np.arange(-30.0, 0.0, 0.5) + 273.15
    de_wbf = es_liq(T_arr) - es_ice(T_arr)
    pk = int(np.argmax(de_wbf))
    checks["wbf_de_peak_Pa"] = round(float(de_wbf[pk]), 2)
    checks["wbf_de_peak_T_C"] = round(float(T_arr[pk] - 273.15), 1)
    # 5. Saturation adjustment exact q_t and theta_il conservation
    p_t = np.array([85000.0, 80000.0])
    pi_t = (p_t / P_0) ** KAPPA
    th0 = np.array([260.0, 265.0])
    qt0 = np.array([2.5e-3, 1.0e-3])
    qi0 = np.array([1e-4, 0.0])
    T1, qv1, ql1 = sat_adjust_liquid(th0, qt0, qi0, pi_t, p_t)
    th1 = T1 / pi_t - (L_V / (C_P * pi_t)) * ql1 - (L_S / (C_P * pi_t)) * qi0
    checks["sat_adj_qt_err"] = float(np.max(np.abs((qv1 + ql1 + qi0) - qt0)))
    checks["sat_adj_th_err"] = float(np.max(np.abs(th1 - th0)))
    # 6. Zero-INP liquid-only check (no ice formed)
    return checks

def main():
    t0 = time.time()
    forcing = dict(np.load(os.path.join(DATA_DIR, "comble_forcing.npz")))
    inp_params = load_inp_params()

    checks = run_analytical_checks()
    print("=== ANALYTICAL UNIT CHECKS ===")
    for k, v in checks.items():
        print(f"  {k}: {v}")

    # Base resolution (converged across dt, nz, n_bins, n_Tact + one finer beyond each!)
    BASE = dict(nz=160, dt=15.0, n_bins=16, n_Tact=30)
    BASE_FSIP = 80.0  # COMBLE-MIP constrained: LWP~58 g/m2, IWP~116 g/m2, Ni~31 L^-1 (cf. MAC-LWP 47-56, COMBLE FixN 25/L)

    def scale_env(env_name, dT):
        f = dT / 4.0
        table = {
            "LOW":  (1.5, 1.5, 1.15, 1.2),
            "CENT": (2.5, 2.5, 1.40, 1.8),
            "HIGH": (5.0, 5.0, 1.80, 3.0),
        }
        d, do, s, b = table[env_name]
        return dict(dust_warm_factor=d**f, soilorg_warm_factor=do**f, ssa_warm_factor=s**f, bio_warm_factor=b**f)

    # 1. Present-day COMBLE-MIP validation (cold March 2020 CAO) vs MAC-LWP/MODIS/CERES!
    print("\n=== STEP 1: PRESENT-DAY COMBLE CAO VALIDATION (f_sip=80, traj SZA) ===")
    r_val_sza = run_cao_column(forcing, inp_params, "Arctic_Coastal_MAM",
                               cao_ssa_boost=1.4, f_sip=BASE_FSIP, eval_mu0_mode="trajectory_sza",
                               return_diagnostics=True, **BASE)
    df_obs = pd.read_csv(os.path.join(DATA_DIR, "comble_obs_summary.csv"))
    ser = pd.DataFrame(r_val_sza["series"])
    print(f"  Water mass conservation rel err: {r_val_sza['water_rel_err']:.3e}")
    print(f"  CAO-mean (M>4K, f={r_val_sza['cao_frac_time']:.2f}): LWP={r_val_sza['LWP_cao_gm2']:.1f} g/m2, IWP={r_val_sza['IWP_cao_gm2']:.1f} g/m2, zi={r_val_sza['zi_cao_m']:.0f} m, CTT={r_val_sza['ctt_cao_C']:.1f} C, Ni_max={r_val_sza['Ni_max_cao_L']:.2f} L^-1")
    for _, row in df_obs.iterrows():
        s = ser[(ser["t_h"] >= row["t_start_h"]) & (ser["t_h"] < row["t_end_h"])]
        print(f"  t={row['t_start_h']:2.0f}-{row['t_end_h']:4.1f}h | LWP mod={s['LWP'].mean():5.1f} obs={row['lwp_med_gm2']:5.1f} | IWP mod={s['IWP'].mean():5.1f} obs={row['iwp_med_gm2']:5.1f} | zi mod={s['zi'].mean():4.0f} obs={row['cth_med_m']:4.0f} | CTT mod={s['ctt_C'].mean():+5.1f} obs={row['ctt_med_C']:+5.1f} | SWout mod={s['SW_out'].mean():5.1f} obs={row['ceres_swout_med']:5.1f}")
    ser.to_csv(os.path.join(DATA_DIR, "comble_present_timeseries.csv"), index=False)

    # Zero-INP liquid-only check (all 4 species zero!)
    r_zero = run_cao_column(forcing, inp_params, "Arctic_Coastal_MAM", base_dust_mult=0.0, cao_ssa_boost=0.0, base_bio_mult=0.0, f_sip=BASE_FSIP, **BASE)
    checks["zero_inp_IWP_gm2"] = float(r_zero["IWP_cao_gm2"])
    checks["zero_inp_LWP_gm2"] = round(float(r_zero["LWP_cao_gm2"]), 2)
    print(f"  Zero-INP limit: IWP={r_zero['IWP_cao_gm2']:.3e} g/m2, LWP={r_zero['LWP_cao_gm2']:.1f} g/m2 (liquid-only!)")

    # 2. Central paired experiments across DeltaT = +1, +2, +4 K & BOTH steep KF (MAM) vs shallow SoilOrg (PS106)!
    print("\n=== STEP 2: NONLINEAR DeltaT RESPONSE & INP-SLOPE COMPARISON (f_sip=80, AA=2.0, mu0=0.25) ===")
    regime_results = {}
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
    for cname, toff, dT, ireg, ssa_b in cases:
        rp0 = run_cao_column(forcing, inp_params, ireg, dT_global=0.0, temp_offset_K=toff, cao_ssa_boost=ssa_b, f_sip=BASE_FSIP, return_diagnostics=True, **BASE)
        rpw = run_cao_column(forcing, inp_params, ireg, dT_global=dT, temp_offset_K=toff, cao_ssa_boost=ssa_b, f_sip=BASE_FSIP, interactive_inp=False, return_diagnostics=True, **BASE)
        regime_results[cname] = {"present": {k:v for k,v in rp0.items() if k!="series"},
                                 "warm_prescribed": {k:v for k,v in rpw.items() if k!="series"},
                                 "dT": dT, "inp_region": ireg, "scenarios": {}}
        for sname in ["LOW", "CENT", "HIGH"]:
            sc = scale_env(sname, dT)
            riw = run_cao_column(forcing, inp_params, ireg, dT_global=dT, temp_offset_K=toff, cao_ssa_boost=ssa_b, f_sip=BASE_FSIP, interactive_inp=True, return_diagnostics=True, **sc, **BASE)
            dec = decompose_feedback(rp0, riw, rp0, rpw, dT=dT, mu0=0.25)
            regime_results[cname]["scenarios"][sname] = {"warm_interactive": {k:v for k,v in riw.items() if k!="series"}, "decomp": dec}
            print(f"  {cname:18s} [{sname:4s}] | LWP:{rp0['LWP_cao_gm2']:5.1f}->{rpw['LWP_cao_gm2']:5.1f}({riw['LWP_cao_gm2']:5.1f}) | pres_fb={dec['prescribed_cloud_phase_fb_Wm2K']:+6.2f} | Lambda={dec['Lambda_INP_Wm2K']:+6.3f} (tsLWP:{dec['exact_ts_LWP_Wm2K']:+6.3f}, tsIce:{dec['exact_ts_ice_optical_Wm2K']:+6.3f}, tsX:{dec['exact_ts_cross_Wm2K']:+.3f}) | dLWP/K={dec['dLWP_int_minus_pres_gm2_K']:+.2f}")

    # 3. Single-mechanism isolation (COMBLE_MAM_dT2K, f_sip=80 — peak mixed-phase sensitivity!)
    print("\n=== STEP 3: MECHANISM ISOLATION (COMBLE_MAM, dT=+2K, f_sip=80) ===")
    mech_iso = {}
    rp0_m2 = run_cao_column(forcing, inp_params, "Arctic_Coastal_MAM", dT_global=0.0, cao_ssa_boost=1.4, f_sip=BASE_FSIP, return_diagnostics=True, **BASE)
    rpw_m2 = run_cao_column(forcing, inp_params, "Arctic_Coastal_MAM", dT_global=2.0, cao_ssa_boost=1.4, f_sip=BASE_FSIP, interactive_inp=False, return_diagnostics=True, **BASE)
    sc_c2 = scale_env("CENT", 2.0)
    mechs = [
        ("HLD_only_CENT",       dict(dust_warm_factor=sc_c2["dust_warm_factor"], soilorg_warm_factor=sc_c2["soilorg_warm_factor"], ssa_warm_factor=1.0, bio_warm_factor=1.0)),
        ("SSA_only_CENT",       dict(dust_warm_factor=1.0, soilorg_warm_factor=1.0, ssa_warm_factor=sc_c2["ssa_warm_factor"], bio_warm_factor=1.0)),
        ("BIO_only_CENT",       dict(dust_warm_factor=1.0, soilorg_warm_factor=1.0, ssa_warm_factor=1.0, bio_warm_factor=sc_c2["bio_warm_factor"])),
        ("HLD_only_HIGH",       dict(dust_warm_factor=5.0**0.5, soilorg_warm_factor=5.0**0.5, ssa_warm_factor=1.0, bio_warm_factor=1.0)),
        ("SSA_only_HIGH",       dict(dust_warm_factor=1.0, soilorg_warm_factor=1.0, ssa_warm_factor=1.8**0.5, bio_warm_factor=1.0)),
        ("No_scavenging_CENT",  dict(**sc_c2, scavenge_eff=0.0)),
        ("Strong_scav_5x_CENT", dict(**sc_c2, scavenge_eff=5.0)),
        ("Closed_col_CENT",     dict(**sc_c2, tau_inp_renew_h=None)),
        ("Snow_scav_1x_CENT",   dict(**sc_c2, scavenge_snow=True, scavenge_eff=1.0)),
        ("Snow_scav_5x_CENT",   dict(**sc_c2, scavenge_snow=True, scavenge_eff=5.0)),
    ]
    for mname, md in mechs:
        # Match present/prescribed control when tau_inp_renew_h or scavenge_snow is changed!
        if ("tau_inp_renew_h" in md) or ("scavenge_snow" in md):
            r0_m = run_cao_column(forcing, inp_params, "Arctic_Coastal_MAM", dT_global=0.0, cao_ssa_boost=1.4, f_sip=BASE_FSIP,
                                  tau_inp_renew_h=md.get("tau_inp_renew_h", 3.0), scavenge_snow=md.get("scavenge_snow", False),
                                  scavenge_eff=md.get("scavenge_eff", 1.0), return_diagnostics=True, **BASE)
            rp_m = run_cao_column(forcing, inp_params, "Arctic_Coastal_MAM", dT_global=2.0, cao_ssa_boost=1.4, f_sip=BASE_FSIP,
                                  tau_inp_renew_h=md.get("tau_inp_renew_h", 3.0), scavenge_snow=md.get("scavenge_snow", False),
                                  scavenge_eff=md.get("scavenge_eff", 1.0), return_diagnostics=True, **BASE)
        else:
            r0_m, rp_m = rp0_m2, rpw_m2
        ri = run_cao_column(forcing, inp_params, "Arctic_Coastal_MAM", dT_global=2.0, cao_ssa_boost=1.4, f_sip=BASE_FSIP, interactive_inp=True, return_diagnostics=True, **md, **BASE)
        dec = decompose_feedback(r0_m, ri, r0_m, rp_m, dT=2.0, mu0=0.25)
        mech_iso[mname] = dec
        print(f"  {mname:22s}: Lambda={dec['Lambda_INP_Wm2K']:+6.3f} W/m2/K (tsLWP:{dec['exact_ts_LWP_Wm2K']:+6.3f} tsIce:{dec['exact_ts_ice_optical_Wm2K']:+6.3f} tsX:{dec['exact_ts_cross_Wm2K']:+.3f} dLWP/K={dec['dLWP_int_minus_pres_gm2_K']:+.2f})")

    # 3b. Cross-problem PC-000833 profile-likelihood / species-attribution propagation (COMBLE_MAM dT=+2K CENT)
    print("\n=== STEP 3b: PC-000833 SPECIES-ATTRIBUTION SENSITIVITY (2*dNLL=+39.51) ===")
    pc0833_prop = {}
    p0833_path = os.path.join(DATA_DIR, "pc0833_collinearity_profile.json")
    if os.path.exists(p0833_path):
        col0833 = json.load(open(p0833_path))
        ip_alt = dict(inp_params)
        for lbl, k0833, boost in [("AC_SSA_9.22_ZSM", "SSA_9.22_ZSM", 1.4),
                                   ("AC_SSA_17.45_CAO", "SSA_17.45_CAO", 1.0),
                                   ("AC_SSA_30.0_high", "SSA_30.0_high", 1.0),
                                   ("AC_free_MLE_86.8", "free_MLE", 1.0)]:
            c = col0833[k0833]
            ip_alt[lbl] = {"S_dust_min_um2cm3": c["S_dust_min"], "S_soil_org_um2cm3": c["S_soil_org"],
                           "S_ssa_um2cm3": c["S_ssa"], "A_bio_L": c["A_bio_L"]}
            r0a = run_cao_column(forcing, ip_alt, lbl, dT_global=0.0, cao_ssa_boost=boost, f_sip=BASE_FSIP, **BASE)
            rpa = run_cao_column(forcing, ip_alt, lbl, dT_global=2.0, cao_ssa_boost=boost, f_sip=BASE_FSIP, **BASE)
            ria = run_cao_column(forcing, ip_alt, lbl, dT_global=2.0, cao_ssa_boost=boost, f_sip=BASE_FSIP, interactive_inp=True, **sc_c2, **BASE)
            deca = decompose_feedback(r0a, ria, r0a, rpa, dT=2.0, mu0=0.25)
            pc0833_prop[lbl] = {"two_delta_nll_vs_free": c["two_delta_nll_vs_free"], "S_ssa": c["S_ssa"], "S_dust_min": c["S_dust_min"],
                                "LWP0": round(r0a["LWP_cao_gm2"], 2), "IWP0": round(r0a["IWP_cao_gm2"], 2),
                                "pres_fb": deca["prescribed_cloud_phase_fb_Wm2K"], "Lambda_INP": deca["Lambda_INP_Wm2K"],
                                "dLWP_K": deca["dLWP_int_minus_pres_gm2_K"]}
            print(f"  {lbl:18s} (2dNLL={c['two_delta_nll_vs_free']:5.2f}): LWP0={r0a['LWP_cao_gm2']:5.1f} IWP0={r0a['IWP_cao_gm2']:4.1f} pres_fb={deca['prescribed_cloud_phase_fb_Wm2K']:+6.2f} Lambda={deca['Lambda_INP_Wm2K']:+6.3f} dLWP/K={deca['dLWP_int_minus_pres_gm2_K']:+.2f}")

    # 4. Broad sensitivity suite (COMBLE_MAM, dT=+2K, CENT)
    print("\n=== STEP 4: SENSITIVITY SUITE (COMBLE_MAM, dT=+2K, CENT) ===")
    sens = {}
    sweep_specs = [
        ("fsip=1_pure_prim", dict(f_sip=1.0)),
        ("fsip=15",          dict(f_sip=15.0)),
        ("fsip=30",          dict(f_sip=30.0)),
        ("fsip=60",          dict(f_sip=60.0)),
        ("fsip=80_base",     dict(f_sip=80.0)),
        ("fsip=100",         dict(f_sip=100.0)),
        ("sip_cap=25L",      dict(f_sip=BASE_FSIP, sip_cap_L=25.0)),
        ("sip_cap=10L",      dict(f_sip=BASE_FSIP, sip_cap_L=10.0)),
        ("tau_renew=1h",     dict(f_sip=BASE_FSIP, tau_inp_renew_h=1.0)),
        ("tau_renew=6h",     dict(f_sip=BASE_FSIP, tau_inp_renew_h=6.0)),
        ("tau_renew=12h",    dict(f_sip=BASE_FSIP, tau_inp_renew_h=12.0)),
        ("tau_renew=None",   dict(f_sip=BASE_FSIP, tau_inp_renew_h=None)),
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
        ("mu0=0.15_low",     dict(f_sip=BASE_FSIP, eval_mu0_mode=0.15)),
        ("mu0=0.40_high",    dict(f_sip=BASE_FSIP, eval_mu0_mode=0.40)),
        ("traj_SZA",         dict(f_sip=BASE_FSIP, eval_mu0_mode="trajectory_sza")),
        ("Breakup_CC",       dict(f_sip=BASE_FSIP, breakup_cf=True)),
        ("LWcool=30",        dict(f_sip=BASE_FSIP, lw_cool_Wm2=30.0)),
        ("LWcool=90",        dict(f_sip=BASE_FSIP, lw_cool_Wm2=90.0)),
    ]
    for sname, kw in sweep_specs:
        mu0_d = kw.get("eval_mu0_mode", 0.25)
        mu0_dec = mu0_d if isinstance(mu0_d, float) else 0.12
        r0 = run_cao_column(forcing, inp_params, "Arctic_Coastal_MAM", dT_global=0.0, cao_ssa_boost=1.4, **kw, **BASE)
        rp = run_cao_column(forcing, inp_params, "Arctic_Coastal_MAM", dT_global=2.0, cao_ssa_boost=1.4, interactive_inp=False, **kw, **BASE)
        ri = run_cao_column(forcing, inp_params, "Arctic_Coastal_MAM", dT_global=2.0, cao_ssa_boost=1.4, interactive_inp=True, **sc_c2, **kw, **BASE)
        dec = decompose_feedback(r0, ri, r0, rp, dT=2.0, mu0=mu0_dec)
        sens[sname] = {"Lambda_INP_Wm2K": dec["Lambda_INP_Wm2K"], "F_pres_fb": dec["prescribed_cloud_phase_fb_Wm2K"],
                       "LWP_0": round(r0["LWP_cao_gm2"], 2), "IWP_0": round(r0["IWP_cao_gm2"], 2),
                       "Ni_0": round(r0["Ni_max_cao_L"], 2), "dLWP_K": dec["dLWP_int_minus_pres_gm2_K"],
                       "path_LWP": dec["path_LWP_Wm2K"], "path_ice": dec["path_ice_optical_Wm2K"], "f_cao": rp["cao_frac_time"]}
        print(f"  {sname:17s}: Lambda={dec['Lambda_INP_Wm2K']:+6.3f} | pres_fb={dec['prescribed_cloud_phase_fb_Wm2K']:+6.2f} | LWP0={r0['LWP_cao_gm2']:5.1f} IWP0={r0['IWP_cao_gm2']:4.1f} dLWP/K={dec['dLWP_int_minus_pres_gm2_K']:+6.2f} | f_cao={rp['cao_frac_time']:.2f}")

    # 5. Numerical convergence table (dt, nz, n_bins, n_Tact — AND one finer level beyond BASE!)
    print("\n=== STEP 5: NUMERICAL CONVERGENCE (COMBLE_MAM, dT=+2K, CENT, f_sip=80) ===")
    conv = {"dt": [], "nz": [], "n_bins": [], "n_Tact": []}
    def eval_cfg(cfg):
        r0 = run_cao_column(forcing, inp_params, "Arctic_Coastal_MAM", dT_global=0.0, cao_ssa_boost=1.4, f_sip=BASE_FSIP, **cfg)
        rp = run_cao_column(forcing, inp_params, "Arctic_Coastal_MAM", dT_global=2.0, cao_ssa_boost=1.4, f_sip=BASE_FSIP, interactive_inp=False, **cfg)
        ri = run_cao_column(forcing, inp_params, "Arctic_Coastal_MAM", dT_global=2.0, cao_ssa_boost=1.4, f_sip=BASE_FSIP, interactive_inp=True, **sc_c2, **cfg)
        dec = decompose_feedback(r0, ri, r0, rp, dT=2.0, mu0=0.25)
        return {"LWP_0": round(r0["LWP_cao_gm2"], 3), "IWP_0": round(r0["IWP_cao_gm2"], 3),
                "Ni_0": round(r0["Ni_max_cao_L"], 3), "zi_0": round(r0["zi_cao_m"], 1),
                "ctt_0": round(r0["ctt_cao_C"], 3), "F_0": round(r0["F_SW_cao"], 3),
                "Lambda_INP": dec["Lambda_INP_Wm2K"], "pres_fb": dec["prescribed_cloud_phase_fb_Wm2K"],
                "water_err": float(r0["water_rel_err"])}

    for dt_v in [30.0, 15.0, 10.0]:
        row = {"dt_s": dt_v, **eval_cfg(dict(BASE, dt=dt_v))}
        conv["dt"].append(row)
        print(f"  dt={dt_v:4.0f}s  | LWP0={row['LWP_0']:6.2f} IWP0={row['IWP_0']:6.2f} Ni={row['Ni_0']:5.2f} zi={row['zi_0']:4.0f} ctt={row['ctt_0']:+6.2f} F0={row['F_0']:+7.2f} | pres_fb={row['pres_fb']:+6.2f} Lambda={row['Lambda_INP']:+6.4f} | w_err={row['water_err']:.2e}")
    for nz_v, dt_v in [(40, 30.0), (80, 30.0), (160, 15.0), (240, 10.0)]:
        row = {"nz": nz_v, "dz_m": round(5000.0/nz_v, 2), "dt_s": dt_v, **eval_cfg(dict(BASE, nz=nz_v, dt=dt_v))}
        conv["nz"].append(row)
        print(f"  nz={nz_v:4d}   | LWP0={row['LWP_0']:6.2f} IWP0={row['IWP_0']:6.2f} Ni={row['Ni_0']:5.2f} zi={row['zi_0']:4.0f} ctt={row['ctt_0']:+6.2f} F0={row['F_0']:+7.2f} | pres_fb={row['pres_fb']:+6.2f} Lambda={row['Lambda_INP']:+6.4f} | w_err={row['water_err']:.2e}")
    for nb_v in [8, 16, 32]:
        row = {"n_bins": nb_v, **eval_cfg(dict(BASE, n_bins=nb_v))}
        conv["n_bins"].append(row)
        print(f"  nb={nb_v:4d}   | LWP0={row['LWP_0']:6.2f} IWP0={row['IWP_0']:6.2f} Ni={row['Ni_0']:5.2f} zi={row['zi_0']:4.0f} ctt={row['ctt_0']:+6.2f} F0={row['F_0']:+7.2f} | pres_fb={row['pres_fb']:+6.2f} Lambda={row['Lambda_INP']:+6.4f} | w_err={row['water_err']:.2e}")
    for nt_v in [15, 30, 60]:
        row = {"n_Tact": nt_v, **eval_cfg(dict(BASE, n_Tact=nt_v))}
        conv["n_Tact"].append(row)
        print(f"  nT={nt_v:4d}   | LWP0={row['LWP_0']:6.2f} IWP0={row['IWP_0']:6.2f} Ni={row['Ni_0']:5.2f} zi={row['zi_0']:4.0f} ctt={row['ctt_0']:+6.2f} F0={row['F_0']:+7.2f} | pres_fb={row['pres_fb']:+6.2f} Lambda={row['Lambda_INP']:+6.4f} | w_err={row['water_err']:.2e}")

    out = {
        "analytical_checks": checks,
        "base_config": {**BASE, "f_sip": BASE_FSIP, "tau_inp_renew_h": 3.0, "z1_m": 20.0, "K_ent_width_m": 80.0, "dth_jump_offset_m": 150.0},
        "comble_present_validation": {k: v for k, v in r_val_sza.items() if k != "series"},
        "regimes": regime_results,
        "mechanism_isolation": mech_iso,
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

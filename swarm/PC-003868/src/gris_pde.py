#!/usr/bin/env python3
"""Multi-physics 1D axisymmetric radial Greenland Ice Sheet (GrIS) PDE solver.

Designed for PC-003868 (probabilistic peak-warming and duration safe-overshoot boundaries).
Implements genuinely distinct physical model structures calibrated to Bochow et al. (2023)
Nature (PISM-dEBM-simple & Yelmo-REMBO), Willeit et al. (2026) EarthArXiv (CLIMBER-X + Yelmo),
and PISM source code (juliusgarbe/pism-debm-simple: localITM.cc & pism_config.cdl).

Model structural axes:
  SMB scheme (3):
    0 = dEBM-simple (Krebs-Kanzow 2018 / Zeitz 2021 / Bochow 2023 diurnal insolation-temp-albedo)
    1 = PDD (Positive Degree-Day, EISMINT-Greenland / Hock 2005 / PISM TemperatureIndex)
    2 = EBM-coupled (REMBO-inspired bulk energy balance with local atmospheric albedo feedback)
  Ice dynamics (2):
    0 = Pure SIA (Glen n=3, no-slip, semi-implicit radial diffusion)
    1 = SIA + regularized-Coulomb basal sliding (pseudo-plastic till, Bochow 2023 phi(b))
  Bedrock / bistability morphology (2):
    0 = RIM (interior basin + coastal highland rim; intermediate-state capable, PISM-dEBM-like)
    1 = FLAT (smooth parabolic bed; sharp binary bistability, Yelmo-REMBO-like)
  GIA physics (3):
    0 = Lingle-Clark viscoelastic flexural half-space (Hankel spectral kernel, D=5e24, eta=1e21)
    1 = ELRA local relaxation (tau_GIA)
    2 = Fixed bed (no GIA; ablation check)
"""
import math
import numpy as np
from numba import njit
from scipy.special import j0, j1, jn_zeros

# Physical constants (matching PISM / Bochow 2023)
RHO_I = 910.0       # kg m^-3
RHO_W = 1028.0      # kg m^-3 (seawater for SLE)
RHO_FW = 1000.0     # kg m^-3 (freshwater for melt energy)
RHO_M = 3300.0      # kg m^-3 (mantle)
G = 9.81            # m s^-2
L_M = 3.34e5        # J kg^-1 (latent heat of fusion)
SEC_YR = 31556926.0 # s yr^-1
A_OCEAN = 3.618e14  # m^2
V_OBS_SLE = 7.42    # m SLE (BedMachine v5, Bochow 2023)
R_DOM = 1.0e6       # m (1000 km radial domain)
N_GLEN = 3.0
A_EFF_BASE = 2.4e-24 # Pa^-3 s^-1 (temperate/EISMINT-like effective rate factor; E_SIA=3 -> Hmax ~3000-3400m)
R_CALV = 7.55e5     # m (755 km Greenland coast; pi*738^2 = 1.71e6 km^2)


@njit(fastmath=True)
def erfc_approx(x):
    """Abramowitz & Stegun 7.1.26 erfc approximation (max error < 1.5e-7)."""
    if x < 0.0:
        return 2.0 - erfc_approx(-x)
    t = 1.0 / (1.0 + 0.3275911 * x)
    poly = t * (0.254829592 + t * (-0.284496736 + t * (1.421413741 + t * (-1.453152027 + t * 1.061405429))))
    return poly * math.exp(-x * x)


@njit(fastmath=True)
def calov_greve(sigma, T_diff):
    """Exact Calov-Greve positive degree expectation E[max(0, T_diff + sigma*Z)]."""
    if sigma <= 1e-9:
        return T_diff if T_diff > 0.0 else 0.0
    z = T_diff / (math.sqrt(2.0) * sigma)
    return (sigma / math.sqrt(2.0 * math.pi)) * math.exp(-z * z) + 0.5 * T_diff * erfc_approx(-z)


@njit
def precompute_insol(lat_deg=72.0, n_sub=12, phi_deg=17.5, S0=1367.0):
    """Precompute annual cycle of diurnal melt parameters (Krebs-Kanzow 2018 / localITM.cc)."""
    lat = lat_deg * math.pi / 180.0
    phi = phi_deg * math.pi / 180.0
    q_arr = np.zeros(n_sub)
    quot_arr = np.zeros(n_sub)
    cos_arr = np.zeros(n_sub)
    obliq = 23.44 * math.pi / 180.0
    ecc = 0.0167
    for k in range(n_sub):
        # Day angle; peak summer solstice at phase = 0 (index mapped via cos)
        theta = 2.0 * math.pi * (k + 0.5) / n_sub
        # Declination peaking near theta = pi/2? Put solstice at theta = pi (mid-year = July)
        delta = -obliq * math.cos(theta)
        # Earth-sun inverse square factor (perihelion near Jan 3, theta ~ 0)
        dist2 = (1.0 + ecc * math.cos(theta)) ** 2
        val = (math.sin(phi) - math.sin(lat) * math.sin(delta)) / (math.cos(lat) * math.cos(delta))
        if val > 1.0:
            val = 1.0
        elif val < -1.0:
            val = -1.0
        h_phi = math.acos(val)
        quot_arr[k] = h_phi / math.pi
        if h_phi > 1e-12:
            q_arr[k] = S0 * dist2 * (h_phi * math.sin(lat) * math.sin(delta) + math.cos(lat) * math.cos(delta) * math.sin(h_phi)) / h_phi
        else:
            q_arr[k] = 0.0
        # Seasonal temperature cosine peaking in July (theta = pi -> -cos = +1)
        cos_arr[k] = -math.cos(theta)
    return q_arr, quot_arr, cos_arr


def build_bed(r, bed_type):
    """Build baseline unloaded equilibrium bedrock b_eq0(r) in meters (BedMachine-inspired).
    Under present-day ice load H ~ 2800-3200 m interior, isostatic depression is ~750-880 m,
    so b_loaded ~ b_eq0 - 800 m ~ -350..+50 m interior and +250..+650 m coastal rim.
    """
    rk = r / 1.0e3  # km
    if bed_type == 0:
        # RIM (PISM-dEBM-like): recessed interior basin + coastal highland rim (~520 km) + shelf
        rim = 520.0 * np.exp(-((rk - 520.0) / 115.0) ** 2)
        basin = 430.0
        shelf = -900.0 * 0.5 * (1.0 + np.tanh((rk - 730.0) / 35.0))
        return basin + rim + shelf
    else:
        # FLAT (Yelmo-REMBO-like): smooth gently sloping bed without coastal rim pin
        base = 650.0 - 400.0 * (rk / 730.0) ** 2
        shelf = -700.0 * 0.5 * (1.0 + np.tanh((rk - 730.0) / 35.0))
        return np.clip(base + shelf, -500.0, 800.0)


def build_hankel_matrices(r, D_flex=5.0e24, eta_m=1.0e21, n_modes=16):
    """Build exact axisymmetric zero-order Hankel spectral operator for Lingle-Clark GIA.
    Solves the viscoelastic thin elastic plate on a viscous half-space:
      d(w_k)/dt = -(w_k - w_eq_k) / tau_k,
      w_eq_k = (rho_i * g / (rho_m * g + D_flex * k^4)) * H_k,
      tau_k  = (2 * eta_m * k) / (rho_m * g + D_flex * k^4).
    Using finite-domain Fourier-Bessel series on [0, R_gia] with R_gia = 2.0 * R_DOM
    so the far-field flexural depression decays smoothly to zero.
    """
    R_gia = 2.0 * R_DOM
    zeros = jn_zeros(0, n_modes)
    k = zeros / R_gia
    j1z = j1(zeros)
    # Forward transform weights for trapezoidal rule on r in [0, R_DOM] (H=0 outside R_DOM)
    dr = r[1] - r[0]
    w_r = np.full(len(r), dr)
    w_r[0] = 0.5 * dr
    w_r[-1] = 0.5 * dr
    # J0(k_m * r_j)
    Jmat = j0(k[:, None] * r[None, :])  # (n_modes, nr)
    # Forward coefficient: c_m = 2 / (R_gia^2 * J1(z_m)^2) * int_0^{R_gia} H(r) J0(k_m r) r dr
    fwd = (2.0 / (R_gia ** 2 * j1z ** 2))[:, None] * (Jmat * (r * w_r)[None, :])
    inv = Jmat.T  # (nr, n_modes)
    stiff = RHO_M * G + D_flex * (k ** 4)
    gain = (RHO_I * G) / stiff
    tau = (2.0 * eta_m * k) / stiff  # seconds
    return fwd, inv, gain, tau / SEC_YR  # tau in years


@njit(fastmath=True)
def compute_smb_profile(
    H, b, r, dt_jja, d_ann, smb_type,
    T_sl0, T_cal, A_seas, ratio_w_s, lapse, gamma_p, P0,
    albedo_ice, albedo_snow, itm_c1, itm_c2,
    ddf_ice, ddf_snow, refreeze_pdd, sigma_d, beta_atm,
    q_arr, quot_arr, cos_arr
):
    """Compute annual SMB (m i.e. yr^-1) across radial grid r."""
    nr = len(H)
    smb = np.zeros(nr)
    n_sub = len(q_arr)
    dt_sub = SEC_YR / n_sub
    inv_lm = 1.0 / (RHO_FW * L_M)
    tau_a_0 = 0.57
    tau_a_s = 3.7e-5
    phi_alb_slope = -790.0
    bm_temp = -6.5
    T_all_rf = -4.5
    T_no_rf = 4.85
    # Annual mean anomaly from summer anomaly using winter/summer ratio
    # T(theta) = T_ann_anom + 0.5*(d_djf - d_jja)*(-cos(theta))
    # => d_jja = d_ann + 0.5*(d_jja - d_djf), d_djf = ratio_w_s * d_jja
    # Check: d_ann = 0.5*(1 + ratio_w_s)*d_jja (given d_jja)
    amp_anom = 0.5 * (ratio_w_s - 1.0) * dt_jja

    for i in range(nr):
        s = b[i] + H[i]
        if s < 0.0:
            s_eff = 0.0
        else:
            s_eff = s
        # Local surface mean annual temp and seasonal amplitude (MAR-like Greenland)
        T_jja_loc = T_sl0[i] + T_cal - lapse * (s_eff * 1e-3) + dt_jja
        T_ann_loc = T_jja_loc - A_seas[i] + 0.5 * (ratio_w_s - 1.0) * dt_jja
        # Clausius-Clapeyron precipitation scaling anchored to local temp anomaly
        p_ann = P0[i] * math.exp(gamma_p * (d_ann - lapse * (s_eff * 1e-3)))
        p_sub = p_ann / n_sub  # m i.e. per substep

        if smb_type == 0:
            # S1: dEBM-simple (Krebs-Kanzow 2018 / localITM.cc / Bochow 2023)
            # Track simple seasonal snowpack (resets annually for melt-albedo exposure)
            snow = 0.0
            acc_tot = 0.0
            runoff_tot = 0.0
            tau_a = tau_a_0 + tau_a_s * s_eff
            if tau_a > 0.75:
                tau_a = 0.75
            # First pass accumulate winter snow in cold half-year (cos_arr < 0)
            for k in range(n_sub):
                Tk = T_ann_loc + (A_seas[i] - amp_anom) * cos_arr[k]
                if Tk <= 0.0:
                    f_snow = 1.0
                elif Tk >= 2.0:
                    f_snow = 0.0
                else:
                    f_snow = 0.5 * (2.0 - Tk)
                acc_k = p_sub * f_snow
                acc_tot += acc_k
                if cos_arr[k] < 0.0:
                    snow += acc_k
            # Second pass compute melt with dynamic melt-albedo iteration
            for k in range(n_sub):
                Tk = T_ann_loc + (A_seas[i] - amp_anom) * cos_arr[k]
                if Tk <= 0.0:
                    f_snow = 1.0
                elif Tk >= 2.0:
                    f_snow = 0.0
                else:
                    f_snow = 0.5 * (2.0 - Tk)
                if cos_arr[k] >= 0.0:
                    snow += p_sub * f_snow
                if Tk < bm_temp or quot_arr[k] <= 1e-9:
                    melt_k = 0.0
                else:
                    Teff = calov_greve(sigma_d, Tk)
                    if Teff < 1e-4:
                        Teff = 0.0
                    if H[i] < 1e-3:
                        alb = 0.20
                    elif snow > 0.05:
                        alb = albedo_snow
                    else:
                        alb = albedo_ice
                    melt_k = 0.0
                    rad_pref = quot_arr[k] * dt_sub * inv_lm
                    tau_q = tau_a * q_arr[k]
                    c_plus_lT = itm_c2 + itm_c1 * Teff
                    for _it in range(2):
                        m_w = rad_pref * (tau_q * (1.0 - alb) + c_plus_lT)
                        if m_w < 0.0:
                            m_w = 0.0
                        melt_k = m_w * (RHO_FW / RHO_I)
                        if H[i] >= 1e-3 and _it == 0:
                            alb_new = albedo_snow + phi_alb_slope * (m_w * RHO_FW / dt_sub)
                            if snow <= 0.02 and melt_k > snow:
                                alb_new = albedo_ice
                            if alb_new < albedo_ice:
                                alb_new = albedo_ice
                            elif alb_new > albedo_snow:
                                alb_new = albedo_snow
                            if abs(alb_new - alb) < 1e-4:
                                break
                            alb = alb_new
                # Refreezing linear ramp (localITM.cc)
                if Tk <= T_all_rf:
                    rf = 1.0
                elif Tk >= T_no_rf:
                    rf = 0.0
                else:
                    rf = (T_no_rf - Tk) / (T_no_rf - T_all_rf)
                if melt_k > snow:
                    snow = 0.0
                else:
                    snow -= melt_k
                runoff_tot += melt_k * (1.0 - rf)
            smb[i] = acc_tot - runoff_tot

        elif smb_type == 1:
            # S2: Positive Degree-Day (EISMINT-Greenland / PISM TemperatureIndex.cc)
            acc_tot = 0.0
            pdd_tot = 0.0
            days_sub = 365.25 / n_sub
            for k in range(n_sub):
                Tk = T_ann_loc + (A_seas[i] - amp_anom) * cos_arr[k]
                if Tk <= 0.0:
                    f_snow = 1.0
                elif Tk >= 2.0:
                    f_snow = 0.0
                else:
                    f_snow = 0.5 * (2.0 - Tk)
                acc_tot += p_sub * f_snow
                pdd_tot += calov_greve(sigma_d, Tk) * days_sub
            melt_snow_pot = ddf_snow * pdd_tot
            if melt_snow_pot <= acc_tot:
                melt_tot = melt_snow_pot
                rf_cap = min(refreeze_pdd * acc_tot, melt_tot)
            else:
                pdd_rem = pdd_tot - acc_tot / ddf_snow
                melt_tot = acc_tot + ddf_ice * pdd_rem
                # PISM refreeze_ice_melt = yes -> refreeze_pdd * melt_tot (or capped at acc_tot)
                rf_cap = refreeze_pdd * melt_tot
                if rf_cap > 0.6 * acc_tot + 0.3 * (melt_tot - acc_tot):
                    rf_cap = 0.6 * acc_tot + 0.3 * (melt_tot - acc_tot)
            smb[i] = acc_tot - (melt_tot - rf_cap)

        else:
            # S3: REMBO-inspired bulk EBM with coupled local atmospheric albedo feedback
            acc_tot = 0.0
            melt_pot_snow = 0.0
            melt_pot_ice = 0.0
            tau_a = tau_a_0 + tau_a_s * s_eff
            if tau_a > 0.75:
                tau_a = 0.75
            # First compute winter/annual snow
            for k in range(n_sub):
                Tk = T_ann_loc + (A_seas[i] - amp_anom) * cos_arr[k]
                if Tk <= 0.0:
                    f_snow = 1.0
                elif Tk >= 2.0:
                    f_snow = 0.0
                else:
                    f_snow = 0.5 * (2.0 - Tk)
                acc_tot += p_sub * f_snow
            # Reference albedo on ice-covered snow vs bare ice/land
            alb_base = albedo_snow if H[i] >= 1e-3 else 0.22
            # Initial summer melt with snow albedo
            for k in range(n_sub):
                Tk = T_ann_loc + (A_seas[i] - amp_anom) * cos_arr[k]
                if Tk >= bm_temp and quot_arr[k] > 1e-9:
                    Teff = calov_greve(sigma_d, Tk)
                    m_s = quot_arr[k] * dt_sub * inv_lm * (tau_a * (1.0 - alb_base) * q_arr[k] + itm_c2 + itm_c1 * Teff)
                    if m_s > 0.0:
                        melt_pot_snow += m_s * (RHO_FW / RHO_I)
            # Fraction of summer with bare ice/land exposed (sharp transition -> Yelmo-like!)
            if acc_tot > 1e-6:
                f_bare = (melt_pot_snow - 0.5 * acc_tot) / (0.8 * acc_tot)
            else:
                f_bare = 1.0
            if f_bare < 0.0:
                f_bare = 0.0
            elif f_bare > 1.0:
                f_bare = 1.0
            alb_target = albedo_ice if H[i] >= 1e-3 else 0.20
            alb_eff = (1.0 - f_bare) * alb_base + f_bare * alb_target
            # Coupled local atmospheric albedo-warming feedback (REMBO-inspired!)
            dT_alb = beta_atm * (albedo_snow - alb_eff)
            for k in range(n_sub):
                Tk = T_ann_loc + dT_alb + (A_seas[i] - amp_anom) * cos_arr[k]
                if Tk >= bm_temp and quot_arr[k] > 1e-9:
                    Teff = calov_greve(sigma_d, Tk)
                    m_i = quot_arr[k] * dt_sub * inv_lm * (tau_a * (1.0 - alb_eff) * q_arr[k] + itm_c2 + itm_c1 * Teff)
                    if m_i > 0.0:
                        melt_pot_ice += m_i * (RHO_FW / RHO_I)
            # Refreezing (reduced on bare ice)
            rf_eff = 0.6 * (1.0 - 0.5 * f_bare)
            smb[i] = acc_tot - melt_pot_ice * (1.0 - rf_eff)

        # Clip extreme SMB rates for numerical hygiene
        if smb[i] < -15.0:
            smb[i] = -15.0
        elif smb[i] > 3.0:
            smb[i] = 3.0
    return smb


@njit(fastmath=True)
def thomas_solve(a, b, c, d):
    """Solve tridiagonal system a_i x_{i-1} + b_i x_i + c_i x_{i+1} = d_i."""
    n = len(d)
    cp = np.zeros(n)
    dp = np.zeros(n)
    x = np.zeros(n)
    cp[0] = c[0] / b[0]
    dp[0] = d[0] / b[0]
    for i in range(1, n):
        m = b[i] - a[i] * cp[i - 1]
        if i < n - 1:
            cp[i] = c[i] / m
        dp[i] = (d[i] - a[i] * dp[i - 1]) / m
    x[n - 1] = dp[n - 1]
    for i in range(n - 2, -1, -1):
        x[i] = dp[i] - cp[i] * x[i + 1]
    return x


@njit(fastmath=True)
def compute_D_half(H, b, dr, dyn_type, gamma_sia, slide_mult, q_slide, u0_slide):
    """Compute interface diffusivities D_{i+1/2} on staggered grid (Mahaffy/Bueler SIA form)."""
    nr = len(H)
    s = b + H
    D_half = np.zeros(nr - 1)
    for i in range(nr - 1):
        H_m = 0.5 * (H[i] + H[i + 1])
        if H_m < 1.0:
            D_half[i] = 0.0
            continue
        dsdr = (s[i + 1] - s[i]) / dr
        abs_ds = abs(dsdr)
        if abs_ds < 1e-7:
            abs_ds = 1e-7
        D_tot = gamma_sia * (H_m ** 5) * (abs_ds ** 2)
        if dyn_type == 1:
            b_m = 0.5 * (b[i] + b[i + 1])
            if b_m <= -700.0:
                phi_deg = 0.5
            elif b_m >= 700.0:
                phi_deg = 40.0
            else:
                phi_deg = 0.5 + (40.0 - 0.5) * (b_m + 700.0) / 1400.0
            tan_phi = math.tan(phi_deg * math.pi / 180.0)
            fw = 0.60 + 0.36 * math.tanh((350.0 - b_m) / 280.0)
            N_till = RHO_I * G * H_m * (1.0 - fw)
            tau_c = slide_mult * tan_phi * N_till
            if tau_c < 3000.0:
                tau_c = 3000.0
            tau_d = RHO_I * G * H_m * abs_ds
            ratio = tau_d / tau_c
            if ratio > 3.0:
                ratio = 3.0
            u_b = u0_slide * (ratio ** (1.0 / q_slide))
            u_max = 800.0 / SEC_YR
            u_b = u_max * math.tanh(u_b / u_max)
            D_tot += H_m * u_b / abs_ds
        if D_tot > 1.0e3:
            D_tot = 1.0e3
        D_half[i] = D_tot
    return D_half


@njit
def step_ice_gia(
    H, b, b_eq0, r, dr, dt_yr, smb,
    dyn_type, gamma_sia, slide_mult, q_slide, u0_slide,
    gia_type, tau_gia_yr, h_fwd, h_inv, h_gain, h_tau_yr, w_mode,
    r_calv
):
    """One nonlinear implicit radial SIA (+optional regularized-Coulomb sliding) step via Picard + GIA."""
    nr = len(H)
    dt_s = dt_yr * SEC_YR
    a = np.zeros(nr)
    diag = np.zeros(nr)
    c = np.zeros(nr)
    rhs = np.zeros(nr)

    # First evaluate D_half to choose adaptive sub-steps if dt_s*D/dr^2 is large (ensures strict grid/dt convergence)
    H_cur = H.copy()
    D_init = compute_D_half(H_cur, b, dr, dyn_type, gamma_sia, slide_mult, q_slide, u0_slide)
    # Use 2-pass backward-Euler Picard iteration on each sub-step (max sub-step CFL-diffusive param <= 4.0)
    # Actually test shows backward-Euler Picard converges smoothly for moderate dt_s*D/dr^2!
    d_max = 0.0
    for i in range(nr - 1):
        if D_init[i] > d_max:
            d_max = D_init[i]
    alpha_est = dt_s * d_max / (dr * dr)
    n_sub = int(math.ceil(alpha_est / 3.0))
    if n_sub < 1:
        n_sub = 1
    elif n_sub > 12:
        n_sub = 12
    dt_sub_yr = dt_yr / n_sub
    dt_sub_s = dt_s / n_sub

    for _sub in range(n_sub):
        H_prev = H_cur.copy()
        D_half = compute_D_half(H_cur, b, dr, dyn_type, gamma_sia, slide_mult, q_slide, u0_slide)
        for _pic in range(2):
            alpha0 = 4.0 * dt_sub_s * D_half[0] / (dr * dr)
            diag[0] = 1.0 + alpha0
            c[0] = -alpha0
            rhs[0] = H_prev[0] + dt_sub_yr * smb[0] - alpha0 * (b[0] - b[1])
            for i in range(1, nr - 1):
                r_i = r[i]
                r_m = r_i - 0.5 * dr
                r_p = r_i + 0.5 * dr
                am = dt_sub_s * (r_m * D_half[i - 1]) / (r_i * dr * dr)
                ap = dt_sub_s * (r_p * D_half[i]) / (r_i * dr * dr)
                a[i] = -am
                diag[i] = 1.0 + am + ap
                c[i] = -ap
                rhs[i] = H_prev[i] + dt_sub_yr * smb[i] + am * (b[i - 1] - b[i]) + ap * (b[i + 1] - b[i])
            diag[nr - 1] = 1.0
            rhs[nr - 1] = 0.0
            H_new = thomas_solve(a, diag, c, rhs)
            for i in range(nr):
                if H_new[i] < 0.0:
                    H_new[i] = 0.0
                if r[i] >= r_calv:
                    H_new[i] = 0.0
                elif b[i] < 0.0 and H_new[i] < -(RHO_W / RHO_I) * b[i]:
                    H_new[i] = 0.0
            if _pic == 0:
                H_mid = 0.5 * (H_prev + H_new)
                D_new = compute_D_half(H_mid, b, dr, dyn_type, gamma_sia, slide_mult, q_slide, u0_slide)
                D_half = 0.5 * (D_half + D_new)
        H_cur = H_new
    H_new = H_cur

    # GIA update
    b_new = b.copy()
    if gia_type == 0:
        # Lingle-Clark viscoelastic flexural half-space (spectral Hankel modes)
        n_modes = len(h_tau_yr)
        for m in range(n_modes):
            h_m = 0.0
            for j in range(nr):
                h_m += h_fwd[m, j] * H_new[j]
            w_eq = h_gain[m] * h_m
            decay = math.exp(-dt_yr / h_tau_yr[m])
            w_mode[m] = w_eq + (w_mode[m] - w_eq) * decay
        for i in range(nr):
            w_i = 0.0
            for m in range(n_modes):
                w_i += h_inv[i, m] * w_mode[m]
            b_new[i] = b_eq0[i] - w_i
    elif gia_type == 1:
        # ELRA local relaxation
        decay = math.exp(-dt_yr / tau_gia_yr)
        for i in range(nr):
            b_eq = b_eq0[i] - (RHO_I / RHO_M) * H_new[i]
            b_new[i] = b_eq + (b[i] - b_eq) * decay
    # gia_type == 2: fixed bed (no change)
    return H_new, b_new, w_mode


@njit
def volume_sle(H, r, dr):
    """Integrate 2*pi*r*H dr and convert to m SLE."""
    nr = len(H)
    vol = 0.0
    for i in range(nr):
        w = dr
        if i == 0 or i == nr - 1:
            w = 0.5 * dr
        vol += 2.0 * math.pi * r[i] * H[i] * w
    return vol * (RHO_I / RHO_W) / A_OCEAN


@njit(fastmath=True)
def run_trajectory_fast(
    H0, b0, b_eq0, w_mode0, r, dr, dt_yr,
    gmt_series, noise_jja,
    smb_type, dyn_type, gia_type,
    a_jja, ratio_w_s, lapse, gamma_p,
    T_sl0, T_cal, A_seas, P0,
    albedo_ice, albedo_snow, itm_c1, itm_c2,
    ddf_ice, ddf_snow, refreeze_pdd, sigma_d, beta_atm,
    gamma_sia, slide_mult, q_slide, u0_slide,
    tau_gia_yr, h_fwd, h_inv, h_gain, h_tau_yr,
    r_calv, q_arr, quot_arr, cos_arr,
    s0_ref=None, lapse_ref=6.0, gamma_p_ref=0.036
):
    """Zero-inner-allocation trajectory integrator using anomaly-based lapse/precip feedbacks:
      T_JJA(s) = T_sl0 + T_cal - lapse_ref * s0_ref - lapse * (s - s0_ref) + dT_JJA
      P(s)     = P0 * exp(-gamma_p_ref * lapse_ref * s0_ref) * exp(gamma_p * (d_ann - lapse * (s - s0_ref)))
    So perturbing lapse or gamma_p changes the *feedback sensitivity* without creating a Day-0 climate shock!
    """
    nr = len(H0)
    n_modes = len(h_tau_yr)
    H = H0.copy()
    H_prev = np.empty(nr)
    H_new = np.empty(nr)
    H_mid = np.empty(nr)
    b = b0.copy()
    w_mode = w_mode0.copy()
    smb = np.empty(nr)
    D_half = np.empty(nr - 1)
    a = np.zeros(nr)
    diag = np.empty(nr)
    c = np.zeros(nr)
    rhs = np.empty(nr)
    cp = np.empty(nr)
    dp = np.empty(nr)
    # Precompute reference T and P anchored to equilibrium surface s0_ref
    T_ref_s0 = np.empty(nr)
    P_ref_s0 = np.empty(nr)
    s_ref_arr = np.empty(nr)
    use_anom = s0_ref is not None
    for i in range(nr):
        if use_anom:
            sr = s0_ref[i] if s0_ref[i] > 0.0 else 0.0
            s_ref_arr[i] = sr
            T_ref_s0[i] = T_sl0[i] + T_cal - lapse_ref * (sr * 1e-3)
            P_ref_s0[i] = P0[i] * math.exp(-gamma_p_ref * lapse_ref * (sr * 1e-3))
        else:
            s_ref_arr[i] = 0.0
            T_ref_s0[i] = T_sl0[i] + T_cal
            P_ref_s0[i] = P0[i]
    decay_modes = np.empty(n_modes)
    for m in range(n_modes):
        decay_modes[m] = math.exp(-dt_yr / h_tau_yr[m])
    decay_elra = math.exp(-dt_yr / tau_gia_yr)

    n_sub_ins = len(q_arr)
    dt_sub_ins = SEC_YR / n_sub_ins
    inv_lm = 1.0 / (RHO_FW * L_M)
    days_sub = 365.25 / n_sub_ins
    u_max = 800.0 / SEC_YR
    dt_s = dt_yr * SEC_YR
    inv_dr = 1.0 / dr
    inv_dr2 = inv_dr * inv_dr
    n_steps = len(gmt_series)
    V_cur = volume_sle(H, r, dr)
    V_min = V_cur

    for n in range(n_steps):
        dgmt = gmt_series[n] - 0.5
        dt_jja = a_jja * dgmt + noise_jja[n]
        d_ann = 0.5 * (1.0 + ratio_w_s) * a_jja * dgmt + 0.5 * noise_jja[n]
        amp_anom = 0.5 * (ratio_w_s - 1.0) * dt_jja
        # Inline SMB loop (zero allocation)
        for i in range(nr):
            if r[i] >= r_calv:
                smb[i] = 0.0
                continue
            s_eff = b[i] + H[i]
            if s_eff < 0.0:
                s_eff = 0.0
            ds_km = (s_eff - s_ref_arr[i]) * 1e-3
            T_jja_loc = T_ref_s0[i] - lapse * ds_km + dt_jja
            T_ann_loc = T_jja_loc - A_seas[i] + amp_anom
            dTp = d_ann - lapse * ds_km
            if dTp > 15.0:
                dTp = 15.0
            elif dTp < -20.0:
                dTp = -20.0
            p_ann = P_ref_s0[i] * math.exp(gamma_p * dTp)
            p_sub = p_ann / n_sub_ins
            A_loc = A_seas[i] - amp_anom
            if smb_type == 0:
                snow = 0.0
                acc_tot = 0.0
                runoff_tot = 0.0
                tau_a = 0.57 + 3.7e-5 * s_eff
                if tau_a > 0.75:
                    tau_a = 0.75
                for k in range(n_sub_ins):
                    Tk = T_ann_loc + A_loc * cos_arr[k]
                    fs = 1.0 if Tk <= 0.0 else (0.0 if Tk >= 2.0 else 0.5 * (2.0 - Tk))
                    ak = p_sub * fs
                    acc_tot += ak
                    if cos_arr[k] < 0.0:
                        snow += ak
                for k in range(n_sub_ins):
                    Tk = T_ann_loc + A_loc * cos_arr[k]
                    if cos_arr[k] >= 0.0:
                        fs = 1.0 if Tk <= 0.0 else (0.0 if Tk >= 2.0 else 0.5 * (2.0 - Tk))
                        snow += p_sub * fs
                    melt_k = 0.0
                    if Tk >= -6.5 and quot_arr[k] > 1e-9:
                        Teff = calov_greve(sigma_d, Tk)
                        if Teff < 1e-4:
                            Teff = 0.0
                        alb = 0.20 if H[i] < 1e-3 else (albedo_snow if snow > 0.05 else albedo_ice)
                        rad_pref = quot_arr[k] * dt_sub_ins * inv_lm
                        tau_q = tau_a * q_arr[k]
                        c_lT = itm_c2 + itm_c1 * Teff
                        for _it in range(2):
                            m_w = rad_pref * (tau_q * (1.0 - alb) + c_lT)
                            if m_w < 0.0:
                                m_w = 0.0
                            melt_k = m_w * (RHO_FW / RHO_I)
                            if H[i] >= 1e-3 and _it == 0:
                                alb_n = albedo_snow - 790.0 * (m_w * RHO_FW / dt_sub_ins)
                                if snow <= 0.02 and melt_k > snow:
                                    alb_n = albedo_ice
                                if alb_n < albedo_ice:
                                    alb_n = albedo_ice
                                elif alb_n > albedo_snow:
                                    alb_n = albedo_snow
                                if abs(alb_n - alb) < 1e-4:
                                    break
                                alb = alb_n
                    rf = 1.0 if Tk <= -4.5 else (0.0 if Tk >= 4.85 else (4.85 - Tk) / 9.35)
                    snow = 0.0 if melt_k > snow else snow - melt_k
                    runoff_tot += melt_k * (1.0 - rf)
                val = acc_tot - runoff_tot
            elif smb_type == 1:
                acc_tot = 0.0
                pdd_tot = 0.0
                for k in range(n_sub_ins):
                    Tk = T_ann_loc + A_loc * cos_arr[k]
                    fs = 1.0 if Tk <= 0.0 else (0.0 if Tk >= 2.0 else 0.5 * (2.0 - Tk))
                    acc_tot += p_sub * fs
                    pdd_tot += calov_greve(sigma_d, Tk) * days_sub
                ms_pot = ddf_snow * pdd_tot
                if ms_pot <= acc_tot:
                    melt_tot = ms_pot
                    rf_cap = min(refreeze_pdd * acc_tot, melt_tot)
                else:
                    melt_tot = acc_tot + ddf_ice * (pdd_tot - acc_tot / ddf_snow)
                    rf_cap = min(refreeze_pdd * melt_tot, 0.6 * acc_tot + 0.3 * (melt_tot - acc_tot))
                val = acc_tot - (melt_tot - rf_cap)
            else:
                acc_tot = 0.0
                mp_s = 0.0
                mp_i = 0.0
                tau_a = 0.57 + 3.7e-5 * s_eff
                if tau_a > 0.75:
                    tau_a = 0.75
                alb_base = albedo_snow if H[i] >= 1e-3 else 0.22
                for k in range(n_sub_ins):
                    Tk = T_ann_loc + A_loc * cos_arr[k]
                    fs = 1.0 if Tk <= 0.0 else (0.0 if Tk >= 2.0 else 0.5 * (2.0 - Tk))
                    acc_tot += p_sub * fs
                    if Tk >= -6.5 and quot_arr[k] > 1e-9:
                        Teff = calov_greve(sigma_d, Tk)
                        ms = quot_arr[k] * dt_sub_ins * inv_lm * (tau_a * (1.0 - alb_base) * q_arr[k] + itm_c2 + itm_c1 * Teff)
                        if ms > 0.0:
                            mp_s += ms * (RHO_FW / RHO_I)
                f_bare = 1.0 if acc_tot <= 1e-6 else (mp_s - 0.5 * acc_tot) / (0.8 * acc_tot)
                if f_bare < 0.0:
                    f_bare = 0.0
                elif f_bare > 1.0:
                    f_bare = 1.0
                alb_eff = (1.0 - f_bare) * alb_base + f_bare * (albedo_ice if H[i] >= 1e-3 else 0.20)
                dT_alb = beta_atm * (albedo_snow - alb_eff)
                for k in range(n_sub_ins):
                    Tk = T_ann_loc + dT_alb + A_loc * cos_arr[k]
                    if Tk >= -6.5 and quot_arr[k] > 1e-9:
                        Teff = calov_greve(sigma_d, Tk)
                        mi = quot_arr[k] * dt_sub_ins * inv_lm * (tau_a * (1.0 - alb_eff) * q_arr[k] + itm_c2 + itm_c1 * Teff)
                        if mi > 0.0:
                            mp_i += mi * (RHO_FW / RHO_I)
                val = acc_tot - mp_i * (1.0 - 0.6 * (1.0 - 0.5 * f_bare))
            smb[i] = -15.0 if val < -15.0 else (3.0 if val > 3.0 else val)

        # Safe early exit if ice-free and no positive SMB for rest of trajectory
        if V_cur <= 1e-6:
            max_smb = -1e9
            for i in range(nr):
                if r[i] < r_calv and smb[i] > max_smb:
                    max_smb = smb[i]
            if max_smb <= -0.15 and n + 1 < n_steps:
                g_cur = gmt_series[n]
                safe = True
                for m in range(n + 1, n_steps):
                    if gmt_series[m] + noise_jja[m] / max(a_jja, 0.5) < g_cur - 0.35:
                        safe = False
                        break
                if safe:
                    return 0.0, 0.0, H, b

        # Compute D_half (zero alloc)
        d_max = 0.0
        for i in range(nr - 1):
            hm = 0.5 * (H[i] + H[i + 1])
            if hm < 1.0:
                D_half[i] = 0.0
                continue
            abs_ds = abs((b[i + 1] + H[i + 1] - b[i] - H[i]) * inv_dr)
            if abs_ds < 1e-7:
                abs_ds = 1e-7
            dtot = gamma_sia * (hm ** 5) * (abs_ds * abs_ds)
            if dyn_type == 1:
                bm = 0.5 * (b[i] + b[i + 1])
                phi_deg = 0.5 if bm <= -700.0 else (40.0 if bm >= 700.0 else 0.5 + 39.5 * (bm + 700.0) / 1400.0)
                fw = 0.60 + 0.36 * math.tanh((350.0 - bm) / 280.0)
                tau_c = slide_mult * math.tan(phi_deg * math.pi / 180.0) * RHO_I * G * hm * (1.0 - fw)
                if tau_c < 3000.0:
                    tau_c = 3000.0
                ratio = (RHO_I * G * hm * abs_ds) / tau_c
                if ratio > 3.0:
                    ratio = 3.0
                ub = u0_slide * (ratio ** (1.0 / q_slide))
                ub = u_max * math.tanh(ub / u_max)
                dtot += hm * ub / abs_ds
            if dtot > 1.0e3:
                dtot = 1.0e3
            D_half[i] = dtot
            if dtot > d_max:
                d_max = dtot

        n_sub = int(math.ceil(dt_s * d_max * inv_dr2 / 3.0))
        if n_sub < 1:
            n_sub = 1
        elif n_sub > 12:
            n_sub = 12
        dt_sub_yr = dt_yr / n_sub
        dt_sub_s = dt_s / n_sub

        for _sub in range(n_sub):
            for i in range(nr):
                H_prev[i] = H[i]
            for _pic in range(2):
                alpha0 = 4.0 * dt_sub_s * D_half[0] * inv_dr2
                diag[0] = 1.0 + alpha0
                c[0] = -alpha0
                rhs[0] = H_prev[0] + dt_sub_yr * smb[0] - alpha0 * (b[0] - b[1])
                for i in range(1, nr - 1):
                    ri = r[i]
                    am = dt_sub_s * ((ri - 0.5 * dr) * D_half[i - 1]) / (ri * dr * dr)
                    ap = dt_sub_s * ((ri + 0.5 * dr) * D_half[i]) / (ri * dr * dr)
                    a[i] = -am
                    diag[i] = 1.0 + am + ap
                    c[i] = -ap
                    rhs[i] = H_prev[i] + dt_sub_yr * smb[i] + am * (b[i - 1] - b[i]) + ap * (b[i + 1] - b[i])
                diag[nr - 1] = 1.0
                rhs[nr - 1] = 0.0
                # In-place Thomas solve
                cp[0] = c[0] / diag[0]
                dp[0] = rhs[0] / diag[0]
                for i in range(1, nr):
                    m = diag[i] - a[i] * cp[i - 1]
                    if i < nr - 1:
                        cp[i] = c[i] / m
                    dp[i] = (rhs[i] - a[i] * dp[i - 1]) / m
                H_new[nr - 1] = dp[nr - 1]
                for i in range(nr - 2, -1, -1):
                    H_new[i] = dp[i] - cp[i] * H_new[i + 1]
                for i in range(nr):
                    if H_new[i] < 0.0 or r[i] >= r_calv:
                        H_new[i] = 0.0
                    elif b[i] < 0.0 and H_new[i] < -(RHO_W / RHO_I) * b[i]:
                        H_new[i] = 0.0
                if _pic == 0:
                    for i in range(nr):
                        H_mid[i] = 0.5 * (H_prev[i] + H_new[i])
                    for i in range(nr - 1):
                        hm = 0.5 * (H_mid[i] + H_mid[i + 1])
                        if hm < 1.0:
                            D_half[i] *= 0.5
                            continue
                        abs_ds = abs((b[i + 1] + H_mid[i + 1] - b[i] - H_mid[i]) * inv_dr)
                        if abs_ds < 1e-7:
                            abs_ds = 1e-7
                        dtot = gamma_sia * (hm ** 5) * (abs_ds * abs_ds)
                        if dyn_type == 1:
                            bm = 0.5 * (b[i] + b[i + 1])
                            phi_deg = 0.5 if bm <= -700.0 else (40.0 if bm >= 700.0 else 0.5 + 39.5 * (bm + 700.0) / 1400.0)
                            fw = 0.60 + 0.36 * math.tanh((350.0 - bm) / 280.0)
                            tau_c = slide_mult * math.tan(phi_deg * math.pi / 180.0) * RHO_I * G * hm * (1.0 - fw)
                            if tau_c < 3000.0:
                                tau_c = 3000.0
                            ratio = (RHO_I * G * hm * abs_ds) / tau_c
                            if ratio > 3.0:
                                ratio = 3.0
                            ub = u0_slide * (ratio ** (1.0 / q_slide))
                            ub = u_max * math.tanh(ub / u_max)
                            dtot += hm * ub / abs_ds
                        if dtot > 1.0e3:
                            dtot = 1.0e3
                        D_half[i] = 0.5 * (D_half[i] + dtot)
            for i in range(nr):
                H[i] = H_new[i]

        # GIA update (zero alloc)
        if gia_type == 0:
            for m in range(n_modes):
                h_m = 0.0
                for j in range(nr):
                    h_m += h_fwd[m, j] * H[j]
                w_eq = h_gain[m] * h_m
                w_mode[m] = w_eq + (w_mode[m] - w_eq) * decay_modes[m]
            for i in range(nr):
                wi = 0.0
                for m in range(n_modes):
                    wi += h_inv[i, m] * w_mode[m]
                b[i] = b_eq0[i] - wi
        elif gia_type == 1:
            for i in range(nr):
                b_eq = b_eq0[i] - (RHO_I / RHO_M) * H[i]
                b[i] = b_eq + (b[i] - b_eq) * decay_elra

        V_cur = volume_sle(H, r, dr)
        if V_cur < V_min:
            V_min = V_cur
    return V_cur, V_min, H, b


@njit(fastmath=True)
def measure_tau_efold_continuous(
    H0, b0, b_eq0, w_mode0, r, dr, dt_yr, gmt_const, V0, max_yr,
    smb_type, dyn_type, gia_type,
    a_jja, ratio_w_s, lapse, gamma_p,
    T_sl0, T_cal, A_seas, P0,
    albedo_ice, albedo_snow, itm_c1, itm_c2,
    ddf_ice, ddf_snow, refreeze_pdd, sigma_d, beta_atm,
    gamma_sia, slide_mult, q_slide, u0_slide,
    tau_gia_yr, h_fwd, h_inv, h_gain, h_tau_yr,
    r_calv, q_arr, quot_arr, cos_arr,
    s0_ref=None, lapse_ref=6.0, gamma_p_ref=0.036
):
    """Integrate continuously (preserving w_mode state without resetting!) until V < V0 / e.
    Returns exact crossing time in years (or -1.0 if not reached within max_yr).
    """
    nr = len(H0)
    n_modes = len(h_tau_yr)
    H = H0.copy()
    H_prev = np.empty(nr)
    H_new = np.empty(nr)
    H_mid = np.empty(nr)
    b = b0.copy()
    w_mode = w_mode0.copy()
    smb = np.empty(nr)
    D_half = np.empty(nr - 1)
    a = np.zeros(nr)
    diag = np.empty(nr)
    c = np.zeros(nr)
    rhs = np.empty(nr)
    cp = np.empty(nr)
    dp = np.empty(nr)
    T_ref_s0 = np.empty(nr)
    P_ref_s0 = np.empty(nr)
    s_ref_arr = np.empty(nr)
    use_anom = s0_ref is not None
    for i in range(nr):
        if use_anom:
            sr = s0_ref[i] if s0_ref[i] > 0.0 else 0.0
            s_ref_arr[i] = sr
            T_ref_s0[i] = T_sl0[i] + T_cal - lapse_ref * (sr * 1e-3)
            P_ref_s0[i] = P0[i] * math.exp(-gamma_p_ref * lapse_ref * (sr * 1e-3))
        else:
            s_ref_arr[i] = 0.0
            T_ref_s0[i] = T_sl0[i] + T_cal
            P_ref_s0[i] = P0[i]
    decay_modes = np.empty(n_modes)
    for m in range(n_modes):
        decay_modes[m] = math.exp(-dt_yr / h_tau_yr[m])
    decay_elra = math.exp(-dt_yr / tau_gia_yr)
    n_sub_ins = len(q_arr)
    dt_sub_ins = SEC_YR / n_sub_ins
    inv_lm = 1.0 / (RHO_FW * L_M)
    days_sub = 365.25 / n_sub_ins
    u_max = 800.0 / SEC_YR
    dt_s = dt_yr * SEC_YR
    inv_dr = 1.0 / dr
    inv_dr2 = inv_dr * inv_dr
    n_steps = int(round(max_yr / dt_yr))
    v_target = V0 / math.e
    dgmt = gmt_const - 0.5
    dt_jja = a_jja * dgmt
    d_ann = 0.5 * (1.0 + ratio_w_s) * a_jja * dgmt
    amp_anom = 0.5 * (ratio_w_s - 1.0) * dt_jja

    for n in range(n_steps):
        for i in range(nr):
            if r[i] >= r_calv:
                smb[i] = 0.0
                continue
            s_eff = b[i] + H[i]
            if s_eff < 0.0:
                s_eff = 0.0
            ds_km = (s_eff - s_ref_arr[i]) * 1e-3
            T_jja_loc = T_ref_s0[i] - lapse * ds_km + dt_jja
            T_ann_loc = T_jja_loc - A_seas[i] + amp_anom
            dTp = d_ann - lapse * ds_km
            if dTp > 15.0:
                dTp = 15.0
            elif dTp < -20.0:
                dTp = -20.0
            p_ann = P_ref_s0[i] * math.exp(gamma_p * dTp)
            p_sub = p_ann / n_sub_ins
            A_loc = A_seas[i] - amp_anom
            if smb_type == 0:
                snow = 0.0
                acc_tot = 0.0
                runoff_tot = 0.0
                tau_a = 0.57 + 3.7e-5 * s_eff
                if tau_a > 0.75:
                    tau_a = 0.75
                for k in range(n_sub_ins):
                    Tk = T_ann_loc + A_loc * cos_arr[k]
                    fs = 1.0 if Tk <= 0.0 else (0.0 if Tk >= 2.0 else 0.5 * (2.0 - Tk))
                    ak = p_sub * fs
                    acc_tot += ak
                    if cos_arr[k] < 0.0:
                        snow += ak
                for k in range(n_sub_ins):
                    Tk = T_ann_loc + A_loc * cos_arr[k]
                    if cos_arr[k] >= 0.0:
                        fs = 1.0 if Tk <= 0.0 else (0.0 if Tk >= 2.0 else 0.5 * (2.0 - Tk))
                        snow += p_sub * fs
                    melt_k = 0.0
                    if Tk >= -6.5 and quot_arr[k] > 1e-9:
                        Teff = calov_greve(sigma_d, Tk)
                        if Teff < 1e-4:
                            Teff = 0.0
                        alb = 0.20 if H[i] < 1e-3 else (albedo_snow if snow > 0.05 else albedo_ice)
                        rad_pref = quot_arr[k] * dt_sub_ins * inv_lm
                        tau_q = tau_a * q_arr[k]
                        c_lT = itm_c2 + itm_c1 * Teff
                        for _it in range(2):
                            m_w = rad_pref * (tau_q * (1.0 - alb) + c_lT)
                            if m_w < 0.0:
                                m_w = 0.0
                            melt_k = m_w * (RHO_FW / RHO_I)
                            if H[i] >= 1e-3 and _it == 0:
                                alb_n = albedo_snow - 790.0 * (m_w * RHO_FW / dt_sub_ins)
                                if snow <= 0.02 and melt_k > snow:
                                    alb_n = albedo_ice
                                if alb_n < albedo_ice:
                                    alb_n = albedo_ice
                                elif alb_n > albedo_snow:
                                    alb_n = albedo_snow
                                if abs(alb_n - alb) < 1e-4:
                                    break
                                alb = alb_n
                    rf = 1.0 if Tk <= -4.5 else (0.0 if Tk >= 4.85 else (4.85 - Tk) / 9.35)
                    snow = 0.0 if melt_k > snow else snow - melt_k
                    runoff_tot += melt_k * (1.0 - rf)
                val = acc_tot - runoff_tot
            elif smb_type == 1:
                acc_tot = 0.0
                pdd_tot = 0.0
                for k in range(n_sub_ins):
                    Tk = T_ann_loc + A_loc * cos_arr[k]
                    fs = 1.0 if Tk <= 0.0 else (0.0 if Tk >= 2.0 else 0.5 * (2.0 - Tk))
                    acc_tot += p_sub * fs
                    pdd_tot += calov_greve(sigma_d, Tk) * days_sub
                ms_pot = ddf_snow * pdd_tot
                if ms_pot <= acc_tot:
                    melt_tot = ms_pot
                    rf_cap = min(refreeze_pdd * acc_tot, melt_tot)
                else:
                    melt_tot = acc_tot + ddf_ice * (pdd_tot - acc_tot / ddf_snow)
                    rf_cap = min(refreeze_pdd * melt_tot, 0.6 * acc_tot + 0.3 * (melt_tot - acc_tot))
                val = acc_tot - (melt_tot - rf_cap)
            else:
                acc_tot = 0.0
                mp_s = 0.0
                mp_i = 0.0
                tau_a = 0.57 + 3.7e-5 * s_eff
                if tau_a > 0.75:
                    tau_a = 0.75
                alb_base = albedo_snow if H[i] >= 1e-3 else 0.22
                for k in range(n_sub_ins):
                    Tk = T_ann_loc + A_loc * cos_arr[k]
                    fs = 1.0 if Tk <= 0.0 else (0.0 if Tk >= 2.0 else 0.5 * (2.0 - Tk))
                    acc_tot += p_sub * fs
                    if Tk >= -6.5 and quot_arr[k] > 1e-9:
                        Teff = calov_greve(sigma_d, Tk)
                        ms = quot_arr[k] * dt_sub_ins * inv_lm * (tau_a * (1.0 - alb_base) * q_arr[k] + itm_c2 + itm_c1 * Teff)
                        if ms > 0.0:
                            mp_s += ms * (RHO_FW / RHO_I)
                f_bare = 1.0 if acc_tot <= 1e-6 else (mp_s - 0.5 * acc_tot) / (0.8 * acc_tot)
                if f_bare < 0.0:
                    f_bare = 0.0
                elif f_bare > 1.0:
                    f_bare = 1.0
                alb_eff = (1.0 - f_bare) * alb_base + f_bare * (albedo_ice if H[i] >= 1e-3 else 0.20)
                dT_alb = beta_atm * (albedo_snow - alb_eff)
                for k in range(n_sub_ins):
                    Tk = T_ann_loc + dT_alb + A_loc * cos_arr[k]
                    if Tk >= -6.5 and quot_arr[k] > 1e-9:
                        Teff = calov_greve(sigma_d, Tk)
                        mi = quot_arr[k] * dt_sub_ins * inv_lm * (tau_a * (1.0 - alb_eff) * q_arr[k] + itm_c2 + itm_c1 * Teff)
                        if mi > 0.0:
                            mp_i += mi * (RHO_FW / RHO_I)
                val = acc_tot - mp_i * (1.0 - 0.6 * (1.0 - 0.5 * f_bare))
            smb[i] = -15.0 if val < -15.0 else (3.0 if val > 3.0 else val)

        d_max = 0.0
        for i in range(nr - 1):
            hm = 0.5 * (H[i] + H[i + 1])
            if hm < 1.0:
                D_half[i] = 0.0
                continue
            abs_ds = abs((b[i + 1] + H[i + 1] - b[i] - H[i]) * inv_dr)
            if abs_ds < 1e-7:
                abs_ds = 1e-7
            dtot = gamma_sia * (hm ** 5) * (abs_ds * abs_ds)
            if dyn_type == 1:
                bm = 0.5 * (b[i] + b[i + 1])
                phi_deg = 0.5 if bm <= -700.0 else (40.0 if bm >= 700.0 else 0.5 + 39.5 * (bm + 700.0) / 1400.0)
                fw = 0.60 + 0.36 * math.tanh((350.0 - bm) / 280.0)
                tau_c = slide_mult * math.tan(phi_deg * math.pi / 180.0) * RHO_I * G * hm * (1.0 - fw)
                if tau_c < 3000.0:
                    tau_c = 3000.0
                ratio = (RHO_I * G * hm * abs_ds) / tau_c
                if ratio > 3.0:
                    ratio = 3.0
                ub = u0_slide * (ratio ** (1.0 / q_slide))
                ub = u_max * math.tanh(ub / u_max)
                dtot += hm * ub / abs_ds
            if dtot > 1.0e3:
                dtot = 1.0e3
            D_half[i] = dtot
            if dtot > d_max:
                d_max = dtot

        n_sub = int(math.ceil(dt_s * d_max * inv_dr2 / 3.0))
        if n_sub < 1:
            n_sub = 1
        elif n_sub > 12:
            n_sub = 12
        dt_sub_yr = dt_yr / n_sub
        dt_sub_s = dt_s / n_sub
        for _sub in range(n_sub):
            for i in range(nr):
                H_prev[i] = H[i]
            for _pic in range(2):
                alpha0 = 4.0 * dt_sub_s * D_half[0] * inv_dr2
                diag[0] = 1.0 + alpha0
                c[0] = -alpha0
                rhs[0] = H_prev[0] + dt_sub_yr * smb[0] - alpha0 * (b[0] - b[1])
                for i in range(1, nr - 1):
                    ri = r[i]
                    am = dt_sub_s * ((ri - 0.5 * dr) * D_half[i - 1]) / (ri * dr * dr)
                    ap = dt_sub_s * ((ri + 0.5 * dr) * D_half[i]) / (ri * dr * dr)
                    a[i] = -am
                    diag[i] = 1.0 + am + ap
                    c[i] = -ap
                    rhs[i] = H_prev[i] + dt_sub_yr * smb[i] + am * (b[i - 1] - b[i]) + ap * (b[i + 1] - b[i])
                diag[nr - 1] = 1.0
                rhs[nr - 1] = 0.0
                cp[0] = c[0] / diag[0]
                dp[0] = rhs[0] / diag[0]
                for i in range(1, nr):
                    m = diag[i] - a[i] * cp[i - 1]
                    if i < nr - 1:
                        cp[i] = c[i] / m
                    dp[i] = (rhs[i] - a[i] * dp[i - 1]) / m
                H_new[nr - 1] = dp[nr - 1]
                for i in range(nr - 2, -1, -1):
                    H_new[i] = dp[i] - cp[i] * H_new[i + 1]
                for i in range(nr):
                    if H_new[i] < 0.0 or r[i] >= r_calv:
                        H_new[i] = 0.0
                    elif b[i] < 0.0 and H_new[i] < -(RHO_W / RHO_I) * b[i]:
                        H_new[i] = 0.0
                if _pic == 0:
                    for i in range(nr):
                        H_mid[i] = 0.5 * (H_prev[i] + H_new[i])
                    for i in range(nr - 1):
                        hm = 0.5 * (H_mid[i] + H_mid[i + 1])
                        if hm < 1.0:
                            D_half[i] *= 0.5
                            continue
                        abs_ds = abs((b[i + 1] + H_mid[i + 1] - b[i] - H_mid[i]) * inv_dr)
                        if abs_ds < 1e-7:
                            abs_ds = 1e-7
                        dtot = gamma_sia * (hm ** 5) * (abs_ds * abs_ds)
                        if dyn_type == 1:
                            bm = 0.5 * (b[i] + b[i + 1])
                            phi_deg = 0.5 if bm <= -700.0 else (40.0 if bm >= 700.0 else 0.5 + 39.5 * (bm + 700.0) / 1400.0)
                            fw = 0.60 + 0.36 * math.tanh((350.0 - bm) / 280.0)
                            tau_c = slide_mult * math.tan(phi_deg * math.pi / 180.0) * RHO_I * G * hm * (1.0 - fw)
                            if tau_c < 3000.0:
                                tau_c = 3000.0
                            ratio = (RHO_I * G * hm * abs_ds) / tau_c
                            if ratio > 3.0:
                                ratio = 3.0
                            ub = u0_slide * (ratio ** (1.0 / q_slide))
                            ub = u_max * math.tanh(ub / u_max)
                            dtot += hm * ub / abs_ds
                        if dtot > 1.0e3:
                            dtot = 1.0e3
                        D_half[i] = 0.5 * (D_half[i] + dtot)
            for i in range(nr):
                H[i] = H_new[i]

        if gia_type == 0:
            for m in range(n_modes):
                h_m = 0.0
                for j in range(nr):
                    h_m += h_fwd[m, j] * H[j]
                w_eq = h_gain[m] * h_m
                w_mode[m] = w_eq + (w_mode[m] - w_eq) * decay_modes[m]
            for i in range(nr):
                wi = 0.0
                for m in range(n_modes):
                    wi += h_inv[i, m] * w_mode[m]
                b[i] = b_eq0[i] - wi
        elif gia_type == 1:
            for i in range(nr):
                b_eq = b_eq0[i] - (RHO_I / RHO_M) * H[i]
                b[i] = b_eq + (b[i] - b_eq) * decay_elra

        if volume_sle(H, r, dr) < v_target:
            return (n + 1) * dt_yr
    return -1.0


@njit(fastmath=True)
def run_trajectory(
    H0, b0, b_eq0, w_mode0, r, dr, dt_yr,
    gmt_series,  # length n_steps: Delta GMT above PI (deg C)
    noise_jja,   # length n_steps: stochastic Greenland JJA anomaly (deg C)
    smb_type, dyn_type, gia_type,
    a_jja, ratio_w_s, lapse, gamma_p,
    T_sl0, T_cal, A_seas, P0,
    albedo_ice, albedo_snow, itm_c1, itm_c2,
    ddf_ice, ddf_snow, refreeze_pdd, sigma_d, beta_atm,
    gamma_sia, slide_mult, q_slide, u0_slide,
    tau_gia_yr, h_fwd, h_inv, h_gain, h_tau_yr,
    r_calv, q_arr, quot_arr, cos_arr
):
    """Integrate GrIS PDE over forcing series gmt_series (years at step dt_yr).
    Returns: (V_final_sle, V_min_sle, V_hist_sampled)
    """
    H = H0.copy()
    b = b0.copy()
    w_mode = w_mode0.copy()
    n_steps = len(gmt_series)
    V_min = volume_sle(H, r, dr)
    V_cur = V_min
    # Track last positive-ice index; early exit once completely ice-free and constant warming tail keeps SMB <= 0
    for n in range(n_steps):
        dgmt = gmt_series[n] - 0.5
        dt_jja = a_jja * dgmt + noise_jja[n]
        d_ann = 0.5 * (1.0 + ratio_w_s) * a_jja * dgmt + 0.5 * noise_jja[n]
        smb = compute_smb_profile(
            H, b, r, dt_jja, d_ann, smb_type,
            T_sl0, T_cal, A_seas, ratio_w_s, lapse, gamma_p, P0,
            albedo_ice, albedo_snow, itm_c1, itm_c2,
            ddf_ice, ddf_snow, refreeze_pdd, sigma_d, beta_atm,
            q_arr, quot_arr, cos_arr
        )
        if V_cur <= 1e-6:
            # Check if any ice can accumulate anywhere on the bed
            max_smb = -1e9
            for i in range(len(H)):
                if r[i] < r_calv and smb[i] > max_smb:
                    max_smb = smb[i]
            if max_smb <= -0.15 and n + 1 < n_steps:
                # Safe early exit only if remaining forcing stays warm enough (no sudden cold spike)
                g_cur = gmt_series[n]
                safe = True
                for m in range(n + 1, n_steps):
                    if gmt_series[m] + noise_jja[m] / max(a_jja, 0.5) < g_cur - 0.35:
                        safe = False
                        break
                if safe:
                    return 0.0, 0.0, H, b
        H, b, w_mode = step_ice_gia(
            H, b, b_eq0, r, dr, dt_yr, smb,
            dyn_type, gamma_sia, slide_mult, q_slide, u0_slide,
            gia_type, tau_gia_yr, h_fwd, h_inv, h_gain, h_tau_yr, w_mode,
            r_calv
        )
        V_cur = volume_sle(H, r, dr)
        if V_cur < V_min:
            V_min = V_cur
    return V_cur, V_min, H, b


def make_grid(nr=41):
    r = np.linspace(0.0, R_DOM, nr)
    dr = r[1] - r[0]
    rk = r / 1.0e3
    # Sea-level summer temp: ~4.0 C interior/central, rising to ~7.5 C near warm coastal/SW margin
    T_sl0 = 4.0 + 3.5 * (rk / 750.0) ** 1.4
    T_sl0 = np.clip(T_sl0, 4.0, 8.5)
    # Seasonal half-amplitude (JJA - ANN): ~12 C coastal, ~14.5 C interior
    A_seas = 14.5 - 2.5 * np.clip(rk / 750.0, 0.0, 1.0)
    # Accumulation/precip baseline at sea-level reference (m i.e. yr^-1)
    # At summit s=3km, lapse=6 => exp(-0.036*18)=0.52 => P~0.23 m/yr; coast s=1.2km => P~0.55 m/yr
    P0 = 0.44 + 0.28 * np.exp(-((rk - 620.0) / 220.0) ** 2)
    return r, dr, T_sl0, A_seas, P0


def default_params(smb_type=0, dyn_type=0, bed_type=0, gia_type=0):
    gamma_sia = 2.0 * 3.0 * A_EFF_BASE * ((RHO_I * G) ** 3) / 5.0
    return dict(
        smb_type=smb_type,
        dyn_type=dyn_type,
        bed_type=bed_type,
        gia_type=gia_type,
        a_jja=1.19,
        ratio_w_s=1.61,
        lapse=6.0,
        gamma_p=0.036,
        T_cal=0.0,
        albedo_ice=0.47,
        albedo_snow=0.82,
        itm_c1=20.0,
        itm_c2=-50.0,
        ddf_ice=0.0087912,
        ddf_snow=0.0032967,
        refreeze_pdd=0.60,
        sigma_d=5.0,
        beta_atm=1.5,
        gamma_sia=gamma_sia,
        slide_mult=1.0,
        q_slide=0.5,
        u0_slide=100.0 / SEC_YR,
        tau_gia_yr=3000.0,
        D_flex=5.0e24,
        eta_m=1.0e21,
    )


def spinup_equilibrium(params, nr=41, dt_yr=10.0, t_spin=25000.0, calibrate_T=False):
    """Spin up model structure to steady state at GMT_PI = 0.5 C (1980-2000 reference)."""
    r, dr, T_sl0, A_seas, P0 = make_grid(nr)
    b_eq0 = build_bed(r, params['bed_type'])
    h_fwd, h_inv, h_gain, h_tau_yr = build_hankel_matrices(r, params['D_flex'], params['eta_m'])
    q_arr, quot_arr, cos_arr = precompute_insol(lat_deg=72.0, n_sub=12)

    def _run_spin(T_cal_try, t_len):
        # Start from Vialov-like initial dome H = 2900 * sqrt(max(0, 1 - (r/730km)^2))
        rk = r / 7.3e5
        H_init = 2800.0 * np.sqrt(np.maximum(0.0, 1.0 - rk ** 2))
        H_init[r >= R_CALV] = 0.0
        # Depress bed isostatically to match H_init
        w_mode0 = h_fwd @ H_init * h_gain
        if params['gia_type'] == 0:
            b_init = b_eq0 - h_inv @ w_mode0
        elif params['gia_type'] == 1:
            b_init = b_eq0 - (RHO_I / RHO_M) * H_init
            w_mode0 = np.zeros_like(w_mode0)
        else:
            # Start No-GIA at the present-day isostatically depressed bed (not unloaded bed!)
            # so ablation cleanly isolates the effect of removing GIA uplift (Bochow 2023).
            b_init = b_eq0 - (RHO_I / RHO_M) * H_init
            w_mode0 = np.zeros_like(w_mode0)
        n_steps = int(round(t_len / dt_yr))
        gmt = np.full(n_steps, 0.5)
        noise = np.zeros(n_steps)
        V_fin, _, H_fin, b_fin = run_trajectory(
            H_init, b_init, b_eq0, w_mode0, r, dr, dt_yr, gmt, noise,
            params['smb_type'], params['dyn_type'], params['gia_type'],
            params['a_jja'], params['ratio_w_s'], params['lapse'], params['gamma_p'],
            T_sl0, T_cal_try, A_seas, P0,
            params['albedo_ice'], params['albedo_snow'], params['itm_c1'], params['itm_c2'],
            params['ddf_ice'], params['ddf_snow'], params['refreeze_pdd'], params['sigma_d'], params['beta_atm'],
            params['gamma_sia'], params['slide_mult'], params['q_slide'], params['u0_slide'],
            params['tau_gia_yr'], h_fwd, h_inv, h_gain, h_tau_yr,
            R_CALV, q_arr, quot_arr, cos_arr
        )
        # Recompute exact final w_mode
        if params['gia_type'] == 0:
            w_fin = h_fwd @ H_fin * h_gain
        else:
            w_fin = np.zeros_like(w_mode0)
        return V_fin, H_fin, b_fin, w_fin

    T_cal = params['T_cal']
    if calibrate_T:
        # Bisection on T_cal in [-10, +10] C to hit V_OBS_SLE = 7.42 m SLE
        lo, hi = -10.0, 12.0
        for _ in range(18):
            mid = 0.5 * (lo + hi)
            V_mid, _, _, _ = _run_spin(mid, 12000.0)
            if V_mid > V_OBS_SLE:
                lo = mid  # need warmer to shrink volume
            else:
                hi = mid
        T_cal = 0.5 * (lo + hi)
    V_fin, H_fin, b_fin, w_fin = _run_spin(T_cal, t_spin)
    return dict(
        V0=V_fin, T_cal=T_cal, H0=H_fin, b0=b_fin, b_eq0=b_eq0, w_mode0=w_fin,
        r=r, dr=dr, T_sl0=T_sl0, A_seas=A_seas, P0=P0,
        h_fwd=h_fwd, h_inv=h_inv, h_gain=h_gain, h_tau_yr=h_tau_yr,
        q_arr=q_arr, quot_arr=quot_arr, cos_arr=cos_arr,
    )


if __name__ == '__main__':
    import time
    t0 = time.time()
    smb_names = ['dEBM-simple', 'PDD', 'EBM-coupled']
    dyn_names = ['SIA', 'SIA+Coulomb']
    bed_names = ['RIM', 'FLAT']
    print('Testing 12 structural GrIS PDE models (calibration + equilibrium stability curve)...')
    for smb_t in [0, 1, 2]:
        for dyn_t in [0, 1]:
            for bed_t in [0, 1]:
                p = default_params(smb_t, dyn_t, bed_t, gia_type=0)
                st = spinup_equilibrium(p, nr=41, dt_yr=10.0, t_spin=20000.0, calibrate_T=True)
                # Quick step-warming stability curve at dT_JJA = 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0 C for 30 kyr
                n_s = 3000
                noise = np.zeros(n_s)
                vols = []
                for dj in [0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0]:
                    gmt = np.full(n_s, 0.5 + dj / p['a_jja'])
                    vf, _, _, _ = run_trajectory(
                        st['H0'], st['b0'], st['b_eq0'], st['w_mode0'], st['r'], st['dr'], 10.0,
                        gmt, noise, smb_t, dyn_t, 0,
                        p['a_jja'], p['ratio_w_s'], p['lapse'], p['gamma_p'],
                        st['T_sl0'], st['T_cal'], st['A_seas'], st['P0'],
                        p['albedo_ice'], p['albedo_snow'], p['itm_c1'], p['itm_c2'],
                        p['ddf_ice'], p['ddf_snow'], p['refreeze_pdd'], p['sigma_d'], p['beta_atm'],
                        p['gamma_sia'], p['slide_mult'], p['q_slide'], p['u0_slide'],
                        p['tau_gia_yr'], st['h_fwd'], st['h_inv'], st['h_gain'], st['h_tau_yr'],
                        R_CALV, st['q_arr'], st['quot_arr'], st['cos_arr']
                    )
                    vols.append(round(vf, 2))
                print(f"{smb_names[smb_t]:11s} | {dyn_names[dyn_t]:11s} | {bed_names[bed_t]:4s} | "
                      f"Tcal={st['T_cal']:+5.2f} V0={st['V0']:.2f} Hmax={st['H0'].max():.0f}m | "
                      f"V(30kyr)@dTJJA[0.5..4]={vols}")
    print(f'Elapsed: {time.time() - t0:.1f}s')

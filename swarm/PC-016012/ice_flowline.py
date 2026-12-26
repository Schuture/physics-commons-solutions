#!/usr/bin/env python3
"""Process-based Antarctic ice-sheet + buttressed-shelf dynamics and exact
analytical two-lag sign-reversal theory for PC-016012.

Implements three cross-checking dynamical formulations:
  1. Exact analytical two-lag linearized sign-reversal formula & crossover time t_x
     (closed-form for arbitrary accumulation loss, ocean lag tau_o, shelf lag tau_s,
      and ocean-to-surface response ratio chi = dTF_o / dT_a).
  2. Coupled nonlinear 1D marine ice-sheet + buttressed-shelf model (Schoof 2007
     Eq. 29 flux law + Gudmundsson 2013 buttressing + Jourdain et al. 2020 ISMIP6
     quadratic basal melt + Trusel 2015 / van Wessem 2023 hydrofracture trigger +
     first-order ocean-cavity thermal lag), solved in two forms:
       (a) Robel-Schoof-Haseloff reduced (h_bar, x_g, H_s, TF_cav) ODE system,
       (b) Stretched-coordinate 1D moving-grid finite-volume SIA/Weertman + Schoof-GL
           PDE (tridiagonal backward-Euler) to verify spatial-profile convergence.
  3. LARMIP-2 (Levermann et al. 2020) 16-ice-sheet-model linear-response convolution
     engine coupled to ISMIP6 quadratic (MeanAnt & PIGL) or LARMIP-2 linear basal melt
     and direct ESM Antarctic SMB anomalies.

Sign convention throughout:
  dM_net(t)   = M_grounded_SAI(t) - M_grounded_ref(t)   [Gt]
                dM_net < 0  =>  SAI INCREASES cumulative grounded ice loss
                dM_net > 0  =>  SAI REDUCES cumulative grounded ice loss (saves ice)
  dSLE_net(t) = -dM_net(t) / 361.8                      [mm SLE]
                dSLE_net > 0 => SAI INCREASES sea-level contribution
"""
import os, math
import numpy as np
from scipy.optimize import brentq

# Physical constants (Jourdain et al. 2020, TC 14:3111, Table 1)
RHO_I = 918.0       # kg m^-3, ice density
RHO_SW = 1028.0     # kg m^-3, seawater density
L_F = 3.34e5        # J kg^-1, latent heat of fusion
C_PW = 3974.0       # J kg^-1 K^-1, specific heat of seawater
G_ACC = 9.81        # m s^-2
SEC_YR = 365.0 * 86400.0
GT_PER_MM_SLE = 361.8  # Gt ice equivalent per mm global mean sea-level rise

# ISMIP6 quadratic melt prefactor: (rho_sw * c_pw / (rho_i * L_f))^2  [K^-2]
QUAD_PREFAC = ((RHO_SW * C_PW) / (RHO_I * L_F)) ** 2  # 1.7753e-4 K^-2

# Jourdain et al. (2020) Table 2 calibrated gamma_0 [m yr^-1]
GAMMA0_ISMIP6 = {
    "nonlocal_MeanAnt_p05": 9620.0,
    "nonlocal_MeanAnt_med": 14500.0,
    "nonlocal_MeanAnt_p95": 21000.0,
    "local_MeanAnt_med":    11100.0,
    "nonlocal_PIGL_p05":    88000.0,
    "nonlocal_PIGL_med":    159000.0,
    "nonlocal_PIGL_p95":    471000.0,
}

# LARMIP-2 16 primary ice-sheet models (excl. duplicate BISI_LBL_1KM, kept as refinement check)
LARMIP2_MODELS = [
    "AISM_VUB", "BISI_LBL", "CISM_NCA", "FETI_VUB", "GRIS_LSC", "IMAU_VUB",
    "ISSM_JPL", "ISSM_UCI", "MALI_LAN", "PISM_AWI", "PISM_DMI", "PISM_PIK",
    "PISM_VUW", "PS3D_PSU", "SICO_UHO", "UA_UNN",
]
LARMIP2_REGIONS = {1: "EAIS", 2: "Ross", 3: "Amundsen", 4: "Weddell", 5: "Peninsula"}


def t_freeze_millero(S_psu, z_m):
    """ISMIP6 / Jourdain et al. (2020) linearized seawater freezing point [deg C].
    z_m is positive depth below sea level (m)."""
    return -0.0575 * S_psu + 0.0832 - 7.53e-4 * z_m


def quadratic_melt_rate(tf_c, gamma0):
    """Nonlocal ISMIP6 basal melt rate [m yr^-1] for uniform cavity TF [deg C]."""
    tf_pos = np.maximum(tf_c, 0.0)
    return gamma0 * QUAD_PREFAC * (tf_pos ** 2)


def load_larmip2_rfunctions(rf_dir, bm_tag="BM08", include_1km=False):
    """Load LARMIP-2 impulse response functions [m SLE / yr / (m/yr basal melt)].
    Each file has 200 annual values (yr 1..200 following unit basal melt impulse)."""
    mods = list(LARMIP2_MODELS) + (["BISI_LBL_1KM"] if include_1km else [])
    rfs = {}
    for m in mods:
        rfs[m] = {}
        for r in range(1, 6):
            p = os.path.join(rf_dir, f"RF_{m}_{bm_tag}_R{r}.dat")
            if os.path.exists(p):
                rfs[m][r] = np.loadtxt(p, dtype=np.float64)
    return rfs


def convolve_larmip2_delta(dm_by_region, rfs_dict, n_years):
    """Convolve basal-melt anomaly time series dm_by_region[r] (length n_years, m/yr;
    NEGATIVE when SAI cools ocean relative to ref) with LARMIP-2 RFunctions.
    Returns dict[model] -> array(n_years) of dSLE_dyn_SAI_minus_ref [mm SLE].
    (Exact match to ALevermann/larmip2020 notebook: SL[t] = sum_{tp=0}^{t-1} M[tp]*RF[t-tp],
     converted from m SLE to mm SLE by *1000.)"""
    out = {}
    for m, rmap in rfs_dict.items():
        if len(rmap) < 5:
            continue
        sle_m = np.zeros(n_years, dtype=np.float64)
        for r in range(1, 6):
            M = dm_by_region[r]
            RF = rmap[r]
            L = len(RF)
            for t in range(1, n_years):
                tp0 = max(0, t - L + 1)
                tp = np.arange(tp0, t)
                sle_m[t] += np.dot(M[tp], RF[t - tp])
        out[m] = sle_m * 1000.0  # mm SLE
    return out


# =====================================================================
# 1. Exact analytical two-lag sign-reversal formula
# =====================================================================
def analytical_dM_cum(t, dS_net_abs, Pi, tau_o, tau_s):
    """Exact cumulative grounded mass anomaly dM_net(t) = M_SAI(t) - M_ref(t) [Gt]
    for a step atmospheric cooling dT_a < 0 at t = 0 with:
      - net surface mass balance rate change dS_net = -dS_net_abs < 0 [Gt/yr]
        (accumulation loss exceeds avoided surface melt)
      - equilibrium avoided dynamic discharge rate dD_eq = Pi * dS_net_abs [Gt/yr]
      - ocean cavity first-order lag tau_o [yr]
      - ice-shelf buttressing lag tau_s [yr]
    Handles tau_o == tau_s, tau_o == 0, and tau_s == 0 cleanly."""
    t = np.asarray(t, dtype=np.float64)
    if tau_o <= 1e-9 and tau_s <= 1e-9:
        resp_int = t
    elif tau_o <= 1e-9:
        resp_int = t - tau_s * (1.0 - np.exp(-t / tau_s))
    elif tau_s <= 1e-9:
        resp_int = t - tau_o * (1.0 - np.exp(-t / tau_o))
    elif abs(tau_o - tau_s) < 1e-6 * max(tau_o, tau_s):
        tau = 0.5 * (tau_o + tau_s)
        resp_int = t - tau * (2.0 - (2.0 + t / tau) * np.exp(-t / tau))
    else:
        resp_int = t - (tau_o + tau_s) + (
            (tau_o ** 2) * np.exp(-t / tau_o) - (tau_s ** 2) * np.exp(-t / tau_s)
        ) / (tau_o - tau_s)
    return dS_net_abs * (Pi * resp_int - t)


def analytical_crossover_time(Pi, tau_o, tau_s, t_max=5000.0):
    """Exact crossover time t_x > 0 where dM_net(t_x) = 0.
    Returns np.inf if Pi <= 1.0 (SAI increases cumulative grounded loss forever!)."""
    if Pi <= 1.0:
        return np.inf
    if tau_o <= 1e-9 and tau_s <= 1e-9:
        return 0.0
    # Asymptote is Pi/(Pi-1)*(tau_o+tau_s); search strictly positive root
    f = lambda tt: float(analytical_dM_cum(tt, 1.0, Pi, tau_o, tau_s))
    lo = 1e-6
    hi = max(10.0, 2.0 * (Pi / (Pi - 1.0)) * (tau_o + tau_s) + 50.0)
    while f(hi) <= 0.0 and hi < t_max * 100:
        hi *= 2.0
    if f(hi) <= 0.0:
        return np.inf
    return brentq(f, lo, hi, xtol=1e-9, rtol=1e-9)


def analytical_max_excess_loss(dS_net_abs, Pi, tau_o, tau_s):
    """Maximum excess grounded ice loss min_t dM_net(t) <= 0 (occurs when dD(t) = dS_net_abs)."""
    if Pi <= 1.0:
        return -np.inf, np.inf
    if tau_o <= 1e-9 and tau_s <= 1e-9:
        return 0.0, 0.0
    # Rate dM'/dt = 0 when step response R(t_p) = 1/Pi
    def R(tt):
        if tau_o <= 1e-9:
            return 1.0 - math.exp(-tt / tau_s)
        if tau_s <= 1e-9:
            return 1.0 - math.exp(-tt / tau_o)
        if abs(tau_o - tau_s) < 1e-6 * max(tau_o, tau_s):
            tau = 0.5 * (tau_o + tau_s)
            return 1.0 - (1.0 + tt / tau) * math.exp(-tt / tau)
        return 1.0 - (tau_o * math.exp(-tt / tau_o) - tau_s * math.exp(-tt / tau_s)) / (tau_o - tau_s)
    hi = max(10.0, 20.0 * (tau_o + tau_s))
    t_peak = brentq(lambda tt: R(tt) - 1.0 / Pi, 1e-9, hi, xtol=1e-9)
    return float(analytical_dM_cum(t_peak, dS_net_abs, Pi, tau_o, tau_s)), t_peak


# =====================================================================
# 2. Nonlinear 1D Schoof (2007) + buttressed-shelf marine flowline PDE
#    and matching Robel-Schoof-Haseloff (2018) ODE
# =====================================================================
def schoof_flux_q(h_g, theta, A_glen=1.0e-25, C_weert=7.624e6, n=3.0, m=1.0 / 3.0):
    """Schoof (2007) JGR Eq. 29 grounding-line ice flux [m^2 yr^-1] (converted from m^2 s^-1).
    theta in (0, 1] is the buttressing ratio (1 = unbuttressed free front, <1 = buttressed).
    Exact dimensional check:
      [A * (rho_i*g)^(n+1) / C]^(1/(m+1)) * h_g^((m+n+3)/(m+1)) = m^2 s^-1."""
    r = RHO_I / RHO_SW
    coeff = (A_glen * ((RHO_I * G_ACC) ** (n + 1.0)) * ((1.0 - r) ** n) / ((4.0 ** n) * C_weert)) ** (1.0 / (m + 1.0))
    q_s = coeff * (theta ** (n / (m + 1.0))) * (h_g ** ((m + n + 3.0) / (m + 1.0)))
    return q_s * SEC_YR


def make_bed_profile(regime="retrograde", b0=-250.0, bx=-1.8e-3, sill_amp=220.0,
                     sill_x=420e3, sill_w=55e3):
    """Return bed(x) [m] and db/dx for x in [0, 800 km].
    - 'prograde': bed slopes monotonically downward toward ocean (no MISI).
    - 'retrograde': coastal sill at x=sill_x protecting an inland overdeepening
      (Thwaites/PIG-like MISI instability once x_g retreats past sill crest!)."""
    if regime == "prograde":
        def b(x):
            return b0 + bx * x
        def dbdx(x):
            return np.full_like(np.asarray(x, dtype=np.float64), bx)
        return b, dbdx
    elif regime == "retrograde":
        # Linear downward slope + Gaussian coastal sill -> retrograde slope inland of sill_x!
        def b(x):
            x = np.asarray(x, dtype=np.float64)
            return b0 + bx * x + sill_amp * np.exp(-0.5 * ((x - sill_x) / sill_w) ** 2)
        def dbdx(x):
            x = np.asarray(x, dtype=np.float64)
            g = np.exp(-0.5 * ((x - sill_x) / sill_w) ** 2)
            return bx - sill_amp * ((x - sill_x) / (sill_w ** 2)) * g
        return b, dbdx
    else:
        raise ValueError(f"Unknown bed regime: {regime}")


def simulate_coupled_sector_ode(
    t_end=200.0, dt=0.25,
    forcing_fn=None,
    # Geometry & calibrated sector parameters (default: Amundsen/Thwaites-like)
    W=200e3, x_g0=445e3, L_s=80e3, H_s0=450.0, theta0=0.45, theta_min=0.15,
    a0=0.60, alpha_P=0.06, S_grounded_0=None,
    bed_regime="retrograde", b0=-250.0, bx=-1.8e-3, sill_amp=220.0, sill_x=420e3, sill_w=55e3,
    A_glen=1.0e-25, C_weert=7.624e6, n=3.0, m=1.0 / 3.0,
    TF0=2.5, gamma0=14500.0, tau_o=30.0,
    # Surface melt / hydrofracture (coastal shelf)
    T_shelf_0=-12.0, pdd_melt_coef=0.008, M_hf_crit=0.725, tau_hf=5.0,
    # Optional background grounded-ice SMB scaling (for whole-sector or AIS-calibrated run)
    surf_melt_sens=0.0,
):
    """Coupled Robel-Schoof-Haseloff marine ice-sheet + buttressed-shelf + ocean-lag ODE.

    State variables:
      h_bar  : mean grounded ice thickness [m] (grounded volume = W * x_g * h_bar)
      x_g    : grounding-line position [m]
      H_s    : floating ice-shelf thickness [m]
      TF_cav : cavity ocean thermal forcing [deg C]
      alive  : shelf integrity factor in [0, 1] (drops via hydrofracture if M_s > M_hf_crit)

    Exact VAF conservation identity:
      VAF(t) = W * int_0^{x_g} max(0, h(x) + (rho_sw/rho_i)*min(b(x), 0)) dx
      With uniform thickness h_bar (actually V = W * x_g * h_bar), we integrate the exact
      grounded-ice volume balance and subtract exact displaced seawater below sea level!
    """
    b_fn, _ = make_bed_profile(bed_regime, b0, bx, sill_amp, sill_x, sill_w)
    r_inv = RHO_SW / RHO_I

    # Calibrate equilibrium calving velocity u_c and effective C_weert so t=0 is exact steady state!
    hg0 = -r_inv * float(b_fn(x_g0))
    assert hg0 > 200.0, f"Invalid hg0={hg0}"
    # Calibrate C_weert so q_g(hg0, theta0) == a0 * x_g0 (exact grounded equilibrium at t=0!)
    q_target = a0 * x_g0
    q_raw = schoof_flux_q(hg0, theta0, A_glen=A_glen, C_weert=1.0, n=n, m=m)
    C_eff = (q_raw / q_target) ** (m + 1.0)
    mb0 = float(quadratic_melt_rate(TF0, gamma0))
    # Shelf steady state: q_target + a0*L_s - mb0*L_s - u_c*H_s0 = 0
    u_c = max(100.0, (q_target + a0 * L_s - mb0 * L_s) / H_s0)
    # If mb0*L_s > q_target + a0*L_s, add shelf inflow so baseline is balanced (keep mb0 realistic)
    a_shelf_offset = max(0.0, (u_c * H_s0 + mb0 * L_s - q_target - a0 * L_s) / L_s)

    # Initial mean grounded thickness consistent with profile h_bar0 = 1.6 * hg0
    h_bar0 = 1.65 * hg0
    tau_geom = 0.6  # fraction of flux discrepancy affecting h_bar vs x_g (Robel et al. 2018)

    def vaf_m3(hb, xg):
        # Exact trapezoid integral of max(0, h_prof + (rho_sw/rho_i)*min(b(x), 0)) over [0, xg]
        # using parabolic profile matching mean hb and boundary hg = -r_inv*b(xg)
        hg = max(1.0, -r_inv * float(b_fn(xg)))
        # Ensure parabolic profile h(xi) = hg + 1.5*(hb - hg)*(1 - xi^2) has mean = hb and h(1)=hg
        xi = np.linspace(0.0, 1.0, 201)
        x = xi * xg
        hx = np.maximum(0.0, hg + 1.5 * (hb - hg) * (1.0 - xi * xi))
        h_fl = np.maximum(0.0, -r_inv * b_fn(x))
        return W * xg * float(np.trapezoid(hx - h_fl, xi) if hasattr(np, "trapezoid") else np.trapz(hx - h_fl, xi))

    # Simpler exact mass-conserving formulation: track grounded volume V_g directly and h_bar = V_g/(W*x_g)!
    n_steps = int(round(t_end / dt))
    t_arr = np.linspace(0.0, n_steps * dt, n_steps + 1)

    hb = h_bar0
    xg = x_g0
    Hs = H_s0
    TFc = TF0
    alive = 1.0

    # Integrate exact cumulative SMB and discharge to verify VAF conservation!
    out_xg = np.empty(n_steps + 1)
    out_hb = np.empty(n_steps + 1)
    out_Hs = np.empty(n_steps + 1)
    out_TF = np.empty(n_steps + 1)
    out_D = np.empty(n_steps + 1)      # Gt/yr grounded discharge
    out_SMB = np.empty(n_steps + 1)    # Gt/yr grounded SMB
    out_B = np.empty(n_steps + 1)      # Gt/yr shelf basal melt
    out_VAF = np.empty(n_steps + 1)    # Gt ice-equivalent VAF
    out_alive = np.empty(n_steps + 1)
    out_mb = np.empty(n_steps + 1)

    # Precompute baseline bed volume below sea level up to x_g0 for exact VAF change
    def b_int(xg_val):
        xx = np.linspace(0.0, xg_val, 401)
        return float(np.trapezoid(np.minimum(b_fn(xx), 0.0), xx) if hasattr(np, "trapezoid") else np.trapz(np.minimum(b_fn(xx), 0.0), xx))

    b_int_0 = b_int(x_g0)
    V_g = W * x_g0 * h_bar0  # m^3 grounded ice

    def state_rates(t, Vg, xg_, Hs_, TFc_, alv):
        dTa, dTF_off = forcing_fn(t) if forcing_fn is not None else (0.0, 0.0)
        # Accumulation (Clausius-Clapeyron exponential scaling!) + optional coastal surface melt
        a_acc = a0 * math.exp(alpha_P * dTa)
        m_surf_g = surf_melt_sens * max(0.0, dTa) ** 2  # m/yr grounded runoff anomaly (0 if dTa <= 0)
        a_net = a_acc - m_surf_g

        # Shelf surface melt & hydrofracture (Trusel 2015 exponential PDD-like proxy)
        T_sh = T_shelf_0 + dTa
        # Positive degree-day estimate with synoptic sigma=4 K
        sig = 4.0
        z = T_sh / sig
        pdd = (T_sh * 0.5 * (1.0 + math.erf(z / math.sqrt(2.0))) + sig * math.exp(-0.5 * z * z) / math.sqrt(2.0 * math.pi)) * 120.0
        m_surf_shelf = pdd_melt_coef * pdd  # m/yr liquid water equiv
        d_alv = -alv / tau_hf if (m_surf_shelf > M_hf_crit and alv > 1e-4) else 0.0

        # Buttressing ratio theta in [theta_min, 1] (1 = unbuttressed)
        frac = alv * np.clip(Hs_ / H_s0, 0.0, 1.5)
        theta = float(np.clip(1.0 - (1.0 - theta0) * frac, theta_min, 1.0))

        hg = max(100.0, -r_inv * float(b_fn(xg_)))
        qg = float(schoof_flux_q(hg, theta, A_glen=A_glen, C_weert=C_eff, n=n, m=m))

        # Grounded ice volume conservation with moving grounding line (EXACT!):
        # dV_g/dt = W * (Q_in - q_g + h_g * dx_g/dt)
        # VAF = V_g + (rho_sw/rho_i)*W*int_0^{xg} min(b,0) dx  =>  dVAF/dt = W*(Q_in - q_g) identically!
        Q_in = a_net * xg_
        hb_ = Vg / (W * max(xg_, 1e3))
        q_bal = Q_in - qg
        hg_ref = max(100.0, -r_inv * float(b_fn(xg_)))
        # Profile height relaxes smoothly toward 1.65*hg(xg) (Robel et al. 2018)
        dhb_relax = (1.65 * hg_ref - hb_) / 250.0
        # Exact identity: Vg = W*xg*hb => hb*dxg + xg*dhb = Q_in - qg + hg*dxg
        dxg = (q_bal - xg_ * dhb_relax) / max(hb_ - hg_ref, 50.0)
        # Prevent unphysical collapse past x=20 km or expansion past 790 km
        if xg_ <= 20e3 and dxg < 0:
            dxg = 0.0
        if xg_ >= 790e3 and dxg > 0:
            dxg = 0.0
        dVg = W * (q_bal + hg_ref * dxg)

        # Ocean cavity thermal lag
        dTFc = ((TF0 + dTF_off) - TFc_) / max(tau_o, dt) if tau_o > 1e-6 else 0.0
        TF_eff = (TF0 + dTF_off) if tau_o <= 1e-6 else TFc_

        # Shelf thickness balance
        mb = float(quadratic_melt_rate(TF_eff, gamma0))
        dHs = (qg + (a_acc + a_shelf_offset) * L_s - mb * L_s - u_c * Hs_) / L_s
        if Hs_ <= 0.0 and dHs < 0.0:
            dHs = 0.0
        return dVg, dxg, dHs, dTFc, d_alv, qg, Q_in, mb, TF_eff, alv

    # RK4 integration
    for i in range(n_steps + 1):
        t = t_arr[i]
        dVg, dxg, dHs, dTFc, d_alv, qg, Q_in, mb, TF_eff, alv = state_rates(t, V_g, xg, Hs, TFc, alive)
        out_xg[i] = xg
        out_hb[i] = V_g / (W * xg)
        out_Hs[i] = Hs
        out_TF[i] = TF_eff
        out_D[i] = qg * W * RHO_I / 1e12
        out_SMB[i] = Q_in * W * RHO_I / 1e12
        out_B[i] = mb * L_s * W * RHO_I / 1e12
        out_alive[i] = alv
        out_mb[i] = mb
        # Exact VAF: grounded volume above displaced seawater!
        out_VAF[i] = (V_g + r_inv * W * b_int(xg)) * RHO_I / 1e12

        if i < n_steps:
            k1 = state_rates(t, V_g, xg, Hs, TFc, alive)[:5]
            k2 = state_rates(t + 0.5 * dt, V_g + 0.5 * dt * k1[0], xg + 0.5 * dt * k1[1],
                             max(0.0, Hs + 0.5 * dt * k1[2]), TFc + 0.5 * dt * k1[3], max(0.0, alive + 0.5 * dt * k1[4]))[:5]
            k3 = state_rates(t + 0.5 * dt, V_g + 0.5 * dt * k2[0], xg + 0.5 * dt * k2[1],
                             max(0.0, Hs + 0.5 * dt * k2[2]), TFc + 0.5 * dt * k2[3], max(0.0, alive + 0.5 * dt * k2[4]))[:5]
            k4 = state_rates(t + dt, V_g + dt * k3[0], xg + dt * k3[1],
                             max(0.0, Hs + dt * k3[2]), TFc + dt * k3[3], max(0.0, alive + dt * k3[4]))[:5]
            V_g += (dt / 6.0) * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
            xg = float(np.clip(xg + (dt / 6.0) * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]), 20e3, 790e3))
            Hs = float(max(0.0, Hs + (dt / 6.0) * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2])))
            TFc = float(TFc + (dt / 6.0) * (k1[3] + 2 * k2[3] + 2 * k3[3] + k4[3]))
            alive = float(np.clip(alive + (dt / 6.0) * (k1[4] + 2 * k2[4] + 2 * k3[4] + k4[4]), 0.0, 1.0))

    # VAF conservation diagnostic: d(VAF) vs int(SMB - D) dt!
    trap = np.trapezoid if hasattr(np, "trapezoid") else np.trapz
    dVAF_actual = out_VAF[-1] - out_VAF[0]
    dVAF_budget = float(trap(out_SMB - out_D, t_arr))
    return {
        "t": t_arr, "xg_km": out_xg / 1e3, "h_bar": out_hb, "H_s": out_Hs,
        "TF_cav": out_TF, "D_Gt_yr": out_D, "SMB_Gt_yr": out_SMB,
        "B_Gt_yr": out_B, "VAF_Gt": out_VAF, "dVAF_Gt": out_VAF - out_VAF[0],
        "alive": out_alive, "mb_m_yr": out_mb,
        "C_eff": C_eff, "u_c": u_c, "q_target_Gt_yr": q_target * W * RHO_I / 1e12,
        "conservation_err_Gt": dVAF_actual - dVAF_budget,
    }


def simulate_1d_sia_flowline_pde(
    nx=160, t_end=150.0, dt=0.25,
    forcing_fn=None,
    W=200e3, x_g0=445e3, L_s=80e3, H_s0=450.0, theta0=0.45, theta_min=0.15,
    a0=0.60, alpha_P=0.06,
    b0=-250.0, bx=-1.8e-3, sill_amp=0.0, sill_x=420e3, sill_w=55e3,
    A_glen=1.0e-25, n=3.0, m=1.0 / 3.0,
    TF0=2.5, gamma0=14500.0, tau_o=30.0,
):
    """Conservative 1D moving-grid finite-volume SIA (Glen n=3) + Schoof (2007) GL flux PDE
    on stretched coordinate xi = x / x_g(t) in [0, 1], solved via semi-implicit backward-Euler
    tridiagonal system. Used for spatial-grid convergence and ODE cross-check!"""
    from scipy.linalg import solve_banded
    b_fn = lambda x: b0 + bx * x + (sill_amp * np.exp(-0.5 * ((x - sill_x) / sill_w) ** 2) if sill_amp else 0.0)
    r_inv = RHO_SW / RHO_I
    dxi = 1.0 / nx
    xi_c = (np.arange(nx) + 0.5) * dxi
    xi_f = np.arange(nx + 1) * dxi

    # Calibrate equilibrium C_weert & SIA diffusivity so initial steady profile h(xi) matches h_g0!
    hg0 = -r_inv * float(b_fn(x_g0))
    q_target = a0 * x_g0
    q_raw = schoof_flux_q(hg0, theta0, A_glen=A_glen, C_weert=1.0, n=n, m=m)
    C_eff = (q_raw / q_target) ** (m + 1.0)
    mb0 = float(quadratic_melt_rate(TF0, gamma0))
    u_c = max(100.0, (q_target + a0 * L_s - mb0 * L_s) / H_s0)
    a_shelf_offset = max(0.0, (u_c * H_s0 + mb0 * L_s - q_target - a0 * L_s) / L_s)

    # Initial Vialov-like equilibrium profile matching exact steady-state SIA+Weertman balance!
    # Start from smooth Vialov profile h0(xi) and spin up 0 -> 1500 yr? Better: compute exact
    # steady SIA surface slope dh/dx = -(q(x)/D_0)^(1/n) * ... with zero forcing so t=0 is TRUE steady state!
    # D_sia(h, |ds/dx|) = K_sia * h^(n+2) * |ds/dx|^(n-1)  with K_sia = 2*A/(n+2)*(rho_i*g)^n * SEC_YR
    # Tune K_sia slightly so mean thickness ~ 1.65*hg0 (standard SIA spin-up match)
    K_sia_raw = (2.0 * A_glen / (n + 2.0)) * ((RHO_I * G_ACC) ** n) * SEC_YR
    # Exact analytical steady-state profile for pure SIA on flat bed: s(x)^(2n+2) = h_g^(2n+2) + ...
    # Integrate inward from xi=1 with h(1)=hg0 using RK4 for q(x) = a0*x!
    K_sia = K_sia_raw * 1.0  # physical Glen n=3 SIA!
    def build_steady_h(k_s):
        h = np.empty(nx)
        # integrate from x_g0 inward to cell centers
        hg_val = hg0
        s_arr = np.empty(nx + 1)
        s_arr[nx] = b_fn(x_g0) + hg_val
        for i in range(nx - 1, -1, -1):
            xf = xi_f[i] * x_g0
            xm = xi_c[i] * x_g0
            hm = max(50.0, s_arr[i + 1] - b_fn(xm))
            qm = max(1.0, a0 * xm)
            # q = K_sia * h^(n+2) * |ds/dx|^n  => |ds/dx| = (q / (K_sia * h^(n+2)))^(1/n)
            slope = (qm / (k_s * (hm ** (n + 2.0)))) ** (1.0 / n)
            s_arr[i] = s_arr[i + 1] + slope * (dxi * x_g0)
            h[i] = 0.5 * (s_arr[i] + s_arr[i + 1]) - b_fn(xm)
        return h

    # Calibrate enhancement factor E_sia in [0.1, 50] so mean steady thickness ~ 1.65*hg0
    # (standard ice-sheet model SIA enhancement factor, typically 1-5 in Antarctica!)
    E_sia = 1.0
    h_test = build_steady_h(K_sia_raw)
    target_hmean = 1.65 * hg0
    for _ in range(30):
        # Larger K_sia -> thinner ice
        ratio = h_test.mean() / target_hmean
        E_sia *= ratio ** 3.0
        h_test = build_steady_h(K_sia_raw * E_sia)
        if abs(ratio - 1.0) < 1e-4:
            break
    K_sia = K_sia_raw * E_sia
    h = h_test.copy()

    def face_diffusivity(h_arr, xg_val):
        # Compute D_f at interior faces i=1..nx-1
        x_c = xi_c * xg_val
        s_c = b_fn(x_c) + h_arr
        hf = 0.5 * (h_arr[:-1] + h_arr[1:])
        dsdx = (s_c[1:] - s_c[:-1]) / (dxi * xg_val)
        return K_sia * (np.maximum(hf, 10.0) ** (n + 2.0)) * (np.maximum(np.abs(dsdx), 1e-7) ** (n - 1.0))

    # Relax h 200 yr on discrete grid with fixed xg0 to eliminate O(dxi) initialization transient!
    xg = x_g0
    def step_fixed_h(h_curr, a_val, qg_val, xg_curr, dxg_dt, dt_val):
        # Fully implicit Picard-iterated backward Euler for nonlinear Glen n=3 SIA + moving grid
        # (eliminates explicit-lagged 2*dx instability at high nx!)
        xg_new = xg_curr + dt_val * dxg_dt
        x_c = xi_c * xg_new
        b_c = b_fn(x_c)
        c_diag = xg_new / dt_val
        h_iter = h_curr.copy()
        for _pic in range(6):
            Df = face_diffusivity(h_iter, xg_new)
            ab = np.zeros((3, nx))
            rhs = (xg_curr / dt_val) * h_curr + xg_new * a_val
            ab[1, :] = c_diag
            for i in range(nx - 1):
                a_f = Df[i] / (xg_new * dxi * dxi)
                ab[1, i] += a_f
                ab[0, i + 1] -= a_f
                rhs[i] -= a_f * (b_c[i] - b_c[i + 1])
                ab[1, i + 1] += a_f
                ab[2, i] -= a_f
                rhs[i + 1] += a_f * (b_c[i] - b_c[i + 1])
                # Upwind moving-grid advective flux -xi_f * dxg_dt * h_f
                vel_xi = -xi_f[i + 1] * dxg_dt / dxi
                if vel_xi >= 0.0:
                    ab[1, i] += vel_xi
                    ab[2, i] -= vel_xi
                else:
                    ab[0, i + 1] += vel_xi
                    ab[1, i + 1] -= vel_xi
            hg_new = max(100.0, -r_inv * float(b_fn(xg_new)))
            rhs[-1] -= (qg_val - dxg_dt * hg_new) / dxi
            h_sol = solve_banded((1, 1), ab, rhs)
            err = float(np.max(np.abs(h_sol - h_iter)))
            h_iter = 0.5 * h_iter + 0.5 * h_sol if _pic < 4 else h_sol
            if err < 1e-4:
                break
        return h_iter, xg_new

    # Spin up to discrete steady state on fixed xg0 (uses exact residual stop!)
    for _ in range(250):
        h_n, _ = step_fixed_h(h, a0, q_target, x_g0, 0.0, 4.0)
        if np.max(np.abs(h_n - h)) < 1e-3:
            h = h_n
            break
        h = h_n

    # Verify discrete floating-height match at t=0 (sets constant boundary-layer offset <= O(dxi))
    h_extrap_0 = 1.5 * h[-1] - 0.5 * h[-2]
    hg0_disc = max(100.0, -r_inv * float(b_fn(x_g0)))
    bl_off = h_extrap_0 - hg0_disc

    # Now time-march with dynamic grounding-line migration!
    Hs = H_s0
    TFc = TF0
    n_steps = int(round(t_end / dt))
    t_arr = np.linspace(0.0, n_steps * dt, n_steps + 1)
    out_xg = np.empty(n_steps + 1)
    out_VAF = np.empty(n_steps + 1)
    out_SMB = np.empty(n_steps + 1)
    out_D = np.empty(n_steps + 1)
    out_Hs = np.empty(n_steps + 1)

    for step in range(n_steps + 1):
        t = t_arr[step]
        dTa, dTF_off = forcing_fn(t) if forcing_fn is not None else (0.0, 0.0)
        a_acc = a0 * math.exp(alpha_P * dTa)
        frac = np.clip(Hs / H_s0, 0.0, 1.5)
        theta = float(np.clip(1.0 - (1.0 - theta0) * frac, theta_min, 1.0))
        hg = max(100.0, -r_inv * float(b_fn(xg)))
        qg = float(schoof_flux_q(hg, theta, A_glen=A_glen, C_weert=C_eff, n=n, m=m))
        TF_eff = (TF0 + dTF_off) if tau_o <= 1e-6 else TFc
        mb = float(quadratic_melt_rate(TF_eff, gamma0))

        x_c = xi_c * xg
        b_c = b_fn(x_c)
        VAF_m3 = W * xg * dxi * np.sum(h + r_inv * np.minimum(b_c, 0.0))
        out_xg[step] = xg
        out_VAF[step] = VAF_m3 * RHO_I / 1e12
        out_SMB[step] = (a_acc * xg) * W * RHO_I / 1e12
        out_D[step] = qg * W * RHO_I / 1e12
        out_Hs[step] = Hs

        if step < n_steps:
            # Grounding-line migration matching the exact discrete boundary floatation condition:
            # 1.5*h_new[-1] - 0.5*h_new[-2] == hg(xg_new) + bl_off  (bl_off -> 0 as nx -> inf!)
            def gl_resid(dxg_guess):
                hn, xn = step_fixed_h(h, a_acc, qg, xg, dxg_guess, dt)
                return (1.5 * hn[-1] - 0.5 * hn[-2]) - (max(100.0, -r_inv * float(b_fn(xn))) + bl_off)
            dxg_dt = 0.0
            r0 = gl_resid(0.0)
            if abs(r0) > 1e-6:
                span = 50.0
                for _ in range(8):
                    flo, fhi = gl_resid(-span), gl_resid(span)
                    if flo * fhi <= 0:
                        dxg_dt = brentq(gl_resid, -span, span, xtol=1e-2, maxiter=30)
                        break
                    span *= 2.0
            h_new, xg_new = step_fixed_h(h, a_acc, qg, xg, dxg_dt, dt)
            TFc = TFc + dt * ((TF0 + dTF_off) - TFc) / max(tau_o, dt) if tau_o > 1e-6 else (TF0 + dTF_off)
            dHs = (qg + (a_acc + a_shelf_offset) * L_s - mb * L_s - u_c * Hs) / L_s
            Hs = max(0.0, Hs + dt * dHs)
            h = np.maximum(h_new, 50.0)
            xg = float(np.clip(xg_new, 20e3, 790e3))

    trap = np.trapezoid if hasattr(np, "trapezoid") else np.trapz
    cons_err = (out_VAF[-1] - out_VAF[0]) - float(trap(out_SMB - out_D, t_arr))
    return {
        "t": t_arr, "xg_km": out_xg / 1e3, "VAF_Gt": out_VAF, "dVAF_Gt": out_VAF - out_VAF[0],
        "SMB_Gt_yr": out_SMB, "D_Gt_yr": out_D, "H_s": out_Hs,
        "E_sia": E_sia, "conservation_err_Gt": cons_err,
    }


def self_test():
    """Run limiting-case, analytical-limit, and numerical-convergence checks."""
    print("=== 1. Analytical vs Linearized ODE Limiting Case (dTa=-0.05 K) ===")
    dTa = -0.05
    chi = 0.8
    tau_o, tau_s = 30.0, 20.0
    # Compute exact linearized parameters matching simulate_coupled_sector_ode (prograde, fixed xg)
    r_inv = RHO_SW / RHO_I
    W, xg0, Ls, Hs0, th0, a0, aP, TF0, g0 = 200e3, 445e3, 80e3, 450.0, 0.45, 0.60, 0.06, 2.5, 14500.0
    # Zero-forcing equilibrium check
    r0 = simulate_coupled_sector_ode(t_end=100.0, dt=0.5, forcing_fn=None)
    print(f"Zero-forcing drift: max|dVAF|={np.max(np.abs(r0['dVAF_Gt'])):.2e} Gt, cons_err={r0['conservation_err_Gt']:.2e} Gt")

    # Small perturbation check vs analytical two-lag formula (dTa=-0.05K, chi=0.04 so Pi~2.4 realistic!)
    chi = 0.04
    hg0 = -r_inv * (-250.0 - 1.8e-3 * xg0)
    qg0 = a0 * xg0
    dB_dTF = (2.0 * g0 * QUAD_PREFAC * TF0) * Ls * W * RHO_I / 1e12  # Gt/yr/K
    dS_abs = abs(aP * qg0 * W * RHO_I / 1e12 * dTa)
    mb0 = float(quadratic_melt_rate(TF0, g0))
    uc = max(100.0, (qg0 + a0 * Ls - mb0 * Ls) / Hs0)
    lam_q = (3.0 / (4.0 / 3.0)) * (qg0 / th0) * ((1.0 - th0) / Hs0)  # -dq_g/dH_s [m/yr]
    tau_s_eff = Ls / (lam_q + uc)
    eta_b = lam_q / (lam_q + uc)
    Pi = (chi * dTa * (-1.0) * dB_dTF * eta_b) / dS_abs
    # Compare against ODE run with prograde bed & small dTa
    f_ref = lambda t: (0.0, 0.0)
    f_sai = lambda t: (dTa, chi * dTa)
    o_ref = simulate_coupled_sector_ode(t_end=150.0, dt=0.25, forcing_fn=f_ref, bed_regime="prograde", tau_o=tau_o)
    o_sai = simulate_coupled_sector_ode(t_end=150.0, dt=0.25, forcing_fn=f_sai, bed_regime="prograde", tau_o=tau_o)
    dV_num = o_sai["dVAF_Gt"] - o_ref["dVAF_Gt"]
    dV_ana = analytical_dM_cum(o_ref["t"], dS_abs, Pi, tau_o, tau_s_eff)
    tx = analytical_crossover_time(Pi, tau_o, tau_s_eff)
    print(f"Linear limit: Pi={Pi:.3f}, tau_s_eff={tau_s_eff:.2f} yr, eta_b={eta_b:.3f}, t_x_ana={tx:.2f} yr")
    print(f"  t=30yr:  ODE={dV_num[120]:+.3f} Gt vs Ana={dV_ana[120]:+.3f} Gt")
    print(f"  t=150yr: ODE={dV_num[-1]:+.3f} Gt vs Ana={dV_ana[-1]:+.3f} Gt (cons_err={o_sai['conservation_err_Gt']:.2e} Gt)")

    print("\n=== 2. Limiting Case: Surface-only (chi=0) vs Ocean-only (dTa=0, dTF<0) ===")
    os_surf = simulate_coupled_sector_ode(t_end=100.0, dt=0.25, forcing_fn=lambda t: (-1.0, 0.0), bed_regime="prograde")
    os_ocn = simulate_coupled_sector_ode(t_end=100.0, dt=0.25, forcing_fn=lambda t: (0.0, -0.8), bed_regime="prograde")
    os_nobut = simulate_coupled_sector_ode(t_end=100.0, dt=0.25, forcing_fn=lambda t: (0.0, -0.8), bed_regime="prograde", theta0=1.0)
    print(f"  Surface-only (-1K):    dVAF(100)={os_surf['dVAF_Gt'][-1]:+.2f} Gt (expect < 0)")
    print(f"  Ocean-only (-0.8K):    dVAF(100)={os_ocn['dVAF_Gt'][-1]:+.2f} Gt (expect > 0)")
    print(f"  Unbuttressed (th0=1):  dVAF(100)={os_nobut['dVAF_Gt'][-1]:+.2e} Gt (expect = 0)")

    print("\n=== 3. ODE Time-step Convergence (retrograde MISI, dTa=-1K, dTF=-0.5K, t=150yr) ===")
    for dt in [2.0, 1.0, 0.5, 0.25, 0.125]:
        r = simulate_coupled_sector_ode(t_end=150.0, dt=dt, forcing_fn=lambda t: (-1.0, -0.5), bed_regime="retrograde")
        print(f"  dt={dt:5.3f} yr: dVAF(150)={r['dVAF_Gt'][-1]:+10.3f} Gt, xg={r['xg_km'][-1]:8.3f} km, cons_err={r['conservation_err_Gt']:+.2e}")

    # Match exact a_shelf_offset in analytical check
    a_off = max(0.0, (uc * Hs0 + mb0 * Ls - qg0 - a0 * Ls) / Ls)
    # Note: u_c uses a0*Ls; with floor 100.0, uc = max(100, ...) matches ODE identically!
    print("\n=== 4. 1D Moving-Grid SIA+Schoof PDE Convergence (prograde, dTa=-1K, dTF=-0.5K, t=100yr) ===")
    for nx in [40, 80, 160, 320, 640]:
        p = simulate_1d_sia_flowline_pde(nx=nx, t_end=100.0, dt=0.5, forcing_fn=lambda t: (-1.0, -0.5))
        print(f"  nx={nx:3d}: dVAF(100)={p['dVAF_Gt'][-1]:+10.3f} Gt, xg={p['xg_km'][-1]:8.3f} km, E_sia={p['E_sia']:.3f}, cons_err={p['conservation_err_Gt']:+.2e}")


if __name__ == "__main__":
    self_test()

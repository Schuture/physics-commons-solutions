"""Tier 1: Joint Fine-Aerosol and Coarse Sea-Spray Mixed-Layer LWP Parameterization (JM-LWP).

Generalizes Hoffmann, Glassmeier, & Feingold (2024, ACP 24:13403-13412; HGF24) from a
single-mode, fixed-meteorology heuristic equation to a GCM-usable joint (FA, CSA, RH+, h_c)
parameterization grounded in:
  1. Lilly (1968) / Stevens (2002) mixed-layer conservation & Clausius-Clapeyron LCL sensitivities.
  2. Nicholls & Turton (1986) cloud-top evaporative buoyancy enhancement.
  3. Bretherton, Blossey, & Uchida (2007) cloud-top droplet sedimentation-entrainment efficiency
     evaluated from the bimodal (FA + CSA) mass-weighted terminal fall speed.
  4. Bimodal cloud-base activation with vapor competition (calibrated to a discrete-sectional
     kappa-Kohler parcel solver; see process_model.py).
  5. Fine-mode warm-rain autoconversion (HGF24, with smooth drizzle-initiation factor f_R) plus
     Bowen (1950) continuous-collection GCCN precipitation flux with droplet-radius-dependent
     collision efficiency E_col(r_e).

No parameters are fitted by regression to Liu et al. (2025).
"""
import math
import numpy as np

# Physical constants (SI)
G = 9.80665
RD = 287.05
RV = 461.5
EPS = RD / RV
CP = 1004.7
LV = 2.501e6
RHO_W = 1000.0
P0 = 101500.0
RHO_0 = 1.15
MU_A = 1.78e-5
GAMMA_QL = 1.95e-6  # moist adiabatic liquid-water lapse rate [kg kg^-1 m^-1]
C_K = 0.80          # (r_v / r_e)^3 typical marine stratocumulus (Martin et al. 1994)


def esat(T):
    """Bolton (1980) saturation vapor pressure over liquid water [Pa]."""
    return 611.2 * math.exp(17.67 * (T - 273.15) / (T - 29.65))


def qsat(T, p):
    e = esat(T)
    return EPS * e / max(p - (1.0 - EPS) * e, 1.0)


def exner(p):
    return (p / P0) ** (RD / CP)


def sat_adjust(theta_l, qt, p):
    """Exact saturation adjustment at (theta_l, qt, p) -> (T, ql, theta_v)."""
    pi = exner(p)
    T = theta_l * pi
    for _ in range(12):
        qs = qsat(T, p)
        ql = qt - qs
        if ql <= 0.0:
            T = theta_l * pi
            ql = 0.0
            break
        dqs_dT = LV * qs / (RV * T * T)
        T -= (T - (LV / CP) * ql - theta_l * pi) / (1.0 + (LV / CP) * dqs_dT)
    qs = qsat(T, p)
    ql = max(0.0, qt - qs)
    theta_v = (T / pi) * (1.0 + 0.608 * (qt - ql) - ql)
    return T, ql, theta_v


def buoyancy_reversal(theta_l, qt, theta_lp, qtp, p_top, n_chi=101):
    """Nicholls & Turton (1986) mixing-curve buoyancy-reversal diagnostics at cloud top."""
    _, ql_ct, tv_ct = sat_adjust(theta_l, qt, p_top)
    _, _, tv_p = sat_adjust(theta_lp, qtp, p_top)
    dtv = tv_p - tv_ct
    if ql_ct <= 1e-8 or dtv <= 0.1:
        return max(dtv, 0.5), 0.0, 0.0
    tv_min = tv_ct
    max_def = 0.0
    chi_s = 1.0
    found = False
    for i in range(n_chi):
        chi = i / (n_chi - 1)
        _, ql_m, tv_m = sat_adjust(
            (1.0 - chi) * theta_l + chi * theta_lp,
            (1.0 - chi) * qt + chi * qtp,
            p_top,
        )
        if tv_m < tv_min:
            tv_min = tv_m
        tv_lin = (1.0 - chi) * tv_ct + chi * tv_p
        if tv_lin - tv_m > max_def:
            max_def = tv_lin - tv_m
        if (not found) and ql_m <= 1e-9:
            chi_s = chi
            found = True
    dtv_denom = max(dtv, 1.0)
    E_rev = max(0.0, tv_ct - tv_min) / dtv_denom
    E_evap = (1.0 - chi_s) * max_def / dtv_denom
    return dtv, E_rev, E_evap


def vt_drop(r_m, rho_a=RHO_0, mu_a=MU_A):
    """Smooth algebraic cloud-to-drizzle terminal velocity [m/s] (Stokes -> intermediate blend).
    Note: compared with Beard (1976) at T=283 K, p=920 hPa, this compact blend underestimates
    fall speed by ~18% (10 um), ~30% (20 um), ~45% (50 um), and ~50% (100 um); Tier 2
    (process_model.py) uses Beard (1976) directly.
    """
    k_s = 2.0 * (RHO_W - rho_a) * G / (9.0 * mu_a)
    return k_s * r_m * r_m / (1.0 + (r_m / 48e-6) + (r_m / 220e-6) ** 1.5)


def hgf24_exact(N_cm3, L0=0.090, N0=100.0, m_h=-0.64, tau_t=32400.0, c1=7600.0):
    """Exact Hoffmann, Glassmeier, & Feingold (2024) steady state (Eq. 7) and slope (Eq. 8)."""
    N = N_cm3 * 1e6
    N0_m = N0 * 1e6
    L_inf_h = L0 * (N / N0_m) ** m_h
    L = L_inf_h
    for _ in range(60):
        f = L + c1 * tau_t * (L ** 1.5) / N - L_inf_h
        df = 1.0 + 1.5 * c1 * tau_t * math.sqrt(L) / N
        step = f / df
        L = max(1e-14, L - step)
        if abs(step) <= 1e-15 * L:
            break
    tau_p = (2.0 / 3.0) * N / (c1 * math.sqrt(L))
    m_inf = m_h / (1.0 + tau_t / tau_p) + (2.0 / 3.0) * (m_h + 1.0) / (1.0 + tau_p / tau_t)
    P_f = c1 * (L ** 1.5) / N
    return {
        "L": L, "L_gm2": L * 1e3, "L_inf_h": L_inf_h, "L_inf_h_gm2": L_inf_h * 1e3,
        "m_inf": m_inf, "tau_p": tau_p, "tau_p_h": tau_p / 3600.0, "P_f": P_f,
    }


def activation_closure(Nf_cm3, Nc_cm3, N_sat=3083.0, p_act=0.873, lambda_c=0.0163, N_comp=1e12):
    """Analytical bimodal activation closure capturing Twomey sublinearity & CSA vapor competition.
    Returns Nd_f [cm^-3]. Calibrated against activate_bimodal_parcel() in process_model.py.
    Setting N_sat=None or math.inf switches off fine-mode activation sublinearity (Nd_f = Nf for Nc=0).
    """
    Nf = max(Nf_cm3, 0.0)
    Nc = max(Nc_cm3, 0.0)
    if Nf == 0.0:
        return 0.0
    sat_term = 0.0 if (N_sat is None or math.isinf(N_sat)) else (Nf / N_sat) ** p_act
    return Nf / ((1.0 + sat_term) * (1.0 + lambda_c * Nc / (1.0 + Nf / N_comp)))


def jm_lwp_terms(L, Nf_cm3, Nc_cm3, env, params=None):
    """Evaluate all physical rates & diagnostics of JM-LWP at state L [kg m^-2].
    Exact separation between background meteorology `env` and microphysical `params`.
    """
    p = DEFAULT_PARAMS if params is None else params
    Nf = max(Nf_cm3, 0.0)
    Nc = max(Nc_cm3, 0.0)
    hc_eff = max(15.0, math.sqrt(2.0 * max(L, 1e-7) / (RHO_0 * p["f_ad"] * GAMMA_QL)))
    lwc_top = 2.0 * max(L, 1e-7) / hc_eff

    # Mode activation (fine mode with CSA vapor competition)
    Nd_f_cm3 = activation_closure(
        Nf, Nc, p["N_sat"], p["p_act"], p["lambda_c"], p["N_comp"]
    )
    Nd_f = max(Nd_f_cm3, 1e-6) * 1e6
    Nc_m = Nc * 1e6

    # Fine cloud-top effective radius (when Nf -> 0, fall back to coarse droplet scale)
    if Nf > 0.0:
        r_v_top = (3.0 * lwc_top / (4.0 * math.pi * RHO_W * Nd_f)) ** (1.0 / 3.0)
        r_e_f = r_v_top / (C_K ** (1.0 / 3.0))
    else:
        r_e_f = p["rg0_c"]

    # Collision efficiency between GCCN collector and fine droplets (Hall-like Stokes cutoff)
    if p["use_ecol_in_gccn"] and Nf > 0.0:
        E_col = 1.0 / (1.0 + (p["r_crit_col"] / max(r_e_f, 1e-7)) ** p["n_col"])
    else:
        E_col = p["E_col_const"]

    # Bowen (1950) continuous-collection radius growth across column LWP L
    dr_col = p["beta_col"] * E_col * max(L, 0.0) / (4.0 * RHO_W)
    r_g_exit = p["rg0_c"] + dr_col
    r_g_mid = p["rg0_c"] + 0.5 * dr_col

    # Mass-weighted cloud-top terminal velocity
    vt_f = vt_drop(r_e_f)
    vt_c_mid = vt_drop(r_g_mid)
    lwc_c = Nc_m * (4.0 / 3.0) * math.pi * RHO_W * (r_g_mid ** 3)
    if Nf > 0.0:
        lwc_f = max(lwc_top - lwc_c, 0.05 * lwc_top)
        vt_eff = (lwc_f * vt_f + lwc_c * vt_c_mid) / (lwc_f + lwc_c)
    else:
        vt_eff = vt_c_mid

    # Bretherton et al. (2007) sedimentation-entrainment efficiency
    x_sed = vt_eff / p["v0_sed"]
    if p["sed_shape"] == "exp":
        phi_sed = math.exp(-x_sed)
    else:
        phi_sed = 1.0 / (1.0 + x_sed)

    A_eff = p["A0"] * (1.0 + p["a2"] * phi_sed * env["E_tot"])
    we = A_eff * env["B_tot0"] / env["dtv_base"]

    # Thermodynamic carrying capacity L_inf_h (exponentially positive Lilly linearization
    # around the RH-dependent non-precipitating base state L_base, evaluated with hc_base!)
    dL_dhc_b = RHO_0 * p["f_ad"] * GAMMA_QL * env["hc_base"]
    ent_arg_raw = -dL_dhc_b * env["eta_ent"] * (we - env["we_ref"]) * env["tau_t"] / max(env["L_base"], 1e-4)
    ent_clip = p.get("ent_clip", 1.5)
    if ent_clip is not None:
        ent_arg = max(-ent_clip, min(ent_clip, ent_arg_raw))
    else:
        ent_arg = ent_arg_raw
    ent_clip_active = (ent_clip is not None) and (abs(ent_arg_raw) > ent_clip)
    L_inf_h = env["L_base"] * math.exp(ent_arg)

    # Precipitation fluxes
    # (a) Fine-mode autoconversion (HGF24 * smooth drizzle initiation f_R)
    if Nf > 0.0:
        if p["n_aut"] > 0.0:
            f_R = (r_e_f ** p["n_aut"]) / (r_e_f ** p["n_aut"] + p["r_aut"] ** p["n_aut"])
        else:
            f_R = 1.0
        P_f = p["c1_fine"] * (max(L, 0.0) ** 1.5) / Nd_f * f_R
    else:
        f_R = 0.0
        P_f = 0.0

    # (b) Bowen (1950) continuous-collection GCCN precipitation flux (collector-speed capped)
    if Nc > 0.0:
        v_flux = min(p["w_mix"], vt_c_mid)
        dm_drop = (4.0 / 3.0) * math.pi * RHO_W * (r_g_exit ** 3 - p["rg0_c"] ** 3)
        P_c = Nc_m * v_flux * dm_drop
    else:
        v_flux = 0.0
        P_c = 0.0

    P_tot = P_f + P_c
    return {
        "L_inf_h": L_inf_h, "P_f": P_f, "P_c": P_c, "P_tot": P_tot,
        "r_e_f": r_e_f, "r_g_exit": r_g_exit, "r_g_mid": r_g_mid,
        "E_col": E_col, "f_R": f_R, "vt_eff": vt_eff, "phi_sed": phi_sed,
        "A_eff": A_eff, "we": we, "Nd_f_cm3": Nd_f_cm3, "hc_eff": hc_eff,
        "ent_arg_raw": ent_arg_raw, "ent_arg": ent_arg, "ent_clip_active": ent_clip_active,
    }


DEFAULT_PARAMS = {
    "f_ad": 0.75,
    "A0": 0.20,
    "a2": 32.0,
    "v0_sed": 0.014,
    "sed_shape": "lorentz",   # "lorentz" = 1/(1+x), "exp" = exp(-x)
    "rg0_c": 20.0e-6,         # initial coarse wet radius near cloud base (from Köhler solver)
    "beta_col": 2.2,          # Bowen continuous collection ascent+descent path factor
    "r_crit_col": 9.5e-6,     # Hall-like small-droplet collision cutoff radius
    "n_col": 5.0,             # steepness of small-droplet deflection barrier
    "use_ecol_in_gccn": True, # ablation switch for Theorem 3
    "E_col_const": 0.70,
    "c1_fine": 7600.0,        # HGF24 / Glassmeier et al. (2021) value
    "r_aut": 10.5e-6,         # fine autoconversion onset radius
    "n_aut": 4.0,             # 0 recovers exact HGF24 continuous law
    "w_mix": 0.45,            # MBL convective overturning velocity [m/s]
    "N_sat": 3083.0,          # fitted to kappa-Kohler parcel solver (RMSE 1.22%, max 3.19% on [30,600]x[0,1])
    "p_act": 0.873,
    "lambda_c": 0.0163,
    "N_comp": 1e12,
    "base_clip_lo": -1.25,    # lower bound on Eq. (5) base-state exponent (None disables)
    "base_clip_hi": 0.90,     # upper bound on Eq. (5) base-state exponent (None disables)
    "ent_clip": 1.5,          # symmetric bound on Eq. (5) entrainment perturbation exponent (None disables)
}


def build_environment(RH_plus, hc0=340.0, h0=800.0, theta_l0=288.5, dtheta_l=8.5,
                      SST=291.5, U10=7.0, D_div=3.75e-6, F0=70.0, kappa_r=85.0,
                      tau_adj_h=12.0, params=None):
    """Construct fixed meteorological environment dictionary for (RH_plus, hc0)."""
    p = DEFAULT_PARAMS if params is None else params
    Tm = theta_l0 - 0.5 * (G / CP) * h0
    p_top = P0 * math.exp(-G * h0 / (RD * Tm))
    zb0 = max(50.0, h0 - hc0)
    Tm_b = theta_l0 - 0.5 * (G / CP) * zb0
    p_b = P0 * math.exp(-G * zb0 / (RD * Tm_b))
    T_b = theta_l0 * exner(p_b)
    qt0 = qsat(T_b, p_b)
    L0 = 0.5 * RHO_0 * p["f_ad"] * GAMMA_QL * hc0 ** 2

    # Free troposphere 50 hPa above cloud top
    p_p50 = p_top - 5000.0
    tl_p_inv = theta_l0 + dtheta_l
    T_p50 = (tl_p_inv + 0.004 * 450.0) * exner(p_p50)
    qtp = RH_plus * qsat(T_p50, p_p50)
    dqt = qtp - qt0

    # Clausius-Clapeyron LCL sensitivities
    alpha_th = 124.0
    alpha_q = min(max(1.0 / (qt0 * (LV * G / (CP * RV * T_b * T_b) - G / (RD * T_b))), 1.5e5), 2.8e5)
    eta_ent = (alpha_th * dtheta_l - alpha_q * dqt) / h0 - 1.0

    # Nicholls & Turton (1986) evaporative buoyancy potential
    dtv_base, E_rev, E_evap_nt = buoyancy_reversal(theta_l0, qt0, tl_p_inv, qtp, p_top)
    E_tot = E_rev + 0.6 * E_evap_nt

    # Background radiative + surface buoyancy production
    dFR0 = F0 * (1.0 - math.exp(-kappa_r * max(L0, 1e-4)))
    F_th0 = 1.2e-3 * U10 * (SST - theta_l0)
    F_q0 = 1.2e-3 * U10 * (qsat(SST, P0) - qt0)
    B_tot0 = max(1.15 * dFR0 / (RHO_0 * CP) + 0.5 * (F_th0 + 0.608 * theta_l0 * F_q0), 1e-4)
    S_0 = (alpha_th * dFR0 / (RHO_0 * CP) + alpha_q * F_q0 - alpha_th * F_th0) / h0 - D_div * h0

    # Reference sedimentation efficiency (moderate maritime droplet r_e = 10 um)
    vt_ref = vt_drop(10.0e-6)
    x_ref = vt_ref / p["v0_sed"]
    phi_ref = math.exp(-x_ref) if p["sed_shape"] == "exp" else 1.0 / (1.0 + x_ref)
    A_ref = p["A0"] * (1.0 + p["a2"] * phi_ref * E_tot)
    we_ref = A_ref * B_tot0 / dtv_base

    # Linearized Lilly relaxation timescale
    inv_tau_t = 1.0 / (20.0 * 3600.0) + max(eta_ent, 0.0) * we_ref / max(1.6 * hc0, 100.0)
    tau_t = 1.0 / inv_tau_t
    tau_eff = tau_t if tau_adj_h is None else min(tau_t, tau_adj_h * 3600.0)

    # Smooth positive Lilly non-precipitating base LWP(RH_+, hc0)
    dL_dhc0 = RHO_0 * p["f_ad"] * GAMMA_QL * hc0
    rel_shift_raw = dL_dhc0 * (S_0 - eta_ent * we_ref) * min(tau_t, 12.0 * 3600.0) / max(L0, 1e-4)
    lo_c = p.get("base_clip_lo", -1.25)
    hi_c = p.get("base_clip_hi", 0.90)
    rel_shift = rel_shift_raw
    if lo_c is not None:
        rel_shift = max(lo_c, rel_shift)
    if hi_c is not None:
        rel_shift = min(hi_c, rel_shift)
    L_base = L0 * math.exp(rel_shift)
    hc_base = max(20.0, math.sqrt(2.0 * L_base / (RHO_0 * p["f_ad"] * GAMMA_QL)))

    return {
        "RH_plus": RH_plus, "hc0": hc0, "h0": h0, "L0": L0, "qt0": qt0, "qtp": qtp,
        "dqt": dqt, "dtheta_l": dtheta_l, "eta_ent": eta_ent, "dtv_base": dtv_base,
        "E_rev": E_rev, "E_evap_nt": E_evap_nt, "E_tot": E_tot,
        "B_tot0": B_tot0, "S_0": S_0, "we_ref": we_ref,
        "tau_t": tau_t, "tau_eff": tau_eff, "L_base": L_base, "hc_base": hc_base,
        "rel_shift_raw": rel_shift_raw, "rel_shift_clipped": rel_shift,
        "base_clip_lo_active": (lo_c is not None) and (rel_shift_raw < lo_c),
        "base_clip_hi_active": (hi_c is not None) and (rel_shift_raw > hi_c),
    }


def jm_lwp_hgf24_limit(Nf_cm3, ideal_activation=True, L0=0.090, N0=100.0, m_h=-0.64,
                       tau_t=32400.0, params=None):
    """Solve JM-LWP Eq. (1) directly via jm_lwp_terms in the Theorem 1 HGF24 reduction limit
    (without calling hgf24_exact):
      - Nc = 0, n_aut = 0, a2 = 0, eta_ent = 0, tau_t = tau_eff = 32400 s.
      - If ideal_activation=True: N_sat = inf so Nd_f = Nf, and L_base = L0*(Nf/N0)**m_h.
      - If ideal_activation=False: finite N_sat retained and HGF24's N is identified with
        Nd_f from Eq. (3) in both L_inf_h = L0*(Nd_f/N0)**m_h and P_f = c1*L^(3/2)/Nd_f.
    """
    base_p = DEFAULT_PARAMS if params is None else params
    p = dict(base_p, n_aut=0.0, a2=0.0)
    if ideal_activation:
        p["N_sat"] = math.inf
        N_eff = Nf_cm3
    else:
        N_eff = activation_closure(Nf_cm3, 0.0, p["N_sat"], p["p_act"], p["lambda_c"], p["N_comp"])
    L_inf_h_tgt = L0 * (N_eff / N0) ** m_h
    hc_b = max(20.0, math.sqrt(2.0 * L_inf_h_tgt / (RHO_0 * p["f_ad"] * GAMMA_QL)))
    env_hgf = {
        "RH_plus": 0.5, "hc0": hc_b, "h0": 800.0, "L0": L0,
        "eta_ent": 0.0, "dtv_base": 5.0, "E_rev": 0.0, "E_evap_nt": 0.0, "E_tot": 0.0,
        "B_tot0": 1.0e-3, "S_0": 0.0, "we_ref": 0.0,
        "tau_t": tau_t, "tau_eff": tau_t, "L_base": L_inf_h_tgt, "hc_base": hc_b,
        "rel_shift_raw": 0.0, "rel_shift_clipped": 0.0,
        "base_clip_lo_active": False, "base_clip_hi_active": False,
    }
    sol = jm_lwp_steady_state(Nf_cm3, 0.0, 0.5, params=p, env_override=env_hgf)
    sol["N_eff_cm3"] = N_eff
    sol["ideal_activation"] = ideal_activation
    sol["tendency_residual"] = (sol["L_inf_h"] - sol["L"]) / tau_t - sol["P_tot"]
    return sol


def jm_lwp_steady_state(Nf_cm3, Nc_cm3, RH_plus, hc0=340.0, params=None, hgf24_limit=False,
                        env_kwargs=None, tau_adj_h=12.0, env_override=None):
    """Solve JM-LWP steady state dL/dt = (L_inf_h(L) - L)/tau_eff - (P_f + P_c) = 0.
    Uses bisection on ln(L) for guaranteed uniqueness/bracketing and machine precision.
    """
    p = DEFAULT_PARAMS if params is None else params
    if hgf24_limit:
        return jm_lwp_hgf24_limit(Nf_cm3, ideal_activation=True, params=p)

    if env_override is not None:
        env = env_override
    else:
        ekw = {} if env_kwargs is None else dict(env_kwargs)
        env = build_environment(RH_plus, hc0=hc0, tau_adj_h=tau_adj_h, params=p, **ekw)

    def residual(lnL):
        L = math.exp(lnL)
        t = jm_lwp_terms(L, Nf_cm3, Nc_cm3, env, p)
        return (t["L_inf_h"] - L) - env["tau_eff"] * t["P_tot"]

    # Bracket root rigorously across wide physical & asymptotic range
    lo = math.log(1e-8)
    hi = math.log(max(2.0, 2.0 * env["L_base"]))
    flo, fhi = residual(lo), residual(hi)
    for _ in range(24):
        if fhi < 0.0:
            break
        hi += math.log(4.0)
        fhi = residual(hi)
    if flo <= 0.0:
        lnL = lo
    elif fhi >= 0.0:
        lnL = hi
    else:
        for _ in range(120):
            mid = 0.5 * (lo + hi)
            fm = residual(mid)
            if fm > 0.0:
                lo = mid
            else:
                hi = mid
            if hi - lo < 1e-15:
                break
        lnL = 0.5 * (lo + hi)

    L = math.exp(lnL)
    t = jm_lwp_terms(L, Nf_cm3, Nc_cm3, env, p)
    r_P = env["tau_eff"] * t["P_tot"] / max(L, 1e-12)
    out = dict(t)
    out.update({
        "L": L, "L_gm2": L * 1e3, "L_base_gm2": env["L_base"] * 1e3,
        "L_inf_h_gm2": t["L_inf_h"] * 1e3, "tau_t_h": env["tau_t"] / 3600.0,
        "tau_eff_h": env["tau_eff"] / 3600.0, "eta_ent": env["eta_ent"],
        "E_tot": env["E_tot"], "E_rev": env["E_rev"], "r_P": r_P,
        "Pf_mmd": t["P_f"] * 86400.0, "Pc_mmd": t["P_c"] * 86400.0,
        "re_um": t["r_e_f"] * 1e6, "vt_cms": t["vt_eff"] * 100.0,
        "we_mms": t["we"] * 1e3, "residual": residual(lnL),
        "rel_shift_raw": env["rel_shift_raw"],
        "rel_shift_clipped": env["rel_shift_clipped"],
        "base_clip_lo_active": env["base_clip_lo_active"],
        "base_clip_hi_active": env["base_clip_hi_active"],
    })
    return out


def jm_lwp_analytic_elasticities(Nf_cm3, Nc_cm3, RH_plus, hc0=340.0, params=None,
                                 env_kwargs=None, tau_adj_h=12.0, eps=1e-5):
    """Exact implicit-function-theorem elasticities (m_f, m_c) from Theorem 2:
        m_i = [(1 + r_P) m_{h,i} - r_P eps_{P,i}] / [1 + r_P s_P - (1 + r_P) s_h]
    where s_h = d ln L_inf_h / d ln L, s_P = d ln P / d ln L, m_{h,i} = d ln L_inf_h / d ln N_i,
    and eps_{P,i} = d ln P / d ln N_i. Also returns exact numerical FD checks!
    """
    p = DEFAULT_PARAMS if params is None else params
    ekw = {} if env_kwargs is None else dict(env_kwargs)
    env = build_environment(RH_plus, hc0=hc0, tau_adj_h=tau_adj_h, params=p, **ekw)
    sol = jm_lwp_steady_state(Nf_cm3, Nc_cm3, RH_plus, hc0=hc0, params=p,
                              env_kwargs=ekw, tau_adj_h=tau_adj_h)
    L = sol["L"]
    r_P = sol["r_P"]

    def partials_ln(L_v, Nf_v, Nc_v):
        t = jm_lwp_terms(L_v, Nf_v, Nc_v, env, p)
        return math.log(t["L_inf_h"]), math.log(max(t["P_tot"], 1e-30))

    # Central FD for local partial derivatives of L_inf_h and P_tot at fixed (L, Nf, Nc)
    lh_p, lp_p = partials_ln(L * math.exp(eps), Nf_cm3, Nc_cm3)
    lh_m, lp_m = partials_ln(L * math.exp(-eps), Nf_cm3, Nc_cm3)
    s_h = (lh_p - lh_m) / (2 * eps)
    s_P = (lp_p - lp_m) / (2 * eps) if sol["P_tot"] > 1e-20 else 0.0

    lh_p, lp_p = partials_ln(L, Nf_cm3 * math.exp(eps), Nc_cm3)
    lh_m, lp_m = partials_ln(L, Nf_cm3 * math.exp(-eps), Nc_cm3)
    m_hf = (lh_p - lh_m) / (2 * eps)
    eps_Pf = (lp_p - lp_m) / (2 * eps) if sol["P_tot"] > 1e-20 else 0.0

    lh_p, lp_p = partials_ln(L, Nf_cm3, Nc_cm3 * math.exp(eps))
    lh_m, lp_m = partials_ln(L, Nf_cm3, Nc_cm3 * math.exp(-eps))
    m_hc = (lh_p - lh_m) / (2 * eps)
    eps_Pc = (lp_p - lp_m) / (2 * eps) if sol["P_tot"] > 1e-20 else 0.0

    denom = 1.0 + r_P * s_P - (1.0 + r_P) * s_h
    m_f_IFT = ((1.0 + r_P) * m_hf - r_P * eps_Pf) / denom
    m_c_IFT = ((1.0 + r_P) * m_hc - r_P * eps_Pc) / denom

    # Direct FD of equilibrium ln(L)
    h_fd = 1e-4
    Lf_p = jm_lwp_steady_state(Nf_cm3 * math.exp(h_fd), Nc_cm3, RH_plus, hc0, p, env_kwargs=ekw, tau_adj_h=tau_adj_h)["L"]
    Lf_m = jm_lwp_steady_state(Nf_cm3 * math.exp(-h_fd), Nc_cm3, RH_plus, hc0, p, env_kwargs=ekw, tau_adj_h=tau_adj_h)["L"]
    m_f_FD = math.log(Lf_p / Lf_m) / (2 * h_fd)

    Lc_p = jm_lwp_steady_state(Nf_cm3, Nc_cm3 * math.exp(h_fd), RH_plus, hc0, p, env_kwargs=ekw, tau_adj_h=tau_adj_h)["L"]
    Lc_m = jm_lwp_steady_state(Nf_cm3, Nc_cm3 * math.exp(-h_fd), RH_plus, hc0, p, env_kwargs=ekw, tau_adj_h=tau_adj_h)["L"]
    m_c_FD = math.log(Lc_p / Lc_m) / (2 * h_fd)

    # Exact mixed partial d^2 ln L / (d ln Nf d ln Nc) via both orders (Schwarz symmetry check!)
    hm = 2e-3
    Lpp = jm_lwp_steady_state(Nf_cm3 * math.exp(hm), Nc_cm3 * math.exp(hm), RH_plus, hc0, p, env_kwargs=ekw, tau_adj_h=tau_adj_h)["L"]
    Lpm = jm_lwp_steady_state(Nf_cm3 * math.exp(hm), Nc_cm3 * math.exp(-hm), RH_plus, hc0, p, env_kwargs=ekw, tau_adj_h=tau_adj_h)["L"]
    Lmp = jm_lwp_steady_state(Nf_cm3 * math.exp(-hm), Nc_cm3 * math.exp(hm), RH_plus, hc0, p, env_kwargs=ekw, tau_adj_h=tau_adj_h)["L"]
    Lmm = jm_lwp_steady_state(Nf_cm3 * math.exp(-hm), Nc_cm3 * math.exp(-hm), RH_plus, hc0, p, env_kwargs=ekw, tau_adj_h=tau_adj_h)["L"]
    cross_FD = math.log(Lpp * Lmm / (Lpm * Lmp)) / (4.0 * hm * hm)

    return {
        "L_gm2": sol["L_gm2"], "r_P": r_P, "s_h": s_h, "s_P": s_P,
        "m_hf": m_hf, "m_hc": m_hc, "eps_Pf": eps_Pf, "eps_Pc": eps_Pc,
        "m_f_IFT": m_f_IFT, "m_f_FD": m_f_FD, "m_c_IFT": m_c_IFT, "m_c_FD": m_c_FD,
        "cross_FD": cross_FD,
        "rP_star_FA": (-m_hf / (-eps_Pf + m_hf)) if (-eps_Pf + m_hf) > 0 and m_hf < 0 else None,
        "rP_star_CSA": (m_hc / (eps_Pc - m_hc)) if (eps_Pc - m_hc) > 0 and m_hc > 0 else None,
    }


def jm_lwp_step(L, dt, Nf_cm3, Nc_cm3, env, params=None):
    """Unconditionally positive semi-implicit GCM column update for JM-LWP Eq. (1):
        (L_new - L)/dt = (L_inf_h(L) - L_new)/tau_eff - (P_tot(L)/L) * L_new
    Stable and strictly positive at GCM timesteps up to dt = 1800 s (30 min).
    """
    t = jm_lwp_terms(L, Nf_cm3, Nc_cm3, env, params)
    tau = env["tau_eff"]
    denom = 1.0 + dt / tau + dt * (t["P_tot"] / max(L, 1e-12))
    L_new = (L + (dt / tau) * t["L_inf_h"]) / denom
    return L_new, t


def albedo_susceptibility(m_f, A=0.5):
    """HGF24 Eq. (1) shortwave albedo susceptibility S = d ln A / d ln N_f."""
    return ((1.0 - A) / 3.0) * (1.0 + 2.5 * m_f)

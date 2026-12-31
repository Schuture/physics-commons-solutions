"""Part II: Conditional millennial radiative scaling & illustrative freshwater-to-albedo sensitivity.

Explicitly DISTINCT from Part I's direct two-way coupled CMIP6/ISMIP6 diagnostics:
  1. Conditional equilibrium albedo-feedback bounds:
     Uses a first-principles global TOA surface-albedo forcing formula parameterized
     directly by Part I's ESM cloud-masking ratios (r_mask) and mean insolation (rsdt)
     over Greenland and Antarctica, validated against LGM (Booth 2024; Zhu & Poulsen 2021),
     full modern AIS (Goldner 2013), and Part I's CESM2 SSP5-8.5 GrIS retreat regression.
     Reports BOTH (a) Part I-anchored direct radiative scaling and (b) literature-amplified
     sensitivity (medians and 66%/95% ranges allowing fast local sea-ice/snow amplification
     up to Booth/Goldner albedo-only per-m-SLE factors), each with and without literature
     orography/cloud/efficacy multipliers [0.45, 1.15].

  2. Analytical crossover scaling & ILLUSTRATIVE freshwater-to-albedo sensitivity
     (NOT an empirical constraint):
     Exact mass-conserving two-timescale model for a single ice sheet (beta=1):
       V(t) = V_inf * (1 - exp(-t/tau_i)), q(t) = c_Sv * dV/dt,
       tau_o * dF_fw/dt + F_fw = -gamma_fw * q(t), F_alb(t) = F_alb_tot * (1 - exp(-t/tau_i)).
       - Exact impulse conservation: integral_0^inf F_fw(t) dt = -gamma_fw * c_Sv * V_inf.
       - Slow-retreat analytic limit (tau_o << tau_i, beta=1):
           t_* = tau_i * ln(1 + Pi),  Pi = gamma_fw * c_Sv * V_inf / (F_alb_tot * tau_i)
           As tau_i -> inf, t_* -> gamma_fw * c_Sv * V_inf / F_alb_tot (independent of tau_i,
           and proportional to the assumed freshwater cooling coefficient gamma_fw).

     CRITICAL CONCEPTUAL DISTINCTION:
     - Part I defines pure TOA radiative feedback dlambda_ice_rad = dN_ice / T_c where
       dN_ice = (N_c - N_f) - lambda_f*(T_c - T_f), which EXCLUDES passive ocean-heat-uptake
       (OHU) cooling (enhanced downward ocean heat uptake / suppressed upward ocean heat release,
       where N_c - N_f = lambda_f*(T_c - T_f) => dN_ice = 0). If freshwater acts solely via
       passive OHU cooling, pure TOA dlambda_ice_rad has no negative phase (t_* = 0).
     - By contrast, the freshwater sensitivity gamma_fw (W m^-2 Sv^-1) in Part II follows the
       temperature-based framing of IPCC AR6 Sec. 7.4.2.6 / Goelzer (2011) / Bronselaer (2018) /
       Li et al. (2024), combining passive OHU cooling with radiative sea-ice/cloud effects.
       Its sampled ranges are ASSUMED LITERATURE CONSTANTS, NOT computed from Part I.
     - Consequently, numerical crossover times t_* are strictly ILLUSTRATIONS of assumed inputs
       rather than empirical constraints; an explicit 0.25x / 0.5x / 1x / 2x gamma_fw sweep is
       computed across all scenarios to demonstrate this direct sensitivity.
"""
import json
import os
import numpy as np
from scipy import stats
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
COUPLED_JSON = os.path.join(HERE, "results_coupled.json")
OUT_JSON = os.path.join(HERE, "results_millennial.json")

A_EARTH_MKM2 = 4.0 * np.pi * (6.371e6 ** 2) / 1e12  # 510.0645 Mkm^2
OCEAN_AREA_M2 = 3.618e14
SEC_PER_YR = 365.25 * 86400.0
C_SV = OCEAN_AREA_M2 / (1e6 * SEC_PER_YR)  # 11.4648 Sv yr per m SLE

# Physical area-to-SLE ratios (Mkm^2 per m SLE):
#   GrIS: 1.71 Mkm^2 / 7.4 m SLE = 0.2311
#   WAIS: 2.00 Mkm^2 / 3.3 m SLE = 0.6061
#   EAIS: 11.8 Mkm^2 / 54.7 m SLE = 0.2157
A_PER_SLE_GRIS = 1.71 / 7.4
A_PER_SLE_WAIS = 2.00 / 3.3
A_PER_SLE_EAIS = 11.8 / 54.7


def albedo_forcing_formula(area_Mkm2, S_eff_Wm2, d_alpha, T_atm, r_mask):
    """Direct global-mean all-sky TOA SW forcing (W m^-2) from deglaciating area_Mkm2."""
    return (area_Mkm2 / A_EARTH_MKM2) * S_eff_Wm2 * d_alpha * T_atm * r_mask


def exact_f_fw_single(t, V_inf, tau_i, tau_o, gamma_fw):
    """Exact solution of tau_o dF/dt + F = -gamma_fw * c_Sv * (V_inf/tau_i) exp(-t/tau_i), F(0)=0."""
    t = np.asarray(t, dtype=np.float64)
    A = -gamma_fw * C_SV * V_inf
    if abs(tau_i - tau_o) < 1e-6 * max(tau_i, tau_o):
        return A * (t / (tau_i ** 2)) * np.exp(-t / tau_i)
    return A * (np.exp(-t / tau_i) - np.exp(-t / tau_o)) / (tau_i - tau_o)


def exact_f_fw_erlang2(t, V_inf, tau_bar, tau_o, gamma_fw):
    """Exact solution of tau_o dF/dt + F = -gamma_fw * c_Sv * dV_2/dt, F(0)=0,
    for delayed-onset Erlang-2 volume loss V_2(t) = V_inf * [1 - (1 + t/tau_i)*exp(-t/tau_i)]
    with mean retreat timescale tau_bar = 2 * tau_i (so q(0)=0, peak meltwater at t = tau_i).
    """
    ti = 0.5 * tau_bar
    t = np.asarray(t, dtype=np.float64)
    A = -gamma_fw * C_SV * V_inf
    if abs(ti - tau_o) < 1e-6 * max(ti, tau_o):
        return A * (t ** 2 / (2.0 * (ti ** 3))) * np.exp(-t / ti)
    return A * (
        t * np.exp(-t / ti) / (ti * (ti - tau_o))
        - tau_o * (np.exp(-t / ti) - np.exp(-t / tau_o)) / ((ti - tau_o) ** 2)
    )


def rk4_f_fw_erlang2(t_end, dt, V_inf, tau_bar, tau_o, gamma_fw):
    """Independent RK4 integration of the Erlang-2 freshwater-cooling ODE."""
    ti = 0.5 * tau_bar
    n = int(round(t_end / dt))
    dt_eff = t_end / n
    F = 0.0

    def rhs(t, y):
        q = C_SV * V_inf * (t / (ti ** 2)) * np.exp(-t / ti)
        return (-gamma_fw * q - y) / tau_o

    for k in range(n):
        tk = k * dt_eff
        k1 = rhs(tk, F)
        k2 = rhs(tk + 0.5 * dt_eff, F + 0.5 * dt_eff * k1)
        k3 = rhs(tk + 0.5 * dt_eff, F + 0.5 * dt_eff * k2)
        k4 = rhs(tk + dt_eff, F + dt_eff * k3)
        F += (dt_eff / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)
    return F


def rk4_f_fw_single(t_end, dt, V_inf, tau_i, tau_o, gamma_fw):
    """Independent RK4 integration of the freshwater-cooling ODE for convergence check."""
    n = int(round(t_end / dt))
    dt_eff = t_end / n
    F = 0.0

    def rhs(t, y):
        q = C_SV * (V_inf / tau_i) * np.exp(-t / tau_i)
        return (-gamma_fw * q - y) / tau_o

    for k in range(n):
        tk = k * dt_eff
        k1 = rhs(tk, F)
        k2 = rhs(tk + 0.5 * dt_eff, F + 0.5 * dt_eff * k1)
        k3 = rhs(tk + 0.5 * dt_eff, F + 0.5 * dt_eff * k2)
        k4 = rhs(tk + dt_eff, F + dt_eff * k3)
        F += (dt_eff / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)
    return F


def find_crossover_single(V_inf, F_alb_tot, tau_i, tau_o, gamma_fw, beta=1.0, t_max=50000.0):
    """Exact root t_* > 0 where F_alb(t_*) + F_fw(t_*) = 0 (returns None if never crosses)."""
    if gamma_fw <= 0.0 or V_inf <= 0.0:
        return 0.0
    if F_alb_tot <= 0.0:
        return None

    def fnet(t):
        fa = F_alb_tot * ((1.0 - np.exp(-t / tau_i)) ** beta)
        ff = exact_f_fw_single(t, V_inf, tau_i, tau_o, gamma_fw)
        return float(fa + ff)

    grid = np.geomspace(1.0, t_max, 2000)
    vals = np.array([fnet(g) for g in grid])
    neg_idx = np.where(vals < 0.0)[0]
    if len(neg_idx) == 0:
        return 0.0
    i_start = neg_idx[0]
    pos_after = np.where((np.arange(len(vals)) > i_start) & (vals > 0.0))[0]
    if len(pos_after) == 0:
        return None
    j = pos_after[0]
    return float(brentq(fnet, grid[j - 1], grid[j], xtol=1e-6))


def validate_radiative_formula(coupled):
    """Validate first-principles albedo formula using Part I ESM r_mask and rsdt."""
    c_m = coupled["aprp_convergence_and_masking"]["CESM2_1pct_withism__y0121_0140_minus_y0001_0020"]["regional_masking"]
    u_m = coupled["aprp_convergence_and_masking"]["UKESM1ice_1pct_withism__y2080_2099_minus_y1970_1989"]["regional_masking"]
    s_m = coupled["aprp_convergence_and_masking"]["CESM2_ssp585_withism__y2280_2299_minus_y2015_2034"]["regional_masking"]
    r_gris_lo = min(c_m["GrIS_box"]["r_mask"], u_m["GrIS_box"]["r_mask"], s_m["GrIS_box"]["r_mask"])
    r_gris_hi = max(c_m["GrIS_box"]["r_mask"], u_m["GrIS_box"]["r_mask"], s_m["GrIS_box"]["r_mask"])
    r_ais_lo = min(c_m["AIS_le63S"]["r_mask"], u_m["AIS_le63S"]["r_mask"])
    r_ais_hi = max(c_m["AIS_le63S"]["r_mask"], u_m["AIS_le63S"]["r_mask"])

    gris_data = coupled["cesm2_ssp585_gris_2015_2299"]
    jja = gris_data["jja_albedo_check"]
    d_alpha_cesm_jja = jja["deglac_jja_alpha_2015_34_aw"] - jja["deglac_jja_alpha_2280_99_aw"]
    s_gris_rsdt = gris_data["epochs"][-1]["mean_rsdt_gris_Wm2"]
    s_ais_ice = gris_data["mean_rsdt_ais_ice_Wm2"]
    s_ais_le63 = gris_data["mean_rsdt_ais_le63S_Wm2"]

    # Validation 1: LGM Northern Hemisphere ice sheets (24-28 Mkm^2, 45-65N)
    lgm_mid = albedo_forcing_formula(26.0, 275.0, 0.50, 0.78, 0.55)
    lgm_lo = albedo_forcing_formula(24.0, 260.0, 0.45, 0.76, 0.50)
    lgm_hi = albedo_forcing_formula(28.0, 300.0, 0.55, 0.80, 0.60)

    # Validation 2: Full modern AIS (13.8 Mkm^2) using Part I r_ais and rsdt
    ais_direct_lo = albedo_forcing_formula(13.8, s_ais_ice, 0.50, 0.78, r_ais_lo)
    ais_direct_mid = albedo_forcing_formula(13.8, 0.5 * (s_ais_ice + s_ais_le63), 0.58, 0.80, 0.5 * (r_ais_lo + r_ais_hi))
    ais_direct_hi = albedo_forcing_formula(13.8, s_ais_le63, 0.65, 0.82, r_ais_hi)

    # Validation 3: Modern GrIS using Part I s_gris_rsdt and r_gris
    gris_per_Mkm2_lo = albedo_forcing_formula(1.0, s_gris_rsdt, 0.30, 0.76, r_gris_lo)
    gris_per_Mkm2_mid = albedo_forcing_formula(1.0, s_gris_rsdt, d_alpha_cesm_jja, 0.78, 0.5 * (r_gris_lo + r_gris_hi))
    gris_per_Mkm2_hi = albedo_forcing_formula(1.0, s_gris_rsdt, 0.55, 0.82, r_gris_hi)
    gris_full_Wm2_lo = gris_per_Mkm2_lo * 1.71
    gris_full_Wm2_hi = gris_per_Mkm2_hi * 1.71

    # Derived per-m-SLE direct radiative bounds strictly computed from Part I r_mask and rsdt
    part1_per_mSLE = dict(
        GrIS=[gris_per_Mkm2_lo * A_PER_SLE_GRIS, gris_per_Mkm2_hi * A_PER_SLE_GRIS],
        WAIS=[
            albedo_forcing_formula(A_PER_SLE_WAIS, s_ais_ice, 0.25, 0.78, r_ais_lo),
            albedo_forcing_formula(A_PER_SLE_WAIS, s_ais_le63, 0.65, 0.82, r_ais_hi),
        ],
        EAIS=[
            albedo_forcing_formula(A_PER_SLE_EAIS, s_ais_ice, 0.50, 0.78, r_ais_lo),
            albedo_forcing_formula(A_PER_SLE_EAIS, s_ais_le63, 0.65, 0.82, r_ais_hi),
        ],
    )

    return dict(
        esm_r_mask=dict(GrIS=[r_gris_lo, r_gris_hi], AIS=[r_ais_lo, r_ais_hi]),
        cesm2_gris_rsdt_mean_Wm2=s_gris_rsdt,
        cesm2_ais_ice_rsdt_mean_Wm2=s_ais_ice,
        cesm2_ais_le63S_rsdt_mean_Wm2=s_ais_le63,
        cesm2_gris_deglac_jja_d_alpha=d_alpha_cesm_jja,
        part1_direct_per_mSLE_Wm2=part1_per_mSLE,
        lgm_check=dict(
            formula_range_Wm2=[lgm_lo, lgm_hi], formula_mid_Wm2=lgm_mid,
            booth2024_Wm2=[3.3, 4.1], zhu_poulsen2021_Wm2=3.2,
            note="Area 24-28 Mkm^2, S_eff 260-300 W/m^2, d_alpha 0.45-0.55, T_atm 0.76-0.80, r_mask 0.50-0.60.",
        ),
        ais_full_check=dict(
            direct_formula_range_Wm2=[ais_direct_lo, ais_direct_hi], direct_formula_mid_Wm2=ais_direct_mid,
            goldner2013_alb_only_Wm2=[1.70, 1.84],
            goldner2013_alb_plus_oro_Wm2=[0.88, 1.69],
            oro_cloud_factor_range=[0.88 / 1.70, 1.69 / 1.84],
            booth_scaling_0p0308x58_Wm2=0.0308 * 58.0,
            note="Direct formula uses Part I CESM2 AIS rsdt (186.4-195.5 W/m^2) and cross-ESM r_mask (0.405-0.486). Remainder relative to Goldner albedo-only (1.70-1.84 W/m^2) reflects fast sea-ice/local amplification and ice-shelf area.",
        ),
        gris_check=dict(
            formula_per_Mkm2_Wm2=[gris_per_Mkm2_lo, gris_per_Mkm2_hi],
            formula_per_Mkm2_mid_Wm2=gris_per_Mkm2_mid,
            cesm2_ssp585_reg2_2280_99_Wm2_per_Mkm2=gris_data["epochs"][-1]["reg2_Wm2_per_Mkm2"],
            cesm2_ssp585_reg5c_2280_99_Wm2_per_Mkm2=gris_data["epochs"][-1]["reg5_centered_Wm2_per_Mkm2"],
            cesm2_ssp585_excess_2280_99_Wm2_per_Mkm2=gris_data["epochs"][-1]["deglac_cells_excess_per_Mkm2"],
            full_gris_1p71Mkm2_direct_Wm2=[gris_full_Wm2_lo, gris_full_Wm2_hi],
            booth_scaling_0p0308x7p4_Wm2=0.0308 * 7.4,
        ),
    )


def convergence_and_limits():
    """Verify exact ODE convergence (+1 refinement beyond), analytic theorem limits, and edge cases."""
    V, Fa, ti, to, gf = 7.4, 0.20, 2000.0, 200.0, 3.0
    ts = np.linspace(0.0, 40000.0, 40001)
    imp_num = float(np.trapezoid(exact_f_fw_single(ts, V, ti, to, gf), ts))
    imp_ex = -gf * C_SV * V
    imp_err = abs(imp_num - imp_ex) / abs(imp_ex)
    assert imp_err < 1e-6

    assert find_crossover_single(V, Fa, ti, to, 0.0) == 0.0
    assert find_crossover_single(V, 0.0, ti, to, gf) is None

    t_slow_asymp = gf * C_SV * V / Fa
    slow_check = []
    for ti_test in [2000.0, 5000.0, 10000.0, 50000.0]:
        ts_num = find_crossover_single(V, Fa, ti_test, 50.0, gf, beta=1.0, t_max=100000.0)
        Pi = gf * C_SV * V / (Fa * ti_test)
        ts_cl = ti_test * np.log(1.0 + Pi)
        slow_check.append(dict(
            tau_i=ti_test, t_star_exact=ts_num, t_star_closed=float(ts_cl),
            t_star_asymp=float(t_slow_asymp),
            rel_err_to_asymp=float(abs(ts_num - t_slow_asymp) / t_slow_asymp),
        ))

    f_ex = float(exact_f_fw_single(600.0, V, ti, to, gf))
    rk4_rows = []
    for dt in [40.0, 20.0, 10.0, 5.0, 2.5, 1.25]:
        f_rk = rk4_f_fw_single(600.0, dt, V, ti, to, gf)
        rk4_rows.append(dict(dt=dt, F_rk4=float(f_rk), F_exact=f_ex, abs_err=float(abs(f_rk - f_ex))))
    assert rk4_rows[-1]["abs_err"] < 1e-10

    f_eq = float(exact_f_fw_single(200.0, V, 200.0, 200.0, gf))
    f_near = float(exact_f_fw_single(200.0, V, 200.0, 200.001, gf))
    assert abs(f_eq - f_near) / abs(f_eq) < 1e-4

    # 4. Generalized Erlang-2 delayed-onset check (same mean retreat time tau_bar => t_* -> 2 * T_fw!)
    imp2_num = float(np.trapezoid(exact_f_fw_erlang2(ts, V, ti, to, gf), ts))
    imp2_err = abs(imp2_num - imp_ex) / abs(imp_ex)
    assert imp2_err < 1e-5
    f2_ex = float(exact_f_fw_erlang2(600.0, V, ti, to, gf))
    rk4_k2_rows = []
    for dt in [20.0, 10.0, 5.0, 2.5, 1.25]:
        f2_rk = rk4_f_fw_erlang2(600.0, dt, V, ti, to, gf)
        rk4_k2_rows.append(dict(dt=dt, F_rk4=float(f2_rk), F_exact=f2_ex, abs_err=float(abs(f2_rk - f2_ex))))
    assert rk4_k2_rows[-1]["abs_err"] < 1e-12
    erlang2_slow = []
    for tb_test in [2000.0, 5000.0, 10000.0, 50000.0, 200000.0]:
        ti2 = 0.5 * tb_test
        t_s2 = float(brentq(
            lambda t: float(Fa * (1.0 - (1.0 + t / ti2) * np.exp(-t / ti2)) + exact_f_fw_erlang2(t, V, tb_test, 50.0, gf)),
            10.0, 50000.0, xtol=1e-6,
        ))
        erlang2_slow.append(dict(
            tau_bar=tb_test, t_star_exact=t_s2, t_star_asymp_2Tfw=float(2.0 * t_slow_asymp),
            ratio_to_Tfw=float(t_s2 / t_slow_asymp),
            rel_err_to_2Tfw=float(abs(t_s2 - 2.0 * t_slow_asymp) / (2.0 * t_slow_asymp)),
        ))

    # 5. Transient warming / centennial-ramp onset sensitivity check (RK4, dt=1 yr)
    def _sim_transient_onset(mode, dt=1.0, tmax=8000.0):
        n_s = int(tmax / dt)
        v_s, f_s, prev_fn, saw_neg, t_c = 0.0, 0.0, 0.0, False, None
        for k_s in range(n_s):
            def deriv(t_v, st):
                vv, ff = st
                if mode == "step_exp":
                    w_t = 1.0
                elif mode == "twobox_abrupt":
                    w_t = 1.0 - 0.6 * np.exp(-t_v / 4.0) - 0.4 * np.exp(-t_v / 250.0)
                elif mode == "ramp_100yr":
                    w_t = min(t_v / 100.0, 1.0)
                elif mode == "ramp_140yr":
                    w_t = min(t_v / 140.0, 1.0)
                else:
                    w_raw = min(t_v / 140.0, 1.0)
                    w_t = max(w_raw - 1.0 / 3.0, 0.0) / (2.0 / 3.0)
                dv = w_t * (V - vv) / ti
                df = (-gf * C_SV * dv - ff) / 250.0
                return dv, df
            tk = k_s * dt
            k1 = deriv(tk, (v_s, f_s))
            k2 = deriv(tk + 0.5 * dt, (v_s + 0.5 * dt * k1[0], f_s + 0.5 * dt * k1[1]))
            k3 = deriv(tk + 0.5 * dt, (v_s + 0.5 * dt * k2[0], f_s + 0.5 * dt * k2[1]))
            k4 = deriv(tk + dt, (v_s + dt * k3[0], f_s + dt * k3[1]))
            v_s += (dt / 6.0) * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
            f_s += (dt / 6.0) * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
            fn = Fa * (v_s / V) + f_s
            if fn < -1e-6:
                saw_neg = True
            if saw_neg and prev_fn <= 0.0 and fn > 0.0 and t_c is None:
                t_c = tk + dt * (-prev_fn / (fn - prev_fn))
            prev_fn = fn
        return float(t_c)

    transient_onset = {
        m_k: _sim_transient_onset(m_k)
        for m_k in ["step_exp", "twobox_abrupt", "ramp_100yr", "ramp_140yr", "ramp_140yr_thresh_2K_of_6K"]
    }

    return dict(
        impulse_rel_err=float(imp_err),
        slow_limit_theorem=slow_check,
        rk4_convergence=rk4_rows,
        equal_tau_rel_diff=float(abs(f_eq - f_near) / abs(f_eq)),
        erlang2_impulse_rel_err=float(imp2_err),
        erlang2_rk4_convergence=rk4_k2_rows,
        erlang2_slow_limit_theorem=erlang2_slow,
        transient_warming_onset_check=transient_onset,
    )


def run_scenarios(val):
    """Run conditional equilibrium scaling (Part I-anchored & lit-amplified) + illustrative crossover sweeps."""
    t_eval = np.array([100.0, 200.0, 300.0, 500.0, 1000.0, 2000.0, 3000.0, 5000.0, 10000.0])

    # Pull Part I ESM measurements directly into the sampling engine
    r_gris_lo, r_gris_hi = val["esm_r_mask"]["GrIS"]
    r_ais_lo, r_ais_hi = val["esm_r_mask"]["AIS"]
    s_gris = val["cesm2_gris_rsdt_mean_Wm2"]
    s_ais_lo = val["cesm2_ais_ice_rsdt_mean_Wm2"]
    s_ais_hi = val["cesm2_ais_le63S_rsdt_mean_Wm2"]

    scenarios = {
        "SSP245_2p5K": dict(
            dT_eq=2.5,
            desc="Stabilized ~2.5 K warming: partial GrIS (1.5-4.0 m SLE) + partial/full WAIS (1.5-3.3 m SLE), EAIS stable",
            V_gris=(1.5, 4.0), V_wais=(1.5, 3.3), V_eais=(0.0, 0.0),
        ),
        "SSP585_6K": dict(
            dT_eq=6.0,
            desc="Sustained ~6 K warming (4xCO2/SSP5-8.5): near-complete GrIS (5.5-7.4 m) + WAIS (2.8-3.3 m), EAIS stable (Yun & Timmermann 2026)",
            V_gris=(5.5, 7.4), V_wais=(2.8, 3.3), V_eais=(0.0, 0.0),
        ),
        "Extreme_11K_EAIS": dict(
            dT_eq=11.0,
            desc="Extreme ~11 K warming: full GrIS (7.4 m) + WAIS (3.3 m) + partial-to-major EAIS retreat (15-45 m SLE)",
            V_gris=(7.4, 7.4), V_wais=(3.3, 3.3), V_eais=(15.0, 45.0),
        ),
        "Extreme_11K_noEAIS": dict(
            dT_eq=11.0,
            desc="Counterfactual ~11 K warming with EAIS stabilized (Yun & Timmermann 2026 abstract)",
            V_gris=(7.4, 7.4), V_wais=(3.3, 3.3), V_eais=(0.0, 0.0),
        ),
    }

    def sample_ensemble(N, sc, albedo_mode="part1_anchored", beta=1.0, include_eff=True,
                        gamma_scales=(1.0,), onset_order=1, seed=20261225):
        """Sample equilibrium albedo and illustrative freshwater-to-albedo trajectories.

        onset_order=1: immediate-peak exponential V_1(t) = V_inf*(1 - exp(-t/tau_bar)).
        onset_order=2: delayed-peak Erlang-2 V_2(t) = V_inf*[1 - (1 + t/ti)*exp(-t/ti)]
                       with identical mean retreat time tau_bar = 2*ti (q(0)=0, peak at ti).
        Because F_fw(t) is strictly linear in gamma_fw, passing multiple gamma_scales
        reuses the exact same exponential draws and time-grid evaluations at negligible cost.
        """
        assert onset_order in (1, 2)
        r = np.random.default_rng(seed)
        Vg = r.uniform(sc["V_gris"][0], sc["V_gris"][1], N)
        Vw = r.uniform(sc["V_wais"][0], sc["V_wais"][1], N)
        has_eais = sc["V_eais"][1] > 0.0
        Ve = r.uniform(sc["V_eais"][0], sc["V_eais"][1], N) if has_eais else np.zeros(N)

        if albedo_mode == "part1_anchored":
            rg = r.uniform(r_gris_lo, r_gris_hi, N)
            ra = r.uniform(r_ais_lo, r_ais_hi, N)
            sa = r.uniform(s_ais_lo, s_ais_hi, N)
            dag = r.uniform(0.30, 0.55, N)
            daw = r.uniform(0.25, 0.65, N)
            dae = r.uniform(0.50, 0.65, N) if has_eais else np.zeros(N)
            fa_g = Vg * albedo_forcing_formula(A_PER_SLE_GRIS, s_gris, dag, r.uniform(0.76, 0.82, N), rg)
            fa_w = Vw * albedo_forcing_formula(A_PER_SLE_WAIS, sa, daw, r.uniform(0.78, 0.82, N), ra)
            fa_e = Ve * albedo_forcing_formula(A_PER_SLE_EAIS, sa, dae, r.uniform(0.78, 0.82, N), ra) if has_eais else np.zeros(N)
        elif albedo_mode == "lit_amplified":
            p1 = val["part1_direct_per_mSLE_Wm2"]
            fa_g = Vg * r.uniform(p1["GrIS"][0], 0.0308, N)
            fa_w = Vw * r.uniform(p1["WAIS"][0], p1["WAIS"][1], N)
            fa_e = Ve * r.uniform(p1["EAIS"][0], 1.84 / 58.0, N) if has_eais else np.zeros(N)
        else:
            raise ValueError(albedo_mode)

        mult = r.uniform(0.45, 1.15, N) if include_eff else np.ones(N)
        gf_g = r.uniform(0.5, 4.5, N)
        gf_a = r.uniform(1.5, 7.5, N)
        tau_o = r.uniform(100.0, 500.0, N)
        # tau_g, tau_w, tau_e are mean retreat timescales tau_bar (scale ti = tau_bar / onset_order)
        tau_g = r.uniform(1000.0, 5000.0, N) / onset_order
        tau_w = r.uniform(300.0, 1500.0, N) / onset_order
        tau_e = (r.uniform(2000.0, 8000.0, N) if has_eais else np.full(N, 5000.0)) / onset_order

        dT = sc["dT_eq"]
        lam_alb_t = np.zeros((N, len(t_eval)))
        lam_fw1_t = np.zeros((N, len(t_eval)))
        lam_inf = mult * (fa_g + fa_w + fa_e) / dT

        tg = np.geomspace(10.0, 40000.0, 650)
        idx_grid = np.arange(len(tg))[None, :]
        t_stars = {gsc: np.full(N, np.nan) for gsc in gamma_scales}
        need_tg = any(gsc > 0.0 for gsc in gamma_scales)

        for s0 in range(0, N, 4000):
            s1 = min(s0 + 4000, N)
            sl = slice(s0, s1)

            def eval_mat(tvec):
                T_m = tvec[None, :]
                eg = np.exp(-T_m / tau_g[sl, None])
                ew = np.exp(-T_m / tau_w[sl, None])
                eo = np.exp(-T_m / tau_o[sl, None])

                def v_frac(ti, ei):
                    if onset_order == 1:
                        return 1.0 - ei
                    return np.maximum(1.0 - (1.0 + T_m / ti[:, None]) * ei, 0.0)

                def ff_from_exp(Vi, ti, ei, gf):
                    d_tau = ti - tau_o[sl]
                    near = np.abs(d_tau) < 1e-3
                    safe = np.where(near, 1.0, d_tau)
                    A = (-gf * C_SV * Vi)[:, None]
                    if onset_order == 1:
                        val_diff = A * (ei - eo) / safe[:, None]
                        if np.any(near):
                            val_eq = A * (T_m / (ti[:, None] ** 2)) * ei
                            return np.where(near[:, None], val_eq, val_diff)
                        return val_diff
                    else:
                        val_diff = A * (
                            T_m * ei / (ti[:, None] * safe[:, None])
                            - tau_o[sl, None] * (ei - eo) / (safe[:, None] ** 2)
                        )
                        if np.any(near):
                            val_eq = A * ((T_m ** 2) / (2.0 * (ti[:, None] ** 3))) * ei
                            return np.where(near[:, None], val_eq, val_diff)
                        return val_diff

                vg_f = v_frac(tau_g[sl], eg)
                vw_f = v_frac(tau_w[sl], ew)
                if beta == 1.0:
                    fa = mult[sl, None] * (fa_g[sl, None] * vg_f + fa_w[sl, None] * vw_f)
                else:
                    fa = mult[sl, None] * (fa_g[sl, None] * (vg_f ** beta) + fa_w[sl, None] * (vw_f ** beta))
                ff = ff_from_exp(Vg[sl], tau_g[sl], eg, gf_g[sl]) + ff_from_exp(Vw[sl], tau_w[sl], ew, gf_a[sl])
                if has_eais:
                    ee = np.exp(-T_m / tau_e[sl, None])
                    ve_f = v_frac(tau_e[sl], ee)
                    fa += mult[sl, None] * fa_e[sl, None] * (ve_f if beta == 1.0 else (ve_f ** beta))
                    ff += ff_from_exp(Ve[sl], tau_e[sl], ee, gf_a[sl])
                return fa, ff

            fa_ev, ff_ev = eval_mat(t_eval)
            lam_alb_t[sl] = fa_ev / dT
            lam_fw1_t[sl] = ff_ev / dT

            if not need_tg:
                for gsc in gamma_scales:
                    t_stars[gsc][sl] = 0.0
                continue

            fa_g2, ff_g2 = eval_mat(tg)
            for gsc in gamma_scales:
                if gsc <= 0.0:
                    t_stars[gsc][sl] = 0.0
                    continue
                fn_g2 = fa_g2 + gsc * ff_g2
                neg_mask = fn_g2 < 0.0
                has_neg = neg_mask.any(axis=1)
                first_neg = np.argmax(neg_mask, axis=1)
                pos_after_mask = (idx_grid > first_neg[:, None]) & (fn_g2 > 0.0)
                has_pos_after = has_neg & pos_after_mask.any(axis=1)
                j_arr = np.argmax(pos_after_mask, axis=1)
                t_chunk = np.where(has_neg, np.inf, 0.0)
                ok_rows = np.where(has_pos_after)[0]
                if len(ok_rows) > 0:
                    jj = j_arr[ok_rows]
                    f0 = fn_g2[ok_rows, jj - 1]
                    f1 = fn_g2[ok_rows, jj]
                    frac = -f0 / (f1 - f0)
                    t_chunk[ok_rows] = tg[jj - 1] * ((tg[jj] / tg[jj - 1]) ** frac)
                t_stars[gsc][sl] = t_chunk

        def qstats(arr):
            fin = arr[np.isfinite(arr)]
            if len(fin) == 0:
                return None
            return dict(
                med=float(np.median(fin)),
                p17=float(np.percentile(fin, 17)),
                p83=float(np.percentile(fin, 83)),
                p025=float(np.percentile(fin, 2.5)),
                p975=float(np.percentile(fin, 97.5)),
            )

        out_by_scale = {}
        for gsc in gamma_scales:
            lam_t = lam_alb_t + gsc * lam_fw1_t
            ts_arr = t_stars[gsc]
            out_by_scale[gsc] = dict(
                N=int(N), albedo_mode=albedo_mode, beta=float(beta),
                include_eff=bool(include_eff), gamma_fw_scale=float(gsc),
                lam_inf=qstats(lam_inf),
                t_eval=t_eval.tolist(),
                lam_net_t={str(int(tv)): qstats(lam_t[:, k]) for k, tv in enumerate(t_eval)},
                lam_alb_t={str(int(tv)): qstats(lam_alb_t[:, k]) for k, tv in enumerate(t_eval)},
                lam_fw_t={str(int(tv)): qstats(gsc * lam_fw1_t[:, k]) for k, tv in enumerate(t_eval)},
                frac_negative={str(int(tv)): float(np.mean(lam_t[:, k] < 0.0)) for k, tv in enumerate(t_eval)},
                t_star=qstats(ts_arr),
                frac_never_cross=float(np.mean(~np.isfinite(ts_arr))),
            )
            # Spearman rank-variance decomposition on primary Part I-anchored 1x runs
            if albedo_mode == "part1_anchored" and include_eff and beta == 1.0 and onset_order == 1 and gsc == 1.0:
                p_list = [
                    ("mult_oro_eff", mult), ("r_mask_GrIS_part1", rg), ("r_mask_AIS_part1", ra),
                    ("d_alpha_GrIS", dag), ("d_alpha_WAIS", daw), ("d_alpha_EAIS", dae),
                    ("gamma_fw_NH_assumed", gf_g), ("gamma_fw_SH_assumed", gf_a),
                    ("tau_o_assumed", tau_o), ("tau_GrIS_assumed", tau_g), ("tau_WAIS_assumed", tau_w),
                    ("V_GrIS_scen", Vg), ("V_WAIS_scen", Vw), ("V_EAIS_scen", Ve),
                    ("tau_EAIS_assumed", tau_e),
                ]
                fin_ts = np.isfinite(ts_arr)
                v_lam, v_ts = {}, {}
                for pname, parr in p_list:
                    if (np.max(parr) - np.min(parr)) > 1e-12:
                        rl = float(stats.spearmanr(parr, lam_inf).statistic)
                        rt = float(stats.spearmanr(parr[fin_ts], ts_arr[fin_ts]).statistic)
                        v_lam[pname] = dict(spearman_rho=rl, rho_sq=rl ** 2)
                        v_ts[pname] = dict(spearman_rho=rt, rho_sq=rt ** 2)
                out_by_scale[gsc]["rank_variance_decomposition"] = dict(
                    lam_inf=dict(sorted(v_lam.items(), key=lambda kv: -kv[1]["rho_sq"])),
                    illustrative_t_star=dict(sorted(v_ts.items(), key=lambda kv: -kv[1]["rho_sq"])),
                )
        return out_by_scale[gamma_scales[0]] if len(gamma_scales) == 1 else out_by_scale

    out_sc = {}
    g_scales = (0.0, 0.25, 0.5, 1.0, 2.0)
    for sname, sc in scenarios.items():
        p1_all = sample_ensemble(40000, sc, albedo_mode="part1_anchored", beta=1.0, include_eff=True, gamma_scales=g_scales)
        p1_dir = sample_ensemble(20000, sc, albedo_mode="part1_anchored", beta=1.0, include_eff=False, gamma_scales=(0.0,))
        lit_all = sample_ensemble(40000, sc, albedo_mode="lit_amplified", beta=1.0, include_eff=True, gamma_scales=g_scales)
        lit_dir = sample_ensemble(20000, sc, albedo_mode="lit_amplified", beta=1.0, include_eff=False, gamma_scales=(0.0,))

        def pack_sweep(d_all):
            return {
                f"x{gsc:g}": dict(
                    t_star=d_all[gsc]["t_star"],
                    frac_neg_1ka=d_all[gsc]["frac_negative"]["1000"],
                    lam_300=d_all[gsc]["lam_net_t"]["300"],
                    lam_1000=d_all[gsc]["lam_net_t"]["1000"],
                )
                for gsc in g_scales
            }

        out_sc[sname] = dict(
            meta=sc,
            part1_anchored_eff=p1_all[1.0],
            part1_anchored_direct=p1_dir,
            lit_amplified_eff=lit_all[1.0],
            lit_amplified_direct=lit_dir,
            illustrative_beta_2_3=sample_ensemble(20000, sc, albedo_mode="part1_anchored", beta=2.0 / 3.0, include_eff=True, gamma_scales=(1.0,)),
            illustrative_beta_4_3=sample_ensemble(20000, sc, albedo_mode="part1_anchored", beta=4.0 / 3.0, include_eff=True, gamma_scales=(1.0,)),
            illustrative_erlang2_eff=sample_ensemble(20000, sc, albedo_mode="part1_anchored", beta=1.0, include_eff=True, gamma_scales=(1.0,), onset_order=2),
            illustrative_gamma_fw_sweep_part1=pack_sweep(p1_all),
            illustrative_gamma_fw_sweep_lit=pack_sweep(lit_all),
        )

    # MC convergence table on SSP585_6K (part1_anchored, including refinement beyond N=40k -> 80k)
    mc_conv = []
    for N_test in [5000, 10000, 20000, 40000, 80000]:
        r = sample_ensemble(N_test, scenarios["SSP585_6K"], albedo_mode="part1_anchored",
                            beta=1.0, include_eff=True, gamma_scales=(1.0,), seed=20261225 + N_test)
        mc_conv.append(dict(
            N=N_test,
            t_star_med=r["t_star"]["med"], t_star_p17=r["t_star"]["p17"], t_star_p83=r["t_star"]["p83"],
            lam_1000_med=r["lam_net_t"]["1000"]["med"],
            lam_inf_med=r["lam_inf"]["med"],
        ))

    # Prior-shape robustness on conditional equilibrium dlam_ice_inf: Beta(2,2) peaked vs Uniform (N=40k)
    def _draw_b22(rng, lo, hi, N):
        return np.full(N, lo) if hi <= lo else lo + (hi - lo) * rng.beta(2.0, 2.0, N)

    prior_sens = {}
    for sname, sc in scenarios.items():
        rng_b = np.random.default_rng(20261227)
        Nb = 40000
        Vg_b = _draw_b22(rng_b, *sc["V_gris"], Nb)
        Vw_b = _draw_b22(rng_b, *sc["V_wais"], Nb)
        has_e = sc["V_eais"][1] > 0.0
        Ve_b = _draw_b22(rng_b, *sc["V_eais"], Nb) if has_e else np.zeros(Nb)
        rg_b = _draw_b22(rng_b, r_gris_lo, r_gris_hi, Nb)
        ra_b = _draw_b22(rng_b, r_ais_lo, r_ais_hi, Nb)
        sa_b = _draw_b22(rng_b, s_ais_lo, s_ais_hi, Nb)
        fg_b = Vg_b * albedo_forcing_formula(A_PER_SLE_GRIS, s_gris, _draw_b22(rng_b, 0.30, 0.55, Nb), _draw_b22(rng_b, 0.76, 0.82, Nb), rg_b)
        fw_b = Vw_b * albedo_forcing_formula(A_PER_SLE_WAIS, sa_b, _draw_b22(rng_b, 0.25, 0.65, Nb), _draw_b22(rng_b, 0.78, 0.82, Nb), ra_b)
        fe_b = Ve_b * albedo_forcing_formula(A_PER_SLE_EAIS, sa_b, _draw_b22(rng_b, 0.50, 0.65, Nb), _draw_b22(rng_b, 0.78, 0.82, Nb), ra_b) if has_e else np.zeros(Nb)
        lam_b = _draw_b22(rng_b, 0.45, 1.15, Nb) * (fg_b + fw_b + fe_b) / sc["dT_eq"]
        prior_sens[sname] = dict(
            beta22_med=float(np.median(lam_b)),
            beta22_p17=float(np.percentile(lam_b, 17)),
            beta22_p83=float(np.percentile(lam_b, 83)),
            uniform_med=out_sc[sname]["part1_anchored_eff"]["lam_inf"]["med"],
        )
    return out_sc, mc_conv, prior_sens


def main():
    with open(COUPLED_JSON) as f:
        coupled = json.load(f)
    val = validate_radiative_formula(coupled)
    conv = convergence_and_limits()
    sc_out, mc_conv, prior_sens = run_scenarios(val)

    input_provenance = dict(
        from_part1_esms=dict(
            r_mask_GrIS=val["esm_r_mask"]["GrIS"],
            r_mask_AIS=val["esm_r_mask"]["AIS"],
            mean_rsdt_GrIS_Wm2=val["cesm2_gris_rsdt_mean_Wm2"],
            mean_rsdt_AIS_Wm2=[val["cesm2_ais_ice_rsdt_mean_Wm2"], val["cesm2_ais_le63S_rsdt_mean_Wm2"]],
        ),
        assumed_external_inputs=dict(
            d_alpha=dict(GrIS=[0.30, 0.55], WAIS=[0.25, 0.65], EAIS=[0.50, 0.65]),
            T_atm=dict(GrIS=[0.76, 0.82], AIS=[0.78, 0.82]),
            oro_cloud_efficacy_mult=[0.45, 1.15],
            gamma_fw_effective_Wm2_per_Sv=dict(
                NH=[0.5, 4.5], SH=[1.5, 7.5],
                note="Assumed literature effective surface-cooling ranges (passive OHU cooling + radiative); NOT computed from Part I and NOT pure TOA radiative feedback.",
            ),
            tau_o_yr=[100.0, 500.0],
            tau_i_yr=dict(GrIS=[1000.0, 5000.0], WAIS=[300.0, 1500.0], EAIS=[2000.0, 8000.0]),
        ),
    )

    res = dict(
        c_Sv_yr_per_mSLE=C_SV,
        earth_area_Mkm2=A_EARTH_MKM2,
        input_provenance=input_provenance,
        illustrative_crossover_disclaimer=(
            "Crossover times t_* and transient trajectories in this file are ILLUSTRATIONS of assumed "
            "literature freshwater cooling inputs (which combine passive ocean-heat-uptake cooling "
            "with radiative freshwater responses, unlike Part I's pure TOA radiative feedback) — NOT "
            "empirical constraints derived from Part I."
        ),
        radiative_validation=val,
        convergence_and_limits=conv,
        scenarios=sc_out,
        prior_shape_sensitivity_beta22=prior_sens,
        mc_convergence_ssp585=mc_conv,
    )
    with open(OUT_JSON, "w") as f:
        json.dump(res, f, indent=2)

    print("=== FIRST-PRINCIPLES RADIATIVE VALIDATION (ANCHORED TO PART I r_mask & rsdt) ===")
    print("  Part I direct per-m-SLE (W m^-2 / m):", {k: [round(x, 4) for x in v] for k, v in val["part1_direct_per_mSLE_Wm2"].items()})
    print("  LGM formula:", [round(x, 2) for x in val["lgm_check"]["formula_range_Wm2"]], "vs Booth 3.7±0.4, ZP21 3.2")
    print("  AIS direct :", [round(x, 2) for x in val["ais_full_check"]["direct_formula_range_Wm2"]], "vs Goldner alb-only [1.70,1.84], alb+oro [0.88,1.69]")
    print("  GrIS full  :", [round(x, 3) for x in val["gris_check"]["full_gris_1p71Mkm2_direct_Wm2"]], "vs 0.0308*7.4 =", round(val["gris_check"]["booth_scaling_0p0308x7p4_Wm2"], 3))

    print("\n=== CONDITIONAL EQUILIBRIUM FEEDBACK dlambda_ice_inf (W m^-2 K^-1) ===")
    for sn, obj in sc_out.items():
        p1 = obj["part1_anchored_eff"]["lam_inf"]
        p1d = obj["part1_anchored_direct"]["lam_inf"]
        lt = obj["lit_amplified_eff"]["lam_inf"]
        print(f"  {sn:20s}: Part1+eff={p1['med']:+.3f} [{p1['p17']:+.3f},{p1['p83']:+.3f}] (95%: {p1['p025']:+.3f},{p1['p975']:+.3f}) | Part1 direct={p1d['med']:+.3f} | Lit-amp sens+eff={lt['med']:+.3f} [{lt['p17']:+.3f},{lt['p83']:+.3f}] (95%: {lt['p025']:+.3f},{lt['p975']:+.3f})")

    print("\n=== ILLUSTRATIVE CROSSOVER SENSITIVITY TO ASSUMED gamma_fw & ONSET SHAPE (NOT A CONSTRAINT) ===")
    for sn, obj in sc_out.items():
        sw1 = obj["illustrative_gamma_fw_sweep_part1"]
        sw2 = obj["illustrative_gamma_fw_sweep_lit"]
        e2 = obj["illustrative_erlang2_eff"]["t_star"]
        print(f"  {sn:20s} [Part1 k=1]: 0x={sw1['x0']['t_star']['med']:.0f}, 0.25x={sw1['x0.25']['t_star']['med']:.0f}, 0.5x={sw1['x0.5']['t_star']['med']:.0f}, 1x={sw1['x1']['t_star']['med']:.0f}, 2x={sw1['x2']['t_star']['med']:.0f} yr | Erlang-2 (1x, same tau_bar)={e2['med']:.0f} [{e2['p17']:.0f},{e2['p83']:.0f}] yr")
        print(f"  {sn:20s} [Lit   k=1]: 0x={sw2['x0']['t_star']['med']:.0f}, 0.25x={sw2['x0.25']['t_star']['med']:.0f}, 0.5x={sw2['x0.5']['t_star']['med']:.0f}, 1x={sw2['x1']['t_star']['med']:.0f}, 2x={sw2['x2']['t_star']['med']:.0f} yr")

    print("\n=== MC CONVERGENCE (SSP585_6K, Part1-anchored) ===")
    for r in mc_conv:
        print(f"  N={r['N']:6d}: t*={r['t_star_med']:.1f} [{r['t_star_p17']:.1f},{r['t_star_p83']:.1f}]  lam_inf={r['lam_inf_med']:+.4f}")
    print("Saved:", OUT_JSON)


if __name__ == "__main__":
    main()

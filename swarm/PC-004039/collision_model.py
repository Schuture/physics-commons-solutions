"""Coupled collisional-growth + ejecta + wind ODE and stochastic Poisson-chain MC.

Key physical & numerical features:
- Two-layer stellar structure [m_he, m_env, m_gain, m_coll, m_wind] tracking convective
  helium-core buildup (f_he0 = 0.56 from PARSEC v2.0, Costa+2025 Tables F.1-F.2) and
  hydrogen-envelope stripping during both main sequence (MS) and post-MS core-He burning
  (CHeB, tau_he = 0.35 Myr, Wolf-Rayet winds from Costa+2021 Eqs. 1-3 = Sander+2019 + Vink 2015).
- Smooth Spitzer mass-segregation dynamical gate f_seg(Sigma_h) suppressing runaway supply
  when t_seg(Sigma_h) exceeds the massive-star MS lifetime.
- Exact event-driven solve_ivp handling of both m_env = 0 (envelope stripping) and
  Filippov sliding mode at the Rantala+2026 Appendix B >600 M_sun wind-boost cliff.
- Exact mass bookkeeping satisfying |(m_he + m_env) - (m0 + m_gain - m_coll - m_wind)| <= 1e-10 M_sun.
"""
import numpy as np
from scipy.integrate import solve_ivp

from vms_physics import (
    DEFAULT_F_HE0,
    DEFAULT_TAU_HE_MYR,
    classify_remnant_fate,
    coll_loss_fraction_single,
    eff_ejecta_per_gained,
    spitzer_seg_factor,
    stellar_radius_rsun,
    wind_mdot,
    wr_costa21_mdot,
)


def supply_rate_msun_yr(t_myr, m_msun, Z_rel, Sigma_h, M_cl=1.5e5, params=None,
                        f_R=1.0, radius_mode="bifrost", t_life_myr=3.5,
                        use_seg_gate=True):
    """Collisional mass-gain rate m_dot_gain [M_sun / yr] (before ejecta/wind)."""
    if params is None:
        params = {}
    A_seg = params.get("A_seg", 2.885e-3)
    alpha_S = params.get("alpha_Sigma", 0.876)
    alpha_M = params.get("alpha_M", 0.0)
    t_dec = params.get("t_dec", 0.50)
    p_dec = params.get("p_dec", 1.1)
    t_seg = params.get("t_seg", 0.08)
    t_on = params.get("t_on", 0.0)
    gamma_R = params.get("gamma_R", 0.0)
    gamma_m = params.get("gamma_m", 0.0)
    use_foc_sat = params.get("use_foc_sat", False)
    foc_norm = params.get("foc_norm", 1.0)
    late_r_boost = params.get("late_r_boost", False)
    t_seg_hd9 = params.get("t_seg_hd9", 0.09)
    t_crit_seg = params.get("t_crit_seg", 2.5)
    gate_flag = params.get("use_seg_gate", use_seg_gate)
    if params.get("spitzer_delay", False):
        t_sp = t_seg_hd9 * (max(float(Sigma_h), 1.0) / 3.15e6) ** (-0.75)
        t_on = params.get("k_on_seg", 1.0) * t_sp
        if params.get("scale_tdec_seg", False):
            t_dec = params.get("t_dec_hd9", 0.50) * (max(float(Sigma_h), 1.0) / 3.15e6) ** (-0.75)

    if t_myr < t_on or A_seg <= 0.0:
        return 0.0
    t_eff = max(t_myr - t_on, 0.0)
    ramp = 1.0 - np.exp(-(t_eff / max(t_seg, 1e-4)) ** 2) if t_seg > 0 else 1.0
    decay = (1.0 + t_eff / max(t_dec, 1e-4)) ** (-p_dec)
    f_seg = float(spitzer_seg_factor(Sigma_h, t_seg_hd9=t_seg_hd9, t_crit_myr=t_crit_seg)) if gate_flag else 1.0
    dot_seg = (
        f_seg
        * A_seg
        * (Sigma_h / 2.943e5) ** alpha_S
        * (M_cl / 1.5e5) ** alpha_M
        * decay
        * ramp
    )

    if gamma_R == 0.0 and gamma_m == 0.0 and not use_foc_sat and not late_r_boost:
        return dot_seg

    r_star = stellar_radius_rsun(m_msun, Z_rel, f_R=f_R, mode=radius_mode,
                                 t_myr=t_myr, t_life_myr=t_life_myr)
    if late_r_boost:
        r_ref = stellar_radius_rsun(m_msun, Z_rel, f_R=1.0, mode="bifrost")
    else:
        r_ref = stellar_radius_rsun(1000.0, 0.10, f_R=1.0, mode="bifrost")
    r_fac = (r_star / max(r_ref, 1e-12)) ** gamma_R if gamma_R != 0.0 else 1.0
    m_fac = (max(m_msun, 1.0) / 1000.0) ** gamma_m if gamma_m != 0.0 else 1.0

    if use_foc_sat:
        dot_foc = foc_norm * dot_seg * (r_star / r_ref) * (max(m_msun, 1.0) / 1000.0)
        return (dot_seg * dot_foc) / max(dot_seg + dot_foc, 1e-30)
    return dot_seg * r_fac * m_fac


def _split_core_env_rates(dm_acc_yr, w_yr, m_env, f_he0, env_pinned_zero):
    """Exact two-layer (m_he, m_env) mass-transfer rates [M_sun/yr].

    Accretion adds f_he0*dm_acc to the convective core and (1-f_he0)*dm_acc to the H envelope.
    Winds strip the H envelope first; once m_env == 0 (env_pinned_zero=True) and net envelope
    rate <= 0, m_env remains identically 0 and residual wind erodes the exposed He core.
    Guarantees d(m_he + m_env)/dt == dm_acc_yr - w_yr identically!
    """
    dm_env_try = (1.0 - f_he0) * dm_acc_yr - w_yr
    if env_pinned_zero and dm_env_try <= 0.0:
        return dm_acc_yr - w_yr, 0.0
    return f_he0 * dm_acc_yr, dm_env_try


def integrate_vms_ode(Z_rel, Sigma_h, M_cl=1.5e5, m0=130.0, t_life_myr=3.5,
                      params=None, wind_law="vink18", f_wind=1.0, m_boost_min=0.0,
                      mdot_cap=np.inf, C_ej=0.3, ej_mode="both", m2_eff=40.0,
                      f_R=1.0, radius_mode="bifrost",
                      gieles_z_exp=0.0, gieles_f=3.0, gieles_a=2.6,
                      res_cap_frac=0.5, rtol=1e-9, atol=1e-11, n_out=200,
                      record_history=False, const_supply_yr=None,
                      f_he0=DEFAULT_F_HE0, tau_he_myr=DEFAULT_TAU_HE_MYR,
                      use_seg_gate=True, wr_on_ms=False, cap_wr=False):
    """Integrate two-layer [m_he, m_env, m_gain, m_coll, m_wind] over [0, t_life_myr].

    Phase 1 ([0, t_ms], t_ms = max(t_life_myr - tau_he_myr, 0)):
      MS collisional growth + ejecta + MS wind, with exact event handling for m_env = 0
      and exact Filippov sliding mode at m = m_boost_min (if m_boost_min > 0 and f_wind != 1).
    Phase 2 ([t_ms, t_life_myr], if tau_he_myr > 0):
      Post-MS core-He burning (CHeB / WR) with zero collisional supply and wind
      max(wind_ms, wr_costa21) across WN (first half) and WCO (second half) stages.
      Set tau_he_myr=0.0, use_seg_gate=False for single-phase / analytic-limit benchmarks.
    """
    t_he = max(0.0, min(float(tau_he_myr), float(t_life_myr)))
    t_ms = float(t_life_myr) - t_he
    t_eval_global = np.linspace(0.0, t_life_myr, n_out) if record_history else None
    has_jump = (
        m_boost_min > 0.0
        and abs(f_wind - 1.0) > 1e-12
        and wind_law in ("vink18", "vink18_capped", "sabhahit_kink")
    )

    m_floor = 5.0 if t_he > 0.0 else 10.0
    tol_env = 1e-8
    tol_m = 1e-7 * max(1.0, m_boost_min)
    ode_method = "RK45"
    step_cap_ms = max(t_ms / 50.0, 1e-4) if record_history else max(t_ms / 15.0, 1e-3)

    # State y = [m_he, m_env, m_gain, m_coll, m_wind]
    y = np.array([f_he0 * float(m0), (1.0 - f_he0) * float(m0), 0.0, 0.0, 0.0], dtype=float)
    t = 0.0
    m_max = float(m0)
    t_max = 0.0
    hist_t, hist_y = ([0.0], [y.copy()]) if record_history else (None, None)

    def ms_rates(ti, yi, side_above=None, env_zero=False):
        m_he, m_env, mg, mc, mw = yi
        m_tot = max(m_he + m_env, 1.0)
        if const_supply_yr is not None:
            g_yr = float(const_supply_yr)
        elif mg >= res_cap_frac * M_cl:
            g_yr = 0.0
        else:
            g_yr = float(supply_rate_msun_yr(ti, m_tot, Z_rel, Sigma_h, M_cl, params,
                                             f_R=f_R, radius_mode=radius_mode,
                                             t_life_myr=t_life_myr, use_seg_gate=use_seg_gate))
        eps = float(eff_ejecta_per_gained(m_tot, m2_eff, C=C_ej, mode=ej_mode))
        c_yr = eps * g_yr
        mw_arg = m_tot
        if side_above is not None:
            fw_eff = f_wind if bool(side_above) else 1.0
            mb_eff = 0.0
        else:
            fw_eff, mb_eff = f_wind, m_boost_min
        t_frac = min(ti / max(t_ms, 1e-6), 1.0)
        x_bar = 0.70 * (max(m_env, 0.0) + max(1.0 - t_frac, 0.0) * max(m_he, 0.0)) / max(m_he + m_env, 1.0)
        w_ms = float(wind_mdot(mw_arg, Z_rel, law=wind_law, f_wind=fw_eff,
                               m_boost_min=mb_eff, mdot_cap=mdot_cap,
                               f_R=f_R, gieles_z_exp=gieles_z_exp,
                               gieles_f=gieles_f, gieles_a=gieles_a, X_bar=x_bar))
        if wr_on_ms and env_zero:
            w_wr = float(wr_costa21_mdot(max(m_he, 1.0), Z_rel, stage="WN"))
            if cap_wr and wind_law == "vink18_capped":
                w_wr = min(w_wr, mdot_cap)
            w_yr = max(w_ms, w_wr)
        else:
            w_yr = w_ms
        dm_acc = g_yr - c_yr
        d_he, d_env = _split_core_env_rates(dm_acc, w_yr, m_env, f_he0, env_zero)
        s = 1e6
        return np.array([d_he * s, d_env * s, g_yr * s, c_yr * s, w_yr * s])

    def _record(sol):
        nonlocal m_max, t_max
        if len(sol.t) == 0:
            return
        m_arr = sol.y[0] + sol.y[1]
        idx_m = int(np.argmax(m_arr))
        if m_arr[idx_m] > m_max:
            m_max = float(m_arr[idx_m])
            t_max = float(sol.t[idx_m])
        if record_history:
            hist_t.extend(sol.t.tolist())
            hist_y.extend(sol.y.T.tolist())

    # ------------------------------------------------------------------
    # PHASE 1: Main-sequence collisional growth [0, t_ms]
    # ------------------------------------------------------------------
    max_segs = 120
    seg = 0
    while t < t_ms - 1e-12 and seg < max_segs:
        seg += 1
        m_tot = y[0] + y[1]
        if m_tot <= m_floor:
            t = t_ms
            break

        # Determine envelope regime (pinned at 0 vs positive)
        env_zero = (y[1] <= tol_env)
        if env_zero:
            # Check if accretion immediately re-opens H envelope
            r_probe = ms_rates(t, [y[0], 0.0, y[2], y[3], y[4]],
                               side_above=(m_tot > m_boost_min) if has_jump else None,
                               env_zero=True)
            if r_probe[1] > 0.0:
                env_zero = False

        if not has_jump:
            def rhs_ms(ti, yi, ez=env_zero):
                return ms_rates(ti, yi, side_above=None, env_zero=ez)

            def ev_floor(ti, yi):
                return (yi[0] + yi[1]) - m_floor
            ev_floor.terminal = True
            ev_floor.direction = -1

            events = [ev_floor]
            if not env_zero:
                def ev_env_hit(ti, yi):
                    return yi[1]
                ev_env_hit.terminal = True
                ev_env_hit.direction = -1
                events.append(ev_env_hit)
            else:
                def ev_env_reopen(ti, yi):
                    r0 = ms_rates(ti, [yi[0], 0.0, yi[2], yi[3], yi[4]], side_above=None, env_zero=False)
                    return r0[1]
                ev_env_reopen.terminal = True
                ev_env_reopen.direction = 1
                events.append(ev_env_reopen)

            t_span_ev = None
            if record_history:
                mask = (t_eval_global > t) & (t_eval_global <= t_ms)
                t_span_ev = np.unique(np.append(t_eval_global[mask], t_ms))
            sol = solve_ivp(rhs_ms, (t, t_ms), y, method=ode_method,
                            rtol=rtol, atol=atol, t_eval=t_span_ev,
                            events=events, max_step=step_cap_ms)
            _record(sol)
            if len(sol.t_events[0]) > 0:
                t = float(sol.t_events[0][0])
                y = sol.y_events[0][0].copy()
                if y[1] < 0.0:
                    y[0] += y[1]
                    y[1] = 0.0
                t = t_ms
                break
            elif len(sol.t_events[1]) > 0:
                t = float(sol.t_events[1][0])
                y = sol.y_events[1][0].copy()
                if not env_zero:
                    # Preserve exact total mass when snapping tiny numerical m_env to 0
                    y[0] += y[1]
                    y[1] = 0.0
                else:
                    y[1] = max(y[1], 0.0)
            else:
                t = float(sol.t[-1])
                y = sol.y[:, -1].copy()
                if env_zero and y[1] < 0.0:
                    y[0] += y[1]
                    y[1] = 0.0
            continue

        # Jump-aware mode at m = m_he + m_env = m_boost_min (Appendix B >600 M_sun cliff)
        at_wall = abs(m_tot - m_boost_min) <= tol_m
        if at_wall:
            r_lo = ms_rates(t, [y[0], y[1], y[2], y[3], y[4]], side_above=False, env_zero=env_zero)
            r_hi = ms_rates(t, [y[0], y[1], y[2], y[3], y[4]], side_above=True, env_zero=env_zero)
            dm_lo = r_lo[0] + r_lo[1]
            dm_hi = r_hi[0] + r_hi[1]
            if dm_lo > 0.0 and dm_hi < 0.0:
                # Filippov sliding mode! Pin m_he + m_env = m_boost_min; w_eff = g - c
                def rhs_slide(ti, yi, ez=env_zero):
                    r0 = ms_rates(ti, yi, side_above=False, env_zero=ez)
                    g_s, c_s = r0[2], r0[3]
                    dm_acc_s = g_s - c_s
                    w_eff_s = dm_acc_s  # keeps dm_tot/dt == 0 exactly!
                    d_he_s, d_env_s = _split_core_env_rates(dm_acc_s, w_eff_s, yi[1], f_he0, ez)
                    return np.array([d_he_s, d_env_s, g_s, c_s, w_eff_s])

                def ev_exit_down(ti, yi, ez=env_zero):
                    rr = ms_rates(ti, yi, side_above=False, env_zero=ez)
                    return rr[0] + rr[1]
                ev_exit_down.terminal = True
                ev_exit_down.direction = -1

                def ev_exit_up(ti, yi, ez=env_zero):
                    rr = ms_rates(ti, yi, side_above=True, env_zero=ez)
                    return rr[0] + rr[1]
                ev_exit_up.terminal = True
                ev_exit_up.direction = 1

                events = [ev_exit_down, ev_exit_up]
                if not env_zero:
                    def ev_env_s(ti, yi):
                        return yi[1]
                    ev_env_s.terminal = True
                    ev_env_s.direction = -1
                    events.append(ev_env_s)

                y_pin = y.copy()
                # Exact mass-conserving snap onto m_boost_min
                dm_snap = m_boost_min - (y_pin[0] + y_pin[1])
                y_pin[0] += dm_snap
                if dm_snap >= 0.0:
                    y_pin[2] += dm_snap
                else:
                    y_pin[4] -= dm_snap

                t_span_ev = None
                if record_history:
                    mask = (t_eval_global > t) & (t_eval_global <= t_ms)
                    t_span_ev = np.unique(np.append(t_eval_global[mask], t_ms))
                sol = solve_ivp(rhs_slide, (t, t_ms), y_pin, method=ode_method,
                                rtol=rtol, atol=atol, t_eval=t_span_ev,
                                events=events, max_step=step_cap_ms)
                _record(sol)
                if len(sol.t_events[0]) > 0:
                    t = float(sol.t_events[0][0])
                    y = sol.y_events[0][0].copy()
                    eps_m = m_boost_min * 2e-6
                    y[0] -= eps_m
                    y[4] += eps_m
                elif len(sol.t_events[1]) > 0:
                    t = float(sol.t_events[1][0])
                    y = sol.y_events[1][0].copy()
                    eps_m = m_boost_min * 2e-6
                    y[0] += eps_m
                    y[2] += eps_m
                elif len(events) > 2 and len(sol.t_events[2]) > 0:
                    t = float(sol.t_events[2][0])
                    y = sol.y_events[2][0].copy()
                    y[0] += y[1]
                    y[1] = 0.0
                else:
                    t = float(sol.t[-1])
                    y = sol.y[:, -1].copy()
                continue
            elif dm_hi >= 0.0:
                side_above = True
                eps_m = max(0.0, m_boost_min * (1.0 + 2e-6) - (y[0] + y[1]))
                y[0] += eps_m
                y[2] += eps_m
            else:
                side_above = False
                eps_m = max(0.0, (y[0] + y[1]) - m_boost_min * (1.0 - 2e-6))
                y[0] -= eps_m
                y[4] += eps_m
        else:
            side_above = bool(m_tot > m_boost_min)

        def rhs_s(ti, yi, sa=side_above, ez=env_zero):
            return ms_rates(ti, yi, side_above=sa, env_zero=ez)

        def ev_wall(ti, yi):
            return (yi[0] + yi[1]) - m_boost_min
        ev_wall.terminal = True
        ev_wall.direction = -1 if side_above else 1

        def ev_floor(ti, yi):
            return (yi[0] + yi[1]) - m_floor
        ev_floor.terminal = True
        ev_floor.direction = -1

        events = [ev_wall, ev_floor]
        if not env_zero:
            def ev_env_h(ti, yi):
                return yi[1]
            ev_env_h.terminal = True
            ev_env_h.direction = -1
            events.append(ev_env_h)

        t_span_ev = None
        if record_history:
            mask = (t_eval_global > t) & (t_eval_global <= t_ms)
            t_span_ev = np.unique(np.append(t_eval_global[mask], t_ms))
        sol = solve_ivp(rhs_s, (t, t_ms), y, method=ode_method,
                        rtol=rtol, atol=atol, t_eval=t_span_ev,
                        events=events, max_step=step_cap_ms)
        _record(sol)
        if len(sol.t_events[0]) > 0:
            t = float(sol.t_events[0][0])
            y = sol.y_events[0][0].copy()
        elif len(sol.t_events[1]) > 0:
            t = float(sol.t_events[1][0])
            y = sol.y_events[1][0].copy()
            t = t_ms
            break
        elif len(events) > 2 and len(sol.t_events[2]) > 0:
            t = float(sol.t_events[2][0])
            y = sol.y_events[2][0].copy()
            y[0] += y[1]
            y[1] = 0.0
        else:
            t = float(sol.t[-1])
            y = sol.y[:, -1].copy()

    m_tams = float(y[0] + y[1])
    mw_at_tams = float(y[4])

    # ------------------------------------------------------------------
    # PHASE 2: Post-MS core-He burning / Wolf-Rayet stripping [t_ms, t_life_myr]
    # ------------------------------------------------------------------
    if t_he > 0.0 and (y[0] + y[1]) > m_floor:
        t_mid_he = t_ms + 0.5 * t_he
        stages = [("WN", t_ms, t_mid_he), ("WCO", t_mid_he, float(t_life_myr))]
        step_cap_he = max(t_he / 20.0, 1e-4)
        for st_name, t_a, t_b in stages:
            t_loc = t_a
            for _sub in range(6):
                if t_loc >= t_b - 1e-12 or (y[0] + y[1]) <= m_floor:
                    break
                env_zero = (y[1] <= tol_env)
                if env_zero and y[1] != 0.0:
                    y[0] += y[1]
                    y[1] = 0.0

                def rhs_he(ti, yi, st=st_name, ez=env_zero):
                    m_tot_i = max(yi[0] + yi[1], 1.0)
                    x_bar_i = 0.70 * max(yi[1], 0.0) / m_tot_i
                    w_ms = float(wind_mdot(m_tot_i, Z_rel, law=wind_law, f_wind=f_wind,
                                           m_boost_min=m_boost_min, mdot_cap=mdot_cap,
                                           f_R=f_R, gieles_z_exp=gieles_z_exp,
                                           gieles_f=gieles_f, gieles_a=gieles_a, X_bar=x_bar_i))
                    w_wr = float(wr_costa21_mdot(max(yi[0], 1.0), Z_rel, stage=st))
                    if cap_wr and wind_law == "vink18_capped":
                        w_wr = min(w_wr, mdot_cap)
                    w_yr = max(w_ms, w_wr)
                    s = 1e6
                    if ez:
                        return np.array([-w_yr * s, 0.0, 0.0, 0.0, w_yr * s])
                    return np.array([0.0, -w_yr * s, 0.0, 0.0, w_yr * s])

                def ev_fl_he(ti, yi):
                    return (yi[0] + yi[1]) - m_floor
                ev_fl_he.terminal = True
                ev_fl_he.direction = -1

                evs = [ev_fl_he]
                if not env_zero:
                    def ev_env_he(ti, yi):
                        return yi[1]
                    ev_env_he.terminal = True
                    ev_env_he.direction = -1
                    evs.append(ev_env_he)

                t_span_ev = None
                if record_history:
                    mask = (t_eval_global > t_loc) & (t_eval_global <= t_b)
                    t_span_ev = np.unique(np.append(t_eval_global[mask], t_b))
                sol = solve_ivp(rhs_he, (t_loc, t_b), y, method=ode_method,
                                rtol=rtol, atol=atol, t_eval=t_span_ev,
                                events=evs, max_step=step_cap_he)
                _record(sol)
                if len(sol.t_events[0]) > 0:
                    y = sol.y_events[0][0].copy()
                    if y[1] < 0.0:
                        y[0] += y[1]
                        y[1] = 0.0
                    t_loc = t_b
                    break
                elif len(evs) > 1 and len(sol.t_events[1]) > 0:
                    t_loc = float(sol.t_events[1][0])
                    y = sol.y_events[1][0].copy()
                    y[0] += y[1]
                    y[1] = 0.0
                else:
                    t_loc = float(sol.t[-1])
                    y = sol.y[:, -1].copy()
                    if env_zero and y[1] < 0.0:
                        y[0] += y[1]
                        y[1] = 0.0

    m_final = float(y[0] + y[1])
    cons_err = abs(m_final - (float(m0) + y[2] - y[3] - y[4]))
    res = {
        "m_final": m_final,
        "m_he_final": float(y[0]),
        "m_env_final": float(y[1]),
        "m_tams": m_tams,
        "m_gain": float(y[2]),
        "m_coll": float(y[3]),
        "m_wind": float(y[4]),
        "m_wind_postms": float(y[4] - mw_at_tams),
        "m_max": float(m_max),
        "t_max_myr": float(t_max),
        "cons_err_msun": float(cons_err),
    }
    if record_history:
        res["t"] = np.asarray(hist_t)
        res["m_hist"] = np.asarray([h[0] + h[1] for h in hist_y])
        res["mhe_hist"] = np.asarray([h[0] for h in hist_y])
        res["mg_hist"] = np.asarray([h[2] for h in hist_y])
        res["mc_hist"] = np.asarray([h[3] for h in hist_y])
        res["mw_hist"] = np.asarray([h[4] for h in hist_y])
    return res


def integrate_vms_with_bh_growth(Z_rel, Sigma_h, M_cl=1.5e5, m0=130.0, t_life_myr=3.5,
                                 t_end_bh_myr=7.5, f_tde=0.50, beta_bh=0.0,
                                 params=None, wind_law="vink18", f_wind=1.0, m_boost_min=0.0,
                                 mdot_cap=np.inf, C_ej=0.3, ej_mode="both", m2_eff=40.0,
                                 f_R=1.0, radius_mode="bifrost", res_cap_frac=0.5,
                                 rtol=1e-9, atol=1e-11, f_he0=DEFAULT_F_HE0,
                                 tau_he_myr=DEFAULT_TAU_HE_MYR, use_seg_gate=True,
                                 pi_high_he=135.0):
    """3-phase ODE: MS growth + post-MS WR stripping + post-collapse wind-free IMBH growth.

    Models BIFROST's full isolated simulation duration (t_end = 7.5 Myr, Rantala+2026 Sec. 2.3/3.1
    and Fig. 2 black trajectories) using BIFROST's published tidal-disruption accretion fraction
    f_TDE = 0.50 (Sec. 2.4). Phase 3 operates strictly if the pre-collapse remnant forms a
    direct-collapse IMBH (M_He,f >= pi_high_he); PISN/PPISN/CC remnants receive zero Phase 3 growth.
    """
    r = integrate_vms_ode(
        Z_rel, Sigma_h, M_cl=M_cl, m0=m0, t_life_myr=t_life_myr, params=params,
        wind_law=wind_law, f_wind=f_wind, m_boost_min=m_boost_min, mdot_cap=mdot_cap,
        C_ej=C_ej, ej_mode=ej_mode, m2_eff=m2_eff, f_R=f_R, radius_mode=radius_mode,
        res_cap_frac=res_cap_frac, rtol=rtol, atol=atol, f_he0=f_he0,
        tau_he_myr=tau_he_myr, use_seg_gate=use_seg_gate,
    )
    fate, m_rem = classify_remnant_fate(r["m_final"], Z_rel, m_he=r["m_he_final"],
                                        pi_high_he=pi_high_he)
    r["fate_collapse"] = fate
    r["m_bh_birth"] = float(m_rem)
    if fate not in ("DC_IMBH", "GR_instab_SMS") or t_end_bh_myr <= t_life_myr or f_tde <= 0.0:
        r["m_bh_final"] = float(m_rem)
        r["dm_bh_post"] = 0.0
        r["m_gain_post"] = 0.0
        r["cons_err_bh_msun"] = 0.0
        return r

    res_cap = res_cap_frac * M_cl

    def rhs_bh(ti, yi):
        mbh, mg_post = yi
        if r["m_gain"] + mg_post >= res_cap:
            return np.array([0.0, 0.0])
        g_yr = float(supply_rate_msun_yr(ti, mbh, Z_rel, Sigma_h, M_cl, params,
                                         f_R=f_R, radius_mode=radius_mode,
                                         t_life_myr=t_life_myr, use_seg_gate=use_seg_gate))
        foc = (max(mbh, 1.0) / 1000.0) ** beta_bh if beta_bh != 0.0 else 1.0
        s = 1e6
        return np.array([f_tde * g_yr * foc * s, g_yr * foc * s])

    sol = solve_ivp(rhs_bh, (float(t_life_myr), float(t_end_bh_myr)),
                    np.array([float(m_rem), 0.0], dtype=float),
                    method="RK45", rtol=rtol, atol=atol)
    m_bh_f = float(sol.y[0, -1])
    mg_post = float(sol.y[1, -1])
    r["m_bh_final"] = m_bh_f
    r["dm_bh_post"] = float(m_bh_f - m_rem)
    r["m_gain_post"] = mg_post
    r["cons_err_bh_msun"] = float(abs(m_bh_f - (m_rem + f_tde * mg_post)))
    return r


def sample_segregated_secondaries(rng, size, m2_min=0.5, m2_max=150.0, alpha_imf=1.35):
    """Draw secondary masses from a mass-segregated power-law IMF dN/dm ~ m^-alpha."""
    u = rng.random(size)
    p = 1.0 - alpha_imf
    return (u * (m2_max ** p - m2_min ** p) + m2_min ** p) ** (1.0 / p)


def run_poisson_mc(n_mc, Z_rel, Sigma_h, M_cl=1.5e5, params=None,
                   wind_law="vink18", f_wind=1.0, m_boost_min=0.0, mdot_cap=np.inf,
                   C_ej=0.3, ej_mode="both", f_R=1.0,
                   m0_range=(110.0, 150.0), t_life_range=(2.5, 4.0),
                   alpha_imf=1.35, m2_min=0.5, m2_max=150.0,
                   p_vms_merger=0.0, dt_myr=0.005, seed=42,
                   res_cap_frac=0.5, fixed_m0=None, fixed_tlife=None,
                   f_he0=DEFAULT_F_HE0, tau_he_myr=DEFAULT_TAU_HE_MYR,
                   use_seg_gate=True, cap_wr=False, pi_high_he=135.0,
                   t_end_bh_myr=None, f_tde=0.50, beta_bh=0.0,
                   return_samples=False):
    """Vectorized stochastic Poisson collision-chain Monte Carlo (1 CPU core).

    Tracks two-layer (m_he, m_env) per star through MS collisional growth (t_life - tau_he)
    and post-MS core-He-burning Wolf-Rayet wind stripping (tau_he) with exact mass conservation.
    """
    rng = np.random.default_rng(seed)
    p = 1.0 - alpha_imf
    mean_m2 = ((m2_max ** (p + 1.0) - m2_min ** (p + 1.0)) / (p + 1.0)) / (
        (m2_max ** p - m2_min ** p) / p
    )
    if fixed_m0 is not None:
        m0 = np.full(n_mc, float(fixed_m0))
    else:
        m0 = rng.uniform(m0_range[0], m0_range[1], size=n_mc)
    if fixed_tlife is not None:
        t_life = np.full(n_mc, float(fixed_tlife))
    else:
        t_life = rng.uniform(t_life_range[0], t_life_range[1], size=n_mc)

    t_he = max(0.0, float(tau_he_myr))
    t_ms_star = np.maximum(t_life - t_he, 0.1)
    t_end = float(np.max(t_ms_star))
    n_steps = int(np.ceil(t_end / dt_myr))
    dt_actual = t_end / n_steps

    m_he = f_he0 * m0
    m_env = (1.0 - f_he0) * m0
    mg = np.zeros(n_mc)
    mc = np.zeros(n_mc)
    mw = np.zeros(n_mc)
    m_max = m0.copy()
    m_he_tams = np.zeros(n_mc)
    m_env_tams = np.zeros(n_mc)
    done = np.zeros(n_mc, dtype=bool)
    gamma_R = 0.0 if params is None else params.get("gamma_R", 0.0)
    gamma_m = 0.0 if params is None else params.get("gamma_m", 0.0)
    m_floor = 5.0 if t_he > 0.0 else 10.0

    # Phase 1: MS collisional growth + MS winds (Strang splitting)
    for step in range(n_steps):
        t_mid = (step + 0.5) * dt_actual
        alive = ~done
        if not np.any(alive):
            break
        idx = np.flatnonzero(alive)
        m_he_a = m_he[idx]
        m_env_a = m_env[idx]
        m_a = m_he_a + m_env_a

        base_r = float(supply_rate_msun_yr(t_mid, 1000.0, Z_rel, Sigma_h, M_cl,
                                           params={**(params or {}), "gamma_R": 0.0, "gamma_m": 0.0},
                                           f_R=f_R, use_seg_gate=use_seg_gate))
        if gamma_R != 0.0 or gamma_m != 0.0:
            r_s = stellar_radius_rsun(m_a, Z_rel, f_R=f_R)
            r_ref = stellar_radius_rsun(1000.0, 0.10, f_R=1.0)
            rate_yr = base_r * ((r_s / r_ref) ** gamma_R) * ((np.maximum(m_a, 1.0) / 1000.0) ** gamma_m)
        else:
            rate_yr = np.full(len(idx), base_r)
        rate_yr = np.where(mg[idx] >= res_cap_frac * M_cl, 0.0, rate_yr)

        for _half in (0, 1):
            h_yr = 0.5 * dt_actual * 1e6
            if m_boost_min > 0.0 and abs(f_wind - 1.0) > 1e-12:
                w1 = wind_mdot(m_a, Z_rel, law=wind_law, f_wind=f_wind,
                               m_boost_min=m_boost_min, mdot_cap=mdot_cap, f_R=f_R)
                m_try = m_a - w1 * h_yr
                cross_dn = (m_a > m_boost_min) & (m_try < m_boost_min)
                w_lo = wind_mdot(np.full_like(m_a, m_boost_min * (1.0 - 1e-9)), Z_rel,
                                 law=wind_law, f_wind=f_wind, m_boost_min=m_boost_min,
                                 mdot_cap=mdot_cap, f_R=f_R)
                dm_cap = np.where(cross_dn, (m_a - m_boost_min) + np.minimum(
                    w_lo * (h_yr - (m_a - m_boost_min) / np.maximum(w1, 1e-30)),
                    np.maximum(m_boost_min - m_floor, 0.0)), 0.0)
                m_mid = np.maximum(m_a - 0.5 * w1 * h_yr, m_floor)
                w_mid = wind_mdot(m_mid, Z_rel, law=wind_law, f_wind=f_wind,
                                  m_boost_min=m_boost_min, mdot_cap=mdot_cap, f_R=f_R)
                dm_std = np.minimum(w_mid * h_yr, np.maximum(m_a - m_floor, 0.0))
                dm_w = np.where(cross_dn, np.minimum(dm_cap, np.maximum(m_a - m_floor, 0.0)), dm_std)
            else:
                w1 = wind_mdot(m_a, Z_rel, law=wind_law, f_wind=f_wind,
                               m_boost_min=m_boost_min, mdot_cap=mdot_cap, f_R=f_R)
                m_mid = np.maximum(m_a - 0.5 * w1 * h_yr, m_floor)
                w_mid = wind_mdot(m_mid, Z_rel, law=wind_law, f_wind=f_wind,
                                  m_boost_min=m_boost_min, mdot_cap=mdot_cap, f_R=f_R)
                dm_w = np.minimum(w_mid * h_yr, np.maximum(m_a - m_floor, 0.0))

            # Strip m_env first, then m_he
            env_loss = np.minimum(dm_w, m_env_a)
            he_loss = dm_w - env_loss
            m_env_a = m_env_a - env_loss
            m_he_a = m_he_a - he_loss
            m_a = m_he_a + m_env_a
            mw[idx] += dm_w

            if _half == 0:
                lam = np.maximum(rate_yr * (dt_actual * 1e6) / mean_m2, 0.0)
                k = rng.poisson(lam)
                has_c = np.flatnonzero(k > 0)
                if len(has_c) > 0:
                    k_sub = k[has_c]
                    max_k = int(np.max(k_sub))
                    for layer in range(max_k):
                        act = has_c[k_sub > layer]
                        m2 = sample_segregated_secondaries(rng, len(act), m2_min, m2_max, alpha_imf)
                        if p_vms_merger > 0.0:
                            is_vms = rng.random(len(act)) < p_vms_merger
                            if np.any(is_vms):
                                m2[is_vms] = rng.uniform(150.0, 500.0, size=int(np.sum(is_vms)))
                        ml, mr = coll_loss_fraction_single(m_a[act], m2, C=C_ej, mode=ej_mode)
                        dm_net = mr - m_a[act]
                        m_he_a[act] += f_he0 * dm_net
                        m_env_a[act] += (1.0 - f_he0) * dm_net
                        m_a[act] = mr
                        mg[idx[act]] += m2
                        mc[idx[act]] += ml

        m_he[idx] = m_he_a
        m_env[idx] = m_env_a
        m_max[idx] = np.maximum(m_max[idx], m_a)

        t_next = (step + 1) * dt_actual
        fin = idx[t_ms_star[idx] <= t_next + 1e-12]
        if len(fin) > 0:
            m_he_tams[fin] = m_he[fin]
            m_env_tams[fin] = m_env[fin]
            done[fin] = True

    still = ~done
    if np.any(still):
        m_he_tams[still] = m_he[still]
        m_env_tams[still] = m_env[still]

    # Phase 2: Post-MS core-He burning / WR stripping (tau_he_myr)
    m_he_f = m_he_tams.copy()
    m_env_f = m_env_tams.copy()
    if t_he > 0.0:
        n_he_steps = max(20, int(np.ceil(t_he / min(dt_myr, 0.01))))
        dt_he_yr = (t_he * 1e6) / n_he_steps
        for step_h in range(n_he_steps):
            st = "WN" if step_h < n_he_steps // 2 else "WCO"
            m_tot = m_he_f + m_env_f
            w_ms = wind_mdot(m_tot, Z_rel, law=wind_law, f_wind=f_wind,
                             m_boost_min=m_boost_min, mdot_cap=mdot_cap, f_R=f_R)
            w_wr = wr_costa21_mdot(np.maximum(m_he_f, 1.0), Z_rel, stage=st)
            if cap_wr and wind_law == "vink18_capped":
                w_wr = np.minimum(w_wr, mdot_cap)
            w1 = np.maximum(w_ms, w_wr)
            # Midpoint RK2 step
            m_mid = np.maximum(m_tot - 0.5 * w1 * dt_he_yr, m_floor)
            env_mid = np.maximum(m_env_f - 0.5 * w1 * dt_he_yr, 0.0)
            he_mid = np.maximum(m_mid - env_mid, 1.0)
            w_ms2 = wind_mdot(m_mid, Z_rel, law=wind_law, f_wind=f_wind,
                              m_boost_min=m_boost_min, mdot_cap=mdot_cap, f_R=f_R)
            w_wr2 = wr_costa21_mdot(he_mid, Z_rel, stage=st)
            if cap_wr and wind_law == "vink18_capped":
                w_wr2 = np.minimum(w_wr2, mdot_cap)
            w_mid = np.maximum(w_ms2, w_wr2)
            dm_w = np.minimum(w_mid * dt_he_yr, np.maximum(m_tot - m_floor, 0.0))
            env_loss = np.minimum(dm_w, m_env_f)
            he_loss = dm_w - env_loss
            m_env_f -= env_loss
            m_he_f -= he_loss
            mw += dm_w

    m_at_life = m_he_f + m_env_f
    cons_err = float(np.max(np.abs(m_at_life - (m0 + mg - mc - mw))))
    is_imbh = m_he_f >= pi_high_he

    # Optional Phase 3: Wind-free post-collapse IMBH growth via Poisson TDEs [t_life, t_end_bh_myr]
    m_eval = m_at_life.copy()
    mg_post = np.zeros(n_mc)
    if t_end_bh_myr is not None and float(t_end_bh_myr) > 0.0 and f_tde > 0.0:
        t_start_bh = float(np.min(t_life))
        t_stop_bh = float(t_end_bh_myr)
        if t_stop_bh > t_start_bh:
            dt_bh = 0.05
            n_bh_steps = max(1, int(np.ceil((t_stop_bh - t_start_bh) / dt_bh)))
            dt_bh_act = (t_stop_bh - t_start_bh) / n_bh_steps
            for sb in range(n_bh_steps):
                t_mid_bh = t_start_bh + (sb + 0.5) * dt_bh_act
                act_mask = is_imbh & (t_life <= t_mid_bh) & ((mg + mg_post) < res_cap_frac * M_cl)
                if not np.any(act_mask):
                    continue
                idx_b = np.flatnonzero(act_mask)
                base_r = float(supply_rate_msun_yr(t_mid_bh, 1000.0, Z_rel, Sigma_h, M_cl,
                                                   params={**(params or {}), "gamma_R": 0.0, "gamma_m": 0.0},
                                                   f_R=f_R, use_seg_gate=use_seg_gate))
                if beta_bh != 0.0:
                    foc_b = (np.maximum(m_eval[idx_b], 1.0) / 1000.0) ** beta_bh
                    rate_b = base_r * foc_b
                else:
                    rate_b = np.full(len(idx_b), base_r)
                lam_b = np.maximum(rate_b * (dt_bh_act * 1e6) / mean_m2, 0.0)
                k_b = rng.poisson(lam_b)
                has_b = np.flatnonzero(k_b > 0)
                if len(has_b) > 0:
                    k_sub = k_b[has_b]
                    max_kb = int(np.max(k_sub))
                    for layer in range(max_kb):
                        sub_act = has_b[k_sub > layer]
                        m2_b = sample_segregated_secondaries(rng, len(sub_act), m2_min, m2_max, alpha_imf)
                        m_eval[idx_b[sub_act]] += f_tde * m2_b
                        mg_post[idx_b[sub_act]] += m2_b
            cons_err = max(cons_err, float(np.max(np.abs(m_eval - (m_at_life + f_tde * mg_post)))))

    is_imbh_300 = is_imbh & (m_eval > 300.0)
    out = {
        "n_mc": int(n_mc),
        "mean": float(np.mean(m_eval)),
        "std": float(np.std(m_eval, ddof=1)),
        "sem": float(np.std(m_eval, ddof=1) / np.sqrt(n_mc)),
        "median": float(np.median(m_eval)),
        "p05": float(np.percentile(m_eval, 5)),
        "p95": float(np.percentile(m_eval, 95)),
        "max_10": float(np.mean(np.max(m_eval[: (n_mc // 10) * 10].reshape(-1, 10), axis=1))) if n_mc >= 10 else float(np.max(m_eval)),
        "mean_m_he": float(np.mean(m_he_f)),
        "mean_m_birth": float(np.mean(m_at_life)),
        "mean_dm_bh_post": float(np.mean(m_eval - m_at_life)),
        "f_imbh_135": float(np.mean(is_imbh)),
        "f_imbh_300": float(np.mean(is_imbh_300)),
        "mean_imbh_cond": float(np.mean(m_eval[is_imbh])) if np.any(is_imbh) else 0.0,
        "mean_gain": float(np.mean(mg)),
        "mean_coll": float(np.mean(mc)),
        "mean_wind": float(np.mean(mw)),
        "mean_m_max": float(np.mean(m_max)),
        "cons_err_max": cons_err,
    }
    if return_samples:
        out["samples"] = m_eval
        out["samples_m_he"] = m_he_f
    return out

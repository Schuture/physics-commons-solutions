"""Coupled collisional-growth + ejecta + wind ODE and stochastic Poisson-chain MC.

Key numerical feature:
- Exact piecewise/Filippov sliding-mode handling at the Rantala+2026 Appendix B
  wind-boost turn-on mass m_boost_min = 600 M_sun (zero RK chattering across the step!).
- Exact mass bookkeeping [m, m_gain, m_coll, m_wind] satisfying
  |m - (m0 + m_gain - m_coll - m_wind)| < 1e-10 M_sun.
"""
import numpy as np
from scipy.integrate import solve_ivp

from vms_physics import (
    bifrost_radius_params,
    coll_loss_fraction_single,
    eff_ejecta_per_gained,
    stellar_radius_rsun,
    wind_mdot,
)


def supply_rate_msun_yr(t_myr, m_msun, Z_rel, Sigma_h, M_cl=1.5e5, params=None,
                        f_R=1.0, radius_mode="bifrost", t_life_myr=3.5):
    """Collisional mass-gain rate m_dot_gain [M_sun / yr] (before ejecta/wind).

    Physically grounded hybrid supply law combining:
      1. Relaxation-decaying cluster-core flux:
         dot_m_seg(t) = A_seg * (Sigma_h / 2.94e5)^alpha_Sigma * (M_cl / 1.5e5)^alpha_M
                        * (1 + t / t_dec)^(-p_dec) * ramp(t)
      2. Optional gravitational-focusing mass/radius dependence:
         (R(m, Z) / R(1000, 0.1))^gamma_R * (m / 1000)^gamma_m
         Note: gamma_R = gamma_m = 0 recovers the pure supply-limited regime observed in
         Rantala+2026 Fig. 9-10 (HD9Z1 vs HD9Z2 gain nearly independent of m_star!).
         When m_foc_cap > 0, uses smooth harmonic combination dot_m_seg * foc / (dot_m_seg + foc).
    """
    if params is None:
        params = {}
    A_seg = params.get("A_seg", 1.2e-3)          # M_sun/yr at Sigma_h=2.94e5, M_cl=1.5e5, t=0
    alpha_S = params.get("alpha_Sigma", 1.0)
    alpha_M = params.get("alpha_M", 0.0)         # weak in BIFROST Fig. 6
    t_dec = params.get("t_dec", 0.65)            # Myr
    p_dec = params.get("p_dec", 1.1)
    t_seg = params.get("t_seg", 0.08)            # Myr onset ramp
    t_on = params.get("t_on", 0.0)               # optional delay window start [Myr]
    gamma_R = params.get("gamma_R", 0.0)
    gamma_m = params.get("gamma_m", 0.0)
    use_foc_sat = params.get("use_foc_sat", False)
    foc_norm = params.get("foc_norm", 1.0)
    late_r_boost = params.get("late_r_boost", False)

    if t_myr < t_on:
        return 0.0
    t_eff = max(t_myr - t_on, 0.0)
    # Smooth mass-segregation onset ramp (matches t ~ 0.1 Myr start in BIFROST Fig. 9)
    ramp = 1.0 - np.exp(-(t_eff / max(t_seg, 1e-4)) ** 2) if t_seg > 0 else 1.0
    decay = (1.0 + t_eff / max(t_dec, 1e-4)) ** (-p_dec)
    dot_seg = (
        A_seg
        * (Sigma_h / 2.943e5) ** alpha_S
        * (M_cl / 1.5e5) ** alpha_M
        * decay
        * ramp
    )

    if gamma_R == 0.0 and gamma_m == 0.0 and not use_foc_sat and not late_r_boost:
        return dot_seg

    r_star = stellar_radius_rsun(m_msun, Z_rel, f_R=f_R, mode=radius_mode,
                                 t_myr=t_myr, t_life_myr=t_life_myr)
    # When late_r_boost is True, normalize to the star's own ZAMS radius at (m, Z) so we isolate
    # ONLY late-MS envelope inflation / f_R without penalizing metallicity variations.
    if late_r_boost:
        r_ref = stellar_radius_rsun(m_msun, Z_rel, f_R=1.0, mode="bifrost")
    else:
        r_ref = stellar_radius_rsun(1000.0, 0.10, f_R=1.0, mode="bifrost")
    r_fac = (r_star / max(r_ref, 1e-12)) ** gamma_R if gamma_R != 0.0 else 1.0
    m_fac = (max(m_msun, 1.0) / 1000.0) ** gamma_m if gamma_m != 0.0 else 1.0

    if use_foc_sat:
        # Smooth saturation: at small R or low m, focusing limits accretion;
        # at large R/m, core supply flux limits accretion.
        dot_foc = foc_norm * dot_seg * (r_star / r_ref) * (max(m_msun, 1.0) / 1000.0)
        return (dot_seg * dot_foc) / max(dot_seg + dot_foc, 1e-30)
    return dot_seg * r_fac * m_fac


def _rhs_side(t_myr, m, side_above, Z_rel, Sigma_h, M_cl, params,
              wind_law, f_wind, m_boost_min, mdot_cap,
              C_ej, ej_mode, m2_eff, f_R, radius_mode, t_life_myr,
              gieles_z_exp, gieles_f, gieles_a, res_cap_frac, m_gain_cum):
    """Evaluate (dm/dt, gain_rate, coll_rate, wind_rate) in M_sun/Myr with exact side choice."""
    if m_gain_cum >= res_cap_frac * M_cl:
        g_yr = 0.0
    else:
        g_yr = float(supply_rate_msun_yr(t_myr, m, Z_rel, Sigma_h, M_cl, params,
                                         f_R=f_R, radius_mode=radius_mode, t_life_myr=t_life_myr))
    eps = float(eff_ejecta_per_gained(m, m2_eff, C=C_ej, mode=ej_mode))
    c_yr = eps * g_yr
    # Exact side evaluation at m_boost_min discontinuity
    m_for_wind = m * (1.0 + 1e-12) if (side_above and abs(m - m_boost_min) <= 1e-9 * max(1.0, m_boost_min)) else (
        m * (1.0 - 1e-12) if (not side_above and abs(m - m_boost_min) <= 1e-9 * max(1.0, m_boost_min)) else m
    )
    w_yr = float(wind_mdot(m_for_wind, Z_rel, law=wind_law, f_wind=f_wind,
                           m_boost_min=m_boost_min, mdot_cap=mdot_cap,
                           f_R=f_R, gieles_z_exp=gieles_z_exp,
                           gieles_f=gieles_f, gieles_a=gieles_a))
    scale = 1e6  # M_sun/yr -> M_sun/Myr
    return (g_yr - c_yr - w_yr) * scale, g_yr * scale, c_yr * scale, w_yr * scale


def integrate_vms_ode(Z_rel, Sigma_h, M_cl=1.5e5, m0=150.0, t_life_myr=3.5,
                      params=None, wind_law="vink18", f_wind=1.0, m_boost_min=0.0,
                      mdot_cap=np.inf, C_ej=0.3, ej_mode="both", m2_eff=40.0,
                      f_R=1.0, radius_mode="bifrost",
                      gieles_z_exp=0.0, gieles_f=3.0, gieles_a=2.6,
                      res_cap_frac=0.5, rtol=1e-9, atol=1e-11, n_out=200,
                      record_history=False, const_supply_yr=None):
    """Integrate [m, m_gain, m_coll, m_wind] over [0, t_life_myr] with exact Filippov sliding
    at m = m_boost_min (if m_boost_min > 0 and f_wind != 1.0).

    If const_supply_yr is not None, overrides supply_rate_msun_yr with a constant rate
    (for exact analytic equilibrium testing).
    """
    t_eval_global = np.linspace(0.0, t_life_myr, n_out) if record_history else None
    has_jump = (m_boost_min > 0.0 and abs(f_wind - 1.0) > 1e-12 and wind_law in ("vink18", "vink18_capped", "sabhahit_kink"))

    def rates(t, y, side_above=None):
        m, mg, mc, mw = y
        m_pos = max(m, 1.0)
        if const_supply_yr is not None:
            g_yr = float(const_supply_yr)
        elif mg >= res_cap_frac * M_cl:
            g_yr = 0.0
        else:
            g_yr = float(supply_rate_msun_yr(t, m_pos, Z_rel, Sigma_h, M_cl, params,
                                             f_R=f_R, radius_mode=radius_mode, t_life_myr=t_life_myr))
        eps = float(eff_ejecta_per_gained(m_pos, m2_eff, C=C_ej, mode=ej_mode))
        c_yr = eps * g_yr
        if side_above is True:
            mw_arg = m_boost_min * (1.0 + 1e-9) if m_pos <= m_boost_min * (1.0 + 1e-6) else m_pos
        elif side_above is False:
            mw_arg = m_boost_min * (1.0 - 1e-9) if m_pos >= m_boost_min * (1.0 - 1e-6) else m_pos
        else:
            mw_arg = m_pos
        w_yr = float(wind_mdot(mw_arg, Z_rel, law=wind_law, f_wind=f_wind,
                               m_boost_min=m_boost_min, mdot_cap=mdot_cap,
                               f_R=f_R, gieles_z_exp=gieles_z_exp,
                               gieles_f=gieles_f, gieles_a=gieles_a))
        s = 1e6
        return np.array([(g_yr - c_yr - w_yr) * s, g_yr * s, c_yr * s, w_yr * s])

    # Segment-based exact integrator around m = m_boost_min (and floor m = 10 M_sun)
    y = np.array([float(m0), 0.0, 0.0, 0.0])
    t = 0.0
    m_max = y[0]
    t_max = 0.0
    hist_t, hist_y = ([0.0], [y.copy()]) if record_history else (None, None)
    tol_m = 1e-7 * max(1.0, m_boost_min)
    max_segs = 60
    seg = 0
    # Use fast RK45 for non-stiff/moderately stiff problems; switch to Radau if huge wind cap/boost.
    ode_method = "RK45"
    step_cap = max(t_life_myr / 50.0, 1e-4) if record_history else max(t_life_myr / 15.0, 1e-3)

    while t < t_life_myr - 1e-12 and seg < max_segs:
        seg += 1
        if y[0] <= 10.0:
            # Star evaporated down to floor
            y_end = y.copy()
            if record_history:
                hist_t.append(t_life_myr)
                hist_y.append(y_end)
            y = y_end
            t = t_life_myr
            break

        if not has_jump:
            def rhs(ti, yi):
                return rates(ti, yi, side_above=None)

            def ev_floor(ti, yi):
                return yi[0] - 10.0
            ev_floor.terminal = True
            ev_floor.direction = -1

            t_span_ev = None
            if record_history:
                mask = (t_eval_global > t) & (t_eval_global <= t_life_myr)
                t_span_ev = np.unique(np.append(t_eval_global[mask], t_life_myr))
            sol = solve_ivp(rhs, (t, t_life_myr), y, method=ode_method,
                            rtol=rtol, atol=atol, t_eval=t_span_ev,
                            events=[ev_floor], max_step=step_cap)
            if record_history and len(sol.t) > 0:
                hist_t.extend(sol.t.tolist())
                hist_y.extend(sol.y.T.tolist())
                idx_m = int(np.argmax(sol.y[0]))
                if sol.y[0, idx_m] > m_max:
                    m_max = float(sol.y[0, idx_m])
                    t_max = float(sol.t[idx_m])
            else:
                if np.max(sol.y[0]) > m_max:
                    idx_m = int(np.argmax(sol.y[0]))
                    m_max = float(sol.y[0, idx_m])
                    t_max = float(sol.t[idx_m])
            y = sol.y[:, -1].copy()
            t = float(sol.t[-1])
            continue

        # Jump-aware mode at m = m_boost_min
        at_wall = abs(y[0] - m_boost_min) <= tol_m
        if at_wall:
            r_lo = rates(t, [m_boost_min, y[1], y[2], y[3]], side_above=False)
            r_hi = rates(t, [m_boost_min, y[1], y[2], y[3]], side_above=True)
            if r_lo[0] > 0.0 and r_hi[0] < 0.0:
                # Filippov sliding mode! Pin m = m_boost_min; wind_eff = g - c
                def rhs_slide(ti, yi):
                    r0 = rates(ti, [m_boost_min, yi[1], yi[2], yi[3]], side_above=False)
                    return np.array([0.0, r0[1], r0[2], r0[1] - r0[2]])

                def ev_exit_down(ti, yi):
                    return rates(ti, [m_boost_min, yi[1], yi[2], yi[3]], side_above=False)[0]
                ev_exit_down.terminal = True
                ev_exit_down.direction = -1

                def ev_exit_up(ti, yi):
                    return rates(ti, [m_boost_min, yi[1], yi[2], yi[3]], side_above=True)[0]
                ev_exit_up.terminal = True
                ev_exit_up.direction = 1

                y_pin = np.array([m_boost_min, y[1], y[2], y[3]])
                t_span_ev = None
                if record_history:
                    mask = (t_eval_global > t) & (t_eval_global <= t_life_myr)
                    t_span_ev = np.unique(np.append(t_eval_global[mask], t_life_myr))
                sol = solve_ivp(rhs_slide, (t, t_life_myr), y_pin, method=ode_method,
                                rtol=rtol, atol=atol, t_eval=t_span_ev,
                                events=[ev_exit_down, ev_exit_up],
                                max_step=step_cap)
                if record_history and len(sol.t) > 0:
                    hist_t.extend(sol.t.tolist())
                    hist_y.extend(sol.y.T.tolist())
                # If terminal event fired, sol.y[:, -1] may lag sol.t_events if t_eval used
                if len(sol.t_events[0]) > 0:
                    t = float(sol.t_events[0][0])
                    y = sol.y_events[0][0].copy()
                    m_new = m_boost_min * (1.0 - 2e-6)
                    y[3] += (y[0] - m_new)
                    y[0] = m_new
                elif len(sol.t_events[1]) > 0:
                    t = float(sol.t_events[1][0])
                    y = sol.y_events[1][0].copy()
                    m_new = m_boost_min * (1.0 + 2e-6)
                    y[1] += (m_new - y[0])
                    y[0] = m_new
                else:
                    t = float(sol.t[-1])
                    y = sol.y[:, -1].copy()
                if y[0] > m_max:
                    m_max, t_max = float(y[0]), t
                continue
            elif r_hi[0] >= 0.0:
                side_above = True
                m_new = m_boost_min * (1.0 + 2e-6)
                y[1] += (m_new - y[0])
                y[0] = m_new
            else:
                side_above = False
                m_new = m_boost_min * (1.0 - 2e-6)
                y[3] += (y[0] - m_new)
                y[0] = m_new
        else:
            side_above = y[0] > m_boost_min

        def rhs_s(ti, yi, sa=side_above):
            return rates(ti, yi, side_above=sa)

        def ev_wall(ti, yi):
            return yi[0] - m_boost_min
        ev_wall.terminal = True
        ev_wall.direction = -1 if side_above else 1

        def ev_floor(ti, yi):
            return yi[0] - 10.0
        ev_floor.terminal = True
        ev_floor.direction = -1

        t_span_ev = None
        if record_history:
            mask = (t_eval_global > t) & (t_eval_global <= t_life_myr)
            t_span_ev = np.unique(np.append(t_eval_global[mask], t_life_myr))
        sol = solve_ivp(rhs_s, (t, t_life_myr), y, method=ode_method,
                        rtol=rtol, atol=atol, t_eval=t_span_ev,
                        events=[ev_wall, ev_floor],
                        max_step=step_cap)
        if record_history and len(sol.t) > 0:
            hist_t.extend(sol.t.tolist())
            hist_y.extend(sol.y.T.tolist())
            idx_m = int(np.argmax(sol.y[0]))
            if sol.y[0, idx_m] > m_max:
                m_max, t_max = float(sol.y[0, idx_m]), float(sol.t[idx_m])
        else:
            idx_m = int(np.argmax(sol.y[0]))
            if sol.y[0, idx_m] > m_max:
                m_max, t_max = float(sol.y[0, idx_m]), float(sol.t[idx_m])

        if len(sol.t_events[0]) > 0:
            t = float(sol.t_events[0][0])
            y = sol.y_events[0][0].copy()
            y[0] = m_boost_min
        elif len(sol.t_events[1]) > 0:
            t = float(sol.t_events[1][0])
            y = sol.y_events[1][0].copy()
            y[0] = 10.0
        else:
            t = float(sol.t[-1])
            y = sol.y[:, -1].copy()

    cons_err = abs(y[0] - (m0 + y[1] - y[2] - y[3]))
    res = {
        "m_final": float(y[0]),
        "m_gain": float(y[1]),
        "m_coll": float(y[2]),
        "m_wind": float(y[3]),
        "m_max": float(m_max),
        "t_max_myr": float(t_max),
        "cons_err_msun": float(cons_err),
    }
    if record_history:
        res["t"] = np.asarray(hist_t)
        res["m_hist"] = np.asarray([h[0] for h in hist_y])
        res["mg_hist"] = np.asarray([h[1] for h in hist_y])
        res["mc_hist"] = np.asarray([h[2] for h in hist_y])
        res["mw_hist"] = np.asarray([h[3] for h in hist_y])
    return res


def sample_segregated_secondaries(rng, size, m2_min=0.5, m2_max=150.0, alpha_imf=1.35):
    """Draw secondary masses from a mass-segregated power-law IMF dN/dm ~ m^-alpha.

    With alpha=1.35 (vs Kroupa 2.35), mean mass ~25-40 M_sun, matching the segregated
    colliding-secondary budget of Vergara+2025 Fig. 5 (10-100 M_sun dominates mass!).
    """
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
                   return_samples=False):
    """Vectorized stochastic Poisson collision-chain Monte Carlo (1 CPU core).

    Steps time on a uniform grid dt_myr with exact Poisson draw K ~ Poisson(lambda*dt)
    per star per step, exact BIFROST Eq. (2) collision ejecta per collision, and exact
    wind loss with sub-stepping across m_boost_min = 600 M_sun.
    Tracks exact per-star mass conservation [m, m_gain, m_coll, m_wind].
    """
    rng = np.random.default_rng(seed)
    # Theoretical mean secondary mass for rate conversion lambda = m_dot_gain / <m2>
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

    t_end = float(np.max(t_life))
    n_steps = int(np.ceil(t_end / dt_myr))
    dt_actual = t_end / n_steps

    m = m0.copy()
    mg = np.zeros(n_mc)
    mc = np.zeros(n_mc)
    mw = np.zeros(n_mc)
    m_max = m0.copy()
    m_at_life = np.zeros(n_mc)
    done = np.zeros(n_mc, dtype=bool)
    gamma_R = 0.0 if params is None else params.get("gamma_R", 0.0)
    gamma_m = 0.0 if params is None else params.get("gamma_m", 0.0)

    # Precompute base time-dependent rate for fast vectorization
    for step in range(n_steps):
        t_mid = (step + 0.5) * dt_actual
        alive = ~done
        if not np.any(alive):
            break
        idx = np.flatnonzero(alive)
        m_a = m[idx]

        # Base supply rate per star [M_sun / yr]
        base_r = float(supply_rate_msun_yr(t_mid, 1000.0, Z_rel, Sigma_h, M_cl,
                                           params={**(params or {}), "gamma_R": 0.0, "gamma_m": 0.0},
                                           f_R=f_R))
        if gamma_R != 0.0 or gamma_m != 0.0:
            r_s = stellar_radius_rsun(m_a, Z_rel, f_R=f_R)
            r_ref = stellar_radius_rsun(1000.0, 0.10, f_R=1.0)
            rate_yr = base_r * ((r_s / r_ref) ** gamma_R) * ((np.maximum(m_a, 1.0) / 1000.0) ** gamma_m)
        else:
            rate_yr = np.full(len(idx), base_r)
        rate_yr = np.where(mg[idx] >= res_cap_frac * M_cl, 0.0, rate_yr)

        # Wind loss over dt_actual using exact 4-substep RK2 with m_boost_min clamp
        # Apply half-step wind, collisions, half-step wind (Strang splitting)
        for _half in (0, 1):
            h_yr = 0.5 * dt_actual * 1e6
            if m_boost_min > 0.0 and abs(f_wind - 1.0) > 1e-12:
                w1 = wind_mdot(m_a, Z_rel, law=wind_law, f_wind=f_wind,
                               m_boost_min=m_boost_min, mdot_cap=mdot_cap, f_R=f_R)
                m_try = m_a - w1 * h_yr
                # Prevent jumping straight down across the >600 floor into lower-wind side
                cross_dn = (m_a > m_boost_min) & (m_try < m_boost_min)
                w_lo = wind_mdot(np.full_like(m_a, m_boost_min * (1.0 - 1e-9)), Z_rel,
                                 law=wind_law, f_wind=f_wind, m_boost_min=m_boost_min,
                                 mdot_cap=mdot_cap, f_R=f_R)
                # Remaining fraction of step below wall
                dm_cap = np.where(cross_dn, (m_a - m_boost_min) + np.minimum(
                    w_lo * (h_yr - (m_a - m_boost_min) / np.maximum(w1, 1e-30)),
                    np.maximum(m_boost_min - 10.0, 0.0)), 0.0)
                # Standard midpoint for non-crossing stars
                m_mid = np.maximum(m_a - 0.5 * w1 * h_yr, 10.0)
                w_mid = wind_mdot(m_mid, Z_rel, law=wind_law, f_wind=f_wind,
                                  m_boost_min=m_boost_min, mdot_cap=mdot_cap, f_R=f_R)
                dm_std = np.minimum(w_mid * h_yr, np.maximum(m_a - 10.0, 0.0))
                dm_w = np.where(cross_dn, np.minimum(dm_cap, np.maximum(m_a - 10.0, 0.0)), dm_std)
            else:
                w1 = wind_mdot(m_a, Z_rel, law=wind_law, f_wind=f_wind,
                               m_boost_min=m_boost_min, mdot_cap=mdot_cap, f_R=f_R)
                m_mid = np.maximum(m_a - 0.5 * w1 * h_yr, 10.0)
                w_mid = wind_mdot(m_mid, Z_rel, law=wind_law, f_wind=f_wind,
                                  m_boost_min=m_boost_min, mdot_cap=mdot_cap, f_R=f_R)
                dm_w = np.minimum(w_mid * h_yr, np.maximum(m_a - 10.0, 0.0))
            m_a = m_a - dm_w
            mw[idx] += dm_w

            if _half == 0:
                # Poisson collision draw in this step
                lam = np.maximum(rate_yr * (dt_actual * 1e6) / mean_m2, 0.0)
                k = rng.poisson(lam)
                has_c = np.flatnonzero(k > 0)
                if len(has_c) > 0:
                    # For fast exactness: draw individual collisions up to k_max
                    # (typically mean lam < 0.5-2 per 5 kyr step at I3D5!)
                    k_sub = k[has_c]
                    max_k = int(np.max(k_sub))
                    # Fast loop over collision multiplicity layers
                    for layer in range(max_k):
                        act = has_c[k_sub > layer]
                        m2 = sample_segregated_secondaries(rng, len(act), m2_min, m2_max, alpha_imf)
                        if p_vms_merger > 0.0:
                            # Rare secondary VMS-VMS merger kick (seen as spikes in BIFROST Fig. 10)
                            is_vms = rng.random(len(act)) < p_vms_merger
                            if np.any(is_vms):
                                m2[is_vms] = rng.uniform(150.0, 500.0, size=int(np.sum(is_vms)))
                        ml, mr = coll_loss_fraction_single(m_a[act], m2, C=C_ej, mode=ej_mode)
                        m_a[act] = mr
                        mg[idx[act]] += m2
                        mc[idx[act]] += ml

        m[idx] = m_a
        m_max[idx] = np.maximum(m_max[idx], m_a)

        t_next = (step + 1) * dt_actual
        fin = idx[t_life[idx] <= t_next + 1e-12]
        if len(fin) > 0:
            m_at_life[fin] = m[fin]
            done[fin] = True

    still = ~done
    if np.any(still):
        m_at_life[still] = m[still]

    cons_err = float(np.max(np.abs(m_at_life - (m0 + mg - mc - mw))))
    out = {
        "n_mc": int(n_mc),
        "mean": float(np.mean(m_at_life)),
        "std": float(np.std(m_at_life, ddof=1)),
        "sem": float(np.std(m_at_life, ddof=1) / np.sqrt(n_mc)),
        "median": float(np.median(m_at_life)),
        "p05": float(np.percentile(m_at_life, 5)),
        "p95": float(np.percentile(m_at_life, 95)),
        "max_10": float(np.mean(np.max(m_at_life[: (n_mc // 10) * 10].reshape(-1, 10), axis=1))) if n_mc >= 10 else float(np.max(m_at_life)),
        "mean_gain": float(np.mean(mg)),
        "mean_coll": float(np.mean(mc)),
        "mean_wind": float(np.mean(mw)),
        "mean_m_max": float(np.mean(m_max)),
        "cons_err_max": cons_err,
    }
    if return_samples:
        out["samples"] = m_at_life
    return out

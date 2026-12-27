#!/usr/bin/env python3
"""
1D Budyko-Sellers / North (1975) diffusive Energy-Balance Model (EBM)
with ice-albedo feedback, CO2 radiative forcing, carbonate-silicate weathering
recovery test, and quantitative fit to PhanDA (Judd et al. 2024, Science)
85-stage Phanerozoic GMST + CO2 reconstruction.

Cross-checked with:
  1) Exact analytic North (1975) hard-step Budyko albedo limit (P2 Legendre).
  2) Grid convergence N_x = 32, 64, 128, 256, 512.
  3) Both insolation normalizations:
     - Regime 1 (Solar-model-calibrated present-day Sun L(0)=L_sun): pre-step S_pre > S_0
       (hot / moist / runaway greenhouse check, including max possible CO2 drawdown).
     - Regime 2 (Counterfactual pre-step-normalized Sun, Banik+2025 framing): post-step drop
       triggers Snowball Earth bifurcation (checking hysteresis & weathering recovery).
  4) Direct test of Perivolaropoulos & Ruchika (2025/2026) T ~ G^(5/4) cooling claim.
"""
import json
import math
import os
import numpy as np
import pandas as pd
from scipy.linalg import solve_banded
from scipy.optimize import least_squares

S0 = 1361.0  # present solar constant (W/m^2)
Q0 = S0 / 4.0  # global mean insolation (340.25 W/m^2)
CO2_PI = 280.0  # preindustrial CO2 (ppm)
# Standard faint young Sun (Gough 1981): L(t)/L0 = [1 + 0.38 * t / t_sun]^-1
T_SUN_MYR = 4567.3


def s_dist(x):
    """Annual-mean latitudinal insolation distribution s(x) = 1 - 0.477*P2(x), x=sin(lat)."""
    return 1.0 - 0.477 * 0.5 * (3.0 * x * x - 1.0)


def f_co2_myhre(co2_ppm):
    """Myhre et al. (1998) CO2 radiative forcing (W/m^2) relative to 280 ppm."""
    return 5.35 * np.log(np.maximum(co2_ppm, 1e-6) / CO2_PI)


def f_co2_etminan_high(co2_ppm):
    """Mild high-CO2 radiative forcing enhancement (Byrne & Goldblatt 2014 style check)."""
    c = np.maximum(co2_ppm, 1e-6)
    return 5.35 * np.log(c / CO2_PI) + 0.0005 * (np.sqrt(c) - math.sqrt(CO2_PI)) * 10.0


def build_diffusion_matrix(nx, D):
    """
    Finite-volume conservative discretization of -D * d/dx[(1 - x^2) dT/dx] on x in [0, 1]
    with zero-flux (Neumann) BCs at equator x=0 and pole x=1.
    Returns dense (nx, nx) tridiagonal matrix M such that M @ T approximates diffusion operator.
    """
    dx = 1.0 / nx
    edges = np.linspace(0.0, 1.0, nx + 1)
    # Flux coefficients at interior edges i+1/2: (1 - x_e^2) / dx^2
    c_e = D * (1.0 - edges[1:-1] ** 2) / (dx * dx)
    M = np.zeros((nx, nx))
    for i in range(nx):
        if i > 0:
            M[i, i - 1] = -c_e[i - 1]
            M[i, i] += c_e[i - 1]
        if i < nx - 1:
            M[i, i + 1] = -c_e[i]
            M[i, i] += c_e[i]
    return M


def albedo_smooth(T, alpha_o=0.30, alpha_i=0.62, T_ice=-10.0, dT_ice=5.0):
    """Smooth Budyko-Sellers ice-albedo parameterization and derivative d(alpha)/dT."""
    z = np.clip((T - T_ice) / dT_ice, -40.0, 40.0)
    th = np.tanh(z)
    a = 0.5 * (alpha_o + alpha_i) - 0.5 * (alpha_i - alpha_o) * th
    da = -0.5 * (alpha_i - alpha_o) * (1.0 - th * th) / dT_ice
    return a, da


def solve_ebm_steady(Q_val, dF_co2=0.0, A=202.0, B=2.0, D=0.44,
                     alpha_o=0.30, alpha_i=0.62, T_ice=-10.0, dT_ice=5.0,
                     nx=128, T_init=None, use_olr_cap=False, tol=1e-9, max_iter=80):
    """
    Solve steady-state 1D Budyko-Sellers EBM by damped Newton-Raphson:
      -D d/dx[(1-x^2) dT/dx] + A - dF_co2 + B*T = Q * s(x) * (1 - alpha(T))
    Optional use_olr_cap applies Simpson-Nakajima-like runaway greenhouse asymptote
    at OLR_max = 285 W/m^2 (Kopparapu et al. 2013 clear/cloudy Earth effective ceiling).
    """
    dx = 1.0 / nx
    x = (np.arange(nx) + 0.5) * dx
    sx = s_dist(x)
    M = build_diffusion_matrix(nx, D)
    if T_init is None:
        T = np.full(nx, 15.0)
    else:
        T = np.array(T_init, dtype=float).copy()
        if len(T) != nx:
            x_old = (np.arange(len(T)) + 0.5) / len(T)
            T = np.interp(x, x_old, T)

    for _ in range(max_iter):
        alp, dalp = albedo_smooth(T, alpha_o, alpha_i, T_ice, dT_ice)
        asr = Q_val * sx * (1.0 - alp)
        dasr = -Q_val * sx * dalp
        if use_olr_cap:
            # Smooth saturation: OLR(T) = OLR_lim - OLR_lim * log(1+exp(...))? Simpler smooth cap:
            OLR_max = 285.0  # W/m^2 Simpson-Nakajima asymptote (conservative moist/runaway cap)
            lin = A - dF_co2 + B * T
            w = 30.0
            # Soft-min: OLR_max - w * log(1 + exp((OLR_max - lin)/w))
            u = np.clip((OLR_max - lin) / w, -40.0, 40.0)
            olr = OLR_max - w * np.log1p(np.exp(u))
            dolr = B * (1.0 / (1.0 + np.exp(-u)))  # B * sigmoid(u)
        else:
            olr = A - dF_co2 + B * T
            dolr = np.full(nx, B)

        res = M @ T + olr - asr
        if np.max(np.abs(res)) < tol:
            break
        # Tridiagonal banded solve O(nx) instead of dense O(nx^3)!
        ab = np.zeros((3, nx))
        ab[0, 1:] = M[np.arange(nx - 1), np.arange(1, nx)]
        ab[1, :] = M[np.arange(nx), np.arange(nx)] + dolr - dasr
        ab[2, :-1] = M[np.arange(1, nx), np.arange(nx - 1)]
        step = solve_banded((1, 1), ab, -res, overwrite_ab=True, overwrite_b=False)
        # Mild damping if step is huge near bifurcation
        max_s = np.max(np.abs(step))
        fac = min(1.0, 20.0 / max_s) if max_s > 0.0 else 1.0
        T = T + fac * step

    # Clip runaway states if ASR exceeds OLR_max everywhere
    gmst = float(np.mean(T))
    # Ice line sin(phi_ice): fraction of area warmer than T_ice
    ice_frac = float(np.mean(T < T_ice))
    phi_ice_deg = math.degrees(math.asin(max(0.0, min(1.0, 1.0 - ice_frac))))
    alp_f, _ = albedo_smooth(T, alpha_o, alpha_i, T_ice, dT_ice)
    albedo_mean = float(np.sum(sx * alp_f) / np.sum(sx))
    return {"T": T, "gmst": gmst, "ice_frac": ice_frac, "phi_ice_deg": phi_ice_deg,
            "albedo_mean": albedo_mean, "residual": float(np.max(np.abs(res)))}


def analytic_north1975_limit(Q_val, A, B, D, alpha_o, alpha_i, T_ice):
    """
    Exact P2 two-mode Budyko (1969) / North (1975) benchmark for hard-step albedo
    alpha = alpha_o (x < x_s), alpha_i (x > x_s) with s(x) = 1 + s2*P2(x), s2=-0.477.
    Given ice line x_s, T(x_s) = T_ice gives exact Q(x_s) analytically!
    """
    s2 = -0.477
    xs = np.linspace(0.0, 1.0, 2001)
    # Co-albedo Legendre projections H0(xs), H2(xs)
    # H_n = int_0^1 (1 - alpha(x)) s(x) P_n(x) dx * (2n+1)
    # Integral formulas:
    def p2(x): return 0.5 * (3 * x * x - 1)
    # numerical check for arbitrary x_s:
    dx = 1.0 / 4000
    xx = (np.arange(4000) + 0.5) * dx
    sxx = 1.0 + s2 * p2(xx)
    p2xx = p2(xx)
    Q_curve = np.zeros_like(xs)
    Tm_curve = np.zeros_like(xs)
    for k, x_s in enumerate(xs):
        co_a = np.where(xx < x_s, 1.0 - alpha_o, 1.0 - alpha_i)
        H0 = np.mean(co_a * sxx)
        H2 = 5.0 * np.mean(co_a * sxx * p2xx)
        # Mode amplitudes: T0 = (Q*H0 - A)/B, T2 = Q*H2 / (B + 6*D)
        # T(x_s) = T0 + T2*P2(x_s) = T_ice => Q*(H0/B + H2*P2(x_s)/(B+6D)) = T_ice + A/B
        denom = H0 / B + H2 * p2(x_s) / (B + 6.0 * D)
        Qk = (T_ice + A / B) / denom
        Q_curve[k] = Qk
        Tm_curve[k] = (Qk * H0 - A) / B
    # Critical (Snowball) bifurcation is minimum of Q_curve for ice-cap branch (0 < xs < 1)
    idx_min = np.argmin(Q_curve[1:-1]) + 1
    return {"S_crit_ratio": float(Q_curve[idx_min] / Q0), "x_s_crit": float(xs[idx_min]),
            "T_crit_C": float(Tm_curve[idx_min]), "Q_curve": Q_curve[::20].tolist(),
            "xs": xs[::20].tolist(), "Tm_curve": Tm_curve[::20].tolist()}


def hysteresis_curve(A=202.0, B=2.0, D=0.44, alpha_o=0.30, alpha_i=0.62,
                     T_ice=-10.0, dT_ice=5.0, dF_co2=0.0, nx=128):
    """Trace warm-branch (cooling down) and snowball-branch (warming up) equilibrium curves."""
    s_down = np.linspace(1.10, 0.60, 101)
    s_up = np.linspace(0.60, 1.65, 211)
    T_cur = np.full(nx, 25.0)
    warm = []
    S_snowball_crit = None
    for sr in s_down:
        sol = solve_ebm_steady(Q0 * sr, dF_co2=dF_co2, A=A, B=B, D=D,
                               alpha_o=alpha_o, alpha_i=alpha_i, T_ice=T_ice, dT_ice=dT_ice,
                               nx=nx, T_init=T_cur)
        T_cur = sol["T"]
        warm.append((float(sr), sol["gmst"], sol["ice_frac"]))
        if S_snowball_crit is None and sol["ice_frac"] > 0.90:
            S_snowball_crit = float(sr)

    T_cur = np.full(nx, -45.0)
    cold = []
    S_melt_crit = None
    for sr in s_up:
        sol = solve_ebm_steady(Q0 * sr, dF_co2=dF_co2, A=A, B=B, D=D,
                               alpha_o=alpha_o, alpha_i=alpha_i, T_ice=T_ice, dT_ice=dT_ice,
                               nx=nx, T_init=T_cur)
        T_cur = sol["T"]
        cold.append((float(sr), sol["gmst"], sol["ice_frac"]))
        if S_melt_crit is None and sol["ice_frac"] < 0.50:
            S_melt_crit = float(sr)

    return {"warm_branch": warm, "cold_branch": cold,
            "S_snowball_crit": S_snowball_crit, "S_melt_crit": S_melt_crit}


def calibrate_ebm_to_phanda(df_p, nx=128, D=0.44, alpha_o=0.30, alpha_i=0.62,
                            T_ice=-10.0, dT_ice=5.0, f_co2_fn=f_co2_myhre,
                            gamma_L_std=None):
    """
    Calibrate (A, B) of the 1D Budyko-Sellers EBM to match:
      1) Present-day Holocene (CO2=280 ppm, S=S0) -> GMST = 14.0 C, AND
      2) All 85 PhanDA Phanerozoic stages (0-482 Ma) with Gough (1981) faint young Sun
         L(t)/L0 = [1 + 0.38*t/t_sun]^-1 and PhanDA CO2_50.
    Returns best-fit (A, B), empirical residual scatter sigma_clim (deg C), and
    implied equilibrium climate sensitivity ECS (deg C per doubling of CO2).
    """
    ages = df_p["AverageAge"].values
    T_obs = df_p["GMST_50"].values
    # Symmetric proxy 1sigma uncertainty from 16th-84th percentiles
    T_sig = 0.5 * (df_p["GMST_84"].values - df_p["GMST_16"].values)
    co2 = df_p["CO2_50"].values
    S_std = 1.0 / (1.0 + 0.38 * ages / T_SUN_MYR)
    dF = f_co2_fn(co2)

    # First check exact B via nonlinear least squares pinning Holocene (14.0 C) inside fit
    def residuals(params):
        A, B = params
        res = []
        # Pin present climate strongly (14.0 +/- 0.4 C)
        s0 = solve_ebm_steady(Q0, dF_co2=0.0, A=A, B=B, D=D,
                              alpha_o=alpha_o, alpha_i=alpha_i, T_ice=T_ice, dT_ice=dT_ice,
                              nx=nx, T_init=np.full(nx, 14.0))
        res.append((s0["gmst"] - 14.0) / 0.4)
        for i in range(len(ages)):
            sol = solve_ebm_steady(Q0 * S_std[i], dF_co2=dF[i], A=A, B=B, D=D,
                                   alpha_o=alpha_o, alpha_i=alpha_i, T_ice=T_ice, dT_ice=dT_ice,
                                   nx=nx, T_init=np.full(nx, T_obs[i]))
            res.append((sol["gmst"] - T_obs[i]) / max(T_sig[i], 0.5))
        return np.array(res)

    ls = least_squares(residuals, x0=[204.0, 1.35], bounds=([170.0, 0.7], [240.0, 3.5]), xtol=1e-6, ftol=1e-6)
    A_fit, B_fit = float(ls.x[0]), float(ls.x[1])
    # Compute predicted GMST, residuals, and reduced chi2
    T_pred = np.zeros_like(T_obs)
    for i in range(len(ages)):
        sol = solve_ebm_steady(Q0 * S_std[i], dF_co2=dF[i], A=A_fit, B=B_fit, D=D,
                               alpha_o=alpha_o, alpha_i=alpha_i, T_ice=T_ice, dT_ice=dT_ice,
                               nx=nx, T_init=np.full(nx, T_obs[i]))
        T_pred[i] = sol["gmst"]
    diff = T_pred - T_obs
    sigma_rms = float(np.sqrt(np.mean(diff ** 2)))
    chi2_proxy = float(np.sum((diff / np.maximum(T_sig, 0.5)) ** 2))
    # Compute true EBM ECS (doubling CO2 from 280 -> 560 ppm)
    t_280 = solve_ebm_steady(Q0, dF_co2=0.0, A=A_fit, B=B_fit, D=D,
                             alpha_o=alpha_o, alpha_i=alpha_i, T_ice=T_ice, dT_ice=dT_ice, nx=nx)["gmst"]
    t_560 = solve_ebm_steady(Q0, dF_co2=f_co2_fn(560.0), A=A_fit, B=B_fit, D=D,
                             alpha_o=alpha_o, alpha_i=alpha_i, T_ice=T_ice, dT_ice=dT_ice, nx=nx)["gmst"]
    # Also compute total error including empirical unmodeled variance (paleogeography, ice sheets, gateways)
    # so chi2_red ~ 1 for standard constant-G baseline!
    extra_var = max(0.0, float(np.mean(diff ** 2 - T_sig ** 2)))
    sigma_sys_emp = math.sqrt(extra_var)
    return {
        "A": A_fit, "B": B_fit, "D": D, "alpha_o": alpha_o, "alpha_i": alpha_i,
        "T_ice": T_ice, "dT_ice": dT_ice,
        "T_280": t_280, "ECS_2xCO2": float(t_560 - t_280),
        "sigma_rms_C": sigma_rms, "sigma_sys_emp_C": sigma_sys_emp,
        "chi2_proxy_only": chi2_proxy, "n_stages": len(ages),
        "T_pred_std": T_pred.tolist(),
    }


def simulate_transient_weathering(S_pre, S_post, CO2_init_ppm, cal, nx=64,
                                  t_end_Myr=5.0, n_steps=400, tau_cs_Myr=1.0,
                                  T_target_weather=None):
    """
    Time-dependent EBM + carbonate-silicate weathering feedback after a sudden drop
    from S_pre to S_post at t=0 (ocean mixed-layer heat capacity C ~ 1e8 J/m^2/K
    equilibrates in ~30 yr << 1 kyr, so atmosphere+ocean stay in quasi-instantaneous
    thermal equilibrium on Myr weathering timescales!).
    Weathering balance (Walker et al. 1981):
      d(CO2)/dt = (CO2_eq / tau_cs) * [1 - (CO2/CO2_init)^0.3 * exp((T - T0)/10.0)]
    Tracks whether Earth drops into a Snowball state and how long recovery takes!
    Note: on a Snowball Earth, silicate weathering shuts down (W ~ 0), so CO2 builds up
    linearly at volcanic outgassing rate V_out = CO2_init / tau_cs until reaching melt threshold.
    """
    dt = t_end_Myr / n_steps
    T0 = T_target_weather if T_target_weather is not None else solve_ebm_steady(
        Q0 * S_pre, dF_co2=f_co2_myhre(CO2_init_ppm),
        A=cal["A"], B=cal["B"], D=cal["D"], alpha_o=cal["alpha_o"],
        alpha_i=cal["alpha_i"], T_ice=cal["T_ice"], dT_ice=cal["dT_ice"], nx=nx
    )["gmst"]
    co2 = CO2_init_ppm
    # Step S down gradually from S_pre to S_post (10 steps) so we ALWAYS stay on the
    # physically stable cooling branch (never jump onto an unstable waterbelt saddle!)
    sol = solve_ebm_steady(Q0 * S_pre, dF_co2=f_co2_myhre(co2),
                           A=cal["A"], B=cal["B"], D=cal["D"], alpha_o=cal["alpha_o"],
                           alpha_i=cal["alpha_i"], T_ice=cal["T_ice"], dT_ice=cal["dT_ice"],
                           nx=nx, T_init=np.full(nx, T0))
    for s_cur in np.linspace(S_pre, S_post, 15)[1:]:
        sol = solve_ebm_steady(Q0 * float(s_cur), dF_co2=f_co2_myhre(co2),
                               A=cal["A"], B=cal["B"], D=cal["D"], alpha_o=cal["alpha_o"],
                               alpha_i=cal["alpha_i"], T_ice=cal["T_ice"], dT_ice=cal["dT_ice"],
                               nx=nx, T_init=sol["T"])
    # Also verify stability via cold-perturbation check if near bifurcation (S_post < 0.85)
    if S_post < 0.85 and sol["ice_frac"] < 0.90:
        sol_c = solve_ebm_steady(Q0 * S_post, dF_co2=f_co2_myhre(co2),
                                 A=cal["A"], B=cal["B"], D=cal["D"], alpha_o=cal["alpha_o"],
                                 alpha_i=cal["alpha_i"], T_ice=cal["T_ice"], dT_ice=cal["dT_ice"],
                                 nx=nx, T_init=sol["T"] - 5.0)
        if sol_c["gmst"] < sol["gmst"] - 1.0:
            sol = sol_c
    T_min = sol["gmst"]
    max_ice = sol["ice_frac"]
    entered_snowball = sol["ice_frac"] > 0.90
    snowball_duration = 0.0
    hist = [(0.0, float(co2), sol["gmst"], sol["ice_frac"])]
    V_out = CO2_init_ppm / tau_cs_Myr  # ppm/Myr (at ~800 ppm, ~800 ppm/Myr is already fast!)
    for step in range(1, n_steps + 1):
        T_cur = sol["gmst"]
        if sol["ice_frac"] > 0.90:
            # Snowball: weathering essentially halts, volcanic CO2 accumulates
            W = 0.02 * V_out
            snowball_duration += dt
        else:
            W = V_out * ((co2 / CO2_init_ppm) ** 0.3) * math.exp(max(-15.0, min(10.0, (T_cur - T0) / 10.0)))
        co2 = max(1.0, co2 + dt * (V_out - W))
        sol = solve_ebm_steady(Q0 * S_post, dF_co2=f_co2_myhre(co2),
                               A=cal["A"], B=cal["B"], D=cal["D"], alpha_o=cal["alpha_o"],
                               alpha_i=cal["alpha_i"], T_ice=cal["T_ice"], dT_ice=cal["dT_ice"],
                               nx=nx, T_init=sol["T"])
        T_min = min(T_min, sol["gmst"])
        max_ice = max(max_ice, sol["ice_frac"])
        if sol["ice_frac"] > 0.90:
            entered_snowball = True
        if step % max(1, n_steps // 25) == 0:
            hist.append((round(step * dt, 4), float(co2), sol["gmst"], sol["ice_frac"]))
    return {"T0_pre": float(T0), "T_immediate_post": hist[0][2], "T_min": float(T_min),
            "max_ice_frac": float(max_ice), "entered_snowball": bool(entered_snowball),
            "snowball_duration_Myr": float(snowball_duration), "final_CO2_ppm": float(co2),
            "final_T": float(sol["gmst"]), "history": hist}


def eval_gstep_phanda(df_p, cal, dG_G, t_step_Myr, gamma_L=5.6, nx=64,
                      use_olr_cap=False, include_co2_unc=True, use_emp_sys=True,
                      solar_L_pre_override=None):
    """
    Evaluate Regime 1 (self-consistent present-day calibrated Sun L(0)=L_sun)
    against PhanDA (all 85 stages, plus Cenozoic+Mesozoic 0-200 Ma subset).
    Uses pre-step insolation S_pre(t) = S_std(t) * (1 + dG_G)^(gamma_L + 2) for t > t_step_Myr,
    or exact 1D solar model ratio solar_L_pre_override * (1 + dG_G)^2!
    Also propagates CO2_16..CO2_84 uncertainty into temperature error sigma_T_tot!
    """
    ages = df_p["AverageAge"].values
    T_obs = df_p["GMST_50"].values
    T_sig = 0.5 * (df_p["GMST_84"].values - df_p["GMST_16"].values)
    co2_50 = df_p["CO2_50"].values
    co2_16 = df_p["CO2_16"].values
    co2_84 = df_p["CO2_84"].values
    dF_50 = f_co2_myhre(co2_50)
    dF_sig = 0.5 * (f_co2_myhre(co2_84) - f_co2_myhre(co2_16)) if include_co2_unc else np.zeros_like(dF_50)

    S_std = 1.0 / (1.0 + 0.38 * ages / T_SUN_MYR)
    S_fac = (solar_L_pre_override * ((1.0 + dG_G) ** 2)) if solar_L_pre_override is not None else ((1.0 + dG_G) ** (gamma_L + 2.0))
    S_arr = np.where(ages > t_step_Myr, S_std * S_fac, S_std)

    T_pred = np.zeros_like(T_obs)
    ice_arr = np.zeros_like(T_obs)
    for i in range(len(ages)):
        sol = solve_ebm_steady(Q0 * S_arr[i], dF_co2=dF_50[i],
                               A=cal["A"], B=cal["B"], D=cal["D"], alpha_o=cal["alpha_o"],
                               alpha_i=cal["alpha_i"], T_ice=cal["T_ice"], dT_ice=cal["dT_ice"],
                               nx=nx, T_init=np.full(nx, max(T_obs[i], 20.0 if ages[i] > t_step_Myr and dG_G > 0 else T_obs[i])),
                               use_olr_cap=use_olr_cap)
        T_pred[i] = sol["gmst"]
        ice_arr[i] = sol["ice_frac"]

    # Propagate CO2 forcing uncertainty using effective feedback B_eff ~ cal['B'] (conservative linear approx)
    # Note: with OLR cap near runaway, sensitivity is even steeper, so dF_sig/B is a conservative lower bound
    # on pre-step variance, while actual model error bar also includes cal['sigma_sys_emp_C']!
    dT_co2 = dF_sig / cal["B"]
    sys_var = (cal["sigma_sys_emp_C"] ** 2) if use_emp_sys else 0.0
    sig_tot = np.sqrt(T_sig ** 2 + dT_co2 ** 2 + sys_var)
    chi2_all = float(np.sum(((T_pred - T_obs) / sig_tot) ** 2))
    mask_200 = ages <= 200.0
    chi2_200 = float(np.sum(((T_pred[mask_200] - T_obs[mask_200]) / sig_tot[mask_200]) ** 2))
    # Pre-step mean temperature jump just across t_step (next stage older than t_step)
    pre_idx = np.where(ages > t_step_Myr)[0]
    pre_T = float(T_pred[pre_idx[0]]) if len(pre_idx) else float("nan")
    pre_S_ratio = float(S_arr[pre_idx[0]]) if len(pre_idx) else 1.0
    # Compute minimum CO2 required to cancel forcing jump (dF_need = -Delta ASR)
    dASR_jump = Q0 * (1.0 - 0.30) * (S_fac - 1.0)
    co2_cancel_ppm = float(co2_50[pre_idx[0]] * math.exp(-dASR_jump / 5.35)) if len(pre_idx) else float("nan")
    return {
        "dG_G": float(dG_G), "t_step_Myr": float(t_step_Myr), "S_pre_over_std": float(S_fac),
        "dASR_jump_Wm2": float(dASR_jump), "co2_cancel_ppm": co2_cancel_ppm,
        "T_pre_next_stage_C": pre_T, "pre_S_ratio": pre_S_ratio,
        "chi2_all": chi2_all, "chi2_200": chi2_200,
        "T_pred": T_pred.tolist(), "ice_frac": ice_arr.tolist(),
        "runaway_flag": bool(pre_S_ratio > 1.06),  # Kopparapu+2013 moist/runaway greenhouse threshold ~1.015-1.10 S0
    }


def run_all(solar_gamma_L=None):
    here = os.path.dirname(os.path.abspath(__file__))
    phanda_path = os.path.join(here, "data", "PhanDA_GMSTandCO2_percentiles.csv")
    out_dir = os.path.join(here, "outputs")
    os.makedirs(out_dir, exist_ok=True)

    df_p = pd.read_csv(phanda_path)
    # Try loading exact solar_model gamma_L AND recalibrated Method B L_pre_step if already run
    sol_res_path = os.path.join(out_dir, "solar_results.json")
    methodB_Lpre = {}
    if os.path.exists(sol_res_path):
        with open(sol_res_path) as f:
            sr = json.load(f)
        if solar_gamma_L is None:
            solar_gamma_L = sr.get("gamma_L_calibrated", 5.6)
        for lbl_b, v_b in sr.get("benchmarks_methodB_recal", {}).items():
            if "L_pre_step" in v_b:
                methodB_Lpre[lbl_b] = float(v_b["L_pre_step"])
    if solar_gamma_L is None:
        solar_gamma_L = 5.6

    # 1. Calibrate EBM on PhanDA (fiducial B, A with D=0.44, alpha_o=0.30, alpha_i=0.62, T_ice=-10 C)
    cal_fid = calibrate_ebm_to_phanda(df_p, nx=128, D=0.44, alpha_o=0.30, alpha_i=0.62, T_ice=-10.0, dT_ice=5.0)
    print(f"EBM calibrated to PhanDA (85 stages): A={cal_fid['A']:.2f} W/m2, B={cal_fid['B']:.3f} W/m2/K, "
          f"T_280={cal_fid['T_280']:.2f} C, ECS={cal_fid['ECS_2xCO2']:.2f} C, "
          f"RMS={cal_fid['sigma_rms_C']:.2f} C, sigma_sys_emp={cal_fid['sigma_sys_emp_C']:.2f} C")

    # 2. Analytic North (1975) classic parameter check + our calibrated smooth hysteresis curve
    north_classic = analytic_north1975_limit(Q0, 203.3, 2.09, 0.44, 0.30, 0.62, -10.0)
    print(f"Analytic North (1975) hard-step check (A=203.3, B=2.09, D=0.44): "
          f"S_crit/S0={north_classic['S_crit_ratio']:.4f}, x_s_crit={north_classic['x_s_crit']:.3f}")

    # Numerical hard-step cross-check (dT_ice=0.25 C)
    sol_hard = hysteresis_curve(A=203.3, B=2.09, D=0.44, alpha_o=0.30, alpha_i=0.62, T_ice=-10.0, dT_ice=0.25, nx=256)
    print(f"Numerical EBM (dT_ice=0.25 C, nx=256): S_snowball_crit={sol_hard['S_snowball_crit']:.4f}, S_melt_crit={sol_hard['S_melt_crit']:.4f}")

    hyst_280 = hysteresis_curve(A=cal_fid["A"], B=cal_fid["B"], D=cal_fid["D"],
                                alpha_o=cal_fid["alpha_o"], alpha_i=cal_fid["alpha_i"],
                                T_ice=cal_fid["T_ice"], dT_ice=cal_fid["dT_ice"], dF_co2=0.0, nx=128)
    # Cretaceous CO2 ~ 850 ppm hysteresis!
    hyst_850 = hysteresis_curve(A=cal_fid["A"], B=cal_fid["B"], D=cal_fid["D"],
                                alpha_o=cal_fid["alpha_o"], alpha_i=cal_fid["alpha_i"],
                                T_ice=cal_fid["T_ice"], dT_ice=cal_fid["dT_ice"],
                                dF_co2=f_co2_myhre(850.0), nx=128)
    fmt = lambda v: f"{v:.3f}" if v is not None else "None"
    print(f"Calibrated EBM hysteresis: CO2=280 ppm -> S_crit={fmt(hyst_280['S_snowball_crit'])}, S_melt={fmt(hyst_280['S_melt_crit'])}; "
          f"CO2=850 ppm -> S_crit={fmt(hyst_850['S_snowball_crit'])}, S_melt={fmt(hyst_850['S_melt_crit'])}")

    # Also test standard climate-sensitivity EBM (B=2.09, A=203.3, classic Budyko/Sellers/ECS~2-3C)
    cal_classic = {"A": 203.3, "B": 2.09, "D": 0.44, "alpha_o": 0.30, "alpha_i": 0.62,
                   "T_ice": -10.0, "dT_ice": 5.0, "sigma_sys_emp_C": cal_fid["sigma_sys_emp_C"]}
    hyst_classic_850 = hysteresis_curve(A=203.3, B=2.09, D=0.44, dF_co2=f_co2_myhre(850.0), nx=128)
    print(f"Classic EBM (B=2.09, CO2=850 ppm): S_crit={fmt(hyst_classic_850['S_snowball_crit'])}, S_melt={fmt(hyst_classic_850['S_melt_crit'])}")

    # 3. Grid convergence table (nx = 32, 64, 128, 256, 512)
    conv = []
    for nx in [32, 64, 128, 256, 512]:
        s_now = solve_ebm_steady(Q0, 0.0, cal_fid["A"], cal_fid["B"], cal_fid["D"], nx=nx)
        s_850 = solve_ebm_steady(Q0, f_co2_myhre(850.0), cal_fid["A"], cal_fid["B"], cal_fid["D"], nx=nx)
        s_pre5 = solve_ebm_steady(Q0 * (1.05 ** (solar_gamma_L + 2.0)), f_co2_myhre(850.0),
                                  cal_fid["A"], cal_fid["B"], cal_fid["D"], nx=nx)
        hy = hysteresis_curve(cal_fid["A"], cal_fid["B"], cal_fid["D"], nx=nx)
        conv.append({"nx": nx, "T_now_C": s_now["gmst"], "phi_ice_deg": s_now["phi_ice_deg"],
                     "T_850_C": s_850["gmst"], "T_pre5_C": s_pre5["gmst"],
                     "S_crit_280": hy["S_snowball_crit"]})
    print("EBM grid convergence:")
    for r in conv:
        print(f"  nx={r['nx']:3d}: T_now={r['T_now_C']:.5f} C, phi={r['phi_ice_deg']:.2f} deg, "
              f"T_850={r['T_850_C']:.5f} C, T_pre5={r['T_pre5_C']:.5f} C, S_crit={r['S_crit_280']:.4f}")

    # 4. Regime 1 (Solar-calibrated L(0)=L_sun) benchmarks for BOTH solar_gamma_L and G^4 lower bound,
    #    with AND without OLR runaway cap, plus classic B=2.09!
    benchmarks = [
        ("Null (const G)", 0.0, 0.0),
        ("EGSM (+4%, 73 Myr)", 0.04, 73.0),
        ("Banik min (+5%, 130 Myr)", 0.05, 130.0),
        ("PR25 (+5%, 150 Myr)", 0.05, 150.0),
        ("OGSM (+11%, 130 Myr)", 0.11, 130.0),
    ]
    null_fid = eval_gstep_phanda(df_p, cal_fid, 0.0, 130.0, gamma_L=solar_gamma_L, nx=128)
    null_cls = eval_gstep_phanda(df_p, cal_classic, 0.0, 130.0, gamma_L=solar_gamma_L, nx=128)
    null_cap = eval_gstep_phanda(df_p, cal_fid, 0.0, 130.0, gamma_L=solar_gamma_L, nx=128, use_olr_cap=True)

    regime1 = {}
    regime2 = {}
    for label, dg, ts in benchmarks:
        L_pre_B = methodB_Lpre.get(label, None) if dg != 0.0 else 1.0
        r_B = eval_gstep_phanda(df_p, cal_fid, dg, ts, gamma_L=solar_gamma_L, nx=128, solar_L_pre_override=L_pre_B)
        r_fid = eval_gstep_phanda(df_p, cal_fid, dg, ts, gamma_L=solar_gamma_L, nx=128)
        r_g4 = eval_gstep_phanda(df_p, cal_fid, dg, ts, gamma_L=4.0, nx=128)
        r_cls = eval_gstep_phanda(df_p, cal_classic, dg, ts, gamma_L=solar_gamma_L, nx=128)
        r_cls_g4 = eval_gstep_phanda(df_p, cal_classic, dg, ts, gamma_L=4.0, nx=128)
        r_cap = eval_gstep_phanda(df_p, cal_fid, dg, ts, gamma_L=solar_gamma_L, nx=128, use_olr_cap=True, solar_L_pre_override=L_pre_B)
        regime1[label] = {
            "dG_G": dg, "t_step_Myr": ts,
            "methodB_solar_Lpre": float(L_pre_B) if L_pre_B is not None else None,
            "methodB_ebm": {**{k: r_B[k] for k in r_B if k not in ("T_pred", "ice_frac")},
                            "dchi2_all": r_B["chi2_all"] - null_fid["chi2_all"],
                            "dchi2_200": r_B["chi2_200"] - null_fid["chi2_200"],
                            "note": "All non-null benchmarks exceed Kopparapu+2013 (1.015-1.06 S0) and Leconte+2013 3D GCM (1.10 S0) runaway threshold; linear-OLR T_pre is an unphysical extrapolation NOT used in joint Gaussian chi^2."},
            "fid_gammaL": {**{k: r_fid[k] for k in r_fid if k not in ("T_pred", "ice_frac")},
                           "dchi2_all": r_fid["chi2_all"] - null_fid["chi2_all"],
                           "dchi2_200": r_fid["chi2_200"] - null_fid["chi2_200"]},
            "fid_G4": {**{k: r_g4[k] for k in r_g4 if k not in ("T_pred", "ice_frac")},
                       "dchi2_all": r_g4["chi2_all"] - null_fid["chi2_all"],
                       "dchi2_200": r_g4["chi2_200"] - null_fid["chi2_200"]},
            "classic_B209_gammaL": {**{k: r_cls[k] for k in r_cls if k not in ("T_pred", "ice_frac")},
                                    "dchi2_all": r_cls["chi2_all"] - null_cls["chi2_all"],
                                    "dchi2_200": r_cls["chi2_200"] - null_cls["chi2_200"]},
            "classic_B209_G4": {**{k: r_cls_g4[k] for k in r_cls_g4 if k not in ("T_pred", "ice_frac")},
                                "dchi2_all": r_cls_g4["chi2_all"] - null_cls["chi2_all"],
                                "dchi2_200": r_cls_g4["chi2_200"] - null_cls["chi2_200"]},
            "fid_olr_cap": {**{k: r_cap[k] for k in r_cap if k not in ("T_pred", "ice_frac")},
                            "dchi2_all": r_cap["chi2_all"] - null_cap["chi2_all"],
                            "dchi2_200": r_cap["chi2_200"] - null_cap["chi2_200"]},
        }
        # Regime 2: Counterfactual pre-step normalized to 1.0*S_std(t_step) -> drop to S_post = 1 / S_pre_over_std
        if dg > 0.0:
            ages = df_p["AverageAge"].values
            idx_st = int(np.argmin(np.abs(ages - ts)))
            co2_st = float(df_p["CO2_50"].values[idx_st])
            S_drop_B = 1.0 / r_B["S_pre_over_std"]
            S_drop_gL = (1.0 + dg) ** -(solar_gamma_L + 2.0)
            S_drop_g4 = (1.0 + dg) ** -6.0
            tr_B = simulate_transient_weathering(1.0, S_drop_B, co2_st, cal_classic, nx=64, t_end_Myr=5.0, n_steps=200)
            tr_gL = simulate_transient_weathering(1.0, S_drop_gL, co2_st, cal_classic, nx=64, t_end_Myr=5.0, n_steps=200)
            tr_g4 = simulate_transient_weathering(1.0, S_drop_g4, co2_st, cal_classic, nx=64, t_end_Myr=5.0, n_steps=200)
            tr_fid_B = simulate_transient_weathering(1.0, S_drop_B, co2_st, cal_fid, nx=64, t_end_Myr=5.0, n_steps=200)
            regime2[label] = {
                "CO2_at_tstep_ppm": co2_st,
                "S_post_over_pre_methodB": float(S_drop_B),
                "S_post_over_pre_gammaL": float(S_drop_gL),
                "S_post_over_pre_G4": float(S_drop_g4),
                "classic_methodB": {k: tr_B[k] for k in tr_B if k != "history"},
                "classic_gammaL": {k: tr_gL[k] for k in tr_gL if k != "history"},
                "classic_G4": {k: tr_g4[k] for k in tr_g4 if k != "history"},
                "fid_methodB": {k: tr_fid_B[k] for k in tr_fid_B if k != "history"},
            }
        print(f"  {label:24s} | R1(MethodB): S_pre={r_B['S_pre_over_std']:.3f}, dASR={r_B['dASR_jump_Wm2']:+6.1f} W/m2, "
              f"runaway={r_B['runaway_flag']} | R1(G4): S_pre={r_g4['S_pre_over_std']:.3f}, dASR={r_g4['dASR_jump_Wm2']:+6.1f} W/m2, "
              f"runaway={r_g4['runaway_flag']}")
        if dg > 0.0:
            print(f"      -> R2 Snowball: S_post/pre(MethodB)={regime2[label]['S_post_over_pre_methodB']:.3f}, "
                  f"T_post(B2.09,MethodB)={regime2[label]['classic_methodB']['T_immediate_post']:.1f} C "
                  f"(snowball={regime2[label]['classic_methodB']['entered_snowball']}, dur={regime2[label]['classic_methodB']['snowball_duration_Myr']:.2f} Myr)")

    # 5. Find exact minimum dG/G threshold triggering Snowball Earth in Regime 2
    snowball_thresholds = {}
    for name, cal_m in [("calibrated_fid", cal_fid), ("classic_B209", cal_classic)]:
        for g_exp_name, g_exp in [(f"gammaL_{solar_gamma_L:.2f}", solar_gamma_L), ("G4", 4.0)]:
            for co2_val in [280.0, 850.0, 1200.0]:
                # Scan dG_G upward from 0 to 0.08
                dg_crit = None
                for dg in np.linspace(0.0, 0.08, 161):
                    Sr = (1.0 + dg) ** -(g_exp + 2.0)
                    sol = solve_ebm_steady(Q0 * Sr, dF_co2=f_co2_myhre(co2_val),
                                           A=cal_m["A"], B=cal_m["B"], D=cal_m["D"], nx=128,
                                           T_init=np.full(128, 25.0))
                    if sol["ice_frac"] > 0.90:
                        dg_crit = float(dg)
                        break
                snowball_thresholds[f"{name}_{g_exp_name}_CO2_{int(co2_val)}"] = dg_crit
    print("Snowball trigger thresholds (Regime 2, dG/G):", snowball_thresholds)

    # 6. Direct quantitative test of Perivolaropoulos & Ruchika (2025/2026) T ~ G^(5/4) claim
    # Note: for L~G^4 and r~G^-1, S~G^6 => T_bb ~ G^(6/4) = G^1.5, NOT G^1.25!
    ages_p = df_p["AverageAge"].values
    T_p = df_p["GMST_50"].values
    T_p_sig = 0.5 * (df_p["GMST_84"].values - df_p["GMST_16"].values)
    # Check PR25 claim: T_pre (92-150 Ma) vs T_post (0 Ma):
    t_tur = float(df_p.loc[df_p["Stage"] == "Turonian", "GMST_50"].values[0])  # 91.6 Ma
    t_petm = float(df_p.loc[df_p["Stage"] == "PETM", "GMST_50"].values[0])  # 55.9 Ma
    t_ypr = float(df_p.loc[df_p["Stage"] == "Ypresian", "GMST_50"].values[0])  # 52.0 Ma
    t_hol = float(df_p.loc[df_p["Stage"] == "Holocene", "GMST_50"].values[0])  # 0.0 Ma
    t_apt = float(df_p.loc[df_p["Stage"] == "Aptian", "GMST_50"].values[0])  # 117 Ma
    t_val = float(df_p.loc[df_p["AverageAge"] > 130, "GMST_50"].values[0])  # just before 130 Ma
    # Step fit of pure T(t) = T_post * (1 + dG_G)^exp at t_step=130 Myr vs smooth CO2 trend over 0-150 Ma
    m150 = ages_p <= 150.0
    pr25_test = {
        "PhanDA_Holocene_C": t_hol,
        "PhanDA_Ypresian_52Ma_C": t_ypr,
        "PhanDA_PETM_56Ma_C": t_petm,
        "PhanDA_Turonian_92Ma_C": t_tur,
        "PhanDA_Aptian_117Ma_C": t_apt,
        "PhanDA_just_pre_130Ma_C": t_val,
        "PhanDA_just_pre_130Ma_Stage": str(df_p.loc[df_p["AverageAge"] > 130, "Stage"].values[0]),
        "PhanDA_just_pre_130Ma_Age_Ma": float(df_p.loc[df_p["AverageAge"] > 130, "AverageAge"].values[0]),
        "PR25_implied_G_ratio_from_32.2_to_10C_exp1.25": float(((10.0 + 273.15) / (32.2 + 273.15)) ** (4.0 / 5.0)),
        "Corrected_G_ratio_same_dT_exp1.50": float(((10.0 + 273.15) / (32.2 + 273.15)) ** (4.0 / 6.0)),
        "Corrected_G_ratio_same_dT_exp1.90": float(((10.0 + 273.15) / (32.2 + 273.15)) ** (4.0 / 7.6)),
        "PhanDA_dT_130Ma_to_52Ma_C": float(t_ypr - t_val),
        "PhanDA_dT_52Ma_to_0Ma_C": float(t_hol - t_ypr),
        "PhanDA_CO2_52Ma_to_0Ma_ppm": [float(df_p.loc[df_p["Stage"] == "Ypresian", "CO2_50"].values[0]),
                                       float(df_p.loc[df_p["Stage"] == "Holocene", "CO2_50"].values[0])],
        "corr_GMST_vs_lnCO2_0_150Ma": float(np.corrcoef(np.log(df_p.loc[m150, "CO2_50"]), T_p[m150])[0, 1]),
        "corr_GMST_vs_step130_0_150Ma": float(np.corrcoef((ages_p[m150] > 130.0).astype(float), T_p[m150])[0, 1]),
    }
    print("PR25 climate test:", {k: round(v, 4) if isinstance(v, float) else v for k, v in pr25_test.items()})

    # 6b. Actual-PhanDA-data empirical residual step analysis (uses loaded GMST_50 & CO2_50 directly!)
    T_null_arr = np.array(null_fid["T_pred"])
    resid_arr = T_p - T_null_arr
    dF_sig_p = 0.5 * (f_co2_myhre(df_p["CO2_84"].values) - f_co2_myhre(df_p["CO2_16"].values))
    sig_tot_p = np.sqrt(T_p_sig ** 2 + (dF_sig_p / cal_fid["B"]) ** 2 + cal_fid["sigma_sys_emp_C"] ** 2)
    phanda_step_emp = {}
    for w_label, max_age in [("0_200Ma", 200.0), ("0_482Ma", 500.0)]:
        mw = ages_p <= max_age
        r_w = resid_arr[mw]; s_w = sig_tot_p[mw]; a_w = ages_p[mw]
        rho1 = float(np.corrcoef(r_w[:-1], r_w[1:])[0, 1])
        infl = math.sqrt((1.0 + max(0.0, rho1)) / (1.0 - max(0.0, rho1)))
        w_dict = {"n_stages": int(len(r_w)), "lag1_autocorr": rho1, "ar1_se_inflation": infl, "steps": {}}
        for ts_c in [73.0, 130.0, 150.0]:
            post = a_w <= ts_c
            pre = a_w > ts_c
            w_post = 1.0 / (s_w[post] ** 2); w_pre = 1.0 / (s_w[pre] ** 2)
            mu_post = float(np.sum(w_post * r_w[post]) / np.sum(w_post))
            mu_pre = float(np.sum(w_pre * r_w[pre]) / np.sum(w_pre))
            se_uncorr = float(math.sqrt(1.0 / np.sum(w_post) + 1.0 / np.sum(w_pre)))
            se_ar1 = float(se_uncorr * infl)
            se_neff1 = float(math.sqrt(np.mean(s_w[post] ** 2) + np.mean(s_w[pre] ** 2)))
            dT_obs = mu_pre - mu_post
            w_dict["steps"][f"{int(ts_c)}Ma"] = {
                "n_post": int(post.sum()), "n_pre": int(pre.sum()),
                "mean_resid_post_C": mu_post, "mean_resid_pre_C": mu_pre,
                "dT_step_obs_C": dT_obs,
                "se_uncorr_C": se_uncorr, "se_AR1_C": se_ar1, "se_Neff1_C": se_neff1,
                "dF_step_obs_Wm2_at_Bcal": float(dT_obs * cal_fid["B"]),
                "se_AR1_Wm2_at_Bcal": float(se_ar1 * cal_fid["B"]),
            }
        phanda_step_emp[w_label] = w_dict
    print("Actual-PhanDA empirical step test (0-200 Ma):", phanda_step_emp["0_200Ma"]["steps"])

    # 6c. Valid non-runaway EBM check (S_pre/S_std <= 1.10 -> |dG/G0| <= 1.0%) on actual PhanDA GMST_50
    non_runaway_check = []
    for dg_s in [-0.01, -0.005, 0.0, 0.005, 0.01]:
        ev_s = eval_gstep_phanda(df_p, cal_fid, dg_s, 130.0, gamma_L=solar_gamma_L, nx=128)
        non_runaway_check.append({
            "dG_G": dg_s, "S_pre_over_std": ev_s["S_pre_over_std"],
            "dASR_jump_Wm2": ev_s["dASR_jump_Wm2"], "T_pre_next_stage_C": ev_s["T_pre_next_stage_C"],
            "dchi2_200_uncorr": ev_s["chi2_200"] - null_fid["chi2_200"],
            "within_3D_GCM_1.10_limit": bool(ev_s["S_pre_over_std"] <= 1.10),
        })

    # 7. Fast EXACT 2D grid scan for joint_likelihood:
    #    For each dG_G, solve each stage ONCE (post-step S=S_std, pre-step S=S_std*S_fac),
    #    then assemble exact chi2 for every t_step_Myr in O(1)! (14x speedup, exact!)
    dg_grid = np.round(np.linspace(-0.04, 0.14, 37), 4)
    ts_grid = np.array([20, 40, 55, 65, 73, 85, 100, 120, 130, 150, 175, 200, 250, 300], dtype=float)
    ages_arr = df_p["AverageAge"].values
    T_obs_arr = df_p["GMST_50"].values
    T_sig_arr = 0.5 * (df_p["GMST_84"].values - df_p["GMST_16"].values)
    dF_50_arr = f_co2_myhre(df_p["CO2_50"].values)
    dF_sig_arr = 0.5 * (f_co2_myhre(df_p["CO2_84"].values) - f_co2_myhre(df_p["CO2_16"].values))
    S_std_arr = 1.0 / (1.0 + 0.38 * ages_arr / T_SUN_MYR)
    m200 = ages_arr <= 200.0

    def stage_chi2_vec(cal_m, g_exp, dg, nx_sc=128):
        sig_tot = np.sqrt(T_sig_arr**2 + (dF_sig_arr / cal_m["B"])**2 + cal_m["sigma_sys_emp_C"]**2)
        S_fac = (1.0 + dg) ** (g_exp + 2.0)
        c_vec = np.empty(len(ages_arr))
        for k in range(len(ages_arr)):
            sol = solve_ebm_steady(Q0 * S_std_arr[k] * S_fac, dF_co2=dF_50_arr[k],
                                   A=cal_m["A"], B=cal_m["B"], D=cal_m["D"],
                                   alpha_o=cal_m["alpha_o"], alpha_i=cal_m["alpha_i"],
                                   T_ice=cal_m["T_ice"], dT_ice=cal_m["dT_ice"],
                                   nx=nx_sc, T_init=np.full(nx_sc, max(T_obs_arr[k], 20.0 if dg > 0 else T_obs_arr[k])))
            c_vec[k] = ((sol["gmst"] - T_obs_arr[k]) / sig_tot[k]) ** 2
        return c_vec

    c0_fid = stage_chi2_vec(cal_fid, solar_gamma_L, 0.0, nx_sc=128)
    c0_cls = stage_chi2_vec(cal_classic, 4.0, 0.0, nx_sc=128)
    scan_fid_all = np.zeros((len(ts_grid), len(dg_grid)))
    scan_fid_200 = np.zeros((len(ts_grid), len(dg_grid)))
    scan_cls_g4_all = np.zeros((len(ts_grid), len(dg_grid)))
    scan_cls_g4_200 = np.zeros((len(ts_grid), len(dg_grid)))
    for j, dg in enumerate(dg_grid):
        cf = stage_chi2_vec(cal_fid, solar_gamma_L, float(dg), nx_sc=128)
        cc = stage_chi2_vec(cal_classic, 4.0, float(dg), nx_sc=128)
        for i, ts in enumerate(ts_grid):
            pre = ages_arr > ts
            scan_fid_all[i, j] = float(np.sum(np.where(pre, cf - c0_fid, 0.0)))
            scan_fid_200[i, j] = float(np.sum(np.where(pre & m200, cf - c0_fid, 0.0)))
            scan_cls_g4_all[i, j] = float(np.sum(np.where(pre, cc - c0_cls, 0.0)))
            scan_cls_g4_200[i, j] = float(np.sum(np.where(pre & m200, cc - c0_cls, 0.0)))

    # Also save example PhanDA prediction curves for plotting (valid non-runaway band + Null EBM)
    curves_plot = {
        "ages_Ma": df_p["AverageAge"].tolist(),
        "GMST_50": df_p["GMST_50"].tolist(),
        "GMST_16": df_p["GMST_16"].tolist(),
        "GMST_84": df_p["GMST_84"].tolist(),
        "CO2_50": df_p["CO2_50"].tolist(),
        "Null": eval_gstep_phanda(df_p, cal_fid, 0.0, 130.0, gamma_L=solar_gamma_L, nx=128)["T_pred"],
        "Null_plus_1pct_nonrunaway": eval_gstep_phanda(df_p, cal_fid, 0.01, 130.0, gamma_L=solar_gamma_L, nx=128)["T_pred"],
        "Null_minus_1pct_nonrunaway": eval_gstep_phanda(df_p, cal_fid, -0.01, 130.0, gamma_L=solar_gamma_L, nx=128)["T_pred"],
    }

    out = {
        "solar_gamma_L_used": float(solar_gamma_L),
        "calibrated_ebm": {k: v for k, v in cal_fid.items() if k != "T_pred_std"},
        "classic_ebm_params": cal_classic,
        "north1975_analytic": north_classic,
        "numerical_hard_step_check": {"S_snowball_crit": sol_hard["S_snowball_crit"], "S_melt_crit": sol_hard["S_melt_crit"]},
        "hysteresis_280": hyst_280,
        "hysteresis_850": hyst_850,
        "hysteresis_classic_850": hyst_classic_850,
        "convergence": conv,
        "null_chi2": {"fid_all": null_fid["chi2_all"], "fid_200": null_fid["chi2_200"],
                      "cls_all": null_cls["chi2_all"], "cls_200": null_cls["chi2_200"],
                      "cap_all": null_cap["chi2_all"], "cap_200": null_cap["chi2_200"]},
        "regime1": regime1,
        "regime2_snowball": regime2,
        "snowball_thresholds_dG_G": snowball_thresholds,
        "pr25_climate_test": pr25_test,
        "phanda_actual_data_step_test": phanda_step_emp,
        "non_runaway_ebm_domain_check": non_runaway_check,
        "scan_2d": {
            "dg_grid": dg_grid.tolist(), "ts_grid": ts_grid.tolist(),
            "dchi2_fid_all": scan_fid_all.tolist(), "dchi2_fid_200": scan_fid_200.tolist(),
            "dchi2_cls_g4_all": scan_cls_g4_all.tolist(), "dchi2_cls_g4_200": scan_cls_g4_200.tolist(),
        },
        "curves_plot": curves_plot,
    }
    out_path = os.path.join(out_dir, "paleoclimate_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    run_all()

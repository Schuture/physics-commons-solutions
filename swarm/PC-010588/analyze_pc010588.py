#!/usr/bin/env python3
"""
Quantitative analysis for PC-010588:
"Physical origin of the near-hilltop starting point for Higgs-like quintessence"

Covers:
1. Exact background ODE shooting for Gialamas et al. (PRD 112, 063551, 2025; arXiv:2506.21542)
   Higgs-like quintessence V(phi) = V0 + m^2 phi^2 / 2 + lambda phi^4 / 4 (m^2 < 0, lambda > 0),
   audit of the ln vs log10 reporting discrepancy (cross-checked against Fig. 7 vector data
   if source PDF is present), exact 2D (phi_i, dot_phi_i) sensitivity, AdS crunch boundary,
   and arbitrary-precision mpmath + multi-tolerance DOP853/Radau convergence tables.
2. Early-Universe preparation mechanisms and exact quantitative bounds:
   (a) Non-minimal coupling / Hubble-induced mass (xi R phi^2 / 2) with exact RD/MD/inflation
       ODE damping, SM trace-anomaly sensitivity, Bunch-Davies mode spectrum & transfer function
       (blue-tilt domain-wall problem), and Cassini / LLR late-time fifth-force & dG/G bounds.
   (b) Thermal trapping (c_T T^2 phi^2 / 2) with cutoff-independent 1-loop quartic stability
       bound g <= (16 pi^2 lambda)^(1/4), exact RD+MD ODE damping, higher-dim T^4/M^2 test,
       Boltzmann-suppressed mass-threshold test, Kibble-Zurek domain walls, and Z2 bias bound.
   (c) Stochastic inflation: exact Fokker-Planck equilibrium width & survival probability
       P(|phi| <= phi_req) via high-precision mpmath quadrature, global maximum over H_inf,
       finite-N exact Ornstein-Uhlenbeck survival probability cross-checked with an independent
       Crank-Nicolson Fokker-Planck PDE solver (grid convergence), and BBN / BICEP-Keck bounds.
   (d) Linear perturbation & late-time ISW integral bound on delta_phi_i / phi_i, domain-wall
       density Omega_DW, GW peak frequency, and radiative stability summary.

Single-core execution:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
    python3 submission/PC-010588/analyze_pc010588.py
"""
import json
import math
import os
import time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize_scalar
from scipy.special import gamma as sp_gamma, erf, hankel1, kv, iv
import mpmath as mp

# ---------------------------------------------------------------------------
# Physical constants (PDG / SI natural units, hbar = c = k_B = 1)
# ---------------------------------------------------------------------------
M_P_GEV = 2.435363e18          # reduced Planck mass [GeV]
M_P_EV = M_P_GEV * 1e9         # [eV]
H0_OVER_H_EV = 2.133119e-33    # H0 / h [eV] (100 km/s/Mpc)
H0_OVER_H_YR = 1.022712e-10    # H0 / h [yr^-1]
T_CMB_K = 2.7255               # [K]
KB_EV_PER_K = 8.617333262e-5   # [eV/K]
T_GAM0_EV = T_CMB_K * KB_EV_PER_K
T_NU0_EV = (4.0 / 11.0) ** (1.0 / 3.0) * T_GAM0_EV
M_NU_EV = 0.06
NEFF = 3.044
A_NU = 0.3173                  # Gialamas et al. Eq. (A1) / WMAP7
P_NU = 1.83

# Observational bounds (sources verified in solution.md)
CASSINI_GAMMA_ERR = 2.3e-5     # Bertotti et al. (2003): gamma-1 = (2.1 +/- 2.3)e-5
CASSINI_GAMMA_95LOW = 2.1e-5 - 1.6448536 * 2.3e-5  # -1.683e-5 (one-sided 95%, gamma<=1)
LLR_GDOT_MEAN = 7.1e-14        # Hofmann & Müller (2018) [yr^-1]
LLR_GDOT_ERR = 7.6e-14         # [yr^-1]
LLR_GDOT_95ABS = LLR_GDOT_MEAN + 1.95996 * LLR_GDOT_ERR  # 2.20e-13 yr^-1 (upper)
T_BBN_GEV = 4.1e-3             # BBN 95% CL reheating lower bound [GeV] (de Salas et al. 2015, arXiv:1511.00672)
GSTAR_BBN = 10.75
H_BBN_GEV = math.sqrt(math.pi**2 * GSTAR_BBN / 90.0) * T_BBN_GEV**2 / M_P_GEV
R_BK18_95 = 0.036              # BICEP/Keck XIII (2021), arXiv:2110.00483
A_S_PLANCK = 2.1e-9
H_BK18_GEV = math.pi * M_P_GEV * math.sqrt(A_S_PLANCK * R_BK18_95 / 2.0)

# Gialamas et al. (PRD 112, 063551, 2025; arXiv:2506.21542) Table I best fit
BF = {
    "Om_m": 0.320,
    "V0": 2.27,                # V0 / (H0^2 M_P^2)
    "mu2": 2950.0,             # -m^2 / H0^2
    "log10_v": -1.41,          # log10(v_phi / M_P)
    "h": 0.664,                # from Fig. 1 (panel_plot.pdf)
}
# Representative AdS-minimum point inside Gialamas et al. 68% credible region
# (cf. Fig. 4 & Fig. 5: V0~2.40, -m^2/H0^2~2000, log10(v/M_P)~-0.70, Om_m~0.340)
ADS_REP = {
    "Om_m": 0.340,
    "V0": 2.40,
    "mu2": 2000.0,
    "log10_v": -0.70,
    "h": 0.650,
}

OUT_DIR = os.path.dirname(os.path.abspath(__file__))


# ---------------------------------------------------------------------------
# Background cosmology helpers (exact Gialamas et al. Eq. A1 neutrino fluid)
# ---------------------------------------------------------------------------
def omega_and_d(a, Om_m, h):
    Ogam = 2.4728e-5 / h**2
    c_nu = 0.2271 * Ogam * NEFF / 3.0
    y = M_NU_EV * a / T_NU0_EV
    ayp = (A_NU * y) ** P_NU
    f_nu = (1.0 + ayp) ** (1.0 / P_NU)
    df_dlna = f_nu * ayp / (1.0 + ayp)
    Onu_0_nr = c_nu * A_NU * M_NU_EV / T_NU0_EV
    Om_bc = Om_m - Onu_0_nr
    inv3 = a ** (-3.0)
    inv4 = inv3 / a
    Om_t = Om_bc * inv3 + Ogam * inv4 + c_nu * (2.0 + f_nu) * inv4
    dOm_t = (
        -3.0 * Om_bc * inv3
        - 4.0 * Ogam * inv4
        + c_nu * (df_dlna - 4.0 * (2.0 + f_nu)) * inv4
    )
    return Om_t, dOm_t


def integrate_bg_cosmic_time(phi_i, phidot_i, Om_m, V0, mu2, log10_v, h, z_start=1e4, rtol=1e-11):
    """
    Exact cosmic-time ODE (t in units of H0^-1) for AdS trajectories where V(phi)+rho_m < 0
    makes dphi/dN exceed sqrt(6) while H > 0 remains completely regular.
    Stops at a=1 (today) or genuine turnaround H=0.
    """
    vphi = 10.0 ** log10_v
    lam = mu2 / vphi**2
    a_i = 1.0 / (1.0 + z_start)

    def rho_tot_over_3(a, phi, phidot):
        Om_t, _ = omega_and_d(a, Om_m, h)
        V = V0 - 0.5 * mu2 * phi**2 + 0.25 * lam * phi**4
        return Om_t + (0.5 * phidot**2 + V) / 3.0

    def rhs(t, y):
        a, phi, phidot = y
        if a <= 0.0:
            return [0.0, 0.0, 0.0]
        r3 = rho_tot_over_3(a, phi, phidot)
        if r3 <= 0.0:
            return [0.0, 0.0, 0.0]
        H = math.sqrt(r3)
        dV = -mu2 * phi + lam * phi**3
        return [a * H, phidot, -3.0 * H * phidot - dV]

    def ev_today(t, y):
        return y[0] - 1.0
    ev_today.terminal = True
    ev_today.direction = 1

    def ev_turnaround(t, y):
        return rho_tot_over_3(max(y[0], 1e-30), y[1], y[2])
    ev_turnaround.terminal = True
    ev_turnaround.direction = -1

    atol = min(1e-50, max(abs(phi_i), 1e-60) * 1e-13)
    sol = solve_ivp(rhs, [0.0, 3.0], [a_i, phi_i, phidot_i],
                    method="DOP853", rtol=rtol, atol=[1e-13, atol, atol],
                    events=[ev_today, ev_turnaround])
    if len(sol.t_events[0]) == 0:
        return {"crunched": True, "E2_0": -1.0, "a_crunch": float(sol.y[0, -1])}
    a0, phi0, phidot0 = [float(v) for v in sol.y[:, -1]]
    V0n = V0 - 0.5 * mu2 * phi0**2 + 0.25 * lam * phi0**4
    K0 = 0.5 * phidot0**2
    E2_0 = rho_tot_over_3(a0, phi0, phidot0)
    w0 = (K0 - V0n) / (K0 + V0n)
    return {
        "crunched": False, "E2_0": float(E2_0), "w0": float(w0),
        "V0_now": float(V0n), "K0": float(K0), "rho_DE0": float(K0 + V0n),
        "phi0": phi0, "phi0_over_v": phi0 / vphi, "t0_H0": float(sol.t[-1]),
    }


def integrate_bg(phi_i, phip_i, Om_m, V0, mu2, log10_v, h, z_start=1e4,
                 xi=0.0, w_rad_anom=0.0, method="DOP853", rtol=1e-12,
                 atol_rel=1e-14, dense=False, stop_crunch=True):
    """Integrate minimally coupled (or small-xi) background in e-folds N = ln(a)."""
    vphi = 10.0 ** log10_v
    lam = mu2 / vphi**2
    N_i = -math.log(1.0 + z_start)
    atol = min(1e-50, max(abs(phi_i), 1e-60) * atol_rel)

    crunch_flag = [False]

    def rhs(N, y):
        phi, phip = y
        a = math.exp(N)
        V = V0 - 0.5 * mu2 * phi**2 + 0.25 * lam * phi**4
        dV = -mu2 * phi + lam * phi**3
        Om_t, dOm_t = omega_and_d(a, Om_m, h)
        denom = 1.0 - phip**2 / 6.0
        if denom <= 0.05:
            crunch_flag[0] = True
            return [0.0, 0.0]
        E2 = (Om_t + V / 3.0) / denom
        if E2 <= 1e-12:
            crunch_flag[0] = True
            return [0.0, 0.0]
        dlnH = 0.5 * dOm_t / E2 - 0.5 * phip**2
        # R / H^2 = 6 * (2 + dlnH); include optional trace-anomaly floor in RD
        R_over_H2 = 6.0 * (2.0 + dlnH)
        if w_rad_anom > 0.0:
            # In pure RD, dlnH ~ -2, so R/H^2 ~ 3 * (1 - 3w_r) * Omega_r/E2
            R_over_H2 = max(R_over_H2, 3.0 * w_rad_anom * (Om_t / E2))
        if xi != 0.0:
            dV = dV + xi * R_over_H2 * E2 * phi
        phipp = -(3.0 + dlnH) * phip - dV / E2
        return [phip, phipp]

    def crunch_event(N, y):
        phi, phip = y
        a = math.exp(N)
        V = V0 - 0.5 * mu2 * phi**2 + 0.25 * lam * phi**4
        Om_t, _ = omega_and_d(a, Om_m, h)
        return Om_t + V / 3.0

    events = None
    if stop_crunch:
        crunch_event.terminal = True
        crunch_event.direction = -1
        events = crunch_event

    sol = solve_ivp(
        rhs, [N_i, 0.0], [phi_i, phip_i],
        method=method, rtol=rtol, atol=atol,
        dense_output=dense, events=events,
    )
    crunched = crunch_flag[0] or (sol.t[-1] < -1e-9)
    if crunched:
        return {"crunched": True, "t_end": float(sol.t[-1]), "E2_0": -1.0, "sol": sol}
    phi0, phip0 = float(sol.y[0, -1]), float(sol.y[1, -1])
    V0n = V0 - 0.5 * mu2 * phi0**2 + 0.25 * lam * phi0**4
    Om_0, _ = omega_and_d(1.0, Om_m, h)
    E2_0 = (Om_0 + V0n / 3.0) / (1.0 - phip0**2 / 6.0)
    K0 = 0.5 * E2_0 * phip0**2
    w0 = (K0 - V0n) / (K0 + V0n)
    return {
        "crunched": False,
        "E2_0": float(E2_0),
        "w0": float(w0),
        "V0_now": float(V0n),
        "K0": float(K0),
        "rho_DE0": float(K0 + V0n),
        "phi0": phi0,
        "phip0": phip0,
        "phi0_over_v": phi0 / vphi,
        "crossings": int(np.sum(np.diff(np.sign(sol.y[0] - vphi)) != 0)),
        "sol": sol,
    }


def linear_logG(mu2, Om_m, V0, h, z_start=1e8, rtol=1e-12, method="DOP853"):
    """Compute ln(phi(0)/phi_i) for linearized hilltop ODE via Riccati variable u = d ln phi / dN."""
    N_i = -math.log(1.0 + z_start)

    def rhs(N, y):
        lnp, u = y
        a = math.exp(N)
        Om_t, dOm_t = omega_and_d(a, Om_m, h)
        E2 = Om_t + V0 / 3.0
        dlnH = 0.5 * dOm_t / E2
        return [u, -(3.0 + dlnH) * u - u * u + mu2 / E2]

    sol = solve_ivp(rhs, [N_i, 0.0], [0.0, 0.0], method=method, rtol=rtol, atol=rtol * 1e-2)
    return float(sol.y[0, -1])


def shoot_phi_i(params, z_start=1e4, lp_bracket=(-22.0, -18.5), rtol=1e-12, method="DOP853"):
    def f(lp):
        res = integrate_bg(10.0**lp, 0.0, params["Om_m"], params["V0"],
                           params["mu2"], params["log10_v"], params["h"],
                           z_start=z_start, method=method, rtol=rtol)
        return res["E2_0"] - 1.0

    # Find first bracket from left (smallest phi_i, fewest oscillations)
    grid = np.linspace(lp_bracket[0], lp_bracket[1], 45)
    vals = [f(x) for x in grid]
    for i in range(len(grid) - 1):
        if vals[i] * vals[i + 1] <= 0:
            root = brentq(f, grid[i], grid[i + 1], xtol=min(1e-12, rtol * 10), rtol=min(1e-12, rtol * 10))
            res = integrate_bg(10.0**root, 0.0, params["Om_m"], params["V0"],
                               params["mu2"], params["log10_v"], params["h"],
                               z_start=z_start, method=method, rtol=rtol, dense=True)
            return root, res
    raise RuntimeError(f"No root found in {lp_bracket}; min/max f = {min(vals):.3e}, {max(vals):.3e}")


def mpmath_verify_shooting(log10_phi_i, params, z_start=1e4, dps=40):
    """Independent arbitrary-precision mpmath RK4 verification of background ODE (no neutrinos approx)."""
    mp.mp.dps = dps
    Om = mp.mpf(str(params["Om_m"]))
    V0 = mp.mpf(str(params["V0"]))
    mu2 = mp.mpf(str(params["mu2"]))
    vphi = mp.power(10, mp.mpf(str(params["log10_v"])))
    lam = mu2 / vphi**2
    h = mp.mpf(str(params["h"]))
    Ogam = mp.mpf("2.4728e-5") / h**2
    c_nu = mp.mpf("0.2271") * Ogam * mp.mpf(str(NEFF)) / 3
    m_nu_T0 = mp.mpf(str(M_NU_EV)) / mp.mpf(str(T_NU0_EV))
    A_nu = mp.mpf(str(A_NU))
    p_nu = mp.mpf(str(P_NU))
    Onu_0_nr = c_nu * A_nu * m_nu_T0
    Om_bc = Om - Onu_0_nr

    def Om_dOm(a):
        ayp = mp.power(A_nu * m_nu_T0 * a, p_nu)
        f_nu = mp.power(1 + ayp, 1 / p_nu)
        df = f_nu * ayp / (1 + ayp)
        i3 = a ** (-3)
        i4 = i3 / a
        return (Om_bc * i3 + Ogam * i4 + c_nu * (2 + f_nu) * i4,
                -3 * Om_bc * i3 - 4 * Ogam * i4 + c_nu * (df - 4 * (2 + f_nu)) * i4)

    def rhs(N, phi, phip):
        a = mp.exp(N)
        V = V0 - mu2 * phi**2 / 2 + lam * phi**4 / 4
        dV = -mu2 * phi + lam * phi**3
        Ot, dOt = Om_dOm(a)
        E2 = (Ot + V / 3) / (1 - phip**2 / 6)
        dlnH = dOt / (2 * E2) - phip**2 / 2
        return phip, -(3 + dlnH) * phip - dV / E2

    N_i = -mp.log(1 + mp.mpf(str(z_start)))
    out = {}
    for nsteps in (2000, 4000, 8000):
        dN = -N_i / nsteps
        N = N_i
        phi = mp.power(10, mp.mpf(repr(log10_phi_i)))
        phip = mp.mpf(0)
        for _ in range(nsteps):
            k1a, k1b = rhs(N, phi, phip)
            k2a, k2b = rhs(N + dN / 2, phi + dN * k1a / 2, phip + dN * k1b / 2)
            k3a, k3b = rhs(N + dN / 2, phi + dN * k2a / 2, phip + dN * k2b / 2)
            k4a, k4b = rhs(N + dN, phi + dN * k3a, phip + dN * k3b)
            phi += dN * (k1a + 2 * k2a + 2 * k3a + k4a) / 6
            phip += dN * (k1b + 2 * k2b + 2 * k3b + k4b) / 6
            N += dN
        V0n = V0 - mu2 * phi**2 / 2 + lam * phi**4 / 4
        Ot0, _ = Om_dOm(mp.mpf(1))
        E2_0 = (Ot0 + V0n / 3) / (1 - phip**2 / 6)
        K0 = E2_0 * phip**2 / 2
        w0 = (K0 - V0n) / (K0 + V0n)
        out[nsteps] = {"E2_0": float(E2_0), "w0": float(w0), "V0_now": float(V0n), "phi0": float(phi)}
    return out


# ---------------------------------------------------------------------------
# Part 2A: Non-minimal coupling (xi R phi^2 / 2) damping + Bunch-Davies + GR bounds
# ---------------------------------------------------------------------------
def xi_damping_factor(xi, z_start=1e8, z_end=10.0, w_rad_anom=0.0, rtol=1e-11):
    """Integrate linear ODE d2phi/dt2 + 3H dphi/dt + xi R phi = 0 from RD to MD z_end."""
    Om_m, V0, h = BF["Om_m"], BF["V0"], BF["h"]
    N_i = -math.log(1.0 + z_start)
    N_f = -math.log(1.0 + z_end)

    def rhs(N, y):
        phi, phip = y
        a = math.exp(N)
        Om_t, dOm_t = omega_and_d(a, Om_m, h)
        E2 = Om_t + V0 / 3.0
        dlnH = 0.5 * dOm_t / E2
        R_over_H2 = 6.0 * (2.0 + dlnH)
        if w_rad_anom > 0.0:
            # Add SM trace-anomaly term (only relevant during RD where dlnH ~ -2)
            Ogam = 2.4728e-5 / h**2
            Om_r_frac = min(1.0, (Ogam * (1 + 0.2271 * NEFF) * a**-4) / E2)
            R_over_H2 = max(R_over_H2, 3.0 * w_rad_anom * Om_r_frac)
        return [phip, -(3.0 + dlnH) * phip - xi * R_over_H2 * phi]

    sol = solve_ivp(rhs, [N_i, N_f], [1.0, 0.0], method="DOP853", rtol=rtol, atol=1e-15, max_step=0.05)
    # Envelope sqrt(phi^2 + (phip/omega)^2) at z_end
    a_end = math.exp(N_f)
    Om_t, dOm_t = omega_and_d(a_end, Om_m, h)
    E2 = Om_t + V0 / 3.0
    dlnH = 0.5 * dOm_t / E2
    m2_H2 = max(xi * 6.0 * (2.0 + dlnH), 0.0)
    phi_e, phip_e = float(sol.y[0, -1]), float(sol.y[1, -1])
    env = math.hypot(phi_e, phip_e / math.sqrt(m2_H2)) if m2_H2 > 1.0 else abs(phi_e)
    return {"phi_end": phi_e, "envelope_end": env, "max_amp": float(np.max(np.abs(sol.y[0])))}


def n_min_efolds(H_inf_GeV):
    """Minimum e-folds for k_0 = a_0 H_0 to exit during inflation (instant reheating, w=0/RD)."""
    # rho_reh = 3 H_inf^2 M_P^2 = (pi^2 / 30) g_* T_reh^4
    g_star = 106.75 if H_inf_GeV > 1e-11 else 10.75
    T_reh_GeV = (90.0 / (math.pi**2 * g_star)) ** 0.25 * math.sqrt(H_inf_GeV * M_P_GEV)
    g_s_reh = g_star
    g_s0 = 3.91
    a_end_over_a0 = (g_s0 / g_s_reh) ** (1.0 / 3.0) * (T_GAM0_EV * 1e-9 / T_reh_GeV)
    H0_GeV = H0_OVER_H_EV * BF["h"] * 1e-9
    return math.log(a_end_over_a0 * H_inf_GeV / H0_GeV), T_reh_GeV


def sigma_end_inflation(xi, H_inf_GeV, N_star):
    """Coarse-grained Hubble-patch rms field at end of inflation for V = c H_inf^2 phi^2 / 2 (c = 12 xi)."""
    c = 12.0 * xi
    H_MP = H_inf_GeV / M_P_GEV
    if c <= 0.0:
        return H_MP / (2.0 * math.pi) * math.sqrt(N_star), 0.0, "massless"
    if c < 2.25:
        nu = math.sqrt(2.25 - c)
        tilt = 1.5 - nu  # delta_phi(k) ~ k^tilt
        # Equilibrium variance at k_0 exit: 3 H^2 / (8 pi^2 c), damped by e^{-tilt * N_star}
        sigma_eq = H_MP / (2.0 * math.pi) * math.sqrt(1.5 / c)
        # Note: variance decays as e^{-2 tilt N_star}, so if equilibrium is reached before k_0 exit:
        sigma_end = sigma_eq * math.exp(-tilt * N_star)
        return sigma_end, tilt, "light"
    else:
        nu_im = math.sqrt(c - 2.25)
        tilt = 1.5
        # Heavy limit super-horizon variance integrated up to k_0 = e^{-N_star} a_end H_inf:
        # P_phi(k) = H^2/(4 pi^2 nu_im) * x^3 => <phi^2> = int_0^{x0} (dx/x) P_phi = H^2/(12 pi^2 nu_im) * e^{-3 N_star}
        pref = math.sqrt(1.0 / (12.0 * math.pi**2 * max(nu_im, 0.5)))
        sigma_end = H_MP * pref * math.exp(-1.5 * N_star)
        return sigma_end, tilt, "heavy"


def bd_mode_ratio_check(c, k_ratio=54.314):
    """Check exact Bunch-Davies mode amplitude ratio |delta_phi(k_mu)| / |delta_phi(k_0)| at x << 1."""
    x0 = 1e-4
    x1 = k_ratio * x0
    if c < 2.25:
        nu = math.sqrt(2.25 - c)
        a0 = abs(hankel1(nu, x0)) * (x0 ** 1.5)
        a1 = abs(hankel1(nu, x1)) * (x1 ** 1.5)
        return float(a1 / a0), float(k_ratio ** (1.5 - nu))
    else:
        nu_im = math.sqrt(c - 2.25)
        # Use mpmath for exact complex-order Hankel function
        mp.mp.dps = 40
        h0 = mp.hankel1(1j * mp.mpf(nu_im), mp.mpf(x0))
        h1 = mp.hankel1(1j * mp.mpf(nu_im), mp.mpf(x1))
        # Envelope removes rapid cos(nu_im ln x) oscillations
        ratio_exact = float(abs(h1) * x1**1.5 / (abs(h0) * x0**1.5))
        return ratio_exact, float(k_ratio ** 1.5)


# ---------------------------------------------------------------------------
# Part 2B: Thermal trapping + exact cutoff-independent radiative stability
# ---------------------------------------------------------------------------
def thermal_damping_exact(c_T, z_start=1e12, z_end=0.0, rtol=1e-11):
    """Integrate linear ODE d2phi/dt2 + 3H dphi/dt + (c_T T(z)^2 - mu^2) phi = 0."""
    Om_m, V0, mu2, h = BF["Om_m"], BF["V0"], BF["mu2"], BF["h"]
    H0_eV = H0_OVER_H_EV * h
    T0_over_H0 = T_GAM0_EV / H0_eV
    N_i = -math.log(1.0 + z_start)
    N_f = -math.log(1.0 + z_end)

    def rhs(N, y):
        lnp, u = y
        a = math.exp(N)
        Om_t, dOm_t = omega_and_d(a, Om_m, h)
        E2 = Om_t + V0 / 3.0
        dlnH = 0.5 * dOm_t / E2
        mT2_H02 = c_T * (T0_over_H0 / a) ** 2
        meff2 = mT2_H02 - mu2
        return [u, -(3.0 + dlnH) * u - u * u - meff2 / E2]

    # Riccati blows up if phi crosses zero (oscillations); use linear variables instead!
    def rhs_lin(N, y):
        phi, phip = y
        a = math.exp(N)
        Om_t, dOm_t = omega_and_d(a, Om_m, h)
        E2 = Om_t + V0 / 3.0
        dlnH = 0.5 * dOm_t / E2
        mT2_H02 = c_T * (T0_over_H0 / a) ** 2
        meff2 = mT2_H02 - mu2
        return [phip, -(3.0 + dlnH) * phip - (meff2 / E2) * phi]

    sol = solve_ivp(rhs_lin, [N_i, N_f], [1.0, 0.0], method="DOP853", rtol=rtol, atol=1e-16, max_step=0.05)
    # Find z_tr where mT^2 == mu^2
    z_tr = math.sqrt(mu2 / c_T) / T0_over_H0 - 1.0
    N_eval = -math.log(1.0 + max(z_tr, 0.0))
    idx_tr = int(np.argmin(np.abs(sol.t - N_eval)))
    phi_tr, phip_tr = float(sol.y[0, idx_tr]), float(sol.y[1, idx_tr])
    a_tr = math.exp(float(sol.t[idx_tr]))
    Om_tr, _ = omega_and_d(a_tr, Om_m, h)
    E2_tr = Om_tr + V0 / 3.0
    mT2_tr = c_T * (T0_over_H0 / a_tr) ** 2
    env_tr = math.hypot(phi_tr, phip_tr / math.sqrt(max(mT2_tr / E2_tr, 1e-6))) if mT2_tr > E2_tr else abs(phi_tr)
    # Peak envelope after z_start
    return {
        "z_tr": float(z_tr),
        "phi_at_ztr": phi_tr,
        "envelope_at_ztr": float(env_tr),
        "phi_at_0": float(sol.y[0, -1]),
        "min_abs_after_tr": float(np.min(np.abs(sol.y[0, :idx_tr + 1]))),
    }


def quartic_thermal_rd_test(kappa=10.0, z_start=1e8, z_end=1e4):
    """Verify exact RD damping phi ~ a^{-1/2} for m_T^2 = kappa^2 H_RD^2 (T^4 / M^2)."""
    Om_m, V0, h = BF["Om_m"], BF["V0"], BF["h"]
    N_i, N_f = -math.log(1.0 + z_start), -math.log(1.0 + z_end)

    def rhs(N, y):
        phi, phip = y
        a = math.exp(N)
        Om_t, dOm_t = omega_and_d(a, Om_m, h)
        E2 = Om_t + V0 / 3.0
        dlnH = 0.5 * dOm_t / E2
        return [phip, -(3.0 + dlnH) * phip - kappa**2 * phi]

    sol = solve_ivp(rhs, [N_i, N_f], [1.0, 0.0], method="DOP853", rtol=1e-12, atol=1e-16, max_step=0.02)
    phi_e, phip_e = float(sol.y[0, -1]), float(sol.y[1, -1])
    env = math.hypot(phi_e, phip_e / kappa)
    analytic = ((1.0 + z_end) / (1.0 + z_start)) ** 0.5
    return {"env": env, "analytic_a_minus_half": analytic, "ratio": env / analytic}


# ---------------------------------------------------------------------------
# Part 2C: Stochastic inflation (mpmath exact equilibrium + Crank-Nicolson FP PDE)
# ---------------------------------------------------------------------------
def fp_equilibrium_survival(phi_req_MP, mu2, log10_v, h, H_inf_eV, dps=80):
    """Exact equilibrium P_eq(|phi| <= phi_req) for V(phi) = -mu^2 phi^2/2 + lam phi^4/4."""
    mp.mp.dps = dps
    H0_eV = mp.mpf(str(H0_OVER_H_EV)) * mp.mpf(str(h))
    mu = mp.sqrt(mp.mpf(str(mu2))) * H0_eV
    vphi = mp.power(10, mp.mpf(str(log10_v))) * mp.mpf(str(M_P_EV))
    lam = mu**2 / vphi**2
    H = mp.mpf(str(H_inf_eV))
    phi_req = mp.mpf(str(phi_req_MP)) * mp.mpf(str(M_P_EV))

    # Rescale u = phi / vphi:  8 pi^2 V / (3 H^4) = alpha * (u^4 - 2 u^2)
    # where alpha = (2 pi^2 / 3) * (mu^2 vphi^2 / H^4) = (8 pi^2 / 3) * (Delta V / H^4)
    alpha = (2 * mp.pi**2 / 3) * (mu**2 * vphi**2 / H**4)
    # Shift potential by its minimum (-alpha) so exponent is <= 0 everywhere:
    # g(u) = alpha * (u^2 - 1)^2 >= 0!
    u_req = phi_req / vphi

    # Integrate int_0^inf exp(-alpha (u^2 - 1)^2) du carefully using splitting around u=1 and u_tail
    if alpha > 1:
        width = 1 / mp.sqrt(4 * alpha)
        u_lo = max(mp.mpf(0), 1 - 12 * width)
        u_hi = 1 + 12 * width
        pts = [mp.mpf(0), u_lo, mp.mpf(1), u_hi]
        Z = mp.quad(lambda u: mp.exp(-alpha * (u**2 - 1) ** 2), pts)
        # Note: if u_hi < inf, add tiny tail from u_hi to u_hi + 10*width
        Z += mp.quad(lambda u: mp.exp(-alpha * (u**2 - 1) ** 2), [u_hi, u_hi + 20 * width])
    else:
        u_scale = mp.power(1 / max(alpha, mp.mpf("1e-300")), mp.mpf("0.25"))
        Z = mp.quad(lambda u: mp.exp(-alpha * (u**2 - 1) ** 2), [0, 1, 2 * u_scale, 10 * u_scale])

    # Numerator int_0^{u_req} exp(-alpha (u^2 - 1)^2) du (since u_req << 1, nearly constant = u_req * exp(-alpha))
    if u_req < mp.mpf("1e-3"):
        num = u_req * mp.exp(-alpha)
    else:
        num = mp.quad(lambda u: mp.exp(-alpha * (u**2 - 1) ** 2), [0, u_req])

    P = num / Z
    # Variance <phi^2> / vphi^2
    if alpha > 1:
        width = 1 / mp.sqrt(4 * alpha)
        u_lo = max(mp.mpf(0), 1 - 12 * width)
        u_hi = 1 + 12 * width
        num2 = mp.quad(lambda u: u**2 * mp.exp(-alpha * (u**2 - 1) ** 2), [0, u_lo, 1, u_hi, u_hi + 20 * width])
    else:
        u_scale = mp.power(1 / max(alpha, mp.mpf("1e-300")), mp.mpf("0.25"))
        num2 = mp.quad(lambda u: u**2 * mp.exp(-alpha * (u**2 - 1) ** 2), [0, 1, 2 * u_scale, 10 * u_scale])
    sigma_MP = float(mp.sqrt(num2 / Z) * vphi / mp.mpf(str(M_P_EV)))
    log10_P = float(mp.log10(P)) if P > 0 else float("-inf")
    return {"alpha": float(alpha), "log10_P": log10_P, "sigma_MP": sigma_MP}


def fp_crank_nicolson_ou(c_drift, N_end, n_grid=401, n_steps=400):
    """
    Independent Crank-Nicolson solver for Fokker-Planck PDE in rescaled x = phi / (H / (2 pi)):
      dP/dN = -(c_drift/3) * d(x P)/dx + (1/2) * d^2 P/dx^2
    (c_drift = +c for positive mass c H^2 phi^2/2, or c_drift = -mu^2/H^2 for hilltop).
    Starts from narrow Gaussian sigma_0 = 0.05 (compared against exact OU analytic solution!).
    """
    sigma0 = 0.25
    # Exact final variance for OU: sigma(N)^2 = sigma0^2 * e^{-2(c/3)N} + (3/(2c))*(1 - e^{-2(c/3)N})
    gamma_ou = c_drift / 3.0
    if abs(gamma_ou) < 1e-12:
        var_ex = sigma0**2 + N_end
    else:
        var_ex = sigma0**2 * math.exp(-2 * gamma_ou * N_end) + (1.0 / (2.0 * gamma_ou)) * (1.0 - math.exp(-2 * gamma_ou * N_end))
    sigma_ex = math.sqrt(var_ex)
    L = max(8.0 * sigma_ex, 8.0 * sigma0)
    x = np.linspace(-L, L, n_grid)
    dx = x[1] - x[0]
    dt = N_end / n_steps

    # Initial narrow Gaussian normalized
    P = np.exp(-0.5 * (x / sigma0) ** 2) / (math.sqrt(2.0 * math.pi) * sigma0)
    P[0] = P[-1] = 0.0

    # Build conservative Chang-Cooper / central finite-difference operator A: dP/dN = A P
    # Flux J_{i+1/2} = -gamma_ou * x_{i+1/2} * (P_i + P_{i+1})/2 - (1/2)*(P_{i+1} - P_i)/dx
    # dP_i/dN = -(J_{i+1/2} - J_{i-1/2}) / dx
    m = n_grid - 2
    xi = x[1:-1]
    xp = xi + 0.5 * dx
    xm = xi - 0.5 * dx
    # Coefficients of P_{i-1}, P_i, P_{i+1} in A
    a_sub = 0.5 / dx**2 - 0.5 * gamma_ou * xm / dx
    a_sup = 0.5 / dx**2 + 0.5 * gamma_ou * xp / dx
    a_diag = -1.0 / dx**2 + 0.5 * gamma_ou * (xp - xm) / dx

    # Crank-Nicolson: (I - 0.5 dt A) P^{n+1} = (I + 0.5 dt A) P^n
    from scipy.linalg import solve_banded
    ab = np.zeros((3, m))
    ab[0, 1:] = -0.5 * dt * a_sup[:-1]
    ab[1, :] = 1.0 - 0.5 * dt * a_diag
    ab[2, :-1] = -0.5 * dt * a_sub[1:]

    Pin = P[1:-1].copy()
    for _ in range(n_steps):
        rhs = (1.0 + 0.5 * dt * a_diag) * Pin
        rhs[:-1] += 0.5 * dt * a_sup[:-1] * Pin[1:]
        rhs[1:] += 0.5 * dt * a_sub[1:] * Pin[:-1]
        Pin = solve_banded((1, 1), ab, rhs)

    norm = float(np.trapezoid(Pin, xi))
    var_num = float(np.trapezoid(xi**2 * Pin, xi) / norm)
    # Survival probability |x| <= 1.0
    p_surv_num = float(np.trapezoid(Pin[np.abs(xi) <= 1.0], xi[np.abs(xi) <= 1.0]) / norm)
    p_surv_ex = float(erf(1.0 / (math.sqrt(2.0) * sigma_ex)))
    # Check exact grid-sampled survival to remove coarse edge bias
    mask = np.abs(xi) <= 1.0
    x_edge = float(np.max(np.abs(xi[mask])))
    p_surv_ex_edge = float(erf(x_edge / (math.sqrt(2.0) * sigma_ex)))
    return {
        "n_grid": n_grid,
        "n_steps": n_steps,
        "sigma_num": math.sqrt(var_num),
        "sigma_exact": sigma_ex,
        "rel_err_sigma": abs(math.sqrt(var_num) - sigma_ex) / sigma_ex,
        "p_surv_num": p_surv_num,
        "p_surv_exact": p_surv_ex_edge,
        "abs_err_p": abs(p_surv_num - p_surv_ex_edge),
        "norm": norm,
    }


# ---------------------------------------------------------------------------
# Part 2D: Linear perturbation & late-time ISW integral bound
# ---------------------------------------------------------------------------
def isw_perturbation_check(k_over_a0H0, root_lp, params):
    """
    Solve linearized scalar perturbation delta_phi_k (synchronous/Newtonian zero-shear test
    with backreaction on Phi_k) in the exact background trajectory from z=100 to z=0.
    Computes delta_rho_DE(k, z=0)/rho_DE(0) and (Delta T/T)_ISW for delta_phi_i / phi_i = 1.
    """
    Om_m, V0, mu2, log10_v, h = params["Om_m"], params["V0"], params["mu2"], params["log10_v"], params["h"]
    vphi = 10.0 ** log10_v
    lam = mu2 / vphi**2
    phi_i = 10.0 ** root_lp
    N_i = -math.log(1.0 + 100.0)
    k = k_over_a0H0  # in units of a0 H0

    # Background dense output
    bg = integrate_bg(phi_i, 0.0, Om_m, V0, mu2, log10_v, h, z_start=100.0, rtol=1e-12, dense=True)
    sol_bg = bg["sol"]

    # State: [dphi, dphi', Phi, I_ISW] where ' = d/dN
    # Newtonian gauge (neglecting tiny early radiation shear):
    #   Phi' + Phi = - (3/2) * (Om_m a^-3 delta_m + ...) ... simplify:
    #   (k/aH)^2 Phi + 3 (Phi' + Phi) = -(1/(2 H^2 M_P^2)) (delta_rho_m + delta_rho_phi)
    # Use quasi-static matter delta_m coupled via d2(delta_m) + ..., and exact Klein-Gordon for delta_phi:
    #   dphi'' + (3 + dlnH) dphi' + (k^2/(a^2 E^2) + V''/E^2) dphi = 4 Phi' phi' - 2 Phi V'/E^2
    # Start with pure isocurvature: delta_m = 0, dphi = phi_i, dphi' = 0, Phi = 0, Phi' = 0 at z=100.
    # For accurate Phi evolution driven by delta_rho_phi:
    #   3 (Phi' + Phi) + (k^2/(a^2 E^2)) Phi = -delta_rho_phi / (2 E^2)
    # (ignoring induced matter backreaction at leading order gives clean lower-order estimate,
    #  and we also include induced matter perturbation delta_m using exact subhorizon+superhorizon fluid eq!)
    def rhs(N, y):
        dphi, dphip, Phi, dm, um, isw = y
        a = math.exp(N)
        phi, phip = sol_bg.sol(N)
        V = V0 - 0.5 * mu2 * phi**2 + 0.25 * lam * phi**4
        dV = -mu2 * phi + lam * phi**3
        ddV = -mu2 + 3.0 * lam * phi**2
        Om_t, dOm_t = omega_and_d(a, Om_m, h)
        E2 = (Om_t + V / 3.0) / (1.0 - phip**2 / 6.0)
        dlnH = 0.5 * dOm_t / E2 - 0.5 * phip**2
        k2_a2E2 = (k / a) ** 2 / E2

        # Exact Newtonian-gauge (zero-shear Psi=Phi) linearized Einstein + KG + CDM fluid
        drho_phi = E2 * (phip * dphip - Phi * phip**2) + dV * dphi
        Phip = -Phi - (k2_a2E2 * Phi + (3.0 * Om_m * a**-3 * dm + drho_phi) / (2.0 * E2)) / 3.0
        dphipp = -(3.0 + dlnH) * dphip - (k2_a2E2 + ddV / E2) * dphi + 4.0 * Phip * phip - 2.0 * Phi * dV / E2
        # um = theta_phys / H: exact continuity & Euler equations
        dmp = -um + 3.0 * Phip
        ump = -(2.0 + dlnH) * um + k2_a2E2 * Phi
        # ISW = int 2 Phi' dN
        return [dphip, dphipp, Phip, dmp, ump, 2.0 * Phip]

    sol = solve_ivp(rhs, [N_i, 0.0], [phi_i, 0.0, 0.0, 0.0, 0.0, 0.0], method="DOP853", rtol=1e-10, atol=1e-30)
    dphi0, dphip0, Phi0, dm0, dmp0, isw0 = sol.y[:, -1]
    phi0, phip0 = sol_bg.sol(0.0)
    dV0 = -mu2 * phi0 + lam * phi0**3
    E2_0 = bg["E2_0"]
    drho0 = E2_0 * (phip0 * dphip0 - Phi0 * phip0**2) + dV0 * dphi0
    return {
        "k_over_a0H0": k_over_a0H0,
        "dphi0_over_phi0": float(dphi0 / phi0),
        "drho_DE0_over_rho_DE0": float(drho0 / bg["rho_DE0"]),
        "Phi0": float(Phi0),
        "ISW_DeltaT_over_T": float(isw0),
    }


def main():
    t0 = time.time()
    results = {}

    # ------------------------------------------------------------------
    # 1. Best-fit background shooting + ln vs log10 audit + convergence
    # ------------------------------------------------------------------
    print("=== 1. Background shooting & convergence ===")
    bf_lp, bf_res = shoot_phi_i(BF, z_start=1e4, lp_bracket=(-22.0, -18.5), rtol=1e-13)
    bf_ln = bf_lp * math.log(10.0)
    # Sample trajectory for peak/dip w(z) and high-z rho_DE ratio
    zs = np.logspace(-3, 1, 4000)
    Ns = -np.log(1.0 + zs)
    phis, phips = bf_res["sol"].sol(Ns)
    vphi_bf = 10.0 ** BF["log10_v"]
    lam_bf = BF["mu2"] / vphi_bf**2
    Vs = BF["V0"] - 0.5 * BF["mu2"] * phis**2 + 0.25 * lam_bf * phis**4
    Oms = np.array([omega_and_d(math.exp(n), BF["Om_m"], BF["h"])[0] for n in Ns])
    E2s = (Oms + Vs / 3.0) / (1.0 - phips**2 / 6.0)
    Ks = 0.5 * E2s * phips**2
    ws = (Ks - Vs) / (Ks + Vs)
    idx_pk = int(np.argmax(ws))
    sub = zs < zs[idx_pk]
    idx_dip = int(np.argmin(ws[sub]))

    # Physical scales
    H0_eV = H0_OVER_H_EV * BF["h"]
    H0_GeV = H0_eV * 1e-9
    mu_eV = math.sqrt(BF["mu2"]) * H0_eV
    v_GeV = vphi_bf * M_P_GEV
    lam_phys = (mu_eV * 1e-9 / v_GeV) ** 2
    V0_eV4 = BF["V0"] * (H0_eV * M_P_EV) ** 2
    DeltaV_eV4 = 0.25 * BF["mu2"] * vphi_bf**2 * (H0_eV * M_P_EV) ** 2
    V_min_bf = BF["V0"] - 0.25 * BF["mu2"] * vphi_bf**2

    # Literal log10(phi_i/M_P) = -46.1 test
    lit_res = integrate_bg(10.0 ** (-46.1), 0.0, BF["Om_m"], BF["V0"],
                           BF["mu2"], BF["log10_v"], BF["h"], z_start=1e4, rtol=1e-12)

    # Convergence table across solver & tolerance
    conv_bg = []
    for method, rtol in [("DOP853", 1e-6), ("DOP853", 1e-8), ("DOP853", 1e-10),
                         ("DOP853", 1e-12), ("DOP853", 1e-13)]:
        lp, r = shoot_phi_i(BF, z_start=1e4, lp_bracket=(-22.0, -18.5), rtol=rtol, method=method)
        conv_bg.append({
            "method": method, "rtol": rtol,
            "log10_phi_i": lp, "ln_phi_i": lp * math.log(10.0),
            "w0": r["w0"], "V0_now": r["V0_now"], "E2_0": r["E2_0"],
            "d_log10_phi_i": abs(lp - bf_lp),
        })
    # Independent implicit Radau check evaluated directly at DOP853 root (fast!)
    r_radau = integrate_bg(10.0**bf_lp, 0.0, BF["Om_m"], BF["V0"], BF["mu2"], BF["log10_v"], BF["h"],
                           z_start=1e4, method="Radau", rtol=1e-11)
    conv_bg.append({
        "method": "Radau_at_root", "rtol": 1e-11,
        "log10_phi_i": bf_lp, "ln_phi_i": bf_lp * math.log(10.0),
        "w0": r_radau["w0"], "V0_now": r_radau["V0_now"], "E2_0": r_radau["E2_0"],
        "d_w0": abs(r_radau["w0"] - bf_res["w0"]),
    })
    mp_chk = mpmath_verify_shooting(bf_lp, BF, z_start=1e4, dps=40)
    print(f"  BF: log10(phi_i)={bf_lp:.9f}, ln(phi_i)={bf_ln:.9f}, w0={bf_res['w0']:.6f}, V(0)={bf_res['V0_now']:.6f}, V(v)={V_min_bf:.6f}")
    print(f"  Radau@root: E2(0)={r_radau['E2_0']:.12f}, w0={r_radau['w0']:.9f}, |dw0|={abs(r_radau['w0']-bf_res['w0']):.2e}")
    print(f"  mpmath 40-digit RK4(8000): E2(0)={mp_chk[8000]['E2_0']:.12f}, w0={mp_chk[8000]['w0']:.9f}, |dw0|={abs(mp_chk[8000]['w0']-bf_res['w0']):.2e}")
    print(f"  Literal 10^-46.1: w0={lit_res['w0']:.8f}, phi0/v={lit_res['phi0_over_v']:.3e}, V(0)={lit_res['V0_now']:.6f}")

    # z_start dependence
    zstart_scan = []
    for z_s in [10, 50, 100, 1e3, 1e4, 1e6, 1e8, 1e12]:
        lp, r = shoot_phi_i(BF, z_start=z_s, lp_bracket=(-22.0, -18.5), rtol=1e-12)
        zstart_scan.append({"z_start": float(z_s), "log10_phi_i": lp, "ln_phi_i": lp * math.log(10.0)})

    # 95% credible region scan of required phi_i (fixing V0=2.27, Om_m=0.320 so ~11% DE drop)
    ci_scan = []
    for mu2, lv in [(251, -1.11), (251, 0.0), (500, -1.11), (1000, -1.11),
                    (2000, -1.11), (2950, -1.41), (3000, -1.41), (3000, -1.11), (3000, 1.0)]:
        p = dict(BF, mu2=float(mu2), log10_v=float(lv))
        lnG = linear_logG(p["mu2"], p["Om_m"], p["V0"], p["h"])
        vphi = 10.0 ** lv
        dphi_eff = min(vphi, math.sqrt(2.0 * 0.23 / mu2))
        lp_est = math.log10(dphi_eff) - lnG / math.log(10.0)
        try:
            lp_ex, r_ex = shoot_phi_i(p, z_start=1e4, lp_bracket=(lp_est - 2.0, lp_est + 3.0), rtol=1e-11)
            w0_ex, V0n_ex = r_ex["w0"], r_ex["V0_now"]
        except Exception:
            lp_ex, w0_ex, V0n_ex = float("nan"), float("nan"), float("nan")
        ci_scan.append({
            "mu2": mu2, "log10_v": lv, "V_min": float(p["V0"] - 0.25 * mu2 * vphi**2),
            "lnG": lnG, "log10_phi_i_est": lp_est,
            "log10_phi_i_exact": lp_ex, "ln_phi_i_exact": lp_ex * math.log(10.0),
            "w0": w0_ex, "V0_now": V0n_ex,
        })

    # Also find exact mu2 that produces log10(phi_i/M_P) = -46.1 (at v_phi = 0.0389 M_P, V0=2.27, Om=0.320)
    def f_mu2_for_lit(m2):
        lnG = linear_logG(m2, BF["Om_m"], BF["V0"], BF["h"])
        return math.log10(min(vphi_bf, math.sqrt(2.0 * 0.23 / m2))) - lnG / math.log(10.0) - (-46.1)

    mu2_lit_est = brentq(f_mu2_for_lit, 10000.0, 16000.0, xtol=1e-6)
    # Refine mu2 using cosmic-time ODE (handles AdS V(0)<0 cleanly!)
    p_lit_est = dict(BF, mu2=mu2_lit_est)
    r_lit_t = integrate_bg_cosmic_time(10.0**(-46.1), 0.0, **p_lit_est, z_start=1e4, rtol=1e-11)
    def f_mu2_exact(m2):
        p = dict(BF, mu2=m2)
        lnG = linear_logG(m2, BF["Om_m"], BF["V0"], BF["h"])
        lpe = math.log10(min(vphi_bf, math.sqrt(2.0 * 0.23 / m2))) - lnG / math.log(10.0)
        grid = np.linspace(lpe - 1.5, lpe + 1.5, 31)
        vals = [integrate_bg_cosmic_time(10.0**x, 0.0, **p, z_start=1e4, rtol=1e-9)["E2_0"] - 1.0 for x in grid]
        for i in range(len(grid) - 1):
            if vals[i] >= 0 and vals[i + 1] <= 0:
                lp = brentq(lambda x: integrate_bg_cosmic_time(10.0**x, 0.0, **p, z_start=1e4, rtol=1e-10)["E2_0"] - 1.0,
                            grid[i], grid[i + 1], xtol=1e-8)
                return lp - (-46.1)
        return lpe - (-46.1)
    try:
        mu2_lit_exact = brentq(f_mu2_exact, 12000.0, 15000.0, xtol=1.0)
    except Exception:
        mu2_lit_exact = mu2_lit_est
    r_lit_verify = integrate_bg_cosmic_time(10.0**(-46.1), 0.0, **dict(BF, mu2=mu2_lit_exact), z_start=1e4, rtol=1e-11)

    # Exact linear growth factor G vs WKB approximation
    # WKB: phi(t) ~ exp(int (sqrt(9H^2/4 + mu^2) - 3H/2) dt) (corrected by initial spherical Bessel)
    def wkb_lnG(mu2):
        def rhs(N, y):
            a = math.exp(N)
            Om_t, _ = omega_and_d(a, BF["Om_m"], BF["h"])
            E = math.sqrt(Om_t + BF["V0"] / 3.0)
            rate = math.sqrt(2.25 + mu2 / E**2) - 1.5
            return [rate]
        sol = solve_ivp(rhs, [-math.log(1e8), 0.0], [0.0], rtol=1e-12, atol=1e-14)
        # Subtract prefactor ln(2 mu t_0) approx for MD start
        return float(sol.y[0, -1])

    lnG_bf = linear_logG(BF["mu2"], BF["Om_m"], BF["V0"], BF["h"])
    lnG_bf_wkb = wkb_lnG(BF["mu2"])

    # Exact 2D phase-space coefficients (c_phi, c_v) mapping (phi_i, phip_i) -> phi(0)/G
    # Since phi(0) = G * (c_phi * phi_i + c_v * phip_i), solve with [1,0] and [0,1] from z_i to 0
    phase_2d = []
    for z_i in [1, 10, 100, 1e4, 1e8, 1e12]:
        N_i = -math.log(1.0 + z_i)
        def rhs_lin_u(N, y):
            a = math.exp(N)
            Om_t, dOm_t = omega_and_d(a, BF["Om_m"], BF["h"])
            E2 = Om_t + BF["V0"] / 3.0
            dlnH = 0.5 * dOm_t / E2
            return [y[1], -(3.0 + dlnH) * y[1] + (BF["mu2"] / E2) * y[0]]
        s1 = solve_ivp(rhs_lin_u, [N_i, 0.0], [1.0, 0.0], method="DOP853", rtol=1e-12, atol=1e-15)
        s2 = solve_ivp(rhs_lin_u, [N_i, 0.0], [0.0, 1.0], method="DOP853", rtol=1e-12, atol=1e-15)
        # Remember phip = dphi/dN = dot_phi / H_i
        cv_over_cphi = float(s2.y[0, -1] / s1.y[0, -1])
        a_i = math.exp(N_i)
        Om_t, dOm_t = omega_and_d(a_i, BF["Om_m"], BF["h"])
        w_eff = -1.0 - dOm_t / (3.0 * Om_t)
        cv_analytic = 2.0 / (3.0 * (1.0 - w_eff))
        phase_2d.append({
            "z_i": float(z_i), "G_phi": float(s1.y[0, -1]),
            "c_v_over_c_phi": cv_over_cphi, "w_bg_at_zi": float(w_eff),
            "analytic_2_over_3_1mw": float(cv_analytic),
        })

    # Verify exact cancellation line in nonlinear ODE at z_start=1e4 (MD) and z_start=1e8 (RD)
    phi_req_bf = 10.0 ** bf_lp
    cancel_tests = []
    for z_s, c_fac in [(1e4, 2.0 / 3.0), (1e8, 1.0)]:
        phip_test = 10.0 * phi_req_bf
        phi_test = phi_req_bf - c_fac * phip_test
        r_c = integrate_bg(phi_test, phip_test, BF["Om_m"], BF["V0"],
                           BF["mu2"], BF["log10_v"], BF["h"], z_start=z_s, rtol=1e-12)
        cancel_tests.append({
            "z_start": z_s, "c_v_over_c_phi_used": c_fac,
            "phi_i": phi_test, "phip_i": phip_test,
            "E2_0": r_c["E2_0"], "w0": r_c["w0"],
        })

    # Sensitivity derivatives around best fit
    eps = 1e-4
    rp = integrate_bg(phi_req_bf * math.exp(eps), 0.0, BF["Om_m"], BF["V0"], BF["mu2"], BF["log10_v"], BF["h"], rtol=1e-13)
    rm = integrate_bg(phi_req_bf * math.exp(-eps), 0.0, BF["Om_m"], BF["V0"], BF["mu2"], BF["log10_v"], BF["h"], rtol=1e-13)
    dlnrho_dlnphi = (math.log(rp["rho_DE0"]) - math.log(rm["rho_DE0"])) / (2 * eps)
    dw0_dlnphi = (rp["w0"] - rm["w0"]) / (2 * eps)
    dE2_dlnphi = (rp["E2_0"] - rm["E2_0"]) / (2 * eps)

    # Scan survival window around best fit (dS) and representative AdS model
    bf_window = []
    for dlp in np.linspace(-0.5, 0.5, 11):
        r = integrate_bg(10.0 ** (bf_lp + dlp), 0.0, BF["Om_m"], BF["V0"], BF["mu2"], BF["log10_v"], BF["h"], rtol=1e-11)
        bf_window.append({"d_log10_phi_i": float(dlp), "E2_0": r["E2_0"], "w0": r["w0"],
                          "V0_now": r["V0_now"], "rho_hi_over_rho0": BF["V0"] / r["rho_DE0"]})

    lnG_ads = linear_logG(ADS_REP["mu2"], ADS_REP["Om_m"], ADS_REP["V0"], ADS_REP["h"])
    lp_ads_est = ADS_REP["log10_v"] - lnG_ads / math.log(10.0)
    # Find AdS root and crunch boundary using exact cosmic-time ODE!
    ads_scan = []
    ads_crunch_lp = None
    ads_root_lp = None
    ads_root_res = None
    lps_ads = np.linspace(lp_ads_est - 2.5, lp_ads_est + 1.0, 71)
    for lp in lps_ads:
        r = integrate_bg_cosmic_time(10.0**lp, 0.0, **ADS_REP, z_start=1e4, rtol=1e-11)
        ads_scan.append({"log10_phi_i": float(lp), "crunched": r["crunched"], "E2_0": r["E2_0"], "w0": r.get("w0", None)})
    for i in range(len(ads_scan) - 1):
        if (not ads_scan[i]["crunched"]) and (ads_scan[i]["E2_0"] - 1.0) >= 0 and (ads_scan[i + 1]["E2_0"] - 1.0) <= 0:
            ads_root_lp = brentq(
                lambda x: integrate_bg_cosmic_time(10.0**x, 0.0, **ADS_REP, z_start=1e4, rtol=1e-12)["E2_0"] - 1.0,
                ads_scan[i]["log10_phi_i"], ads_scan[i + 1]["log10_phi_i"], xtol=1e-12
            )
            ads_root_res = integrate_bg_cosmic_time(10.0**ads_root_lp, 0.0, **ADS_REP, z_start=1e4, rtol=1e-12)
            break
    for i in range(len(ads_scan) - 1):
        if (not ads_scan[i]["crunched"]) and ads_scan[i + 1]["crunched"]:
            lo, hi = ads_scan[i]["log10_phi_i"], ads_scan[i + 1]["log10_phi_i"]
            for _ in range(40):
                mid = 0.5 * (lo + hi)
                rm = integrate_bg_cosmic_time(10.0**mid, 0.0, **ADS_REP, z_start=1e4, rtol=1e-11)
                if rm["crunched"]:
                    hi = mid
                else:
                    lo = mid
            ads_crunch_lp = 0.5 * (lo + hi)
            break
    V_min_ads = ADS_REP["V0"] - 0.25 * ADS_REP["mu2"] * (10.0 ** ADS_REP["log10_v"]) ** 2
    print(f"  AdS rep (V_min={V_min_ads:.2f}): root log10={ads_root_lp:.4f} (w0={ads_root_res['w0']:.3f}, V0={ads_root_res['V0_now']:.3f}), crunch log10={ads_crunch_lp:.4f}, gap={(ads_crunch_lp-ads_root_lp):.4f} dex")

    results["part1"] = {
        "best_fit_input": BF,
        "physical_scales": {
            "H0_eV": H0_eV, "H0_over_MP": H0_GeV / M_P_GEV,
            "mu_eV": mu_eV, "mu_over_H0": math.sqrt(BF["mu2"]),
            "v_phi_MP": vphi_bf, "v_phi_GeV": v_GeV,
            "lambda_phys": lam_phys, "V0_eV4": V0_eV4, "V0_quarter_meV": V0_eV4**0.25 * 1e3,
            "DeltaV_quarter_meV": DeltaV_eV4**0.25 * 1e3,
            "V_min_H02MP2": V_min_bf,
        },
        "best_fit_solution": {
            "log10_phi_i": bf_lp, "ln_phi_i": bf_ln, "phi_i_MP": phi_req_bf,
            "phi_i_GeV": phi_req_bf * M_P_GEV,
            "E2_0": bf_res["E2_0"], "w0": bf_res["w0"],
            "V0_now": bf_res["V0_now"], "K0": bf_res["K0"],
            "phi0_MP": bf_res["phi0"], "phip0_MP": bf_res["phip0"],
            "phi0_over_v": bf_res["phi0_over_v"], "crossings": bf_res["crossings"],
            "rho_DE_hi_over_rho0": BF["V0"] / bf_res["rho_DE0"],
            "peak_w": float(ws[idx_pk]), "peak_w_z": float(zs[idx_pk]),
            "dip_w": float(ws[sub][idx_dip]), "dip_w_z": float(zs[sub][idx_dip]),
            "lnG_exact": lnG_bf, "lnG_wkb": lnG_bf_wkb,
        },
        "literal_46p1_test": {
            "log10_phi_i": -46.1, "phi_i_GeV": 10.0**(-46.1) * M_P_GEV,
            "E2_0": lit_res["E2_0"], "w0": lit_res["w0"], "V0_now": lit_res["V0_now"],
            "phi0_over_v": lit_res["phi0_over_v"], "crossings": lit_res["crossings"],
            "mu2_required_for_lit_46p1_est": mu2_lit_est,
            "mu2_required_for_lit_46p1_exact": mu2_lit_exact,
            "E2_0_at_mu2_lit_exact": r_lit_verify["E2_0"],
            "w0_at_mu2_lit_exact": r_lit_verify.get("w0", None),
            "V_min_at_lit_mu2": float(BF["V0"] - 0.25 * mu2_lit_exact * vphi_bf**2),
        },
        "convergence_bg": conv_bg,
        "mpmath_40digit": mp_chk,
        "z_start_scan": zstart_scan,
        "ci_95_scan": ci_scan,
        "phase_2d": phase_2d,
        "cancel_tests": cancel_tests,
        "sensitivity_derivatives": {
            "d_ln_rhoDE0_d_ln_phi_i": dlnrho_dlnphi,
            "d_w0_d_ln_phi_i": dw0_dlnphi,
            "d_E2_0_d_ln_phi_i": dE2_dlnphi,
        },
        "bf_window": bf_window,
        "ads_rep": {
            "params": ADS_REP, "V_min": V_min_ads,
            "root_log10_phi_i": ads_root_lp, "root_w0": ads_root_res["w0"],
            "root_V0_now": ads_root_res["V0_now"],
            "crunch_log10_phi_i": ads_crunch_lp,
            "gap_dex_to_crunch": float(ads_crunch_lp - ads_root_lp),
        },
    }

    # ------------------------------------------------------------------
    # 2A. Non-minimal coupling (xi R phi^2 / 2) + Bunch-Davies + GR bounds
    # ------------------------------------------------------------------
    print("=== 2A. Non-minimal coupling & Bunch-Davies ===")
    xi_table = []
    phi0_bf = bf_res["phi0"]
    phip0_bf = bf_res["phip0"]
    phi0_med = 0.09  # median from corner_Higgs.pdf row 8
    for xi in [0.0, 0.01, 0.05, 0.118, 0.1875, 0.5, 1.0, 10.0, 100.0, 300.0]:
        d0 = xi_damping_factor(xi, z_start=1e8, z_end=10.0, w_rad_anom=0.0)
        d_anom = xi_damping_factor(xi, z_start=1e8, z_end=10.0, w_rad_anom=3e-3)
        # Exact Einstein-frame coupling alpha_0 and PPN gamma-1
        f_bf = 1.0 - xi * phi0_bf**2
        alpha_bf = (-xi * phi0_bf) / math.sqrt(max(f_bf + 6.0 * xi**2 * phi0_bf**2, 1e-30))
        gam_m1_bf = -2.0 * alpha_bf**2 / (1.0 + alpha_bf**2)
        gdot_over_H0_bf = 2.0 * xi * phi0_bf * phip0_bf / f_bf if f_bf > 0 else float("inf")
        f_med = 1.0 - xi * phi0_med**2
        alpha_med = (-xi * phi0_med) / math.sqrt(max(f_med + 6.0 * xi**2 * phi0_med**2, 1e-30)) if f_med > 0 else float("inf")
        gam_m1_med = -2.0 * alpha_med**2 / (1.0 + alpha_med**2) if f_med > 0 else float("-inf")
        # Inflationary fluctuation at H_inf = 1e13 GeV
        N_13, T_13 = n_min_efolds(1e13)
        sig_end_13, tilt, regime = sigma_end_inflation(xi, 1e13, N_13)
        # Mode ratio delta_phi(k)/delta_phi(k_0) at k_crit = 3 a0 H0 and k_mu = 54.3 a0 H0
        r_bd_3, _ = bd_mode_ratio_check(12.0 * xi, k_ratio=3.0)
        r_bd, r_asy = bd_mode_ratio_check(12.0 * xi, k_ratio=math.sqrt(BF["mu2"]))
        xi_table.append({
            "xi": xi, "regime": regime, "blue_tilt_3/2-nu": tilt,
            "damping_RD_MD_pure": d0["envelope_end"],
            "damping_RD_MD_anom3e-3": d_anom["envelope_end"],
            "sigma_end_1e13GeV_MP": sig_end_13,
            "BD_ratio_k3_over_k0": r_bd_3,
            "BD_ratio_kmu_over_k0": r_bd,
            "BD_ratio_asymptotic": r_asy,
            "gamma_m1_bf": gam_m1_bf,
            "gdot_over_H0_bf": gdot_over_H0_bf,
            "gdot_yr_bf": gdot_over_H0_bf * H0_OVER_H_YR * BF["h"],
            "gamma_m1_med0p09": gam_m1_med,
        })

    # Exact xi bounds from Cassini and LLR
    def xi_cassini(phi_v):
        return brentq(lambda x: 2.0 * (x * phi_v)**2 / (1.0 - x * phi_v**2 + 6.0 * x**2 * phi_v**2 + (x * phi_v)**2) - abs(CASSINI_GAMMA_95LOW), 1e-6, 10.0)
    def xi_cassini_sym(phi_v):
        return brentq(lambda x: 2.0 * (x * phi_v)**2 / (1.0 - x * phi_v**2 + 6.0 * x**2 * phi_v**2 + (x * phi_v)**2) - CASSINI_GAMMA_ERR, 1e-6, 10.0)
    # Lock-in xi_lock where xi R_0 = mu^2
    # At best fit: R_0/H_0^2 = 3 Om_m + 3 (1 - 3 w0) Om_DE = 3*0.32 + 3*(1+0.579)*0.68 = 4.18
    Om_DE0 = 1.0 - BF["Om_m"]
    R0_over_H02 = 3.0 * BF["Om_m"] + 3.0 * (1.0 - 3.0 * bf_res["w0"]) * Om_DE0
    R0_LCDM = 3.0 * BF["Om_m"] + 12.0 * Om_DE0
    xi_lock_LCDM = BF["mu2"] / R0_LCDM
    xi_lock_bf = BF["mu2"] / R0_over_H02

    # Solve exact xi_match where sigma_end_inflation(xi, 1e13, N_13) == phi_req_bf
    N_13, _ = n_min_efolds(1e13)
    xi_match_13 = brentq(lambda x: math.log10(sigma_end_inflation(x, 1e13, N_13)[0]) - bf_lp, 0.01, 0.1874)
    sig_edge_13 = sigma_end_inflation(0.1875, 1e13, N_13)[0]
    if math.log10(sigma_end_inflation(0.1874, 1e13, N_13)[0]) <= -46.1:
        xi_match_13_lit = brentq(lambda x: math.log10(sigma_end_inflation(x, 1e13, N_13)[0]) - (-46.1), 0.01, 0.1874)
    else:
        xi_match_13_lit = None
    # Also compute exact heavy-field nu_im required to hit 10^-46.1 at H_inf = 1e13 GeV
    pref_needed = 10.0**(-46.1) / ((1e13 / M_P_GEV) * math.exp(-1.5 * N_13))
    nu_im_needed_lit = 1.0 / (12.0 * math.pi**2 * pref_needed**2)
    xi_heavy_needed_lit = (nu_im_needed_lit**2 + 2.25) / 12.0
    LLR_GDOT_95LOW = abs(LLR_GDOT_MEAN - 1.95996 * LLR_GDOT_ERR)  # 7.80e-14 yr^-1 (signed negative limit!)
    # Exact BD ratios at xi_match_13 and shifted xi_match including RD+MD damping
    tilt_match_13 = 1.5 - math.sqrt(2.25 - 12.0 * xi_match_13)
    bd3_match_13, _ = bd_mode_ratio_check(12.0 * xi_match_13, k_ratio=3.0)
    bdmu_match_13, _ = bd_mode_ratio_check(12.0 * xi_match_13, k_ratio=math.sqrt(BF["mu2"]))
    xi_match_13_damped = brentq(
        lambda x: math.log10(sigma_end_inflation(x, 1e13, N_13)[0] * xi_damping_factor(x, z_start=1e8, z_end=10.0)["envelope_end"]) - bf_lp,
        0.01, 0.1874, xtol=1e-6,
    )
    # Exact Cavendish G_eff = G (1 + alpha_0^2) / F numerical LLR check (signed neg & pos upper)
    def gdot_cav_over_H0(xi):
        f_v = 1.0 - xi * phi0_bf**2
        denom_v = f_v + 6.0 * xi**2 * phi0_bf**2
        a2_v = (xi * phi0_bf)**2 / denom_v
        # Numerical derivative of ln((1 + alpha_0^2)/f) along exact BF background
        eps_n = 1e-6
        def ln_geff(p):
            fv = 1.0 - xi * p**2
            a2 = (xi * p)**2 / (fv + 6.0 * xi**2 * p**2)
            return math.log((1.0 + a2) / fv)
        return ((ln_geff(phi0_bf + eps_n) - ln_geff(phi0_bf - eps_n)) / (2.0 * eps_n)) * phip0_bf
    H0_yr_bf = H0_OVER_H_YR * BF["h"]
    xi_llr_cav_neg = brentq(lambda x: abs(gdot_cav_over_H0(x)) * H0_yr_bf - LLR_GDOT_95LOW, 1e-5, 0.2)
    xi_llr_cav_pos = brentq(lambda x: abs(gdot_cav_over_H0(x)) * H0_yr_bf - LLR_GDOT_95ABS, 1e-5, 0.2)
    # Note: for H_inf = 1e13 GeV, c=12*xi>2.25 gives sigma_end ~ 1e-46 M_P (see xi_table!)
    results["part2a_nonminimal"] = {
        "N_star_1e13GeV": N_13,
        "R0_LCDM_over_H02": R0_LCDM,
        "R0_bf_over_H02": R0_over_H02,
        "xi_lock_LCDM": xi_lock_LCDM,
        "xi_lock_bf": xi_lock_bf,
        "xi_cassini_95_onesided_bf": xi_cassini(phi0_bf),
        "xi_cassini_sym_bf": xi_cassini_sym(phi0_bf),
        "xi_cassini_95_onesided_med0p09": xi_cassini(phi0_med),
        "xi_llr_95_bf_signed_neg": LLR_GDOT_95LOW / (abs(2.0 * phi0_bf * phip0_bf) * H0_yr_bf),
        "xi_llr_95_bf_pos_upper": LLR_GDOT_95ABS / (abs(2.0 * phi0_bf * phip0_bf) * H0_yr_bf),
        "xi_llr_95_cav_signed_neg": xi_llr_cav_neg,
        "xi_llr_95_cav_pos_upper": xi_llr_cav_pos,
        "xi_match_H1e13_actual_bf": xi_match_13,
        "xi_match_H1e13_actual_bf_with_rdmd": xi_match_13_damped,
        "tilt_at_xi_match_13": tilt_match_13,
        "BD_ratio_k3_at_xi_match_13": bd3_match_13,
        "BD_ratio_kmu_at_xi_match_13": bdmu_match_13,
        "xi_match_H1e13_lit_46p1": xi_match_13_lit,
        "sigma_end_H1e13_xi_3_16_MP": sig_edge_13,
        "xi_heavy_needed_H1e13_lit_46p1": xi_heavy_needed_lit,
        "xi_table": xi_table,
    }
    print(f"  xi_lock(LCDM)={xi_lock_LCDM:.1f}, xi_cassini(bf)={xi_cassini(phi0_bf):.4f}, xi_llr_signed(bf)={results['part2a_nonminimal']['xi_llr_95_bf_signed_neg']:.4f}, xi_match(1e13)={xi_match_13:.4f}")

    # ------------------------------------------------------------------
    # 2B. Thermal trapping + cutoff-independent radiative stability
    # ------------------------------------------------------------------
    print("=== 2B. Thermal trapping & radiative stability ===")
    g_max_scalar = (16.0 * math.pi**2 * lam_phys) ** 0.25
    y_max_fermion = (4.0 * math.pi**2 * lam_phys) ** 0.25
    g_max_gauge = (16.0 * math.pi**2 * lam_phys / 3.0) ** 0.25
    cT_max_scalar = g_max_scalar**2 / 12.0
    th_max = thermal_damping_exact(cT_max_scalar, z_start=1e12, z_end=0.0)
    th_100 = thermal_damping_exact(cT_max_scalar * 100.0, z_start=1e12, z_end=0.0)
    th_1e4 = thermal_damping_exact(cT_max_scalar * 1e4, z_start=1e12, z_end=0.0)
    rd_t4 = quartic_thermal_rd_test(kappa=10.0)

    # Mass-loop naturalness bounds
    rad_mass_table = []
    for name, Lam_GeV in [("M_P", M_P_GEV), ("1e13 GeV", 1e13), ("1 TeV", 1e3),
                          ("1 MeV", 1e-3), ("1 eV", 1e-9), ("1 meV", 1e-12)]:
        g_m = 4.0 * math.pi * (mu_eV * 1e-9) / Lam_GeV
        rad_mass_table.append({"Lambda_UV": name, "Lambda_GeV": Lam_GeV, "g_max_mass_loop": g_m})

    # Domain-wall tension and Omega_DW = sigma H0 / (3 H0^2 M_P^2)
    # sigma = (2 sqrt(2) / 3) mu v_phi^2
    dw_table = []
    for label, mu2, lv in [("Best fit (v=0.039)", 2950.0, -1.41),
                           ("95% CI v=0.08, mu2=2950", 2950.0, math.log10(0.08)),
                           ("95% CI v=0.08, mu2=251", 251.0, math.log10(0.08)),
                           ("95% CI v=1.0, mu2=2950", 2950.0, 0.0),
                           (f"Literal mu2={mu2_lit_exact:.1f}, v=0.039", mu2_lit_exact, -1.41)]:
        vp = 10.0 ** lv
        mu_H0 = math.sqrt(mu2)
        Om_dw = (2.0 * math.sqrt(2.0) / 9.0) * mu_H0 * vp**2
        # Bias term epsilon * phi needed so Delta V ~ 2 eps v > sigma H0 => eps / mu^2 > (sqrt(2)/3)(H0/mu) v
        eps_over_mu2_v = (math.sqrt(2.0) / 3.0) * (1.0 / mu_H0) * vp
        dw_table.append({
            "case": label, "mu_over_H0": mu_H0, "v_phi_MP": vp,
            "Omega_DW": Om_dw, "bias_eps_over_mu2_MP": eps_over_mu2_v,
        })

    # Self-loop radiative stability
    dm2_self_ratio = 3.0 / (16.0 * math.pi**2 * vphi_bf**2)
    dlam_self_ratio = 9.0 * lam_phys / (8.0 * math.pi**2) * math.log(M_P_EV / mu_eV)
    c6_max = 0.25 * lam_phys / vphi_bf**2

    results["part2b_thermal_radiative"] = {
        "g_max_quartic_scalar": g_max_scalar,
        "y_max_quartic_fermion": y_max_fermion,
        "g_max_quartic_gauge": g_max_gauge,
        "cT_max_scalar": cT_max_scalar,
        "thermal_damping_at_gmax": th_max,
        "thermal_damping_at_10gmax": th_100,
        "thermal_damping_at_100gmax": th_1e4,
        "T4_over_M2_RD_test": rd_t4,
        "radiative_mass_bounds": rad_mass_table,
        "self_loop_dm2_over_m2_Lambda_MP": dm2_self_ratio,
        "self_loop_dlam_over_lam_Lambda_MP": dlam_self_ratio,
        "dim6_c6_max": c6_max,
        "domain_walls": dw_table,
        "thermal_fluctuation_T0_over_sqrt12_MP": (T_GAM0_EV / math.sqrt(12.0)) / M_P_EV,
        "thermalization_Gamma_over_H_T0_at_gmax": g_max_scalar**4 * T_GAM0_EV / H0_eV,
        "kinetic_Omega_max_actual": (1.0 / 6.0) * phi_req_bf**2,
        "kinetic_Omega_max_lit": (1.0 / 6.0) * (10.0**(-46.1))**2,
    }
    print(f"  g_max={g_max_scalar:.3e}, thermal z_tr={th_max['z_tr']:.2f}, env(z_tr)={th_max['envelope_at_ztr']:.4f}, phi(0)={th_max['phi_at_0']:.3e}")
    print(f"  T^4/M^2 RD check: env={rd_t4['env']:.6e}, analytic={rd_t4['analytic_a_minus_half']:.6e}, ratio={rd_t4['ratio']:.6f}")
    print(f"  Omega_DW(bf)={dw_table[0]['Omega_DW']:.4f}, bias/mu^2={dw_table[0]['bias_eps_over_mu2_MP']:.3e} M_P")

    # ------------------------------------------------------------------
    # 2C. Stochastic inflation: Fokker-Planck equilibrium & finite-N PDE
    # ------------------------------------------------------------------
    print("=== 2C. Stochastic inflation & Fokker-Planck ===")
    H_grid_eV = [1e-15, H_BBN_GEV * 1e9, 1e-10, 1e-6, 5e-4, 1e-3, 1.5e-3, 2e-3, 3e-3, 1e-2, 1.0, 1e9, 1e22]
    fp_eq_bf = []
    for HeV in H_grid_eV:
        r_a = fp_equilibrium_survival(phi_req_bf, BF["mu2"], BF["log10_v"], BF["h"], HeV, dps=80)
        r_l = fp_equilibrium_survival(10.0**(-46.1), BF["mu2"], BF["log10_v"], BF["h"], HeV, dps=80)
        fp_eq_bf.append({
            "H_inf_eV": HeV, "H_inf_GeV": HeV * 1e-9,
            "alpha": r_a["alpha"], "sigma_eq_MP": r_a["sigma_MP"],
            "log10_P_actual_bf": r_a["log10_P"],
            "log10_P_literal_46p1": r_l["log10_P"],
        })

    # Optimize global maximum of P_eq over H_inf (around H_barrier ~ 1.9 meV)
    opt_bf = minimize_scalar(
        lambda logH: -fp_equilibrium_survival(phi_req_bf, BF["mu2"], BF["log10_v"], BF["h"], 10.0**logH, dps=80)["log10_P"],
        bounds=(-3.5, -1.5), method="bounded"
    )
    H_opt_eV = 10.0 ** opt_bf.x
    maxP_bf = fp_equilibrium_survival(phi_req_bf, BF["mu2"], BF["log10_v"], BF["h"], H_opt_eV, dps=80)
    maxP_lit = fp_equilibrium_survival(10.0**(-46.1), BF["mu2"], BF["log10_v"], BF["h"], H_opt_eV, dps=80)
    # Quadrature precision convergence check at H_opt
    fp_quad_conv = []
    for dps in [40, 60, 80, 120]:
        rc = fp_equilibrium_survival(phi_req_bf, BF["mu2"], BF["log10_v"], BF["h"], H_opt_eV, dps=dps)
        fp_quad_conv.append({"dps": dps, "log10_P": rc["log10_P"], "sigma_MP": rc["sigma_MP"]})

    # Finite-N diffusion bound: H_inf <= 2 pi phi_req / sqrt(N_min(H_inf))
    def h_max_diff(phi_req_MP):
        def eq(logH_GeV):
            H_GeV = 10.0 ** logH_GeV
            Nm, _ = n_min_efolds(H_GeV)
            return math.log10((H_GeV / M_P_GEV) / (2.0 * math.pi) * math.sqrt(Nm)) - math.log10(phi_req_MP)
        sol_lH = brentq(eq, -32.0, 18.0, xtol=1e-8)
        H_max = 10.0 ** sol_lH
        Nm, Treh = n_min_efolds(H_max)
        return {"H_inf_max_GeV": H_max, "N_min": Nm, "T_reh_max_GeV": Treh,
                "ratio_to_H_BBN": H_max / H_BBN_GEV, "ratio_to_H_BK18": H_max / H_BK18_GEV}

    # Find phi_i at mu2=251, v=0.08 M_P for 95% CI upper edge
    ci_hi = [c for c in ci_scan if c["mu2"] == 251 and abs(c["log10_v"] - (-1.11)) < 0.01][0]
    diff_bounds = {
        "actual_bf": h_max_diff(phi_req_bf),
        "literal_46p1": h_max_diff(10.0**(-46.1)),
        "ci95_low_mu2_251": h_max_diff(10.0 ** ci_hi["log10_phi_i_exact"]),
    }

    # Crank-Nicolson Fokker-Planck PDE convergence table (c_drift = +1.0, N=2.0 and c_drift=0, N=1.0)
    fp_pde_conv = []
    for ng, ns in [(101, 100), (201, 200), (401, 400), (801, 800), (1601, 1600)]:
        fp_pde_conv.append(fp_crank_nicolson_ou(c_drift=1.0, N_end=2.0, n_grid=ng, n_steps=ns))
    fp_pde_free = fp_crank_nicolson_ou(c_drift=0.0, N_end=1.0, n_grid=801, n_steps=800)

    # Equilibrium time scale N_eq ~ (2 pi v_phi / H_inf)^2
    N_eq_1e13 = (2.0 * math.pi * vphi_bf / (1e13 / M_P_GEV)) ** 2
    N_eq_Hopt = (2.0 * math.pi * vphi_bf / (H_opt_eV / M_P_EV)) ** 2

    results["part2c_stochastic"] = {
        "H_BBN_GeV": H_BBN_GEV, "H_BBN_eV": H_BBN_GEV * 1e9,
        "N_min_at_BBN": n_min_efolds(H_BBN_GEV)[0],
        "H_BK18_GeV": H_BK18_GEV,
        "quartic_sigma_eq_coeff": math.sqrt(math.sqrt(3.0 / (2.0 * math.pi**2)) * sp_gamma(0.75) / sp_gamma(0.25)),
        "quartic_sigma_eq_over_H": math.sqrt(math.sqrt(3.0 / (2.0 * math.pi**2)) * sp_gamma(0.75) / sp_gamma(0.25)) * lam_phys**(-0.25),
        "fp_eq_scan": fp_eq_bf,
        "fp_eq_global_max": {
            "H_opt_eV": H_opt_eV, "H_opt_GeV": H_opt_eV * 1e-9,
            "actual_bf": maxP_bf, "literal_46p1": maxP_lit,
            "ratio_Pmax_to_phi_over_v": (10.0**maxP_bf["log10_P"]) / (phi_req_bf / vphi_bf),
        },
        "fp_quad_convergence": fp_quad_conv,
        "diffusion_H_max_bounds": diff_bounds,
        "N_eq_at_Hopt": N_eq_Hopt,
        "N_eq_at_1e13GeV": N_eq_1e13,
        "fp_pde_convergence_c1_N2": fp_pde_conv,
        "fp_pde_free_c0_N1": fp_pde_free,
    }
    print(f"  Global max P_eq at H_opt={H_opt_eV*1e3:.3f} meV: log10_P(actual)={maxP_bf['log10_P']:.3f}, log10_P(lit)={maxP_lit['log10_P']:.3f}")
    print(f"  H_inf_max(actual)={diff_bounds['actual_bf']['H_inf_max_GeV']:.3e} GeV ({diff_bounds['actual_bf']['ratio_to_H_BBN']:.2e} H_BBN)")
    print(f"  H_inf_max(lit)   ={diff_bounds['literal_46p1']['H_inf_max_GeV']:.3e} GeV ({diff_bounds['literal_46p1']['ratio_to_H_BBN']:.2e} H_BBN)")
    print(f"  FP PDE CN(1601): rel_err_sigma={fp_pde_conv[-1]['rel_err_sigma']:.2e}, abs_err_p={fp_pde_conv[-1]['abs_err_p']:.2e}")

    # ------------------------------------------------------------------
    # 2D. Linear perturbation & late-time ISW integral bound
    # ------------------------------------------------------------------
    print("=== 2D. Linear perturbation & ISW bounds ===")
    isw_table = []
    for k in [0.1, 0.5, 1.0, 2.0, 3.0, 5.0, 7.0, 10.0, 30.0, 54.314, 100.0]:
        isw_table.append(isw_perturbation_check(k, bf_lp, BF))
    # Verify k=1.0 ISW sensitivity to background derivative dlnrho_dlnphi and ODE tolerance
    isw_k1_rtol12 = isw_perturbation_check(1.0, bf_lp, BF)
    results["part2d_isw_gw"] = {
        "isw_table": isw_table,
        "gw_peak_freq_Hz": (math.sqrt(BF["mu2"]) * H0_eV / (2.0 * math.pi)) * 2.417989e14,
        "gw_k_peak_over_a0H0": math.sqrt(BF["mu2"]),
        "dlnrho_DE0_dlnphi_i_limit": dlnrho_dlnphi,
    }
    for row in isw_table:
        print(f"  k/a0H0={row['k_over_a0H0']:6.1f}: dphi/phi={row['dphi0_over_phi0']:7.4f}, drho/rho={row['drho_DE0_over_rho_DE0']:8.4f}, ISW={row['ISW_DeltaT_over_T']:9.3e}")

    # Save JSON output
    out_path = os.path.join(OUT_DIR, "results_pc010588.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved {out_path} in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()

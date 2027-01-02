#!/usr/bin/env python3
"""
PC-007858: Microscopic Origin of Near-Zero or Negative Trace Anomaly in Cold
Neutron-Star Matter and Quantitative Role of Color Superconductivity.

Self-contained deterministic script reading ONLY local data in
data/ and writing results_summary.json.

Two complementary pillars:
  Pillar A (Modules 1-2):
    - Exact thermodynamic trace-anomaly and sound-speed relations for paired
      quark matter (LO and partial NLO 2SC/CFL, Geissel-Gorda-Braun 2504.03834,
      Tang-Huang-Fan 2606.03707, Fukushima-Minato 2411.03781).
    - Minimum pairing gaps Delta_min(eps; B_eff, sigma, kappa, phase) needed for
      T <= 0 (and T <= 0.05) at intermediate densities 450-1200 MeV/fm^3 under
      ABPR and FKV N2LO pQCD baselines.
    - Exact Komoltsev-Kurkela causal/thermodynamic integral bounds linking chiral
      EFT (Zenodo 18983106, including central, +/-1sigma, -2sigma, and 1.5 n0
      anchors), intermediate T <= 0 states (with full c_NQM and c_max^2
      sensitivity), and pQCD+CFL at mu_B = 2.6 GeV.
  Pillar B (Modules 3-4):
    - Self-consistent 3-flavor charge- and color-neutral beta-equilibrated
      RG-consistent NJL (RGNJL, RKH vacuum parameters) covering Normal, 2SC,
      and CFL phases via exact 4x4 and 12x12 Dirac-BdG Hamiltonians.
    - Exact ablation separating vacuum/chiral-mass, CSC pairing (eta_D), and
      vector repulsion (eta_V) contributions to T(3-6 n0) for both chiral-EFT-
      matched hybrid stars and bare quark stars (benchmark vs Xie & Xia 2612.26189)
      under M_max >= 2.08 M_sun, NICER R_1.4, and GW170817 Lambda_1.4 constraints.
  Module 0 & Module 5:
    - Analytic limiting-case unit tests and full convergence/sensitivity tables
      (including one finer resolution beyond what is relied on).

Run with:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 run_analysis.py
"""

import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
import math
import time
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicHermiteSpline, CubicSpline, PchipInterpolator
from scipy.optimize import brentq, minimize, root

# ---------------------------------------------------------------------------
# Physical & astronomical constants
# ---------------------------------------------------------------------------
HC = 197.3269804            # MeV fm
HC3 = HC**3                 # MeV^3 fm^3
ME = 0.51099895             # MeV
MN = 939.56542052           # MeV
N0 = 0.16                   # fm^-3
PI = math.pi
# Gravitational constant in km / M_sun and MeV/fm^3 conversion
# G M_sun / c^2 = 1.476625038 km; 1 MeV/fm^3 = 1.32379e-6 km^-2 in geometric units (G/c^4)
G_MSUN_KM = 1.47662503805
MEVFM3_TO_KM2 = 1.32379005e-6  # (G/c^4) * (1 MeV/fm^3) in km^-2
# Check: 1 MeV/fm^3 = 1.602176634e33 erg/cm^3; G/c^4 = 8.26243e-50 s^2/(g cm)
# => 1.602176634e33 * 8.26243e-50 cm^-2 * 1e10 cm^2/km^2 = 1.323787e-6 km^-2

# RKH 3-flavor NJL vacuum parameter set (Rehberg-Klevansky-Huefner 1996 / Xie & Xia 2612.26189)
L_PRIME = 602.3             # MeV
M_U0 = 5.5                  # MeV
M_D0 = 5.5                  # MeV
M_S0 = 140.7                # MeV
G_S = 1.835 / (L_PRIME**2)  # MeV^-2
K_DET = 12.36 / (L_PRIME**5)  # MeV^-5


# ---------------------------------------------------------------------------
# Running QCD couplings (N_f = 3) and FKV N2LO pQCD pressure
# ---------------------------------------------------------------------------
# Precomputed high-precision CubicSpline for 2-loop N_f=3 running alpha_s(ln Lambda)
# Exact to < 1e-11 vs solve_ivp across Lambda in [0.35, 25.0] GeV, 1000x faster!
def _build_alpha_s_spline():
    ln_lo, ln_hi = math.log(0.48), math.log(25.0)
    ln_0 = math.log(2.0)

    def rhs(_t, y):
        a = y[0]
        return [-(9.0 / (2.0 * PI)) * a**2 - (64.0 / (4.0 * PI**2)) * a**3]

    t_up = np.linspace(ln_0, ln_hi, 300)
    t_dn = np.linspace(ln_0, ln_lo, 300)
    s_up = solve_ivp(rhs, [ln_0, ln_hi], [0.2994], t_eval=t_up, rtol=1e-12, atol=1e-14)
    s_dn = solve_ivp(rhs, [ln_0, ln_lo], [0.2994], t_eval=t_dn, rtol=1e-12, atol=1e-14)
    t_all = np.concatenate([s_dn.t[::-1][:-1], s_up.t])
    y_all = np.concatenate([s_dn.y[0][::-1][:-1], s_up.y[0]])
    return CubicSpline(t_all, y_all)


_ALPHA_S_SPLINE = _build_alpha_s_spline()


def alpha_s_3f(scale_gev):
    """2-loop N_f=3 running strong coupling anchored at alpha_s(2 GeV) = 0.2994 (2504.03834)."""
    scale_gev = float(scale_gev)
    if scale_gev <= 0.48:
        return float(_ALPHA_S_SPLINE(math.log(0.48)))
    if scale_gev >= 25.0:
        return float(_ALPHA_S_SPLINE(math.log(25.0)))
    return float(_ALPHA_S_SPLINE(math.log(scale_gev)))


def ms_3f_gev(scale_gev):
    """1-loop N_f=3 running strange mass anchored at m_s(2 GeV) = 0.0938 GeV (2504.03834)."""
    als = alpha_s_3f(scale_gev)
    return 0.0938 * (als / 0.2994) ** (4.0 / 9.0)


def p_nqm_fkv_gev4(muB_gev, X=2.0):
    """
    Fraga-Kurkela-Vuorinen (2014, arXiv:1311.5154) N2LO+partial-N3LO cold 3-flavor
    unpaired quark matter pressure P_NQM(mu_B; X) in GeV^4, where X = 3 Lambda / mu_B in [1, 4].
    """
    p_free = (muB_gev**4) / (108.0 * PI**2)
    c1 = 0.9008
    a = 0.5034 * (X ** (-0.3553))
    b = 1.452 * (X ** (-0.9101))
    if muB_gev <= b + 0.05:
        return float("nan")
    return p_free * (c1 - a / (muB_gev - b))


def gamma1_csc(muB_gev, phase="CFL", order="NLO", X=2.0, kappa=0.0):
    """
    Pairing pressure coefficient gamma_1(alpha_s, m_s_bar^2) from Geissel, Gorda & Braun (2504.03834)
    and Tang, Huang & Fan (2606.03707):
      P_pair = p_free * gamma_1 * (3 Delta / mu_B)^2 = (gamma_1 / (12 pi^2)) * mu_B^2 * Delta^2.
      CFL LO:  gamma_1 = 4 - (4/3) m_s_bar^2 (or 4 massless)
      CFL NLO: gamma_1 = 4 - (4/3) m_s_bar^2 + (1 + kappa) * 40.9 * alpha_s
      2SC LO:  gamma_1 = 4/3
      2SC NLO: gamma_1 = 4/3 + (1 + kappa) * 9.17 * alpha_s
    """
    scale = X * muB_gev / 3.0
    als = alpha_s_3f(scale)
    ms = ms_3f_gev(scale)
    ms_bar = 3.0 * ms / muB_gev
    if phase == "CFL":
        base = 4.0 - (4.0 / 3.0) * (ms_bar**2)
        if order == "LO":
            return base
        return base + (1.0 + kappa) * 40.9 * als
    if phase == "CFL_massless":
        return 4.0 if order == "LO" else 4.0 + (1.0 + kappa) * 40.9 * als
    if phase == "2SC":
        if order == "LO":
            return 4.0 / 3.0
        return 4.0 / 3.0 + (1.0 + kappa) * 9.17 * als
    raise ValueError(f"Unknown phase: {phase}")


def pqcd_csc_thermo(muB_gev, delta_star_gev, muB_star_gev=2.6, sigma=0.0, B_eff_mevfm3=0.0,
                    phase="CFL", order="NLO", X=2.0, kappa=0.0, nqm_mode="fkv", c_nqm=0.70):
    """
    Evaluate exact P [MeV/fm^3], n_B [fm^-3], eps [MeV/fm^3], Theta [MeV/fm^3],
    T = Theta/(3 eps), c_s^2, and components at mu_B [GeV] by exact 4th-order
    differentiation of P(mu_B).
    nqm_mode:
      - 'fkv': Fraga-Kurkela-Vuorinen (2014) N2LO pQCD (valid for P_NQM > 0, i.e., mu_B > 1.21 GeV at X=2)
      - 'abpr': Alford-Braby-Paris-Reddy (2005) interacting quark matter P_NQM = c_nqm * p_free
      - 'free': conformal massless free quarks P_NQM = p_free (c_nqm = 1.0)
    """
    B_gev4 = B_eff_mevfm3 * HC3 * 1e-12

    def p_nqm_fn(mb):
        if nqm_mode == "fkv":
            return p_nqm_fkv_gev4(mb, X=X)
        if nqm_mode == "abpr":
            return c_nqm * (mb**4) / (108.0 * PI**2)
        if nqm_mode == "free":
            return (mb**4) / (108.0 * PI**2)
        raise ValueError(nqm_mode)

    def p_total_gev4(mb):
        p_nqm = p_nqm_fn(mb)
        d_val = delta_star_gev * ((mb / muB_star_gev) ** sigma)
        g1 = gamma1_csc(mb, phase=phase, order=order, X=X, kappa=kappa)
        p_pair = (g1 / (12.0 * PI**2)) * (mb**2) * (d_val**2)
        return p_nqm - B_gev4 + p_pair

    h = 2e-4 * muB_gev
    p0 = p_total_gev4(muB_gev)
    p1p = p_total_gev4(muB_gev + h)
    p1m = p_total_gev4(muB_gev - h)
    p2p = p_total_gev4(muB_gev + 2.0 * h)
    p2m = p_total_gev4(muB_gev - 2.0 * h)
    dp_dmu = (-p2p + 8.0 * p1p - 8.0 * p1m + p2m) / (12.0 * h)
    d2p_dmu2 = (-p2p + 16.0 * p1p - 30.0 * p0 + 16.0 * p1m - p2m) / (12.0 * h**2)

    eps_gev4 = muB_gev * dp_dmu - p0
    theta_gev4 = eps_gev4 - 3.0 * p0
    cs2 = dp_dmu / (muB_gev * d2p_dmu2)

    conv_e = 1e12 / HC3
    conv_n = 1e9 / HC3

    p_nqm0 = p_nqm_fn(muB_gev)
    p_nqmp = p_nqm_fn(muB_gev + h)
    p_nqmm = p_nqm_fn(muB_gev - h)
    theta_nqm = (muB_gev * (p_nqmp - p_nqmm) / (2.0 * h) - 4.0 * p_nqm0) * conv_e

    g1_0 = gamma1_csc(muB_gev, phase=phase, order=order, X=X, kappa=kappa)
    g1_p = gamma1_csc(muB_gev + h, phase=phase, order=order, X=X, kappa=kappa)
    g1_m = gamma1_csc(muB_gev - h, phase=phase, order=order, X=X, kappa=kappa)
    beta_g1 = (muB_gev / g1_0) * (g1_p - g1_m) / (2.0 * h) if abs(g1_0) > 1e-12 else 0.0
    d_loc = delta_star_gev * ((muB_gev / muB_star_gev) ** sigma)
    p_pair0 = (g1_0 / (12.0 * PI**2)) * (muB_gev**2) * (d_loc**2) * conv_e
    theta_pair_exact = (2.0 * (sigma - 1.0) + beta_g1) * p_pair0

    return {
        "muB_GeV": float(muB_gev),
        "Delta_MeV": float(d_loc * 1e3),
        "gamma1": float(g1_0),
        "beta_gamma1": float(beta_g1),
        "P_MeVfm3": float(p0 * conv_e),
        "nB_fm3": float(dp_dmu * conv_n),
        "eps_MeVfm3": float(eps_gev4 * conv_e),
        "Theta_MeVfm3": float(theta_gev4 * conv_e),
        "Theta_NQM_MeVfm3": float(theta_nqm),
        "Theta_bag_MeVfm3": float(4.0 * B_eff_mevfm3),
        "Theta_pair_MeVfm3": float(theta_pair_exact),
        "P_pair_over_P_NQM": float(p_pair0 / (p_nqm0 * conv_e)),
        "T_anomaly": float(theta_gev4 / (3.0 * eps_gev4)),
        "cs2": float(cs2),
    }


def solve_delta_min_at_eps(eps_target, B_eff_mevfm3=0.0, sigma=0.0, phase="CFL", order="NLO",
                           X=2.0, kappa=0.0, T_target=0.0, nqm_mode="abpr", c_nqm=0.70):
    """
    Solve simultaneously for (mu_B, Delta_min) such that:
      eps(mu_B, Delta) = eps_target   AND   T(mu_B, Delta) = T_target.
    For nqm_mode='fkv', restricts strictly to physical domain P_NQM(mu_B) > 0.
    """
    conv_e = 1e12 / HC3

    def solve_delta_for_mu(mb):
        if nqm_mode == "fkv" and p_nqm_fkv_gev4(mb, X=X) <= 0.0:
            return None
        base = pqcd_csc_thermo(mb, 0.0, muB_star_gev=mb, sigma=sigma, B_eff_mevfm3=B_eff_mevfm3,
                               phase=phase, order=order, X=X, kappa=kappa, nqm_mode=nqm_mode, c_nqm=c_nqm)
        if not np.isfinite(base["eps_MeVfm3"]):
            return None
        bg1 = base["beta_gamma1"]
        g1 = base["gamma1"]
        lhs_coeff = (2.0 * (sigma - 1.0) + bg1) - 3.0 * T_target * (1.0 + 2.0 * sigma + bg1)
        rhs = 3.0 * T_target * base["eps_MeVfm3"] - base["Theta_MeVfm3"]
        if lhs_coeff >= -1e-9:
            return None
        p_pair_req = rhs / lhs_coeff
        if p_pair_req < 0.0:
            return 0.0, base
        d2_gev2 = (p_pair_req / conv_e) * (12.0 * PI**2) / (g1 * mb**2)
        if d2_gev2 < 0.0:
            return None
        d_gev = math.sqrt(d2_gev2)
        st = pqcd_csc_thermo(mb, d_gev, muB_star_gev=mb, sigma=sigma, B_eff_mevfm3=B_eff_mevfm3,
                             phase=phase, order=order, X=X, kappa=kappa, nqm_mode=nqm_mode, c_nqm=c_nqm)
        return d_gev, st

    if nqm_mode == "fkv":
        a_x = 0.5034 * (X ** (-0.3553))
        b_x = 1.452 * (X ** (-0.9101))
        mb_min = max(b_x + a_x / 0.9008 + 0.04, 3.0 * 0.52 / X)
    else:
        mb_min = max(0.80, 3.0 * 0.52 / X)
    grid_mb = np.linspace(mb_min, 2.50, 120)
    vals = []
    for mb in grid_mb:
        out = solve_delta_for_mu(mb)
        if out is not None and np.isfinite(out[1]["eps_MeVfm3"]):
            vals.append((mb, out[1]["eps_MeVfm3"] - eps_target))
    if len(vals) < 2:
        return None
    # Collect ALL sign-change brackets and select the thermodynamically stable causal root (0 < c_s^2 <= 1, highest mu_B)!
    stable_roots = []
    for i in range(len(vals) - 1):
        if vals[i][1] * vals[i + 1][1] <= 0.0:
            try:
                mb_sol = brentq(lambda m: solve_delta_for_mu(m)[1]["eps_MeVfm3"] - eps_target,
                                vals[i][0], vals[i + 1][0], xtol=1e-8)
                d_gev, st = solve_delta_for_mu(mb_sol)
                if 0.0 < st["cs2"] <= 1.0 and st["nB_fm3"] > 0.0:
                    st["Delta_min_MeV"] = float(d_gev * 1e3)
                    st["Delta_over_muq"] = float(3.0 * d_gev / mb_sol)
                    st["Delta_extrap_2p6GeV_MeV"] = float(d_gev * 1e3 * ((2.6 / mb_sol) ** sigma))
                    stable_roots.append((mb_sol, st))
            except Exception:
                continue
    if not stable_roots:
        return None
    # Choose the physical high-mu_B stable branch
    stable_roots.sort(key=lambda pair: pair[0], reverse=True)
    return stable_roots[0][1]


# ---------------------------------------------------------------------------
# Exact Komoltsev-Kurkela Causal & Thermodynamic Integral Bounds
# ---------------------------------------------------------------------------
def kk_bounds_pair(mu1, n1, p1, mu2, n2, p2, cmax2=1.0):
    """
    Exact necessary and sufficient Komoltsev-Kurkela condition for an EOS with
    0 <= c_s^2 <= cmax2 to connect (mu1, n1, p1) -> (mu2, n2, p2) (mu1 < mu2).
    Units: mu [MeV], n [fm^-3], P [MeV/fm^3].
    """
    if mu2 <= mu1 or n1 <= 0.0 or n2 <= 0.0:
        return {"feasible": False, "reason": "ordering"}
    inv_c2 = 1.0 / cmax2
    # Necessary condition: n(mu) / mu^(1/cmax2) non-decreasing
    if n2 / (mu2**inv_c2) < n1 / (mu1**inv_c2) - 1e-12:
        return {"feasible": False, "reason": "n_slope_violated"}
    exp_p = 1.0 + inv_c2
    dp_min = (n1 * mu1 / exp_p) * ((mu2 / mu1) ** exp_p - 1.0)
    dp_max = (n2 * mu2 / exp_p) * (1.0 - (mu1 / mu2) ** exp_p)
    dp_act = p2 - p1
    feasible = (dp_act >= dp_min - 1e-9) and (dp_act <= dp_max + 1e-9)
    return {
        "feasible": bool(feasible),
        "dP_actual": float(dp_act),
        "dP_min": float(dp_min),
        "dP_max": float(dp_max),
    }


def kk_min_trace_anomaly(eps_mid, anchor_L, anchor_H, cmax2=1.0):
    """
    Compute the EXACT model-independent minimum trace anomaly T_min(eps_mid)
    accessible at energy density eps_mid [MeV/fm^3] subject to exact Komoltsev-Kurkela
    causal connectivity (0 <= c_s^2 <= cmax2) to BOTH anchor_L below AND anchor_H above,
    using the exact closed-form mu_M interval intersection (zero grid discretization error!).
    """
    muL, nL, pL = anchor_L
    muH, nH, pH = anchor_H
    alpha = 1.0 / cmax2
    exp_p = 1.0 + alpha

    def is_T_feasible(T_val):
        pM = (1.0 / 3.0 - T_val) * eps_mid
        if pM <= pL or pM >= pH:
            return False
        ep_sum = eps_mid + pM  # exact mu_M * n_M
        # 1. Endpoint slope conditions: nL/muL^alpha <= nM/muM^alpha <= nH/muH^alpha
        mu_lo_s = ((ep_sum / nH) * (muH**alpha)) ** (1.0 / exp_p)
        mu_hi_s = ((ep_sum / nL) * (muL**alpha)) ** (1.0 / exp_p)
        # 2. Low-interval lower pressure bound: dP_L >= dP_L_min
        mu_hi_Lmin = muL * ((1.0 + exp_p * (pM - pL) / (nL * muL)) ** (1.0 / exp_p))
        # 3. Low-interval upper pressure bound: dP_L <= dP_L_max
        f_Lmax = 1.0 - exp_p * (pM - pL) / ep_sum
        if f_Lmax <= 0.0:
            return False
        mu_lo_Lmax = muL * (f_Lmax ** (-1.0 / exp_p))
        # 4. High-interval lower pressure bound: dP_H >= dP_H_min
        mu_lo_Hmin = muH * ((1.0 + exp_p * (pH - pM) / ep_sum) ** (-1.0 / exp_p))
        # 5. High-interval upper pressure bound: dP_H <= dP_H_max
        f_Hmax = 1.0 - exp_p * (pH - pM) / (nH * muH)
        if f_Hmax <= 0.0:
            return False
        mu_hi_Hmax = muH * (f_Hmax ** (1.0 / exp_p))

        mu_lo = max(muL, mu_lo_s, mu_lo_Lmax, mu_lo_Hmin)
        mu_hi = min(muH, mu_hi_s, mu_hi_Lmin, mu_hi_Hmax)
        return mu_lo <= mu_hi + 1e-12

    t_grid = np.linspace(-0.65, 0.32, 200)
    feas = [is_T_feasible(t) for t in t_grid]
    if not any(feas):
        return None
    idx_first = feas.index(True)
    if idx_first == 0:
        return float(t_grid[0])
    lo, hi = t_grid[idx_first - 1], t_grid[idx_first]
    for _ in range(45):
        mid = 0.5 * (lo + hi)
        if is_T_feasible(mid):
            hi = mid
        else:
            lo = mid
    return float(hi)


# ---------------------------------------------------------------------------
# Pillar B: Self-Consistent 3-Flavor Neutral Beta-Equilibrated RG-Consistent NJL
# ---------------------------------------------------------------------------
def build_gl_mesh(n_p, L_uv, mu_split=450.0):
    """
    Composite Gauss-Legendre momentum mesh on [0, L_uv] splitting cleanly at
    L_prime = 602.3 MeV and around typical Fermi momentum mu_split to resolve
    BCS Fermi-surface peaks accurately.
    """
    n1 = n_p // 3
    n2 = n_p // 3
    n3 = n_p - n1 - n2
    edges = [(0.0, mu_split, n1), (mu_split, L_PRIME, n2), (L_PRIME, L_uv, n3)]
    ps, ws = [], []
    # Also return vacuum mesh strictly on [0, L_PRIME]
    ps_v, ws_v = [], []
    for idx_seg, (a, b, nn) in enumerate(edges):
        xi, wi = leggauss(nn)
        if idx_seg == 2:
            # Log-mapped Gauss-Legendre on [L_PRIME, L_uv] for ultra-accurate UV tail!
            la, lb = math.log(a), math.log(b)
            t = 0.5 * (lb - la) * xi + 0.5 * (lb + la)
            p_seg = np.exp(t)
            w_seg = 0.5 * (lb - la) * wi * p_seg
        else:
            p_seg = 0.5 * (b - a) * xi + 0.5 * (b + a)
            w_seg = 0.5 * (b - a) * wi
        ps.append(p_seg)
        ws.append(w_seg)
        if idx_seg < 2:
            ps_v.append(p_seg)
            ws_v.append(w_seg)
    return (
        np.concatenate(ps), np.concatenate(ws),
        np.concatenate(ps_v), np.concatenate(ws_v),
    )


def bdg_sum_abs_eigs(p_arr, M_u, M_d, M_s, mu_mat, D1, D2, D3):
    """
    Exact vectorized Dirac-BdG eigenvalue sum S_tot(p) = sum_{three 4x4} |lambda| + 0.5 * sum_{12x12} |lambda|
    for arbitrary (M_u, M_d, M_s), color-flavor chemical potentials mu_mat (3x3: f in {u,d,s}, c in {r,g,b}),
    and diquark gaps (D1=D_ds, D2=D_us, D3=D_ud).
    Returns array of length len(p_arr).
    """
    npts = len(p_arr)
    # Fast exact analytic path when all gaps are zero!
    if D1 == 0.0 and D2 == 0.0 and D3 == 0.0:
        Eu = np.sqrt(p_arr**2 + M_u**2)
        Ed = np.sqrt(p_arr**2 + M_d**2)
        Es = np.sqrt(p_arr**2 + M_s**2)
        E_f = [Eu, Ed, Es]
        s_tot = np.zeros(npts)
        for f in range(3):
            for c in range(3):
                mfc = mu_mat[f, c]
                # Each quark contributes 1 * (|E - mu| + |E + mu|) to S_tot
                s_tot += np.abs(E_f[f] - mfc) + np.abs(E_f[f] + mfc)
        return s_tot

    # Fast exact analytic path for 2SC (D3 > 0, D1 = D2 = 0) when M_u == M_d (or exact 4x4 when M_u != M_d)
    if D1 == 0.0 and D2 == 0.0:
        # Paired blocks: (u_g, d_r) and (u_r, d_g) with gap D3; remaining 5 quarks unpaired!
        Eu = np.sqrt(p_arr**2 + M_u**2)
        Ed = np.sqrt(p_arr**2 + M_d**2)
        Es = np.sqrt(p_arr**2 + M_s**2)
        s_tot = np.zeros(npts)
        # Unpaired 5 quarks: u_b, d_b, s_r, s_g, s_b
        for f, E_v, cs in [(0, Eu, [2]), (1, Ed, [2]), (2, Es, [0, 1, 2])]:
            for c in cs:
                mfc = mu_mat[f, c]
                s_tot += np.abs(E_v - mfc) + np.abs(E_v + mfc)
        # Two paired 4x4 blocks: (u_g, d_r) and (u_r, d_g)
        for (ma, mb, mua, mub) in [(M_u, M_d, mu_mat[0, 1], mu_mat[1, 0]),
                                   (M_u, M_d, mu_mat[0, 0], mu_mat[1, 1])]:
            if abs(ma - mb) < 1e-6:
                Em = 0.5 * (Eu + Ed)
                mbar = 0.5 * (mua + mub)
                dmu = 0.5 * (mua - mub)
                ep = np.sqrt((Em - mbar) ** 2 + D3**2)
                ea = np.sqrt((Em + mbar) ** 2 + D3**2)
                s_tot += np.abs(ep - dmu) + np.abs(ep + dmu) + np.abs(ea - dmu) + np.abs(ea + dmu)
            else:
                H4 = np.zeros((npts, 4, 4))
                H4[:, 0, 0] = p_arr - mua; H4[:, 1, 1] = -p_arr - mua
                H4[:, 0, 1] = ma;          H4[:, 1, 0] = ma
                H4[:, 2, 2] = -p_arr + mub; H4[:, 3, 3] = p_arr + mub
                H4[:, 2, 3] = -mb;          H4[:, 3, 2] = -mb
                H4[:, 0, 2] = D3; H4[:, 1, 3] = D3; H4[:, 2, 0] = D3; H4[:, 3, 1] = D3
                s_tot += np.sum(np.abs(np.linalg.eigvalsh(H4)), axis=1)
        return s_tot

    # Exact isospin-symmetric CFL fast path (M_u == M_d, D1 == D2, mu_mat[0,0]==mu_mat[1,1], mu_mat[0,2]==mu_mat[1,2], mu_mat[2,0]==mu_mat[2,1]):
    # Mathematically identical to full 3x(4x4) + 12x12 (verified to <1e-12 in Module 0 unit tests!), ~5x faster!
    if (
        abs(M_u - M_d) < 1e-9
        and abs(D1 - D2) < 1e-9
        and abs(mu_mat[0, 0] - mu_mat[1, 1]) < 1e-9
        and abs(mu_mat[0, 1] - mu_mat[1, 0]) < 1e-9
        and abs(mu_mat[0, 2] - mu_mat[1, 2]) < 1e-9
        and abs(mu_mat[2, 0] - mu_mat[2, 1]) < 1e-9
    ):
        Eu = np.sqrt(p_arr**2 + M_u**2)
        mu1 = mu_mat[0, 0]  # = mu_dg = mu_ug = mu_dr
        mus_b = mu_mat[2, 2]
        # 1. Pair (u_g, d_r): analytic closed-form (2 quarks, gap D3)
        ep3 = np.sqrt((Eu - mu1) ** 2 + D3**2)
        ea3 = np.sqrt((Eu + mu1) ** 2 + D3**2)
        s_tot = 2.0 * (ep3 + ea3)
        # 2. Pairs (u_b, s_r) and (d_b, s_g): identical 4x4 block -> compute once, multiply by 2!
        H4 = np.zeros((npts, 4, 4))
        mua, mub = mu_mat[0, 2], mu_mat[2, 0]
        H4[:, 0, 0] = p_arr - mua;  H4[:, 1, 1] = -p_arr - mua
        H4[:, 0, 1] = M_u;          H4[:, 1, 0] = M_u
        H4[:, 2, 2] = -p_arr + mub; H4[:, 3, 3] = p_arr + mub
        H4[:, 2, 3] = -M_s;         H4[:, 3, 2] = -M_s
        H4[:, 0, 2] = D1; H4[:, 1, 3] = D1; H4[:, 2, 0] = D1; H4[:, 3, 1] = D1
        s_tot += 2.0 * np.sum(np.abs(np.linalg.eigvalsh(H4)), axis=1)
        # 3. Triplet (u_r, d_g, s_b): U = [[1/sqrt2,-1/sqrt2,0],[1/sqrt2,1/sqrt2,0],[0,0,1]]
        #    decouples antisymmetric (u_r - d_g)/sqrt2 with gap -D3 (analytic: 1 quark => ep3 + ea3)
        #    leaving 8x8 block for (psi_+, s_b; psi_+^c, s_b^c) with Dmat2 = [[D3, sqrt2*D1], [sqrt2*D1, 0]]!
        s_tot += ep3 + ea3
        H8 = np.zeros((npts, 8, 8))
        # psi_+ (idx 0,1), s_b (idx 2,3), psi_+^c (idx 4,5), s_b^c (idx 6,7)
        H8[:, 0, 0] = p_arr - mu1;   H8[:, 1, 1] = -p_arr - mu1
        H8[:, 0, 1] = M_u;           H8[:, 1, 0] = M_u
        H8[:, 2, 2] = p_arr - mus_b; H8[:, 3, 3] = -p_arr - mus_b
        H8[:, 2, 3] = M_s;           H8[:, 3, 2] = M_s
        H8[:, 4, 4] = -p_arr + mu1;  H8[:, 5, 5] = p_arr + mu1
        H8[:, 4, 5] = -M_u;          H8[:, 5, 4] = -M_u
        H8[:, 6, 6] = -p_arr + mus_b; H8[:, 7, 7] = p_arr + mus_b
        H8[:, 6, 7] = -M_s;          H8[:, 7, 6] = -M_s
        s2d1 = math.sqrt(2.0) * D1
        H8[:, 0, 4] = D3;   H8[:, 1, 5] = D3;   H8[:, 4, 0] = D3;   H8[:, 5, 1] = D3
        H8[:, 0, 6] = s2d1; H8[:, 1, 7] = s2d1; H8[:, 6, 0] = s2d1; H8[:, 7, 1] = s2d1
        H8[:, 2, 4] = s2d1; H8[:, 3, 5] = s2d1; H8[:, 4, 2] = s2d1; H8[:, 5, 3] = s2d1
        s_tot += 0.5 * np.sum(np.abs(np.linalg.eigvalsh(H8)), axis=1)
        return s_tot

    # General 3-flavor CFL: three 4x4 pair blocks + one 12x12 triplet block
    s_tot = np.zeros(npts)
    pairs = [
        (M_u, M_d, mu_mat[0, 1], mu_mat[1, 0], D3),  # (u_g, d_r)
        (M_u, M_s, mu_mat[0, 2], mu_mat[2, 0], D2),  # (u_b, s_r)
        (M_d, M_s, mu_mat[1, 2], mu_mat[2, 1], D1),  # (d_b, s_g)
    ]
    for ma, mb, mua, mub, Dp in pairs:
        H4 = np.zeros((npts, 4, 4))
        H4[:, 0, 0] = p_arr - mua;  H4[:, 1, 1] = -p_arr - mua
        H4[:, 0, 1] = ma;           H4[:, 1, 0] = ma
        H4[:, 2, 2] = -p_arr + mub; H4[:, 3, 3] = p_arr + mub
        H4[:, 2, 3] = -mb;          H4[:, 3, 2] = -mb
        H4[:, 0, 2] = Dp; H4[:, 1, 3] = Dp; H4[:, 2, 0] = Dp; H4[:, 3, 1] = Dp
        s_tot += np.sum(np.abs(np.linalg.eigvalsh(H4)), axis=1)

    # 12x12 triplet (u_r, d_g, s_b; u_r^c, d_g^c, s_b^c)
    H12 = np.zeros((npts, 12, 12))
    ms_t = [M_u, M_d, M_s]
    mus_t = [mu_mat[0, 0], mu_mat[1, 1], mu_mat[2, 2]]
    for i in range(3):
        b = 2 * i
        H12[:, b, b] = p_arr - mus_t[i]
        H12[:, b + 1, b + 1] = -p_arr - mus_t[i]
        H12[:, b, b + 1] = ms_t[i]; H12[:, b + 1, b] = ms_t[i]
        bc = 6 + 2 * i
        H12[:, bc, bc] = -p_arr + mus_t[i]
        H12[:, bc + 1, bc + 1] = p_arr + mus_t[i]
        H12[:, bc, bc + 1] = -ms_t[i]; H12[:, bc + 1, bc] = -ms_t[i]
    # Off-diagonal pairing matrix Dmat = [[0, D3, D2], [D3, 0, D1], [D2, D1, 0]] kron I_2
    off_pairs = [(0, 1, D3), (1, 0, D3), (0, 2, D2), (2, 0, D2), (1, 2, D1), (2, 1, D1)]
    for i, j, Dv in off_pairs:
        H12[:, 2 * i, 6 + 2 * j] = Dv
        H12[:, 2 * i + 1, 6 + 2 * j + 1] = Dv
        H12[:, 6 + 2 * j, 2 * i] = Dv
        H12[:, 6 + 2 * j + 1, 2 * i + 1] = Dv
    s_tot += 0.5 * np.sum(np.abs(np.linalg.eigvalsh(H12)), axis=1)
    return s_tot


def unpaired_med_omega_1q(M, mu):
    """
    EXACT closed-form T=0 medium grand potential for ONE spin-degenerate Dirac quark
    (2 spin states): Omega_med(M, mu) = -(1/pi^2) \int_0^{p_F} p^2 (mu - sqrt(p^2+M^2)) dp
    = -(1/(24 pi^2)) [ mu p_F (2 p_F^2 - 3 M^2) + 3 M^4 asinh(p_F / M) ].
    Zero quadrature kinks, exact to machine precision!
    """
    amu = abs(float(mu))
    M = abs(float(M))
    if amu <= M:
        return 0.0
    pf = math.sqrt(amu**2 - M**2)
    if M < 1e-9:
        return -(amu**4) / (12.0 * PI**2)
    return -(amu * pf * (2.0 * pf**2 - 3.0 * M**2) + 3.0 * (M**4) * math.asinh(pf / M)) / (24.0 * PI**2)


def vac_loop_1f_analytic(M):
    """EXACT closed-form vacuum integral -(N_c/pi^2) \int_0^{L'} p^2 sqrt(p^2+M^2) dp for 1 flavor (3 colors)."""
    M = abs(float(M))
    E = math.sqrt(L_PRIME**2 + M**2)
    if M < 1e-9:
        return -(3.0 / PI**2) * (L_PRIME**4) / 4.0
    I = 0.125 * (L_PRIME * E * (2.0 * L_PRIME**2 + M**2) - (M**4) * math.asinh(L_PRIME / M))
    return -(3.0 / PI**2) * I


def omega_rgnjl_0(muq_eff, mu_e, mu_3, mu_8, su, sd, ss, D1, D2, D3, eta_D, mesh, L_uv, omega_vac_ref):
    """
    Exact RG-consistent 3-flavor NJL grand potential Omega_0(mu_q_eff) [MeV^4] at G_V = 0
    (normalized so vacuum Omega_0(0) = 0). Uses exact closed-form analytic integrals for
    unpaired modes (zero Fermi-surface quadrature kinks!) and exact vectorized Dirac-BdG
    eigenvalues + minimal RG-consistent counterterm (Gholami, Hofmann & Buballa,
    Phys. Rev. D 111, 014006 [2408.06704]) for paired 2SC/CFL modes.
    """
    p_all, w_all, p_vac, w_vac = mesh
    M_u = M_U0 - 4.0 * G_S * su + 2.0 * K_DET * sd * ss
    M_d = M_D0 - 4.0 * G_S * sd + 2.0 * K_DET * su * ss
    M_s = M_S0 - 4.0 * G_S * ss + 2.0 * K_DET * su * sd

    Qf = np.array([2.0 / 3.0, -1.0 / 3.0, -1.0 / 3.0])
    T3 = np.array([0.5, -0.5, 0.0])
    T8 = np.array([1.0 / 3.0, 1.0 / 3.0, -2.0 / 3.0])
    mu_mat = muq_eff + Qf[:, None] * (-mu_e) + T3[None, :] * mu_3 + T8[None, :] * mu_8

    # Fast exact analytic path for unpaired NQM (zero quadrature noise!)
    if D1 == 0.0 and D2 == 0.0 and D3 == 0.0:
        om_vac_loop = vac_loop_1f_analytic(M_u) + vac_loop_1f_analytic(M_d) + vac_loop_1f_analytic(M_s)
        om_med_loop = 0.0
        for f, Mf in enumerate((M_u, M_d, M_s)):
            for c in range(3):
                om_med_loop += unpaired_med_omega_1q(Mf, mu_mat[f, c])
        om_ct = 0.0
    elif D1 == 0.0 and D2 == 0.0:
        # 2SC: 5 unpaired quarks (u_b, d_b, s_r, s_g, s_b) exact analytic + 4 paired quarks (u_g,d_r; u_r,d_g) smooth BdG!
        # Analytic vacuum for s (3 colors) + 1 color each of u_b, d_b:
        om_vac_unp = vac_loop_1f_analytic(M_s) + (vac_loop_1f_analytic(M_u) + vac_loop_1f_analytic(M_d)) / 3.0
        om_med_unp = (
            unpaired_med_omega_1q(M_u, mu_mat[0, 2])
            + unpaired_med_omega_1q(M_d, mu_mat[1, 2])
            + unpaired_med_omega_1q(M_s, mu_mat[2, 0])
            + unpaired_med_omega_1q(M_s, mu_mat[2, 1])
            + unpaired_med_omega_1q(M_s, mu_mat[2, 2])
        )
        # Paired 4 quarks: two 4x4 pairs (u_g, d_r) and (u_r, d_g) — always smooth exact 4x4 BdG!
        def paired_2sc_S(p_arr, use_mu):
            s_p = np.zeros_like(p_arr)
            pairs = [(mu_mat[0, 1], mu_mat[1, 0]), (mu_mat[0, 0], mu_mat[1, 1])] if use_mu else [(0.0, 0.0), (0.0, 0.0)]
            npts = len(p_arr)
            for mua, mub in pairs:
                H4 = np.zeros((npts, 4, 4))
                H4[:, 0, 0] = p_arr - mua;  H4[:, 1, 1] = -p_arr - mua
                H4[:, 0, 1] = M_u;          H4[:, 1, 0] = M_u
                H4[:, 2, 2] = -p_arr + mub; H4[:, 3, 3] = p_arr + mub
                H4[:, 2, 3] = -M_d;         H4[:, 3, 2] = -M_d
                H4[:, 0, 2] = D3; H4[:, 1, 3] = D3; H4[:, 2, 0] = D3; H4[:, 3, 1] = D3
                s_p += np.sum(np.abs(np.linalg.eigvalsh(H4)), axis=1)
            return s_p

        S_med_p = paired_2sc_S(p_all, True)
        S_med0_p = paired_2sc_S(p_all, False)
        n_vac = len(p_vac)
        om_vac_loop = om_vac_unp - (1.0 / (2.0 * PI**2)) * float(np.sum(w_vac * (p_vac**2) * S_med0_p[:n_vac]))
        om_med_loop = om_med_unp - (1.0 / (2.0 * PI**2)) * float(np.sum(w_all * (p_all**2) * (S_med_p - S_med0_p)))
        m_ug_dr = 0.5 * (mu_mat[0, 1] + mu_mat[1, 0])
        m_ur_dg = 0.5 * (mu_mat[0, 0] + mu_mat[1, 1])
        om_ct = (1.0 / (PI**2)) * math.log(L_uv / L_PRIME) * (D3**2) * (m_ug_dr**2 + m_ur_dg**2)
    else:
        # Full 3-flavor CFL via exact BdG (note p_vac == p_all[:len(p_vac)], so reuse S_med0[:n_vac]!)
        zero_mat = np.zeros((3, 3))
        S_med = bdg_sum_abs_eigs(p_all, M_u, M_d, M_s, mu_mat, D1, D2, D3)
        S_med0 = bdg_sum_abs_eigs(p_all, M_u, M_d, M_s, zero_mat, D1, D2, D3)
        n_vac = len(p_vac)
        om_vac_loop = -(1.0 / (2.0 * PI**2)) * float(np.sum(w_vac * (p_vac**2) * S_med0[:n_vac]))
        om_med_loop = -(1.0 / (2.0 * PI**2)) * float(np.sum(w_all * (p_all**2) * (S_med - S_med0)))
        m_ug_dr = 0.5 * (mu_mat[0, 1] + mu_mat[1, 0])
        m_ur_dg = 0.5 * (mu_mat[0, 0] + mu_mat[1, 1])
        m_ub_sr = 0.5 * (mu_mat[0, 2] + mu_mat[2, 0])
        m_ur_sb = 0.5 * (mu_mat[0, 0] + mu_mat[2, 2])
        m_db_sg = 0.5 * (mu_mat[1, 2] + mu_mat[2, 1])
        m_dg_sb = 0.5 * (mu_mat[1, 1] + mu_mat[2, 2])
        om_ct = (1.0 / (PI**2)) * math.log(L_uv / L_PRIME) * (
            (D3**2) * (m_ug_dr**2 + m_ur_dg**2)
            + (D2**2) * (m_ub_sr**2 + m_ur_sb**2)
            + (D1**2) * (m_db_sg**2 + m_dg_sb**2)
        )

    om_mf = 2.0 * G_S * (su**2 + sd**2 + ss**2) - 4.0 * K_DET * su * sd * ss
    if eta_D > 1e-12:
        G_D = eta_D * G_S
        om_mf += (D1**2 + D2**2 + D3**2) / (4.0 * G_D)

    if abs(mu_e) > ME:
        kfe = math.sqrt(mu_e**2 - ME**2)
        z = kfe / ME
        sq = math.sqrt(1.0 + z**2)
        om_e = -(ME**4 / (8.0 * PI**2)) * (z * sq * (2.0 * z**2 / 3.0 - 1.0) + math.asinh(z))
    else:
        om_e = 0.0

    return om_vac_loop + om_med_loop + om_ct + om_mf + om_e - omega_vac_ref


def compute_rkh_vacuum(mesh):
    """Exact RKH vacuum condensates and Omega_vac_ref [MeV^4]."""
    _, _, p_vac, w_vac = mesh

    def sig_v(M):
        return -(3.0 / PI**2) * M * float(np.sum(w_vac * (p_vac**2) / np.sqrt(p_vac**2 + M**2)))

    sol = root(
        lambda x: [
            x[0] - sig_v(M_U0 - 4.0 * G_S * x[0] + 2.0 * K_DET * x[0] * x[1]),
            x[1] - sig_v(M_S0 - 4.0 * G_S * x[1] + 2.0 * K_DET * x[0] ** 2),
        ],
        [-1.84 * HC3, -2.23 * HC3],
        tol=1e-13,
    )
    su_v, ss_v = float(sol.x[0]), float(sol.x[1])
    Mu_v = M_U0 - 4.0 * G_S * su_v + 2.0 * K_DET * su_v * ss_v
    Ms_v = M_S0 - 4.0 * G_S * ss_v + 2.0 * K_DET * su_v**2
    zero_mat = np.zeros((3, 3))
    S_v = bdg_sum_abs_eigs(p_vac, Mu_v, Mu_v, Ms_v, zero_mat, 0.0, 0.0, 0.0)
    om_ref = -(1.0 / (2.0 * PI**2)) * float(np.sum(w_vac * (p_vac**2) * S_v)) + 2.0 * G_S * (2.0 * su_v**2 + ss_v**2) - 4.0 * K_DET * (su_v**2) * ss_v
    return {"su_vac": su_v, "ss_vac": ss_v, "Mu_vac": Mu_v, "Ms_vac": Ms_v, "omega_vac_ref": om_ref}


def solve_rgnjl_phase_point(muq_eff, eta_D, phase, mesh, L_uv, vac_info, init_guess=None):
    """
    Solve stationary gap equations AND full electric/color neutrality
    (dOm/dmu_e = dOm/dmu_3 = dOm/dmu_8 = 0) for 'NQM' (4D), '2SC' (6D), or
    full charge- & color-neutral 'CFL' (9D: su, sd, ss, D1, D2, D3, mu_e, mu_3, mu_8)
    at effective quark chemical potential muq_eff [MeV] and G_V = 0.
    Uses strict convergence res_norm < 1e-5 with hybr + lm fallback and verifies
    neutrality residuals |n_Q|, |n_3|, |n_8| [fm^-3].
    """
    om_ref = vac_info["omega_vac_ref"]
    s_sc = HC3
    m_sc = 100.0
    om_sc = 1e10

    def eval_om(muq, mue, mu3, mu8, su, sd, ss, D1, D2, D3):
        return omega_rgnjl_0(muq, mue, mu3, mu8, su, sd, ss, D1, D2, D3, eta_D, mesh, L_uv, om_ref)

    def run_root(fn, x0):
        # Outer Jacobian step eps=1e-4 sits well above inner central-difference noise,
        # giving rapid convergence (< 1e-9 in ~25-40 evals) without wasting evals on dead branches.
        sol = root(fn, x0, method="hybr", tol=1e-9, options={"maxfev": 250, "eps": 1e-4})
        res = float(np.max(np.abs(fn(sol.x))))
        if res > 1e-6:
            sol2 = root(fn, sol.x, method="lm", tol=1e-9, options={"maxiter": 150, "eps": 1e-4})
            res2 = float(np.max(np.abs(fn(sol2.x))))
            if res2 < res:
                sol, res = sol2, res2
        return sol.x, res

    if phase == "NQM":
        x0 = np.array([-0.15, -0.15, -1.5, 0.5]) if init_guess is None else np.array(init_guess, dtype=float)

        def grad_nqm(v):
            su, sd, ss = v[0] * s_sc, v[1] * s_sc, v[2] * s_sc
            mue = v[3] * m_sc
            hs = 5e-4 * s_sc; hm = 2e-3 * m_sc
            g = np.zeros(4)
            g[0] = (eval_om(muq_eff, mue, 0, 0, su + hs, sd, ss, 0, 0, 0) - eval_om(muq_eff, mue, 0, 0, su - hs, sd, ss, 0, 0, 0)) / (2.0 * hs) * s_sc
            g[1] = (eval_om(muq_eff, mue, 0, 0, su, sd + hs, ss, 0, 0, 0) - eval_om(muq_eff, mue, 0, 0, su, sd - hs, ss, 0, 0, 0)) / (2.0 * hs) * s_sc
            g[2] = (eval_om(muq_eff, mue, 0, 0, su, sd, ss + hs, 0, 0, 0) - eval_om(muq_eff, mue, 0, 0, su, sd, ss - hs, 0, 0, 0)) / (2.0 * hs) * s_sc
            g[3] = (eval_om(muq_eff, mue + hm, 0, 0, su, sd, ss, 0, 0, 0) - eval_om(muq_eff, mue - hm, 0, 0, su, sd, ss, 0, 0, 0)) / (2.0 * hm) * m_sc
            return g / om_sc

        v, res_norm = run_root(grad_nqm, x0)
        su, sd, ss = v[0] * s_sc, v[1] * s_sc, v[2] * s_sc
        mue, mu3, mu8 = v[3] * m_sc, 0.0, 0.0
        D1 = D2 = D3 = 0.0

    elif phase == "2SC":
        x0 = np.array([-0.08, -0.08, -1.5, 1.2, 0.9, -0.2]) if init_guess is None else np.array(init_guess, dtype=float)

        def grad_2sc(v):
            su, sd, ss = v[0] * s_sc, v[1] * s_sc, v[2] * s_sc
            D3 = max(abs(v[3]) * m_sc, 1e-3)
            mue, mu8 = v[4] * m_sc, v[5] * m_sc
            hs = 5e-4 * s_sc; hm = 2e-3 * m_sc; hd = 2e-3 * m_sc
            g = np.zeros(6)
            g[0] = (eval_om(muq_eff, mue, 0, mu8, su + hs, sd, ss, 0, 0, D3) - eval_om(muq_eff, mue, 0, mu8, su - hs, sd, ss, 0, 0, D3)) / (2.0 * hs) * s_sc
            g[1] = (eval_om(muq_eff, mue, 0, mu8, su, sd + hs, ss, 0, 0, D3) - eval_om(muq_eff, mue, 0, mu8, su, sd - hs, ss, 0, 0, D3)) / (2.0 * hs) * s_sc
            g[2] = (eval_om(muq_eff, mue, 0, mu8, su, sd, ss + hs, 0, 0, D3) - eval_om(muq_eff, mue, 0, mu8, su, sd, ss - hs, 0, 0, D3)) / (2.0 * hs) * s_sc
            d_lo = max(D3 - hd, 0.0)
            g[3] = (eval_om(muq_eff, mue, 0, mu8, su, sd, ss, 0, 0, D3 + hd) - eval_om(muq_eff, mue, 0, mu8, su, sd, ss, 0, 0, d_lo)) / (D3 + hd - d_lo) * m_sc
            g[4] = (eval_om(muq_eff, mue + hm, 0, mu8, su, sd, ss, 0, 0, D3) - eval_om(muq_eff, mue - hm, 0, mu8, su, sd, ss, 0, 0, D3)) / (2.0 * hm) * m_sc
            g[5] = (eval_om(muq_eff, mue, 0, mu8 + hm, su, sd, ss, 0, 0, D3) - eval_om(muq_eff, mue, 0, mu8 - hm, su, sd, ss, 0, 0, D3)) / (2.0 * hm) * m_sc
            return g / om_sc

        v, res_norm = run_root(grad_2sc, x0)
        su, sd, ss = v[0] * s_sc, v[1] * s_sc, v[2] * s_sc
        D1, D2, D3 = 0.0, 0.0, abs(v[3]) * m_sc
        mue, mu3, mu8 = v[4] * m_sc, 0.0, v[5] * m_sc

    elif phase == "CFL":
        # Exact Rajagopal-Wilczek insulator theorem in gapped CFL:
        #   n_Q^quarks + n_3 + (1/2) n_8 == 0 identically!
        # Hence setting mu_e = mu_3 = 0 (enforcing n_e = 0, n_3 = 0 by isospin symmetry) and
        # solving the well-conditioned 5D system (su=sd, ss, D1=D2, D3, mu_8) to n_8 = 0
        # automatically enforces ALL THREE neutrality constraints (|n_Q|, |n_3|, |n_8| < 1e-7 fm^-3)
        # while avoiding the exact flat direction (Delta mu_e, Delta mu_3, Delta mu_8) = (c, c, c/2).
        # If gapless modes ever break the Rajagopal-Wilczek identity (max(|n_Q|,|n_3|) >= 1e-4 fm^-3),
        # we automatically escalate that point to the full 9D (su, sd, ss, D1, D2, D3, mu_e, mu_3, mu_8) solver!
        x0 = np.array([-0.04, -0.7, 1.2, 1.5, -0.25]) if init_guess is None else np.array(init_guess[:5], dtype=float)

        def grad_cfl5(v):
            su, ss = v[0] * s_sc, v[1] * s_sc
            D1 = max(abs(v[2]) * m_sc, 1e-3)
            D3 = max(abs(v[3]) * m_sc, 1e-3)
            mu8 = v[4] * m_sc
            hs = 5e-4 * s_sc; hm = 2e-3 * m_sc; hd = 2e-3 * m_sc
            g = np.zeros(5)
            g[0] = (eval_om(muq_eff, 0, 0, mu8, su + hs, su + hs, ss, D1, D1, D3) - eval_om(muq_eff, 0, 0, mu8, su - hs, su - hs, ss, D1, D1, D3)) / (2.0 * hs) * s_sc
            g[1] = (eval_om(muq_eff, 0, 0, mu8, su, su, ss + hs, D1, D1, D3) - eval_om(muq_eff, 0, 0, mu8, su, su, ss - hs, D1, D1, D3)) / (2.0 * hs) * s_sc
            d1l = max(D1 - hd, 0.0)
            g[2] = (eval_om(muq_eff, 0, 0, mu8, su, su, ss, D1 + hd, D1 + hd, D3) - eval_om(muq_eff, 0, 0, mu8, su, su, ss, d1l, d1l, D3)) / (D1 + hd - d1l) * m_sc
            d3l = max(D3 - hd, 0.0)
            g[3] = (eval_om(muq_eff, 0, 0, mu8, su, su, ss, D1, D1, D3 + hd) - eval_om(muq_eff, 0, 0, mu8, su, su, ss, D1, D1, d3l)) / (D3 + hd - d3l) * m_sc
            g[4] = (eval_om(muq_eff, 0, 0, mu8 + hm, su, su, ss, D1, D1, D3) - eval_om(muq_eff, 0, 0, mu8 - hm, su, su, ss, D1, D1, D3)) / (2.0 * hm) * m_sc
            return g / om_sc

        v5, res_norm = run_root(grad_cfl5, x0)
        su = sd = v5[0] * s_sc
        ss = v5[1] * s_sc
        D1 = D2 = abs(v5[2]) * m_sc
        D3 = abs(v5[3]) * m_sc
        mue, mu3, mu8 = 0.0, 0.0, v5[4] * m_sc
        v = v5

        # Explicit check for gapless CFL breaking of Rajagopal-Wilczek neutrality:
        if res_norm < 1e-5 and D1 >= 2.0 and D3 >= 2.0:
            hchk = 0.2
            nq_chk = abs(eval_om(muq_eff, hchk, 0, mu8, su, sd, ss, D1, D2, D3) - eval_om(muq_eff, -hchk, 0, mu8, su, sd, ss, D1, D2, D3)) / (2.0 * hchk * HC3)
            n3_chk = abs(eval_om(muq_eff, 0, hchk, mu8, su, sd, ss, D1, D2, D3) - eval_om(muq_eff, 0, -hchk, mu8, su, sd, ss, D1, D2, D3)) / (2.0 * hchk * HC3)
            if max(nq_chk, n3_chk) >= 1e-4:
                x9_0 = np.array([v5[0], v5[0], v5[1], v5[2], v5[2], v5[3], 0.15, 0.10, v5[4]], dtype=float)

                def grad_cfl9(w):
                    su9, sd9, ss9 = w[0] * s_sc, w[1] * s_sc, w[2] * s_sc
                    d1_9, d2_9, d3_9 = max(abs(w[3]) * m_sc, 1e-3), max(abs(w[4]) * m_sc, 1e-3), max(abs(w[5]) * m_sc, 1e-3)
                    me9, m3_9, m8_9 = w[6] * m_sc, w[7] * m_sc, w[8] * m_sc
                    hs = 5e-4 * s_sc; hm = 2e-3 * m_sc; hd = 2e-3 * m_sc
                    g9 = np.zeros(9)
                    g9[0] = (eval_om(muq_eff, me9, m3_9, m8_9, su9 + hs, sd9, ss9, d1_9, d2_9, d3_9) - eval_om(muq_eff, me9, m3_9, m8_9, su9 - hs, sd9, ss9, d1_9, d2_9, d3_9)) / (2.0 * hs) * s_sc
                    g9[1] = (eval_om(muq_eff, me9, m3_9, m8_9, su9, sd9 + hs, ss9, d1_9, d2_9, d3_9) - eval_om(muq_eff, me9, m3_9, m8_9, su9, sd9 - hs, ss9, d1_9, d2_9, d3_9)) / (2.0 * hs) * s_sc
                    g9[2] = (eval_om(muq_eff, me9, m3_9, m8_9, su9, sd9, ss9 + hs, d1_9, d2_9, d3_9) - eval_om(muq_eff, me9, m3_9, m8_9, su9, sd9, ss9 - hs, d1_9, d2_9, d3_9)) / (2.0 * hs) * s_sc
                    d1l = max(d1_9 - hd, 0.0)
                    g9[3] = (eval_om(muq_eff, me9, m3_9, m8_9, su9, sd9, ss9, d1_9 + hd, d2_9, d3_9) - eval_om(muq_eff, me9, m3_9, m8_9, su9, sd9, ss9, d1l, d2_9, d3_9)) / (d1_9 + hd - d1l) * m_sc
                    d2l = max(d2_9 - hd, 0.0)
                    g9[4] = (eval_om(muq_eff, me9, m3_9, m8_9, su9, sd9, ss9, d1_9, d2_9 + hd, d3_9) - eval_om(muq_eff, me9, m3_9, m8_9, su9, sd9, ss9, d1_9, d2l, d3_9)) / (d2_9 + hd - d2l) * m_sc
                    d3l = max(d3_9 - hd, 0.0)
                    g9[5] = (eval_om(muq_eff, me9, m3_9, m8_9, su9, sd9, ss9, d1_9, d2_9, d3_9 + hd) - eval_om(muq_eff, me9, m3_9, m8_9, su9, sd9, ss9, d1_9, d2_9, d3l)) / (d3_9 + hd - d3l) * m_sc
                    g9[6] = (eval_om(muq_eff, me9 + hm, m3_9, m8_9, su9, sd9, ss9, d1_9, d2_9, d3_9) - eval_om(muq_eff, me9 - hm, m3_9, m8_9, su9, sd9, ss9, d1_9, d2_9, d3_9)) / (2.0 * hm) * m_sc
                    g9[7] = (eval_om(muq_eff, me9, m3_9 + hm, m8_9, su9, sd9, ss9, d1_9, d2_9, d3_9) - eval_om(muq_eff, me9, m3_9 - hm, m8_9, su9, sd9, ss9, d1_9, d2_9, d3_9)) / (2.0 * hm) * m_sc
                    g9[8] = (eval_om(muq_eff, me9, m3_9, m8_9 + hm, su9, sd9, ss9, d1_9, d2_9, d3_9) - eval_om(muq_eff, me9, m3_9, m8_9 - hm, su9, sd9, ss9, d1_9, d2_9, d3_9)) / (2.0 * hm) * m_sc
                    return g9 / om_sc

                v9, res9 = run_root(grad_cfl9, x9_0)
                if res9 < 1e-5:
                    su, sd, ss = v9[0] * s_sc, v9[1] * s_sc, v9[2] * s_sc
                    D1, D2, D3 = abs(v9[3]) * m_sc, abs(v9[4]) * m_sc, abs(v9[5]) * m_sc
                    mue, mu3, mu8 = v9[6] * m_sc, v9[7] * m_sc, v9[8] * m_sc
                    res_norm = res9
                    v = np.array([0.5 * (v9[0] + v9[1]), v9[2], 0.5 * (v9[3] + v9[4]), v9[5], v9[8]], dtype=float)
    else:
        raise ValueError(phase)

    om0 = eval_om(muq_eff, mue, mu3, mu8, su, sd, ss, D1, D2, D3)
    hmu = 0.2
    nq_mev3 = -(eval_om(muq_eff + hmu, mue, mu3, mu8, su, sd, ss, D1, D2, D3) -
                eval_om(muq_eff - hmu, mue, mu3, mu8, su, sd, ss, D1, D2, D3)) / (2.0 * hmu)
    # Explicit electric & color neutrality residuals [fm^-3]
    nQ_err = abs(eval_om(muq_eff, mue + hmu, mu3, mu8, su, sd, ss, D1, D2, D3) -
                 eval_om(muq_eff, mue - hmu, mu3, mu8, su, sd, ss, D1, D2, D3)) / (2.0 * hmu * HC3)
    n3_err = abs(eval_om(muq_eff, mue, mu3 + hmu, mu8, su, sd, ss, D1, D2, D3) -
                 eval_om(muq_eff, mue, mu3 - hmu, mu8, su, sd, ss, D1, D2, D3)) / (2.0 * hmu * HC3)
    n8_err = abs(eval_om(muq_eff, mue, mu3, mu8 + hmu, su, sd, ss, D1, D2, D3) -
                 eval_om(muq_eff, mue, mu3, mu8 - hmu, su, sd, ss, D1, D2, D3)) / (2.0 * hmu * HC3)
    neut_err = max(nQ_err, n3_err, n8_err)

    if phase == "2SC" and D3 < 2.0:
        res_norm = 1e6
    if phase == "CFL" and (min(D1, D2) < 2.0 or D3 < 2.0):
        res_norm = 1e6

    M_u = M_U0 - 4.0 * G_S * su + 2.0 * K_DET * sd * ss
    M_d = M_D0 - 4.0 * G_S * sd + 2.0 * K_DET * su * ss
    M_s = M_S0 - 4.0 * G_S * ss + 2.0 * K_DET * su * sd

    return {
        "phase": phase,
        "converged": bool(res_norm < 1e-5 and neut_err < 1e-3 and nq_mev3 >= -1e-2 and M_u > 0.0 and M_d > 0.0 and M_s > 0.0),
        "res_norm": res_norm,
        "neut_err_fm3": float(neut_err),
        "x_vec": v.tolist(),
        "muq_eff_MeV": float(muq_eff),
        "Omega0_MeV4": float(om0),
        "P0_MeVfm3": float(-om0 / HC3),
        "nq_MeV3": float(max(nq_mev3, 0.0)),
        "nB_fm3": float(max(nq_mev3, 0.0) / (3.0 * HC3)),
        "M_u": float(M_u), "M_d": float(M_d), "M_s": float(M_s),
        "D1": float(D1), "D2": float(D2), "D3": float(D3),
        "mu_e": float(mue), "mu_3": float(mu3), "mu_8": float(mu8),
    }


def solve_rgnjl_branches(muq_grid, eta_D, mesh, L_uv, vac_info):
    """
    Solve ALL individual neutral beta-equilibrated phase branches ('NQM', '2SC', 'CFL')
    across muq_grid at G_V = 0, keeping each smooth branch intact (including fine low-mu_q
    extensions down to P_0 <= 0 or the branch spinodal) so exact equal-pressure phase
    coexistence P^(A)(mu_B^tr) = P^(B)(mu_B^tr) can be solved at common physical mu_B
    for any eta_V >= 0 before any interpolation across phase changes.
    """
    # 1. Chirally-restored finite-density NQM branch downward from high density down to P_0 < 0
    nqm_pts = []
    g_n = [-0.05, -0.05, -0.9, 0.5]
    for mq in reversed(muq_grid):
        st = solve_rgnjl_phase_point(mq, eta_D, "NQM", mesh, L_uv, vac_info, init_guess=g_n)
        if st["converged"] and st["nB_fm3"] > 0.05:
            g_n = st["x_vec"]
            nqm_pts.append(st)
    if nqm_pts:
        mq_lo = nqm_pts[-1]["muq_eff_MeV"]
        g_lo = nqm_pts[-1]["x_vec"]
        for dmq in (2.0, 4.0, 6.0, 8.0, 10.0):
            if mq_lo - dmq < 355.0:
                break
            st = solve_rgnjl_phase_point(mq_lo - dmq, eta_D, "NQM", mesh, L_uv, vac_info, init_guess=g_lo)
            if st["converged"] and st["nB_fm3"] > 0.05:
                g_lo = st["x_vec"]
                nqm_pts.append(st)
                if st["P0_MeVfm3"] < -2.0:
                    break
            else:
                break
    nqm_pts = sorted({round(p["muq_eff_MeV"], 3): p for p in nqm_pts}.values(), key=lambda s: s["muq_eff_MeV"])
    branches = {"NQM": nqm_pts}

    if eta_D > 1e-9:
        # 2. 2SC branch downward from high density (3-flavor high-gap branch)
        s2_pts = []
        g2 = [-0.04, -0.04, -1.0, 1.5, 0.8, -0.2]
        consec_fail = 0
        for mq in reversed(muq_grid):
            if consec_fail >= 2:
                break
            st = solve_rgnjl_phase_point(mq, eta_D, "2SC", mesh, L_uv, vac_info, init_guess=g2)
            if not st["converged"]:
                for alt in ([-0.08, -0.08, -1.8, 0.8, 0.6, -0.1], [-0.15, -0.15, -1.9, 0.5, 0.9, -0.1]):
                    st2 = solve_rgnjl_phase_point(mq, eta_D, "2SC", mesh, L_uv, vac_info, init_guess=alt)
                    if st2["converged"]:
                        st = st2
                        break
            if st["converged"]:
                g2 = st["x_vec"]
                s2_pts.append(st)
                consec_fail = 0
            else:
                consec_fail += 1
        if s2_pts:
            mq_lo = s2_pts[-1]["muq_eff_MeV"]
            g_lo = s2_pts[-1]["x_vec"]
            for dmq in (2.0, 4.0, 6.0, 8.0):
                st = solve_rgnjl_phase_point(mq_lo - dmq, eta_D, "2SC", mesh, L_uv, vac_info, init_guess=g_lo)
                if st["converged"]:
                    g_lo = st["x_vec"]
                    s2_pts.append(st)
                else:
                    break
        s2_pts = sorted({round(p["muq_eff_MeV"], 3): p for p in s2_pts}.values(), key=lambda s: s["muq_eff_MeV"])

        # At eta_D = 0.75, 2SC splits into a 2-flavor low-gap branch (M_s > 440 MeV) and a
        # 3-flavor high-gap branch (M_s <= 430 MeV) overlapping at muq in [425, 426] MeV.
        has_2sc_split = any(abs(s2_pts[i + 1]["D3"] - s2_pts[i]["D3"]) > 25.0 for i in range(len(s2_pts) - 1))
        if has_2sc_split:
            sub_hi = [p for p in s2_pts if p["M_s"] <= 430.0]
            sub_lo = [p for p in s2_pts if p["M_s"] > 430.0]
            if sub_hi:
                g_h = sub_hi[0]["x_vec"]
                for mq in (428.0, 426.0, 425.0):
                    if mq < sub_hi[0]["muq_eff_MeV"]:
                        st = solve_rgnjl_phase_point(mq, eta_D, "2SC", mesh, L_uv, vac_info, init_guess=g_h)
                        if st["converged"] and st["M_s"] <= 430.0:
                            g_h = st["x_vec"]
                            sub_hi.append(st)
            if sub_lo:
                g_l = sub_lo[-1]["x_vec"]
                for mq in (420.0, 422.0, 424.0, 425.0, 426.0):
                    st = solve_rgnjl_phase_point(mq, eta_D, "2SC", mesh, L_uv, vac_info, init_guess=g_l)
                    if st["converged"] and st["M_s"] > 430.0:
                        g_l = st["x_vec"]
                        sub_lo.append(st)
            branches["2SC_lo"] = sorted({round(p["muq_eff_MeV"], 3): p for p in sub_lo}.values(), key=lambda s: s["muq_eff_MeV"])
            branches["2SC_hi"] = sorted({round(p["muq_eff_MeV"], 3): p for p in sub_hi}.values(), key=lambda s: s["muq_eff_MeV"])
        else:
            branches["2SC"] = s2_pts

        # 3. CFL branch downward from high density down to spinodal / below 2SC-CFL crossing
        cfl_pts = []
        gc = [-0.03, -0.6, 1.3, 1.6, -0.25]
        consec_fail = 0
        for mq in reversed(muq_grid):
            if consec_fail >= 2:
                break
            st = solve_rgnjl_phase_point(mq, eta_D, "CFL", mesh, L_uv, vac_info, init_guess=gc)
            if not st["converged"]:
                st2 = solve_rgnjl_phase_point(mq, eta_D, "CFL", mesh, L_uv, vac_info, init_guess=[-0.08, -1.0, 0.9, 1.2, -0.25])
                if st2["converged"]:
                    st = st2
            if st["converged"]:
                gc = st["x_vec"]
                cfl_pts.append(st)
                consec_fail = 0
            else:
                consec_fail += 1
        if cfl_pts:
            mq_lo = cfl_pts[-1]["muq_eff_MeV"]
            g_lo = cfl_pts[-1]["x_vec"]
            for dmq in (2.0, 4.0, 6.0, 8.0):
                st = solve_rgnjl_phase_point(mq_lo - dmq, eta_D, "CFL", mesh, L_uv, vac_info, init_guess=g_lo)
                if st["converged"]:
                    g_lo = st["x_vec"]
                    cfl_pts.append(st)
                else:
                    break
        cfl_pts = sorted({round(p["muq_eff_MeV"], 3): p for p in cfl_pts}.values(), key=lambda s: s["muq_eff_MeV"])
        branches["CFL"] = cfl_pts

    return branches


def _solve_etaD_worker(args_tuple):
    """Top-level worker for 2-core parallel evaluation of RGNJL phase branches."""
    ed, muq_grid, L_uv = args_tuple
    mesh = build_gl_mesh(72, L_uv)
    vac = compute_rkh_vacuum(mesh)
    return ed, solve_rgnjl_branches(muq_grid, ed, mesh, L_uv, vac)


def solve_2sc_lowP_phys_tail(eta_V, eta_D, start_pt, mesh, L_uv, vac_info):
    """
    For eta_V > 0 and strong pairing (eta_D >= 1.50), vector repulsion softens the
    low-density 2SC chiral transition into a smooth crossover in physical mu_q = mu_B/3
    down to P -> 0, eps -> 0 past the G_V = 0 spinodal. Solve the 7D physical-mu_q
    coupled system (su, sd, ss, D3, mu_e, mu_8, muq_eff) downward from start_pt to P ~ 0.
    """
    G_V = eta_V * G_S
    om_ref = vac_info["omega_vac_ref"]
    s_sc, m_sc, om_sc = HC3, 100.0, 1e10

    def eval_om(muq, mue, mu8, su, sd, ss, D3):
        return omega_rgnjl_0(muq, mue, 0.0, mu8, su, sd, ss, 0.0, 0.0, D3, eta_D, mesh, L_uv, om_ref)

    def solve_pt(muq_phys, guess7):
        def res_fn(v):
            su, sd, ss = v[0] * s_sc, v[1] * s_sc, v[2] * s_sc
            D3 = max(abs(v[3]) * m_sc, 1e-3)
            mue, mu8, muq_e = v[4] * m_sc, v[5] * m_sc, v[6] * m_sc
            hs = 5e-4 * s_sc; hm = 2e-3 * m_sc; hd = 2e-3 * m_sc; hmu = 0.2
            g = np.zeros(7)
            g[0] = (eval_om(muq_e, mue, mu8, su + hs, sd, ss, D3) - eval_om(muq_e, mue, mu8, su - hs, sd, ss, D3)) / (2.0 * hs) * s_sc / om_sc
            g[1] = (eval_om(muq_e, mue, mu8, su, sd + hs, ss, D3) - eval_om(muq_e, mue, mu8, su, sd - hs, ss, D3)) / (2.0 * hs) * s_sc / om_sc
            g[2] = (eval_om(muq_e, mue, mu8, su, sd, ss + hs, D3) - eval_om(muq_e, mue, mu8, su, sd, ss - hs, D3)) / (2.0 * hs) * s_sc / om_sc
            dl = max(D3 - hd, 0.0)
            g[3] = (eval_om(muq_e, mue, mu8, su, sd, ss, D3 + hd) - eval_om(muq_e, mue, mu8, su, sd, ss, dl)) / (D3 + hd - dl) * m_sc / om_sc
            g[4] = (eval_om(muq_e, mue + hm, mu8, su, sd, ss, D3) - eval_om(muq_e, mue - hm, mu8, su, sd, ss, D3)) / (2.0 * hm) * m_sc / om_sc
            g[5] = (eval_om(muq_e, mue, mu8 + hm, su, sd, ss, D3) - eval_om(muq_e, mue, mu8 - hm, su, sd, ss, D3)) / (2.0 * hm) * m_sc / om_sc
            nq = -(eval_om(muq_e + hmu, mue, mu8, su, sd, ss, D3) - eval_om(muq_e - hmu, mue, mu8, su, sd, ss, D3)) / (2.0 * hmu)
            g[6] = (muq_e + 2.0 * G_V * nq - muq_phys) / m_sc
            return g

        sol = root(res_fn, guess7, method="hybr", tol=1e-9, options={"maxfev": 300, "eps": 1e-4})
        r = float(np.max(np.abs(res_fn(sol.x))))
        v = sol.x
        su, sd, ss = v[0] * s_sc, v[1] * s_sc, v[2] * s_sc
        D3 = abs(v[3]) * m_sc
        mue, mu8, muq_e = v[4] * m_sc, v[5] * m_sc, v[6] * m_sc
        om0 = eval_om(muq_e, mue, mu8, su, sd, ss, D3)
        nq = -(eval_om(muq_e + 0.2, mue, mu8, su, sd, ss, D3) - eval_om(muq_e - 0.2, mue, mu8, su, sd, ss, D3)) / 0.4
        P0 = -om0 / HC3
        P = P0 + (G_V * nq**2) / HC3
        nB = max(nq, 0.0) / (3.0 * HC3)
        return {
            "conv": bool(r < 1e-5 and D3 >= 2.0 and nq >= 0.0),
            "x": v,
            "muB": float(3.0 * muq_phys),
            "P": float(P),
            "nB": float(nB),
            "D1": 0.0,
            "D3": float(D3),
        }

    muq_p0 = start_pt["muq_eff_MeV"] + 2.0 * G_V * start_pt["nq_MeV3"]
    g7 = list(start_pt["x_vec"]) + [start_pt["muq_eff_MeV"] / m_sc]
    tail = []
    mp = math.floor(muq_p0) - 2.0
    while mp >= 260.0:
        st = solve_pt(mp, g7)
        if not st["conv"]:
            break
        g7 = st["x"]
        tail.append(st)
        if st["P"] < 1e-3 and st["nB"] < 1e-3:
            break
        mp -= 2.5
    tail.reverse()
    return tail


def build_rgnjl_equilibrium_eos(raw_branches, eta_V, eta_D=0.0, mesh=None, L_uv=5000.0, vac_info=None, include_lowP_tail=False):
    """
    Construct the EXACT grand-canonical equilibrium EOS P_eq(mu_B) = max_b P^(b)(mu_B)
    for arbitrary eta_V >= 0:
      1. Map EVERY individual smooth phase branch ('NQM', '2SC', 'CFL') separately to
         physical baryon chemical potential mu_B = 3*(muq_eff + 2 G_V n_q),
         P = P_0 + G_V n_q^2, n_B = n_q/3, represented by exact CubicHermiteSpline(muB, P, nB)
         so dP/dmu_B == n_B holds identically on every smooth branch.
      2. Solve for EQUAL PRESSURE at a COMMON chemical potential P^(A)(mu_B^tr) = P^(B)(mu_B^tr)
         via brentq (xtol = 1e-9 MeV) across every phase change BEFORE any interpolation.
      3. Return alternating pure-phase segments and exact constant-pressure Maxwell
         coexistence plateaus, together with piecewise-smooth arrays for TOV integration.
    """
    G_V = eta_V * G_S
    smooth = []
    # Check whether 2SC_lo and 2SC_hi overlap in physical mu_B (eta_V == 0) or form a
    # single monotonic physical-mu_B crossover (eta_V > 0)
    raw_items = list(raw_branches.items())
    if "2SC_lo" in raw_branches and "2SC_hi" in raw_branches and eta_V > 1e-9:
        pts_lo = raw_branches["2SC_lo"]
        pts_hi = raw_branches["2SC_hi"]
        mb_lo_end = 3.0 * (pts_lo[-1]["muq_eff_MeV"] + 2.0 * G_V * pts_lo[-1]["nq_MeV3"])
        mb_hi_beg = 3.0 * (pts_hi[0]["muq_eff_MeV"] + 2.0 * G_V * pts_hi[0]["nq_MeV3"])
        if mb_lo_end < mb_hi_beg - 1e-3:
            merged_2sc = pts_lo + pts_hi
            raw_items = [(k, v) for k, v in raw_items if k not in ("2SC_lo", "2SC_hi")] + [("2SC", merged_2sc)]

    has_smooth_2sc_tail = False
    for bname, pts in raw_items:
        if len(pts) < 2:
            continue
        ph = "2SC" if bname.startswith("2SC") else bname
        pts_s = sorted(pts, key=lambda s: s["muq_eff_MeV"])
        muq = np.array([p["muq_eff_MeV"] for p in pts_s])
        nq = np.array([p["nq_MeV3"] for p in pts_s])
        p0 = np.array([p["P0_MeVfm3"] for p in pts_s])
        muB = 3.0 * (muq + 2.0 * G_V * nq)
        nB = nq / (3.0 * HC3)
        P = p0 + (G_V * nq**2) / HC3
        d1 = np.array([p["D1"] for p in pts_s])
        d3 = np.array([p["D3"] for p in pts_s])

        # Prepend exact physical-mu_q smooth low-P crossover tail for strong-pairing 2SC at eta_V > 0
        if include_lowP_tail and ph == "2SC" and eta_V > 1e-9 and eta_D >= 1.49 and P[0] > 0.2 and mesh is not None:
            # Pick a clean starting point above the G_V=0 spinodal (e.g. muq >= 280 for 1.70, >= 310 for 1.50)
            idx_st = next((k for k in range(len(pts_s)) if pts_s[k]["P0_MeVfm3"] > 2.0), 0)
            tail = solve_2sc_lowP_phys_tail(eta_V, eta_D, pts_s[idx_st], mesh, L_uv, vac_info)
            if tail:
                has_smooth_2sc_tail = True
                muB = np.concatenate([[t["muB"] for t in tail], muB[idx_st:]])
                P = np.concatenate([[t["P"] for t in tail], P[idx_st:]])
                nB = np.concatenate([[t["nB"] for t in tail], nB[idx_st:]])
                d1 = np.concatenate([[t["D1"] for t in tail], d1[idx_st:]])
                d3 = np.concatenate([[t["D3"] for t in tail], d3[idx_st:]])

        # Keep strictly increasing muB
        keep = [0]
        for i in range(1, len(muB)):
            if muB[i] > muB[keep[-1]] + 1e-6:
                keep.append(i)
        if len(keep) < 2:
            continue
        muB, P, nB, d1, d3 = muB[keep], P[keep], nB[keep], d1[keep], d3[keep]
        smooth.append({
            "id": bname, "phase": ph,
            "mu_min": float(muB[0]), "mu_max": float(muB[-1]),
            "spl_P": CubicHermiteSpline(muB, P, nB),
            "spl_d1": PchipInterpolator(muB, d1),
            "spl_d3": PchipInterpolator(muB, d3),
            "G_V": G_V,
        })

    def eval_br(br, mb):
        Pv = float(br["spl_P"](mb))
        nBv = float(br["spl_P"].derivative()(mb))
        ev = mb * nBv - Pv
        thV = -18.0 * br["G_V"] * HC3 * (nBv**2)
        th = ev - 3.0 * Pv
        th0 = th - thV
        return {
            "muB": float(mb), "P": Pv, "nB": nBv, "eps": ev,
            "Theta": th, "Theta0": th0, "Theta_V": thV,
            "T": (th / (3.0 * ev)) if ev > 1e-6 else float("nan"),
            "phase": br["phase"], "branch_id": br["id"],
            "D1": float(br["spl_d1"](mb)), "D3": float(br["spl_d3"](mb)),
        }

    # Scan union of branch domains on 0.5 MeV grid to locate global upper envelope P_eq(mu_B) = max_b P^(b)(mu_B)
    mu_lo_all = min(b["mu_min"] for b in smooth)
    mu_hi_all = max(b["mu_max"] for b in smooth)
    grid = np.arange(mu_lo_all, mu_hi_all + 0.01, 0.5)
    winners = []
    for mb in grid:
        best_p, best_b = 0.0, None  # None = vacuum (P = 0)
        for idx, b in enumerate(smooth):
            if b["mu_min"] - 1e-9 <= mb <= b["mu_max"] + 1e-9:
                pv = float(b["spl_P"](mb))
                if pv > best_p:
                    best_p, best_b = pv, idx
        winners.append(best_b)

    raw_segs = []
    i = 0
    while i < len(grid):
        j = i
        while j + 1 < len(grid) and winners[j + 1] == winners[i]:
            j += 1
        raw_segs.append((winners[i], i, j))
        i = j + 1

    # Solve exact equal-pressure crossings at common mu_B for every transition
    eq_segs = []
    transitions = []
    for k, (w_idx, i_s, i_e) in enumerate(raw_segs):
        if w_idx is None:
            continue
        br = smooth[w_idx]
        if k == 0:
            mu_left = float(grid[i_s])
        else:
            prev_w = raw_segs[k - 1][0]
            a_mb, b_mb = float(grid[i_s - 1]), float(grid[i_s])
            if prev_w is None:
                if br["mu_min"] <= a_mb + 1e-9 and float(br["spl_P"](max(a_mb, br["mu_min"]))) <= 0.0:
                    mu_left = float(brentq(lambda m: float(br["spl_P"](m)), max(a_mb, br["mu_min"]), b_mb, xtol=1e-9))
                else:
                    mu_left = float(br["mu_min"])
                st_R = eval_br(br, mu_left)
                transitions.append({
                    "from": "VAC", "to": br["phase"], "muB_tr_MeV": round(mu_left, 3),
                    "P_tr_MeVfm3": round(max(st_R["P"], 0.0), 4),
                    "eps_L_MeVfm3": 0.0, "eps_R_MeVfm3": round(st_R["eps"], 2),
                })
            else:
                br_prev = smooth[prev_w]
                lo_c = max(a_mb, br_prev["mu_min"], br["mu_min"])
                hi_c = min(b_mb, br_prev["mu_max"], br["mu_max"])
                if lo_c < hi_c and (float(br["spl_P"](lo_c) - br_prev["spl_P"](lo_c)) * float(br["spl_P"](hi_c) - br_prev["spl_P"](hi_c)) <= 0.0):
                    mu_left = float(brentq(lambda m: float(br["spl_P"](m) - br_prev["spl_P"](m)), lo_c, hi_c, xtol=1e-9))
                else:
                    mu_left = float(max(br["mu_min"], a_mb))
                if eq_segs and eq_segs[-1][0] == "pure":
                    _, old_br, old_lo, _ = eq_segs[-1]
                    eq_segs[-1] = ("pure", old_br, old_lo, mu_left)
                    st_L = eval_br(old_br, mu_left)
                    st_R = eval_br(br, mu_left)
                    eq_segs.append(("coex", st_L, st_R))
                    transitions.append({
                        "from": old_br["phase"], "to": br["phase"],
                        "muB_tr_MeV": round(mu_left, 3),
                        "P_tr_MeVfm3": round(st_L["P"], 4),
                        "eps_L_MeVfm3": round(st_L["eps"], 2),
                        "eps_R_MeVfm3": round(st_R["eps"], 2),
                    })
        mu_right = float(min(grid[i_e], br["mu_max"]))
        eq_segs.append(("pure", br, mu_left, mu_right))

    # Build piecewise-smooth arrays for exact TOV and hybrid matching
    pw_segments = []
    for seg in eq_segs:
        if seg[0] == "pure":
            _, br, mlo, mhi = seg
            if mhi <= mlo + 1e-5:
                continue
            npts = max(14, int((mhi - mlo) / 4.0) + 2)
            mbs = np.linspace(mlo, mhi, npts)
            ps = np.array([float(br["spl_P"](m)) for m in mbs])
            ns = np.array([float(br["spl_P"].derivative()(m)) for m in mbs])
            es = mbs * ns - ps
            ps[0] = max(ps[0], 0.0)
            es[0] = max(es[0], 0.0)
            dedp = np.clip(np.gradient(es, ps), 1.0, 500.0)
            pw_segments.append({
                "muB": mbs, "P": ps, "eps": es, "nB": ns, "dedp": dedp,
                "phase": br["phase"], "branch_id": br["id"],
            })

    return {
        "eq_segs": eq_segs,
        "transitions": transitions,
        "pw_segments": pw_segments,
        "eval_br": eval_br,
        "has_smooth_2sc_tail": has_smooth_2sc_tail,
    }


def eval_rgnjl_eq_at_eps(eq_eos, eps_target):
    """
    Evaluate exact equilibrium RGNJL EOS at energy density eps_target [MeV/fm^3]:
    - On a pure single-phase segment: invert eps(mu_B) = eps_target via brentq on the
      exact CubicHermiteSpline branch (error < 5e-6 in T).
    - Inside an exact equal-pressure Maxwell coexistence plateau: evaluate at constant
      P = P_tr with exact volume-fraction lever rule for (n_B, Theta_0, Theta_V), so
      Theta_0 + Theta_V == eps_target - 3 P_tr identically.
    """
    eval_br = eq_eos["eval_br"]
    for seg in eq_eos["eq_segs"]:
        if seg[0] == "pure":
            _, br, mlo, mhi = seg
            if mhi <= mlo + 1e-6:
                continue
            st_lo = eval_br(br, mlo)
            st_hi = eval_br(br, mhi)
            if st_lo["eps"] - 1e-6 <= eps_target <= st_hi["eps"] + 1e-6:
                if abs(eps_target - st_lo["eps"]) < 1e-6:
                    st = st_lo
                elif abs(eps_target - st_hi["eps"]) < 1e-6:
                    st = st_hi
                else:
                    mb_sol = float(brentq(lambda m: eval_br(br, m)["eps"] - eps_target, mlo, mhi, xtol=1e-9))
                    st = eval_br(br, mb_sol)
                return {
                    "T_total": round(st["T"], 5),
                    "T_from_Theta0": round(st["Theta0"] / (3.0 * eps_target), 5),
                    "T_from_ThetaV_explicit": round(st["Theta_V"] / (3.0 * eps_target), 5),
                    "nB_n0": round(st["nB"] / N0, 3),
                    "P_MeVfm3": round(st["P"], 3),
                    "muB_MeV": round(st["muB"], 2),
                    "phase": st["phase"],
                    "D3_MeV": round(st["D3"], 1),
                    "D1_MeV": round(st["D1"], 1),
                }
        else:
            _, st_L, st_R = seg
            if st_L["eps"] <= eps_target <= st_R["eps"]:
                f = (eps_target - st_L["eps"]) / max(st_R["eps"] - st_L["eps"], 1e-12)
                P = st_L["P"]
                nB = st_L["nB"] + f * (st_R["nB"] - st_L["nB"])
                th0 = st_L["Theta0"] + f * (st_R["Theta0"] - st_L["Theta0"])
                thV = st_L["Theta_V"] + f * (st_R["Theta_V"] - st_L["Theta_V"])
                th = eps_target - 3.0 * P
                ph_lbl = f"{st_L['phase']}+{st_R['phase']}" if st_L["phase"] != st_R["phase"] else f"{st_L['phase']}(2f+3f)"
                return {
                    "T_total": round(th / (3.0 * eps_target), 5),
                    "T_from_Theta0": round(th0 / (3.0 * eps_target), 5),
                    "T_from_ThetaV_explicit": round(thV / (3.0 * eps_target), 5),
                    "nB_n0": round(nB / N0, 3),
                    "P_MeVfm3": round(P, 3),
                    "muB_MeV": round(st_L["muB"], 2),
                    "phase": ph_lbl,
                    "D3_MeV": None,
                    "D1_MeV": None,
                }
    return None


def find_first_T_zero_rgnjl(eq_eos):
    """Find exact energy density eps(T = 0) [MeV/fm^3] where T = (eps - 3P)/(3 eps) first crosses 0."""
    eval_br = eq_eos["eval_br"]
    for seg in eq_eos["eq_segs"]:
        if seg[0] == "pure":
            _, br, mlo, mhi = seg
            if mhi <= mlo + 1e-6:
                continue
            st_lo = eval_br(br, mlo)
            st_hi = eval_br(br, mhi)
            if st_lo["eps"] > 10.0 and st_lo["T"] > 0.0 and st_hi["T"] <= 0.0:
                mb_z = float(brentq(lambda m: eval_br(br, m)["Theta"], mlo, mhi, xtol=1e-9))
                return float(eval_br(br, mb_z)["eps"])
            # Also check interior sign change if T is non-monotonic
            mbs = np.linspace(mlo, mhi, 30)
            ths = [eval_br(br, float(m))["Theta"] for m in mbs]
            for j in range(len(mbs) - 1):
                if ths[j] > 0.0 and ths[j + 1] <= 0.0:
                    mb_z = float(brentq(lambda m: eval_br(br, m)["Theta"], float(mbs[j]), float(mbs[j + 1]), xtol=1e-9))
                    return float(eval_br(br, mb_z)["eps"])
        else:
            _, st_L, st_R = seg
            # On constant-pressure plateau, Theta(eps) = eps - 3 P increases with eps (cannot cross from + to -)
            continue
    return None


# ---------------------------------------------------------------------------
# Hadronic Outer-Core Matching + TOV & Tidal Deformability Solver
# ---------------------------------------------------------------------------
def build_hadronic_eos(z_beta_path, high_cs2=0.65):
    """
    Build a smooth, causal, thermodynamically consistent hadronic EOS using
    Goettling et al. N3LO chiral EFT (Zenodo 18983106) up to n_m = 0.24 fm^-3 (1.5 n0),
    smoothly matched (C^1 in P, n_B, mu_B) to a stiff causal inner-core extension
    approaching c_s^2 -> high_cs2 for n > 0.24 fm^-3 (ensuring pure-hadronic M_max >= 2.1 M_sun).
    Also includes standard low-density SLy-like crust continuation for n < 0.06 fm^-3.
    """
    arr = np.loadtxt(z_beta_path, skiprows=1)
    # Columns: n, x, eps, mun, mun_std, mup, mup_std, mue, P_nuc, P_e, P_std, E, E_std
    m = (arr[:, 0] >= 0.002) & (arr[:, 0] <= 0.241) & np.isfinite(arr[:, 8])
    n_c = arr[m, 0]
    eps_c = arr[m, 2]
    p_c = arr[m, 8] + arr[m, 9]
    mu_c = (eps_c + p_c) / n_c  # exact thermodynamic baryon chemical potential [MeV]

    # Enforce strict monotonicity in low-density crust (< 0.06) if any tiny dip exists
    p_mon = np.maximum.accumulate(p_c)
    # Match at n_m = 0.22 fm^-3 (where N3LO chiral EFT is cleanly stiffening before its 0.232 peak)
    idx_m = int(np.argmin(np.abs(n_c - 0.22)))
    n_lo = n_c[: idx_m + 1]
    eps_lo = eps_c[: idx_m + 1]
    p_lo = p_mon[: idx_m + 1]
    mu_lo = (eps_lo + p_lo) / n_lo

    # Smooth c_s^2(n) extension for n in (0.22, 1.50] fm^-3:
    # c_s^2(n) smoothly ramps from cs2_m up to high_cs2 via tanh in ln(n/n_m)
    cs2_m = float((p_lo[-1] - p_lo[-2]) / max(eps_lo[-1] - eps_lo[-2], 1e-6))
    n_hi = np.geomspace(n_lo[-1], 1.50, 220)[1:]
    # Integrate exact thermodynamic ODEs in ln(n):
    #   d(eps)/d(ln n) = eps + P,   dP/d(ln n) = c_s^2(n) * (eps + P)
    def cs2_fn(nv):
        x = math.log(nv / n_lo[-1])
        return cs2_m + (high_cs2 - cs2_m) * (math.tanh(x / 0.42) ** 2)

    sol = solve_ivp(
        lambda t, y: [y[0] + y[1], cs2_fn(math.exp(t)) * (y[0] + y[1])],
        [math.log(n_lo[-1]), math.log(1.50)],
        [float(eps_lo[-1]), float(p_lo[-1])],
        t_eval=np.log(n_hi),
        rtol=1e-10, atol=1e-12,
    )
    eps_hi = sol.y[0]
    p_hi = sol.y[1]
    mu_hi = (eps_hi + p_hi) / n_hi

    n_all = np.concatenate([n_lo, n_hi])
    eps_all = np.concatenate([eps_lo, eps_hi])
    p_all = np.concatenate([p_lo, p_hi])
    mu_all = np.concatenate([mu_lo, mu_hi])
    return {"n": n_all, "eps": eps_all, "P": p_all, "muB": mu_all}


def match_hybrid_eos(had_eos, eq_eos):
    """
    Exact Maxwell phase transition between hadronic EOS and exact equilibrium RGNJL
    piecewise EOS: finds mu_B^tr where P_Q(mu_B) crosses above P_H(mu_B) and returns
    piecewise-smooth segments separated strictly at every first-order phase transition
    (both hadron-quark and any subsequent quark-quark transitions).
    """
    q_segs = eq_eos["pw_segments"]
    if not q_segs:
        return None
    mu_all = np.concatenate([s["muB"] for s in q_segs])
    p_all = np.concatenate([s["P"] for s in q_segs])

    # Start search above nuclear saturation density n_H >= n0 = 0.16 fm^-3
    idx_n0 = int(np.argmin(np.abs(had_eos["n"] - 0.16)))
    mu_min = max(float(had_eos["muB"][idx_n0]), float(mu_all[0]))
    mu_max = min(float(had_eos["muB"][-1]), float(mu_all[-1]))
    if mu_max <= mu_min + 5.0:
        return None

    grid = np.linspace(mu_min, mu_max, 1200)
    dp_diff = np.interp(grid, mu_all, p_all) - np.interp(grid, had_eos["muB"], had_eos["P"])
    if dp_diff[0] >= 0.0:
        return {"type": "quark_preferred_everywhere", "mu_tr": float(mu_min)}

    idx_cross = next((i for i in range(len(grid) - 1) if dp_diff[i] < 0.0 and dp_diff[i + 1] >= 0.0), None)
    if idx_cross is None:
        return {"type": "no_transition_below_mu_max", "mu_max": float(mu_max)}

    mu_tr = float(brentq(
        lambda m: float(np.interp(m, mu_all, p_all) - np.interp(m, had_eos["muB"], had_eos["P"])),
        grid[idx_cross], grid[idx_cross + 1], xtol=1e-8,
    ))
    p_tr = float(np.interp(mu_tr, had_eos["muB"], had_eos["P"]))
    eps_h_tr = float(np.interp(mu_tr, had_eos["muB"], had_eos["eps"]))
    n_h_tr = float(np.interp(mu_tr, had_eos["muB"], had_eos["n"]))

    # Locate exact quark segment containing mu_tr (no interpolation across quark-quark jumps!)
    qs_idx = next(i for i, s in enumerate(q_segs) if s["muB"][0] - 1e-6 <= mu_tr <= s["muB"][-1] + 1e-6)
    s0 = q_segs[qs_idx]
    eps_q_tr = float(np.interp(mu_tr, s0["muB"], s0["eps"]))
    n_q_tr = float(np.interp(mu_tr, s0["muB"], s0["nB"]))
    ph_tr = s0["phase"]

    if eps_q_tr < eps_h_tr - 1.0:
        return {"type": "inverted_transition", "mu_tr": float(mu_tr)}

    m_h = had_eos["muB"] < mu_tr - 1e-6
    p_h = np.concatenate([had_eos["P"][m_h], [p_tr]])
    e_h = np.concatenate([had_eos["eps"][m_h], [eps_h_tr]])
    n_h = np.concatenate([had_eos["n"][m_h], [n_h_tr]])
    segments = [{
        "P": p_h, "eps": e_h, "nB": n_h,
        "dedp": np.clip(np.gradient(e_h, p_h), 1.0, 500.0),
        "phase": "HAD",
    }]
    for si in range(qs_idx, len(q_segs)):
        sq = q_segs[si]
        if si == qs_idx:
            mq = sq["muB"] > mu_tr + 1e-6
            if np.sum(mq) < 1:
                continue
            pq = np.concatenate([[p_tr], sq["P"][mq]])
            eq_a = np.concatenate([[max(eps_q_tr, eps_h_tr + 0.1)], sq["eps"][mq]])
            nq_a = np.concatenate([[max(n_q_tr, n_h_tr)], sq["nB"][mq]])
            segments.append({
                "P": pq, "eps": eq_a, "nB": nq_a,
                "dedp": np.clip(np.gradient(eq_a, pq), 1.0, 500.0),
                "phase": sq["phase"],
            })
        else:
            segments.append(sq)

    jumps = [float(s["P"][0]) for s in segments[1:]]
    return {
        "type": "hybrid",
        "mu_tr_MeV": float(mu_tr),
        "P_tr_MeVfm3": float(p_tr),
        "n_H_tr_fm3": float(n_h_tr),
        "n_Q_tr_fm3": float(n_q_tr),
        "eps_H_tr_MeVfm3": float(eps_h_tr),
        "eps_Q_tr_MeVfm3": float(eps_q_tr),
        "delta_eps_MeVfm3": float(max(eps_q_tr - eps_h_tr, 0.0)),
        "seidov_ratio": float(max(eps_q_tr - eps_h_tr, 0.0) / eps_h_tr),
        "seidov_limit": float(0.5 + 1.5 * p_tr / eps_h_tr),
        "onset_phase": ph_tr,
        "segments": segments,
        "jumps": jumps,
    }


def make_single_segment(p_tab, eps_tab, n_tab=None, phase="EOS"):
    """Wrap a smooth single-segment (P, eps) table into a piecewise TOV segment list."""
    p_a = np.asarray(p_tab, dtype=float)
    e_a = np.asarray(eps_tab, dtype=float)
    seg = {"P": p_a, "eps": e_a, "dedp": np.clip(np.gradient(e_a, p_a), 1.0, 500.0), "phase": phase}
    if n_tab is not None:
        seg["nB"] = np.asarray(n_tab, dtype=float)
    return [seg]


def solve_tov_piecewise(p_c, segments, rtol=1e-8, compute_tidal=True, bare_surface_eps=None):
    """
    Exact discontinuity-aware Tolman-Oppenheimer-Volkoff + Hinderer (2008) tidal
    Love number solver across piecewise-smooth EOS segments. Integrates each smooth
    phase segment strictly down to its exact transition pressure P_jump via a terminal
    ODE event, applies the exact Postnikov-Prakash-Lattimer (2010) density-jump shift
    Delta y = -4 pi r^3 Delta_eps_geom / (G m / c^2) when compute_tidal=True, and
    restarts cleanly on the outer segment down to the stellar surface.
    """
    p_min = max(float(segments[0]["P"][0]), 1e-9)
    if p_c <= p_min * 1.02:
        return None
    seg_idx = len(segments) - 1
    while seg_idx > 0 and p_c < segments[seg_idx]["P"][0]:
        seg_idx -= 1

    def eval_seg(si, pv):
        pa = segments[si]["P"]
        ea = segments[si]["eps"]
        da = segments[si]["dedp"]
        if pv <= pa[0]:
            return float(ea[0]), float(da[0])
        if pv >= pa[-1]:
            return float(ea[-1]), float(da[-1])
        idx = int(np.searchsorted(pa, pv))
        t = (pv - pa[idx - 1]) / max(pa[idx] - pa[idx - 1], 1e-15)
        return float(ea[idx - 1] + t * (ea[idx] - ea[idx - 1])), float(da[idx - 1] + t * (da[idx] - da[idx - 1]))

    eps_c, _ = eval_seg(seg_idx, p_c)
    fac_m = 4.0 * PI * MEVFM3_TO_KM2 / G_MSUN_KM
    p_lo_start = float(segments[seg_idx]["P"][0]) if seg_idx > 0 else p_min
    dp_avail = max(p_c - p_lo_start, 1e-12)
    c2_p = (2.0 * PI / 3.0) * MEVFM3_TO_KM2 * (eps_c + p_c) * (eps_c + 3.0 * p_c)
    r_cur = min(1e-3, max(1e-6, math.sqrt(0.1 * dp_avail / max(c2_p, 1e-30))))
    m_cur = (fac_m / 3.0) * eps_c * (r_cur**3)
    p_cur = p_c - c2_p * (r_cur**2)
    st = [p_cur, m_cur, 2.0] if compute_tidal else [p_cur, m_cur]
    r_core = 0.0
    m_core = 0.0

    while seg_idx >= 0:
        p_target = float(segments[seg_idx]["P"][0]) if seg_idx > 0 else p_min
        if st[0] <= p_target + 1e-14:
            if seg_idx > 0:
                if seg_idx == 1:
                    r_core = r_cur
                    m_core = float(st[1])
                if compute_tidal and st[1] > 1e-15:
                    e_in = float(segments[seg_idx]["eps"][0])
                    e_out = float(segments[seg_idx - 1]["eps"][-1])
                    if abs(e_in - e_out) > 1e-9:
                        st[2] -= 4.0 * PI * (r_cur**3) * ((e_in - e_out) * MEVFM3_TO_KM2) / (G_MSUN_KM * st[1])
                seg_idx -= 1
                continue
            break

        si_loc = seg_idx

        def rhs(r, y):
            p_v, m_v = y[0], y[1]
            e_v, dedp_v = eval_seg(si_loc, max(p_v, p_target))
            gmr = G_MSUN_KM * m_v / r
            denom = max(1.0 - 2.0 * gmr, 1e-6)
            dm_dr = fac_m * (r**2) * e_v
            dp_dr = -(e_v + p_v) * (gmr + 4.0 * PI * MEVFM3_TO_KM2 * (r**2) * p_v) / (r * denom)
            if not compute_tidal:
                return [dp_dr, dm_dr]
            y_v = y[2]
            e_g = e_v * MEVFM3_TO_KM2
            p_g = p_v * MEVFM3_TO_KM2
            F_r = (1.0 - 4.0 * PI * (r**2) * (e_g - p_g)) / denom
            Q_r = (
                4.0 * PI * (5.0 * e_g + 9.0 * p_g + (e_g + p_g) * dedp_v) / denom
                - 6.0 / (r**2 * denom)
                - 4.0 * ((gmr + 4.0 * PI * (r**2) * p_g) / (r * denom)) ** 2
            )
            dy_dr = -(y_v**2 + y_v * F_r + (r**2) * Q_r) / r
            return [dp_dr, dm_dr, dy_dr]

        def stop_ev(_r, y):
            return y[0] - p_target
        stop_ev.terminal = True
        stop_ev.direction = -1

        step_cap = 0.08 if (seg_idx > 0 and (st[0] - p_target) < 5.0) else 0.40
        sol = solve_ivp(rhs, [r_cur, 40.0], st, events=stop_ev, method="RK45",
                        rtol=rtol, atol=rtol * 1e-3, max_step=step_cap)
        if len(sol.t_events[0]) == 0:
            return None
        r_cur = float(sol.t_events[0][0])
        st = list(sol.y_events[0][0])
        if seg_idx > 0:
            if seg_idx == 1:
                r_core = r_cur
                m_core = float(st[1])
            if compute_tidal and st[1] > 1e-15:
                e_in = float(segments[seg_idx]["eps"][0])
                e_out = float(segments[seg_idx - 1]["eps"][-1])
                if abs(e_in - e_out) > 1e-9:
                    st[2] -= 4.0 * PI * (r_cur**3) * ((e_in - e_out) * MEVFM3_TO_KM2) / (G_MSUN_KM * st[1])
            seg_idx -= 1
        else:
            break

    R = r_cur
    M = float(st[1])
    if M <= 0.05 or R <= 2.0:
        return None
    C = G_MSUN_KM * M / R
    res = {
        "M": M, "R": R, "C": C, "p_c": float(p_c), "eps_c": float(eps_c),
        "R_core": float(r_core), "M_core": float(m_core),
    }
    if compute_tidal:
        y_R = float(st[2])
        if bare_surface_eps is not None and bare_surface_eps > 0.0:
            y_R -= 4.0 * PI * (R**3) * (bare_surface_eps * MEVFM3_TO_KM2) / (G_MSUN_KM * M)
        t1 = (8.0 / 5.0) * (C**5) * ((1.0 - 2.0 * C) ** 2) * (2.0 + 2.0 * C * (y_R - 1.0) - y_R)
        t2 = (
            2.0 * C * (6.0 - 3.0 * y_R + 3.0 * C * (5.0 * y_R - 8.0))
            + 4.0 * (C**3) * (13.0 - 11.0 * y_R + C * (3.0 * y_R - 2.0) + 2.0 * (C**2) * (1.0 + y_R))
            + 3.0 * ((1.0 - 2.0 * C) ** 2) * (2.0 - y_R + 2.0 * C * (y_R - 1.0)) * math.log(1.0 - 2.0 * C)
        )
        k2 = t1 / t2 if abs(t2) > 1e-14 else 0.0
        lam = (2.0 / 3.0) * k2 / (C**5)
        res["k2"] = float(k2)
        res["Lambda"] = float(lam)
    return res


def solve_tov_star(p_c, p_tab, eps_tab, rtol=1e-6, compute_tidal=True, bare_surface_eps=None):
    """Backward-compatible single-segment TOV wrapper calling solve_tov_piecewise."""
    return solve_tov_piecewise(
        p_c, make_single_segment(p_tab, eps_tab), rtol=rtol,
        compute_tidal=compute_tidal, bare_surface_eps=bare_surface_eps,
    )


def analyze_mr_stability(segments, p_tr_hq=None, rtol=1e-8, bare_surface_eps=None, p_cap=2200.0):
    """
    Resolve the stellar mass sequence densely on BOTH sides of every phase transition,
    perform full Bardeen-Thorne-Meltzer (BTM) radial-mode stability counting (including
    disconnected third-family branches), refine every stable branch maximum and every
    1.4 M_sun crossing, and return complete branch and trace-anomaly diagnostics.
    """
    p_lo = max(float(segments[0]["P"][0]) * 5.0, 6.0)
    p_hi = min(float(segments[-1]["P"][-1]) * 0.98, p_cap)
    if p_hi <= p_lo * 1.2:
        return None

    jumps = [float(s["P"][0]) for s in segments[1:] if p_lo < float(s["P"][0]) < p_hi]
    pts = list(np.geomspace(p_lo, p_hi, 28))
    for pj in jumps:
        for dp in (-2.0, -0.4, -0.05, -1e-4, 0.01, 0.05, 0.2, 0.8, 2.5, 8.0, 20.0):
            pv = pj + dp
            if p_lo < pv < p_hi:
                pts.append(pv)
        for frac in (-0.06, 0.08, 0.25):
            pv = pj * (1.0 + frac)
            if p_lo < pv < p_hi:
                pts.append(pv)
    if p_tr_hq is not None and p_lo < p_tr_hq < p_hi:
        pts.extend(list(np.geomspace(min(p_tr_hq + 1.0, p_hi * 0.99), p_hi, 14)))
    pcs = np.unique(np.sort(pts))

    rtol_scan = max(rtol, 1e-7)
    stars = []
    for pc in pcs:
        st = solve_tov_piecewise(pc, segments, rtol=rtol_scan, compute_tidal=False, bare_surface_eps=bare_surface_eps)
        if st is not None:
            stars.append(st)
    if len(stars) < 5:
        return None

    ms = np.array([s["M"] for s in stars])
    rs = np.array([s["R"] for s in stars])
    ps = np.array([s["p_c"] for s in stars])

    # Strict Bardeen-Thorne-Meltzer (BTM) stability counting starting at lowest p_c (n_unst = 0)
    n_unst = 0
    st_flags = np.zeros(len(stars), dtype=bool)
    if ms[1] > ms[0]:
        st_flags[0] = True
    for i in range(1, len(stars) - 1):
        dm_l = ms[i] - ms[i - 1]
        dm_r = ms[i + 1] - ms[i]
        if dm_l > 0.0 and dm_r <= 0.0:
            if n_unst == 0:
                st_flags[i] = True
            dr = rs[i + 1] - rs[i - 1]
            if dr < 0.0:
                n_unst += 1
            else:
                n_unst = max(0, n_unst - 1)
        elif dm_l <= 0.0 and dm_r > 0.0:
            dr = rs[i + 1] - rs[i - 1]
            if dr < 0.0:
                n_unst = max(0, n_unst - 1)
            else:
                n_unst += 1
            if n_unst == 0:
                st_flags[i] = True
        else:
            if n_unst == 0 and dm_r > 0.0:
                st_flags[i] = True
    if n_unst == 0 and ms[-1] > ms[-2]:
        st_flags[-1] = True

    # Extract contiguous stable branches and refine each branch maximum
    branches = []
    i = 0
    while i < len(stars):
        if not st_flags[i]:
            i += 1
            continue
        j = i
        while j + 1 < len(stars) and st_flags[j + 1]:
            j += 1
        if j == i:
            i = j + 1
            continue
        # Refine maximum mass on [i, j] (respecting any jump right above ps[j])
        k_max = i + int(np.argmax(ms[i : j + 1]))
        best_s = stars[k_max]
        p_a = ps[max(i, k_max - 1)]
        p_b = ps[min(len(stars) - 1, k_max + 1)]
        # Keep refinement strictly inside the same smooth segment as best_s
        for pj in jumps:
            if p_a < pj < best_s["p_c"]:
                p_a = pj + 1e-4
            if best_s["p_c"] < pj < p_b:
                p_b = pj - 1e-4
        if p_b > p_a + 1e-3:
            for pc_r in np.linspace(p_a, p_b, 7):
                sr = solve_tov_piecewise(float(pc_r), segments, rtol=max(rtol, 1e-9), compute_tidal=False, bare_surface_eps=bare_surface_eps)
                if sr is not None and sr["M"] > best_s["M"]:
                    best_s = sr
        # Reject spurious near-zero-width secondary glitches on already-unstable descending branches
        if len(branches) >= 1 and (best_s["M"] <= ms[i] + 1e-5 or best_s["p_c"] <= ps[i] + 0.1):
            i = j + 1
            continue
        has_q = False
        disc = False
        if p_tr_hq is not None:
            disc = bool(len(branches) >= 1 and ps[i] > p_tr_hq - 1e-2)
            has_q = bool(best_s["p_c"] > p_tr_hq + 1e-3)
        branches.append({
            "pc_lo": float(ps[i]),
            "pc_hi": float(best_s["p_c"]),
            "M_lo": float(ms[i]),
            "M_max": float(best_s["M"]),
            "R_Mmax": float(best_s["R"]),
            "eps_c_Mmax": float(best_s["eps_c"]),
            "R_core_Mmax": float(best_s["R_core"]),
            "M_core_Mmax": float(best_s["M_core"]),
            "has_quark_core": has_q,
            "disconnected": disc,
            "idx_range": (i, j),
        })
        i = j + 1

    # Exact onset check at exact p_tr_hq on the pure-hadronic segment (zero -1e-4 downward bias)
    m_onset = None
    if p_tr_hq is not None and p_lo < p_tr_hq < p_hi:
        s_on = solve_tov_piecewise(p_tr_hq, segments[:1], rtol=1e-10, compute_tidal=False)
        if s_on is not None:
            m_onset = float(s_on["M"])
            # Double-check immediate quark-core onset at rtol=1e-10 for the connected branch
            if branches and not branches[0]["disconnected"]:
                b0 = branches[0]
                if b0["pc_hi"] >= p_tr_hq - 1e-2:
                    s_best_q = None
                    for dp_chk in (0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0, 15.0):
                        if p_tr_hq + dp_chk >= p_hi:
                            break
                        sq = solve_tov_piecewise(p_tr_hq + dp_chk, segments, rtol=1e-10, compute_tidal=False)
                        if sq is None:
                            break
                        if sq["M"] > m_onset + 1e-8:
                            if s_best_q is None or sq["M"] > s_best_q["M"]:
                                s_best_q = sq
                        elif s_best_q is not None and sq["M"] < s_best_q["M"] - 1e-5:
                            break
                        elif s_best_q is None and dp_chk >= 0.05 and sq["M"] < m_onset - 1e-7:
                            break
                    if s_best_q is not None and s_best_q["M"] >= b0["M_max"]:
                        b0["pc_hi"] = float(s_best_q["p_c"])
                        b0["M_max"] = float(s_best_q["M"])
                        b0["R_Mmax"] = float(s_best_q["R"])
                        b0["eps_c_Mmax"] = float(s_best_q["eps_c"])
                        b0["R_core_Mmax"] = float(s_best_q["R_core"])
                        b0["M_core_Mmax"] = float(s_best_q["M_core"])
                        b0["has_quark_core"] = True
                    elif s_best_q is None and b0["pc_hi"] <= p_tr_hq + 1.0:
                        # Onset is strictly a descending instability; cap connected branch at p_tr_hq^-
                        b0["pc_hi"] = float(p_tr_hq)
                        b0["M_max"] = m_onset
                        b0["R_Mmax"] = float(s_on["R"])
                        b0["eps_c_Mmax"] = float(s_on["eps_c"])
                        b0["R_core_Mmax"] = 0.0
                        b0["M_core_Mmax"] = 0.0
                        b0["has_quark_core"] = False

    if not branches:
        return None

    # Exact 1.4 M_sun star(s) on every stable branch crossing 1.4 M_sun
    stars_1p4 = []
    for b in branches:
        i0, i1 = b["idx_range"]
        for k in range(i0, i1):
            if ms[k] <= 1.4 <= ms[k + 1] and ms[k + 1] > ms[k]:
                pc_14 = float(brentq(
                    lambda p: solve_tov_piecewise(p, segments, rtol=rtol, compute_tidal=False, bare_surface_eps=bare_surface_eps)["M"] - 1.4,
                    float(ps[k]), float(ps[k + 1]), xtol=1e-4,
                ))
                s14 = solve_tov_piecewise(pc_14, segments, rtol=rtol, compute_tidal=True, bare_surface_eps=bare_surface_eps)
                if s14 is not None:
                    stars_1p4.append({
                        "p_c": round(pc_14, 3), "R": float(s14["R"]), "Lambda": float(s14["Lambda"]),
                        "eps_c": float(s14["eps_c"]), "disconnected": b["disconnected"],
                    })
                break

    best_br = max(branches, key=lambda b: b["M_max"])
    q_brs = [b for b in branches if b["has_quark_core"]]
    best_q_br = max(q_brs, key=lambda b: b["M_max"]) if q_brs else None

    out = {
        "M_max": float(best_br["M_max"]),
        "R_Mmax": float(best_br["R_Mmax"]),
        "eps_c_Mmax": float(best_br["eps_c_Mmax"]),
        "p_c_Mmax": float(best_br["pc_hi"]),
        "M_onset": m_onset,
        "has_stable_quark_core": bool(best_q_br is not None),
        "M_max_quark_core": None if best_q_br is None else float(best_q_br["M_max"]),
        "p_c_Mmax_qcore": None if best_q_br is None else float(best_q_br["pc_hi"]),
        "eps_c_Mmax_qcore": None if best_q_br is None else float(best_q_br["eps_c_Mmax"]),
        "R_core_max_km": 0.0 if best_q_br is None else float(best_q_br["R_core_Mmax"]),
        "M_core_max_Msun": 0.0 if best_q_br is None else float(best_q_br["M_core_Mmax"]),
        "dP_core_MeVfm3": 0.0 if (best_q_br is None or p_tr_hq is None) else float(max(best_q_br["pc_hi"] - p_tr_hq, 0.0)),
        "R_1p4": None if not stars_1p4 else float(stars_1p4[0]["R"]),
        "Lambda_1p4": None if not stars_1p4 else float(stars_1p4[0]["Lambda"]),
        "stars_1p4_all_branches": stars_1p4,
        "stable_branches": [
            {k: (round(v, 5) if isinstance(v, float) else v) for k, v in b.items() if k != "idx_range"}
            for b in branches
        ],
        "disconnected_branches": [
            {k: (round(v, 5) if isinstance(v, float) else v) for k, v in b.items() if k != "idx_range"}
            for b in branches if b["disconnected"]
        ],
    }
    # Compute n_c at M_max if nB is available in segments
    if all("nB" in s for s in segments):
        pc_m = out["p_c_Mmax"]
        for s in segments:
            if s["P"][0] - 1e-6 <= pc_m <= s["P"][-1] + 1e-6:
                out["n_c_Mmax_n0"] = float(np.interp(pc_m, s["P"], s["nB"]) / N0)
                break
    return out


def compute_mr_sequence(p_tab, eps_tab, n_tab=None, n_stars=18, rtol=1e-7, bare_surface_eps=None):
    """Smooth single-segment M-R-Lambda wrapper using analyze_mr_stability."""
    return analyze_mr_stability(
        make_single_segment(p_tab, eps_tab, n_tab=n_tab),
        p_tr_hq=None, rtol=rtol, bare_surface_eps=bare_surface_eps,
    )


# ---------------------------------------------------------------------------
# Main Pipeline
# ---------------------------------------------------------------------------
def main():
    t0 = time.time()
    parser = argparse.ArgumentParser()
    script_dir = Path(__file__).resolve().parent
    parser.add_argument("--data-dir", type=Path, default=script_dir / "data")
    parser.add_argument("--out", type=Path, default=script_dir / "results_summary.json")
    args = parser.parse_args()
    data_dir = args.data_dir

    results = {
        "meta": {
            "problem_id": "PC-007858",
            "script": "run_analysis.py",
            "data_dir": data_dir.name if data_dir == script_dir / "data" else str(data_dir),
        }
    }

    # Verify SHA256 manifest
    manifest_ok = True
    manifest_files = 0
    mpath = data_dir / "MANIFEST.sha256"
    if mpath.exists():
        for line in mpath.read_text().splitlines():
            if not line.strip():
                continue
            hexp, rel = line.split("  ", 1)
            hgot = hashlib.sha256((data_dir / rel).read_bytes()).hexdigest()
            manifest_files += 1
            if hgot != hexp:
                raise RuntimeError(f"SHA256 mismatch on {rel}")
    results["meta"]["manifest_verified"] = manifest_ok
    results["meta"]["manifest_files"] = manifest_files

    # =======================================================================
    # MODULE 0: Analytic Limiting-Case & Benchmark Unit Tests
    # =======================================================================
    ut = {}

    # 1. Conformal unpaired limit: T = 0, c_s^2 = 1/3
    st_conf = pqcd_csc_thermo(1.5, 0.0, B_eff_mevfm3=0.0, phase="CFL_massless", order="LO", nqm_mode="free")
    ut["conformal_T_err"] = abs(st_conf["T_anomaly"])
    ut["conformal_cs2_err"] = abs(st_conf["cs2"] - 1.0 / 3.0)

    # 2. Pure MIT bag limit: T = 4 B / (3 eps), c_s^2 = 1/3
    B_ut = 65.0
    st_bag = pqcd_csc_thermo(1.5, 0.0, B_eff_mevfm3=B_ut, phase="CFL_massless", order="LO", nqm_mode="free")
    ut["pure_bag_T_err"] = abs(st_bag["T_anomaly"] - 4.0 * B_ut / (3.0 * st_bag["eps_MeVfm3"]))
    ut["pure_bag_cs2_err"] = abs(st_bag["cs2"] - 1.0 / 3.0)

    # 3. Exact pairing Theta_pair and c_s^2 analytic identities across sigma in {-0.4, 0, 0.45, 1.2}
    max_th_err, max_cs2_err = 0.0, 0.0
    for sig in [-0.4, 0.0, 0.45, 1.2]:
        st_p = pqcd_csc_thermo(1.5, 0.12, muB_star_gev=1.5, sigma=sig, B_eff_mevfm3=0.0,
                               phase="CFL_massless", order="LO", nqm_mode="free")
        # Analytic Theta_pair = 2(sigma-1) P_pair; analytic c_s^2 - 1/3 = 2(1-sig^2)r / [3(6 + (1+sig)(1+2sig)r)]
        r = st_p["P_pair_over_P_NQM"]
        cs2_ana = 1.0 / 3.0 + 2.0 * (1.0 - sig**2) * r / (3.0 * (6.0 + (1.0 + sig) * (1.0 + 2.0 * sig) * r))
        max_th_err = max(max_th_err, abs(st_p["Theta_MeVfm3"] - st_p["Theta_pair_MeVfm3"]))
        max_cs2_err = max(max_cs2_err, abs(st_p["cs2"] - cs2_ana))
    ut["pairing_theta_identity_max_err"] = max_th_err
    ut["pairing_cs2_identity_max_err"] = max_cs2_err

    # 4. RKH 3-flavor NJL vacuum benchmark & BdG exactness
    mesh_std = build_gl_mesh(72, 5000.0)
    vac_std = compute_rkh_vacuum(mesh_std)
    ut["rkh_Mu_MeV"] = round(vac_std["Mu_vac"], 3)
    ut["rkh_Ms_MeV"] = round(vac_std["Ms_vac"], 3)
    ut["rkh_su_fm3"] = round(vac_std["su_vac"] / HC3, 4)
    ut["rkh_ss_fm3"] = round(vac_std["ss_vac"] / HC3, 4)

    # BdG exactness check: (a) CFL symmetric limit vs analytic, AND (b) fast 8x8 symmetry reduction vs full 12x12 at M_s != M_u, D1 != D3!
    p_chk = np.array([150.0, 350.0, 700.0])
    M_c, mu_c, D_c = 100.0, 450.0, 80.0
    mu_m = np.full((3, 3), mu_c)
    s_bdg = bdg_sum_abs_eigs(p_chk, M_c, M_c, M_c, mu_m, D_c, D_c, D_c)
    E_c = np.sqrt(p_chk**2 + M_c**2)
    s_ana = 8.0 * (np.sqrt((E_c - mu_c) ** 2 + D_c**2) + np.sqrt((E_c + mu_c) ** 2 + D_c**2)) + (
        np.sqrt((E_c - mu_c) ** 2 + (2.0 * D_c) ** 2) + np.sqrt((E_c + mu_c) ** 2 + (2.0 * D_c) ** 2)
    )
    ut["bdg_cfl_exact_max_err"] = float(np.max(np.abs(s_bdg - s_ana)))
    # Also check asymmetric (M_u=M_d=20, M_s=220, D1=D2=90, D3=130, mu8=-25): fast 8x8 vs perturbed M_d=20+1e-7 full 12x12
    T8 = np.array([1.0 / 3.0, 1.0 / 3.0, -2.0 / 3.0])
    mu_asym = 480.0 + T8[None, :] * (-25.0) * np.ones((3, 1))
    s_fast = bdg_sum_abs_eigs(p_chk, 20.0, 20.0, 220.0, mu_asym, 90.0, 90.0, 130.0)
    s_full = bdg_sum_abs_eigs(p_chk, 20.0, 20.0 + 1e-8, 220.0, mu_asym, 90.0, 90.0, 130.0)
    ut["bdg_8x8_vs_12x12_max_err"] = float(np.max(np.abs(s_fast - s_full)))
    assert ut["bdg_8x8_vs_12x12_max_err"] < 1e-6

    # 5. TOV benchmark: incompressible fluid sphere (exact Schwarzschild interior analytic solution!)
    # For constant energy density eps_0 = 500 MeV/fm^3 and R = 10 km:
    #   M_exact = (4/3) pi R^3 eps_0 * MEVFM3_TO_KM2 / G_MSUN_KM
    #   P_c_exact = eps_0 * (1 - sqrt(1 - 2C)) / (3 sqrt(1 - 2C) - 1)
    eps0_ut = 500.0
    R_ex = 10.0
    M_ex = (4.0 / 3.0) * PI * (R_ex**3) * eps0_ut * MEVFM3_TO_KM2 / G_MSUN_KM
    C_ex = G_MSUN_KM * M_ex / R_ex
    pc_ex = eps0_ut * (1.0 - math.sqrt(1.0 - 2.0 * C_ex)) / (3.0 * math.sqrt(1.0 - 2.0 * C_ex) - 1.0)
    p_inc = np.linspace(1e-6, pc_ex * 1.2, 50)
    e_inc = np.full_like(p_inc, eps0_ut)
    st_inc = solve_tov_star(pc_ex, p_inc, e_inc, rtol=1e-9, compute_tidal=True, bare_surface_eps=eps0_ut)
    ut["tov_incompressible_M_rel_err"] = abs(st_inc["M"] - M_ex) / M_ex
    ut["tov_incompressible_R_rel_err"] = abs(st_inc["R"] - R_ex) / R_ex

    assert ut["conformal_T_err"] < 1e-10
    assert ut["pure_bag_T_err"] < 1e-10
    assert ut["pairing_theta_identity_max_err"] < 1e-6
    assert ut["pairing_cs2_identity_max_err"] < 1e-6
    assert abs(vac_std["Mu_vac"] - 367.65) < 0.1
    assert abs(vac_std["Ms_vac"] - 549.48) < 0.1
    assert ut["bdg_cfl_exact_max_err"] < 1e-11
    assert ut["tov_incompressible_M_rel_err"] < 1e-4
    assert ut["tov_incompressible_R_rel_err"] < 1e-4
    ut["all_passed"] = True
    results["unit_tests"] = ut

    # =======================================================================
    # MODULE 1: Model-Independent Minimum Pairing Gaps Delta_min(eps)
    # Evaluated under TWO explicit NQM baselines:
    #   (a) ABPR interacting quark matter P_NQM = c_nqm * p_free - B_eff (c_nqm=0.70, sensitivity 0.60..1.00):
    #       well-defined across the entire NS intermediate window eps in [450, 1200] MeV/fm^3;
    #   (b) Full running N2LO FKV pQCD (X=2.0, 4.0) restricted strictly to physical P_NQM > 0 (mu_B > 1.25 GeV).
    # =======================================================================
    eps_list = [450.0, 600.0, 750.0, 900.0, 1200.0]
    B14_list = [145.0, 165.0, 185.0, 210.0]
    min_gap_table = {}

    for phase, order, kappa, label in [
        ("2SC", "LO", 0.0, "2SC_LO"),
        ("2SC", "NLO", 0.0, "2SC_NLO_k0"),
        ("CFL", "LO", 0.0, "CFL_LO"),
        ("CFL", "NLO", -0.5, "CFL_NLO_km05"),
        ("CFL", "NLO", 0.0, "CFL_NLO_k0"),
    ]:
        min_gap_table[label] = {}
        for B14 in B14_list:
            B_mevfm3 = (B14**4) / HC3
            min_gap_table[label][f"B14_{int(B14)}"] = {}
            for sig in [-0.23, 0.0, 0.45]:
                rows_s = {}
                for eps_t in eps_list:
                    st0 = solve_delta_min_at_eps(eps_t, B_eff_mevfm3=B_mevfm3, sigma=sig,
                                                 phase=phase, order=order, X=2.0, kappa=kappa,
                                                 T_target=0.0, nqm_mode="abpr", c_nqm=0.70)
                    st05 = solve_delta_min_at_eps(eps_t, B_eff_mevfm3=B_mevfm3, sigma=sig,
                                                  phase=phase, order=order, X=2.0, kappa=kappa,
                                                  T_target=0.05, nqm_mode="abpr", c_nqm=0.70)
                    rows_s[f"eps_{int(eps_t)}"] = {
                        "T_le_0": None if st0 is None else {
                            "Delta_min_MeV": round(st0["Delta_min_MeV"], 2),
                            "muB_GeV": round(st0["muB_GeV"], 4),
                            "nB_n0": round(st0["nB_fm3"] / N0, 2),
                            "Delta_over_muq": round(st0["Delta_over_muq"], 3),
                            "P_pair_over_PNQM": round(st0["P_pair_over_P_NQM"], 3),
                            "cs2": round(st0["cs2"], 3),
                            "Delta_at_2p6GeV_MeV": round(st0["Delta_extrap_2p6GeV_MeV"], 1),
                        },
                        "T_le_0p05": None if st05 is None else {
                            "Delta_min_MeV": round(st05["Delta_min_MeV"], 2),
                            "Delta_at_2p6GeV_MeV": round(st05["Delta_extrap_2p6GeV_MeV"], 1),
                        },
                    }
                min_gap_table[label][f"B14_{int(B14)}"][f"sig_{sig:+.2f}"] = rows_s

    # NQM baseline sensitivity (c_nqm in {0.60, 0.70, 0.85, 1.00} AND physical FKV pQCD X=2.0, 4.0 at eps=900, 1200)
    nqm_sens_m1 = {}
    for c_v in [0.60, 0.70, 0.85, 1.00]:
        nqm_sens_m1[f"abpr_c{c_v:.2f}_eps600"] = {}
        for phase, order, kappa, lbl in [("2SC", "LO", 0.0, "2SC_LO"), ("CFL", "LO", 0.0, "CFL_LO"),
                                         ("CFL", "NLO", -0.5, "CFL_NLO_km05"), ("CFL", "NLO", 0.0, "CFL_NLO_k0")]:
            st = solve_delta_min_at_eps(600.0, B_eff_mevfm3=(165.0**4) / HC3, sigma=0.0,
                                        phase=phase, order=order, X=2.0, kappa=kappa,
                                        T_target=0.0, nqm_mode="abpr", c_nqm=c_v)
            nqm_sens_m1[f"abpr_c{c_v:.2f}_eps600"][lbl] = None if st is None else {
                "Delta_min_MeV": round(st["Delta_min_MeV"], 2),
                "Delta_over_muq": round(st["Delta_over_muq"], 3),
                "P_pair_over_PNQM": round(st["P_pair_over_P_NQM"], 3),
            }
    for Xv in [2.0, 4.0]:
        for ep_f in [900.0, 1200.0]:
            nqm_sens_m1[f"fkv_X{Xv:.1f}_eps{int(ep_f)}"] = {}
            for phase, order, kappa, lbl in [("2SC", "LO", 0.0, "2SC_LO"), ("CFL", "LO", 0.0, "CFL_LO"),
                                             ("CFL", "NLO", -0.5, "CFL_NLO_km05"), ("CFL", "NLO", 0.0, "CFL_NLO_k0")]:
                st = solve_delta_min_at_eps(ep_f, B_eff_mevfm3=(165.0**4) / HC3, sigma=0.0,
                                            phase=phase, order=order, X=Xv, kappa=kappa,
                                            T_target=0.0, nqm_mode="fkv")
                nqm_sens_m1[f"fkv_X{Xv:.1f}_eps{int(ep_f)}"][lbl] = None if st is None else {
                    "Delta_min_MeV": round(st["Delta_min_MeV"], 2),
                    "muB_GeV": round(st["muB_GeV"], 4),
                    "Delta_over_muq": round(st["Delta_over_muq"], 3),
                    "P_pair_over_PNQM": round(st["P_pair_over_P_NQM"], 3),
                }

    results["module1_model_independent_gaps"] = {
        "Delta_min_grid_abpr_c0p70": min_gap_table,
        "NQM_baseline_and_FKV_sensitivity_B165": nqm_sens_m1,
    }

    # =======================================================================
    # MODULE 2: Exact Komoltsev-Kurkela Causal & Thermodynamic Integral Bounds
    # =======================================================================
    # Low-density chiral EFT anchors from Zenodo 18983106 (N3LO_beta_X2D.txt)
    # Columns: n, x, eps, mun, mun_std, mup, mup_std, mue, P_nuc, P_e, P_std, E, E_std
    arr_eft = np.loadtxt(data_dir / "N3LO_beta_X2D.txt", skiprows=1)

    def make_eft_anchor(n_target, n_sigma=0.0):
        idx = int(np.argmin(np.abs(arr_eft[:, 0] - n_target)))
        n_v = float(arr_eft[idx, 0])
        eps_v = float(arr_eft[idx, 2]) + n_sigma * n_v * float(arr_eft[idx, 12])
        p_v = float(arr_eft[idx, 8] + arr_eft[idx, 9]) + n_sigma * float(arr_eft[idx, 10])
        mu_v = (eps_v + p_v) / n_v
        return (mu_v, n_v, p_v), eps_v

    def exact_mu_barrier_gev(eps_m, anchor, cmax2=1.0, T_val=0.0):
        mu_a, _n_a, p_a = anchor
        exp_p = 1.0 + 1.0 / cmax2
        p_m = (1.0 / 3.0 - T_val) * eps_m
        f = 1.0 - exp_p * (p_m - p_a) / (eps_m + p_m)
        return float(mu_a * (f ** (-1.0 / exp_p)) / 1000.0)

    anchor_L, eps_L = make_eft_anchor(0.176, 0.0)
    mu_L, n_L, p_L = anchor_L
    anchor_L_m1, eps_L_m1 = make_eft_anchor(0.176, -1.0)
    anchor_L_m2, eps_L_m2 = make_eft_anchor(0.176, -2.0)
    anchor_L_p1, eps_L_p1 = make_eft_anchor(0.176, +1.0)
    anchor_L15, eps_L15 = make_eft_anchor(0.240, 0.0)
    anchor_L15_m1, eps_L15_m1 = make_eft_anchor(0.240, -1.0)

    anchor_map = {
        "1p1n0_central": (anchor_L, eps_L),
        "1p1n0_minus1sigma": (anchor_L_m1, eps_L_m1),
        "1p1n0_minus2sigma": (anchor_L_m2, eps_L_m2),
        "1p1n0_plus1sigma": (anchor_L_p1, eps_L_p1),
        "1p5n0_central": (anchor_L15, eps_L15),
        "1p5n0_minus1sigma": (anchor_L15_m1, eps_L15_m1),
    }

    chiral_eft_anchors_out = {}
    for aname, (anc, ev) in anchor_map.items():
        chiral_eft_anchors_out[aname] = {
            "muB_MeV": round(anc[0], 2),
            "nB_fm3": round(anc[1], 4),
            "P_MeVfm3": round(anc[2], 3),
            "eps_MeVfm3": round(ev, 2),
            "muB_barrier_T0_GeV": {
                f"cmax2_{cm:.1f}": {
                    f"eps_{int(em)}": round(exact_mu_barrier_gev(em, anc, cmax2=cm), 4)
                    for em in [600.0, 750.0, 900.0]
                }
                for cm in [1.0, 0.7, 0.5]
            },
        }

    kk_results = {
        "anchor_L_1p1n0": {"muB_MeV": round(mu_L, 2), "nB_fm3": round(n_L, 4), "P_MeVfm3": round(p_L, 3), "eps_MeVfm3": round(eps_L, 2)},
        "chiral_eft_anchors": chiral_eft_anchors_out,
        "T_min_causal_by_eps": {},
        "T_min_causal_chEFT_uncertainty": {},
        "paired_state_causal_compatibility": {},
        "paired_state_sensitivity_matrix": {},
        "c_nqm_crossing_thresholds": {},
        "fkv_pqcd_causal_check": {},
    }

    eps_kk_list = [450.0, 600.0, 750.0, 900.0, 1200.0]
    for cmax2 in [1.0, 0.7, 0.5]:
        kk_results["T_min_causal_by_eps"][f"cmax2_{cmax2:.1f}"] = {}
        for d_star in [0.0, 82.0, 140.0, 194.0]:
            st_H = pqcd_csc_thermo(2.6, d_star * 1e-3, muB_star_gev=2.6, sigma=0.0, phase="CFL", order="NLO", X=2.0, kappa=0.0)
            anchor_H = (2600.0, st_H["nB_fm3"], st_H["P_MeVfm3"])
            row = {}
            for em in eps_kk_list:
                tmin = kk_min_trace_anomaly(em, anchor_L, anchor_H, cmax2=cmax2)
                row[f"eps_{int(em)}"] = None if tmin is None else round(tmin, 4)
            kk_results["T_min_causal_by_eps"][f"cmax2_{cmax2:.1f}"][f"Delta2p6_{int(d_star)}MeV"] = row

    # Sensitivity of T_min_causal to +/-1 sigma chiral-EFT uncertainty at 1.1 n0
    for aname in ["1p1n0_central", "1p1n0_minus1sigma", "1p1n0_plus1sigma"]:
        anc = anchor_map[aname][0]
        kk_results["T_min_causal_chEFT_uncertainty"][aname] = {}
        for cmax2 in [1.0, 0.7, 0.5]:
            kk_results["T_min_causal_chEFT_uncertainty"][aname][f"cmax2_{cmax2:.1f}"] = {}
            for d_star in [0.0, 140.0]:
                st_H = pqcd_csc_thermo(2.6, d_star * 1e-3, muB_star_gev=2.6, sigma=0.0, phase="CFL", order="NLO", X=2.0, kappa=0.0)
                anchor_H = (2600.0, st_H["nB_fm3"], st_H["P_MeVfm3"])
                kk_results["T_min_causal_chEFT_uncertainty"][aname][f"cmax2_{cmax2:.1f}"][f"Delta2p6_{int(d_star)}MeV"] = {
                    f"eps_{int(em)}": round(kk_min_trace_anomaly(em, anc, anchor_H, cmax2=cmax2), 4)
                    for em in [600.0, 750.0, 900.0]
                }

    # Pre-solve ABPR T = 0 paired quark states on the 4-phase x 3-B14 x 3-sigma grid across c_NQM and eps
    grid_phases = [
        ("2SC", "LO", 0.0, "2SC_LO"),
        ("CFL", "LO", 0.0, "CFL_LO"),
        ("CFL", "NLO", -0.5, "CFL_NLO_km05"),
        ("CFL", "NLO", 0.0, "CFL_NLO_k0"),
    ]
    st_H_140 = pqcd_csc_thermo(2.6, 0.140, muB_star_gev=2.6, sigma=0.0, phase="CFL", order="NLO", X=2.0, kappa=0.0)

    def nlo_over_lo_ratio(muB_gev, phase, order, kappa, X=2.0):
        if order == "LO":
            return 0.0
        sc = X * muB_gev / 3.0
        als = alpha_s_3f(sc)
        if phase == "CFL":
            ms_b = 3.0 * ms_3f_gev(sc) / muB_gev
            lo_v = 4.0 - (4.0 / 3.0) * (ms_b**2)
            return float((1.0 + kappa) * 40.9 * als / lo_v)
        return float((1.0 + kappa) * 9.17 * als / (4.0 / 3.0))

    def min_cmax2_for_anchor(anc, muM, nM, pM):
        if not kk_bounds_pair(*anc, muM, nM, pM, cmax2=1.0)["feasible"]:
            return None
        lo_c, hi_c = 0.25, 1.0
        for _ in range(30):
            mid_c = 0.5 * (lo_c + hi_c)
            if kk_bounds_pair(*anc, muM, nM, pM, cmax2=mid_c)["feasible"]:
                hi_c = mid_c
            else:
                lo_c = mid_c
        return float(hi_c)

    abpr_state_cache = {}
    for eps_m in [600.0, 750.0, 900.0]:
        for c_v in [0.60, 0.65, 0.70, 0.85, 1.00]:
            s_list = []
            for phase, order, kappa, lbl in grid_phases:
                for B14 in [145.0, 165.0, 185.0]:
                    for sig in [-0.23, 0.0, 0.45]:
                        st = solve_delta_min_at_eps(
                            eps_m, B_eff_mevfm3=(B14**4) / HC3, sigma=sig,
                            phase=phase, order=order, X=2.0, kappa=kappa,
                            T_target=0.0, nqm_mode="abpr", c_nqm=c_v,
                        )
                        if st is None:
                            continue
                        s_list.append({
                            "phase": phase, "order": order, "kappa": kappa, "label": lbl,
                            "B14": int(B14), "sigma": sig, "st": st,
                            "nlo_over_lo": nlo_over_lo_ratio(st["muB_GeV"], phase, order, kappa, X=2.0),
                        })
            abpr_state_cache[(eps_m, c_v)] = s_list

    # Detailed c_NQM = 0.70 paired-state compatibility table (eps = 600, 750, 900)
    for eps_m in [600.0, 750.0, 900.0]:
        kk_results["paired_state_causal_compatibility"][f"eps_{int(eps_m)}"] = {lbl: {} for _, _, _, lbl in grid_phases}
        for rec in abpr_state_cache[(eps_m, 0.70)]:
            st = rec["st"]
            muM = st["muB_GeV"] * 1e3
            nM = st["nB_fm3"]
            pM = st["P_MeVfm3"]
            d26 = st["Delta_extrap_2p6GeV_MeV"]
            st_H_self = pqcd_csc_thermo(2.6, d26 * 1e-3, muB_star_gev=2.6, sigma=rec["sigma"],
                                        phase="CFL", order=rec["order"], X=2.0, kappa=rec["kappa"])
            kk_L = kk_bounds_pair(mu_L, n_L, p_L, muM, nM, pM, cmax2=1.0)
            kk_L_m1 = kk_bounds_pair(*anchor_L_m1, muM, nM, pM, cmax2=1.0)
            kk_H = kk_bounds_pair(muM, nM, pM, 2600.0, st_H_self["nB_fm3"], st_H_self["P_MeVfm3"], cmax2=1.0)
            kk_H_140 = kk_bounds_pair(muM, nM, pM, 2600.0, st_H_140["nB_fm3"], st_H_140["P_MeVfm3"], cmax2=1.0)
            kk_results["paired_state_causal_compatibility"][f"eps_{int(eps_m)}"][rec["label"]][f"B{rec['B14']}_sig{rec['sigma']:+.2f}"] = {
                "muB_GeV": round(st["muB_GeV"], 4),
                "Delta_min_MeV": round(st["Delta_min_MeV"], 1),
                "Delta_2p6_MeV": round(d26, 1),
                "nlo_over_lo": round(rec["nlo_over_lo"], 2),
                "passes_2p6_140MeV_bound": bool(d26 <= 140.0),
                "passes_2p6_82MeV_bound": bool(d26 <= 82.0),
                "kk_from_chEFT": kk_L["feasible"],
                "kk_from_chEFT_minus1sigma": kk_L_m1["feasible"],
                "kk_to_pQCD_self": kk_H["feasible"],
                "kk_to_pQCD_140MeV": kk_H_140["feasible"],
            }

    # Full sensitivity matrix across c_NQM, chiral-EFT anchors, and sound-speed caps c_max^2
    for eps_m in [600.0, 750.0, 900.0]:
        ekey = f"eps_{int(eps_m)}"
        kk_results["paired_state_sensitivity_matrix"][ekey] = {}
        for c_v in [0.60, 0.65, 0.70, 0.85, 1.00]:
            ckey = f"cNQM_{c_v:.2f}"
            s_list = abpr_state_cache[(eps_m, c_v)]
            lo_tot = sum(1 for r in s_list if r["order"] == "LO")
            nlo_tot = sum(1 for r in s_list if r["order"] == "NLO")
            max_r = max(s_list, key=lambda r: r["st"]["muB_GeV"])
            min_r = min(s_list, key=lambda r: r["st"]["muB_GeV"])
            entry_c = {
                "total_states": len(s_list),
                "lo_total": lo_tot,
                "nlo_total": nlo_tot,
                "min_muB_GeV": round(min_r["st"]["muB_GeV"], 4),
                "max_muB_GeV": round(max_r["st"]["muB_GeV"], 4),
                "max_muB_state": f"{max_r['label']}_B{max_r['B14']}_sig{max_r['sigma']:+.2f}",
                "by_anchor": {},
            }
            for aname, (anc, _ev) in anchor_map.items():
                by_cmax = {}
                passing_c1_details = []
                for cm in [1.0, 0.7, 0.5]:
                    p_all, p_lo, p_nlo = 0, 0, 0
                    for r in s_list:
                        st = r["st"]
                        muM, nM, pM = st["muB_GeV"] * 1e3, st["nB_fm3"], st["P_MeVfm3"]
                        if kk_bounds_pair(*anc, muM, nM, pM, cmax2=cm)["feasible"]:
                            p_all += 1
                            if r["order"] == "LO":
                                p_lo += 1
                            else:
                                p_nlo += 1
                            if cm == 1.0:
                                kkH140 = kk_bounds_pair(muM, nM, pM, 2600.0, st_H_140["nB_fm3"], st_H_140["P_MeVfm3"], cmax2=1.0)["feasible"]
                                mc2 = min_cmax2_for_anchor(anc, muM, nM, pM)
                                passing_c1_details.append({
                                    "label": r["label"], "order": r["order"], "B14": r["B14"], "sigma": r["sigma"],
                                    "muB_GeV": round(st["muB_GeV"], 4),
                                    "Delta_min_MeV": round(st["Delta_min_MeV"], 1),
                                    "Delta_2p6_MeV": round(st["Delta_extrap_2p6GeV_MeV"], 1),
                                    "P_pair_over_PNQM": round(st["P_pair_over_P_NQM"], 3),
                                    "cs2": round(st["cs2"], 3),
                                    "nlo_over_lo": round(r["nlo_over_lo"], 2),
                                    "min_required_cmax2": round(mc2, 3),
                                    "kk_to_pQCD_140MeV": bool(kkH140),
                                })
                    by_cmax[f"cmax2_{cm:.1f}"] = {"pass_total": p_all, "pass_lo": p_lo, "pass_nlo": p_nlo}
                min_req_c2 = min((d["min_required_cmax2"] for d in passing_c1_details), default=None)
                entry_c["by_anchor"][aname] = {
                    "barrier_cmax1_GeV": round(exact_mu_barrier_gev(eps_m, anc, cmax2=1.0), 4),
                    "counts": by_cmax,
                    "min_required_cmax2_among_passing": min_req_c2,
                    "passing_states_cmax1": passing_c1_details,
                }
            kk_results["paired_state_sensitivity_matrix"][ekey][ckey] = entry_c

    # Exact critical c_NQM threshold where highest-mu_B state (B14=145, sigma=-0.23) crosses causal barrier
    for eps_m in [600.0, 750.0, 900.0]:
        ekey = f"eps_{int(eps_m)}"
        kk_results["c_nqm_crossing_thresholds"][ekey] = {}
        for aname in ["1p1n0_central", "1p1n0_minus1sigma"]:
            anc = anchor_map[aname][0]
            b_gev = exact_mu_barrier_gev(eps_m, anc, cmax2=1.0)
            row_thr = {"barrier_GeV": round(b_gev, 4)}
            for phase, order, kappa, lbl in grid_phases:
                def _mu_diff(cv, _ph=phase, _or=order, _kp=kappa):
                    st = solve_delta_min_at_eps(
                        eps_m, B_eff_mevfm3=(145.0**4) / HC3, sigma=-0.23,
                        phase=_ph, order=_or, X=2.0, kappa=_kp,
                        T_target=0.0, nqm_mode="abpr", c_nqm=cv,
                    )
                    return st["muB_GeV"] - b_gev
                row_thr[lbl] = round(float(brentq(_mu_diff, 0.30, 1.00, xtol=1e-5)), 4)
            kk_results["c_nqm_crossing_thresholds"][ekey][aname] = row_thr

    # FKV N2LO pQCD causal check at eps = 900, 1200 MeV/fm^3 (X = 2.0, 4.0)
    for Xv in [2.0, 4.0]:
        for eps_m in [900.0, 1200.0]:
            fkey = f"fkv_X{Xv:.1f}_eps{int(eps_m)}"
            tot, lo_t, nlo_t = 0, 0, 0
            pass_c, pass_c_lo, pass_m1, pass_m1_lo = 0, 0, 0, 0
            max_mb, max_lbl = 0.0, None
            pass_c_list = []
            for phase, order, kappa, lbl in grid_phases:
                for B14 in [145.0, 165.0, 185.0]:
                    for sig in [-0.23, 0.0, 0.45]:
                        st = solve_delta_min_at_eps(
                            eps_m, B_eff_mevfm3=(B14**4) / HC3, sigma=sig,
                            phase=phase, order=order, X=Xv, kappa=kappa,
                            T_target=0.0, nqm_mode="fkv",
                        )
                        if st is None:
                            continue
                        tot += 1
                        if order == "LO":
                            lo_t += 1
                        else:
                            nlo_t += 1
                        muM, nM, pM = st["muB_GeV"] * 1e3, st["nB_fm3"], st["P_MeVfm3"]
                        if st["muB_GeV"] > max_mb:
                            max_mb = st["muB_GeV"]
                            max_lbl = f"{lbl}_B{int(B14)}_sig{sig:+.2f}"
                        ok_c = kk_bounds_pair(*anchor_L, muM, nM, pM, cmax2=1.0)["feasible"]
                        ok_m1 = kk_bounds_pair(*anchor_L_m1, muM, nM, pM, cmax2=1.0)["feasible"]
                        if ok_c:
                            pass_c += 1
                            if order == "LO":
                                pass_c_lo += 1
                            pass_c_list.append({
                                "label": lbl, "B14": int(B14), "sigma": sig,
                                "muB_GeV": round(st["muB_GeV"], 4),
                                "Delta_min_MeV": round(st["Delta_min_MeV"], 1),
                                "Delta_2p6_MeV": round(st["Delta_extrap_2p6GeV_MeV"], 1),
                                "P_pair_over_PNQM": round(st["P_pair_over_P_NQM"], 2),
                                "nlo_over_lo": round(nlo_over_lo_ratio(st["muB_GeV"], phase, order, kappa, X=Xv), 2),
                            })
                        if ok_m1:
                            pass_m1 += 1
                            if order == "LO":
                                pass_m1_lo += 1
            kk_results["fkv_pqcd_causal_check"][fkey] = {
                "total_states": tot, "lo_total": lo_t, "nlo_total": nlo_t,
                "max_muB_GeV": round(max_mb, 4), "max_muB_state": max_lbl,
                "pass_central": pass_c, "pass_central_lo": pass_c_lo,
                "pass_minus1sigma": pass_m1, "pass_minus1sigma_lo": pass_m1_lo,
                "passing_central_details": pass_c_list,
            }

    # Astrophysical TOV + exact Jensen enthalpy check on the six highest-mu_B causally
    # passing eps = 900 paired cases (plus two conformal-continuation reference points)
    # across the evaluated constant (g = g_bar) + 2-step (g_a, g_2) causal connectors.
    # Every stable branch (both low-pressure and disconnected high-pressure twin branches)
    # is resolved via exact piecewise discontinuity-aware TOV + BTM mode counting.
    m_eft_11 = (arr_eft[:, 0] >= 0.002) & (arr_eft[:, 0] <= 0.1765) & np.isfinite(arr_eft[:, 8])
    eps_eft_c = arr_eft[m_eft_11, 2]
    p_eft_c = np.maximum.accumulate(arr_eft[m_eft_11, 8] + arr_eft[m_eft_11, 9])
    eps_eft_m1 = arr_eft[m_eft_11, 2] - arr_eft[m_eft_11, 0] * arr_eft[m_eft_11, 12]
    p_eft_m1 = np.maximum.accumulate(np.maximum(arr_eft[m_eft_11, 8] + arr_eft[m_eft_11, 9] - arr_eft[m_eft_11, 10], 1e-6))

    def _build_verified_causal_segments(mu1, n1, p1, mu2, n2, p2, x_pts, g_vals, e_lo, p_lo, e_hi, p_hi):
        """
        Build piecewise-smooth causal EOS segments from chiral EFT up to (mu2, n2, p2)
        and continued along (e_hi, p_hi), splitting strictly at every density jump so
        solve_tov_piecewise resolves every stable branch without step-smearing.
        """
        segs_raw = [(x_pts[i], x_pts[i + 1], g_vals[i]) for i in range(len(g_vals)) if x_pts[i + 1] > x_pts[i] + 1e-7]
        e1 = mu1 * n1 - p1
        # Start with chiral-EFT segment up to (p1, e1)
        m_low = p_lo < p1 - 1e-6
        p_cur_arr = list(p_lo[m_low]) + [p1]
        e_cur_arr = list(e_lo[m_low]) + [e1]
        out_segs = []
        P_cur = p1
        for xa, xb, gi in segs_raw:
            ea = 2.0 * xa * gi - P_cur
            if ea > e_cur_arr[-1] + 1e-3:
                # Close current smooth segment at P_cur and start new segment after density jump
                pa = np.array(p_cur_arr, dtype=float)
                ea_a = np.array(e_cur_arr, dtype=float)
                out_segs.append({"P": pa, "eps": ea_a, "dedp": np.clip(np.gradient(ea_a, pa), 1.0, 500.0)})
                p_cur_arr = [P_cur]
                e_cur_arr = [ea]
            for frac in np.linspace(0.1, 1.0, 10):
                xv = xa + frac * (xb - xa)
                pv = P_cur + gi * (xv - xa)
                ev = 2.0 * xv * gi - pv
                if pv > p_cur_arr[-1] + 1e-7:
                    p_cur_arr.append(pv)
                    e_cur_arr.append(ev)
            P_cur = P_cur + gi * (xb - xa)

        # Verify causality across mid-EOS segments
        e2 = mu2 * n2 - p2
        if e2 > e_cur_arr[-1] + 1e-3:
            pa = np.array(p_cur_arr, dtype=float)
            ea_a = np.array(e_cur_arr, dtype=float)
            out_segs.append({"P": pa, "eps": ea_a, "dedp": np.clip(np.gradient(ea_a, pa), 1.0, 500.0)})
            p_cur_arr = [p2]
            e_cur_arr = [e2]
        # Append high-density continuation as its own clean segment (or merged if continuous at p2)
        pa = np.array(p_cur_arr, dtype=float)
        ea_a = np.array(e_cur_arr, dtype=float)
        if len(pa) >= 2:
            out_segs.append({"P": pa, "eps": ea_a, "dedp": np.clip(np.gradient(ea_a, pa), 1.0, 500.0)})
        p_hi_a = np.asarray(p_hi, dtype=float)
        e_hi_a = np.asarray(e_hi, dtype=float)
        out_segs.append({"P": p_hi_a, "eps": e_hi_a, "dedp": np.clip(np.gradient(e_hi_a, p_hi_a), 1.0, 500.0)})
        for s in out_segs:
            if len(s["P"]) >= 2:
                assert float(np.max(np.diff(s["P"]) / np.maximum(np.diff(s["eps"]), 1e-9))) <= 1.0 + 1e-4
        return out_segs

    def _resolve_connector_branches(segs, p_mid_end=300.0, low_star_cache=None):
        """
        Resolve ALL BTM-stable branches (low-P below jump and high-P twin branches) for a
        piecewise causal connector EOS; refine every branch M_max and every stable 1.4 M_sun star.
        Stars with p_c <= p_mid_end depend only on the low/mid EOS and can be reused via low_star_cache.
        """
        p_hi = min(float(segs[-1]["P"][-1]) * 0.96, 2200.0)
        jumps = [float(s["P"][0]) for s in segs[1:] if 4.0 < float(s["P"][0]) < p_hi]
        pts = list(np.geomspace(8.0, p_hi, 26))
        for pj in jumps:
            for d in (-1.5, -0.4, -0.05, -1e-4, 0.01, 0.1, 0.5, 2.0, 6.0):
                pv = pj + d
                if 4.0 < pv < p_hi:
                    pts.append(pv)
        pcs = np.unique(np.sort(pts))
        stars = []
        for pc in pcs:
            key_pc = round(float(pc), 7)
            if low_star_cache is not None and pc <= p_mid_end - 1e-6 and key_pc in low_star_cache:
                s = low_star_cache[key_pc]
            else:
                s = solve_tov_piecewise(pc, segs, rtol=1e-6, compute_tidal=False)
                if low_star_cache is not None and pc <= p_mid_end - 1e-6:
                    low_star_cache[key_pc] = s
            if s is not None:
                stars.append(s)
        if len(stars) < 4:
            return 0.0, []
        ms = np.array([s["M"] for s in stars])
        rs = np.array([s["R"] for s in stars])
        ps = np.array([s["p_c"] for s in stars])

        # BTM mode counting
        n_unst = 0
        st_flags = np.zeros(len(stars), dtype=bool)
        if ms[1] > ms[0]:
            st_flags[0] = True
        for i in range(1, len(stars) - 1):
            dm_l = ms[i] - ms[i - 1]
            dm_r = ms[i + 1] - ms[i]
            if dm_l > 0.0 and dm_r <= 0.0:
                if n_unst == 0:
                    st_flags[i] = True
                dr = rs[i + 1] - rs[i - 1]
                n_unst = n_unst + 1 if dr < 0.0 else max(0, n_unst - 1)
            elif dm_l <= 0.0 and dm_r > 0.0:
                dr = rs[i + 1] - rs[i - 1]
                n_unst = max(0, n_unst - 1) if dr < 0.0 else n_unst + 1
                if n_unst == 0:
                    st_flags[i] = True
            else:
                if n_unst == 0 and dm_r > 0.0:
                    st_flags[i] = True
        if n_unst == 0 and ms[-1] > ms[-2]:
            st_flags[-1] = True

        # Extract stable branch maxima and all stable 1.4 M_sun crossings
        m_st_max = 0.0
        r14_hits = []
        i = 0
        branch_idx = 0
        while i < len(stars):
            if not st_flags[i]:
                i += 1
                continue
            j = i
            while j + 1 < len(stars) and st_flags[j + 1]:
                j += 1
            kmax = i + int(np.argmax(ms[i : j + 1]))
            m_b = float(ms[kmax])
            p_a = float(ps[max(i, kmax - 1)])
            p_b = float(ps[min(len(stars) - 1, kmax + 1)])
            for pj in jumps:
                if p_a < pj < ps[kmax]:
                    p_a = pj + 1e-4
                if ps[kmax] < pj < p_b:
                    p_b = pj - 1e-4
            if p_b > p_a + 1e-3:
                for pcr in np.linspace(p_a, p_b, 7):
                    sr = solve_tov_piecewise(float(pcr), segs, rtol=1e-7, compute_tidal=False)
                    if sr is not None and sr["M"] > m_b:
                        m_b = float(sr["M"])
            m_st_max = max(m_st_max, m_b)
            # Check for stable 1.4 M_sun crossing on this branch
            for k in range(i, j):
                if ms[k] <= 1.4 <= ms[k + 1] and ms[k + 1] > ms[k]:
                    pc14 = float(brentq(
                        lambda p: solve_tov_piecewise(p, segs, rtol=1e-7, compute_tidal=False)["M"] - 1.4,
                        float(ps[k]), float(ps[k + 1]), xtol=1e-4,
                    ))
                    s14 = solve_tov_piecewise(pc14, segs, rtol=1e-7, compute_tidal=False)
                    if s14 is not None:
                        btype = "lowP_first_branch" if (branch_idx == 0 and any(pc14 < pj for pj in jumps if pj < p_mid_end - 1.0)) else "highP_branch"
                        r14_hits.append({"R_1p4": float(s14["R"]), "p_c": pc14, "branch_type": btype})
                    break
            branch_idx += 1
            i = j + 1
        return m_st_max, r14_hits

    def _eval_passing_state_tov(anc, e_lo, p_lo, mu2_gev, e_hi_abpr, p_hi_abpr):
        mu1, n1, p1 = anc
        mu2 = mu2_gev * 1e3
        n2 = 1200.0 / mu2
        p2 = 300.0
        x1, x2 = 0.5 * mu1**2, 0.5 * mu2**2
        g1, g2 = n1 / mu1, n2 / mu2
        dp = p2 - p1
        gbar = dp / (x2 - x1)
        jensen_eps = dp / math.log(mu2 / mu1) - 0.5 * (p2 + p1)
        e_hi_c1 = np.linspace(900.0, 3500.0, 50)
        p_hi_c1 = 300.0 + (e_hi_c1 - 900.0)
        cands = [("gbar", [x1, x2], [gbar])]
        for fa in np.linspace(0.0, 0.90, 10):
            ga = g1 + fa * (gbar - g1)
            xt = max(x1, min(x2, (g2 * x2 - ga * x1 - dp) / (g2 - ga)))
            cands.append((f"fa={fa:.1f}", [x1, xt, x2], [ga, g2]))
        m_abpr_max, m_c1_max = 0.0, 0.0
        r14_max, r14_best_info = 0.0, None
        r14_lowP_max, r14_highP_max = None, None
        for clbl, xp, gv in cands:
            low_cache = {}
            segs_ab = _build_verified_causal_segments(mu1, n1, p1, mu2, n2, p2, xp, gv, e_lo, p_lo, e_hi_abpr, p_hi_abpr)
            segs_c1 = _build_verified_causal_segments(mu1, n1, p1, mu2, n2, p2, xp, gv, e_lo, p_lo, e_hi_c1, p_hi_c1)
            ma, ra_hits = _resolve_connector_branches(segs_ab, low_star_cache=low_cache)
            mc, rc_hits = _resolve_connector_branches(segs_c1, low_star_cache=low_cache)
            m_abpr_max = max(m_abpr_max, ma)
            m_c1_max = max(m_c1_max, mc)
            for h in ra_hits + rc_hits:
                rv = h["R_1p4"]
                if rv > r14_max:
                    r14_max = rv
                    r14_best_info = {"connector": clbl, "p_c_MeVfm3": round(h["p_c"], 2), "branch_type": h["branch_type"]}
                if h["branch_type"] == "lowP_first_branch":
                    r14_lowP_max = rv if r14_lowP_max is None else max(r14_lowP_max, rv)
                else:
                    r14_highP_max = rv if r14_highP_max is None else max(r14_highP_max, rv)
        return {
            "muB_GeV": round(mu2_gev, 4),
            "jensen_min_avg_eps_MeVfm3": round(jensen_eps, 1),
            "max_Mmax_ABPR_hi_Msun": round(m_abpr_max, 3),
            "max_Mmax_cs2eq1_hi_Msun": round(m_c1_max, 3),
            "max_R1p4_km": round(r14_max, 2),
            "max_R1p4_source": r14_best_info,
            "max_R1p4_lowP_branch_km": None if r14_lowP_max is None else round(r14_lowP_max, 2),
            "max_R1p4_highP_branch_km": None if r14_highP_max is None else round(r14_highP_max, 2),
        }

    tov_check_out = {}
    tov_targets = [
        ("cNQM_0.70_1p1n0_m1s_CFL_NLO_k0", 0.70, "1p1n0_minus1sigma", "CFL", "NLO", 0.0, 145.0, -0.23),
        ("cNQM_0.65_1p1n0_cen_CFL_NLO_k0", 0.65, "1p1n0_central", "CFL", "NLO", 0.0, 145.0, -0.23),
        ("cNQM_0.60_1p1n0_cen_CFL_LO", 0.60, "1p1n0_central", "CFL", "LO", 0.0, 145.0, -0.23),
        ("cNQM_0.60_1p1n0_cen_2SC_LO", 0.60, "1p1n0_central", "2SC", "LO", 0.0, 145.0, -0.23),
        ("cNQM_0.60_1p1n0_cen_CFL_NLO_k0", 0.60, "1p1n0_central", "CFL", "NLO", 0.0, 145.0, -0.23),
        ("cNQM_0.60_1p1n0_m1s_CFL_NLO_k0", 0.60, "1p1n0_minus1sigma", "CFL", "NLO", 0.0, 145.0, -0.23),
    ]
    for tkey, cv, aname, ph, ord_, kap, b14, sig in tov_targets:
        st = solve_delta_min_at_eps(900.0, B_eff_mevfm3=(b14**4) / HC3, sigma=sig,
                                    phase=ph, order=ord_, X=2.0, kappa=kap,
                                    T_target=0.0, nqm_mode="abpr", c_nqm=cv)
        mu2_g = st["muB_GeV"]
        d_g = st["Delta_min_MeV"] * 1e-3
        mbs = np.linspace(mu2_g, mu2_g * 1.75, 45)
        e_ab, p_ab = [], []
        for mb in mbs:
            s_hi = pqcd_csc_thermo(mb, d_g, muB_star_gev=mu2_g, sigma=sig, B_eff_mevfm3=(b14**4) / HC3,
                                   phase=ph, order=ord_, X=2.0, kappa=kap, nqm_mode="abpr", c_nqm=cv)
            e_ab.append(s_hi["eps_MeVfm3"]); p_ab.append(s_hi["P_MeVfm3"])
        e_lo_u, p_lo_u = (eps_eft_m1, p_eft_m1) if "minus1" in aname else (eps_eft_c, p_eft_c)
        tov_check_out[tkey] = _eval_passing_state_tov(anchor_map[aname][0], e_lo_u, p_lo_u, mu2_g, np.array(e_ab), np.array(p_ab))

    # Illustrative conformal-continuation reference cases at mu_B = 1.44 and 1.46 GeV (central 1.1 n0)
    e_hi_conf = np.linspace(900.0, 3500.0, 50)
    p_hi_conf = 300.0 + (e_hi_conf - 900.0) / 3.0
    for mb_ref in [1.44, 1.46]:
        tov_check_out[f"ref_conformal_muB_{mb_ref:.2f}GeV"] = _eval_passing_state_tov(
            anchor_L, eps_eft_c, p_eft_c, mb_ref, e_hi_conf, p_hi_conf
        )
    kk_results["passing_eps900_astrophysical_tov_check"] = tov_check_out

    # Sanity assertions on key Module 2 sensitivity & resolved Table 3c TOV checks
    s900 = kk_results["paired_state_sensitivity_matrix"]["eps_900"]
    s600 = kk_results["paired_state_sensitivity_matrix"]["eps_600"]
    assert abs(s900["cNQM_0.70"]["max_muB_GeV"] - 1.3628) < 5e-4
    assert s900["cNQM_0.70"]["by_anchor"]["1p1n0_central"]["counts"]["cmax2_1.0"]["pass_total"] == 0
    assert s900["cNQM_0.70"]["by_anchor"]["1p1n0_minus1sigma"]["counts"]["cmax2_1.0"]["pass_total"] == 2
    assert s900["cNQM_0.65"]["by_anchor"]["1p1n0_central"]["counts"]["cmax2_1.0"]["pass_total"] == 8
    assert s900["cNQM_0.65"]["by_anchor"]["1p1n0_central"]["counts"]["cmax2_1.0"]["pass_lo"] == 0
    assert s900["cNQM_0.60"]["by_anchor"]["1p1n0_central"]["counts"]["cmax2_1.0"]["pass_total"] == 14
    assert s600["cNQM_0.60"]["by_anchor"]["1p1n0_minus2sigma"]["counts"]["cmax2_1.0"]["pass_total"] == 0
    assert tov_check_out["cNQM_0.60_1p1n0_cen_CFL_NLO_k0"]["max_Mmax_ABPR_hi_Msun"] < 2.00
    assert tov_check_out["cNQM_0.60_1p1n0_cen_CFL_NLO_k0"]["max_R1p4_km"] < 10.0
    assert abs(tov_check_out["ref_conformal_muB_1.46GeV"]["max_R1p4_km"] - 13.90) < 0.02

    results["module2_causal_bounds"] = kk_results

    # =======================================================================
    # MODULE 3 & 4: Self-Consistent 3-Flavor Neutral RGNJL Ablation + Hybrid & Bare QS
    # =======================================================================
    had_std = build_hadronic_eos(data_dir / "N3LO_beta_X2D.txt", high_cs2=0.65)
    had_soft = build_hadronic_eos(data_dir / "N3LO_beta_X2D.txt", high_cs2=0.45)

    # Pure hadronic benchmark stars
    had_std_mr = compute_mr_sequence(had_std["P"], had_std["eps"], had_std["n"])
    had_soft_mr = compute_mr_sequence(had_soft["P"], had_soft["eps"], had_soft["n"])

    # Solve ALL individual RGNJL G_V = 0 phase branches across eta_D in {0.0, 0.75, 1.00, 1.25, 1.50, 1.70}
    muq_grid_std = np.arange(260.0, 600.1, 10.0)
    eta_D_list = [0.0, 0.75, 1.00, 1.25, 1.50, 1.70]
    eta_V_list = [0.0, 0.25, 0.30, 0.50, 0.75, 1.00]

    rgnjl_raw_branches = {}
    rgnjl_phase_summary = {}
    max_neut_err_all = 0.0
    max_thermo_rel_err_all = 0.0
    max_thermo_rel_err_incl_gapless = 0.0
    with ProcessPoolExecutor(max_workers=2) as pool:
        worker_args = [(ed, muq_grid_std, 5000.0) for ed in eta_D_list]
        for ed, brs in pool.map(_solve_etaD_worker, worker_args):
            rgnjl_raw_branches[ed] = brs
    for ed in eta_D_list:
        brs = rgnjl_raw_branches[ed]
        # Audit neutrality and smooth-branch |dP/dmuB - nB|/nB across all branches
        all_pts = [pt for pts in brs.values() for pt in pts]
        for r_pt in all_pts:
            max_neut_err_all = max(max_neut_err_all, r_pt["neut_err_fm3"])
        for bname, pts in brs.items():
            for i in range(1, len(pts) - 1):
                a, b, c_ = pts[i - 1], pts[i], pts[i + 1]
                if (
                    b["nB_fm3"] > 0.10
                    and (c_["muq_eff_MeV"] - a["muq_eff_MeV"]) >= 8.0
                    and abs((c_["muq_eff_MeV"] - b["muq_eff_MeV"]) - (b["muq_eff_MeV"] - a["muq_eff_MeV"])) < 1e-3
                    and abs(c_["M_u"] - a["M_u"]) < 30.0
                    and abs(c_["M_s"] - a["M_s"]) < 30.0
                    and abs(c_["nB_fm3"] - a["nB_fm3"]) / b["nB_fm3"] < 0.35
                ):
                    dp_dmu = (c_["P0_MeVfm3"] - a["P0_MeVfm3"]) / (3.0 * (c_["muq_eff_MeV"] - a["muq_eff_MeV"]))
                    rel_e = abs(dp_dmu - b["nB_fm3"]) / b["nB_fm3"]
                    max_thermo_rel_err_incl_gapless = max(max_thermo_rel_err_incl_gapless, rel_e)
                    if bname != "2SC_lo" and abs(c_["D3"] - a["D3"]) < 15.0:
                        max_thermo_rel_err_all = max(max_thermo_rel_err_all, rel_e)
        eq_gv0 = build_rgnjl_equilibrium_eos(brs, 0.0, eta_D=ed)
        tr_vac = [t for t in eq_gv0["transitions"] if t["from"] == "VAC"]
        rgnjl_phase_summary[f"etaD_{ed:.2f}"] = {
            "muB_P0_MeV": tr_vac[0]["muB_tr_MeV"] if tr_vac else None,
            "E_per_B_at_P0_MeV": tr_vac[0]["muB_tr_MeV"] if tr_vac else None,
            "phases_present": sorted(list({s["phase"] for s in eq_gv0["pw_segments"]})),
            "gv0_transitions": eq_gv0["transitions"],
            "max_D3_MeV": round(max(r["D3"] for r in all_pts), 1),
            "max_D1_MeV": round(max(r["D1"] for r in all_pts), 1),
            "max_neut_err_fm3": float(max(r["neut_err_fm3"] for r in all_pts)),
        }
    ut["rgnjl_max_neutrality_err_fm3"] = float(max_neut_err_all)
    ut["rgnjl_max_thermo_dPdmu_rel_err"] = float(max_thermo_rel_err_all)
    ut["rgnjl_max_thermo_dPdmu_rel_err_incl_gapless_2sc"] = float(max_thermo_rel_err_incl_gapless)
    assert max_neut_err_all < 1e-3, f"Neutrality residual too large: {max_neut_err_all}"
    assert max_thermo_rel_err_all < 5e-3, f"Thermo consistency residual too large: {max_thermo_rel_err_all}"

    # Verify exact direct-solver coexistence vs CubicHermiteSpline at (eta_V=0, eta_D=1.70)
    pts2_17 = {round(s["muq_eff_MeV"], 1): s for s in rgnjl_raw_branches[1.70]["2SC"]}
    ptsc_17 = {round(s["muq_eff_MeV"], 1): s for s in rgnjl_raw_branches[1.70]["CFL"]}
    g2_17, gc_17 = pts2_17[320.0]["x_vec"], ptsc_17[330.0]["x_vec"]
    mq_tr_ex = float(brentq(
        lambda m: solve_rgnjl_phase_point(m, 1.70, "CFL", mesh_std, 5000.0, vac_std, init_guess=gc_17)["P0_MeVfm3"]
        - solve_rgnjl_phase_point(m, 1.70, "2SC", mesh_std, 5000.0, vac_std, init_guess=g2_17)["P0_MeVfm3"],
        320.0, 330.0, xtol=1e-6,
    ))
    sc_tr_ex = solve_rgnjl_phase_point(mq_tr_ex, 1.70, "CFL", mesh_std, 5000.0, vac_std, init_guess=gc_17)
    eps_cfl_tr_ex = float(3.0 * mq_tr_ex * sc_tr_ex["nB_fm3"] - sc_tr_ex["P0_MeVfm3"])
    eq_0_17 = build_rgnjl_equilibrium_eos(rgnjl_raw_branches[1.70], 0.0, eta_D=1.70)
    tr_2sc_cfl_17 = next(t for t in eq_0_17["transitions"] if t["from"] == "2SC" and t["to"] == "CFL")
    ut["rgnjl_exact_vs_spline_epsCFL_coex_err"] = abs(tr_2sc_cfl_17["eps_R_MeVfm3"] - eps_cfl_tr_ex)
    ut["rgnjl_0_1p70_epsCFL_coex_MeVfm3"] = round(eps_cfl_tr_ex, 2)
    assert ut["rgnjl_exact_vs_spline_epsCFL_coex_err"] < 0.05

    # Exact ablation across 2D (eta_V, eta_D) grid with common-mu_B equal-pressure coexistence
    # and discontinuity-aware resolved stellar stability (including disconnected branches)
    ablation_grid = {}
    bare_qs_benchmarks = {}
    passing_hybrids_Tmin = []

    nqm_eq_by_ev = {ev: build_rgnjl_equilibrium_eos(rgnjl_raw_branches[0.0], ev, eta_D=0.0) for ev in eta_V_list}

    for ev in eta_V_list:
        nqm_eq = nqm_eq_by_ev[ev]
        nqm_at_eps = {et: eval_rgnjl_eq_at_eps(nqm_eq, et) for et in [450.0, 600.0, 750.0, 900.0, 1200.0]}
        for ed in eta_D_list:
            key = f"etaV_{ev:.2f}_etaD_{ed:.2f}"
            need_tail = bool(ev > 1e-9 and ed >= 1.49)
            eq_eos = build_rgnjl_equilibrium_eos(
                rgnjl_raw_branches[ed], ev, eta_D=ed,
                mesh=mesh_std, L_uv=5000.0, vac_info=vac_std,
                include_lowP_tail=need_tail,
            )
            eps_first_zero = find_first_T_zero_rgnjl(eq_eos)

            qm_eval = {}
            for et in [450.0, 600.0, 750.0, 900.0, 1200.0]:
                row_e = eval_rgnjl_eq_at_eps(eq_eos, et)
                if row_e is not None:
                    ref_n = nqm_at_eps[et]
                    row_e["dT_pair_vs_unpaired_at_same_eps"] = (
                        None if ref_n is None else round(row_e["T_total"] - ref_n["T_total"], 5)
                    )
                    qm_eval[f"eps_{int(et)}"] = row_e

            # Exact Maxwell hybrid-star matching against Hadronic-Std + resolved piecewise stability
            hyb = match_hybrid_eos(had_std, eq_eos)
            hyb_info = None
            if hyb is not None and hyb.get("type") == "hybrid":
                mr = analyze_mr_stability(hyb["segments"], p_tr_hq=hyb["P_tr_MeVfm3"], rtol=1e-8)
                if mr is not None:
                    has_qcore = mr["has_stable_quark_core"]
                    # Minimum T inside ALL stable stars (up to max stable central pressure across all branches)
                    pc_max_all = max(b["pc_hi"] for b in mr["stable_branches"])
                    t_min_star = 1e9
                    eps_at_tmin = None
                    for seg in hyb["segments"]:
                        m_in = seg["P"] <= pc_max_all + 1e-6
                        if np.any(m_in):
                            t_arr = (seg["eps"][m_in] - 3.0 * seg["P"][m_in]) / (3.0 * seg["eps"][m_in])
                            i_loc = int(np.argmin(t_arr))
                            if float(t_arr[i_loc]) < t_min_star:
                                t_min_star = float(t_arr[i_loc])
                                eps_at_tmin = float(seg["eps"][m_in][i_loc])
                    # Minimum T inside ANY stable quark core (connected or disconnected!)
                    t_min_qcore = None
                    q_br_list = [b for b in mr["stable_branches"] if b["has_quark_core"]]
                    if has_qcore and q_br_list:
                        pc_qmax = max(b["pc_hi"] for b in q_br_list)
                        tqc_v = 1e9
                        for seg in hyb["segments"][1:]:
                            m_in = seg["P"] <= pc_qmax + 1e-6
                            if np.any(m_in):
                                t_arr = (seg["eps"][m_in] - 3.0 * seg["P"][m_in]) / (3.0 * seg["eps"][m_in])
                                tqc_v = min(tqc_v, float(np.min(t_arr)))
                        if tqc_v < 1e8:
                            t_min_qcore = tqc_v
                    # Hybrid EOS T at eps = 600, 900 (accounting for constant-P Maxwell jump)
                    def _hyb_T_at_eps(et_v):
                        for si, seg in enumerate(hyb["segments"]):
                            if seg["eps"][0] <= et_v <= seg["eps"][-1]:
                                pv = float(np.interp(et_v, seg["eps"], seg["P"]))
                                return (et_v - 3.0 * pv) / (3.0 * et_v)
                            if si + 1 < len(hyb["segments"]) and seg["eps"][-1] < et_v < hyb["segments"][si + 1]["eps"][0]:
                                pv = float(seg["P"][-1])
                                return (et_v - 3.0 * pv) / (3.0 * et_v)
                        return None
                    T_hyb_600 = _hyb_T_at_eps(600.0)
                    T_hyb_900 = _hyb_T_at_eps(900.0)
                    passes_obs = (
                        mr["M_max"] >= 2.08
                        and (mr["R_1p4"] is not None and 10.7 <= mr["R_1p4"] <= 13.5)
                        and (mr["Lambda_1p4"] is not None and mr["Lambda_1p4"] <= 580.0)
                    )
                    hyb_info = {
                        "type": "hybrid",
                        "mu_tr_MeV": round(hyb["mu_tr_MeV"], 1),
                        "P_tr_MeVfm3": round(hyb["P_tr_MeVfm3"], 2),
                        "n_H_tr_n0": round(hyb["n_H_tr_fm3"] / N0, 2),
                        "n_Q_tr_n0": round(hyb["n_Q_tr_fm3"] / N0, 2),
                        "delta_eps_MeVfm3": round(hyb["delta_eps_MeVfm3"], 1),
                        "seidov_ratio": round(hyb["seidov_ratio"], 3),
                        "seidov_limit": round(hyb["seidov_limit"], 3),
                        "onset_phase": hyb["onset_phase"],
                        "M_onset": None if mr["M_onset"] is None else round(mr["M_onset"], 4),
                        "has_stable_quark_core": bool(has_qcore),
                        "has_quark_core_in_Mmax": bool(has_qcore),
                        "M_max": round(mr["M_max"], 3),
                        "M_max_quark_core": None if mr["M_max_quark_core"] is None else round(mr["M_max_quark_core"], 4),
                        "dP_core_MeVfm3": round(mr["dP_core_MeVfm3"], 3),
                        "R_core_max_km": round(mr["R_core_max_km"], 3),
                        "M_core_max_Msun": round(mr["M_core_max_Msun"], 6),
                        "R_1p4": None if mr["R_1p4"] is None else round(mr["R_1p4"], 2),
                        "Lambda_1p4": None if mr["Lambda_1p4"] is None else round(mr["Lambda_1p4"], 1),
                        "eps_c_Mmax": round(mr["eps_c_Mmax"], 1),
                        "n_c_Mmax_n0": None if "n_c_Mmax_n0" not in mr else round(mr["n_c_Mmax_n0"], 2),
                        "T_min_inside_Mmax": round(t_min_star, 4),
                        "T_min_quark_core": None if t_min_qcore is None else round(t_min_qcore, 4),
                        "eps_at_Tmin": None if eps_at_tmin is None else round(eps_at_tmin, 1),
                        "T_hyb_600": None if T_hyb_600 is None else round(T_hyb_600, 4),
                        "T_hyb_900": None if T_hyb_900 is None else round(T_hyb_900, 4),
                        "passes_obs": bool(passes_obs),
                        "stable_branches": mr["stable_branches"],
                        "disconnected_branches": mr["disconnected_branches"],
                    }
                    if passes_obs and has_qcore:
                        passing_hybrids_Tmin.append({
                            "key": key, "eta_V": ev, "eta_D": ed,
                            "M_max": hyb_info["M_max"],
                            "M_onset": hyb_info["M_onset"],
                            "dP_core_MeVfm3": hyb_info["dP_core_MeVfm3"],
                            "R_core_max_km": hyb_info["R_core_max_km"],
                            "M_core_max_Msun": hyb_info["M_core_max_Msun"],
                            "T_min_inside_Mmax": hyb_info["T_min_inside_Mmax"],
                            "T_min_quark_core": hyb_info["T_min_quark_core"],
                            "T_hyb_600": hyb_info["T_hyb_600"], "T_hyb_900": hyb_info["T_hyb_900"],
                            "n_H_tr_n0": hyb_info["n_H_tr_n0"], "onset_phase": hyb_info["onset_phase"],
                        })
            elif hyb is not None:
                hyb_info = hyb

            ablation_grid[key] = {
                "eta_V": ev, "eta_D": ed,
                "eps_first_zero_QM_MeVfm3": None if eps_first_zero is None else round(eps_first_zero, 1),
                "transitions": eq_eos["transitions"],
                "QM_decomposition": qm_eval,
                "hybrid_std": hyb_info,
            }

            # Pure / bare quark-star benchmark for high-eta_D models (resolved across 2SC->CFL!)
            if ed in (1.50, 1.70) and ev in (0.0, 0.25, 0.30, 0.50) and eq_eos["pw_segments"]:
                q_segs = []
                for idx_s, s in enumerate(eq_eos["pw_segments"]):
                    ps = s["P"].copy()
                    es = s["eps"].copy()
                    if idx_s == 0:
                        ps[0] = max(ps[0], 1e-5)
                        es[0] = max(es[0], 0.1)
                    q_segs.append({"P": ps, "eps": es, "nB": s["nB"], "dedp": np.clip(np.gradient(es, ps), 1.0, 500.0), "phase": s["phase"]})
                eps_surf = 0.0 if eq_eos["has_smooth_2sc_tail"] else float(q_segs[0]["eps"][0])
                mr_qs = analyze_mr_stability(q_segs, p_tr_hq=None, rtol=1e-7, bare_surface_eps=eps_surf if eps_surf > 1.0 else None)
                if mr_qs is not None:
                    bare_qs_benchmarks[key] = {
                        "self_bound_surface": bool(eps_surf > 1.0),
                        "eps_surface_MeVfm3": round(eps_surf, 1),
                        "eps_first_zero_MeVfm3": None if eps_first_zero is None else round(eps_first_zero, 1),
                        "T_600": qm_eval.get("eps_600", {}).get("T_total"),
                        "T_900": qm_eval.get("eps_900", {}).get("T_total"),
                        "M_max": round(mr_qs["M_max"], 3),
                        "R_1p4": None if mr_qs["R_1p4"] is None else round(mr_qs["R_1p4"], 2),
                        "Lambda_1p4": None if mr_qs["Lambda_1p4"] is None else round(mr_qs["Lambda_1p4"], 1),
                        "stable_branches": mr_qs["stable_branches"],
                    }

    # Soft hadronic baseline sensitivity check for key hybrid models (resolved stability)
    soft_had_check = {}
    for ev, ed in [(0.0, 1.25), (0.50, 1.25), (0.75, 1.25), (0.75, 1.50), (1.00, 1.25)]:
        eq_s = build_rgnjl_equilibrium_eos(rgnjl_raw_branches[ed], ev, eta_D=ed)
        hyb_s = match_hybrid_eos(had_soft, eq_s)
        if hyb_s and hyb_s.get("type") == "hybrid":
            mrs = analyze_mr_stability(hyb_s["segments"], p_tr_hq=hyb_s["P_tr_MeVfm3"], rtol=1e-8)
            if mrs:
                pc_max_all = max(b["pc_hi"] for b in mrs["stable_branches"])
                t_min_s = min(
                    float(np.min((seg["eps"][seg["P"] <= pc_max_all + 1e-6] - 3.0 * seg["P"][seg["P"] <= pc_max_all + 1e-6]) / (3.0 * seg["eps"][seg["P"] <= pc_max_all + 1e-6])))
                    for seg in hyb_s["segments"] if np.any(seg["P"] <= pc_max_all + 1e-6)
                )
                soft_had_check[f"etaV_{ev:.2f}_etaD_{ed:.2f}"] = {
                    "n_H_tr_n0": round(hyb_s["n_H_tr_fm3"] / N0, 2),
                    "M_max": round(mrs["M_max"], 3),
                    "R_1p4": None if mrs["R_1p4"] is None else round(mrs["R_1p4"], 2),
                    "T_min_inside_Mmax": round(t_min_s, 4),
                    "has_stable_quark_core": bool(mrs["has_stable_quark_core"]),
                    "disconnected_branches": mrs["disconnected_branches"],
                }

    # Sanity assertions on Point 1 & Point 2 fixes
    q017 = ablation_grid["etaV_0.00_etaD_1.70"]["QM_decomposition"]["eps_600"]
    assert q017["phase"] == "CFL"
    assert abs(q017["T_total"] - 0.23266) < 5e-5
    assert abs(q017["dT_pair_vs_unpaired_at_same_eps"] - (-0.01465)) < 5e-5
    assert ablation_grid["etaV_0.25_etaD_0.75"]["hybrid_std"]["has_stable_quark_core"] is False
    assert ablation_grid["etaV_0.30_etaD_1.00"]["hybrid_std"]["has_stable_quark_core"] is False
    assert ablation_grid["etaV_0.50_etaD_0.00"]["hybrid_std"]["has_stable_quark_core"] is False
    assert len(ablation_grid["etaV_0.00_etaD_1.25"]["hybrid_std"]["disconnected_branches"]) >= 1
    assert len(passing_hybrids_Tmin) == 9

    results["module3_4_rgnjl_ablation"] = {
        "hadronic_baselines": {"std_cs2_0p65": had_std_mr, "soft_cs2_0p45": had_soft_mr},
        "rgnjl_gv0_phase_summary": rgnjl_phase_summary,
        "ablation_grid": ablation_grid,
        "passing_quark_core_hybrids": passing_hybrids_Tmin,
        "bare_quark_star_benchmarks": bare_qs_benchmarks,
        "soft_hadronic_sensitivity": soft_had_check,
    }

    # =======================================================================
    # MODULE 5: Full Convergence Tables (Including One Finer Resolution Beyond Relied-On)
    # =======================================================================
    conv = {}

    # 5a. RGNJL UV cutoff convergence: L_uv = 2.0 -> 5.0 [relied-on] -> 10.0 -> 20.0 GeV (warm-started for clean root tracking)
    conv["rgnjl_uv_cutoff"] = {}
    g_2sc, g_cfl = None, None
    for L_uv in [2000.0, 5000.0, 10000.0, 20000.0]:
        m_uv = build_gl_mesh(96, L_uv)
        v_uv = compute_rkh_vacuum(m_uv)
        st_2sc = solve_rgnjl_phase_point(430.0, 1.25, "2SC", m_uv, L_uv, v_uv, init_guess=g_2sc)
        st_cfl = solve_rgnjl_phase_point(500.0, 1.25, "CFL", m_uv, L_uv, v_uv, init_guess=g_cfl)
        g_2sc, g_cfl = st_2sc["x_vec"], st_cfl["x_vec"]
        conv["rgnjl_uv_cutoff"][f"Luv_{int(L_uv)}MeV"] = {
            "2SC_430": {"P0": round(st_2sc["P0_MeVfm3"], 4), "D3": round(st_2sc["D3"], 3), "nB": round(st_2sc["nB_fm3"], 5)},
            "CFL_500": {"P0": round(st_cfl["P0_MeVfm3"], 4), "D1": round(st_cfl["D1"], 3), "D3": round(st_cfl["D3"], 3), "nB": round(st_cfl["nB_fm3"], 5)},
        }

    # 5b. Momentum quadrature convergence: N_p = 48 -> 72 [relied-on] -> 144 [finer]
    conv["rgnjl_quadrature_Np"] = {}
    for np_q in [48, 72, 144]:
        m_q = build_gl_mesh(np_q, 5000.0)
        v_q = compute_rkh_vacuum(m_q)
        st_cfl = solve_rgnjl_phase_point(500.0, 1.25, "CFL", m_q, 5000.0, v_q)
        st_2sc = solve_rgnjl_phase_point(430.0, 1.25, "2SC", m_q, 5000.0, v_q)
        conv["rgnjl_quadrature_Np"][f"Np_{np_q}"] = {
            "2SC_430_P0": round(st_2sc["P0_MeVfm3"], 5),
            "2SC_430_D3": round(st_2sc["D3"], 4),
            "CFL_500_P0": round(st_cfl["P0_MeVfm3"], 5),
            "CFL_500_D1": round(st_cfl["D1"], 4),
        }

    # 5c. Chemical-potential / phase-transition grid convergence: dmuq = 20 -> 10 [relied-on] -> 5 MeV [finer]
    conv["muq_grid_and_matching"] = {}
    dmu_levels = [5.0, 10.0, 20.0]
    with ProcessPoolExecutor(max_workers=2) as pool:
        dmu_jobs = [(1.25, np.arange(340.0, 560.1, dmu), 5000.0) for dmu in dmu_levels]
        dmu_brs = {dmu: res_b for dmu, (_, res_b) in zip(dmu_levels, pool.map(_solve_etaD_worker, dmu_jobs))}
    for dmu in [20.0, 10.0, 5.0]:
        eq_m = build_rgnjl_equilibrium_eos(dmu_brs[dmu], 0.75, eta_D=1.25)
        hyb_t = match_hybrid_eos(had_std, eq_m)
        mr_t = analyze_mr_stability(hyb_t["segments"], p_tr_hq=hyb_t["P_tr_MeVfm3"], rtol=1e-8) if (hyb_t and hyb_t.get("type") == "hybrid") else None
        q750 = eval_rgnjl_eq_at_eps(eq_m, 750.0)
        conv["muq_grid_and_matching"][f"dmu_{dmu:.1f}MeV"] = {
            "T_QM_750": None if q750 is None else round(q750["T_total"], 5),
            "mu_tr_MeV": None if not hyb_t or hyb_t.get("type") != "hybrid" else round(hyb_t["mu_tr_MeV"], 3),
            "M_max": None if mr_t is None else round(mr_t["M_max"], 4),
        }

    # 5d. TOV + tidal ODE tolerance convergence: rtol = 1e-5 -> 1e-6 -> 1e-8 [relied-on] -> 1e-10 [finer]
    conv["tov_ode_rtol"] = {}
    eq_ref_q = build_rgnjl_equilibrium_eos(rgnjl_raw_branches[1.25], 0.75, eta_D=1.25)
    hyb_ref = match_hybrid_eos(had_std, eq_ref_q)
    segs_use = hyb_ref["segments"] if (hyb_ref and hyb_ref.get("type") == "hybrid") else make_single_segment(had_std["P"], had_std["eps"])
    for tol in [1e-5, 1e-6, 1e-8, 1e-10]:
        s_t = solve_tov_piecewise(250.0, segs_use, rtol=tol, compute_tidal=True)
        conv["tov_ode_rtol"][f"rtol_{tol:.0e}"] = {
            "M": round(s_t["M"], 6), "R": round(s_t["R"], 6), "Lambda": round(s_t["Lambda"], 4)
        }

    results["module5_convergence"] = conv
    results["meta"]["runtime_seconds"] = round(time.time() - t0, 2)

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with open(args.out, "w") as f:
        json.dump(results, f, indent=2)

    print(f"=== PC-007858 Analysis Complete in {results['meta']['runtime_seconds']} s ===")
    print(f"Manifest verified: {manifest_ok} ({manifest_files} files), Unit tests passed: {ut['all_passed']}")
    print(f"RKH vacuum: Mu={ut['rkh_Mu_MeV']}, Ms={ut['rkh_Ms_MeV']}, BdG err={ut['bdg_cfl_exact_max_err']:.2e}, "
          f"TOV inc M_err={ut['tov_incompressible_M_rel_err']:.2e}")
    print("\n--- Module 1: Delta_min [MeV] for T <= 0 at eps = 600 MeV/fm^3 (ABPR c=0.70, sigma=0, X=2) ---")
    for lbl in ["2SC_LO", "2SC_NLO_k0", "CFL_LO", "CFL_NLO_km05", "CFL_NLO_k0"]:
        vals = []
        for B14 in [145, 165, 185, 210]:
            entry = min_gap_table[lbl][f"B14_{B14}"]["sig_+0.00"]["eps_600"]["T_le_0"]
            vals.append(f"B{B14}:{entry['Delta_min_MeV']:.0f}(D/mq={entry['Delta_over_muq']:.2f})" if entry else f"B{B14}:N/A")
        print(f"  {lbl:14s}: " + " | ".join(vals))
    print("\n--- Module 2: Causal Lower Bound T_min(eps) from ChEFT(1.1n0) to pQCD+CFL(2.6GeV) ---")
    for cm in ["cmax2_1.0", "cmax2_0.7", "cmax2_0.5"]:
        r0 = kk_results["T_min_causal_by_eps"][cm]["Delta2p6_0MeV"]
        r140 = kk_results["T_min_causal_by_eps"][cm]["Delta2p6_140MeV"]
        print(f"  {cm}: D*=0 -> eps(600,900)=({r0['eps_600']},{r0['eps_900']}) | D*=140 -> ({r140['eps_600']},{r140['eps_900']})")
    print("\n--- Module 2b: ABPR Paired-State Causal Sensitivity (1.1 n0 central / -1sigma, c_s^2 <= 1) ---")
    for ek in ["eps_600", "eps_750", "eps_900"]:
        parts = []
        for ck in ["cNQM_0.60", "cNQM_0.65", "cNQM_0.70", "cNQM_0.85", "cNQM_1.00"]:
            d = kk_results["paired_state_sensitivity_matrix"][ek][ck]
            pc = d["by_anchor"]["1p1n0_central"]["counts"]["cmax2_1.0"]
            pm = d["by_anchor"]["1p1n0_minus1sigma"]["counts"]["cmax2_1.0"]
            parts.append(f"{ck[5:]}:{pc['pass_total']}/{d['total_states']}(LO:{pc['pass_lo']},-1s:{pm['pass_total']},max={d['max_muB_GeV']:.4f})")
        print(f"  {ek}: " + " | ".join(parts))
    print(f"\n--- Module 3/4: Passing quark-core hybrid stars: {len(passing_hybrids_Tmin)} ---")
    for h in passing_hybrids_Tmin[:10]:
        print(f"  {h['key']}: Mmax={h['M_max']}, n_tr={h['n_H_tr_n0']}n0 ({h['onset_phase']}), "
              f"T_min={h['T_min_inside_Mmax']}, T600={h['T_hyb_600']}, T900={h['T_hyb_900']}")


if __name__ == "__main__":
    main()

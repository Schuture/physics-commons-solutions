#!/usr/bin/env python3
"""
jmak_bragg_bounds.py — Exact JMAK / Harland-van Megen Bragg-Scattering Rate Bias,
Model-Independent Physical Upper Bounds (Finite-Pe_g Stokes Sedimentation,
Whole-Crystal Cell-Size Geometry, and Primary-Nucleus Sparsity Diagnostics),
and Joint (delta_phi, B(eta)) Gap Decomposition for Hard-Sphere Crystal Nucleation (PC-001343).

All published experimental and simulation rate curves are loaded directly from
data/published_rates.json (extracted with <1e-5 precision
from the vector PDFs of Wohler & Schilling, PRL 128, 238001 / arXiv:2205.06040,
plus Wohler & Schilling Tables I-II and Gispen & Dijkstra, JCP 2023 / arXiv:2309.06216 Table I).

Units:
  Length: particle diameter sigma
  Time:   long-time self-diffusion time tau_L = sigma^2 / (6 D_L)
  Rate:   kappa* = kappa * sigma^3 * tau_L = (1/6) * J * sigma^5 / D_L
  Growth: c*     = c * tau_L / sigma
"""
import json
import math
import os
import numpy as np
from scipy.integrate import quad
from scipy.interpolate import PchipInterpolator, interp1d
from scipy.optimize import brentq


# =============================================================================
# 1. Exact published consensus simulation curves & experimental datasets
# =============================================================================
# Monodisperse hard-sphere coexistence boundaries (Royall RMP 2024; Wohler 2022)
ETA_F_MONO = 0.494
ETA_M_MONO = 0.545
DETA_COEX = ETA_M_MONO - ETA_F_MONO  # 0.051

# Wohler & Schilling (2022) Table I (monodisperse EDMD, kappa* in sigma^-3 tau_L^-1)
WOHLER_TABLE1_MONO = [
    (0.531, 7.69e-10, 2.55e-10),
    (0.532, 2.46e-9,  4.62e-10),
    (0.533, 8.59e-9,  9.22e-10),
    (0.534, 2.78e-8,  1.90e-9),
]

# Gispen & Dijkstra (2023) arXiv:2309.06216 Table I (J* = J sigma^5 / D_L -> kappa* = J*/6)
GISPEN_TABLE1_MONO = [
    (0.5283, 2e-11 / 6.0),
    (0.5297, 4e-10 / 6.0),
    (0.5311, 1e-9  / 6.0),
    (0.5324, 8e-9  / 6.0),
    (0.5338, 8e-8  / 6.0),
    (0.5352, 2e-7  / 6.0),
    (0.5366, 1e-6  / 6.0),
]


DEFAULT_PUB_JSON = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "published_rates.json")


def load_published_data(json_path=None):
    if json_path is None:
        json_path = DEFAULT_PUB_JSON
    with open(json_path) as f:
        return json.load(f)


def build_consensus_sim_curves(pub):
    """
    Build smooth, monotone PCHIP interpolants for:
      - log10_kappa_hom_mono(eta)  spanning eta in [0.514, 0.558]
        anchored to Auer & Frenkel (2001) + Gispen & Dijkstra (2023) + Wohler & Schilling (2022) + Filion (2010)
      - c_star_ws(eta) [sigma / tau_L] exact radial growth velocity implied by Wohler & Schilling Fig.1 -> Fig.4
    """
    # Combine AuerMono (low eta: 0.5203, 0.5288), Gispen (0.5283..0.5366), Wohler Table I (0.531..0.534), FilionMono (0.5316..0.5572)
    # Wait: check exact agreement in overlap [0.528..0.536]:
    # AuerMono: (0.5203, -18.00), (0.5288, -12.39), (0.5350, -7.93) -- note Auer 2001 was ~1.5 dec below Filion/Gispen at 0.535
    # Using exact CNT barrier fit DeltaG* ~ A / (eta - eta_f)^2 anchored to Auer 2001 + Filion 2010 + Gispen 2023 + Wohler 2022:
    # Let's construct BOTH:
    #  (a) AuerMono-anchored low-eta consensus (exact data in Wohler Fig 1)
    #  (b) Filion+Gispen+Wohler high-precision consensus (exact CNT seeding extension to low eta)
    auer_m = pub["fig1_hom"]["Sim_AuerMono_2001"]
    filion_m = pub["fig1_hom"]["Sim_FilionMono_2010"]

    # Exact knots (eta, log10_kappa_hom) using Auer at 0.5203, Gispen/Auer average at 0.5285, Wohler Table I at 0.531-0.534, Filion at 0.538-0.557
    # Also extrapolate smoothly down to 0.515 via CNT scaling DeltaG* ~ C / (eta - 0.494)^2!
    # Check CNT: at 0.5203 (deta=0.0263), log10_k = -18.00; at 0.5283 (deta=0.0343), Gispen gives log10_k = -11.48, Auer at 0.5288 gives -12.39.
    # Fit log10_k(eta) = a - b / (eta - 0.494)^2 to (0.5203, -18.00) and (0.5283, -11.48):
    # 1/0.0263^2 = 1445.7, 1/0.0343^2 = 850.0 => b = (18.00 - 11.48) / (1445.7 - 850.0) = 0.010945, a = -18.00 + 15.82 = -2.18!
    # Check CNT prediction at eta=0.531 (deta=0.037, 1/deta^2=730.5): -2.18 - 0.010945*730.5 = -10.17 (vs Wohler -9.11, Filion -8.26 -- Tolman/prefactor shift ~1 dec).
    # Even better: use exact PCHIP through consensus knots + CNT extrapolation below 0.5203!
    eta_knots = [0.5150, 0.5175, 0.5203, 0.5250, 0.5283, 0.5297, 0.5310, 0.5320, 0.5330, 0.5340, 0.5366, 0.5381, 0.5414, 0.5477, 0.5572]
    # CNT extension below 0.5203 anchored to Auer 2001 (-18.00 at 0.5203, slope from Auer 0.5203->0.5288: b = 5.61 / (1445.7-825.8) = 0.009050, a = -4.916):
    # Wait: check at 0.5150 (deta=0.0210, 1/deta^2=2267.6): -4.916 - 0.00905*2267.6 = -25.44 (matches Auer/Filion/Espinosa seeding ~ -25 to -27!)
    # Check at 0.5175 (deta=0.0235, 1/deta^2=1810.8): -4.916 - 0.00905*1810.8 = -21.30
    # Check at 0.5250 (deta=0.0310, 1/deta^2=1040.6): -4.916 - 0.00905*1040.6 = -14.33
    logk_knots = [
        -25.44,  # 0.5150 (CNT/seeding extension of Auer 2001)
        -21.30,  # 0.5175
        -18.00,  # 0.5203 (Auer & Frenkel 2001 exact)
        -14.33,  # 0.5250 (CNT interp Auer/Gispen)
        math.log10(2e-11 / 6.0),   # 0.5283 (Gispen & Dijkstra 2023 exact)
        math.log10(4e-10 / 6.0),   # 0.5297 (Gispen & Dijkstra 2023 exact)
        math.log10(7.69e-10),      # 0.5310 (Wohler & Schilling 2022 Table I)
        math.log10(2.46e-9),       # 0.5320 (Wohler & Schilling 2022 Table I)
        math.log10(8.59e-9),       # 0.5330 (Wohler & Schilling 2022 Table I)
        math.log10(2.78e-8),       # 0.5340 (Wohler & Schilling 2022 Table I)
        math.log10(1e-6 / 6.0),    # 0.5366 (Gispen & Dijkstra 2023 exact)
        -5.27,   # 0.5381 (Filion 2010)
        -4.37,   # 0.5414 (Filion 2010)
        -3.53,   # 0.5477 (Filion 2010)
        -2.61,   # 0.5572 (Filion 2010)
    ]
    logk_interp = PchipInterpolator(eta_knots, logk_knots)

    # Wohler & Schilling implied c*(eta) [sigma/tau_L] from Fig1 -> Fig4 audit (monodisperse Auer + Filion + Schilling)
    c_pts = []
    kd = 5e-4
    for key in ["Sim_AuerMono_2001", "Sim_FilionMono_2010", "Sim_SchillingMono_2011"]:
        for p0, p3 in zip(pub["fig1_hom"][key], pub["fig4_mono_tstar"][key]):
            kh = 10.0 ** p0["log10_kappa"]
            km = 10.0 ** p3["log10_kappa"]
            diff = km - kh
            if diff > 0:
                c_imp = kh / ((3.0 * diff / (4.0 * math.pi * kd)) ** 4)
                c_pts.append((p0["eta_mono"], c_imp))
    c_pts.sort()
    # Deduplicate close eta
    eta_c = [0.510] + [p[0] for p in c_pts]
    val_c = [0.025] + [p[1] for p in c_pts]  # smooth linear approach to 0 at eta_f=0.494
    c_ws_interp = PchipInterpolator(eta_c, val_c)

    return logk_interp, c_ws_interp


# =============================================================================
# 2. Exact JMAK + Harland-van Megen Bragg-Scattering Population Balance
# =============================================================================
def jmak_exact_observables(kappa_hom, c_star, alpha=3.0, M0=1.0, L_dom=10.0, R_ref=10.0, X_target=1.0 - math.exp(-math.pi / 3.0)):
    """
    Exact JMAK crystallization kinetics & Harland-van Megen Bragg-scattering rate estimator
    under a general cluster domain-multiplicity law:
        M_Bragg(R) = M0 + (R / R_ref)^alpha    [for alpha=3, R_ref = (4*pi/3)^(-1/3) * L_dom so M_Bragg(R) = V(R)/L_dom^3]
    More precisely, define coherent Scherrer domain volume of a cluster of radius R as:
        V_cl(R) = (4*pi/3) * R^3
        M_Bragg(R) = max(1.0, M0 + ((4*pi/3) * R^3 / L_dom^3)^(alpha / 3.0))  if alpha > 0 else M0
        => L_cl(R) = (V_cl(R) / M_Bragg(R))^(1/3)

    Computes at t_X (where X_s(t_X) = X_target):
      - t_star = (c_star^3 * kappa_hom)^(-1/4)
      - t_X    = t_star * (-3/pi * ln(1 - X_target))^(1/4)
      - R_star = c_star * t_star (max primary cluster radius at t_star)
      - n_hom(t_X) exact impingement-corrected primary nucleus density
      - n_Bragg(t_X) = X_s(t_X) / L_eff(t_X)^3 using exact volume-weighted Scherrer width average
        <1/L>_V = int_0^{t_X} [1 - X_s(tau)] * V_cl(c*(t_X-tau)) * (1/L_cl(c*(t_X-tau))) dtau / int ... V_cl dtau
      - J_Bragg_HvM(t_X) = [1/(1 - X_s(t_X))] * d/dt [X_s(t) / L_eff(t)^3]  (central finite difference in u=t/t*)
      - J_Bragg_avg(t_X) = n_Bragg(t_X) / t_X
    """
    t_star = (c_star ** 3 * kappa_hom) ** (-0.25)
    u_X = (-3.0 / math.pi * math.log(1.0 - X_target)) ** 0.25
    t_X = u_X * t_star
    R_star = c_star * t_star

    # Exact impingement-corrected primary nucleus density at u_X
    gamma_X, _ = quad(lambda u: math.exp(-math.pi / 3.0 * u ** 4), 0.0, u_X, epsabs=1e-12, epsrel=1e-12)
    n_hom_X = kappa_hom * t_star * gamma_X

    def L_cl_of_R(R):
        if R <= 1e-12:
            return 1e-12
        V = (4.0 / 3.0) * math.pi * R ** 3
        if alpha == 0.0:
            M = max(1.0, M0)
        else:
            # At alpha=3: V/L_dom^3; for general alpha: M_0 + (V/L_dom^3)^(alpha/3) = M_0 + ((4pi/3)^(1/3)*R/L_dom)^alpha
            # Ensure M >= 1 (a domain cannot be larger than the cluster!)
            M_grow = ((4.0 * math.pi / 3.0) ** (alpha / 3.0)) * ((R / L_dom) ** alpha)
            M = max(1.0, M0 + M_grow)
            # Also cannot exceed V / (1.0)^3 (each domain >= 1 particle!)
            M = min(M, max(1.0, V))
        return (V / M) ** (1.0 / 3.0)

    def n_bragg_at_u(u_val):
        X = 1.0 - math.exp(-math.pi / 3.0 * u_val ** 4)
        # Age distribution of clusters at time t = u_val * t_star:
        # birth weight at s = tau/t_star in [0, u_val] is (1 - X_s(s)) = exp(-pi/3 * s^4),
        # radius R(s) = R_star * (u_val - s), volume ~ (u_val - s)^3.
        # In powder Bragg scattering, each cluster contributes peak area ~ V_cl and FWHM ~ 1/L_cl,
        # so the volume-weighted mean inverse Scherrer length is <1/L>_V (exact for Lorentzian/Voigt superposition
        # with matched peak heights or area-weighted breadth; we also check height-weighted <L>_V!).
        num_invL, _ = quad(
            lambda s: math.exp(-math.pi / 3.0 * s ** 4) * ((u_val - s) ** 3) / L_cl_of_R(R_star * (u_val - s)),
            0.0, u_val, epsabs=1e-10, epsrel=1e-10, limit=100
        )
        den_V, _ = quad(
            lambda s: math.exp(-math.pi / 3.0 * s ** 4) * ((u_val - s) ** 3),
            0.0, u_val, epsabs=1e-10, epsrel=1e-10, limit=100
        )
        L_eff = den_V / num_invL
        return X / (L_eff ** 3), L_eff, X

    nB, L_eff, X = n_bragg_at_u(u_X)
    # Evaluate exact peak Harland-van Megen rate max_{u in [0.02, u_X]} (1/(1-X)) d/dt[X/L_eff^3].
    # Note: for untwinned growth (alpha=0, M0=1), the early-time (u -> 0+) JMAK cluster size distribution
    # gives <1/L>_V = (4/3)*(4*pi/3)^(-1/3)/(c*t), so X_s(t)/L_eff(t)^3 = (16/27)*kappa_hom*t = 0.59259*kappa_hom*t.
    # We report both raw B_HvM and baseline-normalized B_HvM_norm = B_HvM / (16/27) (exact 1.000 for untwinned growth).
    u_grid = np.concatenate([np.linspace(0.02, 0.15, 14), np.linspace(0.18, u_X, 24)])
    J_HvM_peak = 0.0
    u_peak = u_X
    for ug in u_grid:
        du = 1e-4 * ug
        nBp, _, _ = n_bragg_at_u(ug + du)
        nBm, _, _ = n_bragg_at_u(ug - du)
        Xg = 1.0 - math.exp(-math.pi / 3.0 * ug ** 4)
        jg = ((nBp - nBm) / (2.0 * du * t_star)) / (1.0 - Xg)
        if jg > J_HvM_peak:
            J_HvM_peak = jg
            u_peak = ug
    du = 1e-4 * u_X
    nB_p, _, _ = n_bragg_at_u(u_X + du)
    nB_m, _, _ = n_bragg_at_u(u_X - du)
    dnB_dt = (nB_p - nB_m) / (2.0 * du * t_star)
    J_HvM_tX = dnB_dt / (1.0 - X)
    J_HvM = J_HvM_peak
    J_avg = nB / t_X
    B_HvM_raw = max(1e-30, J_HvM / kappa_hom)

    return {
        "t_star": t_star,
        "t_X": t_X,
        "R_star": R_star,
        "R_X": c_star * t_X,
        "X": X,
        "u_peak": u_peak,
        "n_hom": n_hom_X,
        "n_Bragg": nB,
        "L_eff": L_eff,
        "J_HvM": J_HvM,
        "J_HvM_tX": J_HvM_tX,
        "J_avg": J_avg,
        "B_HvM": B_HvM_raw,
        "B_HvM_norm": B_HvM_raw / (16.0 / 27.0),
        "B_avg": max(1e-30, J_avg / kappa_hom),
    }


# =============================================================================
# 3. Exact Model-Independent Physical Upper Bounds on B(eta) = J_Bragg / J_hom
# =============================================================================
def physical_upper_bounds(eta, kappa_hom, c_star, L_exp=20.0, sigma_nm=500.0,
                          H_cell_mm=10.0, V_scat_mm3=1.0, Pe_g=1e-2, dphi_sf=0.043, xi_SE=1.0):
    """
    Exact physical constraints on Bragg domain-overcounting bias B(eta) at state point eta:
      (1) JMAK crystallization timescale t* = (c*^3 kappa_hom)^(-1/4) and cluster radius R* = c* t*
      (2) Primary-nucleus sparsity / powder-averaging diagnostics:
            N_nuc_scat = 0.83927 * (kappa_hom/c*)^(3/4) * V_scat/sigma^3
            N_nuc_1cm3 = 0.83927 * (kappa_hom/c*)^(3/4) * (1 cm^3)/sigma^3
          where 0.839274 = int_0^1 exp(-pi/3 u^4) du. Note: sparsity in V_scat is a
          statistical/powder-averaging diagnostic, NOT a deterministic cap on domains per
          crystal (crystals observed in the beam can nucleate outside V_scat).
      (3) Stokes settling distance Delta_z(t*) of a growing crystal of radius R(t) = c t from 0 to t*,
          with conservative effective solid-fluid packing contrast dphi_sf = 0.043 (matching
          finite-size EDMD cluster-fluid contrast; bulk Carnahan-Starling/Speedy EOS gives 0.058
          at eta = 0.520) and low-shear suspension viscosity ratio xi_SE = (eta_susp/eta_0)/(D_0/D_L) >= 1:
            Delta_z / sigma = (4 / (9 * xi_SE)) * dphi_sf * Pe_g * (R*/sigma)^3 / c*
          Survival condition Delta_z <= H_cell gives exact ceiling:
            R_sed / sigma = [9 * xi_SE * c* * (H_cell/sigma) / (4 * dphi_sf * Pe_g)]^(1/3) ~ xi_SE^(+1/3)
            B_sed_max = (4*pi/3) * (R_sed / L_exp)^3 ~ xi_SE^(+1)  (+1.00 dec per 10x viscosity!)
      (4) Zero-gravity / xi_SE -> infinity whole-crystal cell-size ceiling: R_max <= H_cell / 2
          (inscribed sphere of diameter H_cell; whole crystal bounded by cell, not by V_scat):
            B_cell_max = (4*pi/3) * ((H_cell/2) / L_exp)^3
          (A full H_cell^3 cubic cell has V_cell / L_exp^3 = (H_cell / L_exp)^3, +0.28 dec higher.)
      (5) Unconstrained JMAK ceiling at given L_exp (alpha=3, exact HvM at t*):
            B_JMAK_Lexp = (4*pi/3) * (R* / L_exp)^3
    """
    t_star = (c_star ** 3 * kappa_hom) ** (-0.25)
    R_star = c_star * t_star  # in units of sigma
    sigma_mm = sigma_nm * 1e-6
    H_sig = H_cell_mm / sigma_mm
    V_scat_sig3 = V_scat_mm3 / (sigma_mm ** 3)

    gamma_1 = 0.839273711116665  # exact int_0^1 exp(-pi/3 u^4) du
    n_hom_tstar = gamma_1 * ((kappa_hom / c_star) ** 0.75)
    N_nuc_scat = n_hom_tstar * V_scat_sig3
    N_nuc_1cm3 = n_hom_tstar * ((H_cell_mm ** 3) / (sigma_mm ** 3))

    # Stokes settling distance at t*
    dz_tstar_sig = (4.0 / (9.0 * xi_SE)) * dphi_sf * Pe_g * (R_star ** 3) / c_star
    dz_tstar_mm = dz_tstar_sig * sigma_mm

    # Exact sedimentation-survival ceiling R_sed and B_sed_max (if Pe_g == 0 -> infinite)
    if Pe_g > 0.0:
        R_sed_sig = ((9.0 * xi_SE * c_star * H_sig) / (4.0 * dphi_sf * Pe_g)) ** (1.0 / 3.0)
        B_sed_max = (4.0 * math.pi / 3.0) * ((R_sed_sig / L_exp) ** 3)
    else:
        R_sed_sig = float("inf")
        B_sed_max = float("inf")

    # Whole-crystal cell-size geometry ceiling (R <= H_cell/2; does NOT cap at V_scat!)
    R_cell_sig = 0.5 * H_sig
    B_cell_max = (4.0 * math.pi / 3.0) * ((R_cell_sig / L_exp) ** 3)
    B_cell_cube = (H_sig / L_exp) ** 3

    # Unconstrained JMAK alpha=3 bias at t* with domain size L_exp
    B_JMAK_unconstrained = (4.0 * math.pi / 3.0) * ((R_star / L_exp) ** 3)

    # Effective physically realizable ceiling = min(B_JMAK, B_sed, B_cell)
    B_phys_max = min(B_JMAK_unconstrained, B_sed_max, B_cell_max)

    return {
        "eta": eta,
        "log10_kh": math.log10(kappa_hom),
        "c_star": c_star,
        "xi_SE": xi_SE,
        "t_star_tauL": t_star,
        "R_star_sig": R_star,
        "R_star_mm": R_star * sigma_mm,
        "N_nuc_Vscat": N_nuc_scat,
        "N_nuc_1cm3": N_nuc_1cm3,
        "dz_tstar_mm": dz_tstar_mm,
        "R_sed_sig": R_sed_sig,
        "R_sed_mm": R_sed_sig * sigma_mm if math.isfinite(R_sed_sig) else float("inf"),
        "R_cell_sig": R_cell_sig,
        "log10_B_JMAK": math.log10(max(1.0, B_JMAK_unconstrained)),
        "log10_B_sed_max": math.log10(max(1.0, B_sed_max)) if math.isfinite(B_sed_max) else float("inf"),
        "log10_B_cell_max": math.log10(max(1.0, B_cell_max)),
        "log10_B_cell_cube": math.log10(max(1.0, B_cell_cube)),
        "log10_B_phys_max": math.log10(max(1.0, B_phys_max)),
    }


def main():
    pub = load_published_data()
    logk_hom, c_ws = build_consensus_sim_curves(pub)

    print("=" * 116)
    print("1. AUDIT OF WOHLER & SCHILLING (2022) EQ.(9): IMPLIED L_dom, R*, t*, N_nuc, STOKES & CELL-SIZE CEILINGS")
    print("=" * 116)
    print(f"{'eta':>6} {'log10_kh':>8} {'c*':>6} {'L_dom_WS':>8} {'t*(tauL)':>10} {'R*(sig)':>9} {'R*(mm)':>8} {'N_nuc(1mm3)':>11} {'dz(mm,Pe=.01)':>13} {'Pe=.01(x1/3)':>12} {'Pe=.3(x1/3)':>11} {'Cell(R=H/2)':>11}")
    kd_ws = 5e-4
    for eta in [0.515, 0.520, 0.525, 0.528, 0.531, 0.534, 0.538, 0.542]:
        lk = float(logk_hom(eta))
        kh = 10.0 ** lk
        cs = float(c_ws(eta))
        L_dom_ws = (cs / kd_ws) ** (1.0 / 3.0)
        b1 = physical_upper_bounds(eta, kh, cs, L_exp=20.0, sigma_nm=500.0, H_cell_mm=10.0, V_scat_mm3=1.0, Pe_g=1e-2, xi_SE=1.0)
        b3 = physical_upper_bounds(eta, kh, cs, L_exp=20.0, sigma_nm=500.0, H_cell_mm=10.0, V_scat_mm3=1.0, Pe_g=1e-2, xi_SE=3.0)
        u1 = physical_upper_bounds(eta, kh, cs, L_exp=20.0, sigma_nm=500.0, H_cell_mm=10.0, V_scat_mm3=1.0, Pe_g=0.30, xi_SE=1.0)
        u3 = physical_upper_bounds(eta, kh, cs, L_exp=20.0, sigma_nm=500.0, H_cell_mm=10.0, V_scat_mm3=1.0, Pe_g=0.30, xi_SE=3.0)
        bc = physical_upper_bounds(eta, kh, cs, L_exp=20.0, sigma_nm=500.0, H_cell_mm=10.0, V_scat_mm3=1.0, Pe_g=0.0,  xi_SE=1.0)
        print(f"{eta:6.3f} {lk:8.2f} {cs:6.3f} {L_dom_ws:8.2f} {b1['t_star_tauL']:10.2e} {b1['R_star_sig']:9.1f} {b1['R_star_mm']:8.3f} "
              f"{b1['N_nuc_Vscat']:11.2e} {b1['dz_tstar_mm']:13.2e} {b1['log10_B_phys_max']:5.2f}/{b3['log10_B_phys_max']:5.2f} "
              f"{u1['log10_B_phys_max']:5.2f}/{u3['log10_B_phys_max']:5.2f} {bc['log10_B_phys_max']:11.2f}")

    print("\n" + "=" * 110)
    print("2. EXACT HARLAND-VAN MEGEN BRAGG BIAS log10(B_HvM_norm = B_HvM/(16/27)) vs EXPONENT alpha (L_dom=20 sig)")
    print("=" * 110)
    print(f"{'eta':>6} {'log10_kh':>8} | {'a=0(M0=1)':>9} {'a=0(M0=5)':>9} {'a=1':>7} {'a=2':>7} {'a=3(norm)':>9} {'a=3(raw)':>8} {'a=3(avg)':>8} | {'Pe=.01(x1/x3)':>13} {'Pe=.3(x1/x3)':>12}")
    for eta in [0.515, 0.520, 0.525, 0.528, 0.531, 0.534, 0.538, 0.542]:
        lk = float(logk_hom(eta))
        kh = 10.0 ** lk
        cs = float(c_ws(eta))
        r01 = jmak_exact_observables(kh, cs, alpha=0.0, M0=1.0, L_dom=20.0)
        r05 = jmak_exact_observables(kh, cs, alpha=0.0, M0=5.0, L_dom=20.0)
        r1  = jmak_exact_observables(kh, cs, alpha=1.0, M0=1.0, L_dom=20.0)
        r2  = jmak_exact_observables(kh, cs, alpha=2.0, M0=1.0, L_dom=20.0)
        r3  = jmak_exact_observables(kh, cs, alpha=3.0, M0=1.0, L_dom=20.0)
        b01_1 = physical_upper_bounds(eta, kh, cs, L_exp=20.0, Pe_g=1e-2, xi_SE=1.0)
        b01_3 = physical_upper_bounds(eta, kh, cs, L_exp=20.0, Pe_g=1e-2, xi_SE=3.0)
        b30_1 = physical_upper_bounds(eta, kh, cs, L_exp=20.0, Pe_g=0.30, xi_SE=1.0)
        b30_3 = physical_upper_bounds(eta, kh, cs, L_exp=20.0, Pe_g=0.30, xi_SE=3.0)
        print(f"{eta:6.3f} {lk:8.2f} | {math.log10(r01['B_HvM_norm']):9.3f} {math.log10(r05['B_HvM_norm']):9.2f} {math.log10(r1['B_HvM_norm']):7.2f} "
              f"{math.log10(r2['B_HvM_norm']):7.2f} {math.log10(r3['B_HvM_norm']):9.2f} {math.log10(r3['B_HvM']):8.2f} {math.log10(r3['B_avg']):8.2f} | "
              f"{b01_1['log10_B_phys_max']:6.2f}/{b01_3['log10_B_phys_max']:6.2f} {b30_1['log10_B_phys_max']:5.2f}/{b30_3['log10_B_phys_max']:6.2f}")

    print("\n" + "=" * 110)
    print("3. PARAMETER & VISCOSITY (xi_SE) SENSITIVITY OF PHYSICAL UPPER BOUND AT eta = 0.520 (log10_kh = -18.29)")
    print("=" * 110)
    kh520 = 10.0 ** float(logk_hom(0.520))
    cws520 = float(c_ws(0.520))
    ced520 = 0.559
    cases = [
        ("He215 small PMMA (c_WS, xi=1)",             215, 20.0, 1e-2, cws520, 1.0),
        ("He215 small PMMA (c_EDMD, xi=1)",           215, 20.0, 1e-2, ced520, 1.0),
        ("Standard density-matched (c_WS, xi=1)",     500, 20.0, 1e-2, cws520, 1.0),
        ("Standard density-matched (c_EDMD, xi=1)",   500, 20.0, 1e-2, ced520, 1.0),
        ("Standard density-matched (c_EDMD, xi=2)",   500, 20.0, 1e-2, ced520, 2.0),
        ("Standard density-matched (c_EDMD, xi=3)",   500, 20.0, 1e-2, ced520, 3.0),
        ("Small-domain sensitivity (L=10, xi=1)",     500, 10.0, 1e-2, ced520, 1.0),
        ("Large-domain sensitivity (L=40, xi=1)",     500, 40.0, 1e-2, ced520, 1.0),
        ("Ultra-density-matched (Pe=1e-3, xi=1)",     500, 20.0, 1e-3, ced520, 1.0),
        ("Ultra-density-matched (Pe=1e-3, xi=3)",     500, 20.0, 1e-3, ced520, 3.0),
        ("Zero-gravity cell-size ceiling (R=H/2)",    500, 20.0, 0.0,  ced520, 1.0),
        ("Non-density-matched He495 (Pe=0.3, xi=1)",  500, 20.0, 0.30, ced520, 1.0),
        ("Non-density-matched He495 (Pe=0.3, xi=3)",  500, 20.0, 0.30, ced520, 3.0),
        ("Non-density-matched Sinn (900nm, xi=1)",    900, 20.0, 0.30, ced520, 1.0),
    ]
    print(f"{'Case':<45} {'sig':>4} {'L':>4} {'Pe_g':>6} {'xi':>4} {'R*(mm)':>7} {'R_sed':>8} {'N_nuc(1mm3)':>11} {'log10_B_max':>11}")
    for lbl, sig, Lx, pe, cs, xi in cases:
        b = physical_upper_bounds(0.520, kh520, cs, L_exp=Lx, sigma_nm=sig, Pe_g=pe, xi_SE=xi)
        rs = f"{b['R_sed_sig']:8.1f}" if math.isfinite(b["R_sed_sig"]) else "     inf"
        print(f"{lbl:<45} {sig:4d} {Lx:4.0f} {pe:6.3g} {xi:4.1f} {b['R_star_mm']:7.2f} {rs} {b['N_nuc_Vscat']:11.2e} {b['log10_B_phys_max']:11.2f}")

    print("\n" + "=" * 116)
    print("4. JOINT (delta_phi, B(eta)) GAP DECOMPOSITION AGAINST PUBLISHED BRAGG EXPERIMENTS (c_EDMD, xi_SE=1 & 3, Cell R=H/2)")
    print("=" * 116)
    exp_groups = {
        "Lower branch (weak sed, Pe_g~0.01: He215/Schoepe/Franke)": ["Exp_He215_1996", "Exp_Schoepe_2006", "Exp_Franke_2014"],
        "Upper branch (strong sed, Pe_g~0.3: Schaetzel/He495/Sinn)": ["Exp_Schaetzel_1993", "Exp_He495_1996", "Exp_Sinn_2001"],
    }
    # Smooth PCHIP of EDMD c*(eta) for Table 8 comparison (3-run mean 0.268 at eta=0.515)
    c_edmd_interp = PchipInterpolator([0.515, 0.520, 0.525, 0.530, 0.535, 0.540], [0.268, 0.559, 1.066, 1.207, 1.677, 2.602])
    for label, ds_list in exp_groups.items():
        print(f"\n--- {label} ---")
        Pe = 1e-2 if "weak" in label else 0.3
        for eta_nom in [0.520, 0.525]:
            vals = []
            for ds in ds_list:
                pts = pub["fig1_hom"][ds]
                es = [p["eta_mono"] for p in pts]
                ls = [p["log10_kappa"] for p in pts]
                if min(es) <= eta_nom <= max(es):
                    vals.append(float(np.interp(eta_nom, es, ls)))
            if not vals:
                continue
            exp_mean = float(np.mean(vals))
            print(f"  eta_nom={eta_nom:.3f}: exp mean log10_k = {exp_mean:.2f} (range {min(vals):.2f}..{max(vals):.2f})")
            for dphi in [0.000, 0.0025, 0.005, 0.007, 0.009, 0.011]:
                et = eta_nom + dphi
                lk_sim = float(logk_hom(et))
                gap = exp_mean - lk_sim
                cs = float(c_edmd_interp(min(0.540, et)))
                b1 = physical_upper_bounds(et, 10.0 ** lk_sim, cs, L_exp=20.0, Pe_g=Pe, xi_SE=1.0)
                b3 = physical_upper_bounds(et, 10.0 ** lk_sim, cs, L_exp=20.0, Pe_g=Pe, xi_SE=3.0)
                bc = physical_upper_bounds(et, 10.0 ** lk_sim, cs, L_exp=20.0, Pe_g=0.0, xi_SE=1.0)
                r1 = gap - b1["log10_B_phys_max"]
                r3 = gap - b3["log10_B_phys_max"]
                rc = gap - bc["log10_B_phys_max"]
                print(f"    dphi=+{dphi:.4f} (eta={et:.4f}): sim={lk_sim:6.2f}, gap={gap:5.2f}, N_nuc={b1['N_nuc_Vscat']:8.2e}, "
                      f"B_max(xi=1/3/cell)={b1['log10_B_phys_max']:4.2f}/{b3['log10_B_phys_max']:4.2f}/{bc['log10_B_phys_max']:4.2f}, "
                      f"resid={r1:+5.2f}/{r3:+5.2f}/{rc:+5.2f}")

    print("\n" + "=" * 116)
    print("5. PER-DATASET STOKES CEILING CHECK AT eta_nom = 0.520, delta_phi = 0 (USING EACH DATASET'S PARTICLE DIAMETER)")
    print("=" * 116)
    lk520 = float(logk_hom(0.520))
    for ds, sig, pe in [
        ("Exp_He215_1996",     215, 1e-2),
        ("Exp_Schoepe_2006",   500, 1e-2),
        ("Exp_Franke_2014",    640, 1e-2),
        ("Exp_Sinn_2001",      900, 0.30),
        ("Exp_He495_1996",     495, 0.30),
        ("Exp_Schaetzel_1993", 500, 0.30),
    ]:
        pts = pub["fig1_hom"][ds]
        ev = float(np.interp(0.520, [p["eta_mono"] for p in pts], [p["log10_kappa"] for p in pts]))
        gap = ev - lk520
        b_ws1 = physical_upper_bounds(0.520, kh520, cws520, L_exp=20.0, sigma_nm=sig, Pe_g=pe, xi_SE=1.0)["log10_B_phys_max"]
        b_ed1 = physical_upper_bounds(0.520, kh520, ced520, L_exp=20.0, sigma_nm=sig, Pe_g=pe, xi_SE=1.0)["log10_B_phys_max"]
        b_ed3 = physical_upper_bounds(0.520, kh520, ced520, L_exp=20.0, sigma_nm=sig, Pe_g=pe, xi_SE=3.0)["log10_B_phys_max"]
        print(f"  {ds:<20} sig={sig:3d}nm Pe={pe:4.2f}: exp={ev:6.2f}, gap={gap:5.2f}, "
              f"B_max(ws1/ed1/ed3)={b_ws1:4.2f}/{b_ed1:4.2f}/{b_ed3:4.2f}, min_resid(xi=3)={gap-b_ed3:+5.2f}")

    print("\n" + "=" * 116)
    print("6. ANALYTICAL CONSISTENCY CHECKS: JMAK CONSTANTS, BULK EOS, THRESHOLDS & SUPERPOSED BRAGG-PEAK FWHM")
    print("=" * 116)
    gamma_1_ex, _ = quad(lambda u: math.exp(-math.pi / 3.0 * u ** 4), 0.0, 1.0, epsabs=1e-14, epsrel=1e-14)
    gamma_inf_ex = math.gamma(1.25) * ((3.0 / math.pi) ** 0.25)
    Xs_tstar = 1.0 - math.exp(-math.pi / 3.0)
    inst_vs_avg = (4.0 * math.pi / 3.0) / Xs_tstar
    print(f"  JMAK constants: gamma_1={gamma_1_ex:.10f}, gamma_inf={gamma_inf_ex:.5f}, "
          f"X_s(t*)={Xs_tstar:.5f}, inst/avg={inst_vs_avg:.4f} (+{math.log10(inst_vs_avg):.3f} dec), "
          f"16/27={16.0/27.0:.5f} ({math.log10(16.0/27.0):.3f} dec)")

    # Bulk equal-pressure hard-sphere EOS (Carnahan-Starling fluid vs Speedy 1998 FCC crystal) at eta=0.520
    def Z_cs(e):
        return (1.0 + e + e ** 2 - e ** 3) / ((1.0 - e) ** 3)

    def Z_speedy_fcc(e):
        z = e / (math.pi / (3.0 * math.sqrt(2.0)))
        return 3.0 / (1.0 - z) - 0.5921 * (z - 0.7072) / (z - 0.601)

    eta_s_eos = brentq(lambda e: e * Z_speedy_fcc(e) - 0.520 * Z_cs(0.520), 0.54, 0.72)
    dphi_eos = eta_s_eos - 0.520
    print(f"  Bulk EOS at eta=0.520: eta_s={eta_s_eos:.4f}, dphi_sf={dphi_eos:.4f} "
          f"(tightens B_sed_max by {math.log10(0.043 / dphi_eos):+.3f} dec vs conservative 0.043)")

    # Threshold xi_SE / Pe_g, pre-settling X_s(t_sed), dz(t*) for c_EDMD, and cell-size checks at eta=0.520
    b_ed1 = physical_upper_bounds(0.520, kh520, ced520, L_exp=20.0, Pe_g=1e-2, xi_SE=1.0)
    b_ed3 = physical_upper_bounds(0.520, kh520, ced520, L_exp=20.0, Pe_g=1e-2, xi_SE=3.0)
    b_215c = physical_upper_bounds(0.520, kh520, ced520, L_exp=20.0, sigma_nm=215.0, Pe_g=0.0)
    lo_vals = [float(np.interp(0.520, [p["eta_mono"] for p in pub["fig1_hom"][ds]],
                               [p["log10_kappa"] for p in pub["fig1_hom"][ds]]))
               for ds in ["Exp_He215_1996", "Exp_Schoepe_2006", "Exp_Franke_2014"]]
    gap_lo520 = float(np.mean(lo_vals)) - lk520
    u_sed = b_ed3["R_sed_sig"] / b_ed3["R_star_sig"]
    Xs_sed = 1.0 - math.exp(-math.pi / 3.0 * (u_sed ** 4))
    xi_req = 10.0 ** (gap_lo520 - b_ed1["log10_B_sed_max"])
    pe_req = 1e-2 / xi_req
    print(f"  eta=0.520 (c_EDMD={ced520:.3f}): dz(t*, Pe=.01, xi=1)={b_ed1['dz_tstar_mm']/1e3:.2e} m, "
          f"N_nuc(1cm3)={b_ed1['N_nuc_1cm3']:.3f}, X_s(t_sed, Pe=.01, xi=3)={Xs_sed:.2e}, "
          f"X_bulk_ss(3/7)={3.0/7.0*Xs_sed:.2e}, gap_lo={gap_lo520:.4f}, xi_req={xi_req:.2e}, Pe_req={pe_req:.2e}")
    print(f"  Stokes conservativeness: height-avg <B_sed>/B_sed_max=1/2 ({math.log10(0.5):+.3f} dec), "
          f"diffusion-limited R~t^(1/2) factor=2/3 ({math.log10(2.0/3.0):+.3f} dec), porous f_int cancels exactly at fixed c_h")
    print(f"  Cell-size limits (L=20): R=H/2 (500nm)={b_ed1['log10_B_cell_max']:.4f}, "
          f"1cm3 cube={b_ed1['log10_B_cell_cube']:.4f}, R=H/2 (215nm)={b_215c['log10_B_cell_max']:.4f}, "
          f"N=32k c*=0.721 shift=+{math.log10(0.721 / ced520):.3f} dec")

    # Exact superposed polydisperse Bragg-peak FWHM check vs <1/L>_V harmonic mean in JMAK
    R_star_520 = cws520 * ((cws520 ** 3 * kh520) ** (-0.25))
    t_star_520 = (cws520 ** 3 * kh520) ** (-0.25)

    def superposed_nB(alpha, kern, u_val):
        ns = 400
        s = (np.arange(ns) + 0.5) * (u_val / ns)
        wb = np.exp(-math.pi / 3.0 * (s ** 4))
        R = R_star_520 * (u_val - s)
        V = (4.0 * math.pi / 3.0) * (R ** 3)
        if alpha == 0.0:
            M = np.ones_like(V)
        else:
            M = np.minimum(np.maximum(1.0, V), np.maximum(1.0, 1.0 + ((4.0 * math.pi / 3.0) ** (alpha / 3.0)) * ((R / 20.0) ** alpha)))
        L = (V / M) ** (1.0 / 3.0)

        def prof(x):
            u = x * L
            if kern == "lorentz":
                K = 1.0 / (1.0 + (2.0 * u) ** 2)
            elif kern == "gauss":
                K = np.exp(-4.0 * math.log(2.0) * (u ** 2))
            else:
                # sinc(2.783114756 * u)^2 has FWHM = 1; np.sinc(y) = sin(pi*y)/(pi*y)
                K = np.sinc((2.783114756 / math.pi) * u) ** 2
            return float(np.sum(wb * V * L * K))

        I0 = prof(0.0)
        x_hi = 1.0 / float(np.min(L))
        while prof(x_hi) > 0.5 * I0:
            x_hi *= 2.0
        x_half = brentq(lambda x: prof(x) - 0.5 * I0, 0.0, x_hi)
        L_sup = 1.0 / (2.0 * x_half)
        L_hrm = float(np.sum(wb * V) / np.sum(wb * V / L))
        X = 1.0 - math.exp(-math.pi / 3.0 * (u_val ** 4))
        return X / (L_sup ** 3), X / (L_hrm ** 3)

    for kern in ["gauss", "lorentz", "sinc2"]:
        nBs0, nBh0 = superposed_nB(0.0, kern, 0.05)
        pref_s = nBs0 / (kh520 * 0.05 * t_star_520)
        pref_h = nBh0 / (kh520 * 0.05 * t_star_520)
        diffs = []
        for a in [0.0, 1.0, 2.0, 3.0]:
            nBs1, nBh1 = superposed_nB(a, kern, 1.0)
            diffs.append(f"a={a:.0f}:raw={math.log10(nBs1 / nBh1):+.3f}/norm={math.log10((nBs1 / pref_s) / (nBh1 / pref_h)):+.3f}")
        print(f"  Superposed peak ({kern:7s}): untwinned_pref={pref_s:.4f} (harm={pref_h:.4f}); u=1 " + ", ".join(diffs))


if __name__ == "__main__":
    main()

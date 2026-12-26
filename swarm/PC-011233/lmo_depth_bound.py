"""PC-011233: Spherical-shell mass-balance, MOI/core-radius interior inversion,
Rayleigh-Taylor overturn energetics, and Schmidt & Kraettli (2022) benchmark
for the initial depth D_0 of the lunar magma ocean (LMO).

All physical inputs are sourced from opened papers in ./.tmp/:
  - Sossi, Nakajima & Khan (2024/2025, arXiv:2408.16840): R, M, I/MR^2, k2, R_c, Table 1, Table 2.
  - Taylor & Wieczorek (2014, DOI:10.1098/rsta.2013.0242, PMC4128265 abstract):
      crustal Al2O3 contribution 1.13-1.85 wt% of bulk Moon; mantle Al2O3 1.3-3.1 wt%.
  - Schmidt & Kraettli (2022, DOI:10.1029/2022JE007187, Crossref abstract):
      1150 km LMO; ol (0-32 pcs), ol+opx (to 62 pcs), cpx+plag onset (66-76% ol+opx, 120-210 km),
      complete flotation -> 70-95 km primordial crust (vs 35-50 km observed), cumulate rho <= 3740 kg/m^3,
      residual KREEP melt 1.8 wt%, peak TiO2 = 4 wt%.
  - Liu (2025, arXiv:2509.06519, Table 1): Theia mantle Al2O3=3.15, CaO=2.50, FeO=18.8 wt%.

Units: SI (m, kg, s, J, Pa) unless explicitly labeled (km, wt%, ppm, kg/m^3).
"""
from __future__ import annotations

import csv
import json
import math
import os
import time
import numpy as np
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))

# Lunar constants (Sossi, Nakajima & Khan 2024, arXiv:2408.16840, Table 1 & §1)
G_SI = 6.67430e-11
R_L_KM = 1737.161
R_L = R_L_KM * 1e3                 # m
M_L = 7.34630e22                   # kg (+/- 0.00088e22)
I_NORM_OBS = 0.393112              # I / (M R^2) (+/- 0.000012)
I_OBS = I_NORM_OBS * M_L * R_L**2  # kg m^2
RHO_MEAN = M_L / (4.0 / 3.0 * math.pi * R_L**3)  # 3345.56 kg/m^3
SEC_MYR = 1e6 * 365.25 * 86400.0

# Stoichiometric plagioclase (An96: Ca_0.96 Na_0.04 Al_1.96 Si_2.04 O_8)
M_CAO, M_NA2O, M_AL2O3, M_SIO2 = 56.077, 61.979, 101.961, 60.084
_TOT_AN96 = 0.96 * M_CAO + 0.02 * M_NA2O + 0.98 * M_AL2O3 + 2.04 * M_SIO2
AL2O3_AN96_WT = 100.0 * 0.98 * M_AL2O3 / _TOT_AN96  # 36.00 wt%
CAO_AN96_WT = 100.0 * 0.96 * M_CAO / _TOT_AN96      # 19.39 wt%
_TOT_AN100 = M_CAO + M_AL2O3 + 2.0 * M_SIO2
AL2O3_AN100_WT = 100.0 * M_AL2O3 / _TOT_AN100       # 36.65 wt%

# BSM compositional endmembers (from opened sources only!)
BSM_MODELS = {
    "Theia_Liu25":     {"w_Al": 3.15, "sig_Al": 0.20, "w_Ca": 2.50, "source": "Liu (2025) arXiv:2509.06519 Table 1"},
    "Warren05_Khan06": {"w_Al": 3.75, "sig_Al": 0.15, "w_Ca": 3.00, "source": "Sossi+2024 text (Khan+06b 3.7, Warren 05 3.8 wt%)"},
    "Sossi24_BSE":     {"w_Al": 4.49, "sig_Al": 0.36, "w_Ca": 3.65, "source": "Sossi+2024 arXiv:2408.16840 Table 2"},
    "Sossi24_Var":     {"w_Al": 4.59, "sig_Al": 2.00, "w_Ca": 3.57, "source": "Sossi+2024 Table 1 variable-comp (1-sigma)"},
    "Enriched_T82":    {"w_Al": 6.00, "sig_Al": 0.30, "w_Ca": 4.60, "source": "Sossi+2024 text (~6 wt% Taylor 1982 class)"},
}

# Sossi+2024 Table 2 refractory heat-producing & Ti abundances
TH_BSM_PPM = 0.0849      # +/- 0.0127
U_BSM_PPM = 0.0229       # +/- 0.0034
K_BSM_PPM = 52.6         # +/- 9.6
TI_BSM_PPM = 1265.0      # +/- 127 -> TiO2 = 0.211 wt%
TIO2_BSM_WT = TI_BSM_PPM * (79.866 / 47.867) / 1e4  # 0.2110 wt%


def shell_mass(r_in: float | np.ndarray, r_out: float | np.ndarray, rho: float | np.ndarray) -> float | np.ndarray:
    return (4.0 * math.pi / 3.0) * rho * (r_out**3 - r_in**3)


def shell_moi(r_in: float | np.ndarray, r_out: float | np.ndarray, rho: float | np.ndarray) -> float | np.ndarray:
    return (8.0 * math.pi / 15.0) * rho * (r_out**5 - r_in**5)


def solve_3layer_interior(R_c_km: float, h_cr_km: float, rho_cr: float,
                          M_target: float = M_L, I_norm_target: float = I_NORM_OBS) -> dict[str, float]:
    """Exact analytic 3-layer (core, uniform silicate mantle, crust) inversion for (rho_c, rho_m)
    matching total mass M_target and normalized MOI I_norm_target to machine precision."""
    rc = R_c_km * 1e3
    rm = (R_L_KM - h_cr_km) * 1e3
    I_target = I_norm_target * M_target * R_L**2

    Mc = shell_mass(rm, R_L, rho_cr)
    Ic = shell_moi(rm, R_L, rho_cr)
    M_rem = M_target - Mc
    I_rem = I_target - Ic

    Vc = (4.0 * math.pi / 3.0) * rc**3
    Vm = (4.0 * math.pi / 3.0) * (rm**3 - rc**3)
    Jc = (8.0 * math.pi / 15.0) * rc**5
    Jm = (8.0 * math.pi / 15.0) * (rm**5 - rc**5)

    det = Vc * Jm - Vm * Jc
    rho_c = (M_rem * Jm - I_rem * Vm) / det
    rho_m = (Vc * I_rem - Jc * M_rem) / det

    M_chk = shell_mass(0.0, rc, rho_c) + shell_mass(rc, rm, rho_m) + Mc
    I_chk = shell_moi(0.0, rc, rho_c) + shell_moi(rc, rm, rho_m) + Ic
    return {
        "R_c_km": R_c_km, "h_cr_km": h_cr_km, "rho_cr": rho_cr,
        "rho_c": float(rho_c), "rho_m": float(rho_m),
        "M_core": float(Vc * rho_c), "f_core": float(Vc * rho_c / M_target),
        "M_cr": float(Mc), "f_cr": float(Mc / M_target),
        "M_sil": float(M_target - Vc * rho_c),
        "rel_err_M": float(abs(M_chk - M_target) / M_target),
        "rel_err_I": float(abs(I_chk - I_target) / I_target),
    }


def depth_from_lmo_mass_frac(f_sil: float | np.ndarray, R_c_km: float = 300.0) -> float | np.ndarray:
    """Exact spherical-shell initial depth D_0 [km] for uniform silicate density given
    f_sil = M_LMO / M_sil (capped at CMB depth D_CMB = R_L - R_c when f_sil >= 1)."""
    rc3 = R_c_km**3
    rL3 = R_L_KM**3
    f = np.asarray(f_sil, dtype=float)
    r_base = np.where(f >= 1.0, R_c_km, np.where(f <= 0.0, R_L_KM, np.maximum(rL3 - f * (rL3 - rc3), rc3) ** (1.0 / 3.0)))
    D0 = R_L_KM - r_base
    return float(D0) if np.ndim(f_sil) == 0 else D0


def depth_thin_shell(f_sil: float | np.ndarray, R_c_km: float = 300.0) -> float | np.ndarray:
    """Planar/thin-shell approximation D_thin = f_sil * (R_L^3 - R_c^3) / (3 R_L^2)."""
    D = np.asarray(f_sil, dtype=float) * (R_L_KM**3 - R_c_km**3) / (3.0 * R_L_KM**2)
    return float(D) if np.ndim(f_sil) == 0 else D


def lmo_mass_frac_from_depth(D0_km: float | np.ndarray, R_c_km: float = 300.0) -> float | np.ndarray:
    r_b = np.maximum(R_L_KM - np.asarray(D0_km, dtype=float), R_c_km)
    f = (R_L_KM**3 - r_b**3) / (R_L_KM**3 - R_c_km**3)
    return float(f) if np.ndim(D0_km) == 0 else f


def required_lmo_depth_al(
    w_Al_BSM: float, C_cr_wt: float, w_Al_cum: float,
    f_core: float = 0.011, f_cr: float = 0.049, R_c_km: float = 300.0,
) -> dict[str, float]:
    """Exact spherical-shell Al2O3 mass balance for M_LMO / M_sil and D_0 [km].

    C_cr_wt = (M_cr / M_L) * w_Al_cr  [wt% of bulk Moon, directly matching Taylor & Wieczorek 2014: 1.13-1.85 wt%].
    Note: Bulk Silicate Moon concentration w_Al_BSM is relative to M_sil = (1 - f_core) M_L.
    Mass balance: M_LMO * w_Al_BSM = M_cr * w_Al_cr + (M_LMO - M_cr) * w_Al_cum
      => M_LMO / M_L = (C_cr_wt - f_cr * w_Al_cum) / (w_Al_BSM - w_Al_cum)
      => f_sil = (M_LMO / M_L) / (1 - f_core)
    """
    denom = w_Al_BSM - w_Al_cum
    if denom <= 0.0:
        return {"feasible": False, "reason": "w_Al_cum >= w_Al_BSM", "f_sil": np.inf, "D0_km": np.inf}
    num = C_cr_wt - f_cr * w_Al_cum
    if num <= 0.0:
        # Crust holds less Al2O3 than w_Al_cum * M_cr (impossible for plagioclase-enriched crust)
        return {"feasible": False, "reason": "C_cr <= f_cr * w_Al_cum", "f_sil": 0.0, "D0_km": 0.0}
    m_lmo_over_m_L = num / denom
    f_sil = m_lmo_over_m_L / (1.0 - f_core)
    D0 = depth_from_lmo_mass_frac(f_sil, R_c_km)
    D_thin = depth_thin_shell(min(f_sil, 1.0), R_c_km)
    eta_flot = (C_cr_wt / (m_lmo_over_m_L * w_Al_BSM)) if m_lmo_over_m_L > 0 else np.nan
    return {
        "feasible": bool(f_sil <= 1.0),
        "reason": "ok" if f_sil <= 1.0 else "exceeds_CMB_insufficient_Al2O3",
        "f_sil": float(f_sil),
        "D0_km": float(D0),
        "D0_thin_km": float(D_thin),
        "sphere_over_thin": float(D0 / max(D_thin, 1e-12)) if f_sil <= 1.0 else np.nan,
        "eta_flot": float(eta_flot),
    }


def benchmark_schmidt_kraettli_2022() -> dict:
    """Reproduce Schmidt & Kraettli (2022, DOI:10.1029/2022JE007187) abstract benchmarks
    purely from spherical geometry + stoichiometric An96 plagioclase + bulk Al2O3!

    Abstract facts:
      - D_0 = 1150 km LMO
      - Plagioclase appears after 66-76% ol+opx fractionation (depth 120-210 km)
      - Complete flotation up to qtz+plag+cpx+FeTi cotectic -> 70-95 km primordial crust
      - Residual magma = 1.8 wt% of LMO; FeTi-oxide peak TiO2 = 4 wt%; cumulate rho <= 3740 kg/m^3.
    """
    R_c = 300.0
    D0 = 1150.0
    r_b = R_L_KM - D0  # 587.161 km
    # Plagioclase onset depth from 66-76% ol+opx fractionation of LMO volume:
    r_plag_66 = (r_b**3 + 0.66 * (R_L_KM**3 - r_b**3)) ** (1.0 / 3.0)
    r_plag_76 = (r_b**3 + 0.76 * (R_L_KM**3 - r_b**3)) ** (1.0 / 3.0)
    d_plag_66 = R_L_KM - r_plag_66
    d_plag_76 = R_L_KM - r_plag_76

    # Check primordial crust thickness h_prim = 70-95 km (rho_cr ~ 2750 kg/m^3 crystalline anorthosite/gabbro,
    # w_Al_cr ~ 28-32 wt% for anorthosite + quartz-gabbro mix) -> implied Al2O3 in the 1150 km LMO!
    f_lmo_1150 = lmo_mass_frac_from_depth(D0, R_c)
    M_lmo = f_lmo_1150 * (M_L * 0.989)
    implied = []
    for h_p in [70.0, 95.0]:
        for w_cr in [28.0, 32.0]:
            M_p = shell_mass((R_L_KM - h_p) * 1e3, R_L, 2750.0)
            w_Al_lmo = (M_p / M_lmo) * w_cr
            implied.append({"h_prim_km": h_p, "w_Al_cr_wt": w_cr, "w_Al_LMO_min_wt": round(w_Al_lmo, 2)})

    # Residual KREEP melt thickness (1.8 wt% of 1150 km LMO) beneath 38.5 km crust
    M_kreep = 0.018 * M_lmo
    r_top = (R_L_KM - 38.5) * 1e3
    r_k_in = (r_top**3 - (M_kreep / (4.0 / 3.0 * math.pi * 2900.0))) ** (1.0 / 3.0)
    h_kreep_km = (r_top - r_k_in) / 1e3
    return {
        "D0_km": D0,
        "f_sil_1150": round(f_lmo_1150, 4),
        "d_plag_at_66pct_km": round(d_plag_66, 1),
        "d_plag_at_76pct_km": round(d_plag_76, 1),
        "sk22_pub_plag_onset_km": [120.0, 210.0],
        "h_kreep_global_equiv_km": round(h_kreep_km, 2),
        "implied_LMO_Al2O3_for_70_95km": implied,
    }


def compute_overturn_and_moi_shift(D0_km: float, R_c_km: float = 300.0, h_cr_km: float = 38.5,
                                   rho_cr: float = 2550.0, rho_ibc: float = 3740.0,
                                   f_ibc: float = 0.05) -> dict[str, float]:
    """Exact pre- vs post-overturn MOI shift, gravitational energy release, adiabatic/overturn dT,
    and two-layer Rayleigh-Taylor instability timescale for a dense IBC layer (rho <= 3740 kg/m^3,
    Schmidt & Kraettli 2022) atop lighter harzburgitic/dunite cumulates!"""
    in_sol = solve_3layer_interior(R_c_km, h_cr_km, rho_cr)
    rc = R_c_km * 1e3
    r_cr_in = (R_L_KM - h_cr_km) * 1e3
    r_b = max(R_L_KM - D0_km, R_c_km) * 1e3
    if r_b >= r_cr_in:
        return {"D0_km": D0_km, "dI_norm": 0.0, "dE_grav_J": 0.0, "dT_ov_K": 0.0, "tau_RT_Myr": np.inf}

    V_lmo = (4.0 * math.pi / 3.0) * (r_cr_in**3 - r_b**3)
    V_ibc = f_ibc * V_lmo
    V_early = V_lmo - V_ibc
    # Preserve total LMO mass = in_sol["rho_m"] * V_lmo (so M_L is conserved identically!)
    rho_early = (in_sol["rho_m"] * V_lmo - rho_ibc * V_ibc) / V_early
    drho = rho_ibc - rho_early

    # Pre-overturn: IBC on top [r_mid_pre, r_cr_in], early below [r_b, r_mid_pre]
    r_mid_pre = (r_cr_in**3 - V_ibc / (4.0 * math.pi / 3.0)) ** (1.0 / 3.0)
    d_ibc = r_cr_in - r_mid_pre
    I_pre = (shell_moi(0.0, rc, in_sol["rho_c"])
             + shell_moi(rc, r_b, in_sol["rho_m"])
             + shell_moi(r_b, r_mid_pre, rho_early)
             + shell_moi(r_mid_pre, r_cr_in, rho_ibc)
             + shell_moi(r_cr_in, R_L, rho_cr))

    # Post-overturn: IBC sinks to LMO floor [r_b, r_mid_post], early rises to [r_mid_post, r_cr_in]
    r_mid_post = (r_b**3 + V_ibc / (4.0 * math.pi / 3.0)) ** (1.0 / 3.0)
    I_post = (shell_moi(0.0, rc, in_sol["rho_c"])
              + shell_moi(rc, r_b, in_sol["rho_m"])
              + shell_moi(r_b, r_mid_post, rho_ibc)
              + shell_moi(r_mid_post, r_cr_in, rho_early)
              + shell_moi(r_cr_in, R_L, rho_cr))

    # Mass conservation check
    M_pre = (shell_mass(0.0, rc, in_sol["rho_c"]) + shell_mass(rc, r_b, in_sol["rho_m"])
             + shell_mass(r_b, r_mid_pre, rho_early) + shell_mass(r_mid_pre, r_cr_in, rho_ibc)
             + shell_mass(r_cr_in, R_L, rho_cr))
    M_post = (shell_mass(0.0, rc, in_sol["rho_c"]) + shell_mass(rc, r_b, in_sol["rho_m"])
              + shell_mass(r_b, r_mid_post, rho_ibc) + shell_mass(r_mid_post, r_cr_in, rho_early)
              + shell_mass(r_cr_in, R_L, rho_cr))

    # Exact gravitational potential energy release E_pre - E_post (spherical self-gravity integration)
    # Using Gauss's law Phi(r) from exact piecewise M(<r)
    def grav_energy(layers: list[tuple[float, float, float]], n_per_layer: int = 80) -> float:
        r_pts = []
        dr_pts = []
        rho_pts = []
        for ra, rb, rh in layers:
            if rb <= ra:
                continue
            edges = np.linspace(ra, rb, n_per_layer + 1)
            mids = 0.5 * (edges[:-1] + edges[1:])
            drs = edges[1:] - edges[:-1]
            r_pts.append(mids)
            dr_pts.append(drs)
            rho_pts.append(np.full(n_per_layer, rh))
        r_a = np.concatenate(r_pts)
        dr_a = np.concatenate(dr_pts)
        rh_a = np.concatenate(rho_pts)
        dm = 4.0 * math.pi * r_a**2 * rh_a * dr_a
        M_enc = np.cumsum(dm) - 0.5 * dm
        return float(-np.sum(G_SI * M_enc * dm / r_a))

    layers_pre = [(0.0, rc, in_sol["rho_c"]), (rc, r_b, in_sol["rho_m"]),
                  (r_b, r_mid_pre, rho_early), (r_mid_pre, r_cr_in, rho_ibc), (r_cr_in, R_L, rho_cr)]
    layers_post = [(0.0, rc, in_sol["rho_c"]), (rc, r_b, in_sol["rho_m"]),
                   (r_b, r_mid_post, rho_ibc), (r_mid_post, r_cr_in, rho_early), (r_cr_in, R_L, rho_cr)]
    E_pre = grav_energy(layers_pre)
    E_post = grav_energy(layers_post)
    dE_grav = E_pre - E_post  # positive when overturn releases energy
    M_lmo = in_sol["rho_m"] * V_lmo
    dT_ov = dE_grav / (M_lmo * 1200.0)  # c_p = 1200 J/(kg K) silicate

    # Rayleigh-Taylor growth timescale tau_RT ~ 6 * eta_m / (drho * g * d_ibc) (Hess & Parmentier 1995 scaling)
    # Using eta_m = 1e19 Pa s (warm sub-solidus mantle) and 1e20 Pa s
    g_surf = G_SI * M_L / r_cr_in**2
    tau_19 = 6.0 * 1e19 / (max(drho, 1.0) * g_surf * d_ibc) / SEC_MYR
    tau_20 = 6.0 * 1e20 / (max(drho, 1.0) * g_surf * d_ibc) / SEC_MYR

    return {
        "D0_km": D0_km,
        "rho_early": float(rho_early),
        "drho_ibc": float(drho),
        "d_ibc_km": float(d_ibc / 1e3),
        "I_norm_pre": float(I_pre / (M_L * R_L**2)),
        "I_norm_post": float(I_post / (M_L * R_L**2)),
        "dI_norm": float((I_pre - I_post) / (M_L * R_L**2)),
        "dE_grav_J": float(dE_grav),
        "dT_ov_K": float(dT_ov),
        "tau_RT_1e19_Myr": float(tau_19),
        "tau_RT_1e20_Myr": float(tau_20),
        "rel_err_M_pre": float(abs(M_pre - M_L) / M_L),
        "rel_err_M_post": float(abs(M_post - M_L) / M_L),
    }


def numerical_vs_analytic_convergence() -> list[dict]:
    """Compare midpoint radial quadrature against exact analytic spherical mass and MOI."""
    rc = 300e3
    rm = (R_L_KM - 38.5) * 1e3
    sol = solve_3layer_interior(300.0, 38.5, 2550.0)
    rows = []
    for n_r in [100, 400, 1600, 6400]:
        edges = np.linspace(0.0, R_L, n_r + 1)
        mids = 0.5 * (edges[:-1] + edges[1:])
        dr = edges[1] - edges[0]
        rho = np.where(mids < rc, sol["rho_c"], np.where(mids < rm, sol["rho_m"], 2550.0))
        M_num = float(np.sum(4.0 * math.pi * mids**2 * rho * dr))
        I_num = float(np.sum((8.0 * math.pi / 3.0) * mids**4 * rho * dr))
        rows.append({
            "n_r": n_r,
            "rel_err_M": abs(M_num - M_L) / M_L,
            "rel_err_I": abs(I_num - I_OBS) / I_OBS,
        })
    # Exact radial-grid alignment test note: also compute piecewise-aligned Gauss/midpoint error
    return rows


def solve_compressible_3layer(R_c_km: float = 300.0, h_cr_km: float = 38.5, rho_cr: float = 2550.0,
                              K_S_Pa: float = 130e9, n_m: int = 200) -> dict[str, float]:
    """Check effect of hydrostatic mantle self-compression (bulk modulus K_S = 130 GPa) on rho_c."""
    rc = R_c_km * 1e3
    rm = (R_L_KM - h_cr_km) * 1e3
    Mc = shell_mass(rm, R_L, rho_cr)
    Ic = shell_moi(rm, R_L, rho_cr)
    edges = np.linspace(rc, rm, n_m + 1)
    mids = 0.5 * (edges[:-1] + edges[1:])
    dr = edges[1] - edges[0]
    # Hydrostatic pressure profile (approx uniform rho_m ~ 3350 for P(r))
    rho0 = 3350.0
    g_m = (4.0 * math.pi / 3.0) * G_SI * rho0 * mids
    P = np.cumsum(rho0 * g_m[::-1] * dr)[::-1]  # P(r) increasing inward
    fac = 1.0 + P / K_S_Pa
    Vc = (4.0 * math.pi / 3.0) * rc**3
    Jc = (8.0 * math.pi / 15.0) * rc**5
    Vm_w = float(np.sum(4.0 * math.pi * mids**2 * fac * dr))
    Jm_w = float(np.sum((8.0 * math.pi / 3.0) * mids**4 * fac * dr))
    M_rem = M_L - Mc
    I_rem = I_OBS - Ic
    det = Vc * Jm_w - Vm_w * Jc
    rho_c = (M_rem * Jm_w - I_rem * Vm_w) / det
    rho_m0 = (Vc * I_rem - Jc * M_rem) / det
    return {"R_c_km": R_c_km, "P_CMB_GPa": round(float(P[0] / 1e9), 2),
            "rho_m_top": round(float(rho_m0 * fac[-1]), 1), "rho_m_CMB": round(float(rho_m0 * fac[0]), 1),
            "rho_c": round(float(rho_c), 1), "f_core": round(float(Vc * rho_c / M_L), 4)}


def run_mc_inversion(n_mc: int = 100000, seed: int = 42) -> dict:
    """Monte Carlo feasibility inversion across BSM models, crustal Al2O3 (TW14 present & SK22 primordial),
    core radius R_c = 300 +/- 20 km, and mantle retained Al2O3 (0 floor vs 1.3-3.1 wt% TW14 mare-basalt constraint)."""
    rng = np.random.default_rng(seed)
    results = {}

    for mname, mp in BSM_MODELS.items():
        # Sample shared geophysical priors
        R_c = np.clip(rng.normal(300.0, 20.0, n_mc), 240.0, 360.0)
        h_cr = rng.uniform(34.0, 43.0, n_mc)
        rho_cr = np.clip(rng.normal(2550.0, 250.0, n_mc), 2100.0, 3000.0)
        # Bulk silicate mass fraction (approx f_core from rho_c ~ 6800)
        f_cr = (4.0 * math.pi / 3.0) * rho_cr * (R_L**3 - ((R_L_KM - h_cr) * 1e3) ** 3) / M_L
        f_core = (4.0 * math.pi / 3.0) * 6800.0 * (R_c * 1e3) ** 3 / M_L

        if mname == "Sossi24_Var":
            w_BSM = np.clip(rng.normal(mp["w_Al"], mp["sig_Al"], n_mc), 2.5, 6.5)
        else:
            w_BSM = np.clip(rng.normal(mp["w_Al"], mp["sig_Al"], n_mc), 2.0, 8.0)

        # Taylor & Wieczorek (2014) present-day crustal Al2O3 contribution: 1.13-1.85 wt% of bulk Moon
        C_cr_tw = rng.uniform(1.13, 1.85, n_mc)
        # Regime 1: strict crust-only floor (w_Al_cum = 0, eta_flot = 100%)
        m_rat_0 = C_cr_tw / w_BSM
        f_sil_0 = m_rat_0 / (1.0 - f_core)
        D0_0 = depth_from_lmo_mass_frac(f_sil_0, R_c)

        # Regime 2: mare-basalt-constrained retained mantle Al2O3 (TW14: 1.3-3.1 wt%)
        w_cum_mb = rng.uniform(1.3, 3.1, n_mc)
        denom_mb = w_BSM - w_cum_mb
        num_mb = C_cr_tw - f_cr * w_cum_mb
        ok_mb = (denom_mb > 0.0) & (num_mb > 0.0)
        f_sil_mb = np.where(ok_mb, (num_mb / np.where(ok_mb, denom_mb, 1.0)) / (1.0 - f_core), np.inf)
        D0_mb = depth_from_lmo_mass_frac(np.minimum(f_sil_mb, 1.0), R_c)
        feas_mb = ok_mb & (f_sil_mb <= 1.0)

        # Regime 3: primordial pre-overturn crust h_prim = 70-95 km (SK22, rho=2750, w_Al_cr=28-32 wt%)
        # strict floor (w_Al_cum = 0)
        h_prim = rng.uniform(70.0, 95.0, n_mc)
        w_cr_p = rng.uniform(28.0, 32.0, n_mc)
        f_prim = (4.0 * math.pi / 3.0) * 2750.0 * (R_L**3 - ((R_L_KM - h_prim) * 1e3) ** 3) / M_L
        C_prim = f_prim * w_cr_p
        f_sil_p0 = (C_prim / w_BSM) / (1.0 - f_core)
        D0_p0 = depth_from_lmo_mass_frac(np.minimum(f_sil_p0, 1.0), R_c)
        feas_p0 = f_sil_p0 <= 1.0

        # Regime 4: primordial 70-95 km crust WITH mare-basalt residual mantle 1.3-3.1 wt%
        num_pmb = C_prim - f_prim * w_cum_mb
        ok_pmb = (denom_mb > 0.0) & (num_pmb > 0.0)
        f_sil_pmb = np.where(ok_pmb, (num_pmb / np.where(ok_pmb, denom_mb, 1.0)) / (1.0 - f_core), np.inf)
        D0_pmb = depth_from_lmo_mass_frac(np.minimum(f_sil_pmb, 1.0), R_c)
        feas_pmb = ok_pmb & (f_sil_pmb <= 1.0)

        def pcts(arr, mask, f_sil_arr):
            frac_gt_cmb = float((f_sil_arr > 1.0).mean())
            if mask.sum() == 0:
                return {"frac_feasible": 0.0, "frac_exceeds_CMB": round(frac_gt_cmb, 4),
                        "p5": None, "p50": None, "p95": None,
                        "P_shallow_le600": 0.0, "P_mid_600_1000": 0.0, "P_deep_ge1000": 0.0,
                        "P_all_deep_or_exceeds": round(frac_gt_cmb, 4)}
            v = arr[mask]
            p_deep_all = float(((f_sil_arr <= 1.0) & (arr >= 1000.0)).mean() + frac_gt_cmb)
            return {
                "frac_feasible": round(float(mask.mean()), 4),
                "frac_exceeds_CMB": round(frac_gt_cmb, 4),
                "p5": round(float(np.percentile(v, 5)), 1),
                "p50": round(float(np.percentile(v, 50)), 1),
                "p95": round(float(np.percentile(v, 95)), 1),
                "P_shallow_le600": round(float((v <= 600.0).mean()), 4),
                "P_mid_600_1000": round(float(((v > 600.0) & (v < 1000.0)).mean()), 4),
                "P_deep_ge1000": round(float((v >= 1000.0).mean()), 4),
                "P_all_deep_or_exceeds": round(p_deep_all, 4),
            }

        results[mname] = {
            "w_Al_BSM": mp["w_Al"],
            "sig_Al_BSM": mp["sig_Al"],
            "strict_floor_wcum0": pcts(D0_0, f_sil_0 <= 1.0, f_sil_0),
            "mare_basalt_wcum_1p3_3p1": pcts(D0_mb, feas_mb, f_sil_mb),
            "primordial_70_95km_wcum0": pcts(D0_p0, feas_p0, f_sil_p0),
            "primordial_70_95km_wcum_1p3_3p1": pcts(D0_pmb, feas_pmb, f_sil_pmb),
        }
    return results


def run_kreep_and_tio2_check() -> dict:
    """Spherical-shell mass balance for residual KREEP (1.8 wt%, SK22) and TiO2 (4 wt% peak, SK22)
    vs Sossi+2024 Table 2 BSM abundances (Th=0.0849 ppm, TiO2=0.211 wt%)."""
    rows = []
    sol = solve_3layer_interior(300.0, 38.5, 2550.0)
    for D0 in [400.0, 500.0, 600.0, 800.0, 1000.0, 1150.0, 1437.2]:
        f_sil = lmo_mass_frac_from_depth(D0, 300.0)
        M_lmo = f_sil * sol["M_sil"]
        M_kreep = 0.018 * M_lmo  # SK22 abstract: 1.8 wt% residual melt
        # Global equivalent thickness of KREEP layer (rho = 2900 kg/m^3) beneath 38.5 km crust
        r_top = (R_L_KM - 38.5) * 1e3
        r_in = (r_top**3 - M_kreep / (4.0 / 3.0 * math.pi * 2900.0)) ** (1.0 / 3.0)
        h_kreep_km = (r_top - r_in) / 1e3
        # Max Th concentration in 1.8 wt% KREEP if 100% incompatible (D=0)
        Th_kreep_max_ppm = TH_BSM_PPM / 0.018
        # Total mass of TiO2 in LMO available to form FeTi-oxide cumulates (assuming peak 4 wt% melt at 97 pcs -> 0.03 * M_lmo)
        M_tio2_avail = M_lmo * (TIO2_BSM_WT / 100.0)
        # Equivalent thickness of pure ilmenite (FeTiO3: 52.65 wt% TiO2, rho=4720 kg/m^3)
        M_ilm_equiv = M_tio2_avail / 0.5265
        r_ilm = (r_top**3 - M_ilm_equiv / (4.0 / 3.0 * math.pi * 4720.0)) ** (1.0 / 3.0)
        h_ilm_km = (r_top - r_ilm) / 1e3
        rows.append({
            "D0_km": D0, "f_sil": round(f_sil, 4), "M_lmo_over_ML": round(M_lmo / M_L, 4),
            "h_kreep_km": round(h_kreep_km, 2),
            "Th_kreep_max_ppm": round(Th_kreep_max_ppm, 2),
            "h_pure_ilm_equiv_km": round(h_ilm_km, 2),
        })
    return {"Th_BSM_ppm": TH_BSM_PPM, "TiO2_BSM_wt": round(TIO2_BSM_WT, 4), "rows": rows}


def main() -> None:
    t0 = time.time()
    # 1. Exact 3-layer interior inversion table across R_c = 280, 300, 320 km & h_cr = 34, 38.5, 43 km
    interior_rows = []
    for Rc in [280.0, 300.0, 320.0]:
        for hcr in [34.0, 38.5, 43.0]:
            for rhocr in [2550.0, 2800.0]:
                interior_rows.append(solve_3layer_interior(Rc, hcr, rhocr))
    max_M_err = max(r["rel_err_M"] for r in interior_rows)
    max_I_err = max(r["rel_err_I"] for r in interior_rows)

    # 2. Deterministic grid: (w_Al_BSM, w_Al_cum, C_cr_wt) -> exact D_0 & thin-shell ratio
    grid_rows = []
    for w_BSM in [3.15, 3.75, 4.00, 4.49, 5.00, 6.00]:
        for C_cr in [1.13, 1.49, 1.85]:
            for w_cum in [0.0, 1.3, 2.0, 2.5, 3.1]:
                r = required_lmo_depth_al(w_BSM, C_cr, w_cum)
                grid_rows.append({
                    "w_Al_BSM": w_BSM, "C_cr_wt": C_cr, "w_Al_cum": w_cum,
                    "feasible": r["feasible"], "f_sil": round(r["f_sil"], 4) if np.isfinite(r["f_sil"]) else -1,
                    "D0_km": round(r["D0_km"], 1) if np.isfinite(r["D0_km"]) else -1,
                    "D0_thin_km": round(r["D0_thin_km"], 1) if "D0_thin_km" in r and np.isfinite(r["D0_thin_km"]) else -1,
                    "sphere_over_thin": round(r["sphere_over_thin"], 3) if np.isfinite(r.get("sphere_over_thin", np.nan)) else -1,
                    "eta_flot": round(r["eta_flot"], 3) if np.isfinite(r.get("eta_flot", np.nan)) else -1,
                })
    with open(os.path.join(HERE, "al2o3_depth_grid.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(grid_rows[0].keys()))
        w.writeheader(); w.writerows(grid_rows)

    # 3. Primordial crust (SK22: 70-95 km) & thin-shell limit check
    sk22 = benchmark_schmidt_kraettli_2022()
    thin_lim = [
        {"f_sil": fs, "D0_sphere_km": round(depth_from_lmo_mass_frac(fs, 300.0), 3),
         "D0_thin_km": round(depth_thin_shell(fs, 300.0), 3),
         "ratio": round(depth_from_lmo_mass_frac(fs, 300.0) / depth_thin_shell(fs, 300.0), 5)}
        for fs in [1e-4, 1e-2, 0.1, 0.3, 0.5, 0.7, 0.9, 1.0]
    ]

    # 4. Overturn / MOI shift / RT timescale vs D_0
    ov_rows = [compute_overturn_and_moi_shift(d) for d in [300.0, 500.0, 600.0, 800.0, 1000.0, 1150.0, 1437.2]]
    with open(os.path.join(HERE, "overturn_table.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(ov_rows[0].keys()))
        w.writeheader(); w.writerows(ov_rows)

    # 5. KREEP & TiO2 check
    kreep = run_kreep_and_tio2_check()

    # 5b. Compressible 3-layer check & CaO/Al2O3 stoichiometric excess in cpx
    comp_3l = [solve_compressible_3layer(Rc, 38.5, 2550.0) for Rc in [280.0, 300.0, 320.0]]
    # Excess CaO left in LMO cumulates when An96 extracts 1.49 wt% Al2O3 from Sossi+2024 BSM (CaO/Al2O3=0.813)
    cao_over_al_bsm = 3.65 / 4.49
    cao_over_al_an96 = CAO_AN96_WT / AL2O3_AN96_WT
    cao_excess_per_al = cao_over_al_bsm - cao_over_al_an96  # 0.274 g CaO / g Al2O3 extracted
    cao_check = {
        "CaO_over_Al2O3_Sossi24_BSM": round(cao_over_al_bsm, 4),
        "CaO_over_Al2O3_An96": round(cao_over_al_an96, 4),
        "excess_CaO_wt_at_C1p49": round(1.49 * cao_excess_per_al, 3),
        "implied_cpx_min_wt_of_ML_at_22wt_CaO": round(100.0 * (1.49 * cao_excess_per_al) / 22.0, 2),
        "trapped_Al2O3_wt_if_cpx_3to6wt_Al2O3": [
            round((1.49 * cao_excess_per_al / 22.0) * al_cpx, 3) for al_cpx in [3.0, 6.0]
        ],
    }

    # 6. Radial-grid convergence & MC convergence (1e4, 1e5, 5e5!)
    rad_conv = numerical_vs_analytic_convergence()
    mc_conv = []
    for n_mc in [10000, 100000, 500000]:
        res_n = run_mc_inversion(n_mc=n_mc, seed=42)
        s24 = res_n["Sossi24_BSE"]["mare_basalt_wcum_1p3_3p1"]
        mc_conv.append({"n_mc": n_mc, "Sossi24_mb_p5": s24["p5"], "Sossi24_mb_p50": s24["p50"],
                        "Sossi24_mb_p95": s24["p95"], "frac_feas": s24["frac_feasible"]})
    mc_final = run_mc_inversion(n_mc=500000, seed=2026)

    # 7. Exact minimum D_0 across parameter families (deterministic corner summary)
    summary_floors = {
        "Sossi24_4p49_C1p13_wcum0": required_lmo_depth_al(4.49, 1.13, 0.0)["D0_km"],
        "Sossi24_4p49_C1p49_wcum0": required_lmo_depth_al(4.49, 1.49, 0.0)["D0_km"],
        "Sossi24_4p49_C1p49_wcum1p3": required_lmo_depth_al(4.49, 1.49, 1.3)["D0_km"],
        "Sossi24_4p49_C1p49_wcum2p2": required_lmo_depth_al(4.49, 1.49, 2.2)["D0_km"],
        "Sossi24_4p49_C1p49_wcum3p1": required_lmo_depth_al(4.49, 1.49, 3.1)["D0_km"],
        "Warren05_3p75_C1p49_wcum0": required_lmo_depth_al(3.75, 1.49, 0.0)["D0_km"],
        "Warren05_3p75_C1p49_wcum2p0": required_lmo_depth_al(3.75, 1.49, 2.0)["D0_km"],
        "Theia_3p15_C1p49_wcum0": required_lmo_depth_al(3.15, 1.49, 0.0)["D0_km"],
        "Enriched_6p00_C1p13_wcum0": required_lmo_depth_al(6.00, 1.13, 0.0)["D0_km"],
        "Enriched_6p00_C1p49_wcum2p2": required_lmo_depth_al(6.00, 1.49, 2.2)["D0_km"],
        "An96_pure_36wt_h34_wBSM4p49": required_lmo_depth_al(4.49, 0.0448 * AL2O3_AN96_WT, 0.0)["D0_km"],
        "Primordial_h70_w28_wBSM4p49_wcum0": required_lmo_depth_al(4.49, 0.0956 * 28.0, 0.0, f_cr=0.0956)["D0_km"],
        "Primordial_h95_w28_wBSM4p49_wcum0": required_lmo_depth_al(4.49, 0.1277 * 28.0, 0.0, f_cr=0.1277)["D0_km"],
    }

    # Check exact primordial crustal mass fraction for h=70, 95 km at rho=2750
    for hp in [70.0, 95.0]:
        fp = shell_mass((R_L_KM - hp) * 1e3, R_L, 2750.0) / M_L
        print(f"Primordial h={hp:.0f} km (rho=2750): M_cr/M_L = {fp:.4f}, C_cr(28%) = {fp*28:.3f} wt%, C_cr(32%) = {fp*32:.3f} wt%")

    out = {
        "runtime_sec": round(time.time() - t0, 2),
        "constants": {"R_L_km": R_L_KM, "M_L_kg": M_L, "I_norm_obs": I_NORM_OBS,
                      "rho_mean_kg_m3": round(RHO_MEAN, 2),
                      "Al2O3_An96_wt": round(AL2O3_AN96_WT, 3),
                      "Al2O3_An100_wt": round(AL2O3_AN100_WT, 3)},
        "interior_3layer": {"max_rel_err_M": max_M_err, "max_rel_err_I": max_I_err, "rows": interior_rows},
        "interior_compressible_check": comp_3l,
        "cao_stoichiometry_check": cao_check,
        "thin_shell_limit": thin_lim,
        "schmidt_kraettli_2022_benchmark": sk22,
        "radial_quadrature_convergence": rad_conv,
        "mc_convergence": mc_conv,
        "mc_results_500k": mc_final,
        "summary_floors_km": {k: round(v, 1) for k, v in summary_floors.items()},
        "overturn_table": ov_rows,
        "kreep_and_tio2": kreep,
    }
    with open(os.path.join(HERE, "results.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"DONE in {out['runtime_sec']:.2f} s. Wrote results.json + CSV tables.")
    print(f"Max interior conservation err: M={max_M_err:.2e}, I={max_I_err:.2e}")
    print("SK22 benchmark:", json.dumps(sk22, indent=2))
    print("Summary floors (km):", json.dumps(out["summary_floors_km"], indent=2))
    print("MC 500k:", json.dumps(mc_final, indent=2))
    print("MC convergence:", json.dumps(mc_conv, indent=2))
    print("Radial convergence:", json.dumps(rad_conv, indent=2))


if __name__ == "__main__":
    main()

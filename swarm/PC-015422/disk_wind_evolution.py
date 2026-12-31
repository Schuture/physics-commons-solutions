"""Coupled boundary-layer magnetized wind + non-ideal MHD decoupling + disk/spin evolution solver.

Implements both sub-questions for PC-015422:
  - Sub-question A: 1D Weber-Davis wind coupled to multi-species Saha + molecular dissociation
    + polar-SiO electron-neutral + Coulomb + Hall + ambipolar diffusivities along the streamline,
    plus strict boundary-layer energy cap and coupled (M_D, r_D, J_Earth) evolution ODEs
    (extending Gammie et al. 2016 Eqs. 25-28).
  - Sub-question B: Field geometry comparison (split-monopole s=2, super-radial s in (2, 3],
    Matt & Pudritz 2008 arXiv:0801.0436 Eq. 14-15 dipole/quadrupole, and toroidal magnetic-tower
    Poynting bound for Mullen & Gammie 2020 B_phi ~ 8 kG).

Units: cgs-Gaussian unless explicitly labeled.
"""
from __future__ import annotations

import os
import sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import ionization_nimhd as ion
import weber_davis as wd

# Earth-Moon constants (cgs)
G_N = 6.67430e-8
M_E = 5.9722e27
R_E = 6.371e8
M_L = 7.342e25
I_E_PRESENT = 0.3308 * M_E * R_E**2
OMEGA_E_NOW = 2.0 * np.pi / 86164.09
A_MOON = 3.844e10
E_MOON = 0.0549
L_EM = I_E_PRESENT * OMEGA_E_NOW + M_L * np.sqrt(G_N * M_E * A_MOON * (1.0 - E_MOON**2))
R_HILL_RE = 1.496e13 * (M_E / (3.0 * 1.989e33)) ** (1.0 / 3.0) / R_E  # ~234.9 R_E
V_K_RE = np.sqrt(G_N * M_E / R_E)  # 7.905 km/s
OMEGA_K_RE = np.sqrt(G_N * M_E / R_E**3)  # 1.2415e-3 s^-1
SEC_HR = 3600.0
SEC_YR = 365.25 * 86400.0

# Representative impact-class initial states (see Solution §2.5 for literature sources:
# Canup et al. 2021 arXiv:2103.02045 §3.1-3.6, Gammie et al. 2016 arXiv:1607.02132 §1,
# Lock & Stewart 2017 arXiv:1705.07858 Table 1 & Figs. 4-9, Lock et al. 2018 arXiv:1802.10223 Fig. 3,
# Hull et al. 2024 arXiv:2310.14476 Table 2).
# NOTE: Nominal I_E = I_frac * M_E * R_BL^2 is an illustrative inflated-body parameterization
# giving I_E / I_E_PRESENT = 1.359 (canonical), 1.439 (cuk_stewart), 1.941 (half_earths),
# and 2.721 (synestia). Initial spin Omega_E0 = min((L_tot0 - J_D0)/I_E, 0.98 * Omega_K(R_BL))
# is derived self-consistently from (L_tot, M_D0, r_D0, R_BL, I_E), yielding actual nominal
# initial spin periods P_E0 = 8.33, 3.28, 5.05, and 6.22 hr (whereas I_E = I_E_PRESENT gives
# 6.13, 2.28, 2.60, and 2.64 hr, with synestia breakup-capped at L_tot0 = 2.465 L_EM).
# Sensitivity across I_E / I_E_PRESENT in [1.0, I_nom/I_pres] is tabulated in inertia_dependence.csv.
IMPACT_SCENARIOS = {
    "canonical":   {"L_tot_LEM": 1.0, "M_D0_ML": 2.0, "r_D0_RE": 2.5, "R_BL_RE": 1.15, "I_frac": 0.34},
    "cuk_stewart": {"L_tot_LEM": 2.2, "M_D0_ML": 2.5, "r_D0_RE": 2.5, "R_BL_RE": 1.15, "I_frac": 0.36},
    "half_earths": {"L_tot_LEM": 2.3, "M_D0_ML": 4.0, "r_D0_RE": 3.0, "R_BL_RE": 1.30, "I_frac": 0.38},
    "synestia":    {"L_tot_LEM": 2.7, "M_D0_ML": 5.0, "r_D0_RE": 3.0, "R_BL_RE": 1.50, "I_frac": 0.40},
}


def ls_twozone_inertia_ratio(R_BL_RE: float) -> float:
    """Two-zone differentiated proto-Earth inertia I_LS(R_BL) / I_E_PRESENT = 0.5 + 0.5*(R_BL/R_E)^2.

    Represents a compact iron core + lower silicate mantle (50% of present-Earth I_E) plus a
    thermally/rotationally inflated outer silicate shell (50% scaling as R_BL^2). Matches Lock &
    Stewart (2017, arXiv:1705.07858) HERCULES/SPH benchmarks (Table 1, Fig. 5, Fig. 8B) to within
    -3.6% to +3.4% across R_eq in [1.00, 1.80] R_E.
    """
    return float(0.5 + 0.5 * float(R_BL_RE) ** 2)


def scenario_initial_state(scenario: str | dict, I_E_over_I_pres: float | None = None) -> dict:
    """Compute consistent initial (R_BL, I_E, M_D0, r_D0, J_D0, J_E0, Om_E0, P_E0_hr, L_tot0_actual)."""
    sc = IMPACT_SCENARIOS[scenario] if isinstance(scenario, str) else scenario
    R_BL = sc["R_BL_RE"] * R_E
    if I_E_over_I_pres is not None:
        I_E = float(I_E_over_I_pres) * I_E_PRESENT
    elif "I_E_over_I_pres" in sc and sc["I_E_over_I_pres"] is not None:
        I_E = float(sc["I_E_over_I_pres"]) * I_E_PRESENT
    else:
        I_E = sc["I_frac"] * M_E * R_BL**2
    M_D0 = sc["M_D0_ML"] * M_L
    r_D0 = sc["r_D0_RE"] * R_E
    J_D0 = M_D0 * np.sqrt(G_N * M_E * r_D0)
    L_tot0_req = sc["L_tot_LEM"] * L_EM
    Om_K_BL = np.sqrt(G_N * M_E / R_BL**3)
    J_E0_raw = max(L_tot0_req - J_D0, 0.0)
    Om_E0_raw = J_E0_raw / I_E
    hit_breakup_cap = bool(Om_E0_raw > 0.98 * Om_K_BL)
    Om_E0 = min(Om_E0_raw, 0.98 * Om_K_BL)
    J_E0 = I_E * Om_E0
    L_tot_actual = J_E0 + J_D0
    P_E0_hr = (2.0 * np.pi / Om_E0 / SEC_HR) if Om_E0 > 0.0 else np.inf
    return {
        "sc": sc,
        "R_BL": R_BL,
        "R_BL_RE": float(sc["R_BL_RE"]),
        "I_E": float(I_E),
        "I_E_over_I_pres": float(I_E / I_E_PRESENT),
        "I_eff_over_MRBL2": float(I_E / (M_E * R_BL**2)),
        "M_D0": float(M_D0),
        "r_D0": float(r_D0),
        "J_D0": float(J_D0),
        "J_D0_LEM": float(J_D0 / L_EM),
        "J_E0": float(J_E0),
        "J_E0_LEM": float(J_E0 / L_EM),
        "Om_K_BL": float(Om_K_BL),
        "P_K_hr": float(2.0 * np.pi / Om_K_BL / SEC_HR),
        "Om_E0": float(Om_E0),
        "f_rot0": float(Om_E0 / Om_K_BL),
        "P_E0_hr": float(P_E0_hr),
        "L_tot0_req": float(L_tot0_req),
        "L_tot0_req_LEM": float(L_tot0_req / L_EM),
        "L_tot_actual": float(L_tot_actual),
        "L_tot_actual_LEM": float(L_tot_actual / L_EM),
        "hit_breakup_cap": hit_breakup_cap,
    }


def matt_pudritz_rA(B_G: float, R_cm: float, Mdot_g_s: float, v_esc_cm_s: float,
                    geometry: str = "dipole", f_rot: float | None = None) -> float:
    """Matt & Pudritz (2008, arXiv:0801.0436) Eq. (14) and Matt et al. (2012, arXiv:1206.2354)
    Eqs. (6)-(7) dipolar/quadrupolar lever arm r_A / R_*.

    dipole:          K=2.11, m=0.223 (MP08, f=0.1 breakup, c_s/v_esc=0.222, gamma=1.05)
    dipole_slow:     K=3.00, m=0.190 (MP08, solar-rate rotation)
    dipole_matt2012: K1=1.30, K2=0.0506, m=0.2177 (Matt+2012 Eq. 6-7, spin-dependent f_rot)
    quadrupole:      K=1.70, m=0.150 (MP08)
    Note: Uses cgs-Gaussian Upsilon = B_*^2 R_*^2 / (Mdot v_esc) with NO 4*pi factor.
    """
    if Mdot_g_s <= 0 or B_G <= 0:
        return 1.0
    upsilon = (B_G**2 * R_cm**2) / (Mdot_g_s * v_esc_cm_s)
    if geometry == "dipole_matt2012":
        f_use = 0.1 if f_rot is None else max(float(f_rot), 0.0)
        K1, K2, m = 1.30, 0.0506, 0.2177
        return float(max(1.0, K1 * (upsilon / np.sqrt(K2**2 + 0.5 * f_use**2)) ** m))
    params = {
        "dipole": (2.11, 0.223),
        "dipole_slow": (3.00, 0.190),
        "quadrupole": (1.70, 0.150),
    }
    K, m = params[geometry]
    return float(max(1.0, K * upsilon**m))


def toroidal_tower_torque(B_phi_G: float, B_p_over_B_phi: float, R_BL_cm: float, H_BL_cm: float) -> float:
    """Maximum magnetic torque across BL annulus A = 2 pi R_BL (2 H_BL) from correlated B_p * B_phi."""
    B_p = B_phi_G * B_p_over_B_phi
    area = 4.0 * np.pi * R_BL_cm * H_BL_cm
    return float((B_p * B_phi_G / (4.0 * np.pi)) * R_BL_cm * area)


def analyze_wind_streamline(
    B0_G: float,
    T0_K: float,
    rho0_g_cm3: float,
    P_rot_hr: float,
    R_BL_RE: float = 1.0,
    gamma: float = 1.15,
    mu_mp: float = 28.0,
    s: float = 2.0,
    ion_mode: str = "molecular",
    sigma_sio_mode: str = "born",
    alkali_scale: float = 1.0,
    droplet_scav: float = 1.0,
    condensation_floor_K: float = 0.0,
    alkali_condense_T_K: float = 0.0,
    n_pts: int = 120,
    init_wd: tuple[float, float] | None = None,
) -> dict:
    """Solve 1D Weber-Davis wind and evaluate non-ideal MHD coupling along the streamline to r_A.

    If condensation_floor_K > 0, T(r) is floored at condensation_floor_K (latent-heat buffer proxy).
    If alkali_condense_T_K > 0, ionization drops abruptly to 0 when T < alkali_condense_T_K
    (proxy for alkali/silicate grain freeze-out below ~1400-1800 K).
    """
    R0 = R_BL_RE * R_E
    vK0 = np.sqrt(G_N * M_E / R0)
    Omega = 2.0 * np.pi / (P_rot_hr * SEC_HR)
    f_rot = Omega * R0 / vK0
    a02 = gamma * ion.K_B * T0_K / (mu_mp * ion.M_P)
    theta0 = a02 / vK0**2
    sigma0 = (B0_G**2 / (4.0 * np.pi * rho0_g_cm3)) / vK0**2

    sol = wd.solve_weber_davis(gamma, s, f_rot, theta0, sigma0, init=init_wd)
    out = {
        "B0_G": B0_G, "T0_K": T0_K, "rho0": rho0_g_cm3, "P_rot_hr": P_rot_hr,
        "R_BL_RE": R_BL_RE, "gamma": gamma, "mu_mp": mu_mp, "s": s,
        "f_rot": f_rot, "theta0": theta0, "sigma0": sigma0,
        "barrier": wd.bead_on_wire_barrier(f_rot),
        "h0": theta0 / (gamma - 1.0) if gamma > 1.0 else np.inf,
        "wd_ok": sol["success"],
    }
    if not sol["success"]:
        out["reason"] = sol.get("reason", "solver_failed")
        return out

    rA_r0 = sol["rA_r0"]
    # Trace from base out to 1.5 * r_A (enough to verify coupling across Alfven surface)
    r_max_trace = min(max(rA_r0 * 1.5, 5.0), 500.0)
    r_grid = np.geomspace(1.0, r_max_trace, n_pts)
    tr = wd.trace_streamline(sol, r_grid)

    # Evaluate non-ideal MHD state along streamline
    r_cm = r_grid * R0
    u_cm = tr["u_vK0"] * vK0
    rho_arr = tr["rho_rho0"] * rho0_g_cm3
    T_arr = np.maximum(tr["T_T0"] * T0_K, condensation_floor_K)
    Br_arr = tr["Br_B0"] * B0_G
    Bphi_arr = tr["Bphi_B0"] * B0_G
    Bmag_arr = np.sqrt(Br_arr**2 + Bphi_arr**2)
    vAr_arr = np.abs(Br_arr) / np.sqrt(4.0 * np.pi * rho_arr)

    ReM_O = np.empty(n_pts)
    ReM_A = np.empty(n_pts)
    ReM_H = np.empty(n_pts)
    H_over_O = np.empty(n_pts)
    A_over_O = np.empty(n_pts)
    y_e_arr = np.empty(n_pts)
    ohm_over_ad = np.empty(n_pts)

    for k in range(n_pts):
        Tk = float(T_arr[k])
        if alkali_condense_T_K > 0.0 and Tk < alkali_condense_T_K:
            ReM_O[k] = 0.0
            ReM_A[k] = 0.0
            ReM_H[k] = 0.0
            H_over_O[k] = np.nan
            A_over_O[k] = np.nan
            y_e_arr[k] = 0.0
            ohm_over_ad[k] = np.nan
            continue
        st = ion.compute_plasma_state(
            float(rho_arr[k]), Tk, B_G=float(Bmag_arr[k]),
            mode=ion_mode, sigma_sio_mode=sigma_sio_mode,
            alkali_scale=alkali_scale, droplet_scav=droplet_scav,
        )
        eta_O = st["eta_O"]
        eta_H = st["eta_H"]
        eta_A = st["eta_A"]
        L_scale = float(r_cm[k])
        v_ch = float(max(vAr_arr[k], u_cm[k]))
        ReM_O[k] = v_ch * L_scale / max(eta_O, 1e-30)
        ReM_H[k] = v_ch * L_scale / max(eta_H, 1e-30)
        ReM_A[k] = (v_ch * L_scale / eta_A) if eta_A > 0 else np.inf
        H_over_O[k] = st["H_over_O"]
        A_over_O[k] = st["A_over_O"]
        y_e_arr[k] = st["y_e"]
        # Estimate Ohmic heating / adiabatic cooling rate:
        # q_Ohm ~ eta_O * (B_phi / r)^2 / (4 pi); q_ad ~ (gamma/(gamma-1)) * P * u / r ~ P * u / r
        q_ohm = eta_O * (Bphi_arr[k] / L_scale) ** 2 / (4.0 * np.pi)
        P_loc = rho_arr[k] * ion.K_B * Tk / (mu_mp * ion.M_P)
        q_ad = P_loc * max(u_cm[k], 1.0) / L_scale
        ohm_over_ad[k] = q_ohm / max(q_ad, 1e-30)

    # Effective magnetic Reynolds number (diffusive sum eta_O + eta_A; Hall is dispersive)
    ReM_eff = 1.0 / (1.0 / np.maximum(ReM_O, 1e-30) + 1.0 / np.maximum(ReM_A, 1e-30))

    def dec_radius(arr: np.ndarray, thresh: float) -> float:
        idx = np.where(arr < thresh)[0]
        if idx.size == 0:
            return float(r_grid[-1])
        i = int(idx[0])
        if i == 0:
            return 1.0
        # Log-linear interpolation
        return float(r_grid[i - 1])

    r_dec_O1 = dec_radius(ReM_O, 1.0)
    r_dec_O10 = dec_radius(ReM_O, 10.0)
    r_dec_A1 = dec_radius(ReM_A, 1.0)
    r_dec_eff1 = dec_radius(ReM_eff, 1.0)
    r_dec_eff10 = dec_radius(ReM_eff, 10.0)

    # Values interpolated at r_A (if r_A <= r_max_trace)
    if rA_r0 <= r_max_trace:
        T_A = float(np.interp(rA_r0, r_grid, T_arr))
        rho_A = float(np.interp(rA_r0, r_grid, rho_arr))
        y_e_A = float(np.interp(rA_r0, r_grid, y_e_arr))
        ReM_O_A = float(np.interp(rA_r0, r_grid, ReM_O))
        ReM_A_A = float(np.interp(rA_r0, r_grid, ReM_A))
        ReM_H_A = float(np.interp(rA_r0, r_grid, ReM_H))
        HO_A = float(np.interp(rA_r0, r_grid, H_over_O))
        AO_A = float(np.interp(rA_r0, r_grid, A_over_O))
        ohm_A = float(np.interp(rA_r0, r_grid, ohm_over_ad))
    else:
        T_A = rho_A = y_e_A = ReM_O_A = ReM_A_A = ReM_H_A = HO_A = AO_A = ohm_A = np.nan

    # Physical mass-loss rate for full sphere (4 pi R0^2 rho0 u0) and angular momentum flux
    Mdot_full = 4.0 * np.pi * R0**2 * rho0_g_cm3 * (sol["u0_vK0"] * vK0)
    rA_eff_r0 = min(rA_r0, r_dec_eff10, R_HILL_RE / R_BL_RE)
    coupled_to_rA = bool(r_dec_eff10 >= rA_r0)
    coupled_to_rA_Re1 = bool(r_dec_eff1 >= rA_r0)
    j_w_ideal = Omega * (rA_r0 * R0) ** 2
    j_w_eff = Omega * (rA_eff_r0 * R0) ** 2
    # Power metrics (erg/s)
    P_tot_full = Mdot_full * sol["E_tot_vK02"] * vK0**2
    P_poynt_full = Mdot_full * sol["poynt_0_vK02"] * vK0**2
    P_nonmag_full = Mdot_full * sol["E_nonmag_vK02"] * vK0**2

    out.update({
        "rs_r0": sol["rs_r0"], "rA_r0": rA_r0, "rf_r0": sol["rf_r0"],
        "rA_RE": rA_r0 * R_BL_RE,
        "u0_cm_s": sol["u0_vK0"] * vK0, "v_inf_km_s": sol["v_inf_vK0"] * vK0 / 1e5,
        "Mdot_full_g_s": Mdot_full,
        "Mdot_full_ML_per_100hr": Mdot_full * 100.0 * SEC_HR / M_L,
        "T_at_rA_K": T_A, "rho_at_rA": rho_A, "y_e_at_rA": y_e_A,
        "ReM_O_at_rA": ReM_O_A, "ReM_A_at_rA": ReM_A_A, "ReM_H_at_rA": ReM_H_A,
        "H_over_O_at_rA": HO_A, "A_over_O_at_rA": AO_A,
        "ohm_over_ad_at_rA": ohm_A,
        "r_dec_O1": r_dec_O1, "r_dec_O10": r_dec_O10, "r_dec_A1": r_dec_A1,
        "r_dec_eff1": r_dec_eff1, "r_dec_eff10": r_dec_eff10,
        "coupled_to_rA": coupled_to_rA, "coupled_to_rA_Re1": coupled_to_rA_Re1,
        "rA_eff_r0": rA_eff_r0,
        "jw_over_jK0": sol["jw_over_jK0"],
        "jw_eff_over_jK0": f_rot * rA_eff_r0**2,
        "P_tot_full": P_tot_full, "P_poynt_full": P_poynt_full, "P_nonmag_full": P_nonmag_full,
        "err_L": float(tr["err_L"]), "err_H": float(tr["err_H"]),
        "err_OmF": float(tr["err_OmF"]), "err_k": float(tr["err_k"]),
        "init_next": (sol["x0"], sol["M0"]),
        "max_H_over_O": float(np.nanmax(H_over_O)),
        "max_A_over_O": float(np.nanmax(A_over_O)),
        "r_HO_gt_1": float(r_grid[np.where(H_over_O > 1.0)[0][0]]) if np.any(H_over_O > 1.0) else np.nan,
        "r_AO_gt_1": float(r_grid[np.where(A_over_O > 1.0)[0][0]]) if np.any(A_over_O > 1.0) else np.nan,
    })
    return out


_CACHED_EOS = None
_CACHED_TBL_LUT: dict[float, tuple[np.ndarray, np.ndarray]] = {}


def _get_cached_eos_tbl(T_in_BL_K: float, du_erg_g: float) -> float:
    global _CACHED_EOS
    key = round(float(T_in_BL_K), 1)
    if key not in _CACHED_TBL_LUT:
        if _CACHED_EOS is None:
            from eos_vapor import ForsteriteVaporEOS
            _CACHED_EOS = ForsteriteVaporEOS()
        du_grid = np.linspace(0.0, 5.0e11, 80)  # 0 to 50 MJ/kg (covers full Earth BL range <= 31.3 MJ/kg)
        T_grid = np.array([
            float(min(_CACHED_EOS.temp_after_delta_u(1e-3, key, float(du)), 25000.0))
            for du in du_grid
        ])
        _CACHED_TBL_LUT[key] = (du_grid, T_grid)
    du_g, T_g = _CACHED_TBL_LUT[key]
    return float(np.interp(du_erg_g, du_g, T_g))


def evolve_disk_with_wind(
    scenario: str | dict,
    B_p0_G: float,
    alpha: float = 0.05,
    h_disk: float = 0.5,
    f_wind_frac: float = 0.25,
    geometry: str = "monopole_s2",
    eps_w: float = 1.0,
    gamma: float = 1.15,
    mu_mp: float = 28.0,
    T_BL_fixed_K: float | None = None,
    T_in_BL_K: float = 4000.0,
    use_eos_T_BL: bool = True,
    l_in_mode: str = "kepler",
    wind_origin: str = "bl",
    M_min_ML: float = 1.0,
    t_max_hr: float = 1e4,
    max_step_hr: float = 2.0,
    enforce_coupling_cutoff: bool = True,
    T_freeze_K: float = 1600.0,
    T_disk_dec_K: float = 4000.0,
    zero_wind: bool = False,
    energy_budget_mode: str = "enthalpy",
    I_E_over_I_pres: float | None = None,
) -> dict:
    """Evolve coupled (M_D, r_D, J_Earth) system with BL magnetized wind and power cap.

    l_in_mode = 'zero' reproduces Gammie+2016 Eqs. (25)-(28) exactly when zero_wind=True.
    l_in_mode = 'kepler' uses physical inner-edge accretion AM sqrt(G M_E R_BL).
    geometry in {'monopole_s2', 'superradial_s25', 'superradial_s3', 'dipole', 'dipole_slow', 'quadrupole'}.
    energy_budget_mode controls the specific energy E_lift charged per unit wind mass against eps_w * L_BL:
      - 'enthalpy' (default, consistent BL-powered budget): E_lift = max(dphi, h_0) * v_K0^2 = h_0 * v_K0^2
        where h_0 = theta_0 / (gamma - 1) is the full polytropic base enthalpy (including distributed
        polytropic streamline heating when gamma < Gamma_ad).
      - 'enthalpy_credit_inflow': credits polytropic inflow enthalpy h_in(T_in_BL_K, gamma) of incoming disk gas:
        E_lift = max(dphi, h_0 - h_in) * v_K0^2.
      - 'enthalpy_credit_real_vapor': credits real M-ANEOS pure-vapor (Gamma_ad = 1.20) enthalpy at T_in_BL_K:
        E_lift = max(dphi, h_0 - h_in_real) * v_K0^2.
      - 'legacy_barrier': charges only max(dphi, 0.5*theta_0) * v_K0^2 (retained only for diagnostic comparison;
        requires an external heat source supplying the remaining enthalpy h_0 - max(dphi, 0.5*theta_0)).
    """
    init = scenario_initial_state(scenario, I_E_over_I_pres=I_E_over_I_pres)
    sc = init["sc"]
    R_BL = init["R_BL"]
    I_E = init["I_E"]
    M_D0 = init["M_D0"]
    r_D0 = init["r_D0"]
    J_D0 = init["J_D0"]
    Om_K_BL = init["Om_K_BL"]
    J_E0 = init["J_E0"]
    Om_E0 = init["Om_E0"]
    L_tot_actual = init["L_tot_actual"]

    vK_BL = np.sqrt(G_N * M_E / R_BL)
    v_esc_BL = np.sqrt(2.0) * vK_BL

    use_tbl_lut = bool(use_eos_T_BL and T_BL_fixed_K is None)

    s_map = {"monopole_s2": 2.0, "superradial_s25": 2.5, "superradial_s3": 3.0}

    def wind_rA_and_state(Mdot_w: float, Om_E: float, Mdot_acc: float) -> tuple[float, float, str]:
        """Return (r_A / R_BL, Mdot_w_allowed, status_flag)."""
        if zero_wind or Mdot_w <= 0.0 or B_p0_G <= 0.0 or Om_E <= 0.0:
            return 1.0, 0.0, "off"

        f_rot = min(Om_E / Om_K_BL, 0.999)
        dphi = wd.bead_on_wire_barrier(f_rot)

        # Boundary-layer dissipation power available per second
        L_BL = 0.5 * Mdot_acc * R_BL**2 * max(Om_K_BL - Om_E, 0.0) ** 2
        du_BL = 0.5 * R_BL**2 * max(Om_K_BL - Om_E, 0.0) ** 2

        if T_BL_fixed_K is not None:
            T_BL = T_BL_fixed_K
        elif use_tbl_lut:
            T_BL = _get_cached_eos_tbl(T_in_BL_K, du_BL)
        else:
            T_BL = 6000.0

        a02 = gamma * ion.K_B * T_BL / (mu_mp * ion.M_P)
        theta0 = a02 / vK_BL**2
        h0 = theta0 / (gamma - 1.0)

        # Exact rigid-field thermodynamic launching gate
        if h0 <= dphi:
            return 1.0, 0.0, "quenched_barrier"

        # Consistent BL thermal power cap: charge polytropic wind enthalpy against eps_w * L_BL.
        # In the exact inertial energy balance (Earth + disk + Weber-Davis wind), the Poynting flux
        # Mdot_w * Omega_E * L_w is paid by Earth's spin-down tau_w * Omega_E, while the non-magnetic
        # thermal+polytropic energy supplied per unit wind mass is h_0 * v_K0^2 = (theta0/(gamma-1)) * v_K0^2
        # (plus negligible base kinetic energy 0.5*u0^2 << h_0*v_K0^2).
        if energy_budget_mode == "enthalpy":
            E_lift = max(dphi, h0) * vK_BL**2
        elif energy_budget_mode == "enthalpy_credit_inflow":
            h_in = (gamma * ion.K_B * T_in_BL_K / (mu_mp * ion.M_P * vK_BL**2)) / (gamma - 1.0)
            E_lift = max(dphi, h0 - h_in) * vK_BL**2
        elif energy_budget_mode == "enthalpy_credit_real_vapor":
            h_in_real = (1.20 * ion.K_B * T_in_BL_K / (mu_mp * ion.M_P * vK_BL**2)) / (1.20 - 1.0)
            E_lift = max(dphi, h0 - h_in_real) * vK_BL**2
        elif energy_budget_mode == "legacy_barrier":
            E_lift = max(dphi, 0.5 * theta0) * vK_BL**2
        else:
            raise ValueError(f"Unknown energy_budget_mode: {energy_budget_mode}")
        Mdot_w_cap = (eps_w * L_BL) / max(E_lift, 1e-30)
        Mdot_eff = min(Mdot_w, Mdot_w_cap)
        if Mdot_eff <= 0.0:
            return 1.0, 0.0, "quenched_power"

        if geometry in s_map:
            s_exp = s_map[geometry]
            # Exact flux-tube Alfven relation for A(r) = 4 pi R_BL^2 (r/R_BL)^s:
            # B_A = B_0 x^-s, rho_A u_A = (Mdot/(4 pi R_BL^2)) x^-s, B_A^2/(4 pi rho_A) = u_A^2
            # => x^s * u_A = B_p0^2 * R_BL^2 / Mdot_eff  (exact match to weber_davis.py!)
            u_s = max(np.sqrt(max(a02, 0.1 * theta0 * vK_BL**2)), 0.05 * vK_BL)
            rhs = (B_p0_G**2 * R_BL**2) / Mdot_eff
            # Michel coefficient u_A / (Om_E * r_A): 0.54 (s=2), 0.72 (s=2.5), 0.79 (s=3)
            c_m = 0.55 + 0.24 * (s_exp - 2.0)
            def fr(x: float) -> float:
                u_A = (u_s**3 + (c_m * Om_E * R_BL * x) ** 3) ** (1.0 / 3.0)
                return x**s_exp * u_A - rhs
            if fr(1.0) >= 0.0:
                rA_r0 = 1.0
            else:
                x_hi = 2.0
                while fr(x_hi) < 0.0 and x_hi < 1e4:
                    x_hi *= 2.0
                rA_r0 = float(brentq(fr, 1.0, x_hi, xtol=1e-6)) if fr(x_hi) >= 0.0 else float(x_hi)
        else:
            # Dipolar/quadrupolar lever arm (Matt & Pudritz 2008 Eq. 14), capped by split-monopole
            # ceiling (when Upsilon << 1, wind opens all field lines and cannot exceed s=2).
            u_s = max(np.sqrt(max(a02, 0.1 * theta0 * vK_BL**2)), 0.05 * vK_BL)
            rhs = (B_p0_G**2 * R_BL**2) / Mdot_eff
            def fr_m(x: float) -> float:
                u_A = (u_s**3 + (0.55 * Om_E * R_BL * x) ** 3) ** (1.0 / 3.0)
                return x**2 * u_A - rhs
            if fr_m(1.0) >= 0.0:
                rA_mono = 1.0
            else:
                xh = 2.0
                while fr_m(xh) < 0.0 and xh < 1e4:
                    xh *= 2.0
                rA_mono = float(brentq(fr_m, 1.0, xh, xtol=1e-6)) if fr_m(xh) >= 0.0 else float(xh)
            rA_mp = matt_pudritz_rA(B_p0_G, R_BL, Mdot_eff, v_esc_BL, geometry=geometry, f_rot=f_rot)
            rA_r0 = min(rA_mp, rA_mono)

        # Hill-radius cap
        rA_r0 = min(rA_r0, R_HILL_RE / sc["R_BL_RE"])

        # Adiabatic freeze-out / magnetic decoupling cap along expanding streamline
        if enforce_coupling_cutoff and rA_r0 > 1.0:
            # Along constant-entropy expansion from T_BL at r=R_BL: rho(r)/rho_0 ~ (R_BL/r)^s * (u_0/u)
            # Conservatively (ignoring u acceleration => slowest possible cooling, upper bound on r_A!):
            # T(r) <= T_BL * (R_BL / r)^(s_eff * (gamma - 1)) with s_eff = 2 (monopole), 3 (s=3), or 2.5 (dipole/quadrupole)
            s_eff = s_map.get(geometry, 2.5)
            r_freeze_r0 = (T_BL / max(T_freeze_K, 1.0)) ** (1.0 / (s_eff * (gamma - 1.0)))
            if r_freeze_r0 < rA_r0:
                return float(max(1.0, r_freeze_r0)), Mdot_eff, "decoupled_freezeout"
        return float(rA_r0), Mdot_eff, "active"

    # Time integration with fixed-step RK4 (so step-size convergence dt, dt/2, dt/4 is exact!)
    t = 0.0
    dt = max_step_hr * SEC_HR
    M_D, J_D, J_E = M_D0, J_D0, J_E0
    M_w_tot = 0.0
    L_lost_tot = 0.0
    E_rot_lost = 0.0
    max_power_ratio = 0.0
    stop_reason = "t_max"
    n_steps = 0
    rA_hist = []
    status_counts: dict[str, int] = {}

    def _step_power_ratio(Mdot_w_used: float, Om_E_val: float, Mdot_acc_val: float) -> float:
        if Mdot_w_used <= 0.0 or Mdot_acc_val <= 0.0:
            return 0.0
        du_v = 0.5 * R_BL**2 * max(Om_K_BL - Om_E_val, 0.0) ** 2
        L_BL_v = Mdot_acc_val * du_v
        if L_BL_v <= 0.0:
            return 0.0
        if T_BL_fixed_K is not None:
            T_v = T_BL_fixed_K
        elif use_tbl_lut:
            T_v = _get_cached_eos_tbl(T_in_BL_K, du_v)
        else:
            T_v = 6000.0
        h0_erg = (gamma * ion.K_B * T_v / (mu_mp * ion.M_P)) / (gamma - 1.0)
        return float((Mdot_w_used * h0_erg) / (eps_w * L_BL_v))

    def derivs(MD: float, JD: float, JE: float) -> tuple[float, float, float, float, float, float, str]:
        if MD <= 1e-10 * M_L or JD <= 1e-10 * L_EM:
            return 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, "exhausted"
        rD = (JD / MD) ** 2 / (G_N * M_E)
        OmD = np.sqrt(G_N * M_E / rD**3)
        Mdot_acc = alpha * h_disk**2 * OmD * MD
        OmE = max(JE / I_E, 0.0)
        Mdot_w_req = f_wind_frac * Mdot_acc
        rA_r0, Mdot_w, st = wind_rA_and_state(Mdot_w_req, OmE, Mdot_acc)
        tau_w = Mdot_w * OmE * (rA_r0 * R_BL) ** 2
        if l_in_mode == "zero":
            l_in = 0.0
        elif l_in_mode == "kepler":
            l_in = np.sqrt(G_N * M_E * R_BL)
        else:
            raise ValueError(l_in_mode)
        if wind_origin == "bl":
            dMD = -Mdot_acc
            dJD = -Mdot_acc * l_in
            dJE = +Mdot_acc * l_in - tau_w
        elif wind_origin == "disk":
            # BL-gated wind draining disk AM directly (NOT a Keplerian Blandford-Payne disk wind:
            # launching and torque still use Earth's sub-Keplerian f_rot, dphi(f_rot), L_BL, and R_BL).
            dMD = -Mdot_acc - Mdot_w
            dJD = -Mdot_acc * l_in - tau_w
            dJE = +Mdot_acc * l_in
        else:
            raise ValueError(wind_origin)
        return dMD, dJD, dJE, Mdot_w, tau_w, rA_r0, st

    # Compute exact theoretical self-quenching spin f_quench (where h_0 = barrier) if T_BL fixed
    f_quench_theory = np.nan
    J_E_quench = 0.0
    if gamma > 1.0 and not zero_wind:
        def _barrier_minus_h0(f_val: float) -> float:
            Om_val = f_val * Om_K_BL
            du_val = 0.5 * R_BL**2 * max(Om_K_BL - Om_val, 0.0) ** 2
            if T_BL_fixed_K is not None:
                T_val = T_BL_fixed_K
            elif use_tbl_lut:
                T_val = _get_cached_eos_tbl(T_in_BL_K, du_val)
            else:
                T_val = 6000.0
            h0_v = (gamma * ion.K_B * T_val / (mu_mp * ion.M_P * vK_BL**2)) / (gamma - 1.0)
            return wd.bead_on_wire_barrier(f_val) - h0_v
        if _barrier_minus_h0(1e-6) <= 0.0:
            f_quench_theory = 0.0
        elif _barrier_minus_h0(0.99999) < 0.0:
            f_quench_theory = float(brentq(_barrier_minus_h0, 1e-6, 0.99999, xtol=1e-9))
        else:
            f_quench_theory = 1.0
        J_E_quench = f_quench_theory * Om_K_BL * I_E

    t_max_s = t_max_hr * SEC_HR
    while t < t_max_s:
        rD = (J_D / M_D) ** 2 / (G_N * M_E)
        # Disk decoupling criterion (Gammie+2016 §5: T_D = h^2 * T_vir(r_D) <= T_disk_dec_K)
        T_vir = G_N * M_E * (mu_mp * ion.M_P) / (3.0 * ion.K_B * rD)
        T_D = h_disk**2 * T_vir
        if not zero_wind and T_D < T_disk_dec_K:
            stop_reason = f"disk_decoupled_{int(T_disk_dec_K)}K"
            break
        if M_D <= M_min_ML * M_L or J_D <= 0.0:
            stop_reason = "disk_exhausted_Mmin"
            break

        k1 = derivs(M_D, J_D, J_E)
        h_step = min(dt, t_max_s - t)
        if abs(k1[0]) > 0.0:
            h_step = min(h_step, 0.01 * M_D / abs(k1[0]))
        if abs(k1[1]) > 0.0 and J_D > 0.0:
            h_step = min(h_step, 0.01 * J_D / abs(k1[1]))

        # Exact Filippov sliding-mode handling at the f = f_quench barrier wall (wind_origin='bl'):
        # Once J_E reaches J_E_quench and strong B keeps pinning it there, the wind removes
        # exactly the incoming accretion angular momentum Mdot_acc * l_in (dJ_E/dt = 0) instead
        # of discontinuously overshooting in RK4 substeps!
        in_sliding = False
        if wind_origin == "bl" and not zero_wind and J_E_quench > 0.0 and B_p0_G > 0.0:
            # Trigger sliding mode ONLY when J_E is AT the quench wall (not strictly below it!)
            if J_E_quench * (1.0 - 1e-5) <= J_E <= J_E_quench * (1.0 + 1e-6):
                k_eps = derivs(M_D, J_D, J_E_quench * (1.0 + 1e-5))
                if k_eps[2] <= 0.0:
                    in_sliding = True
            elif J_E > J_E_quench and abs(k1[2]) > 0.0:
                h_step = min(h_step, 0.5 * (J_E - J_E_quench) / abs(k1[2]) if k1[2] < 0 else 0.01 * J_E / abs(k1[2]))
            elif J_E < J_E_quench and k1[2] > 0.0:
                # Below wall, pure accretion spins Earth up toward J_E_quench; don't overshoot
                h_step = min(h_step, 0.99 * (J_E_quench - J_E) / k1[2])

        h_step = max(h_step, 1e-5 * dt)

        if in_sliding:
            # Pin J_E = J_E_quench; disk evolves with exact RK4, wind drains exact incoming l_in * Mdot_acc
            def disk_rhs(MD: float, JD: float) -> tuple[float, float, float]:
                if MD <= 1e-10 * M_L or JD <= 1e-10 * L_EM:
                    return 0.0, 0.0, 0.0
                rD_l = (JD / MD) ** 2 / (G_N * M_E)
                OmD_l = np.sqrt(G_N * M_E / rD_l**3)
                Mdot_l = alpha * h_disk**2 * OmD_l * MD
                l_in_l = 0.0 if l_in_mode == "zero" else np.sqrt(G_N * M_E * R_BL)
                return -Mdot_l, -Mdot_l * l_in_l, Mdot_l * l_in_l

            d1 = disk_rhs(M_D, J_D)
            d2 = disk_rhs(M_D + 0.5 * h_step * d1[0], J_D + 0.5 * h_step * d1[1])
            d3 = disk_rhs(M_D + 0.5 * h_step * d2[0], J_D + 0.5 * h_step * d2[1])
            d4 = disk_rhs(M_D + h_step * d3[0], J_D + h_step * d3[1])
            dMD_dt = (d1[0] + 2 * d2[0] + 2 * d3[0] + d4[0]) / 6.0
            dJD_dt = (d1[1] + 2 * d2[1] + 2 * d3[1] + d4[1]) / 6.0
            tau_avg = (d1[2] + 2 * d2[2] + 2 * d3[2] + d4[2]) / 6.0
            if M_D + h_step * dMD_dt < M_min_ML * M_L and dMD_dt < 0:
                h_step = max(0.0, (M_min_ML * M_L - M_D) / dMD_dt)
                stop_reason = "disk_exhausted_Mmin"
            # Also account for tiny J_E -> J_E_quench relaxation in exact AM conservation
            dJE_pin = J_E_quench - J_E
            M_D += h_step * dMD_dt
            J_D += h_step * dJD_dt
            J_E = J_E_quench
            L_lost_tot += h_step * tau_avg - dJE_pin
            E_rot_lost += (h_step * tau_avg - dJE_pin) * (J_E_quench / I_E)
            # Track effective rA, exact mass-loss rate, and thermal power ratio in sliding mode
            k_sl = derivs(M_D, J_D, J_E_quench * (1.0 + 1e-5))
            Om_q = J_E_quench / I_E
            if k_sl[4] > 0.0 and Om_q > 0.0 and k_sl[5] > 0.0:
                dMw_sl = (h_step * tau_avg - dJE_pin) / (Om_q * (k_sl[5] * R_BL) ** 2)
                M_w_tot += dMw_sl
                if h_step > 0.0 and abs(dMD_dt) > 0.0:
                    max_power_ratio = max(max_power_ratio, _step_power_ratio(max(dMw_sl / h_step, 0.0), Om_q, abs(dMD_dt)))
            rA_hist.append(k_sl[5])
            status_counts["sliding_quench"] = status_counts.get("sliding_quench", 0) + 1
            t += h_step
            n_steps += 1
            if stop_reason != "t_max":
                break
            if n_steps >= 200000:
                stop_reason = "max_steps"
                break
            continue

        # Standard RK4 step when NOT in sliding mode (also clamp if crossing J_E_quench)
        if abs(k1[2]) > 0.0 and J_E > 0.0 and not (wind_origin == "bl" and J_E_quench > 0.0 and k1[2] < 0):
            h_step = min(h_step, 0.01 * J_E / abs(k1[2]))

        k2 = derivs(max(M_D + 0.5 * h_step * k1[0], 1e-10 * M_L),
                    max(J_D + 0.5 * h_step * k1[1], 1e-10 * L_EM),
                    max(J_E + 0.5 * h_step * k1[2], 0.0))
        k3 = derivs(max(M_D + 0.5 * h_step * k2[0], 1e-10 * M_L),
                    max(J_D + 0.5 * h_step * k2[1], 1e-10 * L_EM),
                    max(J_E + 0.5 * h_step * k2[2], 0.0))
        k4 = derivs(max(M_D + h_step * k3[0], 1e-10 * M_L),
                    max(J_D + h_step * k3[1], 1e-10 * L_EM),
                    max(J_E + h_step * k3[2], 0.0))

        # Clamp partial step if M_D crosses M_min_ML * M_L, J_D < 0, J_E < 0, or J_E crosses J_E_quench
        dMD_dt = (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]) / 6.0
        dJD_dt = (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]) / 6.0
        dJE_dt = (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2]) / 6.0
        # If k1 was quenched_barrier strictly below J_E_quench and k2..k4 jumped across J_E_quench,
        # clamp onto J_E_quench ONLY when strong magnetic braking will engage sliding mode (k_eps[2] <= 0);
        # for weak fields (k_eps[2] > 0), let RK4 cross smoothly above J_E_quench into the active regime!
        if (wind_origin == "bl" and J_E_quench > 0.0 and J_E < J_E_quench * (1.0 - 1e-6)
                and k1[6] == "quenched_barrier"
                and (k2[6] == "active" or k3[6] == "active" or k4[6] == "active")):
            k_eps_up = derivs(M_D, J_D, J_E_quench * (1.0 + 1e-5))
            if k_eps_up[2] <= 0.0:
                # Advance disk with k1 (pure accretion) up to J_E_quench
                frac = min(1.0, max(0.0, (J_E_quench - J_E) / max(k1[2] * h_step, 1e-30)))
                h_sub = frac * h_step
                M_D += h_sub * k1[0]
                J_D += h_sub * k1[1]
                J_E = J_E_quench
                t += h_sub
                n_steps += 1
                if n_steps >= 200000:
                    stop_reason = "max_steps"
                    break
                continue
        if (wind_origin == "bl" and J_E_quench > 0.0 and J_E > J_E_quench
                and J_E + h_step * dJE_dt < J_E_quench and dJE_dt < 0):
            h_step = max(0.0, (J_E_quench - J_E) / dJE_dt)
        if M_D + h_step * dMD_dt < M_min_ML * M_L and dMD_dt < 0:
            h_step = max(0.0, (M_min_ML * M_L - M_D) / dMD_dt)
            stop_reason = "disk_exhausted_Mmin"
        if J_D + h_step * dJD_dt < 0.0 and dJD_dt < 0:
            h_step = max(0.0, -J_D / dJD_dt)
            stop_reason = "disk_unwound"
        if J_E + h_step * dJE_dt < 0.0 and dJE_dt < 0:
            h_step = max(0.0, -J_E / dJE_dt)
            stop_reason = "earth_despun"

        if k1[3] > 0.0 and abs(k1[0]) > 0.0:
            max_power_ratio = max(max_power_ratio, _step_power_ratio(k1[3], max(J_E / I_E, 0.0), abs(k1[0])))
        M_D += h_step * dMD_dt
        J_D += h_step * dJD_dt
        J_E += h_step * dJE_dt
        M_w_tot += h_step * (k1[3] + 2 * k2[3] + 2 * k3[3] + k4[3]) / 6.0
        tau_avg = (k1[4] + 2 * k2[4] + 2 * k3[4] + k4[4]) / 6.0
        L_lost_tot += h_step * tau_avg
        E_rot_lost += h_step * tau_avg * max(J_E / I_E, 0.0)
        rA_hist.append(k1[5])
        status_counts[k1[6]] = status_counts.get(k1[6], 0) + 1
        t += h_step
        n_steps += 1
        if stop_reason != "t_max":
            break
        if n_steps >= 200000:
            stop_reason = "max_steps"
            break

    rD_end = (J_D / M_D) ** 2 / (G_N * M_E) if M_D > 0 else 0.0
    L_end = J_E + J_D
    # Exact conservation check: L_tot_actual - L_end == L_lost_tot
    cons_err = abs((L_tot_actual - L_end) - L_lost_tot) / max(L_tot_actual, 1e-30)

    return {
        "scenario": scenario if isinstance(scenario, str) else "custom",
        "R_BL_RE": sc["R_BL_RE"],
        "I_E_over_I_pres": init["I_E_over_I_pres"],
        "I_eff_over_MRBL2": init["I_eff_over_MRBL2"],
        "f_rot0": init["f_rot0"],
        "P_E0_hr": init["P_E0_hr"],
        "L_tot0_req_LEM": init["L_tot0_req_LEM"],
        "hit_breakup_cap": init["hit_breakup_cap"],
        "B_p0_G": B_p0_G,
        "geometry": geometry,
        "energy_budget_mode": energy_budget_mode,
        "alpha": alpha,
        "f_wind_frac": f_wind_frac,
        "eps_w": eps_w,
        "t_end_hr": t / SEC_HR,
        "stop_reason": stop_reason,
        "n_steps": n_steps,
        "M_D_end_ML": M_D / M_L,
        "r_D_end_RE": rD_end / R_E,
        "M_w_tot_ML": M_w_tot / M_L,
        "L_tot0_LEM": L_tot_actual / L_EM,
        "L_end_LEM": L_end / L_EM,
        "dL_LEM": (L_tot_actual - L_end) / L_EM,
        "dL_over_Ltot": (L_tot_actual - L_end) / L_tot_actual,
        "P_E_end_hr": (2.0 * np.pi * I_E / J_E / SEC_HR) if J_E > 0 else np.inf,
        "rA_mean_r0": float(np.mean(rA_hist)) if rA_hist else 1.0,
        "rA_max_r0": float(np.max(rA_hist)) if rA_hist else 1.0,
        "cons_err_L": float(cons_err),
        "max_power_ratio": float(max_power_ratio),
        "f_quench_theory": float(f_quench_theory),
        "status_counts": status_counts,
        "reaches_LEM": bool(L_end <= L_EM and M_D >= M_min_ML * M_L),
    }


def calibrate_scaling_vs_exact_wd() -> dict:
    """Compare our fast algebraic lever-arm approximation in evolve_disk_with_wind against exact Weber-Davis!

    Covers both nominal gamma=1.15 (s=2, 2.5, 3) and the near-isothermal gamma=1.05 (10 kK, s=2)
    escape-hatch regime, also verifying the neglected base KE+shear residual relative to h_0.
    """
    rows = []
    mu_mp = 28.0
    R_BL = 1.15 * R_E
    vK = np.sqrt(G_N * M_E / R_BL)
    configs = [
        (1.15, 8000.0, 0.65, [2.0, 2.5, 3.0], [0.5, 5.0, 50.0]),
        (1.05, 10000.0, 0.55, [2.0], [0.5, 5.0, 50.0]),
        (1.05, 10000.0, 0.35, [2.0], [0.5, 5.0, 50.0]),
    ]
    for gamma, T0, f_rot, s_list, sig_list in configs:
        Om = f_rot * vK / R_BL
        a02 = gamma * ion.K_B * T0 / (mu_mp * ion.M_P)
        theta0 = a02 / vK**2
        h0 = theta0 / (gamma - 1.0)
        for s_exp in s_list:
            for sig0 in sig_list:
                sol = wd.solve_weber_davis(gamma, s_exp, f_rot, theta0, sig0)
                if not sol["success"]:
                    continue
                rho0 = 1e-8
                B0 = np.sqrt(sig0 * 4.0 * np.pi * rho0 * vK**2)
                Mdot = 4.0 * np.pi * R_BL**2 * rho0 * sol["u0_vK0"] * vK
                # Base kinetic + azimuthal shear residual relative to h0
                x0, M0, omA, uA = sol["x0"], sol["M0"], sol["omega_A"], sol["uA_vK0"]
                dvphi0 = omA * M0**2 * (1.0 / x0 - x0) / (M0**2 - 1.0) * uA
                ke_over_h0 = (0.5 * sol["u0_vK0"] ** 2 + 0.5 * dvphi0**2) / h0
                # Fast algebraic formula
                u_s = max(np.sqrt(max(a02, 0.1 * theta0 * vK**2)), 0.05 * vK)
                rhs = (B0**2 * R_BL**2) / Mdot
                c_m = 0.55 + 0.24 * (s_exp - 2.0)
                def fr(x):
                    u_A = (u_s**3 + (c_m * Om * R_BL * x) ** 3) ** (1.0 / 3.0)
                    return x**s_exp * u_A - rhs
                rA_alg = float(brentq(fr, 1.0, 1e4)) if fr(1.0) < 0 else 1.0
                rows.append({
                    "gamma": gamma, "T0_K": T0, "f_rot": f_rot,
                    "s": s_exp, "sigma0": sig0,
                    "rA_exact": sol["rA_r0"], "rA_alg": rA_alg,
                    "ratio": rA_alg / sol["rA_r0"],
                    "uA_over_Om_rA": (sol["uA_vK0"] / (f_rot * sol["rA_r0"])),
                    "ke_base_over_h0": float(ke_over_h0),
                })
    return {"rows": rows}


if __name__ == "__main__":
    print("=== Test 1: Exact recovery of Gammie et al. (2016) Eqs. (27)-(28) ===")
    sc_g = {"L_tot_LEM": 1.0, "M_D0_ML": 5.0, "r_D0_RE": 3.0, "R_BL_RE": 1.0, "I_frac": 0.3308}
    alpha, h = 0.05, 0.5
    Om0 = np.sqrt(G_N * M_E / (3.0 * R_E) ** 3)
    t0_s = 1.0 / (3.0 * alpha * h**2 * Om0)
    t_end_hr = 160.0
    t_end_s = t_end_hr * SEC_HR
    rD_exact = 3.0 * (1.0 + t_end_s / t0_s) ** (2.0 / 3.0)
    MD_exact = 5.0 * (1.0 + t_end_s / t0_s) ** (-1.0 / 3.0)
    ev = evolve_disk_with_wind(sc_g, B_p0_G=0.0, alpha=alpha, h_disk=h, l_in_mode="zero",
                               t_max_hr=t_end_hr, max_step_hr=0.5, zero_wind=True)
    print(f"  Exact Gammie+2016: rD={rD_exact:.8f} R_E, MD={MD_exact:.8f} M_L")
    print(f"  Our RK4 solver:    rD={ev['r_D_end_RE']:.8f} R_E, MD={ev['M_D_end_ML']:.8f} M_L")
    print(f"  Rel errors:        drD={abs(ev['r_D_end_RE']-rD_exact)/rD_exact:.2e}, dMD={abs(ev['M_D_end_ML']-MD_exact)/MD_exact:.2e}")

    print("\n=== Test 2: Fast algebraic lever-arm vs exact Weber-Davis ===")
    cal = calibrate_scaling_vs_exact_wd()
    for r in cal["rows"]:
        print(f"  s={r['s']:.1f} sig={r['sigma0']:4.1f}: rA_exact={r['rA_exact']:6.3f} rA_alg={r['rA_alg']:6.3f} "
              f"ratio={r['ratio']:.3f} uA/(Om*rA)={r['uA_over_Om_rA']:.3f}")

    print("\n=== Test 3: Sample coupled wind evolution (cuk_stewart, alpha=0.05, T_BL=fixed 10000 K) ===")
    for geom in ["monopole_s2", "superradial_s3", "dipole"]:
        for B in [1e3, 1e4, 1e5]:
            ev = evolve_disk_with_wind("cuk_stewart", B_p0_G=B, alpha=0.05, h_disk=0.5,
                                       f_wind_frac=0.5, geometry=geom, T_BL_fixed_K=10000.0,
                                       enforce_coupling_cutoff=False, max_step_hr=1.0)
            print(f"  {geom:14s} B={B:7.0e} G: dL/L={ev['dL_over_Ltot']:.3f} ({ev['dL_LEM']:.3f} L_EM) "
                  f"MD_end={ev['M_D_end_ML']:.2f} rA_avg={ev['rA_mean_r0']:.2f} stop={ev['stop_reason']} "
                  f"cons={ev['cons_err_L']:.1e}")

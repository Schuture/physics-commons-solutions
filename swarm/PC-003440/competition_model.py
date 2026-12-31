"""
competition_model.py
Unified Incremental Strain-Path Three-Mode Hydrogen-Assisted Crack-Initiation Model
and Explicit Dimensionless Control Numbers (Pi_trans, Pi_IG/TG, Pi_slip/HEDE, Pi_diff).

Competes three crack-initiation pathways dynamically as tensile strain eps(t) = eps_dot * t
increases from 0 in an initially crack-free bulk metal:
  1. Mode IG-Slip  : Arrested planar slip-band dislocation pileup at a GB, thin twin lamella,
                     or precipitate interface + stress-driven local H drift -> decohesion:
                     sigma_1^tip(Delta_dt(eps)) + sigma_nn^app(eps) >= sigma_c^GB(theta_tip)
                     subject to slip arrest (Pi_trans > 1).
  2. Mode TG-Slip  : Intragranular slip-band HESIV nanovoid nucleation & growth to shear-band
                     ligament coalescence at peak slip Delta_dt(eps) = h_SB * gamma_p_crit:
                     df/d(gamma_p) = g_nuc(theta_SB) + 1.5*f*sinh(1.5*T_triax) -> f_c(theta_SB).
  3. Mode IG-NoSlip: Direct HEDE at preexisting microstructural/surface stress concentrators
                     (cuboidal carbides, inclusions, triple junctions, surface flaws) without
                     nearby slip: K_t_flaw * sigma_app(eps) * sin^2(phi) >= sigma_c^GB(theta_flaw).

ONE unified Ni grain-boundary cohesive law (sigma_c0_GB = 15.5 GPa, chi_HEDE = 0.50,
E_b_GB = 0.210-0.215 eV) and ONE unified HESIV vacancy-coalescence law (g_nuc_v0 = 3.0e-6,
E_fv0 = 1.40 eV, E_b_vH = 0.26 eV, n_vH_max = 3.0, f_c0 = 0.15, f_c_H = 0.035) are used
across Alloy 725, Pure Ni, and Alloy 718 without fitting fracture-mode transitions.
Note: Intragranular (TG-Slip) initiation in Alloy 718 is conditional on an assumed elevated
local stress triaxiality T above uniaxial 1/3 (T_crit = 0.75 at 1500 appm, 0.83 at 3000 appm)
and a flaw size below a_flaw_crit (3.87 um at 3000 appm); at uniaxial T = 1/3 both Alloy 718
cases initiate at the boundary (IG-Slip) or at flaws (IG-NoSlip for a_flaw = 4.5 um at 3000 appm).
"""
import numpy as np
from dataclasses import dataclass

R_GAS = 8.314462618     # J/(mol K)
EV_TO_JMOL = 96485.33212


@dataclass
class MaterialParams:
    name: str
    E: float                # Young's modulus (Pa)
    mu: float               # Shear modulus (Pa)
    nu: float               # Poisson's ratio
    b: float                # Burgers vector magnitude (m)
    sigma_y: float          # Macroscopic yield strength (Pa)
    K_hard: float           # Power-law hardening prefactor (Pa): sigma_true = sigma_y + K_hard * eps_p^n_hard
    n_hard: float           # Strain-hardening exponent
    tau_f_int: float        # Grain-interior slip friction stress (Pa)
    tau_f_pdz: float        # Precipitate-denuded CTB channel friction stress (Pa)
    d_grain: float          # Mean grain diameter (m)
    h_SB: float             # Active slip-band thickness (m)
    D_app: float            # Apparent H diffusivity at 300 K (m^2/s)
    D_lat: float            # Lattice H diffusivity at 300 K (m^2/s)
    V_H: float              # Partial molar volume of H (m^3/mol)
    N_T_precip: float       # Matrix precipitate trap atomic fraction (0 for pure Ni)
    E_b_precip_kJ: float    # Precipitate trap binding energy (kJ/mol)
    E_b_GB_eV: float        # General HAGB H segregation energy (eV, positive magnitude)
    E_b_S3_eV: float        # Coherent Sigma3 TB H segregation energy (eV, positive magnitude)
    sigma_c0_GB: float      # Clean general HAGB cohesive strength (Pa)
    sigma_c0_S3: float      # Clean Sigma3 CTB cohesive strength (Pa)
    chi_HEDE: float         # Fractional cohesive strength loss at theta_GB = 1
    tau_trans_twin: float   # Slip-transmission shear stress barrier of thin twin lamella (Pa)
    tau_trans_HAGB: float   # Slip-transmission shear stress barrier of general HAGB (Pa)
    a_flaw_typ: float       # Upper-tail carbide/FIB flaw half-size for deterministic race (m)
    rho_flaw_eff: float     # Effective SGP-blunted flaw root radius (m)
    g_nuc_v0: float         # H-free surviving vacancy generation rate per unit shear (Saito L-TDS)
    E_fv0_eV: float         # Clean vacancy formation energy in Ni (eV)
    E_b_vH_eV: float        # H-vacancy binding energy per H atom (eV)
    n_vH_max: float         # Effective H atoms stabilizing a vacancy in slip band
    f_c0: float             # H-free critical void volume fraction for coalescence
    f_c_H: float            # H-assisted shear-band ligament coalescence void fraction
    eta_sh_max: float       # Max H elastic shielding factor (Yang et al. 2025: 0.35)
    C_s1_band: float        # Converged 2D multi-plane pileup opening factor at x = -1.0*h_SB
    C_sh_band: float        # Converged 2D multi-plane pileup hydrostatic factor at x = -1.0*h_SB
    slip_conc_factor: float # Band plastic shear concentration lambda_SB: Delta_dt(eps_p) ~ lambda_SB * L * eps_p


def get_alloy725_params():
    """
    Mechanistically calibrated parameters for age-hardened Ni-based Alloy 725:
      - E=204 GPa, mu=78 GPa, nu=0.31, b=0.250 nm (UNS N07725 standard)
      - d_grain=105 um (PMC6107512 Hanson et al. 2018: ASTM 3-4, 90-125 um, same bar as PMC466962)
      - h_SB=60 nm (PMC7524752 Zhang et al. 2020: ~40 nm gamma''-denuded channel each side of CTB)
      - D_app=5.8 um^2/h = 1.611e-15 m^2/s (PMC466962), D_lat=1.54e-14 m^2/s (PMC11117190 Table 4)
      - E_b_precip=25.0 kJ/mol (PMC11117190 Table 3 gamma'': 23.15-27.01 kJ/mol), N_T=3000 appm
      - Unified Ni GB law: E_b_GB=0.210 eV (PMC11117190 Table 3: 20.26 kJ/mol),
        E_b_S3=0.020 eV (arXiv:2512.02979 Fig. 12b), sigma_c0_GB=15.5 GPa, sigma_c0_S3=21.6 GPa,
        chi_HEDE=0.50 (arXiv:2606.12238 slow-fracture Ni GB 50% limit)
      - Unified HESIV law: g_nuc_v0=3.0e-6 (Saito L-TDS single planar band), E_fv0=1.40 eV,
        E_b_vH=0.26 eV, n_vH_max=3.0, f_c0=0.15, f_c_H=0.035 (PMC11117190 Sec. 2.3.6.4)
      - a_flaw_typ=4.5 um (PMC466962: ~10 um cuboidal carbides, 4-7 um FIB marks), rho_flaw_eff=260 nm
      - C_s1_band=1.21, C_sh_band=0.437 (converged 2D multi-plane pileup solver at x = -1.0*h_SB)
      - slip_conc_factor=0.14 (mesoscale closure: Delta_dt ~ 0.4-0.5 um at eps ~ 0.08 for L ~ 45 um).
    """
    return MaterialParams(
        name="Alloy 725",
        E=204e9, mu=78e9, nu=0.31, b=0.250e-9,
        sigma_y=950e6, K_hard=850e6, n_hard=0.45,
        tau_f_int=310e6, tau_f_pdz=110e6,
        d_grain=105e-6, h_SB=60e-9,
        D_app=5.8e-12 / 3600.0, D_lat=1.54e-14, V_H=2.0e-6,
        N_T_precip=3000e-6, E_b_precip_kJ=25.0,
        E_b_GB_eV=0.210, E_b_S3_eV=0.020,
        sigma_c0_GB=15.5e9, sigma_c0_S3=21.6e9, chi_HEDE=0.50,
        tau_trans_twin=11.0e9, tau_trans_HAGB=7.5e9,
        a_flaw_typ=4.5e-6, rho_flaw_eff=260e-9,
        g_nuc_v0=3.0e-6, E_fv0_eV=1.40, E_b_vH_eV=0.26, n_vH_max=3.0,
        f_c0=0.15, f_c_H=0.035,
        eta_sh_max=0.35,
        C_s1_band=1.21, C_sh_band=0.437,
        slip_conc_factor=0.14,
    )


def get_pure_ni_params():
    """
    Mechanistically calibrated parameters for annealed 99.9 wt% pure Ni (arXiv:2512.02979 Quan et al. 2025):
      - E=209 GPa, mu=80 GPa, nu=0.30 (arXiv:2606.12238 Table II), b=0.249 nm
      - d_grain=101 um (arXiv:2512.02979 Sec. 2.1)
      - Flow curve Fig. 4: sigma_y=80 MPa, K_hard=520 MPa, n_hard=0.42
      - No gamma'' precipitates: N_T_precip=0, tau_f_pdz=tau_f_int=26 MPa (no PDZ along Sigma3)
      - H-planarized band width h_SB = 60 nm (narrowed from 200 nm wavy H-free Ni)
      - D_lat = D_app = 1.54e-14 m^2/s at 300 K (PMC11117190 Table 4)
      - EXACT SAME unified Ni GB cohesive law (sigma_c0_GB=15.5 GPa, sigma_c0_S3=21.6 GPa,
        chi_HEDE=0.50, E_b_GB=0.215 eV, E_b_S3=0.020 eV) and HESIV law (g_nuc_v0=3.0e-6, f_c_H=0.035).
    """
    return MaterialParams(
        name="Pure Ni",
        E=209e9, mu=80e9, nu=0.30, b=0.249e-9,
        sigma_y=80e6, K_hard=520e6, n_hard=0.42,
        tau_f_int=26e6, tau_f_pdz=26e6,
        d_grain=101e-6, h_SB=60e-9,
        D_app=1.54e-14, D_lat=1.54e-14, V_H=2.0e-6,
        N_T_precip=0.0, E_b_precip_kJ=0.0,
        E_b_GB_eV=0.215, E_b_S3_eV=0.020,
        sigma_c0_GB=15.5e9, sigma_c0_S3=21.6e9, chi_HEDE=0.50,
        tau_trans_twin=7.0e9, tau_trans_HAGB=6.5e9,
        a_flaw_typ=2.5e-6, rho_flaw_eff=350e-9,
        g_nuc_v0=3.0e-6, E_fv0_eV=1.40, E_b_vH_eV=0.26, n_vH_max=3.0,
        f_c0=0.15, f_c_H=0.035,
        eta_sh_max=0.35,
        C_s1_band=1.21, C_sh_band=0.437,
        slip_conc_factor=0.025,
    )


def get_alloy718_params():
    """
    Representative parameters for delta-free peak-aged Alloy 718 (transgranular intersecting-DSB
    cracking: Z. Zhang et al., Acta Mater. 113, 272-283 (2016), reviewed in PMC11117190 Sec. 2.3.3.2
    & PMC466962). Note: Alloy 945X (Zhang et al., Nat. Commun. 11, 4890 (2020), PMC7524752) is NOT
    grouped here as an intragranular benchmark because PMC7524752 reports twin-boundary-related
    cracking along ~40 nm gamma''-denuded CTB channels; PMC7524752 is cited only for that ~40 nm
    gamma''-denuded band width and a representative peak-aged gamma''-alloy yield strength
    (sigma_y = 1178 MPa, matching typical peak-aged Alloy 718 yield strengths of ~1100-1200 MPa).
      - Keeps the EXACT SAME unified Ni GB cohesive law (sigma_c0_GB=15.5 GPa, chi_HEDE=0.50,
        E_b_GB=0.210 eV) AND EXACT SAME unified HESIV law (g_nuc_v0=3.0e-6, E_b_vH=0.26 eV,
        n_vH_max=3.0, f_c_H=0.035) as Alloy 725.
      - Uses sigma_y=1178 MPa, h_SB=40 nm, N_T_precip=4500 appm, d_grain=80 um.
      - IMPORTANT CONDITIONAL INPUTS: a_flaw_typ=3.5 um (vs 4.5 um in Alloy 725) and any elevated
        local triaxiality T > 1/3 (e.g. T=0.85 in conditional intersecting-DSB cases) are ASSUMED
        mesoscale inputs, NOT values reported in PMC466962 or PMC11117190.
    """
    return MaterialParams(
        name="Alloy 718 (delta-free peak-aged)",
        E=205e9, mu=79e9, nu=0.30, b=0.250e-9,
        sigma_y=1178e6, K_hard=700e6, n_hard=0.40,
        tau_f_int=385e6, tau_f_pdz=135e6,
        d_grain=80e-6, h_SB=40e-9,
        D_app=1.611e-15, D_lat=1.54e-14, V_H=2.0e-6,
        N_T_precip=4500e-6, E_b_precip_kJ=25.0,
        E_b_GB_eV=0.210, E_b_S3_eV=0.020,
        sigma_c0_GB=15.5e9, sigma_c0_S3=21.6e9, chi_HEDE=0.50,
        tau_trans_twin=11.0e9, tau_trans_HAGB=7.5e9,
        a_flaw_typ=3.5e-6, rho_flaw_eff=260e-9,
        g_nuc_v0=3.0e-6, E_fv0_eV=1.40, E_b_vH_eV=0.26, n_vH_max=3.0,
        f_c0=0.15, f_c_H=0.035,
        eta_sh_max=0.35,
        C_s1_band=1.21, C_sh_band=0.437,
        slip_conc_factor=0.14,
    )


def solve_oriani_lattice_H(c_tot, N_T, E_b_kJ, T=300.0):
    """Exact Oriani partitioning c_tot = c_L + N_T * K * c_L / (1 + K * c_L)."""
    c_tot = np.asarray(c_tot, dtype=float)
    if N_T <= 0.0 or E_b_kJ <= 0.0:
        return c_tot
    K = np.exp(E_b_kJ * 1000.0 / (R_GAS * T))
    b = 1.0 + K * (N_T - c_tot)
    return (-b + np.sqrt(b * b + 4.0 * K * c_tot)) / (2.0 * K)


def h_elastic_shielding_factor(c_L, mat: MaterialParams, T=300.0, E_b_disl_kJ=27.0):
    """Cottrell-atmosphere H elastic shielding factor eta_sh(c_L) in [0, eta_sh_max]."""
    Omega_M = 6.59e-6
    chi_el = (2.0 * (1.0 + mat.nu) * mat.mu * (mat.V_H ** 2)) / (9.0 * (1.0 - mat.nu) * R_GAS * T * Omega_M)
    K_d = np.exp(E_b_disl_kJ * 1000.0 / (R_GAS * T))
    c_atm = 0.06 * (K_d * c_L) / (1.0 + K_d * c_L)
    eta = (chi_el * c_atm) / (1.0 + chi_el * c_atm)
    return np.minimum(mat.eta_sh_max, eta)


def gb_coverage_mclean(c_L, E_seg_eV, sigma_h=0.0, V_H=2.0e-6, T=300.0, f_eq=1.0):
    """
    Langmuir-McLean GB H coverage under local hydrostatic stress sigma_h (Pa) using the
    true normalized drift-enrichment progress f_eq = (c_L_tip/c_L - 1) / (exp(psi) - 1) in [0, 1]
    computed directly from the 2D Scharfetter-Gummel PDE.
    """
    psi = np.clip(sigma_h * V_H / (R_GAS * T), -20.0, 12.0)
    c_L_loc = c_L * (1.0 + f_eq * (np.exp(psi) - 1.0))
    K_gb = np.exp(abs(E_seg_eV) * EV_TO_JMOL / (R_GAS * T))
    return (K_gb * c_L_loc) / (1.0 + K_gb * c_L_loc)


def gb_cohesive_strength(theta_gb, sigma_c0, chi_HEDE):
    """Linear atomistic HEDE strength degradation law."""
    return sigma_c0 * (1.0 - chi_HEDE * theta_gb)


def flow_stress(eps_tot, mat: MaterialParams):
    """Elastic-plastic true stress sigma_app(eps_tot) and plastic strain eps_p."""
    eps_y = mat.sigma_y / mat.E
    eps_tot = np.asarray(eps_tot, dtype=float)
    eps_p = np.maximum(0.0, eps_tot - eps_y)
    sigma = np.where(
        eps_tot <= eps_y,
        mat.E * eps_tot,
        mat.sigma_y + mat.K_hard * (eps_p ** mat.n_hard),
    )
    return sigma, eps_p


def critical_tg_slip_strain(c_L, tau_flow, mat: MaterialParams, triaxiality=1.0 / 3.0, T=300.0):
    """
    Exact analytical solution of the slip-band HESIV vacancy nucleation + Rice-Tracey/Gurson
    nanovoid growth ODE to ligament coalescence f(gamma_p_crit) = f_c(theta_SB):
      df / d(gamma_p) = g_nuc(theta_SB) + 1.5 * f * sinh(1.5 * T_triax)
      => gamma_p_crit = (1 / g_grow) * ln(1 + f_c * g_grow / g_nuc).
    """
    K_v = np.exp(mat.E_b_vH_eV * EV_TO_JMOL / (R_GAS * T))
    theta_SB = (K_v * c_L) / (1.0 + K_v * c_L)

    E_fv_eff = np.maximum(0.35, mat.E_fv0_eV - mat.n_vH_max * theta_SB * mat.E_b_vH_eV)
    boost = (mat.E_fv0_eV / E_fv_eff) * (1.0 + 1.5 * theta_SB)
    g_nuc = np.maximum(1e-12, mat.g_nuc_v0 * boost * ((tau_flow / mat.mu) / 5.0e-3))
    f_c = mat.f_c0 - (mat.f_c0 - mat.f_c_H) * theta_SB

    g_grow = 1.5 * np.sinh(1.5 * triaxiality)
    gamma_p_crit = (1.0 / g_grow) * np.log1p(f_c * g_grow / g_nuc)
    return gamma_p_crit, theta_SB, f_c


def simulate_strain_race(
    mat: MaterialParams,
    c_tot,
    L_band,
    m_schmid=0.48,
    phi_gb_deg=90.0,
    is_pdz=True,
    is_twin_obstacle=True,
    triaxiality=1.0 / 3.0,
    f_eq=0.441,
    a_flaw=None,
    sigma_c0_override=None,
    E_seg_override=None,
    eps_max=0.18,
    n_eps=500,
    T=300.0,
    eps_dot=4e-5,
):
    """
    Integrate the incremental loading path eps in (0, eps_max] to determine the exact
    temporal/strain sequence and winning crack-initiation mode (first mode to cross 1.0).
    Uses a strictly continuous, monotonic definition of Pi_slip/HEDE = R_NS(eps_slip_ref):
      > 1 <=> Mode IG-NoSlip initiates strictly earlier than BOTH slip modes (IG-Slip, TG-Slip)
      < 1 <=> Slip-assisted initiation (IG-Slip or TG-Slip) wins.
    """
    if a_flaw is None:
        a_flaw = mat.a_flaw_typ
    sigma_c0 = mat.sigma_c0_GB if sigma_c0_override is None else sigma_c0_override
    E_seg = mat.E_b_GB_eV if E_seg_override is None else E_seg_override

    c_L = float(solve_oriani_lattice_H(c_tot, mat.N_T_precip, mat.E_b_precip_kJ, T=T))
    eta_sh = float(h_elastic_shielding_factor(c_L, mat, T=T))
    mu_eff = mat.mu * (1.0 - eta_sh)

    # Assumed H-activated channel friction reduction (310 -> 110 MPa in Alloy 725):
    # idealized proxy for Liu et al.'s (PMC466962 Discussion) unverified Argon-East
    # cross-slip-hardening suppression hypothesis in gamma''-denuded CTB channels.
    # Not independently measured (PMC466962 reports no tendency for H to enhance
    # localized slip); treated as a stated modeling condition whose removal
    # (tau_f_pdz = tau_f_int) is quantified explicitly in benchmarks.py & solution.md.
    pdz_active = is_pdz and (mat.tau_f_pdz < mat.tau_f_int) and (c_L > 2e-6)
    tau_f = mat.tau_f_pdz if pdz_active else mat.tau_f_int

    eps_grid = np.linspace(1e-4, eps_max, n_eps)
    sig_grid, eps_p_grid = flow_stress(eps_grid, mat)

    tau_app_grid = m_schmid * sig_grid
    tau_eff_grid = np.maximum(0.0, tau_app_grid - tau_f)

    dt_eq_grid = np.pi * (1.0 - mat.nu) * tau_eff_grid * L_band / mu_eff
    dt_kin_grid = mat.slip_conc_factor * L_band * eps_p_grid
    Delta_dt_grid = np.minimum(dt_eq_grid, dt_kin_grid)

    scale_h_grid = np.sqrt(
        np.maximum(0.0, mu_eff * tau_eff_grid * Delta_dt_grid / (np.pi * (1.0 - mat.nu) * mat.h_SB))
    )
    sigma_1_pileup = mat.C_s1_band * scale_h_grid
    sigma_h_pileup = np.minimum(5.0e9, mat.C_sh_band * scale_h_grid)

    sin2_phi = np.sin(np.radians(phi_gb_deg)) ** 2
    sigma_nn_app = sig_grid * sin2_phi
    sigma_h_app = sig_grid / 3.0

    # --- MODE 1: IG-Slip ---
    theta_tip_grid = gb_coverage_mclean(
        c_L, E_seg, sigma_h=sigma_h_pileup + sigma_h_app, V_H=mat.V_H, T=T, f_eq=f_eq
    )
    sigma_c_tip_grid = gb_cohesive_strength(theta_tip_grid, sigma_c0, mat.chi_HEDE)
    tau_trans = mat.tau_trans_twin if is_twin_obstacle else mat.tau_trans_HAGB
    req_pileup_grid = np.maximum(1.0, sigma_c_tip_grid - sigma_nn_app)
    Pi_trans_grid = (tau_trans * mat.C_s1_band) / req_pileup_grid
    sigma_1_pileup_capped = np.minimum(sigma_1_pileup, mat.C_s1_band * tau_trans)
    R_IGS = (sigma_1_pileup_capped + sigma_nn_app) / sigma_c_tip_grid

    # --- MODE 2: TG-Slip ---
    gamma_p_crit_grid, _, _ = critical_tg_slip_strain(
        c_L, np.maximum(tau_f, tau_app_grid), mat, triaxiality=triaxiality, T=T
    )
    gamma_p_grid = Delta_dt_grid / mat.h_SB
    R_TGS = gamma_p_grid / gamma_p_crit_grid

    # --- MODE 3: IG-NoSlip (same physical PDE f_eq, no undocumented multiplier!) ---
    K_t_flaw = 1.0 + 2.0 * np.sqrt(a_flaw / mat.rho_flaw_eff)
    sigma_loc_flaw = K_t_flaw * sig_grid * sin2_phi
    sigma_h_flaw = np.minimum(2.5e9, 1.8 * sig_grid * np.sqrt(sin2_phi))
    theta_flaw_grid = gb_coverage_mclean(
        c_L, E_seg, sigma_h=sigma_h_flaw, V_H=mat.V_H, T=T, f_eq=f_eq
    )
    sigma_c_flaw_grid = gb_cohesive_strength(theta_flaw_grid, sigma_c0, mat.chi_HEDE)
    R_NS = sigma_loc_flaw / sigma_c_flaw_grid

    def first_crossing(R_arr):
        hits = np.where(R_arr >= 1.0)[0]
        if len(hits) == 0:
            return np.inf, None
        idx = int(hits[0])
        if idx == 0:
            return float(eps_grid[0]), 0
        r0, r1 = R_arr[idx - 1], R_arr[idx]
        w = (1.0 - r0) / max(1e-15, r1 - r0)
        return float(eps_grid[idx - 1] + w * (eps_grid[idx] - eps_grid[idx - 1])), idx

    eps_IGS, i_IGS = first_crossing(R_IGS)
    eps_TGS, i_TGS = first_crossing(R_TGS)
    eps_NS, i_NS = first_crossing(R_NS)

    candidates = {"IG-Slip": eps_IGS, "TG-Slip": eps_TGS, "IG-NoSlip": eps_NS}
    winner = min(candidates, key=candidates.get)
    eps_win = candidates[winner]
    if not np.isfinite(eps_win):
        winner = "No-Crack"
        idx_ref = n_eps - 1
    else:
        idx_ref = {"IG-Slip": i_IGS, "TG-Slip": i_TGS, "IG-NoSlip": i_NS}[winner]

    # Reference slip-initiation index (earliest of IG-Slip / TG-Slip, or eps_max if neither crosses)
    eps_slip_min = min(eps_IGS, eps_TGS)
    if np.isfinite(eps_slip_min):
        idx_slip = i_IGS if eps_IGS <= eps_TGS else i_TGS
    else:
        idx_slip = n_eps - 1

    # Evaluate dimensionless control numbers cleanly at idx_slip (for slip competition)
    tau_ref = max(1e6, float(tau_eff_grid[idx_slip]))
    req_ref = float(req_pileup_grid[idx_slip])
    Delta_dt_IG_ref = (np.pi * (1.0 - mat.nu) * mat.h_SB / (mat.C_s1_band ** 2 * mu_eff * tau_ref)) * (req_ref ** 2)
    Delta_dt_TG_ref = float(mat.h_SB * gamma_p_crit_grid[idx_slip])
    L_crit_IG = (mat.h_SB / (mat.C_s1_band ** 2)) * (req_ref / tau_ref) ** 2

    Pi_trans = float(Pi_trans_grid[idx_slip])
    Pi_IG_TG = float(Delta_dt_TG_ref / max(1e-18, Delta_dt_IG_ref))
    # Strictly continuous, monotonic Pi_slip/HEDE = R_NS(eps_slip_min):
    #   > 1 <=> IG-NoSlip crosses 1.0 BEFORE eps_slip_min (exact phase boundary at 1.0!)
    Pi_slip_HEDE = float(R_NS[idx_slip])

    t_ref = (eps_win if np.isfinite(eps_win) else eps_max) / eps_dot
    psi_ref = float(sigma_h_pileup[idx_ref]) * mat.V_H / (R_GAS * T)
    r_lobe = 2.0 * mat.h_SB
    Pi_diff = float((mat.D_app * t_ref) / ((r_lobe ** 2) * np.exp(min(10.0, psi_ref))))

    return {
        "winner": winner,
        "eps_init": float(eps_win) if np.isfinite(eps_win) else None,
        "eps_IG_slip": float(eps_IGS) if np.isfinite(eps_IGS) else None,
        "eps_TG_slip": float(eps_TGS) if np.isfinite(eps_TGS) else None,
        "eps_IG_noslip": float(eps_NS) if np.isfinite(eps_NS) else None,
        "sigma_init_MPa": float(sig_grid[idx_ref] * 1e-6),
        "Delta_dt_init_um": float(Delta_dt_grid[idx_ref] * 1e6),
        "Delta_dt_IG_um": float(Delta_dt_IG_ref * 1e6),
        "Delta_dt_TG_um": float(Delta_dt_TG_ref * 1e6),
        "L_crit_IG_um": float(L_crit_IG * 1e6),
        "c_L_appm": float(c_L * 1e6),
        "eta_sh": eta_sh,
        "theta_tip": float(theta_tip_grid[idx_ref]),
        "theta_flaw": float(theta_flaw_grid[idx_ref]),
        "sigma_c_tip_GPa": float(sigma_c_tip_grid[idx_ref] * 1e-9),
        "sigma_c_flaw_GPa": float(sigma_c_flaw_grid[idx_ref] * 1e-9),
        "R_IGS_max": float(np.max(R_IGS)),
        "R_TGS_max": float(np.max(R_TGS)),
        "R_NS_max": float(np.max(R_NS)),
        "Pi_trans": Pi_trans,
        "Pi_IG_TG": Pi_IG_TG,
        "Pi_slip_HEDE": Pi_slip_HEDE,
        "Pi_diff": Pi_diff,
    }

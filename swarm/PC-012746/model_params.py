"""Parameter definitions with explicit literature provenance for the 1D
transient, two-phase, non-isothermal AEM zero-gap CO2 electrolyzer model.

Base geometry, physics, and membrane transport cases follow:
  Heydari et al., Chem. Eng. J. 532 (2026) 174240 (CC BY, full PDF read).
Where Heydari's Table S1 was not used, assumptions and estimates
from the cited parent papers (Weber & Newman 2004, Weng et al. 2018/2019/2020,
Grew & Chiu 2010, Peng et al. 2018, Zenyuk et al. 2015, Pinsent et al. 1956)
are used and tagged explicitly in PARAMETER_PROVENANCE.
"""

from __future__ import annotations
from dataclasses import dataclass
import math

# Physical constants (exact SI)
F = 96485.33212          # C mol^-1
R = 8.314462618          # J mol^-1 K^-1
P_REF = 101325.0         # Pa (1 atm)
T_REF = 298.15           # K

# Molar masses [kg mol^-1]
M_H2O = 0.01801528
M_CO2 = 0.0440095
M_CO  = 0.0280101
M_H2  = 0.00201588
MOLAR_MASSES_GAS = (M_CO2, M_H2O, M_CO, M_H2)  # order: CO2, H2O, CO, H2

# Fuller diffusion volumes [cm^3 mol^-1] (Fuller et al. 1966)
FULLER_V = (26.9, 13.1, 18.0, 6.12)

# Water physical properties at ~293-313 K
V_W = 1.8068e-5          # m^3 mol^-1 (molar volume of liquid water)
RHO_W = 997.0            # kg m^-3
GAMMA_W = 0.072          # N m^-1 (surface tension)
DH_VAP_W = 44010.0       # J mol^-1 (enthalpy of vaporization; condensing H2O(g)->H2O(l) releases heat)
KAPPA_W_COMP = 4.5e-10   # Pa^-1 (isothermal compressibility of liquid water)

# Species order in electrolyte (AEM + CL ionomer):
#   0: CO2, 1: H+, 2: OH-, 3: HCO3-, 4: CO3^2-
#   (K+ computed as max(-c_M - sum_j z_j c_j, 1e-12) for the five species)
ION_Z = (0.0, 1.0, -1.0, -1.0, -2.0)
Z_K = 1.0

# Pure-water infinite-dilution diffusivities at 298.15 K [m^2 s^-1] (standard CRC / Weng 2018)
D_WATER_298 = (
    1.91e-9,   # CO2
    9.31e-9,   # H+
    5.27e-9,   # OH-
    1.185e-9,  # HCO3-
    0.923e-9,  # CO3^2-
)
D_K_298 = 1.957e-9       # K+ [m^2 s^-1]

# Molar masses for Grew & Chiu (2010) reduced-mass factor [kg mol^-1]
M_ION = (0.04401, 0.001008, 0.017007, 0.061017, 0.060009)
M_K = 0.039098

# Homogeneous carbonate equilibria at 298.15 K (Schulz et al. 2006; Pinsent et al. 1956; Weng et al. 2018)
# Reactions:
#   R1: H2O         <=> H+ + OH-            (K1 [mol^2 m^-6])
#   R2: CO2 + H2O   <=> H+ + HCO3-          (K2 [mol m^-3])
#   R3: HCO3-       <=> H+ + CO3^2-         (K3 [mol m^-3])
#   R4: CO2 + OH-   <=> HCO3-               (K4 = K2/K1 [m^3 mol^-1])
#   R5: HCO3- + OH- <=> CO3^2- + H2O        (K5 = K3/K1 [m^3 mol^-1])
# Thermodynamic consistency (Wegscheider): dH4 = dH2 - dH1, dH5 = dH3 - dH1.
DH_RXN = (55840.0, 9140.0, 14900.0, -46700.0, -40940.0)  # J mol^-1
K_EQ_298 = (
    1.0e-8,                        # 10^-14 M^2 = 1e-8 (mol/m^3)^2
    10.0 ** (-6.35) * 1000.0,      # 4.467e-4 mol m^-3
    10.0 ** (-10.33) * 1000.0,     # 4.677e-8 mol m^-3
    10.0 ** (-6.35 + 14.0) / 1000.0,  # 4.467e4 m^3 mol^-1
    10.0 ** (-10.33 + 14.0) / 1000.0, # 4.677 m^3 mol^-1
)
DS_RXN = tuple(R * math.log(K_EQ_298[i]) + DH_RXN[i] / T_REF for i in range(5))

PARAMETER_PROVENANCE = {
    "L_M_default": "Heydari2026_Sec2 (50 um; sweep 20, 80 um)",
    "L_CL": "Heydari2026_Sec2 (5 um)",
    "L_DM": "Heydari2026_Sec2 (325 um)",
    "T_op_default": "Heydari2026_Sec2.10 (293.15 K)",
    "c_KHCO3_anolyte": "Heydari2026_Sec2 (0.5 M KHCO3)",
    "RH_in_default": "Heydari2026_Sec2 (100% RH)",
    "alpha_L_base": "Heydari2026_Table1 (6.3e-7 mol^2 J^-1 cm^-1 s^-1 = 6.3e-5 SI)",
    "alpha_V_base": "Heydari2026_Table1 (3.0e-9 mol^2 J^-1 cm^-1 s^-1 = 3.0e-7 SI)",
    "alpha_V_exp_A201": "Heydari2026_Table2 (2.61e-10 to 5.22e-10 mol^2 J^-1 cm^-1 s^-1 from Peng2018/Li2010)",
    "alpha_scale_dehyd": "Heydari2026_Sec3.3 (0.01*alpha, 4*xi)",
    "xi_L_base_xi_V_base": "Assumed xi_L=1, xi_V=0.5 (inspired by Weber/Newman and Weng; Table S1 not used)",
    "lambda_L": "Heydari2026_Fig5b (17.0 for Tokuyama A201)",
    "lambda_V_isotherm": "Literature_Peng2018_Grew2010 (Tokuyama A201 vapor isotherm, lambda_V(1)=13.043)",
    "IEC_rho_M": "Literature_TokuyamaA201 (IEC=1.7 meq/g, dry density 1130 kg/m^3 -> V_M=5.21e-4 m^3/mol)",
    "q_tortuosity": "Literature_GrewChiu2010 (q=1.5 Bruggeman-like in AEM)",
    "eps0_CL_DM_fI": "Literature_Weng2019_2020 (eps0_CL=0.40, f_I=0.25, eps0_DM=0.78)",
    "k_sat_CL_DM": "Literature_Weng2019_2020 (k_sat_CL=8e-16 m^2, k_sat_DM=1e-12 m^2; sensitivity swept)",
    "p_cap_curves": "Literature_Zenyuk2015_WeberNewman2004_vanGenuchten (hydrophobic DM, weakly hydrophobic CL)",
    "k_rxn_1_to_5": "Literature_Pinsent1956_Schulz2006_Weng2018 (k4 T-dep Pinsent; sensitivity swept)",
    "COER_HER_OER_kinetics": "Literature_Weng2018_2019_Ag_IrO2 (calibrated to Heydari 2.0-3.1 V window, not transient data)",
    "k_MT_CO2_V_L": "Literature_Weng2019_2020 (Table S1 unretrieved; sensitivity swept)",
    "h_T_and_k_T": "Literature_Weng2019_Hurkmans2025 (Table S1 unretrieved; sensitivity swept)",
    "H_CH_tau_res": "Disch2022_Methods (500 um channel depth, 50 sccm on 2 cm^2 -> tau_res~0.06 s; swept)",
}


@dataclass
class ModelParams:
    # Geometry [m]
    L_M: float = 50.0e-6
    L_CL: float = 5.0e-6
    L_DM: float = 325.0e-6
    H_CH: float = 500.0e-6         # channel depth [m] (Disch 2022)
    channel_frac: float = 0.5      # open channel area fraction (land/channel)

    # Operating conditions
    T_op: float = 293.15           # K (anolyte & feed inlet temp)
    p_G_CH: float = P_REF          # Pa
    p_L_an: float = P_REF          # Pa
    RH_in: float = 1.0             # fraction [0, 1]
    y_CO2_in_dry: float = 1.0      # dry-basis inlet CO2 mole fraction
    c_KHCO3_an: float = 500.0      # mol m^-3 (0.5 M KHCO3)
    c_KOH_an: float = 0.0          # mol m^-3 (set >0 for KOH anolyte, e.g. Disch/Marufu)
    tau_res: float = 0.1           # s (gas channel residence time V_CH/Vdot_gas)
    tau_drain: float = 1e6         # s (liquid removal from CH; huge = retained until evaporated)
    k_evap_CH: float = 0.02        # m s^-1 (channel liquid-film evaporation mass transfer)

    # Membrane properties (Tokuyama A201, Heydari 2026)
    IEC: float = 1.7               # mol kg^-1
    rho_M_dry: float = 1130.0      # kg m^-3
    lambda_L: float = 17.0         # liquid-equilibrated water content (Heydari Fig. 5b)
    lambda_V_coeffs: tuple[float, float, float, float] = (0.043, 11.5, -17.5, 19.0)
    alpha_L_base: float = 6.3e-5   # mol^2 J^-1 m^-1 s^-1 (Heydari Table 1: 6.3e-7 CGS)
    alpha_V_base: float = 3.0e-7   # mol^2 J^-1 m^-1 s^-1 (Heydari Table 1: 3.0e-9 CGS)
    alpha_scale: float = 1.0       # 1.0 hydrated, 0.01 dehydrated (Heydari Sec. 3.3)
    xi_L_base: float = 1.0         # assumed liquid-mode EOD [mol H2O / mol e^-]
    xi_V_base: float = 0.5         # base vapor-mode EOD [mol H2O / mol e^-]
    xi_scale: float = 1.0          # 1.0 hydrated, 4.0 dehydrated (Heydari Sec. 3.3)
    # Note: optional co-ion K+ crossover drag (disabled in Heydari pure-AEM baseline)
    xi_K_drag: float = 0.0         # >0 adds +xi_K_drag * N_K+ toward cathode
    # Ion-packing / steric limit (Bikerman excluded-volume NP, Borukhov et al. 1997):
    # "steric" uses a softened free-volume denominator. c_ion_max is not a hard bound.
    # "ideal" recovers point-ion Heydari Eq. (38)-(39) (used for cross-check at low-moderate i).
    ion_mode: str = "steric"
    c_ion_max: float = 8000.0      # mol m^-3 total mobile ions (8 M; sensitivity swept 5-15 M & ideal)
    q_tort: float = 1.5            # Grew & Chiu tortuosity exponent
    r_pore_M_scale: float = 1.25e-9  # m (Heydari Eq. 52)
    sigma_pore_M: float = 0.3        # Heydari Eq. 52
    theta_M_deg: float = 90.02       # Heydari Eq. 52
    eps_w_max: float = 0.371       # at lambda = 17
    f_D_ion_scale: float = 1.0     # sensitivity multiplier on ionic diffusivity in AEM

    # Porous media properties (CL & DM)
    eps0_CL: float = 0.40
    f_I_CL: float = 0.25           # ionomer fraction of pore space in CL (eps_I = 0.10)
    eps0_DM: float = 0.78
    k_sat_CL: float = 8.0e-16      # m^2
    k_sat_DM: float = 1.0e-12      # m^2
    r_pore_CL: float = 50.0e-9     # m (Knudsen)
    r_pore_DM: float = 5.0e-6      # m (Knudsen)
    s_res_CL: float = 0.05
    s_res_DM: float = 0.02
    s_min_rel: float = 0.02        # regularizer floor for k_rL
    s_max_cap: float = 0.96        # regularizer cap

    # Capillary pressure-saturation (smooth retention curve: p_cap = p_L - p_G)
    # Mixed-wettability CL (Zenyuk 2015): p_cap = 0 at s = s_0_CL (~0.30), negative below (hydrophilic pores),
    # positive above (hydrophobic pores -> drains into DM when p_L > p_G).
    # Hydrophobic PTFE-treated DM/GDL: p_cap > 0 for s > s_res_DM (breakthrough at p_L > p_G).
    p_c0_CL: float = 1.8e4         # Pa (CL capillary stiffness)
    p_c0_DM: float = 6.0e3         # Pa (hydrophobic GDL/MPL capillary stiffness)
    p_c_shift_CL: float = 0.0      # Pa
    p_c_shift_DM: float = 5.0e2    # Pa (mild hydrophobic entry pressure)
    s_0_CL: float = 0.30           # CL saturation at p_cap = 0 (mixed wettability, Zenyuk 2015)
    pc_exp_CL: float = 1.0
    pc_exp_DM: float = 1.5

    # Phase-transfer coefficients
    a_v_CL: float = 1.0e7          # m^-1 (specific catalyst area)
    k_MT_CO2: float = 1.0e-2       # m s^-1 (Heydari high k_MT,CO2 -> CO3^2- dominant)
    CO2_solubility_mult: float = 1.0  # >1 for Sustainion-like; <1 for salting-out (Lees test)
    k_MT_V: float = 1.0e-2         # mol m^-2 s^-1 (gas <-> ionomer water transfer)
    k_MT_L: float = 1.0e-4         # mol m^-2 s^-1 (liquid <-> ionomer; scaled by p_L - p_M)
    k_MT_GL: float = 5.0e3         # mol m^-3 s^-1 per unit (RH-1) (fast G<->L equilibration)

    # Carbonate kinetics multiplier (Heydari Fig. S9 sensitivity on k4)
    k4_mult: float = 1.0
    k5_mult: float = 1.0
    k1_k3_fast_scale: float = 1.0  # scales ultra-fast H2O/HCO3- protonation equilibria (held at one)
    buffers_enabled: bool = True

    # Numerical regularization (selected endpoint sensitivity tests in run_validation.py)
    kappa_w_comp: float = KAPPA_W_COMP   # liquid-water compressibility in membrane [Pa^-1]
    C_dl_area_CL: float = 0.05           # CL double-layer capacitance [F m^-2] (5 uF cm^-2; tau ~ 1e-4 s)
    C_geom_area_M: float = 5.0e-4        # AEM dielectric regularization [F m^-2] (tau ~ 1e-6 s)

    # Electrochemical kinetics (Ag cathode, IrO2 anode boundary; Tafel)
    # Standard potentials at pH=0, 298.15 K [V vs SHE]
    E0_COER: float = -0.106
    E0_HER: float = 0.0
    E0_OER: float = 1.229
    i0_COER_298: float = 4.71e-3   # A m^-2 (4.71e-4 mA cm^-2, Weng 2018/2019)
    i0_HER_base_298: float = 1.16e-5  # A m^-2 (1.16e-6 mA cm^-2, Weng 2018/2019)
    i0_HER_acid_298: float = 1.0e-1   # A m^-2
    i0_OER_298: float = 1.0e-3     # A m^-2
    alpha_c_COER: float = 0.44
    alpha_c_HER_base: float = 0.27
    alpha_c_HER_acid: float = 0.50
    alpha_a_OER: float = 0.90
    Ea_COER: float = 45000.0       # J mol^-1
    Ea_HER: float = 30000.0        # J mol^-1
    Ea_OER: float = 40000.0        # J mol^-1
    # Thermoneutral potentials for reversible/Peltier heat (simplified Weng 2019)
    E_tn_COER: float = -0.25       # approx E_eq + T*dS/nF -> Peltier Pi = T*dS/(nF)
    Pi_COER: float = 0.14          # V (endothermic/exothermic Peltier)
    Pi_HER: float = 0.04           # V
    Pi_OER: float = -0.25          # V
    sigma_S_CL: float = 500.0      # S m^-1 (effective solid conductivity)
    sigma_S_DM: float = 1000.0     # S m^-1
    R_contact: float = 0.5e-5      # Ohm m^2 (0.05 Ohm cm^2 external contact resistance)

    # Thermal properties
    isothermal: bool = False
    k_T_M_dry: float = 0.20        # W m^-1 K^-1
    k_T_w: float = 0.60            # W m^-1 K^-1
    k_T_G: float = 0.026           # W m^-1 K^-1
    k_T_S_CL: float = 2.0          # W m^-1 K^-1
    k_T_S_DM: float = 1.5          # W m^-1 K^-1 (through-plane carbon GDL)
    rhoCp_M: float = 1.8e6         # J m^-3 K^-1
    rhoCp_CL: float = 1.5e6        # J m^-3 K^-1
    rhoCp_DM: float = 0.6e6        # J m^-3 K^-1
    h_T_an: float = 2000.0         # W m^-2 K^-1 (fast-circulating liquid anolyte)
    h_T_CH: float = 150.0          # W m^-2 K^-1 (humidified gas channel, conservative)
    # Optional lumped hardware thermal capacitance added equally to MEA nodes [J m^-2 K^-1]
    # 0 -> intrinsic MEA thermal inertia (~0.3 s); e.g. 5e4 -> ~100 s Ti flow-field lag
    C_th_extra_per_area: float = 0.0

    # Operational diagnostic thresholds (reported, not enforced)
    lambda_dry_thresh: float = 10.0   # membrane dry-out criterion
    aw_dry_thresh: float = 0.85       # CL ionomer dry-out criterion
    s_flood_CL_thresh: float = 0.45   # CL flooding criterion (cf. Marufu 2026: 45-50% max sat)
    s_flood_DM_thresh: float = 0.45   # DM flooding criterion (Marufu 2026: 45-50% max sat)

    # Optional CO2 feed limitation (Heydari Sec. 3.5)
    c_CO2_limit_mult: float = 1.0

    # Membrane-mode switch
    name: str = "hydrated_50um"

    @property
    def V_M(self) -> float:
        return 1.0 / (self.rho_M_dry * self.IEC)

    @property
    def L_tot(self) -> float:
        return self.L_M + self.L_CL + self.L_DM

    @property
    def eps_I_CL(self) -> float:
        return self.eps0_CL * self.f_I_CL

    @property
    def eps_pore_CL(self) -> float:
        return self.eps0_CL * (1.0 - self.f_I_CL)


def make_case(case: str = "hydrated", **overrides) -> ModelParams:
    """Factory for the core Heydari et al. (2026) and experimental protocol cases."""
    if case == "hydrated":
        p = ModelParams(alpha_scale=1.0, xi_scale=1.0, name="hydrated_50um")
    elif case == "balanced":
        p = ModelParams(alpha_scale=0.01, xi_scale=1.0, name="balanced_50um")
    elif case == "dehydrated":
        p = ModelParams(alpha_scale=0.01, xi_scale=4.0, name="dehydrated_50um")
    elif case == "exp_A201":
        # Direct Table 2 experimental Tokuyama A201 vapor transport coefficient
        p = ModelParams(
            alpha_L_base=6.3e-5,
            alpha_V_base=3.9e-8,  # midpoint of Peng 2018 (5.22e-10) and Li 2010 (2.61e-10) CGS
            alpha_scale=1.0,
            xi_L_base=2.5,
            xi_V_base=1.0,
            xi_scale=1.0,
            name="exp_A201_50um",
        )
    elif case == "disch2022":
        # Disch et al. (2022) Nat. Commun. 13, 6099: Sustainion 74 um, 0.1 M KOH, 23 C, 50 C bubbler
        # Note: Sustainion is very hydrophilic (high water uptake ~80%, lambda_L ~ 22)
        p = ModelParams(
            L_M=74.0e-6,
            T_op=296.15,
            RH_in=1.0,          # 50 C bubbler -> saturated at 23 C (note condensate at 0 mA/cm2)
            c_KHCO3_an=0.0,
            c_KOH_an=100.0,     # 0.1 M KOH
            alpha_scale=1.0,
            xi_L_base=3.0,
            xi_V_base=1.0,
            xi_scale=1.0,
            lambda_L=22.0,
            eps_w_max=0.45,
            H_CH=500.0e-6,
            tau_res=0.06,       # 50 sccm, 2 cm^2, 500 um channel
            tau_drain=3600.0,
            k_evap_CH=0.02,
            name="disch2022_sustainion_74um",
        )
    elif case == "bohn2025":
        # Nominal 23 C, 100% RH, 0.5 M KHCO3 proxy using 40 um PiperION and 400 mA/cm^2 (10 min on / 1 min rest) timing;
        # Bohn et al. (2025) ACS Energy Lett. 10, 975-981 operated at 50 C and 0.1 M KHCO3 (see solution.md §5.2).
        p = ModelParams(
            L_M=40.0e-6,
            T_op=296.15,
            RH_in=1.0,
            c_KHCO3_an=500.0,
            alpha_L_base=6.3e-5,
            alpha_V_base=2.1e-8,  # Heydari Table 2 PiperION (2.10e-10 CGS)
            alpha_scale=1.0,
            xi_L_base=2.0,
            xi_V_base=0.8,
            xi_scale=1.0,
            tau_res=0.08,
            tau_drain=3600.0,
            name="bohn2025_piperion_40um",
        )
    elif case == "marufu2026":
        # Marufu et al. (2026) EES Catal. 4, 708-716 (d6ey00012f):
        # Sustainion ~50 um, 0.5 M KOH, 40 C, 45 min @ 200 mA/cm2 / 15 min @ 20, 50, 100 mA/cm2
        # Cu catalyst in Marufu 2026; the proxy retains Ag reaction kinetics here.
        p = ModelParams(
            L_M=50.0e-6,
            T_op=313.15,        # 40 C
            RH_in=1.0,          # 40 C pre-heated humidified CO2
            c_KHCO3_an=0.0,
            c_KOH_an=500.0,     # 0.5 M KOH
            alpha_scale=1.0,
            xi_L_base=2.0,
            xi_V_base=0.8,
            xi_scale=1.0,
            lambda_L=22.0,
            eps_w_max=0.45,
            tau_res=0.10,
            tau_drain=3600.0,
            name="marufu2026_40C",
        )
    else:
        raise ValueError(f"Unknown case: {case}")
    for k, v in overrides.items():
        if not hasattr(p, k):
            raise KeyError(f"Unknown parameter: {k}")
        setattr(p, k, v)
    return p

"""Physical constants, representative inputs and assumptions for PC-012739.

Benchmark system: n-Si / a-TiO2 / NiFe-OER in 1.0 M KOH (pH 14, T = 298.15 K)
under 1-sun AM1.5G illumination (J_L = 35 mA cm^-2 = 350 A m^-2).

All quantities are strictly in SI units (m, s, C, V, J, K, mol, m^-3).
See solution.md for the scope of the parameter choices. The operating-map
scenario is set explicitly in regime_model.map_params().
"""
from dataclasses import dataclass, replace
import math

# Fundamental constants (CODATA 2018 exact / standard values)
Q_E = 1.602176634e-19       # C
K_B = 1.380649e-23          # J K^-1
EPS_0 = 8.8541878128e-12    # F m^-1
H_PLANCK = 6.62607015e-34   # J s
HBAR = H_PLANCK / (2.0 * math.pi)
M_0 = 9.1093837015e-31      # kg
N_A = 6.02214076e23         # mol^-1
F_FAR = Q_E * N_A           # 96485.33212 C mol^-1
T_REF = 298.15              # K
V_T = K_B * T_REF / Q_E     # 0.025692579 V

# Unit conversion helpers
NM = 1e-9
UM = 1e-6
CM = 1e-2
HR = 3600.0
MA_CM2 = 10.0               # 1 mA cm^-2 = 10 A m^-2
S_CM = 100.0                # 1 S cm^-1 = 100 S m^-1
CM2_S = 1e-4                # 1 cm^2 s^-1 = 1e-4 m^2 s^-1
CM3_INV = 1e6               # 1 cm^-3 = 1e6 m^-3


@dataclass(frozen=True)
class Params:
    """Parameters shared by the 1D degradation and static pore calculations."""
    # Operating conditions
    T: float = T_REF
    J_L: float = 350.0               # A m^-2 (35 mA cm^-2, 1-sun AM1.5G Si; Hu 2014 / Dong 2023)
    V_app: float = 0.0               # V vs E_OER^0 (1.23 V vs RHE); >0 anodic

    # n-Si absorber (crystalline Si at 298.15 K; standard semiconductor values)
    L_si: float = 10.0 * UM          # simulated Si thickness (>> W_d ~ 0.3 um)
    eps_si: float = 11.7             # relative permittivity
    E_g_si: float = 1.12             # eV
    N_C_si: float = 2.86e25          # m^-3 (2.86e19 cm^-3)
    N_V_si: float = 3.10e25          # m^-3 (3.10e19 cm^-3)
    N_D_si: float = 1.0e22           # m^-3 (1.0e16 cm^-3, ~0.5-1 ohm cm n-Si)
    mu_n_si: float = 0.135           # m^2 V^-1 s^-1 (1350 cm^2/Vs)
    mu_p_si: float = 0.048           # m^2 V^-1 s^-1 (480 cm^2/Vs)
    tau_n_si: float = 1.0e-5         # 10 us SRH lifetime (electrons)
    tau_p_si: float = 1.0e-5         # 10 us SRH lifetime
    alpha_abs: float = 1.0e5         # m^-1 (effective absorption coeff for profile)
    S_n_it: float = 1.0e2            # m s^-1 (1e4 cm/s interfacial recomb velocity)
    S_p_it: float = 1.0e2            # m s^-1
    Phi_B0: float = 0.85             # eV assumed equilibrium barrier height
    V_m_si: float = 1.206e-5         # m^3 mol^-1 (28.085 g/mol / 2.329 g/cm^3)
    buried_junction: bool = False    # True: n-p+-Si fixed homojunction V_oc mode
    J_0_buried: float = 5.0e-8       # A m^-2 (gives V_oc ~ 0.58 V at 35 mA cm^-2, n=1)
    n_id_buried: float = 1.0         # diode ideality factor for buried junction

    # Interfacial SiO_x layer (optional, Scheuermann 2016)
    d_siox: float = 0.0              # m (0 for ideal direct contact)
    eps_siox: float = 3.9
    Phi_t_siox: float = 2.0          # eV effective tunneling barrier for holes in SiO_x
    m_t_siox: float = 0.5            # in units of m_0
    Q_f_it: float = 0.0              # C m^-2 fixed interfacial charge

    # Protective oxide coating: ALD a-TiO2 (Nunez et al. JPCC 2019, 10.1021/acs.jpcc.9b04434)
    L_0: float = 50.0 * NM           # m initial oxide thickness
    eps_ox: float = 30.0             # ALD a-TiO2 (range 15-40)
    E_g_ox: float = 3.25             # eV
    dE_C: float = 0.05               # eV conduction band offset (a-TiO2 CBM - Si CBM)
    dE_V: float = 2.08               # eV valence band offset (Si VBM - a-TiO2 VBM)
    N_d0: float = 1.0e25             # m^-3 (1e19 cm^-3 Ti3+ defects, Nunez 2019)
    sigma_e0: float = 3.0e-4         # S m^-1 (3.0e-6 S cm^-1 AC plateau, Nunez 2019)
    sigma_p_ratio: float = 1.0e-2    # sigma_passivated / sigma_e0 (varied in sensitivity runs)
    hopping_mode: str = "linear"     # "linear" or "miller_abrahams"
    gamma_ma: float = 6.0            # 2 R_0 / a_B for Miller-Abrahams percolation
    E_t_below_cbm: float = 1.47      # eV defect band center below CBM (Nunez 2019)
    W_t_band: float = 0.83           # eV defect band width (Nunez 2019)
    # Direct WKB hole tunneling (parallel pathway, most important for thin insulating oxides)
    Phi_t_ox: float = 1.50           # eV effective hole tunneling barrier
    m_t_ox: float = 0.40             # in units of m_0
    A_tun_pref: float = 1.2e6        # A m^-2 V^-1 prefactor (Richardson-like / Simmons linearization)
    V_m_ox: float = 2.048e-5         # m^3 mol^-1 (79.87 g/mol / 3.9 g/cm^3)
    rho_ox: float = 3900.0           # kg m^-3 (3.9 g cm^-3)

    # Coupled ionic transport (OH^- in a-TiO2, illustrative inputs)
    D_ion: float = 1.0e-19           # m^2 s^-1 (1e-15 cm^2/s default, map sweeps 1e-26 to 1e-18 m^2/s)
    z_ion: int = -1                  # OH^-
    c_max: float = 1.0e26            # m^-3 assumed site limit, independent of mobility choice
    c_eq_ox: float = 1.0e25          # m^-3 (1e19 cm^-3 baseline partitioned OH^- at 1 M KOH, phi_H=0)
    k_pass: float = 1.0e-27          # m^3 s^-1 (D^+ + OH^- -> P^0 passivation rate; swept)
    k_act: float = 0.0               # s^-1 reversible defect reactivation (0 = irreversible baseline)
    # Interfacial Si corrosion at x = L_si once OH^- breaks through
    k_si_corr: float = 1.0e-13       # m s^-1 assumed interfacial OH^- consumption rate coefficient
    alpha_si_corr: float = 0.5       # transfer coeff for field-assisted Si corrosion
    c_bt_crit: float = 1.0e24        # m^-3 (0.1 * c_eq_ox breakthrough marker)

    # Oxide dissolution / moving boundary (illustrative kinetics)
    v_diss0: float = 1.39e-14        # m s^-1 (approximately 0.05 nm/h, map sets 0.05 nm/h explicitly)
    alpha_diss: float = 0.0          # field-assisted dissolution coeff on dphi_H / V_T (0 = purely chemical)
    f_Cl: float = 0.0                # assumed residual Cl atomic fraction
    beta_Cl: float = 80.0            # sensitivity coeff: exp(80 * 0.03) ~ 11x acceleration at 3 at% Cl

    # Catalyst layer & adaptive/buried junction (Mills-Lin-Boettcher PRL 2014)
    chi_adapt: float = 0.0           # 0 = dense, 1 = ion-permeable adaptive catalyst
    L_cat: float = 5.0 * NM          # m catalyst thickness (Ros et al. 2019: 5 nm NiFe)
    C_v_cat: float = 2.0e8           # F m^-3 (200 F cm^-3 redox capacitance, Ni(OH)2/NiOOH order)
    eps_cat: float = 20.0
    lambda_ion_cat: float = 0.3 * NM # Debye length inside hydrated catalyst (1 M KOH)
    C_H: float = 0.20                # F m^-2 (20 uF cm^-2 aqueous Helmholtz capacitance)
    # NiFe OER kinetics in 1.0 M KOH (Tafel 40 mV/dec, eta = 0.25 V at 10 mA cm^-2)
    J_0_oer: float = 5.56e-5         # A m^-2 (5.56e-6 mA cm^-2)
    alpha_a_oer: float = 1.48        # V_T * ln(10) / 0.040 V
    alpha_c_oer: float = 0.50

    # Electrolyte: 1.0 M KOH at 298.15 K
    c_b_koh: float = 1000.0          # mol m^-3 (1.0 M)
    eps_el: float = 78.4
    kappa_el: float = 21.0           # S m^-1 (0.21 S cm^-1)
    D_oh_aq: float = 5.3e-9          # m^2 s^-1 (5.3e-5 cm^2 s^-1)

    # Illustrative pinhole parameters. The thickness trend is motivated
    # qualitatively by Buabthong et al. (GaAs), with no fit to Si or GaAs.
    a_pin0: float = 50.0 * NM        # m assumed initial pinhole radius
    rho_pin0: float = 1.0e8          # m^-2 for multilayer example, map overrides to 1e9 m^-2
    L_pin_char: float = 25.0 * NM    # assumed decay length for rho_pin0 * exp(-L_0/L_pin_char)
    Phi_B_pin: float = 0.35          # eV lowered barrier at exposed pinhole (shunt)

    @property
    def v_th(self) -> float:
        return K_B * self.T / Q_E

    @property
    def n_i_si(self) -> float:
        return math.sqrt(self.N_C_si * self.N_V_si) * math.exp(-self.E_g_si / (2.0 * self.v_th))

    @property
    def D_n_si(self) -> float:
        return self.mu_n_si * self.v_th

    @property
    def D_p_si(self) -> float:
        return self.mu_p_si * self.v_th

    @property
    def beta_tun_ox(self) -> float:
        """WKB attenuation constant 2 * sqrt(2 m* Phi_t) / hbar [m^-1]."""
        return 2.0 * math.sqrt(2.0 * self.m_t_ox * M_0 * self.Phi_t_ox * Q_E) / HBAR

    @property
    def beta_tun_siox(self) -> float:
        return 2.0 * math.sqrt(2.0 * self.m_t_siox * M_0 * self.Phi_t_siox * Q_E) / HBAR

    def with_updates(self, **kwargs) -> "Params":
        return replace(self, **kwargs)


def default_params(**kwargs) -> Params:
    p = Params(tau_n_si=1.0e-5)
    return p.with_updates(**kwargs) if kwargs else p

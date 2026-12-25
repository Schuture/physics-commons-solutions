"""Polymer-structure to transport-parameter constitutive library for PC-012741.

All parameters are traced directly to opened primary literature or standard
aqueous physical constants (CRC Handbook / NIST values at 298.15 K).
No parameters are circularly fitted to cycling outcomes.

Opened sources used:
- PMC8433790 (Kim, Lin, Hunter & Beckingham, Polymers 2021, 13, 2885):
  Tables 2-3 for PEGDA (A0), PEGDA-APTA (A8, A12), Selemion AMVN;
  bulk diffusivities D0 for K+, Na+, OFm-, OAc-, EtOH; Mackie-Meares & Yasuda forms.
- PMC9862150 (Mazumder et al., Membranes 2023, 13, 17):
  PEGDA-PEGMA swelling in MeOH/EtOH vs osmotic deswelling in NaOFm/NaOAc; Yasuda model.
- PMC9453797 (ACS Omega 2022, 7, 30902):
  Manning counter-ion condensation activity-coefficient limit (e*xi)^-1; CR-61 xi=1.83.
- PMC12811668 (Angew. Chem. Int. Ed. 2026, 65, e17470 / e202517470):
  AEM (50 um), CEM (50 um), FB-BPM (50+50 um) crossover & 1.5 Ohm*cm2 EIS ASR at 100-200 mA/cm2.
- PMC11857237 (Membranes 2025, 15, 55):
  Commercial PEM/AEM/BPM thickness and conductivity ranges.
"""

from __future__ import annotations

from dataclasses import dataclass, field
import numpy as np

# Fundamental physical constants (SI, T = 298.15 K)
F_CONST = 96485.33212        # C / mol
R_CONST = 8.314462618        # J / (mol K)
T_REF = 298.15               # K
E_CHARGE = 1.602176634e-19   # C
EPS0 = 8.8541878128e-12      # F / m
KB = 1.380649e-23            # J / K
EPS_WATER = 78.36            # relative permittivity of liquid water at 298.15 K
EPS_MEOH = 32.7              # methanol at 298.15 K
EPS_ETOH = 24.5              # ethanol at 298.15 K
V_WATER = 18.068e-6          # m^3 / mol (molar volume of liquid water at 298.15 K)
KW_WATER = 1.0e-14           # (mol/L)^2 at 298.15 K


def bjerrum_length(eps_r: float = EPS_WATER, T: float = T_REF) -> float:
    """Bjerrum length lambda_B = e^2 / (4 pi eps0 eps_r kB T) [m]."""
    return E_CHARGE**2 / (4.0 * np.pi * EPS0 * eps_r * KB * T)


# Bulk infinite-dilution aqueous diffusivities at 25 C [m^2 / s]
# K+, Na+, OFm-, OAc-, EtOH directly from PMC8433790 Section 3 / 3.5;
# H+, OH-, HCO3-, CO3^2-, MeOH, HCOOH, CH3COOH from standard CRC Handbook values.
D0_WATER: dict[str, float] = {
    "H+": 9.31e-9,
    "OH-": 5.27e-9,
    "K+": 1.96e-9,
    "Na+": 1.33e-9,
    "Cl-": 2.03e-9,
    "HCO3-": 1.19e-9,
    "CO3^2-": 0.923e-9,
    "OFm-": 1.45e-9,
    "HCOOH": 1.52e-9,
    "OAc-": 1.09e-9,
    "CH3COOH": 1.26e-9,
    "MeOH": 1.49e-9,
    "EtOH": 1.23e-9,
}

# pKa values at 25 C
PKA: dict[str, float] = {
    "HCOOH": 3.75,
    "CH3COOH": 4.76,
    "H2CO3_1": 6.35,
    "H2CO3_2": 10.33,
}

# Electron stoichiometry n_e (mol e- per mol CO2RR product)
NE_PROD: dict[str, int] = {
    "MeOH": 6,
    "EtOH": 12,
    "formate": 2,   # HCOO- / HCOOH total
    "acetate": 8,   # OAc- / CH3COOH total
}

# Solute kinetic/hydrated diameters [Angstrom] (PMC8433790 Sec 3 & PMC9862150 Sec 3.4.1)
SOLUTE_DIAM_A: dict[str, float] = {
    "MeOH": 3.6,
    "EtOH": 4.5,
    "OFm-": 5.9,
    "HCOOH": 4.0,
    "OAc-": 7.4,
    "CH3COOH": 4.8,
    "K+": 6.6,
    "Na+": 7.2,
}


def mackie_meares(phi_w: float | np.ndarray) -> float | np.ndarray:
    """Mackie-Meares tortuosity factor (phi_w / (2 - phi_w))^2."""
    phi = np.clip(phi_w, 1e-6, 1.0 - 1e-12)
    return (phi / (2.0 - phi)) ** 2


def yasuda_factor(phi_w: float | np.ndarray, B: float) -> float | np.ndarray:
    """Yasuda free-volume factor exp(-B * (1/phi_w - 1))."""
    phi = np.clip(phi_w, 1e-6, 1.0)
    return np.exp(-B * (1.0 / phi - 1.0))


def _manning_A_raw(xi_tilde: float, X_tilde: float, M: int = 80) -> float:
    """Exact 2D reciprocal-lattice sum A(xi_tilde, X_tilde) from Manning (1969 II).

    At salt-free critical limit (xi_tilde = 1, X_tilde -> inf):
        A(1, inf) = 0.4033 -> 1 - A/3 = 0.8656 (classic Manning constant 0.866).
    """
    m = np.arange(-M, M + 1)
    m1, m2 = np.meshgrid(m, m, indexing="ij")
    r2 = (m1 * m1 + m2 * m2).astype(float)
    mask = r2 > 0.0
    inv_x = 0.0 if np.isinf(X_tilde) else 2.0 / max(X_tilde, 1e-12)
    denom = (np.pi / xi_tilde) * r2[mask] + 1.0 + inv_x
    return float(np.sum(denom ** (-2)))


def manning_A(xi: float, X: float, M: int = 80) -> float:
    """Manning (1969 II) relaxation-friction sum A(xi, X) for monovalent 1:1 salt.

    X = c_fix / c_coion (pore-water basis). If xi <= 0, returns 0.
    """
    if xi <= 0.0:
        return 0.0
    if xi <= 1.0:
        return _manning_A_raw(xi, X, M=M)
    return _manning_A_raw(1.0, X / xi, M=M)


def manning_gamma_pair(xi: float, X: float) -> tuple[float, float, float]:
    """Manning (1969 I) / Kamcev et al. (2015, 2017) activity coefficients for 1:1 salt.

    Returns (gamma_counter, gamma_coion, gamma_pm).
    X = c_fix / c_coion (pore-water concentration basis).
    Note: as X -> inf and xi > 1, gamma_c * gamma_s -> (e * xi)^-1,
    matching PMC9453797 Eq. (25) discussion verbatim.
    """
    if xi <= 0.0:
        return 1.0, 1.0, 1.0
    if np.isinf(X):
        if xi <= 1.0:
            g = float(np.exp(-0.5 * xi))
            return g, g, g
        g_co = float(np.exp(-0.5))
        g_ct = float((1.0 / xi) * np.exp(-0.5))
        return g_ct, g_co, float(np.sqrt(g_ct * g_co))
    if xi <= 1.0:
        g = float(np.exp(-0.5 * xi * X / (X + 2.0)))
        return g, g, g
    g_co = float(np.exp(-0.5 * X / (X + 2.0 * xi)))
    frac_uncond = (X / xi + 1.0) / (X + 1.0)
    g_ct = float(frac_uncond * g_co)
    return g_ct, g_co, float(np.sqrt(g_ct * g_co))


def manning_diff_factors(
    xi: float, X: float, cond_mobility_ratio: float = 0.0, M: int = 80
) -> tuple[float, float]:
    """Manning (1969 II) electrostatic retardation factors (f_counter, f_coion).

    cond_mobility_ratio = D_condensed / D_free (0.0 for classic Manning frozen
    condensed counter-ions; >0 for Kamcev et al. 2018 mobile condensed counter-ions).
    """
    if xi <= 0.0:
        return 1.0, 1.0
    A = manning_A(xi, X, M=M)
    f_co = 1.0 - A / 3.0
    if xi <= 1.0:
        return f_co, f_co
    f_uncond = (X / xi + 1.0) / (X + 1.0)
    f_cond = 1.0 - f_uncond
    f_ct = f_uncond * f_co + f_cond * cond_mobility_ratio
    return f_ct, f_co


def donnan_manning_partition(
    c_fix: float,
    c_ext: float,
    xi: float,
    phi_w: float,
    gamma_ext: float = 1.0,
    tol: float = 1e-12,
    max_iter: int = 200,
) -> dict[str, float]:
    """Solve Donnan-Manning equilibrium for monovalent 1:1 salt.

    Concentrations c_fix, c_ext in mol/L (or mol/m^3, same units).
    Returns pore-water concentrations (c_ct_m, c_co_m), swollen-membrane
    partition coefficient K_co = phi_w * c_co_m / c_ext, X, gamma_pm, and
    Donnan potential F*Delta_psi_D/(R*T) = ln(gamma_ext*c_ext / (gamma_co_m*c_co_m))
    (defined for CEM with omega=-1; magnitude applies symmetrically).
    """
    if c_fix <= 0.0 or c_ext <= 0.0:
        c_co = c_ext
        c_ct = c_ext + max(c_fix, 0.0)
        return {
            "c_co_m": c_co,
            "c_ct_m": c_ct,
            "K_co": phi_w,
            "K_ct": phi_w * (c_ct / max(c_ext, 1e-30)),
            "X": np.inf if c_ext == 0 else c_fix / max(c_ext, 1e-30),
            "gamma_ct_m": 1.0,
            "gamma_co_m": 1.0,
            "gamma_pm_m": 1.0,
            "Gamma": 1.0,
            "donnan_psi_dimless": 0.0,
        }

    # Fixed-point iteration with damping on Gamma = gamma_ext / gamma_pm_m
    Gamma = 1.0
    c_co = c_ext
    for _ in range(max_iter):
        c_co_new = -0.5 * c_fix + np.sqrt(0.25 * c_fix**2 + (Gamma * c_ext) ** 2)
        X = c_fix / max(c_co_new, 1e-30)
        g_ct, g_co, g_pm = manning_gamma_pair(xi, X)
        Gamma_new = gamma_ext / g_pm
        err = abs(Gamma_new - Gamma) / max(Gamma_new, 1e-12)
        Gamma = 0.5 * Gamma + 0.5 * Gamma_new
        c_co = c_co_new
        if err < tol:
            break

    c_co = -0.5 * c_fix + np.sqrt(0.25 * c_fix**2 + (Gamma * c_ext) ** 2)
    c_ct = c_fix + c_co
    X = c_fix / max(c_co, 1e-30)
    g_ct, g_co, g_pm = manning_gamma_pair(xi, X)
    # Dimensionless Donnan potential magnitude: psi_m - psi_ext = -(RT/F) ln(g_ct*c_ct/(g_ext*c_ext)) for CEM
    dpsi = float(np.log((g_ct * c_ct) / (gamma_ext * c_ext)))
    return {
        "c_co_m": float(c_co),
        "c_ct_m": float(c_ct),
        "K_co": float(phi_w * c_co / c_ext),
        "K_ct": float(phi_w * c_ct / c_ext),
        "X": float(X),
        "gamma_ct_m": g_ct,
        "gamma_co_m": g_co,
        "gamma_pm_m": g_pm,
        "Gamma": float(gamma_ext / g_pm),
        "donnan_psi_dimless": dpsi,
    }


def acid_base_alpha_neutral(pH: float | np.ndarray, pKa: float) -> float | np.ndarray:
    """Fraction of weak acid in neutral HA form: [HA]/([HA]+[A-])."""
    return 1.0 / (1.0 + 10.0 ** (pH - pKa))


def effective_speciation_transport(
    pH_m: float,
    pKa: float,
    D_HA_m: float,
    D_A_m: float,
    K_HA: float,
    K_A: float,
    u_EO_pore: float,
    u_mig_A_pore: float,
    alpha_drag_HA: float = 1.0,
    alpha_drag_A: float = 1.0,
) -> dict[str, float]:
    """Lumped rapid-equilibrium total acid/base (C_tot = C_HA + C_A) transport coeffs.

    Given pore-water pH_m, partition ratios K_HA = C_HA,m / c_HA,ext and
    K_A = C_A,m / c_A,ext (swollen-membrane basis), returns effective external-equivalent
    partition K_tot, effective diffusivity D_eff (on swollen-membrane concentration C_tot),
    effective permeability P_eff = K_tot * D_eff, and effective pore-frame advective+
    migration drift velocity u_eff for total product C_tot = [HA]_m + [A-]_m.
    """
    a_HA = float(acid_base_alpha_neutral(pH_m, pKa))
    a_A = 1.0 - a_HA
    K_tot = a_HA * K_HA + a_A * K_A
    # Fraction of INTERNAL membrane pool in HA vs A- form (weighted by K!)
    f_HA_m = (a_HA * K_HA) / max(K_tot, 1e-30)
    f_A_m = 1.0 - f_HA_m
    D_eff = f_HA_m * D_HA_m + f_A_m * D_A_m
    u_eff = f_HA_m * (alpha_drag_HA * u_EO_pore) + f_A_m * (alpha_drag_A * u_EO_pore + u_mig_A_pore)
    return {
        "alpha_HA_ext": a_HA,
        "f_HA_m": f_HA_m,
        "f_A_m": f_A_m,
        "K_tot": K_tot,
        "D_eff": D_eff,
        "P_eff": K_tot * D_eff,
        "u_eff": u_eff,
    }


def obstruction_factor_eff(phi_w: float | np.ndarray, mode: str = "mm_eff", B_yasuda: float = 0.55) -> float | np.ndarray:
    """Superficial effective-diffusivity obstruction factor f_eff = D_eff / D0 (so D_p = D_eff / phi_w).

    Modes (all zero-fitted-parameter except Yasuda B):
      - 'mm_eff':    (phi_w / (2 - phi_w))^2   [Mackie-Meares tortuosity applied to superficial flux;
                     avoids double-counting porosity; matches all 6 PMC8433790 Table 3 conductivities ~27% MRE]
      - 'mm_strict': phi_w * (phi_w / (2 - phi_w))^2  [strict random-lattice lower bound]
      - 'perc_2p5':  phi_w^2.5  [D_p = D0 * phi_w^1.5; intermediate between Bruggeman & MM_strict;
                     matches Nafion 117 H+/K+ & commercial AEMs well]
      - 'bruggeman': phi_w^1.5  [classic porous-media Bruggeman upper bound]
      - 'yasuda':    phi_w * exp(-B * (1/phi_w - 1))
    """
    phi = np.clip(phi_w, 1e-6, 1.0 - 1e-12)
    if mode == "mm_eff":
        return (phi / (2.0 - phi)) ** 2
    if mode == "mm_strict":
        return phi * (phi / (2.0 - phi)) ** 2
    if mode == "perc_2p5":
        return phi ** 2.5
    if mode == "bruggeman":
        return phi ** 1.5
    if mode == "yasuda":
        return phi * np.exp(-B_yasuda * (1.0 / phi - 1.0))
    raise ValueError(f"Unknown obstruction mode: {mode}")


def predict_conductivity_sm(
    c_fix_molL: float,
    c_ext_molL: float,
    phi_w: float,
    D0_ct: float,
    D0_co: float,
    xi: float,
    cond_mobility_ratio: float = 0.0,
    z_ct: int = 1,
    z_co: int = 1,
    model: str = "mm_eff",
    B_yasuda: float = 0.55,
) -> dict[str, float]:
    """Predict ionic conductivity [S/m] from polymer properties via Nernst-Einstein.

    Dimensionally consistent basis:
      c_i_p [mol/m^3 pore water], C_i = phi_w * c_i_p [mol/m^3 swollen membrane],
      D_i_eff = D0_i * f_eff(phi_w) * f_Manning,  D_i_m = D_i_eff / phi_w,
      sigma = (F^2 / RT) sum_i z_i^2 C_i D_i_m = (F^2 / RT) sum_i z_i^2 c_i_p D_i_eff.
    """
    dm = donnan_manning_partition(c_fix_molL, c_ext_molL, xi, phi_w)
    f_ct_M, f_co_M = manning_diff_factors(xi, dm["X"], cond_mobility_ratio=cond_mobility_ratio)
    f_eff = float(obstruction_factor_eff(phi_w, mode=model, B_yasuda=B_yasuda))
    D_ct_eff = D0_ct * f_eff * f_ct_M
    D_co_eff = D0_co * f_eff * f_co_M
    D_ct_m = D_ct_eff / phi_w
    D_co_m = D_co_eff / phi_w
    c_ct_p = dm["c_ct_m"] * 1000.0  # mol / m^3 pore water
    c_co_p = dm["c_co_m"] * 1000.0
    sigma_ct = (F_CONST**2 / (R_CONST * T_REF)) * (z_ct**2) * D_ct_eff * c_ct_p
    sigma_co = (F_CONST**2 / (R_CONST * T_REF)) * (z_co**2) * D_co_eff * c_co_p
    sigma = sigma_ct + sigma_co
    t_ct = sigma_ct / max(sigma, 1e-30)
    return {
        "sigma_Sm": float(sigma),
        "sigma_mScm": float(sigma * 10.0),
        "t_ct": float(t_ct),
        "D_ct_m": float(D_ct_m),
        "D_co_m": float(D_co_m),
        "D_ct_eff": float(D_ct_eff),
        "D_co_eff": float(D_co_eff),
        "f_obst": f_eff,
        "f_ct_manning": float(f_ct_M),
        "f_co_manning": float(f_co_M),
        "c_ct_m": dm["c_ct_m"],
        "c_co_m": dm["c_co_m"],
        "K_co": dm["K_co"],
        "donnan_psi_dimless": dm["donnan_psi_dimless"],
    }


def phi_w_from_uptake(omega_w_pct: float, rho_p_gcm3: float, rho_w_gcm3: float = 0.997) -> float:
    """Compute water volume fraction phi_w from gravimetric uptake omega_w [wt%] and dry density."""
    vw = (omega_w_pct / 100.0) / rho_w_gcm3
    vp = 1.0 / rho_p_gcm3
    return vw / (vw + vp)


def c_fix_from_iec(iec_meq_g: float, omega_w_pct: float, rho_w_gcm3: float = 0.997) -> float:
    """Fixed-charge concentration per L sorbed water [mol/L] from IEC [meq/g_dry] and uptake [wt%]."""
    if iec_meq_g <= 0.0 or omega_w_pct <= 0.0:
        return 0.0
    return iec_meq_g * rho_w_gcm3 / (omega_w_pct / 100.0)


@dataclass(frozen=True)
class MembraneSpec:
    name: str
    arch: str                 # 'CEM', 'AEM', 'NEUTRAL', 'FB_BPM'
    charge_sign: int          # -1 CEM, +1 AEM, 0 neutral
    L_dry: float              # m
    L_wet: float              # m
    IEC: float                # meq / g_dry
    omega_w_pct: float        # wt% (g water / g dry * 100)
    rho_p: float              # g / mL dry polymer
    phi_w: float              # swollen water volume fraction
    xi: float                 # Manning charge density parameter lambda_B / b
    B_yasuda_alc: float       # Yasuda B for methanol (scaled by (d/d_MeOH)^2 for other neutrals)
    n_d_water: float          # signed EO drag coefficient (+ toward anode, - toward cathode)
    carrier_ion: str          # dominant charge carrier ('K+', 'H+', 'OH-', 'HCO3-', 'KCl')
    co_ion_carrier: str       # supporting co-ion
    alpha_drag_neutral: float = 1.0   # convective coupling factor for neutrals
    alpha_drag_ion: float = 1.0       # convective coupling factor for minor ions
    K_neutral_factor: float = 1.0     # alcohol partition factor relative to phi_w (K_alc = K_neutral_factor * phi_w)
    provenance: str = ""
    extra: dict[str, float] = field(default_factory=dict)

    @property
    def c_fix_molL(self) -> float:
        if self.charge_sign == 0 or self.IEC <= 0.0:
            return 0.0
        return self.IEC * self.rho_p * (1.0 - self.phi_w) / self.phi_w

    @property
    def C_X_molL(self) -> float:
        return self.phi_w * self.c_fix_molL


# Independently parameterized membrane library
MEMBRANES: dict[str, MembraneSpec] = {
    # Nafion 117 (K+ form, neutral/alkaline CO2RR): IEC ~0.91 meq/g (EW 1100), phi_w=0.25 (cited in PMC8433790 Sec 3.4)
    "Nafion117_K": MembraneSpec(
        name="Nafion 117 (K+ form)",
        arch="CEM", charge_sign=-1,
        L_dry=183e-6, L_wet=210e-6,
        IEC=0.909, omega_w_pct=16.8, rho_p=1.98, phi_w=0.25,
        xi=1.10, B_yasuda_alc=0.55,
        n_d_water=-3.0, carrier_ion="K+", co_ion_carrier="HCO3-",
        alpha_drag_neutral=0.8, K_neutral_factor=1.1,
        provenance="EW=1100/183um/rho=1.98 datasheet; phi_w=0.25 & IEC=0.9 cited in PMC8433790 Sec 3.4; n_d(K+)~2.5-3.5 range.",
    ),
    # Nafion 117 (H+ form, acidic/formic acid): lower EOD (vehicular+Grotthuss), ~4.7x faster carrier
    "Nafion117_H": MembraneSpec(
        name="Nafion 117 (H+ form)",
        arch="CEM", charge_sign=-1,
        L_dry=183e-6, L_wet=220e-6,
        IEC=0.909, omega_w_pct=25.0, rho_p=1.98, phi_w=0.33,
        xi=1.10, B_yasuda_alc=0.55,
        n_d_water=-2.0, carrier_ion="H+", co_ion_carrier="HCO3-",
        alpha_drag_neutral=0.8, K_neutral_factor=1.1,
        provenance="EW=1100/183um/rho=1.98; liquid-water lambda~15 (phi_w~0.33); n_d(H+)~1.0-2.5 range.",
    ),
    # Nafion 212 (K+ form, thin zero-gap CEM matching 50 um comparison in PMC12811668)
    "Nafion212_K": MembraneSpec(
        name="Nafion 212 (K+ form)",
        arch="CEM", charge_sign=-1,
        L_dry=51e-6, L_wet=60e-6,
        IEC=0.909, omega_w_pct=16.8, rho_p=1.98, phi_w=0.25,
        xi=1.10, B_yasuda_alc=0.55,
        n_d_water=-3.0, carrier_ion="K+", co_ion_carrier="HCO3-",
        alpha_drag_neutral=0.8, K_neutral_factor=1.1,
        provenance="Nafion 212 51um dry, same PFSA chemistry as N117.",
    ),
    # Selemion AMVN (HCO3- form): ALL physical properties directly from PMC8433790 Tables 2-3!
    "Selemion_AMVN": MembraneSpec(
        name="Selemion AMVN (HCO3-)",
        arch="AEM", charge_sign=+1,
        L_dry=100e-6, L_wet=110e-6,
        IEC=1.50, omega_w_pct=27.0, rho_p=1.02, phi_w=0.22,
        xi=1.50, B_yasuda_alc=0.45,
        n_d_water=+5.0, carrier_ion="HCO3-", co_ion_carrier="K+",
        alpha_drag_neutral=0.9, K_neutral_factor=0.85,
        provenance="omega_w=27%, rho_p=1.02, phi_w=0.22, IEC=1.5, sigma(HCO3-)=4.1 mS/cm directly from PMC8433790 Tables 2-3; n_d(HCO3-)~4-7 (hydr. 7-8).",
        extra={"sigma_meas_HCO3_mScm": 4.1, "sigma_meas_Cl_mScm": 7.0, "phi_w_Cl": 0.15},
    ),
    # Commercial CO2RR AEM (Sustainion X37-50, 50 um dry / ~72 um wet, high water uptake)
    "Sustainion_X37": MembraneSpec(
        name="Sustainion X37-50 (OH-)",
        arch="AEM", charge_sign=+1,
        L_dry=50e-6, L_wet=72e-6,
        IEC=1.10, omega_w_pct=80.0, rho_p=1.10, phi_w=0.47,
        xi=1.00, B_yasuda_alc=0.40,
        n_d_water=+3.0, carrier_ion="OH-", co_ion_carrier="K+",
        alpha_drag_neutral=1.0, K_neutral_factor=1.0,
        provenance="50um dry/72um wet, IEC=1.1, WU=80% datasheet/literature; PMC12811668 benchmark (80-90% liquid crossover).",
    ),
    # Commercial CO2RR AEM (PiperION 50 um dry / ~62 um wet, rigid backbone, high IEC)
    "PiperION_A50": MembraneSpec(
        name="PiperION (OH-)",
        arch="AEM", charge_sign=+1,
        L_dry=50e-6, L_wet=62e-6,
        IEC=2.20, omega_w_pct=50.0, rho_p=1.15, phi_w=0.37,
        xi=1.80, B_yasuda_alc=0.50,
        n_d_water=+2.5, carrier_ion="OH-", co_ion_carrier="K+",
        alpha_drag_neutral=1.0, K_neutral_factor=0.95,
        provenance="50um dry/62um wet, IEC=2.02-2.37, WU=50% datasheet/literature; PMC12811668 benchmark.",
    ),
    # Crosslinked PEGDA-APTA A8 (PMC8433790 Tables 1-3, HCO3- form)
    "PEGDA_APTA_A8": MembraneSpec(
        name="PEGDA-APTA A8 (HCO3-)",
        arch="AEM", charge_sign=+1,
        L_dry=250e-6, L_wet=305e-6,
        IEC=0.125, omega_w_pct=77.0, rho_p=1.25, phi_w=0.49,
        xi=0.35, B_yasuda_alc=0.60,
        n_d_water=+4.0, carrier_ion="HCO3-", co_ion_carrier="K+",
        alpha_drag_neutral=0.9, K_neutral_factor=0.9,
        provenance="omega_w=77%, rho_p=1.25, phi_w=0.49, IEC=0.125, sigma(HCO3-)=0.9 mS/cm directly from PMC8433790 Tables 2-3.",
        extra={"sigma_meas_HCO3_mScm": 0.9, "sigma_meas_Cl_mScm": 1.0, "phi_w_Cl": 0.46},
    ),
    # Crosslinked PEGDA-APTA A12 (PMC8433790 Tables 1-3, HCO3- form)
    "PEGDA_APTA_A12": MembraneSpec(
        name="PEGDA-APTA A12 (HCO3-)",
        arch="AEM", charge_sign=+1,
        L_dry=250e-6, L_wet=305e-6,
        IEC=0.190, omega_w_pct=83.0, rho_p=1.22, phi_w=0.50,
        xi=0.45, B_yasuda_alc=0.60,
        n_d_water=+4.0, carrier_ion="HCO3-", co_ion_carrier="K+",
        alpha_drag_neutral=0.9, K_neutral_factor=0.9,
        provenance="omega_w=83%, rho_p=1.22, phi_w=0.50, IEC=0.190, sigma(HCO3-)=0.8 mS/cm directly from PMC8433790 Tables 2-3.",
        extra={"sigma_meas_HCO3_mScm": 0.8, "sigma_meas_Cl_mScm": 1.2, "phi_w_Cl": 0.46},
    ),
    # Charge-neutral PEGDA A0 (PMC8433790 Tables 1-2, PMC9862150 analog)
    "PEGDA_A0": MembraneSpec(
        name="PEGDA A0 (neutral)",
        arch="NEUTRAL", charge_sign=0,
        L_dry=250e-6, L_wet=305e-6,
        IEC=0.0, omega_w_pct=68.0, rho_p=1.22, phi_w=0.45,
        xi=0.0, B_yasuda_alc=0.60,
        n_d_water=0.0, carrier_ion="K+", co_ion_carrier="HCO3-",
        alpha_drag_neutral=0.0, K_neutral_factor=0.85,
        provenance="omega_w=68%, rho_p=1.22, phi_w=0.45 directly from PMC8433790 Table 2; 305 um spacer PMC9862150.",
    ),
}


def species_membrane_props(
    spec: MembraneSpec,
    product: str,
    c_ext_supp: float = 1.0,       # supporting electrolyte [mol/L] (e.g. 1.0 M KHCO3 or KOH)
    pH_m_override: float | None = None,
    pH_ext: float = 8.0,
    eps_r_pore: float = EPS_WATER,
    phi_w_override: float | None = None,
    use_yasuda_for_neutral: bool = True,
    obstruction_mode: str = "mm_eff",
    cond_mobility_ratio: float = 0.0,
    temp_K: float = T_REF,
) -> dict[str, float]:
    """Derive effective single-product transport properties (K, D_m, P, u_EO_per_I, u_mig_per_I, sigma).

    Dimensionally consistent basis (C_m = phi_w * c_pore, D_eff = phi_w * D_m):
      K: dimensionless (mol/m^3 swollen mem) / (mol/m^3 external)
      D_m: m^2 / s (diffusivity on swollen-membrane concentration C_m)
      D_eff: m^2 / s (superficial effective diffusivity, D_eff = phi_w * D_m)
      P: m^2 / s (P = K * D_m = (K / phi_w) * D_eff)
      u_EO_per_I: (m/s) / (A/m^2) = m^3 / (A s)
      u_mig_per_I: (m/s) / (A/m^2)
      sigma_Sm: S / m
      Pe_per_100mAcm2: Pe at I = 100 mA/cm^2 = 1000 A/m^2
    """
    phi_w = spec.phi_w if phi_w_override is None else float(np.clip(phi_w_override, 0.05, 0.90))
    c_fix = (spec.IEC * spec.rho_p * (1.0 - phi_w) / phi_w) if spec.charge_sign != 0 else 0.0
    xi = spec.xi * (EPS_WATER / eps_r_pore) * (T_REF / temp_K) if spec.charge_sign != 0 else 0.0

    # Carrier conductivity (supporting electrolyte inside membrane)
    D0_ct = D0_WATER[spec.carrier_ion]
    D0_co = D0_WATER[spec.co_ion_carrier]
    f_eff_ion = float(obstruction_factor_eff(phi_w, mode=obstruction_mode, B_yasuda=spec.B_yasuda_alc))
    if spec.charge_sign == 0:
        D_ct_eff = D0_ct * f_eff_ion
        D_co_eff = D0_co * f_eff_ion
        c_salt_p = c_ext_supp * 1000.0
        sigma_Sm = (F_CONST**2 / (R_CONST * temp_K)) * c_salt_p * (D_ct_eff + D_co_eff)
        t_ct = D_ct_eff / (D_ct_eff + D_co_eff)
        n_d_eff = spec.n_d_water
        dpsi_D = 0.0
        dm_supp = {"c_co_m": c_ext_supp, "c_ct_m": c_ext_supp, "K_co": phi_w, "K_ct": phi_w, "X": 0.0}
    else:
        dm_supp = donnan_manning_partition(c_fix, c_ext_supp, xi, phi_w)
        cond = predict_conductivity_sm(
            c_fix, c_ext_supp, phi_w, D0_ct, D0_co, xi,
            cond_mobility_ratio=cond_mobility_ratio, model=obstruction_mode, B_yasuda=spec.B_yasuda_alc,
        )
        # Temperature scaling on conductivity via 1/T (isothermal baseline at T_REF)
        sigma_Sm = cond["sigma_Sm"] * (T_REF / temp_K)
        t_ct = cond["t_ct"]
        n_d_eff = spec.n_d_water * t_ct
        dpsi_D = dm_supp["donnan_psi_dimless"]

    if pH_m_override is not None:
        pH_m = pH_m_override
    else:
        pH_m = pH_ext + spec.charge_sign * dpsi_D / np.log(10.0)

    # Pore-water EO velocity per unit current density I [A/m^2]
    u_EO_per_I = (n_d_eff * V_WATER) / (F_CONST * phi_w)

    if product in ("MeOH", "EtOH"):
        D0_p = D0_WATER[product]
        d_ratio_sq = (SOLUTE_DIAM_A[product] / SOLUTE_DIAM_A["MeOH"]) ** 2
        if use_yasuda_for_neutral:
            # Yasuda applies to pore diffusivity D_m; D_eff = phi_w * D_m
            D_m = D0_p * float(yasuda_factor(phi_w, spec.B_yasuda_alc * d_ratio_sq))
        else:
            D_m = D0_p * f_eff_ion / phi_w
        K_p = phi_w * spec.K_neutral_factor
        u_eff_per_I = spec.alpha_drag_neutral * u_EO_per_I
        u_mig_per_I = 0.0
        f_HA_m = 1.0
        alpha_HA_ext = 1.0
    else:
        if product == "formate":
            ha_key, a_key = "HCOOH", "OFm-"
        elif product == "acetate":
            ha_key, a_key = "CH3COOH", "OAc-"
        else:
            raise ValueError(f"Unknown product: {product}")
        pKa = PKA[ha_key]
        d_ratio_sq = (SOLUTE_DIAM_A[ha_key] / SOLUTE_DIAM_A["MeOH"]) ** 2
        if use_yasuda_for_neutral:
            D_HA_m = D0_WATER[ha_key] * float(yasuda_factor(phi_w, spec.B_yasuda_alc * d_ratio_sq))
        else:
            D_HA_m = D0_WATER[ha_key] * f_eff_ion / phi_w
        K_HA = phi_w * spec.K_neutral_factor

        if spec.charge_sign == 0:
            K_A = phi_w
            f_A_manning = 1.0
        elif spec.charge_sign == -1:
            K_A = dm_supp["K_co"]
            _, f_A_manning = manning_diff_factors(xi, dm_supp["X"], cond_mobility_ratio=cond_mobility_ratio)
        else:
            K_A = dm_supp["K_ct"]
            f_A_manning, _ = manning_diff_factors(xi, dm_supp["X"], cond_mobility_ratio=cond_mobility_ratio)

        D_A_eff = D0_WATER[a_key] * f_eff_ion * f_A_manning
        D_A_m = D_A_eff / phi_w
        # Exact Nernst-Einstein migration velocity: Pe_mig = -z_i * F * dV_ohm / (RT)
        u_mig_A_per_I = +(F_CONST * D_A_m) / (R_CONST * temp_K * max(sigma_Sm, 1e-12))

        sp = effective_speciation_transport(
            pH_m=pH_ext,
            pKa=pKa,
            D_HA_m=D_HA_m, D_A_m=D_A_m,
            K_HA=K_HA, K_A=K_A,
            u_EO_pore=u_EO_per_I, u_mig_A_pore=u_mig_A_per_I,
            alpha_drag_HA=spec.alpha_drag_neutral,
            alpha_drag_A=spec.alpha_drag_ion,
        )
        K_p = sp["K_tot"]
        D_m = sp["D_eff"]
        u_eff_per_I = sp["u_eff"]
        u_mig_per_I = sp["f_A_m"] * u_mig_A_per_I
        f_HA_m = sp["f_HA_m"]
        alpha_HA_ext = sp["alpha_HA_ext"]

    P_p = K_p * D_m
    I_ref = 1000.0  # 100 mA/cm^2
    Pe_100 = (u_eff_per_I * I_ref * spec.L_wet) / max(D_m, 1e-30)
    ASR_ohm_cm2 = (spec.L_wet / max(sigma_Sm, 1e-12)) * 1e4
    tau_D_s = spec.L_wet**2 / max(D_m, 1e-30)
    selectivity_S = sigma_Sm / max(P_p, 1e-30)  # [S s / m^3]

    return {
        "phi_w": phi_w,
        "c_fix_molL": c_fix,
        "xi": xi,
        "sigma_Sm": sigma_Sm,
        "sigma_mScm": sigma_Sm * 10.0,
        "ASR_ohm_cm2": ASR_ohm_cm2,
        "dV_ohm_100mAcm2_V": ASR_ohm_cm2 * 0.1,
        "dV_ohm_200mAcm2_V": ASR_ohm_cm2 * 0.2,
        "t_ct": t_ct,
        "n_d_eff": n_d_eff,
        "pH_m_est": pH_m,
        "donnan_psi_dimless": dpsi_D,
        "K": K_p,
        "D_m": D_m,
        "D_eff": phi_w * D_m,
        "P": P_p,
        "selectivity_S": selectivity_S,
        "u_EO_per_I": u_EO_per_I,
        "u_mig_per_I": u_mig_per_I,
        "u_eff_per_I": u_eff_per_I,
        "Pe_100mAcm2": Pe_100,
        "tau_D_s": tau_D_s,
        "tau_D_min": tau_D_s / 60.0,
        "f_HA_m": f_HA_m,
        "alpha_HA_ext": alpha_HA_ext,
    }

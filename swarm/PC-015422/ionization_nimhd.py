"""Multi-species thermal ionization, molecular dissociation, and non-ideal MHD diffusivities.

Covers:
  1. Pure-atomic Saha mode reproducing Gammie, Liao & Ricker (2016, arXiv:1607.02132) Table 1 & Eq. (24).
  2. Coupled molecular-dissociation + Saha mode (SiO, O2, MgO, FeO) with NIST ionization/dissociation
     energies and optional polar-SiO Born dipole electron-neutral momentum-transfer cross section.
  3. Exact Ohmic (eta_O), Hall (eta_H), and ambipolar (eta_A) diffusivities (cgs-Gaussian).

All units are cgs-Gaussian unless stated otherwise.
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import brentq

# Physical constants (cgs-Gaussian)
K_B = 1.380649e-16        # erg / K
H_PL = 6.62607015e-27     # erg s
HBAR = H_PL / (2.0 * np.pi)
M_E = 9.1093837e-28       # g
M_P = 1.67262192e-24      # g
E_CH = 4.8032047e-10      # statC
C_LT = 2.99792458e10      # cm / s
EV_ERG = 1.602176634e-12  # erg / eV
A_0 = 5.2917721e-9        # Bohr radius, cm
G_NEW = 6.67430e-8        # cm^3 / (g s^2)
M_EARTH = 5.9722e27       # g
R_EARTH = 6.371e8         # cm

# Lunar soil composition from Gammie et al. (2016) Table 1 (Prettyman et al. 2006)
# Format: (number_fraction_raw, atomic_mass_mp, chi_1_eV, g_ion / g_neutral)
LUNAR_SOIL_SPECIES: dict[str, tuple[float, float, float, float]] = {
    "O":  (61.0,   15.999, 13.6181, 4.0 / 9.0),
    "Na": (0.29,   22.990,  5.1391, 1.0 / 2.0),
    "Mg": (5.1,    24.305,  7.6462, 2.0 / 1.0),
    "Al": (7.5,    26.982,  5.9858, 1.0 / 6.0),
    "Si": (17.0,   28.085,  8.1517, 6.0 / 9.0),
    "K":  (0.058,  39.098,  4.3407, 1.0 / 2.0),
    "Ca": (4.8,    40.078,  6.1132, 2.0 / 1.0),
    "Ti": (0.71,   47.867,  6.8281, 28.0 / 21.0),
    "Fe": (4.0,    55.845,  7.9025, 30.0 / 25.0),
}

# Normalize elemental number fractions to sum to 1
_RAW_SUM = sum(v[0] for v in LUNAR_SOIL_SPECIES.values())
ELEMENT_ABUND = {k: v[0] / _RAW_SUM for k, v in LUNAR_SOIL_SPECIES.items()}
MU_ATOMIC_MP = sum(ELEMENT_ABUND[k] * v[1] for k, v in LUNAR_SOIL_SPECIES.items())

# Diatomic molecular dissociation data: AB <-> A + B
# Format: (A, B, D0_eV, theta_rot_K, theta_vib_K, gA*gB/gAB, sym_num)
# D0 from NIST/JANAF; O2 also cross-checked vs Pahlevan+2026 (arXiv:2603.05322) Table B1.
MOLECULES: dict[str, tuple[str, str, float, float, float, float, float]] = {
    "SiO": ("Si", "O", 8.26,  1.046, 1786.0, 9.0 * 9.0 / 1.0, 1.0),   # SiO ^1Sigma+
    "O2":  ("O",  "O", 5.115, 2.079, 2274.0, 9.0 * 9.0 / 3.0, 2.0),   # O2 ^3Sigma_g-
    "MgO": ("Mg", "O", 3.90,  0.826, 1130.0, 1.0 * 9.0 / 1.0, 1.0),   # MgO ^1Sigma+
    "FeO": ("Fe", "O", 4.20,  0.744, 1266.0, 25.0 * 9.0 / 25.0, 1.0), # FeO ^5Delta (approx)
}

# SiO permanent electric dipole moment: 3.10 Debye = 3.10e-18 statC cm (NIST CCCBDB)
D_SIO_CGS = 3.10e-18


def saha_K_n(T: float, chi_eV: float, g_ratio: float) -> float:
    """Saha constant K_n = n_e * n_+ / n_0 [cm^-3]."""
    lam3_inv = (2.0 * np.pi * M_E * K_B * T / (H_PL * H_PL)) ** 1.5
    arg = -chi_eV * EV_ERG / (K_B * T)
    if arg < -700.0:
        return 0.0
    return float(2.0 * g_ratio * lam3_inv * np.exp(arg))


def dissoc_K_n(mol: str, T: float, use_o2_janaf: bool = True) -> float:
    """Dissociation equilibrium constant K_n = n_A * n_B / n_AB [cm^-3]."""
    A, B, D0_eV, theta_r, theta_v, g_fac, sym = MOLECULES[mol]
    if mol == "O2" and use_o2_janaf:
        # Pahlevan+2026 (arXiv:2603.05322) Table B1 JANAF linear fit for O2(g) = 2 O(g):
        # dS0 = 131.2 J/(mol K), dH0 = 504.7 kJ/mol, standard state P0 = 1 bar = 1e6 dyn/cm^2
        R = 8.314462618
        dG = 504.7e3 - T * 131.2
        ln_Kp = np.clip(-dG / (R * T), -700.0, 700.0)
        Kp_dyn = np.exp(ln_Kp) * 1e6
        return float(Kp_dyn / (K_B * T))
    mA = LUNAR_SOIL_SPECIES[A][1] * M_P
    mB = LUNAR_SOIL_SPECIES[B][1] * M_P
    mu_red = mA * mB / (mA + mB)
    trans = (2.0 * np.pi * mu_red * K_B * T / (H_PL * H_PL)) ** 1.5
    z_rot = max(T / (sym * theta_r), 1.0)
    ex_v = np.exp(-theta_v / T) if theta_v / T < 700.0 else 0.0
    z_vib = 1.0 / max(1.0 - ex_v, 1e-30)
    arg = -D0_eV * EV_ERG / (K_B * T)
    if arg < -700.0:
        return 0.0
    return float(trans * g_fac / (z_rot * z_vib) * np.exp(arg))


def solve_molecular_neutral_eq(
    n_elem: dict[str, float], T: float, use_o2_janaf: bool = True
) -> tuple[dict[str, float], dict[str, float]]:
    """Solve coupled neutral gas equilibrium for SiO, O2, MgO, FeO given elemental number densities.

    Because every molecule contains O, given free atomic n_O in (0, n_O_tot],
    n_A = n_A_tot / (1 + n_O / K_AO) for A in {Si, Mg, Fe}, and
    n_O_tot = n_O + 2 n_O^2 / K_O2 + sum_A n_A_tot * (n_O / (K_AO + n_O)).
    Strictly increasing in n_O => unique global root via brentq.
    """
    nO_tot = n_elem["O"]
    Ks = {m: dissoc_K_n(m, T, use_o2_janaf=use_o2_janaf) for m in MOLECULES}

    def residual(log_nO: float) -> float:
        nO = 10.0 ** log_nO
        tot = nO
        KO2 = Ks["O2"]
        if KO2 > 0:
            tot += 2.0 * nO * nO / KO2
        else:
            tot += 1e99
        for mol, (A, _, _, _, _, _, _) in MOLECULES.items():
            if mol == "O2":
                continue
            Km = Ks[mol]
            if Km > 0:
                tot += n_elem[A] * nO / (Km + nO)
            else:
                tot += n_elem[A]
        return tot - nO_tot

    hi = np.log10(nO_tot)
    lo = hi - 40.0
    if residual(hi) <= 0:
        nO = nO_tot
    else:
        while residual(lo) > 0 and lo > -300.0:
            lo -= 30.0
        nO = 10.0 ** brentq(residual, lo, hi, xtol=1e-12, rtol=1e-12) if residual(lo) < 0 else 0.0

    n_atoms = dict(n_elem)
    n_atoms["O"] = nO
    n_mols: dict[str, float] = {}
    n_mols["O2"] = (nO * nO / Ks["O2"]) if (Ks["O2"] > 0 and nO > 0) else 0.0
    for mol, (A, _, _, _, _, _, _) in MOLECULES.items():
        if mol == "O2":
            continue
        Km = Ks[mol]
        if Km > 0:
            frac_mol = nO / (Km + nO)
        else:
            frac_mol = 1.0
        n_mols[mol] = n_elem[A] * frac_mol
        n_atoms[A] = n_elem[A] * (1.0 - frac_mol)
    return n_atoms, n_mols


def sio_born_cross_section(T: float) -> float:
    """Thermal-averaged Born electron-dipole momentum-transfer cross section for SiO (d=3.10 D).

    For a fixed dipole d, sigma_m(E) = (8 pi / 3) (e d / (hbar v_e))^2.
    For a 3D Maxwellian, <v_e> = sqrt(8 k_B T / (pi m_e)) and <v_e^-1> = sqrt(2 m_e / (pi k_B T)),
    so <v_e^-1> / <v_e> = m_e / (2 k_B T), yielding
      sigma_eff = <sigma_m v_e> / <v_e> = (4 pi / 3) (e d / hbar)^2 m_e / (k_B T).
    (Note: the exact Lorentz conductivity integral for nu ~ v^-1 adds a factor ~1.18 relative to Drude.)
    """
    return float((4.0 * np.pi / 3.0) * (E_CH * D_SIO_CGS / HBAR) ** 2 * M_E / (K_B * T))


def compute_plasma_state(
    rho: float,
    T: float,
    B_G: float = 0.0,
    mode: str = "molecular",
    alkali_scale: float = 1.0,
    sigma_en_atom: float = 1.0e-15,
    sigma_sio_mode: str = "born",
    droplet_scav: float = 1.0,
    coulomb_log: float | None = None,
    gamma_drag: float = 1.7e13,
    vap_curve_condense: bool = False,
) -> dict[str, float]:
    """Compute ionization fraction, collision frequencies, and non-ideal MHD diffusivities.

    Parameters
    ----------
    rho : float
        Gas mass density [g/cm^3].
    T : float
        Temperature [K].
    B_G : float
        Magnetic field magnitude [G].
    mode : {"atomic", "molecular"}
        "atomic": pure atomic Saha (Gammie+2016 §3 benchmark).
        "molecular": coupled SiO, O2, MgO, FeO dissociation + Saha (including SiO+ ionization).
    alkali_scale : float
        Multiplier on Na and K abundances (e.g., 0.1 for volatile-depleted, 10 for enriched).
    sigma_en_atom : float
        Electron-neutral cross section for atoms [cm^2] (Gammie+2016 uses 1e-15).
    sigma_sio_mode : {"atom", "born", "high"}
        "atom": use sigma_en_atom for SiO; "born": Born dipole (1.38e-14 cm^2 at 4000 K);
        "high": fixed 3e-14 cm^2.
    droplet_scav : float
        Factor multiplying n_e (<= 1.0) to bracket electron adsorption onto liquid melt droplets.
    coulomb_log : float or None
        If None, compute Spitzer ln(Lambda) clamped to >= 2.0; if float (e.g. 4.0), fix it.
    vap_curve_condense : bool
        If True and ideal pressure > Melosh (2007) vapor pressure P_vap = 9.4e13 exp(-57000/T),
        evaluate ionization in the saturated vapor phase at P_vap (Gammie+2016 Fig. 2 treatment).
    """
    rho = float(max(rho, 1e-30))
    T = float(max(T, 300.0))

    # Build elemental abundances with scaled Na, K
    abund = dict(ELEMENT_ABUND)
    abund["Na"] *= alkali_scale
    abund["K"] *= alkali_scale
    asum = sum(abund.values())
    abund = {k: v / asum for k, v in abund.items()}
    mu_at = sum(abund[k] * LUNAR_SOIL_SPECIES[k][1] for k in abund)
    n_atom_tot = rho / (mu_at * M_P)

    # Optional two-phase saturation vapor clamp (Gammie+2016 §3: P_vap = 9.4e13 exp(-11.4 / T5))
    cond_frac = 0.0
    if vap_curve_condense:
        P_vap = 9.4e13 * np.exp(-11.4 / (T / 5000.0))
        P_est = n_atom_tot * K_B * T
        if P_est > P_vap:
            cond_frac = 1.0 - P_vap / P_est
            n_atom_tot = P_vap / (K_B * T)

    n_elem = {k: abund[k] * n_atom_tot for k in abund}

    if mode == "atomic":
        n_neut_atoms = n_elem
        n_mols: dict[str, float] = {}
        ion_specs = [(k, n_elem[k], LUNAR_SOIL_SPECIES[k][2], LUNAR_SOIL_SPECIES[k][3], LUNAR_SOIL_SPECIES[k][1])
                     for k in abund]
    elif mode == "molecular":
        n_neut_atoms, n_mols = solve_molecular_neutral_eq(n_elem, T)
        ion_specs = [(k, n_neut_atoms[k], LUNAR_SOIL_SPECIES[k][2], LUNAR_SOIL_SPECIES[k][3], LUNAR_SOIL_SPECIES[k][1])
                     for k in abund]
        # SiO vertical ionization energy 11.49 eV (NIST CCCBDB), g+/g0 = 2/1
        ion_specs.append(("SiO", n_mols["SiO"], 11.49, 2.0, 44.084))
    else:
        raise ValueError(f"Unknown mode: {mode}")

    # Solve exact global charge neutrality: n_e = sum_s n_s * K_s / (n_e + K_s)
    Ks_ion = [(nm, ns, saha_K_n(T, chi, gr), mass_mp) for (nm, ns, chi, gr, mass_mp) in ion_specs if ns > 0]
    def charge_res(log_ne: float) -> float:
        ne = 10.0 ** log_ne
        pos = sum(ns * K / (ne + K) for (_, ns, K, _) in Ks_ion if K > 0)
        return ne - pos

    n_gas_tot = sum(n_neut_atoms.values()) + sum(n_mols.values())
    max_K = max((K for (_, _, K, _) in Ks_ion), default=0.0)
    if max_K <= 0.0:
        n_e = 0.0
    else:
        hi = np.log10(max(n_gas_tot, 1.0)) + 0.1
        # Lower bound: if ne -> 0, pos -> sum ns (bounded by n_gas_tot)
        lo = -60.0
        while charge_res(lo) > 0 and lo > -250.0:
            lo -= 30.0
        if charge_res(lo) >= 0:
            n_e = 0.0
        else:
            n_e = 10.0 ** brentq(charge_res, lo, hi, xtol=1e-12, rtol=1e-12)

    # Electron breakdown and mean ion mass
    n_ions = {}
    rho_i = 0.0
    for nm, ns, K, mass_mp in Ks_ion:
        ni = ns * K / (n_e + K) if (n_e + K) > 0 and K > 0 else 0.0
        n_ions[nm] = ni
        rho_i += ni * mass_mp * M_P

    # Apply optional droplet scavenging to free carriers
    n_e_eff = n_e * droplet_scav
    rho_i_eff = rho_i * droplet_scav
    y_e = n_e_eff / max(n_gas_tot, 1e-30)

    # Collision frequencies (Gammie+2016 §3 equations)
    v_e = np.sqrt(8.0 * K_B * T / (np.pi * M_E))
    n_neut_non_sio = sum(max(n_neut_atoms[k] - n_ions.get(k, 0.0), 0.0) for k in n_neut_atoms)
    n_mol_non_sio = sum(v for k, v in n_mols.items() if k != "SiO")
    n_sio_neut = max(n_mols.get("SiO", 0.0) - n_ions.get("SiO", 0.0), 0.0)

    if sigma_sio_mode == "atom":
        sig_sio = sigma_en_atom
    elif sigma_sio_mode == "born":
        sig_sio = max(sigma_en_atom, sio_born_cross_section(T))
    elif sigma_sio_mode == "high":
        sig_sio = 3.0e-14
    else:
        raise ValueError(f"Unknown sigma_sio_mode: {sigma_sio_mode}")

    nu_en = ((n_neut_non_sio + n_mol_non_sio) * sigma_en_atom + n_sio_neut * sig_sio) * v_e

    if coulomb_log is None:
        if n_e_eff > 0:
            arg_L = 1.5 * (K_B * T) ** 1.5 / (E_CH**3 * np.sqrt(np.pi * n_e_eff))
            ln_L = float(np.clip(np.log(max(arg_L, 1.0)), 2.0, 25.0))
        else:
            ln_L = 4.0
    else:
        ln_L = float(coulomb_log)

    nu_ei = n_e_eff * (8.0 * np.pi * E_CH**4 * ln_L) / (M_E**2 * v_e**3) if n_e_eff > 0 else 0.0
    nu_e = nu_en + nu_ei

    if n_e_eff > 0 and nu_e > 0:
        sigma_O = n_e_eff * E_CH**2 / (M_E * nu_e)
        eta_O = C_LT**2 / (4.0 * np.pi * sigma_O)
        eta_H = C_LT * B_G / (4.0 * np.pi * E_CH * n_e_eff)
    else:
        sigma_O = 0.0
        eta_O = 1e99
        eta_H = 1e99

    rho_gas = max(rho * (1.0 - cond_frac), 1e-30)
    rho_n = max(rho_gas - rho_i_eff, 0.0)
    if rho_i_eff > 0 and B_G > 0:
        # Exact two-fluid ambipolar diffusivity (valid at arbitrary ionization fraction):
        # eta_A = B^2 rho_n / (4 pi gamma_d rho_i rho_gas^2)
        eta_A = B_G**2 * rho_n / (4.0 * np.pi * gamma_drag * rho_i_eff * rho_gas**2)
    else:
        eta_A = 0.0 if B_G == 0 else 1e99

    # Mean molecular weight of neutral+ion gas
    mu_gas = (rho * (1.0 - cond_frac)) / max(n_gas_tot * M_P, 1e-30)
    f_Na_ion = n_ions.get("Na", 0.0) / max(n_e, 1e-30)
    f_K_ion = n_ions.get("K", 0.0) / max(n_e, 1e-30)
    f_SiO = n_mols.get("SiO", 0.0) / max(n_gas_tot, 1e-30)

    return {
        "n_tot": float(n_gas_tot),
        "n_e": float(n_e_eff),
        "y_e": float(y_e),
        "rho_i": float(rho_i_eff),
        "mu_gas": float(mu_gas),
        "nu_en": float(nu_en),
        "nu_ei": float(nu_ei),
        "ln_Lambda": float(ln_L),
        "sigma_O": float(sigma_O),
        "eta_O": float(eta_O),
        "eta_H": float(eta_H),
        "eta_A": float(eta_A),
        "H_over_O": float(eta_H / eta_O) if (eta_O > 0 and np.isfinite(eta_O)) else np.nan,
        "A_over_O": float(eta_A / eta_O) if (eta_O > 0 and np.isfinite(eta_O)) else np.nan,
        "f_e_Na": float(f_Na_ion),
        "f_e_K": float(f_K_ion),
        "f_SiO": float(f_SiO),
        "cond_frac": float(cond_frac),
        "sigma_SiO": float(sig_sio),
    }


def gammie2016_eq24_T5(rho: float, x_RE: float) -> float:
    """Gammie et al. (2016) Eq. (24) fit for Re_M = 10^4: T5^-1 = 1.04 - 0.084 ln rho + 0.091 ln x."""
    return 1.0 / (1.04 - 0.084 * np.log(rho) + 0.091 * np.log(x_RE))


if __name__ == "__main__":
    print(f"Lunar soil atomic mean weight mu_at = {MU_ATOMIC_MP:.2f} m_p")
    print(f"SiO Born dipole cross section at 4000 K: {sio_born_cross_section(4000.0):.3e} cm^2")
    print(f"SiO Born dipole cross section at 6000 K: {sio_born_cross_section(6000.0):.3e} cm^2")

    # Test 1: O2 dissociation stat-mech vs JANAF Table B1 from Pahlevan+2026 (arXiv:2603.05322)
    print("\n--- Test 1: O2 dissociation K_n (stat-mech vs Pahlevan+2026 Table B1 JANAF) ---")
    for T in [3000.0, 4000.0, 5000.0, 6000.0]:
        k_jan = dissoc_K_n("O2", T, use_o2_janaf=True)
        k_sm = dissoc_K_n("O2", T, use_o2_janaf=False)
        print(f"  T={T:.0f} K: K_n(JANAF)={k_jan:.3e}, K_n(stat-mech)={k_sm:.3e}, ratio={k_sm/k_jan:.2f}")

    # Test 2: Gammie et al. (2016) Eq. (24) benchmark (Re_M = c_s H / eta_O = 10^4, mu=44, ln Lambda=4)
    print("\n--- Test 2: Gammie+2016 Eq. (24) Re_M = 10^4 check (pure atomic Saha, sigma=1e-15, lnL=4) ---")
    for x in [1.0, 2.0, 4.0, 8.0]:
        Omega = np.sqrt(G_NEW * M_EARTH / (x * R_EARTH) ** 3)
        for rho in [1e-6, 1e-4, 1e-3]:
            T5_g = gammie2016_eq24_T5(rho, x)
            T_g = 5000.0 * T5_g
            def rem_log(T_val: float, mode: str, sig_sio: str = "atom") -> float:
                st = compute_plasma_state(
                    rho, T_val, mode=mode, sigma_en_atom=1e-15,
                    sigma_sio_mode=sig_sio, coulomb_log=4.0, vap_curve_condense=False
                )
                cs2 = K_B * T_val / (44.0 * M_P)
                ReM = cs2 / (Omega * st["eta_O"])
                return np.log10(max(ReM, 1e-30)) - 4.0
            T_at = brentq(lambda t: rem_log(t, "atomic"), 1200.0, 8000.0, xtol=0.1)
            T_mol = brentq(lambda t: rem_log(t, "molecular", "born"), 1200.0, 8000.0, xtol=0.1)
            print(f"  x={x:.0f} R_E, rho={rho:.0e}: Gammie Eq24={T_g:5.0f} K | "
                  f"our atomic={T_at:5.0f} K (diff={T_at-T_g:+4.0f} K) | "
                  f"mol+BornSiO={T_mol:5.0f} K")

    # Test 3: Gammie+2016 §3 Hall/Ohmic & Ambipolar/Ohmic at reference state (x=3, m=5, T=5000 K)
    print("\n--- Test 3: Non-ideal MHD ratios at reference midplane vs wind base/outer streamline ---")
    cases = [
        ("Ref midplane (rho=6e-3, T=5000, B=1700)", 6.1e-3, 5000.0, 1700.0),
        ("BL base (rho=1e-3, T=5000, B=1000)", 1e-3, 5000.0, 1000.0),
        ("BL wind mid (rho=1e-6, T=3000, B=100)", 1e-6, 3000.0, 100.0),
        ("BL wind far (rho=1e-8, T=2200, B=10)", 1e-8, 2200.0, 10.0),
        ("BL wind thin (rho=1e-10, T=1800, B=1)", 1e-10, 1800.0, 1.0),
    ]
    for label, r, t, b in cases:
        st = compute_plasma_state(r, t, B_G=b, mode="molecular", sigma_sio_mode="born")
        print(f"  {label}:")
        print(f"    y_e={st['y_e']:.2e} (Na:{st['f_e_Na']:.2f} K:{st['f_e_K']:.2f}) f_SiO={st['f_SiO']:.2f} "
              f"eta_O={st['eta_O']:.2e} H/O={st['H_over_O']:.2e} A/O={st['A_over_O']:.2e}")

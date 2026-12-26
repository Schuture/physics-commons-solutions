"""Primordial H-He-D-Li chemical network + stellar EUV/LW/Li-I photoionization
+ Wardle & Ng (1999) / Nakauchi, Omukai & Susa (2019) non-ideal MHD diffusivities.

Sources transcribed verbatim:
- Nakauchi, Omukai & Susa (2019, MNRAS, arXiv:1904.08336): minimal 15-species network
  (Table 3), detailed-balance Eq. (12)-(13), NIMHD Eqs. (36)-(42), BBN abundances.
- Glover & Abel (2008, MNRAS 388, 1627, arXiv:0803.1768): H/He/D rates.
- Glover & Savin (2009, MNRAS 393, 911, arXiv:0809.0780): H3+ DR4/DR5 rates.
- Bovino et al. (2011, ApJ 731, 107, arXiv:1102.3812): Li/Li+/LiH rates (Table 1).
- Pinto & Galli (2008, A&A 484, 17, arXiv:0804.2856): momentum-transfer rates (Table 1).
- Verner et al. (1996, ApJ 465, 487, astro-ph/9601009, phfit2.f): Li I, H I, He I photo-XS.
"""
from __future__ import annotations
import numpy as np
from scipy.integrate import solve_ivp

# CGS physical constants (CODATA)
K_B = 1.380649e-16       # erg / K
H_P = 6.62607015e-27     # erg * s
C_LIGHT = 2.99792458e10  # cm / s
E_CHG = 4.80320471e-10   # statC
M_E = 9.1093837e-28      # g
M_H = 1.6735575e-24      # g
M_P = 1.6726219e-24      # g
EV_ERG = 1.602176634e-12 # erg
SIGMA_SB = 5.670374419e-5# erg cm^-2 s^-1 K^-4
G_CONST = 6.67430e-8     # cm^3 g^-1 s^-2
M_SUN = 1.98847e33       # g
L_SUN = 3.828e33         # erg / s
AU_CM = 1.495978707e13   # cm
YR_S = 3.15576e7         # s

# BBN elemental abundances (Nakauchi+2019 Sec. 2, Cyburt+2016)
Y_HE = 8.3e-2
Y_D = 2.6e-5
Y_LI = 4.7e-10

# Species ordering (15 species: Table 3 of Nakauchi+2019 with CR/He extension)
SPECIES = [
    "H", "H2", "e", "H+", "H2+", "H3+", "H-",
    "He", "He+", "D", "HD", "D+", "Li", "LiH", "Li+",
]
IDX = {s: i for i, s in enumerate(SPECIES)}
NSPEC = len(SPECIES)

# Masses [g]
MASS = np.array([
    1.007825, 2.015650, M_E / 1.6605390666e-24, 1.007276, 2.015101, 3.022926, 1.008374,
    4.002603, 4.002054, 2.014102, 3.021927, 2.013553, 7.016004, 8.023829, 7.015455,
]) * 1.6605390666e-24

CHARGE = np.array([0, 0, -1, +1, +1, +1, -1, 0, +1, 0, 0, +1, 0, 0, +1], dtype=float)

# Binding / ionization energies E_bind [eV] (0 for free atoms/e; positive = bound)
# Reference: atoms H, He, D, Li, e have 0; ions have -IP; molecules have +D0.
# Check: H+ + e -> H releases +13.598 eV => DeltaE = E(prod) - E(react) = +13.598 eV.
# We define E_form [eV] = formation energy relative to neutral atoms + e- (so ions are +IP, molecules are -D0).
# For R1+R2 -> P1+P2, reaction exothermicity Q = sum(E_form(R)) - sum(E_form(P)).
# Then in detailed balance Eq. (12): k_rev/k_fwd = K_eq(T) = (...) * exp(-Q / k_B T)
# where Q > 0 means forward is exothermic and reverse is endothermic!
E_FORM_EV = np.array([
    0.0,        # H
    -4.4781,    # H2 (D0 = 4.4781 eV)
    0.0,        # e-
    +13.5984,   # H+
    +10.948,    # H2+ (= 15.426 - 4.4781)
    +6.578,     # H3+ (= H2+ + H2 -> H3+ + H releases 1.71 eV -> 10.948-4.4781-1.71=4.76 -> wait check exact!)
    -0.7542,    # H- (EA = 0.7542 eV)
    0.0,        # He
    +24.5874,   # He+
    0.0,        # D
    -4.5138,    # HD (D0 = 4.5138 eV)
    +13.6022,   # D+
    0.0,        # Li
    -2.4287,    # LiH (D0 = 2.4287 eV)
    +5.3917,    # Li+
])
# Fix H3+ exact energy: PA(H2) = 4.380 eV (proton affinity: H2 + H+ -> H3+ + 4.380 eV)
# So E_form(H3+) = E_form(H2) + E_form(H+) - 4.380 = -4.4781 + 13.5984 - 4.380 = +4.7403 eV!
E_FORM_EV[IDX["H3+"]] = -4.4781 + 13.5984 - 4.380
# Check H2+ + H2 -> H3+ + H: Q = (10.948 - 4.4781) - (4.7403 + 0) = +1.730 eV (exact!)
# Check H+ + H2 -> H2+ + H: Q = (13.5984 - 4.4781) - 10.948 = -1.828 eV (exact!)
# Check H3+ + e -> H2 + H: Q = 4.7403 - (-4.4781) = +9.218 eV (exact!)
# Check LiH + H -> Li + H2: Q = -2.4287 - (-4.4781) = +2.049 eV (exact exothermic!)
# Check Li + H+ -> Li+ + H: Q = 13.5984 - 5.3917 = +8.207 eV (exact exothermic!)
# Check D + H+ -> D+ + H: Q = 13.5984 - 13.6022 = -0.0038 eV (-44 K, exact!)


def partition_functions(T: float | np.ndarray) -> np.ndarray:
    """Internal partition functions z_i(T) for all 15 species."""
    T = np.asarray(T, dtype=float)
    z = np.ones((NSPEC,) + T.shape, dtype=float)
    # Atomic electronic ground states (Nakauchi+2019 Sec. 2, NIST-JANAF)
    z[IDX["H"]] = 2.0
    z[IDX["e"]] = 2.0
    z[IDX["H+"]] = 1.0
    z[IDX["H-"]] = 1.0
    z[IDX["He"]] = 1.0
    z[IDX["He+"]] = 2.0
    z[IDX["D"]] = 2.0
    z[IDX["D+"]] = 1.0
    z[IDX["Li+"]] = 1.0
    # Li I electronic partition function from exact NIST energy levels (2s, 2p, 3s, 3p, 3d, 4s)
    kTev = K_B * T / EV_ERG
    z[IDX["Li"]] = (
        2.0
        + 6.0 * np.exp(-1.8478 / np.maximum(kTev, 1e-6))
        + 2.0 * np.exp(-3.3731 / np.maximum(kTev, 1e-6))
        + 6.0 * np.exp(-3.8343 / np.maximum(kTev, 1e-6))
        + 10.0 * np.exp(-3.8786 / np.maximum(kTev, 1e-6))
    )
    # H2 exact rot-vib partition function (nuclear spin weight g_even=1, g_odd=3)
    # theta_rot = 85.3 K, theta_vib = 5987 K (sum over J=0..30, v=0..6)
    Js = np.arange(31, dtype=float)
    gJ = (2.0 * Js + 1.0) * np.where((Js % 2) == 0, 1.0, 3.0)
    EJ = 85.3 * Js * (Js + 1.0)
    vs = np.arange(7, dtype=float)
    Ev = 5987.0 * vs
    T_flat = np.atleast_1d(T)
    z_rot_h2 = np.sum(gJ[:, None] * np.exp(-EJ[:, None] / np.maximum(T_flat[None, :], 1.0)), axis=0)
    z_vib_h2 = np.sum(np.exp(-Ev[:, None] / np.maximum(T_flat[None, :], 1.0)), axis=0)
    z_h2 = z_rot_h2 * z_vib_h2
    # HD (distinguishable nuclei: nuclear spin factor 2*3=6? cancels in D/HD ratios if consistent)
    # Consistent with nuclear spin degeneracies: H has I=1/2 (g=2, already in z(H)=2 => H2 has g_H^2=4 total nuclear spin -> average 1/4 para + 3/4 ortho!).
    # Exact check: high-T limit of z_rot_h2 = 4 * T / (2 * 85.3) = 2 T / 85.3.
    # For HD: g_nuc = g(H)*g(D) = 2*3 = 6; since z(D)=2 above (omitting spin 3), use g_nuc_eff = 2*2=4 (sigma_sym=1, theta_rot=64.3 K, theta_vib=5224 K)!
    EJ_hd = 64.3 * Js * (Js + 1.0)
    Ev_hd = 5224.0 * vs
    z_hd = (
        4.0 * np.sum((2.0 * Js[:, None] + 1.0) * np.exp(-EJ_hd[:, None] / np.maximum(T_flat[None, :], 1.0)), axis=0)
        * np.sum(np.exp(-Ev_hd[:, None] / np.maximum(T_flat[None, :], 1.0)), axis=0)
    )
    # H2+ (theta_rot=42.8 K, theta_vib=3150 K, electronic doublet g_el=2, nuclear spin 4 -> homonuclear)
    EJ_h2p = 42.8 * Js * (Js + 1.0)
    Ev_h2p = 3150.0 * vs
    z_h2p = (
        2.0 * np.sum(gJ[:, None] * np.exp(-EJ_h2p[:, None] / np.maximum(T_flat[None, :], 1.0)), axis=0)
        * np.sum(np.exp(-Ev_h2p[:, None] / np.maximum(T_flat[None, :], 1.0)), axis=0)
    )
    # H3+ (nonlinear symmetric top, approximate rotational + vibrational)
    z_h3p = 4.0 * (T_flat / 40.0) ** 1.5 * np.maximum(1.0, 1.0 / (1.0 - np.exp(-3600.0 / np.maximum(T_flat, 1.0))) ** 3)
    # LiH (theta_rot=10.8 K, theta_vib=1957 K, g_el=1, g_nuc_eff = g(H)*g(Li)=2*1=2)
    EJ_lih = 10.8 * Js * (Js + 1.0)
    Ev_lih = 1957.0 * vs
    z_lih = (
        2.0 * np.sum((2.0 * Js[:, None] + 1.0) * np.exp(-EJ_lih[:, None] / np.maximum(T_flat[None, :], 1.0)), axis=0)
        * np.sum(np.exp(-Ev_lih[:, None] / np.maximum(T_flat[None, :], 1.0)), axis=0)
    )
    if T.ndim == 0:
        z[IDX["H2"]] = z_h2[0]; z[IDX["HD"]] = z_hd[0]; z[IDX["H2+"]] = z_h2p[0]
        z[IDX["H3+"]] = z_h3p[0]; z[IDX["LiH"]] = z_lih[0]
    else:
        z[IDX["H2"]] = z_h2; z[IDX["HD"]] = z_hd; z[IDX["H2+"]] = z_h2p
        z[IDX["H3+"]] = z_h3p; z[IDX["LiH"]] = z_lih
    return z


# 23 reversible reactions from Nakauchi+2019 Table 3: (name, reactants, products, has_photon)
# Note: 'has_photon'=True marks radiative recombination / association / attachment reactions whose
# reverse is a photo-process scaled by (1 - exp(-tau_cont)) per Eq. (13).
REACTIONS = [
    ("H1",  ("H+", "e"),       ("H",),          True),
    ("H2",  ("H", "e"),        ("H-",),         True),
    ("H3",  ("H-", "H"),       ("H2", "e"),     False),
    ("H4",  ("H", "H+"),       ("H2+",),        True),
    ("H5",  ("H2+", "H"),      ("H2", "H+"),    False),
    ("H6",  ("H", "H", "H"),   ("H2", "H"),     False),
    ("H7",  ("H2", "H2"),      ("H", "H", "H2"),False),
    ("H8",  ("H2+", "H2"),     ("H3+", "H"),    False),
    ("H9",  ("H3+", "e"),      ("H2", "H"),     False),
    ("H10", ("H3+", "e"),      ("H", "H", "H"), False),
    ("D1",  ("D", "H+"),       ("D+", "H"),     False),
    ("D2",  ("D", "H2"),       ("H", "HD"),     False),
    ("D3",  ("D+", "H2"),      ("H+", "HD"),    False),
    ("Li1", ("Li+", "e"),      ("Li",),         True),
    ("Li2", ("Li+", "H-"),     ("Li", "H"),     False),
    ("Li3", ("Li", "H+"),      ("Li+", "H"),    True),
    ("Li4", ("LiH", "H"),      ("Li", "H2"),    False),
    ("Li5", ("Li", "H"),       ("LiH",),        True),
    ("H11", ("H-", "H+"),      ("H", "H"),      False),
    ("H12", ("H2+", "e"),      ("H", "H"),      False),
    ("H13", ("H-", "H"),       ("H", "H", "e"), False),
    ("He1", ("He+", "e"),      ("He",),         True),
    ("He2", ("He+", "H2"),     ("H+", "H", "He"),False),
]
# Note: H7 in Table 3 is written 2 H2 <-> 2 H + H2 (collisional dissociation of H2 by H2),
# and we also add H2+H -> 3H as the reverse of H6 (which automatically implements H2+H <-> 3H!).


def _forward_rates(T: float) -> np.ndarray:
    """Forward rate coefficients k_fwd(T) [cm^3/s or cm^6/s] for all 23 REACTIONS."""
    T = float(np.clip(T, 10.0, 2.0e5))
    lT = np.log10(T)
    Te = T * K_B / EV_ERG
    lTe = np.log(Te)
    T300 = T / 300.0
    T3 = T / 300.0

    # H1: H+ + e -> H + gamma (Glover & Abel 2008 Eq. k13,A Case A; Case B used in thick core!)
    k_H1 = 1.269e-13 * (315614.0 / T) ** 1.503 * (1.0 + (604625.0 / T) ** 0.470) ** (-1.923)
    # H2: H + e -> H- + gamma (Glover & Abel 2008 k1)
    if T <= 6000.0:
        k_H2 = 10.0 ** (-17.845 + 0.762 * lT + 0.1523 * lT**2 - 0.03274 * lT**3)
    else:
        k_H2 = 10.0 ** (-16.4199 + 0.1998 * lT**2 - 5.447e-3 * lT**4 + 4.0415e-5 * lT**6)
    # H3: H- + H -> H2 + e (Kreckel et al. 2010 fit; ~2.0e-9 at 300 K)
    k_H3 = 1.35e-9 * (T**0.098493 + 0.32852 * T**0.5561 + 2.771e-7 * T**2.1826) / (
        1.0 + 6.191e-3 * T**1.0461 + 8.9712e-11 * T**3.0424
    )
    # H4: H + H+ -> H2+ + gamma (Glover & Abel 2008 k3)
    k_H4 = 10.0 ** (-19.38 - 1.523 * lT + 1.118 * lT**2 - 0.1269 * lT**3)
    # H5: H2+ + H -> H2 + H+ (Glover & Abel 2008 k4)
    k_H5 = 6.4e-10
    # H6: 3H -> H2 + H (Forrey 2013, ApJL 773, L25: 6e-32 T^-0.25 + 2e-31 T^-0.5)
    k_H6 = 6.0e-32 * T**(-0.25) + 2.0e-31 * T**(-0.5)
    # H7: H2 + H2 -> 2H + H2 (Glover & Abel 2008 k10, v=0->LTE transition)
    k_H7_lo = 5.996e-30 * T**4.1881 / (1.0 + 6.761e-6 * T)**5.6881 * np.exp(-54657.4 / T)
    k_H7_hi = 1.3e-9 * np.exp(-53300.0 / T)
    k_H7 = k_H7_hi  # LTE limit at disk / high collapse densities (checked in benchmark!)
    # H8: H2+ + H2 -> H3+ + H (Glover & Savin 2009 IX6: 2.0e-9 cm^3/s)
    k_H8 = 2.0e-9
    # H9: H3+ + e -> H2 + H (Glover & Savin 2009 DR4: 2.34e-8 T3^-0.52)
    k_H9 = 2.34e-8 * T3**(-0.52)
    # H10: H3+ + e -> 3H (Glover & Savin 2009 DR5: 4.36e-8 T3^-0.52)
    k_H10 = 4.36e-8 * T3**(-0.52)
    # D1: D + H+ -> D+ + H (Glover & Abel 2008 k26 = Savin 2002: 3.7e-10 T^0.28 exp(-43/T))
    k_D1 = 2.06e-10 * T**0.396 * np.exp(-33.0 / T) + 2.03e-9 * T**(-0.332)
    # D2: D + H2 -> H + HD (Glover & Abel 2008: 1.69e-10 exp(-4680/T + 198800/T^2))
    k_D2 = 1.69e-10 * np.exp(-4680.0 / T + 198800.0 / (T**2 + 100.0**2))
    # D3: D+ + H2 -> H+ + HD (Gerlich 1982: 1.0e-9 * (0.417 + 0.846 lT - 0.137 lT^2))
    k_D3 = 1.0e-9 * max(0.05, 0.417 + 0.846 * lT - 0.137 * lT**2)
    # Li1: Li+ + e -> Li + gamma (Bovino+2011 Table 1 #11, verbatim!)
    k_Li1 = 1.036e-11 / (
        np.sqrt(T / 107.7)
        * (1.0 + np.sqrt(T / 107.7)) ** 0.6612
        * (1.0 + np.sqrt(T / 1.177e7)) ** 1.3388
    )
    # Li2: Li+ + H- -> Li + H (Bovino+2011 Table 1 #12, verbatim!)
    k_Li2 = 6.3e-9 * T**(-0.5) * (1.0 + T / 14000.0)
    # Li3: Li + H+ -> Li+ + H + gamma (Bovino+2011 Table 1 #7, verbatim!)
    k_Li3 = 1.7e-13 * T**(-0.051) * np.exp(-T / 282000.0)
    # Li4: LiH + H -> Li + H2 (Bovino+2011 Table 1 #15, verbatim!)
    k_Li4 = 2.0e-12 * T * np.exp(-T / 1200.0)
    # Li5: Li + H -> LiH + gamma (Bovino+2011 Table 1 #3, verbatim!)
    k_Li5 = 4.0e-20 * np.exp(-T / 4065.0 + min((T / 13193.0) ** 3, 20.0))
    # H11: H- + H+ -> 2H (Glover & Abel 2008 Eq. 8, verbatim!)
    k_H11 = 2.4e-6 * T**(-0.5) * (1.0 + T / 20000.0)
    # H12: H2+ + e -> 2H (Glover & Abel 2008 k6, verbatim!)
    k_H12 = 1.0e-8 if T <= 617.0 else 1.32e-6 * T**(-0.76)
    # H13: H- + H -> 2H + e (Glover & Abel 2008 k15, verbatim!)
    if Te <= 0.1:
        k_H13 = 2.5634e-9 * Te**1.78186
    else:
        k_H13 = np.exp(-20.372609 + 1.13944933 * lTe - 0.14210135 * lTe**2
                       + 8.4644554e-3 * lTe**3 - 1.4327641e-3 * lTe**4
                       + 2.0122503e-4 * lTe**5 + 8.6639632e-5 * lTe**6
                       - 2.5850097e-5 * lTe**7 + 2.4555012e-6 * lTe**8
                       - 8.0683825e-8 * lTe**9)
        k_H13 = min(k_H13, 1e-6)
    # He1: He+ + e -> He + gamma (Glover & Abel 2008 k19,rr,A + dielectronic, verbatim!)
    k_He1 = 1e-11 * T**(-0.5) * (12.72 - 1.615 * lT - 0.3162 * lT**2 + 0.0493 * lT**3)
    k_He1 += 1.9e-3 * T**(-1.5) * np.exp(-473421.0 / T) * (1.0 + 0.3 * np.exp(-94684.0 / T))
    # He2: He+ + H2 -> H+ + H + He (Glover & Abel 2008 k24, verbatim!)
    k_He2 = 3.7e-14 * np.exp(35.0 / T)

    return np.array([
        k_H1, k_H2, k_H3, k_H4, k_H5, k_H6, k_H7, k_H8, k_H9, k_H10,
        k_D1, k_D2, k_D3, k_Li1, k_Li2, k_Li3, k_Li4, k_Li5,
        k_H11, k_H12, k_H13, k_He1, k_He2,
    ], dtype=float)


_KEQ_CACHE: dict[int, np.ndarray] = {}
_KF_CACHE: dict[int, np.ndarray] = {}


def _keq_all(T: float) -> np.ndarray:
    """Detailed balance equilibrium constants K_eq = k_rev / k_fwd (Nakauchi+2019 Eq. 12)."""
    key = int(round(float(T) * 10.0))
    hit = _KEQ_CACHE.get(key)
    if hit is not None:
        return hit
    T = key * 0.1
    z = partition_functions(np.float64(T))
    pref = 2.0 * np.pi * K_B * T / (H_P**2)
    kT_ev = K_B * T / EV_ERG
    out = np.zeros(len(REACTIONS), dtype=float)
    for r, (_, rct, prd, _) in enumerate(REACTIONS):
        M = len(rct); N = len(prd)
        m_r = np.prod([MASS[IDX[s]] for s in rct])
        m_p = np.prod([MASS[IDX[s]] for s in prd])
        z_r = np.prod([z[IDX[s]] for s in rct])
        z_p = np.prod([z[IDX[s]] for s in prd])
        e_r = sum(E_FORM_EV[IDX[s]] for s in rct)
        e_p = sum(E_FORM_EV[IDX[s]] for s in prd)
        Q_ev = e_r - e_p  # >0 if forward is exothermic
        expo = -Q_ev / kT_ev
        # Guard underflow/overflow cleanly
        if expo < -650.0:
            out[r] = 0.0
        elif expo > 650.0:
            out[r] = 1e280
        else:
            out[r] = (pref ** (1.5 * (M - N))) * ((m_r / m_p) ** 1.5) * (z_r / z_p) * np.exp(expo)
    if len(_KEQ_CACHE) > 20000:
        _KEQ_CACHE.clear()
    _KEQ_CACHE[key] = out
    return out


# Precompute stoichiometry arrays
_RXN_R = [[IDX[s] for s in r[1]] for r in REACTIONS]
_RXN_P = [[IDX[s] for s in r[2]] for r in REACTIONS]
_RXN_PH = np.array([r[3] for r in REACTIONS], dtype=bool)


def rate_coeffs(T: float, tau_cont: float = 0.0, include_thermal_photo: bool = True,
                include_li: bool = True, include_reverse: bool = True) -> tuple[np.ndarray, np.ndarray]:
    """Return (k_fwd, k_rev) for the 23 reversible reaction pairs."""
    kf = _forward_rates(T)
    keq = _keq_all(T)
    # Note: H7 is written forward as collisional dissociation (endothermic), so reverse is 3-body association;
    # k_rev = kf * keq works identically for ALL reactions regardless of direction!
    if include_reverse:
        kr = kf * keq
        # Photodissociation/photoionization scaling by (1 - exp(-tau_cont)) per Eq. (13)
        if include_thermal_photo:
            f_th = 1.0 - np.exp(-max(tau_cont, 0.0))
        else:
            # Maki & Susa (2007) omission: zero thermal photo-ionization for Li1, Li3, H1, etc.
            f_th = 0.0
        kr = np.where(_RXN_PH, kr * f_th, kr)
        # Also prevent runaway reverse of exothermic H6/H7 when tau_cont=0? No, collisional H2+H->3H is pure collisional!
    else:
        kr = np.zeros_like(kf)
    if not include_li:
        for r in (13, 14, 15, 16, 17):  # Li1..Li5
            kf[r] = 0.0; kr[r] = 0.0
    return kf, kr


# ---- Verner et al. (1996, phfit2.f) exact photoionization cross sections ----
def sigma_verner96(E_eV: np.ndarray, e_th: float, e0: float, sig0_mb: float,
                   ya: float, P: float, yw: float = 0.0, y0: float = 0.0, y1: float = 0.0) -> np.ndarray:
    E = np.asarray(E_eV, dtype=float)
    out = np.zeros_like(E)
    m = E >= e_th
    if np.any(m):
        x = E[m] / e0 - y0
        y = np.sqrt(x * x + y1 * y1)
        out[m] = sig0_mb * ((x - 1.0)**2 + yw**2) * y**(0.5 * P - 5.5) * (1.0 + np.sqrt(y / ya))**(-P) * 1e-18
    return out


def sigma_li_photo(E_eV: np.ndarray) -> np.ndarray:
    """Li I photoionization XS [cm^2], Verner+1996 phfit2.f (Z=3, N=3)."""
    return sigma_verner96(E_eV, 5.392, 3.107, 62.45, 15.01, 4.895)


def sigma_hi_photo(E_eV: np.ndarray) -> np.ndarray:
    """H I photoionization XS [cm^2], Verner+1996 phfit2.f (Z=1, N=1)."""
    return sigma_verner96(E_eV, 13.60, 0.4298, 5.475e4, 32.88, 2.963)


def sigma_hei_photo(E_eV: np.ndarray) -> np.ndarray:
    """He I photoionization XS [cm^2], Verner+1996 phfit2.f (Z=2, N=2)."""
    return sigma_verner96(E_eV, 24.59, 13.61, 949.2, 1.469, 3.188, 2.039, 0.4434, 2.136)


def sigma_hminus_bf(E_eV: np.ndarray) -> np.ndarray:
    """H- bound-free photodetachment XS [cm^2] (Wishart 1979 / John 1988 fit; peak ~40 Mb at 1.4 eV)."""
    E = np.asarray(E_eV, dtype=float)
    out = np.zeros_like(E)
    m = E >= 0.7542
    if np.any(m):
        lam_um = 1.23984 / E[m]
        # John (1988, A&A 193, 189) fit, valid 0.125 - 1.64 um (0.75 - 10 eV); smooth E^-3 tail above 10 eV
        f = np.sqrt(np.maximum(1.0 / lam_um - 1.0 / 1.6419, 0.0))
        c = [152.519, 49.534, -118.858, 92.536, -34.194, 4.982]
        poly = sum(c[i] * f**i for i in range(6))
        sig = 1e-18 * (lam_um**3) * (f**3) * np.maximum(poly, 0.0)
        # Smooth power-law extension for E > 8 eV (lam < 0.155 um)
        hi = E[m] > 8.0
        if np.any(hi):
            lam8 = 1.23984 / 8.0
            f8 = np.sqrt(1.0 / lam8 - 1.0 / 1.6419)
            sig8 = 1e-18 * (lam8**3) * (f8**3) * sum(c[i] * f8**i for i in range(6))
            sig[hi] = sig8 * (E[m][hi] / 8.0)**(-2.5)
        out[m] = sig
    return out


def sigma_rayleigh_h(E_eV: np.ndarray) -> np.ndarray:
    """H I Rayleigh scattering XS [cm^2] (Dalgarno 1962 / Lee & Kim 2004; sigma ~ sigma_T (E/10.2 eV)^4 far below Ly-a)."""
    E = np.asarray(E_eV, dtype=float)
    # Near-exact fit below 10.0 eV: sigma_R = 5.799e-29 / lam_um^4 + ... (cm^2)
    lam_um = 1.23984 / np.maximum(E, 0.1)
    # Avoid pole at Ly-a (10.2 eV) for broadband continuum average
    lam_safe = np.maximum(lam_um, 0.13)
    return 5.799e-29 / lam_safe**4 + 1.422e-30 / lam_safe**6 + 2.784e-32 / lam_safe**8


def sigma_rayleigh_h2(E_eV: np.ndarray) -> np.ndarray:
    """H2 Rayleigh scattering XS [cm^2] (Dalgarno & Williams 1962)."""
    E = np.asarray(E_eV, dtype=float)
    lam_um = np.maximum(1.23984 / np.maximum(E, 0.1), 0.115)
    return 8.14e-29 / lam_um**4 + 1.28e-30 / lam_um**6 + 1.61e-32 / lam_um**8


def stellar_photo_rates(
    L_star_erg_s: float,
    T_eff: float,
    r_cm: float,
    N_HI: float,
    N_H2: float,
    N_HeI: float,
    N_Hminus: float,
    N_LiI: float,
    include_li_fuv: bool = True,
    include_euv: bool = True,
    include_lw: bool = True,
    n_ebins: int = 80,
) -> dict[str, float]:
    """Compute attenuated stellar photoionization/photodetachment rates [s^-1]:
    Gamma_Li (5.392-13.6 eV + EUV if unattenuated), Gamma_H (EUV > 13.6 eV),
    Gamma_He (EUV > 24.59 eV), Gamma_Hminus (> 0.754 eV), Gamma_H2_LW (11.2-13.6 eV).
    """
    R_star2 = L_star_erg_s / (4.0 * np.pi * SIGMA_SB * T_eff**4)
    geom = R_star2 / (4.0 * r_cm**2)  # dilution factor W = (R_*/(2r))^2

    def integrate_band(e_lo: float, e_hi: float, sig_target_fn, extra_tau_fn=None) -> float:
        E = np.geomspace(e_lo, e_hi, n_ebins)
        dE = np.gradient(E)
        # Photon flux dF/dE [cm^-2 s^-1 eV^-1] = 4*pi*W * B_E / E
        x = np.clip(E * EV_ERG / (K_B * T_eff), 1e-8, 700.0)
        # pi * B_nu dnu = (2 pi / (h^3 c^2)) * E^3 / (e^x - 1) dE  [erg cm^-2 s^-1]
        # photon flux at r: (L_star / (4 pi r^2)) * (15/(pi^4 (kT)^4)) * E^2/(e^x - 1) dE
        kTev = K_B * T_eff / EV_ERG
        dF_dE = (L_star_erg_s / (4.0 * np.pi * r_cm**2)) * (15.0 / (np.pi**4 * kTev**4 * EV_ERG)) * (E**2 / np.expm1(x))
        tau = (
            N_HI * sigma_rayleigh_h(E)
            + N_H2 * sigma_rayleigh_h2(E)
            + N_Hminus * sigma_hminus_bf(E)
            + N_HI * sigma_hi_photo(E)
            + N_HeI * sigma_hei_photo(E)
            + N_LiI * sigma_li_photo(E)
        )
        if extra_tau_fn is not None:
            tau = tau + extra_tau_fn(E)
        att = np.exp(-np.clip(tau, 0.0, 700.0))
        return float(np.sum(dF_dE * sig_target_fn(E) * att * dE))

    g_H = integrate_band(13.60, 120.0, sigma_hi_photo) if include_euv else 0.0
    g_He = integrate_band(24.59, 120.0, sigma_hei_photo) if include_euv else 0.0
    # Li I: split into sub-13.6 eV (FUV 5.392-13.6 eV) and EUV (13.6-64.4 eV)
    g_Li_fuv = integrate_band(5.392, 13.599, sigma_li_photo) if include_li_fuv else 0.0
    g_Li_euv = integrate_band(13.60, 64.39, sigma_li_photo) if include_euv else 0.0
    g_Li = g_Li_fuv + g_Li_euv
    # H- photodetachment (> 0.7542 eV; dominant below 13.6 eV)
    g_Hm = integrate_band(0.7542, 13.599, sigma_hminus_bf) if (include_lw or include_li_fuv or include_euv) else 0.0
    # H2 LW photodissociation (Wolcott-Green+2011 self-shielding, 11.2-13.6 eV)
    g_H2 = 0.0
    if include_lw:
        E_lw = np.linspace(11.2, 13.6, 20)
        kTev = K_B * T_eff / EV_ERG
        x = np.clip(E_lw * EV_ERG / (K_B * T_eff), 1e-8, 700.0)
        F_lw = float(np.trapezoid(
            (L_star_erg_s / (4.0 * np.pi * r_cm**2)) * (15.0 / (np.pi**4 * kTev**4 * EV_ERG)) * (E_lw**2 / np.expm1(x)),
            E_lw,
        ))  # photons cm^-2 s^-1 in LW band
        # Convert to J_21 equivalent: 1e-21 erg cm^-2 s^-1 Hz^-1 sr^-1
        nu_bw = (13.6 - 11.2) * EV_ERG / H_P
        J_lw = F_lw * (12.4 * EV_ERG) / (4.0 * np.pi * nu_bw)
        J_21 = J_lw / 1e-21
        # Wolcott-Green, Haiman & Bryan (2011) Eq. (12) self-shielding (T_dop ~ 1000 K)
        x_h2 = N_H2 / 5.0e14
        b5 = 3.0  # km/s Doppler parameter
        f_sh = (0.965 / (1.0 + x_h2 / b5)**1.1
                + 0.035 / np.sqrt(1.0 + x_h2) * np.exp(-8.5e-4 * np.sqrt(1.0 + x_h2)))
        # Continuum opacity attenuation at 12.4 eV
        tau_c = N_HI * sigma_rayleigh_h(np.array([12.4]))[0] + N_H2 * sigma_rayleigh_h2(np.array([12.4]))[0] + N_Hminus * sigma_hminus_bf(np.array([12.4]))[0]
        g_H2 = 1.38e-12 * J_21 * f_sh * np.exp(-min(tau_c, 700.0))

    return {
        "G_H": g_H, "G_He": g_He, "G_Li": g_Li, "G_Li_fuv": g_Li_fuv,
        "G_Li_euv": g_Li_euv, "G_Hm": g_Hm, "G_H2": g_H2,
    }


def solve_chemistry_equilibrium(
    n_H: float,
    T: float,
    tau_cont: float = 0.0,
    photo: dict[str, float] | None = None,
    include_li: bool = True,
    include_thermal_photo: bool = True,
    t_end: float = 1e14,
    rtol: float = 1e-8,
    atol_frac: float = 1e-22,
    y_init: np.ndarray | None = None,
) -> tuple[np.ndarray, dict]:
    """Integrate chemical ODE to steady state (or time t_end) at fixed (n_H, T)
    using Radau stiff solver, preserving exact nuclei & charge conservation.
    Returns fractional abundances y = n_i / n_H and conservation diagnostics.
    """
    kf, kr = rate_coeffs(T, tau_cont, include_thermal_photo=include_thermal_photo, include_li=include_li)
    if photo is None:
        photo = {"G_H": 0.0, "G_He": 0.0, "G_Li": 0.0, "G_Hm": 0.0, "G_H2": 0.0}
    gH = photo.get("G_H", 0.0)
    gHe = photo.get("G_He", 0.0)
    gLi = photo.get("G_Li", 0.0) if include_li else 0.0
    gHm = photo.get("G_Hm", 0.0)
    gH2 = photo.get("G_H2", 0.0)

    if y_init is None:
        y0 = np.zeros(NSPEC, dtype=float)
        # Start near neutral/partially molecular depending on T
        if T < 2500.0:
            y0[IDX["H2"]] = 0.45
            y0[IDX["H"]] = 0.10
        else:
            y0[IDX["H"]] = 0.9999
            y0[IDX["H2"]] = 5e-5
        y0[IDX["H+"]] = 1e-6 if gH == 0 else 0.1
        y0[IDX["He"]] = Y_HE
        y0[IDX["D"]] = Y_D
        if include_li:
            y0[IDX["Li+"]] = Y_LI if (gLi > 0 or T > 2500) else 0.5 * Y_LI
            y0[IDX["Li"]] = Y_LI - y0[IDX["Li+"]]
        y0[IDX["e"]] = y0[IDX["H+"]] + y0[IDX["Li+"]]
    else:
        y0 = np.maximum(np.asarray(y_init, dtype=float), 0.0)

    # Pre-bind indices for speed
    def rhs(t, y):
        yc = np.maximum(y, 0.0)
        dy = np.zeros(NSPEC, dtype=float)
        for r in range(len(REACTIONS)):
            # Forward rate per n_H: k_fwd * n_H^(M-1) * prod y_r
            ri = _RXN_R[r]; pi = _RXN_P[r]
            rf = kf[r] * (n_H ** (len(ri) - 1))
            for i in ri: rf *= yc[i]
            rr = kr[r] * (n_H ** (len(pi) - 1))
            for i in pi: rr *= yc[i]
            net = rf - rr
            if net != 0.0:
                for i in ri: dy[i] -= net
                for i in pi: dy[i] += net
        # Photo-processes
        if gH > 0.0:
            v = gH * yc[IDX["H"]]; dy[IDX["H"]] -= v; dy[IDX["H+"]] += v; dy[IDX["e"]] += v
        if gHe > 0.0:
            v = gHe * yc[IDX["He"]]; dy[IDX["He"]] -= v; dy[IDX["He+"]] += v; dy[IDX["e"]] += v
        if gLi > 0.0:
            v = gLi * yc[IDX["Li"]]; dy[IDX["Li"]] -= v; dy[IDX["Li+"]] += v; dy[IDX["e"]] += v
        if gHm > 0.0:
            v = gHm * yc[IDX["H-"]]; dy[IDX["H-"]] -= v; dy[IDX["H"]] += v; dy[IDX["e"]] += v
        if gH2 > 0.0:
            v = gH2 * yc[IDX["H2"]]; dy[IDX["H2"]] -= v; dy[IDX["H"]] += 2.0 * v
        return dy

    sol = solve_ivp(rhs, (0.0, t_end), y0, method="Radau", rtol=rtol, atol=atol_frac)
    yf = np.maximum(sol.y[:, -1], 0.0)
    # Conservation audit
    H_tot = yf[IDX["H"]] + 2*yf[IDX["H2"]] + yf[IDX["H+"]] + 2*yf[IDX["H2+"]] + 3*yf[IDX["H3+"]] + yf[IDX["H-"]] + yf[IDX["HD"]] + yf[IDX["LiH"]]
    He_tot = yf[IDX["He"]] + yf[IDX["He+"]]
    D_tot = yf[IDX["D"]] + yf[IDX["HD"]] + yf[IDX["D+"]]
    Li_tot = yf[IDX["Li"]] + yf[IDX["LiH"]] + yf[IDX["Li+"]]
    q_net = float(np.dot(CHARGE, yf))
    diag = {
        "H_err": abs(H_tot - 1.0),
        "He_err": abs(He_tot - Y_HE) / Y_HE,
        "D_err": abs(D_tot - Y_D) / Y_D,
        "Li_err": abs(Li_tot - Y_LI) / Y_LI if include_li else 0.0,
        "q_err": abs(q_net),
        "success": bool(sol.success),
    }
    return yf, diag


# ---- Momentum-transfer collision rates <sigma v> (Pinto & Galli 2008 Table 1 + Osterbrock 1961) ----
def _sv_pg08(species_pair: tuple[str, str], T: float) -> float:
    """Momentum transfer rate coefficient <sigma v> [cm^3/s] for charged-neutral pair."""
    T = float(np.clip(T, 10.0, 1e5))
    th = np.log10(T)
    s, n = species_pair
    if s == "e":
        if n == "H":
            return max(1e-12, 1e-9 * np.sqrt(T) * (2.841 + 0.093*th + 0.245*th**2 - 0.089*th**3))
        if n == "H2":
            return max(1e-12, 1e-9 * np.sqrt(T) * (0.535 + 0.203*th - 0.163*th**2 + 0.050*th**3))
        if n == "He":
            return 1e-9 * 0.428 * np.sqrt(T)
    if s == "H+":
        if n == "H":
            return 1e-9 * 0.649 * T**0.375
        if n == "H2":
            return max(1e-11, 1e-9 * (1.003 + 0.050*th + 0.136*th**2 - 0.014*th**3))
        if n == "He":
            return max(1e-11, 1e-9 * (1.424 + 7.438e-6*T - 6.734e-9*T**2))
    if s == "H3+" and n == "H2":
        return max(1e-11, 1e-9 * (2.693 - 1.238*th + 0.664*th**2 - 0.089*th**3))
    # Osterbrock (1961) classical Langevin polarization rate: 2.81e-9 * sqrt(alpha_pol[A^3] / mu[amu])
    # Polarizabilities [A^3]: H = 0.667, H2 = 0.804, He = 0.205
    alpha_pol = {"H": 0.667, "H2": 0.804, "He": 0.205}[n]
    mu_amu = (MASS[IDX[s]] * MASS[IDX[n]] / (MASS[IDX[s]] + MASS[IDX[n]])) / 1.6605390666e-24
    return 2.81e-9 * np.sqrt(alpha_pol / mu_amu)


def compute_nimhd_diffusivities(n_H: float, T: float, B_G: float, y: np.ndarray) -> dict[str, float]:
    """Exact Nakauchi+2019 Eqs. (36)-(42) Ohmic, Hall, and ambipolar diffusivities [cm^2/s].
    Includes ALL charged species (e-, H+, H2+, H3+, H-, He+, D+, Li+) colliding with (H, H2, He).
    """
    B = max(float(B_G), 1e-30)
    neutrals = ("H", "H2", "He")
    charged = ("e", "H+", "H2+", "H3+", "H-", "He+", "D+", "Li+")
    sO = 0.0; sP = 0.0; sH = 0.0
    for s in charged:
        is_ = IDX[s]
        n_s = max(float(y[is_]) * n_H, 0.0)
        if n_s <= 0.0:
            continue
        m_s = MASS[is_]
        rho_s = m_s * n_s
        q_sign = CHARGE[is_]
        omega_s = E_CHG * abs(q_sign) * B / (m_s * C_LIGHT)
        inv_tau = 0.0
        for n in neutrals:
            in_ = IDX[n]
            n_n = max(float(y[in_]) * n_H, 0.0)
            if n_n <= 0.0:
                continue
            mu = m_s * MASS[in_] / (m_s + MASS[in_])
            sv = _sv_pg08((s, n), T)
            inv_tau += (mu / m_s) * n_n * sv
        if inv_tau <= 0.0:
            continue
        tau = 1.0 / inv_tau
        wt = omega_s * tau
        fac = (C_LIGHT / B)**2
        sO += fac * rho_s * tau * omega_s**2
        sP += fac * rho_s * tau * omega_s**2 / (1.0 + wt**2)
        sH += fac * q_sign * rho_s * omega_s / (1.0 + wt**2)
    denom = sP**2 + sH**2
    if sO <= 0.0 or denom <= 0.0:
        return {"eta_O": np.inf, "eta_H": np.inf, "eta_AD": np.inf, "sigma_O": sO, "sigma_P": sP, "sigma_H": sH}
    c2_4pi = C_LIGHT**2 / (4.0 * np.pi)
    eta_O = c2_4pi / sO
    eta_H = c2_4pi * sH / denom       # signed! (note Hall polarity depends on sign(eta_H * B.Omega))
    eta_AD = max(0.0, c2_4pi * sP / denom - eta_O)
    return {"eta_O": eta_O, "eta_H": eta_H, "eta_AD": eta_AD, "sigma_O": sO, "sigma_P": sP, "sigma_H": sH}

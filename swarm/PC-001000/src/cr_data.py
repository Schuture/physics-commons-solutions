#!/usr/bin/env python3
"""
Data loader and nuclear/ISM microphysics module for PC-001000.
Loads:
  - CRDB v4.2 CSV snapshots in submission/PC-001000/data/
  - DRAGON2 cumulative fragmentation cross-sections (Evoli Nov 2019)
  - Total inelastic cross-sections (Letaw+1983 & Tripathi+1996/1999)
  - He-target nuclear enhancement factors (Ferrando+1988 / Evoli+2018b style)
  - Bethe-Bloch ionization energy-loss rate in neutral H+He ISM
  - Force-field solar modulation (Gleeson & Axford 1968)
  - Milky Way gas density templates (Nakanishi-like, McMillan 2017, Maller-Bullock & eROSITA CGM)
"""
import csv
import io
import math
import os
from collections import defaultdict
import numpy as np

DATA_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data")

# Physical constants (CGS)
M_P_GEV = 0.93827208816          # proton rest energy [GeV]
M_U_GEV = 0.93149410242          # atomic mass unit [GeV]
M_E_GEV = 0.51099895e-3          # electron rest energy [GeV]
M_P_G = 1.67262192369e-24        # proton mass [g]
C_CMS = 2.99792458e10            # speed of light [cm/s]
KPC_CM = 3.0856775814913673e21   # cm per kpc
MYR_S = 3.15576e13               # s per Myr (Julian)
MB_CM2 = 1.0e-27                 # cm^2 per mb
MSUN_PC2_TO_GCM2 = 1.98847e33 / (3.0856775814913673e18 ** 2)  # 2.0885e-4 g/cm^2

CMS2_TO_KPC2_MYR = MYR_S / (KPC_CM ** 2)   # 1e28 cm^2/s = 0.033146 kpc^2/Myr
KMS_TO_KPC_MYR = 1.0e5 * MYR_S / KPC_CM    # 1 km/s = 1.0227e-3 kpc/Myr

# 14-isotope network ordered strictly heaviest -> lightest (DAG order!)
# Format: (key, dragon_id, Z, A, is_primary, tau_decay_Myr, decay_daughter)
ISOTOPES = [
    ("56Fe", "26.56", 26, 56, True,  None,    None),
    ("28Si", "14.28", 14, 28, True,  None,    None),
    ("24Mg", "12.24", 12, 24, True,  None,    None),
    ("20Ne", "10.20", 10, 20, True,  None,    None),
    ("16O",  "8.16",   8, 16, True,  None,    None),
    ("15N",  "7.15",   7, 15, False, None,    None),
    ("14N",  "7.14",   7, 14, True,  None,    None),
    ("13C",  "6.13",   6, 13, False, None,    None),
    ("12C",  "6.12",   6, 12, True,  None,    None),
    ("11B",  "5.11",   5, 11, False, None,    None),
    ("10B",  "5.10",   5, 10, False, None,    None),
    ("10Be", "4.10",   4, 10, False, 1.387 / math.log(2.0), "10B"),  # t_1/2=1.387 Myr -> tau=2.001 Myr
    ("9Be",  "4.09",   4,  9, False, None,    None),
    ("7Be",  "4.07",   4,  7, False, None,    None),  # stable at relativistic CR energies (stripped)
]
ISO_IDX = {row[0]: i for i, row in enumerate(ISOTOPES)}
DRAGON_TO_KEY = {row[1]: row[0] for row in ISOTOPES}

# Relative primary source abundances (number injection at fixed rigidity power law, anchored to O=1.0)
# Standard Galactic CR source abundances (consistent with AMS-02 ratios / Evoli+2019 / Schroer 2026)
DEFAULT_SOURCE_ABUND = {
    "16O": 1.000,
    "12C": 0.800,
    "14N": 0.068,
    "20Ne": 0.105,
    "24Mg": 0.165,
    "28Si": 0.175,
    "56Fe": 0.160,
}

# Element index groupings
ELEM_KEYS = {
    "Fe": ["56Fe"],
    "Si": ["28Si"],
    "Mg": ["24Mg"],
    "Ne": ["20Ne"],
    "O":  ["16O"],
    "N":  ["14N", "15N"],
    "C":  ["12C", "13C"],
    "B":  ["10B", "11B"],
    "Be": ["7Be", "9Be", "10Be"],
}


def R_from_T(T_GeVn, Z, A):
    """Rigidity [GV] from kinetic energy per nucleon [GeV/n]."""
    T = np.asarray(T_GeVn, dtype=float)
    p_per_n = np.sqrt(T * (T + 2.0 * M_U_GEV))
    return (A / Z) * p_per_n


def T_from_R(R_GV, Z, A):
    """Kinetic energy per nucleon [GeV/n] from rigidity [GV]."""
    R = np.asarray(R_GV, dtype=float)
    p_per_n = (Z / A) * R
    return np.sqrt(p_per_n**2 + M_U_GEV**2) - M_U_GEV


def beta_gamma_from_T(T_GeVn):
    """Return (beta, gamma) from kinetic energy per nucleon [GeV/n]."""
    T = np.asarray(T_GeVn, dtype=float)
    gamma = 1.0 + T / M_U_GEV
    beta = np.sqrt(np.maximum(0.0, 1.0 - 1.0 / (gamma * gamma)))
    return beta, gamma


def sigma_inel_letaw(A, T_GeVn):
    """
    Letaw, Silberberg & Tsao (1983, ApJS 51, 271) proton-nucleus total inelastic
    cross-section [mb] for projectile mass A and kinetic energy per nucleon T [GeV/n].
    Accurate to ~5% for T >= 0.1 GeV/n; smooth low-E factor included.
    """
    T = np.maximum(np.asarray(T_GeVn, dtype=float), 1e-3)
    E_MeV = T * 1000.0
    sigma_he = 45.0 * (A ** 0.7) * (1.0 + 0.016 * math.sin(5.3 - 2.63 * math.log(A)))
    # Energy dependence (Letaw 1983 Eq. 2)
    fE = 1.0 - 0.62 * np.exp(-E_MeV / 200.0) * np.sin(10.9 * (E_MeV ** (-0.28)))
    # Slight relativistic rise above ~3 GeV/n (included in Evoli+2019 / Tripathi)
    return sigma_he * fE


def sigma_inel_tripathi(Z, A, T_GeVn):
    """
    Tripathi, Cucinotta & Wilson (1996, NIMB 117, 347)-style proton-nucleus
    absorption cross-section [mb] (with standard Bradt-Peters overlap term
    -C_E, neutron-excess isospin term +0.91*(A-2Z)/A, and asymptotic D=2.0
    matching p+12C=253.5 mb, p+16O=308.7 mb, p+56Fe=723.8 mb at 10 GeV/n).
    """
    T = np.maximum(np.asarray(T_GeVn, dtype=float), 0.01)
    E_MeV = T * 1000.0
    Ap, At = 1.0, float(A)
    Zp, Zt = 1.0, float(Z)
    r0 = 1.1
    Rp = 1.29
    Rt = 1.29 * (At ** (1.0 / 3.0))
    E_cm = E_MeV * At / (Ap + At)
    B = 1.44 * Zp * Zt / (Rp + Rt + 1.2)
    S = (Ap ** (1.0 / 3.0)) * (At ** (1.0 / 3.0)) / (Ap ** (1.0 / 3.0) + At ** (1.0 / 3.0))
    C_E = 2.0 * (1.0 - np.exp(-E_MeV / 40.0)) - 0.292 * np.exp(-E_MeV / 792.0) * np.cos(0.229 * (E_MeV ** 0.453))
    delta_E = 1.85 * S + 0.16 * S / (E_cm ** (1.0 / 3.0)) - C_E + 0.91 * (At - 2.0 * Zt) * Zp / (At * Ap)
    c_E = np.maximum(0.0, 1.0 - (B / E_cm))
    sigma = 10.0 * math.pi * (r0 ** 2) * ((Ap ** (1.0 / 3.0) + At ** (1.0 / 3.0) + delta_E) ** 2) * c_E
    return np.maximum(sigma, 10.0)


def load_dragon2_xs(path=None):
    """
    Load DRAGON2 cumulative fragmentation cross-sections (Evoli Nov 2019).
    Returns dict[(parent_key, daughter_key)] = (E_GeVn_array, xs_mb_array).
    """
    if path is None:
        path = os.path.join(DATA_DIR, "dragon2_frag_evoli2019.dat")
    raw = defaultdict(list)
    with open(path, "r") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith('"') or s.startswith("#"):
                continue
            toks = s.split()
            pk, dk = DRAGON_TO_KEY.get(toks[0]), DRAGON_TO_KEY.get(toks[1])
            if pk is None or dk is None:
                continue
            E_GeVn = float(toks[2]) / 1000.0
            xs_mb = float(toks[3])
            raw[(pk, dk)].append((E_GeVn, xs_mb))
    out = {}
    for k, vals in raw.items():
        vals.sort(key=lambda x: x[0])
        out[k] = (np.array([v[0] for v in vals]), np.array([v[1] for v in vals]))
    return out


class CrossSectionTable:
    """
    Provides total inelastic and partial cumulative fragmentation cross-sections
    on ISM (H + f_He * He, default f_He = 0.1 by number).
    Supports nuisance variations:
      - frag_scale: global multiplicative factor on partial XS (default 1.0)
      - frag_delta: power-law energy tilt (T/10)^frag_delta on partial XS (default 0.0)
      - be_scale: multiplier on all -> Be production (default 1.0)
      - be10_scale: multiplier on all -> 10Be production (default 1.0)
      - be9_scale: multiplier on all -> 9Be production (default 1.0)
      - be10_prim_vs_sec: shifts 10Be production between primary (C,O) and secondary (N,B,13C)
        channels while preserving rough total, mimicking DRAGON2 vs EPOS-LHC (Li & Taylor 2026)
      - inel_scale: multiplier on total inelastic XS (default 1.0)
      - inel_model: 'letaw' (default) or 'tripathi'
    """
    def __init__(self, f_He=0.10, inel_model="letaw"):
        self.f_He = f_He
        self.inel_model = inel_model
        self.drag = load_dragon2_xs()
        # Ferrando+1988 / Evoli+2018b approximate He/p ratio: F_He(A) ~ (A^(1/3) + 4^(1/3) - 1)^2 / (A^(1/3))^2
        # For C (12): ~1.72 -> 1 + 0.1*1.72 = 1.17 (partial), total inelastic ~ 1 + 0.1*2.05 = 1.205
        # Use standard constant enhancement for consistency with Evoli+2019 (checked in sensitivity!)
        self.he_inel_factor = 1.0 + f_He * 2.1   # 1.21
        self.he_frag_factor = 1.0 + f_He * 2.1   # 1.21 (Ferrando+1988 gives ~2.0-2.2 for CNO->Be,B)

    def sigma_inel_mb(self, iso_key, T_GeVn, inel_scale=1.0):
        _, _, Z, A, _, _, _ = ISOTOPES[ISO_IDX[iso_key]]
        if self.inel_model == "letaw":
            s_p = sigma_inel_letaw(A, T_GeVn)
        else:
            s_p = sigma_inel_tripathi(Z, A, T_GeVn)
        return s_p * self.he_inel_factor * inel_scale

    def sigma_frag_mb(self, parent_key, daughter_key, T_GeVn,
                      frag_scale=1.0, frag_delta=0.0,
                      be_scale=1.0, be10_scale=1.0, be9_scale=1.0,
                      be10_epos_shift=0.0):
        """
        Return cumulative partial XS [mb] on ISM per H atom (so multiply by n_H * v * 1e-27).
        be10_epos_shift in [0, 1] smoothly interpolates 10Be channels from DRAGON2 (0)
        toward EPOS-LHC-like (1): primaries (12C,16O)->10Be divided by 3, secondaries boosted x3
        (cf. Li & Taylor 2026 Sec. II.3.4 / IV.2).
        """
        if (parent_key, daughter_key) not in self.drag:
            return np.zeros_like(np.asarray(T_GeVn, dtype=float))
        e_tab, xs_tab = self.drag[(parent_key, daughter_key)]
        T = np.asarray(T_GeVn, dtype=float)
        xs_p = np.interp(np.log(np.clip(T, e_tab[0], e_tab[-1])), np.log(e_tab), xs_tab)
        scale = frag_scale * ((np.maximum(T, 0.05) / 10.0) ** frag_delta)
        if daughter_key in ("10Be", "9Be", "7Be"):
            scale = scale * be_scale
        if daughter_key == "10Be":
            scale = scale * be10_scale
            if be10_epos_shift != 0.0:
                if parent_key in ("12C", "16O"):
                    scale = scale * (1.0 / (1.0 + 2.0 * be10_epos_shift))
                elif parent_key in ("14N", "15N", "13C", "11B", "10B"):
                    scale = scale * (1.0 + 2.0 * be10_epos_shift)
        elif daughter_key == "9Be":
            scale = scale * be9_scale
        return xs_p * self.he_frag_factor * scale


def dedx_ion_GeVn_per_gcm2(Z, A, T_GeVn, f_He=0.10):
    """
    Bethe-Bloch ionization energy-loss rate |dT/dchi_ISM| in [GeV/n per (g/cm^2)]
    for nucleus (Z, A) at kinetic energy per nucleon T [GeV/n] in neutral H + f_He*He ISM.
    Note: chi_ISM = m_eff * int n_H dl, with m_eff = (1 + 4*f_He)*m_p.
    """
    T = np.maximum(np.asarray(T_GeVn, dtype=float), 1e-4)
    beta, gamma = beta_gamma_from_T(T)
    b2 = np.maximum(beta * beta, 1e-8)
    # Neutral ISM: <Z/A> = (1 + 2*f_He)/(1 + 4*f_He), mean excitation I ~ 19 eV (H) / 41.8 eV (He)
    Z_over_A = (1.0 + 2.0 * f_He) / (1.0 + 4.0 * f_He)
    lnI_GeV = (1.0 * math.log(19.0e-9) + 2.0 * f_He * math.log(41.8e-9)) / (1.0 + 2.0 * f_He)
    # K = 4 pi N_A r_e^2 m_e c^2 = 0.307075 MeV cm^2 / g = 3.07075e-4 GeV cm^2 / g
    K = 3.07075e-4
    w_max = 2.0 * M_E_GEV * b2 * gamma * gamma  # T_max valid for heavy nucleus
    arg = np.maximum(2.0 * M_E_GEV * b2 * gamma * gamma * w_max, 1e-30)
    # ln(sqrt(arg) / I) = 0.5*ln(arg) - lnI
    bracket = np.maximum(0.5 * np.log(arg) - lnI_GeV - b2, 0.5)
    dedE_tot = K * (Z * Z) * Z_over_A * bracket / b2   # GeV / (g/cm^2)
    return dedE_tot / float(A)                          # GeV/n / (g/cm^2)


def solar_modulate(T_lis, J_lis, Z, A, phi_MV):
    """
    Force-field approximation (Gleeson & Axford 1968):
      J_TOA(T) = T*(T + 2*m_u) / ((T + Phi)*(T + Phi + 2*m_u)) * J_LIS(T + Phi)
    where Phi = (Z/A) * (phi_MV / 1000) [GeV/n].
    Uses log-log interpolation on J_lis.
    """
    if phi_MV <= 0.0:
        return np.asarray(J_lis, dtype=float).copy()
    T = np.asarray(T_lis, dtype=float)
    Phi = (Z / A) * (phi_MV * 1e-3)
    T_shift = T + Phi
    # Log-log interp (clip safely at upper end with power-law extrapolation)
    logT = np.log(T)
    logJ = np.log(np.maximum(J_lis, 1e-300))
    logTs = np.log(T_shift)
    J_s = np.empty_like(T)
    inside = logTs <= logT[-1]
    J_s[inside] = np.exp(np.interp(logTs[inside], logT, logJ))
    if not np.all(inside):
        slope = (logJ[-1] - logJ[-2]) / (logT[-1] - logT[-2])
        J_s[~inside] = np.exp(logJ[-1] + slope * (logTs[~inside] - logT[-1]))
    factor = (T * (T + 2.0 * M_U_GEV)) / (T_shift * (T_shift + 2.0 * M_U_GEV))
    return factor * J_s


# ---------------------------------------------------------------------------
# Gas density templates n_H(R, z) [cm^-3] for 2D cylindrical giant CGM halo
# ---------------------------------------------------------------------------
def nH_mcmillan2017(R_kpc, z_kpc):
    """
    Analytical Milky Way HI + H2 gas density n_H(R, z) [cm^-3] from McMillan (2017,
    MNRAS 465, 76, Table 2 / Eq. 7), matching Li & Taylor (2026) Sec. II.3.3.
    Sigma(R) = Sigma_0 * exp(-R_m/R - R/R_d), rho(R,z) = Sigma/(4*z_d) * sech^2(z/(2*z_d)).
    """
    R = np.maximum(np.abs(np.asarray(R_kpc, dtype=float)), 1e-3)
    z = np.abs(np.asarray(z_kpc, dtype=float))
    # HI: Sigma0=53.1 Msun/pc^2, Rd=7.0 kpc, Rm=4.0 kpc, zd=0.085 kpc (use warm-HI scale height 0.15 kpc option? keep McMillan exact!)
    sig_HI = 53.1 * np.exp(-4.0 / R - R / 7.0)
    # sech^2(x) = 1 / cosh^2(x); avoid overflow for large x
    x_HI = np.minimum(z / (2.0 * 0.085), 50.0)
    rho_HI = (sig_HI / (4.0 * 0.085 * 1000.0 * 3.0856775814913673e18)) * (MSUN_PC2_TO_GCM2 / (1.0))
    # Wait: check units! sig_HI [Msun/pc^2] * MSUN_PC2_TO_GCM2 -> [g/cm^2]
    # Divide by (4 * zd_cm) -> [g/cm^3]; divide by m_p -> n_H [cm^-3]
    n_HI = (sig_HI * MSUN_PC2_TO_GCM2) / (4.0 * 0.085 * KPC_CM * M_P_G) / (np.cosh(x_HI) ** 2)
    # H2: Sigma0=2180 Msun/pc^2, Rd=1.5 kpc, Rm=12.0 kpc, zd=0.045 kpc
    sig_H2 = 2180.0 * np.exp(-12.0 / R - R / 1.5)
    x_H2 = np.minimum(z / (2.0 * 0.045), 50.0)
    n_H2 = (sig_H2 * MSUN_PC2_TO_GCM2) / (4.0 * 0.045 * KPC_CM * M_P_G) / (np.cosh(x_H2) ** 2)
    # Note: McMillan 2017 Sigma values are hydrogen-only (or total gas incl. He? Paper Table 2 states HI=1.1e10 Msun, H2=1.1e9 Msun -> H-only!)
    return n_HI + n_H2


def nH_nakanishi_like(R_kpc, z_kpc):
    """
    Compact Galactic HI + H2 gas density profile approximating Nakanishi & Sofue
    (2003/2006) — ~35% lower local/total mass than McMillan (2017) (M_HI ~ 4.5e9,
    M_H2 ~ 0.9e9 Msun), reproducing the ~30-40% B/C shift in Li & Taylor (2026) Fig. 7.
    """
    R = np.maximum(np.abs(np.asarray(R_kpc, dtype=float)), 1e-3)
    z = np.abs(np.asarray(z_kpc, dtype=float))
    # Nakanishi & Sofue (2003/2006)-like: ~35% lower local/total mass than McMillan (2017)
    sig_HI = 41.0 * np.exp(-3.5 / R - R / 5.5)
    x_HI = np.minimum(z / (2.0 * 0.12), 50.0)
    n_HI = (sig_HI * MSUN_PC2_TO_GCM2) / (4.0 * 0.12 * KPC_CM * M_P_G) / (np.cosh(x_HI) ** 2)
    sig_H2 = 1600.0 * np.exp(-12.0 / R - R / 1.4)
    x_H2 = np.minimum(z / (2.0 * 0.05), 50.0)
    n_H2 = (sig_H2 * MSUN_PC2_TO_GCM2) / (4.0 * 0.05 * KPC_CM * M_P_G) / (np.cosh(x_H2) ** 2)
    return n_HI + n_H2


def nH_cgm(R_kpc, z_kpc, mode="maller_bullock"):
    """
    Circumgalactic medium n_H(r) [cm^-3]:
      - 'none': 0
      - 'maller_bullock': Maller & Bullock (2004) hydrostatic hot CGM,
         total H mass ~ 1.0e11 Msun within r_vir = 250 kpc (Li & Taylor 2026 Sec. II.3.3).
      - 'erosita_beta': Zhang et al. (2024, arXiv:2401.17308) power-law beta-profile
         n_H(r) = n0 * (1 + (r/rc)^2)^(-3*beta/2) with 3*beta=1.2 (matches Li & Taylor Sec. IV.1).
    """
    if mode == "none":
        return np.zeros_like(np.asarray(R_kpc, dtype=float) + np.asarray(z_kpc, dtype=float))
    r = np.sqrt(np.asarray(R_kpc, dtype=float) ** 2 + np.asarray(z_kpc, dtype=float) ** 2)
    if mode == "maller_bullock":
        # Smooth cored profile r_c=10 kpc, r^(-1.2) -> normalized to 1.0e11 Msun within 250 kpc
        # Integral 4 pi r^2 n0 (r/10)^(-1.2) dr from 0 to 250 ~ 4 pi n0 * 10^1.2 * 250^1.8 / 1.8
        # Compute normalization explicitly so M_H(<250 kpc) = 1.0e11 Msun:
        # 1.0e11 Msun / m_p = 1.1888e68 H atoms; kpc^3 = 2.938e64 cm^3
        # int_0^250 4 pi r^2 (1 + (r/10)^2)^(-0.6) dr = 2.26e6 kpc^3 -> n0 = 1.79e-3 cm^-3 (at r=50 kpc -> 2.6e-4 cm^-3)
        n0 = 1.79e-3
        return n0 * (1.0 + (r / 10.0) ** 2) ** (-0.6)
    elif mode == "erosita_beta":
        # Lower hot-only X-ray CGM (~3e10 Msun within 250 kpc), 3*beta=1.2
        n0 = 5.4e-4
        return n0 * (1.0 + (r / 10.0) ** 2) ** (-0.6)
    raise ValueError(f"Unknown CGM mode: {mode}")


# ---------------------------------------------------------------------------
# CRDB v4.2 dataset loader
# ---------------------------------------------------------------------------
def load_crdb_csv(filename, subexp_filter=None, emin=None, emax=None):
    """
    Parse a CRDB v4.2 CSV export. Returns dict with numpy arrays:
      E, E_lo, E_hi, val, stat_lo, stat_hi, syst_lo, syst_hi, err_tot, phi_MV, subexp, ref, eaxis
    """
    path = os.path.join(DATA_DIR, filename)
    rows = []
    with open(path, "r") as f:
        clean = [line for line in f if line.strip() and not line.startswith("#")]
    for r in csv.reader(io.StringIO("\n".join(clean))):
        if len(r) < 23:
            continue
        se = r[4]
        if subexp_filter is not None and subexp_filter not in se:
            continue
        is_ul = int(r[22]) if r[22].strip().isdigit() else 0
        if is_ul != 0:
            continue
        E = float(r[14])
        if emin is not None and E < emin:
            continue
        if emax is not None and E > emax:
            continue
        val = float(r[17])
        stl, sth = float(r[18]), float(r[19])
        syl, syh = float(r[20]), float(r[21])
        phi = float(r[23]) if len(r) > 23 and r[23].strip() else 0.0
        rows.append((E, float(r[15]), float(r[16]), val, stl, sth, syl, syh, phi, se, r[10], r[13]))
    rows.sort(key=lambda x: x[0])
    arr = lambda idx: np.array([x[idx] for x in rows], dtype=float)
    st = 0.5 * (arr(4) + arr(5))
    sy = 0.5 * (arr(6) + arr(7))
    return {
        "E": arr(0),
        "E_lo": arr(1),
        "E_hi": arr(2),
        "val": arr(3),
        "stat": st,
        "syst": sy,
        "err_tot": np.sqrt(st**2 + sy**2),
        "phi_MV": arr(8),
        "subexp": [x[9] for x in rows],
        "ref": [x[10] for x in rows],
        "eaxis": [x[11] for x in rows],
    }


def load_benchmark_datasets():
    """
    Load the CRDB v4.2 benchmark suite:
      - AMS-02 (2011/05-2018/05, Phys. Rep. 894, 1, phi=636.6 MV):
          Non-redundant primary spanning tree: Be/C, B/O, C/O, N/O (R in GV)
          Additional/alternative ratios: B/C, Be/O (R in GV)
      - AMS-02 (2011/05-2016/05, PRL 120, 021101, phi=678.6 MV): Be/B (R in GV)
      - Published 10Be/9Be (EKN in GeV/n): ALL 17 points from CRDB v4.2 (ACE, PAMELA, ISOMAX, ISEE3, Ulysses, IMP, balloons)
        Note: AMS-02 10Be/9Be is NOT yet published in peer-reviewed form / CRDB v4.2!
      - DAMPE B/C (2022SciBu, EKN 12.5-4160 GeV/n) for high-energy cross-check
      - Voyager 1-HET-Aend B/C (2016ApJ, EKN 0.024-0.085 GeV/n, phi=0 interstellar!) for low-energy cross-check
    """
    return {
        "AMS_BC": load_crdb_csv("crdb_AMS02_BC_R.csv", subexp_filter="2011/05-2018/05"),
        "AMS_BeC": load_crdb_csv("crdb_AMS02_BeC_R.csv", subexp_filter="2011/05-2018/05"),
        "AMS_BO": load_crdb_csv("crdb_AMS02_BO_R.csv", subexp_filter="2011/05-2018/05"),
        "AMS_BeO": load_crdb_csv("crdb_AMS02_BeO_R.csv", subexp_filter="2011/05-2018/05"),
        "AMS_CO": load_crdb_csv("crdb_AMS02_CO_R.csv", subexp_filter="2011/05-2018/05"),
        "AMS_NO": load_crdb_csv("crdb_AMS02_NO_R.csv", subexp_filter="2011/05-2018/05"),
        "AMS_BeB": load_crdb_csv("crdb_AMS02_BeB_R.csv", subexp_filter="2011/05-2016/05"),
        "ALL_10Be9Be": load_crdb_csv("crdb_ALL_10Be9Be_EKN.csv"),
        "DAMPE_BC": load_crdb_csv("crdb_DAMPE_BC_EKN.csv"),
        "VOY1_BC": load_crdb_csv("crdb_Voyager_BC_EKN.csv", subexp_filter="Voyager1-HET-Aend"),
        "CALET_BC": load_crdb_csv("crdb_Voyager_BC_EKN.csv", subexp_filter="CALET"),
    }


def load_ams02_element_fluxes():
    """Load AMS-02 (2011/05-2018/05) single-element fluxes for cross-ratio stat covariance checks."""
    return {
        el: load_crdb_csv(f"crdb_AMS02_{el}_R.csv", subexp_filter="2011/05-2018/05")
        for el in ("Be", "B", "C", "O")
    }


def gas_masses_Msun():
    """Sanity-check integrated disk and CGM hydrogen masses [Msun]."""
    R = np.linspace(0.05, 40.0, 400)
    z = np.linspace(0.0, 2.0, 100)
    RR, ZZ = np.meshgrid(R, z, indexing="ij")
    dR, dz = R[1] - R[0], z[1] - z[0]
    vol = 4.0 * math.pi * RR * dR * dz * (KPC_CM ** 3)  # factor 2 for +-z
    msun_H = M_P_G / 1.98847e33
    m_mc = float(np.sum(nH_mcmillan2017(RR, ZZ) * vol) * msun_H)
    m_nk = float(np.sum(nH_nakanishi_like(RR, ZZ) * vol) * msun_H)
    r_sph = np.linspace(0.1, 250.0, 500)
    dr = r_sph[1] - r_sph[0]
    m_cgm_mb = float(np.sum(nH_cgm(r_sph, 0.0, "maller_bullock") * 4.0 * math.pi * r_sph**2 * dr * (KPC_CM**3)) * msun_H)
    m_cgm_er = float(np.sum(nH_cgm(r_sph, 0.0, "erosita_beta") * 4.0 * math.pi * r_sph**2 * dr * (KPC_CM**3)) * msun_H)
    # Local surface density at R_sun = 8.2 kpc [Msun/pc^2] (H-only)
    z_loc = np.linspace(0.0, 2.0, 400)
    dz_loc = z_loc[1] - z_loc[0]
    sig_mc = float(2.0 * np.sum(nH_mcmillan2017(8.2, z_loc)) * dz_loc * KPC_CM * M_P_G / MSUN_PC2_TO_GCM2)
    sig_nk = float(2.0 * np.sum(nH_nakanishi_like(8.2, z_loc)) * dz_loc * KPC_CM * M_P_G / MSUN_PC2_TO_GCM2)
    return {
        "M_disk_H_mcmillan_Msun": m_mc,
        "M_disk_H_nakanishi_Msun": m_nk,
        "Sigma_H_8p2kpc_mcmillan_Msun_pc2": sig_mc,
        "Sigma_H_8p2kpc_nakanishi_Msun_pc2": sig_nk,
        "M_CGM_H_maller_bullock_250kpc_Msun": m_cgm_mb,
        "M_CGM_H_erosita_beta_250kpc_Msun": m_cgm_er,
    }


if __name__ == "__main__":
    import json
    ds = load_benchmark_datasets()
    print("Loaded datasets:")
    for k, v in ds.items():
        print(f"  {k:12s}: n={len(v['E']):3d}, E=[{v['E'][0]:.3g}, {v['E'][-1]:.3g}], phi={np.unique(v['phi_MV'])[:3]}")
    print("\nGas template check:")
    print(json.dumps(gas_masses_Msun(), indent=2))
    xs = CrossSectionTable()
    for iso in ["12C", "16O", "10B", "11B", "9Be", "10Be"]:
        print(f"  sigma_inel({iso}) @ 10 GeV/n (ISM): {xs.sigma_inel_mb(iso, 10.0):.1f} mb")

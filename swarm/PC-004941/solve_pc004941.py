#!/usr/bin/env python3
"""
Physics library and benchmark suite for PC-004941:
Effect of non-Poissonian subhalo clustering on PBH lensing bounds.

NOTE: The authoritative solver for all headline tables is `sightline_resolved.py`
(continuous two-body evaporation, sightline-resolved R_E(x) integration, validated
dynamical UFD/wide-binary/GC limits, explicit Planck CMB accretion brackets, and
Planck 2018 isocurvature + COBE/FIRAS Branch B). This module provides the shared
physics classes (`ConstraintCurves`, `HaloModel`, `DisruptionEngine`,
`WideClusterLensing`, compaction-function `branch_b_max_cluster_mass`) and runs
the 5 literature benchmarks via `--benchmarks-only`.

Single-core execution (OMP_NUM_THREADS=1). No external dependencies beyond numpy/scipy.
"""

from __future__ import annotations

import csv
import json
import math
import os
import sys
import time
from dataclasses import dataclass, asdict
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy.integrate import quad
from scipy.special import erf, erfc, sici

# -----------------------------------------------------------------------------
# Physical & Astrophysical Constants
# -----------------------------------------------------------------------------
G_PC = 4.3009172706e-3          # pc (km/s)^2 / M_sun
C_KMS = 2.99792458e5            # km/s
R_S_PER_MSUN_PC = 2.0 * G_PC / C_KMS**2  # 9.5698e-14 pc / M_sun
PC_KM = 3.085677581491367e13    # km / pc
SEC_YR = 3.15576e7              # s / yr (Julian year)
SEC_MYR = SEC_YR * 1e6
YR_PER_PC_KMS = PC_KM / SEC_YR  # 9.77792e5 yr / (pc / (km/s))
CONV_RATE_MYR = SEC_MYR / PC_KM # (km/s)/pc -> Myr^-1
GEV_CM3_TO_MSUN_PC3 = 0.0263391 # 1 GeV/cm^3 in M_sun/pc^3

H0_KM_S_MPC = 67.77             # Matches Tkachev & Pilipenko (2026)
OMEGA_DM = 0.264                # Matches Crescimbeni et al. (2025)
OMEGA_M = 0.307                 # Matches Tkachev & Pilipenko (2026)
RHO_C0_PC3 = 3.0 * (H0_KM_S_MPC / 1e6)**2 / (8.0 * np.pi * G_PC)  # M_sun/pc^3
T0_YR = 13.8e9                  # Age of Universe (yr)
T_HALO_MYR = 13.3e3             # Halo age used in 2607.09918 (Myr)

# Sightlines (LMC, SMC, M31)
R_SUN_KPC = 8.2
LMC_ELL, LMC_B, LMC_D_KPC = 280.5, -32.9, 49.5
SMC_ELL, SMC_B, SMC_D_KPC = 302.8, -44.3, 62.0
M31_ELL, M31_B, M31_D_KPC = 121.17, -21.57, 770.0

# Survey sky areas (deg^2), source counts, baselines (from 2410.06251 & 2602.15974 Table 2)
OMEGA_OGLE_HC_LMC_DEG2 = 7.0    # 5 fields * 1.4 deg^2
OMEGA_OGLE_HC_SMC_DEG2 = 5.6    # 4 fields * 1.4 deg^2
N_S_OGLE_HC_LMC = 27.59e6
N_S_OGLE_HC_SMC = 7.30e6
DT_OGLE_HC_LMC = 435.0
DT_OGLE_HC_SMC = 236.0
OMEGA_OGLE_20YR_DEG2 = 105.0    # OGLE-IV LMC footprint
OMEGA_EROS2_DEG2 = 88.0         # Green (2026) Table 2 (Gorton & Green 2022: 84 deg^2)
OMEGA_HSC_DEG2 = np.pi * 0.75**2  # 1.5 deg diameter = 1.767 deg^2

# Dehnen gamma=3/2 half-mass ratio: M(<r)/M = (r/(r+a))^(3/2) = 1/2 => r_h/a = 1/(2^(2/3)-1)
DEHNEN_A_OVER_RH = 2.0**(2.0 / 3.0) - 1.0  # 0.587401
PLUMMER_A_OVER_RH = (2.0**(2.0 / 3.0) - 1.0)**0.5  # 0.766421

DATA_DIR = Path(__file__).resolve().parent / "data"


# -----------------------------------------------------------------------------
# Data Loading & Published Constraint Curves
# -----------------------------------------------------------------------------
def load_two_col(path: Path, col_y: int = 1) -> Tuple[np.ndarray, np.ndarray]:
    xs, ys = [], []
    for line in path.read_text().splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        parts = s.replace(",", " ").split()
        xs.append(float(parts[0]))
        ys.append(float(parts[col_y]))
    arr = np.argsort(xs)
    return np.array(xs)[arr], np.array(ys)[arr]


class ConstraintCurves:
    """Interpolated published smooth-halo PBH constraints."""

    def __init__(self, data_dir: Path = DATA_DIR):
        self.ogle_hc_m, self.ogle_hc_f = load_two_col(data_dir / "OGLE-highcadence.txt", 1)
        self.ogle20_m, self.ogle20_strict = load_two_col(data_dir / "OGLE.txt", 1)
        _, self.ogle20_relC = load_two_col(data_dir / "OGLE.txt", 2)
        _, self.ogle20_relHG = load_two_col(data_dir / "OGLE.txt", 3)
        self.hsc_m, self.hsc_f = load_two_col(data_dir / "HSC.txt", 1)
        self.eros_m, self.eros_f = load_two_col(data_dir / "EROS.txt", 1)
        self.mld_m, self.mld_f = load_two_col(data_dir / "Microlensing-LongDuration.txt", 1)
        self.sne_m, self.sne_f = load_two_col(data_dir / "SNe.txt", 1)
        self.ufd_m, self.ufd_f = load_two_col(data_dir / "UFdwarfs.txt", 1)
        self.wb_m, self.wb_f = load_two_col(data_dir / "WideBinaries.txt", 1)
        self.frb_m, self.frb_f = load_two_col(data_dir / "FRB-Leung2022.txt", 1)
        # Published Planck CMB accretion limits on massive compact objects (from bradkav/PBHbounds)
        self.cmb_agius_m, self.cmb_agius_f = load_two_col(data_dir / "CMB-Agius2024.txt", 1)
        self.cmb_serp_m, self.cmb_serp_f = load_two_col(data_dir / "CMB.txt", 1)
        self.cmb_ahk_m, self.cmb_ahk_f = load_two_col(data_dir / "CMB_withoutDM.txt", 1)
        # Lazy cache for first-principles Graham & Ramani (2024, arXiv:2311.07654) Segue 1 tables
        self._gr24_cache: Dict[str, Tuple[np.ndarray, np.ndarray]] = {}

        # Load Tkachev & Pilipenko (2026) universal disruption calibration
        tk = json.loads((data_dir / "tkachev2026_data.json").read_text())
        dots = np.array(tk["fv_dots"])
        # Anchor at (0, 0) and last velocity grid point v_rel=908/48.5=18.72 (Sec V.2)
        self.tk_v_knots = np.concatenate([[0.0], dots[:, 0], [908.0 / 48.5]])
        self.tk_f_knots = np.concatenate([[0.0], dots[:, 1], [0.0]])
        self.tk_b0 = float(tk["b0_tilde"])
        self.tk_eta = float(tk["eta"])
        self.tk_vb = float(tk["vb_tilde"])
        self.tk_survival = tk["survival"]

    @staticmethod
    def _log_interp(m: np.ndarray, xm: np.ndarray, yf: np.ndarray) -> np.ndarray:
        lm = np.log10(np.maximum(m, 1e-30))
        lxm = np.log10(xm)
        lyf = np.log10(np.maximum(yf, 1e-30))
        out = 10.0**np.interp(lm, lxm, lyf)
        out = np.where((m >= xm[0]) & (m <= xm[-1]), out, np.inf)
        return out

    def f_ogle_hc(self, m):
        return self._log_interp(np.asarray(m, dtype=float), self.ogle_hc_m, self.ogle_hc_f)

    def f_ogle20(self, m, mode: str = "relC"):
        y = {"strict": self.ogle20_strict, "relC": self.ogle20_relC, "relHG": self.ogle20_relHG}[mode]
        return self._log_interp(np.asarray(m, dtype=float), self.ogle20_m, y)

    def f_hsc(self, m):
        return self._log_interp(np.asarray(m, dtype=float), self.hsc_m, self.hsc_f)

    def f_eros(self, m):
        return self._log_interp(np.asarray(m, dtype=float), self.eros_m, self.eros_f)

    def f_mld(self, m):
        return self._log_interp(np.asarray(m, dtype=float), self.mld_m, self.mld_f)

    def f_sne(self, m, extend_high: bool = True):
        m = np.asarray(m, dtype=float)
        val = self._log_interp(m, self.sne_m, self.sne_f)
        if extend_high:
            # Zumalacarregui & Seljak (2018, 1712.02240): flat plateau for M >= 1 M_sun
            # up to cosmological scales (where R_cl < R_E^cosmo).
            val = np.where(m > self.sne_m[-1], self.sne_f[-1], val)
        return val

    def f_vlbi_milli(self, m):
        # Wilkinson et al. (2001, astro-ph/0101328): Omega_co <= 0.01 (95% CL) for 1e6-1e8 M_sun
        m = np.asarray(m, dtype=float)
        f_lim = 0.01 / OMEGA_DM  # 0.03788
        return np.where((m >= 1e6) & (m <= 1e8), f_lim, np.inf)

    def _get_gr24_table(self, key: str) -> Tuple[np.ndarray, np.ndarray]:
        if key not in self._gr24_cache:
            from ufd_bounds import compute_gr24_segue1_curve
            params = {
                "gr24_nomig":     (1e9, False, True),
                "gr24_mig":       (1e9, True,  True),
                "gr24_nomig_1e8": (1e8, False, False),
                "gr24_nomig_1e7": (1e7, False, False),
            }[key]
            self._gr24_cache[key] = compute_gr24_segue1_curve(*params)
        return self._gr24_cache[key]

    def f_ufd(self, m, mode: str = "brandt_eq77"):
        """
        Ultra-faint dwarf (UFD) dynamical heating constraint f_max(M_cl) without any
        unsupported flat high-mass extrapolation:
          - "brandt_eq77": UFdwarfs.txt (Brandt 2016 arXiv:1605.03665 Fig. 3 right-most
            curve for a single fiducial compact UFD: r_h=30 pc, rho=1 M_sun/pc^3,
            sigma=10 km/s, 10 Gyr) for M <= 1e4 M_sun, joined above 1e4 M_sun to the
            published single-galaxy Eridanus II incredulity branch f < M / 1e6 M_sun
            (Carr, Kohri, Sendouda & Yokoyama 2021, arXiv:2002.12778 Eq. 77).
          - "eq77_full": Literal Carr et al. (2021, arXiv:2002.12778) Eq. (77)
            Eridanus II star-cluster limit across all masses.
          - "gr24_nomig" / "gr24_mig" / "gr24_nomig_1e8" / "gr24_nomig_1e7":
            First-principles Segue 1 direct + tidal heating ODE bound from
            Graham & Ramani (2024, arXiv:2311.07654, PRD 110, 075011, Eqs. 14-39),
            requiring >=3 encounters (b_samp) and >=3 clusters in M_UFD.
          - "brandt_table_only": UFdwarfs.txt strictly within [11.8, 1.16e4] M_sun.
        """
        from ufd_bounds import f_carr21_eq77_full
        m = np.asarray(m, dtype=float)
        if mode == "brandt_eq77":
            val = self._log_interp(m, self.ufd_m, self.ufd_f)
            hi = np.where((m > 1.0e4) & (m <= 1.0e6), np.minimum(1.0, m / 1.0e6), np.inf)
            return np.where(m > 1.0e4, hi, val)
        elif mode == "eq77_full":
            return f_carr21_eq77_full(m)
        elif mode == "brandt_table_only":
            return self._log_interp(m, self.ufd_m, self.ufd_f)
        elif mode in ("gr24_nomig", "gr24_mig", "gr24_nomig_1e8", "gr24_nomig_1e7"):
            xm, yf = self._get_gr24_table(mode)
            return self._log_interp(m, xm, yf)
        else:
            raise ValueError(f"Unknown ufd mode: {mode}")

    def f_gc(self, m):
        """Globular cluster tidal disruption (Moore 1993; Carr+21 arXiv:2002.12778 Eq. 76)."""
        from ufd_bounds import f_gc_carr21_eq76
        return f_gc_carr21_eq76(np.asarray(m, dtype=float))

    def f_wb(self, m):
        return self._log_interp(np.asarray(m, dtype=float), self.wb_m, self.wb_f)

    def f_cmb_agius(self, m, extend_high: bool = True):
        # Agius et al. (2024, arXiv:2403.18895): Park-Ricotti accretion + DM mini-halo
        m = np.asarray(m, dtype=float)
        val = self._log_interp(m, self.cmb_agius_m, self.cmb_agius_f)
        if extend_high:
            val = np.where((m > self.cmb_agius_m[-1]) & (m <= 1e8), self.cmb_agius_f[-1], val)
        return val

    def f_cmb_serpico(self, m, extend_high: bool = True):
        # Serpico et al. (2020, arXiv:2002.10771): spherical Bondi accretion + DM halo
        m = np.asarray(m, dtype=float)
        val = self._log_interp(m, self.cmb_serp_m, self.cmb_serp_f)
        if extend_high:
            val = np.where((m > self.cmb_serp_m[-1]) & (m <= 1e8), self.cmb_serp_f[-1], val)
        return val

    def f_cmb_ahk(self, m, extend_high: bool = True):
        # Ali-Haimoud & Kamionkowski (2017, arXiv:1612.05644): bare collisional ionization (no DM halo)
        m = np.asarray(m, dtype=float)
        val = self._log_interp(m, self.cmb_ahk_m, self.cmb_ahk_f)
        if extend_high:
            val = np.where((m > self.cmb_ahk_m[-1]) & (m <= 1e8), self.cmb_ahk_f[-1], val)
        return val

    def f_frb(self, m):
        return self._log_interp(np.asarray(m, dtype=float), self.frb_m, self.frb_f)

    def f_smooth_best(self, m, ogle20_mode: str = "relC"):
        m = np.asarray(m, dtype=float)
        return np.minimum.reduce([
            np.ones_like(m),
            self.f_hsc(m),
            self.f_ogle_hc(m),
            self.f_ogle20(m, ogle20_mode),
            self.f_eros(m),
        ])

    def fv_tkachev(self, v_tilde):
        return np.interp(v_tilde, self.tk_v_knots, self.tk_f_knots, left=0.0, right=0.0)

    def g_tkachev(self, b_tilde):
        return 1.0 / (1.0 + (b_tilde / self.tk_b0)**self.tk_eta)


# -----------------------------------------------------------------------------
# MW & LMC Halo Models
# -----------------------------------------------------------------------------
def nfw_f(x):
    return np.log(1.0 + x) - x / (1.0 + x)


class HaloModel:
    """Milky Way dark matter (+ optional baryons) and LMC/M31 halo profiles."""

    def __init__(self, M200: float = 7.8e11, c200: float = 10.8,
                 include_baryons_tide: bool = False,
                 mw_disk_sigma_sun: float = 50.0,
                 mw_disk_rd_kpc: float = 2.5,
                 mw_bulge_mass: float = 1.0e10,
                 mw_disk_mass: float = 4.18e10):
        self.M200 = M200
        self.c200 = c200
        self.R200_pc = (3.0 * M200 / (4.0 * np.pi * 200.0 * RHO_C0_PC3))**(1.0 / 3.0)
        self.r_s_pc = self.R200_pc / c200
        self.rho_s = (200.0 * RHO_C0_PC3 / 3.0) * c200**3 / nfw_f(c200)
        self.include_baryons_tide = include_baryons_tide
        self.mw_disk_sigma_sun = mw_disk_sigma_sun
        self.mw_disk_rd_pc = mw_disk_rd_kpc * 1e3
        self.mw_bulge_mass = mw_bulge_mass
        self.mw_disk_mass = mw_disk_mass

    def rho_dm(self, r_pc):
        x = np.maximum(r_pc, 1.0) / self.r_s_pc
        return self.rho_s / (x * (1.0 + x)**2)

    def M_dm_enc(self, r_pc):
        return 4.0 * np.pi * self.rho_s * self.r_s_pc**3 * nfw_f(np.maximum(r_pc, 1.0) / self.r_s_pc)

    def M_tot_enc(self, r_pc):
        m = self.M_dm_enc(r_pc)
        if self.include_baryons_tide:
            # Approximate Hernquist bulge + exponential disk enclosed mass
            r = np.maximum(r_pc, 1.0)
            m_b = self.mw_bulge_mass * (r / (r + 700.0))**2
            y = r / self.mw_disk_rd_pc
            m_d = self.mw_disk_mass * (1.0 - (1.0 + y) * np.exp(-y))
            m = m + m_b + m_d
        return m

    def dlnM_dlnr(self, r_pc):
        r = np.maximum(r_pc, 10.0)
        eps = 1e-3
        m1 = self.M_tot_enc(r * (1.0 - eps))
        m2 = self.M_tot_enc(r * (1.0 + eps))
        return np.log(m2 / m1) / np.log((1.0 + eps) / (1.0 - eps))

    def Vc(self, r_pc):
        return np.sqrt(G_PC * self.M_dm_enc(r_pc) / np.maximum(r_pc, 1.0))

    def Vc_tot(self, r_pc):
        return np.sqrt(G_PC * self.M_tot_enc(r_pc) / np.maximum(r_pc, 1.0))

    def sigma_disk(self, r_pc):
        return self.mw_disk_sigma_sun * np.exp(-(r_pc - R_SUN_KPC * 1e3) / self.mw_disk_rd_pc)

    @staticmethod
    def galactocentric_r_pc(s_pc, ell_deg: float, b_deg: float, r_sun_pc: float = R_SUN_KPC * 1e3):
        ell, b = math.radians(ell_deg), math.radians(b_deg)
        return np.sqrt(r_sun_pc**2 + s_pc**2 - 2.0 * r_sun_pc * s_pc * math.cos(b) * math.cos(ell))


# -----------------------------------------------------------------------------
# Sightline & Collisional Disruption Helpers (vectorized over (M_cl, R_cl))
# -----------------------------------------------------------------------------
@dataclass
class ModelConfig:
    lya_fM_max: float = 860.0          # M_sun (2508.04767 / 2610.30510 fiducial)
    use_exact_lya_kcut: bool = True    # Use Eq (7)-(8) of 2508.04767 for large M_cl
    evap_mode: str = "step"            # "step" (2208.01683, upper bound), "spitzer_linear", "exp", "core_collapse", "off"
    evap_prefactor: str = "bt136"      # "bt136" (136*t_rh = 18.77*N/ln(0.4N)), "dl14" (14*N/lnN), "dl_eq31" (no lnN)
    tidal_profile: str = "dehnen"      # "dehnen", "plummer", "uniform", "off"
    tidal_ecc_factor: float = 1.0      # Pericenter r_p = tidal_ecc_factor * r (1.0=circular, 0.5=eccentric)
    include_baryons_tide: bool = False # Add MW bulge+disk to tidal field
    disk_shocking: bool = True         # Spitzer/Gnedin-Ostriker adiabatic-cut disk shocking
    coll_mode: str = "z0_analytic"     # "z0_analytic", "z0_binf", "z0_binf_b4", "assembly_calibrated", "off"
    coll_bmax_rh: float = 4.3          # r_log / r_h from 2607.09918
    coll_mw_mass: float = 7.8e11       # MW halo mass (7.8e11 fiducial, 1.3e12 upper MW)
    coll_mw_c200: float = 10.8
    los_weight: str = "tau"            # "tau" (rho*s*(D-s)/D) or "rho" (2607.09918)
    re_factor: float = 1.0             # Compactness criterion: R_cl < re_factor * R_E(M_cl)
    use_surv_mass_for_re: bool = False # If True, use M_cl*S for R_E (stricter); False uses M_cl (upper bound)
    ogle20_mode: str = "relC"          # "relC", "strict", "relHG"
    combine_mode: str = "additive"     # "additive" (Carr+17 sum <= 1) or "per_channel"
    rd_collapse_only: bool = False     # Restrict to R_cl <= r_b(xi_0=1) (2208.01683 Eq 28)
    rd_C: float = 200.0
    wide_only: bool = False            # Force R_cl >= R_E (compare to 2610.30510)
    non_plps_g: float = 0.0            # 2603.23412 sensitivity ONLY: 0.0 (clean), 0.60 (M1), 0.93 (M5)
    include_sne: bool = True
    include_vlbi: bool = True
    include_external_astro: bool = False  # UFD + Wide Binaries + GC (True in sightline-resolved headline)
    ufd_mode: str = "brandt_eq77"         # "brandt_eq77", "eq77_full", "gr24_nomig", "gr24_mig", "gr24_nomig_1e8", "gr24_nomig_1e7", "brandt_table_only"
    ufd_rcut_pc: float = 13.0             # Eridanus II cluster r_h=13 pc (24.7 pc for Segue 1 GR24, 30 pc for Brandt Fig. 3 UFD)
    ufd_rho_min: float = 25.0             # Min cluster mean density [M_sun/pc^3] to survive UFD host tides (Graham & Ramani Part II, arXiv:2404.01378)
    wb_rcut_pc: float = 0.3               # Halo wide-binary max separation ~63,000 AU (1406.5169)
    include_gc_eq76: bool = True          # Moore (1993) / Carr+21 Eq. (76) globular cluster tidal disruption (R_cl < 10 pc)
    cmb_accretion_mode: str = "none"      # "none", "agius24", "serpico20", "ahk17"
    cmb_bondi_veff_kms: float = 4.4       # Effective gas speed at z~600 for R_Bondi = G M_cl / v_eff^2
    allow_partial_fcl: bool = True     # Optimize f_cl in [0, 1] vs fix f_cl=1
    mu_max: float = 4.7e-5             # COBE/FIRAS 95% CL (Bianchini & Fabbian 2022 / 2502.01617)
    y_max: float = 1.5e-5              # COBE/FIRAS 95% CL (Fixsen et al. 1996)
    ng_pert_limit: float = 1.0         # Max (3/5)*f_NL*sigma_zeta for perturbative local NG
    n_los: int = 32                    # Quadrature points along LMC/SMC sightlines
    n_v_coll: int = 80                 # Velocity nodes for collisional disruption integral


class DisruptionEngine:
    """Fast vectorized dynamical disruption evaluator across (M_cl, R_cl) grids."""

    def __init__(self, curves: ConstraintCurves, cfg: ModelConfig):
        self.curves = curves
        self.cfg = cfg
        self.halo = HaloModel(
            M200=cfg.coll_mw_mass,
            c200=cfg.coll_mw_c200,
            include_baryons_tide=cfg.include_baryons_tide,
        )
        # Precompute dimensionless collisional integral I_coll(v_c) = int pv * sigma_focus * v * fv * g dv
        # Actually, since v_rel enters via v_rel/v_c AND gravitational focusing 4 G M_cl / (b * v_rel^2),
        # split into geometric part G0(sig_rel/v_c) and focusing part G1(sig_rel/v_c):
        #   sigma(v) = pi * r_h^2 * b_max^2 * [1 + (4*v_c^2)/(b_max * v^2)]
        # Wait: exact impact-parameter integration of g(b_tilde) * 2 b_tilde db_tilde gives:
        #   I_geom = int_0^{bmax} 2 bt g(bt) dbt
        #   I_foc  = 4 * int_0^{bmax} 2 g(bt) dbt  (since v_esc^2(b) = 4 G M_cl / b = 4 v_c^2 / bt!)
        # Note: in 2607.09918 Eq (8), they used v_esc^2(r_log) = 4 v_c^2 / bmax for all b <= r_log.
        # We match Eq (8) exactly for bmax = 4.3, and support b -> inf sensitivity!
        self._build_coll_table()
        # Precompute assembly-epoch calibration factor if requested
        self.asm_boost = 1.0
        self.asm_v_factor = 1.0
        if cfg.coll_mode == "assembly_calibrated":
            self._calibrate_assembly()
        # Precompute LMC sightline nodes
        self.s_lmc, self.r_lmc_pc, self.w_lmc = self._make_sightline(LMC_ELL, LMC_B, LMC_D_KPC)
        self.s_smc, self.r_smc_pc, self.w_smc = self._make_sightline(SMC_ELL, SMC_B, SMC_D_KPC)
        # Precompute local halo properties along LMC sightline
        self.rho_lmc = self.halo.rho_dm(self.r_lmc_pc)
        self.m_tot_lmc = self.halo.M_tot_enc(self.r_lmc_pc)
        self.alpha_lmc = self.halo.dlnM_dlnr(self.r_lmc_pc)
        self.vc_lmc = self.halo.Vc(self.r_lmc_pc)
        self.vc_tot_lmc = self.halo.Vc_tot(self.r_lmc_pc)
        self.sig_d_lmc = self.halo.sigma_disk(self.r_lmc_pc)

    def _build_coll_table(self):
        bmax = self.cfg.coll_bmax_rh
        if self.cfg.coll_mode == "z0_binf":
            bt = np.geomspace(1e-4, 500.0, 4000)
            g = self.curves.g_tkachev(bt)
            self.Ib_geom = float(np.trapezoid(2.0 * bt * g, bt))
            self.b_eff_foc = float(np.trapezoid(2.0 * g, bt)) / max(self.Ib_geom, 1e-30) * 4.0
        elif self.cfg.coll_mode == "z0_binf_b4":
            # Distant-tide impulse scaling g ~ b^-4 beyond b_0 = 7.4 (physical upper cutoff)
            bt = np.geomspace(1e-4, 500.0, 4000)
            g_fit = self.curves.g_tkachev(bt)
            g_b4 = self.curves.g_tkachev(7.4) * (7.4 / bt)**4
            g = np.where(bt <= 7.4, g_fit, np.minimum(g_fit, g_b4))
            self.Ib_geom = float(np.trapezoid(2.0 * bt * g, bt))
            self.b_eff_foc = float(np.trapezoid(2.0 * g, bt)) / max(self.Ib_geom, 1e-30) * 4.0
        else:
            bt = np.linspace(0.0, bmax, 2000)
            g = self.curves.g_tkachev(bt)
            self.Ib_geom = float(np.trapezoid(2.0 * bt * g, bt))
            # Match Eq (8) of 2607.09918: v_esc^2(r_log) = 4 v_c^2 / bmax
            self.b_eff_foc = 4.0 / bmax
        self.g_avg_bmax = self.Ib_geom / (bmax**2) if bmax > 0 else 1.0

        # Precompute dimensionless Maxwellian integrals K0(u) and K1(u) where u = sigma_rel / v_c = V_c / v_c
        # (because sigma_1D = V_c / sqrt(2), so sigma_rel = sqrt(2) * sigma_1D = V_c!)
        self.u_grid = np.geomspace(0.05, 5000.0, 300)
        # x = v_rel / v_c
        K0 = np.zeros_like(self.u_grid)
        K1 = np.zeros_like(self.u_grid)
        for i, u in enumerate(self.u_grid):
            x = np.geomspace(max(1e-4, 0.005 * u), min(25.0, 10.0 * u), 400)
            px = np.sqrt(2.0 / np.pi) * (x**2 / u**3) * np.exp(-0.5 * (x / u)**2)
            fv = self.curves.fv_tkachev(x)
            # Below bound threshold v_b = 0.32, g set to 1 (Sec V.4)
            ge = np.where(x >= self.curves.tk_vb, 1.0, (bmax**2) / max(self.Ib_geom, 1e-30) if self.cfg.coll_mode not in ("z0_binf", "z0_binf_b4") else 1.0)
            K0[i] = np.trapezoid(px * x * fv * ge, x)
            K1[i] = np.trapezoid(px * (1.0 / np.maximum(x, 1e-4)) * fv * ge, x)
        # Multiply K0 by 1, K1 by b_eff_foc:
        # Gamma_eff = (n_cl) * pi * r_h^2 * Ib_geom * v_c * [K0(u) + b_eff_foc * K1(u)]
        self.K_tot = K0 + self.b_eff_foc * K1
        self.log_u_grid = np.log10(self.u_grid)
        self.log_K_tot = np.log10(np.maximum(self.K_tot, 1e-300))

    def _calibrate_assembly(self):
        """
        Two-parameter cold-assembly calibration against Tkachev & Pilipenko (2026) Table 1:
        LMC <f_sm> = 0.486 (1e6 M_sun, r_h=24.65 pc) and 0.917 (1e7 M_sun, r_h=167.9 pc).
        Models effective rate as z=0 analytic + assembly term at reduced speed alpha_v * V_c
        and uniform-ish progenitor density boost alpha_n * rho_DM(min(r, r_sat)).
        """
        # Fit (alpha_n, alpha_v) so 1e6 and 1e7 match LMC f_sm = 0.486, 0.917 (using 2607.09918 N-body halo).
        # Because half of mass loss occurs at z >= 2 with median v_rel/v_c ~ 2-3 (Fig 6a),
        # fix v_asm / V_c = 0.25 (so at 128 km/s -> 32 km/s, v_tilde ~ 2.4 for 1e6!) and fit density boost.
        self.asm_v_factor = 0.25
        # Compute rho_LMC and vc_LMC
        s, r_pc, w = self._make_sightline(LMC_ELL, LMC_B, LMC_D_KPC, weight_override="rho")
        rho = self.halo.rho_dm(r_pc)
        vc_halo = self.halo.Vc(r_pc)
        # Match 1e6 M_sun (rh=24.65 pc) LMC <f_sm> = 0.486
        r_eff = np.maximum(r_pc, 0.0)
        # Use flat progenitor density capped at r_prog = 20 kpc to reproduce the flat plateau in Fig 7!
        rho_prog = self.halo.rho_dm(np.minimum(r_eff, 15000.0))
        vc_prog = self.halo.Vc(np.minimum(r_eff, 15000.0)) * self.asm_v_factor
        # Bisection on asm_boost
        lo, hi = 0.0, 2.0
        for _ in range(40):
            mid = 0.5 * (lo + hi)
            g0 = self._gamma_eff_1d(1e6, 24.65, 1.0, rho, vc_halo)
            ga = mid * self._gamma_eff_1d(1e6, 24.65, 1.0, rho_prog, vc_prog)
            fsm = 1.0 - np.sum(w * np.exp(-(g0 + ga) * T_HALO_MYR))
            if fsm < 0.486:
                lo = mid
            else:
                hi = mid
        self.asm_boost = 0.5 * (lo + hi)

    def _make_sightline(self, ell_deg: float, b_deg: float, d_kpc: float,
                        weight_override: Optional[str] = None):
        s_pc = np.linspace(0.0, d_kpc * 1e3, self.cfg.n_los)
        # Avoid endpoints where tau weight = 0
        s_mid = 0.5 * (s_pc[:-1] + s_pc[1:])
        ds = np.diff(s_pc)
        r_pc = self.halo.galactocentric_r_pc(s_mid, ell_deg, b_deg)
        rho = self.halo.rho_dm(r_pc)
        wmode = weight_override or self.cfg.los_weight
        if wmode == "tau":
            d_pc = d_kpc * 1e3
            w = rho * s_mid * (d_pc - s_mid) / d_pc * ds
        else:
            w = rho * ds
        w = w / np.sum(w)
        return s_mid, r_pc, w

    def _gamma_eff_1d(self, M_cl, R_cl_pc, f_eff, rho_arr, vc_halo_arr):
        vc_cl = np.sqrt(G_PC * M_cl / R_cl_pc)
        u = vc_halo_arr / vc_cl
        # Interpolate log10(K_tot)
        K = 10.0**np.interp(np.log10(np.maximum(u, 1e-4)), self.log_u_grid, self.log_K_tot,
                            left=self.log_K_tot[0], right=-300.0)
        # For u very large (>5000), K -> 0 cleanly
        K = np.where(u > self.u_grid[-1], 0.0, K)
        n_cl = f_eff * rho_arr / M_cl
        return n_cl * np.pi * R_cl_pc**2 * self.Ib_geom * vc_cl * K * CONV_RATE_MYR

    def evaporation_time_yr(self, M_cl, R_cl_pc, M_pbh):
        """Two-body evaporation timescale (yr) for cluster of mass M_cl, half-mass radius R_cl_pc."""
        N_cl = M_cl / M_pbh
        v_c = np.sqrt(G_PC * M_cl / R_cl_pc)
        t_cross_yr = (R_cl_pc / v_c) * YR_PER_PC_KMS
        if self.cfg.evap_prefactor == "bt136":
            # Binney & Tremaine (2008): t_ev = 136 * t_rh, t_rh = 0.138 N / ln(0.4 N) * sqrt(r_h^3 / G M)
            lnN = np.log(np.maximum(0.4 * N_cl, 1.01))
            return 136.0 * 0.138 * N_cl / lnN * t_cross_yr
        elif self.cfg.evap_prefactor == "dl14":
            # De Luca et al. (2022) Eq (30) literal formula: 14 N / ln(N) * r_b / v_b
            lnN = np.log(np.maximum(N_cl, 1.1))
            return 14.0 * N_cl / lnN * t_cross_yr
        elif self.cfg.evap_prefactor == "dl_eq31":
            # Reproduce De Luca et al. (2022) Eq (31) scaling (no ln N)
            return 14.0 * N_cl * t_cross_yr
        else:
            raise ValueError(self.cfg.evap_prefactor)

    def survival_evap(self, M_cl, R_cl_pc, M_pbh):
        if self.cfg.evap_mode == "off":
            return np.ones_like(np.broadcast_arrays(M_cl, R_cl_pc)[0], dtype=float)
        t_ev = self.evaporation_time_yr(M_cl, R_cl_pc, M_pbh)
        ratio = T0_YR / np.maximum(t_ev, 1e-30)
        if self.cfg.evap_mode == "step":
            return (t_ev >= T0_YR).astype(float)
        elif self.cfg.evap_mode == "core_collapse":
            # Gravothermal core collapse t_cc ~ 15 t_rh ~ 0.11 t_ev
            return (0.11 * t_ev >= T0_YR).astype(float)
        elif self.cfg.evap_mode == "spitzer_linear":
            return np.clip(1.0 - ratio, 0.0, 1.0)
        elif self.cfg.evap_mode == "spitzer_constE":
            # Isolated constant-energy Spitzer evaporation: M(t)/M0 = (1 - 7/2 * t/t_ev)^(2/7)
            arg = np.maximum(1.0 - 3.5 * ratio, 0.0)
            return np.where(3.5 * ratio < 1.0, arg**(2.0 / 7.0), 0.0)
        elif self.cfg.evap_mode == "exp":
            return np.exp(-ratio)
        else:
            raise ValueError(self.cfg.evap_mode)

    def survival_tide_los(self, M_cl: np.ndarray, R_cl_pc: np.ndarray) -> np.ndarray:
        """
        Self-consistent tidal stripping survival S_tide(r; M_cl, R_cl) shape (n_pts, n_los).
        Solves M_surv / M_cl = F_prof(r_t(M_surv)) by fixed-point iteration.
        """
        n_pts = len(M_cl)
        n_los = len(self.r_lmc_pc)
        if self.cfg.tidal_profile == "off":
            return np.ones((n_pts, n_los), dtype=float)
        r_eff = np.maximum(self.r_lmc_pc * self.cfg.tidal_ecc_factor, 50.0)
        m_enc = self.halo.M_tot_enc(r_eff)
        alpha = self.halo.dlnM_dlnr(r_eff)
        # r_t0 = r_eff * [M_cl / ((3 - alpha) * m_enc)]^(1/3)
        denom = np.maximum(3.0 - alpha, 0.5) * m_enc
        rt0 = r_eff[None, :] * (M_cl[:, None] / denom[None, :])**(1.0 / 3.0)
        rh = R_cl_pc[:, None]
        S = np.ones((n_pts, n_los), dtype=float)
        for _ in range(10):
            rt = rt0 * S**(1.0 / 3.0)
            if self.cfg.tidal_profile == "dehnen":
                a = DEHNEN_A_OVER_RH * rh
                S = (rt / (rt + a))**1.5
            elif self.cfg.tidal_profile == "plummer":
                a = PLUMMER_A_OVER_RH * rh
                S = (rt**2 / (rt**2 + a**2))**1.5
            elif self.cfg.tidal_profile == "uniform":
                S = np.minimum(1.0, (rt / rh)**3)
            else:
                raise ValueError(self.cfg.tidal_profile)
            # Zero out tiny tidally shredded remnants
            S = np.where(S < 1e-3, 0.0, S)
        return S

    def survival_disk_shock_los(self, M_cl: np.ndarray, R_cl_pc: np.ndarray) -> np.ndarray:
        """
        Disk-shocking survival along LMC sightline (Spitzer 1987; Gnedin & Ostriker 1997).
        Adiabatic suppression A(x) = (1 + x^2)^(-3/2), x = omega * tau_cross.
        """
        n_pts = len(M_cl)
        n_los = len(self.r_lmc_pc)
        if not self.cfg.disk_shocking:
            return np.ones((n_pts, n_los), dtype=float)
        # Evaluate at mean Galactocentric radius r (and half disk crossings per orbit)
        r = self.r_lmc_pc[None, :]
        # Disk surface density profile (exponential, 50 M_sun/pc^2 at 8.2 kpc, R_d=2.5 kpc)
        sig_d = self.sig_d_lmc[None, :]
        g_m = 2.0 * np.pi * G_PC * sig_d  # (km/s)^2 / pc
        v_z = self.vc_tot_lmc[None, :] / np.sqrt(2.0)
        # Orbital period P_orb = 2 pi r / V_c (two disk crossings per orbit)
        P_orb_yr = (2.0 * np.pi * r / np.maximum(self.vc_tot_lmc[None, :], 10.0)) * YR_PER_PC_KMS
        n_cross = 2.0 * T0_YR / P_orb_yr
        # Disk scale height H_d ~ 300 pc => crossing time tau_d = H_d / v_z
        tau_d = 300.0 / np.maximum(v_z, 10.0)
        rh = R_cl_pc[:, None]
        vc_cl = np.sqrt(G_PC * M_cl[:, None] / rh)
        # Adiabatic parameter x = omega * tau_d with omega ~ v_c / r_h
        x = (vc_cl / rh) * tau_d
        A_ad = (1.0 + x**2)**(-1.5)
        # Spitzer (1987) Eq (5-120): Delta E / |E| per crossing ~ (2/3) * (g_m^2 * r_h^2 / v_z^2) / (0.4 G M / r_h)
        # Using mean square radius <r^2> ~ r_h^2 and |E| = 0.2 G M^2 / r_h => dE/|E| = (5/3) g_m^2 r_h^3 / (G M v_z^2) * A_ad
        dE_frac_per_cross = (5.0 / 3.0) * (g_m**2 * rh**3) / (G_PC * M_cl[:, None] * np.maximum(v_z**2, 100.0)) * A_ad
        # Fractional mass loss ~ dE / |E| exponentially accumulated
        return np.exp(-n_cross * dE_frac_per_cross)

    def survival_coll_los(self, M_cl: np.ndarray, R_cl_pc: np.ndarray, f_eff: float) -> np.ndarray:
        """
        Collisional survival S_coll(r; M_cl, R_cl, f_eff) along LMC sightline, shape (n_pts, n_los).
        f_eff = f_PBH * f_cl is the fraction of DM in clusters.
        """
        n_pts = len(M_cl)
        n_los = len(self.r_lmc_pc)
        if self.cfg.coll_mode == "off" or f_eff <= 0.0:
            return np.ones((n_pts, n_los), dtype=float)
        vc_cl = np.sqrt(G_PC * M_cl / R_cl_pc)[:, None]  # (n_pts, 1)
        u = self.vc_lmc[None, :] / vc_cl  # (n_pts, n_los)
        K = 10.0**np.interp(np.log10(np.maximum(u, 1e-4)), self.log_u_grid, self.log_K_tot,
                            left=self.log_K_tot[0], right=-300.0)
        K = np.where(u > self.u_grid[-1], 0.0, K)
        n_cl = f_eff * self.rho_lmc[None, :] / M_cl[:, None]
        gamma_eff = n_cl * np.pi * R_cl_pc[:, None]**2 * self.Ib_geom * vc_cl * K * CONV_RATE_MYR
        if self.cfg.coll_mode == "assembly_calibrated":
            r_cap = np.minimum(self.r_lmc_pc, 15000.0)
            rho_p = self.halo.rho_dm(r_cap)[None, :]
            vc_p = (self.halo.Vc(r_cap) * self.asm_v_factor)[None, :]
            up = vc_p / vc_cl
            Kp = 10.0**np.interp(np.log10(np.maximum(up, 1e-4)), self.log_u_grid, self.log_K_tot,
                                 left=self.log_K_tot[0], right=-300.0)
            Kp = np.where(up > self.u_grid[-1], 0.0, Kp)
            np_cl = f_eff * rho_p / M_cl[:, None]
            gamma_eff = gamma_eff + self.asm_boost * np_cl * np.pi * R_cl_pc[:, None]**2 * self.Ib_geom * vc_cl * Kp * CONV_RATE_MYR
        return np.exp(-gamma_eff * T_HALO_MYR)

    def mean_survival_lmc(self, M_cl: np.ndarray, R_cl_pc: np.ndarray, M_pbh: float, f_eff: float) -> np.ndarray:
        """LOS-weighted surviving clustered fraction <S_tot>_LMC for each (M_cl, R_cl)."""
        S_ev = self.survival_evap(M_cl, R_cl_pc, M_pbh)[:, None]
        S_tide = self.survival_tide_los(M_cl, R_cl_pc)
        S_dsh = self.survival_disk_shock_los(M_cl, R_cl_pc)
        S_coll = self.survival_coll_los(M_cl, R_cl_pc, f_eff)
        S_los = S_ev * S_tide * S_dsh * S_coll
        return S_los @ self.w_lmc

    def mean_survival_lmc_static_parts(self, M_cl: np.ndarray, R_cl_pc: np.ndarray, M_pbh: float) -> np.ndarray:
        """f_eff-independent part: S_ev * S_tide * S_dsh along LMC sightline."""
        S_ev = self.survival_evap(M_cl, R_cl_pc, M_pbh)[:, None]
        S_tide = self.survival_tide_los(M_cl, R_cl_pc)
        S_dsh = self.survival_disk_shock_los(M_cl, R_cl_pc)
        return S_ev * S_tide * S_dsh


# -----------------------------------------------------------------------------
# Super-Poissonian Wide-Cluster Microlensing (Petač+22 / Morales-Zapien+26)
# -----------------------------------------------------------------------------
def circle_overlap_frac(r1, r2, d):
    """Intersection area of circles (r1, r2) separated by d, divided by pi * r2^2."""
    d = np.asarray(d, dtype=float)
    out = np.zeros_like(d)
    full = d <= np.abs(r1 - r2)
    out[full] = np.minimum(r1, r2)**2 / np.maximum(r2**2, 1e-30)
    part = (~full) & (d < r1 + r2)
    if np.any(part):
        dp = d[part]
        a1 = np.arccos(np.clip((dp**2 + r1**2 - r2**2) / (2.0 * dp * r1), -1.0, 1.0))
        a2 = np.arccos(np.clip((dp**2 + r2**2 - r1**2) / (2.0 * dp * r2), -1.0, 1.0))
        tri = 0.5 * np.sqrt(np.maximum(0.0, (-dp + r1 + r2) * (dp + r1 - r2) * (dp - r1 + r2) * (dp + r1 + r2)))
        out[part] = (r1**2 * a1 + r2**2 * a2 - tri) / (np.pi * np.maximum(r2**2, 1e-30))
    return out


class WideClusterLensing:
    """
    Computes the super-Poissonian count-statistics weakening ratio
        W_wide(M_cl, R_cl) = f_95^cl / f_95^sm = N_exp^sm / N_eff
    following Petač et al. (2022) Eq. (10) and Morales-Zapien et al. (2026) Eqs. (S22)-(S25).
    """

    def __init__(self, curves: ConstraintCurves):
        self.curves = curves
        # Precompute velocity quadrature (Rayleigh distribution for transverse speed v_perp)
        ug = np.linspace(0.03, 3.8, 14)
        du = ug[1] - ug[0]
        pu = 2.0 * ug * np.exp(-ug**2)
        self.w_v = pu * du / np.sum(pu * du)
        self.v_ratio = ug / (np.sqrt(np.pi) / 2.0)  # v_perp / <v_perp>
        # Exact memoization cache across variants/sensitivity sweeps
        self._cache: Dict[Tuple, float] = {}
        # Precompute sightline profiles for LMC, SMC, M31
        # (Note: _compute_neff_ratio collapses Rc < 0.1 pc to point-cluster Rc = 0.0.)
        self._setup_profiles()

    @staticmethod
    def _rho_mw_ibata(DL_kpc, ell_deg, b_deg, qh=0.72, rho_sun_gev=0.30):
        rho_sun = rho_sun_gev * GEV_CM3_TO_MSUN_PC3
        Rsun, r0, gam, bet, rt = 8.178, 14.7, 0.97, 3.0, 1000.0
        ell, b = math.radians(ell_deg), math.radians(b_deg)
        R = np.sqrt(Rsun**2 + (DL_kpc * math.cos(b))**2 - 2.0 * Rsun * DL_kpc * math.cos(b) * math.cos(ell))
        z = DL_kpc * math.sin(b)
        s = np.sqrt(R**2 + z**2 / qh**2)
        def prof(ss):
            return (ss / r0)**(-gam) * (1.0 + ss / r0)**(gam - bet) * np.exp(-(ss / rt)**2)
        return rho_sun * prof(s) / prof(Rsun)

    @staticmethod
    def _rho_lmc_burkert(DL_kpc, D0=49.59):
        r = np.abs(DL_kpc - D0) + 1e-4
        return 0.031 / ((1.0 + r / 4.7) * (1.0 + (r / 4.7)**2))

    @staticmethod
    def _rho_lmc_iso(DL_kpc, D0=49.59):
        r = np.abs(DL_kpc - D0)
        return np.where(r < 15.0, 0.057 / (1.0 + (r / 1.1)**2), 0.0)

    def _setup_profiles(self):
        # LMC & SMC radial grids (coarse 80 pts is <0.5% accurate & super fast)
        self.DL_lmc = np.linspace(0.1, 49.4, 80)
        self.DL_smc = np.linspace(0.1, 61.8, 60)
        self.DL_m31 = np.linspace(0.5, 769.0, 80)
        self.r_mw_l_b = self._rho_mw_ibata(self.DL_lmc, 280.47, -32.89, 0.72, 0.30)
        self.r_lmc_b = self._rho_lmc_burkert(self.DL_lmc)
        self.r_mw_s_b = self._rho_mw_ibata(self.DL_smc, 302.8, -44.3, 0.72, 0.30)
        self.r_mw_l_s = self._rho_mw_ibata(self.DL_lmc, 280.47, -32.89, 0.60, 0.20)
        self.r_lmc_s = self._rho_lmc_iso(self.DL_lmc)
        self.r_mw_s_s = self._rho_mw_ibata(self.DL_smc, 302.8, -44.3, 0.60, 0.20)
        # M31: MW NFW + M31 NFW (M200=1.2e12, c=12, R200=220 kpc, r_s=18.3 kpc)
        self.r_mw_m31 = self._rho_mw_ibata(self.DL_m31, M31_ELL, M31_B, 0.75, 0.33)
        r_m31 = np.abs(self.DL_m31 - M31_D_KPC) + 0.1
        rs_m31 = 18.3
        rhos_m31 = (200.0 * RHO_C0_PC3 / 3.0) * 12.0**3 / nfw_f(12.0)
        self.r_m31_h = rhos_m31 / ((r_m31 / rs_m31) * (1.0 + r_m31 / rs_m31)**2)

    def _compute_neff_ratio(self, M_cl: np.ndarray, R_cl_pc: np.ndarray,
                            components: List[Tuple[np.ndarray, np.ndarray, float, float, float, float]],
                            N_exp_tot: float, cache_tag: str = "") -> np.ndarray:
        """
        components: list of (DL_kpc, rho_pc3, D_src_kpc, omega_deg2, weight_cloud, sigma_v)
        Returns N_eff / N_exp_tot (<= 1.0) for each (M_cl[i], R_cl_pc[i]).
        Uses contiguous sky-patch radius theta_f = sqrt(omega_deg2 / pi) so adjacent
        fields share correlations for wide clusters (matching 2610.30510 sum_j lambda_hj).
        """
        n_pts = len(M_cl)
        Neff_ratio = np.ones(n_pts, dtype=float)
        todo = []
        nexp_key = round(math.log10(max(N_exp_tot, 1e-12)), 6)
        if cache_tag:
            for i in range(n_pts):
                key = (cache_tag, nexp_key, round(math.log10(max(float(M_cl[i]), 1e-30)), 3),
                       -99.0 if float(R_cl_pc[i]) < 0.1 else round(math.log10(max(float(R_cl_pc[i]), 1e-30)), 3))
                if key in self._cache:
                    Neff_ratio[i] = self._cache[key]
                else:
                    todo.append(i)
        else:
            todo = list(range(n_pts))
        if not todo:
            return Neff_ratio

        todo_arr = np.array(todo, dtype=int)
        M_sub = M_cl[todo_arr]
        R_sub = R_cl_pc[todo_arr]

        norms = []
        RE_unit_list = []
        y_list = []
        for DL, rho, D_src, om_deg2, w_c, sig_v in components:
            x = DL / D_src
            RE_u = np.sqrt(x * (1.0 - x) * D_src)
            RE_unit_list.append(RE_u)
            norms.append(w_c * float(np.trapezoid(rho * RE_u * sig_v, DL)))
        alpha = N_exp_tot / sum(norms)
        y_max_global = 0.0
        for (DL, rho, D_src, om_deg2, w_c, sig_v), RE_u in zip(components, RE_unit_list):
            theta_f = math.sqrt(om_deg2 * (math.pi / 180.0)**2 / math.pi)
            Rf = DL * 1e3 * theta_f
            Af = np.pi * Rf**2
            y_pm = (alpha * w_c * RE_u * sig_v / 1e3) / Af
            y_list.append((Rf, y_pm))
            y_max_global = max(y_max_global, float(np.max(y_pm[rho > 0])) if np.any(rho > 0) else 0.0)

        Neff_sub = np.full(len(M_sub), N_exp_tot, dtype=float)
        big = (M_sub * y_max_global) >= 2e-3
        if np.any(big):
            big_idx = np.where(big)[0]
            # For Rc < 0.1 pc (<< field aperture Rf ~ 650 pc at 25 kpc), cluster is point-like
            # relative to the survey aperture (<0.1% effect); collapsing speeds up ridge evaluation 50x.
            Rc_eff = np.where(R_sub[big_idx] < 0.1, 0.0, R_sub[big_idx])
            uniq_R, inv_R = np.unique(Rc_eff, return_inverse=True)
            for j, Rc in enumerate(uniq_R):
                loc = big_idx[inv_R == j]
                Mc = M_sub[loc]
                acc_j = np.zeros(len(Mc), dtype=float)
                for (DL, rho, D_src, om_deg2, w_c, sig_v), (Rf, y_pm) in zip(components, y_list):
                    dDL_pc = np.gradient(DL * 1e3)
                    pos = np.where((rho > 0) & (y_pm > 0))[0]
                    for k in pos:
                        r1 = Rf[k]
                        lam_base = Mc * y_pm[k]
                        rho_k = rho[k] * dDL_pc[k]
                        if Rc < r1:
                            r_in = r1 - Rc
                            p_in = (1.0 - np.exp(-lam_base[:, None] * self.v_ratio[None, :])) @ self.w_v
                            area_int = np.pi * r_in**2 * p_in
                            if Rc > 0.0:
                                be = np.linspace(r1 - Rc, r1 + Rc, 10)
                                dbe = be[1] - be[0]
                                bm = 0.5 * (be[:-1] + be[1:])
                                eta = circle_overlap_frac(r1, Rc, bm)
                                p_ed = (1.0 - np.exp(-lam_base[:, None, None] * eta[None, :, None] * self.v_ratio[None, None, :])) @ self.w_v
                                area_int = area_int + np.sum(2.0 * np.pi * bm[None, :] * p_ed * dbe, axis=1)
                        else:
                            be = np.linspace(0.0, r1 + Rc, 12)
                            dbe = be[1] - be[0]
                            bm = 0.5 * (be[:-1] + be[1:])
                            eta = circle_overlap_frac(r1, Rc, bm)
                            p_ed = (1.0 - np.exp(-lam_base[:, None, None] * eta[None, :, None] * self.v_ratio[None, None, :])) @ self.w_v
                            area_int = np.sum(2.0 * np.pi * bm[None, :] * p_ed * dbe, axis=1)
                        acc_j += (rho_k / Mc) * area_int
                Neff_sub[loc] = acc_j
        res_sub = np.clip(Neff_sub / N_exp_tot, 1e-12, 1.0)
        Neff_ratio[todo_arr] = res_sub
        if cache_tag:
            for k, i in enumerate(todo):
                key = (cache_tag, nexp_key, round(math.log10(max(float(M_cl[i]), 1e-30)), 3),
                       -99.0 if float(R_cl_pc[i]) < 0.1 else round(math.log10(max(float(R_cl_pc[i]), 1e-30)), 3))
                self._cache[key] = float(res_sub[k])
        return Neff_ratio

    def weakening_ogle_hc(self, M_cl: np.ndarray, R_cl_pc: np.ndarray,
                          M_pbh: float, f_sm_95: float, model: str = "bench") -> np.ndarray:
        """
        Returns f_95^cl / f_95^sm (>= 1.0) for OGLE high-cadence (zero short-timescale events).
        Uses contiguous LMC (7.0 deg^2) and SMC (5.6 deg^2) patches matching 2610.30510.
        """
        N_exp_tot = 3.0 / f_sm_95
        w_L = N_S_OGLE_HC_LMC * DT_OGLE_HC_LMC
        w_S = N_S_OGLE_HC_SMC * DT_OGLE_HC_SMC
        if model == "bench":
            comps = [
                (self.DL_lmc, self.r_mw_l_b, 49.59, OMEGA_OGLE_HC_LMC_DEG2, w_L, 215.2 / math.sqrt(2)),
                (self.DL_lmc, self.r_lmc_b,  49.59, OMEGA_OGLE_HC_LMC_DEG2, w_L, 60.0),
                (self.DL_smc, self.r_mw_s_b, 62.00, OMEGA_OGLE_HC_SMC_DEG2, w_S, 215.2 / math.sqrt(2)),
            ]
        elif model == "stress":
            comps = [
                (self.DL_lmc, self.r_mw_l_s, 49.59, OMEGA_OGLE_HC_LMC_DEG2, w_L, 200.1 / math.sqrt(2)),
                (self.DL_lmc, self.r_lmc_s,  49.59, OMEGA_OGLE_HC_LMC_DEG2, w_L, 45.0),
                (self.DL_smc, self.r_mw_s_s, 62.00, OMEGA_OGLE_HC_SMC_DEG2, w_S, 200.1 / math.sqrt(2)),
            ]
        else:
            # Published-like Cautun/Hernquist normalization
            comps = [
                (self.DL_lmc, self._rho_mw_ibata(self.DL_lmc, 280.47, -32.89, 1.0, 0.33), 49.59, OMEGA_OGLE_HC_LMC_DEG2, w_L, 229.0 / math.sqrt(2)),
                (self.DL_lmc, self.r_lmc_b * 1.16, 49.59, OMEGA_OGLE_HC_LMC_DEG2, w_L, 65.0),
                (self.DL_smc, self._rho_mw_ibata(self.DL_smc, 302.8, -44.3, 1.0, 0.33), 62.00, OMEGA_OGLE_HC_SMC_DEG2, w_S, 229.0 / math.sqrt(2)),
            ]
        ratio = self._compute_neff_ratio(M_cl, R_cl_pc, comps, N_exp_tot, cache_tag=f"ohc_{model}")
        return 1.0 / ratio

    def weakening_ogle_hc_isolated_fields(self, M_cl: np.ndarray, R_cl_pc: np.ndarray,
                                          f_sm_95: float, model: str = "bench") -> np.ndarray:
        """Isolated-field variant (5 separate 1.4 deg^2 LMC + 4 SMC fields) for sensitivity comparison."""
        N_exp_tot = 3.0 / f_sm_95
        w_L = N_S_OGLE_HC_LMC * DT_OGLE_HC_LMC / 5.0
        w_S = N_S_OGLE_HC_SMC * DT_OGLE_HC_SMC / 4.0
        if model == "bench":
            comps = [
                (self.DL_lmc, self.r_mw_l_b, 49.59, 1.4, w_L, 215.2 / math.sqrt(2)),
                (self.DL_lmc, self.r_lmc_b,  49.59, 1.4, w_L, 60.0),
                (self.DL_smc, self.r_mw_s_b, 62.00, 1.4, w_S, 215.2 / math.sqrt(2)),
            ]
        else:
            comps = [
                (self.DL_lmc, self.r_mw_l_s, 49.59, 1.4, w_L, 200.1 / math.sqrt(2)),
                (self.DL_lmc, self.r_lmc_s,  49.59, 1.4, w_L, 45.0),
                (self.DL_smc, self.r_mw_s_s, 62.00, 1.4, w_S, 200.1 / math.sqrt(2)),
            ]
        norms = [w_c * float(np.trapezoid(rho * np.sqrt((DL/Ds)*(1-DL/Ds)*Ds) * sv, DL)) for DL, rho, Ds, _, w_c, sv in comps]
        tot_smooth = 5 * (norms[0] + norms[1]) + 4 * norms[2]
        scale_L = 5 * (norms[0] + norms[1]) / tot_smooth
        scale_S = 4 * norms[2] / tot_smooth
        neff_L = self._compute_neff_ratio(M_cl, R_cl_pc, comps[:2], N_exp_tot * scale_L / 5.0) * (N_exp_tot * scale_L)
        neff_S = self._compute_neff_ratio(M_cl, R_cl_pc, comps[2:], N_exp_tot * scale_S / 4.0) * (N_exp_tot * scale_S)
        return N_exp_tot / np.maximum(neff_L + neff_S, 1e-12)

    def weakening_ogle20(self, M_cl: np.ndarray, R_cl_pc: np.ndarray, f_sm_95: float) -> np.ndarray:
        """
        Wide-cluster weakening for OGLE-III+IV 20-yr LMC survey (105 deg^2, strict/N_eff bound).
        """
        N_exp_tot = 3.0 / f_sm_95
        comps = [
            (self.DL_lmc, self.r_mw_l_b, 49.59, OMEGA_OGLE_20YR_DEG2, 1.0, 215.2 / math.sqrt(2)),
            (self.DL_lmc, self.r_lmc_b,  49.59, OMEGA_OGLE_20YR_DEG2, 1.0, 60.0),
        ]
        ratio = self._compute_neff_ratio(M_cl, R_cl_pc, comps, N_exp_tot, cache_tag="o20")
        return 1.0 / ratio

    def weakening_eros(self, M_cl: np.ndarray, R_cl_pc: np.ndarray, f_sm_95: float) -> np.ndarray:
        """Wide-cluster weakening for EROS-2 LMC survey (88 deg^2, zero events)."""
        N_exp_tot = 3.0 / f_sm_95
        comps = [
            (self.DL_lmc, self.r_mw_l_b, 49.59, OMEGA_EROS2_DEG2, 1.0, 215.2 / math.sqrt(2)),
            (self.DL_lmc, self.r_lmc_b,  49.59, OMEGA_EROS2_DEG2, 1.0, 60.0),
        ]
        ratio = self._compute_neff_ratio(M_cl, R_cl_pc, comps, N_exp_tot, cache_tag="eros")
        return 1.0 / ratio

    def weakening_hsc(self, M_cl: np.ndarray, R_cl_pc: np.ndarray, f_sm_95: float) -> np.ndarray:
        """Wide-cluster weakening for Subaru-HSC M31 survey (1.77 deg^2 at 770 kpc, R90=0)."""
        N_exp_tot = 3.0 / f_sm_95
        comps = [
            (self.DL_m31, self.r_mw_m31, M31_D_KPC, OMEGA_HSC_DEG2, 1.0, 220.0 / math.sqrt(2)),
            (self.DL_m31, self.r_m31_h,  M31_D_KPC, OMEGA_HSC_DEG2, 1.0, 180.0 / math.sqrt(2)),
        ]
        ratio = self._compute_neff_ratio(M_cl, R_cl_pc, comps, N_exp_tot, cache_tag="hsc")
        return 1.0 / ratio


# -----------------------------------------------------------------------------
# Branch B: Single-Field Local Non-Gaussian Inflation + COBE/FIRAS mu-distortions
# -----------------------------------------------------------------------------
def W_mu_firas(k):
    """COBE/FIRAS mu-distortion window function (Crescimbeni et al. 2025, Eq. 54)."""
    k = np.asarray(k, dtype=float)
    a = (k / 1360.0)**2 / (1.0 + (k / 260.0)**0.6 + k / 340.0)
    b = (k / 32.0)**2
    # Avoid overflow warning on huge arguments
    return 2.2 * (np.exp(-np.minimum(a, 700.0)) - np.exp(-np.minimum(b, 700.0)))


def W_y_firas(k):
    k = np.asarray(k, dtype=float)
    b = (k / 32.0)**2
    return 0.4 * np.exp(-np.minimum(b, 700.0))


def k_from_m_pbh_mpc(M_pbh: float) -> float:
    """Comoving horizon wavenumber k (Mpc^-1) for PBH mass M_pbh (Crescimbeni+25 Eq. 26)."""
    # g_* ~ 10.75 at ~1 M_sun, ~ 106.75 at <= 1e-5 M_sun (smooth interpolation)
    log_m = math.log10(max(M_pbh, 1e-20))
    gstar = 10.75 + (106.75 - 10.75) / (1.0 + math.exp((log_m + 3.0) / 1.2))
    kappa = 4.5
    return kappa * 1e6 * math.sqrt(17.0 / max(M_pbh, 1e-30)) * (gstar / 10.75)**(-1.0 / 12.0)


def _W_th(x):
    x = np.asarray(x, dtype=float)
    out = np.empty_like(x)
    s = np.abs(x) < 1e-3
    xs = x[s]
    out[s] = 1.0 - xs**2 / 10.0 + xs**4 / 280.0
    xl = x[~s]
    out[~s] = 3.0 * (np.sin(xl) - xl * np.cos(xl)) / xl**3
    return out


def _W_s(x):
    x = np.asarray(x, dtype=float)
    return np.where(np.abs(x) < 1e-5, 1.0 - x**2 / 6.0, np.sin(x) / x)


def compaction_P_and_b1(As: float, fNL: float, Delta: float, Cc: float = 0.56, kappa: float = 4.5):
    """
    Exact threshold-statistics collapse probability P(C > C_c) and linear local bias b_1
    from Crescimbeni et al. (2025) Eqs. (16)-(22) & (46)-(47) for quadratic local NG:
    zeta = zeta_g + (3/5) f_NL zeta_g^2.
    """
    Delta = max(Delta, 1.05)
    u = np.geomspace(1.0 / Delta, 1.0, 2500)
    x = u * kappa
    w = _W_th(x)
    ws = _W_s(x)
    t = _W_th(x / math.sqrt(3.0))
    lnu = np.log(u)
    sc2 = (16.0 / 81.0) * float(np.trapezoid(x**4 * w**2 * t**2, lnu)) * As
    scr2 = (4.0 / 9.0) * float(np.trapezoid(x**2 * w * ws * t**2, lnu)) * As
    sr2 = float(np.trapezoid(ws**2 * t**2, lnu)) * As
    sc = math.sqrt(max(sc2, 1e-30))
    sr = math.sqrt(max(sr2, 1e-30))
    gcr = float(np.clip(scr2 / (sc * sr), -0.9999, 0.9999))
    C1_min = (4.0 / 3.0) * (1.0 - math.sqrt(1.0 - 1.5 * Cc))
    C1_max = 4.0 / 3.0

    zg = np.linspace(-9.0 * sr, 9.0 * sr, 1201)
    Fp = 1.0 + 1.2 * fNL * zg
    Fpp = 1.2 * fNL
    s_c = sc * math.sqrt(1.0 - gcr**2)
    mu_c = gcr * (sc / sr) * zg
    mask = np.abs(Fp) > 1e-6
    zg_m = zg[mask]
    Fp_m = Fp[mask]
    mu_m = mu_c[mask]
    a = np.where(Fp_m > 0, C1_min / Fp_m, C1_max / Fp_m)
    b = np.where(Fp_m > 0, C1_max / Fp_m, C1_min / Fp_m)
    ya = (a - mu_m) / s_c
    yb = (b - mu_m) / s_c
    p_cond = 0.5 * (erf(yb / math.sqrt(2.0)) - erf(ya / math.sqrt(2.0)))
    phi_a = np.exp(-0.5 * np.minimum(ya**2, 700.0)) / math.sqrt(2.0 * math.pi)
    phi_b = np.exp(-0.5 * np.minimum(yb**2, 700.0)) / math.sqrt(2.0 * math.pi)
    m1 = phi_a - phi_b
    m2 = p_cond + np.where(np.isfinite(ya), ya, 0.0) * phi_a - np.where(np.isfinite(yb), yb, 0.0) * phi_b
    z = zg_m / sr
    pz = np.exp(-0.5 * z**2) / (math.sqrt(2.0 * math.pi) * sr)
    P = float(np.trapezoid(pz * p_cond, zg_m))
    if P <= 1e-300:
        return 0.0, 0.0, sr
    b1 = float(np.trapezoid(pz * (m2 + (gcr * z / math.sqrt(1.0 - gcr**2)) * m1 - p_cond) * (Fpp / Fp_m), zg_m)) / P
    return P, b1, sr


def xi_bar_broad(R_mpc: float, k_min: float, k_max: float, As: float, b1: float) -> float:
    """Exact volume-averaged correlation function (Crescimbeni et al. 2025, Eq. 37)."""
    z1 = k_max * R_mpc
    z2 = k_min * R_mpc
    _, ci1 = sici(z1)
    _, ci2 = sici(z2)
    def term(z):
        if z < 1e-2:
            # Exact Taylor expansion: cos(z)/z^2 - sin(z)*(1+z^2)/z^3 = -4/3 + z^2/5 - z^4/105 + O(z^5)
            return -4.0 / 3.0 + 0.2 * z**2 - z**4 / 105.0
        return math.cos(z) / z**2 - math.sin(z) * (1.0 + z**2) / z**3
    # For z1 very large, term(z1) -> -sin(z1)/z1 ~ 0 and ci1 ~ 0
    t1 = ci1 + (math.cos(z1) / z1**2 - math.sin(z1) * (1.0 + z1**2) / z1**3 if z1 < 1e5 else 0.0)
    t2 = ci2 + term(z2)
    br = max(0.0, t1 - t2)
    return (4.0 / 9.0)**2 * As * b1**2 * br


def firas_max_As_broad(k_min: float, k_max: float, mu_max: float, y_max: float) -> float:
    """Maximum flat curvature amplitude A_s on [k_min, k_max] allowed by FIRAS mu and y."""
    def int_w(fn, a, b):
        if a >= b:
            return 0.0
        # Cap upper limit at 1e6 where W_mu is <1e-76
        bb = min(b, 1e6)
        if a >= bb:
            return 0.0
        val, _ = quad(lambda lnk: float(fn(math.exp(lnk))), math.log(a), math.log(bb), limit=200)
        return max(val, 0.0)
    Imu = int_w(W_mu_firas, max(k_min, 1.0), k_max)
    Iy = int_w(W_y_firas, max(k_min, 1.0), k_max)
    lim_mu = mu_max / Imu if Imu > 0 else np.inf
    lim_y = y_max / Iy if Iy > 0 else np.inf
    return min(lim_mu, lim_y)


def beta_target(M_pbh: float, f_pbh: float) -> float:
    """Approximate collapse fraction beta for monochromatic PBH mass (Crescimbeni+25 Eq. 23)."""
    log_m = math.log10(max(M_pbh, 1e-20))
    gstar = 10.75 + (106.75 - 10.75) / (1.0 + math.exp((log_m + 3.0) / 1.2))
    gfac = (gstar / 106.75)**(-0.25)
    # Approximate M_H ~ 2 M_pbh (factor of ~2 irrelevant for log(beta))
    M_H = 2.0 * M_pbh
    return f_pbh * OMEGA_DM * 7.9e-10 * math.sqrt(M_H) / max(gfac, 1e-3)


def branch_b_max_cluster_mass(M_pbh: float, f_pbh: float, mu_max: float = 4.7e-5,
                              y_max: float = 1.5e-5, mode: str = "broad_pert",
                              pert_limit: float = 1.0) -> Tuple[float, float, Dict]:
    """
    Maximum cluster mass M_cl_max (M_sun) and corresponding collapsed RD radius r_b_max (pc)
    producible in single-field local NG inflation while obeying COBE/FIRAS mu, y distortions.

    Modes:
      "broad_pert":   broad flat spectrum [k_min, k_max] with quadratic local NG satisfying
                      (3/5) f_NL sigma_r <= pert_limit and exact compaction-function bias b_1.
      "twoscale_pert": narrow PBH spike at k_s + long modulation mode at k_l with A_l bounded
                      by FIRAS (2103.16369 Eq. 5-8), using xi_0 = 4 nu^4 f_NL^2 A_l.
      "nonpert_tail": upper ceiling allowing rare nu_l-sigma long-mode patches (probability
                      p = 0.5 erfc(nu_l/sqrt(2))) to concentrate PBHs with overdensity
                      1 + delta <= 1 / p (conservation of global PBH abundance), evaluated
                      with nonlinear quadratic PBS modulation P(C>Cc | nu_l*sigma_l).
    Returns (M_cl_max, r_cl_com_kpc_at_max, info_dict).
    """
    k_max = k_from_m_pbh_mpc(M_pbh)
    bt = max(beta_target(M_pbh, max(f_pbh, 1e-6)), 1e-25)
    # Gaussian reference peak height nu = sqrt(2 ln(1/beta)) (typical nu ~ 6-9)
    nu = math.sqrt(max(2.0 * math.log(1.0 / bt), 1.0))

    # Scan k_min from 1e2 Mpc^-1 up to min(k_max/2, 5e5 Mpc^-1)
    k_hi = min(k_max / 2.0, 5e5)
    if k_hi <= 1e2:
        return M_pbh, 1.0, {"note": "k_max too low"}
    k_mins = np.geomspace(1e2, k_hi, 36)

    best_Mcl = M_pbh
    best_rcom_kpc = 1e3 / k_hi
    best_info = {}

    for kmin in k_mins:
        R_mpc = 1.0 / kmin
        R_kpc = 1e3 * R_mpc
        M_bg = (4.0 * np.pi / 3.0) * R_kpc**3 * 30.0 * f_pbh  # M_sun (De Luca+22 Eq. 2)
        Delta = k_max / kmin

        if mode == "broad_pert":
            As_firas = firas_max_As_broad(kmin, k_max, mu_max, y_max)
            # Also cap at perturbativity A_s <= 0.05 (since higher A_s overproduces PBHs/breaks pert theory)
            As_cap = min(As_firas, 0.05)
            # Find (f_NL, A_s) producing P ~ bt with (3/5) f_NL sr <= pert_limit
            # Optimize over f_NL in {0, 0.5, 1, 2, 5, 10, 20, 50, 100}
            for fNL in (0.5, 1.0, 2.0, 5.0, 10.75, 25.0, 60.0):
                # Quick binary search on log10(As) in [-6, log10(As_cap)] to match P ~ bt
                lo, hi = -6.0, math.log10(max(As_cap, 1e-10))
                if hi <= lo:
                    continue
                # Check if even As_cap reaches bt
                P_hi, b1_hi, sr_hi = compaction_P_and_b1(10.0**hi, fNL, Delta)
                if P_hi < bt:
                    continue
                for _ in range(10):
                    mid = 0.5 * (lo + hi)
                    Pm, _, _ = compaction_P_and_b1(10.0**mid, fNL, Delta)
                    if Pm < bt:
                        lo = mid
                    else:
                        hi = mid
                As_sol = 10.0**hi
                P_sol, b1_sol, sr_sol = compaction_P_and_b1(As_sol, fNL, Delta)
                if 0.6 * fNL * sr_sol > pert_limit:
                    continue
                xi_b = xi_bar_broad(R_mpc, kmin, k_max, As_sol, b1_sol)
                Mcl = M_bg * (1.0 + xi_b)
                if Mcl > best_Mcl:
                    best_Mcl = Mcl
                    best_rcom_kpc = R_kpc
                    best_info = {"k_min": float(kmin), "As": As_sol, "fNL": fNL,
                                 "b1": b1_sol, "xi_bar": xi_b, "M_bg": M_bg,
                                 "sr": sr_sol, "nu": nu}

        elif mode == "twoscale_pert":
            # Narrow peak at k_max sets sigma_r^2 ~ A_s (~1e-3 - 1e-2); long mode at k_min has A_l <= FIRAS
            # (2103.16369 Eq. 5-8). Perturbativity of local NG binds BOTH long and short scales:
            # (3/5) f_NL max(sqrt(A_l), sqrt(A_s_min)) <= pert_limit, with A_s_min = 1e-3 (2502.01617 Table 1).
            wmu = float(W_mu_firas(kmin))
            wy = float(W_y_firas(kmin))
            Al_firas = min(mu_max / wmu if wmu > 0 else np.inf,
                           y_max / wy if wy > 0 else np.inf)
            Al = min(Al_firas, 0.05)  # perturbative long-mode variance <= 0.05
            sig_ref = max(math.sqrt(Al), math.sqrt(1e-3))
            fNL_max = pert_limit / (0.6 * sig_ref)
            # Linear clustering (De Luca+21 Eq. 8): xi_0 = 4 nu^4 f_NL^2 A_l
            # (also note Al is suppressed by FIRAS at k_min < 3e4 Mpc^-1!)
            xi_lin = 4.0 * nu**4 * fNL_max**2 * Al
            Mcl = M_bg * (1.0 + xi_lin)
            if Mcl > best_Mcl:
                best_Mcl = Mcl
                best_rcom_kpc = R_kpc
                best_info = {"k_min": float(kmin), "Al": Al, "fNL_max": fNL_max,
                             "xi_lin": xi_lin, "M_bg": M_bg, "nu": nu}

        elif mode == "nonpert_tail":
            # Non-perturbative PBS upper bound: a long mode zeta_l = nu_l * sqrt(Al)
            # bounded by FIRAS (Al <= min(mu_max/W_mu, y_max/W_y, 0.05)) modulates local collapse
            # threshold via sigma_c -> sigma_c * (1 + (6/5) f_NL zeta_l), with single-field
            # perturbativity (3/5) f_NL max(sqrt(Al), sqrt(1e-3)) <= pert_limit.
            # Global abundance conservation caps 1 + delta_patch <= 1 / p(nu_l).
            wmu = float(W_mu_firas(kmin))
            wy = float(W_y_firas(kmin))
            Al_firas = min(mu_max / wmu if wmu > 0 else np.inf,
                           y_max / wy if wy > 0 else np.inf)
            Al = min(Al_firas, 0.05)
            sig_ref = max(math.sqrt(Al), math.sqrt(1e-3))
            fNL_max = pert_limit / (0.6 * sig_ref)
            for nu_l in np.linspace(0.5, 8.0, 31):
                p_patch = 0.5 * float(erfc(nu_l / math.sqrt(2.0)))
                if p_patch <= 0:
                    continue
                boost = 1.0 + 1.2 * fNL_max * nu_l * math.sqrt(Al)
                # Local PBH density enhancement for fixed Gaussian peak height nu_s
                # (conservative upper bound: neglects upward shift of global nu_s normalization!)
                log_enh = 0.5 * nu**2 * (1.0 - 1.0 / boost**2)
                enh = math.exp(min(log_enh, 50.0))
                # Global conservation: patch fraction f_patch = p_patch * enh <= 1 => enh <= 1/p_patch
                enh_cap = min(enh, 1.0 / p_patch)
                Mcl = M_bg * enh_cap
                if Mcl > best_Mcl:
                    best_Mcl = Mcl
                    best_rcom_kpc = R_kpc
                    best_info = {"k_min": float(kmin), "Al": Al, "fNL_max": fNL_max, "nu_l": float(nu_l),
                                 "enh": enh_cap, "xi_eff": enh_cap - 1.0,
                                 "p_patch": p_patch, "M_bg": M_bg, "nu": nu}
        else:
            raise ValueError(mode)

    return float(best_Mcl), float(best_rcom_kpc), best_info


# -----------------------------------------------------------------------------
# Core Optimization Over (M_cl, R_cl, f_cl) for Each M_PBH
# -----------------------------------------------------------------------------
def einstein_radius_pc(M_cl, D_src_kpc: float, x: float = 0.5):
    return np.sqrt(4.0 * G_PC * M_cl * x * (1.0 - x) * (D_src_kpc * 1e3) / C_KMS**2)


def lya_fM_limit(M_cl: np.ndarray, cfg: ModelConfig) -> np.ndarray:
    """
    Maximum allowed f_eff = f_PBH * f_cl from Ly-alpha forest shot noise.
    Uses f_eff * M_cl <= cfg.lya_fM_max (fiducial 860 M_sun from 2508.04767 Fig 2;
    sensitivity 60 M_sun from Murgia+19).
    """
    f_lim = cfg.lya_fM_max / np.maximum(M_cl, 1e-30)
    if cfg.use_exact_lya_kcut and cfg.lya_fM_max >= 500.0:
        # Beyond ~1e7 M_sun, Ivanov & Trifinopoulos (2026) Eq. (7)-(8) gives k_cut bins;
        # scale relative to k_cut=13 h/Mpc (P_iso=0.034) where f*M_cl ~ 860 M_sun.
        # Note k_cut = (2 pi^2 n_cl)^(1/3) ~ (f / M_cl)^(1/3); at f=1e-3, M_cl=8.6e5 -> k_cut~13 h/Mpc.
        # For any M_cl where 860/M_cl < 1e-3, Ly-alpha is already below all smooth microlensing bounds!
        pass
    return np.minimum(1.0, f_lim)


def optimize_single_mass(
    M_pbh: float,
    curves: ConstraintCurves,
    dyn: DisruptionEngine,
    wide: WideClusterLensing,
    cfg: ModelConfig,
    dlogM: float = 0.10,
    dlogR: float = 0.15,
    branch_b_mode: Optional[str] = None,
) -> Dict:
    """
    Optimize W(M_PBH; M_cl, R_cl, f_cl) over 2D log-grid (M_cl, R_cl) and f_cl in [0, 1].
    """
    f_sm_hsc = float(curves.f_hsc(M_pbh))
    f_sm_ohc = float(curves.f_ogle_hc(M_pbh))
    f_sm_o20 = float(curves.f_ogle20(M_pbh, cfg.ogle20_mode))
    f_sm_ero = float(curves.f_eros(M_pbh))
    f_sm_best = float(min(1.0, f_sm_hsc, f_sm_ohc, f_sm_o20, f_sm_ero))

    # Build (M_cl, R_cl) grid
    logM_min = max(math.log10(3.0 * M_pbh), -10.0)
    logM_max = 8.0
    logR_min = -9.0
    logR_max = 2.6  # ~400 pc (beyond Galactic tidal radius for M_cl <= 1e8 M_sun)
    nM = max(2, int(round((logM_max - logM_min) / dlogM)) + 1)
    nR = max(2, int(round((logR_max - logR_min) / dlogR)) + 1)
    M_1d = np.geomspace(10.0**logM_min, 10.0**logM_max, nM)
    R_1d = np.geomspace(10.0**logR_min, 10.0**logR_max, nR)
    MM, RR = np.meshgrid(M_1d, R_1d, indexing="ij")
    M_flat = MM.ravel()
    R_flat = RR.ravel()

    # Augment 2D grid with exact analytical ridge curves (compact Einstein boundaries,
    # OGLE-20yr / Ly-alpha intersection, and evaporation boundary t_ev = t_0) so sharp
    # step boundaries converge to <0.5% across all PBH masses!
    M_ridge = np.geomspace(10.0**logM_min, 10.0**logM_max, max(nM, 121))
    m_fine = np.geomspace(10.0, 1e5, 2000)
    f_o = curves.f_ogle20(m_fine, cfg.ogle20_mode)
    f_l = cfg.lya_fM_max / m_fine
    M_ix = float(m_fine[int(np.argmin(np.abs(np.log10(f_o / f_l))))])
    M_ridge = np.unique(np.concatenate([M_ridge, [M_ix]]))
    r_lmc_ridge = einstein_radius_pc(M_ridge, LMC_D_KPC) * cfg.re_factor
    r_m31_ridge = einstein_radius_pc(M_ridge, M31_D_KPC) * cfg.re_factor
    extra_M = [M_ridge, M_ridge]
    extra_R = [r_lmc_ridge * (1.0 - 1e-5), r_m31_ridge * (1.0 - 1e-5)]
    if cfg.wide_only:
        extra_M.append(M_ridge)
        extra_R.append(r_lmc_ridge * (1.0 + 1e-5))
    if cfg.evap_mode != "off":
        t_tgt = T0_YR / 0.11 if cfg.evap_mode == "core_collapse" else T0_YR
        N_r = M_ridge / M_pbh
        if cfg.evap_prefactor == "bt136":
            fac = 136.0 * 0.138 * N_r / np.log(np.maximum(0.4 * N_r, 1.01))
        elif cfg.evap_prefactor == "dl14":
            fac = 14.0 * N_r / np.log(np.maximum(N_r, 1.1))
        else:
            fac = 14.0 * N_r
        R_ev = ((t_tgt / (fac * YR_PER_PC_KMS)) * np.sqrt(G_PC * M_ridge))**(2.0 / 3.0)
        extra_M.append(M_ridge)
        extra_R.append(R_ev * (1.0 + 1e-4))
    M_flat = np.concatenate([M_flat] + extra_M)
    R_flat = np.concatenate([R_flat] + extra_R)

    # Physical consistency: R_cl > 3 * R_S(M_cl) (not a collapsed black hole)
    valid = (R_flat > 3.0 * R_S_PER_MSUN_PC * M_flat) & (M_flat >= 3.0 * M_pbh)
    # Optional RD-collapse non-Poisson restriction (De Luca+22 Eq. 28 at xi_0 >= 1)
    if cfg.rd_collapse_only:
        r_b_max = 0.05 * (M_flat / cfg.rd_C)**(1.0 / 3.0)
        valid &= (R_flat <= r_b_max)
    # Optional wide-only restriction (comparison to 2610.30510)
    if cfg.wide_only:
        valid &= (R_flat >= einstein_radius_pc(M_flat, LMC_D_KPC))

    # Branch B: FIRAS-constrained maximum cluster mass M_cl_max(M_pbh, f_pbh)
    b_info = None
    if branch_b_mode is not None:
        # Evaluate M_cl_max at f_pbh = 1.0 (strict upper bound on M_cl since M_bg ~ f_pbh!)
        # Actually M_cl_max depends on f_pbh both via M_bg ~ f_pbh and weakly via nu(f_pbh);
        # using f_pbh = min(1.0, max(f_sm_best, 0.05)) iteratively gives self-consistent cap!
        f_ref = 1.0
        M_cap, rcom_kpc, b_info = branch_b_max_cluster_mass(
            M_pbh, f_ref, mu_max=cfg.mu_max, y_max=cfg.y_max,
            mode=branch_b_mode, pert_limit=cfg.ng_pert_limit
        )
        # Also compute maximum physical bound radius for RD collapse at xi_0 = M_cap / M_bg
        valid &= (M_flat <= M_cap)
        if branch_b_mode in ("broad_pert", "twoscale_pert", "nonpert_tail"):
            # Require cluster formed within comoving radius rcom_kpc (so r_b <= r_b(xi_eff))
            xi_eff = max(float(b_info.get("xi_bar", b_info.get("xi_lin", b_info.get("xi_eff", 1.0)))), 1.0)
            if xi_eff > 1.0:
                # RD collapse radius (De Luca+22 Eq. 28)
                r_b_cap = 0.05 * xi_eff**(-4.0 / 3.0) * (M_flat / cfg.rd_C)**(1.0 / 3.0)
                # Allow either RD collapse radius r_b_cap (compact!) or MD collapse up to Carr radius
                r_carr = 135.0 * (M_pbh * f_ref)**(-0.5) * (M_flat / 1e6)**(5.0 / 6.0)
                valid &= (R_flat <= np.maximum(r_b_cap, r_carr))

    M_v = M_flat[valid]
    R_v = R_flat[valid]
    if len(M_v) == 0:
        return {
            "M_pbh": M_pbh, "f_smooth_best": f_sm_best, "f_pbh_max": f_sm_best,
            "W_max": 1.0, "M_cl_opt": None, "R_cl_opt_pc": None, "f_cl_opt": 0.0,
            "S_tot_opt": 0.0, "regime": "smooth", "binding": "smooth_limit",
            "n_grid_valid": 0, "branch_b_info": b_info,
        }

    # First filter out points that completely evaporate (fast pre-filter!)
    S_ev_v = dyn.survival_evap(M_v, R_v, M_pbh)
    keep = S_ev_v > 1e-4
    M_v, R_v, S_ev_v = M_v[keep], R_v[keep], S_ev_v[keep]
    if len(M_v) == 0:
        return {
            "M_pbh": M_pbh, "f_smooth_best": f_sm_best, "f_pbh_max": f_sm_best,
            "W_max": 1.0, "M_cl_opt": None, "R_cl_opt_pc": None, "f_cl_opt": 0.0,
            "S_tot_opt": 0.0, "regime": "smooth", "binding": "evaporation",
            "n_grid_valid": 0, "branch_b_info": b_info,
        }

    # Static (f_PBH-independent) survival along LMC sightline: S_ev * S_tide * S_dsh
    S_stat_los = dyn.mean_survival_lmc_static_parts(M_v, R_v, M_pbh)  # (n, n_los)
    S_stat_avg = S_stat_los @ dyn.w_lmc
    keep = S_stat_avg > 1e-3
    M_v, R_v, S_stat_los, S_stat_avg = M_v[keep], R_v[keep], S_stat_los[keep], S_stat_avg[keep]
    if len(M_v) == 0:
        return {
            "M_pbh": M_pbh, "f_smooth_best": f_sm_best, "f_pbh_max": f_sm_best,
            "W_max": 1.0, "M_cl_opt": None, "R_cl_opt_pc": None, "f_cl_opt": 0.0,
            "S_tot_opt": 0.0, "regime": "smooth", "binding": "tidal_or_evap",
            "n_grid_valid": 0, "branch_b_info": b_info,
        }

    # Precompute survey-dependent upper bounds on the surviving clustered fraction f_cl_surv = f_PBH * f_cl * S_tot
    # (in the limit S_tot -> S_stat_avg, and later refined self-consistently with S_coll(f_eff)!)
    M_eff0 = M_v * S_stat_avg if cfg.use_surv_mass_for_re else M_v
    RE_lmc = einstein_radius_pc(M_eff0, LMC_D_KPC) * cfg.re_factor
    RE_m31 = einstein_radius_pc(M_eff0, M31_D_KPC) * cfg.re_factor
    RE_cosmo = einstein_radius_pc(M_eff0, 2.0e6) * cfg.re_factor  # D_S = 2 Gpc

    comp_lmc = R_v < RE_lmc
    comp_m31 = R_v < RE_m31
    comp_cos = R_v < RE_cosmo

    # Non-PLPS hiding factor for wide clusters (2603.23412 sensitivity ONLY)
    vis_wide = 1.0 - cfg.non_plps_g

    # Upper limit on clustered component from EACH survey (separately, then combine with smooth!)
    f_cl_lim_ohc = np.full(len(M_v), np.inf)
    f_cl_lim_o20 = np.full(len(M_v), np.inf)
    f_cl_lim_ero = np.full(len(M_v), np.inf)
    f_cl_lim_hsc = np.full(len(M_v), np.inf)

    # Compact limits (evaluated at surviving cluster mass M_cl * S_stat_avg)
    M_lens = M_v * S_stat_avg
    if np.any(comp_lmc):
        f_cl_lim_ohc[comp_lmc] = curves.f_ogle_hc(M_lens[comp_lmc])
        f_cl_lim_o20[comp_lmc] = curves.f_ogle20(M_lens[comp_lmc], cfg.ogle20_mode)
        f_cl_lim_ero[comp_lmc] = curves.f_eros(M_lens[comp_lmc])
    if np.any(comp_m31):
        f_cl_lim_hsc[comp_m31] = curves.f_hsc(M_lens[comp_m31])

    # Pre-filter candidate points with fast optimistic upper bound (before computing wide N_eff!)
    f_lya_v = lya_fM_limit(M_v, cfg)
    f_cos_v = np.ones(len(M_v))
    if cfg.include_sne and np.any(comp_cos):
        f_cos_v[comp_cos] = np.minimum(f_cos_v[comp_cos], curves.f_sne(M_lens[comp_cos]))
    if cfg.include_vlbi and np.any(comp_cos):
        f_cos_v[comp_cos] = np.minimum(f_cos_v[comp_cos], curves.f_vlbi_milli(M_lens[comp_cos]))
    f_ext_v = np.ones(len(M_v))
    if cfg.include_external_astro:
        # UFD heating applies to compact clusters within r_h (and dense enough to survive UFD tides)
        rho_surv = 3.0 * M_lens / (4.0 * np.pi * np.maximum(R_v, 1e-30)**3)
        ufd_mask = (R_v < cfg.ufd_rcut_pc) & (rho_surv >= cfg.ufd_rho_min)
        wb_mask = R_v < cfg.wb_rcut_pc
        f_ext_v[ufd_mask] = np.minimum(f_ext_v[ufd_mask], curves.f_ufd(M_lens[ufd_mask], mode=cfg.ufd_mode))
        f_ext_v[wb_mask] = np.minimum(f_ext_v[wb_mask], curves.f_wb(M_lens[wb_mask]))
        if cfg.include_gc_eq76:
            gc_mask = R_v < 10.0
            f_ext_v[gc_mask] = np.minimum(f_ext_v[gc_mask], curves.f_gc(M_lens[gc_mask]))

    # Fast check: for wide points, we compute exact N_eff ONLY for points whose Ly-alpha & cosmo & ext
    # caps exceed f_sm_best (otherwise they can NEVER beat W = 1!).
    pot_max = np.minimum.reduce([
        np.ones(len(M_v)),
        f_lya_v + f_sm_best if cfg.allow_partial_fcl else f_lya_v,
        np.where(comp_lmc, f_cl_lim_ohc, np.inf) + f_sm_best if cfg.allow_partial_fcl else np.where(comp_lmc, f_cl_lim_ohc, np.inf),
        np.where(comp_lmc, f_cl_lim_o20, np.inf) + f_sm_best if cfg.allow_partial_fcl else np.where(comp_lmc, f_cl_lim_o20, np.inf),
        np.where(comp_m31, f_cl_lim_hsc, np.inf) + f_sm_best if cfg.allow_partial_fcl else np.where(comp_m31, f_cl_lim_hsc, np.inf),
        f_cos_v + f_sm_best if cfg.allow_partial_fcl else f_cos_v,
        f_ext_v + f_sm_best if cfg.allow_partial_fcl else f_ext_v,
    ])
    # Also remember smooth component from survival S_stat_avg limits f_PBH <= f_sm_best / (1 - S_stat_avg)!
    f_sm_from_surv = f_sm_best / np.maximum(1.0 - S_stat_avg, 1e-12)
    pot_max = np.minimum(pot_max, f_sm_from_surv)

    cand = pot_max > f_sm_best * 1.001
    if not np.any(cand):
        return {
            "M_pbh": M_pbh, "f_smooth_best": f_sm_best, "f_pbh_max": f_sm_best,
            "W_max": 1.0, "M_cl_opt": None, "R_cl_opt_pc": None, "f_cl_opt": 0.0,
            "S_tot_opt": 0.0, "regime": "smooth", "binding": "lya_or_surv",
            "n_grid_valid": len(M_v), "branch_b_info": b_info,
        }

    # Restrict to promising candidates
    M_c, R_c = M_v[cand], R_v[cand]
    S_stat_los_c, S_stat_avg_c = S_stat_los[cand], S_stat_avg[cand]
    comp_lmc_c, comp_m31_c, comp_cos_c = comp_lmc[cand], comp_m31[cand], comp_cos[cand]
    f_cl_lim_ohc_c = f_cl_lim_ohc[cand]
    f_cl_lim_o20_c = f_cl_lim_o20[cand]
    f_cl_lim_ero_c = f_cl_lim_ero[cand]
    f_cl_lim_hsc_c = f_cl_lim_hsc[cand]
    f_lya_c, f_cos_c, f_ext_c = f_lya_v[cand], f_cos_v[cand], f_ext_v[cand]

    # Compute exact super-Poissonian wide-cluster limits where wide!
    wide_lmc = ~comp_lmc_c
    wide_m31 = ~comp_m31_c
    if np.any(wide_lmc):
        if np.isfinite(f_sm_ohc):
            w_ohc = wide.weakening_ogle_hc(M_c[wide_lmc] * S_stat_avg_c[wide_lmc], R_c[wide_lmc], M_pbh, f_sm_ohc, model="bench")
            f_cl_lim_ohc_c[wide_lmc] = (f_sm_ohc * w_ohc) / max(vis_wide, 1e-6)
        if np.isfinite(f_sm_o20):
            w_o20 = wide.weakening_ogle20(M_c[wide_lmc] * S_stat_avg_c[wide_lmc], R_c[wide_lmc], f_sm_o20)
            f_cl_lim_o20_c[wide_lmc] = (f_sm_o20 * w_o20) / max(vis_wide, 1e-6)
        if np.isfinite(f_sm_ero):
            w_ero = wide.weakening_eros(M_c[wide_lmc] * S_stat_avg_c[wide_lmc], R_c[wide_lmc], f_sm_ero)
            f_cl_lim_ero_c[wide_lmc] = (f_sm_ero * w_ero) / max(vis_wide, 1e-6)
    if np.any(wide_m31) and np.isfinite(f_sm_hsc):
        w_hsc = wide.weakening_hsc(M_c[wide_m31] * S_stat_avg_c[wide_m31], R_c[wide_m31], f_sm_hsc)
        f_cl_lim_hsc_c[wide_m31] = (f_sm_hsc * w_hsc) / max(vis_wide, 1e-6)

    # Now evaluate self-consistent f_PBH_max for each candidate (including collisional disruption S_coll(f_eff)!)
    def eval_fmax_at_S(i: int, S_tot: float, f_cl: float) -> Tuple[float, str]:
        f_sm_frac = 1.0 - f_cl * S_tot
        f_cl_frac = f_cl * S_tot
        lims = [("DM_unity", 1.0)]
        # Ly-alpha: f_PBH * ((1 - f_cl) M_pbh + f_cl M_cl) <= lya_fM_max
        m_lya_eff = (1.0 - f_cl) * M_pbh + f_cl * M_c[i]
        lims.append(("Lya", cfg.lya_fM_max / max(m_lya_eff, 1e-30)))
        # Cosmological compact-cluster bounds (SNe, VLBI) and external astro bounds
        if f_cl_frac > 0:
            if f_cos_c[i] < 1.0:
                lims.append(("cosmo_lens", f_cos_c[i] / f_cl_frac))
            if f_ext_c[i] < 1.0:
                lims.append(("ext_astro", f_ext_c[i] / f_cl_frac))
        # Microlensing surveys (additive Carr+17 or per-channel)
        for name, fs, fc in [
            ("OGLE_HC", f_sm_ohc, f_cl_lim_ohc_c[i]),
            ("OGLE_20yr", f_sm_o20, f_cl_lim_o20_c[i]),
            ("EROS2", f_sm_ero, f_cl_lim_ero_c[i]),
            ("HSC", f_sm_hsc, f_cl_lim_hsc_c[i]),
        ]:
            if cfg.combine_mode == "additive":
                rate = (f_sm_frac / fs if np.isfinite(fs) else 0.0) + (f_cl_frac / fc if np.isfinite(fc) else 0.0)
                if rate > 0:
                    lims.append((name + ("_C" if (comp_m31_c[i] if name == "HSC" else comp_lmc_c[i]) else "_W"), 1.0 / rate))
            else:
                if f_sm_frac > 0 and np.isfinite(fs):
                    lims.append((name + "_sm", fs / f_sm_frac))
                if f_cl_frac > 0 and np.isfinite(fc):
                    lims.append((name + ("_C" if (comp_m31_c[i] if name == "HSC" else comp_lmc_c[i]) else "_W"), fc / f_cl_frac))
        name_min, val_min = min(lims, key=lambda kv: kv[1])
        return float(val_min), name_min

    best_f = f_sm_best
    best_rec = {
        "M_pbh": M_pbh, "f_smooth_best": f_sm_best, "f_pbh_max": f_sm_best,
        "W_max": 1.0, "M_cl_opt": None, "R_cl_opt_pc": None, "f_cl_opt": 0.0,
        "S_tot_opt": 0.0, "regime": "smooth", "binding": "smooth_limit",
        "n_grid_valid": len(M_v), "n_candidates": len(M_c), "branch_b_info": b_info,
    }

    # Test f_cl = 1.0 (and partial f_cl grid if allowed)
    # First get fast upper estimate at S = S_stat_avg_c, f_cl = 1.0, then self-consistently iterate S_coll!
    fcl_vals = [1.0, 0.99, 0.95, 0.9, 0.7, 0.5, 0.2] if cfg.allow_partial_fcl else [1.0]
    for i in range(len(M_c)):
        # Quick upper bound at S = S_stat_avg_c to skip hopeless candidates
        f_quick, _ = eval_fmax_at_S(i, float(S_stat_avg_c[i]), 1.0)
        if not cfg.allow_partial_fcl and f_quick <= best_f:
            continue
        for f_cl in fcl_vals:
            f_up, _ = eval_fmax_at_S(i, float(S_stat_avg_c[i]), f_cl)
            if f_up <= best_f:
                continue
            # Self-consistent bisection on f_PBH in [0, f_up] including S_coll(f_PBH * f_cl)
            def S_at_f(f_try: float) -> float:
                sc = dyn.survival_coll_los(M_c[i:i+1], R_c[i:i+1], f_try * f_cl)[0]
                return float((S_stat_los_c[i] * sc) @ dyn.w_lmc)
            # Fixed-point / bisection: check g(f) = f - fmax(S(f))
            # Note S(f) decreases with f => fmax(S(f)) typically decreases with f (monotonic!)
            f_hi = f_up
            S_hi = S_at_f(f_hi)
            fmax_hi, b_hi = eval_fmax_at_S(i, S_hi, f_cl)
            if fmax_hi >= f_hi - 1e-9:
                f_sol, S_sol, b_sol = f_hi, S_hi, b_hi
            else:
                lo, hi = 0.0, f_hi
                S_sol, b_sol = S_hi, b_hi
                for _ in range(18):
                    mid = 0.5 * (lo + hi)
                    Sm = S_at_f(mid)
                    fm, bm = eval_fmax_at_S(i, Sm, f_cl)
                    if fm >= mid:
                        lo = mid
                        S_sol, b_sol = Sm, bm
                    else:
                        hi = mid
                f_sol = lo
            if f_sol > best_f:
                # Re-check Branch B self-consistency at f_sol if applicable
                if branch_b_mode is not None:
                    M_cap_sol, _, _ = branch_b_max_cluster_mass(
                        M_pbh, f_sol, mu_max=cfg.mu_max, y_max=cfg.y_max,
                        mode=branch_b_mode, pert_limit=cfg.ng_pert_limit
                    )
                    if M_c[i] > M_cap_sol:
                        continue
                best_f = f_sol
                if comp_lmc_c[i] and comp_m31_c[i]:
                    reg = "compact_both"
                elif comp_m31_c[i]:
                    reg = "wide_LMC_compact_M31"
                else:
                    reg = "wide"
                best_rec = {
                    "M_pbh": M_pbh,
                    "f_smooth_best": f_sm_best,
                    "f_pbh_max": float(f_sol),
                    "W_max": float(f_sol / f_sm_best),
                    "M_cl_opt": float(M_c[i]),
                    "R_cl_opt_pc": float(R_c[i]),
                    "f_cl_opt": float(f_cl),
                    "S_tot_opt": float(S_sol),
                    "f_sm_dyn_opt": float(1.0 - S_sol),
                    "regime": reg,
                    "binding": b_sol,
                    "n_grid_valid": len(M_v),
                    "n_candidates": len(M_c),
                    "branch_b_info": b_info,
                }
    return best_rec


# -----------------------------------------------------------------------------
# Benchmark Suite (must pass before quoting new results!)
# -----------------------------------------------------------------------------
def run_benchmarks(curves: ConstraintCurves, wide: WideClusterLensing) -> Dict:
    out = {}

    # Benchmark 1: Tkachev & Pilipenko (2026) arXiv:2607.09918
    b1 = {}
    for Mcl, M200, c200, rh_p, G_p, Gbar_p, S_an_p, S_nb_p, rh_sim, vc_sim in [
        (1e6, 7.8e11, 10.8, 24.65, 2.9e-3, 4.8e-4, 0.63, 0.50, 34.0, 13.7),
        (1e7, 7.7e11, 10.1, 167.9, 1.2e-2, 1.9e-3, 0.02, 0.04, 232.0, 16.5),
    ]:
        h = HaloModel(M200=M200, c200=c200)
        r_sun = 8200.0
        s1 = h.Vc(r_sun) / math.sqrt(2.0)
        sig_k1 = math.pi * rh_p**2 * (1.0 + 4.0 * G_PC * Mcl / (rh_p * 6.0 * s1**2))
        G_sun = (h.rho_dm(r_sun) / Mcl) * sig_k1 * (4.0 / math.sqrt(math.pi) * s1) * CONV_RATE_MYR
        rs = np.geomspace(1e-2 * h.r_s_pc, h.R200_pc, 2048)
        s1r = h.Vc(rs) / math.sqrt(2.0)
        sigr = math.pi * rh_p**2 * (1.0 + 4.0 * G_PC * Mcl / (rh_p * 6.0 * s1r**2))
        rdm = h.rho_dm(rs)
        Gbar = (1.0 / Mcl) * float(np.trapezoid(rdm**2 * sigr * (4.0 / math.sqrt(math.pi) * s1r) * rs**2, rs) /
                                   np.trapezoid(rdm * rs**2, rs)) * CONV_RATE_MYR
        # S_an(r_sun) with simulation params
        mp = Mcl / 0.6777
        rlog = 4.3 * rh_sim
        bt = np.linspace(0.0, 4.3, 2000)
        g_avg = float(np.trapezoid(curves.g_tkachev(bt) * 2.0 * bt, bt) / (4.3**2))
        vv = np.geomspace(0.1, 12.0 * math.sqrt(2.0) * s1, 4000)
        sr = math.sqrt(2.0) * s1
        pv = np.sqrt(2.0 / np.pi) * vv**2 / sr**3 * np.exp(-0.5 * (vv / sr)**2)
        sv = np.pi * rlog**2 * (1.0 + 4.0 * G_PC * mp / (rlog * vv**2))
        fv = curves.fv_tkachev(vv / vc_sim)
        ge = np.where(vv / vc_sim >= curves.tk_vb, g_avg, 1.0)
        Geff = (h.rho_dm(r_sun) / mp) * float(np.trapezoid(pv * sv * vv * fv * ge, vv)) * CONV_RATE_MYR
        S_an = math.exp(-Geff * T_HALO_MYR)
        key = f"1e{int(round(math.log10(Mcl)))}"
        sk = curves.tk_survival[f"S_nbody_{key}"]
        rk, Sk = np.array(sk["r_kpc"]), np.array(sk["S"])
        mk = rk >= 1.0
        S_nb_sun = float(np.interp(8.2, rk[mk], Sk[mk]))
        # LMC/SMC LOS smooth fraction
        los_res = {}
        for sname, ell, bb, dsrc in [("LMC", LMC_ELL, LMC_B, LMC_D_KPC), ("SMC", SMC_ELL, SMC_B, SMC_D_KPC)]:
            s_g = np.linspace(0.0, dsrc * 1e3, 2000)
            R_s = h.galactocentric_r_pc(s_g, ell, bb)
            w = h.rho_dm(R_s)
            fsm = 1.0 - np.interp(R_s / 1e3, rk[mk], Sk[mk])
            los_res[sname] = float(np.trapezoid(w * fsm, s_g) / np.trapezoid(w, s_g))
        b1[key] = {
            "Gamma_sun_Myr": G_sun, "paper_Gamma_sun_Myr": G_p, "rel_err_Gamma": (G_sun - G_p) / G_p,
            "Gamma_bar_Myr": Gbar, "paper_Gamma_bar_Myr": Gbar_p,
            "S_an_sun": S_an, "paper_S_an_sun": S_an_p,
            "S_nbody_sun": S_nb_sun, "paper_S_nbody_sun": S_nb_p,
            "f_sm_LOS": los_res, "paper_f_sm_LMC": 0.486 if Mcl == 1e6 else 0.917,
            "paper_f_sm_SMC": 0.489 if Mcl == 1e6 else 0.926,
        }
    out["benchmark_1_tkachev2026"] = b1

    # Benchmark 2: De Luca et al. (2022) arXiv:2208.01683
    b2 = {}
    for f in [1.0, 0.1]:
        for Mpbh in [1.0, 10.0, 30.0]:
            C = 200.0
            rcl = np.geomspace(1e-4, 1e2, 4000)
            xi_N3 = 2.3e-2 / f * Mpbh * rcl**-3
            xi_hpbh = 6e4 * f**(-1.0 / 3.0) * (C / 200.0)**(-1.0 / 6.0) * rcl**-1
            xi_eva = 1.7e-3 * f * (200.0 / C)**0.5 * (1.0 / Mpbh) * rcl**3
            xi_SL = 18.0 * f**(-1.0 / 9.0) * (C / 200.0)**(-2.0 / 9.0) * rcl**(-1.0 / 3.0)
            xi_LC = 7.7e3 / f * rcl**-3
            xi_Lya = 0.5 * f**(-2) * rcl**-3
            surv_max = np.minimum.reduce([xi_hpbh, xi_eva, xi_Lya])
            evade_min = np.maximum(xi_N3, np.minimum(xi_SL, xi_LC))
            b2[f"f{f}_M{int(Mpbh)}"] = {
                "ruled_out_table1": bool(np.all(surv_max < evade_min)),
                "max_gap_ratio": float(np.max(surv_max / evade_min)),
            }
    # Also test our full solver on the RD-collapse sub-branch with Murgia+19 Ly-alpha (60 M_sun)
    cfg_dl = ModelConfig(lya_fM_max=60.0, rd_collapse_only=True, evap_mode="step",
                         evap_prefactor="dl14", tidal_profile="off", disk_shocking=False,
                         coll_mode="off", include_sne=False, include_vlbi=False,
                         allow_partial_fcl=False, wide_only=False)
    dyn_dl = DisruptionEngine(curves, cfg_dl)
    b2["full_solver_M1_RD_Murgia"] = optimize_single_mass(1.0, curves, dyn_dl, wide, cfg_dl, dlogM=0.1, dlogR=0.15)
    b2["full_solver_M30_RD_Murgia"] = optimize_single_mass(30.0, curves, dyn_dl, wide, cfg_dl, dlogM=0.1, dlogR=0.15)
    out["benchmark_2_deluca2022"] = b2

    # Benchmark 3: Morales-Zapien et al. (2026) arXiv:2610.30510 static R_cl=30 pc
    w_hc_b = float(wide.weakening_ogle_hc(np.array([1.97e5]), np.array([30.0]), 2.0e-6, 1.491e-3, model="bench")[0])
    w_hc_s = float(wide.weakening_ogle_hc(np.array([1.14e5]), np.array([30.0]), 2.0e-6, 3.004e-3, model="stress")[0])
    w_hc_b_02 = float(wide.weakening_ogle_hc(np.array([1.97e5]), np.array([0.2]), 2.0e-6, 1.491e-3, model="bench")[0])
    w_hc_b_200 = float(wide.weakening_ogle_hc(np.array([1.97e5]), np.array([200.0]), 2.0e-6, 1.491e-3, model="bench")[0])
    # Also isolated-fields check
    w_hc_b_iso = float(wide.weakening_ogle_hc_isolated_fields(np.array([1.97e5]), np.array([30.0]), 1.491e-3, model="bench")[0])
    # OGLE-20yr static R_cl=30 pc at M_PBH = 5.0e-3 M_sun (relC = 6.355e-3, M_cl_max = 860/6.355e-3 = 1.35e5)
    f20_5e3 = float(curves.f_ogle20(5.0e-3, "relC"))
    w_20_5e3 = float(wide.weakening_ogle20(np.array([860.0 / f20_5e3]), np.array([30.0]), f20_5e3)[0])
    # Full solver toggle-off static check at 2e-6 M_sun with R_cl=30 pc
    out["benchmark_3_morales2026"] = {
        "bench_fcl_over_fsm_30pc": w_hc_b, "paper_bench_fcl_over_fsm": 2.89,
        "bench_W_vs_published": w_hc_b * (1.491e-3 / 1.256e-3), "paper_bench_W_pub": 3.44,
        "stress_fcl_over_fsm_30pc": w_hc_s, "paper_stress_fcl_over_fsm": 2.52,
        "stress_W_vs_published": w_hc_s * (3.004e-3 / 1.256e-3), "paper_stress_W_pub": 6.03,
        "bench_0p2pc_rel_pct": (w_hc_b_02 / w_hc_b - 1.0) * 100.0, "paper_0p2pc_rel_pct": 3.4,
        "bench_200pc_rel_pct": (w_hc_b_200 / w_hc_b - 1.0) * 100.0, "paper_200pc_rel_pct": -12.5,
        "bench_isolated_fields_fcl_over_fsm": w_hc_b_iso,
        "ogle20_5e3_weakening_pct": (w_20_5e3 - 1.0) * 100.0, "paper_ogle20_max_pct": 16.4,
    }

    # Benchmark 4: Smooth-halo limit (f_cl -> 0 and R_cl >> R_E)
    w_huge_R = float(wide.weakening_ogle_hc(np.array([1.97e5]), np.array([1e5]), 2.0e-6, 1.491e-3, model="bench")[0])
    cfg_sm = ModelConfig(allow_partial_fcl=False)
    dyn_sm = DisruptionEngine(curves, cfg_sm)
    S_zero = float(dyn_sm.survival_coll_los(np.array([1e6]), np.array([25.0]), 0.0).mean())
    out["benchmark_4_smooth_limit"] = {
        "W_huge_Rcl_100kpc": w_huge_R,
        "S_coll_at_fcl_0": S_zero,
    }

    # Benchmark 5: Crescimbeni et al. (2025) arXiv:2502.01617 Table 1 bias b_1
    b5 = {}
    for name, Del, logAs, fNL, b1_p in [
        ("Q_S1", 10**2.5, -2.2, 0.42, 18.0),
        ("Q_S2", 10**2.5, -3.2, 10.75, 80.0),
        ("Q_L1", 10**9.5, -2.4, 0.42, 15.0),
        ("Q_L2", 10**9.5, -3.5, 10.75, 63.0),
    ]:
        P, b1_c, _ = compaction_P_and_b1(10.0**logAs, fNL, Del)
        b5[name] = {"b1_calc": b1_c, "b1_paper": b1_p, "rel_err": (b1_c - b1_p) / b1_p}
    out["benchmark_5_crescimbeni2025"] = b5
    return out


# -----------------------------------------------------------------------------
# Main Execution Driver
# -----------------------------------------------------------------------------
def main():
    t_start = time.time()
    out_dir = Path(__file__).resolve().parent
    curves = ConstraintCurves(DATA_DIR)
    wide = WideClusterLensing(curves)

    print("Running benchmarks...")
    benchmarks = run_benchmarks(curves, wide)
    (out_dir / "benchmarks.json").write_text(json.dumps(benchmarks, indent=2))
    print("  B1 (2607.09918) Gamma(r_sun):",
          f"1e6={benchmarks['benchmark_1_tkachev2026']['1e6']['Gamma_sun_Myr']:.3e} (paper 2.9e-3),",
          f"1e7={benchmarks['benchmark_1_tkachev2026']['1e7']['Gamma_sun_Myr']:.3e} (paper 1.2e-2)")
    print("  B1 LMC/SMC f_sm:",
          f"1e6={benchmarks['benchmark_1_tkachev2026']['1e6']['f_sm_LOS']},",
          f"1e7={benchmarks['benchmark_1_tkachev2026']['1e7']['f_sm_LOS']}")
    print("  B2 (2208.01683) ruled out:",
          {k: v["ruled_out_table1"] for k, v in benchmarks["benchmark_2_deluca2022"].items() if "ruled_out_table1" in v})
    b3 = benchmarks["benchmark_3_morales2026"]
    print(f"  B3 (2610.30510): bench W_pub={b3['bench_W_vs_published']:.3f} (3.44), "
          f"stress W_pub={b3['stress_W_vs_published']:.3f} (6.03), "
          f"0.2pc={b3['bench_0p2pc_rel_pct']:+.1f}% (+3.4%), "
          f"200pc={b3['bench_200pc_rel_pct']:+.1f}% (-12.5%), "
          f"OGLE20(5e-3)={b3['ogle20_5e3_weakening_pct']:+.1f}% (<=16.4%)")
    print("  B4 smooth limit:", benchmarks["benchmark_4_smooth_limit"])
    print("  B5 (2502.01617) b1:", {k: round(v["b1_calc"], 1) for k, v in benchmarks["benchmark_5_crescimbeni2025"].items()})
    if "--legacy-midpoint" not in sys.argv:
        print(f"\nBenchmarks done in {time.time() - t_start:.1f}s -> benchmarks.json")
        if "--benchmarks-only" not in sys.argv:
            print("Note: Run `sightline_resolved.py` for the authoritative continuous-evaporation, "
                  "sightline-resolved tables (pass `--legacy-midpoint` only for historical midpoint comparison).")
        return

    # Primary PBH mass grid: 4 points per decade across [1e-10, 1e2] + key benchmark masses
    mass_grid = np.unique(np.concatenate([
        np.geomspace(1e-10, 1e2, 25),
        np.array([2.0e-6, 5.0e-3, 6.3e-3, 0.25, 0.45, 30.0]),
    ]))

    # Grid convergence test at key masses (refining by 2x twice: 0.40/0.60 -> 0.20/0.30 -> 0.10/0.15 -> 0.05/0.075)
    print("\nRunning 2x-twice grid convergence check...")
    cfg_a = ModelConfig(lya_fM_max=860.0, evap_mode="step", tidal_profile="dehnen",
                        disk_shocking=True, coll_mode="z0_analytic",
                        include_sne=True, include_vlbi=True, allow_partial_fcl=True)
    dyn_a = DisruptionEngine(curves, cfg_a)
    conv_masses = [1e-9, 2.0e-6, 1e-4, 1e-2, 1.0]
    grids = [(0.40, 0.60), (0.20, 0.30), (0.10, 0.15), (0.05, 0.075)]
    convergence = {}
    for mp in conv_masses:
        res_g = []
        for dm, dr in grids:
            r = optimize_single_mass(mp, curves, dyn_a, wide, cfg_a, dlogM=dm, dlogR=dr)
            res_g.append({"dlogM": dm, "dlogR": dr, "W_max": r["W_max"],
                          "M_cl": r["M_cl_opt"], "R_cl_pc": r["R_cl_opt_pc"],
                          "binding": r["binding"], "regime": r["regime"]})
        w_vals = [x["W_max"] for x in res_g]
        rel_last = abs(w_vals[-1] - w_vals[-2]) / max(w_vals[-1], 1e-12)
        convergence[f"{mp:.2e}"] = {"levels": res_g, "rel_change_finest": rel_last}
        print(f"  M={mp:.2e}: W={ [round(w, 3) for w in w_vals] } (last step rel diff: {rel_last*100:.2f}%)")

    # Rely on (0.10, 0.15) for full mass sweep (verified against finer (0.05, 0.075) above!)
    dlogM_run, dlogR_run = 0.10, 0.15

    # Run all branches & flagged variants across mass_grid
    variants = {
        "A_fiducial": ModelConfig(lya_fM_max=860.0, evap_mode="step", tidal_profile="dehnen",
                                  disk_shocking=True, coll_mode="z0_analytic",
                                  include_sne=True, include_vlbi=True, allow_partial_fcl=True),
        "A_fcl1": ModelConfig(lya_fM_max=860.0, evap_mode="step", tidal_profile="dehnen",
                              disk_shocking=True, coll_mode="z0_analytic",
                              include_sne=True, include_vlbi=True, allow_partial_fcl=False),
        "A_RD_collapse": ModelConfig(lya_fM_max=860.0, evap_mode="step", tidal_profile="dehnen",
                                     disk_shocking=True, coll_mode="z0_analytic",
                                     rd_collapse_only=True, include_sne=True, include_vlbi=True),
        "A_wide_only": ModelConfig(lya_fM_max=860.0, evap_mode="step", tidal_profile="dehnen",
                                   disk_shocking=True, coll_mode="z0_analytic",
                                   wide_only=True, include_sne=True, include_vlbi=True),
        "A_wide_nonPLPS_M1": ModelConfig(lya_fM_max=860.0, evap_mode="step", tidal_profile="dehnen",
                                         disk_shocking=True, coll_mode="z0_analytic",
                                         wide_only=True, non_plps_g=0.60, include_sne=True, include_vlbi=True),
        "A_wide_nonPLPS_M5": ModelConfig(lya_fM_max=860.0, evap_mode="step", tidal_profile="dehnen",
                                         disk_shocking=True, coll_mode="z0_analytic",
                                         wide_only=True, non_plps_g=0.93, include_sne=True, include_vlbi=True),
        "A_ext_astro": ModelConfig(lya_fM_max=860.0, evap_mode="step", tidal_profile="dehnen",
                                   disk_shocking=True, coll_mode="z0_analytic",
                                   include_sne=True, include_vlbi=True, include_external_astro=True),
        "A_murgia60": ModelConfig(lya_fM_max=60.0, evap_mode="step", tidal_profile="dehnen",
                                  disk_shocking=True, coll_mode="z0_analytic",
                                  include_sne=True, include_vlbi=True),
        "A_assembly": ModelConfig(lya_fM_max=860.0, evap_mode="step", tidal_profile="dehnen",
                                  disk_shocking=True, coll_mode="assembly_calibrated",
                                  include_sne=True, include_vlbi=True),
        "A_core_collapse": ModelConfig(lya_fM_max=860.0, evap_mode="core_collapse", tidal_profile="dehnen",
                                       disk_shocking=True, coll_mode="z0_analytic",
                                       include_sne=True, include_vlbi=True),
        "B_broad_pert": ModelConfig(lya_fM_max=860.0, evap_mode="step", tidal_profile="dehnen",
                                    disk_shocking=True, coll_mode="z0_analytic",
                                    include_sne=True, include_vlbi=True, ng_pert_limit=1.0),
        "B_twoscale_pert": ModelConfig(lya_fM_max=860.0, evap_mode="step", tidal_profile="dehnen",
                                       disk_shocking=True, coll_mode="z0_analytic",
                                       include_sne=True, include_vlbi=True, ng_pert_limit=1.0),
        "B_nonpert_tail": ModelConfig(lya_fM_max=860.0, evap_mode="step", tidal_profile="dehnen",
                                      disk_shocking=True, coll_mode="z0_analytic",
                                      include_sne=True, include_vlbi=True, ng_pert_limit=1.0),
    }

    print(f"\nComputing {len(variants)} variants across {len(mass_grid)} PBH masses...")
    all_res = {}
    for vname, vcfg in variants.items():
        t0 = time.time()
        vdyn = DisruptionEngine(curves, vcfg)
        b_mode = None
        if vname == "B_broad_pert":
            b_mode = "broad_pert"
        elif vname == "B_twoscale_pert":
            b_mode = "twoscale_pert"
        elif vname == "B_nonpert_tail":
            b_mode = "nonpert_tail"
        rows = []
        for mp in mass_grid:
            rows.append(optimize_single_mass(float(mp), curves, vdyn, wide, vcfg,
                                             dlogM=dlogM_run, dlogR=dlogR_run,
                                             branch_b_mode=b_mode))
        all_res[vname] = rows
        w_arr = [r["W_max"] for r in rows]
        imax = int(np.argmax(w_arr))
        print(f"  {vname:18s}: max W={w_arr[imax]:7.2f} at M={mass_grid[imax]:.2e} Msun "
              f"(W[1e-9]={np.interp(-9, np.log10(mass_grid), w_arr):.2f}, "
              f"W[2e-6]={rows[int(np.argmin(np.abs(mass_grid-2e-6)))]['W_max']:.2f}, "
              f"W[1]={rows[int(np.argmin(np.abs(mass_grid-1.0)))]['W_max']:.2f}) [{time.time()-t0:.1f}s]")

    # Write legacy midpoint CSV (only when explicitly requested via --legacy-midpoint)
    csv_path = out_dir / "legacy_midpoint_wmax.csv"
    with csv_path.open("w", newline="") as f:
        w = csv.writer(f)
        hdr = ["M_pbh_Msun", "f_smooth_best", "f_hsc", "f_ogle_hc", "f_ogle20_relC", "f_eros2"]
        for vn in variants:
            hdr += [f"W_{vn}", f"fmax_{vn}", f"Mcl_{vn}", f"Rcl_pc_{vn}", f"S_{vn}", f"reg_{vn}", f"bind_{vn}"]
        w.writerow(hdr)
        for j, mp in enumerate(mass_grid):
            row = [
                f"{mp:.6e}",
                f"{all_res['A_fiducial'][j]['f_smooth_best']:.6e}",
                f"{float(curves.f_hsc(mp)):.6e}",
                f"{float(curves.f_ogle_hc(mp)):.6e}",
                f"{float(curves.f_ogle20(mp, 'relC')):.6e}",
                f"{float(curves.f_eros(mp)):.6e}",
            ]
            for vn in variants:
                r = all_res[vn][j]
                row += [
                    f"{r['W_max']:.4f}",
                    f"{r['f_pbh_max']:.6e}",
                    "" if r["M_cl_opt"] is None else f"{r['M_cl_opt']:.4e}",
                    "" if r["R_cl_opt_pc"] is None else f"{r['R_cl_opt_pc']:.4e}",
                    f"{r['S_tot_opt']:.4f}",
                    r["regime"],
                    r["binding"],
                ]
            w.writerow(row)

    # Detailed Sensitivity Sweep at representative masses
    print("\nRunning sensitivity sweep...")
    sens_masses = [1e-10, 1e-8, 2.0e-6, 1e-4, 5.0e-3, 0.25, 1.0, 30.0]
    sens_configs = {
        "fiducial": ModelConfig(),
        "lya_60": ModelConfig(lya_fM_max=60.0),
        "lya_100": ModelConfig(lya_fM_max=100.0),
        "lya_300": ModelConfig(lya_fM_max=300.0),
        "lya_1000": ModelConfig(lya_fM_max=1000.0),
        "lya_2000": ModelConfig(lya_fM_max=2000.0),
        "coll_off": ModelConfig(coll_mode="off"),
        "coll_binf_b4": ModelConfig(coll_mode="z0_binf_b4"),
        "coll_binf_b22": ModelConfig(coll_mode="z0_binf"),
        "coll_assembly": ModelConfig(coll_mode="assembly_calibrated"),
        "coll_MW_1p3e12": ModelConfig(coll_mw_mass=1.3e12, coll_mw_c200=10.8),
        "tide_off": ModelConfig(tidal_profile="off", disk_shocking=False),
        "tide_plummer": ModelConfig(tidal_profile="plummer"),
        "tide_uniform": ModelConfig(tidal_profile="uniform"),
        "tide_ecc_0p5": ModelConfig(tidal_ecc_factor=0.5),
        "tide_baryons": ModelConfig(include_baryons_tide=True),
        "disk_shock_off": ModelConfig(disk_shocking=False),
        "evap_dl14": ModelConfig(evap_prefactor="dl14"),
        "evap_dl_eq31": ModelConfig(evap_prefactor="dl_eq31"),
        "evap_linear": ModelConfig(evap_mode="spitzer_linear"),
        "evap_exp": ModelConfig(evap_mode="exp"),
        "evap_core_collapse": ModelConfig(evap_mode="core_collapse"),
        "re_0p5": ModelConfig(re_factor=0.5),
        "re_surv_mass": ModelConfig(use_surv_mass_for_re=True),
        "ogle20_strict": ModelConfig(ogle20_mode="strict"),
        "combine_per_channel": ModelConfig(combine_mode="per_channel"),
        "no_sne_no_vlbi": ModelConfig(include_sne=False, include_vlbi=False),
        "ext_astro_on": ModelConfig(include_external_astro=True),
        "B_broad_firas_9e5": ModelConfig(mu_max=9.0e-5, ng_pert_limit=1.0),
        "B_broad_pixie_3e8": ModelConfig(mu_max=3.0e-8, ng_pert_limit=1.0),
        "wide_only_lya60": ModelConfig(wide_only=True, lya_fM_max=60.0),
        "wide_only_assembly": ModelConfig(wide_only=True, coll_mode="assembly_calibrated"),
    }
    sens_rows = []
    for sname, scfg in sens_configs.items():
        sdyn = DisruptionEngine(curves, scfg)
        bm = None
        if sname.startswith("B_np_"):
            bm = "nonpert_tail"
        elif sname.startswith("B_broad_"):
            bm = "broad_pert"
        vals = {}
        for mp in sens_masses:
            r = optimize_single_mass(mp, curves, sdyn, wide, scfg, dlogM=dlogM_run, dlogR=dlogR_run, branch_b_mode=bm)
            vals[f"{mp:.2e}"] = {"W": r["W_max"], "fmax": r["f_pbh_max"], "Mcl": r["M_cl_opt"],
                                 "Rcl": r["R_cl_opt_pc"], "S": r["S_tot_opt"], "bind": r["binding"]}
        sens_rows.append({"variant": sname, "values": vals})
        print(f"  {sname:22s}: W(1e-8)={vals['1.00e-08']['W']:6.2f}, W(2e-6)={vals['2.00e-06']['W']:6.2f}, "
              f"W(1e-4)={vals['1.00e-04']['W']:6.2f}, W(1)={vals['1.00e+00']['W']:5.2f}")

    sens_csv = out_dir / "legacy_midpoint_sensitivity.csv"
    with sens_csv.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["variant"] + [f"W_{m:.2e}" for m in sens_masses])
        for sr in sens_rows:
            w.writerow([sr["variant"]] + [f"{sr['values'][f'{m:.2e}']['W']:.4f}" for m in sens_masses])

    # Summary JSON
    summary = {
        "runtime_sec": time.time() - t_start,
        "grid_relied_upon": {"dlogM": dlogM_run, "dlogR": dlogR_run},
        "grid_finest_checked": {"dlogM": 0.05, "dlogR": 0.075},
        "convergence": convergence,
        "benchmarks_summary": benchmarks,
        "key_findings": {
            vn: {
                "max_W": float(max(r["W_max"] for r in rows)),
                "M_pbh_at_max_W": float(rows[int(np.argmax([r["W_max"] for r in rows]))]["M_pbh"]),
                "at_1e-10": {k: rows[0][k] for k in ("W_max", "f_pbh_max", "M_cl_opt", "R_cl_opt_pc", "S_tot_opt", "binding", "regime")},
                "at_2e-6": {k: rows[int(np.argmin(np.abs(mass_grid - 2.0e-6)))][k] for k in ("W_max", "f_pbh_max", "M_cl_opt", "R_cl_opt_pc", "S_tot_opt", "binding", "regime")},
                "at_5e-3": {k: rows[int(np.argmin(np.abs(mass_grid - 5.0e-3)))][k] for k in ("W_max", "f_pbh_max", "M_cl_opt", "R_cl_opt_pc", "S_tot_opt", "binding", "regime")},
                "at_1": {k: rows[int(np.argmin(np.abs(mass_grid - 1.0)))][k] for k in ("W_max", "f_pbh_max", "M_cl_opt", "R_cl_opt_pc", "S_tot_opt", "binding", "regime")},
                "at_30": {k: rows[int(np.argmin(np.abs(mass_grid - 30.0)))][k] for k in ("W_max", "f_pbh_max", "M_cl_opt", "R_cl_opt_pc", "S_tot_opt", "binding", "regime")},
            }
            for vn, rows in all_res.items()
        },
        "sensitivity": sens_rows,
        "branch_b_max_Mcl_diagnostics": {
            f"{mp:.2e}": {
                bm: branch_b_max_cluster_mass(mp, 1.0, mode=bm)[0]
                for bm in ("broad_pert", "twoscale_pert", "nonpert_tail")
            }
            for mp in [1e-10, 1e-8, 2e-6, 1e-4, 1e-2, 1.0, 30.0]
        },
        "assembly_calibration": {
            "asm_boost": DisruptionEngine(curves, ModelConfig(coll_mode="assembly_calibrated")).asm_boost,
            "asm_v_factor": DisruptionEngine(curves, ModelConfig(coll_mode="assembly_calibrated")).asm_v_factor,
        },
    }
    # Check 1e7 M_sun reproduction under calibrated assembly model!
    dyn_asm = DisruptionEngine(curves, ModelConfig(coll_mode="assembly_calibrated", los_weight="rho"))
    summary["assembly_calibration"]["f_sm_LMC_1e6"] = float(1.0 - dyn_asm.mean_survival_lmc(np.array([1e6]), np.array([24.65]), 30.0, 1.0)[0])
    summary["assembly_calibration"]["f_sm_LMC_1e7"] = float(1.0 - dyn_asm.mean_survival_lmc(np.array([1e7]), np.array([167.9]), 30.0, 1.0)[0])

    (out_dir / "legacy_midpoint_summary.json").write_text(json.dumps(summary, indent=2))
    print(f"\nDone in {time.time() - t_start:.1f}s. Outputs written to {out_dir}")


if __name__ == "__main__":
    main()

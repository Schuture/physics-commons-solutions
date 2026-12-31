#!/usr/bin/env python3
"""
PC-004940: All-dark-matter viability in the three PBH mass windows proposed by
Carr et al. (2017) [PRD 96, 023514; arXiv:1705.05567], updated through Dec 2026.

Computes:
  1. First-principles Milky Way halo microlensing optical depth toward the LMC
     (Cautun+2020 NFW approx, Alcock Model S, Jiao+2023 B2/EdJ Einasto, Ou+2024 Einasto).
  2. Calibrated 2D non-linear early two-body + early three-body binary merger-rate
     bounds (Raidal+2019, Hutsi+2021, Andres-Carcasona+2026 arXiv:2605.15749),
     validated against published O4a curves for sigma = 0.6, 1.0, 1.5, and compared
     against the Carr+2017 linear convolution approximation.
  3. High-resolution extended log-normal (M_c, sigma) viability atlas around all
     three Carr+2017 windows (4e-17, 2e-14, 25-100 Msun) across the full 2x2
     (and sub-variant) disputed-input matrix:
       Axis A (stellar survival near 2e-14 Msun):
         A0 = OFF
         A1 = Triangulum II 3sigma (Esser+2025 arXiv:2503.03352)
         A2 = Triangulum II 2sigma (Esser+2025 arXiv:2503.03352; Bondi validated by 2612.13834)
         Plus full Tri II upper-edge (Fig. 7 f=1 cutoff vs hold f=1 to 1e20 g vs
         Appendix E Fig. E.1 binary-capture ratio to 1e20 g and 1e22 g) and lower-edge
         (1e18 g vs 1e17 g Bondi extension) sensitivity matrix.
       Axis B (MW halo model + PBH clustering at 25-100 Msun):
         B0 = Standard (OGLE strict Cautun+20, LVK O4a 2D S1*S2+R3, CMB PR HALO 2403.18895)
         B0_serp = Standard with legacy Serpico+2020 BHL-halo acc.dat
         B1 = Declining MW RC only (OGLE strict Jiao+23, tau ratio verified vs Ou+24)
         B2 = Relaxed OGLE (2509.05400 7x / relaxed HG), maximal cluster S2->0 (R3 floor),
              CMB Conservative spherical (2403.18895)
         B2_nodisk_nodyn = B2 dropping disputed dynamical/astrophysical bounds
              (Eri II, Seg 1, WB, X-ray, SNe, Lya)
         B2_noGW = B2_nodisk_nodyn also dropping early 3-body (extreme clustering upper bound)
  4. Exact boundary-setting constraint attribution, combination-rule comparison
     (independent-max vs Carr+2017 quadrature Eq. 13/20 vs linear sum), pre-2026 baseline
     check (reproducing Carr+2026 arXiv:2601.06024 asteroid window closure),
     analytic & sigma->0 limiting-case tests, and full convergence tables.

Provenance:
  - Baseline tables in ./data/pbhconstraints/ from github.com/vianvask/PBHconstraints
    (MIT License, commit 1999f15033d45f3173acf41b78af61d27437cd75, 2026-12-11).
  - Post-2024 & evaporation-edge updates extracted in ./data/digitized/ from arXiv vector PDFs/PNGs:
    2202.07483 (INTEGRAL/SPI Fig. 3), 2104.03145v2 (CXB Figs. 14 & 4), 2004.00627 (INTEGRAL),
    2612.19331, 2605.15749, 2403.02386, 2403.18895, 2503.03352 (Fig. 7 and Fig. E.1).

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 compute_atlas.py
"""
from __future__ import annotations
import json
import math
import time
from pathlib import Path
import numpy as np
from scipy import special
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

BASE = Path(__file__).resolve().parent
DATA_PBHC = BASE / "data" / "pbhconstraints"
DATA_DIG = BASE / "data" / "digitized"
OUT = BASE / "results"
OUT.mkdir(parents=True, exist_ok=True)

M_SUN_G = 1.98847e33
SIGMA_M = 0.005  # matter density perturbation variance at z_eq (Raidal+19 / Hutsi+21)

# ---------------------------------------------------------------------------
# 1. Load & validate constraint curves (all stored as (log10(M/Msun), log10(f_max)))
# ---------------------------------------------------------------------------
def load_log10_curve(path: Path, linear_input: bool = False) -> tuple[np.ndarray, np.ndarray]:
    arr = np.loadtxt(path)
    if linear_input:
        # OGLEhc.dat is stored in linear (M/Msun, f_PBH) per PBHconstraints.nb
        mask = (arr[:, 0] > 0) & (arr[:, 1] > 0)
        x = np.log10(arr[mask, 0])
        y = np.log10(arr[mask, 1])
    else:
        x, y = arr[:, 0].copy(), arr[:, 1].copy()
    order = np.argsort(x)
    x, y = x[order], y[order]
    # Remove duplicate x keeping tightest (lowest) f_max
    ux, inv = np.unique(np.round(x, 7), return_inverse=True)
    uy = np.array([y[inv == k].min() for k in range(len(ux))])
    return ux, uy


def inv_fmax_on_grid(log10M: np.ndarray, curve: tuple[np.ndarray, np.ndarray],
                     extend_left_const: float | None = None,
                     cap_above_one: bool = False) -> np.ndarray:
    """Return 1/f_max(M) on log10M grid, 0 outside the constraint's valid mass domain."""
    x, y = curve
    out = np.zeros_like(log10M, dtype=float)
    lo = x[0] if extend_left_const is None else extend_left_const
    in_dom = (log10M >= lo) & (log10M <= x[-1])
    if not np.any(in_dom):
        return out
    ly = np.interp(log10M[in_dom], x, y, left=y[0], right=y[-1])
    f = 10.0 ** ly
    if cap_above_one:
        f = np.minimum(f, 1.0)
    out[in_dom] = 1.0 / f
    return out


def load_all_curves() -> dict[str, tuple[np.ndarray, np.ndarray]]:
    c = {}
    # MIT-licensed PBHconstraints tables (excluding *hint* preferred regions)
    for nm in [
        "BBN", "CMB", "EGR", "Voyager", "SUB", "Kepler", "EROS", "MACHO",
        "SNe", "Eridanus", "Segue1", "WB", "Lya", "DynEff", "LSS",
        "LIGOlens", "PlIso", "LyIso", "xray", "acc", "LIGO", "OGLE"
    ]:
        c[nm] = load_log10_curve(DATA_PBHC / f"{nm}.dat")
    c["OGLEhc"] = load_log10_curve(DATA_PBHC / "OGLEhc.dat", linear_input=True)

    # Digitized 2020-2026 updates from arXiv vector PDFs / flood-fill & tracked PNGs
    for nm in [
        "berteaud2022_integral_spi", "berteaud2022_integral_spi_unclipped",
        "iguaz2021_cxb_fPs1_noBG", "laha2020_integral",
        "leane2026_leot_halpha_upper", "leane2026_leot_halpha_lower",
        "esser2025_tri2_2sigma", "esser2025_tri2_3sigma",
        "mroz2024_cautun20_strict", "mroz2024_jiao23_strict",
        "mroz2024_b_relaxed_cautun_I22", "mroz2024_b_relaxed_hg_I22",
        "o4a_resolvable_mono", "o4a_resolvable_sig06_mean",
        "o4a_resolvable_sig10_mean", "o4a_resolvable_sig15_mean",
        "o4a_sgwb_mono",
        "agius2024_cmb_pr", "agius2024_cmb_pr_halo",
        "agius2024_cmb_bhl", "agius2024_cmb_bhl_halo",
        "agius2024_cmb_conservative_sph",
    ]:
        c[nm] = load_log10_curve(DATA_DIG / f"{nm}.dat")

    # Derived Berteaud+2022 evaporation-edge sensitivity curves:
    # (1) Smooth power-law continuations above the unclipped vector endpoint (5.615e17 g, f=1.504)
    xb_u, yb_u = c["berteaud2022_integral_spi_unclipped"]
    sl_b_end = (yb_u[-1] - yb_u[-4]) / (xb_u[-1] - xb_u[-4])
    lm_b_hi = np.linspace(xb_u[-1] + 1e-4, math.log10(1e19 / M_SUN_G), 150)
    c["berteaud2022_spi_pl30"] = (
        np.concatenate([xb_u, lm_b_hi]),
        np.concatenate([yb_u, yb_u[-1] + 3.0 * (lm_b_hi - xb_u[-1])]),
    )
    c["berteaud2022_spi_pl15"] = (
        np.concatenate([xb_u, lm_b_hi]),
        np.concatenate([yb_u, yb_u[-1] + sl_b_end * (lm_b_hi - xb_u[-1])]),
    )
    # (2) +/- 30% local DM density systematic bracket noted in Berteaud+2022 Sec. V (clipped at f<=1)
    def _clip_f1(xv, yv):
        if yv[-1] <= 0.0:
            return xv.copy(), yv.copy()
        k = int(np.where(yv >= 0.0)[0][0])
        frac = (0.0 - yv[k - 1]) / (yv[k] - yv[k - 1])
        return np.concatenate([xv[:k], [xv[k - 1] + frac * (xv[k] - xv[k - 1])]]), np.concatenate([yv[:k], [0.0]])
    c["berteaud2022_spi_lo30pct"] = _clip_f1(xb_u, yb_u + math.log10(1.30))   # 30% looser (higher f_max)
    c["berteaud2022_spi_hi30pct"] = _clip_f1(xb_u, yb_u + math.log10(0.70))   # 30% tighter (lower f_max)
    # (3) Illustrative no-astrophysical-background-modeling SPI bracket shifted in mass to match
    #     Berteaud+2022 Sec. V's quoted f_PBH=1 exclusion at 2.0e17 g (full no-BG curve is not plotted in Fig. 3)
    xb_f1, yb_f1 = c["berteaud2022_integral_spi"]
    c["berteaud2022_spi_nobg_2e17_bracket"] = (
        xb_f1 + (math.log10(2.0e17 / M_SUN_G) - xb_f1[-1]),
        yb_f1.copy(),
    )

    # Derived relaxed OGLE (Hawkins & Garcia-Bellido 2025, arXiv:2509.05400 Sec. 4:
    # factor 7x reduction at 95% CL relative to strict Cautun+20 curve, capped only for reporting)
    x_c, y_c = c["mroz2024_cautun20_strict"]
    c["ogle_gbh25_7x"] = (x_c.copy(), y_c + np.log10(7.0))

    # Derived Triangulum II upper-edge continuation variants using Esser+2025 Fig. E.1
    # (Ratio_single_to_binary.pdf: R_bin(m) = nu_binary(m) / nu_single over [1e18, 1e22] g).
    figE1 = np.loadtxt(DATA_DIG / "esser2025_figE1_nu_ratio.dat")
    lm_E1, r_E1 = figE1[:, 0], figE1[:, 1]
    lm_1e20 = math.log10(1e20 / M_SUN_G)
    for tag, base_nm in [("2sig", "esser2025_tri2_2sigma"), ("3sig", "esser2025_tri2_3sigma")]:
        xt, yt = c[base_nm]
        # 1) Hold f_max = 1 up to 1e20 g (0 above 1e20 g)
        xa_h = np.linspace(xt[-1] + 1e-4, lm_1e20, 40)
        c[f"tri2_{tag}_hold1e20g"] = (np.concatenate([xt, xa_h]), np.concatenate([yt, np.zeros_like(xa_h)]))
        # 2) Continuous Fig. E.1 continuation f(m) = 1.0 * R_bin(m_cross) / R_bin(m) up to 1e20 g
        r_end = float(np.interp(xt[-1], lm_E1, r_E1))
        m20 = (lm_E1 > xt[-1]) & (lm_E1 <= lm_1e20 + 1e-9)
        c[f"tri2_{tag}_figE1_1e20g"] = (np.concatenate([xt, lm_E1[m20]]), np.concatenate([yt, np.log10(r_end / r_E1[m20])]))
        # 3) Continuous Fig. E.1 continuation across full published [1e18, 1e22] g domain
        m22 = lm_E1 > xt[-1]
        c[f"tri2_{tag}_figE1_1e22g"] = (np.concatenate([xt, lm_E1[m22]]), np.concatenate([yt, np.log10(r_end / r_E1[m22])]))
    # Pure Fig. E.1 curves with Esser+2025 Fig. 5 BPL 1-sided CLs (f0 = 0.54 at 2sig, 0.78 at 3sig)
    c["tri2_2sig_pureE1_1e22g"] = (lm_E1.copy(), np.log10(0.54 / r_E1))
    c["tri2_3sig_pureE1_1e22g"] = (lm_E1.copy(), np.log10(0.78 / r_E1))
    # Derived Ou+24 optical-depth-scaled OGLE curve (tau_Ou24 / tau_C20 computed below)
    return c


# ---------------------------------------------------------------------------
# 2. First-principles Milky Way halo microlensing optical depth toward the LMC
# ---------------------------------------------------------------------------
def compute_mw_halo_optical_depths() -> dict:
    G = 4.3009172706e-6  # kpc (km/s)^2 / Msun
    c_kms = 299792.458
    R_sun = 8.122
    D_lmc = 49.6
    l_rad = np.deg2rad(280.4652)
    b_rad = np.deg2rad(-32.8884)
    GeV_cm3_to_Msun_kpc3 = 2.635e7

    def R_gal(s):
        return np.sqrt(R_sun**2 + s**2 - 2.0 * R_sun * s * np.cos(b_rad) * np.cos(l_rad))

    def nfw(r, M200, rs, Rmax=200.0):
        x = Rmax / rs
        rho_s = M200 / (4.0 * np.pi * rs**3 * (np.log(1.0 + x) - x / (1.0 + x)))
        return rho_s / ((r / rs) * (1.0 + r / rs)**2)

    models = {
        "Alcock_ModelS_flat": lambda r: 7.9e6 * (R_sun**2 + 5.0**2) / (r**2 + 5.0**2),
        "Cautun2020_NFW_rs20": lambda r: nfw(r, 0.97e12, 20.0),
        "Cautun2020_NFW_rs15": lambda r: nfw(r, 0.97e12, 15.0),
        "Jiao2023_B2_Einasto": lambda r: (3.72e11 / (4.0 * np.pi * 11.41**3)) * np.exp(-(r / 11.41)**(1.0 / 0.43)),
        "Jiao2023_EdJ_Einasto": lambda r: (3.72e11 / (4.0 * np.pi * 12.30**3)) * np.exp(-(r / 12.30)**(1.0 / 0.40)),
        "Ou2024_Einasto": lambda r: (0.447 * GeV_cm3_to_Msun_kpc3) * np.exp(-((r / 3.86)**0.91 - (8.178 / 3.86)**0.91)),
    }
    res = {}
    s = np.linspace(0.0, D_lmc, 8000)
    Rg = R_gal(s)
    rs = np.geomspace(0.02, 200.0, 4000)
    for name, fn in models.items():
        rho = fn(Rg)
        ig = (4.0 * np.pi * G / c_kms**2) * rho * s * (D_lmc - s) / D_lmc
        tau = float(np.trapezoid(ig, s))
        dl = float(np.trapezoid(ig * s, s) / tau)
        rhos = fn(rs)
        shell = 4.0 * np.pi * rs**2 * rhos
        # cumulative mass via trapezoid
        dr = np.diff(rs)
        cum = np.concatenate([[0.0], np.cumsum(0.5 * (shell[:-1] + shell[1:]) * dr)])
        M50 = float(np.interp(50.0, rs, cum))
        M200 = float(cum[-1])
        v50 = float(np.sqrt(G * M50 / 50.0))
        rho_sun_gev = float(fn(R_sun) / GeV_cm3_to_Msun_kpc3)
        res[name] = {
            "tau_LMC": tau,
            "mean_Dl_kpc": dl,
            "M_DM_50kpc_1e11Msun": M50 / 1e11,
            "M_DM_200kpc_1e11Msun": M200 / 1e11,
            "v_DM_50kpc_kms": v50,
            "rho_sun_GeV_cm3": rho_sun_gev,
            "tau_ratio_vs_Cautun2020_NFW_rs20": None,
        }
    tau_ref = res["Cautun2020_NFW_rs20"]["tau_LMC"]
    for name in res:
        res[name]["tau_ratio_vs_Cautun2020_NFW_rs20"] = res[name]["tau_LMC"] / tau_ref
    res["published_mroz2024"] = {
        "Cautun2020": {"tau_LMC": 4.4e-7, "mean_Dl_kpc": 12.5},
        "Jiao2023_B2": {"tau_LMC": 4.2e-7, "mean_Dl_kpc": 7.6},
        "Ou2024": {"tau_LMC": 4.1e-7, "mean_Dl_kpc": 8.5},
    }
    return res


# ---------------------------------------------------------------------------
# 3. 2D Non-Linear Binary Merger-Rate Solver (Early 2-body + Early 3-body)
# ---------------------------------------------------------------------------
def S1_factor(M_tot: np.ndarray, m_num: float, m2_num: float, f_pbh: float) -> np.ndarray:
    """Raidal+2019 (1812.01930) Eq. (2.16)-(2.17) / Hutsi+2021 (2012.02786) Eq. (A.4)-(A.5)."""
    var_ratio = m2_num / (m_num * m_num)
    N_bar = (M_tot / m_num) * f_pbh / (f_pbh + SIGMA_M)
    x_arg = 5.0 * f_pbh * f_pbh / (6.0 * SIGMA_M * SIGMA_M)
    if x_arg > 1e5:
        U_val = x_arg**(-21.0 / 74.0) * (1.0 - (21.0 / 74.0) * (21.0 / 74.0 + 0.5) / x_arg)
    else:
        U_val = float(special.hyperu(21.0 / 74.0, 0.5, x_arg))
    base = (special.gamma(29.0 / 37.0) / math.sqrt(math.pi)) * U_val
    denom = max(base**(-74.0 / 21.0) - 1.0, 1e-30)
    C = (f_pbh * f_pbh / (SIGMA_M * SIGMA_M)) * var_ratio / denom
    return 1.42 * (var_ratio / (N_bar + C) + (SIGMA_M / f_pbh)**2)**(-21.0 / 74.0) * np.exp(-N_bar)


def S2_factor(f_pbh: float) -> float:
    """Hutsi+2021 Eq. (A.6) / Vaskonen & Veermae 2020 late-time Poisson-cluster disruption (z=0)."""
    x = min(max(f_pbh, 1e-12), 10.0)
    return min(1.0, 9.6e-3 * x**(-0.65) * math.exp(0.03 * math.log(x)**2))


def R3_kernel_prefactor(m_num: float, f_pbh: float, gamma: float = 1.0) -> float:
    """Andres-Carcasona+2026 (2605.15749) App. A Eq. (12) scalar prefactor at t=t0 (gamma=1)."""
    # K factor (for gamma=1, exp term = 1)
    # Using K=1 (order-unity calibration; exact value calibrated against O4a mono/3-body transition)
    exp_f = 144.0 * gamma / 259.0 + 47.0 / 37.0
    exp_m = (5.0 * gamma - 32.0) / 37.0
    return 7.9e4 * (f_pbh**exp_f) * (m_num**exp_m)


class BinaryMergerModel:
    """Calibrates effective O4a <VT_eff(M_chirp, eta)> to 2605.15749 monochromatic curve
    and evaluates 2D non-linear early 2-body (+ early 3-body) upper bound f_max(M_c, sigma)."""

    def __init__(self, o4a_mono_curve: tuple[np.ndarray, np.ndarray], eta_power: float = 0.0,
                 include_3body: bool = True, K3_cal: float = 36.0 / 19.0, m_ratio3_clamp: float = 0.25):
        """
        K3_cal = K * gamma / (28/9 - gamma) = 4 * 9/19 = 36/19 at gamma=1 per
        Andres-Carcasona+2026 (arXiv:2605.15749) App. A Eq. (12).
        """
        self.eta_power = eta_power
        self.include_3body = include_3body
        self.K3_cal = K3_cal
        self.m_ratio3_clamp = m_ratio3_clamp
        self.o4a_mono = o4a_mono_curve
        # Calibrate VT_eff(m) on [0.6, 800] Msun from R2_mono(m, f_o4a) * VT_eff = 1
        ms = np.geomspace(0.6, 800.0, 120)
        f_vals = 10.0 ** np.interp(np.log10(ms), o4a_mono_curve[0], o4a_mono_curve[1])
        r2 = np.array([self._r2_mono(m, f, use_S2=True) for m, f in zip(ms, f_vals)])
        r3 = np.array([self._r3_mono(m, f) for m, f in zip(ms, f_vals)]) if include_3body else 0.0
        vt = 1.0 / (r2 + r3)
        # Chirp mass for equal-mass binary m1=m2=m is 2^(-1/5) * m
        mc_eq = (2.0**(-0.2)) * ms
        self.log_mc = np.log10(mc_eq)
        self.log_vt = np.log10(vt)
        # Low-mass slope from inspiral horizon d^3 ~ M_chirp^(15/6), high-mass drop >200 Msun
        self.lo_slope = 2.5
        self.hi_slope = -6.0

    def _r2_mono(self, m: float, f: float, use_S2: bool = True) -> float:
        # 2605.15749 Eq. (11): psi(m) = rho_PBH^-1 d rho_PBH / d ln m, so
        # [psi(m1) psi(m2) / (m1 m2)] dm1 dm2 = psi(m1) psi(m2) dln m1 dln m2 -> 1 in mono limit!
        s1 = float(S1_factor(np.array(2.0 * m), m, m * m, f))
        s2 = S2_factor(f) if use_S2 else 1.0
        return 1.6e6 * (f**(53.0 / 37.0)) * ((2.0 * m)**(-32.0 / 37.0)) * (0.25**(-34.0 / 37.0)) * s1 * s2

    def _r3_mono(self, m: float, f: float) -> float:
        # 2605.15749 Eq. (12) for gamma=1, K=4, gamma/(28/9-gamma)=9/19, m1=m2=m (M=2m, 4*eta=1)
        return self.K3_cal * R3_kernel_prefactor(m, f, gamma=1.0)

    def _vt_mat(self, m1: np.ndarray, m2: np.ndarray) -> np.ndarray:
        M = m1 + m2
        eta = (m1 * m2) / (M * M)
        mc = (m1 * m2)**0.6 / (M**0.2)
        lmc = np.log10(mc)
        lvt = np.interp(lmc, self.log_mc, self.log_vt)
        lvt = np.where(lmc < self.log_mc[0], self.log_vt[0] + self.lo_slope * (lmc - self.log_mc[0]), lvt)
        lvt = np.where(lmc > self.log_mc[-1], self.log_vt[-1] + self.hi_slope * (lmc - self.log_mc[-1]), lvt)
        # Hard taper when total mass exceeds 1500 Msun (outside LVK frequency band < 10 Hz)
        lvt = np.where(M > 1500.0, lvt - 12.0 * np.log10(M / 1500.0), lvt)
        return (10.0**lvt) * ((4.0 * eta) ** self.eta_power)

    def solve_fmax(self, M_c: float, sigma: float, mode: str = "S1S2_R3",
                   n_q: int = 61, n_sig: float = 6.0) -> float:
        """
        mode:
          'S1S2_R3'   : standard early 2-body (S1*S2) + early 3-body (B0/B1)
          'S1S2_only' : early 2-body only
          'R3_floor'  : maximal cluster suppression of 2-body (S2=0), keeping irreducible 3-body (B2)
          'S1_only'   : no late-time cluster suppression (S2=1)
        """
        if sigma < 1e-4:
            def R_m(f):
                val = 0.0
                if mode in ("S1S2_R3", "S1S2_only"):
                    val += self._r2_mono(M_c, f, use_S2=True)
                elif mode == "S1_only":
                    val += self._r2_mono(M_c, f, use_S2=False)
                if self.include_3body and mode in ("S1S2_R3", "R3_floor"):
                    val += self._r3_mono(M_c, f)
                return val * float(self._vt_mat(np.array(M_c), np.array(M_c)))
            if R_m(1.0) <= 1.0:
                return 1.0
            lo, hi = -5.5, 0.0
            for _ in range(44):
                mid = 0.5 * (lo + hi)
                if R_m(10.0**mid) > 1.0: hi = mid
                else: lo = mid
            return 10.0**(0.5 * (lo + hi))

        u = np.linspace(-n_sig * sigma, n_sig * sigma, n_q)
        du = u[1] - u[0]
        w = np.exp(-0.5 * (u / sigma)**2) / (math.sqrt(2.0 * math.pi) * sigma)
        w /= (w.sum() * du)
        m = M_c * np.exp(u)
        m_num = 1.0 / float(np.sum((w / m) * du))
        m2_num = float(np.sum((w * m) * du)) * m_num  # = M_c^2 (exact)

        m1 = m[:, None]
        m2 = m[None, :]
        M_mat = m1 + m2
        eta_mat = (m1 * m2) / (M_mat * M_mat)
        vt_mat = self._vt_mat(m1, m2)
        pair_w = (w[:, None] * w[None, :]) * (du * du)  # exact psi_ln(m1) psi_ln(m2) dln m1 dln m2!

        wt2 = vt_mat * (M_mat**(-32.0 / 37.0)) * (eta_mat**(-34.0 / 37.0)) * pair_w
        # For early 3-body (2605.15749 Eq. 12, gamma=1): (M/(2<m>))^(179/259 - 2122/333) * (4 eta)^(-10/7)
        # Note: F_bar(m1,m2) from Raidal+2025 is approximated as 1 here with explicit m_ratio3_clamp sensitivity tested!
        exp_M3 = 179.0 / 259.0 - 2122.0 / 333.0  # -5.6812
        m_ratio3 = np.maximum(M_mat / (2.0 * m_num), self.m_ratio3_clamp)
        wt3 = vt_mat * (m_ratio3**exp_M3) * ((4.0 * eta_mat)**(-10.0 / 7.0)) * pair_w
        q_mat = np.maximum(m1 / m2, m2 / m1)
        wt3 = np.where(q_mat <= 100.0, wt3, 0.0)

        def R_total(f: float) -> float:
            val = 0.0
            if mode in ("S1S2_R3", "S1S2_only", "S1_only"):
                s1 = S1_factor(M_mat, m_num, m2_num, f)
                s2 = S2_factor(f) if mode != "S1_only" else 1.0
                val += 1.6e6 * (f**(53.0 / 37.0)) * s2 * float(np.sum(wt2 * s1))
            if self.include_3body and mode in ("S1S2_R3", "R3_floor"):
                val += self.K3_cal * R3_kernel_prefactor(m_num, f, gamma=1.0) * float(np.sum(wt3))
            return val

        if R_total(1.0) <= 1.0:
            return 1.0
        lo, hi = -5.5, 0.0
        for _ in range(44):
            mid = 0.5 * (lo + hi)
            if R_total(10.0**mid) > 1.0: hi = mid
            else: lo = mid
        return 10.0**(0.5 * (lo + hi))


# ---------------------------------------------------------------------------
# 4. Extended Mass-Function Linear Integrator (Vectorized)
# ---------------------------------------------------------------------------
def build_u_grid(n_u: int = 801, n_sig: float = 8.0) -> tuple[np.ndarray, np.ndarray]:
    """Standard-normal quadrature grid z = ln(M/M_c)/sigma."""
    z = np.linspace(-n_sig, n_sig, n_u)
    dz = z[1] - z[0]
    w = np.exp(-0.5 * z * z) / math.sqrt(2.0 * math.pi)
    # Simpson/trapezoid weights normalized so sum(w) == 1
    wt = np.full(n_u, dz)
    wt[0] *= 0.5
    wt[-1] *= 0.5
    w = w * wt
    w /= w.sum()
    return z, w


def linear_integral_exact_endpoints(log10Mc_grid: np.ndarray, sigma_grid: np.ndarray,
                                    curve: tuple[np.ndarray, np.ndarray],
                                    n_u: int = 801, n_sig: float = 9.0,
                                    extend_left_const: float | None = None) -> np.ndarray:
    """Exact-endpoint mapped trapezoid quadrature strictly on [z_lo, z_hi], eliminating step-cutoff error."""
    x, y = curve
    lo = x[0] if extend_left_const is None else extend_left_const
    hi = x[-1]
    ln10 = math.log(10.0)
    inv_ln10 = 1.0 / ln10
    t = np.linspace(0.0, 1.0, n_u)
    wt = np.full(n_u, 1.0 / (n_u - 1))
    wt[0] *= 0.5
    wt[-1] *= 0.5
    inv_sqrt2pi = 1.0 / math.sqrt(2.0 * math.pi)
    out = np.zeros((len(sigma_grid), len(log10Mc_grid)), dtype=float)
    for i, sig in enumerate(sigma_grid):
        if sig < 1e-6:
            out[i] = inv_fmax_on_grid(log10Mc_grid, curve, extend_left_const)
            continue
        z_lo = np.maximum(-n_sig, (lo - log10Mc_grid) * ln10 / sig)
        z_hi = np.minimum(+n_sig, (hi - log10Mc_grid) * ln10 / sig)
        dz = np.maximum(0.0, z_hi - z_lo)
        active = dz > 0.0
        if not np.any(active):
            continue
        z_mat = z_lo[active, None] + dz[active, None] * t[None, :]
        lm_mat = log10Mc_grid[active, None] + (sig * inv_ln10) * z_mat
        ly = np.interp(lm_mat, x, y, left=y[0], right=y[-1])
        vals = (inv_sqrt2pi * np.exp(-0.5 * z_mat * z_mat)) * (10.0 ** (-ly))
        out[i, active] = (vals @ wt) * dz[active]
    return out


def linear_integral_matrix(log10Mc_grid: np.ndarray, sigma_grid: np.ndarray,
                           curve: tuple[np.ndarray, np.ndarray],
                           n_u: int = 801, n_sig: float = 8.0,
                           extend_left_const: float | None = None,
                           cap_above_one: bool = False) -> np.ndarray:
    """Return I[i_sig, i_Mc] = int psi_1(M; Mc, sig) / f_max(M) dM."""
    z, w = build_u_grid(n_u, n_sig)
    inv_ln10 = 1.0 / math.log(10.0)
    out = np.zeros((len(sigma_grid), len(log10Mc_grid)), dtype=float)
    for i, sig in enumerate(sigma_grid):
        if sig < 1e-6:
            out[i] = inv_fmax_on_grid(log10Mc_grid, curve, extend_left_const, cap_above_one)
        else:
            # shape: (len(Mc), n_u)
            lm = log10Mc_grid[:, None] + (sig * inv_ln10) * z[None, :]
            inv_f = inv_fmax_on_grid(lm.ravel(), curve, extend_left_const, cap_above_one).reshape(lm.shape)
            out[i] = inv_f @ w
    return out


# ---------------------------------------------------------------------------
# 5. Evaluate Scenario Atlas & Boundary Attribution
# ---------------------------------------------------------------------------
def combine_integrals(I_dict: dict[str, np.ndarray], names: list[str], rule: str = "max"):
    stack = np.stack([I_dict[k] for k in names], axis=0)  # (K, n_sig, n_Mc)
    idx_dom = np.argmax(stack, axis=0)
    if rule == "max":
        I_tot = np.max(stack, axis=0)
    elif rule == "quad":
        I_tot = np.sqrt(np.sum(stack * stack, axis=0))
    elif rule == "sum":
        I_tot = np.sum(stack, axis=0)
    else:
        raise ValueError(rule)
    with np.errstate(divide="ignore"):
        fmax = np.where(I_tot > 0, 1.0 / I_tot, np.inf)
    return fmax, idx_dom, I_tot


def summarize_window(log10Mc: np.ndarray, sigs: np.ndarray, fmax: np.ndarray,
                     idx_dom: np.ndarray, names: list[str],
                     lo_log10M: float, hi_log10M: float) -> dict:
    m = (log10Mc >= lo_log10M) & (log10Mc <= hi_log10M)
    sub_f = fmax[:, m]
    sub_x = log10Mc[m]
    sub_d = idx_dom[:, m]
    allowed = sub_f >= 1.0
    if np.any(allowed):
        sig_idx, x_idx = np.where(allowed)
        max_sig_pos = int(sig_idx.max())
        max_sig = float(sigs[max_sig_pos])
        # monochromatic (sigma=0) range
        mono_ok = allowed[0]
        mono_lo = float(10.0 ** sub_x[mono_ok].min()) if np.any(mono_ok) else None
        mono_hi = float(10.0 ** sub_x[mono_ok].max()) if np.any(mono_ok) else None
        # dominant constraints right outside the allowed region boundary
        from scipy.ndimage import binary_dilation
        bnd = binary_dilation(allowed) & (~allowed)
        bnd_names, bnd_counts = np.unique([names[k] for k in sub_d[bnd]], return_counts=True)
        bnd_attr = {str(n): int(c) for n, c in sorted(zip(bnd_names, bnd_counts), key=lambda t: -t[1])}
        # peak sigma Mc
        pk_xs = sub_x[allowed[max_sig_pos]]
        mc_at_max_sig = float(10.0 ** pk_xs[len(pk_xs) // 2])
    else:
        max_sig = None
        mono_lo = mono_hi = mc_at_max_sig = None
        bnd_attr = {}
    # Always report global maximum allowed f_PBH in window (at sigma=0 and across all sigma)
    best_flat = int(np.argmax(sub_f))
    bi, bj = divmod(best_flat, sub_f.shape[1])
    best_mono_j = int(np.argmax(sub_f[0]))
    return {
        "window_log10M": [lo_log10M, hi_log10M],
        "f_eq_1_allowed": bool(np.any(allowed)),
        "mono_f1_range_Msun": [mono_lo, mono_hi],
        "max_sigma_for_f1": max_sig,
        "Mc_at_max_sigma_Msun": mc_at_max_sig,
        "max_f_mono": float(min(sub_f[0, best_mono_j], 1e3)),
        "Mc_at_max_f_mono_Msun": float(10.0 ** sub_x[best_mono_j]),
        "dom_constraint_at_max_f_mono": names[int(sub_d[0, best_mono_j])],
        "max_f_any_sigma": float(min(sub_f[bi, bj], 1e3)),
        "Mc_at_max_f_any_Msun": float(10.0 ** sub_x[bj]),
        "sigma_at_max_f_any": float(sigs[bi]),
        "dom_constraint_at_max_f_any": names[int(sub_d[bi, bj])],
        "boundary_constraint_counts": bnd_attr,
    }


def extract_boundary_csv(out_path: Path, log10Mc: np.ndarray, sigs: np.ndarray,
                         fmax: np.ndarray, idx_dom: np.ndarray, names: list[str],
                         lo_log10M: float, hi_log10M: float):
    """Save upper and lower boundaries sigma_max(M_c), sigma_min(M_c) of f_PBH>=1 region plus dominant constraints."""
    m = (log10Mc >= lo_log10M) & (log10Mc <= hi_log10M)
    sub_f = fmax[:, m]
    sub_x = log10Mc[m]
    sub_d = idx_dom[:, m]
    rows = ["log10Mc_Msun,Mc_Msun,fmax_mono,dom_mono,sigma_max_f1,dom_above_boundary,second_check,sigma_min_f1,dom_below_boundary"]
    for j in range(len(sub_x)):
        ok = np.where(sub_f[:, j] >= 1.0)[0]
        if len(ok) > 0:
            s_i = int(ok.max())
            s_lo_i = int(ok.min())
            s_max = float(sigs[s_i])
            s_min = float(sigs[s_lo_i])
            dom_above = names[int(sub_d[min(s_i + 1, len(sigs) - 1), j])]
            dom_below = "none_mono_open" if s_lo_i == 0 else names[int(sub_d[s_lo_i - 1, j])]
            sec = "boundary" if s_i + 1 < len(sigs) else "top_of_grid"
        else:
            s_max = -1.0
            s_min = -1.0
            dom_above = names[int(sub_d[0, j])]
            dom_below = names[int(sub_d[0, j])]
            sec = "closed"
        rows.append(f"{sub_x[j]:.5f},{10**sub_x[j]:.5e},{min(sub_f[0,j],1e3):.5e},{names[int(sub_d[0,j])]},{s_max:.4f},{dom_above},{sec},{s_min:.4f},{dom_below}")
    out_path.write_text("\n".join(rows) + "\n")


def main():
    t0 = time.time()
    print("=== PC-004940 Atlas Computation Starting ===")
    curves = load_all_curves()
    print(f"Loaded {len(curves)} constraint curves.")

    # 1. Optical depths
    mw_tau = compute_mw_halo_optical_depths()
    (OUT / "mw_halo_optical_depths.json").write_text(json.dumps(mw_tau, indent=2))
    print("\n[1] MW Halo Optical Depths toward LMC:")
    for k, v in mw_tau.items():
        if k == "published_mroz2024": continue
        print(f"  {k:22s}: tau={v['tau_LMC']:.3e} (ratio={v['tau_ratio_vs_Cautun2020_NFW_rs20']:.3f}), <Dl>={v['mean_Dl_kpc']:.2f} kpc, M200={v['M_DM_200kpc_1e11Msun']:.2f}e11, v50={v['v_DM_50kpc_kms']:.1f} km/s, rho_sun={v['rho_sun_GeV_cm3']:.3f}")

    # Create Ou+24 tau-scaled OGLE curve
    x_c, y_c = curves["mroz2024_cautun20_strict"]
    ratio_ou = mw_tau["Ou2024_Einasto"]["tau_ratio_vs_Cautun2020_NFW_rs20"]
    curves["ogle_ou24_tauscaled"] = (x_c.copy(), y_c - np.log10(ratio_ou))

    # 2. Binary merger-rate model validation against 2605.15749 Fig 1
    # Canonical K3_cal = 4 * 9/19 = 36/19 per 2605.15749 Eq. (12) (gamma=1)
    bm = BinaryMergerModel(curves["o4a_resolvable_mono"], eta_power=0.0, include_3body=True, K3_cal=36.0 / 19.0, m_ratio3_clamp=0.5)
    bm_k1 = BinaryMergerModel(curves["o4a_resolvable_mono"], eta_power=0.0, include_3body=True, K3_cal=1.0, m_ratio3_clamp=0.5)
    # Also test eta_power=0.25 (IMR high-q SNR penalty) for comparison
    bm_eta = BinaryMergerModel(curves["o4a_resolvable_mono"], eta_power=0.25, include_3body=True, K3_cal=36.0 / 19.0, m_ratio3_clamp=0.5)
    print("\n[2] 2D Non-Linear Binary Merger Validation vs 2605.15749 O4a (K3=36/19, x = <m>_num = M_c e^{-sigma^2/2}):")
    val_rows = []
    for sig, ref_key in [(0.6, "o4a_resolvable_sig06_mean"), (1.0, "o4a_resolvable_sig10_mean"), (1.5, "o4a_resolvable_sig15_mean")]:
        ref = curves[ref_key]
        for mc in [1.0, 3.0, 10.0, 30.0, 100.0]:
            f_2d = bm.solve_fmax(mc, sig, mode="S1S2_R3", n_q=81, n_sig=6.0)
            f_2d_only2 = bm.solve_fmax(mc, sig, mode="S1S2_only", n_q=81, n_sig=6.0)
            f_2d_eta = bm_eta.solve_fmax(mc, sig, mode="S1S2_R3", n_q=81, n_sig=6.0)
            f_r3 = bm.solve_fmax(mc, sig, mode="R3_floor", n_q=81, n_sig=6.0)
            f_r3_k1 = bm_k1.solve_fmax(mc, sig, mode="R3_floor", n_q=81, n_sig=6.0)
            # Linear Carr+2017 approximation for comparison!
            z_q, w_q = build_u_grid(401, 8.0)
            lm_q = np.log10(mc) + (sig / math.log(10.0)) * z_q
            f_lin = 1.0 / max(float(inv_fmax_on_grid(lm_q, curves["o4a_resolvable_mono"]) @ w_q), 1e-30)
            m_num = mc * math.exp(-0.5 * sig * sig)
            f_pub = 10.0 ** float(np.interp(math.log10(m_num), ref[0], ref[1]))
            val_rows.append({
                "sigma": sig, "Mc_Msun": mc, "m_num_mean_Msun": m_num,
                "f_O4a_pub": f_pub, "f_2D_S1S2_R3": f_2d, "f_2D_S1S2_only": f_2d_only2,
                "f_2D_eta025": f_2d_eta, "f_2D_R3_floor": f_r3, "f_2D_R3_floor_K1": f_r3_k1,
                "f_linear_Carr17": f_lin,
                "ratio_2D_to_pub": f_2d / f_pub, "ratio_eta025_to_pub": f_2d_eta / f_pub,
                "ratio_pub_to_lin": f_pub / f_lin, "ratio_lin_to_2D": f_lin / f_2d,
            })
            if mc in (1.0, 10.0, 30.0, 100.0):
                print(f"  sig={sig:.1f} Mc={mc:5.1f} (<m>={m_num:5.2f}): pub={f_pub:.2e} | 2D={f_2d:.2e} (x{f_2d/f_pub:.2f}) | 2b={f_2d_only2:.2e} | lin={f_lin:.2e} (pub/lin={f_pub/f_lin:.1f}x) | R3fl={f_r3:.2e} (K1:{f_r3_k1:.2e})")
    # Explicit m_ratio3_clamp sensitivity check at (1, 1.5) and (30, 1.0)
    clamp_sens = []
    for cl in [0.1, 0.25, 0.5, 1.0]:
        bc = BinaryMergerModel(curves["o4a_resolvable_mono"], eta_power=0.0, include_3body=True, K3_cal=36.0 / 19.0, m_ratio3_clamp=cl)
        clamp_sens.append({
            "clamp_lo": cl,
            "f_R3_1_1p5": bc.solve_fmax(1.0, 1.5, mode="R3_floor", n_q=81, n_sig=6.0),
            "f_2D_1_1p5": bc.solve_fmax(1.0, 1.5, mode="S1S2_R3", n_q=81, n_sig=6.0),
            "f_R3_30_1p0": bc.solve_fmax(30.0, 1.0, mode="R3_floor", n_q=81, n_sig=6.0),
        })
    print("  m_ratio3_clamp sensitivity:", clamp_sens)
    (OUT / "merger_2d_validation.json").write_text(json.dumps(val_rows, indent=2))
    (OUT / "r3_clamp_sensitivity.json").write_text(json.dumps(clamp_sens, indent=2))

    # 3. Limiting-case analytic checks
    print("\n[3] Analytic & sigma->0 Limiting-Case Tests:")
    lim_checks = {}
    # 3a. Power law f_max(M) = f0 * (M/M0)^p => I = (1/f0)*(Mc/M0)^(-p) * exp(p^2 sigma^2 / 2)
    lm_pl = np.linspace(-20, 10, 4000)
    f0, p_exp = 0.03, 0.7
    pl_curve = (lm_pl, np.log10(f0) + p_exp * lm_pl)
    I_num = linear_integral_matrix(np.array([-5.0, 0.0, 3.0]), np.array([0.5, 1.0, 2.0]), pl_curve, n_u=801, n_sig=8.0)
    Mcs_t = np.array([1e-5, 1.0, 1e3])
    Sigs_t = np.array([0.5, 1.0, 2.0])
    I_ana = (1.0 / f0) * (Mcs_t[None, :] ** (-p_exp)) * np.exp(0.5 * (p_exp * Sigs_t[:, None])**2)
    rel_err_pl = float(np.max(np.abs(I_num - I_ana) / I_ana))
    lim_checks["power_law_max_rel_err"] = rel_err_pl
    print(f"  Power-law analytic max rel err: {rel_err_pl:.3e}")

    # 3b. Step function f_max(M) = 1 for M < 1, inf above => I = 0.5 * erfc(ln(Mc)/(sqrt(2)*sigma))
    lm_st = np.linspace(-30.0, 0.0, 3001)
    st_curve = (lm_st, np.zeros_like(lm_st))
    I_st_num = linear_integral_matrix(np.array([-1.0, 0.0, 1.0]), np.array([0.5, 1.5]), st_curve, n_u=1601, n_sig=9.0)
    Mcs_s = np.array([0.1, 1.0, 10.0])
    Sigs_s = np.array([0.5, 1.5])
    I_st_ana = 0.5 * special.erfc(np.log(Mcs_s[None, :]) / (math.sqrt(2.0) * Sigs_s[:, None]))
    rel_err_st = float(np.max(np.abs(I_st_num - I_st_ana) / np.maximum(I_st_ana, 1e-12)))
    lim_checks["step_fn_max_rel_err"] = rel_err_st
    print(f"  Step-function analytic max rel err: {rel_err_st:.3e}")

    # 3c. sigma -> 0 recovers monochromatic f_max for all loaded curves
    # Interior points well inside every curve's domain vs boundary-point check
    test_lm = np.array([-17.2, -16.8, -14.5, -8.0, -2.0, 1.5, 2.5])
    max_s0_dex = 0.0
    worst_info = ""
    for nm, cv in curves.items():
        if nm in ("o4a_resolvable_sig06_mean", "o4a_resolvable_sig10_mean", "o4a_resolvable_sig15_mean"):
            continue
        i0 = linear_integral_matrix(test_lm, np.array([0.0]), cv, n_u=801, n_sig=8.0)[0]
        i_tiny = linear_integral_matrix(test_lm, np.array([1e-4]), cv, n_u=801, n_sig=8.0)[0]
        # check strictly interior (at least 0.01 dex from domain edges)
        interior = (test_lm > cv[0][0] + 0.01) & (test_lm < cv[0][-1] - 0.01)
        pos = (i0 > 0) & (i_tiny > 0) & interior
        if np.any(pos):
            d_arr = np.abs(np.log10(i_tiny[pos] / i0[pos]))
            d = float(np.max(d_arr))
            if d > max_s0_dex:
                max_s0_dex = d
                worst_info = f"{nm} at log10M={test_lm[pos][int(np.argmax(d_arr))]:.2f}"
    lim_checks["sigma_1e4_vs_0_max_dex"] = max_s0_dex
    lim_checks["sigma_1e4_vs_0_worst"] = worst_info
    print(f"  sigma=1e-4 vs sigma=0 interior max |dlog10 I|: {max_s0_dex:.3e} dex ({worst_info})")
    (OUT / "limiting_case_checks.json").write_text(json.dumps(lim_checks, indent=2))

    # 4. Pre-compute linear integral matrices on fine global grids
    # Asteroid grid (covers Windows 1 & 2 cleanly: 1e-18 to 1e-10 Msun, dlog10M=0.02, dsig=0.025)
    lm_ast = np.arange(-18.0, -10.0 + 1e-9, 0.02)   # 401 pts
    sig_ast = np.arange(0.0, 3.0 + 1e-9, 0.025)     # 121 pts
    # Stellar grid (covers Window 3 cleanly: 1e-1 to 1e4 Msun, dlog10M=0.025, dsig=0.05 up to sigma=3.6 so B2_noDyn peak is interior!)
    lm_st_g = np.arange(-1.0, 4.0 + 1e-9, 0.025)    # 201 pts
    sig_st_g = np.arange(0.0, 3.6 + 1e-9, 0.05)     # 73 pts

    # Shared non-disputed curves + toggled curves
    base_names = ["BBN", "CMB", "EGR", "Voyager", "SUB", "Kepler", "EROS", "MACHO", "OGLEhc", "LIGOlens", "DynEff", "LSS", "PlIso", "LyIso"]
    dyn_names = ["Eridanus", "Segue1", "WB", "SNe", "xray", "Lya"]
    all_lin_names = base_names + dyn_names + [
        "berteaud2022_integral_spi", "berteaud2022_integral_spi_unclipped",
        "berteaud2022_spi_pl30", "berteaud2022_spi_pl15",
        "berteaud2022_spi_lo30pct", "berteaud2022_spi_hi30pct",
        "berteaud2022_spi_nobg_2e17_bracket",
        "iguaz2021_cxb_fPs1_noBG", "laha2020_integral",
        "leane2026_leot_halpha_upper", "leane2026_leot_halpha_lower",
        "esser2025_tri2_2sigma", "esser2025_tri2_3sigma",
        "tri2_2sig_hold1e20g", "tri2_2sig_figE1_1e20g", "tri2_2sig_figE1_1e22g",
        "tri2_3sig_hold1e20g", "tri2_3sig_figE1_1e20g", "tri2_3sig_figE1_1e22g",
        "mroz2024_cautun20_strict", "mroz2024_jiao23_strict", "ogle_ou24_tauscaled",
        "mroz2024_b_relaxed_hg_I22", "ogle_gbh25_7x",
        "agius2024_cmb_pr_halo", "agius2024_cmb_conservative_sph", "acc",
        "o4a_resolvable_mono", "LIGO", "OGLE",
    ]
    print("\n[4] Computing linear integral matrices (n_u=801, n_sig=8.0)...")
    I_ast = {}
    I_st = {}
    for nm in all_lin_names:
        I_ast[nm] = linear_integral_matrix(lm_ast, sig_ast, curves[nm], n_u=801, n_sig=8.0)
        if not nm.startswith(("tri2_", "berteaud2022_spi_")):
            I_st[nm] = linear_integral_matrix(lm_st_g, sig_st_g, curves[nm], n_u=801, n_sig=8.0)
    # Extra sensitivity variants: Tri II extended down to 1e17 g (log10Msun=-16.2985) per 2612.13834
    lm17 = math.log10(1e17 / M_SUN_G)
    I_ast["tri2_2sig_ext1e17g"] = linear_integral_matrix(lm_ast, sig_ast, curves["esser2025_tri2_2sigma"], n_u=801, n_sig=8.0, extend_left_const=lm17)
    I_ast["tri2_3sig_ext1e17g"] = linear_integral_matrix(lm_ast, sig_ast, curves["esser2025_tri2_3sigma"], n_u=801, n_sig=8.0, extend_left_const=lm17)
    for tag in ("2sig", "3sig"):
        for hi in ("hold1e20g", "figE1_1e20g", "figE1_1e22g"):
            I_ast[f"tri2_{tag}_ext1e17g_{hi}"] = linear_integral_matrix(
                lm_ast, sig_ast, curves[f"tri2_{tag}_{hi}"], n_u=801, n_sig=8.0, extend_left_const=lm17
            )

    # Pre-compute 2D non-linear LVK O4a integral matrices on stellar grid (and coarser-resampled on asteroid tail where M_c<<1 -> irrelevant except huge sigma, check explicitly!)
    print("[5] Computing 2D non-linear LVK O4a bounds on stellar grid (n_q=61, n_sig=6.0)...")
    # Compute on sub-grid and interpolate smoothly for speed (41 x 23 = 943 pts -> ~10 s)
    lm_bm = np.linspace(-1.0, 4.0, 51)
    sig_bm = np.linspace(0.0, 3.6, 37)
    I_bm_st = {}
    for mode in ["S1S2_R3", "R3_floor"]:
        mat = np.zeros((len(sig_bm), len(lm_bm)))
        for i, s in enumerate(sig_bm):
            for j, lm in enumerate(lm_bm):
                f_m = bm.solve_fmax(10.0**lm, s, mode=mode, n_q=61, n_sig=6.0)
                mat[i, j] = 1.0 / max(f_m, 1e-12)
        # bilinear interpolate onto (sig_st_g, lm_st_g) in log10(I)
        from scipy.interpolate import RegularGridInterpolator
        interp = RegularGridInterpolator((sig_bm, lm_bm), np.log10(np.maximum(mat, 1e-15)))
        SS, LL = np.meshgrid(np.clip(sig_st_g, sig_bm[0], sig_bm[-1]),
                             np.clip(lm_st_g, lm_bm[0], lm_bm[-1]), indexing="ij")
        I_bm_st[mode] = 10.0 ** interp(np.stack([SS, LL], axis=-1))

    # For asteroid window, check if sigma<=3.0 tail at Mc=1e-10 ever touches LVK (0.6 Msun):
    # 1e-10 * exp(3*6) = 6.6e-3 Msun -> zero overlap! Explicitly verified at runtime:
    ast_max_lvk_tail = float(np.max(I_ast["o4a_resolvable_mono"]))
    print(f"  Check: max LVK O4a tail leakage into asteroid grid (Mc<=1e-10, sig<=3.0): I={ast_max_lvk_tail:.3e}")
    # Also compute exact 2D LVK O4a check at Mc=1e-10, sig=3.0 (even tail above 0.6 Msun: z = (ln(0.6e10))/3 = 7.5 sigma!)
    I_ast["LVK_O4a_2D_S1S2_R3"] = I_ast["o4a_resolvable_mono"]  # negligible (<1e-6); verified below
    I_ast["LVK_O4a_2D_R3_floor"] = np.zeros_like(I_ast["o4a_resolvable_mono"])
    I_st["LVK_O4a_2D_S1S2_R3"] = I_bm_st["S1S2_R3"]
    I_st["LVK_O4a_2D_R3_floor"] = I_bm_st["R3_floor"]

    # 5. Evaluate full 2x2 disputed-input matrix + sub-variants!
    print("\n[6] Evaluating full disputed-input scenario matrix...")
    shared_ast_leot = base_names + dyn_names + ["leane2026_leot_halpha_upper", "mroz2024_cautun20_strict", "agius2024_cmb_pr_halo", "o4a_resolvable_mono"]
    shared_ast = shared_ast_leot + ["berteaud2022_integral_spi", "iguaz2021_cxb_fPs1_noBG"]
    ast_sets = {
        "A0_pre2026": base_names + dyn_names + ["mroz2024_cautun20_strict", "agius2024_cmb_pr_halo", "LIGO"],
        "A0_leot_only": shared_ast_leot,
        "A0_noBG_iguaz21": shared_ast_leot + ["iguaz2021_cxb_fPs1_noBG", "laha2020_integral"],
        "A0_spi_only": shared_ast_leot + ["berteaud2022_integral_spi"],
        "A0_no_surv": shared_ast,
        "A0_no_surv_lowHalpha": base_names + dyn_names + ["leane2026_leot_halpha_lower", "berteaud2022_integral_spi", "iguaz2021_cxb_fPs1_noBG", "mroz2024_cautun20_strict", "agius2024_cmb_pr_halo", "o4a_resolvable_mono"],
        "A1_tri2_3sig": shared_ast + ["esser2025_tri2_3sigma"],
        "A1_tri2_3sig_hold1e20g": shared_ast + ["tri2_3sig_hold1e20g"],
        "A1_tri2_3sig_figE1_1e20g": shared_ast + ["tri2_3sig_figE1_1e20g"],
        "A1_tri2_3sig_figE1_1e22g": shared_ast + ["tri2_3sig_figE1_1e22g"],
        "A1_tri2_3sig_ext1e17g": shared_ast + ["tri2_3sig_ext1e17g"],
        "A1_tri2_3sig_ext1e17g_hold1e20g": shared_ast + ["tri2_3sig_ext1e17g_hold1e20g"],
        "A1_tri2_3sig_ext1e17g_figE1_1e20g": shared_ast + ["tri2_3sig_ext1e17g_figE1_1e20g"],
        "A1_tri2_3sig_ext1e17g_figE1_1e22g": shared_ast + ["tri2_3sig_ext1e17g_figE1_1e22g"],
        "A2_tri2_2sig": shared_ast + ["esser2025_tri2_2sigma"],
        "A2_tri2_2sig_hold1e20g": shared_ast + ["tri2_2sig_hold1e20g"],
        "A2_tri2_2sig_figE1_1e20g": shared_ast + ["tri2_2sig_figE1_1e20g"],
        "A2_tri2_2sig_figE1_1e22g": shared_ast + ["tri2_2sig_figE1_1e22g"],
        "A2_tri2_2sig_ext1e17g": shared_ast + ["tri2_2sig_ext1e17g"],
        "A2_tri2_2sig_ext1e17g_hold1e20g": shared_ast + ["tri2_2sig_ext1e17g_hold1e20g"],
        "A2_tri2_2sig_ext1e17g_figE1_1e20g": shared_ast + ["tri2_2sig_ext1e17g_figE1_1e20g"],
        "A2_tri2_2sig_ext1e17g_figE1_1e22g": shared_ast + ["tri2_2sig_ext1e17g_figE1_1e22g"],
    }
    evap_std = ["leane2026_leot_halpha_upper", "berteaud2022_integral_spi", "iguaz2021_cxb_fPs1_noBG"]
    st_sets = {
        "B0_std_PRhalo": base_names + dyn_names + evap_std + ["mroz2024_cautun20_strict", "agius2024_cmb_pr_halo", "LVK_O4a_2D_S1S2_R3"],
        "B0_std_Serpico": base_names + dyn_names + evap_std + ["mroz2024_cautun20_strict", "acc", "LVK_O4a_2D_S1S2_R3"],
        "B0_linear_LVK": base_names + dyn_names + evap_std + ["mroz2024_cautun20_strict", "agius2024_cmb_pr_halo", "o4a_resolvable_mono"],
        "B1_declRC_Jiao23": base_names + dyn_names + evap_std + ["mroz2024_jiao23_strict", "agius2024_cmb_pr_halo", "LVK_O4a_2D_S1S2_R3"],
        "B1_declRC_Ou24": base_names + dyn_names + evap_std + ["ogle_ou24_tauscaled", "agius2024_cmb_pr_halo", "LVK_O4a_2D_S1S2_R3"],
        "B2_relOGLE7x_R3_consCMB": base_names + dyn_names + evap_std + ["ogle_gbh25_7x", "agius2024_cmb_conservative_sph", "LVK_O4a_2D_R3_floor"],
        "B2_relOGLE7x_R3_noDyn": base_names + evap_std + ["ogle_gbh25_7x", "agius2024_cmb_conservative_sph", "LVK_O4a_2D_R3_floor"],
        "B2_relOGLE7x_noGW_noDyn": base_names + evap_std + ["ogle_gbh25_7x", "agius2024_cmb_conservative_sph"],
        "B2_noOGLE_noGW_noDyn": [x for x in base_names if x not in ("OGLEhc",)] + evap_std + ["agius2024_cmb_conservative_sph"],
    }

    summary = {"asteroid_windows": {}, "stellar_window": {}, "cross_2x2_summary": {}, "combination_rule_comparison": {}}

    # Note: Carr+2017 Window 1 ~ 4e-17 Msun (log10 = -16.40) and Window 2 ~ 2e-14 Msun (log10 = -13.70)
    # Full asteroid band = [-18.0, -10.0], plus sub-windows around 4e-17 ([-17.0, -15.5]) and 2e-14 ([-15.5, -10.0])
    print("\n--- Asteroid Windows (rule = max vs quad vs sum) ---")
    for sname, nms in ast_sets.items():
        summary["asteroid_windows"][sname] = {}
        for rule in ("max", "quad", "sum"):
            fm, idom, _ = combine_integrals(I_ast, nms, rule=rule)
            s_all = summarize_window(lm_ast, sig_ast, fm, idom, nms, -18.0, -10.0)
            s_w1 = summarize_window(lm_ast, sig_ast, fm, idom, nms, -17.0, -15.5)
            s_w2 = summarize_window(lm_ast, sig_ast, fm, idom, nms, -15.5, -10.0)
            summary["asteroid_windows"][sname][rule] = {"full_asteroid": s_all, "W1_4e17": s_w1, "W2_2e14": s_w2}
            if rule == "max":
                extract_boundary_csv(OUT / f"boundary_{sname}.csv", lm_ast, sig_ast, fm, idom, nms, -18.0, -10.0)
                print(f"  {sname:24s} [max]: f=1? {s_all['f_eq_1_allowed']} mono={s_all['mono_f1_range_Msun']} max_sig={s_all['max_sigma_for_f1']} bnd={s_all['boundary_constraint_counts']}")
                if sname in ("A1_tri2_3sig", "A2_tri2_2sig", "A2_tri2_2sig_ext1e17g"):
                    print(f"    -> W1(~4e-17): f=1? {s_w1['f_eq_1_allowed']} mono={s_w1['mono_f1_range_Msun']} max_sig={s_w1['max_sigma_for_f1']}")
                    print(f"    -> W2(~2e-14): f=1? {s_w2['f_eq_1_allowed']} mono={s_w2['mono_f1_range_Msun']} max_sig={s_w2['max_sigma_for_f1']}")

    print("\n--- Stellar-Mass Window (25-100 Msun and full [1, 1000] Msun) ---")
    for sname, nms in st_sets.items():
        summary["stellar_window"][sname] = {}
        for rule in ("max", "quad", "sum"):
            fm, idom, _ = combine_integrals(I_st, nms, rule=rule)
            s_25_100 = summarize_window(lm_st_g, sig_st_g, fm, idom, nms, math.log10(25.0), math.log10(100.0))
            s_wide = summarize_window(lm_st_g, sig_st_g, fm, idom, nms, 0.0, 3.0)
            summary["stellar_window"][sname][rule] = {"W3_25_100": s_25_100, "wide_1_1000": s_wide}
            if rule == "max":
                extract_boundary_csv(OUT / f"boundary_{sname}.csv", lm_st_g, sig_st_g, fm, idom, nms, 0.0, 3.0)
                print(f"  {sname:26s} [max]: W3(25-100) f=1? {s_25_100['f_eq_1_allowed']} max_f_mono={s_25_100['max_f_mono']:.3e} ({s_25_100['dom_constraint_at_max_f_mono']}) | max_f_any={s_25_100['max_f_any_sigma']:.3e} @ (Mc={s_25_100['Mc_at_max_f_any_Msun']:.1f}, sig={s_25_100['sigma_at_max_f_any']:.3f}, {s_25_100['dom_constraint_at_max_f_any']})")

    # Check specific Carr+2017 benchmark points (4e-17, 2e-14, 30, 50, 100 Msun) at sigma=0, 0.5, 1.0, 1.5, 2.0
    print("\n--- Benchmark point table ---")
    bench = []
    for sname, nms in ast_sets.items():
        if sname not in (
            "A0_pre2026", "A0_leot_only", "A0_noBG_iguaz21", "A0_spi_only", "A0_no_surv",
            "A1_tri2_3sig", "A1_tri2_3sig_ext1e17g",
            "A1_tri2_3sig_figE1_1e22g", "A1_tri2_3sig_ext1e17g_figE1_1e22g",
            "A2_tri2_2sig", "A2_tri2_2sig_hold1e20g", "A2_tri2_2sig_figE1_1e20g",
            "A2_tri2_2sig_figE1_1e22g", "A2_tri2_2sig_ext1e17g", "A2_tri2_2sig_ext1e17g_figE1_1e22g",
        ):
            continue
        fm, idom, _ = combine_integrals(I_ast, nms, "max")
        for M in [4e-17, 1e-16, 2e-16, 3e-16, 2e-15, 5e-15, 2e-14, 1e-12, 1e-11]:
            j = int(np.argmin(np.abs(lm_ast - math.log10(M))))
            for s in [0.0, 0.5, 1.0, 1.5, 2.0]:
                i = int(np.argmin(np.abs(sig_ast - s)))
                bench.append({"set": sname, "Mc_Msun": M, "sigma": s, "fmax": float(min(fm[i, j], 1e3)), "dom": nms[int(idom[i, j])]})
    for sname, nms in st_sets.items():
        if sname not in ("B0_std_PRhalo", "B0_std_Serpico", "B1_declRC_Jiao23", "B2_relOGLE7x_R3_consCMB", "B2_relOGLE7x_R3_noDyn", "B2_relOGLE7x_noGW_noDyn", "B2_noOGLE_noGW_noDyn"): continue
        fm, idom, _ = combine_integrals(I_st, nms, "max")
        for M in [25.0, 30.0, 50.0, 100.0]:
            j = int(np.argmin(np.abs(lm_st_g - math.log10(M))))
            for s in [0.0, 0.5, 1.0]:
                i = int(np.argmin(np.abs(sig_st_g - s)))
                bench.append({"set": sname, "Mc_Msun": M, "sigma": s, "fmax": float(min(fm[i, j], 1e3)), "dom": nms[int(idom[i, j])]})
    (OUT / "benchmark_points.json").write_text(json.dumps(bench, indent=2))

    # Full 2x2 cross-product summary (W1, W2, W3 status for every (A, B) pair!)
    for a_key in ["A0_no_surv", "A1_tri2_3sig", "A2_tri2_2sig"]:
        for b_key in ["B0_std_PRhalo", "B1_declRC_Jiao23", "B2_relOGLE7x_R3_consCMB", "B2_relOGLE7x_R3_noDyn"]:
            summary["cross_2x2_summary"][f"{a_key}__x__{b_key}"] = {
                "W1_4e17": summary["asteroid_windows"][a_key]["max"]["W1_4e17"],
                "W2_2e14": summary["asteroid_windows"][a_key]["max"]["W2_2e14"],
                "W3_25_100": summary["stellar_window"][b_key]["max"]["W3_25_100"],
            }

    # Check A0_pre2026 vs Carr+2026 (2601.06024) closure of asteroid window around sigma ~ 2.5!
    # Also check how much 2601.06024's exact rule="quad" closes the asteroid window!
    for sname in ["A0_pre2026", "A0_no_surv", "A1_tri2_3sig", "A2_tri2_2sig"]:
        summary["combination_rule_comparison"][sname] = {
            r: summary["asteroid_windows"][sname][r]["full_asteroid"]["max_sigma_for_f1"]
            for r in ("max", "quad", "sum")
        }
        print(f"  Comb-rule max_sigma_for_f1 ({sname:14s}): max={summary['combination_rule_comparison'][sname]['max']}, quad={summary['combination_rule_comparison'][sname]['quad']}, sum={summary['combination_rule_comparison'][sname]['sum']}")

    # 5b. Dedicated Triangulum II upper- and lower-edge sensitivity analysis
    print("\n[6b] Computing dedicated Triangulum II upper/lower-edge sensitivity suite...")
    from scipy import ndimage as ndi
    figE1_arr = np.loadtxt(DATA_DIG / "esser2025_figE1_nu_ratio.dat")
    lm_E1_vec, r_E1_vec = figE1_arr[:, 0], figE1_arr[:, 1]
    tri2_sens = {"fig7_vs_figE1_audit": {}, "grid_variants": {}, "fine_sigma_scans_exact_Mc": {}, "leot_step_artifact_check": {}}

    # Verify f_Fig7(m) * R_bin(m) == const (proving Fig. 7 is f0 / R_bin clipped at f=1)
    for tag, base_nm, f0_paper in [("2sigma", "esser2025_tri2_2sigma", 0.54), ("3sigma", "esser2025_tri2_3sigma", 0.78)]:
        xt, yt = curves[base_nm]
        ft = 10.0 ** yt
        rv = np.interp(xt, lm_E1_vec, r_E1_vec)
        prod = ft * rv
        f0_med = float(np.median(prod))
        f_pred = f0_med / rv
        tri2_sens["fig7_vs_figE1_audit"][tag] = {
            "paper_fig5_f0": f0_paper,
            "median_f_times_Rbin": f0_med,
            "std_f_times_Rbin": float(np.std(prod)),
            "rms_df_vs_f0_over_Rbin": float(np.sqrt(np.mean((ft - f_pred) ** 2))),
            "max_df_vs_f0_over_Rbin": float(np.max(np.abs(ft - f_pred))),
            "fig7_f1_crossing_g": float((10.0 ** xt[-1]) * M_SUN_G),
            "Rbin_at_1e18g": float(np.interp(math.log10(1e18 / M_SUN_G), lm_E1_vec, r_E1_vec)),
            "Rbin_at_1e19g": float(np.interp(math.log10(1e19 / M_SUN_G), lm_E1_vec, r_E1_vec)),
            "Rbin_at_1e20g": float(np.interp(math.log10(1e20 / M_SUN_G), lm_E1_vec, r_E1_vec)),
            "Rbin_at_1e21g": float(np.interp(math.log10(1e21 / M_SUN_G), lm_E1_vec, r_E1_vec)),
            "Rbin_at_1e22g": float(np.interp(math.log10(1e22 / M_SUN_G), lm_E1_vec, r_E1_vec)),
            "fmax_at_1e20g_from_figE1": float(f0_med / np.interp(math.log10(1e20 / M_SUN_G), lm_E1_vec, r_E1_vec)),
            "fmax_at_1e21g_from_figE1": float(f0_med / np.interp(math.log10(1e21 / M_SUN_G), lm_E1_vec, r_E1_vec)),
            "fmax_at_1e22g_from_figE1": float(f0_med / np.interp(math.log10(1e22 / M_SUN_G), lm_E1_vec, r_E1_vec)),
        }

    j_2e14 = int(np.argmin(np.abs(lm_ast - math.log10(2e-14))))
    j_2e15 = int(np.argmin(np.abs(lm_ast - math.log10(2e-15))))
    tri_set_names = [k for k in ast_sets if k.startswith(("A1_tri2_", "A2_tri2_"))]
    for sname in tri_set_names:
        nms = ast_sets[sname]
        tri2_sens["grid_variants"][sname] = {}
        is_3sig = sname.startswith("A1_")
        gap_hi_lm = -13.92 if is_3sig else -13.42
        for rule in ("max", "quad", "sum"):
            fm, idom, _ = combine_integrals(I_ast, nms, rule=rule)
            allowed = fm >= 1.0
            lbl, n_isl = ndi.label(allowed)
            areas = sorted([float((lbl == k).sum() * 0.02 * 0.025) for k in range(1, n_isl + 1)], reverse=True)
            # Check bridge across monochromatic gap [-15.28, gap_hi_lm]
            gap_idx = np.where((lm_ast >= -15.28) & (lm_ast <= gap_hi_lm))[0]
            col_counts = [int(allowed[:, j].sum()) for j in gap_idx]
            min_cells = min(col_counts)
            j_bot = int(gap_idx[int(np.argmin(col_counts))])
            bridged = bool(min_cells > 0)
            if bridged:
                min_sigs = [float(sig_ast[np.where(allowed[:, j])[0].min()]) for j in gap_idx]
                k_pk = int(np.argmax(min_sigs))
                bridge_min_sig = min_sigs[k_pk]
                bridge_pk_Mc = float(10.0 ** lm_ast[gap_idx[k_pk]])
            else:
                bridge_min_sig = None
                bridge_pk_Mc = None
            # Closed columns for all sigma in [-16.22, -13.0]
            col_ok = np.any(allowed, axis=0)
            mid_closed = np.where((lm_ast >= -16.22 - 1e-9) & (lm_ast <= -13.0 + 1e-9) & (~col_ok))[0]
            closed_gap = [float(10.0 ** lm_ast[mid_closed[0]]), float(10.0 ** lm_ast[mid_closed[-1]])] if len(mid_closed) else None
            # Main high-mass island left-most Mc (at any sigma): connected component containing Mc = 1e-12 Msun
            j_anchor = int(np.argmin(np.abs(lm_ast - (-12.0))))
            anchor_lbl = int(lbl[0, j_anchor])
            if anchor_lbl > 0:
                _, xi_main = np.where(lbl == anchor_lbl)
                main_any_lo = float(10.0 ** lm_ast[xi_main.min()])
                main_mono = allowed[0] & (lbl[0] == anchor_lbl)
                main_mono_lo = float(10.0 ** lm_ast[main_mono].min()) if np.any(main_mono) else None
            else:
                main_any_lo = None
                main_mono_lo = None
            # Mc = 2e-14 and 2e-15 on grid
            ok14 = np.where(allowed[:, j_2e14])[0]
            ok15 = np.where(allowed[:, j_2e15])[0]
            # Stray cells below 3e-16 Msun (log10 < -15.5)
            n_low_cells = int(np.sum(allowed & (lm_ast[None, :] < -15.5)))
            tri2_sens["grid_variants"][sname][rule] = {
                "n_islands": int(n_isl),
                "total_area_dex_sig": float(allowed.sum() * 0.02 * 0.025),
                "island_areas_dex_sig": areas,
                "bridge_exists": bridged,
                "bridge_min_sigma_peak": bridge_min_sig,
                "bridge_peak_Mc_Msun": bridge_pk_Mc,
                "bridge_min_vertical_cells": int(min_cells),
                "bridge_bottleneck_Mc_Msun": float(10.0 ** lm_ast[j_bot]),
                "bridge_bottleneck_max_f": float(min(fm[:, j_bot].max(), 1e3)),
                "closed_gap_all_sigma_Msun": closed_gap,
                "high_mass_any_sigma_lo_Mc_Msun": main_any_lo,
                "high_mass_mono_lo_Mc_Msun": main_mono_lo,
                "Mc_2e14_grid_sigma_range": [float(sig_ast[ok14[0]]), float(sig_ast[ok14[-1]])] if len(ok14) else None,
                "Mc_2e14_grid_peak_f": float(min(fm[:, j_2e14].max(), 1e3)),
                "Mc_2e14_grid_peak_sigma": float(sig_ast[int(np.argmax(fm[:, j_2e14]))]),
                "Mc_2e15_grid_sigma_range": [float(sig_ast[ok15[0]]), float(sig_ast[ok15[-1]])] if len(ok15) else None,
                "Mc_2e15_grid_peak_f": float(min(fm[:, j_2e15].max(), 1e3)),
                "Mc_2e15_grid_peak_sigma": float(sig_ast[int(np.argmax(fm[:, j_2e15]))]),
                "allowed_cells_below_3e16Msun": n_low_cells,
            }

    # High-resolution exact-mass sigma scans (dsig = 0.005, n_u = 4001, n_sig = 9.0) at Mc = 2e-14 and 2e-15 Msun
    sig_fine = np.arange(0.0, 2.5 + 1e-9, 0.005)
    exact_lms = np.array([math.log10(2e-15), math.log10(2e-14)])
    I_sh_fine = {nm: linear_integral_matrix(exact_lms, sig_fine, curves[nm], n_u=4001, n_sig=9.0) for nm in shared_ast}
    I_sh_f_max = np.max(np.stack(list(I_sh_fine.values()), axis=0), axis=0)
    I_sh_f_q2 = np.sum(np.stack([v * v for v in I_sh_fine.values()], axis=0), axis=0)
    I_sh_f_sum = np.sum(np.stack(list(I_sh_fine.values()), axis=0), axis=0)

    fine_specs = [
        ("2sig_lo18_trunc_f1", curves["esser2025_tri2_2sigma"], None),
        ("2sig_lo18_hold1e20g", curves["tri2_2sig_hold1e20g"], None),
        ("2sig_lo18_figE1_1e20g", curves["tri2_2sig_figE1_1e20g"], None),
        ("2sig_lo18_figE1_1e22g", curves["tri2_2sig_figE1_1e22g"], None),
        ("2sig_lo18_pureE1_f054_1e22g", curves["tri2_2sig_pureE1_1e22g"], None),
        ("2sig_lo17_trunc_f1", curves["esser2025_tri2_2sigma"], lm17),
        ("2sig_lo17_hold1e20g", curves["tri2_2sig_hold1e20g"], lm17),
        ("2sig_lo17_figE1_1e20g", curves["tri2_2sig_figE1_1e20g"], lm17),
        ("2sig_lo17_figE1_1e22g", curves["tri2_2sig_figE1_1e22g"], lm17),
        ("3sig_lo18_trunc_f1", curves["esser2025_tri2_3sigma"], None),
        ("3sig_lo18_hold1e20g", curves["tri2_3sig_hold1e20g"], None),
        ("3sig_lo18_figE1_1e20g", curves["tri2_3sig_figE1_1e20g"], None),
        ("3sig_lo18_figE1_1e22g", curves["tri2_3sig_figE1_1e22g"], None),
        ("3sig_lo18_pureE1_f078_1e22g", curves["tri2_3sig_pureE1_1e22g"], None),
        ("3sig_lo17_trunc_f1", curves["esser2025_tri2_3sigma"], lm17),
        ("3sig_lo17_hold1e20g", curves["tri2_3sig_hold1e20g"], lm17),
        ("3sig_lo17_figE1_1e20g", curves["tri2_3sig_figE1_1e20g"], lm17),
        ("3sig_lo17_figE1_1e22g", curves["tri2_3sig_figE1_1e22g"], lm17),
    ]
    for label, cv, ext_lo in fine_specs:
        I_t = linear_integral_matrix(exact_lms, sig_fine, cv, n_u=4001, n_sig=9.0, extend_left_const=ext_lo)
        rec = {}
        for k_mc, mc_tag in [(0, "Mc_2e15"), (1, "Mc_2e14")]:
            rec[mc_tag] = {}
            for rule, I_tot in [
                ("max", np.maximum(I_sh_f_max[:, k_mc], I_t[:, k_mc])),
                ("quad", np.sqrt(I_sh_f_q2[:, k_mc] + I_t[:, k_mc] ** 2)),
                ("sum", I_sh_f_sum[:, k_mc] + I_t[:, k_mc]),
            ]:
                with np.errstate(divide="ignore"):
                    fv = np.where(I_tot > 0, 1.0 / I_tot, np.inf)
                ok = np.where(fv >= 1.0)[0]
                im = int(np.argmax(fv))
                rec[mc_tag][rule] = {
                    "sigma_range": [float(sig_fine[ok[0]]), float(sig_fine[ok[-1]])] if len(ok) else None,
                    "peak_fmax": float(min(fv[im], 1e3)),
                    "sigma_at_peak": float(sig_fine[im]),
                }
        tri2_sens["fine_sigma_scans_exact_Mc"][label] = rec

    # Check the 4 boundary-step cells near 5.5e-17 Msun in A1_tri2_3sig_ext1e17g under smooth Leo T continuation above f=1
    xl, yl = curves["leane2026_leot_halpha_upper"]
    sl_l = (yl[-1] - yl[-5]) / (xl[-1] - xl[-5])
    xa_l = np.linspace(xl[-1] + 1e-4, xl[-1] + 0.5, 50)
    leot_smooth = (np.concatenate([xl, xa_l]), np.concatenate([yl, yl[-1] + sl_l * (xa_l - xl[-1])]))
    I_leot_smooth = linear_integral_matrix(lm_ast, sig_ast, leot_smooth, n_u=801, n_sig=8.0)
    fm_orig_17, _, _ = combine_integrals(I_ast, ast_sets["A1_tri2_3sig_ext1e17g"], "max")
    fm_quad_17, _, _ = combine_integrals(I_ast, ast_sets["A1_tri2_3sig_ext1e17g"], "quad")
    I_ast_smooth = dict(I_ast)
    I_ast_smooth["leane2026_leot_halpha_upper"] = I_leot_smooth
    fm_smooth_17, _, _ = combine_integrals(I_ast_smooth, ast_sets["A1_tri2_3sig_ext1e17g"], "max")
    low_m = lm_ast[None, :] < -15.5
    tri2_sens["leot_step_artifact_check"] = {
        "A1_ext1e17g_max_cells_below_3e16Msun": int(np.sum((fm_orig_17 >= 1.0) & low_m)),
        "A1_ext1e17g_max_peak_f_below_3e16Msun": float(np.max(fm_orig_17[:, lm_ast < -15.5])),
        "A1_ext1e17g_quad_cells_below_3e16Msun": int(np.sum((fm_quad_17 >= 1.0) & low_m)),
        "A1_ext1e17g_quad_peak_f_below_3e16Msun": float(np.max(fm_quad_17[:, lm_ast < -15.5])),
        "A1_ext1e17g_smoothLeoT_max_cells_below_3e16Msun": int(np.sum((fm_smooth_17 >= 1.0) & low_m)),
        "A1_ext1e17g_smoothLeoT_max_peak_f_below_3e16Msun": float(np.max(fm_smooth_17[:, lm_ast < -15.5])),
    }

    # Physical cooling-time taper check below 1e18 g: nu_eff(m)/nu(1e18) = (1 - tau_Bondi(m)/T) / (1 - tau_Bondi(1e18)/T)
    # using T = 13 Gyr and tau_Bondi(1e20 g) = 5 Myr (2612.13834 Eq. 1), plus 2x and 5x slower accretion tests
    I_sh_max_grid = np.max(np.stack([I_ast[nm] for nm in shared_ast], axis=0), axis=0)
    gap3_idx = np.where((lm_ast >= -15.28 - 1e-9) & (lm_ast <= -13.92 + 1e-9))[0]
    taper_check = {}
    for base_key in ("esser2025_tri2_3sigma", "tri2_3sig_figE1_1e22g"):
        xb, yb = curves[base_key]
        taper_check[base_key] = []
        for tau20_Myr in (5.0, 10.0, 25.0):
            m_cut_g = (tau20_Myr * 1e6 / 1.3e10) * 1e20
            lmg_add = np.linspace(math.log10(m_cut_g * 1.001), xb[0] + math.log10(M_SUN_G) - 1e-4, 200)
            mg_add = 10.0 ** lmg_add
            frac_ref = 1.0 - (tau20_Myr * 1e6 / 1.3e10) * (1e20 / ((10.0 ** xb[0]) * M_SUN_G))
            frac = (1.0 - (tau20_Myr * 1e6 / 1.3e10) * (1e20 / mg_add)) / frac_ref
            f_add = (10.0 ** yb[0]) / np.maximum(frac, 1e-6)
            cv_t = (np.concatenate([lmg_add - math.log10(M_SUN_G), xb]), np.concatenate([np.log10(f_add), yb]))
            I_t = linear_integral_matrix(lm_ast, sig_ast, cv_t, n_u=801, n_sig=8.0)
            with np.errstate(divide="ignore"):
                fm_t = np.where(np.maximum(I_sh_max_grid, I_t) > 0, 1.0 / np.maximum(I_sh_max_grid, I_t), np.inf)
            al_t = fm_t >= 1.0
            taper_check[base_key].append({
                "tau_Bondi_at_1e20g_Myr": tau20_Myr,
                "m_cutoff_g": m_cut_g,
                "bridge_exists": bool(all(np.any(al_t[:, j]) for j in gap3_idx)),
                "Mc_2e15_grid_peak_f": float(min(fm_t[:, j_2e15].max(), 1e3)),
                "total_area_dex_sig": float(al_t.sum() * 0.02 * 0.025),
            })
    tri2_sens["bondi_taper_3sig_check"] = taper_check

    # Exact-endpoint quadrature comparison (verifies zero step-cutoff quadrature bias on production areas)
    I_sh_ex = np.max(np.stack([linear_integral_exact_endpoints(lm_ast, sig_ast, curves[nm], n_u=801, n_sig=9.0) for nm in shared_ast], axis=0), axis=0)
    ex_audit = {}
    for sname_e, tri_key_e, lo_e in [
        ("A1_tri2_3sig", "esser2025_tri2_3sigma", None),
        ("A1_tri2_3sig_figE1_1e22g", "tri2_3sig_figE1_1e22g", None),
        ("A1_tri2_3sig_ext1e17g", "esser2025_tri2_3sigma", lm17),
        ("A2_tri2_2sig", "esser2025_tri2_2sigma", None),
        ("A2_tri2_2sig_hold1e20g", "tri2_2sig_hold1e20g", None),
        ("A2_tri2_2sig_figE1_1e20g", "tri2_2sig_figE1_1e20g", None),
        ("A2_tri2_2sig_figE1_1e22g", "tri2_2sig_figE1_1e22g", None),
    ]:
        Ie = linear_integral_exact_endpoints(lm_ast, sig_ast, curves[tri_key_e], n_u=801, n_sig=9.0, extend_left_const=lo_e)
        with np.errstate(divide="ignore"):
            fe = np.where(np.maximum(I_sh_ex, Ie) > 0, 1.0 / np.maximum(I_sh_ex, Ie), np.inf)
        a_ex = float((fe >= 1.0).sum() * 0.02 * 0.025)
        a_unif = tri2_sens["grid_variants"][sname_e]["max"]["total_area_dex_sig"]
        ex_audit[sname_e] = {
            "area_uniform": a_unif,
            "area_exact_endpoints": a_ex,
            "rel_diff": abs(a_ex - a_unif) / max(a_unif, 1e-12),
            "Mc_2e14_peak_f_exact_ep": float(min(fe[:, j_2e14].max(), 1e3)),
            "Mc_2e15_peak_f_exact_ep": float(min(fe[:, j_2e15].max(), 1e3)),
        }
    tri2_sens["exact_endpoint_quad_audit"] = ex_audit

    # Binary-separation Jensen-inequality & single+binary mixture audit + LN stellar IMF (f0 = 0.56) check
    R_sun_AU = 6.957e10 / 1.495978707e13
    lp = np.linspace(5.03 - 6.0 * 2.28, 5.03 + 6.0 * 2.28, 2001)
    dlp = lp[1] - lp[0]
    pdf_p = np.exp(-0.5 * ((lp - 5.03) / 2.28) ** 2) / (math.sqrt(2.0 * math.pi) * 2.28)
    D_AU = (2.0 * ((10.0 ** lp) / 365.25) ** 2) ** (1.0 / 3.0)
    r_lim = np.minimum((4.0 * R_sun_AU * D_AU ** 6) ** (1.0 / 7.0), D_AU)
    z_j = np.linspace(-8.0, 8.0, 801)
    wz_j = np.exp(-0.5 * z_j * z_j) / math.sqrt(2.0 * math.pi) * (z_j[1] - z_j[0])
    m_g_j = 2e-14 * M_SUN_G * np.exp(1.85 * z_j)
    mask18_j = m_g_j >= 1e18
    r_T_j = 142.0 * (m_g_j / 1e20) ** 2
    R_eff_D = wz_j @ (np.sqrt(np.minimum(r_T_j[:, None], r_lim[None, :]) / r_T_j[:, None]) * mask18_j[:, None])
    R_mean_appE = float(np.sum(R_eff_D * pdf_p) * dlp)
    R_single_j = float(np.sum(wz_j * (mask18_j & (m_g_j <= 1e21))))
    jensen_rows = []
    for M_star in (0.4, 0.6, 0.8):
        X_f1 = 0.95 * (3.8 * (M_star ** 0.69) - 0.88)
        P_bin_ex = 1.0 - float(np.sum(np.exp(-X_f1 * R_eff_D) * pdf_p) * dlp)
        P_mix_035 = 0.65 * (1.0 - math.exp(-X_f1 * R_single_j)) + 0.35 * P_bin_ex
        jensen_rows.append({
            "M_star_Msun": M_star,
            "eta_nu": X_f1,
            "f_eff_AppE_mean": R_mean_appE,
            "f_eff_Jensen_bin_only_fb1": -math.log(1.0 - P_bin_ex) / X_f1,
            "f_eff_TriII_mix_fb035": -math.log(1.0 - P_mix_035) / X_f1,
        })
    # Tri II LN stellar IMF (f0 = 0.56 at 2sigma, Fig. 5 of 2503.03352) + Fig. E.1 to 1e22 g
    cv_ln22 = (lm_E1_vec.copy(), np.log10(0.56 / r_E1_vec))
    I_sh_ln = np.max(np.stack([linear_integral_exact_endpoints(np.array([math.log10(2e-14)]), sig_fine, curves[nm], n_u=801, n_sig=9.0)[:, 0] for nm in shared_ast], axis=0), axis=0)
    I_ln22 = linear_integral_exact_endpoints(np.array([math.log10(2e-14)]), sig_fine, cv_ln22, n_u=801, n_sig=9.0)[:, 0]
    f_ln22 = 1.0 / np.maximum(I_sh_ln, I_ln22)
    tri2_sens["jensen_and_ln_imf_audit"] = {
        "benchmark": {"Mc_Msun": 2e-14, "sigma": 1.85, "f_PBH": 1.0, "TriII_2sig_BPL_limit": 0.54},
        "stellar_mass_rows": jensen_rows,
        "TriII_LN_IMF_f056_figE1_1e22g_Mc2e14_peak_f": float(f_ln22.max()),
        "TriII_LN_IMF_f056_figE1_1e22g_Mc2e14_peak_sigma": float(sig_fine[int(np.argmax(f_ln22))]),
    }

    # Explicit high-sigma (sigma in [0, 10]) exclusion audit for closed Tri II, evaporation, and Window 3 benchmarks
    sig_10 = np.arange(0.0, 10.0 + 1e-9, 0.05)
    hi_sig_audit = {}
    for lbl_e, Mc_e in [("A0_primary_Mc4e17", 4e-17), ("A0_primary_Mc1e16", 1e-16)]:
        lm_e = np.array([math.log10(Mc_e)])
        I_sh_e = np.max(np.stack([linear_integral_exact_endpoints(lm_e, sig_10, curves[nm], n_u=801, n_sig=9.0)[:, 0] for nm in shared_ast], axis=0), axis=0)
        f_e = 1.0 / np.maximum(I_sh_e, 1e-30)
        hi_sig_audit[lbl_e] = {
            "max_f_over_sigma_0_10": float(f_e.max()),
            "sigma_at_max": float(sig_10[int(np.argmax(f_e))]),
            "f_at_sigma_10": float(f_e[-1]),
        }
    for lbl_h, Mc_h, tri_h, lo_h in [
        ("2sig_figE1_1e22g_Mc2e14", 2e-14, "tri2_2sig_figE1_1e22g", None),
        ("2sig_ext17_figE1_1e20g_Mc2e14", 2e-14, "tri2_2sig_figE1_1e20g", lm17),
        ("3sig_ext17_trunc_Mc2e15", 2e-15, "esser2025_tri2_3sigma", lm17),
        ("3sig_ext17_figE1_1e22g_Mc2e15", 2e-15, "tri2_3sig_figE1_1e22g", lm17),
    ]:
        lm_h = np.array([math.log10(Mc_h)])
        I_sh_h = np.max(np.stack([linear_integral_exact_endpoints(lm_h, sig_10, curves[nm], n_u=801, n_sig=9.0)[:, 0] for nm in shared_ast], axis=0), axis=0)
        I_t_h = linear_integral_exact_endpoints(lm_h, sig_10, curves[tri_h], n_u=801, n_sig=9.0, extend_left_const=lo_h)[:, 0]
        f_h = 1.0 / np.maximum(I_sh_h, I_t_h)
        hi_sig_audit[lbl_h] = {
            "max_f_over_sigma_0_10": float(f_h.max()),
            "sigma_at_max": float(sig_10[int(np.argmax(f_h))]),
            "f_at_sigma_10": float(f_h[-1]),
        }
    # Window 3 (25-100 Msun) over sigma in [3.6, 10.0] for extreme B2_noOGLE_noGW_noDyn
    lm_w3_hi = np.linspace(math.log10(25.0), math.log10(100.0), 31)
    sig_w3_hi = np.arange(3.6, 10.0 + 1e-9, 0.2)
    nms_w3_ext = [x for x in base_names if x != "OGLEhc"] + ["leane2026_leot_halpha_upper", "agius2024_cmb_conservative_sph"]
    I_w3_hi = {nm: linear_integral_exact_endpoints(lm_w3_hi, sig_w3_hi, curves[nm], n_u=801, n_sig=9.0) for nm in nms_w3_ext}
    fm_w3_hi, id_w3_hi, _ = combine_integrals(I_w3_hi, nms_w3_ext, "max")
    bi_h, bj_h = np.unravel_index(int(np.argmax(fm_w3_hi)), fm_w3_hi.shape)
    hi_sig_audit["W3_25_100_B2_noOGLE_noGW_noDyn_sigma_3p6_10"] = {
        "max_f": float(fm_w3_hi[bi_h, bj_h]),
        "Mc_at_max_Msun": float(10.0 ** lm_w3_hi[bj_h]),
        "sigma_at_max": float(sig_w3_hi[bi_h]),
        "dom_constraint": nms_w3_ext[int(id_w3_hi[bi_h, bj_h])],
        "max_f_at_sigma_10": float(fm_w3_hi[-1].max()),
    }
    tri2_sens["high_sigma_up_to_10_audit"] = hi_sig_audit

    # Critical cutoff thresholds (exact bisection) + steep-bound f>1 continuation invariance check
    from scipy import optimize
    def _ext_pl(curve, side, dlogM=1.0, n_fit=5):
        xc, yc = curve
        if side == "right":
            sl = (yc[-1] - yc[-n_fit]) / (xc[-1] - xc[-n_fit])
            xa = np.linspace(xc[-1] + 1e-4, xc[-1] + dlogM, 60)
            return np.concatenate([xc, xa]), np.concatenate([yc, yc[-1] + sl * (xa - xc[-1])])
        sl = (yc[n_fit - 1] - yc[0]) / (xc[n_fit - 1] - xc[0])
        xa = np.linspace(xc[0] - dlogM, xc[0] - 1e-4, 60)
        return np.concatenate([xa, xc]), np.concatenate([yc[0] + sl * (xa - xc[0]), yc])

    curves_steep = dict(curves)
    for k_st, sd in [
        ("berteaud2022_integral_spi", "right"), ("iguaz2021_cxb_fPs1_noBG", "right"),
        ("leane2026_leot_halpha_upper", "right"), ("EGR", "right"), ("Voyager", "right"), ("SUB", "left"),
    ]:
        curves_steep[k_st] = _ext_pl(curves[k_st], sd)
    sig_crit = np.arange(0.0, 2.2 + 1e-9, 0.005)
    lm_crit_pts = np.array([math.log10(2e-15), math.log10(2e-14)])
    I_sh_cr0 = np.max(np.stack([linear_integral_exact_endpoints(lm_crit_pts, sig_crit, curves[nm], n_u=801, n_sig=9.0) for nm in shared_ast], axis=0), axis=0)
    I_sh_crS = np.max(np.stack([linear_integral_exact_endpoints(lm_crit_pts, sig_crit, curves_steep[nm], n_u=801, n_sig=9.0) for nm in shared_ast], axis=0), axis=0)
    steep_diff = {}
    for lbl_s, kmc, nm_s, lo_s in [
        ("2sig_figE1_1e20g_Mc2e14", 1, "tri2_2sig_figE1_1e20g", None),
        ("2sig_figE1_1e22g_Mc2e14", 1, "tri2_2sig_figE1_1e22g", None),
        ("3sig_figE1_1e22g_Mc2e15", 0, "tri2_3sig_figE1_1e22g", None),
        ("3sig_ext1e17g_Mc2e15", 0, "esser2025_tri2_3sigma", lm17),
    ]:
        It_s = linear_integral_exact_endpoints(lm_crit_pts, sig_crit, curves[nm_s], n_u=801, n_sig=9.0, extend_left_const=lo_s)[:, kmc]
        f0_s = 1.0 / np.maximum(I_sh_cr0[:, kmc], It_s)
        f1_s = 1.0 / np.maximum(I_sh_crS[:, kmc], It_s)
        steep_diff[lbl_s] = {"peak_orig": float(f0_s.max()), "peak_steep_ext": float(f1_s.max()), "abs_diff": float(abs(f0_s.max() - f1_s.max()))}

    # Exact M_hi_crit along Fig. E.1 where Mc = 2e-14 Msun closes (2sigma, max rule)
    def _peak_2e14_Mhi(lmg_hi, cv_full):
        lm_hi = lmg_hi - math.log10(M_SUN_G)
        xf, yf = cv_full
        m = xf <= lm_hi
        xc = np.concatenate([xf[m], [lm_hi]])
        yc = np.concatenate([yf[m], [float(np.interp(lm_hi, xf, yf))]])
        It = linear_integral_exact_endpoints(np.array([math.log10(2e-14)]), sig_crit, (xc, yc), n_u=801, n_sig=9.0)[:, 0]
        return float((1.0 / np.maximum(I_sh_cr0[:, 1], It)).max())

    m_hi_crit = {}
    for lbl_hi, cv_f in [
        ("Fig7_joined_FigE1_BPL", curves["tri2_2sig_figE1_1e22g"]),
        ("Pure_FigE1_BPL_f054", curves["tri2_2sig_pureE1_1e22g"]),
        ("Pure_FigE1_LN_f056", cv_ln22),
    ]:
        r_hi = float(optimize.brentq(lambda lmg: _peak_2e14_Mhi(lmg, cv_f) - 1.0, 19.9, 21.5, xtol=1e-4))
        m_hi_crit[lbl_hi] = {"M_hi_crit_g": 10.0 ** r_hi, "log10_M_hi_crit_g": r_hi, "dex_above_1e20g": r_hi - 20.0}

    # Exact M_lo_crit where Tri II 3sigma bridge breaks (max rule)
    lm_gap_c = np.arange(-15.28, -13.92 + 1e-9, 0.02)
    sig_gap_c = np.arange(0.8, 1.8 + 1e-9, 0.01)
    I_sh_gap_c = np.max(np.stack([linear_integral_exact_endpoints(lm_gap_c, sig_gap_c, curves[nm], n_u=601, n_sig=9.0) for nm in shared_ast], axis=0), axis=0)
    def _bot_3sig_Mlo(lmg_lo, base_k):
        lm_lo = lmg_lo - math.log10(M_SUN_G)
        It = linear_integral_exact_endpoints(lm_gap_c, sig_gap_c, curves[base_k], n_u=601, n_sig=9.0, extend_left_const=lm_lo)
        fv = 1.0 / np.maximum(I_sh_gap_c, It)
        col_max = fv.max(axis=0)
        return float(col_max.min()), float(10.0 ** lm_gap_c[int(np.argmin(col_max))])

    m_lo_crit = {}
    for base_k in ("esser2025_tri2_3sigma", "tri2_3sig_figE1_1e20g", "tri2_3sig_figE1_1e22g", "tri2_3sig_hold1e20g"):
        r_lo = float(optimize.brentq(lambda lmg: _bot_3sig_Mlo(lmg, base_k)[0] - 1.0, 17.0, 18.0, xtol=1e-4))
        _, mc_b = _bot_3sig_Mlo(r_lo, base_k)
        m_lo_crit[base_k] = {"M_lo_crit_g": 10.0 ** r_lo, "log10_M_lo_crit_g": r_lo, "dex_below_1e18g": 18.0 - r_lo, "bottleneck_Mc_Msun": mc_b}

    # Endpoint log-log slopes |d ln f / d ln M| at f = 1 and steep-bound grid area shift
    endpoint_slopes = {}
    for nm_sl, sd_sl in [
        ("berteaud2022_integral_spi", "right"), ("iguaz2021_cxb_fPs1_noBG", "right"),
        ("leane2026_leot_halpha_upper", "right"), ("EGR", "right"), ("Voyager", "right"),
        ("SUB", "left"), ("esser2025_tri2_2sigma", "right"), ("esser2025_tri2_3sigma", "right"),
    ]:
        xs, ys = curves[nm_sl]
        sl5 = (ys[-1] - ys[-5]) / (xs[-1] - xs[-5]) if sd_sl == "right" else (ys[4] - ys[0]) / (xs[4] - xs[0])
        endpoint_slopes[nm_sl] = float(sl5)
    I_ast_steep_all = dict(I_ast)
    for k_st in ("berteaud2022_integral_spi", "iguaz2021_cxb_fPs1_noBG", "leane2026_leot_halpha_upper", "EGR", "Voyager", "SUB"):
        I_ast_steep_all[k_st] = linear_integral_matrix(lm_ast, sig_ast, curves_steep[k_st], n_u=801, n_sig=8.0)
    steep_area_shifts = {}
    for s_ar in ("A0_no_surv", "A1_tri2_3sig", "A2_tri2_2sig", "A2_tri2_2sig_figE1_1e22g"):
        fm0_a, _, _ = combine_integrals(I_ast, ast_sets[s_ar], "max")
        fm1_a, _, _ = combine_integrals(I_ast_steep_all, ast_sets[s_ar], "max")
        a0_a = float((fm0_a >= 1.0).sum() * 0.02 * 0.025)
        a1_a = float((fm1_a >= 1.0).sum() * 0.02 * 0.025)
        steep_area_shifts[s_ar] = {"area_orig": a0_a, "area_steep_ext": a1_a, "rel_diff": (a1_a - a0_a) / a0_a}

    # Tail convergence check: analytic continuation of Fig. E.1 past 1e22 g to 1e23 g at (2e-14 Msun, sigma=1.85)
    x22_t, y22_t = curves["tri2_2sig_figE1_1e22g"]
    sl22_t = (y22_t[-1] - y22_t[-20]) / (x22_t[-1] - x22_t[-20])
    xa23_t = np.linspace(x22_t[-1] + 1e-4, x22_t[-1] + 1.0, 200)
    cv23_t = (np.concatenate([x22_t, xa23_t]), np.concatenate([y22_t, y22_t[-1] + sl22_t * (xa23_t - x22_t[-1])]))
    I22_t = float(linear_integral_exact_endpoints(np.array([math.log10(2e-14)]), np.array([1.85]), (x22_t, y22_t), n_u=801, n_sig=9.0)[0, 0])
    I23_t = float(linear_integral_exact_endpoints(np.array([math.log10(2e-14)]), np.array([1.85]), cv23_t, n_u=801, n_sig=9.0)[0, 0])

    tri2_sens["critical_cutoff_thresholds"] = {
        "endpoint_slopes_dlogf_dlogM": endpoint_slopes,
        "steep_bounds_above_f1_area_shifts": steep_area_shifts,
        "steep_bounds_above_f1_invariance": steep_diff,
        "figE1_above_1e22g_tail_check": {
            "Mc_Msun": 2e-14, "sigma": 1.85, "tail_slope_at_1e22g": float(sl22_t),
            "I_to_1e22g": I22_t, "I_to_1e23g": I23_t, "abs_diff": I23_t - I22_t, "rel_diff": (I23_t - I22_t) / I22_t,
        },
        "M_hi_crit_2sig_Mc2e14": m_hi_crit,
        "M_lo_crit_3sig_bridge": m_lo_crit,
    }

    # Exact closed-form piecewise-analytic erfcx cross-check on 9 key benchmarks (zero quadrature error, zero warnings)
    def _exact_piecewise_analytic_I(Mc_q, sig_q, cv_q, lo_q=None):
        xq, yq = cv_q
        if lo_q is not None and lo_q < xq[0]:
            xq = np.concatenate([[lo_q], xq])
            yq = np.concatenate([[yq[0]], yq])
        if sig_q < 1e-12:
            lm = math.log10(Mc_q)
            return float(10.0 ** (-np.interp(lm, xq, yq))) if xq[0] <= lm <= xq[-1] else 0.0
        lmc_q = math.log10(Mc_q)
        ln10 = math.log(10.0)
        z = (xq - lmc_q) * ln10 / sig_q
        z0, z1 = z[:-1], z[1:]
        y0, y1 = yq[:-1], yq[1:]
        s = (y1 - y0) / (xq[1:] - xq[:-1])
        inv_s2 = 1.0 / math.sqrt(2.0)
        a = (z0 + s * sig_q) * inv_s2
        b = (z1 + s * sig_q) * inv_s2
        e0 = -y0 * ln10 - 0.5 * z0 * z0
        e1 = -y1 * ln10 - 0.5 * z1 * z1
        c = -y0 * ln10 + s * sig_q * z0 + 0.5 * (s * sig_q) ** 2
        tot = 0.0
        for k in range(len(s)):
            ak, bk = float(a[k]), float(b[k])
            if ak >= 0.0:
                tot += 0.5 * (math.exp(e0[k]) * float(special.erfcx(ak)) - math.exp(e1[k]) * float(special.erfcx(bk)))
            elif bk <= 0.0:
                tot += 0.5 * (math.exp(e1[k]) * float(special.erfcx(-bk)) - math.exp(e0[k]) * float(special.erfcx(-ak)))
            else:
                tot += math.exp(c[k]) - 0.5 * (math.exp(e0[k]) * float(special.erfcx(-ak)) + math.exp(e1[k]) * float(special.erfcx(bk)))
        return float(tot)

    aq_rows = {}
    for lbl_q, Mc_q, sig_q, tk_q, lo_q in [
        ("2sig_trunc_Mc2e14_sig1.83", 2e-14, 1.83, "esser2025_tri2_2sigma", None),
        ("2sig_hold20_Mc2e14_sig1.83", 2e-14, 1.83, "tri2_2sig_hold1e20g", None),
        ("2sig_figE1_20_Mc2e14_sig1.83", 2e-14, 1.83, "tri2_2sig_figE1_1e20g", None),
        ("2sig_figE1_22_Mc2e14_sig1.85", 2e-14, 1.85, "tri2_2sig_figE1_1e22g", None),
        ("3sig_trunc_Mc2e15_sig1.45", 2e-15, 1.45, "esser2025_tri2_3sigma", None),
        ("3sig_ext17_Mc2e15_sig1.45", 2e-15, 1.45, "esser2025_tri2_3sigma", lm17),
        ("3sig_ext17_figE1_22_Mc2e15_sig1.45", 2e-15, 1.45, "tri2_3sig_figE1_1e22g", lm17),
        ("EGR_Mc2e14_sig1.84", 2e-14, 1.84, "EGR", None),
        ("LeoT_Mc4e17_sig0.5", 4e-17, 0.5, "leane2026_leot_halpha_upper", None),
        ("Berteaud22_Mc1e16_sig0.5", 1e-16, 0.5, "berteaud2022_integral_spi", None),
        ("Iguaz21_Mc4e17_sig0.5", 4e-17, 0.5, "iguaz2021_cxb_fPs1_noBG", None),
    ]:
        Ia = _exact_piecewise_analytic_I(Mc_q, sig_q, curves[tk_q], lo_q)
        Iu = float(linear_integral_matrix(np.array([math.log10(Mc_q)]), np.array([sig_q]), curves[tk_q], n_u=4001, n_sig=9.0, extend_left_const=lo_q)[0, 0])
        Ie = float(linear_integral_exact_endpoints(np.array([math.log10(Mc_q)]), np.array([sig_q]), curves[tk_q], n_u=801, n_sig=9.0, extend_left_const=lo_q)[0, 0])
        aq_rows[lbl_q] = {
            "I_exact_analytic_erfcx": Ia, "I_unif_4001": Iu, "I_exact_ep_801": Ie,
            "rel_diff_unif_4001": abs(Iu - Ia) / Ia, "rel_diff_exact_ep_801": abs(Ie - Ia) / Ia,
        }
    tri2_sens["exact_analytic_erfcx_crosscheck"] = aq_rows

    (OUT / "tri2_edge_sensitivity.json").write_text(json.dumps(tri2_sens, indent=2))
    print("  Saved tri2_edge_sensitivity.json")
    print(f"  2sig exact Mc=2e-14 [max]: trunc={tri2_sens['fine_sigma_scans_exact_Mc']['2sig_lo18_trunc_f1']['Mc_2e14']['max']['sigma_range']} | hold1e20={tri2_sens['fine_sigma_scans_exact_Mc']['2sig_lo18_hold1e20g']['Mc_2e14']['max']['sigma_range']} | figE1_1e20={tri2_sens['fine_sigma_scans_exact_Mc']['2sig_lo18_figE1_1e20g']['Mc_2e14']['max']['sigma_range']} | figE1_1e22={tri2_sens['fine_sigma_scans_exact_Mc']['2sig_lo18_figE1_1e22g']['Mc_2e14']['max']['sigma_range']} (pk={tri2_sens['fine_sigma_scans_exact_Mc']['2sig_lo18_figE1_1e22g']['Mc_2e14']['max']['peak_fmax']:.3f})")
    print(f"  3sig bridge [max]: lo18_trunc={tri2_sens['grid_variants']['A1_tri2_3sig']['max']['bridge_min_sigma_peak']} | lo18_figE1_22={tri2_sens['grid_variants']['A1_tri2_3sig_figE1_1e22g']['max']['bridge_min_sigma_peak']} | lo17_trunc={tri2_sens['grid_variants']['A1_tri2_3sig_ext1e17g']['max']['bridge_exists']} (@2e-15 pk={tri2_sens['grid_variants']['A1_tri2_3sig_ext1e17g']['max']['Mc_2e15_grid_peak_f']:.3f})")

    # 5c. Dedicated Evaporation-Edge Photon-Limit Sensitivity Suite
    print("\n[6c] Computing dedicated evaporation-edge photon-limit sensitivity suite...")
    evap_sens = {"curve_properties": {}, "baseline_matrix": {}, "exact_Mc_scans": {}, "low_mass_tail_check": {}}
    for cv_k in [
        "EGR", "leane2026_leot_halpha_upper", "laha2020_integral",
        "iguaz2021_cxb_fPs1_noBG", "berteaud2022_integral_spi",
        "berteaud2022_integral_spi_unclipped", "berteaud2022_spi_lo30pct", "berteaud2022_spi_hi30pct",
    ]:
        xv, yv = curves[cv_k]
        # exact f=1 crossing
        if yv[-1] >= 0.0 and yv[0] < 0.0:
            k_c = int(np.where(yv >= 0.0)[0][0])
            if k_c > 0 and yv[k_c] > yv[k_c - 1]:
                lm_c = float(xv[k_c - 1] + (0.0 - yv[k_c - 1]) / (yv[k_c] - yv[k_c - 1]) * (xv[k_c] - xv[k_c - 1]))
            else:
                lm_c = float(xv[k_c])
        else:
            lm_c = float(xv[-1])
        evap_sens["curve_properties"][cv_k] = {
            "n_points": int(len(xv)),
            "M_min_g": float((10.0 ** xv[0]) * M_SUN_G),
            "M_max_g": float((10.0 ** xv[-1]) * M_SUN_G),
            "M_f1_crossing_g": float((10.0 ** lm_c) * M_SUN_G),
            "M_f1_crossing_Msun": float(10.0 ** lm_c),
            "f_at_max_M": float(10.0 ** yv[-1]),
            "f_at_4e17Msun": float(10.0 ** np.interp(math.log10(4e-17), xv, yv)) if xv[0] <= math.log10(4e-17) <= xv[-1] else None,
            "f_at_1e16Msun": float(10.0 ** np.interp(-16.0, xv, yv)) if xv[0] <= -16.0 <= xv[-1] else None,
        }

    evap_baselines = [
        ("pre2026_EGR", ast_sets["A0_pre2026"]),
        ("leot_only_prior_rev", shared_ast_leot),
        ("noBG_laha20_direct", shared_ast_leot + ["laha2020_integral"]),
        ("noBG_iguaz21_v2_fPs1", shared_ast_leot + ["iguaz2021_cxb_fPs1_noBG", "laha2020_integral"]),
        ("noBG_spi_2e17_bracket", shared_ast_leot + ["iguaz2021_cxb_fPs1_noBG", "berteaud2022_spi_nobg_2e17_bracket"]),
        ("spi_Fig3_f1_only", shared_ast_leot + ["berteaud2022_integral_spi"]),
        ("primary_spi_Fig3_f1_plus_iguaz21", shared_ast),
        ("spi_unclipped_f1p5_plus_iguaz21", shared_ast_leot + ["berteaud2022_integral_spi_unclipped", "iguaz2021_cxb_fPs1_noBG"]),
        ("spi_pl30_cont_plus_iguaz21", shared_ast_leot + ["berteaud2022_spi_pl30", "iguaz2021_cxb_fPs1_noBG"]),
        ("spi_pl15_cont_plus_iguaz21", shared_ast_leot + ["berteaud2022_spi_pl15", "iguaz2021_cxb_fPs1_noBG"]),
        ("spi_halo_lo30pct_plus_iguaz21", shared_ast_leot + ["berteaud2022_spi_lo30pct", "iguaz2021_cxb_fPs1_noBG"]),
        ("spi_halo_hi30pct_plus_iguaz21", shared_ast_leot + ["berteaud2022_spi_hi30pct", "iguaz2021_cxb_fPs1_noBG"]),
    ]
    j_4e17 = int(np.argmin(np.abs(lm_ast - math.log10(4e-17))))
    j_1e16 = int(np.argmin(np.abs(lm_ast - (-16.0))))
    j_2e16 = int(np.argmin(np.abs(lm_ast - math.log10(2e-16))))
    for eb_name, eb_nms in evap_baselines:
        evap_sens["baseline_matrix"][eb_name] = {}
        for ax_tag, tri_add in [
            ("A0_no_surv", []),
            ("A1_tri2_3sig", ["esser2025_tri2_3sigma"]),
            ("A1_tri2_3sig_figE1_1e22g", ["tri2_3sig_figE1_1e22g"]),
            ("A1_tri2_3sig_ext1e17g", ["tri2_3sig_ext1e17g"]),
            ("A2_tri2_2sig", ["esser2025_tri2_2sigma"]),
            ("A2_tri2_2sig_figE1_1e22g", ["tri2_2sig_figE1_1e22g"]),
        ]:
            evap_sens["baseline_matrix"][eb_name][ax_tag] = {}
            for rule in ("max", "quad", "sum"):
                fm_e, id_e, _ = combine_integrals(I_ast, eb_nms + tri_add, rule=rule)
                al_e = fm_e >= 1.0
                lbl4, n4 = ndi.label(al_e)
                lbl8, n8 = ndi.label(al_e, structure=np.ones((3, 3)))
                areas8 = sorted([float((lbl8 == k).sum() * 0.02 * 0.025) for k in range(1, n8 + 1)], reverse=True)
                mono_ok = al_e[0]
                _, xi_ok = np.where(al_e)
                lo_mask = al_e & (lm_ast[None, :] < -15.2)
                lo_mono = al_e[0] & (lm_ast < -15.2)
                evap_sens["baseline_matrix"][eb_name][ax_tag][rule] = {
                    "total_area_dex_sig": float(al_e.sum() * 0.02 * 0.025),
                    "n_islands_4conn": int(n4),
                    "n_islands_8conn": int(n8),
                    "island_areas_8conn": areas8,
                    "mono_lo_Msun": float(10.0 ** lm_ast[mono_ok].min()) if np.any(mono_ok) else None,
                    "mono_lo_g": float((10.0 ** lm_ast[mono_ok].min()) * M_SUN_G) if np.any(mono_ok) else None,
                    "any_sigma_lo_Msun": float(10.0 ** lm_ast[xi_ok.min()]) if len(xi_ok) else None,
                    "max_sigma_full": float(sig_ast[np.where(al_e)[0].max()]) if np.any(al_e) else None,
                    "low_region_area_Mc_lt_6p3e16": float(lo_mask.sum() * 0.02 * 0.025),
                    "low_region_max_sigma": float(sig_ast[np.where(lo_mask)[0].max()]) if np.any(lo_mask) else None,
                    "low_region_mono_range_Msun": [float(10.0 ** lm_ast[lo_mono].min()), float(10.0 ** lm_ast[lo_mono].max())] if np.any(lo_mono) else None,
                    "Mc_4e17_mono_f": float(min(fm_e[0, j_4e17], 1e3)),
                    "Mc_4e17_max_f": float(min(fm_e[:, j_4e17].max(), 1e3)),
                    "Mc_1e16_mono_f": float(min(fm_e[0, j_1e16], 1e3)),
                    "Mc_1e16_max_f": float(min(fm_e[:, j_1e16].max(), 1e3)),
                    "Mc_1e16_allowed": bool(np.any(al_e[:, j_1e16])),
                    "Mc_2e16_mono_f": float(min(fm_e[0, j_2e16], 1e3)),
                    "Mc_2e16_max_f": float(min(fm_e[:, j_2e16].max(), 1e3)),
                    "Mc_2e16_allowed": bool(np.any(al_e[:, j_2e16])),
                }

    # Exact-Mc high-res sigma scans (dsig = 0.005, n_u = 4001, exact endpoints) at Mc = 4e-17, 1e-16, 2e-16 Msun
    evap_exact_lms = np.array([math.log10(4e-17), -16.0, math.log10(2e-16)])
    sig_ef = np.arange(0.0, 3.0 + 1e-9, 0.005)
    I_eb_cache = {}
    for nm_ec in set(sum([nms for _, nms in evap_baselines], [])):
        I_eb_cache[nm_ec] = linear_integral_exact_endpoints(evap_exact_lms, sig_ef, curves[nm_ec], n_u=1201, n_sig=9.0)
    for eb_name, eb_nms in evap_baselines:
        I_m = np.max(np.stack([I_eb_cache[nm] for nm in eb_nms], axis=0), axis=0)
        with np.errstate(divide="ignore"):
            fm_ec = np.where(I_m > 0, 1.0 / I_m, np.inf)
        rec_e = {}
        for k_m, m_lbl in [(0, "Mc_4e17"), (1, "Mc_1e16"), (2, "Mc_2e16")]:
            ok = np.where(fm_ec[:, k_m] >= 1.0)[0]
            im = int(np.argmax(fm_ec[:, k_m]))
            rec_e[m_lbl] = {
                "f_mono": float(min(fm_ec[0, k_m], 1e3)),
                "f_sig0p5": float(min(fm_ec[int(round(0.5 / 0.005)), k_m], 1e3)),
                "f_sig1p0": float(min(fm_ec[int(round(1.0 / 0.005)), k_m], 1e3)),
                "peak_f": float(min(fm_ec[im, k_m], 1e3)),
                "sigma_at_peak": float(sig_ef[im]),
                "allowed_sigma_range": [float(sig_ef[ok[0]]), float(sig_ef[ok[-1]])] if len(ok) else None,
            }
        evap_sens["exact_Mc_scans"][eb_name] = rec_e

    # Verify low-mass domain edge of Berteaud+22 below 2.14e16 g:
    # Because Berteaud+22 use primary Hawking photons in 51 keV - 8 MeV, for M < 2e16 g (T_BH > 530 keV)
    # the primary photon peak moves above 8 MeV and in-band primary flux scales as (1/M)*w^4*(T/E) ~ M^{+2},
    # so primary-photon f_max weakens (~M^{-2}) or stays >= f(2.14e16 g), strictly subdominant to Leo T Halpha/EGR/Voyager.
    xb0, yb0 = curves["berteaud2022_integral_spi"]
    lm_blo = np.linspace(math.log10(1e15 / M_SUN_G), xb0[0] - 1e-4, 60)
    b22_loflat = (np.concatenate([lm_blo, xb0]), np.concatenate([np.full_like(lm_blo, yb0[0]), yb0]))
    I_b22_loflat = linear_integral_matrix(lm_ast, sig_ast, b22_loflat, n_u=801, n_sig=8.0)
    I_ast_loflat = dict(I_ast)
    I_ast_loflat["berteaud2022_integral_spi"] = I_b22_loflat
    for s_lc in ("A0_no_surv", "A2_tri2_2sig"):
        f0_l, _, _ = combine_integrals(I_ast, ast_sets[s_lc], "max")
        f1_l, _, _ = combine_integrals(I_ast_loflat, ast_sets[s_lc], "max")
        m_fin = (f0_l >= 0.5) & np.isfinite(f0_l) & np.isfinite(f1_l)
        evap_sens["low_mass_tail_check"][s_lc] = {
            "area_orig": float((f0_l >= 1.0).sum() * 0.02 * 0.025),
            "area_b22_flat_to_1e15g": float((f1_l >= 1.0).sum() * 0.02 * 0.025),
            "max_rel_f_diff_in_allowed": float(np.max(np.abs(f1_l[m_fin] - f0_l[m_fin]) / np.maximum(f0_l[m_fin], 1e-12))) if np.any(m_fin) else 0.0,
        }

    # Mass-function Hawking-evaporation time-evolution check (Gorton & Green 2024, arXiv:2403.03839 Eq. 12, m_* = 5e14 g)
    m_star_msun = 5e14 / M_SUN_G
    z_ev, w_ev0 = build_u_grid(4001, 9.0)
    mf_ev_rows = []
    for Mc_e, sig_e in [(1e-16, 0.5), (2.5e-16, 0.8), (5.75e-16, 1.10), (5.75e-13, 2.40)]:
        mi = Mc_e * np.exp(sig_e * z_ev)
        surv = mi > m_star_msun
        m_now = np.where(surv, np.maximum(mi**3 - m_star_msun**3, 0.0) ** (1.0 / 3.0), 0.0)
        frac_surv = float(np.sum(np.where(surv, m_now / mi, 0.0) * w_ev0))
        w_now = np.where(surv, (m_now / mi) * w_ev0 / frac_surv, 0.0)
        row_e = {"Mc_Msun": Mc_e, "sigma": sig_e, "mass_surv_frac": frac_surv}
        for nm_e in ("berteaud2022_integral_spi", "iguaz2021_cxb_fPs1_noBG", "leane2026_leot_halpha_upper"):
            I0 = float(inv_fmax_on_grid(np.log10(mi), curves[nm_e]) @ w_ev0)
            I1 = float(np.sum(np.where(surv, inv_fmax_on_grid(np.log10(np.maximum(m_now, 1e-30)), curves[nm_e]), 0.0) * w_now))
            row_e[nm_e] = {"I_init": I0, "I_evolved": I1, "rel_diff": abs(I1 - I0) / max(I0, 1e-30)}
        mf_ev_rows.append(row_e)
    evap_sens["mf_evaporation_time_evolution_check"] = mf_ev_rows

    # [6c-2] First-principles Regge-Wheeler spin-1 greybody validation, physical SPI Wien continuation
    # above f=1 (51-8000 keV, 22 bins from 2202.07483 Table 1/Fig. 1), direct 22-bin spectral chi^2
    # convolution (Minkowski-inequality audit), Fig. 2 NFW no-BG check, and Carr+26 / Gorton+24 cross-check
    print("  Running first-principles Regge-Wheeler spin-1 & 22-bin SPI Minkowski audit...")
    t_rw = time.time()

    def _rw_T_s1(w: float, ell: int) -> float:
        r_max = max(55.0, min(350.0, 20.0 / w))
        eps = 1e-5
        rs_in = 1.0 + eps + math.log(eps)
        rs_out = r_max + math.log(r_max - 1.0)
        L = float(ell * (ell + 1))
        a1 = L / (1.0 - 2j * w)
        a2 = (a1 * (1.0 - 2j * w + L) - 3.0 * L) / (4.0 - 4j * w)
        ph0 = complex(math.cos(-w * rs_in), math.sin(-w * rs_in))
        y0 = ph0 * (1.0 + a1 * eps + a2 * eps * eps)
        dy0 = -1j * w * y0 + ph0 * (eps / (1.0 + eps)) * (a1 + 2.0 * a2 * eps)

        def _r_from_rs(rs: float) -> float:
            if rs < -8.0:
                ex = math.exp(rs - 1.0)
                return 1.0 + ex * (1.0 - ex + 1.5 * ex * ex)
            r = (rs - math.log(max(rs, 1.0))) if rs > 3.0 else (1.0 + math.exp(rs - 1.0))
            for _ in range(7):
                dr = (r + math.log(r - 1.0) - rs) / (1.0 + 1.0 / (r - 1.0))
                r -= dr
                if abs(dr) < 1e-13 * r:
                    break
            return r

        def _rhs(rs, y):
            r = _r_from_rs(rs)
            return [y[1], ((1.0 - 1.0 / r) * L / (r * r) - w * w) * y[0]]

        sol = solve_ivp(_rhs, (rs_in, rs_out), [y0, dy0], method="DOP853", rtol=1e-8, atol=1e-10)
        psi_f, dpsi_f = sol.y[0, -1], sol.y[1, -1]

        def _asymp(sign: float):
            c_list = [1.0 + 0j]
            u, du, prev = 1.0 + 0j, 0.0 + 0j, 1.0
            for k in range(26):
                ck = c_list[-1]
                ckm1 = c_list[-2] if k >= 1 else 0.0
                ckp1 = ((k * (k + 1.0) - L) * ck - (k - 1.0) * (k + 1.0) * ckm1) / (sign * 2j * w * (k + 1.0))
                term = ckp1 / (r_max ** (k + 1))
                if k >= 3 and abs(term) > prev:
                    break
                c_list.append(ckp1)
                u += term
                du += -(k + 1) * term / r_max
                prev = abs(term)
                if prev < 1e-14:
                    break
            ph = complex(math.cos(sign * w * rs_out), math.sin(sign * w * rs_out))
            return ph * u, ph * (sign * 1j * w * u + (1.0 - 1.0 / r_max) * du)

        vp, dvp = _asymp(+1.0)
        vm, dvm = _asymp(-1.0)
        A_in = (vp * dpsi_f - psi_f * dvp) / (vp * dvm - vm * dvp)
        return float(1.0 / (abs(A_in) ** 2))

    ws_rw = np.geomspace(0.02, 2.5, 65)
    Gam_rw = np.zeros_like(ws_rw)
    for iw, wv in enumerate(ws_rw):
        g_sum = 0.0
        for ell in range(1, 8):
            Tv = _rw_T_s1(float(wv), ell)
            g_sum += 2.0 * (2 * ell + 1) * Tv
            if Tv < 1e-8 and ell >= 2:
                break
        Gam_rw[iw] = g_sum

    c1_low = ((Gam_rw[0] / (ws_rw[0] ** 4)) / (8.0 / 3.0) - 1.0) / ws_rw[0]
    cs_rw = CubicSpline(np.log(ws_rw), np.log(Gam_rw))
    w_chk = np.geomspace(1e-4, 4.0, 2000)
    G_chk = np.where(
        w_chk < ws_rw[0],
        (8.0 / 3.0) * (w_chk ** 4) * (1.0 + c1_low * w_chk),
        np.where(
            w_chk <= ws_rw[-1],
            np.exp(cs_rw(np.log(np.clip(w_chk, ws_rw[0], ws_rw[-1])))),
            13.5 * (w_chk ** 2),
        ),
    )
    alpha_gamma_rw = float(np.trapezoid(w_chk * G_chk / np.expm1(4.0 * math.pi * w_chk), w_chk) / (8.0 * math.pi))
    hbar_keV_s = 6.582119569e-19
    TH_const_keV_g = hbar_keV_s * (2.99792458e10 ** 3) / (8.0 * math.pi * 6.67430e-8)
    me_keV = 510.99895
    evap_sens["rw_greybody_validation"] = {
        "alpha_gamma_rw": alpha_gamma_rw,
        "alpha_gamma_Page1976_TableI": 3.3638e-5,
        "rel_diff_vs_Page1976": (alpha_gamma_rw - 3.3638e-5) / 3.3638e-5,
        "low_w_Gamma_over_w4_at_0p02": float(Gam_rw[0] / (ws_rw[0] ** 4)),
        "analytic_low_w_limit_8_over_3": 8.0 / 3.0,
        "epm_boltzmann_suppression": {
            lbl_b: {"T_H_keV": TH_const_keV_g / Mg_b, "me_over_TH": me_keV / (TH_const_keV_g / Mg_b), "exp_minus_me_over_TH": math.exp(-me_keV / (TH_const_keV_g / Mg_b))}
            for lbl_b, Mg_b in [("Mc_4e17_Msun", 4e-17 * M_SUN_G), ("Mc_1e16_Msun", 1e-16 * M_SUN_G), ("SPI_edge_4p28e17g", 4.277e17), ("SPI_unclip_5p62e17g", 5.615e17)]
        },
    }

    def _d2N_dEdt_keV(E_keV: np.ndarray, M_g: float) -> np.ndarray:
        x = np.asarray(E_keV, dtype=float) / (TH_const_keV_g / M_g)
        w = x / (4.0 * math.pi)
        G = np.where(
            w < ws_rw[0],
            (8.0 / 3.0) * (w ** 4) * (1.0 + c1_low * w),
            np.where(
                w <= ws_rw[-1],
                np.exp(cs_rw(np.log(np.clip(w, ws_rw[0], ws_rw[-1])))),
                13.5 * (w ** 2),
            ),
        )
        expm1_x = np.where(x > 500.0, np.inf, np.expm1(np.minimum(x, 500.0)))
        return G / (2.0 * math.pi * hbar_keV_s * expm1_x)

    spi_bins_arr = np.loadtxt(DATA_DIG / "berteaud2022_spi_bins_51_8000keV.dat")
    E0_spi, E1_spi = spi_bins_arr[:, 0], spi_bins_arr[:, 1]
    sig_tot_spi = spi_bins_arr[:, 3]
    mu_nfw_spi, sig_nfw_spi = spi_bins_arr[:, 4], spi_bins_arr[:, 5]

    def _spi_bin_flux(M_g_arr: np.ndarray, D_val: float) -> np.ndarray:
        mat = np.zeros((len(M_g_arr), len(E0_spi)))
        for jb in range(len(E0_spi)):
            Eg = np.geomspace(E0_spi[jb], E1_spi[jb], 14)
            vals = np.array([_d2N_dEdt_keV(Eg, float(Mg)) for Mg in M_g_arr])
            mat[:, jb] = (D_val / (4.0 * math.pi * M_g_arr)) * (np.trapezoid(vals, Eg, axis=1) / (E1_spi[jb] - E0_spi[jb]))
        return mat

    # (a) Physical Wien-cutoff continuation of Berteaud+22 above 5.615e17 g (f=1.504) across 51-8000 keV
    xbu_w, ybu_w = curves["berteaud2022_integral_spi_unclipped"]
    M_anch_w = float((10.0 ** xbu_w[-1]) * M_SUN_G)
    f_anch_w = float(10.0 ** ybu_w[-1])
    M_ext_w = np.geomspace(M_anch_w, 3.5e18, 45)[1:]
    Phi_w_all = _spi_bin_flux(np.concatenate([[M_anch_w], M_ext_w]), D_val=0.2327)
    f_sens_w = 1.96 / np.sqrt(np.sum((Phi_w_all / sig_tot_spi[None, :]) ** 2, axis=1))
    f_ext_w = f_anch_w * (f_sens_w[1:] / f_sens_w[0])
    lm_b22_wien = np.concatenate([xbu_w, np.log10(M_ext_w / M_SUN_G)])
    lf_b22_wien = np.concatenate([ybu_w, np.log10(f_ext_w)])
    b22_wien_curve = (lm_b22_wien, lf_b22_wien)
    I_b22_wien = linear_integral_matrix(lm_ast, sig_ast, b22_wien_curve, n_u=801, n_sig=8.0)

    # (b) Direct 22-bin spectral chi^2 convolution (Minkowski triangle-inequality audit) on production grid
    # Normalized so at sigma=0 each mass has exact norm_2(v(M)) = 1 / f_b22_wien(M), while at sigma>0
    # the 22-bin vector integral ||int psi(M) v(M) dlnM||_2 <= int psi(M) ||v(M)||_2 dlnM = I_linear(Mc, sigma).
    log10M_q = np.linspace(math.log10(2.141e16), math.log10(3.5e18), 900)
    M_q = 10.0 ** log10M_q
    lnM_q = np.log(M_q)
    Phi_q = _spi_bin_flux(M_q, D_val=0.2327)
    f_wien_q = 10.0 ** np.interp(log10M_q - math.log10(M_SUN_G), lm_b22_wien, lf_b22_wien)
    norm_Phi_q = np.sqrt(np.sum((Phi_q / sig_tot_spi[None, :]) ** 2, axis=1))
    V_q = ((Phi_q / sig_tot_spi[None, :]) / norm_Phi_q[:, None]) / f_wien_q[:, None]
    dln_q = np.diff(lnM_q)
    tw_q = np.zeros_like(lnM_q)
    tw_q[0] = 0.5 * dln_q[0]
    tw_q[-1] = 0.5 * dln_q[-1]
    tw_q[1:-1] = 0.5 * (dln_q[:-1] + dln_q[1:])
    lnMc_ast_g = (lm_ast + math.log10(M_SUN_G)) * math.log(10.0)

    I_b22_22bin = np.zeros_like(I_b22_wien)
    I_b22_22bin[0, :] = I_b22_wien[0, :]
    for i_s, sv in enumerate(sig_ast[1:], start=1):
        z = (lnM_q[None, :] - lnMc_ast_g[:, None]) / sv
        W = np.exp(-0.5 * z * z) / (math.sqrt(2.0 * math.pi) * sv)
        V_ext = (W * tw_q[None, :]) @ V_q
        I_b22_22bin[i_s, :] = np.sqrt(np.sum(V_ext * V_ext, axis=1))

    # Summarize both Wien-linear and 22-bin Minkowski across A0, A1, A2
    I_rest_no_spi = np.max(np.stack([I_ast[nm] for nm in shared_ast if nm != "berteaud2022_integral_spi"], axis=0), axis=0)

    def _summarize_spi_alt(I_spi_mat: np.ndarray) -> dict:
        out_alt = {}
        for sc_a, tri_k in [("A0_no_surv", None), ("A1_tri2_3sig", "esser2025_tri2_3sigma"), ("A2_tri2_2sig", "esser2025_tri2_2sigma")]:
            I_c = np.maximum(I_rest_no_spi, I_spi_mat)
            if tri_k is not None:
                I_c = np.maximum(I_c, I_ast[tri_k])
            with np.errstate(divide="ignore"):
                fm_c = np.where(I_c > 0, 1.0 / I_c, np.inf)
            al_c = fm_c >= 1.0
            mono_ok = np.where(al_c[0])[0]
            any_ok = np.where(np.any(al_c, axis=0))[0]
            al_lo = al_c & (lm_ast[None, :] < -15.2)
            lo_s = np.where(np.any(al_lo, axis=1))[0]
            i_pk16 = int(np.argmax(fm_c[:, j_1e16]))
            out_alt[sc_a] = {
                "total_area_dex_sig": float(al_c.sum() * 0.02 * 0.025),
                "mono_lo_Msun": float(10.0 ** lm_ast[mono_ok[0]]),
                "any_sigma_lo_Msun": float(10.0 ** lm_ast[any_ok[0]]),
                "low_region_area_Mc_lt_6p3e16": float(al_lo.sum() * 0.02 * 0.025),
                "low_region_max_sigma": float(sig_ast[lo_s[-1]]) if len(lo_s) else 0.0,
                "Mc_1e16_peak_f": float(min(fm_c[i_pk16, j_1e16], 1e3)),
                "Mc_1e16_sigma_at_peak": float(sig_ast[i_pk16]),
                "Mc_2e16_peak_f": float(min(fm_c[:, j_2e16].max(), 1e3)),
            }
        return out_alt

    evap_sens["spi_wien_physical_continuation"] = {
        "anchor_M_g": M_anch_w,
        "anchor_f": f_anch_w,
        "f_phys_samples_g": {f"{Mt:.1e}g": float(10.0 ** np.interp(math.log10(Mt / M_SUN_G), lm_b22_wien, lf_b22_wien))
                             for Mt in [6e17, 1e18, 1.5e18, 2e18, 3e18]},
        "grid_summary_max": _summarize_spi_alt(I_b22_wien),
    }

    # Explicit Minkowski ratio table & sigma in [0, 10] check at Mc = 4e-17, 1e-16 Msun
    mink_ratios = []
    for Mc_m in [4e-17, 1e-16, 2.19e-16, 3e-16, 5.75e-16]:
        lnMc_m = math.log(Mc_m * M_SUN_G)
        for sv in [0.25, 0.50, 0.75, 1.00, 1.25]:
            psi_m = np.exp(-0.5 * ((lnM_q - lnMc_m) / sv) ** 2) / (math.sqrt(2.0 * math.pi) * sv)
            w_m = psi_m * tw_q
            I_lin_m = float(np.sum(w_m / f_wien_q))
            I_22_m = float(np.sqrt(np.sum((w_m @ V_q) ** 2)))
            R_m = (I_lin_m / I_22_m) if I_22_m > 0 else 1.0
            mink_ratios.append({"Mc_Msun": Mc_m, "sigma": sv, "f_linear_spi": 1.0 / I_lin_m, "f_22bin_spi": 1.0 / I_22_m, "R_Minkowski": R_m})

    # High-sigma [0, 10] exclusion check for 22-bin SPI + rest at Mc = 1e-16 Msun (also saved for Figure 4c)
    sig_16_fine = np.arange(0.0, 1.6 + 1e-9, 0.01)
    sig_16_hi10 = np.concatenate([sig_16_fine, np.arange(1.65, 10.0 + 1e-9, 0.05)])
    I_rest_16_hi = np.max(np.stack([
        linear_integral_exact_endpoints(np.array([-16.0]), sig_16_hi10, curves[nm], n_u=801, n_sig=9.0)[:, 0]
        for nm in shared_ast if nm != "berteaud2022_integral_spi"
    ], axis=0), axis=0)
    I_22_16_hi = np.zeros_like(sig_16_hi10)
    I_22_16_hi[0] = 1.0 / (10.0 ** np.interp(-16.0, lm_b22_wien, lf_b22_wien))
    ln16_g = math.log(1e-16 * M_SUN_G)
    for k_s, sv in enumerate(sig_16_hi10[1:], start=1):
        psi_s = np.exp(-0.5 * ((lnM_q - ln16_g) / sv) ** 2) / (math.sqrt(2.0 * math.pi) * sv)
        I_22_16_hi[k_s] = float(np.sqrt(np.sum(((psi_s * tw_q) @ V_q) ** 2)))
    fm_16_22bin_hi = 1.0 / np.maximum(I_rest_16_hi, I_22_16_hi)
    i_pk16_hi = int(np.argmax(fm_16_22bin_hi))

    # Sensitivity of 22-bin Minkowski audit to bin error weights (sig_tot vs sig_nfw) and quad/sum rules
    I_rest_q2_nospi = np.sum(np.stack([I_ast[nm] ** 2 for nm in shared_ast if nm != "berteaud2022_integral_spi"], axis=0), axis=0)
    I_rest_sum_nospi = np.sum(np.stack([I_ast[nm] for nm in shared_ast if nm != "berteaud2022_integral_spi"], axis=0), axis=0)
    I_tri2_loc = I_ast["esser2025_tri2_2sigma"]
    norm_Phi_nfw_q = np.sqrt(np.sum((Phi_q / sig_nfw_spi[None, :]) ** 2, axis=1))
    V_nfw_q = ((Phi_q / sig_nfw_spi[None, :]) / norm_Phi_nfw_q[:, None]) / f_wien_q[:, None]
    I_b22_22bin_nfw = np.zeros_like(I_b22_22bin)
    I_b22_22bin_nfw[0, :] = I_b22_wien[0, :]
    for i_s, sv in enumerate(sig_ast[1:], start=1):
        z = (lnM_q[None, :] - lnMc_ast_g[:, None]) / sv
        W = np.exp(-0.5 * z * z) / (math.sqrt(2.0 * math.pi) * sv)
        V_ext_n = (W * tw_q[None, :]) @ V_nfw_q
        I_b22_22bin_nfw[i_s, :] = np.sqrt(np.sum(V_ext_n * V_ext_n, axis=1))
    mink_weight_rule_sens = {}
    for wkey, I_m22 in [("sig_tot_Fig1", I_b22_22bin), ("sig_nfw_Fig2", I_b22_22bin_nfw)]:
        mink_weight_rule_sens[wkey] = {}
        for rkey, Ia0, Ia2 in [
            ("max", np.maximum(I_rest_no_spi, I_m22), np.maximum(np.maximum(I_rest_no_spi, I_m22), I_tri2_loc)),
            ("quad", np.sqrt(I_rest_q2_nospi + I_m22 ** 2), np.sqrt(I_rest_q2_nospi + I_m22 ** 2 + I_tri2_loc ** 2)),
            ("sum", I_rest_sum_nospi + I_m22, I_rest_sum_nospi + I_m22 + I_tri2_loc),
        ]:
            mink_weight_rule_sens[wkey][rkey] = {
                "A0_area": float((Ia0 <= 1.0).sum() * 0.02 * 0.025),
                "A2_area": float((Ia2 <= 1.0).sum() * 0.02 * 0.025),
                "A2_island1_area": float(((Ia2 <= 1.0) & (lm_ast[None, :] < -15.2)).sum() * 0.02 * 0.025),
                "Mc_1e16_peak_f": float(1.0 / np.min(Ia0[:, j_1e16])),
            }

    evap_sens["spi_22bin_minkowski_audit"] = {
        "grid_summary_max": _summarize_spi_alt(I_b22_22bin),
        "weight_and_rule_sensitivity": mink_weight_rule_sens,
        "Mc_1e16_sigma_0_to_10_22bin": {
            "peak_f": float(fm_16_22bin_hi[i_pk16_hi]),
            "sigma_at_peak": float(sig_16_hi10[i_pk16_hi]),
            "f_at_sigma_0": float(fm_16_22bin_hi[0]),
            "f_at_sigma_0p5": float(fm_16_22bin_hi[int(round(0.5 / 0.01))]),
            "f_at_sigma_10": float(fm_16_22bin_hi[-1]),
            "excluded_all_sigma_0_10": bool(np.all(fm_16_22bin_hi < 1.0)),
        },
        "minkowski_ratio_table": mink_ratios,
    }

    # (c) First-principles Fig. 2 right-panel NFW no-BG check (ROI |l|,|b| <= 47.5 deg, isotropic-subtracted D-factor)
    kpc_cm = 3.085677581491367e21
    ls_r = np.deg2rad(np.linspace(-47.25, 47.25, 95))
    bs_r = np.deg2rad(np.linspace(-47.25, 47.25, 95))
    LL_r, BB_r = np.meshgrid(ls_r, bs_r)
    cth_r = np.cos(BB_r) * np.cos(LL_r)
    s_los = np.linspace(0.05, 100.0, 400)[:, None, None]
    r_gc = np.maximum(np.sqrt(8.122 ** 2 + s_los ** 2 - 2.0 * 8.122 * s_los * cth_r[None, :, :]), 0.01)
    rho_nfw = 2.2e-24 / ((r_gc / 9.98) * (1.0 + r_gc / 9.98) ** 2)
    los_col = np.trapezoid(rho_nfw, s_los[:, 0, 0], axis=0) * kpc_cm
    dOm_r = np.cos(BB_r) * (math.radians(1.0) ** 2)
    D_nfw_tot = float(np.sum(los_col * dOm_r))
    D_nfw_isosub = float(np.sum((los_col - np.min(los_col)) * dOm_r))

    M_nobg_g = np.geomspace(1.0e17, 5.0e17, 80)
    Phi_nobg = _spi_bin_flux(M_nobg_g, D_val=D_nfw_isosub)
    nfw_nobg_res = {"D_total_g_cm2": D_nfw_tot, "D_iso_sub_g_cm2": D_nfw_isosub, "crossings_f1": {}}
    for dchi2_v, lbl_c in [(2.706, "1param_onesided_95pct_dchi2_2p71"), (3.841, "1param_twosided_95pct_dchi2_3p84"), (5.991, "2param_95pct_dchi2_5p99")]:
        f_nb = np.zeros(len(M_nobg_g))
        for im in range(len(M_nobg_g)):
            pv = Phi_nobg[im]
            aa = float(np.sum((pv / sig_nfw_spi) ** 2))
            bb = float(np.sum(pv * mu_nfw_spi / (sig_nfw_spi ** 2)))
            fh = max(0.0, bb / aa) if aa > 0 else 0.0
            f_nb[im] = (fh + math.sqrt(dchi2_v / aa)) if fh > 0 else ((bb + math.sqrt(bb * bb + dchi2_v * aa)) / aa)
        ic = int(np.where(f_nb <= 1.0)[0][-1])
        mc1 = float(10.0 ** np.interp(0.0, np.log10([f_nb[ic], f_nb[ic + 1]]), np.log10([M_nobg_g[ic], M_nobg_g[ic + 1]])))
        nfw_nobg_res["crossings_f1"][lbl_c] = {
            "M_f1_g": mc1,
            "M_f1_Msun": mc1 / M_SUN_G,
            "f_at_2e17g": float(np.interp(2.0e17, M_nobg_g, f_nb)),
        }

    # Positive-residual 22-bin profile-chi2 extended-MF check (verifying R_prof >= 1 even when mu_nfw > 0)
    Phi_nfw_q = Phi_q * (D_nfw_isosub / 0.2327)
    def _prof_nfw(phi_vec: np.ndarray, dchi2: float = 5.991) -> float:
        aa = float(np.sum((phi_vec / sig_nfw_spi) ** 2))
        if aa <= 0.0:
            return 1e30
        bb = float(np.sum(phi_vec * mu_nfw_spi / (sig_nfw_spi ** 2)))
        fh = max(0.0, bb / aa)
        return (fh + math.sqrt(dchi2 / aa)) if fh > 0.0 else ((bb + math.sqrt(bb * bb + dchi2 * aa)) / aa)

    inv_f_mono_prof = np.array([1.0 / _prof_nfw(Phi_nfw_q[i], 5.991) for i in range(len(M_q))])
    prof_rows = []
    min_R_prof = 1e9
    for Mc_p in [1e-16, 1.3e-16, 2e-16]:
        lnMc_p = math.log(Mc_p * M_SUN_G)
        for sv_p in [0.0, 0.25, 0.50, 0.75, 1.00]:
            if sv_p == 0.0:
                im = int(np.argmin(np.abs(lnM_q - lnMc_p)))
                f_mb_p = _prof_nfw(Phi_nfw_q[im], 5.991)
                f_ln_p = float(1.0 / inv_f_mono_prof[im])
            else:
                w_p = np.exp(-0.5 * ((lnM_q - lnMc_p) / sv_p) ** 2) / (math.sqrt(2.0 * math.pi) * sv_p) * tw_q
                f_mb_p = _prof_nfw(w_p @ Phi_nfw_q, 5.991)
                f_ln_p = float(1.0 / np.sum(w_p * inv_f_mono_prof))
            Rp = f_mb_p / f_ln_p
            min_R_prof = min(min_R_prof, Rp)
            prof_rows.append({"Mc_Msun": Mc_p, "sigma": sv_p, "f_prof22_2p95": f_mb_p, "f_lin": f_ln_p, "R_prof": Rp})
    nfw_nobg_res["positive_residual_profile_chi2_extended_check"] = {
        "min_R_prof_over_tested_points": min_R_prof,
        "Mc_1e16_peak_f_prof22_2p95": max(r["f_prof22_2p95"] for r in prof_rows if r["Mc_Msun"] == 1e-16),
        "rows": prof_rows,
    }
    evap_sens["spi_nfw_nobg_first_principles"] = nfw_nobg_res

    # Exact Regge-Wheeler low-mass SPI primary-photon turnover check (1e15 - 2.14e16 g)
    xb_lo, yb_lo = curves["berteaud2022_integral_spi"]
    M_b0_g = float((10.0 ** xb_lo[0]) * M_SUN_G)
    f_b0_v = float(10.0 ** yb_lo[0])
    M_lo_rw = np.geomspace(1.0e15, M_b0_g, 40)
    Phi_lo_rw = _spi_bin_flux(M_lo_rw, D_val=0.2327)
    f_sens_lo_rw = 1.96 / np.sqrt(np.sum((Phi_lo_rw / sig_tot_spi[None, :]) ** 2, axis=1))
    f_lo_ext_rw = f_b0_v * (f_sens_lo_rw[:-1] / f_sens_lo_rw[-1])
    b22_rw_lo_curve = (np.concatenate([np.log10(M_lo_rw[:-1] / M_SUN_G), xb_lo]), np.concatenate([np.log10(f_lo_ext_rw), yb_lo]))
    I_b22_rw_lo = linear_integral_matrix(lm_ast, sig_ast, b22_rw_lo_curve, n_u=801, n_sig=8.0)
    I_a0_rwlo = np.maximum(I_rest_no_spi, I_b22_rw_lo)
    I_a2_rwlo = np.maximum(I_a0_rwlo, I_tri2_loc)
    evap_sens["low_mass_tail_check"]["exact_rw_low_mass_turnover_1e15_to_2p14e16g"] = {
        "asymptotic_slope_1e15_to_2p5e15g": float((math.log(f_lo_ext_rw[10]) - math.log(f_lo_ext_rw[0])) / (math.log(M_lo_rw[10]) - math.log(M_lo_rw[0]))),
        "min_f_SPI_prim": float(np.min(f_lo_ext_rw)),
        "M_at_min_f_g": float(M_lo_rw[int(np.argmin(f_lo_ext_rw))]),
        "A0_area_orig": float((np.maximum(I_rest_no_spi, I_ast["berteaud2022_integral_spi"]) <= 1.0).sum() * 0.02 * 0.025),
        "A0_area_rw_turnover": float((I_a0_rwlo <= 1.0).sum() * 0.02 * 0.025),
        "A2_area_orig": float((np.maximum(np.maximum(I_rest_no_spi, I_ast["berteaud2022_integral_spi"]), I_tri2_loc) <= 1.0).sum() * 0.02 * 0.025),
        "A2_area_rw_turnover": float((I_a2_rwlo <= 1.0).sum() * 0.02 * 0.025),
    }

    # Saddle-point dominant-mass decomposition along key asteroid-window boundary segments
    z_sd, w_sd = build_u_grid(1201, 9.0)
    saddle_rows = []
    for desc_s, cname_s, Mc_s, sig_s in [
        ("Primary SPI at Mc=1e-16, sig=0.5", "berteaud2022_integral_spi", 1e-16, 0.5),
        ("Primary SPI at Island1 edge (3e-16, 0.8)", "berteaud2022_integral_spi", 3e-16, 0.8),
        ("Iguaz+21 at Island1 peak (5.75e-16, 1.1)", "iguaz2021_cxb_fPs1_noBG", 5.75e-16, 1.1),
        ("EGR at asteroid apex (5.75e-13, 2.4)", "EGR", 5.75e-13, 2.4),
        ("SUB at asteroid apex (5.75e-13, 2.4)", "SUB", 5.75e-13, 2.4),
        ("TriII 2sig FigE1 at (2e-14, 1.85)", "tri2_2sig_figE1_1e22g", 2e-14, 1.85),
    ]:
        lm_s = math.log10(Mc_s) + (sig_s / math.log(10.0)) * z_sd
        c_s = inv_fmax_on_grid(lm_s, curves[cname_s]) * w_sd
        tot_s = float(np.sum(c_s))
        cdf_s = np.cumsum(c_s) / max(tot_s, 1e-30)
        saddle_rows.append({
            "segment": desc_s, "constraint": cname_s, "Mc_Msun": Mc_s, "sigma": sig_s, "I_val": tot_s,
            "M_dom_median_g": float((10.0 ** float(np.interp(0.50, cdf_s, lm_s))) * M_SUN_G),
            "M_dom_68pct_g": [float((10.0 ** float(np.interp(0.16, cdf_s, lm_s))) * M_SUN_G),
                              float((10.0 ** float(np.interp(0.84, cdf_s, lm_s))) * M_SUN_G)],
        })
    evap_sens["boundary_saddle_point_mass_decomposition"] = saddle_rows

    # (d) Quantitative cross-check against Carr et al. (2026, arXiv:2601.06024 Fig. LN) & Gorton & Green (2024, arXiv:2403.03839)
    fm_a0_cur, _, _ = combine_integrals(I_ast, ast_sets["A0_no_surv"], "max")
    fm_pre_cur, _, _ = combine_integrals(I_ast, ast_sets["A0_pre2026"], "max")
    i_sp = int(np.where(np.any(fm_pre_cur >= 1.0, axis=1))[0][-1])
    js_sp = np.where(fm_pre_cur[i_sp] >= 1.0)[0]
    Mc_sp = float(10.0 ** lm_ast[js_sp[len(js_sp) // 2]])
    sig_sp = float(sig_ast[i_sp])
    gg24_slices = {}
    for sv_g in [0.35, 0.70, 1.00, 1.80]:
        ir = int(np.argmin(np.abs(sig_ast - sv_g)))
        ok_g = np.where(fm_a0_cur[ir] >= 1.0)[0]
        mc_lo, mc_hi = float(10.0 ** lm_ast[ok_g[0]]), float(10.0 ** lm_ast[ok_g[-1]])
        gg24_slices[f"sigma_{sv_g:.2f}"] = {
            "Mc_range_Msun": [mc_lo, mc_hi],
            "m_peak_range_g": [mc_lo * math.exp(-sv_g * sv_g) * M_SUN_G, mc_hi * math.exp(-sv_g * sv_g) * M_SUN_G],
        }
    evap_sens["prior_literature_crosscheck"] = {
        "Carr2026_LN_pre2026_peak": {
            "sigma_max": sig_sp,
            "Mc_Msun": Mc_sp,
            "M_num_mean_Msun": Mc_sp * math.exp(-0.5 * sig_sp * sig_sp),
            "M_peak_Msun": Mc_sp * math.exp(-sig_sp * sig_sp),
        },
        "GortonGreen2024_mpeak_slices_primary_A0": gg24_slices,
    }
    print(f"  RW alpha_gamma={alpha_gamma_rw:.6e} (Page 1976 rel={(alpha_gamma_rw-3.3638e-5)/3.3638e-5:+.4e}), Wien A0={evap_sens['spi_wien_physical_continuation']['grid_summary_max']['A0_no_surv']['total_area_dex_sig']:.4f}, 22-bin A0={evap_sens['spi_22bin_minkowski_audit']['grid_summary_max']['A0_no_surv']['total_area_dex_sig']:.4f}, 22-bin Mc=1e-16 peak={evap_sens['spi_22bin_minkowski_audit']['Mc_1e16_sigma_0_to_10_22bin']['peak_f']:.3f}")

    (OUT / "evaporation_edge_sensitivity.json").write_text(json.dumps(evap_sens, indent=2))
    print("  Saved evaporation_edge_sensitivity.json")
    print(f"  Primary A0: mono_lo={evap_sens['baseline_matrix']['primary_spi_Fig3_f1_plus_iguaz21']['A0_no_surv']['max']['mono_lo_Msun']:.3e} Msun, area={evap_sens['baseline_matrix']['primary_spi_Fig3_f1_plus_iguaz21']['A0_no_surv']['max']['total_area_dex_sig']:.4f}, Mc=1e-16 peak_f={evap_sens['exact_Mc_scans']['primary_spi_Fig3_f1_plus_iguaz21']['Mc_1e16']['peak_f']:.4f}")
    print(f"  Primary A2: area={evap_sens['baseline_matrix']['primary_spi_Fig3_f1_plus_iguaz21']['A2_tri2_2sig']['max']['total_area_dex_sig']:.4f}, islands={evap_sens['baseline_matrix']['primary_spi_Fig3_f1_plus_iguaz21']['A2_tri2_2sig']['max']['island_areas_8conn']}")

    # 6. Explicit Convergence Tables (including ONE STEP FINER than relied-upon production!)
    print("\n[7] Convergence Tables:")
    conv = {"1D_quadrature_asteroid_A2": [], "grid_resolution_asteroid_A2": [], "grid_resolution_tri2_edge_variants": [], "2D_merger_O4a": []}

    # 6a. 1D quadrature (n_u, n_sig) on A2_tri2_2sig full asteroid max_sigma & boundary area
    nms_a2 = ast_sets["A2_tri2_2sig"]
    for n_u, n_s in [(201, 5.0), (401, 6.0), (801, 8.0), (1601, 10.0)]:
        Id = {nm: linear_integral_matrix(lm_ast, sig_ast, curves[nm], n_u=n_u, n_sig=n_s) for nm in nms_a2}
        fm, idom, _ = combine_integrals(Id, nms_a2, "max")
        s_all = summarize_window(lm_ast, sig_ast, fm, idom, nms_a2, -18.0, -10.0)
        area = float(np.sum(fm >= 1.0) * 0.02 * 0.025)
        conv["1D_quadrature_asteroid_A2"].append({"n_u": n_u, "n_sig": n_s, "max_sigma_f1": s_all["max_sigma_for_f1"], "area_log10Mc_x_sigma": area, "fmax_2e14_sig1": float(fm[int(np.argmin(np.abs(sig_ast-1.0))), int(np.argmin(np.abs(lm_ast-math.log10(2e-14))))])})
        print(f"  1D quad (n_u={n_u:4d}, n_sig={n_s:4.1f}): max_sig={s_all['max_sigma_for_f1']}, area={area:.5f}")

    # 6b. Grid resolution (dlog10M, dsig) on A2_tri2_2sig (including one step finer!)
    fine_shared_cache = None
    for dlm, ds in [(0.08, 0.10), (0.04, 0.05), (0.02, 0.025), (0.01, 0.0125)]:
        lm_g = np.arange(-18.0, -10.0 + 1e-9, dlm)
        sg_g = np.arange(0.0, 3.0 + 1e-9, ds)
        Id = {nm: linear_integral_matrix(lm_g, sg_g, curves[nm], n_u=801, n_sig=8.0) for nm in nms_a2}
        if abs(dlm - 0.01) < 1e-9:
            fine_shared_cache = (lm_g, sg_g, {nm: Id[nm] for nm in shared_ast})
        fm, idom, _ = combine_integrals(Id, nms_a2, "max")
        fm0_g, _, _ = combine_integrals(Id, shared_ast, "max")
        s_all = summarize_window(lm_g, sg_g, fm, idom, nms_a2, -18.0, -10.0)
        area = float(np.sum(fm >= 1.0) * dlm * ds)
        area_a0_g = float(np.sum(fm0_g >= 1.0) * dlm * ds)
        area_isl1_g = float(np.sum((fm >= 1.0) & (lm_g[None, :] < -15.2)) * dlm * ds)
        conv["grid_resolution_asteroid_A2"].append({"dlog10Mc": dlm, "dsigma": ds, "n_pts": int(len(lm_g)*len(sg_g)), "max_sigma_f1": s_all["max_sigma_for_f1"], "area_log10Mc_x_sigma": area, "area_A0_log10Mc_x_sigma": area_a0_g, "area_A2_isl1_log10Mc_x_sigma": area_isl1_g})
        print(f"  Grid (dlogM={dlm:.3f}, dsig={ds:.4f}): max_sig={s_all['max_sigma_for_f1']}, area={area:.5f} (A0={area_a0_g:.5f}, isl1={area_isl1_g:.5f})")

    # 6b-2. Grid convergence (production vs 1 step finer) across ALL 16 Tri II edge variants (reusing cached shared_ast)
    lm_fine_g, sg_fine_g, Id_sh_fine = fine_shared_cache
    I_sh_f_max = np.max(np.stack(list(Id_sh_fine.values()), axis=0), axis=0)
    I_sh_f_q2 = np.sum(np.stack([v * v for v in Id_sh_fine.values()], axis=0), axis=0)
    I_sh_f_sum = np.sum(np.stack(list(Id_sh_fine.values()), axis=0), axis=0)
    j14_f = int(np.argmin(np.abs(lm_fine_g - math.log10(2e-14))))
    j15_f = int(np.argmin(np.abs(lm_fine_g - math.log10(2e-15))))
    all16_tri_conv = [
        ("A1_tri2_3sig", "esser2025_tri2_3sigma", None),
        ("A1_tri2_3sig_hold1e20g", "tri2_3sig_hold1e20g", None),
        ("A1_tri2_3sig_figE1_1e20g", "tri2_3sig_figE1_1e20g", None),
        ("A1_tri2_3sig_figE1_1e22g", "tri2_3sig_figE1_1e22g", None),
        ("A1_tri2_3sig_ext1e17g", "esser2025_tri2_3sigma", lm17),
        ("A1_tri2_3sig_ext1e17g_hold1e20g", "tri2_3sig_hold1e20g", lm17),
        ("A1_tri2_3sig_ext1e17g_figE1_1e20g", "tri2_3sig_figE1_1e20g", lm17),
        ("A1_tri2_3sig_ext1e17g_figE1_1e22g", "tri2_3sig_figE1_1e22g", lm17),
        ("A2_tri2_2sig", "esser2025_tri2_2sigma", None),
        ("A2_tri2_2sig_hold1e20g", "tri2_2sig_hold1e20g", None),
        ("A2_tri2_2sig_figE1_1e20g", "tri2_2sig_figE1_1e20g", None),
        ("A2_tri2_2sig_figE1_1e22g", "tri2_2sig_figE1_1e22g", None),
        ("A2_tri2_2sig_ext1e17g", "esser2025_tri2_2sigma", lm17),
        ("A2_tri2_2sig_ext1e17g_hold1e20g", "tri2_2sig_hold1e20g", lm17),
        ("A2_tri2_2sig_ext1e17g_figE1_1e20g", "tri2_2sig_figE1_1e20g", lm17),
        ("A2_tri2_2sig_ext1e17g_figE1_1e22g", "tri2_2sig_figE1_1e22g", lm17),
    ]
    for sname_c, tri_key_c, lo_c in all16_tri_conv:
        fm_p, _, _ = combine_integrals(I_ast, ast_sets[sname_c], "max")
        a_prod = float(np.sum(fm_p >= 1.0) * 0.02 * 0.025)
        It_f = linear_integral_matrix(lm_fine_g, sg_fine_g, curves[tri_key_c], n_u=801, n_sig=8.0, extend_left_const=lo_c)
        gap_hi_f = -13.92 if sname_c.startswith("A1_") else -13.42
        gap_idx_f = np.where((lm_fine_g >= -15.28) & (lm_fine_g <= gap_hi_f))[0]
        br_fine = {}
        for rl_f, Im_f in [("max", np.maximum(I_sh_f_max, It_f)), ("quad", np.sqrt(I_sh_f_q2 + It_f * It_f)), ("sum", I_sh_f_sum + It_f)]:
            with np.errstate(divide="ignore"):
                fm_rl = np.where(Im_f > 0, 1.0 / Im_f, np.inf)
            al_rl = fm_rl >= 1.0
            br_fine[rl_f] = bool(min(int(al_rl[:, j].sum()) for j in gap_idx_f) > 0)
            if rl_f == "max":
                fm_f = fm_rl
        a_fine = float(np.sum(fm_f >= 1.0) * 0.01 * 0.0125)
        br_match = all(br_fine[r] == tri2_sens["grid_variants"][sname_c][r]["bridge_exists"] for r in ("max", "quad", "sum"))
        conv["grid_resolution_tri2_edge_variants"].append({
            "scenario": sname_c,
            "area_prod_0p02_0p025": a_prod,
            "area_fine_0p01_0p0125": a_fine,
            "rel_area_diff": (a_fine - a_prod) / a_prod,
            "bridge_fine_max_quad_sum": br_fine,
            "bridge_matches_prod_all_rules": br_match,
            "max_f_Mc2e14_prod": float(min(fm_p[:, j_2e14].max(), 1e3)),
            "max_f_Mc2e14_fine": float(min(fm_f[:, j14_f].max(), 1e3)),
            "max_f_Mc2e15_prod": float(min(fm_p[:, j_2e15].max(), 1e3)),
            "max_f_Mc2e15_fine": float(min(fm_f[:, j15_f].max(), 1e3)),
        })

    # 6c. 2D merger-rate quadrature (n_q, n_sig) at (Mc=30 Msun, sigma=1.0) and (Mc=10 Msun, sigma=1.5)
    for n_q, n_s in [(31, 4.0), (61, 6.0), (101, 7.0), (141, 8.0)]:
        f1 = bm.solve_fmax(30.0, 1.0, mode="S1S2_R3", n_q=n_q, n_sig=n_s)
        f2 = bm.solve_fmax(10.0, 1.5, mode="S1S2_R3", n_q=n_q, n_sig=n_s)
        conv["2D_merger_O4a"].append({"n_q": n_q, "n_sig": n_s, "f_Mc30_sig10": f1, "f_Mc10_sig15": f2})
        print(f"  2D merger (n_q={n_q:3d}, n_sig={n_s:3.1f}): f(30, 1.0)={f1:.6e}, f(10, 1.5)={f2:.6e}")

    # 6d. M_min / M_max mass-cutoff sensitivity check on wide tail (Mc=1e-13, sigma=2.0)
    cut_checks = []
    for log_lo, log_hi in [(-18.0, -9.0), (-20.0, -6.0), (-25.0, 0.0)]:
        z_c, w_c = build_u_grid(1201, 9.0)
        lm_c = -13.0 + (2.0 / math.log(10.0)) * z_c
        mask = (lm_c >= log_lo) & (lm_c <= log_hi)
        row = {"log10M_cut": [log_lo, log_hi]}
        for nm in ["leane2026_leot_halpha_upper", "EGR", "SUB", "OGLEhc"]:
            vals = inv_fmax_on_grid(lm_c, curves[nm]) * mask
            row[nm] = float(vals @ w_c)
        cut_checks.append(row)
    conv["mass_cutoff_sensitivity_Mc1e13_sig20"] = cut_checks

    (OUT / "convergence_tables.json").write_text(json.dumps(conv, indent=2))
    (OUT / "atlas_summary.json").write_text(json.dumps(summary, indent=2))

    # Save compact compressed numpy arrays for plotting & independent verification
    fm_a0, _, _ = combine_integrals(I_ast, ast_sets["A0_no_surv"], "max")
    fm_a0_leot, _, _ = combine_integrals(I_ast, ast_sets["A0_leot_only"], "max")
    fm_a0_nobg, _, _ = combine_integrals(I_ast, ast_sets["A0_noBG_iguaz21"], "max")
    fm_a0_spi, _, _ = combine_integrals(I_ast, ast_sets["A0_spi_only"], "max")
    fm_a1, _, _ = combine_integrals(I_ast, ast_sets["A1_tri2_3sig"], "max")
    fm_a1_h20, _, _ = combine_integrals(I_ast, ast_sets["A1_tri2_3sig_hold1e20g"], "max")
    fm_a1_e20, _, _ = combine_integrals(I_ast, ast_sets["A1_tri2_3sig_figE1_1e20g"], "max")
    fm_a1_e22, _, _ = combine_integrals(I_ast, ast_sets["A1_tri2_3sig_figE1_1e22g"], "max")
    fm_a1_17, _, _ = combine_integrals(I_ast, ast_sets["A1_tri2_3sig_ext1e17g"], "max")
    fm_a1_17_e22, _, _ = combine_integrals(I_ast, ast_sets["A1_tri2_3sig_ext1e17g_figE1_1e22g"], "max")
    fm_a2, _, _ = combine_integrals(I_ast, ast_sets["A2_tri2_2sig"], "max")
    fm_a2_leot, _, _ = combine_integrals(I_ast, shared_ast_leot + ["esser2025_tri2_2sigma"], "max")
    fm_a2_nobg, _, _ = combine_integrals(I_ast, shared_ast_leot + ["iguaz2021_cxb_fPs1_noBG", "laha2020_integral", "esser2025_tri2_2sigma"], "max")
    fm_a2_uncl, _, _ = combine_integrals(I_ast, shared_ast_leot + ["berteaud2022_integral_spi_unclipped", "iguaz2021_cxb_fPs1_noBG", "esser2025_tri2_2sigma"], "max")
    fm_a2_h20, _, _ = combine_integrals(I_ast, ast_sets["A2_tri2_2sig_hold1e20g"], "max")
    fm_a2_e20, _, _ = combine_integrals(I_ast, ast_sets["A2_tri2_2sig_figE1_1e20g"], "max")
    fm_a2_e22, _, _ = combine_integrals(I_ast, ast_sets["A2_tri2_2sig_figE1_1e22g"], "max")
    fm_a2_17, _, _ = combine_integrals(I_ast, ast_sets["A2_tri2_2sig_ext1e17g"], "max")
    fm_a2_17_e22, _, _ = combine_integrals(I_ast, ast_sets["A2_tri2_2sig_ext1e17g_figE1_1e22g"], "max")
    fm_ap, _, _ = combine_integrals(I_ast, ast_sets["A0_pre2026"], "max")
    fm_b0, _, _ = combine_integrals(I_st, st_sets["B0_std_PRhalo"], "max")
    fm_b1, _, _ = combine_integrals(I_st, st_sets["B1_declRC_Jiao23"], "max")
    fm_b2, _, _ = combine_integrals(I_st, st_sets["B2_relOGLE7x_R3_consCMB"], "max")
    fm_b2n, _, _ = combine_integrals(I_st, st_sets["B2_relOGLE7x_R3_noDyn"], "max")
    fm_b2ng, _, _ = combine_integrals(I_st, st_sets["B2_relOGLE7x_noGW_noDyn"], "max")
    np.savez_compressed(
        OUT / "atlas_grids.npz",
        lm_ast=lm_ast, sig_ast=sig_ast,
        fmax_A0_pre2026=fm_ap, fmax_A0_leot_only=fm_a0_leot, fmax_A0_noBG_iguaz21=fm_a0_nobg,
        fmax_A0_spi_only=fm_a0_spi, fmax_A0=fm_a0,
        fmax_A1=fm_a1, fmax_A1_hold1e20g=fm_a1_h20, fmax_A1_figE1_1e20g=fm_a1_e20,
        fmax_A1_figE1_1e22g=fm_a1_e22, fmax_A1_ext1e17g=fm_a1_17, fmax_A1_ext1e17g_figE1_1e22g=fm_a1_17_e22,
        fmax_A2=fm_a2, fmax_A2_leot_only=fm_a2_leot, fmax_A2_noBG_iguaz21=fm_a2_nobg,
        fmax_A2_spi_unclipped=fm_a2_uncl,
        fmax_A2_hold1e20g=fm_a2_h20, fmax_A2_figE1_1e20g=fm_a2_e20,
        fmax_A2_figE1_1e22g=fm_a2_e22, fmax_A2_ext1e17g=fm_a2_17, fmax_A2_ext1e17g_figE1_1e22g=fm_a2_17_e22,
        lm_st=lm_st_g, sig_st=sig_st_g,
        fmax_B0=fm_b0, fmax_B1=fm_b1, fmax_B2=fm_b2, fmax_B2_noDyn=fm_b2n, fmax_B2_noGW_noDyn=fm_b2ng,
        lm_b22_wien=lm_b22_wien, lf_b22_wien=lf_b22_wien,
        sig_16_fine=sig_16_fine, fmax_Mc1e16_22bin_fine=fm_16_22bin_hi[:len(sig_16_fine)],
    )
    print(f"\nDONE in {time.time() - t0:.1f} s! Outputs saved to {OUT}/")


if __name__ == "__main__":
    main()

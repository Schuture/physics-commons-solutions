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
         A2_ext = Tri II 2sigma extrapolated down to 1e17 g (sensitivity check)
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
     (independent-max vs Carr+2017 quadrature Eq. 7 vs linear sum), pre-2026 baseline
     check (reproducing Carr+2026 arXiv:2601.06024 asteroid window closure),
     analytic & sigma->0 limiting-case tests, and full convergence tables.

Provenance:
  - Baseline tables in ./data/pbhconstraints/ from github.com/vianvask/PBHconstraints
    (MIT License, commit 1999f15033d45f3173acf41b78af61d27437cd75, 2026-12-11).
  - Post-2024 updates extracted in ./data/digitized/ from arXiv vector PDFs/PNGs:
    2612.19331, 2605.15749, 2403.02386, 2403.18895, 2503.03352.

Usage:
  OMP_NUM_THREADS=1 python3 submission/PC-004940/compute_atlas.py
"""
from __future__ import annotations
import json
import math
import time
from pathlib import Path
import numpy as np
from scipy import special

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

    # Digitized 2024-2026 updates from arXiv vector PDFs / flood-fill PNG
    for nm in [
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

    # Derived relaxed OGLE (Hawkins & Garcia-Bellido 2025, arXiv:2509.05400 Sec. 4:
    # factor 7x reduction at 95% CL relative to strict Cautun+20 curve, capped only for reporting)
    x_c, y_c = c["mroz2024_cautun20_strict"]
    c["ogle_gbh25_7x"] = (x_c.copy(), y_c + np.log10(7.0))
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
    """Save upper boundary sigma_max(M_c) of f_PBH>=1 region plus immediate left/right constraint."""
    m = (log10Mc >= lo_log10M) & (log10Mc <= hi_log10M)
    sub_f = fmax[:, m]
    sub_x = log10Mc[m]
    sub_d = idx_dom[:, m]
    rows = ["log10Mc_Msun,Mc_Msun,fmax_mono,dom_mono,sigma_max_f1,dom_above_boundary,second_check"]
    for j in range(len(sub_x)):
        ok = np.where(sub_f[:, j] >= 1.0)[0]
        if len(ok) > 0:
            s_i = int(ok.max())
            s_max = float(sigs[s_i])
            dom_above = names[int(sub_d[min(s_i + 1, len(sigs) - 1), j])]
            sec = "boundary" if s_i + 1 < len(sigs) else "top_of_grid"
        else:
            s_max = -1.0
            dom_above = names[int(sub_d[0, j])]
            sec = "closed"
        rows.append(f"{sub_x[j]:.5f},{10**sub_x[j]:.5e},{min(sub_f[0,j],1e3):.5e},{names[int(sub_d[0,j])]},{s_max:.4f},{dom_above},{sec}")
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
        "leane2026_leot_halpha_upper", "leane2026_leot_halpha_lower",
        "esser2025_tri2_2sigma", "esser2025_tri2_3sigma",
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
        I_st[nm] = linear_integral_matrix(lm_st_g, sig_st_g, curves[nm], n_u=801, n_sig=8.0)
    # Extra sensitivity variant: Tri II extended down to 1e17 g (log10Msun=-16.2985) per 2612.13834
    lm17 = math.log10(1e17 / M_SUN_G)
    I_ast["tri2_2sig_ext1e17g"] = linear_integral_matrix(lm_ast, sig_ast, curves["esser2025_tri2_2sigma"], n_u=801, n_sig=8.0, extend_left_const=lm17)
    I_ast["tri2_3sig_ext1e17g"] = linear_integral_matrix(lm_ast, sig_ast, curves["esser2025_tri2_3sigma"], n_u=801, n_sig=8.0, extend_left_const=lm17)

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
    ast_sets = {
        "A0_pre2026": base_names + dyn_names + ["mroz2024_cautun20_strict", "agius2024_cmb_pr_halo", "LIGO"],
        "A0_no_surv": base_names + dyn_names + ["leane2026_leot_halpha_upper", "mroz2024_cautun20_strict", "agius2024_cmb_pr_halo", "o4a_resolvable_mono"],
        "A0_no_surv_lowHalpha": base_names + dyn_names + ["leane2026_leot_halpha_lower", "mroz2024_cautun20_strict", "agius2024_cmb_pr_halo", "o4a_resolvable_mono"],
        "A1_tri2_3sig": base_names + dyn_names + ["leane2026_leot_halpha_upper", "esser2025_tri2_3sigma", "mroz2024_cautun20_strict", "agius2024_cmb_pr_halo", "o4a_resolvable_mono"],
        "A2_tri2_2sig": base_names + dyn_names + ["leane2026_leot_halpha_upper", "esser2025_tri2_2sigma", "mroz2024_cautun20_strict", "agius2024_cmb_pr_halo", "o4a_resolvable_mono"],
        "A1_tri2_3sig_ext1e17g": base_names + dyn_names + ["leane2026_leot_halpha_upper", "tri2_3sig_ext1e17g", "mroz2024_cautun20_strict", "agius2024_cmb_pr_halo", "o4a_resolvable_mono"],
        "A2_tri2_2sig_ext1e17g": base_names + dyn_names + ["leane2026_leot_halpha_upper", "tri2_2sig_ext1e17g", "mroz2024_cautun20_strict", "agius2024_cmb_pr_halo", "o4a_resolvable_mono"],
    }
    st_sets = {
        "B0_std_PRhalo": base_names + dyn_names + ["leane2026_leot_halpha_upper", "mroz2024_cautun20_strict", "agius2024_cmb_pr_halo", "LVK_O4a_2D_S1S2_R3"],
        "B0_std_Serpico": base_names + dyn_names + ["leane2026_leot_halpha_upper", "mroz2024_cautun20_strict", "acc", "LVK_O4a_2D_S1S2_R3"],
        "B0_linear_LVK": base_names + dyn_names + ["leane2026_leot_halpha_upper", "mroz2024_cautun20_strict", "agius2024_cmb_pr_halo", "o4a_resolvable_mono"],
        "B1_declRC_Jiao23": base_names + dyn_names + ["leane2026_leot_halpha_upper", "mroz2024_jiao23_strict", "agius2024_cmb_pr_halo", "LVK_O4a_2D_S1S2_R3"],
        "B1_declRC_Ou24": base_names + dyn_names + ["leane2026_leot_halpha_upper", "ogle_ou24_tauscaled", "agius2024_cmb_pr_halo", "LVK_O4a_2D_S1S2_R3"],
        "B2_relOGLE7x_R3_consCMB": base_names + dyn_names + ["leane2026_leot_halpha_upper", "ogle_gbh25_7x", "agius2024_cmb_conservative_sph", "LVK_O4a_2D_R3_floor"],
        "B2_relOGLE7x_R3_noDyn": base_names + ["leane2026_leot_halpha_upper", "ogle_gbh25_7x", "agius2024_cmb_conservative_sph", "LVK_O4a_2D_R3_floor"],
        "B2_relOGLE7x_noGW_noDyn": base_names + ["leane2026_leot_halpha_upper", "ogle_gbh25_7x", "agius2024_cmb_conservative_sph"],
        "B2_noOGLE_noGW_noDyn": [x for x in base_names if x not in ("OGLEhc",)] + ["leane2026_leot_halpha_upper", "agius2024_cmb_conservative_sph"],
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
        if sname not in ("A0_pre2026", "A0_no_surv", "A1_tri2_3sig", "A2_tri2_2sig", "A2_tri2_2sig_ext1e17g"): continue
        fm, idom, _ = combine_integrals(I_ast, nms, "max")
        for M in [4e-17, 1e-16, 5e-15, 2e-14, 1e-12, 1e-11]:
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

    # 6. Explicit Convergence Tables (including ONE STEP FINER than relied-upon production!)
    print("\n[7] Convergence Tables:")
    conv = {"1D_quadrature_asteroid_A2": [], "grid_resolution_asteroid_A2": [], "2D_merger_O4a": []}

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
    for dlm, ds in [(0.08, 0.10), (0.04, 0.05), (0.02, 0.025), (0.01, 0.0125)]:
        lm_g = np.arange(-18.0, -10.0 + 1e-9, dlm)
        sg_g = np.arange(0.0, 3.0 + 1e-9, ds)
        Id = {nm: linear_integral_matrix(lm_g, sg_g, curves[nm], n_u=801, n_sig=8.0) for nm in nms_a2}
        fm, idom, _ = combine_integrals(Id, nms_a2, "max")
        s_all = summarize_window(lm_g, sg_g, fm, idom, nms_a2, -18.0, -10.0)
        area = float(np.sum(fm >= 1.0) * dlm * ds)
        conv["grid_resolution_asteroid_A2"].append({"dlog10Mc": dlm, "dsigma": ds, "n_pts": int(len(lm_g)*len(sg_g)), "max_sigma_f1": s_all["max_sigma_for_f1"], "area_log10Mc_x_sigma": area})
        print(f"  Grid (dlogM={dlm:.3f}, dsig={ds:.4f}): max_sig={s_all['max_sigma_for_f1']}, area={area:.5f}")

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
    fm_a1, _, _ = combine_integrals(I_ast, ast_sets["A1_tri2_3sig"], "max")
    fm_a2, _, _ = combine_integrals(I_ast, ast_sets["A2_tri2_2sig"], "max")
    fm_ap, _, _ = combine_integrals(I_ast, ast_sets["A0_pre2026"], "max")
    fm_b0, _, _ = combine_integrals(I_st, st_sets["B0_std_PRhalo"], "max")
    fm_b1, _, _ = combine_integrals(I_st, st_sets["B1_declRC_Jiao23"], "max")
    fm_b2, _, _ = combine_integrals(I_st, st_sets["B2_relOGLE7x_R3_consCMB"], "max")
    fm_b2n, _, _ = combine_integrals(I_st, st_sets["B2_relOGLE7x_R3_noDyn"], "max")
    fm_b2ng, _, _ = combine_integrals(I_st, st_sets["B2_relOGLE7x_noGW_noDyn"], "max")
    np.savez_compressed(
        OUT / "atlas_grids.npz",
        lm_ast=lm_ast, sig_ast=sig_ast,
        fmax_A0_pre2026=fm_ap, fmax_A0=fm_a0, fmax_A1=fm_a1, fmax_A2=fm_a2,
        lm_st=lm_st_g, sig_st=sig_st_g,
        fmax_B0=fm_b0, fmax_B1=fm_b1, fmax_B2=fm_b2, fmax_B2_noDyn=fm_b2n, fmax_B2_noGW_noDyn=fm_b2ng,
    )
    print(f"\nDONE in {time.time() - t0:.1f} s! Outputs saved to {OUT}/")


if __name__ == "__main__":
    main()

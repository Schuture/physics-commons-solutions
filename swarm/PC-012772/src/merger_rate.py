#!/usr/bin/env python3
"""Stage-2 merger-rate integrator for PC-012772.

Combines calibrated unequal-mass early 3-body kernels (Suite 1 & Suite 2 from pbh_3body)
with exact cosmological decoupling/rate integrals to compute:
  - d^2 R_E3 / (d ln m1 d ln m2) (z, f_PBH) for lognormal (sigma = 0.05..2.0) and
    double-bounded power-law (gamma_PL = -1/2, +1/2, q_max = 10^3) mass functions;
  - comparison against Raidal, Vaskonen & Veermae (2024 v2, arXiv:2404.08416) Eqs. (81)-(84),
    including exact audits of Eq. (81), the E' >= E_min boundary cap, and <m>^2/(m1 m2);
  - comparison against isolated early two-body rate R_E2 (Eqs. 42, 43/46, 60) and
    crossover boundary f_PBH,crit where R_E3 >= R_E2;
  - early-halo light-interloper perturbation threshold test vs Carr et al. (2026, arXiv:2610.28723)
    Eq. (VII.8) and Raidal et al. (2024) Eq. (49).
"""
import argparse
import csv
import json
import os
import numpy as np
from scipy.integrate import quad
from scipy.interpolate import RegularGridInterpolator
from scipy.special import gamma as gamma_fn, gammaincc, hyperu

# Physical constants (SI)
G = 6.67430e-11
c = 2.99792458e8
Msun = 1.98847e30
pc = 3.085677581491367e16
Gpc = 1e9 * pc
yr = 365.25 * 86400.0
kyr = 1e3 * yr
Gyr = 1e9 * yr

# Planck 2018 cosmology
h_H = 0.674
H0 = h_H * 100e3 / (1e6 * pc)
Om_M = 0.315
Om_DM = 0.264
Om_L = 1.0 - Om_M
z_eq = 3402.0
a_eq = 1.0 / (1.0 + z_eq)
Om_R = Om_M * a_eq
rho_c0 = 3.0 * H0 ** 2 / (8.0 * np.pi * G)
rho_M0 = Om_M * rho_c0
rho_DM0 = Om_DM * rho_c0
rho_R0 = Om_M * rho_c0 * a_eq
t0 = 13.8 * Gyr
K_R = np.sqrt(8.0 * np.pi * G * rho_R0 / 3.0)
t_eq_RD = a_eq ** 2 / (2.0 * K_R)  # 65.10 kyr

# Exact early decoupling coefficients (verified against pbh_3body Test 2!)
C_RA = 0.10585 * (8.0 * np.pi / 3.0)  # r_a = C_RA * rho_R0 * x^4 / M12  (~0.8868)
C_X4 = 1.0 / (2.0 * C_RA)             # x^4 = C_X4 * G m1 m2 M12 / (rho_R0 E')
C_J = 1.380                           # j_12 = C_J * (m3/M12) * (N(x)/N(y)) * |sin 2 theta|
SIGMA_M = 0.006                       # (Om_M/Om_DM) * sqrt(<delta_M^2>) = 1.2 * 0.005 = 0.006 (sig_M^2 = 3.6e-5)

AVG_SIN79, _ = quad(lambda ct: abs(2.0 * ct * np.sqrt(max(0.0, 1.0 - ct * ct))) ** (7.0 / 9.0), 0.0, 1.0)


def cosmic_time_s(z):
    """Exact LambdaCDM+radiation cosmic time t(z) in seconds."""
    def integrand(zp):
        e = np.sqrt(Om_R * (1 + zp) ** 4 + Om_M * (1 + zp) ** 3 + Om_L)
        return 1.0 / ((1 + zp) * e)
    val, _ = quad(integrand, z, np.inf, epsrel=1e-9, epsabs=1e-14)
    return val / H0


# ---------- Mass functions psi(m) = (m/rho) dn/dlnm, normalized int psi dlnm = 1 ----------
def build_mass_grid(kind, m_c=10.0, sigma=0.6, gamma_pl=-0.5, q_max=1e3, n_pts=24):
    """Returns (m_grid [Msun], dlnm_weights, psi, avg_m, avg_m2_over_m2)."""
    if kind == "lognormal":
        lo = np.log(m_c) - 4.5 * sigma
        hi = np.log(m_c) + 4.5 * sigma
        lnm = np.linspace(lo, hi, n_pts)
        dlnm = lnm[1] - lnm[0]
        w_trap = np.full(n_pts, dlnm)
        w_trap[0] *= 0.5; w_trap[-1] *= 0.5
        psi = np.exp(-0.5 * ((lnm - np.log(m_c)) / sigma) ** 2) / (np.sqrt(2.0 * np.pi) * sigma)
        psi /= np.sum(psi * w_trap)
    elif kind == "powerlaw":
        # Centered geometrically at m_c with M_max/M_min = q_max
        m_min = m_c / np.sqrt(q_max)
        m_max = m_c * np.sqrt(q_max)
        lnm = np.linspace(np.log(m_min), np.log(m_max), n_pts)
        dlnm = lnm[1] - lnm[0]
        w_trap = np.full(n_pts, dlnm)
        w_trap[0] *= 0.5; w_trap[-1] *= 0.5
        psi = np.exp(gamma_pl * lnm)
        psi /= np.sum(psi * w_trap)
    else:
        raise ValueError(kind)
    m = np.exp(lnm)
    inv_avg = np.sum((psi / m) * w_trap)
    avg_m = 1.0 / inv_avg
    avg_m2 = avg_m * np.sum((psi * m) * w_trap)
    return m, w_trap, psi, avg_m, avg_m2 / (avg_m ** 2)


# ---------- Early two-body channel R_E2 (2404.08416 Eqs. 42, 43, 46, 60) ----------
def S_E_approx(M_tot, avg_m, avg_m2_ratio, f_pbh, sigma_M=SIGMA_M, g_q=1.0):
    """Analytic approximation Eq. (46)-(47) of 2404.08416 (accurate within ~7% for sigma<=2)."""
    Nbar = (M_tot / avg_m) * f_pbh / (f_pbh + sigma_M) * g_q
    x_arg = 5.0 * f_pbh ** 2 / (6.0 * sigma_M ** 2)
    U_val = float(hyperu(21.0 / 74.0, 0.5, x_arg))
    pref = np.sqrt(np.pi) * (5.0 / 6.0) ** (21.0 / 74.0) / gamma_fn(29.0 / 37.0)
    term = (gamma_fn(29.0 / 37.0) / np.sqrt(np.pi)) * U_val
    # Guard asymptotic x_arg >> 1 where term -> 1
    if term <= 0 or term >= 1.0 - 1e-14:
        # Use S_E_max directly when Nbar -> 0
        return float((x_arg ** (21.0 / 74.0)) * U_val * np.exp(-Nbar))
    C = (f_pbh ** 2 * avg_m2_ratio / sigma_M ** 2) / (term ** (-74.0 / 21.0) - 1.0)
    val = pref * (avg_m2_ratio / (Nbar + C) + sigma_M ** 2 / f_pbh ** 2) ** (-21.0 / 74.0) * np.exp(-Nbar)
    return float(val)


def S_L_hutsi(t_sec, f_pbh):
    """Late halo suppression factor Eq. (60) of 2404.08416 (Hutsi et al. 2021)."""
    x = ((t_sec / t0) ** 0.44) * f_pbh
    if x <= 0:
        return 1.0
    val = 0.01 * (x ** (-0.65)) * np.exp(0.03 * (np.log(x) ** 2))
    return float(min(1.0, val))


def d2R_E2_dlnm(m1, m2, t_sec, f_pbh, avg_m, avg_m2_ratio, psi1, psi2,
                include_SL=True, sigma_M=SIGMA_M, g_q=1.0):
    """d^2 R_E2 / (d ln m1 d ln m2) in Gpc^-3 yr^-1."""
    M = m1 + m2
    eta = m1 * m2 / (M * M)
    R0 = 1.6e6 * (f_pbh ** (53.0 / 37.0)) * ((t_sec / t0) ** (-34.0 / 37.0)) \
        * (M ** (-32.0 / 37.0)) * (eta ** (-34.0 / 37.0)) * psi1 * psi2
    se = S_E_approx(M, avg_m, avg_m2_ratio, f_pbh, sigma_M=sigma_M, g_q=g_q)
    sl = S_L_hutsi(t_sec, f_pbh) if include_SL else 1.0
    return R0 * se * sl


# ---------- Exact 2404.08416 Sec. 2.3 benchmark & audit ----------
def K_exact(alpha):
    return float(alpha ** (-16.0 / 9.0) * np.exp(alpha) * gammaincc(25.0 / 9.0, alpha) * gamma_fn(25.0 / 9.0))


def K_paper_typo(alpha):
    return float(alpha ** (-25.0 / 9.0) * np.exp(alpha) * gammaincc(25.0 / 9.0, alpha) * gamma_fn(25.0 / 9.0))


def K_exact_with_Emin_cap(alpha, Emin_over_Eref, gam=1.0):
    """Exact integral of K(E|E') = alpha/E' exp(-alpha(E/E'-1)) Theta(E-E') WITH E' >= Emin
    enforced inside the j lower limit j_min(r) = (r * Emin / Eref)^(4/7)."""
    def integrand(r):
        if r * Emin_over_Eref >= 1.0:
            return 0.0
        jmin = (r * Emin_over_Eref) ** (4.0 / 7.0)
        Ij = (gam / (28.0 / 9.0 - gam)) * (jmin ** (gam - 28.0 / 9.0) - 1.0)
        return alpha * np.exp(-alpha * (r - 1.0)) * (r ** (16.0 / 9.0)) * Ij
    r_max = 1.0 / Emin_over_Eref
    num, _ = quad(integrand, 1.0, min(r_max, 1.0 + 40.0 / alpha), epsrel=1e-8)
    jmin0 = Emin_over_Eref ** (4.0 / 7.0)
    Ij0 = (gam / (28.0 / 9.0 - gam)) * (jmin0 ** (gam - 28.0 / 9.0) - 1.0)
    return float(num / Ij0)


def triplet_Emin_and_dni_prefactor(ma_ms, mb_ms, mc_ms, avg_m_ms, f_pbh, q_tau=20.0, c_j=C_J, c_x4=C_X4):
    """First-principles exact prefactors for initial triplet (m_a, m_b, m_c) -> binding energy E'.
    Computed entirely in log-space to avoid SI float64 overflow (Msun^6 * A_x^7 > 1e308).
    Returns (E_min [J], dn_i_pref [m^-3 J^(16/9)]) such that:
      dn_i(E') / (dE' dn_a/n dn_b/n dn_c/n) = dn_i_pref * (E')^(-25/9).
    """
    ma, mb, mc, avm = ma_ms * Msun, mb_ms * Msun, mc_ms * Msun, avg_m_ms * Msun
    M12 = ma + mb
    M123 = M12 + mc
    ln_n = np.log(f_pbh * rho_DM0 / avm)
    ln_Ax = np.log(4.0 * np.pi / 3.0) + ln_n + 0.75 * np.log(c_x4 * G * ma * mb * M12 / rho_R0)
    ln_ny9 = (
        np.log(3.0) + 5.0 * np.log(c) + np.log(G)
        + 3.0 * np.log(ma * mb) + 7.0 * np.log(c_j * mc / M12)
        + 7.0 * ln_Ax + 2.0 * np.log(f_pbh) + 2.0 * np.log(M123 / avm)
        - np.log(1360.0 * M12 * q_tau * t_eq_RD)
    )
    ln_ny = ln_ny9 / 9.0
    ln_ny_avg = ln_ny + np.log(AVG_SIN79)
    ln_Emin = (36.0 / 37.0) * ln_ny_avg
    ln_dn_pref = np.log(0.5) + ln_n + np.log(0.75) + ln_Ax + ln_ny_avg
    return float(np.exp(ln_Emin)), float(np.exp(ln_dn_pref))


def E_ref_for_binary(m1_ms, m2_ms, t_sec):
    """Binding energy E (J) such that circular (j=1) Peters coalescence time equals t_sec."""
    m1, m2 = m1_ms * Msun, m2_ms * Msun
    M = m1 + m2
    return (3.0 * c ** 5 * G * (m1 * m2) ** 3 / (1360.0 * M * t_sec)) ** 0.25


def rate_E3_2404_analytic(m1, m2, t_sec, f_pbh, avg_m, psi1, psi2, m_grid, w_trap, psi_grid,
                          gam=1.0, K_val=4.0, lam=2.0, include_missing_mass_factor=False):
    """Raidal et al. (2024 v2, arXiv:2404.08416) Eqs. (80)-(84) for comparison."""
    def F_dim(a, b, c_):
        return (a ** (5/3)) * (b ** (5/3)) * (c_ ** (7/9)) * (((a + b) / 2) ** (4/9)) \
            * (((a + b + c_) / 3) ** (2/9)) * (avg_m ** (-43/9))
    def p_ej(a, b, c_):
        s = a + b + c_
        w = np.exp(-lam * np.array([a, b, c_]) / s)
        return w / np.sum(w)
    dn_n = (avg_m / m_grid) * psi_grid * w_trap
    Fbar = 0.0
    for mg, dw in zip(m_grid, dn_n):
        p_a = p_ej(mg, m1, m2)[0]
        p_b = p_ej(m1, mg, m2)[1]
        p_c = p_ej(m1, m2, mg)[2]
        Fbar += dw * ((p_a + p_b) * F_dim(mg, m1, m2) + p_c * F_dim(m1, m2, mg))
    M = m1 + m2
    eta = m1 * m2 / (M * M)
    R_mono = 7.9e4 * (f_pbh ** (144.0 * gam / 259.0 + 47.0 / 37.0)) \
        * ((t_sec / t0) ** (gam / 7.0 - 1.0)) * (avg_m ** ((5.0 * gam - 32.0) / 37.0)) \
        * (np.exp(3.2 * (1.0 - gam)) * gam / (28.0 / 9.0 - gam)) * K_val
    mf = ((avg_m ** 2) / (m1 * m2)) if include_missing_mass_factor else 1.0
    return R_mono * ((M / (2.0 * avg_m)) ** (179.0 * gam / 259.0 - 2122.0 / 333.0)) \
        * ((4.0 * eta) ** (-3.0 * gam / 7.0 - 1.0)) * Fbar * mf * psi1 * psi2


# ---------- Interpolator over calibrated Suite-1 kernels ----------
class Suite1KernelModel:
    def __init__(self, json_path, yt_bin="hier_1.5_4.0"):
        with open(json_path) as f:
            rows = [r for r in json.load(f) if r["yt_bin"] == yt_bin]
        self.qs = np.array(sorted({r["q"] for r in rows}))
        self.mus = np.array(sorted({r["mu3"] for r in rows}))
        self.by_qm = {(r["q"], r["mu3"]): r for r in rows}
        self.lqs = np.log10(self.qs)
        self.lmus = np.log10(self.mus)

        # Build 2D tables (filling missing q x mu corners by nearest valid log-space point!)
        def make_grid(extract_fn, default=0.0):
            arr = np.full((len(self.qs), len(self.mus)), np.nan)
            pts = []
            vals = []
            for i, q in enumerate(self.qs):
                for j, mu in enumerate(self.mus):
                    r = self.by_qm.get((q, mu))
                    if r is not None:
                        v = extract_fn(r)
                        if v is not None and np.isfinite(v):
                            arr[i, j] = v
                            pts.append((self.lqs[i], self.lmus[j]))
                            vals.append(v)
            if not pts:
                return np.full_like(arr, default)
            pts = np.array(pts)
            vals = np.array(vals)
            for i in range(len(self.qs)):
                for j in range(len(self.mus)):
                    if np.isnan(arr[i, j]):
                        # 1D linear along mu at fixed q if possible, else nearest neighbor
                        valid_j = np.where(~np.isnan(arr[i, :]))[0]
                        if len(valid_j) >= 2:
                            arr[i, j] = np.interp(self.lmus[j], self.lmus[valid_j], arr[i, valid_j])
                        else:
                            d2 = (pts[:, 0] - self.lqs[i]) ** 2 + (pts[:, 1] - self.lmus[j]) ** 2
                            arr[i, j] = vals[np.argmin(d2)]
            return arr

        self.f_esc = RegularGridInterpolator((self.lqs, self.lmus), make_grid(lambda r: r["f_esc"], 1.0), bounds_error=False, fill_value=None)
        self.f_triple = RegularGridInterpolator((self.lqs, self.lmus), make_grid(lambda r: r["f_triple"], 0.0), bounds_error=False, fill_value=None)
        self.P_pert = RegularGridInterpolator((self.lqs, self.lmus), make_grid(lambda r: r["P_pert"], 1.0), bounds_error=False, fill_value=None)
        self.p0 = RegularGridInterpolator((self.lqs, self.lmus), make_grid(lambda r: r["p_ej0"], 0.33), bounds_error=False, fill_value=None)
        self.p1 = RegularGridInterpolator((self.lqs, self.lmus), make_grid(lambda r: r["p_ej1"], 0.33), bounds_error=False, fill_value=None)
        self.p2 = RegularGridInterpolator((self.lqs, self.lmus), make_grid(lambda r: r["p_ej2"], 0.34), bounds_error=False, fill_value=None)
        self.gam = RegularGridInterpolator((self.lqs, self.lmus), make_grid(lambda r: r["gamma"], 1.0), bounds_error=False, fill_value=None)
        # Per-channel median E_ratio and gamma (fallback to overall if channel count < 10)
        self.gam_k = {}
        self.lmed_E_k = {}
        for k in ("0", "1", "2"):
            self.gam_k[k] = RegularGridInterpolator(
                (self.lqs, self.lmus),
                make_grid(lambda r, kk=k: r["channels"].get(kk, {}).get("gamma", r["gamma"]), 1.0),
                bounds_error=False, fill_value=None,
            )
            self.lmed_E_k[k] = RegularGridInterpolator(
                (self.lqs, self.lmus),
                make_grid(lambda r, kk=k: np.log10(max(1e-6, r["channels"].get(kk, {}).get("med_E_ratio", 1.0))), 0.0),
                bounds_error=False, fill_value=None,
            )
        # Store raw empirical E_ratio samples? Even better: compute channel-averaged quantile points (5,25,50,75,95)
        self.q_levels = np.array([0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95])
        self.lE_quants = [
            RegularGridInterpolator(
                (self.lqs, self.lmus),
                make_grid(lambda r, qi=idx: np.log10(max(1e-6, r["er_quantiles"][qi])) if r["er_quantiles"] else np.nan, 0.0),
                bounds_error=False, fill_value=None,
            )
            for idx in range(len(self.q_levels))
        ]
        # Trapezoidal weights for the 7 quantiles? Use midpoint bin weights around [0.05,0.1,0.25,0.5,0.75,0.9,0.95]
        self.q_weights = np.array([0.075, 0.10, 0.20, 0.25, 0.20, 0.10, 0.075])

    def _clip_pt(self, q, mu3):
        lq = float(np.clip(np.log10(max(q, 1.0)), self.lqs[0], self.lqs[-1]))
        lmu = float(np.clip(np.log10(max(mu3, 1e-10)), self.lmus[0], self.lmus[-1]))
        return np.array([[lq, lmu]])

    def query(self, q, mu3):
        pt = self._clip_pt(q, mu3)
        p0 = max(0.0, float(self.p0(pt)[0]))
        p1 = max(0.0, float(self.p1(pt)[0]))
        p2 = max(0.0, float(self.p2(pt)[0]))
        ps = p0 + p1 + p2
        if ps > 0:
            p0, p1, p2 = p0 / ps, p1 / ps, p2 / ps
        # Note: if q == 1, enforce exact 0 <-> 1 symmetry
        if abs(q - 1.0) < 1e-6:
            p0 = p1 = 0.5 * (p0 + p1)
        f_esc = float(np.clip(self.f_esc(pt)[0], 0.0, 1.0))
        f_tr = float(np.clip(self.f_triple(pt)[0], 0.0, 1.0))
        g_all = float(np.clip(self.gam(pt)[0], 0.12, 2.5))
        g_k = [float(np.clip(self.gam_k[k](pt)[0], 0.12, 2.5)) for k in ("0", "1", "2")]
        r_med_k = [float(10.0 ** self.lmed_E_k[k](pt)[0]) for k in ("0", "1", "2")]
        r_quants = np.array([10.0 ** float(fn(pt)[0]) for fn in self.lE_quants])
        return f_esc, f_tr, (p0, p1, p2), g_all, g_k, r_med_k, r_quants


def _precompute_triplet_cache(m_grid, w_trap, psi_grid, avg_m, kmodel: Suite1KernelModel, g_q_fn=None):
    """Vectorized precomputation of all (i<=j, k) triplet kernel lookups and f_pbh/t-independent factors.
    Speeds up the (f_pbh, z) sweep by >200x (runs in <1 s total)."""
    n = len(m_grid)
    dn_n = (avg_m / m_grid) * psi_grid * w_trap
    ii_list, jj_list, kk_list = [], [], []
    for i in range(n):
        for j in range(i, n):
            for k in range(n):
                ii_list.append(i); jj_list.append(j); kk_list.append(k)
    ii = np.array(ii_list, dtype=np.int32)
    jj = np.array(jj_list, dtype=np.int32)
    kk = np.array(kk_list, dtype=np.int32)

    ma = m_grid[ii]
    mb = m_grid[jj]
    mc = m_grid[kk]
    sym = np.where(ii == jj, 1.0, 2.0)
    q = mb / ma
    M12 = ma + mb
    mu3 = mc / M12
    gq = np.array([g_q_fn(float(qv)) for qv in q]) if g_q_fn is not None else np.ones_like(q)
    w_trip = sym * dn_n[ii] * dn_n[jj] * dn_n[kk] * gq

    # Batch interpolate all kernels in one NumPy call
    lq = np.clip(np.log10(np.maximum(q, 1.0)), kmodel.lqs[0], kmodel.lqs[-1])
    lmu = np.clip(np.log10(np.maximum(mu3, 1e-10)), kmodel.lmus[0], kmodel.lmus[-1])
    pts = np.column_stack([lq, lmu])

    p0 = np.maximum(0.0, kmodel.p0(pts))
    p1 = np.maximum(0.0, kmodel.p1(pts))
    p2 = np.maximum(0.0, kmodel.p2(pts))
    ps = np.maximum(p0 + p1 + p2, 1e-30)
    p0, p1, p2 = p0 / ps, p1 / ps, p2 / ps
    eq_mask = np.abs(q - 1.0) < 1e-6
    p01 = 0.5 * (p0[eq_mask] + p1[eq_mask])
    p0[eq_mask] = p01; p1[eq_mask] = p01

    f_esc = np.clip(kmodel.f_esc(pts), 0.0, 1.0)
    f_tr = np.clip(kmodel.f_triple(pts), 0.0, 1.0)
    g_k = [np.clip(kmodel.gam_k[c_](pts), 0.12, 2.5) for c_ in ("0", "1", "2")]
    r_med_k = [10.0 ** kmodel.lmed_E_k[c_](pts) for c_ in ("0", "1", "2")]
    r_quants = np.column_stack([10.0 ** fn(pts) for fn in kmodel.lE_quants])  # (M, 7)
    med_all = np.maximum(1e-6, r_quants[:, 3])

    # Exact SI log-space parts independent of f_pbh and t_sec:
    # ln_n = ln(f_pbh) + ln(rho_DM0 / avm)
    # ln_Ax = ln(f_pbh) + c_Ax
    # ln_ny9 = 9*ln(f_pbh) + c_ny9  => ln_ny = ln(f_pbh) + c_ny9/9
    # ln_Emin = (36/37)*(ln(f_pbh) + ln_ny_avg0)
    # ln_dn_pref = (25/9)? Check: ln_n + ln_Ax + ln_ny = 3*ln(f_pbh) + const!
    ma_si, mb_si, mc_si, avm_si = ma * Msun, mb * Msun, mc * Msun, avg_m * Msun
    M12_si = ma_si + mb_si
    M123_si = M12_si + mc_si
    ln_n0 = np.log(rho_DM0 / avm_si)
    ln_Ax0 = np.log(4.0 * np.pi / 3.0) + ln_n0 + 0.75 * np.log(C_X4 * G * ma_si * mb_si * M12_si / rho_R0)
    ln_ny9_0 = (
        np.log(3.0) + 5.0 * np.log(c) + np.log(G)
        + 3.0 * np.log(ma_si * mb_si) + 7.0 * np.log(C_J * mc_si / M12_si)
        + 7.0 * ln_Ax0 + 2.0 * np.log(M123_si / avm_si)
        - np.log(1360.0 * M12_si * 20.0 * t_eq_RD)
    )
    ln_ny_avg0 = ln_ny9_0 / 9.0 + np.log(AVG_SIN79)
    ln_Emin0 = (36.0 / 37.0) * ln_ny_avg0
    ln_dn_pref0 = np.log(0.5) + ln_n0 + np.log(0.75) + ln_Ax0 + ln_ny_avg0

    eta12 = ma * mb / (M12 * M12)
    j_tau12_0 = 1.7e-2 * (M12 ** (5.0 / 37.0)) * ((4.0 * eta12) ** (3.0 / 37.0))

    # Channel outputs: (idx1, idx2, p_ch, gam_ch, rs_ch)
    channels = []
    for ch, (i1, i2, pch) in enumerate(((jj, kk, p0), (ii, kk, p1), (ii, jj, p2))):
        scale_ch = r_med_k[ch] / med_all
        rs_ch = r_quants * scale_ch[:, None]  # (M, 7)
        channels.append((i1, i2, pch, g_k[ch], rs_ch))

    return {
        "n": n, "w_trap": w_trap, "w_trip": w_trip,
        "f_esc": f_esc, "f_tr": f_tr, "mu3": mu3,
        "ln_Emin0": ln_Emin0, "ln_dn_pref0": ln_dn_pref0,
        "j_tau12_0": j_tau12_0, "channels": channels,
        "q_weights": kmodel.q_weights,
        "E_ref0_mat": np.array([[E_ref_for_binary(m_grid[i], m_grid[j], t0) for j in range(n)] for i in range(n)]),
    }


def eval_RE3_from_cache(cache, t_sec, f_pbh, include_triples=False, use_quantile_E=True, apply_ambient_floor=False):
    n = cache["n"]
    w_trap = cache["w_trap"]
    R_mat = np.zeros((n, n))
    # E_min(f) = E_min0 * f^(36/37), dn_pref(f) = dn_pref0 * f^3
    E_min = np.exp(cache["ln_Emin0"]) * (f_pbh ** (36.0 / 37.0))
    dn_pref = np.exp(cache["ln_dn_pref0"]) * (f_pbh ** 3)
    f_surv = (cache["f_esc"] + cache["f_tr"]) if include_triples else cache["f_esc"]
    base_w = cache["w_trip"] * f_surv * dn_pref / (4.0 * t_sec) * (Gpc ** 3) * yr

    if apply_ambient_floor:
        j_tau12 = cache["j_tau12_0"] * ((t_sec / t0) ** (3.0 / 37.0)) * (f_pbh ** (16.0 / 37.0))
        base_w = np.where(2.0 * cache["mu3"] >= j_tau12, base_w, 0.0)

    E_ref_mat = cache["E_ref0_mat"] * ((t_sec / t0) ** (-0.25))
    qw = cache["q_weights"]
    dw_mat = np.outer(w_trap, w_trap)

    for i1, i2, pch, gam, rs_ch in cache["channels"]:
        E_ref = E_ref_mat[i1, i2]
        x_lim = E_min / E_ref  # (M,)
        if use_quantile_E:
            rx = rs_ch * x_lim[:, None]  # (M, 7)
            valid = (rx > 0.0) & (rx < 1.0)
            rx_s = np.where(valid, rx, 0.5)
            jmin = rx_s ** (4.0 / 7.0)
            denom = (28.0 / 9.0) - gam[:, None]
            Ij = (gam[:, None] / denom) * (jmin ** (-denom) - 1.0)
            term = np.where(valid, (rs_ch ** (16.0 / 9.0)) * Ij, 0.0)
            contrib = term @ qw
        else:
            rv = rs_ch[:, 3]
            rx = rv * x_lim
            valid = (rx > 0.0) & (rx < 1.0)
            rx_s = np.where(valid, rx, 0.5)
            jmin = rx_s ** (4.0 / 7.0)
            denom = (28.0 / 9.0) - gam
            Ij = (gam / denom) * (jmin ** (-denom) - 1.0)
            contrib = np.where(valid, (rv ** (16.0 / 9.0)) * Ij, 0.0)

        R_val = base_w * pch * (E_ref ** (-16.0 / 9.0)) * contrib
        # Scatter-add cleanly with np.add.at
        same = (i1 == i2)
        if np.any(same):
            np.add.at(R_mat, (i1[same], i2[same]), R_val[same])
        diff = ~same
        if np.any(diff):
            half = 0.5 * R_val[diff]
            np.add.at(R_mat, (i1[diff], i2[diff]), half)
            np.add.at(R_mat, (i2[diff], i1[diff]), half)
    R_mat /= dw_mat
    return R_mat


def compute_calibrated_RE3_matrix(m_grid, w_trap, psi_grid, avg_m, t_sec, f_pbh,
                                  kmodel: Suite1KernelModel,
                                  include_triples=False,
                                  use_quantile_E=True,
                                  apply_ambient_floor=False,
                                  g_q_fn=None):
    cache = _precompute_triplet_cache(m_grid, w_trap, psi_grid, avg_m, kmodel, g_q_fn=g_q_fn)
    return eval_RE3_from_cache(cache, t_sec, f_pbh, include_triples, use_quantile_E, apply_ambient_floor)


def integrate_R_mat(R_mat, w_trap):
    return float(np.sum(R_mat * np.outer(w_trap, w_trap)))


def run_benchmark_2404(out_dir):
    """Verify exact reproduction of 2404.08416 Eqs. (81), (84), and S_E Eq. (43) vs (46)."""
    rows_K = []
    for alpha in [0.5, 1.0, 2.0, 5.0, 10.0]:
        def num_K(x):
            return x ** (16.0 / 9.0) * alpha * np.exp(-alpha * (x - 1.0))
        kn, _ = quad(num_K, 1.0, np.inf, epsrel=1e-9)
        rows_K.append({
            "alpha": alpha,
            "K_numerical": kn,
            "K_exact_alpha_m16_9": K_exact(alpha),
            "K_2404_eq81_typo_m25_9": K_paper_typo(alpha),
            "K_with_Emin_cap_f1_m1": K_exact_with_Emin_cap(alpha, Emin_over_Eref=1.5e-2, gam=1.0),
        })
    # Exact monochromatic comparison f=1, m=1 Msun, K=1
    m_ms = 1.0
    E_min, dn_i_pref = triplet_Emin_and_dni_prefactor(m_ms, m_ms, m_ms, m_ms, 1.0)
    E_ref = E_ref_for_binary(m_ms, m_ms, t0)
    jmin = (E_min / E_ref) ** (4.0 / 7.0)
    mono = {}
    for gam in [1.0, 1.5, 2.0]:
        Ij = (gam / (28.0 / 9.0 - gam)) * (jmin ** (gam - 28.0 / 9.0) - 1.0)
        R_calc = dn_i_pref * (E_ref ** (-16.0 / 9.0)) / (4.0 * t0) * Ij * (Gpc ** 3) * yr
        R_eq84 = 7.9e4 * np.exp(3.2 * (1.0 - gam)) * gam / (28.0 / 9.0 - gam)
        mono[f"gamma_{gam}"] = {
            "R_first_principles_K1": R_calc,
            "R_2404_eq84_K1": R_eq84,
            "ratio": R_calc / R_eq84,
            "K_alpha1_naive": K_exact(1.0),
            "K_alpha1_Emin_capped": K_exact_with_Emin_cap(1.0, E_min / E_ref, gam=gam),
        }
    bench = {
        "constants": {"C_RA": C_RA, "C_X4": C_X4, "C_J": C_J, "SIGMA_M": SIGMA_M, "t_eq_RD_kyr": t_eq_RD / kyr},
        "mono_f1_m1_Emin_over_Eref": E_min / E_ref,
        "mono_f1_m1_jmin": jmin,
        "mono_comparison": mono,
        "K_alpha_audit": rows_K,
    }
    with open(os.path.join(out_dir, "benchmark_2404.json"), "w") as f:
        json.dump(bench, f, indent=2)
    print("Benchmark 2404 mono (gamma=1, K=1): ratio =", f"{mono['gamma_1.0']['ratio']:.4f}",
          "| K(1) naive =", f"{K_exact(1.0):.3f}",
          "vs capped =", f"{mono['gamma_1.0']['K_alpha1_Emin_capped']:.3f}")
    return bench


def run_halo_threshold_table(s2_json, out_dir):
    with open(s2_json) as f:
        rows = json.load(f)
    out = []
    for r in rows:
        out.append({
            "q": r["q"], "mu3": r["mu3"], "j0": r["j0"], "v_inf": r["v_inf"],
            "sigma_pert_j": r["sigma_pert_j"], "sigma_pert_j_se": r["sigma_pert_j_se"],
            "sigma_tau10": r["sigma_tau10"], "sigma_tau10_se": r["sigma_tau10_se"],
            "sigma_strong": r["sigma_strong"], "sigma_swap": r["sigma_swap"],
            "sigma_eq49": r["sigma_eq49"],
            "ratio_pert_j_to_eq49": r["ratio_pert_j_to_eq49"],
            "ratio_tau10_to_eq49": r["ratio_tau10_to_eq49"],
            "ratio_strong_to_eq49": r["ratio_strong_to_eq49"],
            # At fixed rho_PBH, n_3 * sigma propto sigma / mu3!
            # Eq. VII.8 predicts t_pert propto mu3^(+1/3), i.e. (sigma/mu3) propto mu3^(-1/3)
            "rate_factor_sim_over_eq49_tau10": r["ratio_tau10_to_eq49"],
            "t_pert_sim_over_carr2026_tau10": (1.0 / r["ratio_tau10_to_eq49"]) if (r["ratio_tau10_to_eq49"] and r["ratio_tau10_to_eq49"] > 0) else np.nan,
            "gamma_close": r["gamma_close"], "p_ej2_close": r["p_ej2_close"],
            "med_abs_dj_close": r["med_abs_dj_close"],
        })
    path = os.path.join(out_dir, "halo_threshold_suite2.csv")
    if out:
        with open(path, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(out[0].keys()))
            w.writeheader()
            w.writerows(out)
    print(f"Wrote {len(out)} halo-threshold rows to {path}")


def _precompute_2404_Fbar_and_base(m_grid, w_trap, psi_grid, avg_m, gam=1.0, K_val=4.0, lam=2.0,
                                    include_missing_mass_factor=False):
    """Vectorized precomputation of 2404.08416 Eqs. (80)-(84) total rate factor at (f=1, t=t0)."""
    n = len(m_grid)
    dn_n = (avg_m / m_grid) * psi_grid * w_trap

    def F_dim(a, b, c_):
        return (a ** (5 / 3)) * (b ** (5 / 3)) * (c_ ** (7 / 9)) * (((a + b) / 2) ** (4 / 9)) \
            * (((a + b + c_) / 3) ** (2 / 9)) * (avg_m ** (-43 / 9))

    def p_ej_arr(a, b, c_):
        s = a + b + c_
        ea, eb, ec = np.exp(-lam * a / s), np.exp(-lam * b / s), np.exp(-lam * c_ / s)
        norm = ea + eb + ec
        return ea / norm, eb / norm, ec / norm

    m1 = m_grid[:, None, None]
    m2 = m_grid[None, :, None]
    mg = m_grid[None, None, :]
    p_a = p_ej_arr(mg, m1, m2)[0]
    p_b = p_ej_arr(m1, mg, m2)[1]
    p_c = p_ej_arr(m1, m2, mg)[2]
    Fbar = np.sum(dn_n[None, None, :] * ((p_a + p_b) * F_dim(mg, m1, m2) + p_c * F_dim(m1, m2, mg)), axis=2)

    M = m_grid[:, None] + m_grid[None, :]
    eta = (m_grid[:, None] * m_grid[None, :]) / (M * M)
    mf = ((avg_m ** 2) / (m_grid[:, None] * m_grid[None, :])) if include_missing_mass_factor else 1.0
    R_mono_0 = 7.9e4 * (avg_m ** ((5.0 * gam - 32.0) / 37.0)) * (np.exp(3.2 * (1.0 - gam)) * gam / (28.0 / 9.0 - gam)) * K_val
    mat0 = R_mono_0 * ((M / (2.0 * avg_m)) ** (179.0 * gam / 259.0 - 2122.0 / 333.0)) \
        * ((4.0 * eta) ** (-3.0 * gam / 7.0 - 1.0)) * Fbar * mf * np.outer(psi_grid, psi_grid)
    return mat0


def _eval_R2_total(m_grid, w_trap, psi_grid, avg_m, m2r, t_sec, f_pbh, include_SL=True, g_q_mat=None):
    M = m_grid[:, None] + m_grid[None, :]
    eta = (m_grid[:, None] * m_grid[None, :]) / (M * M)
    R0 = 1.6e6 * (f_pbh ** (53.0 / 37.0)) * ((t_sec / t0) ** (-34.0 / 37.0)) \
        * (M ** (-32.0 / 37.0)) * (eta ** (-34.0 / 37.0)) * np.outer(psi_grid, psi_grid)
    # Vectorized S_E_approx
    gq = 1.0 if g_q_mat is None else g_q_mat
    Nbar = (M / avg_m) * f_pbh / (f_pbh + SIGMA_M) * gq
    x_arg = 5.0 * f_pbh ** 2 / (6.0 * SIGMA_M ** 2)
    U_val = float(hyperu(21.0 / 74.0, 0.5, x_arg))
    pref = np.sqrt(np.pi) * (5.0 / 6.0) ** (21.0 / 74.0) / gamma_fn(29.0 / 37.0)
    term = (gamma_fn(29.0 / 37.0) / np.sqrt(np.pi)) * U_val
    if term <= 0 or term >= 1.0 - 1e-14:
        se = (x_arg ** (21.0 / 74.0)) * U_val * np.exp(-Nbar)
    else:
        C = (f_pbh ** 2 * m2r / SIGMA_M ** 2) / (term ** (-74.0 / 21.0) - 1.0)
        se = pref * (m2r / (Nbar + C) + SIGMA_M ** 2 / f_pbh ** 2) ** (-21.0 / 74.0) * np.exp(-Nbar)
    sl = S_L_hutsi(t_sec, f_pbh) if include_SL else 1.0
    return float(np.sum(R0 * se * sl * np.outer(w_trap, w_trap)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", required=True)
    args = ap.parse_args()
    out_dir = args.data_dir

    run_benchmark_2404(out_dir)
    s1_json = os.path.join(out_dir, "kernels_suite1.json")
    s2_json = os.path.join(out_dir, "kernels_suite2.json")
    run_halo_threshold_table(s2_json, out_dir)

    km_hier = Suite1KernelModel(s1_json, yt_bin="hier_1.5_4.0")
    km_all = Suite1KernelModel(s1_json, yt_bin="all_1.0_4.0")

    # 1. Stage-2 quadrature convergence check (N_m = 16, 24, 36, 48)
    conv_rows = []
    for kind, sig in [("lognormal", 0.6), ("lognormal", 1.5), ("powerlaw", 0.0)]:
        for n_pts in [16, 24, 36, 48]:
            mg, wt, psi, avm, m2r = build_mass_grid(kind, m_c=10.0, sigma=sig, gamma_pl=-0.5, q_max=1e3, n_pts=n_pts)
            R3 = integrate_R_mat(compute_calibrated_RE3_matrix(mg, wt, psi, avm, t0, 0.1, km_hier), wt)
            R2 = _eval_R2_total(mg, wt, psi, avm, m2r, t0, 0.1, True)
            conv_rows.append({"kind": kind, "sigma": sig, "n_pts": n_pts, "R_E3_cal": R3, "R_E2": R2, "ratio_E3_E2": R3 / R2})
    with open(os.path.join(out_dir, "convergence_stage2.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(conv_rows[0].keys()))
        w.writeheader(); w.writerows(conv_rows)
    print("Stage-2 quadrature convergence done.", flush=True)

    # 2. Lognormal grid: sigma in [0.05, 0.3, 0.6, 1.0, 1.5, 2.0], f_PBH, z
    f_grid = [1e-4, 1e-3, 1e-2, 0.03, 0.1, 0.3, 1.0]
    z_grid = [0.0, 0.5, 1.0, 2.0, 5.0, 10.0, 30.0, 100.0]
    t_grid = [cosmic_time_s(z) for z in z_grid]
    n_m = 28

    ln_rows = []
    for sig in [0.05, 0.3, 0.6, 1.0, 1.5, 2.0]:
        mg, wt, psi, avm, m2r = build_mass_grid("lognormal", m_c=10.0, sigma=sig, n_pts=n_m)
        dw_mat = np.outer(wt, wt)
        cache_hier = _precompute_triplet_cache(mg, wt, psi, avm, km_hier)
        cache_all = _precompute_triplet_cache(mg, wt, psi, avm, km_all)
        r2404_0 = float(np.sum(_precompute_2404_Fbar_and_base(mg, wt, psi, avm, gam=1.0, K_val=4.0, lam=2.0, include_missing_mass_factor=False) * dw_mat))
        r2404_mf0 = float(np.sum(_precompute_2404_Fbar_and_base(mg, wt, psi, avm, gam=1.0, K_val=4.0, lam=2.0, include_missing_mass_factor=True) * dw_mat))
        for fp in f_grid:
            for z, ts in zip(z_grid, t_grid):
                R3_cal = integrate_R_mat(eval_RE3_from_cache(cache_hier, ts, fp), wt)
                R3_tri = integrate_R_mat(eval_RE3_from_cache(cache_hier, ts, fp, include_triples=True), wt)
                R3_all = integrate_R_mat(eval_RE3_from_cache(cache_all, ts, fp), wt)
                R3_amb = integrate_R_mat(eval_RE3_from_cache(cache_hier, ts, fp, apply_ambient_floor=True), wt)
                scale_2404 = (fp ** (144.0 / 259.0 + 47.0 / 37.0)) * ((ts / t0) ** (1.0 / 7.0 - 1.0))
                R3_2404_g1 = r2404_0 * scale_2404
                R3_2404_mf = r2404_mf0 * scale_2404
                R2 = _eval_R2_total(mg, wt, psi, avm, m2r, ts, fp, True)
                R2_noSL = _eval_R2_total(mg, wt, psi, avm, m2r, ts, fp, False)
                ln_rows.append({
                    "m_c": 10.0, "sigma": sig, "avg_m": avm, "f_pbh": fp, "z": z, "t_over_t0": ts / t0,
                    "R_E3_cal": R3_cal, "R_E3_cal_incl_triples": R3_tri, "R_E3_all_yt1_4": R3_all,
                    "R_E3_ambient_floor": R3_amb,
                    "R_E3_2404_g1": R3_2404_g1, "R_E3_2404_g1_with_mf": R3_2404_mf,
                    "R_E2": R2, "R_E2_noSL": R2_noSL,
                    "ratio_E3cal_E2": R3_cal / R2 if R2 > 0 else np.nan,
                    "ratio_E3cal_2404": R3_cal / R3_2404_g1 if R3_2404_g1 > 0 else np.nan,
                    "ratio_E3amb_E2": R3_amb / R2 if R2 > 0 else np.nan,
                })
    with open(os.path.join(out_dir, "rates_lognormal.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(ln_rows[0].keys()))
        w.writeheader(); w.writerows(ln_rows)
    print(f"Wrote {len(ln_rows)} lognormal rate rows.", flush=True)

    # 3. Power-law grid (gamma_PL = -0.5, +0.5, q_max = 1e3; Poisson vs Dizon 2025 G(q) ~ q^(-6/5)!)
    def dizon_gq(q):
        return float(max(1e-6, q) ** (-1.2))
    pl_rows = []
    for gpl in [-0.5, 0.5]:
        mg, wt, psi, avm, m2r = build_mass_grid("powerlaw", m_c=10.0, gamma_pl=gpl, q_max=1e3, n_pts=n_m)
        dw_mat = np.outer(wt, wt)
        q_mat = np.maximum(mg[:, None], mg[None, :]) / np.minimum(mg[:, None], mg[None, :])
        gq_mat = np.maximum(1e-6, q_mat) ** (-1.2)
        r2404_0 = float(np.sum(_precompute_2404_Fbar_and_base(mg, wt, psi, avm, gam=1.0, K_val=4.0, lam=2.0) * dw_mat))
        for use_dizon in [False, True]:
            gfn = dizon_gq if use_dizon else None
            cache_pl = _precompute_triplet_cache(mg, wt, psi, avm, km_hier, g_q_fn=gfn)
            for fp in f_grid:
                for z, ts in [(0.0, t_grid[0]), (1.0, t_grid[2]), (10.0, t_grid[5])]:
                    R3_cal = integrate_R_mat(eval_RE3_from_cache(cache_pl, ts, fp), wt)
                    R3_amb = integrate_R_mat(eval_RE3_from_cache(cache_pl, ts, fp, apply_ambient_floor=True), wt)
                    R3_2404 = r2404_0 * (fp ** (144.0 / 259.0 + 47.0 / 37.0)) * ((ts / t0) ** (1.0 / 7.0 - 1.0))
                    R2 = _eval_R2_total(mg, wt, psi, avm, m2r, ts, fp, True, g_q_mat=(gq_mat if use_dizon else None))
                    pl_rows.append({
                        "gamma_pl": gpl, "dizon_gq": int(use_dizon), "q_max": 1e3, "avg_m": avm,
                        "f_pbh": fp, "z": z, "R_E3_cal": R3_cal, "R_E3_amb": R3_amb,
                        "R_E3_2404_g1": R3_2404, "R_E2": R2,
                        "ratio_E3cal_E2": R3_cal / R2 if R2 > 0 else np.nan,
                        "ratio_E3cal_2404": R3_cal / R3_2404 if R3_2404 > 0 else np.nan,
                    })
    with open(os.path.join(out_dir, "rates_powerlaw.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(pl_rows[0].keys()))
        w.writeheader(); w.writerows(pl_rows)
    print(f"Wrote {len(pl_rows)} power-law rate rows.", flush=True)

    # 4. Crossover f_PBH,crit(sigma, z) where R_E3 == R_E2 (log-linear interpolation)
    cross_rows = []
    for sig in [0.05, 0.3, 0.6, 1.0, 1.5, 2.0]:
        for z in [0.0, 1.0, 10.0, 100.0]:
            sub = [r for r in ln_rows if r["sigma"] == sig and r["z"] == z]
            sub.sort(key=lambda r: r["f_pbh"])
            fs = np.array([r["f_pbh"] for r in sub])
            for label, col in [("cal", "ratio_E3cal_E2"), ("amb", "ratio_E3amb_E2"),
                               ("2404", None)]:
                if col is not None:
                    rats = np.array([r[col] for r in sub])
                else:
                    rats = np.array([r["R_E3_2404_g1"] / r["R_E2"] if r["R_E2"] > 0 else np.nan for r in sub])
                lrat = np.log10(np.maximum(rats, 1e-30))
                fcrit = np.nan
                if np.all(lrat > 0):
                    fcrit = float(fs[0])  # < min
                    note = "<1e-4"
                elif np.all(lrat < 0):
                    fcrit = np.nan
                    note = ">1.0"
                else:
                    idx = np.where(np.diff(np.sign(lrat)))[0][0]
                    t = -lrat[idx] / (lrat[idx + 1] - lrat[idx])
                    fcrit = float(10 ** (np.log10(fs[idx]) + t * (np.log10(fs[idx + 1]) - np.log10(fs[idx]))))
                    note = "crossed"
                cross_rows.append({"sigma": sig, "z": z, "model": label, "f_crit": fcrit, "status": note})
    with open(os.path.join(out_dir, "crossover_summary.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(cross_rows[0].keys()))
        w.writeheader(); w.writerows(cross_rows)

    # 5. Save 2D differential rate matrices at z=0 for lognormal sigma=0.6, 1.5 and powerlaw gamma_pl=-0.5
    diff_pack = {}
    for tag, kind, sig, gpl in [("ln06", "lognormal", 0.6, 0.0), ("ln15", "lognormal", 1.5, 0.0), ("plm05", "powerlaw", 0.0, -0.5)]:
        mg, wt, psi, avm, m2r = build_mass_grid(kind, m_c=10.0, sigma=sig, gamma_pl=gpl, q_max=1e3, n_pts=n_m)
        diff_pack[f"{tag}_m"] = mg
        diff_pack[f"{tag}_w"] = wt
        for fp in [0.01, 0.1, 1.0]:
            R3m = compute_calibrated_RE3_matrix(mg, wt, psi, avm, t0, fp, km_hier)
            R2m = np.array([[d2R_E2_dlnm(mg[i], mg[j], t0, fp, avm, m2r, psi[i], psi[j], True) for j in range(n_m)] for i in range(n_m)])
            R2404m = np.array([[rate_E3_2404_analytic(mg[i], mg[j], t0, fp, avm, psi[i], psi[j], mg, wt, psi, gam=1.0, K_val=4.0, lam=2.0) for j in range(n_m)] for i in range(n_m)])
            fkey = str(fp).replace(".", "p")
            diff_pack[f"{tag}_f{fkey}_R3cal"] = R3m
            diff_pack[f"{tag}_f{fkey}_R2"] = R2m
            diff_pack[f"{tag}_f{fkey}_R2404"] = R2404m
    np.savez_compressed(os.path.join(out_dir, "diff_rates_m1_m2.npz"), **diff_pack)
    print("Saved diff_rates_m1_m2.npz and crossover_summary.csv.")


if __name__ == "__main__":
    main()

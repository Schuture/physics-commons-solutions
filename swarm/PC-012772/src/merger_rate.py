#!/usr/bin/env python3
"""Stage-2 merger-rate integrator for PC-012772.

Combines calibrated unequal-mass early 3-body kernels (Suite 1 & Suite 2 from pbh_3body)
with exact cosmological decoupling/rate integrals to compute:
  - d^2 R_E3 / (d ln m1 d ln m2) (z, f_PBH) for lognormal (sigma = 0.05..2.0) and
    double-bounded power-law (gamma_PL = -1/2, +1/2, q_max = 10^3) mass functions,
    integrating directly with the measured per-channel empirical angular-momentum
    distribution P(j | q, mu3, ch) (with local small-j tail continuation and flat/thermal
    tail brackets) alongside the legacy power-law P(j) fit for direct comparison;
  - exact root-finding (scipy.optimize.brentq) for the crossover f_PBH,crit where
    R_E3 = R_E2 across sigma and z;
  - comparison against Raidal, Vaskonen & Veermae (2024 v2, arXiv:2404.08416) Eqs. (81)-(84),
    including exact audits of Eq. (81), the E' >= E_min boundary cap, and <m>^2/(m1 m2);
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
from scipy.optimize import brentq
from scipy.special import erfc, gamma as gamma_fn, gammaincc, hyp2f1, hyperu, j0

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

# Exact early decoupling coefficients (verified against pbh_3body Test 2)
C_RA = 0.10585 * (8.0 * np.pi / 3.0)  # r_a = C_RA * rho_R0 * x^4 / M12  (~0.8868)
C_X4 = 1.0 / (2.0 * C_RA)             # x^4 = C_X4 * G m1 m2 M12 / (rho_R0 E')
C_J = 1.380                           # j_12 = C_J * (m3/M12) * (N(x)/N(y)) * |sin 2 theta|
SIGMA_M = 0.006                       # (Om_M/Om_DM) * sqrt(<delta_M^2>) = 1.2 * 0.005 = 0.006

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
    if term <= 0 or term >= 1.0 - 1e-14:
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


def _N_c_cont_2404(t_sec, f_pbh):
    """Continuous solution of 18 * t_r(N_c) = t(z) (2404.08416 Eqs. 51-52)."""
    rhs = (t_sec / (36.0 * kyr)) * (f_pbh ** 2.5)
    if rhs <= 0.0:
        return 0.0
    fn = lambda N: (N ** 1.75) / np.log(N / f_pbh) - rhs
    if fn(2.0001) >= 0.0:
        return 2.0
    hi = 10.0
    while fn(hi) < 0.0 and hi < 1e12:
        hi *= 10.0
    return float(brentq(fn, 2.0001, hi))


def _N_star_2404(z, f_pbh):
    """Characteristic PBH halo size N*(z) (2404.08416 Eqs. 58-59, using 2F1 via Pfaff)."""
    a = 0.25 * (1.0 - np.sqrt(21.0))
    b = 0.25 * (1.0 + np.sqrt(21.0))
    arg = -(z_eq + 1.0) / (z + 1.0)
    w = arg / (arg - 1.0)
    val_2f1 = ((1.0 - arg) ** (-a)) * float(hyp2f1(a, 1.0 - b, 1.0, w))
    delta_star = 1.69 / (f_pbh * val_2f1)
    return 1.0 / (np.log(1.0 + delta_star) - delta_star / (1.0 + delta_star))


def _S_L_exact_int_2404(z, f_pbh, Nc_int, include_subhalos=False):
    """Discrete evaluation of 2404.08416 Eqs. (55)-(59) with sum_{N>=2} p_N = 1."""
    if Nc_int < 3:
        return 1.0
    zc = f_pbh * z_eq / np.sqrt(Nc_int)
    if zc <= z:
        return 1.0
    Nst = _N_star_2404(zc, f_pbh)
    if not include_subhalos:
        M = max(Nc_int, 2000)
        Ns = np.arange(2, M + 1, dtype=np.float64)
        w = (Ns ** (-0.5)) * np.exp(-Ns / Nst)
        Z = float(np.sum(w)) + float(np.sqrt(np.pi * Nst) * erfc(np.sqrt((M + 0.5) / Nst)))
        p_iso = float(np.sum(w[1:Nc_int - 1])) / Z
        return float(max(0.0, 1.0 - p_iso))
    N_cut = int(min(200000, max(5000, 30.0 * Nst, 5 * Nc_int)))
    Ns = np.arange(2, N_cut + 1, dtype=np.float64)
    w = (Ns ** (-0.5)) * np.exp(-Ns / Nst)
    Z = float(np.sum(w))
    tail_int = float(np.sqrt(np.pi * Nst) * erfc(np.sqrt((N_cut + 0.5) / Nst))) if N_cut < 30.0 * Nst else 0.0
    Z_tot = Z + tail_int
    pN = w / Z_tot
    i1 = min(1 + (Nc_int - 2), len(pN))
    p_iso = float(np.sum(pN[1:i1]))
    num_sub = float(np.sum(w[1:i1]))
    cum_w = np.cumsum(w)
    p_sub = float(np.sum(pN[i1:] * (num_sub / cum_w[i1:])))
    if tail_int > 0.0:
        p_sub += (tail_int / Z_tot) * (num_sub / Z_tot)
    return float(max(0.0, 1.0 - p_iso - p_sub))


def S_L_exact_2404(z, t_sec, f_pbh, include_subhalos=False):
    """Smoothly Nc-interpolated evaluation of 2404.08416 Eqs. (52), (55)-(59).
    include_subhalos=False gives the isolated-halos-only (no-subhalo) curve of Fig. 6.
    """
    nc = _N_c_cont_2404(t_sec, f_pbh)
    if nc <= 2.0:
        return 1.0
    lo = int(np.floor(nc))
    hi = lo + 1
    frac = nc - lo
    s_lo = _S_L_exact_int_2404(z, f_pbh, lo, include_subhalos=include_subhalos)
    s_hi = _S_L_exact_int_2404(z, f_pbh, hi, include_subhalos=include_subhalos)
    return float((1.0 - frac) * s_lo + frac * s_hi)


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
    """First-principles exact prefactors for initial triplet (m_a, m_b, m_c) -> binding energy E'."""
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
        return (a ** (5 / 3)) * (b ** (5 / 3)) * (c_ ** (7 / 9)) * (((a + b) / 2) ** (4 / 9)) \
            * (((a + b + c_) / 3) ** (2 / 9)) * (avg_m ** (-43 / 9))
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


# ---------- Empirical P(j) CDF suffix-sum evaluator ----------
def _precompute_cdf_lookup(jq_mat, p_grid, p_lo_idx=3):
    """Precompute piecewise-linear CDF suffix integrals for O(1) vectorized I_j(jmin)."""
    jq = np.maximum.accumulate(np.clip(jq_mat, 1e-12, 1.0), axis=1)
    M, _ = jq.shape
    a = jq[:, p_lo_idx:-1]
    b = jq[:, p_lo_idx + 1:]
    dp = np.diff(p_grid[p_lo_idx:])[None, :]
    width = b - a
    wide = width > 1e-12 * b
    b_m19 = b ** (-19.0 / 9.0)
    a_m19 = a ** (-19.0 / 9.0)
    coef = np.where(wide, (dp / np.where(wide, width, 1.0)) * (9.0 / 19.0), 0.0)
    full_bin = np.where(wide, coef * (a_m19 - b_m19), dp * (b ** (-28.0 / 9.0)))
    B = a.shape[1]
    suffix_after = np.zeros((M, B), dtype=np.float64)
    if B > 1:
        suffix_after[:, :-1] = np.cumsum(full_bin[:, ::-1], axis=1)[:, -2::-1]
    total_above_lo = full_bin[:, 0] + suffix_after[:, 0]
    return {
        "knots": jq[:, p_lo_idx:],
        "j_lo": jq[:, p_lo_idx],
        "j_lo_m28": jq[:, p_lo_idx] ** (-28.0 / 9.0),
        "p_lo": float(p_grid[p_lo_idx]),
        "a": a, "b": b, "b_m19": b_m19, "coef": coef, "wide": wide, "dp": dp[0],
        "suffix_after": suffix_after,
        "total_above_lo": total_above_lo,
        "B": B,
    }


def _eval_Ij_empirical(jmin, lk, beta_tail):
    """Exact vectorized evaluation of I_j(jmin) = int_{jmin}^1 j^(-28/9) dF(j).
    Uses piecewise-linear empirical CDF above j_lo and power-law continuation
    F(j) = p_lo * (j / j_lo)^beta on (0, j_lo].
    """
    M, QE = jmin.shape
    B = lk["B"]
    knots = lk["knots"]
    idx = np.zeros((M, QE), dtype=np.int16)
    for kk in range(knots.shape[1]):
        idx += (jmin >= knots[:, kk:kk + 1])
    Ij = np.zeros((M, QE), dtype=np.float64)

    m_lo = (idx == 0) & (jmin > 0.0)
    if np.any(m_lo):
        rows, cols = np.where(m_lo)
        jl = lk["j_lo"][rows]
        jl_m28 = lk["j_lo_m28"][rows]
        jm = jmin[rows, cols]
        val = lk["total_above_lo"][rows].copy()
        if beta_tail is not None:
            b = beta_tail[rows] if np.ndim(beta_tail) == 1 else np.full(len(rows), float(beta_tail))
            denom = (28.0 / 9.0) - b
            ratio = jm / jl
            tail = np.where(
                np.abs(denom) > 1e-4,
                lk["p_lo"] * (b / denom) * jl_m28 * (ratio ** (b - 28.0 / 9.0) - 1.0),
                lk["p_lo"] * (28.0 / 9.0) * jl_m28 * (-np.log(ratio)),
            )
            val += tail
        Ij[rows, cols] = val

    m_mid = (idx >= 1) & (idx <= B)
    if np.any(m_mid):
        rows, cols = np.where(m_mid)
        k = idx[rows, cols] - 1
        jm = jmin[rows, cols]
        wide = lk["wide"][rows, k]
        partial = np.where(
            wide,
            lk["coef"][rows, k] * (jm ** (-19.0 / 9.0) - lk["b_m19"][rows, k]),
            lk["dp"][k] * (lk["b"][rows, k] ** (-28.0 / 9.0)),
        )
        Ij[rows, cols] = partial + lk["suffix_after"][rows, k]

    return Ij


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

        def make_grid(extract_fn, default=0.0):
            arr = np.full((len(self.qs), len(self.mus)), np.nan)
            pts, vals = [], []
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

        self.q_levels = np.array([0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95])
        self.lE_quants = [
            RegularGridInterpolator(
                (self.lqs, self.lmus),
                make_grid(lambda r, qi=idx: np.log10(max(1e-6, r["er_quantiles"][qi])) if r["er_quantiles"] else np.nan, 0.0),
                bounds_error=False, fill_value=None,
            )
            for idx in range(len(self.q_levels))
        ]
        self.q_weights = np.array([0.075, 0.10, 0.20, 0.25, 0.20, 0.10, 0.075])

        # Dense empirical angular-momentum CDF tables & local small-j tail exponent
        sample_row = rows[0]
        self.has_empirical_j = ("j_cdf_p" in sample_row and len(sample_row.get("j_cdf_vals", [])) > 0)
        if self.has_empirical_j:
            self.j_cdf_p = np.asarray(sample_row["j_cdf_p"], dtype=np.float64)
            n_jp = len(self.j_cdf_p)
            self.lj_cdf_pool = [
                RegularGridInterpolator(
                    (self.lqs, self.lmus),
                    make_grid(lambda r, ji=idx: np.log10(max(1e-12, r["j_cdf_vals"][ji])) if r.get("j_cdf_vals") else np.nan, -1.0),
                    bounds_error=False, fill_value=None,
                )
                for idx in range(n_jp)
            ]
            self.beta_low_pool = RegularGridInterpolator(
                (self.lqs, self.lmus),
                make_grid(lambda r: r.get("beta_low", 1.0), 1.0),
                bounds_error=False, fill_value=None,
            )
            self.lj_cdf_k = {}
            self.beta_low_k = {}
            self.lE19_k = {}
            for k in ("0", "1", "2"):
                self.lj_cdf_k[k] = [
                    RegularGridInterpolator(
                        (self.lqs, self.lmus),
                        make_grid(
                            lambda r, kk=k, ji=idx: np.log10(max(1e-12, (r["channels"].get(kk, {}).get("j_cdf_vals") or r["j_cdf_vals"])[ji])),
                            -1.0,
                        ),
                        bounds_error=False, fill_value=None,
                    )
                    for idx in range(n_jp)
                ]
                self.beta_low_k[k] = RegularGridInterpolator(
                    (self.lqs, self.lmus),
                    make_grid(lambda r, kk=k: r["channels"].get(kk, {}).get("beta_low", r.get("beta_low", 1.0)), 1.0),
                    bounds_error=False, fill_value=None,
                )
                self.lE19_k[k] = [
                    RegularGridInterpolator(
                        (self.lqs, self.lmus),
                        make_grid(
                            lambda r, kk=k, ei=idx: (
                                np.log10(max(1e-6, r["channels"].get(kk, {}).get("er_quantiles_19")[ei]))
                                if r["channels"].get(kk, {}).get("er_quantiles_19") else np.nan
                            ),
                            0.0,
                        ),
                        bounds_error=False, fill_value=None,
                    )
                    for idx in range(19)
                ]


def _precompute_triplet_cache(m_grid, w_trap, psi_grid, avg_m, kmodel: Suite1KernelModel,
                              g_q_fn=None, p_lo_idx=3, use_perch_E19=False):
    """Vectorized precomputation of all (i<=j, k) triplet kernel lookups and f_pbh/t-independent factors."""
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

    clamped_q = q > (10.0 ** kmodel.lqs[-1]) * (1.0 + 1e-12)
    clamped_mu_lo = mu3 < (10.0 ** kmodel.lmus[0]) * (1.0 - 1e-12)
    clamped_mu_hi = mu3 > (10.0 ** kmodel.lmus[-1]) * (1.0 + 1e-12)
    clamped_any = clamped_q | clamped_mu_lo | clamped_mu_hi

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
    r_quants = np.column_stack([10.0 ** fn(pts) for fn in kmodel.lE_quants])
    med_all = np.maximum(1e-6, r_quants[:, 3])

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

    qw_19 = np.full(19, 1.0 / 19.0)
    channels = []
    for ch, (i1, i2, pch) in enumerate(((jj, kk, p0), (ii, kk, p1), (ii, jj, p2))):
        ckey = str(ch)
        if use_perch_E19 and kmodel.has_empirical_j:
            rs_ch = np.column_stack([10.0 ** fn(pts) for fn in kmodel.lE19_k[ckey]])
            qw_ch = qw_19
        else:
            scale_ch = r_med_k[ch] / med_all
            rs_ch = r_quants * scale_ch[:, None]
            qw_ch = kmodel.q_weights
        if kmodel.has_empirical_j:
            jq_ch = np.column_stack([10.0 ** fn(pts) for fn in kmodel.lj_cdf_k[ckey]])
            lk_ch = _precompute_cdf_lookup(jq_ch, kmodel.j_cdf_p, p_lo_idx=p_lo_idx)
            beta_ch = np.clip(kmodel.beta_low_k[ckey](pts), 0.5, 2.5)
        else:
            lk_ch = None
            beta_ch = None
        channels.append((i1, i2, pch, g_k[ch], rs_ch, qw_ch, lk_ch, beta_ch))

    return {
        "n": n, "w_trap": w_trap, "w_trip": w_trip,
        "f_esc": f_esc, "f_tr": f_tr, "mu3": mu3,
        "ln_Emin0": ln_Emin0, "ln_dn_pref0": ln_dn_pref0,
        "j_tau12_0": j_tau12_0, "channels": channels,
        "q_weights": kmodel.q_weights,
        "E_ref0_mat": np.array([[E_ref_for_binary(m_grid[i], m_grid[j], t0) for j in range(n)] for i in range(n)]),
        "clamped_q": clamped_q, "clamped_mu_lo": clamped_mu_lo,
        "clamped_mu_hi": clamped_mu_hi, "clamped_any": clamped_any,
    }


def eval_RE3_from_cache(cache, t_sec, f_pbh, include_triples=False, use_quantile_E=True,
                        apply_ambient_floor=False, pj_mode="empirical", tail_mode="measured",
                        triplet_mask=None):
    n = cache["n"]
    w_trap = cache["w_trap"]
    R_mat = np.zeros((n, n))
    E_min = np.exp(cache["ln_Emin0"]) * (f_pbh ** (36.0 / 37.0))
    dn_pref = np.exp(cache["ln_dn_pref0"]) * (f_pbh ** 3)
    f_surv = (cache["f_esc"] + cache["f_tr"]) if include_triples else cache["f_esc"]
    base_w = cache["w_trip"] * f_surv * dn_pref / (4.0 * t_sec) * (Gpc ** 3) * yr

    if apply_ambient_floor:
        j_tau12 = cache["j_tau12_0"] * ((t_sec / t0) ** (3.0 / 37.0)) * (f_pbh ** (16.0 / 37.0))
        base_w = np.where(2.0 * cache["mu3"] >= j_tau12, base_w, 0.0)
    if triplet_mask is not None:
        if not np.any(triplet_mask):
            return R_mat
        base_w = np.where(triplet_mask, base_w, 0.0)

    E_ref_mat = cache["E_ref0_mat"] * ((t_sec / t0) ** (-0.25))
    dw_mat = np.outer(w_trap, w_trap)

    for i1, i2, pch, gam, rs_ch, qw, lk_ch, beta_ch in cache["channels"]:
        E_ref = E_ref_mat[i1, i2]
        x_lim = E_min / E_ref
        if pj_mode == "empirical" and lk_ch is not None:
            rx = rs_ch * x_lim[:, None]
            valid = (rx > 0.0) & (rx < 1.0)
            jmin = np.where(valid, rx ** (4.0 / 7.0), 2.0)
            if tail_mode == "measured":
                bt = beta_ch
            elif tail_mode == "flat":
                bt = 1.0
            elif tail_mode == "thermal":
                bt = 2.0
            elif tail_mode == "none":
                bt = None
            else:
                raise ValueError(tail_mode)
            Ij = _eval_Ij_empirical(jmin, lk_ch, bt)
            term = np.where(valid, (rs_ch ** (16.0 / 9.0)) * Ij, 0.0)
            contrib = term @ qw
        elif use_quantile_E:
            rx = rs_ch * x_lim[:, None]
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


def eval_RE3_total_from_cache(cache, t_sec, f_pbh, include_triples=False, apply_ambient_floor=False,
                              pj_mode="empirical", tail_mode="measured", triplet_mask=None):
    """Fast scalar total rate without 2D scatter-add (identical to integrate_R_mat(eval_RE3_from_cache))."""
    E_min = np.exp(cache["ln_Emin0"]) * (f_pbh ** (36.0 / 37.0))
    dn_pref = np.exp(cache["ln_dn_pref0"]) * (f_pbh ** 3)
    f_surv = (cache["f_esc"] + cache["f_tr"]) if include_triples else cache["f_esc"]
    base_w = cache["w_trip"] * f_surv * dn_pref / (4.0 * t_sec) * (Gpc ** 3) * yr
    if apply_ambient_floor:
        j_tau12 = cache["j_tau12_0"] * ((t_sec / t0) ** (3.0 / 37.0)) * (f_pbh ** (16.0 / 37.0))
        base_w = np.where(2.0 * cache["mu3"] >= j_tau12, base_w, 0.0)
    if triplet_mask is not None:
        if not np.any(triplet_mask):
            return 0.0
        base_w = np.where(triplet_mask, base_w, 0.0)
    E_ref_mat = cache["E_ref0_mat"] * ((t_sec / t0) ** (-0.25))
    total = 0.0
    for i1, i2, pch, gam, rs_ch, qw, lk_ch, beta_ch in cache["channels"]:
        E_ref = E_ref_mat[i1, i2]
        rx = rs_ch * (E_min / E_ref)[:, None]
        valid = (rx > 0.0) & (rx < 1.0)
        if pj_mode == "empirical" and lk_ch is not None:
            jmin = np.where(valid, rx ** (4.0 / 7.0), 2.0)
            bt = beta_ch if tail_mode == "measured" else (1.0 if tail_mode == "flat" else (2.0 if tail_mode == "thermal" else None))
            Ij = _eval_Ij_empirical(jmin, lk_ch, bt)
        else:
            rx_s = np.where(valid, rx, 0.5)
            jmin = rx_s ** (4.0 / 7.0)
            denom = (28.0 / 9.0) - gam[:, None]
            Ij = (gam[:, None] / denom) * (jmin ** (-denom) - 1.0)
        contrib = np.where(valid, (rs_ch ** (16.0 / 9.0)) * Ij, 0.0) @ qw
        total += float(np.sum(base_w * pch * (E_ref ** (-16.0 / 9.0)) * contrib))
    return total


def compute_calibrated_RE3_matrix(m_grid, w_trap, psi_grid, avg_m, t_sec, f_pbh,
                                  kmodel: Suite1KernelModel,
                                  include_triples=False,
                                  use_quantile_E=True,
                                  apply_ambient_floor=False,
                                  g_q_fn=None,
                                  pj_mode="empirical",
                                  tail_mode="measured"):
    cache = _precompute_triplet_cache(m_grid, w_trap, psi_grid, avg_m, kmodel, g_q_fn=g_q_fn)
    return eval_RE3_from_cache(cache, t_sec, f_pbh, include_triples, use_quantile_E,
                               apply_ambient_floor, pj_mode=pj_mode, tail_mode=tail_mode)


def integrate_R_mat(R_mat, w_trap):
    return float(np.sum(R_mat * np.outer(w_trap, w_trap)))


def solve_f_crit(eval_r3_fn, eval_r2_fn, f_min=1e-4, f_max=1.0, n_bracket=25):
    """Solve R_E3(f_PBH) = R_E2(f_PBH) directly using bracketing + scipy.optimize.brentq."""
    def log_ratio(lf):
        fp = 10.0 ** lf
        r3 = eval_r3_fn(fp)
        r2 = eval_r2_fn(fp)
        if r3 <= 0.0:
            return -100.0
        if r2 <= 0.0:
            return 100.0
        return float(np.log(r3 / r2))

    lfs = np.linspace(np.log10(f_min), np.log10(f_max), n_bracket)
    vals = [log_ratio(lf) for lf in lfs]
    if all(v > 0.0 for v in vals):
        return float(f_min), "<1e-4", np.nan
    if all(v < 0.0 for v in vals):
        return np.nan, ">1.0", np.nan
    # Take the crossing where R_E3 rises above R_E2 (or first sign change if unique)
    roots = []
    for i in range(len(lfs) - 1):
        if vals[i] == 0.0:
            roots.append(10.0 ** lfs[i])
        elif vals[i] * vals[i + 1] < 0.0:
            lf_root = brentq(log_ratio, lfs[i], lfs[i + 1], xtol=1e-8, rtol=1e-8)
            roots.append(float(10.0 ** lf_root))
    if not roots:
        return np.nan, ">1.0", np.nan
    fc = roots[-1]  # main high-f crossover if low-f upturn ever crossed
    rat = eval_r3_fn(fc) / eval_r2_fn(fc)
    return fc, "crossed", float(rat)


def run_benchmark_2404(out_dir, km_hier=None):
    """Verify exact reproduction of 2404.08416 Eqs. (81), (84), and clamped-triplet fractions."""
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

    clamped_audit = {}
    if km_hier is not None:
        for label, kind, sig, gpl, fp in [
            ("ln_sig0.6_f0.1", "lognormal", 0.6, 0.0, 0.1),
            ("ln_sig1.5_f0.1", "lognormal", 1.5, 0.0, 0.1),
            ("ln_sig2.0_f0.1", "lognormal", 2.0, 0.0, 0.1),
            ("ln_sig2.0_f0.0123", "lognormal", 2.0, 0.0, 0.0123),
            ("ln_sig2.0_f0.1977", "lognormal", 2.0, 0.0, 0.1977),
            ("pl_m0.5_f0.1", "powerlaw", 0.0, -0.5, 0.1),
        ]:
            mg, wt, psi, avm, _ = build_mass_grid(kind, m_c=10.0, sigma=sig, gamma_pl=gpl, q_max=1e3, n_pts=28)
            cache = _precompute_triplet_cache(mg, wt, psi, avm, km_hier)
            r_tot_emp = eval_RE3_total_from_cache(cache, t0, fp, pj_mode="empirical", tail_mode="measured")
            r_tot_pl = eval_RE3_total_from_cache(cache, t0, fp, pj_mode="powerlaw")
            clamped_audit[label] = {
                "empirical_clamped_any": eval_RE3_total_from_cache(cache, t0, fp, pj_mode="empirical", tail_mode="measured", triplet_mask=cache["clamped_any"]) / r_tot_emp,
                "empirical_clamped_q": eval_RE3_total_from_cache(cache, t0, fp, pj_mode="empirical", tail_mode="measured", triplet_mask=cache["clamped_q"]) / r_tot_emp,
                "empirical_clamped_mu_lo": eval_RE3_total_from_cache(cache, t0, fp, pj_mode="empirical", tail_mode="measured", triplet_mask=cache["clamped_mu_lo"]) / r_tot_emp,
                "empirical_clamped_mu_hi": eval_RE3_total_from_cache(cache, t0, fp, pj_mode="empirical", tail_mode="measured", triplet_mask=cache["clamped_mu_hi"]) / r_tot_emp,
                "powerlaw_clamped_any": eval_RE3_total_from_cache(cache, t0, fp, pj_mode="powerlaw", triplet_mask=cache["clamped_any"]) / r_tot_pl,
            }

    sl_bench = []
    ts0 = cosmic_time_s(0.0)
    for fp in [0.005, 0.01, 0.01235, 0.02, 0.04329, 0.07996, 0.1, 0.11236, 0.1977, 0.3, 1.0]:
        sl_bench.append({
            "f_pbh": fp,
            "S_L_eq60": S_L_hutsi(ts0, fp),
            "S_L_exact_full": S_L_exact_2404(0.0, ts0, fp, include_subhalos=True),
            "S_L_exact_nosub": S_L_exact_2404(0.0, ts0, fp, include_subhalos=False),
            "N_c": _N_c_cont_2404(ts0, fp),
        })

    bench = {
        "constants": {"C_RA": C_RA, "C_X4": C_X4, "C_J": C_J, "SIGMA_M": SIGMA_M, "t_eq_RD_kyr": t_eq_RD / kyr},
        "mono_f1_m1_Emin_over_Eref": E_min / E_ref,
        "mono_f1_m1_jmin": jmin,
        "mono_comparison": mono,
        "K_alpha_audit": rows_K,
        "clamped_fractions_z0": clamped_audit,
        "SL_benchmark_z0": sl_bench,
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


def _eval_R2_total(m_grid, w_trap, psi_grid, avg_m, m2r, t_sec, f_pbh, include_SL=True, g_q_mat=None, SL_override=None):
    M = m_grid[:, None] + m_grid[None, :]
    eta = (m_grid[:, None] * m_grid[None, :]) / (M * M)
    R0 = 1.6e6 * (f_pbh ** (53.0 / 37.0)) * ((t_sec / t0) ** (-34.0 / 37.0)) \
        * (M ** (-32.0 / 37.0)) * (eta ** (-34.0 / 37.0)) * np.outer(psi_grid, psi_grid)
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
    if SL_override is not None:
        sl = float(SL_override)
    else:
        sl = S_L_hutsi(t_sec, f_pbh) if include_SL else 1.0
    return float(np.sum(R0 * se * sl * np.outer(w_trap, w_trap)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", required=True)
    ap.add_argument("--sl-diag-only", action="store_true",
                    help="Recompute sl_sensitivity.json only from stored kernels, crossover_summary.csv, and diff_rates_m1_m2.npz")
    args = ap.parse_args()
    out_dir = args.data_dir

    s1_json = os.path.join(out_dir, "kernels_suite1.json")
    s2_json = os.path.join(out_dir, "kernels_suite2.json")
    km_hier = Suite1KernelModel(s1_json, yt_bin="hier_1.5_4.0")
    if args.sl_diag_only:
        cross_rows = []
        with open(os.path.join(out_dir, "crossover_summary.csv")) as f:
            for r in csv.DictReader(f):
                cross_rows.append({
                    "sigma": float(r["sigma"]), "z": float(r["z"]), "model": r["model"],
                    "f_crit": float(r["f_crit"]), "S_L_at_root": float(r["S_L_at_root"]),
                })
        diff_pack = dict(np.load(os.path.join(out_dir, "diff_rates_m1_m2.npz")))
        run_sl_diagnostics(out_dir, km_hier, cross_rows, diff_pack, n_m=28)
        print("Saved sl_sensitivity.json (--sl-diag-only).")
        return
    km_all = Suite1KernelModel(s1_json, yt_bin="all_1.0_4.0")

    run_benchmark_2404(out_dir, km_hier=km_hier)
    run_halo_threshold_table(s2_json, out_dir)

    # 1. Stage-2 quadrature convergence check (N_m = 16, 24, 28, 36, 48)
    conv_rows = []
    for kind, sig in [("lognormal", 0.6), ("lognormal", 1.5), ("powerlaw", 0.0)]:
        for n_pts in [16, 24, 28, 36, 48]:
            mg, wt, psi, avm, m2r = build_mass_grid(kind, m_c=10.0, sigma=sig, gamma_pl=-0.5, q_max=1e3, n_pts=n_pts)
            cache = _precompute_triplet_cache(mg, wt, psi, avm, km_hier)
            R3 = eval_RE3_total_from_cache(cache, t0, 0.1, pj_mode="empirical", tail_mode="measured")
            R3_pl = eval_RE3_total_from_cache(cache, t0, 0.1, pj_mode="powerlaw")
            R2 = _eval_R2_total(mg, wt, psi, avm, m2r, t0, 0.1, True)
            conv_rows.append({
                "kind": kind, "sigma": sig, "n_pts": n_pts,
                "R_E3_cal": R3, "R_E3_pl": R3_pl, "R_E2": R2, "ratio_E3_E2": R3 / R2,
            })
    with open(os.path.join(out_dir, "convergence_stage2.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(conv_rows[0].keys()))
        w.writeheader(); w.writerows(conv_rows)
    print("Stage-2 quadrature convergence done.", flush=True)

    # 2. Lognormal grid: finer 19-point f_grid (containing all 7 original points) x 8 redshifts
    f_grid = [1e-4, 3e-4, 1e-3, 2e-3, 4e-3, 6e-3, 8e-3, 1e-2, 0.015, 0.02, 0.03, 0.05, 0.075, 0.1, 0.15, 0.2, 0.3, 0.5, 1.0]
    z_grid = [0.0, 0.5, 1.0, 2.0, 5.0, 10.0, 30.0, 100.0]
    t_grid = [cosmic_time_s(z) for z in z_grid]
    n_m = 28

    ln_rows = []
    cross_rows = []
    for sig in [0.05, 0.3, 0.6, 1.0, 1.5, 2.0]:
        mg, wt, psi, avm, m2r = build_mass_grid("lognormal", m_c=10.0, sigma=sig, n_pts=n_m)
        dw_mat = np.outer(wt, wt)
        cache_hier = _precompute_triplet_cache(mg, wt, psi, avm, km_hier, p_lo_idx=3)
        cache_p02 = _precompute_triplet_cache(mg, wt, psi, avm, km_hier, p_lo_idx=1)
        cache_p10 = _precompute_triplet_cache(mg, wt, psi, avm, km_hier, p_lo_idx=5)
        cache_e19 = _precompute_triplet_cache(mg, wt, psi, avm, km_hier, p_lo_idx=3, use_perch_E19=True)
        cache_all = _precompute_triplet_cache(mg, wt, psi, avm, km_all, p_lo_idx=3)
        r2404_0 = float(np.sum(_precompute_2404_Fbar_and_base(mg, wt, psi, avm, gam=1.0, K_val=4.0, lam=2.0, include_missing_mass_factor=False) * dw_mat))
        r2404_mf0 = float(np.sum(_precompute_2404_Fbar_and_base(mg, wt, psi, avm, gam=1.0, K_val=4.0, lam=2.0, include_missing_mass_factor=True) * dw_mat))

        for fp in f_grid:
            for z, ts in zip(z_grid, t_grid):
                R3_cal = eval_RE3_total_from_cache(cache_hier, ts, fp, pj_mode="empirical", tail_mode="measured")
                R3_flat = eval_RE3_total_from_cache(cache_hier, ts, fp, pj_mode="empirical", tail_mode="flat")
                R3_therm = eval_RE3_total_from_cache(cache_hier, ts, fp, pj_mode="empirical", tail_mode="thermal")
                R3_pl = eval_RE3_total_from_cache(cache_hier, ts, fp, pj_mode="powerlaw")
                R3_tri = eval_RE3_total_from_cache(cache_hier, ts, fp, include_triples=True, pj_mode="empirical", tail_mode="measured")
                R3_all = eval_RE3_total_from_cache(cache_all, ts, fp, pj_mode="empirical", tail_mode="measured")
                R3_amb = eval_RE3_total_from_cache(cache_hier, ts, fp, apply_ambient_floor=True, pj_mode="empirical", tail_mode="measured")
                scale_2404 = (fp ** (144.0 / 259.0 + 47.0 / 37.0)) * ((ts / t0) ** (1.0 / 7.0 - 1.0))
                R3_2404_g1 = r2404_0 * scale_2404
                R3_2404_mf = r2404_mf0 * scale_2404
                R2 = _eval_R2_total(mg, wt, psi, avm, m2r, ts, fp, True)
                R2_noSL = _eval_R2_total(mg, wt, psi, avm, m2r, ts, fp, False)
                sl_eq60 = S_L_hutsi(ts, fp)
                sl_nosub = S_L_exact_2404(z, ts, fp, include_subhalos=False)
                R2_noSub = R2_noSL * sl_nosub
                ln_rows.append({
                    "m_c": 10.0, "sigma": sig, "avg_m": avm, "f_pbh": fp, "z": z, "t_over_t0": ts / t0,
                    "R_E3_cal": R3_cal, "R_E3_cal_flat": R3_flat, "R_E3_cal_thermal": R3_therm,
                    "R_E3_cal_pl": R3_pl,
                    "R_E3_cal_incl_triples": R3_tri, "R_E3_all_yt1_4": R3_all,
                    "R_E3_ambient_floor": R3_amb,
                    "R_E3_2404_g1": R3_2404_g1, "R_E3_2404_g1_with_mf": R3_2404_mf,
                    "R_E2": R2, "R_E2_noSL": R2_noSL,
                    "ratio_E3cal_E2": R3_cal / R2 if R2 > 0 else np.nan,
                    "ratio_E3pl_E2": R3_pl / R2 if R2 > 0 else np.nan,
                    "ratio_E3cal_2404": R3_cal / R3_2404_g1 if R3_2404_g1 > 0 else np.nan,
                    "ratio_E3amb_E2": R3_amb / R2 if R2 > 0 else np.nan,
                    "S_L_eq60": sl_eq60, "S_L_nosub": sl_nosub, "R_E2_noSub": R2_noSub,
                    "ratio_E3cal_E2_noSL": R3_cal / R2_noSL if R2_noSL > 0 else np.nan,
                    "ratio_E3cal_E2_noSub": R3_cal / R2_noSub if R2_noSub > 0 else np.nan,
                })

        # Exact brentq crossover solves for z in [0, 1, 10, 100]
        m_strong = cache_hier["mu3"] >= 0.1
        m_weak = ~m_strong
        for z in [0.0, 1.0, 10.0, 100.0]:
            ts = cosmic_time_s(z)
            r2_fn = lambda fp, ts=ts: _eval_R2_total(mg, wt, psi, avm, m2r, ts, fp, True)
            r2_no_fn = lambda fp, ts=ts: _eval_R2_total(mg, wt, psi, avm, m2r, ts, fp, False)
            r2_ns_fn = lambda fp, ts=ts, z=z: _eval_R2_total(mg, wt, psi, avm, m2r, ts, fp, False) * S_L_exact_2404(z, ts, fp, include_subhalos=False)
            r2_2x_fn = lambda fp, ts=ts: _eval_R2_total(mg, wt, psi, avm, m2r, ts, fp, False) * min(1.0, 2.0 * S_L_hutsi(ts, fp))
            r2_05_fn = lambda fp, ts=ts: _eval_R2_total(mg, wt, psi, avm, m2r, ts, fp, False) * (0.5 * S_L_hutsi(ts, fp))

            _r3_emp_memo = {}
            def r3_emp_fn(fp, ts=ts, _m=_r3_emp_memo):
                if fp not in _m:
                    _m[fp] = eval_RE3_total_from_cache(cache_hier, ts, fp, pj_mode="empirical", tail_mode="measured")
                return _m[fp]
            fc_emp, st_emp, chk_emp = solve_f_crit(r3_emp_fn, r2_fn)
            fc_flat, _, _ = solve_f_crit(lambda fp, ts=ts: eval_RE3_total_from_cache(cache_hier, ts, fp, pj_mode="empirical", tail_mode="flat"), r2_fn)
            fc_therm, _, _ = solve_f_crit(lambda fp, ts=ts: eval_RE3_total_from_cache(cache_hier, ts, fp, pj_mode="empirical", tail_mode="thermal"), r2_fn)
            fc_p02, _, _ = solve_f_crit(lambda fp, ts=ts: eval_RE3_total_from_cache(cache_p02, ts, fp, pj_mode="empirical", tail_mode="measured"), r2_fn)
            fc_p10, _, _ = solve_f_crit(lambda fp, ts=ts: eval_RE3_total_from_cache(cache_p10, ts, fp, pj_mode="empirical", tail_mode="measured"), r2_fn)
            fc_e19, _, _ = solve_f_crit(lambda fp, ts=ts: eval_RE3_total_from_cache(cache_e19, ts, fp, pj_mode="empirical", tail_mode="measured"), r2_fn)
            tail_vals = [v for v in [fc_emp, fc_flat, fc_therm, fc_p02, fc_p10, fc_e19] if np.isfinite(v)]
            t_lo = float(min(tail_vals)) if tail_vals else np.nan
            t_hi = float(max(tail_vals)) if tail_vals else np.nan
            cross_rows.append({
                "sigma": sig, "z": z, "model": "cal", "f_crit": fc_emp, "status": st_emp,
                "f_crit_flat": fc_flat, "f_crit_thermal": fc_therm,
                "f_crit_p02": fc_p02, "f_crit_p10": fc_p10, "f_crit_e19": fc_e19,
                "f_crit_sys_lo": t_lo, "f_crit_sys_hi": t_hi, "ratio_at_root": chk_emp,
                "S_L_at_root": S_L_hutsi(ts, fc_emp) if np.isfinite(fc_emp) else np.nan,
                "ratio_at_f1": r3_emp_fn(1.0) / r2_fn(1.0),
            })

            def _add_cross(model_name, r3_f, r2_f, sl_eval_fn, n_br=25):
                fc_v, st_v, chk_v = solve_f_crit(r3_f, r2_f, n_bracket=n_br)
                cross_rows.append({
                    "sigma": sig, "z": z, "model": model_name, "f_crit": fc_v, "status": st_v,
                    "f_crit_flat": np.nan, "f_crit_thermal": np.nan, "f_crit_p02": np.nan,
                    "f_crit_p10": np.nan, "f_crit_e19": np.nan, "f_crit_sys_lo": np.nan,
                    "f_crit_sys_hi": np.nan, "ratio_at_root": chk_v,
                    "S_L_at_root": sl_eval_fn(fc_v) if np.isfinite(fc_v) else np.nan,
                    "ratio_at_f1": r3_f(1.0) / r2_f(1.0),
                })

            _add_cross("cal_pl", lambda fp, ts=ts: eval_RE3_total_from_cache(cache_hier, ts, fp, pj_mode="powerlaw"), r2_fn, lambda fp, ts=ts: S_L_hutsi(ts, fp))
            _add_cross("amb", lambda fp, ts=ts: eval_RE3_total_from_cache(cache_hier, ts, fp, apply_ambient_floor=True, pj_mode="empirical", tail_mode="measured"), r2_fn, lambda fp, ts=ts: S_L_hutsi(ts, fp))
            _add_cross("incl_triples", lambda fp, ts=ts: eval_RE3_total_from_cache(cache_hier, ts, fp, include_triples=True, pj_mode="empirical", tail_mode="measured"), r2_fn, lambda fp, ts=ts: S_L_hutsi(ts, fp))
            _add_cross(
                "2404",
                lambda fp, ts=ts, r0=r2404_0: r0 * (fp ** (144.0 / 259.0 + 47.0 / 37.0)) * ((ts / t0) ** (1.0 / 7.0 - 1.0)),
                r2_fn,
                lambda fp, ts=ts: S_L_hutsi(ts, fp),
            )
            # S_L sensitivity models
            _add_cross("cal_noSL", r3_emp_fn, r2_no_fn, lambda fp: 1.0, n_br=13)
            _add_cross("cal_noSub", r3_emp_fn, r2_ns_fn, lambda fp, ts=ts, z=z: S_L_exact_2404(z, ts, fp, include_subhalos=False), n_br=13)
            _add_cross("cal_2xSL", r3_emp_fn, r2_2x_fn, lambda fp, ts=ts: min(1.0, 2.0 * S_L_hutsi(ts, fp)), n_br=13)
            _add_cross("cal_05xSL", r3_emp_fn, r2_05_fn, lambda fp, ts=ts: 0.5 * S_L_hutsi(ts, fp), n_br=13)
            has_weak = bool(np.any(m_weak))
            def r3_part_fn(fp, ts=ts, ms=m_strong, mw=m_weak, hw=has_weak):
                if not hw:
                    return r3_emp_fn(fp)
                return (
                    eval_RE3_total_from_cache(cache_hier, ts, fp, pj_mode="empirical", tail_mode="measured", triplet_mask=ms)
                    + S_L_hutsi(ts, fp) * eval_RE3_total_from_cache(cache_hier, ts, fp, pj_mode="empirical", tail_mode="measured", triplet_mask=mw)
                )
            _add_cross("cal_partialSL_weak", r3_part_fn, r2_fn, lambda fp, ts=ts: S_L_hutsi(ts, fp), n_br=13)
            # Maximal strong-encounter core-collapse thermalization of (1 - S_L) halo-processed R_E3 fraction
            def r3_halo_therm_fn(fp, ts=ts):
                sl = S_L_hutsi(ts, fp)
                return sl * r3_emp_fn(fp) + (1.0 - sl) * _eval_RE3_global_thermal(cache_hier, ts, fp, harden_boost=1.164)
            _add_cross("cal_halo_therm", r3_halo_therm_fn, r2_fn, lambda fp, ts=ts: S_L_hutsi(ts, fp), n_br=13)
        print(f"Finished lognormal sigma={sig}", flush=True)

    with open(os.path.join(out_dir, "rates_lognormal.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(ln_rows[0].keys()))
        w.writeheader(); w.writerows(ln_rows)
    with open(os.path.join(out_dir, "crossover_summary.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(cross_rows[0].keys()))
        w.writeheader(); w.writerows(cross_rows)
    print(f"Wrote {len(ln_rows)} lognormal rate rows and {len(cross_rows)} crossover rows.", flush=True)

    # 3. Power-law grid (gamma_PL = -0.5, +0.5, q_max = 1e3; Poisson vs Dizon 2025 G(q) ~ q^(-6/5))
    def dizon_gq(q):
        return float(max(1e-6, q) ** (-1.2))
    f_grid_pl = [1e-4, 1e-3, 1e-2, 0.03, 0.1, 0.3, 1.0]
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
            for fp in f_grid_pl:
                for z, ts in [(0.0, t_grid[0]), (1.0, t_grid[2]), (10.0, t_grid[5])]:
                    R3_cal = eval_RE3_total_from_cache(cache_pl, ts, fp, pj_mode="empirical", tail_mode="measured")
                    R3_flat = eval_RE3_total_from_cache(cache_pl, ts, fp, pj_mode="empirical", tail_mode="flat")
                    R3_therm = eval_RE3_total_from_cache(cache_pl, ts, fp, pj_mode="empirical", tail_mode="thermal")
                    R3_pl = eval_RE3_total_from_cache(cache_pl, ts, fp, pj_mode="powerlaw")
                    R3_amb = eval_RE3_total_from_cache(cache_pl, ts, fp, apply_ambient_floor=True, pj_mode="empirical", tail_mode="measured")
                    R3_2404 = r2404_0 * (fp ** (144.0 / 259.0 + 47.0 / 37.0)) * ((ts / t0) ** (1.0 / 7.0 - 1.0))
                    R2 = _eval_R2_total(mg, wt, psi, avm, m2r, ts, fp, True, g_q_mat=(gq_mat if use_dizon else None))
                    R2_noSL = _eval_R2_total(mg, wt, psi, avm, m2r, ts, fp, False, g_q_mat=(gq_mat if use_dizon else None))
                    sl_eq60 = S_L_hutsi(ts, fp)
                    pl_rows.append({
                        "gamma_pl": gpl, "dizon_gq": int(use_dizon), "q_max": 1e3, "avg_m": avm,
                        "f_pbh": fp, "z": z, "R_E3_cal": R3_cal, "R_E3_cal_flat": R3_flat,
                        "R_E3_cal_thermal": R3_therm, "R_E3_cal_pl": R3_pl, "R_E3_amb": R3_amb,
                        "R_E3_2404_g1": R3_2404, "R_E2": R2,
                        "ratio_E3cal_E2": R3_cal / R2 if R2 > 0 else np.nan,
                        "ratio_E3pl_E2": R3_pl / R2 if R2 > 0 else np.nan,
                        "ratio_E3cal_2404": R3_cal / R3_2404 if R3_2404 > 0 else np.nan,
                        "S_L_eq60": sl_eq60, "R_E2_noSL": R2_noSL,
                        "ratio_E3cal_E2_noSL": R3_cal / R2_noSL if R2_noSL > 0 else np.nan,
                    })
    with open(os.path.join(out_dir, "rates_powerlaw.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(pl_rows[0].keys()))
        w.writeheader(); w.writerows(pl_rows)
    print(f"Wrote {len(pl_rows)} power-law rate rows.", flush=True)

    # 4. Save 2D differential rate matrices at z=0 for lognormal sigma=0.6, 1.5 and powerlaw gamma_pl=-0.5
    diff_pack = {}
    for tag, kind, sig, gpl in [("ln06", "lognormal", 0.6, 0.0), ("ln15", "lognormal", 1.5, 0.0), ("plm05", "powerlaw", 0.0, -0.5)]:
        mg, wt, psi, avm, m2r = build_mass_grid(kind, m_c=10.0, sigma=sig, gamma_pl=gpl, q_max=1e3, n_pts=n_m)
        cache_d = _precompute_triplet_cache(mg, wt, psi, avm, km_hier)
        diff_pack[f"{tag}_m"] = mg
        diff_pack[f"{tag}_w"] = wt
        for fp in [0.01, 0.1, 1.0]:
            R3m = eval_RE3_from_cache(cache_d, t0, fp, pj_mode="empirical", tail_mode="measured")
            R3plm = eval_RE3_from_cache(cache_d, t0, fp, pj_mode="powerlaw")
            R2m = np.array([[d2R_E2_dlnm(mg[i], mg[j], t0, fp, avm, m2r, psi[i], psi[j], True) for j in range(n_m)] for i in range(n_m)])
            R2m_noSL = np.array([[d2R_E2_dlnm(mg[i], mg[j], t0, fp, avm, m2r, psi[i], psi[j], False) for j in range(n_m)] for i in range(n_m)])
            R2404m = np.array([[rate_E3_2404_analytic(mg[i], mg[j], t0, fp, avm, psi[i], psi[j], mg, wt, psi, gam=1.0, K_val=4.0, lam=2.0) for j in range(n_m)] for i in range(n_m)])
            fkey = str(fp).replace(".", "p")
            diff_pack[f"{tag}_f{fkey}_R3cal"] = R3m
            diff_pack[f"{tag}_f{fkey}_R3pl"] = R3plm
            diff_pack[f"{tag}_f{fkey}_R2"] = R2m
            diff_pack[f"{tag}_f{fkey}_R2_noSL"] = R2m_noSL
            diff_pack[f"{tag}_f{fkey}_R2404"] = R2404m
    np.savez_compressed(os.path.join(out_dir, "diff_rates_m1_m2.npz"), **diff_pack)
    run_sl_diagnostics(out_dir, km_hier, cross_rows, diff_pack, n_m=n_m)
    print("Saved diff_rates_m1_m2.npz, crossover_summary.csv, and sl_sensitivity.json.")


def _eval_RE3_global_thermal(cache, t_sec, f_pbh, harden_boost=1.0):
    """Total R_E3 assuming global thermal angular-momentum distribution F(j) = j^2
    (reached after strong 3D resonant binary-single halo scattering) with optional
    energy hardening boost (median 1.164x per equal-mass encounter at v_inf=0.1)."""
    E_min = np.exp(cache["ln_Emin0"]) * (f_pbh ** (36.0 / 37.0))
    dn_pref = np.exp(cache["ln_dn_pref0"]) * (f_pbh ** 3)
    base_w = cache["w_trip"] * cache["f_esc"] * dn_pref / (4.0 * t_sec) * (Gpc ** 3) * yr
    E_ref_mat = cache["E_ref0_mat"] * ((t_sec / t0) ** (-0.25))
    total = 0.0
    denom = (28.0 / 9.0) - 2.0
    for i1, i2, pch, _, rs_ch, qw, _, _ in cache["channels"]:
        E_ref = E_ref_mat[i1, i2]
        rs = rs_ch * harden_boost
        rx = rs * (E_min / E_ref)[:, None]
        valid = (rx > 0.0) & (rx < 1.0)
        rx_s = np.where(valid, rx, 0.5)
        jmin = rx_s ** (4.0 / 7.0)
        Ij = (2.0 / denom) * (jmin ** (-denom) - 1.0)
        contrib = np.where(valid, (rs ** (16.0 / 9.0)) * Ij, 0.0) @ qw
        total += float(np.sum(base_w * pch * (E_ref ** (-16.0 / 9.0)) * contrib))
    return total


def _eval_RE3_j_above(cache, t_sec, f_pbh, j_cut):
    """Total R_E3_cal restricted to final angular momentum j >= j_cut."""
    E_min = np.exp(cache["ln_Emin0"]) * (f_pbh ** (36.0 / 37.0))
    dn_pref = np.exp(cache["ln_dn_pref0"]) * (f_pbh ** 3)
    base_w = cache["w_trip"] * cache["f_esc"] * dn_pref / (4.0 * t_sec) * (Gpc ** 3) * yr
    E_ref_mat = cache["E_ref0_mat"] * ((t_sec / t0) ** (-0.25))
    total = 0.0
    for i1, i2, pch, _, rs_ch, qw, lk_ch, beta_ch in cache["channels"]:
        E_ref = E_ref_mat[i1, i2]
        rx = rs_ch * (E_min / E_ref)[:, None]
        valid = (rx > 0.0) & (rx < 1.0)
        jmin = np.where(valid, rx ** (4.0 / 7.0), 2.0)
        jmin_eff = np.maximum(jmin, j_cut)
        Ij = _eval_Ij_empirical(jmin_eff, lk_ch, beta_ch)
        contrib = np.where(valid & (jmin_eff < 1.0), (rs_ch ** (16.0 / 9.0)) * Ij, 0.0) @ qw
        total += float(np.sum(base_w * pch * (E_ref ** (-16.0 / 9.0)) * contrib))
    return total


def run_sl_diagnostics(out_dir, km_hier, cross_rows, diff_pack, n_m=28):
    """Compute reproducible diagnostics for asymmetric S_L treatment and sensitivity."""
    ts0 = cosmic_time_s(0.0)
    # 1. Weakly-perturbed (mu3 < 0.1, mu3 < 0.03) and small-j fractions at baseline z=0 roots
    weak_fracs = []
    for r in cross_rows:
        if r["z"] == 0.0 and r["model"] == "cal" and np.isfinite(r["f_crit"]):
            sig = r["sigma"]
            fc = r["f_crit"]
            mg, wt, psi, avm, _ = build_mass_grid("lognormal", m_c=10.0, sigma=sig, n_pts=n_m)
            c = _precompute_triplet_cache(mg, wt, psi, avm, km_hier)
            rtot = eval_RE3_total_from_cache(c, ts0, fc)
            weak_fracs.append({
                "sigma": sig, "f_crit": fc, "S_L_at_root": r["S_L_at_root"],
                "frac_mu3_lt_0p1": eval_RE3_total_from_cache(c, ts0, fc, triplet_mask=(c["mu3"] < 0.1)) / rtot,
                "frac_mu3_lt_0p03": eval_RE3_total_from_cache(c, ts0, fc, triplet_mask=(c["mu3"] < 0.03)) / rtot,
                "frac_j_lt_0p02": 1.0 - _eval_RE3_j_above(c, ts0, fc, 0.02) / rtot,
                "frac_j_lt_0p05": 1.0 - _eval_RE3_j_above(c, ts0, fc, 0.05) / rtot,
                "frac_j_lt_0p10": 1.0 - _eval_RE3_j_above(c, ts0, fc, 0.10) / rtot,
            })

    # 2. Hardness comparison at m1=m2=10 Msun, z=0 (2404.08416 Eqs. 39, 53, 54, 71)
    m_ms = 10.0
    M_ms = 20.0
    mu_kg = 0.5 * m_ms * Msun
    E_ref = E_ref_for_binary(m_ms, m_ms, ts0)
    hardness = []
    for fp in [0.01, 0.05, 0.1, 0.112356, 1.0]:
        sv_kms = 1.8 * (fp ** (2.0 / 7.0)) * (m_ms ** (1.0 / 3.0))
        E_min, _ = triplet_Emin_and_dni_prefactor(m_ms, m_ms, m_ms, m_ms, fp)
        jmin = (E_min / E_ref) ** (4.0 / 7.0)
        j_e2 = 1.7e-2 * (M_ms ** (5.0 / 37.0)) * (fp ** (16.0 / 37.0))
        hardness.append({
            "f_pbh": fp,
            "S_L_eq60": S_L_hutsi(ts0, fp),
            "N_c": _N_c_cont_2404(ts0, fp),
            "sigma_v_halo_kms": sv_kms,
            "j_E2": j_e2,
            "v_E2_kms": float(np.sqrt((E_ref * (j_e2 ** 1.75)) / mu_kg) / 1e3),
            "j_min_E3": jmin,
            "v_Emin_E3_kms": float(np.sqrt(E_min / mu_kg) / 1e3),
            "v_j0p1_kms": float(np.sqrt((E_ref * (0.1 ** 1.75)) / mu_kg) / 1e3),
            "v_j1p0_kms": float(np.sqrt(E_ref / mu_kg) / 1e3),
        })

    # 3. Power-law z=0 crossovers with S_L (Eq. 60), S_L_nosub, and S_L=1
    def dizon_gq(q):
        return float(max(1e-6, q) ** (-1.2))
    pl_cross = []
    for gpl in [-0.5, 0.5]:
        mg, wt, psi, avm, m2r = build_mass_grid("powerlaw", m_c=10.0, gamma_pl=gpl, q_max=1e3, n_pts=n_m)
        q_mat = np.maximum(mg[:, None], mg[None, :]) / np.minimum(mg[:, None], mg[None, :])
        gq_mat = np.maximum(1e-6, q_mat) ** (-1.2)
        for use_dizon in [False, True]:
            c = _precompute_triplet_cache(mg, wt, psi, avm, km_hier, g_q_fn=(dizon_gq if use_dizon else None))
            r3_f = lambda fp, c=c: eval_RE3_total_from_cache(c, ts0, fp)
            r2_no = lambda fp, ud=use_dizon: _eval_R2_total(mg, wt, psi, avm, m2r, ts0, fp, False, g_q_mat=(gq_mat if ud else None))
            r2_sl = lambda fp, r2n=r2_no: r2n(fp) * S_L_hutsi(ts0, fp)
            r2_ns = lambda fp, r2n=r2_no: r2n(fp) * S_L_exact_2404(0.0, ts0, fp, include_subhalos=False)
            fc_sl, st_sl, _ = solve_f_crit(r3_f, r2_sl)
            fc_ns, st_ns, _ = solve_f_crit(r3_f, r2_ns)
            fc_no, st_no, _ = solve_f_crit(r3_f, r2_no)
            pl_cross.append({
                "gamma_pl": gpl, "dizon_gq": int(use_dizon),
                "f_crit_SL": fc_sl if np.isfinite(fc_sl) else None, "status_SL": st_sl,
                "S_L_at_root": S_L_hutsi(ts0, fc_sl) if np.isfinite(fc_sl) else None,
                "f_crit_noSub": fc_ns if np.isfinite(fc_ns) else None, "status_noSub": st_ns,
                "f_crit_noSL": fc_no if np.isfinite(fc_no) else None, "status_noSL": st_no,
                "ratio_f1_noSL": r3_f(1.0) / r2_no(1.0),
            })

    # 4. Differential (m1, m2) equal-mass diagonal crossings (SL on vs SL=1)
    diff_diag = []
    for tag in ["ln06", "ln15", "plm05"]:
        m = diff_pack[f"{tag}_m"]
        w = diff_pack[f"{tag}_w"]
        dw = np.outer(w, w)
        for fp, fkey in [(0.1, "0p1"), (1.0, "1p0")]:
            r3 = diff_pack[f"{tag}_f{fkey}_R3cal"]
            r2 = diff_pack[f"{tag}_f{fkey}_R2"]
            r2_no = diff_pack[f"{tag}_f{fkey}_R2_noSL"]
            def _interp_diag(r3d, r2d):
                lr = np.log10(np.maximum(r3d, 1e-300) / np.maximum(r2d, 1e-300))
                for i in range(len(m) - 1):
                    if lr[i] <= 0.0 and lr[i + 1] > 0.0:
                        t = -lr[i] / (lr[i + 1] - lr[i])
                        return float(np.exp(np.log(m[i]) + t * (np.log(m[i + 1]) - np.log(m[i]))))
                return None
            diff_diag.append({
                "tag": tag, "f_pbh": fp,
                "m_diag_cross_SL": _interp_diag(np.diag(r3), np.diag(r2)),
                "m_diag_cross_noSL": _interp_diag(np.diag(r3), np.diag(r2_no)),
                "frac_R3_in_R3_gt_R2_SL": float(np.sum(np.where(r3 > r2, r3, 0.0) * dw) / np.sum(r3 * dw)),
                "frac_R3_in_R3_gt_R2_noSL": float(np.sum(np.where(r3 > r2_no, r3, 0.0) * dw) / np.sum(r3 * dw)),
            })

    # 5. Exact discrete S_L (Eqs. 52, 55-59 full with subhalos) vs Eq. (60) fit,
    #    exact S_E (Eq. 43) vs Eq. (46), analytic 2404.08416 (Eq. 83/84) with S_L=1,
    #    and halo-thermalized R_E3 without hardening boost at z=0
    zs_F = np.concatenate([[0.0], np.logspace(-5, 2, 400)])
    def _F_1f2_pure(z_arr):
        z = np.asarray(z_arr, dtype=np.float64)
        out_f = np.empty_like(z)
        m1 = z <= 8.0
        if np.any(m1):
            zm = z[m1]
            x = -9.0 * zm * zm / 16.0
            term = np.ones_like(zm)
            s = np.zeros_like(zm)
            for k in range(1, 70):
                term = term * ((-0.5 + k - 1) * x) / ((0.75 + k - 1) * (1.25 + k - 1) * k)
                s += term
                if np.max(np.abs(term)) < 1e-16:
                    break
            out_f[m1] = s
        m2 = ~m1
        if np.any(m2):
            gl_x, gl_w = np.polynomial.legendre.leggauss(64)
            ct = 0.5 * (gl_x + 1.0)
            wt_c = 0.5 * gl_w
            s2 = 2.0 * ct * np.sqrt(1.0 - ct * ct)
            ux, uw = np.polynomial.legendre.leggauss(256)
            u = 0.5 * (ux + 1.0)
            wu = 0.5 * uw
            zm = z[m2]
            res = np.empty_like(zm)
            for idx, zv in enumerate(zm):
                a = 1.5 * zv * s2[:, None]
                au = a * u[None, :]
                val_u = np.where(au < 1e-4, 0.25 * (a ** 2) * (1.0 - (au ** 2) / 16.0), (1.0 - j0(au)) / (u[None, :] ** 2))
                res[idx] = float(np.sum(wt_c[:, None] * wu[None, :] * val_u))
            out_f[m2] = res
        return out_f

    fs_F = _F_1f2_pure(zs_F)
    F_vec = lambda z: np.where(z > 100.0, z - 1.0, np.interp(z, zs_F, fs_F))
    vs_se = np.logspace(-5, 3, 180)
    dvs_se = np.gradient(vs_se)

    def _eval_R2_exact_SE_z0(mg, wt, psi, avm, fp):
        dn_n = (avm / mg) * psi * wt
        M_mat = mg[:, None] + mg[None, :]
        eta_mat = (mg[:, None] * mg[None, :]) / (M_mat * M_mat)
        R0 = 1.6e6 * (fp ** (53.0 / 37.0)) * ((ts0 / t0) ** (-34.0 / 37.0)) * (M_mat ** (-32.0 / 37.0)) * (eta_mat ** (-34.0 / 37.0)) * np.outer(psi, psi)
        SE = np.zeros_like(M_mat)
        for i in range(len(mg)):
            for j in range(i, len(mg)):
                Nb = (M_mat[i, j] / avm) * fp / (fp + SIGMA_M)
                if Nb > 50.0:
                    val = 0.0
                else:
                    args = (mg[:, None] / avm) * (vs_se[None, :] / max(Nb, 1e-12))
                    inner = Nb * np.sum(dn_n[:, None] * F_vec(args), axis=0)
                    integ = (vs_se ** (-16.0 / 37.0)) * np.exp(-inner - 0.3 * (SIGMA_M ** 2) * (vs_se ** 2) / (fp ** 2))
                    val = np.exp(-Nb) / gamma_fn(21.0 / 37.0) * float(np.sum(integ * dvs_se))
                SE[i, j] = SE[j, i] = val
        return float(np.sum(R0 * SE * S_L_hutsi(ts0, fp) * np.outer(wt, wt)))

    exact_sl_cmp = []
    exact_se_cmp = []
    analytic_2404_nosl = []
    halo_therm_no_harden = []
    spitzer_sl = []
    for sig in [0.05, 0.3, 0.6, 1.0, 1.5, 2.0]:
        mg, wt, psi, avm, m2r = build_mass_grid("lognormal", m_c=10.0, sigma=sig, n_pts=n_m)
        dw_mat = np.outer(wt, wt)
        c = _precompute_triplet_cache(mg, wt, psi, avm, km_hier)
        r3_f = lambda fp, c=c: eval_RE3_total_from_cache(c, ts0, fp)
        r2_eq60 = lambda fp, mg=mg, wt=wt, psi=psi, avm=avm, m2r=m2r: _eval_R2_total(mg, wt, psi, avm, m2r, ts0, fp, True)
        r2_noSL = lambda fp, mg=mg, wt=wt, psi=psi, avm=avm, m2r=m2r: _eval_R2_total(mg, wt, psi, avm, m2r, ts0, fp, False)
        fc_eq60, _, _ = solve_f_crit(r3_f, r2_eq60, n_bracket=13)
        if sig in (0.05, 0.6, 1.0, 1.5, 2.0):
            fc_ex, _, _ = solve_f_crit(r3_f, lambda fp, r2n=r2_noSL: r2n(fp) * S_L_exact_2404(0.0, ts0, fp, include_subhalos=True), n_bracket=13)
            exact_sl_cmp.append({
                "sigma": sig, "f_crit_eq60": fc_eq60, "f_crit_exact_full": fc_ex,
                "rel_diff": float(fc_ex / fc_eq60 - 1.0),
            })
            fc_se, _, _ = solve_f_crit(r3_f, lambda fp, mg=mg, wt=wt, psi=psi, avm=avm: _eval_R2_exact_SE_z0(mg, wt, psi, avm, fp), n_bracket=13)
            r2_ap_at_root = r2_eq60(fc_eq60)
            r2_ex_at_root = _eval_R2_exact_SE_z0(mg, wt, psi, avm, fc_eq60)
            exact_se_cmp.append({
                "sigma": sig, "f_crit_eq46": fc_eq60, "f_crit_eq43": fc_se,
                "rel_diff_fc": float(fc_se / fc_eq60 - 1.0),
                "R_E2_rel_diff_at_root": float(r2_ex_at_root / r2_ap_at_root - 1.0),
            })
        # Analytic 2404.08416 (Eq. 83/84, gamma=1, K=4) with S_L Eq. 60 vs S_L=1
        r2404_0 = float(np.sum(_precompute_2404_Fbar_and_base(mg, wt, psi, avm, gam=1.0, K_val=4.0, lam=2.0) * dw_mat))
        r2404_f = lambda fp, r0=r2404_0: r0 * (fp ** (144.0 / 259.0 + 47.0 / 37.0)) * ((ts0 / t0) ** (1.0 / 7.0 - 1.0))
        fc_24_sl, st_24_sl, _ = solve_f_crit(r2404_f, r2_eq60, n_bracket=13)
        fc_24_no, st_24_no, _ = solve_f_crit(r2404_f, r2_noSL, n_bracket=13)
        analytic_2404_nosl.append({
            "sigma": sig,
            "f_crit_SL": fc_24_sl if np.isfinite(fc_24_sl) else None, "status_SL": st_24_sl,
            "f_crit_noSL": fc_24_no if np.isfinite(fc_24_no) else None, "status_noSL": st_24_no,
            "ratio_f1_noSL": float(r2404_f(1.0) / r2_noSL(1.0)),
        })
        # Halo-thermalized R_E3 with harden_boost=1.0 (no hardening) vs 1.164
        r3_ht_noh = lambda fp, c=c: S_L_hutsi(ts0, fp) * eval_RE3_total_from_cache(c, ts0, fp) + (1.0 - S_L_hutsi(ts0, fp)) * _eval_RE3_global_thermal(c, ts0, fp, harden_boost=1.0)
        r3_ht_116 = lambda fp, c=c: S_L_hutsi(ts0, fp) * eval_RE3_total_from_cache(c, ts0, fp) + (1.0 - S_L_hutsi(ts0, fp)) * _eval_RE3_global_thermal(c, ts0, fp, harden_boost=1.164)
        fc_noh, st_noh, _ = solve_f_crit(r3_ht_noh, r2_eq60, n_bracket=13)
        fc_116, st_116, _ = solve_f_crit(r3_ht_116, r2_eq60, n_bracket=13)
        halo_therm_no_harden.append({
            "sigma": sig,
            "f_crit_harden_1p164": fc_116 if np.isfinite(fc_116) else None, "status_1p164": st_116,
            "ratio_f1_harden_1p164": float(r3_ht_116(1.0) / r2_eq60(1.0)),
            "f_crit_no_harden": fc_noh if np.isfinite(fc_noh) else None, "status_no_harden": st_noh,
            "ratio_f1_no_harden": float(r3_ht_noh(1.0) / r2_eq60(1.0)),
        })
        # Extended-mass faster core collapse (Spitzer mass-variance relaxation acceleration kappa = <m^2>/<m>^2)
        k_cap = float(min(10.0, m2r))
        fc_kcap_60, _, _ = solve_f_crit(r3_f, lambda fp, k=k_cap, r2n=r2_noSL: r2n(fp) * S_L_hutsi(k * ts0, fp), n_bracket=13)
        fc_kfull_60, _, _ = solve_f_crit(r3_f, lambda fp, k=m2r, r2n=r2_noSL: r2n(fp) * S_L_hutsi(k * ts0, fp), n_bracket=13)
        fc_kcap_ns, _, _ = solve_f_crit(r3_f, lambda fp, k=k_cap, r2n=r2_noSL: r2n(fp) * S_L_exact_2404(0.0, k * ts0, fp, include_subhalos=False), n_bracket=13)
        spitzer_sl.append({
            "sigma": sig,
            "m2_over_m_sq": float(m2r),
            "kappa_cap": k_cap,
            "f_crit_base_eq60": fc_eq60,
            "f_crit_kcap_eq60": fc_kcap_60,
            "S_L_at_kcap_root": S_L_hutsi(k_cap * ts0, fc_kcap_60),
            "f_crit_kfull_eq60": fc_kfull_60,
            "f_crit_kcap_noSub": fc_kcap_ns,
        })

    # 6. Peak-mass m_c in {1, 10, 30, 100} Msun sensitivity at z=0 (S_L Eq. 60 vs S_L = 1)
    mc_sens = []
    for mc in [1.0, 10.0, 30.0, 100.0]:
        for sig in [0.05, 0.6, 1.5, 2.0]:
            mg, wt, psi, avm, m2r = build_mass_grid("lognormal", m_c=mc, sigma=sig, n_pts=n_m)
            c = _precompute_triplet_cache(mg, wt, psi, avm, km_hier)
            r3_f = lambda fp, c=c: eval_RE3_total_from_cache(c, ts0, fp)
            r2_sl = lambda fp: _eval_R2_total(mg, wt, psi, avm, m2r, ts0, fp, True)
            r2_no = lambda fp: _eval_R2_total(mg, wt, psi, avm, m2r, ts0, fp, False)
            fc_sl, st_sl, _ = solve_f_crit(r3_f, r2_sl, n_bracket=13)
            fc_no, st_no, _ = solve_f_crit(r3_f, r2_no, n_bracket=13)
            mc_sens.append({
                "m_c": mc, "sigma": sig,
                "f_crit_SL": fc_sl if np.isfinite(fc_sl) else None, "status_SL": st_sl,
                "f_crit_noSL": fc_no if np.isfinite(fc_no) else None, "status_noSL": st_no,
                "ratio_f1_noSL": float(r3_f(1.0) / r2_no(1.0)),
            })

    out = {
        "weak_perturbation_fractions_z0": weak_fracs,
        "hardness_comparison_m10_z0": hardness,
        "powerlaw_crossovers_z0": pl_cross,
        "diff_map_diagonal_crossings_z0": diff_diag,
        "exact_SL_full_vs_eq60_z0": exact_sl_cmp,
        "exact_SE_vs_eq46_z0": exact_se_cmp,
        "analytic_2404_noSL_z0": analytic_2404_nosl,
        "halo_therm_no_harden_z0": halo_therm_no_harden,
        "extended_mass_spitzer_SL_z0": spitzer_sl,
        "peak_mass_sensitivity_z0": mc_sens,
    }
    with open(os.path.join(out_dir, "sl_sensitivity.json"), "w") as f:
        json.dump(out, f, indent=2)


if __name__ == "__main__":
    main()

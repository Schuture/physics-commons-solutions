#!/usr/bin/env python3
"""
Module 3 for PC-003180:
  1. Exact Finite-Population Discreteness Realizations (Circular + Cross-Frequency
     Harmonic-Correlated Eccentric Loud Binaries) with 4-level MC convergence table.
  2. Exact Marginalized Bayesian Model Comparison (8 physical & phenomenological models)
     on all 3 real public NANOGrav 15-year HD KDE free spectra (DMX pure, DMX MP+DP+CP,
     and chromatic-GP DMGP matching June 2026 CNM 2606.28554) with 3-level quadrature
     convergence check and bin-by-bin residual decomposition.
  3. Unified 5-Mechanism Flattening Attribution Budget (Noise, Spectral Leakage/Cutoff,
     Discreteness, Environmental Hardening, Eccentricity) across NG15 & EPTA DR2.
  4. Exact Eccentricity-vs-Environment Degeneracy & Future-PTA (T_obs, SNR) Identifiability
     Theorem (both measurement-noise-limited and irreducible cosmic-variance-limited).
  5. Publication-grade 4-panel summary figure (pc003180_summary.png).
"""

import json
import math
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from scipy.special import jv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from physical_smbhab_spectra import (
    YEAR_S, F_YR, peters_F, eccentricity_at_forb,
    eccentric_env_strain_ratio_sq, env_hardening_ratio_sq,
    bhmf_averaged_env_ratio_sq, build_lm24_bhmf_simple,
)

BASE_DIR = Path(__file__).resolve().parent
DATA_DIR = BASE_DIR / "data"

G_SI = 6.67430e-11
C_SI = 2.99792458e8
MSUN_SI = 1.98847e30
MPC_SI = 3.0856775814913673e22
LN10 = math.log(10.0)
H0_SI = 67.4 * 1_000.0 / MPC_SI
OMEGA_M = 0.3
OMEGA_L = 0.7


# ---------------------------------------------------------------------------
# 1. Real NG15 KDE Data Loader & Local BHMF / Luminosity-Function Helpers
# ---------------------------------------------------------------------------

def load_ng15_kde_dataset(subdir):
    base = DATA_DIR / subdir
    freqs = np.load(base / "freqs.npy")
    log10_rho = np.load(base / "log10rhogrid.npy")
    log_dens = np.load(base / "density.npy")[0]
    T_obs_s = 1.0 / freqs[0]
    pdfs = np.zeros_like(log_dens)
    bin_meds, bin_stds = [], []
    for k in range(len(freqs)):
        pk = np.exp(log_dens[k] - np.max(log_dens[k]))
        pk /= np.trapezoid(pk, log10_rho)
        pdfs[k] = pk
        mean_k = float(np.trapezoid(log10_rho * pk, log10_rho))
        var_k = float(np.trapezoid(((log10_rho - mean_k)**2) * pk, log10_rho))
        cdf = np.concatenate([[0.0], np.cumsum(0.5 * (pk[:-1] + pk[1:]) * np.diff(log10_rho))])
        bin_meds.append(float(np.interp(0.5, cdf, log10_rho)))
        bin_stds.append(math.sqrt(max(var_k, 1e-12)))
    return freqs, T_obs_s, log10_rho, pdfs, np.array(bin_meds), np.array(bin_stds)


def comoving_distance_mpc(z_arr):
    z_arr = np.asarray(z_arr, dtype=float)
    nodes, weights = np.polynomial.legendre.leggauss(48)
    t = 0.5 * (nodes[None, :] + 1.0) * z_arr[:, None]
    Ez = np.sqrt(OMEGA_M * (1.0 + t)**3 + OMEGA_L)
    integral = 0.5 * z_arr * np.sum(weights[None, :] / Ez, axis=1)
    return (C_SI / H0_SI / MPC_SI) * integral


def build_b10_mm13_bhmf(log10_M):
    """Exact Bernardi+2010 VDF + McConnell & Ma (2013) M-sigma BHMF (matching SZQ24/PC-003179)."""
    sig = np.geomspace(50.0, 500.0, 600)
    log10_sig = np.log10(sig)
    # B10 VDF (Bernardi et al. 2010, h=0.70): phi_star=2.61e-2 (h/0.7)^3, sig_star=159.6, alpha=0.41, beta=2.59
    phi_star, sig_star, alpha, beta = 2.61e-2 * ((0.674 / 0.70)**3), 159.6, 0.41, 2.59
    from scipy.special import gamma as gamma_fn
    x = sig / sig_star
    # dN / dlog10(sigma) = ln(10) * phi_star * beta / Gamma(alpha/beta) * x^alpha * exp(-x^beta)
    vdf = LN10 * phi_star * (beta / gamma_fn(alpha / beta)) * (x**alpha) * np.exp(-(x**beta))
    mu = 8.32 + 5.64 * np.log10(sig / 200.0)
    scat = 0.38
    ker = np.exp(-0.5 * ((log10_M[:, None] - mu[None, :]) / scat)**2) / (math.sqrt(2.0 * math.pi) * scat)
    return np.trapezoid(ker * vdf[None, :], log10_sig, axis=1)


def compute_chirp_mass_function(log10_M, phi_M, q_kernel="LM24", n_q=48):
    q_nodes, q_w = np.polynomial.legendre.leggauss(n_q)
    q = 0.1 + 0.9 * 0.5 * (q_nodes + 1.0)
    wq = 0.9 * 0.5 * q_w
    pq = (q**2) if q_kernel == "LM24" else (1.0 / q)
    pq /= np.sum(wq * pq)
    eta = q / (1.0 + q)**2
    shift = -0.6 * np.log10(eta)
    phi_Mc = np.zeros_like(log10_M)
    for wi, sh in zip(wq * pq, shift):
        phi_Mc += wi * np.interp(log10_M + sh, log10_M, phi_M, left=0.0, right=0.0)
    return log10_M.copy(), phi_Mc


def build_redshift_grid(z_kernel="LM24", n_z=96, z_max=5.0):
    n1 = n_z // 2
    n2 = n_z - n1
    u1, w1 = np.polynomial.legendre.leggauss(n1)
    z1, wz1 = 0.25 * (u1 + 1.0), 0.25 * w1
    u2, w2 = np.polynomial.legendre.leggauss(n2)
    z2, wz2 = 0.5 + 0.5 * (z_max - 0.5) * (u2 + 1.0), 0.5 * (z_max - 0.5) * w2
    z = np.concatenate([z1, z2])
    wz = np.concatenate([wz1, wz2])
    pz = (z * np.exp(-((z / 0.5)**2))) if z_kernel == "LM24" else ((z**0.5) * np.exp(-z / 0.3))
    pz /= np.sum(wz * pz)
    return z, wz, pz, comoving_distance_mpc(z)


def compute_luminosity_function_dNdlog10h2(f_hz, T_obs_s, log10_Mc, phi_Mc, z, wz, pz, chi_mpc, log10_h2_grid):
    df = 1.0 / T_obs_s
    chi_m = chi_mpc * MPC_SI
    one_p_z = 1.0 + z
    C_h = (32.0 / 5.0) * ((G_SI * MSUN_SI / C_SI**2)**(10.0 / 3.0)) * ((math.pi * f_hz / C_SI)**(4.0 / 3.0)) * (f_hz / df)
    log10_hs2_1Msun = np.log10(C_h) + (4.0 / 3.0) * np.log10(one_p_z) - 2.0 * np.log10(chi_m)
    C_vol = (df / f_hz) * 0.3 * (5.0 / (96.0 * math.pi**(8.0 / 3.0))) * ((G_SI * MSUN_SI / C_SI**3)**(-5.0 / 3.0)) * (f_hz**(-8.0 / 3.0)) * (4.0 * math.pi * C_SI / MPC_SI)
    vol_z_1Msun = C_vol * (one_p_z**(-5.0 / 3.0)) * (chi_mpc**2)
    log10_Mc_req = 0.3 * (log10_h2_grid[:, None] - log10_hs2_1Msun[None, :])
    Mc_m53 = 10.0**((-5.0 / 3.0) * log10_Mc_req)
    phi_eff = np.interp(log10_Mc_req, log10_Mc, phi_Mc, left=0.0, right=0.0)
    return np.sum(phi_eff * Mc_m53 * (vol_z_1Msun * pz * wz)[None, :], axis=1)


def invert_compound_poisson_fft(log10_h2_grid, dNdlog10h2, n_fft=32768, max_x_factor=60.0):
    h2 = 10.0**log10_h2_grid
    h2_mean = float(np.trapezoid(h2 * dNdlog10h2, log10_h2_grid))
    s = h2 / h2_mean
    dl = np.diff(log10_h2_grid)
    w_trap = np.zeros_like(log10_h2_grid)
    w_trap[0], w_trap[-1] = 0.5 * dl[0], 0.5 * dl[-1]
    w_trap[1:-1] = 0.5 * (dl[:-1] + dl[1:])
    nu_w = w_trap * dNdlog10h2
    keep = nu_w > 1e-18 * np.max(nu_w)
    s_k, nu_k = s[keep], nu_w[keep]

    Y_max = float(max_x_factor)
    dy = Y_max / n_fft
    omega = np.arange(n_fft // 2 + 1, dtype=float) * (2.0 * math.pi / Y_max)
    faint = s_k < 0.5 * dy
    in_grid = (s_k >= 0.5 * dy) & (s_k < Y_max - dy)
    above = s_k >= Y_max - dy
    mu_f = float(np.sum(nu_k[faint] * s_k[faint]))
    var_f = float(np.sum(nu_k[faint] * (s_k[faint]**2)))
    p_above = float(np.sum(nu_k[above]))
    grid_nu = np.zeros(n_fft, dtype=float)
    sg, ng = s_k[in_grid], nu_k[in_grid]
    pos = sg / dy
    idx0 = np.floor(pos).astype(np.int64)
    frac = pos - idx0
    np.add.at(grid_nu, idx0, ng * (1.0 - frac))
    np.add.at(grid_nu, idx0 + 1, ng * frac)
    u_omega = (np.fft.rfft(grid_nu) - float(np.sum(ng))) - 1j * omega * mu_f - 0.5 * (omega**2) * var_f - p_above
    pdf_y = np.maximum((n_fft / Y_max) * np.fft.irfft(np.exp(u_omega), n=n_fft), 0.0)
    y_grid = np.arange(n_fft, dtype=float) * dy
    cdf = np.concatenate([[0.0], np.cumsum(0.5 * (pdf_y[:-1] + pdf_y[1:]) * dy)])
    q16, q50, q84 = np.interp([0.16, 0.50, 0.84], cdf, y_grid, right=Y_max)
    # Fractional log-hc std (cosmic variance in ln h_c = 0.5 * ln y)
    mask_pos = y_grid > 1e-6
    ln_hc_mean = float(np.trapezoid(0.5 * np.log(y_grid[mask_pos]) * pdf_y[mask_pos], y_grid[mask_pos]))
    ln_hc_var = float(np.trapezoid(((0.5 * np.log(y_grid[mask_pos]) - ln_hc_mean)**2) * pdf_y[mask_pos], y_grid[mask_pos]))
    return {
        "y_grid": y_grid, "pdf_y": pdf_y, "h2_mean": h2_mean,
        "y_q16": float(q16), "y_med": float(q50), "y_q84": float(q84),
        "sigma_ln_hc_cv": math.sqrt(max(ln_hc_var, 1e-12)),
    }


# ---------------------------------------------------------------------------
# 2. Finite-Population Discreteness Slope Bias & Cosmic Variance
# ---------------------------------------------------------------------------

def simulate_circular_discreteness_slopes(freqs, T_obs_s, log10_Mc, phi_Mc, z, wz, pz, chi_mpc,
                                          inv_var_w14, n_real=20000, seed=202601):
    """
    Generate n_real exact compound-Poisson realizations of h_c^2(f_k) across NG15 bins k=1..14,
    fit inverse-variance-weighted AND unweighted power-law slopes gamma_hat (both 5f and 14f),
    and report exact median Delta_gamma_disc, cosmic variance sigma(gamma_hat), and tail probabilities.
    """
    rng = np.random.default_rng(seed)
    log10_h2_grid = np.linspace(-46.0, -22.0, 1000)
    dl = np.diff(log10_h2_grid)
    h2_mid = 10.0**(0.5 * (log10_h2_grid[:-1] + log10_h2_grid[1:]))

    hc2_draws = np.zeros((14, n_real), dtype=float)
    hc2_means = np.zeros(14, dtype=float)
    for k in range(14):
        dN = compute_luminosity_function_dNdlog10h2(freqs[k], T_obs_s, log10_Mc, phi_Mc, z, wz, pz, chi_mpc, log10_h2_grid)
        hc2_means[k] = float(np.trapezoid((10.0**log10_h2_grid) * dN, log10_h2_grid))
        lam = 0.5 * (dN[:-1] + dN[1:]) * dl
        mask = lam > 1e-12
        hm, lm = h2_mid[mask], lam[mask]
        hi = lm > 5000.0
        lo_idx = np.where(~hi)[0]
        arr = np.zeros(n_real, dtype=float)
        if np.any(hi):
            arr += rng.normal(float(np.sum(lm[hi] * hm[hi])), math.sqrt(float(np.sum(lm[hi] * (hm[hi]**2)))), size=n_real)
        for i0 in range(0, len(lo_idx), 64):
            idx = lo_idx[i0:i0 + 64]
            cnt = rng.poisson(lm[idx][:, None], size=(len(idx), n_real))
            arr += np.sum(cnt * hm[idx][:, None], axis=0)
        hc2_draws[k] = np.maximum(arr, 1e-45)

    # Fit log(rho_k^2) = c - gamma * log(f_k) => since rho_k^2 ~ hc^2(f_k) / f_k^3,
    # ln(hc2_k / hc2_mean_k) = c' + (13/3 - gamma_hat) * ln(f_k)!
    # So gamma_hat = 13/3 - slope_w(ln f_k, ln(hc2_k / hc2_mean_k))!
    y_ln = np.log(hc2_draws / hc2_means[:, None])
    x_ln = np.log(freqs[:14])

    def summarize_slopes(n_bins, weights):
        xf = x_ln[:n_bins]
        w = weights[:n_bins] / np.sum(weights[:n_bins])
        xm = float(np.sum(w * xf))
        denom = float(np.sum(w * ((xf - xm)**2)))
        coef = (w * (xf - xm)) / denom
        slopes = coef @ y_ln[:n_bins]
        gammas = (13.0 / 3.0) - slopes
        q05, q16, q50, q84, q95 = np.quantile(gammas, [0.05, 0.16, 0.50, 0.84, 0.95])
        return {
            "med_gamma": float(q50),
            "mean_gamma": float(np.mean(gammas)),
            "delta_gamma_med": float(q50 - 13.0 / 3.0),
            "delta_gamma_mean": float(np.mean(gammas) - 13.0 / 3.0),
            "std_gamma": float(np.std(gammas, ddof=1)),
            "q05": float(q05), "q16": float(q16), "q84": float(q84), "q95": float(q95),
            "P_le_3.51": float(np.mean(gammas <= 3.51)),
            "P_le_3.20": float(np.mean(gammas <= 3.20)),
        }

    return {
        "weighted_5f": summarize_slopes(5, inv_var_w14),
        "weighted_14f": summarize_slopes(14, inv_var_w14),
        "unweighted_5f": summarize_slopes(5, np.ones(14)),
        "unweighted_14f": summarize_slopes(14, np.ones(14)),
        "hc2_draws_ratio": hc2_draws / hc2_means[:, None],
    }


def simulate_eccentric_harmonic_correlations(freqs, T_obs_s, log10_Mc, phi_Mc, z, wz, pz, chi_mpc,
                                             e0_at_1nHz=0.75, n_real=4000, cut_frac=1.0e-3, seed=202602, n_bins=14):
    """
    Exact continuous-orbital-frequency discrete eccentric SMBHB population simulation preserving
    inter-frequency harmonic correlations across bins k = 1..n_bins:
      - Every binary above threshold h_{s,circ}^2(2 f_orb) >= cut_frac * h_{c,circ}^2(2 f_orb)
        is sampled INDIVIDUALLY with exact continuous f_orb (eliminating all frequency-grid
        aliasing) and coherently deposits its Peters-Mathews harmonics
          h_{s,n}^2 = h_{s,circ}^2(2 f_orb) * (2 / n) * g(n, e(f_orb))
        into PTA bins k = round(n * f_orb * T_obs) simultaneously.
      - The unresolved faint continuum (below cut_frac) is integrated EXACTLY via the
        Enoki-Nagashima harmonic sum weighted by the exact cell-wise faint fraction f_faint(f_orb).
    Verifies exact mean recovery against deterministic eccentric_env_strain_ratio_sq() across
    all n_bins and returns the exact cross-frequency covariance/correlation matrix of ln h_c(f_k).
    """
    rng = np.random.default_rng(seed)
    df_bin = 1.0 / T_obs_s
    f_bins = np.asarray(freqs[:n_bins], dtype=float)
    f_max_bin = (n_bins + 0.5) * df_bin

    lh2_ref = np.linspace(-46.0, -22.0, 900)
    hc2_circ_nb = np.array([
        float(np.trapezoid((10.0**lh2_ref) * compute_luminosity_function_dNdlog10h2(
            f_bins[k], T_obs_s, log10_Mc, phi_Mc, z, wz, pz, chi_mpc, lh2_ref), lh2_ref))
        for k in range(n_bins)
    ])

    n_forb = 260
    forb_edges = np.geomspace(3.0e-11, max(1.45e-8, 0.55 * f_max_bin), n_forb + 1)
    forb_mid = np.sqrt(forb_edges[:-1] * forb_edges[1:])
    dln_forb = np.log(forb_edges[1:] / forb_edges[:-1])
    e_mid = eccentricity_at_forb(forb_mid, 0.5e-9, e0_at_1nHz)
    F_mid = peters_F(e_mid)

    lh2_g = np.linspace(-46.0, -22.0, 500)
    dl = np.diff(lh2_g)
    h2_m = 10.0**(0.5 * (lh2_g[:-1] + lh2_g[1:]))
    hc2_circ_forb = hc2_circ_nb[0] * ((2.0 * forb_mid / f_bins[0])**(-4.0 / 3.0))

    lam_loud_j = np.zeros(n_forb)
    faint_frac_j = np.ones(n_forb)
    cdf_h2_j, h2_m_j = [], []
    for j in range(n_forb):
        fgw = 2.0 * forb_mid[j]
        dN_bin = compute_luminosity_function_dNdlog10h2(fgw, T_obs_s, log10_Mc, phi_Mc, z, wz, pz, chi_mpc, lh2_g)
        dN_cell = dN_bin * (dln_forb[j] / (df_bin / fgw)) / F_mid[j]
        lam = 0.5 * (dN_cell[:-1] + dN_cell[1:]) * dl
        tot_h2 = float(np.sum(lam * h2_m))
        cut = cut_frac * hc2_circ_forb[j]
        loud_mask = (h2_m >= cut) & (lam > 1e-12)
        if np.any(loud_mask) and tot_h2 > 0.0:
            lam_l = lam[loud_mask]
            hm_l = h2_m[loud_mask]
            lam_loud_j[j] = float(np.sum(lam_l))
            faint_frac_j[j] = float(np.sum(lam[~loud_mask] * h2_m[~loud_mask])) / tot_h2
            cdf_h2_j.append(np.cumsum(lam_l) / lam_loud_j[j])
            h2_m_j.append(hm_l)
        else:
            cdf_h2_j.append(None)
            h2_m_j.append(None)

    # Exact faint continuum per bin via exact harmonic integral weighted by f_faint(f_orb = f_k / n), n_max=800
    n_all = np.arange(1, 801, dtype=float)
    S_faint = np.zeros(n_bins, dtype=float)
    S_exact = np.zeros(n_bins, dtype=float)
    log_forb_mid = np.log(forb_mid)
    for i0 in range(0, len(n_all), 100):
        nc = n_all[i0:i0 + 100]
        f_orb_mat = f_bins[None, :] / nc[:, None]
        e_mat = eccentricity_at_forb(f_orb_mat, 0.5e-9, e0_at_1nHz)
        x = nc[:, None] * e_mat
        Jm2, Jm1, J0, Jp1, Jp2 = jv(nc[:, None] - 2, x), jv(nc[:, None] - 1, x), jv(nc[:, None], x), jv(nc[:, None] + 1, x), jv(nc[:, None] + 2, x)
        t1 = Jm2 - 2.0 * e_mat * Jm1 + (2.0 / nc[:, None]) * J0 + 2.0 * e_mat * Jp1 - Jp2
        t2 = Jm2 - 2.0 * J0 + Jp2
        g_mat = ((nc[:, None]**4) / 32.0) * (t1**2 + (1.0 - e_mat**2) * (t2**2) + (4.0 / (3.0 * nc[:, None]**2)) * (J0**2))
        F_mat = peters_F(e_mat)
        ff_mat = np.interp(np.log(f_orb_mat), log_forb_mid, faint_frac_j, left=1.0, right=faint_frac_j[-1])
        term = ((2.0 / nc[:, None])**(2.0 / 3.0)) * (g_mat / F_mat)
        S_exact += np.sum(term, axis=0)
        S_faint += np.sum(term * ff_mat, axis=0)

    # Sample individual loud binaries with exact continuous f_orb in each cell (n_hi up to 800)
    hc2_loud = np.zeros((n_bins, n_real), dtype=float)
    for j in range(n_forb):
        if lam_loud_j[j] <= 1e-9:
            continue
        counts = rng.poisson(lam_loud_j[j], size=n_real)
        n_tot = int(np.sum(counts))
        if n_tot == 0:
            continue
        real_ids = np.repeat(np.arange(n_real), counts)
        u_f = rng.random(n_tot)
        f_orb_ev = forb_edges[j] * ((forb_edges[j + 1] / forb_edges[j])**u_f)
        u_h = rng.random(n_tot)
        h2_ev = h2_m_j[j][np.searchsorted(cdf_h2_j[j], u_h, side="right").clip(0, len(h2_m_j[j]) - 1)]
        e_ev = eccentricity_at_forb(f_orb_ev, 0.5e-9, e0_at_1nHz)
        n_lo = max(1, int(math.floor(0.5 * df_bin / forb_edges[j + 1])))
        n_hi = min(800, int(math.ceil(f_max_bin / forb_edges[j])))
        for n_h in range(n_lo, n_hi + 1):
            k_idx = np.rint(n_h * f_orb_ev * T_obs_s).astype(int) - 1
            hit = (k_idx >= 0) & (k_idx < n_bins)
            if not np.any(hit):
                continue
            eh = e_ev[hit]
            x = n_h * eh
            Jm2, Jm1, J0, Jp1, Jp2 = jv(n_h - 2, x), jv(n_h - 1, x), jv(n_h, x), jv(n_h + 1, x), jv(n_h + 2, x)
            t1 = Jm2 - 2.0 * eh * Jm1 + (2.0 / n_h) * J0 + 2.0 * eh * Jp1 - Jp2
            t2 = Jm2 - 2.0 * J0 + Jp2
            gn = ((n_h**4) / 32.0) * (t1**2 + (1.0 - eh**2) * (t2**2) + (4.0 / (3.0 * n_h**2)) * (J0**2))
            contrib = h2_ev[hit] * (2.0 / n_h) * gn
            np.add.at(hc2_loud, (k_idx[hit], real_ids[hit]), contrib)

    hc2_reals = np.maximum(hc2_loud + (hc2_circ_nb * S_faint)[:, None], 1e-45)
    ln_hc = 0.5 * np.log(hc2_reals)
    cov_ln_hc = np.cov(ln_hc)
    std_ln_hc = np.sqrt(np.maximum(np.diag(cov_ln_hc), 1e-30))
    corr_mat = np.corrcoef(ln_hc)
    S_mc = np.mean(hc2_reals, axis=1) / hc2_circ_nb
    r_adj = [float(corr_mat[k, k + 1]) for k in range(n_bins - 1)]
    r_lag2 = [float(corr_mat[k, k + 2]) for k in range(n_bins - 2)]
    return {
        "e0_at_1nHz": e0_at_1nHz,
        "n_bins": n_bins,
        "T_obs_yr": float(T_obs_s / YEAR_S),
        "n_real": n_real,
        "cut_frac": cut_frac,
        "N_loud_mean": float(np.sum(lam_loud_j)),
        "S_mc_mean": S_mc.tolist(),
        "S_exact": S_exact.tolist(),
        "max_rel_mean_err": float(np.max(np.abs(S_mc - S_exact) / S_exact)),
        "med_rel_mean_err": float(np.median(np.abs(S_mc - S_exact) / S_exact)),
        "sigma_ln_hc_ecc": std_ln_hc.tolist(),
        "cov_ln_hc_ecc": cov_ln_hc.tolist(),
        "corr_matrix": corr_mat.tolist(),
        "adj_corr": r_adj,
        "lag2_corr": r_lag2,
        "max_offdiag_corr": float(np.max(corr_mat - np.eye(n_bins))),
        "corr_bin1_bin2": float(corr_mat[0, 1]),
        "corr_bin2_bin3": float(corr_mat[1, 2]),
        "corr_bin3_bin4": float(corr_mat[2, 3]),
        "mean_adj_corr_lowf_bins1_5": float(np.mean(r_adj[:min(4, len(r_adj))])),
        "mean_adj_corr_highf_bins8_13": float(np.mean(r_adj[7:min(13, len(r_adj))])) if len(r_adj) > 7 else float("nan"),
    }


# ---------------------------------------------------------------------------
# 3. Exact Marginalized Bayesian Model Comparison on Real NG15 KDEs
# ---------------------------------------------------------------------------

def logsumexp_weighted(log_vals, weights):
    m = float(np.max(log_vals))
    return m + math.log(float(np.sum(weights * np.exp(log_vals - m))))


def eval_deterministic_logL_grid(freqs, T_obs_s, log10_rho, pdfs, log10_A_arr, S_ratio_mat, n_bins):
    """
    Evaluate log L(log10_A, model_idx) across all (n_A, n_model) combinations simultaneously!
    S_ratio_mat: shape (n_model, n_bins) giving h_c^2(f_k) / [A^2 (f_k / f_yr)^{-4/3}].
    Returns logL matrix of shape (n_A, n_model).
    """
    n_A = len(log10_A_arr)
    n_m = S_ratio_mat.shape[0]
    logL = np.zeros((n_A, n_m), dtype=float)
    for k in range(n_bins):
        fk = freqs[k]
        conv = 12.0 * (math.pi**2) * (fk**3) * T_obs_s
        base_log10_rho = -0.5 * math.log10(conv) - (2.0 / 3.0) * math.log10(fk / F_YR)
        # log10_rho(A, m) = log10_A + base_log10_rho + 0.5 * log10(S_ratio[m, k])
        lrho_mat = log10_A_arr[:, None] + base_log10_rho + 0.5 * np.log10(np.maximum(S_ratio_mat[None, :, k], 1e-30))
        pk_vals = np.interp(lrho_mat, log10_rho, pdfs[k], left=1e-300, right=1e-300)
        logL += np.log(np.maximum(pk_vals, 1e-300))
    return logL


def eval_discrete_logL_A_scan(freqs, T_obs_s, log10_rho, pdfs, log10_A_arr, bin_pdfs_y, n_bins):
    """Exact marginalized compound-Poisson log L(log10_A) shifting mean A while preserving P_k(y)."""
    logL = np.zeros(len(log10_A_arr), dtype=float)
    for k in range(n_bins):
        fk = freqs[k]
        res = bin_pdfs_y[k]
        conv = 12.0 * (math.pi**2) * (fk**3) * T_obs_s
        # For each log10_A, h2_mean(A) = A^2 * (fk / f_yr)^{-4/3}
        h2_means = (10.0**(2.0 * log10_A_arr)) * ((fk / F_YR)**(-4.0 / 3.0))
        # Shape (n_A, n_rho_grid)
        y_mat = ((10.0**(2.0 * log10_rho[None, :])) * conv) / h2_means[:, None]
        Py_mat = np.interp(y_mat, res["y_grid"], res["pdf_y"], left=0.0, right=0.0)
        p_mod = (2.0 * LN10) * y_mat * Py_mat
        Lk = np.trapezoid(pdfs[k][None, :] * p_mod, log10_rho, axis=1)
        logL += np.log(np.maximum(Lk, 1e-300))
    return logL


def run_bayesian_model_comparison(datasets, bin_pdfs_lm24, bin_pdfs_b10, lM_lm, phi_lm, n_q=64, include_joint=True):
    """
    Compute exact marginalized evidences ln Z and Bayes factors ln BF_{M/M0} across 8 models
    on all 3 real NG15 datasets (5f and 14f) using Gauss-Legendre quadrature (order n_q).
    """
    u_gl, w_gl = np.polynomial.legendre.leggauss(n_q)
    lA_lo, lA_hi = -15.5, -14.0
    lA_nodes = 0.5 * (lA_hi - lA_lo) * u_gl + 0.5 * (lA_hi + lA_lo)
    w_lA = 0.5 * w_gl

    gam_lo, gam_hi = 1.0, 6.0
    gam_nodes = 0.5 * (gam_hi - gam_lo) * u_gl + 0.5 * (gam_hi + gam_lo)
    w_gam = 0.5 * w_gl

    lfe_lo, lfe_hi = -1.0, 1.3
    lfe_nodes = 0.5 * (lfe_hi - lfe_lo) * u_gl + 0.5 * (lfe_hi + lfe_lo)
    f_env_nodes_hz = (10.0**lfe_nodes) * 1.0e-9
    w_lfe = 0.5 * w_gl

    e_lo, e_hi = 0.0, 0.92
    e_nodes = 0.5 * (e_hi - e_lo) * u_gl + 0.5 * (e_hi + e_lo)
    w_e = 0.5 * w_gl

    f_ref = next(iter(datasets.values()))[0][:14]
    S_M0 = np.ones((1, 14), dtype=float)
    S_PL = (f_ref[None, :] / F_YR)**((13.0 / 3.0) - gam_nodes[:, None])
    S_st = np.vstack([env_hardening_ratio_sq(f_ref, fe, 10.0 / 3.0) for fe in f_env_nodes_hz])
    S_gas = np.vstack([env_hardening_ratio_sq(f_ref, fe, 8.0 / 3.0) for fe in f_env_nodes_hz])
    S_pop = np.vstack([bhmf_averaged_env_ratio_sq(f_ref, fe, lM_lm, phi_lm, 0.7, 10.0 / 3.0) for fe in f_env_nodes_hz])
    S_ecc = np.vstack([eccentric_env_strain_ratio_sq(f_ref, e0, 1.0e-9, n_max=800) for e0 in e_nodes])

    # Vectorized 24x24 quadrature for 3D joint model M5 (reuses Bessel terms across all 24 f_env values -> 24x faster!)
    if include_joint:
        u2, w2 = np.polynomial.legendre.leggauss(24)
        e2 = 0.5 * (e_hi - e_lo) * u2 + 0.5 * (e_hi + e_lo)
        lfe2 = 0.5 * (lfe_hi - lfe_lo) * u2 + 0.5 * (lfe_hi + lfe_lo)
        fe2_hz = (10.0**lfe2) * 1.0e-9
        w2_n = 0.5 * w2
        n_all_j = np.arange(1, 501, dtype=float)
        S_joint_list, w_joint_list = [], []
        for ie, ev in enumerate(e2):
            if ev <= 1e-7:
                for jf, fev in enumerate(fe2_hz):
                    S_joint_list.append(env_hardening_ratio_sq(f_ref, fev, 10.0 / 3.0))
                    w_joint_list.append(w2_n[ie] * w2_n[jf])
                continue
            f_orb_m = f_ref[None, :] / n_all_j[:, None]
            e_m = eccentricity_at_forb(f_orb_m, 0.5e-9, ev)
            x = n_all_j[:, None] * e_m
            Jm2, Jm1, J0, Jp1, Jp2 = jv(n_all_j[:, None] - 2, x), jv(n_all_j[:, None] - 1, x), jv(n_all_j[:, None], x), jv(n_all_j[:, None] + 1, x), jv(n_all_j[:, None] + 2, x)
            t1 = Jm2 - 2.0 * e_m * Jm1 + (2.0 / n_all_j[:, None]) * J0 + 2.0 * e_m * Jp1 - Jp2
            t2 = Jm2 - 2.0 * J0 + Jp2
            g_m = ((n_all_j[:, None]**4) / 32.0) * (t1**2 + (1.0 - e_m**2) * (t2**2) + (4.0 / (3.0 * n_all_j[:, None]**2)) * (J0**2))
            F_m = peters_F(e_m)
            base_term = ((2.0 / n_all_j[:, None])**(2.0 / 3.0)) * (g_m / F_m)
            inv_2forb_k = ((2.0 * f_orb_m)**(-10.0 / 3.0)) / F_m
            for jf, fev in enumerate(fe2_hz):
                S_j = np.sum(base_term / (1.0 + (fev**(10.0 / 3.0)) * inv_2forb_k), axis=0)
                S_joint_list.append(S_j)
                w_joint_list.append(w2_n[ie] * w2_n[jf])
        S_joint = np.vstack(S_joint_list)
        w_joint = np.array(w_joint_list)

    results = {}
    for dname, (freqs, T_obs_s, lrho, pdfs, _, _) in datasets.items():
        for nb in [5, 14]:
            key = f"{dname}_{nb}f"
            # M0: pure circular gamma=13/3
            ll_M0 = eval_deterministic_logL_grid(freqs, T_obs_s, lrho, pdfs, lA_nodes, S_M0[:, :nb], nb)[:, 0]
            lnZ_M0 = logsumexp_weighted(ll_M0, w_lA)

            # M1_LM24 and M1_B10: circular + exact compound-Poisson discreteness
            ll_M1_lm = eval_discrete_logL_A_scan(freqs, T_obs_s, lrho, pdfs, lA_nodes, bin_pdfs_lm24, nb)
            lnZ_M1_lm = logsumexp_weighted(ll_M1_lm, w_lA)
            ll_M1_b10 = eval_discrete_logL_A_scan(freqs, T_obs_s, lrho, pdfs, lA_nodes, bin_pdfs_b10, nb)
            lnZ_M1_b10 = logsumexp_weighted(ll_M1_b10, w_lA)

            def margin_1d_param(S_mat, p_nodes, w_p):
                ll = eval_deterministic_logL_grid(freqs, T_obs_s, lrho, pdfs, lA_nodes, S_mat[:, :nb], nb)
                # Marginalize over log10_A for each param node -> p(param | data)
                m = np.max(ll, axis=0)
                log_marg_p = m + np.log(np.sum(w_lA[:, None] * np.exp(ll - m[None, :]), axis=0))
                lnZ = logsumexp_weighted(log_marg_p, w_p)
                post_w = w_p * np.exp(log_marg_p - lnZ)
                post_w /= np.sum(post_w)
                cdf = np.cumsum(post_w)
                cdf = np.concatenate([[0.0], cdf])
                p_ext = np.concatenate([[p_nodes[0]], p_nodes])
                q16, q50, q84, q95 = np.interp([0.16, 0.50, 0.84, 0.95], cdf, p_ext)
                return {
                    "lnZ": lnZ, "lnBF": lnZ - lnZ_M0, "BF": math.exp(max(min(lnZ - lnZ_M0, 50.0), -50.0)),
                    "max_logL": float(np.max(ll)),
                    "q16": float(q16), "med": float(q50), "q84": float(q84), "q95": float(q95),
                }

            res_PL = margin_1d_param(S_PL, gam_nodes, w_gam)
            res_st = margin_1d_param(S_st, lfe_nodes, w_lfe)
            res_gas = margin_1d_param(S_gas, lfe_nodes, w_lfe)
            res_pop = margin_1d_param(S_pop, lfe_nodes, w_lfe)
            res_ecc = margin_1d_param(S_ecc, e_nodes, w_e)

            # Joint M5 (e0, f_env)
            if include_joint:
                ll_j = eval_deterministic_logL_grid(freqs, T_obs_s, lrho, pdfs, lA_nodes, S_joint[:, :nb], nb)
                mj = np.max(ll_j, axis=0)
                log_mj = mj + np.log(np.sum(w_lA[:, None] * np.exp(ll_j - mj[None, :]), axis=0))
                lnZ_j = logsumexp_weighted(log_mj, w_joint)
                res_j = {"lnZ": lnZ_j, "lnBF": lnZ_j - lnZ_M0, "BF": math.exp(lnZ_j - lnZ_M0), "max_logL": float(np.max(ll_j))}
            else:
                res_j = None

            # Bin-by-bin residual diagnostic between best-fit PL/Stellar and best-fit M0 (for 14f)
            bin_diag = None
            if nb == 14:
                iA0 = int(np.argmax(ll_M0))
                lA0_best = float(lA_nodes[iA0])
                ll_pl_mat = eval_deterministic_logL_grid(freqs, T_obs_s, lrho, pdfs, lA_nodes, S_PL[:, :nb], nb)
                iA_pl, ig_pl = divmod(int(np.argmax(ll_pl_mat)), len(gam_nodes))
                lA_pl_best, gam_pl_best = float(lA_nodes[iA_pl]), float(gam_nodes[ig_pl])
                ll_st_mat = eval_deterministic_logL_grid(freqs, T_obs_s, lrho, pdfs, lA_nodes, S_st[:, :nb], nb)
                iA_st, ife_st = divmod(int(np.argmax(ll_st_mat)), len(f_env_nodes_hz))
                lA_st_best, S_st_best = float(lA_nodes[iA_st]), S_st[ife_st]
                bin_diag = []
                for k in range(14):
                    fk = freqs[k]
                    conv = 12.0 * (math.pi**2) * (fk**3) * T_obs_s
                    lr0 = lA0_best - 0.5 * math.log10(conv) - (2.0 / 3.0) * math.log10(fk / F_YR)
                    lrp = lA_pl_best - 0.5 * math.log10(conv) + 0.5 * (3.0 - gam_pl_best) * math.log10(fk / F_YR)
                    lrs = lA_st_best - 0.5 * math.log10(conv) - (2.0 / 3.0) * math.log10(fk / F_YR) + 0.5 * math.log10(S_st_best[k])
                    p0 = max(float(np.interp(lr0, lrho, pdfs[k], left=1e-300, right=1e-300)), 1e-300)
                    pp = max(float(np.interp(lrp, lrho, pdfs[k], left=1e-300, right=1e-300)), 1e-300)
                    ps = max(float(np.interp(lrs, lrho, pdfs[k], left=1e-300, right=1e-300)), 1e-300)
                    bin_diag.append({
                        "bin": k + 1, "f_nHz": float(fk * 1e9),
                        "dlnL_PL_minus_M0": math.log(pp / p0),
                        "dlnL_Stellar_minus_M0": math.log(ps / p0),
                    })

            results[key] = {
                "M0_circ": {"lnZ": lnZ_M0, "lnBF": 0.0, "BF": 1.0, "max_logL": float(np.max(ll_M0))},
                "M1_disc_LM24": {"lnZ": lnZ_M1_lm, "lnBF": lnZ_M1_lm - lnZ_M0, "BF": math.exp(lnZ_M1_lm - lnZ_M0), "max_logL": float(np.max(ll_M1_lm))},
                "M1_disc_B10": {"lnZ": lnZ_M1_b10, "lnBF": lnZ_M1_b10 - lnZ_M0, "BF": math.exp(lnZ_M1_b10 - lnZ_M0), "max_logL": float(np.max(ll_M1_b10))},
                "M2_stellar": res_st,
                "M2_popavg": res_pop,
                "M3_gas": res_gas,
                "M4_eccentric": res_ecc,
                "M5_joint_ecc_env": res_j,
                "MPL_free": res_PL,
                "bin_diagnostic": bin_diag,
            }
    return results


# ---------------------------------------------------------------------------
# 4. Exact Eccentricity-vs-Environment Degeneracy & Future-PTA Identifiability
# ---------------------------------------------------------------------------

def compute_ecc_vs_env_identifiability(log10_h2_grid, lMc_lm, phiMc_lm, z_lm, wz_lm, pz_lm, chi_lm,
                                       ecc_cov_table=None):
    """
    For eccentric populations e_0(1 nHz) in [0.55, 0.90], find the closest circular
    environmental hardening model (A', f_env') minimizing chi^2 on PTA grid f_k = k/T_obs
    (f_k <= 30 nHz) across T_obs in [10.3, 16.03, 20, 25, 30, 40] yr!
    Computes:
      (a) Measurement-noise-only minimum fractional strain precision sigma_ln_hc required for 3-sigma (Delta_chi2 = 9).
      (b) Exact per-T circular compound-Poisson FFT cosmic-variance ceiling (no sqrt(T/16.03) approximation!).
      (c) Realistic future PTA (5% measurement noise + exact per-T circular CV).
      (d) When ecc_cov_table[(Tyr, e0)] is provided (at T=16.03 yr and T=30.0 yr), BOTH exact eccentric
          diagonal CV and exact eccentric full-covariance Sigma_ecc^{-1} (with and without 5% meas. noise)!
    """
    e_vals = [0.55, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90]
    T_vals = [10.3, 16.03, 20.0, 25.0, 30.0, 40.0]
    table = {}
    for Tyr in T_vals:
        Ts = Tyr * YEAR_S
        n_f = int(math.floor(30.0e-9 * Ts))
        fk = np.arange(1, n_f + 1, dtype=float) / Ts
        # Exact per-T circular compound-Poisson FFT sigma_ln_hc(f_k; T) on every exact PTA bin!
        sig_cv = np.array([
            invert_compound_poisson_fft(
                log10_h2_grid,
                compute_luminosity_function_dNdlog10h2(fv, Ts, lMc_lm, phiMc_lm, z_lm, wz_lm, pz_lm, chi_lm, log10_h2_grid),
                n_fft=32768, max_x_factor=120.0,
            )["sigma_ln_hc_cv"]
            for fv in fk
        ])
        rows = []
        for e0 in e_vals:
            S_ecc = eccentric_env_strain_ratio_sq(fk, e_ref=e0, f_ref_hz=1.0e-9, n_max=800)
            y_ecc = 0.5 * np.log(np.maximum(S_ecc, 1e-30))  # ln(h_c / h_{c,circ})

            def fit_best_env_diag(kappa, weights):
                def obj(params):
                    dlnA, log10_fe = params
                    if log10_fe < -2.0 or log10_fe > 2.0:
                        return 1e12
                    S_env = env_hardening_ratio_sq(fk, (10.0**log10_fe) * 1.0e-9, kappa)
                    y_env = dlnA + 0.5 * np.log(S_env)
                    return float(np.sum(weights * ((y_ecc - y_env)**2)))
                best = None
                for init_fe in [-0.5, 0.0, 0.5, 1.0]:
                    r = minimize(obj, x0=[0.0, init_fe], method="Nelder-Mead", options={"xatol": 1e-6, "fatol": 1e-10})
                    if best is None or r.fun < best.fun:
                        best = r
                return best.fun, float(best.x[0]), 10.0**float(best.x[1])

            def fit_best_env_fullcov(kappa, cov_mat):
                prec = np.linalg.inv(cov_mat)
                def obj(params):
                    dlnA, log10_fe = params
                    if log10_fe < -2.0 or log10_fe > 2.0:
                        return 1e12
                    S_env = env_hardening_ratio_sq(fk, (10.0**log10_fe) * 1.0e-9, kappa)
                    res = y_ecc - (dlnA + 0.5 * np.log(S_env))
                    return float(res @ prec @ res)
                best = None
                for init_fe in [-0.5, 0.0, 0.5, 1.0]:
                    r = minimize(obj, x0=[0.0, init_fe], method="Nelder-Mead", options={"xatol": 1e-6, "fatol": 1e-10})
                    if best is None or r.fun < best.fun:
                        best = r
                return best.fun

            # (a) Unit-weight (equal fractional precision sigma_ln_hc across bins) -> Delta_chi2 = sse / sigma_ln_hc^2
            sse_st, dlnA_st, fe_st = fit_best_env_diag(10.0 / 3.0, np.ones(n_f))
            sse_gs, dlnA_gs, fe_gs = fit_best_env_diag(8.0 / 3.0, np.ones(n_f))
            sse_min = min(sse_st, sse_gs)
            sig_req_3sig = math.sqrt(sse_min / 9.0)

            # (b) Exact per-T circular CV ceiling (zero PTA measurement noise)
            w_cv = 1.0 / (sig_cv**2)
            chi2_cv_min = min(fit_best_env_diag(10.0 / 3.0, w_cv)[0], fit_best_env_diag(8.0 / 3.0, w_cv)[0])

            # (c) Realistic future PTA (5% measurement noise + exact per-T circular CV)
            w_fut = 1.0 / (0.05**2 + sig_cv**2)
            chi2_fut = min(fit_best_env_diag(10.0 / 3.0, w_fut)[0], fit_best_env_diag(8.0 / 3.0, w_fut)[0])

            # Max pointwise fractional bump residual vs best circular stellar model
            S_st_fit = env_hardening_ratio_sq(fk, fe_st * 1.0e-9, 10.0 / 3.0)
            max_frac_resid = float(np.max(np.abs(np.exp(y_ecc - (dlnA_st + 0.5 * np.log(S_st_fit))) - 1.0)))

            row = {
                "e0": e0, "n_bins": n_f,
                "best_fenv_stellar_nHz": fe_st, "best_fenv_gas_nHz": fe_gs,
                "sse_min_ln_hc": sse_min,
                "max_frac_strain_resid": max_frac_resid,
                "sigma_ln_hc_req_3sig_meas_only": sig_req_3sig,
                "snr_bin_req_3sig_meas_only": 1.0 / max(sig_req_3sig, 1e-12),
                "max_chi2_cv_only": chi2_cv_min,
                "max_sigma_cv_only": math.sqrt(max(chi2_cv_min, 0.0)),
                "chi2_5pct_plus_cv": chi2_fut,
                "sigma_5pct_plus_cv": math.sqrt(max(chi2_fut, 0.0)),
            }

            # (d) Exact eccentric diagonal & full-covariance Sigma_ecc^{-1} (when available)
            if ecc_cov_table is not None and (Tyr, e0) in ecc_cov_table:
                cov_ecc = np.asarray(ecc_cov_table[(Tyr, e0)], dtype=float)
                if cov_ecc.shape[0] == n_f:
                    var_ecc = np.diag(cov_ecc)
                    w_ed = 1.0 / var_ecc
                    chi2_ed = min(fit_best_env_diag(10.0 / 3.0, w_ed)[0], fit_best_env_diag(8.0 / 3.0, w_ed)[0])
                    w_ed5 = 1.0 / (0.05**2 + var_ecc)
                    chi2_ed5 = min(fit_best_env_diag(10.0 / 3.0, w_ed5)[0], fit_best_env_diag(8.0 / 3.0, w_ed5)[0])
                    chi2_ef = min(fit_best_env_fullcov(10.0 / 3.0, cov_ecc), fit_best_env_fullcov(8.0 / 3.0, cov_ecc))
                    cov_ecc5 = cov_ecc + (0.05**2) * np.eye(n_f)
                    chi2_ef5 = min(fit_best_env_fullcov(10.0 / 3.0, cov_ecc5), fit_best_env_fullcov(8.0 / 3.0, cov_ecc5))
                    row["ecc_diag_sigma_cv_only"] = math.sqrt(max(chi2_ed, 0.0))
                    row["ecc_diag_sigma_5pct_plus_cv"] = math.sqrt(max(chi2_ed5, 0.0))
                    row["ecc_fullcov_sigma_cv_only"] = math.sqrt(max(chi2_ef, 0.0))
                    row["ecc_fullcov_sigma_5pct_plus_cv"] = math.sqrt(max(chi2_ef5, 0.0))
            rows.append(row)
        table[f"T_{Tyr:.1f}yr"] = rows
    return table


def make_summary_figure(leak_res, phys_res, bayes_res, disc_lm24, ecc_corr_075, ident_res, datasets):
    fig, axes = plt.subplots(2, 2, figsize=(13.0, 10.2), dpi=160)

    # Panel (a): Sign-Reversing Spectral-Leakage Bifurcation + Physical Turnover Amplification
    ax = axes[0, 0]
    for lbl, col, mk in [("EPTA_DR2new_10yr", "#d62728", "o"), ("NG15_16yr_14f", "#1f77b4", "s"), ("NG15_16yr_5f", "#2ca02c", "^")]:
        rows = leak_res["ir_cutoff_bifurcation"][lbl]
        xs = [r["f_min_T"] for r in rows]
        ys = [r["delta_gamma"] for r in rows]
        ax.plot(xs, ys, marker=mk, lw=2.0, color=col, label=f"{lbl} (exact G-proj KL)")
    ax.axhline(0.0, color="k", ls="--", lw=1.1)
    ax.axvspan(0.0, 0.30, color="#2ca02c", alpha=0.08, label=r"Regime I: unbroken ($\Delta\gamma > 0$)")
    ax.axvspan(0.50, 1.0, color="#d62728", alpha=0.08, label=r"Regime II: IR-cutoff ($\Delta\gamma < 0$)")
    ax.annotate("Naive periodogram:\n$\\Delta\\gamma = -2.35$", xy=(0.12, -0.55), fontsize=8.5,
                bbox=dict(boxstyle="round,pad=0.3", fc="#fff3cd", ec="#cc9900"))
    ax.set_xlabel(r"Infrared cutoff ratio $x_{\rm IR} = f_{\min} T_{\rm obs}$", fontsize=11)
    ax.set_ylabel(r"Exact KL slope bias $\Delta\gamma_{\rm leak} = \hat{\gamma}_{\rm KL} - 13/3$", fontsize=11)
    ax.set_title("(a) Sign-Reversing Spectral-Leakage Bifurcation in Enterprise", fontsize=11.2, fontweight="bold")
    ax.set_xlim(0.0, 1.03); ax.set_ylim(-0.90, 0.15); ax.grid(alpha=0.3); ax.legend(fontsize=8.0, loc="lower left")

    # Panel (b): Real NG15 DMX vs DMGP Free Spectrum + Physical Spectral Shapes
    ax = axes[0, 1]
    f_d, T_s, lrho, pdf_dm, med_dm, std_dm = datasets["NG15_HD_DMGP"]
    _, _, _, pdf_pu, med_pu, std_pu = datasets["NG15_HD_pure"]
    fk = f_d[:14]
    conv = 12.0 * (math.pi**2) * (fk**3) * T_s
    hc_dm = (10.0**med_dm[:14]) * np.sqrt(conv)
    hc_pu = (10.0**med_pu[:14]) * np.sqrt(conv)
    err_dm = std_dm[:14] * LN10 * hc_dm
    ax.errorbar(fk * 1e9, np.log10(hc_dm), yerr=std_dm[:14], fmt="o", color="#1f77b4", ms=5.5, capsize=2.5, label="NG15 HD-DMGP (CNM-like)")
    ax.scatter(fk * 1e9 * 1.02, np.log10(hc_pu), marker="x", color="#ff7f0e", s=45, label="NG15 HD-pure (DMX)")
    f_plot = np.geomspace(1.5e-9, 32e-9, 200)
    hc_circ = 2.15e-15 * ((f_plot / F_YR)**(-2.0 / 3.0))
    S_st3 = env_hardening_ratio_sq(f_plot, 2.5e-9, 10.0 / 3.0)
    S_e05 = eccentric_env_strain_ratio_sq(f_plot, 0.50, 1e-9, n_max=500)
    S_e07 = eccentric_env_strain_ratio_sq(f_plot, 0.70, 1e-9, n_max=600)
    ax.plot(f_plot * 1e9, np.log10(hc_circ), "k--", lw=1.6, label=r"Pure circular $\gamma=13/3$ ($A=2.15\times10^{-15}$)")
    ax.plot(f_plot * 1e9, np.log10(hc_circ * np.sqrt(S_st3)), color="#2ca02c", lw=2.0, label=r"Stellar hardening ($f_{\rm env}=2.5\,$nHz)")
    ax.plot(f_plot * 1e9, np.log10(hc_circ * np.sqrt(S_e05)), color="#9467bd", lw=1.7, ls=":", label=r"Moderate ecc $e_0=0.50$ (STEEPENS!)")
    ax.plot(f_plot * 1e9, np.log10(hc_circ * np.sqrt(S_e07)), color="#d62728", lw=2.0, label=r"High ecc $e_0=0.70$ (harmonic bump)")
    ax.annotate("J1713+0747\nchromatic artifact", xy=(15.8, -13.92), xytext=(17.5, -13.85),
                arrowprops=dict(arrowstyle="->", color="#cc5500"), fontsize=8.0, color="#cc5500")
    ax.set_xscale("log"); ax.set_xlabel("GW Frequency $f$ [nHz]", fontsize=11)
    ax.set_ylabel(r"$\log_{10} h_c(f)$", fontsize=11)
    ax.set_title("(b) Real NG15 Spectra (DMX vs DMGP) & Physical Models", fontsize=11.2, fontweight="bold")
    ax.set_xlim(1.6, 31.0); ax.set_ylim(-15.1, -13.7); ax.grid(alpha=0.3); ax.legend(fontsize=7.6, loc="lower left")

    # Panel (c): Bayesian Evidence ln BF_{M/M0} DMX vs DMGP (14f & 5f)
    ax = axes[1, 0]
    m_keys = ["M1_disc_LM24", "M2_stellar", "M2_popavg", "M3_gas", "M4_eccentric", "M5_joint_ecc_env", "MPL_free"]
    m_lbls = ["Disc\n(LM24)", "Stellar\n($\\kappa=10/3$)", "Pop-Avg\nStellar", "Gas\n($\\kappa=8/3$)", "Eccentric\n($e_0$)", "Joint\nEcc+Env", "Free PL\n($\\gamma$)"]
    x = np.arange(len(m_keys))
    w = 0.26
    vals_pu14 = [bayes_res["NG15_HD_pure_14f"][k]["lnBF"] for k in m_keys]
    vals_mp14 = [bayes_res["NG15_HD_MPDP_14f"][k]["lnBF"] for k in m_keys]
    vals_dm14 = [bayes_res["NG15_HD_DMGP_14f"][k]["lnBF"] for k in m_keys]
    ax.bar(x - w, vals_pu14, w, color="#ff7f0e", alpha=0.85, label="NG15 HD-pure 14f (DMX)")
    ax.bar(x, vals_mp14, w, color="#2ca02c", alpha=0.85, label="NG15 HD+MP+DP 14f (DMX)")
    ax.bar(x + w, vals_dm14, w, color="#1f77b4", alpha=0.90, label="NG15 HD-DMGP 14f (CNM-like)")
    ax.axhline(0.0, color="k", lw=1.0)
    ax.axhline(math.log(3.0), color="gray", ls="--", lw=1.0, label="Substantial evidence (BF=3)")
    ax.axhline(math.log(10.0), color="red", ls=":", lw=1.1, label="Strong evidence (BF=10)")
    ax.set_xticks(x); ax.set_xticklabels(m_lbls, fontsize=8.5)
    ax.set_ylim(-0.85, 4.75)
    ax.set_ylabel(r"$\ln\,\mathrm{BF}_{M/M_0}$ (vs pure circular $\gamma=13/3$)", fontsize=10.5)
    ax.set_title("(c) Marginalized Evidence Collapse: DMX $\\to$ Chromatic GP", fontsize=11.2, fontweight="bold")
    ax.grid(axis="y", alpha=0.3); ax.legend(fontsize=7.6, loc="upper left", ncol=2)

    # Panel (d): Future-PTA Eccentricity vs Environment Identifiability (Exact per-T CV!)
    ax = axes[1, 1]
    Ts = [10.3, 16.03, 20.0, 25.0, 30.0, 40.0]
    for e0, col, mk in [(0.65, "#2ca02c", "^"), (0.70, "#1f77b4", "o"), (0.75, "#ff7f0e", "v"), (0.80, "#d62728", "s"), (0.85, "#9467bd", "D")]:
        sig_cv_only = []
        sig_5pct = []
        for Tyr in Ts:
            row = [r for r in ident_res[f"T_{Tyr:.1f}yr"] if abs(r["e0"] - e0) < 1e-6][0]
            sig_cv_only.append(row["max_sigma_cv_only"])
            sig_5pct.append(row["sigma_5pct_plus_cv"])
        ax.plot(Ts, sig_cv_only, marker=mk, lw=1.9, color=col, label=rf"$e_0={e0:.2f}$ (exact CV ceiling)")
        ax.plot(Ts, sig_5pct, marker=mk, lw=1.2, ls="--", color=col, alpha=0.7)
    ax.axhline(3.0, color="k", ls="-.", lw=1.3, label=r"$3\sigma$ identifiability ($\Delta\chi^2=9$)")
    ax.axvline(16.03, color="gray", ls=":", lw=1.2)
    ax.text(16.3, 0.35, "NG15\n(16 yr)", fontsize=8.0, color="gray")
    ax.axvline(30.0, color="gray", ls=":", lw=1.2)
    ax.text(30.3, 0.35, "IPTA/SKA\n(30 yr)", fontsize=8.0, color="gray")
    ax.set_xlabel(r"Observing baseline $T_{\rm obs}$ [yr]", fontsize=11)
    ax.set_ylabel(r"Eccentricity vs environment $\sqrt{\Delta\chi^2}$ [$\sigma$]", fontsize=11)
    ax.set_title("(d) Future-PTA Identifiability (Exact per-$T$ CV; Dash: 5% Meas.)", fontsize=10.8, fontweight="bold")
    ax.set_xlim(9.5, 41.0); ax.set_ylim(0.0, 6.4); ax.grid(alpha=0.3); ax.legend(fontsize=7.2, loc="upper left")

    plt.tight_layout()
    plt.savefig(BASE_DIR / "pc003180_summary.png", dpi=160)
    plt.close(fig)


def run():
    # Load all 3 real public NG15 KDE datasets
    datasets = {
        "NG15_HD_pure": load_ng15_kde_dataset("ng15_hd_pure"),
        "NG15_HD_MPDP": load_ng15_kde_dataset("ng15_hd"),
        "NG15_HD_DMGP": load_ng15_kde_dataset("ng15_hd_dmgp"),
    }
    freqs, T_obs_s, _, _, _, std_dmgp = datasets["NG15_HD_DMGP"]
    inv_var_w14 = 1.0 / ((2.0 * std_dmgp[:14])**2)  # weights on log10(rho^2) = 2 * log10(rho)

    # Build exact local BHMFs for discreteness modeling
    lM_lm, phi_lm = build_lm24_bhmf_simple(n_M=1000)
    lM_b10 = np.linspace(5.0, 12.5, 1000)
    phi_b10 = build_b10_mm13_bhmf(lM_b10)
    lMc_lm, phiMc_lm = compute_chirp_mass_function(lM_lm, phi_lm, q_kernel="LM24")
    lMc_b10, phiMc_b10 = compute_chirp_mass_function(lM_b10, phi_b10, q_kernel="SZQ24")
    z_lm, wz_lm, pz_lm, chi_lm = build_redshift_grid("LM24", n_z=96)
    z_sz, wz_sz, pz_sz, chi_sz = build_redshift_grid("SZQ24", n_z=96)

    # Normalize B10+MM13 to A_1yr = 2.10e-15 so we test its pure discreteness shape at the observed amplitude!
    log10_h2_grid = np.linspace(-46.0, -22.0, 1200)
    dN_b10_f1 = compute_luminosity_function_dNdlog10h2(freqs[0], T_obs_s, lMc_b10, phiMc_b10, z_sz, wz_sz, pz_sz, chi_sz, log10_h2_grid)
    A_b10_raw = math.sqrt(float(np.trapezoid((10.0**log10_h2_grid) * dN_b10_f1, log10_h2_grid))) * ((freqs[0] / F_YR)**(2.0 / 3.0))
    phiMc_b10_norm = phiMc_b10 * ((2.10e-15 / A_b10_raw)**2)

    # Also build an extreme heavy-tail control (LM24 shifted up by +0.64 dex to M_peak^GW = 10^10.0 M_sun, normalized to 2.1e-15)
    phiMc_heavy = np.interp(lMc_lm - 0.64, lMc_lm, phiMc_lm, left=0.0, right=0.0)
    dN_hv_f1 = compute_luminosity_function_dNdlog10h2(freqs[0], T_obs_s, lMc_lm, phiMc_heavy, z_lm, wz_lm, pz_lm, chi_lm, log10_h2_grid)
    A_hv_raw = math.sqrt(float(np.trapezoid((10.0**log10_h2_grid) * dN_hv_f1, log10_h2_grid))) * ((freqs[0] / F_YR)**(2.0 / 3.0))
    phiMc_heavy *= (2.10e-15 / A_hv_raw)**2

    print("=== 1. EXACT COMPOUND-POISSON FFT PDFs & PER-BIN COSMIC VARIANCE (LM24 & B10) ===")
    bin_pdfs_lm24 = [
        invert_compound_poisson_fft(log10_h2_grid, compute_luminosity_function_dNdlog10h2(
            freqs[k], T_obs_s, lMc_lm, phiMc_lm, z_lm, wz_lm, pz_lm, chi_lm, log10_h2_grid), n_fft=32768)
        for k in range(14)
    ]
    bin_pdfs_b10 = [
        invert_compound_poisson_fft(log10_h2_grid, compute_luminosity_function_dNdlog10h2(
            freqs[k], T_obs_s, lMc_b10, phiMc_b10_norm, z_sz, wz_sz, pz_sz, chi_sz, log10_h2_grid), n_fft=32768)
        for k in range(14)
    ]
    cv_lm24_14 = np.array([b["sigma_ln_hc_cv"] for b in bin_pdfs_lm24])
    print("  LM24 per-bin cosmic variance sigma(ln h_c) bins 1,2,5,8,14: " +
          ", ".join(f"k={k+1}({freqs[k]*1e9:.1f}nHz):{cv_lm24_14[k]:.3f}" for k in [0, 1, 4, 7, 13]))

    # 2. 4-Level MC Convergence Table for Circular Finite-Population Slope Bias
    print("\n=== 2. FINITE-POPULATION DISCRETENESS SLOPE BIAS & COSMIC VARIANCE (MC CONVERGENCE) ===")
    disc_conv = []
    for n_r in [2500, 5000, 10000, 20000]:
        sim = simulate_circular_discreteness_slopes(freqs, T_obs_s, lMc_lm, phiMc_lm, z_lm, wz_lm, pz_lm, chi_lm, inv_var_w14, n_real=n_r, seed=202601)
        disc_conv.append({"n_real": n_r, "w5f": sim["weighted_5f"], "w14f": sim["weighted_14f"]})
        print(f"  LM24 N_real={n_r:5d}: 5f med={sim['weighted_5f']['med_gamma']:.4f} (d_g={sim['weighted_5f']['delta_gamma_med']:+.4f}, std={sim['weighted_5f']['std_gamma']:.4f}) | 14f med={sim['weighted_14f']['med_gamma']:.4f} (d_g={sim['weighted_14f']['delta_gamma_med']:+.4f}, std={sim['weighted_14f']['std_gamma']:.4f})")
    disc_lm24 = sim  # N_real = 20000
    disc_b10 = simulate_circular_discreteness_slopes(freqs, T_obs_s, lMc_b10, phiMc_b10_norm, z_sz, wz_sz, pz_sz, chi_sz, inv_var_w14, n_real=20000, seed=202603)
    disc_heavy = simulate_circular_discreteness_slopes(freqs, T_obs_s, lMc_lm, phiMc_heavy, z_lm, wz_lm, pz_lm, chi_lm, inv_var_w14, n_real=20000, seed=202604)
    for lbl, d in [("LM24 (Mpk=9.36)", disc_lm24), ("B10+MM13 (9.53)", disc_b10), ("Heavy (10.00)", disc_heavy)]:
        w5, w14 = d["weighted_5f"], d["weighted_14f"]
        print(f"  {lbl:17s} (20k): 5f d_g={w5['delta_gamma_med']:+.3f} +/- {w5['std_gamma']:.3f} (P<=3.51:{w5['P_le_3.51']:.3f}) | 14f d_g={w14['delta_gamma_med']:+.3f} +/- {w14['std_gamma']:.3f} (P<=3.51:{w14['P_le_3.51']:.3f})")

    # 3. Cross-Frequency Harmonic-Correlated Eccentric Population Simulation (with cut_frac convergence & exact covariance!)
    print("\n=== 3. ECCENTRIC CROSS-FREQUENCY HARMONIC CORRELATIONS (LM24, CONTINUOUS f_orb, n_max=800) ===")
    ecc_corr_results = {}
    ecc_cov_table = {}
    n_f_16 = int(math.floor(30.0e-9 * 16.03 * YEAR_S))
    fk_16_full = np.arange(1, n_f_16 + 1, dtype=float) / (16.03 * YEAR_S)
    n_f_30 = int(math.floor(30.0e-9 * 30.0 * YEAR_S))
    fk_30_full = np.arange(1, n_f_30 + 1, dtype=float) / (30.0 * YEAR_S)
    for e0 in [0.70, 0.75, 0.80, 0.85]:
        ec_hi = simulate_eccentric_harmonic_correlations(freqs, T_obs_s, lMc_lm, phiMc_lm, z_lm, wz_lm, pz_lm, chi_lm, e0_at_1nHz=e0, n_real=2000, cut_frac=2.0e-3, seed=202610, n_bins=14)
        ec_4k = simulate_eccentric_harmonic_correlations(freqs, T_obs_s, lMc_lm, phiMc_lm, z_lm, wz_lm, pz_lm, chi_lm, e0_at_1nHz=e0, n_real=4000, cut_frac=1.0e-3, seed=202610, n_bins=14)
        ec_4k["conv_cut2e3_r12"] = ec_hi["corr_bin1_bin2"]
        ec_4k["conv_cut2e3_max_offdiag"] = ec_hi["max_offdiag_corr"]
        if abs(e0 - 0.75) < 1e-6:
            ec_5e4 = simulate_eccentric_harmonic_correlations(freqs, T_obs_s, lMc_lm, phiMc_lm, z_lm, wz_lm, pz_lm, chi_lm, e0_at_1nHz=e0, n_real=3000, cut_frac=5.0e-4, seed=202610, n_bins=14)
            ec_4k["conv_cut5e4_r12"] = ec_5e4["corr_bin1_bin2"]
            ec_4k["conv_cut5e4_r23"] = ec_5e4["corr_bin2_bin3"]
            ec_4k["conv_cut5e4_max_offdiag"] = ec_5e4["max_offdiag_corr"]
        ecc_corr_results[f"e0_{e0:.2f}"] = ec_4k
        # Exact n_f(30 nHz) eccentric covariance at T=16.03 yr (15 bins) and T=30.0 yr (28 bins)
        ec_16_cov = simulate_eccentric_harmonic_correlations(fk_16_full, 16.03 * YEAR_S, lMc_lm, phiMc_lm, z_lm, wz_lm, pz_lm, chi_lm, e0_at_1nHz=e0, n_real=4000, cut_frac=1.0e-3, seed=202611, n_bins=n_f_16)
        ec_30_cov = simulate_eccentric_harmonic_correlations(fk_30_full, 30.0 * YEAR_S, lMc_lm, phiMc_lm, z_lm, wz_lm, pz_lm, chi_lm, e0_at_1nHz=e0, n_real=4000, cut_frac=1.0e-3, seed=202612, n_bins=n_f_30)
        ecc_cov_table[(16.03, e0)] = ec_16_cov["cov_ln_hc_ecc"]
        ecc_cov_table[(30.0, e0)] = ec_30_cov["cov_ln_hc_ecc"]
        extra_s = f", cut5e-4:{ec_4k['conv_cut5e4_r12']:.3f}" if "conv_cut5e4_r12" in ec_4k else ""
        print(f"  e0={e0:.2f} (N_loud={ec_4k['N_loud_mean']:.0f}): mean err med/max={ec_4k['med_rel_mean_err']:.4f}/{ec_4k['max_rel_mean_err']:.4f} | r(1,2)={ec_4k['corr_bin1_bin2']:.3f} (cut2e-3:{ec_hi['corr_bin1_bin2']:.3f}{extra_s}), r(2,3)={ec_4k['corr_bin2_bin3']:.3f}, r(3,4)={ec_4k['corr_bin3_bin4']:.3f}, highf_adj={ec_4k['mean_adj_corr_highf_bins8_13']:.3f}")

    # 4. Exact Marginalized Bayesian Model Comparison + 3-Level Quadrature Convergence
    print("\n=== 4. BAYESIAN QUADRATURE CONVERGENCE CHECK (NG15_HD_DMGP 14f, N_q = 32 -> 64 -> 128) ===")
    quad_conv = []
    for nq in [32, 64, 128]:
        b_chk = run_bayesian_model_comparison({"NG15_HD_DMGP": datasets["NG15_HD_DMGP"]}, bin_pdfs_lm24, bin_pdfs_b10, lM_lm, phi_lm, n_q=nq, include_joint=False)["NG15_HD_DMGP_14f"]
        quad_conv.append({
            "n_q": nq,
            "lnZ_M0": b_chk["M0_circ"]["lnZ"],
            "lnBF_stellar": b_chk["M2_stellar"]["lnBF"],
            "lnBF_ecc": b_chk["M4_eccentric"]["lnBF"],
            "lnBF_PL": b_chk["MPL_free"]["lnBF"],
        })
        print(f"  N_q={nq:3d}: lnZ(M0)={b_chk['M0_circ']['lnZ']:.6f}, lnBF(st)={b_chk['M2_stellar']['lnBF']:+.6f}, lnBF(ecc)={b_chk['M4_eccentric']['lnBF']:+.6f}, lnBF(PL)={b_chk['MPL_free']['lnBF']:+.6f}")

    print("\n=== 5. REAL-DATA NG15 BAYESIAN MODEL COMPARISON (ALL 3 DATASETS x 5f/14f, N_q=64) ===")
    bayes_res = run_bayesian_model_comparison(datasets, bin_pdfs_lm24, bin_pdfs_b10, lM_lm, phi_lm, n_q=64)
    for key in ["NG15_HD_pure_5f", "NG15_HD_pure_14f", "NG15_HD_MPDP_14f", "NG15_HD_DMGP_5f", "NG15_HD_DMGP_14f"]:
        r = bayes_res[key]
        print(f"  {key:18s}: lnBF[DiscLM={r['M1_disc_LM24']['lnBF']:+.2f}, St={r['M2_stellar']['lnBF']:+.2f}, Pop={r['M2_popavg']['lnBF']:+.2f}, Gas={r['M3_gas']['lnBF']:+.2f}, Ecc={r['M4_eccentric']['lnBF']:+.2f}, Joint={r['M5_joint_ecc_env']['lnBF']:+.2f}, PL={r['MPL_free']['lnBF']:+.2f}]")
        print(f"      Posteriors: gamma={r['MPL_free']['med']:.2f}[{r['MPL_free']['q16']:.2f},{r['MPL_free']['q84']:.2f}], f_env_st={10**r['M2_stellar']['med']:.2f} nHz (<{10**r['M2_stellar']['q95']:.2f} 95%), e0={r['M4_eccentric']['med']:.2f} (<{r['M4_eccentric']['q95']:.2f} 95%)")

    # 6. Eccentricity vs Environment Identifiability Theorem (Exact per-T circular CV + Exact Eccentric Diag/Full-Cov!)
    print("\n=== 6. ECCENTRICITY vs ENVIRONMENT FUTURE-PTA IDENTIFIABILITY (EXACT PER-T CV & ECCENTRIC COVARIANCE) ===")
    ident_res = compute_ecc_vs_env_identifiability(
        log10_h2_grid, lMc_lm, phiMc_lm, z_lm, wz_lm, pz_lm, chi_lm, ecc_cov_table=ecc_cov_table
    )
    for Tyr in [16.03, 25.0, 30.0, 40.0]:
        rows = ident_res[f"T_{Tyr:.1f}yr"]
        s_str = " | ".join(
            f"e={r['e0']:.2f}: req={r['sigma_ln_hc_req_3sig_meas_only']*100:.1f}%, circCV={r['max_sigma_cv_only']:.2f}s, 5%={r['sigma_5pct_plus_cv']:.2f}s"
            + (f", eccD={r['ecc_diag_sigma_cv_only']:.2f}s, eccF={r['ecc_fullcov_sigma_cv_only']:.2f}s(5%:{r['ecc_fullcov_sigma_5pct_plus_cv']:.2f}s)" if "ecc_fullcov_sigma_cv_only" in r else "")
            for r in rows if r["e0"] in [0.70, 0.75, 0.80, 0.85]
        )
        print(f"  T={Tyr:5.1f} yr: {s_str}")

    # Load Module 1 & 2 JSON outputs to build summary figure
    with open(BASE_DIR / "spectral_leakage_results.json") as f:
        leak_res = json.load(f)
    with open(BASE_DIR / "physical_spectra_results.json") as f:
        phys_res = json.load(f)

    make_summary_figure(leak_res, phys_res, bayes_res, disc_lm24, ecc_corr_results["e0_0.75"], ident_res, datasets)

    out = {
        "lm24_cv_sigma_ln_hc_14f": cv_lm24_14.tolist(),
        "discreteness_mc_convergence": disc_conv,
        "discreteness_models_20k": {
            "LM24_Comb_MM13": {k: v for k, v in disc_lm24.items() if k != "hc2_draws_ratio"},
            "B10_MM13_norm2.1": {k: v for k, v in disc_b10.items() if k != "hc2_draws_ratio"},
            "Heavy_10.0_norm2.1": {k: v for k, v in disc_heavy.items() if k != "hc2_draws_ratio"},
        },
        "eccentric_harmonic_correlations": ecc_corr_results,
        "bayesian_quadrature_convergence": quad_conv,
        "bayesian_model_comparison": bayes_res,
        "ecc_vs_env_identifiability": ident_res,
    }
    with open(BASE_DIR / "unified_attribution_results.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {BASE_DIR / 'unified_attribution_results.json'} and {BASE_DIR / 'pc003180_summary.png'}")
    return out


if __name__ == "__main__":
    run()

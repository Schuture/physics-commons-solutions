#!/usr/bin/env python3
"""PC-004778 (partial): Spectrum-weighted weak-rate equilibrium Y_e^eq(n,t),
dynamical charged-current freeze-out along expanding outflow rays, and
spherical advection-diffusion angular-mixing survival bounds driven by the
real 3D Fornax l=0,1,2 neutrino emission archive (Princeton, 9 spectral +
2 energy-integrated models, t <= 1.04 s post-bounce).

Usage:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 analyze_pc004778.py \
        --data-dir .cache/pc004778/princeton \
        --out-dir .
"""
import argparse
import json
import math
import os
import time
import warnings

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from scipy.special import lpmv
from scipy.stats import spearmanr

import weak_rates as wr

warnings.filterwarnings("ignore", category=RuntimeWarning)

# Explosion outcomes from Burrows et al. (2020, arXiv:1909.04152) & Vartanyan et al. (2019b, arXiv:1906.08787)
MODELS_SPEC = ["9", "10", "12", "13", "14", "15", "19", "25", "60"]
MODELS_ALL = ["9", "10", "11", "12", "13", "14", "15", "16", "19", "25", "60"]
NON_EXPLODING = {"13", "14", "15"}  # fail to explode, spiral-SASI mode (1909.04152, 1906.08787)

LM_LIST = [(l, m) for l in range(3) for m in range(-l, l + 1)]
LM_KEYS = [f"l={l} m={m}" for (l, m) in LM_LIST]


def real_ylm(l, m, theta, phi):
    """Orthonormalized real spherical harmonic matching Princeton spectra_reader_ALL.py.

    Note Condon-Shortley phase in scipy.special.lpmv:
      l=1, m=-1 -> -sqrt(3/(4pi)) sin(theta) sin(phi) = -sqrt(3/(4pi)) y
      l=1, m= 0 -> +sqrt(3/(4pi)) cos(theta)          = +sqrt(3/(4pi)) z
      l=1, m=+1 -> -sqrt(3/(4pi)) sin(theta) cos(phi) = -sqrt(3/(4pi)) x
    """
    if m < 0:
        norm = math.sqrt((2 * l + 1.0) / (2.0 * math.pi) * math.gamma(l + m + 1.0) / math.gamma(l - m + 1.0))
        return norm * lpmv(-m, l, np.cos(theta)) * np.sin(-m * phi)
    elif m == 0:
        norm = math.sqrt((2 * l + 1.0) / (4.0 * math.pi))
        return norm * lpmv(0, l, np.cos(theta)) * np.ones_like(phi)
    else:
        norm = math.sqrt((2 * l + 1.0) / (2.0 * math.pi) * math.gamma(l - m + 1.0) / math.gamma(l + m + 1.0))
        return norm * lpmv(m, l, np.cos(theta)) * np.cos(m * phi)


def make_gl_grid(n_theta=32, n_phi=64):
    """Exact Gauss-Legendre in cos(theta) x uniform phi grid on S^2."""
    x, wx = np.polynomial.legendre.leggauss(n_theta)
    theta_1d = np.arccos(x)  # (n_theta,)
    phi_1d = (np.arange(n_phi) + 0.5) * (2.0 * np.pi / n_phi)
    TH, PH = np.meshgrid(theta_1d, phi_1d, indexing="ij")
    W = np.outer(wx, np.full(n_phi, 2.0 * np.pi / n_phi))
    return TH.ravel(), PH.ravel(), W.ravel()


def make_fibonacci_grid(n_pts=2048):
    """Quasi-uniform equal-area Fibonacci sphere grid for independent cross-check."""
    idx = np.arange(n_pts, dtype=float) + 0.5
    z = 1.0 - 2.0 * idx / n_pts
    theta = np.arccos(np.clip(z, -1.0, 1.0))
    phi = np.mod(2.0 * np.pi * idx / ((1.0 + math.sqrt(5.0)) / 2.0), 2.0 * np.pi)
    w = np.full(n_pts, 4.0 * np.pi / n_pts)
    return theta, phi, w


def build_ylm_matrix(theta, phi, lmax=6):
    """Returns Y of shape (n_modes, n_pix) and list of (l, m)."""
    modes = [(l, m) for l in range(lmax + 1) for m in range(-l, l + 1)]
    Y = np.array([real_ylm(l, m, theta, phi) for (l, m) in modes])
    return Y, modes


def alm_to_dipole_vec_and_amp(a1_m1, a1_0, a1_p1):
    """Convert real SH (l=1: m=-1, 0, +1) coefficients to Cartesian dipole vector
    d = (d_x, d_y, d_z) such that the l=1 field is (3/(4pi))^(1/2) * (d . n_hat),
    Wait: f_{l=1}(n) = sum a_{1m} Y_{1m}(n) = sqrt(3/(4pi)) * (-a11 x - a1,-1 y + a10 z).
    Returns:
      vec_cart: unit-scaled physical dipole vector (-a11, -a1,-1, +a10) * sqrt(3/(4pi)),
                whose norm Delta_1 = sqrt(3/(4pi)) * |a_1| is the HALF peak-to-trough
                amplitude of the l=1 mode (pole = +Delta_1, antipole = -Delta_1).
      a1_norm:  |a_1| = sqrt(a1,-1^2 + a10^2 + a11^2).
    """
    c = math.sqrt(3.0 / (4.0 * math.pi))
    vx = -a1_p1 * c
    vy = -a1_m1 * c
    vz = a1_0 * c
    vec = np.stack([vx, vy, vz], axis=-1)
    a1_norm = np.sqrt(a1_m1 ** 2 + a1_0 ** 2 + a1_p1 ** 2)
    return vec, a1_norm


def smooth_unit_dirs_and_omega(t, vecs, sigma_ms=20.0):
    """Compute Gaussian-smoothed dipole vector, unit axis, and angular drift rate
    omega(t) = |d(n_hat)/dt| [rad/s] (central differences on smoothed unit vector).
    """
    # Resample onto uniform 1 ms grid for consistent kernel width
    tu = np.arange(t[0], t[-1], 0.001)
    if len(tu) < 15:
        return t, np.zeros((len(t), 3)), np.zeros(len(t))
    vs = np.column_stack([np.interp(tu, t, vecs[:, k]) for k in range(3)])
    hw = max(1, int(round(3.0 * sigma_ms)))
    kx = np.arange(-hw, hw + 1, dtype=float)
    ker = np.exp(-0.5 * (kx / sigma_ms) ** 2)
    ker /= ker.sum()
    v_sm = np.column_stack([np.convolve(np.pad(vs[:, k], hw, mode="edge"), ker, mode="valid") for k in range(3)])
    nrm = np.linalg.norm(v_sm, axis=1, keepdims=True)
    u = v_sm / np.maximum(nrm, 1e-30)
    du = np.gradient(u, tu, axis=0)
    omega = np.linalg.norm(du, axis=1)
    return tu, u, omega


def load_lums_dat(data_dir, mass):
    d0 = np.loadtxt(os.path.join(data_dir, "lums", f"lum_{mass}M_inu0.dat"))
    d1 = np.loadtxt(os.path.join(data_dir, "lums", f"lum_{mass}M_inu1.dat"))
    return d0[:, 0], d0[:, 1:10], d1[:, 1:10]


def load_spec_h5(data_dir, mass):
    p = os.path.join(data_dir, "h5", f"lum_spec_{mass}M.h5")
    with h5py.File(p, "r") as f:
        t = np.array(f["nu0"]["g0"].attrs["time"], dtype=float)
        out = {"time": t}
        for sp in ["nu0", "nu1"]:
            eg = np.array(f[sp]["egroup"], dtype=float)
            deg = np.array(f[sp]["degroup"], dtype=float)
            # alm shape: (Nt, 12, 9)
            alm = np.zeros((len(t), 12, 9), dtype=float)
            for gi in range(12):
                grp = f[sp][f"g{gi}"]
                for ki, k in enumerate(LM_KEYS):
                    alm[:, gi, ki] = np.array(grp[k], dtype=float)
            eave = np.zeros((len(t), 9), dtype=float)
            for ki, k in enumerate(LM_KEYS):
                eave[:, ki] = np.array(f[sp]["eave"][k], dtype=float)
            out[sp] = {"egroup": eg, "degroup": deg, "alm": alm, "eave": eave}
    return out


def compute_capture_fields(spec_data, Y9, r_cm=1.0e7, use_wm=True, bin_quad="center", clamp_neg=True):
    """Compute directional capture rates lam_nue(t, pix), lam_nuebar(t, pix) [s^-1]
    at radius r_cm, plus isotropic-mean-energy ablation (luminosity dipole only)
    and negative-flux diagnostics.
    """
    t = spec_data["time"]
    Nt = len(t)
    Npix = Y9.shape[1]
    pref = 1.0e50 / (4.0 * np.pi * (r_cm ** 2) * wr.MEV_TO_ERG)

    lams = {}
    lams_lum_only = {}
    neg_stats = {}
    for sp, wname in [("nu0", "nue"), ("nu1", "nuebar")]:
        eg = spec_data[sp]["egroup"]       # (Nt, 12)
        deg = spec_data[sp]["degroup"]     # (Nt, 12)
        alm = spec_data[sp]["alm"]         # (Nt, 12, 9)

        # Kernel K(t, i) = int_{bin i} sigma(E)/E dE  [cm^2]
        if bin_quad == "center":
            sig = wr.sigma_cc(eg, wname, use_wm=use_wm)
            kern = deg * sig / np.maximum(eg, 1e-30)
        elif bin_quad == "subbin":
            xq, wq = np.polynomial.legendre.leggauss(8)
            E_lo, E_hi = wr.geometric_bin_edges(eg, deg)
            E_lo = np.maximum(1e-6, E_lo)
            E_sub = 0.5 * (E_hi - E_lo)[:, :, None] * xq + 0.5 * (E_hi + E_lo)[:, :, None]
            sig_sub = wr.sigma_cc(E_sub, wname, use_wm=use_wm)
            kern = 0.5 * deg * np.sum(wq * sig_sub / E_sub, axis=-1)
        else:
            raise ValueError(bin_quad)

        # Integrated SH coefficients of lambda: A_lam(t, 9) = pref * sum_i kern(t,i) * alm(t,i,9)
        # Note: if clamp_neg=False, exact linearity means lam = A_lam @ Y9.
        # To check negative reconstructed bin intensities, reconstruct full bin fluxes on sphere in chunks.
        A_lam_lin = pref * np.einsum("ti,tik->tk", kern, alm)
        # Also compute luminosity-only ablation: keep each pixel's spectral shape equal to monopole shape,
        # scaled by pixel's energy-integrated luminosity ratio L(n)/<L>
        L_alm = np.einsum("ti,tik->tk", deg, alm)  # (Nt, 9)
        L_pix = L_alm @ Y9                         # (Nt, Npix)
        L_mean = L_alm[:, 0:1] / math.sqrt(4.0 * math.pi)
        scale_L = np.maximum(L_pix, 0.0) / np.maximum(L_mean, 1e-30)
        lam_mono = A_lam_lin[:, 0:1] / math.sqrt(4.0 * math.pi)
        lams_lum_only[sp] = lam_mono * scale_L

        if not clamp_neg:
            lams[sp] = np.maximum(A_lam_lin @ Y9, 0.0)
            neg_stats[sp] = {"frac_neg_pix_bins": float(np.mean((A_lam_lin @ Y9) < 0.0)), "max_rel_neg": 0.0}
        else:
            # Reconstruct spectral bins in chunks of 100 timesteps to avoid big memory
            lam_out = np.zeros((Nt, Npix), dtype=float)
            n_neg_tot = 0
            n_tot = 0
            max_rel_neg = 0.0
            for i0 in range(0, Nt, 100):
                i1 = min(Nt, i0 + 100)
                # flux_bin shape: (chunk, 12, Npix)
                fb = np.einsum("tik,kp->tip", alm[i0:i1], Y9)
                neg_mask = fb < 0.0
                n_neg_tot += int(neg_mask.sum())
                n_tot += fb.size
                if neg_mask.any():
                    # Check relative magnitude in rate contribution at t > 0.1 s
                    fb_neg = np.where(neg_mask, -fb, 0.0)
                    r_neg = pref * np.einsum("ti,tip->tp", kern[i0:i1], fb_neg)
                    r_tot = np.maximum(pref * np.einsum("ti,tip->tp", kern[i0:i1], np.maximum(fb, 0.0)), 1e-30)
                    t_mask = t[i0:i1] > 0.10
                    if t_mask.any():
                        max_rel_neg = max(max_rel_neg, float((r_neg[t_mask] / r_tot[t_mask]).max()))
                fb_c = np.maximum(fb, 0.0)
                lam_out[i0:i1] = pref * np.einsum("ti,tip->tp", kern[i0:i1], fb_c)
            lams[sp] = lam_out
            neg_stats[sp] = {
                "frac_neg_pix_bins": n_neg_tot / max(n_tot, 1),
                "max_rel_neg_t_gt_0p1s": max_rel_neg,
            }
    return lams, lams_lum_only, neg_stats


def build_entropy_spline(s_target, Ye=0.5, lrho_min=-1.0, lrho_max=10.5, n_pts=120):
    """Precompute accurate 1D CubicSpline log10(rho) -> T [MeV] at fixed entropy s_target."""
    lrhos = np.linspace(lrho_min, lrho_max, n_pts)
    Ts = np.array([wr.solve_T_from_s_rho(s_target, 10.0 ** lr, Ye) for lr in lrhos])
    spl = CubicSpline(lrhos, np.log10(Ts))
    # Self-check midpoints
    test_lr = np.array([2.5, 5.5, 7.5])
    max_err = max(abs(wr.entropy_per_baryon(10.0 ** float(spl(lr)), 10.0 ** lr, Ye) - s_target) for lr in test_lr)
    return spl, max_err


def build_lepton_rate_spline(s_target, Ye_ref=0.5, use_wm=False, lrho_min=1.0, lrho_max=10.0, n_pts=80):
    """Precompute 1D splines of log10(lam_em_p) and log10(lam_ep_n) vs log10(rho)
    along the adiabat s(T, rho, Ye_ref) = s_target.
    (Because T^5 scaling dominates over weak Ye dependence of eta_e in high-s winds;
    we also verify against direct ODE evaluation on test rays in convergence checks.)
    """
    lrhos = np.linspace(lrho_min, lrho_max, n_pts)
    lem = np.zeros(n_pts)
    lep = np.zeros(n_pts)
    Ts = np.zeros(n_pts)
    for idx, lr in enumerate(lrhos):
        rho = 10.0 ** lr
        T = wr.solve_T_from_s_rho(s_target, rho, Ye_ref)
        Ts[idx] = T
        a, b = wr.lepton_capture_rates(T, rho, Ye_ref, use_wm=use_wm)
        lem[idx] = max(a, 1e-30)
        lep[idx] = max(b, 1e-30)
    return (
        CubicSpline(lrhos, np.log10(Ts)),
        CubicSpline(lrhos, np.log10(lem)),
        CubicSpline(lrhos, np.log10(lep)),
    )


def saha_alpha_vec(T, rho, Ye):
    """Cancellation-free vectorized 3-species (n, p, alpha) Saha NSE mass fractions.

    Solves directly for minority free-nucleon fraction u = min(X_n, X_p) >= 0:
      K * u^2 * (u + dY)^2 = 2 * (y - u),  y = min(Ye, 1-Ye), dY = 1 - 2y >= 0.
    Eliminates catastrophic cancellation in X_n = 1 - Ye - X_alpha/2 at large K,
    giving full float64 relative precision on BOTH X_n and X_p with zero lookup table.
    """
    Ye_c = np.clip(Ye, 1e-6, 1.0 - 1e-6)
    n_b = rho / wr.M_U_G
    lam_N3 = (2.0 * np.pi * wr.HBAR_C ** 2 / (wr.M_N_AVG * T)) ** 1.5
    log_K = np.log(2.0) + 3.0 * np.log(max(n_b * lam_N3, 1e-300)) + wr.B_ALPHA / T
    y = np.minimum(Ye_c, 1.0 - Ye_c)
    dY = 1.0 - 2.0 * y
    if log_K < -40.0:
        return 1.0 - Ye_c, Ye_c, np.zeros_like(Ye_c)
    if log_K > 600.0:
        # u <= exp(-299) ~ 1e-130
        u = np.zeros_like(y)
        Xn = np.where(Ye_c <= 0.5, dY, 0.0)
        Xp = np.where(Ye_c <= 0.5, 0.0, dY)
        return Xn, Xp, 2.0 * y

    # Contractive fixed-point/quadratic map for large log_K (> 12): u*(u+dY) = sqrt(2*(y-u)/K)
    # converges super-linearly to machine precision in <= 4 iterations!
    if log_K > 12.0:
        half_log_2_over_K = 0.5 * (math.log(2.0) - log_K)
        scale_r = math.exp(half_log_2_over_K)
        r = scale_r * np.sqrt(y)
        u = np.where(dY > 0.0, 2.0 * r / (dY + np.sqrt(dY * dY + 4.0 * r)), np.sqrt(r))
        for _ in range(4):
            r = scale_r * np.sqrt(np.maximum(y - u, 0.0))
            u = np.where(dY > 0.0, 2.0 * r / (dY + np.sqrt(dY * dY + 4.0 * r)), np.sqrt(r))
    else:
        # Moderate K: monotonic Newton on u in [0, y] using exact small-u / large-u seed
        K = math.exp(log_K)
        r = np.sqrt(2.0 * y / K)
        u = np.minimum(y, np.where(dY > 0.0, 2.0 * r / (dY + np.sqrt(dY * dY + 4.0 * r)), np.sqrt(r)))
        # Solve h(u) = K * u^2 * (u + dY)^2 + 2 u - 2 y = 0 (strictly increasing & convex on [0, y]!)
        for _ in range(7):
            s = u * (u + dY)
            h = K * s * s + 2.0 * u - 2.0 * y
            dh = 2.0 * K * s * (2.0 * u + dY) + 2.0
            u = np.clip(u - h / dh, 0.0, y)
    Xa = 2.0 * (y - u)
    Xn = np.where(Ye_c <= 0.5, u + dY, u)
    Xp = np.where(Ye_c <= 0.5, u, u + dY)
    return Xn, Xp, Xa


def wind_trajectory(dt_rel, r0_cm, tau_exp, mode="exp_coast"):
    """Compute r(t) [cm] and rho_ratio = rho(t)/rho0 for a wind fluid element.

    exp_coast: exponential acceleration r = r0 exp(dt/tau_exp) until r = 3 r0,
               then constant-velocity coasting at v_c = 3 r0 / tau_exp,
               with steady-wind rho ~ 1/(r^2 v) (smoothly continuous at r=3 r0!).
    linear:    homologous linear coasting r = r0 (1 + dt/tau_exp), rho ~ r^-3.
    """
    dt = np.maximum(dt_rel, 0.0)
    if mode == "exp_coast":
        t_sw = math.log(3.0) * tau_exp
        r_sw = 3.0 * r0_cm
        v_c = r_sw / tau_exp
        if np.ndim(dt) == 0:
            if dt <= t_sw:
                r = r0_cm * math.exp(dt / tau_exp)
                v = r / tau_exp
            else:
                r = r_sw + v_c * (dt - t_sw)
                v = v_c
            rho_rat = (r0_cm / r) ** 2 * ((r0_cm / tau_exp) / v)
            return r, rho_rat
        r = np.where(dt <= t_sw, r0_cm * np.exp(dt / tau_exp), r_sw + v_c * (dt - t_sw))
        v = np.where(dt <= t_sw, r / tau_exp, v_c)
        rho_rat = (r0_cm / r) ** 2 * ((r0_cm / tau_exp) / v)
        return r, rho_rat
    elif mode == "linear":
        r = r0_cm * (1.0 + dt / tau_exp)
        rho_rat = (r0_cm / r) ** 3
        return r, rho_rat
    else:
        raise ValueError(mode)


def integrate_freezeout_rays(
    t_grid, lam0_1e7, lam1_1e7, t0, tau_exp, s_splines, rho0,
    r0_cm=5.0e6, dt_step=0.0005, traj_mode="exp_coast",
    use_alpha=True, use_lepton_cap=True, use_retardation=True, t_max_override=None,
    Ye_init_override=None,
):
    """Vectorized RK4 integration of dY_e/dt across all angular pixels simultaneously.

    lam0_1e7, lam1_1e7: capture rates [s^-1] evaluated at reference radius r_ref = 1e7 cm (100 km),
    shape (Nt, Npix). Scaled as (r_ref / r(t))^2.
    """
    r_ref = 1.0e7
    r_emit = 2.5e7  # Princeton data extracted at 250 km
    T_spl, lem_spl, lep_spl = s_splines
    t_end = t_grid[-1] if t_max_override is None else min(t_grid[-1], t_max_override)
    if t0 >= t_end - 0.005:
        return None
    # Build uniform integration times
    dur = min(t_end - t0, max(10.0 * tau_exp, 0.25))
    n_steps = max(20, int(math.ceil(dur / dt_step)))
    h = dur / n_steps

    # Vectorized precomputation of all stage times (k=0..n_steps, plus midpoints)
    # eliminates ~10^5 scalar CubicSpline/searchsorted calls per config.
    ts_full = t0 + np.arange(n_steps + 1, dtype=float) * h
    ts_mid = t0 + (np.arange(n_steps, dtype=float) + 0.5) * h
    ts_all = np.concatenate([ts_full, ts_mid])  # [0..n_steps] = nodes, [n_steps+1..] = mids
    r_all, rr_all = wind_trajectory(ts_all - t0, r0_cm, tau_exp, mode=traj_mode)
    rho_all = rho0 * rr_all
    lrho_all = np.clip(np.log10(np.maximum(rho_all, 1e1)), 1.0, 10.0)
    T_all = 10.0 ** T_spl(lrho_all)
    if use_lepton_cap:
        lem_all = 10.0 ** lem_spl(lrho_all)
        lep_all = 10.0 ** lep_spl(lrho_all)
    else:
        lem_all = np.zeros_like(lrho_all)
        lep_all = np.zeros_like(lrho_all)
    t_ret_all = ts_all - (r_all - r_emit) / wr.C_LIGHT if use_retardation else ts_all
    t_ret_all = np.clip(t_ret_all, t_grid[0], t_grid[-1])
    idx_all = np.clip(np.searchsorted(t_grid, t_ret_all, side="right") - 1, 0, len(t_grid) - 2)
    dt_seg = np.maximum(t_grid[idx_all + 1] - t_grid[idx_all], 1e-12)
    w_all = (t_ret_all - t_grid[idx_all]) / dt_seg
    sc_all = (r_ref / r_all) ** 2

    def get_nu_stage(sidx):
        i = int(idx_all[sidx])
        wt = float(w_all[sidx])
        sc = float(sc_all[sidx])
        l0 = sc * ((1.0 - wt) * lam0_1e7[i] + wt * lam0_1e7[i + 1])
        l1 = sc * ((1.0 - wt) * lam1_1e7[i] + wt * lam1_1e7[i + 1])
        return l0, l1

    def eval_rhs(p_rate, m_rate, T, rho, Ye):
        if use_alpha:
            Xn, Xp, _ = saha_alpha_vec(T, rho, Ye)
        else:
            Xn = 1.0 - Ye
            Xp = Ye
        return p_rate * Xn - m_rate * Xp

    # Initialize at equilibrium at t0, r0 (or uniform non-equilibrium override if provided)
    l0_i, l1_i = get_nu_stage(0)
    if Ye_init_override is not None:
        Ye_init = np.full_like(l0_i, float(Ye_init_override))
    else:
        Ye_init = (l0_i + lep_all[0]) / np.maximum(l0_i + l1_i + lem_all[0] + lep_all[0], 1e-30)
    Ye = Ye_init.copy()

    # Track Gamma(t) for freeze-out epoch diagnostic
    t_fo_da1 = None
    t_hist_check = t0 + max(0.0, dur - 0.05)
    Ye_50ms_ago = None

    l0_cur, l1_cur = l0_i, l1_i
    for k in range(n_steps):
        tk = float(ts_full[k])
        if Ye_50ms_ago is None and tk >= t_hist_check:
            Ye_50ms_ago = Ye.copy()
        if t_fo_da1 is None and float(np.mean(l0_cur + l1_cur)) * tau_exp <= 1.0:
            t_fo_da1 = tk
        sm = n_steps + 1 + k
        sn = k + 1
        l0_m, l1_m = get_nu_stage(sm)
        l0_n, l1_n = get_nu_stage(sn)
        k1 = eval_rhs(l0_cur + lep_all[k], l1_cur + lem_all[k], float(T_all[k]), float(rho_all[k]), Ye)
        k2 = eval_rhs(l0_m + lep_all[sm], l1_m + lem_all[sm], float(T_all[sm]), float(rho_all[sm]), np.clip(Ye + 0.5 * h * k1, 0.0, 1.0))
        k3 = eval_rhs(l0_m + lep_all[sm], l1_m + lem_all[sm], float(T_all[sm]), float(rho_all[sm]), np.clip(Ye + 0.5 * h * k2, 0.0, 1.0))
        k4 = eval_rhs(l0_n + lep_all[sn], l1_n + lem_all[sn], float(T_all[sn]), float(rho_all[sn]), np.clip(Ye + h * k3, 0.0, 1.0))
        Ye = np.clip(Ye + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4), 0.0, 1.0)
        l0_cur, l1_cur = l0_n, l1_n

    if Ye_50ms_ago is None:
        Ye_50ms_ago = Ye_init
    gam_f = float(np.mean(l0_cur + l1_cur))
    T_f = float(T_all[n_steps])
    _, _, Xa_f = saha_alpha_vec(T_f, float(rho_all[n_steps]), Ye)
    res_drift = float(np.max(np.abs(Ye - Ye_50ms_ago)))
    return {
        "Ye_init": Ye_init,
        "Ye_final": Ye,
        "t_end_traj": t0 + dur,
        "t_fo_da1": t_fo_da1 if t_fo_da1 is not None else t0 + dur,
        "gamma_final_tau": gam_f * tau_exp,
        "T_final_MeV": T_f,
        "X_alpha_final_mean": float(np.mean(Xa_f)),
        "residual_50ms_max_dYe": res_drift,
    }


def integrate_nonlinear_mixing_rays(
    t_grid, lam0_1e7, lam1_1e7, t0, tau_exp, dur, D_omega,
    s_splines, rho0, Y_mat, ll1, w_pix,
    r0_cm=5.0e6, dt_step=0.0005, traj_mode="exp_coast",
    use_alpha=True, use_lepton_cap=True, use_retardation=True,
    D_radial_power=0.0, return_tau_mix=False,
):
    """Strang-split spectral spherical diffusion + RK4 nonlinear weak-rate PDE on S^2:
      dYe/dt = (lam_nue + lam_ep) X_n(Ye,T,rho) - (lam_nuebar + lam_em) X_p(Ye,T,rho) + D_Omega(t) nabla_{S^2}^2 Ye,
    where D_Omega(t) = D_omega * (r0 / r(t))^D_radial_power.
    Exact SH half-step damping exp(-l(l+1) D_Omega(t_mid) h/2) brackets each RK4 reaction step
    (unconditionally stable for arbitrary D_omega >= 0, conserves monopole identically).
    """
    r_ref = 1.0e7
    r_emit = 2.5e7
    T_spl, lem_spl, lep_spl = s_splines
    n_steps = max(20, int(math.ceil(dur / dt_step)))
    h = dur / n_steps

    ts_full = t0 + np.arange(n_steps + 1, dtype=float) * h
    ts_mid = t0 + (np.arange(n_steps, dtype=float) + 0.5) * h
    ts_all = np.concatenate([ts_full, ts_mid])
    r_all, rr_all = wind_trajectory(ts_all - t0, r0_cm, tau_exp, mode=traj_mode)
    rho_all = rho0 * rr_all
    lrho_all = np.clip(np.log10(np.maximum(rho_all, 1e1)), 1.0, 10.0)
    T_all = 10.0 ** T_spl(lrho_all)
    if use_lepton_cap:
        lem_all = 10.0 ** lem_spl(lrho_all)
        lep_all = 10.0 ** lep_spl(lrho_all)
    else:
        lem_all = np.zeros_like(lrho_all)
        lep_all = np.zeros_like(lrho_all)
    t_ret_all = ts_all - (r_all - r_emit) / wr.C_LIGHT if use_retardation else ts_all
    t_ret_all = np.clip(t_ret_all, t_grid[0], t_grid[-1])
    idx_all = np.clip(np.searchsorted(t_grid, t_ret_all, side="right") - 1, 0, len(t_grid) - 2)
    dt_seg = np.maximum(t_grid[idx_all + 1] - t_grid[idx_all], 1e-12)
    w_all = (t_ret_all - t_grid[idx_all]) / dt_seg
    sc_all = (r_ref / r_all) ** 2

    const_damp_half = np.exp(-ll1 * D_omega * (0.5 * h)) if D_radial_power == 0.0 else None
    Yw = Y_mat * w_pix[None, :]

    def diff_half(Ye_vec, damp_vec):
        if D_omega <= 0.0:
            return Ye_vec
        return np.clip(((Yw @ Ye_vec) * damp_vec) @ Y_mat, 0.0, 1.0)

    def get_nu(sidx):
        i = int(idx_all[sidx])
        wt = float(w_all[sidx])
        sc = float(sc_all[sidx])
        l0 = sc * ((1.0 - wt) * lam0_1e7[i] + wt * lam0_1e7[i + 1])
        l1 = sc * ((1.0 - wt) * lam1_1e7[i] + wt * lam1_1e7[i + 1])
        return l0, l1

    def rhs(p_rate, m_rate, T, rho, Ye):
        if use_alpha:
            Xn, Xp, _ = saha_alpha_vec(T, rho, Ye)
        else:
            Xn = 1.0 - Ye
            Xp = Ye
        return p_rate * Xn - m_rate * Xp

    l0_cur, l1_cur = get_nu(0)
    Ye = (l0_cur + lep_all[0]) / np.maximum(l0_cur + l1_cur + lem_all[0] + lep_all[0], 1e-30)

    t_fo_reached = False
    tau_mix_tot = 0.0
    tau_mix_post_fo = 0.0
    for k in range(n_steps):
        sm = n_steps + 1 + k
        sn = k + 1
        if D_radial_power == 0.0:
            Dm = D_omega
            damp_vec = const_damp_half
        else:
            Dm = D_omega * (r0_cm / float(r_all[sm])) ** D_radial_power
            damp_vec = np.exp(-ll1 * Dm * (0.5 * h))
        if return_tau_mix:
            if not t_fo_reached and float(np.mean(l0_cur + l1_cur)) * tau_exp <= 1.0:
                t_fo_reached = True
            tau_mix_tot += 2.0 * Dm * h
            if t_fo_reached:
                tau_mix_post_fo += 2.0 * Dm * h
        Ye = diff_half(Ye, damp_vec)
        l0_m, l1_m = get_nu(sm)
        l0_n, l1_n = get_nu(sn)
        k1 = rhs(l0_cur + lep_all[k], l1_cur + lem_all[k], float(T_all[k]), float(rho_all[k]), Ye)
        k2 = rhs(l0_m + lep_all[sm], l1_m + lem_all[sm], float(T_all[sm]), float(rho_all[sm]), np.clip(Ye + 0.5 * h * k1, 0.0, 1.0))
        k3 = rhs(l0_m + lep_all[sm], l1_m + lem_all[sm], float(T_all[sm]), float(rho_all[sm]), np.clip(Ye + 0.5 * h * k2, 0.0, 1.0))
        k4 = rhs(l0_n + lep_all[sn], l1_n + lem_all[sn], float(T_all[sn]), float(rho_all[sn]), np.clip(Ye + h * k3, 0.0, 1.0))
        Ye = np.clip(Ye + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4), 0.0, 1.0)
        Ye = diff_half(Ye, damp_vec)
        l0_cur, l1_cur = l0_n, l1_n

    a = Yw @ Ye
    v, _ = alm_to_dipole_vec_and_amp(a[1], a[2], a[3])
    ye_mean = float(a[0] / math.sqrt(4.0 * math.pi))
    d1_val = float(np.linalg.norm(v))
    if return_tau_mix:
        return ye_mean, d1_val, tau_mix_tot, tau_mix_post_fo
    return ye_mean, d1_val


def solve_spherical_mixing_dipole(t_grid, y1_eq_vec, gam_mean, D_omega, t0, dur, dt=0.0005):
    """Exact multipole-decoupled linear dipole PDE on S^2:
      dy_{1m}/dt = Gamma(t) [y_{1m}^{eq}(t) - y_{1m}(t)] - 2 D_omega y_{1m}(t)
    (since -nabla_{S^2}^2 Y_{1m} = l(l+1) Y_{1m} = 2 Y_{1m}).
    Solved with exact step-wise exponential integrator (exact for constant coefficients
    and unconditionally stable for arbitrary Gamma and D_omega!).
    """
    n_steps = max(20, int(math.ceil(dur / dt)))
    h = dur / n_steps
    y = np.interp(t0, t_grid, y1_eq_vec[:, 0]), np.interp(t0, t_grid, y1_eq_vec[:, 1]), np.interp(t0, t_grid, y1_eq_vec[:, 2])
    y = np.array(y, dtype=float)
    for k in range(n_steps):
        tm = t0 + (k + 0.5) * h
        gm = float(np.interp(tm, t_grid, gam_mean))
        ym = np.array([np.interp(tm, t_grid, y1_eq_vec[:, c]) for c in range(3)])
        rate = gm + 2.0 * D_omega
        if rate * h < 1e-8:
            y = y + h * (gm * ym - rate * y)
        else:
            y_ss = (gm / rate) * ym
            e = math.exp(-rate * h)
            y = y_ss + (y - y_ss) * e
    return y


def analytic_mixing_factor_constant(Da, omega_tau, gamma_mix_tau):
    """Exact closed-form steady-state attenuation factor for uniformly rotating
    dipole forcing y_1^eq(t) = y_0 exp(i omega t) under dy/dt = Gamma (y_eq - y) - gamma_mix y:
      |y_1| / y_0 = Da / sqrt((Da + gamma_mix_tau)^2 + omega_tau^2)
    where Da = Gamma * tau, omega_tau = omega * tau, gamma_mix_tau = 2 D_omega * tau.
    """
    return Da / math.sqrt((Da + gamma_mix_tau) ** 2 + omega_tau ** 2)


def run_analytic_and_grid_tests(data_dir):
    """Stage 0: SH orthonormality, dipole-axis recovery, data integrity, and exact ODE checks."""
    th, ph, w = make_gl_grid(32, 64)
    Y6, modes = build_ylm_matrix(th, ph, lmax=6)
    G = (Y6 * w[None, :]) @ Y6.T
    ortho_err = float(np.max(np.abs(G - np.eye(len(modes)))))
    assert ortho_err < 1e-12, f"SH ortho error {ortho_err}"

    # Synthetic dipole axis recovery
    u_true = np.array([0.3, -0.7, math.sqrt(1.0 - 0.09 - 0.49)])
    nx = np.sin(th) * np.cos(ph)
    ny = np.sin(th) * np.sin(ph)
    nz = np.cos(th)
    f_syn = 0.50 + 0.07 * (u_true[0] * nx + u_true[1] * ny + u_true[2] * nz)
    a = (Y6 * w[None, :]) @ f_syn
    vec, a1n = alm_to_dipole_vec_and_amp(a[1], a[2], a[3])
    u_rec = vec / np.linalg.norm(vec)
    amp_err = abs(np.linalg.norm(vec) - 0.07)
    axis_err = 1.0 - float(np.dot(u_rec, u_true))
    assert amp_err < 1e-13 and axis_err < 1e-13

    # Verify Fibonacci sphere orthonormality for l<=2
    thf, phf, wf = make_fibonacci_grid(2048)
    Y2f, _ = build_ylm_matrix(thf, phf, lmax=2)
    Gf = (Y2f * wf[None, :]) @ Y2f.T
    fib_ortho_err = float(np.max(np.abs(Gf - np.eye(9))))

    # Verify exact closed-form rotating-dipole mixing solution against exponential integrator
    t_test = np.linspace(0.0, 2.0, 4001)
    omega_t = 30.0
    gam_t = np.full_like(t_test, 20.0)
    D_t = 5.0
    y_eq_t = np.column_stack([np.cos(omega_t * t_test), np.sin(omega_t * t_test), np.zeros_like(t_test)])
    y_num = solve_spherical_mixing_dipole(t_test, y_eq_t, gam_t, D_t, 0.0, 1.5, dt=0.0005)
    amp_num = float(np.linalg.norm(y_num))
    amp_ex = analytic_mixing_factor_constant(20.0, 30.0, 10.0)  # tau=1
    mix_err = abs(amp_num - amp_ex) / amp_ex
    assert mix_err < 1e-3, f"Mixing test err {mix_err}"

    # Verify data consistency between lum_spec_*.h5 and lum_*.dat across all 9 models
    max_L_rel_err = 0.0
    for m in MODELS_SPEC:
        t_dat, L0_alm, L1_alm = load_lums_dat(data_dir, m)
        sp = load_spec_h5(data_dir, m)
        L0_h = np.einsum("ti,tik->tk", sp["nu0"]["degroup"], sp["nu0"]["alm"])
        L1_h = np.einsum("ti,tik->tk", sp["nu1"]["degroup"], sp["nu1"]["alm"])
        e0 = np.max(np.abs(L0_h - L0_alm)) / np.max(np.abs(L0_alm))
        e1 = np.max(np.abs(L1_h - L1_alm)) / np.max(np.abs(L1_alm))
        max_L_rel_err = max(max_L_rel_err, float(e0), float(e1))

    # Check vectorized cancellation-free Saha vs exact scalar brentq across mild & extreme K
    y_chk = np.linspace(0.38, 0.72, 200)
    saha_vec_err = 0.0
    for T_t, r_t in [(0.65, 2.0e6), (0.35, 3.0e5), (0.20, 5.0e4)]:
        xn_v, xp_v, xa_v = saha_alpha_vec(T_t, r_t, y_chk)
        refs = [wr.saha_nse_nucleons(T_t, r_t, float(yv)) for yv in y_chk]
        xn_s = np.array([r[0] for r in refs])
        xp_s = np.array([r[1] for r in refs])
        xa_s = np.array([r[2] for r in refs])
        # Check relative error on minority nucleon AND absolute error on Xa!
        e_xa = float(np.max(np.abs(xa_v - xa_s)))
        e_xn = float(np.max(np.abs(xn_v - xn_s) / np.maximum(xn_s, 1e-30)))
        e_xp = float(np.max(np.abs(xp_v - xp_s) / np.maximum(xp_s, 1e-30)))
        saha_vec_err = max(saha_vec_err, e_xa, e_xn, e_xp)
    assert saha_vec_err < 1e-10, f"saha_vec_err={saha_vec_err}"

    return {
        "gl32x64_sh_lmax6_ortho_err": ortho_err,
        "synth_dipole_amp_err": float(amp_err),
        "synth_dipole_axis_1mcos_err": float(axis_err),
        "fib2048_sh_lmax2_ortho_err": fib_ortho_err,
        "rotating_dipole_mixing_rel_err": float(mix_err),
        "saha_vec_vs_brentq_err": saha_vec_err,
        "h5_vs_lums_dat_max_rel_err": max_L_rel_err,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default=".cache/pc004778/princeton")
    ap.add_argument("--out-dir", default=".")
    ap.add_argument("--n-boot", type=int, default=400)
    args = ap.parse_args()

    t_start = time.time()
    os.makedirs(args.out_dir, exist_ok=True)
    rng = np.random.default_rng(20261225)

    print("=== Stage 0: Analytic & Data Verification ===")
    tests = run_analytic_and_grid_tests(args.data_dir)
    for k, v in tests.items():
        print(f"  {k}: {v:.3e}")

    # Production angular grid: GL 32x64 (2048 pts, exact through l=31)
    th, ph, w = make_gl_grid(32, 64)
    Y6, modes6 = build_ylm_matrix(th, ph, lmax=6)
    Y9 = Y6[:9]

    # Precompute entropy and lepton-capture splines for s = 20, 50, 90 k_B/baryon
    print("\n=== Precomputing EOS & lepton-capture splines ===")
    splines = {}
    rho0_map = {}
    for s_val in [20.0, 50.0, 90.0]:
        T_spl, lem_spl, lep_spl = build_lepton_rate_spline(s_val, Ye_ref=0.5, use_wm=False)
        splines[s_val] = (T_spl, lem_spl, lep_spl)
        # Base temperature T0 = 2.0 MeV at r0 = 50 km (typical neutrinosphere-exterior wind base)
        rho0_map[s_val] = wr.solve_rho_from_s_T(s_val, 2.0, 0.5)
        err_s = abs(wr.entropy_per_baryon(10.0 ** float(T_spl(math.log10(rho0_map[s_val]))), rho0_map[s_val], 0.5) - s_val)
        print(f"  s={s_val:4.0f}: T0=2.0 MeV -> rho0={rho0_map[s_val]:.3e} g/cm^3 (spline s-err={err_s:.2e})")

    # Stage 1A: Energy-integrated ELN census across all 11 models (benchmark vs 2604.21081 / 1906.08787)
    print("\n=== Stage 1A: 11-model energy-integrated ELN luminosity dipole census ===")
    eln_rows = []
    for m in MODELS_ALL:
        t, a0, a1 = load_lums_dat(args.data_dir, m)
        a_eln = a0 - a1
        G0 = a_eln[:, 0] / math.sqrt(4.0 * math.pi)
        Al = np.sqrt(np.sum(a_eln[:, 1:4] ** 2, axis=1)) * math.sqrt(3.0 / (4.0 * math.pi))
        Aq = np.sqrt(np.sum(a_eln[:, 4:9] ** 2, axis=1)) * math.sqrt(5.0 / (4.0 * math.pi))
        # Exact minimum on GL 32x64 grid
        eln_pix = a_eln @ Y9
        neg_t = t[(t >= 0.05) & (eln_pix.min(axis=1) < 0.0)]
        t_c_exact = float(neg_t[0]) if len(neg_t) > 0 else np.nan
        # Analytic threshold from 2604.21081 Eq. (14): Al > G0 + Aq (1-step t>=50 ms & 5-step t>30 ms, G0>0)
        ana_t = t[(t >= 0.05) & (Al > G0 + Aq)]
        t_c_ana = float(ana_t[0]) if len(ana_t) > 0 else np.nan
        cond5 = (t > 0.03) & (G0 > 0.0) & (Al > G0 + Aq)
        run5 = np.convolve(cond5.astype(int), np.ones(5, dtype=int), mode="valid")
        idx5 = np.where(run5 == 5)[0]
        t_c_ana_5 = float(t[idx5[0]]) if len(idx5) > 0 else np.nan
        # Quadrupole at anti-LESA pole and off-axis tilt angle at tc_exact (diagnoses tc_exact < tc_ana!)
        vec_eln, _ = alm_to_dipole_vec_and_amp(a_eln[:, 1], a_eln[:, 2], a_eln[:, 3])
        q_anti_tc, tilt_deg_tc, eln_anti_tc = np.nan, np.nan, np.nan
        if math.isfinite(t_c_exact):
            itc = int(np.argmin(np.abs(t - t_c_exact)))
            u_anti = -vec_eln[itc] / max(float(np.linalg.norm(vec_eln[itc])), 1e-30)
            th_a = float(np.arccos(np.clip(u_anti[2], -1.0, 1.0)))
            ph_a = float(math.atan2(u_anti[1], u_anti[0]) % (2.0 * math.pi))
            Y_anti = np.array([real_ylm(l, mv, np.array([th_a]), np.array([ph_a]))[0] for (l, mv) in LM_LIST])
            q_anti_tc = float(np.dot(a_eln[itc, 4:9], Y_anti[4:9]))
            eln_anti_tc = float(np.dot(a_eln[itc], Y_anti))
            imin = int(np.argmin(eln_pix[itc]))
            # GL pixel unit vector
            p_vec = np.array([math.sin(th[imin]) * math.cos(ph[imin]), math.sin(th[imin]) * math.sin(ph[imin]), math.cos(th[imin])])
            tilt_deg_tc = float(math.degrees(math.acos(np.clip(float(np.dot(u_anti, p_vec)), -1.0, 1.0))))
        # ELN axis & drift rate for t >= 0.20 s
        tu, u_eln, om_eln = smooth_unit_dirs_and_omega(t, vec_eln, sigma_ms=20.0)
        mk = tu >= 0.25
        eln_rows.append({
            "model": f"{m}M",
            "mass_Msun": int(m),
            "explodes": m not in NON_EXPLODING,
            "t_end_s": float(t[-1]),
            "tc_exact_s": t_c_exact,
            "tc_2604_ana_s": t_c_ana,
            "tc_2604_ana_5step_s": t_c_ana_5,
            "min_G0": float(np.min(G0[t > 0.03])),
            "q_anti_at_tc": q_anti_tc,
            "Aq_at_tc": float(Aq[int(np.argmin(np.abs(t - t_c_exact)))]) if math.isfinite(t_c_exact) else np.nan,
            "eln_anti_at_tc": eln_anti_tc,
            "tilt_min_deg_at_tc": tilt_deg_tc,
            "max_Al_over_L0": float(np.max(Al / np.maximum((a0[:, 0] + a1[:, 0]) / math.sqrt(4.0 * math.pi), 1e-30))),
            "med_eps_t_gt_025": float(np.median(Al[t >= 0.25] / np.maximum(np.abs(G0[t >= 0.25]), 1e-30))) if (t >= 0.25).any() else np.nan,
            "med_omega_eln_rad_s": float(np.median(om_eln[mk])) if mk.any() else np.nan,
            "p84_omega_eln_rad_s": float(np.percentile(om_eln[mk], 84)) if mk.any() else np.nan,
        })
        print(f"  {m:>2}M ({'EXP' if m not in NON_EXPLODING else 'NON'}): t_end={t[-1]:.3f}s  tc_exact={t_c_exact:.3f}s  tc_ana={t_c_ana:.3f}s (5st={t_c_ana_5:.3f})  q_anti={q_anti_tc:+.2f}  tilt={tilt_deg_tc:.1f}deg  med_om_ELN={eln_rows[-1]['med_omega_eln_rad_s']:.2f} rad/s")
    df_eln = pd.DataFrame(eln_rows)
    df_eln.to_csv(os.path.join(args.out_dir, "eln_11model_benchmark.csv"), index=False)

    # Stage 1B: Spectrum-weighted weak-rate equilibrium Y_e^eq(n, t) across 9 spectral 3D models
    print("\n=== Stage 1B: 9-model spectrum-weighted Y_e^eq(n, t) dipole & L-E diagnostic ===")
    ye_eq_rows = []
    cached_models = {}
    for m in MODELS_SPEC:
        sp = load_spec_h5(args.data_dir, m)
        t = sp["time"]
        lams_wm, lams_lum_only, neg_st = compute_capture_fields(sp, Y9, r_cm=1.0e7, use_wm=True, bin_quad="subbin", clamp_neg=True)
        lams_nowm, _, _ = compute_capture_fields(sp, Y9, r_cm=1.0e7, use_wm=False, bin_quad="subbin", clamp_neg=True)
        lam0, lam1 = lams_wm["nu0"], lams_wm["nu1"]
        lam0_nw, lam1_nw = lams_nowm["nu0"], lams_nowm["nu1"]
        lam0_lo, lam1_lo = lams_lum_only["nu0"], lams_lum_only["nu1"]

        Ye_eq = lam0 / np.maximum(lam0 + lam1, 1e-30)
        Ye_eq_nw = lam0_nw / np.maximum(lam0_nw + lam1_nw, 1e-30)
        Ye_eq_lo = lam0_lo / np.maximum(lam0_lo + lam1_lo, 1e-30)

        # SH projection through l=6
        a_ye = (Ye_eq * w[None, :]) @ Y6.T       # (Nt, 49)
        a_ye_nw = (Ye_eq_nw * w[None, :]) @ Y6.T
        a_ye_lo = (Ye_eq_lo * w[None, :]) @ Y6.T

        ye0 = a_ye[:, 0] / math.sqrt(4.0 * math.pi)
        ye0_nw = a_ye_nw[:, 0] / math.sqrt(4.0 * math.pi)
        d1_vec, a1n = alm_to_dipole_vec_and_amp(a_ye[:, 1], a_ye[:, 2], a_ye[:, 3])
        d1_amp = np.linalg.norm(d1_vec, axis=1)
        d1_vec_nw, _ = alm_to_dipole_vec_and_amp(a_ye_nw[:, 1], a_ye_nw[:, 2], a_ye_nw[:, 3])
        d1_amp_nw = np.linalg.norm(d1_vec_nw, axis=1)
        d1_vec_lo, _ = alm_to_dipole_vec_and_amp(a_ye_lo[:, 1], a_ye_lo[:, 2], a_ye_lo[:, 3])
        d1_amp_lo = np.linalg.norm(d1_vec_lo, axis=1)
        d2_amp = np.sqrt(np.sum(a_ye[:, 4:9] ** 2, axis=1)) * math.sqrt(5.0 / (4.0 * math.pi))
        d3_amp = np.sqrt(np.sum(a_ye[:, 9:16] ** 2, axis=1)) * math.sqrt(7.0 / (4.0 * math.pi))

        # ELN energy-lum and number-flux dipoles
        L0_alm = np.einsum("ti,tik->tk", sp["nu0"]["degroup"], sp["nu0"]["alm"])
        L1_alm = np.einsum("ti,tik->tk", sp["nu1"]["degroup"], sp["nu1"]["alm"])
        N0_alm = np.einsum("ti,tik->tk", sp["nu0"]["degroup"] / np.maximum(sp["nu0"]["egroup"], 1e-30), sp["nu0"]["alm"])
        N1_alm = np.einsum("ti,tik->tk", sp["nu1"]["degroup"] / np.maximum(sp["nu1"]["egroup"], 1e-30), sp["nu1"]["alm"])
        eln_vec, _ = alm_to_dipole_vec_and_amp(L0_alm[:, 1] - L1_alm[:, 1], L0_alm[:, 2] - L1_alm[:, 2], L0_alm[:, 3] - L1_alm[:, 3])
        neln_vec, _ = alm_to_dipole_vec_and_amp(N0_alm[:, 1] - N1_alm[:, 1], N0_alm[:, 2] - N1_alm[:, 2], N0_alm[:, 3] - N1_alm[:, 3])

        # Alignments & drift rates for t >= 0.25 s
        mk = t >= 0.25
        cos_eln = np.sum(d1_vec[mk] * eln_vec[mk], axis=1) / np.maximum(d1_amp[mk] * np.linalg.norm(eln_vec[mk], axis=1), 1e-30)
        cos_neln = np.sum(d1_vec[mk] * neln_vec[mk], axis=1) / np.maximum(d1_amp[mk] * np.linalg.norm(neln_vec[mk], axis=1), 1e-30)
        tu, u_ye, om_ye = smooth_unit_dirs_and_omega(t, d1_vec, sigma_ms=20.0)
        mku = tu >= 0.25
        # Block bootstrap (block=50 ms) for median d1_amp and median omega
        dt_block = 50
        vals_d1 = d1_amp[mk]
        vals_om = om_ye[mku]
        n_blk_d = max(1, len(vals_d1) // dt_block)
        n_blk_o = max(1, len(vals_om) // dt_block)
        bd1 = []
        bom = []
        for _ in range(args.n_boot):
            ib = rng.integers(0, n_blk_d, size=n_blk_d)
            bd1.append(np.median(np.concatenate([vals_d1[i * dt_block : (i + 1) * dt_block] for i in ib])))
            io = rng.integers(0, n_blk_o, size=n_blk_o)
            bom.append(np.median(np.concatenate([vals_om[i * dt_block : (i + 1) * dt_block] for i in io])))
        bd1 = np.array(bd1)
        bom = np.array(bom)

        # Exact E > 50 MeV tail fraction of lam_nuebar at t_end (both bin-center and partial-bin!)
        eg1_e = sp["nu1"]["egroup"][-1]
        deg1_e = sp["nu1"]["degroup"][-1]
        A0_1e = sp["nu1"]["alm"][-1, :, 0] / math.sqrt(4.0 * math.pi)
        lo1_e, hi1_e = wr.geometric_bin_edges(eg1_e, deg1_e)
        xq8, wq8 = np.polynomial.legendre.leggauss(8)
        Es_f = 0.5 * (hi1_e - lo1_e)[:, None] * xq8 + 0.5 * (hi1_e + lo1_e)[:, None]
        kf_tot = 0.5 * deg1_e * np.sum(wq8 * wr.sigma_cc(Es_f, "nuebar", use_wm=True) / Es_f, axis=1)
        lo_50 = np.maximum(lo1_e, 50.0)
        d50 = np.maximum(hi1_e - lo_50, 0.0)
        Es_50 = 0.5 * d50[:, None] * xq8 + 0.5 * (hi1_e + lo_50)[:, None]
        kf_50 = 0.5 * d50 * np.sum(wq8 * wr.sigma_cc(Es_50, "nuebar", use_wm=True) / np.maximum(Es_50, 1e-30), axis=1)
        lam1_tot_end = float(np.sum(np.maximum(A0_1e, 0.0) * kf_tot))
        tail50_center = float(np.sum(np.maximum(A0_1e[eg1_e > 50.0], 0.0) * kf_tot[eg1_e > 50.0]) / max(lam1_tot_end, 1e-99))
        tail50_exact = float(np.sum(np.maximum(A0_1e, 0.0) * kf_50) / max(lam1_tot_end, 1e-99))
        # Exact max time with negative monopole in ANY nu0 bin (g0..g11)
        neg_mono_nu0 = sp["nu0"]["alm"][:, :, 0] < 0.0
        t_neg_g8 = float(t[neg_mono_nu0[:, 8]][-1]) if neg_mono_nu0[:, 8].any() else 0.0
        t_neg_any = float(t[neg_mono_nu0.any(axis=1)][-1]) if neg_mono_nu0.any() else 0.0

        # Energy-dipole amplification/cancellation ratio
        le_ratio = d1_amp[mk] / np.maximum(d1_amp_lo[mk], 1e-30)
        # Coherence time tau_coh = 1 / median(omega)
        med_om = float(np.median(vals_om))
        ye_eq_rows.append({
            "model": f"{m}M",
            "mass_Msun": int(m),
            "explodes": m not in NON_EXPLODING,
            "t_end_s": float(t[-1]),
            "med_Ye_eq_wm": float(np.median(ye0[mk])),
            "med_Ye_eq_nowm": float(np.median(ye0_nw[mk])),
            "wm_shift_dYe": float(np.median(ye0[mk] - ye0_nw[mk])),
            "med_d1_Ye_eq": float(np.median(vals_d1)),
            "d1_boot_p16": float(np.percentile(bd1, 16)),
            "d1_boot_p84": float(np.percentile(bd1, 84)),
            "max_d1_Ye_eq": float(np.max(vals_d1)),
            "med_d1_nowm": float(np.median(d1_amp_nw[mk])),
            "wm_shift_d1_pct": float(100.0 * (np.median(vals_d1) / max(np.median(d1_amp_nw[mk]), 1e-30) - 1.0)),
            "med_d1_lum_only": float(np.median(d1_amp_lo[mk])),
            "med_E_amp_ratio": float(np.median(le_ratio)),
            "med_d2_Ye_eq": float(np.median(d2_amp[mk])),
            "med_d3_Ye_eq": float(np.median(d3_amp[mk])),
            "med_cos_with_ELN": float(np.median(cos_eln)),
            "p16_cos_with_ELN": float(np.percentile(cos_eln, 16)),
            "med_cos_with_NELN": float(np.median(cos_neln)),
            "med_omega_Ye_eq_rad_s": med_om,
            "omega_boot_p16": float(np.percentile(bom, 16)),
            "omega_boot_p84": float(np.percentile(bom, 84)),
            "tau_coh_ms": 1000.0 / max(med_om, 1e-6),
            "tail50_center_frac": tail50_center,
            "tail50_exact_frac": tail50_exact,
            "nu0_neg_mono_g8_tmax_s": t_neg_g8,
            "nu0_neg_mono_any_tmax_s": t_neg_any,
            "neg_frac_nu0": neg_st["nu0"]["frac_neg_pix_bins"],
            "neg_max_rel_nu0": neg_st["nu0"]["max_rel_neg_t_gt_0p1s"],
            "neg_max_rel_nu1": neg_st["nu1"]["max_rel_neg_t_gt_0p1s"],
        })
        print(
            f"  {m:>2}M ({'EXP' if m not in NON_EXPLODING else 'NON'}): "
            f"<Ye_eq>={ye_eq_rows[-1]['med_Ye_eq_wm']:.3f} (WM {ye_eq_rows[-1]['wm_shift_dYe']:+.3f})  "
            f"d1={ye_eq_rows[-1]['med_d1_Ye_eq']:.4f} [WM {ye_eq_rows[-1]['wm_shift_d1_pct']:+.1f}%]  "
            f"d1/d1_Lonly={ye_eq_rows[-1]['med_E_amp_ratio']:.2f}  "
            f"tail>50={100*tail50_exact:.1f}% (ctr {100*tail50_center:.1f}%)  "
            f"cos(ELN)={ye_eq_rows[-1]['med_cos_with_ELN']:+.3f}  "
            f"om={med_om:.2f} rad/s"
        )
        cached_models[m] = {
            "time": t,
            "lam0": lam0,
            "lam1": lam1,
            "lam0_nw": lam0_nw,
            "lam1_nw": lam1_nw,
            "gam_mean": np.mean(lam0 + lam1, axis=1),
            "d1_vec": d1_vec,
            "d1_amp": d1_amp,
            "eln_vec": eln_vec,
            "a_ye123": a_ye[:, 1:4],
            "ye0": ye0,
            "d2_amp": d2_amp,
            "tu": tu,
            "u_ye": u_ye,
            "om_ye": om_ye,
        }
    df_ye = pd.DataFrame(ye_eq_rows)
    df_ye.to_csv(os.path.join(args.out_dir, "ye_eq_dipole_9models.csv"), index=False)

    # Save compact time series for plotting (10 ms subsample)
    ts_records = []
    for m in MODELS_SPEC:
        cm = cached_models[m]
        t = cm["time"]
        step = max(1, len(t) // 250)
        for idx in range(0, len(t), step):
            ts_records.append({
                "model": f"{m}M",
                "t_s": float(t[idx]),
                "Ye_eq_mean": float(cm["ye0"][idx]),
                "d1_Ye_eq": float(cm["d1_amp"][idx]),
                "d2_Ye_eq": float(cm["d2_amp"][idx]),
                "gamma_100km_s": float(cm["gam_mean"][idx]),
            })
    pd.DataFrame(ts_records).to_csv(os.path.join(args.out_dir, "ye_eq_timeseries_compact.csv"), index=False)

    # Stage 2: Dynamical charged-current freeze-out ODE across 9 models
    print("\n=== Stage 2: Dynamical charged-current freeze-out ODE ===")
    fo_rows = []
    t0_candidates = [0.15, 0.25, 0.35, 0.45, 0.55, 0.65, 0.75, 0.85]
    tau_list = [0.010, 0.030, 0.080, 0.200]
    for m in MODELS_SPEC:
        cm = cached_models[m]
        t = cm["time"]
        for t0 in t0_candidates:
            for tau_exp in tau_list:
                # Require at least 2.5 tau_exp inside real data window so no fake extrapolation
                if t0 + min(2.5 * tau_exp, 0.22) > t[-1]:
                    continue
                for s_val in [50.0]:  # baseline s=50 k_B/baryon; s=20 & 90 swept separately below
                    res = integrate_freezeout_rays(
                        t, cm["lam0"], cm["lam1"], t0, tau_exp, splines[s_val], rho0_map[s_val],
                        r0_cm=5.0e6, dt_step=0.0005, traj_mode="exp_coast",
                        use_alpha=True, use_lepton_cap=True, use_retardation=True,
                    )
                    if res is None:
                        continue
                    a_inf = (res["Ye_final"] * w) @ Y6.T
                    a_ini = (res["Ye_init"] * w) @ Y6.T
                    v_inf, _ = alm_to_dipole_vec_and_amp(a_inf[1], a_inf[2], a_inf[3])
                    v_ini, _ = alm_to_dipole_vec_and_amp(a_ini[1], a_ini[2], a_ini[3])
                    d1_inf = float(np.linalg.norm(v_inf))
                    d1_ini = float(np.linalg.norm(v_ini))
                    d2_inf = float(np.linalg.norm(a_inf[4:9]) * math.sqrt(5.0 / (4.0 * math.pi)))
                    # Reference Ye_eq dipole at t0 and at t_fo_da1
                    idx0 = int(np.argmin(np.abs(t - t0)))
                    idxf = int(np.argmin(np.abs(t - res["t_fo_da1"])))
                    veq0 = cm["d1_vec"][idx0]
                    veqf = cm["d1_vec"][idxf]
                    velnf = cm["eln_vec"][idxf]
                    d1_eq0 = float(np.linalg.norm(veq0))
                    d1_eqf = float(np.linalg.norm(veqf))
                    cos_eq0 = float(np.dot(v_inf, veq0) / max(d1_inf * d1_eq0, 1e-30))
                    cos_eqf = float(np.dot(v_inf, veqf) / max(d1_inf * d1_eqf, 1e-30))
                    cos_elnf = float(np.dot(v_inf, velnf) / max(d1_inf * np.linalg.norm(velnf), 1e-30))
                    fo_rows.append({
                        "model": f"{m}M",
                        "mass_Msun": int(m),
                        "explodes": m not in NON_EXPLODING,
                        "t0_s": t0,
                        "tau_exp_ms": tau_exp * 1000.0,
                        "s_kB": s_val,
                        "t_fo_da1_s": res["t_fo_da1"],
                        "t_end_traj_s": res["t_end_traj"],
                        "Ye_inf_mean": float(a_inf[0] / math.sqrt(4.0 * math.pi)),
                        "d1_inf": d1_inf,
                        "d2_inf": d2_inf,
                        "d1_init_50km": d1_ini,
                        "d1_eq0_100km": d1_eq0,
                        "d1_eq_tfo": d1_eqf,
                        "survival_S_vs_eq0": d1_inf / max(d1_eq0, 1e-30),
                        "survival_S_vs_eq_tfo": d1_inf / max(d1_eqf, 1e-30),
                        "cos_vs_eq0": cos_eq0,
                        "cos_vs_eq_tfo": cos_eqf,
                        "cos_vs_eln_tfo": cos_elnf,
                        "gamma_final_tau": res["gamma_final_tau"],
                        "T_final_MeV": res["T_final_MeV"],
                        "X_alpha_final": res["X_alpha_final_mean"],
                        "residual_50ms_dYe": res["residual_50ms_max_dYe"],
                    })
    df_fo = pd.DataFrame(fo_rows)
    df_fo.to_csv(os.path.join(args.out_dir, "freezeout_ode_grid.csv"), index=False)
    print(f"  Computed {len(df_fo)} (model, t0, tau_exp) freeze-out configurations.")
    for grp_name, sub in [("Exploding (6 spec)", df_fo[df_fo["explodes"]]), ("Non-exploding SASI (3 spec)", df_fo[~df_fo["explodes"]])]:
        print(f"  [{grp_name}] n={len(sub)}  med d1_inf={sub['d1_inf'].median():.4f}  p16-p84=[{sub['d1_inf'].quantile(0.16):.4f}, {sub['d1_inf'].quantile(0.84):.4f}]  "
              f"frac(>=0.01)={np.mean(sub['d1_inf']>=0.01):.2f}  frac(>=0.02)={np.mean(sub['d1_inf']>=0.02):.2f}  "
              f"med S={sub['survival_S_vs_eq0'].median():.2f}  med cos(eq_tfo)={sub['cos_vs_eq_tfo'].median():+.3f}")

    # Stage 2B: Physics ablations at representative epoch (t0=0.35 s, tau=30 ms) across all 9 models
    print("\n=== Stage 2B: Physics ablations (alpha-effect, WM, e+- capture, trajectory, entropy, retardation, Ye0) ===")
    ab_configs = [
        ("baseline_alpha_WM_s50", 50.0, True, True, True, True, "exp_coast", 5.0e6, None),
        ("no_alpha_WM_s50", 50.0, False, True, True, True, "exp_coast", 5.0e6, None),
        ("alpha_noWM_s50", 50.0, True, False, True, True, "exp_coast", 5.0e6, None),
        ("alpha_WM_nolepcap_s50", 50.0, True, True, False, True, "exp_coast", 5.0e6, None),
        ("alpha_WM_noretard_s50", 50.0, True, True, True, False, "exp_coast", 5.0e6, None),
        ("alpha_WM_linear_s50", 50.0, True, True, True, True, "linear", 5.0e6, None),
        ("alpha_WM_r0_30km_s50", 50.0, True, True, True, True, "exp_coast", 3.0e6, None),
        ("alpha_WM_r0_80km_s50", 50.0, True, True, True, True, "exp_coast", 8.0e6, None),
        ("alpha_WM_s20", 20.0, True, True, True, True, "exp_coast", 5.0e6, None),
        ("alpha_WM_s90", 90.0, True, True, True, True, "exp_coast", 5.0e6, None),
        ("alpha_WM_Ye0_0p30_s50", 50.0, True, True, True, True, "exp_coast", 5.0e6, 0.30),
    ]
    ab_rows = []
    for name, s_val, u_al, u_wm, u_lep, u_ret, tmode, r0_c, ye0_ov in ab_configs:
        d1s, yes, res_drifts = [], [], []
        for m in MODELS_SPEC:
            cm = cached_models[m]
            if 0.35 + 0.08 > cm["time"][-1]:
                continue
            l0 = cm["lam0"] if u_wm else cm["lam0_nw"]
            l1 = cm["lam1"] if u_wm else cm["lam1_nw"]
            res = integrate_freezeout_rays(
                cm["time"], l0, l1, 0.35, 0.030, splines[s_val], rho0_map[s_val],
                r0_cm=r0_c, dt_step=0.0005, traj_mode=tmode,
                use_alpha=u_al, use_lepton_cap=u_lep, use_retardation=u_ret,
                Ye_init_override=ye0_ov,
            )
            a_inf = (res["Ye_final"] * w) @ Y6.T
            v_inf, _ = alm_to_dipole_vec_and_amp(a_inf[1], a_inf[2], a_inf[3])
            d1s.append(float(np.linalg.norm(v_inf)))
            yes.append(float(a_inf[0] / math.sqrt(4.0 * math.pi)))
            res_drifts.append(res["residual_50ms_max_dYe"])
        ab_rows.append({
            "config": name,
            "n_models": len(d1s),
            "med_Ye_inf": float(np.median(yes)),
            "med_d1_inf": float(np.median(d1s)),
            "min_d1_inf": float(np.min(d1s)),
            "max_d1_inf": float(np.max(d1s)),
            "max_res_drift_50ms": float(np.max(res_drifts)),
        })
        print(f"  {name:24s}: med_Ye={ab_rows[-1]['med_Ye_inf']:.4f}  med_d1={ab_rows[-1]['med_d1_inf']:.4f} [{ab_rows[-1]['min_d1_inf']:.4f}, {ab_rows[-1]['max_d1_inf']:.4f}]  max_drift={ab_rows[-1]['max_res_drift_50ms']:.2e}")
    pd.DataFrame(ab_rows).to_csv(os.path.join(args.out_dir, "physics_ablations.csv"), index=False)

    # Stage 3: Spherical advection-diffusion angular mixing survival bounds
    # Computes BOTH (a) linearized no-alpha multipole PDE upper bound AND
    # (b) full nonlinear (alpha-recombined + e+- + retardation) Strang-split spectral diffusion on S^2.
    print("\n=== Stage 3: Spherical angular-mixing survival bounds (linear no-alpha vs nonlinear alpha+e+-) ===")
    D_grid = np.concatenate([[0.0], np.logspace(-1, 2.5, 40)])  # s^-1
    th16, ph16, w16 = make_gl_grid(16, 32)
    Y6_16, modes6_16 = build_ylm_matrix(th16, ph16, lmax=6)
    Y9_16 = Y6_16[:9]
    ll1_6 = np.array([l * (l + 1.0) for (l, mv) in modes6_16], dtype=float)

    mix_rows = []
    mix_curves = []
    nl_lams16_cache = {}
    for m in MODELS_SPEC:
        cm = cached_models[m]
        t = cm["time"]
        t0 = 0.35
        tau_exp = 0.030
        if t[-1] < t0 + 0.15:
            continue
        dur = min(t[-1] - t0, 0.30)
        # Scale Gamma(t) along baseline exp_coast trajectory from r0=50 km (ref 100 km)
        r_traj, _ = wind_trajectory(t - t0, 5.0e6, tau_exp, mode="exp_coast")
        r_traj = np.where(t >= t0, r_traj, 5.0e6)
        gam_traj = cm["gam_mean"] * (1.0e7 / r_traj) ** 2
        # Convert SH vector to physical dipole amplitude vector
        y1_eq = cm["a_ye123"] * math.sqrt(3.0 / (4.0 * math.pi))
        d1_eq_t0 = float(np.linalg.norm([np.interp(t0, t, y1_eq[:, c]) for c in range(3)]))

        # GL 16x32 capture fields for exact nonlinear Strang-split mixing (verified <3e-9 vs GL 32x64)
        spm_nl = load_spec_h5(args.data_dir, m)
        lams16, _, _ = compute_capture_fields(spm_nl, Y9_16, r_cm=1.0e7, use_wm=True, bin_quad="subbin", clamp_neg=True)
        if m in ("10", "15"):
            nl_lams16_cache[m] = lams16

        amps_D = []
        amps_nl = []
        for D_om in D_grid:
            yf = solve_spherical_mixing_dipole(t, y1_eq, gam_traj, float(D_om), t0, dur, dt=0.0005)
            aD = float(np.linalg.norm(yf))
            amps_D.append(aD)
            _, aD_nl = integrate_nonlinear_mixing_rays(
                t, lams16["nu0"], lams16["nu1"], t0, tau_exp, dur, float(D_om),
                splines[50.0], rho0_map[50.0], Y6_16, ll1_6, w16,
                dt_step=0.0005, use_alpha=True, use_lepton_cap=True, use_retardation=True,
            )
            amps_nl.append(aD_nl)
            mix_curves.append({
                "model": f"{m}M",
                "D_omega_s": float(D_om),
                "d1_inf": aD,
                "d1_ratio": aD / max(amps_D[0], 1e-30),
                "d1_inf_nl": aD_nl,
                "d1_ratio_nl": aD_nl / max(amps_nl[0], 1e-30),
            })
        amps_D = np.array(amps_D)
        amps_nl = np.array(amps_nl)

        def cross_D(arr, thr, use_log=False):
            if arr[0] < thr:
                return 0.0
            if arr[-1] >= thr:
                return float(D_grid[-1])
            idx = int(np.where(arr < thr)[0][0])
            if use_log and arr[idx - 1] > 0.0 and arr[idx] > 0.0 and thr > 0.0:
                f = (math.log(thr) - math.log(arr[idx - 1])) / (math.log(arr[idx]) - math.log(arr[idx - 1]))
            else:
                f = (thr - arr[idx - 1]) / (arr[idx] - arr[idx - 1])
            return float(D_grid[idx - 1] + f * (D_grid[idx] - D_grid[idx - 1]))

        D05 = cross_D(amps_D, 0.5 * amps_D[0], use_log=False)
        D02 = cross_D(amps_D, 0.02, use_log=False)
        D01 = cross_D(amps_D, 0.01, use_log=False)
        D05_nl = cross_D(amps_nl, 0.5 * amps_nl[0], use_log=True)
        D02_nl = cross_D(amps_nl, 0.02, use_log=True)
        D01_nl = cross_D(amps_nl, 0.01, use_log=True)
        mix_rows.append({
            "model": f"{m}M",
            "explodes": m not in NON_EXPLODING,
            "t0_s": t0,
            "dur_s": dur,
            "d1_eq_t0": d1_eq_t0,
            "d1_no_mix": float(amps_D[0]),
            "D_half_s": D05,
            "D_crit_0p02_s": D02,
            "D_crit_0p01_s": D01,
            "gamma_mix_tau_half": 2.0 * D05 * tau_exp,
            "d1_no_mix_nl": float(amps_nl[0]),
            "D_half_nl_s": D05_nl,
            "D_crit_0p02_nl_s": D02_nl,
            "D_crit_0p01_nl_s": D01_nl,
            "gamma_mix_tau_half_nl": 2.0 * D05_nl * tau_exp,
        })
        print(
            f"  {m:>2}M ({'EXP' if m not in NON_EXPLODING else 'NON'}): "
            f"lin d1(0)={amps_D[0]:.4f} Dh={D05:.2f} D02={D02:.2f} D01={D01:.2f} | "
            f"nl(alpha+e+-) d1(0)={amps_nl[0]:.4f} Dh={D05_nl:.2f} D02={D02_nl:.2f} D01={D01_nl:.2f} s^-1"
        )
    pd.DataFrame(mix_rows).to_csv(os.path.join(args.out_dir, "mixing_survival_bounds.csv"), index=False)
    pd.DataFrame(mix_curves).to_csv(os.path.join(args.out_dir, "mixing_curves.csv"), index=False)

    # Cross-checks for linear and nonlinear spherical mixing solvers on 10M
    cm10 = cached_models["10"]
    res_noal = integrate_freezeout_rays(
        cm10["time"], cm10["lam0"], cm10["lam1"], 0.35, 0.030, splines[50.0], rho0_map[50.0],
        use_alpha=False, use_lepton_cap=False, use_retardation=False,
    )
    a_noal = (res_noal["Ye_final"] * w) @ Y6.T
    d1_noal = float(np.linalg.norm(alm_to_dipole_vec_and_amp(a_noal[1], a_noal[2], a_noal[3])[0]))
    d1_mix0_10 = [r["d1_no_mix"] for r in mix_rows if r["model"] == "10M"][0]
    print(f"  Cross-check 10M (no-alpha ray ODE vs linear multipole PDE D=0): {d1_noal:.5f} vs {d1_mix0_10:.5f}")

    # Strang-split nonlinear mixing verification: (a) no-alpha vs linear PDE at D=1.34, (b) lmax=6 vs 12, (c) dt=0.5 vs 0.25 ms, (d) GL16x32 vs GL32x64
    r_tr10, _ = wind_trajectory(cm10["time"] - 0.35, 5.0e6, 0.030, mode="exp_coast")
    r_tr10 = np.where(cm10["time"] >= 0.35, r_tr10, 5.0e6)
    gam_tr10 = cm10["gam_mean"] * (1.0e7 / r_tr10) ** 2
    y1_eq10 = cm10["a_ye123"] * math.sqrt(3.0 / (4.0 * math.pi))
    d1_lin_1p34 = float(np.linalg.norm(solve_spherical_mixing_dipole(cm10["time"], y1_eq10, gam_tr10, 1.34, 0.35, 0.30, dt=0.0005)))
    nl_lams16_10 = nl_lams16_cache["10"]
    _, d1_strang_noal_1p34 = integrate_nonlinear_mixing_rays(
        cm10["time"], nl_lams16_10["nu0"], nl_lams16_10["nu1"], 0.35, 0.030, 0.30, 1.34,
        splines[50.0], rho0_map[50.0], Y6_16, ll1_6, w16,
        dt_step=0.0005, use_alpha=False, use_lepton_cap=False, use_retardation=False,
    )
    nl_noal_rel = abs(d1_strang_noal_1p34 - d1_lin_1p34) / d1_lin_1p34
    _, d1_nl_g16_l6 = integrate_nonlinear_mixing_rays(
        cm10["time"], nl_lams16_10["nu0"], nl_lams16_10["nu1"], 0.35, 0.030, 0.30, 1.0,
        splines[50.0], rho0_map[50.0], Y6_16, ll1_6, w16, dt_step=0.0005,
    )
    Y12_16, modes12_16 = build_ylm_matrix(th16, ph16, lmax=12)
    ll1_12 = np.array([l * (l + 1.0) for (l, mv) in modes12_16], dtype=float)
    _, d1_nl_g16_l12 = integrate_nonlinear_mixing_rays(
        cm10["time"], nl_lams16_10["nu0"], nl_lams16_10["nu1"], 0.35, 0.030, 0.30, 1.0,
        splines[50.0], rho0_map[50.0], Y12_16, ll1_12, w16, dt_step=0.0005,
    )
    _, d1_nl_g16_dt025 = integrate_nonlinear_mixing_rays(
        cm10["time"], nl_lams16_10["nu0"], nl_lams16_10["nu1"], 0.35, 0.030, 0.30, 1.0,
        splines[50.0], rho0_map[50.0], Y6_16, ll1_6, w16, dt_step=0.00025,
    )
    _, d1_nl_g32_l6 = integrate_nonlinear_mixing_rays(
        cm10["time"], cm10["lam0"], cm10["lam1"], 0.35, 0.030, 0.30, 1.0,
        splines[50.0], rho0_map[50.0], Y6, ll1_6, w, dt_step=0.0005,
    )
    nl_mix_checks = {
        "noalpha_strang_vs_linear_D1p34_rel": float(nl_noal_rel),
        "lmax6_vs_lmax12_D1p0_abs": float(abs(d1_nl_g16_l6 - d1_nl_g16_l12)),
        "dt0p5_vs_dt0p25_D1p0_abs": float(abs(d1_nl_g16_l6 - d1_nl_g16_dt025)),
        "gl16x32_vs_gl32x64_D1p0_abs": float(abs(d1_nl_g16_l6 - d1_nl_g32_l6)),
    }
    print(
        f"  [NL mixing checks 10M] no-alpha D=1.34 rel={nl_noal_rel:.3e}, "
        f"lmax6vs12={nl_mix_checks['lmax6_vs_lmax12_D1p0_abs']:.2e}, "
        f"dt0.5vs0.25={nl_mix_checks['dt0p5_vs_dt0p25_D1p0_abs']:.2e}, "
        f"GL16vs32={nl_mix_checks['gl16x32_vs_gl32x64_D1p0_abs']:.2e}"
    )
    assert nl_mix_checks["lmax6_vs_lmax12_D1p0_abs"] < 1e-10
    assert nl_mix_checks["dt0p5_vs_dt0p25_D1p0_abs"] < 1e-5
    assert nl_mix_checks["gl16x32_vs_gl32x64_D1p0_abs"] < 1e-7

    # Expanding-wind time-dependent diffusivity check D_Omega(t) = D0 * (r0/r(t))^p (p=0,1,2) on 10M & 15M
    expanding_mix_tau = {}
    for mm in ("10", "15"):
        cmm = cached_models[mm]
        lm16 = nl_lams16_cache[mm]
        d1_0 = [r["d1_no_mix_nl"] for r in mix_rows if r["model"] == f"{mm}M"][0]
        expanding_mix_tau[f"{mm}M"] = {}
        for p_pow, plbl, hi_D in [(0.0, "const", 5.0), (1.0, "r_inv1", 50.0), (2.0, "r_inv2", 500.0)]:
            D_h = float(brentq(
                lambda D: integrate_nonlinear_mixing_rays(
                    cmm["time"], lm16["nu0"], lm16["nu1"], 0.35, 0.030, 0.30, D,
                    splines[50.0], rho0_map[50.0], Y6_16, ll1_6, w16,
                    dt_step=0.0005, D_radial_power=p_pow,
                )[1] - 0.5 * d1_0,
                0.0, hi_D, xtol=1e-3,
            ))
            _, _, tm_tot, tm_post = integrate_nonlinear_mixing_rays(
                cmm["time"], lm16["nu0"], lm16["nu1"], 0.35, 0.030, 0.30, D_h,
                splines[50.0], rho0_map[50.0], Y6_16, ll1_6, w16,
                dt_step=0.0005, D_radial_power=p_pow, return_tau_mix=True,
            )
            expanding_mix_tau[f"{mm}M"][plbl] = {
                "D0_half_s": D_h, "tau_mix_tot": tm_tot, "tau_mix_post_fo": tm_post,
            }
            print(f"  [Expanding-wind D~r^-{int(p_pow)} {mm}M] D0_half={D_h:6.2f} s^-1  tau_tot={tm_tot:.3f}  tau_post_fo={tm_post:.3f}")

    # Stage 4: Convergence & Numerical Robustness Table (10M and 15M representative, + one level beyond prod)
    print("\n=== Stage 4: Numerical Convergence Table (10M & 15M, t0=0.35s, tau=30ms) ===")
    conv_rows = []
    # 4a. Angular grid convergence (GL 8x16, 16x32, 32x64 prod, 64x128 refined, Fib 2048)
    for gname, gfn in [
        ("GL_8x16_128", lambda: make_gl_grid(8, 16)),
        ("GL_16x32_512", lambda: make_gl_grid(16, 32)),
        ("GL_32x64_2048_prod", lambda: make_gl_grid(32, 64)),
        ("GL_64x128_8192_ref", lambda: make_gl_grid(64, 128)),
        ("Fib_2048_indep", lambda: make_fibonacci_grid(2048)),
    ]:
        tg, pg, wg = gfn()
        Y6g, _ = build_ylm_matrix(tg, pg, lmax=6)
        Y9g = Y6g[:9]
        vals = {}
        for mm in ["10", "15"]:
            spm = load_spec_h5(args.data_dir, mm)
            lams_g, _, _ = compute_capture_fields(spm, Y9g, r_cm=1.0e7, use_wm=True, bin_quad="subbin", clamp_neg=True)
            res = integrate_freezeout_rays(
                spm["time"], lams_g["nu0"], lams_g["nu1"], 0.35, 0.030, splines[50.0], rho0_map[50.0],
                dt_step=0.0005, use_alpha=True, use_lepton_cap=True, use_retardation=True,
            )
            a_i = (res["Ye_final"] * wg) @ Y6g.T
            vals[mm] = float(np.linalg.norm(alm_to_dipole_vec_and_amp(a_i[1], a_i[2], a_i[3])[0]))
            vals[mm + "_ye"] = float(a_i[0] / math.sqrt(4.0 * math.pi))
        conv_rows.append({"axis": "angular_grid", "setting": gname, "d1_10M": vals["10"], "Ye_10M": vals["10_ye"], "d1_15M": vals["15"], "Ye_15M": vals["15_ye"]})
        print(f"  [ang] {gname:20s}: 10M d1={vals['10']:.8f}  15M d1={vals['15']:.8f}")

    # 4b. ODE time-step convergence + independent Radau check on 10M
    for dt_s in [0.004, 0.002, 0.001, 0.0005, 0.00025]:
        vals = {}
        for mm in ["10", "15"]:
            cm = cached_models[mm]
            res = integrate_freezeout_rays(
                cm["time"], cm["lam0"], cm["lam1"], 0.35, 0.030, splines[50.0], rho0_map[50.0],
                dt_step=dt_s, use_alpha=True, use_lepton_cap=True, use_retardation=True,
            )
            a_i = (res["Ye_final"] * w) @ Y6.T
            vals[mm] = float(np.linalg.norm(alm_to_dipole_vec_and_amp(a_i[1], a_i[2], a_i[3])[0]))
            vals[mm + "_ye"] = float(a_i[0] / math.sqrt(4.0 * math.pi))
        lbl = f"dt_{dt_s*1000:.2f}ms" + ("_prod" if dt_s == 0.0005 else ("_ref" if dt_s == 0.00025 else ""))
        conv_rows.append({"axis": "ode_dt", "setting": lbl, "d1_10M": vals["10"], "Ye_10M": vals["10_ye"], "d1_15M": vals["15"], "Ye_15M": vals["15_ye"]})
        print(f"  [dt ] {lbl:20s}: 10M d1={vals['10']:.8f}  15M d1={vals['15']:.8f}")

    # Independent scipy Radau check on 4 cardinal rays of 10M vs vectorized RK4
    T_spl, lem_spl, lep_spl = splines[50.0]
    cm10 = cached_models["10"]
    dur10 = min(cm10["time"][-1] - 0.35, 0.30)
    res_rk4 = integrate_freezeout_rays(cm10["time"], cm10["lam0"], cm10["lam1"], 0.35, 0.030, splines[50.0], rho0_map[50.0], dt_step=0.0005)
    max_radau_diff = 0.0
    for pidx in [0, 512, 1024, 1536]:
        def ode_1ray(tv, y):
            rc, rr = wind_trajectory(tv - 0.35, 5.0e6, 0.030, "exp_coast")
            tr = min(max(tv - (rc - 2.5e7) / wr.C_LIGHT, cm10["time"][0]), cm10["time"][-1])
            l0 = (1.0e7 / rc) ** 2 * float(np.interp(tr, cm10["time"], cm10["lam0"][:, pidx]))
            l1 = (1.0e7 / rc) ** 2 * float(np.interp(tr, cm10["time"], cm10["lam1"][:, pidx]))
            rho = rho0_map[50.0] * rr
            lr = float(np.clip(math.log10(max(rho, 1e1)), 1.0, 10.0))
            T = 10.0 ** float(T_spl(lr))
            lem = 10.0 ** float(lem_spl(lr))
            lep = 10.0 ** float(lep_spl(lr))
            Xn, Xp, _ = wr.saha_nse_nucleons(T, rho, float(np.clip(y[0], 1e-6, 1 - 1e-6)))
            return [(l0 + lep) * Xn - (l1 + lem) * Xp]
        sol = solve_ivp(ode_1ray, [0.35, 0.35 + dur10], [float(res_rk4["Ye_init"][pidx])], method="Radau", rtol=1e-9, atol=1e-11)
        max_radau_diff = max(max_radau_diff, abs(float(sol.y[0, -1]) - float(res_rk4["Ye_final"][pidx])))
    print(f"  [RK4 vs Radau (rtol=1e-9, exact Saha brentq)] max |dYe| = {max_radau_diff:.3e}")
    assert max_radau_diff < 1e-5, f"RK4 vs Radau mismatch: {max_radau_diff}"

    # 4c. Bin quadrature & negative-clamping sensitivity
    for cname, bq, clp in [
        ("center_clamped", "center", True),
        ("subbin_clamped_prod", "subbin", True),
        ("subbin_unclamped", "subbin", False),
    ]:
        vals = {}
        for mm in ["10", "15"]:
            spm = load_spec_h5(args.data_dir, mm)
            lg, _, _ = compute_capture_fields(spm, Y9, r_cm=1.0e7, use_wm=True, bin_quad=bq, clamp_neg=clp)
            res = integrate_freezeout_rays(spm["time"], lg["nu0"], lg["nu1"], 0.35, 0.030, splines[50.0], rho0_map[50.0], dt_step=0.0005)
            a_i = (res["Ye_final"] * w) @ Y6.T
            vals[mm] = float(np.linalg.norm(alm_to_dipole_vec_and_amp(a_i[1], a_i[2], a_i[3])[0]))
            vals[mm + "_ye"] = float(a_i[0] / math.sqrt(4.0 * math.pi))
        conv_rows.append({"axis": "bin_quad_clamp", "setting": cname, "d1_10M": vals["10"], "Ye_10M": vals["10_ye"], "d1_15M": vals["15"], "Ye_15M": vals["15_ye"]})
        print(f"  [bin] {cname:20s}: 10M d1={vals['10']:.8f} Ye={vals['10_ye']:.6f}  15M d1={vals['15']:.8f}")

    # 4d. Input time-cadence subsampling check (every 1, 2, 4, 10 ms)
    for stride in [10, 4, 2, 1]:
        vals = {}
        for mm in ["10", "15"]:
            cm = cached_models[mm]
            res = integrate_freezeout_rays(
                cm["time"][::stride], cm["lam0"][::stride], cm["lam1"][::stride],
                0.35, 0.030, splines[50.0], rho0_map[50.0], dt_step=0.0005,
            )
            a_i = (res["Ye_final"] * w) @ Y6.T
            vals[mm] = float(np.linalg.norm(alm_to_dipole_vec_and_amp(a_i[1], a_i[2], a_i[3])[0]))
            vals[mm + "_ye"] = float(a_i[0] / math.sqrt(4.0 * math.pi))
        conv_rows.append({"axis": "time_cadence", "setting": f"stride_{stride}ms", "d1_10M": vals["10"], "Ye_10M": vals["10_ye"], "d1_15M": vals["15"], "Ye_15M": vals["15_ye"]})
        print(f"  [cad] stride_{stride:2d}ms          : 10M d1={vals['10']:.8f}  15M d1={vals['15']:.8f}")

    # 4e. Exact direct lepton-rate check (no spline) vs spline at t=0.35s, 10M ray 0
    r_test, rr_test = wind_trajectory(0.015, 5.0e6, 0.030, "exp_coast")
    rho_test = rho0_map[50.0] * rr_test
    T_exact = wr.solve_T_from_s_rho(50.0, rho_test, 0.52)
    lem_ex, lep_ex = wr.lepton_capture_rates(T_exact, rho_test, 0.52, use_wm=False)
    lr_t = math.log10(rho_test)
    lem_sp = 10.0 ** float(lem_spl(lr_t))
    lep_sp = 10.0 ** float(lep_spl(lr_t))
    print(f"  [EOS/lepton spline Ye=0.52 vs Ye_ref=0.50] lem rel={abs(lem_sp-lem_ex)/lem_ex:.3e}, lep rel={abs(lep_sp-lep_ex)/lep_ex:.3e}")

    pd.DataFrame(conv_rows).to_csv(os.path.join(args.out_dir, "convergence_table.csv"), index=False)

    df_fo_le80 = df_fo[df_fo["tau_exp_ms"] <= 80.0]
    eqw_exp = df_fo[df_fo["explodes"]].groupby("model")["d1_inf"].median()
    eqw_non = df_fo[~df_fo["explodes"]].groupby("model")["d1_inf"].median()

    # Post-freeze-out quadrupole-to-dipole ratio and correlation with LESA coherence time tau_coh
    fo_exp_le80 = df_fo_le80[df_fo_le80["explodes"]]
    fo_non_le80 = df_fo_le80[~df_fo_le80["explodes"]]
    per_m_le80 = df_fo_le80.groupby("model")["d1_inf"].median().reset_index(name="med_d1_le80")
    per_m_80 = df_fo[df_fo["tau_exp_ms"] == 80.0].groupby("model").agg(
        med_d1_80=("d1_inf", "median"),
        med_Stfo_80=("survival_S_vs_eq_tfo", "median"),
    ).reset_index()
    mrg_corr = df_ye[["model", "tau_coh_ms"]].merge(per_m_le80, on="model").merge(per_m_80, on="model")
    rho_d1_le80, p_d1_le80 = spearmanr(mrg_corr["tau_coh_ms"], mrg_corr["med_d1_le80"])
    rho_d1_80, p_d1_80 = spearmanr(mrg_corr["tau_coh_ms"], mrg_corr["med_d1_80"])
    rho_Stfo_80, p_Stfo_80 = spearmanr(mrg_corr["tau_coh_ms"], mrg_corr["med_Stfo_80"])
    mp_corr_stats = {
        "strictly_frozen_le80_d2_over_d1_med_exp": float((fo_exp_le80["d2_inf"] / fo_exp_le80["d1_inf"]).median()),
        "strictly_frozen_le80_d2_over_d1_med_non": float((fo_non_le80["d2_inf"] / fo_non_le80["d1_inf"]).median()),
        "strictly_frozen_le80_frac_d1_gt_d2_exp": float((fo_exp_le80["d1_inf"] > fo_exp_le80["d2_inf"]).mean()),
        "strictly_frozen_le80_frac_d1_gt_d2_non": float((fo_non_le80["d1_inf"] > fo_non_le80["d2_inf"]).mean()),
        "med_cos_vs_eln_tfo_exp": float(df_fo[df_fo["explodes"]]["cos_vs_eln_tfo"].median()),
        "med_cos_vs_eln_tfo_non": float(df_fo[~df_fo["explodes"]]["cos_vs_eln_tfo"].median()),
        "spearman_tau_coh_vs_med_d1_le80": {"rho": float(rho_d1_le80), "p": float(p_d1_le80), "n": int(len(mrg_corr))},
        "spearman_tau_coh_vs_med_d1_80ms": {"rho": float(rho_d1_80), "p": float(p_d1_80), "n": int(len(mrg_corr))},
        "spearman_tau_coh_vs_med_Stfo_80ms": {"rho": float(rho_Stfo_80), "p": float(p_Stfo_80), "n": int(len(mrg_corr))},
    }
    print(f"  [Post-FO d2/d1 (tau<=80ms)] EXP med={mp_corr_stats['strictly_frozen_le80_d2_over_d1_med_exp']:.3f} (d1>d2: {100*mp_corr_stats['strictly_frozen_le80_frac_d1_gt_d2_exp']:.1f}%) | "
          f"NON med={mp_corr_stats['strictly_frozen_le80_d2_over_d1_med_non']:.3f} (d1>d2: {100*mp_corr_stats['strictly_frozen_le80_frac_d1_gt_d2_non']:.1f}%)")
    print(f"  [Spearman vs tau_coh (n=9)] d1(tau<=80ms): rho={rho_d1_le80:+.3f} (p={p_d1_le80:.4f}) | d1(80ms): rho={rho_d1_80:+.3f} (p={p_d1_80:.4f}) | S_tfo(80ms): rho={rho_Stfo_80:+.3f} (p={p_Stfo_80:.4f})")
    print(f"  [Strictly frozen tau<=80ms] EXP(n={int(df_fo_le80['explodes'].sum())}) med={df_fo_le80[df_fo_le80['explodes']]['d1_inf'].median():.4f} "
          f"(>=0.01: {np.mean(df_fo_le80[df_fo_le80['explodes']]['d1_inf']>=0.01):.2f}, >=0.02: {np.mean(df_fo_le80[df_fo_le80['explodes']]['d1_inf']>=0.02):.2f}) | "
          f"NON(n={int((~df_fo_le80['explodes']).sum())}) med={df_fo_le80[~df_fo_le80['explodes']]['d1_inf'].median():.4f} "
          f"(>=0.01: {np.mean(df_fo_le80[~df_fo_le80['explodes']]['d1_inf']>=0.01):.2f}, >=0.02: {np.mean(df_fo_le80[~df_fo_le80['explodes']]['d1_inf']>=0.02):.2f}) | "
          f"max(Gam*tau)={df_fo_le80['gamma_final_tau'].max():.4f}, max(T_end)={df_fo_le80['T_final_MeV'].max():.3f} MeV")
    print(f"  [Equal-model-weighted med d1_inf] EXP={eqw_exp.median():.4f}  NON={eqw_non.median():.4f}")

    # Save master JSON summary
    summary = {
        "problem_id": "PC-004778",
        "scope": "partial — neutrino-forcing weak-rate freeze-out survival & angular-mixing bounds from Princeton/Fornax 2019-2020 l=0,1,2 archive (9 spectral + 2 energy-integrated models, t <= 1.042 s). NOT direct 3D hydrodynamic ejecta tracer data.",
        "self_tests": tests,
        "rk4_vs_radau_10M_max_dYe": float(max_radau_diff),
        "no_alpha_ray_vs_mix0_10M": {"ray_ode": float(d1_noal), "linear_pde_D0": float(d1_mix0_10)},
        "nonlinear_mixing_checks_10M": nl_mix_checks,
        "expanding_wind_mixing_tau_half": expanding_mix_tau,
        "post_fo_multipole_and_coherence_corr": mp_corr_stats,
        "lepton_spline_Ye052_vs_Ye050_rel": {
            "lam_em_p": float(abs(lem_sp - lem_ex) / lem_ex),
            "lam_ep_n": float(abs(lep_sp - lep_ex) / lep_ex),
        },
        "runtime_sec": round(time.time() - t_start, 2),
        "headline": {
            "n_models_eln": len(MODELS_ALL),
            "n_models_spectral": len(MODELS_SPEC),
            "n_exploding_spec": int(df_ye["explodes"].sum()),
            "n_nonexploding_spec": int((~df_ye["explodes"]).sum()),
            "n_fo_configs_total": int(len(df_fo)),
            "config_counts_per_model": {k: int(v) for k, v in df_fo.groupby("model").size().to_dict().items()},
            "med_d1_Ye_eq_exploding": float(df_ye[df_ye["explodes"]]["med_d1_Ye_eq"].median()),
            "med_d1_Ye_eq_nonexploding": float(df_ye[~df_ye["explodes"]]["med_d1_Ye_eq"].median()),
            "med_E_amp_ratio_all": float(df_ye["med_E_amp_ratio"].median()),
            "med_d1_inf_exploding": float(df_fo[df_fo["explodes"]]["d1_inf"].median()),
            "med_d1_inf_nonexploding": float(df_fo[~df_fo["explodes"]]["d1_inf"].median()),
            "equal_model_med_d1_inf_exploding": float(eqw_exp.median()),
            "equal_model_med_d1_inf_nonexploding": float(eqw_non.median()),
            "frac_d1_inf_ge_0p01_exploding": float(np.mean(df_fo[df_fo["explodes"]]["d1_inf"] >= 0.01)),
            "frac_d1_inf_ge_0p01_nonexploding": float(np.mean(df_fo[~df_fo["explodes"]]["d1_inf"] >= 0.01)),
            "frac_d1_inf_ge_0p02_exploding": float(np.mean(df_fo[df_fo["explodes"]]["d1_inf"] >= 0.02)),
            "frac_d1_inf_ge_0p02_nonexploding": float(np.mean(df_fo[~df_fo["explodes"]]["d1_inf"] >= 0.02)),
            "strictly_frozen_le_80ms": {
                "n_exp": int(df_fo_le80["explodes"].sum()),
                "n_non": int((~df_fo_le80["explodes"]).sum()),
                "med_d1_exp": float(df_fo_le80[df_fo_le80["explodes"]]["d1_inf"].median()),
                "med_d1_non": float(df_fo_le80[~df_fo_le80["explodes"]]["d1_inf"].median()),
                "frac_ge_0p01_exp": float(np.mean(df_fo_le80[df_fo_le80["explodes"]]["d1_inf"] >= 0.01)),
                "frac_ge_0p02_exp": float(np.mean(df_fo_le80[df_fo_le80["explodes"]]["d1_inf"] >= 0.02)),
                "frac_ge_0p01_non": float(np.mean(df_fo_le80[~df_fo_le80["explodes"]]["d1_inf"] >= 0.01)),
                "frac_ge_0p02_non": float(np.mean(df_fo_le80[~df_fo_le80["explodes"]]["d1_inf"] >= 0.02)),
                "max_gamma_final_tau": float(df_fo_le80["gamma_final_tau"].max()),
                "max_T_final_MeV": float(df_fo_le80["T_final_MeV"].max()),
            },
            "med_survival_S_exploding": float(df_fo[df_fo["explodes"]]["survival_S_vs_eq0"].median()),
            "med_survival_S_nonexploding": float(df_fo[~df_fo["explodes"]]["survival_S_vs_eq0"].median()),
            "med_D_half_exploding_s": float(pd.DataFrame(mix_rows).query("explodes")["D_half_s"].median()),
            "med_D_half_nonexploding_s": float(pd.DataFrame(mix_rows).query("not explodes")["D_half_s"].median()),
            "med_D_half_nl_exploding_s": float(pd.DataFrame(mix_rows).query("explodes")["D_half_nl_s"].median()),
            "med_D_half_nl_nonexploding_s": float(pd.DataFrame(mix_rows).query("not explodes")["D_half_nl_s"].median()),
        },
    }
    with open(os.path.join(args.out_dir, "summary.json"), "w") as f:
        json.dump(summary, f, indent=2)

    # Generate 4 crisp diagnostic figures
    make_figures(args.out_dir, cached_models, df_ye, df_fo, pd.DataFrame(mix_rows), pd.DataFrame(mix_curves))
    print(f"\nDONE in {summary['runtime_sec']:.1f} s -> {args.out_dir}")


def make_figures(out_dir, cached_models, df_ye, df_fo, df_mix, df_mcurves):
    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.25})

    # Fig 1: Time evolution of dipole forcing Delta Y_e^(1),eq(t) for exploding vs non-exploding models
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4), sharey=True)
    for m in MODELS_SPEC:
        cm = cached_models[m]
        ax = axes[1] if m in NON_EXPLODING else axes[0]
        ax.plot(cm["time"], cm["d1_amp"], lw=1.4, label=f"{m} $M_\\odot$")
    axes[0].set_title("Exploding 3D Fornax Models (6 spectral)")
    axes[1].set_title("Non-Exploding / Spiral-SASI Models (3 spectral)")
    for ax in axes:
        ax.set_xlabel("Time post-bounce [s]")
        ax.set_xlim(0.0, 1.05)
        ax.axhline(0.01, color="k", ls=":", lw=0.9, label="0.01" if ax is axes[0] else None)
        ax.axhline(0.02, color="k", ls="--", lw=0.9, label="0.02" if ax is axes[0] else None)
        ax.legend(fontsize=8, ncol=2, loc="upper left")
    axes[0].set_ylabel(r"Weak-rate equilibrium dipole $\Delta Y_e^{(1),\mathrm{eq}}$")
    axes[0].set_ylim(0.0, 0.14)
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig1_ye_eq_dipole_evolution.png"), dpi=160)
    plt.close(fig)

    # Fig 2: L-E dipole ratio (energy-dipole amplification/cancellation) & alignment with ELN
    from matplotlib.patches import Patch
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.3))
    x = np.arange(len(df_ye))
    cols = ["#1f77b4" if e else "#d62728" for e in df_ye["explodes"]]
    axes[0].bar(x - 0.18, df_ye["med_d1_lum_only"], width=0.35, color="#c7c7c7", edgecolor="#333", label="Luminosity dipole only")
    axes[0].bar(x + 0.18, df_ye["med_d1_Ye_eq"], width=0.35, color=cols, edgecolor="#333")
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(df_ye["model"])
    axes[0].set_ylabel(r"Median $\Delta Y_e^{(1),\mathrm{eq}}$ ($t \geq 0.25$ s)")
    axes[0].set_title(r"Luminosity-Only vs. Full Spectral $Y_e^{\mathrm{eq}}$ Dipole")
    axes[0].legend(handles=[
        Patch(facecolor="#c7c7c7", edgecolor="#333", label="Luminosity dipole only"),
        Patch(facecolor="#1f77b4", edgecolor="#333", label=r"Full spectral (EXP)"),
        Patch(facecolor="#d62728", edgecolor="#333", label=r"Full spectral (NON/SASI)"),
    ], fontsize=8)

    axes[1].bar(x, df_ye["med_cos_with_ELN"], color=cols, edgecolor="#333")
    axes[1].axhline(0.0, color="k", lw=0.8)
    axes[1].set_xticks(x)
    axes[1].set_xticklabels(df_ye["model"])
    axes[1].set_ylim(-1.05, 1.05)
    axes[1].set_ylabel(r"Median $\cos\theta(\hat{d}_{Y_e^{\mathrm{eq}}}, \hat{d}_{\mathrm{ELN}})$")
    axes[1].set_title(r"Alignment: Weak-Rate $Y_e^{\mathrm{eq}}$ vs. Energy-Int. ELN Dipole")
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig2_spectral_vs_eln_dipole.png"), dpi=160)
    plt.close(fig)

    # Fig 3: Surviving post-freeze-out dipole d1_inf vs tau_exp and exploding vs SASI
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.3))
    for grp_flag, lbl, col, mk in [(True, "Exploding (6)", "#1f77b4", "o"), (False, "Non-exploding SASI (3)", "#d62728", "s")]:
        sub = df_fo[df_fo["explodes"] == grp_flag]
        taus = sorted(sub["tau_exp_ms"].unique())
        meds = [sub[sub["tau_exp_ms"] == tv]["d1_inf"].median() for tv in taus]
        p16 = [sub[sub["tau_exp_ms"] == tv]["d1_inf"].quantile(0.16) for tv in taus]
        p84 = [sub[sub["tau_exp_ms"] == tv]["d1_inf"].quantile(0.84) for tv in taus]
        axes[0].errorbar(taus, meds, yerr=[np.array(meds) - np.array(p16), np.array(p84) - np.array(meds)],
                         fmt=f"{mk}-", color=col, capsize=4, lw=1.6, label=lbl)
        axes[1].scatter(sub["t0_s"], sub["d1_inf"], c=col, marker=mk, alpha=0.65, s=26, label=lbl)
    axes[0].set_xscale("log")
    axes[0].axhline(0.01, color="k", ls=":", lw=0.9)
    axes[0].axhline(0.02, color="k", ls="--", lw=0.9)
    axes[0].set_xlabel(r"Expansion timescale $\tau_{\mathrm{exp}}$ [ms]")
    axes[0].set_ylabel(r"Frozen dipole $\Delta Y_e^{(1),\infty}$ (median, 16–84%)")
    axes[0].set_title(r"Post-Freeze-Out Dipole vs. $\tau_{\mathrm{exp}}$ ($s=50\,k_B$)")
    axes[0].legend(fontsize=8)
    axes[1].axhline(0.01, color="k", ls=":", lw=0.9)
    axes[1].axhline(0.02, color="k", ls="--", lw=0.9)
    axes[1].set_xlabel(r"Outflow launch epoch $t_0$ [s]")
    axes[1].set_ylabel(r"Frozen dipole $\Delta Y_e^{(1),\infty}$")
    axes[1].set_title(r"Frozen Dipole vs. Launch Epoch (All $\tau_{\mathrm{exp}}$)")
    axes[1].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig3_freezeout_survival.png"), dpi=160)
    plt.close(fig)

    # Fig 4: Turbulent angular-mixing attenuation curves: nonlinear (alpha+e+-) vs linearized no-alpha upper bound
    fig, axes = plt.subplots(1, 2, figsize=(12.0, 4.6), sharey=True)
    exp_palette = ["#084594", "#2171b5", "#4292c6", "#2ca02c", "#17becf"]
    non_palette = ["#a50f15", "#de2d26", "#fb6a4a"]
    for ax, col_y, title in [
        (axes[0], "d1_inf_nl", r"Full Nonlinear ($\alpha + e^\pm$) Mixing Bound"),
        (axes[1], "d1_inf", r"Linearized No-$\alpha$ Upper Bound"),
    ]:
        ei = ni = 0
        for _, row in df_mix.iterrows():
            mm = row["model"]
            sub = df_mcurves[(df_mcurves["model"] == mm) & (df_mcurves["D_omega_s"] > 0)]
            if row["explodes"]:
                col = exp_palette[ei % len(exp_palette)]
                ls = "-"
                mk = ["o", "s", "^", "D", "v"][ei % 5]
                ei += 1
            else:
                col = non_palette[ni % len(non_palette)]
                ls = "--"
                mk = ["P", "X", "*"][ni % 3]
                ni += 1
            ax.plot(sub["D_omega_s"], sub[col_y], color=col, ls=ls, lw=1.6, marker=mk, markevery=5, ms=4.5,
                    label=f"{mm} ({'EXP' if row['explodes'] else 'SASI'}, Δt={row['dur_s']:.2f}s)")
        ax.set_xscale("log")
        ax.axhline(0.01, color="k", ls=":", lw=0.9, label="0.01 threshold")
        ax.axhline(0.02, color="k", ls="--", lw=0.9, label="0.02 threshold")
        ax.set_xlabel(r"Lateral turbulent angular diffusivity $D_\Omega$ [s$^{-1}$]")
        ax.set_title(title)
    axes[0].set_ylabel(r"Frozen dipole amplitude $\Delta Y_e^{(1),\infty}$")
    axes[1].legend(fontsize=7.5, ncol=2, loc="upper right")
    fig.suptitle(r"Spherical Advection–Diffusion Survival Bounds ($t_0=0.35$ s, $\tau_{\mathrm{exp}}=30$ ms)", fontsize=11)
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig4_mixing_survival_curves.png"), dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    main()

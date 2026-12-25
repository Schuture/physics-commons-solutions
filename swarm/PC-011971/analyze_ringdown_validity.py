"""Map unbiased ringdown validity start times X(q, chi, SNR; S) on SXS v3.0 NR data.

Computes, for every simulation in data/catalog_summary.json and every mode set S:
  - Exact mismatch M(t0) and residual SNR fraction rho_res(t0) / rho_peak
  - Exact nonlinear MLE (variable projection) systematic biases for:
      (1) Theory-specific Kerr remnant parameters (M_f, chi_f)
      (2) Theory-agnostic fundamental (f_220, tau_220) [higher modes fixed at Kerr]
      (3) No-hair spectroscopy test (M_f, chi_f, df_221, dtau_221) [for N >= 1]
  - Fixed-frequency complex amplitude extraction C_{lmn}^{ref}(t0) and Fisher errors,
    separating genuine constant-amplitude QNM recovery from overtone overfitting
  - Exact LSA (Volkel & Dhani 2025) bias predictions (both best-fit and asymptotic
    residual definitions) for direct comparison with exact nonlinear MLE
  - Pythagorean decomposition: rho_sys,inf^2 = rho_res^2 + rho_abs,inf^2
  - Validity start times X(rho_peak) for GoF/mismatch, (M_f, chi_f), (f_220, tau_220),
    no-hair (df_221, dtau_221), and amplitude consistency (2,2,0), (2,2,1), (2,2,2),
    plus phase-maximized NR resolution mismatch floor (Lev_hi vs Lev_lo).

Units: M_f = 1, t = 0 at quadratic-refined peak of |h_{22}(t)|.
Inner product: <a|b>_{t0} = sigma^{-2} Re int_{t0}^{T_end} a(t) b*(t) dt,
with sigma = ||h||_0 / rho_peak so rho(t0) = rho_peak * ||h||_{t0} / ||h||_0.
"""

import json
import os
import time
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import least_squares

from kerr_qnm import qnm_omega, qnm_mixing

BASE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE, "data")
OUT_DIR = os.path.join(BASE, "results")

# Cached Kerr QNM lookup table for fast finite-difference derivatives & optimization
_QNM_SPLINES = {}


def build_qnm_splines(modes, a_min=-0.25, a_max=0.985, n_pts=248):
    """Precompute exact Leaver Kerr QNMs on a dense spin grid with cubic splines."""
    a_grid = np.linspace(a_min, a_max, n_pts)
    for (ell, m, n) in modes:
        if (ell, m, n) in _QNM_SPLINES:
            continue
        vals = np.empty(n_pts, dtype=np.complex128)
        # Seed from a=0 outward in both directions for smooth & fast continuation
        i0 = int(np.argmin(np.abs(a_grid)))
        om = qnm_omega(ell, m, n, a_grid[i0])
        vals[i0] = om
        om_p = om
        for i in range(i0 + 1, n_pts):
            if m < 0:
                om_p = -np.conj(qnm_omega(ell, -m, n, -a_grid[i], guess=-np.conj(om_p)))
            else:
                om_p = qnm_omega(ell, m, n, a_grid[i], guess=om_p)
            vals[i] = om_p
        om_m = om
        for i in range(i0 - 1, -1, -1):
            if m < 0:
                om_m = -np.conj(qnm_omega(ell, -m, n, -a_grid[i], guess=-np.conj(om_m)))
            else:
                om_m = qnm_omega(ell, m, n, a_grid[i], guess=om_m)
            vals[i] = om_m
        _QNM_SPLINES[(ell, m, n)] = (
            CubicSpline(a_grid, vals.real),
            CubicSpline(a_grid, vals.imag),
        )


def eval_qnm(mode, a):
    sr, si = _QNM_SPLINES[mode]
    return complex(float(sr(a)), float(si(a)))


def eval_qnm_da(mode, a):
    sr, si = _QNM_SPLINES[mode]
    return complex(float(sr(a, 1)), float(si(a, 1)))


def trapz_weights(t):
    w = np.zeros_like(t, dtype=np.float64)
    dt = np.diff(t)
    w[:-1] += 0.5 * dt
    w[1:] += 0.5 * dt
    return w


def varproj_fit(t, y, w, omegas, t0):
    """Exact linear least squares (weighted) for h(t) = sum_k c_k exp(-i om_k (t - t0)).

    Returns (c_at_t0, h_fit, res, gram_real, C_ref_at_0).
    Here design matrix for real parameters p = [Re(c_0), Im(c_0), ...] gives
    exact unit-noise Fisher matrix gram_real = Re(Phi^H W Phi) (size 2K x 2K).
    """
    tau = t - t0
    sw = np.sqrt(w)
    # Basis columns: B[:, k] = exp(-i * om_k * tau)
    B = np.exp(-1j * np.outer(tau, omegas))
    Bw = B * sw[:, None]
    yw = y * sw
    c, _, _, _ = np.linalg.lstsq(Bw, yw, rcond=None)
    h_fit = B @ c
    res = y - h_fit
    # Complex Gram matrix G = B^H W B -> real Fisher block for [Re c_k, Im c_k]
    G = Bw.conj().T @ Bw
    K = len(omegas)
    F = np.empty((2 * K, 2 * K), dtype=np.float64)
    # <Re(c_j) e_j | Re(c_k) e_k> = Re(G_{jk}), <Re(c_j) e_j | i Im(c_k) e_k> = Re(i G_{jk}) = -Im(G_{jk})
    # <i Im(c_j) e_j | Re(c_k) e_k> = Re(-i G_{jk}) = Im(G_{jk}), <i Im(c_j) e_j | i Im(c_k) e_k> = Re(G_{jk})
    F[0::2, 0::2] = G.real
    F[0::2, 1::2] = -G.imag
    F[1::2, 0::2] = G.imag
    F[1::2, 1::2] = G.real
    # Extrapolate complex amplitude back to t_ref = 0: c_k exp(-i om_k (t - t0)) = (c_k exp(+i om_k t0)) exp(-i om_k t)
    C_ref = c * np.exp(1j * np.asarray(omegas) * t0)
    return c, h_fit, res, F, C_ref


def basis_and_derivs_kerr(t, t0, Mf, chif, modes):
    """Return weighted residual-Jacobian building blocks for Kerr remnant (Mf, chif)."""
    tau = t - t0
    oms = np.array([eval_qnm(md, chif) / Mf for md in modes], dtype=np.complex128)
    dom_dM = -oms / Mf
    dom_dchi = np.array([eval_qnm_da(md, chif) / Mf for md in modes], dtype=np.complex128)
    B = np.exp(-1j * np.outer(tau, oms))
    return oms, dom_dM, dom_dchi, B


def safe_inv_fisher(F):
    """Diagonal-preconditioned inversion of symmetric PSD Fisher matrix."""
    d = np.sqrt(np.maximum(np.diag(F), 0.0))
    d_safe = np.where(d > 0.0, d, 1.0)
    Fs = F / np.outer(d_safe, d_safe)
    try:
        ev = np.linalg.eigvalsh(Fs)
        cond = float(ev[-1] / max(ev[0], 1e-300)) if ev[0] > 0 else np.inf
    except np.linalg.LinAlgError:
        cond = np.inf
    if np.isfinite(cond) and cond < 1e13:
        try:
            cov_s = np.linalg.inv(Fs)
        except np.linalg.LinAlgError:
            cov_s = np.linalg.pinv(Fs, rcond=1e-12)
    else:
        cov_s = np.linalg.pinv(Fs, rcond=1e-12)
    cov = cov_s / np.outer(d_safe, d_safe)
    cov = 0.5 * (cov + cov.T)
    return cov, cond


def estimate_and_remove_dc(t, h, chif, T_fit_lo=None, snr_thr=5.0):
    """Fit h(t) = c0 + C220 * exp(-i * omega_220 * t) + C320 * exp(-i * omega_320 * t)
    on late ringdown tail. Removes constant SXS v3.0 m=2 displacement-memory / BMS
    offset c0 when detected at > snr_thr significance.
    """
    t_end = float(t[-1])
    if T_fit_lo is None:
        T_fit_lo = max(35.0, t_end - 65.0)
    m = t >= T_fit_lo
    if np.sum(m) < 30:
        return h, 0.0 + 0.0j, 0.0
    tm, hm = t[m], h[m]
    if chif > 0.85:
        m2 = t >= max(65.0, t_end - 60.0)
        if np.sum(m2) >= 30:
            tm, hm = t[m2], h[m2]
    om220 = eval_qnm((2, 2, 0), chif)
    om320 = eval_qnm((3, 2, 0), chif)
    B = np.column_stack([
        np.ones(len(tm), dtype=np.complex128),
        np.exp(-1j * om220 * (tm - tm[0])),
        np.exp(-1j * om320 * (tm - tm[0])),
    ])
    c, _, _, _ = np.linalg.lstsq(B, hm, rcond=None)
    res = hm - B @ c
    s2 = float(np.sum(np.abs(res) ** 2)) / max(len(tm) - 3, 1)
    G_inv = np.linalg.pinv(B.conj().T @ B)
    se_c0 = float(np.sqrt(max(s2 * G_inv[0, 0].real, 1e-30)))
    c0 = complex(c[0])
    sig = abs(c0) / se_c0 if se_c0 > 0 else 0.0
    if sig >= snr_thr and abs(c0) < 5e-3:
        return h - c0, c0, float(sig)
    return h, 0.0 + 0.0j, float(sig)


def fit_kerr_and_fisher(t, y, w, t0, chif_true, modes, Mf_init=1.0, chif_init=None,
                        a_bounds=(-0.20, 0.98)):
    """Exact nonlinear MLE for (Mf, chif, {c_k}) via variable projection + exact Fisher."""
    if chif_init is None:
        chif_init = chif_true
    sw = np.sqrt(w)
    yw = y * sw
    tau = t - t0

    def res_vec(x):
        Mf, chif = x[0], x[1]
        oms = np.array([eval_qnm(md, chif) / Mf for md in modes], dtype=np.complex128)
        B = np.exp(-1j * np.outer(tau, oms))
        Bw = B * sw[:, None]
        c, _, _, _ = np.linalg.lstsq(Bw, yw, rcond=None)
        rw = Bw @ c - yw
        return np.concatenate([rw.real, rw.imag])

    # Run from true parameters (and clamp bounds)
    x0 = np.array([Mf_init, np.clip(chif_init, a_bounds[0] + 1e-4, a_bounds[1] - 1e-4)])
    sol = least_squares(res_vec, x0, bounds=([0.5, a_bounds[0]], [2.0, a_bounds[1]]),
                        ftol=1e-13, xtol=1e-13, gtol=1e-13, max_nfev=250)
    Mf_hat, chif_hat = float(sol.x[0]), float(sol.x[1])
    oms_hat = np.array([eval_qnm(md, chif_hat) / Mf_hat for md in modes], dtype=np.complex128)
    c_hat, h_hat, res_hat, _, C_ref_hat = varproj_fit(t, y, w, oms_hat, t0)
    rss = float(np.sum(w * np.abs(res_hat) ** 2))
    norm_y2 = float(np.sum(w * np.abs(y) ** 2))
    norm_h2 = float(np.sum(w * np.abs(h_hat) ** 2))
    ov = float(np.sum(w * np.real(y * np.conj(h_hat))))
    mismatch = float(1.0 - ov / np.sqrt(max(norm_y2 * norm_h2, 1e-300)))

    # Compute exact unit-noise Fisher matrix & LSA bias at true Kerr params (with best-fit c at true params!)
    oms_t, dom_dM, dom_dchi, B_t = basis_and_derivs_kerr(t, t0, 1.0, chif_true, modes)
    c_t, h_t, res_t, _, C_ref_t = varproj_fit(t, y, w, oms_t, t0)
    # Full Jacobian J of h with respect to [Mf, chif, Re c_0, Im c_0, ...]
    K = len(modes)
    d_dM = (B_t * (-1j * tau[:, None])) @ (c_t * dom_dM)
    d_dchi = (B_t * (-1j * tau[:, None])) @ (c_t * dom_dchi)
    J = np.empty((len(t), 2 + 2 * K), dtype=np.complex128)
    J[:, 0] = d_dM
    J[:, 1] = d_dchi
    for k in range(K):
        J[:, 2 + 2 * k] = B_t[:, k]
        J[:, 2 + 2 * k + 1] = 1j * B_t[:, k]
    Jw = J * sw[:, None]
    F = np.real(Jw.conj().T @ Jw)
    cov, cond = safe_inv_fisher(F)
    sig_Mf = float(np.sqrt(max(cov[0, 0], 0.0)))
    sig_chi = float(np.sqrt(max(cov[1, 1], 0.0)))
    # LSA bias using best-fit amplitudes at true params (res_t = y - h_t)
    rhs_lsa = np.real(Jw.conj().T @ (res_t * sw))
    dtheta_lsa = cov @ rhs_lsa
    # Check local hit of optimizer bound
    hit_bound = bool(chif_hat <= a_bounds[0] + 1e-3 or chif_hat >= a_bounds[1] - 1e-3 or Mf_hat <= 0.505 or Mf_hat >= 1.995)

    # Also compute inverse-cov of (Mf, chif) marginalized block for exact 2D Mahalanobis bias
    cov_2 = cov[:2, :2]
    d2 = np.array([Mf_hat - 1.0, chif_hat - chif_true])
    try:
        ic2, _ = safe_inv_fisher(cov_2)
        mahal_2 = float(np.sqrt(max(d2 @ ic2 @ d2, 0.0)))
    except Exception:
        mahal_2 = np.nan

    return {
        "Mf_hat": Mf_hat,
        "chif_hat": chif_hat,
        "dMf": Mf_hat - 1.0,
        "dchif": chif_hat - chif_true,
        "sig_Mf_u1": sig_Mf,
        "sig_chif_u1": sig_chi,
        "dMf_lsa": float(dtheta_lsa[0]),
        "dchif_lsa": float(dtheta_lsa[1]),
        "mahal_2_u1": mahal_2,
        "mismatch": mismatch,
        "rss": rss,
        "norm_y2": norm_y2,
        "hit_bound": hit_bound,
        "cond": cond,
        "C_ref_true_om": C_ref_t,
        "cov_full_u1": cov,
        "F_full_u1": F,
    }


def fit_agnostic_220_and_fisher(t, y, w, t0, chif_true, modes):
    """Theory-agnostic free (f_220, tau_220) with any additional modes fixed at Kerr.

    Note: omega_220 = omegaR - i * gamma, with f = omegaR/(2*pi), tau = 1/gamma.
    Fractional errors: df/f = d(omegaR)/omegaR, dtau/tau = -d(gamma)/gamma.
    """
    sw = np.sqrt(w)
    yw = y * sw
    tau = t - t0
    oms_true = np.array([eval_qnm(md, chif_true) for md in modes], dtype=np.complex128)
    omR_t = oms_true[0].real
    ga_t = -oms_true[0].imag

    def res_vec(x):
        oms = oms_true.copy()
        oms[0] = x[0] - 1j * x[1]
        B = np.exp(-1j * np.outer(tau, oms))
        Bw = B * sw[:, None]
        c, _, _, _ = np.linalg.lstsq(Bw, yw, rcond=None)
        rw = Bw @ c - yw
        return np.concatenate([rw.real, rw.imag])

    x0 = np.array([omR_t, ga_t])
    sol = least_squares(res_vec, x0, bounds=([0.05 * omR_t, 0.05 * ga_t], [3.0 * omR_t, 5.0 * ga_t]),
                        ftol=1e-13, xtol=1e-13, gtol=1e-13, max_nfev=250)
    omR_hat, ga_hat = float(sol.x[0]), float(sol.x[1])
    # Exact Fisher at true freqs (parameterized by fractional df = d(omR)/omR, dtau = -d(ga)/ga)
    c_t, _, res_t, _, _ = varproj_fit(t, y, w, oms_true, t0)
    B_t = np.exp(-1j * np.outer(tau, oms_true))
    K = len(modes)
    J = np.empty((len(t), 2 + 2 * K), dtype=np.complex128)
    # d(om_0)/d(df) = omR_t, d(om_0)/d(dtau) = +i * ga_t (since ga = ga_t / (1+dtau) => d(-i ga)/d(dtau) = +i ga_t)
    J[:, 0] = B_t[:, 0] * (-1j * tau * c_t[0] * omR_t)
    J[:, 1] = B_t[:, 0] * (-1j * tau * c_t[0] * (1j * ga_t))
    for k in range(K):
        J[:, 2 + 2 * k] = B_t[:, k]
        J[:, 2 + 2 * k + 1] = 1j * B_t[:, k]
    Jw = J * sw[:, None]
    F = np.real(Jw.conj().T @ Jw)
    cov, _ = safe_inv_fisher(F)
    rhs = np.real(Jw.conj().T @ (res_t * sw))
    dl = cov @ rhs
    df_hat = (omR_hat - omR_t) / omR_t
    dtau_hat = (1.0 / ga_hat - 1.0 / ga_t) / (1.0 / ga_t)
    sig_df = float(np.sqrt(max(cov[0, 0], 0.0)))
    sig_dtau = float(np.sqrt(max(cov[1, 1], 0.0)))
    return {
        "df220": float(df_hat),
        "dtau220": float(dtau_hat),
        "sig_df220_u1": sig_df,
        "sig_dtau220_u1": sig_dtau,
        "df220_lsa": float(dl[0]),
        "dtau220_lsa": float(dl[1]),
    }


def fit_nohair_221_and_fisher(t, y, w, t0, chif_true, modes):
    """Standard no-hair test: (Mf, chif, df_221, dtau_221) with (2,2,1) at index 1."""
    sw = np.sqrt(w)
    yw = y * sw
    tau = t - t0
    assert modes[1] == (2, 2, 1)

    def get_oms(x):
        Mf, chif, df1, dtau1 = x
        oms = np.array([eval_qnm(md, chif) / Mf for md in modes], dtype=np.complex128)
        om1 = oms[1]
        oms[1] = om1.real * (1.0 + df1) + 1j * om1.imag / (1.0 + dtau1)
        return oms

    def res_vec(x):
        oms = get_oms(x)
        B = np.exp(-1j * np.outer(tau, oms))
        Bw = B * sw[:, None]
        c, _, _, _ = np.linalg.lstsq(Bw, yw, rcond=None)
        rw = Bw @ c - yw
        return np.concatenate([rw.real, rw.imag])

    x0 = np.array([1.0, np.clip(chif_true, -0.19, 0.979), 0.0, 0.0])
    sol = least_squares(res_vec, x0, bounds=([0.5, -0.20, -0.5, -0.5], [2.0, 0.98, 0.8, 0.8]),
                        ftol=1e-12, xtol=1e-12, gtol=1e-12, max_nfev=300)
    Mf_h, chif_h, df1_h, dtau1_h = map(float, sol.x)
    # Fisher at true params
    oms_t, dom_dM, dom_dchi, B_t = basis_and_derivs_kerr(t, t0, 1.0, chif_true, modes)
    c_t, _, res_t, _, _ = varproj_fit(t, y, w, oms_t, t0)
    K = len(modes)
    J = np.empty((len(t), 4 + 2 * K), dtype=np.complex128)
    J[:, 0] = (B_t * (-1j * tau[:, None])) @ (c_t * dom_dM)
    J[:, 1] = (B_t * (-1j * tau[:, None])) @ (c_t * dom_dchi)
    # d(om_1)/d(df1) = om1.real, d(om_1)/d(dtau1) = -i * om1.imag
    J[:, 2] = B_t[:, 1] * (-1j * tau * c_t[1] * oms_t[1].real)
    J[:, 3] = B_t[:, 1] * (-1j * tau * c_t[1] * (-1j * oms_t[1].imag))
    for k in range(K):
        J[:, 4 + 2 * k] = B_t[:, k]
        J[:, 4 + 2 * k + 1] = 1j * B_t[:, k]
    Jw = J * sw[:, None]
    F = np.real(Jw.conj().T @ Jw)
    cov, _ = safe_inv_fisher(F)
    return {
        "Mf_nh": Mf_h, "chif_nh": chif_h,
        "df221": df1_h, "dtau221": dtau1_h,
        "sig_df221_u1": float(np.sqrt(max(cov[2, 2], 0.0))),
        "sig_dtau221_u1": float(np.sqrt(max(cov[3, 3], 0.0))),
        "hit_bound_nh": bool(abs(df1_h) > 0.49 or df1_h > 0.79 or abs(dtau1_h) > 0.49 or dtau1_h > 0.79),
    }


def phase_time_aligned_mismatch(t, h1, h2, t0, T_end):
    """Maximize overlap over constant phase shift delta_phi (t already peak-aligned)."""
    m = (t >= t0) & (t <= T_end)
    if np.sum(m) < 10:
        return np.nan
    tm = t[m]
    w = trapz_weights(tm)
    ov = np.sum(w * h1[m] * np.conj(h2[m]))
    n1 = np.sqrt(np.sum(w * np.abs(h1[m]) ** 2))
    n2 = np.sqrt(np.sum(w * np.abs(h2[m]) ** 2))
    if n1 == 0 or n2 == 0:
        return np.nan
    return float(1.0 - np.abs(ov) / (n1 * n2))


def compute_start_time(t0_grid, beta_vals, rho_peak, eps=1.0, t_cap=35.0, min_window=10.0):
    """Return earliest t0 in t0_grid such that beta(t) <= eps / rho_peak for ALL
    t in [t0, t_end_check] where t_end_check = max(t_cap, t0 + min_window) capped at grid max.
    Returns np.nan if no valid start time exists in the grid.
    """
    thr = eps / rho_peak
    valid = np.isfinite(beta_vals) & (beta_vals <= thr)
    t_max = t0_grid[-1]
    for i, t0 in enumerate(t0_grid):
        t_hi = min(t_max, max(t_cap, t0 + min_window))
        sl = (t0_grid >= t0) & (t0_grid <= t_hi)
        if np.sum(sl) >= 2 and np.all(valid[sl]):
            # Linear interpolation between i-1 and i on log(beta) if possible
            if i > 0 and np.isfinite(beta_vals[i - 1]) and beta_vals[i - 1] > thr and beta_vals[i] > 0:
                lb0 = np.log(beta_vals[i - 1])
                lb1 = np.log(beta_vals[i])
                lth = np.log(thr)
                frac = (lth - lb0) / (lb1 - lb0)
                return float(t0_grid[i - 1] + frac * (t0_grid[i] - t0_grid[i - 1]))
            return float(t0)
    return np.nan


def extract_asymptotic_amplitudes(t, y, chif, T_end, dt=0.1, t_grid_end=45.0):
    """Extract reference physical amplitudes C_{220}, C_{320}, C_{221}, C_{222} at t=0.

    Also returns extraction uncertainty from window variation.
    - (2,2,0) & (3,2,0): from {(2,2,0), (3,2,0)} fit on t0 in [25, 42] M_f (median & MAD/std).
    - (2,2,1): from {(2,2,0), (2,2,1), (3,2,0)} fit on stable plateau t0 in [14, 24] M_f.
    - (2,2,2): from {(2,2,0), (2,2,1), (2,2,2), (3,2,0)} fit on stable plateau t0 in [8, 16] M_f.
    """
    out = {}
    # (2,2,0) and (3,2,0)
    modes_0m = [(2, 2, 0), (3, 2, 0)]
    oms_0m = np.array([eval_qnm(md, chif) for md in modes_0m])
    c220_list, c320_list = [], []
    for t0 in np.arange(25.0, min(42.5, T_end - 25.0), 1.0):
        m = (t >= t0) & (t <= T_end)
        tm, ym = t[m], y[m]
        wm = trapz_weights(tm)
        _, _, _, _, Cref = varproj_fit(tm, ym, wm, oms_0m, t0)
        c220_list.append(Cref[0])
        c320_list.append(Cref[1])
    c220_arr = np.array(c220_list)
    c320_arr = np.array(c320_list)
    out[(2, 2, 0)] = complex(np.median(c220_arr.real) + 1j * np.median(c220_arr.imag))
    out[(3, 2, 0)] = complex(np.median(c320_arr.real) + 1j * np.median(c320_arr.imag))
    unc = {
        "(2,2,0)": float(np.std(np.abs(c220_arr)) / max(np.abs(out[(2, 2, 0)]), 1e-30)),
        "(3,2,0)": float(np.std(np.abs(c320_arr)) / max(np.abs(out[(3, 2, 0)]), 1e-30)),
    }

    # (2,2,1): minimum logarithmic-drift window for {(2,2,0), (2,2,1), (3,2,0)}
    modes_1m = [(2, 2, 0), (2, 2, 1), (3, 2, 0)]
    oms_1m = np.array([eval_qnm(md, chif) for md in modes_1m])
    ts1 = np.arange(10.0, min(28.5, T_end - 25.0), 0.5)
    cs1 = []
    for t0 in ts1:
        m = (t >= t0) & (t <= T_end)
        tm, ym = t[m], y[m]
        wm = trapz_weights(tm)
        _, _, _, _, Cref = varproj_fit(tm, ym, wm, oms_1m, t0)
        cs1.append(Cref[1])
    cs1 = np.array(cs1)
    # Find 4 M_f (9-point) window with minimal relative complex spread |C - mean| / |mean|
    best_s, best_i = np.inf, 0
    for i in range(len(cs1) - 8):
        seg = cs1[i:i + 9]
        mu = np.mean(seg)
        sp = np.max(np.abs(seg - mu)) / max(np.abs(mu), 1e-30)
        if sp < best_s:
            best_s, best_i = sp, i
    out[(2, 2, 1)] = complex(np.mean(cs1[best_i:best_i + 9]))
    unc["(2,2,1)"] = float(best_s)
    unc["(2,2,1)_window"] = [float(ts1[best_i]), float(ts1[best_i + 8])]

    # (2,2,2): minimum spread window for {(2,2,0), (2,2,1), (2,2,2), (3,2,0)}
    modes_2m = [(2, 2, 0), (2, 2, 1), (2, 2, 2), (3, 2, 0)]
    oms_2m = np.array([eval_qnm(md, chif) for md in modes_2m])
    ts2 = np.arange(6.0, min(20.5, T_end - 25.0), 0.5)
    cs2 = []
    for t0 in ts2:
        m = (t >= t0) & (t <= T_end)
        tm, ym = t[m], y[m]
        wm = trapz_weights(tm)
        _, _, _, _, Cref = varproj_fit(tm, ym, wm, oms_2m, t0)
        cs2.append(Cref[2])
    cs2 = np.array(cs2)
    best_s2, best_i2 = np.inf, 0
    for i in range(len(cs2) - 6):
        seg = cs2[i:i + 7]
        mu = np.mean(seg)
        sp = np.max(np.abs(seg - mu)) / max(np.abs(mu), 1e-30)
        if sp < best_s2:
            best_s2, best_i2 = sp, i
    out[(2, 2, 2)] = complex(np.mean(cs2[best_i2:best_i2 + 7]))
    unc["(2,2,2)"] = float(best_s2)
    unc["(2,2,2)_window"] = [float(ts2[best_i2]), float(ts2[best_i2 + 6])]

    return out, unc


def analyze_simulation(entry, dt=0.1, T_end_cap=100.0, t0_grid=None, mode_sets=None,
                       snr_list=(10, 20, 30, 50, 100, 200, 500, 1000), remove_dc=True):
    if t0_grid is None:
        t0_grid = np.arange(-2.0, 35.1, 0.5)
    if mode_sets is None:
        mode_sets = {
            "N0": [(2, 2, 0)],
            "N1": [(2, 2, 0), (2, 2, 1)],
            "N2": [(2, 2, 0), (2, 2, 1), (2, 2, 2)],
            "N3": [(2, 2, 0), (2, 2, 1), (2, 2, 2), (2, 2, 3)],
            "N4": [(2, 2, 0), (2, 2, 1), (2, 2, 2), (2, 2, 3), (2, 2, 4)],
            "N0_mix": [(2, 2, 0), (3, 2, 0)],
            "N1_mix": [(2, 2, 0), (2, 2, 1), (3, 2, 0)],
            "N2_mix": [(2, 2, 0), (2, 2, 1), (2, 2, 2), (3, 2, 0)],
            "N3_mix": [(2, 2, 0), (2, 2, 1), (2, 2, 2), (2, 2, 3), (3, 2, 0)],
            "N2_retro": [(2, 2, 0), (2, 2, 1), (2, 2, 2), (3, 2, 0), (2, -2, 0)],
        }

    sid = entry["sid"]
    chif = float(entry["chif"])
    hi_lev = entry["hi_lev"]
    lo_lev = entry["lo_lev"]

    d_hi = np.load(os.path.join(DATA_DIR, f"SXS_BBH_{sid}_{hi_lev}.npz"))
    t_raw = d_hi["t"]
    h_raw = d_hi["h_22"]
    dc_c0, dc_sig = 0.0 + 0.0j, 0.0
    if remove_dc:
        h_raw, dc_c0, dc_sig = estimate_and_remove_dc(t_raw, h_raw, chif)
    T_end = float(min(T_end_cap, t_raw[-1] - 0.1))
    # Build uniform cubic-spline grid from -5 to T_end
    t_start_g = max(float(t0_grid[0]), float(t_raw[0]) + 0.1)
    t_u = np.arange(t_start_g, T_end + 1e-12, dt)
    sp_r = CubicSpline(t_raw, h_raw.real)
    sp_i = CubicSpline(t_raw, h_raw.imag)
    h_u = sp_r(t_u) + 1j * sp_i(t_u)

    # Also interpolate lo_lev if available for phase-aligned NR resolution mismatch
    nr_mm = {}
    if lo_lev is not None:
        d_lo = np.load(os.path.join(DATA_DIR, f"SXS_BBH_{sid}_{lo_lev}.npz"))
        t_lo = d_lo["t"]
        h_lo = d_lo["h_22"]
        if remove_dc:
            h_lo, _, _ = estimate_and_remove_dc(t_lo, h_lo, chif)
        T_end_lo = min(T_end, float(t_lo[-1] - 0.1))
        sp_lr = CubicSpline(t_lo, h_lo.real)
        sp_li = CubicSpline(t_lo, h_lo.imag)
        h_lo_u = sp_lr(np.minimum(t_u, T_end_lo)) + 1j * sp_li(np.minimum(t_u, T_end_lo))
        for t0_chk in [0.0, 8.0, 15.0, 25.0]:
            nr_mm[f"t{int(t0_chk)}"] = phase_time_aligned_mismatch(t_u, h_u, h_lo_u, t0_chk, T_end_lo)
    else:
        h_lo_u = None

    # Norm from peak (t = 0) to T_end
    m0 = t_u >= 0.0
    norm0 = float(np.sqrt(np.sum(trapz_weights(t_u[m0]) * np.abs(h_u[m0]) ** 2)))

    # Extract asymptotic physical amplitudes (with window uncertainty)
    C_inf, C_unc = extract_asymptotic_amplitudes(t_u, h_u, chif, T_end, dt=dt)

    # Build spherical-spheroidal mixing check for (3,2,0)
    mu_22_320 = qnm_mixing(2, 3, 2, 0, chif)
    mu_22_220 = qnm_mixing(2, 2, 2, 0, chif)

    # Also check NR resolution difference on asymptotic C_220, C_221, C_222
    if h_lo_u is not None:
        C_inf_lo, _ = extract_asymptotic_amplitudes(t_u, h_lo_u, chif, T_end_lo, dt=dt)
        nr_dC = {
            "(2,2,0)": float(abs(C_inf[(2, 2, 0)] - C_inf_lo[(2, 2, 0)]) / max(abs(C_inf[(2, 2, 0)]), 1e-30)),
            "(3,2,0)": float(abs(C_inf[(3, 2, 0)] - C_inf_lo[(3, 2, 0)]) / max(abs(C_inf[(3, 2, 0)]), 1e-30)),
            "(2,2,1)": float(abs(C_inf[(2, 2, 1)] - C_inf_lo[(2, 2, 1)]) / max(abs(C_inf[(2, 2, 1)]), 1e-30)),
            "(2,2,2)": float(abs(C_inf[(2, 2, 2)] - C_inf_lo[(2, 2, 2)]) / max(abs(C_inf[(2, 2, 2)]), 1e-30)),
        }
        # Note phase shift between hi and lo can differ slightly! Compare magnitudes:
        nr_dA = {
            "(2,2,0)": float(abs(abs(C_inf[(2, 2, 0)]) - abs(C_inf_lo[(2, 2, 0)])) / max(abs(C_inf[(2, 2, 0)]), 1e-30)),
            "(3,2,0)": float(abs(abs(C_inf[(3, 2, 0)]) - abs(C_inf_lo[(3, 2, 0)])) / max(abs(C_inf[(3, 2, 0)]), 1e-30)),
            "(2,2,1)": float(abs(abs(C_inf[(2, 2, 1)]) - abs(C_inf_lo[(2, 2, 1)])) / max(abs(C_inf[(2, 2, 1)]), 1e-30)),
            "(2,2,2)": float(abs(abs(C_inf[(2, 2, 2)]) - abs(C_inf_lo[(2, 2, 2)])) / max(abs(C_inf[(2, 2, 2)]), 1e-30)),
        }
    else:
        nr_dA = {}

    # Compute h_inf_02 = C_{220}^inf e^{-i w220 t} + C_{320}^inf e^{-i w320 t}
    # and h_inf_012 = h_inf_02 + C_{221}^inf e^{-i w221 t} + C_{222}^inf e^{-i w222 t}
    om_map = {md: eval_qnm(md, chif) for md in [(2, 2, 0), (2, 2, 1), (2, 2, 2), (3, 2, 0)]}

    curves = {}
    X_table = {}
    for sname, modes in mode_sets.items():
        n_t = len(t_u)
        nt0 = len(t0_grid)
        # Arrays indexed by t0_grid
        arr = {k: np.full(nt0, np.nan) for k in [
            "rho_frac", "mismatch", "rho_res_frac",
            "dMf", "dchif", "sig_Mf_u1", "sig_chif_u1",
            "beta_Mf", "beta_chif", "beta_kerr_max", "beta_mahal2",
            "dMf_lsa", "dchif_lsa", "beta_kerr_lsa_max",
            "df220", "dtau220", "beta_f220", "beta_tau220", "beta_agn_max",
            "df220_lsa", "dtau220_lsa",
            "df221", "dtau221", "beta_df221", "beta_dtau221", "beta_nh_max",
            "beta_gof", "rho_res_fixed_frac", "rho_sys_inf_frac", "rho_abs_inf_frac",
            "A220_hat", "A221_hat", "A222_hat",
            "beta_A220_abs", "beta_A220_cpx",
            "beta_A221_abs", "beta_A221_cpx",
            "beta_A222_abs", "beta_A222_cpx",
            "beta_A220_drift", "beta_A221_drift", "beta_A222_drift",
            "cond_kerr",
        ]}
        hit_bound = np.zeros(nt0, dtype=bool)
        C_ref_hist = np.full((nt0, len(modes)), np.nan + 1j * np.nan)

        oms_true = np.array([eval_qnm(md, chif) for md in modes], dtype=np.complex128)
        # Asymptotic reference waveform for Pythagorean split (using modes in C_inf that belong to `modes`)
        h_inf_sub = np.zeros_like(h_u)
        for md in modes:
            if md in C_inf:
                h_inf_sub += C_inf[md] * np.exp(-1j * om_map[md] * t_u)

        for it, t0 in enumerate(t0_grid):
            m = t_u >= t0
            tm = t_u[m]
            ym = h_u[m]
            wm = trapz_weights(tm)

            res = fit_kerr_and_fisher(tm, ym, wm, t0, chif, modes)
            norm_t0 = float(np.sqrt(res["norm_y2"]))
            arr["rho_frac"][it] = norm_t0 / norm0
            arr["mismatch"][it] = res["mismatch"]
            rss_frac = float(np.sqrt(max(res["rss"], 0.0))) / norm0
            arr["rho_res_frac"][it] = rss_frac
            arr["beta_gof"][it] = rss_frac  # rho_res = rho_peak * rss_frac <= 1 <=> rss_frac <= 1/rho_peak

            # Pythagorean decomposition vs asymptotic C_inf (both from fixed-Kerr-frequency fit h_t0!)
            sys_inf2 = float(np.sum(wm * np.abs(ym - h_inf_sub[m]) ** 2))
            c_t0, h_t0, res_t0, F_amp_u1, C_ref_t0 = varproj_fit(tm, ym, wm, oms_true, t0)
            res_fixed2 = float(np.sum(wm * np.abs(res_t0) ** 2))
            abs_inf2 = float(np.sum(wm * np.abs(h_t0 - h_inf_sub[m]) ** 2))
            arr["rho_res_fixed_frac"][it] = float(np.sqrt(max(res_fixed2, 0.0))) / norm0
            arr["rho_sys_inf_frac"][it] = float(np.sqrt(max(sys_inf2, 0.0))) / norm0
            arr["rho_abs_inf_frac"][it] = float(np.sqrt(max(abs_inf2, 0.0))) / norm0

            arr["dMf"][it] = res["dMf"]
            arr["dchif"][it] = res["dchif"]
            arr["sig_Mf_u1"][it] = res["sig_Mf_u1"]
            arr["sig_chif_u1"][it] = res["sig_chif_u1"]
            arr["beta_Mf"][it] = abs(res["dMf"]) / (norm0 * res["sig_Mf_u1"]) if res["sig_Mf_u1"] > 0 else np.nan
            arr["beta_chif"][it] = abs(res["dchif"]) / (norm0 * res["sig_chif_u1"]) if res["sig_chif_u1"] > 0 else np.nan
            arr["beta_kerr_max"][it] = max(arr["beta_Mf"][it], arr["beta_chif"][it])
            arr["beta_mahal2"][it] = res["mahal_2_u1"] / norm0
            arr["dMf_lsa"][it] = res["dMf_lsa"]
            arr["dchif_lsa"][it] = res["dchif_lsa"]
            arr["beta_kerr_lsa_max"][it] = max(
                abs(res["dMf_lsa"]) / (norm0 * res["sig_Mf_u1"]) if res["sig_Mf_u1"] > 0 else np.nan,
                abs(res["dchif_lsa"]) / (norm0 * res["sig_chif_u1"]) if res["sig_chif_u1"] > 0 else np.nan,
            )
            arr["cond_kerr"][it] = res["cond"]
            hit_bound[it] = res["hit_bound"]

            # Theory-agnostic fundamental (f220, tau220)
            agn = fit_agnostic_220_and_fisher(tm, ym, wm, t0, chif, modes)
            arr["df220"][it] = agn["df220"]
            arr["dtau220"][it] = agn["dtau220"]
            arr["beta_f220"][it] = abs(agn["df220"]) / (norm0 * agn["sig_df220_u1"]) if agn["sig_df220_u1"] > 0 else np.nan
            arr["beta_tau220"][it] = abs(agn["dtau220"]) / (norm0 * agn["sig_dtau220_u1"]) if agn["sig_dtau220_u1"] > 0 else np.nan
            arr["beta_agn_max"][it] = max(arr["beta_f220"][it], arr["beta_tau220"][it])
            arr["df220_lsa"][it] = agn["df220_lsa"]
            arr["dtau220_lsa"][it] = agn["dtau220_lsa"]

            # No-hair test for mode sets with (2,2,1) at index 1 (run for N1, N2, N1_mix, N2_mix)
            if sname in ("N1", "N2", "N1_mix", "N2_mix"):
                nh = fit_nohair_221_and_fisher(tm, ym, wm, t0, chif, modes)
                arr["df221"][it] = nh["df221"]
                arr["dtau221"][it] = nh["dtau221"]
                arr["beta_df221"][it] = abs(nh["df221"]) / (norm0 * nh["sig_df221_u1"]) if nh["sig_df221_u1"] > 0 else np.nan
                arr["beta_dtau221"][it] = abs(nh["dtau221"]) / (norm0 * nh["sig_dtau221_u1"]) if nh["sig_dtau221_u1"] > 0 else np.nan
                arr["beta_nh_max"][it] = max(arr["beta_df221"][it], arr["beta_dtau221"][it])

            # Fixed-frequency complex amplitudes extrapolated to t=0 + exact Fisher covariance
            C_ref_hist[it, :] = C_ref_t0
            cov_c0, _ = safe_inv_fisher(F_amp_u1)
            for k, md in enumerate(modes):
                if md not in ((2, 2, 0), (2, 2, 1), (2, 2, 2)):
                    continue
                tag = f"{md[0]}{md[1]}{md[2]}"
                # Cov of c_k(t0) = [Re c_k, Im c_k] scaled by |exp(+i om_k t0)|^2 to t=0
                scale = float(np.exp(-2.0 * oms_true[k].imag * t0))
                ck_cov_ref = cov_c0[2 * k:2 * k + 2, 2 * k:2 * k + 2] * scale
                # Wait: rotation by real phase changes basis, determinant invariant; compute radial sigma carefully
                c_hat = C_ref_t0[k]
                c_true = C_inf[md]
                arr[f"A{tag}_hat"][it] = abs(c_hat)
                # Variance of |c_hat| along radial unit vector u = [Re c, Im c] / |c|
                u = np.array([c_hat.real, c_hat.imag]) / max(abs(c_hat), 1e-30)
                sig_abs_u1 = float(np.sqrt(max(u @ ck_cov_ref @ u, 0.0)))
                arr[f"beta_A{tag}_abs"][it] = abs(abs(c_hat) - abs(c_true)) / (norm0 * sig_abs_u1) if sig_abs_u1 > 0 else np.nan
                dc = np.array([c_hat.real - c_true.real, c_hat.imag - c_true.imag])
                try:
                    mahal_c = float(np.sqrt(max(dc @ np.linalg.inv(ck_cov_ref) @ dc, 0.0)))
                except np.linalg.LinAlgError:
                    mahal_c = np.nan
                # Per-DOF normalized complex error (divide by sqrt(2) so comparable to 1D 1-sigma, or keep raw 2D Mahalanobis)
                arr[f"beta_A{tag}_cpx"][it] = mahal_c / norm0

        # Self-consistency drift metric: compare C_ref(t0) vs C_ref(t0 + 2.0 M_f) using sigma(t0 + 2.0)
        step_idx = int(round(2.0 / (t0_grid[1] - t0_grid[0])))
        for k, md in enumerate(modes):
            if md not in ((2, 2, 0), (2, 2, 1), (2, 2, 2)):
                continue
            tag = f"{md[0]}{md[1]}{md[2]}"
            for it in range(nt0 - step_idx):
                c1 = C_ref_hist[it, k]
                c2 = C_ref_hist[it + step_idx, k]
                # Use radial uncertainty from C_ref(t0) * ratio? Use sigma at t0+2 from beta_A_abs:
                # Recompute quickly via scaling: sig_A(t) ~ sqrt(diag)
                # Even cleaner: store sig_abs_u1 directly? Let's derive drift relative to |c2|
                # Store fractional drift |c1 - c2| / |c2| for transparency
                arr[f"beta_A{tag}_drift"][it] = abs(c1 - c2) / max(abs(c2), 1e-30)

        # Compute X(rho_peak) table for each criterion (epsilon = 1.0 primary, plus 0.5 for key metrics)
        # Note: for N2/N3/N4 with unmodeled (3,2,0), late-time mixing kicks in around t0~15-25 M_f!
        # We compute X with t_cap = 35.0 M_f (full window) AND t_cap = 20.0 M_f (pre-mixing window for comparison).
        xt = {}
        crit_keys = ["beta_gof", "beta_kerr_max", "beta_mahal2", "beta_agn_max", "beta_A220_abs", "beta_A220_cpx"]
        if sname in ("N1", "N2", "N1_mix", "N2_mix"):
            crit_keys.append("beta_nh_max")
        if any(md == (2, 2, 1) for md in modes):
            crit_keys.extend(["beta_A221_abs", "beta_A221_cpx"])
        if any(md == (2, 2, 2) for md in modes):
            crit_keys.extend(["beta_A222_abs", "beta_A222_cpx"])
        for ck in crit_keys:
            xt[ck] = {str(rho): compute_start_time(t0_grid, arr[ck], rho, eps=1.0, t_cap=30.0, min_window=8.0)
                      for rho in snr_list}
            xt[ck + "_eps05"] = {str(rho): compute_start_time(t0_grid, arr[ck], rho, eps=0.5, t_cap=30.0, min_window=8.0)
                                 for rho in (20, 50, 100, 200)}
        # Conservative Crescimbeni-style mismatch rule: M(t0) <= 1 / (2 * rho(t0)^2) <=> rho_res <= 1
        # Also report M(t0) <= D / (2 * rho(t0)^2) with D = 2*(len(modes) + 1)
        D_kerr = 2 * len(modes) + 2
        xt["mismatch_D_kerr"] = {
            str(rho): compute_start_time(t0_grid, arr["rho_res_frac"] / np.sqrt(D_kerr), rho, eps=1.0, t_cap=30.0, min_window=8.0)
            for rho in snr_list
        }
        X_table[sname] = xt
        curves[sname] = {k: v.tolist() for k, v in arr.items()}
        curves[sname]["hit_bound"] = hit_bound.tolist()

    return {
        "sid": sid,
        "q": float(entry["q"]),
        "chi1z": float(entry["chi1z"]),
        "chi2z": float(entry["chi2z"]),
        "chi_eff": float((entry["q"] * entry["chi1z"] + entry["chi2z"]) / (entry["q"] + 1.0)),
        "ecc": entry["ecc"],
        "Mf": float(entry["Mf"]),
        "chif": chif,
        "hi_lev": hi_lev,
        "lo_lev": lo_lev,
        "T_end": T_end,
        "dt": dt,
        "norm0": norm0,
        "dc_removed": [float(dc_c0.real), float(dc_c0.imag), float(abs(dc_c0)), float(dc_sig)],
        "nr_mismatch_aligned": nr_mm,
        "nr_dA_frac": nr_dA,
        "C_inf": {f"({l},{m},{n})": [float(v.real), float(v.imag), float(abs(v))] for (l, m, n), v in C_inf.items()},
        "C_unc": C_unc,
        "mixing_mu_22_320": [float(mu_22_320.real), float(mu_22_320.imag), float(abs(mu_22_320))],
        "mixing_mu_22_220": float(abs(mu_22_220)),
        "t0_grid": t0_grid.tolist(),
        "X_table": X_table,
        "curves": curves,
    }


def main():
    t_wall0 = time.time()
    os.makedirs(OUT_DIR, exist_ok=True)
    cat = json.load(open(os.path.join(DATA_DIR, "catalog_summary.json")))

    all_modes = [
        (2, 2, 0), (2, 2, 1), (2, 2, 2), (2, 2, 3), (2, 2, 4),
        (3, 2, 0), (2, -2, 0),
    ]
    print("Building exact Leaver Kerr QNM splines...")
    build_qnm_splines(all_modes)
    print(f"Splines built in {time.time() - t_wall0:.1f}s")

    results = []
    for entry in cat:
        ts = time.time()
        res = analyze_simulation(entry, dt=0.1, T_end_cap=100.0)
        results.append(res)
        x2 = res["X_table"]["N2"]
        x2m = res["X_table"]["N2_mix"]
        print(
            f"SXS:{res['sid']} q={res['q']:5.2f} ceff={res['chi_eff']:+.2f} ecc={str(res['ecc'])[:5]:>5} "
            f"chif={res['chif']:.3f} NR_M0={res['nr_mismatch_aligned'].get('t0', np.nan):.1e} | "
            f"N2@100: GoF={x2['beta_gof']['100']:4.1f} MfX={x2['beta_kerr_max']['100']:4.1f} "
            f"Agn={x2['beta_agn_max']['100']:4.1f} A220={x2['beta_A220_abs']['100']:4.1f} "
            f"A222={x2['beta_A222_abs']['100']:4.1f} | "
            f"N2m@100: MfX={x2m['beta_kerr_max']['100']:4.1f} NH={x2m['beta_nh_max']['100']:4.1f} "
            f"({time.time()-ts:.1f}s)"
        )

    out_path = os.path.join(OUT_DIR, "sxs_validity_map.json")
    with open(out_path, "w") as f:
        json.dump(results, f)
    print(f"\nWrote {len(results)} simulations to {out_path} ({os.path.getsize(out_path)/1e6:.2f} MB) in {time.time()-t_wall0:.1f}s")


if __name__ == "__main__":
    main()

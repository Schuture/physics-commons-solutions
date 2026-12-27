"""Spot checks of zero-noise remnant fits and Fisher scales via:
  1. Full Bayesian MCMC (4-chain adaptive Metropolis-Hastings with exact
     Gaussian time-domain likelihood, checking both flat-prior analytical
     marginalization over linear complex amplitudes and unmarginalized full-dim
     MCMC, plus R-hat and ESS convergence diagnostics) on zero-noise and noisy
     injections at rho_peak = 20, 50, 100, 300.
  2. Comparison of nonlinear fits to the linearized bias using the fixed-
     Kerr projection residual (Völkel & Dhani, 2025).
  3. Colored detector noise check using the analytic aLIGO ZDHP PSD via exact
     time-domain Toeplitz autocorrelation Cholesky whitening (M_f = 65 Msun and
     M_f = 200 Msun), compared against flat white time-domain noise.
"""

import json
import os
import time
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.linalg import cho_factor, cho_solve, solve_triangular

from analyze_ringdown_validity import (
    DATA_DIR, OUT_DIR, build_qnm_splines, eval_qnm, trapz_weights,
    varproj_fit, fit_kerr_and_fisher,
    estimate_and_remove_dc,
)

G_Msun_s = 4.925490947641267e-6  # G M_sun / c^3 in seconds


def gelman_rubin(chains):
    """chains shape: (n_chains, n_samples, n_dim)."""
    m, n, d = chains.shape
    chain_means = np.mean(chains, axis=1)
    chain_vars = np.var(chains, axis=1, ddof=1)
    W = np.mean(chain_vars, axis=0)
    B = n * np.var(chain_means, axis=0, ddof=1)
    var_hat = ((n - 1) / n) * W + (1 / n) * B
    return np.sqrt(np.where(W > 0, var_hat / W, 1.0))


def estimate_ess(chains):
    """Simple FFT autocorrelation ESS across all chains combined (shape: m, n, d)."""
    m, n, d = chains.shape
    ess = np.zeros(d)
    for k in range(d):
        tau_sum = 0.0
        for c in range(m):
            x = chains[c, :, k] - np.mean(chains[c, :, k])
            if np.var(x) == 0:
                continue
            f = np.fft.rfft(x, n=2 * n)
            acf = np.fft.irfft(f * np.conj(f))[:n]
            acf /= acf[0]
            # Geyer's initial positive sequence truncation (simple lag-1..max)
            tau = 1.0
            for lag in range(1, n // 4):
                if acf[lag] <= 0:
                    break
                tau += 2.0 * acf[lag]
            tau_sum += tau
        ess[k] = (m * n) / max(tau_sum / m, 1.0)
    return ess


def run_mcmc_2d_marg(t, d, w, t0, modes, sigma, chif_init, include_occam=True,
                     n_chains=4, n_burn=1500, n_keep=4000, seed=42, a_bounds=(-0.20, 0.98)):
    """Exact marginalized-over-amplitudes 2D MCMC on (Mf, chif).

    Flat prior on Mf in [0.5, 2.0], chif in a_bounds, and flat prior on Re/Im c_k.
    Note: integrating out C in R^{2K} yields:
      log p(Mf, chif | d) = -0.5/sigma^2 * ||d - B c_hat||^2 - 0.5 * log det(G_real / sigma^2)
    where G_real is the unit-noise 2K x 2K real Gram matrix (dropping const).
    """
    rng = np.random.default_rng(seed)
    sw = np.sqrt(w)
    dw = d * sw
    tau = t - t0
    inv_s2 = 1.0 / (sigma * sigma)

    def log_post(x):
        Mf, chif = x[0], x[1]
        if not (0.5 <= Mf <= 2.0 and a_bounds[0] <= chif <= a_bounds[1]):
            return -np.inf
        oms = np.array([eval_qnm(md, chif) / Mf for md in modes], dtype=np.complex128)
        B = np.exp(-1j * np.outer(tau, oms))
        Bw = B * sw[:, None]
        c, _, _, _ = np.linalg.lstsq(Bw, dw, rcond=None)
        rw = dw - Bw @ c
        rss = float(np.sum(np.abs(rw) ** 2))
        lp = -0.5 * inv_s2 * rss
        if include_occam:
            # det(G_real) = |det(G_complex)|^2 (for complex Hermitian G = Bw^H Bw)
            G = Bw.conj().T @ Bw
            sign, logdet = np.linalg.slogdet(G)
            if sign.real <= 0:
                return -np.inf
            lp += -float(logdet)  # -0.5 * log det(G_real) = -log det(G_complex)
        return lp

    # Estimate initial proposal covariance from Fisher at true/init point
    fit0 = fit_kerr_and_fisher(t, d, w, t0, chif_init, modes, a_bounds=a_bounds)
    prop_cov = (sigma * sigma) * fit0["cov_full_u1"][:2, :2]
    prop_cov = 0.5 * (prop_cov + prop_cov.T) + np.diag([1e-8, 1e-8])
    prop_scale = 2.38 / np.sqrt(2.0)

    chains = np.empty((n_chains, n_keep, 2))
    acc_total = 0
    for ch in range(n_chains):
        L = np.linalg.cholesky(prop_cov)
        x = np.array([
            np.clip(fit0["Mf_hat"], 0.55, 1.95),
            np.clip(fit0["chif_hat"], a_bounds[0] + 0.02, a_bounds[1] - 0.02),
        ])
        x = x + 0.3 * (L @ rng.standard_normal(2))
        x[0] = np.clip(x[0], 0.51, 1.99)
        x[1] = np.clip(x[1], a_bounds[0] + 0.005, a_bounds[1] - 0.005)
        lp = log_post(x)
        hist = np.empty((n_burn + n_keep, 2))
        acc = 0
        for it in range(n_burn + n_keep):
            if it == n_burn // 2 and it > 200:
                # Adapt proposal covariance once from early burn-in
                ec = np.cov(hist[100:it].T) + np.diag([1e-9, 1e-9])
                L = np.linalg.cholesky(0.5 * (ec + ec.T))
            xp = x + prop_scale * (L @ rng.standard_normal(2))
            lpp = log_post(xp)
            if np.log(rng.random()) < lpp - lp:
                x, lp = xp, lpp
                acc += 1
            hist[it] = x
        chains[ch] = hist[n_burn:]
        acc_total += acc / (n_burn + n_keep)

    rhat = gelman_rubin(chains)
    ess = estimate_ess(chains)
    flat = chains.reshape(-1, 2)
    return flat, rhat, ess, acc_total / n_chains


def run_mcmc_full_dim(t, d, w, t0, modes, sigma, chif_init,
                      n_chains=4, n_burn=2500, n_keep=6000, seed=123, a_bounds=(-0.20, 0.98)):
    """Unmarginalized full (2 + 2K)-dim MCMC to verify analytical marginalization."""
    rng = np.random.default_rng(seed)
    sw = np.sqrt(w)
    dw = d * sw
    tau = t - t0
    inv_s2 = 1.0 / (sigma * sigma)
    K = len(modes)
    dim = 2 + 2 * K

    def log_post(x):
        Mf, chif = x[0], x[1]
        if not (0.5 <= Mf <= 2.0 and a_bounds[0] <= chif <= a_bounds[1]):
            return -np.inf
        c = x[2::2] + 1j * x[3::2]
        oms = np.array([eval_qnm(md, chif) / Mf for md in modes], dtype=np.complex128)
        h = np.exp(-1j * np.outer(tau, oms)) @ c
        rw = dw - h * sw
        return -0.5 * inv_s2 * float(np.sum(np.abs(rw) ** 2))

    fit0 = fit_kerr_and_fisher(t, d, w, t0, chif_init, modes, a_bounds=a_bounds)
    oms_h = np.array([eval_qnm(md, fit0["chif_hat"]) / fit0["Mf_hat"] for md in modes])
    c_h, _, _, _, _ = varproj_fit(t, d, w, oms_h, t0)
    x_mode = np.empty(dim)
    x_mode[0], x_mode[1] = fit0["Mf_hat"], fit0["chif_hat"]
    x_mode[2::2], x_mode[3::2] = c_h.real, c_h.imag
    cov = (sigma * sigma) * fit0["cov_full_u1"]
    cov = 0.5 * (cov + cov.T) + np.eye(dim) * 1e-10
    prop_scale = 2.38 / np.sqrt(dim)

    chains = np.empty((n_chains, n_keep, dim))
    for ch in range(n_chains):
        L = np.linalg.cholesky(cov)
        x = x_mode + 0.25 * (L @ rng.standard_normal(dim))
        x[0] = np.clip(x[0], 0.51, 1.99)
        x[1] = np.clip(x[1], a_bounds[0] + 0.005, a_bounds[1] - 0.005)
        lp = log_post(x)
        hist = np.empty((n_burn + n_keep, dim))
        for it in range(n_burn + n_keep):
            if it in (n_burn // 3, 2 * n_burn // 3) and it > 300:
                ec = np.cov(hist[100:it].T) + np.eye(dim) * 1e-10
                L = np.linalg.cholesky(0.5 * (ec + ec.T))
            xp = x + prop_scale * (L @ rng.standard_normal(dim))
            lpp = log_post(xp)
            if np.log(rng.random()) < lpp - lp:
                x, lp = xp, lpp
            hist[it] = x
        chains[ch] = hist[n_burn:]
    return chains.reshape(-1, dim), gelman_rubin(chains), estimate_ess(chains)


def aligo_zdhp_psd(f):
    """Analytic fit to aLIGO zero-detuned high-power PSD (Ajith 2011, Eq. 4.7)."""
    f = np.asarray(f, dtype=np.float64)
    out = np.full_like(f, np.inf)
    m = f >= 10.0
    x = f[m] / 215.0
    s0 = 1e-49
    out[m] = s0 * (x ** (-4.14) - 5.0 * x ** (-2.0) + 111.0 * (1.0 - x * x + 0.5 * x ** 4) / (1.0 + 0.5 * x * x))
    return out


def colored_acf_cholesky(t_grid, Mf_msun, f_low=20.0, f_high=2048.0, n_fft=65536):
    """Compute exact normalized time-domain ACF Cholesky factor for aLIGO ZDHP PSD.

    Time grid t_grid is in units of M_f. Converts dt_s = dt_Mf * Mf_msun * G_Msun_s.
    """
    dt_Mf = float(t_grid[1] - t_grid[0])
    dt_s = dt_Mf * Mf_msun * G_Msun_s
    # Compute ACF at integer lags via Wiener-Khinchin FFT on fine frequency grid
    df = 1.0 / (n_fft * dt_s)
    # Wait: if dt_s is tiny (~3e-5 s for 65 Msun), f_nyq ~ 16 kHz, fine!
    freqs = np.fft.rfftfreq(n_fft, d=dt_s)
    psd = aligo_zdhp_psd(freqs)
    inv_f = np.zeros_like(freqs)
    band = (freqs >= f_low) & (freqs <= f_high)
    inv_f[band] = psd[band]
    # Add small white floor outside band? No, standard ringdown ACF uses band-limited PSD
    # ACF(tau) = 4 Re int_{f_low}^{f_high} S_n(f) e^{2pi i f tau} df (use irfft!)
    acf_raw = np.fft.irfft(inv_f, n=n_fft)
    acf = acf_raw[:len(t_grid)] / acf_raw[0]
    # Build Toeplitz covariance matrix C_ij = acf(|i - j|)
    idx = np.abs(np.arange(len(t_grid))[:, None] - np.arange(len(t_grid))[None, :])
    C = acf[idx]
    # Regularize infinitesimally if high-f cutoff makes C near-singular (typical jitter 1e-8)
    C_reg = C + 1e-7 * np.eye(len(t_grid))
    L = np.linalg.cholesky(C_reg)
    return L, dt_s


def fit_kerr_colored_and_fisher(t, y, L_chol, t0, chif_true, modes):
    """Exact whitened nonlinear MLE & unit-noise Fisher for colored time-domain noise.

    Inner product: <a|b> = Re(a^H C^{-1} b) = Re( (L^{-1} a)^H (L^{-1} b) ).
    Note real & imag polarizations share identical ACF covariance C.
    """
    tau = t - t0
    yw = solve_triangular(L_chol, y, lower=True)

    def res_vec(x):
        Mf, chif = x[0], x[1]
        oms = np.array([eval_qnm(md, chif) / Mf for md in modes], dtype=np.complex128)
        B = np.exp(-1j * np.outer(tau, oms))
        Bw = solve_triangular(L_chol, B, lower=True)
        c, _, _, _ = np.linalg.lstsq(Bw, yw, rcond=None)
        rw = Bw @ c - yw
        return np.concatenate([rw.real, rw.imag])

    from scipy.optimize import least_squares
    sol = least_squares(res_vec, np.array([1.0, np.clip(chif_true, -0.19, 0.979)]),
                        bounds=([0.5, -0.20], [2.0, 0.98]), ftol=1e-12, xtol=1e-12, max_nfev=200)
    Mf_hat, chif_hat = float(sol.x[0]), float(sol.x[1])
    norm_y2 = float(np.sum(np.abs(yw) ** 2))

    # Fisher at true Kerr params
    oms_t = np.array([eval_qnm(md, chif_true) for md in modes], dtype=np.complex128)
    from analyze_ringdown_validity import eval_qnm_da
    dom_dM = -oms_t
    dom_dchi = np.array([eval_qnm_da(md, chif_true) for md in modes], dtype=np.complex128)
    B_t = np.exp(-1j * np.outer(tau, oms_t))
    Bw_t = solve_triangular(L_chol, B_t, lower=True)
    c_t, _, _, _ = np.linalg.lstsq(Bw_t, yw, rcond=None)
    rw_hat = res_vec(sol.x)
    rss = float(np.sum(rw_hat ** 2))

    K = len(modes)
    J = np.empty((len(t), 2 + 2 * K), dtype=np.complex128)
    J[:, 0] = (B_t * (-1j * tau[:, None])) @ (c_t * dom_dM)
    J[:, 1] = (B_t * (-1j * tau[:, None])) @ (c_t * dom_dchi)
    for k in range(K):
        J[:, 2 + 2 * k] = B_t[:, k]
        J[:, 2 + 2 * k + 1] = 1j * B_t[:, k]
    Jw = solve_triangular(L_chol, J, lower=True)
    F = np.real(Jw.conj().T @ Jw)
    cov = np.linalg.pinv(F)
    return {
        "dMf": Mf_hat - 1.0, "dchif": chif_hat - chif_true,
        "sig_Mf_u1": float(np.sqrt(max(cov[0, 0], 0.0))),
        "sig_chif_u1": float(np.sqrt(max(cov[1, 1], 0.0))),
        "rss": rss, "norm_y2": norm_y2,
    }


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    t_wall = time.time()
    all_modes = [(2, 2, 0), (2, 2, 1), (2, 2, 2), (2, 2, 3), (3, 2, 0)]
    build_qnm_splines(all_modes)
    cat = {r["sid"]: r for r in json.load(open(os.path.join(DATA_DIR, "catalog_summary.json")))}

    # --- PART 1: Bayesian MCMC vs exact MLE+Fisher (and LSA) ---
    print("=== PART 1: MCMC vs MLE+Fisher vs LSA ===")
    mcmc_records = []
    configs = [
        # (sid, mode_tag, modes, t0, rho_peak)
        ("1155", "N2", [(2, 2, 0), (2, 2, 1), (2, 2, 2)], 0.0, 50.0),
        ("1155", "N2", [(2, 2, 0), (2, 2, 1), (2, 2, 2)], 4.0, 50.0),
        ("1155", "N2", [(2, 2, 0), (2, 2, 1), (2, 2, 2)], 8.0, 50.0),
        ("1155", "N2", [(2, 2, 0), (2, 2, 1), (2, 2, 2)], 8.0, 20.0),
        ("1155", "N2", [(2, 2, 0), (2, 2, 1), (2, 2, 2)], 8.0, 100.0),
        ("1155", "N2", [(2, 2, 0), (2, 2, 1), (2, 2, 2)], 8.0, 300.0),
        ("1155", "N0", [(2, 2, 0)], 10.0, 50.0),
        ("1155", "N0", [(2, 2, 0)], 15.0, 50.0),
        ("0305", "N2", [(2, 2, 0), (2, 2, 1), (2, 2, 2)], 4.0, 50.0),
        ("0305", "N2", [(2, 2, 0), (2, 2, 1), (2, 2, 2)], 8.0, 100.0),
        ("0185", "N2", [(2, 2, 0), (2, 2, 1), (2, 2, 2)], 8.0, 50.0),
        ("0185", "N2", [(2, 2, 0), (2, 2, 1), (2, 2, 2)], 12.0, 100.0),
    ]
    for i, (sid, stag, modes, t0, rho_pk) in enumerate(configs):
        row = cat[sid]
        chif = float(row["chif"])
        d_np = np.load(os.path.join(DATA_DIR, f"SXS_BBH_{sid}_{row['hi_lev']}.npz"))
        t_raw, h_raw = d_np["t"], d_np["h_22"]
        h_raw, _, _ = estimate_and_remove_dc(t_raw, h_raw, chif)
        T_end = min(100.0, float(t_raw[-1] - 0.1))
        t_u = np.arange(0.0, T_end + 1e-12, 0.1)
        h_u = CubicSpline(t_raw, h_raw.real)(t_u) + 1j * CubicSpline(t_raw, h_raw.imag)(t_u)
        norm0 = float(np.sqrt(np.sum(trapz_weights(t_u) * np.abs(h_u) ** 2)))
        sigma = norm0 / rho_pk

        m = t_u >= t0
        tm, ym, wm = t_u[m], h_u[m], trapz_weights(t_u[m])
        fit = fit_kerr_and_fisher(tm, ym, wm, t0, chif, modes)
        # Zero-noise marginalized MCMC (with Occam factor = exact flat-prior Bayes)
        flat, rhat, ess, acc = run_mcmc_2d_marg(tm, ym, wm, t0, modes, sigma, chif,
                                                include_occam=True, seed=100 + i)
        med = np.median(flat, axis=0)
        q16, q84 = np.percentile(flat, [16, 84], axis=0)
        sig_mc = 0.5 * (q84 - q16)
        b_mc_M = abs(med[0] - 1.0) / sig_mc[0]
        b_mc_c = abs(med[1] - chif) / sig_mc[1]
        b_mle_M = abs(fit["dMf"]) / (sigma * fit["sig_Mf_u1"])
        b_mle_c = abs(fit["dchif"]) / (sigma * fit["sig_chif_u1"])
        b_lsa_M = abs(fit["dMf_lsa"]) / (sigma * fit["sig_Mf_u1"])
        b_lsa_c = abs(fit["dchif_lsa"]) / (sigma * fit["sig_chif_u1"])

        rec = {
            "sid": sid, "model": stag, "t0": t0, "rho_peak": rho_pk,
            "b_mcmc_M": float(b_mc_M), "b_mcmc_c": float(b_mc_c),
            "b_mle_M": float(b_mle_M), "b_mle_c": float(b_mle_c),
            "b_lsa_M": float(b_lsa_M), "b_lsa_c": float(b_lsa_c),
            "sig_mcmc_M": float(sig_mc[0]), "sig_fish_M": float(sigma * fit["sig_Mf_u1"]),
            "sig_mcmc_c": float(sig_mc[1]), "sig_fish_c": float(sigma * fit["sig_chif_u1"]),
            "med_Mf": float(med[0]), "med_chif": float(med[1]),
            "mle_Mf": float(fit["Mf_hat"]), "mle_chif": float(fit["chif_hat"]),
            "rhat_max": float(np.max(rhat)), "ess_min": float(np.min(ess)), "acc": float(acc),
        }
        # Cross-check unmarginalized full-dim MCMC on one benchmark case (1155 N2 t0=8 rho=100)
        if sid == "1155" and t0 == 8.0 and rho_pk == 100.0:
            fl_full, rh_f, ess_f = run_mcmc_full_dim(tm, ym, wm, t0, modes, sigma, chif, seed=999)
            med_f = np.median(fl_full[:, :2], axis=0)
            q16f, q84f = np.percentile(fl_full[:, :2], [16, 84], axis=0)
            rec["full_dim_check"] = {
                "dim": int(fl_full.shape[1]),
                "med_Mf": float(med_f[0]), "med_chif": float(med_f[1]),
                "sig_Mf": float(0.5 * (q84f[0] - q16f[0])),
                "sig_chif": float(0.5 * (q84f[1] - q16f[1])),
                "rhat_max": float(np.max(rh_f)), "ess_min": float(np.min(ess_f)),
            }
            print(f"  [full-8D check] med=({med_f[0]:.5f},{med_f[1]:.5f}) sig=({0.5*(q84f[0]-q16f[0]):.5f},{0.5*(q84f[1]-q16f[1]):.5f}) rhat={np.max(rh_f):.4f} ess={np.min(ess_f):.0f}")

        mcmc_records.append(rec)
        print(f"  SXS:{sid} {stag} t0={t0:4.1f} rho={rho_pk:5.0f} | "
              f"b_M: MC={b_mc_M:.2f} MLE={b_mle_M:.2f} LSA={b_lsa_M:.2f} | "
              f"b_c: MC={b_mc_c:.2f} MLE={b_mle_c:.2f} LSA={b_lsa_c:.2f} | "
              f"sig_M MC/F={sig_mc[0]/(sigma*fit['sig_Mf_u1']):.2f} rhat={np.max(rhat):.4f} ess={np.min(ess):.0f}")

    # --- PART 1B: 20 Noisy realization ensemble check on SXS:1155 N2 t0=8 rho=50 ---
    print("\n=== PART 1B: 20-realization noisy injection check (1155 N2 t0=8 rho=50) ===")
    row = cat["1155"]
    chif = float(row["chif"])
    d_np = np.load(os.path.join(DATA_DIR, f"SXS_BBH_1155_{row['hi_lev']}.npz"))
    h_raw1155, _, _ = estimate_and_remove_dc(d_np["t"], d_np["h_22"], chif)
    t_u = np.arange(0.0, min(100.0, float(d_np["t"][-1] - 0.1)) + 1e-12, 0.1)
    h_u = CubicSpline(d_np["t"], h_raw1155.real)(t_u) + 1j * CubicSpline(d_np["t"], h_raw1155.imag)(t_u)
    norm0 = float(np.sqrt(np.sum(trapz_weights(t_u) * np.abs(h_u) ** 2)))
    sigma = norm0 / 50.0
    m = t_u >= 8.0
    tm, ym, wm = t_u[m], h_u[m], trapz_weights(t_u[m])
    # Discrete sample noise std: Var(n_k) = sigma^2 / dt on Re and Im (check: sum w |n_k|^2 = sum dt (sigma^2/dt * 2) -> <n|n> = 2 N!)
    dt = 0.1
    rng = np.random.default_rng(2026)
    noisy_bM, noisy_bc = [], []
    cov68_M, cov68_c = 0, 0
    for r in range(20):
        noise = (sigma / np.sqrt(dt)) * (rng.standard_normal(len(tm)) + 1j * rng.standard_normal(len(tm)))
        fl, _, _, _ = run_mcmc_2d_marg(tm, ym + noise, wm, 8.0, [(2, 2, 0), (2, 2, 1), (2, 2, 2)],
                                       sigma, chif, include_occam=True, n_chains=2, n_burn=1000, n_keep=2000, seed=500 + r)
        med = np.median(fl, axis=0)
        q16, q84 = np.percentile(fl, [16, 84], axis=0)
        noisy_bM.append((med[0] - 1.0) / (0.5 * (q84[0] - q16[0])))
        noisy_bc.append((med[1] - chif) / (0.5 * (q84[1] - q16[1])))
        cov68_M += int(q16[0] <= 1.0 <= q84[0])
        cov68_c += int(q16[1] <= chif <= q84[1])
    noisy_summary = {
        "n_realizations": 20,
        "mean_signed_bM": float(np.mean(noisy_bM)), "std_signed_bM": float(np.std(noisy_bM)),
        "mean_signed_bc": float(np.mean(noisy_bc)), "std_signed_bc": float(np.std(noisy_bc)),
        "cov68_M": cov68_M / 20.0, "cov68_c": cov68_c / 20.0,
    }
    print(f"  mean(bM)={noisy_summary['mean_signed_bM']:+.2f}+/-{noisy_summary['std_signed_bM']:.2f} cov68_M={noisy_summary['cov68_M']:.2f} | "
          f"mean(bc)={noisy_summary['mean_signed_bc']:+.2f}+/-{noisy_summary['std_signed_bc']:.2f} cov68_c={noisy_summary['cov68_c']:.2f}")

    # --- PART 2: Colored aLIGO ZDHP noise comparison ---
    print("\n=== PART 2: Colored aLIGO ZDHP noise vs flat white noise ===")
    colored_records = []
    t0_grid = np.arange(0.0, 26.1, 2.0)
    for sid in ["1155", "0305", "1220", "0185"]:
        row = cat[sid]
        chif = float(row["chif"])
        d_np = np.load(os.path.join(DATA_DIR, f"SXS_BBH_{sid}_{row['hi_lev']}.npz"))
        h_raw_c, _, _ = estimate_and_remove_dc(d_np["t"], d_np["h_22"], chif)
        # Use dt=0.5 M_f so Toeplitz matrix is only ~160x160 (fast, exact; check dt=0.25 on 1155 too!)
        dts = [0.5, 0.25] if sid == "1155" else [0.5]
        for dt_c in dts:
            t_u = np.arange(0.0, min(80.0, float(d_np["t"][-1] - 0.1)) + 1e-12, dt_c)
            h_u = CubicSpline(d_np["t"], h_raw_c.real)(t_u) + 1j * CubicSpline(d_np["t"], h_raw_c.imag)(t_u)
            for Mf_msun in [65.0, 200.0]:
                L0, dt_s = colored_acf_cholesky(t_u, Mf_msun, f_low=20.0, f_high=2048.0)
                norm0_c = float(np.sqrt(np.sum(np.abs(solve_triangular(L0, h_u, lower=True)) ** 2)))
                norm0_w = float(np.sqrt(np.sum(trapz_weights(t_u) * np.abs(h_u) ** 2)))
                modes = [(2, 2, 0), (2, 2, 1), (2, 2, 2)]
                rows_t = []
                for t0 in t0_grid:
                    i0 = int(round(t0 / dt_c))
                    tm = t_u[i0:]
                    ym = h_u[i0:]
                    # Exact marginal submatrix covariance C[i0:, i0:] => Cholesky of submatrix!
                    # (L0[i0:, i0:] is NOT Cholesky of C[i0:, i0:]; compute directly from acf lag!)
                    L_sub, _ = colored_acf_cholesky(tm, Mf_msun, f_low=20.0, f_high=2048.0)
                    fc = fit_kerr_colored_and_fisher(tm, ym, L_sub, t0, chif, modes)
                    fw = fit_kerr_and_fisher(tm, ym, trapz_weights(tm), t0, chif, modes)
                    bc_max = max(abs(fc["dMf"]) / (norm0_c * fc["sig_Mf_u1"]),
                                 abs(fc["dchif"]) / (norm0_c * fc["sig_chif_u1"]))
                    bw_max = max(abs(fw["dMf"]) / (norm0_w * fw["sig_Mf_u1"]),
                                 abs(fw["dchif"]) / (norm0_w * fw["sig_chif_u1"]))
                    rows_t.append({
                        "t0": float(t0),
                        "beta_colored": float(bc_max), "beta_white": float(bw_max),
                        "gof_colored": float(np.sqrt(fc["rss"]) / norm0_c),
                        "gof_white": float(np.sqrt(fw["rss"]) / norm0_w),
                    })
                # Compute earliest t0 where beta <= 1/100 (rho_peak=100) for colored vs white
                def first_valid(vals, thr):
                    for k, v in enumerate(vals):
                        if all(vv <= thr for vv in vals[k:]):
                            return float(t0_grid[k])
                    return np.nan
                xc100 = first_valid([r["beta_colored"] for r in rows_t], 0.01)
                xw100 = first_valid([r["beta_white"] for r in rows_t], 0.01)
                xc50 = first_valid([r["beta_colored"] for r in rows_t], 0.02)
                xw50 = first_valid([r["beta_white"] for r in rows_t], 0.02)
                print(f"  SXS:{sid} Mf={Mf_msun:5.0f}Msun dt={dt_c:.2f} | X_kerr@50: col={xc50:4.1f} wh={xw50:4.1f} | X_kerr@100: col={xc100:4.1f} wh={xw100:4.1f}")
                colored_records.append({
                    "sid": sid, "Mf_msun": Mf_msun, "dt": dt_c,
                    "X_kerr_50_colored": xc50, "X_kerr_50_white": xw50,
                    "X_kerr_100_colored": xc100, "X_kerr_100_white": xw100,
                    "rows": rows_t,
                })

    out = {
        "mcmc_vs_mle_lsa": mcmc_records,
        "noisy_ensemble": noisy_summary,
        "colored_aligo_vs_white": colored_records,
    }
    out_path = os.path.join(OUT_DIR, "validation_mcmc_lsa_colored.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2, allow_nan=False)
    print(f"\nSaved {out_path} in {time.time() - t_wall:.1f}s")


if __name__ == "__main__":
    main()

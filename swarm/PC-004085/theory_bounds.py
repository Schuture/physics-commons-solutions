#!/usr/bin/env python3
"""Exact analytical theory & numerical verification for PC-004085:
Predictive Information Bottleneck (PIB) vs Past-IB/PCA vs MSE-RRR,
and exact rare-event / behavioral-salience omission bounds.

Single-core execution:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 theory_bounds.py
"""
import json
import os
import numpy as np
from scipy import linalg, optimize


def binary_entropy_bits(p):
    p = np.clip(np.asarray(p, dtype=np.float64), 1e-15, 1.0 - 1e-15)
    return -(p * np.log2(p) + (1.0 - p) * np.log2(1.0 - p))


def gaussian_ib_exact(Sigma_pp, Sigma_ff, Sigma_pf, beta, reg=1e-10):
    """Exact Gaussian Information Bottleneck (Chechik et al. 2005, JMLR 6:165).

    Maximizes I(Z; X_f) - beta^{-1} I(Z; X_p) over p(Z | X_p) in nats.
    Returns canonical correlations rho (sorted desc), left filters U (rows in X_p space),
    gains u_star = alpha^2 / (alpha^2 + 1) in [0, 1], and exact (I_xp, I_xf) in bits.
    """
    dp = Sigma_pp.shape[0]
    df = Sigma_ff.shape[0]
    Sp = 0.5 * (Sigma_pp + Sigma_pp.T) + reg * np.eye(dp)
    Sf = 0.5 * (Sigma_ff + Sigma_ff.T) + reg * np.eye(df)

    # Whitening factors via eigendecomposition (numerically stable for near-singular cov)
    ep, Vp = linalg.eigh(Sp)
    ef, Vf = linalg.eigh(Sf)
    ep = np.maximum(ep, reg)
    ef = np.maximum(ef, reg)
    Sp_mhalf = (Vp * (ep ** -0.5)) @ Vp.T
    Sf_mhalf = (Vf * (ef ** -0.5)) @ Vf.T

    # CCA matrix M = Sp^{-1/2} Sigma_pf Sf^{-1/2}
    M = Sp_mhalf @ Sigma_pf @ Sf_mhalf
    U_w, s, Vt_w = linalg.svd(M, full_matrices=False)
    rho = np.clip(s, 0.0, 1.0 - 1e-12)
    rho2 = rho ** 2

    # Filters in original X_p coordinates (rows): z_i = w_i^T x_p with Var(w_i^T x_p) = 1
    W = (Sp_mhalf @ U_w).T  # shape (r, dp)

    # Exact optimal shrinkage u_i = Var(signal)/Var(signal+noise) for each mode
    # F(u) = -0.5 log(1 - rho^2 u) + (0.5 / beta) log(1 - u)
    # => u* = max(0, (beta * rho^2 - 1) / (rho^2 * (beta - 1)))
    if beta <= 1.0:
        u_star = np.zeros_like(rho2)
    else:
        u_star = np.where(rho2 > 1.0 / beta, (beta * rho2 - 1.0) / (rho2 * (beta - 1.0)), 0.0)
        u_star = np.clip(u_star, 0.0, 1.0 - 1e-15)

    I_xp_bits = np.sum(-0.5 * np.log2(1.0 - u_star))
    I_xf_bits = np.sum(-0.5 * np.log2(1.0 - rho2 * u_star))
    return {
        "rho": rho,
        "rho2": rho2,
        "W": W,
        "u_star": u_star,
        "I_xp_bits": float(I_xp_bits),
        "I_xf_bits": float(I_xf_bits),
        "I_full_bits": float(np.sum(-0.5 * np.log2(1.0 - rho2))),
    }


def linear_rrr_filters(Sigma_pp, Sigma_ff, Sigma_pf, reg=1e-10):
    """Exact rank-K MSE Reduced-Rank Regression (linear limit of Taylor et al. 2026).

    Minimizes E[||X_f - B A X_p||_2^2] subject to rank(A) <= K.
    Equivalent to top-K SVD of Sigma_fp Sigma_pp^{-1/2}, returning unit-variance
    latents z_i = w_i^T x_p (Var = 1) sorted by predicted future variance sigma_i^2.
    """
    dp = Sigma_pp.shape[0]
    Sp = 0.5 * (Sigma_pp + Sigma_pp.T) + reg * np.eye(dp)
    ep, Vp = linalg.eigh(Sp)
    ep = np.maximum(ep, reg)
    Sp_mhalf = (Vp * (ep ** -0.5)) @ Vp.T
    T = Sigma_pf.T @ Sp_mhalf  # (df, dp)
    _, s, Vt = linalg.svd(T, full_matrices=False)
    W = (Sp_mhalf @ Vt.T).T  # (r, dp), Cov(W X_p) = I
    return W, s ** 2


def verify_gib_against_direct_optimization():
    """Numerical check of Theorem 1 closed-form Gaussian IB vs direct L-BFGS optimization."""
    rng = np.random.default_rng(42)
    dp, df = 6, 5
    A_true = rng.normal(size=(df, dp))
    Lp = rng.normal(size=(dp, dp))
    Lf = rng.normal(size=(df, df))
    Sp = Lp @ Lp.T + 0.5 * np.eye(dp)
    Sigma_pf = Sp @ A_true.T
    Sf = A_true @ Sp @ A_true.T + 0.8 * (Lf @ Lf.T) + 0.5 * np.eye(df)

    beta = 4.0
    exact = gaussian_ib_exact(Sp, Sf, Sigma_pf, beta, reg=1e-12)
    exact_lag = exact["I_xf_bits"] - (1.0 / beta) * exact["I_xp_bits"]

    # Optimize general linear-Gaussian encoder Z = G X_p + xi, Cov(xi) = I
    def neg_obj(params):
        G = params.reshape(dp, dp)
        Sz = G @ Sp @ G.T + np.eye(dp)
        # I(Z; X_p) = 0.5 log det Sz (since Cov(Z|X_p) = I)
        _, ld_z = np.linalg.slogdet(Sz)
        # Cov(Z | X_f) = G Cov(X_p | X_f) G^T + I
        Sp_given_f = Sp - Sigma_pf @ linalg.solve(Sf, Sigma_pf.T, assume_a="pos")
        Sz_given_f = G @ Sp_given_f @ G.T + np.eye(dp)
        _, ld_zf = np.linalg.slogdet(Sz_given_f)
        I_xp = 0.5 * ld_z / np.log(2.0)
        I_xf = 0.5 * (ld_z - ld_zf) / np.log(2.0)
        return -(I_xf - (1.0 / beta) * I_xp)

    best_lag = -np.inf
    for trial in range(5):
        g0 = rng.normal(scale=1.0, size=(dp * dp,))
        res = optimize.minimize(neg_obj, g0, method="BFGS", options={"gtol": 1e-8, "maxiter": 500})
        if -res.fun > best_lag:
            best_lag = -res.fun

    return {
        "beta": beta,
        "exact_I_xp_bits": exact["I_xp_bits"],
        "exact_I_xf_bits": exact["I_xf_bits"],
        "exact_lagrangian_bits": float(exact_lag),
        "bfgs_lagrangian_bits": float(best_lag),
        "abs_diff": float(abs(exact_lag - best_lag)),
        "active_modes": int(np.sum(exact["u_star"] > 0)),
        "rho2": [round(float(x), 6) for x in exact["rho2"]],
    }


def natural_1d_field_separation():
    """Analytical comparison of PCA, MSE-RRR, and PIB (CCA) mode selection
    for a 1D natural movie field with S(k) ~ (k^2 + k0^2)^{-alpha/2},
    noise sigma_n^2, and stochastic drift + scale-dependent diffusion.
    """
    k = np.linspace(0.0005, 4.0, 4000)
    alpha = 2.0   # 1/f^2 power spectrum (natural scenes)
    k0 = 0.05
    sigma_n2 = 1e-3
    dt = 0.1      # 100 ms horizon
    sigma_v = 0.35
    gamma0 = 0.5
    D = 0.3

    S = (k ** 2 + k0 ** 2) ** (-alpha / 2.0)
    S = S / S[0]  # normalize DC to 1
    C_dyn = np.exp(-0.5 * (k * sigma_v * dt) ** 2 - (gamma0 + D * k ** 2) * dt)

    score_pca_var = S                                       # unwhitened PCA variance order
    score_past_ib = S / (S + sigma_n2)                      # noisy past-IB / whitening SNR order
    score_rrr = (S ** 2 * C_dyn ** 2) / (S + sigma_n2)      # predicted future variance (MSE-RRR)
    score_pib = (S / (S + sigma_n2)) * (C_dyn ** 2)         # squared canonical correlation rho^2(k)

    # Critical bandwidths where score drops to 50% of peak (measures flattening / high-k retention)
    def half_bw(score):
        idx = np.where(score >= 0.5 * score.max())[0]
        return float(k[idx[-1]])

    # Also test 2D anisotropic / coherent drift with L >= 2 frames (AR(2) wave-packet with noise)
    # Single mode with velocity v0 known up to residual acceleration noise sigma_a:
    # rho^2(k) = SNR(k) * exp(-k^2 sigma_a^2 dt^4 / 8)
    sigma_a = 15.0
    C_coh = np.exp(-0.5 * (k * sigma_a * dt ** 2 / 2.0) ** 2 - 0.1 * dt)
    score_pib_coh = (S / (S + sigma_n2)) * (C_coh ** 2)
    score_rrr_coh = (S ** 2 * C_coh ** 2) / (S + sigma_n2)

    # Also test IR cutoff sensitivity k0 in {0.005, 0.05, 0.20}
    k0_sensitivity = []
    for k0_val in [0.005, 0.05, 0.20]:
        Sk = (k ** 2 + k0_val ** 2) ** (-alpha / 2.0)
        Sk /= Sk[0]
        sr = (Sk ** 2 * C_dyn ** 2) / (Sk + sigma_n2)
        sp = (Sk / (Sk + sigma_n2)) * (C_dyn ** 2)
        k0_sensitivity.append({
            "k0": k0_val,
            "k_half_rrr_mse": round(half_bw(sr), 5),
            "k_half_pib_cca": round(half_bw(sp), 5),
            "ratio_pib_over_rrr": round(half_bw(sp) / half_bw(sr), 2),
        })

    return {
        "params": {"alpha": alpha, "k0": k0, "sigma_n2": sigma_n2, "dt": dt,
                   "sigma_v": sigma_v, "gamma0": gamma0, "D": D},
        "k0_sensitivity": k0_sensitivity,
        "diffusive_advective": {
            "k_half_pca_variance": half_bw(score_pca_var),
            "k_half_past_ib_snr": half_bw(score_past_ib),
            "k_half_rrr_mse": half_bw(score_rrr),
            "k_half_pib_cca": half_bw(score_pib),
            "ratio_pib_over_rrr_k_half": half_bw(score_pib) / half_bw(score_rrr),
            "ratio_past_ib_over_pib_k_half": half_bw(score_past_ib) / half_bw(score_pib),
            "rho2_at_k05": float(np.interp(0.5, k, score_pib)),
            "rrr_rel_at_k05": float(np.interp(0.5, k, score_rrr / score_rrr.max())),
            "rho2_at_k10": float(np.interp(1.0, k, score_pib)),
            "rrr_rel_at_k10": float(np.interp(1.0, k, score_rrr / score_rrr.max())),
            "past_ib_at_k20": float(np.interp(2.0, k, score_past_ib)),
            "pib_at_k20": float(np.interp(2.0, k, score_pib)),
        },
        "coherent_drift_L2": {
            "k_half_rrr_mse": half_bw(score_rrr_coh),
            "k_half_pib_cca": half_bw(score_pib_coh),
            "ratio_pib_over_rrr_k_half": half_bw(score_pib_coh) / half_bw(score_rrr_coh),
        },
    }


def verify_rare_event_omission_theorem():
    """Exact verification of Theorem 2 (Rare-Event Omission in Stimulus-Only PIB).

    Mixture: P = (1 - eps) P_0 + eps P_1.
    Background P_0: d_bg=4 independent Gaussian AR(1) modes with correlations rho_bg.
    Rare salient event P_1: orthogonal 1D mode with variance s_r^2 in past and future,
    correlation rho_r (even rho_r = 0.99, completely predictable!).

    Case A (Fixed-rank K linear Gaussian PIB / CCA):
      Since the rare event has mean 0 and is orthogonal to P_0, the mixture covariances are
      block-diagonal with:
        Sigma_pp_rare = eps * s_r^2 + sigma_n^2,
        Sigma_ff_rare = eps * s_r^2 + sigma_n^2,
        Sigma_pf_rare = eps * rho_r * s_r^2.
      Exact mixture canonical correlation:
        rho_mix(eps) = eps * rho_r * s_r^2 / (eps * s_r^2 + sigma_n^2).
      CRITICAL LIMIT:
        - If sensor noise sigma_n^2 > 0, rho_mix(eps) -> 0 as eps -> 0!
          Exact drop threshold: eps < eps* = sigma_n^2 * rho_K / (s_r^2 * (rho_r - rho_K))!
        - EVEN AT sigma_n^2 = 0 (noiseless), a Gaussian-channel encoder with isotropic
          encoder noise sigma_enc^2 loses the mode whenever eps * rho_r^2 < ...
          specifically in the Gaussian IB Lagrangian, the rare mode requires beta > 1 / rho_mix^2!
        - Furthermore, for finite SNR s_r^2 / sigma_n^2, check empirical CCA from N samples!

    Case B (Unrestricted nonlinear PIB with binary rare event E ~ Bern(eps)):
      If signaling E requires detector bit cost I(Z_det; X_p) and yields predictive gain
      I(Z_det; X_f), the mode is dropped iff I(Z_det; X_f) / I(Z_det; X_p) <= 1 / beta.
      For a noisy rare cue with detection mutual info I(E; X_p) and future predictability
      eta_f = I(E; X_f) / H_2(eps), verify exact drop vs keep against binary channel optimization!
    """
    rho_bg = np.array([0.85, 0.72, 0.58, 0.42])
    s_bg2 = 1.0
    s_r2 = 1.0
    rho_r = 0.99  # nearly 100% predictable rare event!
    sigma_n2 = 0.05
    # With noise, bg canonical correlations are rho_bg * s_bg2 / (s_bg2 + sigma_n2)
    rho_bg_obs = rho_bg * s_bg2 / (s_bg2 + sigma_n2)
    K = 3
    rho_K = rho_bg_obs[K - 1]
    eps_star_theory = sigma_n2 * rho_K / (s_r2 * (rho_r - rho_K))

    # Numerical sweep using exact matrix CCA + finite-sample Monte Carlo check
    eps_grid = np.array([1e-4, 5e-4, 1e-3, 5e-3, 1e-2, 3e-2, 5e-2, 0.1, 0.2, 0.5])
    rows = []
    for eps in eps_grid:
        dp = len(rho_bg) + 1
        Sp = np.diag(np.append(np.full(len(rho_bg), s_bg2 + sigma_n2), eps * s_r2 + sigma_n2))
        Sf = Sp.copy()
        Spf = np.diag(np.append(rho_bg * s_bg2, eps * rho_r * s_r2))
        res = gaussian_ib_exact(Sp, Sf, Spf, beta=1.0 / (rho_K ** 2) + 1e-6, reg=1e-12)
        # Identify whether the rare coordinate (index 4) is in top K
        W_rare_loading = np.abs(res["W"][:K, 4])
        rare_selected = bool(np.max(W_rare_loading) > 0.1)
        rho_rare_theory = float(eps * rho_r * s_r2 / (eps * s_r2 + sigma_n2))
        # Exact rare-event variance in top-K subspace at the mixture optimum
        beta_exact = 1.0 / (rho_K ** 2)
        u_rare_ib = max(0.0, (beta_exact * rho_rare_theory ** 2 - 1.0) / (rho_rare_theory ** 2 * (beta_exact - 1.0)))
        rows.append({
            "eps": float(eps),
            "rho_mix_rare_theory": round(rho_rare_theory, 6),
            "rho_K_bg": round(float(rho_K), 6),
            "rare_in_topK_cca": rare_selected,
            "u_rare_at_beta_K": round(float(u_rare_ib), 6),
            "H2_eps_bits": round(float(binary_entropy_bits(eps)), 6),
        })

    # Verify via actual Monte Carlo simulation with N=50000 samples at eps = 0.01 (below eps*) and 0.2 (above eps*)
    rng = np.random.default_rng(0)
    mc_checks = {}
    for eps in [0.01, 0.20]:
        N = 50000
        d_bg = len(rho_bg)
        Xp = np.zeros((N, d_bg + 1))
        Xf = np.zeros((N, d_bg + 1))
        z_bg = rng.normal(size=(N, d_bg))
        n_bg = rng.normal(size=(N, d_bg))
        Xp[:, :d_bg] = z_bg + rng.normal(scale=np.sqrt(sigma_n2), size=(N, d_bg))
        Xf[:, :d_bg] = rho_bg * z_bg + np.sqrt(1.0 - rho_bg ** 2) * n_bg + rng.normal(scale=np.sqrt(sigma_n2), size=(N, d_bg))
        E = rng.random(N) < eps
        zr = rng.normal(size=E.sum())
        nr = rng.normal(size=E.sum())
        Xp[E, d_bg] = zr
        Xf[E, d_bg] = rho_r * zr + np.sqrt(1.0 - rho_r ** 2) * nr
        Xp[:, d_bg] += rng.normal(scale=np.sqrt(sigma_n2), size=N)
        Xf[:, d_bg] += rng.normal(scale=np.sqrt(sigma_n2), size=N)
        Sp_mc = np.cov(Xp, rowvar=False)
        Sf_mc = np.cov(Xf, rowvar=False)
        Spf_mc = np.cov(Xp, Xf, rowvar=False)[:5, 5:]
        res_mc = gaussian_ib_exact(Sp_mc, Sf_mc, Spf_mc, beta=1.0 / (rho_K ** 2), reg=1e-12)
        mc_checks[str(eps)] = {
            "rare_loading_topK": round(float(np.max(np.abs(res_mc["W"][:K, 4]))), 5),
            "rare_selected_topK": bool(np.max(np.abs(res_mc["W"][:K, 4])) > 0.1),
            "top4_rho": [round(float(x), 4) for x in res_mc["rho"][:4]],
        }

    # Case B: Exact nonlinear binary-channel bound check (rare event E with prob eps,
    # noisy cue X_p = E xor Bern(p_err), future X_f = E xor Bern(q_err))
    # Data processing: I(Z; X_f) <= I(Z; X_p) * eta, where eta = I(E; X_f)/H2(eps) ...
    # Exact BSC ratio (Mrs. Gerber's lemma / exact binary channel optimization):
    eps = 0.01
    p_obs = 0.01  # X_p is clean cue of E (false pos/neg rate 0.01)
    q_fut = 0.25  # E only moderately predictable from future X_f (noisy future outcome)
    # Wait: even simpler, test deterministic rare event vs noisy background
    # For a binary channel Z = X_p xor Bern(alpha):
    # X_p ~ Bern(pi_p), X_f = X_p xor Bern(r)
    pi_e = 0.01
    r_fut = 0.30  # high future uncertainty of E -> low predictability per bit
    alphas = np.linspace(0.0, 0.5, 501)
    # I(Z; X_p) = H2(pi_e * (1-a) + (1-pi_e)*a) - H2(a)
    pz = pi_e * (1.0 - alphas) + (1.0 - pi_e) * alphas
    I_zp = binary_entropy_bits(pz) - binary_entropy_bits(alphas)
    # P(X_f=1 | Z=1), P(X_f=1 | Z=0)
    # P(X_p=1, Z=1) = pi_e*(1-a), P(X_p=0, Z=1) = (1-pi_e)*a
    px1_z1 = pi_e * (1.0 - alphas) / np.maximum(pz, 1e-15)
    pf1_z1 = px1_z1 * (1.0 - r_fut) + (1.0 - px1_z1) * r_fut
    px1_z0 = pi_e * alphas / np.maximum(1.0 - pz, 1e-15)
    pf1_z0 = px1_z0 * (1.0 - r_fut) + (1.0 - px1_z0) * r_fut
    pf1 = pi_e * (1.0 - r_fut) + (1.0 - pi_e) * r_fut
    I_zf = binary_entropy_bits(pf1) - (pz * binary_entropy_bits(pf1_z1) + (1.0 - pz) * binary_entropy_bits(pf1_z0))
    ratio_nl = np.divide(I_zf, I_zp, out=np.zeros_like(I_zf), where=I_zp > 1e-12)
    # Slope at alpha=0.5 (strong data processing coefficient eta_SDPI = (1 - 2 r_fut)^2 * ...):
    # Note exact SDPI for BSC(r) on Bern(pi) is <= (1 - 2r)^2!
    eta_sdpi_bound = (1.0 - 2.0 * r_fut) ** 2
    max_ratio_nl = float(np.max(ratio_nl))

    # Exact peak at alpha=0 (noiseless detector Z = X_p) for SYMMETRIC BSC encoders only:
    exact_alpha0_ratio = float((binary_entropy_bits(pf1) - binary_entropy_bits(r_fut)) / binary_entropy_bits(pi_e))
    exact_alpha05_limit = float(eta_sdpi_bound * (pi_e * (1.0 - pi_e)) / (pf1 * (1.0 - pf1)))

    # TRUE UNRESTRICTED ASYMMETRIC BINARY KL-SDPI SUPREMUM (Anantharam et al. 2013; Polyanskiy & Wu 2017):
    # eta_KL(Bern(eps), BSC(r)) = sup_{q in [0,1], q != eps} D_KL(q * r || pf1) / D_KL(q || eps)
    # where q * r = q(1-r) + (1-q)r. Achieved by an asymmetric Z-channel encoder!
    def d_kl_bern(p, q):
        p = np.clip(p, 1e-15, 1.0 - 1e-15)
        q = np.clip(q, 1e-15, 1.0 - 1e-15)
        return p * np.log2(p / q) + (1.0 - p) * np.log2((1.0 - p) / (1.0 - q))

    q_grid = np.concatenate([np.linspace(1e-6, pi_e - 1e-5, 200), np.linspace(pi_e + 1e-5, 1.0 - 1e-6, 4000)])
    ratios_kl = d_kl_bern(q_grid * (1.0 - r_fut) + (1.0 - q_grid) * r_fut, pf1) / np.maximum(d_kl_bern(q_grid, pi_e), 1e-15)
    idx_best = int(np.argmax(ratios_kl))
    q_star = float(q_grid[idx_best])
    eta_kl_asym = float(ratios_kl[idx_best])
    # Exact Z-channel limit (b=0, a->0): D_KL(1-r || pf1) / log2(1/eps)
    z_chan_limit = float(d_kl_bern(1.0 - r_fut, pf1) / np.log2(1.0 / pi_e))

    # Explicit asymmetric Z-channel counterexample at beta = 15.0 (< symmetric 16.71, > true 13.87):
    # P(Z=1|E=1) = a = 0.05, P(Z=1|E=0) = b = 0.0
    a_ce = 0.05
    pz1_ce = pi_e * a_ce
    # I(Z; E) = H2(pz1) - pi_e * H2(a)
    I_ze_ce = float(binary_entropy_bits(pz1_ce) - pi_e * binary_entropy_bits(a_ce))
    # P(X_f=1|Z=1) = 1 - r_fut; P(X_f=1|Z=0) = (pf1 - pz1*(1-r_fut)) / (1 - pz1)
    pf1_z0_ce = (pf1 - pz1_ce * (1.0 - r_fut)) / (1.0 - pz1_ce)
    I_zf_ce = float(binary_entropy_bits(pf1) - (pz1_ce * binary_entropy_bits(1.0 - r_fut) + (1.0 - pz1_ce) * binary_entropy_bits(pf1_z0_ce)))
    beta_ce = 15.0
    lag_ce = I_zf_ce - I_ze_ce / beta_ce

    # Case C: High-amplitude / mean-shifted rare looming event (nonlinear SNR check!)
    mu_r = 3.0
    disc = 1.0 - 4.0 * sigma_n2 * rho_K / (mu_r ** 2 * (rho_r - rho_K))
    eps_star_mean_shift = 0.5 * (1.0 - np.sqrt(max(0.0, disc)))

    return {
        "theorem_2_linear_fixed_rank": {
            "rho_bg": rho_bg.tolist(),
            "rho_bg_obs": [round(float(x), 6) for x in rho_bg_obs],
            "K": K,
            "rho_K": round(float(rho_K), 6),
            "rho_rare": rho_r,
            "sigma_n2": sigma_n2,
            "eps_star_theory": round(float(eps_star_theory), 6),
            "eps_star_mean_shift_mu3": round(float(eps_star_mean_shift), 6),
            "sweep": rows,
            "mc_checks_N50000": mc_checks,
        },
        "theorem_2_nonlinear_sdpi": {
            "eps": pi_e,
            "future_flip_r": r_fut,
            "symmetric_bsc_only": {
                "max_I_zf_over_I_zp": round(max_ratio_nl, 6),
                "exact_alpha0_ratio": round(exact_alpha0_ratio, 6),
                "exact_alpha05_limit": round(exact_alpha05_limit, 6),
                "beta_drop_threshold_sym_bsc": round(1.0 / exact_alpha0_ratio, 4),
            },
            "asymmetric_kl_sdpi_unrestricted": {
                "eta_kl_supremum": round(eta_kl_asym, 6),
                "q_star": round(q_star, 4),
                "z_channel_limit": round(z_chan_limit, 6),
                "bsc_input_indep_1m2r_sq": round(eta_sdpi_bound, 6),
                "beta_drop_threshold_unrestricted": round(1.0 / eta_kl_asym, 4),
                "z_channel_beta_limit": round(1.0 / z_chan_limit, 4),
                "counterexample_at_beta15": {
                    "a": a_ce, "b": 0.0, "beta": beta_ce,
                    "I_ze_bits": float(f"{I_ze_ce:.6e}"),
                    "I_zf_bits": float(f"{I_zf_ce:.6e}"),
                    "ratio": round(I_zf_ce / I_ze_ce, 6),
                    "lagrangian_bits": float(f"{lag_ce:.6e}"),
                    "strictly_positive": bool(lag_ce > 0.0),
                },
            },
            "bound_holds": bool(eta_kl_asym <= eta_sdpi_bound + 1e-6 and abs(max_ratio_nl - exact_alpha0_ratio) < 1e-6 and lag_ce > 0.0),
            "note": "Unrestricted asymmetric binary channels achieve strictly higher ratio (0.072104 -> beta_drop=13.8688) than symmetric BSC (0.059841 -> 16.7109), both below input-independent (1-2r)^2=0.16. Any beta < 1 / eta_kl_supremum drops E regardless of utility V.",
        },
    }


def main():
    out = {
        "theorem_1_gib_verification": verify_gib_against_direct_optimization(),
        "theorem_1_natural_1d_spectrum": natural_1d_field_separation(),
        "theorem_2_rare_event_omission": verify_rare_event_omission_theorem(),
    }
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "theory_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(json.dumps(out, indent=2))
    print(f"\nSaved to {out_path}")


if __name__ == "__main__":
    main()

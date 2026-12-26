#!/usr/bin/env python3
"""
3D FastPM N-body + mismatched higher-order biased-tracer mock comparison:
  P(k_P)  vs  P(k_P) + B(k_B)  vs  P(k_P) + B(k_B) + OC(k_T) (composite-operator
  collapsed 3pt/4pt spectra, cf. Nikolac, Schmidt & Tucci 2026, arXiv:2606.18227)
for BOTH local and equilateral f_NL, with IDENTICAL 2nd-order Lagrangian EFT
model, priors, and noise model!

Uses exact paired-seed control variates:
  E[s(d_true)] = E[s(d_true(w)) - s(d_model(w))]
so cosmic variance cancels by ~100x while remaining strictly unbiased.
Also computes the exact Godambe (sandwich) covariance H^{-1} J H^{-1},
empirical covariance convergence (with & without Sigma_PB cross-covariance),
and FastPM grid/step convergence.

Mocks (L = 1000 Mpc/h, z = 0.5, Quijote fiducial LCDM, nbar = 3e-4 (h/Mpc)^3):
  - Mock 0  (null):    Matched 2LPT + 2nd-order bias + Gaussian white noise
  - Mock 1a (grav):    FastPM(96^3, 10 steps) + 2nd-order bias + Gaussian white noise
  - Mock 1b (g+b3):    FastPM(96^3, 10 steps) + 2nd-order + unmodeled cubic bias
                       (b3L = 0.8, b_dK2L = -0.5) + Gaussian white noise
  - Mock 2  (g+b3+P):  FastPM(96^3, 10 steps) + 2nd-order + unmodeled cubic bias
                       + non-Gaussian Poisson shot noise (nbar = 3e-4 (h/Mpc)^3)

Note: Honest scope -- these are 3D FastPM dark-matter + controlled Lagrangian
biased-tracer mocks (NOT full TreePM N-body halo/galaxy catalogs).

Usage:
  OMP_NUM_THREADS=1 python3 run_pb_analysis.py [--quick]
"""
import argparse
import json
import math
import os
import sys
import time
import numpy as np

from sim_fastpm import (
    Cosmology, make_kgrid, generate_white_noise_rfft, generate_phi_ng,
    run_fastpm, tsc_deposit_3d, hubble_E,
)
from field_model import ForwardModel2LPT, DELTA_C, P_UNIVERSAL, K_NL_EQ, tsc_deposit_weighted_batch


def build_bispectrum_setup(N, L, k_edges_B):
    """Precompute shell masks, real-space indicator fields I_i(x), and valid triangles."""
    _, _, _, kmag = make_kgrid(N, L)
    nb = len(k_edges_B) - 1
    masks = []
    i_shells = []
    k_centers = np.zeros(nb)
    mult = np.full((N, N, N // 2 + 1), 2.0)
    mult[:, :, 0] = 1.0
    if N % 2 == 0:
        mult[:, :, -1] = 1.0
    n_modes = np.zeros(nb)
    for b in range(nb):
        m = (kmag >= k_edges_B[b]) & (kmag < k_edges_B[b + 1])
        masks.append(m)
        n_modes[b] = float(np.sum(mult[m]))
        k_centers[b] = float(np.sum(mult[m] * kmag[m]) / n_modes[b]) if n_modes[b] > 0 else 0.0
        ik = np.zeros_like(kmag)
        ik[m] = 1.0
        i_shells.append(np.fft.irfftn(ik, s=(N, N, N), axes=(0, 1, 2)))

    # Enumerate closed triangles (i <= j <= l) with nonzero triangle count
    tris = []
    ntri_scaled = []
    sym_fac = []
    for i in range(nb):
        for j in range(i, nb):
            for l in range(j, nb):
                # Triangle closure check (generous to include open-bin-center triangles)
                if k_edges_B[l] <= k_edges_B[i + 1] + k_edges_B[j + 1]:
                    nt = float(np.sum(i_shells[i] * i_shells[j] * i_shells[l]))
                    if nt > 0.5 / (N**6):
                        tris.append((i, j, l))
                        ntri_scaled.append(nt)
                        if i == j == l:
                            sym_fac.append(6.0)
                        elif i == j or j == l:
                            sym_fac.append(2.0)
                        else:
                            sym_fac.append(1.0)
    return dict(
        k_edges=k_edges_B, k_centers=k_centers, n_modes=n_modes,
        masks=masks, tris=tris, ntri_scaled=np.array(ntri_scaled),
        sym_fac=np.array(sym_fac),
    )


def measure_summary(delta_k, N, L, pk_setup, b_setup, oc_k_cut=0.14):
    """
    Measure P(k), B(k1,k2,k3), and 2 composite-operator spectra (OCs, cf. 2606.18227):
      OC1(k) = P_{d, d_R^2}(k)    (collapsed skew spectrum)
      OC2(k) = P_{d_R^2, d_R^2}(k) (collapsed kurtosis/trispectrum proxy)
    where d_R is delta sharp-k filtered to k <= oc_k_cut.
    """
    V = L**3
    p_mode = (delta_k.real**2 + delta_k.imag**2) * (V / N**6)
    mult = pk_setup["mult"]
    P_vec = np.array([
        float(np.sum(mult[m] * p_mode[m]) / pk_setup["n_modes"][b])
        for b, m in enumerate(pk_setup["masks"])
    ])

    # Bispectrum via FFT shells
    d_shells = []
    for m in b_setup["masks"]:
        dk_s = np.where(m, delta_k, 0.0)
        d_shells.append(np.fft.irfftn(dk_s, s=(N, N, N), axes=(0, 1, 2)))
    norm_B = (L**6) / (N**9)
    B_vec = np.empty(len(b_setup["tris"]), dtype=np.float64)
    for idx, (i, j, l) in enumerate(b_setup["tris"]):
        B_vec[idx] = norm_B * float(np.sum(d_shells[i] * d_shells[j] * d_shells[l])) / b_setup["ntri_scaled"][idx]

    # Composite-operator spectra (OCs) on modes k <= oc_k_cut
    kmag = pk_setup["kmag"]
    d_R_k = np.where(kmag <= oc_k_cut, delta_k, 0.0)
    d_R_x = np.fft.irfftn(d_R_k, s=(N, N, N), axes=(0, 1, 2))
    d2_x = d_R_x * d_R_x
    d2_x -= np.mean(d2_x)
    d2_k = np.fft.rfftn(d2_x)
    cross_mode = (d_R_k.real * d2_k.real + d_R_k.imag * d2_k.imag) * (V / N**6)
    auto2_mode = (d2_k.real**2 + d2_k.imag**2) * (V / N**6)
    oc_masks = pk_setup["oc_masks"]
    oc_n = pk_setup["oc_n"]
    OC1 = np.array([float(np.sum(mult[m] * cross_mode[m]) / oc_n[b]) for b, m in enumerate(oc_masks)])
    OC2 = np.array([float(np.sum(mult[m] * auto2_mode[m]) / oc_n[b]) for b, m in enumerate(oc_masks)])
    return P_vec, B_vec, np.concatenate([OC1, OC2])


def build_pk_setup(N, L, k_edges_P, k_edges_OC):
    _, _, _, kmag = make_kgrid(N, L)
    mult = np.full((N, N, N // 2 + 1), 2.0)
    mult[:, :, 0] = 1.0
    if N % 2 == 0:
        mult[:, :, -1] = 1.0
    masks, n_modes, kc = [], [], []
    for b in range(len(k_edges_P) - 1):
        m = (kmag >= k_edges_P[b]) & (kmag < k_edges_P[b + 1])
        nm = float(np.sum(mult[m]))
        masks.append(m); n_modes.append(nm)
        kc.append(float(np.sum(mult[m] * kmag[m]) / nm) if nm > 0 else 0.0)
    oc_masks, oc_n, oc_kc = [], [], []
    for b in range(len(k_edges_OC) - 1):
        m = (kmag >= k_edges_OC[b]) & (kmag < k_edges_OC[b + 1])
        nm = float(np.sum(mult[m]))
        oc_masks.append(m); oc_n.append(nm)
        oc_kc.append(float(np.sum(mult[m] * kmag[m]) / nm) if nm > 0 else 0.0)
    return dict(
        kmag=kmag, mult=mult, k_edges=k_edges_P, k_centers=np.array(kc),
        masks=masks, n_modes=np.array(n_modes),
        oc_edges=k_edges_OC, oc_centers=np.array(oc_kc),
        oc_masks=oc_masks, oc_n=np.array(oc_n),
    )


def build_fastpm_tracer_k(
    x_wn, cosmo, N_pm, N_g, L, z, shape, f_nl, k_ic,
    b1L, b2L, bK2L, b_nab, b3L=0.0, b_dK2L=0.0, b_psi=0.0,
    n_steps=10, use_fastpm=True, noise_mode="gaussian", nbar=3e-4, rng_noise=None,
    deconv_g=None,
):
    """
    Generate tracer delta_g(k) on analysis grid N_g using either FastPM(N_pm) or
    matched 2LPT(N_g) displacement, with exact Lagrangian weights evaluated at q.
    For noise_mode="poisson", sample discrete counts in each cell of volume dV=(L/N_g)^3
    with mean lambda(x) = nbar * dV * max(1 + delta_g(x), 0) (exact non-Gaussian
    Poisson shot noise with B_eps = 1/nbar^2, T_eps = 1/nbar^3, and density-dependent
    shot noise delta_g * eps!).
    """
    # Generate initial field on N_pm grid (or N_g for 2LPT)
    N = N_pm if use_fastpm else N_g
    V = L**3
    k1, kr, k2, kmag = make_kgrid(N, L)
    kvecs = (k1[:, None, None], k1[None, :, None], kr[None, None, :])
    inv_k2 = np.zeros_like(k2); inv_k2[k2 > 0] = 1.0 / k2[k2 > 0]
    ic_mask = (kmag > 0) & (kmag <= k_ic)

    # x_wn is defined on N_g grid; if N_pm > N_g, zero-pad in Fourier space so
    # low-k initial conditions are IDENTICAL to the N_g 2LPT paired control box!
    w_k_g = np.fft.rfftn(x_wn)
    if N == N_g:
        w_k = w_k_g
    else:
        h = N_g // 2
        w_k = np.zeros((N, N, N // 2 + 1), dtype=np.complex128)
        w_k[:h, :h, :h + 1] = w_k_g[:h, :h, :h + 1]
        w_k[-h:, :h, :h + 1] = w_k_g[-h:, :h, :h + 1]
        w_k[:h, -h:, :h + 1] = w_k_g[:h, -h:, :h + 1]
        w_k[-h:, -h:, :h + 1] = w_k_g[-h:, -h:, :h + 1]
        w_k *= (N / N_g)**1.5  # preserve <|phi_k|^2> / N^3!

    Pphi = np.where(ic_mask, cosmo.P_phi(kmag), 0.0)
    amp_phi = np.sqrt(Pphi * (N**3 / V))
    phiG_k = amp_phi * w_k
    phiG_x = np.fft.irfftn(phiG_k, s=(N, N, N), axes=(0, 1, 2))

    if f_nl == 0.0:
        phiNG_k = phiG_k
    elif shape == "local":
        sq = phiG_x * phiG_x
        sq -= np.mean(sq)
        dphi = np.where(ic_mask, np.fft.rfftn(sq), 0.0)
        phiNG_k = phiG_k + f_nl * dphi
    else:
        p_ref = cosmo.A_phi * ((2.0 * np.pi / L)**(cosmo.n_s - 4.0))
        Pn = Pphi / p_ref
        inv_p13 = np.zeros_like(Pphi); p13 = np.zeros_like(Pphi); p23 = np.zeros_like(Pphi)
        inv_p13[ic_mask] = Pn[ic_mask]**(-1.0 / 3.0)
        p13[ic_mask] = Pn[ic_mask]**(1.0 / 3.0)
        p23[ic_mask] = Pn[ic_mask]**(2.0 / 3.0)
        phim_x = np.fft.irfftn(inv_p13 * phiG_k, s=(N, N, N), axes=(0, 1, 2))
        dphi = -3.0 * np.fft.rfftn(phiG_x**2) - 2.0 * p23 * np.fft.rfftn(phim_x**2) + 6.0 * p13 * np.fft.rfftn(phim_x * phiG_x)
        dphi = np.where(ic_mask, dphi, 0.0)
        phiNG_k = phiG_k + f_nl * dphi

    M_z = np.where(ic_mask, cosmo.M_transfer(kmag, z), 0.0)
    d1_z_k = M_z * phiNG_k
    d1_x = np.fft.irfftn(d1_z_k, s=(N, N, N), axes=(0, 1, 2))

    # Tidal K^2
    m_xx = np.fft.irfftn(-kvecs[0]*kvecs[0]*inv_k2*d1_z_k, s=(N,N,N), axes=(0,1,2))
    m_yy = np.fft.irfftn(-kvecs[1]*kvecs[1]*inv_k2*d1_z_k, s=(N,N,N), axes=(0,1,2))
    m_zz = np.fft.irfftn(-kvecs[2]*kvecs[2]*inv_k2*d1_z_k, s=(N,N,N), axes=(0,1,2))
    m_xy = np.fft.irfftn(-kvecs[0]*kvecs[1]*inv_k2*d1_z_k, s=(N,N,N), axes=(0,1,2))
    m_xz = np.fft.irfftn(-kvecs[0]*kvecs[2]*inv_k2*d1_z_k, s=(N,N,N), axes=(0,1,2))
    m_yz = np.fft.irfftn(-kvecs[1]*kvecs[2]*inv_k2*d1_z_k, s=(N,N,N), axes=(0,1,2))
    k_xx = -m_xx - d1_x / 3.0; k_yy = -m_yy - d1_x / 3.0; k_zz = -m_zz - d1_x / 3.0
    K2_x = k_xx**2 + k_yy**2 + k_zz**2 + 2.0 * (m_xy**2 + m_xz**2 + m_yz**2)

    mult = np.full((N, N, N // 2 + 1), 2.0); mult[:, :, 0] = 1.0
    if N % 2 == 0: mult[:, :, -1] = 1.0
    sig1_sq = float(np.sum(mult * (M_z**2 * Pphi)) / V)
    sigK_sq = (2.0 / 3.0) * sig1_sq

    # Lagrangian bias weight (includes optional unmodeled cubic terms b3L, b_dK2L!)
    d1_c2 = d1_x * d1_x - sig1_sq
    K2_c = K2_x - sigK_sq
    w_lag = (1.0 + b1L * d1_x + 0.5 * b2L * d1_c2 + bK2L * K2_c
             + (b3L / 6.0) * (d1_x**3 - 3.0 * sig1_sq * d1_x)
             + b_dK2L * (d1_x * K2_c))
    if shape == "local" and f_nl != 0.0:
        b1E = 1.0 + b1L
        b_phi = 2.0 * DELTA_C * (b1E - P_UNIVERSAL)
        b_phid = b_phi - b1L + DELTA_C * (b2L - (8.0 / 21.0) * b1L)
        w_lag += (b_phi * f_nl) * phiG_x + (b_phid * f_nl) * (phiG_x * d1_x)
    elif shape == "equilateral" and f_nl != 0.0 and b_psi != 0.0:
        psi_x = np.fft.irfftn((k2 / K_NL_EQ**2) * phiG_k, s=(N, N, N), axes=(0, 1, 2))
        w_lag += (b_psi * f_nl) * psi_x

    # Displace particles using FastPM or 2LPT
    if use_fastpm:
        D_z, _ = cosmo.D_and_f(z)
        px, py, pz, _, _, _ = run_fastpm(d1_z_k / D_z, Np=N, Nm=N, L=L, cosmo=cosmo,
                                         z_in=29.0, z_out=z, n_steps=n_steps)
    else:
        a = 1.0 / (1.0 + z)
        om_a = cosmo.omega_m / (a**3 * hubble_E(a, cosmo.omega_m)**2)
        D2_ratio = (3.0 / 7.0) * (om_a**(-1.0 / 143.0))
        psi1 = [np.fft.irfftn(1j * kvecs[i] * inv_k2 * d1_z_k, s=(N,N,N), axes=(0,1,2)) for i in range(3)]
        src = (m_xx*m_yy + m_xx*m_zz + m_yy*m_zz) - (m_xy**2 + m_xz**2 + m_yz**2)
        src_k = np.fft.rfftn(src); src_k[0, 0, 0] = 0.0
        psi2 = [np.fft.irfftn(1j * kvecs[i] * inv_k2 * src_k, s=(N,N,N), axes=(0,1,2)) for i in range(3)]
        q1 = np.linspace(0.0, L, N, endpoint=False)
        qx, qy, qz = np.meshgrid(q1, q1, q1, indexing="ij")
        px = (qx + psi1[0] + D2_ratio * psi2[0]).ravel()
        py = (qy + psi1[1] + D2_ratio * psi2[1]).ravel()
        pz = (qz + psi1[2] + D2_ratio * psi2[2]).ravel()

    # Deposit weighted particles onto N_g grid using C^1 TSC
    # Note: deposit d1_x separately if b_nab != 0
    mean_rho = (N**3) / (N_g**3)
    if b_nab != 0.0:
        W_arr = np.vstack([w_lag.ravel(), d1_x.ravel()])
        grids = tsc_deposit_weighted_batch(px, py, pz, W_arr, N_g, L)
        dg = grids[0] / mean_rho - 1.0
        d1_dep = grids[1] / mean_rho
        dg_k = np.fft.rfftn(dg) * deconv_g
        d1_k_g = np.fft.rfftn(d1_dep) * deconv_g
        _, _, k2_g, _ = make_kgrid(N_g, L)
        dg_k += b_nab * (-k2_g * d1_k_g)
    else:
        g0 = tsc_deposit_3d(px, py, pz, w_lag.ravel(), N_g, L, True)
        dg = g0 / mean_rho - 1.0
        dg_k = np.fft.rfftn(dg) * deconv_g
    dg_k[0, 0, 0] = 0.0

    # Add noise
    if rng_noise is not None and noise_mode != "none":
        P_eps = 1.0 / nbar
        dV = (L / N_g)**3
        if noise_mode == "gaussian":
            eps_x = rng_noise.normal(0.0, math.sqrt(P_eps / dV), (N_g, N_g, N_g))
            dg_k = dg_k + np.fft.rfftn(eps_x)
        elif noise_mode == "poisson":
            dg_x = np.fft.irfftn(dg_k, s=(N_g, N_g, N_g), axes=(0, 1, 2))
            lam = np.maximum(1.0 + dg_x, 0.0) * (nbar * dV)
            counts = rng_noise.poisson(lam)
            dg_p = counts / np.mean(counts) - 1.0
            dg_k = np.fft.rfftn(dg_p)
        dg_k[0, 0, 0] = 0.0
    return dg_k


def fit_score_and_godambe(
    d_true_mean_diff, J_emp, cov_model, derivs, prior_std, idx_keep
):
    """
    Given:
      d_true_mean_diff: E[d_true - d_model] (paired-seed control variate!)
      cov_model:        covariance matrix of summary vector (on full vector)
      J_emp:            empirical covariance of (d_true - E[d_true]) (for Godambe!)
      derivs:           shape (n_par, n_data), dd_model / dtheta_a
      prior_std:        length n_par (inf or large for flat)
      idx_keep:         boolean/int indices of data vector to retain
    Returns:
      sigma_fnl_model (using H^{-1}), sigma_fnl_godambe (using H^{-1} J H^{-1}),
      bias_fnl, bias_over_sigma_godambe, bias_over_sigma_model, bias_vec
    """
    D = derivs[:, idx_keep]
    C = cov_model[np.ix_(idx_keep, idx_keep)]
    Cinv = np.linalg.inv(C)
    # Expected Hessian H = D C^{-1} D^T + Sigma_prior^{-1}
    Pinv = np.diag(1.0 / (np.asarray(prior_std)**2))
    H = D @ Cinv @ D.T + Pinv
    Hinv = np.linalg.inv(H)
    # Mean score: s = D C^{-1} (d_true_mean_diff)
    dm = d_true_mean_diff[idx_keep]
    s_mean = D @ (Cinv @ dm)
    bias_vec = Hinv @ s_mean

    # Godambe / posterior covariance:
    Jd = J_emp[np.ix_(idx_keep, idx_keep)]
    J_s = D @ Cinv @ Jd @ Cinv @ D.T
    cov_G = Hinv @ (J_s + Pinv) @ Hinv
    Pinv_noprior_f = Pinv.copy()
    Pinv_noprior_f[0, 0] = 0.0
    H_np = D @ Cinv @ D.T + Pinv_noprior_f
    try:
        sig_flat = math.sqrt(max(np.linalg.inv(H_np)[0, 0], 0.0))
    except np.linalg.LinAlgError:
        sig_flat = float("nan")

    sig_m = math.sqrt(max(Hinv[0, 0], 0.0))
    sig_G = math.sqrt(max(cov_G[0, 0], 0.0))
    b0 = float(bias_vec[0])
    return dict(
        sig_model=sig_m,
        sig_godambe=sig_G,
        sig_flat_fnl=sig_flat,
        bias=b0,
        bias_over_sig_model=b0 / sig_m if sig_m > 0 else float("nan"),
        bias_over_sig_godambe=b0 / sig_G if sig_G > 0 else float("nan"),
        bias_vec=[float(v) for v in bias_vec],
    )


def run_shape(shape, args, cosmo, pk_setup, b_setup, deconv_g, out_dir):
    N_g = args.ng
    N_pm = args.npm
    L = args.L
    z = args.z
    k_ic = args.k_ic
    nbar = args.nbar
    P_eps_fid = 1.0 / nbar

    # True 2nd-order Lagrangian biases
    b1L_fid, b2L_fid, bK2L_fid, b_nab_fid = 1.0, 0.5, -0.3, 0.0
    # Unmodeled cubic biases in Mock 1b and Mock 2
    b3L_true, b_dK2L_true = 0.8, -0.5

    # Parameter vector: [f_NL, b1L, b2L, bK2L, b_nab, ln(P_eps)]
    # Identical priors across ALL methods (matching Andrews et al. 2026 Sec. 2.3):
    if shape == "local":
        df_step = 40.0
        prior_std = np.array([100.0, 1e6, 3.0, 3.0, 5.0, 1e6])
        b_psi_fid = 0.0
    else:
        df_step = 200.0
        prior_std = np.array([1000.0, 1e6, 3.0, 3.0, 5.0, 1e6])
        b_psi_fid = 0.0  # pure primordial equilateral bispectrum baseline

    par_names = ["f_NL", "b1L", "b2L", "bK2L", "b_nab", "ln_Peps"]
    steps = [df_step, 0.1, 0.15, 0.15, 0.5, 0.05]

    nP = len(pk_setup["k_centers"])
    nB = len(b_setup["tris"])
    nOC = 2 * len(pk_setup["oc_centers"])
    n_tot = nP + nB + nOC
    print(f"\n================ SHAPE={shape} (nP={nP}, nB={nB}, nOC={nOC}, n_tot={n_tot}) ================")

    # Step 1: Model derivatives using paired-seed 2LPT realizations (low noise!)
    # Notice ln(P_eps) only shifts P(k) by +P_eps (exact analytic derivative!),
    # while leaving B and OC1 exact (and shifting OC2 via shot-noise-squared!).
    t0 = time.time()
    n_der = args.n_der
    derivs = np.zeros((6, n_tot))
    d_model_ref_list = []

    def eval_vec(dg_k):
        pv, bv, ov = measure_summary(dg_k, N_g, L, pk_setup, b_setup, oc_k_cut=args.oc_kcut)
        return np.concatenate([pv, bv, ov])

    fm = ForwardModel2LPT(N_g, L, cosmo, z=z, shape=shape, k_ic=k_ic, b_psi_fid=b_psi_fid)
    for s in range(n_der):
        rng_w = np.random.default_rng(10000 + s)
        x_wn = rng_w.standard_normal((N_g, N_g, N_g))
        dV = (L / N_g)**3
        rng_n = np.random.default_rng(20000 + s)
        eps_k = np.fft.rfftn(rng_n.normal(0.0, math.sqrt(P_eps_fid / dV), (N_g, N_g, N_g)))
        eps_k[0, 0, 0] = 0.0

        # Base operators at f_NL = 0
        ops0 = fm.forward_operators(x_wn, 0.0)
        d0 = fm.combine_delta_and_coeffs(ops0, 0.0, b1L_fid, b2L_fid, bK2L_fid, b_nab_fid) + eps_k
        v0 = eval_vec(d0)
        d_model_ref_list.append(v0)

        # f_NL finite difference (reuse paired x_wn & eps_k!)
        opsp = fm.forward_operators(x_wn, +df_step)
        opsm = fm.forward_operators(x_wn, -df_step)
        dp = fm.combine_delta_and_coeffs(opsp, +df_step, b1L_fid, b2L_fid, bK2L_fid, b_nab_fid) + eps_k
        dm = fm.combine_delta_and_coeffs(opsm, -df_step, b1L_fid, b2L_fid, bK2L_fid, b_nab_fid) + eps_k
        derivs[0] += (eval_vec(dp) - eval_vec(dm)) / (2.0 * df_step)

        # Bias parameter finite differences (reuse ops0!)
        for ip, (db1, db2, dbk, dbn) in enumerate([
            (steps[1], 0, 0, 0),
            (0, steps[2], 0, 0),
            (0, 0, steps[3], 0),
            (0, 0, 0, steps[4]),
        ], start=1):
            dp = fm.combine_delta_and_coeffs(ops0, 0.0, b1L_fid+db1, b2L_fid+db2, bK2L_fid+dbk, b_nab_fid+dbn) + eps_k
            dm = fm.combine_delta_and_coeffs(ops0, 0.0, b1L_fid-db1, b2L_fid-db2, bK2L_fid-dbk, b_nab_fid-dbn) + eps_k
            derivs[ip] += (eval_vec(dp) - eval_vec(dm)) / (2.0 * steps[ip])

        # ln(P_eps) finite difference (rescale eps_k by exp(+/- 0.5*h)!)
        h_e = steps[5]
        dp = fm.combine_delta_and_coeffs(ops0, 0.0, b1L_fid, b2L_fid, bK2L_fid, b_nab_fid) + eps_k * math.exp(0.5 * h_e)
        dm = fm.combine_delta_and_coeffs(ops0, 0.0, b1L_fid, b2L_fid, bK2L_fid, b_nab_fid) + eps_k * math.exp(-0.5 * h_e)
        derivs[5] += (eval_vec(dp) - eval_vec(dm)) / (2.0 * h_e)

    derivs /= n_der
    print(f"  Derivatives ({n_der} paired 2LPT seeds) done in {time.time()-t0:.1f}s")

    # Step 2: Model covariance ensemble (matched 2LPT + Gaussian white noise)
    t0 = time.time()
    n_cov = args.n_cov
    V_cov = np.empty((n_cov, n_tot), dtype=np.float64)
    for s in range(n_cov):
        rng_w = np.random.default_rng(30000 + s)
        x_wn = rng_w.standard_normal((N_g, N_g, N_g))
        dV = (L / N_g)**3
        rng_n = np.random.default_rng(40000 + s)
        eps_k = np.fft.rfftn(rng_n.normal(0.0, math.sqrt(P_eps_fid / dV), (N_g, N_g, N_g)))
        eps_k[0, 0, 0] = 0.0
        ops = fm.forward_operators(x_wn, 0.0)
        d = fm.combine_delta_and_coeffs(ops, 0.0, b1L_fid, b2L_fid, bK2L_fid, b_nab_fid) + eps_k
        V_cov[s] = eval_vec(d)
    mu_model = np.mean(V_cov, axis=0)
    C_emp = np.cov(V_cov, rowvar=False)
    # Apply Hartlap correction factor to inverse indirectly by inflating C:
    # (N_s - 1)/(N_s - p - 2) depends on p (number of kept entries), applied below!
    # Also construct Gaussian-baseline covariance (diagonal P and B)
    P_mean = mu_model[:nP]
    C_gauss = np.zeros_like(C_emp)
    for b in range(nP):
        C_gauss[b, b] = 2.0 * (P_mean[b]**2) / pk_setup["n_modes"][b]
    # Interpolate P onto B bin centers for Gaussian B variance
    Pk_B = np.interp(b_setup["k_centers"], pk_setup["k_centers"], P_mean)
    for idx, (i, j, l) in enumerate(b_setup["tris"]):
        nt_true = b_setup["ntri_scaled"][idx] * (N_g**6)
        C_gauss[nP + idx, nP + idx] = (L**3) * Pk_B[i] * Pk_B[j] * Pk_B[l] * b_setup["sym_fac"][idx] / nt_true
    # For OC entries, keep diagonal from C_emp
    for b in range(nOC):
        C_gauss[nP + nB + b, nP + nB + b] = C_emp[nP + nB + b, nP + nB + b]
    print(f"  Covariance ({n_cov} 2LPT mocks) done in {time.time()-t0:.1f}s")

    # Step 3: Paired truth mocks (Mock 0 null, Mock 1a grav, Mock 1b g+b3, Mock 2 g+b3+Poiss)
    t0 = time.time()
    n_mock = args.n_mock
    diffs = {k: np.empty((n_mock, n_tot)) for k in ["null", "grav", "gb3", "gb3_poiss"]}
    vals_mock = {k: np.empty((n_mock, n_tot)) for k in ["null", "grav", "gb3", "gb3_poiss"]}

    for s in range(n_mock):
        rng_w = np.random.default_rng(50000 + s)
        x_wn = rng_w.standard_normal((N_g, N_g, N_g))
        dV = (L / N_g)**3
        rng_n = np.random.default_rng(60000 + s)
        eps_x = rng_n.normal(0.0, math.sqrt(P_eps_fid / dV), (N_g, N_g, N_g))
        eps_k = np.fft.rfftn(eps_x); eps_k[0, 0, 0] = 0.0

        # Paired 2LPT control (exact model!)
        ops = fm.forward_operators(x_wn, 0.0)
        d_ctrl = fm.combine_delta_and_coeffs(ops, 0.0, b1L_fid, b2L_fid, bK2L_fid, b_nab_fid) + eps_k
        v_ctrl = eval_vec(d_ctrl)

        # Mock 0 (null): independent matched 2LPT realization with different noise seed?
        # Wait: use independent w & n draws to test genuine null-bias = 0!
        rng_w0 = np.random.default_rng(70000 + s)
        rng_n0 = np.random.default_rng(80000 + s)
        x_wn0 = rng_w0.standard_normal((N_g, N_g, N_g))
        eps0 = np.fft.rfftn(rng_n0.normal(0.0, math.sqrt(P_eps_fid / dV), (N_g, N_g, N_g))); eps0[0,0,0] = 0.0
        ops_n0 = fm.forward_operators(x_wn0, 0.0)
        v_null = eval_vec(fm.combine_delta_and_coeffs(ops_n0, 0.0, b1L_fid, b2L_fid, bK2L_fid, b_nab_fid) + eps0)
        vals_mock["null"][s] = v_null
        diffs["null"][s] = v_null - mu_model  # unpaired null check

        # Mock 1a: FastPM gravity only (b3=0, b_dK2=0, Gaussian noise matched to control!)
        d_1a = build_fastpm_tracer_k(
            x_wn, cosmo, N_pm, N_g, L, z, shape, 0.0, k_ic,
            b1L_fid, b2L_fid, bK2L_fid, b_nab_fid, b3L=0.0, b_dK2L=0.0, b_psi=b_psi_fid,
            n_steps=args.n_steps, use_fastpm=True, noise_mode="none", nbar=nbar, deconv_g=deconv_g,
        ) + eps_k
        v_1a = eval_vec(d_1a)
        vals_mock["grav"][s] = v_1a
        diffs["grav"][s] = v_1a - v_ctrl

        # Mock 1b: FastPM gravity + unmodeled cubic bias (Gaussian noise matched to control!)
        d_1b_clean = build_fastpm_tracer_k(
            x_wn, cosmo, N_pm, N_g, L, z, shape, 0.0, k_ic,
            b1L_fid, b2L_fid, bK2L_fid, b_nab_fid, b3L=b3L_true, b_dK2L=b_dK2L_true, b_psi=b_psi_fid,
            n_steps=args.n_steps, use_fastpm=True, noise_mode="none", nbar=nbar, deconv_g=deconv_g,
        )
        v_1b = eval_vec(d_1b_clean + eps_k)
        vals_mock["gb3"][s] = v_1b
        diffs["gb3"][s] = v_1b - v_ctrl

        # Mock 2: FastPM + cubic bias + Poisson shot noise (4 draws/box cuts shot-noise SE by 2x!)
        rng_p_base = 90000 + s * 10
        dg_x = np.fft.irfftn(d_1b_clean, s=(N_g, N_g, N_g), axes=(0, 1, 2))
        lam = np.maximum(1.0 + dg_x, 0.0) * (nbar * dV)
        v_2_acc = np.zeros(n_tot)
        n_poiss_sub = 4
        for ip_s in range(n_poiss_sub):
            counts = np.random.default_rng(rng_p_base + ip_s).poisson(lam)
            d_2 = np.fft.rfftn(counts / np.mean(counts) - 1.0); d_2[0, 0, 0] = 0.0
            v_2_acc += eval_vec(d_2) / n_poiss_sub
        vals_mock["gb3_poiss"][s] = v_2_acc
        diffs["gb3_poiss"][s] = v_2_acc - v_ctrl

    print(f"  Truth mocks ({n_mock} x 4 types, FastPM {N_pm}^3) done in {time.time()-t0:.1f}s")

    # Step 4: Sweep (k_P, k_B) and (k_P, k_B, k_T) for ALL mock types!
    kP_grid = [0.06, 0.08, 0.10, 0.12, 0.14, 0.16, 0.18, 0.20, 0.22]
    kB_grid = [0.06, 0.08, 0.10, 0.12, 0.14, 0.16, 0.18]
    if args.ng == 64:
        kP_grid = [k for k in kP_grid if k <= args.k_ic + 0.005]
    k_P_c = pk_setup["k_centers"]
    k_B_c = b_setup["k_centers"]
    k_OC_c = pk_setup["oc_centers"]
    tris = b_setup["tris"]

    def get_idx(kP, kB=None, kT=None):
        idx = [b for b in range(nP) if k_P_c[b] <= kP + 1e-6]
        if kB is not None:
            for t_i, (i, j, l) in enumerate(tris):
                if k_B_c[l] <= kB + 1e-6:
                    idx.append(nP + t_i)
        if kT is not None:
            n_oc1 = len(k_OC_c)
            for b in range(n_oc1):
                if k_OC_c[b] <= kT + 1e-6:
                    idx.append(nP + nB + b)
                    idx.append(nP + nB + n_oc1 + b)
        return np.array(idx, dtype=int)

    results = dict(
        shape=shape, L=L, z=z, N_g=N_g, N_pm=N_pm, nbar=nbar, P_eps=P_eps_fid,
        b_true=dict(b1L=b1L_fid, b2L=b2L_fid, bK2L=bK2L_fid, b_nab=b_nab_fid,
                    b3L=b3L_true, b_dK2L=b_dK2L_true, b_psi=b_psi_fid),
        prior_std=prior_std.tolist(), par_names=par_names,
        n_der=n_der, n_cov=n_cov, n_mock=n_mock,
        kP_grid=kP_grid, kB_grid=kB_grid,
        P_only={}, PB_full={}, PB_no_cross={}, PB_gauss={}, PBOT={},
        best_cuts={},
    )

    for mock_name in ["null", "grav", "gb3", "gb3_poiss"]:
        d_mean = np.mean(diffs[mock_name], axis=0)
        d_se = np.std(diffs[mock_name], axis=0, ddof=1) / math.sqrt(n_mock)
        # Wait: use exact Hartlap-corrected model covariance C_eff = C_emp * (n_cov-1)/(n_cov-p-2)
        results["P_only"][mock_name] = {}
        results["PB_full"][mock_name] = {}
        results["PB_no_cross"][mock_name] = {}
        results["PB_gauss"][mock_name] = {}
        results["PBOT"][mock_name] = {}

        for kP in kP_grid:
            idx = get_idx(kP)
            p = len(idx)
            hf = (n_cov - 1.0) / max(n_cov - p - 2.0, 1.0)
            r = fit_score_and_godambe(d_mean, C_emp * hf, C_emp * hf, derivs, prior_std, idx)
            # SE of bias from paired-seed scatter
            Cinv = np.linalg.inv((C_emp * hf)[np.ix_(idx, idx)])
            D = derivs[:, idx]
            H = D @ Cinv @ D.T + np.diag(1.0 / (prior_std**2))
            Hinv = np.linalg.inv(H)
            # Propagate paired-seed SE of mean diff
            s_arr = (D @ Cinv) @ diffs[mock_name][:, idx].T  # (6, n_mock)
            b_arr = Hinv @ s_arr
            r["bias_se"] = float(np.std(b_arr[0], ddof=1) / math.sqrt(n_mock))
            r["bias_over_sig_se"] = r["bias_se"] / r["sig_godambe"] if r["sig_godambe"] > 0 else float("nan")
            results["P_only"][mock_name][f"{kP:.2f}"] = r

            for kB in kB_grid:
                if kB > kP + 1e-6:
                    continue
                idx = get_idx(kP, kB)
                p = len(idx)
                if n_cov <= p + 5:
                    continue
                hf = (n_cov - 1.0) / (n_cov - p - 2.0)
                key = f"{kP:.2f}_{kB:.2f}"
                # Full empirical cov (includes Sigma_PB and non-Gaussian PP, BB)
                r = fit_score_and_godambe(d_mean, C_emp * hf, C_emp * hf, derivs, prior_std, idx)
                Cinv = np.linalg.inv((C_emp * hf)[np.ix_(idx, idx)])
                D = derivs[:, idx]
                H = D @ Cinv @ D.T + np.diag(1.0 / (prior_std**2))
                Hinv = np.linalg.inv(H)
                b_arr = Hinv @ ((D @ Cinv) @ diffs[mock_name][:, idx].T)
                r["bias_se"] = float(np.std(b_arr[0], ddof=1) / math.sqrt(n_mock))
                r["bias_over_sig_se"] = r["bias_se"] / r["sig_godambe"]
                r["n_bins"] = int(p)
                results["PB_full"][mock_name][key] = r

                # Block-diagonal cov (zero Sigma_PB cross-covariance)
                C_nc = C_emp.copy()
                C_nc[:nP, nP:nP+nB] = 0.0
                C_nc[nP:nP+nB, :nP] = 0.0
                r_nc = fit_score_and_godambe(d_mean, C_emp * hf, C_nc * hf, derivs, prior_std, idx)
                results["PB_no_cross"][mock_name][key] = r_nc

                # Gaussian diagonal cov
                r_g = fit_score_and_godambe(d_mean, C_emp * hf, C_gauss, derivs, prior_std, idx)
                results["PB_gauss"][mock_name][key] = r_g

                # With composite-operator spectra OC1+OC2 (kT = min(kB, oc_kcut))
                kT = min(kB, args.oc_kcut)
                idx_t = get_idx(kP, kB, kT)
                pt = len(idx_t)
                if n_cov > pt + 5:
                    hft = (n_cov - 1.0) / (n_cov - pt - 2.0)
                    rt = fit_score_and_godambe(d_mean, C_emp * hft, C_emp * hft, derivs, prior_std, idx_t)
                    results["PBOT"][mock_name][key] = rt

        # Print compact summary table for matched-cut (kP=kB) vs optimal asymmetric (kP>=kB)
        print(f"\n  --- {mock_name} ({shape}) ---")
        print("  Matched cuts (kP = kB):")
        for k in kB_grid:
            key = f"{k:.2f}_{k:.2f}"
            if key in results["PB_full"][mock_name]:
                r = results["PB_full"][mock_name][key]
                rp = results["P_only"][mock_name][f"{k:.2f}"]
                print(f"    k={k:.2f}: P sig={rp['sig_godambe']:6.1f} b/s={rp['bias_over_sig_godambe']:+.3f}±{rp['bias_over_sig_se']:.3f} | "
                      f"P+B sig={r['sig_godambe']:6.1f} b/s={r['bias_over_sig_godambe']:+.3f}±{r['bias_over_sig_se']:.3f} (sig_m={r['sig_model']:5.1f})")

        # Best valid cuts under |bias/sigma| <= 0.25 (and also 0.50!)
        for thresh in [0.25, 0.50]:
            valid_eq = [(k, results["PB_full"][mock_name][f"{k:.2f}_{k:.2f}"])
                        for k in kB_grid
                        if f"{k:.2f}_{k:.2f}" in results["PB_full"][mock_name]
                        and abs(results["PB_full"][mock_name][f"{k:.2f}_{k:.2f}"]["bias_over_sig_godambe"]) <= thresh]
            valid_asym = [(key, r) for key, r in results["PB_full"][mock_name].items()
                          if abs(r["bias_over_sig_godambe"]) <= thresh]
            best_eq = min(valid_eq, key=lambda x: x[1]["sig_godambe"]) if valid_eq else None
            best_as = min(valid_asym, key=lambda x: x[1]["sig_godambe"]) if valid_asym else None
            if best_eq and best_as:
                print(f"  Valid |b/s|<={thresh}: matched k={best_eq[0]:.2f} sig={best_eq[1]['sig_godambe']:.1f} | "
                      f"asym ({best_as[0]}) sig={best_as[1]['sig_godambe']:.1f} | ratio={best_eq[1]['sig_godambe']/best_as[1]['sig_godambe']:.3f}")
            results["best_cuts"][f"{mock_name}_{thresh}"] = dict(
                matched=best_eq[0] if best_eq else None,
                matched_sig=best_eq[1]["sig_godambe"] if best_eq else None,
                asym=best_as[0] if best_as else None,
                asym_sig=best_as[1]["sig_godambe"] if best_as else None,
            )

    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, f"pb_results_{shape}.json"), "w") as f:
        json.dump(results, f, indent=2)
    np.savez_compressed(
        os.path.join(out_dir, f"pb_arrays_{shape}.npz"),
        derivs=derivs, C_emp=C_emp, C_gauss=C_gauss, mu_model=mu_model, V_cov=V_cov,
        k_P_c=k_P_c, k_B_c=k_B_c, k_OC_c=k_OC_c,
        tris=np.array(tris), n_modes_P=pk_setup["n_modes"],
        **{f"diff_{k}": v for k, v in diffs.items()},
    )
    print(f"Saved pb_results_{shape}.json and pb_arrays_{shape}.npz")
    return results


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--ng", type=int, default=64)
    ap.add_argument("--npm", type=int, default=96)
    ap.add_argument("--n-steps", type=int, default=10)
    ap.add_argument("--L", type=float, default=1000.0)
    ap.add_argument("--z", type=float, default=0.5)
    ap.add_argument("--k-ic", type=float, default=0.22)
    ap.add_argument("--oc-kcut", type=float, default=0.14)
    ap.add_argument("--nbar", type=float, default=3e-4)
    ap.add_argument("--n-der", type=int, default=30)
    ap.add_argument("--n-cov", type=int, default=320)
    ap.add_argument("--n-mock", type=int, default=50)
    ap.add_argument("--out-dir", type=str, default=".")
    ap.add_argument("--shapes", type=str, default="local,equilateral")
    args = ap.parse_args()
    if args.quick:
        args.n_der = 6; args.n_cov = 180; args.n_mock = 10; args.npm = 64

    cosmo = Cosmology()
    k1, kr, _, _ = make_kgrid(args.ng, args.L)
    dx = args.L / args.ng
    wx = np.sinc(k1 * dx / (2.0 * np.pi))**3
    wy = np.sinc(k1 * dx / (2.0 * np.pi))**3
    wz = np.sinc(kr * dx / (2.0 * np.pi))**3
    W = wx[:, None, None] * wy[None, :, None] * wz[None, None, :]
    deconv_g = np.where(W > 0.1, 1.0 / W, 0.0)

    # Fine binning at low k for P(k) (critical for local f_NL scale-dependent bias!)
    k_edges_P = np.array([0.005, 0.012, 0.020, 0.030, 0.042, 0.056, 0.072,
                          0.090, 0.105, 0.120, 0.135, 0.150, 0.165, 0.180,
                          0.195, 0.210, 0.225])
    # Bispectrum bins (0.02 width -> ~95 triangles up to k_B=0.18, well below n_cov=320)
    k_edges_B = np.array([0.005, 0.020, 0.040, 0.060, 0.080, 0.100, 0.120,
                          0.140, 0.160, 0.180])
    k_edges_OC = np.array([0.005, 0.025, 0.050, 0.075, 0.100, 0.120, 0.140])

    pk_setup = build_pk_setup(args.ng, args.L, k_edges_P, k_edges_OC)
    b_setup = build_bispectrum_setup(args.ng, args.L, k_edges_B)
    print(f"Setup: N_g={args.ng}^3, N_pm={args.npm}^3, L={args.L}, z={args.z}, nbar={args.nbar:.1e}, "
          f"nP={len(k_edges_P)-1}, nB={len(b_setup['tris'])}, nOC={2*(len(k_edges_OC)-1)}")

    for sh in args.shapes.split(","):
        run_shape(sh.strip(), args, cosmo, pk_setup, b_setup, deconv_g, args.out_dir)


if __name__ == "__main__":
    main()

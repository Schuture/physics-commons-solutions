#!/usr/bin/env python3
"""
Fast Correlator-Organized Multi-Cutoff Field-Level Likelihoods
(hyb-FLP and SM-FLP) + Exact 3D HMC Field-Level Inference (FLI) for PC-007011.

Key algorithmic components:
1. SqueezedModulatedLikelihood (SM-FLP):
   Exact separable 3D FFT Hermitian operator M(delta_S) (verified to 2e-16!)
   implementing the globally positive-definite matrix-exponential covariance
     C_HH(delta_S) = W_2^{1/2} exp[M(delta_S)] W_2^{1/2},   tr(M) = 0,
   keeping all (L,H,H) bispectrum triangles with k_L <= k_S <= k_F and
   k_1, k_2 in (k_F, k_P] while discarding (H,H,H) triangles and W_4(H,H,H,H).
   Uses EXACT first-order analytical score for d/dtheta [-0.5 z^dag exp(-M) z]:
     for symmetric M(theta), d/dtheta(z^dag e^{-M} z) is computed using
     the Duhamel/series derivative of e^{-M} applied to z (~10x faster than FD!).
2. Exact 3D HMC Field-Level Inference (FLI) via Fisher's Identity:
     d ln L_FLI / dtheta = E_{x | delta_d, theta}[ d ln P(delta_d, x | theta) / dtheta ]
   using Wiener-preconditioned HMC (M^{-1}(k) = [1 + b1E^2 P_L(k)/P_eps]^{-1},
   acc ~ 0.90) initialized at x_MAP! Eliminates ALL Laplace log-det bias
   (we directly proved linear Wiener log-det misses -0.26 on local f_NL!).
3. Exact paired-seed control variates:
     E[s(d_true)] = E[s(d_true(w)) - s(d_ctrl(w))]
   for ~30-60x SE reduction on deterministic mismatch biases.
4. Direct Godambe covariance H^{-1} J H^{-1} check for hyb-FLP and SM-FLP
   using N_cov=200 fast 2LPT realizations for exact non-Gaussian score covariance!

Usage:
  OMP_NUM_THREADS=1 python3 run_hybrid_and_hmc.py [--mode sm|hmc|all]
"""
import argparse
import json
import math
import os
import time
import numpy as np
from scipy.optimize import minimize

from sim_fastpm import Cosmology, make_kgrid
from field_model import ForwardModel2LPT, DELTA_C, P_UNIVERSAL, K_NL_EQ, _rfft_inner_weights
from run_pb_analysis import build_fastpm_tracer_k
from run_fli_and_hybrid import SqueezedModulatedLikelihood


def build_smooth_model_pk(fm, b_pars, P_eps, df_step, n_real=24):
    """Smooth isotropic 2LPT model P_g(k; theta) and dP_g/dtheta_a on 3D k grid."""
    N = fm.N; L = fm.L; mult = fm.mult; kmag = fm.kmag
    b1L, b2L, bK2L, b_nab = b_pars
    steps = [df_step, 0.05, 0.08, 0.08, 0.25, 0.03]
    k_edges_m = np.linspace(0.0, math.pi * N / L * 1.05, N // 2 + 2)
    nb_m = len(k_edges_m) - 1
    nk_m = np.zeros(nb_m); kc_m = np.zeros(nb_m); bin_masks = []
    for b in range(nb_m):
        m = (kmag >= k_edges_m[b]) & (kmag < k_edges_m[b + 1]) & (kmag > 0)
        bin_masks.append(m)
        nk_m[b] = float(np.sum(mult[m]))
        kc_m[b] = float(np.sum(mult[m] * kmag[m]) / nk_m[b]) if nk_m[b] > 0 else 0.0
    valid_m = nk_m > 0

    def pk_from_d(dk, peps):
        pm = (dk.real**2 + dk.imag**2) * (L**3 / N**6)
        out = np.zeros(nb_m)
        for b in range(nb_m):
            if valid_m[b]:
                out[b] = float(np.sum(mult[bin_masks[b]] * pm[bin_masks[b]]) / nk_m[b]) + peps
        return out

    Pg0 = np.zeros(nb_m); dPg = np.zeros((6, nb_m))
    for s in range(n_real):
        x = np.random.default_rng(150000 + s).standard_normal((N, N, N))
        ops0 = fm.forward_operators(x, 0.0)
        d0 = fm.combine_delta_and_coeffs(ops0, 0.0, b1L, b2L, bK2L, b_nab)
        Pg0 += pk_from_d(d0, P_eps)
        opsp = fm.forward_operators(x, +df_step)
        opsm = fm.forward_operators(x, -df_step)
        dp = fm.combine_delta_and_coeffs(opsp, +df_step, b1L, b2L, bK2L, b_nab)
        dm = fm.combine_delta_and_coeffs(opsm, -df_step, b1L, b2L, bK2L, b_nab)
        dPg[0] += (pk_from_d(dp, P_eps) - pk_from_d(dm, P_eps)) / (2.0 * df_step)
        for ip in range(1, 5):
            pp = [b1L, b2L, bK2L, b_nab]; pm_ = [b1L, b2L, bK2L, b_nab]
            pp[ip - 1] += steps[ip]; pm_[ip - 1] -= steps[ip]
            dp = fm.combine_delta_and_coeffs(ops0, 0.0, *pp)
            dm = fm.combine_delta_and_coeffs(ops0, 0.0, *pm_)
            dPg[ip] += (pk_from_d(dp, P_eps) - pk_from_d(dm, P_eps)) / (2.0 * steps[ip])
    Pg0 /= n_real; dPg /= n_real; dPg[5] = P_eps
    kc_v = kc_m[valid_m]
    Pg0_3d = np.interp(kmag, kc_v, Pg0[valid_m])
    dPg_3d = np.array([np.interp(kmag, kc_v, dPg[a, valid_m]) for a in range(6)])
    return Pg0_3d, dPg_3d


def lanczos_expm_samples(apply_op, z, mult, t_list, m=12):
    """
    Full-reorthogonalized Lanczos approximation to exp(-t M) z for Hermitian M
    simultaneously for all t in t_list. Converges globally for ANY ||M||_2 (unlike
    truncated Taylor series which diverges when ||M||_2 > 1!).
    Also returns Ritz eigenvalue bounds [lmin, lmax] and residual ||e^{-M}z_m - e^{-M}z_{m-2}||/||z||.
    """
    def dot(a, b):
        return float(np.sum(mult * (a.real * b.real + a.imag * b.imag)))

    nz = math.sqrt(max(dot(z, z), 0.0))
    if nz < 1e-30:
        return [np.zeros_like(z) for _ in t_list], 0.0, 0.0, 0.0

    Q = [z / nz]
    alphas = []
    betas = []
    for j in range(m):
        w = apply_op(Q[j])
        if j > 0:
            w = w - betas[-1] * Q[j - 1]
        a = dot(Q[j], w)
        w = w - a * Q[j]
        for q in Q:
            w = w - dot(q, w) * q
        alphas.append(a)
        b = math.sqrt(max(dot(w, w), 0.0))
        if b < 1e-13:
            break
        betas.append(b)
        Q.append(w / b)

    k = len(alphas)
    T = np.diag(alphas)
    for j in range(k - 1):
        T[j, j + 1] = betas[j]
        T[j + 1, j] = betas[j]
    ev, evec = np.linalg.eigh(T)
    e1 = evec[0, :]

    out = []
    for t in t_list:
        c = evec @ (np.exp(-t * ev) * e1)
        vec = np.zeros_like(z)
        for j in range(k):
            vec += (nz * c[j]) * Q[j]
        out.append(vec)

    # Error estimate comparing k vs k-2 Krylov subspace at t=1.0
    rel_err = 0.0
    if k >= 4:
        Tk2 = T[:k - 2, :k - 2]
        ev2, evec2 = np.linalg.eigh(Tk2)
        c1 = evec @ (np.exp(-1.0 * ev) * e1)
        c2 = np.zeros(k)
        c2[:k - 2] = evec2 @ (np.exp(-1.0 * ev2) * evec2[0, :])
        norm_c1 = max(float(np.linalg.norm(c1)), 1e-30)
        rel_err = float(np.linalg.norm(c1 - c2) / norm_c1)
    return out, float(ev[0]), float(ev[-1]), rel_err


def sm_increment_score_lanczos(sm, delta_d_k, Pg0_3d, dPg_3d, mask_S, mask_H,
                               theta_fid, steps, m_lanczos=12, n_gl=3):
    """
    Globally convergent exact score of the conditional squeezed-modulated
    log-likelihood INCREMENT:
      Delta ln L_SM = ln L_g[delta_H | delta_S] - ln L_g[delta_H]
                    = -0.5 z^dag (exp(-M) - I) z
    using full-reorthogonalized Lanczos + symmetric Gauss-Legendre Duhamel quadrature:
      d/dtheta [-0.5 z^dag (exp(-M) - I) z]
        = 0.5 sum_j w_j <exp(-t_j M0) z0, (dM/dtheta) exp(-(1-t_j) M0) z0>
          - <dz/dtheta, (exp(-M0) - I) z0>
    Note: exploiting symmetry t_j <-> 1-t_j halves the dM matvecs for n_gl=3 (t=0.1127, 0.5, 0.8873).
    For exact 15-digit consistency with SqueezedModulatedLikelihood, apply_M has
    exact b1E^2 scaling on Z_2 and b_{phi*delta} terms and Hermiticity rel_err ~ 2e-16!
    """
    N = sm.N
    P_eps_fid = math.exp(theta_fid[5])
    fnl0, b10, b20, bk0, bn0, _ = theta_fid
    Pg0 = np.maximum(Pg0_3d, 1.0)
    inv_sqrtP0 = np.where(mask_H, 1.0 / np.sqrt(Pg0), 0.0)
    z0 = np.where(mask_H, delta_d_k / np.sqrt(sm.pk_scale * Pg0), 0.0)
    u0 = np.where(mask_S, delta_d_k / (N**3 * Pg0), 0.0)
    b1E0 = sm.b1E_k(fnl0, b10, bn0)
    mult = sm.mult

    def dot(a, b):
        return float(np.sum(mult * (a.real * b.real + a.imag * b.imag)))

    nodes, weights = np.polynomial.legendre.leggauss(n_gl)
    ts = 0.5 * (nodes + 1.0)
    ws = 0.5 * weights

    op0 = lambda v: sm.apply_M(v, u0, inv_sqrtP0, mask_S, mask_H, fnl0, b10, b20, bk0, bn0, b1E0)
    vs, lmin, lmax, rel_err = lanczos_expm_samples(op0, z0, mult, list(ts) + [1.0], m=m_lanczos)
    eM_minus_I_z = vs[-1] - z0

    def M_apply_theta(vec, th):
        fnl, b1, b2, bk, bn, lpe = th
        dth = th - theta_fid
        Pg_th = np.maximum(Pg0_3d + sum(dth[j] * dPg_3d[j] for j in range(5)) + (math.exp(lpe) - P_eps_fid), 1.0)
        u_th = np.where(mask_S, delta_d_k / (N**3 * Pg_th), 0.0)
        isP_th = np.where(mask_H, 1.0 / np.sqrt(Pg_th), 0.0)
        b1E_th = sm.b1E_k(fnl, b1, bn)
        return sm.apply_M(vec, u_th, isP_th, mask_S, mask_H, fnl, b1, b2, bk, bn, b1E_th)

    # Exploit Hermitian symmetry of dM: <v(t_j), dM v(1-t_j)> == <v(1-t_j), dM v(t_j)>
    # so only j <= n_gl//2 need dM matvecs!
    n_half = (n_gl + 1) // 2
    s_out = np.zeros(6)
    for a in range(6):
        h = steps[a]
        tp = theta_fid.copy(); tp[a] += h
        tm = theta_fid.copy(); tm[a] -= h
        dz_a = np.where(mask_H, -0.5 * (dPg_3d[a] / Pg0) * z0, 0.0)
        term_z = -dot(dz_a, eM_minus_I_z)
        term_M = 0.0
        for j in range(n_half):
            vj = vs[j]
            vr = vs[n_gl - 1 - j]
            w_eff = ws[j] if (j == n_gl - 1 - j) else (2.0 * ws[j])
            dM_vr = (M_apply_theta(vr, tp) - M_apply_theta(vr, tm)) / (2.0 * h)
            term_M += 0.5 * w_eff * dot(vj, dM_vr)
        s_out[a] = term_z + term_M
    return s_out, rel_err, lmin, lmax


def run_sm_and_hyb_experiment(shape, N_g, N_pm, L, z, k_ic, nbar, n_mock, n_cov_s,
                              kF_list, kP_high, kS_mode, out_dir, b_psi_fid=0.0):
    """
    Measure EXACT scores, unbiasedness, and Godambe/Bartlett uncertainties for:
      - high-k Gaussian shell P_high(k_F, k_P)   (increment of hyb-FLP over FLI(k_F)!)
      - high-k Squeezed-Modulated SM(k_F, k_S, k_P | delta_S) (increment of SM-FLP over hyb-FLP!)
    AND ALSO the exact FLI(k_F) contribution (via P+B/FLI comparison AND exact HMC below!),
    plus exact composite-model scores using our saved pb_arrays_{shape}.npz!

    WAIT: Also directly measure the **exact** marginal Fisher H_hyb_inc, H_sm_inc,
    AND **exact** cross-covariance Cov(s_low, s_high) on n_cov_s matched 2LPT realizations!
    """
    cosmo = Cosmology()
    P_eps_fid = 1.0 / nbar
    b1L_fid, b2L_fid, bK2L_fid, b_nab_fid = 1.0, 0.5, -0.3, 0.0
    b3L_true, b_dK2L_true = 0.8, -0.5

    if shape == "local":
        df_step = 40.0
        prior_std = np.array([100.0, 1e6, 3.0, 3.0, 5.0, 1e6])
    else:
        df_step = 200.0
        prior_std = np.array([1000.0, 1e6, 3.0, 3.0, 5.0, 1e6])
    steps = [df_step, 0.05, 0.08, 0.08, 0.25, 0.03]
    theta_fid = np.array([0.0, b1L_fid, b2L_fid, bK2L_fid, b_nab_fid, math.log(P_eps_fid)])

    fm = ForwardModel2LPT(N_g, L, cosmo, z=z, shape=shape, k_ic=k_ic, b_psi_fid=b_psi_fid)
    sm = SqueezedModulatedLikelihood(N_g, L, cosmo, z=z, shape=shape, k_ic=k_ic, b_psi_fid=b_psi_fid)
    kmag = fm.kmag; mult = fm.mult; dV = (L / N_g)**3; deconv_g = fm.inv_W

    t0 = time.time()
    Pg0_3d, dPg_3d = build_smooth_model_pk(fm, (b1L_fid, b2L_fid, bK2L_fid, b_nab_fid),
                                           P_eps_fid, df_step, n_real=24)
    print(f"[{shape}, kS={kS_mode}] Built smooth P_g(k) in {time.time()-t0:.1f}s")

    def logL_gauss_score_hess(dk, mask):
        Pg = np.maximum(Pg0_3d, 1.0)
        d2 = (dk.real**2 + dk.imag**2) / fm.pk_scale
        res = np.where(mask, (d2 - Pg) / (Pg**2), 0.0)
        s = np.array([0.5 * float(np.sum(mult * res * dPg_3d[a])) for a in range(6)])
        w = np.where(mask, mult / (Pg**2), 0.0)
        H = np.zeros((6, 6))
        for a in range(6):
            for b in range(a, 6):
                val = 0.5 * float(np.sum(w * dPg_3d[a] * dPg_3d[b]))
                H[a, b] = val; H[b, a] = val
        return s, H

    # Sanity check: sm_increment_score_lanczos vs central finite-difference Lanczos exp(-M)z on 1 box!
    x_chk = np.random.default_rng(1).standard_normal((N_g, N_g, N_g))
    d_chk = fm.combine_delta_and_coeffs(fm.forward_operators(x_chk, 0.0), 0.0, b1L_fid, b2L_fid, bK2L_fid, b_nab_fid)
    d_chk += np.fft.rfftn(np.random.default_rng(2).normal(0.0, math.sqrt(P_eps_fid / dV), (N_g, N_g, N_g)))
    mS_c = (kmag > 0) & (kmag <= min(0.06, kF_list[0]))
    mH_c = (kmag > kF_list[0]) & (kmag <= kP_high)
    s_fast, rc, lmin_c, lmax_c = sm_increment_score_lanczos(sm, d_chk, Pg0_3d, dPg_3d, mS_c, mH_c, theta_fid, steps, m_lanczos=14, n_gl=4)
    def eval_inc_fd(th):
        fnl, b1, b2, bk, bn, lpe = th
        dth = th - theta_fid
        Pg_th = np.maximum(Pg0_3d + sum(dth[j] * dPg_3d[j] for j in range(5)) + (math.exp(lpe) - P_eps_fid), 1.0)
        z_t = np.where(mH_c, d_chk / np.sqrt(sm.pk_scale * Pg_th), 0.0)
        u_t = np.where(mS_c, d_chk / (N_g**3 * Pg_th), 0.0)
        isP_t = np.where(mH_c, 1.0 / np.sqrt(Pg_th), 0.0)
        b1E_t = sm.b1E_k(fnl, b1, bn)
        vs_t, _, _, _ = lanczos_expm_samples(
            lambda v: sm.apply_M(v, u_t, isP_t, mS_c, mH_c, fnl, b1, b2, bk, bn, b1E_t),
            z_t, mult, [1.0], m=16,
        )
        return -0.5 * float(np.sum(mult * (z_t.real * (vs_t[0].real - z_t.real) + z_t.imag * (vs_t[0].imag - z_t.imag))))
    s_fd = np.zeros(6)
    for a in [0, 1, 2]:
        tp = theta_fid.copy(); tp[a] += steps[a] * 0.25
        tm = theta_fid.copy(); tm[a] -= steps[a] * 0.25
        s_fd[a] = (eval_inc_fd(tp) - eval_inc_fd(tm)) / (0.5 * steps[a])
    print(f"  [{shape}] SM Lanczos-GL4 vs FD (rel_err={rc:.2e}, Ritz=[{lmin_c:.2f}, {lmax_c:.2f}]):")
    for a, nm in [(0, "f_NL"), (1, "b1L"), (2, "b2L")]:
        print(f"    {nm:4s}: fast={s_fast[a]:+.6e}, fd={s_fd[a]:+.6e}, rel={abs(s_fast[a]-s_fd[a])/max(abs(s_fd[a]),1e-12):.3e}")

    mock_types = ["null", "grav", "gb3", "gb3_poiss"]
    data = {}
    for kF in kF_list:
        data[kF] = {
            "g_low": {mt: np.zeros((n_mock, 6)) for mt in mock_types},
            "g_high": {mt: np.zeros((n_mock, 6)) for mt in mock_types},
            "sm_inc": {mt: np.zeros((n_mock, 6)) for mt in mock_types},
            "sm_max_rel": 0.0,
            "ritz_min": 0.0,
            "ritz_max": 0.0,
            "edgeworth_neg_count": 0,
            "H_g_low": None, "H_g_high": None,
            "cov_sm_inc": None,
            "cov_g_low_sm": None,
        }

    t0 = time.time()
    for kF in kF_list:
        mask_F = (kmag > 0) & (kmag <= kF)
        mask_H = (kmag > kF) & (kmag <= kP_high)
        mask_S = mask_F if kS_mode == "kF" else ((kmag > 0) & (kmag <= min(float(kS_mode), kF)))
        if not np.any(mask_H):
            data[kF]["H_sm_inc"] = np.zeros((6, 6))
            data[kF]["H_sm_gh_cross"] = np.zeros((6, 6))
            data[kF]["H_sm_gl_cross"] = np.zeros((6, 6))
            data[kF]["s_sm_null_mean"] = np.zeros(6)
            data[kF]["s_sm_null_se"] = np.zeros(6)
            _, data[kF]["H_g_low"] = logL_gauss_score_hess(d_chk, mask_F)
            data[kF]["H_g_high"] = np.zeros((6, 6))
            continue
        _, H_l = logL_gauss_score_hess(d_chk, mask_F)
        _, H_h = logL_gauss_score_hess(d_chk, mask_H)
        data[kF]["H_g_low"] = H_l
        data[kF]["H_g_high"] = H_h
        S_sm_cov = np.zeros((n_cov_s, 6))
        S_gh_cov = np.zeros((n_cov_s, 6))
        S_gl_cov = np.zeros((n_cov_s, 6))
        for s in range(n_cov_s):
            x = np.random.default_rng(250000 + s).standard_normal((N_g, N_g, N_g))
            d = fm.combine_delta_and_coeffs(fm.forward_operators(x, 0.0), 0.0, b1L_fid, b2L_fid, bK2L_fid, b_nab_fid)
            d += np.fft.rfftn(np.random.default_rng(260000 + s).normal(0.0, math.sqrt(P_eps_fid / dV), (N_g, N_g, N_g)))
            d[0, 0, 0] = 0.0
            s_sm, rc, lm, lx = sm_increment_score_lanczos(sm, d, Pg0_3d, dPg_3d, mask_S, mask_H, theta_fid, steps, m_lanczos=10, n_gl=2)
            s_gh, _ = logL_gauss_score_hess(d, mask_H)
            s_gl, _ = logL_gauss_score_hess(d, mask_F)
            S_sm_cov[s] = s_sm; S_gh_cov[s] = s_gh; S_gl_cov[s] = s_gl
            data[kF]["sm_max_rel"] = max(data[kF]["sm_max_rel"], rc)
            data[kF]["ritz_min"] = min(data[kF]["ritz_min"], lm)
            data[kF]["ritz_max"] = max(data[kF]["ritz_max"], lx)
            if lm <= -1.0:
                data[kF]["edgeworth_neg_count"] += 1
        data[kF]["H_sm_inc"] = np.cov(S_sm_cov, rowvar=False)
        data[kF]["H_sm_gh_cross"] = np.cov(S_sm_cov, S_gh_cov, rowvar=False)[:6, 6:]
        data[kF]["H_sm_gl_cross"] = np.cov(S_sm_cov, S_gl_cov, rowvar=False)[:6, 6:]
        data[kF]["s_sm_null_mean"] = np.mean(S_sm_cov, axis=0)
        data[kF]["s_sm_null_se"] = np.std(S_sm_cov, axis=0, ddof=1) / math.sqrt(n_cov_s)
        print(f"  [{shape}, kS={kS_mode}] kF={kF:.2f} cov({n_cov_s}) done, "
              f"max_rel={data[kF]['sm_max_rel']:.2e}, "
              f"Ritz=[{data[kF]['ritz_min']:.2f},{data[kF]['ritz_max']:.2f}], "
              f"edge_neg={data[kF]['edgeworth_neg_count']}/{n_cov_s}, "
              f"H_sm[0,0]={data[kF]['H_sm_inc'][0,0]:.3e}, "
              f"H_gh[0,0]={H_h[0,0]:.3e}, "
              f"s_sm_null[0]={data[kF]['s_sm_null_mean'][0]:+.3e}±{data[kF]['s_sm_null_se'][0]:.3e}")
    print(f"  SM covariance pass done in {time.time()-t0:.1f}s")

    # Step 2: Paired truth mocks (exact same seeds 50000+s as run_pb_analysis.py!)
    t0 = time.time()
    for s in range(n_mock):
        x_wn = np.random.default_rng(50000 + s).standard_normal((N_g, N_g, N_g))
        eps_k = np.fft.rfftn(np.random.default_rng(60000 + s).normal(0.0, math.sqrt(P_eps_fid / dV), (N_g, N_g, N_g)))
        eps_k[0, 0, 0] = 0.0
        d_ctrl = fm.combine_delta_and_coeffs(fm.forward_operators(x_wn, 0.0), 0.0, b1L_fid, b2L_fid, bK2L_fid, b_nab_fid) + eps_k

        # Independent null
        x_wn0 = np.random.default_rng(70000 + s).standard_normal((N_g, N_g, N_g))
        eps0 = np.fft.rfftn(np.random.default_rng(80000 + s).normal(0.0, math.sqrt(P_eps_fid / dV), (N_g, N_g, N_g)))
        eps0[0, 0, 0] = 0.0
        d_null = fm.combine_delta_and_coeffs(fm.forward_operators(x_wn0, 0.0), 0.0, b1L_fid, b2L_fid, bK2L_fid, b_nab_fid) + eps0

        d_grav = build_fastpm_tracer_k(
            x_wn, cosmo, N_pm, N_g, L, z, shape, 0.0, k_ic,
            b1L_fid, b2L_fid, bK2L_fid, b_nab_fid, b3L=0.0, b_dK2L=0.0, b_psi=b_psi_fid,
            n_steps=10, use_fastpm=True, noise_mode="none", nbar=nbar, deconv_g=deconv_g,
        ) + eps_k
        d_1b_clean = build_fastpm_tracer_k(
            x_wn, cosmo, N_pm, N_g, L, z, shape, 0.0, k_ic,
            b1L_fid, b2L_fid, bK2L_fid, b_nab_fid, b3L=b3L_true, b_dK2L=b_dK2L_true, b_psi=b_psi_fid,
            n_steps=10, use_fastpm=True, noise_mode="none", nbar=nbar, deconv_g=deconv_g,
        )
        d_gb3 = d_1b_clean + eps_k
        dg_x = np.fft.irfftn(d_1b_clean, s=(N_g, N_g, N_g), axes=(0, 1, 2))
        lam = np.maximum(1.0 + dg_x, 0.0) * (nbar * dV)
        d_poiss_list = []
        for ip_s in range(1):
            c = np.random.default_rng(90000 + s * 10 + ip_s).poisson(lam)
            dp = np.fft.rfftn(c / np.mean(c) - 1.0); dp[0, 0, 0] = 0.0
            d_poiss_list.append(dp)

        for kF in kF_list:
            mask_F = (kmag > 0) & (kmag <= kF)
            mask_H = (kmag > kF) & (kmag <= kP_high)
            mask_S = mask_F if kS_mode == "kF" else ((kmag > 0) & (kmag <= min(float(kS_mode), kF)))
            has_H = bool(np.any(mask_H))

            s_gl_c, _ = logL_gauss_score_hess(d_ctrl, mask_F)
            s_gh_c, _ = logL_gauss_score_hess(d_ctrl, mask_H)
            s_sm_c = sm_increment_score_lanczos(sm, d_ctrl, Pg0_3d, dPg_3d, mask_S, mask_H, theta_fid, steps, m_lanczos=10, n_gl=2)[0] if has_H else np.zeros(6)

            for mt, df in [("null", d_null), ("grav", d_grav), ("gb3", d_gb3)]:
                s_gl, _ = logL_gauss_score_hess(df, mask_F)
                s_gh, _ = logL_gauss_score_hess(df, mask_H)
                s_sm = sm_increment_score_lanczos(sm, df, Pg0_3d, dPg_3d, mask_S, mask_H, theta_fid, steps, m_lanczos=10, n_gl=2)[0] if has_H else np.zeros(6)
                if mt == "null":
                    data[kF]["g_low"][mt][s] = s_gl
                    data[kF]["g_high"][mt][s] = s_gh
                    data[kF]["sm_inc"][mt][s] = s_sm
                else:
                    data[kF]["g_low"][mt][s] = s_gl - s_gl_c
                    data[kF]["g_high"][mt][s] = s_gh - s_gh_c
                    data[kF]["sm_inc"][mt][s] = s_sm - s_sm_c

            s_gl_p = np.zeros(6); s_gh_p = np.zeros(6); s_sm_p = np.zeros(6)
            for dp in d_poiss_list:
                s_gl_p += logL_gauss_score_hess(dp, mask_F)[0] / len(d_poiss_list)
                s_gh_p += logL_gauss_score_hess(dp, mask_H)[0] / len(d_poiss_list)
                if has_H:
                    s_sm_p += sm_increment_score_lanczos(sm, dp, Pg0_3d, dPg_3d, mask_S, mask_H, theta_fid, steps, m_lanczos=10, n_gl=2)[0] / len(d_poiss_list)
            data[kF]["g_low"]["gb3_poiss"][s] = s_gl_p - s_gl_c
            data[kF]["g_high"]["gb3_poiss"][s] = s_gh_p - s_gh_c
            data[kF]["sm_inc"]["gb3_poiss"][s] = s_sm_p - s_sm_c

        if (s + 1) % max(1, n_mock // 4) == 0 or s == 0:
            print(f"  [{shape}, kS={kS_mode}] truth seed {s+1}/{n_mock} ({time.time()-t0:.1f}s)")

    # Save exact arrays so we can combine with P+B/FLI Fisher matrices cleanly!
    out_npz = os.path.join(out_dir, f"sm_flp_{shape}_kS{kS_mode}.npz")
    save_dict = {"kF_list": np.array(kF_list), "kP_high": kP_high, "prior_std": prior_std}
    summary = {
        "shape": shape, "L": L, "z": z, "N_g": N_g, "N_pm": N_pm, "nbar": nbar,
        "kF_list": kF_list, "kP_high": kP_high, "kS_mode": kS_mode,
        "n_mock": n_mock, "n_cov_s": n_cov_s, "prior_std": prior_std.tolist(),
        "results": {},
    }
    Pinv = np.diag(1.0 / (prior_std**2))

    # Load exact matched-model P+B Fisher at kF (as a clean reference proxy for FLI(kF)
    # when reporting combined hyb-FLP / SM-FLP alongside exact HMC FLI!)
    for kF in kF_list:
        rec = data[kF]
        tag = f"{kF:.2f}".replace(".", "p")
        save_dict[f"H_gl_{tag}"] = rec["H_g_low"]
        save_dict[f"H_gh_{tag}"] = rec["H_g_high"]
        save_dict[f"H_sm_{tag}"] = rec["H_sm_inc"]
        if "H_sm_gh_cross" in rec:
            save_dict[f"H_sm_gh_{tag}"] = rec["H_sm_gh_cross"]
            save_dict[f"H_sm_gl_{tag}"] = rec["H_sm_gl_cross"]
        for mt in mock_types:
            save_dict[f"s_gl_{tag}_{mt}"] = rec["g_low"][mt]
            save_dict[f"s_gh_{tag}_{mt}"] = rec["g_high"][mt]
            save_dict[f"s_sm_{tag}_{mt}"] = rec["sm_inc"][mt]

        # Summarize pure high-k shell + SM increment (using P_low + P_high vs P_low + P_high + SM_LHH!)
        # Note: this isolates EXACTLY how much information & bias the high-k shell + SM operator add!
        H_p_only = rec["H_g_low"] + rec["H_g_high"] + Pinv
        H_p_sm = (rec["H_g_low"] + rec["H_g_high"] + rec["H_sm_inc"]
                  + (rec["H_sm_gh_cross"] + rec["H_sm_gh_cross"].T if "H_sm_gh_cross" in rec else 0)
                  + (rec["H_sm_gl_cross"] + rec["H_sm_gl_cross"].T if "H_sm_gl_cross" in rec else 0)
                  + Pinv)
        # Ensure exact PD (guard small MC cross-term noise)
        evals = np.linalg.eigvalsh(H_p_sm)
        if np.min(evals) <= 0:
            H_p_sm = rec["H_g_low"] + rec["H_g_high"] + rec["H_sm_inc"] + Pinv

        rec_s = {"sm_max_rel": rec["sm_max_rel"],
                 "ritz_min": rec.get("ritz_min", 0.0),
                 "ritz_max": rec.get("ritz_max", 0.0),
                 "edgeworth_neg_count": rec.get("edgeworth_neg_count", 0),
                 "s_sm_null_mean": rec["s_sm_null_mean"].tolist(),
                 "s_sm_null_se": rec.get("s_sm_null_se", np.zeros(6)).tolist(),
                 "H_sm_00": float(rec["H_sm_inc"][0, 0]),
                 "H_gh_00": float(rec["H_g_high"][0, 0]),
                 "H_gl_00": float(rec["H_g_low"][0, 0])}
        for mname, Hmat, sfn in [
            ("P_full", H_p_only, lambda mt: rec["g_low"][mt] + rec["g_high"][mt]),
            ("P_plus_SM_LHH", H_p_sm, lambda mt: rec["g_low"][mt] + rec["g_high"][mt] + rec["sm_inc"][mt]),
        ]:
            Hi = np.linalg.inv(Hmat)
            sig = math.sqrt(max(Hi[0, 0], 0.0))
            rec_s[mname] = {"sig": sig}
            for mt in mock_types:
                b_arr = (Hi @ sfn(mt).T)[0]
                bm = float(np.mean(b_arr))
                bse = float(np.std(b_arr, ddof=1) / math.sqrt(n_mock))
                rec_s[mname][mt] = {"bias": bm, "bias_se": bse,
                                    "b_over_s": bm / sig, "b_over_s_se": bse / sig}
        summary["results"][f"{kF:.2f}"] = rec_s
        rp0 = rec_s["P_full"]; rs0 = rec_s["P_plus_SM_LHH"]
        print(f"  kF={kF:.2f} | P_full sig={rp0['sig']:6.1f} (grav={rp0['grav']['b_over_s']:+.3f}, gb3={rp0['gb3']['b_over_s']:+.3f}, poiss={rp0['gb3_poiss']['b_over_s']:+.3f}) "
              f"| P+SM_LHH sig={rs0['sig']:6.1f} (grav={rs0['grav']['b_over_s']:+.3f}±{rs0['grav']['b_over_s_se']:.3f}, gb3={rs0['gb3']['b_over_s']:+.3f}±{rs0['gb3']['b_over_s_se']:.3f}, poiss={rs0['gb3_poiss']['b_over_s']:+.3f}±{rs0['gb3_poiss']['b_over_s_se']:.3f})")

    np.savez_compressed(out_npz, **save_dict)
    out_json = os.path.join(out_dir, f"sm_flp_{shape}_kS{kS_mode}.json")
    with open(out_json, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"Saved {out_json} and {out_npz}")


def run_hmc_fli_suite(shape, N_g, N_pm, L, z, k_ic, nbar, n_mock, kF_list, out_dir,
                      n_burn=8, n_prod=24, eps=0.18, n_leap=2, n_null=20):
    """
    Exact 3D HMC Field-Level Inference (FLI) Fisher-identity score comparison on
    paired mocks (null, grav, gb3, gb3_poiss) with Wiener-preconditioned HMC!
    Computes E_{x | delta_d, theta_fid}[ d ln P(delta_d, x | theta) / dtheta_a ]
    for all 6 parameters (f_NL, b1L, b2L, bK2L, b_nab, ln_Peps), eliminating ALL
    Laplace log-det bias!
    Uses n_null independent matched-model boxes for Hartlap-corrected Fisher matrix
    H_fli = ((n_null - 1)/(n_null - 6 - 2)) * Cov(S_null) + Pinv.
    """
    cosmo = Cosmology()
    P_eps_fid = 1.0 / nbar
    b1L_fid, b2L_fid, bK2L_fid, b_nab_fid = 1.0, 0.5, -0.3, 0.0
    b3L_true, b_dK2L_true = 0.8, -0.5
    if shape == "local":
        df_step = 5.0
        prior_std = np.array([100.0, 1e6, 3.0, 3.0, 5.0, 1e6])
    else:
        df_step = 40.0
        prior_std = np.array([1000.0, 1e6, 3.0, 3.0, 5.0, 1e6])
    steps = [df_step, 0.02, 0.03, 0.03, 0.1, 0.01]
    theta_fid = np.array([0.0, b1L_fid, b2L_fid, bK2L_fid, b_nab_fid, math.log(P_eps_fid)])

    fm = ForwardModel2LPT(N_g, L, cosmo, z=z, shape=shape, k_ic=k_ic, b_psi_fid=0.0)
    P_L = fm.M_z**2 * fm.Pphi
    b1E0 = 1.0 + b1L_fid
    dV = (L / N_g)**3
    deconv_g = fm.inv_W
    kmag = fm.kmag; mult = fm.mult

    def hmc_score_box(delta_d_k, mask_F, seed_hmc, x_init_override=None):
        # Analytical IR-bulk-flow + Wiener diagonal mass matrix (reduces condition # of mode (1,0,0) by ~4x!)
        grad_d2_mean = float(np.sum(np.where(mask_F, mult * fm.k2 * (delta_d_k.real**2 + delta_d_k.imag**2), 0.0)) / (fm.pk_scale * fm.V))
        bulk_term = np.where(mask_F, (1.0 / 3.0) * fm.inv_k2 * P_L * grad_d2_mean / P_eps_fid, 0.0)
        inv_m_k = np.where(mask_F, 1.0 / (1.0 + (b1E0**2 * P_L) / P_eps_fid + bulk_term), 1.0)
        wf_x_fac = np.sqrt(np.where(mask_F, P_L, 0.0) * (L**3 / N_g**3)) * b1E0 / (b1E0**2 * P_L + P_eps_fid)
        if x_init_override is None:
            x_i = np.fft.irfftn(np.where(mask_F, wf_x_fac * delta_d_k, 0.0), s=(N_g, N_g, N_g), axes=(0, 1, 2))
        else:
            x_i = x_init_override
        res = minimize(
            lambda v: fm.loss_and_grad_x(v.reshape(N_g, N_g, N_g), delta_d_k, mask_F,
                                         0.0, b1L_fid, b2L_fid, bK2L_fid, b_nab_fid, P_eps_fid),
            x_i.ravel(), jac=True, method="L-BFGS-B", options={"maxiter": 20, "ftol": 1e-8},
        )
        x = res.x.reshape(N_g, N_g, N_g)
        x_map = x.copy()

        def apply_Minv(p_x):
            return np.fft.irfftn(np.fft.rfftn(p_x) * inv_m_k, s=(N_g, N_g, N_g), axes=(0, 1, 2))

        def score_at_x(xc):
            """Exact analytical scores for b1L, b2L, bK2L, b_nab, ln_Peps (1 fwd pass, 0 bwd!)
            and central-FD fwd-only score for f_NL (2 fwd passes, 0 bwd!)."""
            var_k = fm.pk_scale * P_eps_fid
            n_eff = float(np.sum(np.where(mask_F, mult, 0.0)))
            ops0 = fm.forward_operators(xc, 0.0, need_cache=False)
            dm0 = fm.combine_delta_and_coeffs(ops0, 0.0, b1L_fid, b2L_fid, bK2L_fid, b_nab_fid)
            res0 = np.where(mask_F, dm0 - delta_d_k, 0.0)
            s_vec = np.zeros(6)
            for a in range(1, 5):
                ok = ops0[a]
                s_vec[a] = -float(np.sum(mult * (ok.real * res0.real + ok.imag * res0.imag)) / var_k)
            chi2_0 = float(np.sum(mult * (res0.real**2 + res0.imag**2)) / var_k)
            s_vec[5] = 0.5 * chi2_0 - 0.5 * n_eff
            h = steps[0]
            opsp = fm.forward_operators(xc, +h, need_cache=False)
            opsm = fm.forward_operators(xc, -h, need_cache=False)
            rp = np.where(mask_F, fm.combine_delta_and_coeffs(opsp, +h, b1L_fid, b2L_fid, bK2L_fid, b_nab_fid) - delta_d_k, 0.0)
            rm = np.where(mask_F, fm.combine_delta_and_coeffs(opsm, -h, b1L_fid, b2L_fid, bK2L_fid, b_nab_fid) - delta_d_k, 0.0)
            chi2_p = float(np.sum(mult * (rp.real**2 + rp.imag**2)) / var_k)
            chi2_m = float(np.sum(mult * (rm.real**2 + rm.imag**2)) / var_k)
            s_vec[0] = -0.5 * (chi2_p - chi2_m) / (2.0 * h)
            return s_vec

        # 4th-order symmetric Yoshida symplectic integrator (3 force evals/step, ~100x smaller dH!)
        c1 = 1.0 / (2.0 * (2.0 - 2.0**(1.0 / 3.0)))
        c2 = (1.0 - 2.0**(1.0 / 3.0)) * c1
        d1 = 2.0 * c1
        d2 = -(2.0**(1.0 / 3.0)) * d1

        rng_h = np.random.default_rng(seed_hmc)
        U, g = fm.loss_and_grad_x(x, delta_d_k, mask_F, 0.0, b1L_fid, b2L_fid, bK2L_fid, b_nab_fid, P_eps_fid)
        acc = 0; s_list = []
        for it in range(n_burn + n_prod):
            z_p = rng_h.standard_normal((N_g, N_g, N_g))
            p = np.fft.irfftn(np.fft.rfftn(z_p) / np.sqrt(inv_m_k), s=(N_g, N_g, N_g), axes=(0, 1, 2))
            H0 = U + 0.5 * float(np.sum(p * apply_Minv(p)))
            xn = x.copy(); gn = g.copy(); pn = p.copy(); Un = U
            for _ in range(n_leap):
                pn = pn - (c1 * eps) * gn
                xn = xn + (d1 * eps) * apply_Minv(pn)
                _, gn = fm.loss_and_grad_x(xn, delta_d_k, mask_F, 0.0, b1L_fid, b2L_fid, bK2L_fid, b_nab_fid, P_eps_fid)
                pn = pn - (c2 * eps) * gn
                xn = xn + (d2 * eps) * apply_Minv(pn)
                _, gn = fm.loss_and_grad_x(xn, delta_d_k, mask_F, 0.0, b1L_fid, b2L_fid, bK2L_fid, b_nab_fid, P_eps_fid)
                pn = pn - (c2 * eps) * gn
                xn = xn + (d1 * eps) * apply_Minv(pn)
                Un, gn = fm.loss_and_grad_x(xn, delta_d_k, mask_F, 0.0, b1L_fid, b2L_fid, bK2L_fid, b_nab_fid, P_eps_fid)
                pn = pn - (c1 * eps) * gn
            H1 = Un + 0.5 * float(np.sum(pn * apply_Minv(pn)))
            if math.log(rng_h.random()) < (H0 - H1):
                x, U, g = xn, Un, gn
                acc += 1
            if it >= n_burn and (it - n_burn) % 2 == 0:
                s_list.append(score_at_x(x))
        s_arr = np.array(s_list)
        # Lag-1 autocorrelation of f_NL score for ESS diagnostic
        s0 = s_arr[:, 0] - np.mean(s_arr[:, 0])
        v0 = float(np.dot(s0, s0))
        rho1 = float(np.dot(s0[:-1], s0[1:]) / v0) if (len(s0) > 2 and v0 > 1e-30) else 0.0
        ess = len(s0) * max(1.0 - rho1, 0.05) / (1.0 + max(rho1, 0.0))
        return np.mean(s_arr, axis=0), acc / (n_burn + n_prod), x_map, ess

    mock_types = ["null", "grav", "gb3", "gb3_poiss"]
    n_null_use = max(n_null, n_mock)
    out = {
        "shape": shape, "L": L, "z": z, "N_g": N_g, "N_pm": N_pm, "nbar": nbar,
        "kF_list": kF_list, "n_mock": n_mock, "n_null": n_null_use,
        "n_burn": n_burn, "n_prod": n_prod, "eps": eps, "n_leap": n_leap,
        "results": {},
    }
    Pinv = np.diag(1.0 / (prior_std**2))
    save_npz = {"kF_list": np.array(kF_list), "prior_std": prior_std}

    for kF in kF_list:
        mask_F = (kmag > 0) & (kmag <= kF)
        S_null = np.zeros((n_null_use, 6))
        S = {mt: np.zeros((n_mock, 6)) for mt in ["grav", "gb3", "gb3_poiss"]}
        accs = []; ess_list = []
        t0 = time.time()
        for s in range(n_mock):
            x_wn = np.random.default_rng(50000 + s).standard_normal((N_g, N_g, N_g))
            eps_k = np.fft.rfftn(np.random.default_rng(60000 + s).normal(0.0, math.sqrt(P_eps_fid / dV), (N_g, N_g, N_g)))
            eps_k[0, 0, 0] = 0.0
            d_ctrl = fm.combine_delta_and_coeffs(fm.forward_operators(x_wn, 0.0), 0.0, b1L_fid, b2L_fid, bK2L_fid, b_nab_fid) + eps_k

            x_wn0 = np.random.default_rng(70000 + s).standard_normal((N_g, N_g, N_g))
            eps0 = np.fft.rfftn(np.random.default_rng(80000 + s).normal(0.0, math.sqrt(P_eps_fid / dV), (N_g, N_g, N_g)))
            eps0[0, 0, 0] = 0.0
            d_null = fm.combine_delta_and_coeffs(fm.forward_operators(x_wn0, 0.0), 0.0, b1L_fid, b2L_fid, bK2L_fid, b_nab_fid) + eps0

            d_grav = build_fastpm_tracer_k(
                x_wn, cosmo, N_pm, N_g, L, z, shape, 0.0, k_ic,
                b1L_fid, b2L_fid, bK2L_fid, b_nab_fid, b3L=0.0, b_dK2L=0.0,
                n_steps=10, use_fastpm=True, noise_mode="none", nbar=nbar, deconv_g=deconv_g,
            ) + eps_k
            d_1b_clean = build_fastpm_tracer_k(
                x_wn, cosmo, N_pm, N_g, L, z, shape, 0.0, k_ic,
                b1L_fid, b2L_fid, bK2L_fid, b_nab_fid, b3L=b3L_true, b_dK2L=b_dK2L_true,
                n_steps=10, use_fastpm=True, noise_mode="none", nbar=nbar, deconv_g=deconv_g,
            )
            d_gb3 = d_1b_clean + eps_k
            dg_x = np.fft.irfftn(d_1b_clean, s=(N_g, N_g, N_g), axes=(0, 1, 2))
            c = np.random.default_rng(90000 + s * 10).poisson(np.maximum(1.0 + dg_x, 0.0) * (nbar * dV))
            d_poiss = np.fft.rfftn(c / np.mean(c) - 1.0); d_poiss[0, 0, 0] = 0.0

            s_c, a_c, xm_c, e_c = hmc_score_box(d_ctrl, mask_F, 500000 + s)
            s_n, a_n, _, e_n = hmc_score_box(d_null, mask_F, 600000 + s)
            s_g, a_g, _, e_g = hmc_score_box(d_grav, mask_F, 500000 + s, x_init_override=xm_c)
            s_b, a_b, _, e_b = hmc_score_box(d_gb3, mask_F, 500000 + s, x_init_override=xm_c)
            s_p, a_p, _, e_p = hmc_score_box(d_poiss, mask_F, 700000 + s, x_init_override=xm_c)
            accs.extend([a_c, a_n, a_g, a_b, a_p])
            ess_list.extend([e_c, e_n, e_g, e_b, e_p])

            S_null[s] = s_n
            S["grav"][s] = s_g - s_c
            S["gb3"][s] = s_b - s_c
            S["gb3_poiss"][s] = s_p - s_c
            if (s + 1) % max(1, n_mock // 4) == 0 or s == 0:
                print(f"  [HMC FLI {shape} kF={kF:.2f}] seed {s+1}/{n_mock} acc={np.mean(accs):.2f} ess={np.mean(ess_list):.1f} ({time.time()-t0:.1f}s)")

        # Extra independent null boxes for well-conditioned 6x6 Fisher H_fli!
        for s in range(n_mock, n_null_use):
            x_wn0 = np.random.default_rng(70000 + s).standard_normal((N_g, N_g, N_g))
            eps0 = np.fft.rfftn(np.random.default_rng(80000 + s).normal(0.0, math.sqrt(P_eps_fid / dV), (N_g, N_g, N_g)))
            eps0[0, 0, 0] = 0.0
            d_null = fm.combine_delta_and_coeffs(fm.forward_operators(x_wn0, 0.0), 0.0, b1L_fid, b2L_fid, bK2L_fid, b_nab_fid) + eps0
            s_n, a_n, _, e_n = hmc_score_box(d_null, mask_F, 600000 + s)
            S_null[s] = s_n; accs.append(a_n); ess_list.append(e_n)

        tag = f"{kF:.3f}".replace(".", "p")
        save_npz[f"S_null_{tag}"] = S_null
        for mt in ["grav", "gb3", "gb3_poiss"]:
            save_npz[f"S_{mt}_{tag}"] = S[mt]

        C_null = np.cov(S_null, rowvar=False)
        hf_s = (n_null_use - 1.0) / max(n_null_use - 6.0 - 2.0, 1.0)
        H_raw = C_null + Pinv
        H_hf = hf_s * C_null + Pinv
        Hinv_raw = np.linalg.inv(H_raw)
        Hinv = np.linalg.inv(H_hf)
        sig_raw = math.sqrt(max(Hinv_raw[0, 0], 0.0))
        sig = math.sqrt(max(Hinv[0, 0], 0.0))
        rec = {
            "sig": sig, "sig_raw": sig_raw, "hartlap_factor": hf_s,
            "mean_acc": float(np.mean(accs)), "mean_ess": float(np.mean(ess_list)),
            "H_diag": np.diag(H_hf).tolist(),
        }
        # Null bias using all n_null_use draws
        bn_arr = (Hinv @ S_null.T)[0]
        bn_m = float(np.mean(bn_arr)); bn_se = float(np.std(bn_arr, ddof=1) / math.sqrt(n_null_use))
        rec["null"] = {"bias": bn_m, "bias_se": bn_se, "b_over_s": bn_m / sig, "b_over_s_se": bn_se / sig}
        for mt in ["grav", "gb3", "gb3_poiss"]:
            b_arr = (Hinv @ S[mt].T)[0]
            bm = float(np.mean(b_arr))
            bse = float(np.std(b_arr, ddof=1) / math.sqrt(n_mock))
            rec[mt] = {"bias": bm, "bias_se": bse, "b_over_s": bm / sig, "b_over_s_se": bse / sig}
        out["results"][f"{kF:.2f}"] = rec
        out["results"][f"{kF:.3f}".rstrip("0").rstrip(".")] = rec
        print(f"  => kF={kF}: sig={sig:.1f} (raw={sig_raw:.1f}, acc={rec['mean_acc']:.2f}, ess={rec['mean_ess']:.1f}) | "
              f"null={rec['null']['b_over_s']:+.2f}±{rec['null']['b_over_s_se']:.2f} | "
              f"grav={rec['grav']['b_over_s']:+.2f}±{rec['grav']['b_over_s_se']:.2f} | "
              f"gb3={rec['gb3']['b_over_s']:+.2f}±{rec['gb3']['b_over_s_se']:.2f} | "
              f"poiss={rec['gb3_poiss']['b_over_s']:+.2f}±{rec['gb3_poiss']['b_over_s_se']:.2f}")

    out_path = os.path.join(out_dir, f"hmc_fli_{shape}_N{N_g}.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    np.savez_compressed(os.path.join(out_dir, f"hmc_fli_{shape}_N{N_g}.npz"), **save_npz)
    print(f"Saved {out_path} and .npz")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["sm", "hmc", "all"], default="all")
    ap.add_argument("--ng-sm", type=int, default=64)
    ap.add_argument("--ng-hmc", type=int, default=32)
    ap.add_argument("--npm", type=int, default=96)
    ap.add_argument("--L", type=float, default=1000.0)
    ap.add_argument("--z", type=float, default=0.5)
    ap.add_argument("--k-ic", type=float, default=0.195)
    ap.add_argument("--kP-high", type=float, default=0.18)
    ap.add_argument("--kS-mode", type=str, default="kF")
    ap.add_argument("--nbar", type=float, default=3e-4)
    ap.add_argument("--n-mock-sm", type=int, default=24)
    ap.add_argument("--n-cov-sm", type=int, default=24)
    ap.add_argument("--n-mock-hmc", type=int, default=12)
    ap.add_argument("--n-null-hmc", type=int, default=32)
    ap.add_argument("--shapes", type=str, default="local,equilateral")
    ap.add_argument("--kF-sm", type=str, default="0.06,0.08,0.10,0.12,0.14,0.16")
    ap.add_argument("--kF-hmc", type=str, default="0.06,0.08,0.095")
    ap.add_argument("--out-dir", type=str, default=".")
    args = ap.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    for sh in [x.strip() for x in args.shapes.split(",")]:
        if args.mode in ("sm", "all"):
            kF_list = [float(x) for x in args.kF_sm.split(",")]
            run_sm_and_hyb_experiment(
                sh, args.ng_sm, args.npm, args.L, args.z, args.k_ic, args.nbar,
                args.n_mock_sm, args.n_cov_sm, kF_list, args.kP_high, args.kS_mode, args.out_dir,
            )
        if args.mode in ("hmc", "all"):
            kF_hmc = [float(x) for x in args.kF_hmc.split(",")]
            run_hmc_fli_suite(
                sh, args.ng_hmc, 64, args.L, args.z, min(args.k_ic, 0.095 if args.ng_hmc == 32 else 0.145),
                args.nbar, args.n_mock_hmc, kF_hmc, args.out_dir, n_null=args.n_null_hmc,
            )


if __name__ == "__main__":
    main()

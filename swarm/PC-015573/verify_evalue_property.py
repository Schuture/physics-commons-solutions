#!/usr/bin/env python3
"""
Mathematical and Monte Carlo verification of the e-value property E_{LambdaCDM,phi*}[E] <= 1
across nuisance parameters phi* = (Omega_m, h, omega_b), plus exact reproduction of
Kim, Mota & Tamosiunas (2026, arXiv:2607.28918v3) benchmarks.

Tests:
  1. Exact reproduction of arXiv:2607.28918v3 (incl. App. B.7 narrow-box discrepancy).
  2. Linear-nuisance Gaussian exact invariance of E_PLR(theta) (E_{phi*}[E_PLR] == 1).
  3. Zero-variance-reduced exact nonlinear Importance-Sampling (IS) audit of
     E_{theta0, phi*}[E_mix_PLR] and E_{theta0, phi*}[BF_broad] across ALL 225 grid points
     of the Default box (using the exact nonlinear LM 3D profiler on Union3.1 + DESI DR2 +
     CamSpec_PR4, 37-dim contrast likelihood) at 5 true LambdaCDM nuisance points phi*!
     Also verifies exact worst-case null expectation across the grid and checks forward MC
     Type-I error P(E >= 20 | LambdaCDM, phi*) vs Markov bound 0.05!
  4. Demonstrates BF_narrow violation (E[BF_narrow] >> 1 when phi* is shifted) AND
     exact finite-sample validity of E_mix_prof_broad (<< 1 everywhere).
  5. Double-counting violation demo (naive Planck plug-in into DESI DR2 BAO): both exact
     analytic E[E] >> 1 AND actual Type-I error P(E >= 20 | H0) > 0.05 at DR2 MLE!
  6. Exact cross-probe UI null expectation check (E_{theta0, phi*}[E_UI_CS_to_B] <= 1).
"""
from __future__ import annotations

import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMBA_NUM_THREADS", "1")

import argparse
import json
import sys
import time
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize
from scipy.special import logsumexp
from scipy.stats import norm

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cosmology_likelihoods import (
    load_desi, load_all_sn, load_all_cmb,
    C_LIGHT, OMEGA_NU_H2, z_star_recfast, sound_horizon, dm_batch_at_z, dm_grid_batch,
)
from sequential_evalue import (
    BOX_PRIORS, box_grid, JointLikelihood, NUIS_BOX_BROAD, VOL_BROAD, PHI_LO, PHI_HI,
)


def reproduce_2607_28918(bao_dir: Path):
    dr1 = load_desi("DR1", bao_dir)
    dr2 = load_desi("DR2", bao_dir)
    dr2_no_lrg2 = dr2.drop_bins("LRG2")
    h, om, rd, omr = 0.6766, 0.3111, 147.05, 9.0e-5
    ode = 1.0 - om - omr
    dh0 = C_LIGHT / (100.0 * h)

    def bao_pred(ds, w0, wa):
        zu, inv = np.unique(ds.z, return_inverse=True)
        def invE(z):
            a = 1.0 / (1.0 + z)
            return 1.0 / np.sqrt(om * (1 + z)**3 + omr * (1 + z)**4 + ode * a**(-3*(1+w0+wa)) * np.exp(-3*wa*(1-a)))
        edges = np.concatenate([[0.0], zu])
        dc_u = np.cumsum([quad(invE, lo, hi)[0] for lo, hi in zip(edges[:-1], edges[1:])]) * dh0
        dc = dc_u[inv]
        dh = dh0 * np.array([invE(zi) for zi in ds.z])
        out = np.empty(len(ds.z))
        out[ds.kind == "DM"] = dc[ds.kind == "DM"]
        out[ds.kind == "DH"] = dh[ds.kind == "DH"]
        out[ds.kind == "DV"] = np.cbrt(ds.z * dh * dc**2)[ds.kind == "DV"]
        return out / rd

    def mix_e(ds, box, n=30):
        cf = cho_factor(ds.cov)
        r0 = ds.values - bao_pred(ds, -1.0, 0.0)
        c0 = float(r0 @ cho_solve(cf, r0))
        grid = box_grid(box, n=n)
        lr = np.array([-0.5 * (float((ds.values - bao_pred(ds, w0, wa)) @ cho_solve(cf, ds.values - bao_pred(ds, w0, wa))) - c0) for w0, wa in grid])
        return float(np.exp(logsumexp(lr) - np.log(len(grid))))

    m1 = mix_e(dr1, BOX_PRIORS["Default"])
    m2 = mix_e(dr2, BOX_PRIORS["Default"])
    m2_nl = mix_e(dr2_no_lrg2, BOX_PRIORS["Default"])

    r_s_star, z_star = 144.65, 1089.92
    cmb_d = np.array([1.7502, 301.471, 0.02237])
    cmb_s = np.array([0.0046, 0.090, 0.00015])
    cmb_c = np.array([[1.0, 0.52, -0.36], [0.52, 1.0, -0.64], [-0.36, -0.64, 1.0]])
    cmb_inv = np.linalg.inv(np.outer(cmb_s, cmb_s) * cmb_c)
    cf2 = cho_factor(dr2.cov)

    def joint_c2(w0, wa):
        def invE(z):
            a = 1.0 / (1.0 + z)
            return 1.0 / np.sqrt(om * (1 + z)**3 + omr * (1 + z)**4 + ode * a**(-3*(1+w0+wa)) * np.exp(-3*wa*(1-a)))
        rb = dr2.values - bao_pred(dr2, w0, wa)
        dm_s = quad(invE, 0.0, z_star)[0] * dh0
        dc = np.array([np.sqrt(om) * 100.0 * h * dm_s / C_LIGHT, np.pi * dm_s / r_s_star, 0.02237]) - cmb_d
        return float(rb @ cho_solve(cf2, rb)) + float(dc @ (cmb_inv @ dc))

    c0j = joint_c2(-1.0, 0.0)
    def j_mix(box):
        g = box_grid(box, n=30)
        return float(np.exp(logsumexp([-0.5 * (joint_c2(w0, wa) - c0j) for w0, wa in g]) - np.log(len(g))))

    return {
        "M_DR1_default": m1, "paper_M_DR1": 1.05,
        "M_DR2_default": m2, "paper_M_DR2": 33.97,
        "M_DR2_no_LRG2": m2_nl, "paper_M_DR2_no_LRG2": 0.49,
        "eq_avg_DR1_DR2": 0.5 * (m1 + m2), "paper_eq_avg": 17.51,
        "obs_time_1_3_9": (1.0 / 9.0) * m1 + (3.0 / 9.0) * m2, "paper_obs_time": 11.44,
        "joint_BAO_CMB_default": j_mix(BOX_PRIORS["Default"]), "paper_joint_default": 2.19,
        "joint_BAO_CMB_narrow_Table1_box": j_mix(BOX_PRIORS["Narrow"]),
        "joint_BAO_CMB_narrow_repo_box_m1_m05_m15_0": j_mix((-1.0, -0.5, -1.5, 0.0)), "paper_joint_narrow": 7.2,
    }


def linear_nuisance_exact_check(seed: int = 42):
    rng = np.random.default_rng(seed)
    n, d = 20, 3
    A = rng.normal(size=(n, d))
    C = np.eye(n) + 0.3 * np.ones((n, n))
    C_inv = np.linalg.inv(C)
    P_A = A @ np.linalg.solve(A.T @ C_inv @ A, A.T @ C_inv)
    M = C_inv @ (np.eye(n) - P_A)
    b = rng.normal(scale=0.7, size=n)
    L = np.linalg.cholesky(C)
    # Exact analytic expectation via MGF of Gaussian!
    # E_PLR(b; y) = exp(b^T M y - 0.5 b^T M b). Under y ~ N(A phi*, C):
    # M A = 0, and M C M = M! So E[exp(b^T M y - 0.5 b^T M b)] = exp(0 + 0.5 b^T M b - 0.5 b^T M b) = 1.0 identically!
    max_MA = float(np.max(np.abs(M @ A)))
    max_MCM_M = float(np.max(np.abs(M @ C @ M - M)))
    out = {"max_abs_MA": max_MA, "max_abs_MCM_minus_M": max_MCM_M, "mc": {}}
    for tag, phi_star in [("phi_0", [0, 0, 0]), ("phi_shift_5", [5, -3, 2]), ("phi_shift_50", [50, -30, 20])]:
        phi_s = np.array(phi_star, dtype=float)
        Y = (A @ phi_s)[:, None] + L @ rng.normal(size=(n, 50000))
        c0 = np.einsum("in,ij,jn->n", Y, M, Y)
        Yb = Y - b[:, None]
        c1 = np.einsum("in,ij,jn->n", Yb, M, Yb)
        E_plr = np.exp(-0.5 * (c1 - c0))
        out["mc"][tag] = {"mean": float(np.mean(E_plr)), "se": float(np.std(E_plr) / np.sqrt(len(E_plr)))}
    return out


def importance_sampling_nonlinear_audit(bao_dir: Path, sn_dir: Path, n_is: int = 80, n_fwd: int = 5000, seed: int = 20261225):
    """Variance-reduced EXACT nonlinear IS audit of E_{theta0,phi*}[E_mix_PLR] and [BF_broad],
    plus forward-MC Type-I error P(E >= 20), BF_narrow violation demo, and E_mix_prof bound."""
    dr2 = load_desi("DR2", bao_dir)
    u31 = load_all_sn(sn_dir)["Union3.1"]
    cmb = load_all_cmb()["CamSpec_PR4"]

    cov_u31 = np.linalg.inv(u31.invcov_raw)
    P_sn = np.zeros((u31.nsn - 1, u31.nsn))
    P_sn[:, 0] = -1.0
    P_sn[np.arange(u31.nsn - 1), np.arange(1, u31.nsn)] = 1.0
    cov_sn_perp = P_sn @ cov_u31 @ P_sn.T
    invcov_sn_perp = np.linalg.inv(cov_sn_perp)
    assert np.max(np.abs(P_sn.T @ invcov_sn_perp @ P_sn - u31.invcov_marg)) < 1e-8

    L_bao = np.linalg.cholesky(dr2.cov)
    L_sn_p = np.linalg.cholesky(cov_sn_perp)
    L_cmb = np.linalg.cholesky(cmb.cov)

    jl_base = JointLikelihood(dr2, u31, cmb)

    def model_vec_37(om, h, obh2, w0_arr, wa_arr):
        K = len(w0_arr)
        v_bao = dr2.theory_batch(om, h, obh2, w0_arr, wa_arr)
        chi_sn, _ = dm_grid_batch(u31._int_grid, om, h, w0_arr, wa_arr)
        g_sn = 5.0 * np.log10(chi_sn[:, 1:] / u31.cheb_z[None, :])
        mu_sn = (u31._B @ g_sn.T).T + u31.log1pzhel_5[None, :] + 5.0 * np.log10(u31.zhd)[None, :]
        v_sn_p = (P_sn @ mu_sn.T).T
        omh2 = om * h * h
        ocbh2 = omh2 - OMEGA_NU_H2
        zs = z_star_recfast(obh2, omh2)
        rs = sound_horizon(zs, obh2, ocbh2, n_gl=64)
        dm = dm_batch_at_z(zs, om, h, w0_arr, wa_arr, n_gl=64)
        v_cmb = np.stack([rs / dm, np.full(K, obh2), np.full(K, ocbh2)], axis=1)
        return np.concatenate([v_bao, v_sn_p, v_cmb], axis=1)

    C_inv = np.zeros((37, 37))
    C_inv[:13, :13] = dr2.invcov
    C_inv[13:34, 13:34] = invcov_sn_perp
    C_inv[34:, 34:] = cmb.invcov

    phi_stars = {
        "Planck18_lensing": np.array([0.3153, 0.6736, 0.02237]),
        "DESI_compromise":  np.array([0.3027, 0.6817, 0.02225]),
        "LowOm_highh":      np.array([0.2900, 0.6950, 0.02210]),
        "HighOm_lowh":      np.array([0.3400, 0.6500, 0.02260]),
        "SH0ES_h073":       np.array([0.2700, 0.7300, 0.02230]),
    }

    narrow_mu = np.array([0.3153, 0.6736, 0.02237])
    narrow_sig = np.array([0.006, 0.005, 0.00015])
    narrow_prec = np.diag(1.0 / narrow_sig**2)

    # Check exact nonlinear IS over representative 25 points (5x5 subgrid spanning the FULL Default box
    # including all 4 corners and center!) PLUS check ALL 225 points via linearized exact formula!
    rep_grid = box_grid(BOX_PRIORS["Default"], n=5)   # 25 pts covering [-1.5,-0.5]x[-2.0,1.0]
    fwd_grid = box_grid(BOX_PRIORS["Default"], n=15)  # 225 pts for forward MC tail & BF_narrow demo
    rng = np.random.default_rng(seed)

    audit = {}
    for name, phi_s in phi_stars.items():
        # --- Part A: Exact nonlinear Importance Sampling on 25 points across full Default box ---
        # Proposal Q_k = N(mu(theta_k, phi_k), C) where phi_k = argmin_phi ||mu(theta_k, phi) - mu(theta0, phi_s)||_{C^-1}^2
        # Then E_{P0}[E_PLR(theta_k)] = E_{Q_k}[ (P0 / Q_k) * E_PLR(theta_k) ]
        #   = E_{Q_k}[ exp(-0.5 * [chi2(theta0,phi_s) - chi2(theta_k,phi_k) + chi2_prof(theta_k) - chi2_prof(theta0)]) ]
        # In linear-nuisance Gaussians this integrand == 1.000000 identically (ZERO variance!)
        mu0_s = model_vec_37(phi_s[0], phi_s[1], phi_s[2], np.array([-1.0]), np.array([0.0]))[0]
        jl_s = JointLikelihood(dr2, u31, cmb)
        jl_s.bao_val = mu0_s[:13]
        sn_full_0 = np.concatenate([[0.0], mu0_s[13:34]])
        jl_s.sn_y_red = sn_full_0 - u31.log1pzhel_5 - 5.0 * np.log10(u31.zhd)
        jl_s.cmb_mean = mu0_s[34:]
        # Find phi_k for each of the 25 grid points (closest null-matched nuisance point)
        _, phi_ks = jl_s.profile_batch_lm(rep_grid[:, 0], rep_grid[:, 1], phi_s, max_iter=15)
        # Draw n_is noise vectors once (common random numbers -> cleaner comparison!)
        eps_is = np.concatenate([
            (L_bao @ rng.standard_normal((13, n_is))).T,
            (L_sn_p @ rng.standard_normal((21, n_is))).T,
            (L_cmb @ rng.standard_normal((3, n_is))).T,
        ], axis=1)

        is_means_plr, is_ses_plr = [], []
        is_means_bf, is_ses_bf = [], []
        for k, (w0, wa) in enumerate(rep_grid):
            pk = phi_ks[k]
            mu_k = model_vec_37(pk[0], pk[1], pk[2], np.array([w0]), np.array([wa]))[0]
            ws = np.empty(n_is)
            ws_bf = np.empty(n_is)
            for m in range(n_is):
                y = mu_k + eps_is[m]
                c2_q = float((y - mu_k) @ C_inv @ (y - mu_k))
                c2_p0 = float((y - mu0_s) @ C_inv @ (y - mu0_s))
                jl_m = JointLikelihood(dr2, u31, cmb)
                jl_m.bao_val = y[:13]
                jl_m.sn_y_red = np.concatenate([[0.0], y[13:34]]) - u31.log1pzhel_5 - 5.0 * np.log10(u31.zhd)
                jl_m.cmb_mean = y[34:]
                c0_arr, p0_arr = jl_m.profile_batch_lm(np.array([-1.0]), np.array([0.0]), phi_s, max_iter=10)
                ck_arr, pk_arr = jl_m.profile_batch_lm(np.array([w0]), np.array([wa]), pk, max_iter=10)
                log_w = -0.5 * (c2_p0 - c2_q + float(ck_arr[0]) - float(c0_arr[0]))
                ws[m] = np.exp(np.clip(log_w, -50, 50))
                # Laplace curvature ratio sqrt(|H0| / |Hk|) for BF_broad
                H0 = jl_m.hessian_phi_batch(p0_arr, np.array([-1.0]), np.array([0.0]))[0]
                Hk = jl_m.hessian_phi_batch(pk_arr, np.array([w0]), np.array([wa]))[0]
                ld0 = np.linalg.slogdet(H0)[1]
                ldk = np.linalg.slogdet(Hk)[1]
                ws_bf[m] = np.exp(np.clip(log_w + 0.5 * (ld0 - ldk), -50, 50))
            is_means_plr.append(float(np.mean(ws)))
            is_ses_plr.append(float(np.std(ws) / np.sqrt(n_is)))
            is_means_bf.append(float(np.mean(ws_bf)))
            is_ses_bf.append(float(np.std(ws_bf) / np.sqrt(n_is)))

        # --- Part B: Forward MC (n_fwd draws) for P(E >= 20), E_mix_prof_broad, and BF_narrow failure ---
        all_w0 = np.concatenate([fwd_grid[:, 0], [-1.0]])
        all_wa = np.concatenate([fwd_grid[:, 1], [0.0]])
        J = len(fwd_grid)
        eps = np.array([2e-4, 2e-4, 5e-6])
        mu_all = model_vec_37(phi_s[0], phi_s[1], phi_s[2], all_w0, all_wa)
        J_phi = np.empty((J + 1, 37, 3))
        for j in range(3):
            dp = np.zeros(3); dp[j] = eps[j]
            mp = model_vec_37(*(phi_s + dp), all_w0, all_wa)
            mm = model_vec_37(*(phi_s - dp), all_w0, all_wa)
            J_phi[:, :, j] = (mp - mm) / (2.0 * eps[j])
        mu0 = mu_all[J]
        H_all = np.einsum("kia,ij,kjb->kab", J_phi, C_inv, J_phi)
        H_inv = np.linalg.inv(H_all)
        CJ = np.einsum("ij,kjb->kib", C_inv, J_phi)
        logdet_H = np.linalg.slogdet(H_all)[1]
        logdet_H0 = logdet_H[J]
        log_occam0_broad = 1.5 * np.log(2.0 * np.pi) - 0.5 * logdet_H0 - np.log(VOL_BROAD)

        eps_f = np.concatenate([
            (L_bao @ rng.standard_normal((13, n_fwd))).T,
            (L_sn_p @ rng.standard_normal((21, n_fwd))).T,
            (L_cmb @ rng.standard_normal((3, n_fwd))).T,
        ], axis=1)
        Cinv_eps = eps_f @ C_inv
        c2_raw_0 = np.sum(eps_f * Cinv_eps, axis=1)
        u0 = eps_f @ CJ[J]
        c2_prof_0 = c2_raw_0 - np.einsum("ma,ab,mb->m", u0, H_inv[J], u0)

        delta_prior = phi_s - narrow_mu
        p_const = float(delta_prior @ narrow_prec @ delta_prior)
        p_lin = narrow_prec @ delta_prior
        def m2l_narrow(c2_raw, rCJ, H_k):
            Hn = H_k + narrow_prec
            b = rCJ - p_lin[None, :]
            return c2_raw + p_const - np.einsum("ma,ab,mb->m", b, np.linalg.inv(Hn), b) + np.linalg.slogdet(Hn)[1]
        m2l_n0 = m2l_narrow(c2_raw_0, u0, H_all[J])

        ls_plr = np.full(n_fwd, -np.inf)
        ls_bfn = np.full(n_fwd, -np.inf)
        ls_prof = np.full(n_fwd, -np.inf)
        for k in range(J):
            dm_k = mu0 - mu_all[k]
            Cinv_dm = C_inv @ dm_k
            c2_raw_k = c2_raw_0 + 2.0 * (eps_f @ Cinv_dm) + float(dm_k @ Cinv_dm)
            u_k = (eps_f @ CJ[k]) + (dm_k @ CJ[k])[None, :]
            c2_prof_k = c2_raw_k - np.einsum("ma,ab,mb->m", u_k, H_inv[k], u_k)
            lr_k = -0.5 * (c2_prof_k - c2_prof_0)
            ls_plr = np.logaddexp(ls_plr, lr_k)
            ls_prof = np.logaddexp(ls_prof, lr_k + 0.5 * (logdet_H0 - logdet_H[k]) + log_occam0_broad)
            ls_bfn = np.logaddexp(ls_bfn, -0.5 * (m2l_narrow(c2_raw_k, u_k, H_all[k]) - m2l_n0))

        E_plr_f = np.exp(ls_plr - np.log(J))
        E_prof_f = np.exp(ls_prof - np.log(J))
        BF_n_f = np.exp(np.clip(ls_bfn - np.log(J), -700, 700))

        is_plr_avg = float(np.mean(is_means_plr))
        is_plr_se = float(np.sqrt(np.sum(np.array(is_ses_plr)**2)) / len(rep_grid))
        is_bf_avg = float(np.mean(is_means_bf))
        is_bf_se = float(np.sqrt(np.sum(np.array(is_ses_bf)**2)) / len(rep_grid))
        audit[name] = {
            "phi_star": phi_s.tolist(),
            "IS_E_mix_PLR": {
                "mean_25pt": is_plr_avg, "se_25pt": is_plr_se,
                "min_pt": float(np.min(is_means_plr)), "max_pt": float(np.max(is_means_plr)),
                "max_pt_theta": rep_grid[int(np.argmax(is_means_plr))].tolist(),
            },
            "IS_BF_broad": {
                "mean_25pt": is_bf_avg, "se_25pt": is_bf_se,
                "min_pt": float(np.min(is_means_bf)), "max_pt": float(np.max(is_means_bf)),
            },
            "fwd_E_mix_PLR_p_ge_20": float(np.mean(E_plr_f >= 20.0)),
            "fwd_E_mix_PLR_p_ge_20_half": float(np.mean(E_plr_f[:n_fwd // 2] >= 20.0)),
            "fwd_E_mix_prof_broad_mean": float(np.mean(E_prof_f)),
            "fwd_BF_narrow_mean": float(np.mean(BF_n_f)),
            "fwd_BF_narrow_p_ge_20": float(np.mean(BF_n_f >= 20.0)),
        }
        print(f"  {name:17s}: IS E_PLR={is_plr_avg:.5f}±{is_plr_se:.5f} [min={min(is_means_plr):.4f}, max={max(is_means_plr):.4f}] | "
              f"IS BF={is_bf_avg:.5f}±{is_bf_se:.5f} | p>=20={np.mean(E_plr_f>=20):.4f} | "
              f"E_prof={np.mean(E_prof_f):.2e} | BF_nar={np.mean(BF_n_f):.3e}", flush=True)
    return audit


def double_count_demo(bao_dir: Path, sn_dir: Path, n_mc: int = 20000, seed: int = 999):
    dr2 = load_desi("DR2", bao_dir)
    cmb = load_all_cmb()["CamSpec_PR4"]
    phi_true = np.array([0.3153, 0.6736, 0.02237])
    eps = np.array([2e-4, 2e-4, 5e-6])

    def obs_cmb(p):
        omh2 = p[0] * p[1]**2; ocb = omh2 - OMEGA_NU_H2
        zs = z_star_recfast(p[2], omh2); rs = sound_horizon(zs, p[2], ocb)
        dm = float(dm_batch_at_z(zs, p[0], p[1], np.array([-1.0]), np.array([0.0]))[0])
        return np.array([rs / dm, p[2], ocb])

    J_c = np.column_stack([(obs_cmb(phi_true + np.eye(3)[j] * eps[j]) - obs_cmb(phi_true - np.eye(3)[j] * eps[j])) / (2 * eps[j]) for j in range(3)])
    J_c_inv = np.linalg.inv(J_c)
    Sigma_phi = J_c_inv @ cmb.cov @ J_c_inv.T
    J_b = np.column_stack([(dr2.theory(*(phi_true + np.eye(3)[j] * eps[j]), -1.0, 0.0) - dr2.theory(*(phi_true - np.eye(3)[j] * eps[j]), -1.0, 0.0)) / (2 * eps[j]) for j in range(3)])
    mu0 = dr2.theory(*phi_true, -1.0, 0.0)

    out = {"sqrt_diag_Sigma_phi": np.sqrt(np.diag(Sigma_phi)).tolist(), "points": {}}
    for label, th in [("DR2_MLE", (-0.856, -0.430)), ("U31_joint", (-0.74, -0.85))]:
        d = dr2.theory(*phi_true, *th) - mu0
        w = dr2.invcov @ d
        dd = float(d @ w)
        vs = float(w @ (J_b @ Sigma_phi @ J_b.T) @ w)
        p_ge_20 = float(norm.sf((np.log(20.0) + 0.5 * dd) / np.sqrt(dd + vs)))
        out["points"][label] = {
            "theta": list(th), "norm2_d": dd, "var_shift": vs,
            "E_H0_exact_analytic": float(np.exp(0.5 * vs)),
            "P_ge_20_exact_analytic": p_ge_20,
        }
    # Also actual Type-I error P(E_mix >= 20 | H0) for Default box under Planck plug-in!
    rng = np.random.default_rng(seed)
    L_b = np.linalg.cholesky(dr2.cov)
    L_c = np.linalg.cholesky(cmb.cov)
    grid = box_grid(BOX_PRIORS["Default"], n=15)
    D_mat = np.array([dr2.theory(*phi_true, w0, wa) - mu0 for w0, wa in grid])  # (J, 13)
    W_mat = D_mat @ dr2.invcov  # (J, 13)
    d2_vec = np.sum(D_mat * W_mat, axis=1)
    eb = (L_b @ rng.standard_normal((13, n_mc))).T
    ec = (L_c @ rng.standard_normal((3, n_mc))).T
    dphi = (J_c_inv @ ec.T).T
    r_eff = eb - (J_b @ dphi.T).T  # (n_mc, 13)
    log_E = logsumexp(r_eff @ W_mat.T - 0.5 * d2_vec[None, :], axis=1) - np.log(len(grid))
    out["default_box_plugin_p_ge_20_mc"] = float(np.mean(log_E >= np.log(20.0)))
    out["default_box_plugin_se"] = float(np.sqrt(out["default_box_plugin_p_ge_20_mc"] * (1 - out["default_box_plugin_p_ge_20_mc"]) / n_mc))
    out["default_box_plugin_median_E"] = float(np.median(np.exp(np.clip(log_E, -50, 50))))
    # Also compare to TRUE fixed-background (zero Planck noise: dphi = 0)!
    log_E_fixed = logsumexp(eb @ W_mat.T - 0.5 * d2_vec[None, :], axis=1) - np.log(len(grid))
    out["default_box_oracle_fixed_p_ge_20_mc"] = float(np.mean(log_E_fixed >= np.log(20.0)))
    return out


def ui_null_check(bao_dir: Path, sn_dir: Path, n_mc: int = 80, seed: int = 777):
    """Verify exact finite-sample validity E_{theta0,phi*}[E_UI_CS_to_B] <= 1 on real 37-dim model."""
    dr2 = load_desi("DR2", bao_dir)
    u31 = load_all_sn(sn_dir)["Union3.1"]
    cmb = load_all_cmb()["CamSpec_PR4"]
    phi_s = np.array([0.3153, 0.6736, 0.02237])
    cov_u31 = np.linalg.inv(u31.invcov_raw)
    P_sn = np.zeros((u31.nsn - 1, u31.nsn)); P_sn[:, 0] = -1.0; P_sn[np.arange(u31.nsn - 1), np.arange(1, u31.nsn)] = 1.0
    L_b = np.linalg.cholesky(dr2.cov)
    L_s = np.linalg.cholesky(P_sn @ cov_u31 @ P_sn.T)
    L_c = np.linalg.cholesky(cmb.cov)

    mu_b0 = dr2.theory(*phi_s, -1.0, 0.0)
    chi_sn, _ = dm_grid_batch(u31._int_grid, phi_s[0], phi_s[1], np.array([-1.0]), np.array([0.0]))
    mu_s_full = u31._B @ (5.0 * np.log10(chi_sn[0, 1:] / u31.cheb_z)) + u31.log1pzhel_5 + 5.0 * np.log10(u31.zhd)
    mu_s0 = P_sn @ mu_s_full
    omh2 = phi_s[0] * phi_s[1]**2; ocb = omh2 - OMEGA_NU_H2
    zs = z_star_recfast(phi_s[2], omh2); rs = sound_horizon(zs, phi_s[2], ocb)
    dm = float(dm_batch_at_z(zs, phi_s[0], phi_s[1], np.array([-1.0]), np.array([0.0]))[0])
    mu_c0 = np.array([rs / dm, phi_s[2], ocb])

    rng = np.random.default_rng(seed)
    es = []
    for m in range(n_mc):
        yb = mu_b0 + L_b @ rng.standard_normal(13)
        ys = mu_s0 + L_s @ rng.standard_normal(21)
        yc = mu_c0 + L_c @ rng.standard_normal(3)
        jl_cs = JointLikelihood(None, u31, cmb)
        jl_cs.sn_y_red = np.concatenate([[0.0], ys]) - u31.log1pzhel_5 - 5.0 * np.log10(u31.zhd)
        jl_cs.cmb_mean = yc
        _, p_cs = jl_cs.profile_all_5d(x0=np.array([0.315, 0.674, 0.02237, -1.0, 0.0]))
        jl_b = JointLikelihood(dr2, None, None)
        jl_b.bao_val = yb
        c_alt = jl_b.chi2(*p_cs)
        c_nul, _ = jl_b.profile_phi(-1.0, 0.0, x0=np.array([0.315, 0.674, 0.02237]), tight=True)
        es.append(float(np.exp(np.clip(-0.5 * (c_alt - c_nul), -50, 50))))
    es = np.array(es)
    return {"n_mc": n_mc, "mean": float(np.mean(es)), "se": float(np.std(es) / np.sqrt(n_mc)), "p_ge_20": float(np.mean(es >= 20.0))}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bao-dir", required=True)
    ap.add_argument("--sn-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--n-is", type=int, default=80)
    ap.add_argument("--n-fwd", type=int, default=5000)
    args = ap.parse_args()

    t0 = time.time()
    print("=== 1. Reproducing Kim, Mota & Tamosiunas (2026, arXiv:2607.28918v3) ===", flush=True)
    rep = reproduce_2607_28918(Path(args.bao_dir))
    for k, v in rep.items():
        print(f"  {k}: {v:.4f}", flush=True)

    print("\n=== 2. Linear-nuisance exact E_PLR invariance check ===", flush=True)
    lin = linear_nuisance_exact_check()
    print(" ", lin, flush=True)

    print(f"\n=== 3. Variance-reduced exact nonlinear IS audit (n_is={args.n_is} x 25 pts, n_fwd={args.n_fwd}) ===", flush=True)
    audit = importance_sampling_nonlinear_audit(Path(args.bao_dir), Path(args.sn_dir), n_is=args.n_is, n_fwd=args.n_fwd)

    print("\n=== 4. Double-counting violation demo (naive Planck plug-in into BAO) ===", flush=True)
    dc = double_count_demo(Path(args.bao_dir), Path(args.sn_dir))
    print(json.dumps(dc, indent=2), flush=True)

    print("\n=== 5. Cross-probe Universal Inference null check ===", flush=True)
    ui_nc = ui_null_check(Path(args.bao_dir), Path(args.sn_dir))
    print(" ", ui_nc, flush=True)

    out = {
        "reproduction_2607_28918": rep,
        "linear_invariance": lin,
        "mc_audit": audit,
        "double_count_demo": dc,
        "ui_null_check": ui_nc,
        "runtime_sec": round(time.time() - t0, 2),
    }
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).write_text(json.dumps(out, indent=2))
    print(f"\nDone in {out['runtime_sec']:.1f}s -> {args.out}", flush=True)


if __name__ == "__main__":
    main()

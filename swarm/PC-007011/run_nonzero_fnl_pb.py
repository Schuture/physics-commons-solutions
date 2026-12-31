#!/usr/bin/env python3
"""
Genuine nonzero-f_NL 3D FastPM PNG mock suites for PC-007011:
  - Local PNG suite:       true f_NL^loc = +50  (local phi_NG + b_phi, b_{phi*delta})
  - Equilateral PNG suite: true f_NL^eq  = +500 (Scoccimarro+2012 equilateral phi_NG)

Unlike the shared Gaussian-IC (f_NL = 0) baseline suite in `run_pb_analysis.py`,
the local and equilateral mock suites generated here have DISTINCT, genuine
primordial non-Gaussian initial conditions (and local scale-dependent bias).

For each shape:
  1. Computes model derivatives D(theta_true), D_fnl(0), and exact paired signal
     shift Delta_mu = E[d_model(f_true) - d_model(0)] via `n_der` paired 2LPT seeds.
  2. Estimates the model covariance C(theta_true) from `n_cov` matched 2LPT +
     Gaussian noise realizations AT f_NL = f_NL_true.
  3. Generates `n_mock` paired FastPM(N_pm, 10 steps) biased-tracer boxes AT
     f_NL = f_NL_true (null, grav, gb3, gb3_poiss with `n_poiss` Poisson draws
     minus `n_poiss` paired Gaussian control draws per box).
  4. Evaluates:
     (a) Full matched vs asymmetric P(k_P)+B(k_B) cut selection, threshold sweep,
         and 5000-resample bootstrap at theta_true under the 8-parameter model
         with the two standard stochastic bispectrum terms (A_shot0/nbar^2 and
         B_shot*(P_det(k1)+P_det(k2)+P_det(k3))/nbar) and flat priors on
         (f_NL, A_shot0, B_shot) (plus 6-param no-B_stoch ablation).
     (b) Direct nonlinear 8-parameter profile-likelihood signal recovery starting
         from f_NL = 0 (exact cubic Hermite model in f_NL reproducing mu and dmu/df
         at both 0 and f_NL_true identically, plus linear nuisance marginalization)
         comparing FLAT f_NL prior vs Andrews et al. (2026) Gaussian f_NL prior
         (N(0, 100^2) local, N(0, 1000^2) equilateral) directly on the injected
         nonzero-f_NL mocks!

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    python3 run_nonzero_fnl_pb.py --ng 64 --npm 96 --k-ic 0.195 \
      --n-der 32 --n-cov 640 --n-mock 64 --n-poiss 16 --workers 2
"""
import argparse
import json
import math
import os
import time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.optimize import minimize_scalar

from sim_fastpm import Cosmology
from field_model import ForwardModel2LPT
from run_pb_analysis import (
    _worker_init, _setup_grids, measure_summary,
    build_fastpm_grav_and_gb3_k, analyze_prior_suite, build_bstoch_templates,
)


def _nz_der_worker(cfg):
    seeds = cfg["seeds"]
    shape, f_true, df_step = cfg["shape"], cfg["f_true"], cfg["df_step"]
    N_g, L, z, k_ic, oc_kcut, nbar = cfg["N_g"], cfg["L"], cfg["z"], cfg["k_ic"], cfg["oc_kcut"], cfg["nbar"]
    b1L, b2L, bK2L, b_nab = cfg["b_fid"]
    steps_b = cfg["steps_b"]
    P_eps_fid = 1.0 / nbar; dV = (L / N_g)**3
    cosmo = Cosmology()
    pk_setup, b_setup, _ = _setup_grids(N_g, L, cfg["k_edges_P"], cfg["k_edges_B"], cfg["k_edges_OC"])
    fm = ForwardModel2LPT(N_g, L, cosmo, z=z, shape=shape, k_ic=k_ic)
    n_tot = len(pk_setup["k_centers"]) + len(b_setup["tris"]) + 2 * len(pk_setup["oc_centers"])

    def ev(dk):
        pv, bv, ov = measure_summary(dk, N_g, L, pk_setup, b_setup, oc_k_cut=oc_kcut)
        return np.concatenate([pv, bv, ov])

    D_true = np.zeros((6, n_tot))
    d0_fnl = np.zeros(n_tot)
    dmu_true = np.zeros(n_tot)

    for s in seeds:
        x_wn = np.random.default_rng(510000 + (0 if shape == "local" else 50000) + s).standard_normal((N_g, N_g, N_g))
        eps_k = np.fft.rfftn(np.random.default_rng(520000 + (0 if shape == "local" else 50000) + s).normal(0.0, math.sqrt(P_eps_fid / dV), (N_g, N_g, N_g)))
        eps_k[0, 0, 0] = 0.0

        # At f_NL = 0 (for Hermite curve from 0 -> f_true)
        ops_0 = fm.forward_operators(x_wn, 0.0)
        v_0 = ev(fm.combine_delta_and_coeffs(ops_0, 0.0, b1L, b2L, bK2L, b_nab) + eps_k)
        vp0 = ev(fm.combine_delta_and_coeffs(fm.forward_operators(x_wn, +df_step), +df_step, b1L, b2L, bK2L, b_nab) + eps_k)
        vm0 = ev(fm.combine_delta_and_coeffs(fm.forward_operators(x_wn, -df_step), -df_step, b1L, b2L, bK2L, b_nab) + eps_k)
        d0_fnl += (vp0 - vm0) / (2.0 * df_step)

        # At f_NL = f_true
        ops_t = fm.forward_operators(x_wn, f_true)
        dt_clean = fm.combine_delta_and_coeffs(ops_t, f_true, b1L, b2L, bK2L, b_nab)
        v_t = ev(dt_clean + eps_k)
        dmu_true += (v_t - v_0)

        vpt = ev(fm.combine_delta_and_coeffs(fm.forward_operators(x_wn, f_true + df_step), f_true + df_step, b1L, b2L, bK2L, b_nab) + eps_k)
        vmt = ev(fm.combine_delta_and_coeffs(fm.forward_operators(x_wn, f_true - df_step), f_true - df_step, b1L, b2L, bK2L, b_nab) + eps_k)
        D_true[0] += (vpt - vmt) / (2.0 * df_step)

        for ip, (db1, db2, dbk, dbn) in enumerate([
            (steps_b[0], 0, 0, 0),
            (0, steps_b[1], 0, 0),
            (0, 0, steps_b[2], 0),
            (0, 0, 0, steps_b[3]),
        ], start=1):
            dp = fm.combine_delta_and_coeffs(ops_t, f_true, b1L+db1, b2L+db2, bK2L+dbk, b_nab+dbn) + eps_k
            dm = fm.combine_delta_and_coeffs(ops_t, f_true, b1L-db1, b2L-db2, bK2L-dbk, b_nab-dbn) + eps_k
            D_true[ip] += (ev(dp) - ev(dm)) / (2.0 * steps_b[ip - 1])

        h_e = steps_b[4]
        dp = dt_clean + eps_k * math.exp(0.5 * h_e)
        dm = dt_clean + eps_k * math.exp(-0.5 * h_e)
        D_true[5] += (ev(dp) - ev(dm)) / (2.0 * h_e)

    return D_true, d0_fnl, dmu_true


def _nz_cov_worker(cfg):
    seeds = cfg["seeds"]
    shape, f_true = cfg["shape"], cfg["f_true"]
    N_g, L, z, k_ic, oc_kcut, nbar = cfg["N_g"], cfg["L"], cfg["z"], cfg["k_ic"], cfg["oc_kcut"], cfg["nbar"]
    b1L, b2L, bK2L, b_nab = cfg["b_fid"]
    P_eps_fid = 1.0 / nbar; dV = (L / N_g)**3
    cosmo = Cosmology()
    pk_setup, b_setup, _ = _setup_grids(N_g, L, cfg["k_edges_P"], cfg["k_edges_B"], cfg["k_edges_OC"])
    fm = ForwardModel2LPT(N_g, L, cosmo, z=z, shape=shape, k_ic=k_ic)
    n_tot = len(pk_setup["k_centers"]) + len(b_setup["tris"]) + 2 * len(pk_setup["oc_centers"])
    off = 0 if shape == "local" else 100000
    out = np.empty((len(seeds), n_tot), dtype=np.float64)
    for i, s in enumerate(seeds):
        x_wn = np.random.default_rng(600000 + off + s).standard_normal((N_g, N_g, N_g))
        eps_k = np.fft.rfftn(np.random.default_rng(650000 + off + s).normal(0.0, math.sqrt(P_eps_fid / dV), (N_g, N_g, N_g)))
        eps_k[0, 0, 0] = 0.0
        ops = fm.forward_operators(x_wn, f_true)
        d = fm.combine_delta_and_coeffs(ops, f_true, b1L, b2L, bK2L, b_nab) + eps_k
        pv, bv, ov = measure_summary(d, N_g, L, pk_setup, b_setup, oc_k_cut=oc_kcut)
        out[i] = np.concatenate([pv, bv, ov])
    return out


def _nz_mock_worker(cfg):
    seeds = cfg["seeds"]
    shape, f_true = cfg["shape"], cfg["f_true"]
    N_g, N_pm, L, z, k_ic, oc_kcut, nbar = (
        cfg["N_g"], cfg["N_pm"], cfg["L"], cfg["z"], cfg["k_ic"], cfg["oc_kcut"], cfg["nbar"]
    )
    b1L, b2L, bK2L, b_nab = cfg["b_fid"]
    b3L_t, b_dK2L_t = cfg["b_cub"]
    n_steps, n_poiss = cfg["n_steps"], cfg["n_poiss"]
    P_eps_fid = 1.0 / nbar; dV = (L / N_g)**3
    cosmo = Cosmology()
    pk_setup, b_setup, deconv_g = _setup_grids(N_g, L, cfg["k_edges_P"], cfg["k_edges_B"], cfg["k_edges_OC"])
    fm = ForwardModel2LPT(N_g, L, cosmo, z=z, shape=shape, k_ic=k_ic)
    n_tot = len(pk_setup["k_centers"]) + len(b_setup["tris"]) + 2 * len(pk_setup["oc_centers"])
    off = 0 if shape == "local" else 200000

    def ev(dk):
        pv, bv, ov = measure_summary(dk, N_g, L, pk_setup, b_setup, oc_k_cut=oc_kcut)
        return np.concatenate([pv, bv, ov])

    m = len(seeds)
    v_null = np.empty((m, n_tot), dtype=np.float64)
    d_grav = np.empty((m, n_tot), dtype=np.float64)
    d_gb3 = np.empty((m, n_tot), dtype=np.float64)
    d_poiss = np.empty((m, n_tot), dtype=np.float64)

    for i, s in enumerate(seeds):
        x_wn = np.random.default_rng(700000 + off + s).standard_normal((N_g, N_g, N_g))
        eps0 = np.fft.rfftn(np.random.default_rng(710000 + off + s).normal(0.0, math.sqrt(P_eps_fid / dV), (N_g, N_g, N_g)))
        eps0[0, 0, 0] = 0.0

        # Paired 2LPT control AT f_NL = f_true
        ops_t = fm.forward_operators(x_wn, f_true)
        d_ctrl_clean = fm.combine_delta_and_coeffs(ops_t, f_true, b1L, b2L, bK2L, b_nab)
        v_ctrl_0 = ev(d_ctrl_clean + eps0)

        # Independent unpaired null mock AT f_NL = f_true
        x0 = np.random.default_rng(720000 + off + s).standard_normal((N_g, N_g, N_g))
        e0 = np.fft.rfftn(np.random.default_rng(730000 + off + s).normal(0.0, math.sqrt(P_eps_fid / dV), (N_g, N_g, N_g)))
        e0[0, 0, 0] = 0.0
        ops0 = fm.forward_operators(x0, f_true)
        v_null[i] = ev(fm.combine_delta_and_coeffs(ops0, f_true, b1L, b2L, bK2L, b_nab) + e0)

        # Single FastPM(N_pm) run AT f_NL = f_true -> BOTH grav and gb3 clean fields!
        d_grav_clean, d_gb3_clean = build_fastpm_grav_and_gb3_k(
            x_wn, cosmo, N_pm, N_g, L, z, shape, f_true, k_ic,
            b1L, b2L, bK2L, b_nab, b3L_t, b_dK2L_t, n_steps=n_steps, deconv_g=deconv_g,
        )
        d_grav[i] = ev(d_grav_clean + eps0) - v_ctrl_0
        d_gb3[i] = ev(d_gb3_clean + eps0) - v_ctrl_0

        dg_x = np.fft.irfftn(d_gb3_clean, s=(N_g, N_g, N_g), axes=(0, 1, 2))
        lam = np.maximum(1.0 + dg_x, 0.0) * (nbar * dV)
        v_p_acc = np.zeros(n_tot)
        v_c_acc = v_ctrl_0.copy()
        for ip_s in range(n_poiss):
            counts = np.random.default_rng(740000 + off + s * 100 + ip_s).poisson(lam)
            d_2 = np.fft.rfftn(counts / np.mean(counts) - 1.0); d_2[0, 0, 0] = 0.0
            v_p_acc += ev(d_2)
            if ip_s > 0:
                em = np.fft.rfftn(np.random.default_rng(780000 + off + s * 100 + ip_s).normal(0.0, math.sqrt(P_eps_fid / dV), (N_g, N_g, N_g)))
                em[0, 0, 0] = 0.0
                v_c_acc += ev(d_ctrl_clean + em)
        d_poiss[i] = (v_p_acc - v_c_acc) / float(n_poiss)

    return v_null, d_grav, d_gb3, d_poiss


def nonlinear_profile_fit(
    delta_d_from0, C_sub, D_true_sub, d0_fnl_sub, dmu_true_sub, f_true, prior_std
):
    """
    Exact nonlinear MAP/MLE fit of Delta_d = d_true(f_true) - mu(0) (8-parameter
    with A_shot0, B_shot, or 6-parameter without) using the exact cubic Hermite
    curve p(f_NL) along f_NL (matching mu and dmu/df identically at both 0 and
    f_true) plus linear nuisance parameters theta_{1:}. Profiles out all nuisance
    parameters analytically for any candidate f_NL, then minimizes the exact 1D
    profiled chi^2(f_NL) + prior(f_NL) to 1e-12.
    """
    sd = np.sqrt(np.maximum(np.diag(C_sub), 1e-300))
    Ri = np.linalg.inv(C_sub / np.outer(sd, sd))
    y = delta_d_from0 / sd
    dm_w = dmu_true_sub / sd
    d0_w = d0_fnl_sub / sd
    dt_w = D_true_sub[0] / sd
    B = D_true_sub[1:] / sd[None, :]  # (n_nuis, p)

    pinv_nuis = np.diag([0.0 if (not np.isfinite(s) or s > 1e11) else 1.0 / (s**2) for s in prior_std[1:]])
    H_nuis = B @ Ri @ B.T + pinv_nuis
    H_nuis_inv = np.linalg.inv(H_nuis)
    # Effective precision matrix after analytically profiling out nuisance params:
    # Q_eff = Ri - Ri B^T H_nuis^{-1} B Ri
    RiB = Ri @ B.T  # (p, 5)
    Q_eff = Ri - RiB @ H_nuis_inv @ RiB.T

    p0 = 0.0 if (not np.isfinite(prior_std[0]) or prior_std[0] > 1e11) else 1.0 / (prior_std[0]**2)

    def hermite_vec(fnl):
        u = fnl / f_true
        h01 = 3.0 * u * u - 2.0 * u * u * u
        h10 = u * u * u - 2.0 * u * u + u
        h11 = u * u * u - u * u
        return h01 * dm_w + (h10 * f_true) * d0_w + (h11 * f_true) * dt_w

    def obj(fnl):
        r = y - hermite_vec(fnl)
        return float(r @ (Q_eff @ r)) + p0 * (fnl**2)

    bracket = (-3.0 * abs(f_true), 3.0 * abs(f_true))
    res = minimize_scalar(obj, bounds=bracket, method="bounded", options={"xatol": 1e-8})
    f_hat = float(res.x)

    # Local curvature (exact second derivative of profiled objective / 2) at f_hat
    h_fd = max(1e-3 * abs(f_true), 1e-3)
    d2 = (obj(f_hat + h_fd) - 2.0 * obj(f_hat) + obj(f_hat - h_fd)) / (h_fd**2)
    sig_post = math.sqrt(2.0 / max(d2, 1e-30))
    return f_hat, sig_post


def run_nonzero_shape(shape, f_true, df_step, sp_gauss, args, workers):
    k_edges_P = np.array([0.005, 0.012, 0.020, 0.030, 0.042, 0.056, 0.072,
                          0.090, 0.105, 0.120, 0.135, 0.150, 0.165, 0.180,
                          0.195, 0.210, 0.225])
    k_edges_B = np.array([0.005, 0.020, 0.040, 0.060, 0.080, 0.100, 0.120,
                          0.140, 0.160, 0.180])
    k_edges_OC = np.array([0.005, 0.025, 0.050, 0.075, 0.100, 0.120, 0.140])

    b_fid = (1.0, 0.5, -0.3, 0.0); b_cub = (0.8, -0.5)
    steps_b = [0.1, 0.15, 0.15, 0.5, 0.05]
    P_eps_fid = 1.0 / args.nbar
    sfx = f"_{args.tag}" if args.tag else ""
    t_sh = time.time()

    if args.postprocess_only:
        arr = np.load(os.path.join(args.out_dir, f"pb_nonzero{sfx}_arrays_{shape}.npz"))
        D_true = arr["derivs"]
        d0_fnl = arr["d0_fnl"]
        dmu_true = arr["dmu_true"]
        C_emp = arr["C_emp"]
        C_gauss = arr["C_gauss"]
        mu_model_true = arr["mu_model_true"]
        V_cov = arr["V_cov"]
        k_P_c = arr["k_P_c"]; k_B_c = arr["k_B_c"]; k_OC_c = arr["k_OC_c"]
        tris = [tuple(int(v) for v in row) for row in arr["tris"]]
        n_modes_P = arr["n_modes_P"]
        f_true = float(arr["mock_f_nl_true"])
        diffs = {k: arr[f"diff_{k}"] for k in ["null", "grav", "gb3", "gb3_poiss"]}
        nP = len(k_P_c); nB = len(tris); n_tot = D_true.shape[1]
        n_cov = V_cov.shape[0]; n_mock = diffs["gb3_poiss"].shape[0]
        print(f"\n================ POSTPROCESSING NONZERO PNG SUITE: {shape.upper()} (f_NL={f_true:+.0f}, n_cov={n_cov}, n_mock={n_mock}) ================")
    else:
        pk_setup, b_setup, _ = _setup_grids(args.ng, args.L, k_edges_P, k_edges_B, k_edges_OC)
        nP = len(pk_setup["k_centers"]); nB = len(b_setup["tris"]); nOC = 2 * len(pk_setup["oc_centers"])
        n_tot = nP + nB + nOC
        n_cov = args.n_cov; n_mock = args.n_mock

        base_cfg = dict(
            shape=shape, f_true=f_true, df_step=df_step,
            N_g=args.ng, N_pm=args.npm, L=args.L, z=args.z, k_ic=args.k_ic, oc_kcut=args.oc_kcut,
            nbar=args.nbar, b_fid=b_fid, b_cub=b_cub, n_steps=args.n_steps, n_poiss=args.n_poiss,
            steps_b=steps_b, k_edges_P=k_edges_P, k_edges_B=k_edges_B, k_edges_OC=k_edges_OC,
        )

        def split_seeds(n, nw):
            all_s = list(range(n))
            return [all_s[i::nw] for i in range(nw) if all_s[i::nw]]

        print(f"\n================ NONZERO PNG SUITE: {shape.upper()} (f_NL_true = {f_true:+.0f}) ================")
        with ProcessPoolExecutor(max_workers=workers, initializer=_worker_init) as ex:
            t0 = time.time()
            der_res = list(ex.map(_nz_der_worker, [dict(base_cfg, seeds=ch) for ch in split_seeds(args.n_der, workers)]))
            D_true = sum(r[0] for r in der_res) / args.n_der
            d0_fnl = sum(r[1] for r in der_res) / args.n_der
            dmu_true = sum(r[2] for r in der_res) / args.n_der
            print(f"  [1/3] Derivatives at f_NL={f_true:+.0f} ({args.n_der} paired seeds) in {time.time()-t0:.1f}s")

            t0 = time.time()
            cov_res = list(ex.map(_nz_cov_worker, [dict(base_cfg, seeds=ch) for ch in split_seeds(n_cov, workers)]))
            V_cov = np.empty((n_cov, n_tot), dtype=np.float64)
            for ch_idx, arr_ch in enumerate(cov_res):
                V_cov[ch_idx::workers] = arr_ch
            mu_model_true = np.mean(V_cov, axis=0)
            C_emp = np.cov(V_cov, rowvar=False)
            P_mean = mu_model_true[:nP]
            C_gauss = np.zeros_like(C_emp)
            for b in range(nP):
                C_gauss[b, b] = 2.0 * (P_mean[b]**2) / pk_setup["n_modes"][b]
            Pk_B = np.interp(b_setup["k_centers"], pk_setup["k_centers"], P_mean)
            for idx, (i, j, l) in enumerate(b_setup["tris"]):
                nt_true = b_setup["ntri_scaled"][idx] * (args.ng**6)
                C_gauss[nP + idx, nP + idx] = (args.L**3) * Pk_B[i] * Pk_B[j] * Pk_B[l] * b_setup["sym_fac"][idx] / nt_true
            for b in range(nOC):
                C_gauss[nP + nB + b, nP + nB + b] = C_emp[nP + nB + b, nP + nB + b]
            print(f"  [2/3] Covariance at f_NL={f_true:+.0f} ({n_cov} 2LPT mocks) in {time.time()-t0:.1f}s")

            t0 = time.time()
            mock_res = list(ex.map(_nz_mock_worker, [dict(base_cfg, seeds=ch) for ch in split_seeds(n_mock, workers)]))
            v_null = np.empty((n_mock, n_tot), dtype=np.float64)
            diff_grav = np.empty((n_mock, n_tot), dtype=np.float64)
            diff_gb3 = np.empty((n_mock, n_tot), dtype=np.float64)
            diff_poiss = np.empty((n_mock, n_tot), dtype=np.float64)
            for ch_idx, (vn, dg, db, dp) in enumerate(mock_res):
                v_null[ch_idx::workers] = vn
                diff_grav[ch_idx::workers] = dg
                diff_gb3[ch_idx::workers] = db
                diff_poiss[ch_idx::workers] = dp
            diffs = dict(
                null=v_null - mu_model_true[None, :],
                grav=diff_grav,
                gb3=diff_gb3,
                gb3_poiss=diff_poiss,
            )
            print(f"  [3/3] Nonzero-f_NL FastPM mocks ({n_mock} boxes, {args.n_poiss} Poiss+Gauss draws/box) in {time.time()-t0:.1f}s")
        k_P_c = pk_setup["k_centers"]; k_B_c = b_setup["k_centers"]; k_OC_c = pk_setup["oc_centers"]
        tris = b_setup["tris"]; n_modes_P = pk_setup["n_modes"]

    kP_grid = [0.06, 0.08, 0.10, 0.12, 0.14, 0.16, 0.18, 0.20]
    kB_grid = [0.06, 0.08, 0.10, 0.12, 0.14, 0.16, 0.18]
    t_A0, t_B1 = build_bstoch_templates(mu_model_true, args.nbar, k_P_c, k_B_c, tris, n_tot, mode="P_det")
    D_true_8 = np.vstack([D_true, t_A0[None, :], t_B1[None, :]])
    prior_flat8 = np.array([1e12, 1e12, 3.0, 3.0, 5.0, 1e12, 1e12, 1e12])
    prior_gauss8 = np.array([sp_gauss, 1e12, 3.0, 3.0, 5.0, 1e12, 1e12, 1e12])
    prior_flat6 = prior_flat8[:6].copy()

    flat8_res = analyze_prior_suite(
        shape, D_true_8, C_emp, C_gauss, diffs, prior_flat8,
        k_P_c, k_B_c, k_OC_c, tris, n_cov, n_mock, kP_grid, kB_grid, args.oc_kcut,
    )
    nobstoch6_res = analyze_prior_suite(
        shape, D_true, C_emp, C_gauss, diffs, prior_flat6,
        k_P_c, k_B_c, k_OC_c, tris, n_cov, n_mock, kP_grid, kB_grid, args.oc_kcut,
    )

    # Direct nonlinear signal-recovery test from f_NL = 0 for key cuts (8-param model: flat vs Andrews+2026 Gaussian f_NL prior)
    def get_idx(kP, kB=None):
        idx = [b for b in range(nP) if k_P_c[b] <= kP + 1e-6]
        if kB is not None:
            for ti, (i, j, l) in enumerate(tris):
                if k_B_c[l] <= kB + 1e-6:
                    idx.append(nP + ti)
        return np.array(idx, dtype=int)

    key_cuts = [
        ("0.08_0.08", 0.08, 0.08),
        ("0.10_0.10", 0.10, 0.10),
        ("0.12_0.12", 0.12, 0.12),
        ("0.14_0.14", 0.14, 0.14),
        ("0.16_0.16", 0.16, 0.16),
        ("0.18_0.18", 0.18, 0.18),
        ("0.20_0.08", 0.20, 0.08),
        ("0.20_0.10", 0.20, 0.10),
        ("0.20_0.12", 0.20, 0.12),
        ("0.20_0.14", 0.20, 0.14),
        ("0.20_0.16", 0.20, 0.16),
        ("0.20_0.18", 0.20, 0.18),
    ]
    signal_recovery = {}
    for key, kP, kB in key_cuts:
        idx = get_idx(kP, kB)
        hf = (n_cov - 1.0) / (n_cov - len(idx) - 2.0)
        C_sub = (C_emp * hf)[np.ix_(idx, idx)]
        D_sub = D_true_8[:, idx]
        d0_sub = d0_fnl[idx]
        dmu_sub = dmu_true[idx]
        rec_k = {}
        for pname, pr in [("flat", prior_flat8), ("gauss", prior_gauss8)]:
            rec_p = {}
            f_ex, sig_ex = nonlinear_profile_fit(dmu_sub, C_sub, D_sub, d0_sub, dmu_sub, f_true, pr)
            rec_p["exact_model"] = dict(
                f_hat_on_mean=f_ex, sig=sig_ex, recovery_frac=f_ex / f_true,
                bias=f_ex - f_true, bias_over_sig=(f_ex - f_true) / sig_ex,
            )
            for mt in ["null", "grav", "gb3", "gb3_poiss"]:
                dm_mean = np.mean(diffs[mt], axis=0)[idx] + dmu_sub
                f_hat, sig_p = nonlinear_profile_fit(dm_mean, C_sub, D_sub, d0_sub, dmu_sub, f_true, pr)
                f_boxes = np.array([
                    nonlinear_profile_fit(diffs[mt][s, idx] + dmu_sub, C_sub, D_sub, d0_sub, dmu_sub, f_true, pr)[0]
                    for s in range(n_mock)
                ])
                f_box_mean = float(np.mean(f_boxes))
                f_box_se = float(np.std(f_boxes, ddof=1) / math.sqrt(n_mock))
                bias_mean = f_hat - f_true
                rec_p[mt] = dict(
                    f_hat_on_mean=f_hat,
                    f_hat_box_mean=f_box_mean,
                    f_hat_se=f_box_se,
                    sig=sig_p,
                    recovery_frac=f_hat / f_true,
                    bias=bias_mean,
                    bias_over_sig=bias_mean / sig_p,
                    bias_over_sig_se=f_box_se / sig_p,
                )
            rec_k[pname] = rec_p
        signal_recovery[key] = rec_k

    out = dict(
        shape=shape,
        mock_f_nl_true=f_true,
        distinct_nonzero_png_mocks=True,
        primary_fnl_prior="flat",
        primary_bstoch_model="A_shot0/nbar^2 + B_shot*(P_det(k1)+P_det(k2)+P_det(k3))/nbar (flat priors)",
        L=args.L, z=args.z, N_g=args.ng, N_pm=args.npm, nbar=args.nbar, P_eps=P_eps_fid,
        b_true=dict(b1L=b_fid[0], b2L=b_fid[1], bK2L=b_fid[2], b_nab=b_fid[3],
                    b3L=b_cub[0], b_dK2L=b_cub[1], b_psi=0.0),
        par_names=["f_NL", "b1L", "b2L", "bK2L", "b_nab", "ln_Peps", "A_shot0", "B_shot"],
        prior_std=prior_flat8.tolist(),
        prior_std_gauss_ablation=prior_gauss8.tolist(),
        prior_std_no_bstoch=prior_flat6.tolist(),
        n_der=args.n_der, n_cov=n_cov, n_mock=n_mock, n_poiss_sub=args.n_poiss,
        kP_grid=kP_grid, kB_grid=kB_grid,
        **flat8_res,
        no_bstoch_ablation=nobstoch6_res,
        signal_recovery_from_zero=signal_recovery,
        dt_s=time.time() - t_sh,
    )
    os.makedirs(args.out_dir, exist_ok=True)
    with open(os.path.join(args.out_dir, f"pb_nonzero{sfx}_results_{shape}.json"), "w") as f:
        json.dump(out, f, indent=2)
    if not args.postprocess_only:
        np.savez_compressed(
            os.path.join(args.out_dir, f"pb_nonzero{sfx}_arrays_{shape}.npz"),
            derivs=D_true, derivs_8param=D_true_8, t_Ashot0=t_A0, t_Bshot=t_B1,
            d0_fnl=d0_fnl, dmu_true=dmu_true,
            C_emp=C_emp, C_gauss=C_gauss, mu_model_true=mu_model_true, V_cov=V_cov,
            k_P_c=k_P_c, k_B_c=k_B_c, k_OC_c=k_OC_c,
            tris=np.array(tris), n_modes_P=n_modes_P,
            mock_f_nl_true=np.array(f_true),
            **{f"diff_{k}": v for k, v in diffs.items()},
        )
    print(f"\n  --- Summary [{shape}, true f_NL={f_true:+.0f}] (8-param flat, {out['dt_s']:.1f}s) ---")
    for mt in ["grav", "gb3", "gb3_poiss"]:
        bc = flat8_res["best_cuts"][f"{mt}_0.25"]
        bt = flat8_res["bootstrap"][mt]["0.25"]
        print(f"  {mt:10s} (|b/s|<=0.25): UNCON eq={bc['matched']}({bc['matched_sig']:.1f}) vs as={bc['asym']}({bc['asym_sig']:.1f}) rat={bc['ratio']:.3f} "
              f"(boot 68%=[{bt['q16']:.3f},{bt['q84']:.3f}]) | MONO eq={bc['mono_matched']}({bc['mono_matched_sig']:.1f}) vs as={bc['mono_asym']}({bc['mono_asym_sig']:.1f}) rat={bc['mono_ratio']:.3f}")
    bc6 = nobstoch6_res["best_cuts"]["gb3_poiss_0.25"]
    print(f"  [No-B_stoch 6p gb3_poiss]: eq={bc6['matched']}({bc6['matched_sig']:.1f}) vs as={bc6['asym']}({bc6['asym_sig']:.1f}) rat={bc6['ratio']:.3f}")
    print("  Signal recovery from f_NL=0 (8-param gb3_poiss, flat vs Gauss prior):")
    for key in ["0.08_0.08", "0.10_0.10", "0.14_0.14", "0.18_0.18", "0.20_0.18"]:
        rf = signal_recovery[key]["flat"]["gb3_poiss"]
        rg = signal_recovery[key]["gauss"]["gb3_poiss"]
        re_g = signal_recovery[key]["gauss"]["exact_model"]
        print(f"    {key}: FLAT f_hat={rf['f_hat_on_mean']:+.1f} ({100*rf['recovery_frac']:.1f}%, b/s={rf['bias_over_sig']:+.3f}±{rf['bias_over_sig_se']:.3f}) | "
              f"GAUSS f_hat={rg['f_hat_on_mean']:+.1f} ({100*rg['recovery_frac']:.1f}%, b/s={rg['bias_over_sig']:+.3f}, exact={100*re_g['recovery_frac']:.1f}% b/s={re_g['bias_over_sig']:+.3f})")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--postprocess-only", action="store_true",
                    help="Reload saved pb_nonzero*_arrays_{local,equilateral}.npz and recompute JSON summaries.")
    ap.add_argument("--ng", type=int, default=64)
    ap.add_argument("--npm", type=int, default=96)
    ap.add_argument("--n-steps", type=int, default=10)
    ap.add_argument("--L", type=float, default=1000.0)
    ap.add_argument("--z", type=float, default=0.5)
    ap.add_argument("--k-ic", type=float, default=0.195)
    ap.add_argument("--oc-kcut", type=float, default=0.14)
    ap.add_argument("--nbar", type=float, default=3e-4)
    ap.add_argument("--n-der", type=int, default=32)
    ap.add_argument("--n-cov", type=int, default=640)
    ap.add_argument("--n-mock", type=int, default=64)
    ap.add_argument("--n-poiss", type=int, default=16)
    ap.add_argument("--fnl-local", type=float, default=50.0)
    ap.add_argument("--fnl-equil", type=float, default=500.0)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--out-dir", type=str, default=".")
    ap.add_argument("--tag", type=str, default="")
    args = ap.parse_args()
    if args.quick:
        args.n_der = 6; args.n_cov = 180; args.n_mock = 8; args.n_poiss = 4; args.npm = 64
    workers = max(1, min(args.workers, 2))
    run_nonzero_shape("local", args.fnl_local, 40.0, 100.0, args, workers)
    run_nonzero_shape("equilateral", args.fnl_equil, 200.0, 1000.0, args, workers)


if __name__ == "__main__":
    main()

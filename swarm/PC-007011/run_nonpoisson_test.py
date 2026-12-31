#!/usr/bin/env python3
"""
Non-Poisson discrete-tracer stochasticity test on nearly clip-free FastPM(96^3)
mocks (b1E = 1.3, frac(1+dg < 0) ~ 1.2%) for PC-007011.

Compares four discrete-count tracers generated on the exact same 48 FastPM(96^3)
density fields (L = 1000 Mpc/h, z = 0.5, nbar = 3e-4 (h/Mpc)^3, N_g = 64^3):
  1. poiss      : exact Poisson counts N ~ Poisson(lam)
                  [P_eps*nbar = 1.00, B_shot = 1.00, A_shot0 = 1.00]
  2. sat_local  : local super-Poisson compound Poisson (centrals + mu_sat=0.5
                  satellites in the same cell; scale-independent super-Poisson)
                  [P_eps*nbar = 1.83, B_shot = 1.83, A_shot0 = 2.06]
  3. sat_1halo  : finite-size 1-halo satellite displacement (mu_sat=0.5,
                  Gaussian 1-halo radius R_1h = 3.5 Mpc/h; scale-dependent
                  super-Poisson stochasticity + 1-halo transfer damping)
  4. sub_erlang : exact-mean zero-peak-clipping sub-Poisson Erlang-2 thinning
                  N = floor((Poisson(2*lam) + Bern(1/2)) / 2), E[N|lam] = lam
                  [P_eps*nbar ~ 0.60, B_shot ~ 0.51, A_shot0 ~ 0.25]

Tests:
  (A) 6-param (no B_stoch), 8-param (+A_shot0, B_shot flat), and 10-param
      (+k^2-stochastic EFT counterterms alpha_1 k^2/nbar in P and
      A_shot1 (k1^2+k2^2+k3^2)/nbar^2 in B, flat) scale-cut selection at 0.25 sigma.
  (B) Poisson-centered EFT prior sweep (A_shot0, B_shot) ~ N((1,1), sig_c^2 I)
      for sig_c in {fixed, 0.1, 0.5, 1, 2, 5, flat} on non-Poisson tracers,
      quantifying the bias from assuming tight Poisson priors when true galaxy
      stochasticity is super-Poisson or sub-Poisson.

Outputs `nonpoisson_test.json`.
Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python3 run_nonpoisson_test.py --workers 2
"""
import argparse
import json
import math
import os
import time
from concurrent.futures import ProcessPoolExecutor
import numpy as np

from sim_fastpm import Cosmology
from field_model import ForwardModel2LPT
from run_pb_analysis import (
    _worker_init, _setup_grids, measure_summary, build_fastpm_grav_and_gb3_k,
    build_bstoch_templates,
)
from run_ablations import eval_fisher, select_cuts


def _split(n, nw):
    all_s = list(range(n))
    return [all_s[i::nw] for i in range(nw) if all_s[i::nw]]


def _np_der_worker(cfg):
    seeds = cfg["seeds"]
    N_g, L, z, k_ic, nbar = cfg["N_g"], cfg["L"], cfg["z"], cfg["k_ic"], cfg["nbar"]
    b1L, b2L, bK2L, b_nab = cfg["b_fid"]
    df_loc, df_eq = 40.0, 200.0
    steps_b = [0.1, 0.15, 0.15, 0.5]
    Peps = 1.0 / nbar; dV = (L / N_g)**3
    cosmo = Cosmology()
    pk_s, b_s, _ = _setup_grids(N_g, L, cfg["k_edges_P"], cfg["k_edges_B"], cfg["k_edges_OC"])
    fm_l = ForwardModel2LPT(N_g, L, cosmo, z=z, shape="local", k_ic=k_ic)
    fm_e = ForwardModel2LPT(N_g, L, cosmo, z=z, shape="equilateral", k_ic=k_ic)
    nP = len(pk_s["k_centers"]); nB = len(b_s["tris"]); nOC = 2 * len(pk_s["oc_centers"])
    n_tot = nP + nB + nOC

    def ev(dk):
        p, b, o = measure_summary(dk, N_g, L, pk_s, b_s, oc_k_cut=0.14)
        return np.concatenate([p, b, o])

    dl = np.zeros((6, n_tot)); de = np.zeros((6, n_tot))
    for s in seeds:
        x = np.random.default_rng(910000 + s).standard_normal((N_g, N_g, N_g))
        ek = np.fft.rfftn(np.random.default_rng(920000 + s).normal(0.0, math.sqrt(Peps / dV), (N_g, N_g, N_g)))
        ek[0, 0, 0] = 0.0
        o0 = fm_l.forward_operators(x, 0.0)
        dl[0] += (ev(fm_l.combine_delta_and_coeffs(fm_l.forward_operators(x, +df_loc), +df_loc, b1L, b2L, bK2L, b_nab) + ek)
                  - ev(fm_l.combine_delta_and_coeffs(fm_l.forward_operators(x, -df_loc), -df_loc, b1L, b2L, bK2L, b_nab) + ek)) / (2.0 * df_loc)
        de[0] += (ev(fm_e.combine_delta_and_coeffs(fm_e.forward_operators(x, +df_eq), +df_eq, b1L, b2L, bK2L, b_nab) + ek)
                  - ev(fm_e.combine_delta_and_coeffs(fm_e.forward_operators(x, -df_eq), -df_eq, b1L, b2L, bK2L, b_nab) + ek)) / (2.0 * df_eq)
        for ip, (db1, db2, dbk, dbn) in enumerate([(steps_b[0],0,0,0),(0,steps_b[1],0,0),(0,0,steps_b[2],0),(0,0,0,steps_b[3])], start=1):
            dv = (ev(fm_l.combine_delta_and_coeffs(o0, 0.0, b1L+db1, b2L+db2, bK2L+dbk, b_nab+dbn) + ek)
                  - ev(fm_l.combine_delta_and_coeffs(o0, 0.0, b1L-db1, b2L-db2, bK2L-dbk, b_nab-dbn) + ek)) / (2.0 * steps_b[ip-1])
            dl[ip] += dv; de[ip] += dv
    # Exact analytic derivative w.r.t. ln(P_eps): dP/d(ln P_eps) = 1/nbar, dB = 0
    # Prevents MC noise in dB/d(ln P_eps) from leaking when Delta P_eps / P_eps = O(1).
    dl[5, :nP] = Peps * len(seeds)
    de[5, :nP] = Peps * len(seeds)
    return dl, de


def _np_cov_worker(cfg):
    seeds = cfg["seeds"]
    N_g, L, z, k_ic, nbar = cfg["N_g"], cfg["L"], cfg["z"], cfg["k_ic"], cfg["nbar"]
    b1L, b2L, bK2L, b_nab = cfg["b_fid"]
    Peps = 1.0 / nbar; dV = (L / N_g)**3
    cosmo = Cosmology()
    pk_s, b_s, _ = _setup_grids(N_g, L, cfg["k_edges_P"], cfg["k_edges_B"], cfg["k_edges_OC"])
    fm = ForwardModel2LPT(N_g, L, cosmo, z=z, shape="local", k_ic=k_ic)
    n_tot = len(pk_s["k_centers"]) + len(b_s["tris"]) + 2 * len(pk_s["oc_centers"])
    out = np.empty((len(seeds), n_tot), dtype=np.float64)
    for i, s in enumerate(seeds):
        x = np.random.default_rng(930000 + s).standard_normal((N_g, N_g, N_g))
        ek = np.fft.rfftn(np.random.default_rng(940000 + s).normal(0.0, math.sqrt(Peps / dV), (N_g, N_g, N_g)))
        ek[0, 0, 0] = 0.0
        ops = fm.forward_operators(x, 0.0)
        d = fm.combine_delta_and_coeffs(ops, 0.0, b1L, b2L, bK2L, b_nab) + ek
        p, b, o = measure_summary(d, N_g, L, pk_s, b_s, oc_k_cut=0.14)
        out[i] = np.concatenate([p, b, o])
    return out


def _np_mock_worker(cfg):
    seeds = cfg["seeds"]
    N_g, N_pm, L, z, k_ic, nbar, n_draws = (
        cfg["N_g"], cfg["N_pm"], cfg["L"], cfg["z"], cfg["k_ic"], cfg["nbar"], cfg["n_draws"]
    )
    b1L, b2L, bK2L, b_nab = cfg["b_fid"]
    b3L, b_dK2L = cfg["b_cub"]
    mu_sat = cfg["mu_sat"]; R_1h = cfg["R_1h"]
    Peps = 1.0 / nbar; dV = (L / N_g)**3; dx = L / N_g
    cosmo = Cosmology()
    pk_s, b_s, deconv_g = _setup_grids(N_g, L, cfg["k_edges_P"], cfg["k_edges_B"], cfg["k_edges_OC"])
    fm = ForwardModel2LPT(N_g, L, cosmo, z=z, shape="local", k_ic=k_ic)
    n_tot = len(pk_s["k_centers"]) + len(b_s["tris"]) + 2 * len(pk_s["oc_centers"])
    grid_idx = np.indices((N_g, N_g, N_g), dtype=np.int32).reshape(3, -1).T

    def ev(dk):
        p, b, o = measure_summary(dk, N_g, L, pk_s, b_s, oc_k_cut=0.14)
        return np.concatenate([p, b, o])

    m = len(seeds)
    tracers = ["poiss", "sat_local", "sat_1halo", "sub_erlang"]
    diffs = {tr: np.empty((m, n_tot)) for tr in tracers}
    d_gb3 = np.empty((m, n_tot))
    dP_excess = {tr: np.zeros(len(pk_s["k_centers"])) for tr in tracers}
    fneg = np.empty(m)

    for i, s in enumerate(seeds):
        xw = np.random.default_rng(950000 + s).standard_normal((N_g, N_g, N_g))
        eps0 = np.fft.rfftn(np.random.default_rng(960000 + s).normal(0.0, math.sqrt(Peps / dV), (N_g, N_g, N_g)))
        eps0[0, 0, 0] = 0.0
        ops = fm.forward_operators(xw, 0.0)
        d_ctrl = fm.combine_delta_and_coeffs(ops, 0.0, b1L, b2L, bK2L, b_nab)
        vc0 = ev(d_ctrl + eps0)

        _, db_c = build_fastpm_grav_and_gb3_k(
            xw, cosmo, N_pm, N_g, L, z, "local", 0.0, k_ic,
            b1L, b2L, bK2L, b_nab, b3L, b_dK2L, n_steps=10, deconv_g=deconv_g,
        )
        d_gb3[i] = ev(db_c + eps0) - vc0
        P_det_box = measure_summary(db_c, N_g, L, pk_s, b_s, oc_k_cut=0.14)[0]

        dg_x = np.fft.irfftn(db_c, s=(N_g, N_g, N_g), axes=(0, 1, 2))
        fneg[i] = float(np.mean(dg_x < -1.0))
        lam = np.maximum(1.0 + dg_x, 0.0) * (nbar * dV)

        acc = {tr: np.zeros(n_tot) for tr in tracers}
        vc_acc = vc0.copy()
        for ip in range(n_draws):
            rng = np.random.default_rng(1200000 + s * 100 + ip)
            # 1. Pure Poisson
            c = rng.poisson(lam)
            dk = np.fft.rfftn(c / np.mean(c) - 1.0); dk[0, 0, 0] = 0.0
            acc["poiss"] += ev(dk)

            # 2. Local super-Poisson compound Poisson (centrals + satellites in same cell)
            nc = rng.poisson(lam / (1.0 + mu_sat))
            ns = rng.poisson(mu_sat * nc)
            ct = nc + ns
            dk = np.fft.rfftn(ct / np.mean(ct) - 1.0); dk[0, 0, 0] = 0.0
            acc["sat_local"] += ev(dk)

            # 3. Finite-size 1-halo satellite displacement (R_1h = 3.5 Mpc/h)
            ns_flat = ns.ravel()
            nz = np.nonzero(ns_flat)[0]
            host_cells = np.repeat(grid_idx[nz], ns_flat[nz], axis=0)
            pos_sat = (host_cells + rng.random(host_cells.shape)) * dx + rng.normal(0.0, R_1h, size=host_cells.shape)
            sat_cells = np.floor(pos_sat / dx).astype(np.int64) % N_g
            sat_flat = sat_cells[:, 0] * (N_g * N_g) + sat_cells[:, 1] * N_g + sat_cells[:, 2]
            ct1 = nc + np.bincount(sat_flat, minlength=N_g**3).reshape((N_g, N_g, N_g))
            dk = np.fft.rfftn(ct1 / np.mean(ct1) - 1.0); dk[0, 0, 0] = 0.0
            acc["sat_1halo"] += ev(dk)

            # 4. Exact-mean sub-Poisson Erlang-2 thinning
            n2 = rng.poisson(2.0 * lam)
            u = rng.integers(0, 2, size=lam.shape)
            cs = (n2 + u) // 2
            dk = np.fft.rfftn(cs / np.mean(cs) - 1.0); dk[0, 0, 0] = 0.0
            acc["sub_erlang"] += ev(dk)

            if ip > 0:
                em = np.fft.rfftn(np.random.default_rng(1300000 + s * 100 + ip).normal(0.0, math.sqrt(Peps / dV), (N_g, N_g, N_g)))
                em[0, 0, 0] = 0.0
                vc_acc += ev(d_ctrl + em)

        for tr in tracers:
            v_mean = acc[tr] / float(n_draws)
            diffs[tr][i] = v_mean - (vc_acc / float(n_draws))
            dP_excess[tr] += (v_mean[:len(P_det_box)] - P_det_box) / Peps

    return d_gb3, diffs, dP_excess, fneg


def evaluate_model_on_diff(D_u, pr_u, C_emp, n_cov, diff_mat, cuts_meta, kP_grid, kB_grid, n_boot=1000, seed=0):
    """Evaluate Fisher errors, biases, cut selection (UNCON & MONO), bootstrap CI, and diagonal profile."""
    n_mock = diff_mat.shape[0]
    cut_keys = [m[0] for m in cuts_meta]
    is_eq = np.array([m[1] for m in cuts_meta])
    pinv = np.diag([0.0 if (not np.isfinite(s) or s > 1e11) else 1.0 / (s**2) for s in pr_u])

    sigs = np.empty(len(cuts_meta))
    B_mat = np.empty((len(cuts_meta), n_mock))
    for ci, (_, _, idx) in enumerate(cuts_meta):
        hf = (n_cov - 1.0) / (n_cov - len(idx) - 2.0)
        Cs = (C_emp * hf)[np.ix_(idx, idx)]
        sd = np.sqrt(np.maximum(np.diag(Cs), 1e-300))
        Ri = np.linalg.inv(Cs / np.outer(sd, sd))
        Dw = D_u[:, idx] / sd[None, :]
        Hi = np.linalg.inv(Dw @ Ri @ Dw.T + pinv)
        sigs[ci] = math.sqrt(max(Hi[0, 0], 0.0))
        B_mat[ci] = (Hi @ (Dw @ (Ri @ (diff_mat[:, idx] / sd).T)))[0]

    bs_mean = np.mean(B_mat, axis=1) / sigs
    bs_se = np.std(B_mat, axis=1, ddof=1) / (math.sqrt(n_mock) * sigs)
    cmap = {k: (float(sigs[i]), float(bs_mean[i])) for i, k in enumerate(cut_keys)}
    sel = select_cuts(cmap, kP_grid, kB_grid, 0.25)

    # Bootstrap CI on unconstrained ratio
    rng = np.random.default_rng(seed)
    ii = rng.integers(0, n_mock, size=(n_boot, n_mock))
    bs_b = (B_mat[:, ii].mean(axis=2).T) / sigs[None, :]
    va = np.abs(bs_b) <= 0.25; ve = va & is_eq[None, :]
    sa = np.where(va, sigs[None, :], np.inf); se = np.where(ve, sigs[None, :], np.inf)
    ia = np.argmin(sa, axis=1); ie = np.argmin(se, axis=1)
    ok = np.isfinite(sa[np.arange(n_boot), ia]) & np.isfinite(se[np.arange(n_boot), ie])
    if np.any(ok):
        rats = se[ok, ie[ok]] / sa[ok, ia[ok]]
        q = np.percentile(rats, [16, 50, 84])
        sel.update({"boot_q16": float(q[0]), "boot_med": float(q[1]), "boot_q84": float(q[2])})
    else:
        sel.update({"boot_q16": None, "boot_med": None, "boot_q84": None})

    diag = {}
    for ci, (ck, eq_flag, _) in enumerate(cuts_meta):
        if eq_flag:
            k_str = ck.split("_")[0]
            diag[k_str] = {
                "sig": float(sigs[ci]),
                "bs": float(bs_mean[ci]),
                "bs_se": float(bs_se[ci]),
            }
    return sel, diag


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--n-der", type=int, default=24)
    ap.add_argument("--n-cov", type=int, default=600)
    ap.add_argument("--n-mock", type=int, default=48)
    ap.add_argument("--n-draws", type=int, default=10)
    ap.add_argument("--out-dir", type=str, default=".")
    args = ap.parse_args()
    workers = max(1, min(args.workers, 2))
    t0 = time.time()

    k_edges_P = np.array([0.005, 0.012, 0.020, 0.030, 0.042, 0.056, 0.072,
                          0.090, 0.105, 0.120, 0.135, 0.150, 0.165, 0.180,
                          0.195, 0.210, 0.225])
    k_edges_B = np.array([0.005, 0.020, 0.040, 0.060, 0.080, 0.100, 0.120,
                          0.140, 0.160, 0.180])
    k_edges_OC = np.array([0.005, 0.025, 0.050, 0.075, 0.100, 0.120, 0.140])
    pk_s, b_s, _ = _setup_grids(64, 1000.0, k_edges_P, k_edges_B, k_edges_OC)
    nP = len(pk_s["k_centers"]); nB = len(b_s["tris"]); nOC = 2 * len(pk_s["oc_centers"])
    n_tot = nP + nB + nOC
    nbar = 3e-4
    cfg = dict(N_g=64, N_pm=96, L=1000.0, z=0.5, k_ic=0.195, nbar=nbar, n_draws=args.n_draws,
               mu_sat=0.5, R_1h=3.5, b_fid=(0.3, 0.2, -0.15, 0.0), b_cub=(0.4, -0.25),
               k_edges_P=k_edges_P, k_edges_B=k_edges_B, k_edges_OC=k_edges_OC)

    with ProcessPoolExecutor(max_workers=workers, initializer=_worker_init) as ex:
        der = list(ex.map(_np_der_worker, [dict(cfg, seeds=ch) for ch in _split(args.n_der, workers)]))
        D_loc = sum(r[0] for r in der) / args.n_der
        D_eq = sum(r[1] for r in der) / args.n_der
        print(f"  [1/3] Derivatives ({args.n_der} seeds) in {time.time()-t0:.1f}s")

        t1 = time.time()
        cov = list(ex.map(_np_cov_worker, [dict(cfg, seeds=ch) for ch in _split(args.n_cov, workers)]))
        V_cov = np.empty((args.n_cov, n_tot))
        for ci, a in enumerate(cov):
            V_cov[ci::workers] = a
        mu = np.mean(V_cov, axis=0)
        C_emp = np.cov(V_cov, rowvar=False)
        print(f"  [2/3] Covariance ({args.n_cov} boxes) in {time.time()-t1:.1f}s")

        t2 = time.time()
        mk = list(ex.map(_np_mock_worker, [dict(cfg, seeds=ch) for ch in _split(args.n_mock, workers)]))
        d_gb3 = np.empty((args.n_mock, n_tot))
        tracers = ["poiss", "sat_local", "sat_1halo", "sub_erlang"]
        diffs = {tr: np.empty((args.n_mock, n_tot)) for tr in tracers}
        dP_excess = {tr: np.zeros(nP) for tr in tracers}
        fneg = np.empty(args.n_mock)
        for ci, (dg_c, df_c, dp_c, fn_c) in enumerate(mk):
            d_gb3[ci::workers] = dg_c
            fneg[ci::workers] = fn_c
            for tr in tracers:
                diffs[tr][ci::workers] = df_c[tr]
                dP_excess[tr] += dp_c[tr]
        for tr in tracers:
            dP_excess[tr] /= args.n_mock
        print(f"  [3/3] Non-Poisson mocks ({args.n_mock} boxes, {args.n_draws} draws x 4 tracers) in {time.time()-t2:.1f}s | frac_neg={fneg.mean():.5f}")

    kP_c, kB_c, tris = pk_s["k_centers"], b_s["k_centers"], b_s["tris"]
    kP_grid = [0.06, 0.08, 0.10, 0.12, 0.14, 0.16, 0.18, 0.20]
    kB_grid = [0.06, 0.08, 0.10, 0.12, 0.14, 0.16, 0.18]
    cuts_meta = []
    for kP in kP_grid:
        for kB in kB_grid:
            if kB <= kP + 1e-6:
                idx = np.array([b for b in range(nP) if kP_c[b] <= kP + 1e-6]
                               + [nP + ti for ti, (i, j, l) in enumerate(tris) if kB_c[l] <= kB + 1e-6], dtype=int)
                if args.n_cov > len(idx) + 5:
                    cuts_meta.append((f"{kP:.2f}_{kB:.2f}", abs(kP - kB) < 1e-9, idx))

    # Build tree-level (8p) and next-order k^2-stochastic (10p) templates
    t_A0, t_B1 = build_bstoch_templates(mu, nbar, kP_c, kB_c, tris, n_tot, mode="P_det")
    B_poiss_th = t_A0 + t_B1
    k_NL = 0.2
    Peps = 1.0 / nbar
    t_P_k2 = np.zeros(n_tot)
    t_P_k2[:nP] = (kP_c / k_NL)**2 * Peps
    t_B_k2 = np.zeros(n_tot)
    for ti, (i, j, l) in enumerate(tris):
        t_B_k2[nP + ti] = ((kB_c[i]**2 + kB_c[j]**2 + kB_c[l]**2) / (k_NL**2)) * (Peps**2)

    out = {
        "b_true": dict(b1L=0.3, b1E=1.3, b2L=0.2, bK2L=-0.15, b_nab=0.0, b3L=0.4, b_dK2L=-0.25),
        "tracer_params": dict(mu_sat=0.5, R_1h_Mpch=3.5, sub_erlang_order=2),
        "n_der": args.n_der, "n_cov": args.n_cov, "n_mock": args.n_mock, "n_draws": args.n_draws,
        "frac_neg_gb3": float(fneg.mean()),
        "kP_centers": [float(k) for k in kP_c],
        "mean_dP_excess_over_Peps": {tr: [float(v) for v in dP_excess[tr]] for tr in tracers},
        "shapes": {}, "dt_s": None,
    }

    for sh_i, (sh, D6) in enumerate([("local", D_loc), ("equilateral", D_eq)]):
        D8 = np.vstack([D6, t_A0[None, :], t_B1[None, :]])
        D10 = np.vstack([D8, t_P_k2[None, :], t_B_k2[None, :]])
        pr6 = np.array([1e12, 1e12, 3.0, 3.0, 5.0, 1e12])
        pr8 = np.array([1e12, 1e12, 3.0, 3.0, 5.0, 1e12, 1e12, 1e12])
        pr10 = np.array([1e12, 1e12, 3.0, 3.0, 5.0, 1e12, 1e12, 1e12, 1e12, 1e12])

        sh_res = {}
        print(f"\n================ NON-POISSON TEST [{sh.upper()}] ================")
        for ti, tr in enumerate(tracers):
            dm = diffs[tr]
            s6, d6 = evaluate_model_on_diff(D6, pr6, C_emp, args.n_cov, dm, cuts_meta, kP_grid, kB_grid, seed=1000+sh_i*100+ti)
            s8, d8 = evaluate_model_on_diff(D8, pr8, C_emp, args.n_cov, dm, cuts_meta, kP_grid, kB_grid, seed=2000+sh_i*100+ti)
            s10, d10 = evaluate_model_on_diff(D10, pr10, C_emp, args.n_cov, dm, cuts_meta, kP_grid, kB_grid, seed=3000+sh_i*100+ti)

            # Poisson-centered EFT prior sweep N((1,1), sig_c^2 I) on 8p model
            dm_sub = dm - B_poiss_th[None, :]
            poiss_ctr = {}
            for sc in [0.0, 0.1, 0.5, 1.0, 2.0, 5.0, 1e12]:
                lbl = "fixed" if sc == 0.0 else ("flat" if sc > 1e11 else f"{sc:g}")
                Du = D6 if sc == 0.0 else D8
                pru = pr6 if sc == 0.0 else np.array([1e12, 1e12, 3.0, 3.0, 5.0, 1e12, sc, sc])
                ssc, dsc = evaluate_model_on_diff(Du, pru, C_emp, args.n_cov, dm_sub, cuts_meta, kP_grid, kB_grid, n_boot=500, seed=4000+sh_i*100+ti)
                ssc["k018_sig"] = dsc["0.18"]["sig"]
                ssc["k018_bs"] = dsc["0.18"]["bs"]
                poiss_ctr[lbl] = ssc

            sh_res[tr] = {
                "model_6p_nobstoch": {"best": s6, "diag": d6},
                "model_8p_flat": {"best": s8, "diag": d8},
                "model_10p_k2stoch_flat": {"best": s10, "diag": d10},
                "poisson_centered_prior_sweep_8p": poiss_ctr,
            }
            print(f"  [{tr:>10s}] 6p: U={s6['ratio']:.3f}({s6['matched']}/{s6['asym']}, b18={d6['0.18']['bs']:+.2f}) | "
                  f"8p: U={s8['ratio']:.3f}({s8['matched']}/{s8['asym']}, s18={d8['0.18']['sig']:.1f}, b18={d8['0.18']['bs']:+.2f}±{d8['0.18']['bs_se']:.2f}) / M={s8['mono_ratio']:.3f} | "
                  f"10p: U={s10['ratio']:.3f}({s10['matched']}/{s10['asym']}, s18={d10['0.18']['sig']:.1f}, b18={d10['0.18']['bs']:+.2f}±{d10['0.18']['bs_se']:.2f})")
            print("    Poiss-ctr N(1, sig_c^2):", " | ".join(
                f"{lbl}:U={r['ratio']:.3f}(b18={r['k018_bs']:+.2f})" if r["ratio"] is not None else f"{lbl}:NONE(b18={r['k018_bs']:+.2f})"
                for lbl, r in poiss_ctr.items()
            ))

        out["shapes"][sh] = sh_res

    out["dt_s"] = time.time() - t0
    out_path = os.path.join(args.out_dir, "nonpoisson_test.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {out['dt_s']:.1f}s")


if __name__ == "__main__":
    main()

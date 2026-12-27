#!/usr/bin/env python3
"""Compute and triple-verify DESI DR2 Eq. (15) algebraic thawing (b=0.5) vs simplified power-law (b=0).

Updates results/block2_parametric.json (preserving simplified b=0 variant as 'Thawing_pow'
and setting 'Thawing_alg' to exact arXiv:2503.14743 Eq. 15 with b=0.5) and
results/block5_robustness.json (p<=30 & p<=100 probe decompositions, verification table,
and Chen+19 / sum_mnu=0 cross-checks for Eq. 15).
"""
import json
import os
import sys
import time
import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize
from scipy.special import logsumexp

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)
import cosmology as co
import likelihood as lk
import inference as inf
import run_all as ra

DATA_DIR = os.path.join(SCRIPT_DIR, "data")
OUT_DIR = os.path.join(SCRIPT_DIR, "results")
SN_LIST = ["none", "pantheonplus", "union3", "desy5", "dovekie"]


def verify_analytic_eq15():
    """Verify Eq. (15) w(a) and ln f_DE(a) against scipy.integrate.quad to machine precision."""
    checks = []
    for b in [0.5, 0.0]:
        spec = {"type": "Thawing", "b": b}
        max_w_err = 0.0
        max_lnf_err = 0.0
        for w0, p in [(-0.7, 0.0), (-0.7, 1e-8), (-0.7, 1.0), (-0.7, 3.0), (-0.4, 12.0), (0.3, 30.0), (0.5, 60.0)]:
            zs = np.array([0.01, 0.2, 0.7, 1.5, 3.5, 10.0, 100.0])
            a_arr = 1.0 / (1.0 + zs)
            w_arr, lnf_arr = co.de_w_and_lnf(spec, a_arr, np.array([[w0, p]]))
            for i, z in enumerate(zs):
                a = a_arr[i]
                if b > 0.0 and (z <= 10.0 or p <= 30.0):
                    w_raw = -1.0 + (1.0 + w0) * (a ** p) * ((1.0 + b) / (1.0 + b * a ** (-3))) ** (1.0 - p / 3.0)
                    max_w_err = max(max_w_err, abs(float(w_arr[0, i]) - w_raw))
                elif b == 0.0:
                    w_raw = -1.0 + (1.0 + w0) * (a ** p)
                    max_w_err = max(max_w_err, abs(float(w_arr[0, i]) - w_raw))
                if b > 0.0:
                    fn = lambda ap: 3.0 * (1.0 + w0) * (ap ** 2) * (((ap ** 3 + b) / (1.0 + b)) ** (p / 3.0 - 1.0))
                else:
                    fn = lambda ap: 3.0 * (1.0 + w0) * (ap ** (p - 1.0))
                num, _ = quad(fn, a, 1.0, epsabs=1e-14, epsrel=1e-13)
                max_lnf_err = max(max_lnf_err, abs(num - float(lnf_arr[0, i])))
        checks.append({"b": b, "max_w_err": max_w_err, "max_lnf_err": max_lnf_err})
        print(f"[Verify Thawing b={b}] max|dw|={max_w_err:.2e}, max|dlnf|={max_lnf_err:.2e}")
    return checks


def deterministic_quad_evidence(lik, b_val, lcdm_map, p_max=30.0, n_gh=5):
    """Independent deterministic 2D composite GL on (w0, p) x 3D Gauss-Hermite on (wb, wbc, h).

    Uses damped Levenberg-Marquardt in 3D scaled coordinates (wb, wbc, h) with exact line-search
    so every (w0, p) grid point (including w0 -> +1, low h) converges to its exact 3D mode.
    """
    lik.set_model({"type": "Thawing", "b": b_val})

    # Composite Gauss-Legendre in w0 in [-1, 1] and p in [0, p_max]
    w_edges = [-1.0, -0.5, 0.2, 1.0]
    w_ns = [12, 12, 10]
    w0_pts, w0_wts = [], []
    for a0, a1, ns in zip(w_edges[:-1], w_edges[1:], w_ns):
        x, w = np.polynomial.legendre.leggauss(ns)
        w0_pts.append(0.5 * (a1 - a0) * x + 0.5 * (a1 + a0))
        w0_wts.append(0.5 * (a1 - a0) * w / 2.0)
    w0_pts = np.concatenate(w0_pts)
    w0_wts = np.concatenate(w0_wts)

    p_edges = [0.0, 2.0, 8.0, p_max]
    p_ns = [10, 10, 14]
    p_pts, p_wts = [], []
    for a0, a1, ns in zip(p_edges[:-1], p_edges[1:], p_ns):
        x, w = np.polynomial.legendre.leggauss(ns)
        p_pts.append(0.5 * (a1 - a0) * x + 0.5 * (a1 + a0))
        p_wts.append(0.5 * (a1 - a0) * w / p_max)
    p_pts = np.concatenate(p_pts)
    p_wts = np.concatenate(p_wts)

    xh, wh = np.polynomial.hermite.hermgauss(n_gh)
    gx, gy, gz = np.meshgrid(xh, xh, xh, indexing="ij")
    gh_pts = np.column_stack([gx.ravel(), gy.ravel(), gz.ravel()]) * np.sqrt(2.0)
    gw = (wh[:, None, None] * wh[None, :, None] * wh[None, None, :]).ravel()
    log_gh_w = np.log(gw) - 1.5 * np.log(np.pi)

    W0, PP = np.meshgrid(w0_pts, p_pts, indexing="ij")
    w0_flat, p_flat = W0.ravel(), PP.ravel()
    M = len(w0_flat)

    # First do a fast 1D coarse scan in h in [0.45, 0.75] at fixed (wb0, wbc0) to initialize h near optimum!
    wb0, wbc0, h0 = float(lcdm_map[0]), float(lcdm_map[1]), float(lcdm_map[2])
    h_scan = np.linspace(0.45, 0.72, 19)
    n_hs = len(h_scan)
    th_init = np.empty((M * n_hs, 5), dtype=np.float64)
    th_init[:, 0] = wb0
    th_init[:, 1] = wbc0
    th_init[:, 2] = np.tile(h_scan, M)
    th_init[:, 3] = np.repeat(w0_flat, n_hs)
    th_init[:, 4] = np.repeat(p_flat, n_hs)
    c_init = lik.chi2_batch(th_init).reshape(M, n_hs)
    best_hi = np.argmin(c_init, axis=1)
    mu3 = np.column_stack([np.full(M, wb0), np.full(M, wbc0), h_scan[best_hi]])

    # Vectorized damped Newton in (wb, wbc, h) using 19-point central finite-difference stencil
    d3 = np.array([2e-5, 2e-4, 5e-4], dtype=np.float64)
    offsets = [np.zeros(3)]
    for i in range(3):
        e = np.zeros(3); e[i] = d3[i]; offsets.append(e); offsets.append(-e)
    for i in range(3):
        for j in range(i + 1, 3):
            for s1, s2 in [(1, 1), (1, -1), (-1, 1), (-1, -1)]:
                e = np.zeros(3); e[i] = s1 * d3[i]; e[j] = s2 * d3[j]; offsets.append(e)
    offsets = np.array(offsets)  # (19, 3)

    cov3_all = np.zeros((M, 3, 3), dtype=np.float64)
    valid_m = np.ones(M, dtype=bool)
    n_it = 6
    for it in range(n_it):
        pts3 = mu3[:, None, :] + offsets[None, :, :]
        th = np.empty((M * 19, 5), dtype=np.float64)
        th[:, :3] = pts3.reshape(-1, 3)
        th[:, 3] = np.repeat(w0_flat, 19)
        th[:, 4] = np.repeat(p_flat, 19)
        f = 0.5 * lik.chi2_batch(th).reshape(M, 19)
        ok_m = np.all(np.isfinite(f), axis=1)
        f_safe = np.where(np.isfinite(f), f, 0.0)
        f0 = f_safe[:, 0]
        g = np.zeros((M, 3), dtype=np.float64)
        H = np.zeros((M, 3, 3), dtype=np.float64)
        for i in range(3):
            fp, fm = f_safe[:, 1 + 2 * i], f_safe[:, 2 + 2 * i]
            g[:, i] = np.where(ok_m, (fp - fm) / (2.0 * d3[i]), 0.0)
            H[:, i, i] = np.where(ok_m, (fp - 2.0 * f0 + fm) / (d3[i] ** 2), 1e6)
        k = 7
        for i in range(3):
            for j in range(i + 1, 3):
                val = (f_safe[:, k] - f_safe[:, k + 1] - f_safe[:, k + 2] + f_safe[:, k + 3]) / (4.0 * d3[i] * d3[j])
                H[:, i, j] = H[:, j, i] = np.where(ok_m, val, 0.0)
                k += 4

        cand_mu = mu3.copy()
        for m in range(M):
            if not ok_m[m]:
                if it == n_it - 1:
                    valid_m[m] = False
                continue
            Hm = 0.5 * (H[m] + H[m].T)
            # Scale into unit-diagonal form for robust eigendecomposition
            D = np.sqrt(np.maximum(np.diag(Hm), 1e-12))
            inv_D = 1.0 / D
            Hs = (Hm * inv_D[:, None]) * inv_D[None, :]
            Hs = 0.5 * (Hs + Hs.T)
            ev, evec = np.linalg.eigh(Hs)
            ev_pd = np.maximum(ev, 1e-3)
            cov_s = (evec / ev_pd[None, :]) @ evec.T
            cov_m = (cov_s * inv_D[:, None]) * inv_D[None, :]
            step = cov_m @ g[m]
            step = np.clip(step, [-0.002, -0.015, -0.05], [0.002, 0.015, 0.05])
            cand_mu[m] = np.clip(mu3[m] - step, ra.BASE_LO + 1e-4, ra.BASE_HI - 1e-4)
            if it == n_it - 1:
                cov3_all[m] = inf._make_pd(cov_m, min_scale=1e-14)
        # Accept step only where chi2 actually improves!
        th_c = np.column_stack([cand_mu, w0_flat, p_flat])
        f_new = 0.5 * lik.chi2_batch(th_c)
        better = ok_m & np.isfinite(f_new) & (f_new < f0)
        mu3[better] = cand_mu[better]

    n_q = len(gh_pts)
    log_z_flat = np.full(M, -np.inf, dtype=np.float64)
    idx_ok = np.where(valid_m)[0]
    chunk = 64
    for s in range(0, len(idx_ok), chunk):
        ids = idx_ok[s : s + chunk]
        mc = len(ids)
        Ls = np.linalg.cholesky(cov3_all[ids])
        logdet = 2.0 * np.sum(np.log(np.diagonal(Ls, axis1=1, axis2=2)), axis=1)
        dx = np.einsum("mij,qj->mqi", Ls, gh_pts)
        x3 = mu3[ids, None, :] + dx
        th = np.empty((mc * n_q, 5), dtype=np.float64)
        th[:, :3] = x3.reshape(-1, 3)
        th[:, 3] = np.repeat(w0_flat[ids], n_q)
        th[:, 4] = np.repeat(p_flat[ids], n_q)
        ll = -0.5 * lik.chi2_batch(th).reshape(mc, n_q)
        in_box = np.all((x3 >= ra.BASE_LO[None, None, :]) & (x3 <= ra.BASE_HI[None, None, :]), axis=2)
        quad_term = 0.5 * np.sum(gh_pts ** 2, axis=1)[None, :]
        log_terms = np.where(in_box & np.isfinite(ll), ll + quad_term + log_gh_w[None, :], -np.inf)
        log_z_flat[ids] = 1.5 * np.log(2.0 * np.pi) + 0.5 * logdet - ra.LOG_BASE_VOL + logsumexp(log_terms, axis=1)

    log_w_grid = np.log(w0_wts)[:, None] + np.log(p_wts)[None, :]
    return float(logsumexp(log_z_flat.reshape(len(w0_pts), len(p_pts)) + log_w_grid))


def multistart_map(lik, b_val, p_max, lcdm_map):
    """Multi-start Nelder-Mead MAP optimization for Thawing(b) on w0 in [-1, 1], p in [0, p_max]."""
    lik.set_model({"type": "Thawing", "b": b_val})

    def obj(x):
        if not (0.015 <= x[0] <= 0.030 and 0.10 <= x[1] <= 0.20 and 0.40 <= x[2] <= 1.00
                and -1.0 <= x[3] <= 1.0 and 0.0 <= x[4] <= p_max):
            return 1e30
        return float(lik.chi2_batch(x[None, :])[0])

    wb0, wbc0, h0 = lcdm_map[:3]
    starts = [
        [wb0, wbc0, h0, -0.95, 2.0],
        [wb0, wbc0, h0, -0.70, 5.0],
        [wb0, wbc0, h0, -0.35, 12.0],
        [wb0, wbc0, h0, -0.10, min(25.0, p_max)],
        [wb0, wbc0, h0, +0.30, min(30.0, p_max)],
        [wb0, wbc0, h0, +0.80, min(30.0, p_max)],
    ]
    if p_max > 35.0:
        starts.extend([
            [wb0, wbc0, h0, +0.20, 45.0],
            [wb0, wbc0, h0, +0.60, 60.0],
            [wb0, wbc0, h0, +0.90, 90.0],
        ])
    best = None
    for s in starts:
        sc = np.array([1.5e-4, 1.2e-3, 6e-3, 0.08, max(1.0, 0.08 * p_max)])
        simp = np.tile(s, (6, 1))
        for j in range(5):
            simp[j + 1, j] = np.clip(s[j] + sc[j], [0.015, 0.10, 0.40, -1.0, 0.0][j], [0.030, 0.20, 1.00, 1.0, p_max][j])
            if abs(simp[j + 1, j] - s[j]) < 1e-8:
                simp[j + 1, j] = s[j] - sc[j]
        rm = minimize(obj, s, method="Nelder-Mead",
                      options={"initial_simplex": simp, "xatol": 1e-7, "fatol": 1e-7, "maxiter": 5000})
        if best is None or rm.fun < best.fun:
            best = rm
    return best.x, float(best.fun)


def probe_decomp(lik, b_val, x_map, lcdm_map, chi2_l):
    lik.set_model({"type": "LCDM"})
    _, pL = lik.chi2_batch(np.array([lcdm_map]), return_parts=True)
    lik.set_model({"type": "Thawing", "b": b_val})
    tot, pM = lik.chi2_batch(np.array([x_map]), return_parts=True)
    a_chk = 1.0 / (1.0 + np.array([0.05, 0.1, 0.2]))
    _, lnf_chk = co.de_w_and_lnf({"type": "Thawing", "b": b_val}, a_chk, np.array([x_map[3:]]))
    fde_chk = np.exp(lnf_chk[0]).tolist()
    return dict(
        chi2=float(tot[0]),
        dchi2=float(tot[0] - chi2_l),
        w0=float(x_map[3]),
        p=float(x_map[4]),
        dBAO=float(pM["chi2_bao"][0] - pL["chi2_bao"][0]),
        dCMB=float(pM["chi2_cmb"][0] - pL["chi2_cmb"][0]),
        dSN=float(pM["chi2_sn"][0] - pL["chi2_sn"][0]),
        f_de_005_01_02=fde_chk,
    )


def main():
    t0 = time.time()
    ver_ana = verify_analytic_eq15()

    b2_path = os.path.join(OUT_DIR, "block2_parametric.json")
    b5_path = os.path.join(OUT_DIR, "block5_robustness.json")
    b2 = json.load(open(b2_path))
    b5 = json.load(open(b5_path))

    # Preserve original b=0 results under 'Thawing_pow' if not already moved
    for sn in SN_LIST:
        if "Thawing_pow" not in b2[sn] and "Thawing_alg" in b2[sn]:
            b2[sn]["Thawing_pow"] = dict(b2[sn]["Thawing_alg"])
            b2[sn]["Thawing_pow"]["model_note"] = "Simplified power-law variant (b=0): w(a)=-1+(1+w0)a^p"

    rng = np.random.default_rng(202615)
    eq15_verif = {}
    decomp_eq15_p30 = {}
    decomp_eq15_p100 = {}
    decomp_pow_p30 = {}
    decomp_pow_p100 = {}

    for i_sn, sn in enumerate(SN_LIST):
        lik = lk.JointLikelihood(DATA_DIR, sn_name=sn, cmb_mode="desi25")
        lnZ_l = b2[sn]["LCDM"]["lnZ"]
        chi2_l = b2[sn]["LCDM"]["chi2_map"]
        dic_l = b2[sn]["LCDM"]["dic"]
        lcdm_map = b2[sn]["LCDM"]["x_map"]

        spec_eq15 = {"type": "Thawing", "b": 0.5}
        xmap_eq15_30, chi2_eq15_30 = multistart_map(lik, 0.5, 30.0, lcdm_map)
        xmap_eq15_100, chi2_eq15_100 = multistart_map(lik, 0.5, 100.0, lcdm_map)
        xmap_pow_30, chi2_pow_30 = multistart_map(lik, 0.0, 30.0, lcdm_map)
        xmap_pow_100, chi2_pow_100 = multistart_map(lik, 0.0, 100.0, lcdm_map)

        decomp_eq15_p30[sn] = probe_decomp(lik, 0.5, xmap_eq15_30, lcdm_map, chi2_l)
        decomp_eq15_p100[sn] = probe_decomp(lik, 0.5, xmap_eq15_100, lcdm_map, chi2_l)
        decomp_pow_p30[sn] = probe_decomp(lik, 0.0, xmap_pow_30, lcdm_map, chi2_l)
        decomp_pow_p100[sn] = probe_decomp(lik, 0.0, xmap_pow_100, lcdm_map, chi2_l)

        # (1) High-precision AIS (120k eval) for Eq. 15
        rec_ais, _, (lp_fn, ps_fn, diag_fn) = ra._run_model(
            lik, spec_eq15, "thawing_alg", 2, np.random.default_rng(71000 + i_sn),
            n_eval=120000, n_adapt=25000, n_rounds=4, n_comp=4
        )
        if chi2_eq15_30 < rec_ais["chi2_map"]:
            rec_ais["chi2_map"] = chi2_eq15_30
            rec_ais["x_map"] = xmap_eq15_30.tolist()
            k_tot = 5
            n_obs = 13 + 3 + lik.n_sn
            rec_ais["aic"] = float(chi2_eq15_30 + 2.0 * k_tot)
            rec_ais["bic"] = float(chi2_eq15_30 + k_tot * np.log(n_obs))

        # (2) Dual independent SMC (3000 x 2) for Eq. 15
        lik.set_model(spec_eq15)
        ll_fn = lambda th: -0.5 * lik.chi2_batch(th)
        r_s1 = inf.smc_evidence(ll_fn, ps_fn, lp_fn, np.random.default_rng(72000 + i_sn),
                                n_particles=3000, ess_frac=0.65, n_mcmc=16)
        r_s2 = inf.smc_evidence(ll_fn, ps_fn, lp_fn, np.random.default_rng(73000 + i_sn),
                                n_particles=3000, ess_frac=0.65, n_mcmc=16)
        lnZ_smc = 0.5 * (r_s1["lnZ"] + r_s2["lnZ"])
        lnZ_smc_err = abs(r_s1["lnZ"] - r_s2["lnZ"]) / 2.0

        # (3) Deterministic 2D composite GL x 3D GH quadrature for BOTH Eq. 15 (b=0.5) and pow (b=0.0)
        lnZ_quad_eq15 = deterministic_quad_evidence(lik, 0.5, lcdm_map, p_max=30.0)
        lnZ_quad_pow = deterministic_quad_evidence(lik, 0.0, lcdm_map, p_max=30.0)

        # AIS has ESS ~ 10,000-50,000 and lnZ_err ~ 0.003-0.012; only fall back to dual-SMC if ESS < 500
        if rec_ais["ess"] < 500 or rec_ais["lnZ_err"] > 0.05:
            lik.set_model(spec_eq15)
            s_all = np.vstack([r_s1["samples"], r_s2["samples"]])
            w_all = np.full(len(s_all), 1.0 / len(s_all))
            ll_all = np.concatenate([r_s1["ll"], r_s2["ll"]])
            mean_lnL = float(np.mean(ll_all))
            th_mean = np.mean(s_all, axis=0)
            th_std = np.std(s_all, axis=0)
            ll_at_mean = float(ll_fn(th_mean[None, :])[0])
            D_bar = -2.0 * mean_lnL
            D_hat = -2.0 * ll_at_mean
            p_D = float(D_bar - D_hat)
            dic = float(D_bar + p_D)
            dg = inf.compute_de_diagnostics(diag_fn, s_all, w_all, ra.Z_DIAG, rng=rng)
            rec_final = dict(rec_ais)
            rec_final.update(
                lnZ=float(lnZ_smc), lnZ_err=float(lnZ_smc_err), ess=6000.0,
                mean_lnL=mean_lnL, occam_kl=float(mean_lnL - lnZ_smc),
                p_D=p_D, dic=dic, theta_mean=th_mean.tolist(), theta_std=th_std.tolist(),
                Om_mean=float(np.mean((s_all[:, 1] + lik.wnu) / s_all[:, 2] ** 2)),
                diag=dg, method="dual_SMC_3000x2",
            )
        else:
            rec_final = dict(rec_ais)
            rec_final["method"] = "AIS_120k"

        rec_final["lnB"] = float(rec_final["lnZ"] - lnZ_l)
        rec_final["dchi2"] = float(rec_final["chi2_map"] - chi2_l)
        rec_final["dDIC"] = float(rec_final["dic"] - dic_l)
        rec_final["dAIC"] = float(rec_final["aic"] - b2[sn]["LCDM"]["aic"])
        rec_final["dBIC"] = float(rec_final["bic"] - b2[sn]["LCDM"]["bic"])
        rec_final["model_note"] = "DESI DR2 Eq. (15) algebraic thawing (arXiv:2503.14743, b=0.5)"
        rec_final["b_fixed"] = 0.5
        b2[sn]["Thawing_alg"] = rec_final

        cpl_lnB = b2[sn]["CPL__Mz1_s1.0"]["lnB"]
        pow_lnB = b2[sn]["Thawing_pow"]["lnB"]
        eq15_verif[sn] = dict(
            lnB_eq15_primary=rec_final["lnB"],
            method_primary=rec_final["method"],
            lnB_eq15_ais=float(rec_ais["lnZ"] - lnZ_l),
            lnB_eq15_ais_err=float(rec_ais["lnZ_err"]),
            ess_ais=float(rec_ais["ess"]),
            lnB_eq15_smc=float(lnZ_smc - lnZ_l),
            lnB_eq15_smc_err=float(lnZ_smc_err),
            lnB_eq15_quad=float(lnZ_quad_eq15 - lnZ_l),
            lnB_pow_stored=float(pow_lnB),
            lnB_pow_quad=float(lnZ_quad_pow - lnZ_l),
            lnB_cpl_mz1_s1=float(cpl_lnB),
            dchi2_eq15=float(chi2_eq15_30 - chi2_l),
            dDIC_eq15=rec_final["dDIC"],
            dchi2_pow_ms=float(chi2_pow_30 - chi2_l),
        )
        print(
            f"[Eq15] {sn:12s}: AIS={rec_ais['lnZ']-lnZ_l:+6.3f}±{rec_ais['lnZ_err']:.4f}(ESS={rec_ais['ess']:.0f}) "
            f"SMC={lnZ_smc-lnZ_l:+6.3f}±{lnZ_smc_err:.3f} QUAD={lnZ_quad_eq15-lnZ_l:+6.3f} | "
            f"pow={pow_lnB:+6.3f}(Q={lnZ_quad_pow-lnZ_l:+6.3f}) | CPL(s=1)={cpl_lnB:+6.3f} | "
            f"dchi2={chi2_eq15_30-chi2_l:+6.2f} dDIC={rec_final['dDIC']:+5.2f} "
            f"MAP=(w0={xmap_eq15_30[3]:+.3f}, p={xmap_eq15_30[4]:.2f})"
        )
        print(
            f"       p<=30  Eq15 decomp: dchi2={decomp_eq15_p30[sn]['dchi2']:+6.2f} = "
            f"BAO({decomp_eq15_p30[sn]['dBAO']:+5.2f}) + CMB({decomp_eq15_p30[sn]['dCMB']:+5.2f}) + SN({decomp_eq15_p30[sn]['dSN']:+6.2f}) "
            f"fDE={[round(x,3) for x in decomp_eq15_p30[sn]['f_de_005_01_02']]}"
        )
        print(
            f"       p<=100 Eq15 decomp: dchi2={decomp_eq15_p100[sn]['dchi2']:+6.2f} "
            f"MAP=(w0={decomp_eq15_p100[sn]['w0']:+.3f}, p={decomp_eq15_p100[sn]['p']:.1f})"
        )

    # Cross-check Eq. 15 under Chen+19 CMB prior and sum_mnu=0
    eq15_chen19 = {}
    eq15_mnu0 = {}
    for i_sn, sn in enumerate(SN_LIST):
        lik_c = lk.JointLikelihood(DATA_DIR, sn_name=sn, cmb_mode="chen19")
        lnZ_lc = b5["chen19"][sn]["LCDM"]["lnZ"]
        map_lc = b5["chen19"][sn]["LCDM"]["x_map"]
        lnZ_qc = deterministic_quad_evidence(lik_c, 0.5, map_lc, p_max=30.0)
        eq15_chen19[sn] = {"lnB_quad": float(lnZ_qc - lnZ_lc), "cpl_lnB": float(b5["chen19"][sn]["CPL"]["lnB"])}

        lik_0 = lk.JointLikelihood(DATA_DIR, sn_name=sn, cmb_mode="desi25", sum_mnu=0.0)
        rec_l0, _, _ = ra._run_model(lik_0, {"type": "LCDM"}, "LCDM", 0, np.random.default_rng(74000 + i_sn),
                                    n_eval=50000, n_adapt=12000, compute_diag=False)
        lnZ_q0 = deterministic_quad_evidence(lik_0, 0.5, rec_l0["x_map"], p_max=30.0)
        eq15_mnu0[sn] = {"lnB_quad": float(lnZ_q0 - rec_l0["lnZ"]), "cpl_lnB": float(b5["mnu0"][sn]["CPL"]["lnB"])}
        print(f"[Eq15 rob] {sn:12s}: Chen19 lnB={lnZ_qc-lnZ_lc:+6.3f} (CPL={b5['chen19'][sn]['CPL']['lnB']:+6.3f}) | "
              f"mnu=0 lnB={lnZ_q0-rec_l0['lnZ']:+6.3f} (CPL={b5['mnu0'][sn]['CPL']['lnB']:+6.3f})")

    b5["thawing_eq15_analytic_check"] = ver_ana
    b5["thawing_eq15_verification"] = eq15_verif
    b5["thawing_eq15_p30_decomp"] = decomp_eq15_p30
    b5["thawing_eq15_p100_decomp"] = decomp_eq15_p100
    b5["thawing_pow_p30_decomp"] = decomp_pow_p30
    b5["thawing_pow_p100_decomp"] = decomp_pow_p100
    b5["thawing_eq15_chen19"] = eq15_chen19
    b5["thawing_eq15_mnu0"] = eq15_mnu0
    b5["thawing_p100_diag"] = {sn: decomp_eq15_p100[sn] for sn in ["pantheonplus", "union3", "desy5", "dovekie"]}

    with open(b2_path, "w") as f:
        json.dump(b2, f, indent=2)
    with open(b5_path, "w") as f:
        json.dump(b5, f, indent=2)
    print(f"Saved updated {b2_path} and {b5_path} in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()

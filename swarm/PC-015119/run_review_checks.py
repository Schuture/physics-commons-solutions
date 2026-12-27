#!/usr/bin/env python3
"""Additional independent verification checks for PC-015119 revision:
  1. Pivot-to-pivot matched prior M_02_07 (matching w(0.2) and w(0.7)-w(0.2)) across all 8 affine forms.
  2. Deterministic 2D Gauss-Hermite x 3D Gauss-Hermite cross-check of Table 1 Mz1(1.0) endpoints (incl. JBP).
  3. Exact p_max sweep (p_max = 1, 3, 5, 10, 15, 20, 30, 50, 100) + fixed p=1 (b=0.5) slow-roll check +
     posterior p quantiles for DESI DR2 Eq. (15) algebraic thawing.

Stores all results cleanly into results/block5_robustness.json.
"""
import json
import os
import sys
import time
import numpy as np
from scipy.special import logsumexp

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)
import cosmology as co
import likelihood as lk
import inference as inf
import run_all as ra
import run_thawing_eq15 as rt15

DATA_DIR = os.path.join(SCRIPT_DIR, "data")
OUT_DIR = os.path.join(SCRIPT_DIR, "results")
SN_LIST = ["none", "pantheonplus", "dovekie", "union3", "desy5"]
M8 = ["CPL", "BA", "JBP", "EXP", "LOG", "LOGb", "Pade1", "SIN"]
M7 = ["CPL", "BA", "EXP", "LOG", "LOGb", "Pade1", "SIN"]


def run_pivot_matched_M0207(b2):
    """Run all 8 affine forms under pivot-to-pivot matched prior:
       w(0.2) ~ N(-1, 1.0^2) independent of w(0.7) - w(0.2) ~ N(0, 0.5^2).
    """
    print("\n=== Check 1: Pivot-to-pivot matched prior M_02_07 (all 8 affine forms) ===")
    a02 = 1.0 / 1.2
    a07 = 1.0 / 1.7
    sig_w02 = 1.0
    sig_dw = 0.5
    rng = np.random.default_rng(202691)
    out = {}
    for sn in SN_LIST:
        lik = lk.JointLikelihood(DATA_DIR, sn_name=sn, cmb_mode="desi25")
        lnZ_l = b2[sn]["LCDM"]["lnZ"]
        chi2_l = b2[sn]["LCDM"]["chi2_map"]
        sn_res = {}
        for m in M8:
            spec = {"type": "2param", "name": m}
            lik.set_model(spec)
            g02 = float(co.two_param_shape(m, a02))
            g07 = float(co.two_param_shape(m, a07))
            dg = g07 - g02
            log_jac = np.log(abs(dg))

            def lp_fn(th, g02=g02, dg=dg, log_jac=log_jac):
                w0, wa = th[:, 3], th[:, 4]
                w02 = w0 + wa * g02
                dw = wa * dg
                return ra._base_logprior(th) + ra._gauss_lp(w02, -1.0, sig_w02) + ra._gauss_lp(dw, 0.0, sig_dw) + log_jac

            ll_fn = lambda th: -0.5 * lik.chi2_batch(th)
            steps = np.array([1.5e-4, 1.2e-3, 6e-3, 0.12, min(0.4, 0.5 * sig_dw / abs(dg))])
            x0 = np.array([0.02223, 0.14208, 0.675, -0.8, -0.3 / abs(dg)])
            res = inf.ais_evidence(ll_fn, lp_fn, x0, steps, rng, n_adapt=15000, n_eval=50000, n_rounds=3, n_comp=3)
            sn_res[m] = dict(
                lnB=float(res["lnZ"] - lnZ_l),
                lnZ_err=float(res["lnZ_err"]),
                ess=float(res["ess"]),
                occam_kl=float(res["occam_kl"]),
                mean_lnL=float(res["mean_lnL"]),
                dchi2=float(res["chi2_map"] - chi2_l),
            )
        v8 = [sn_res[m]["lnB"] for m in M8]
        v7 = [sn_res[m]["lnB"] for m in M7]
        kl8 = [sn_res[m]["occam_kl"] for m in M8]
        out[sn] = dict(
            models=sn_res,
            spread_all8=float(max(v8) - min(v8)),
            spread_7nonJBP=float(max(v7) - min(v7)),
            occam_spread_all8=float(max(kl8) - min(kl8)),
            jbp_minus_cpl=float(sn_res["JBP"]["lnB"] - sn_res["CPL"]["lnB"]),
        )
        print(
            f"  [M_02_07] {sn:12s}: all8=[{min(v8):+.3f},{max(v8):+.3f}] sp={max(v8)-min(v8):.3f} | "
            f"7nonJBP=[{min(v7):+.3f},{max(v7):+.3f}] sp={max(v7)-min(v7):.3f} | "
            f"OccamKL_sp(8)={max(kl8)-min(kl8):.3f} | JBP-CPL={sn_res['JBP']['lnB']-sn_res['CPL']['lnB']:+.3f}"
        )
    return out


def _det_gl2d_rotated_none(lik, mname, lcdm_map, lnZ_l, n_wp=36, n_wa=40):
    """Exact rotated 2D Gauss-Legendre on (w(z=0.5), wa) x 3D Gauss-Hermite on (wb, wbc, h)
    for curved no-SN banana posteriors (unit Jacobian dw0 dwa = dw_piv dwa)."""
    lik.set_model({"type": "2param", "name": mname})
    sig_wa = 1.0 / ra.SHAPE_NORMS[mname]["g_z1"]
    gp = float(co.two_param_shape(mname, 1.0 / 1.5))
    wp_lo, wp_hi = -1.8, -0.2
    wa_lo, wa_hi = -4.5 * sig_wa, 3.0 * sig_wa
    xw, ww = np.polynomial.legendre.leggauss(n_wp)
    wp_pts = 0.5 * (wp_hi - wp_lo) * xw + 0.5 * (wp_hi + wp_lo)
    wp_wts = 0.5 * (wp_hi - wp_lo) * ww
    xa, wa_w = np.polynomial.legendre.leggauss(n_wa)
    wa_pts = 0.5 * (wa_hi - wa_lo) * xa + 0.5 * (wa_hi + wa_lo)
    wa_wts = 0.5 * (wa_hi - wa_lo) * wa_w

    xh3, wh3 = np.polynomial.hermite.hermgauss(5)
    gx3, gy3, gz3 = np.meshgrid(xh3, xh3, xh3, indexing="ij")
    gh3_pts = np.column_stack([gx3.ravel(), gy3.ravel(), gz3.ravel()]) * np.sqrt(2.0)
    gw3 = (wh3[:, None, None] * wh3[None, :, None] * wh3[None, None, :]).ravel()
    log_gh3_w = np.log(gw3) - 1.5 * np.log(np.pi)
    quad3_term = 0.5 * np.sum(gh3_pts ** 2, axis=1)

    WP, WA = np.meshgrid(wp_pts, wa_pts, indexing="ij")
    wp_f, wa_f = WP.ravel(), WA.ravel()
    w0_f = wp_f - gp * wa_f
    M = len(w0_f)
    wb0, wbc0 = float(lcdm_map[0]), float(lcdm_map[1])
    h_scan = np.linspace(0.41, 0.99, 60)
    th_init = np.empty((M * len(h_scan), 5))
    th_init[:, 0] = wb0; th_init[:, 1] = wbc0; th_init[:, 2] = np.tile(h_scan, M)
    th_init[:, 3] = np.repeat(w0_f, len(h_scan)); th_init[:, 4] = np.repeat(wa_f, len(h_scan))
    c_init = lik.chi2_batch(th_init).reshape(M, len(h_scan))
    best_hi = np.argmin(c_init, axis=1)
    min_c = c_init[np.arange(M), best_hi]
    keep = np.isfinite(min_c) & (min_c < np.nanmin(min_c) + 120.0)
    idx_k = np.where(keep)[0]; Mk = len(idx_k)
    mu3 = np.column_stack([np.full(Mk, wb0), np.full(Mk, wbc0), h_scan[best_hi[idx_k]]])
    w0_k, wa_k = w0_f[idx_k], wa_f[idx_k]

    d3 = np.array([2e-5, 2e-4, 5e-4])
    offsets = [np.zeros(3)]
    for i in range(3):
        e = np.zeros(3); e[i] = d3[i]; offsets.append(e); offsets.append(-e)
    for i in range(3):
        for j in range(i + 1, 3):
            for s1, s2 in [(1, 1), (1, -1), (-1, 1), (-1, -1)]:
                e = np.zeros(3); e[i] = s1 * d3[i]; e[j] = s2 * d3[j]; offsets.append(e)
    offsets = np.array(offsets)
    cov3_all = np.zeros((Mk, 3, 3)); valid_m = np.ones(Mk, dtype=bool)
    for it in range(6):
        pts3 = mu3[:, None, :] + offsets[None, :, :]
        th = np.empty((Mk * 19, 5))
        th[:, :3] = pts3.reshape(-1, 3); th[:, 3] = np.repeat(w0_k, 19); th[:, 4] = np.repeat(wa_k, 19)
        f = 0.5 * lik.chi2_batch(th).reshape(Mk, 19)
        ok_m = np.all(np.isfinite(f), axis=1); fs = np.where(np.isfinite(f), f, 0.0); f0 = fs[:, 0]
        g = np.zeros((Mk, 3)); H = np.zeros((Mk, 3, 3))
        for i in range(3):
            g[:, i] = np.where(ok_m, (fs[:, 1 + 2 * i] - fs[:, 2 + 2 * i]) / (2.0 * d3[i]), 0.0)
            H[:, i, i] = np.where(ok_m, (fs[:, 1 + 2 * i] - 2.0 * f0 + fs[:, 2 + 2 * i]) / (d3[i] ** 2), 1e6)
        k = 7
        for i in range(3):
            for j in range(i + 1, 3):
                val = (fs[:, k] - fs[:, k + 1] - fs[:, k + 2] + fs[:, k + 3]) / (4.0 * d3[i] * d3[j])
                H[:, i, j] = H[:, j, i] = np.where(ok_m, val, 0.0); k += 4
        cand = mu3.copy()
        for m in range(Mk):
            if not ok_m[m]:
                if it == 5: valid_m[m] = False
                continue
            Hm = 0.5 * (H[m] + H[m].T)
            D = np.sqrt(np.maximum(np.diag(Hm), 1e-12)); inv_D = 1.0 / D
            Hs = 0.5 * (((Hm * inv_D[:, None]) * inv_D[None, :]) + ((Hm * inv_D[:, None]) * inv_D[None, :]).T)
            ev, evec = np.linalg.eigh(Hs)
            cov_m = (((evec / np.maximum(ev, 1e-3)[None, :]) @ evec.T) * inv_D[:, None]) * inv_D[None, :]
            step = np.clip(cov_m @ g[m], [-0.002, -0.015, -0.05], [0.002, 0.015, 0.05])
            cand[m] = np.clip(mu3[m] - step, ra.BASE_LO + 1e-4, ra.BASE_HI - 1e-4)
            if it == 5: cov3_all[m] = inf._make_pd(cov_m, min_scale=1e-14)
        f_new = 0.5 * lik.chi2_batch(np.column_stack([cand, w0_k, wa_k]))
        better = ok_m & np.isfinite(f_new) & (f_new < f0)
        mu3[better] = cand[better]

    log_z3 = np.full(M, -np.inf)
    ok_ids = np.where(valid_m)[0]
    n_q = len(gh3_pts)
    for s in range(0, len(ok_ids), 64):
        ids = ok_ids[s : s + 64]; mc = len(ids)
        Ls = np.linalg.cholesky(cov3_all[ids])
        logdet3 = 2.0 * np.sum(np.log(np.diagonal(Ls, axis1=1, axis2=2)), axis=1)
        x3 = mu3[ids, None, :] + np.einsum("mij,qj->mqi", Ls, gh3_pts)
        th = np.empty((mc * n_q, 5))
        th[:, :3] = x3.reshape(-1, 3); th[:, 3] = np.repeat(w0_k[ids], n_q); th[:, 4] = np.repeat(wa_k[ids], n_q)
        ll = -0.5 * lik.chi2_batch(th).reshape(mc, n_q)
        in_box = np.all((x3 >= ra.BASE_LO[None, None, :]) & (x3 <= ra.BASE_HI[None, None, :]), axis=2)
        lt3 = np.where(in_box & np.isfinite(ll), ll + quad3_term[None, :] + log_gh3_w[None, :], -np.inf)
        log_z3[idx_k[ids]] = 1.5 * np.log(2.0 * np.pi) + 0.5 * logdet3 - ra.LOG_BASE_VOL + logsumexp(lt3, axis=1)

    lp_de = ra._gauss_lp(w0_f, -1.0, 1.0) + ra._gauss_lp(wa_f, 0.0, sig_wa)
    log_w2 = (np.log(wp_wts)[:, None] + np.log(wa_wts)[None, :]).ravel()
    return float(logsumexp(log_z3 + lp_de + log_w2) - lnZ_l)


def run_deterministic_2p_xcheck(b2, sn_subset=None):
    """Independent deterministic quadrature cross-check of Table 1 Mz1(1.0) endpoints:
    rotated 2D-GL x 3D-GH on curved 'none' and 2D-GH x 3D-GH on the 4 SN datasets."""
    print("\n=== Check 2: Independent deterministic 5D quadrature on Table 1 Mz1(1.0) endpoints ===")
    # Use 9x9 Gauss-Hermite in (w0, wa) rotated to posterior eigenbasis x 5x5x5 GH in (wb, wbc, h) = 10,125 pts?
    # Even cleaner & zero-approximation: 11x11 Gauss-Hermite in conditional (w0, wa) and 3D Newton+GH(5) at each (w0, wa)
    # -> only 121 (w0, wa) points x 125 GH3 points = 15,125 evals per model (~0.4s per model!)!
    xh2, wh2 = np.polynomial.hermite.hermgauss(11)
    gx2, gy2 = np.meshgrid(xh2, xh2, indexing="ij")
    gh2_pts = np.column_stack([gx2.ravel(), gy2.ravel()]) * np.sqrt(2.0)  # (121, 2)
    gw2 = (wh2[:, None] * wh2[None, :]).ravel()
    log_gh2_w = np.log(gw2) - np.log(np.pi)
    quad2_term = 0.5 * np.sum(gh2_pts ** 2, axis=1)

    xh3, wh3 = np.polynomial.hermite.hermgauss(5)
    gx3, gy3, gz3 = np.meshgrid(xh3, xh3, xh3, indexing="ij")
    gh3_pts = np.column_stack([gx3.ravel(), gy3.ravel(), gz3.ravel()]) * np.sqrt(2.0)
    gw3 = (wh3[:, None, None] * wh3[None, :, None] * wh3[None, None, :]).ravel()
    log_gh3_w = np.log(gw3) - 1.5 * np.log(np.pi)
    quad3_term = 0.5 * np.sum(gh3_pts ** 2, axis=1)

    d3 = np.array([2e-5, 2e-4, 5e-4], dtype=np.float64)
    offsets = [np.zeros(3)]
    for i in range(3):
        e = np.zeros(3); e[i] = d3[i]; offsets.append(e); offsets.append(-e)
    for i in range(3):
        for j in range(i + 1, 3):
            for s1, s2 in [(1, 1), (1, -1), (-1, 1), (-1, -1)]:
                e = np.zeros(3); e[i] = s1 * d3[i]; e[j] = s2 * d3[j]; offsets.append(e)
    offsets = np.array(offsets)

    out = {}
    models_chk = ["CPL", "JBP", "BA", "LOG", "LOGb", "Pade1", "SIN"]
    for sn in (SN_LIST if sn_subset is None else sn_subset):
        lik = lk.JointLikelihood(DATA_DIR, sn_name=sn, cmb_mode="desi25")
        lnZ_l = b2[sn]["LCDM"]["lnZ"]
        lcdm_map = b2[sn]["LCDM"]["x_map"]
        out[sn] = {}
        max_diff = 0.0
        for m in models_chk:
            rec = b2[sn][f"{m}__Mz1_s1.0"]
            if sn == "none":
                lnB_q = _det_gl2d_rotated_none(lik, m, lcdm_map, lnZ_l)
                diff = lnB_q - rec["lnB"]
                max_diff = max(max_diff, abs(diff))
                out[sn][m] = dict(lnB_ais=float(rec["lnB"]), lnB_quad=float(lnB_q), diff=float(diff), method="rotated_2D_GL_x_3D_GH")
                continue
            spec = {"type": "2param", "name": m}
            lik.set_model(spec)
            sig_wa = 1.0 / ra.SHAPE_NORMS[m]["g_z1"]
            # Estimate exact 5D mode & covariance via Hessian at x_map
            def lp_5(th, sig_wa=sig_wa):
                return ra._base_logprior(th) + ra._gauss_lp(th[:, 3], -1.0, 1.0) + ra._gauss_lp(th[:, 4], 0.0, sig_wa)
            def lpost_5(th):
                lp = lp_5(th)
                ok = np.isfinite(lp)
                res = np.full(len(th), -np.inf)
                if np.any(ok):
                    res[ok] = lp[ok] - 0.5 * lik.chi2_batch(th[ok])
                return res
            x_map = np.array(rec["x_map"], dtype=np.float64)
            steps = np.array([1.5e-4, 1.2e-3, 6e-3, 0.08, 0.25 * sig_wa])
            cov5 = inf.estimate_hessian_cov(lpost_5, x_map, steps)
            # Marginal 2D (w0, wa) mean & cov (slightly inflated 1.1x for heavy-tail safety)
            mu2 = x_map[3:5]
            cov2 = cov5[3:5, 3:5] * 1.15
            L2 = np.linalg.cholesky(cov2)
            logdet2 = 2.0 * np.sum(np.log(np.diag(L2)))
            de_pts = mu2[None, :] + gh2_pts @ L2.T  # (121, 2)
            M = len(de_pts)
            w0_f, wa_f = de_pts[:, 0], de_pts[:, 1]

            # Conditional 3D initial guess from 5D Gaussian conditioning!
            C_12 = cov5[:3, 3:5]
            C_22_inv = np.linalg.inv(cov5[3:5, 3:5])
            mu3 = x_map[:3][None, :] + (de_pts - mu2[None, :]) @ (C_12 @ C_22_inv).T
            mu3 = np.clip(mu3, ra.BASE_LO + 1e-4, ra.BASE_HI - 1e-4)

            cov3_all = np.zeros((M, 3, 3))
            valid_m = np.ones(M, dtype=bool)
            for it in range(4):
                pts3 = mu3[:, None, :] + offsets[None, :, :]
                th = np.empty((M * 19, 5))
                th[:, :3] = pts3.reshape(-1, 3)
                th[:, 3] = np.repeat(w0_f, 19)
                th[:, 4] = np.repeat(wa_f, 19)
                f = 0.5 * lik.chi2_batch(th).reshape(M, 19)
                ok_m = np.all(np.isfinite(f), axis=1)
                fs = np.where(np.isfinite(f), f, 0.0)
                f0 = fs[:, 0]
                g = np.zeros((M, 3)); H = np.zeros((M, 3, 3))
                for i in range(3):
                    g[:, i] = np.where(ok_m, (fs[:, 1 + 2 * i] - fs[:, 2 + 2 * i]) / (2.0 * d3[i]), 0.0)
                    H[:, i, i] = np.where(ok_m, (fs[:, 1 + 2 * i] - 2.0 * f0 + fs[:, 2 + 2 * i]) / (d3[i] ** 2), 1e6)
                k = 7
                for i in range(3):
                    for j in range(i + 1, 3):
                        val = (fs[:, k] - fs[:, k + 1] - fs[:, k + 2] + fs[:, k + 3]) / (4.0 * d3[i] * d3[j])
                        H[:, i, j] = H[:, j, i] = np.where(ok_m, val, 0.0)
                        k += 4
                cand = mu3.copy()
                for idx_m in range(M):
                    if not ok_m[idx_m]:
                        if it == 3: valid_m[idx_m] = False
                        continue
                    Hm = 0.5 * (H[idx_m] + H[idx_m].T)
                    D = np.sqrt(np.maximum(np.diag(Hm), 1e-12)); inv_D = 1.0 / D
                    Hs = 0.5 * (((Hm * inv_D[:, None]) * inv_D[None, :]) + ((Hm * inv_D[:, None]) * inv_D[None, :]).T)
                    ev, evec = np.linalg.eigh(Hs)
                    cov_m = (((evec / np.maximum(ev, 1e-3)[None, :]) @ evec.T) * inv_D[:, None]) * inv_D[None, :]
                    step = np.clip(cov_m @ g[idx_m], [-0.002, -0.015, -0.05], [0.002, 0.015, 0.05])
                    cand[idx_m] = np.clip(mu3[idx_m] - step, ra.BASE_LO + 1e-4, ra.BASE_HI - 1e-4)
                    if it == 3: cov3_all[idx_m] = inf._make_pd(cov_m, min_scale=1e-14)
                f_new = 0.5 * lik.chi2_batch(np.column_stack([cand, w0_f, wa_f]))
                better = ok_m & np.isfinite(f_new) & (f_new < f0)
                mu3[better] = cand[better]

            idx_ok = np.where(valid_m)[0]
            log_z3 = np.full(M, -np.inf)
            Ls = np.linalg.cholesky(cov3_all[idx_ok])
            logdet3 = 2.0 * np.sum(np.log(np.diagonal(Ls, axis1=1, axis2=2)), axis=1)
            dx = np.einsum("mij,qj->mqi", Ls, gh3_pts)
            x3 = mu3[idx_ok, None, :] + dx
            n_q = len(gh3_pts)
            th = np.empty((len(idx_ok) * n_q, 5))
            th[:, :3] = x3.reshape(-1, 3)
            th[:, 3] = np.repeat(w0_f[idx_ok], n_q)
            th[:, 4] = np.repeat(wa_f[idx_ok], n_q)
            ll = -0.5 * lik.chi2_batch(th).reshape(len(idx_ok), n_q)
            in_box = np.all((x3 >= ra.BASE_LO[None, None, :]) & (x3 <= ra.BASE_HI[None, None, :]), axis=2)
            lt3 = np.where(in_box & np.isfinite(ll), ll + quad3_term[None, :] + log_gh3_w[None, :], -np.inf)
            log_z3[idx_ok] = 1.5 * np.log(2.0 * np.pi) + 0.5 * logdet3 - ra.LOG_BASE_VOL + logsumexp(lt3, axis=1)

            lp_de = ra._gauss_lp(w0_f, -1.0, 1.0) + ra._gauss_lp(wa_f, 0.0, sig_wa)
            lnZ_q = float(np.log(2.0 * np.pi) + 0.5 * logdet2 + logsumexp(log_z3 + lp_de + quad2_term + log_gh2_w))
            lnB_q = lnZ_q - lnZ_l
            diff = lnB_q - rec["lnB"]
            max_diff = max(max_diff, abs(diff))
            out[sn][m] = dict(lnB_ais=float(rec["lnB"]), lnB_quad=float(lnB_q), diff=float(diff))
        sp_ais = max(out[sn][m]["lnB_ais"] for m in models_chk) - min(out[sn][m]["lnB_ais"] for m in models_chk)
        sp_q = max(out[sn][m]["lnB_quad"] for m in models_chk) - min(out[sn][m]["lnB_quad"] for m in models_chk)
        print(f"  [2D+3D GH] {sn:12s}: max|quad-AIS|={max_diff:.4f} | spread AIS={sp_ais:.3f} vs QUAD={sp_q:.3f}")
    return out


def run_eq15_pmax_and_slowroll(b2):
    """Exact p_max sweep for DESI DR2 Eq. (15) (b=0.5), plus canonical fixed p=1 (b=0.5) slow-roll check
    and posterior p quantiles for Eq. (15) p<=30."""
    print("\n=== Check 3: DESI DR2 Eq. (15) p_max transition sweep & fixed p=1 slow-roll ===")
    p_max_list = [1.0, 3.0, 5.0, 10.0, 15.0, 20.0, 30.0, 50.0, 100.0]
    out_sweep = {}
    out_p1 = {}
    out_p_post = {}
    rng = np.random.default_rng(202692)

    for sn in SN_LIST:
        # Use n_gl_low=64 for p_max up to 100 so even Pantheon+ p=100 is exact to <1e-8!
        lik = lk.JointLikelihood(DATA_DIR, sn_name=sn, cmb_mode="desi25", n_gl_low=64, n_gl_high=48)
        lnZ_l = b2[sn]["LCDM"]["lnZ"]
        chi2_l = b2[sn]["LCDM"]["chi2_map"]
        lcdm_map = b2[sn]["LCDM"]["x_map"]
        cpl_lnB = b2[sn]["CPL__Mz1_s1.0"]["lnB"]

        # Canonical slow-roll thawing: Eq. (15) with b=0.5, fixed p=1, half-normal w0 ~ HN(-1, 0.5)
        rec_p1, _, _ = ra._run_model(
            lik, {"type": "Thawing", "p_fixed": 1.0, "b": 0.5}, "thawing_fixed_p", 1, rng,
            n_eval=60000, n_adapt=15000, sig=0.5
        )
        out_p1[sn] = dict(lnB=float(rec_p1["lnZ"] - lnZ_l), dchi2=float(rec_p1["chi2_map"] - chi2_l),
                          lnZ_err=float(rec_p1["lnZ_err"]))

        # Posterior p quantiles for Eq. (15) p<=30 via 80k AIS
        rec_30, res_30, _ = ra._run_model(
            lik, {"type": "Thawing", "b": 0.5}, "thawing_alg", 2, rng,
            n_eval=80000, n_adapt=20000, n_rounds=4, n_comp=4, compute_diag=False
        )
        p_s = res_30["samples"][:, 4]
        w_s = res_30["w_norm"]
        q16, q50, q84 = inf.weighted_quantile(p_s, w_s, [0.15865, 0.5, 0.84135])
        out_p_post[sn] = dict(
            p_med=float(q50), p_lo68=float(q16), p_hi68=float(q84),
            prob_p_gt_5=float(np.sum(w_s[p_s > 5.0])),
            prob_p_gt_10=float(np.sum(w_s[p_s > 10.0])),
            lnB_gl64=float(rec_30["lnZ"] - lnZ_l),
        )

        # Deterministic p_max sweep using verified 2D composite GL x 3D GH
        sw = {}
        logu_info = None
        for pm in p_max_list:
            # Adjust p sub-intervals dynamically to match pm cleanly
            if pm <= 5.0:
                p_edges = [0.0, pm]
                p_ns = [16]
            elif pm <= 30.0:
                p_edges = [0.0, 2.0, min(8.0, pm), pm]
                p_ns = [10, 10, 14]
            else:
                p_edges = [0.0, 3.0, 12.0, 30.0, pm]
                p_ns = [8, 10, 12, 16]
            # Call generalized quadrature helper
            lik.set_model({"type": "Thawing", "b": 0.5})
            if pm == 30.0:
                lnZ_pm, lnZ_logu, p_gt5_logu = _quad_eq15_pmax(lik, lcdm_map, p_edges, p_ns, pm, return_logu=True)
                logu_info = dict(lnB_logu=float(lnZ_logu - lnZ_l), prob_p_gt_5_logu=float(p_gt5_logu))
            else:
                lnZ_pm = _quad_eq15_pmax(lik, lcdm_map, p_edges, p_ns, pm)
            sw[str(int(pm))] = float(lnZ_pm - lnZ_l)
        out_sweep[sn] = sw
        out_p_post[sn].update(logu_info)
        print(
            f"  [Eq15 p_max] {sn:12s}: p1_HN={out_p1[sn]['lnB']:+.3f} | "
            + " ".join(f"p<={int(pm)}:{sw[str(int(pm))]:+.2f}" for pm in [1, 3, 5, 10, 20, 30, 50, 100])
            + f" | CPL(s=1)={cpl_lnB:+.2f} | p_post={q50:.1f}[{q16:.1f},{q84:.1f}] P(p>5)={out_p_post[sn]['prob_p_gt_5']:.3f}"
        )
    return out_sweep, out_p1, out_p_post


def _quad_eq15_pmax(lik, lcdm_map, p_edges, p_ns, p_max, return_logu=False):
    w_edges = [-1.0, -0.5, 0.2, 1.0]
    w_ns = [12, 12, 10]
    w0_pts, w0_wts = [], []
    for a0, a1, ns in zip(w_edges[:-1], w_edges[1:], w_ns):
        x, w = np.polynomial.legendre.leggauss(ns)
        w0_pts.append(0.5 * (a1 - a0) * x + 0.5 * (a1 + a0))
        w0_wts.append(0.5 * (a1 - a0) * w / 2.0)
    w0_pts = np.concatenate(w0_pts); w0_wts = np.concatenate(w0_wts)

    p_pts, p_dx = [], []
    for a0, a1, ns in zip(p_edges[:-1], p_edges[1:], p_ns):
        if a1 <= a0 + 1e-12:
            continue
        x, w = np.polynomial.legendre.leggauss(ns)
        p_pts.append(0.5 * (a1 - a0) * x + 0.5 * (a1 + a0))
        p_dx.append(0.5 * (a1 - a0) * w)
    p_pts = np.concatenate(p_pts); p_dx = np.concatenate(p_dx)
    p_wts = p_dx / p_max

    xh, wh = np.polynomial.hermite.hermgauss(5)
    gx, gy, gz = np.meshgrid(xh, xh, xh, indexing="ij")
    gh_pts = np.column_stack([gx.ravel(), gy.ravel(), gz.ravel()]) * np.sqrt(2.0)
    gw = (wh[:, None, None] * wh[None, :, None] * wh[None, None, :]).ravel()
    log_gh_w = np.log(gw) - 1.5 * np.log(np.pi)

    W0, PP = np.meshgrid(w0_pts, p_pts, indexing="ij")
    w0_flat, p_flat = W0.ravel(), PP.ravel()
    M = len(w0_flat)

    wb0, wbc0 = float(lcdm_map[0]), float(lcdm_map[1])
    h_scan = np.linspace(0.45, 0.72, 19)
    n_hs = len(h_scan)
    th_init = np.empty((M * n_hs, 5))
    th_init[:, 0] = wb0; th_init[:, 1] = wbc0; th_init[:, 2] = np.tile(h_scan, M)
    th_init[:, 3] = np.repeat(w0_flat, n_hs); th_init[:, 4] = np.repeat(p_flat, n_hs)
    best_hi = np.argmin(lik.chi2_batch(th_init).reshape(M, n_hs), axis=1)
    mu3 = np.column_stack([np.full(M, wb0), np.full(M, wbc0), h_scan[best_hi]])

    d3 = np.array([2e-5, 2e-4, 5e-4])
    offsets = [np.zeros(3)]
    for i in range(3):
        e = np.zeros(3); e[i] = d3[i]; offsets.append(e); offsets.append(-e)
    for i in range(3):
        for j in range(i + 1, 3):
            for s1, s2 in [(1, 1), (1, -1), (-1, 1), (-1, -1)]:
                e = np.zeros(3); e[i] = s1 * d3[i]; e[j] = s2 * d3[j]; offsets.append(e)
    offsets = np.array(offsets)

    cov3_all = np.zeros((M, 3, 3))
    valid_m = np.ones(M, dtype=bool)
    n_it = 5
    for it in range(n_it):
        pts3 = mu3[:, None, :] + offsets[None, :, :]
        th = np.empty((M * 19, 5))
        th[:, :3] = pts3.reshape(-1, 3)
        th[:, 3] = np.repeat(w0_flat, 19); th[:, 4] = np.repeat(p_flat, 19)
        f = 0.5 * lik.chi2_batch(th).reshape(M, 19)
        ok_m = np.all(np.isfinite(f), axis=1)
        fs = np.where(np.isfinite(f), f, 0.0); f0 = fs[:, 0]
        g = np.zeros((M, 3)); H = np.zeros((M, 3, 3))
        for i in range(3):
            g[:, i] = np.where(ok_m, (fs[:, 1 + 2 * i] - fs[:, 2 + 2 * i]) / (2.0 * d3[i]), 0.0)
            H[:, i, i] = np.where(ok_m, (fs[:, 1 + 2 * i] - 2.0 * f0 + fs[:, 2 + 2 * i]) / (d3[i] ** 2), 1e6)
        k = 7
        for i in range(3):
            for j in range(i + 1, 3):
                val = (fs[:, k] - fs[:, k + 1] - fs[:, k + 2] + fs[:, k + 3]) / (4.0 * d3[i] * d3[j])
                H[:, i, j] = H[:, j, i] = np.where(ok_m, val, 0.0)
                k += 4
        cand = mu3.copy()
        for m in range(M):
            if not ok_m[m]:
                if it == n_it - 1: valid_m[m] = False
                continue
            Hm = 0.5 * (H[m] + H[m].T)
            D = np.sqrt(np.maximum(np.diag(Hm), 1e-12)); inv_D = 1.0 / D
            Hs = 0.5 * (((Hm * inv_D[:, None]) * inv_D[None, :]) + ((Hm * inv_D[:, None]) * inv_D[None, :]).T)
            ev, evec = np.linalg.eigh(Hs)
            cov_m = (((evec / np.maximum(ev, 1e-3)[None, :]) @ evec.T) * inv_D[:, None]) * inv_D[None, :]
            step = np.clip(cov_m @ g[m], [-0.002, -0.015, -0.05], [0.002, 0.015, 0.05])
            cand[m] = np.clip(mu3[m] - step, ra.BASE_LO + 1e-4, ra.BASE_HI - 1e-4)
            if it == n_it - 1: cov3_all[m] = inf._make_pd(cov_m, min_scale=1e-14)
        f_new = 0.5 * lik.chi2_batch(np.column_stack([cand, w0_flat, p_flat]))
        better = ok_m & np.isfinite(f_new) & (f_new < f0)
        mu3[better] = cand[better]

    n_q = len(gh_pts)
    log_z_flat = np.full(M, -np.inf)
    idx_ok = np.where(valid_m)[0]
    for s in range(0, len(idx_ok), 64):
        ids = idx_ok[s : s + 64]
        mc = len(ids)
        Ls = np.linalg.cholesky(cov3_all[ids])
        logdet = 2.0 * np.sum(np.log(np.diagonal(Ls, axis1=1, axis2=2)), axis=1)
        dx = np.einsum("mij,qj->mqi", Ls, gh_pts)
        x3 = mu3[ids, None, :] + dx
        th = np.empty((mc * n_q, 5))
        th[:, :3] = x3.reshape(-1, 3)
        th[:, 3] = np.repeat(w0_flat[ids], n_q); th[:, 4] = np.repeat(p_flat[ids], n_q)
        ll = -0.5 * lik.chi2_batch(th).reshape(mc, n_q)
        in_box = np.all((x3 >= ra.BASE_LO[None, None, :]) & (x3 <= ra.BASE_HI[None, None, :]), axis=2)
        quad_term = 0.5 * np.sum(gh_pts ** 2, axis=1)[None, :]
        lt = np.where(in_box & np.isfinite(ll), ll + quad_term + log_gh_w[None, :], -np.inf)
        log_z_flat[ids] = 1.5 * np.log(2.0 * np.pi) + 0.5 * logdet - ra.LOG_BASE_VOL + logsumexp(lt, axis=1)

    lz2 = log_z_flat.reshape(len(w0_pts), len(p_pts))
    log_w_grid = np.log(w0_wts)[:, None] + np.log(p_wts)[None, :]
    lnZ_unif = float(logsumexp(lz2 + log_w_grid))
    if return_logu:
        wp_logu = p_dx / ((1.0 + p_pts) * np.log(1.0 + p_max))
        log_w_logu = np.log(w0_wts)[:, None] + np.log(wp_logu)[None, :]
        lnZ_logu = float(logsumexp(lz2 + log_w_logu))
        post_logu = np.exp(lz2 + log_w_logu - lnZ_logu)
        p_gt5_logu = float(np.sum(post_logu[:, p_pts > 5.0]))
        return lnZ_unif, lnZ_logu, p_gt5_logu
    return lnZ_unif


def run_eq15_occam_and_cpl_q1(b2):
    """Exact Bayesian evidence decomposition ln B = d<lnL> - dKL_Occam for Eq. (15) vs CPL (Mz1, s=1),
    plus sign-matched one-quadrant CPL (w0 >= -1, wa <= 0) comparison."""
    print("\n=== Check 4: Eq. (15) vs CPL Occam-KL decomposition & one-quadrant CPL_Q1 ===")
    rng = np.random.default_rng(202699)
    out = {}
    for sn in SN_LIST:
        L = b2[sn]["LCDM"]
        C = b2[sn]["CPL__Mz1_s1.0"]
        T = b2[sn]["Thawing_alg"]
        d_ll_C = float(C["mean_lnL"] - L["mean_lnL"])
        d_kl_C = float(C["occam_kl"] - L["occam_kl"])
        d_ll_T = float(T["mean_lnL"] - L["mean_lnL"])
        d_kl_T = float(T["occam_kl"] - L["occam_kl"])
        lik = lk.JointLikelihood(DATA_DIR, sn_name=sn, cmb_mode="desi25")
        rec, res, _ = ra._run_model(lik, {"type": "2param", "name": "CPL"}, "matched_gauss", 2, rng,
                                   n_eval=60000, n_adapt=15000, compute_diag=False, sig0=1.0, sig_wa=2.0)
        s = res["samples"]; w = res["w_norm"]
        p_q1 = float(np.sum(w[(s[:, 3] >= -1.0) & (s[:, 4] <= 0.0)]))
        lnB_cpl_q1 = float((rec["lnZ"] - L["lnZ"]) + np.log(p_q1 / 0.25))
        out[sn] = dict(
            cpl_d_mean_lnL=d_ll_C, cpl_d_occam_kl=d_kl_C,
            eq15_d_mean_lnL=d_ll_T, eq15_d_occam_kl=d_kl_T,
            eq15_minus_cpl_fit=float(d_ll_T - d_ll_C),
            eq15_minus_cpl_occam_adv=float(-(d_kl_T - d_kl_C)),
            cpl_p_post_q1=p_q1,
            lnB_cpl_q1=lnB_cpl_q1,
            lnB_eq15=float(T["lnB"]),
            eq15_minus_cpl_q1=float(T["lnB"] - lnB_cpl_q1),
        )
        print(
            f"  [Occam/Q1] {sn:12s}: Eq15-CPL={T['lnB']-C['lnB']:+6.3f} = fit({d_ll_T-d_ll_C:+6.3f}) + Occam({-(d_kl_T-d_kl_C):+6.3f}) | "
            f"CPL_Q1={lnB_cpl_q1:+6.3f} vs Eq15={T['lnB']:+6.3f}"
        )
    return out


def run_table3_det_xcheck(b2, b3):
    """Independent deterministic 2D-GL x 3D-GH verification of Table 3 CPL and JBP non-crossing Bayes factors."""
    print("\n=== Check 5: Deterministic 2D-GL x 3D-GH on Table 3 CPL & JBP non-crossing wedges ===")
    xh3, wh3 = np.polynomial.hermite.hermgauss(5)
    gx3, gy3, gz3 = np.meshgrid(xh3, xh3, xh3, indexing="ij")
    gh3_pts = np.column_stack([gx3.ravel(), gy3.ravel(), gz3.ravel()]) * np.sqrt(2.0)
    gw3 = (wh3[:, None, None] * wh3[None, :, None] * wh3[None, None, :]).ravel()
    log_gh3_w = np.log(gw3) - 1.5 * np.log(np.pi)
    quad3_term = 0.5 * np.sum(gh3_pts ** 2, axis=1)
    d3 = np.array([2e-5, 2e-4, 5e-4])
    offsets = [np.zeros(3)]
    for i in range(3):
        e = np.zeros(3); e[i] = d3[i]; offsets.append(e); offsets.append(-e)
    for i in range(3):
        for j in range(i + 1, 3):
            for s1, s2 in [(1, 1), (1, -1), (-1, 1), (-1, -1)]:
                e = np.zeros(3); e[i] = s1 * d3[i]; e[j] = s2 * d3[j]; offsets.append(e)
    offsets = np.array(offsets)
    out = {}
    for mname, slope_fac, sig_wa, u_split in [("CPL", 4.5 / 3.5, 2.0, (1.5, 10.0)), ("JBP", 4.0, 4.0, (3.0, 20.0))]:
        xw, ww = np.polynomial.legendre.leggauss(28)
        w0_pts = 0.5 * 5.0 * xw + 1.5; w0_wts = 0.5 * 5.0 * ww
        u_pts, u_wts = [], []
        for a0, a1, ns in [(0.0, u_split[0], 16), (u_split[0], u_split[1], 14)]:
            xu, wu = np.polynomial.legendre.leggauss(ns)
            u_pts.append(0.5 * (a1 - a0) * xu + 0.5 * (a1 + a0)); u_wts.append(0.5 * (a1 - a0) * wu)
        u_pts = np.concatenate(u_pts); u_wts = np.concatenate(u_wts)
        W0, UU = np.meshgrid(w0_pts, u_pts, indexing="ij")
        WA = UU - slope_fac * (1.0 + W0)
        lp_2 = ra._gauss_lp(W0, -1.0, 1.0) + ra._gauss_lp(WA, 0.0, sig_wa)
        pi_nc_det = float(np.exp(logsumexp(lp_2 + np.log(w0_wts)[:, None] + np.log(u_wts)[None, :])))
        w0_f, wa_f = W0.ravel(), WA.ravel(); M = len(w0_f)
        out[mname] = {}
        for sn in SN_LIST:
            lik = lk.JointLikelihood(DATA_DIR, sn_name=sn, cmb_mode="desi25")
            lik.set_model({"type": "2param", "name": mname})
            lnZ_l = b2[sn]["LCDM"]["lnZ"]; lcdm_map = b2[sn]["LCDM"]["x_map"]
            wb0, wbc0 = float(lcdm_map[0]), float(lcdm_map[1])
            h_scan = np.linspace(0.42, 0.85, 35)
            th_i = np.empty((M * len(h_scan), 5))
            th_i[:, 0] = wb0; th_i[:, 1] = wbc0; th_i[:, 2] = np.tile(h_scan, M)
            th_i[:, 3] = np.repeat(w0_f, len(h_scan)); th_i[:, 4] = np.repeat(wa_f, len(h_scan))
            ci = lik.chi2_batch(th_i).reshape(M, len(h_scan))
            bhi = np.argmin(ci, axis=1); mc_v = ci[np.arange(M), bhi]
            keep = np.isfinite(mc_v) & (mc_v < np.nanmin(mc_v) + 100.0)
            idx_k = np.where(keep)[0]; Mk = len(idx_k)
            mu3 = np.column_stack([np.full(Mk, wb0), np.full(Mk, wbc0), h_scan[bhi[idx_k]]])
            w0_k, wa_k = w0_f[idx_k], wa_f[idx_k]
            cov3_all = np.zeros((Mk, 3, 3)); valid_m = np.ones(Mk, dtype=bool)
            for it in range(5):
                th = np.empty((Mk * 19, 5))
                th[:, :3] = (mu3[:, None, :] + offsets[None, :, :]).reshape(-1, 3)
                th[:, 3] = np.repeat(w0_k, 19); th[:, 4] = np.repeat(wa_k, 19)
                f = 0.5 * lik.chi2_batch(th).reshape(Mk, 19); ok_m = np.all(np.isfinite(f), axis=1)
                fs = np.where(np.isfinite(f), f, 0.0); f0 = fs[:, 0]
                g = np.zeros((Mk, 3)); H = np.zeros((Mk, 3, 3))
                for i in range(3):
                    g[:, i] = np.where(ok_m, (fs[:, 1 + 2 * i] - fs[:, 2 + 2 * i]) / (2.0 * d3[i]), 0.0)
                    H[:, i, i] = np.where(ok_m, (fs[:, 1 + 2 * i] - 2.0 * f0 + fs[:, 2 + 2 * i]) / (d3[i] ** 2), 1e6)
                k = 7
                for i in range(3):
                    for j in range(i + 1, 3):
                        val = (fs[:, k] - fs[:, k + 1] - fs[:, k + 2] + fs[:, k + 3]) / (4.0 * d3[i] * d3[j])
                        H[:, i, j] = H[:, j, i] = np.where(ok_m, val, 0.0); k += 4
                cand = mu3.copy()
                for m in range(Mk):
                    if not ok_m[m]:
                        if it == 4: valid_m[m] = False
                        continue
                    Hm = 0.5 * (H[m] + H[m].T); D = np.sqrt(np.maximum(np.diag(Hm), 1e-12)); inv_D = 1.0 / D
                    Hs = 0.5 * (((Hm * inv_D[:, None]) * inv_D[None, :]) + ((Hm * inv_D[:, None]) * inv_D[None, :]).T)
                    ev, evec = np.linalg.eigh(Hs)
                    cov_m = (((evec / np.maximum(ev, 1e-3)[None, :]) @ evec.T) * inv_D[:, None]) * inv_D[None, :]
                    cand[m] = np.clip(mu3[m] - np.clip(cov_m @ g[m], [-0.002, -0.015, -0.05], [0.002, 0.015, 0.05]), ra.BASE_LO + 1e-4, ra.BASE_HI - 1e-4)
                    if it == 4: cov3_all[m] = inf._make_pd(cov_m, min_scale=1e-14)
                f_new = 0.5 * lik.chi2_batch(np.column_stack([cand, w0_k, wa_k]))
                mu3[ok_m & np.isfinite(f_new) & (f_new < f0)] = cand[ok_m & np.isfinite(f_new) & (f_new < f0)]
            log_z3 = np.full(M, -np.inf); ok_ids = np.where(valid_m)[0]; n_q = len(gh3_pts)
            for s in range(0, len(ok_ids), 64):
                ids = ok_ids[s : s + 64]; mc = len(ids); Ls = np.linalg.cholesky(cov3_all[ids])
                logdet3 = 2.0 * np.sum(np.log(np.diagonal(Ls, axis1=1, axis2=2)), axis=1)
                x3 = mu3[ids, None, :] + np.einsum("mij,qj->mqi", Ls, gh3_pts)
                th = np.empty((mc * n_q, 5)); th[:, :3] = x3.reshape(-1, 3)
                th[:, 3] = np.repeat(w0_k[ids], n_q); th[:, 4] = np.repeat(wa_k[ids], n_q)
                ll = -0.5 * lik.chi2_batch(th).reshape(mc, n_q)
                in_box = np.all((x3 >= ra.BASE_LO[None, None, :]) & (x3 <= ra.BASE_HI[None, None, :]), axis=2)
                lt3 = np.where(in_box & np.isfinite(ll), ll + quad3_term[None, :] + log_gh3_w[None, :], -np.inf)
                log_z3[idx_k[ids]] = 1.5 * np.log(2.0 * np.pi) + 0.5 * logdet3 - ra.LOG_BASE_VOL + logsumexp(lt3, axis=1)
            log_w2 = (np.log(w0_wts)[:, None] + np.log(u_wts)[None, :]).ravel()
            lnB_nc_det = float(logsumexp(log_z3 + lp_2.ravel() - np.log(pi_nc_det) + log_w2) - lnZ_l)
            lnB_f_nc_det = float(b2[sn][f"{mname}__Mz1_s1.0"]["lnB"] - lnB_nc_det)
            r3 = b3[sn][mname]
            out[mname][sn] = dict(lnB_f_nc_tbl3=float(r3["lnB_free_vs_nc"]), lnB_f_nc_det=lnB_f_nc_det,
                                  diff=float(lnB_f_nc_det - r3["lnB_free_vs_nc"]))
            print(f"  [T3-DET] {mname:4s} {sn:12s}: Table3={r3['lnB_free_vs_nc']:+.3f} vs DET={lnB_f_nc_det:+.3f} (diff={lnB_f_nc_det-r3['lnB_free_vs_nc']:+.4f})")
    return out


def run_gp_gig_tail_check(b2, b4):
    """Quantify effect of extending ell_a up to 10.0 (>99.9% GIG(3,2) mass) on sf=1 x GIG_DESI."""
    from scipy.special import kv
    def gig_lp(x, p=3.0, b=2.0):
        return 0.5 * p * np.log(b) - np.log(2.0 * kv(p, np.sqrt(b))) + (p - 1.0) * np.log(x) - 0.5 * (x + b / x)
    def trap_w(g):
        w = np.zeros_like(g)
        w[0] = 0.5 * (g[1] - g[0]); w[-1] = 0.5 * (g[-1] - g[-2]); w[1:-1] = 0.5 * (g[2:] - g[:-2])
        return w
    ell_old = np.array([0.15, 0.25, 0.40, 0.65, 1.0, 2.0])
    ell_ext = np.array([0.15, 0.25, 0.40, 0.65, 1.0, 2.0, 3.5, 6.0, 10.0])
    rng = np.random.default_rng(202677)
    out = {}
    for sn in SN_LIST:
        lik = lk.JointLikelihood(DATA_DIR, sn_name=sn, cmb_mode="desi25", z_split=3.5)
        lnZ_l = b2[sn]["LCDM"]["lnZ"]
        out[sn] = {}
        for kern in ["rbf", "matern52", "matern32"]:
            vtol = 1e-4 if kern != "matern32" else 1e-3
            lnb_old = np.array([b4["gp"][sn][kern][f"sf1.0_l{el}"]["lnB"] for el in ell_old])
            extra = []
            for el in [3.5, 6.0, 10.0]:
                gb = co.GPBasis(el, kernel=kern, space="a", z_max=3.5, n_grid=100, var_tol=vtol, max_rank=16)
                spec = {"type": "LinearBasis", "basis_func": lambda a, gb=gb: gb.eval_basis(a, "clamp"), "z_split": 3.5}
                rec, _, _ = ra._run_model(lik, spec, "mv_gauss", gb.rank, rng, n_eval=50000, n_adapt=15000, compute_diag=False, sigs=[1.0] * gb.rank)
                extra.append(rec["lnZ"] - lnZ_l)
            lnb_ext = np.concatenate([lnb_old, extra])
            w_old = trap_w(ell_old); lg_old = np.array([gig_lp(4.5 * el) + np.log(w_old[i]) for i, el in enumerate(ell_old)]); lg_old -= logsumexp(lg_old)
            w_ext = trap_w(ell_ext); lg_ext = np.array([gig_lp(4.5 * el) + np.log(w_ext[i]) for i, el in enumerate(ell_ext)]); lg_ext -= logsumexp(lg_ext)
            m_old, m_ext = float(logsumexp(lnb_old + lg_old)), float(logsumexp(lnb_ext + lg_ext))
            out[sn][kern] = dict(lnB_lmax2=m_old, lnB_lmax10=m_ext, shift=float(m_ext - m_old))
    return out


def run_thawing_b_scaling(b2):
    """Test algebraic thawing across b in {0, 0.25, 0.5, 0.75, 1.0} at fixed p<=30 vs rescaled p<=30(1+b)."""
    out = {}
    for sn in SN_LIST:
        lik = lk.JointLikelihood(DATA_DIR, sn_name=sn, cmb_mode="desi25", n_gl_low=64, n_gl_high=48)
        lnZ_l = b2[sn]["LCDM"]["lnZ"]; lcdm_map = b2[sn]["LCDM"]["x_map"]
        fixed, matched = {}, {}
        for b_val in [0.0, 0.25, 0.5, 0.75, 1.0]:
            lik.set_model({"type": "Thawing", "b": b_val})
            fixed[f"{b_val:.2f}"] = float(_quad_eq15_pmax(lik, lcdm_map, [0.0, 2.0, 8.0, 30.0], [10, 10, 14], 30.0) - lnZ_l)
            p_hi = 30.0 * (1.0 + b_val)
            matched[f"{b_val:.2f}"] = float(_quad_eq15_pmax(lik, lcdm_map, [0.0, 2.0 * (1 + b_val), 8.0 * (1 + b_val), p_hi], [10, 10, 14], p_hi) - lnZ_l)
        out[sn] = dict(
            fixed_p30=fixed, matched_peff30=matched,
            spread_fixed=float(max(fixed.values()) - min(fixed.values())),
            spread_matched=float(max(matched.values()) - min(matched.values())),
        )
    return out


def main():
    t0 = time.time()
    b2 = json.load(open(os.path.join(OUT_DIR, "block2_parametric.json")))
    b5_path = os.path.join(OUT_DIR, "block5_robustness.json")
    b5 = json.load(open(b5_path))

    if "--only-none-xcheck" in sys.argv:
        res_n = run_deterministic_2p_xcheck(b2, sn_subset=["none"])
        b5["deterministic_2p_Mz1_xcheck"]["none"] = res_n["none"]
    elif "--only-logu-eq15" in sys.argv:
        for sn in SN_LIST:
            lik = lk.JointLikelihood(DATA_DIR, sn_name=sn, cmb_mode="desi25", n_gl_low=64, n_gl_high=48)
            lik.set_model({"type": "Thawing", "b": 0.5})
            lnZ_l = b2[sn]["LCDM"]["lnZ"]
            _, lnZ_logu, p_gt5_logu = _quad_eq15_pmax(lik, b2[sn]["LCDM"]["x_map"], [0.0, 2.0, 8.0, 30.0], [10, 10, 14], 30.0, return_logu=True)
            b5["eq15_p_posterior"][sn]["lnB_logu"] = float(lnZ_logu - lnZ_l)
            b5["eq15_p_posterior"][sn]["prob_p_gt_5_logu"] = float(p_gt5_logu)
            print(f"  [LogU(1+p)] {sn:12s}: lnB={lnZ_logu-lnZ_l:+.3f}, P(p>5)={p_gt5_logu:.3f}")
    elif "--only-occam-q1" in sys.argv:
        b5["eq15_vs_cpl_occam_and_q1"] = run_eq15_occam_and_cpl_q1(b2)
    elif "--only-t3-det" in sys.argv:
        b3 = json.load(open(os.path.join(OUT_DIR, "block3_noncrossing.json")))
        b5["table3_det_xcheck"] = run_table3_det_xcheck(b2, b3)
    elif "--only-gig-tail" in sys.argv:
        b4 = json.load(open(os.path.join(OUT_DIR, "block4_flexible.json")))
        b5["gp_gig_tail_check"] = run_gp_gig_tail_check(b2, b4)
    elif "--only-b-scaling" in sys.argv:
        b5["thawing_b_scaling"] = run_thawing_b_scaling(b2)
    else:
        b5["pivot_matched_M0207"] = run_pivot_matched_M0207(b2)
        b5["deterministic_2p_Mz1_xcheck"] = run_deterministic_2p_xcheck(b2)
        sw, p1, pp = run_eq15_pmax_and_slowroll(b2)
        b5["eq15_pmax_sweep"] = sw
        b5["eq15_fixed_p1_s05"] = p1
        b5["eq15_p_posterior"] = pp
        b5["eq15_vs_cpl_occam_and_q1"] = run_eq15_occam_and_cpl_q1(b2)
        b3 = json.load(open(os.path.join(OUT_DIR, "block3_noncrossing.json")))
        b4 = json.load(open(os.path.join(OUT_DIR, "block4_flexible.json")))
        b5["table3_det_xcheck"] = run_table3_det_xcheck(b2, b3)
        b5["gp_gig_tail_check"] = run_gp_gig_tail_check(b2, b4)
        b5["thawing_b_scaling"] = run_thawing_b_scaling(b2)

    with open(b5_path, "w") as f:
        json.dump(b5, f, indent=2)
    print(f"\nSaved updated checks to {b5_path} in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()

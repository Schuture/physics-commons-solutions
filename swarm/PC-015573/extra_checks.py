#!/usr/bin/env python3
"""
Supplementary reproducible checks for PC-015573:
  1. Midpoint vs endpoint grid convergence (Default box, n = 15, 30, 60, 120) for R_mix_PLR.
  2. Direct-22D vs Chebyshev-15D SN fission equivalence check (Union3.1, 20 identical draws).
  3. Data-fission split-ratio tau sensitivity (tau = 1.0, sqrt(2), 2.0) across all 5 SN samples.
  4. Exact published full-CMB+lensing Laplace-scaled upper-bound check for BOTH primary
     proved E_fiss (exact linear exponent factor 4/11 * gap) AND approximate R_mix_PLR (0.5 * gap).
  5. Exact r_d calibration check against Planck 2018 Table 2.
  6. Exact nonlinear tilted-IS 6x6 Default-box and 5x5 Narrow-box sweeps of R_PLR on
     DR2 + Union3 (2023) + CamSpec PR4 at the LCDM best fit (separating interior >1 exceedances
     from Phi-boundary clipping).
  7. Deterministic distribution-free cross-probe test martingale E_chain (CMB->BAO->SN & CMB->SN->BAO).
  8. High-precision M=4000 E_fiss verification on the 5 headline DR2+PR4 tuples and DR2+DESY5+P18.
  9. Correlated 2-era sequential null simulation (N=500 correlated LambdaCDM release histories).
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
from scipy.optimize import minimize
from scipy.special import logsumexp
from scipy.stats import spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cosmology_likelihoods import (
    load_desi, load_all_sn, load_all_cmb,
    OMEGA_NU_H2, z_star_recfast, sound_horizon, dm_batch_at_z, dm_grid_batch, _GL8_X, _GL8_W, E_cpl,
)
from sequential_evalue import (
    BOX_PRIORS, box_grid, JointLikelihood, eval_grid, PHI_LO, PHI_HI,
)
from data_fission_evalue import TAU_CANONICAL, _sn_fission_decomp, eval_fission_evalue, eval_aniso_box_evalue


def midpoint_grid(box, n=30):
    w0_min, w0_max, wa_min, wa_max = box
    dw0 = (w0_max - w0_min) / n
    dwa = (wa_max - wa_min) / n
    w0 = np.linspace(w0_min + 0.5 * dw0, w0_max - 0.5 * dw0, n)
    wa = np.linspace(wa_min + 0.5 * dwa, wa_max - 0.5 * dwa, n)
    W0, WA = np.meshgrid(w0, wa, indexing="ij")
    return np.stack([W0.ravel(), WA.ravel()], axis=1)


def nonlinear_plr_box_sweep(dr2, u3, cmb, box, n_grid, n_is=160, seed=202631):
    """Exact nonlinear tilted-IS sweep of R_PLR over an n_grid x n_grid box at LCDM best fit."""
    cov_u3 = np.linalg.inv(u3.invcov_raw)
    P_sn = np.zeros((u3.nsn - 1, u3.nsn)); P_sn[:, 0] = -1.0; P_sn[np.arange(u3.nsn - 1), np.arange(1, u3.nsn)] = 1.0
    cov_sn_p = P_sn @ cov_u3 @ P_sn.T
    C = np.zeros((37, 37)); C[:13, :13] = dr2.cov; C[13:34, 13:34] = cov_sn_p; C[34:, 34:] = cmb.cov
    C_inv = np.linalg.inv(C); L_cov = np.linalg.cholesky(C); L_inv = np.linalg.inv(L_cov)

    def mv37(om, h, obh2, w0_arr, wa_arr):
        K = len(w0_arr)
        vb = dr2.theory_batch(om, h, obh2, w0_arr, wa_arr)
        chi, _ = dm_grid_batch(u3._int_grid, om, h, w0_arr, wa_arr)
        g = 5.0 * np.log10(chi[:, 1:] / u3.cheb_z[None, :])
        mu = (u3._B @ g.T).T + u3.log1pzhel_5[None, :] + 5.0 * np.log10(u3.zhd)[None, :]
        omh2 = om * h * h; ocb = omh2 - OMEGA_NU_H2; zs = z_star_recfast(obh2, omh2)
        rs = sound_horizon(zs, obh2, ocb, n_gl=64)
        dm = dm_batch_at_z(zs, om, h, w0_arr, wa_arr, n_gl=64)
        vc = np.stack([rs / dm, np.full(K, obh2), np.full(K, ocb)], axis=1)
        return np.concatenate([vb, (P_sn @ mu.T).T, vc], axis=1)

    jl_real = JointLikelihood(dr2, u3, cmb)
    _, phi_best = jl_real.profile_phi(-1.0, 0.0, tight=True)
    mu0_best = mv37(*phi_best, np.array([-1.0]), np.array([0.0]))[0]

    def prof_y(y, w0, wa, x0):
        jlm = JointLikelihood(dr2, u3, cmb)
        jlm.bao_val = y[:13]
        jlm.sn_y_red = np.concatenate([[0.0], y[13:34]]) - u3.log1pzhel_5 - 5.0 * np.log10(u3.zhd)
        jlm.cmb_mean = y[34:]
        c, p = jlm.profile_batch_lm(np.array([w0]), np.array([wa]), x0, max_iter=15)
        return float(c[0]), p[0]

    eps = np.array([2e-4, 2e-4, 5e-6])
    def jac_37(phi, w0, wa):
        J = np.empty((37, 3))
        for j in range(3):
            dp = np.zeros(3); dp[j] = eps[j]
            J[:, j] = (mv37(*(phi + dp), np.array([w0]), np.array([wa]))[0] -
                       mv37(*(phi - dp), np.array([w0]), np.array([wa]))[0]) / (2.0 * eps[j])
        return J

    grid = box_grid(box, n=n_grid)
    rng = np.random.default_rng(seed)
    zs_common = rng.standard_normal((37, n_is))
    pts = []
    n_sig = 0
    for w0, wa in grid:
        _, pk_m = prof_y(mu0_best, w0, wa, phi_best)
        y_mode = mv37(*pk_m, np.array([w0]), np.array([wa]))[0]
        for _ in range(15):
            _, p0_c = prof_y(y_mode, -1.0, 0.0, phi_best)
            _, pk_c = prof_y(y_mode, w0, wa, pk_m)
            m0_c = mv37(*p0_c, np.array([-1.0]), np.array([0.0]))[0]
            mk_c = mv37(*pk_c, np.array([w0]), np.array([wa]))[0]
            y_next = mu0_best + mk_c - m0_c
            y_mode = 0.5 * y_mode + 0.5 * y_next
            if np.linalg.norm(L_inv @ (y_next - y_mode)) < 1e-5:
                break
        at_bnd = bool(np.any(pk_c <= PHI_LO + 2e-4) or np.any(pk_c >= PHI_HI - 2e-4))
        A0_t = L_inv @ jac_37(p0_c, -1.0, 0.0)
        Ak_t = L_inv @ jac_37(pk_c, w0, wa)
        Q0_t, _ = np.linalg.qr(A0_t); Qk_t, _ = np.linalg.qr(Ak_t)
        B_tilt = np.eye(37) + Q0_t @ Q0_t.T - Qk_t @ Qk_t.T
        if np.linalg.eigvalsh(B_tilt)[0] <= 0.05:
            B_tilt = np.eye(37)
        S_tilt = L_cov @ np.linalg.inv(B_tilt) @ L_cov.T
        L_tilt = np.linalg.cholesky(S_tilt)
        ld_diff = float(np.linalg.slogdet(S_tilt)[1] - np.linalg.slogdet(C)[1])
        ws = np.empty(n_is)
        for m in range(n_is):
            y = y_mode + L_tilt @ zs_common[:, m]
            c_p0 = float((y - mu0_best) @ C_inv @ (y - mu0_best))
            c_q = float(zs_common[:, m] @ zs_common[:, m])
            c0_m, _ = prof_y(y, -1.0, 0.0, p0_c)
            ck_m, _ = prof_y(y, w0, wa, pk_c)
            ws[m] = np.exp(np.clip(0.5 * ld_diff - 0.5 * (c_p0 - c0_m + ck_m - c_q), -700, 100))
        mv = float(np.mean(ws))
        sv = float(np.std(ws, ddof=1) / np.sqrt(n_is))
        if mv - 3.0 * sv > 1.0:
            n_sig += 1
        pts.append({"w0": float(w0), "wa": float(wa), "at_bnd": at_bnd, "lin": float(np.exp(0.5 * ld_diff)), "mean": mv, "se": sv})
    ms = np.array([p["mean"] for p in pts])
    ss = np.array([p["se"] for p in pts])
    im = np.array([not p["at_bnd"] for p in pts])
    return {
        "n_pts": len(pts),
        "n_interior": int(im.sum()),
        "n_above_1_3sigma": n_sig,
        "mean_all": float(np.mean(ms)),
        "se_all": float(np.sqrt(np.sum(ss ** 2)) / len(ms)),
        "mean_interior": float(np.mean(ms[im])),
        "se_interior": float(np.sqrt(np.sum(ss[im] ** 2)) / im.sum()),
        "max_pt": pts[int(np.argmax(ms))],
    }


def eval_chain_martingale(dr2, sns, cmb, grid30):
    """Deterministic, distribution-free cross-probe test martingale E_chain:
    E_2(D_BAO | D_CMB) * E_3(D_SN | D_CMB, D_BAO) and reverse ordering CMB -> SN -> BAO.
    Valid by the tower property of conditional expectation across independent probes."""
    w0_arr, wa_arr = grid30[:, 0], grid30[:, 1]
    J = len(grid30)
    jl_c = JointLikelihood(None, None, cmb)
    _, phi0_c = jl_c.profile_phi(-1.0, 0.0, tight=True)
    _, phi1_c = jl_c.profile_batch_lm(w0_arr, wa_arr, phi0_c, max_iter=15)

    jl_b = JointLikelihood(dr2, None, None)
    c0_b, _ = jl_b.profile_phi(-1.0, 0.0, x0=np.array([0.298, 0.68, 0.02235]), tight=True)
    E_b_given_c = float(np.exp(logsumexp(-0.5 * (jl_b.forward_batch(w0_arr, wa_arr, phi1_c)[0] - c0_b)) - np.log(J)))

    jl_bc = JointLikelihood(dr2, None, cmb)
    _, phi0_bc = jl_bc.profile_phi(-1.0, 0.0, tight=True)
    c1_bc, phi1_bc = jl_bc.profile_batch_lm(w0_arr, wa_arr, phi0_bc, max_iter=15)
    ev_bc, _ = np.linalg.eigh(jl_bc.hessian_phi_batch(phi1_bc, w0_arr, wa_arr))
    ok_bc = np.all(ev_bc > 0, axis=1)
    lm_bc = np.where(ok_bc, -0.5 * c1_bc - 0.5 * np.sum(np.log(np.where(ok_bc[:, None], np.maximum(ev_bc, 1e-6), 1.0)), axis=1), -np.inf)
    lw_bc = lm_bc - logsumexp(lm_bc)

    out = {}
    for sname in ["Pantheon+", "DES-Dovekie", "Union3.1", "Union3", "DESY5"]:
        sn = sns[sname]
        jl_s = JointLikelihood(None, sn, None)
        c0_s = float(minimize(lambda x: sn.chi2(x[0], -1.0, 0.0), [0.33], bounds=[(0.12, 0.65)], method="L-BFGS-B").fun)
        E_s_given_bc = float(np.exp(logsumexp(lw_bc - 0.5 * (jl_s.forward_batch(w0_arr, wa_arr, phi1_bc)[0] - c0_s))))
        E_s_given_c = float(np.exp(logsumexp(-0.5 * (jl_s.forward_batch(w0_arr, wa_arr, phi1_c)[0] - c0_s)) - np.log(J)))

        jl_sc = JointLikelihood(None, sn, cmb)
        _, phi0_sc = jl_sc.profile_phi(-1.0, 0.0, tight=True)
        c1_sc, phi1_sc = jl_sc.profile_batch_lm(w0_arr, wa_arr, phi0_sc, max_iter=15)
        ev_sc, _ = np.linalg.eigh(jl_sc.hessian_phi_batch(phi1_sc, w0_arr, wa_arr))
        ok_sc = np.all(ev_sc > 0, axis=1)
        lm_sc = np.where(ok_sc, -0.5 * c1_sc - 0.5 * np.sum(np.log(np.where(ok_sc[:, None], np.maximum(ev_sc, 1e-6), 1.0)), axis=1), -np.inf)
        lw_sc = lm_sc - logsumexp(lm_sc)
        E_b_given_sc = float(np.exp(logsumexp(lw_sc - 0.5 * (jl_b.forward_batch(w0_arr, wa_arr, phi1_sc)[0] - c0_b))))

        out[sname] = {
            "E_B_given_C": E_b_given_c, "E_S_given_BC": E_s_given_bc, "E_chain_C_B_S": E_b_given_c * E_s_given_bc,
            "E_S_given_C": E_s_given_c, "E_B_given_SC": E_b_given_sc, "E_chain_C_S_B": E_s_given_c * E_b_given_sc,
            "E_chain_avg2": 0.5 * (E_b_given_c * E_s_given_bc + E_s_given_c * E_b_given_sc),
        }
    return out


def correlated_2era_null_audit(dr1, dr2, u3, u31, p18, pr4, n_hist=500, seed=20263199):
    """Verify sequential release-merging validity under realistic cross-release correlations:
    Era 1 (DR1+Union3+P18) and Era 2 (DR2+Union3.1+PR4) with rho_B=0.70, rho_S=0.85, rho_C=0.90."""
    tau = TAU_CANONICAL; s2 = 1.0 + 1.0 / tau ** 2
    phi_s = np.array([0.3153, 0.6736, 0.02237])
    jl1, jl2 = JointLikelihood(dr1, u3, p18), JointLikelihood(dr2, u31, pr4)
    Lb1, Lb2 = np.linalg.cholesky(dr1.cov), np.linalg.cholesky(dr2.cov)
    Lc1, Lc2 = np.linalg.cholesky(p18.cov), np.linalg.cholesky(pr4.cov)
    LQ1, Qp1, rs1 = _sn_fission_decomp(u3)
    LQ2, Qp2, rs2 = _sn_fission_decomp(u31)
    rng = np.random.default_rng(seed)

    def corr_pair(d1, d2, rho):
        dmin = min(d1, d2)
        u1 = rng.standard_normal((d1, n_hist))
        u2 = rng.standard_normal((d2, n_hist))
        u2[:dmin] = rho * u1[:dmin] + np.sqrt(1.0 - rho ** 2) * u2[:dmin]
        return u1, u2

    ub1, ub2 = corr_pair(len(dr1.z), len(dr2.z), 0.70)
    us1, us2 = corr_pair(rs1, rs2, 0.85)
    uc1, uc2 = corr_pair(3, 3, 0.90)
    zb1_u, zb2_u = corr_pair(len(dr1.z), len(dr2.z), 0.50)
    zs1_u, zs2_u = corr_pair(rs1, rs2, 0.50)
    zc1_u, zc2_u = corr_pair(3, 3, 0.50)

    def sim_era(jl, bao, sn, cmb, Lb, LQ, Qp, Lc, ub, us, uc, zbu, zsu, zcu):
        _, b0, g0, c0, _ = jl.forward_batch(np.array([-1.0]), np.array([0.0]), phi_s[None, :])
        v0 = sn._Q @ g0[0]
        eb, ev, ec = (Lb @ ub).T, (LQ @ us).T, (Lc @ uc).T
        zb, zv, zc = (Lb @ zbu).T, (LQ @ zsu).T, (Lc @ zcu).T
        b1, b2 = b0 + eb + tau * zb, b0 + eb - (1.0 / tau) * zb
        v1, v2 = v0 + ev + tau * zv, v0 + ev - (1.0 / tau) * zv
        c1, c2 = c0 + ec + tau * zc, c0 + ec - (1.0 / tau) * zc
        c0s1 = np.einsum("mi,ij,mj->m", v1, Qp, v1)
        c0s2 = np.einsum("mi,ij,mj->m", v2, Qp, v2)
        nb = len(bao.z)
        lo5 = np.array([PHI_LO[0] + 1e-5, PHI_LO[1] + 1e-5, PHI_LO[2] + 1e-5, -1.5, -2.0])
        hi5 = np.array([PHI_HI[0] - 1e-5, PHI_HI[1] - 1e-5, PHI_HI[2] - 1e-5, -0.5,  1.0])

        def ev_m(params, bd, vd, c0d, cd):
            _, bt, gt, ct, inv = jl.forward_batch(params[:, 3], params[:, 4], params[:, :3])
            rb = bd - bt; rc = ct - cd
            tot = (np.einsum("mi,ij,mj->m", rb, bao.invcov, rb)
                   + c0d - 2.0 * np.sum(vd * gt, axis=1) + np.einsum("mi,ij,mj->m", gt, sn._Q, gt)
                   + np.einsum("mi,ij,mj->m", rc, cmb.invcov, rc))
            tot[inv | ~np.isfinite(tot)] = 1e12
            return tot, bt, gt, ct, inv

        def slv(init_p, bd, vd, c0d, cd, fidx, max_iter=25):
            p = np.tile(init_p, (n_hist, 1)).astype(np.float64); nf = len(fidx)
            ea = np.array([2e-4, 2e-4, 5e-6, 1e-3, 3e-3]); ms = np.array([0.05, 0.05, 0.0015, 0.25, 0.60])
            chi, bt, gt, ct, _ = ev_m(p, bd, vd, c0d, cd); lam = np.full(n_hist, 1e-2)
            for it in range(max_iter):
                Jb = np.empty((n_hist, nb, nf)); Jg = np.empty((n_hist, 16, nf)); Jc = np.empty((n_hist, 3, nf))
                for k, idx in enumerate(fidx):
                    pp = p.copy(); pp[:, idx] += ea[idx]
                    _, bj, gj, cj, _ = ev_m(pp, bd, vd, c0d, cd)
                    Jb[:, :, k] = (bj - bt) / ea[idx]; Jg[:, :, k] = (gj - gt) / ea[idx]; Jc[:, :, k] = (cj - ct) / ea[idx]
                grad = (2 * np.einsum("mia,ij,mj->ma", Jb, bao.invcov, bt - bd)
                        + 2 * np.einsum("mia,mi->ma", Jg, gt @ sn._Q - vd)
                        + 2 * np.einsum("mia,ij,mj->ma", Jc, cmb.invcov, ct - cd))
                GN = (2 * np.einsum("mia,ij,mjb->mab", Jb, bao.invcov, Jb)
                      + 2 * np.einsum("mia,ij,mjb->mab", Jg, sn._Q, Jg)
                      + 2 * np.einsum("mia,ij,mjb->mab", Jc, cmb.invcov, Jc))
                diag = np.maximum(np.diagonal(GN, axis1=1, axis2=2), 1e-4)
                H = GN.copy()
                for k in range(nf):
                    H[:, k, k] += lam * diag[:, k] + 1e-4
                st = -np.linalg.solve(H, grad[:, :, None])[:, :, 0]
                pn = p.copy()
                for k, idx in enumerate(fidx):
                    pn[:, idx] = np.clip(p[:, idx] + np.clip(st[:, k], -ms[idx], ms[idx]), lo5[idx], hi5[idx])
                cn, bn, gn, cmn, invn = ev_m(pn, bd, vd, c0d, cd)
                acc = (~invn) & (cn < chi); dlt = chi - cn
                p[acc] = pn[acc]; chi[acc] = cn[acc]; bt[acc] = bn[acc]; gt[acc] = gn[acc]; ct[acc] = cmn[acc]
                lam[acc] = np.maximum(lam[acc] * 0.3, 1e-8); lam[~acc] = np.minimum(lam[~acc] * 5.0, 1e8)
                if it >= 5 and np.max(np.where(acc, dlt, 0.0)) < 1e-5:
                    break
            return chi, p

        c2_na, _ = slv(np.array([0.31, 0.675, 0.02235, -1.0, 0.0]), b2, v2, c0s2, c2, [0, 1, 2])
        c2_nb, _ = slv(np.concatenate([phi_s, [-1.0, 0.0]]), b2, v2, c0s2, c2, [0, 1, 2])
        c2_n = np.minimum(c2_na, c2_nb)
        c1_a, p1_a = slv(np.array([0.31, 0.675, 0.02235, -0.85, -0.50]), b1, v1, c0s1, c1, [0, 1, 2, 3, 4])
        c1_b, p1_b = slv(np.array([0.31, 0.675, 0.02235, -1.00,  0.00]), b1, v1, c0s1, c1, [0, 1, 2, 3, 4])
        p1 = np.where((c1_b < c1_a)[:, None], p1_b, p1_a)
        c2_a = ev_m(p1, b2, v2, c0s2, c2)[0]
        return np.exp(-0.5 * (c2_a - c2_n) / s2)

    e1 = sim_era(jl1, dr1, u3, p18, Lb1, LQ1, Qp1, Lc1, ub1, us1, uc1, zb1_u, zs1_u, zc1_u)
    e2 = sim_era(jl2, dr2, u31, pr4, Lb2, LQ2, Qp2, Lc2, ub2, us2, uc2, zb2_u, zs2_u, zc2_u)
    S_eq = 0.5 * e1 + 0.5 * e2
    S_fut = (1.0 / 9.0) * e1 + (3.0 / 9.0) * e2
    rho_sp = float(spearmanr(e1, e2).statistic)
    return {
        "n_histories": n_hist,
        "spearman_corr_E1_E2": rho_sp,
        "E1_mean": float(np.mean(e1)), "E1_se": float(np.std(e1, ddof=1) / np.sqrt(n_hist)),
        "E2_mean": float(np.mean(e2)), "E2_se": float(np.std(e2, ddof=1) / np.sqrt(n_hist)),
        "S_eq_mean": float(np.mean(S_eq)), "S_eq_se": float(np.std(S_eq, ddof=1) / np.sqrt(n_hist)),
        "S_eq_P_ge_20": float(np.mean(S_eq >= 20.0)), "S_eq_max": float(np.max(S_eq)),
        "S_fut_mean": float(np.mean(S_fut)), "S_fut_se": float(np.std(S_fut, ddof=1) / np.sqrt(n_hist)),
        "S_fut_P_ge_20": float(np.mean(S_fut >= 20.0)), "S_fut_max": float(np.max(S_fut)),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bao-dir", required=True)
    ap.add_argument("--sn-dir", required=True)
    ap.add_argument("--main-json", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    t0 = time.time()
    main_res = json.loads(Path(args.main_json).read_text())
    mat = main_res["matrix_36"]
    dr1 = load_desi("DR1", args.bao_dir)
    dr2 = load_desi("DR2", args.bao_dir)
    sns = load_all_sn(args.sn_dir)
    cmbs = load_all_cmb()
    cmb = cmbs["CamSpec_PR4"]
    default_box = BOX_PRIORS["Default"]

    print("=== 1. Midpoint vs endpoint convergence (DR2 + SN + CamSpec_PR4, approx R_mix_PLR) ===", flush=True)
    mid_conv = {}
    for sname in ["Pantheon+", "DES-Dovekie", "Union3.1", "DESY5"]:
        jl = JointLikelihood(dr2, sns[sname], cmb)
        mid_conv[sname] = {}
        for gn in [15, 30, 60]:
            ev_m = eval_grid(jl, midpoint_grid(default_box, n=gn), do_gh=False, verify_lm=True)
            mid_conv[sname][str(gn)] = ev_m["R_mix_PLR"]
        ep120 = main_res["convergence"]["grid_n"][sname]["120"]
        mid_conv[sname]["ep_120"] = ep120
        mid_conv[sname]["ratio_ep30_to_ep120"] = main_res["convergence"]["grid_n"][sname]["30"] / ep120
        mid_conv[sname]["ratio_mid30_to_mid60"] = mid_conv[sname]["30"] / mid_conv[sname]["60"]
        print(f"  {sname:12s}: mid15={mid_conv[sname]['15']:.5f} mid30={mid_conv[sname]['30']:.5f} mid60={mid_conv[sname]['60']:.5f} ep120={ep120:.5f}", flush=True)

    print("\n=== 2. Direct-22D vs Chebyshev-15D SN fission equivalence (Union3.1, 20 draws) ===", flush=True)
    u31 = sns["Union3.1"]
    cov_u31 = np.linalg.inv(u31.invcov_raw)
    L_full = np.linalg.cholesky(cov_u31)
    rng = np.random.default_rng(1234)
    max_diff_dchi2 = 0.0
    for _ in range(20):
        z_sn = L_full @ rng.standard_normal(u31.nsn)
        y2_full = u31.y_red - (1.0 / TAU_CANONICAL) * z_sn
        v2_cheb = u31._B.T @ (u31.invcov_marg @ y2_full)
        def exact_dir(om, w0, wa):
            zu, inv = np.unique(u31.zhd, return_inverse=True)
            edges = np.concatenate([[0.0], zu])
            lo, hi = edges[:-1, None], edges[1:, None]
            xm = 0.5 * (hi - lo) * _GL8_X[None, :] + 0.5 * (hi + lo)
            seg = 0.5 * (hi[:, 0] - lo[:, 0]) * ((1.0 / E_cpl(xm, om, 0.7, w0, wa)) @ _GL8_W)
            r = (y2_full + 5.0 * np.log10(u31.zhd)) - 5.0 * np.log10(np.cumsum(seg)[inv])
            return float(r @ (u31.invcov_marg @ r))
        d_dir = exact_dir(0.32, -0.74, -0.85) - exact_dir(0.31, -1.0, 0.0)
        g0 = 5.0 * np.log10(dm_grid_batch(u31._int_grid, 0.31, 0.7, np.array([-1.0]), np.array([0.0]))[0][0, 1:] / u31.cheb_z)
        g1 = 5.0 * np.log10(dm_grid_batch(u31._int_grid, 0.32, 0.7, np.array([-0.74]), np.array([-0.85]))[0][0, 1:] / u31.cheb_z)
        d_cheb = (-2.0 * float(v2_cheb @ g1) + float(g1 @ u31._Q @ g1)) - (-2.0 * float(v2_cheb @ g0) + float(g0 @ u31._Q @ g0))
        max_diff_dchi2 = max(max_diff_dchi2, abs(d_dir - d_cheb))
    cov_id_err = float(np.max(np.abs(u31._B.T @ u31.invcov_marg @ cov_u31 @ u31.invcov_marg @ u31._B - u31._Q)))
    cheb_fiss_check = {"max_abs_dchi2_diff_20draws": max_diff_dchi2, "max_abs_cov_minus_Q": cov_id_err}
    print(f"  max |dchi2_direct - dchi2_cheb| = {max_diff_dchi2:.2e}, max |Cov(B^T C_perp^+ Z) - Q| = {cov_id_err:.2e}", flush=True)

    print("\n=== 3. Data-fission tau sensitivity (DR2 + SN + CamSpec_PR4, Default box, M=1200) ===", flush=True)
    tau_sens = {}
    seed_t = 303000
    for sname in ["Pantheon+", "DES-Dovekie", "Union3.1", "Union3", "DESY5"]:
        jl = JointLikelihood(dr2, sns[sname], cmb)
        tau_sens[sname] = {}
        row = []
        for tlbl, tval in [("tau_1.0", 1.0), ("tau_sqrt2", TAU_CANONICAL), ("tau_2.0", 2.0)]:
            if tlbl == "tau_sqrt2":
                rec = mat[f"DR2|{sname}|CamSpec_PR4"]
                tau_sens[sname][tlbl] = {"tau": tval, "E_fiss": rec["E_fiss"], "se": rec["E_fiss_se"]}
            else:
                seed_t += 1
                f = eval_fission_evalue(jl, tau=tval, n_draws=1200, seed=seed_t, box=default_box)
                tau_sens[sname][tlbl] = {"tau": tval, "E_fiss": f["E_fiss"], "se": f["E_fiss_se"]}
            row.append(f"{tlbl}={tau_sens[sname][tlbl]['E_fiss']:.3f}±{tau_sens[sname][tlbl]['se']:.3f}")
        print(f"  {sname:12s}: " + " | ".join(row), flush=True)

    print("\n=== 4. Exact published full-CMB+lensing Laplace-scaled check ===", flush=True)
    pub_full = [
        ("Pantheon+", "Pantheon+ (2503.14738, Planck)", 10.7, 2.8),
        ("DES-Dovekie", "DES-Dovekie (2511.07517, P+ACT+SPT)", 13.5, 3.2),
        ("DES-Dovekie", "DES-Dovekie (2601.19424, Planck)", 14.3, 3.4),
        ("Union3.1", "Union3.1 UNITY1.7 (2601.19424, Planck)", 14.4, 3.4),
        ("Union3", "Union3 (2503.14738, Planck)", 17.4, 3.8),
        ("DESY5", "DESY5 (2503.14738, Planck)", 21.0, 4.2),
    ]
    full_cmb_tbl = []
    for sname, label, dc_full, sig_pub in pub_full:
        r2 = mat[f"DR2|{sname}|CamSpec_PR4"]
        r1 = mat[f"DR1|{sname}|CamSpec_PR4"]
        gap = dc_full - r2["dchi2_MAP"]
        boost_plr = float(np.exp(0.5 * gap))
        boost_fiss = float(np.exp((4.0 / 11.0) * gap))
        ef2, ef1 = r2["E_fiss"] * boost_fiss, r1["E_fiss"] * boost_fiss
        rp2, rp1 = r2["R_mix_PLR"] * boost_plr, r1["R_mix_PLR"] * boost_plr
        row = {
            "sn": sname, "source_label": label,
            "dchi2_early": r2["dchi2_MAP"], "dchi2_full_pub": dc_full, "sigma_pub": sig_pub, "gap_dchi2": gap,
            "boost_fiss": boost_fiss, "E_fiss_DR2_scaled": ef2,
            "E_fiss_eq_DR1_DR2_scaled": 0.5 * (ef1 + ef2),
            "E_fiss_fut_1_3_5_scaled": (1.0 / 9.0) * ef1 + (3.0 / 9.0) * ef2,
            "boost_plr": boost_plr, "R_PLR_DR2_scaled": rp2,
            "R_PLR_eq_DR1_DR2_scaled": 0.5 * (rp1 + rp2),
            "R_PLR_fut_1_3_5_scaled": (1.0 / 9.0) * rp1 + (3.0 / 9.0) * rp2,
        }
        full_cmb_tbl.append(row)
        print(f"  {label:40s}: E_fiss DR2~{ef2:6.2f} fut~{row['E_fiss_fut_1_3_5_scaled']:5.2f} | R_PLR DR2~{rp2:6.2f}", flush=True)

    rd_checks = []
    for lbl, ob_v, omh2_v, rd_p in [
        ("P18 TTTEEE+lowE", 0.02236, 0.14320, 147.05),
        ("P18 +lensing",    0.02237, 0.14301, 147.09),
        ("P18 +lens+BAO",   0.02242, 0.14240, 147.21),
    ]:
        ra = 55.228 * np.exp(-72.3 * (OMEGA_NU_H2 + 0.0006) ** 2) / (omh2_v ** 0.25351 * ob_v ** 0.12807)
        rb = 147.05 * (ob_v / 0.02236) ** (-0.13) * (omh2_v / 0.1432) ** (-0.23) * (3.046 / 3.04) ** (-0.1)
        rd_checks.append({"label": lbl, "planck": rd_p, "aubourg_cal": ra, "brieden_omh2": rb, "diff_aub": ra - rd_p, "diff_br": rb - rd_p})

    print("\n=== 5. Exact nonlinear tilted-IS sweeps of R_PLR (Default 6x6 & Narrow 5x5) ===", flush=True)
    nl_default = nonlinear_plr_box_sweep(dr2, sns["Union3"], cmb, BOX_PRIORS["Default"], n_grid=6, n_is=160, seed=202631)
    nl_narrow = nonlinear_plr_box_sweep(dr2, sns["Union3"], cmb, BOX_PRIORS["Narrow"], n_grid=5, n_is=160, seed=202632)
    print(f"  Default 6x6: all36={nl_default['mean_all']:.5f}±{nl_default['se_all']:.5f} | "
          f"interior({nl_default['n_interior']}/36)={nl_default['mean_interior']:.5f}±{nl_default['se_interior']:.5f} | "
          f">1 (>3s): {nl_default['n_above_1_3sigma']}/36", flush=True)
    print(f"  Narrow  5x5: all25={nl_narrow['mean_all']:.5f}±{nl_narrow['se_all']:.5f} | "
          f"interior({nl_narrow['n_interior']}/25)={nl_narrow['mean_interior']:.5f}±{nl_narrow['se_interior']:.5f} | "
          f">1 (>3s): {nl_narrow['n_above_1_3sigma']}/25", flush=True)

    print("\n=== 6. Deterministic distribution-free cross-probe test martingale (E_chain) ===", flush=True)
    chain = eval_chain_martingale(dr2, sns, cmb, box_grid(default_box, n=30))
    for sname, r in chain.items():
        print(f"  {sname:12s}: C->B->S={r['E_chain_C_B_S']:.4f} | C->S->B={r['E_chain_C_S_B']:.4f} | avg={r['E_chain_avg2']:.4f}", flush=True)

    print("\n=== 7. High-precision M=4000 E_fiss verification (headline tuples & DR2+DESY5+P18) ===", flush=True)
    hi_prec = {}
    seed_h = 505000
    for lbl, sn_name, cmb_name in [
        ("DR2|Pantheon+|CamSpec_PR4", "Pantheon+", "CamSpec_PR4"),
        ("DR2|DES-Dovekie|CamSpec_PR4", "DES-Dovekie", "CamSpec_PR4"),
        ("DR2|Union3.1|CamSpec_PR4", "Union3.1", "CamSpec_PR4"),
        ("DR2|Union3|CamSpec_PR4", "Union3", "CamSpec_PR4"),
        ("DR2|DESY5|CamSpec_PR4", "DESY5", "CamSpec_PR4"),
        ("DR2|DESY5|Planck2018_PR3", "DESY5", "Planck2018_PR3"),
    ]:
        seed_h += 1
        r = eval_fission_evalue(JointLikelihood(dr2, sns[sn_name], cmbs[cmb_name]),
                                tau=TAU_CANONICAL, n_draws=4000, seed=seed_h, box=default_box)
        hi_prec[lbl] = {"E_fiss": r["E_fiss"], "E_fiss_se": r["E_fiss_se"]}
        print(f"  {lbl:30s}: {r['E_fiss']:.4f} ± {r['E_fiss_se']:.4f}", flush=True)

    print("\n=== 8. Correlated 2-era sequential null audit (N=500) ===", flush=True)
    corr_seq = correlated_2era_null_audit(dr1, dr2, sns["Union3"], sns["Union3.1"], cmbs["Planck2018_PR3"], cmb, n_hist=500)
    print(f"  Spearman(E1,E2)={corr_seq['spearman_corr_E1_E2']:.3f} | S_eq={corr_seq['S_eq_mean']:.4f}±{corr_seq['S_eq_se']:.4f} (P>=20: {corr_seq['S_eq_P_ge_20']:.4f}) | "
          f"S_fut={corr_seq['S_fut_mean']:.4f}±{corr_seq['S_fut_se']:.4f} (P>=20: {corr_seq['S_fut_P_ge_20']:.4f})", flush=True)

    print("\n=== 9. 3D-only Anisotropic Gaussian Fission on exact 30x30 Default box (tau_par=0.7, tau_perp=inf) ===", flush=True)
    g30_def = box_grid(default_box, n=30)
    aniso_30 = {}
    for idx, sname in enumerate(["Pantheon+", "DES-Dovekie", "Union3.1", "Union3", "DESY5"]):
        r = eval_aniso_box_evalue(JointLikelihood(dr2, sns[sname], cmb), g30_def, tau_par=0.7, n_draws=40, seed=202641 + idx)
        aniso_30[sname] = r
        print(f"  {sname:12s}: E_aniso_box = {r['E_aniso_box']:7.3f} ± {r['E_aniso_box_se']:.3f}", flush=True)

    out = {
        "midpoint_convergence_R_mix_PLR": mid_conv,
        "chebyshev_fission_equivalence": cheb_fiss_check,
        "tau_sensitivity_E_fiss": tau_sens,
        "full_cmb_lensing_published": full_cmb_tbl,
        "rd_planck_table2_check": rd_checks,
        "nonlinear_plr_sweeps_DR2_U3_PR4": {"default_6x6": nl_default, "narrow_5x5": nl_narrow},
        "deterministic_chain_martingale": chain,
        "high_precision_M4000_E_fiss": hi_prec,
        "correlated_2era_sequential_null": corr_seq,
        "aniso_3d_default_box_tau07": {"DR2_CamSpec_PR4_30x30": aniso_30},
        "runtime_sec": round(time.time() - t0, 2),
    }
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).write_text(json.dumps(out, indent=2))
    print(f"\nDone in {out['runtime_sec']:.1f}s -> {args.out}", flush=True)


if __name__ == "__main__":
    main()

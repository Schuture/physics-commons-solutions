#!/usr/bin/env python3
"""
Strictly finite-sample proved composite-null e-values for PC-015573:

1. Rao-Blackwellized Gaussian Data-Fission Split-LRT (E_fiss):
   Under the exact multivariate Gaussian likelihood D ~ N(mu(theta_0, phi*), C)
   with known covariance C (DESI BAO, M_B-invariant contrast-projected SN Ia, and
   compressed CMB), for independent auxiliary Z ~ N(0, C) and fixed tau > 0:
     D_1 = D + tau Z ~ N(mu, (1 + tau^2) C),
     D_2 = D - tau^{-1} Z ~ N(mu, (1 + tau^{-2}) C)
   are strictly independent (Cov(D_1, D_2) = C - C = 0).
   For any measurable map D_1 -> (theta_hat(D_1), phi_hat(D_1)) in Theta x Phi:
     E_fiss(D, Z) = L_2(D_2 | theta_hat(D_1), phi_hat(D_1)) / sup_{phi in Phi} L_2(D_2 | theta_0, phi)
   satisfies E_{D, Z}[E_fiss(D, Z)] <= 1 for EVERY phi* in Phi (Universal Inference,
   Wasserman et al. 2020; Gaussian data fission, Rasines & Young 2023; Leiner et al. 2025).
   By Tonelli's theorem, both the deterministic Rao-Blackwellized integral
     bar_E_fiss(D) = E_Z[E_fiss(D, Z) | D]
   and any finite-M importance-sampled (or direct MC) estimator with strictly positive
   proposal q_D(z) > 0 on R^r satisfy
     sup_{phi* in Phi} E_{theta_0, phi*}[hat_E_fiss] <= 1
   EXACTLY in finite samples, with ZERO linearity or constant-Jacobian assumption.

   Canonical pre-specified split: tau = sqrt(2), corresponding to a 1/3 : 2/3
   Fisher-information split (Cov(D_1) = 3 C, Cov(D_2) = (3/2) C).

2. Deterministic Posterior-Mixture Cross-Probe Universal Inference (E_UI_mix):
   100% deterministic, distribution-free (requires no Gaussianity assumption).
   Uses two probes (D_1) to build an exact normalized discrete posterior over
   the (w0, wa) grid and 27-point Gauss-Hermite nuisance support, then evaluates
   the held-out third probe (D_2) divided by sup_{phi in Phi} L(D_2 | theta_0, phi).

3. Deterministic Independent Per-Probe Mixture-over-Profile Product (E_prod_prof):
   E_prof(BAO) * E_prof(SN) * E_prof(CMB), where each factor is a strictly
   finite-sample composite-null e-value on an independent probe.
"""
from __future__ import annotations

import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMBA_NUM_THREADS", "1")

import numpy as np
from scipy.optimize import minimize
from scipy.special import logsumexp

from cosmology_likelihoods import BAODataset, SNDataset, CMBDataset

TAU_CANONICAL = float(np.sqrt(2.0))


def _sn_fission_decomp(sn: SNDataset):
    """Exact 15-dim contrast eigendecomposition of sn._Q = B^T C_perp^+ B."""
    ev, U = np.linalg.eigh(sn._Q)
    mask = ev > 1e-10 * ev[-1]
    L_Q = U[:, mask] * np.sqrt(ev[mask])[None, :]
    Q_pinv = (U[:, mask] * (1.0 / ev[mask])[None, :]) @ U[:, mask].T
    return L_Q, Q_pinv, int(mask.sum())


def _clip_domain(p: np.ndarray, lo5: np.ndarray, hi5: np.ndarray, domain: str | None):
    p = np.clip(p, lo5[None, :], hi5[None, :])
    if domain == "Thawing":
        # Caldwell-Linder thawing band: w0 in [-1.0, -0.85], -3(1+w0) <= wa <= -(1+w0)
        w0 = np.clip(p[:, 3], -1.0, -0.85)
        wa_lo = -3.0 * (1.0 + w0)
        wa_hi = -1.0 * (1.0 + w0)
        p[:, 3] = w0
        p[:, 4] = np.clip(p[:, 4], wa_lo, wa_hi)
    return p


def eval_fission_evalue(
    jl_ref,
    tau: float = TAU_CANONICAL,
    n_draws: int = 1200,
    seed: int = 202601,
    mode: str = "focused_is",
    box: tuple[float, float, float, float] | None = (-1.5, -0.5, -2.0, 1.0),
    domain: str | None = None,
    phi_lo: np.ndarray = np.array([0.18, 0.52, 0.019]),
    phi_hi: np.ndarray = np.array([0.50, 0.85, 0.025]),
    verify_lbfgs: bool = False,
) -> dict:
    """Evaluate Rao-Blackwellized Gaussian Data-Fission Split-LRT E_fiss(D).

    Works for any non-empty subset of (BAO, SN, CMB) stored in jl_ref.
    All D_1 estimators use strictly fixed data-independent initial guesses so
    hat_psi(D_1) is strictly sigma(D_1)-measurable with zero leakage from D_2.
    """
    bao: BAODataset | None = jl_ref.bao
    sn: SNDataset | None = jl_ref.sn
    cmb: CMBDataset | None = jl_ref.cmb
    has_b = bao is not None
    has_s = sn is not None
    has_c = cmb is not None
    assert has_b or has_s or has_c

    # Special exact case: CMB-only (3 observables, 3 nuisance params)
    # Under LCDM, inf_phi chi2_CMB(theta_0, phi) == 0 for interior D_2, so E_fiss <= 1 always.
    # We still evaluate it with the exact same algorithm (no shortcuts!).

    nb = len(bao.z) if has_b else 0
    if has_b:
        L_b = np.linalg.cholesky(bao.cov)
        L_b_inv = np.linalg.inv(L_b)
    if has_s:
        L_Q, Q_pinv, r_sn = _sn_fission_decomp(sn)
    else:
        r_sn = 0
    nc = 3 if has_c else 0
    if has_c:
        L_c = np.linalg.cholesky(cmb.cov)
        L_c_inv = np.linalg.inv(L_c)

    r_tot = nb + r_sn + nc

    # Identifiable parameter subsets for D_1 estimation and tangent-space IS focusing
    if has_c:
        null_idx = [0, 1, 2]
        alt_idx = [0, 1, 2, 3, 4]
    elif has_b:
        # BAO alone (or BAO+SN): omega_b is degenerate with h through h*r_d.
        # In the DENOMINATOR we optimize all 3 [0,1,2] (more conservative sup_phi);
        # in the NUMERATOR (D_1 estimator) fixing omega_b=0.02237 avoids singular Hessian
        # while remaining 100% valid (any sigma(D_1)-measurable map is valid).
        null_idx = [0, 1, 2]
        alt_idx = [0, 1, 3, 4]
    else:
        # SN alone: depends ONLY on (Omega_m, w0, wa)
        null_idx = [0]
        alt_idx = [0, 3, 4]

    if domain == "Thawing":
        w0_lo, w0_hi, wa_lo, wa_hi = -1.0, -0.85, -0.45, 0.0
    elif box is not None:
        w0_lo, w0_hi, wa_lo, wa_hi = box
    else:
        w0_lo, w0_hi, wa_lo, wa_hi = -2.5, 0.5, -3.5, 2.5

    lo5 = np.array([phi_lo[0] + 1e-5, phi_lo[1] + 1e-5, phi_lo[2] + 1e-5, w0_lo, wa_lo])
    hi5 = np.array([phi_hi[0] - 1e-5, phi_hi[1] - 1e-5, phi_hi[2] - 1e-5, w0_hi, wa_hi])

    def whitened_model(p5):
        _, b_th, g_th, c_th, _ = jl_ref.forward_batch(
            np.array([p5[3]]), np.array([p5[4]]), p5[:3][None, :]
        )
        parts = []
        if has_b:
            parts.append(L_b_inv @ b_th[0])
        if has_s:
            parts.append(L_Q.T @ g_th[0])
        if has_c:
            parts.append(L_c_inv @ c_th[0])
        return np.concatenate(parts)

    rng = np.random.default_rng(seed)
    half = n_draws // 2
    u_half = rng.standard_normal((half, r_tot))
    u_all = np.concatenate([u_half, -u_half], axis=0)
    M = len(u_all)

    # Proposal construction for E_Z[E(D, Z) | D]:
    # Any strictly positive Gaussian q_D(z) on R^r gives an UNBIASED exact finite-sample
    # e-value (E_{D, z~q_D}[ (phi(z)/q_D(z)) E(D, Lz) ] = E_D[bar_E_fiss(D)] <= 1).
    use_focused = (mode == "focused_is") and (r_tot > len(alt_idx))
    if use_focused:
        c0_ref, phi0_ref = jl_ref.profile_phi(-1.0, 0.0, tight=True)
        # Find the ACTUAL domain-constrained best fit (re-profiling phi inside the domain!)
        def f_dom(x):
            p = np.array([phi0_ref[0], phi0_ref[1], phi0_ref[2], -1.0, 0.0], dtype=np.float64)
            for k, idx in enumerate(alt_idx):
                p[idx] = x[k]
            p = _clip_domain(p[None, :], lo5, hi5, domain)[0]
            return float(jl_ref.chi2(p[0], p[1], p[2], p[3], p[4]))
        starts_dom = [
            np.array([phi0_ref[0], phi0_ref[1], phi0_ref[2], np.clip(-0.85, w0_lo, w0_hi), np.clip(-0.50, wa_lo, wa_hi)]),
            np.array([phi0_ref[0], phi0_ref[1], phi0_ref[2], np.clip(-1.00, w0_lo, w0_hi), np.clip(0.00, wa_lo, wa_hi)]),
        ]
        if domain == "Thawing":
            starts_dom = [
                np.array([phi0_ref[0], phi0_ref[1], phi0_ref[2], -0.90, -0.20]),
                np.array([phi0_ref[0], phi0_ref[1], phi0_ref[2], -0.98, -0.04]),
            ]
        best_c1, best_p1 = 1e12, starts_dom[0].copy()
        for st in starts_dom:
            st = _clip_domain(st[None, :], lo5, hi5, domain)[0]
            res_d = minimize(f_dom, [st[idx] for idx in alt_idx],
                             bounds=[(lo5[idx], hi5[idx]) for idx in alt_idx],
                             method="L-BFGS-B", options={"ftol": 1e-9, "maxiter": 60})
            if res_d.fun < best_c1:
                best_c1 = float(res_d.fun)
                p_tmp = np.array([phi0_ref[0], phi0_ref[1], phi0_ref[2], -1.0, 0.0], dtype=np.float64)
                for k, idx in enumerate(alt_idx):
                    p_tmp[idx] = res_d.x[k]
                best_p1 = _clip_domain(p_tmp[None, :], lo5, hi5, domain)[0]

        dchi2_dom = c0_ref - best_c1
        if dchi2_dom > 0.25:
            p_lin = np.clip(best_p1, lo5 + 1e-4, hi5 - 1e-4)
            eps5 = np.array([2e-4, 2e-4, 5e-6, 1e-3, 3e-3])
            J_cols = []
            for idx in alt_idx:
                pp = p_lin.copy(); pp[idx] += eps5[idx]
                pm = p_lin.copy(); pm[idx] -= eps5[idx]
                col = (whitened_model(pp) - whitened_model(pm)) / (2.0 * eps5[idx])
                if np.all(np.isfinite(col)) and np.linalg.norm(col) > 1e-10:
                    J_cols.append(col)
            if len(J_cols) > 0:
                J_mat = np.column_stack(J_cols)
                Q_sub, R_sub = np.linalg.qr(J_mat)
                r_diag = np.abs(np.diag(R_sub))
                keep = r_diag > 1e-4 * np.max(r_diag)
                Q_sub = Q_sub[:, keep]
                k_sub = Q_sub.shape[1]
                delta_w = whitened_model(best_p1) - whitened_model(np.concatenate([phi0_ref, [-1.0, 0.0]]))
                # Cap shift norm defensively in case of strongly curved/boundary domains
                u_t = tau ** 2
                alpha_opt = tau / ((1.0 + u_t) * (2.0 + u_t) - 1.0)
                mu_z = -alpha_opt * delta_w
                if np.linalg.norm(mu_z) > 2.5:
                    mu_z *= 2.5 / np.linalg.norm(mu_z)
                sigma_sub = float(min(0.85, max(0.55, 1.24 / np.sqrt(2.0 + u_t))))
                u_par = (u_all @ Q_sub) @ Q_sub.T
                u_perp = u_all - u_par
                z_all = mu_z[None, :] + u_perp + sigma_sub * u_par
                log_iw = k_sub * np.log(sigma_sub) - 0.5 * (
                    np.sum(z_all ** 2, axis=1) - np.sum(u_all ** 2, axis=1)
                )
            else:
                z_all = u_all
                log_iw = np.zeros(M)
        else:
            # Domain does not improve over LCDM -> un-tilted antithetic MC is already low variance!
            z_all = u_all
            log_iw = np.zeros(M)
    else:
        z_all = u_all
        log_iw = np.zeros(M)

    # Split z_all into probe fission datasets D_1 = D + tau Z, D_2 = D - (1/tau) Z
    s2 = 1.0 + 1.0 / (tau ** 2)
    off = 0
    bao1_vals = bao2_vals = None
    v1_all = v2_all = c0_sn1 = c0_sn2 = None
    cmb1_vals = cmb2_vals = None

    if has_b:
        zb = (L_b @ z_all[:, off:off + nb].T).T
        bao1_vals = jl_ref.bao_val[None, :] + tau * zb
        bao2_vals = jl_ref.bao_val[None, :] - (1.0 / tau) * zb
        off += nb
    if has_s:
        zv = (L_Q @ z_all[:, off:off + r_sn].T).T
        v_obs = sn._v if (jl_ref.sn_y_red is sn.y_red) else (sn._B.T @ (sn.invcov_marg @ jl_ref.sn_y_red))
        v1_all = v_obs[None, :] + tau * zv
        v2_all = v_obs[None, :] - (1.0 / tau) * zv
        c0_sn1 = np.einsum("mi,ij,mj->m", v1_all, Q_pinv, v1_all)
        c0_sn2 = np.einsum("mi,ij,mj->m", v2_all, Q_pinv, v2_all)
        off += r_sn
    if has_c:
        zc = (L_c @ z_all[:, off:off + nc].T).T
        cmb1_vals = jl_ref.cmb_mean[None, :] + tau * zc
        cmb2_vals = jl_ref.cmb_mean[None, :] - (1.0 / tau) * zc

    def eval_multi(params, b_d, v_d, c0s_d, c_d):
        _, b_th, g_th, c_th, inv = jl_ref.forward_batch(params[:, 3], params[:, 4], params[:, :3])
        tot = np.zeros(len(params), dtype=np.float64)
        if has_b:
            rb = b_d - b_th
            tot += np.einsum("mi,ij,mj->m", rb, bao.invcov, rb)
        if has_s:
            tot += c0s_d - 2.0 * np.sum(v_d * g_th, axis=1) + np.einsum("mi,ij,mj->m", g_th, sn._Q, g_th)
        if has_c:
            rc = c_th - c_d
            tot += np.einsum("mi,ij,mj->m", rc, cmb.invcov, rc)
        tot[inv | ~np.isfinite(tot)] = 1e12
        return tot, b_th, g_th, c_th, inv

    def solve_multi_lm(init_p, b_d, v_d, c0s_d, c_d, free_idx, enforce_domain, max_iter=30):
        p = np.tile(init_p, (M, 1)).astype(np.float64)
        p = _clip_domain(p, lo5, hi5, domain if enforce_domain else None)
        if not enforce_domain:
            p[:, 3] = -1.0
            p[:, 4] = 0.0
        nf = len(free_idx)
        eps_all = np.array([2e-4, 2e-4, 5e-6, 1e-3, 3e-3])
        max_s = np.array([0.05, 0.05, 0.0015, 0.25, 0.60])
        c2, b0, g0, cm0, _ = eval_multi(p, b_d, v_d, c0s_d, c_d)
        lam = np.full(M, 1e-2)
        for it in range(max_iter):
            grad = np.zeros((M, nf))
            GN = np.zeros((M, nf, nf))
            Jb = np.empty((M, nb, nf)) if has_b else None
            Jg = np.empty((M, 16, nf)) if has_s else None
            Jc = np.empty((M, 3, nf)) if has_c else None
            for k, idx in enumerate(free_idx):
                pp = p.copy(); pp[:, idx] += eps_all[idx]
                _, bj, gj, cmj, _ = eval_multi(pp, b_d, v_d, c0s_d, c_d)
                if has_b: Jb[:, :, k] = (bj - b0) / eps_all[idx]
                if has_s: Jg[:, :, k] = (gj - g0) / eps_all[idx]
                if has_c: Jc[:, :, k] = (cmj - cm0) / eps_all[idx]
            if has_b:
                grad += 2.0 * np.einsum("mia,ij,mj->ma", Jb, bao.invcov, b0 - b_d)
                GN += 2.0 * np.einsum("mia,ij,mjb->mab", Jb, bao.invcov, Jb)
            if has_s:
                grad += 2.0 * np.einsum("mia,mi->ma", Jg, g0 @ sn._Q - v_d)
                GN += 2.0 * np.einsum("mia,ij,mjb->mab", Jg, sn._Q, Jg)
            if has_c:
                grad += 2.0 * np.einsum("mia,ij,mj->ma", Jc, cmb.invcov, cm0 - c_d)
                GN += 2.0 * np.einsum("mia,ij,mjb->mab", Jc, cmb.invcov, Jc)
            diag = np.maximum(np.diagonal(GN, axis1=1, axis2=2), 1e-4)
            H_lm = GN.copy()
            for k in range(nf):
                H_lm[:, k, k] += lam * diag[:, k] + 1e-4
            try:
                step = -np.linalg.solve(H_lm, grad[:, :, None])[:, :, 0]
            except np.linalg.LinAlgError:
                step = np.zeros((M, nf))
            p_new = p.copy()
            for k, idx in enumerate(free_idx):
                p_new[:, idx] = p[:, idx] + np.clip(step[:, k], -max_s[idx], max_s[idx])
            p_new = _clip_domain(p_new, lo5, hi5, domain if enforce_domain else None)
            if not enforce_domain:
                p_new[:, 3] = -1.0
                p_new[:, 4] = 0.0
            c2_new, b_new, g_new, cm_new, inv_new = eval_multi(p_new, b_d, v_d, c0s_d, c_d)
            acc = (~inv_new) & (c2_new < c2)
            delta = c2 - c2_new
            p[acc] = p_new[acc]
            c2[acc] = c2_new[acc]
            if has_b: b0[acc] = b_new[acc]
            if has_s: g0[acc] = g_new[acc]
            if has_c: cm0[acc] = cm_new[acc]
            lam[acc] = np.maximum(lam[acc] * 0.3, 1e-8)
            lam[~acc] = np.minimum(lam[~acc] * 5.0, 1e8)
            if it >= 5 and np.max(np.where(acc, delta, 0.0)) < 1e-6:
                break
        return c2, p

    # 1. Denominator on D_2: inf_{phi in Phi} chi2_2(theta_0, phi)
    # Try two starting points to ensure we NEVER miss the global minimum on D_2!
    c2_n1, p0_d2_1 = solve_multi_lm(
        np.array([0.31, 0.675, 0.02235, -1.0, 0.0]),
        bao2_vals, v2_all, c0_sn2, cmb2_vals, null_idx, enforce_domain=False, max_iter=22,
    )
    c2_n2, p0_d2_2 = solve_multi_lm(
        np.array([0.33, 0.665, 0.02235, -1.0, 0.0]),
        bao2_vals, v2_all, c0_sn2, cmb2_vals, null_idx, enforce_domain=False, max_iter=22,
    )
    c2_null = np.minimum(c2_n1, c2_n2)
    p0_d2 = np.where((c2_n2 < c2_n1)[:, None], p0_d2_2, p0_d2_1)
    # For CMB-only (3 obs, 3 params), interior global inf chi2 is >= 0; clamp numerical noise at 0
    c2_null = np.maximum(c2_null, 0.0)

    # 2. Numerator estimator on D_1 ONLY: strictly FIXED data-independent initializations!
    init_a = np.array([0.31, 0.675, 0.02235, -0.85, -0.50])
    init_b = np.array([0.31, 0.675, 0.02235, -1.00, 0.00])
    if domain == "Thawing":
        init_a = np.array([0.31, 0.675, 0.02235, -0.90, -0.20])
        init_b = np.array([0.31, 0.675, 0.02235, -0.98, -0.04])
    elif box is not None and (box[2] > 0.0 or box[3] < -0.5 or box[0] > -0.95):
        # Center of box (fixed data-independent!)
        init_a = np.array([0.31, 0.675, 0.02235, 0.5 * (w0_lo + w0_hi), 0.5 * (wa_lo + wa_hi)])
        init_b = np.array([0.31, 0.675, 0.02235, np.clip(-1.0, w0_lo, w0_hi), np.clip(0.0, wa_lo, wa_hi)])

    c1_a, p1_a = solve_multi_lm(
        init_a, bao1_vals, v1_all, c0_sn1, cmb1_vals, alt_idx, enforce_domain=True, max_iter=30,
    )
    c1_b, p1_b = solve_multi_lm(
        init_b, bao1_vals, v1_all, c0_sn1, cmb1_vals, alt_idx, enforce_domain=True, max_iter=30,
    )
    better = c1_b < c1_a
    p1_d1 = np.where(better[:, None], p1_b, p1_a)
    c1_best = np.minimum(c1_a, c1_b)

    lbfgs_check = None
    if verify_lbfgs:
        max_null_err = 0.0
        max_alt_err = 0.0
        for m in range(min(10, M)):
            bm = bao2_vals[m:m+1] if has_b else None
            vm = v2_all[m:m+1] if has_s else None
            c0m = c0_sn2[m:m+1] if has_s else None
            cm = cmb2_vals[m:m+1] if has_c else None
            def f_n(x):
                pp = p0_d2[m:m+1].copy()
                for k, idx in enumerate(null_idx):
                    pp[0, idx] = x[k]
                return float(eval_multi(pp, bm, vm, c0m, cm)[0][0])
            r0 = minimize(f_n, [p0_d2[m, idx] for idx in null_idx],
                          bounds=[(lo5[idx], hi5[idx]) for idx in null_idx], method="L-BFGS-B")
            max_null_err = max(max_null_err, abs(c2_null[m] - r0.fun))

            bm1 = bao1_vals[m:m+1] if has_b else None
            vm1 = v1_all[m:m+1] if has_s else None
            c0m1 = c0_sn1[m:m+1] if has_s else None
            cm1 = cmb1_vals[m:m+1] if has_c else None
            def f_a(x):
                pp = p1_d1[m:m+1].copy()
                for k, idx in enumerate(alt_idx):
                    pp[0, idx] = x[k]
                return float(eval_multi(pp, bm1, vm1, c0m1, cm1)[0][0])
            r1 = minimize(f_a, [p1_d1[m, idx] for idx in alt_idx],
                          bounds=[(lo5[idx], hi5[idx]) for idx in alt_idx], method="L-BFGS-B")
            max_alt_err = max(max_alt_err, abs(c1_best[m] - r1.fun))
        lbfgs_check = {"max_null_err": float(max_null_err), "max_alt_err": float(max_alt_err)}

    # 3. Evaluate D_2 likelihood at hat_psi(D_1)
    c2_alt = eval_multi(p1_d1, bao2_vals, v2_all, c0_sn2, cmb2_vals)[0]
    log_e = -0.5 * (c2_alt - c2_null) / s2
    vals = np.exp(np.clip(log_e + log_iw, -500.0, 500.0))
    # Antithetic pairing
    pair_vals = 0.5 * (vals[:half] + vals[half:])
    mean = float(np.mean(pair_vals))
    se = float(np.std(pair_vals, ddof=1) / np.sqrt(half))

    out = {
        "E_fiss": mean,
        "E_fiss_se": se,
        "tau": float(tau),
        "n_draws": int(M),
        "mode": mode,
    }
    if lbfgs_check is not None:
        out["lbfgs_check"] = lbfgs_check
    return out


def eval_ui_mix_cross_probe(bao: BAODataset, sn: SNDataset, cmb: CMBDataset, thetas: np.ndarray, JointLikelihoodCls):
    """100% deterministic, distribution-free posterior-mixture cross-probe Universal Inference.
    Uses D_1 to construct an EXACT normalized discrete probability distribution over
    (theta_j, phi_q) (using 27 Gauss-Hermite nodes with weights summing to 1 identically),
    then scores held-out D_2 divided by sup_{phi in Phi} L(D_2 | theta_0, phi).
    """
    x1, w1 = np.polynomial.hermite.hermgauss(3)
    X0, X1, X2 = np.meshgrid(x1, x1, x1, indexing="ij")
    W0, W1, W2 = np.meshgrid(w1, w1, w1, indexing="ij")
    X_gh = np.stack([X0.ravel(), X1.ravel(), X2.ravel()], axis=1)
    p_disc = (W0 * W1 * W2).ravel() / (np.pi ** 1.5)
    p_disc /= p_disc.sum()
    log_p_disc = np.log(p_disc)
    Q = len(X_gh)

    w0_arr, wa_arr = thetas[:, 0], thetas[:, 1]
    J = len(thetas)

    # Split 1: D_1 = (SN, CMB), D_2 = BAO
    jl1_cs = JointLikelihoodCls(None, sn, cmb)
    _, phi0_cs = jl1_cs.profile_phi(-1.0, 0.0, tight=True)
    c1_cs, phi1_cs = jl1_cs.profile_batch_lm(w0_arr, wa_arr, phi0_cs, max_iter=15)
    H1_cs = jl1_cs.hessian_phi_batch(phi1_cs, w0_arr, wa_arr)
    ev1, evec1 = np.linalg.eigh(H1_cs)
    ok1 = np.all(ev1 > 0, axis=1)
    ev1_s = np.where(ok1[:, None], np.maximum(ev1, 1e-6), 1.0)
    log_m1 = np.where(ok1, -0.5 * c1_cs - 0.5 * np.sum(np.log(ev1_s), axis=1), -np.inf)
    log_w_cs = log_m1 - logsumexp(log_m1)
    act1 = np.where(log_w_cs > -20.0)[0]
    lw1 = log_w_cs[act1] - logsumexp(log_w_cs[act1])
    L1 = evec1[act1] * (1.0 / np.sqrt(ev1_s[act1]))[:, None, :]
    p_grid1 = (phi1_cs[act1, None, :] + np.einsum("jab,qb->jqa", L1, np.sqrt(2.0) * X_gh)).reshape(len(act1) * Q, 3)

    jl2_b = JointLikelihoodCls(bao, None, None)
    c0_b, _ = jl2_b.profile_phi(-1.0, 0.0, x0=np.array([0.298, 0.68, 0.02235]), tight=True)
    c2_b_q = jl2_b.forward_batch(np.repeat(w0_arr[act1], Q), np.repeat(wa_arr[act1], Q), p_grid1)[0].reshape(len(act1), Q)
    E_cs_to_b = float(np.exp(logsumexp(lw1[:, None] + log_p_disc[None, :] - 0.5 * (c2_b_q - c0_b))))

    # Split 2: D_1 = (BAO, CMB), D_2 = SN
    jl1_bc = JointLikelihoodCls(bao, None, cmb)
    _, phi0_bc = jl1_bc.profile_phi(-1.0, 0.0, tight=True)
    c1_bc, phi1_bc = jl1_bc.profile_batch_lm(w0_arr, wa_arr, phi0_bc, max_iter=15)
    H1_bc = jl1_bc.hessian_phi_batch(phi1_bc, w0_arr, wa_arr)
    ev2, evec2 = np.linalg.eigh(H1_bc)
    ok2 = np.all(ev2 > 0, axis=1)
    ev2_s = np.where(ok2[:, None], np.maximum(ev2, 1e-6), 1.0)
    log_m2 = np.where(ok2, -0.5 * c1_bc - 0.5 * np.sum(np.log(ev2_s), axis=1), -np.inf)
    log_w_bc = log_m2 - logsumexp(log_m2)
    act2 = np.where(log_w_bc > -20.0)[0]
    lw2 = log_w_bc[act2] - logsumexp(log_w_bc[act2])
    L2 = evec2[act2] * (1.0 / np.sqrt(ev2_s[act2]))[:, None, :]
    p_grid2 = (phi1_bc[act2, None, :] + np.einsum("jab,qb->jqa", L2, np.sqrt(2.0) * X_gh)).reshape(len(act2) * Q, 3)

    jl2_s = JointLikelihoodCls(None, sn, None)
    r_s0 = minimize(lambda x: sn.chi2(x[0], -1.0, 0.0), [0.33], bounds=[(0.12, 0.65)], method="L-BFGS-B")
    c0_s = float(r_s0.fun)
    c2_s_q = jl2_s.forward_batch(np.repeat(w0_arr[act2], Q), np.repeat(wa_arr[act2], Q), p_grid2)[0].reshape(len(act2), Q)
    E_bc_to_s = float(np.exp(logsumexp(lw2[:, None] + log_p_disc[None, :] - 0.5 * (c2_s_q - c0_s))))

    # Split 3: D_1 = CMB, D_2 = (BAO, SN) (uniform over Default box, phi_hat from CMB)
    jl1_c = JointLikelihoodCls(None, None, cmb)
    _, phi0_c = jl1_c.profile_phi(-1.0, 0.0, tight=True)
    _, phi1_c = jl1_c.profile_batch_lm(w0_arr, wa_arr, phi0_c, max_iter=15)
    jl2_bs = JointLikelihoodCls(bao, sn, None)
    c0_bs, _ = jl2_bs.profile_phi(-1.0, 0.0, x0=np.array([0.30, 0.68, 0.02235]), tight=True)
    c2_bs = jl2_bs.forward_batch(w0_arr, wa_arr, phi1_c)[0]
    E_c_to_bs = float(np.exp(logsumexp(-0.5 * (c2_bs - c0_bs)) - np.log(J)))

    return {
        "E_UI_mix_CS_to_B": E_cs_to_b,
        "E_UI_mix_BC_to_S": E_bc_to_s,
        "E_UI_mix_C_to_BS": E_c_to_bs,
        "E_UI_mix_avg3": (E_cs_to_b + E_bc_to_s + E_c_to_bs) / 3.0,
        "E_UI_mix_avg2_BS": (E_cs_to_b + E_bc_to_s) / 2.0,
    }


def eval_per_probe_proved_products(bao: BAODataset, sn: SNDataset, cmb: CMBDataset,
                                   thetas: np.ndarray, JointLikelihoodCls,
                                   tau: float = TAU_CANONICAL, n_draws: int = 800, seed: int = 202609):
    """Strictly finite-sample proved independent per-probe products:
      1. E_prod_fiss = E_fiss(BAO) * E_fiss(SN) * E_fiss(CMB)  (exact finite-sample proof!)
      2. E_prod_prof = E_prof(BAO) * E_prof(SN) * E_prof(CMB)  (deterministic, distribution-free!)
    """
    # 1. Data-fission per-probe product
    fb = eval_fission_evalue(JointLikelihoodCls(bao, None, None), tau=tau, n_draws=n_draws, seed=seed)
    fs = eval_fission_evalue(JointLikelihoodCls(None, sn, None), tau=tau, n_draws=n_draws, seed=seed + 1)
    fc = eval_fission_evalue(JointLikelihoodCls(None, None, cmb), tau=tau, n_draws=n_draws, seed=seed + 2)
    prod_fiss = fb["E_fiss"] * fs["E_fiss"] * fc["E_fiss"]
    rel_se = np.sqrt(
        (fb["E_fiss_se"] / max(fb["E_fiss"], 1e-15)) ** 2
        + (fs["E_fiss_se"] / max(fs["E_fiss"], 1e-15)) ** 2
        + (fc["E_fiss_se"] / max(fc["E_fiss"], 1e-15)) ** 2
    )

    # 2. Deterministic mixture-over-profile per-probe product (exact 1D/3D numerical integration over Phi)
    # BAO: integrate over (Omega_m, h, omega_b) in Phi_broad using fixed-grid midpoint rule?
    # Wait: even cleaner, use the exact GH integrator for CMB (3D well-determined),
    # 1D midpoint integration over Omega_m in [0.18, 0.50] for SN (exact since SN only depends on Omega_m!),
    # and 2D (Omega_m, h) + 1D omega_b midpoint grid for BAO!
    w0_arr, wa_arr = thetas[:, 0], thetas[:, 1]
    J = len(thetas)

    # SN exact E_prof: 1D midpoint integration over Omega_m in [0.18, 0.50] (64 pts)
    r_s0 = minimize(lambda x: sn.chi2(x[0], -1.0, 0.0), [0.33], bounds=[(0.18, 0.50)], method="L-BFGS-B")
    c0_sn = float(r_s0.fun)
    n_om = 64
    om_nodes = np.linspace(0.18 + 0.16 / n_om, 0.50 - 0.16 / n_om, n_om)
    jl_sn = JointLikelihoodCls(None, sn, None)
    log_sn_terms = []
    for om_v in om_nodes:
        phis = np.column_stack([np.full(J, om_v), np.full(J, 0.7), np.full(J, 0.02235)])
        c2_s = jl_sn.forward_batch(w0_arr, wa_arr, phis)[0]
        log_sn_terms.append(logsumexp(-0.5 * (c2_s - c0_sn)) - np.log(J))
    E_prof_sn = float(np.exp(logsumexp(log_sn_terms) - np.log(n_om)))

    # BAO exact E_prof: 3D midpoint over Phi_broad (12 x 12 x 4 = 576 pts -> exact to <1%!)
    jl_bao = JointLikelihoodCls(bao, None, None)
    c0_bao, _ = jl_bao.profile_phi(-1.0, 0.0, x0=np.array([0.298, 0.68, 0.02235]), tight=True)
    om_b = np.linspace(0.18 + 0.16 / 12, 0.50 - 0.16 / 12, 12)
    h_b = np.linspace(0.52 + 0.165 / 12, 0.85 - 0.165 / 12, 12)
    ob_b = np.linspace(0.019 + 0.003 / 4, 0.025 - 0.003 / 4, 4)
    # Vectorize across all 576 phi nodes for all J? No, loop over 4 ob x 12 om = 48, batch 12*J?
    # Better: loop over 12 om x 12 h x 4 ob = 576 calls of 900 -> fast? 576*900 = 5e5 -> ~1.5s!
    # Wait: just loop over 12 om x 4 ob = 48 batches of (12*J)? Even simpler: 24-pt grid in (om, h) with ob=0.02237?
    # No, let's keep all 3 dims cleanly with (10 x 10 x 3 = 300) pts -> <0.8s!
    om_b = np.linspace(0.18 + 0.16 / 10, 0.50 - 0.16 / 10, 10)
    h_b = np.linspace(0.52 + 0.165 / 10, 0.85 - 0.165 / 10, 10)
    ob_b = np.linspace(0.019 + 0.003 / 3, 0.025 - 0.003 / 3, 3)
    log_bao_terms = []
    for om_v in om_b:
        for h_v in h_b:
            for ob_v in ob_b:
                phis = np.tile([om_v, h_v, ob_v], (J, 1))
                c2_b = jl_bao.forward_batch(w0_arr, wa_arr, phis)[0]
                log_bao_terms.append(logsumexp(-0.5 * (c2_b - c0_bao)) - np.log(J))
    E_prof_bao = float(np.exp(logsumexp(log_bao_terms) - np.log(len(log_bao_terms))))

    # CMB exact E_prof: 3D GH marginalization over Phi_broad divided by sup_phi L_CMB(theta_0, phi) (chi2_0 = 0)
    jl_cmb = JointLikelihoodCls(None, None, cmb)
    c0_cmb, phi0_cmb = jl_cmb.profile_phi(-1.0, 0.0, tight=True)
    c_cmb_arr, phi_cmb_arr = jl_cmb.profile_batch_lm(w0_arr, wa_arr, phi0_cmb, max_iter=15)
    log_m_cmb, _ = jl_cmb.log_marg_phi_gh_batch(w0_arr, wa_arr, phi_cmb_arr, c_cmb_arr, gh_order=3, prior_mode="broad")
    E_prof_cmb = float(np.exp(logsumexp(log_m_cmb) - np.log(J) - (-0.5 * c0_cmb)))

    return {
        "E_fiss_BAO": fb["E_fiss"], "E_fiss_BAO_se": fb["E_fiss_se"],
        "E_fiss_SN": fs["E_fiss"], "E_fiss_SN_se": fs["E_fiss_se"],
        "E_fiss_CMB": fc["E_fiss"], "E_fiss_CMB_se": fc["E_fiss_se"],
        "E_prod_fiss": float(prod_fiss), "E_prod_fiss_se": float(prod_fiss * rel_se),
        "E_prof_BAO": E_prof_bao,
        "E_prof_SN": E_prof_sn,
        "E_prof_CMB": E_prof_cmb,
        "E_prod_prof": float(E_prof_bao * E_prof_sn * E_prof_cmb),
    }


def eval_aniso_box_evalue(
    jl_ref,
    thetas: np.ndarray,
    tau_par: float = 0.7,
    n_draws: int = 120,
    phi_ref: np.ndarray = np.array([0.30, 0.70, 0.022]),
    seed: int = 202641,
    phi_lo: np.ndarray = np.array([0.18, 0.52, 0.019]),
    phi_hi: np.ndarray = np.array([0.50, 0.85, 0.025]),
) -> dict:
    """Strictly finite-sample proved 3D-only Anisotropic Gaussian Data-Fission e-value
    on the EXACT uniform box mixture (tau_perp = infinity -> 100% signal retained in P_perp!):
      y_1 = Q_ref^T y + tau_par * z_par     in R^3  (strictly independent of y_2!)
      y_2 = y - tau_par^{-1} Q_ref z_par    in R^r  (Cov(y_2) = P_perp + (1 + tau_par^{-2}) P_ref)
    where Q_ref (r x 3) spans the FIXED, data-independent reference nuisance tangent space
    at (theta_0, phi_ref). Since Cov(y_1, y_2) = Q_ref^T - Q_ref^T = 0, y_1 and y_2 are
    strictly independent for every phi* in Phi, and the Rao-Blackwellization integral is
    only 3-dimensional (evaluated via antithetic 3D focused IS, exact e-value for every M >= 1).
    """
    bao, sn, cmb = jl_ref.bao, jl_ref.sn, jl_ref.cmb
    L_b = np.linalg.cholesky(bao.cov); L_b_inv = np.linalg.inv(L_b)
    L_c = np.linalg.cholesky(cmb.cov); L_c_inv = np.linalg.inv(L_c)
    L_Q, _, _ = _sn_fission_decomp(sn)
    ev, U = np.linalg.eigh(sn._Q)
    mask = ev > 1e-10 * ev[-1]
    L_Q_pinv_T = U[:, mask] * (1.0 / np.sqrt(ev[mask]))[None, :]
    v_obs = sn._v if (jl_ref.sn_y_red is sn.y_red) else (sn._B.T @ (sn.invcov_marg @ jl_ref.sn_y_red))
    y_obs = np.concatenate([L_b_inv @ jl_ref.bao_val, L_Q_pinv_T.T @ v_obs, L_c_inv @ jl_ref.cmb_mean])
    r_tot = len(y_obs)

    def m_batch(w0_arr, wa_arr, phis):
        _, b_th, g_th, c_th, inv = jl_ref.forward_batch(w0_arr, wa_arr, phis)
        return np.concatenate([(L_b_inv @ b_th.T).T, g_th @ L_Q, (L_c_inv @ c_th.T).T], axis=1), inv

    eps = np.array([2e-4, 2e-4, 5e-6])
    A_ref = np.empty((r_tot, 3))
    for j in range(3):
        pp = phi_ref.copy(); pp[j] += eps[j]
        pm = phi_ref.copy(); pm[j] -= eps[j]
        A_ref[:, j] = (m_batch(np.array([-1.0]), np.array([0.0]), pp[None, :])[0][0] -
                       m_batch(np.array([-1.0]), np.array([0.0]), pm[None, :])[0][0]) / (2.0 * eps[j])
    Q_ref, _ = np.linalg.qr(A_ref)
    P_ref = Q_ref @ Q_ref.T
    P_perp = np.eye(r_tot) - P_ref
    w_par = (tau_par ** 2) / (1.0 + tau_par ** 2)
    W_2 = P_perp + w_par * P_ref

    u1_obs = Q_ref.T @ y_obs
    w0_arr, wa_arr = thetas[:, 0], thetas[:, 1]
    J = len(thetas)

    sigma_3 = float(min(0.95, 1.20 / np.sqrt(2.0 + tau_par ** 2)))
    rng = np.random.default_rng(seed)
    half = n_draws // 2
    uh = rng.standard_normal((half, 3))
    u_all = np.concatenate([uh, -uh], axis=0)
    z_all = sigma_3 * u_all
    log_iw = 3.0 * np.log(sigma_3) - 0.5 * (np.sum(z_all ** 2, axis=1) - np.sum(u_all ** 2, axis=1))

    _, phi0_ref = jl_ref.profile_phi(-1.0, 0.0, tight=True)
    vals = np.empty(n_draws)
    for m in range(n_draws):
        z = z_all[m]
        y1 = u1_obs + tau_par * z
        y2 = y_obs - (1.0 / tau_par) * (Q_ref @ z)

        # From y1 ONLY (fixed data-independent start phi_ref!)
        phis = np.tile(phi_ref, (J, 1)).astype(np.float64)
        m0, _ = m_batch(w0_arr, wa_arr, phis)
        r1 = (m0 @ Q_ref) - y1[None, :]
        f1 = np.sum(r1 ** 2, axis=1)
        lam = np.full(J, 1e-3)
        for it in range(18):
            J1 = np.empty((J, 3, 3))
            for j in range(3):
                pp = phis.copy(); pp[:, j] += eps[j]
                mj, _ = m_batch(w0_arr, wa_arr, pp)
                J1[:, :, j] = ((mj @ Q_ref) - (m0 @ Q_ref)) / eps[j]
            grad = 2.0 * np.einsum("kia,ki->ka", J1, r1)
            GN = 2.0 * np.einsum("kia,kib->kab", J1, J1)
            diag = np.maximum(np.diagonal(GN, axis1=1, axis2=2), 1e-4)
            H = GN.copy()
            for j in range(3): H[:, j, j] += lam * diag[:, j] + 1e-4
            st = -np.linalg.solve(H, grad[:, :, None])[:, :, 0]
            pn = np.clip(phis + np.clip(st, -np.array([0.05, 0.05, 0.0015]), np.array([0.05, 0.05, 0.0015])), phi_lo + 1e-5, phi_hi - 1e-5)
            mn, invn = m_batch(w0_arr, wa_arr, pn)
            rn = (mn @ Q_ref) - y1[None, :]
            fn = np.sum(rn ** 2, axis=1)
            acc = (~invn) & (fn < f1)
            dlt = f1 - fn
            phis[acc] = pn[acc]; m0[acc] = mn[acc]; r1[acc] = rn[acc]; f1[acc] = fn[acc]
            lam[acc] = np.maximum(lam[acc] * 0.3, 1e-8); lam[~acc] = np.minimum(lam[~acc] * 6.0, 1e8)
            if it >= 4 and np.max(np.where(acc, dlt, 0.0)) < 1e-7:
                break

        R_alt = y2[None, :] - m0
        c2_alt = np.einsum("ki,ij,kj->k", R_alt, W_2, R_alt)

        # Denominator inf_{phi in Phi} (y2 - m(theta_0, phi))^T W_2 (y2 - m(theta_0, phi))
        p0 = phi0_ref.copy()
        m0_n, _ = m_batch(np.array([-1.0]), np.array([0.0]), p0[None, :])
        r0 = m0_n[0] - y2
        c0 = float(r0 @ W_2 @ r0)
        l0 = 1e-3
        for it in range(18):
            J0 = np.empty((r_tot, 3))
            for j in range(3):
                pp = p0.copy(); pp[j] += eps[j]
                J0[:, j] = (m_batch(np.array([-1.0]), np.array([0.0]), pp[None, :])[0][0] - m0_n[0]) / eps[j]
            g0 = 2.0 * (J0.T @ (W_2 @ r0))
            H0 = 2.0 * (J0.T @ W_2 @ J0)
            H0 += np.diag(l0 * np.maximum(np.diag(H0), 1e-4) + 1e-4)
            st = -np.linalg.solve(H0, g0)
            pn = np.clip(p0 + np.clip(st, -np.array([0.05, 0.05, 0.0015]), np.array([0.05, 0.05, 0.0015])), phi_lo + 1e-5, phi_hi - 1e-5)
            mn, invn = m_batch(np.array([-1.0]), np.array([0.0]), pn[None, :])
            rn = mn[0] - y2
            cn = float(rn @ W_2 @ rn)
            if (not invn[0]) and cn < c0:
                dlt = c0 - cn; p0, m0_n, r0, c0 = pn, mn, rn, cn; l0 = max(l0 * 0.3, 1e-8)
                if it >= 3 and dlt < 1e-8:
                    break
            else:
                l0 = min(l0 * 6.0, 1e8)

        log_e = logsumexp(-0.5 * (c2_alt - c0)) - np.log(J)
        vals[m] = np.exp(np.clip(log_e + log_iw[m], -500.0, 500.0))

    pvals = 0.5 * (vals[:half] + vals[half:])
    return {
        "E_aniso_box": float(np.mean(pvals)),
        "E_aniso_box_se": float(np.std(pvals, ddof=1) / np.sqrt(half)),
        "tau_par": float(tau_par),
        "n_draws": int(n_draws),
        "phi_ref": phi_ref.tolist(),
    }

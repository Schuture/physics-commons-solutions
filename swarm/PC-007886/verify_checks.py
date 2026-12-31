#!/usr/bin/env python3
"""
verify_checks.py — Standalone verification & extended robustness suite (~50 s) for PC-007886.

Independently verifies from the packaged submission files:
  1. Direct 576-bin 3D (M, pT, |cos theta*|) raw-count + correlated-systematics
     likelihood sufficiency test vs the 144-bin (Y, lambda_HX) summary covariance.
  2. Exact nuisance-by-nuisance degeneracy decomposition and posterior correlations
     rho(A_rho, theta_k) for 1D dN/dM, 2D d2N/dMdpT, and 2D combined.
  3. Nuisance prior-width sweep (0.5x to flat/uninformative) & exact Bayesian model
     evidence (composite Bayes factor ln B_10 with Occam factor & 10,000-toy power).
  4. Mass-window & omega/phi peak-masking ablation under ONE consistent Sigma_2D.
  5. Collins-Soper (CS) vs Helicity (HX) frame polarization comparison under exact
     covariant single-electron acceptance & unified ALICE 3 covariance.
  6. 4,000-toy binned Poisson Monte Carlo verification of acceptance_profile_and_Kpol.
  7. Exact analytic 1D covariance projection P_1d Sigma P_1d^T vs Jacobian G,
     strict positive-definiteness of Sigma_2D, and strict Data Processing Inequality
     across all benchmarks, polarization modes, and rebinning steps in results_summary.json.

Run on 1 CPU core:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_checks.py
"""

from __future__ import annotations
import os
import sys
import json
import time
from dataclasses import replace
import numpy as np
from scipy import special

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import spectral_models as sm
import fireball_and_pol as fp
import error_model as emod


def _eval_acceptance_c_bins(M: float, pT: float, c_mids: np.ndarray,
                            eta_e_max: float = 0.80, pT_e_min: float = 0.2,
                            n_y: int = 6, n_p: int = 24) -> np.ndarray:
    """Compute y-integrated acceptance a(|cos theta*|) at bin centers c_mids in [0, 1]."""
    uy, wy = np.polynomial.legendre.leggauss(n_y)
    ys = 0.5 * eta_e_max * (uy + 1.0)
    wys = 0.5 * eta_e_max * wy
    ps, wp = np.polynomial.legendre.leggauss(n_p)
    phi = 0.5 * np.pi * (ps + 1.0)
    wphi = 0.5 * wp

    E_s = 0.5 * M
    p_s = np.sqrt(max(0.0, E_s**2 - sm.M_E**2))
    sinT = np.sqrt(np.maximum(0.0, 1.0 - c_mids**2))
    mT = np.sqrt(M**2 + pT**2)
    a_c = np.zeros(len(c_mids))
    C = c_mids[:, None]; P = phi[None, :]; ST = sinT[:, None]
    kx = p_s * ST * np.cos(P); ky = p_s * ST * np.sin(P); kz = p_s * C

    for yv, wyv in zip(ys, wys):
        pL = mT * np.sinh(yv); E = mT * np.cosh(yv); pm = np.sqrt(pT**2 + pL**2)
        ez = np.array([pT/pm, 0.0, pL/pm]) if pm > 1e-12 else np.array([0.0, 0.0, 1.0])
        ey = np.array([0.0, 1.0, 0.0])
        ex = np.array([pL/pm, 0.0, -pT/pm]) if pm > 1e-12 else np.array([1.0, 0.0, 0.0])
        def _bp(sgn):
            ppar = (pm * E_s + sgn * kz * E) / M
            px = sgn * (kx*ex[0] + ky*ey[0]) + ppar * ez[0]
            py = sgn * (kx*ex[1] + ky*ey[1]) + ppar * ez[1]
            pz = sgn * (kx*ex[2] + ky*ey[2]) + ppar * ez[2]
            pTe = np.sqrt(px**2 + py**2); pe = np.sqrt(px**2 + py**2 + pz**2)
            etae = 0.5 * np.log(np.maximum(pe + pz, 1e-15) / np.maximum(pe - pz, 1e-15))
            return (pTe > pT_e_min) & (np.abs(etae) < eta_e_max)
        a_c += 2.0 * wyv * ((_bp(+1.0) & _bp(-1.0)) @ wphi)
    return a_c


def acceptance_profile_and_Kpol_CS(M: float, pT: float, lam_cs: float,
                                   eta_e_max: float = 0.80, pT_e_min: float = 0.2,
                                   n_y: int = 6, n_c: int = 64, n_p: int = 65) -> tuple[float, float, float]:
    """Exact acceptance & Cramér-Rao K_pol in the Collins-Soper (CS) frame via covariant 4-vectors."""
    if M <= 2.0 * sm.M_E:
        return 0.0, 100.0, 0.0
    uy, wy = np.polynomial.legendre.leggauss(n_y)
    ys = 0.5 * eta_e_max * (uy + 1.0); wys = 0.5 * eta_e_max * wy
    cs_g, wc = np.polynomial.legendre.leggauss(n_c)
    ps, wp = np.polynomial.legendre.leggauss(n_p)
    phi = 0.5 * np.pi * (ps + 1.0); wphi = 0.5 * wp

    E_s = 0.5 * M
    p_s = np.sqrt(max(0.0, E_s**2 - sm.M_E**2))
    sinT = np.sqrt(np.maximum(0.0, 1.0 - cs_g**2))
    mT = np.sqrt(M**2 + pT**2)
    C = cs_g[:, None]; P = phi[None, :]; ST = sinT[:, None]
    kx = p_s * ST * np.cos(P); ky = p_s * ST * np.sin(P); kz = p_s * C

    a_c = np.zeros(n_c)
    for yv, wyv in zip(ys, wys):
        pL = mT * np.sinh(yv); E = mT * np.cosh(yv)
        # Covariant orthonormal CS tetrad orthogonal to p^mu = (E, pT, 0, pL):
        # X_CS = (E*pT, mT^2, 0, pL*pT)/(M*mT), Y_CS = (0,0,1,0), Z_CS = (pL,0,0,E)/mT
        def _pass(sgn):
            px = (E_s / M) * pT + sgn * kx * (mT / M)
            py = sgn * ky
            pz = (E_s / M) * pL + sgn * (kx * (pL * pT / (M * mT)) + kz * (E / mT))
            pTe = np.sqrt(px**2 + py**2); pe = np.sqrt(px**2 + py**2 + pz**2)
            etae = 0.5 * np.log(np.maximum(pe + pz, 1e-15) / np.maximum(pe - pz, 1e-15))
            return (pTe > pT_e_min) & (np.abs(etae) < eta_e_max)
        a_c += 2.0 * wyv * ((_pass(+1.0) & _pass(-1.0)) @ wphi)

    g_c = (1.0 + lam_cs * cs_g**2) / (2.0 * (1.0 + lam_cs / 3.0))
    acc_yint = float(np.sum(wc * a_c * g_c))
    if acc_yint < 1e-8:
        return acc_yint, 100.0, 0.0
    s_n = (g_c * a_c) / acc_yint
    b_n = a_c / max(float(np.sum(wc * a_c)), 1e-30)
    ok = a_c > 1e-10
    h_c = cs_g**2 / (1.0 + lam_cs * cs_g**2) - (1.0 / 3.0) / (1.0 + lam_cs / 3.0)
    w_ok = wc[ok]; s_ok = s_n[ok]; b_ok = b_n[ok]; h_ok = h_c[ok]
    I_aa = float(np.sum(w_ok * (s_ok**2) / b_ok))
    I_al = float(np.sum(w_ok * (s_ok**2 * h_ok) / b_ok))
    I_ll = float(np.sum(w_ok * (s_ok**2 * h_ok**2) / b_ok))
    det = I_aa * I_ll - I_al**2
    if det <= 1e-30:
        return acc_yint, 100.0, 0.0
    return acc_yint, float(np.sqrt(I_aa / det)), float(-I_al / np.sqrt(I_aa * I_ll))


def _obs_linear_system(Sigma: np.ndarray, x0: np.ndarray, x1: np.ndarray, J_nuis: np.ndarray,
                       obs: str, Ms_s: np.ndarray, pTs_s: np.ndarray, dpTs_s: np.ndarray):
    """Build whitened nuisance Jacobian WJo and signal vector wdo for observable obs."""
    C_o = emod.propagate_observable_covariance(Sigma, x0, obs, Ms_s, pTs_s, dpTs_s)
    f0 = emod.observable_from_2d(x0, obs, Ms_s, pTs_s, dpTs_s)
    f1 = emod.observable_from_2d(x1, obs, Ms_s, pTs_s, dpTs_s)
    G = np.zeros((len(f0), len(x0)))
    n_half = len(x0) // 2
    for j in range(len(x0)):
        eps = 1e-5 * max(abs(x0[j]), 1e-12) if j < n_half else 1e-5
        xp = x0.copy(); xm = x0.copy(); xp[j] += eps; xm[j] -= eps
        G[:, j] = (emod.observable_from_2d(xp, obs, Ms_s, pTs_s, dpTs_s)
                   - emod.observable_from_2d(xm, obs, Ms_s, pTs_s, dpTs_s)) / (2.0 * eps)
    d_so, L_ro, _ = emod._cholesky_equilibrated(C_o)
    WJo = np.linalg.solve(L_ro, (G @ J_nuis) / d_so[:, None])
    wdo = np.linalg.solve(L_ro, (f1 - f0) / d_so)
    return WJo, wdo


def _fisher_and_bayes(WJo: np.ndarray, wdo: np.ndarray, pr_vec: np.ndarray,
                      kappa_prior: float = 1.0, a_max: float = 2.0):
    """Exact marginalized Fisher dchi2 and Asimov point/composite Bayes factor (A_rho ~ U[0, 0.5*a_max])."""
    raw = float(np.dot(wdo, wdo))
    It = WJo.T @ WJo
    if np.isfinite(kappa_prior):
        It = It + np.diag(1.0 / (kappa_prior * pr_vec)**2)
    Is = WJo.T @ wdo
    F = float(raw - Is @ np.linalg.solve(It, Is))
    lnB_pt = 0.5 * F
    if F > 1e-9:
        erf_sum = float(special.erf(np.sqrt(0.5 * F) * (a_max - 1.0)) + special.erf(np.sqrt(0.5 * F)))
        lnB_comp = 0.5 * F + 0.5 * np.log(np.pi / (2.0 * F)) + np.log(max(erf_sum, 1e-300)) - np.log(a_max)
    else:
        lnB_comp = 0.0
    return F, lnB_pt, lnB_comp, lnB_comp - lnB_pt


def _compute_frame_bundle(fb, Ms: np.ndarray, pTs: np.ndarray, frame: str = "HX") -> dict:
    """Compute H0, H1* (3 pol modes), and exact 5-nuisance Jacobian in frame ('HX' or 'CS')."""
    n = len(Ms) * len(pTs)
    g_i  = fb.compute_grid(Ms, pTs, T_sw=0.160, include_H1=True, m_star=0.775, Gamma=0.35,
                           A_rho_frac=0.5, T_max=0.465, pol_mode="isotropic_vec", frame=frame)
    g_p  = fb.compute_grid(Ms, pTs, T_sw=0.160, include_H1=True, m_star=0.775, Gamma=0.35,
                           A_rho_frac=0.5, T_max=0.465, pol_mode="pwave_pipi", frame=frame)
    g_l  = fb.compute_grid(Ms, pTs, T_sw=0.160, include_H1=True, m_star=0.775, Gamma=0.35,
                           A_rho_frac=0.5, T_max=0.465, pol_mode="inmed_split_L", frame=frame)
    g_tp = fb.compute_grid(Ms, pTs, T_sw=0.162, include_H1=False, frame=frame)
    g_tm = fb.compute_grid(Ms, pTs, T_sw=0.158, include_H1=False, frame=frame)
    g_gp = fb.compute_grid(Ms, pTs, T_sw=0.160, include_H1=False, had_gam_scale=1.25, frame=frame)
    g_gm = fb.compute_grid(Ms, pTs, T_sw=0.160, include_H1=False, had_gam_scale=0.75, frame=frame)

    def _vec(g, use_H1=False, aq=1.0, ah=1.0, af=1.0):
        yq = g["y_q1"] if use_H1 else g["y_q0"]
        wq = g["w_q1"] if use_H1 else g["w_q0"]
        lq = g["lam_q1"] if use_H1 else g["lam_q0"]
        ye = aq * yq + ah * g["y_had"] + af * g["y_fo"]
        we = aq * wq + ah * g["w_had"] + af * g["w_fo"]
        le = (aq * wq * lq + ah * g["w_had"] * g["lam_had"] + af * g["w_fo"] * g["lam_fo"]) / np.maximum(we, 1e-300)
        return ye, le, np.concatenate([ye.ravel(), le.ravel()])

    y0, l0, x0 = _vec(g_i, False)
    y1, li, xi = _vec(g_i, True)
    _,  lp, xp = _vec(g_p, True)
    _,  ll, xl = _vec(g_l, True)

    J = np.zeros((2 * n, 5))
    J[:, 0] = (_vec(g_tp)[2] - _vec(g_tm)[2]) / 0.004
    J[:, 1] = (_vec(g_i, aq=1.01)[2] - _vec(g_i, aq=0.99)[2]) / 0.02
    J[:, 2] = (_vec(g_i, ah=1.01)[2] - _vec(g_i, ah=0.99)[2]) / 0.02
    J[:, 3] = (_vec(g_gp)[2] - _vec(g_gm)[2]) / 0.50
    J[:, 4] = (_vec(g_i, af=1.01)[2] - _vec(g_i, af=0.99)[2]) / 0.02
    return {"y0": y0, "l0": l0, "x0": x0, "y1": y1, "xi": xi, "xp": xp, "xl": xl, "li": li, "lp": lp, "ll": ll, "J_nuis": J}


def check_576bin_and_extended_tests(res: dict) -> dict:
    """Run Checks 1-5 sharing one ALICE 5.02 TeV fireball bundle."""
    Ms = np.array(res["grid_axes"]["Ms_GeV"])
    dMs = np.array(res["grid_axes"]["dMs_GeV"])
    pTs = np.array(res["grid_axes"]["pTs_GeV"])
    dpTs = np.array(res["grid_axes"]["dpTs_GeV"])
    nM, npT = len(Ms), len(pTs)
    n = nM * npT
    pr = np.array([0.0125, 0.25, 0.20, 0.25, 0.35])
    P_inv = np.diag(1.0 / pr**2)

    qgp = sm.LaineQGPModel()
    twin = sm.ConstrainedRhoTwin(qgp, n_w=400, w_max_T=40.0)
    fb = fp.FireballCalculator(fp.FIREBALL_ALICE_502, qgp, twin, n_tau=40, n_r=5, n_phi=10, n_eta=12)

    hx = _compute_frame_bundle(fb, Ms, pTs, frame="HX")
    yt0, yt1, l0, l1 = hx["y0"], hx["y1"], hx["l0"], hx["li"]
    J_nuis_2d = hx["J_nuis"]

    ag08 = emod.compute_acceptance_grids(Ms, pTs, l0, eta_e_max=0.80, pT_e_min=0.2)
    em6 = emod.build_alice3_covariance(yt0, l0, Ms, dMs, pTs, dpTs, ag08, L_int_nb=35.0, corr_regime="nominal")

    # ------------------------------------------------------------------
    # PART 1: Direct 576-bin 3D (M, pT, |cos theta*|) raw-count sufficiency test
    # ------------------------------------------------------------------
    n_c = 8
    c_edges = np.linspace(0.0, 1.0, n_c + 1)
    c_mids = 0.5 * (c_edges[:-1] + c_edges[1:])
    dc = c_edges[1] - c_edges[0]

    mu0_3d = np.zeros(n * n_c); mu1_3d = np.zeros(n * n_c); var_stat_3d = np.zeros(n * n_c)
    J_3d = np.zeros((n * n_c, 2 * n)); active = np.zeros(n * n_c, dtype=bool)
    raw_2d_stat_exact = 0.0

    for i, M in enumerate(Ms):
        for j, pT in enumerate(pTs):
            k_cell = i * npT + j
            a_c = _eval_acceptance_c_bins(float(M), float(pT), c_mids, eta_e_max=0.80, pT_e_min=0.2)
            g0 = (1.0 + l0[i, j] * c_mids**2) / (2.0 * (1.0 + l0[i, j] / 3.0))
            g1 = (1.0 + l1[i, j] * c_mids**2) / (2.0 * (1.0 + l1[i, j] / 3.0))
            dg0_dl = (c_mids**2 / (1.0 + l0[i, j] * c_mids**2) - (1.0 / 3.0) / (1.0 + l0[i, j] / 3.0)) * g0
            acc_8 = float(np.sum(2.0 * dc * a_c * g0))
            if acc_8 < 1e-8:
                continue
            scale_c = em6["N_exc"][i, j] / acc_8
            s_exc_0 = scale_c * (2.0 * dc * a_c * g0)
            s_exc_1 = scale_c * (yt1[i, j] / yt0[i, j]) * (2.0 * dc * a_c * g1)
            a_frac = a_c / max(float(np.sum(a_c)), 1e-30)
            v_c = em6["S_raw"][i, j] * a_frac + 2.0 * em6["B_comb"][i, j] * a_frac

            sl = slice(k_cell * n_c, (k_cell + 1) * n_c)
            mu0_3d[sl] = s_exc_0; mu1_3d[sl] = s_exc_1; var_stat_3d[sl] = v_c
            J_3d[sl, k_cell] = s_exc_0 / yt0[i, j]
            J_3d[sl, n + k_cell] = scale_c * (2.0 * dc * a_c * dg0_dl)
            ok_c = (a_c > 1e-6) & (v_c > 0.0)
            active[sl] = ok_c

            J2 = np.column_stack([J_3d[sl, k_cell][ok_c], J_3d[sl, n + k_cell][ok_c]])
            I2 = J2.T @ (J2 / v_c[ok_c, None])
            dx = np.array([yt1[i, j] - yt0[i, j], l1[i, j] - l0[i, j]])
            raw_2d_stat_exact += float(dx @ I2 @ dx)

    Ja = J_3d[active, :]; d3 = (mu1_3d - mu0_3d)[active]; v3 = var_stat_3d[active]
    Sig3_tot = 0.5 * ((np.diag(v3) + Ja @ em6["Sigma_syst"] @ Ja.T) + (np.diag(v3) + Ja @ em6["Sigma_syst"] @ Ja.T).T)
    d_s3, L_r3, cond3 = emod._cholesky_equilibrated(Sig3_tot)
    raw_3d = float(np.sum(np.linalg.solve(L_r3, d3 / d_s3)**2))
    raw_3d_stat = float(np.sum(d3**2 / v3))

    d_s2, L_r2, _ = emod._cholesky_equilibrated(em6["Sigma_tot"])
    raw_2d = float(np.sum(np.linalg.solve(L_r2, (hx["xi"] - hx["x0"]) / d_s2)**2))

    WJ3 = np.linalg.solve(L_r3, (Ja @ J_nuis_2d) / d_s3[:, None])
    wd3 = np.linalg.solve(L_r3, d3 / d_s3)
    fish_3d = float(np.dot(wd3, wd3) - (WJ3.T @ wd3) @ np.linalg.solve(WJ3.T @ WJ3 + P_inv, WJ3.T @ wd3))

    WJ2 = np.linalg.solve(L_r2, J_nuis_2d / d_s2[:, None])
    wd2 = np.linalg.solve(L_r2, (hx["xi"] - hx["x0"]) / d_s2)
    fish_2d = float(np.dot(wd2, wd2) - (WJ2.T @ wd2) @ np.linalg.solve(WJ2.T @ WJ2 + P_inv, WJ2.T @ wd2))

    # ------------------------------------------------------------------
    # PART 2: Exact Nuisance-by-Nuisance Degeneracy & Correlation Decomposition
    # ------------------------------------------------------------------
    nuis_names = ["T_sw", "alpha_QGP", "alpha_had", "Delta_Gam_had", "alpha_fo"]
    obs_core = ["dNdM", "dNdM_pol1d", "d2N_dMdpT", "combined_yield_pol"]
    sys_iso = {o: _obs_linear_system(em6["Sigma_tot"], hx["x0"], hx["xi"], J_nuis_2d, o, Ms, pTs, dpTs) for o in obs_core}
    sys_pw  = {o: _obs_linear_system(em6["Sigma_tot"], hx["x0"], hx["xp"], J_nuis_2d, o, Ms, pTs, dpTs) for o in obs_core}

    decomp = {}
    for obs in ["dNdM", "d2N_dMdpT", "combined_yield_pol"]:
        WJo, wdo = sys_iso[obs]
        raw_o = float(np.dot(wdo, wdo))
        M_all = np.column_stack([wdo, WJo])
        F_all = M_all.T @ M_all; F_all[1:, 1:] += P_inv
        Cov_all = np.linalg.inv(F_all); sd_all = np.sqrt(np.diag(Cov_all))
        fish_all = float(1.0 / Cov_all[0, 0])
        corr_A = {nuis_names[k]: float(Cov_all[0, k + 1] / (sd_all[0] * sd_all[k + 1])) for k in range(5)}
        single_pen = {}
        fix_gain = {}
        for k in range(5):
            jk = WJo[:, k]
            dchi2_k = raw_o - (float(np.dot(jk, wdo))**2) / float(np.dot(jk, jk) + 1.0 / pr[k]**2)
            single_pen[nuis_names[k]] = {"dchi2_marg_single": float(dchi2_k)}
            keep = [m for m in range(5) if m != k]
            Wk = WJo[:, keep]; Ik = Wk.T @ Wk + np.diag(1.0 / pr[keep]**2)
            fk = float(raw_o - (Wk.T @ wdo) @ np.linalg.solve(Ik, Wk.T @ wdo))
            fix_gain[nuis_names[k]] = {"dchi2_if_known": fk, "gain": fk - fish_all}
        decomp[obs] = {"raw": raw_o, "fisher_all": fish_all, "eta_deg": fish_all / raw_o,
                       "corr_A_theta": corr_A, "single_nuisance_only": single_pen, "if_nuisance_known_exactly": fix_gain}

    # ------------------------------------------------------------------
    # PART 3: Prior-Width Sweep (to flat/uninformative) & Exact Bayesian Evidence
    # ------------------------------------------------------------------
    prior_sweep = {}
    for kap in [0.5, 1.0, 2.0, 5.0, np.inf]:
        lbl = "flat" if not np.isfinite(kap) else f"{kap:.1f}x"
        prior_sweep[lbl] = {o: _fisher_and_bayes(*sys_iso[o], pr, kap)[0] for o in obs_core}

    bayes = {}
    rng = np.random.default_rng(2026)
    ug, wg = np.polynomial.legendre.leggauss(64)
    ag = 0.5 * 2.0 * (ug + 1.0); wag = 0.5 * wg
    for mtag, sc in [("isotropic_vec", sys_iso), ("pwave_pipi", sys_pw)]:
        bayes[mtag] = {}
        for o in obs_core:
            F, lnB_pt, lnB_c, occ = _fisher_and_bayes(*sc[o], pr, 1.0, a_max=2.0)
            entry = {"F": F, "lnB_pt": lnB_pt, "B_pt": float(np.exp(lnB_pt)),
                     "lnB_comp": lnB_c, "B_comp": float(np.exp(lnB_c)), "occam": occ,
                     "post_prob": float(1.0 / (1.0 + np.exp(-lnB_c)))}
            if mtag == "isotropic_vec" and o in ("dNdM", "d2N_dMdpT", "combined_yield_pol"):
                WJo, wdo = sc[o]
                v = wdo - WJo @ np.linalg.solve(WJo.T @ WJo + P_inv, WJo.T @ wdo)
                sig_u = float(np.sqrt(np.dot(v, v)))
                for hkey, a_t in [("H0", 0.0), ("H1", 1.0)]:
                    u_d = a_t * F + sig_u * rng.standard_normal(10000)
                    li = ag[None, :] * u_d[:, None] - 0.5 * (ag[None, :]**2) * F
                    mm = np.max(li, axis=1, keepdims=True)
                    lnB_d = mm[:, 0] + np.log(np.sum(wag[None, :] * np.exp(li - mm), axis=1))
                    entry[f"toy_{hkey}_med"] = float(np.median(lnB_d))
                    entry[f"toy_{hkey}_p_strong"] = float(np.mean(lnB_d > 3.0))
            bayes[mtag][o] = entry

    # ------------------------------------------------------------------
    # PART 4: Mass-Window & omega/phi Peak-Masking Ablation (under ONE Sigma_2D)
    # ------------------------------------------------------------------
    masks = {
        "full_12":       np.ones(nM, dtype=bool),
        "mask_om_phi":   ~np.isin(np.round(Ms, 3), [0.775, 1.050]),
        "lmr_le_1p20":   Ms <= 1.201,
        "lmr_le_1p05":   Ms <= 1.051,
        "drop_0p30":     Ms >= 0.399,
        "clean_lmr_7":   (Ms >= 0.399) & (Ms <= 1.201) & (~np.isin(np.round(Ms, 3), [0.775, 1.050])),
    }
    window_ablation = {}
    for mname, mbool in masks.items():
        idx_m = np.where(mbool)[0]
        idx_y = np.concatenate([np.arange(i * npT, (i + 1) * npT) for i in idx_m])
        idx_f = np.concatenate([idx_y, n + idx_y])
        Sig_s = em6["Sigma_tot"][np.ix_(idx_f, idx_f)]
        window_ablation[mname] = {}
        for o in ["dNdM", "d2N_dMdpT", "combined_yield_pol"]:
            WJo, wdo = _obs_linear_system(Sig_s, hx["x0"][idx_f], hx["xi"][idx_f], J_nuis_2d[idx_f, :], o, Ms[idx_m], pTs, dpTs)
            F, _, lnB_c, _ = _fisher_and_bayes(WJo, wdo, pr, 1.0)
            window_ablation[mname][o] = {"F": F, "lnB_comp": lnB_c}

    # ------------------------------------------------------------------
    # PART 5: Collins-Soper (CS) vs Helicity (HX) Frame Polarization Comparison
    # ------------------------------------------------------------------
    cs = _compute_frame_bundle(fb, Ms, pTs, frame="CS")
    a_hx0, k_hx0, _ = fp.acceptance_profile_and_Kpol(0.775, 1e-4, 0.15, eta_e_max=0.80, n_c=48, n_p=24)
    a_cs0, k_cs0, _ = acceptance_profile_and_Kpol_CS(0.775, 1e-4, 0.15, eta_e_max=0.80, n_c=48, n_p=24)
    assert abs(a_cs0 - a_hx0) / a_hx0 < 1e-6 and abs(k_cs0 - k_hx0) / k_hx0 < 1e-6

    acc_c = np.zeros((nM, npT)); K_c = np.zeros((nM, npT)); r_c = np.zeros((nM, npT))
    for i, M in enumerate(Ms):
        for j, pT in enumerate(pTs):
            acc_c[i, j], K_c[i, j], r_c[i, j] = acceptance_profile_and_Kpol_CS(float(M), float(pT), float(cs["l0"][i, j]), eta_e_max=0.80)
    em6_cs = emod.build_alice3_covariance(cs["y0"], cs["l0"], Ms, dMs, pTs, dpTs, (acc_c, K_c, r_c), L_int_nb=35.0, corr_regime="nominal")

    frame_cmp = {
        "med_K_HX": float(np.median(ag08[1])), "med_K_CS": float(np.median(K_c)),
        "med_sigl_HX": float(np.median(em6["sig_l_tot"])), "med_sigl_CS": float(np.median(em6_cs["sig_l_tot"])),
        "modes": {},
    }
    for mode, k1 in [("isotropic_vec", "xi"), ("pwave_pipi", "xp"), ("inmed_split_L", "xl")]:
        row = {}
        for fname, em_f, b_f in [("HX", em6, hx), ("CS", em6_cs, cs)]:
            row[fname] = {o: _fisher_and_bayes(*_obs_linear_system(em_f["Sigma_tot"], b_f["x0"], b_f[k1], b_f["J_nuis"], o, Ms, pTs, dpTs), pr, 1.0)[0]
                          for o in ["d2N_dMdpT", "lambda_HX", "combined_yield_pol"]}
        frame_cmp["modes"][mode] = row

    return {
        "n_active_3d_bins": int(np.sum(active)),
        "raw_3d_stat": raw_3d_stat, "raw_2d_stat": raw_2d_stat_exact,
        "raw_3d_tot": raw_3d, "raw_2d_tot": raw_2d,
        "fisher_3d_tot": fish_3d, "fisher_2d_tot": fish_2d,
        "rel_diff_fisher_3d_vs_2d": abs(fish_3d - fish_2d) / fish_2d,
        "cond_corr_3d": cond3,
        "nuisance_decomposition": decomp,
        "prior_sweep": prior_sweep,
        "bayesian_evidence": bayes,
        "window_ablation": window_ablation,
        "frame_comparison": frame_cmp,
    }


def verify_kpol_toy_mc(M=0.70, pT=1.50, lam_true=0.15, eta_e_max=0.80, pT_e_min=0.2,
                       S_tot=200000.0, SB=0.01, n_toys=4000, n_bins=48, seed=12345):
    """Verify acceptance_profile_and_Kpol against 4,000 binned Poisson cos(theta*) toys."""
    _, K_analytic, rho_analytic = fp.acceptance_profile_and_Kpol(
        M, pT, lam_true, eta_e_max=eta_e_max, pT_e_min=pT_e_min, n_y=6, n_c=48, n_p=24
    )
    edges = np.linspace(-1.0, 1.0, n_bins + 1)
    cs = 0.5 * (edges[:-1] + edges[1:]); dc = edges[1] - edges[0]
    a_c = _eval_acceptance_c_bins(M, pT, np.abs(cs), eta_e_max=eta_e_max, pT_e_min=pT_e_min)
    g_c = (1.0 + lam_true * cs**2) / (2.0 * (1.0 + lam_true / 3.0))
    s_n = (g_c * a_c) / np.sum(g_c * a_c * dc)
    b_n = a_c / np.sum(a_c * dc)
    B_tot = S_tot / SB
    S_exp = S_tot * s_n * dc; B_exp = B_tot * b_n * dc
    var_bin = S_exp + 2.0 * B_exp
    ok = a_c > 1e-6

    rng = np.random.default_rng(seed)
    Y_sub = rng.poisson(S_exp[ok] + B_exp[ok], size=(n_toys, np.sum(ok))) - rng.poisson(B_exp[ok], size=(n_toys, np.sum(ok)))
    c_ok = cs[ok]; v_ok = var_bin[ok]; s_ok = S_exp[ok]
    h_ok = c_ok**2 / (1.0 + lam_true * c_ok**2) - (1.0 / 3.0) / (1.0 + lam_true / 3.0)
    X = np.column_stack([s_ok, s_ok * h_ok]); W = 1.0 / v_ok
    XtWX = X.T @ (X * W[:, None])
    rhs = ((Y_sub - s_ok[None, :]) * W[None, :]) @ X
    sol = np.linalg.solve(XtWX, rhs.T).T
    sig_S_rel = np.sqrt(S_tot + 2.0 * B_tot) / S_tot
    return K_analytic, float(np.std(sol[:, 1]) / sig_S_rel), rho_analytic, float(np.corrcoef(sol[:, 0], sol[:, 1])[0, 1])


def check_dynamics_and_confounders(res: dict) -> None:
    """
    [8] Fireball-dynamics sensitivity (a_perp, tau0, env_mode) & unmodeled-confounder
        false-positive leakage audit under ONE unified ALICE3_6yr covariance.
    """
    Ms = np.array(res["grid_axes"]["Ms_GeV"]); dMs = np.array(res["grid_axes"]["dMs_GeV"])
    pTs = np.array(res["grid_axes"]["pTs_GeV"]); dpTs = np.array(res["grid_axes"]["dpTs_GeV"])
    n = len(Ms) * len(pTs)
    pr0 = np.array([0.0125, 0.25, 0.20, 0.25, 0.35])
    P_inv = np.diag(1.0 / pr0**2)
    qgp = sm.LaineQGPModel()
    twin = sm.ConstrainedRhoTwin(qgp, n_w=400, w_max_T=40.0)

    def _vec(g, use_H1=False, aq=1.0, ah=1.0, af=1.0):
        yq = g["y_q1"] if use_H1 else g["y_q0"]
        wq = g["w_q1"] if use_H1 else g["w_q0"]
        lq = g["lam_q1"] if use_H1 else g["lam_q0"]
        ye = aq * yq + ah * g["y_had"] + af * g["y_fo"]
        we = aq * wq + ah * g["w_had"] + af * g["w_fo"]
        le = (aq * wq * lq + ah * g["w_had"] * g["lam_had"] + af * g["w_fo"] * g["lam_fo"]) / np.maximum(we, 1e-300)
        return ye, le, np.concatenate([ye.ravel(), le.ravel()])

    def _eval_cfg(cfg, env_mode="smooth", label="nominal"):
        fb = fp.FireballCalculator(cfg, qgp, twin, n_tau=40, n_r=5, n_phi=10, n_eta=12)
        g01 = fb.compute_grid(Ms, pTs, T_sw=0.160, include_H1=True, m_star=0.775, Gamma=0.35,
                              A_rho_frac=0.5, T_max=0.465, pol_mode="isotropic_vec", env_mode=env_mode)
        g_tp = fb.compute_grid(Ms, pTs, T_sw=0.162, include_H1=False)
        g_tm = fb.compute_grid(Ms, pTs, T_sw=0.158, include_H1=False)
        g_gp = fb.compute_grid(Ms, pTs, T_sw=0.160, include_H1=False, had_gam_scale=1.25)
        g_gm = fb.compute_grid(Ms, pTs, T_sw=0.160, include_H1=False, had_gam_scale=0.75)
        y0, l0, x0 = _vec(g01, False); _, _, x1 = _vec(g01, True)
        J = np.zeros((2 * n, 5))
        J[:, 0] = (_vec(g_tp)[2] - _vec(g_tm)[2]) / 0.004
        J[:, 1] = (_vec(g01, aq=1.01)[2] - _vec(g01, aq=0.99)[2]) / 0.02
        J[:, 2] = (_vec(g01, ah=1.01)[2] - _vec(g01, ah=0.99)[2]) / 0.02
        J[:, 3] = (_vec(g_gp)[2] - _vec(g_gm)[2]) / 0.50
        J[:, 4] = (_vec(g01, af=1.01)[2] - _vec(g01, af=0.99)[2]) / 0.02
        ag = emod.compute_acceptance_grids(Ms, pTs, l0, eta_e_max=0.80, pT_e_min=0.2)
        em = emod.build_alice3_covariance(y0, l0, Ms, dMs, pTs, dpTs, ag, L_int_nb=35.0, corr_regime="nominal")
        out = {"fb": fb, "em": em, "x0": x0, "x1": x1, "J": J}
        for obs in ["dNdM", "d2N_dMdpT", "lambda_HX", "combined_yield_pol"]:
            C = emod.propagate_observable_covariance(em["Sigma_tot"], x0, obs, Ms, pTs, dpTs)
            f0 = emod.observable_from_2d(x0, obs, Ms, pTs, dpTs)
            f1 = emod.observable_from_2d(x1, obs, Ms, pTs, dpTs)
            G = np.zeros((len(f0), 2 * n))
            for j in range(2 * n):
                eps = 1e-5 * max(abs(x0[j]), 1e-12) if j < n else 1e-5
                xp = x0.copy(); xm = x0.copy(); xp[j] += eps; xm[j] -= eps
                G[:, j] = (emod.observable_from_2d(xp, obs, Ms, pTs, dpTs) - emod.observable_from_2d(xm, obs, Ms, pTs, dpTs)) / (2.0 * eps)
            d_s, L_r, _ = emod._cholesky_equilibrated(C)
            WJ = np.linalg.solve(L_r, (G @ J) / d_s[:, None])
            wd = np.linalg.solve(L_r, (f1 - f0) / d_s)
            It = WJ.T @ WJ + P_inv
            F = float(np.dot(wd, wd) - (WJ.T @ wd) @ np.linalg.solve(It, WJ.T @ wd))
            out[obs] = {"F": F, "d_s": d_s, "L_r": L_r, "WJ": WJ, "wd": wd, "It": It, "f0": f0}
        print(f"    {label:24s} (T0={fb.traj['T0']*1e3:5.1f} MeV): dNdM={out['dNdM']['F']:5.2f}, "
              f"y2d={out['d2N_dMdpT']['F']:5.2f}, lam={out['lambda_HX']['F']:4.2f}, "
              f"comb={out['combined_yield_pol']['F']:5.2f} ({out['combined_yield_pol']['F']/out['dNdM']['F']:.2f}x)")
        return out

    print("\n[8a] Fireball-Dynamics & Chiral-Spin Envelope Sensitivity (ALICE3_6yr |eta_e|<0.8, isotropic_vec):")
    nom = _eval_cfg(fp.FIREBALL_ALICE_502, "smooth", "Nominal (a=0.088,t0=0.40)")
    _eval_cfg(replace(fp.FIREBALL_ALICE_502, a_perp=0.065), "smooth", "Weak flow (a=0.065)")
    _eval_cfg(replace(fp.FIREBALL_ALICE_502, a_perp=0.115), "smooth", "Strong flow (a=0.115)")
    _eval_cfg(replace(fp.FIREBALL_ALICE_502, tau0=0.25),    "smooth", "Early therm (t0=0.25)")
    _eval_cfg(replace(fp.FIREBALL_ALICE_502, tau0=0.65),    "smooth", "Late therm (t0=0.65)")
    _eval_cfg(fp.FIREBALL_ALICE_502,                        "step",   "Step envelope f_CS")

    print("\n[8b] Unmodeled-Confounder False-Positive Audit (True H0 + Misspecification):")
    fb_nom = nom["fb"]
    confs = [
        ("QGP c_L=0.5",      fb_nom.compute_grid(Ms, pTs, T_sw=0.160, include_H1=False, c_L=0.5)),
        ("QGP c_L=2.0",      fb_nom.compute_grid(Ms, pTs, T_sw=0.160, include_H1=False, c_L=2.0)),
        ("QGP wexp O(g)",    fb_nom.compute_grid(Ms, pTs, T_sw=0.160, include_H1=False, qgp_variant="wexp")),
        ("a_perp=0.075",     fp.FireballCalculator(replace(fp.FIREBALL_ALICE_502, a_perp=0.075), qgp, twin, n_tau=40, n_r=5, n_phi=10, n_eta=12).compute_grid(Ms, pTs, T_sw=0.160, include_H1=False)),
        ("a_perp=0.101",     fp.FireballCalculator(replace(fp.FIREBALL_ALICE_502, a_perp=0.101), qgp, twin, n_tau=40, n_r=5, n_phi=10, n_eta=12).compute_grid(Ms, pTs, T_sw=0.160, include_H1=False)),
        ("tau0=0.50 fm/c",   fp.FireballCalculator(replace(fp.FIREBALL_ALICE_502, tau0=0.50), qgp, twin, n_tau=40, n_r=5, n_phi=10, n_eta=12).compute_grid(Ms, pTs, T_sw=0.160, include_H1=False)),
    ]
    for cname, g_c in confs:
        _, _, x_c = _vec(g_c, False)
        parts = []
        for obs, short in [("dNdM", "1D"), ("combined_yield_pol", "2D+pol")]:
            ob = nom[obs]
            fc = emod.observable_from_2d(x_c, obs, Ms, pTs, dpTs)
            wy = np.linalg.solve(ob["L_r"], (fc - ob["f0"]) / ob["d_s"])
            v = ob["wd"] - ob["WJ"] @ np.linalg.solve(ob["It"], ob["WJ"].T @ ob["wd"])
            a_hat = float(np.dot(v, wy) / ob["F"])
            z_fp = a_hat * np.sqrt(ob["F"])
            th0 = np.linalg.solve(ob["It"], ob["WJ"].T @ wy)
            chi2_H0 = float(np.sum((wy - ob["WJ"] @ th0)**2) + np.sum((th0 / pr0)**2))
            chi2_res = chi2_H0 - z_fp**2
            parts.append(f"{short}: a_bias={a_hat:+.2f} (Z={z_fp:+.2f}s, chi2_res={chi2_res:.2f})")
            if obs == "combined_yield_pol":
                assert abs(z_fp) < 1.0, f"Unexpected large confounder leakage: {cname} Z={z_fp}"
        print(f"    {cname:16s} | " + " | ".join(parts))


def main():
    t0 = time.time()
    print("=== PC-007886 Standalone Verification & Extended Robustness Suite ===")
    res = json.load(open(os.path.join(HERE, "results_summary.json")))
    if "--dynamics-only" in sys.argv:
        check_dynamics_and_confounders(res)
        print(f"\nDYNAMICS & CONFOUNDER CHECK PASSED in {time.time() - t0:.1f} s.")
        return

    out = check_576bin_and_extended_tests(res)

    print(f"\n[1] 576-bin 3D (M, pT, |cos theta*|) Sufficiency ({out['n_active_3d_bins']} active bins):")
    print(f"    Pure-stat raw dchi2: 3D={out['raw_3d_stat']:.2f} vs 144-bin={out['raw_2d_stat']:.2f} (diff={100*abs(out['raw_3d_stat']-out['raw_2d_stat'])/out['raw_2d_stat']:.2f}%)")
    print(f"    Full-cov  raw dchi2: 3D={out['raw_3d_tot']:.3f} vs 144-bin={out['raw_2d_tot']:.3f} (diff={100*abs(out['raw_3d_tot']-out['raw_2d_tot'])/out['raw_2d_tot']:.2f}%)")
    print(f"    Marginalized Fisher: 3D={out['fisher_3d_tot']:.3f} vs 144-bin={out['fisher_2d_tot']:.3f} (diff={100*out['rel_diff_fisher_3d_vs_2d']:.2f}%, cond_R_3D={out['cond_corr_3d']:.1f})")
    assert out["rel_diff_fisher_3d_vs_2d"] < 0.03

    print("\n[2] Exact Nuisance-by-Nuisance Degeneracy & Correlation Decomposition (ALICE3_6yr):")
    for obs, d in out["nuisance_decomposition"].items():
        print(f"    {obs:18s} (F={d['fisher_all']:.2f}): corr={ {k: round(v,3) for k,v in d['corr_A_theta'].items()} } | "
              f"gain_if_known={ {k: round(v['gain'],2) for k,v in d['if_nuisance_known_exactly'].items()} }")

    print("\n[3] Prior-Width Sensitivity (0.5x to flat/uninformative) & Composite Bayes Factor ln B_10:")
    for lbl, v in out["prior_sweep"].items():
        print(f"    prior={lbl:5s}: dNdM={v['dNdM']:5.2f}, y2d={v['d2N_dMdpT']:5.2f}, comb={v['combined_yield_pol']:5.2f} (comb/dNdM={v['combined_yield_pol']/v['dNdM']:.2f}x)")
    assert out["prior_sweep"]["flat"]["combined_yield_pol"] / out["prior_sweep"]["flat"]["dNdM"] > 2.0
    for mtag in ("isotropic_vec", "pwave_pipi"):
        print(f"    Bayes ({mtag}, A_rho~U[0,1]):")
        for o in ("dNdM", "d2N_dMdpT", "combined_yield_pol"):
            b = out["bayesian_evidence"][mtag][o]
            extra = f" | toy P(lnB>3): H1={100*b['toy_H1_p_strong']:.1f}%, H0={100*b['toy_H0_p_strong']:.1f}%" if "toy_H1_p_strong" in b else ""
            print(f"      {o:18s}: lnB_c={b['lnB_comp']:.2f} (B={b['B_comp']:5.1f}, occ={b['occam']:+.2f}, P={100*b['post_prob']:.1f}%){extra}")

    print("\n[4] Mass-Window & omega/phi Peak-Masking Ablation (under ONE Sigma_2D):")
    for mname, v in out["window_ablation"].items():
        print(f"    {mname:14s}: dNdM={v['dNdM']['F']:5.2f}, y2d={v['d2N_dMdpT']['F']:5.2f}, comb={v['combined_yield_pol']['F']:5.2f} "
              f"(comb/dNdM={v['combined_yield_pol']['F']/v['dNdM']['F']:.2f}x, lnB_c={v['combined_yield_pol']['lnB_comp']:.2f})")

    print("\n[5] Collins-Soper (CS) vs Helicity (HX) Frame Polarization (ALICE3_6yr):")
    fc = out["frame_comparison"]
    print(f"    med K_pol: HX={fc['med_K_HX']:.2f} vs CS={fc['med_K_CS']:.2f} | med sig_lam: HX={fc['med_sigl_HX']:.3f} vs CS={fc['med_sigl_CS']:.3f}")
    for mode, r in fc["modes"].items():
        h, c = r["HX"], r["CS"]
        print(f"    {mode:14s}: HX(y2d={h['d2N_dMdpT']:.2f}, pol={h['lambda_HX']:.2f}, comb={h['combined_yield_pol']:.2f}, add={h['combined_yield_pol']-h['d2N_dMdpT']:+.2f}) | "
              f"CS(y2d={c['d2N_dMdpT']:.2f}, pol={c['lambda_HX']:.2f}, comb={c['combined_yield_pol']:.2f}, add={c['combined_yield_pol']-c['d2N_dMdpT']:+.2f})")
        assert abs(h["d2N_dMdpT"] - c["d2N_dMdpT"]) < 0.02
        assert h["combined_yield_pol"] > c["combined_yield_pol"]

    print("\n[6] 4,000-Toy Poisson MC Verification of acceptance_profile_and_Kpol:")
    for M, pT, lam in [(0.70, 1.50, 0.15), (0.85, 2.60, 0.24)]:
        ka, km, ra, rm = verify_kpol_toy_mc(M, pT, lam)
        diff_pct = 100.0 * abs(km - ka) / ka
        print(f"    (M={M:.2f}, pT={pT:.2f}, lam={lam:.2f}): K_analytic={ka:.4f}, K_MC={km:.4f} (diff={diff_pct:.2f}%) | rho_yl={ra:+.4f} vs {rm:+.4f}")
        assert diff_pct < 3.0 and abs(ra - rm) < 0.04

    print("\n[7] Exact 1D Covariance Projection, SPD & Full DPI Audit:")
    Ms = np.array(res["grid_axes"]["Ms_GeV"]); dMs = np.array(res["grid_axes"]["dMs_GeV"])
    pTs = np.array(res["grid_axes"]["pTs_GeV"]); dpTs = np.array(res["grid_axes"]["dpTs_GeV"])
    yt0 = np.array(res["fiducial_maps_ALICE_5020"]["y_H0"]); l0 = np.array(res["fiducial_maps_ALICE_5020"]["lam_H0"])
    ag08 = emod.compute_acceptance_grids(Ms, pTs, l0, eta_e_max=0.80, pT_e_min=0.2)
    em6 = emod.build_alice3_covariance(yt0, l0, Ms, dMs, pTs, dpTs, ag08, L_int_nb=35.0)
    P_1d = np.zeros((len(Ms), yt0.size))
    for i in range(len(Ms)):
        P_1d[i, i*len(pTs):(i+1)*len(pTs)] = dpTs
    C1d_an = P_1d @ em6["Sigma_tot"][:yt0.size, :yt0.size] @ P_1d.T
    C1d_fd = emod.propagate_observable_covariance(em6["Sigma_tot"], np.concatenate([yt0.ravel(), l0.ravel()]), "dNdM", Ms, pTs, dpTs)
    rel_c1d = float(np.max(np.abs(C1d_an - C1d_fd)) / np.max(np.abs(C1d_an)))
    eig_min = float(np.min(np.linalg.eigvalsh(em6["Sigma_tot"])))
    print(f"    Analytic P_1d vs FD Jacobian max rel diff = {rel_c1d:.2e}; min eig(Sigma_2D) = {eig_min:.3e}")
    assert rel_c1d < 1e-10 and eig_min > 0.0

    for btag in ("ALICE3_6yr", "ALICE3_6yr_33p6nb", "ALICE3_1yr", "ALICE3_6yr_barrel_extrap_constSB", "ALICE3_6yr_barrel_extrap_deta1p6", "ALICE3_6yr_barrel_extrap_mcSB"):
        for pm in ("isotropic_vec", "pwave_pipi", "inmed_split_L"):
            ex = res["observable_comparison"][btag][pm]["excess"]
            assert ex["dNdM"]["fisher_dchi2"] <= ex["d2N_dMdpT"]["fisher_dchi2"] + 1e-6
            assert ex["d2N_dMdpT"]["fisher_dchi2"] <= ex["combined_yield_pol"]["fisher_dchi2"] + 1e-6
            assert ex["dNdM_pol1d"]["fisher_dchi2"] <= ex["combined_yield_pol"]["fisher_dchi2"] + 1e-6
            assert ex["slope_M"]["fisher_dchi2"] <= ex["ln_d2N_dMdpT"]["fisher_dchi2"] + 1e-6
            assert ex["Teff"]["fisher_dchi2"] <= ex["d2N_dMdpT"]["fisher_dchi2"] + 1e-6
    rb = res["extended_validation"]["rebinning_ladder_OU"]
    for i in range(len(rb) - 1):
        assert rb[i]["yield_fisher"] <= rb[i + 1]["yield_fisher"] + 1e-6
        assert rb[i]["comb_fisher"] <= rb[i + 1]["comb_fisher"] + 1e-6
    print("    All DPI inequalities (all benchmarks, polarization modes, and rebinning ladder) PASSED!")
    if "--dynamics" in sys.argv:
        check_dynamics_and_confounders(res)
    print(f"\nALL VERIFICATION & ROBUSTNESS CHECKS PASSED in {time.time() - t0:.1f} s.")


if __name__ == "__main__":
    main()

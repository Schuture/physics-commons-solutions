#!/usr/bin/env python3
"""
Fast, vectorized multi-probe sequential e-value test of flat LambdaCDM vs CPL (w0, wa)
across DESI BAO, SN Ia (Pantheon, DES, Union lineages), and compressed CMB releases.

Strictly finite-sample proved composite-null e-values (sup_{phi in Phi} E_{LCDM,phi}[E] <= 1):
  1. E_fiss (PRIMARY): Rao-Blackwellized Gaussian Data-Fission Split-LRT with canonical
     1/3 : 2/3 Fisher-information split (tau = sqrt(2), Cov(D_1) = 3 C, Cov(D_2) = (3/2) C)
     and Default box [-1.5, -0.5] x [-2.0, 1.0]. Evaluated with certified global null
     denominators over closed Phi (CertifiedNullCertifier), strictly per-draw independent
     training fits on D_1, and unclipped defensive-mixture importance sampling (beta = 0.05;
     exact finite-sample e-value for every M >= 1 by Tonelli's theorem, with ~2.5% SE at
     M = 1200). Requires exact Gaussianity with known covariance (the likelihood model of
     this problem) and ZERO linearity or constant-Jacobian assumption.
  2. E_UI_mix & E_UI: Deterministic, distribution-free cross-probe Universal Inference
     (Wasserman et al. 2020), using either D_1-posterior mixture over the Default box
     (27-pt discrete nuisance support) or point MLE, with certified global null
     denominators over closed Phi (accounting for residual h dependence in SN-only).
  3. E_prof_broad / E_prof_pre: Deterministic, distribution-free mixture-over-profile
     int L(D|theta,phi) pi(theta) pi(phi) dtheta dphi / sup_phi L(D|theta_0,phi)
     with certified global null denominators over closed Phi.
  4. E_prod_fiss & E_prod_prof: Strictly finite-sample proved independent per-probe
     products E_BAO * E_SN * E_CMB (with SN-only residual h dependence certified).

Clearly relabeled approximate benchmarks (NOT proved composite-null e-values):
  5. R_mix_PLR: Uniform mixture over the (w0, wa) box of 3D-profiled likelihood ratios.
     Exact null expectation = 1 ONLY when the nuisance Jacobian A_theta is independent
     of theta; in CPL cosmology A_theta varies with (w0, wa), pushing the null
     expectation above 1 (e.g. 1.041 +/- 0.001 at (-0.672, 0.483) on DR2+Union3+PR4).
  6. BF_broad: Broad flat-nuisance-prior Bayes factor (valid in prior expectation under
     pi_Phi, not uniformly over phi in Phi).
  7. R_prod_indep: Product of single-probe PLR mixtures (same non-constant-Jacobian gap
     in the BAO and SN factors; removed from the strictly finite-sample list).

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
    python3 -u sequential_evalue.py \
    --bao-dir data \
    --sn-dir sn_data \
    --out results/results_main.json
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
from scipy.stats import chi2 as chi2_dist, norm

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cosmology_likelihoods import (
    load_desi, load_all_sn, load_all_cmb,
    BAODataset, SNDataset, CMBDataset,
    OMEGA_NU_H2, z_star_recfast,
    C_LIGHT, _GL16_X, _GL16_W, _GL64_X, _GL64_W, _GL8_X, _GL8_W,
    Y_NU0, ONE_NU_REL_H2, OMEGA_GAMMA_H2, RHO_NU0_H2,
)
from data_fission_evalue import (
    TAU_CANONICAL,
    eval_fission_evalue,
    eval_ui_mix_cross_probe,
    eval_per_probe_proved_products,
    get_null_certifier,
    _eval_whitened_model_batch,
)

BOX_PRIORS = {
    "Narrow":  (-1.2, -0.8, -1.0, 0.5),
    "Default": (-1.5, -0.5, -2.0, 1.0),
    "Wide":    (-2.0,  0.0, -3.0, 2.0),
    "Ong":     (-3.0,  1.0, -3.0, 2.0),
}

NUIS_BOX_BROAD = ((0.18, 0.50), (0.52, 0.85), (0.019, 0.025))
PHI_LO = np.array([b[0] for b in NUIS_BOX_BROAD])
PHI_HI = np.array([b[1] for b in NUIS_BOX_BROAD])
VOL_BROAD = float(np.prod(PHI_HI - PHI_LO))

NUIS_GAUSS_PRE = {
    "mean": np.array([0.29, 0.70, 0.0223]),
    "std": np.array([0.04, 0.05, 0.0007]),
}


def box_grid(box, n=30):
    w0 = np.linspace(box[0], box[1], n)
    wa = np.linspace(box[2], box[3], n)
    W0, WA = np.meshgrid(w0, wa, indexing="ij")
    return np.stack([W0.ravel(), WA.ravel()], axis=1)


def thawing_grid(n_w0=40, n_wa=25, w0_hi=-0.85):
    pts = []
    for w0 in np.linspace(-1.0, w0_hi, n_w0):
        lo, hi = -3.0 * (1.0 + w0), -1.0 * (1.0 + w0)
        for wa in np.linspace(lo, hi, n_wa):
            pts.append((w0, wa))
    return np.array(pts)


def freezing_grid(n=80):
    return box_grid((-0.95, -0.75, 0.0, 0.3), n=n)


def in_nuis_box(phi):
    return (phi[0] > PHI_LO[0]) and (phi[0] < PHI_HI[0]) and (phi[1] > PHI_LO[1]) and (phi[1] < PHI_HI[1]) and (phi[2] > PHI_LO[2]) and (phi[2] < PHI_HI[2])


class JointLikelihood:
    def __init__(self, bao: BAODataset | None, sn: SNDataset | None, cmb: CMBDataset | None,
                 rd_mode="aubourg_cal"):
        self.bao = bao
        self.sn = sn
        self.cmb = cmb
        self.rd_mode = rd_mode
        self.bao_val = bao.values if bao is not None else None
        self.sn_y_red = sn.y_red if sn is not None else None
        self.cmb_mean = cmb.mean if cmb is not None else None

        if bao is not None:
            lo, hi = bao.z_edges[:-1, None], bao.z_edges[1:, None]
            xm = 0.5 * (hi - lo) * _GL16_X[None, :] + 0.5 * (hi + lo)
            self._bao_dz = 0.5 * (hi[:, 0] - lo[:, 0])
            a = 1.0 / (1.0 + xm)
            self._bao_lna = np.log(a)
            self._bao_oma = 1.0 - a
            y = Y_NU0 * a
            self._bao_rhonu = ONE_NU_REL_H2 * (2.0 + (1.0 + y ** 1.83) ** (1.0 / 1.83)) / (a ** 4)
            self._bao_a3 = 1.0 / (a ** 3)
            self._bao_a4 = 1.0 / (a ** 4)
            az = 1.0 / (1.0 + bao.z)
            yz = Y_NU0 * az
            self._bao_lnaz = np.log(az)
            self._bao_omaz = 1.0 - az
            self._bao_rhonuz = ONE_NU_REL_H2 * (2.0 + (1.0 + yz ** 1.83) ** (1.0 / 1.83)) / (az ** 4)
            self._bao_az3 = 1.0 / (az ** 3)
            self._bao_az4 = 1.0 / (az ** 4)
            self._m_dm = bao.kind == "DM"
            self._m_dh = bao.kind == "DH"
            self._m_dv = bao.kind == "DV"

        if sn is not None:
            g = sn._int_grid
            lo, hi = g[:-1, None], g[1:, None]
            xm = 0.5 * (hi - lo) * _GL8_X[None, :] + 0.5 * (hi + lo)
            self._sn_dz = 0.5 * (hi[:, 0] - lo[:, 0])
            a = 1.0 / (1.0 + xm)
            self._sn_lna = np.log(a)
            self._sn_oma = 1.0 - a
            y = Y_NU0 * a
            self._sn_rhonu = ONE_NU_REL_H2 * (2.0 + (1.0 + y ** 1.83) ** (1.0 / 1.83)) / (a ** 4)
            self._sn_a3 = 1.0 / (a ** 3)
            self._sn_a4 = 1.0 / (a ** 4)

    def forward_batch(self, w0: np.ndarray, wa: np.ndarray, phis: np.ndarray):
        """Vectorized forward model for K tuples (w0[k], wa[k], phis[k])."""
        K = len(w0)
        om, h, ob = phis[:, 0], phis[:, 1], phis[:, 2]
        omh2 = om * h * h
        ocb = omh2 - OMEGA_NU_H2
        ode = h * h - ocb - OMEGA_GAMMA_H2 - RHO_NU0_H2
        invalid = (om <= 0.08) | (om >= 0.80) | (h <= 0.35) | (h >= 1.10) | (ob <= 0.010) | (ob >= 0.040) | (ocb <= 0.02)
        pw = (-3.0 * (1.0 + w0 + wa))[:, None, None]
        pwa = (-3.0 * wa)[:, None, None]
        tot = np.zeros(K, dtype=np.float64)
        bao_th = g_sn = cmb_th = None

        if self.bao is not None:
            fde = np.exp(np.clip(pw * self._bao_lna[None] + pwa * self._bao_oma[None], -80.0, 80.0))
            rhs = ocb[:, None, None] * self._bao_a3[None] + OMEGA_GAMMA_H2 * self._bao_a4[None] + self._bao_rhonu[None] + ode[:, None, None] * fde
            invalid |= np.any(rhs <= 0, axis=(1, 2))
            seg = np.einsum("ksg,g->ks", 1.0 / np.sqrt(np.maximum(rhs, 1e-12)), _GL16_W) * self._bao_dz[None]
            dc = (C_LIGHT / 100.0) * np.cumsum(seg, axis=1)[:, self.bao.z_inv]
            fdez = np.exp(np.clip((-3.0 * (1.0 + w0 + wa))[:, None] * self._bao_lnaz[None] + (-3.0 * wa)[:, None] * self._bao_omaz[None], -80.0, 80.0))
            rhsz = ocb[:, None] * self._bao_az3[None] + OMEGA_GAMMA_H2 * self._bao_az4[None] + self._bao_rhonuz[None] + ode[:, None] * fdez
            invalid |= np.any(rhsz <= 0, axis=1)
            dh = (C_LIGHT / 100.0) / np.sqrt(np.maximum(rhsz, 1e-12))
            omh2_s = np.maximum(omh2, 1e-6)
            ob_s = np.maximum(ob, 1e-6)
            if self.rd_mode == "aubourg_cal":
                rd = 55.228 * np.exp(-72.3 * (OMEGA_NU_H2 + 0.0006) ** 2) / (omh2_s ** 0.25351 * ob_s ** 0.12807)
            else:
                rd = 147.05 * (ob_s / 0.02236) ** (-0.13) * (omh2_s / 0.1432) ** (-0.23) * (3.046 / 3.04) ** (-0.1)
            bao_th = np.empty((K, len(self.bao.z)))
            bao_th[:, self._m_dm] = dc[:, self._m_dm]
            bao_th[:, self._m_dh] = dh[:, self._m_dh]
            bao_th[:, self._m_dv] = np.cbrt(self.bao.z[None, self._m_dv] * dh[:, self._m_dv] * dc[:, self._m_dv] ** 2)
            bao_th /= rd[:, None]
            r = self.bao_val[None, :] - bao_th
            tot += np.einsum("ki,ij,kj->k", r, self.bao.invcov, r)

        if self.sn is not None:
            fdes = np.exp(np.clip(pw * self._sn_lna[None] + pwa * self._sn_oma[None], -80.0, 80.0))
            rhss = ocb[:, None, None] * self._sn_a3[None] + OMEGA_GAMMA_H2 * self._sn_a4[None] + self._sn_rhonu[None] + ode[:, None, None] * fdes
            invalid |= np.any(rhss <= 0, axis=(1, 2))
            segs = np.einsum("kmg,g->km", 1.0 / np.sqrt(np.maximum(rhss, 1e-12)), _GL8_W) * self._sn_dz[None]
            chi = np.maximum(h, 1e-6)[:, None] * np.cumsum(segs, axis=1)
            g_sn = 5.0 * np.log10(np.maximum(chi, 1e-12) / self.sn.cheb_z[None])
            if self.sn_y_red is self.sn.y_red:
                tot += self.sn._c0 - 2.0 * (g_sn @ self.sn._v) + np.einsum("ki,ij,kj->k", g_sn, self.sn._Q, g_sn)
            else:
                r = self.sn_y_red[None, :] - (g_sn @ self.sn._B.T)
                tot += np.einsum("ki,ij,kj->k", r, self.sn.invcov_marg, r)

        if self.cmb is not None:
            ob_s = np.maximum(ob, 1e-6)
            omh2_s = np.maximum(omh2, 1e-6)
            ocb_s = np.maximum(ocb, 1e-6)
            zs = z_star_recfast(ob_s, omh2_s)
            a_end = 1.0 / (1.0 + zs)
            a_rs = 0.5 * (_GL64_X[None] + 1.0) * a_end[:, None]
            w_rs = 0.5 * a_end[:, None] * _GL64_W[None]
            Rb = (3.0 * ob_s[:, None] / (4.0 * OMEGA_GAMMA_H2)) * a_rs
            cs = 1.0 / np.sqrt(3.0 * (1.0 + Rb))
            y_rs = Y_NU0 * a_rs
            rnu_rs = ONE_NU_REL_H2 * (2.0 + (1.0 + y_rs ** 1.83) ** (1.0 / 1.83))
            rs = (C_LIGHT / 100.0) * np.sum((cs / np.sqrt(OMEGA_GAMMA_H2 + rnu_rs + ocb_s[:, None] * a_rs)) * w_rs, axis=1)
            lnm = np.log1p(zs)
            u = 0.5 * (_GL64_X[None] + 1.0) * lnm[:, None]
            wu = 0.5 * lnm[:, None] * _GL64_W[None]
            zdm = np.expm1(u)
            adm = 1.0 / (1.0 + zdm)
            ydm = Y_NU0 * adm
            rnu_dm = ONE_NU_REL_H2 * (2.0 + (1.0 + ydm ** 1.83) ** (1.0 / 1.83)) / (adm ** 4)
            fded = np.exp(np.clip((-3.0 * (1.0 + w0 + wa))[:, None] * np.log(adm) + (-3.0 * wa)[:, None] * (1.0 - adm), -80.0, 80.0))
            rhsd = ocb_s[:, None] / (adm ** 3) + OMEGA_GAMMA_H2 / (adm ** 4) + rnu_dm + ode[:, None] * fded
            invalid |= np.any(rhsd <= 0, axis=1)
            dm = (C_LIGHT / 100.0) * np.sum(((1.0 + zdm) / np.sqrt(np.maximum(rhsd, 1e-12))) * wu, axis=1)
            cmb_th = np.empty((K, 3))
            if self.cmb.kind == "theta_ob_obc":
                cmb_th[:, 0] = rs / dm
                cmb_th[:, 1] = ob_s
                cmb_th[:, 2] = ocb_s
            elif self.cmb.kind == "R_la_ob":
                cmb_th[:, 0] = np.sqrt(np.maximum(om, 1e-6)) * (100.0 * np.maximum(h, 1e-6)) * dm / C_LIGHT
                cmb_th[:, 1] = np.pi * dm / rs
                cmb_th[:, 2] = ob_s
            elif self.cmb.kind == "la_R_ob":
                cmb_th[:, 0] = np.pi * dm / rs
                cmb_th[:, 1] = np.sqrt(np.maximum(om, 1e-6)) * (100.0 * np.maximum(h, 1e-6)) * dm / C_LIGHT
                cmb_th[:, 2] = ob_s
            d = cmb_th - self.cmb_mean[None, :]
            tot += np.einsum("ki,ij,kj->k", d, self.cmb.invcov, d)

        tot[invalid | ~np.isfinite(tot)] = 1e12
        return tot, bao_th, g_sn, cmb_th, invalid

    def chi2_phi_batch(self, phis: np.ndarray, w0: float, wa: float) -> np.ndarray:
        phis = np.atleast_2d(phis)
        K = phis.shape[0]
        return self.forward_batch(np.full(K, w0), np.full(K, wa), phis)[0]

    def chi2(self, om, h, obh2, w0, wa):
        return float(self.chi2_phi_batch(np.array([[om, h, obh2]]), w0, wa)[0])

    def profile_batch_lm(self, w0_arr: np.ndarray, wa_arr: np.ndarray, phi_init: np.ndarray,
                         max_iter=15, chunk_size=1200):
        K = len(w0_arr)
        chi2_out = np.empty(K, dtype=np.float64)
        phi_out = np.empty((K, 3), dtype=np.float64)
        eps = np.array([2e-4, 2e-4, 5e-6])
        for start in range(0, K, chunk_size):
            end = min(start + chunk_size, K)
            w0 = w0_arr[start:end]
            wa = wa_arr[start:end]
            M = end - start
            phis = np.tile(phi_init, (M, 1)).astype(np.float64) if phi_init.ndim == 1 else phi_init[start:end].copy()
            phis = np.clip(phis, PHI_LO + 1e-4, PHI_HI - 1e-4)
            c2, b0, g0, cm0, inv0 = self.forward_batch(w0, wa, phis)
            lam = np.full(M, 1e-3)
            for it in range(max_iter):
                grad = np.zeros((M, 3))
                GN = np.zeros((M, 3, 3))
                Jb = [None, None, None]
                Jg = [None, None, None]
                Jc = [None, None, None]
                for j in range(3):
                    pp = phis.copy()
                    pp[:, j] += eps[j]
                    _, bj, gj, cmj, _ = self.forward_batch(w0, wa, pp)
                    if self.bao is not None: Jb[j] = (bj - b0) / eps[j]
                    if self.sn is not None: Jg[j] = (gj - g0) / eps[j]
                    if self.cmb is not None: Jc[j] = (cmj - cm0) / eps[j]
                if self.bao is not None:
                    Jba = np.stack(Jb, axis=2)
                    rb = b0 - self.bao_val[None, :]
                    grad += 2.0 * np.einsum("mia,ij,mj->ma", Jba, self.bao.invcov, rb)
                    GN += 2.0 * np.einsum("mia,ij,mjb->mab", Jba, self.bao.invcov, Jba)
                if self.sn is not None:
                    Jga = np.stack(Jg, axis=2)
                    if self.sn_y_red is self.sn.y_red:
                        rg = g0 @ self.sn._Q - self.sn._v[None, :]
                        grad += 2.0 * np.einsum("mia,mi->ma", Jga, rg)
                        GN += 2.0 * np.einsum("mia,ij,mjb->mab", Jga, self.sn._Q, Jga)
                    else:
                        rs = (g0 @ self.sn._B.T) - self.sn_y_red[None, :]
                        Js = np.einsum("ni,mia->mna", self.sn._B, Jga)
                        grad += 2.0 * np.einsum("mna,nj,mj->ma", Js, self.sn.invcov_marg, rs)
                        GN += 2.0 * np.einsum("mna,nj,mjb->mab", Js, self.sn.invcov_marg, Js)
                if self.cmb is not None:
                    Jca = np.stack(Jc, axis=2)
                    rc = cm0 - self.cmb_mean[None, :]
                    grad += 2.0 * np.einsum("mia,ij,mj->ma", Jca, self.cmb.invcov, rc)
                    GN += 2.0 * np.einsum("mia,ij,mjb->mab", Jca, self.cmb.invcov, Jca)
                diag = np.diagonal(GN, axis1=1, axis2=2)
                d_scale = np.maximum(diag, 1e-4)
                H_lm = GN.copy()
                H_lm[:, 0, 0] += lam * d_scale[:, 0] + 1e-4
                H_lm[:, 1, 1] += lam * d_scale[:, 1] + 1e-4
                H_lm[:, 2, 2] += lam * d_scale[:, 2] + 1e-2
                try:
                    step = -np.linalg.solve(H_lm, grad[:, :, None])[:, :, 0]
                except np.linalg.LinAlgError:
                    step = np.zeros_like(phis)
                max_s = np.array([0.05, 0.05, 0.0015])
                step = np.clip(step, -max_s[None, :], max_s[None, :])
                p_new = np.clip(phis + step, PHI_LO + 1e-5, PHI_HI - 1e-5)
                c2_new, b_new, g_new, cm_new, inv_new = self.forward_batch(w0, wa, p_new)
                acc = (~inv_new) & (c2_new < c2)
                delta = c2 - c2_new
                phis[acc] = p_new[acc]
                c2[acc] = c2_new[acc]
                if self.bao is not None: b0[acc] = b_new[acc]
                if self.sn is not None: g0[acc] = g_new[acc]
                if self.cmb is not None: cm0[acc] = cm_new[acc]
                lam[acc] = np.maximum(lam[acc] * 0.25, 1e-8)
                lam[~acc] = np.minimum(lam[~acc] * 8.0, 1e8)
                if np.all(lam > 1e6) or (it >= 3 and np.max(np.where(acc, delta, 0.0)) < 1e-6):
                    break
            chi2_out[start:end] = c2
            phi_out[start:end] = phis
        return chi2_out, phi_out

    def profile_phi(self, w0, wa, x0=None, tight=False):
        if x0 is None:
            x0 = np.array([0.31, 0.675, 0.02235])
        bounds = [(PHI_LO[i], PHI_HI[i]) for i in range(3)]
        scale = np.array([0.01, 0.01, 0.0002])
        ub = [((lo - x0[i]) / scale[i], (hi - x0[i]) / scale[i]) for i, (lo, hi) in enumerate(bounds)]
        eps = 1e-4

        def fg(u):
            p0 = x0 + u * scale
            pts = np.tile(p0, (4, 1))
            for i in range(3):
                pts[i + 1, i] += eps * scale[i]
            vals = self.chi2_phi_batch(pts, w0, wa)
            return float(vals[0]), (vals[1:] - vals[0]) / eps

        res = minimize(fg, np.zeros(3), jac=True, method="L-BFGS-B", bounds=ub,
                       options={"ftol": 1e-11 if tight else 1e-9, "gtol": 1e-7, "maxiter": 60})
        return float(res.fun), x0 + res.x * scale

    def hessian_phi_batch(self, phis: np.ndarray, w0_arr: np.ndarray, wa_arr: np.ndarray):
        P = len(w0_arr)
        eps = np.array([4e-4, 4e-4, 1.5e-5])
        f0 = 0.5 * self.forward_batch(w0_arr, wa_arr, phis)[0]
        H = np.zeros((P, 3, 3))
        for i in range(3):
            pp = phis.copy(); pp[:, i] += eps[i]
            pm = phis.copy(); pm[:, i] -= eps[i]
            fp = 0.5 * self.forward_batch(w0_arr, wa_arr, pp)[0]
            fm = 0.5 * self.forward_batch(w0_arr, wa_arr, pm)[0]
            H[:, i, i] = (fp - 2.0 * f0 + fm) / (eps[i] ** 2)
        for i, j in [(0, 1), (0, 2), (1, 2)]:
            p1 = phis.copy(); p1[:, i] += eps[i]; p1[:, j] += eps[j]
            p2 = phis.copy(); p2[:, i] += eps[i]; p2[:, j] -= eps[j]
            p3 = phis.copy(); p3[:, i] -= eps[i]; p3[:, j] += eps[j]
            p4 = phis.copy(); p4[:, i] -= eps[i]; p4[:, j] -= eps[j]
            f1 = 0.5 * self.forward_batch(w0_arr, wa_arr, p1)[0]
            f2 = 0.5 * self.forward_batch(w0_arr, wa_arr, p2)[0]
            f3 = 0.5 * self.forward_batch(w0_arr, wa_arr, p3)[0]
            f4 = 0.5 * self.forward_batch(w0_arr, wa_arr, p4)[0]
            H[:, i, j] = H[:, j, i] = (f1 - f2 - f3 + f4) / (4.0 * eps[i] * eps[j])
        return H

    def log_marg_phi_gh_batch(self, w0_arr: np.ndarray, wa_arr: np.ndarray,
                              phis: np.ndarray, chi2s: np.ndarray,
                              gh_order=5, prior_mode="broad"):
        P = len(w0_arr)
        H = self.hessian_phi_batch(phis, w0_arr, wa_arr)
        eigvals, eigvecs = np.linalg.eigh(H)
        valid_H = np.all(eigvals > 0, axis=1)
        log_int = np.full(P, -np.inf)
        ldh = np.full(P, np.nan)
        if not np.any(valid_H):
            return log_int, ldh
        ev_s = np.where(valid_H[:, None], np.maximum(eigvals, 1e-12), 1.0)
        log_det_S = -np.sum(np.log(ev_s), axis=1)
        ldh[valid_H] = 0.5 * log_det_S[valid_H]
        if gh_order == 1:
            if prior_mode == "broad":
                inb = np.array([in_nuis_box(p) for p in phis])
                log_pi = np.where(inb, -np.log(VOL_BROAD), -np.inf)
            else:
                z = (phis - NUIS_GAUSS_PRE["mean"][None, :]) / NUIS_GAUSS_PRE["std"][None, :]
                log_pi = -0.5 * np.sum(z ** 2, axis=1) - float(np.sum(np.log(np.sqrt(2 * np.pi) * NUIS_GAUSS_PRE["std"])))
            log_int[valid_H] = (-0.5 * chi2s + 1.5 * np.log(2.0 * np.pi) + 0.5 * log_det_S + log_pi)[valid_H]
            return log_int, ldh

        x1, w1 = np.polynomial.hermite.hermgauss(gh_order)
        X0, X1, X2 = np.meshgrid(x1, x1, x1, indexing="ij")
        W0, W1, W2 = np.meshgrid(w1, w1, w1, indexing="ij")
        X = np.stack([X0.ravel(), X1.ravel(), X2.ravel()], axis=1)
        logW = np.log(W0.ravel()) + np.log(W1.ravel()) + np.log(W2.ravel()) + np.sum(X ** 2, axis=1)
        Q = len(X)
        L_cov = eigvecs * (1.0 / np.sqrt(ev_s))[:, None, :]
        idxs = np.where(valid_H)[0]
        bsize = max(1, 2500 // Q)
        for s in range(0, len(idxs), bsize):
            sub = idxs[s:s + bsize]
            B = len(sub)
            offs = np.einsum("pab,qb->pqa", L_cov[sub], np.sqrt(2.0) * X)
            p_all = (phis[sub, None, :] + offs).reshape(B * Q, 3)
            w0_rep = np.repeat(w0_arr[sub], Q)
            wa_rep = np.repeat(wa_arr[sub], Q)
            c2_all = self.forward_batch(w0_rep, wa_rep, p_all)[0].reshape(B, Q)
            inb = np.all((p_all > PHI_LO[None, :]) & (p_all < PHI_HI[None, :]), axis=1).reshape(B, Q)
            ok = inb & (c2_all < 1e10)
            if prior_mode == "broad":
                log_pi = np.full((B, Q), -np.log(VOL_BROAD))
            else:
                z = (p_all - NUIS_GAUSS_PRE["mean"][None, :]) / NUIS_GAUSS_PRE["std"][None, :]
                log_pi = (-0.5 * np.sum(z ** 2, axis=1) - float(np.sum(np.log(np.sqrt(2 * np.pi) * NUIS_GAUSS_PRE["std"])))).reshape(B, Q)
            lt = np.where(ok, -0.5 * (c2_all - chi2s[sub, None]) + log_pi + logW[None, :], -np.inf)
            log_jac = 1.5 * np.log(2.0) + 0.5 * log_det_S[sub]
            log_int[sub] = -0.5 * chi2s[sub] + log_jac + logsumexp(lt, axis=1)
        return log_int, ldh

    def profile_all_5d(self, x0=None):
        if x0 is None:
            x0 = np.array([0.315, 0.67, 0.02235, -0.78, -0.80])
        scale = np.array([0.01, 0.01, 0.0002, 0.05, 0.15])
        bounds = [(PHI_LO[0], PHI_HI[0]), (PHI_LO[1], PHI_HI[1]), (PHI_LO[2], PHI_HI[2]), (-2.5, 0.5), (-3.5, 2.5)]
        ub = [((lo - x0[i]) / scale[i], (hi - x0[i]) / scale[i]) for i, (lo, hi) in enumerate(bounds)]
        def f(u):
            return self.chi2(*(x0 + u * scale))
        res = minimize(f, np.zeros(5), method="L-BFGS-B", bounds=ub,
                       options={"ftol": 1e-10, "gtol": 1e-7, "eps": 1e-4})
        return float(res.fun), x0 + res.x * scale


def eval_grid(jl: JointLikelihood, thetas: np.ndarray,
              do_gh=True, gh_order=5, do_pre_prior=False, verify_lm=False):
    chi2_0, phi_0 = jl.profile_phi(-1.0, 0.0, tight=True)
    if jl.cmb is None and jl.sn is None:
        c0b, p0b = jl.profile_phi(-1.0, 0.0, x0=np.array([0.297, 0.68, 0.02235]), tight=True)
        if c0b < chi2_0:
            chi2_0, phi_0 = c0b, p0b

    w0_arr, wa_arr = thetas[:, 0], thetas[:, 1]
    J = len(thetas)
    chi2_arr, phis = jl.profile_batch_lm(w0_arr, wa_arr, phi_0, max_iter=18)

    bad = ~np.isfinite(chi2_arr) | (chi2_arr > 1e10)
    if np.any(bad):
        for idx in np.where(bad)[0]:
            c2, ph = jl.profile_phi(w0_arr[idx], wa_arr[idx], x0=phi_0)
            chi2_arr[idx], phis[idx] = c2, ph

    if verify_lm:
        best_idx = int(np.argmin(chi2_arr))
        c_ref, _ = jl.profile_phi(w0_arr[best_idx], wa_arr[best_idx], x0=phis[best_idx], tight=True)
        diff = abs(chi2_arr[best_idx] - c_ref)
        if diff > 5e-3:
            top = np.argsort(chi2_arr)[:200]
            for idx in top:
                c2, ph = jl.profile_phi(w0_arr[idx], wa_arr[idx], x0=phis[idx], tight=True)
                if c2 < chi2_arr[idx]:
                    chi2_arr[idx], phis[idx] = c2, ph

    log_plr = -0.5 * (chi2_arr - chi2_0)
    log_R_mix_PLR = float(logsumexp(log_plr) - np.log(J))

    res = {
        "chi2_0": chi2_0,
        "phi_0": phi_0.tolist(),
        "chi2_min_grid": float(np.min(chi2_arr)),
        "dchi2_grid": float(chi2_0 - np.min(chi2_arr)),
        "log_R_mix_PLR": log_R_mix_PLR,
        "R_mix_PLR": float(np.exp(min(log_R_mix_PLR, 700.0))),
    }

    if do_gh:
        lm0_b, ldh0 = jl.log_marg_phi_gh_batch(np.array([-1.0]), np.array([0.0]),
                                               phi_0[None, :], np.array([chi2_0]),
                                               gh_order=gh_order, prior_mode="broad")
        log_m0_broad, ldh0 = float(lm0_b[0]), float(ldh0[0])
        log_m0_pre = None
        if do_pre_prior:
            lm0_p, _ = jl.log_marg_phi_gh_batch(np.array([-1.0]), np.array([0.0]),
                                                phi_0[None, :], np.array([chi2_0]),
                                                gh_order=gh_order, prior_mode="pre")
            log_m0_pre = float(lm0_p[0])

        log_m_broad, log_det_half = jl.log_marg_phi_gh_batch(w0_arr, wa_arr, phis, chi2_arr,
                                                             gh_order=1, prior_mode="broad")
        log_m_pre = None
        if do_pre_prior:
            log_m_pre, _ = jl.log_marg_phi_gh_batch(w0_arr, wa_arr, phis, chi2_arr,
                                                    gh_order=1, prior_mode="pre")
        m_max = np.max(log_plr)
        act = np.where(log_plr >= (m_max - 16.0))[0]
        if len(act) > 0:
            lm_a, ldh_a = jl.log_marg_phi_gh_batch(w0_arr[act], wa_arr[act], phis[act], chi2_arr[act],
                                                   gh_order=gh_order, prior_mode="broad")
            log_m_broad[act] = lm_a
            log_det_half[act] = ldh_a
            if do_pre_prior:
                lm_ap, _ = jl.log_marg_phi_gh_batch(w0_arr[act], wa_arr[act], phis[act], chi2_arr[act],
                                                    gh_order=gh_order, prior_mode="pre")
                log_m_pre[act] = lm_ap

        # Certified global null lower bound over all of closed Phi for proved E_prof_broad / E_prof_pre
        cert_g = get_null_certifier(jl)
        y_g = cert_g.whiten_obs(jl)
        c0_cert_w = float(cert_g.certify_batch(y_g[None, :], tol=2e-3)[0][0])
        c_perp = 0.0
        if jl.sn is not None:
            if jl.sn_y_red is jl.sn.y_red:
                c_perp = float(jl.sn._c0 - jl.sn._v @ (cert_g.Q_pinv @ jl.sn._v))
            else:
                v_cur = jl.sn._B.T @ (jl.sn.invcov_marg @ jl.sn_y_red)
                c0_cur = float(jl.sn_y_red @ (jl.sn.invcov_marg @ jl.sn_y_red))
                c_perp = float(c0_cur - v_cur @ (cert_g.Q_pinv @ v_cur))
        chi2_0_cert = min(chi2_0, c0_cert_w + c_perp)

        log_num_broad = float(logsumexp(log_m_broad) - np.log(J))
        log_BF_broad = log_num_broad - log_m0_broad
        log_E_prof_broad = log_num_broad - (-0.5 * chi2_0_cert)
        res.update({
            "n_gh_active": int(len(act)),
            "chi2_0_cert": chi2_0_cert,
            "BF_broad": float(np.exp(min(log_BF_broad, 700.0))),
            "E_prof_broad": float(np.exp(min(log_E_prof_broad, 700.0))),
            "occam_phi_null_broad": float(np.exp(log_m0_broad - (-0.5 * chi2_0))),
        })
        if do_pre_prior:
            log_num_pre = float(logsumexp(log_m_pre) - np.log(J))
            res.update({
                "BF_pre": float(np.exp(min(log_num_pre - log_m0_pre, 700.0))),
                "E_prof_pre": float(np.exp(min(log_num_pre - (-0.5 * chi2_0_cert), 700.0))),
                "occam_phi_null_pre": float(np.exp(log_m0_pre - (-0.5 * chi2_0))),
            })
    return res


def eval_ui_cross_probe(bao: BAODataset, sn: SNDataset, cmb: CMBDataset):
    jl_cs = JointLikelihood(None, sn, cmb)
    _, p_cs = jl_cs.profile_all_5d()
    jl_b = JointLikelihood(bao, None, None)
    cert_b = get_null_certifier(jl_b)
    y_b = cert_b.whiten_obs(jl_b)
    c2_b_null = float(cert_b.certify_batch(y_b[None, :], tol=1e-3)[0][0])
    m_b_alt, inv_b = _eval_whitened_model_batch(jl_b, p_cs[None, :], cert_b.Lb_inv, None, None)
    c2_b_alt = np.inf if inv_b[0] else float(np.sum((m_b_alt[0] - y_b) ** 2))
    E_cs_to_b = float(np.exp(-0.5 * (c2_b_alt - c2_b_null)))

    jl_bc = JointLikelihood(bao, None, cmb)
    _, p_bc = jl_bc.profile_all_5d(x0=np.array([0.34, 0.65, 0.0223, -0.5, -1.5]))
    jl_s = JointLikelihood(None, sn, None)
    cert_s = get_null_certifier(jl_s)
    y_s = cert_s.whiten_obs(jl_s)
    # Certified global lower bound over BOTH Omega_m and h in closed Phi (accounts for residual h dependence!)
    c2_s_null = float(cert_s.certify_batch(y_s[None, :], tol=1e-3)[0][0])
    m_s_alt, inv_s = _eval_whitened_model_batch(jl_s, p_bc[None, :], None, cert_s.L_Q, None)
    c2_s_alt = np.inf if inv_s[0] else float(np.sum((m_s_alt[0] - y_s) ** 2))
    E_bc_to_s = float(np.exp(-0.5 * (c2_s_alt - c2_s_null)))

    jl_bs = JointLikelihood(bao, sn, None)
    _, p_bs = jl_bs.profile_all_5d(x0=np.array([0.31, 0.68, 0.0223, -0.8, -0.7]))
    jl_c = JointLikelihood(None, None, cmb)
    cert_c = get_null_certifier(jl_c)
    y_c = cert_c.whiten_obs(jl_c)
    c2_c_null = float(cert_c.certify_batch(y_c[None, :], tol=1e-4)[0][0])
    m_c_alt, inv_c = _eval_whitened_model_batch(jl_c, p_bs[None, :], None, None, cert_c.Lc_inv)
    c2_c_alt = np.inf if inv_c[0] else float(np.sum((m_c_alt[0] - y_c) ** 2))
    E_bs_to_c = float(np.exp(-0.5 * (c2_c_alt - c2_c_null)))

    return {
        "E_CS_to_B": E_cs_to_b,
        "E_BC_to_S": E_bc_to_s,
        "E_BS_to_C": E_bs_to_c,
        "E_UI_avg3": (E_cs_to_b + E_bc_to_s + E_bs_to_c) / 3.0,
        "E_UI_avg2_BS": (E_cs_to_b + E_bc_to_s) / 2.0,
        "train_CS_p": p_cs.tolist(),
        "train_BC_p": p_bc.tolist(),
        "train_BS_p": p_bs.tolist(),
    }


def eval_per_probe_approx_plr(bao: BAODataset, sn: SNDataset, cmb: CMBDataset, thetas: np.ndarray):
    """Approximate independent per-probe PLR product (NOT a proved composite-null e-value
    because the BAO and SN PLR factors have non-constant nuisance Jacobians)."""
    r_b = eval_grid(JointLikelihood(bao, None, None), thetas, do_gh=False, verify_lm=True)
    r_s0 = minimize(lambda x: sn.chi2(x[0], -1.0, 0.0), [0.33], bounds=[(0.12, 0.65)], method="L-BFGS-B")
    c2_s0 = float(r_s0.fun)
    c2_s = np.empty(len(thetas))
    om_prev = float(r_s0.x[0])
    order = np.argsort(thetas[:, 0] * 100.0 + thetas[:, 1])
    for idx in order:
        w0, wa = thetas[idx]
        rs = minimize(lambda x: sn.chi2(x[0], w0, wa), [om_prev], bounds=[(0.05, 0.70)], method="L-BFGS-B")
        c2_s[idx] = float(rs.fun)
        om_prev = float(rs.x[0])
    R_sn = float(np.exp(logsumexp(-0.5 * (c2_s - c2_s0)) - np.log(len(thetas))))
    r_c = eval_grid(JointLikelihood(None, None, cmb), thetas, do_gh=False, verify_lm=True)
    return {
        "R_BAO_indep": r_b["R_mix_PLR"],
        "R_SN_indep": R_sn,
        "R_CMB_indep": r_c["R_mix_PLR"],
        "R_prod_indep": r_b["R_mix_PLR"] * R_sn * r_c["R_mix_PLR"],
    }


def _weighted_sum_with_se(items):
    """Combine (weight, val, se) assuming independent IS seeds across distinct tuples."""
    val = sum(w * v for w, v, _ in items)
    se = float(np.sqrt(sum((w * s) ** 2 for w, _, s in items)))
    return float(val), se


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bao-dir", required=True)
    ap.add_argument("--sn-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--grid-n", type=int, default=30)
    ap.add_argument("--gh-order", type=int, default=5)
    ap.add_argument("--fiss-draws", type=int, default=1200)
    args = ap.parse_args()

    t_start = time.time()
    dr1 = load_desi("DR1", args.bao_dir)
    dr2 = load_desi("DR2", args.bao_dir)
    dr2_no_lrg2 = dr2.drop_bins("LRG2")
    sns = load_all_sn(args.sn_dir)
    cmbs = load_all_cmb()

    default_box = BOX_PRIORS["Default"]
    default_grid = box_grid(default_box, n=args.grid_n)
    results = {
        "meta": {
            "primary_evalue": "E_fiss (Rao-Blackwellized Gaussian Data-Fission Split-LRT, tau=sqrt(2), Default box)",
            "tau_canonical": TAU_CANONICAL,
            "fiss_draws": args.fiss_draws,
            "grid_n": args.grid_n,
            "gh_order": args.gh_order,
            "nuis_box": NUIS_BOX_BROAD,
            "vol_broad": VOL_BROAD,
        }
    }

    sn_list = ["Pantheon", "Pantheon+", "DESY5", "DES-Dovekie", "Union3", "Union3.1"]
    cmb_list = ["Planck2015", "Planck2018_PR3", "CamSpec_PR4"]
    bao_map = {"DR1": dr1, "DR2": dr2}

    print(f"=== 1. Release-history matrix (36 tuples: PRIMARY proved E_fiss M={args.fiss_draws} + E_prof + approx R_mix_PLR & BF) ===", flush=True)
    matrix = {}
    seed_i = 2026000
    for bname, bao in bao_map.items():
        for sname in sn_list:
            sn = sns[sname]
            for cname in cmb_list:
                seed_i += 1
                cmb = cmbs[cname]
                jl = JointLikelihood(bao, sn, cmb)
                c2_0, p0 = jl.profile_phi(-1.0, 0.0, tight=True)
                c2_1, p1 = jl.profile_all_5d()
                dchi2 = c2_0 - c2_1
                sig = float(norm.isf(chi2_dist.sf(max(dchi2, 0.0), 2) / 2.0))
                do_pre = (bname == "DR2" and sname in ("Pantheon+", "DES-Dovekie", "Union3.1") and cname == "CamSpec_PR4")
                # Primary proved finite-sample composite-null e-value:
                fiss = eval_fission_evalue(
                    jl, tau=TAU_CANONICAL, n_draws=args.fiss_draws, seed=seed_i,
                    mode="focused_is", box=default_box,
                    verify_lbfgs=(bname == "DR2" and sname == "Union3.1" and cname == "CamSpec_PR4"),
                )
                # Deterministic E_prof + approximate benchmarks R_mix_PLR and BF_broad:
                ev = eval_grid(jl, default_grid, do_gh=True, gh_order=args.gh_order, do_pre_prior=do_pre, verify_lm=True)
                key = f"{bname}|{sname}|{cname}"
                rec = {
                    "dchi2_MAP": dchi2, "wilks_sigma": sig,
                    "mle_5d": p1.tolist(), "lcdm_3d": p0.tolist(),
                    "chi2_lcdm": c2_0,
                    "E_fiss": fiss["E_fiss"],
                    "E_fiss_se": fiss["E_fiss_se"],
                    "E_prof_broad": ev["E_prof_broad"],
                    "R_mix_PLR": ev["R_mix_PLR"],
                    "BF_broad": ev["BF_broad"],
                    "occam_phi_null_broad": ev["occam_phi_null_broad"],
                    "n_gh_active": ev["n_gh_active"],
                }
                if "lbfgs_check" in fiss:
                    rec["fiss_lbfgs_check"] = fiss["lbfgs_check"]
                if do_pre:
                    rec["BF_pre"] = ev["BF_pre"]
                    rec["E_prof_pre"] = ev["E_prof_pre"]
                    rec["occam_phi_null_pre"] = ev["occam_phi_null_pre"]
                matrix[key] = rec
                print(f"  {key:32s}: dchi2={dchi2:5.2f} ({sig:.2f}s) | "
                      f"E_fiss={fiss['E_fiss']:6.3f}±{fiss['E_fiss_se']:.3f} | "
                      f"E_prof={ev['E_prof_broad']:.2e} | approx R_PLR={ev['R_mix_PLR']:7.3f}", flush=True)
    results["matrix_36"] = matrix

    print("\n=== 2. BAO+CMB (no SN) & sensitivity variants ===", flush=True)
    extras = {}
    for bname, bao in bao_map.items():
        for cname in cmb_list:
            seed_i += 1
            jl = JointLikelihood(bao, None, cmbs[cname])
            c2_0, _ = jl.profile_phi(-1.0, 0.0, tight=True)
            c2_1, p1 = jl.profile_all_5d(x0=np.array([0.34, 0.65, 0.0223, -0.5, -1.5]))
            fiss = eval_fission_evalue(jl, tau=TAU_CANONICAL, n_draws=args.fiss_draws, seed=seed_i, box=default_box)
            ev = eval_grid(jl, default_grid, do_gh=True, gh_order=args.gh_order, verify_lm=True)
            key = f"{bname}|NO_SN|{cname}"
            extras[key] = {
                "dchi2_MAP": c2_0 - c2_1, "mle_5d": p1.tolist(),
                "E_fiss": fiss["E_fiss"], "E_fiss_se": fiss["E_fiss_se"],
                "E_prof_broad": ev["E_prof_broad"],
                "R_mix_PLR": ev["R_mix_PLR"], "BF_broad": ev["BF_broad"],
            }
            print(f"  {key:32s}: dchi2={c2_0-c2_1:5.2f} | E_fiss={fiss['E_fiss']:6.3f}±{fiss['E_fiss_se']:.3f} | approx R_PLR={ev['R_mix_PLR']:7.3f}", flush=True)

    for cname in ["CamSpec_PR4", "Planck2018_PR3"]:
        seed_i += 1
        jl = JointLikelihood(dr2, sns["Union3.1_v1.8"], cmbs[cname])
        c2_0, _ = jl.profile_phi(-1.0, 0.0, tight=True)
        c2_1, _ = jl.profile_all_5d()
        fiss = eval_fission_evalue(jl, tau=TAU_CANONICAL, n_draws=args.fiss_draws, seed=seed_i, box=default_box)
        ev = eval_grid(jl, default_grid, do_gh=True, gh_order=args.gh_order, verify_lm=True)
        key = f"DR2|Union3.1_v1.8|{cname}"
        extras[key] = {
            "dchi2_MAP": c2_0 - c2_1,
            "E_fiss": fiss["E_fiss"], "E_fiss_se": fiss["E_fiss_se"],
            "E_prof_broad": ev["E_prof_broad"],
            "R_mix_PLR": ev["R_mix_PLR"], "BF_broad": ev["BF_broad"],
        }
        print(f"  {key:32s}: dchi2={c2_0-c2_1:5.2f} | E_fiss={fiss['E_fiss']:6.3f}±{fiss['E_fiss_se']:.3f} | approx R_PLR={ev['R_mix_PLR']:7.3f}", flush=True)

    for sname in ["Pantheon+", "DESY5", "DES-Dovekie", "Union3", "Union3.1"]:
        seed_i += 1
        jl = JointLikelihood(dr2, sns[sname], cmbs["Planck2018_AL"])
        c2_0, _ = jl.profile_phi(-1.0, 0.0, tight=True)
        c2_1, _ = jl.profile_all_5d()
        fiss = eval_fission_evalue(jl, tau=TAU_CANONICAL, n_draws=args.fiss_draws, seed=seed_i, box=default_box)
        ev = eval_grid(jl, default_grid, do_gh=True, gh_order=args.gh_order, verify_lm=True)
        key = f"DR2|{sname}|Planck2018_AL"
        extras[key] = {
            "dchi2_MAP": c2_0 - c2_1,
            "E_fiss": fiss["E_fiss"], "E_fiss_se": fiss["E_fiss_se"],
            "E_prof_broad": ev["E_prof_broad"],
            "R_mix_PLR": ev["R_mix_PLR"], "BF_broad": ev["BF_broad"],
        }
        print(f"  {key:32s}: dchi2={c2_0-c2_1:5.2f} | E_fiss={fiss['E_fiss']:6.3f}±{fiss['E_fiss_se']:.3f} | approx R_PLR={ev['R_mix_PLR']:7.3f}", flush=True)

    brieden_sens = {}
    for sname in ["Pantheon+", "DES-Dovekie", "Union3.1", "DESY5"]:
        seed_i += 1
        jl = JointLikelihood(dr2, sns[sname], cmbs["CamSpec_PR4"], rd_mode="brieden")
        fiss = eval_fission_evalue(jl, tau=TAU_CANONICAL, n_draws=args.fiss_draws, seed=seed_i, box=default_box)
        ev = eval_grid(jl, default_grid, do_gh=False, verify_lm=True)
        brieden_sens[sname] = {
            "E_fiss": fiss["E_fiss"], "E_fiss_se": fiss["E_fiss_se"],
            "R_mix_PLR": ev["R_mix_PLR"],
        }
        print(f"  Brieden r_d DR2|{sname}|PR4: E_fiss={fiss['E_fiss']:.3f}±{fiss['E_fiss_se']:.3f} | approx R_PLR={ev['R_mix_PLR']:.3f}", flush=True)
    extras["brieden_rd_sensitivity"] = brieden_sens
    results["extras"] = extras

    print("\n=== 3. Deterministic UI, UI_mix, proved per-probe products & approx PLR product (DR2 + CamSpec_PR4) ===", flush=True)
    ui_res = {}
    ui_mix_res = {}
    proved_prod_res = {}
    approx_prod_res = {}
    for sname in ["Pantheon+", "DESY5", "DES-Dovekie", "Union3", "Union3.1"]:
        seed_i += 10
        u = eval_ui_cross_probe(dr2, sns[sname], cmbs["CamSpec_PR4"])
        ui_res[sname] = u
        um = eval_ui_mix_cross_probe(dr2, sns[sname], cmbs["CamSpec_PR4"], default_grid, JointLikelihood)
        ui_mix_res[sname] = um
        pp = eval_per_probe_proved_products(dr2, sns[sname], cmbs["CamSpec_PR4"], default_grid, JointLikelihood,
                                            tau=TAU_CANONICAL, n_draws=800, seed=seed_i)
        proved_prod_res[sname] = pp
        ap_plr = eval_per_probe_approx_plr(dr2, sns[sname], cmbs["CamSpec_PR4"], default_grid)
        approx_prod_res[sname] = ap_plr
        print(f"  {sname:12s}: UI={u['E_UI_avg3']:.3f} | UI_mix(avg2={um['E_UI_mix_avg2_BS']:.3f}, avg3={um['E_UI_mix_avg3']:.3f}) | "
              f"E_prod_fiss={pp['E_prod_fiss']:.4f} | E_prod_prof={pp['E_prod_prof']:.2e} | approx R_prod={ap_plr['R_prod_indep']:.3f}", flush=True)
    results["ui_cross_probe"] = ui_res
    results["ui_mix_cross_probe"] = ui_mix_res
    results["proved_per_probe_product"] = proved_prod_res
    results["approx_per_probe_plr_product"] = approx_prod_res

    print("\n=== 4. Prior-specification sensitivity (DR2 + CamSpec_PR4): PRIMARY E_fiss & approx R_mix_PLR ===", flush=True)
    prior_sens_fiss = {}
    prior_sens_plr = {}
    spec_grids = {
        "Narrow": box_grid(BOX_PRIORS["Narrow"], n=30),
        "Default": box_grid(BOX_PRIORS["Default"], n=30),
        "Wide": box_grid(BOX_PRIORS["Wide"], n=30),
        "Ong": box_grid(BOX_PRIORS["Ong"], n=30),
        "Thawing": thawing_grid(40, 25),
        "Freezing": freezing_grid(80),
    }
    fiss_domains = {
        "Narrow":   {"box": BOX_PRIORS["Narrow"], "domain": None},
        "Default":  {"box": BOX_PRIORS["Default"], "domain": None},
        "Wide":     {"box": BOX_PRIORS["Wide"], "domain": None},
        "Ong":      {"box": BOX_PRIORS["Ong"], "domain": None},
        "Thawing":  {"box": None, "domain": "Thawing"},
        "Freezing": {"box": (-0.95, -0.75, 0.0, 0.3), "domain": None},
        "Unconstrained": {"box": None, "domain": None},
    }
    for sname in ["Pantheon+", "DESY5", "DES-Dovekie", "Union3", "Union3.1"]:
        jl = JointLikelihood(dr2, sns[sname], cmbs["CamSpec_PR4"])
        prior_sens_fiss[sname] = {}
        prior_sens_plr[sname] = {}
        row_f = []
        for pname, kw in fiss_domains.items():
            seed_i += 1
            if pname == "Default":
                m_key = f"DR2|{sname}|CamSpec_PR4"
                prior_sens_fiss[sname][pname] = {"E_fiss": matrix[m_key]["E_fiss"], "E_fiss_se": matrix[m_key]["E_fiss_se"]}
            else:
                f = eval_fission_evalue(jl, tau=TAU_CANONICAL, n_draws=args.fiss_draws, seed=seed_i, **kw)
                prior_sens_fiss[sname][pname] = {"E_fiss": f["E_fiss"], "E_fiss_se": f["E_fiss_se"]}
            row_f.append(f"{pname}={prior_sens_fiss[sname][pname]['E_fiss']:.3f}")
        for pname, pgrid in spec_grids.items():
            ev = eval_grid(jl, pgrid, do_gh=False, verify_lm=True)
            prior_sens_plr[sname][pname] = ev["R_mix_PLR"]
        print(f"  {sname:12s} E_fiss: " + "  ".join(row_f), flush=True)
    results["prior_sensitivity_E_fiss"] = prior_sens_fiss
    results["prior_sensitivity_R_mix_PLR"] = prior_sens_plr

    print("\n=== 5. LRG2-removed sensitivity (DR2 no LRG2 + CamSpec_PR4, Default box) ===", flush=True)
    lrg2_sens = {}
    for sname in ["Pantheon+", "DESY5", "DES-Dovekie", "Union3", "Union3.1"]:
        seed_i += 1
        jl = JointLikelihood(dr2_no_lrg2, sns[sname], cmbs["CamSpec_PR4"])
        c2_0, _ = jl.profile_phi(-1.0, 0.0, tight=True)
        c2_1, _ = jl.profile_all_5d()
        fiss = eval_fission_evalue(jl, tau=TAU_CANONICAL, n_draws=args.fiss_draws, seed=seed_i, box=default_box)
        ev = eval_grid(jl, default_grid, do_gh=True, gh_order=args.gh_order, verify_lm=True)
        lrg2_sens[sname] = {
            "dchi2_MAP": c2_0 - c2_1,
            "E_fiss": fiss["E_fiss"], "E_fiss_se": fiss["E_fiss_se"],
            "E_prof_broad": ev["E_prof_broad"],
            "R_mix_PLR": ev["R_mix_PLR"], "BF_broad": ev["BF_broad"],
        }
        print(f"  {sname:12s}: dchi2={c2_0-c2_1:5.2f} | E_fiss={fiss['E_fiss']:6.3f}±{fiss['E_fiss_se']:.3f} | approx R_PLR={ev['R_mix_PLR']:7.3f}", flush=True)
    results["lrg2_removed"] = lrg2_sens

    print("\n=== 6. Sequential release-history averages (PRIMARY E_fiss & approx R_mix_PLR) ===", flush=True)
    lineages = {
        "Pantheon_lineage": ("Pantheon", "Pantheon+"),
        "DES_lineage": ("DESY5", "DES-Dovekie"),
        "Union_lineage": ("Union3", "Union3.1"),
    }
    seq_summary = {}
    for lname, (sn1, sn2) in lineages.items():
        # Primary E_fiss weighted combinations (with propagated IS standard errors)
        cart_keys = [f"{b}|{s}|{c}" for b in ("DR1", "DR2") for s in (sn1, sn2) for c in cmb_list]
        ef_cart_eq, ef_cart_eq_se = _weighted_sum_with_se([(1.0 / len(cart_keys), matrix[k]["E_fiss"], matrix[k]["E_fiss_se"]) for k in cart_keys])
        bs_keys = [f"{b}|{s}|CamSpec_PR4" for b in ("DR1", "DR2") for s in (sn1, sn2)]
        ef_bs_eq, ef_bs_eq_se = _weighted_sum_with_se([(1.0 / len(bs_keys), matrix[k]["E_fiss"], matrix[k]["E_fiss_se"]) for k in bs_keys])

        w_b = {"DR1": 1.0 / 9.0, "DR2": 3.0 / 9.0}
        w_s = {sn1: 1.0 / 3.0, sn2: 1.0 / 3.0}
        w_c = {"Planck2015": 1.0 / 6.0, "Planck2018_PR3": 2.0 / 6.0, "CamSpec_PR4": 2.0 / 6.0}
        ef_fut_cart, ef_fut_cart_se = _weighted_sum_with_se([
            (w_b[b] * w_s[s] * w_c[c], matrix[f"{b}|{s}|{c}"]["E_fiss"], matrix[f"{b}|{s}|{c}"]["E_fiss_se"])
            for b in w_b for s in w_s for c in w_c
        ])
        ef_chrono2, ef_chrono2_se = _weighted_sum_with_se([
            (0.5, matrix[f"DR1|{sn1}|CamSpec_PR4"]["E_fiss"], matrix[f"DR1|{sn1}|CamSpec_PR4"]["E_fiss_se"]),
            (0.5, matrix[f"DR2|{sn2}|CamSpec_PR4"]["E_fiss"], matrix[f"DR2|{sn2}|CamSpec_PR4"]["E_fiss_se"]),
        ])
        ef_chrono_fut, ef_chrono_fut_se = _weighted_sum_with_se([
            (1.0 / 9.0, matrix[f"DR1|{sn1}|CamSpec_PR4"]["E_fiss"], matrix[f"DR1|{sn1}|CamSpec_PR4"]["E_fiss_se"]),
            (3.0 / 9.0, matrix[f"DR2|{sn2}|CamSpec_PR4"]["E_fiss"], matrix[f"DR2|{sn2}|CamSpec_PR4"]["E_fiss_se"]),
        ])

        # Approximate R_mix_PLR combinations (benchmark only)
        r_cart_eq = float(np.mean([matrix[k]["R_mix_PLR"] for k in cart_keys]))
        bf_cart_eq = float(np.mean([matrix[k]["BF_broad"] for k in cart_keys]))
        r_bs_eq = float(np.mean([matrix[k]["R_mix_PLR"] for k in bs_keys]))
        r_fut_cart = sum(w_b[b] * w_s[s] * w_c[c] * matrix[f"{b}|{s}|{c}"]["R_mix_PLR"] for b in w_b for s in w_s for c in w_c)
        r_chrono2 = 0.5 * (matrix[f"DR1|{sn1}|CamSpec_PR4"]["R_mix_PLR"] + matrix[f"DR2|{sn2}|CamSpec_PR4"]["R_mix_PLR"])
        r_chrono_fut = (1.0 / 9.0) * matrix[f"DR1|{sn1}|CamSpec_PR4"]["R_mix_PLR"] + (3.0 / 9.0) * matrix[f"DR2|{sn2}|CamSpec_PR4"]["R_mix_PLR"]

        latest_key = f"DR2|{sn2}|CamSpec_PR4"
        best_fiss_key = max(cart_keys, key=lambda k: matrix[k]["E_fiss"])
        best_plr_key = max(cart_keys, key=lambda k: matrix[k]["R_mix_PLR"])

        w_scan_fiss = {}
        w_scan_plr = {}
        for w2 in [0.0, 0.25, 1.0 / 3.0, 0.5, 2.0 / 3.0, 0.75, 0.9, 1.0]:
            w_scan_fiss[f"{w2:.3f}"] = float((1.0 - w2) * matrix[f"DR1|{sn2}|CamSpec_PR4"]["E_fiss"] + w2 * matrix[f"DR2|{sn2}|CamSpec_PR4"]["E_fiss"])
            w_scan_plr[f"{w2:.3f}"] = float((1.0 - w2) * matrix[f"DR1|{sn2}|CamSpec_PR4"]["R_mix_PLR"] + w2 * matrix[f"DR2|{sn2}|CamSpec_PR4"]["R_mix_PLR"])
        sn_scan_fiss = {}
        sn_scan_plr = {}
        for ws2 in [0.0, 0.10, 0.25, 0.5, 0.75, 1.0]:
            sn_scan_fiss[f"{ws2:.2f}"] = float((1.0 - ws2) * matrix[f"DR2|{sn1}|CamSpec_PR4"]["E_fiss"] + ws2 * matrix[f"DR2|{sn2}|CamSpec_PR4"]["E_fiss"])
            sn_scan_plr[f"{ws2:.2f}"] = float((1.0 - ws2) * matrix[f"DR2|{sn1}|CamSpec_PR4"]["R_mix_PLR"] + ws2 * matrix[f"DR2|{sn2}|CamSpec_PR4"]["R_mix_PLR"])
        e_sn1_dr2 = matrix[f"DR2|{sn1}|CamSpec_PR4"]["E_fiss"]
        e_sn2_dr2 = matrix[f"DR2|{sn2}|CamSpec_PR4"]["E_fiss"]
        w_sn2_crit_20 = float((e_sn1_dr2 - 20.0) / (e_sn1_dr2 - e_sn2_dr2)) if e_sn1_dr2 >= 20.0 > e_sn2_dr2 else 0.0

        seq_summary[lname] = {
            "latest_key": latest_key,
            "latest_E_fiss": matrix[latest_key]["E_fiss"],
            "latest_E_fiss_se": matrix[latest_key]["E_fiss_se"],
            "latest_E_prof": matrix[latest_key]["E_prof_broad"],
            "latest_R_PLR": matrix[latest_key]["R_mix_PLR"],
            "latest_BF": matrix[latest_key]["BF_broad"],
            "oracle_best_E_fiss_key": best_fiss_key,
            "oracle_best_E_fiss": matrix[best_fiss_key]["E_fiss"],
            "cart_equal_E_fiss": ef_cart_eq, "cart_equal_E_fiss_se": ef_cart_eq_se,
            "bs_equal_PR4_E_fiss": ef_bs_eq, "bs_equal_PR4_E_fiss_se": ef_bs_eq_se,
            "cart_future_reserved_E_fiss": ef_fut_cart, "cart_future_reserved_E_fiss_se": ef_fut_cart_se,
            "chrono2_PR4_E_fiss": ef_chrono2, "chrono2_PR4_E_fiss_se": ef_chrono2_se,
            "chrono_future_1_3_5_E_fiss": ef_chrono_fut, "chrono_future_1_3_5_E_fiss_se": ef_chrono_fut_se,
            "E_fiss_DR3_needed_for_20": float((20.0 - ef_chrono_fut) / (5.0 / 9.0)),
            "w_DR2_scan_E_fiss": w_scan_fiss,
            "w_SN2_scan_E_fiss": sn_scan_fiss,
            "w_SN2_crit_below_20_DR2_PR4": w_sn2_crit_20,
            # Approximate R_mix_PLR benchmarks
            "oracle_best_R_PLR_key": best_plr_key,
            "oracle_best_R_PLR": matrix[best_plr_key]["R_mix_PLR"],
            "cart_equal_R_PLR": r_cart_eq,
            "cart_equal_BF": bf_cart_eq,
            "bs_equal_PR4_R_PLR": r_bs_eq,
            "cart_future_reserved_R_PLR": float(r_fut_cart),
            "chrono2_PR4_R_PLR": float(r_chrono2),
            "chrono_future_1_3_5_R_PLR": float(r_chrono_fut),
            "R_PLR_DR3_needed_for_20": float((20.0 - r_chrono_fut) / (5.0 / 9.0)),
            "w_DR2_scan_R_PLR": w_scan_plr,
            "w_SN2_scan_R_PLR": sn_scan_plr,
        }
        print(f"  {lname:17s} [E_fiss]: latest={matrix[latest_key]['E_fiss']:6.3f} | cart_eq={ef_cart_eq:6.3f}±{ef_cart_eq_se:.3f} | "
              f"cart_fut={ef_fut_cart:6.3f} | chrono_fut={ef_chrono_fut:6.3f} | need_DR3={seq_summary[lname]['E_fiss_DR3_needed_for_20']:.1f}", flush=True)
    results["sequential_summary"] = seq_summary

    print("\n=== 7. Convergence checks (DR2 + SN + CamSpec_PR4) ===", flush=True)
    conv_fiss = {}
    for sname in ["Pantheon+", "DES-Dovekie", "Union3.1", "DESY5"]:
        jl = JointLikelihood(dr2, sns[sname], cmbs["CamSpec_PR4"])
        conv_fiss[sname] = {}
        for m_d in [200, 600, 1200, 2400]:
            seed_i += 1
            f = eval_fission_evalue(jl, tau=TAU_CANONICAL, n_draws=m_d, seed=seed_i, mode="focused_is", box=default_box)
            conv_fiss[sname][f"is_{m_d}"] = {"E_fiss": f["E_fiss"], "se": f["E_fiss_se"]}
        seed_i += 1
        fd = eval_fission_evalue(jl, tau=TAU_CANONICAL, n_draws=3000, seed=seed_i, mode="direct_mc", box=default_box)
        conv_fiss[sname]["direct_mc_3000"] = {"E_fiss": fd["E_fiss"], "se": fd["E_fiss_se"]}
        print(f"  Fiss {sname:12s}: IS200={conv_fiss[sname]['is_200']['E_fiss']:.3f} IS600={conv_fiss[sname]['is_600']['E_fiss']:.3f} "
              f"IS1200={conv_fiss[sname]['is_1200']['E_fiss']:.3f} IS2400={conv_fiss[sname]['is_2400']['E_fiss']:.3f}±{conv_fiss[sname]['is_2400']['se']:.3f} | "
              f"MC3000={fd['E_fiss']:.3f}±{fd['E_fiss_se']:.3f}", flush=True)

    conv_grid = {}
    for sname in ["Pantheon+", "DESY5", "DES-Dovekie", "Union3.1"]:
        jl = JointLikelihood(dr2, sns[sname], cmbs["CamSpec_PR4"])
        conv_grid[sname] = {}
        for gn in [15, 30, 60, 120]:
            ev = eval_grid(jl, box_grid(default_box, n=gn), do_gh=False, verify_lm=(gn <= 60))
            conv_grid[sname][str(gn)] = ev["R_mix_PLR"]
        print(f"  Grid {sname:12s} (R_PLR): " + "  ".join(f"n={gn}:{conv_grid[sname][str(gn)]:.4f}" for gn in [15, 30, 60, 120]), flush=True)

    conv_gh = {}
    for sname in ["DES-Dovekie", "Union3.1", "DESY5"]:
        jl = JointLikelihood(dr2, sns[sname], cmbs["CamSpec_PR4"])
        conv_gh[sname] = {}
        for go in [1, 3, 5, 7]:
            ev = eval_grid(jl, default_grid, do_gh=True, gh_order=go, verify_lm=True)
            conv_gh[sname][str(go)] = {"BF_broad": ev["BF_broad"], "E_prof_broad": ev["E_prof_broad"]}
        print(f"  GH   {sname:12s}: " + "  ".join(f"q={go}:BF={conv_gh[sname][str(go)]['BF_broad']:.5f}" for go in [1, 3, 5, 7]), flush=True)

    results["convergence"] = {"fiss_draws": conv_fiss, "grid_n": conv_grid, "gh_order": conv_gh}

    results["runtime_sec"] = round(time.time() - t_start, 2)
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).write_text(json.dumps(results, indent=2))
    print(f"\nDone in {results['runtime_sec']:.1f}s -> {args.out}", flush=True)


if __name__ == "__main__":
    main()

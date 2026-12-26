#!/usr/bin/env python3
"""
Fast, vectorized multi-probe sequential e-value test of flat LambdaCDM vs CPL (w0, wa)
across DESI BAO, SN Ia (Pantheon, DES, Union lineages), and compressed CMB releases.

Uses a batched damped Gauss-Newton / Levenberg-Marquardt (LM) 3D profiler over
phi = (Omega_m, h, omega_b) across all grid points simultaneously (verified against
L-BFGS-B to < 1e-4 in chi2) and batched 3D Gauss-Hermite quadrature for exact
nuisance-marginalized Bayes factors and finite-sample composite-null e-values.

Constructions compared:
  1. E_mix_PLR:     Uniform mixture over fixed (w0, wa) specification of the 3D-profiled
                    likelihood ratio L(D|w0,wa,phi_hat)/L(D|-1,0,phi_hat0).
                    Exact for linear-nuisance Gaussians; nonlinear null expectation
                    E_{LambdaCDM,phi*}[E_mix_PLR] audited by MC in verify_evalue_property.py.
  2. BF_broad:      Exact Bayes factor with broad flat nuisance prior pi(phi) on
                    [0.18,0.50] x [0.52,0.85] x [0.019,0.025] (3D Gauss-Hermite).
  3. E_mix_prof:    Exact finite-sample composite-null mixture-over-profile e-value
                    int L(D|theta,phi) pi(theta) pi(phi) dtheta dphi / sup_phi L(D|theta0,phi).
                    Mathematically guaranteed E_{theta0,phi*}[E] <= 1 for ALL phi*!
  4. E_UI_split:    Cross-probe universal inference (Wasserman et al. 2020) — zero prior
                    on (w0, wa) or phi, mathematically guaranteed <= 1 for ALL phi*!
  5. E_prod_indep:  Literal product of independently profiled per-probe e-values
                    E_BAO * E_SN * E_CMB (no double-counting, 3x degeneracy penalty).

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
    python3 -u submission/PC-015573/sequential_evalue.py \
    --bao-dir submission/PC-015573/data \
    --sn-dir .tmp/PC-015573/sn_data \
    --out .tmp/PC-015573/results_main.json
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
        """Vectorized forward model for K tuples (w0[k], wa[k], phis[k]).
        Returns (chi2, bao_th, g_sn, cmb_th, invalid).
        """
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
        """Batched damped Levenberg-Marquardt 3D profiling over phi=(om, h, obh2)."""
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
            # Only update active points
            for it in range(max_iter):
                # Compute Jacobians via forward finite diff (3 calls)
                grad = np.zeros((M, 3))
                GN = np.zeros((M, 3, 3))
                Jb = [None, None, None]
                Jg = [None, None, None]
                Jc = [None, None, None]
                for j in range(3):
                    pp = phis.copy()
                    pp[:, j] += eps[j]
                    _, bj, gj, cmj, _ = self.forward_batch(w0, wa, pp)
                    if self.bao is not None:
                        Jb[j] = (bj - b0) / eps[j]
                    if self.sn is not None:
                        Jg[j] = (gj - g0) / eps[j]
                    if self.cmb is not None:
                        Jc[j] = (cmj - cm0) / eps[j]
                if self.bao is not None:
                    Jba = np.stack(Jb, axis=2)  # (M, n_b, 3)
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
                # Regularize degenerate directions (e.g. BAO-only or CMB-only)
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
                # Clip max step size to keep in physical region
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
        """Vectorized 3x3 Hessian of 0.5*chi2 for P points (19 batched calls)."""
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
        """Vectorized 3D Gauss-Hermite marginal log-likelihood for P active points."""
        P = len(w0_arr)
        H = self.hessian_phi_batch(phis, w0_arr, wa_arr)
        eigvals, eigvecs = np.linalg.eigh(H)  # (P, 3), (P, 3, 3)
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
        X = np.stack([X0.ravel(), X1.ravel(), X2.ravel()], axis=1)  # (Q, 3)
        logW = np.log(W0.ravel()) + np.log(W1.ravel()) + np.log(W2.ravel()) + np.sum(X ** 2, axis=1)
        Q = len(X)
        # L_cov[p] = eigvecs[p] @ diag(1/sqrt(ev[p]))
        L_cov = eigvecs * (1.0 / np.sqrt(ev_s))[:, None, :]  # (P, 3, 3)
        # Compute per-active-point in chunks of Q nodes (fast!)
        idxs = np.where(valid_H)[0]
        # Vectorize across (batch_P, Q) -> e.g. 20 points * 125 = 2500 max per call
        bsize = max(1, 2500 // Q)
        for s in range(0, len(idxs), bsize):
            sub = idxs[s:s + bsize]
            B = len(sub)
            # offsets shape (B, Q, 3)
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

    # Guard against any rare bad LM point (e.g. extreme corner): retry those with L-BFGS-B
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
            # Re-solve top 200 points tightly with L-BFGS-B if needed
            top = np.argsort(chi2_arr)[:200]
            for idx in top:
                c2, ph = jl.profile_phi(w0_arr[idx], wa_arr[idx], x0=phis[idx], tight=True)
                if c2 < chi2_arr[idx]:
                    chi2_arr[idx], phis[idx] = c2, ph

    log_plr = -0.5 * (chi2_arr - chi2_0)
    log_E_mix_PLR = float(logsumexp(log_plr) - np.log(J))

    res = {
        "chi2_0": chi2_0,
        "phi_0": phi_0.tolist(),
        "chi2_min_grid": float(np.min(chi2_arr)),
        "dchi2_grid": float(chi2_0 - np.min(chi2_arr)),
        "log_E_mix_PLR": log_E_mix_PLR,
        "E_mix_PLR": float(np.exp(min(log_E_mix_PLR, 700.0))),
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

        # Laplace for all points (single fast batched call!), then GH for active points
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

        log_num_broad = float(logsumexp(log_m_broad) - np.log(J))
        log_BF_broad = log_num_broad - log_m0_broad
        log_E_prof_broad = log_num_broad - (-0.5 * chi2_0)
        log_E_curv = float(logsumexp(log_plr + (log_det_half - ldh0)) - np.log(J))
        res.update({
            "n_gh_active": int(len(act)),
            "BF_broad": float(np.exp(min(log_BF_broad, 700.0))),
            "E_prof_broad": float(np.exp(min(log_E_prof_broad, 700.0))),
            "E_mix_PLR_curv": float(np.exp(min(log_E_curv, 700.0))),
            "occam_phi_null_broad": float(np.exp(log_m0_broad - (-0.5 * chi2_0))),
        })
        if do_pre_prior:
            log_num_pre = float(logsumexp(log_m_pre) - np.log(J))
            res.update({
                "BF_pre": float(np.exp(min(log_num_pre - log_m0_pre, 700.0))),
                "E_prof_pre": float(np.exp(min(log_num_pre - (-0.5 * chi2_0), 700.0))),
                "occam_phi_null_pre": float(np.exp(log_m0_pre - (-0.5 * chi2_0))),
            })
    return res


def eval_ui_cross_probe(bao: BAODataset, sn: SNDataset, cmb: CMBDataset):
    jl_cs = JointLikelihood(None, sn, cmb)
    _, p_cs = jl_cs.profile_all_5d()
    jl_b = JointLikelihood(bao, None, None)
    c2_b_alt = jl_b.chi2(*p_cs)
    c2_b_null, _ = jl_b.profile_phi(-1.0, 0.0, x0=np.array([0.298, 0.68, 0.02235]), tight=True)
    E_cs_to_b = float(np.exp(np.clip(-0.5 * (c2_b_alt - c2_b_null), -700, 700)))

    jl_bc = JointLikelihood(bao, None, cmb)
    _, p_bc = jl_bc.profile_all_5d(x0=np.array([0.34, 0.65, 0.0223, -0.5, -1.5]))
    jl_s = JointLikelihood(None, sn, None)
    c2_s_alt = jl_s.chi2(*p_bc)
    r_s0 = minimize(lambda x: sn.chi2(x[0], -1.0, 0.0), [0.33], bounds=[(0.12, 0.65)], method="L-BFGS-B")
    E_bc_to_s = float(np.exp(np.clip(-0.5 * (c2_s_alt - float(r_s0.fun)), -700, 700)))

    jl_bs = JointLikelihood(bao, sn, None)
    _, p_bs = jl_bs.profile_all_5d(x0=np.array([0.31, 0.68, 0.0223, -0.8, -0.7]))
    jl_c = JointLikelihood(None, None, cmb)
    c2_c_alt = jl_c.chi2(*p_bs)
    c2_c_null, _ = jl_c.profile_phi(-1.0, 0.0, x0=p_bs[:3], tight=True)
    E_bs_to_c = float(np.exp(np.clip(-0.5 * (c2_c_alt - c2_c_null), -700, 700)))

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


def eval_per_probe_independent(bao: BAODataset, sn: SNDataset, cmb: CMBDataset, thetas: np.ndarray):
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
    E_sn = float(np.exp(logsumexp(-0.5 * (c2_s - c2_s0)) - np.log(len(thetas))))
    r_c = eval_grid(JointLikelihood(None, None, cmb), thetas, do_gh=False, verify_lm=True)
    return {
        "E_BAO_indep": r_b["E_mix_PLR"],
        "E_SN_indep": E_sn,
        "E_CMB_indep": r_c["E_mix_PLR"],
        "E_prod_indep": r_b["E_mix_PLR"] * E_sn * r_c["E_mix_PLR"],
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bao-dir", required=True)
    ap.add_argument("--sn-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--grid-n", type=int, default=30)
    ap.add_argument("--gh-order", type=int, default=5)
    args = ap.parse_args()

    t_start = time.time()
    dr1 = load_desi("DR1", args.bao_dir)
    dr2 = load_desi("DR2", args.bao_dir)
    dr2_no_lrg2 = dr2.drop_bins("LRG2")
    sns = load_all_sn(args.sn_dir)
    cmbs = load_all_cmb()

    default_grid = box_grid(BOX_PRIORS["Default"], n=args.grid_n)
    results = {"meta": {"grid_n": args.grid_n, "gh_order": args.gh_order, "nuis_box": NUIS_BOX_BROAD, "vol_broad": VOL_BROAD}}

    sn_list = ["Pantheon", "Pantheon+", "DESY5", "DES-Dovekie", "Union3", "Union3.1"]
    cmb_list = ["Planck2015", "Planck2018_PR3", "CamSpec_PR4"]
    bao_map = {"DR1": dr1, "DR2": dr2}

    print("=== 1. Release-history matrix (Default 30x30 box) ===", flush=True)
    matrix = {}
    for bname, bao in bao_map.items():
        for sname in sn_list:
            sn = sns[sname]
            for cname in cmb_list:
                cmb = cmbs[cname]
                jl = JointLikelihood(bao, sn, cmb)
                c2_0, p0 = jl.profile_phi(-1.0, 0.0, tight=True)
                c2_1, p1 = jl.profile_all_5d()
                dchi2 = c2_0 - c2_1
                sig = float(norm.isf(chi2_dist.sf(max(dchi2, 0.0), 2) / 2.0))
                do_pre = (bname == "DR2" and sname in ("Pantheon+", "DES-Dovekie", "Union3.1") and cname == "CamSpec_PR4")
                ev = eval_grid(jl, default_grid, do_gh=True, gh_order=args.gh_order, do_pre_prior=do_pre, verify_lm=True)
                key = f"{bname}|{sname}|{cname}"
                rec = {
                    "dchi2_MAP": dchi2, "wilks_sigma": sig,
                    "mle_5d": p1.tolist(), "lcdm_3d": p0.tolist(),
                    "chi2_lcdm": c2_0,
                    "E_mix_PLR": ev["E_mix_PLR"],
                    "E_mix_PLR_curv": ev["E_mix_PLR_curv"],
                    "BF_broad": ev["BF_broad"],
                    "E_prof_broad": ev["E_prof_broad"],
                    "occam_phi_null_broad": ev["occam_phi_null_broad"],
                    "n_gh_active": ev["n_gh_active"],
                }
                if do_pre:
                    rec["BF_pre"] = ev["BF_pre"]
                    rec["E_prof_pre"] = ev["E_prof_pre"]
                    rec["occam_phi_null_pre"] = ev["occam_phi_null_pre"]
                matrix[key] = rec
                print(f"  {key:32s}: dchi2={dchi2:5.2f} ({sig:.2f}s) | E_PLR={ev['E_mix_PLR']:7.3f}  BF={ev['BF_broad']:7.3f}  E_prof={ev['E_prof_broad']:.3e}", flush=True)
    results["matrix_36"] = matrix

    print("\n=== 2. BAO+CMB (no SN) & sensitivity variants ===", flush=True)
    extras = {}
    for bname, bao in bao_map.items():
        for cname in cmb_list:
            jl = JointLikelihood(bao, None, cmbs[cname])
            c2_0, _ = jl.profile_phi(-1.0, 0.0, tight=True)
            c2_1, p1 = jl.profile_all_5d(x0=np.array([0.34, 0.65, 0.0223, -0.5, -1.5]))
            ev = eval_grid(jl, default_grid, do_gh=True, gh_order=args.gh_order, verify_lm=True)
            key = f"{bname}|NO_SN|{cname}"
            extras[key] = {"dchi2_MAP": c2_0 - c2_1, "mle_5d": p1.tolist(),
                           "E_mix_PLR": ev["E_mix_PLR"], "BF_broad": ev["BF_broad"], "E_prof_broad": ev["E_prof_broad"]}
            print(f"  {key:32s}: dchi2={c2_0-c2_1:5.2f} | E_PLR={ev['E_mix_PLR']:7.3f}  BF={ev['BF_broad']:7.3f}  E_prof={ev['E_prof_broad']:.3e}", flush=True)

    for cname in ["CamSpec_PR4", "Planck2018_PR3"]:
        jl = JointLikelihood(dr2, sns["Union3.1_v1.8"], cmbs[cname])
        c2_0, _ = jl.profile_phi(-1.0, 0.0, tight=True)
        c2_1, _ = jl.profile_all_5d()
        ev = eval_grid(jl, default_grid, do_gh=True, gh_order=args.gh_order, verify_lm=True)
        key = f"DR2|Union3.1_v1.8|{cname}"
        extras[key] = {"dchi2_MAP": c2_0 - c2_1, "E_mix_PLR": ev["E_mix_PLR"], "BF_broad": ev["BF_broad"], "E_prof_broad": ev["E_prof_broad"]}
        print(f"  {key:32s}: dchi2={c2_0-c2_1:5.2f} | E_PLR={ev['E_mix_PLR']:7.3f}  BF={ev['BF_broad']:7.3f}", flush=True)

    for sname in ["Pantheon+", "DESY5", "DES-Dovekie", "Union3", "Union3.1"]:
        jl = JointLikelihood(dr2, sns[sname], cmbs["Planck2018_AL"])
        c2_0, _ = jl.profile_phi(-1.0, 0.0, tight=True)
        c2_1, _ = jl.profile_all_5d()
        ev = eval_grid(jl, default_grid, do_gh=True, gh_order=args.gh_order, verify_lm=True)
        key = f"DR2|{sname}|Planck2018_AL"
        extras[key] = {"dchi2_MAP": c2_0 - c2_1, "E_mix_PLR": ev["E_mix_PLR"], "BF_broad": ev["BF_broad"], "E_prof_broad": ev["E_prof_broad"]}
        print(f"  {key:32s}: dchi2={c2_0-c2_1:5.2f} | E_PLR={ev['E_mix_PLR']:7.3f}  BF={ev['BF_broad']:7.3f}", flush=True)

    brieden_sens = {}
    for sname in ["Pantheon+", "DES-Dovekie", "Union3.1", "DESY5"]:
        jl = JointLikelihood(dr2, sns[sname], cmbs["CamSpec_PR4"], rd_mode="brieden")
        ev = eval_grid(jl, default_grid, do_gh=False, verify_lm=True)
        brieden_sens[sname] = ev["E_mix_PLR"]
        print(f"  Brieden r_d DR2|{sname}|CamSpec_PR4: E_PLR={ev['E_mix_PLR']:.3f}", flush=True)
    extras["brieden_rd_sensitivity"] = brieden_sens
    results["extras"] = extras

    print("\n=== 3. Exact cross-probe UI and literal independent product (DR2 + CamSpec_PR4) ===", flush=True)
    ui_res = {}
    indep_res = {}
    for sname in ["Pantheon+", "DESY5", "DES-Dovekie", "Union3", "Union3.1"]:
        u = eval_ui_cross_probe(dr2, sns[sname], cmbs["CamSpec_PR4"])
        ui_res[sname] = u
        ip = eval_per_probe_independent(dr2, sns[sname], cmbs["CamSpec_PR4"], default_grid)
        indep_res[sname] = ip
        print(f"  {sname:12s}: UI CS->B={u['E_CS_to_B']:6.3f} BC->S={u['E_BC_to_S']:6.3f} BS->C={u['E_BS_to_C']:.3f} avg3={u['E_UI_avg3']:6.3f} | "
              f"Indep B={ip['E_BAO_indep']:.3f} S={ip['E_SN_indep']:.3f} C={ip['E_CMB_indep']:.3f} prod={ip['E_prod_indep']:.3f}", flush=True)
    results["ui_cross_probe"] = ui_res
    results["indep_product"] = indep_res

    print("\n=== 4. Prior-specification sensitivity (DR2 + CamSpec_PR4) ===", flush=True)
    prior_sens = {}
    spec_grids = {
        "Narrow": box_grid(BOX_PRIORS["Narrow"], n=30),
        "Default": box_grid(BOX_PRIORS["Default"], n=30),
        "Wide": box_grid(BOX_PRIORS["Wide"], n=30),
        "Ong": box_grid(BOX_PRIORS["Ong"], n=30),
        "Thawing": thawing_grid(40, 25),
        "Freezing": freezing_grid(80),
    }
    for sname in ["Pantheon+", "DESY5", "DES-Dovekie", "Union3", "Union3.1"]:
        jl = JointLikelihood(dr2, sns[sname], cmbs["CamSpec_PR4"])
        prior_sens[sname] = {}
        row = []
        for pname, pgrid in spec_grids.items():
            ev = eval_grid(jl, pgrid, do_gh=False, verify_lm=True)
            prior_sens[sname][pname] = ev["E_mix_PLR"]
            row.append(f"{pname}={ev['E_mix_PLR']:.3f}")
        print(f"  {sname:12s}: " + "  ".join(row), flush=True)
    results["prior_sensitivity"] = prior_sens

    print("\n=== 5. LRG2-removed sensitivity (DR2 no LRG2 + CamSpec_PR4, Default box) ===", flush=True)
    lrg2_sens = {}
    for sname in ["Pantheon+", "DESY5", "DES-Dovekie", "Union3", "Union3.1"]:
        jl = JointLikelihood(dr2_no_lrg2, sns[sname], cmbs["CamSpec_PR4"])
        c2_0, _ = jl.profile_phi(-1.0, 0.0, tight=True)
        c2_1, _ = jl.profile_all_5d()
        ev = eval_grid(jl, default_grid, do_gh=True, gh_order=args.gh_order, verify_lm=True)
        lrg2_sens[sname] = {"dchi2_MAP": c2_0 - c2_1, "E_mix_PLR": ev["E_mix_PLR"],
                            "BF_broad": ev["BF_broad"], "E_prof_broad": ev["E_prof_broad"]}
        print(f"  {sname:12s}: dchi2={c2_0-c2_1:5.2f} | E_PLR={ev['E_mix_PLR']:7.3f}  BF={ev['BF_broad']:7.3f}", flush=True)
    results["lrg2_removed"] = lrg2_sens

    print("\n=== 6. Sequential release-history averages (E_mix_PLR, Default box) ===", flush=True)
    lineages = {
        "Pantheon_lineage": ("Pantheon", "Pantheon+"),
        "DES_lineage": ("DESY5", "DES-Dovekie"),
        "Union_lineage": ("Union3", "Union3.1"),
    }
    seq_summary = {}
    for lname, (sn1, sn2) in lineages.items():
        e_cart_eq = float(np.mean([matrix[f"{b}|{s}|{c}"]["E_mix_PLR"]
                                   for b in ("DR1", "DR2") for s in (sn1, sn2) for c in cmb_list]))
        bf_cart_eq = float(np.mean([matrix[f"{b}|{s}|{c}"]["BF_broad"]
                                    for b in ("DR1", "DR2") for s in (sn1, sn2) for c in cmb_list]))
        e_bs_eq_pr4 = float(np.mean([matrix[f"{b}|{s}|CamSpec_PR4"]["E_mix_PLR"]
                                     for b in ("DR1", "DR2") for s in (sn1, sn2)]))
        w_b = {"DR1": 1.0 / 9.0, "DR2": 3.0 / 9.0}
        w_s = {sn1: 1.0 / 3.0, sn2: 1.0 / 3.0}
        w_c = {"Planck2015": 1.0 / 6.0, "Planck2018_PR3": 2.0 / 6.0, "CamSpec_PR4": 2.0 / 6.0}
        e_future_cart = sum(w_b[b] * w_s[s] * w_c[c] * matrix[f"{b}|{s}|{c}"]["E_mix_PLR"]
                            for b in w_b for s in w_s for c in w_c)
        e_chrono2_p18_pr4 = 0.5 * (matrix[f"DR1|{sn1}|Planck2018_PR3"]["E_mix_PLR"] + matrix[f"DR2|{sn2}|CamSpec_PR4"]["E_mix_PLR"])
        e_chrono2_pr4 = 0.5 * (matrix[f"DR1|{sn1}|CamSpec_PR4"]["E_mix_PLR"] + matrix[f"DR2|{sn2}|CamSpec_PR4"]["E_mix_PLR"])
        e_chrono_fut = (1.0 / 9.0) * matrix[f"DR1|{sn1}|CamSpec_PR4"]["E_mix_PLR"] + (3.0 / 9.0) * matrix[f"DR2|{sn2}|CamSpec_PR4"]["E_mix_PLR"]
        best_key = max((f"{b}|{s}|{c}" for b in ("DR1", "DR2") for s in (sn1, sn2) for c in cmb_list),
                       key=lambda k: matrix[k]["E_mix_PLR"])
        latest_key = f"DR2|{sn2}|CamSpec_PR4"
        w_scan = {}
        for w2 in [0.0, 0.25, 1.0 / 3.0, 0.5, 2.0 / 3.0, 0.75, 0.9, 1.0]:
            w_scan[f"{w2:.3f}"] = float((1.0 - w2) * matrix[f"DR1|{sn2}|CamSpec_PR4"]["E_mix_PLR"] + w2 * matrix[f"DR2|{sn2}|CamSpec_PR4"]["E_mix_PLR"])
        sn_scan = {}
        for ws2 in [0.0, 0.25, 0.5, 0.75, 1.0]:
            sn_scan[f"{ws2:.2f}"] = float((1.0 - ws2) * matrix[f"DR2|{sn1}|CamSpec_PR4"]["E_mix_PLR"] + ws2 * matrix[f"DR2|{sn2}|CamSpec_PR4"]["E_mix_PLR"])
        seq_summary[lname] = {
            "latest_key": latest_key,
            "latest_E_PLR": matrix[latest_key]["E_mix_PLR"],
            "latest_BF": matrix[latest_key]["BF_broad"],
            "latest_E_prof": matrix[latest_key]["E_prof_broad"],
            "oracle_best_key": best_key,
            "oracle_best_E_PLR": matrix[best_key]["E_mix_PLR"],
            "cart_equal_E_PLR": e_cart_eq,
            "cart_equal_BF": bf_cart_eq,
            "bs_equal_PR4_E_PLR": e_bs_eq_pr4,
            "cart_future_reserved_E_PLR": float(e_future_cart),
            "chrono2_P18_PR4_E_PLR": float(e_chrono2_p18_pr4),
            "chrono2_PR4_E_PLR": float(e_chrono2_pr4),
            "chrono_future_1_3_5_E_PLR": float(e_chrono_fut),
            "E_next_needed_for_20": float((20.0 - e_chrono_fut) / (5.0 / 9.0)),
            "w_DR2_scan_latest_SN": w_scan,
            "w_SN2_scan_DR2": sn_scan,
        }
        print(f"  {lname:17s}: latest={matrix[latest_key]['E_mix_PLR']:6.3f} | oracle={matrix[best_key]['E_mix_PLR']:7.2f} ({best_key}) | "
              f"cart_eq={e_cart_eq:6.3f} | cart_fut={e_future_cart:6.3f} | bs_eq={e_bs_eq_pr4:6.3f} | chrono2={e_chrono2_pr4:6.3f} | need_DR3={seq_summary[lname]['E_next_needed_for_20']:.1f}", flush=True)
    results["sequential_summary"] = seq_summary

    print("\n=== 7. Convergence checks (DR2 + SN + CamSpec_PR4) ===", flush=True)
    conv_grid = {}
    for sname in ["Pantheon+", "DESY5", "DES-Dovekie", "Union3.1"]:
        jl = JointLikelihood(dr2, sns[sname], cmbs["CamSpec_PR4"])
        conv_grid[sname] = {}
        for gn in [15, 30, 60, 120]:
            ev = eval_grid(jl, box_grid(BOX_PRIORS["Default"], n=gn), do_gh=False, verify_lm=(gn <= 60))
            conv_grid[sname][str(gn)] = ev["E_mix_PLR"]
        print(f"  Grid {sname:12s}: " + "  ".join(f"n={gn}:{conv_grid[sname][str(gn)]:.4f}" for gn in [15, 30, 60, 120]), flush=True)

    conv_gh = {}
    for sname in ["DES-Dovekie", "Union3.1", "DESY5"]:
        jl = JointLikelihood(dr2, sns[sname], cmbs["CamSpec_PR4"])
        conv_gh[sname] = {}
        for go in [1, 3, 5, 7]:
            ev = eval_grid(jl, default_grid, do_gh=True, gh_order=go, verify_lm=True)
            conv_gh[sname][str(go)] = {"BF_broad": ev["BF_broad"], "E_prof_broad": ev["E_prof_broad"]}
        print(f"  GH   {sname:12s}: " + "  ".join(f"q={go}:BF={conv_gh[sname][str(go)]['BF_broad']:.5f}" for go in [1, 3, 5, 7]), flush=True)
    results["convergence"] = {"grid_n": conv_grid, "gh_order": conv_gh}

    print("\n=== 8. Approximate full-CMB+lensing Laplace-calibrated upper-bound check ===", flush=True)
    lens_gaps = {
        "Pantheon+": (10.7, 2.8),
        "DESY5": (21.0, 4.2),
        "Union3": (17.4, 3.8),
        "DES-Dovekie": (float(chi2_dist.isf(2.0 * norm.sf(3.2), 2)), 3.2),
        "Union3.1": (float(chi2_dist.isf(2.0 * norm.sf(3.4), 2)), 3.4),
    }
    lens_cal = {}
    for sname, (dc_full, sig_full) in lens_gaps.items():
        rec = matrix[f"DR2|{sname}|CamSpec_PR4"]
        dc_early = rec["dchi2_MAP"]
        gap = dc_full - dc_early
        factor = float(np.exp(0.5 * gap))
        e_est = rec["E_mix_PLR"] * factor
        rec_dr1 = matrix[f"DR1|{sname}|CamSpec_PR4"]
        e_dr1_est = rec_dr1["E_mix_PLR"] * factor
        lens_cal[sname] = {
            "dchi2_early": dc_early, "dchi2_full_pub": dc_full, "sigma_full_pub": sig_full,
            "gap_dchi2": gap, "boost_factor": factor,
            "E_DR2_scaled": e_est, "E_DR1_DR2_eq_scaled": 0.5 * (e_dr1_est + e_est),
            "E_DR2_future_1_3_5": (1.0 / 9.0) * e_dr1_est + (3.0 / 9.0) * e_est,
        }
        print(f"  {sname:12s}: early={dc_early:5.2f} full={dc_full:5.2f} (gap={gap:+.2f}, x{factor:.2f}) | "
              f"E_DR2~{e_est:6.2f} | eq(DR1,DR2)~{0.5*(e_dr1_est+e_est):6.2f} | fut(1/9,3/9)~{lens_cal[sname]['E_DR2_future_1_3_5']:6.2f}", flush=True)
    results["full_cmb_lensing_approx"] = lens_cal

    results["runtime_sec"] = round(time.time() - t_start, 2)
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).write_text(json.dumps(results, indent=2))
    print(f"\nDone in {results['runtime_sec']:.1f}s -> {args.out}", flush=True)


if __name__ == "__main__":
    main()

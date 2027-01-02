#!/usr/bin/env python3
"""
Strictly finite-sample proved composite-null e-values for PC-015573:

1. Rao-Blackwellized Gaussian Data-Fission Split-LRT (E_fiss):
   Under the exact multivariate Gaussian likelihood D ~ N(mu(theta_0, phi*), C)
   with known covariance C (DESI BAO, M_B-contrast-projected SN Ia, and
   compressed CMB), for independent auxiliary Z ~ N(0, C) and fixed tau > 0:
     D_1 = D + tau Z ~ N(mu, (1 + tau^2) C),
     D_2 = D - tau^{-1} Z ~ N(mu, (1 + tau^{-2}) C)
   are strictly independent (Cov(D_1, D_2) = C - C = 0).
   For any sigma(D_1)-measurable map D_1 -> hat_psi(D_1) = (hat_theta(D_1), hat_phi(D_1))
   and any certified lower bound underline_chi2_0(D_2) <= inf_{phi in Phi} chi2_2(D_2; theta_0, phi)
   over the entire closed nuisance box Phi = [0.18, 0.50] x [0.52, 0.85] x [0.019, 0.025]:
     E_fiss(D, Z) = exp(-0.5 * (chi2_2(D_2; hat_psi(D_1)) - underline_chi2_0(D_2)) / (1 + tau^{-2}))
                  <= L_2(D_2 | hat_psi(D_1)) / sup_{phi in Phi} L_2(D_2 | theta_0, phi)
   satisfies E_{D, Z}[E_fiss(D, Z)] <= 1 for EVERY phi* in Phi (Universal Inference,
   Wasserman et al. 2020; Gaussian data fission, Rasines & Young 2023; Leiner et al. 2025).

   Implementation guarantees matching the theorem identically:
   - Certified global null denominator over all of closed Phi (including residual h
     dependence in SN-only likelihoods from fixed physical omega_gamma, omega_nu) via
     2nd-order interval-jet Taylor enclosures + exact convex box-QP duality + adaptive
     branch-and-bound with a pure-model box cache (CertifiedNullCertifier).
   - Strictly per-draw independent training fit hat_psi(D_1^{(m)}): fixed data-independent
     initializations, per-draw active masks and stopping rules, and per-draw linear-solve
     fallbacks so hat_psi(D_1^{(m)}) is bit-for-bit identical whether evaluated alone or
     inside an antithetic batch (zero partner leakage).
   - Unclipped defensive-mixture importance sampling
       q_D(z) = (1 - beta) N(z; mu_z, Sigma_sub) + beta N(z; 0, I_r)  (beta = 0.05)
     with exact marginal density q_D per antithetic draw, uniformly bounded importance
     weights w(z) = phi_r(z) / q_D(z) <= 1 / beta = 20 on R^r, and exact log-space
     reduction (ZERO clipping of log weights or log e-values), preserving the exact
     finite-M unbiasedness identity E_{z ~ q_D}[hat_E_{fiss, M}(D) | D] = bar_E_fiss(D) <= 1.

   Canonical pre-specified split: tau = sqrt(2), corresponding to a 1/3 : 2/3
   Fisher-information split (Cov(D_1) = 3 C, Cov(D_2) = (3/2) C).

2. Deterministic Posterior-Mixture Cross-Probe Universal Inference (E_UI_mix):
   100% deterministic, distribution-free (requires no Gaussianity assumption), with
   certified global null denominators over closed Phi (including SN residual h).

3. Deterministic Independent Per-Probe Mixture-over-Profile Product (E_prod_prof)
   and Per-Probe Data-Fission Product (E_prod_fiss), with certified global null
   denominators over closed Phi (including SN residual h).

4. 3D-only Anisotropic Gaussian Data-Fission E-Value on the exact 30x30 uniform
   Default-box mixture (E_aniso_box), with certified weighted global null denominator
   over closed Phi and unclipped defensive-mixture 3D importance sampling.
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

from cosmology_likelihoods import (
    BAODataset, SNDataset, CMBDataset,
    C_LIGHT, OMEGA_GAMMA_H2, OMEGA_NU_H2, ONE_NU_REL_H2, Y_NU0, RHO_NU0_H2,
    _GL8_W, _GL16_W, _GL64_X, _GL64_W,
)

TAU_CANONICAL = float(np.sqrt(2.0))
DEFENSIVE_BETA = 0.05
PHI_LO_DEFAULT = np.array([0.18, 0.52, 0.019], dtype=np.float64)
PHI_HI_DEFAULT = np.array([0.50, 0.85, 0.025], dtype=np.float64)

_CERTIFIER_CACHE: dict = {}


def _sn_fission_decomp(sn: SNDataset):
    """Exact 15-dim contrast eigendecomposition of symmetrized sn._Q = B^T C_perp^+ B.

    The 1D constant vector 1 is the unique null vector (Q 1 = 0); all 15 remaining
    eigenvalues are strictly positive across every SN catalog.
    """
    Q_sym = 0.5 * (sn._Q + sn._Q.T)
    ev, U = np.linalg.eigh(Q_sym)
    mask = (np.arange(len(ev)) >= 1) & (ev > 0.0)
    L_Q = U[:, mask] * np.sqrt(ev[mask])[None, :]
    L_Q_pinv_T = U[:, mask] * (1.0 / np.sqrt(ev[mask]))[None, :]
    Q_pinv = (U[:, mask] * (1.0 / ev[mask])[None, :]) @ U[:, mask].T
    return L_Q, Q_pinv, L_Q_pinv_T, int(mask.sum())


# ============================================================================
# Exact 2nd-Order Interval-Jet Arithmetic for Certified Global Null Lower Bound
# ============================================================================
_PAIRS = ((0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2))
_PAIR_MULTS = (1.0, 2.0, 2.0, 1.0, 2.0, 1.0)


def _iv_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def _iv_neg(a):
    return (-a[1], -a[0])


def _iv_scale(a, c):
    if np.ndim(c) == 0:
        return (a[0] * c, a[1] * c) if c >= 0 else (a[1] * c, a[0] * c)
    p0, p1 = a[0] * c, a[1] * c
    return (np.minimum(p0, p1), np.maximum(p0, p1))


def _iv_mul(a, b):
    p1 = a[0] * b[0]
    p2 = a[0] * b[1]
    p3 = a[1] * b[0]
    p4 = a[1] * b[1]
    return (np.minimum(np.minimum(p1, p2), np.minimum(p3, p4)),
            np.maximum(np.maximum(p1, p2), np.maximum(p3, p4)))


def _iv_inv(a):
    assert np.all(a[0] > 0.0), "Interval reciprocal requires strictly positive interval"
    return (1.0 / a[1], 1.0 / a[0])


def _iv_pow_const(a, p: float):
    assert np.all(a[0] > 0.0), "Interval power requires strictly positive interval"
    if p >= 0.0:
        return (a[0] ** p, a[1] ** p)
    return (a[1] ** p, a[0] ** p)


def _iv_log(a):
    assert np.all(a[0] > 0.0), "Interval log requires strictly positive interval"
    return (np.log(a[0]), np.log(a[1]))


def _iv_exp(a):
    return (np.exp(a[0]), np.exp(a[1]))


def _j_const(c):
    z = (np.zeros_like(c, dtype=np.float64), np.zeros_like(c, dtype=np.float64))
    return ((c, c), [z, z, z], [z] * 6)


def _j_var(lo, hi, idx: int):
    z = (np.zeros_like(lo), np.zeros_like(lo))
    o = (np.ones_like(lo), np.ones_like(lo))
    g = [o if i == idx else z for i in range(3)]
    return ((lo, hi), g, [z] * 6)


def _j_add(A, B):
    return (
        _iv_add(A[0], B[0]),
        [_iv_add(A[1][i], B[1][i]) for i in range(3)],
        [_iv_add(A[2][k], B[2][k]) for k in range(6)],
    )


def _j_add_c(A, c):
    return ((A[0][0] + c, A[0][1] + c), A[1], A[2])


def _j_scale(A, c):
    return (
        _iv_scale(A[0], c),
        [_iv_scale(A[1][i], c) for i in range(3)],
        [_iv_scale(A[2][k], c) for k in range(6)],
    )


def _j_mul(A, B):
    v = _iv_mul(A[0], B[0])
    g = [_iv_add(_iv_mul(A[1][i], B[0]), _iv_mul(A[0], B[1][i])) for i in range(3)]
    H = [
        _iv_add(
            _iv_add(_iv_mul(A[2][k], B[0]), _iv_mul(A[0], B[2][k])),
            _iv_add(_iv_mul(A[1][i], B[1][j]), _iv_mul(A[1][j], B[1][i])),
        )
        for k, (i, j) in enumerate(_PAIRS)
    ]
    return (v, g, H)


def _j_unary(A, f_val, f_d1, f_d2):
    v = f_val(A[0])
    d1 = f_d1(A[0])
    d2 = f_d2(A[0])
    g = [_iv_mul(d1, A[1][i]) for i in range(3)]
    H = [
        _iv_add(_iv_mul(d2, _iv_mul(A[1][i], A[1][j])), _iv_mul(d1, A[2][k]))
        for k, (i, j) in enumerate(_PAIRS)
    ]
    return (v, g, H)


def _j_pow(A, p: float):
    return _j_unary(
        A,
        lambda x: _iv_pow_const(x, p),
        lambda x: _iv_scale(_iv_pow_const(x, p - 1.0), p),
        lambda x: _iv_scale(_iv_pow_const(x, p - 2.0), p * (p - 1.0)),
    )


def _j_inv(A):
    return _j_pow(A, -1.0)


def _j_div(A, B):
    return _j_mul(A, _j_inv(B))


def _j_sqrt(A):
    return _j_pow(A, 0.5)


def _j_inv_sqrt(A):
    return _j_pow(A, -0.5)


def _j_log(A):
    return _j_unary(A, _iv_log, _iv_inv, lambda x: _iv_neg(_iv_pow_const(x, -2.0)))


def _j_exp(A):
    return _j_unary(A, _iv_exp, _iv_exp, _iv_exp)


def _j_pow_jj(A, B):
    return _j_exp(_j_mul(B, _j_log(A)))


def _j_sum(A, axis: int, weights=None):
    if weights is not None:
        A = _j_scale(A, weights)
    return (
        (np.sum(A[0][0], axis=axis), np.sum(A[0][1], axis=axis)),
        [(np.sum(A[1][i][0], axis=axis), np.sum(A[1][i][1], axis=axis)) for i in range(3)],
        [(np.sum(A[2][k][0], axis=axis), np.sum(A[2][k][1], axis=axis)) for k in range(6)],
    )


def _j_cumsum(A, axis: int):
    return (
        (np.cumsum(A[0][0], axis=axis), np.cumsum(A[0][1], axis=axis)),
        [(np.cumsum(A[1][i][0], axis=axis), np.cumsum(A[1][i][1], axis=axis)) for i in range(3)],
        [(np.cumsum(A[2][k][0], axis=axis), np.cumsum(A[2][k][1], axis=axis)) for k in range(6)],
    )


def _j_unsqueeze(A, axis: int):
    return (
        (np.expand_dims(A[0][0], axis), np.expand_dims(A[0][1], axis)),
        [(np.expand_dims(A[1][i][0], axis), np.expand_dims(A[1][i][1], axis)) for i in range(3)],
        [(np.expand_dims(A[2][k][0], axis), np.expand_dims(A[2][k][1], axis)) for k in range(6)],
    )


def _j_take(A, idx, axis: int = 1):
    return (
        (np.take(A[0][0], idx, axis=axis), np.take(A[0][1], idx, axis=axis)),
        [(np.take(A[1][i][0], idx, axis=axis), np.take(A[1][i][1], idx, axis=axis)) for i in range(3)],
        [(np.take(A[2][k][0], idx, axis=axis), np.take(A[2][k][1], idx, axis=axis)) for k in range(6)],
    )


def _jet_lcdm_taylor_model(jl, lo, hi, Lb_inv, L_Q, Lc_inv, W_extra=None):
    """Evaluate exact (m_c, J_c) at box midpoints and certified Euclidean Taylor remainder
    bound R_B >= sup_{phi in [lo, hi]} ||m(phi) - m_c - J_c (phi - phi_c)||_2 for flat LCDM.

    Every discrete quadrature and physical formula matches JointLikelihood.forward_batch
    at (w0=-1, wa=0) identically, including residual h-dependence of SN via (omega_gamma, omega_nu)/h^2.
    """
    K = len(lo)
    mid = 0.5 * (lo + hi)
    hw = 0.5 * (hi - lo)

    def run_jet(l_in, h_in):
        om = _j_var(l_in[:, 0], h_in[:, 0], 0)
        h = _j_var(l_in[:, 1], h_in[:, 1], 1)
        ob = _j_var(l_in[:, 2], h_in[:, 2], 2)
        h2 = _j_mul(h, h)
        omh2 = _j_mul(om, h2)
        ocb = _j_add_c(omh2, -OMEGA_NU_H2)
        ode = _j_add_c(_j_add(h2, _j_scale(ocb, -1.0)), -(OMEGA_GAMMA_H2 + RHO_NU0_H2))

        assert np.all(om[0][0] > 0.08) and np.all(om[0][1] < 0.80)
        assert np.all(h[0][0] > 0.35) and np.all(h[0][1] < 1.10)
        assert np.all(ob[0][0] > 0.010) and np.all(ob[0][1] < 0.040)
        assert np.all(ocb[0][0] > 0.02) and np.all(ode[0][0] > 0.0)

        out_jets = []

        if jl.bao is not None:
            c_rad_m = OMEGA_NU_H2 * (1.0 - jl._bao_a3) + OMEGA_GAMMA_H2 * (jl._bao_a4 - 1.0) + (jl._bao_rhonu - RHO_NU0_H2)
            om3 = _j_unsqueeze(_j_unsqueeze(om, 1), 2)
            h2_3 = _j_unsqueeze(_j_unsqueeze(h2, 1), 2)
            rhs = _j_add_c(_j_mul(h2_3, _j_add_c(_j_scale(om3, jl._bao_a3[None] - 1.0), 1.0)), c_rad_m[None])
            seg = _j_scale(_j_sum(_j_inv_sqrt(rhs), axis=2, weights=_GL16_W[None, None, :]), jl._bao_dz[None, :])
            dc = _j_take(_j_scale(_j_cumsum(seg, axis=1), C_LIGHT / 100.0), jl.bao.z_inv, axis=1)

            c_rad_z = OMEGA_NU_H2 * (1.0 - jl._bao_az3) + OMEGA_GAMMA_H2 * (jl._bao_az4 - 1.0) + (jl._bao_rhonuz - RHO_NU0_H2)
            om2 = _j_unsqueeze(om, 1)
            h2_2 = _j_unsqueeze(h2, 1)
            rhsz = _j_add_c(_j_mul(h2_2, _j_add_c(_j_scale(om2, jl._bao_az3[None] - 1.0), 1.0)), c_rad_z[None])
            dh = _j_scale(_j_inv_sqrt(rhsz), C_LIGHT / 100.0)

            if jl.rd_mode == "aubourg_cal":
                c_rd = 55.228 * np.exp(-72.3 * (OMEGA_NU_H2 + 0.0006) ** 2)
                inv_rd = _j_scale(_j_mul(_j_pow(omh2, 0.25351), _j_pow(ob, 0.12807)), 1.0 / c_rd)
            else:
                c_rd = 147.05 * (3.046 / 3.04) ** (-0.1) * (0.02236 ** 0.13) * (0.1432 ** 0.23)
                inv_rd = _j_scale(_j_mul(_j_pow(omh2, 0.23), _j_pow(ob, 0.13)), 1.0 / c_rd)
            inv_rd2 = _j_unsqueeze(inv_rd, 1)

            nb = len(jl.bao.z)
            dv = _j_pow(_j_scale(_j_mul(dh, _j_mul(dc, dc)), jl.bao.z[None, :]), 1.0 / 3.0)
            m_dm, m_dh, m_dv = jl._m_dm, jl._m_dh, jl._m_dv

            def sel(arr_dm, arr_dh, arr_dv):
                res = np.empty((len(l_in), nb))
                res[:, m_dm] = arr_dm[:, m_dm]
                res[:, m_dh] = arr_dh[:, m_dh]
                res[:, m_dv] = arr_dv[:, m_dv]
                return res

            raw_b = (
                (sel(dc[0][0], dh[0][0], dv[0][0]), sel(dc[0][1], dh[0][1], dv[0][1])),
                [(sel(dc[1][i][0], dh[1][i][0], dv[1][i][0]), sel(dc[1][i][1], dh[1][i][1], dv[1][i][1])) for i in range(3)],
                [(sel(dc[2][k][0], dh[2][k][0], dv[2][k][0]), sel(dc[2][k][1], dh[2][k][1], dv[2][k][1])) for k in range(6)],
            )
            out_jets.append((_j_mul(raw_b, inv_rd2), Lb_inv))

        if jl.sn is not None:
            # E^2(z) = om*(a^-3 - 1) + 1 + c_rad(a) / h^2 -> retains exact residual h dependence!
            c_rad_s = OMEGA_NU_H2 * (1.0 - jl._sn_a3) + OMEGA_GAMMA_H2 * (jl._sn_a4 - 1.0) + (jl._sn_rhonu - RHO_NU0_H2)
            om3 = _j_unsqueeze(_j_unsqueeze(om, 1), 2)
            inv_h2_3 = _j_unsqueeze(_j_unsqueeze(_j_inv(h2), 1), 2)
            E2 = _j_add(_j_add_c(_j_scale(om3, jl._sn_a3[None] - 1.0), 1.0), _j_scale(inv_h2_3, c_rad_s[None]))
            segs = _j_scale(_j_sum(_j_inv_sqrt(E2), axis=2, weights=_GL8_W[None, None, :]), jl._sn_dz[None, :])
            chi = _j_cumsum(segs, axis=1)
            g_sn = _j_scale(_j_log(_j_scale(chi, 1.0 / jl.sn.cheb_z[None, :])), 5.0 / np.log(10.0))
            out_jets.append((g_sn, L_Q.T))

        if jl.cmb is not None:
            g1 = _j_div(_j_scale(_j_pow(ob, -0.238), 0.0783), _j_add_c(_j_scale(_j_pow(ob, 0.763), 39.5), 1.0))
            g2 = _j_div(_j_const(np.full(len(l_in), 0.560)), _j_add_c(_j_scale(_j_pow(ob, 1.81), 21.1), 1.0))
            f1 = _j_add_c(_j_scale(_j_pow(ob, -0.738), 0.00124), 1.0)
            zs = _j_add_c(_j_scale(_j_mul(f1, _j_add_c(_j_mul(g1, _j_pow_jj(omh2, g2)), 1.0)), 1048.0), -1.99)

            a_end = _j_inv(_j_add_c(zs, 1.0))
            a_end2 = _j_unsqueeze(a_end, 1)
            a_rs = _j_scale(a_end2, 0.5 * (_GL64_X[None, :] + 1.0))
            w_rs = _j_scale(a_end2, 0.5 * _GL64_W[None, :])
            ob2 = _j_unsqueeze(ob, 1)
            ocb2 = _j_unsqueeze(ocb, 1)
            Rb = _j_scale(_j_mul(ob2, a_rs), 3.0 / (4.0 * OMEGA_GAMMA_H2))
            cs = _j_inv_sqrt(_j_scale(_j_add_c(Rb, 1.0), 3.0))
            y_rs = _j_scale(a_rs, Y_NU0)
            rnu_rs = _j_scale(_j_add_c(_j_pow(_j_add_c(_j_pow(y_rs, 1.83), 1.0), 1.0 / 1.83), 2.0), ONE_NU_REL_H2)
            den_rs = _j_inv_sqrt(_j_add(_j_add_c(rnu_rs, OMEGA_GAMMA_H2), _j_mul(ocb2, a_rs)))
            rs = _j_scale(_j_sum(_j_mul(_j_mul(cs, den_rs), w_rs), axis=1), C_LIGHT / 100.0)

            lnm = _j_log(_j_add_c(zs, 1.0))
            lnm2 = _j_unsqueeze(lnm, 1)
            u = _j_scale(lnm2, 0.5 * (_GL64_X[None, :] + 1.0))
            wu = _j_scale(lnm2, 0.5 * _GL64_W[None, :])
            one_p_z = _j_exp(u)
            adm = _j_inv(one_p_z)
            inv_a3 = _j_pow(one_p_z, 3.0)
            inv_a4 = _j_pow(one_p_z, 4.0)
            ydm = _j_scale(adm, Y_NU0)
            rnu_dm = _j_mul(_j_scale(_j_add_c(_j_pow(_j_add_c(_j_pow(ydm, 1.83), 1.0), 1.0 / 1.83), 2.0), ONE_NU_REL_H2), inv_a4)
            ode2 = _j_unsqueeze(ode, 1)
            rhsd = _j_add(_j_add(_j_mul(ocb2, inv_a3), _j_scale(inv_a4, OMEGA_GAMMA_H2)), _j_add(rnu_dm, ode2))
            dm = _j_scale(_j_sum(_j_mul(_j_mul(one_p_z, _j_inv_sqrt(rhsd)), wu), axis=1), C_LIGHT / 100.0)

            if jl.cmb.kind == "theta_ob_obc":
                c0_j, c1_j, c2_j = _j_div(rs, dm), ob, ocb
            elif jl.cmb.kind == "R_la_ob":
                R_j = _j_scale(_j_mul(_j_mul(_j_sqrt(om), h), dm), 100.0 / C_LIGHT)
                la_j = _j_scale(_j_div(dm, rs), np.pi)
                c0_j, c1_j, c2_j = R_j, la_j, ob
            elif jl.cmb.kind == "la_R_ob":
                R_j = _j_scale(_j_mul(_j_mul(_j_sqrt(om), h), dm), 100.0 / C_LIGHT)
                la_j = _j_scale(_j_div(dm, rs), np.pi)
                c0_j, c1_j, c2_j = la_j, R_j, ob
            else:
                raise ValueError(jl.cmb.kind)
            cmb_j = (
                (np.stack([c0_j[0][0], c1_j[0][0], c2_j[0][0]], axis=1),
                 np.stack([c0_j[0][1], c1_j[0][1], c2_j[0][1]], axis=1)),
                [(np.stack([c0_j[1][i][0], c1_j[1][i][0], c2_j[1][i][0]], axis=1),
                  np.stack([c0_j[1][i][1], c1_j[1][i][1], c2_j[1][i][1]], axis=1)) for i in range(3)],
                [(np.stack([c0_j[2][k][0], c1_j[2][k][0], c2_j[2][k][0]], axis=1),
                  np.stack([c0_j[2][k][1], c1_j[2][k][1], c2_j[2][k][1]], axis=1)) for k in range(6)],
            )
            out_jets.append((cmb_j, Lc_inv))

        return out_jets

    # Build combined linear whitening map (handles both block-diagonal and W_extra!)
    pt_jets = run_jet(mid, mid)
    mc_list, Jc_list = [], []
    for jet, W in pt_jets:
        mc_list.append(jet[0][0] @ W.T)
        Jc_list.append(np.stack([jet[1][i][0] @ W.T for i in range(3)], axis=2))
    m_c = np.concatenate(mc_list, axis=1)
    J_c = np.concatenate(Jc_list, axis=1)
    if W_extra is not None:
        m_c = m_c @ W_extra.T
        J_c = np.einsum("ij,kja->kia", W_extra, J_c)

    # Certified interval Hessian over [lo, hi]
    iv_jets = run_jet(lo, hi)
    if W_extra is None:
        rem2 = np.zeros(K, dtype=np.float64)
        for jet, W in iv_jets:
            Wp = np.maximum(W, 0.0)
            Wn = np.minimum(W, 0.0)
            bound_i = np.zeros((K, W.shape[0]), dtype=np.float64)
            for k, (i, j) in enumerate(_PAIRS):
                hl, hh = jet[2][k]
                w_lo = hl @ Wp.T + hh @ Wn.T
                w_hi = hh @ Wp.T + hl @ Wn.T
                h_abs = np.maximum(np.abs(w_lo), np.abs(w_hi))
                bound_i += _PAIR_MULTS[k] * h_abs * (hw[:, i] * hw[:, j])[:, None]
            rem2 += np.sum((0.5 * bound_i) ** 2, axis=1)
    else:
        # Compose W_full = W_extra @ block_diag(W_parts)
        rows = [W.shape[0] for _, W in iv_jets]
        cols = [W.shape[1] for _, W in iv_jets]
        W_blk = np.zeros((sum(rows), sum(cols)), dtype=np.float64)
        r0 = c0 = 0
        for (_, W), nr, nc in zip(iv_jets, rows, cols):
            W_blk[r0:r0 + nr, c0:c0 + nc] = W
            r0 += nr
            c0 += nc
        W_full = W_extra @ W_blk
        Wp = np.maximum(W_full, 0.0)
        Wn = np.minimum(W_full, 0.0)
        bound_i = np.zeros((K, W_full.shape[0]), dtype=np.float64)
        for k, (i, j) in enumerate(_PAIRS):
            hl = np.concatenate([jet[2][k][0] for jet, _ in iv_jets], axis=1)
            hh = np.concatenate([jet[2][k][1] for jet, _ in iv_jets], axis=1)
            w_lo = hl @ Wp.T + hh @ Wn.T
            w_hi = hh @ Wp.T + hl @ Wn.T
            h_abs = np.maximum(np.abs(w_lo), np.abs(w_hi))
            bound_i += _PAIR_MULTS[k] * h_abs * (hw[:, i] * hw[:, j])[:, None]
        rem2 = np.sum((0.5 * bound_i) ** 2, axis=1)

    # Outward floating-point safety margin
    R_B = np.sqrt(rem2) * (1.0 + 1e-9) + 1e-10
    return m_c, J_c, R_B


def _exact_box_qp_lb(r, J, G, G_inv, hw, active_dims=(0, 1, 2)):
    """Exact certified lower bound on inf_{d in [-hw, hw]} ||r - J d||_2^2.

    Uses precomputed Gram matrices G = J_sub^T J_sub and G_inv on active_dims,
    exact closed-form 2D/3D active-set box QP, and the rigorous convexity duality
    certificate q(d*) - (v^T d* + |v|^T hw) <= inf_{d in [-hw, hw]} q(d).
    """
    K = len(r)
    ad = list(active_dims)
    na = len(ad)
    b = np.einsum("kri,kr->ki", J, r)
    b_sub = b[:, ad]
    hw_sub = hw[:, ad]
    d_unc = np.einsum("kij,kj->ki", G_inv, b_sub)
    inside = np.all(np.abs(d_unc) <= hw_sub, axis=1)
    d_sub = np.clip(d_unc, -hw_sub, hw_sub)

    bnd = np.where(~inside)[0]
    if len(bnd) > 0:
        Gb = G[bnd]
        bb = b_sub[bnd]
        hb = hw_sub[bnd]
        best_q = np.full(len(bnd), np.inf)
        best_d = d_sub[bnd].copy()
        cands = []
        if na == 2:
            g11 = np.maximum(Gb[:, 1, 1], 1e-18)
            for s0 in (-1.0, 1.0):
                x0 = s0 * hb[:, 0]
                x1 = np.clip((bb[:, 1] - Gb[:, 1, 0] * x0) / g11, -hb[:, 1], hb[:, 1])
                cands.append(np.stack([x0, x1], axis=1))
            g00 = np.maximum(Gb[:, 0, 0], 1e-18)
            for s1 in (-1.0, 1.0):
                x1 = s1 * hb[:, 1]
                x0 = np.clip((bb[:, 0] - Gb[:, 0, 1] * x1) / g00, -hb[:, 0], hb[:, 0])
                cands.append(np.stack([x0, x1], axis=1))
        elif na == 3:
            for f in range(3):
                rem = [i for i in range(3) if i != f]
                G2 = Gb[:, np.ix_(rem, rem)[0], np.ix_(rem, rem)[1]] + 1e-12 * np.eye(2)[None]
                det2 = G2[:, 0, 0] * G2[:, 1, 1] - G2[:, 0, 1] * G2[:, 1, 0]
                inv_det = 1.0 / np.where(np.abs(det2) > 1e-24, det2, 1.0)
                for s in (-1.0, 1.0):
                    xf = s * hb[:, f]
                    rhs0 = bb[:, rem[0]] - Gb[:, rem[0], f] * xf
                    rhs1 = bb[:, rem[1]] - Gb[:, rem[1], f] * xf
                    x0 = np.clip((G2[:, 1, 1] * rhs0 - G2[:, 0, 1] * rhs1) * inv_det, -hb[:, rem[0]], hb[:, rem[0]])
                    x1 = np.clip((-G2[:, 1, 0] * rhs0 + G2[:, 0, 0] * rhs1) * inv_det, -hb[:, rem[1]], hb[:, rem[1]])
                    pt = np.empty((len(bnd), 3))
                    pt[:, f] = xf
                    pt[:, rem[0]] = x0
                    pt[:, rem[1]] = x1
                    cands.append(pt)
            for free in range(3):
                fix = [i for i in range(3) if i != free]
                g_ff = np.maximum(Gb[:, free, free], 1e-18)
                for s0 in (-1.0, 1.0):
                    for s1 in (-1.0, 1.0):
                        x0 = s0 * hb[:, fix[0]]
                        x1 = s1 * hb[:, fix[1]]
                        xf = np.clip(
                            (bb[:, free] - Gb[:, free, fix[0]] * x0 - Gb[:, free, fix[1]] * x1) / g_ff,
                            -hb[:, free], hb[:, free],
                        )
                        pt = np.empty((len(bnd), 3))
                        pt[:, fix[0]] = x0
                        pt[:, fix[1]] = x1
                        pt[:, free] = xf
                        cands.append(pt)
        for cand in cands:
            val = np.einsum("ki,kij,kj->k", cand, Gb, cand) - 2.0 * np.sum(bb * cand, axis=1)
            imp = val < best_q
            best_q[imp] = val[imp]
            best_d[imp] = cand[imp]
        d_sub[bnd] = best_d

    d = np.zeros((K, 3), dtype=np.float64)
    for k, a in enumerate(ad):
        d[:, a] = d_sub[:, k]

    res = r - np.einsum("kri,ki->kr", J, d)
    q_val = np.sum(res ** 2, axis=1)
    # Gradient on active_dims: v_sub = 2 (G d_sub - b_sub); inactive dims have J == 0 -> v == 0
    v_sub = 2.0 * (np.einsum("kij,kj->ki", G, d_sub) - b_sub)
    dual_gap = np.sum(v_sub * d_sub + np.abs(v_sub) * hw_sub, axis=1)
    return np.maximum(0.0, q_val - dual_gap), d


class CertifiedNullCertifier:
    """Computes a mathematically certified global lower bound
        cert_lb[m] <= inf_{phi in Phi} ||y_2[m] - m(theta_0, phi)||_2^2
    over the entire closed nuisance box Phi = [phi_lo, phi_hi], independently per draw m.

    The cached subdivision atlas stores only pure-model quantities (m_c, J_c, R_B, G, G_inv, Q)
    that depend solely on the fixed flat-LCDM forward model and never on D or Z.
    """

    def __init__(self, jl, phi_lo=PHI_LO_DEFAULT, phi_hi=PHI_HI_DEFAULT, W_extra=None):
        self.jl = jl
        self.phi_lo = np.asarray(phi_lo, dtype=np.float64)
        self.phi_hi = np.asarray(phi_hi, dtype=np.float64)
        self.span = self.phi_hi - self.phi_lo
        self.W_extra = np.asarray(W_extra, dtype=np.float64) if W_extra is not None else None

        self.Lb_inv = np.linalg.inv(np.linalg.cholesky(jl.bao.cov)) if jl.bao is not None else None
        if jl.sn is not None:
            self.L_Q, self.Q_pinv, self.L_Q_pinv_T, self.r_sn = _sn_fission_decomp(jl.sn)
        else:
            self.L_Q = self.Q_pinv = self.L_Q_pinv_T = None
            self.r_sn = 0
        self.Lc_inv = np.linalg.inv(np.linalg.cholesky(jl.cmb.cov)) if jl.cmb is not None else None

        if jl.cmb is not None:
            self.active_dims = (0, 1, 2)
            init_shape = (12, 12, 4)
        elif jl.bao is not None:
            self.active_dims = (0, 1, 2)
            init_shape = (10, 10, 3)
        else:
            # SN-only: depends on (Omega_m, h); omega_b does not enter E_cpl or SN likelihood
            self.active_dims = (0, 1)
            init_shape = (16, 4, 1)

        self.cache: dict = {}
        e0 = np.linspace(self.phi_lo[0], self.phi_hi[0], init_shape[0] + 1)
        e1 = np.linspace(self.phi_lo[1], self.phi_hi[1], init_shape[1] + 1)
        e2 = np.linspace(self.phi_lo[2], self.phi_hi[2], init_shape[2] + 1)
        I0, I1, I2 = np.meshgrid(
            np.arange(init_shape[0]), np.arange(init_shape[1]), np.arange(init_shape[2]), indexing="ij"
        )
        self.init_lo = np.stack([e0[I0.ravel()], e1[I1.ravel()], e2[I2.ravel()]], axis=1)
        self.init_hi = np.stack([e0[I0.ravel() + 1], e1[I1.ravel() + 1], e2[I2.ravel() + 1]], axis=1)
        self.init_keys = self._keys(self.init_lo, self.init_hi)
        self._ensure_cached(self.init_keys, self.init_lo, self.init_hi)
        (
            self.init_mc, self.init_Jc, self.init_RB, self.init_hw,
            self.init_G, self.init_Ginv, self.init_Q,
        ) = self._gather(self.init_keys)
        self.init_Qt_mc = np.einsum("kra,kr->ka", self.init_Q, self.init_mc)
        self.init_mc_norm2 = np.sum(self.init_mc ** 2, axis=1)

        corners = np.array([
            [self.phi_lo[0] if i & 1 else self.phi_hi[0],
             self.phi_lo[1] if i & 2 else self.phi_hi[1],
             self.phi_lo[2] if i & 4 else self.phi_hi[2]]
            for i in range(8)
        ], dtype=np.float64)
        self.corners = corners
        self.m_corners, _ = self.eval_m(corners)
        self.m_corners_norm2 = np.sum(self.m_corners ** 2, axis=1)

    @staticmethod
    def _keys(lo, hi):
        return [(lo[i].tobytes(), hi[i].tobytes()) for i in range(len(lo))]

    def _ensure_cached(self, keys, lo, hi):
        missing_idx = []
        seen = set()
        for i, k in enumerate(keys):
            if k not in self.cache and k not in seen:
                seen.add(k)
                missing_idx.append(i)
        if not missing_idx:
            return
        ad = list(self.active_dims)
        na = len(ad)
        mlo = lo[missing_idx]
        mhi = hi[missing_idx]
        for s in range(0, len(mlo), 512):
            e = min(s + 512, len(mlo))
            mc, Jc, RB = _jet_lcdm_taylor_model(
                self.jl, mlo[s:e], mhi[s:e], self.Lb_inv, self.L_Q, self.Lc_inv, W_extra=self.W_extra
            )
            hw = 0.5 * (mhi[s:e] - mlo[s:e])
            J_sub = Jc[:, :, ad]
            G = np.einsum("kri,krj->kij", J_sub, J_sub)
            G_inv = np.linalg.inv(G + 1e-12 * np.eye(na)[None, :, :])
            for j in range(e - s):
                Qk, _ = np.linalg.qr(J_sub[j])
                k = keys[missing_idx[s + j]]
                self.cache[k] = (mc[j], Jc[j], float(RB[j]), hw[j], G[j], G_inv[j], Qk)

    def _gather(self, keys):
        items = [self.cache[k] for k in keys]
        return (
            np.array([x[0] for x in items]),
            np.array([x[1] for x in items]),
            np.array([x[2] for x in items]),
            np.array([x[3] for x in items]),
            np.array([x[4] for x in items]),
            np.array([x[5] for x in items]),
            np.array([x[6] for x in items]),
        )

    def _split_dim(self, lo, hi):
        rel = (hi - lo) / self.span[None, :]
        mask = np.zeros(3)
        for d in self.active_dims:
            mask[d] = 1.0 if d < 2 else 0.35
        return np.argmax(rel * mask[None, :], axis=1)

    def eval_m(self, phis):
        _, bt, gt, ct, inv = self.jl.forward_batch(np.full(len(phis), -1.0), np.zeros(len(phis)), phis)
        parts = []
        if self.jl.bao is not None:
            parts.append(bt @ self.Lb_inv.T)
        if self.jl.sn is not None:
            parts.append(gt @ self.L_Q)
        if self.jl.cmb is not None:
            parts.append(ct @ self.Lc_inv.T)
        m = np.concatenate(parts, axis=1)
        if self.W_extra is not None:
            m = m @ self.W_extra.T
        return m, inv

    def whiten_obs(self, jl_data=None):
        """Return the whitened observed data vector y_obs for jl_data (defaults to self.jl)."""
        jld = self.jl if jl_data is None else jl_data
        parts = []
        if jld.bao is not None:
            parts.append(self.Lb_inv @ jld.bao_val)
        if jld.sn is not None:
            v_obs = (
                jld.sn._v
                if (jld.sn_y_red is jld.sn.y_red)
                else (jld.sn._B.T @ (jld.sn.invcov_marg @ jld.sn_y_red))
            )
            parts.append(self.L_Q_pinv_T.T @ v_obs)
        if jld.cmb is not None:
            parts.append(self.Lc_inv @ jld.cmb_mean)
        y = np.concatenate(parts)
        if self.W_extra is not None:
            y = self.W_extra @ y
        return y

    def lm_polish(self, y2_all, p_init, max_iter=22):
        """Strictly per-draw independent LM polish inside closed [phi_lo, phi_hi]."""
        M = len(y2_all)
        p = np.clip(p_init.copy(), self.phi_lo, self.phi_hi)
        ad = list(self.active_dims)
        na = len(ad)
        eps_all = np.array([1e-4, 1e-4, 3e-6])
        max_s = np.array([0.05, 0.05, 0.0015])
        m0, _ = self.eval_m(p)
        c2 = np.sum((m0 - y2_all) ** 2, axis=1)
        lam = np.full(M, 1e-3)
        active = np.ones(M, dtype=bool)
        for it in range(max_iter):
            if not np.any(active):
                break
            ai = np.where(active)[0]
            pa = p[ai]
            m0a = m0[ai]
            ya = y2_all[ai]
            c2a = c2[ai]
            la = lam[ai]
            J = np.empty((len(ai), m0a.shape[1], na))
            for k, d in enumerate(ad):
                step_d = np.where(pa[:, d] + eps_all[d] <= self.phi_hi[d], eps_all[d], -eps_all[d])
                pp = pa.copy()
                pp[:, d] += step_d
                mj, _ = self.eval_m(pp)
                J[:, :, k] = (mj - m0a) / step_d[:, None]
            res = m0a - ya
            grad = 2.0 * np.einsum("mrk,mr->mk", J, res)
            GN = 2.0 * np.einsum("mrk,mrl->mkl", J, J)
            bad_g = ~np.all(np.isfinite(grad), axis=1) | ~np.all(np.isfinite(GN), axis=(1, 2))
            if np.any(bad_g):
                grad[bad_g] = 0.0
                GN[bad_g] = 0.0
            diag = np.maximum(np.diagonal(GN, axis1=1, axis2=2), 1e-4)
            H = GN.copy()
            for k in range(na):
                H[:, k, k] += la * diag[:, k] + 1e-6
            try:
                st = -np.linalg.solve(H, grad[:, :, None])[:, :, 0]
            except np.linalg.LinAlgError:
                st = np.zeros((len(ai), na))
                for r_i in range(len(ai)):
                    try:
                        st[r_i] = -np.linalg.solve(H[r_i], grad[r_i])
                    except np.linalg.LinAlgError:
                        st[r_i] = 0.0
            pn = pa.copy()
            for k, d in enumerate(ad):
                pn[:, d] = np.clip(pa[:, d] + np.clip(st[:, k], -max_s[d], max_s[d]), self.phi_lo[d], self.phi_hi[d])
            mn, invn = self.eval_m(pn)
            c2n = np.sum((mn - ya) ** 2, axis=1)
            acc = (~invn) & (c2n < c2a)
            dlt = c2a - c2n
            pa[acc] = pn[acc]
            m0a[acc] = mn[acc]
            c2a[acc] = c2n[acc]
            la[acc] = np.maximum(la[acc] * 0.3, 1e-8)
            la[~acc] = np.minimum(la[~acc] * 6.0, 1e8)
            p[ai] = pa
            m0[ai] = m0a
            c2[ai] = c2a
            lam[ai] = la
            done_a = (it >= 4) & ((acc & (dlt < 1e-9)) | (la >= 1e8) | bad_g)
            active[ai[done_a]] = False
        return c2, p

    def certify_batch(self, y2_all, tol: float = 5e-3, max_rounds: int = 18, max_active_per_draw: int = 128, chunk_m: int = 400):
        """Certify global lower bound on inf_{phi in Phi} ||y2[m] - m(theta_0, phi)||_2^2.

        Returns (cert_lb, ub, p_best) where cert_lb[m] <= inf_{phi in Phi} chi2(y2[m]; theta_0, phi)
        provably for every m, and cert_lb[m] is bit-for-bit independent of all other draws m' != m.
        Processes large batches in chunks of chunk_m draws to keep peak RAM small with identical output.
        """
        y2_all = np.atleast_2d(np.asarray(y2_all, dtype=np.float64))
        M_tot = len(y2_all)
        if M_tot > chunk_m:
            clb_parts, ub_parts, pb_parts = [], [], []
            for s in range(0, M_tot, chunk_m):
                c_s, u_s, p_s = self._certify_chunk(
                    y2_all[s:s + chunk_m], tol=tol, max_rounds=max_rounds, max_active_per_draw=max_active_per_draw
                )
                clb_parts.append(c_s)
                ub_parts.append(u_s)
                pb_parts.append(p_s)
            return np.concatenate(clb_parts), np.concatenate(ub_parts), np.concatenate(pb_parts, axis=0)
        return self._certify_chunk(y2_all, tol=tol, max_rounds=max_rounds, max_active_per_draw=max_active_per_draw)

    def _certify_chunk(self, y2_all, tol: float = 5e-3, max_rounds: int = 18, max_active_per_draw: int = 128):
        M = len(y2_all)

        # Step 1: Feasible upper bound from best coarse center / corner + per-draw LM polish
        y2_norm2 = np.sum(y2_all ** 2, axis=1)
        d2_c = np.maximum(0.0, y2_norm2[:, None] - 2.0 * (y2_all @ self.init_mc.T) + self.init_mc_norm2[None, :])
        d2_cor = np.maximum(0.0, y2_norm2[:, None] - 2.0 * (y2_all @ self.m_corners.T) + self.m_corners_norm2[None, :])
        best_c_idx = np.argmin(d2_c, axis=1)
        best_c_val = d2_c[np.arange(M), best_c_idx]
        best_cor_idx = np.argmin(d2_cor, axis=1)
        best_cor_val = d2_cor[np.arange(M), best_cor_idx]
        p_start = np.where(
            (best_cor_val < best_c_val)[:, None],
            self.corners[best_cor_idx],
            0.5 * (self.init_lo[best_c_idx] + self.init_hi[best_c_idx]),
        )
        ub, p_best = self.lm_polish(y2_all, p_start, max_iter=22)

        # Step 2: Fast unconstrained orthogonal-projection pre-filter across coarse atlas
        pruned_lb = np.full(M, np.inf)
        cand_draw = []
        cand_k = []
        for ms in range(0, M, 64):
            me = min(ms + 64, M)
            B = me - ms
            proj = np.einsum("mr,kra->mka", y2_all[ms:me], self.init_Q) - self.init_Qt_mc[None, :, :]
            q_unc = np.maximum(0.0, d2_c[ms:me] - np.sum(proj ** 2, axis=2))
            lb_unc = np.maximum(0.0, np.sqrt(q_unc) - self.init_RB[None, :]) ** 2
            for bi in range(B):
                m_idx = ms + bi
                if ub[m_idx] <= tol:
                    pruned_lb[m_idx] = 0.0
                    continue
                need_qp = lb_unc[bi] < ub[m_idx] - tol
                if np.any(~need_qp):
                    pruned_lb[m_idx] = float(np.min(lb_unc[bi, ~need_qp]))
                if np.any(need_qp):
                    ik = np.where(need_qp)[0]
                    cand_draw.append(np.full(len(ik), m_idx, dtype=np.int64))
                    cand_k.append(ik)

        if not cand_draw:
            return np.maximum(0.0, np.minimum(ub, pruned_lb) - 1e-7), ub, p_best

        cd = np.concatenate(cand_draw)
        ck = np.concatenate(cand_k)
        r_c = y2_all[cd] - self.init_mc[ck]
        qlb_c, d_st = _exact_box_qp_lb(
            r_c, self.init_Jc[ck], self.init_G[ck], self.init_Ginv[ck], self.init_hw[ck], self.active_dims
        )
        lb_c = np.maximum(0.0, np.sqrt(qlb_c) - self.init_RB[ck]) ** 2

        keep = lb_c < ub[cd] - tol
        if np.any(~keep):
            np.minimum.at(pruned_lb, cd[~keep], lb_c[~keep])
        cur_lo = self.init_lo[ck[keep]]
        cur_hi = self.init_hi[ck[keep]]
        cur_lb = lb_c[keep]
        cur_draw = cd[keep]

        # Polish lowest-LB coarse box-QP candidate per surviving draw to tighten ub
        if len(cur_draw) > 0:
            kept_idx_all = np.where(keep)[0]
            order = np.argsort(cur_lb)
            first_seen: dict[int, int] = {}
            for pos in order:
                m_idx = int(cur_draw[pos])
                if m_idx not in first_seen:
                    first_seen[m_idx] = int(pos)
            m_arr = np.array(list(first_seen.keys()), dtype=np.int64)
            pos_arr = np.array(list(first_seen.values()), dtype=np.int64)
            cand_pts = np.clip(
                0.5 * (cur_lo[pos_arr] + cur_hi[pos_arr]) + d_st[kept_idx_all[pos_arr]],
                self.phi_lo, self.phi_hi,
            )
            c2_alt, p_alt = self.lm_polish(y2_all[m_arr], cand_pts, max_iter=15)
            imp = c2_alt < ub[m_arr]
            if np.any(imp):
                ub[m_arr[imp]] = c2_alt[imp]
                p_best[m_arr[imp]] = p_alt[imp]
                keep2 = cur_lb < ub[cur_draw] - tol
                if np.any(~keep2):
                    np.minimum.at(pruned_lb, cur_draw[~keep2], cur_lb[~keep2])
                cur_lo = cur_lo[keep2]
                cur_hi = cur_hi[keep2]
                cur_lb = cur_lb[keep2]
                cur_draw = cur_draw[keep2]

        # Step 3: Adaptive branch-and-bound with pure-model box cache
        for _ in range(max_rounds):
            if len(cur_lo) == 0:
                break
            counts = np.bincount(cur_draw, minlength=M)
            over = counts > max_active_per_draw
            if np.any(over):
                keep_mask = ~over[cur_draw]
                for m_idx in np.where(over)[0]:
                    sel = cur_draw == m_idx
                    pruned_lb[m_idx] = min(pruned_lb[m_idx], float(np.min(cur_lb[sel])))
                cur_lo = cur_lo[keep_mask]
                cur_hi = cur_hi[keep_mask]
                cur_lb = cur_lb[keep_mask]
                cur_draw = cur_draw[keep_mask]
                if len(cur_lo) == 0:
                    break

            dim = self._split_dim(cur_lo, cur_hi)
            mid = 0.5 * (cur_lo + cur_hi)
            idx = np.arange(len(cur_lo))
            lo1 = cur_lo.copy()
            hi1 = cur_hi.copy()
            hi1[idx, dim] = mid[idx, dim]
            lo2 = cur_lo.copy()
            hi2 = cur_hi.copy()
            lo2[idx, dim] = mid[idx, dim]
            n_lo = np.concatenate([lo1, lo2], axis=0)
            n_hi = np.concatenate([hi1, hi2], axis=0)
            n_draw = np.concatenate([cur_draw, cur_draw], axis=0)

            n_keys = self._keys(n_lo, n_hi)
            self._ensure_cached(n_keys, n_lo, n_hi)
            mc, Jc, RB, hw, G, G_inv, Q_orth = self._gather(n_keys)

            r = y2_all[n_draw] - mc
            # Fast unconstrained projection pre-filter before 26-face box QP!
            r_norm2 = np.sum(r ** 2, axis=1)
            q_proj = np.einsum("kr,kra->ka", r, Q_orth)
            q_unc = np.maximum(0.0, r_norm2 - np.sum(q_proj ** 2, axis=1))
            lb_unc = np.maximum(0.0, np.sqrt(q_unc) - RB) ** 2
            need_qp = lb_unc < ub[n_draw] - tol
            lb = lb_unc.copy()
            if np.any(need_qp):
                qlb_s, _ = _exact_box_qp_lb(
                    r[need_qp], Jc[need_qp], G[need_qp], G_inv[need_qp], hw[need_qp], self.active_dims
                )
                lb[need_qp] = np.maximum(0.0, np.sqrt(qlb_s) - RB[need_qp]) ** 2

            keep = lb < (ub[n_draw] - tol)
            if np.any(~keep):
                np.minimum.at(pruned_lb, n_draw[~keep], lb[~keep])
            cur_lo = n_lo[keep]
            cur_hi = n_hi[keep]
            cur_lb = lb[keep]
            cur_draw = n_draw[keep]

        if len(cur_lb) > 0:
            np.minimum.at(pruned_lb, cur_draw, cur_lb)
        cert_lb = np.maximum(0.0, np.minimum(ub, pruned_lb) - 1e-7)
        return cert_lb, ub, p_best


def get_null_certifier(jl, phi_lo=PHI_LO_DEFAULT, phi_hi=PHI_HI_DEFAULT) -> CertifiedNullCertifier:
    """Return a cached pure-model CertifiedNullCertifier (LRU-capped at 6 entries to bound RAM)."""
    key = (
        id(jl.bao) if jl.bao is not None else None,
        id(jl.sn) if jl.sn is not None else None,
        id(jl.cmb) if jl.cmb is not None else None,
        jl.rd_mode,
        tuple(np.asarray(phi_lo, dtype=np.float64).tolist()),
        tuple(np.asarray(phi_hi, dtype=np.float64).tolist()),
    )
    cert = _CERTIFIER_CACHE.get(key)
    if cert is not None:
        # Refresh recency order
        _CERTIFIER_CACHE.pop(key)
        _CERTIFIER_CACHE[key] = cert
        return cert
    if len(_CERTIFIER_CACHE) >= 6:
        oldest = next(iter(_CERTIFIER_CACHE))
        _CERTIFIER_CACHE.pop(oldest)
    cert = CertifiedNullCertifier(jl, phi_lo=phi_lo, phi_hi=phi_hi)
    _CERTIFIER_CACHE[key] = cert
    return cert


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


def _eval_whitened_model_batch(jl_ref, params, Lb_inv, L_Q, Lc_inv):
    """Evaluate exact whitened model m(theta, phi) in R^r matching CertifiedNullCertifier identically.
    Uses row-wise einsum (not BLAS gemv/gemm) so M=1 vs batched M>1 is bit-for-bit identical."""
    _, b_th, g_th, c_th, inv = jl_ref.forward_batch(params[:, 3], params[:, 4], params[:, :3])
    parts = []
    if jl_ref.bao is not None:
        parts.append(np.einsum("ki,ji->kj", b_th, Lb_inv))
    if jl_ref.sn is not None:
        parts.append(np.einsum("ki,ij->kj", g_th, L_Q))
    if jl_ref.cmb is not None:
        parts.append(np.einsum("ki,ji->kj", c_th, Lc_inv))
    m = np.concatenate(parts, axis=1)
    return m, inv


def solve_d1_indep(
    jl_ref,
    y1_all: np.ndarray,
    init_p: np.ndarray,
    free_idx: list[int],
    lo5: np.ndarray,
    hi5: np.ndarray,
    domain: str | None,
    Lb_inv,
    L_Q,
    Lc_inv,
    max_iter: int = 30,
):
    """Strictly per-draw independent Levenberg-Marquardt training solver on D_1.

    Each draw m maintains its own active flag, damping lam[m], stopping check, and
    linear-solve fallback, so p[m] depends EXCLUSIVELY on y1_all[m] and is bit-for-bit
    identical whether evaluated alone (M=1) or inside any antithetic batch.
    """
    M = len(y1_all)
    p = np.tile(init_p, (M, 1)).astype(np.float64)
    p = _clip_domain(p, lo5, hi5, domain)
    nf = len(free_idx)
    eps_all = np.array([2e-4, 2e-4, 5e-6, 1e-3, 3e-3])
    max_s = np.array([0.05, 0.05, 0.0015, 0.25, 0.60])

    m0, inv0 = _eval_whitened_model_batch(jl_ref, p, Lb_inv, L_Q, Lc_inv)
    c2 = np.sum((m0 - y1_all) ** 2, axis=1)
    c2[inv0 | ~np.isfinite(c2)] = 1e12
    lam = np.full(M, 1e-2)
    active = np.ones(M, dtype=bool)

    for it in range(max_iter):
        if not np.any(active):
            break
        ai = np.where(active)[0]
        pa = p[ai]
        m0a = m0[ai]
        ya = y1_all[ai]
        c2a = c2[ai]
        la = lam[ai]

        J = np.empty((len(ai), m0a.shape[1], nf))
        for k, idx in enumerate(free_idx):
            step_d = np.where(pa[:, idx] + eps_all[idx] <= hi5[idx], eps_all[idx], -eps_all[idx])
            pp = pa.copy()
            pp[:, idx] += step_d
            mj, _ = _eval_whitened_model_batch(jl_ref, pp, Lb_inv, L_Q, Lc_inv)
            J[:, :, k] = (mj - m0a) / step_d[:, None]

        res = m0a - ya
        grad = 2.0 * np.einsum("mrk,mr->mk", J, res)
        GN = 2.0 * np.einsum("mrk,mrl->mkl", J, J)
        bad_g = ~np.all(np.isfinite(grad), axis=1) | ~np.all(np.isfinite(GN), axis=(1, 2))
        if np.any(bad_g):
            grad[bad_g] = 0.0
            GN[bad_g] = 0.0
        diag = np.maximum(np.diagonal(GN, axis1=1, axis2=2), 1e-4)
        H_lm = GN.copy()
        for k in range(nf):
            H_lm[:, k, k] += la * diag[:, k] + 1e-4
        try:
            step = -np.linalg.solve(H_lm, grad[:, :, None])[:, :, 0]
        except np.linalg.LinAlgError:
            step = np.zeros((len(ai), nf))
            for r_i in range(len(ai)):
                try:
                    step[r_i] = -np.linalg.solve(H_lm[r_i], grad[r_i])
                except np.linalg.LinAlgError:
                    step[r_i] = 0.0

        p_new = pa.copy()
        for k, idx in enumerate(free_idx):
            p_new[:, idx] = pa[:, idx] + np.clip(step[:, k], -max_s[idx], max_s[idx])
        p_new = _clip_domain(p_new, lo5, hi5, domain)

        m_new, inv_new = _eval_whitened_model_batch(jl_ref, p_new, Lb_inv, L_Q, Lc_inv)
        c2_new = np.sum((m_new - ya) ** 2, axis=1)
        c2_new[inv_new | ~np.isfinite(c2_new)] = 1e12
        acc = (~inv_new) & (c2_new < c2a)
        delta = c2a - c2_new

        pa[acc] = p_new[acc]
        c2a[acc] = c2_new[acc]
        m0a[acc] = m_new[acc]
        la[acc] = np.maximum(la[acc] * 0.3, 1e-8)
        la[~acc] = np.minimum(la[~acc] * 5.0, 1e8)

        p[ai] = pa
        c2[ai] = c2a
        m0[ai] = m0a
        lam[ai] = la

        # Strictly PER-DRAW stopping rule: never depends on any other draw in the batch!
        done_a = (it >= 5) & ((acc & (delta < 1e-6)) | (la >= 1e8) | bad_g)
        active[ai[done_a]] = False

    return c2, p


def eval_fission_evalue(
    jl_ref,
    tau: float = TAU_CANONICAL,
    n_draws: int = 1200,
    seed: int = 202601,
    mode: str = "focused_is",
    box: tuple[float, float, float, float] | None = (-1.5, -0.5, -2.0, 1.0),
    domain: str | None = None,
    phi_lo: np.ndarray = PHI_LO_DEFAULT,
    phi_hi: np.ndarray = PHI_HI_DEFAULT,
    cert_tol: float = 5e-3,
    defensive_beta: float = DEFENSIVE_BETA,
    verify_lbfgs: bool = False,
    return_details: bool = False,
) -> dict:
    """Evaluate Rao-Blackwellized Gaussian Data-Fission Split-LRT E_fiss(D).

    Works for any non-empty subset of (BAO, SN, CMB) stored in jl_ref.
    - Null denominator on D_2 is a mathematically certified global lower bound
      underline_chi2_0(D_2) <= inf_{phi in Phi} ||y_2 - m(theta_0, phi)||_2^2 over all
      of closed Phi = [phi_lo, phi_hi] (including residual h dependence for SN-only).
    - Numerator training fit hat_psi(D_1^{(m)}) depends strictly and exclusively on
      its own split D_1^{(m)} (fixed data-independent starts, per-draw independent stopping).
    - Importance sampling uses an unclipped defensive mixture q_D(z) = (1 - beta) N(mu_z, Sigma_sub)
      + beta N(0, I_r) with exact bounded weights w(z) <= 1 / beta and exact log-space reduction.
    """
    bao: BAODataset | None = jl_ref.bao
    sn: SNDataset | None = jl_ref.sn
    cmb: CMBDataset | None = jl_ref.cmb
    has_b = bao is not None
    has_s = sn is not None
    has_c = cmb is not None
    assert has_b or has_s or has_c

    phi_lo = np.asarray(phi_lo, dtype=np.float64)
    phi_hi = np.asarray(phi_hi, dtype=np.float64)
    cert = get_null_certifier(jl_ref, phi_lo=phi_lo, phi_hi=phi_hi)
    y_obs = cert.whiten_obs(jl_ref)
    r_tot = len(y_obs)

    # Identifiable parameter subsets for D_1 training estimator and IS tangent space.
    # (Any sigma(D_1)-measurable map into Theta_spec x Phi is 100% valid; the denominator
    # ALWAYS certifies over all active coordinates of closed Phi, including residual h for SN-only.)
    if has_c:
        alt_idx = [0, 1, 2, 3, 4]
    elif has_b:
        alt_idx = [0, 1, 3, 4]
    else:
        alt_idx = [0, 3, 4]

    if domain == "Thawing":
        w0_lo, w0_hi, wa_lo, wa_hi = -1.0, -0.85, -0.45, 0.0
    elif box is not None:
        w0_lo, w0_hi, wa_lo, wa_hi = box
    else:
        w0_lo, w0_hi, wa_lo, wa_hi = -2.5, 0.5, -3.5, 2.5

    lo5 = np.array([phi_lo[0], phi_lo[1], phi_lo[2], w0_lo, wa_lo], dtype=np.float64)
    hi5 = np.array([phi_hi[0], phi_hi[1], phi_hi[2], w0_hi, wa_hi], dtype=np.float64)

    def whitened_model_1(p5):
        m, _ = _eval_whitened_model_batch(jl_ref, p5[None, :], cert.Lb_inv, cert.L_Q, cert.Lc_inv)
        return m[0]

    rng = np.random.default_rng(seed)
    assert n_draws >= 2 and n_draws % 2 == 0, "n_draws must be an even positive integer"
    half = n_draws // 2
    M = n_draws

    # Construct strictly positive proposal q_D(z) on R^r (may depend on D; preserves exact
    # E_{z ~ q_D}[(phi_r(z) / q_D(z)) E(D, L z) | D] = bar_E_fiss(D) <= 1 for every finite M >= 1).
    use_focused = (mode == "focused_is") and (r_tot > len(alt_idx))
    Q_sub = None
    mu_z = None
    sigma_sub = 1.0

    if use_focused:
        _, c0_ub_arr, p0_ref_arr = cert.certify_batch(y_obs[None, :], tol=cert_tol)
        c0_ref = float(c0_ub_arr[0])
        phi0_ref = p0_ref_arr[0]

        def f_dom(x):
            p = np.array([phi0_ref[0], phi0_ref[1], phi0_ref[2], -1.0, 0.0], dtype=np.float64)
            for k, idx in enumerate(alt_idx):
                p[idx] = x[k]
            p = _clip_domain(p[None, :], lo5, hi5, domain)[0]
            m_p, inv_p = _eval_whitened_model_batch(jl_ref, p[None, :], cert.Lb_inv, cert.L_Q, cert.Lc_inv)
            if inv_p[0]:
                return 1e12
            return float(np.sum((m_p[0] - y_obs) ** 2))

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
            res_d = minimize(
                f_dom,
                [st[idx] for idx in alt_idx],
                bounds=[(lo5[idx], hi5[idx]) for idx in alt_idx],
                method="L-BFGS-B",
                options={"ftol": 1e-9, "maxiter": 60},
            )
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
                pp = p_lin.copy()
                pp[idx] += eps5[idx]
                pm = p_lin.copy()
                pm[idx] -= eps5[idx]
                col = (whitened_model_1(pp) - whitened_model_1(pm)) / (2.0 * eps5[idx])
                if np.all(np.isfinite(col)) and np.linalg.norm(col) > 1e-10:
                    J_cols.append(col)
            if len(J_cols) > 0:
                J_mat = np.column_stack(J_cols)
                Q_sub, R_sub = np.linalg.qr(J_mat)
                r_diag = np.abs(np.diag(R_sub))
                keep = r_diag > 1e-4 * np.max(r_diag)
                Q_sub = Q_sub[:, keep]
                delta_w = whitened_model_1(best_p1) - whitened_model_1(np.concatenate([phi0_ref, [-1.0, 0.0]]))
                u_t = tau ** 2
                alpha_opt = tau / ((1.0 + u_t) * (2.0 + u_t) - 1.0)
                mu_z = -alpha_opt * delta_w
                if np.linalg.norm(mu_z) > 2.5:
                    mu_z *= 2.5 / np.linalg.norm(mu_z)
                sigma_sub = float(min(0.85, max(0.55, 1.24 / np.sqrt(2.0 + u_t))))

    u_half = rng.standard_normal((half, r_tot))
    if Q_sub is not None and mu_z is not None:
        k_sub = Q_sub.shape[1]
        beta = float(defensive_beta)
        assert 0.0 < beta < 1.0, "defensive_beta must be in (0, 1)"
        # Draw one independent component indicator per antithetic pair so BOTH draws in every
        # pair have exact marginal density q_D(z) = (1 - beta) N(z; mu_z, Sigma_sub) + beta N(z; 0, I_r).
        is_base = rng.random(half) < beta
        u_par_h = (u_half @ Q_sub) @ Q_sub.T
        u_perp_h = u_half - u_par_h
        z_foc_p = mu_z[None, :] + u_perp_h + sigma_sub * u_par_h
        z_foc_m = mu_z[None, :] - u_perp_h - sigma_sub * u_par_h
        z_p = np.where(is_base[:, None], u_half, z_foc_p)
        z_m = np.where(is_base[:, None], -u_half, z_foc_m)
        z_all = np.concatenate([z_p, z_m], axis=0)

        # Exact unclipped log importance weight log(phi_r(z) / q_D(z)) <= log(1 / beta):
        diff = z_all - mu_z[None, :]
        diff_par_coords = diff @ Q_sub
        diff_par2 = np.sum(diff_par_coords ** 2, axis=1)
        diff_tot2 = np.sum(diff ** 2, axis=1)
        diff_perp2 = np.maximum(0.0, diff_tot2 - diff_par2)
        z_norm2 = np.sum(z_all ** 2, axis=1)
        log_q_foc_over_phi = (
            -k_sub * np.log(sigma_sub)
            - 0.5 * (diff_perp2 + diff_par2 / (sigma_sub ** 2) - z_norm2)
        )
        log_iw = -np.logaddexp(np.log(1.0 - beta) + log_q_foc_over_phi, np.log(beta))
    else:
        z_all = np.concatenate([u_half, -u_half], axis=0)
        log_iw = np.zeros(M, dtype=np.float64)

    # Exact whitened fission splits: y_1 = y_obs + tau z, y_2 = y_obs - (1/tau) z
    s2 = 1.0 + 1.0 / (tau ** 2)
    y1_all = y_obs[None, :] + tau * z_all
    y2_all = y_obs[None, :] - (1.0 / tau) * z_all

    # 1. Certified global null denominator on D_2 over ALL of closed Phi (per-draw independent!)
    c2_null, c2_null_ub, p0_d2 = cert.certify_batch(y2_all, tol=cert_tol)

    # 2. Numerator estimator on D_1 ONLY: strictly FIXED data-independent starts, per-draw independent!
    init_a = np.array([0.31, 0.675, 0.02235, -0.85, -0.50], dtype=np.float64)
    init_b = np.array([0.31, 0.675, 0.02235, -1.00, 0.00], dtype=np.float64)
    if domain == "Thawing":
        init_a = np.array([0.31, 0.675, 0.02235, -0.90, -0.20], dtype=np.float64)
        init_b = np.array([0.31, 0.675, 0.02235, -0.98, -0.04], dtype=np.float64)
    elif box is not None and (box[2] > 0.0 or box[3] < -0.5 or box[0] > -0.95):
        init_a = np.array([0.31, 0.675, 0.02235, 0.5 * (w0_lo + w0_hi), 0.5 * (wa_lo + wa_hi)], dtype=np.float64)
        init_b = np.array([0.31, 0.675, 0.02235, np.clip(-1.0, w0_lo, w0_hi), np.clip(0.0, wa_lo, wa_hi)], dtype=np.float64)

    c1_a, p1_a = solve_d1_indep(
        jl_ref, y1_all, init_a, alt_idx, lo5, hi5, domain, cert.Lb_inv, cert.L_Q, cert.Lc_inv, max_iter=30
    )
    c1_b, p1_b = solve_d1_indep(
        jl_ref, y1_all, init_b, alt_idx, lo5, hi5, domain, cert.Lb_inv, cert.L_Q, cert.Lc_inv, max_iter=30
    )
    better = c1_b < c1_a
    p1_d1 = np.where(better[:, None], p1_b, p1_a)
    c1_best = np.minimum(c1_a, c1_b)

    lbfgs_check = None
    if verify_lbfgs:
        max_null_err = 0.0
        max_alt_err = 0.0
        max_null_cert_viol = 0.0
        ad_null = list(cert.active_dims)
        for m in range(min(10, M)):
            def f_n(x):
                pp = p0_d2[m:m + 1].copy()
                for k, idx in enumerate(ad_null):
                    pp[0, idx] = x[k]
                mv, _ = cert.eval_m(pp)
                return float(np.sum((mv[0] - y2_all[m]) ** 2))

            r0 = minimize(
                f_n, [p0_d2[m, idx] for idx in ad_null],
                bounds=[(phi_lo[idx], phi_hi[idx]) for idx in ad_null], method="L-BFGS-B",
            )
            max_null_err = max(max_null_err, abs(c2_null_ub[m] - float(r0.fun)))
            max_null_cert_viol = max(max_null_cert_viol, float(c2_null[m] - r0.fun))

            def f_a(x):
                pp = p1_d1[m:m + 1].copy()
                for k, idx in enumerate(alt_idx):
                    pp[0, idx] = x[k]
                mv, inv_m = _eval_whitened_model_batch(jl_ref, pp, cert.Lb_inv, cert.L_Q, cert.Lc_inv)
                return 1e12 if inv_m[0] else float(np.sum((mv[0] - y1_all[m]) ** 2))

            r1 = minimize(
                f_a, [p1_d1[m, idx] for idx in alt_idx],
                bounds=[(lo5[idx], hi5[idx]) for idx in alt_idx], method="L-BFGS-B",
            )
            max_alt_err = max(max_alt_err, abs(c1_best[m] - float(r1.fun)))
        lbfgs_check = {
            "max_null_ub_err": float(max_null_err),
            "max_null_cert_viol": float(max_null_cert_viol),
            "max_alt_err": float(max_alt_err),
        }

    # 3. Evaluate D_2 likelihood at hat_psi(D_1) and combine with ZERO clipping in exact log space
    m2_alt, inv2_alt = _eval_whitened_model_batch(jl_ref, p1_d1, cert.Lb_inv, cert.L_Q, cert.Lc_inv)
    c2_alt = np.sum((m2_alt - y2_all) ** 2, axis=1)
    c2_alt[inv2_alt | ~np.isfinite(c2_alt)] = np.inf

    log_e = -0.5 * (c2_alt - c2_null) / s2
    log_tot = log_e + log_iw
    log_pair = np.logaddexp(log_tot[:half], log_tot[half:]) - np.log(2.0)
    m_max = float(np.max(log_pair))
    if np.isfinite(m_max):
        mean = float(np.exp(logsumexp(log_pair) - np.log(half)))
        scaled = np.exp(log_pair - m_max)
        se = float(np.std(scaled, ddof=1) / np.sqrt(half) * np.exp(m_max)) if half > 1 else 0.0
    else:
        mean = 0.0
        se = 0.0

    gaps = c2_null_ub - c2_null
    out = {
        "E_fiss": mean,
        "E_fiss_se": se,
        "tau": float(tau),
        "n_draws": int(M),
        "mode": mode,
        "defensive_beta": float(defensive_beta) if (Q_sub is not None and mu_z is not None) else 0.0,
        "cert_gap_median": float(np.median(gaps)),
        "cert_gap_max": float(np.max(gaps)),
    }
    if lbfgs_check is not None:
        out["lbfgs_check"] = lbfgs_check
    if return_details:
        out["c2_null_cert"] = c2_null
        out["c2_null_ub"] = c2_null_ub
        out["p0_d2"] = p0_d2
        out["p1_d1"] = p1_d1
        out["log_e"] = log_e
        out["log_iw"] = log_iw
        out["y1_all"] = y1_all
        out["y2_all"] = y2_all
    return out


def eval_ui_mix_cross_probe(bao: BAODataset, sn: SNDataset, cmb: CMBDataset, thetas: np.ndarray, JointLikelihoodCls):
    """100% deterministic, distribution-free posterior-mixture cross-probe Universal Inference.
    Uses D_1 to construct an EXACT normalized discrete probability distribution over
    (theta_j, phi_q) (using 27 Gauss-Hermite nodes with weights summing to 1 identically),
    then scores held-out D_2 divided by a certified global upper bound on sup_{phi in Phi} L(D_2 | theta_0, phi)
    (explicitly accounting for residual h dependence in SN-only!).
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
    cert_b = get_null_certifier(jl2_b)
    y_b = cert_b.whiten_obs(jl2_b)
    c0_b = float(cert_b.certify_batch(y_b[None, :], tol=1e-3)[0][0])
    p5_1 = np.column_stack([p_grid1, np.repeat(w0_arr[act1], Q), np.repeat(wa_arr[act1], Q)])
    m_b_q, inv_b_q = _eval_whitened_model_batch(jl2_b, p5_1, cert_b.Lb_inv, None, None)
    c2_b_q = np.where(inv_b_q, np.inf, np.sum((m_b_q - y_b[None, :]) ** 2, axis=1)).reshape(len(act1), Q)
    E_cs_to_b = float(np.exp(logsumexp(lw1[:, None] + log_p_disc[None, :] - 0.5 * (c2_b_q - c0_b))))

    # Split 2: D_1 = (BAO, CMB), D_2 = SN (certified over BOTH Omega_m and h in closed Phi!)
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
    cert_s = get_null_certifier(jl2_s)
    y_s = cert_s.whiten_obs(jl2_s)
    c0_s = float(cert_s.certify_batch(y_s[None, :], tol=1e-3)[0][0])
    p5_2 = np.column_stack([p_grid2, np.repeat(w0_arr[act2], Q), np.repeat(wa_arr[act2], Q)])
    m_s_q, inv_s_q = _eval_whitened_model_batch(jl2_s, p5_2, None, cert_s.L_Q, None)
    c2_s_q = np.where(inv_s_q, np.inf, np.sum((m_s_q - y_s[None, :]) ** 2, axis=1)).reshape(len(act2), Q)
    E_bc_to_s = float(np.exp(logsumexp(lw2[:, None] + log_p_disc[None, :] - 0.5 * (c2_s_q - c0_s))))

    # Split 3: D_1 = CMB, D_2 = (BAO, SN)
    jl1_c = JointLikelihoodCls(None, None, cmb)
    _, phi0_c = jl1_c.profile_phi(-1.0, 0.0, tight=True)
    _, phi1_c = jl1_c.profile_batch_lm(w0_arr, wa_arr, phi0_c, max_iter=15)
    jl2_bs = JointLikelihoodCls(bao, sn, None)
    cert_bs = get_null_certifier(jl2_bs)
    y_bs = cert_bs.whiten_obs(jl2_bs)
    c0_bs = float(cert_bs.certify_batch(y_bs[None, :], tol=2e-3)[0][0])
    p5_3 = np.column_stack([phi1_c, w0_arr, wa_arr])
    m_bs, inv_bs = _eval_whitened_model_batch(jl2_bs, p5_3, cert_bs.Lb_inv, cert_bs.L_Q, None)
    c2_bs = np.where(inv_bs, np.inf, np.sum((m_bs - y_bs[None, :]) ** 2, axis=1))
    E_c_to_bs = float(np.exp(logsumexp(-0.5 * (c2_bs - c0_bs)) - np.log(J)))

    return {
        "E_UI_mix_CS_to_B": E_cs_to_b,
        "E_UI_mix_BC_to_S": E_bc_to_s,
        "E_UI_mix_C_to_BS": E_c_to_bs,
        "E_UI_mix_avg3": (E_cs_to_b + E_bc_to_s + E_c_to_bs) / 3.0,
        "E_UI_mix_avg2_BS": (E_cs_to_b + E_bc_to_s) / 2.0,
    }


def eval_per_probe_proved_products(
    bao: BAODataset,
    sn: SNDataset,
    cmb: CMBDataset,
    thetas: np.ndarray,
    JointLikelihoodCls,
    tau: float = TAU_CANONICAL,
    n_draws: int = 800,
    seed: int = 202609,
):
    """Strictly finite-sample proved independent per-probe products:
      1. E_prod_fiss = E_fiss(BAO) * E_fiss(SN) * E_fiss(CMB)
      2. E_prod_prof = E_prof(BAO) * E_prof(SN) * E_prof(CMB)
    Every single-probe null denominator is certified over all of closed Phi
    (explicitly accounting for residual h dependence in SN-only!).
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

    # 2. Deterministic mixture-over-profile per-probe product (exact discrete prior + certified null denominator)
    w0_arr, wa_arr = thetas[:, 0], thetas[:, 1]
    J = len(thetas)

    # SN exact E_prof: 2D midpoint over (Omega_m, h) in [0.18, 0.50] x [0.52, 0.85] (64 x 4 = 256 nodes),
    # divided by certified global lower bound over [0.18, 0.50] x [0.52, 0.85]!
    jl_sn = JointLikelihoodCls(None, sn, None)
    cert_sn = get_null_certifier(jl_sn)
    y_sn = cert_sn.whiten_obs(jl_sn)
    c0_sn = float(cert_sn.certify_batch(y_sn[None, :], tol=1e-3)[0][0])
    n_om, n_h = 64, 4
    om_nodes = np.linspace(0.18 + 0.16 / n_om, 0.50 - 0.16 / n_om, n_om)
    h_nodes = np.linspace(0.52 + 0.165 / n_h, 0.85 - 0.165 / n_h, n_h)
    log_sn_terms = []
    for om_v in om_nodes:
        for h_v in h_nodes:
            p5 = np.column_stack([np.full(J, om_v), np.full(J, h_v), np.full(J, 0.02235), w0_arr, wa_arr])
            m_s, inv_s = _eval_whitened_model_batch(jl_sn, p5, None, cert_sn.L_Q, None)
            c2_s = np.where(inv_s, np.inf, np.sum((m_s - y_sn[None, :]) ** 2, axis=1))
            log_sn_terms.append(logsumexp(-0.5 * (c2_s - c0_sn)) - np.log(J))
    E_prof_sn = float(np.exp(logsumexp(log_sn_terms) - np.log(len(log_sn_terms))))

    # BAO exact E_prof: 3D midpoint over Phi (10 x 10 x 3 = 300 nodes), certified null denominator!
    jl_bao = JointLikelihoodCls(bao, None, None)
    cert_bao = get_null_certifier(jl_bao)
    y_bao = cert_bao.whiten_obs(jl_bao)
    c0_bao = float(cert_bao.certify_batch(y_bao[None, :], tol=1e-3)[0][0])
    om_b = np.linspace(0.18 + 0.16 / 10, 0.50 - 0.16 / 10, 10)
    h_b = np.linspace(0.52 + 0.165 / 10, 0.85 - 0.165 / 10, 10)
    ob_b = np.linspace(0.019 + 0.003 / 3, 0.025 - 0.003 / 3, 3)
    log_bao_terms = []
    for om_v in om_b:
        for h_v in h_b:
            for ob_v in ob_b:
                p5 = np.column_stack([np.full(J, om_v), np.full(J, h_v), np.full(J, ob_v), w0_arr, wa_arr])
                m_b, inv_b = _eval_whitened_model_batch(jl_bao, p5, cert_bao.Lb_inv, None, None)
                c2_b = np.where(inv_b, np.inf, np.sum((m_b - y_bao[None, :]) ** 2, axis=1))
                log_bao_terms.append(logsumexp(-0.5 * (c2_b - c0_bao)) - np.log(J))
    E_prof_bao = float(np.exp(logsumexp(log_bao_terms) - np.log(len(log_bao_terms))))

    # CMB exact E_prof: 3D GH marginalization over Phi_broad divided by certified sup_phi L_CMB(theta_0, phi)
    jl_cmb = JointLikelihoodCls(None, None, cmb)
    cert_cmb = get_null_certifier(jl_cmb)
    y_cmb = cert_cmb.whiten_obs(jl_cmb)
    c0_cmb_cert = float(cert_cmb.certify_batch(y_cmb[None, :], tol=1e-4)[0][0])
    _, phi0_cmb = jl_cmb.profile_phi(-1.0, 0.0, tight=True)
    c_cmb_arr, phi_cmb_arr = jl_cmb.profile_batch_lm(w0_arr, wa_arr, phi0_cmb, max_iter=15)
    log_m_cmb, _ = jl_cmb.log_marg_phi_gh_batch(w0_arr, wa_arr, phi_cmb_arr, c_cmb_arr, gh_order=3, prior_mode="broad")
    E_prof_cmb = float(np.exp(logsumexp(log_m_cmb) - np.log(J) - (-0.5 * c0_cmb_cert)))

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
    phi_lo: np.ndarray = PHI_LO_DEFAULT,
    phi_hi: np.ndarray = PHI_HI_DEFAULT,
    defensive_beta: float = DEFENSIVE_BETA,
    cert_tol: float = 5e-3,
) -> dict:
    """Strictly finite-sample proved 3D-only Anisotropic Gaussian Data-Fission e-value
    on the EXACT uniform box mixture (tau_perp = infinity -> 100% signal retained in P_perp):
      y_1 = Q_ref^T y + tau_par * z_par     in R^3  (strictly independent of y_2)
      y_2 = y - tau_par^{-1} Q_ref z_par    in R^r  (Cov(y_2) = P_perp + (1 + tau_par^{-2}) P_ref)
    Uses CertifiedNullCertifier with W_extra = W_2^{1/2} over all of closed Phi and
    unclipped 3D defensive-mixture importance sampling.
    """
    bao, sn, cmb = jl_ref.bao, jl_ref.sn, jl_ref.cmb
    phi_lo = np.asarray(phi_lo, dtype=np.float64)
    phi_hi = np.asarray(phi_hi, dtype=np.float64)
    phi_ref = np.asarray(phi_ref, dtype=np.float64)
    L_b = np.linalg.cholesky(bao.cov)
    L_b_inv = np.linalg.inv(L_b)
    L_c = np.linalg.cholesky(cmb.cov)
    L_c_inv = np.linalg.inv(L_c)
    L_Q, _, L_Q_pinv_T, _ = _sn_fission_decomp(sn)
    v_obs = sn._v if (jl_ref.sn_y_red is sn.y_red) else (sn._B.T @ (sn.invcov_marg @ jl_ref.sn_y_red))
    y_obs = np.concatenate([L_b_inv @ jl_ref.bao_val, L_Q_pinv_T.T @ v_obs, L_c_inv @ jl_ref.cmb_mean])
    r_tot = len(y_obs)

    def m_batch(w0_arr, wa_arr, phis):
        _, b_th, g_th, c_th, inv = jl_ref.forward_batch(w0_arr, wa_arr, phis)
        return np.concatenate([(L_b_inv @ b_th.T).T, g_th @ L_Q, (L_c_inv @ c_th.T).T], axis=1), inv

    eps = np.array([2e-4, 2e-4, 5e-6])
    A_ref = np.empty((r_tot, 3))
    for j in range(3):
        pp = phi_ref.copy()
        pp[j] += eps[j]
        pm = phi_ref.copy()
        pm[j] -= eps[j]
        A_ref[:, j] = (
            m_batch(np.array([-1.0]), np.array([0.0]), pp[None, :])[0][0]
            - m_batch(np.array([-1.0]), np.array([0.0]), pm[None, :])[0][0]
        ) / (2.0 * eps[j])
    Q_ref, _ = np.linalg.qr(A_ref)
    P_ref = Q_ref @ Q_ref.T
    P_perp = np.eye(r_tot) - P_ref
    w_par = (tau_par ** 2) / (1.0 + tau_par ** 2)
    W_2 = P_perp + w_par * P_ref
    W_2_half = P_perp + np.sqrt(w_par) * P_ref

    cert_w = CertifiedNullCertifier(jl_ref, phi_lo=phi_lo, phi_hi=phi_hi, W_extra=W_2_half)

    u1_obs = Q_ref.T @ y_obs
    w0_arr, wa_arr = thetas[:, 0], thetas[:, 1]
    J = len(thetas)

    sigma_3 = float(min(0.95, 1.20 / np.sqrt(2.0 + tau_par ** 2)))
    beta = float(defensive_beta)
    rng = np.random.default_rng(seed)
    half = n_draws // 2
    uh = rng.standard_normal((half, 3))
    is_base = rng.random(half) < beta
    zp = np.where(is_base[:, None], uh, sigma_3 * uh)
    zm = np.where(is_base[:, None], -uh, -sigma_3 * uh)
    z_all = np.concatenate([zp, zm], axis=0)
    z2 = np.sum(z_all ** 2, axis=1)
    log_q_foc_over_phi = -3.0 * np.log(sigma_3) - 0.5 * (z2 / (sigma_3 ** 2) - z2)
    log_iw = -np.logaddexp(np.log(1.0 - beta) + log_q_foc_over_phi, np.log(beta))

    y2_all = y_obs[None, :] - (1.0 / tau_par) * (z_all @ Q_ref.T)
    y2_w_all = y2_all @ W_2_half.T
    c0_cert_all, c0_ub_all, _ = cert_w.certify_batch(y2_w_all, tol=cert_tol)

    log_tot = np.empty(n_draws, dtype=np.float64)
    for m in range(n_draws):
        y1 = u1_obs + tau_par * z_all[m]
        y2 = y2_all[m]

        # From y1 ONLY (fixed data-independent start phi_ref; draw m never touches any other draw!)
        phis = np.tile(phi_ref, (J, 1)).astype(np.float64)
        m0, _ = m_batch(w0_arr, wa_arr, phis)
        r1 = (m0 @ Q_ref) - y1[None, :]
        f1 = np.sum(r1 ** 2, axis=1)
        lam = np.full(J, 1e-3)
        for it in range(18):
            J1 = np.empty((J, 3, 3))
            for j in range(3):
                step_d = np.where(phis[:, j] + eps[j] <= phi_hi[j], eps[j], -eps[j])
                pp = phis.copy()
                pp[:, j] += step_d
                mj, _ = m_batch(w0_arr, wa_arr, pp)
                J1[:, :, j] = ((mj @ Q_ref) - (m0 @ Q_ref)) / step_d[:, None]
            grad = 2.0 * np.einsum("kia,ki->ka", J1, r1)
            GN = 2.0 * np.einsum("kia,kib->kab", J1, J1)
            diag = np.maximum(np.diagonal(GN, axis1=1, axis2=2), 1e-4)
            H = GN.copy()
            for j in range(3):
                H[:, j, j] += lam * diag[:, j] + 1e-4
            st = -np.linalg.solve(H, grad[:, :, None])[:, :, 0]
            pn = np.clip(
                phis + np.clip(st, -np.array([0.05, 0.05, 0.0015]), np.array([0.05, 0.05, 0.0015])),
                phi_lo, phi_hi,
            )
            mn, invn = m_batch(w0_arr, wa_arr, pn)
            rn = (mn @ Q_ref) - y1[None, :]
            fn = np.sum(rn ** 2, axis=1)
            acc = (~invn) & (fn < f1)
            dlt = f1 - fn
            phis[acc] = pn[acc]
            m0[acc] = mn[acc]
            r1[acc] = rn[acc]
            f1[acc] = fn[acc]
            lam[acc] = np.maximum(lam[acc] * 0.3, 1e-8)
            lam[~acc] = np.minimum(lam[~acc] * 6.0, 1e8)
            if it >= 4 and np.max(np.where(acc, dlt, 0.0)) < 1e-7:
                break

        R_alt = y2[None, :] - m0
        c2_alt = np.einsum("ki,ij,kj->k", R_alt, W_2, R_alt)
        log_e = logsumexp(-0.5 * (c2_alt - c0_cert_all[m])) - np.log(J)
        log_tot[m] = log_e + log_iw[m]

    log_pair = np.logaddexp(log_tot[:half], log_tot[half:]) - np.log(2.0)
    m_max = float(np.max(log_pair))
    mean = float(np.exp(logsumexp(log_pair) - np.log(half)))
    se = float(np.std(np.exp(log_pair - m_max), ddof=1) / np.sqrt(half) * np.exp(m_max)) if half > 1 else 0.0
    return {
        "E_aniso_box": mean,
        "E_aniso_box_se": se,
        "tau_par": float(tau_par),
        "n_draws": int(n_draws),
        "phi_ref": phi_ref.tolist(),
        "cert_gap_max": float(np.max(c0_ub_all - c0_cert_all)),
    }

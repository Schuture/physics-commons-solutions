"""PC-003792: 2LPT nonlinear collapse threshold, abundance, and spin in early MD.

Addresses the open nonlinear-dynamics gap explicitly named in Ye et al. (2025,
arXiv:2508.10070 Sec. VI) and contextualized against Yoo et al. (2026,
arXiv:2609.14218) and Escriva & Yoo (2025, arXiv:2410.03452). Scoped strictly
as `partial` relative to full 3+1D GR.

Key components:
  1. Exact 1LPT benchmarks: Doroshkevich (1609.01588), Ye+25 (2508.10070)
     monochromatic gamma=1 (Tables 4-5) & broad-spectrum gamma=0.99, 0.80, 0.70
     (Tables 1-3), plus Harada+17 (1707.03595) Eq. (60).
  2. Convergent two-regime lambda_3-tail analysis of Eq. (40) of 2508.10070:
     shows explicitly that at any fixed sigma_h* > 0 the integral converges
     absolutely as lambda_3 -> 0+ (turning over at lambda_3 ~ O(sigma_h*^2) and
     falling as lambda_3^(+3/2)), while an intermediate flat plateau across
     sigma_h*^2 << lambda_3 << lambda_2 produces finite ln(1/sigma_h*) growth
     in the uncut integral for broad spectra (gamma < 1).
  3. Exact 3D FFT Hoffman-Ribak 2LPT 9D peak-theory comparison vs 1LPT on BOTH
     (a) the full uncut domain lambda_3 in (0, inf) via converged log-stratified
     sampling with exact bottom power-law cap, and (b) the compact-peak
     subpopulation lambda_3 >= 0.10 (where the local quadratic peak expansion
     remains within A_3 = sqrt(2 nu / l3) q0* ~ O(7 q0*)), across
     gamma = 0.9891, 0.8002, 0.7058, and 0.6378:
       - abundance beta(sigma_h*) & beta_2LPT/beta_1LPT,
       - collapse spin <a_tilde(t_c)>_BH and a tentative truncated-2LPT
         turnaround diagnostic <a_tilde(t_ta)>_BH,
       - direct 3D CM-subtracted volume-integrated HR spin diagnostics.
  4. Triaxial collapse threshold mu_th(e, p) for the Yoo+26 Eq. (5.1) profile
     family with matched eigenframe pairing between M1 and M2: 1LPT (exact
     Eq. 5.15), 3D FFT 2LPT, and Bond-Myers (1996) ellipsoidal ODEs.

Usage (1 CPU core, <1 GB RAM, ~6-8 min):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -u submission/solve_pc003792.py
"""
import os, json, time, csv
from math import gamma as math_gamma
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numpy as np
from scipy.special import ellipe
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from lpt_peak_core import (
    peak_Q3,
    peak_prefactor_sphere,
    build_M1_from_params,
    tensor_to_5,
    five_to_traceless_3x3,
    hoop_check_from_T,
    HR2LPTBasis,
    alpha_ellip_vec,
    bond_myers_collapse,
)

HERE = os.path.dirname(os.path.abspath(__file__))


def spin_mag_from_T(s, T_s, M1, M2, l1, l2, l3, nu, sigma_h_star):
    """Dimensionless spin |a_tilde(s)| = |S(s)| / M^2 for quadratic 1LPT/2LPT trajectory.

    Matches Ye et al. (2025, arXiv:2508.10070) Eq. (46) identically when M2 = 0.
    """
    Vdot = M1 + 2.0 * s[..., None, None] * M2
    invL = np.stack([1.0 / l1, 1.0 / l2, 1.0 / l3], axis=-1)
    A = np.einsum("...kl,...l,...jl->...kj", Vdot, invL, T_s)
    c0 = A[..., 2, 1] - A[..., 1, 2]
    c1 = A[..., 0, 2] - A[..., 2, 0]
    c2 = A[..., 1, 0] - A[..., 0, 1]
    cmag = np.sqrt(c0 * c0 + c1 * c1 + c2 * c2)
    pref = 0.8 * np.sqrt((s**3) / sigma_h_star) * np.sqrt(l1 * l2 * l3 / (8.0 * nu))
    return pref * cmag


def _smallest_eig_and_dtbar_de(e5):
    E = five_to_traceless_3x3(e5)
    evals, evecs = np.linalg.eigh(E)
    tbar = -evals[..., 0]
    v0 = evecs[..., :, 0]
    dt_de = np.stack([
        -(v0[..., 0] ** 2 - v0[..., 2] ** 2),
        -(v0[..., 0] ** 2 - 2.0 * v0[..., 1] ** 2 + v0[..., 2] ** 2) / 3.0,
        2.0 * v0[..., 1] * v0[..., 2],
        2.0 * v0[..., 0] * v0[..., 2],
        2.0 * v0[..., 0] * v0[..., 1],
    ], axis=-1)
    return tbar, dt_de, E


def _eval_M2_total(nu, l1, l2, l3, theta, B_mm, L_r=None, R_r=None):
    C9 = np.stack([
        nu, -l1, -l2, -l3,
        theta[..., 0], theta[..., 1],
        -theta[..., 4], -theta[..., 3], -theta[..., 2],
    ], axis=-1)
    v6 = np.einsum("na,nb,abm->nm", C9, C9, B_mm)
    if L_r is not None:
        v6 = v6 + 2.0 * np.einsum("na,nam->nm", C9, L_r) + R_r
    M = np.empty((len(nu), 3, 3), dtype=float)
    M[..., 0, 0] = v6[..., 0]
    M[..., 1, 1] = v6[..., 1]
    M[..., 2, 2] = v6[..., 2]
    M[..., 1, 2] = M[..., 2, 1] = v6[..., 3]
    M[..., 0, 2] = M[..., 2, 0] = v6[..., 4]
    M[..., 0, 1] = M[..., 1, 0] = v6[..., 5]
    return M


_C_IDX = np.array([4, 5, 8, 7, 6])
_C_SGN = np.array([1.0, 1.0, -1.0, -1.0, -1.0])
_P56 = np.array([
    [0.5, 0.0, -0.5, 0.0, 0.0, 0.0],
    [0.5, -1.0, 0.5, 0.0, 0.0, 0.0],
    [0.0, 0.0, 0.0, -1.0, 0.0, 0.0],
    [0.0, 0.0, 0.0, 0.0, -1.0, 0.0],
    [0.0, 0.0, 0.0, 0.0, 0.0, -1.0],
], dtype=float)
_T16 = np.array([1.0, 1.0, 1.0, 0.0, 0.0, 0.0], dtype=float)


def _solve_theta_newton(nu, l1, l2, l3, e5, tbar, use_2lpt, B_mm, L_r=None, R_r=None, n_iter=6):
    """Exact Newton solve of g(theta, e5) = sc*theta + sc^2*m2(theta) + e5 = 0 with analytic Jacobian."""
    N = len(nu)
    if not use_2lpt:
        s_c = np.maximum(3.0 * (1.0 - tbar) / nu, 1e-12)
        theta = -e5 / s_c[:, None]
        M2 = np.zeros((N, 3, 3), dtype=float)
        _, dt_de, _ = _smallest_eig_and_dtbar_de(e5)
        dg_dt = (-3.0 / nu)[:, None] * theta
        fac = np.abs(1.0 + np.sum(dg_dt * dt_de, axis=-1))
        jac = fac * (s_c ** (-5))
        return theta, s_c, M2, jac, np.ones(N, dtype=bool)

    B_tl = np.einsum("ij,abj->abi", _P56, B_mm)
    B_tr = np.einsum("j,abj->ab", _T16, B_mm)
    if L_r is not None:
        L_tl = np.einsum("ij,naj->nai", _P56, L_r)
        L_tr = np.einsum("j,naj->na", _T16, L_r)
        R_tl = R_r @ _P56.T
        R_tr = R_r @ _T16
    rhs_tr = 3.0 * (1.0 - tbar)

    def eval_all(th_in, with_jac=False):
        C9 = np.stack([
            nu, -l1, -l2, -l3,
            th_in[..., 0], th_in[..., 1],
            -th_in[..., 4], -th_in[..., 3], -th_in[..., 2],
        ], axis=-1)
        trM2 = np.einsum("na,nb,ab->n", C9, C9, B_tr)
        m2_5 = np.einsum("na,nb,abk->nk", C9, C9, B_tl)
        if L_r is not None:
            trM2 = trM2 + 2.0 * np.einsum("na,na->n", C9, L_tr) + R_tr
            m2_5 = m2_5 + 2.0 * np.einsum("na,nak->nk", C9, L_tl) + R_tl
        disc = nu * nu + 4.0 * rhs_tr * trM2
        safe_tr = np.where(np.abs(trM2) > 1e-10, trM2, 1.0)
        sc = np.where(
            np.abs(trM2) > 1e-10,
            np.where(disc > 0.0, (-nu + np.sqrt(np.maximum(disc, 0.0))) / (2.0 * safe_tr), np.nan),
            rhs_tr / nu,
        )
        g = sc[:, None] * th_in + (sc[:, None] ** 2) * m2_5 + e5
        if not with_jac:
            return sc, g, m2_5
        dtr_dC = 2.0 * np.einsum("cb,nb->nc", B_tr, C9)
        dm5_dC = 2.0 * np.einsum("cbk,nb->nck", B_tl, C9)
        if L_r is not None:
            dtr_dC = dtr_dC + 2.0 * L_tr
            dm5_dC = dm5_dC + 2.0 * L_tl
        dtr_dth = dtr_dC[:, _C_IDX] * _C_SGN[None, :]
        dm5_dth = dm5_dC[:, _C_IDX, :] * _C_SGN[None, :, None]
        denom_sc = np.where(np.abs(nu + 2.0 * sc * trM2) > 1e-12, nu + 2.0 * sc * trM2, 1.0)
        dsc_dth = -(sc[:, None] ** 2) * dtr_dth / denom_sc[:, None]
        dsc_dtbar = -3.0 / denom_sc
        Jg = (
            sc[:, None, None] * np.eye(5)[None, :, :]
            + (sc[:, None, None] ** 2) * np.swapaxes(dm5_dth, 1, 2)
            + (th_in + 2.0 * sc[:, None] * m2_5)[:, :, None] * dsc_dth[:, None, :]
        )
        dg_dt = (th_in + 2.0 * sc[:, None] * m2_5) * dsc_dtbar[:, None]
        return sc, g, m2_5, Jg, dg_dt

    theta = np.zeros((N, 5), dtype=float)
    s0, _, m2_0 = eval_all(theta, with_jac=False)
    valid = np.isfinite(s0) & (s0 > 0.0)
    s0_safe = np.where(valid, s0, 1.0)
    theta = np.where(valid[:, None], -e5 / s0_safe[:, None] - s0_safe[:, None] * m2_0, 0.0)

    for _ in range(n_iter):
        sc, g, _, Jg, _ = eval_all(theta, with_jac=True)
        ok = valid & np.isfinite(sc) & (sc > 0.0)
        if np.any(ok):
            dth = -np.linalg.solve(Jg[ok], g[ok, :, None])[..., 0]
            sn = np.linalg.norm(dth, axis=-1, keepdims=True)
            theta[ok] += dth * np.minimum(1.0, 0.5 / np.maximum(sn, 1e-30))

    sc, g, _, Jg, dg_dt = eval_all(theta, with_jac=True)
    res = np.linalg.norm(g, axis=-1)
    valid = valid & np.isfinite(sc) & (sc > 0.0) & (res < 1e-6)
    _, dt_de, _ = _smallest_eig_and_dtbar_de(e5)
    det_Je = np.abs(1.0 + np.sum(dg_dt * dt_de, axis=-1))
    jac = np.zeros(N, dtype=float)
    if np.any(valid):
        det_Jg = np.abs(np.linalg.det(Jg[valid]))
        jac[valid] = np.where(det_Jg > 1e-18, det_Je[valid] / np.maximum(det_Jg, 1e-18), 0.0)
    M2 = _eval_M2_total(nu, l1, l2, l3, theta, B_mm, L_r=L_r, R_r=R_r)
    return theta, sc, M2, jac, valid


def _gpdf(x, th, a):
    return (x ** (a - 1.0)) * np.exp(-x / th) / ((th ** a) * math_gamma(a))


def _eval_l3_stratum(gamma, sigma_h_star, mode, l3_a, l3_b, N_mc, use_2lpt, hr_basis,
                     res_pool, seed, adapt_iters=2, hist_edges=None):
    """Evaluate a single lambda_3 stratum of the 9D peak-theory integral.

    Modes:
      'narrow': l3 in (0, inf) via Gamma(2.5, th_w) with conditional nu | x for gamma > 0.90;
                also returns the l3 >= 0.10 subset from the same samples.
      'top'   : l3 in [l3_a, inf) via l3 = l3_a + Gamma(1.5, th_w), u,v ~ Gamma(2.0).
      'log'   : l3 in [l3_a, l3_b] log-uniform, u ~ Gamma(1.5), v ~ Gamma(1.0) (bounded weights!).
      'cap'   : l3 in (0, l3_b] via p(l3) = 1.5 * l3^(1/2) / l3_b^(3/2) matching the l3^(+3/2) decay.
    """
    rng = np.random.default_rng(seed)
    om = 1.0 - gamma * gamma
    sig_g = np.sqrt(om)
    pref = peak_prefactor_sphere(gamma)

    use_cond_nu = (mode == "narrow")
    a_u = 2.0 if mode in ("narrow", "top") else 1.5
    a_v = 2.0 if mode in ("narrow", "top") else 1.0

    th_nu = 0.85
    th_u = min(0.40, max(0.03, 0.75 * sig_g))
    th_v = min(0.40, max(0.03, 0.75 * sig_g))
    th_w = 0.35 if mode == "narrow" else 0.30
    nu_bias = 0.15
    sig_nu = 1.4 * sig_g
    sig_e = np.array([0.75, 0.75, 0.75, 0.75, 0.75], dtype=float)

    B_mm = hr_basis.B_mm if (use_2lpt and hr_basis is not None) else None
    use_res = use_2lpt and (res_pool is not None)
    if use_res:
        L_pool, R_pool = res_pool
        n_pool = len(R_pool)

    def draw(n, th_nu, th_u, th_v, th_w, nu_bias, sig_nu, sig_e):
        u = rng.gamma(a_u, th_u, size=n)
        v = rng.gamma(a_v, th_v, size=n)
        if mode == "narrow":
            dw = rng.gamma(2.5, th_w, size=n)
            l3 = dw
            p_l3 = _gpdf(dw, th_w, 2.5)
        elif mode == "top":
            dw = rng.gamma(1.5, th_w, size=n)
            l3 = l3_a + dw
            p_l3 = _gpdf(dw, th_w, 1.5)
        elif mode == "log":
            l3 = np.exp(rng.uniform(np.log(l3_a), np.log(l3_b), size=n))
            p_l3 = 1.0 / (l3 * np.log(l3_b / l3_a))
            dw = l3
        elif mode == "cap":
            u_c = rng.uniform(1e-12, 1.0, size=n)
            l3 = l3_b * (u_c ** (2.0 / 3.0))
            p_l3 = 1.5 * np.sqrt(l3) / (l3_b ** 1.5)
            dw = l3
        else:
            raise ValueError(mode)

        l2 = v + l3
        l1 = u + v + l3
        x = l1 + l2 + l3

        if use_cond_nu:
            mu_nu = gamma * x + nu_bias
            z_raw = mu_nu + sig_nu * rng.normal(size=n)
            ok_nu = z_raw > 1e-4
            nu = np.where(ok_nu, z_raw, 1.0)
            p_nu = np.exp(-0.5 * ((nu - mu_nu) / sig_nu) ** 2) / (np.sqrt(2.0 * np.pi) * sig_nu)
        else:
            nu = rng.gamma(3.0, th_nu, size=n)
            ok_nu = np.ones(n, dtype=bool)
            p_nu = _gpdf(nu, th_nu, 3.0)

        x_th0 = (nu * nu) * sigma_h_star / np.sqrt(l1 * l2 * l3)
        if mode == "narrow":
            y = 0.5 * (l1 - l3)
            z = 0.5 * (l1 - 2.0 * l2 + l3)
            s_11 = np.sqrt(l1) * x_th0
            s_22 = np.sqrt(l2) * x_th0
            s_33 = np.sqrt(l3) * x_th0
            sh_vec = np.stack([0.8 * s_11, 0.8 * s_22, 0.6 * s_33, 0.6 * s_33, 0.6 * s_22], axis=-1)
            f2_approx = 0.7554 if use_2lpt else 1.0
            s0 = (3.0 * f2_approx / nu)[:, None]
            sg_vec = s0 * np.array([[np.sqrt(om / 15.0), np.sqrt(om / 5.0),
                                     np.sqrt(om / 15.0), np.sqrt(om / 15.0), np.sqrt(om / 15.0)]])
            mu_g = -s0 * np.stack([y * gamma, z * gamma, np.zeros(n), np.zeros(n), np.zeros(n)], axis=-1)
            vh = (1.2 * sh_vec) ** 2
            vg = (1.3 * sg_vec) ** 2
            var_eff = 1.0 / (1.0 / np.maximum(vh, 1e-300) + 1.0 / np.maximum(vg, 1e-300))
            s_vec = np.sqrt(var_eff)
            mu_e5 = var_eff * (mu_g / np.maximum(vg, 1e-300))
            e_rel = rng.normal(0.0, 1.0, size=(n, 5)) * sig_e[None, :]
            e5 = mu_e5 + e_rel * s_vec
        else:
            s_11 = np.minimum(1.2, np.sqrt(l1) * x_th0)
            s_22 = np.minimum(1.2, np.sqrt(l2) * x_th0)
            s_33 = np.minimum(1.2, np.sqrt(l3) * x_th0)
            s_vec = np.stack([0.8 * s_11, 0.8 * s_22, 0.6 * s_33, 0.6 * s_33, 0.6 * s_22], axis=-1)
            e_rel = rng.normal(0.0, 1.0, size=(n, 5)) * sig_e[None, :]
            e5 = e_rel * s_vec
            if mode in ("log", "cap"):
                c_shift = 1.0 - np.sqrt(l3 / l1)
                e5[:, 1] = e5[:, 1] + c_shift * e5[:, 0]

        p_prop = (
            _gpdf(u, th_u, a_u) * _gpdf(v, th_v, a_v) * p_l3 * p_nu
            * np.prod(
                np.exp(-0.5 * (e_rel / sig_e[None, :]) ** 2) / (np.sqrt(2.0 * np.pi) * sig_e[None, :]),
                axis=-1,
            )
            / np.prod(s_vec, axis=-1)
        )
        tbar, _, E_tl = _smallest_eig_and_dtbar_de(e5)
        ok_t = ok_nu & (tbar < 0.998)
        L_r = R_r = None
        if use_res:
            idx_r = rng.integers(0, n_pool, size=n)
            L_r = L_pool[idx_r]
            R_r = R_pool[idx_r]
        theta, sc, M2, jac, ok_n = _solve_theta_newton(
            nu, l1, l2, l3, e5, tbar, use_2lpt, B_mm, L_r=L_r, R_r=R_r, n_iter=7
        )
        valid = ok_t & ok_n & (jac > 0.0) & np.isfinite(jac)
        T_sc = tbar[:, None, None] * np.eye(3)[None, :, :] + E_tl
        _, _, pass_hoop, _ = hoop_check_from_T(T_sc, l1, l2, l3, nu, np.where(valid, sc, 1.0), sigma_h_star)
        keep = valid & pass_hoop
        Q3 = peak_Q3(nu, l1, l2, l3, theta[:, 0], theta[:, 1], theta[:, 2], theta[:, 3], theta[:, 4], gamma)
        vdm = l1 * l2 * l3 * u * v * (u + v)
        mass_fac = ((2.0 * nu) ** 1.5) / np.sqrt(l1 * l2 * l3)
        wt_n = np.where(keep, pref * np.exp(-0.5 * Q3) * vdm * jac / np.maximum(p_prop, 1e-300), 0.0)
        good = np.isfinite(wt_n) & (wt_n >= 0.0)
        wt_n = np.where(good, wt_n, 0.0)
        wt_b = wt_n * mass_fac
        keep = keep & good
        if np.any(keep):
            M1_k = build_M1_from_params(
                nu[keep], theta[keep, 0], theta[keep, 1], theta[keep, 2], theta[keep, 3], theta[keep, 4]
            )
            M2_k = M2[keep]
            sc_k = sc[keep]
            s_ta_k = 0.5 * sc_k
            T_ta_k = np.eye(3)[None, :, :] - s_ta_k[:, None, None] * M1_k - (s_ta_k[:, None, None] ** 2) * M2_k
            a_tc_k = spin_mag_from_T(sc_k, T_sc[keep], M1_k, M2_k, l1[keep], l2[keep], l3[keep], nu[keep], sigma_h_star)
            a_ta_k = spin_mag_from_T(s_ta_k, T_ta_k, M1_k, M2_k, l1[keep], l2[keep], l3[keep], nu[keep], sigma_h_star)
        else:
            a_tc_k = a_ta_k = np.array([])
        return dict(nu=nu, x=x, u=u, v=v, l3=l3, dw=dw, e_rel=e_rel, wt_n=wt_n, wt_b=wt_b,
                    keep=keep, a_tc=a_tc_k, a_ta=a_ta_k, sc=sc[keep] if np.any(keep) else np.array([]))

    n_ad = max(10000, N_mc // 3)
    for _ in range(adapt_iters):
        d = draw(n_ad, th_nu, th_u, th_v, th_w, nu_bias, sig_nu, sig_e)
        wb = d["wt_b"]
        sb = float(np.sum(wb))
        if sb > 0.0:
            th_u = float(np.clip(np.sum(wb * d["u"]) / (a_u * sb), 0.005, 1.5))
            th_v = float(np.clip(np.sum(wb * d["v"]) / (a_v * sb), 0.005, 1.5))
            if mode == "narrow":
                th_w = float(np.clip(np.sum(wb * d["dw"]) / (2.5 * sb), 0.02, 2.0))
                diff = d["nu"] - gamma * d["x"]
                nu_bias = float(np.clip(np.sum(wb * diff) / sb, -0.5, 2.5))
                sig_nu = float(np.clip(1.25 * np.sqrt(np.sum(wb * (diff - nu_bias) ** 2) / sb), 0.5 * sig_g, 2.0))
            else:
                th_nu = float(np.clip(np.sum(wb * d["nu"]) / (3.0 * sb), 0.15, 4.0))
                if mode == "top":
                    th_w = float(np.clip(np.sum(wb * d["dw"]) / (1.5 * sb), 0.02, 2.0))
            se_new = np.sqrt(np.pi / 2.0) * np.sum(wb[:, None] * np.abs(d["e_rel"]), axis=0) / sb
            sig_e = np.clip(se_new, 0.20, 3.5)

    d = draw(N_mc, th_nu, th_u, th_v, th_w, nu_bias, sig_nu, sig_e)

    def pack(mask_sub=None):
        if mask_sub is None:
            wn, wb, keep = d["wt_n"], d["wt_b"], d["keep"]
            a_tc, a_ta, sc_k = d["a_tc"], d["a_ta"], d["sc"]
        else:
            wn = np.where(mask_sub, d["wt_n"], 0.0)
            wb = np.where(mask_sub, d["wt_b"], 0.0)
            keep = d["keep"] & mask_sub
            sub_k = mask_sub[d["keep"]]
            a_tc, a_ta, sc_k = d["a_tc"][sub_k], d["a_ta"][sub_k], d["sc"][sub_k]

        n_bh = float(np.mean(wn))
        var_n = float(np.var(wn, ddof=1) / N_mc)
        beta = float(np.mean(wb))
        var_b = float(np.var(wb, ddof=1) / N_mc)
        wa_tc = np.zeros(N_mc)
        wa_ta = np.zeros(N_mc)
        wa_tc2 = np.zeros(N_mc)
        w_sc = np.zeros(N_mc)
        if np.any(keep):
            wa_tc[keep] = wn[keep] * a_tc
            wa_ta[keep] = wn[keep] * a_ta
            wa_tc2[keep] = wn[keep] * (a_tc ** 2)
            w_sc[keep] = wn[keep] * sc_k
        ess_b = float((wb.sum() ** 2) / np.sum(wb ** 2)) if wb.sum() > 0 else 0.0
        ess_n = float((wn.sum() ** 2) / np.sum(wn ** 2)) if wn.sum() > 0 else 0.0
        out = dict(
            n_bh=n_bh, var_n=var_n, beta=beta, var_b=var_b,
            aN_tc=float(np.mean(wa_tc)), var_atc=float(np.var(wa_tc, ddof=1) / N_mc),
            aN_ta=float(np.mean(wa_ta)), var_ata=float(np.var(wa_ta, ddof=1) / N_mc),
            a2N_tc=float(np.mean(wa_tc2)), scN=float(np.mean(w_sc)),
            ess_b=ess_b, ess_n=ess_n, n_acc=int(np.sum(keep)),
        )
        if hist_edges is not None:
            def mk_h(vals):
                if not np.any(keep):
                    return np.zeros(len(hist_edges) - 1, dtype=float)
                ws = wn[keep] / N_mc
                m = vals > 1e-7
                if not np.any(m):
                    return np.zeros(len(hist_edges) - 1, dtype=float)
                h, _ = np.histogram(np.log10(vals[m]), bins=hist_edges, weights=ws[m])
                return h
            out["_h_tc"] = mk_h(a_tc)
            out["_h_ta"] = mk_h(a_ta)
        return out

    res_all = pack(None)
    if mode == "narrow":
        res_all["_compact_sub"] = pack(d["l3"] >= 0.10)
    return res_all


def _aggregate_strata(plist, sigma_h_star, l3_min_label, hist_edges=None):
    n_bh = sum(p["n_bh"] for p in plist)
    var_n = sum(p["var_n"] for p in plist)
    beta = sum(p["beta"] for p in plist)
    var_b = sum(p["var_b"] for p in plist)
    aN_tc = sum(p["aN_tc"] for p in plist)
    var_atc = sum(p["var_atc"] for p in plist)
    aN_ta = sum(p["aN_ta"] for p in plist)
    a2N_tc = sum(p["a2N_tc"] for p in plist)
    scN = sum(p["scN"] for p in plist)
    se_b = float(np.sqrt(var_b))
    se_n = float(np.sqrt(var_n))
    if n_bh > 0.0 and beta > 0.0:
        Mbar = beta / n_bh
        a_tc_mean = aN_tc / n_bh
        a_tc_rms = float(np.sqrt(max(a2N_tc / n_bh, 0.0)))
        a_ta_mean = aN_ta / n_bh
        sc_mean = scN / n_bh
        # Conservative relative SE on <a_tc> combining numerator & denominator variances
        rel_se_atc = float(np.sqrt(var_atc / max(aN_tc ** 2, 1e-300) + var_n / max(n_bh ** 2, 1e-300)))
    else:
        Mbar = a_tc_mean = a_tc_rms = a_ta_mean = sc_mean = rel_se_atc = np.nan
    eff_ess = float((beta / se_b) ** 2) if (beta > 0 and se_b > 0) else 0.0
    res = {
        "beta": float(beta),
        "beta_over_sh5": float(beta / (sigma_h_star ** 5)),
        "rel_se_beta": float(se_b / beta) if beta > 0 else np.nan,
        "N_BH": float(n_bh),
        "N_BH_over_sh5": float(n_bh / (sigma_h_star ** 5)),
        "rel_se_N_BH": float(se_n / n_bh) if n_bh > 0 else np.nan,
        "Mbar_over_Mstar": float(Mbar),
        "a_tc_mean": float(a_tc_mean),
        "a_tc_mean_over_sqrt_sh": float(a_tc_mean / np.sqrt(sigma_h_star)),
        "a_tc_rms_over_sqrt_sh": float(a_tc_rms / np.sqrt(sigma_h_star)),
        "rel_se_a_tc": float(rel_se_atc),
        "a_ta_mean_tentative": float(a_ta_mean),
        "a_ta_mean_times_sqrt_sh_tentative": float(a_ta_mean * np.sqrt(sigma_h_star)),
        "sc_mean": float(sc_mean),
        "n_accepted": int(sum(p["n_acc"] for p in plist)),
        "ess_equiv": eff_ess,
        "l3_min": float(l3_min_label),
    }
    if len(plist) > 1 and beta > 0:
        res["cap_bin_beta_frac"] = float(plist[-1]["beta"] / beta)
    if hist_edges is not None and n_bh > 0:
        d_bin = float(hist_edges[1] - hist_edges[0])
        h_tc = sum(p["_h_tc"] for p in plist) / (n_bh * d_bin)
        h_ta = sum(p["_h_ta"] for p in plist) / (n_bh * d_bin)
        res["_hist"] = {"f_tc": h_tc.tolist(), "f_ta": h_ta.tolist()}
    return res


def run_peak_mc_stratified(gamma, sigma_h_star, N_top=60000, N_bin=30000, use_2lpt=False,
                           hr_basis=None, res_pool=None, l3_split=0.10, seed=42, hist_edges=None):
    """Run converged 9D peak-theory MC covering the full uncut domain lambda_3 in (0, inf)
    and simultaneously returning the compact-peak subpopulation lambda_3 >= l3_split.
    """
    if gamma > 0.90:
        p = _eval_l3_stratum(gamma, sigma_h_star, "narrow", 0.0, np.inf, N_top,
                             use_2lpt, hr_basis, res_pool, seed=seed, adapt_iters=3, hist_edges=hist_edges)
        p_comp = p.pop("_compact_sub")
        res_uncut = _aggregate_strata([p], sigma_h_star, 0.0, hist_edges=hist_edges)
        res_comp = _aggregate_strata([p_comp], sigma_h_star, l3_split, hist_edges=hist_edges)
        return res_uncut, res_comp, [{"mode": "narrow", "lo": 0.0, "hi": None,
                                      "beta_over_sh5": p["beta"] / (sigma_h_star ** 5),
                                      "ess_b": p["ess_b"], "n_acc": p["n_acc"]}]

    l3_bot = min(1e-3, 0.05 * (sigma_h_star ** 2))
    strata = [("top", l3_split, np.inf, N_top)]
    edges = [l3_split]
    cur = l3_split
    while cur > l3_bot * 1.5:
        step = 10.0 if cur > 1e-2 else 100.0
        nxt = max(l3_bot, cur / step)
        edges.append(nxt)
        cur = nxt
    for hi, lo in zip(edges[:-1], edges[1:]):
        strata.append(("log", lo, hi, N_bin))
    strata.append(("cap", 0.0, l3_bot, max(10000, N_bin // 3)))

    parts = []
    strata_diag = []
    for i, (m, a, b, nmc) in enumerate(strata):
        p = _eval_l3_stratum(gamma, sigma_h_star, m, a, b, nmc,
                             use_2lpt, hr_basis, res_pool, seed=seed + 19 * i,
                             adapt_iters=3 if m == "top" else 2, hist_edges=hist_edges)
        parts.append(p)
        strata_diag.append({
            "mode": m, "lo": float(a), "hi": float(b) if np.isfinite(b) else None,
            "beta_over_sh5": float(p["beta"] / (sigma_h_star ** 5)),
            "se_beta_over_sh5": float(np.sqrt(p["var_b"]) / (sigma_h_star ** 5)),
            "ess_b": float(p["ess_b"]), "n_acc": int(p["n_acc"]),
        })

    res_uncut = _aggregate_strata(parts, sigma_h_star, 0.0, hist_edges=hist_edges)
    res_comp = _aggregate_strata([parts[0]], sigma_h_star, l3_split, hist_edges=hist_edges)
    return res_uncut, res_comp, strata_diag


def run_peak_mc_cutoff(gamma, sigma_h_star, l3_min=0.10, N_mc=60000, use_2lpt=False,
                       hr_basis=None, res_pool=None, seed=42):
    """Evaluate the compact-peak subpopulation lambda_3 >= l3_min > 0 directly."""
    p = _eval_l3_stratum(gamma, sigma_h_star, "top", l3_min, np.inf, N_mc,
                         use_2lpt, hr_basis, res_pool, seed=seed, adapt_iters=3)
    return _aggregate_strata([p], sigma_h_star, l3_min)


def lambda3_tail_convergence_1lpt(gamma=0.70, nu=2.0, l1=1.0, l2=0.5, N_per_pt=60000, seed=11):
    """Verify two-regime behavior and absolute convergence of Eq. (40) of 2508.10070 as l3 -> 0+.

    Evaluates dN/dln(l3), dbeta/dln(l3), and d(a N)/dln(l3) at fixed (nu, l1, l2)
    across sigma_h* = 1e-2, 1e-4, 1e-6:
      - Intermediate plateau (sigma_h*^2 << l3 << l2): dbeta/dln(l3) ~ const * sh*^5
      - Gaussian-saturation turnover (l3 << sigma_h*^2): dbeta/dln(l3) ~ sh*^2 * l3^(+3/2) -> 0
    """
    rng = np.random.default_rng(seed)
    pref = peak_prefactor_sphere(gamma)
    configs = [
        (1e-2, [1e-1, 3e-2, 1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 1e-5, 1e-6, 1e-7]),
        (1e-4, [1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 3e-7, 1e-7, 1e-8, 1e-9]),
        (1e-6, [1e-1, 1e-3, 1e-5, 1e-7, 1e-9, 1e-10, 3e-11, 1e-11, 1e-12, 1e-13]),
    ]
    out = {}
    for sh, l3_list in configs:
        rows = []
        for l3 in l3_list:
            sig_e = np.array([0.8, 0.8, 0.8, 0.8, 0.8], dtype=float)
            x_th0 = (nu * nu) * sh / np.sqrt(l1 * l2 * l3)
            s_11 = min(1.2, np.sqrt(l1) * x_th0)
            s_22 = min(1.2, np.sqrt(l2) * x_th0)
            s_33 = min(1.2, np.sqrt(l3) * x_th0)
            s_vec = np.array([0.8 * s_11, 0.8 * s_22, 0.6 * s_33, 0.6 * s_33, 0.6 * s_22])
            c_shift = 1.0 - np.sqrt(l3 / l1)
            vdm = l1 * l2 * l3 * (l1 - l2) * (l2 - l3) * (l1 - l3)
            mf = ((2.0 * nu) ** 1.5) / np.sqrt(l1 * l2 * l3)

            def eval_n(n, se):
                e_rel = rng.normal(0.0, 1.0, size=(n, 5)) * se[None, :]
                e5 = e_rel * s_vec[None, :]
                e5[:, 1] += c_shift * e5[:, 0]
                p_prop = (
                    np.prod(np.exp(-0.5 * (e_rel / se[None, :]) ** 2) / (np.sqrt(2.0 * np.pi) * se[None, :]), axis=-1)
                    / np.prod(s_vec)
                )
                tbar, _, E_tl = _smallest_eig_and_dtbar_de(e5)
                nu_a = np.full(n, nu); l1_a = np.full(n, l1); l2_a = np.full(n, l2); l3_a = np.full(n, l3)
                th, sc, _, jac, ok_n = _solve_theta_newton(nu_a, l1_a, l2_a, l3_a, e5, tbar, False, None)
                valid = (tbar < 0.999) & ok_n & (jac > 0) & np.isfinite(jac)
                T_sc = tbar[:, None, None] * np.eye(3)[None, :, :] + E_tl
                _, _, ok_h, _ = hoop_check_from_T(T_sc, l1_a, l2_a, l3_a, nu_a, np.where(valid, sc, 1.0), sh)
                keep = valid & ok_h
                Q3 = peak_Q3(nu_a, l1_a, l2_a, l3_a, th[:, 0], th[:, 1], th[:, 2], th[:, 3], th[:, 4], gamma)
                wn = np.where(keep, pref * np.exp(-0.5 * Q3) * vdm * jac * l3 / np.maximum(p_prop, 1e-300), 0.0)
                wb = wn * mf
                if np.any(keep):
                    M1_k = build_M1_from_params(nu_a[keep], th[keep, 0], th[keep, 1], th[keep, 2], th[keep, 3], th[keep, 4])
                    a_k = spin_mag_from_T(sc[keep], T_sc[keep], M1_k, np.zeros_like(M1_k),
                                          l1_a[keep], l2_a[keep], l3_a[keep], nu_a[keep], sh)
                else:
                    a_k = np.array([])
                return e_rel, wn, wb, keep, a_k

            for _ in range(2):
                e_rel, wn, wb, keep, _ = eval_n(12000, sig_e)
                sb = wb.sum()
                if sb > 0:
                    sig_e = np.clip(np.sqrt(np.pi / 2.0) * np.sum(wb[:, None] * np.abs(e_rel), axis=0) / sb, 0.15, 4.0)
            e_rel, wn, wb, keep, a_k = eval_n(N_per_pt, sig_e)
            wa = np.zeros(N_per_pt)
            if np.any(keep):
                wa[keep] = wn[keep] * a_k
            db = float(wb.mean() / (sh ** 5))
            se_db = float(wb.std(ddof=1) / (np.sqrt(N_per_pt) * sh ** 5))
            rows.append({
                "l3": float(l3),
                "dN_dlnl3_over_sh5": float(wn.mean() / (sh ** 5)),
                "dbeta_dlnl3_over_sh5": db,
                "dbeta_se_over_sh5": se_db,
                "daN_dlnl3_over_sh5p5": float(wa.mean() / (sh ** 5.5)),
                "dbeta_over_l3_1p5_sh5": float(db / (l3 ** 1.5)),
                "n_acc": int(keep.sum()),
            })
        out[f"{sh:.0e}"] = rows
    return out


def ye25_eq86_diagnostic(gamma, sh, N_mc=150000, seed=1):
    """Reproduce the factorized Gamma(2.5) + fixed-width Gaussian sampling of 2508.10070 Eq. (86)
    to demonstrate how it undersamples the lambda_3 << 1e-2 plateau at small sigma_h*.
    """
    rng = np.random.default_rng(seed)
    pref = peak_prefactor_sphere(gamma)
    th_nu, th_u, th_v, th_w = 0.9, 0.4, 0.4, 0.25
    sig_th = np.array([1.5, 1.5, 1.0, 1.0, 1.0]) * sh * 5.0
    for it in range(5):
        n = 40000 if it < 4 else N_mc
        nu = rng.gamma(2.5, th_nu, size=n)
        u = rng.gamma(2.5, th_u, size=n)
        v = rng.gamma(2.5, th_v, size=n)
        w = rng.gamma(2.5, th_w, size=n)
        l3 = w; l2 = v + w; l1 = u + v + w
        th = rng.normal(0.0, 1.0, size=(n, 5)) * sig_th[None, :]
        p_prop = (
            _gpdf(nu, th_nu, 2.5) * _gpdf(u, th_u, 2.5) * _gpdf(v, th_v, 2.5) * _gpdf(w, th_w, 2.5)
            * np.prod(np.exp(-0.5 * (th / sig_th[None, :]) ** 2) / (np.sqrt(2.0 * np.pi) * sig_th[None, :]), axis=-1)
        )
        M1 = build_M1_from_params(nu, th[:, 0], th[:, 1], th[:, 2], th[:, 3], th[:, 4])
        dmax = np.linalg.eigvalsh(M1)[:, 2]
        ok = dmax > 0
        sc = np.where(ok, 1.0 / np.where(ok, dmax, 1.0), 1.0)
        T = np.eye(3)[None, :, :] - sc[:, None, None] * M1
        _, _, ok_h, _ = hoop_check_from_T(T, l1, l2, l3, nu, sc, sh)
        keep = ok & ok_h
        Q3 = peak_Q3(nu, l1, l2, l3, th[:, 0], th[:, 1], th[:, 2], th[:, 3], th[:, 4], gamma)
        vdm = l1 * l2 * l3 * u * v * (u + v)
        mf = ((2.0 * nu) ** 1.5) / np.sqrt(l1 * l2 * l3)
        wn = np.where(keep, pref * np.exp(-0.5 * Q3) * vdm / np.maximum(p_prop, 1e-300), 0.0)
        wb = wn * mf
        sb = wb.sum()
        if it < 4 and sb > 0:
            th_nu = float(np.sum(wb * nu) / (2.5 * sb))
            th_u = float(np.sum(wb * u) / (2.5 * sb))
            th_v = float(np.sum(wb * v) / (2.5 * sb))
            th_w = float(np.sum(wb * w) / (2.5 * sb))
            sig_th = np.sqrt(np.pi / 2.0) * np.sum(wb[:, None] * np.abs(th), axis=0) / sb
    beta = float(wb.mean() / (sh ** 5))
    se = float(wb.std(ddof=1) / (np.sqrt(N_mc) * sh ** 5))
    Mbar = float(wb.sum() / wn.sum()) if wn.sum() > 0 else np.nan
    l3_q = np.quantile(l3[keep], [0.01, 0.05, 0.50]).tolist() if np.any(keep) else [0.0, 0.0, 0.0]
    return {"beta_over_sh5": beta, "se_over_sh5": se, "Mbar": Mbar,
            "l3_quantiles_01_05_50": l3_q, "n_acc": int(keep.sum())}


def run_mono_and_doroshkevich(sigma_h_star, N=300000, seed=0):
    rng = np.random.default_rng(seed)
    l1 = rng.gamma(3.0, 0.35, size=N)
    p_l1 = (l1**2) * np.exp(-l1 / 0.35) / (0.35**3 * 2.0)
    r = rng.uniform(0.0, 1.0, size=N)
    d_max = np.minimum(l1, 0.5 * np.pi * (l1**2) * (6.0 * sigma_h_star) * 3.0)
    d = rng.uniform(0.0, 1.0, size=N) * d_max
    p_d = 1.0 / d_max
    l2 = l1 - r * d
    l3 = l1 - d
    s1 = l1 + l2 + l3
    expo = -0.5 * s1**2 - 1.25 * ((l1 - l2)**2 + (l2 - l3)**2 + (l1 - l3)**2)
    jac_vdm = r * (1.0 - r) * (d**4)
    e2 = np.clip(1.0 - (r**2) * (l3 / np.maximum(l2, 1e-30)), 0.0, 1.0)
    lhs = (2.0 / np.pi) * (d / (l1**2)) * ellipe(e2)
    rhs_doro = sigma_h_star
    rhs_mono = (2.0 * s1 / np.sqrt(l1 * l2)) * sigma_h_star
    wt_doro = (3375.0 / (8.0 * np.sqrt(5.0) * np.pi)) * np.exp(expo) * jac_vdm * (lhs <= rhs_doro) / (p_l1 * p_d)
    pref_mono = (4.0 * np.pi / 3.0) * (1.5**3.5) * ((5.0 / np.pi)**2.5)
    mass_fac = ((2.0 * s1)**1.5) / np.sqrt(l1 * l2 * l3)
    wt_n = pref_mono * np.exp(expo) * (l1 * l2 * l3) * jac_vdm * (lhs <= rhs_mono) / (p_l1 * p_d)
    wt_b = wt_n * mass_fac
    n_m, b_m = float(wt_n.mean()), float(wt_b.mean())
    Mbar = b_m / n_m
    sbar = (Mbar ** (2.0 / 3.0)) * sigma_h_star
    return {
        "doro_beta_over_s5": float(wt_doro.mean() / (sigma_h_star**5)),
        "mono_Mbar": float(Mbar),
        "mono_beta_over_sbar5": float(b_m / (sbar**5)),
        "mono_beta_over_sh5": float(b_m / (sigma_h_star**5)),
        "mono_ratio_vs_doro": float((b_m / (sbar**5)) / (wt_doro.mean() / (sigma_h_star**5))),
    }


def yoo26_profile_2lpt_tensors(e, p, theta_mis_rad=0.0, N=64, L=24.0, k=1.0):
    """Exact 1LPT & 2LPT deformation tensors M1, M2 for Yoo+26 Eq. (5.1) profile (tr(M1)=1)."""
    dx = L / N
    x = (np.arange(N) - N // 2) * dx
    X, Y, Z = np.meshgrid(x, x, x, indexing="ij")
    r2 = X * X + Y * Y + Z * Z
    ca, sa = np.cos(theta_mis_rad), np.sin(theta_mis_rad)
    Xp = ca * X + sa * Y
    Yp = -sa * X + ca * Y
    lnPsi = 0.5 * np.exp(-k * k * r2 / 6.0) * (
        1.0 + (k * k / 6.0) * (p * (2.0 * Xp * Xp - Yp * Yp - Z * Z) + 3.0 * e * (Yp * Yp - Z * Z))
    )
    kf = 2.0 * np.pi * np.fft.fftfreq(N, d=dx)
    KX, KY, KZ = np.meshgrid(kf, kf, kf, indexing="ij")
    Ks = [KX, KY, KZ]
    K2 = KX * KX + KY * KY + KZ * KZ
    K2s = np.where(K2 == 0, 1.0, K2)
    f_psi = np.fft.fftn(lnPsi)
    D1_ij = {}
    for i in range(3):
        for j in range(i, 3):
            arr = np.fft.ifftn(-Ks[i] * Ks[j] * f_psi).real
            D1_ij[(i, j)] = D1_ij[(j, i)] = arr
    c = N // 2
    M1_0 = -np.array([[D1_ij[(i, j)][c, c, c] for j in range(3)] for i in range(3)])
    sc = 1.0 / np.trace(M1_0)
    M1_0 *= sc
    for key in list(D1_ij.keys()):
        D1_ij[key] = D1_ij[key] * sc
    tr1 = D1_ij[(0, 0)] + D1_ij[(1, 1)] + D1_ij[(2, 2)]
    tr1_sq = sum(D1_ij[(i, j)] ** 2 for i in range(3) for j in range(3))
    mu2 = 0.5 * (tr1 * tr1 - tr1_sq)
    f_phi2 = np.where(K2 == 0, 0.0, (3.0 / 7.0) * np.fft.fftn(mu2) / K2s)
    M2_0 = np.zeros((3, 3))
    for i in range(3):
        for j in range(i, 3):
            val = float(-np.fft.ifftn(-Ks[i] * Ks[j] * f_phi2).real[c, c, c])
            M2_0[i, j] = M2_0[j, i] = val
    return M1_0, M2_0


def hoop_mu_threshold_from_model(e, p, mode="1lpt", rtol=1e-9, N=64, L=24.0, theta_mis_rad=0.0):
    """Exact hoop-conjecture threshold mu_th(e, p) at aH = k/sqrt(6) (Yoo+26 Eq. 5.13-5.15).

    Normalization: d_phys = (4/5)*mu*(1+3e+p, 1-2p, 1-3e+p) = (12/5)*mu*M1 (since tr(M1)=1),
    so s_h = (12/5)*mu => mu_th = (5/12)*s_th. Reproduces Yoo+26 Eq. (5.15) EXACTLY.

    Projects M2 into the exact sorted eigenbasis of M1 (descending eigenvalues) so the
    three principal axes of M1 and M2 are matched identically for all (e, p, theta_mis).
    """
    if mode == "1lpt_analytic":
        if e == 0.0 and p == 0.0:
            return 0.0
        d = np.sort([1.0 + 3.0 * e + p, 1.0 - 2.0 * p, 1.0 - 3.0 * e + p])[::-1] / 3.0
        if d[2] < 0:
            return np.nan
        if d[0] - d[2] < 1e-12:
            return 0.0
        e2 = np.clip(1.0 - ((d[0] - d[1]) / (d[0] - d[2])) ** 2, 0.0, 1.0)
        s_th = (2.0 / np.pi) * ((d[0] - d[2]) / (d[0] ** 2)) * float(ellipe(e2))
        return (5.0 / 12.0) * s_th

    M1, M2 = yoo26_profile_2lpt_tensors(e, p, theta_mis_rad=theta_mis_rad, N=N, L=L)
    evals, evecs = np.linalg.eigh(M1)
    d1 = evals[::-1]
    evecs = evecs[:, ::-1]
    M2_rot = evecs.T @ M2 @ evecs
    d2 = np.diag(M2_rot)
    off_err = float(np.max(np.abs(M2_rot - np.diag(d2))))
    if off_err > 1e-5:
        raise RuntimeError(f"M1 and M2 do not commute in eigenbasis (max off-diag {off_err:.2e})")
    if d1[2] < 0:
        return np.nan

    if mode == "bond_myers":
        bm = bond_myers_collapse(d1, rtol=rtol, atol=rtol * 1e-2)
        if not np.isfinite(bm["a_c"]):
            return np.inf
        b_s = np.sort(np.maximum(bm["b_c"], 0.0))
        b_l, b_m = b_s[2], b_s[1]
        e2 = np.clip(1.0 - (b_m / b_l) ** 2, 0.0, 1.0)
        s_th = (2.0 / np.pi) * bm["a_c"] * b_l * float(ellipe(e2))
        return (5.0 / 12.0) * s_th

    if mode == "1lpt":
        a_c = 1.0 / d1[0]
        b = 1.0 - a_c * d1
    elif mode == "2lpt":
        u_roots = []
        for i in range(3):
            if abs(d2[i]) > 1e-12:
                disc = d1[i] ** 2 + 4.0 * d2[i]
                if disc >= 0.0:
                    r = (-d1[i] + np.sqrt(disc)) / (2.0 * d2[i])
                    if r > 0:
                        u_roots.append(r)
            elif d1[i] > 0:
                u_roots.append(1.0 / d1[i])
        if not u_roots:
            return np.inf
        u_c = min(u_roots)
        a_c = u_c
        b = 1.0 - u_c * d1 - (u_c ** 2) * d2
    else:
        raise ValueError(mode)
    b_s = np.sort(np.maximum(b, 0.0))
    b_l, b_m = b_s[2], b_s[1]
    e2 = np.clip(1.0 - (b_m / b_l) ** 2, 0.0, 1.0)
    s_th = (2.0 / np.pi) * a_c * b_l * float(ellipe(e2))
    return (5.0 / 12.0) * s_th


def main():
    t0 = time.time()
    print("[1/5] Benchmarks: Doroshkevich, Mono gamma=1, Spherical ODE, & Eq. (40) lambda_3-tail convergence...")
    mono_bench = {}
    for sh in [1e-6, 1e-4, 1e-2, 5e-2]:
        mono_bench[f"{sh:.0e}"] = run_mono_and_doroshkevich(sh, N=300000, seed=1)
        mb = mono_bench[f"{sh:.0e}"]
        print(f"  sh*={sh:.0e}: Doro={mb['doro_beta_over_s5']:.5f} (ref 0.05556) | "
              f"Mono Mbar={mb['mono_Mbar']:.3f} (ref 14.7) | beta/sbar^5={mb['mono_beta_over_sbar5']:.4f} | "
              f"ratio={mb['mono_ratio_vs_doro']:.2f}x")

    # Analytic 2LPT monochromatic boost check: f2 = 0.75543, kappa = dM2/dM1
    M1_e, M2_e = yoo26_profile_2lpt_tensors(0.02, 0.0, N=64, L=24.0)
    f2_sph = float((-7.0 + np.sqrt(133.0)) / 6.0)
    kappa_mono_zx = float((M2_e[2, 2] - M2_e[0, 0]) / (M1_e[2, 2] - M1_e[0, 0]))
    kappa_mono_zy = float((M2_e[2, 2] - M2_e[1, 1]) / (M1_e[2, 2] - M1_e[1, 1]))
    s_c_sph2 = 3.0 * f2_sph
    mono_2lpt_boost_zx = float((f2_sph ** (-10)) * ((1.0 + s_c_sph2 * kappa_mono_zx) ** (-5)))
    mono_2lpt_boost_exact = float((f2_sph ** (-10)) * ((1.0 + s_c_sph2 * (4.0 / 35.0)) ** (-5)))
    print(f"  Analytic mono 2LPT boost: f2={f2_sph:.5f}, kappa_zy={kappa_mono_zy:.5f} (4/35={4/35:.5f}) -> "
          f"exact e->0 boost = {mono_2lpt_boost_exact:.3f}x (e=0.02 zx: {mono_2lpt_boost_zx:.3f}x)")

    # Exact Bond-Myers spherical collapse & tolerance convergence
    bm_sph_tol = {}
    for rt in [1e-6, 1e-8, 1e-10]:
        bm_sph_tol[f"{rt:.0e}"] = bond_myers_collapse([1/3, 1/3, 1/3], rtol=rt, atol=rt * 1e-2)["a_c"]
    delta_c_exact = 0.6 * (1.5 * np.pi) ** (2.0 / 3.0)
    alpha_sum_err = abs(float(alpha_ellip_vec([0.5, 0.8, 1.3]).sum()) - 2.0)
    h17_coeff = 0.4 * np.sqrt(0.6)
    print(f"  Spherical a_c: ODE={bm_sph_tol['1e-10']:.6f} (exact {delta_c_exact:.6f}), 2LPT={3*f2_sph:.6f}, 1LPT=3.000000")

    # Convergent two-regime lambda_3-tail analysis of Ye+25 Eq. (40)
    l3_tail = lambda3_tail_convergence_1lpt(gamma=0.70, nu=2.0, l1=1.0, l2=0.5, N_per_pt=60000, seed=11)
    for k_sh, rows in l3_tail.items():
        print(f"  Eq. (40) l3-tail convergence (gamma=0.70, sh*={k_sh}): "
              f"l3=1e-1 -> db/s5={rows[0]['dbeta_dlnl3_over_sh5']:.1f}; "
              f"bottom l3={rows[-1]['l3']:.0e} -> db/s5={rows[-1]['dbeta_dlnl3_over_sh5']:.4f} "
              f"(db/l3^1.5={rows[-1]['dbeta_over_l3_1p5_sh5']:.2e})")

    # Ye+25 Table 1-3 direct benchmark at exact gamma=0.99, 0.80, 0.70 (sh*=1e-2 and 1e-6) + Eq. (86) diagnostic
    ye25_bench = {}
    for g_ex in [0.99, 0.80, 0.70]:
        ye25_bench[f"{g_ex:.2f}"] = {}
        for sh in [1e-2, 1e-6]:
            u_res, c_res, _ = run_peak_mc_stratified(g_ex, sh, N_top=60000, N_bin=30000, use_2lpt=False, seed=401)
            entry = {"uncut_exact": u_res, "compact_l3ge010": c_res}
            if g_ex < 0.95:
                entry["ye25_eq86_sampler"] = ye25_eq86_diagnostic(g_ex, sh, N_mc=150000, seed=1)
            ye25_bench[f"{g_ex:.2f}"][f"{sh:.0e}"] = entry
            eq86_s = f" | Eq86={entry['ye25_eq86_sampler']['beta_over_sh5']:.0f} (q01={entry['ye25_eq86_sampler']['l3_quantiles_01_05_50'][0]:.4f})" if "ye25_eq86_sampler" in entry else ""
            print(f"  Ye+25 bench g={g_ex:.2f} sh={sh:.0e}: uncut={u_res['beta_over_sh5']:.0f} ({100*u_res['rel_se_beta']:.1f}%, M={u_res['Mbar_over_Mstar']:.1f}, a/s^.5={u_res['a_tc_mean_over_sqrt_sh']:.3f}){eq86_s}")

    # Build exact 3D FFT Hoffman-Ribak 2LPT bases
    print("[2/5] Building exact 3D FFT Hoffman-Ribak 2LPT bases...")
    spec_cfg = {
        "0.99": dict(spectrum_type="lognormal", param=0.071, N=32, L=24.0, kp=1.0),
        "0.80": dict(spectrum_type="lognormal", param=0.334, N=32, L=24.0, kp=1.0),
        "0.70": dict(spectrum_type="lognormal", param=0.422, N=32, L=24.0, kp=1.0),
        "0.64": dict(spectrum_type="lognormal", param=0.720, N=32, L=32.0, kp=1.2),
    }
    bases, pools = {}, {}
    for g_label, cfg in spec_cfg.items():
        b = HR2LPTBasis(**cfg)
        bases[g_label] = b
        pools[g_label] = b.sample_residual_M2_pool(n_pool=96, seed=2025)
        C_t = np.array([2.5, -1.2, -0.8, -0.5, 0.02, -0.01, -0.01, 0.005, 0.008])
        M1_t = build_M1_from_params(np.array(2.5), np.array(0.02), np.array(-0.01),
                                    np.array(-0.008), np.array(-0.005), np.array(0.01))
        M2_t = b.eval_M2_mean_3x3(C_t)
        mu2_t = 0.5 * (M1_t.trace() ** 2 - np.sum(M1_t ** 2))
        print(f"  Basis {g_label}: exact discrete gamma={b.gamma:.4f}, q0*={b.q0s:.3f}, tr(M2) err={abs(M2_t.trace()-(3/7)*mu2_t):.2e}")

    # Run BOTH full uncut (l3 > 0) AND compact-peak (l3 >= 0.10) 9D peak-theory MC
    print("[3/5] Running converged full-(0,inf) & compact (l3>=0.10) 9D peak-theory MC: 1LPT vs 2LPT...")
    sh_grid = [1e-6, 1e-4, 1e-3, 5e-3, 1e-2, 5e-2]
    hist_edges = np.linspace(-6.0, 2.0, 81)
    hist_ctrs = 0.5 * (hist_edges[:-1] + hist_edges[1:])

    res_uncut_1, res_uncut_2mf, res_uncut_2res = {}, {}, {}
    res_comp_1, res_comp_2mf, res_comp_2res = {}, {}, {}
    spin_pdfs_uncut, spin_pdfs_comp = {}, {}
    strata_details_g070 = {}

    for g_label in ["0.99", "0.80", "0.70", "0.64"]:
        b = bases[g_label]
        g_ex = b.gamma
        for d_map in (res_uncut_1, res_uncut_2mf, res_uncut_2res, res_comp_1, res_comp_2mf, res_comp_2res):
            d_map[g_label] = {}
        for sh in sh_grid:
            k_sh = f"{sh:.0e}" if sh < 1e-2 else f"{sh:.3f}"
            get_pdf = (sh in (1e-4, 1e-2)) and (g_label in ("0.99", "0.70", "0.64"))
            he = hist_edges if get_pdf else None
            u1, c1, sd1 = run_peak_mc_stratified(g_ex, sh, N_top=60000, N_bin=30000, use_2lpt=False, seed=10, hist_edges=he)
            u2m, c2m, _ = run_peak_mc_stratified(g_ex, sh, N_top=45000, N_bin=20000, use_2lpt=True, hr_basis=b, res_pool=None, seed=20)
            u2r, c2r, sd2 = run_peak_mc_stratified(g_ex, sh, N_top=60000, N_bin=30000, use_2lpt=True, hr_basis=b, res_pool=pools[g_label], seed=30, hist_edges=he)
            if g_label == "0.70" and sh in (1e-6, 1e-4, 1e-2):
                strata_details_g070[k_sh] = {"1lpt": sd1, "2lpt_res": sd2}
            if get_pdf:
                h1u, h2u = u1.pop("_hist"), u2r.pop("_hist")
                h1c, h2c = c1.pop("_hist"), c2r.pop("_hist")
                spin_pdfs_uncut[f"g{g_label}_sh{k_sh}"] = {
                    "log10_a": hist_ctrs.tolist(),
                    "f_1lpt_tc": h1u["f_tc"], "f_2lpt_tc": h2u["f_tc"], "f_2lpt_ta_tentative": h2u["f_ta"],
                }
                spin_pdfs_comp[f"g{g_label}_sh{k_sh}"] = {
                    "log10_a": hist_ctrs.tolist(),
                    "f_1lpt_tc": h1c["f_tc"], "f_2lpt_tc": h2c["f_tc"], "f_2lpt_ta_tentative": h2c["f_ta"],
                }
            res_uncut_1[g_label][k_sh] = u1
            res_uncut_2mf[g_label][k_sh] = u2m
            res_uncut_2res[g_label][k_sh] = u2r
            res_comp_1[g_label][k_sh] = c1
            res_comp_2mf[g_label][k_sh] = c2m
            res_comp_2res[g_label][k_sh] = c2r

        for tag, d1, d2m, d2r in [
            ("UNCUT (l3>0)  ", res_uncut_1[g_label]["1e-06"], res_uncut_2mf[g_label]["1e-06"], res_uncut_2res[g_label]["1e-06"]),
            ("COMPACT >=0.10", res_comp_1[g_label]["1e-06"], res_comp_2mf[g_label]["1e-06"], res_comp_2res[g_label]["1e-06"]),
        ]:
            print(f"  g={g_label} ({g_ex:.4f}) sh*=1e-6 [{tag}]: "
                  f"1LPT={d1['beta_over_sh5']:10.1f}({100*d1['rel_se_beta']:3.1f}%) -> "
                  f"2LPT={d2r['beta_over_sh5']:10.1f}({100*d2r['rel_se_beta']:3.1f}%, x{d2r['beta_over_sh5']/d1['beta_over_sh5']:.2f}, MF x{d2m['beta_over_sh5']/d1['beta_over_sh5']:.2f}) | "
                  f"M={d1['Mbar_over_Mstar']:5.1f}->{d2r['Mbar_over_Mstar']:5.1f} | "
                  f"a_tc/s^.5={d1['a_tc_mean_over_sqrt_sh']:.3f}->{d2r['a_tc_mean_over_sqrt_sh']:.3f} | "
                  f"a_ta*s^.5={d2r['a_ta_mean_times_sqrt_sh_tentative']:.5f}")

    # 2LPT lambda_3-tail absolute-convergence check at sh*=1e-2 (gamma=0.7058, nu=2, l1=1, l2=0.5)
    l3_tail_2lpt = []
    rng_t2 = np.random.default_rng(12)
    b70 = bases["0.70"]
    L_p70, R_p70 = pools["0.70"]
    pref70 = peak_prefactor_sphere(b70.gamma)
    nu_t, l1_t, l2_t, sh_t = 2.0, 1.0, 0.5, 1e-2
    for l3_t in [1e-2, 1e-3, 1e-4, 1e-5, 1e-6]:
        N_t = 40000
        x_th0_t = (nu_t ** 2) * sh_t / np.sqrt(l1_t * l2_t * l3_t)
        sv_t = np.array([0.8 * min(1.2, np.sqrt(l1_t) * x_th0_t), 0.8 * min(1.2, np.sqrt(l2_t) * x_th0_t),
                         0.6 * min(1.2, np.sqrt(l3_t) * x_th0_t), 0.6 * min(1.2, np.sqrt(l3_t) * x_th0_t),
                         0.6 * min(1.2, np.sqrt(l2_t) * x_th0_t)])
        se_t = np.array([0.8] * 5)
        cs_t = 1.0 - np.sqrt(l3_t / l1_t)
        vdm_t = l1_t * l2_t * l3_t * (l1_t - l2_t) * (l2_t - l3_t) * (l1_t - l3_t)
        mf_t = ((2.0 * nu_t) ** 1.5) / np.sqrt(l1_t * l2_t * l3_t)
        for it_t in range(3):
            nc = 10000 if it_t < 2 else N_t
            er_t = rng_t2.normal(0.0, 1.0, size=(nc, 5)) * se_t[None, :]
            e5_t = er_t * sv_t[None, :]
            e5_t[:, 1] += cs_t * e5_t[:, 0]
            pp_t = np.prod(np.exp(-0.5 * (er_t / se_t[None, :]) ** 2) / (np.sqrt(2.0 * np.pi) * se_t[None, :]), axis=-1) / np.prod(sv_t)
            tb_t, _, Et_t = _smallest_eig_and_dtbar_de(e5_t)
            nu_a = np.full(nc, nu_t); l1_a = np.full(nc, l1_t); l2_a = np.full(nc, l2_t); l3_a = np.full(nc, l3_t)
            ir_t = rng_t2.integers(0, len(R_p70), size=nc)
            th_t, sc_t, _, jc_t, okn_t = _solve_theta_newton(
                nu_a, l1_a, l2_a, l3_a, e5_t, tb_t, True, b70.B_mm, L_r=L_p70[ir_t], R_r=R_p70[ir_t], n_iter=7
            )
            val_t = (tb_t < 0.998) & okn_t & (jc_t > 0) & np.isfinite(jc_t)
            Ts_t = tb_t[:, None, None] * np.eye(3)[None, :, :] + Et_t
            _, _, okh_t, _ = hoop_check_from_T(Ts_t, l1_a, l2_a, l3_a, nu_a, np.where(val_t, sc_t, 1.0), sh_t)
            kp_t = val_t & okh_t
            Q3_t = peak_Q3(nu_a, l1_a, l2_a, l3_a, th_t[:, 0], th_t[:, 1], th_t[:, 2], th_t[:, 3], th_t[:, 4], b70.gamma)
            wb_t = np.where(kp_t, pref70 * np.exp(-0.5 * Q3_t) * vdm_t * jc_t * mf_t * l3_t / np.maximum(pp_t, 1e-300), 0.0) / (sh_t ** 5)
            if it_t < 2 and wb_t.sum() > 0:
                se_t = np.clip(np.sqrt(np.pi / 2.0) * np.sum(wb_t[:, None] * np.abs(er_t), axis=0) / wb_t.sum(), 0.15, 4.0)
        db_t = float(wb_t.mean())
        l3_tail_2lpt.append({
            "l3": float(l3_t), "dbeta_dlnl3_over_sh5": db_t,
            "dbeta_se_over_sh5": float(wb_t.std(ddof=1) / np.sqrt(N_t)),
            "dbeta_over_l3_1p5_sh5": float(db_t / (l3_t ** 1.5)),
        })

    # Cutoff sensitivity scan (gamma=0.7058, sh*=1e-4 and sh*=1e-6): l3_min = 0.20, 0.10, 0.05, 0.02, 0.00
    cutoff_sens = {}
    for sh_cs in [1e-4, 1e-6]:
        k_cs = f"{sh_cs:.0e}"
        cutoff_sens[k_cs] = {}
        for lm in [0.20, 0.10, 0.05, 0.02]:
            r1 = run_peak_mc_cutoff(b70.gamma, sh_cs, l3_min=lm, N_mc=60000, use_2lpt=False, seed=51)
            r2 = run_peak_mc_cutoff(b70.gamma, sh_cs, l3_min=lm, N_mc=60000, use_2lpt=True, hr_basis=b70, res_pool=pools["0.70"], seed=52)
            cutoff_sens[k_cs][f"l3min_{lm:.2f}"] = {
                "b1_over_sh5": r1["beta_over_sh5"], "b2_over_sh5": r2["beta_over_sh5"],
                "ratio_2lpt_1lpt": r2["beta_over_sh5"] / r1["beta_over_sh5"],
                "Mbar_1": r1["Mbar_over_Mstar"], "Mbar_2": r2["Mbar_over_Mstar"],
                "a_tc_1_over_sqrt": r1["a_tc_mean_over_sqrt_sh"], "a_tc_2_over_sqrt": r2["a_tc_mean_over_sqrt_sh"],
                "a_ta_2_times_sqrt_tentative": r2["a_ta_mean_times_sqrt_sh_tentative"],
                "rel_se_1": r1["rel_se_beta"], "rel_se_2": r2["rel_se_beta"],
            }
        u1 = res_uncut_1["0.70"][k_cs]; u2 = res_uncut_2res["0.70"][k_cs]
        cutoff_sens[k_cs]["l3min_0.00_uncut"] = {
            "b1_over_sh5": u1["beta_over_sh5"], "b2_over_sh5": u2["beta_over_sh5"],
            "ratio_2lpt_1lpt": u2["beta_over_sh5"] / u1["beta_over_sh5"],
            "Mbar_1": u1["Mbar_over_Mstar"], "Mbar_2": u2["Mbar_over_Mstar"],
            "a_tc_1_over_sqrt": u1["a_tc_mean_over_sqrt_sh"], "a_tc_2_over_sqrt": u2["a_tc_mean_over_sqrt_sh"],
            "a_ta_2_times_sqrt_tentative": u2["a_ta_mean_times_sqrt_sh_tentative"],
            "rel_se_1": u1["rel_se_beta"], "rel_se_2": u2["rel_se_beta"],
        }
        print(f"  Cutoff sensitivity (g=0.7058, sh*={k_cs}):",
              {k: round(v["ratio_2lpt_1lpt"], 2) for k, v in cutoff_sens[k_cs].items()})

    # Direct 3D volume-integrated HR spin diagnostics & MC/FFT convergence
    print("[4/5] Direct 3D HR spin diagnostics, MC convergence (uncut & compact) & triaxial thresholds...")
    hr_diags = {}
    for label, g_lab, lams in [
        ("g0.99_triaxial", "0.99", (1.5, 1.0, 0.5)),
        ("g0.80_triaxial", "0.80", (1.5, 1.0, 0.5)),
        ("g0.70_triaxial", "0.70", (1.5, 1.0, 0.5)),
        ("g0.70_spherical", "0.70", (1.0, 1.0, 1.0)),
    ]:
        b = bases[g_lab]
        nu = 2.5
        ls = np.array(lams) / sum(lams) * (b.gamma * nu)
        diag = b.full_hr_spin_diagnostics(nu, ls[0], ls[1], ls[2], n_real=24, seed=7)
        hr_diags[label] = {k: {"median": float(np.median(v)), "mean": float(np.mean(v)), "max": float(np.max(v))}
                           for k, v in diag.items()}

    # MC convergence on BOTH uncut (l3 > 0) and compact (l3 >= 0.10) at g=0.7058, sh*=1e-6 (1LPT & 2LPT+res)
    conv_mc_uncut, conv_mc_comp = {}, {}
    for scale_lab, n_top, n_bin in [("0.5x", 30000, 15000), ("1.0x", 60000, 30000), ("2.0x", 120000, 60000)]:
        u1, c1, _ = run_peak_mc_stratified(b70.gamma, 1e-6, N_top=n_top, N_bin=n_bin, use_2lpt=False, seed=91)
        u2, c2, _ = run_peak_mc_stratified(b70.gamma, 1e-6, N_top=n_top, N_bin=n_bin, use_2lpt=True, hr_basis=b70, res_pool=pools["0.70"], seed=99)
        keys_c = ["beta_over_sh5", "rel_se_beta", "ess_equiv", "Mbar_over_Mstar", "a_tc_mean_over_sqrt_sh", "a_ta_mean_times_sqrt_sh_tentative"]
        conv_mc_uncut[scale_lab] = {
            "N_top": n_top, "N_bin": n_bin,
            "1lpt": {k: u1[k] for k in keys_c},
            "2lpt_res": {k: u2[k] for k in keys_c},
            "ratio_2lpt_1lpt": float(u2["beta_over_sh5"] / u1["beta_over_sh5"]),
        }
        conv_mc_comp[scale_lab] = {
            "N_top": n_top,
            "1lpt": {k: c1[k] for k in keys_c},
            "2lpt_res": {k: c2[k] for k in keys_c},
            "ratio_2lpt_1lpt": float(c2["beta_over_sh5"] / c1["beta_over_sh5"]),
        }
    print("  MC conv UNCUT   (g=0.7058, sh*=1e-6, 2LPT):",
          {k: (round(v["2lpt_res"]["beta_over_sh5"], 0), round(100*v["2lpt_res"]["rel_se_beta"], 1), round(v["ratio_2lpt_1lpt"], 2)) for k, v in conv_mc_uncut.items()})
    print("  MC conv COMPACT (g=0.7058, sh*=1e-6, 2LPT):",
          {k: (round(v["2lpt_res"]["beta_over_sh5"], 0), round(100*v["2lpt_res"]["rel_se_beta"], 1), round(v["ratio_2lpt_1lpt"], 2)) for k, v in conv_mc_comp.items()})

    # FFT Grid & Box convergence on Yoo+26 e=0.2, p=0 (with fixed matched eigenframe!)
    conv_grid = {}
    for N_g, L_g in [(32, 24.0), (48, 24.0), (64, 24.0), (96, 24.0), (64, 16.0), (64, 32.0)]:
        M1, M2 = yoo26_profile_2lpt_tensors(0.2, 0.0, N=N_g, L=L_g)
        mu2 = 0.5 * (M1.trace() ** 2 - np.sum(M1 ** 2))
        conv_grid[f"N{N_g}_L{int(L_g)}"] = {
            "M1_diag": np.diag(M1).tolist(),
            "M2_diag": np.diag(M2).tolist(),
            "trM2_err": float(abs(M2.trace() - (3.0 / 7.0) * mu2)),
            "mu_th_2lpt": float(hoop_mu_threshold_from_model(0.2, 0.0, mode="2lpt", N=N_g, L=L_g)),
        }

    # Triaxial threshold scan (e, p) with fixed eigenframe pairing
    e_scan = [0.0, 0.02, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30]
    thresh_p0 = []
    for ev in e_scan:
        m1_an = hoop_mu_threshold_from_model(ev, 0.0, mode="1lpt_analytic")
        m1_g = hoop_mu_threshold_from_model(ev, 0.0, mode="1lpt", N=64, L=24.0)
        m2_g = hoop_mu_threshold_from_model(ev, 0.0, mode="2lpt", N=64, L=24.0)
        mbm = hoop_mu_threshold_from_model(ev, 0.0, mode="bond_myers")
        thresh_p0.append({
            "e": ev, "p": 0.0,
            "mu_1lpt_analytic": float(m1_an), "mu_1lpt_fft": float(m1_g),
            "mu_2lpt_fft": float(m2_g), "mu_bond_myers": float(mbm),
            "ratio_2lpt_over_1lpt": float(m2_g / m1_g) if (ev > 0.0 and m1_g > 1e-10) else np.nan,
            "ratio_bm_over_1lpt": float(mbm / m1_g) if (ev > 0.0 and m1_g > 1e-10) else np.nan,
        })
    print("  Triaxial threshold (p=0): e=0.20 ->",
          {k: round(v, 4) for k, v in thresh_p0[5].items() if isinstance(v, float) and np.isfinite(v)})

    thresh_2d = []
    for ev in [0.05, 0.10, 0.15, 0.20, 0.25]:
        for pv in [-0.10, -0.05, 0.0, 0.05, 0.10]:
            if (1.0 - 3.0 * ev + pv) / 3.0 <= 0.0:
                continue
            m1 = hoop_mu_threshold_from_model(ev, pv, mode="1lpt_analytic")
            m2 = hoop_mu_threshold_from_model(ev, pv, mode="2lpt", N=48, L=24.0)
            mbm = hoop_mu_threshold_from_model(ev, pv, mode="bond_myers")
            thresh_2d.append({
                "e": ev, "p": pv,
                "mu_1lpt": float(m1), "mu_2lpt": float(m2), "mu_bm": float(mbm),
                "ratio_2lpt_over_1lpt": float(m2 / m1), "ratio_bm_over_1lpt": float(mbm / m1),
            })

    mis_check = {}
    for ang_deg in [0, 15, 30, 45]:
        M1_r, M2_r = yoo26_profile_2lpt_tensors(0.2, 0.0, theta_mis_rad=np.deg2rad(ang_deg), N=64, L=24.0)
        mu2_r = hoop_mu_threshold_from_model(0.2, 0.0, mode="2lpt", N=64, L=24.0, theta_mis_rad=np.deg2rad(ang_deg))
        mis_check[str(ang_deg)] = {
            "eig_M1": np.sort(np.linalg.eigvalsh(M1_r)).tolist(),
            "eig_M2": np.sort(np.linalg.eigvalsh(M2_r)).tolist(),
            "mu_th_2lpt": float(mu2_r),
        }

    with open(os.path.join(HERE, "triaxial_thresholds_p0.csv"), "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(thresh_p0[0].keys()))
        wr.writeheader()
        wr.writerows(thresh_p0)

    # ------------------------------------------------------------------
    # Figures
    # ------------------------------------------------------------------
    print("[5/5] Generating figures & saving results_main.json...")
    sh_arr = np.array(sh_grid)
    ks = [f"{s:.0e}" if s < 1e-2 else f"{s:.3f}" for s in sh_grid]
    colors = {"0.99": "royalblue", "0.80": "darkorange", "0.70": "forestgreen", "0.64": "crimson"}

    # Fig 1: Left = 2LPT/1LPT abundance enhancement (solid: uncut l3>0; dashed: compact l3>=0.10)
    #        Right = Convergent two-regime lambda_3-tail of Eq. (40) across sigma_h* = 1e-2, 1e-4, 1e-6
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.6))
    for g_lab, col in colors.items():
        b1_u = np.array([res_uncut_1[g_lab][k]["beta"] for k in ks])
        b2_u = np.array([res_uncut_2res[g_lab][k]["beta"] for k in ks])
        b1_c = np.array([res_comp_1[g_lab][k]["beta"] for k in ks])
        b2_c = np.array([res_comp_2res[g_lab][k]["beta"] for k in ks])
        g_ex = bases[g_lab].gamma
        ax1.semilogx(sh_arr, b2_u / np.maximum(b1_u, 1e-300), marker="o", ms=4.2, lw=1.9, color=col,
                     label=rf"$\gamma={g_ex:.2f}$ (uncut $\lambda_3>0$)")
        if g_lab != "0.99":
            ax1.semilogx(sh_arr, b2_c / np.maximum(b1_c, 1e-300), ls="--", marker="s", ms=3.2, lw=1.35, color=col, alpha=0.80)
    ax1.plot([], [], "k--", lw=1.35, label=r"Dashed: compact $\lambda_3\geq 0.10$")
    ax1.axhline(mono_2lpt_boost_exact, color="k", ls=":", lw=1.4,
                label=rf"Analytic $\gamma=1$ ($e\to 0$: {mono_2lpt_boost_exact:.2f}$\times$)")
    ax1.set_xlabel(r"Horizon-entry variance $\sigma_h^*$")
    ax1.set_ylabel(r"Enhancement $\beta_{\rm 2LPT+res} / \beta_{\rm 1LPT}$")
    ax1.set_title(r"2LPT Abundance Enhancement: Uncut ($\lambda_3>0$) vs $\lambda_3\geq 0.10$")
    ax1.grid(alpha=0.3, which="both")
    ax1.legend(fontsize=7.3, loc="lower left")

    sh_styles = [("1e-02", "crimson", "o"), ("1e-04", "darkorange", "s"), ("1e-06", "navy", "^")]
    for k_sh, col, mk in sh_styles:
        rows = l3_tail[k_sh]
        l3s = np.array([r["l3"] for r in rows])
        dbs = np.array([r["dbeta_dlnl3_over_sh5"] for r in rows])
        exp_str = k_sh.replace("1e-0", "10^{-") + "}"
        ax2.loglog(l3s, dbs, marker=mk, ms=4.2, lw=1.9, color=col,
                   label=rf"$\sigma_h^* = {exp_str}$")
    # Reference lambda_3^(+3/2) decay slope aligned to sh*=1e-2 tail
    l3_ref = np.array([1e-7, 1e-4])
    ax2.loglog(l3_ref, 1.10e7 * (l3_ref ** 1.5), "k--", lw=1.3, alpha=0.75, label=r"$\propto \lambda_3^{+3/2}$ (convergent)")
    ax2.set_ylim(1e-4, 5e3)
    ax2.set_xlabel(r"Smallest Hessian eigenvalue $\lambda_3$ ($\nu=2,\lambda_1=1,\lambda_2=0.5$)")
    ax2.set_ylabel(r"$d\beta / d\ln\lambda_3 \;/\; \sigma_h^{*5}$ ($\gamma=0.70$, 1LPT)")
    ax2.set_title(r"Absolute Convergence of Eq. (40): Plateau & $\lambda_3\lesssim\sigma_h^{*2}$ Turnover")
    ax2.grid(alpha=0.3, which="both")
    ax2.legend(fontsize=7.8, loc="lower right")
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig1_abundance_1lpt_vs_2lpt.png"), dpi=160)
    plt.close(fig)

    # Fig 2: Left = Collapse spin <a_tilde(t_c)> (uncut vs compact) + tentative 2LPT turnaround diagnostic
    #        Right = Spin PDF at gamma=0.71, sigma_h*=1e-4 (uncut vs compact + tentative t_ta)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.6))
    for g_lab, col in [("0.99", "royalblue"), ("0.70", "forestgreen"), ("0.64", "crimson")]:
        a1_u = np.array([res_uncut_1[g_lab][k]["a_tc_mean"] for k in ks])
        a2_u = np.array([res_uncut_2res[g_lab][k]["a_tc_mean"] for k in ks])
        a2_c = np.array([res_comp_2res[g_lab][k]["a_tc_mean"] for k in ks])
        a2_ta_c = np.array([res_comp_2res[g_lab][k]["a_ta_mean_tentative"] for k in ks])
        g_ex = bases[g_lab].gamma
        ax1.loglog(sh_arr, a1_u, ls=":", lw=1.4, color=col, alpha=0.8)
        ax1.loglog(sh_arr, a2_u, ls="-", lw=2.0, marker="o", ms=3.8, color=col,
                   label=rf"$\gamma={g_ex:.2f}$: $t_c$ 2LPT (uncut)")
        if g_lab != "0.99":
            ax1.loglog(sh_arr, a2_c, ls="--", lw=1.5, marker="s", ms=3.0, color=col, alpha=0.85,
                       label=rf"$\gamma={g_ex:.2f}$: $t_c$ 2LPT ($\lambda_3\geq 0.10$)")
            ax1.loglog(sh_arr, a2_ta_c, ls="-.", lw=1.4, marker="^", ms=3.0, color=col, alpha=0.65,
                       label=rf"$\gamma={g_ex:.2f}$: $t_{{\rm ta}}$ (tentative, $\lambda_3\geq 0.10$)")
    ax1.axhline(1.0, color="k", ls=":", lw=1.2, label=r"Kerr bound $\tilde{a}=1$")
    ax1.set_ylim(2e-5, 2.5)
    ax1.set_xlabel(r"Horizon-entry variance $\sigma_h^*$")
    ax1.set_ylabel(r"Mean spin $\langle \tilde{a} \rangle_{\rm BH}$ (pre-Kerr-cut)")
    ax1.set_title(r"Collapse Spin ($t_c$, dotted: 1LPT) & Tentative $t_{\rm ta}$ Diagnostic")
    ax1.grid(alpha=0.3, which="both")
    ax1.legend(fontsize=6.5, loc="lower right", ncol=2)

    pk_u = spin_pdfs_uncut["g0.70_sh1e-04"]
    pk_c = spin_pdfs_comp["g0.70_sh1e-04"]
    x_la = pk_u["log10_a"]
    ax2.plot(x_la, pk_u["f_1lpt_tc"], ls=":", lw=1.8, color="navy", label=r"1LPT @ $t_c$ (uncut $\lambda_3>0$)")
    ax2.plot(x_la, pk_u["f_2lpt_tc"], ls="-", lw=2.0, color="forestgreen", label=r"2LPT+res @ $t_c$ (uncut $\lambda_3>0$)")
    ax2.plot(x_la, pk_c["f_2lpt_tc"], ls="--", lw=1.8, color="darkorange", label=r"2LPT+res @ $t_c$ ($\lambda_3\geq 0.10$)")
    ax2.plot(x_la, pk_c["f_2lpt_ta_tentative"], ls="-.", lw=1.7, color="crimson", alpha=0.85,
             label=r"2LPT+res @ $t_{\rm ta}$ (tentative, $\lambda_3\geq 0.10$)")
    ax2.axvline(0.0, color="k", ls=":", lw=1.1, label=r"Kerr bound $\tilde{a}=1$")
    ax2.set_xlabel(r"$\log_{10}(\tilde{a})$")
    ax2.set_ylabel(r"$f(\tilde{a}) = N^{-1} dN / d\log_{10}\tilde{a}$")
    ax2.set_title(r"Spin PDF at $\gamma=0.71$, $\sigma_h^*=10^{-4}$")
    ax2.set_xlim(-5.0, 1.5)
    ax2.grid(alpha=0.3)
    ax2.legend(fontsize=7.3, loc="upper right")
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig2_spin_scaling_and_pdf.png"), dpi=160)
    plt.close(fig)

    # Fig 3: Triaxial collapse threshold mu_th(e, p) vs Yoo+26 NR bounds (FIXED eigenframe pairing!)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.6))
    es = [r["e"] for r in thresh_p0]
    ax1.plot(es, [r["mu_1lpt_fft"] for r in thresh_p0], "k--", lw=1.9, marker="s", ms=4, label=r"1LPT + hoop (Yoo+26 Eq. 5.15)")
    ax1.plot(es, [r["mu_2lpt_fft"] for r in thresh_p0], "b-", lw=2.0, marker="o", ms=4, label=r"2LPT (3D FFT) + hoop")
    ax1.plot(es, [r["mu_bond_myers"] for r in thresh_p0], "r-.", lw=2.0, marker="^", ms=4.5, label=r"Bond-Myers ODE + hoop")
    ax1.scatter([0.20], [0.95], marker="x", s=85, color="darkred", lw=2.3, zorder=5)
    ax1.annotate("Dust fluid crash\n(μ ≤ 0.95, 2609.14218)", xy=(0.20, 0.95), xytext=(0.01, 0.72),
                 arrowprops=dict(arrowstyle="->", color="darkred", lw=1.3),
                 fontsize=7.6, color="darkred", bbox=dict(boxstyle="round,pad=0.22", fc="mistyrose", ec="darkred", alpha=0.92))
    ax1.scatter([0.20], [0.05], marker="*", s=120, color="darkgreen", zorder=5, label=r"Particles AH (2609.14218, μ≈0.05)")
    ax1.set_xlabel(r"Ellipticity $e$ ($p=0$)")
    ax1.set_ylabel(r"Threshold amplitude $\mu_{\rm th}$ ($aH = k/\sqrt{6}$)")
    ax1.set_title(r"Triaxial Collapse Threshold in MD ($w=0$)")
    ax1.set_ylim(-0.02, 1.05)
    ax1.grid(alpha=0.3)
    ax1.legend(fontsize=7.4, loc="upper left")

    for pv, col, mk in [(-0.10, "purple", "v"), (0.0, "navy", "o"), (0.10, "darkorange", "^")]:
        pts = [r for r in thresh_2d if abs(r["p"] - pv) < 1e-6]
        ax2.plot([r["e"] for r in pts], [r["ratio_2lpt_over_1lpt"] for r in pts],
                 ls="-", marker=mk, color=col, lw=1.8, label=rf"2LPT/1LPT ($p={pv:+.2f}$)")
        ax2.plot([r["e"] for r in pts], [r["ratio_bm_over_1lpt"] for r in pts],
                 ls="--", marker=mk, color=col, lw=1.3, alpha=0.72, label=rf"BM/1LPT ($p={pv:+.2f}$)")
    ax2.axhline(1.0, color="k", ls=":", lw=1.0)
    ax2.set_xlabel(r"Ellipticity $e$")
    ax2.set_ylabel(r"Threshold ratio $\mu_{\rm th} / \mu_{\rm th}^{\rm 1LPT}$")
    ax2.set_title(r"Nonlinear Shift vs 1LPT Across $(e, p)$")
    ax2.grid(alpha=0.3)
    ax2.legend(fontsize=7.0, ncol=2, loc="lower right")
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig3_triaxial_thresholds_vs_nr.png"), dpi=160)
    plt.close(fig)

    out = {
        "benchmarks": {
            "mono_and_doroshkevich": mono_bench,
            "analytic_mono_2lpt_boost": {
                "f2_sph": f2_sph,
                "kappa_mono_e002_zx": kappa_mono_zx,
                "kappa_mono_e002_zy": kappa_mono_zy,
                "kappa_exact_e0": 4.0 / 35.0,
                "beta_2lpt_over_1lpt_e002_zx": mono_2lpt_boost_zx,
                "beta_2lpt_over_1lpt_exact_e0": mono_2lpt_boost_exact,
            },
            "spherical_collapse_a_c": {
                "1lpt": 3.0, "2lpt": 3.0 * f2_sph,
                "bond_myers_ode": bm_sph_tol["1e-10"], "exact_cycloid": delta_c_exact,
            },
            "bm_ode_tol_conv": bm_sph_tol,
            "alpha_ellip_sum_err": alpha_sum_err,
            "harada2017_eq60_coeff": h17_coeff,
            "ye25_tables_benchmark": ye25_bench,
        },
        "lambda3_tail_convergence_gamma070": l3_tail,
        "lambda3_tail_convergence_2lpt_g070_sh1e2": l3_tail_2lpt,
        "exact_grid_gammas": {k: {"gamma": v.gamma, "q0s": v.q0s, "N": v.N, "L": v.L} for k, v in bases.items()},
        "peak_mc_uncut_1lpt": res_uncut_1,
        "peak_mc_uncut_2lpt_meanfield": res_uncut_2mf,
        "peak_mc_uncut_2lpt_full_res": res_uncut_2res,
        "peak_mc_compact_l3ge010_1lpt": res_comp_1,
        "peak_mc_compact_l3ge010_2lpt_meanfield": res_comp_2mf,
        "peak_mc_compact_l3ge010_2lpt_full_res": res_comp_2res,
        "strata_details_g070": strata_details_g070,
        "cutoff_sensitivity_g070": cutoff_sens,
        "spin_pdfs_uncut": spin_pdfs_uncut,
        "spin_pdfs_compact_l3ge010": spin_pdfs_comp,
        "hr_3d_volume_diagnostics": hr_diags,
        "convergence_mc_uncut_g070_sh1e6": conv_mc_uncut,
        "convergence_mc_compact_g070_sh1e6": conv_mc_comp,
        "convergence_fft_grid": conv_grid,
        "triaxial_thresholds_p0": thresh_p0,
        "triaxial_thresholds_2d": thresh_2d,
        "misalignment_rot_invariance": mis_check,
        "turnaround_reversal_status": "tentative (truncated-2LPT central-tensor diagnostic only)",
        "runtime_s": float(time.time() - t0),
    }
    with open(os.path.join(HERE, "results_main.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"DONE in {time.time() - t0:.1f}s -> submission/results_main.json")


if __name__ == "__main__":
    main()

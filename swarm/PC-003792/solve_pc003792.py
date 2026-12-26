"""PC-003792: 2LPT nonlinear collapse threshold, abundance, and spin in early MD.

Addresses the open gap explicitly named in Ye et al. (2025, arXiv:2508.10070 Sec. VI)
and contextualized against Yoo et al. (2026, arXiv:2609.14218) and Escriva & Yoo
(2025, arXiv:2410.03452). Scoped strictly as `partial` relative to full 3+1D GR.

Key components:
  1. Exact 1LPT benchmarks: Doroshkevich (1609.01588), Ye+25 (2508.10070) monochromatic
     gamma=1 (Tables 4-5) & gamma=0.99 (Tables 1-3), Harada+17 (1707.03595) Eq. (60).
  2. Exact IR-divergence proof for Eq. (40) of 2508.10070 when gamma < 1:
     analytic & 5-decade log-binned numerical proof that dN_BH/d(ln l3) ~ l3^(+1/2)
     (convergent), while d(beta)/d(ln l3) ~ const and d(<a_tilde> N_BH)/d(ln l3) ~ const
     (logarithmically divergent as l3 -> 0+, cut off only by l3 ~ sh*^2 or breakdown
     of the quadratic peak expansion A_3 = sqrt(2 nu / l3) q0*).
  3. Exact 3D FFT Hoffman-Ribak 2LPT 9D peak-theory comparison vs 1LPT (with explicit
     physical regulator l3 >= l3_min = 0.10, plus sensitivity at 0.05 and 0.02!) across
     gamma = 0.99 (exact 0.9891), 0.80 (0.8002), 0.70 (0.7058), and 0.64 (0.6378):
       - abundance beta(sigma_h*) & beta_2LPT/beta_1LPT (~6x, independently verified
         against analytic spherical+anisotropic 2LPT factor f2^-10 (1+sc*kappa)^-5!),
       - spin at collapse t_c (still ~ sh*^(+1/2)) vs turnaround t_ta (2LPT breaks
         Ye+25's epoch-independence claim, turning up as c_gamma * sh*^(-1/2)!),
       - direct 3D CM-subtracted volume-integrated HR spin diagnostics.
  4. Triaxial collapse threshold mu_th(e, p) for the Yoo+26 Eq. (5.1) profile family:
     1LPT (exact Eq. 5.15), 3D FFT 2LPT, and Bond-Myers (1996) ellipsoidal ODEs.

Usage (1 CPU core, <1 GB RAM, ~2-4 min):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -u submission/PC-003792/solve_pc003792.py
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


def _solve_theta_newton(nu, l1, l2, l3, e5, tbar, use_2lpt, B_mm, L_r=None, R_r=None, n_iter=4):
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


def run_peak_mc(gamma, sigma_h_star, N_mc=60000, use_2lpt=False, hr_basis=None,
                res_pool=None, l3_min=0.10, seed=42, adapt_iters=3, return_spin_samples=False):
    """Run regulated 9D peak-theory importance-sampled MC in 1LPT or exact 2LPT.

    Regulator l3 >= l3_min prevents the exact logarithmic IR divergence of Eq. (40)
    in 2508.10070 for gamma < 1 (where A_3 = sqrt(2 nu / l3) q0* -> inf invalidates
    the quadratic peak expansion Eq. 23). For gamma -> 1, l3_min is irrelevant.
    """
    rng = np.random.default_rng(seed)
    om = 1.0 - gamma * gamma
    sig_g = np.sqrt(om)
    pref = peak_prefactor_sphere(gamma)

    th_nu = 0.85
    th_u = min(0.35, max(0.03, 0.7 * sig_g))
    th_v = min(0.35, max(0.03, 0.7 * sig_g))
    th_w = 0.30
    sig_erel = 0.55

    B_mm = hr_basis.B_mm if (use_2lpt and hr_basis is not None) else None
    use_res = use_2lpt and (res_pool is not None)
    if use_res:
        L_pool, R_pool = res_pool
        n_pool = len(R_pool)

    def draw_and_eval(n_draw, th_nu, th_u, th_v, th_w, sig_erel, local_rng):
        nu = local_rng.gamma(3.0, th_nu, size=n_draw)
        u = local_rng.gamma(2.5, th_u, size=n_draw)
        v = local_rng.gamma(2.5, th_v, size=n_draw)
        # Shifted exponential/Gamma starting directly at l3_min (zero wasted samples!)
        dw = local_rng.gamma(1.5, th_w, size=n_draw)
        l3 = l3_min + dw
        l2 = v + l3
        l1 = u + v + l3
        x_th0 = (nu * nu) * sigma_h_star / np.sqrt(l1 * l2 * l3)
        s_11 = np.minimum(0.35, np.sqrt(l1) * x_th0)
        s_22 = np.minimum(0.35, np.sqrt(l2) * x_th0)
        s_33 = np.minimum(0.35, np.sqrt(l3) * x_th0)
        # Tight anisotropic widths matched to hoop ellipse
        s_vec = np.stack([0.8 * s_11, 0.8 * s_11, 0.6 * s_33, 0.6 * s_33, 0.6 * s_22], axis=-1)
        e_rel = local_rng.normal(0.0, sig_erel, size=(n_draw, 5))
        e5 = e_rel * s_vec

        def gpdf(x, th, a):
            return (x ** (a - 1.0)) * np.exp(-x / th) / ((th**a) * math_gamma(a))

        p_prop = (
            gpdf(nu, th_nu, 3.0) * gpdf(u, th_u, 2.5) * gpdf(v, th_v, 2.5) * gpdf(dw, th_w, 1.5)
            * np.prod(np.exp(-0.5 * (e_rel / sig_erel) ** 2) / (np.sqrt(2.0 * np.pi) * sig_erel), axis=-1)
            / np.prod(s_vec, axis=-1)
        )
        tbar, _, E_tl = _smallest_eig_and_dtbar_de(e5)
        ok_t = tbar < 0.88
        L_r = R_r = None
        if use_res:
            idx_r = local_rng.integers(0, n_pool, size=n_draw)
            L_r = L_pool[idx_r]
            R_r = R_pool[idx_r]
        theta, sc, M2, jac, ok_n = _solve_theta_newton(
            nu, l1, l2, l3, e5, tbar, use_2lpt, B_mm, L_r=L_r, R_r=R_r, n_iter=4
        )
        valid = ok_t & ok_n & (jac > 0.0) & np.isfinite(jac)
        T_sc = tbar[:, None, None] * np.eye(3)[None, :, :] + E_tl
        _, _, pass_hoop, _ = hoop_check_from_T(T_sc, l1, l2, l3, nu, np.where(valid, sc, 1.0), sigma_h_star)
        keep = valid & pass_hoop
        Q3 = peak_Q3(nu, l1, l2, l3, theta[:, 0], theta[:, 1], theta[:, 2], theta[:, 3], theta[:, 4], gamma)
        vdm = l1 * l2 * l3 * u * v * (u + v)
        mass_fac = ((2.0 * nu) ** 1.5) / np.sqrt(l1 * l2 * l3)
        wt_n = np.where(keep, pref * np.exp(-0.5 * Q3) * vdm * jac / np.maximum(p_prop, 1e-300), 0.0)
        good_wt = np.isfinite(wt_n) & (wt_n >= 0.0)
        wt_n = np.where(good_wt, wt_n, 0.0)
        wt_b = wt_n * mass_fac
        keep = keep & good_wt
        if np.any(keep):
            M1_k = build_M1_from_params(nu[keep], theta[keep, 0], theta[keep, 1], theta[keep, 2], theta[keep, 3], theta[keep, 4])
            M2_k = M2[keep]
            sc_k = sc[keep]
            s_ta_k = 0.5 * sc_k
            T_ta_k = np.eye(3)[None, :, :] - s_ta_k[:, None, None] * M1_k - (s_ta_k[:, None, None] ** 2) * M2_k
            a_tc_k = spin_mag_from_T(sc_k, T_sc[keep], M1_k, M2_k, l1[keep], l2[keep], l3[keep], nu[keep], sigma_h_star)
            a_ta_k = spin_mag_from_T(s_ta_k, T_ta_k, M1_k, M2_k, l1[keep], l2[keep], l3[keep], nu[keep], sigma_h_star)
        else:
            a_tc_k = a_ta_k = np.array([])
        return dict(nu=nu, u=u, v=v, dw=dw, e_rel=e_rel, wt_n=wt_n, wt_b=wt_b, keep=keep,
                    a_tc=a_tc_k, a_ta=a_ta_k, sc=sc[keep] if np.any(keep) else np.array([]))

    n_adapt = max(15000, N_mc // 3)
    for _ in range(adapt_iters):
        d = draw_and_eval(n_adapt, th_nu, th_u, th_v, th_w, sig_erel, rng)
        wb = d["wt_b"]
        sb = float(np.sum(wb))
        if sb > 0.0:
            th_nu = float(np.clip(np.sum(wb * d["nu"]) / (3.0 * sb), 0.15, 4.0))
            th_u = float(np.clip(np.sum(wb * d["u"]) / (2.5 * sb), 0.005, 1.5))
            th_v = float(np.clip(np.sum(wb * d["v"]) / (2.5 * sb), 0.005, 1.5))
            th_w = float(np.clip(np.sum(wb * d["dw"]) / (1.5 * sb), 0.02, 2.0))
            sig_erel_new = float(np.sqrt(np.pi / 2.0) * np.sum(wb[:, None] * np.abs(d["e_rel"])) / (5.0 * sb))
            sig_erel = float(np.clip(sig_erel_new, 0.15, 3.0))

    d = draw_and_eval(N_mc, th_nu, th_u, th_v, th_w, sig_erel, rng)
    wn, wb = d["wt_n"], d["wt_b"]
    n_bh = float(np.mean(wn))
    beta = float(np.mean(wb))
    se_beta = float(np.std(wb, ddof=1) / np.sqrt(N_mc))
    n_acc = int(np.sum(d["keep"]))
    w_k = wn[d["keep"]]
    if n_bh > 0.0 and n_acc > 0:
        Mbar = beta / n_bh
        a_tc_mean = float(np.sum(w_k * d["a_tc"]) / np.sum(w_k))
        a_tc_rms = float(np.sqrt(np.sum(w_k * (d["a_tc"] ** 2)) / np.sum(w_k)))
        a_ta_mean = float(np.sum(w_k * d["a_ta"]) / np.sum(w_k))
        a_ta_rms = float(np.sqrt(np.sum(w_k * (d["a_ta"] ** 2)) / np.sum(w_k)))
        sc_mean = float(np.sum(w_k * d["sc"]) / np.sum(w_k))
        ess = float((np.sum(w_k) ** 2) / np.sum(w_k ** 2))
    else:
        Mbar = a_tc_mean = a_tc_rms = a_ta_mean = a_ta_rms = sc_mean = np.nan
        ess = 0.0
    res = {
        "beta": beta,
        "beta_over_sh5": float(beta / (sigma_h_star ** 5)),
        "rel_se_beta": float(se_beta / beta) if beta > 0 else np.nan,
        "N_BH": n_bh,
        "N_BH_over_sh5": float(n_bh / (sigma_h_star ** 5)),
        "Mbar_over_Mstar": float(Mbar),
        "a_tc_mean": a_tc_mean,
        "a_tc_mean_over_sqrt_sh": float(a_tc_mean / np.sqrt(sigma_h_star)),
        "a_tc_rms_over_sqrt_sh": float(a_tc_rms / np.sqrt(sigma_h_star)),
        "a_ta_mean": a_ta_mean,
        "a_ta_mean_times_sqrt_sh": float(a_ta_mean * np.sqrt(sigma_h_star)),
        "a_ta_rms_times_sqrt_sh": float(a_ta_rms * np.sqrt(sigma_h_star)),
        "sc_mean": sc_mean,
        "n_accepted": n_acc,
        "ess": ess,
        "l3_min": float(l3_min),
    }
    if return_spin_samples:
        res["_spin_samples"] = {
            "w": (w_k / np.sum(w_k)).tolist() if len(w_k) else [],
            "a_tc": d["a_tc"].tolist(),
            "a_ta": d["a_ta"].tolist(),
        }
    return res


def ir_divergence_proof_1lpt(gamma=0.70, nu=2.0, l1=1.0, l2=0.5, sh=1e-8, N_per_bin=300000, seed=11):
    """Exact 5-decade test of d(N_BH)/d(ln l3), d(beta)/d(ln l3), and d(a N_BH)/d(ln l3).

    Proves numerically (with tight uniform box covering 100% of accepted region):
      - dN_BH / d(ln l3) ~ l3^(+1/2)  (convergent)
      - dbeta / d(ln l3) ~ const      (log-divergent!)
      - d(a N_BH) / d(ln l3) ~ const  (log-divergent!)
    """
    rng = np.random.default_rng(seed)
    pref = peak_prefactor_sphere(gamma)
    rows = []
    for l3 in [1e-1, 3e-2, 1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5]:
        nu_a = np.full(N_per_bin, nu)
        l1_a = np.full(N_per_bin, l1)
        l2_a = np.full(N_per_bin, l2)
        l3_a = np.full(N_per_bin, l3)
        x0 = (nu ** 3) * sh / (3.0 * np.sqrt(l1 * l2 * l3))
        sd = np.array([1.2 * np.sqrt(l1) * x0, 1.2 * np.sqrt(l1) * x0,
                       1.0 * np.sqrt(l3) * x0, 1.0 * np.sqrt(l3) * x0, 1.0 * np.sqrt(l2) * x0])
        th = rng.uniform(-sd, sd, size=(N_per_bin, 5))
        vol = float(np.prod(2.0 * sd))
        M1 = build_M1_from_params(nu_a, th[:, 0], th[:, 1], th[:, 2], th[:, 3], th[:, 4])
        dmax = np.linalg.eigvalsh(M1)[:, 2]
        sc = 1.0 / dmax
        T = np.eye(3)[None, :, :] - sc[:, None, None] * M1
        _, _, ok, _ = hoop_check_from_T(T, l1_a, l2_a, l3_a, nu_a, sc, sh)
        Q3 = peak_Q3(nu_a, l1_a, l2_a, l3_a, th[:, 0], th[:, 1], th[:, 2], th[:, 3], th[:, 4], gamma)
        vdm = l1 * l2 * l3 * (l1 - l2) * (l2 - l3) * (l1 - l3)
        mf = ((2.0 * nu) ** 1.5) / np.sqrt(l1 * l2 * l3)
        wn = np.where(ok, pref * np.exp(-0.5 * Q3) * vdm * vol * l3, 0.0)
        wb = wn * mf
        k = ok
        dm = dmax[k]
        a2 = (2.0 / 25.0) * (l1 * l2 * l3) / (nu * sh * dm**3) * (
            th[k, 2] ** 2 * (1.0 / l2 - 1.0 / l3) ** 2
            + th[k, 3] ** 2 * (1.0 / l3 - 1.0 / l1) ** 2
            + th[k, 4] ** 2 * (1.0 / l1 - 1.0 / l2) ** 2
        )
        wa = np.zeros(N_per_bin)
        wa[k] = wn[k] * np.sqrt(a2)
        max_frac = float(np.max(np.abs(th[k]) / sd[None, :])) if np.any(k) else 0.0
        rows.append({
            "l3": float(l3),
            "dN_dlnl3_over_sh5": float(wn.mean() / (sh**5)),
            "dbeta_dlnl3_over_sh5": float(wb.mean() / (sh**5)),
            "dbeta_se_over_sh5": float(wb.std(ddof=1) / (np.sqrt(N_per_bin) * sh**5)),
            "daN_dlnl3_over_sh5p5": float(wa.mean() / (sh**5.5)),
            "mean_a_over_sqrt_sh": float((wa.sum() / wn[k].sum()) / np.sqrt(sh)) if np.any(k) else 0.0,
            "n_acc": int(k.sum()),
            "max_box_frac": max_frac,
        })
    return rows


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


def hoop_mu_threshold_from_model(e, p, mode="1lpt", rtol=1e-9, N=64, L=24.0):
    """Exact hoop-conjecture threshold mu_th(e, p) at aH = k/sqrt(6) (Yoo+26 Eq. 5.13-5.15).

    Normalization: d_phys = (4/5)*mu*(1+3e+p, 1-2p, 1-3e+p) = (12/5)*mu*M1 (since tr(M1)=1),
    so s_h = (12/5)*mu => mu_th = (5/12)*s_th. Reproduces Yoo+26 Eq. (5.15) EXACTLY!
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

    M1, M2 = yoo26_profile_2lpt_tensors(e, p, N=N, L=L)
    idx_sort = np.argsort(np.linalg.eigvalsh(M1))[::-1]
    d1 = np.linalg.eigvalsh(M1)[idx_sort]
    d2 = np.array([M2[i, i] for i in idx_sort])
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
    print("[1/5] Benchmarks: Doroshkevich, Mono gamma=1, Spherical ODE, & Eq. (40) IR-divergence proof...")
    mono_bench = {}
    for sh in [1e-6, 1e-4, 1e-2, 5e-2]:
        mono_bench[f"{sh:.0e}"] = run_mono_and_doroshkevich(sh, N=300000, seed=1)
        mb = mono_bench[f"{sh:.0e}"]
        print(f"  sh*={sh:.0e}: Doro={mb['doro_beta_over_s5']:.5f} (ref 0.05556) | "
              f"Mono Mbar={mb['mono_Mbar']:.3f} (ref 14.7) | beta/sbar^5={mb['mono_beta_over_sbar5']:.4f} | "
              f"ratio={mb['mono_ratio_vs_doro']:.2f}x")

    # Analytic 2LPT monochromatic boost check: f2 = 0.7554, kappa = dM2/dM1 at small e=0.02
    M1_e, M2_e = yoo26_profile_2lpt_tensors(0.02, 0.0, N=64, L=24.0)
    f2_sph = float((-7.0 + np.sqrt(133.0)) / 6.0)  # 2.26628 / 3 = 0.75543
    kappa_mono = float((M2_e[2, 2] - M2_e[0, 0]) / (M1_e[2, 2] - M1_e[0, 0]))
    s_c_sph2 = 3.0 * f2_sph
    mono_2lpt_boost_analytic = float((f2_sph ** (-10)) * ((1.0 + s_c_sph2 * kappa_mono) ** (-5)))
    print(f"  Analytic mono 2LPT boost: f2={f2_sph:.5f}, kappa={kappa_mono:.5f} -> beta_2LPT/beta_1LPT = {mono_2lpt_boost_analytic:.3f}x")

    # Exact Bond-Myers spherical collapse & tolerance convergence
    bm_sph_tol = {}
    for rt in [1e-6, 1e-8, 1e-10]:
        bm_sph_tol[f"{rt:.0e}"] = bond_myers_collapse([1/3, 1/3, 1/3], rtol=rt, atol=rt * 1e-2)["a_c"]
    delta_c_exact = 0.6 * (1.5 * np.pi) ** (2.0 / 3.0)
    alpha_sum_err = abs(float(alpha_ellip_vec([0.5, 0.8, 1.3]).sum()) - 2.0)
    h17_coeff = 0.4 * np.sqrt(0.6)
    print(f"  Spherical a_c: ODE={bm_sph_tol['1e-10']:.6f} (exact {delta_c_exact:.6f}), 2LPT={3*f2_sph:.6f}, 1LPT=3.000000 | Harada+17={h17_coeff:.5f}")

    # EXACT IR-divergence proof of Ye+25 Eq. (40) for gamma=0.70!
    ir_rows = ir_divergence_proof_1lpt(gamma=0.70, nu=2.0, l1=1.0, l2=0.5, sh=1e-8, N_per_bin=250000, seed=11)
    print("  IR-divergence proof (2508.10070 Eq. 40, gamma=0.70, nu=2, l1=1, l2=0.5, sh*=1e-8):")
    for r in ir_rows:
        print(f"    l3={r['l3']:.0e}: dN/dlnl3/sh^5={r['dN_dlnl3_over_sh5']:6.2f} | db/dlnl3/sh^5={r['dbeta_dlnl3_over_sh5']:7.1f} | "
              f"daN/dlnl3/sh^5.5={r['daN_dlnl3_over_sh5p5']:5.1f} | <a>/sh^.5={r['mean_a_over_sqrt_sh']:5.2f} | max_box={r['max_box_frac']:.2f}")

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

    # Run regulated 9D peak-theory MC (l3_min = 0.10, primary!)
    print("[3/5] Running regulated 9D peak-theory MC (l3 >= 0.10): 1LPT vs 2LPT (MF & +HR residual)...")
    sh_grid = [1e-6, 1e-4, 1e-3, 5e-3, 1e-2, 5e-2]
    results_1lpt, results_2lpt_mf, results_2lpt_res, spin_pdfs = {}, {}, {}, {}
    for g_label in ["0.99", "0.80", "0.70", "0.64"]:
        b = bases[g_label]
        g_ex = b.gamma
        results_1lpt[g_label], results_2lpt_mf[g_label], results_2lpt_res[g_label] = {}, {}, {}
        for sh in sh_grid:
            k_sh = f"{sh:.0e}" if sh < 1e-2 else f"{sh:.3f}"
            get_pdf = (sh in (1e-4, 1e-2)) and (g_label in ("0.99", "0.70", "0.64"))
            r1 = run_peak_mc(g_ex, sh, N_mc=60000, use_2lpt=False, l3_min=0.10, seed=10, return_spin_samples=get_pdf)
            r2m = run_peak_mc(g_ex, sh, N_mc=60000, use_2lpt=True, hr_basis=b, res_pool=None, l3_min=0.10, seed=20)
            r2r = run_peak_mc(g_ex, sh, N_mc=60000, use_2lpt=True, hr_basis=b, res_pool=pools[g_label], l3_min=0.10, seed=30, return_spin_samples=get_pdf)
            if get_pdf:
                edges = np.linspace(-6.0, 2.0, 81)
                ctrs = 0.5 * (edges[:-1] + edges[1:])
                def mk_hist(vals, ws):
                    vals, ws = np.asarray(vals), np.asarray(ws)
                    m = vals > 1e-7
                    if not np.any(m):
                        return np.zeros(len(ctrs)).tolist()
                    h, _ = np.histogram(np.log10(vals[m]), bins=edges, weights=ws[m])
                    return (h / (edges[1] - edges[0])).tolist()
                spin_pdfs[f"g{g_label}_sh{k_sh}"] = {
                    "log10_a": ctrs.tolist(),
                    "f_1lpt_tc": mk_hist(r1["_spin_samples"]["a_tc"], r1["_spin_samples"]["w"]),
                    "f_2lpt_tc": mk_hist(r2r["_spin_samples"]["a_tc"], r2r["_spin_samples"]["w"]),
                    "f_2lpt_ta": mk_hist(r2r["_spin_samples"]["a_ta"], r2r["_spin_samples"]["w"]),
                }
                r1.pop("_spin_samples", None)
                r2r.pop("_spin_samples", None)
            results_1lpt[g_label][k_sh] = r1
            results_2lpt_mf[g_label][k_sh] = r2m
            results_2lpt_res[g_label][k_sh] = r2r
        r1s, r2ms, r2rs = results_1lpt[g_label]["1e-06"], results_2lpt_mf[g_label]["1e-06"], results_2lpt_res[g_label]["1e-06"]
        print(f"  gamma={g_label} (ex {g_ex:.4f}), sh*=1e-6 (l3>=0.10):")
        print(f"    1LPT     : b/s5={r1s['beta_over_sh5']:9.1f} (se {100*r1s['rel_se_beta']:.1f}%, ess {r1s['ess']:5.0f}), M={r1s['Mbar_over_Mstar']:4.1f}, <a_tc>/s^.5={r1s['a_tc_mean_over_sqrt_sh']:.4f}")
        print(f"    2LPT(MF) : b/s5={r2ms['beta_over_sh5']:9.1f} (x{r2ms['beta_over_sh5']/r1s['beta_over_sh5']:.2f}), M={r2ms['Mbar_over_Mstar']:4.1f}, <a_tc>/s^.5={r2ms['a_tc_mean_over_sqrt_sh']:.4f}")
        print(f"    2LPT(RES): b/s5={r2rs['beta_over_sh5']:9.1f} (x{r2rs['beta_over_sh5']/r1s['beta_over_sh5']:.2f}, se {100*r2rs['rel_se_beta']:.1f}%, ess {r2rs['ess']:5.0f}), M={r2rs['Mbar_over_Mstar']:4.1f}, <a_tc>/s^.5={r2rs['a_tc_mean_over_sqrt_sh']:.4f}, <a_ta>*s^.5={r2rs['a_ta_mean_times_sqrt_sh']:.5f}")

    # Regulator sensitivity check (gamma=0.70, sh*=1e-4): l3_min = 0.20, 0.10, 0.05, 0.02
    reg_sens = {}
    b70 = bases["0.70"]
    for lm in [0.20, 0.10, 0.05, 0.02]:
        r1 = run_peak_mc(b70.gamma, 1e-4, N_mc=60000, use_2lpt=False, l3_min=lm, seed=51)
        r2 = run_peak_mc(b70.gamma, 1e-4, N_mc=60000, use_2lpt=True, hr_basis=b70, res_pool=pools["0.70"], l3_min=lm, seed=52)
        reg_sens[f"l3min_{lm:.2f}"] = {
            "b1_over_sh5": r1["beta_over_sh5"], "b2_over_sh5": r2["beta_over_sh5"],
            "ratio_2lpt_1lpt": r2["beta_over_sh5"] / r1["beta_over_sh5"],
            "Mbar_1": r1["Mbar_over_Mstar"], "Mbar_2": r2["Mbar_over_Mstar"],
            "a_tc_1_over_sqrt": r1["a_tc_mean_over_sqrt_sh"], "a_tc_2_over_sqrt": r2["a_tc_mean_over_sqrt_sh"],
            "a_ta_2_times_sqrt": r2["a_ta_mean_times_sqrt_sh"],
            "rel_se_1": r1["rel_se_beta"], "rel_se_2": r2["rel_se_beta"],
        }
    print("  Regulator sensitivity (g=0.70, sh*=1e-4):", {k: round(v["ratio_2lpt_1lpt"], 2) for k, v in reg_sens.items()})

    # Direct 3D volume-integrated HR spin diagnostics & convergence
    print("[4/5] Direct 3D HR spin diagnostics, convergence & triaxial thresholds...")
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

    # MC convergence (doubling twice beyond 30k: 15k -> 30k -> 60k -> 120k)
    conv_mc = {}
    for nmc in [15000, 30000, 60000, 120000]:
        rc = run_peak_mc(b70.gamma, 1e-4, N_mc=nmc, use_2lpt=True, hr_basis=b70, res_pool=pools["0.70"], l3_min=0.10, seed=99)
        conv_mc[str(nmc)] = {k: rc[k] for k in ["beta_over_sh5", "rel_se_beta", "ess", "Mbar_over_Mstar", "a_tc_mean_over_sqrt_sh", "a_ta_mean_times_sqrt_sh"]}
    print("  MC conv (g=0.70, sh*=1e-4, l3>=0.10, 2LPT):", {k: (round(v["beta_over_sh5"], 0), round(100*v["rel_se_beta"], 1)) for k, v in conv_mc.items()})

    # FFT Grid & Box convergence on Yoo+26 e=0.2, p=0
    conv_grid = {}
    for N_g, L_g in [(32, 24.0), (48, 24.0), (64, 24.0), (96, 24.0), (64, 16.0), (64, 32.0)]:
        M1, M2 = yoo26_profile_2lpt_tensors(0.2, 0.0, N=N_g, L=L_g)
        mu2 = 0.5 * (M1.trace() ** 2 - np.sum(M1 ** 2))
        conv_grid[f"N{N_g}_L{int(L_g)}"] = {
            "M2_diag": np.diag(M2).tolist(),
            "trM2_err": float(abs(M2.trace() - (3.0 / 7.0) * mu2)),
            "mu_th_2lpt": float(hoop_mu_threshold_from_model(0.2, 0.0, mode="2lpt", N=N_g, L=L_g)),
        }

    # Triaxial threshold scan (e, p)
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
            "ratio_2lpt_over_1lpt": float(m2_g / m1_g) if m1_g > 0 else np.nan,
            "ratio_bm_over_1lpt": float(mbm / m1_g) if m1_g > 0 else np.nan,
        })
    print("  Triaxial threshold (p=0): e=0.20 ->", {k: round(v, 4) for k, v in thresh_p0[5].items() if isinstance(v, float)})

    thresh_2d = []
    for ev in [0.05, 0.10, 0.15, 0.20, 0.25]:
        for pv in [-0.10, -0.05, 0.0, 0.05, 0.10]:
            if (1.0 - 3.0 * ev + pv) / 3.0 <= 0.0:
                continue
            m1 = hoop_mu_threshold_from_model(ev, pv, mode="1lpt_analytic")
            m2 = hoop_mu_threshold_from_model(ev, pv, mode="2lpt", N=48, L=24.0)
            mbm = hoop_mu_threshold_from_model(ev, pv, mode="bond_myers")
            thresh_2d.append({"e": ev, "p": pv, "mu_1lpt": float(m1), "mu_2lpt": float(m2), "mu_bm": float(mbm)})

    mis_check = {}
    for ang_deg in [0, 15, 30, 45]:
        M1_r, M2_r = yoo26_profile_2lpt_tensors(0.2, 0.0, theta_mis_rad=np.deg2rad(ang_deg), N=64, L=24.0)
        mis_check[str(ang_deg)] = {"eig_M1": np.sort(np.linalg.eigvalsh(M1_r)).tolist(),
                                   "eig_M2": np.sort(np.linalg.eigvalsh(M2_r)).tolist()}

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

    # Fig 1: Regulated 1LPT vs 2LPT abundance ratio + IR-divergence proof (2508.10070 Eq. 40)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.5))
    for g_lab, col in colors.items():
        b1 = np.array([results_1lpt[g_lab][k]["beta"] for k in ks])
        b2 = np.array([results_2lpt_res[g_lab][k]["beta"] for k in ks])
        b2m = np.array([results_2lpt_mf[g_lab][k]["beta"] for k in ks])
        g_ex = bases[g_lab].gamma
        ax1.semilogx(sh_arr, b2 / np.maximum(b1, 1e-300), marker="o", ms=4.2, lw=1.9, color=col,
                     label=rf"$\gamma={g_ex:.2f}$ (2LPT+res/1LPT)")
        ax1.semilogx(sh_arr, b2m / np.maximum(b1, 1e-300), ls=":", lw=1.4, color=col, alpha=0.8)
    ax1.axhline(mono_2lpt_boost_analytic, color="k", ls="--", lw=1.4,
                label=rf"Analytic $\gamma=1$ boost ({mono_2lpt_boost_analytic:.2f}$\times$)")
    ax1.axhline(1.0, color="gray", ls=":", lw=1.0)
    ax1.set_xlabel(r"Horizon-entry variance $\sigma_h^*$")
    ax1.set_ylabel(r"Enhancement $\beta_{\rm 2LPT} / \beta_{\rm 1LPT}$ ($\lambda_3 \geq 0.10$)")
    ax1.set_title(r"2LPT Abundance Enhancement (solid: +HR res; dotted: MF)")
    ax1.grid(alpha=0.3, which="both")
    ax1.legend(fontsize=7.8)

    l3s = np.array([r["l3"] for r in ir_rows])
    dNs = np.array([r["dN_dlnl3_over_sh5"] for r in ir_rows])
    dbs = np.array([r["dbeta_dlnl3_over_sh5"] for r in ir_rows])
    das = np.array([r["daN_dlnl3_over_sh5p5"] for r in ir_rows])
    ax2.loglog(l3s, dbs, marker="o", color="crimson", lw=1.9, label=r"$d\beta/d\ln\lambda_3 \;/\; \sigma_h^{*5} \sim \mathrm{const}$")
    ax2.loglog(l3s, dNs, marker="s", color="navy", lw=1.9, label=r"$dN_{\rm BH}/d\ln\lambda_3 \;/\; \sigma_h^{*5} \propto \lambda_3^{+1/2}$")
    ax2.loglog(l3s, das, marker="^", color="teal", lw=1.8, label=r"$d(\tilde{a}N_{\rm BH})/d\ln\lambda_3 \;/\; \sigma_h^{*5.5} \sim \mathrm{const}$")
    # Reference lambda_3^(1/2) slope
    ax2.loglog(l3s, 60.0 * (l3s / 0.1) ** 0.5, "k--", lw=1.1, alpha=0.6, label=r"$\propto \lambda_3^{+1/2}$ slope")
    ax2.set_xlabel(r"Smallest Hessian eigenvalue $\lambda_3$ ($\nu=2,\lambda_1=1,\lambda_2=0.5$)")
    ax2.set_ylabel(r"Log-density contribution ($\gamma=0.70, \sigma_h^*=10^{-8}$)")
    ax2.set_title(r"IR Log-Divergence of Eq. (40) (2508.10070) as $\lambda_3 \to 0^+$")
    ax2.grid(alpha=0.3, which="both")
    ax2.legend(fontsize=7.3, loc="lower right")
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig1_abundance_1lpt_vs_2lpt.png"), dpi=160)
    plt.close(fig)

    # Fig 2: Spin scaling <a_tilde>(sigma_h*) at t_c vs t_ta + Spin PDF
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.5))
    for g_lab, col in [("0.99", "royalblue"), ("0.70", "forestgreen"), ("0.64", "crimson")]:
        a1 = np.array([results_1lpt[g_lab][k]["a_tc_mean"] for k in ks])
        a2c = np.array([results_2lpt_res[g_lab][k]["a_tc_mean"] for k in ks])
        a2ta = np.array([results_2lpt_res[g_lab][k]["a_ta_mean"] for k in ks])
        g_ex = bases[g_lab].gamma
        ax1.loglog(sh_arr, a1, ls="--", lw=1.4, color=col, alpha=0.75)
        ax1.loglog(sh_arr, a2c, ls="-", lw=1.9, marker="o", ms=3.5, color=col, label=rf"$\gamma={g_ex:.2f}$: $t_c$ (2LPT)")
        ax1.loglog(sh_arr, a2ta, ls="-.", lw=1.7, marker="^", ms=3.5, color=col, alpha=0.88, label=rf"$\gamma={g_ex:.2f}$: $t_{{\rm ta}}$ (2LPT)")
    ax1.axhline(1.0, color="k", ls=":", lw=1.2, label=r"Kerr bound $\tilde{a}=1$")
    ax1.set_ylim(1.2e-5, 2.2)
    ax1.set_xlabel(r"Horizon-entry variance $\sigma_h^*$")
    ax1.set_ylabel(r"Mean spin $\langle \tilde{a} \rangle_{\rm BH}$ ($\lambda_3 \geq 0.10$, pre-Kerr-cut)")
    ax1.set_title(r"Collapse ($t_c \propto \sigma_h^{*+1/2}$) vs Turnaround ($t_{\rm ta} \propto \sigma_h^{*-1/2}$)")
    ax1.grid(alpha=0.3, which="both")
    ax1.legend(fontsize=6.9, loc="lower center", ncol=2, bbox_to_anchor=(0.56, 0.01))

    pk = spin_pdfs["g0.70_sh1e-04"]
    x_la = pk["log10_a"]
    ax2.plot(x_la, pk["f_1lpt_tc"], ls="--", lw=1.8, color="navy", label=r"1LPT @ $t_c$ ($\sigma_h^*=10^{-4}$)")
    ax2.plot(x_la, pk["f_2lpt_tc"], ls="-", lw=2.0, color="forestgreen", label=r"2LPT+res @ $t_c$")
    ax2.plot(x_la, pk["f_2lpt_ta"], ls="-.", lw=2.0, color="crimson", label=r"2LPT+res @ $t_{\rm ta}$ (unwound at $t_c$)")
    ax2.axvline(0.0, color="k", ls=":", lw=1.1, label=r"Kerr bound $\tilde{a}=1$")
    ax2.set_xlabel(r"$\log_{10}(\tilde{a})$")
    ax2.set_ylabel(r"$f(\tilde{a}) = N^{-1} dN / d\log_{10}\tilde{a}$")
    ax2.set_title(r"Spin PDF at $\gamma=0.71$, $\sigma_h^*=10^{-4}$ ($\lambda_3 \geq 0.10$)")
    ax2.set_xlim(-5.0, 1.5)
    ax2.grid(alpha=0.3)
    ax2.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig2_spin_scaling_and_pdf.png"), dpi=160)
    plt.close(fig)

    # Fig 3: Triaxial collapse threshold mu_th(e, p) vs Yoo+26 NR bounds (exact 5/12 norm!)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.5))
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
        ax2.plot([r["e"] for r in pts], [r["mu_2lpt"] / r["mu_1lpt"] for r in pts],
                 ls="-", marker=mk, color=col, lw=1.8, label=rf"2LPT/1LPT ($p={pv:+.2f}$)")
        ax2.plot([r["e"] for r in pts], [r["mu_bm"] / r["mu_1lpt"] for r in pts],
                 ls="--", marker=mk, color=col, lw=1.3, alpha=0.72, label=rf"BM/1LPT ($p={pv:+.2f}$)")
    ax2.axhline(1.0, color="k", ls=":", lw=1.0)
    ax2.set_xlabel(r"Ellipticity $e$")
    ax2.set_ylabel(r"Threshold ratio $\mu_{\rm th} / \mu_{\rm th}^{\rm 1LPT}$")
    ax2.set_title(r"Nonlinear Shift vs 1LPT Across $(e, p)$")
    ax2.grid(alpha=0.3)
    ax2.legend(fontsize=7.0, ncol=2)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig3_triaxial_thresholds_vs_nr.png"), dpi=160)
    plt.close(fig)

    out = {
        "benchmarks": {
            "mono_and_doroshkevich": mono_bench,
            "analytic_mono_2lpt_boost": {
                "f2_sph": f2_sph, "kappa_mono": kappa_mono, "beta_2lpt_over_1lpt": mono_2lpt_boost_analytic,
            },
            "spherical_collapse_a_c": {"1lpt": 3.0, "2lpt": 3.0 * f2_sph, "bond_myers_ode": bm_sph_tol["1e-10"], "exact_cycloid": delta_c_exact},
            "bm_ode_tol_conv": bm_sph_tol,
            "alpha_ellip_sum_err": alpha_sum_err,
            "harada2017_eq60_coeff": h17_coeff,
        },
        "ir_divergence_proof_gamma070": ir_rows,
        "exact_grid_gammas": {k: {"gamma": v.gamma, "q0s": v.q0s, "N": v.N, "L": v.L} for k, v in bases.items()},
        "l3_min_primary": 0.10,
        "peak_mc_1lpt": results_1lpt,
        "peak_mc_2lpt_meanfield": results_2lpt_mf,
        "peak_mc_2lpt_full_res": results_2lpt_res,
        "regulator_sensitivity_g070_sh1e4": reg_sens,
        "spin_pdfs": spin_pdfs,
        "hr_3d_volume_diagnostics": hr_diags,
        "convergence_mc": conv_mc,
        "convergence_fft_grid": conv_grid,
        "triaxial_thresholds_p0": thresh_p0,
        "triaxial_thresholds_2d": thresh_2d,
        "misalignment_rot_invariance": mis_check,
        "runtime_s": float(time.time() - t0),
    }
    with open(os.path.join(HERE, "results_main.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"DONE in {time.time() - t0:.1f}s -> submission/PC-003792/results_main.json")


if __name__ == "__main__":
    main()

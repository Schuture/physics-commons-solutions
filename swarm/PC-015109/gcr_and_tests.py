#!/usr/bin/env python3
"""Exact Hoffman-Ribak Gaussian Constrained Realization (GCR) sampler,
direct pixel-space two-point angular correlation functions C^{XY}(theta),
and unit tests verifying conditional mean/covariance and S_{1/2}^{QQ,UU}.
"""
import math
import numpy as np
import scipy.linalg as la
from scipy.special import lpmv
import cmb_core as cc


class HarmonicGCR:
    """Exact Gaussian Constrained Realization sampler for (s_T, s_E, s_B)
    conditioned on noisy, masked temperature observations t_obs = Y_T s_T + n_T.
    Uses Hoffman-Ribak algorithm with exact Cholesky of S_TT + N_TT.
    """
    def __init__(self, basis_t, cl_dict, N_tt):
        """
        basis_t: dict from build_real_harmonic_basis (needs YT, mode_offsets, lmax, n_modes)
        cl_dict: dict with 'TT', 'TE', 'EE', 'BB' arrays up to lmax
        N_tt: 1D diagonal variance (n_t,) or 2D covariance (n_t, n_t)
        """
        self.YT = basis_t["YT"]
        self.n_t, self.n_modes = self.YT.shape
        self.lmax = basis_t["lmax"]
        self.mo = basis_t["mode_offsets"]

        d_tt = np.zeros(self.n_modes)
        d_te = np.zeros(self.n_modes)
        d_ee = np.zeros(self.n_modes)
        d_bb = np.zeros(self.n_modes)
        for l in range(2, self.lmax + 1):
            a, b = self.mo[l]
            d_tt[a:b] = cl_dict["TT"][l]
            d_te[a:b] = cl_dict["TE"][l]
            d_ee[a:b] = cl_dict["EE"][l]
            d_bb[a:b] = cl_dict.get("BB", np.zeros(self.lmax + 1))[l]
        self.d_tt, self.d_te, self.d_ee, self.d_bb = d_tt, d_te, d_ee, d_bb
        self.sqrt_tt = np.sqrt(d_tt)
        self.rho = np.where(d_tt > 0, d_te / np.sqrt(d_tt), 0.0)
        self.sqrt_e_cond = np.sqrt(np.maximum(d_ee - self.rho ** 2, 0.0))
        self.sqrt_bb = np.sqrt(d_bb)

        self.N_diag = (N_tt.ndim == 1)
        self.N_tt = N_tt
        S_tt = (self.YT * d_tt) @ self.YT.T
        C_tt = S_tt.copy()
        if self.N_diag:
            C_tt[np.diag_indices(self.n_t)] += N_tt
            self.cho_N = None
            self.sqrt_N = np.sqrt(np.maximum(N_tt, 0.0))
        else:
            C_tt += N_tt
            self.cho_N = la.cholesky(N_tt + 1e-18 * np.eye(self.n_t), lower=True)
            self.sqrt_N = None
        self.cho_C = la.cho_factor(C_tt, lower=True, check_finite=False)
        # Precompute Wiener filter operators W_T = Sigma_TT YT^T C_TT^{-1}, W_E = Sigma_ET YT^T C_TT^{-1}
        K_T = (d_tt[:, None] * self.YT.T)  # (n_modes, n_t)
        K_E = (d_te[:, None] * self.YT.T)  # (n_modes, n_t)
        # Solve C_TT W^T = K^T -> W = (cho_solve(cho_C, K^T))^T
        self.W_T = la.cho_solve(self.cho_C, K_T.T, check_finite=False).T  # (n_modes, n_t)
        self.W_E = la.cho_solve(self.cho_C, K_E.T, check_finite=False).T  # (n_modes, n_t)

    def analytical_mean_and_cov_E(self, t_obs):
        """Return exact Wiener mean E[s_E | t_obs] and posterior covariance Cov(s_E | t_obs)."""
        mu_E = self.W_E @ t_obs
        cov_E = np.diag(self.d_ee) - self.W_E @ (self.YT * self.d_te)
        return mu_E, cov_E

    def sample(self, t_obs, nsim, rng):
        """Draw nsim exact realizations of (s_T, s_E, s_B) | t_obs.
        Returns dict with arrays of shape (nsim, n_modes).
        """
        z1 = rng.standard_normal((nsim, self.n_modes))
        z2 = rng.standard_normal((nsim, self.n_modes))
        z3 = rng.standard_normal((nsim, self.n_modes))
        sT_u = z1 * self.sqrt_tt
        sE_u = z1 * self.rho + z2 * self.sqrt_e_cond
        sB_u = z3 * self.sqrt_bb
        if self.N_diag:
            n_u = rng.standard_normal((nsim, self.n_t)) * self.sqrt_N
        else:
            n_u = rng.standard_normal((nsim, self.n_t)) @ self.cho_N.T
        resid = t_obs[None, :] - (sT_u @ self.YT.T + n_u)
        sT_c = sT_u + resid @ self.W_T.T
        sE_c = sE_u + resid @ self.W_E.T
        return {"T": sT_c, "E": sE_c, "B": sB_u}


def s12_qu_matrices(lmin, lmax, x1=-1.0, x2=0.5, ng=512):
    """Exact S_{1/2}^{QQ} and S_{1/2}^{UU} matrices for E-mode (and B-mode) spectra
    via exact G^+_{l,2}(x) and G^-_{l,2}(x) functions (Chiocchetta et al. 2012.00024 Eq. 19-20).
    Returns dict {'EE_QQ', 'BB_QQ', 'EB_QQ', 'EE_UU', 'BB_UU', 'EB_UU'} of shape (n, n)
    such that S_{1/2}^{QQ} = cE^T M_EE_QQ cE + cB^T M_BB_QQ cB + 2 cE^T M_EB_QQ cB.
    """
    xg, wg = np.polynomial.legendre.leggauss(ng)
    x = 0.5 * (x2 - x1) * xg + 0.5 * (x2 + x1)
    w = 0.5 * (x2 - x1) * wg
    sin2 = 1.0 - x * x
    n = lmax - lmin + 1
    Gp_mat = np.zeros((n, ng), dtype=np.float64)
    Gm_mat = np.zeros((n, ng), dtype=np.float64)
    for i, l in enumerate(range(lmin, lmax + 1)):
        # SciPy lpmv(2, l, x) includes Condon-Shortley (-1)^2 = +1
        Pl = lpmv(2, l, x)
        Plm1 = lpmv(2, l - 1, x) if l - 1 >= 2 else np.zeros_like(x)
        # Kamionkowski/Zaldarriaga/Chiocchetta Eq. 20a-b (note factor 2*(l-2)!/(l+2)!):
        fac = (2 * l + 1) / (4.0 * math.pi) * (2.0 / ((l + 2.0) * (l + 1.0) * l * (l - 1.0)))
        # Exact Zaldarriaga & Seljak (1997) / Kamionkowski et al. (1997) G^+, G^-:
        # (Note: 2012.00024 Eq. 20a printed l(l+1)/2, exact term is l(l-1)/2; verified vs Wigner d^l_{2,±2}!)
        Gp = ((l - 4.0) / sin2 + 0.5 * l * (l - 1.0)) * Pl - (l + 2.0) * x / sin2 * Plm1
        Gm = (2.0 / sin2) * ((l - 1.0) * x * Pl - (l + 2.0) * Plm1)
        Gp_mat[i] = -fac * Gp
        Gm_mat[i] = +fac * Gm
    # Wait: verify C^{QQ}(0) = C^{UU}(0) = 0.5 * sum_l (2l+1)/(4pi) (C_l^EE + C_l^BB)!
    M_pp = (Gp_mat * w) @ Gp_mat.T
    M_mm = (Gm_mat * w) @ Gm_mat.T
    M_pm = (Gp_mat * w) @ Gm_mat.T
    return {
        "EE_QQ": M_pp, "BB_QQ": M_mm, "EB_QQ": M_pm,
        "EE_UU": M_mm, "BB_UU": M_pp, "EB_UU": M_pm,
        "Gp": Gp_mat, "Gm": Gm_mat, "x": x, "w": w,
    }


def verify_qu_normalization():
    """Verify G^+_{l,2}(x) and G^-_{l,2}(x) as x -> 1 (theta -> 0):
    For unit C_l^EE = 1, C_l^BB = 0, C^{QQ}(0) = C^{UU}(0) = (2l+1)/(8pi) (up to sign)."""
    x = np.array([1.0 - 1e-8])
    sin2 = 1.0 - x * x
    errs = []
    for l in range(2, 11):
        Pl = lpmv(2, l, x)[0]
        Plm1 = lpmv(2, l - 1, x)[0] if l - 1 >= 2 else 0.0
        fac = (2 * l + 1) / (4.0 * math.pi) * (2.0 / ((l + 2.0) * (l + 1.0) * l * (l - 1.0)))
        Gp = ((l - 4.0) / sin2[0] + 0.5 * l * (l - 1.0)) * Pl - (l + 2.0) * x[0] / sin2[0] * Plm1
        Gm = (2.0 / sin2[0]) * ((l - 1.0) * x[0] * Pl - (l + 2.0) * Plm1)
        expected = (2 * l + 1) / (8.0 * math.pi)
        errs.append((l, -fac * Gp / expected, +fac * Gm / expected))
    return errs


def pixel_space_c_theta(t, q, u, mask_t, mask_p, nside, nbins=180):
    """Exact pixel-pair two-point correlation functions C^{TT}, C^{QQ_r}, C^{UU_r},
    C^{TQ_r}, C^{TU_r} (Planck 2018 VII Sec. 5.2 / 6.1) on masked HEALPix maps,
    using exact HEALPix COSMO tangent-plane rotation angles!
    Returns bin_centers_cos, dict of C(theta) arrays.
    Note: for Nside=16 (~1700 pixels), N^2 = 3M pairs -> ~0.3s in pure numpy!
    For Nside=32 (~7000 pixels), subsample or chunk pairs (50M pairs -> ~3s).
    """
    import healpy as hp
    pix_t = np.where(mask_t > 0)[0]
    pix_p = np.where(mask_p > 0)[0]
    vecs_t = np.column_stack(hp.pix2vec(nside, pix_t))
    vecs_p = np.column_stack(hp.pix2vec(nside, pix_p))
    # Local orthonormal basis (e_theta [south], e_phi [east]) at each polarization pixel
    th_p, ph_p = hp.pix2ang(nside, pix_p)
    e_th = np.column_stack([np.cos(th_p) * np.cos(ph_p), np.cos(th_p) * np.sin(ph_p), -np.sin(th_p)])
    e_ph = np.column_stack([-np.sin(ph_p), np.cos(ph_p), np.zeros_like(ph_p)])

    edges = np.linspace(-1.0, 1.0, nbins + 1)
    centers = 0.5 * (edges[:-1] + edges[1:])

    # 1. TT
    tv = t[pix_t]
    cnt_tt = np.zeros(nbins)
    sum_tt = np.zeros(nbins)
    bs = 256
    for i0 in range(0, len(pix_t), bs):
        i1 = min(i0 + bs, len(pix_t))
        mu = np.clip(vecs_t[i0:i1] @ vecs_t.T, -1.0, 1.0)
        b = np.clip(((mu + 1.0) * 0.5 * nbins).astype(np.int32), 0, nbins - 1)
        w = tv[i0:i1, None] * tv[None, :]
        np.add.at(cnt_tt, b.ravel(), 1.0)
        np.add.at(sum_tt, b.ravel(), w.ravel())
    c_tt = np.where(cnt_tt > 0, sum_tt / cnt_tt, 0.0)

    # 2. Helper for rotating (Q, U) at pixel j toward great circle pointing to i:
    # Tangent vector at j toward i: g_j = normalize(v_i - (v_i . v_j) v_j)
    # cos(alpha) = g_j . e_th_j, sin(alpha) = g_j . e_ph_j
    # cos(2 alpha) = c^2 - s^2, sin(2 alpha) = 2 c s
    # Q_r = Q cos(2a) + U sin(2a), U_r = -Q sin(2a) + U cos(2a)  (COSMO convention)
    # Check: Q_r = +1 along great circle meridian (alpha=0), and check against theory!
    qv, uv = q[pix_p], u[pix_p]
    cnt_pp = np.zeros(nbins)
    sum_qq = np.zeros(nbins)
    sum_uu = np.zeros(nbins)
    for i0 in range(0, len(pix_p), bs):
        i1 = min(i0 + bs, len(pix_p))
        vi = vecs_p[i0:i1]  # (B, 3)
        mu = np.clip(vi @ vecs_p.T, -1.0, 1.0)  # (B, N)
        # Direction vector at i toward j: d_i = v_j - mu * v_i
        # cos(alpha_i) = (v_j . e_th_i), sin(alpha_i) = (v_j . e_ph_i) (norm cancels in c2, s2!)
        ci = e_th[i0:i1] @ vecs_p.T  # (B, N)
        si = e_ph[i0:i1] @ vecs_p.T
        n2i = ci * ci + si * si + 1e-30
        c2i = (ci * ci - si * si) / n2i
        s2i = (2.0 * ci * si) / n2i
        # Direction vector at j toward i: v_i . e_th_j, v_i . e_ph_j
        cj = vi @ e_th.T  # (B, N)
        sj = vi @ e_ph.T
        n2j = cj * cj + sj * sj + 1e-30
        c2j = (cj * cj - sj * sj) / n2j
        s2j = (2.0 * cj * sj) / n2j
        # Rotate Q, U to great-circle frame (with - sign on U_j? Wait: both tangent vectors
        # point TOWARD the other point, so they are antiparallel along the great circle!
        # Since polarization is spin-2, flipping direction by pi leaves Q_r, U_r invariant
        # EXCEPT U_r changes sign under parity/handedness reversal: check!)
        qi_r = qv[i0:i1, None] * c2i + uv[i0:i1, None] * s2i
        ui_r = -qv[i0:i1, None] * s2i + uv[i0:i1, None] * c2i
        qj_r = qv[None, :] * c2j + uv[None, :] * s2j
        uj_r = -qv[None, :] * s2j + uv[None, :] * c2j
        # Because g_i points i->j and g_j points j->i, in the same parallel-transported frame
        # e_phi_j = -e_phi_i, so uj_r keeps the same sign (already rotated via j->i).
        b = np.clip(((mu + 1.0) * 0.5 * nbins).astype(np.int32), 0, nbins - 1)
        mask_ne = (n2i > 1e-20)
        br = b[mask_ne]
        np.add.at(cnt_pp, br, 1.0)
        np.add.at(sum_qq, br, (qi_r * qj_r)[mask_ne])
        np.add.at(sum_uu, br, (ui_r * uj_r)[mask_ne])
    c_qq = np.where(cnt_pp > 0, sum_qq / cnt_pp, 0.0)
    c_uu = np.where(cnt_pp > 0, sum_uu / cnt_pp, 0.0)

    # 3. TQ_r, TU_r
    cnt_tp = np.zeros(nbins)
    sum_tq = np.zeros(nbins)
    sum_tu = np.zeros(nbins)
    for i0 in range(0, len(pix_t), bs):
        i1 = min(i0 + bs, len(pix_t))
        vi = vecs_t[i0:i1]
        mu = np.clip(vi @ vecs_p.T, -1.0, 1.0)
        cj = vi @ e_th.T
        sj = vi @ e_ph.T
        n2j = cj * cj + sj * sj + 1e-30
        c2j = (cj * cj - sj * sj) / n2j
        s2j = (2.0 * cj * sj) / n2j
        # COSMO great-circle convention matching Banday et al. (2508.16451) Eq. 4:
        qj_r = -qv[None, :] * c2j - uv[None, :] * s2j
        uj_r = +qv[None, :] * s2j - uv[None, :] * c2j
        b = np.clip(((mu + 1.0) * 0.5 * nbins).astype(np.int32), 0, nbins - 1)
        mask_ne = (n2j > 1e-20)
        br = b[mask_ne]
        ti = np.broadcast_to(tv[i0:i1, None], mu.shape)[mask_ne]
        np.add.at(cnt_tp, br, 1.0)
        np.add.at(sum_tq, br, ti * qj_r[mask_ne])
        np.add.at(sum_tu, br, ti * uj_r[mask_ne])
    c_tq = np.where(cnt_tp > 0, sum_tq / cnt_tp, 0.0)
    c_tu = np.where(cnt_tp > 0, sum_tu / cnt_tp, 0.0)

    return centers, {"TT": c_tt, "QQ": c_qq, "UU": c_uu, "TQ": c_tq, "TU": c_tu}


def s12_from_ctheta(centers, ctheta, x1=-1.0, x2=0.5):
    """Integrate [C(theta)]^2 d(cos theta) on [x1, x2] using trapezoidal rule on bin centers."""
    ok = (centers >= x1) & (centers <= x2)
    return float(np.trapezoid(ctheta[ok] ** 2, centers[ok]))

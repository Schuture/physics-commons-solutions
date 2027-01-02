#!/usr/bin/env python3
"""Exact Hoffman-Ribak Gaussian Constrained Realization (GCR) sampler,
direct pixel-space two-point angular correlation functions C^{XY}(theta),
and unit tests verifying conditional mean/covariance and S_{1/2}^{QQ,UU}.
"""
import math
import os
import sys
import numpy as np
import scipy.linalg as la
from scipy.special import lpmv
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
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


def run_unit_tests():
    """Run all numerical unit tests summarized in Section 5.1 of solution.md."""
    import healpy as hp
    from scipy import integrate
    from scipy.special import eval_legendre

    print("=== PC-015109 Numerical Unit Tests ===")

    # 1. Legendre & associated-Legendre S_{1/2} matrices
    I256 = cc.I_matrix_legendre(32, ng=256)
    I512 = cc.I_matrix_legendre(32, ng=512)
    exact_I22 = ((9 * 0.5**5 / 5 - 2 * 0.5**3 + 0.5) - (9 * (-1.0)**5 / 5 - 2 * (-1.0)**3 - 1.0)) / 4.0
    max_q = 0.0
    for l1 in (2, 5, 10, 20):
        for l2 in (2, 5, 10, 20):
            v, _ = integrate.quad(lambda x: eval_legendre(l1, x) * eval_legendre(l2, x),
                                  -1.0, 0.5, epsabs=1e-13, epsrel=1e-13)
            max_q = max(max_q, abs(v - I512[l1, l2]))
    err_I = float(np.max(np.abs(I256 - I512)))
    err_I22 = abs(float(I512[2, 2]) - exact_I22)
    print(f"[1] I_matrix_legendre: |I256-I512|={err_I:.2e}, I22_err={err_I22:.2e}, vs_quad={max_q:.2e}")
    assert err_I < 1e-13 and err_I22 < 1e-13 and max_q < 1e-12

    ITQ256 = cc.I_TQ_matrix(32, ng=256)
    ITQ512 = cc.I_TQ_matrix(32, ng=512)
    err_ITQ = float(np.max(np.abs(ITQ256 - ITQ512)))
    print(f"[2] I_TQ_matrix: |ITQ256-ITQ512|={err_ITQ:.2e}")
    assert err_ITQ < 1e-9

    # 3. G+/G- Q/U matrices vs exact l=2 Wigner d^2_{2,+-2}
    qum = s12_qu_matrices(2, 2)
    v_qq, _ = integrate.quad(lambda x: (5.0 / (8 * math.pi) * 0.5 * (1 + x * x))**2, -1.0, 0.5, epsabs=1e-14, epsrel=1e-14)
    v_uu, _ = integrate.quad(lambda x: (5.0 / (8 * math.pi) * x)**2, -1.0, 0.5, epsabs=1e-14, epsrel=1e-14)
    v_eb, _ = integrate.quad(lambda x: (5.0 / (8 * math.pi))**2 * 0.5 * (1 + x * x) * x, -1.0, 0.5, epsabs=1e-14, epsrel=1e-14)
    e_ee = abs(float(qum["EE_QQ"][0, 0]) - v_qq)
    e_bb = abs(float(qum["BB_QQ"][0, 0]) - v_uu)
    e_eb = abs(abs(float(qum["EB_QQ"][0, 0])) - abs(v_eb))
    norm_chk = verify_qu_normalization()
    max_norm_err = max(max(abs(a - 1.0), abs(b - 1.0)) for _, a, b in norm_chk)
    print(f"[3] s12_qu_matrices (l=2): EE={e_ee:.2e}, BB={e_bb:.2e}, EB={e_eb:.2e}, x->1 norm_err={max_norm_err:.2e}")
    assert max(e_ee, e_bb, e_eb) < 1e-14 and max_norm_err < 1e-6

    # 4. Spin-0 / Spin-2 real harmonic basis vs healpy.alm2map
    rng = np.random.default_rng(123)
    allp16 = np.arange(hp.nside2npix(16))
    bas16 = cc.build_real_harmonic_basis(16, 12, allp16, allp16)
    sT = rng.standard_normal(bas16["n_modes"])
    sE = rng.standard_normal(bas16["n_modes"])
    sB = rng.standard_normal(bas16["n_modes"])
    t_hp, q_hp, u_hp = hp.alm2map([cc.real_vec_to_alm(sT, 12), cc.real_vec_to_alm(sE, 12), cc.real_vec_to_alm(sB, 12)],
                                  nside=16, lmax=12, pol=True)
    bt = float(np.max(np.abs(t_hp - bas16["YT"] @ sT)))
    bq = float(np.max(np.abs(q_hp - (bas16["YQE"] @ sE + bas16["YQB"] @ sB))))
    bu = float(np.max(np.abs(u_hp - (bas16["YUE"] @ sE + bas16["YUB"] @ sB))))
    print(f"[4] build_real_harmonic_basis vs healpy: T={bt:.2e}, Q={bq:.2e}, U={bu:.2e}")
    assert max(bt, bq, bu) < 1e-11

    # 5. Wigner 3j (Schulten-Gordon) vs exact Racah formula (j <= 11)
    def racah_3j(j1, j2, j3, m1, m2, m3):
        if m1 + m2 + m3 != 0 or j3 < abs(j1 - j2) or j3 > j1 + j2:
            return 0.0
        if abs(m1) > j1 or abs(m2) > j2 or abs(m3) > j3:
            return 0.0
        t1 = (math.factorial(j1 + j2 - j3) * math.factorial(j1 - j2 + j3) * math.factorial(-j1 + j2 + j3)
              / math.factorial(j1 + j2 + j3 + 1))
        t2 = (math.factorial(j1 + m1) * math.factorial(j1 - m1) * math.factorial(j2 + m2)
              * math.factorial(j2 - m2) * math.factorial(j3 + m3) * math.factorial(j3 - m3))
        kmin = max(0, j2 - j3 - m1, j1 - j3 + m2)
        kmax = min(j1 + j2 - j3, j1 - m1, j2 + m2)
        s = 0.0
        for k in range(kmin, kmax + 1):
            den = (math.factorial(k) * math.factorial(j1 + j2 - j3 - k) * math.factorial(j1 - m1 - k)
                   * math.factorial(j2 + m2 - k) * math.factorial(j3 - j2 + m1 + k) * math.factorial(j3 - j1 - m2 + k))
            s += ((-1) ** k) / den
        return ((-1) ** (j1 - j2 - m3)) * math.sqrt(t1 * t2) * s

    max_w3j = 0.0
    for l1 in range(2, 12):
        for l2 in range(2, 12):
            for (m1, m2) in [(0, 0), (2, -2)]:
                l3m, vals = cc.wigner3j_all_l(l1, l2, m1, m2)
                s0 = 1.0 if ((l1 - l2) % 2 == 0) else -1.0
                if vals[-1] * s0 < 0:
                    vals = -vals
                for i, l3 in enumerate(range(l3m, l1 + l2 + 1)):
                    max_w3j = max(max_w3j, abs(vals[i] - racah_3j(l1, l2, l3, m1, m2, -(m1 + m2))))
    print(f"[5] wigner3j_all_l vs Racah (j<=11): max_err={max_w3j:.2e}")
    assert max_w3j < 1e-14

    # 6. XQML block-diagonal TE_fid=0 + asymmetric N_a != N_b + MD marginalization unbiasedness
    ns, lm = 8, 16
    theta, _ = hp.pix2ang(ns, np.arange(hp.nside2npix(ns)))
    mask8 = (np.abs(90.0 - np.rad2deg(theta)) >= 20.0).astype(np.uint8)
    pt = np.where(mask8 > 0)[0]
    cl_th = cc.load_planck_theory(lmax=32)
    bas8 = cc.build_real_harmonic_basis(ns, lm, pt, pt)
    cl_fid0 = {k: cl_th[k].copy() for k in cl_th}
    cl_fid0["TE"][:] = 0.0
    vecs = np.column_stack(hp.pix2vec(ns, pt))
    M01 = np.column_stack([np.ones(len(pt)), vecs])
    Na = np.diag(np.concatenate([np.full(len(pt), 2.0), np.full(2 * len(pt), 0.1)]))
    Nb = np.diag(np.concatenate([np.full(len(pt), 5.0), np.full(2 * len(pt), 0.25)]))
    Na[:len(pt), :len(pt)] += 1e5 * (M01 @ M01.T)
    Nb[:len(pt), :len(pt)] += 1e5 * (M01 @ M01.T)
    xq8 = cc.XQML(bas8, cl_fid0, Na, N_b=Nb, lmax_est=12, spectra=("TT", "EE", "BB", "TE"))
    nsim_u = 400
    m8, mo8 = bas8["n_modes"], bas8["mode_offsets"]
    dtt, dte, dee = np.zeros(m8), np.zeros(m8), np.zeros(m8)
    for l in range(2, lm + 1):
        a, b = mo8[l]
        dtt[a:b], dte[a:b], dee[a:b] = cl_th["TT"][l], cl_th["TE"][l], cl_th["EE"][l]
    z1 = rng.standard_normal((nsim_u, m8))
    z2 = rng.standard_normal((nsim_u, m8))
    sT8 = z1 * np.sqrt(dtt)
    rho8 = dte / np.sqrt(dtt)
    sE8 = z1 * rho8 + z2 * np.sqrt(np.maximum(dee - rho8**2, 0.0))
    sig = np.hstack([sT8 @ bas8["YT"].T, sE8 @ bas8["YQE"].T, sE8 @ bas8["YUE"].T])
    md_a = (rng.standard_normal((nsim_u, 4)) * 50.0) @ M01.T
    md_b = (rng.standard_normal((nsim_u, 4)) * 50.0) @ M01.T
    na = np.hstack([rng.standard_normal((nsim_u, len(pt))) * math.sqrt(2.0) + md_a,
                    rng.standard_normal((nsim_u, 2 * len(pt))) * math.sqrt(0.1)])
    nb = np.hstack([rng.standard_normal((nsim_u, len(pt))) * math.sqrt(5.0) + md_b,
                    rng.standard_normal((nsim_u, 2 * len(pt))) * math.sqrt(0.25)])
    est = xq8.estimate(sig + na, sig + nb)
    xq_msgs = []
    for sp in ("TT", "EE", "TE", "BB"):
        mu = est[sp][:, 2:13].mean(axis=0)
        se = est[sp][:, 2:13].std(axis=0) / math.sqrt(nsim_u)
        z = (mu - cl_th[sp][2:13]) / se
        xq_msgs.append(f"{sp}: mean_z={z.mean():+.2f} max|z|={np.max(np.abs(z)):.2f}")
        assert abs(z.mean()) < 1.0 and np.max(np.abs(z)) < 4.0
    print("[6] XQML asym+MD unbiased:", ", ".join(xq_msgs))

    # 7. MASTER pseudo-C_l unbiasedness (Nside=16, lmax=16)
    lm_m = 16
    theta16, _ = hp.pix2ang(16, allp16)
    m16 = (np.abs(90.0 - np.rad2deg(theta16)) >= 20.0).astype(np.float64)
    MM = cc.build_master_matrices(m16, m16, lmax_out=lm_m, lmax_mask=2 * lm_m)
    Minv_tt = np.linalg.inv(MM["M_tt"][2:, 2:])
    Minv_te = np.linalg.inv(MM["M_te"][2:, 2:])
    Minv_p = np.linalg.inv(np.block([[MM["M_eep"][2:, 2:], MM["M_eem"][2:, 2:]],
                                     [MM["M_eem"][2:, 2:], MM["M_eep"][2:, 2:]]]))
    nsim_m = 200
    n_l = lm_m - 1
    out_m = {sp: np.zeros((nsim_m, n_l)) for sp in ("TT", "EE", "BB", "TE")}
    cl_syn = [cl_th["TT"][:lm_m + 1], cl_th["EE"][:lm_m + 1], cl_th["BB"][:lm_m + 1], cl_th["TE"][:lm_m + 1]]
    np.random.seed(1234)
    for i in range(nsim_m):
        tm, qm, um = hp.synfast(cl_syn, nside=16, lmax=lm_m, pol=True, new=True)
        ht, he, hb = hp.map2alm([tm * m16, qm * m16, um * m16], lmax=lm_m, iter=1, pol=True)
        out_m["TT"][i] = Minv_tt @ hp.alm2cl(ht)[2:]
        out_m["TE"][i] = Minv_te @ hp.alm2cl(ht, he)[2:]
        eb = Minv_p @ np.concatenate([hp.alm2cl(he)[2:], hp.alm2cl(hb)[2:]])
        out_m["EE"][i], out_m["BB"][i] = eb[:n_l], eb[n_l:]
    m_msgs = []
    for sp in ("TT", "EE", "BB", "TE"):
        mu = out_m[sp].mean(axis=0)
        se = out_m[sp].std(axis=0) / math.sqrt(nsim_m)
        z = (mu - cl_th[sp][2:lm_m + 1]) / se
        m_msgs.append(f"{sp}: mean_z={z.mean():+.2f} max|z|={np.max(np.abs(z)):.2f}")
        assert abs(z.mean()) < 1.5 and np.max(np.abs(z)) < 4.0
    print("[7] MASTER unbiased:", ", ".join(m_msgs))

    # 8. HarmonicGCR vs exact analytical Schur complement (Nside=8, N=4000)
    gcr8 = HarmonicGCR(bas8, cl_th, np.full(len(pt), 10.0))
    t_obs = rng.standard_normal(len(pt)) * 30.0
    mu_an, cov_an = gcr8.analytical_mean_and_cov_E(t_obs)
    dr = gcr8.sample(t_obs, 4000, rng)["E"]
    mu_mc = dr.mean(axis=0)
    cov_mc = np.cov(dr, rowvar=False)
    rel_mu = float(np.linalg.norm(mu_mc - mu_an) / np.linalg.norm(mu_an))
    rel_var = float(np.linalg.norm(np.diag(cov_mc) - np.diag(cov_an)) / np.linalg.norm(np.diag(cov_an)))
    off = ~np.eye(cov_an.shape[0], dtype=bool)
    rel_off = float(np.linalg.norm(cov_mc[off] - cov_an[off]) / np.linalg.norm(cov_an))
    print(f"[8] HarmonicGCR vs Schur (N=4000): mean={rel_mu:.4f}, var={rel_var:.4f}, offdiag={rel_off:.4f}")
    assert rel_mu < 0.1 and rel_var < 0.1 and rel_off < 0.15

    # 9. pixel_space_c_theta pure l=2 EE isotropic sum vs analytic 5/(8pi)
    full_m = np.ones(hp.nside2npix(16), dtype=np.uint8)
    sum_qq, sum_uu = 0.0, 0.0
    for m_idx in range(5):
        sE2 = np.zeros(5)
        sE2[m_idx] = 1.0
        ae2 = cc.real_vec_to_alm(sE2, 2)
        z0 = np.zeros_like(ae2)
        t_, q_, u_ = hp.alm2map([z0, ae2, z0], nside=16, lmax=2, pol=True)
        cen, cxy = pixel_space_c_theta(t_, q_, u_, full_m, full_m, 16, nbins=18)
        sum_qq = sum_qq + cxy["QQ"]
        sum_uu = sum_uu + cxy["UU"]
    xv = float(cen[0])  # x = -0.9444
    th_qq = 5.0 / (8 * math.pi) * 0.5 * (1 + xv * xv)
    th_uu = 5.0 / (8 * math.pi) * xv
    print(f"[9] pixel_space_c_theta pure l=2 EE (x={xv:.4f}): QQ={sum_qq[0]:+.4f} (th {th_qq:+.4f}), "
          f"UU={sum_uu[0]:+.4f} (th {th_uu:+.4f})")
    assert abs(sum_qq[0] - th_qq) < 0.005 and abs(sum_uu[0] - th_uu) < 0.005

    # 10. Dual-basis XQML unbiasedness with NPIPE-like asymmetric E transfer functions (k_a != k_b)
    ka = np.ones(lm + 1, dtype=np.float64)
    kb = np.ones(lm + 1, dtype=np.float64)
    ka[2:7] = [0.566, 0.474, 0.871, 0.803, 0.400]
    kb[2:7] = [0.537, 0.480, 0.842, 0.803, 0.850]
    bas8_a = cc.scale_basis_e(bas8, ka)
    bas8_b = cc.scale_basis_e(bas8, kb)
    xq8_tf = cc.XQML(bas8_a, cl_fid0, Na, N_b=Nb, lmax_est=12,
                     spectra=("TT", "EE", "BB", "TE"), basis_b=bas8_b)
    siga_tf = np.hstack([sT8 @ bas8_a["YT"].T, sE8 @ bas8_a["YQE"].T, sE8 @ bas8_a["YUE"].T])
    sigb_tf = np.hstack([sT8 @ bas8_b["YT"].T, sE8 @ bas8_b["YQE"].T, sE8 @ bas8_b["YUE"].T])
    est_tf = xq8_tf.estimate(siga_tf + na, sigb_tf + nb)
    tf_msgs = []
    for sp in ("TT", "EE", "TE", "BB"):
        mu = est_tf[sp][:, 2:13].mean(axis=0)
        se = est_tf[sp][:, 2:13].std(axis=0) / math.sqrt(nsim_u)
        z = (mu - cl_th[sp][2:13]) / se
        tf_msgs.append(f"{sp}: mean_z={z.mean():+.2f} max|z|={np.max(np.abs(z)):.2f}")
        assert abs(z.mean()) < 1.0 and np.max(np.abs(z)) < 4.0
    print("[10] Dual-basis XQML (asym E-TF + asym N + MD) unbiased:", ", ".join(tf_msgs))
    print("ALL 10 UNIT TESTS PASSED.")


if __name__ == "__main__":
    run_unit_tests()

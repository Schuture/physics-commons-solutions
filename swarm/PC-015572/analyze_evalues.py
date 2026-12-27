#!/usr/bin/env python3
"""Independent exact analysis of DR1+DR2 combined e-values for DESI BAO.

Reproduces arXiv:2607.28918v3 and its public v3 code release
(jinyoungkim927/desi-evalue-paper, including the per-quantity nested rule 25.95 / 26.0
in Appendix B.2 / structured_families.py and the matrix nested rule Sigma_12 = C_2M
giving 31.91 in cross_release/unrestricted_class.py and numbers.json entry
matrix_nested_rule) as a sanity check, then extends the analysis across:
  1. Default-box grid/quadrature convergence (15x15 to 240x240 + Gauss-Legendre continuous flat prior).
  2. All four Planck 2018 backgrounds of App. B.3:
       (a) baseline mixed triple (0.6766, 0.3111, 147.05)
       (b) TT,TE,EE+lowE+lensing (0.6736, 0.3153, 147.09)
       (c) +lensing+BAO (0.6766, 0.3111, 147.21)
       (d) TT,TE,EE+lowE (0.6727, 0.3166, 147.05)
     AND both covariance products: released CobayaSampler likelihood vs DR2 Table IV.
  3. Exact PSD feasibility & canonical-correlation checks for:
       - One-fraction family Sigma_12 = alpha_1 C_1M
       - Matrix nested rule Sigma_12 = C_2M (C_1M - C_2M > 0) across all columns/covariances
       - Scaled nested family Sigma_12 = gamma C_2M, gamma in [0, 1] and per-bin gamma_b C_2M,b
       - Per-quantity nested rule alpha_i = C_2M,ii / C_1M,ii
       - DESI consistency-check correlation completions (4 completions, checking PSD!)
       - Per-bin noise-fraction worst case (multiple ranges, multi-start global search)
       - Per-quantity noise-fraction worst case
       - Canonical-correlation-capped PSD-feasible class ||C_1M^{-1/2} Sigma_12 C_2M^{-1/2}||_2 <= rho
         (both block-diagonal-by-bin exact SVD parameterization and full 11x11)
  4. Sufficient worst-case calibration tolerances b* (offset at which the observed
     e-value divided by its largest null expectation under LCDM + offset falls to 20),
     alongside direct data-shifted values M(X +- b*) and direct shift b_direct to M=20:
       - Coherent same-sign +-b sigma_DR2 on 11 matched quantities
       - Coherent +-b sigma_DR2 on all 13 DR2, galaxies-only (9), and Lya-only (2)
       - General arbitrary-direction Mahalanobis offset ||C_2M^{-1/2} delta_2||_2 <= b
       - DR1-side coherent offset +-b sigma_DR1 and common-mode offset delta_1 = delta_2
  5. Sensitivity to radiation density omega_r and Proposition 4 composite-null bounds.

Single-core execution (from the submission directory):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  python3 analyze_evalues.py
"""
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy import integrate, linalg, optimize, stats
from scipy.special import logsumexp

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
OUT_JSON = HERE / "results_evalues.json"

C_LIGHT = 299792.458  # km/s
OMEGA_R_REF = 9.0e-5  # matches arXiv:2607.28918v3 cosmology.py
THR = 20.0
LTHR = math.log(THR)

# Default box from arXiv:2607.28918v3
W0_BOUNDS = (-1.5, -0.5)
WA_BOUNDS = (-2.0, 1.0)

BACKGROUNDS = [
    ("a_mixed", "this work (mixed: +lensing+BAO h,Om; CMB-only rd)", 0.6766, 0.3111, 147.05),
    ("b_lens", "TT,TE,EE+lowE+lensing", 0.6736, 0.3153, 147.09),
    ("c_bao", "+lensing+BAO (self-consistent)", 0.6766, 0.3111, 147.21),
    ("d_cmb", "TT,TE,EE+lowE", 0.6727, 0.3166, 147.05),
]

# DESI DR1 (arXiv:2404.03000 Table 2) and DR2 (arXiv:2503.14738 Table 1) tracer counts
N_TRACERS = {
    0.295: (300017, 1188526),
    0.510: (506905, 1052151),
    0.706: (771875, 1613562),
    0.934: (1876164, 4540343),
    1.321: (1415687, 3797271),
}
LYA_DESI_RHO = 0.61

# DESI DR2 Table IV (arXiv:2503.14738) posterior errors and r(DM, DH)
TABLE_IV = {
    0.295: ("DV", 0.075),
    0.510: (0.167, 0.425, -0.459),
    0.706: (0.177, 0.330, -0.404),
    0.934: (0.152, 0.193, -0.416),
    1.321: (0.318, 0.221, -0.434),
    1.484: (0.760, 0.516, -0.500),
    2.330: (0.531, 0.101, -0.431),
}

TRACER_MAP = {
    0.295: "BGS",
    0.510: "LRG1",
    0.706: "LRG2",
    0.934: "LRG3+ELG1",
    1.321: "ELG2",
    1.484: "QSO",
    2.330: "Lya",
}


def load_bao(subdir):
    z, val = [], []
    qty = []
    with open(DATA / subdir / "mean.txt") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            z.append(float(parts[0]))
            val.append(float(parts[1]))
            qty.append(parts[2])
    cov = np.loadtxt(DATA / subdir / "cov.txt")
    return np.array(z), np.array(val), qty, cov


def build_table_iv_cov(z2, q2):
    n = len(z2)
    C = np.zeros((n, n))
    keys = [(round(float(z), 3), q) for z, q in zip(z2, q2)]
    for i, (zr, q) in enumerate(keys):
        t = TABLE_IV[zr]
        if q == "DV_over_rs":
            C[i, i] = t[1] ** 2
        elif q == "DM_over_rs":
            C[i, i] = t[0] ** 2
        else:
            C[i, i] = t[1] ** 2
    for i in range(n):
        for j in range(n):
            if i != j and keys[i][0] == keys[j][0]:
                t = TABLE_IV[keys[i][0]]
                C[i, j] = t[2] * t[0] * t[1]
    return C


def match_dr1_dr2(z1, q1, z2, q2):
    """Return index arrays m1, m2 (11 matched) and u2 (2 unmatched DR2 QSO)."""
    m1, m2, u2 = [], [], []
    for j, (zj, qj) in enumerate(zip(z2, q2)):
        found = -1
        for i, (zi, qi) in enumerate(zip(z1, q1)):
            if qi == qj and abs(zi - zj) < 0.02:
                found = i
                break
        if found >= 0:
            m1.append(found)
            m2.append(j)
        else:
            u2.append(j)
    return np.array(m1, int), np.array(m2, int), np.array(u2, int)


def ez_vec(z, w0, wa, om, omr=OMEGA_R_REF):
    """Vectorized E(z) for arrays z (...,) and scalars/arrays w0, wa."""
    omde = 1.0 - om - omr
    a = 1.0 / (1.0 + z)
    fde = np.power(a, -3.0 * (1.0 + w0 + wa)) * np.exp(-3.0 * wa * (1.0 - a))
    return np.sqrt(om * (1.0 + z) ** 3 + omr * (1.0 + z) ** 4 + omde * fde)


def predict_bao_matrix(z_arr, q_list, w0_pts, wa_pts, h, om, rd, omr=OMEGA_R_REF, n_quad=128):
    """Compute mu(theta_g, i) matrix of shape (G, len(z_arr)) via Gauss-Legendre quadrature."""
    # Precompute GL nodes/weights on [0, z_i] for each unique z_i
    nodes, weights = np.polynomial.legendre.leggauss(n_quad)
    z_uniq = sorted(set(float(z) for z in z_arr))
    z_idx = {z: k for k, z in enumerate(z_uniq)}
    dh_fac = C_LIGHT / (100.0 * h * rd)  # c / (H0 * rd)

    G = len(w0_pts)
    w0 = w0_pts[:, None]
    wa = wa_pts[:, None]

    dm_cache = {}
    dh_cache = {}
    for zu in z_uniq:
        # Map [-1, 1] -> [0, zu]
        zp = 0.5 * zu * (nodes + 1.0)
        wp = 0.5 * zu * weights
        inv_E = 1.0 / ez_vec(zp[None, :], w0, wa, om, omr)
        dm_cache[zu] = dh_fac * (inv_E @ wp)
        dh_cache[zu] = dh_fac / ez_vec(np.array([zu])[None, :], w0, wa, om, omr)[:, 0]

    mu = np.empty((G, len(z_arr)))
    for i, (zi, qi) in enumerate(zip(z_arr, q_list)):
        zf = float(zi)
        if qi == "DM_over_rs":
            mu[:, i] = dm_cache[zf]
        elif qi == "DH_over_rs":
            mu[:, i] = dh_cache[zf]
        elif qi == "DV_over_rs":
            mu[:, i] = np.cbrt(zf * dm_cache[zf] ** 2 * dh_cache[zf])
        else:
            raise ValueError(f"Unknown quantity {qi}")
    return mu


def predict_bao_quad_check(z_arr, q_list, w0, wa, h, om, rd, omr=OMEGA_R_REF):
    """Independent scalar scipy.integrate.quad check of predict_bao_matrix."""
    dh_fac = C_LIGHT / (100.0 * h * rd)
    out = np.empty(len(z_arr))
    for i, (zi, qi) in enumerate(zip(z_arr, q_list)):
        def invE(zp):
            return 1.0 / float(ez_vec(zp, w0, wa, om, omr))
        dm = dh_fac * integrate.quad(invE, 0.0, float(zi), epsabs=1e-13, epsrel=1e-13)[0]
        dh = dh_fac * invE(float(zi))
        if qi == "DM_over_rs":
            out[i] = dm
        elif qi == "DH_over_rs":
            out[i] = dh
        else:
            out[i] = (float(zi) * dm * dm * dh) ** (1.0 / 3.0)
    return out


def make_grid(n, kind="linspace"):
    if kind == "linspace":
        w0g = np.linspace(W0_BOUNDS[0], W0_BOUNDS[1], n)
        wag = np.linspace(WA_BOUNDS[0], WA_BOUNDS[1], n)
        W0, WA = np.meshgrid(w0g, wag, indexing="ij")
        w0f, waf = W0.ravel(), WA.ravel()
        lw = np.full(len(w0f), -math.log(len(w0f)))
    elif kind == "midpoint":
        dw0 = (W0_BOUNDS[1] - W0_BOUNDS[0]) / n
        dwa = (WA_BOUNDS[1] - WA_BOUNDS[0]) / n
        w0g = W0_BOUNDS[0] + (np.arange(n) + 0.5) * dw0
        wag = WA_BOUNDS[0] + (np.arange(n) + 0.5) * dwa
        W0, WA = np.meshgrid(w0g, wag, indexing="ij")
        w0f, waf = W0.ravel(), WA.ravel()
        lw = np.full(len(w0f), -math.log(len(w0f)))
    elif kind == "gauss":
        x, wx = np.polynomial.legendre.leggauss(n)
        w0g = 0.5 * (W0_BOUNDS[1] - W0_BOUNDS[0]) * x + 0.5 * (W0_BOUNDS[1] + W0_BOUNDS[0])
        wag = 0.5 * (WA_BOUNDS[1] - WA_BOUNDS[0]) * x + 0.5 * (WA_BOUNDS[1] + WA_BOUNDS[0])
        W0, WA = np.meshgrid(w0g, wag, indexing="ij")
        WX, WY = np.meshgrid(0.5 * wx, 0.5 * wx, indexing="ij")
        w0f, waf = W0.ravel(), WA.ravel()
        lw = np.log((WX * WY).ravel())
    else:
        raise ValueError(kind)
    return w0f, waf, lw


def log_mix(L, log_weights):
    return float(logsumexp(L + log_weights))


class JointEvaluator:
    def __init__(self, z1, d1, q1, C1, z2, d2, q2, C2, h, om, rd, n_grid=30,
                 grid_kind="linspace", omr=OMEGA_R_REF, n_quad=128):
        self.z1, self.d1, self.q1, self.C1 = z1, d1, q1, C1
        self.z2, self.d2, self.q2, self.C2 = z2, d2, q2, C2
        self.h, self.om, self.rd, self.omr = h, om, rd, omr
        self.m1, self.m2, self.u2 = match_dr1_dr2(z1, q1, z2, q2)
        self.n = len(self.m1)

        self.w0, self.wa, self.lw = make_grid(n_grid, grid_kind)
        self.G = len(self.w0)

        mu1_0 = predict_bao_matrix(z1, q1, np.array([-1.0]), np.array([0.0]), h, om, rd, omr, n_quad)[0]
        mu2_0 = predict_bao_matrix(z2, q2, np.array([-1.0]), np.array([0.0]), h, om, rd, omr, n_quad)[0]
        self.e1 = d1 - mu1_0
        self.e2 = d2 - mu2_0
        self.D1 = predict_bao_matrix(z1, q1, self.w0, self.wa, h, om, rd, omr, n_quad) - mu1_0[None, :]
        self.D2 = predict_bao_matrix(z2, q2, self.w0, self.wa, h, om, rd, omr, n_quad) - mu2_0[None, :]

        # Precompute single-release kernels
        self.C1inv = linalg.inv(C1)
        self.C2inv = linalg.inv(C2)
        self.A1 = self.D1 @ self.C1inv
        self.c1 = np.einsum("gi,gi->g", self.A1, self.D1)
        self.L1 = self.A1 @ self.e1 - 0.5 * self.c1

        self.A2 = self.D2 @ self.C2inv
        self.c2 = np.einsum("gi,gi->g", self.A2, self.D2)
        self.L2 = self.A2 @ self.e2 - 0.5 * self.c2

        # Matched sub-blocks & unmatched DR2 QSO
        self.C1M = C1[np.ix_(self.m1, self.m1)]
        self.C2M = C2[np.ix_(self.m2, self.m2)]
        self.s1 = np.sqrt(np.diag(self.C1M))
        self.s2 = np.sqrt(np.diag(self.C2M))
        self.s2_all = np.sqrt(np.diag(C2))
        self.Cu = C2[np.ix_(self.u2, self.u2)]
        self.Cuinv = linalg.inv(self.Cu)
        self.Du = self.D2[:, self.u2]
        self.Au = self.Du @ self.Cuinv
        self.cu = np.einsum("gi,gi->g", self.Au, self.Du)
        self.Lu = self.Au @ self.e2[self.u2] - 0.5 * self.cu

        self.C1M_sqrt = linalg.sqrtm(self.C1M).real
        self.C1M_isqrt = linalg.inv(self.C1M_sqrt)
        self.C2M_sqrt = linalg.sqrtm(self.C2M).real
        self.C2M_isqrt = linalg.inv(self.C2M_sqrt)

        # Matched bin structure
        self.zz = [round(float(z2[j]), 3) for j in self.m2]
        self.bin_redshifts = sorted(set(self.zz))
        self.bin_idx = [np.array([k for k, z in enumerate(self.zz) if z == b]) for b in self.bin_redshifts]
        self.bin_names = [TRACER_MAP[b] for b in self.bin_redshifts]
        self.labels = [f"{TRACER_MAP[z]} {q2[j][:2]}" for z, j in zip(self.zz, self.m2)]

        # Generalized eigenvalues C2M v = lam C1M v
        self.gen_evals = linalg.eigh(self.C2M, self.C1M, eigvals_only=True)
        self.alpha_max = float(np.sqrt(self.gen_evals.min()))
        self.bin_alpha_max = np.array([
            float(np.sqrt(linalg.eigh(self.C2M[np.ix_(ii, ii)], self.C1M[np.ix_(ii, ii)], eigvals_only=True).min()))
            for ii in self.bin_idx
        ])

        # DESI consistency-check correlations
        self.rho_desi = np.array([
            math.sqrt(N_TRACERS[z][0] / N_TRACERS[z][1]) if z in N_TRACERS else LYA_DESI_RHO
            for z in self.zz
        ])
        self.alpha_desi = self.rho_desi * self.s2 / self.s1
        self.alpha_nested_diag = (self.s2 / self.s1) ** 2

    def joint_terms(self, S12_m, include_u=True, tol=1e-13):
        """Exact joint log-LR for general 11x11 Cov(X1_m, X2_m) = S12_m (unmatched QSO indep)."""
        S12 = np.zeros((len(self.d1), self.n))
        S12[self.m1, :] = S12_m
        B = S12.T @ self.C1inv  # (n, 12)
        Sc = self.C2M - S12.T @ self.C1inv @ S12
        Sc = 0.5 * (Sc + Sc.T)
        ev_min = float(linalg.eigvalsh(Sc).min())
        if ev_min <= tol:
            return None, ev_min
        Qc = linalg.inv(Sc)
        r = self.e2[self.m2] - B @ self.e1
        Dc = self.D2[:, self.m2] - self.D1 @ B.T
        Ac = Dc @ Qc
        cc = np.einsum("gi,gi->g", Ac, Dc)
        L = self.L1 + Ac @ r - 0.5 * cc + (self.Lu if include_u else 0.0)
        return dict(L=L, B=B, Ac=Ac, Sc=Sc, ev_min=ev_min), ev_min

    def canonical_corrs(self, S12_m):
        R = self.C1M_isqrt @ S12_m @ self.C2M_isqrt
        sv = linalg.svdvals(R)
        return sv

    def logM_general(self, S12_m, include_u=True, tol=1e-13):
        t, ev = self.joint_terms(S12_m, include_u=include_u, tol=tol)
        if t is None:
            return float("inf"), ev
        return log_mix(t["L"], self.lw), ev

    def logM_from_whitened(self, R, tol=1e-12):
        """Evaluate log M_joint given whitened canonical-correlation matrix R (||R||_2 < 1)."""
        # Exact algebra: Cov(X1m, X2m) = C1M^{1/2} R C2M^{1/2}
        S_unit = np.eye(self.n) - R.T @ R
        S_unit = 0.5 * (S_unit + S_unit.T)
        ev_min = float(linalg.eigvalsh(S_unit).min())
        if ev_min <= tol:
            return float("inf")
        # Solve using whitened residuals u1 = C1M^{-1/2} e1m, u2 = C2M^{-1/2} e2m
        # Note: unmatched QSO in DR1 is independent of matched DR1, so L1 stays exact!
        Q_unit = linalg.inv(S_unit)
        if not hasattr(self, "_U1"):
            self._u1 = self.C1M_isqrt @ self.e1[self.m1]
            self._u2 = self.C2M_isqrt @ self.e2[self.m2]
            self._G1 = self.D1[:, self.m1] @ self.C1M_isqrt
            self._G2 = self.D2[:, self.m2] @ self.C2M_isqrt
        r = self._u2 - R.T @ self._u1
        Gc = self._G2 - self._G1 @ R
        Qr = Q_unit @ r
        QGc = Gc @ Q_unit
        cc = np.einsum("gi,gi->g", QGc, Gc)
        L = self.L1 + Gc @ Qr - 0.5 * cc + self.Lu
        return log_mix(L, self.lw)

    def offset_tolerance_coherent(self, L, A_delta_vec):
        """Sufficient worst-case calibration tolerance b* >= 0 at which the
        calibration-adjusted e-value M_obs / max_{+-} E_{H0, +-b}[M] falls to 20,
        together with the unadjusted e-value after directly shifting the data by
        +-b* and the direct coherent shift b_direct_to_20 needed to move M_obs to 20."""
        lm = log_mix(L, self.lw)
        if lm < LTHR:
            return dict(
                M=math.exp(lm),
                b_star=None,
                max_null_E_at_b_star=None,
                M_shifted_plus_b_star=None,
                M_shifted_minus_b_star=None,
                b_direct_to_20=None,
                deflated_at_0p016=None,
            )

        def log_defl(b):
            return lm - max(log_mix(b * A_delta_vec, self.lw), log_mix(-b * A_delta_vec, self.lw))

        if log_defl(1.0) >= LTHR:
            hi = 10.0
            while log_defl(hi) >= LTHR and hi < 1e4:
                hi *= 2.0
        else:
            hi = 1.0
        b_star = optimize.brentq(lambda b: log_defl(b) - LTHR, 0.0, hi, xtol=1e-11)
        M_plus = float(math.exp(log_mix(L + b_star * A_delta_vec, self.lw)))
        M_minus = float(math.exp(log_mix(L - b_star * A_delta_vec, self.lw)))
        max_null_E = float(math.exp(max(log_mix(b_star * A_delta_vec, self.lw),
                                        log_mix(-b_star * A_delta_vec, self.lw))))

        # Direct coherent shift x at which unadjusted M_obs(X + x * v) == 20:
        # Since f(x) = log_mix(L + x * A_delta_vec) is convex, bracket its minimum.
        def f_shift(x):
            return log_mix(L + x * A_delta_vec, self.lw)

        def df_shift(x):
            z = L + x * A_delta_vec + self.lw
            w = np.exp(z - logsumexp(z))
            return float(w @ A_delta_vec)

        d0 = df_shift(0.0)
        b_direct = None
        if abs(d0) > 1e-15:
            sgn = -1.0 if d0 > 0 else 1.0  # direction in which M decreases
            step = max(b_star, 1e-3)
            x_prev = 0.0
            while step < 1e5:
                x_cur = sgn * step
                if f_shift(x_cur) <= LTHR:
                    lo, hi_d = (x_prev, x_cur) if x_prev < x_cur else (x_cur, x_prev)
                    b_direct = float(optimize.brentq(lambda x: f_shift(x) - LTHR, lo, hi_d, xtol=1e-11))
                    break
                if sgn * df_shift(x_cur) >= 0.0:
                    lo_m, hi_m = (0.0, x_cur) if x_cur > 0 else (x_cur, 0.0)
                    res_m = optimize.minimize_scalar(f_shift, bounds=(lo_m, hi_m), method="bounded")
                    if res_m.fun <= LTHR:
                        lo, hi_d = (0.0, float(res_m.x)) if res_m.x > 0 else (float(res_m.x), 0.0)
                        b_direct = float(optimize.brentq(lambda x: f_shift(x) - LTHR, lo, hi_d, xtol=1e-11))
                    break
                x_prev = x_cur
                step *= 2.0

        # Local posterior-weighted slope vs extreme prior-box corner projection
        z0 = L + self.lw
        w_post = np.exp(z0 - logsumexp(z0))
        post_slope = float(w_post @ A_delta_vec)
        kmax = int(np.argmax(np.abs(A_delta_vec)))

        return dict(
            M=math.exp(lm),
            b_star=float(b_star),
            max_null_E_at_b_star=max_null_E,
            M_shifted_plus_b_star=M_plus,
            M_shifted_minus_b_star=M_minus,
            b_direct_to_20=b_direct,
            post_slope=post_slope,
            max_abs_proj=float(abs(A_delta_vec[kmax])),
            argmax_w0_wa=[float(self.w0[kmax]), float(self.wa[kmax])],
            deflated_at_0p01=float(math.exp(log_defl(0.01))),
            deflated_at_0p016=float(math.exp(log_defl(0.016))),
            deflated_at_0p02=float(math.exp(log_defl(0.02))),
            deflated_at_0p05=float(math.exp(log_defl(0.05))),
        )

    def offset_tolerance_mahalanobis(self, L, A_mat, C_cov):
        """Sufficient worst-case calibration tolerance b* for arbitrary offset
        ||C_cov^{-1/2} delta||_2 <= b (M_obs / max_{||u||<=b} E_{H0, C^{1/2} u}[M] = 20),
        plus the certified convex global minimum min_{||u||<=b*} M_obs(X + C^{1/2} u)
        and the worst-direction direct-shift breakdown radius b_direct_to_20.

        By convexity of phi(u) = log sum_g w_g exp(v_g . u), the supremum over
        ||u||_2 <= b is attained on the sphere ||u||_2 = b and solved by fixed-point
        KKT iteration (u || grad phi(u)) from extremal grid directions.
        """
        lm = log_mix(L, self.lw)
        if lm < LTHR:
            return dict(
                M=math.exp(lm),
                b_star=None,
                min_M_at_b_star=None,
                b_direct_to_20=None,
            )
        C_sqrt = linalg.sqrtm(C_cov).real
        V = A_mat @ C_sqrt  # (G, d)
        v_norms = linalg.norm(V, axis=1)
        kmax = int(np.argmax(v_norms))

        # Fast exact check: evaluate along extremal directions (corners) and iterate fixed-point
        # Since phi is dominated by extreme v_g, maximize phi(b * u) over ||u||=1.
        def max_phi(b):
            best = -1e300
            # Start from top-norm grid directions and top opposite directions
            order = np.argsort(v_norms)[::-1]
            cands = list(order[:6]) + [int(np.argmin(V[:, j])) for j in range(V.shape[1])] + [int(np.argmax(V[:, j])) for j in range(V.shape[1])]
            seen = set()
            for idx in cands:
                if idx in seen:
                    continue
                seen.add(idx)
                u = V[idx] / max(v_norms[idx], 1e-30)
                for _ in range(25):
                    z = b * (V @ u) + self.lw
                    z -= logsumexp(z)
                    g = V.T @ np.exp(z)
                    gn = linalg.norm(g)
                    if gn < 1e-15:
                        break
                    unew = g / gn
                    if linalg.norm(unew - u) < 1e-12:
                        u = unew
                        break
                    u = unew
                val = log_mix(b * (V @ u), self.lw)
                if val > best:
                    best = val
            return best

        def log_defl(b):
            return lm - max_phi(b)

        # Conservative upper bracket from single-point dominance:
        hi = min(1.0, (lm - LTHR + math.log(1.0 / np.exp(self.lw[kmax]))) / max(v_norms[kmax], 1e-12))
        hi = max(hi * 1.5, 0.01)
        while log_defl(hi) >= LTHR:
            hi *= 2.0
        b_star = optimize.brentq(lambda b: log_defl(b) - LTHR, 0.0, hi, xtol=1e-11)
        # Also note closed-form lower bound b_lower = (lm - log(20)) / max_g ||v_g||_2
        b_cs_bound = (lm - LTHR) / float(v_norms[kmax])

        # Certified global minimum of convex log M_obs(X + C_sqrt u) over ||u||_2 <= r
        z0 = L + self.lw
        w_post = np.exp(z0 - logsumexp(z0))
        g0 = V.T @ w_post
        post_slope_norm = float(linalg.norm(g0))

        def min_logM_at_r(r):
            def f(u):
                return float(logsumexp(L + V @ u + self.lw))
            def gr(u):
                z = L + V @ u + self.lw
                return V.T @ np.exp(z - logsumexp(z))
            con = [{"type": "ineq", "fun": lambda u: r * r - float(u @ u), "jac": lambda u: -2.0 * u}]
            u0 = -r * g0 / max(post_slope_norm, 1e-15)
            res = optimize.minimize(f, u0, jac=gr, constraints=con, method="SLSQP",
                                    options=dict(maxiter=400, ftol=1e-13))
            u = res.x
            gu = gr(u)
            un = float(linalg.norm(u))
            gn = float(linalg.norm(gu))
            kkt = float(linalg.norm(gu / max(gn, 1e-15) + u / max(un, 1e-15))) if un > 1e-12 and gn > 1e-12 else gn
            return float(res.fun), kkt

        lm_at_bstar, kkt_bstar = min_logM_at_r(b_star)
        hi_d = max(b_star, 0.05)
        while min_logM_at_r(hi_d)[0] > LTHR and hi_d < 100.0:
            hi_d *= 2.0
        if min_logM_at_r(hi_d)[0] <= LTHR:
            b_direct = float(optimize.brentq(lambda r: min_logM_at_r(r)[0] - LTHR, 0.0, hi_d, xtol=1e-8))
            _, kkt_bdir = min_logM_at_r(b_direct)
        else:
            b_direct, kkt_bdir = None, None

        return dict(
            M=math.exp(lm),
            b_star=float(b_star),
            b_cs_conservative_lb=float(b_cs_bound),
            min_M_at_b_star=float(math.exp(lm_at_bstar)),
            b_direct_to_20=b_direct,
            kkt_resid_at_b_star=float(kkt_bstar),
            kkt_resid_at_b_direct=float(kkt_bdir) if kkt_bdir is not None else None,
            post_slope_norm=post_slope_norm,
            max_grid_v_norm=float(v_norms[kmax]),
            argmax_w0_wa=[float(self.w0[kmax]), float(self.wa[kmax])],
        )


def optimize_canonical_cap(ev: JointEvaluator, rho: float, block_diag: bool = True,
                           n_starts: int = 30, seed: int = 42, find_max: bool = False):
    """Minimize (or maximize) log M_joint over ||C1M^{-1/2} S12 C2M^{-1/2}||_2 <= rho."""
    rng = np.random.default_rng(seed)
    sign = -1.0 if find_max else 1.0

    if block_diag:
        # Exact SVD parameterization: 1x1 block (1 var) + five 2x2 blocks (4 vars each = 20 vars)
        # 2x2 matrix: R(theta) diag(s1, s2) R(phi)^T with s1, s2 in [-rho, rho]
        def unpack(x):
            R = np.zeros((ev.n, ev.n))
            R[0, 0] = x[0]
            pos = 1
            for ii in ev.bin_idx[1:]:
                th, ph, s1, s2 = x[pos:pos + 4]
                pos += 4
                ct, st = math.cos(th), math.sin(th)
                cp, sp = math.cos(ph), math.sin(ph)
                U = np.array([[ct, -st], [st, ct]])
                Vt = np.array([[cp, sp], [-sp, cp]])
                R[np.ix_(ii, ii)] = U @ np.diag([s1, s2]) @ Vt
            return R

        bnds = [(-rho, rho)]
        for _ in ev.bin_idx[1:]:
            bnds += [(-math.pi, math.pi), (-math.pi, math.pi), (-rho, rho), (-rho, rho)]

        def obj(x):
            return sign * ev.logM_from_whitened(unpack(x))

        best = None
        for s in range(n_starts):
            if s == 0:
                x0 = np.array([0.0] * len(bnds))
            else:
                x0 = np.array([rng.uniform(lo, hi) for lo, hi in bnds])
            r = optimize.minimize(obj, x0, method="L-BFGS-B", bounds=bnds, options=dict(maxiter=400, ftol=1e-12))
            if best is None or r.fun < best.fun:
                best = r
        val = float(math.exp(sign * best.fun))
        R_best = unpack(best.x)
        return val, float(linalg.svdvals(R_best).max())
    else:
        # Full 11x11: projected gradient descent with exact SVD singular-value clipping!
        # Since M_joint is evaluated via logM_from_whitened, use finite-diff or exact analytic gradient!
        # Derive exact analytic gradient of log M_joint w.r.t. whitened R (11x11):
        # L_g(R) = L1_g + Lu_g + g_c^T Q r - 0.5 g_c^T Q g_c, where Q = (I - R^T R)^{-1},
        # r = u2 - R^T u1, g_c = G2_g - G1_g R.
        # Notice L_g(R) = L1_g + Lu_g - 0.5 (r - g_c)^T Q (r - g_c) + 0.5 r^T Q r
        # Wait: let v_g = g_c - r = (G2_g - u2) - (G1_g - u1) R = d2_g - d1_g R.
        # Exact identity: L_g(R) = L1_g + Lu_g + 0.5 r^T Q r - 0.5 v_g^T Q v_g!
        # Check: 0.5(r^T Q r - (g_c - r)^T Q (g_c - r)) = g_c^T Q r - 0.5 g_c^T Q g_c. EXACT!
        u1 = ev.C1M_isqrt @ ev.e1[ev.m1]
        u2 = ev.C2M_isqrt @ ev.e2[ev.m2]
        G1 = ev.D1[:, ev.m1] @ ev.C1M_isqrt
        G2 = ev.D2[:, ev.m2] @ ev.C2M_isqrt
        # Wait: d_g = (u2 - G2_g) - R^T (u1 - G1_g) = y2_g - R^T y1_g!
        Y1 = u1[None, :] - G1  # (G, n)
        Y2 = u2[None, :] - G2  # (G, n)
        const_g = ev.L1 + ev.Lu + ev.lw

        def val_and_grad(R):
            S = np.eye(ev.n) - R.T @ R
            Q = linalg.inv(0.5 * (S + S.T))
            r = u2 - R.T @ u1
            Qr = Q @ r
            D = Y2 - Y1 @ R  # (G, n)
            DQ = D @ Q
            q_quad = np.einsum("gi,gi->g", DQ, D)
            lg = const_g + 0.5 * float(r @ Qr) - 0.5 * q_quad
            lse = float(logsumexp(lg))
            w = np.exp(lg - lse)  # (G,)
            # Derivative of 0.5 r^T Q r w.r.t. R:
            # dr = -dR^T u1 -> -u1 (Qr)^T; dQ = Q (dR^T R + R^T dR) Q -> + R Qr (Qr)^T
            grad_r = np.outer(R @ Qr - u1, Qr)
            # Derivative of -0.5 sum_g w_g d_g^T Q d_g w.r.t. R:
            # dD = -Y1 dR -> + Y1^T (w[:,None] * DQ); dQ -> - R (DQ^T (w * DQ))
            WDQ = w[:, None] * DQ
            grad_d = Y1.T @ WDQ - R @ (DQ.T @ WDQ)
            grad = grad_r + grad_d
            return lse, grad

        def proj(R):
            U, sv, Vt = linalg.svd(R, full_matrices=False)
            sv = np.clip(sv, 0.0, rho)
            return (U * sv[None, :]) @ Vt

        best_val = 1e300
        best_sv = 0.0
        for s in range(n_starts):
            if s == 0:
                R = np.zeros((ev.n, ev.n))
            elif s == 1:
                R = proj(ev.C1M_isqrt @ (ev.C1M / 3.0) @ ev.C2M_isqrt)
            elif s == 2:
                # Rank-1 aligned with LRG2 DM direction (index 3)
                R = np.zeros((ev.n, ev.n))
                R[3, 3] = rho
            elif s < 8:
                # Rank-1 inside single bin
                R = np.zeros((ev.n, ev.n))
                ii = ev.bin_idx[(s - 3) % len(ev.bin_idx)]
                v1 = rng.standard_normal(len(ii)); v1 /= linalg.norm(v1)
                v2 = rng.standard_normal(len(ii)); v2 /= linalg.norm(v2)
                R[np.ix_(ii, ii)] = rho * np.outer(v1, v2)
            else:
                M = rng.standard_normal((ev.n, ev.n))
                R = proj(M * (rho / max(linalg.svdvals(M).max(), 1e-12)) * rng.uniform(0.3, 1.0))

            step = 0.1
            f_cur, g_cur = val_and_grad(R)
            f_cur *= sign
            for it in range(250):
                accepted = False
                for _ in range(12):
                    Rn = proj(R - step * sign * g_cur)
                    fn, gn = val_and_grad(Rn)
                    fn *= sign
                    if fn <= f_cur - 1e-12:
                        R, f_cur, g_cur = Rn, fn, gn
                        step = min(step * 1.3, 2.0)
                        accepted = True
                        break
                    step *= 0.5
                if not accepted or step < 1e-9:
                    break
            if f_cur < best_val:
                best_val = f_cur
                best_sv = float(linalg.svdvals(R).max())
        return float(math.exp(sign * best_val)), best_sv


def analyze_one_background(z1, d1, q1, C1, z2, d2, q2, C2, h, om, rd, n_grid=30,
                           grid_kind="linspace", omr=OMEGA_R_REF, do_caps=True):
    ev = JointEvaluator(z1, d1, q1, C1, z2, d2, q2, C2, h, om, rd, n_grid, grid_kind, omr)
    M1 = float(math.exp(log_mix(ev.L1, ev.lw)))
    M2 = float(math.exp(log_mix(ev.L2, ev.lw)))

    # LRG2-dropped DR2
    keep_no_lrg2 = np.array([i for i, z in enumerate(z2) if abs(float(z) - 0.706) > 0.02])
    C2_nl = C2[np.ix_(keep_no_lrg2, keep_no_lrg2)]
    D2_nl = ev.D2[:, keep_no_lrg2]
    A2_nl = D2_nl @ linalg.inv(C2_nl)
    L2_nl = A2_nl @ ev.e2[keep_no_lrg2] - 0.5 * np.einsum("gi,gi->g", A2_nl, D2_nl)
    M2_no_lrg2 = float(math.exp(log_mix(L2_nl, ev.lw)))

    # Model-free weights
    w_star = (THR - M1) / (M2 - M1) if M2 != M1 else None
    model_free = dict(
        M_DR1=M1,
        M_DR2=M2,
        M_DR2_no_LRG2=M2_no_lrg2,
        equal_avg=0.5 * (M1 + M2),
        dr3_time_1_9_3_9=(M1 + 3.0 * M2) / 9.0,
        precision_1_3_2_3=(M1 + 2.0 * M2) / 3.0,
        precision_1_4_3_4=0.25 * M1 + 0.75 * M2,
        dr1_free_half=0.5 * M2,
        w2_for_20=float(w_star) if w_star is not None else None,
    )

    # 1. One-fraction family Sigma_12 = alpha_1 C1M
    def f_1frac(a):
        return ev.logM_general(a * ev.C1M)[0]

    res_1f = optimize.minimize_scalar(f_1frac, bounds=(0.0, ev.alpha_max * 0.9999), method="bounded",
                                      options=dict(xatol=1e-9))
    M_1frac_0 = float(math.exp(f_1frac(0.0)))
    M_1frac_13 = float(math.exp(f_1frac(1.0 / 3.0)))
    M_1frac_min = float(math.exp(res_1f.fun))
    a1_argmin = float(res_1f.x)
    # Also without DR2 QSO
    M_1frac_13_noQSO = float(math.exp(ev.logM_general(ev.C1M / 3.0, include_u=False)[0]))

    # 2. Exact multivariate strictly-nested covariance Sigma_12 = C2M (and scaled gamma * C2M)
    c1_minus_c2_mineig = float(linalg.eigvalsh(ev.C1M - ev.C2M).min())
    cc_nested = ev.canonical_corrs(ev.C2M)
    M_nested_exact = float(math.exp(ev.logM_general(ev.C2M)[0]))
    res_gam = optimize.minimize_scalar(lambda g: ev.logM_general(g * ev.C2M)[0], bounds=(0.0, 1.0),
                                       method="bounded", options=dict(xatol=1e-9))
    M_nested_gamma_min = float(math.exp(res_gam.fun))
    gam_argmin = float(res_gam.x)

    # 3. DESI consistency-check correlation completions (all 4 + PSD check!)
    S_desi_reg = ev.C1M @ np.diag(ev.alpha_desi)
    S_desi_regT = np.diag(ev.alpha_desi) @ ev.C1M
    S_desi_reg_sym = 0.5 * (S_desi_reg + S_desi_regT)
    S_desi_sym = np.diag(np.sqrt(ev.alpha_desi)) @ ev.C1M @ np.diag(np.sqrt(ev.alpha_desi))
    S_desi_sqrt = np.zeros((ev.n, ev.n))
    S_desi_diagR = np.zeros((ev.n, ev.n))
    for ii in ev.bin_idx:
        a1 = linalg.sqrtm(ev.C1M[np.ix_(ii, ii)]).real
        a2 = linalg.sqrtm(ev.C2M[np.ix_(ii, ii)]).real
        Mx = ev.rho_desi[ii[0]] * a1 @ a2
        S_desi_sqrt[np.ix_(ii, ii)] = 0.5 * (Mx + Mx.T)
        # Same-quantity rho * s1_i * s2_j * (R1+R2)/2 inside bin
        C1b = ev.C1M[np.ix_(ii, ii)]
        C2b = ev.C2M[np.ix_(ii, ii)]
        d1b = np.sqrt(np.diag(C1b))
        d2b = np.sqrt(np.diag(C2b))
        R1b = C1b / np.outer(d1b, d1b)
        R2b = C2b / np.outer(d2b, d2b)
        S_desi_diagR[np.ix_(ii, ii)] = ev.rho_desi[ii[0]] * np.outer(d1b, d2b) * (0.5 * (R1b + R2b))

    desi_comp = {}
    for name, S in [
        ("regression_C1_diagA", S_desi_reg),
        ("sym_sqrtD_C1_sqrtD", S_desi_sym),
        ("per_bin_rho_sqrtC1_sqrtC2", S_desi_sqrt),
        ("per_bin_rho_s1_Ravg_s2", S_desi_diagR),
    ]:
        lm_v, ev_sc = ev.logM_general(S)
        cc_v = ev.canonical_corrs(S)
        desi_comp[name] = dict(
            M=float(math.exp(lm_v)) if math.isfinite(lm_v) else None,
            sc_min_eig=float(ev_sc),
            max_canon_corr=float(cc_v.max()),
            psd_ok=bool(ev_sc > 0 and cc_v.max() < 1.0),
        )
    M_desi_reg_noQSO = float(math.exp(ev.logM_general(S_desi_reg, include_u=False)[0]))
    M_nested_diag_reg = float(math.exp(ev.logM_general(ev.C1M @ np.diag(ev.alpha_nested_diag))[0]))

    # 4. Per-bin noise-fraction worst case (regression form diag(alpha_b))
    def vec_from_bins(ab):
        a = np.zeros(ev.n)
        for val, ii in zip(ab, ev.bin_idx):
            a[ii] = val
        return a

    def min_per_bin(bnds, n_starts=60):
        rng = np.random.default_rng(20261225)
        best = None
        starts = [np.array([0.5 * (lo + hi) for lo, hi in bnds])] + [
            np.array([rng.uniform(lo, hi) for lo, hi in bnds]) for _ in range(n_starts)
        ]
        for x0 in starts:
            r = optimize.minimize(lambda x: ev.logM_general(ev.C1M @ np.diag(vec_from_bins(x)))[0],
                                  x0, method="L-BFGS-B", bounds=bnds, options=dict(maxiter=400, ftol=1e-13))
            if best is None or r.fun < best.fun:
                best = r
        return dict(M_min=float(math.exp(best.fun)),
                    argmin=dict(zip(ev.bin_names, [round(float(v), 5) for v in best.x])))

    cap_nested = [float(ev.alpha_nested_diag[ii].min()) for ii in ev.bin_idx]
    a_desi_bin = [float(ev.alpha_desi[ii].mean()) for ii in ev.bin_idx]
    per_bin = dict(
        nested_cap=min_per_bin([(0.0, c) for c in cap_nested]),
        desi_span_0p25_0p49=min_per_bin([(0.25, min(0.49, 0.98 * m)) for m in ev.bin_alpha_max]),
        desi_pm_0p1=min_per_bin([(max(0.0, a - 0.1), min(a + 0.1, 0.99 * m)) for a, m in zip(a_desi_bin, ev.bin_alpha_max)]),
        full_psd_0p95=min_per_bin([(0.0, 0.95 * m) for m in ev.bin_alpha_max]),
    )
    # Also exact nested-cap per-bin scaling Sigma_12,b = gamma_b * C2M,b, gamma_b in [0, 1]
    def min_per_bin_nested_scaled(n_starts=60):
        rng = np.random.default_rng(20261226)
        bnds = [(0.0, 1.0)] * len(ev.bin_idx)
        def obj_g(gvec):
            S = np.zeros((ev.n, ev.n))
            for gv, ii in zip(gvec, ev.bin_idx):
                S[np.ix_(ii, ii)] = gv * ev.C2M[np.ix_(ii, ii)]
            return ev.logM_general(S)[0]
        best = None
        for s in range(n_starts + 1):
            x0 = np.full(len(bnds), 0.5) if s == 0 else rng.uniform(0.0, 1.0, len(bnds))
            r = optimize.minimize(obj_g, x0, method="L-BFGS-B", bounds=bnds, options=dict(maxiter=400, ftol=1e-13))
            if best is None or r.fun < best.fun:
                best = r
        return dict(M_min=float(math.exp(best.fun)),
                    argmin=dict(zip(ev.bin_names, [round(float(v), 5) for v in best.x])))

    per_bin["scaled_nested_C2M_gamma_0_1"] = min_per_bin_nested_scaled()

    # 5. Per-quantity noise-fraction worst case (0 <= alpha_i <= nested_diag_i)
    def min_per_qty(n_starts=60):
        rng = np.random.default_rng(20261227)
        bnds = [(0.0, float(c)) for c in ev.alpha_nested_diag]
        best = None
        for s in range(n_starts + 1):
            x0 = np.array([0.5 * c for _, c in bnds]) if s == 0 else np.array([rng.uniform(0.0, c) for _, c in bnds])
            r = optimize.minimize(lambda x: ev.logM_general(ev.C1M @ np.diag(x))[0],
                                  x0, method="L-BFGS-B", bounds=bnds, options=dict(maxiter=400, ftol=1e-13))
            if best is None or r.fun < best.fun:
                best = r
        return dict(M_min=float(math.exp(best.fun)),
                    argmin=dict(zip(ev.labels, [round(float(v), 5) for v in best.x])))

    per_qty_nested = min_per_qty()

    # 6. Canonical-correlation-capped PSD-feasible bounds
    caps = {}
    if do_caps:
        for rho in (0.10, 0.18, 0.22, 0.30, 0.50, 0.70, 0.75):
            bd_min, bd_sv = optimize_canonical_cap(ev, rho, block_diag=True, n_starts=25, seed=101)
            full_min, full_sv = optimize_canonical_cap(ev, rho, block_diag=False, n_starts=18, seed=202)
            caps[f"{rho:.2f}"] = dict(block_diag_min=bd_min, block_diag_sv=bd_sv,
                                      full_min=full_min, full_sv=full_sv)

    # 7. Pipeline-offset tolerances b*
    t13, _ = ev.joint_terms(ev.C1M / 3.0)
    t_min, _ = ev.joint_terms(a1_argmin * ev.C1M)
    t_nest, _ = ev.joint_terms(ev.C2M)
    t_desi, _ = ev.joint_terms(S_desi_reg)

    gal_mask = np.array([0.0 if z > 2.0 else 1.0 for z in ev.zz])
    lya_mask = 1.0 - gal_mask
    s1_all = np.sqrt(np.diag(C1))

    # Common-mode offset delta_1 = delta_2 = b * sigma_DR2 on matched quantities:
    d1_cm = np.zeros(len(d1))
    d1_cm[ev.m1] = ev.s2
    dy_cm_13 = ev.s2 - (1.0 / 3.0) * ev.s2  # (I - B) delta_1 = (2/3) s2
    A_cm_13 = (ev.A1 @ d1_cm) + (t13["Ac"] @ dy_cm_13)

    dy_cm_nest = ev.s2 - (ev.C2M @ linalg.inv(ev.C1M) @ ev.s2)
    A_cm_nest = (ev.A1 @ d1_cm) + (t_nest["Ac"] @ dy_cm_nest)

    # DR1-side offset delta_1 = b * sigma_DR1 (matched entries only):
    d1_m_s1 = np.zeros(len(d1))
    d1_m_s1[ev.m1] = ev.s1
    A_dr1_13 = (ev.A1 @ d1_m_s1) - (t13["Ac"] @ ((1.0 / 3.0) * ev.s1))

    s2_m_in_all = np.zeros(len(d2))
    s2_m_in_all[ev.m2] = ev.s2

    offsets = dict(
        joint_1_3_coherent_11=ev.offset_tolerance_coherent(t13["L"], t13["Ac"] @ ev.s2),
        joint_1_3_galaxies_9=ev.offset_tolerance_coherent(t13["L"], t13["Ac"] @ (ev.s2 * gal_mask)),
        joint_1_3_lya_2=ev.offset_tolerance_coherent(t13["L"], t13["Ac"] @ (ev.s2 * lya_mask)),
        joint_1_3_mahalanobis_11=ev.offset_tolerance_mahalanobis(t13["L"], t13["Ac"], ev.C2M),
        joint_1_3_DR1_side_11=ev.offset_tolerance_coherent(t13["L"], A_dr1_13),
        joint_1_3_common_mode_11=ev.offset_tolerance_coherent(t13["L"], A_cm_13),
        joint_1f_argmin_coherent_11=ev.offset_tolerance_coherent(t_min["L"], t_min["Ac"] @ ev.s2),
        joint_nested_C2M_coherent_11=ev.offset_tolerance_coherent(t_nest["L"], t_nest["Ac"] @ ev.s2),
        joint_nested_C2M_common_mode_11=ev.offset_tolerance_coherent(t_nest["L"], A_cm_nest),
        joint_nested_C2M_mahalanobis_11=ev.offset_tolerance_mahalanobis(t_nest["L"], t_nest["Ac"], ev.C2M),
        joint_desi_reg_coherent_11=ev.offset_tolerance_coherent(t_desi["L"], t_desi["Ac"] @ ev.s2),
        DR2_alone_coherent_11=ev.offset_tolerance_coherent(ev.L2, ev.A2 @ s2_m_in_all),
        DR2_alone_coherent_13=ev.offset_tolerance_coherent(ev.L2, ev.A2 @ ev.s2_all),
        DR2_alone_mahalanobis_13=ev.offset_tolerance_mahalanobis(ev.L2, ev.A2, C2),
    )

    # 8. Null test d = (X2 - mu2_0) - (X1 - mu1_0)
    d_c = ev.e2[ev.m2] - ev.e1[ev.m1]
    null_tests = {}
    for nm, V in [
        ("indep_alpha_0", ev.C1M + ev.C2M),
        ("alpha_0.25", 0.5 * ev.C1M + ev.C2M),
        ("alpha_1_3", (1.0 / 3.0) * ev.C1M + ev.C2M),
        ("alpha_0.40", 0.2 * ev.C1M + ev.C2M),
        ("alpha_0.47", (1.0 - 2.0 * 0.47) * ev.C1M + ev.C2M),
        ("nested_C2M", ev.C1M - ev.C2M),
        ("desi_reg", ev.C1M + ev.C2M - S_desi_reg - S_desi_reg.T),
    ]:
        c2 = float(d_c @ linalg.solve(V, d_c))
        null_tests[nm] = dict(chi2=c2, dof=ev.n, p=float(stats.chi2.sf(c2, ev.n)))

    return dict(
        background=dict(h=h, om=om, rd=rd, omr=omr),
        model_free=model_free,
        one_fraction=dict(
            alpha_max=ev.alpha_max,
            M_alpha_0=M_1frac_0,
            M_alpha_1_3=M_1frac_13,
            M_alpha_1_3_no_DR2_QSO=M_1frac_13_noQSO,
            M_min=M_1frac_min,
            alpha_argmin=a1_argmin,
            max_canon_corr_at_1_3=float(ev.canonical_corrs(ev.C1M / 3.0).max()),
            min_canon_corr_at_1_3=float(ev.canonical_corrs(ev.C1M / 3.0).min()),
        ),
        exact_nested_C2M=dict(
            C1M_minus_C2M_min_eig=c1_minus_c2_mineig,
            psd_feasible=bool(c1_minus_c2_mineig > 0),
            canon_corrs_min_max=[float(cc_nested.min()), float(cc_nested.max())],
            M_exact_nested=M_nested_exact,
            M_gamma_min=M_nested_gamma_min,
            gamma_argmin=gam_argmin,
            M_per_qty_nested_diag_reg=M_nested_diag_reg,
        ),
        desi_completions=desi_comp,
        desi_reg_no_DR2_QSO=M_desi_reg_noQSO,
        per_bin_worst_case=per_bin,
        per_qty_nested_worst_case=per_qty_nested,
        canonical_caps=caps,
        offsets=offsets,
        null_tests=null_tests,
    )


def main():
    t0 = time.time()
    z1, d1, q1, C1 = load_bao("dr1")
    z2, d2, q2, C2 = load_bao("dr2")
    C2_tab4 = build_table_iv_cov(z2, q2)

    # Sanity check: GL distance integrator vs scipy.integrate.quad
    test_w0 = np.array([-1.0, -0.856, -0.5, -1.5])
    test_wa = np.array([0.0, -0.430, 1.0, -2.0])
    mu_gl = predict_bao_matrix(z2, q2, test_w0, test_wa, 0.6766, 0.3111, 147.05, n_quad=128)
    max_q_err = max(
        float(np.max(np.abs(mu_gl[i] - predict_bao_quad_check(z2, q2, test_w0[i], test_wa[i], 0.6766, 0.3111, 147.05))))
        for i in range(len(test_w0))
    )
    print(f"GL-128 vs scipy.quad max abs error: {max_q_err:.3e}")
    assert max_q_err < 1e-11

    # 1. Grid & quadrature convergence table (baseline background a, released cov)
    conv = []
    for kind, n in [("linspace", 15), ("linspace", 30), ("linspace", 60), ("linspace", 120),
                    ("linspace", 240), ("midpoint", 60), ("midpoint", 120), ("gauss", 30), ("gauss", 60)]:
        ev = JointEvaluator(z1, d1, q1, C1, z2, d2, q2, C2, 0.6766, 0.3111, 147.05, n_grid=n, grid_kind=kind)
        M1 = float(math.exp(log_mix(ev.L1, ev.lw)))
        M2 = float(math.exp(log_mix(ev.L2, ev.lw)))
        M13 = float(math.exp(ev.logM_general(ev.C1M / 3.0)[0]))
        Mnest = float(math.exp(ev.logM_general(ev.C2M)[0]))
        res1 = optimize.minimize_scalar(lambda a: ev.logM_general(a * ev.C1M)[0],
                                        bounds=(0.0, ev.alpha_max * 0.9999), method="bounded")
        t13, _ = ev.joint_terms(ev.C1M / 3.0)
        b13 = ev.offset_tolerance_coherent(t13["L"], t13["Ac"] @ ev.s2)["b_star"]
        row = dict(kind=kind, n=n, G=n * n, M_DR1=M1, M_DR2=M2, eq_avg=0.5 * (M1 + M2),
                   M_1f_1_3=M13, M_1f_min=float(math.exp(res1.fun)), alpha_min=float(res1.x),
                   M_nested_C2M=Mnest, b_star_1_3=b13)
        conv.append(row)
        print(f"CONV {kind:8s} {n:3d}x{n:<3d} | M1={M1:.5f} M2={M2:.5f} M13={M13:.5f} Mmin={row['M_1f_min']:.5f} Mnest={Mnest:.5f} b*={b13:.6f}")

    # 2. Full analysis across all 4 Planck columns (released likelihood cov, 30x30 linspace matching 2607.28918)
    bg_rel_30 = {}
    print("\n=== ALL 4 PLANCK COLUMNS (RELEASED COV, 30x30 LINSPACE) ===")
    for key, desc, h, om, rd in BACKGROUNDS:
        res = analyze_one_background(z1, d1, q1, C1, z2, d2, q2, C2, h, om, rd,
                                     n_grid=30, grid_kind="linspace", do_caps=True)
        res["description"] = desc
        bg_rel_30[key] = res
        mf = res["model_free"]
        of = res["one_fraction"]
        ne = res["exact_nested_C2M"]
        print(f"[{key}] M1={mf['M_DR1']:.3f} M2={mf['M_DR2']:.3f} eq={mf['equal_avg']:.3f} dr3={mf['dr3_time_1_9_3_9']:.3f} | "
              f"1f(1/3)={of['M_alpha_1_3']:.3f} 1f_min={of['M_min']:.3f}(@{of['alpha_argmin']:.3f}) | "
              f"nest={ne['M_exact_nested']:.3f} gam_min={ne['M_gamma_min']:.3f} | "
              f"pb_nest={res['per_bin_worst_case']['nested_cap']['M_min']:.3f} "
              f"pb_gam={res['per_bin_worst_case']['scaled_nested_C2M_gamma_0_1']['M_min']:.3f} | "
              f"b*(1/3)={res['offsets']['joint_1_3_coherent_11']['b_star']}")

    # 3. Continuous flat prior check (Gauss-Legendre 60x60) across all 4 Planck columns (released cov)
    bg_rel_gl60 = {}
    print("\n=== ALL 4 PLANCK COLUMNS (RELEASED COV, GL 60x60 CONTINUOUS) ===")
    for key, desc, h, om, rd in BACKGROUNDS:
        res = analyze_one_background(z1, d1, q1, C1, z2, d2, q2, C2, h, om, rd,
                                     n_grid=60, grid_kind="gauss", do_caps=False)
        res["description"] = desc
        bg_rel_gl60[key] = res
        mf = res["model_free"]
        of = res["one_fraction"]
        ne = res["exact_nested_C2M"]
        print(f"[{key}] M1={mf['M_DR1']:.3f} M2={mf['M_DR2']:.3f} eq={mf['equal_avg']:.3f} | "
              f"1f(1/3)={of['M_alpha_1_3']:.3f} 1f_min={of['M_min']:.3f} nest={ne['M_exact_nested']:.3f} "
              f"pb_nest={res['per_bin_worst_case']['nested_cap']['M_min']:.3f} "
              f"b*(1/3)={res['offsets']['joint_1_3_coherent_11']['b_star']}")

    # 4. Table IV summary covariance across all 4 Planck columns (30x30 linspace)
    bg_tab4_30 = {}
    print("\n=== ALL 4 PLANCK COLUMNS (DR2 TABLE IV COV, 30x30 LINSPACE) ===")
    for key, desc, h, om, rd in BACKGROUNDS:
        res = analyze_one_background(z1, d1, q1, C1, z2, d2, q2, C2_tab4, h, om, rd,
                                     n_grid=30, grid_kind="linspace", do_caps=False)
        res["description"] = desc
        bg_tab4_30[key] = res
        mf = res["model_free"]
        of = res["one_fraction"]
        ne = res["exact_nested_C2M"]
        print(f"[{key}] M1={mf['M_DR1']:.3f} M2={mf['M_DR2']:.3f} eq={mf['equal_avg']:.3f} | "
              f"1f(1/3)={of['M_alpha_1_3']:.3f} 1f_min={of['M_min']:.3f} nest={ne['M_exact_nested']:.3f} "
              f"nest_psd={ne['psd_feasible']} pb_nest={res['per_bin_worst_case']['nested_cap']['M_min']:.3f} "
              f"b*(1/3)={res['offsets']['joint_1_3_coherent_11']['b_star']}")

    # 5. Radiation density omega_r sensitivity (a_mixed, released cov, 30x30)
    omr_sens = {}
    for omr_val in (9.0e-5, 9.24e-5, 0.0):
        ev = JointEvaluator(z1, d1, q1, C1, z2, d2, q2, C2, 0.6766, 0.3111, 147.05,
                            n_grid=30, grid_kind="linspace", omr=omr_val)
        omr_sens[str(omr_val)] = dict(
            M_DR1=float(math.exp(log_mix(ev.L1, ev.lw))),
            M_DR2=float(math.exp(log_mix(ev.L2, ev.lw))),
            M_1f_1_3=float(math.exp(ev.logM_general(ev.C1M / 3.0)[0])),
            M_nested_C2M=float(math.exp(ev.logM_general(ev.C2M)[0])),
        )
    print("\n=== OMEGA_R SENSITIVITY ===", json.dumps(omr_sens, indent=2))

    # 6. Composite-null worst cases (Proposition 4) across self-consistent (b)-(d) and all (a)-(d)
    def comp_summary(d, keys):
        return dict(
            M_DR2_min=min(d[k]["model_free"]["M_DR2"] for k in keys),
            equal_avg_min=min(d[k]["model_free"]["equal_avg"] for k in keys),
            dr3_time_min=min(d[k]["model_free"]["dr3_time_1_9_3_9"] for k in keys),
            M_1f_1_3_min=min(d[k]["one_fraction"]["M_alpha_1_3"] for k in keys),
            M_1f_min_min=min(d[k]["one_fraction"]["M_min"] for k in keys),
            M_nested_C2M_min=min(d[k]["exact_nested_C2M"]["M_exact_nested"] for k in keys),
            M_nested_gamma_min=min(d[k]["exact_nested_C2M"]["M_gamma_min"] for k in keys),
            M_desi_reg_min=min(d[k]["desi_completions"]["regression_C1_diagA"]["M"] for k in keys),
            per_bin_nested_cap_min=min(d[k]["per_bin_worst_case"]["nested_cap"]["M_min"] for k in keys),
            per_bin_scaled_nested_min=min(d[k]["per_bin_worst_case"]["scaled_nested_C2M_gamma_0_1"]["M_min"] for k in keys),
            per_qty_nested_min=min(d[k]["per_qty_nested_worst_case"]["M_min"] for k in keys),
        )

    out = dict(
        meta=dict(runtime_s=round(time.time() - t0, 2), gl_vs_quad_max_err=max_q_err, threshold=THR),
        convergence=conv,
        released_cov_30x30=bg_rel_30,
        released_cov_gl60=bg_rel_gl60,
        tableIV_cov_30x30=bg_tab4_30,
        omega_r_sensitivity=omr_sens,
        composite_self_consistent_rel30=comp_summary(bg_rel_30, ["b_lens", "c_bao", "d_cmb"]),
        composite_all4_rel30=comp_summary(bg_rel_30, ["a_mixed", "b_lens", "c_bao", "d_cmb"]),
        composite_self_consistent_gl60=comp_summary(bg_rel_gl60, ["b_lens", "c_bao", "d_cmb"]),
        composite_self_consistent_tab4=comp_summary(bg_tab4_30, ["b_lens", "c_bao", "d_cmb"]),
    )
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"\nWrote {OUT_JSON} in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()

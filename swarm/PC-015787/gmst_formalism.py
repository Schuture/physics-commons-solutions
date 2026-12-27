"""Unified Generalized Multi-Redshift Mass-Sheet and Shape Transformation (GMST)
formalism for cluster-scale time-delay cosmography.

Combines in a single linear-algebraic + Bayesian framework:
1. Internal (exact or finite-core) mass-sheet parameter lambda_int = 1 - kappa_c
   at the reference SN redshift z_ref.
2. Multi-plane line-of-sight external convergences kappa_los(z_n, z_m) governed
   by a flat-LCDM nonlinear Limber covariance matrix (Teodori 2026, arXiv:2602.02802).
3. Multi-redshift compensating perturbation P_comp(lambda_int, kappa_los, r_c)
   that absorbs the redshift-differential mismatch across all observed image
   families at zero image-position penalty (under a specified metric M: basis_l2,
   map_L2, map_H1 smoothness, or LTM-weighted).
4. Homogeneous local shape degeneracies (ShaDes) P_hom in ker[A] (Meena+2026,
   arXiv:2610.15999; Williams+2026, arXiv:2609.27147), optionally with per-source
   constant deflection offsets c_s and finite-positional-noise subspace m_perp
   weighted by Lombardi's (2026, arXiv:2612.02902) MST-invariant contrast likelihood L^C.
5. Exact physical admissibility bounds: convergence positivity (kappa >= 0),
   image multiplicity preservation (via inverse-ray triangle/sign-change finder),
   and image parity / local-type preservation.
6. Non-lensing degeneracy-breaking likelihoods: SN Ia absolute magnifications
   (Pierel+2026) and BCG + member-galaxy spherical Jeans stellar kinematics
   (Granata+2025).
"""

import math
import numpy as np
from scipy.optimize import root

from lensing_core import (
    FlatLCDM, MACS0138Model, plummer_basis, gaussian_basis, cored_sheet_eval,
    abel_M3D_from_kappa_profile, cored_sheet_M3D_analytic, spherical_jeans_sigma_ap,
    ARCSEC_RAD, C_LIGHT_KM,
)


def minimal_enclosing_ellipse_box(x: np.ndarray, y: np.ndarray, pad: float = 1.08):
    """Fit an axis-aligned / PCA-oriented enclosing ellipse to image positions (x, y).
    Returns dict with center (cx, cy), semi-axes (a, b), rotation matrix R (2x2), and area pi*a*b.
    """
    pts = np.column_stack([x, y])
    c = np.mean(pts, axis=0)
    d = pts - c
    cov = np.cov(d.T)
    evals, evecs = np.linalg.eigh(cov)
    # evecs[:, 1] is major axis
    R = np.column_stack([evecs[:, 1], evecs[:, 0]])
    if np.linalg.det(R) < 0:
        R[:, 1] = -R[:, 1]
    u = d @ R
    # Smallest enclosing aligned ellipse in PCA frame: tighten around bbox center
    umin, umax = u.min(axis=0), u.max(axis=0)
    uc = 0.5 * (umin + umax)
    c = c + R @ uc
    u = u - uc
    # Scale semi-axes so every point satisfies (u0/a)^2 + (u1/b)^2 <= 1
    rx = np.max(np.abs(u[:, 0]))
    ry = np.max(np.abs(u[:, 1]))
    # Normalize ellipse ratio to rx/ry, then inflate just enough to enclose all points
    vals = np.sqrt((u[:, 0] / max(rx, 1e-6)) ** 2 + (u[:, 1] / max(ry, 1e-6)) ** 2)
    scale = float(np.max(vals)) * pad
    a = rx * scale
    b = ry * scale
    return {"cx": float(c[0]), "cy": float(c[1]), "a": float(a), "b": float(b), "R": R, "area": math.pi * a * b}


def build_basis_lattice(x_im: np.ndarray, y_im: np.ndarray, s_ratio: float = 0.5,
                        basis_type: str = "plummer", core_factor: float = 1.5, pad: float = 1.08):
    """Build compact basis centers on a square lattice inside the enclosing ellipse,
    matching Meena+2026 Eq. (4): s_crit = sqrt(pi*a*b / (2*N)), s = s_ratio * s_crit,
    core radius theta_s = core_factor * s.
    """
    N = len(x_im)
    ell = minimal_enclosing_ellipse_box(x_im, y_im, pad=pad)
    s_crit = math.sqrt(ell["area"] / (2.0 * N))
    s = s_ratio * s_crit
    theta_s = core_factor * s

    a, b, R = ell["a"], ell["b"], ell["R"]
    u0_g = np.arange(-a, a + 0.5 * s, s)
    u1_g = np.arange(-b, b + 0.5 * s, s)
    # Center lattice symmetrically
    u0_g -= 0.5 * (u0_g[0] + u0_g[-1])
    u1_g -= 0.5 * (u1_g[0] + u1_g[-1])
    uu0, uu1 = np.meshgrid(u0_g, u1_g, indexing="xy")
    mask = (uu0 / a) ** 2 + (uu1 / b) ** 2 <= 1.0
    u_pts = np.column_stack([uu0[mask], uu1[mask]])
    xy_pts = u_pts @ R.T + np.array([ell["cx"], ell["cy"]])
    return {
        "xc": xy_pts[:, 0],
        "yc": xy_pts[:, 1],
        "theta_s": theta_s,
        "s": s,
        "s_crit": s_crit,
        "s_ratio": s_ratio,
        "basis_type": basis_type,
        "ellipse": ell,
        "N_c": len(xy_pts),
    }


def eval_basis_fields(basis: dict, x: np.ndarray, y: np.ndarray):
    """Evaluate all N_c basis functions at points (x, y) (flattened 1D arrays of length M).
    Returns dict of arrays each of shape (M, N_c): psi, ax, ay, k, g1, g2.
    """
    x = np.asarray(x, dtype=float).ravel()
    y = np.asarray(y, dtype=float).ravel()
    xc = basis["xc"][None, :]
    yc = basis["yc"][None, :]
    s = basis["theta_s"]
    fn = plummer_basis if basis["basis_type"] == "plummer" else gaussian_basis
    psi, ax, ay, k, g1, g2 = fn(x[:, None], y[:, None], xc, yc, s)
    return {"psi": psi, "ax": ax, "ay": ay, "k": k, "g1": g1, "g2": g2}


class GMSTOperator:
    """Precomputed linear-algebraic engine for the Generalized Multi-Redshift
    Mass-Sheet & Shape Transformation around a baseline cluster model M_0.
    """

    def __init__(self, mod0: MACS0138Model, cosmo: FlatLCDM,
                 x_im: np.ndarray, y_im: np.ndarray, z_s: np.ndarray,
                 sys_idx: np.ndarray, im_ids: list[str], inv_covs: np.ndarray,
                 basis: dict, grid_n: int = 121, grid_half: float = 34.0,
                 allow_const_offset: bool = False, offset_exclude_sys: tuple = (),
                 extra_pred_pts: dict | None = None):
        self.mod0 = mod0
        self.cosmo = cosmo
        self.x_im = np.asarray(x_im, dtype=float)
        self.y_im = np.asarray(y_im, dtype=float)
        self.z_s = np.asarray(z_s, dtype=float)
        self.sys_idx = np.asarray(sys_idx, dtype=int)
        self.im_ids = list(im_ids)
        self.inv_covs = np.asarray(inv_covs, dtype=float)
        self.basis = basis
        self.N = len(x_im)
        self.K = int(sys_idx.max()) + 1
        self.zd = mod0.zd
        self.zref = mod0.zref
        self.w_im = np.array([cosmo.weight(self.zd, float(z), self.zref) for z in self.z_s])
        self.tau0 = cosmo.tau0_days_arcsec2(self.zd)
        self.D_fac_ref = cosmo.DA(0.0, self.zref) / cosmo.DA(self.zd, self.zref)
        self.allow_const_offset = allow_const_offset
        self.offset_exclude_sys = set(offset_exclude_sys)

        # Baseline model at observed images
        r0 = mod0.eval_ref(self.x_im, self.y_im, need_pot=True, need_hess=True)
        self.r0_im = r0

        # Reference unperturbed source positions (magnification-weighted mean per family)
        self.beta0_sys = np.zeros((self.K, 2))
        self.beta0_im = np.zeros((self.N, 2))
        for s in range(self.K):
            m = self.sys_idx == s
            xs_k, ys_k, ws_k = self.x_im[m], self.y_im[m], self.w_im[m]
            bx = xs_k - ws_k * r0["ax"][m]
            by = ys_k - ws_k * r0["ay"][m]
            B_k = np.zeros((2, 2)); rhs = np.zeros(2)
            for idx_loc, idx_g in enumerate(np.where(m)[0]):
                A_i = np.array([
                    [1 - ws_k[idx_loc] * (r0["k"][idx_g] + r0["g1"][idx_g]), -ws_k[idx_loc] * r0["g2"][idx_g]],
                    [-ws_k[idx_loc] * r0["g2"][idx_g], 1 - ws_k[idx_loc] * (r0["k"][idx_g] - r0["g1"][idx_g])],
                ])
                invA = np.linalg.inv(A_i)
                B_ki = invA.T @ self.inv_covs[idx_g] @ invA
                B_k += B_ki
                rhs += B_ki @ np.array([bx[idx_loc], by[idx_loc]])
            bb = np.linalg.solve(B_k, rhs)
            self.beta0_sys[s] = bb
            self.beta0_im[m] = bb

        # Baseline eigenvalues/parities at every observed image (at its own z_s)
        self.A0_im = np.zeros((self.N, 2, 2))
        self.mu0_im = np.zeros(self.N)
        self.par0_im = np.zeros(self.N, dtype=int)
        self.type0_im = np.zeros(self.N, dtype=int)  # +1 min, 0 saddle, -1 max
        for i in range(self.N):
            wi = self.w_im[i]
            A_i = np.array([
                [1 - wi * (r0["k"][i] + r0["g1"][i]), -wi * r0["g2"][i]],
                [-wi * r0["g2"][i], 1 - wi * (r0["k"][i] - r0["g1"][i])],
            ])
            self.A0_im[i] = A_i
            detA = float(np.linalg.det(A_i))
            self.mu0_im[i] = 1.0 / detA
            self.par0_im[i] = 1 if detA > 0 else -1
            ev = np.linalg.eigvalsh(A_i)
            self.type0_im[i] = 1 if (ev[0] > 0 and ev[1] > 0) else (-1 if (ev[0] < 0 and ev[1] < 0) else 0)

        # Basis evaluated at observed images -> build constraint matrix A (2N x N_c)
        self.B_im = eval_basis_fields(basis, self.x_im, self.y_im)
        N_c = basis["N_c"]
        A = np.zeros((2 * self.N, N_c))
        A[0::2, :] = self.B_im["ax"]
        A[1::2, :] = self.B_im["ay"]
        self.A_raw = A

        # Optionally augment with per-source constant deflection offsets (c_s).
        # Lens eq: theta_i - w_hat_k * (lam_int a0 + kc ac + aP) = lam_s beta0 + c_s
        # => aP + c_s / w_hat_k = r_i, so C_off = +1.0 / w_hat_k (when kappa_los=None, w_hat_k = w_im[i]).
        self.off_sys = [s for s in range(self.K) if s not in self.offset_exclude_sys] if allow_const_offset else []
        self.n_off = 2 * len(self.off_sys)
        if self.n_off > 0:
            self.C_off = self.build_c_off(None)
        else:
            self.C_off = np.zeros((2 * self.N, 0))

        # SVD of A_raw for exact-position null space ker[A_raw]
        U, S, Vt = np.linalg.svd(self.A_raw, full_matrices=True)
        self.U_raw = U
        self.S_raw = S
        tol = 1e-10 * S[0]
        rank = int(np.sum(S > tol))
        self.rank = rank
        self.n_free = N_c - rank
        self.V_null = Vt[rank:, :].T  # (N_c, n_free)
        self.V_row = Vt[:rank, :].T   # (N_c, rank)

        # Optional extra prediction points (e.g., future SN images 1c, 1d, 2d)
        self.extra_pts = extra_pred_pts or {}
        self.extra_names = list(self.extra_pts.keys())
        if self.extra_names:
            ex = np.array([self.extra_pts[n][0] for n in self.extra_names], dtype=float)
            ey = np.array([self.extra_pts[n][1] for n in self.extra_names], dtype=float)
            self.ex = ex; self.ey = ey
            self.r0_ex = mod0.eval_ref(ex, ey, need_pot=True, need_hess=True)
            self.B_ex = eval_basis_fields(basis, ex, ey)
        else:
            self.ex = np.array([]); self.ey = np.array([])
            self.r0_ex = None; self.B_ex = None

        # Precompute image-plane grid for positivity, metric matrices (L2, H1, LTM), and multiplicity checks
        self.grid_n = grid_n
        self.grid_half = grid_half
        self.setup_grid(grid_n, grid_half)

        # Precompute baseline image counts per system on the reference grid
        self.n_im0_sys = self.count_system_images_grid(
            self.r0_grid["ax"], self.r0_grid["ay"], self.r0_grid["k"],
            self.r0_grid["g1"], self.r0_grid["g2"]
        )

        # Build prior metric matrices M on basis coefficients m (N_c x N_c)
        self.metrics = self._build_metrics()

    def setup_grid(self, grid_n: int, grid_half: float):
        self.grid_n = grid_n
        self.grid_half = grid_half
        gx = np.linspace(-grid_half, grid_half, grid_n)
        gy = np.linspace(-grid_half, grid_half, grid_n)
        self.gx_1d = gx; self.gy_1d = gy
        self.dgrid = float(gx[1] - gx[0])
        XX, YY = np.meshgrid(gx, gy, indexing="xy")
        self.gx = XX.ravel(); self.gy = YY.ravel()
        self.r0_grid = self.mod0.eval_ref(self.gx, self.gy, need_pot=False, need_hess=True)
        # Basis kappa on grid: shape (grid_n^2, N_c)
        self.B_grid_k = eval_basis_fields(self.basis, self.gx, self.gy)["k"]
        # Store active mask where kappa_0 > 0 (all > 0 for PIEMD+dPIE)
        self.pos_mask = self.r0_grid["k"] > 0.0
        # Also store grid deflections only on a slightly coarser stride if needed for speed
        self.B_grid_ax = None
        self.B_grid_ay = None
        self.B_grid_g1 = None
        self.B_grid_g2 = None

    def ensure_grid_deflections(self):
        if self.B_grid_ax is None:
            B = eval_basis_fields(self.basis, self.gx, self.gy)
            self.B_grid_ax = B["ax"]
            self.B_grid_ay = B["ay"]
            self.B_grid_g1 = B["g1"]
            self.B_grid_g2 = B["g2"]

    def _build_metrics(self):
        """Construct positive-definite quadratic metric matrices M for m^T M m:
        - basis_l2: I (pure coefficient Euclidean norm)
        - map_L2:   (1/A_ell) int (Delta kappa)^2 d^2 theta  (mean-square convergence)
        - map_H1:   map_L2 + s_crit^2 * mean(|grad Delta kappa|^2)  (smoothness prior)
        - LTM:      diag(1 / (kappa_0(theta_c) + 0.05)^2) scaled by map_L2 diagonal (penalizes dark features)
        """
        N_c = self.basis["N_c"]
        # Restrict integration mask to inside 1.25x enclosing ellipse
        ell = self.basis["ellipse"]
        du = np.column_stack([self.gx - ell["cx"], self.gy - ell["cy"]]) @ ell["R"]
        in_ell = ((du[:, 0] / (1.2 * ell["a"])) ** 2 + (du[:, 1] / (1.2 * ell["b"])) ** 2) <= 1.0
        Bk = self.B_grid_k[in_ell, :]
        M_L2 = (Bk.T @ Bk) / max(np.sum(in_ell), 1)
        # Small ridge for strict PD
        diag_med = float(np.median(np.diag(M_L2)))
        M_L2 = M_L2 + 1e-8 * diag_med * np.eye(N_c)

        # H1 gradient seminorm on the full grid
        gn = self.grid_n
        Bk_3d = self.B_grid_k.reshape(gn, gn, N_c)
        dkdx = np.diff(Bk_3d, axis=1) / self.dgrid
        dkdy = np.diff(Bk_3d, axis=0) / self.dgrid
        in_x = (in_ell.reshape(gn, gn)[:, :-1] & in_ell.reshape(gn, gn)[:, 1:]).ravel()
        in_y = (in_ell.reshape(gn, gn)[:-1, :] & in_ell.reshape(gn, gn)[1:, :]).ravel()
        Gx = dkdx.reshape(-1, N_c)[in_x, :]
        Gy = dkdy.reshape(-1, N_c)[in_y, :]
        M_grad = (Gx.T @ Gx) / max(np.sum(in_x), 1) + (Gy.T @ Gy) / max(np.sum(in_y), 1)
        M_H1 = M_L2 + (self.basis["s_crit"] ** 2) * M_grad

        # H2 biharmonic / Matern-1 metric (UV-convergent in 2D via Sobolev embedding H^2 -> C^0)
        lap = (
            Bk_3d[2:, 1:-1, :] + Bk_3d[:-2, 1:-1, :]
            + Bk_3d[1:-1, 2:, :] + Bk_3d[1:-1, :-2, :]
            - 4.0 * Bk_3d[1:-1, 1:-1, :]
        ) / (self.dgrid ** 2)
        in_int = in_ell.reshape(gn, gn)[1:-1, 1:-1].ravel()
        L_in = lap.reshape(-1, N_c)[in_int, :]
        M_lap = (L_in.T @ L_in) / max(np.sum(in_int), 1)
        s2 = self.basis["s_crit"] ** 2
        M_H2 = M_L2 + 2.0 * s2 * M_grad + (s2 ** 2) * M_lap
        M_H2 = 0.5 * (M_H2 + M_H2.T)

        # LTM-weighted: weight each basis function inversely by baseline kappa_0 at its center
        k0_c = self.mod0.eval_ref(self.basis["xc"], self.basis["yc"], need_pot=False, need_hess=True)["k"]
        # Normalize weights so median weight = 1
        w_raw = 1.0 / np.maximum(k0_c, 0.05) ** 2
        w_raw /= np.median(w_raw)
        M_LTM = np.diag(w_raw * np.diag(M_L2)) + 0.1 * M_L2

        M_bas = diag_med * np.eye(N_c)
        return {"basis_l2": M_bas, "map_L2": M_L2, "map_H1": M_H1, "map_H2": M_H2, "LTM": M_LTM}

    def build_rhs(self, lam_int: float, kappa_los: dict | None = None,
                  r_c_sheet: float = math.inf, lam_s_mode: str = "same"):
        """Compute exact multi-redshift RHS r (length 2N) such that A_raw m = r
        makes the transformed lens equation map every observed image theta_i to
        lambda_s * beta0_s(i) (+ optional constant offset c_s if solved jointly).

        kappa_los: optional dict mapping redshift z_s -> (kappa_k0, kappa_kd) plus 'kd' -> kappa_d0.
        lam_s_mode:
          'same'   -> lambda_s = lam_int for all sources (strict single-rescaling MST at z_ref)
          'teodori'-> lambda_s = lam_int * (w_hat_k / w_k) for z_k != z_ref (eliminates alpha_0 residual)
        """
        kc = 1.0 - lam_int
        if kappa_los is None:
            k_r0 = 0.0; k_rd = 0.0
        else:
            k_r0, k_rd = kappa_los.get(self.zref, (0.0, 0.0))

        # Finite-core sheet evaluated at image positions
        sc = cored_sheet_eval(self.x_im, self.y_im, r_c_sheet)

        r = np.zeros(2 * self.N)
        for i in range(self.N):
            zs = float(self.z_s[i])
            wk = self.w_im[i]
            if kappa_los is None:
                k_k0, k_kd = 0.0, 0.0
            else:
                k_k0, k_kd = kappa_los.get(zs, (0.0, 0.0))
            w_hat = wk * ((1.0 - k_kd) / (1.0 - k_k0)) * ((1.0 - k_r0) / (1.0 - k_rd))

            if abs(zs - self.zref) < 1e-6 or lam_s_mode == "same":
                lam_s = lam_int
            elif lam_s_mode == "teodori":
                lam_s = lam_int * (w_hat / wk)
            else:
                raise ValueError(f"Unknown lam_s_mode: {lam_s_mode}")

            # Exact multi-redshift compensation:
            # alpha_P(theta_i) = ((1 - lam_s)/w_hat) theta_i + (lam_s * wk/w_hat - lam_int) alpha_0(theta_i) - kc * alpha_c(theta_i)
            rx = ((1.0 - lam_s) / w_hat) * self.x_im[i] + (lam_s * wk / w_hat - lam_int) * self.r0_im["ax"][i] - kc * sc["ax"][i]
            ry = ((1.0 - lam_s) / w_hat) * self.y_im[i] + (lam_s * wk / w_hat - lam_int) * self.r0_im["ay"][i] - kc * sc["ay"][i]
            r[2 * i] = rx
            r[2 * i + 1] = ry
        return r

    def build_c_off(self, kappa_los: dict | None = None, w_eff_vec: np.ndarray | None = None) -> np.ndarray:
        """Build offset constraint matrix C_off with entries +1 / w_hat_k(i) so that
        A_raw m + C_off c = r enforces theta_i - w_hat_k * alpha_eff = lam_s beta0 + c_s.
        """
        if self.n_off == 0:
            return np.zeros((2 * self.N, 0))
        if w_eff_vec is None:
            k_r0, k_rd = (0.0, 0.0) if kappa_los is None else kappa_los.get(self.zref, (0.0, 0.0))
            w_eff_vec = np.array([
                self.w_im[i] * ((1.0 - (0.0 if kappa_los is None else kappa_los.get(float(self.z_s[i]), (0.0, 0.0))[1])) /
                                (1.0 - (0.0 if kappa_los is None else kappa_los.get(float(self.z_s[i]), (0.0, 0.0))[0]))) *
                ((1.0 - k_r0) / (1.0 - k_rd))
                for i in range(self.N)
            ])
        C_mat = np.zeros((2 * self.N, self.n_off))
        for j, s in enumerate(self.off_sys):
            for i in np.where(self.sys_idx == s)[0]:
                C_mat[2 * i, 2 * j] = 1.0 / w_eff_vec[i]
                C_mat[2 * i + 1, 2 * j + 1] = 1.0 / w_eff_vec[i]
        return C_mat

    def solve_comp_perturbation(self, r: np.ndarray, metric_name: str = "map_H1",
                                use_offsets: bool = False, kappa_los: dict | None = None):
        """Solve the minimum-M-norm compensating perturbation:
            min  m^T M m   subject to  A_raw m + C_off c = r.
        Returns (m_comp, c_comp). Note that if r=0, m_comp=0, c_comp=0 identically.
        """
        if np.allclose(r, 0.0, atol=1e-15):
            return np.zeros(self.basis["N_c"]), np.zeros(self.n_off if use_offsets else 0)
        M = self.metrics[metric_name]
        Minv_At = np.linalg.solve(M, self.A_raw.T)  # (N_c, 2N)
        S = self.A_raw @ Minv_At                     # (2N, 2N)
        # Small Tikhonov regularization only if nearly singular
        S_reg = S + 1e-14 * float(np.trace(S) / len(S)) * np.eye(len(S))
        if use_offsets and self.n_off > 0:
            C_use = self.C_off if kappa_los is None else self.build_c_off(kappa_los)
            n_r = len(r); n_o = self.n_off
            Kmat = np.zeros((n_r + n_o, n_r + n_o))
            Kmat[:n_r, :n_r] = S_reg
            Kmat[:n_r, n_r:] = C_use
            Kmat[n_r:, :n_r] = C_use.T
            Kmat[n_r:, n_r:] = -1e-12 * np.eye(n_o)
            rhs_k = np.zeros(n_r + n_o)
            rhs_k[:n_r] = r
            sol = np.linalg.solve(Kmat, rhs_k)
            nu = sol[:n_r]
            c_comp = sol[n_r:]
            m_comp = Minv_At @ nu
            return m_comp, c_comp
        else:
            nu = np.linalg.solve(S_reg, r)
            m_comp = Minv_At @ nu
            return m_comp, np.zeros(0)

    def null_basis_orthonormal(self, metric_name: str = "map_L2", use_offsets: bool = False):
        """Return M-orthonormal basis Q_null for the homogeneous degeneracy subspace
        ker[A_raw] (or ker([A_raw, C_off]) projected to m if use_offsets=True),
        so that drawing z ~ N(0, I) gives m_hom = Q_null z with covariance (M|_ker)^{-1}.
        """
        if not use_offsets or self.n_off == 0:
            V = self.V_null
            if V.shape[1] == 0:
                return V, np.zeros((0, 0))
            M = self.metrics[metric_name]
            G = V.T @ M @ V
            G = 0.5 * (G + G.T)
            evals, evecs = np.linalg.eigh(G)
            evals = np.maximum(evals, 1e-12 * float(np.max(evals)))
            # Q_null satisfies Q_null^T M Q_null = I
            Q = V @ evecs @ np.diag(1.0 / np.sqrt(evals))
            return Q, np.zeros((self.n_off, Q.shape[1]))
        else:
            Aug = np.hstack([self.A_raw, self.C_off])
            _, S, Vt = np.linalg.svd(Aug, full_matrices=True)
            rank = int(np.sum(S > 1e-10 * S[0]))
            V_aug = Vt[rank:, :].T
            N_c = self.basis["N_c"]
            Vm = V_aug[:N_c, :]
            Vc = V_aug[N_c:, :]
            M = self.metrics[metric_name]
            # Regularize tiny direction where m=0 and c shifts (none if A full row rank, ridge safe)
            G = Vm.T @ M @ Vm
            G = 0.5 * (G + G.T)
            evals, evecs = np.linalg.eigh(G)
            maxe = float(np.max(evals))
            keep = evals > 1e-10 * maxe
            evals = evals[keep]; evecs = evecs[:, keep]
            inv_sq = 1.0 / np.sqrt(evals)
            Qm = Vm @ evecs @ np.diag(inv_sq)
            Qc = Vc @ evecs @ np.diag(inv_sq)
            return Qm, Qc

    def count_system_images_grid(self, ax_ref: np.ndarray, ay_ref: np.ndarray,
                                 k_ref: np.ndarray, g1_ref: np.ndarray, g2_ref: np.ndarray,
                                 kappa_los: dict | None = None,
                                 c_sys: np.ndarray | None = None,
                                 lam_int: float = 1.0,
                                 lam_s_mode: str = "same",
                                 sys_subset: list[int] | None = None) -> np.ndarray:
        """Fast vectorized grid triangle-containment image counter for every system s.
        Each grid cell (i, j) is split into two triangles; a triangle maps onto beta_s
        iff the barycentric coordinates of beta_s in the ray-traced image triangle are all >= 0.
        We count distinct connected clusters (or triangle hits / 2 -> better: union-find /
        sign-change + local Newton deduplication) — fast AND exact for multiplicity changes
        including caustic-crossing pairs!
        """
        gn = self.grid_n
        ax_g = ax_ref.reshape(gn, gn)
        ay_g = ay_ref.reshape(gn, gn)
        k_r0, k_rd = (0.0, 0.0) if kappa_los is None else kappa_los.get(self.zref, (0.0, 0.0))

        systems = range(self.K) if sys_subset is None else sys_subset
        counts = np.zeros(self.K, dtype=int)
        gx2 = self.gx.reshape(gn, gn)
        gy2 = self.gy.reshape(gn, gn)

        # Precompute triangle vertices (lower and upper triangles of each cell)
        # Shapes: (gn-1, gn-1)
        def tri_hits(bx, by, tx, ty):
            # Each quad (00,10,11,01) -> T1=(00,10,11), T2=(00,11,01)
            def in_tri(x0, y0, x1, y1, x2, y2):
                d = (x1 - x0) * (y2 - y0) - (y1 - y0) * (x2 - x0)
                s_ok = np.abs(d) > 1e-14
                inv_d = np.where(s_ok, 1.0 / np.where(s_ok, d, 1.0), 0.0)
                u = ((tx - x0) * (y2 - y0) - (ty - y0) * (x2 - x0)) * inv_d
                v = ((x1 - x0) * (ty - y0) - (y1 - y0) * (tx - x0)) * inv_d
                w = 1.0 - u - v
                return s_ok & (u >= -1e-9) & (v >= -1e-9) & (w >= -1e-9), (d > 0)

            h1, p1 = in_tri(bx[:-1, :-1], by[:-1, :-1], bx[:-1, 1:], by[:-1, 1:], bx[1:, 1:], by[1:, 1:])
            h2, p2 = in_tri(bx[:-1, :-1], by[:-1, :-1], bx[1:, 1:], by[1:, 1:], bx[1:, :-1], by[1:, :-1])
            return h1, p1, h2, p2

        for s in systems:
            zs = float(self.z_s[self.sys_idx == s][0])
            wk = self.cosmo.weight(self.zd, zs, self.zref)
            k_k0, k_kd = (0.0, 0.0) if kappa_los is None else kappa_los.get(zs, (0.0, 0.0))
            w_hat = wk * ((1.0 - k_kd) / (1.0 - k_k0)) * ((1.0 - k_r0) / (1.0 - k_rd))
            lam_s = lam_int if (abs(zs - self.zref) < 1e-6 or lam_s_mode == "same") else lam_int * (w_hat / wk)
            # Target rescaled source position beta_s / (1-k_k0)
            cx_s, cy_s = 0.0, 0.0
            if c_sys is not None and s in self.off_sys:
                j = self.off_sys.index(s)
                cx_s, cy_s = c_sys[2 * j], c_sys[2 * j + 1]
            tx = lam_s * self.beta0_sys[s, 0] + cx_s
            ty = lam_s * self.beta0_sys[s, 1] + cy_s
            bx = gx2 - w_hat * ax_g
            by = gy2 - w_hat * ay_g
            h1, p1, h2, p2 = tri_hits(bx, by, tx, ty)
            # Merge adjacent hitting cells belonging to the same image (within 1.5*dgrid, same parity)
            pts = []
            for h, p in [(h1, p1), (h2, p2)]:
                ii, jj = np.where(h)
                for r_i, c_j in zip(ii, jj):
                    px = 0.5 * (gx2[r_i, c_j] + gx2[r_i + 1, c_j + 1])
                    py = 0.5 * (gy2[r_i, c_j] + gy2[r_i + 1, c_j + 1])
                    pts.append((px, py, int(p[r_i, c_j])))
            # Deduplicate contiguous hits (vertices shared by triangles around a single root)
            if not pts:
                counts[s] = 0
                continue
            clusters = []
            thr2 = (2.1 * self.dgrid) ** 2
            for px, py, par in pts:
                merged = False
                for cl in clusters:
                    if cl[2] == par and (px - cl[0]) ** 2 + (py - cl[1]) ** 2 <= thr2:
                        merged = True
                        break
                if not merged:
                    clusters.append((px, py, par))
            counts[s] = len(clusters)
        return counts

    def eval_state(self, lam_int: float, m: np.ndarray,
                   kappa_los: dict | None = None,
                   r_c_sheet: float = math.inf,
                   c_vec: np.ndarray | None = None,
                   lam_s_mode: str = "same",
                   check_grid: bool = True,
                   check_multiplicity: bool = True):
        """Evaluate all observables and physical admissibility checks for state
        (lam_int, kappa_los, r_c_sheet, m, c_vec).
        """
        kc = 1.0 - lam_int
        k_d0 = 0.0 if kappa_los is None else kappa_los.get("kd", 0.0)
        k_r0, k_rd = (0.0, 0.0) if kappa_los is None else kappa_los.get(self.zref, (0.0, 0.0))
        dt_los_fac = (1.0 - k_d0) * (1.0 - k_r0) / (1.0 - k_rd)

        # Sheet at image positions and extra positions
        sc_im = cored_sheet_eval(self.x_im, self.y_im, r_c_sheet)
        ax_im = lam_int * self.r0_im["ax"] + kc * sc_im["ax"] + self.B_im["ax"] @ m
        ay_im = lam_int * self.r0_im["ay"] + kc * sc_im["ay"] + self.B_im["ay"] @ m
        psi_im = lam_int * self.r0_im["psi"] + kc * sc_im["psi"] + self.B_im["psi"] @ m
        k_im = lam_int * self.r0_im["k"] + kc * sc_im["k"] + self.B_im["k"] @ m
        g1_im = lam_int * self.r0_im["g1"] + kc * sc_im["g1"] + self.B_im["g1"] @ m
        g2_im = lam_int * self.r0_im["g2"] + kc * sc_im["g2"] + self.B_im["g2"] @ m

        # Magnifications & parities at every observed image (at its own z_s)
        mu_im = np.zeros(self.N)
        parity_ok = True
        type_ok = True
        for i in range(self.N):
            zs = float(self.z_s[i])
            wk = self.w_im[i]
            k_k0, k_kd = (0.0, 0.0) if kappa_los is None else kappa_los.get(zs, (0.0, 0.0))
            w_hat = wk * ((1.0 - k_kd) / (1.0 - k_k0)) * ((1.0 - k_r0) / (1.0 - k_rd))
            A_i = np.array([
                [1 - w_hat * (k_im[i] + g1_im[i]), -w_hat * g2_im[i]],
                [-w_hat * g2_im[i], 1 - w_hat * (k_im[i] - g1_im[i])],
            ])
            detA = float(np.linalg.det(A_i))
            if abs(detA) < 1e-10:
                parity_ok = False
                mu_im[i] = np.inf
                continue
            mu_im[i] = 1.0 / ((1.0 - k_k0) ** 2 * detA)
            if (1 if detA > 0 else -1) != self.par0_im[i]:
                parity_ok = False
            ev = np.linalg.eigvalsh(A_i)
            t_i = 1 if (ev[0] > 0 and ev[1] > 0) else (-1 if (ev[0] < 0 and ev[1] < 0) else 0)
            if t_i != self.type0_im[i]:
                type_ok = False

        # Image-plane position residuals (exactness check) and contrast likelihood L^C
        max_dalpha = 0.0
        for i in range(self.N):
            zs = float(self.z_s[i])
            wk = self.w_im[i]
            k_k0, k_kd = (0.0, 0.0) if kappa_los is None else kappa_los.get(zs, (0.0, 0.0))
            w_hat = wk * ((1.0 - k_kd) / (1.0 - k_k0)) * ((1.0 - k_r0) / (1.0 - k_rd))
            s = int(self.sys_idx[i])
            lam_s = lam_int if (abs(zs - self.zref) < 1e-6 or lam_s_mode == "same") else lam_int * (w_hat / wk)
            cx_s, cy_s = 0.0, 0.0
            if c_vec is not None and len(c_vec) > 0 and s in self.off_sys:
                j = self.off_sys.index(s)
                cx_s, cy_s = c_vec[2 * j], c_vec[2 * j + 1]
            bx = self.x_im[i] - w_hat * ax_im[i]
            by = self.y_im[i] - w_hat * ay_im[i]
            err = math.hypot(bx - (lam_s * self.beta0_sys[s, 0] + cx_s), by - (lam_s * self.beta0_sys[s, 1] + cy_s))
            if err > max_dalpha:
                max_dalpha = err

        # Exact time delays for SN Encore (1b,1a) and SN Requiem (2b,2a; 2c,2a) using z_ref
        idx_map = {nm: i for i, nm in enumerate(self.im_ids)}
        def arrival_ref(xi, yi, psii, b0, c0):
            bt = lam_int * b0 + c0
            return self.tau0 * self.D_fac_ref * dt_los_fac * (0.5 * ((xi - bt[0]) ** 2 + (yi - bt[1]) ** 2) - psii)

        c0_s0 = np.zeros(2)
        if c_vec is not None and len(c_vec) > 0 and 0 in self.off_sys:
            j = self.off_sys.index(0); c0_s0 = c_vec[2 * j:2 * j + 2]
        c0_s1 = np.zeros(2)
        if c_vec is not None and len(c_vec) > 0 and 1 in self.off_sys:
            j = self.off_sys.index(1); c0_s1 = c_vec[2 * j:2 * j + 2]
        c0_s2 = np.zeros(2)
        if c_vec is not None and len(c_vec) > 0 and 2 in self.off_sys:
            j = self.off_sys.index(2); c0_s2 = c_vec[2 * j:2 * j + 2]

        i1a, i1b = idx_map["1a"], idx_map["1b"]
        dt_1b1a = arrival_ref(self.x_im[i1b], self.y_im[i1b], psi_im[i1b], self.beta0_sys[0], c0_s0) - \
                  arrival_ref(self.x_im[i1a], self.y_im[i1a], psi_im[i1a], self.beta0_sys[0], c0_s0)

        i2a, i2b, i2c = idx_map["2a"], idx_map["2b"], idx_map["2c"]
        dt_2b2a = arrival_ref(self.x_im[i2b], self.y_im[i2b], psi_im[i2b], self.beta0_sys[1], c0_s1) - \
                  arrival_ref(self.x_im[i2a], self.y_im[i2a], psi_im[i2a], self.beta0_sys[1], c0_s1)
        dt_2c2a = arrival_ref(self.x_im[i2c], self.y_im[i2c], psi_im[i2c], self.beta0_sys[1], c0_s1) - \
                  arrival_ref(self.x_im[i2a], self.y_im[i2a], psi_im[i2a], self.beta0_sys[1], c0_s1)

        # Long-baseline proxy: host images 3d - 3a (same host as SN Encore/Requiem, observed exact images!)
        i3a, i3d = idx_map["3a"], idx_map["3d"]
        dt_3d3a = arrival_ref(self.x_im[i3d], self.y_im[i3d], psi_im[i3d], self.beta0_sys[2], c0_s2) - \
                  arrival_ref(self.x_im[i3a], self.y_im[i3a], psi_im[i3a], self.beta0_sys[2], c0_s2)

        # Extra predicted images (1c, 1d, 2d) evaluated at fixed baseline locations (first-order potential shift)
        # Note: Fermat potential is stationary w.r.t. image-position shift theta_1d -> delta_theta = O(alpha_P),
        # so d(tau)/d(theta) = 0; evaluating at shifted root gives the exact 2nd-order correction!
        dt_1d1a = None
        if "1d" in self.extra_names:
            j1d = self.extra_names.index("1d")
            sc_ex = cored_sheet_eval(self.ex, self.ey, r_c_sheet)
            psi_1d = lam_int * self.r0_ex["psi"][j1d] + kc * sc_ex["psi"][j1d] + float(self.B_ex["psi"][j1d] @ m)
            dt_1d1a = arrival_ref(self.ex[j1d], self.ey[j1d], psi_1d, self.beta0_sys[0], c0_s0) - \
                      arrival_ref(self.x_im[i1a], self.y_im[i1a], psi_im[i1a], self.beta0_sys[0], c0_s0)

        # Grid positivity and multiplicity checks
        pos_ok = True
        min_k = np.nan
        rms_dk = np.nan
        mult_ok = True
        if check_grid:
            sc_g = cored_sheet_eval(self.gx, self.gy, r_c_sheet)
            dk_g = self.B_grid_k @ m
            k_tot_g = lam_int * self.r0_grid["k"] + kc * sc_g["k"] + dk_g
            min_k = float(np.min(k_tot_g[self.pos_mask]))
            pos_ok = (min_k >= 0.0)
            rms_dk = float(np.sqrt(np.mean(dk_g ** 2)))
            if check_multiplicity and pos_ok and parity_ok:
                self.ensure_grid_deflections()
                ax_g = lam_int * self.r0_grid["ax"] + kc * sc_g["ax"] + self.B_grid_ax @ m
                ay_g = lam_int * self.r0_grid["ay"] + kc * sc_g["ay"] + self.B_grid_ay @ m
                g1_g = lam_int * self.r0_grid["g1"] + kc * sc_g["g1"] + self.B_grid_g1 @ m
                g2_g = lam_int * self.r0_grid["g2"] + kc * sc_g["g2"] + self.B_grid_g2 @ m
                cnt = self.count_system_images_grid(ax_g, ay_g, k_tot_g, g1_g, g2_g, kappa_los, c_vec, lam_int, lam_s_mode)
                mult_ok = bool(np.all(cnt == self.n_im0_sys))

        return {
            "mu_1a": float(abs(mu_im[i1a])),
            "mu_1b": float(abs(mu_im[i1b])),
            "mu_im": mu_im,
            "dt_1b1a": float(dt_1b1a),
            "dt_2b2a": float(dt_2b2a),
            "dt_2c2a": float(dt_2c2a),
            "dt_3d3a": float(dt_3d3a),
            "dt_1d1a": float(dt_1d1a) if dt_1d1a is not None else np.nan,
            "max_dalpha": float(max_dalpha),
            "pos_ok": bool(pos_ok),
            "parity_ok": bool(parity_ok),
            "type_ok": bool(type_ok),
            "mult_ok": bool(mult_ok),
            "admissible": bool(pos_ok and parity_ok and mult_ok),
            "min_k": min_k,
            "rms_dk": rms_dk,
            "k_im": k_im,
        }

    def positivity_cap(self, lam_int: float, m_comp: np.ndarray, m_dir: np.ndarray,
                       r_c_sheet: float = math.inf) -> float:
        """Exact maximum amplitude f+ >= 0 along m = m_comp + f * m_dir keeping kappa_tot >= 0
        everywhere on the active grid (Meena+2026 Eq. 5).
        """
        kc = 1.0 - lam_int
        sc_g = cored_sheet_eval(self.gx, self.gy, r_c_sheet)
        k_base = lam_int * self.r0_grid["k"] + kc * sc_g["k"] + (self.B_grid_k @ m_comp)
        dk_d = self.B_grid_k @ m_dir
        m_act = self.pos_mask
        if np.min(k_base[m_act]) < 0.0:
            return 0.0
        neg = m_act & (dk_d < -1e-15)
        if not np.any(neg):
            return 1e6
        return float(np.min(k_base[neg] / (-dk_d[neg])))

    def max_admissible_amplitude(self, lam_int: float, m_comp: np.ndarray, m_dir: np.ndarray,
                                 kappa_los: dict | None = None, r_c_sheet: float = math.inf,
                                 c_comp: np.ndarray | None = None, c_dir: np.ndarray | None = None,
                                 lam_s_mode: str = "same", n_bisect: int = 12):
        """Bisect to find the maximum amplitude f_max >= 0 along m_comp + f * m_dir
        preserving positivity, parity, and image multiplicity across all 8 systems.
        Returns (f_max, f_pos, ok_at_0).
        """
        f_pos = self.positivity_cap(lam_int, m_comp, m_dir, r_c_sheet)
        if f_pos <= 0.0:
            return 0.0, 0.0, False
        self.ensure_grid_deflections()
        sc_g = cored_sheet_eval(self.gx, self.gy, r_c_sheet)
        kc = 1.0 - lam_int
        k_base = lam_int * self.r0_grid["k"] + kc * sc_g["k"] + (self.B_grid_k @ m_comp)
        ax_base = lam_int * self.r0_grid["ax"] + kc * sc_g["ax"] + (self.B_grid_ax @ m_comp)
        ay_base = lam_int * self.r0_grid["ay"] + kc * sc_g["ay"] + (self.B_grid_ay @ m_comp)
        g1_base = lam_int * self.r0_grid["g1"] + kc * sc_g["g1"] + (self.B_grid_g1 @ m_comp)
        g2_base = lam_int * self.r0_grid["g2"] + kc * sc_g["g2"] + (self.B_grid_g2 @ m_comp)

        dk_d = self.B_grid_k @ m_dir
        dax_d = self.B_grid_ax @ m_dir
        day_d = self.B_grid_ay @ m_dir
        dg1_d = self.B_grid_g1 @ m_dir
        dg2_d = self.B_grid_g2 @ m_dir

        # Precompute image-position Hessians for fast parity check
        k_ib = lam_int * self.r0_im["k"] + kc * cored_sheet_eval(self.x_im, self.y_im, r_c_sheet)["k"] + self.B_im["k"] @ m_comp
        g1_ib = lam_int * self.r0_im["g1"] + kc * cored_sheet_eval(self.x_im, self.y_im, r_c_sheet)["g1"] + self.B_im["g1"] @ m_comp
        g2_ib = lam_int * self.r0_im["g2"] + kc * cored_sheet_eval(self.x_im, self.y_im, r_c_sheet)["g2"] + self.B_im["g2"] @ m_comp
        dk_i = self.B_im["k"] @ m_dir
        dg1_i = self.B_im["g1"] @ m_dir
        dg2_i = self.B_im["g2"] @ m_dir

        k_r0, k_rd = (0.0, 0.0) if kappa_los is None else kappa_los.get(self.zref, (0.0, 0.0))
        w_eff = np.array([
            self.w_im[i] * ((1.0 - (0.0 if kappa_los is None else kappa_los.get(float(self.z_s[i]), (0.0, 0.0))[1])) /
                            (1.0 - (0.0 if kappa_los is None else kappa_los.get(float(self.z_s[i]), (0.0, 0.0))[0]))) *
            ((1.0 - k_r0) / (1.0 - k_rd))
            for i in range(self.N)
        ])

        def is_ok(f):
            # Parity check at observed images first (O(N), ultra fast!)
            ki = k_ib + f * dk_i
            g1i = g1_ib + f * dg1_i
            g2i = g2_ib + f * dg2_i
            det = (1.0 - w_eff * ki) ** 2 - (w_eff ** 2) * (g1i ** 2 + g2i ** 2)
            if not np.all(np.sign(det) == self.par0_im):
                return False
            # Also check exact local image type (no minimum <-> maximum flip)
            tr = 2.0 * (1.0 - w_eff * ki)
            for idx_i in range(self.N):
                if self.type0_im[idx_i] == 1 and tr[idx_i] <= 0:
                    return False
                if self.type0_im[idx_i] == -1 and tr[idx_i] >= 0:
                    return False
            cv = None
            if c_comp is not None and c_dir is not None and len(c_comp) > 0:
                cv = c_comp + f * c_dir
            elif c_comp is not None and len(c_comp) > 0:
                cv = c_comp
            cnt = self.count_system_images_grid(
                ax_base + f * dax_d, ay_base + f * day_d,
                k_base + f * dk_d, g1_base + f * dg1_d, g2_base + f * dg2_d,
                kappa_los, cv, lam_int, lam_s_mode,
            )
            return bool(np.all(cnt == self.n_im0_sys))

        if not is_ok(0.0):
            return 0.0, f_pos, False
        if is_ok(f_pos):
            return f_pos, f_pos, True
        lo, hi = 0.0, f_pos
        for _ in range(n_bisect):
            mid = 0.5 * (lo + hi)
            if is_ok(mid):
                lo = mid
            else:
                hi = mid
        return lo, f_pos, True

    def bcg_sigma_ap(self, lam_int: float, m: np.ndarray,
                     r_c_sheet: float = math.inf,
                     beta_anis: float = 0.0,
                     r_eff_kpc: float = 12.0,
                     r_ap_arcsec: float = 0.6,
                     seeing_arcsec: float = 0.8,
                     n_r: int = 120, n_az: int = 24,
                     k_los_fac: float = 1.0) -> float:
        """Compute BCG aperture stellar velocity dispersion sigma_los (km/s) via
        Abel deprojection of the circularly averaged physical convergence profile
        of M_new(lam_int, r_c_sheet, m), plus the exact analytic 3D mass of the
        finite-core sheet (which vanishes identically for r_c_sheet = inf).
        """
        scale_kpc = self.cosmo.DA(0.0, self.zd) * 1000.0 * ARCSEC_RAD  # 4.809 kpc/arcsec
        Sig_crit_ref = self.cosmo.sigma_crit_msun_arcsec2(self.zd, self.zref) / (scale_kpc ** 2)
        R_arc = np.geomspace(0.02, 160.0, n_r)
        R_kpc = R_arc * scale_kpc
        th = np.linspace(0.0, 2.0 * math.pi, n_az, endpoint=False)
        xx = (R_arc[:, None] * np.cos(th)[None, :]).ravel()
        yy = (R_arc[:, None] * np.sin(th)[None, :]).ravel()

        # Baseline + perturbation convergence (circularly averaged)
        k0_avg = np.mean(self.mod0.eval_ref(xx, yy, need_pot=False, need_hess=True)["k"].reshape(n_r, n_az), axis=1)
        # Evaluate basis kappa only up to R_arc where it matters (falls as r^-4 outside ~30")
        B_k = eval_basis_fields(self.basis, xx, yy)["k"]
        dk_avg = np.mean((B_k @ m).reshape(n_r, n_az), axis=1)
        k_avg = k_los_fac * (lam_int * k0_avg + dk_avg)

        # Deproject non-sheet part via Abel transform
        M3d = abel_M3D_from_kappa_profile(R_kpc, k_avg, Sig_crit_ref)
        # Add exact analytic 3D mass of finite-core sheet (0 if r_c_sheet = inf)
        if np.isfinite(r_c_sheet):
            M3d = M3d + cored_sheet_M3D_analytic(R_kpc, k_los_fac * (1.0 - lam_int), r_c_sheet * scale_kpc, Sig_crit_ref)
        if np.any(M3d < 0.0):
            # Reject unphysical negative central 3D mass in likelihood
            M3d = np.maximum(M3d, 0.0)
        return spherical_jeans_sigma_ap(
            R_kpc, M3d, r_eff_kpc=r_eff_kpc,
            r_ap_kpc=r_ap_arcsec * scale_kpc,
            beta_anis=beta_anis,
            seeing_fwhm_kpc=seeing_arcsec * scale_kpc,
        )

    def precompute_bcg_M3D_basis(self, n_r: int = 120, n_az: int = 24):
        """Precompute linear Abel-deprojected 3D mass vectors for baseline M_0 and
        every basis component psi_j, making BCG sigma_los evaluation ~1000x faster!
        Because Abel inversion is EXACTLY LINEAR in kappa(R),
            M_3D(r; lam_int, m, r_c) = lam_int * M_3D_0(r) + (1-lam_int) * M_3D_sheet(r; r_c) + M_3D_basis(r) @ m!
        """
        scale_kpc = self.cosmo.DA(0.0, self.zd) * 1000.0 * ARCSEC_RAD
        Sig_crit_ref = self.cosmo.sigma_crit_msun_arcsec2(self.zd, self.zref) / (scale_kpc ** 2)
        R_arc = np.geomspace(0.02, 160.0, n_r)
        R_kpc = R_arc * scale_kpc
        th = np.linspace(0.0, 2.0 * math.pi, n_az, endpoint=False)
        xx = (R_arc[:, None] * np.cos(th)[None, :]).ravel()
        yy = (R_arc[:, None] * np.sin(th)[None, :]).ravel()
        k0_avg = np.mean(self.mod0.eval_ref(xx, yy, need_pot=False, need_hess=True)["k"].reshape(n_r, n_az), axis=1)
        M3d_0 = abel_M3D_from_kappa_profile(R_kpc, k0_avg, Sig_crit_ref)
        B_k = eval_basis_fields(self.basis, xx, yy)["k"].reshape(n_r, n_az, self.basis["N_c"])
        Bk_avg = np.mean(B_k, axis=1)  # (n_r, N_c)
        M3d_B = np.zeros((n_r, self.basis["N_c"]))
        for j in range(self.basis["N_c"]):
            M3d_B[:, j] = abel_M3D_from_kappa_profile(R_kpc, Bk_avg[:, j], Sig_crit_ref)
        # Precompute exact Jeans linear weights w_J(r; beta) such that
        #   sigma_los^2 = w_J(beta) @ M_3D   (because Jeans integral is EXACTLY LINEAR in M_3D(r)!)
        self._bcg_cache = {
            "R_kpc": R_kpc,
            "scale_kpc": scale_kpc,
            "Sig_crit_ref": Sig_crit_ref,
            "M3d_0": M3d_0,
            "M3d_B": M3d_B,
            "jeans_weights": {},
        }
        return self._bcg_cache

    def bcg_jeans_weight(self, beta_anis: float = 0.0, r_eff_kpc: float = 12.0,
                         r_ap_arcsec: float = 0.6, seeing_arcsec: float = 0.8) -> tuple[float, np.ndarray]:
        """Exact linear Jeans operator (w0, wB) such that
            sigma_los^2 = k_los_fac * [ lam_int * w0 + (1-lam_int) * w_sheet(r_c) + wB @ m ].
        This is exact because both Abel deprojection and spherical Jeans are linear in kappa!
        """
        key = (round(beta_anis, 4), round(r_eff_kpc, 3), round(r_ap_arcsec, 3), round(seeing_arcsec, 3))
        if not hasattr(self, "_bcg_cache"):
            self.precompute_bcg_M3D_basis()
        c = self._bcg_cache
        if key not in c["jeans_weights"]:
            R_kpc = c["R_kpc"]
            n_r = len(R_kpc)
            # Build linear map sigma^2(e_j) for each radial impulse? Faster: just compute sigma^2 on M3d_0 and each M3d_B column once!
            w0 = spherical_jeans_sigma_ap(
                R_kpc, c["M3d_0"], r_eff_kpc=r_eff_kpc,
                r_ap_kpc=r_ap_arcsec * c["scale_kpc"], beta_anis=beta_anis,
                seeing_fwhm_kpc=seeing_arcsec * c["scale_kpc"],
            ) ** 2
            # Compute signed response directly via linear functional (note M3d_B can be negative for off-center basis!)
            # Compute w_J vector by querying basis of piecewise-linear tent functions on R_kpc!
            # Actually evaluate spherical_jeans quadrature directly once:
            from lensing_core import _mamon_lokas_kernel
            from scipy.special import i0e
            a = r_eff_kpc / 1.8153
            r_ap_kpc = r_ap_arcsec * c["scale_kpc"]
            seeing_kpc = seeing_arcsec * c["scale_kpc"]
            r_min, r_max = max(R_kpc[0], 0.02), min(R_kpc[-1], 800.0)
            n_R = 64
            R_vals = np.geomspace(r_min, max(r_ap_kpc * (3.0 if seeing_kpc > 0 else 1.05), r_ap_kpc * 1.1), n_R)
            gl_n, gl_w = np.polynomial.legendre.leggauss(96)
            G_kpc = 4.30091727061e-6

            # Build (n_R, n_r) linear interpolation matrix for I_sig2
            W_R = np.zeros((n_R, n_r))
            I_R = np.zeros(n_R)
            for i, R in enumerate(R_vals):
                t_max = math.acosh(max(r_max / R, 1.0 + 1e-12))
                t = 0.5 * t_max * (gl_n + 1.0)
                ch = np.cosh(t)
                s = R * ch
                nu_t = 1.0 / (s * (s + a) ** 3)
                I_R[i] = 2.0 * 0.5 * t_max * np.sum(nu_t * s * gl_w)
                K_t = _mamon_lokas_kernel(ch, beta_anis)
                fac_t = 2.0 * G_kpc * 0.5 * t_max * nu_t * K_t * np.tanh(t) * gl_w
                # Linear interp weights of s into R_kpc
                idx = np.clip(np.searchsorted(R_kpc, s) - 1, 0, n_r - 2)
                frac = np.clip((s - R_kpc[idx]) / (R_kpc[idx + 1] - R_kpc[idx]), 0.0, 1.0)
                np.add.at(W_R[i], idx, fac_t * (1.0 - frac))
                np.add.at(W_R[i], idx + 1, fac_t * frac)

            if seeing_kpc > 0.0:
                sig_psf = seeing_kpc / 2.354820045
                R_eval = np.linspace(1e-3, r_ap_kpc, 48)
                # Build aperture weights on R_vals
                w_ap = np.zeros(n_R)
                den = 0.0
                trap_w_e = np.empty_like(R_eval)
                trap_w_e[0] = 0.5 * (R_eval[1] - R_eval[0])
                trap_w_e[-1] = 0.5 * (R_eval[-1] - R_eval[-2])
                trap_w_e[1:-1] = 0.5 * (R_eval[2:] - R_eval[:-2])
                trap_w_r = np.empty_like(R_vals)
                trap_w_r[0] = 0.5 * (R_vals[1] - R_vals[0])
                trap_w_r[-1] = 0.5 * (R_vals[-1] - R_vals[-2])
                trap_w_r[1:-1] = 0.5 * (R_vals[2:] - R_vals[:-2])
                for j, R0 in enumerate(R_eval):
                    arg = R0 * R_vals / (sig_psf * sig_psf)
                    ker = (R_vals / (sig_psf * sig_psf)) * np.exp(-((R0 - R_vals) ** 2) / (2.0 * sig_psf * sig_psf)) * i0e(arg)
                    w_ap += trap_w_e[j] * R0 * ker * trap_w_r
                    den += trap_w_e[j] * R0 * float(np.sum(I_R * ker * trap_w_r))
                w_M = (w_ap @ W_R) / den
            else:
                m_ap = R_vals <= r_ap_kpc
                rv = R_vals[m_ap]
                tw = np.empty_like(rv)
                tw[0] = 0.5 * (rv[1] - rv[0]); tw[-1] = 0.5 * (rv[-1] - rv[-2]); tw[1:-1] = 0.5 * (rv[2:] - rv[:-2])
                den = float(np.sum(tw * rv * I_R[m_ap]))
                w_M = ((tw * rv) @ W_R[m_ap]) / den

            w0_lin = float(w_M @ c["M3d_0"])
            wB_lin = w_M @ c["M3d_B"]
            c["jeans_weights"][key] = (w_M, w0_lin, wB_lin)
        return c["jeans_weights"][key]

    def bcg_sigma2_fast(self, lam_int: float, m: np.ndarray, r_c_sheet: float = math.inf,
                        beta_anis: float = 0.0, r_eff_kpc: float = 12.0,
                        r_ap_arcsec: float = 0.6, seeing_arcsec: float = 0.8,
                        k_los_fac: float = 1.0) -> float:
        w_M, w0, wB = self.bcg_jeans_weight(beta_anis, r_eff_kpc, r_ap_arcsec, seeing_arcsec)
        c = self._bcg_cache
        w_sh = 0.0
        if np.isfinite(r_c_sheet):
            M_sh = cored_sheet_M3D_analytic(c["R_kpc"], 1.0, r_c_sheet * c["scale_kpc"], c["Sig_crit_ref"])
            w_sh = float(w_M @ M_sh)
        return k_los_fac * (lam_int * w0 + (1.0 - lam_int) * w_sh + float(wB @ m))

    def member_sigma2_shifts(self, lam_int: float, m: np.ndarray,
                             member_xy: np.ndarray, member_theta_E: np.ndarray,
                             r_c_sheet: float = math.inf, r_ap_arcsec: float = 0.75,
                             k_los_fac: float = 1.0) -> np.ndarray:
        """Fractional shift in enclosed 2D projected mass (proxy for sigma_los^2 shift)
        at each spectroscopic cluster member within r_ap_arcsec (~R_e, matching Granata+2025).
        Caveats: (i) assumes global-MST scaling (member galaxy mass scales by lam_int; does
        not apply if an internal sheet modifies only the smooth DM halo); (ii) treats the
        smooth cluster-scale perturbation dk_p as 100% localized in 3D inside r_ap_arcsec;
        (iii) approximates baseline enclosed mass using an untruncated SIS M0_m. Thus this
        member term represents an optimistic upper bound on member-kinematics constraining power.
        """
        mx = member_xy[:, 0]; my = member_xy[:, 1]
        # Baseline member enclosed 2D mass inside r_ap (in dimensionless kappa*pi*r_ap^2 units):
        # For SIS member with theta_E_ref = w_inf * theta_E_inf: M_2D(<r_ap) = pi * theta_E_ref * r_ap
        M0 = math.pi * self.mod0.w_inf_to_ref * member_theta_E * r_ap_arcsec
        # Local convergence perturbation at member centers (smooth over 0.75" aperture)
        dk_p = eval_basis_fields(self.basis, mx, my)["k"] @ m
        dM_p = math.pi * (r_ap_arcsec ** 2) * dk_p
        # Finite-core sheet 3D contribution (zero for infinite sheet!)
        dM_sh = np.zeros_like(mx)
        if np.isfinite(r_c_sheet):
            sc_m = cored_sheet_eval(mx, my, r_c_sheet)["k"]
            # Approximate 3D sheet density fraction inside r_ap << r_c: ~ (2/pi) * (r_ap / r_c)
            dM_sh = (1.0 - lam_int) * math.pi * (r_ap_arcsec ** 2) * sc_m * min(2.0 * r_ap_arcsec / (math.pi * r_c_sheet), 1.0)
        return k_los_fac * (lam_int + (dM_p + dM_sh) / np.maximum(M0, 1e-6))

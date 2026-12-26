"""Schur-complement nuisance-marginalized gravitational-imaging selection function.

Computes the exact penalized-chi^2 non-centrality parameter Lambda(Delta d_p),
Bayesian log-evidence difference Delta ln Z, and detection probability P_det
marginalized jointly over:
  - macro-model parameters (SIE + external shear + optional m=3,4 multipoles),
  - regularized bilinear pixelized background source (curvature/gradient prior lambda_s R_s).

Also provides full nonlinear joint macro+source+perturber variable-projection
refitting (via scipy.optimize.least_squares) to validate the Schur-complement
selection function directly on noisy mock observations.
"""

from __future__ import annotations

import numpy as np
from scipy import optimize, special

from lens_physics import (
    FlatLambdaCDM,
    ImageGrid,
    UnifiedSIDMProfile,
    build_bilinear_source_matrix,
    build_regularization_matrix,
    evaluate_structured_source,
    macro_deflection,
)


MACRO_KEYS_BASE = ("theta_E", "q", "phi", "xc", "yc", "g1", "g2")
MACRO_KEYS_MULT = ("theta_E", "q", "phi", "xc", "yc", "g1", "g2", "a3", "b3", "a4", "b4")


class LinearizedLensModel:
    """Precomputed nuisance-projected operator S_eff for a given lens & obs config."""

    def __init__(
        self,
        grid: ImageGrid,
        macro_params: dict,
        source_cfg: dict,
        cosmo: FlatLambdaCDM,
        z_l: float,
        z_s: float,
        snr_med: float = 15.0,
        n_src: int = 28,
        src_half_fov: float = 0.40,
        reg_mode: str = "curvature",
        lambda_s: float | None = None,
        macro_mode: str = "sie_shear",
        mask_frac: float = 0.08,
        sigma_n_override: float | None = None,
        multipole_prior_sigma: float | None = None,
    ):
        self.grid = grid
        self.macro_params = dict(macro_params)
        self.source_cfg = source_cfg
        self.cosmo = cosmo
        self.z_l = float(z_l)
        self.z_s = float(z_s)
        self.snr_med = float(snr_med)
        self.n_src = int(n_src)
        self.src_half_fov = float(src_half_fov)
        self.reg_mode = reg_mode
        self.macro_mode = macro_mode
        self.multipole_prior_sigma = multipole_prior_sigma

        self.kpc_per_arcsec = cosmo.arcsec_to_kpc(z_l)
        self.sigma_crit_kpc2 = cosmo.sigma_crit_msun_kpc2(z_l, z_s)

        # Render noiseless base image
        self.axm_sub, self.aym_sub = macro_deflection(grid.xs, grid.ys, macro_params)
        self.bx_sub = grid.xs - self.axm_sub
        self.by_sub = grid.ys - self.aym_sub
        src_sub = evaluate_structured_source(self.bx_sub, self.by_sub, source_cfg)
        self.img_base = grid.render_from_sub(src_sub)

        # Mask covering lensed arc pixels above mask_frac * peak
        peak = float(np.max(self.img_base))
        self.peak = peak
        self.mask = self.img_base >= (mask_frac * peak)
        self.n_d = int(self.mask.sum())
        self.d_true = self.img_base[self.mask]

        # Define noise from median SNR on bright arc pixels (> 0.15 * peak)
        if sigma_n_override is not None:
            self.sigma_n = float(sigma_n_override)
        else:
            bright = self.img_base[self.img_base >= 0.15 * peak]
            self.sigma_n = float(np.median(bright) / snr_med)
        self.inv_var = 1.0 / (self.sigma_n * self.sigma_n)

        # Build PSF matrix & bilinear source operator on mask
        self.psf_mat = grid.build_psf_matrix_on_mask(self.mask)
        L_full = build_bilinear_source_matrix(
            self.bx_sub, self.by_sub, grid, self.mask, self.psf_mat,
            src_half_fov=src_half_fov, n_src=n_src,
        )
        R_full = build_regularization_matrix(n_src, mode=reg_mode).toarray()
        # Keep active source pixels plus a 2-pixel halo (safe under nonlinear macro shifts, big speedup!)
        act2d = (np.max(L_full, axis=0) > 1e-8).reshape(n_src, n_src)
        from scipy.ndimage import binary_dilation
        act2d = binary_dilation(act2d, iterations=2)
        self.src_active = act2d.ravel()
        self.L_s = L_full[:, self.src_active]
        self.R_s = R_full[np.ix_(self.src_active, self.src_active)]
        self.n_spix = int(self.src_active.sum())
        self.n_spix_full = n_src * n_src

        # Precompute true source vector on pixel grid (for diagnostics & bias checks)
        cg = np.linspace(-src_half_fov, src_half_fov, n_src)
        sxg, syg = np.meshgrid(cg, cg)
        self.s_grid_true = evaluate_structured_source(sxg, syg, source_cfg).ravel()[self.src_active]

        # Select nuisance macro keys
        if macro_mode == "none":
            self.macro_keys = ()
        elif macro_mode == "sie_shear":
            self.macro_keys = MACRO_KEYS_BASE
        elif macro_mode == "sie_shear_mult":
            self.macro_keys = MACRO_KEYS_MULT
        else:
            raise ValueError(f"Unknown macro_mode: {macro_mode}")

        # Build macro Jacobian J_m (finite differences of base image w.r.t. macro params)
        self.J_m = self._build_macro_jacobian()
        self.n_m = self.J_m.shape[1]

        # Optimize lambda_s by maximizing Bayesian evidence on noiseless/expected data if None
        self.A_ss_base = self.inv_var * (self.L_s.T @ self.L_s)
        self.logdet_R = float(np.linalg.slogdet(self.R_s)[1])
        if lambda_s is None:
            self.lambda_s = self.optimize_lambda_evidence(self.d_true)
        else:
            self.lambda_s = float(lambda_s)

        self._build_projection_operator()

    def _build_macro_jacobian(self) -> np.ndarray:
        if len(self.macro_keys) == 0:
            return np.zeros((self.n_d, 0), dtype=float)
        cols = []
        eps_map = {
            "theta_E": 1e-4, "q": 1e-4, "phi": 1e-4,
            "xc": 1e-4, "yc": 1e-4, "g1": 1e-4, "g2": 1e-4,
            "a3": 1e-4, "b3": 1e-4, "a4": 1e-4, "b4": 1e-4,
        }
        for key in self.macro_keys:
            eps = eps_map[key]
            p_p = dict(self.macro_params); p_p[key] += eps
            p_m = dict(self.macro_params); p_m[key] -= eps
            axp, ayp = macro_deflection(self.grid.xs, self.grid.ys, p_p)
            axm, aym = macro_deflection(self.grid.xs, self.grid.ys, p_m)
            sp = evaluate_structured_source(self.grid.xs - axp, self.grid.ys - ayp, self.source_cfg)
            sm = evaluate_structured_source(self.grid.xs - axm, self.grid.ys - aym, self.source_cfg)
            dp = self.grid.render_from_sub(sp)[self.mask]
            dm = self.grid.render_from_sub(sm)[self.mask]
            cols.append((dp - dm) / (2.0 * eps))
        return np.column_stack(cols)

    def _source_log_evidence(self, d: np.ndarray, lam: float) -> float:
        """Exact Gaussian log-evidence ln P(d | lam, macro_fixed) (up to constant)."""
        H = self.A_ss_base + lam * self.R_s
        L = np.linalg.cholesky(H)
        rhs = self.inv_var * (self.L_s.T @ d)
        s_hat = np.linalg.solve(L.T, np.linalg.solve(L, rhs))
        res = d - self.L_s @ s_hat
        Q = self.inv_var * float(res @ res) + lam * float(s_hat @ (self.R_s @ s_hat))
        logdet_H = 2.0 * float(np.sum(np.log(np.diag(L))))
        # Include E[eps^T eps] / sigma_n^2 = n_d? Expected log Z over noise adds const - tr(H^-1 A_ss)!
        # Using E[d] = d_true + eps => E[Q(d)] = Q(d_true) + n_d - tr(H^-1 A_ss),
        # so exact E[ln Z] cancels tr(H^-1 A_ss) against noise variance? Compute exact expected evidence:
        # E_eps[Q(d_true+eps)] = Q(d_true) + tr(S_eff * sigma_n^2 I)
        K_tr = float(np.sum(np.linalg.solve(L, self.L_s.T) ** 2)) * self.inv_var
        expected_Q = Q + (self.n_d - K_tr)
        return -0.5 * expected_Q - 0.5 * logdet_H + 0.5 * self.n_spix * np.log(lam) + 0.5 * self.logdet_R

    def optimize_lambda_evidence(self, d: np.ndarray, log10_bounds: tuple[float, float] = (-2.0, 5.0)) -> float:
        res = optimize.minimize_scalar(
            lambda logl: -self._source_log_evidence(d, 10.0 ** logl),
            bounds=log10_bounds,
            method="bounded",
            options={"xatol": 1e-2},
        )
        return float(10.0 ** res.x)

    def _build_projection_operator(self) -> None:
        """Build Cholesky factor of nuisance normal matrix H_N = J_N^T W J_N + P_N.

        If macro_mode == 'none' and lambda_s == inf, S_eff = W directly.
        """
        if self.macro_mode == "none" and not np.isfinite(self.lambda_s):
            self.fixed_all = True
            self.S_eff = None
            return
        self.fixed_all = False

        if np.isfinite(self.lambda_s):
            self.H_s = self.A_ss_base + self.lambda_s * self.R_s
            self.chol_Hs = np.linalg.cholesky(self.H_s)
        else:
            self.H_s = None
            self.chol_Hs = None

        # Build joint block normal matrix using Schur complement (keeps conditioning crisp!)
        # If lambda_s is very huge (fixed source test), set source block off.
        if self.lambda_s > 1e11:
            if self.n_m == 0:
                self.S_eff = self.inv_var * np.eye(self.n_d)
                self.chol_HN = None
                return
            self.J_N = self.J_m
            H_N = self.inv_var * (self.J_m.T @ self.J_m) + 1e-12 * np.eye(self.n_m)
            self.chol_HN = np.linalg.cholesky(H_N)
            X = np.linalg.solve(self.chol_HN, self.inv_var * self.J_N.T)
            self.S_eff = self.inv_var * np.eye(self.n_d) - X.T @ X
            self.S_eff = 0.5 * (self.S_eff + self.S_eff.T)
            return

        # Compute exact data-space nuisance projector via Woodbury/Schur:
        # S_s = W - W L_s H_s^-1 L_s^T W
        X_s = np.linalg.solve(self.chol_Hs, self.inv_var * self.L_s.T)
        S_s = self.inv_var * np.eye(self.n_d) - X_s.T @ X_s
        S_s = 0.5 * (S_s + S_s.T)
        self.S_s = S_s
        # Effective number of source degrees of freedom (diagnostic for Adam 2026!)
        self.n_eff_source = float(np.sum(X_s * X_s) / self.inv_var)

        if self.n_m == 0:
            self.S_eff = S_s
            self.chol_HN = None
            self.n_eff_macro = 0.0
        else:
            # Schur complement for macro parameters after marginalizing regularized source:
            # H_mm_eff = J_m^T S_s J_m + P_m (exact!)
            H_mm = self.J_m.T @ (S_s @ self.J_m)
            P_m = np.zeros((self.n_m, self.n_m), dtype=float)
            if self.multipole_prior_sigma is not None and self.multipole_prior_sigma > 0.0:
                pv = 1.0 / (self.multipole_prior_sigma ** 2)
                for j, k in enumerate(self.macro_keys):
                    if k in ("a3", "b3", "a4", "b4"):
                        P_m[j, j] = pv
            H_mm = 0.5 * (H_mm + H_mm.T) + P_m + 1e-10 * np.eye(self.n_m)
            self.P_m = P_m
            self.chol_Hmm = np.linalg.cholesky(H_mm)
            Y = np.linalg.solve(self.chol_Hmm, self.J_m.T @ S_s)
            self.S_eff = S_s - Y.T @ Y
            self.S_eff = 0.5 * (self.S_eff + self.S_eff.T)
            self.n_eff_macro = float(self.n_m)

        # Also precompute noise covariance factor of the linear statistic 2 * dd^T S_eff eps:
        # Var(2 dd^T S_eff eps) = 4 * sigma_n^2 * dd^T S_eff^2 dd = 4 * dd^T V_eff dd
        self.V_eff = (self.sigma_n * self.sigma_n) * (self.S_eff @ self.S_eff)
        self.V_eff = 0.5 * (self.V_eff + self.V_eff.T)

        # Null residual norm (tiny when lambda_s is well chosen!)
        self.S_d0 = self.S_eff @ self.d_true
        self.null_bias_norm = float(self.d_true @ self.S_d0)

        # Precompute S_eff square-root? Keep fast matrix-vector products
        self._cholesky_ok = True

    def project_dchi2(self, delta_d: np.ndarray) -> tuple[float, float]:
        """Exact expected penalized Delta chi^2 and noise variance term V = dd^T V_eff dd.

        Note: for fixed true delta_d and Gaussian noise eps ~ N(0, sigma_n^2 I),
        the penalized LLR statistic T = Q_0(d) - Q_0(d - delta_d) satisfies
          E[T] = dd^T S_eff dd  (plus 2 dd^T S_eff d_0, small),
          Var[T] = 4 * dd^T V_eff dd <= 4 * E[T].
        """
        if self.fixed_all:
            lam = self.inv_var * float(delta_d @ delta_d)
            return lam, lam
        sdd = self.S_eff @ delta_d
        lam = float(delta_d @ sdd)
        var_term = (self.sigma_n * self.sigma_n) * float(sdd @ sdd)
        return max(lam, 0.0), max(var_term, 0.0)

    def batch_project_dchi2(self, D: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Vectorized project_dchi2 for columns of D (shape: n_d x K)."""
        if self.fixed_all:
            lam = self.inv_var * np.sum(D * D, axis=0)
            return lam, lam
        SD = self.S_eff @ D
        lam = np.maximum(np.sum(D * SD, axis=0), 0.0)
        vterm = np.maximum((self.sigma_n * self.sigma_n) * np.sum(SD * SD, axis=0), 0.0)
        return lam, vterm

    def perturb_image(
        self,
        profile: UnifiedSIDMProfile,
        xp: float,
        yp: float,
        M2d_piv: float,
        eff_factor: float = 1.0,
    ) -> np.ndarray:
        """Render nonlinear image difference delta_d (on mask) for a single perturber."""
        axp, ayp = profile.deflection(
            self.grid.xs, self.grid.ys, xp, yp, M2d_piv,
            self.kpc_per_arcsec, self.sigma_crit_kpc2, eff_factor=eff_factor,
        )
        src_p = evaluate_structured_source(self.bx_sub - axp, self.by_sub - ayp, self.source_cfg)
        img_p = self.grid.render_from_sub(src_p)
        return img_p[self.mask] - self.d_true

    def perturb_image_linear_tangent(
        self,
        profile: UnifiedSIDMProfile,
        xp: float,
        yp: float,
        M2d_piv: float,
        eff_factor: float = 1.0,
    ) -> np.ndarray:
        """Linearized tangent approximation delta_d_lin = (dI / dM) * M via small step."""
        dM = max(1e4, min(1e6, 1e-3 * M2d_piv))
        return self.perturb_image(profile, xp, yp, dM, eff_factor=eff_factor) * (M2d_piv / dM)

    def perturb_dchi2(
        self,
        profile: UnifiedSIDMProfile,
        xp: float,
        yp: float,
        M2d_piv: float,
        eff_factor: float = 1.0,
        linear: bool = False,
    ) -> tuple[float, float]:
        dd = (
            self.perturb_image_linear_tangent(profile, xp, yp, M2d_piv, eff_factor)
            if linear
            else self.perturb_image(profile, xp, yp, M2d_piv, eff_factor)
        )
        return self.project_dchi2(dd)

    def p_det_fixed_pos(self, lam: float, var_term: float, dchi2_thr: float) -> float:
        """Exact Gaussian tail P(T > dchi2_thr) for fixed-position matched filter."""
        if var_term <= 1e-18:
            return float(lam > dchi2_thr)
        std = 2.0 * np.sqrt(var_term)
        z = (lam - dchi2_thr) / std
        return float(0.5 * special.erfc(-z / np.sqrt(2.0)))

    def p_det_free_pos_ncx2(self, lam: float, dchi2_thr: float, df_eff: float = 3.0) -> float:
        """Approximate free-position selection probability via non-central chi^2."""
        if lam <= 0.0:
            return float(special.chdtrc(df_eff, dchi2_thr))
        # scipy.stats.ncx2.sf(x, df, nc) = 1 - ncx2.cdf
        from scipy.stats import ncx2
        return float(ncx2.sf(dchi2_thr, df_eff, lam))

    def solve_m_low(
        self,
        profile: UnifiedSIDMProfile,
        xp: float,
        yp: float,
        dchi2_thr: float = 25.0,
        eff_factor: float = 1.0,
        linear: bool = False,
    ) -> float:
        """Solve for M_2D(<R_piv) giving expected Delta chi^2_pen == dchi2_thr."""
        if linear:
            lam1, _ = self.perturb_dchi2(profile, xp, yp, 1e8, eff_factor=eff_factor, linear=True)
            if lam1 <= 1e-18:
                return np.inf
            return 1e8 * np.sqrt(dchi2_thr / lam1)
        # Bracket in log10(M_2D) from 1e4 to 1e11 M_sun
        def f(logM):
            lam, _ = self.perturb_dchi2(profile, xp, yp, 10.0 ** logM, eff_factor=eff_factor, linear=False)
            return lam - dchi2_thr
        lo, hi = 4.0, 11.0
        f_lo = f(lo)
        if f_lo >= 0.0:
            return 10.0 ** lo
        f_hi = f(hi)
        if f_hi <= 0.0:
            return np.inf
        return float(10.0 ** optimize.brentq(f, lo, hi, xtol=1e-3, rtol=1e-3))

    def eval_source_penalty_objective(
        self,
        d: np.ndarray,
        macro_params: dict,
        profile: UnifiedSIDMProfile | None = None,
        pert_tuple: tuple[float, float, float] | None = None,
        n_src_override: int | None = None,
    ) -> tuple[float, np.ndarray, np.ndarray]:
        """Exact variable-projection penalized chi^2 Q(d; macro, pert) and residuals.

        Optimizes the pixelized source s analytically at the given nonlinear lens params.
        """
        axm, aym = macro_deflection(self.grid.xs, self.grid.ys, macro_params)
        bx = self.grid.xs - axm
        by = self.grid.ys - aym
        if profile is not None and pert_tuple is not None:
            xp, yp, M2d = pert_tuple
            axp, ayp = profile.deflection(
                self.grid.xs, self.grid.ys, xp, yp, M2d,
                self.kpc_per_arcsec, self.sigma_crit_kpc2,
            )
            bx = bx - axp
            by = by - ayp
        L = build_bilinear_source_matrix(
            bx, by, self.grid, self.mask, self.psf_mat,
            src_half_fov=self.src_half_fov,
            n_src=self.n_src if n_src_override is None else n_src_override,
        )
        if n_src_override is None:
            L = L[:, self.src_active]
        A = self.inv_var * (L.T @ L) + self.lambda_s * self.R_s
        rhs = self.inv_var * (L.T @ d)
        c = np.linalg.cholesky(A)
        s_hat = np.linalg.solve(c.T, np.linalg.solve(c, rhs))
        res_d = (d - L @ s_hat) / self.sigma_n
        # Augment residual vector with sqrt(lambda_s) * chol(R_s)^T * s_hat for least_squares!
        Q = float(res_d @ res_d) + self.lambda_s * float(s_hat @ (self.R_s @ s_hat))
        return Q, res_d, s_hat

    def _chol_R(self) -> np.ndarray:
        if not hasattr(self, "_chol_R_cached"):
            self._chol_R_cached = np.linalg.cholesky(self.R_s)
        return self._chol_R_cached

    def nonlinear_refit_dchi2(
        self,
        d_obs: np.ndarray,
        profile: UnifiedSIDMProfile,
        xp_init: float,
        yp_init: float,
        M2d_init: float,
        macro_init: dict | None = None,
        max_nfev_null: int = 35,
        max_nfev_pert: int = 45,
        fix_pos: bool = False,
        fit_macro: bool = True,
    ) -> dict:
        """Full nonlinear joint macro + variable-projection source (+ perturber) refit.

        Returns exact Q_null - Q_pert, recovered (xp, yp, M2d), and macro params.
        """
        m0 = dict(self.macro_params if macro_init is None else macro_init)
        keys = self.macro_keys if fit_macro else ()
        sqrt_lam_LT = np.sqrt(self.lambda_s) * self._chol_R().T

        def unpack_macro(vec):
            p = dict(m0)
            for k, v in zip(keys, vec):
                p[k] = float(v)
            return p

        mult_prior_idx = [
            j for j, k in enumerate(keys)
            if self.multipole_prior_sigma is not None and self.multipole_prior_sigma > 0.0 and k in ("a3", "b3", "a4", "b4")
        ]

        def mult_prior_res(vec):
            if not mult_prior_idx:
                return np.empty(0, dtype=float)
            return np.array([(vec[j] - m0[keys[j]]) / self.multipole_prior_sigma for j in mult_prior_idx], dtype=float)

        def make_bounds(keys_list, extra_pert=False):
            lb, ub = [], []
            for k in keys_list:
                v = m0[k]
                if k == "theta_E": lb.append(v - 0.15); ub.append(v + 0.15)
                elif k == "q": lb.append(max(0.35, v - 0.25)); ub.append(min(0.99, v + 0.25))
                elif k == "phi": lb.append(v - 0.5); ub.append(v + 0.5)
                elif k in ("xc", "yc"): lb.append(v - 0.15); ub.append(v + 0.15)
                elif k in ("g1", "g2"): lb.append(v - 0.12); ub.append(v + 0.12)
                else: lb.append(v - 0.06); ub.append(v + 0.06)
            if extra_pert:
                if not fix_pos:
                    lb.extend([xp_init - 0.22, yp_init - 0.22])
                    ub.extend([xp_init + 0.22, yp_init + 0.22])
                lb.append(4.5)
                ub.append(10.5)
            return np.array(lb, dtype=float), np.array(ub, dtype=float)

        # 1. Null refit (macro + optimal pixelized source)
        if len(keys) > 0:
            x0_null = np.array([m0[k] for k in keys], dtype=float)
            lb_n, ub_n = make_bounds(keys, extra_pert=False)
            def res_null(vec):
                _, r_d, s_h = self.eval_source_penalty_objective(d_obs, unpack_macro(vec))
                return np.concatenate([r_d, sqrt_lam_LT @ s_h, mult_prior_res(vec)])
            sol_null = optimize.least_squares(
                res_null, x0_null, bounds=(lb_n, ub_n),
                method="trf", ftol=1e-4, xtol=1e-4, gtol=1e-4,
                max_nfev=max_nfev_null,
            )
            Q_null = float(sol_null.fun @ sol_null.fun)
            p_null = unpack_macro(sol_null.x)
        else:
            Q_null, _, _ = self.eval_source_penalty_objective(d_obs, m0)
            p_null = dict(m0)

        # 2. Plus-perturber refit (macro + perturber + optimal pixelized source)
        x0_p = [p_null[k] for k in keys]
        if not fix_pos:
            x0_p.extend([xp_init, yp_init])
        x0_p.append(float(np.clip(np.log10(max(M2d_init, 1e5)), 4.6, 10.4)))
        lb_p, ub_p = make_bounds(keys, extra_pert=True)
        nm = len(keys)

        def res_pert(vec):
            pm = unpack_macro(vec[:nm])
            if fix_pos:
                xp, yp = xp_init, yp_init
                logM = vec[nm]
            else:
                xp, yp, logM = vec[nm], vec[nm + 1], vec[nm + 2]
            _, r_d, s_h = self.eval_source_penalty_objective(
                d_obs, pm, profile=profile, pert_tuple=(float(xp), float(yp), 10.0 ** float(logM))
            )
            return np.concatenate([r_d, sqrt_lam_LT @ s_h, mult_prior_res(vec[:nm])])

        sol_pert = optimize.least_squares(
            res_pert, np.array(x0_p, dtype=float), bounds=(lb_p, ub_p),
            method="trf", ftol=1e-4, xtol=1e-4, gtol=1e-4,
            max_nfev=max_nfev_pert,
        )
        Q_pert = float(sol_pert.fun @ sol_pert.fun)
        if fix_pos:
            xp_fit, yp_fit, logM_fit = xp_init, yp_init, float(sol_pert.x[nm])
        else:
            xp_fit, yp_fit, logM_fit = float(sol_pert.x[nm]), float(sol_pert.x[nm + 1]), float(sol_pert.x[nm + 2])
        return {
            "Q_null": Q_null,
            "Q_pert": Q_pert,
            "dchi2_nl": float(Q_null - Q_pert),
            "xp_fit": xp_fit,
            "yp_fit": yp_fit,
            "M2d_fit": 10.0 ** logM_fit,
            "logM_fit": logM_fit,
            "nfev_null": int(sol_null.nfev) if len(keys) > 0 else 0,
            "nfev_pert": int(sol_pert.nfev),
        }

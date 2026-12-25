#!/usr/bin/env python3
"""2D model of broken-phase 3D SU(2)-Higgs sphaleron rate ln(Gamma_tilde(x, y))
and continuum-limit extrapolation, built strictly from extracted open arXiv
figures/fits of 2506.04939v2, 2508.09989, and 2205.07238.
"""
import json
import math
import numpy as np
from scipy.interpolate import PchipInterpolator, interp1d

DATA_JSON = "submission/PC-011327/extracted_lattice_data.json"


class EFTThermodynamics:
    """Continuum-extrapolated 3D SU(2)-Higgs EFT curves from Gould et al. (2205.07238)."""

    def __init__(self, data_path=DATA_JSON):
        with open(data_path) as f:
            d = json.load(f)
        th = d["gould_2022_continuum"]["thermo"]
        co = d["gould_2022_continuum"]["cosmo"]

        xs_th = np.array(sorted(float(k) for k in th.keys()))
        ycs = np.array([th[f"{x:g}"]["yc"] if f"{x:g}" in th else th[[k for k in th if abs(float(k)-x)<1e-9][0]]["yc"] for x in xs_th])
        dphi2s = np.array([th[[k for k in th if abs(float(k)-x)<1e-9][0]]["dphi2"] for x in xs_th])
        self._yc_interp = PchipInterpolator(xs_th, ycs, extrapolate=True)
        # Log-space PCHIP keeps dphi2 positive and smooth (scales ~ 1/x^2 at small x)
        self._log_dphi2_interp = PchipInterpolator(np.log(xs_th), np.log(dphi2s), extrapolate=True)

        xs_d4 = np.array(sorted(float(k) for k, v in th.items() if v["dphi4"] is not None))
        d4s = np.array([th[[k for k in th if abs(float(k)-x)<1e-9][0]]["dphi4"] for x in xs_d4])
        self._log_dphi4_interp = PchipInterpolator(np.log(xs_d4), np.log(d4s), extrapolate=True)

        xs_co = np.array(sorted(float(k) for k in co.keys()))
        dys = np.array([co[[k for k in co if abs(float(k)-x)<1e-9][0]]["yc_minus_yp"] for x in xs_co])
        bts = np.array([co[[k for k in co if abs(float(k)-x)<1e-9][0]]["beta_tilde"] for x in xs_co])
        # Power-law smooth interpolation in log-log space for dy_p = yc - yp and beta_tilde
        self._log_dy_interp = PchipInterpolator(np.log(xs_co), np.log(dys), extrapolate=True)
        self._log_bt_interp = PchipInterpolator(np.log(xs_co), np.log(bts), extrapolate=True)

        # Also keep extracted yp_yf_yc vector curves for cross-checking
        self.yc_pdf = np.asarray(d["yp_yf_yc"]["yc_curve"])
        self.yp_pdf = np.asarray(d["yp_yf_yc"]["yp_curve"])
        self.xs_th = xs_th
        self.ycs = ycs
        self.xs_co = xs_co
        self.dys = dys
        self.bts = bts

    def yc(self, x):
        return float(self._yc_interp(x))

    def dy_p(self, x):
        return float(np.exp(self._log_dy_interp(np.log(x))))

    def yp(self, x):
        return self.yc(x) - self.dy_p(x)

    def beta_tilde(self, x):
        return float(np.exp(self._log_bt_interp(np.log(x))))

    def dphi2_c(self, x):
        return float(np.exp(self._log_dphi2_interp(np.log(x))))

    def dphi4_c(self, x):
        return float(np.exp(self._log_dphi4_interp(np.log(x))))

    def latent_heat_over_Tc4(self, x, eta_y, g3sq_over_T=0.40, eta_x=0.0):
        """Gould et al. 2205.07238 Eq. (eq:latent_heat_condensates)."""
        return (g3sq_over_T ** 3) * (eta_y * self.dphi2_c(x) + eta_x * self.dphi4_c(x))

    def alpha_c(self, x, eta_y, g3sq_over_T=0.40, g_star=106.75, eta_x=0.0):
        """alpha_c = L / (4 e_r(T_c)) = epsilon / (a_+ T_c^4) in bag matching."""
        L_Tc4 = self.latent_heat_over_Tc4(x, eta_y, g3sq_over_T, eta_x)
        er_Tc4 = (math.pi ** 2 / 30.0) * g_star
        return L_Tc4 / (4.0 * er_Tc4)

    def supercooling_delta(self, x, eta_y):
        """delta = (T_c - T_p) / T_c = (y_c - y_p) / eta_y (linear y(T) near T_c)."""
        return self.dy_p(x) / eta_y


class SphaleronRateModel:
    """Reconstructed ln(Gamma_tilde(x, y)) from 2506.04939v2 & 2508.09989.

    Supports three rate models for cross-checking:
      - 'linear_2d': smooth m(x)*y + b(x) fit globally to ALL extracted contours
        (-25..-45), ALL y_f(x) points (x=0.0225..0.045), fixed_x=0.022,
        fixed_x=0.05, and 2508.09989 Eq. (eq:fitSph) at x=0.025.
      - 'semiclassical_shifted': curvature-aware -(29/sqrt(2))*phi0_eff(x, y) + c(x)
        using nonperturbative y_c(x) anchor (phi0_eff shifted by y_c(x) - y_c_LO(x)
        so it stays real and physically smooth right up to y_c(x)!).
      - 'published_fits': linear interpolation across published slopes/intercepts
        at x=0.022, 0.025, 0.05.

    Supports three lattice-spacing schemes (from climits.pdf):
      - 'finite_a025': baseline ag_3^2 = 0.25 (as used in 2506.04939 main text)
      - 'cont_quad': quadratic 1 + a^2 extrapolation to a -> 0
      - 'cont_lin': linear 1 + a extrapolation to a -> 0
    """

    def __init__(self, data_path=DATA_JSON, eft=None):
        with open(data_path) as f:
            self.raw = json.load(f)
        self.eft = eft if eft is not None else EFTThermodynamics(data_path)

        # Target ln(Gamma_tilde_f) corresponding to 2506.04939 Eq. (rate_freeze_cond)
        # at default SM values T_f = 158 GeV, g3^2/T = 0.40, sigma_el/T = 0.91895, N_rho = 39/4
        self.ln_Gamma_f_default = self.freezeout_ln_Gamma_tilde(158.0, 0.40)

        # Collect ALL (x, y, lnG, weight) points for Model A ('linear_2d')
        pts_x, pts_y, pts_g, pts_w = [], [], [], []

        # 1. All 7 contours from rate_contours_zoomed.pdf (focus x in [0.0195, 0.047])
        for lbl, plist in self.raw["rate_contours_zoomed"]["contours"].items():
            val = float(lbl)
            arr = np.asarray(plist)
            # Subsample evenly (~25 points per contour)
            idx = np.linspace(0, len(arr) - 1, min(30, len(arr)), dtype=int)
            for x, y in arr[idx]:
                if 0.0198 <= x <= 0.0465 and y <= self.eft.yc(x) - 0.002:
                    pts_x.append(x)
                    pts_y.append(y)
                    pts_g.append(val)
                    pts_w.append(1.0 / 0.35)  # ~0.35 contour extraction + interpolation uncertainty

        # 2. All 14 y_f points from rate_contours_zoomed.pdf
        for x, y, yerr in self.raw["rate_contours_zoomed"]["yf_points"]:
            if x <= 0.046:
                pts_x.append(x)
                pts_y.append(y)
                pts_g.append(self.ln_Gamma_f_default)
                pts_w.append(1.0 / 0.25)

        # 3. Direct fixed_x = 0.022 full-rate points
        for y, g, gerr in self.raw["fixed_x_0.022"]["full_rate"]:
            pts_x.append(0.022)
            pts_y.append(y)
            pts_g.append(g)
            pts_w.append(1.0 / max(gerr, 0.15))

        # 4. Direct fixed_x = 0.05 full-rate points (subset near region of interest)
        for y, g, gerr in self.raw["fixed_x_0.05"]["full_rate"]:
            if -0.10 <= y <= -0.01:
                pts_x.append(0.05)
                pts_y.append(y)
                pts_g.append(g)
                pts_w.append(1.0 / max(gerr, 0.15))

        # 5. Published 2508.09989 Eq. (eq:fitSph) at x = 0.025 (sampled across simulated band)
        for y in [0.008, 0.012, 0.016, 0.020, 0.024, 0.028]:
            pts_x.append(0.025)
            pts_y.append(y)
            pts_g.append(377.0 * y - 42.1)
            pts_w.append(1.0 / 0.35)

        self._fit_pts = (np.asarray(pts_x), np.asarray(pts_y), np.asarray(pts_g), np.asarray(pts_w))
        self._fit_linear_2d()
        self._fit_semiclassical_shifted()
        self._fit_continuum_shifts()

    @staticmethod
    def freezeout_ln_Gamma_tilde(T, g3sq_over_T=0.40, sigma_el_over_T=0.91895, g_star=106.75, N_rho=9.75):
        m_pl = 1.22e19
        H_over_T = math.sqrt(4.0 * math.pi ** 3 * g_star / 45.0) * T / m_pl
        rhs = math.log(H_over_T / N_rho)
        pref = math.log((g3sq_over_T ** 5) / sigma_el_over_T)
        return rhs - pref

    def _fit_linear_2d(self):
        """Fit ln(Gamma_tilde) = lnG_f0 + m(x) * (y - y_f(x)),
        where y_f(x) is a smooth fit to the 14 extracted y_f points (reproducing
        the published small-x line y_f = -5.65*x + 0.164!) and m(x) is fit by
        weighted least squares to ALL contours, fixed_x slices, and 2508.09989.
        """
        yf_arr = np.asarray(self.raw["rate_contours_zoomed"]["yf_points"])
        # Smooth cubic-in-ln(x) weighted fit to y_f(x) (14 points, 4 params)
        lx_yf = np.log(yf_arr[:, 0] / 0.025)
        w_yf = 1.0 / np.maximum(yf_arr[:, 2], 4e-4)
        Ayf = np.column_stack([np.ones_like(lx_yf), lx_yf, lx_yf ** 2, lx_yf ** 3])
        self._coef_yf, *_ = np.linalg.lstsq(Ayf * w_yf[:, None], yf_arr[:, 1] * w_yf, rcond=None)
        # Note: verify slope near x < 0.03 matches published -5.65 +/- 0.14!
        # Also fit linear-in-x for small x (< 0.03) directly for extrapolation check:
        mask_sm = yf_arr[:, 0] < 0.0305
        ws = w_yf[mask_sm]
        As = np.column_stack([np.ones(mask_sm.sum()), yf_arr[mask_sm, 0]])
        self._coef_yf_lin, *_ = np.linalg.lstsq(As * ws[:, None], yf_arr[mask_sm, 1] * ws, rcond=None)

        x, y, g, w = self._fit_pts
        yf_vals = np.array([self._yf_base(xi) for xi in x])
        dyf = y - yf_vals
        lx = np.log(x / 0.025)
        # Fit slope m(x) = exp(c0 + c1*lx + c2*lx^2) or linear basis in (1, lx, lx^2)
        # Using linear basis in (dyf, dyf*lx, dyf*lx^2, dyf*lx^3) + tiny offset allowance (g - lnG_f0)
        dg = g - self.ln_Gamma_f_default
        A = np.column_stack([dyf, dyf * lx, dyf * (lx ** 2), dyf * (lx ** 3)])
        Aw = A * w[:, None]
        dgw = dg * w
        self._coef_m, *_ = np.linalg.lstsq(Aw, dgw, rcond=None)
        pred = self.ln_Gamma_f_default + A @ self._coef_m
        self.lin2d_rmse = float(np.sqrt(np.mean((pred - g) ** 2)))
        self.lin2d_wrmse = float(np.sqrt(np.average((pred - g) ** 2, weights=w ** 2)))
        # Keep compatibility check
        self._coef_lin2d = np.concatenate([self._coef_yf, self._coef_m])

    def _yf_base(self, x):
        lx = math.log(x / 0.025)
        if x < 0.0235:
            # Blend smoothly to linear-in-x published extrapolation below x=0.0235
            # so extrapolation to x=0.018..0.022 matches 2506.04939 Fig. yp_yf_yc!
            return float(self._coef_yf_lin[0] + self._coef_yf_lin[1] * x)
        c = self._coef_yf
        return float(c[0] + c[1] * lx + c[2] * lx ** 2 + c[3] * lx ** 3)

    def _slope_m(self, x):
        lx = math.log(x / 0.025)
        c = self._coef_m
        return float(c[0] + c[1] * lx + c[2] * lx ** 2 + c[3] * lx ** 3)

    @staticmethod
    def phi0_lo(x, y):
        disc = 9.0 - 1024.0 * math.pi ** 2 * x * y
        disc = np.maximum(disc, 0.0)
        return (3.0 + np.sqrt(disc)) / (32.0 * math.pi * x)

    def phi0_eff(self, x, y):
        """Curvature-preserving semi-classical Higgs VEV anchored to nonperturbative y_c(x)."""
        yc_np = self.eft.yc(x)
        dy = y - yc_np  # <= 0
        disc = 1.0 - 1024.0 * math.pi ** 2 * x * dy
        disc = max(disc, 0.0)
        return (3.0 + math.sqrt(disc)) / (32.0 * math.pi * x)

    def _fit_semiclassical_shifted(self):
        """Fit ln(Gamma_tilde) = lnG_f0 - kappa_s(x) * (29/sqrt(2)) * [phi0_eff(x,y) - phi0_eff(x,y_f(x))].
        Anchored directly to y_f(x) so zero-offset residual vanishes on the freeze-out curve,
        while retaining the exact radiative square-root barrier curvature up to y_c(x)!
        """
        x, y, g, w = self._fit_pts
        dS = np.array([
            (29.0 / math.sqrt(2.0)) * (self.phi0_eff(xi, yi) - self.phi0_eff(xi, self._yf_base(xi)))
            for xi, yi in zip(x, y)
        ])
        lx = np.log(x / 0.025)
        A = np.column_stack([-dS, -dS * lx, -dS * (lx ** 2)])
        Aw = A * w[:, None]
        dgw = (g - self.ln_Gamma_f_default) * w
        self._coef_sc, *_ = np.linalg.lstsq(Aw, dgw, rcond=None)
        pred = self.ln_Gamma_f_default + A @ self._coef_sc
        self.sc_rmse = float(np.sqrt(np.mean((pred - g) ** 2)))
        self.sc_wrmse = float(np.sqrt(np.average((pred - g) ** 2, weights=w ** 2)))

    def _fit_continuum_shifts(self):
        """Fit Delta ln(Gamma_tilde) = lnG(a=0) - lnG(a=0.25) vs ln(x) from climits.pdf."""
        cl = self.raw["climits"]
        xs = np.array([0.022, 0.05, 0.29])
        dq, dq_err, dl, dl_err = [], [], [], []
        for k in ["x0.022_y0.028", "x0.05_y-0.09", "x0.29_y-0.3"]:
            g25, e25 = cl[k]["data_points"][0][1], cl[k]["data_points"][0][2]
            gq, eq = cl[k]["quad_a0"][0][1], cl[k]["quad_a0"][0][2]
            gl, el = cl[k]["lin_a0"][0][1], cl[k]["lin_a0"][0][2]
            dq.append(gq - g25)
            dq_err.append(math.hypot(eq, e25))
            dl.append(gl - g25)
            dl_err.append(math.hypot(el, e25))
        self.cl_xs = xs
        self.cl_dquad = np.array(dq)
        self.cl_dquad_err = np.array(dq_err)
        self.cl_dlin = np.array(dl)
        self.cl_dlin_err = np.array(dl_err)
        # Smooth linear-in-ln(x) PCHIP (clipped flat below x=0.022 to avoid unphysical blowup)
        # Actually use conservative extrapolation at x < 0.022 (log-linear slope gives ~ -1.2 at x=0.019)
        self._dq_interp = PchipInterpolator(np.log(xs), self.cl_dquad, extrapolate=True)
        self._dq_err_interp = PchipInterpolator(np.log(xs), self.cl_dquad_err, extrapolate=True)
        self._dl_interp = PchipInterpolator(np.log(xs), self.cl_dlin, extrapolate=True)
        self._dl_err_interp = PchipInterpolator(np.log(xs), self.cl_dlin_err, extrapolate=True)

    def cont_shift(self, x, scheme="finite_a025"):
        if scheme == "finite_a025":
            return 0.0, 0.0
        # Clamp slightly at x=0.017 to avoid wild extrapolation; report exact values at x=0.022
        lx = math.log(max(x, 0.017))
        if scheme == "cont_quad":
            return float(self._dq_interp(lx)), float(self._dq_err_interp(lx))
        elif scheme == "cont_lin":
            return float(self._dl_interp(lx)), float(self._dl_err_interp(lx))
        elif scheme == "cont_quad_const":
            # Sensitivity check: constant shift from x=0.022
            return float(self.cl_dquad[0]), float(self.cl_dquad_err[0])
        else:
            raise ValueError(f"Unknown scheme: {scheme}")

    def ln_Gamma_tilde(self, x, y, model="linear_2d", scheme="finite_a025"):
        if model == "linear_2d":
            val = self.ln_Gamma_f_default + self._slope_m(x) * (y - self._yf_base(x))
        elif model == "semiclassical_shifted":
            dS = (29.0 / math.sqrt(2.0)) * (self.phi0_eff(x, y) - self.phi0_eff(x, self._yf_base(x)))
            lx = math.log(x / 0.025)
            c = self._coef_sc
            kappa_s = c[0] + c[1] * lx + c[2] * lx ** 2
            val = self.ln_Gamma_f_default - kappa_s * dS
        elif model == "published_fits":
            # Smoothly interpolate published slopes m(x) anchored directly to published y_f(x)
            # (2506.04939: x=0.022 m=334, y_f=-5.65x+0.164; 2508.09989: x=0.025 m=377, y_f=0.0220;
            #  2506.04939: x=0.05 m=163, y_f=-0.091)
            xs_m = np.array([0.022, 0.025, 0.05])
            ms = np.array([334.0, 377.0, 163.0])
            m_interp = float(np.interp(x, xs_m, ms))
            yf = (-5.65 * x + 0.164) if x < 0.028 else self._yf_base(x)
            val = self.ln_Gamma_f_default + m_interp * (y - yf)
        else:
            raise ValueError(f"Unknown model: {model}")
        dshift, _ = self.cont_shift(x, scheme)
        return float(val + dshift)

    def solve_yf(self, x, target_lnG=None, model="linear_2d", scheme="finite_a025"):
        if target_lnG is None:
            target_lnG = self.ln_Gamma_f_default
        from scipy.optimize import brentq
        yc = self.eft.yc(x)
        f = lambda y: self.ln_Gamma_tilde(x, y, model=model, scheme=scheme) - target_lnG
        lo, hi = -0.15, yc + 0.03
        # expand bracket if needed
        while f(lo) > 0:
            lo -= 0.1
        while f(hi) < 0:
            hi += 0.05
        return float(brentq(f, lo, hi, xtol=1e-9))

    def validate(self):
        print("=== SPHALERON RATE MODEL VALIDATION ===")
        print(f"linear_2d: RMSE={self.lin2d_rmse:.3f}, weighted RMSE={self.lin2d_wrmse:.3f}, coef={np.round(self._coef_lin2d, 3)}")
        print(f"semiclassical_shifted: RMSE={self.sc_rmse:.3f}, weighted RMSE={self.sc_wrmse:.3f}, coef={np.round(self._coef_sc, 3)}")
        print(f"climits shifts (quad): x={self.cl_xs}, dq={np.round(self.cl_dquad, 3)} +/- {np.round(self.cl_dquad_err, 3)}")
        print(f"climits shifts (lin):  x={self.cl_xs}, dl={np.round(self.cl_dlin, 3)} +/- {np.round(self.cl_dlin_err, 3)}")
        print("\nCheck against extracted y_f(x) points (target lnG =", round(self.ln_Gamma_f_default, 3), "):")
        for x, y_lat, yerr in self.raw["rate_contours_zoomed"]["yf_points"]:
            if x > 0.045:
                continue
            y_l2d = self.solve_yf(x, model="linear_2d")
            y_sc = self.solve_yf(x, model="semiclassical_shifted")
            y_pub = -5.65 * x + 0.164 if x < 0.03 else float("nan")
            print(f"  x={x:.4f}: lat={y_lat:+.5f}({yerr:.5f}) | lin2d={y_l2d:+.5f} (d={y_l2d-y_lat:+.5f}) | sc={y_sc:+.5f} (d={y_sc-y_lat:+.5f}) | pub={y_pub:+.5f}")
        print("\nCheck against fixed_x_0.022:")
        for y, g, ge in self.raw["fixed_x_0.022"]["full_rate"]:
            g1 = self.ln_Gamma_tilde(0.022, y, "linear_2d")
            g2 = self.ln_Gamma_tilde(0.022, y, "semiclassical_shifted")
            print(f"  y={y:.3f}: lat={g:.2f}({ge:.2f}) | lin2d={g1:.2f} | sc={g2:.2f}")
        print("\nCheck against BSM_gamma.pdf (x~0.0214, T=157.0..158.4 GeV, y=0.0268..0.0488):")
        # Map T -> (x, y) linearly from legend endpoints:
        # Tc=158.4 (x=0.0215, y=0.0488), Tf=158.1 (x=0.0214, y=0.0412), Tp=157.7 (x=0.0213, y=0.0268)
        for T, x, y, g_lat in [(157.7, 0.0213, 0.0268, -39.9), (158.1, 0.0214, 0.0412, -33.8), (158.4, 0.0215, 0.0488, -30.4)]:
            g1 = self.ln_Gamma_tilde(x, y, "linear_2d")
            g2 = self.ln_Gamma_tilde(x, y, "semiclassical_shifted")
            print(f"  T={T}: (x={x}, y={y}) BSM_fig~{g_lat:.2f} | lin2d={g1:.2f} | sc={g2:.2f}")


if __name__ == "__main__":
    # Re-run extraction first if needed? No, assume JSON exists.
    m = SphaleronRateModel()
    m.validate()

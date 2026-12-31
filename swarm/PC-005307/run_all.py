#!/usr/bin/env python3
"""
Master reproducible analysis script for PC-005307:
  Internal molecular versus compact multiquark structure of T_cc(3875)^+.

Run command (<= 2 CPU cores):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-005307/run_all.py

Produces submission/PC-005307/results_summary.json containing all verified benchmark,
unitarity, contour-independence, mesh-convergence, degeneracy-lifting ablation,
profile-likelihood, and systematic results.
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import sys
import json
import math
import time
import numpy as np
from scipy import optimize, interpolate

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(SCRIPT_DIR, "data")
sys.path.insert(0, SCRIPT_DIR)
import tcc_core as tc


def c1_from_a0_I1(a0_fm, Lambda, reg="sharp", include_ope=True):
    """
    Solve for S-wave I=1 contact coupling C_1 >= 0 [GeV^-2] on the physical repulsive branch
    (strictly excluding negative-C_1 spurious I=1 bound states!) giving target scattering length
    a_0^{I=1} <= 0 [fm] in the Du et al. (2110.13765 Eq. 37) convention T = -(2pi/mu)/(1/a - ik).
    Note: by the Wigner/hard-sphere bound for a zero-range contact potential at cutoff Lambda,
    any repulsive C_1 >= 0 satisfies |a_0^{I=1}| <= (pi/(2*Lambda))*hbar*c (~0.62 fm at 0.5 GeV,
    ~0.44 fm at 0.7 GeV, ~0.31 fm at 1.0 GeV); when |a0_fm| approaches or exceeds this hard-sphere
    saturation limit at higher Lambda, C_1 saturates cleanly on the repulsive branch at +40 GeV^-2.
    """
    if abs(a0_fm) < 1e-9:
        return 0.0
    q, dq = tc.make_contour(64, Lambda, theta=0.0, reg=reg)
    f = tc.regulator_factor(q, Lambda, reg)
    w_q = q * q * dq / (2.0 * math.pi**2)
    G1_0 = 1.0 / (q * q / (2.0 * tc.MU_C0) + 1e-12)
    J0 = float(np.real(np.sum(w_q * (f * f) * G1_0)))
    # T_target = -(2pi/mu) * (a0_fm / HBARC) > 0 for repulsive a0_fm < 0
    T_target = -(2.0 * math.pi / tc.MU_C0) * (a0_fm / tc.HBARC)
    if not include_ope:
        denom = 1.0 - T_target * J0
        if denom <= 0.15:
            return 40.0
        return float(min(T_target / denom, 40.0))
    # With I=1 OPE included (pure I=1 projection at ETH1 using N=48 contour)
    sol_i1 = tc.TccLSESolver(Lambda=Lambda, N=48, theta=0.20, scheme="III",
                             include_ope=True, include_D=True, reg=reg, include_rad=False)

    def a1_of_c1(c1):
        A, V, Gw, *_ = sol_i1.build_system(tc.ETH1, 0.0, C1=c1)
        p0 = np.array([1e-7], dtype=np.complex128)
        f0 = tc.regulator_factor(p0, Lambda, reg)[0]
        v_ext = np.zeros((2, sol_i1.nch * sol_i1.N), dtype=np.complex128)
        r0 = f0 * sol_i1.f_reg
        v_ext[0, 0:sol_i1.N] = 0.5 * c1 * r0
        v_ext[0, sol_i1.N:2*sol_i1.N] = 0.5 * c1 * r0
        v_ext[1, 0:sol_i1.N] = 0.5 * c1 * r0
        v_ext[1, sol_i1.N:2*sol_i1.N] = 0.5 * c1 * r0
        Vo_0q = tc.build_V_ope(tc.ETH1, p0, sol_i1.q, include_D=True)[0:2, :]
        Vo_00 = tc.build_V_ope(tc.ETH1, p0, p0, include_D=True)[0:2, 0:2]
        if reg != "sharp":
            Vo_0q *= f0 * np.tile(sol_i1.f_reg, 4)[None, :]
            Vo_00 *= f0 * f0
        v_ext += Vo_0q
        V00 = 0.5 * c1 * np.ones((2, 2), dtype=np.complex128) * (f0 * f0) + Vo_00
        T00 = V00 - v_ext @ (Gw[:, None] * np.linalg.solve(A, v_ext.T))
        T_I1 = 0.5 * (T00[0, 0] + T00[1, 1] + T00[0, 1] + T00[1, 0])
        return float(-(tc.MU_C0 / (2.0 * math.pi)) * T_I1.real * tc.HBARC)

    # Strictly search physical repulsive branch C1 >= 0 (require monotone repulsive crossing
    # a1(c_k) >= a0_fm >= a1(c_{k+1}) so singular tensor-OPE I=1 bound states at Lam=1.5 GeV are excluded!)
    c_grid = np.array([0.0, 2.0, 5.0, 10.0, 20.0, 40.0])
    vals = [a1_of_c1(cv) - a0_fm for cv in c_grid]
    for k in range(len(c_grid) - 1):
        if vals[k] >= 0.0 and vals[k + 1] <= 0.0:
            return float(optimize.brentq(lambda c: a1_of_c1(c) - a0_fm, c_grid[k], c_grid[k + 1], xtol=1e-4))
    return 40.0


def find_c0_for_binding(solver, C1=0.0, target_dE=-360e-6):
    """Locate pure-molecular C_0 placing the T_cc^+ pole near ETH1 + target_dE."""
    M_t = tc.ETH1 + target_dE
    cs = np.linspace(-40.0, 60.0, 101)
    ds = [solver.det_A(M_t, c, C1=C1).real for c in cs]
    for k in range(len(ds) - 1):
        if ds[k] * ds[k + 1] <= 0:
            return float(optimize.brentq(lambda c: solver.det_A(M_t, c, C1=C1).real, cs[k], cs[k + 1]))
    raise RuntimeError(f"Could not bracket C0 for Lambda={solver.Lambda}, reg={solver.reg}")


def make_adaptive_eval_grid(m_min=3.8693, m_max=3.9035):
    """Sub-keV adaptive grid covering the entire Tcc peak region [3.8744, 3.8751] at 1 keV step."""
    g1 = np.linspace(m_min, 3.87380, 60)
    g2 = np.linspace(3.87380, 3.87440, 61)        # 10 keV step
    g3 = np.linspace(3.87440, 3.87510, 701)       # 1 keV step!
    g4 = np.linspace(3.87510, 3.87680, 171)       # 10 keV step
    g5 = np.linspace(3.87680, m_max, 180)
    return np.unique(np.concatenate([g1, g2, g3, g4, g5]))


class UnbinnedFitContext:
    """Fast extended weighted unbinned ML + true binned refit evaluator for LHCb Fig 1."""
    def __init__(self, m_ev, w_ev, d57, res_scale=1.05, bg_order=2, bg3_order=-1):
        self.m_ev = m_ev
        self.w_ev = w_ev
        self.d57 = d57
        self.res_scale = res_scale
        self.bg_order = bg_order
        self.bg3_order = bg3_order
        self.sW_glob = float(np.sum(w_ev) / np.sum(w_ev ** 2))
        self.m_min = 3.871
        self.m_max = 3.900
        self.m_norm = np.linspace(self.m_min, self.m_max, 581)
        self.m_fine = make_adaptive_eval_grid()
        self.W_norm = tc.make_conv_matrix(self.m_fine, self.m_norm, scale=res_scale)
        self.W_b57 = tc.make_conv_matrix(self.m_fine, d57["x"], scale=res_scale)
        self.bg_ev = tc.build_lhcb_bg_templates(m_ev, order=bg_order, res_scale=res_scale, m_min=self.m_min, m_max=self.m_max, bg3_order=bg3_order)
        self.bg_norm = tc.build_lhcb_bg_templates(self.m_norm, order=bg_order, res_scale=res_scale, m_min=self.m_min, m_max=self.m_max, bg3_order=bg3_order)
        self.bg_b57 = tc.build_lhcb_bg_templates(d57["x"], order=bg_order, res_scale=res_scale, m_min=self.m_min, m_max=self.m_max, bg3_order=bg3_order)
        self.bw57 = d57["xhi"] - d57["xlo"]
        n_bg = self.bg_norm.shape[0]
        # Pre-normalize each background basis template to unit integral on [m_min, m_max]
        # so the extended NLL is globally convex in the non-negative template yields a = (N_s, a_0, ..., a_k) >= 0!
        self.bg_norms = np.array([float(np.trapezoid(self.bg_norm[k], self.m_norm)) for k in range(n_bg)])
        self.bg_ev_unit = self.bg_ev / self.bg_norms[:, None]
        self.bg_b57_unit = self.bg_b57 / self.bg_norms[:, None]

        # Full 58-bin (including omitted empty bin [3.8715, 3.8720)) & 5-pt Gauss-Legendre bin-integrated matrices
        edges58 = np.linspace(self.m_min, self.m_max, 59)
        self.d58 = tc.rebin_unbinned(m_ev, w_ev, edges58, drop_empty=False)
        self.bw58 = self.d58["xhi"] - self.d58["xlo"]
        self.W_b58 = tc.make_conv_matrix(self.m_fine, self.d58["x"], scale=res_scale)
        xg5, wg5 = np.polynomial.legendre.leggauss(5)
        self.W_b57_int = np.zeros((len(d57["x"]), len(self.m_fine)))
        self.bg_b57_int_unit = np.zeros((n_bg, len(d57["x"])))
        for b in range(len(d57["x"])):
            pts = 0.5 * self.bw57[b] * xg5 + d57["x"][b]
            wts = 0.5 * self.bw57[b] * wg5
            self.W_b57_int[b] = wts @ tc.make_conv_matrix(self.m_fine, pts, scale=res_scale)
            bt = tc.build_lhcb_bg_templates(pts, order=bg_order, res_scale=res_scale, m_min=self.m_min, m_max=self.m_max, bg3_order=bg3_order) / self.bg_norms[:, None]
            self.bg_b57_int_unit[:, b] = bt @ wts
        self.W_b58_int = np.zeros((len(self.d58["x"]), len(self.m_fine)))
        self.bg_b58_int_unit = np.zeros((n_bg, len(self.d58["x"])))
        for b in range(len(self.d58["x"])):
            pts = 0.5 * self.bw58[b] * xg5 + self.d58["x"][b]
            wts = 0.5 * self.bw58[b] * wg5
            self.W_b58_int[b] = wts @ tc.make_conv_matrix(self.m_fine, pts, scale=res_scale)
            bt = tc.build_lhcb_bg_templates(pts, order=bg_order, res_scale=res_scale, m_min=self.m_min, m_max=self.m_max, bg3_order=bg3_order) / self.bg_norms[:, None]
            self.bg_b58_int_unit[:, b] = bt @ wts

    def fit_binned_neyman_57(self, y_raw_fine, bin_int=False):
        """True NNLS fit of (N_s, a_bg) >= 0 minimizing Neyman chi2_57 on LHCb Fig 1."""
        fs_norm = self.W_norm @ y_raw_fine
        norm_s = float(np.trapezoid(fs_norm, self.m_norm))
        if norm_s <= 0 or not np.isfinite(norm_s):
            return 1e12, {}
        if bin_int:
            fs_b = (self.W_b57_int @ y_raw_fine) / norm_s
            B = np.vstack([fs_b[None, :], self.bg_b57_int_unit])
        else:
            fs_b = self.bw57 * (self.W_b57 @ y_raw_fine) / norm_s
            B = np.vstack([fs_b[None, :], self.bw57[None, :] * self.bg_b57_unit])
        X = (B / self.d57["err"][None, :]).T
        a_opt, rnorm = optimize.nnls(X, self.d57["y"] / self.d57["err"])
        return float(rnorm ** 2), {"Ns": float(a_opt[0]), "Nb": float(np.sum(a_opt[1:])), "a_bg": a_opt[1:].tolist()}

    def fit_binned_scaled_poisson_58(self, y_raw_fine, mode="global_sW"):
        """
        True extended binned scaled-Poisson likelihood fit of (N_s, a_bg) >= 0 across all 58 bins
        in [3.871, 3.900] GeV (including the empty bin [3.8715, 3.8720) omitted from the 57-bin CSV).
        Modes: 'global_sW' (exact weighted extended, preserving y_3 = -0.397),
               'global_sW_clamp0' (clamping y < 0 to 0),
               'bohm_zech' (per-bin effective scale s_b = y_b / err_b^2 for y_b > 0, Bohm & Zech 1309.1287).
        """
        fs_norm = self.W_norm @ y_raw_fine
        norm_s = float(np.trapezoid(fs_norm, self.m_norm))
        if norm_s <= 0 or not np.isfinite(norm_s):
            return 1e12, {}
        fs_b = (self.W_b58_int @ y_raw_fine) / norm_s
        B = np.vstack([fs_b[None, :], self.bg_b58_int_unit])
        y = self.d58["y"]
        err = self.d58["err"]
        if mode == "global_sW":
            s_vec = np.full_like(y, self.sW_glob)
            y_use = y
        elif mode == "global_sW_clamp0":
            s_vec = np.full_like(y, self.sW_glob)
            y_use = np.maximum(y, 0.0)
        elif mode == "bohm_zech":
            s_vec = np.where((y > 0) & (err > 0), y / np.maximum(err ** 2, 1e-12), self.sW_glob)
            y_use = np.maximum(y, 0.0)
        else:
            raise ValueError(mode)
        n_par = B.shape[0]
        a0 = np.full(n_par, 239.0 / (n_par - 1), dtype=np.float64)
        a0[0] = 185.0
        def fg(a):
            mu = a @ B
            if np.any(mu <= 1e-30):
                return 1e12, np.zeros_like(a)
            return float(2.0 * np.sum(s_vec * (mu - y_use * np.log(mu)))), 2.0 * (B @ (s_vec * (1.0 - y_use / mu)))
        res = optimize.minimize(fg, a0, method="L-BFGS-B", jac=True, bounds=[(1e-8, 600.0)] * n_par,
                                options={"ftol": 1e-13, "gtol": 1e-10, "maxiter": 300})
        a_opt = res.x
        return float(res.fun), {"Ns": float(a_opt[0]), "Nb": float(np.sum(a_opt[1:])), "a_bg": a_opt[1:].tolist()}

    def fit_signal_profile(self, y_raw_fine):
        """
        Given raw un-convolved signal line shape on self.m_fine, solve the globally convex
        extended weighted unbinned maximum-likelihood problem over non-negative unit-normalized
        template yields a = (N_s, a_0, ..., a_n) >= 0 using exact analytic gradient (L-BFGS-B, jac=True),
        eliminating all finite-difference ridge stalls. Returns (NLL_w, chi2_57, info).
        """
        fs_norm = self.W_norm @ y_raw_fine
        norm_s = float(np.trapezoid(fs_norm, self.m_norm))
        if norm_s <= 0 or not np.isfinite(norm_s):
            return 1e12, 1e12, {}
        fs_norm = fs_norm / norm_s
        fs_ev = np.interp(self.m_ev, self.m_norm, fs_norm)
        fs_b57 = (self.W_b57 @ y_raw_fine) / norm_s

        M_ev = np.vstack([fs_ev[None, :], self.bg_ev_unit])  # shape (n_bg + 2, N_ev)
        n_par = M_ev.shape[0]
        w_ev = self.w_ev

        def nll_and_grad(a):
            pdf = a @ M_ev
            if np.any(pdf <= 1e-30):
                return 1e12, np.zeros_like(a)
            val = float(np.sum(a) - np.sum(w_ev * np.log(pdf)))
            grad = 1.0 - (M_ev @ (w_ev / pdf))
            return val, grad

        a0 = np.full(n_par, 239.0 / (n_par - 1), dtype=np.float64)
        a0[0] = 185.0
        bounds = [(1e-8, 500.0)] * n_par
        res = optimize.minimize(nll_and_grad, a0, method="L-BFGS-B", jac=True, bounds=bounds,
                                options={"ftol": 1e-13, "gtol": 1e-10, "maxiter": 300})
        a_opt = res.x
        Ns = float(a_opt[0])
        Nb = float(np.sum(a_opt[1:]))
        bg_b57_tot = a_opt[1:] @ self.bg_b57_unit
        pred57 = self.bw57 * (Ns * fs_b57 + bg_b57_tot)
        chi2_57 = float(np.sum(((self.d57["y"] - pred57) / self.d57["err"]) ** 2))
        return float(res.fun), chi2_57, {"Ns": Ns, "Nb": Nb, "a_bg": a_opt[1:].tolist()}


def evaluate_dd_chi2(y_d0d0_pred, y_d0dp_pred, d4a, d4b, max_bins_a=16, max_bins_b=16):
    """Near-threshold D0D0 (Fig 4a) and D+D0 (Fig 4b) shape agreement (first 16 bins = 8 MeV)."""
    def fit_one(y_pred, dat, m_th, n_bins):
        x = dat["x"][:n_bins]
        y = dat["y"][:n_bins]
        e = dat["err"][:n_bins]
        yp = y_pred[:n_bins]
        if np.max(yp) <= 0:
            return 1e9
        yp = yp / np.max(yp)
        bg = np.sqrt(np.maximum(x - m_th, 0.0))
        bg = bg / max(np.max(bg), 1e-12)
        X = np.column_stack([yp / e, bg / e])
        sol, _ = optimize.nnls(X, y / e)
        pred = sol[0] * yp + sol[1] * bg
        return float(np.sum(((y - pred) / e) ** 2))

    return fit_one(y_d0d0_pred, d4a, 2.0 * tc.M0, max_bins_a), fit_one(y_d0dp_pred, d4b, tc.M0 + tc.MC, max_bins_b)


def optimize_c0_two_stage(obj_fn, c0_center, half_width=1.5):
    """Reliable coarse-grid + bounded-Brent minimization so narrow valleys are never missed."""
    grid = np.linspace(c0_center - half_width, c0_center + half_width, 13)
    vals = [obj_fn(c) for c in grid]
    ib = int(np.argmin(vals))
    lo = grid[max(ib - 1, 0)]
    hi = grid[min(ib + 1, len(grid) - 1)]
    r = optimize.minimize_scalar(obj_fn, bounds=(lo, hi), method="bounded", options={"xatol": 2e-5})
    return float(r.x), float(r.fun)


def run_all():
    t_start = time.time()
    results = {"meta": {"hbarc_GeV_fm": tc.HBARC, "ETH1_GeV": tc.ETH1, "ETH2_GeV": tc.ETH2}}

    # Load all LHCb HEPData ins1915358 tables
    m_ev, w_ev = tc.load_unbinned_csv(os.path.join(DATA_DIR, "ins1915358_Fig_1_unbinned.csv"))
    d57 = tc.load_binned_csv(os.path.join(DATA_DIR, "ins1915358_Fig_1.csv"))
    d3 = tc.load_binned_csv(os.path.join(DATA_DIR, "ins1915358_Fig_3.csv"))
    d4a = tc.load_binned_csv(os.path.join(DATA_DIR, "ins1915358_Fig_4a.csv"))
    d4b = tc.load_binned_csv(os.path.join(DATA_DIR, "ins1915358_Fig_4b.csv"))
    d5a = tc.load_binned_csv(os.path.join(DATA_DIR, "ins1915358_Fig_5a.csv"))
    d5b = tc.load_binned_csv(os.path.join(DATA_DIR, "ins1915358_Fig_5b.csv"))
    d19 = tc.rebin_unbinned(m_ev, w_ev, np.linspace(3.8730, 3.8770, 21), drop_empty=True)
    sW_glob = float(np.sum(w_ev) / np.sum(w_ev ** 2))

    mk_pk = (m_ev >= 3.873) & (m_ev <= 3.877)
    sW_peak = float(np.sum(w_ev[mk_pk]) / np.sum(w_ev[mk_pk] ** 2))

    results["data_summary"] = {
        "n_unbinned_fig1": int(len(m_ev)),
        "sum_w": float(np.sum(w_ev)),
        "sum_w2": float(np.sum(w_ev ** 2)),
        "sW_global": sW_glob,
        "sW_peak_3873_3877": sW_peak,
        "n_bins_fig1_500keV": int(len(d57["x"])),
        "n_bins_200keV_3873_3877": int(len(d19["x"])),
        "n_bins_fig3_D0pip": int(len(d3["x"])),
        "n_bins_fig4a_D0D0": int(len(d4a["x"])),
        "n_bins_fig4b_DpD0": int(len(d4b["x"])),
        "n_bins_fig5a_DpDp": int(len(d5a["x"])),
        "n_bins_fig5b_DpD0pip": int(len(d5b["x"])),
    }
    print(f"[0] Loaded LHCb HEPData ins1915358: {len(m_ev)} unbinned events, sum(w)={np.sum(w_ev):.2f}, sW={sW_glob:.4f}")

    # ==========================================================================
    # SECTION 1: BENCHMARKS (1A: LHCb UBW, 1B: Ampuku et al., 1C: Du et al.)
    # ==========================================================================
    print("\n=== [1] BENCHMARK VALIDATION ===")
    ctx_nom = UnbinnedFitContext(m_ev, w_ev, d57, res_scale=1.05, bg_order=2)

    # 1A: LHCb 2109.01056 UBW
    ubw = tc.LHCbUBWModel()
    def fit_ubw_g(g_val):
        r = optimize.minimize_scalar(
            lambda d: ctx_nom.fit_signal_profile(ubw.profile_d0d0pip(ctx_nom.m_fine, d, g_val))[0],
            bounds=(-0.0008, -0.00005), method="bounded", options={"xatol": 2e-6}
        )
        nll, c57, info = ctx_nom.fit_signal_profile(ubw.profile_d0d0pip(ctx_nom.m_fine, r.x, g_val))
        pe = ubw.pole_and_ere(r.x, g_val)
        return {"g_GeV": g_val, "dm_U_keV": r.x * 1e6, "nll_w": nll, "chi2_57": c57,
                "Ns": info["Ns"], "Nb": info["Nb"],
                "dm_pole_keV": pe["dm_pole_keV"], "Gamma_pole_keV": pe["Gamma_pole_keV"],
                "a_re_fm": pe["a_fm"].real, "a_im_fm": pe["a_fm"].imag,
                "r_g_fm": pe["r_g_fm"], "Z_W_self": pe["Z_W"]}

    b1a_base = fit_ubw_g(50.0)
    b1a_scan = []
    for gv in [50.0, 10.0, 7.7, 6.2, 5.1, 4.3, 3.0]:
        row = fit_ubw_g(gv)
        row["d2nll_sW"] = 2.0 * (row["nll_w"] - b1a_base["nll_w"]) * sW_glob
        row["d2nll_raw"] = 2.0 * (row["nll_w"] - b1a_base["nll_w"])
        row["Z_W_lhcb_def"] = 1.0 - 1.0 / math.sqrt(1.0 + 2.0 * abs(row["r_g_fm"] / b1a_base["a_re_fm"]))
        b1a_scan.append(row)
    # Interpolate stat-only 90% (d2=2.7055) and 95% (d2=3.8415) lower bounds on |g|
    _gs = np.array([r["g_GeV"] for r in b1a_scan])
    _d2s = np.array([r["d2nll_sW"] for r in b1a_scan])
    _p_g = interpolate.PchipInterpolator(_d2s, _gs)
    # Cross-check LHCb 2109.01056 Eq. (2) 3-body background B'_20 systematic limit on |g|
    ctx_b20_ubw = UnbinnedFitContext(m_ev, w_ev, d57, res_scale=1.05, bg_order=2, bg3_order=0)
    _nlls_b20 = []
    for gv in [50.0, 10.0, 7.7, 6.2, 5.1, 4.3, 3.0]:
        _r = optimize.minimize_scalar(
            lambda d: ctx_b20_ubw.fit_signal_profile(ubw.profile_d0d0pip(ctx_b20_ubw.m_fine, d, gv))[0],
            bounds=(-0.0008, -0.00005), method="bounded", options={"xatol": 2e-6}
        )
        _nlls_b20.append(float(_r.fun))
    _d2_b20 = 2.0 * sW_glob * (np.array(_nlls_b20) - _nlls_b20[0])
    _p_g_b20 = interpolate.PchipInterpolator(_d2_b20, _gs)
    results["benchmark_1A_lhcb_ubw"] = {
        "baseline": b1a_base, "scan": b1a_scan,
        "g_min_stat_90CL_GeV": float(_p_g(2.7055)),
        "g_min_stat_95CL_GeV": float(_p_g(3.8415)),
        "g_min_Bp20_90CL_GeV": float(_p_g_b20(2.7055)),
        "g_min_Bp20_95CL_GeV": float(_p_g_b20(3.8415)),
    }
    print(f"  1A LHCb UBW: dm_U={b1a_base['dm_U_keV']:.1f} keV, Ns={b1a_base['Ns']:.1f}, Gamma={b1a_base['Gamma_pole_keV']:.1f} keV, a={b1a_base['a_re_fm']:.2f}+{b1a_base['a_im_fm']:.2f}i fm, c57={b1a_base['chi2_57']:.2f}, |g|_stat>{float(_p_g(2.7055)):.2f} ({float(_p_g(3.8415)):.2f}) GeV")

    # 1B: Ampuku et al. (2511.13003) exact Table 2 19-bin benchmark
    W19 = tc.make_conv_matrix(ctx_nom.m_fine, d19["x"], scale=1.05)
    b1b = {}
    for b_lbl, ba, c0a, c1a, g0a, m4a in [
        ("M+C",   0.29,  -1.38, -0.31, 0.14, 3.8757),
        ("Mol.1", 0.058, -22.9, -20.2, 0.0,  3.8757),
        ("Mol.2", 0.93,  -29.5, -23.6, 0.0,  3.8757),
    ]:
        # Evaluate Ampuku analytic formula on m_fine (note: only need [3.871, 3.879] for 19-bin fit)
        m19_src = np.unique(np.concatenate([np.linspace(3.8710, 3.8744, 60), np.linspace(3.8744, 3.8752, 401), np.linspace(3.8752, 3.8790, 80)]))
        W19_a = tc.make_conv_matrix(m19_src, d19["x"], scale=1.05)
        y_amp = tc.ampuku_lineshape_d0d0pip(m19_src, ba, c0a, c1a, g0=g0a, m4q=m4a, Lambda=0.5)
        y19_a = W19_a @ y_amp
        N0_a = float(np.sum(d19["y"] * y19_a / d19["err"]**2) / np.sum(y19_a**2 / d19["err"]**2))
        chi2_19_a = float(np.sum(((d19["y"] - N0_a * y19_a) / d19["err"]) ** 2))
        # Exact pole of Ampuku analytic 2x2 T-matrix
        def amp_det(xy):
            E = tc.ETH1 + xy[0] + 1j * xy[1]
            V = 0.5 * np.array([[c1a + c0a, c1a - c0a], [c1a - c0a, c1a + c0a]], dtype=np.complex128)
            if g0a != 0.0:
                V += 0.5 * (g0a**2 / (E - m4a)) * np.array([[1.0, -1.0], [-1.0, 1.0]])
            G1 = tc.G_ampuku(E, tc.M0, tc.MCS, tc.GAM_DSP_CONST, 0.5)
            G2 = tc.G_ampuku(E, tc.MC, tc.M0S, tc.GAM_DS0_AMPUKU, 0.5)
            d = np.linalg.det(np.eye(2) - V @ np.diag([G1, G2]))
            return [d.real, d.imag]
        rp = optimize.root(amp_det, [-330e-6, -20e-6], tol=1e-12)
        b1b[b_lbl] = {"beta_over_alpha": ba, "C0": c0a, "C1": c1a, "g0": g0a, "m4q": m4a,
                      "dE_keV": rp.x[0] * 1e6, "Gamma_keV": -2.0 * rp.x[1] * 1e6, "chi2_19": chi2_19_a}
        print(f"  1B Ampuku {b_lbl:5s}: pole={rp.x[0]*1e6:.1f} - i*{-rp.x[1]*1e6:.1f} keV (Gam={-2*rp.x[1]*1e6:.1f} keV), chi2_19={chi2_19_a:.2f}")
    results["benchmark_1B_ampuku"] = b1b

    # 1C: Du et al. (2110.13765) Schemes I, II, III
    b1c = {}
    for label, v0, sch, ope, incD in [
        ("Scheme_I",   -23.34, "I",   False, False),
        ("Scheme_II",  -22.88, "II",  False, False),
        ("Scheme_III", -5.04,  "III", True,  True),
    ]:
        s_du = tc.TccLSESolver(Lambda=0.5, N=96, theta=0.20, scheme=sch, include_ope=ope, include_D=incD, reg="sharp")
        mp, _ = s_du.find_pole(v0)
        st = s_du.pole_structure_and_compositeness(mp, v0)
        ere = s_du.extract_ere_and_rshort(v0, pole_struct=st)
        b1c[label] = {
            "v0_GeV_m2": v0, "dE_keV": st["dE_keV"], "Gamma_keV": st["Gamma_keV"],
            "g1_re": st["g1"].real, "g1_im": st["g1"].imag,
            "g2_re": st["g2"].real, "g2_im": st["g2"].imag,
            "X1_S": st["X_ch"][0].real, "X2_S": st["X_ch"][1].real,
            "X_mol_re": st["X_mol"].real, "X_OPE_re": st["X_OPE"].real, "Z_bare_re": st["Z_bare"].real,
            "sum_rule_err": st["sum_rule_err"],
            "a_phys_re_fm": ere["a_phys_fm"].real, "a_phys_im_fm": ere["a_phys_fm"].imag,
            "a0_re_fm": ere["a0_fm"].real, "a0_im_fm": ere["a0_fm"].imag,
            "r0_fm": ere["r0_tot_fm"], "r0_res_fm": ere["r0_res_fm"],
            "r_isospin_fm": ere["r_isospin_fm"],
        }
        print(f"  1C Du {label:10s}: pole={st['dE_keV']:.2f} - i*{st['Gamma_keV']/2:.2f} keV, a_phys={ere['a_phys_fm']:.2f} fm, a0={ere['a0_fm']:.2f} fm, r0={ere['r0_tot_fm']:.2f} fm, sum_err={st['sum_rule_err']:.2e}")
    results["benchmark_1C_du_et_al"] = b1c

    # ==========================================================================
    # SECTION 2: UNITARITY, CONTOUR INDEPENDENCE & MESH CONVERGENCE (N=32..128)
    # ==========================================================================
    print("\n=== [2] EXACT 3-BODY UNITARITY, CONTOUR INDEPENDENCE & MESH CONVERGENCE ===")
    sol_u = tc.TccLSESolver(Lambda=0.5, N=64, theta=0.0, scheme="III", include_ope=True, include_D=True, reg="sharp", include_rad=False)
    M_opt = tc.ETH1 - 0.5e-3
    A_u, V_u, Gw_u, *_ = sol_u.build_system(M_opt, -5.04)
    T_u = np.linalg.solve(A_u, V_u)
    w_q = np.real(sol_u.w_q)
    W_u = np.tile(w_q, 4)
    Gp_u = Gw_u / W_u
    sqW = np.sqrt(W_u)
    Tt = T_u * sqW[:, None] * sqW[None, :]
    Vt = V_u * sqW[:, None] * sqW[None, :]
    Imat = np.eye(len(W_u), dtype=np.complex128)
    LHS_mat = Tt - Tt.conj().T
    RHS_mat = ((Imat - Tt * Gp_u[None, :]) @ (Vt - Vt.conj().T) @ (Imat - Gp_u.conj()[:, None] * Tt.conj().T)
               - Tt @ np.diag(Gp_u - Gp_u.conj()) @ Tt.conj().T)
    opt_mat_err = float(np.linalg.norm(LHS_mat - RHS_mat) / np.linalg.norm(LHS_mat))

    P_u = np.zeros(len(W_u), dtype=np.complex128)
    P_u[0:64] = 1.0; P_u[64:128] = -1.0
    U_u = np.linalg.solve(A_u, P_u)
    lhs_p = 2.0 * complex(P_u @ (Gw_u * U_u)).imag
    rhs_p = float((-1j * (np.sum(W_u * np.conj(U_u) * (Gp_u - np.conj(Gp_u)) * U_u)
                   - (W_u * np.conj(U_u) * np.conj(Gp_u)) @ ((V_u - V_u.conj().T) @ (W_u * Gp_u * U_u)))).real)
    opt_prod_err = abs(lhs_p - rhs_p) / abs(lhs_p)

    # Woodbury exactness check vs dense LSE across peak and above-threshold energies
    fw_chk = tc.FastWoodburyLSE(tc.TccLSESolver(Lambda=0.5, N=64, theta=0.20, scheme="III", include_ope=True, include_D=True, reg="sharp"), allow_C2=True)
    idx_chk = [25, 45, 70, 90]
    y_d = fw_chk.solver.lineshape_d0d0pip(fw_chk.m_nodes[idx_chk], C0=10.0, C1=4.0, C2=5.0, g0=0.22, m4q=3.8759, c4=0.3)
    y_f = fw_chk.eval_lineshape_fast(fw_chk.m_nodes[idx_chk], fw_chk.M0[idx_chk], fw_chk.H_3b[idx_chk], C0=10.0, C1=4.0, C2=5.0, g0=0.22, m4q=3.8759, c4=0.3)
    woodbury_err = float(np.max(np.abs(y_f - y_d) / np.maximum(y_d, 1e-30)))

    # Contour-angle independence at N=96 across theta=0.15 and 0.25 rad for sharp, gaussian, dipole
    contour_checks = []
    for reg_name, Lam in [("sharp", 0.5), ("sharp", 1.0), ("gaussian", 0.5), ("gaussian", 0.7), ("gaussian", 1.0), ("dipole", 0.7), ("dipole", 1.0)]:
        sc1 = tc.TccLSESolver(Lambda=Lam, N=96, theta=0.15, scheme="III", include_ope=True, include_D=True, reg=reg_name)
        sc2 = tc.TccLSESolver(Lambda=Lam, N=96, theta=0.25, scheme="III", include_ope=True, include_D=True, reg=reg_name)
        c0_t = find_c0_for_binding(sc1, C1=0.0, target_dE=-360e-6)
        m1, _ = sc1.find_pole(c0_t)
        m2, _ = sc2.find_pole(c0_t)
        row_c = {
            "reg": reg_name, "Lambda": Lam, "C0": c0_t,
            "dE_th0.15_keV": (m1.real - tc.ETH1) * 1e6, "Gam_th0.15_keV": -2.0 * m1.imag * 1e6,
            "dE_th0.25_keV": (m2.real - tc.ETH1) * 1e6, "Gam_th0.25_keV": -2.0 * m2.imag * 1e6,
            "max_diff_keV": abs(m1 - m2) * 1e6,
        }
        contour_checks.append(row_c)
        print(f"  Contour ({reg_name:8s}, Lam={Lam:.1f}): C0={c0_t:+7.3f}, |M(0.15)-M(0.25)| = {row_c['max_diff_keV']:.3e} keV")

    # Mesh convergence table N_GL = 32, 64, 96, 128 (pure mol AND hybrid Z_bare ~ 0.35!)
    m4q_conv = tc.ETH1 + 0.050
    g0_conv = math.sqrt(1200.0) * (m4q_conv - (tc.ETH1 - 360e-6))
    s_tmp = tc.TccLSESolver(Lambda=0.5, N=96, theta=0.20, scheme="III", include_ope=True, include_D=True, reg="sharp")
    c0_conv_guess = -5.04 + (g0_conv**2) / (m4q_conv - (tc.ETH1 - 360e-6))
    c0_hyb_conv = float(optimize.brentq(
        lambda c: s_tmp.find_pole(c, g0=g0_conv, m4q=m4q_conv)[0].real - (tc.ETH1 - 360e-6),
        c0_conv_guess - 2.0, c0_conv_guess + 2.0, xtol=1e-8
    ))
    conv_table = {"pure_molecular": [], "hybrid_compact": []}
    for N_gl in [32, 64, 96, 128]:
        sn = tc.TccLSESolver(Lambda=0.5, N=N_gl, theta=0.20, scheme="III", include_ope=True, include_D=True, reg="sharp")
        mp1, _ = sn.find_pole(-5.04)
        st1 = sn.pole_structure_and_compositeness(mp1, -5.04)
        ere1 = sn.extract_ere_and_rshort(-5.04, pole_struct=st1)
        conv_table["pure_molecular"].append({
            "N_GL": N_gl, "dE_keV": st1["dE_keV"], "Gamma_keV": st1["Gamma_keV"],
            "X_mol": st1["X_mol"].real, "X_OPE": st1["X_OPE"].real, "sum_err": st1["sum_rule_err"],
            "a0_re_fm": ere1["a0_fm"].real, "r0_fm": ere1["r0_tot_fm"],
        })
        mp2, _ = sn.find_pole(c0_hyb_conv, g0=g0_conv, m4q=m4q_conv)
        st2 = sn.pole_structure_and_compositeness(mp2, c0_hyb_conv, g0=g0_conv, m4q=m4q_conv)
        ere2 = sn.extract_ere_and_rshort(c0_hyb_conv, g0=g0_conv, m4q=m4q_conv, pole_struct=st2)
        conv_table["hybrid_compact"].append({
            "N_GL": N_gl, "dE_keV": st2["dE_keV"], "Gamma_keV": st2["Gamma_keV"],
            "X_mol": st2["X_mol"].real, "X_OPE": st2["X_OPE"].real, "Z_bare": st2["Z_bare"].real,
            "sum_err": st2["sum_rule_err"], "a0_re_fm": ere2["a0_fm"].real, "r0_fm": ere2["r0_tot_fm"],
        })
        print(f"  N_GL={N_gl:3d} | Mol: dE={st1['dE_keV']:.6f}, Gam={st1['Gamma_keV']:.6f}, r0={ere1['r0_tot_fm']:.6f} | Hyb(Z={st2['Z_bare'].real:.5f}): dE={st2['dE_keV']:.6f}, Gam={st2['Gamma_keV']:.6f}, r0={ere2['r0_tot_fm']:.6f}")

    results["unitarity_and_convergence"] = {
        "optical_theorem_matrix_rel_err": opt_mat_err,
        "optical_theorem_production_rel_err": opt_prod_err,
        "woodbury_vs_dense_max_rel_err": woodbury_err,
        "contour_checks": contour_checks,
        "mesh_convergence": conv_table,
    }
    print(f"  Optical theorem: mat_err={opt_mat_err:.2e}, prod_err={opt_prod_err:.2e}, woodbury_err={woodbury_err:.2e}")

    # ==========================================================================
    # SECTION 3: STEP-BY-STEP LIFTING OF AMPUKU ET AL. (2511.13003) DEGENERACY
    # ==========================================================================
    print("\n=== [3] SYSTEMATIC LIFTING OF AMPUKU ET AL. (2511.13003) 3-SOLUTION DEGENERACY ===")
    sol_s1 = tc.TccLSESolver(Lambda=0.5, N=96, theta=0.20, scheme="I", include_ope=False, include_D=False, reg="sharp")
    fw_s1 = tc.FastWoodburyLSE(sol_s1, allow_C2=False)
    M_f1, M0_f1, H_f1 = fw_s1.prepare_eval_grid(ctx_nom.m_fine)

    sol_s3 = tc.TccLSESolver(Lambda=0.5, N=96, theta=0.20, scheme="III", include_ope=True, include_D=True, reg="sharp")
    fw_s3 = tc.FastWoodburyLSE(sol_s3, allow_C2=True)
    M_f3, M0_f3, H_f3 = fw_s3.prepare_eval_grid(ctx_nom.m_fine)

    def eval_ablation_branch(name, C0, C1, g0, m4q, P2, fw_eng, M0_g, H_g):
        y_raw = fw_eng.eval_lineshape_fast(ctx_nom.m_fine, M0_g, H_g, C0=C0, C1=C1, g0=g0, m4q=m4q, P1=1.0, P2=P2)
        y19 = W19 @ y_raw
        N0 = float(np.sum(d19["y"] * y19 / d19["err"]**2) / max(np.sum(y19**2 / d19["err"]**2), 1e-30))
        chi2_19 = float(np.sum(((d19["y"] - N0 * y19) / d19["err"]) ** 2))
        nll_867, chi2_57, info = ctx_nom.fit_signal_profile(y_raw)
        y4a, y4b = fw_eng.predict_dd_spectra(d4a["x"][:16], d4b["x"][:16], C0=C0, C1=C1, g0=g0, m4q=m4q, P1=1.0, P2=P2)
        chi2_4a, chi2_4b = evaluate_dd_chi2(y4a, y4b, d4a, d4b, 16, 16)
        mp, _ = fw_eng.solver.find_pole(C0, C1=C1, g0=g0, m4q=m4q, init_dE=-350e-6, init_im=-20e-6)
        st = fw_eng.solver.pole_structure_and_compositeness(mp, C0, C1=C1, g0=g0, m4q=m4q)
        ere = fw_eng.solver.extract_ere_and_rshort(C0, C1=C1, g0=g0, m4q=m4q, pole_struct=st)
        # Exact I=1 D*+ D+ channel check (Du Eq. 37 convention: a_I1 < 0 unbound = repulsive, a_I1 > 0 = attractive virtual, bound if C1 < c1_crit!)
        mu_pp = tc.MCS * tc.MC / (tc.MCS + tc.MC)
        eth_pp = tc.MCS + tc.MC  # 3.87992 GeV
        J0_pp = mu_pp * fw_eng.solver.Lambda / (math.pi**2)
        c1_crit_pp = -1.0 / J0_pp  # -20.38 GeV^-2
        if abs(C1) > 1e-9:
            inv_a1 = -2.0 * math.pi / (mu_pp * C1) - 2.0 * fw_eng.solver.Lambda / math.pi
            a1_fm = (1.0 / inv_a1) * tc.HBARC
        else:
            a1_fm = 0.0
        if C1 < c1_crit_pp:
            eb_i1 = float(optimize.brentq(
                lambda eb: 1.0 - C1 * tc.G_ampuku(eth_pp - eb, tc.MC, tc.MCS, 0.0, fw_eng.solver.Lambda).real,
                1e-7, 0.05
            ))
            eb_i1_mev = eb_i1 * 1e3
            i1_status = f"BOUND Tcc++ at M={eth_pp-eb_i1:.4f} GeV (EB={eb_i1_mev:.2f} MeV)"
        else:
            eb_i1_mev = 0.0
            i1_status = f"unbound (a_I=1={a1_fm:+.2f} fm)"
        return {
            "name": name, "C0": C0, "C1": C1, "g0": g0, "m4q": m4q, "P2": P2,
            "chi2_19": chi2_19, "nll_867": nll_867, "chi2_57": chi2_57,
            "chi2_4a_D0D0": chi2_4a, "chi2_4b_DpD0": chi2_4b,
            "Ns": info["Ns"], "Nb": info["Nb"],
            "dE_keV": st["dE_keV"], "Gamma_keV": st["Gamma_keV"],
            "X_mol": st["X_mol"].real, "X_OPE": st["X_OPE"].real, "Z_bare": st["Z_bare"].real,
            "a0_re_fm": ere["a0_fm"].real, "r0_fm": ere["r0_tot_fm"],
            "a_I1_fm": a1_fm, "I1_bound_EB_MeV": eb_i1_mev, "I1_status": i1_status,
        }

    # Exact m4q for Ampuku M+C Table 2 (-311 keV pole) and refit on 867 unbinned events.
    # CRITICAL SIGN CONVENTION: Because G_LSE = -G_Ampuku and T_LSE = T_Ampuku,
    # U_1 = P_1 - T_{11} G_LSE,1 P_1 - T_{12} G_LSE,2 P_2 = P_1(1 + T_{11} G_Amp,1) + P_2(T_{12} G_Amp,2),
    # matching Ampuku et al. (2511.13003) Eq. (8) for P_2 / P_1 = +beta/alpha!
    m4q_mc_t2 = float(optimize.brentq(
        lambda m4: sol_s1.find_pole(-1.38, C1=-0.31, g0=0.14, m4q=m4, init_dE=-311e-6, init_im=-3e-6)[0].real - (tc.ETH1 - 311e-6),
        3.8755, 3.8759
    ))
    r_mc_867 = optimize.minimize_scalar(
        lambda m4: ctx_nom.fit_signal_profile(fw_s1.eval_lineshape_fast(M_f1, M0_f1, H_f1, C0=-1.38, C1=-0.31, g0=0.14, m4q=m4, P1=1.0, P2=+0.29))[0],
        bounds=(3.8754, 3.87585), method="bounded", options={"xatol": 2e-6}
    )
    c0_pm1, _ = optimize_c0_two_stage(
        lambda c0: ctx_nom.fit_signal_profile(fw_s1.eval_lineshape_fast(M_f1, M0_f1, H_f1, C0=c0, C1=0.0, P1=1.0, P2=-1.0))[0],
        -23.3, 1.5
    )
    c1_lat_s1 = c1_from_a0_I1(-0.5, 0.5, reg="sharp", include_ope=False)
    c0_pm1_lat, _ = optimize_c0_two_stage(
        lambda c0: ctx_nom.fit_signal_profile(fw_s1.eval_lineshape_fast(M_f1, M0_f1, H_f1, C0=c0, C1=c1_lat_s1, P1=1.0, P2=-1.0))[0],
        -23.3, 1.5
    )
    c1_lat_s3 = c1_from_a0_I1(-0.5, 0.5, reg="sharp", include_ope=True)
    c0_pm3_0, _ = optimize_c0_two_stage(
        lambda c0: ctx_nom.fit_signal_profile(fw_s3.eval_lineshape_fast(M_f3, M0_f3, H_f3, C0=c0, C1=0.0, P1=1.0, P2=-1.0))[0],
        -5.1, 1.5
    )
    c0_pm3_lat, _ = optimize_c0_two_stage(
        lambda c0: ctx_nom.fit_signal_profile(fw_s3.eval_lineshape_fast(M_f3, M0_f3, H_f3, C0=c0, C1=c1_lat_s3, P1=1.0, P2=-1.0))[0],
        -5.1, 1.5
    )
    # Compact-dominated (Z_bare ~ 0.90, Gam ~ 6 keV) in full 3-body + OPE + lattice I=1
    m4q_50 = tc.ETH1 + 0.050
    g0_90 = 7.0  # Z_bare ~ 0.892, Gam ~ 6.1 keV
    c0_90_g = c0_pm3_lat + (g0_90**2) / (m4q_50 - (tc.ETH1 - 360e-6))
    c0_90_opt, _ = optimize_c0_two_stage(
        lambda c0: ctx_nom.fit_signal_profile(fw_s3.eval_lineshape_fast(M_f3, M0_f3, H_f3, C0=c0, C1=c1_lat_s3, g0=g0_90, m4q=m4q_50, P1=1.0, P2=-1.0))[0],
        c0_90_g, 2.0
    )

    step01_rows = [
        eval_ablation_branch("Ampuku_M+C_Table2_exact_pole",     -1.38,     -0.31,     0.14,  m4q_mc_t2,    +0.29,  fw_s1, M0_f1, H_f1),
        eval_ablation_branch("Ampuku_M+C_refit_867",             -1.38,     -0.31,     0.14,  r_mc_867.x,   +0.29,  fw_s1, M0_f1, H_f1),
        eval_ablation_branch("Ampuku_Mol1_Table2",               -22.9,     -20.2,     0.0,   3.8757,       +0.058, fw_s1, M0_f1, H_f1),
        eval_ablation_branch("Ampuku_Mol2_Table2",               -29.5,     -23.6,     0.0,   3.8757,       +0.93,  fw_s1, M0_f1, H_f1),
        eval_ablation_branch("Phys_Mol_SchemeI_I1zero",          c0_pm1,    0.0,       0.0,   3.8757,       -1.0,   fw_s1, M0_f1, H_f1),
        eval_ablation_branch("Phys_Mol_SchemeI_LatticeI1",       c0_pm1_lat,c1_lat_s1, 0.0,   3.8757,       -1.0,   fw_s1, M0_f1, H_f1),
        eval_ablation_branch("Phys_Mol_SchemeIII_OPE_I1zero",    c0_pm3_0,  0.0,       0.0,   3.8757,       -1.0,   fw_s3, M0_f3, H_f3),
        eval_ablation_branch("Phys_Mol_SchemeIII_OPE_LatticeI1", c0_pm3_lat,c1_lat_s3, 0.0,   3.8757,       -1.0,   fw_s3, M0_f3, H_f3),
        eval_ablation_branch("Compact_Z089_SchemeIII_OPE_LatI1", c0_90_opt, c1_lat_s3, g0_90, m4q_50,       -1.0,   fw_s3, M0_f3, H_f3),
    ]
    nll_ref = min(r["nll_867"] for r in step01_rows)
    for r in step01_rows:
        r["d2nll_raw"] = 2.0 * (r["nll_867"] - nll_ref)
        r["d2nll_sW"] = r["d2nll_raw"] * sW_glob
        print(f"  {r['name']:34s} | c19={r['chi2_19']:5.2f} | d2_sW={r['d2nll_sW']:5.2f} | c57={r['chi2_57']:5.1f} | D0D0={r['chi2_4a_D0D0']:4.1f} D+D0={r['chi2_4b_DpD0']:4.1f} | Gam={r['Gamma_keV']:5.1f} | Z={r['Z_bare']:.3f} | {r['I1_status']}")
    results["ablation_ampuku_degeneracy"] = step01_rows

    # Full 4-parameter profiling of (C0, g0, m4q, beta) on the Ampuku M+C branch (holding C1 = -0.31)
    # across beta restrictions and backgrounds/estimators, plus (C0, beta) refits of Mol.1 and Mol.2!
    print("\n=== [3B] FULL 4-PARAMETER PROFILING OF AMPUKU M+C (C1=-0.31) & MOL.1/MOL.2 REFITS ===")
    ctx_bp20_s3 = UnbinnedFitContext(m_ev, w_ev, d57, res_scale=1.05, bg_order=2, bg3_order=0)
    ctx_bp21_s3 = UnbinnedFitContext(m_ev, w_ev, d57, res_scale=1.05, bg_order=2, bg3_order=1)

    def _G_s1_an(E):
        return (-tc.G_ampuku(E, tc.M0, tc.MCS, tc.GAM_DSP_CONST, 0.5),
                -tc.G_ampuku(E, tc.MC, tc.M0S, tc.GAM_DS0_CONST, 0.5))

    def _alg_c0_g0_s1(dE_gev, Z_tgt, m4q, c1=-0.31):
        Ep = tc.ETH1 + dE_gev - 1j * 37.5e-6 * (1.0 - Z_tgt)
        G1, G2 = _G_s1_an(Ep)
        h = 1e-7
        G1p, G2p = _G_s1_an(Ep + h)
        G1m, G2m = _G_s1_an(Ep - h)
        dG1, dG2 = (G1p - G1m) / (2.0 * h), (G2p - G2m) / (2.0 * h)
        D_v0 = 0.5 * (G1 + G2) + c1 * G1 * G2
        v0 = -(1.0 + 0.5 * c1 * (G1 + G2)) / D_v0
        if Z_tgt <= 1e-6:
            return float(v0.real), 0.0
        D_G = 0.5 * (v0 + c1) * (dG1 + dG2) + v0 * c1 * (dG1 * G2 + G1 * dG2)
        dv0 = (Z_tgt / (1.0 - Z_tgt)) * (D_G / D_v0)
        lamZ = max(float(-dv0.real), 1e-6)
        d0 = m4q - Ep.real
        g0 = math.sqrt(lamZ) * abs(d0)
        c0 = float(v0.real) + (g0 * g0) / d0
        return c0, g0

    _, nll_s1_ref_b2 = optimize_c0_two_stage(
        lambda c: ctx_nom.fit_signal_profile(fw_s1.eval_lineshape_fast(M_f1, M0_f1, H_f1, C0=c, C1=0.0, P1=1.0, P2=-1.0))[0], -23.4, 2.0
    )
    _, nll_s1_ref_bp20 = optimize_c0_two_stage(
        lambda c: ctx_bp20_s3.fit_signal_profile(fw_s1.eval_lineshape_fast(M_f1, M0_f1, H_f1, C0=c, C1=0.0, P1=1.0, P2=-1.0))[0], -23.4, 2.0
    )
    _, nll_s1_ref_bp21 = optimize_c0_two_stage(
        lambda c: ctx_bp21_s3.fit_signal_profile(fw_s1.eval_lineshape_fast(M_f1, M0_f1, H_f1, C0=c, C1=0.0, P1=1.0, P2=-1.0))[0], -23.4, 2.0
    )
    _, chi2_s1_ref_n57 = optimize_c0_two_stage(
        lambda c: ctx_nom.fit_binned_neyman_57(fw_s1.eval_lineshape_fast(M_f1, M0_f1, H_f1, C0=c, C1=0.0, P1=1.0, P2=-1.0))[0], -23.4, 2.0
    )

    def _profile_ampuku_mc(Z_tgt, beta_mode, ctx_u, ref_u, c1=-0.31, dm4q_list=(0.5, 0.6, 0.8, 2.0, 10.0, 100.0), use_neyman=False):
        best = (1e18, None)
        for dm4q_mev in dm4q_list:
            m4q = tc.ETH1 + dm4q_mev * 1e-3
            def ev(dE_keV, p1, p2):
                if not (-480.0 <= dE_keV <= -160.0):
                    return 1e12
                c0v, g0v = _alg_c0_g0_s1(dE_keV * 1e-6, Z_tgt, m4q, c1=c1)
                y = fw_s1.eval_lineshape_fast(M_f1, M0_f1, H_f1, C0=c0v, C1=c1, g0=g0v, m4q=m4q, P1=p1, P2=p2)
                return ctx_u.fit_binned_neyman_57(y)[0] if use_neyman else ctx_u.fit_signal_profile(y)[0]
            if beta_mode == "fixed_0.29":
                r = optimize.minimize_scalar(lambda d: ev(d, 1.0, 0.29), bounds=(-430, -190), method="bounded", options={"xatol": 1.0})
                cand = (r.fun, (r.x, 1.0, 0.29, dm4q_mev))
            elif beta_mode == "fixed_-1":
                r = optimize.minimize_scalar(lambda d: ev(d, 1.0, -1.0), bounds=(-430, -250), method="bounded", options={"xatol": 1.0})
                cand = (r.fun, (r.x, 1.0, -1.0, dm4q_mev))
            elif isinstance(beta_mode, tuple):
                blo, bhi = beta_mode
                def f2(x):
                    d, b = x
                    if not (-450 <= d <= -200 and blo <= b <= bhi):
                        return 1e12
                    return ev(d, 1.0, b)
                bl = (1e18, None)
                starts = [blo, bhi] if (blo == 0.0) else [blo, -1.0, 0.0]
                for b0 in starts:
                    r = optimize.minimize(f2, [-345.0, b0], method="Nelder-Mead", options={"maxiter": 90, "xatol": 1e-2, "fatol": 1e-3})
                    if r.fun < bl[0]:
                        bl = (r.fun, r.x)
                cand = (bl[0], (bl[1][0], 1.0, bl[1][1], dm4q_mev))
            else:
                plo = 0.0 if beta_mode == "ge0_all" else -0.5 * math.pi
                def f2(x):
                    d, phi = x
                    if not (-450 <= d <= -200 and plo <= phi <= 0.5 * math.pi):
                        return 1e12
                    return ev(d, math.cos(phi), math.sin(phi))
                bl = (1e18, None)
                starts = [0.0, 1.25, 1.45] if beta_mode == "ge0_all" else [-1.2, 1.25, 1.40]
                for ph0 in starts:
                    r = optimize.minimize(f2, [-350.0, ph0], method="Nelder-Mead", options={"maxiter": 90, "xatol": 1e-2, "fatol": 1e-3})
                    if r.fun < bl[0]:
                        bl = (r.fun, r.x)
                cand = (bl[0], (bl[1][0], math.cos(bl[1][1]), math.sin(bl[1][1]), dm4q_mev))
            if cand[0] < best[0]:
                best = cand
        if beta_mode == "free_all":
            # Continuous 3D refinement over (dE_keV, dm4q_MeV, phi) around best discrete grid point
            dE0, p10, p20, dm0 = best[1]
            phi0 = math.atan2(p20, p10)
            def _f3(x):
                d, dm, phi = x
                if not (-450.0 <= d <= -200.0 and -0.25 <= dm <= 10.0 and -0.5 * math.pi <= phi <= 0.5 * math.pi):
                    return 1e12
                mq = tc.ETH1 + dm * 1e-3
                if mq - (tc.ETH1 + d * 1e-6) <= 0.05e-3:
                    return 1e12
                c0v, g0v = _alg_c0_g0_s1(d * 1e-6, Z_tgt, mq, c1=c1)
                y = fw_s1.eval_lineshape_fast(M_f1, M0_f1, H_f1, C0=c0v, C1=c1, g0=g0v, m4q=mq, P1=math.cos(phi), P2=math.sin(phi))
                return ctx_u.fit_binned_neyman_57(y)[0] if use_neyman else ctx_u.fit_signal_profile(y)[0]
            r3 = optimize.minimize(_f3, [dE0, min(dm0, 5.0), phi0], method="Nelder-Mead", options={"maxiter": 160, "xatol": 1e-3, "fatol": 1e-4})
            if r3.fun < best[0]:
                best = (float(r3.fun), (float(r3.x[0]), math.cos(float(r3.x[2])), math.sin(float(r3.x[2])), float(r3.x[1])))
        val_b, (dEb, p1b, p2b, dm4qb) = best
        m4qb = tc.ETH1 + dm4qb * 1e-3
        c0b, g0b = _alg_c0_g0_s1(dEb * 1e-6, Z_tgt, m4qb, c1=c1)
        mp, _ = sol_s1.find_pole(c0b, C1=c1, g0=g0b, m4q=m4qb, init_dE=dEb * 1e-6, init_im=-37e-6 * (1.0 - Z_tgt))
        st = sol_s1.pole_structure_and_compositeness(mp, c0b, C1=c1, g0=g0b, m4q=m4qb)
        y = fw_s1.eval_lineshape_fast(M_f1, M0_f1, H_f1, C0=c0b, C1=c1, g0=g0b, m4q=m4qb, P1=p1b, P2=p2b)
        _, c57_v, info_v = ctx_u.fit_signal_profile(y)
        delta = (val_b - ref_u) if use_neyman else 2.0 * sW_glob * (val_b - ref_u)
        br = p2b / p1b if abs(p1b) > 1e-6 else float("inf")
        return {
            "Z_target": Z_tgt, "beta_restriction": str(beta_mode),
            "Z_bare": float(st["Z_bare"].real), "dE_keV": float(st["dE_keV"]), "Gamma_keV": float(st["Gamma_keV"]),
            "delta": float(delta), "sigma": float(math.sqrt(max(delta, 0.0))),
            "dm4q_MeV": float(dm4qb), "C0": float(c0b), "C1": float(c1), "g0": float(g0b), "beta": float(br),
            "Ns": float(info_v["Ns"]), "Nb": float(info_v["Nb"]), "chi2_57": float(c57_v),
        }

    amp_mc_prof = {}
    for bg_lbl, ctx_u, ref_u, is_ney in [
        ("B2_unbinned_sW", ctx_nom, nll_s1_ref_b2, False),
        ("Bp20_unbinned_sW", ctx_bp20_s3, nll_s1_ref_bp20, False),
        ("Bp21_unbinned_sW", ctx_bp21_s3, nll_s1_ref_bp21, False),
        ("B2_neyman57_refit", ctx_nom, chi2_s1_ref_n57, True),
    ]:
        rows_mc = []
        for zt in [0.90, 0.92]:
            for bm in ["fixed_0.29", (0.0, 1.0), "fixed_-1", (-1.5, 1.5), "free_all"]:
                rm = _profile_ampuku_mc(zt, bm, ctx_u, ref_u, use_neyman=is_ney)
                rows_mc.append(rm)
                print(f"  [{bg_lbl:17s}] Z={zt:.2f} {str(bm):10s}: Delta={rm['delta']:6.2f} ({rm['sigma']:.2f}s) | dE={rm['dE_keV']:6.1f} Gam={rm['Gamma_keV']:4.1f} dm={rm['dm4q_MeV']:5.1f} beta={rm['beta']:+6.2f}")
        amp_mc_prof[bg_lbl] = rows_mc

    # Near-threshold (dm4q <= 2 MeV) B2 check matching Ampuku M+C threshold regime + unconstrained Z=0 check
    amp_mc_prof["B2_near_threshold_dm2MeV"] = [
        _profile_ampuku_mc(0.90, (0.0, 1.0), ctx_nom, nll_s1_ref_b2, dm4q_list=(0.6, 1.0, 2.0)),
        _profile_ampuku_mc(0.92, (0.0, 1.0), ctx_nom, nll_s1_ref_b2, dm4q_list=(0.6, 1.0, 2.0)),
        _profile_ampuku_mc(0.90, (-1.5, 1.5), ctx_nom, nll_s1_ref_b2, dm4q_list=(0.6, 1.0, 2.0)),
        _profile_ampuku_mc(0.92, (-1.5, 1.5), ctx_nom, nll_s1_ref_b2, dm4q_list=(0.6, 1.0, 2.0)),
    ]
    amp_mc_prof["B2_unconstrained_Z0_limit"] = _profile_ampuku_mc(0.0, "free_all", ctx_nom, nll_s1_ref_b2, dm4q_list=(0.5,))
    results["ampuku_mc_full_profile"] = amp_mc_prof

    # Also refit (C0, beta) for Ampuku Mol.1 (C1=-20.2) and Mol.2 (C1=-23.6) under B2
    mol_refits = {}
    for mlbl, c1v, c0_0 in [("Mol.1", -20.2, -22.9), ("Mol.2", -23.6, -29.5)]:
        def _fm(x):
            c0v, phi = x
            if not (-40.0 <= c0v <= -10.0 and -0.5 * math.pi <= phi <= 0.5 * math.pi):
                return 1e12
            return ctx_nom.fit_signal_profile(fw_s1.eval_lineshape_fast(M_f1, M0_f1, H_f1, C0=c0v, C1=c1v, P1=math.cos(phi), P2=math.sin(phi)))[0]
        best_m = (1e18, None)
        for ph0 in [-1.2, -0.78, 0.0, 0.5, 1.0]:
            r = optimize.minimize(_fm, [c0_0, ph0], method="Nelder-Mead", options={"maxiter": 250})
            if r.fun < best_m[0]:
                best_m = (r.fun, r.x)
        c0b, phib = best_m[1]
        mol_refits[mlbl] = {
            "C1": c1v, "C0_refit": float(c0b), "beta_refit": float(math.tan(phib)),
            "d2nll_sW_vs_PhysMol": float(2.0 * sW_glob * (best_m[0] - nll_s1_ref_b2)),
        }
        print(f"  Refit {mlbl} (C1={c1v}): C0={c0b:.2f}, beta={math.tan(phib):+.3f}, d2_sW={mol_refits[mlbl]['d2nll_sW_vs_PhysMol']:+.2f}")
    results["ampuku_mol_refits"] = mol_refits

    results["fig5b_isovector_check"] = {
        "bins_GeV": d5b["x"][:5].tolist(),
        "counts": d5b["y"][:5].tolist(),
        "errors": d5b["err"][:5].tolist(),
        "bin0_3876_3879_count": float(d5b["y"][0]),
        "bin0_3876_3879_err": float(d5b["err"][0]),
        "sum_3876_3885": float(np.sum(d5b["y"][:3])),
        "err_3876_3885": float(np.sqrt(np.sum(d5b["err"][:3] ** 2))),
    }

    # ==========================================================================
    # SECTION 4: PROFILE LIKELIHOOD BOUNDS ON Z & r_short (ALL 4 DEFINITIONS)
    # ==========================================================================
    print("\n=== [4] PROFILE-LIKELIHOOD SCAN ON Z & r_short (FULL 4-CH 3-BODY + OPE + COMPACT) ===")

    fw_cache = {}
    ctx_cache = {}

    def run_profile_scan(Lambda=0.5, reg="sharp", res_scale=1.05, bg_order=2, bg3_order=-1,
                         a1_fm=-0.5, include_ope=True, include_D=True,
                         delta_m4q_mev=50.0, free_c4=False, N_gl=96, detailed=False):
        ck = (res_scale, bg_order, bg3_order)
        if ck not in ctx_cache:
            ctx_cache[ck] = UnbinnedFitContext(m_ev, w_ev, d57, res_scale=res_scale, bg_order=bg_order, bg3_order=bg3_order)
        ctx = ctx_cache[ck]
        fk = (Lambda, reg, include_ope, include_D, N_gl)
        if fk not in fw_cache:
            sol_k = tc.TccLSESolver(Lambda=Lambda, N=N_gl, theta=0.20, scheme="III" if include_ope else "II",
                                    include_ope=include_ope, include_D=include_D, reg=reg)
            fw_k = tc.FastWoodburyLSE(sol_k, allow_C2=True)
            fw_cache[fk] = (sol_k, fw_k, fw_k.prepare_eval_grid(ctx.m_fine))
        sol, fw, (M_f, M0_f, H_f) = fw_cache[fk]
        c1 = c1_from_a0_I1(a1_fm, Lambda, reg=reg, include_ope=include_ope)

        # Pure molecular baseline (g0 = 0): locate C0 accurately
        c0_init = find_c0_for_binding(sol, C1=c1, target_dE=-360e-6)
        c0_mol, nll_mol = optimize_c0_two_stage(
            lambda c0: ctx.fit_signal_profile(fw.eval_lineshape_fast(M_f, M0_f, H_f, C0=c0, C1=c1))[0],
            c0_init, 2.0
        )
        y_mol = fw.eval_lineshape_fast(M_f, M0_f, H_f, C0=c0_mol, C1=c1)
        nll_mol, chi2_57_mol, info_mol = ctx.fit_signal_profile(y_mol)
        mp_mol, _ = sol.find_pole(c0_mol, C1=c1)
        st_mol = sol.pole_structure_and_compositeness(mp_mol, c0_mol, C1=c1)
        ere_mol = sol.extract_ere_and_rshort(c0_mol, C1=c1, pole_struct=st_mol)
        r_mol_base_fm = ere_mol["r0_tot_fm"]
        r_ope_reg_fm = r_mol_base_fm - ere_mol["r_isospin_fm"]

        m4q = tc.ETH1 + delta_m4q_mev * 1e-3
        d0_ref = m4q - (tc.ETH1 - 360e-6)
        # Use identical 13-point lambda_Z grid + monotone PCHIP interpolation for BOTH nominal and systematics
        # so zero coarse-grid interpolation discrepancy enters the N_GL=64 vs N_GL=96 comparison!
        lamZ_grid = [0.0, 50.0, 150.0, 300.0, 500.0, 800.0, 1200.0, 1700.0, 2400.0, 3600.0, 6000.0, 12000.0, 20000.0]

        scan_rows = []
        for lamZ in lamZ_grid:
            if lamZ == 0.0:
                g0v, c0_opt, c4_opt = 0.0, c0_mol, 0.0
                nll_v, chi2_57_v = nll_mol, chi2_57_mol
                mp_v, st_v, ere_v = mp_mol, st_mol, ere_mol
            else:
                g0v = math.sqrt(lamZ) * d0_ref
                c0_c = c0_mol + (g0v * g0v) / d0_ref
                if not free_c4:
                    c0_opt, _ = optimize_c0_two_stage(
                        lambda c0: ctx.fit_signal_profile(fw.eval_lineshape_fast(M_f, M0_f, H_f, C0=c0, C1=c1, g0=g0v, m4q=m4q))[0],
                        c0_c, 1.5
                    )
                    c4_opt = 0.0
                else:
                    # First optimize C0 at c4=0, then 2D refine (C0, c4)
                    c0_0, _ = optimize_c0_two_stage(
                        lambda c0: ctx.fit_signal_profile(fw.eval_lineshape_fast(M_f, M0_f, H_f, C0=c0, C1=c1, g0=g0v, m4q=m4q))[0],
                        c0_c, 1.5
                    )
                    def obj_2d(xx):
                        c0x, c4x = xx[0], xx[1]
                        if abs(c0x - c0_c) > 2.5 or abs(c4x) > 30.0:
                            return 1e12
                        return ctx.fit_signal_profile(fw.eval_lineshape_fast(M_f, M0_f, H_f, C0=c0x, C1=c1, g0=g0v, m4q=m4q, c4=c4x))[0]
                    r2 = optimize.minimize(obj_2d, [c0_0, 0.0], method="Nelder-Mead", options={"maxiter": 250, "xatol": 1e-4})
                    c0_opt, c4_opt = float(r2.x[0]), float(r2.x[1])
                y_v = fw.eval_lineshape_fast(M_f, M0_f, H_f, C0=c0_opt, C1=c1, g0=g0v, m4q=m4q, c4=c4_opt)
                nll_v, chi2_57_v, _ = ctx.fit_signal_profile(y_v)
                mp_v, _ = sol.find_pole(c0_opt, C1=c1, g0=g0v, m4q=m4q, init_dE=-360e-6, init_im=-15e-6)
                st_v = sol.pole_structure_and_compositeness(mp_v, c0_opt, C1=c1, g0=g0v, m4q=m4q)
                ere_v = sol.extract_ere_and_rshort(c0_opt, C1=c1, g0=g0v, m4q=m4q, pole_struct=st_v)

            bh_v = fw.baru_hanhart_Z(mp_v.real, c0_opt, c1, 0.0, g0v, m4q)
            r_short_v = ere_v["r0_tot_fm"] - r_mol_base_fm
            r_noniso_v = ere_v["r0_tot_fm"] - ere_v["r_isospin_fm"]
            Z_W_raw = 1.0 - 1.0 / math.sqrt(1.0 + 2.0 * abs(ere_v["r0_tot_fm"] / ere_v["a0_fm"].real))
            Z_W_noniso = 1.0 - 1.0 / math.sqrt(1.0 + 2.0 * abs(r_noniso_v / ere_v["a0_fm"].real))
            Z_W_sub = 1.0 - 1.0 / math.sqrt(1.0 + 2.0 * abs(r_short_v / ere_v["a0_fm"].real))
            Z_res_exact = 1.0 - (st_v["X_mol"].real + st_v["X_OPE"].real)
            Z_res_2chS = 1.0 - (st_v["X_ch"][0].real + st_v["X_ch"][1].real)

            row = {
                "lamZ_GeV_m3": lamZ, "g0": g0v, "C0": c0_opt, "m4q": m4q, "c4": c4_opt,
                "nll_w": nll_v, "chi2_57": chi2_57_v,
                "dE_keV": st_v["dE_keV"], "Gamma_keV": st_v["Gamma_keV"],
                "g1_re": st_v["g1"].real, "g2_re": st_v["g2"].real,
                "X_mol": st_v["X_mol"].real, "X_OPE": st_v["X_OPE"].real,
                "Z_bare": st_v["Z_bare"].real, "Z_res": Z_res_exact, "Z_res_2chS": Z_res_2chS,
                **bh_v,
                "a0_re_fm": ere_v["a0_fm"].real, "r0_fm": ere_v["r0_tot_fm"],
                "r_isospin_fm": ere_v["r_isospin_fm"], "r_ope_reg_fm": r_ope_reg_fm,
                "r_short_fm": r_short_v,
                "Z_W_raw": Z_W_raw, "Z_W_noniso": Z_W_noniso, "Z_W_sub": Z_W_sub,
                "sum_err": st_v["sum_rule_err"],
            }
            if detailed:
                y4a, y4b = fw.predict_dd_spectra(d4a["x"][:16], d4b["x"][:16], C0=c0_opt, C1=c1, g0=g0v, m4q=m4q, c4=c4_opt)
                row["chi2_4a"], row["chi2_4b"] = evaluate_dd_chi2(y4a, y4b, d4a, d4b, 16, 16)
                # Real binned profile refits (optimizing C_0 AND yields directly to each binned statistic!)
                c0_c_bin = c0_mol + (g0v * g0v) / d0_ref if lamZ > 0 else c0_mol
                c0_n57, chi2_n57 = optimize_c0_two_stage(
                    lambda c0: ctx.fit_binned_neyman_57(fw.eval_lineshape_fast(M_f, M0_f, H_f, C0=c0, C1=c1, g0=g0v, m4q=m4q), bin_int=False)[0],
                    c0_c_bin, 1.5
                )
                _, info_n57 = ctx.fit_binned_neyman_57(fw.eval_lineshape_fast(M_f, M0_f, H_f, C0=c0_n57, C1=c1, g0=g0v, m4q=m4q), bin_int=False)
                mp_n57, _ = sol.find_pole(c0_n57, C1=c1, g0=g0v, m4q=m4q, init_dE=-360e-6, init_im=-15e-6)
                st_n57 = sol.pole_structure_and_compositeness(mp_n57, c0_n57, C1=c1, g0=g0v, m4q=m4q)
                c0_n57i, chi2_n57i = optimize_c0_two_stage(
                    lambda c0: ctx.fit_binned_neyman_57(fw.eval_lineshape_fast(M_f, M0_f, H_f, C0=c0, C1=c1, g0=g0v, m4q=m4q), bin_int=True)[0],
                    c0_c_bin, 1.5
                )
                c0_p58, nll_p58 = optimize_c0_two_stage(
                    lambda c0: ctx.fit_binned_scaled_poisson_58(fw.eval_lineshape_fast(M_f, M0_f, H_f, C0=c0, C1=c1, g0=g0v, m4q=m4q), mode="global_sW")[0],
                    c0_c_bin, 1.5
                )
                c0_p58c, nll_p58c = optimize_c0_two_stage(
                    lambda c0: ctx.fit_binned_scaled_poisson_58(fw.eval_lineshape_fast(M_f, M0_f, H_f, C0=c0, C1=c1, g0=g0v, m4q=m4q), mode="global_sW_clamp0")[0],
                    c0_c_bin, 1.5
                )
                c0_bz, nll_bz = optimize_c0_two_stage(
                    lambda c0: ctx.fit_binned_scaled_poisson_58(fw.eval_lineshape_fast(M_f, M0_f, H_f, C0=c0, C1=c1, g0=g0v, m4q=m4q), mode="bohm_zech")[0],
                    c0_c_bin, 1.5
                )
                row["chi2_57_refit"] = chi2_n57
                row["Z_bare_n57"] = st_n57["Z_bare"].real
                row["Ns_n57"] = info_n57["Ns"]
                row["Nb_n57"] = info_n57["Nb"]
                row["chi2_57_refit_int"] = chi2_n57i
                row["poiss58_sW_refit"] = nll_p58
                row["poiss58_c0_refit"] = nll_p58c
                row["poiss58_bz_refit"] = nll_bz
            scan_rows.append(row)

        min_nll = min(r["nll_w"] for r in scan_rows)
        min_c57 = min(r["chi2_57"] for r in scan_rows)
        for r in scan_rows:
            r["d2nll_sW"] = 2.0 * (r["nll_w"] - min_nll) * ctx.sW_glob
            r["d2nll_raw"] = 2.0 * (r["nll_w"] - min_nll)
            r["dchi2_57"] = r["chi2_57"] - min_c57
        if detailed:
            for k_raw, k_del in [
                ("chi2_57_refit", "dchi2_57_refit"),
                ("chi2_57_refit_int", "dchi2_57_refit_int"),
                ("poiss58_sW_refit", "dpoiss58_sW_refit"),
                ("poiss58_c0_refit", "dpoiss58_c0_refit"),
                ("poiss58_bz_refit", "dpoiss58_bz_refit"),
            ]:
                m_v = min(r[k_raw] for r in scan_rows)
                for r in scan_rows:
                    r[k_del] = r[k_raw] - m_v

        def interp_bound(key_obs, key_stat, thresh):
            xs = np.array([r[key_stat] for r in scan_rows])
            ys = np.array([abs(r[key_obs]) for r in scan_rows])
            imin = int(np.argmin(xs))
            # Use smooth shape-preserving PCHIP interpolation along strictly increasing tail from minimum!
            x_tail, y_tail = [xs[imin]], [ys[imin]]
            for k in range(imin + 1, len(xs)):
                if xs[k] > x_tail[-1] + 1e-12:
                    x_tail.append(xs[k])
                    y_tail.append(ys[k])
            if len(x_tail) < 2 or x_tail[-1] < thresh:
                return float(ys[-1]) if xs[-1] < thresh else float(ys[imin])
            pchip = interpolate.PchipInterpolator(np.array(x_tail), np.array(y_tail))
            return float(pchip(thresh))

        bounds_cl = {}
        stat_pairs = [("sPlot_scaled", "d2nll_sW"), ("raw_unscaled", "d2nll_raw"), ("binned_57_unb_pars", "dchi2_57")]
        if detailed:
            stat_pairs.extend([
                ("binned_neyman57_refit", "dchi2_57_refit"),
                ("binned_neyman57_int_refit", "dchi2_57_refit_int"),
                ("binned_poiss58_sW_refit", "dpoiss58_sW_refit"),
                ("binned_poiss58_c0_refit", "dpoiss58_c0_refit"),
                ("binned_bohmzech58_refit", "dpoiss58_bz_refit"),
            ])
        for stat_name, stat_key in stat_pairs:
            bounds_cl[stat_name] = {}
            z_obs = "Z_bare_n57" if (detailed and "neyman57" in stat_name) else "Z_bare"
            for cl_lbl, thr in [("68CL", 1.0), ("90CL", 2.7055), ("95CL", 3.8415)]:
                bounds_cl[stat_name][cl_lbl] = {
                    "Z_bare_max": interp_bound(z_obs, stat_key, thr),
                    "Z_res_max": interp_bound("Z_res", stat_key, thr),
                    "Z_BH_1MeV_max": interp_bound("Z_BH_1.0MeV", stat_key, thr),
                    "Z_W_sub_max": interp_bound("Z_W_sub", stat_key, thr),
                    "Z_W_raw_max": interp_bound("Z_W_raw", stat_key, thr),
                    "neg_r_short_max_fm": interp_bound("r_short_fm", stat_key, thr),
                    "neg_r0_max_fm": interp_bound("r0_fm", stat_key, thr),
                }
        return {
            "config": {"Lambda": Lambda, "reg": reg, "res_scale": res_scale, "bg_order": bg_order, "bg3_order": bg3_order,
                       "a1_fm": a1_fm, "C1": c1, "include_ope": include_ope, "include_D": include_D,
                       "delta_m4q_mev": delta_m4q_mev, "free_c4": free_c4, "N_GL": N_gl},
            "mol_baseline": {"C0": c0_mol, "nll_w": nll_mol, "chi2_57": chi2_57_mol, "Ns": info_mol["Ns"],
                             "dE_keV": st_mol["dE_keV"], "Gamma_keV": st_mol["Gamma_keV"],
                             "a0_re_fm": ere_mol["a0_fm"].real, "r0_fm": r_mol_base_fm, "r_ope_reg_fm": r_ope_reg_fm},
            "bounds": bounds_cl,
            "scan": scan_rows if detailed else None,
        }

    # Nominal full detailed scan (Lambda=0.5 sharp, S+D OPE, a1=-0.5 fm, delta_m4q=50 MeV, N=96)
    nom_scan = run_profile_scan(Lambda=0.5, reg="sharp", res_scale=1.05, bg_order=2,
                                a1_fm=-0.5, include_ope=True, include_D=True,
                                delta_m4q_mev=50.0, free_c4=False, N_gl=96, detailed=True)
    results["nominal_profile_scan"] = nom_scan
    print("  Nominal scan (Lambda=0.5 sharp, S+D OPE, a1=-0.5 fm, dm4q=+50 MeV, N=96):")
    for r in nom_scan["scan"]:
        print(f"    lamZ={r['lamZ_GeV_m3']:7.0f} | Z_bare={r['Z_bare']:.3f} Z_BH(1)={r['Z_BH_1.0MeV']:.3f} Z_W_sub={r['Z_W_sub']:.3f} | dE={r['dE_keV']:6.1f} Gam={r['Gamma_keV']:4.1f} | r0={r['r0_fm']:6.2f} r_sh={r['r_short_fm']:6.2f} | d2_sW={r['d2nll_sW']:5.2f} d2_raw={r['d2nll_raw']:5.2f} c57={r['chi2_57']:4.1f}")
    print("  Nominal sPlot-scaled bounds:", json.dumps(nom_scan["bounds"]["sPlot_scaled"], indent=2))
    print("  Nominal raw-unscaled bounds:", json.dumps(nom_scan["bounds"]["raw_unscaled"], indent=2))

    # Section 4A2: Exact high-Z_bare significances across Z values, backgrounds (B_2, B'_20, B'_21), and estimators
    print("\n=== [4A2] HIGH-Z SIGNIFICANCE SUMMARY (BY Z_bare, BACKGROUND & ESTIMATOR) ===")
    m4q_hz = tc.ETH1 + 0.050
    d0_hz = m4q_hz - (tc.ETH1 - 360e-6)
    lz_extra = 30000.0
    g0_ex = math.sqrt(lz_extra) * d0_hz
    c0_ex_g = nom_scan["mol_baseline"]["C0"] + (g0_ex * g0_ex) / d0_hz
    # Evaluate single extra high-Z point (lamZ=30000 -> Z_bare ~ 0.928) for B_2 unbinned + binned refits
    c0_ex_u, nll_ex_u = optimize_c0_two_stage(
        lambda c: ctx_nom.fit_signal_profile(fw_s3.eval_lineshape_fast(M_f3, M0_f3, H_f3, C0=c, C1=c1_lat_s3, g0=g0_ex, m4q=m4q_hz))[0],
        c0_ex_g, 1.5
    )
    mp_ex_u, _ = sol_s3.find_pole(c0_ex_u, C1=c1_lat_s3, g0=g0_ex, m4q=m4q_hz, init_dE=-340e-6, init_im=-3e-6)
    z_ex_u = float(sol_s3.pole_structure_and_compositeness(mp_ex_u, c0_ex_u, C1=c1_lat_s3, g0=g0_ex, m4q=m4q_hz)["Z_bare"].real)
    c0_ex_n57, chi2_ex_n57 = optimize_c0_two_stage(
        lambda c: ctx_nom.fit_binned_neyman_57(fw_s3.eval_lineshape_fast(M_f3, M0_f3, H_f3, C0=c, C1=c1_lat_s3, g0=g0_ex, m4q=m4q_hz), bin_int=False)[0],
        c0_ex_g, 1.5
    )
    mp_ex_n57, _ = sol_s3.find_pole(c0_ex_n57, C1=c1_lat_s3, g0=g0_ex, m4q=m4q_hz, init_dE=-340e-6, init_im=-3e-6)
    z_ex_n57 = float(sol_s3.pole_structure_and_compositeness(mp_ex_n57, c0_ex_n57, C1=c1_lat_s3, g0=g0_ex, m4q=m4q_hz)["Z_bare"].real)
    _, chi2_ex_n57i = optimize_c0_two_stage(
        lambda c: ctx_nom.fit_binned_neyman_57(fw_s3.eval_lineshape_fast(M_f3, M0_f3, H_f3, C0=c, C1=c1_lat_s3, g0=g0_ex, m4q=m4q_hz), bin_int=True)[0],
        c0_ex_g, 1.5
    )
    _, nll_ex_p58 = optimize_c0_two_stage(
        lambda c: ctx_nom.fit_binned_scaled_poisson_58(fw_s3.eval_lineshape_fast(M_f3, M0_f3, H_f3, C0=c, C1=c1_lat_s3, g0=g0_ex, m4q=m4q_hz), mode="global_sW")[0],
        c0_ex_g, 1.5
    )
    _, nll_ex_bz = optimize_c0_two_stage(
        lambda c: ctx_nom.fit_binned_scaled_poisson_58(fw_s3.eval_lineshape_fast(M_f3, M0_f3, H_f3, C0=c, C1=c1_lat_s3, g0=g0_ex, m4q=m4q_hz), mode="bohm_zech")[0],
        c0_ex_g, 1.5
    )

    sc_nom = nom_scan["scan"]
    min_u = min(r["nll_w"] for r in sc_nom)
    min_n57 = min(r["chi2_57_refit"] for r in sc_nom)
    min_n57i = min(r["chi2_57_refit_int"] for r in sc_nom)
    min_p58 = min(r["poiss58_sW_refit"] for r in sc_nom)
    min_bz = min(r["poiss58_bz_refit"] for r in sc_nom)

    z_arr_u = np.array([r["Z_bare"] for r in sc_nom] + [z_ex_u])
    z_arr_n57 = np.array([r["Z_bare_n57"] for r in sc_nom] + [z_ex_n57])
    hz_curves = {
        "B2_unbinned_2sW_dNLL": (z_arr_u, np.array([r["d2nll_sW"] for r in sc_nom] + [2.0 * sW_glob * (nll_ex_u - min_u)])),
        "B2_unbinned_2_dNLL_raw": (z_arr_u, np.array([r["d2nll_raw"] for r in sc_nom] + [2.0 * (nll_ex_u - min_u)])),
        "B2_binned58_BohmZech_refit": (z_arr_u, np.array([r["dpoiss58_bz_refit"] for r in sc_nom] + [nll_ex_bz - min_bz])),
        "B2_binned58_weightedPoiss_sW_refit": (z_arr_u, np.array([r["dpoiss58_sW_refit"] for r in sc_nom] + [nll_ex_p58 - min_p58])),
        "B2_binned57_Neyman_center_refit": (z_arr_n57, np.array([r["dchi2_57_refit"] for r in sc_nom] + [chi2_ex_n57 - min_n57])),
        "B2_binned57_Neyman_integ_refit": (z_arr_n57, np.array([r["dchi2_57_refit_int"] for r in sc_nom] + [chi2_ex_n57i - min_n57i])),
    }

    # Also compute exact N_GL=96 high-Z curves for B'_20 and B'_21 (unbinned 2 s_W dNLL_w and raw)
    lamZ_hz_full = [0.0, 50.0, 150.0, 300.0, 500.0, 800.0, 1200.0, 1700.0, 2400.0, 3600.0, 6000.0, 12000.0, 20000.0, 30000.0]
    for bg_lbl, ctx_b in [("Bp20", ctx_bp20_s3), ("Bp21", ctx_bp21_s3)]:
        c0_m_b, _ = optimize_c0_two_stage(
            lambda c: ctx_b.fit_signal_profile(fw_s3.eval_lineshape_fast(M_f3, M0_f3, H_f3, C0=c, C1=c1_lat_s3))[0],
            nom_scan["mol_baseline"]["C0"], 1.5
        )
        zb_list, nll_list = [], []
        for lz in lamZ_hz_full:
            g0v = 0.0 if lz == 0.0 else math.sqrt(lz) * d0_hz
            c0c = c0_m_b + (g0v * g0v) / d0_hz
            c0v, nv = optimize_c0_two_stage(
                lambda c: ctx_b.fit_signal_profile(fw_s3.eval_lineshape_fast(M_f3, M0_f3, H_f3, C0=c, C1=c1_lat_s3, g0=g0v, m4q=m4q_hz))[0],
                c0c, 1.5
            )
            mpv, _ = sol_s3.find_pole(c0v, C1=c1_lat_s3, g0=g0v, m4q=m4q_hz, init_dE=-350e-6, init_im=-15e-6)
            zb_list.append(float(sol_s3.pole_structure_and_compositeness(mpv, c0v, C1=c1_lat_s3, g0=g0v, m4q=m4q_hz)["Z_bare"].real))
            nll_list.append(float(nv))
        mn = min(nll_list)
        zb_arr = np.array(zb_list)
        hz_curves[f"{bg_lbl}_unbinned_2sW_dNLL"] = (zb_arr, np.array([2.0 * sW_glob * (v - mn) for v in nll_list]))
        hz_curves[f"{bg_lbl}_unbinned_2_dNLL_raw"] = (zb_arr, np.array([2.0 * (v - mn) for v in nll_list]))

    high_z_summary = {}
    for name, (zs, ds) in hz_curves.items():
        p_d = interpolate.PchipInterpolator(zs, ds)
        entry = {}
        for zt in [0.77, 0.85, 0.895, 0.90, 0.92]:
            dv = float(p_d(zt))
            entry[f"Z_{zt:.3f}"] = {"delta": dv, "sigma": float(math.sqrt(max(dv, 0.0)))}
        # Find exact Z_bare where Delta crosses 16.0 (4.0 sigma), if reached below Z=0.925
        if float(p_d(0.925)) >= 16.0:
            z4s = float(optimize.brentq(lambda z: float(p_d(z)) - 16.0, 0.5, 0.925))
            entry["Z_at_4sigma"] = z4s
        else:
            entry["Z_at_4sigma"] = None
        high_z_summary[name] = entry
        print(f"  {name:36s} | Z=0.77: {entry['Z_0.770']['delta']:5.2f} ({entry['Z_0.770']['sigma']:.2f}s) | Z=0.85: {entry['Z_0.850']['delta']:5.2f} ({entry['Z_0.850']['sigma']:.2f}s) | Z=0.90: {entry['Z_0.900']['delta']:5.2f} ({entry['Z_0.900']['sigma']:.2f}s) | Z_4sig={entry['Z_at_4sigma']}")
    results["high_Z_significance"] = high_z_summary

    # Section 4A3: Production-ratio beta = P_2 / P_1 sensitivity in full 4-ch 3-body + OPE + lattice I=1 (N_GL=64)
    print("\n=== [4A3] SCHEME III PRODUCTION-RATIO BETA SENSITIVITY (B_2 AND B'_20) ===")
    sol_b3 = tc.TccLSESolver(Lambda=0.5, N=64, theta=0.20, scheme="III", include_ope=True, include_D=True, reg="sharp")
    fw_b3 = tc.FastWoodburyLSE(sol_b3, allow_C2=True)
    M_fb3, M0_fb3, H_fb3 = fw_b3.prepare_eval_grid(ctx_nom.m_fine)
    c1_b3 = c1_from_a0_I1(-0.5, 0.5, reg="sharp", include_ope=True)
    c0_b3_init = find_c0_for_binding(sol_b3, C1=c1_b3, target_dE=-360e-6)
    lamZ_b3 = [0.0, 50.0, 150.0, 300.0, 500.0, 800.0, 1200.0, 1700.0, 2400.0, 3600.0, 6000.0, 12000.0, 20000.0]
    beta_sens = {}
    for bg_l, ctx_b in [("B2", ctx_nom), ("Bp20", ctx_bp20_s3)]:
        c0_m_b, _ = optimize_c0_two_stage(
            lambda c: ctx_b.fit_signal_profile(fw_b3.eval_lineshape_fast(M_fb3, M0_fb3, H_fb3, C0=c, C1=c1_b3))[0],
            c0_b3_init, 2.0
        )
        beta_sens[bg_l] = {}
        for bmode in ["near_I0_m15_m05", "free_all"]:
            Zs_b, nlls_b = [], []
            for lz in lamZ_b3:
                g0v = 0.0 if lz == 0.0 else math.sqrt(lz) * d0_hz
                c0c = c0_m_b + (g0v * g0v) / d0_hz
                if bmode == "near_I0_m15_m05":
                    def _fb(x):
                        c, b = x
                        if abs(c - c0c) > 2.5 or not (-1.5 <= b <= -0.5):
                            return 1e12
                        return ctx_b.fit_signal_profile(fw_b3.eval_lineshape_fast(M_fb3, M0_fb3, H_fb3, C0=c, C1=c1_b3, g0=g0v, m4q=m4q_hz, P1=1.0, P2=b))[0]
                    bl = (1e18, None)
                    for b0 in [-1.45, -1.0, -0.55]:
                        r = optimize.minimize(_fb, [c0c, b0], method="Nelder-Mead", options={"maxiter": 110})
                        if r.fun < bl[0]:
                            bl = (r.fun, r.x)
                    c0b, nv = float(bl[1][0]), float(bl[0])
                else:
                    def _fb(x):
                        c, phi = x
                        if abs(c - c0c) > 2.5 or not (-0.5 * math.pi <= phi <= 0.5 * math.pi):
                            return 1e12
                        return ctx_b.fit_signal_profile(fw_b3.eval_lineshape_fast(M_fb3, M0_fb3, H_fb3, C0=c, C1=c1_b3, g0=g0v, m4q=m4q_hz, P1=math.cos(phi), P2=math.sin(phi)))[0]
                    bl = (1e18, None)
                    for ph0 in [-1.3, -0.78, 1.15, 1.45]:
                        r = optimize.minimize(_fb, [c0c, ph0], method="Nelder-Mead", options={"maxiter": 110})
                        if r.fun < bl[0]:
                            bl = (r.fun, r.x)
                    c0b, nv = float(bl[1][0]), float(bl[0])
                mpv, _ = sol_b3.find_pole(c0b, C1=c1_b3, g0=g0v, m4q=m4q_hz, init_dE=-350e-6, init_im=-15e-6)
                Zs_b.append(float(sol_b3.pole_structure_and_compositeness(mpv, c0b, C1=c1_b3, g0=g0v, m4q=m4q_hz)["Z_bare"].real))
                nlls_b.append(nv)
            mn = min(nlls_b)
            d2 = np.array([2.0 * sW_glob * (v - mn) for v in nlls_b])
            im = int(np.argmin(d2))
            xt, yt = [d2[im]], [Zs_b[im]]
            for k in range(im + 1, len(d2)):
                if d2[k] > xt[-1] + 1e-12:
                    xt.append(d2[k]); yt.append(Zs_b[k])
            p_b = interpolate.PchipInterpolator(np.array(xt), np.array(yt))
            beta_sens[bg_l][bmode] = {
                "Z_bare_90CL": float(p_b(2.7055)),
                "Z_bare_95CL": float(p_b(3.8415)),
                "d2_sW_at_lam20000": float(d2[-1]),
                "sigma_at_lam20000": float(math.sqrt(max(float(d2[-1]), 0.0))),
                "Z_at_lam20000": float(Zs_b[-1]),
            }
            print(f"  [{bg_l:4s}] {bmode:16s}: 90%CL Z<{float(p_b(2.7055)):.3f}, 95%CL Z<{float(p_b(3.8415)):.3f} | d2@Z={Zs_b[-1]:.3f}: {d2[-1]:.2f} ({math.sqrt(max(float(d2[-1]),0)):.2f}s)")
    results["scheme3_beta_sensitivity"] = beta_sens

    # Section 4B: Smooth C_2 (p^2 + p'^2) derivative contact counterterm check (no explicit CDD pole)
    print("\n=== [4B] SMOOTH C_2(p^2 + p'^2) RANGE COUNTERTERM CHECK ===")
    c2_rows = []
    for c2_val in [-20.0, -10.0, -5.0, 0.0, 5.0, 10.0, 20.0, 40.0]:
        c0_g = nom_scan["mol_baseline"]["C0"] - 0.175 * c2_val
        c0_c2, _ = optimize_c0_two_stage(
            lambda c0: ctx_nom.fit_signal_profile(fw_s3.eval_lineshape_fast(M_f3, M0_f3, H_f3, C0=c0, C1=c1_lat_s3, C2=c2_val))[0],
            c0_g, 2.0
        )
        y_c2 = fw_s3.eval_lineshape_fast(M_f3, M0_f3, H_f3, C0=c0_c2, C1=c1_lat_s3, C2=c2_val)
        nll_c2, chi2_57_c2, _ = ctx_nom.fit_signal_profile(y_c2)
        mp_c2, _ = sol_s3.find_pole(c0_c2, C1=c1_lat_s3, C2=c2_val)
        st_c2 = sol_s3.pole_structure_and_compositeness(mp_c2, c0_c2, C1=c1_lat_s3, C2=c2_val)
        ere_c2 = sol_s3.extract_ere_and_rshort(c0_c2, C1=c1_lat_s3, C2=c2_val, pole_struct=st_c2)
        d2_c2 = 2.0 * (nll_c2 - nom_scan["mol_baseline"]["nll_w"]) * sW_glob
        c2_rows.append({
            "C2_GeV_m4": c2_val, "C0_GeV_m2": c0_c2, "d2nll_sW": d2_c2, "chi2_57": chi2_57_c2,
            "dE_keV": st_c2["dE_keV"], "Gamma_keV": st_c2["Gamma_keV"],
            "X_mol": st_c2["X_mol"].real, "r0_fm": ere_c2["r0_tot_fm"],
            "r_short_fm": ere_c2["r0_tot_fm"] - nom_scan["mol_baseline"]["r0_fm"],
        })
        print(f"  C2={c2_val:+5.1f} GeV^-4: C0={c0_c2:+6.2f}, dE={st_c2['dE_keV']:.1f} keV, Gam={st_c2['Gamma_keV']:.1f} keV, r0={ere_c2['r0_tot_fm']:.2f} fm (dr={ere_c2['r0_tot_fm']-nom_scan['mol_baseline']['r0_fm']:+.2f} fm), d2_sW={d2_c2:+.3f}")
    results["C2_derivative_range_scan"] = c2_rows

    # ==========================================================================
    # SECTION 5: FULL SYSTEMATICS MATRIX (CUTOFF, REGULATOR, RES, BG, I=1, m4q, c4)
    # ==========================================================================
    print("\n=== [5] FULL SYSTEMATICS MATRIX ===")
    syst_specs = [
        ("Nominal (Lam=0.5 sharp, dm4q=50)",  dict(Lambda=0.5, reg="sharp",    res_scale=1.05, bg_order=2, a1_fm=-0.5, include_ope=True,  include_D=True,  delta_m4q_mev=50.0,  free_c4=False, N_gl=64)),
        ("Cutoff Lam=0.7 sharp",              dict(Lambda=0.7, reg="sharp",    res_scale=1.05, bg_order=2, a1_fm=-0.5, include_ope=True,  include_D=True,  delta_m4q_mev=50.0,  free_c4=False, N_gl=64)),
        ("Cutoff Lam=1.0 sharp",              dict(Lambda=1.0, reg="sharp",    res_scale=1.05, bg_order=2, a1_fm=-0.5, include_ope=True,  include_D=True,  delta_m4q_mev=50.0,  free_c4=False, N_gl=64)),
        ("Cutoff Lam=1.5 sharp",              dict(Lambda=1.5, reg="sharp",    res_scale=1.05, bg_order=2, a1_fm=-0.5, include_ope=True,  include_D=True,  delta_m4q_mev=50.0,  free_c4=False, N_gl=64)),
        ("Regulator Gaussian Lam=0.5",        dict(Lambda=0.5, reg="gaussian", res_scale=1.05, bg_order=2, a1_fm=-0.5, include_ope=True,  include_D=True,  delta_m4q_mev=50.0,  free_c4=False, N_gl=64)),
        ("Regulator Gaussian Lam=0.7",        dict(Lambda=0.7, reg="gaussian", res_scale=1.05, bg_order=2, a1_fm=-0.5, include_ope=True,  include_D=True,  delta_m4q_mev=50.0,  free_c4=False, N_gl=64)),
        ("Regulator Gaussian Lam=1.0",        dict(Lambda=1.0, reg="gaussian", res_scale=1.05, bg_order=2, a1_fm=-0.5, include_ope=True,  include_D=True,  delta_m4q_mev=50.0,  free_c4=False, N_gl=64)),
        ("Regulator Dipole Lam=0.7",          dict(Lambda=0.7, reg="dipole",   res_scale=1.05, bg_order=2, a1_fm=-0.5, include_ope=True,  include_D=True,  delta_m4q_mev=50.0,  free_c4=False, N_gl=64)),
        ("Regulator Dipole Lam=1.0",          dict(Lambda=1.0, reg="dipole",   res_scale=1.05, bg_order=2, a1_fm=-0.5, include_ope=True,  include_D=True,  delta_m4q_mev=50.0,  free_c4=False, N_gl=64)),
        ("Resolution scale 1.00",             dict(Lambda=0.5, reg="sharp",    res_scale=1.00, bg_order=2, a1_fm=-0.5, include_ope=True,  include_D=True,  delta_m4q_mev=50.0,  free_c4=False, N_gl=64)),
        ("Resolution scale 1.10",             dict(Lambda=0.5, reg="sharp",    res_scale=1.10, bg_order=2, a1_fm=-0.5, include_ope=True,  include_D=True,  delta_m4q_mev=50.0,  free_c4=False, N_gl=64)),
        ("Background order n=1",              dict(Lambda=0.5, reg="sharp",    res_scale=1.05, bg_order=1, bg3_order=-1, a1_fm=-0.5, include_ope=True,  include_D=True,  delta_m4q_mev=50.0,  free_c4=False, N_gl=64)),
        ("Background order n=3",              dict(Lambda=0.5, reg="sharp",    res_scale=1.05, bg_order=3, bg3_order=-1, a1_fm=-0.5, include_ope=True,  include_D=True,  delta_m4q_mev=50.0,  free_c4=False, N_gl=64)),
        ("Background B'_20 (+3-body Phi)",    dict(Lambda=0.5, reg="sharp",    res_scale=1.05, bg_order=2, bg3_order=0,  a1_fm=-0.5, include_ope=True,  include_D=True,  delta_m4q_mev=50.0,  free_c4=False, N_gl=64)),
        ("Background B'_21 (+3-body Phi*P1)", dict(Lambda=0.5, reg="sharp",    res_scale=1.05, bg_order=2, bg3_order=1,  a1_fm=-0.5, include_ope=True,  include_D=True,  delta_m4q_mev=50.0,  free_c4=False, N_gl=64)),
        ("Lattice I=1 a0=0.0 fm",             dict(Lambda=0.5, reg="sharp",    res_scale=1.05, bg_order=2, a1_fm=0.0,  include_ope=True,  include_D=True,  delta_m4q_mev=50.0,  free_c4=False, N_gl=64)),
        ("Lattice I=1 a0=-1.0 fm",            dict(Lambda=0.5, reg="sharp",    res_scale=1.05, bg_order=2, a1_fm=-1.0, include_ope=True,  include_D=True,  delta_m4q_mev=50.0,  free_c4=False, N_gl=64)),
        ("Bare mass dm4q=+5 MeV",             dict(Lambda=0.5, reg="sharp",    res_scale=1.05, bg_order=2, a1_fm=-0.5, include_ope=True,  include_D=True,  delta_m4q_mev=5.0,   free_c4=False, N_gl=64)),
        ("Bare mass dm4q=+20 MeV",            dict(Lambda=0.5, reg="sharp",    res_scale=1.05, bg_order=2, a1_fm=-0.5, include_ope=True,  include_D=True,  delta_m4q_mev=20.0,  free_c4=False, N_gl=64)),
        ("Bare mass dm4q=+200 MeV",           dict(Lambda=0.5, reg="sharp",    res_scale=1.05, bg_order=2, a1_fm=-0.5, include_ope=True,  include_D=True,  delta_m4q_mev=200.0, free_c4=False, N_gl=64)),
        ("Direct compact source (c4 free)",   dict(Lambda=0.5, reg="sharp",    res_scale=1.05, bg_order=2, a1_fm=-0.5, include_ope=True,  include_D=True,  delta_m4q_mev=50.0,  free_c4=True,  N_gl=64)),
        ("S-wave OPE only (no D-wave)",       dict(Lambda=0.5, reg="sharp",    res_scale=1.05, bg_order=2, a1_fm=-0.5, include_ope=True,  include_D=False, delta_m4q_mev=50.0,  free_c4=False, N_gl=64)),
        ("No OPE (Scheme II 3-body)",         dict(Lambda=0.5, reg="sharp",    res_scale=1.05, bg_order=2, a1_fm=-0.5, include_ope=False, include_D=False, delta_m4q_mev=50.0,  free_c4=False, N_gl=64)),
    ]
    syst_results = []
    for label, kw in syst_specs:
        sr = run_profile_scan(**kw, detailed=False)
        sr["label"] = label
        b90 = sr["bounds"]["sPlot_scaled"]["90CL"]
        b95 = sr["bounds"]["sPlot_scaled"]["95CL"]
        mb = sr["mol_baseline"]
        print(f"  {label:34s} | r0_mol={mb['r0_fm']:5.2f} | 90%CL: Z_bare<{b90['Z_bare_max']:.3f}, Z_BH<{b90['Z_BH_1MeV_max']:.3f}, Z_W_sub<{b90['Z_W_sub_max']:.3f}, -r_sh<{b90['neg_r_short_max_fm']:4.2f} | 95%CL: Z_bare<{b95['Z_bare_max']:.3f}")
        syst_results.append(sr)
    results["systematics_matrix"] = syst_results

    out_path = os.path.join(SCRIPT_DIR, "results_summary.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nALL DONE in {time.time() - t_start:.2f} s! Saved {out_path}")


if __name__ == "__main__":
    run_all()

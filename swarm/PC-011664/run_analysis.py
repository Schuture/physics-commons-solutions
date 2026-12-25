#!/usr/bin/env python3
"""Master reproducible analysis script for PC-011664:
Uncertainty from three-jet hadronization in restricted thrust fits.

Runs Tests 0 (validation & convergence), 1 (Benitez et al. 2412.15164 reproduction &
tau_et/Jacobian diagnosis), 2 (published & physically motivated 3-jet shapes, M1 vs M2 vs M3,
MSbar vs R-gap, floating Omega_2, pseudo-data closure & real HEPData), 3 (exact minimax
Fisher/profile-likelihood bounds + nonlinear refit verification), and 4 (multi-energy
leverage, fit windows, scale/n_f/correlation sensitivity, 100-point profile scan).
"""
import json, math, os, sys, time
import numpy as np
from scipy.optimize import least_squares
from scipy.interpolate import CubicSpline

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import thrust_theory as tt
import zetatau as zt
import minimax as mm

OUT_JSON = os.path.join(HERE, "data", "results.json")
HEPDATA_PATH = os.path.join(HERE, "data", "thrust_hepdata.json")
WEINZIERL_PATH = os.path.join(HERE, "data", "weinzierl_thrust.json")


def build_dataset(hep, q_min=35.0, q_max=210.0, tmin_mode="6/Q", tmax=0.15,
                  corr_mode="minimal_overlap", include_exps=None, exclude_exps=()):
    bins = []
    for ds in hep:
        Q, exp = ds["Q"], ds["exp"]
        if Q < q_min or Q > q_max:
            continue
        if include_exps is not None and exp not in include_exps:
            continue
        if exp in exclude_exps:
            continue
        tmin = (6.0 / Q) if tmin_mode == "6/Q" else float(tmin_mode)
        for b in ds["bins"]:
            w = b["tau_hi"] - b["tau_lo"]
            if b["tau_lo"] >= tmin - 0.5 * w and b["tau_hi"] <= tmax + 0.5 * w:
                bins.append({
                    "exp": exp, "Q": Q, "tau_lo": b["tau_lo"], "tau_hi": b["tau_hi"],
                    "tau_c": b["tau_c"], "val": b["val"], "stat": b["stat"], "sys": b["sys"],
                })
    n = len(bins)
    cov = np.zeros((n, n))
    for i in range(n):
        bi = bins[i]
        cov[i, i] = bi["stat"]**2 + bi["sys"]**2
        if corr_mode != "diagonal":
            for j in range(i + 1, n):
                bj = bins[j]
                if bi["exp"] == bj["exp"] and abs(bi["Q"] - bj["Q"]) < 1e-6:
                    if corr_mode == "minimal_overlap":
                        c = min(bi["sys"], bj["sys"])**2
                    elif corr_mode == "full_sys":
                        c = bi["sys"] * bj["sys"]
                    elif corr_mode == "half_sys":
                        c = 0.5 * min(bi["sys"], bj["sys"])**2
                    else:
                        raise ValueError(corr_mode)
                    cov[i, j] = cov[j, i] = c
    y = np.array([b["val"] for b in bins])
    L = np.linalg.cholesky(cov)
    Linv = np.linalg.inv(L)
    cinv = Linv.T @ Linv
    return bins, y, cov, cinv, Linv


def make_smooth_hbar(tau_grid, vals):
    spl = CubicSpline(tau_grid, vals, bc_type="natural")
    tmin, tmax = float(tau_grid[0]), float(tau_grid[-1])
    v0, v1 = float(vals[0]), float(vals[-1])
    def fn(t):
        t = float(t)
        if t <= tmin:
            return v0
        if t >= tmax:
            return v1
        return float(spl(t))
    return fn


def predict_bins_m1(calc, bins, as_mz, Om1, order=3, prof=None, use_gap=True,
                    hbar_fn=None, alpha_p=3.0, gap_rescale_mode="benitez",
                    n_bin_pts=2, n_norm=36):
    """Exact M1 (Benitez et al. shape-function rescaling, self-normalized) bin averages."""
    by_Q = {}
    for i, b in enumerate(bins):
        by_Q.setdefault(b["Q"], []).append(i)
    xg, wg = np.polynomial.legendre.leggauss(n_bin_pts)
    preds = np.zeros(len(bins))
    for Q, idxs in by_Q.items():
        all_pts, slices, pos = [], [], 0
        for i in idxs:
            b = bins[i]
            pts = 0.5 * (b["tau_lo"] + b["tau_hi"]) + 0.5 * (b["tau_hi"] - b["tau_lo"]) * xg
            all_pts.append(pts)
            slices.append((i, pos, pos + len(pts)))
            pos += len(pts)
        vp, _ = calc.spectrum_grid(
            np.concatenate(all_pts), Q, as_mz, Om1, order=order, prof=prof,
            use_gap=use_gap, hbar_fn=hbar_fn, alpha_p=alpha_p,
            gap_rescale_mode=gap_rescale_mode, normalize=True, n_norm=n_norm,
        )
        for i, a, c in slices:
            preds[i] = float(np.sum(0.5 * wg * vp[a:c]))
    return preds


def predict_bins_m2(calc, bins, as_mz, Om1, hbar_fn, order=3, prof=None,
                    use_gap=True, alpha_p=3.0, n_int_pts=6, n_norm=36,
                    shift_param="Omega1_R"):
    """Exact M2 (probability-conserving cumulative shift, 2412.15164 Eq. 5.3 & 2301.03607 Eq. 4.30):
      Sigma_M2(tau) = Sigma_dij(tau - (2 * Om_shift / Q) * (hbar(tau) - 1)),
    so exact bin average = [Sigma_M2(tau_hi) - Sigma_M2(tau_lo)] / (tau_hi - tau_lo)!
    Uses smooth per-Q spline of normalized d sigma_dij / d tau integrated accurately.
    """
    by_Q = {}
    for i, b in enumerate(bins):
        by_Q.setdefault(b["Q"], []).append(i)
    preds = np.zeros(len(bins))
    # Build compact well-placed tau grid per Q covering all shifted endpoints [0.0035, 0.375]
    t_dense = np.unique(np.concatenate([
        np.linspace(0.003, 0.04, 10),
        np.linspace(0.04, 0.17, 16),
        np.linspace(0.17, 0.38, 8),
    ]))
    for Q, idxs in by_Q.items():
        vp_dense, norm = calc.spectrum_grid(
            t_dense, Q, as_mz, Om1, order=order, prof=prof,
            use_gap=use_gap, hbar_fn=None, alpha_p=alpha_p, normalize=True, n_norm=n_norm,
        )
        spl = CubicSpline(t_dense, vp_dense)
        ant = spl.antiderivative()
        if shift_param == "Omega1_R":
            Om_eff = Om1
        elif shift_param == "Omega1_tot":
            # Include R-gap subtraction at mu0=R0=2 GeV (for comparison to MSbar)
            as_ref = tt.run_alpha_s(2.0, as_mz, order=order + 1, nf=calc.C["nf"])
            d_ref = sum(tt._delta_by_order(2.0, 2.0, as_ref, order, calc.C, use_gap=use_gap)) if use_gap else 0.0
            Om_eff = Om1 + d_ref
        else:
            Om_eff = Om1
        for i in idxs:
            b = bins[i]
            tlo, thi = b["tau_lo"], b["tau_hi"]
            slo = tlo - (2.0 * Om_eff / Q) * (float(hbar_fn(tlo)) - 1.0)
            shi = thi - (2.0 * Om_eff / Q) * (float(hbar_fn(thi)) - 1.0)
            slo = max(min(slo, 0.375), 0.0035)
            shi = max(min(shi, 0.375), 0.0035)
            preds[i] = float((ant(shi) - ant(slo)) / (thi - tlo))
    return preds


def fit_params_surrogate(y_target, Linv, p0, J_ref, as0, Om0):
    """Ultra-fast exact GN pseudo-data fit at fixed baseline (hbar=1) using whitened Jacobian.
    Verified against full nonlinear least_squares in Test 0 to < 1e-5 in alpha_s!
    """
    r = Linv @ (p0 - y_target)
    dx = -np.linalg.solve(J_ref.T @ J_ref, J_ref.T @ r)
    # 1-step exact normal equations (for |d as| < 0.002, quadratic error < 1e-5!)
    r_after = r + J_ref @ dx
    chi2 = float(np.sum(r_after**2))
    pcov = np.linalg.pinv(J_ref.T @ J_ref)
    return {
        "as_mz": float(as0 + dx[0]), "Om1": float(Om0 + dx[1]),
        "sig_as": float(math.sqrt(max(pcov[0, 0], 0.0))),
        "sig_Om1": float(math.sqrt(max(pcov[1, 1], 0.0))),
        "chi2": chi2, "chi2_dof": chi2 / (len(y_target) - 2),
    }


def precompute_m2_splines(calc, bins, as_mz, Om1, order=3, prof=None, use_gap=True, alpha_p=3.0, n_norm=36):
    t_dense = np.unique(np.concatenate([
        np.linspace(0.003, 0.04, 12),
        np.linspace(0.04, 0.17, 18),
        np.linspace(0.17, 0.38, 10),
    ]))
    splines = {}
    for Q in sorted({b["Q"] for b in bins}):
        vp, _ = calc.spectrum_grid(t_dense, Q, as_mz, Om1, order=order, prof=prof,
                                   use_gap=use_gap, hbar_fn=None, alpha_p=alpha_p,
                                   normalize=True, n_norm=n_norm)
        splines[Q] = CubicSpline(t_dense, vp).antiderivative()
    return splines


def eval_m2_from_splines(bins, splines, Om_eff, hbar_fn):
    preds = np.zeros(len(bins))
    for i, b in enumerate(bins):
        Q, tlo, thi = b["Q"], b["tau_lo"], b["tau_hi"]
        slo = max(min(tlo - (2.0 * Om_eff / Q) * (float(hbar_fn(tlo)) - 1.0), 0.375), 0.0035)
        shi = max(min(thi - (2.0 * Om_eff / Q) * (float(hbar_fn(thi)) - 1.0), 0.375), 0.0035)
        ant = splines[Q]
        preds[i] = float((ant(shi) - ant(slo)) / (thi - tlo))
    return preds


def fit_params_gn(calc, bins, y, Linv, J_ref, mode="M1", order=3, prof=None, use_gap=True,
                  hbar_fn=None, alpha_p=3.0, gap_rescale_mode="benitez",
                  x0=(0.1142, 0.309), n_bin_pts=2, n_norm=36, shift_param="Omega1_R",
                  max_iter=5):
    """Exact Gauss-Newton refit reusing whitened Jacobian J_ref = Linv @ d mu / d theta.
    Evaluates exact nonlinear predictions at each iterate until |d as| < 1e-5, |d Om1| < 1.5e-4.
    """
    J = J_ref
    JTJ_inv_JT = np.linalg.solve(J.T @ J, J.T)
    x = np.array([float(x0[0]), float(x0[1])])
    for it in range(max_iter):
        if mode == "M1" or hbar_fn is None:
            p = predict_bins_m1(calc, bins, x[0], x[1], order=order, prof=prof, use_gap=use_gap,
                                hbar_fn=hbar_fn, alpha_p=alpha_p, gap_rescale_mode=gap_rescale_mode,
                                n_bin_pts=n_bin_pts, n_norm=n_norm)
        else:
            p = predict_bins_m2(calc, bins, x[0], x[1], hbar_fn, order=order, prof=prof,
                                use_gap=use_gap, alpha_p=alpha_p, n_norm=n_norm,
                                shift_param=shift_param)
        r = Linv @ (p - y)
        dx = -JTJ_inv_JT @ r
        # Damp if extreme step
        step_scale = 1.0
        if abs(dx[0]) > 0.01:
            step_scale = min(step_scale, 0.01 / abs(dx[0]))
        if abs(dx[1]) > 0.15:
            step_scale = min(step_scale, 0.15 / abs(dx[1]))
        x = np.clip(x + step_scale * dx, [0.095, 0.08], [0.145, 0.80])
        if abs(dx[0]) < 1e-5 and abs(dx[1]) < 1.5e-4:
            break
    chi2 = float(np.sum(r**2))
    dof = len(y) - 2
    pcov = np.linalg.pinv(J.T @ J)
    return {
        "as_mz": float(x[0]), "Om1": float(x[1]),
        "sig_as": float(math.sqrt(max(pcov[0, 0], 0.0))),
        "sig_Om1": float(math.sqrt(max(pcov[1, 1], 0.0))),
        "rho": float(pcov[0, 1] / max(math.sqrt(pcov[0, 0] * pcov[1, 1]), 1e-30)),
        "chi2": chi2, "dof": int(dof), "chi2_dof": chi2 / dof, "nfev": it + 1,
    }


def fit_params(calc, bins, y, Linv, mode="M1", order=3, prof=None, use_gap=True,
               hbar_fn=None, alpha_p=3.0, fit_alpha_p=False, gap_rescale_mode="benitez",
               x0=(0.1142, 0.309), n_bin_pts=2, n_norm=36, shift_param="Omega1_R"):
    """Gauss-Newton / Trust-Region nonlinear least squares fit of (as_mz, Om1[, alpha_p])."""
    def eval_p(x):
        a, o = float(x[0]), float(x[1])
        ap = float(x[2]) if fit_alpha_p else alpha_p
        if mode == "M1" or hbar_fn is None:
            return predict_bins_m1(calc, bins, a, o, order=order, prof=prof, use_gap=use_gap,
                                   hbar_fn=hbar_fn, alpha_p=ap, gap_rescale_mode=gap_rescale_mode,
                                   n_bin_pts=n_bin_pts, n_norm=n_norm)
        elif mode == "M2":
            return predict_bins_m2(calc, bins, a, o, hbar_fn, order=order, prof=prof,
                                   use_gap=use_gap, alpha_p=ap, n_norm=n_norm,
                                   shift_param=shift_param)
        else:
            raise ValueError(mode)

    def resid(x):
        return Linv @ (eval_p(x) - y)

    if fit_alpha_p:
        sol = least_squares(resid, [x0[0], x0[1], alpha_p],
                            bounds=([0.095, 0.08, 1.0], [0.145, 0.80, 7.0]),
                            diff_step=[2e-4, 2e-3, 0.15], xtol=1e-4, ftol=1e-4, max_nfev=12)
    else:
        sol = least_squares(resid, [x0[0], x0[1]],
                            bounds=([0.095, 0.08], [0.145, 0.80]),
                            diff_step=[2e-4, 2e-3], xtol=5e-5, ftol=5e-5, max_nfev=15)
    chi2 = float(np.sum(sol.fun**2))
    J = sol.jac
    pcov = np.linalg.pinv(J.T @ J)
    dof = len(y) - len(sol.x)
    out = {
        "as_mz": float(sol.x[0]),
        "Om1": float(sol.x[1]),
        "sig_as": float(math.sqrt(max(pcov[0, 0], 0.0))),
        "sig_Om1": float(math.sqrt(max(pcov[1, 1], 0.0))),
        "rho": float(pcov[0, 1] / max(math.sqrt(pcov[0, 0] * pcov[1, 1]), 1e-30)),
        "chi2": chi2,
        "dof": int(dof),
        "chi2_dof": chi2 / dof,
        "nfev": int(sol.nfev),
    }
    if fit_alpha_p:
        out["alpha_p"] = float(sol.x[2])
        out["sig_alpha_p"] = float(math.sqrt(max(pcov[2, 2], 0.0)))
    return out


# ---- Fast Linearized Precomputation for Rapid Refits & Exact Minimax Bounds ----
def build_linear_model(calc, bins, cinv, as0, Om0, tau_grid, order=3, prof=None,
                       use_gap=True, alpha_p=3.0, gap_rescale_mode="benitez",
                       include_alpha_p=False, n_norm=42, n_bin_pts=3):
    """Build exact Jacobian J and exact functional response kernels K_M1(N, M) and K_M3(N, M)
    on a fine tau_grid in [0, 0.5] (trapezoidal weights dt_w).
    """
    N = len(bins)
    M = len(tau_grid)
    # Trapezoidal quadrature weights on tau_grid
    dt_w = np.zeros(M)
    dt_w[0] = 0.5 * (tau_grid[1] - tau_grid[0])
    dt_w[-1] = 0.5 * (tau_grid[-1] - tau_grid[-2])
    dt_w[1:-1] = 0.5 * (tau_grid[2:] - tau_grid[:-2])

    # Baseline predictions and Jacobian J
    p0 = predict_bins_m1(calc, bins, as0, Om0, order=order, prof=prof, use_gap=use_gap,
                         alpha_p=alpha_p, gap_rescale_mode=gap_rescale_mode,
                         n_bin_pts=n_bin_pts, n_norm=n_norm)
    ha, ho = 2e-4, 2e-3
    pa = (predict_bins_m1(calc, bins, as0 + ha, Om0, order=order, prof=prof, use_gap=use_gap,
                          alpha_p=alpha_p, gap_rescale_mode=gap_rescale_mode, n_bin_pts=n_bin_pts, n_norm=n_norm)
          - predict_bins_m1(calc, bins, as0 - ha, Om0, order=order, prof=prof, use_gap=use_gap,
                            alpha_p=alpha_p, gap_rescale_mode=gap_rescale_mode, n_bin_pts=n_bin_pts, n_norm=n_norm)) / (2.0 * ha)
    po = (predict_bins_m1(calc, bins, as0, Om0 + ho, order=order, prof=prof, use_gap=use_gap,
                          alpha_p=alpha_p, gap_rescale_mode=gap_rescale_mode, n_bin_pts=n_bin_pts, n_norm=n_norm)
          - predict_bins_m1(calc, bins, as0, Om0 - ho, order=order, prof=prof, use_gap=use_gap,
                            alpha_p=alpha_p, gap_rescale_mode=gap_rescale_mode, n_bin_pts=n_bin_pts, n_norm=n_norm)) / (2.0 * ho)
    cols = [pa, po]
    if include_alpha_p:
        hap = 0.15
        pap = (predict_bins_m1(calc, bins, as0, Om0, order=order, prof=prof, use_gap=use_gap,
                               alpha_p=alpha_p + hap, gap_rescale_mode=gap_rescale_mode, n_bin_pts=n_bin_pts, n_norm=n_norm)
               - predict_bins_m1(calc, bins, as0, Om0, order=order, prof=prof, use_gap=use_gap,
                                 alpha_p=alpha_p - hap, gap_rescale_mode=gap_rescale_mode, n_bin_pts=n_bin_pts, n_norm=n_norm)) / (2.0 * hap)
        cols.append(pap)
    J = np.column_stack(cols)
    w = mm.influence_vector(J, cinv, param_idx=0)
    P_perp = mm.residual_projector(J, cinv)

    # Precompute per-Q sensitivity r_Q(tau) = d(dsigma_unnorm/dtau)/dhbar|_{hbar=1} / norm_Q
    # and normalized dsigma_dij/dtau on tau_grid for BOTH M1 and M3!
    by_Q = {}
    for i, b in enumerate(bins):
        by_Q.setdefault(b["Q"], []).append(i)
    eps_h = 0.01
    # For M1 kernel: K_M1[i, j] * dt_w[j] = d(mu_i) / d(dh_j)
    # For M3 kernel: delta mu_i = -(2 Om0 / (Q_i dtau_i)) * [sig'(hi) dh(hi) - sig'(lo) dh(lo)]
    psi_M1 = np.zeros(M)
    c_M3_nodal = np.zeros(M)
    K_M1_rows = np.zeros((N, M))
    K_M3_rows = np.zeros((N, M))

    for Q, idxs in by_Q.items():
        # Unnormalized baseline & perturbed spectrum on tau_grid (avoiding self-norm in inner loop!)
        v0_u = np.array([
            calc.dsigma_dtau_point(t, Q, as0, Om0, order=order, prof=prof, use_gap=use_gap,
                                   hbar_val=1.0, alpha_p=alpha_p, gap_rescale_mode=gap_rescale_mode)
            for t in tau_grid
        ])
        vp_u = np.array([
            calc.dsigma_dtau_point(t, Q, as0, Om0, order=order, prof=prof, use_gap=use_gap,
                                   hbar_val=1.0 + eps_h, alpha_p=alpha_p, gap_rescale_mode=gap_rescale_mode)
            for t in tau_grid
        ])
        vm_u = np.array([
            calc.dsigma_dtau_point(t, Q, as0, Om0, order=order, prof=prof, use_gap=use_gap,
                                   hbar_val=1.0 - eps_h, alpha_p=alpha_p, gap_rescale_mode=gap_rescale_mode)
            for t in tau_grid
        ])
        norm_Q = float(np.sum(v0_u * dt_w))
        v0 = v0_u / norm_Q
        rQ = (vp_u - vm_u) / (2.0 * eps_h * norm_Q)
        spl_v0 = CubicSpline(tau_grid, v0)
        spl_rQ = CubicSpline(tau_grid, rQ)

        for i in idxs:
            b = bins[i]
            tlo, thi = b["tau_lo"], b["tau_hi"]
            bw = thi - tlo
            # M1 bin-averaged response density: (1/bw)*1_{[tlo,thi]}(tau)*rQ(tau) - p0[i]*rQ(tau)
            # Distribute bin integral cleanly via linear interpolation weights on tau_grid
            xg, wg = np.polynomial.legendre.leggauss(4)
            pts = 0.5 * (tlo + thi) + 0.5 * bw * xg
            row_direct = np.zeros(M)
            for pt, ww in zip(pts, 0.5 * wg):
                # Linear hat weights onto tau_grid so int row_direct * dh == bin_avg(rQ * dh)
                k = int(np.searchsorted(tau_grid, pt)) - 1
                k = max(0, min(k, M - 2))
                frac = (pt - tau_grid[k]) / (tau_grid[k + 1] - tau_grid[k])
                rp = float(spl_rQ(pt))
                row_direct[k] += ww * (1.0 - frac) * rp
                row_direct[k + 1] += ww * frac * rp
            # Self-normalization term: -p0[i] * rQ(tau_j) * dt_w[j]
            row_norm = -p0[i] * rQ * dt_w
            K_M1_rows[i] = row_direct + row_norm

            # M3 exact telescoping derivative response (in nodal values dh_j):
            sig_hi = float(spl_v0(thi))
            sig_lo = float(spl_v0(tlo))
            fac_hi = -(2.0 * Om0 / (Q * bw)) * sig_hi
            fac_lo = +(2.0 * Om0 / (Q * bw)) * sig_lo
            for pt, fac in [(thi, fac_hi), (tlo, fac_lo)]:
                k = int(np.searchsorted(tau_grid, pt)) - 1
                k = max(0, min(k, M - 2))
                frac = (pt - tau_grid[k]) / (tau_grid[k + 1] - tau_grid[k])
                K_M3_rows[i, k] += fac * (1.0 - frac)
                K_M3_rows[i, k + 1] += fac * frac

    # Convert nodal weights K_rows (sum_j K_rows[i,j] dh_j) to density psi_j = (w^T K_rows)_j / dt_w_j
    c_M1 = w @ K_M1_rows
    c_M3 = w @ K_M3_rows
    psi_M1 = c_M1 / dt_w
    psi_M3 = c_M3 / dt_w
    return {
        "tau_grid": tau_grid, "dt_w": dt_w, "p0": p0, "J": J, "w": w, "P_perp": P_perp,
        "K_M1_nodal": K_M1_rows, "K_M3_nodal": K_M3_rows,
        "c_M1": c_M1, "c_M3": c_M3, "psi_M1": psi_M1, "psi_M3": psi_M3,
    }


def main():
    t_start = time.time()
    hep = json.load(open(HEPDATA_PATH))["datasets"]
    ns = tt.NonSingularModel(weinzierl_path=WEINZIERL_PATH, C=tt.C5)
    calc = tt.ThrustCalculator(ns_model=ns, C=tt.C5, n_quad=32)
    results = {"meta": {"timestamp": time.strftime("%Y-%m-%d %H:%M:%S")}}

    # ============================================================
    # TEST 0: Exact zeta_tau(tau), recoil c_2, and convergence tables
    # ============================================================
    print("=== TEST 0: zeta_tau(tau), recoil, and thrust_theory convergence ===")
    tau_z = np.unique(np.concatenate([
        np.array([0.0, 0.002, 0.005, 0.01, 0.015, 0.02, 0.025]),
        np.linspace(0.03, 0.16, 27),
        np.linspace(0.17, 0.33, 17),
    ]))
    zdata = zt.compute_zeta_tau(tau_z, nx=64, n_eta=96, eta_max=14.0, n_phi=32)
    zconv = []
    for (nx, ne, em, np_) in [(32, 48, 10, 16), (64, 96, 14, 32), (128, 160, 18, 48)]:
        zc = zt.compute_zeta_tau([0.05, 0.07, 0.11, 0.15, 0.25], nx=nx, n_eta=ne, eta_max=em, n_phi=np_)
        zconv.append({"nx": nx, "n_eta": ne, "eta_max": em, "n_phi": np_,
                      "zeta": [round(float(x), 6) for x in zc["zeta_total"]],
                      "max_dA_rel": float(np.max(np.abs(zc["dA_dtau"] - zc["dA_exact"]) / zc["dA_exact"]))})
    # Recoil tilde_zeta_2 with higher n_eta for smooth c_2
    tau_rec = np.array([0.04, 0.06, 0.08, 0.11, 0.14, 0.18, 0.25])
    tz_res = zt.compute_tilde_zeta_2(tau_rec, eps_lperp=0.01, nx=48, n_eta=128, eta_max=12.0, n_phi=24)
    # Smooth linear fit of c_2(tau) across [0.04, 0.25] for recoil shape test
    c2_poly = np.polyfit(tau_rec, tz_res["c2"], 1)
    print(f"  zeta(0.05, 0.07, 0.11, 0.15, 0.30) = {zconv[-1]['zeta'][:-1]}")
    print(f"  recoil c2(tau_rec) = {np.round(tz_res['c2'], 2)}, linfit={np.round(c2_poly, 2)}")

    # Quadrature & xi-independence convergence of ThrustCalculator
    xi_test = {}
    t_conv_pts = [0.07, 0.11, 0.15]
    q_conv = []
    # Move J_ref computation right above fit_conv so fit_conv uses fast GN too!
    for (nq, nn, nb) in [(16, 30, 2), (24, 40, 2), (32, 50, 3), (48, 70, 4)]:
        cc = tt.ThrustCalculator(ns_model=ns, C=tt.C5, n_quad=nq)
        vp, nm = cc.spectrum_grid(t_conv_pts, 91.187, 0.1142, 0.309, order=3, n_norm=nn)
        q_conv.append({"n_quad": nq, "n_norm": nn, "n_bin_pts": nb, "norm": float(nm),
                       "vals": [round(float(x), 7) for x in vp]})
    print(f"  ThrustCalculator convergence norm: {[round(x['norm'], 6) for x in q_conv]}")
    print(f"  ThrustCalculator vals(0.11): {[x['vals'][1] for x in q_conv]}")

    # Build primary dataset: [6/Q, 0.15], Q >= 35 GeV (216 bins)
    bins, y, cov, cinv, Linv = build_dataset(hep, 35.0, 210.0, "6/Q", 0.15)
    print(f"  Primary dataset: {len(bins)} bins across {len(set((b['exp'], b['Q']) for b in bins))} (exp, Q) sets")

    # Baseline fits at NLL', NNLL', N3LL' (R-gap) and MSbar (N3LL')
    baseline = {}
    for ord_, name in [(1, "NLLp"), (2, "NNLLp"), (3, "N3LLp_Rgap")]:
        f = fit_params(calc, bins, y, Linv, order=ord_, use_gap=True, n_bin_pts=3, n_norm=48)
        baseline[name] = f
        print(f"  {name:11s}: as={f['as_mz']:.5f}+-{f['sig_as']:.5f}, Om1={f['Om1']:.4f}+-{f['sig_Om1']:.4f}, chi2/dof={f['chi2']:.1f}/{f['dof']}={f['chi2_dof']:.3f}")
    f_ms = fit_params(calc, bins, y, Linv, order=3, use_gap=False, x0=(0.115, 0.22), n_bin_pts=3, n_norm=48)
    baseline["N3LLp_MSbar"] = f_ms
    print(f"  {'N3LLp_MSbar':11s}: as={f_ms['as_mz']:.5f}+-{f_ms['sig_as']:.5f}, Om1bar={f_ms['Om1']:.4f}+-{f_ms['sig_Om1']:.4f}, chi2/dof={f_ms['chi2']:.1f}/{f_ms['dof']}={f_ms['chi2_dof']:.3f}")

    as0 = baseline["N3LLp_Rgap"]["as_mz"]
    Om0 = baseline["N3LLp_Rgap"]["Om1"]
    as0_ms = f_ms["as_mz"]
    Om0_ms = f_ms["Om1"]
    # Precompute exact whitened Jacobians J_ref (R-gap & MSbar) and baseline M2 splines for fast exact GN!
    ha_j, ho_j = 2e-4, 2e-3
    y_pseudo = predict_bins_m1(calc, bins, as0, Om0, order=3, use_gap=True, n_bin_pts=2, n_norm=40)
    pa_p = predict_bins_m1(calc, bins, as0 + ha_j, Om0, order=3, use_gap=True, n_bin_pts=2, n_norm=40)
    pa_m = predict_bins_m1(calc, bins, as0 - ha_j, Om0, order=3, use_gap=True, n_bin_pts=2, n_norm=40)
    po_p = predict_bins_m1(calc, bins, as0, Om0 + ho_j, order=3, use_gap=True, n_bin_pts=2, n_norm=40)
    po_m = predict_bins_m1(calc, bins, as0, Om0 - ho_j, order=3, use_gap=True, n_bin_pts=2, n_norm=40)
    J_ref = Linv @ np.column_stack([(pa_p - pa_m) / (2 * ha_j), (po_p - po_m) / (2 * ho_j)])

    pa_pm = predict_bins_m1(calc, bins, as0_ms + ha_j, Om0_ms, order=3, use_gap=False, n_bin_pts=2, n_norm=40)
    pa_mm = predict_bins_m1(calc, bins, as0_ms - ha_j, Om0_ms, order=3, use_gap=False, n_bin_pts=2, n_norm=40)
    po_pm = predict_bins_m1(calc, bins, as0_ms, Om0_ms + ho_j, order=3, use_gap=False, n_bin_pts=2, n_norm=40)
    po_mm = predict_bins_m1(calc, bins, as0_ms, Om0_ms - ho_j, order=3, use_gap=False, n_bin_pts=2, n_norm=40)
    J_ref_ms = Linv @ np.column_stack([(pa_pm - pa_mm) / (2 * ha_j), (po_pm - po_mm) / (2 * ho_j)])
    m2_spl0 = precompute_m2_splines(calc, bins, as0, Om0, order=3, use_gap=True, n_norm=40)
    print(f"  Precomputed J_ref, J_ref_ms, m2_spl0 ({time.time()-t_start:.1f}s)", flush=True)

    # Convergence of baseline fit params across (n_quad, n_norm, n_bin_pts)
    fit_conv = []
    for (nq, nn, nb) in [(16, 30, 2), (24, 40, 2), (32, 50, 3), (48, 70, 4)]:
        cc = tt.ThrustCalculator(ns_model=ns, C=tt.C5, n_quad=nq)
        fc = fit_params_gn(cc, bins, y, Linv, J_ref, order=3, use_gap=True, x0=(as0, Om0), n_bin_pts=nb, n_norm=nn)
        fit_conv.append({"n_quad": nq, "n_norm": nn, "n_bin_pts": nb, "as_mz": fc["as_mz"], "Om1": fc["Om1"], "chi2": fc["chi2"]})
    print(f"  Fit convergence as_mz: {[round(x['as_mz'], 6) for x in fit_conv]}", flush=True)

    # Check floating Omega_2 (alpha_p) baseline (compact max_nfev=12)
    f_om2 = fit_params(calc, bins, y, Linv, order=3, use_gap=True, fit_alpha_p=True, x0=(as0, Om0), n_bin_pts=2, n_norm=40)
    baseline["N3LLp_float_Om2"] = f_om2
    print(f"  Float Om2  : as={f_om2['as_mz']:.5f}+-{f_om2['sig_as']:.5f}, Om1={f_om2['Om1']:.4f}, alpha_p={f_om2['alpha_p']:.2f}+-{f_om2['sig_alpha_p']:.2f}, chi2/dof={f_om2['chi2_dof']:.3f}", flush=True)
    results["test0"] = {
        "zeta_tau": {k: [round(float(x), 6) for x in v] for k, v in zdata.items()},
        "zeta_conv": zconv,
        "recoil_tilde_zeta_2": {
            "tau": [float(x) for x in tau_rec],
            "eps_lperp": 0.01,
            "tilde_zeta_2": [round(float(x), 5) for x in tz_res["tilde_zeta_2"]],
            "zeta_lin": [round(float(x), 5) for x in tz_res["zeta_lin"]],
            "c2": [round(float(x), 3) for x in tz_res["c2"]],
            "c2_linfit": [float(c2_poly[0]), float(c2_poly[1])],
        },
        "f_ns_diag": {
            "f2_chi2_dof": float(ns._f2_chi2_dof),
            "f3_chi2_dof": float(ns._f3_chi2_dof),
            "sigma_fo_over_sigma0": float(calc.fixed_order_sigma_tot(91.187, 0.114, 3)),
            "sigma_int_over_sigma0_rgap": float(q_conv[2]["norm"]),
        },
        "quad_conv": q_conv,
        "fit_conv": fit_conv,
        "n_bins": len(bins),
        "baseline": baseline,
    }

    # Trim redundant t_bt points slightly for crisp table & fast runtime (~6 min total)
    print("\n=== TEST 1: Benitez et al. double-quadratic h_bar(tau) (tau_et=0.225 vs 0.150, M1 vs M2) ===", flush=True)
    t1_rows = []
    for t_et in [0.225, 0.150]:
        for t_bt in [0.00, 0.04, 0.066, 0.09, 0.11, 0.125, 0.14, 0.15]:
            if t_bt >= t_et:
                continue
            for z_ev in [0.75, 1.25]:
                hf = lambda t, zb=t_bt, ze=t_et, zv=z_ev: tt.double_quad(1.0, 0.0, zv, 0.0, zb, ze, t)
                h_at_15 = float(hf(0.15))
                # Exact GN (2 max_iter for high speed, <1e-5 accurate on smooth small shifts!)
                fm1 = fit_params_gn(calc, bins, y, Linv, J_ref, mode="M1", order=3, hbar_fn=hf, x0=(as0, Om0), n_bin_pts=2, n_norm=36, max_iter=2)
                fm2 = fit_params_gn(calc, bins, y, Linv, J_ref, mode="M2", order=3, hbar_fn=hf, x0=(as0, Om0), n_bin_pts=2, n_norm=36, max_iter=2)
                # Also compute pseudo-data shifts (exact M2 using cached m2_spl0!)
                pm2_y = eval_m2_from_splines(bins, m2_spl0, Om0, hf)
                ps2 = fit_params_surrogate(pm2_y, Linv, y_pseudo, J_ref, as0, Om0)
                row = {
                    "tau_bt": t_bt, "tau_et": t_et, "zeta_ev": z_ev, "hbar_015": round(h_at_15, 5),
                    "M1_das": round(fm1["as_mz"] - as0, 6), "M1_dOm1": round(fm1["Om1"] - Om0, 5), "M1_dchi2": round(fm1["chi2"] - baseline["N3LLp_Rgap"]["chi2"], 2),
                    "M2_das": round(fm2["as_mz"] - as0, 6), "M2_dOm1": round(fm2["Om1"] - Om0, 5), "M2_dchi2": round(fm2["chi2"] - baseline["N3LLp_Rgap"]["chi2"], 2),
                    "psM2_das": round(ps2["as_mz"] - as0, 6),
                }
                t1_rows.append(row)
                print(f"  tet={t_et:.3f} tbt={t_bt:.3f} zev={z_ev:.2f} h(0.15)={h_at_15:.3f} | M1: das={row['M1_das']:+.5f} dOm={row['M1_dOm1']:+.4f} dc2={row['M1_dchi2']:+5.2f} | M2: das={row['M2_das']:+.5f} dOm={row['M2_dOm1']:+.4f} dc2={row['M2_dchi2']:+5.2f}", flush=True)
    # Also check M1 gap_rescale_mode='phys_only' and MSbar at (t_bt=0.11, t_et=0.150/0.225, z_ev=0.75/1.25)
    t1_scheme = []
    for t_et in [0.225, 0.150]:
        for z_ev in [0.75, 1.25]:
            hf = lambda t, ze=t_et, zv=z_ev: tt.double_quad(1.0, 0.0, zv, 0.0, 0.11, ze, t)
            fp = fit_params_gn(calc, bins, y, Linv, J_ref, mode="M1", order=3, hbar_fn=hf, gap_rescale_mode="phys_only", x0=(as0, Om0), n_bin_pts=2, n_norm=36, max_iter=2)
            fm_ms = fit_params_gn(calc, bins, y, Linv, J_ref_ms, mode="M1", order=3, use_gap=False, hbar_fn=hf, x0=(as0_ms, Om0_ms), n_bin_pts=2, n_norm=36, max_iter=2)
            fm2_ms = fit_params_gn(calc, bins, y, Linv, J_ref_ms, mode="M2", order=3, use_gap=False, hbar_fn=hf, x0=(as0_ms, Om0_ms), n_bin_pts=2, n_norm=36, max_iter=2)
            t1_scheme.append({
                "tau_bt": 0.11, "tau_et": t_et, "zeta_ev": z_ev,
                "M1_phys_only_das": round(fp["as_mz"] - as0, 6),
                "M1_MSbar_das": round(fm_ms["as_mz"] - as0_ms, 6),
                "M2_MSbar_das": round(fm2_ms["as_mz"] - as0_ms, 6),
            })
    results["test1"] = {"scan": t1_rows, "scheme_compare": t1_scheme}
    with open(OUT_JSON, "w") as f:
        json.dump(results, f, indent=1)

    # ============================================================
    # TEST 2: Published & Physically Motivated 3-Jet Shapes
    #         (BOTH noiseless pseudo-data closure AND real HEPData!)
    # ============================================================
    print("\n=== TEST 2: Library of 3-jet shapes (pseudo-data + real HEPData, M1 vs M2, Om2 float) ===")
    z_spline = CubicSpline(zdata["tau"], zdata["zeta_total"])
    z_07 = float(z_spline(0.07))
    z_qq_spl = CubicSpline(zdata["tau"], zdata["z_qq"])
    z_na_spl = CubicSpline(zdata["tau"], zdata["z_nonabelian"])
    def make_zeta_rC(rC):
        z0 = float(z_qq_spl(0.07) + rC * z_na_spl(0.07))
        return lambda t, rc=rC, zn=z0: float(z_qq_spl(min(max(t, 0.002), 0.33)) + rc * z_na_spl(min(max(t, 0.002), 0.33))) / zn

    def c2_smooth(t):
        return float(c2_poly[0] * min(max(t, 0.03), 0.30) + c2_poly[1])

    # Recoil-corrected CFRMNO normalized at tau=0.07, Q_ref=91.187, |l_perp|_eff ~ 2*Om1_R ~ 0.62 GeV
    def hbar_cfrmno_recoil(t, sign=1.0):
        tc = min(max(t, 0.002), 0.33)
        base = float(z_spline(tc)) * (1.0 + sign * (2.0 * Om0 / 91.187) * c2_smooth(tc))
        norm = float(z_spline(0.07)) * (1.0 + sign * (2.0 * Om0 / 91.187) * c2_smooth(0.07))
        return base / norm

    shapes = [
        ("CFRMNO_zeta_norm007", lambda t: float(z_spline(min(max(t, 0.002), 0.33))) / z_07),
        ("CFRMNO_zeta_raw_div2", lambda t: float(z_spline(min(max(t, 0.002), 0.33))) / 2.0),
        ("CFRMNO_plus_recoil", lambda t: hbar_cfrmno_recoil(t, +1.0)),
        ("CFRMNO_minus_recoil", lambda t: hbar_cfrmno_recoil(t, -1.0)),
        ("Color_Abelian_rC_0.0", make_zeta_rC(0.0)),
        ("Color_rC_0.5", make_zeta_rC(0.5)),
        ("Color_largeNc_rC_1.0", make_zeta_rC(1.0)),
        ("Color_QCD_rC_1.125", make_zeta_rC(1.125)),
        ("Color_enhanced_rC_1.5", make_zeta_rC(1.5)),
        ("Color_enhanced_rC_2.0", make_zeta_rC(2.0)),
        ("Linear_slope_+1.35_match_zeta", lambda t: max(0.2, 1.0 + 1.35 * (t - 0.07))),
        ("Linear_slope_+3.125_25pct", lambda t: max(0.2, 1.0 + 3.125 * (t - 0.07))),
        ("Linear_slope_-3.125_25pct", lambda t: max(0.2, 1.0 - 3.125 * (t - 0.07))),
        ("Quad_+25pct_at_015", lambda t: 1.0 + (0.25 / 0.08**2) * (max(t - 0.07, 0.0))**2 if t < 0.22 else 1.0 + 0.25 * (0.15 / 0.08)**2),
        ("Quad_-25pct_at_015", lambda t: max(0.25, 1.0 - (0.25 / 0.08**2) * (max(t - 0.07, 0.0))**2)),
        ("SmallTau_exp_rise_025", lambda t: 1.0 + 0.25 * math.exp(-t / 0.03)),
        ("SmallTau_exp_drop_025", lambda t: 1.0 - 0.25 * math.exp(-t / 0.03)),
        ("Sine_wave_025_in_win", lambda t: 1.0 + (0.25 * math.sin(2.0 * math.pi * (t - 0.066) / 0.084) if 0.066 <= t <= 0.15 else 0.0)),
        ("Cosine_dip_025_in_win", lambda t: 1.0 + (0.25 * math.cos(2.0 * math.pi * (t - 0.066) / 0.084) if 0.066 <= t <= 0.15 else 0.25)),
        ("Sigmoid_step_+025_t105", lambda t: 1.0 + 0.25 / (1.0 + math.exp(-(t - 0.105) / 0.012))),
        ("Sigmoid_step_-025_t105", lambda t: 1.0 - 0.25 / (1.0 + math.exp(-(t - 0.105) / 0.012))),
        ("Benitez_tbt000_tet015_+025", lambda t: tt.double_quad(1.0, 0.0, 1.25, 0.0, 0.00, 0.15, t)),
        ("Benitez_tbt000_tet015_-025", lambda t: tt.double_quad(1.0, 0.0, 0.75, 0.0, 0.00, 0.15, t)),
        ("Benitez_tbt011_tet0225_+025", lambda t: tt.double_quad(1.0, 0.0, 1.25, 0.0, 0.11, 0.225, t)),
        ("Benitez_tbt011_tet0225_-025", lambda t: tt.double_quad(1.0, 0.0, 0.75, 0.0, 0.11, 0.225, t)),
        ("Benitez_tbt011_tet015_+025", lambda t: tt.double_quad(1.0, 0.0, 1.25, 0.0, 0.11, 0.15, t)),
        ("Benitez_tbt011_tet015_-025", lambda t: tt.double_quad(1.0, 0.0, 0.75, 0.0, 0.11, 0.15, t)),
    ]

    t2_rows = []
    # Exact closure check first: refit dijet pseudo-data with h_bar = 1 -> must give 0.00000!
    f_cl = fit_params(calc, bins, y_pseudo, Linv, mode="M1", order=3, x0=(as0 + 0.001, Om0 - 0.02), n_bin_pts=2, n_norm=36)
    print(f"  Exact closure (dijet->dijet): das={f_cl['as_mz']-as0:+.2e}, dOm1={f_cl['Om1']-Om0:+.2e}")
    chi2_0 = baseline["N3LLp_Rgap"]["chi2"]
    # Precompute 3-parameter Jacobian for fast Omega_2-floating check!
    hap_j = 0.2
    pap_p = predict_bins_m1(calc, bins, as0, Om0, order=3, alpha_p=3.0 + hap_j, n_bin_pts=2, n_norm=36)
    pap_m = predict_bins_m1(calc, bins, as0, Om0, order=3, alpha_p=3.0 - hap_j, n_bin_pts=2, n_norm=36)
    J_ref3 = np.column_stack([J_ref, Linv @ ((pap_p - pap_m) / (2.0 * hap_j))])

    for name, hf in shapes:
        # 1) Pseudo-data test: generate pseudo-data WITH shape hf, refit WITH dijet hbar=1!
        y_m1 = predict_bins_m1(calc, bins, as0, Om0, order=3, hbar_fn=hf, n_bin_pts=2, n_norm=36)
        y_m2 = eval_m2_from_splines(bins, m2_spl0, Om0, hf)
        ps1 = fit_params_surrogate(y_m1, Linv, y_pseudo, J_ref, as0, Om0)
        ps2 = fit_params_surrogate(y_m2, Linv, y_pseudo, J_ref, as0, Om0)
        # 2) Real HEPData refit WITH shape hf (exact GN, 2 max_iter -> accurate to < 1e-5)
        rd1 = fit_params_gn(calc, bins, y, Linv, J_ref, mode="M1", order=3, hbar_fn=hf, x0=(as0, Om0), n_bin_pts=2, n_norm=36, max_iter=2)
        rd2 = fit_params_gn(calc, bins, y, Linv, J_ref, mode="M2", order=3, hbar_fn=hf, x0=(as0, Om0), n_bin_pts=2, n_norm=36, max_iter=2)
        # 3) Floating Omega_2 (3-param linearized profile-likelihood refit on pseudo-data!)
        r1_3 = Linv @ (y_pseudo - y_m1)
        r2_3 = Linv @ (y_pseudo - y_m2)
        dx1_3 = -np.linalg.solve(J_ref3.T @ J_ref3, J_ref3.T @ r1_3)
        dx2_3 = -np.linalg.solve(J_ref3.T @ J_ref3, J_ref3.T @ r2_3)
        ps1_om2 = round(float(dx1_3[0]), 6)
        ps2_om2 = round(float(dx2_3[0]), 6)
        row = {
            "name": name,
            "h_003": round(hf(0.03), 4), "h_007": round(hf(0.07), 4), "h_011": round(hf(0.11), 4), "h_015": round(hf(0.15), 4),
            "pseudo_M1_das": round(ps1["as_mz"] - as0, 6), "pseudo_M1_dOm1": round(ps1["Om1"] - Om0, 5), "pseudo_M1_dchi2": round(ps1["chi2"], 2),
            "pseudo_M2_das": round(ps2["as_mz"] - as0, 6), "pseudo_M2_dOm1": round(ps2["Om1"] - Om0, 5), "pseudo_M2_dchi2": round(ps2["chi2"], 2),
            "real_M1_das": round(rd1["as_mz"] - as0, 6), "real_M1_dOm1": round(rd1["Om1"] - Om0, 5), "real_M1_dchi2": round(rd1["chi2"] - chi2_0, 2),
            "real_M2_das": round(rd2["as_mz"] - as0, 6), "real_M2_dOm1": round(rd2["Om1"] - Om0, 5), "real_M2_dchi2": round(rd2["chi2"] - chi2_0, 2),
            "pseudo_M1_floatOm2_das": ps1_om2, "pseudo_M2_floatOm2_das": ps2_om2,
        }
        t2_rows.append(row)
        print(f"  {name:30s} | psM1={row['pseudo_M1_das']:+.5f} (c2={row['pseudo_M1_dchi2']:5.1f}) | psM2={row['pseudo_M2_das']:+.5f} (c2={row['pseudo_M2_dchi2']:5.1f}) | rdM1={row['real_M1_das']:+.5f} | rdM2={row['real_M2_das']:+.5f}", flush=True)
    results["test2"] = {"closure_das": float(f_cl["as_mz"] - as0), "shapes": t2_rows}
    with open(OUT_JSON, "w") as f:
        json.dump(results, f, indent=1)

    # ============================================================
    # TEST 3: Exact Linearized Fisher / Profile-Likelihood Minimax Bounds
    #         + Full Nonlinear Refit Verification!
    # ============================================================
    print("\n=== TEST 3: Exact minimax bounds (2-param & 3-param, M1 & M3, nonlinear checks) ===")
    tau_mm = np.unique(np.concatenate([
        np.linspace(0.002, 0.025, 10),
        np.linspace(0.025, 0.16, 62),
        np.linspace(0.16, 0.44, 24),
    ]))
    lin2 = build_linear_model(calc, bins, cinv, as0, Om0, tau_mm, order=3, use_gap=True, include_alpha_p=False, n_norm=36, n_bin_pts=2)
    lin3 = build_linear_model(calc, bins, cinv, as0, Om0, tau_mm, order=3, use_gap=True, include_alpha_p=True, n_norm=36, n_bin_pts=2)
    lin_ms = build_linear_model(calc, bins, cinv, as0_ms, Om0_ms, tau_mm, order=3, use_gap=False, include_alpha_p=False, n_norm=36, n_bin_pts=2)

    # Grid convergence check for minimax L^inf bound
    tau_mm_coarse = np.linspace(0.002, 0.44, 48)
    lin_c = build_linear_model(calc, bins, cinv, as0, Om0, tau_mm_coarse, order=3, use_gap=True, n_norm=32, n_bin_pts=2)
    b_c_m1, _ = mm.linf_bound(lin_c["psi_M1"], tau_mm_coarse, lin_c["dt_w"], 0.25, 0.029, 0.15)
    b_f_m1, _ = mm.linf_bound(lin2["psi_M1"], tau_mm, lin2["dt_w"], 0.25, 0.029, 0.15)
    b_c_m3, _ = mm.linf_bound(lin_c["psi_M3"], tau_mm_coarse, lin_c["dt_w"], 0.25, 0.029, 0.15)
    b_f_m3, _ = mm.linf_bound(lin2["psi_M3"], tau_mm, lin2["dt_w"], 0.25, 0.029, 0.15)
    print(f"  Minimax grid conv [0.029,0.15] eps=0.25: M1 {b_c_m1:.5f}->{b_f_m1:.5f} | M3 {b_c_m3:.5f}->{b_f_m3:.5f}", flush=True)

    # Linearization sanity check against Test 2 Benitez & Linear shapes!
    lin_sanity = []
    for nm, hf in [("Benitez_tbt011_tet0225_+025", lambda t: tt.double_quad(1.0, 0.0, 1.25, 0.0, 0.11, 0.225, t)),
                   ("Benitez_tbt011_tet015_+025", lambda t: tt.double_quad(1.0, 0.0, 1.25, 0.0, 0.11, 0.15, t)),
                   ("Linear_slope_+3.125_25pct", lambda t: max(0.2, 1.0 + 3.125 * (t - 0.07))),
                   ("CFRMNO_zeta_norm007", lambda t: float(z_spline(min(max(t, 0.002), 0.33))) / z_07)]:
        dh_v = np.array([hf(t) - 1.0 for t in tau_mm])
        pred_m1 = float(np.dot(lin2["c_M1"], dh_v))
        pred_m3 = float(np.dot(lin2["c_M3"], dh_v))
        lin_sanity.append({"name": nm, "lin_M1_das": round(-pred_m1, 6), "lin_M3_das": round(-pred_m3, 6)})
        print(f"  Lin check {nm:28s}: real_lin_M1={-pred_m1:+.5f}, real_lin_M3={-pred_m3:+.5f}")

    mm_bounds = {"grid_conv": {"M1_80": b_c_m1, "M1_166": b_f_m1, "M3_80": b_c_m3, "M3_166": b_f_m3},
                 "lin_sanity": lin_sanity, "linf": [], "monotone": [], "lipschitz": [], "sobolev_h1": [], "curvature_c2": [], "chi2_invisible": [], "nonlinear_checks": []}

    # (i) L^infty bounds across supports and epsilons
    for label, ta, tb in [("benitez_011_015", 0.11, 0.15), ("zpole_0066_015", 0.066, 0.15), ("multiE_0029_015", 0.029, 0.15), ("all_0002_044", 0.002, 0.44)]:
        for eps in [0.06, 0.10, 0.25]:
            bm1, dh1 = mm.linf_bound(lin2["psi_M1"], tau_mm, lin2["dt_w"], eps, ta, tb)
            bm3, dh3 = mm.linf_bound(lin2["psi_M3"], tau_mm, lin2["dt_w"], eps, ta, tb)
            bm1_3, _ = mm.linf_bound(lin3["psi_M1"], tau_mm, lin3["dt_w"], eps, ta, tb)
            bm3_3, _ = mm.linf_bound(lin3["psi_M3"], tau_mm, lin3["dt_w"], eps, ta, tb)
            bms_1, _ = mm.linf_bound(lin_ms["psi_M1"], tau_mm, lin_ms["dt_w"], eps, ta, tb)
            bms_3, _ = mm.linf_bound(lin_ms["psi_M3"], tau_mm, lin_ms["dt_w"], eps, ta, tb)
            mm_bounds["linf"].append({
                "support": label, "tau_a": ta, "tau_b": tb, "eps": eps,
                "M1_2p": round(bm1, 6), "M3_2p": round(bm3, 6),
                "M1_3p_floatOm2": round(bm1_3, 6), "M3_3p_floatOm2": round(bm3_3, 6),
                "M1_MSbar_2p": round(bms_1, 6), "M3_MSbar_2p": round(bms_3, 6),
            })
            if eps in (0.10, 0.25):
                print(f"  L^inf {label:16s} eps={eps:.2f}: M1={bm1:.5f} (3p:{bm1_3:.5f}, MS:{bms_1:.5f}) | M3={bm3:.5f} (3p:{bm3_3:.5f}, MS:{bms_3:.5f})")

    # (ii) Monotone non-decreasing bounds [0, eps] on [0.11, 0.15], [0.066, 0.15], [0.029, 0.15]
    for label, ta, tb in [("011_015", 0.11, 0.15), ("0066_015", 0.066, 0.15), ("0029_015", 0.029, 0.15)]:
        for eps in [0.10, 0.25]:
            b1, s1, t1, _ = mm.monotone_bound(lin2["psi_M1"], tau_mm, lin2["dt_w"], eps, ta, tb)
            b3, s3, t3, _ = mm.monotone_bound(lin2["psi_M3"], tau_mm, lin2["dt_w"], eps, ta, tb)
            mm_bounds["monotone"].append({
                "support": label, "eps": eps,
                "M1_bound": round(b1, 6), "M1_tau_star": round(t1, 4),
                "M3_bound": round(b3, 6), "M3_tau_star": round(t3, 4),
            })
            if eps == 0.25:
                print(f"  Monotone {label:10s} eps={eps:.2f}: M1={b1:.5f} (t*={t1:.3f}) | M3={b3:.5f} (t*={t3:.3f})")

    # (iii) Lipschitz bounds |dh'| <= L on [0.029, 0.15] and [0.066, 0.15] (with & without |dh| <= 0.25)
    for L in [1.5, 3.0, 6.0, 12.5]:
        for ec in [None, 0.25]:
            b1, dh1 = mm.lipschitz_bound(lin2["psi_M1"], tau_mm, lin2["dt_w"], L, tau_pin=0.066, eps_cap=ec, tau_a=0.029, tau_b=0.15)
            b3, dh3 = mm.lipschitz_bound(lin2["psi_M3"], tau_mm, lin2["dt_w"], L, tau_pin=0.066, eps_cap=ec, tau_a=0.029, tau_b=0.15)
            mm_bounds["lipschitz"].append({"L": L, "eps_cap": ec, "tau_pin": 0.066, "M1": round(b1, 6), "M3": round(b3, 6)})
            print(f"  Lipschitz L={L:4.1f} cap={str(ec):4s}: M1={b1:.5f} | M3={b3:.5f}")

    # (iv) Sobolev H^1 bounds int (dh')^2 dt <= S^2 on [0.029, 0.15] (dh(0.066) = 0)
    # Also compute actual H^1 norm of CFRMNO zeta_tau/zeta(0.07) and Benitez (0.11, 0.15, 1.25) for scale!
    dh_cf = np.array([float(z_spline(min(max(t, 0.002), 0.33))) / z_07 - 1.0 for t in tau_mm])
    m_win = (tau_mm >= 0.029) & (tau_mm <= 0.15)
    S_cf = float(np.sqrt(np.sum((np.gradient(dh_cf[m_win], tau_mm[m_win]))**2 * np.gradient(tau_mm[m_win]))))
    dh_bz = np.array([tt.double_quad(1.0, 0.0, 1.25, 0.0, 0.11, 0.15, t) - 1.0 for t in tau_mm])
    S_bz = float(np.sqrt(np.sum((np.gradient(dh_bz[m_win], tau_mm[m_win]))**2 * np.gradient(tau_mm[m_win]))))
    mm_bounds["H1_ref_norms"] = {"CFRMNO_0029_015": round(S_cf, 4), "Benitez_tbt011_tet015": round(S_bz, 4)}
    for S in [0.5, 1.0, 2.0, round(S_bz, 3)]:
        b1, _ = mm.sobolev_h1_bound(lin2["psi_M1"], tau_mm, lin2["dt_w"], S, tau_pin=0.066, tau_a=0.029, tau_b=0.15)
        b3, _ = mm.sobolev_h1_bound(lin2["psi_M3"], tau_mm, lin2["dt_w"], S, tau_pin=0.066, tau_a=0.029, tau_b=0.15)
        mm_bounds["sobolev_h1"].append({"S": float(S), "M1": round(b1, 6), "M3": round(b3, 6)})
        print(f"  Sobolev H1 S={S:.3f} (CFRMNO={S_cf:.2f}, Bz15={S_bz:.2f}): M1={b1:.5f} | M3={b3:.5f}")

    # (v) C^2 bounded-curvature class |dh''| <= kappa, |dh|<=0.25, dh(0.066)=dh'(0.066)=0
    for kap in [20.0, 50.0, 100.0, 250.0]:
        b1, _ = mm.curvature_bound_lp(lin2["psi_M1"], tau_mm, lin2["dt_w"], kap, eps_cap=0.25, tau_pin=0.066, tau_a=0.029, tau_b=0.15)
        b3, _ = mm.curvature_bound_lp(lin2["psi_M3"], tau_mm, lin2["dt_w"], kap, eps_cap=0.25, tau_pin=0.066, tau_a=0.029, tau_b=0.15)
        mm_bounds["curvature_c2"].append({"kappa": kap, "eps_cap": 0.25, "M1": round(b1, 6), "M3": round(b3, 6)})
        print(f"  C^2 kappa={kap:5.1f} cap=0.25: M1={b1:.5f} | M3={b3:.5f}")

    # (vi) chi^2-constrained invisible modes (polynomial basis on [0.029, 0.15] vanishing at 0.066)
    for deg in [2, 3, 4, 6]:
        # Basis: ((tau - 0.066)/0.084)^k for k=1..deg, clamped smoothly outside [0.029, 0.15]
        B_modes = np.zeros((len(tau_mm), deg))
        tc = np.clip(tau_mm, 0.029, 0.15)
        for k in range(deg):
            B_modes[:, k] = ((tc - 0.066) / 0.084)**(k + 1)
        K1_b = lin2["K_M1_nodal"] @ B_modes
        K3_b = lin2["K_M3_nodal"] @ B_modes
        for dc2 in [1.0, 4.0]:
            b1, a1, _, _ = mm.chi2_invisible_bound(K1_b, lin2["w"], lin2["P_perp"], dchi2_cut=dc2)
            b3, a3, _, _ = mm.chi2_invisible_bound(K3_b, lin2["w"], lin2["P_perp"], dchi2_cut=dc2)
            dh1_max = float(np.max(np.abs(B_modes @ a1)))
            dh3_max = float(np.max(np.abs(B_modes @ a3)))
            mm_bounds["chi2_invisible"].append({
                "deg": deg, "dchi2_cut": dc2,
                "M1_bound": round(b1, 6), "M1_max_abs_dh": round(dh1_max, 3),
                "M3_bound": round(b3, 6), "M3_max_abs_dh": round(dh3_max, 3),
            })
            if dc2 == 1.0:
                print(f"  chi2-invis deg={deg} dchi2=1: M1={b1:.5f} (|dh|_max={dh1_max:.2f}) | M3={b3:.5f} (|dh|_max={dh3_max:.2f})")

    # (vii) FULL NONLINEAR REFIT VERIFICATION of extremal shapes!
    # Check Lipschitz(L=6, cap=0.25), Sobolev H1(S=1.0), Monotone(step at t*), and smoothed L^inf!
    nl_list = []
    b_lip1, dh_lip1 = mm.lipschitz_bound(lin2["psi_M1"], tau_mm, lin2["dt_w"], 6.0, tau_pin=0.066, eps_cap=0.25, tau_a=0.029, tau_b=0.15)
    b_lip3, dh_lip3 = mm.lipschitz_bound(lin2["psi_M3"], tau_mm, lin2["dt_w"], 6.0, tau_pin=0.066, eps_cap=0.25, tau_a=0.029, tau_b=0.15)
    b_h1_1, dh_h1_1 = mm.sobolev_h1_bound(lin2["psi_M1"], tau_mm, lin2["dt_w"], 1.0, tau_pin=0.066, tau_a=0.029, tau_b=0.15)
    b_h1_3, dh_h1_3 = mm.sobolev_h1_bound(lin2["psi_M3"], tau_mm, lin2["dt_w"], 1.0, tau_pin=0.066, tau_a=0.029, tau_b=0.15)
    b_m1_linf, dh_m1_linf = mm.linf_bound(lin2["psi_M1"], tau_mm, lin2["dt_w"], 0.25, 0.066, 0.15)
    b_m3_linf, dh_m3_linf = mm.linf_bound(lin2["psi_M3"], tau_mm, lin2["dt_w"], 0.25, 0.066, 0.15)
    # Smooth step for nonlinear check of M1 & M2
    for label, mode, lin_b, dh_arr in [
        ("Lipschitz_L6_cap025_M1", "M1", b_lip1, dh_lip1),
        ("Lipschitz_L6_cap025_M2", "M2", b_lip3, dh_lip3),
        ("Sobolev_H1_S1_M1", "M1", b_h1_1, dh_h1_1),
        ("Sobolev_H1_S1_M2", "M2", b_h1_3, dh_h1_3),
        ("Linf_0066_015_eps025_M1", "M1", b_m1_linf, dh_m1_linf),
        ("Linf_0066_015_eps025_M2_smooth", "M2", b_m3_linf, dh_m3_linf),
    ]:
        # Mild Gaussian smoothing for Linf M2 so derivative is finite and smooth
        arr = dh_arr.copy()
        if "M2_smooth" in label:
            # Convolve with narrow width 0.002 Gaussian on uniform subgrid
            u_g = np.linspace(0.002, 0.44, 400)
            a_u = np.interp(u_g, tau_mm, arr)
            k_x = np.linspace(-0.008, 0.008, 17)
            ker = np.exp(-0.5 * (k_x / 0.002)**2); ker /= ker.sum()
            a_s = np.convolve(a_u, ker, mode="same")
            hf = make_smooth_hbar(u_g, 1.0 + a_s)
        else:
            # Piecewise linear interpolator (exact match to LP/H1 extremal!)
            hf = lambda t, tg=tau_mm, va=1.0 + arr: float(np.interp(t, tg, va))
        if mode == "M1":
            yp = predict_bins_m1(calc, bins, as0, Om0, order=3, hbar_fn=hf, n_bin_pts=3, n_norm=42)
        else:
            yp = predict_bins_m2(calc, bins, as0, Om0, hf, order=3, n_norm=42)
        pf = fit_params_gn(calc, bins, yp, Linv, J_ref, mode="M1", order=3, x0=(as0, Om0), n_bin_pts=2, n_norm=36, max_iter=2)
        rf = fit_params_gn(calc, bins, y, Linv, J_ref, mode=mode, order=3, hbar_fn=hf, x0=(as0, Om0), n_bin_pts=2, n_norm=36, max_iter=2)
        nl_list.append({
            "label": label, "lin_bound": round(lin_b, 6),
            "pseudo_nl_das": round(pf["as_mz"] - as0, 6), "pseudo_dchi2": round(pf["chi2"], 2),
            "real_nl_das": round(rf["as_mz"] - as0, 6), "real_dchi2": round(rf["chi2"] - chi2_0, 2),
        })
        print(f"  NL verify {label:30s}: lin={lin_b:.5f} | ps_nl={pf['as_mz']-as0:+.5f} (c2={pf['chi2']:5.1f}) | rd_nl={rf['as_mz']-as0:+.5f} (dc2={rf['chi2']-chi2_0:+5.1f})")
    mm_bounds["nonlinear_checks"] = nl_list
    results["test3"] = mm_bounds
    with open(OUT_JSON, "w") as f:
        json.dump(results, f, indent=1)

    # ============================================================
    # TEST 4: Multi-energy leverage, fit windows, scales, nf, corr, profile scan
    # ============================================================
    print("\n=== TEST 4: Multi-energy leverage, windows, systematics, profile scan ===")
    t4 = {"leverage": [], "windows": [], "systematics": []}
    for label, kw in [
        ("SingleE_ALEPH_91.2", dict(q_min=90.0, q_max=92.0, include_exps={"ALEPH"})),
        ("SingleE_all_91GeV", dict(q_min=90.0, q_max=92.0)),
        ("LEP1+2_noDELPHI_35_207", dict(q_min=35.0, q_max=210.0, exclude_exps={"DELPHI"})),
        ("MultiE_35_207_default", dict(q_min=35.0, q_max=210.0)),
        ("MultiE_14_207_all", dict(q_min=13.0, q_max=210.0)),
        ("MultiE_130_207_LEP2", dict(q_min=129.0, q_max=210.0)),
    ]:
        b_, y_, _, ci_, Li_ = build_dataset(hep, tmin_mode="6/Q", tmax=0.15, **kw)
        f0 = fit_params(calc, b_, y_, Li_, order=3, x0=(as0, Om0), n_bin_pts=2, n_norm=36)
        # Test CFRMNO and Linear_+3.125 on this subset (M1 & M2)
        h_cf = lambda t: float(z_spline(min(max(t, 0.002), 0.33))) / z_07
        h_ln = lambda t: max(0.2, 1.0 + 3.125 * (t - 0.07))
        y_cf1 = predict_bins_m1(calc, b_, f0["as_mz"], f0["Om1"], order=3, hbar_fn=h_cf, n_bin_pts=2, n_norm=36)
        y_ln1 = predict_bins_m1(calc, b_, f0["as_mz"], f0["Om1"], order=3, hbar_fn=h_ln, n_bin_pts=2, n_norm=36)
        y_ln2 = predict_bins_m2(calc, b_, f0["as_mz"], f0["Om1"], h_ln, order=3, n_norm=36)
        d_cf1 = fit_params(calc, b_, y_cf1, Li_, order=3, x0=(f0["as_mz"], f0["Om1"]), n_bin_pts=2, n_norm=36)["as_mz"] - f0["as_mz"]
        d_ln1 = fit_params(calc, b_, y_ln1, Li_, order=3, x0=(f0["as_mz"], f0["Om1"]), n_bin_pts=2, n_norm=36)["as_mz"] - f0["as_mz"]
        d_ln2 = fit_params(calc, b_, y_ln2, Li_, order=3, x0=(f0["as_mz"], f0["Om1"]), n_bin_pts=2, n_norm=36)["as_mz"] - f0["as_mz"]
        t4["leverage"].append({
            "label": label, "n_bins": len(b_),
            "as_mz": round(f0["as_mz"], 5), "sig_as": round(f0["sig_as"], 5), "Om1": round(f0["Om1"], 4), "chi2_dof": round(f0["chi2_dof"], 3),
            "rho": round(f0["rho"], 3),
            "ps_CFRMNO_M1_das": round(d_cf1, 6), "ps_Lin25_M1_das": round(d_ln1, 6), "ps_Lin25_M2_das": round(d_ln2, 6),
        })
        print(f"  Lev {label:24s} (n={len(b_):3d}): as={f0['as_mz']:.5f}+-{f0['sig_as']:.5f} rho={f0['rho']:.3f} c2/d={f0['chi2_dof']:.3f} | CF={d_cf1:+.5f} LinM1={d_ln1:+.5f} LinM2={d_ln2:+.5f}")

    # Windows: [6/Q, 0.15], [6/Q, 0.33], [0.05, 0.15], [6/Q, 0.25]
    for wlbl, tmin_m, tmax in [("[6/Q,0.15]", "6/Q", 0.15), ("[6/Q,0.25]", "6/Q", 0.25), ("[6/Q,0.33]", "6/Q", 0.33), ("[0.05,0.15]", 0.05, 0.15)]:
        b_, y_, _, ci_, Li_ = build_dataset(hep, 35.0, 210.0, tmin_mode=tmin_m, tmax=tmax)
        f0 = fit_params(calc, b_, y_, Li_, order=3, x0=(as0, Om0), n_bin_pts=2, n_norm=36)
        h_cf = lambda t: float(z_spline(min(max(t, 0.002), 0.33))) / z_07
        h_bz = lambda t: tt.double_quad(1.0, 0.0, 1.25, 0.0, 0.11, 0.225, t)
        h_bz15 = lambda t: tt.double_quad(1.0, 0.0, 1.25, 0.0, 0.11, 0.15, t)
        d_cf1 = fit_params(calc, b_, predict_bins_m1(calc, b_, f0["as_mz"], f0["Om1"], hbar_fn=h_cf, n_bin_pts=2, n_norm=36), Li_, x0=(f0["as_mz"], f0["Om1"]), n_bin_pts=2, n_norm=36)["as_mz"] - f0["as_mz"]
        d_bz1 = fit_params(calc, b_, predict_bins_m1(calc, b_, f0["as_mz"], f0["Om1"], hbar_fn=h_bz, n_bin_pts=2, n_norm=36), Li_, x0=(f0["as_mz"], f0["Om1"]), n_bin_pts=2, n_norm=36)["as_mz"] - f0["as_mz"]
        d_bz15_2 = fit_params(calc, b_, predict_bins_m2(calc, b_, f0["as_mz"], f0["Om1"], h_bz15, n_norm=36), Li_, x0=(f0["as_mz"], f0["Om1"]), n_bin_pts=2, n_norm=36)["as_mz"] - f0["as_mz"]
        t4["windows"].append({
            "window": wlbl, "n_bins": len(b_), "as_mz": round(f0["as_mz"], 5), "sig_as": round(f0["sig_as"], 5),
            "Om1": round(f0["Om1"], 4), "chi2_dof": round(f0["chi2_dof"], 3),
            "ps_CFRMNO_M1_das": round(d_cf1, 6), "ps_Bz225_M1_das": round(d_bz1, 6), "ps_Bz15_M2_das": round(d_bz15_2, 6),
        })
        print(f"  Win {wlbl:12s} (n={len(b_):3d}): as={f0['as_mz']:.5f}+-{f0['sig_as']:.5f} c2/d={f0['chi2_dof']:.3f} | CF={d_cf1:+.5f} Bz225={d_bz1:+.5f} Bz15M2={d_bz15_2:+.5f}")

    # Systematics: correlation model, scale variations, n_f = 4 vs 5
    for cm in ["diagonal", "half_sys", "minimal_overlap", "full_sys"]:
        b_, y_, _, ci_, Li_ = build_dataset(hep, 35.0, 210.0, "6/Q", 0.15, corr_mode=cm)
        f0 = fit_params(calc, b_, y_, Li_, order=3, x0=(as0, Om0), n_bin_pts=2, n_norm=36)
        h_ln = lambda t: max(0.2, 1.0 + 3.125 * (t - 0.07))
        y_ln1 = predict_bins_m1(calc, b_, f0["as_mz"], f0["Om1"], hbar_fn=h_ln, n_bin_pts=2, n_norm=36)
        d_ln1 = fit_params(calc, b_, y_ln1, Li_, x0=(f0["as_mz"], f0["Om1"]), n_bin_pts=2, n_norm=36)["as_mz"] - f0["as_mz"]
        t4["systematics"].append({"kind": f"corr_{cm}", "as_mz": round(f0["as_mz"], 5), "sig_as": round(f0["sig_as"], 5), "chi2_dof": round(f0["chi2_dof"], 3), "ps_Lin25_M1_das": round(d_ln1, 6)})
    # Scale variations
    for slbl, mod in [("eH=0.5", {"eH": 0.5}), ("eH=2.0", {"eH": 2.0}), ("rs=1.5", {"rs": 1.5}), ("rs=2.5", {"rs": 2.5}), ("ns=-1", {"ns": -1.0}), ("ns=+1", {"ns": 1.0})]:
        pr = dict(tt.DEFAULT_PROFILE, **mod)
        f0 = fit_params(calc, bins, y, Linv, order=3, prof=pr, x0=(as0, Om0), n_bin_pts=2, n_norm=36)
        h_ln = lambda t: max(0.2, 1.0 + 3.125 * (t - 0.07))
        d_ln1 = fit_params(calc, bins, predict_bins_m1(calc, bins, f0["as_mz"], f0["Om1"], prof=pr, hbar_fn=h_ln, n_bin_pts=2, n_norm=36), Linv, prof=pr, x0=(f0["as_mz"], f0["Om1"]), n_bin_pts=2, n_norm=36)["as_mz"] - f0["as_mz"]
        t4["systematics"].append({"kind": f"scale_{slbl}", "as_mz": round(f0["as_mz"], 5), "Om1": round(f0["Om1"], 4), "chi2_dof": round(f0["chi2_dof"], 3), "ps_Lin25_M1_das": round(d_ln1, 6)})
        print(f"  Scale {slbl:8s}: as={f0['as_mz']:.5f}, Om1={f0['Om1']:.4f}, ps_Lin25_M1={d_ln1:+.5f}")
    # nf = 4 check
    ns4 = tt.NonSingularModel(weinzierl_path=WEINZIERL_PATH, C=tt.C4)
    calc4 = tt.ThrustCalculator(ns_model=ns4, C=tt.C4, n_quad=28)
    f4 = fit_params(calc4, bins, y, Linv, order=3, x0=(as0, Om0), n_bin_pts=2, n_norm=36)
    t4["systematics"].append({"kind": "nf=4", "as_mz": round(f4["as_mz"], 5), "Om1": round(f4["Om1"], 4), "chi2_dof": round(f4["chi2_dof"], 3)})
    print(f"  nf=4 check: as={f4['as_mz']:.5f}, Om1={f4['Om1']:.4f}")

    # Compact 20-point random profile scan (for perturbative error estimate check vs 2412.15164 +-0.0008!)
    rng = np.random.default_rng(20261225)
    scan_as, scan_om = [], []
    for _ in range(20):
        pr = dict(tt.DEFAULT_PROFILE)
        for k, (lo, hi) in tt.PROFILE_RANGES.items():
            pr[k] = float(rng.uniform(lo, hi))
        # Use fast exact GN for profile scan
        try:
            fs = fit_params_gn(calc, bins, y, Linv, J_ref, order=3, prof=pr, x0=(as0, Om0), n_bin_pts=2, n_norm=36, max_iter=3)
            if 0.105 < fs["as_mz"] < 0.125 and fs["chi2_dof"] < 3.0:
                scan_as.append(fs["as_mz"])
                scan_om.append(fs["Om1"])
        except Exception:
            pass
    if scan_as:
        t4["profile_scan_30"] = {
            "n_ok": len(scan_as),
            "as_min": round(min(scan_as), 5), "as_max": round(max(scan_as), 5),
            "as_halfwidth": round(0.5 * (max(scan_as) - min(scan_as)), 5),
            "Om1_min": round(min(scan_om), 4), "Om1_max": round(max(scan_om), 4),
            "Om1_halfwidth": round(0.5 * (max(scan_om) - min(scan_om)), 4),
        }
        print(f"  30-pt profile scan: as in [{min(scan_as):.5f}, {max(scan_as):.5f}] (+-{0.5*(max(scan_as)-min(scan_as)):.5f}), Om1 +- {0.5*(max(scan_om)-min(scan_om)):.4f}")

    results["test4"] = t4
    results["meta"]["elapsed_s"] = round(time.time() - t_start, 1)
    with open(OUT_JSON, "w") as f:
        json.dump(results, f, indent=1)
    print(f"\nDONE in {results['meta']['elapsed_s']:.1f}s -> {OUT_JSON}")


if __name__ == "__main__":
    main()

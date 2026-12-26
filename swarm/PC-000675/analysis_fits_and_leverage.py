#!/usr/bin/env python3
"""
Analysis 1 for PC-000675:
1. Validation against Lipa et al. (2003) Table II (including digitization jitter & HRT pairing).
2. Fisher-information leverage by decade of t and window scans (t_min, t_max).
3. Nested Wegner + analytic background model hierarchy & profile likelihood Delta_chi2(alpha)
   tested against 3D XY theory:
     - Campostrini et al. (2006): alpha = -0.0151(3), omega = 0.785(20), omega2 = 1.8(2)
     - Hasenbusch (2019):         alpha = -0.01507(21), nu = 0.67169(7), omega = 0.789(4) => Delta = 0.5300(27)
     - Chester et al. (2020):     alpha = -0.01526(30), nu = 0.67175(10) (rigorous conformal bootstrap)
"""
import json
import math
import os
import numpy as np
from scipy.optimize import least_squares
from scipy.stats import chi2 as chi2_dist

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, "data")
f18 = json.load(open(f"{DATA_DIR}/fig18_deviations.json"))
f15 = json.load(open(f"{DATA_DIR}/fig15_specheat.json"))
f8 = json.load(open(f"{DATA_DIR}/fig8_ground.json"))

pa = f18["panel_a"]
pb = f18["panel_b"]

# Build clean below-T_lambda dataset:
#   t < 1e-7: 22 bin-averaged points from Fig. 18(a) (all have exact matched error bars)
#   t >= 1e-7: 168 individual points from Fig. 18(b) (all 168 have exact matched error bars!)
t_lo = np.array([p["t"] for p in pa if p["t"] < 1e-7])
cp_lo = np.array([p["cp"] for p in pa if p["t"] < 1e-7])
sig_lo = np.array([p["sigma_cp"] for p in pa if p["t"] < 1e-7])
src_lo = np.array(["bin_a"] * len(t_lo))

t_hi = np.array([p["t"] for p in pb])
cp_hi = np.array([p["cp"] for p in pb])
sig_hi = np.array([p["sigma_cp"] for p in pb])
sig_pct_hi = np.array([p["sigma_dev_pct"] for p in pb])
xps_hi = np.array([round(p["x_ps"]) for p in pb])
src_hi = np.array(["ind_b"] * len(t_hi))

t_all = np.concatenate([t_lo, t_hi])
cp_all = np.concatenate([cp_lo, cp_hi])
sig_all = np.concatenate([sig_lo, sig_hi])
sig_pct_all = 100.0 * sig_all / cp_all

# Also build pulse-merged (HRT1+HRT2 averaged) dataset for panel (b) to test pair correlation!
by_x = {}
for p in pb:
    by_x.setdefault(round(p["x_ps"]), []).append(p)
t_m, cp_m, sig_m = list(t_lo), list(cp_lo), list(sig_lo)
for xk in sorted(by_x.keys()):
    grp = by_x[xk]
    if len(grp) == 1:
        p = grp[0]
        t_m.append(p["t"]); cp_m.append(p["cp"]); sig_m.append(p["sigma_cp"])
    else:
        # Inverse-variance average, then check BOTH uncorrelated and fully correlated (r=1) error!
        ws = np.array([1.0 / (p["sigma_cp"] ** 2) for p in grp])
        cp_avg = np.sum(ws * np.array([p["cp"] for p in grp])) / np.sum(ws)
        t_avg = np.mean([p["t"] for p in grp])
        # With empirical r=0.37 correlation between HRT1 and HRT2:
        # Var(avg) = (w1^2 s1^2 + w2^2 s2^2 + 2 r w1 w2 s1 s2) / (w1+w2)^2
        s1, s2 = grp[0]["sigma_cp"], grp[1]["sigma_cp"]
        w1, w2 = ws[0], ws[1]
        r_emp = 0.3716
        var_avg = (w1**2 * s1**2 + w2**2 * s2**2 + 2 * r_emp * w1 * w2 * s1 * s2) / ((w1 + w2) ** 2)
        t_m.append(t_avg); cp_m.append(cp_avg); sig_m.append(math.sqrt(var_avg))
t_m, cp_m, sig_m = map(np.array, (t_m, cp_m, sig_m))

# Above-T_lambda points from Fig. 15 (those with matched error bars + inferred errors for smallest-t)
ab15 = [p for p in f15["above"] if p["sigma_cp"] is not None]
t_ab = np.array([p["t"] for p in ab15])
cp_ab = np.array([p["cp"] for p in ab15])
sig_ab = np.array([p["sigma_cp"] for p in ab15])


def model_predict(t, params, spec, Delta=0.529, Delta2=1.21):
    """Evaluate heat-capacity model on below-T_lambda reduced temperature t."""
    al = params[0]
    Am = params[1]
    Bm = params[2]
    lead = (Am / al) * (t ** (-al))
    if spec == "M0_pure":
        return lead + Bm
    elif spec == "M0a_Delta":
        ac = params[3]
        return lead * (1.0 + ac * (t ** Delta)) + Bm
    elif spec == "M1_eq9":
        ac, bc = params[3], params[4]
        return lead * (1.0 + ac * (t ** Delta) + bc * (t ** (2.0 * Delta))) + Bm
    elif spec == "M2_eq10":
        ac, c1 = params[3], params[4]
        return lead * (1.0 + ac * (t ** Delta)) + c1 * t + Bm
    elif spec == "M3_weg2_lin":
        ac, bc, c1 = params[3], params[4], params[5]
        return lead * (1.0 + ac * (t ** Delta) + bc * (t ** (2.0 * Delta))) + c1 * t + Bm
    elif spec == "M4_weg3":
        ac, bc, cc = params[3], params[4], params[5]
        return lead * (1.0 + ac * (t ** Delta) + bc * (t ** (2.0 * Delta)) + cc * (t ** (3.0 * Delta))) + Bm
    elif spec == "M5_weg2_D2":
        ac, bc, dc = params[3], params[4], params[5]
        return lead * (1.0 + ac * (t ** Delta) + bc * (t ** (2.0 * Delta)) + dc * (t ** Delta2)) + Bm
    elif spec == "M6_weg2_lin_quad":
        ac, bc, c1, c2 = params[3], params[4], params[5], params[6]
        return lead * (1.0 + ac * (t ** Delta) + bc * (t ** (2.0 * Delta))) + c1 * t + c2 * (t ** 2) + Bm
    elif spec == "M7_weg2_D2_lin":
        ac, bc, dc, c1 = params[3], params[4], params[5], params[6]
        return lead * (1.0 + ac * (t ** Delta) + bc * (t ** (2.0 * Delta)) + dc * (t ** Delta2)) + c1 * t + Bm
    elif spec == "M8_weg1_lin_quad":
        ac, c1, c2 = params[3], params[4], params[5]
        return lead * (1.0 + ac * (t ** Delta)) + c1 * t + c2 * (t ** 2) + Bm
    else:
        raise ValueError(spec)


def fit_spec(t, cp, sig, spec, Delta=0.529, Delta2=1.21, fixed_alpha=None):
    """Exact weighted nonlinear least squares (linear-in-amplitudes when alpha is fixed!)."""
    # For fixed alpha, EVERY model M0..M8 is STRICTLY LINEAR in all remaining parameters!
    # That guarantees the EXACT global optimum with zero local-minimum risk!
    def design_matrix(al):
        u0 = (t ** (-al)) / al
        cols = [u0, np.ones_like(t)]  # Am, Bm
        if spec == "M0_pure":
            pass
        elif spec == "M0a_Delta":
            cols.append(u0 * (t ** Delta))
        elif spec == "M1_eq9":
            cols.extend([u0 * (t ** Delta), u0 * (t ** (2.0 * Delta))])
        elif spec == "M2_eq10":
            cols.extend([u0 * (t ** Delta), t])
        elif spec == "M3_weg2_lin":
            cols.extend([u0 * (t ** Delta), u0 * (t ** (2.0 * Delta)), t])
        elif spec == "M4_weg3":
            cols.extend([u0 * (t ** Delta), u0 * (t ** (2.0 * Delta)), u0 * (t ** (3.0 * Delta))])
        elif spec == "M5_weg2_D2":
            cols.extend([u0 * (t ** Delta), u0 * (t ** (2.0 * Delta)), u0 * (t ** Delta2)])
        elif spec == "M6_weg2_lin_quad":
            cols.extend([u0 * (t ** Delta), u0 * (t ** (2.0 * Delta)), t, t ** 2])
        elif spec == "M7_weg2_D2_lin":
            cols.extend([u0 * (t ** Delta), u0 * (t ** (2.0 * Delta)), u0 * (t ** Delta2), t])
        elif spec == "M8_weg1_lin_quad":
            cols.extend([u0 * (t ** Delta), t, t ** 2])
        return np.column_stack(cols)

    def solve_linear(al):
        X = design_matrix(al)
        Xw = X / sig[:, None]
        yw = cp / sig
        # QR / SVD solve for high numerical stability (condition number can be large)
        theta, _, _, _ = np.linalg.lstsq(Xw, yw, rcond=None)
        r = Xw @ theta - yw
        return theta, r

    def theta_to_phys(al, theta):
        # Convert linear coefficients (Am, Bm, Am*ac, Am*bc, ...) to physical (al, Am, Bm, ac, bc, ...)
        Am, Bm = theta[0], theta[1]
        rest = list(theta[2:])
        if spec == "M0_pure":
            return np.array([al, Am, Bm])
        elif spec == "M0a_Delta":
            return np.array([al, Am, Bm, rest[0] / Am])
        elif spec == "M1_eq9":
            return np.array([al, Am, Bm, rest[0] / Am, rest[1] / Am])
        elif spec == "M2_eq10":
            return np.array([al, Am, Bm, rest[0] / Am, rest[1]])
        elif spec == "M3_weg2_lin":
            return np.array([al, Am, Bm, rest[0] / Am, rest[1] / Am, rest[2]])
        elif spec == "M4_weg3":
            return np.array([al, Am, Bm, rest[0] / Am, rest[1] / Am, rest[2] / Am])
        elif spec == "M5_weg2_D2":
            return np.array([al, Am, Bm, rest[0] / Am, rest[1] / Am, rest[2] / Am])
        elif spec == "M6_weg2_lin_quad":
            return np.array([al, Am, Bm, rest[0] / Am, rest[1] / Am, rest[2], rest[3]])
        elif spec == "M7_weg2_D2_lin":
            return np.array([al, Am, Bm, rest[0] / Am, rest[1] / Am, rest[2] / Am, rest[3]])
        elif spec == "M8_weg1_lin_quad":
            return np.array([al, Am, Bm, rest[0] / Am, rest[1], rest[2]])

    if fixed_alpha is not None:
        theta, r = solve_linear(fixed_alpha)
        chi2 = float(np.sum(r ** 2))
        npar = len(theta)
        dof = len(t) - npar
        return {"alpha": fixed_alpha, "params": theta_to_phys(fixed_alpha, theta),
                "chi2": chi2, "dof": dof, "r": r}

    # Global 1D profile search over alpha in [-0.030, -0.002] followed by exact LM refinement!
    grid = np.linspace(-0.025, -0.004, 211)
    best_al = grid[0]; best_c2 = 1e30
    for al in grid:
        _, r = solve_linear(al)
        c2 = float(np.sum(r ** 2))
        if c2 < best_c2:
            best_c2 = c2; best_al = al
    theta0, _ = solve_linear(best_al)
    p0 = theta_to_phys(best_al, theta0)

    def resid_full(p):
        return (model_predict(t, p, spec, Delta, Delta2) - cp) / sig

    res = least_squares(resid_full, p0, method="lm", ftol=1e-15, xtol=1e-15, gtol=1e-15, max_nfev=10000)
    r = res.fun
    chi2 = float(np.sum(r ** 2))
    dof = len(t) - len(p0)
    J = res.jac
    # Use pseudo-inverse via SVD in case of near-collinearity
    U, s_vals, Vt = np.linalg.svd(J, full_matrices=False)
    cond = float(s_vals[0] / s_vals[-1])
    cov_raw = (Vt.T / (s_vals ** 2)) @ Vt
    err_raw = np.sqrt(np.diag(cov_raw))
    err_scaled = err_raw * math.sqrt(chi2 / dof)
    return {"alpha": float(res.x[0]), "err_raw": err_raw, "err_scaled": err_scaled,
            "params": res.x, "chi2": chi2, "dof": dof, "cond": cond, "J": J, "cov_raw": cov_raw, "r": r}


def run_all():
    print("================================================================================")
    print("1. REPRODUCTION OF LIPA ET AL. (2003) TABLE II ON EXACT EPS-EXTRACTED DATASET")
    print("================================================================================")
    # Note: T_lambda + 1 nK shifts t -> t + 1e-9 / 2.1768
    T_lam = 2.1768
    cases = [
        ("Eq.(9) full (unbinned b + bin a)", t_all, cp_all, sig_all, "M1_eq9", 0.529),
        ("Eq.(10) full", t_all, cp_all, sig_all, "M2_eq10", 0.529),
        ("Eq.(9) t < 3e-3", t_all[t_all < 3e-3], cp_all[t_all < 3e-3], sig_all[t_all < 3e-3], "M1_eq9", 0.529),
        ("Eq.(9) t > 1e-9", t_all[t_all > 1e-9], cp_all[t_all > 1e-9], sig_all[t_all > 1e-9], "M1_eq9", 0.529),
        ("Eq.(9) T_lam + 1 nK", t_all + 1e-9 / T_lam, cp_all, sig_all, "M1_eq9", 0.529),
        ("Eq.(9) drop HP (sig<0.008%, t>1e-4)", t_all[~((sig_pct_all < 0.008) & (t_all > 1e-4))],
                                               cp_all[~((sig_pct_all < 0.008) & (t_all > 1e-4))],
                                               sig_all[~((sig_pct_all < 0.008) & (t_all > 1e-4))], "M1_eq9", 0.529),
        ("Eq.(9) sig > 0.02% floor", t_all, cp_all, np.maximum(sig_all, 0.0002 * cp_all), "M1_eq9", 0.529),
        ("Eq.(9) HRT-merged pairs (r=0.37)", t_m, cp_m, sig_m, "M1_eq9", 0.529),
        ("Eq.(9) Fig 18(a) bin-avg ONLY (63+3)", np.array([p["t"] for p in pa]),
                                                 np.array([p["cp"] for p in pa]),
                                                 np.array([p["sigma_cp"] if p["sigma_cp"] is not None else 0.004e-2*p["cp"] for p in pa]), "M1_eq9", 0.529),
    ]
    for name, tt, cc, ss, sp, Dl in cases:
        out = fit_spec(tt, cc, ss, sp, Delta=Dl)
        p = out["params"]
        print(f"{name:36s}: N={len(tt):3d} | alpha={p[0]:+.5f}±{out['err_raw'][0]:.5f}(raw)/±{out['err_scaled'][0]:.5f}(sc) | A-={p[1]:.4f} B-={p[2]:.2f} ac={p[3]:+.4f} bc={p[4]:+.3f} | chi2/dof={out['chi2']:.1f}/{out['dof']} ({out['chi2']/out['dof']:.2f})")

    # Digitization jitter test (200 MC realizations of +/-0.5 PS unit uniform rounding error in x and y!)
    rng = np.random.default_rng(42)
    al_jit = []
    for _ in range(200):
        # Panel a (first 22 pts): dx_log10 = 8/10448 = 7.66e-4, dy_pct = 20/5747 = 3.48e-3
        # Panel b (last 168 pts): dx_log10 = 5/10448 = 4.79e-4, dy_pct = 2/5748 = 3.48e-4
        dx_a = rng.uniform(-0.5, 0.5, len(t_lo)) * (8.0 / 10448.0)
        dy_a = rng.uniform(-0.5, 0.5, len(t_lo)) * (20.0 / 5747.0)
        dx_b = rng.uniform(-0.5, 0.5, len(t_hi)) * (5.0 / 10448.0)
        dy_b = rng.uniform(-0.5, 0.5, len(t_hi)) * (2.0 / 5748.0)
        tj = np.concatenate([t_lo * (10.0 ** dx_a), t_hi * (10.0 ** dx_b)])
        cj = np.concatenate([cp_lo * (1.0 + dy_a / 100.0), cp_hi * (1.0 + dy_b / 100.0)])
        o = fit_spec(tj, cj, sig_all, "M1_eq9", Delta=0.529)
        al_jit.append(o["alpha"])
    print(f"\nDigitization rounding uncertainty (±0.5 PS unit MC, 200 draws): std(alpha) = {np.std(al_jit):.6f}, max|d_alpha| = {np.max(np.abs(np.array(al_jit)-np.mean(al_jit))):.6f}")

    print("\n================================================================================")
    print("2. FISHER-INFORMATION LEVERAGE BY DECADE OF t (Eq. 9)")
    print("================================================================================")
    base = fit_spec(t_all, cp_all, sig_all, "M1_eq9", Delta=0.529)
    J = base["J"]  # shape (N, 5), derivatives of weighted residual (pred-cp)/sig wrt params
    cov = base["cov_raw"]
    # Linear influence of datum i's fractional shift delta_i = d(Cp_i)/Cp_i on alpha_hat:
    # d(params) = -(J^T J)^-1 J^T d(r) = +(cov @ J.T) @ (dCp / sig)
    # So d(alpha)/d(delta_i in %) = (cov @ J.T)[0, i] * (cp_i / (100 * sig_i))
    dalpha_ddelta_pct = (cov @ J.T)[0, :] * (cp_all / (100.0 * sig_all))
    # Exact variance contribution of datum i to Var(alpha_hat):
    # Var(alpha) = sum_i [ (cov @ J.T)[0, i] ]^2 (since Var(r_i) = 1)!
    var_contrib = ((cov @ J.T)[0, :]) ** 2
    var_tot = np.sum(var_contrib)
    print(f"Check sum(var_contrib) = {math.sqrt(var_tot):.6f} vs err_raw = {base['err_raw'][0]:.6f}")
    decades = [(1e-10, 1e-9), (1e-9, 1e-8), (1e-8, 1e-7), (1e-7, 1e-6),
               (1e-6, 1e-5), (1e-5, 1e-4), (1e-4, 1e-3), (1e-3, 1e-2)]
    for lo, hi in decades:
        m = (t_all >= lo) & (t_all < hi)
        vf = 100.0 * np.sum(var_contrib[m]) / var_tot
        # Net shift in alpha if EVERY point in this decade shifts by +0.01% (+1e-4 fractional):
        shift_0p01 = np.sum(dalpha_ddelta_pct[m]) * 0.01
        # Split HP vs LP in this decade
        m_hp = m & (sig_pct_all < 0.010)
        vf_hp = 100.0 * np.sum(var_contrib[m_hp]) / var_tot
        print(f"  t in [{lo:.0e}, {hi:.0e}): n={np.sum(m):2d} (HP={np.sum(m_hp):2d}) | Var(alpha) share={vf:5.1f}% (HP={vf_hp:5.1f}%) | d(alpha) for +0.01% shift={shift_0p01:+.5f}")

    print("\n================================================================================")
    print("3. NESTED WEGNER + ANALYTIC BACKGROUND MODEL HIERARCHY (Delta=0.5300, Delta2=1.21)")
    print("================================================================================")
    Delta_MC = 0.5300  # Hasenbusch 2019: omega=0.789(4), nu=0.67169(7)
    Delta2_MC = 1.21   # Campostrini et al. 2006: omega2=1.8(2), nu=0.6717
    alpha_CB = -0.01515  # consensus CB (-0.01526(30)) & MC (-0.01507(21))

    specs = ["M0_pure", "M0a_Delta", "M1_eq9", "M2_eq10", "M3_weg2_lin", "M4_weg3",
             "M5_weg2_D2", "M8_weg1_lin_quad", "M6_weg2_lin_quad", "M7_weg2_D2_lin"]
    summary_models = {}
    for sp in specs:
        free = fit_spec(t_all, cp_all, sig_all, sp, Delta=Delta_MC, Delta2=Delta2_MC)
        fix_cb = fit_spec(t_all, cp_all, sig_all, sp, Delta=Delta_MC, Delta2=Delta2_MC, fixed_alpha=alpha_CB)
        fix_mc = fit_spec(t_all, cp_all, sig_all, sp, Delta=Delta_MC, Delta2=Delta2_MC, fixed_alpha=-0.01507)
        fix_cbl = fit_spec(t_all, cp_all, sig_all, sp, Delta=Delta_MC, Delta2=Delta2_MC, fixed_alpha=-0.01526)
        dc2 = fix_cb["chi2"] - free["chi2"]
        dc2_scaled = dc2 / (free["chi2"] / free["dof"])
        sigma_eq = math.sqrt(max(0.0, dc2))
        sigma_sc = math.sqrt(max(0.0, dc2_scaled))
        npar = len(free["params"])
        aic = free["chi2"] + 2 * npar
        bic = free["chi2"] + npar * math.log(len(t_all))
        print(f"{sp:18s} (k={npar}): alpha={free['alpha']:+.5f}±{free['err_raw'][0]:.5f}(raw)/±{free['err_scaled'][0]:.5f}(sc) | "
              f"chi2={free['chi2']:6.1f}/{free['dof']} ({free['chi2']/free['dof']:.2f}) | "
              f"Dchi2(-0.01515)={dc2:6.2f} ({sigma_eq:.1f}s raw, {sigma_sc:.1f}s sc) | cond={free['cond']:.1e} | BIC={bic:.1f}")
        print(f"    free params: {np.array2string(free['params'], precision=4, suppress_small=True)}")
        print(f"    @CB  params: {np.array2string(fix_cb['params'], precision=4, suppress_small=True)}")
        summary_models[sp] = {
            "npar": npar, "alpha": free["alpha"],
            "err_raw": float(free["err_raw"][0]), "err_scaled": float(free["err_scaled"][0]),
            "chi2_free": free["chi2"], "dof_free": free["dof"],
            "chi2_cb_01515": fix_cb["chi2"], "dchi2_cb": dc2, "dchi2_cb_scaled": dc2_scaled,
            "params_free": free["params"].tolist(), "params_cb": fix_cb["params"].tolist(),
            "cond": free["cond"]
        }

    print("\n================================================================================")
    print("4. WINDOW-CUTOFF CONVERGENCE SCAN (t_max and t_min) FOR M1 (Eq.9), M2 (Eq.10), M3 (2D+t), M6 (2D+t+t^2)")
    print("================================================================================")
    print("--- Varying t_max (t_min = 5e-10) ---")
    for tmax in [1e-4, 3e-4, 1e-3, 2e-3, 3e-3, 5e-3, 1e-2]:
        m = t_all <= tmax
        line = f"t_max={tmax:.0e} (N={np.sum(m):3d}): "
        for sp in ["M0a_Delta", "M1_eq9", "M2_eq10", "M3_weg2_lin"]:
            if sp == "M3_weg2_lin" and tmax < 1e-3:
                continue
            o = fit_spec(t_all[m], cp_all[m], sig_all[m], sp, Delta=Delta_MC)
            o_cb = fit_spec(t_all[m], cp_all[m], sig_all[m], sp, Delta=Delta_MC, fixed_alpha=alpha_CB)
            dc2 = o_cb["chi2"] - o["chi2"]
            line += f" | {sp}: {o['alpha']:+.5f}±{o['err_scaled'][0]:.5f} (Dchi2={dc2:.1f})"
        print(line)

    print("\n--- Varying t_min (t_max = 1e-2) ---")
    for tmin in [5e-10, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4]:
        m = t_all >= tmin
        o1 = fit_spec(t_all[m], cp_all[m], sig_all[m], "M1_eq9", Delta=Delta_MC)
        o3 = fit_spec(t_all[m], cp_all[m], sig_all[m], "M3_weg2_lin", Delta=Delta_MC)
        o1_cb = fit_spec(t_all[m], cp_all[m], sig_all[m], "M1_eq9", Delta=Delta_MC, fixed_alpha=alpha_CB)
        o3_cb = fit_spec(t_all[m], cp_all[m], sig_all[m], "M3_weg2_lin", Delta=Delta_MC, fixed_alpha=alpha_CB)
        print(f"t_min={tmin:.0e} (N={np.sum(m):3d}): M1={o1['alpha']:+.5f}±{o1['err_scaled'][0]:.5f} (Dchi2={o1_cb['chi2']-o1['chi2']:.1f}) | "
              f"M3={o3['alpha']:+.5f}±{o3['err_scaled'][0]:.5f} (Dchi2={o3_cb['chi2']-o3['chi2']:.1f})")

    print("\n================================================================================")
    print("5. DELTA SENSITIVITY (M1 Eq.9 and M3 Wegner+lin, Delta in [0.50, 0.56])")
    print("================================================================================")
    for Dl in [0.50, 0.52, 0.529, 0.530, 0.533, 0.54, 0.56]:
        o1 = fit_spec(t_all, cp_all, sig_all, "M1_eq9", Delta=Dl)
        o3 = fit_spec(t_all, cp_all, sig_all, "M3_weg2_lin", Delta=Dl)
        print(f"Delta={Dl:.3f}: M1 alpha={o1['alpha']:+.5f}±{o1['err_scaled'][0]:.5f} (chi2={o1['chi2']:.1f}) | "
              f"M3 alpha={o3['alpha']:+.5f}±{o3['err_scaled'][0]:.5f} (chi2={o3['chi2']:.1f})")

    with open(os.path.join(BASE_DIR, "results_fits_leverage.json"), "w") as f:
        json.dump(summary_models, f, indent=2)

if __name__ == "__main__":
    run_all()

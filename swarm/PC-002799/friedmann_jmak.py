#!/usr/bin/env python3
"""
Coupled Friedmann + JMAK ODE solver for cosmological first-order phase
transitions, computing the full false-vacuum fraction h(t), bubble lifetime
distribution nu(t_L), and timescales {beta_1n, beta_1p, beta_2p, beta_eff, beta_nu}.

Follows Searle & Balazs [arXiv:2608.30115v2], Eqs. (15)-(20), (22), (26)-(32), (60)-(61):
  H^2 = (8 pi G / 3) [f(t) rho_t(t) + h(t) rho_f(t)]
  rho_f' = -3 H (rho_f + p_f)
  rho_t' = -3 H (rho_t + p_t) + (f'/f)(rho_f - rho_t)
  I_0' = Gamma(t) - 3 H I_0
  I_n' = n I_{n-1} + (n - 3) H I_n   (n = 1, 2, 3)
  h(t) = exp(-(4 pi v_w^3 / 3) I_3(t)),   f(t) = 1 - h(t)
  n(t) = int_{t0}^t dt' Gamma(t') h(t') (a(t')/a(t))^3   =>  R_s = n^{-1/3}
  beta_eff = (8 pi)^{1/3} v_w / R_s
  nu(t_L) = -(1 / N_inf) int_{t0}^{t_end} dt_n Gamma(t_n) a(t_n)^3 (dh/dt')(t_n + t_L)
  beta_nu = 1 / <t_L>

Note: uses natural units with G = 1 / M_Pl^2 (M_Pl = 1.22089e19 GeV).
"""
import math
import numpy as np
from scipy import integrate, interpolate, optimize

M_PL = 1.22089e19
EIGHT_PI_G_OVER_3 = (8.0 * math.pi) / (3.0 * M_PL * M_PL)


def solve_friedmann_jmak(
    T_c,
    T_min,
    eos_f_fn,   # T -> (p_f, rho_f)
    eos_t_fn,   # T -> (p_t, rho_t)
    log_gamma_fn,  # T -> ln(Gamma(T)) in GeV^4 (return <= -1e4 if forbidden)
    v_w=0.6,
    rtol=1e-8,
    atol=1e-10,
    n_out=4000,
    T_stop_h=1e-5,
):
    """
    Solve coupled Friedmann + JMAK ODEs starting from T_f = T_c (h=1, f=0, I_k=0).
    For numerical stability across 10^15+ dynamic range of Gamma and H, we evolve
    in dimensionless time tau = H_c * t, tracking ln(a) and T_f directly (via
    dT_f/dtau = -3 (H/H_c) (rho_f + p_f) / (d rho_f / dT_f)) and rho_t via
    energy density or T_t!
    Also tracks n_bub(t) via dn/dt = Gamma h - 3 H n, and N_cum(t) via dN/dt = Gamma / H^3.
    """
    p_fc, rho_fc = eos_f_fn(T_c)
    H_c = math.sqrt(EIGHT_PI_G_OVER_3 * rho_fc)

    # Precompute smooth splines for p_f, rho_f, drho_f/dT, p_t, rho_t on [T_min, T_c]
    T_grid = np.linspace(T_min, T_c * 1.001, 600)
    pf_g = np.array([eos_f_fn(t)[0] for t in T_grid])
    rf_g = np.array([eos_f_fn(t)[1] for t in T_grid])
    pt_g = np.array([eos_t_fn(t)[0] for t in T_grid])
    rt_g = np.array([eos_t_fn(t)[1] for t in T_grid])
    # Invert rho_t -> p_t (monotone in T!)
    order_t = np.argsort(rt_g)
    pt_of_rhot = interpolate.CubicSpline(rt_g[order_t], pt_g[order_t], extrapolate=True)
    drf_dT_spl = interpolate.CubicSpline(T_grid, rf_g).derivative()
    rf_spl = interpolate.CubicSpline(T_grid, rf_g)
    pf_spl = interpolate.CubicSpline(T_grid, pf_g)

    # Rescale I_n by H_c^{n-3}: J_n = H_c^{n-3} I_n (all dimensionless!)
    # Wait: dI_0/dt = Gamma - 3 H I_0 => d(I_0/H_c^3)/dtau = Gamma/H_c^4 - 3 (H/H_c) J_0!
    # dI_n/dt = n I_{n-1} + (n-3) H I_n => d(I_n H_c^{n-3})/dtau = n (H_c I_{n-1} H_c^{n-4})?
    # Check dims: [Gamma] = E^4, [I_0] = E^3, [I_1] = E^2, [I_2] = E^1, [I_3] = 1!
    # So J_n = H_c^{n-3} I_n is dimensionless for ALL n = 0,1,2,3!
    #   dJ_0/dtau = Gamma/H_c^4 - 3 h_r J_0
    #   dJ_n/dtau = n J_{n-1} + (n - 3) h_r J_n   (n = 1, 2, 3)
    #   d(n_dim)/dtau = (Gamma/H_c^4) * h - 3 h_r n_dim   (n_dim = n / H_c^3)
    #   dN_cum/dtau = (Gamma/H_c^4) / h_r^3
    #   d(ln a)/dtau = h_r
    # State y = [T_f, rho_t/rho_fc, J0, J1, J2, J3, n_dim, N_cum, ln_a]
    def gamma_dim(T):
        if T <= T_min or T >= T_c:
            return 0.0
        lg = log_gamma_fn(T)
        if not math.isfinite(lg):
            return 0.0
        arg = lg - 4.0 * math.log(H_c)
        if arg < -700.0:
            return 0.0
        if arg > 500.0:
            return math.exp(500.0)
        return math.exp(arg)

    def rhs(tau, y):
        Tf, rt_r, J0, J1, J2, J3, ndim, Ncum, lna = y
        if Tf <= T_min or not math.isfinite(rt_r):
            return [0.0] * 9
        rt_r_c = min(max(rt_r, 1e-30), 1e6)
        rf = float(rf_spl(Tf))
        pf = float(pf_spl(Tf))
        drf = float(drf_dT_spl(Tf))
        rt = max(rt_r_c * rho_fc, 1e-30 * rho_fc)
        pt = float(pt_of_rhot(rt))
        h = math.exp(-max(0.0, (4.0 * math.pi / 3.0) * (v_w ** 3) * J3))
        f = 1.0 - h
        rho_tot = f * rt + h * rf
        h_r = math.sqrt(max(rho_tot / rho_fc, 1e-30))
        dTf = -3.0 * h_r * (rf + pf) / drf if drf > 0 else 0.0
        gam = gamma_dim(Tf)
        dJ0 = gam - 3.0 * h_r * J0
        dJ1 = J0 - 2.0 * h_r * J1
        dJ2 = 2.0 * J1 - h_r * J2
        dJ3 = 3.0 * J2
        # df/dtau = -dh/dtau = h * (4 pi / 3) v_w^3 * dJ3
        df = h * (4.0 * math.pi / 3.0) * (v_w ** 3) * dJ3
        # Smooth f -> 0 regularization avoids step discontinuity in Radau Jacobian
        f_reg = f + 1e-10
        drt_r = -3.0 * h_r * (rt + pt) / rho_fc + (df * f / (f_reg * f_reg)) * (rf - rt) / rho_fc
        dndim = gam * h - 3.0 * h_r * ndim
        dNcum = gam / (h_r ** 3)
        return [dTf, drt_r, dJ0, dJ1, dJ2, dJ3, dndim, dNcum, h_r]

    def done_event(tau, y):
        h = math.exp(-max(0.0, (4.0 * math.pi / 3.0) * (v_w ** 3) * y[5]))
        return h - T_stop_h
    done_event.terminal = True
    done_event.direction = -1

    def Tmin_event(tau, y):
        return y[0] - T_min * 1.002
    Tmin_event.terminal = True
    Tmin_event.direction = -1

    def rho_zero_event(tau, y):
        Tf = float(np.clip(y[0], T_min, T_c))
        h = math.exp(-max(0.0, (4.0 * math.pi / 3.0) * (v_w ** 3) * y[5]))
        rho_tot = (1.0 - h) * max(y[1] * rho_fc, 0.0) + h * float(rf_spl(Tf))
        return rho_tot / rho_fc - 1e-3
    rho_zero_event.terminal = True
    rho_zero_event.direction = -1

    y0 = [T_c * 0.9995, float(rt_g[-1]) / rho_fc, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
    sol = integrate.solve_ivp(
        rhs, (0.0, 15.0), y0, method="Radau",
        events=[done_event, Tmin_event, rho_zero_event], rtol=rtol, atol=atol, max_step=0.05
    )

    tau = sol.t
    Tf = sol.y[0]
    rt_arr = sol.y[1] * rho_fc
    J3 = sol.y[5]
    ndim = sol.y[6]
    Ncum = sol.y[7]
    lna = sol.y[8]
    h = np.exp(-np.maximum(0.0, (4.0 * math.pi / 3.0) * (v_w ** 3) * J3))
    f = 1.0 - h
    rf_arr = rf_spl(np.clip(Tf, T_min, T_c))
    pf_arr = pf_spl(np.clip(Tf, T_min, T_c))
    hr = np.sqrt(np.maximum((f * rt_arr + h * rf_arr) / rho_fc, 1e-30))
    wf_arr = (f * pt_of_rhot(np.maximum(rt_arr, 1e-30 * rho_fc)) + h * pf_arr) / np.maximum(f * rt_arr + h * rf_arr, 1e-30 * rho_fc)

    # Milestones T_n (N=1), T_p (h=0.71), T_f (h=0.01)
    def find_milestone(arr, target, descending=False):
        for i in range(len(arr) - 1):
            if (not descending and arr[i] <= target <= arr[i + 1]) or (descending and arr[i] >= target >= arr[i + 1]):
                frac = (target - arr[i]) / (arr[i + 1] - arr[i]) if arr[i + 1] != arr[i] else 0.0
                return float(tau[i] + frac * (tau[i + 1] - tau[i])), float(Tf[i] + frac * (Tf[i + 1] - Tf[i])), float(hr[i] + frac * (hr[i + 1] - hr[i]))
        return None, None, None

    tau_n, T_n, hr_n = find_milestone(Ncum, 1.0, descending=False)
    tau_p, T_p, hr_p = find_milestone(h, 0.71, descending=True)
    tau_f, T_f, hr_f = find_milestone(h, 0.01, descending=True)

    res = {
        "completed": bool(h[-1] < 0.01),
        "h_final": float(h[-1]),
        "T_final": float(Tf[-1]),
        "w_min": float(np.min(wf_arr)),
        "H_c": H_c,
        "tau_n": tau_n, "T_n": T_n, "H_n": hr_n * H_c if hr_n else None,
        "tau_p": tau_p, "T_p": T_p, "H_p": hr_p * H_c if hr_p else None,
        "tau_f": tau_f, "T_f": T_f, "H_f": hr_f * H_c if hr_f else None,
        "n_steps": len(tau),
    }
    if T_p is None:
        return res

    # Resample transition window uniformly in tau around [tau_start, tau_end] where h in [0.99999, 1e-4]
    i0 = max(0, int(np.searchsorted(-h, -0.99999)) - 2)
    i1 = min(len(tau) - 1, int(np.searchsorted(-h, -1e-4)) + 2)
    # Use dense uniform grid for exact beta_1, beta_2, nu(t_L)
    t_win = np.linspace(tau[i0], tau[i1], n_out)
    dt = t_win[1] - t_win[0]
    Tf_w = np.interp(t_win, tau, Tf)
    h_w = np.interp(t_win, tau, h)
    lna_w = np.interp(t_win, tau, lna)
    gam_w = np.array([gamma_dim(float(t)) for t in Tf_w])
    lgam_w = np.array([log_gamma_fn(float(t)) if T_min < t < T_c else -1e30 for t in Tf_w])

    # beta_1 = d ln Gamma / dt at t_n and t_p (in units of H_p!)
    def d1_d2_lg(tau_val):
        dt_fd = max(1e-4 * ((tau_f - tau_p) if tau_f else 0.01), 1e-6)
        t_m = float(np.interp(tau_val - dt_fd, tau, Tf))
        t_0 = float(np.interp(tau_val, tau, Tf))
        t_p = float(np.interp(tau_val + dt_fd, tau, Tf))
        lm, l0, lp = log_gamma_fn(t_m), log_gamma_fn(t_0), log_gamma_fn(t_p)
        d1 = (lp - lm) / (2.0 * dt_fd)  # in units of H_c
        d2 = (lp - 2.0 * l0 + lm) / (dt_fd * dt_fd)  # in units of H_c^2
        return d1, d2

    b1n_c, b2n_c = d1_d2_lg(tau_n) if tau_n is not None else (np.nan, np.nan)
    b1p_c, b2p_c = d1_d2_lg(tau_p)
    # beta_1 = d ln Gamma / dt; beta_2 = sqrt(-d^2 ln Gamma / dt^2) if Gamma peaks (d2 < 0)!
    beta1_n_H = b1n_c / hr_p
    beta1_p_H = b1p_c / hr_p
    beta2_p_H = math.sqrt(-b2p_c) / hr_p if b2p_c < 0 else None
    curvature_ratio = b2p_c / (b1p_c ** 2) if abs(b1p_c) > 1e-12 else float("inf")

    # beta_eff = (8 pi)^{1/3} v_w / R_s at completion (or final point), where R_s = n^{-1/3}
    n_final = float(ndim[-1]) * (H_c ** 3)
    R_s = n_final ** (-1.0 / 3.0) if n_final > 0 else float("inf")
    beta_eff_H = ((8.0 * math.pi) ** (1.0 / 3.0) * v_w / R_s) / (hr_p * H_c)

    # Exact bubble lifetime distribution nu(t_L) (Eq. 29 of 2608.30115):
    #   nu(tau_L) = -(1/N_inf) int d tau_n Gamma(tau_n) a(tau_n)^3 (dh/dt')(tau_n + tau_L)
    # Notice via FFT / cross-correlation on uniform grid t_win!
    dh_dt = np.gradient(h_w, dt)
    src = gam_w * np.exp(3.0 * (lna_w - lna_w[0]))
    neg_dh = np.maximum(-dh_dt, 0.0)
    # Correlation: corr[k] = sum_i src[i] * neg_dh[i + k] * dt
    nu_full = np.correlate(neg_dh, src, mode="full")
    zero_lag = len(src) - 1
    nu = nu_full[zero_lag:] * dt
    tL = np.arange(len(nu)) * dt
    norm = float(np.trapezoid(nu, tL)) if hasattr(np, "trapezoid") else float(np.trapz(nu, tL))
    if norm > 0:
        nu /= norm
        mean_tL = float(np.trapezoid(tL * nu, tL)) if hasattr(np, "trapezoid") else float(np.trapz(tL * nu, tL))
        beta_nu_c = 1.0 / mean_tL
        beta_nu_H = beta_nu_c / hr_p
    else:
        beta_nu_H = None

    # Compare actual h(t) width (tau_f - tau_p) against single-timescale exponential prediction!
    # For pure exp Gamma ~ exp(beta1 (t - tp)) in static space:
    #   I(t) = (8 pi v_w^3 Gamma_p / beta1^4) exp(beta1 (t - tp)) = -ln(0.71) * exp(beta1 (t - tp))
    #   => beta1 * (t_f - t_p) = ln(ln(1/0.01) / ln(1/0.71)) = ln(4.60517 / 0.34249) = 2.5987!
    width_actual = (tau_f - tau_p) if (tau_f is not None) else None
    width_exp_pred = 2.598727 / b1p_c if (b1p_c > 0) else None
    width_rel_err = abs(width_actual - width_exp_pred) / width_actual if (width_actual and width_exp_pred) else None

    res.update({
        "beta1_n_over_Hp": float(beta1_n_H),
        "beta1_p_over_Hp": float(beta1_p_H),
        "beta2_p_over_Hp": float(beta2_p_H) if beta2_p_H is not None else None,
        "beta_eff_over_Hp": float(beta_eff_H),
        "beta_nu_over_Hp": float(beta_nu_H) if beta_nu_H is not None else None,
        "beta_nu_over_beta1p": float(beta_nu_H / beta1_p_H) if (beta_nu_H and beta1_p_H != 0) else None,
        "beta_eff_over_beta1p": float(beta_eff_H / beta1_p_H) if beta1_p_H != 0 else None,
        "d2lnG_over_b1p2": float(curvature_ratio),
        "width_actual_Hp": float(width_actual * hr_p) if width_actual else None,
        "width_exp_Hp": float(width_exp_pred * hr_p) if width_exp_pred else None,
        "width_rel_err": float(width_rel_err) if width_rel_err is not None else None,
        "R_s_Hp": float(R_s * hr_p * H_c),
        "dt_c_over_Tp": float((T_c - T_p) / T_c),
        "n_window_eval": len(t_win),
    })
    return res


def _self_test_exp_and_tol():
    """Verify exact analytic exponential limit (beta_nu/beta_1 -> 1, beta_eff/beta_1 -> 1)
    and ODE tolerance convergence (rtol = 1e-6 -> 1e-8 -> 1e-10)."""
    print("=== Friedmann-JMAK Self-Test: Analytic Exponential Limit (beta/H = 500) ===")
    g_star = 107.75
    def eos_rad(T):
        rho = (math.pi ** 2 / 30.0) * g_star * T ** 4
        return rho / 3.0, rho
    T_c = 100.0
    beta_H_true = 500.0
    # In radiation domination: d ln T / dt = -H => Gamma(T) = Gamma0 * exp(-beta_H * (T - T0)/T0)
    T0 = 98.0
    H0 = math.sqrt(EIGHT_PI_G_OVER_3 * eos_rad(T0)[1])
    log_g0 = 4.0 * math.log(H0) + 4.0 * math.log(beta_H_true)
    def lg_exp(T):
        return log_g0 - beta_H_true * (T - T0) / T0

    for tol in [1e-6, 1e-8, 1e-10]:
        r = solve_friedmann_jmak(T_c, 90.0, eos_rad, eos_rad, lg_exp, v_w=0.6, rtol=tol, atol=tol * 1e-2, n_out=6000)
        print(f"  tol={tol:.0e}: T_p={r['T_p']:.5f} b1p/Hp={r['beta1_p_over_Hp']:.2f} beff/b1p={r['beta_eff_over_beta1p']:.5f} bnu/b1p={r['beta_nu_over_beta1p']:.5f} width_err={r['width_rel_err']:.5f}")

    print("\n=== Test: Gaussian-peaked Gamma(T) (supercooled turnover regime!) ===")
    # Action S(T) = S_min + 0.5 * k * ((T - T_min_S)/T_min_S)^2
    T_m = 80.0
    H_m = math.sqrt(EIGHT_PI_G_OVER_3 * eos_rad(T_m)[1])
    for S_min_offset, k_curv in [(12.0, 2000.0), (16.0, 5000.0), (20.0, 20000.0)]:
        def lg_gauss(T):
            return 4.0 * math.log(H_m) + S_min_offset - 0.5 * k_curv * ((T - T_m) / T_m) ** 2
        r = solve_friedmann_jmak(T_c, 50.0, eos_rad, eos_rad, lg_gauss, v_w=0.8, rtol=1e-8, atol=1e-10, n_out=4000)
        tp_s = f"{r['T_p']:.3f}" if r["T_p"] is not None else "None"
        bn_s = f"{r['beta_nu_over_Hp']:.2f}" if r["beta_nu_over_Hp"] is not None else "None"
        be_s = f"{r['beta_eff_over_Hp']:.2f}" if r["beta_eff_over_Hp"] is not None else "None"
        print(f"  off={S_min_offset:4.1f}, k={k_curv:7.0f}: comp={r['completed']} T_p={tp_s} b1p/Hp={r['beta1_p_over_Hp']:+7.2f} b2p/Hp={r['beta2_p_over_Hp']} bnu/Hp={bn_s} beff/Hp={be_s} width_err={r['width_rel_err']}")


if __name__ == "__main__":
    _self_test_exp_and_tol()

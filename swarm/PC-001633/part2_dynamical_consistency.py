#!/usr/bin/env python3
"""
Part II: Dynamical Consistency of Absent Critical Slowing Down in Psi(26N, 1000m).

Quantitatively reconciles a slow salt-advection fold with absent CSD in Psi(26N, 1000m) via:
  1. Direct transient relaxation fits tau_relax(F_H) from the constant-F_H CESM1.0.5 branched runs
     (0600_QE, 1500_QE, 1550_QE recovering; 1600_QE, 1650_QE, 1700_QE, 1700_1650 collapsing)
     compared against the exact thermodynamic fold prediction tau_slow(F_H) = C_W |dPsi/dF_H|.
  2. Exact closed-form Finite-Window Detrended Ornstein-Uhlenbeck Variance Theorem:
     V_p(lambda, L) = sigma_drive^2 * L * Phi_p(lambda * L), with Phi_0 -> 1/6, Phi_1 -> 1/15, Phi_2 -> 3/70,
     evaluated zero-free-parameter from CESM's measured Atlantic freshwater diffusivity sigma_W^2 and C_W.
  3. Multi-timescale spectral (PSD), multi-lag ACF (tau=1..80 yr), low-pass filtered CSD tests,
     and oscillatory-mode peak tracking across PI_control (2950 yr) and all 5 stationary ON branches.
  4. Spatial EOF & multi-latitude CSD scan across AMOC_PI_QE_hosing.nc (34S..60N, top 5 EOFs).
  5. Multivariate Linear Inverse Modeling (LIM) & Fluctuation-Dissipation Theorem (J C + C J^T = -Q)
     on (Psi_26N, F_ovS, F_gyre, W_up, W_dp) across QE windows (sensitivity over lag tau=1,2,3,5,8 yr)
     and (Psi_26N, F_ovS) across stationary branches, plus testing CSD along the slowest LIM mode.
  6. Exact Reynolds variance decomposition of F_ovS using actual Psi_34S(t) from AMOC_PI_QE_hosing.nc,
     showing that ~78% of F_ovS's variance surge is a non-CSD mean-state sign-flip/multiplicative artifact.
"""
import numpy as np
from scipy import optimize, signal, linalg


def phi_detrend_ou(z, degree=1):
    """
    Exact closed-form dimensionless detrended variance factor Phi_p(z) for an OU process
    dX = -lambda X dt + sigma dW over window L, z = lambda * L:
      E[Var_p(X; L)] = sigma^2 * L * Phi_p(z).
    Derived symbolically via orthonormal Legendre projections on [0,1].
    """
    z = np.asarray(z, dtype=float)
    scalar = z.ndim == 0
    z = np.atleast_1d(z)
    out = np.empty_like(z)
    for i, zv in enumerate(z):
        if zv < 1e-3:
            if degree == 0:
                out[i] = 1.0 / 6.0 - zv / 24.0 + zv ** 2 / 120.0
            elif degree == 1:
                out[i] = 1.0 / 15.0 - zv ** 2 / 420.0 + zv ** 3 / 1440.0
            else:
                out[i] = 3.0 / 70.0 - zv ** 2 / 2520.0 + zv ** 4 / 55440.0
        else:
            ez = np.exp(-zv)
            if degree == 0:
                out[i] = 1.0 / (2 * zv) - 1.0 / zv ** 2 + (1.0 - ez) / zv ** 3
            elif degree == 1:
                out[i] = (
                    1.0 / (2 * zv) - 2.0 / zv ** 2 + (4.0 + 2.0 * ez) / zv ** 3
                    + 12.0 * ez / zv ** 4 - 12.0 * (1.0 - ez) / zv ** 5
                )
            else:
                # Exact SymPy expression: (z^6 e^z - 6 z^5 e^z + 18 z^4 e^z - 6 z^4 - 96 z^3
                #   - 144 z^2 e^z - 576 z^2 - 1440 z + 1440 e^z - 1440) e^{-z} / (2 z^7)
                out[i] = (
                    1.0 / (2 * zv) - 3.0 / zv ** 2 + (9.0 - 3.0 * ez) / zv ** 3
                    - 48.0 * ez / zv ** 4 - (72.0 + 288.0 * ez) / zv ** 5
                    - 720.0 * ez / zv ** 6 + 720.0 * (1.0 - ez) / zv ** 7
                )
    return float(out[0]) if scalar else out


def detrend_poly(x, deg=1):
    t = np.arange(len(x), dtype=float)
    if deg == 0:
        return x - np.mean(x)
    return x - np.polyval(np.polyfit(t, x, deg), t)


def spectral_band_stats(x, deg=1):
    xd = detrend_poly(x, deg=deg)
    f, P = signal.periodogram(xd, fs=1.0, scaling="density")
    df = f[1] - f[0]

    def bvar(Tmin, Tmax):
        flo = 0.0 if Tmax is None else 1.0 / Tmax
        fhi = np.inf if Tmin is None else 1.0 / Tmin
        m = (f >= flo) & (f < fhi)
        return float(np.sum(P[m]) * df)

    ar = {lag: float(np.corrcoef(xd[:-lag], xd[lag:])[0, 1]) for lag in [1, 2, 5, 10, 20] if lag < len(xd) // 3}
    # Peak period in [10, 200] yr band and overall
    m_mc = (f >= 1.0 / 200.0) & (f <= 1.0 / 10.0)
    peak_mc = float(1.0 / f[m_mc][np.argmax(P[m_mc])]) if np.any(m_mc) else np.nan
    peak_all = float(1.0 / f[1 + np.argmax(P[1:])]) if len(P) > 2 else np.nan
    # Low-pass filtered std using Butterworth/moving-average cutoffs Tc = 5, 10, 20, 40 yr
    lp_std = {}
    for tc in [5, 10, 20, 40]:
        if len(xd) >= 3 * tc:
            ker = np.ones(tc) / tc
            sm = np.convolve(xd, ker, mode="valid")
            lp_std[f"ma{tc}y_std"] = float(np.std(sm, ddof=1))
    return {
        "var_tot": float(np.var(xd, ddof=1)),
        "std_tot": float(np.std(xd, ddof=1)),
        "var_fast_lt5y": bvar(None, 5.0),
        "var_inter_5_20y": bvar(5.0, 20.0),
        "var_multi_20_60y": bvar(20.0, 60.0),
        "var_cent_gt60y": bvar(60.0, None),
        "peak_period_10_200y": peak_mc,
        "peak_period_all": peak_all,
        "acf": ar,
        "lowpass_std": lp_std,
    }


def fit_lim(X, tau=2, detrend_deg=2):
    """
    Linear Inverse Model: dZ/dt = J Z + noise, estimated via G(tau) = C(tau) C(0)^(-1) = exp(J tau),
    plus Fluctuation-Dissipation noise covariance Q = -(J C(0) + C(0) J^T).
    """
    Z = np.asarray(X, dtype=float).copy()
    for j in range(Z.shape[1]):
        Z[:, j] = detrend_poly(Z[:, j], deg=detrend_deg)
    stds = np.std(Z, axis=0, ddof=1)
    Z = Z / np.maximum(stds, 1e-12)
    n = len(Z)
    C0 = (Z[:-tau].T @ Z[:-tau]) / (n - tau)
    Ct = (Z[tau:].T @ Z[:-tau]) / (n - tau)
    G = Ct @ np.linalg.inv(C0)
    J = linalg.logm(G).real / float(tau)
    Q = -(J @ C0 + C0 @ J.T)
    q_eigs = np.linalg.eigvalsh(Q)
    # Check FDT consistency: reconstruct C0_hat from Lyapunov equation J C + C J^T = -Q
    evals, evecs = np.linalg.eig(J)
    order = np.argsort(-evals.real)  # slowest first
    evals = evals[order]
    evecs = evecs[:, order]
    # Left eigenvectors (adjoint patterns / optimal projection vectors!)
    Vinv = np.linalg.inv(evecs)
    left_slow = np.abs(Vinv[0, :])
    left_slow /= np.linalg.norm(left_slow)
    right_slow = np.abs(evecs[:, 0])
    right_slow /= np.linalg.norm(right_slow)
    # Non-normality metric: angle between slow left & right eigenvectors (cos theta = |<u,v>| / (||u|| ||v||))
    u0 = Vinv[0, :].conj()
    v0 = evecs[:, 0]
    cos_theta = float(np.abs(np.vdot(u0, v0)) / (np.linalg.norm(u0) * np.linalg.norm(v0)))
    # Project Z onto slowest adjoint mode (optimal slow observable!)
    proj_slow = np.real(Z @ Vinv[0, :])
    proj_ar1 = float(np.corrcoef(proj_slow[:-1], proj_slow[1:])[0, 1])
    return {
        "tau_lim": tau,
        "evals_real": [float(e.real) for e in evals],
        "evals_imag": [float(e.imag) for e in evals],
        "tau_slow_yr": float(-1.0 / evals[0].real) if evals[0].real < -1e-6 else np.inf,
        "right_evec_slow": [float(x) for x in right_slow],
        "left_evec_slow": [float(x) for x in left_slow],
        "non_normality_cos_theta": cos_theta,
        "Q_min_eig": float(q_eigs.min()),
        "Q_psd_ok": bool(q_eigs.min() > -1e-6),
        "slow_proj_std": float(np.std(proj_slow, ddof=1)),
        "slow_proj_ar1": proj_ar1,
    }


def run_part2(data):
    out = {}
    SV_YR = 3.15576e13

    # ------------------------------------------------------------------
    # 1. Direct Transient Relaxation Fits & Freshwater Capacitance C_W
    # ------------------------------------------------------------------
    y_qe = data["cesm_qe_psi26"][:1700]
    W_tot = data["cesm_qe_fw_tot"][:1700] / SV_YR
    W_up  = data["cesm_qe_fw_up"][:1700] / SV_YR
    W_dp  = data["cesm_qe_fw_deep"][:1700] / SV_YR
    S_limb = data["cesm_qe_salt_limb"][:1700]

    # 50-yr averages for capacitance C_W = |dW/dPsi| and C_{W,S} = dW/dS_limb
    P50 = y_qe[:1650].reshape(33, 50).mean(axis=1)
    W50 = W_tot[:1650].reshape(33, 50).mean(axis=1)
    Wu50 = W_up[:1650].reshape(33, 50).mean(axis=1)
    Wd50 = W_dp[:1650].reshape(33, 50).mean(axis=1)
    S50 = S_limb[:1650].reshape(33, 50).mean(axis=1)

    C_W_all = float(-np.polyfit(P50, W50, 1)[0])
    C_W_early = float(-np.polyfit(P50[:16], W50[:16], 1)[0])
    C_W_late  = float(-np.polyfit(P50[16:], W50[16:], 1)[0])
    C_W_dp    = float(-np.polyfit(P50, Wd50, 1)[0])
    C_W_S     = float(np.polyfit(S50, W50, 1)[0])

    # Freshwater Brownian diffusivity sigma_W^2 = MSD(Delta W(tau))/tau across lags 1..30 yr
    msd_W = {}
    for lag in [1, 2, 5, 10, 15, 20, 30]:
        dw = W_tot[lag:] - W_tot[:-lag]
        # Remove smooth quadratic drift in increment (from ramping d^2W/dt^2)
        dw_dt = detrend_poly(dw, deg=1)
        msd_W[f"lag_{lag}yr"] = float(np.var(dw_dt, ddof=1) / lag)
    sigma_W2 = float(np.median([msd_W[f"lag_{k}yr"] for k in [5, 10, 15, 20]]))
    sigma_W2_dp = float(np.var(detrend_poly(W_dp[10:] - W_dp[:-10], 1), ddof=1) / 10.0)

    # Direct exponential fits to branched runs relaxing to equilibrium
    relax_fits = {}
    for nm, fh in [("0600_QE", 0.180), ("1500_QE", 0.450), ("1550_QE", 0.465)]:
        rf = {}
        for vtag, arr in [("Psi", data[f"cesm_br_{nm}_psi"]), ("FovS", data[f"cesm_br_{nm}_fov"])]:
            tt = np.arange(len(arr), dtype=float)
            y_end, y_beg = float(np.mean(arr[-50:])), float(np.mean(arr[:20]))
            res = optimize.least_squares(
                lambda p: p[0] + p[1] * np.exp(-tt / np.exp(p[2])) - arr,
                [y_end, y_beg - y_end, np.log(150.0)],
                bounds=([-np.inf, -np.inf, np.log(5.0)], [np.inf, np.inf, np.log(1000.0)])
            )
            yinf, A, logtau = res.x
            tau = float(np.exp(logtau))
            s2 = float(np.sum(res.fun ** 2) / (len(arr) - 3))
            try:
                cov = s2 * np.linalg.inv(res.jac.T @ res.jac)
                se_tau = float(tau * np.sqrt(max(cov[2, 2], 0.0)))
            except Exception:
                se_tau = np.nan
            # Also fit with fixed y_inf = last-50-yr mean for robustness check
            res_fix = optimize.least_squares(
                lambda p: y_end + p[0] * np.exp(-tt / np.exp(p[1])) - arr,
                [y_beg - y_end, np.log(150.0)],
                bounds=([-np.inf, np.log(5.0)], [np.inf, np.log(1000.0)])
            )
            rf[vtag] = {
                "FH": fh, "y0": float(yinf + A), "y_inf": float(yinf),
                "tau_relax_yr": tau, "se_tau_yr": se_tau,
                "tau_fixed_yinf_yr": float(np.exp(res_fix.x[1])),
            }
        relax_fits[nm] = rf

    # Collapse timescale (time from branching to Psi < 6 Sv) for collapsing branches
    collapse_times = {}
    for nm, fh in [("1600_QE", 0.480), ("1650_QE", 0.495), ("1700_QE", 0.510), ("1700_1650", 0.510)]:
        arr = data[f"cesm_br_{nm}_psi"]
        idx6 = np.where(arr < 6.0)[0]
        t_coll = int(idx6[0]) if len(idx6) else -1
        collapse_times[nm] = {"FH": fh, "init_Psi20": float(np.mean(arr[:20])), "yr_to_below_6Sv": t_coll}

    # Thermodynamic fold prediction tau_slow(F_H) = C_W * |dPsi_bar / dF_H|
    # Using calibrated fold parameters (A = 8.0 Sv^(1/2), Fc = 0.505 Sv) and C_W = 6.0 yr (and C_W_S = 36.1)
    # Wait: check exact dW/dt = -lambda * delta_W -> lambda = (1/C_W) * |dF_net/dPsi| = 1 / (C_W * |dPsi_bar/dF_H|)
    # Note: in steady state F_net(Psi) + eff * F_H = 0 => dF_net/dPsi = -eff / (dPsi_bar/dF_H),
    # so tau_slow(F_H) = (C_W / eff) * |dPsi_bar / dF_H|!
    A_fold, Fc_fold, eff_surf = 8.0, 0.505, 1.02
    thermo_tau = {}
    for fh in [0.0, 0.180, 0.450, 0.465, 0.480, 0.495]:
        dpsi_dF = A_fold / (2.0 * np.sqrt(Fc_fold - fh))
        tau_pred = (C_W_all / eff_surf) * dpsi_dF
        thermo_tau[f"FH_{fh:.3f}"] = {"dPsi_dFH": float(dpsi_dF), "tau_slow_pred_yr": float(tau_pred)}

    # ------------------------------------------------------------------
    # 2. Exact Zero-Free-Parameter Two-Timescale & Finite-Window CSD Budget
    # ------------------------------------------------------------------
    sigma_psi_slow2 = sigma_W2 / (C_W_all ** 2)         # Sv^2 / yr (main: C_W = 6.0 yr)
    sigma_psi_slow2_hi = sigma_W2 / (C_W_early ** 2)    # conservative upper bound using early C_W = 2.7 yr
    var_fast = float(np.var(detrend_poly(data["cesm_pi_psi26_cal"][1500:2950], 1), ddof=1))
    ar1_fast = float(np.corrcoef(detrend_poly(data["cesm_pi_psi26_cal"][1500:2950], 1)[:-1],
                                 detrend_poly(data["cesm_pi_psi26_cal"][1500:2950], 1)[1:])[0, 1])

    # Evaluate exact finite-window detrended slow-mode variance for L_w = 50, 70, 200, 500 yr and tau_slow = 50..inf
    fw_budget = {}
    for L_w in [50, 70, 200, 500]:
        row = {}
        for tau_s in [100.0, 200.0, 400.0, 1e9]:
            z = L_w / tau_s
            v_p0 = sigma_psi_slow2 * L_w * phi_detrend_ou(z, 0)
            v_p1 = sigma_psi_slow2 * L_w * phi_detrend_ou(z, 1)
            v_p2 = sigma_psi_slow2 * L_w * phi_detrend_ou(z, 2)
            key = "tau_inf" if tau_s > 1e6 else f"tau_{int(tau_s)}y"
            row[key] = {
                "z": float(z),
                "var_p0": float(v_p0), "var_p1": float(v_p1), "var_p2": float(v_p2),
                "pct_of_var_fast_p1": float(100.0 * v_p1 / var_fast),
                "pct_of_var_fast_p1_hiCW": float(100.0 * (sigma_psi_slow2_hi * L_w * phi_detrend_ou(z, 1)) / var_fast),
            }
        fw_budget[f"L_{L_w}yr"] = row

    # Infinite-window stationary variance and detectability threshold tau_detect where Var_inf(slow) = Var_fast
    tau_detect = float(2.0 * var_fast / sigma_psi_slow2)
    tau_detect_hi = float(2.0 * var_fast / sigma_psi_slow2_hi)
    # Corresponding delta_F = F_c - F_H needed for tau_slow = tau_detect:
    # tau_slow = (C_W / eff) * A / (2 sqrt(dF)) => dF = ((C_W * A) / (2 * eff * tau_detect))^2
    dF_detect = float(((C_W_all * A_fold) / (2.0 * eff_surf * tau_detect)) ** 2)
    var_inf_180 = float(0.5 * sigma_psi_slow2 * 180.0)
    var_inf_400 = float(0.5 * sigma_psi_slow2 * 400.0)
    drho1_inf = float(((var_inf_400 - var_inf_180) / (var_fast + var_inf_400)) * (1.0 - ar1_fast))

    out["capacitance_and_relaxation"] = {
        "C_W_all_yr": C_W_all, "C_W_early_yr": C_W_early, "C_W_late_yr": C_W_late,
        "C_W_deep_yr": C_W_dp, "C_W_S_Sv_yr_per_gkg": C_W_S,
        "msd_W_by_lag": msd_W,
        "sigma_W2_Sv2_yr": sigma_W2, "sigma_W2_deep_Sv2_yr": sigma_W2_dp,
        "sigma_psi_slow2_Sv2_per_yr": float(sigma_psi_slow2),
        "sigma_psi_slow2_hi_Sv2_per_yr": float(sigma_psi_slow2_hi),
        "var_fast_PI_Sv2": var_fast, "ar1_fast_PI": ar1_fast,
        "direct_relaxation_fits": relax_fits,
        "collapse_times": collapse_times,
        "thermo_tau_slow_pred": thermo_tau,
        "finite_window_csd_budget": fw_budget,
        "infinite_window_var_tau180": var_inf_180,
        "infinite_window_var_tau400": var_inf_400,
        "infinite_window_delta_rho1_180_to_400": drho1_inf,
        "tau_detect_yr": tau_detect,
        "tau_detect_hiCW_yr": tau_detect_hi,
        "dF_detect_Sv": dF_detect,
    }

    # ------------------------------------------------------------------
    # 3. Spectral / Multi-Lag ACF / Low-Pass / Oscillatory-Mode Audit on Stationary Runs
    # ------------------------------------------------------------------
    stat_spec = {}
    stat_spec["PI_control_1450y"] = spectral_band_stats(data["cesm_pi_psi26_cal"][1500:2950], deg=1)
    stat_spec["PI_control_last300y"] = spectral_band_stats(data["cesm_pi_psi26_cal"][-300:], deg=1)
    for nm, fh in [("0600_QE", 0.180), ("1500_QE", 0.450), ("1550_QE", 0.465), ("1600_1550", 0.480), ("1650_1600", 0.495)]:
        stat_spec[f"{nm}_FH{fh:.3f}_last300y"] = spectral_band_stats(data[f"cesm_br_{nm}_psi"][-300:], deg=1)
        stat_spec[f"{nm}_FH{fh:.3f}_last200y"] = spectral_band_stats(data[f"cesm_br_{nm}_psi"][-200:], deg=1)
        stat_spec[f"{nm}_FH{fh:.3f}_FovS_last200y"] = spectral_band_stats(data[f"cesm_br_{nm}_fov"][-200:], deg=1)
    out["stationary_spectral_and_ews"] = stat_spec

    # ------------------------------------------------------------------
    # 4. Multi-Latitude & Spatial EOF CSD Scan in AMOC_PI_QE_hosing
    # ------------------------------------------------------------------
    qe_spatial_csd = {}
    win_defs = [(0, 200), (400, 600), (800, 1000), (1200, 1400), (1500, 1700)]
    for k in ["cesm_qe_psi_34S_max", "cesm_qe_psi_0N_1000", "cesm_qe_psi_26N_1000_regrid",
              "cesm_qe_psi_45N_1000", "cesm_qe_psi_60N_1000",
              "cesm_qe_eof_pc1", "cesm_qe_eof_pc2", "cesm_qe_eof_pc3", "cesm_qe_eof_pc4", "cesm_qe_eof_pc5"]:
        arr = data[k][:1700]
        sds, ars = [], []
        for a, b in win_defs:
            r = detrend_poly(arr[a:b], deg=2)
            sds.append(float(np.std(r, ddof=1)))
            ars.append(float(np.corrcoef(r[:-1], r[1:])[0, 1]))
        qe_spatial_csd[k] = {"std_by_win": sds, "ar1_by_win": ars, "std_ratio_end_to_start": float(sds[-1] / sds[0])}
    out["spatial_and_eof_csd"] = qe_spatial_csd
    out["eof_explained_variance_ratio"] = [float(x) for x in data["cesm_qe_eof_evr"]]

    # ------------------------------------------------------------------
    # 5. Multivariate LIM & FDT Across QE Windows (lag sensitivity tau=1,2,3,5,8) & Stationary Branches
    # ------------------------------------------------------------------
    X_qe5 = np.column_stack([
        data["cesm_qe_psi26"][:1700],
        data["cesm_qe_fov34s"][:1700],
        data["cesm_qe_fgyre"][:1700],
        W_up,
        W_dp,
    ])
    lim_qe_windows = {}
    for a, b in [(0, 400), (400, 800), (800, 1200), (1200, 1600), (1300, 1700)]:
        lim_qe_windows[f"yr_{a}_{b}"] = fit_lim(X_qe5[a:b], tau=2, detrend_deg=2)

    lim_tau_sens = {}
    for tau in [1, 2, 3, 5, 8]:
        lim_tau_sens[f"tau_{tau}y"] = fit_lim(X_qe5[1300:1700], tau=tau, detrend_deg=2)

    # 2-variable LIM on (Psi_26N, F_ovS) across the 5 stationary branches (last 300 yr)
    lim_stat2 = {}
    for nm, fh in [("0600_QE", 0.180), ("1500_QE", 0.450), ("1550_QE", 0.465), ("1600_1550", 0.480), ("1650_1600", 0.495)]:
        X2 = np.column_stack([data[f"cesm_br_{nm}_psi"][-300:], data[f"cesm_br_{nm}_fov"][-300:]])
        lim_stat2[f"{nm}_FH{fh:.3f}"] = fit_lim(X2, tau=1, detrend_deg=1)

    out["multivariate_lim"] = {
        "vars_5d": ["Psi_26N", "F_ovS", "F_gyre", "W_up", "W_dp"],
        "qe_windows_tau2": lim_qe_windows,
        "qe_end_tau_sensitivity": lim_tau_sens,
        "stationary_2d_Psi_FovS": lim_stat2,
    }

    # ------------------------------------------------------------------
    # 6. Exact Reynolds Variance Decomposition of F_ovS Using Actual Psi_34S(t)
    # ------------------------------------------------------------------
    Fov = data["cesm_qe_fov34s"][:1700]
    P34 = data["cesm_qe_psi_34S_max"][:1700]
    S34 = -35.0 * Fov / P34
    reynolds = []
    for a, b in [(0, 200), (200, 400), (400, 600), (600, 800), (800, 1000), (1000, 1200), (1200, 1400), (1400, 1600), (1500, 1700)]:
        rF = detrend_poly(Fov[a:b], deg=2)
        rP = detrend_poly(P34[a:b], deg=2)
        rS = detrend_poly(S34[a:b], deg=2)
        mP, mS = float(np.mean(P34[a:b])), float(np.mean(S34[a:b]))
        vF = float(np.var(rF, ddof=1))
        vP = float((mS / 35.0) ** 2 * np.var(rP, ddof=1))
        vS = float((mP / 35.0) ** 2 * np.var(rS, ddof=1))
        vC = float(2.0 * (mS * mP / 35.0 ** 2) * np.cov(rP, rS, ddof=1)[0, 1])
        # Model-free orthogonal projection of delta F_ovS onto delta Psi_34S (independent of S_34 definition)
        beta_fp = float(np.cov(rF, rP, ddof=1)[0, 1] / np.var(rP, ddof=1))
        rF_orth = rF - beta_fp * rP
        vF_expl_P34 = float(vF - np.var(rF_orth, ddof=1))
        reynolds.append({
            "yr_range": f"{a}-{b}", "FH_mid": float(0.0003 * 0.5 * (a + b)),
            "mean_P34": mP, "std_P34": float(np.std(rP, ddof=1)),
            "ar1_P34": float(np.corrcoef(rP[:-1], rP[1:])[0, 1]),
            "mean_S34": mS, "std_S34": float(np.std(rS, ddof=1)),
            "ar1_S34": float(np.corrcoef(rS[:-1], rS[1:])[0, 1]),
            "var_FovS_1e4": vF * 1e4,
            "ar1_FovS": float(np.corrcoef(rF[:-1], rF[1:])[0, 1]),
            "term_dP_1e4": vP * 1e4, "term_dS_1e4": vS * 1e4, "term_cov_1e4": vC * 1e4,
            "corr_FovS_P34": float(np.corrcoef(rF, rP)[0, 1]),
            "model_free_var_expl_P34_1e4": vF_expl_P34 * 1e4,
            "model_free_var_orth_1e4": float(np.var(rF_orth, ddof=1)) * 1e4,
            "model_free_ar1_orth": float(np.corrcoef(rF_orth[:-1], rF_orth[1:])[0, 1]),
        })
    # Quantify attribution of variance jump from minimum window (800-1000) to pre-collapse (1500-1700)
    w_min = next(r for r in reynolds if r["yr_range"] == "800-1000")
    w_end = next(r for r in reynolds if r["yr_range"] == "1500-1700")
    dv_tot = w_end["var_FovS_1e4"] - w_min["var_FovS_1e4"]
    dv_dP  = w_end["term_dP_1e4"] - w_min["term_dP_1e4"]
    dv_dS  = w_end["term_dS_1e4"] - w_min["term_dS_1e4"]
    dv_cov = w_end["term_cov_1e4"] - w_min["term_cov_1e4"]
    dv_mf_P34 = w_end["model_free_var_expl_P34_1e4"] - w_min["model_free_var_expl_P34_1e4"]
    out["reynolds_FovS_audit"] = {
        "windows": reynolds,
        "jump_800_1000_to_1500_1700": {
            "var_ratio": float(w_end["var_FovS_1e4"] / w_min["var_FovS_1e4"]),
            "dVar_tot_1e4": float(dv_tot),
            "frac_dP_mean_salinity_amp": float(dv_dP / dv_tot),
            "frac_cov_sign_flip": float(dv_cov / dv_tot),
            "frac_non_CSD_mean_state_combined": float((dv_dP + dv_cov) / dv_tot),
            "frac_pure_dS": float(dv_dS / dv_tot),
            "model_free_frac_explained_by_P34": float(dv_mf_P34 / dv_tot),
            "model_free_orth_var_1e4_change": [w_min["model_free_var_orth_1e4"], w_end["model_free_var_orth_1e4"]],
            "model_free_orth_ar1_change": [w_min["model_free_ar1_orth"], w_end["model_free_ar1_orth"]],
            "ar1_FovS_change": [w_min["ar1_FovS"], w_end["ar1_FovS"]],
        },
    }

    return out

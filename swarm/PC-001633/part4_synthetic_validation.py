#!/usr/bin/env python3
"""
Part IV: Synthetic Benchmark Validation, Noise-Amplitude Sweep & Finite-Sample Power Audit.

Validates the analytical theorem and statistical/dynamical estimators used in Parts I-III
against exact ground-truth stochastic differential equations (SDEs):
  1. Exact verification of the Finite-Window Detrended OU Variance Theorem
     (Phi_0, Phi_1, Phi_2 across z = lambda*L in [0.05, 20]) against exact discrete-time OU
     Monte Carlo ensembles (N_ens = 4000, convergence in dt/L).
  2. 2D non-normal fast+slow saddle-node SDE replica with TRUE beta = 1/2 fold across FOUR
     slow-mode noise amplitudes:
       - 1.22e-4 Sv^2/yr (conditional sigma_W^2 / C_W^2 assumption),
       - 5.92e-4 Sv^2/yr (early C_W = 2.70 yr / 5D LIM upper range),
       - 1.60e-3 Sv^2/yr (directly fitted stationary-branch Kalman MLE & power-test noise),
       - 2.50e-3 Sv^2/yr (high-end empirical sensitivity),
     reporting linearly detrended (p=1) and undetrended (p=0) 200-yr statistics plus 150-yr mean
     branch-to-branch SD, along with the 2D non-normal LIM recovery benchmark.
  3. 6-point stationary equilibrium beta-estimator power & recovery audit across multiple
     slow-noise regimes (1.22e-4 tau=180 yr, 1.60e-3 tau=50 yr, 1.60e-3 tau=180 yr, 1.90e-3 tau=180 yr),
     showing explicitly how centennial internal variability accounts for CESM's observed equilibrium
     scatter (RMSE ~ 0.25-0.31 Sv, chi2 ~ 65-112) and widens the sampling distributions of beta_hat.
"""
import numpy as np
from scipy import linalg
from part1_scaling_and_closures import newey_west_se
from part2_dynamical_consistency import phi_detrend_ou, fit_lim


def exact_ou_sim(n_steps, dt, lam, sigma, n_ens, rng):
    """Exact discrete-time Ornstein-Uhlenbeck stationary trajectory generator (zero Euler error)."""
    phi = np.exp(-lam * dt)
    v_inf = sigma ** 2 / (2.0 * lam)
    sd_step = np.sqrt(v_inf * (1.0 - phi ** 2))
    x = np.empty((n_ens, n_steps), dtype=np.float64)
    x[:, 0] = rng.normal(0.0, np.sqrt(v_inf), size=n_ens)
    eps = rng.normal(0.0, sd_step, size=(n_ens, n_steps - 1))
    for t in range(1, n_steps):
        x[:, t] = phi * x[:, t - 1] + eps[:, t - 1]
    return x


def run_part4(cesm_part2_summary=None):
    rng = np.random.default_rng(1633)
    out = {}

    # ==================================================================
    # 1. Exact Monte Carlo Verification of Finite-Window Detrended OU Theorem (Phi_0, Phi_1, Phi_2)
    # ==================================================================
    ou_checks = []
    L = 200.0
    sigma = 1.0
    for z_val in [0.05, 0.2, 0.5, 1.0, 2.0, 5.0, 20.0]:
        lam = z_val / L
        dt = 0.25
        n_pts = int(round(L / dt))
        X = exact_ou_sim(n_pts, dt, lam, sigma, n_ens=4000, rng=rng)
        t = np.arange(n_pts, dtype=np.float64)
        row = {"z": z_val}
        for deg in [0, 1, 2]:
            V = np.vander(t / n_pts, deg + 1)
            Q, _ = np.linalg.qr(V)
            res = X - (X @ Q) @ Q.T
            v_mc = np.mean(res ** 2, axis=1)
            phi_mc = float(np.mean(v_mc) / (sigma ** 2 * L))
            phi_se = float(np.std(v_mc, ddof=1) / np.sqrt(len(v_mc)) / (sigma ** 2 * L))
            phi_th = phi_detrend_ou(z_val, deg)
            rel_err = abs(phi_mc - phi_th) / phi_th
            row[f"p{deg}_theory"] = phi_th
            row[f"p{deg}_mc"] = phi_mc
            row[f"p{deg}_mc_se"] = phi_se
            row[f"p{deg}_rel_err"] = float(rel_err)
        ou_checks.append(row)

    dt_conv = []
    for dt in [1.0, 0.5, 0.25, 0.125]:
        n_pts = int(round(L / dt))
        X = exact_ou_sim(n_pts, dt, 1.0 / L, 1.0, n_ens=4000, rng=rng)
        t = np.arange(n_pts, dtype=np.float64)
        V = np.vander(t / n_pts, 2)
        Q, _ = np.linalg.qr(V)
        res = X - (X @ Q) @ Q.T
        phi_mc = float(np.mean(res ** 2) / L)
        phi_th = phi_detrend_ou(1.0, 1)
        dt_conv.append({"dt": dt, "n_pts": n_pts, "phi1_mc": phi_mc, "phi1_theory": phi_th,
                        "rel_err": float(abs(phi_mc - phi_th) / phi_th)})

    out["theorem1_ou_detrend_validation"] = {"z_sweep": ou_checks, "dt_convergence_z1": dt_conv}

    # ==================================================================
    # 2. CESM-Calibrated 2D Non-Normal Saddle-Node SDE Replica Across Noise Amplitudes
    # ==================================================================
    C_W = 5.95
    eff_surf = 1.02
    var_fast = 0.365
    ar1_fast = 0.32
    lam_fast = -np.log(ar1_fast)
    sigma_fast_drive = np.sqrt(2.0 * lam_fast * var_fast)
    Fc = 0.505
    A_fold = 8.0
    Psi_c = 10.8

    t200 = np.arange(200, dtype=np.float64)
    V1 = np.vander(t200 / 200.0, 2)
    Q1, _ = np.linalg.qr(V1)

    sde_noise_sweeps = {}
    for ntag, sig_s2 in [
        ("sigma2_1.22e-4_fw_cond", 1.22e-4),
        ("sigma2_5.92e-4_earlyCW", 5.92e-4),
        ("sigma2_1.60e-3_statMLE", 1.60e-3),
        ("sigma2_2.50e-3_highSens", 2.50e-3),
    ]:
        sweep_rows = []
        for fh in [0.000, 0.180, 0.450, 0.465, 0.480, 0.495]:
            psi_bar = Psi_c + A_fold * np.sqrt(Fc - fh)
            dpsi_dF = A_fold / (2.0 * np.sqrt(Fc - fh))
            tau_slow = (C_W / eff_surf) * dpsi_dF
            lam_slow = 1.0 / tau_slow

            xs = exact_ou_sim(200, 1.0, lam_slow, np.sqrt(sig_s2), n_ens=300, rng=rng)
            xf = exact_ou_sim(200, 1.0, lam_fast, sigma_fast_drive, n_ens=300, rng=rng)
            psi_sim = psi_bar + xs + xf

            r1 = psi_sim - (psi_sim @ Q1) @ Q1.T
            r0 = psi_sim - np.mean(psi_sim, axis=1, keepdims=True)
            sd1 = np.std(r1, axis=1, ddof=1)
            ar1_p1 = np.array([np.corrcoef(r[:-1], r[1:])[0, 1] for r in r1])
            sd0 = np.std(r0, axis=1, ddof=1)
            ar1_p0 = np.array([np.corrcoef(r[:-1], r[1:])[0, 1] for r in r0])
            mean150_sd = float(np.std(np.mean(psi_sim[:, -150:], axis=1), ddof=1))

            sweep_rows.append({
                "FH": fh, "Psi_bar_true": float(psi_bar), "tau_slow_thermo_yr": float(tau_slow),
                "std_200y_p1_mean": float(np.mean(sd1)), "std_200y_p1_sd": float(np.std(sd1, ddof=1)),
                "ar1_200y_p1_mean": float(np.mean(ar1_p1)), "ar1_200y_p1_sd": float(np.std(ar1_p1, ddof=1)),
                "std_200y_p0_mean": float(np.mean(sd0)), "ar1_200y_p0_mean": float(np.mean(ar1_p0)),
                "mean_150y_branch_sd_Sv": mean150_sd,
            })
        sde_noise_sweeps[ntag] = {"sigma_psi_slow2_Sv2_per_yr": sig_s2, "stationary_sweep": sweep_rows}

    # Non-normal 2D LIM lag-convergence benchmark (known true eigenvalues -0.01, -1.0)
    dt_s = 0.05
    n_tot = int(2000 / dt_s)
    W_tr = np.zeros(n_tot)
    P_tr = np.zeros(n_tot)
    dB1 = rng.normal(0.0, np.sqrt(dt_s), size=n_tot)
    dB2 = rng.normal(0.0, np.sqrt(dt_s), size=n_tot)
    for k in range(1, n_tot):
        W_tr[k] = W_tr[k - 1] - 0.01 * W_tr[k - 1] * dt_s + 0.072 * dB1[k]
        P_tr[k] = P_tr[k - 1] - 1.0 * (P_tr[k - 1] + W_tr[k - 1] / 6.0) * dt_s + 0.90 * dB2[k]
    W_yr = W_tr[::int(round(1.0 / dt_s))]
    P_yr = P_tr[::int(round(1.0 / dt_s))]
    lim_bench = {}
    for tau in [1, 2, 3, 5]:
        res_l = fit_lim(np.column_stack([P_yr, W_yr]), tau=tau, detrend_deg=0)
        lim_bench[f"tau_{tau}y"] = {
            "eval_slow_est": res_l["evals_real"][0], "eval_slow_true": -0.01,
            "eval_fast_est": res_l["evals_real"][1], "eval_fast_true": -1.0,
            "right_evec_slow_est": res_l["right_evec_slow"],
            "Q_psd_ok": res_l["Q_psd_ok"],
        }

    out["cesm_sde_replica"] = {"noise_amplitude_sweeps": sde_noise_sweeps, "lim_2d_recovery_benchmark": lim_bench}

    # ==================================================================
    # 3. Finite-Sample Power of 6-Point beta-Estimator Across Slow-Noise Regimes
    # ==================================================================
    F6 = np.array([0.0, 0.180, 0.450, 0.465, 0.480, 0.495])
    fc_grid = np.linspace(0.4955, 0.510, 30)
    beta_grid = np.linspace(0.10, 2.00, 77)
    df_mat = fc_grid[:, None] - F6[None, :]
    G_basis = df_mat[:, None, :] ** beta_grid[None, :, None]
    f_crit_6 = 18.51282  # F_{1,2}(0.95)
    X1 = np.column_stack([np.ones(6), F6])
    X2 = np.column_stack([np.ones(6), np.sqrt(0.5025 - F6)])

    def eval_trial(Y_obs, SE_obs):
        W = 1.0 / np.maximum(SE_obs, 1e-5) ** 2
        Wsum = np.sum(W)
        g_bar = np.sum(G_basis * W[None, None, :], axis=2) / Wsum
        y_bar = np.sum(Y_obs * W) / Wsum
        dg = G_basis - g_bar[:, :, None]
        dy = Y_obs - y_bar
        Sgg = np.sum(W[None, None, :] * dg ** 2, axis=2)
        Sgy = np.sum(W[None, None, :] * dg * dy[None, None, :], axis=2)
        Syy = np.sum(W * dy ** 2)
        chi2_grid = np.maximum(Syy - (Sgy ** 2) / np.maximum(Sgg, 1e-18), 0.0)
        prof_beta = np.min(chi2_grid, axis=0)
        ib_best = int(np.argmin(prof_beta))
        chi3 = float(prof_beta[ib_best])
        beta_hat = float(beta_grid[ib_best])
        ci_ok = beta_grid[prof_beta <= chi3 * (1.0 + f_crit_6 / 2.0)]

        # OLS linear vs sqrt_mid
        c1o = np.linalg.lstsq(X1, Y_obs, rcond=None)[0]
        c2o = np.linalg.lstsq(X2, Y_obs, rcond=None)[0]
        r1o = float(np.sqrt(np.mean((Y_obs - X1 @ c1o) ** 2)))
        r2o = float(np.sqrt(np.mean((Y_obs - X2 @ c2o) ** 2)))
        # WLS linear vs sqrt_mid
        sw = np.sqrt(W)
        c1w = np.linalg.lstsq(X1 * sw[:, None], Y_obs * sw, rcond=None)[0]
        c2w = np.linalg.lstsq(X2 * sw[:, None], Y_obs * sw, rcond=None)[0]
        chi1w = float(np.sum(W * (Y_obs - X1 @ c1w) ** 2))
        chi2w = float(np.sum(W * (Y_obs - X2 @ c2w) ** 2))
        return beta_hat, (float(ci_ok[0]), float(ci_ok[-1])), r2o < r1o, chi2w < chi1w, r1o, r2o, chi1w, chi2w

    regimes = [
        ("fw_cond_1.22e-4_tau180_L150", 1.22e-4, 180.0, 150),
        ("orig_1.60e-3_tau50_L150",     1.60e-3,  50.0, 150),
        ("emp_1.60e-3_tau180_L150",     1.60e-3, 180.0, 150),
        ("emp_1.90e-3_tau180_L150",     1.90e-3, 180.0, 150),
    ]
    power_audit = {}
    n_trials = 300
    for rtag, sig_s2, tau_s, seg_L in regimes:
        reg_res = {}
        for true_case, true_beta in [("true_sqrt_beta0.5", 0.5), ("true_linear_beta1.0", 1.0)]:
            Fc_true = 0.5025
            g = (Fc_true - F6) ** true_beta
            A_true = (16.6 - 11.7) / (g[0] - g[-1])
            Psi_c_true = 16.6 - A_true * g[0]
            Y_true = Psi_c_true + A_true * g

            s_fast_all = exact_ou_sim(seg_L, 1.0, -np.log(0.30), np.sqrt(2 * (-np.log(0.30)) * 0.36), n_trials * 6, rng).reshape(n_trials, 6, seg_L)
            s_slow_all = exact_ou_sim(seg_L, 1.0, 1.0 / tau_s, np.sqrt(sig_s2), n_trials * 6, rng).reshape(n_trials, 6, seg_L)

            betas_hat, true_rmses, true_chi2s = [], [], []
            sb_ols = sb_wls = ci_cov = 0
            for tr in range(n_trials):
                segs = Y_true[:, None] + s_fast_all[tr] + s_slow_all[tr]
                Y_obs = np.mean(segs, axis=1)
                SE_obs = np.array([newey_west_se(segs[j], max_lag=15) for j in range(6)])
                bh, ci_d, o_sb, w_sb, r1o, r2o, chi1w, chi2w = eval_trial(Y_obs, SE_obs)
                betas_hat.append(bh)
                if o_sb: sb_ols += 1
                if w_sb: sb_wls += 1
                if ci_d[0] <= true_beta <= ci_d[1]: ci_cov += 1
                true_rmses.append(r2o if true_beta == 0.5 else r1o)
                true_chi2s.append(chi2w if true_beta == 0.5 else chi1w)

            betas_hat = np.array(betas_hat)
            reg_res[true_case] = {
                "true_beta": true_beta,
                "sigma_psi_slow2": sig_s2, "tau_slow_yr": tau_s, "seg_len_yr": seg_L,
                "n_trials": n_trials,
                "beta_hat_median": float(np.median(betas_hat)),
                "beta_hat_iqr": [float(np.percentile(betas_hat, 25)), float(np.percentile(betas_hat, 75))],
                "beta_hat_95pct": [float(np.percentile(betas_hat, 2.5)), float(np.percentile(betas_hat, 97.5))],
                "frac_sqrt_beats_lin_ols": float(sb_ols / n_trials),
                "frac_sqrt_beats_lin_wls": float(sb_wls / n_trials),
                "disp_ci95_coverage": float(ci_cov / n_trials),
                "median_true_model_ols_rmse": float(np.median(true_rmses)),
                "median_true_model_wls_chi2": float(np.median(true_chi2s)),
            }
        power_audit[rtag] = reg_res
    out["beta_estimator_recovery_and_power"] = power_audit

    # ==================================================================
    # 4. Empirical-Timescale SDE Check (180 -> 440 yr) & PI AR(1)+Osc(208y)+OU 6-Point Check
    #    (uses independent RNG seed so all existing Part IV outputs remain bit-for-bit identical)
    # ==================================================================
    rng_ext = np.random.default_rng(2027)
    emp_tau_sde = {}
    for ntag, sig_s2 in [("sigma2_1.22e-4", 1.22e-4), ("sigma2_5.00e-4", 5.0e-4),
                         ("sigma2_1.60e-3", 1.60e-3), ("sigma2_2.50e-3", 2.50e-3)]:
        rows_et = []
        for tau_s in [180.0, 300.0, 440.0]:
            xs = exact_ou_sim(200, 1.0, 1.0 / tau_s, np.sqrt(sig_s2), n_ens=400, rng=rng_ext)
            xf = exact_ou_sim(200, 1.0, lam_fast, sigma_fast_drive, n_ens=400, rng=rng_ext)
            psi_e = xs + xf
            r1_e = psi_e - (psi_e @ Q1) @ Q1.T
            rows_et.append({
                "tau_slow_yr": tau_s,
                "std_200y_p1_mean": float(np.mean(np.std(r1_e, axis=1, ddof=1))),
                "ar1_200y_p1_mean": float(np.mean([np.corrcoef(r[:-1], r[1:])[0, 1] for r in r1_e])),
                "mean_150y_branch_sd_Sv": float(np.std(np.mean(psi_e[:, -150:], axis=1), ddof=1)),
            })
        emp_tau_sde[ntag] = rows_et

    osc_ou_power = {}
    if cesm_part2_summary is not None:
        dn2 = cesm_part2_summary["direct_slow_noise_tests"]
        km_p = dn2["state_space_kalman_mle"]["PI_1500_2950_deg1_tau180"]
        os_p = dn2["three_component_oscillator_vs_ou"]["PI_1500_2950_REML"]
        vf_p, phif_p = km_p["v_fast_mle"], km_p["phi_fast_mle"]
        vo_p, To_p, td_p = os_p["osc_var_Sv2"], os_p["osc_T_yr"], os_p["osc_damp_tau_yr"]
        L_p = 150
        lags_p = np.arange(L_p, dtype=float)
        r_op = np.exp(-1.0 / td_p)
        w0_p = 2.0 * np.pi / To_p
        c_op = ((1.0 - r_op * r_op) / (1.0 + r_op * r_op)) * (np.cos(w0_p) / np.sin(w0_p))
        g_base_p = vf_p * (phif_p ** lags_p) + vo_p * (r_op ** lags_p) * (np.cos(lags_p * w0_p) + c_op * np.sin(lags_p * w0_p))
        for s2_ou in [0.0, 1.22e-4, 5.0e-4]:
            g_tot_p = g_base_p + (0.5 * s2_ou * 180.0) * (np.exp(-1.0 / 180.0) ** lags_p)
            L_ch = linalg.cholesky(linalg.toeplitz(g_tot_p), lower=True)
            sub_o = {}
            for tc_o, tb_o in [("true_sqrt_beta0.5", 0.5), ("true_linear_beta1.0", 1.0)]:
                g_o = (0.5025 - F6) ** tb_o
                A_o = (16.6 - 11.7) / (g_o[0] - g_o[-1])
                Y_o = (16.6 - A_o * g_o[0]) + A_o * g_o
                Z_o = (rng_ext.normal(size=(n_trials * 6, L_p)) @ L_ch.T).reshape(n_trials, 6, L_p)
                bhs, rms_o, chi_o = [], [], []
                sbo = sbw = 0
                for tr in range(n_trials):
                    segs = Y_o[:, None] + Z_o[tr]
                    Yo = np.mean(segs, axis=1)
                    SEo = np.array([newey_west_se(segs[j], max_lag=15) for j in range(6)])
                    bh, _, osb, wsb, r1o, r2o, c1w, c2w = eval_trial(Yo, SEo)
                    bhs.append(bh)
                    if osb: sbo += 1
                    if wsb: sbw += 1
                    rms_o.append(r2o if tb_o == 0.5 else r1o)
                    chi_o.append(c2w if tb_o == 0.5 else c1w)
                bhs = np.array(bhs)
                sub_o[tc_o] = {
                    "beta_hat_median": float(np.median(bhs)),
                    "beta_hat_95pct": [float(np.percentile(bhs, 2.5)), float(np.percentile(bhs, 97.5))],
                    "frac_sqrt_beats_lin_ols": float(sbo / n_trials),
                    "frac_sqrt_beats_lin_wls": float(sbw / n_trials),
                    "median_true_model_ols_rmse": float(np.median(rms_o)),
                    "median_true_model_wls_chi2": float(np.median(chi_o)),
                }
            osc_ou_power[f"sigma_ou2_{s2_ou:.2e}"] = sub_o

    # ==================================================================
    # 5. True Nonlinear 1D Saddle-Node SDE Check Near Fold (FH=0.495, Fc=0.505, 1x & 2x slower restoring)
    # ==================================================================
    rng_nl = np.random.default_rng(16331)
    k_nl_base = eff_surf / (C_W * A_fold * A_fold)
    delta_nl = A_fold * np.sqrt(Fc - 0.495)
    nl_fold_check = {}
    for klbl, k_fac in [("1box_restoring_tau233y", 1.0), ("2x_slower_restoring_tau467y", 0.5)]:
        k_nl = k_nl_base * k_fac
        dU = k_nl * (4.0 / 3.0) * (delta_nl ** 3)
        tau_lin_nl = 1.0 / (2.0 * k_nl * delta_nl)
        phi1_nl = phi_detrend_ou(200.0 / tau_lin_nl, 1)
        rows_nl = {}
        for s2_nl in [1.22e-4, 5.0e-4, 1.60e-3, 1.90e-3]:
            dt_nl, n_ens_nl = 0.05, 400
            y_nl = np.full(n_ens_nl, delta_nl, dtype=float)
            sig_nl = np.sqrt(s2_nl * dt_nl)
            tipped = np.zeros(n_ens_nl, dtype=bool)
            y_last200 = np.empty((n_ens_nl, 200), dtype=float)
            surv500 = 0
            for yr in range(500):
                for _ in range(20):
                    alive = ~tipped
                    if not np.any(alive):
                        break
                    ya = y_nl[alive]
                    y_nl[alive] = ya - k_nl * (ya * ya - delta_nl * delta_nl) * dt_nl + rng_nl.normal(0.0, sig_nl, size=ya.shape)
                    tipped |= (y_nl < -delta_nl - 1.5)
                if yr >= 300:
                    y_last200[:, yr - 300] = y_nl
                if yr == 499:
                    surv500 = int(np.sum(~tipped))
            ys_nl = y_last200[~tipped]
            r_snl = ys_nl - (ys_nl @ Q1) @ Q1.T
            v_nl = float(np.mean(np.var(r_snl, axis=1, ddof=1)))
            v_th = float(s2_nl * 200.0 * phi1_nl)
            rows_nl[f"s2_{s2_nl:.2e}"] = {
                "kramers_2dU_over_s2": float(2.0 * dU / s2_nl),
                "surv_500yr_frac": float(surv500 / n_ens_nl),
                "mean_shift_Sv": float(np.mean(ys_nl) - delta_nl),
                "slow_var_dt200_nl": v_nl,
                "slow_var_dt200_theorem1": v_th,
                "ratio_nl_over_theorem1": float(v_nl / v_th),
            }
        nl_fold_check[klbl] = rows_nl

    out["empirical_timescale_sde_and_osc_power_checks"] = {
        "empirical_tau_180_to_440_sde_sweep": emp_tau_sde,
        "pi_ar1_osc208_plus_ou_6pt_power": osc_ou_power,
        "nonlinear_fold_sde_check_FH0495": nl_fold_check,
    }

    return out

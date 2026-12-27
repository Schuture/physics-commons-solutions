#!/usr/bin/env python3
"""
Part II: Dynamical Consistency Audit of Absent Critical Slowing Down in Psi(26N, 1000m).

Quantitatively assesses whether a slow salt-advection fold is dynamically consistent with
absent CSD in Psi(26N, 1000m) via:
  1. Direct transient relaxation fits tau_relax(F_H) from the constant-F_H CESM1.0.5 branched runs
     (0600_QE, 1500_QE, 1550_QE recovering; 1600_QE, 1650_QE, 1700_QE, 1700_1650 collapsing)
     compared transparently against the 1-box thermodynamic prediction tau_slow(F_H) = (C_W/eta)*|dPsi/dF_H|
     (explicitly documenting the 3-4x underprediction by the 1-box formula).
  2. Exact closed-form Finite-Window Detrended Ornstein-Uhlenbeck Variance Theorem:
     V_p(lambda, L) = sigma_drive^2 * L * Phi_p(lambda * L), with Phi_0 -> 1/6, Phi_1 -> 1/15, Phi_2 -> 3/70.
  3. Direct empirical tests on CESM AMOC data of the assumption sigma_{Psi,slow}^2 = sigma_W^2 / C_W^2:
     (a) fluctuation coupling & coherence between detrended delta_Psi(26N) and delta_W in CESM_QE,
     (b) exact two-component Gaussian state-space (GLS-Kalman) profile MLE on PI_control (1450 yr)
         and the stationary constant-F_H branches (300 yr & 502 yr),
     (c) physical-units slow-mode diffusivity projected onto Psi(26N) from the 5D LIM, and
     (d) explicit noise-amplitude sensitivity table showing how the finite-window caps (0.16% & 0.45%
         at 1.22e-4 Sv^2/yr) and infinite-window detectability threshold tau_detect scale with sigma_{Psi,slow}^2.
  4. Multi-timescale spectral (PSD), multi-lag ACF, low-pass filtered CSD tests, spatial EOF &
     multi-latitude CSD scan, and 5D LIM across QE windows and lags.
  5. Exact Reynolds variance decomposition & model-free regression of F_ovS using actual Psi_34S(t).
"""
import numpy as np
from scipy import optimize, signal, linalg, stats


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
        if zv < 0.3:
            if degree == 0:
                out[i] = (
                    1.0 / 6.0 - zv / 24.0 + zv ** 2 / 120.0 - zv ** 3 / 720.0
                    + zv ** 4 / 5040.0 - zv ** 5 / 40320.0 + zv ** 6 / 362880.0
                    - zv ** 7 / 3628800.0 + zv ** 8 / 39916800.0
                )
            elif degree == 1:
                out[i] = (
                    1.0 / 15.0 - zv ** 2 / 420.0 + zv ** 3 / 1440.0
                    - zv ** 4 / 7560.0 + zv ** 5 / 50400.0 - zv ** 6 / 399168.0
                    + zv ** 7 / 3628800.0 - zv ** 8 / 37065600.0
                )
            else:
                out[i] = (
                    3.0 / 70.0 - zv ** 2 / 2520.0 + zv ** 4 / 55440.0
                    - zv ** 5 / 201600.0 + zv ** 6 / 1153152.0
                    - zv ** 7 / 8467200.0 + zv ** 8 / 74131200.0
                )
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


def kalman_nll_2comp_gls(y, v_f, phi_f, sigma_s2, tau_s, trend_deg=1):
    """
    Exact Gaussian negative log-likelihood for y_t = P_d(t) + x_fast,t + x_slow,t,
    profiling out the polynomial trend P_d(t) (d=0 constant mean, d=1 linear trend)
    via exact Generalized Least Squares inside the discrete-time Kalman filter.
      x_fast: AR(1) with stationary variance v_f and lag-1 coeff phi_f
      x_slow: sampled OU with relaxation time tau_s (phi_s = exp(-1/tau_s)) and
              continuous-time diffusivity sigma_s2 (stationary var = sigma_s2 * tau_s / 2).
    """
    n = len(y)
    phi_s = float(np.exp(-1.0 / tau_s))
    v_s = 0.5 * sigma_s2 * tau_s
    q_f = v_f * (1.0 - phi_f * phi_f)
    q_s = v_s * (1.0 - phi_s * phi_s)
    pf00, pf01, pf11 = v_f, 0.0, v_s

    if trend_deg == 0:
        m0y = m1y = m0a = m1a = 0.0
        g_yy = g_ya = g_aa = ll_det = 0.0
        for t in range(n):
            S = pf00 + 2.0 * pf01 + pf11
            if S <= 1e-15:
                return 1e12
            ll_det += np.log(S)
            ey = y[t] - (m0y + m1y)
            ea = 1.0 - (m0a + m1a)
            invS = 1.0 / S
            g_yy += ey * ey * invS
            g_ya += ey * ea * invS
            g_aa += ea * ea * invS
            k0 = (pf00 + pf01) * invS
            k1 = (pf01 + pf11) * invS
            m0y = phi_f * (m0y + k0 * ey)
            m1y = phi_s * (m1y + k1 * ey)
            m0a = phi_f * (m0a + k0 * ea)
            m1a = phi_s * (m1a + k1 * ea)
            p00_u = pf00 - k0 * k0 * S
            p01_u = pf01 - k0 * k1 * S
            p11_u = pf11 - k1 * k1 * S
            pf00 = phi_f * phi_f * p00_u + q_f
            pf01 = phi_f * phi_s * p01_u
            pf11 = phi_s * phi_s * p11_u + q_s
        quad = g_yy - (g_ya * g_ya) / g_aa
        return float(0.5 * (ll_det + max(quad, 0.0)))
    else:
        m0y = m1y = m0a = m1a = m0b = m1b = 0.0
        g_yy = g_ya = g_yb = g_aa = g_ab = g_bb = ll_det = 0.0
        dt_step = 2.0 / (n - 1)
        tn = -1.0
        for t in range(n):
            S = pf00 + 2.0 * pf01 + pf11
            if S <= 1e-15:
                return 1e12
            ll_det += np.log(S)
            ey = y[t] - (m0y + m1y)
            ea = 1.0 - (m0a + m1a)
            eb = tn - (m0b + m1b)
            tn += dt_step
            invS = 1.0 / S
            g_yy += ey * ey * invS
            g_ya += ey * ea * invS
            g_yb += ey * eb * invS
            g_aa += ea * ea * invS
            g_ab += ea * eb * invS
            g_bb += eb * eb * invS
            k0 = (pf00 + pf01) * invS
            k1 = (pf01 + pf11) * invS
            m0y = phi_f * (m0y + k0 * ey)
            m1y = phi_s * (m1y + k1 * ey)
            m0a = phi_f * (m0a + k0 * ea)
            m1a = phi_s * (m1a + k1 * ea)
            m0b = phi_f * (m0b + k0 * eb)
            m1b = phi_s * (m1b + k1 * eb)
            p00_u = pf00 - k0 * k0 * S
            p01_u = pf01 - k0 * k1 * S
            p11_u = pf11 - k1 * k1 * S
            pf00 = phi_f * phi_f * p00_u + q_f
            pf01 = phi_f * phi_s * p01_u
            pf11 = phi_s * phi_s * p11_u + q_s
        det = g_aa * g_bb - g_ab * g_ab
        if det <= 1e-18:
            return 1e12
        b0 = (g_bb * g_ya - g_ab * g_yb) / det
        b1 = (-g_ab * g_ya + g_aa * g_yb) / det
        quad = g_yy - (b0 * g_ya + b1 * g_yb)
        return float(0.5 * (ll_det + max(quad, 0.0)))


def profile_kalman_sigma_s2(series_list, tau_s, trend_deg=1, ref_sigma_s2=1.22e-4):
    """
    Fast exact profile-likelihood inference on slow-mode diffusivity sigma_s2 (at fixed tau_s)
    for one or more independent AMOC time series.
    """
    def total_nll(vf, phif, s2):
        if not (0.05 <= vf <= 2.0 and -0.5 <= phif <= 0.95 and 0.0 <= s2 <= 0.5):
            return 1e12
        return sum(kalman_nll_2comp_gls(y, vf, phif, s2, tau_s, trend_deg) for y in series_list)

    def prof_at(s2, init_vp):
        r = optimize.minimize(
            lambda p: total_nll(p[0], p[1], s2),
            init_vp, method="Nelder-Mead",
            options={"xatol": 2e-3, "fatol": 2e-3, "maxiter": 60}
        )
        return float(r.fun), [float(r.x[0]), float(r.x[1])]

    # Null model (sigma_s2 = 0)
    nll_0, vp_0 = prof_at(0.0, [0.36, 0.32])
    # Reference model (sigma_s2 = ref_sigma_s2)
    nll_ref, vp_ref = prof_at(ref_sigma_s2, vp_0)

    # Coarse scan to locate basin of attraction, then polish MLE
    coarse_grid = [0.0, ref_sigma_s2, 5e-4, 1.2e-3, 2.0e-3, 3.5e-3]
    best_s, best_n, best_vp = 0.0, nll_0, vp_0
    vp_curr = vp_ref
    for s2 in coarse_grid[1:]:
        n_c, vp_curr = prof_at(s2, vp_curr)
        if n_c < best_n:
            best_s, best_n, best_vp = s2, n_c, vp_curr

    if best_s > 0.0:
        rm = optimize.minimize(
            lambda p: total_nll(p[0], p[1], np.exp(p[2])) if -14.0 <= p[2] <= -1.0 else 1e12,
            [best_vp[0], best_vp[1], np.log(best_s)],
            method="Nelder-Mead", options={"xatol": 1e-3, "fatol": 1e-3, "maxiter": 140}
        )
        if float(rm.fun) < nll_0:
            s2_mle = float(np.exp(rm.x[2]))
            nll_mle = float(rm.fun)
            vp_mle = [float(rm.x[0]), float(rm.x[1])]
        else:
            s2_mle, nll_mle, vp_mle = 0.0, nll_0, vp_0
    else:
        s2_mle, nll_mle, vp_mle = 0.0, nll_0, vp_0

    # Exact 95% profile-likelihood CI: 2*(nll - nll_mle) <= 3.8415
    target = nll_mle + 3.8415 / 2.0
    # Lower bound
    if nll_0 <= target:
        ci_lo = 0.0
    else:
        lo, hi = 0.0, s2_mle
        vp_w = vp_mle
        for _ in range(10):
            mid = 0.5 * (lo + hi)
            nm, vp_w = prof_at(mid, vp_w)
            if nm > target:
                lo = mid
            else:
                hi = mid
        ci_lo = float(0.5 * (lo + hi))
    # Upper bound
    lo = s2_mle
    hi = max(s2_mle * 3.0, 0.004)
    vp_w = vp_mle
    nh, vp_w = prof_at(hi, vp_w)
    while nh < target and hi < 0.2:
        lo = hi
        hi *= 2.0
        nh, vp_w = prof_at(hi, vp_w)
    for _ in range(10):
        mid = 0.5 * (lo + hi)
        nm, vp_w = prof_at(mid, vp_w)
        if nm < target:
            lo = mid
        else:
            hi = mid
    ci_hi = float(0.5 * (lo + hi))

    return {
        "tau_s_yr": float(tau_s),
        "trend_deg": int(trend_deg),
        "sigma_s2_mle_Sv2_per_yr": s2_mle,
        "sigma_s2_ci95": [ci_lo, ci_hi],
        "ratio_to_fw_assumption": float(s2_mle / ref_sigma_s2),
        "v_fast_mle": vp_mle[0],
        "phi_fast_mle": vp_mle[1],
        "two_dLL_vs_zero": float(max(0.0, 2.0 * (nll_0 - nll_mle))),
        "two_dLL_vs_fw_assumption": float(max(0.0, 2.0 * (nll_ref - nll_mle))),
    }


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
    m_mc = (f >= 1.0 / 200.0) & (f <= 1.0 / 10.0)
    peak_mc = float(1.0 / f[m_mc][np.argmax(P[m_mc])]) if np.any(m_mc) else np.nan
    peak_all = float(1.0 / f[1 + np.argmax(P[1:])]) if len(P) > 2 else np.nan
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
    plus Fluctuation-Dissipation noise covariance Q = -(J C(0) + C(0) J^T) and physical-units
    projection of the slowest eigenmode onto variable 0 (Psi_26N).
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
    evals, evecs = np.linalg.eig(J)
    order = np.argsort(-evals.real)
    evals = evals[order]
    evecs = evecs[:, order]
    Vinv = np.linalg.inv(evecs)
    left_slow = np.abs(Vinv[0, :])
    left_slow /= np.linalg.norm(left_slow)
    right_slow = np.abs(evecs[:, 0])
    right_slow /= np.linalg.norm(right_slow)
    u0 = Vinv[0, :].conj()
    v0 = evecs[:, 0]
    cos_theta = float(np.abs(np.vdot(u0, v0)) / (np.linalg.norm(u0) * np.linalg.norm(v0)))
    proj_slow = np.real(Z @ Vinv[0, :])
    proj_ar1 = float(np.corrcoef(proj_slow[:-1], proj_slow[1:])[0, 1])

    # Physical-units slow-mode diffusivity and modal variance projected onto variable 0 (Psi_26N)
    u0_row = Vinv[0, :]
    v0_var0 = evecs[0, 0]
    q00 = float(np.real(u0_row @ Q @ u0_row.conj()))
    var_a0 = float(np.real(u0_row @ C0 @ u0_row.conj()))
    sigma_var0_slow2_phys = float((stds[0] ** 2) * (abs(v0_var0) ** 2) * q00)
    var_var0_slow_phys = float((stds[0] ** 2) * (abs(v0_var0) ** 2) * var_a0)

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
        "slow_proj_std_standardized": float(np.std(proj_slow, ddof=1)),
        "slow_proj_ar1": proj_ar1,
        "var0_slow_diffusivity_phys": sigma_var0_slow2_phys,
        "var0_slow_variance_phys": var_var0_slow_phys,
        "var0_total_variance_phys": float(stds[0] ** 2),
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

    P50 = y_qe[:1650].reshape(33, 50).mean(axis=1)
    W50 = W_tot[:1650].reshape(33, 50).mean(axis=1)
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
        dw_dt = detrend_poly(dw, deg=1)
        msd_W[f"lag_{lag}yr"] = float(np.var(dw_dt, ddof=1) / lag)
    sigma_W2 = float(np.median([msd_W[f"lag_{k}yr"] for k in [5, 10, 15, 20]]))
    sigma_W2_dp = float(np.var(detrend_poly(W_dp[10:] - W_dp[:-10], 1), ddof=1) / 10.0)

    # Direct exponential fits to branched runs relaxing to equilibrium (with residual MBB b=30 yr 95% CIs)
    rng_mbb = np.random.default_rng(1633)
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
            # Residual moving-block bootstrap (b=30 yr, B=250) for autocorrelation-aware 95% CI
            yhat = arr + res.fun
            resid = arr - yhat
            n_r, b_r = len(arr), 30
            nb_r = int(np.ceil(n_r / b_r))
            taus_b = np.empty(250, dtype=float)
            for ib in range(250):
                st = rng_mbb.integers(0, n_r - b_r + 1, size=nb_r)
                idx = np.concatenate([np.arange(s, s + b_r) for s in st])[:n_r]
                yb = yhat + resid[idx]
                rb = optimize.least_squares(
                    lambda p: p[0] + p[1] * np.exp(-tt / np.exp(p[2])) - yb,
                    res.x, bounds=([-np.inf, -np.inf, np.log(5.0)], [np.inf, np.inf, np.log(1000.0)])
                )
                taus_b[ib] = float(np.exp(rb.x[2]))
            res_fix = optimize.least_squares(
                lambda p: y_end + p[0] * np.exp(-tt / np.exp(p[1])) - arr,
                [y_beg - y_end, np.log(150.0)],
                bounds=([-np.inf, np.log(5.0)], [np.inf, np.log(1000.0)])
            )
            rf[vtag] = {
                "FH": fh, "y0": float(yinf + A), "y_inf": float(yinf),
                "tau_relax_yr": tau, "se_tau_iid_yr": se_tau,
                "tau_mbb30_ci95_yr": [float(np.percentile(taus_b, 2.5)), float(np.percentile(taus_b, 97.5))],
                "hit_upper_bound_1000yr": bool(tau > 990.0),
                "tau_fixed_yinf_yr": float(np.exp(res_fix.x[1])),
            }
        relax_fits[nm] = rf

    collapse_times = {}
    for nm, fh in [("1600_QE", 0.480), ("1650_QE", 0.495), ("1700_QE", 0.510), ("1700_1650", 0.510)]:
        arr = data[f"cesm_br_{nm}_psi"]
        idx6 = np.where(arr < 6.0)[0]
        t_coll = int(idx6[0]) if len(idx6) else -1
        collapse_times[nm] = {"FH": fh, "init_Psi20": float(np.mean(arr[:20])), "yr_to_below_6Sv": t_coll}

    # 1-box thermodynamic fold timescale prediction tau_slow(F_H) = (C_W / eff) * |dPsi_bar / dF_H|
    # Note: uses calibrated illustrative fold parameters (A=8.0 Sv^(1/2), Fc=0.505 Sv) and systematically
    # underpredicts direct recovery fits by ~3-4x (41, 100, 117 yr vs 178, 295, >440 yr).
    A_fold, Fc_fold, eff_surf = 8.0, 0.505, 1.02
    thermo_tau = {}
    for fh in [0.0, 0.180, 0.450, 0.465, 0.480, 0.495]:
        dpsi_dF = A_fold / (2.0 * np.sqrt(Fc_fold - fh))
        tau_pred = (C_W_all / eff_surf) * dpsi_dF
        thermo_tau[f"FH_{fh:.3f}"] = {"dPsi_dFH": float(dpsi_dF), "tau_slow_pred_yr": float(tau_pred)}

    # Explicit ratio of fitted recovery times to 1-box thermodynamic predictions
    relax_vs_thermo_ratios = {
        "0600_QE_FH0.180": {
            "pred_yr": thermo_tau["FH_0.180"]["tau_slow_pred_yr"],
            "fit_Psi_yr": relax_fits["0600_QE"]["Psi"]["tau_relax_yr"],
            "ratio_Psi_over_pred": float(relax_fits["0600_QE"]["Psi"]["tau_relax_yr"] / thermo_tau["FH_0.180"]["tau_slow_pred_yr"]),
            "fit_FovS_yr": relax_fits["0600_QE"]["FovS"]["tau_relax_yr"],
            "ratio_FovS_over_pred": float(relax_fits["0600_QE"]["FovS"]["tau_relax_yr"] / thermo_tau["FH_0.180"]["tau_slow_pred_yr"]),
        },
        "1500_QE_FH0.450": {
            "pred_yr": thermo_tau["FH_0.450"]["tau_slow_pred_yr"],
            "fit_Psi_yr": relax_fits["1500_QE"]["Psi"]["tau_relax_yr"],
            "ratio_Psi_over_pred": float(relax_fits["1500_QE"]["Psi"]["tau_relax_yr"] / thermo_tau["FH_0.450"]["tau_slow_pred_yr"]),
            "fit_Psi_fixed_yinf_yr": relax_fits["1500_QE"]["Psi"]["tau_fixed_yinf_yr"],
            "fit_FovS_yr": relax_fits["1500_QE"]["FovS"]["tau_relax_yr"],
            "ratio_FovS_over_pred": float(relax_fits["1500_QE"]["FovS"]["tau_relax_yr"] / thermo_tau["FH_0.450"]["tau_slow_pred_yr"]),
        },
        "1550_QE_FH0.465": {
            "pred_yr": thermo_tau["FH_0.465"]["tau_slow_pred_yr"],
            "fit_Psi_fixed_yinf_yr": relax_fits["1550_QE"]["Psi"]["tau_fixed_yinf_yr"],
            "ratio_Psi_fixed_over_pred": float(relax_fits["1550_QE"]["Psi"]["tau_fixed_yinf_yr"] / thermo_tau["FH_0.465"]["tau_slow_pred_yr"]),
            "fit_FovS_yr": relax_fits["1550_QE"]["FovS"]["tau_relax_yr"],
            "ratio_FovS_over_pred": float(relax_fits["1550_QE"]["FovS"]["tau_relax_yr"] / thermo_tau["FH_0.465"]["tau_slow_pred_yr"]),
        },
    }

    # ------------------------------------------------------------------
    # 2. Conditional Freshwater-Projection Budget & Noise-Amplitude Sensitivity
    # ------------------------------------------------------------------
    sigma_psi_slow2 = sigma_W2 / (C_W_all ** 2)         # 1.22e-4 Sv^2/yr (conditional on delta_Psi_slow = -delta_W/C_W)
    sigma_psi_slow2_hi = sigma_W2 / (C_W_early ** 2)    # 5.92e-4 Sv^2/yr (early C_W = 2.70 yr)
    pi_late = data["cesm_pi_psi26_cal"][1500:2950]
    pi_late_dt1 = detrend_poly(pi_late, 1)
    var_fast = float(np.var(pi_late_dt1, ddof=1))
    ar1_fast = float(np.corrcoef(pi_late_dt1[:-1], pi_late_dt1[1:])[0, 1])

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

    tau_detect = float(2.0 * var_fast / sigma_psi_slow2)
    tau_detect_hi = float(2.0 * var_fast / sigma_psi_slow2_hi)
    dF_detect = float(((C_W_all * A_fold) / (2.0 * eff_surf * tau_detect)) ** 2)
    var_inf_180 = float(0.5 * sigma_psi_slow2 * 180.0)
    var_inf_400 = float(0.5 * sigma_psi_slow2 * 400.0)
    drho1_inf = float(((var_inf_400 - var_inf_180) / (var_fast + var_inf_400)) * (1.0 - ar1_fast))

    out["capacitance_and_relaxation"] = {
        "C_W_all_yr": C_W_all, "C_W_early_yr": C_W_early, "C_W_late_yr": C_W_late,
        "C_W_deep_yr": C_W_dp, "C_W_S_Sv_yr_per_gkg": C_W_S,
        "msd_W_by_lag": msd_W,
        "sigma_W2_Sv2_yr": sigma_W2, "sigma_W2_deep_Sv2_yr": sigma_W2_dp,
        "sigma_psi_slow2_conditional_fw_Sv2_per_yr": float(sigma_psi_slow2),
        "sigma_psi_slow2_hiCW_Sv2_per_yr": float(sigma_psi_slow2_hi),
        "var_fast_PI_Sv2": var_fast, "ar1_fast_PI": ar1_fast,
        "direct_relaxation_fits": relax_fits,
        "collapse_times": collapse_times,
        "thermo_tau_slow_pred": thermo_tau,
        "relax_vs_thermo_ratios": relax_vs_thermo_ratios,
        "finite_window_csd_budget_conditional_fw": fw_budget,
        "infinite_window_var_tau180_conditional_fw": var_inf_180,
        "infinite_window_var_tau400_conditional_fw": var_inf_400,
        "infinite_window_delta_rho1_180_to_400_conditional_fw": drho1_inf,
        "tau_detect_conditional_fw_yr": tau_detect,
        "tau_detect_hiCW_yr": tau_detect_hi,
        "dF_detect_conditional_fw_Sv": dF_detect,
    }

    # ------------------------------------------------------------------
    # 3. Direct Tests Against CESM AMOC Data of sigma_{Psi,slow}^2 = sigma_W^2 / C_W^2
    # ------------------------------------------------------------------
    # 3a. Direct fluctuation coupling delta_Psi(26N) vs delta_W in CESM_QE
    incr_coupling = {}
    for lag in [1, 5, 10, 20, 50, 100]:
        dP = detrend_poly(y_qe[lag:] - y_qe[:-lag], 1)
        dW = detrend_poly(W_tot[lag:] - W_tot[:-lag], 1)
        incr_coupling[f"lag_{lag}yr"] = {
            "corr_dPsi_dW": float(np.corrcoef(dP, dW)[0, 1]),
            "slope_dPsi_dW": float(np.cov(dP, dW, ddof=1)[0, 1] / np.var(dW, ddof=1)),
            "expected_slope_minus_1_over_CW": float(-1.0 / C_W_all),
        }

    subwin_coupling = {}
    ker20 = np.ones(20) / 20.0
    for a, b in [(0, 400), (400, 800), (800, 1200), (1200, 1600), (1300, 1700)]:
        p = detrend_poly(y_qe[a:b], 2)
        w = detrend_poly(W_tot[a:b], 2)
        pm = np.convolve(p, ker20, mode="valid")
        wm = np.convolve(w, ker20, mode="valid")
        vp_ma = float(np.var(pm, ddof=1))
        vw_cw2 = float(np.var(wm, ddof=1) / (C_W_all ** 2))
        subwin_coupling[f"yr_{a}_{b}"] = {
            "var_Psi_ma20": vp_ma,
            "var_W_ma20_over_CW2": vw_cw2,
            "var_ratio_Psi_over_W_proj": float(vp_ma / vw_cw2),
            "corr_raw": float(np.corrcoef(p, w)[0, 1]),
            "corr_ma20": float(np.corrcoef(pm, wm)[0, 1]),
            "slope_ma20": float(np.cov(pm, wm, ddof=1)[0, 1] / np.var(wm, ddof=1)),
        }

    f_c, Cxy = signal.coherence(detrend_poly(y_qe, 3), detrend_poly(W_tot, 3), fs=1.0, nperseg=256)
    coherence_bands = {}
    for tlo, thi in [(5, 20), (20, 60), (60, 260)]:
        m = (f_c >= 1.0 / thi) & (f_c <= 1.0 / tlo)
        coherence_bands[f"T_{tlo}_{thi}yr"] = {
            "mean_coherence": float(np.mean(Cxy[m])),
            "max_coherence": float(np.max(Cxy[m])),
        }

    # 3b. Exact two-component Gaussian state-space (GLS-Kalman) MLE on PI_control & stationary branches
    on_keys = [("0600_QE", 0.180), ("1500_QE", 0.450), ("1550_QE", 0.465), ("1600_1550", 0.480), ("1650_1600", 0.495)]
    stat5_300 = [data[f"cesm_br_{nm}_psi"][-300:] for nm, _ in on_keys]
    stat4_300 = [data[f"cesm_br_{nm}_psi"][-300:] for nm in ["0600_QE", "1500_QE", "1600_1550", "1650_1600"]]
    near2_300 = [data[f"cesm_br_{nm}_psi"][-300:] for nm in ["1600_1550", "1650_1600"]]
    near2_502 = [data[f"cesm_br_{nm}_psi"] for nm in ["1600_1550", "1650_1600"]]

    kalman_mle = {
        "PI_1500_2950_deg0_tau180": profile_kalman_sigma_s2([pi_late], 180.0, trend_deg=0, ref_sigma_s2=sigma_psi_slow2),
        "PI_1500_2950_deg1_tau100": profile_kalman_sigma_s2([pi_late], 100.0, trend_deg=1, ref_sigma_s2=sigma_psi_slow2),
        "PI_1500_2950_deg1_tau180": profile_kalman_sigma_s2([pi_late], 180.0, trend_deg=1, ref_sigma_s2=sigma_psi_slow2),
        "PI_1500_2950_deg1_tau300": profile_kalman_sigma_s2([pi_late], 300.0, trend_deg=1, ref_sigma_s2=sigma_psi_slow2),
        "Stat5_last300_deg1_tau100": profile_kalman_sigma_s2(stat5_300, 100.0, trend_deg=1, ref_sigma_s2=sigma_psi_slow2),
        "Stat5_last300_deg1_tau180": profile_kalman_sigma_s2(stat5_300, 180.0, trend_deg=1, ref_sigma_s2=sigma_psi_slow2),
        "Stat5_last300_deg1_tau300": profile_kalman_sigma_s2(stat5_300, 300.0, trend_deg=1, ref_sigma_s2=sigma_psi_slow2),
        "Stat4_no1550_last300_deg0_tau180": profile_kalman_sigma_s2(stat4_300, 180.0, trend_deg=0, ref_sigma_s2=sigma_psi_slow2),
        "Stat4_no1550_last300_deg1_tau180": profile_kalman_sigma_s2(stat4_300, 180.0, trend_deg=1, ref_sigma_s2=sigma_psi_slow2),
        "NearFc2_last300_deg0_tau180": profile_kalman_sigma_s2(near2_300, 180.0, trend_deg=0, ref_sigma_s2=sigma_psi_slow2),
        "NearFc2_last300_deg1_tau180": profile_kalman_sigma_s2(near2_300, 180.0, trend_deg=1, ref_sigma_s2=sigma_psi_slow2),
        "NearFc2_full502_deg0_tau180": profile_kalman_sigma_s2(near2_502, 180.0, trend_deg=0, ref_sigma_s2=sigma_psi_slow2),
        "NearFc2_full502_deg1_tau180": profile_kalman_sigma_s2(near2_502, 180.0, trend_deg=1, ref_sigma_s2=sigma_psi_slow2),
    }

    # 3b-bis. Frequency-domain Whittle MLE cross-checks (AR(1)+OU and AR(2)+OU)
    def whittle_ar1_ou(series_list, vf, phif, sigs2, tau_s=180.0):
        if not (0.05 <= vf <= 2.0 and -0.5 <= phif <= 0.95 and 0.0 <= sigs2 <= 0.5):
            return 1e12
        phi_s = np.exp(-1.0 / tau_s)
        vs = 0.5 * sigs2 * tau_s
        tot = 0.0
        for y in series_list:
            yd = detrend_poly(y, 1)
            n = len(yd)
            fft_y = np.fft.rfft(yd)[1:-1]
            I_k = (np.abs(fft_y) ** 2) / n
            w = 2.0 * np.pi * np.arange(1, len(I_k) + 1) / n
            S_f = vf * (1.0 - phif ** 2) / (1.0 + phif ** 2 - 2.0 * phif * np.cos(w))
            S_s = vs * (1.0 - phi_s ** 2) / (1.0 + phi_s ** 2 - 2.0 * phi_s * np.cos(w))
            S_tot = S_f + S_s
            tot += float(np.sum(np.log(S_tot) + I_k / S_tot))
        return tot

    def whittle_ar2_ou(y, sig_e2, a1, a2, sigs2, tau_s=180.0):
        if not (sig_e2 > 0.01 and a2 > -0.98 and (a1 + a2) < 0.98 and (a2 - a1) < 0.98 and 0.0 <= sigs2 <= 0.5):
            return 1e12
        yd = detrend_poly(y, 1)
        n = len(yd)
        fft_y = np.fft.rfft(yd)[1:-1]
        I_k = (np.abs(fft_y) ** 2) / n
        w = 2.0 * np.pi * np.arange(1, len(I_k) + 1) / n
        denom = np.abs(1.0 - a1 * np.exp(-1j * w) - a2 * np.exp(-2j * w)) ** 2
        S_f = sig_e2 / denom
        phi_s = np.exp(-1.0 / tau_s)
        vs = 0.5 * sigs2 * tau_s
        S_s = vs * (1.0 - phi_s ** 2) / (1.0 + phi_s ** 2 - 2.0 * phi_s * np.cos(w))
        S_tot = S_f + S_s
        return float(np.sum(np.log(S_tot) + I_k / S_tot))

    whittle_checks = {}
    for wtag, slist in [("PI_1500_2950_AR1_OU", [pi_late]), ("Stat5_last300_AR1_OU", stat5_300)]:
        rw = optimize.minimize(
            lambda p: whittle_ar1_ou(slist, p[0], p[1], np.exp(p[2]), 180.0) if -14 < p[2] < -1 else 1e12,
            [0.32, 0.23, np.log(0.0018)], method="Nelder-Mead"
        )
        rw_ref = optimize.minimize(lambda p: whittle_ar1_ou(slist, p[0], p[1], sigma_psi_slow2, 180.0), [0.32, 0.23], method="Nelder-Mead")
        whittle_checks[wtag] = {
            "sigma_s2_mle_Sv2_per_yr": float(np.exp(rw.x[2])),
            "two_dLL_vs_fw_assumption": float(max(0.0, 2.0 * (rw_ref.fun - rw.fun))),
        }
    rw2 = optimize.minimize(
        lambda p: whittle_ar2_ou(pi_late, p[0], p[1], p[2], np.exp(p[3]), 180.0) if -14 < p[3] < -1 else 1e12,
        [0.25, 0.25, -0.05, np.log(0.0018)], method="Nelder-Mead"
    )
    rw2_ref = optimize.minimize(lambda p: whittle_ar2_ou(pi_late, p[0], p[1], p[2], sigma_psi_slow2, 180.0), [0.25, 0.25, -0.05], method="Nelder-Mead")
    whittle_checks["PI_1500_2950_AR2_OU"] = {
        "sigma_s2_mle_Sv2_per_yr": float(np.exp(rw2.x[3])),
        "a1": float(rw2.x[1]), "a2": float(rw2.x[2]),
        "two_dLL_vs_fw_assumption": float(max(0.0, 2.0 * (rw2_ref.fun - rw2.fun))),
    }

    # 3b-ter. Exact time-domain 3-component ML/REML test: AR(1) + damped centennial oscillator + real OU(180 yr)
    # Uses exact Levinson-Durbin for N>600 and exact LAPACK Cholesky for N<=600 (zero pre-detrending bias!).
    def acf_ar1(lags, vf, phif):
        return vf * (phif ** lags)

    def acf_ou(lags, sigs2, tau_s):
        if sigs2 <= 0.0:
            return np.zeros_like(lags, dtype=float)
        return (0.5 * sigs2 * tau_s) * (np.exp(-1.0 / tau_s) ** lags)

    def acf_osc(lags, vo, Tosc, g):
        if vo <= 0.0:
            return np.zeros_like(lags, dtype=float)
        r = np.exp(-g)
        w0 = 2.0 * np.pi / Tosc
        sw0 = np.sin(w0)
        if abs(sw0) < 1e-8:
            return vo * (r ** lags) * (1.0 + lags * (1.0 - r * r) / (1.0 + r * r))
        c = ((1.0 - r * r) / (1.0 + r * r)) * (np.cos(w0) / sw0)
        return vo * (r ** lags) * (np.cos(lags * w0) + c * np.sin(lags * w0))

    def exact_toeplitz_nll(y, YX, idx_or_none, gamma_vec, reml=True):
        n = len(y)
        g = gamma_vec[:n]
        if idx_or_none is not None:
            try:
                L = linalg.cholesky(g[idx_or_none], lower=True, check_finite=False)
            except linalg.LinAlgError:
                return 1e12
            logdet = 2.0 * float(np.sum(np.log(np.diag(L))))
            Z = linalg.solve_triangular(L, YX, lower=True, check_finite=False)
            zy, ZX = Z[:, 0], Z[:, 1:]
            G_xx, G_xy, G_yy = ZX.T @ ZX, ZX.T @ zy, float(np.dot(zy, zy))
        else:
            g0 = g[0]
            if g0 <= 1e-15:
                return 1e12
            r = g / g0
            a = np.empty(n, dtype=float)
            v = 1.0
            logdet = np.log(g0)
            for k in range(1, n):
                if k == 1:
                    lam = -r[1]
                    a[0] = lam
                else:
                    lam = -(r[k] + np.dot(a[:k - 1], r[k - 1:0:-1])) / v
                    a[:k - 1] = a[:k - 1] + lam * a[k - 2::-1]
                    a[k - 1] = lam
                v *= (1.0 - lam * lam)
                if v <= 1e-15:
                    return 1e12
                logdet += np.log(v * g0)
            invS_YX = linalg.solve_toeplitz(g, YX, check_finite=False)
            G = YX.T @ invS_YX
            G_xx, G_xy, G_yy = G[1:, 1:], G[1:, 0], float(G[0, 0])
        try:
            Lx = linalg.cholesky(G_xx, lower=True, check_finite=False)
        except linalg.LinAlgError:
            return 1e12
        u = linalg.solve_triangular(Lx, G_xy, lower=True, check_finite=False)
        quad = G_yy - float(np.dot(u, u))
        if reml:
            return float(0.5 * (logdet + 2.0 * float(np.sum(np.log(np.diag(Lx)))) + max(quad, 0.0)))
        return float(0.5 * (logdet + max(quad, 0.0)))

    def fit_3comp_osc_vs_ou(series_list, reml=True):
        nmax = max(len(y) for y in series_list)
        lags = np.arange(nmax, dtype=float)
        pre = []
        ffts = []
        for y in series_list:
            n = len(y)
            YX = np.column_stack([y, np.vander(np.linspace(-1.0, 1.0, n), 2)])
            idx = np.abs(np.arange(n)[:, None] - np.arange(n)[None, :]) if n <= 600 else None
            pre.append((y, YX, idx))
            yd = detrend_poly(y, 1)
            ffts.append((2.0 * np.pi * np.arange(1, n // 2) / n, (np.abs(np.fft.rfft(yd)[1:n // 2]) ** 2) / n))

        def tot_nll(g):
            return sum(exact_toeplitz_nll(y, YX, idx, g, reml) for y, YX, idx in pre)

        def wm2(p):
            vf, phif, lvo, Tosc, lg = p
            if not (0.05 < vf < 2 and -0.5 < phif < 0.95 and -10 < lvo < 0 and 60 < Tosc < 600 and np.log(5e-4) < lg < np.log(0.15)):
                return 1e12
            vo, g = np.exp(lvo), np.exp(lg)
            r = np.exp(-g)
            w0 = 2.0 * np.pi / Tosc
            a1, a2 = 2.0 * r * np.cos(w0), -r * r
            dv = (1.0 + a2) * ((1.0 - a2) ** 2 - a1 ** 2)
            if dv <= 1e-12:
                return 1e12
            se2 = vo * dv / (1.0 - a2)
            tot = 0.0
            for w, Ik in ffts:
                Sf = vf * (1.0 - phif ** 2) / (1.0 + phif ** 2 - 2.0 * phif * np.cos(w))
                So = se2 / np.maximum(np.abs(1.0 - a1 * np.exp(-1j * w) - a2 * np.exp(-2j * w)) ** 2, 1e-15)
                S = Sf + So
                tot += float(np.sum(np.log(S) + Ik / S))
            return tot

        bestw = min(
            (optimize.minimize(wm2, [0.30, 0.23, np.log(0.06), T0, np.log(0.012)], method="Nelder-Mead") for T0 in [165.0, 210.0, 280.0]),
            key=lambda r: r.fun
        )
        b1 = [(0.05, 2.0), (-0.5, 0.95), (-16.0, -1.0), (np.log(10.0), np.log(1000.0))]
        r1f = optimize.minimize(
            lambda p: tot_nll(acf_ar1(lags, p[0], p[1]) + acf_ou(lags, np.exp(p[2]), np.exp(p[3]))),
            [0.30, 0.23, np.log(0.0022), np.log(60.0)], method="L-BFGS-B", bounds=b1, options={"ftol": 1e-8}
        )
        b2 = [(0.05, 2.0), (-0.5, 0.95), (-12.0, 0.0), (60.0, 600.0), (np.log(5e-4), np.log(0.15))]
        r2_starts = [bestw.x]
        if nmax <= 600:
            r2_starts.append([0.32, 0.22, np.log(0.10), 500.0, np.log(0.03)])
        r2 = min(
            (optimize.minimize(
                lambda p: tot_nll(acf_ar1(lags, p[0], p[1]) + acf_osc(lags, np.exp(p[2]), p[3], np.exp(p[4]))),
                st, method="L-BFGS-B", bounds=b2, options={"ftol": 1e-8}
            ) for st in r2_starts),
            key=lambda r: r.fun
        )
        grid = [0.0, float(sigma_psi_slow2), 3e-4, 5e-4, 1.0e-3, 1.6e-3, 2.5e-3, 3.5e-3]
        vals = [(0.0, float(r2.fun))]
        pw = r2.x
        for s2 in grid[1:]:
            r3 = optimize.minimize(
                lambda p: tot_nll(acf_ar1(lags, p[0], p[1]) + acf_osc(lags, np.exp(p[2]), p[3], np.exp(p[4])) + acf_ou(lags, s2, 180.0)),
                pw, method="L-BFGS-B", bounds=b2, options={"ftol": 1e-8, "maxiter": 40}
            )
            r1s = optimize.minimize(
                lambda p: tot_nll(acf_ar1(lags, p[0], p[1]) + acf_ou(lags, s2, 180.0)),
                [r2.x[0], r2.x[1]], method="L-BFGS-B", bounds=b1[:2], options={"ftol": 1e-8}
            )
            fbest = min(float(r3.fun), float(r1s.fun))
            if float(r3.fun) <= float(r1s.fun):
                pw = r3.x
            vals.append((s2, fbest))
        m_s2, m_nl = min(vals, key=lambda kv: kv[1])
        d2 = [(s2, float(2.0 * (nl - m_nl))) for s2, nl in vals]
        hi95 = grid[-1]
        for i in range(len(d2) - 1):
            if d2[i][1] <= 3.8415 < d2[i + 1][1]:
                hi95 = d2[i][0] + (3.8415 - d2[i][1]) / (d2[i + 1][1] - d2[i][1]) * (d2[i + 1][0] - d2[i][0])
                break
        return {
            "method": "REML" if reml else "ML",
            "two_dLL_osc_vs_ou_free": float(2.0 * (r1f.fun - r2.fun)),
            "delta_AIC_osc_vs_ou_free": float(2.0 * (r1f.fun - r2.fun) - 2.0),
            "osc_T_yr": float(r2.x[3]),
            "osc_damp_tau_yr": float(1.0 / np.exp(r2.x[4])),
            "osc_var_Sv2": float(np.exp(r2.x[2])),
            "m3_sigma_ou2_grid_min": float(m_s2),
            "m3_sigma_ou2_ci95_upper": float(hi95),
            "m3_profile_two_dLL": {f"{s2:.5f}": d for s2, d in d2},
        }

    osc_vs_ou = {
        "PI_1500_2950_ML": fit_3comp_osc_vs_ou([pi_late], reml=False),
        "PI_1500_2950_REML": fit_3comp_osc_vs_ou([pi_late], reml=True),
        "Stat5_last300_ML": fit_3comp_osc_vs_ou(stat5_300, reml=False),
        "Stat5_last300_REML": fit_3comp_osc_vs_ou(stat5_300, reml=True),
    }

    # Cross-latitude coherence (26N vs 34S), empirical 150-yr chunk-mean SD, and multi-scale Var_p1(L) in PI_control
    pi34_late = data["cesm_pi_psi_34S_max"][1500:2950]
    f_lat, C_lat = signal.coherence(detrend_poly(pi_late, 1), detrend_poly(pi34_late, 1), fs=1.0, nperseg=512)
    m_cent = (f_lat >= 1.0 / 512.0) & (f_lat <= 1.0 / 150.0)
    pi_150_chunks = np.array([np.mean(pi_late[k * 150:(k + 1) * 150]) for k in range(9)])
    multiscale_var_p1 = {}
    for L_ms in [20, 50, 70, 100, 150, 200, 300, 480]:
        nw = len(pi_late_dt1) // L_ms
        obs_v = float(np.mean([np.var(detrend_poly(pi_late_dt1[j * L_ms:(j + 1) * L_ms], 1), ddof=0) for j in range(nw)]))
        # Compare against AR(1)+Osc(208y) REML fit and pure fast AR(1)
        lags_ms = np.arange(L_ms, dtype=float)
        idx_ms = np.abs(np.arange(L_ms)[:, None] - np.arange(L_ms)[None, :])
        Q_ms, _ = np.linalg.qr(np.column_stack([np.ones(L_ms), np.linspace(-1.0, 1.0, L_ms)]))
        g_ar1_ms = var_fast * (ar1_fast ** lags_ms)
        g_osc_ms = acf_ar1(lags_ms, kalman_mle["PI_1500_2950_deg1_tau180"]["v_fast_mle"], kalman_mle["PI_1500_2950_deg1_tau180"]["phi_fast_mle"]) + acf_osc(
            lags_ms, osc_vs_ou["PI_1500_2950_REML"]["osc_var_Sv2"],
            osc_vs_ou["PI_1500_2950_REML"]["osc_T_yr"], 1.0 / osc_vs_ou["PI_1500_2950_REML"]["osc_damp_tau_yr"]
        )
        v_ar1_ms = float(g_ar1_ms[0] - np.trace(Q_ms.T @ g_ar1_ms[idx_ms] @ Q_ms) / L_ms)
        v_osc_ms = float(g_osc_ms[0] - np.trace(Q_ms.T @ g_osc_ms[idx_ms] @ Q_ms) / L_ms)
        multiscale_var_p1[f"L_{L_ms}yr"] = {"obs": obs_v, "ar1_only": v_ar1_ms, "ar1_plus_osc208": v_osc_ms}
    # Contrast with finite-window detrended variance of CESM1's ~208-yr damped oscillator under Hopf-like slowing
    # (fixed innovation variance matched to PI_control REML, slowing tau_damp from 77.1 -> 150 -> 300 -> 600 yr)
    T_osc_pi = osc_vs_ou["PI_1500_2950_REML"]["osc_T_yr"]
    td_pi = osc_vs_ou["PI_1500_2950_REML"]["osc_damp_tau_yr"]
    v_osc_pi = osc_vs_ou["PI_1500_2950_REML"]["osc_var_Sv2"]
    w0_pi = 2.0 * np.pi / T_osc_pi
    r_ref = np.exp(-1.0 / td_pi)
    a1_ref, a2_ref = 2.0 * r_ref * np.cos(w0_pi), -(r_ref ** 2)
    sig_e2_osc = v_osc_pi * (1.0 + a2_ref) * ((1.0 - a2_ref) ** 2 - a1_ref ** 2) / (1.0 - a2_ref)
    osc_hopf_contrast = {}
    for L_hc in [70, 200]:
        lags_hc = np.arange(L_hc, dtype=float)
        idx_hc = np.abs(np.arange(L_hc)[:, None] - np.arange(L_hc)[None, :])
        Q1_hc, _ = np.linalg.qr(np.vander(np.linspace(-1.0, 1.0, L_hc), 2))
        Q2_hc, _ = np.linalg.qr(np.vander(np.linspace(-1.0, 1.0, L_hc), 3))
        rows_hc = {}
        for td_val in [td_pi, 150.0, 300.0, 600.0]:
            r_v = np.exp(-1.0 / td_val)
            a1_v, a2_v = 2.0 * r_v * np.cos(w0_pi), -(r_v ** 2)
            v_inf_v = sig_e2_osc * (1.0 - a2_v) / ((1.0 + a2_v) * ((1.0 - a2_v) ** 2 - a1_v ** 2))
            g_v = acf_osc(lags_hc, v_inf_v, T_osc_pi, 1.0 / td_val)
            S_v = g_v[idx_hc]
            vp1 = float(g_v[0] - np.trace(Q1_hc.T @ S_v @ Q1_hc) / L_hc)
            vp2 = float(g_v[0] - np.trace(Q2_hc.T @ S_v @ Q2_hc) / L_hc)
            rows_hc[f"tau_damp_{int(round(td_val))}y"] = {
                "var_inf": float(v_inf_v),
                "var_p1": vp1, "pct_var_fast_p1": float(100.0 * vp1 / var_fast),
                "var_p2": vp2, "pct_var_fast_p2": float(100.0 * vp2 / var_fast),
            }
        osc_hopf_contrast[f"L_{L_hc}yr"] = rows_hc

    pi_centennial_diagnostics = {
        "coherence_26N_34S_150_512yr_mean": float(np.mean(C_lat[m_cent])),
        "coherence_26N_34S_150_512yr_max": float(np.max(C_lat[m_cent])),
        "empirical_PI_9x150yr_mean_sd_raw_Sv": float(np.std(pi_150_chunks, ddof=1)),
        "empirical_PI_9x150yr_mean_sd_dt1_Sv": float(np.std(detrend_poly(pi_150_chunks, 1), ddof=1)),
        "multiscale_var_p1": multiscale_var_p1,
        "oscillator_hopf_slowing_contrast": osc_hopf_contrast,
    }

    # 3c. Explicit noise-amplitude sensitivity table for finite-window caps and tau_detect
    noise_cases = [
        ("fw_proj_CW5.95", "sigma_W^2 / C_W^2 (C_W=5.95 yr, conditional)", float(sigma_psi_slow2)),
        ("pi_3comp_reml_hi95", "PI_control 3-comp (AR1+Osc+OU) REML 95% upper", float(osc_vs_ou["PI_1500_2950_REML"]["m3_sigma_ou2_ci95_upper"])),
        ("fw_proj_earlyCW2.70", "sigma_W^2 / C_W^2 (early C_W=2.70 yr)", float(sigma_psi_slow2_hi)),
        ("part4_and_stat5_mle", "Direct 2-comp Stat5 MLE / Part IV power noise", 0.00160),
        ("pi1450_mle_tau180", "Direct 2-comp PI_control MLE (tau=180 yr)", float(kalman_mle["PI_1500_2950_deg1_tau180"]["sigma_s2_mle_Sv2_per_yr"])),
        ("stat5_3comp_reml_hi95", "Stat5 hosed 3-comp REML 95% upper bound", float(osc_vs_ou["Stat5_last300_REML"]["m3_sigma_ou2_ci95_upper"])),
        ("empirical_ci95_hi", "Direct 2-comp PI_control 95% CI upper bound", float(kalman_mle["PI_1500_2950_deg1_tau180"]["sigma_s2_ci95"][1])),
        ("upper_5e-3", "Sensitivity upper test (5e-3 Sv^2/yr)", 0.00500),
        ("upper_1e-2", "Sensitivity upper test (1e-2 Sv^2/yr)", 0.01000),
    ]
    noise_sensitivity = []
    for tag, desc, s2 in noise_cases:
        cap70_p1 = 100.0 * s2 * 70.0 * (1.0 / 15.0) / var_fast
        cap200_p1 = 100.0 * s2 * 200.0 * (1.0 / 15.0) / var_fast
        cap200_p2 = 100.0 * s2 * 200.0 * (3.0 / 70.0) / var_fast
        cap500_p0 = 100.0 * s2 * 500.0 * (1.0 / 6.0) / var_fast
        delta200_100_400 = 100.0 * s2 * 200.0 * (phi_detrend_ou(200.0 / 400.0, 1) - phi_detrend_ou(200.0 / 100.0, 1)) / var_fast
        delta200_41_233 = 100.0 * s2 * 200.0 * (phi_detrend_ou(200.0 / 233.36, 1) - phi_detrend_ou(200.0 / 40.93, 1)) / var_fast
        var_inf400_pct = 100.0 * (0.5 * s2 * 400.0) / var_fast
        tdet = float(2.0 * var_fast / s2)
        noise_sensitivity.append({
            "tag": tag, "description": desc,
            "sigma_psi_slow2_Sv2_per_yr": float(s2),
            "ratio_to_1.22e-4": float(s2 / sigma_psi_slow2),
            "cap_L70_p1_pct_var_fast": float(cap70_p1),
            "cap_L200_p1_pct_var_fast": float(cap200_p1),
            "cap_L200_p2_pct_var_fast": float(cap200_p2),
            "cap_L500_p0_pct_var_fast": float(cap500_p0),
            "delta_L200_p1_tau100_to_400_pct": float(delta200_100_400),
            "delta_L200_p1_tau41_to_233_pct": float(delta200_41_233),
            "var_inf_tau400_pct_var_fast": float(var_inf400_pct),
            "tau_detect_yr": tdet,
        })

    out["direct_slow_noise_tests"] = {
        "delta_psi_vs_delta_W_increments": incr_coupling,
        "delta_psi_vs_delta_W_400yr_subwindows": subwin_coupling,
        "welch_coherence_Psi_Wtot": coherence_bands,
        "state_space_kalman_mle": kalman_mle,
        "whittle_mle_crosscheck": whittle_checks,
        "three_component_oscillator_vs_ou": osc_vs_ou,
        "pi_centennial_diagnostics": pi_centennial_diagnostics,
        "noise_amplitude_sensitivity_table": noise_sensitivity,
    }

    # ------------------------------------------------------------------
    # 4. Spectral / Multi-Lag ACF / Low-Pass / Oscillatory-Mode Audit on Stationary Runs
    # ------------------------------------------------------------------
    stat_spec = {}
    stat_spec["PI_control_1450y"] = spectral_band_stats(data["cesm_pi_psi26_cal"][1500:2950], deg=1)
    stat_spec["PI_control_last300y"] = spectral_band_stats(data["cesm_pi_psi26_cal"][-300:], deg=1)
    for nm, fh in on_keys:
        stat_spec[f"{nm}_FH{fh:.3f}_last300y"] = spectral_band_stats(data[f"cesm_br_{nm}_psi"][-300:], deg=1)
        stat_spec[f"{nm}_FH{fh:.3f}_last200y"] = spectral_band_stats(data[f"cesm_br_{nm}_psi"][-200:], deg=1)
        stat_spec[f"{nm}_FH{fh:.3f}_FovS_last200y"] = spectral_band_stats(data[f"cesm_br_{nm}_fov"][-200:], deg=1)
        xd300 = detrend_poly(data[f"cesm_br_{nm}_psi"][-300:], deg=1)
        stat_spec[f"{nm}_FH{fh:.3f}_last300y"]["skewness"] = float(stats.skew(xd300))
        stat_spec[f"{nm}_FH{fh:.3f}_last300y"]["excess_kurtosis"] = float(stats.kurtosis(xd300))
    stat_spec["PI_control_1450y"]["skewness"] = float(stats.skew(pi_late_dt1))
    stat_spec["PI_control_1450y"]["excess_kurtosis"] = float(stats.kurtosis(pi_late_dt1))

    # Half-rate QE pre-collapse EWS (50-yr linearly detrended windows from FH=0.450 up to collapse yr 603)
    y_qeh = data["cesm_qeh_psi26"]
    i_qeh_coll = int(np.where(y_qeh < 6.0)[0][0])
    qeh_ews = []
    for a in range(0, min(i_qeh_coll, len(y_qeh) - 49), 50):
        seg = detrend_poly(y_qeh[a:a + 50], 1)
        qeh_ews.append({
            "yr_range": f"{a}-{a+50}",
            "FH_mid": float(0.450 + 0.00015 * (a + 25)),
            "mean": float(np.mean(y_qeh[a:a + 50])),
            "std_dt": float(np.std(seg, ddof=1)),
            "ar1_dt": float(np.corrcoef(seg[:-1], seg[1:])[0, 1]),
        })
    stat_spec["cesm_qe_half_precollapse_50y_ews"] = {"yr_below_6Sv": i_qeh_coll, "FH_below_6Sv": float(0.450 + 0.00015 * i_qeh_coll), "windows": qeh_ews}
    out["stationary_spectral_and_ews"] = stat_spec

    # ------------------------------------------------------------------
    # 5. Multi-Latitude & Spatial EOF CSD Scan in AMOC_PI_QE_hosing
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
    # 6. Multivariate LIM & FDT Across QE Windows (lag sensitivity tau=1,2,3,5,8) & Stationary Branches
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

    lim_stat2 = {}
    for nm, fh in on_keys:
        X2 = np.column_stack([data[f"cesm_br_{nm}_psi"][-300:], data[f"cesm_br_{nm}_fov"][-300:]])
        lim_stat2[f"{nm}_FH{fh:.3f}"] = fit_lim(X2, tau=1, detrend_deg=1)

    out["multivariate_lim"] = {
        "vars_5d": ["Psi_26N", "F_ovS", "F_gyre", "W_up", "W_dp"],
        "qe_windows_tau2": lim_qe_windows,
        "qe_end_tau_sensitivity": lim_tau_sens,
        "stationary_2d_Psi_FovS": lim_stat2,
    }

    # ------------------------------------------------------------------
    # 7. Exact Reynolds Variance Decomposition of F_ovS Using Actual Psi_34S(t)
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

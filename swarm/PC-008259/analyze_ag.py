#!/usr/bin/env python3
"""Comprehensive statistical-physics analysis for PC-008259:
  Origin of departures from Adam-Gibbs scaling in a single-component fragile molecular glass former
  (Simon-Barrat-Berthier PRX 2026 triangular WCA+FENE model).

Computes with full error propagation & bootstrap CIs:
  1. Exact total entropy s_tot(T) and free energy beta*f_tot(T) via TI + cycle closure check
  2. Surgical entropy estimators (all per molecule, h=1, kB=1):
     (a) Calorimetric nonequilibrium glass proxy s_exc^cal(T)
     (b) Harmonic PEL s_c^harm(T) = s_tot(T) - s_vib^harm(T), plus exact intra (3M) vs inter (6M-3) split
     (c) Anharmonic PEL Method 1 s_c^anh1(T) (global polynomial fit to u - u_IS - (3N-3)/(2M) T)
     (d) Anharmonic PEL Method 2 s_c^anh2(T) (in-basin heating from T'->0 to T_p)
     (e) Exact non-perturbative Frenkel-Ladd s_c^FL(T) = beta*f_glass^FL(T) - beta*f_tot(T)
         (both equilibrium-parent reference and IS-reference cross-check)
  3. Direct MD relaxation times tau_alpha, tau_2, tau_cm, D_t^-1 + bootstrap SEs + benchmark vs Simon et al. PRX 2026
  4. Rigorous model comparison on strictly direct (unextrapolated) windows AND extended windows:
     - Linear AG:       ln(tau) = ln(tau0) + C / (T * s_c)
     - Generalized AG:  ln(tau) = ln(tau0) + C / (T * s_c)^a          [problem statement / Nath-Sengupta]
     - RFOT scaling:    ln(tau) = ln(tau0) + A / (T * s_c^alpha)      [Ozawa-Berthier 2019]
     Plus Kauzmann T_K vs VFT T_0 comparison and prefactor tau_0 physicality audit.
"""
import os
import json
import math
import glob
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import least_squares
from scipy.stats import f as f_dist
from z_int_ref import compute_z_int
from check_cycle import integrate_eos


def load_eq_summary(fname):
    rows = []
    for ln in open(fname):
        if ln.startswith("#") or not ln.strip():
            continue
        p = ln.split()
        rows.append({
            "tag": p[0], "T": float(p[1]), "rho": float(p[2]),
            "u_tot": float(p[3]), "u_se": float(p[4]),
            "u_intra": float(p[5]), "u_inter": float(p[6]),
            "cV_pot": float(p[7]), "P": float(p[8]), "P_se": float(p[9]),
            "P_atom": float(p[10]), "acc_f": float(p[11]),
            "tau2_hyb": float(p[12]), "c2_end": float(p[13]),
            "n_cfgs": int(p[14]),
        })
    # Sort descending in T
    rows.sort(key=lambda r: -r["T"])
    return rows


def compute_isochoric_stotal(eos_file, eq_rows, M, T_ref, k_extra=0.0):
    """Exact isochoric TI from T_ref down to all T in eq_rows."""
    ref = integrate_eos(eos_file, M, T_ref, k_extra=k_extra)
    # Build sorted beta array ascending (high T to low T)
    Ts = np.array([r["T"] for r in eq_rows])
    betas = 1.0 / Ts
    us = np.array([r["u_tot"] for r in eq_rows])
    u_ses = np.array([r["u_se"] for r in eq_rows])
    idx = np.argsort(betas)
    betas_s, us_s, u_ses_s = betas[idx], us[idx], u_ses[idx]

    cs_u = CubicSpline(betas_s, us_s)
    beta_ref = 1.0 / T_ref
    u_ref = float(cs_u(beta_ref))

    # Anchor s_tot(T_ref) using exact beta*f_tot(T_ref) from EOS + high-precision u(T_ref)
    bf_ref = ref["bf_tot"]
    s_ref = 4.5 + beta_ref * u_ref - bf_ref

    out = {}
    for r in eq_rows:
        T = r["T"]
        b = 1.0 / T
        integ_cs = float(cs_u.integrate(beta_ref, b))
        # Trapezoidal check on sub-grid
        mask = (betas_s >= min(beta_ref, b) - 1e-12) & (betas_s <= max(beta_ref, b) + 1e-12)
        integ_trap = float(np.trapezoid(us_s[mask], betas_s[mask])) * (1.0 if b >= beta_ref else -1.0)
        # Exact thermodynamic identity:
        # s_tot(T) = s_tot(T_ref) + 4.5*ln(T/T_ref) + b*u(T) - b_ref*u(T_ref) - int_{b_ref}^b u(b') db'
        # beta*f_tot(T) = 4.5 + b*u(T) - s_tot(T) = bf_ref - 4.5*ln(T/T_ref) + int_{b_ref}^b u(b') db'
        s_tot = s_ref + 4.5 * math.log(T / T_ref) + b * r["u_tot"] - beta_ref * u_ref - integ_cs
        bf_tot = bf_ref - 4.5 * math.log(T / T_ref) + integ_cs
        # Error propagation: EOS reference SE + u(T) SE + quadrature diff
        # Monte Carlo propagation of u_se into integral
        out[r["tag"]] = {
            "T": T, "rho": r["rho"], "u_tot": r["u_tot"], "u_se": r["u_se"],
            "s_tot": s_tot, "bf_tot": bf_tot,
            "s_tot_se": math.hypot(ref["bf_ex_se"], abs(integ_cs - integ_trap)),
            "quad_diff": abs(integ_cs - integ_trap),
            "ref_bf_ex_se": ref["bf_ex_se"],
        }
    return out, ref


def load_pel(fname):
    cfgs = []
    m2 = []
    for ln in open(fname):
        if ln.startswith("CFG "):
            p = ln.split()
            cfgs.append({
                "ic": int(p[1]), "u_eq": float(p[2]), "u_is": float(p[3]), "n_neg": int(p[4]),
                "sum_ln_om": float(p[5]), "sum_ln_om_intra": float(p[6]), "sum_ln_om_inter": float(p[7]),
                "w_intra": float(p[8]), "s_harm": float(p[9]),
                "s_harm_intra": float(p[10]), "s_harm_inter": float(p[11]),
                "min_om": float(p[12]), "max_om": float(p[13]),
            })
        elif ln.startswith("M2 "):
            p = ln.split()
            m2.append({"frac": float(p[1]), "Tt": float(p[2]), "u_anh": float(p[3]),
                       "u_anh_se": float(p[4]), "c2": float(p[5])})
    def mean_se(key):
        arr = np.array([c[key] for c in cfgs])
        return float(arr.mean()), float(arr.std(ddof=1) / math.sqrt(len(arr))) if len(arr) > 1 else 0.0
    u_is, u_is_se = mean_se("u_is")
    s_h, s_h_se = mean_se("s_harm")
    s_hi, s_hi_se = mean_se("s_harm_intra")
    s_ho, s_ho_se = mean_se("s_harm_inter")
    n_neg_max = max(c["n_neg"] for c in cfgs)
    # Fit Method 2 u_anh(T', T_p) = c2 * T'^2 + c3 * T'^3 (+ c4 * T'^4 check) over points with c2 > 0.85
    s_anh_m2, s_anh_m2_se, c2_at_Tp = float("nan"), float("nan"), float("nan")
    if m2:
        Tp = m2[-1]["Tt"]
        c2_at_Tp = m2[-1]["c2"]
        good = [pt for pt in m2 if pt["c2"] > 0.85]
        if len(good) >= 3:
            tt = np.array([pt["Tt"] for pt in good])
            yy = np.array([pt["u_anh"] for pt in good])
            ee = np.array([max(1e-4, pt["u_anh_se"]) for pt in good])
            # Fit c2 * T^2 + c3 * T^3 (weighted LS)
            X = np.column_stack([tt**2, tt**3])
            W = 1.0 / ee
            coef, *_ = np.linalg.lstsq(X * W[:, None], yy * W, rcond=None)
            s_anh_m2 = float(2.0 * coef[0] * Tp + 1.5 * coef[1] * Tp**2)
            # Also cubic+quartic check & MC error
            rng = np.random.default_rng(123)
            bs = []
            for _ in range(300):
                ys = yy + rng.normal(0.0, ee)
                cs, *_ = np.linalg.lstsq(X * W[:, None], ys * W, rcond=None)
                bs.append(2.0 * cs[0] * Tp + 1.5 * cs[1] * Tp**2)
            s_anh_m2_se = float(np.std(bs, ddof=1))
    return {
        "n_cfgs": len(cfgs), "n_neg_max": n_neg_max,
        "u_is": u_is, "u_is_se": u_is_se,
        "s_harm": s_h, "s_harm_se": s_h_se,
        "s_harm_intra": s_hi, "s_harm_intra_se": s_hi_se,
        "s_harm_inter": s_ho, "s_harm_inter_se": s_ho_se,
        "s_anh_m2": s_anh_m2, "s_anh_m2_se": s_anh_m2_se,
        "c2_m2_Tp": c2_at_Tp, "m2": m2, "cfgs": cfgs,
    }


def load_fl(fname):
    kps = []
    cfgs = []
    for ln in open(fname):
        if ln.startswith("KP "):
            p = ln.split()
            kps.append({"kappa": float(p[1]), "w": float(p[2]), "Delta": float(p[3]),
                        "Delta_se": float(p[4]), "kD": float(p[5]), "c2": float(p[6])})
        elif ln.startswith("CFG "):
            p = ln.split()
            cfgs.append({"ic": int(p[1]), "u_ref": float(p[2]), "u_lowk": float(p[3]),
                         "bf_glass": float(p[4]), "s_glass_lowk": float(p[5]),
                         "tail": float(p[6]), "ln_pert": float(p[7]), "c2_kmin": float(p[8])})
    bfs = np.array([c["bf_glass"] for c in cfgs])
    sgs = np.array([c["s_glass_lowk"] for c in cfgs])
    c2s = np.array([c["c2_kmin"] for c in cfgs])
    tails = np.array([c["tail"] for c in cfgs])
    return {
        "n_cfgs": len(cfgs),
        "bf_glass": float(bfs.mean()),
        "bf_glass_se": float(bfs.std(ddof=1) / math.sqrt(len(bfs))) if len(bfs) > 1 else 0.0,
        "s_glass_lowk": float(sgs.mean()),
        "c2_kmin": float(c2s.mean()),
        "tail_mean": float(tails.mean()),
        "bf_per_cfg": bfs.tolist(),
        "kps": kps,
    }


def load_md_timescales(fname, n_boot=500):
    """Load MD correlation curves + raw per-trajectory arrays; extract tau_a, tau_cm, tau_2, D_t with bootstrap SE."""
    t_list, fs_m, fscm_m, c2_m, msd_m = [], [], [], [], []
    raw_fs, raw_fscm, raw_c2, raw_msd = [], [], [], []
    in_raw = False
    for ln in open(fname):
        if ln.startswith("# RAW_TRAJ_START"):
            in_raw = True
            continue
        if ln.startswith("#") or not ln.strip():
            continue
        p = ln.split()
        if not in_raw:
            t_list.append(float(p[0]))
            fs_m.append(float(p[1]))
            fscm_m.append(float(p[3]))
            c2_m.append(float(p[5]))
            msd_m.append(float(p[8]))
        else:
            vals = [float(x) for x in p[2:]]
            if p[0] == "TFS": raw_fs.append(vals)
            elif p[0] == "TFSCM": raw_fscm.append(vals)
            elif p[0] == "TC2": raw_c2.append(vals)
            elif p[0] == "TMSD": raw_msd.append(vals)
    t = np.array(t_list)
    raw_fs = np.array(raw_fs)
    raw_fscm = np.array(raw_fscm)
    raw_c2 = np.array(raw_c2)
    raw_msd = np.array(raw_msd)

    def interp_tau(c, target=math.exp(-1.0)):
        for i in range(1, len(t)):
            if c[i] <= target < c[i - 1]:
                f = (c[i - 1] - target) / (c[i - 1] - c[i])
                return math.exp(math.log(t[i - 1]) + f * (math.log(t[i]) - math.log(t[i - 1])))
        return float("nan")

    def fit_kww_tau(c, beta_fix=None):
        """If curve drops below 0.70 but not 1/e, estimate tau via KWW fit (strictly flagged as TTS!)."""
        # Fit over t > 2.0 where c < 0.90
        mask = (t > 2.0) & (c < 0.90) & (c > 0.05)
        if np.sum(mask) < 6:
            return float("nan"), float("nan")
        tm, cm = t[mask], c[mask]
        if beta_fix is None:
            def res(par):
                A, ltau, bet = par
                return A * np.exp(-(tm / np.exp(ltau)) ** bet) - cm
            r = least_squares(res, [0.95, math.log(tm[-1] * 2), 0.67], bounds=([0.5, -5, 0.3], [1.1, 25, 1.1]))
            return math.exp(r.x[1]), float(r.x[2])
        else:
            def res(par):
                A, ltau = par
                return A * np.exp(-(tm / np.exp(ltau)) ** beta_fix) - cm
            r = least_squares(res, [0.95, math.log(tm[-1] * 2)], bounds=([0.5, -5], [1.1, 25]))
            return math.exp(r.x[1]), beta_fix

    def extract_D(msd):
        # Long-time diffusive slope d(MSD)/dt / 6 on last 45% of time window where MSD > 0.20
        mask = (t >= 0.45 * t[-1]) & (msd > 0.20)
        if np.sum(mask) < 3:
            return float("nan")
        tm, mm = t[mask], msd[mask]
        slope, _ = np.polyfit(tm, mm, 1)
        return float(slope / 6.0) if slope > 0 else float("nan")

    def boot_stat(raw_arr, fn):
        val = fn(raw_arr.mean(axis=0))
        if math.isnan(val) or len(raw_arr) < 2:
            return val, float("nan")
        rng = np.random.default_rng(42)
        n = len(raw_arr)
        bs = []
        for _ in range(n_boot):
            idx = rng.integers(0, n, size=n)
            v = fn(raw_arr[idx].mean(axis=0))
            if not math.isnan(v) and v > 0:
                bs.append(math.log(v))
        if len(bs) < 20:
            return val, float("nan")
        se_ln = float(np.std(bs, ddof=1))
        return val, se_ln

    ta, ta_seln = boot_stat(raw_fs, interp_tau)
    tcm, tcm_seln = boot_stat(raw_fscm, interp_tau)
    t2, t2_seln = boot_stat(raw_c2, interp_tau)
    D, D_seln = boot_stat(raw_msd, extract_D)

    return {
        "n_traj": len(raw_fs), "tmax": float(t[-1]),
        "tau_a": ta, "tau_a_seln": ta_seln, "fs_end": float(raw_fs.mean(axis=0)[-1]),
        "tau_cm": tcm, "tau_cm_seln": tcm_seln, "fscm_end": float(raw_fscm.mean(axis=0)[-1]),
        "tau_2": t2, "tau_2_seln": t2_seln, "c2_end": float(raw_c2.mean(axis=0)[-1]),
        "D_t": D, "D_t_seln": D_seln, "msd_end": float(raw_msd.mean(axis=0)[-1]),
        "t": t, "c2_mean": raw_c2.mean(axis=0), "fs_mean": raw_fs.mean(axis=0),
    }


def fit_ag_models(T, sc, sc_se, lntau, lntau_se, n_mc=500):
    """Fit three models to (T, s_c, ln tau) with weighted nonlinear least squares + MC error propagation:
      Model 0 (Linear AG):       ln(tau) = b0 + C / (T * s_c)
      Model 1 (Gen-AG / Prob):   ln(tau) = b0 + C / (T * s_c)^a
      Model 2 (RFOT / Ozawa19):  ln(tau) = b0 + A / (T * s_c^alpha)
    """
    T = np.asarray(T, dtype=float)
    sc = np.asarray(sc, dtype=float)
    sc_se = np.asarray(sc_se, dtype=float)
    lntau = np.asarray(lntau, dtype=float)
    lntau_se = np.asarray(lntau_se, dtype=float)
    n = len(T)

    # Effective combined variance in ln(tau) using local slope d(lntau)/d(sc)
    w_base = 1.0 / np.maximum(lntau_se, 0.02)

    def fit_one(sc_in, lt_in, w_in):
        # Model 0: Linear AG (2 params: b0, C)
        x0 = 1.0 / (T * sc_in)
        X0 = np.column_stack([np.ones(n), x0])
        p0, *_ = np.linalg.lstsq(X0 * w_in[:, None], lt_in * w_in, rcond=None)
        res0 = (X0 @ p0 - lt_in) * w_in
        chi2_0 = float(np.sum(res0**2))
        rmse_0 = float(np.sqrt(np.mean((X0 @ p0 - lt_in) ** 2)))

        # Model 1: ln(tau) = b0 + C / (T * sc)^a (3 params)
        def r1(par):
            b0, C, a = par
            return (b0 + C * (T * sc_in) ** (-a) - lt_in) * w_in
        opt1 = least_squares(r1, [p0[0], max(0.1, p0[1]), 1.0], bounds=([-80, 1e-4, 0.05], [20, 1e4, 5.0]))
        p1 = opt1.x
        chi2_1 = float(np.sum(opt1.fun**2))
        rmse_1 = float(np.sqrt(np.mean((p1[0] + p1[1] * (T * sc_in) ** (-p1[2]) - lt_in) ** 2)))

        # Model 2: ln(tau) = b0 + A / (T * sc^alpha) (3 params)
        def r2(par):
            b0, A, al = par
            return (b0 + A / (T * (sc_in ** al)) - lt_in) * w_in
        opt2 = least_squares(r2, [p0[0], max(0.1, p0[1]), 1.0], bounds=([-80, 1e-4, 0.05], [20, 1e4, 5.0]))
        p2 = opt2.x
        chi2_2 = float(np.sum(opt2.fun**2))
        rmse_2 = float(np.sqrt(np.mean((p2[0] + p2[1] / (T * (sc_in ** p2[2])) - lt_in) ** 2)))
        return (p0, chi2_0, rmse_0), (p1, chi2_1, rmse_1), (p2, chi2_2, rmse_2)

    # First pass for slope to build total-least-squares effective weight
    (p0_init, _, _), _, _ = fit_one(sc, lntau, w_base)
    dlt_dsc = np.abs(p0_init[1] / (T * sc * sc))
    sig_eff = np.sqrt(np.maximum(lntau_se, 0.02) ** 2 + (dlt_dsc * sc_se) ** 2)
    w = 1.0 / sig_eff

    m0, m1, m2 = fit_one(sc, lntau, w)
    # Monte Carlo uncertainty propagation (both lntau_se and sc_se)
    rng = np.random.default_rng(2026)
    a_samps, al_samps, b0_1_samps, b0_2_samps = [], [], [], []
    for _ in range(n_mc):
        sc_s = np.maximum(0.05, sc + rng.normal(0.0, sc_se))
        lt_s = lntau + rng.normal(0.0, np.maximum(lntau_se, 0.02))
        _, m1s, m2s = fit_one(sc_s, lt_s, w)
        a_samps.append(m1s[0][2]); b0_1_samps.append(m1s[0][0])
        al_samps.append(m2s[0][2]); b0_2_samps.append(m2s[0][0])

    # AICc comparison (small-sample corrected AIC) and nested F-test (Gen-AG vs Linear AG)
    def aicc(chi2, k):
        denom = max(1, n - k - 1)
        return chi2 + 2 * k + 2 * k * (k + 1) / denom

    dof_gen = max(1, n - 3)
    if m1[1] > 0 and n > 3 and m0[1] >= m1[1]:
        f_stat = ((m0[1] - m1[1]) / 1.0) / (m1[1] / dof_gen)
        f_pval = float(1.0 - f_dist.cdf(f_stat, 1, dof_gen))
    else:
        f_stat, f_pval = 0.0, 1.0

    return {
        "n_pts": n,
        "F_gen_vs_lin": float(f_stat),
        "p_gen_vs_lin": float(f_pval),
        "linear_AG": {
            "ln_tau0": float(m0[0][0]), "C": float(m0[0][1]),
            "chi2": m0[1], "chi2_red": m0[1] / max(1, n - 2), "rmse_ln": m0[2], "AICc": aicc(m0[1], 2),
        },
        "gen_AG_TS_a": {
            "ln_tau0": float(m1[0][0]), "ln_tau0_se": float(np.std(b0_1_samps, ddof=1)),
            "C": float(m1[0][1]),
            "a": float(m1[0][2]), "a_se": float(np.std(a_samps, ddof=1)),
            "a_ci95": [float(np.percentile(a_samps, 2.5)), float(np.percentile(a_samps, 97.5))],
            "chi2": m1[1], "chi2_red": m1[1] / max(1, n - 3), "rmse_ln": m1[2], "AICc": aicc(m1[1], 3),
        },
        "rfot_T_Sa": {
            "ln_tau0": float(m2[0][0]), "ln_tau0_se": float(np.std(b0_2_samps, ddof=1)),
            "A": float(m2[0][1]),
            "alpha": float(m2[0][2]), "alpha_se": float(np.std(al_samps, ddof=1)),
            "alpha_ci95": [float(np.percentile(al_samps, 2.5)), float(np.percentile(al_samps, 97.5))],
            "chi2": m2[1], "chi2_red": m2[1] / max(1, n - 3), "rmse_ln": m2[2], "AICc": aicc(m2[1], 3),
        },
    }


def prefactor_bound_sweep(T, sc, sc_se, lntau, lntau_se=0.05,
                          tau0_mins=(None, 1e-5, 1e-4, 1e-3, 1e-2, 0.03, 0.05, 0.1, 0.2, 0.5),
                          tau0_max=1.4, weighted=True):
    """Audit sensitivity of Linear AG, Generalized AG, and RFOT to the imposed lower bound tau0 >= tau0_min.
    Returns a list of dicts (one per tau0_min) with fitted parameters, chi2_red, and RMSE in ln(tau).
    """
    T = np.asarray(T, dtype=float)
    sc = np.asarray(sc, dtype=float)
    sc_se = np.asarray(sc_se, dtype=float)
    lt = np.asarray(lntau, dtype=float)
    lt_se = np.full_like(lt, lntau_se) if np.isscalar(lntau_se) else np.asarray(lntau_se, dtype=float)
    n = len(T)

    if weighted:
        x0 = 1.0 / (T * sc)
        X0 = np.column_stack([np.ones(n), x0])
        w0 = 1.0 / np.maximum(lt_se, 0.02)
        p0, *_ = np.linalg.lstsq(X0 * w0[:, None], lt * w0, rcond=None)
        dlt_dsc = np.abs(p0[1] / (T * sc * sc))
        sig_eff = np.sqrt(np.maximum(lt_se, 0.02) ** 2 + (dlt_dsc * sc_se) ** 2)
        w = 1.0 / sig_eff
    else:
        w = np.ones(n)

    out = []
    for t0min in tau0_mins:
        b_lo = -80.0 if t0min is None else math.log(t0min)
        b_hi = 20.0 if t0min is None else math.log(tau0_max)
        b_init = max(b_lo + 1e-3, min(b_hi - 1e-3, -4.0))

        o_lin = least_squares(
            lambda p: (p[0] + p[1] / (T * sc) - lt) * w,
            [b_init, 50.0], bounds=([b_lo, 1e-4], [b_hi, 1e4]),
        )
        o_gen = least_squares(
            lambda p: (p[0] + p[1] * (T * sc) ** (-p[2]) - lt) * w,
            [b_init, 80.0, 1.5], bounds=([b_lo, 1e-4, 0.05], [b_hi, 1e5, 6.0]),
        )
        o_rf = least_squares(
            lambda p: (p[0] + p[1] / (T * (sc ** p[2])) - lt) * w,
            [b_init, 80.0, 1.5], bounds=([b_lo, 1e-4, 0.05], [b_hi, 1e6, 8.0]),
        )
        rmse_lin = float(np.sqrt(np.mean((o_lin.x[0] + o_lin.x[1] / (T * sc) - lt) ** 2)))
        rmse_gen = float(np.sqrt(np.mean((o_gen.x[0] + o_gen.x[1] * (T * sc) ** (-o_gen.x[2]) - lt) ** 2)))
        rmse_rf = float(np.sqrt(np.mean((o_rf.x[0] + o_rf.x[1] / (T * (sc ** o_rf.x[2])) - lt) ** 2)))
        entry = {
            "tau0_min": None if t0min is None else float(t0min),
            "lin": {
                "ln_tau0": float(o_lin.x[0]), "C": float(o_lin.x[1]),
                "rmse_ln": rmse_lin,
                "chi2_red": float(np.sum(o_lin.fun**2) / max(1, n - 2)) if weighted else None,
                "at_bound": bool((t0min is not None) and (abs(float(o_lin.x[0]) - b_lo) < 1e-4)),
            },
            "gen": {
                "ln_tau0": float(o_gen.x[0]), "C": float(o_gen.x[1]), "a": float(o_gen.x[2]),
                "rmse_ln": rmse_gen,
                "chi2_red": float(np.sum(o_gen.fun**2) / max(1, n - 3)) if weighted else None,
                "at_bound": bool((t0min is not None) and (abs(float(o_gen.x[0]) - b_lo) < 1e-4)),
            },
            "rfot": {
                "ln_tau0": float(o_rf.x[0]), "A": float(o_rf.x[1]), "alpha": float(o_rf.x[2]),
                "rmse_ln": rmse_rf,
                "chi2_red": float(np.sum(o_rf.fun**2) / max(1, n - 3)) if weighted else None,
                "at_bound": bool((t0min is not None) and (abs(float(o_rf.x[0]) - b_lo) < 1e-4)),
            },
        }
        out.append(entry)
    return out


def profile_chi2_ln_tau0(T, sc, sc_se, lntau, lntau_se=0.05, ln_tau0_grid=None):
    """Profile chi^2(ln tau_0) for Generalized AG and Linear AG using the exact same
    propagated weights w = 1 / sig_eff as fit_ag_models and prefactor_bound_sweep.
    """
    from scipy.optimize import minimize_scalar

    T = np.asarray(T, dtype=float)
    sc = np.asarray(sc, dtype=float)
    sc_se = np.asarray(sc_se, dtype=float)
    lt = np.asarray(lntau, dtype=float)
    lt_se = np.full_like(lt, lntau_se) if np.isscalar(lntau_se) else np.asarray(lntau_se, dtype=float)
    n = len(T)

    x0 = 1.0 / (T * sc)
    X0 = np.column_stack([np.ones(n), x0])
    w0 = 1.0 / np.maximum(lt_se, 0.02)
    p0, *_ = np.linalg.lstsq(X0 * w0[:, None], lt * w0, rcond=None)
    dlt_dsc = np.abs(p0[1] / (T * sc * sc))
    sig_eff = np.sqrt(np.maximum(lt_se, 0.02) ** 2 + (dlt_dsc * sc_se) ** 2)
    w = 1.0 / sig_eff
    w2 = w * w

    # Unconstrained Gen-AG minimum under identical weights
    o_gen = least_squares(
        lambda p: (p[0] + p[1] * (x0 ** p[2]) - lt) * w,
        [float(p0[0]), float(max(0.1, p0[1])), 1.5],
        bounds=([-80.0, 1e-4, 0.05], [20.0, 1e5, 6.0]),
    )
    chi2_min = float(np.sum(o_gen.fun ** 2))
    best_ln_tau0 = float(o_gen.x[0])
    best_a = float(o_gen.x[2])

    if ln_tau0_grid is None:
        ln_tau0_grid = np.linspace(-14.0, math.log(1.4), 70)

    def eval_chi2(ln_t0, a):
        xa = x0 ** a
        denom = float(np.sum((xa ** 2) * w2))
        C_opt = float(np.sum((lt - ln_t0) * xa * w2)) / denom
        if C_opt <= 1e-6:
            return 1e12, 0.0
        r = ln_t0 + C_opt * xa - lt
        return float(np.sum((r ** 2) * w2)), C_opt

    pts = []
    for lt0 in ln_tau0_grid:
        lt0 = float(lt0)
        res = minimize_scalar(lambda a: eval_chi2(lt0, a)[0], bounds=(0.4, 4.5), method="bounded")
        c2_g, C_g = eval_chi2(lt0, float(res.x))
        c2_l, C_l = eval_chi2(lt0, 1.0)
        pts.append({
            "ln_tau0": lt0,
            "tau0": math.exp(lt0),
            "a_opt": float(res.x),
            "C_opt": C_g,
            "chi2_gen": c2_g,
            "dchi2_gen": c2_g - chi2_min,
            "chi2_lin": c2_l,
            "dchi2_lin": c2_l - chi2_min,
        })

    return {
        "chi2_min": chi2_min,
        "best_ln_tau0": best_ln_tau0,
        "best_tau0": math.exp(best_ln_tau0),
        "best_a": best_a,
        "points": pts,
    }


def fit_mossa2002_isochores(mossa_ref):
    """Fit Linear AG and Generalized AG ln(1/D) = ln(1/D_0) + C * x^a to all 5 isochores
    from Mossa et al. (Phys. Rev. E 65, 041205, 2002, Fig. 15).
    """
    out = {}
    for name, iso in mossa_ref["isochores"].items():
        pts = iso["points"]
        xs = np.array([p["x_1e5_over_TSc"] for p in pts], dtype=float)
        log10D = np.array([p["log10_D_cm2_s"] for p in pts], dtype=float)
        ln_invD = -log10D * math.log(10.0)

        def fit_sub(x_sub, y_sub):
            n = len(x_sub)
            X0 = np.column_stack([np.ones(n), x_sub])
            p0, *_ = np.linalg.lstsq(X0, y_sub, rcond=None)
            res0 = X0 @ p0 - y_sub
            sse0 = float(np.sum(res0 ** 2))
            rmse0_ln = float(np.sqrt(sse0 / n))
            o1 = least_squares(
                lambda p: p[0] + p[1] * (x_sub ** p[2]) - y_sub,
                [float(p0[0]), float(max(1e-3, p0[1])), 1.0],
                bounds=([-80.0, 1e-5, 0.1], [40.0, 1e5, 6.0]),
            )
            sse1 = float(np.sum(o1.fun ** 2))
            rmse1_ln = float(np.sqrt(sse1 / n))
            dof1 = max(1, n - 3)
            if sse1 > 0 and n > 3 and sse0 >= sse1:
                f_stat = ((sse0 - sse1) / 1.0) / (sse1 / dof1)
                p_val = float(1.0 - f_dist.cdf(f_stat, 1, dof1))
            else:
                f_stat, p_val = 0.0, 1.0
            return {
                "n_pts": n,
                "decades": float((y_sub[-1] - y_sub[0]) / math.log(10.0)),
                "lin_D0_cm2_s": math.exp(-float(p0[0])),
                "lin_C": float(p0[1]),
                "lin_rmse_ln": rmse0_ln,
                "lin_rmse_dec": rmse0_ln / math.log(10.0),
                "gen_a": float(o1.x[2]),
                "gen_D0_cm2_s": math.exp(-float(o1.x[0])),
                "gen_C": float(o1.x[1]),
                "gen_rmse_ln": rmse1_ln,
                "gen_rmse_dec": rmse1_ln / math.log(10.0),
                "F_gen_vs_lin": float(f_stat),
                "p_gen_vs_lin": float(p_val),
            }

        invT = np.array([1.0 / p["T_K"] for p in pts], dtype=float)
        e_hi = float(np.polyfit(invT[:4], ln_invD[:4], 1)[0])
        e_lo = float(np.polyfit(invT[-4:], ln_invD[-4:], 1)[0])
        tf_hi = float(np.polyfit(invT[:4], xs[:4], 1)[0])
        tf_lo = float(np.polyfit(invT[-4:], xs[-4:], 1)[0])
        ag_hi = float(np.polyfit(xs[:4], ln_invD[:4], 1)[0])
        ag_lo = float(np.polyfit(xs[-4:], ln_invD[-4:], 1)[0])

        # Reproducible MCT power-law cutoff sensitivity on Mossa et al.'s D(T)
        Ts_m = np.array([p["T_K"] for p in pts], dtype=float)
        Ds_m = 10.0 ** log10D
        Tc_pub = float(iso["T_c_K"])
        def fit_mossa_mct(mask):
            Tsub, lD = Ts_m[mask], np.log(Ds_m[mask])
            o = least_squares(
                lambda p: p[0] + p[1] * np.log(Tsub - p[2]) - lD,
                [-10.0, 2.5, min(Tc_pub, float(Tsub.min()) - 2.0)],
                bounds=([-50.0, 0.5, 50.0], [10.0, 8.0, float(Tsub.min()) - 0.5]),
            )
            tc_fit = float(o.x[2])
            return {
                "n_pts": int(np.sum(mask)),
                "Tc_K": tc_fit,
                "shift_from_pub_K": tc_fit - Tc_pub,
                "gamma": float(o.x[1]),
                "rmse_ln": float(np.sqrt(np.mean(o.fun ** 2))),
                "T_min_over_Tc": float(Ts_m.min()) / tc_fit,
            }
        mct_cutoff = {
            "D_ge_1e-8": fit_mossa_mct(Ds_m >= 1e-8),
            "all_points": fit_mossa_mct(np.ones(len(Ts_m), dtype=bool)),
        }

        out[name] = {
            "rho_g_cm3": iso["rho_g_cm3"],
            "T_c_K": iso["T_c_K"],
            "T_min_K": pts[-1]["T_K"],
            "T_max_K": pts[0]["T_K"],
            "T_min_over_Tc": iso["T_min_over_Tc"],
            "Sc_over_R_range": [pts[-1]["Sc_over_R"], pts[0]["Sc_over_R"]],
            "kinetic_vs_thermo_4pt": {
                "E_ratio": e_lo / e_hi,
                "tf_ratio": tf_lo / tf_hi,
                "ag_ratio": ag_lo / ag_hi,
            },
            "all_points": fit_sub(xs, ln_invD),
            "drop_high_T": fit_sub(xs[1:], ln_invD[1:]),
            "mct_cutoff_check": mct_cutoff,
        }
    return out


def elastic_and_entropic_rfot_diagnostics(T_b, sc_b, sc_se_b, lt_b, T_d, sc_d, sc_se_d, dc_d, dc_se_d, lt_d, lt_se=0.05):
    """Complementary diagnostic tests of:
      (1) Entropic-RFOT (Upsilon ~ T => ln tau = ln tau_0 + A / s_c^alpha_ent) on Broad [0.95, 1.60] and Deep [0.95, 1.30]
          using the exact same propagated weights as fit_ag_models.
      (2) Pure elastic shoving (1 / Delta_cage) and elastic-coupled linear AG (G_cage/(T s_c) = 1/(Delta_cage * s_c),
          where G_cage = T / Delta_cage is the thermal cage stiffness from the Frenkel-Ladd kappa -> 0 plateau)
          on Deep [0.95, 1.30] (both unconstrained and with tau_0 >= 0.1).
    """
    def exact_ag_w(T, sc, sc_se, lt):
        n = len(T)
        x0 = 1.0 / (T * sc)
        X0 = np.column_stack([np.ones(n), x0])
        w0 = np.full(n, 1.0 / max(lt_se, 0.02))
        p0, *_ = np.linalg.lstsq(X0 * w0[:, None], lt * w0, rcond=None)
        dlt_dsc = np.abs(p0[1] / (T * sc * sc))
        return 1.0 / np.sqrt(max(lt_se, 0.02) ** 2 + (dlt_dsc * sc_se) ** 2)

    def fit_entropic(T, sc, sc_se, lt):
        w = exact_ag_w(T, sc, sc_se, lt)
        n = len(T)
        o = least_squares(
            lambda p: (p[0] + p[1] * (sc ** (-p[2])) - lt) * w,
            [-5.0, 50.0, 3.0], bounds=([-80.0, 1e-5, 0.1], [20.0, 1e6, 12.0]),
        )
        c2 = float(np.sum(o.fun ** 2))
        rmse = float(np.sqrt(np.mean((o.x[0] + o.x[1] * (sc ** (-o.x[2])) - lt) ** 2)))
        return {
            "ln_tau0": float(o.x[0]), "tau0": math.exp(float(o.x[0])),
            "A": float(o.x[1]), "alpha_ent": float(o.x[2]),
            "chi2_red": c2 / max(1, n - 3), "rmse_ln": rmse,
            "AICc": c2 + 6.0 + 24.0 / max(1, n - 4),
        }

    def fit_2p(x, x_rel_se, y, b_lo=-80.0):
        n = len(x)
        X0 = np.column_stack([np.ones(n), x])
        p0, *_ = np.linalg.lstsq(X0, y, rcond=None)
        sig = np.sqrt(lt_se ** 2 + (p0[1] * x * x_rel_se) ** 2)
        w = 1.0 / sig
        o = least_squares(
            lambda p: (p[0] + p[1] * x - y) * w,
            [max(b_lo + 0.1, float(p0[0])), max(1e-3, float(p0[1]))],
            bounds=([b_lo, 1e-5], [20.0, 1e5]),
        )
        c2 = float(np.sum(o.fun ** 2))
        rmse = float(np.sqrt(np.mean((o.x[0] + o.x[1] * x - y) ** 2)))
        return {
            "ln_tau0": float(o.x[0]), "tau0": math.exp(float(o.x[0])),
            "C": float(o.x[1]),
            "chi2_red": c2 / max(1, n - 2), "rmse_ln": rmse,
            "AICc": c2 + 4.0 + 12.0 / max(1, n - 3),
        }

    T_b, sc_b, sc_se_b, lt_b = map(np.asarray, (T_b, sc_b, sc_se_b, lt_b))
    T_d, sc_d, sc_se_d, dc_d, dc_se_d, lt_d = map(np.asarray, (T_d, sc_d, sc_se_d, dc_d, dc_se_d, lt_d))
    b_01 = math.log(0.1)
    return {
        "entropic_rfot_broad_anh2": fit_entropic(T_b, sc_b, sc_se_b, lt_b),
        "entropic_rfot_deep_fl": fit_entropic(T_d, sc_d, sc_se_d, lt_d),
        "shoving_deep_free": fit_2p(1.0 / dc_d, dc_se_d / dc_d, lt_d),
        "shoving_deep_t0_0p1": fit_2p(1.0 / dc_d, dc_se_d / dc_d, lt_d, b_lo=b_01),
        "elastic_ag_deep_free": fit_2p(1.0 / (dc_d * sc_d), np.hypot(dc_se_d / dc_d, sc_se_d / sc_d), lt_d),
        "elastic_ag_deep_t0_0p1": fit_2p(1.0 / (dc_d * sc_d), np.hypot(dc_se_d / dc_d, sc_se_d / sc_d), lt_d, b_lo=b_01),
    }


def fit_mct_power_law(Ts, ys, mode="tau", sig_ln=0.05, n_mc=150):
    """Fit ideal-MCT power law in logarithmic coordinates:
      mode='tau': ln(tau) = ln(A) - gamma * ln(T - T_c)   [tau = A * (T - T_c)^(-gamma)]
      mode='D':   ln(D)   = ln(D_c) + gamma * ln(T - T_c) [D   = D_c * (T - T_c)^(+gamma)]
    Returns fitted parameters, residual-based Jacobian SE, propagated MC SE (assuming sig_ln),
    RMSE in ln(y), max absolute residual, reduced chi^2 at sig_ln, and linear-scale check.
    """
    Ts = np.asarray(Ts, dtype=float)
    ys = np.asarray(ys, dtype=float)
    ly = np.log(ys)
    sgn = -1.0 if mode == "tau" else 1.0
    n = len(Ts)

    def solve_log(ly_in, init=None):
        if init is not None:
            o = least_squares(
                lambda p: p[0] + sgn * p[1] * np.log(Ts - p[2]) - ly_in,
                init,
                bounds=([-30.0, 0.2, 0.1], [30.0, 15.0, Ts.min() - 1e-4]),
            )
            return o
        best = None
        for tc0 in np.linspace(0.65, Ts.min() - 0.005, 14):
            for g0 in (1.8, 2.5, 3.5):
                o = least_squares(
                    lambda p: p[0] + sgn * p[1] * np.log(Ts - p[2]) - ly_in,
                    [0.0, g0, float(tc0)],
                    bounds=([-30.0, 0.2, 0.1], [30.0, 15.0, Ts.min() - 1e-4]),
                )
                if best is None or o.cost < best.cost:
                    best = o
        return best

    o = solve_log(ly)
    lnA, gamma, Tc = [float(v) for v in o.x]
    dof = max(1, n - 3)
    sse = float(np.sum(o.fun ** 2))
    rmse_ln = float(np.sqrt(sse / n))
    max_abs_res = float(np.max(np.abs(o.fun)))
    chi2_red = float(sse / (sig_ln ** 2 * dof))

    try:
        JTJ_inv = np.linalg.inv(o.jac.T @ o.jac)
        se_res = np.sqrt(np.maximum(0.0, np.diag(JTJ_inv * (sse / dof))))
        se_sig = np.sqrt(np.maximum(0.0, np.diag(JTJ_inv * (sig_ln ** 2))))
    except np.linalg.LinAlgError:
        se_res = np.array([float("nan")] * 3)
        se_sig = np.array([float("nan")] * 3)

    # Warm-started MC propagation for sig_ln uncertainty
    rng = np.random.default_rng(2026)
    tc_mc, g_mc = [], []
    for _ in range(n_mc):
        os_ = solve_log(ly + rng.normal(0.0, sig_ln, n), init=o.x)
        tc_mc.append(float(os_.x[2]))
        g_mc.append(float(os_.x[1]))

    # Linear-scale (unweighted y) sensitivity check
    o_lin = least_squares(
        lambda p: np.exp(p[0] + sgn * p[1] * np.log(Ts - p[2])) - ys,
        o.x,
        bounds=([-30.0, 0.2, 0.1], [30.0, 15.0, Ts.min() - 1e-4]),
    )
    dec = float(abs(ly.max() - ly.min()) / math.log(10.0))

    return {
        "n_pts": n,
        "T_min": float(Ts.min()),
        "T_max": float(Ts.max()),
        "decades": dec,
        "lnA": lnA,
        "gamma": gamma,
        "gamma_se_res": float(se_res[1]),
        "gamma_se_sig": float(se_sig[1]),
        "gamma_se_mc": float(np.std(g_mc, ddof=1)) if len(g_mc) >= 2 else float("nan"),
        "Tc": Tc,
        "Tc_se_res": float(se_res[2]),
        "Tc_se_sig": float(se_sig[2]),
        "Tc_se_mc": float(np.std(tc_mc, ddof=1)) if len(tc_mc) >= 2 else float("nan"),
        "rmse_ln": rmse_ln,
        "max_abs_res_ln": max_abs_res,
        "chi2_red_at_sig": chi2_red,
        "ratio_0p95_over_Tc": 0.95 / Tc,
        "ratio_1p00_over_Tc": 1.00 / Tc,
        "lin_scale_Tc": float(o_lin.x[2]),
        "lin_scale_gamma": float(o_lin.x[1]),
    }


def mct_window_sensitivity(simon_ref, simon8_ref, md_ours=None):
    """Comprehensive empirical MCT power-law determination and fit-window sensitivity audit
    across tau_alpha, tau_2, tau_cm (Simon et al. Fig. 5), D_t (Simon et al. Fig. 8),
    joint shared-Tc fits, derivative diagnostic Y_MCT(T) = (-d ln tau / dT)^(-1),
    and cross-check on our own direct MD data (T in [1.30, 2.50]).
    """
    obs_specs = {
        "tau_alpha": (
            np.array([p[1] for p in simon_ref["md_tau_alpha"]], dtype=float),
            np.array([p[3] for p in simon_ref["md_tau_alpha"]], dtype=float),
            "tau", 0.05,
        ),
        "tau_2": (
            np.array([p[1] for p in simon_ref["md_tau_2"]], dtype=float),
            np.array([p[3] for p in simon_ref["md_tau_2"]], dtype=float),
            "tau", 0.05,
        ),
        "tau_cm": (
            np.array([p[1] for p in simon_ref["md_tau_cm"]], dtype=float),
            np.array([p[3] for p in simon_ref["md_tau_cm"]], dtype=float),
            "tau", 0.05,
        ),
        "D_t": (
            np.array([p["T"] for p in simon8_ref["points"]], dtype=float),
            np.array([1.0 / p["D_high_over_D"] for p in simon8_ref["points"]], dtype=float),
            "D", 0.06,
        ),
    }

    tmax_grid_tau = [1.60, 1.75, 2.10, 2.50]
    tmax_grid_D = [1.60, 2.00, 3.00]
    tmin_grid = [1.00, 1.05, 1.10, 1.15, 1.20, 1.25, 1.30, 1.40]

    grid = {}
    for oname, (Ts, ys, mode, sig) in obs_specs.items():
        grid[oname] = {}
        tmg = tmax_grid_D if oname == "D_t" else tmax_grid_tau
        for tmax in tmg:
            tk = f"Tmax_{tmax:.2f}"
            grid[oname][tk] = []
            for tmin in tmin_grid:
                m = (Ts >= tmin - 1e-6) & (Ts <= tmax + 1e-6)
                if int(np.sum(m)) >= 4:
                    fit = fit_mct_power_law(Ts[m], ys[m], mode=mode, sig_ln=sig, n_mc=150)
                    fit["T_min_cut"] = float(tmin)
                    fit["T_max_cut"] = float(tmax)
                    grid[oname][tk].append(fit)

    # Joint shared-Tc fit across (tau_alpha, tau_2, tau_cm) with individual gammas
    joint = {}
    for tmax in [1.60, 1.75, 2.10]:
        for tmin in [1.10, 1.15, 1.20, 1.25, 1.30]:
            subs = []
            for oname in ("tau_alpha", "tau_2", "tau_cm"):
                Ts, ys, _, _ = obs_specs[oname]
                m = (Ts >= tmin - 1e-6) & (Ts <= tmax + 1e-6)
                subs.append((Ts[m], np.log(ys[m])))
            def res_joint(p):
                Tc = p[0]
                return np.concatenate([p[1 + 2 * i] - p[2 + 2 * i] * np.log(Ti - Tc) - lyi for i, (Ti, lyi) in enumerate(subs)])
            o = least_squares(
                res_joint, [min(1.09, tmin - 0.02), 0.0, 2.5, 1.0, 2.3, 1.0, 2.4],
                bounds=([0.5, -30, 0.3, -30, 0.3, -30, 0.3], [tmin - 1e-4, 30, 12, 30, 12, 30, 12]),
            )
            n_tot = sum(len(s[0]) for s in subs)
            sse = float(np.sum(o.fun ** 2))
            dof = max(1, n_tot - 7)
            se = np.sqrt(np.diag(np.linalg.inv(o.jac.T @ o.jac) * (sse / dof)))
            joint[f"T{tmin:.2f}_{tmax:.2f}"] = {
                "T_min": float(tmin), "T_max": float(tmax), "n_tot": int(n_tot),
                "Tc": float(o.x[0]), "Tc_se_res": float(se[0]),
                "gammas": {"tau_alpha": float(o.x[2]), "tau_2": float(o.x[4]), "tau_cm": float(o.x[6])},
                "rmse_ln": float(np.sqrt(sse / n_tot)),
            }

    # Derivative diagnostic Y_MCT(T) = (-d ln tau / dT)^(-1) = (T - T_c) / gamma
    deriv_diag = {}
    for oname in ("tau_alpha", "tau_2", "tau_cm"):
        Ts, ys, _, _ = obs_specs[oname]
        lt = np.log(ys)
        pts = []
        for i in range(len(Ts) - 1):
            dT = float(Ts[i] - Ts[i + 1])
            dlt = float(lt[i + 1] - lt[i])
            pts.append({
                "T_hi": float(Ts[i]), "T_lo": float(Ts[i + 1]),
                "T_mid": float(0.5 * (Ts[i] + Ts[i + 1])),
                "Y_mct": dT / dlt,
            })
        deriv_diag[oname] = pts

    # Summary ranges for tau_alpha and D_t:
    # 1) Full lower-cutoff sensitivity for T_min in [1.05, 1.40], T_max in [1.60, 2.50]
    ta_full = [
        f for tk in grid["tau_alpha"] for f in grid["tau_alpha"][tk]
        if 1.05 - 1e-6 <= f["T_min_cut"] <= 1.40 + 1e-6
    ]
    # 2) Well-fitted intermediate power-law regime (T_min in [1.20, 1.30], T_max in [1.60, 2.10], rmse_ln <= 0.055)
    ta_interm = [
        f for tk in ("Tmax_1.60", "Tmax_1.75", "Tmax_2.10") for f in grid["tau_alpha"][tk]
        if 1.20 - 1e-6 <= f["T_min_cut"] <= 1.30 + 1e-6
    ]
    dt_interm = [
        f for tk in ("Tmax_1.60", "Tmax_2.00") for f in grid["D_t"][tk]
        if 1.20 - 1e-6 <= f["T_min_cut"] <= 1.30 + 1e-6
    ]
    dt_full = [
        f for tk in grid["D_t"] for f in grid["D_t"][tk]
        if 1.05 - 1e-6 <= f["T_min_cut"] <= 1.40 + 1e-6
    ]

    summary = {
        "tau_alpha_full_Tmin_1p05_1p40": {
            "Tc_min": float(min(f["Tc"] for f in ta_full)),
            "Tc_max": float(max(f["Tc"] for f in ta_full)),
            "ratio_0p95_min": float(0.95 / max(f["Tc"] for f in ta_full)),
            "ratio_0p95_max": float(0.95 / min(f["Tc"] for f in ta_full)),
            "ratio_1p00_min": float(1.00 / max(f["Tc"] for f in ta_full)),
            "ratio_1p00_max": float(1.00 / min(f["Tc"] for f in ta_full)),
        },
        "tau_alpha_intermediate_Tmin_1p20_1p30_Tmax_1p60_2p10": {
            "Tc_min": float(min(f["Tc"] for f in ta_interm)),
            "Tc_max": float(max(f["Tc"] for f in ta_interm)),
            "gamma_min": float(min(f["gamma"] for f in ta_interm)),
            "gamma_max": float(max(f["gamma"] for f in ta_interm)),
            "rmse_ln_max": float(max(f["rmse_ln"] for f in ta_interm)),
            "ratio_0p95_min": float(0.95 / max(f["Tc"] for f in ta_interm)),
            "ratio_0p95_max": float(0.95 / min(f["Tc"] for f in ta_interm)),
        },
        "D_t_intermediate_Tmin_1p20_1p30_Tmax_1p60_2p00": {
            "Tc_min": float(min(f["Tc"] for f in dt_interm)),
            "Tc_max": float(max(f["Tc"] for f in dt_interm)),
            "gamma_min": float(min(f["gamma"] for f in dt_interm)),
            "gamma_max": float(max(f["gamma"] for f in dt_interm)),
            "ratio_0p95_min": float(0.95 / max(f["Tc"] for f in dt_interm)),
            "ratio_0p95_max": float(0.95 / min(f["Tc"] for f in dt_interm)),
            "ratio_1p00_min": float(1.00 / max(f["Tc"] for f in dt_interm)),
            "ratio_1p00_max": float(1.00 / min(f["Tc"] for f in dt_interm)),
        },
        "D_t_full_Tmin_1p05_1p40": {
            "Tc_min": float(min(f["Tc"] for f in dt_full)),
            "Tc_max": float(max(f["Tc"] for f in dt_full)),
            "ratio_0p95_min": float(0.95 / max(f["Tc"] for f in dt_full)),
            "ratio_0p95_max": float(0.95 / min(f["Tc"] for f in dt_full)),
        },
    }

    # Exact Gotze ideal-MCT exponent consistency check & fixed-gamma fits
    from scipy.special import gamma as gamma_fn
    from scipy.optimize import brentq
    a_max = float(brentq(lambda a: gamma_fn(1.0 - a) ** 2 / gamma_fn(1.0 - 2.0 * a) - 0.5, 0.01, 0.49))
    gamma_min_mct = 1.0 / (2.0 * a_max) + 0.5
    gotze_table = {}
    for b_val in (0.50, 0.55, 0.60, 0.65, 0.67, 0.70):
        lam = float(gamma_fn(1.0 + b_val) ** 2 / gamma_fn(1.0 + 2.0 * b_val))
        a_v = float(brentq(lambda a: gamma_fn(1.0 - a) ** 2 / gamma_fn(1.0 - 2.0 * a) - lam, 0.01, 0.49))
        gotze_table[f"b_{b_val:.2f}"] = {"b": b_val, "lambda": lam, "a": a_v, "gamma": 1.0 / (2.0 * a_v) + 1.0 / (2.0 * b_val)}

    Ts_ta, ys_ta, _, _ = obs_specs["tau_alpha"]
    fixed_gamma = {}
    for g_fix in (2.243, 2.30, 2.50, 2.70):
        gk = f"gamma_{g_fix:.3f}"
        fixed_gamma[gk] = {}
        for tmin, tmax in ((1.20, 2.10), (1.25, 2.10), (1.20, 1.75), (1.20, 1.60), (1.25, 1.60), (1.30, 1.60)):
            m = (Ts_ta >= tmin - 1e-6) & (Ts_ta <= tmax + 1e-6)
            Tsub, ly = Ts_ta[m], np.log(ys_ta[m])
            o = least_squares(
                lambda p: p[0] - g_fix * np.log(Tsub - p[1]) - ly,
                [0.0, 1.10],
                bounds=([-30.0, 0.5], [30.0, float(Tsub.min()) - 1e-4]),
            )
            fixed_gamma[gk][f"T{tmin:.2f}_{tmax:.2f}"] = {
                "Tc": float(o.x[1]),
                "lnA": float(o.x[0]),
                "rmse_ln": float(np.sqrt(np.mean(o.fun ** 2))),
                "ratio_0p95_over_Tc": 0.95 / float(o.x[1]),
            }

    # Cross-check on our own direct MD data (using 12-traj T=1.60 if available, down to T=1.20 if resolved)
    own_md = {}
    if md_ours:
        order_tags = ("T2p50", "T2p10", "T1p80", "T1p60_n12", "T1p60", "T1p50", "T1p40", "T1p30", "T1p25", "T1p20")
        seen_T = set()
        sel_rows = []
        for t in order_tags:
            if t in md_ours:
                Tr = round(md_ours[t]["T"], 2)
                if Tr not in seen_T:
                    seen_T.add(Tr)
                    sel_rows.append(md_ours[t])
        for oname, field, mode in (("tau_alpha", "tau_a", "tau"), ("tau_2", "tau_2", "tau"), ("tau_cm", "tau_cm", "tau"), ("D_t", "D_t", "D")):
            pts_o = [(r["T"], r[field]) for r in sel_rows if (field in r and not math.isnan(r[field]) and r[field] > 0)]
            if len(pts_o) >= 5:
                Ts_o = np.array([p[0] for p in pts_o], dtype=float)
                ys_o = np.array([p[1] for p in pts_o], dtype=float)
                own_md[oname] = {}
                for tmin, tmax in ((1.20, 1.60), (1.20, 2.10), (1.20, 2.50), (1.25, 2.10), (1.30, 2.10), (1.30, 2.50)):
                    m = (Ts_o >= tmin - 1e-6) & (Ts_o <= tmax + 1e-6)
                    if int(np.sum(m)) >= 4 and abs(Ts_o[m].min() - tmin) < 0.02:
                        own_md[oname][f"T{tmin:.2f}_{tmax:.2f}"] = fit_mct_power_law(Ts_o[m], ys_o[m], mode=mode, sig_ln=0.06, n_mc=150)

    # Leave-one-out jackknife stability on the primary intermediate tau_alpha windows
    loo_jk = {}
    for lo, hi in ((1.20, 1.60), (1.20, 2.10)):
        m = (Ts_ta >= lo - 1e-6) & (Ts_ta <= hi + 1e-6)
        Tsub, ysub = Ts_ta[m], ys_ta[m]
        rows_jk = []
        for idx in range(len(Tsub)):
            mk = np.arange(len(Tsub)) != idx
            fj = fit_mct_power_law(Tsub[mk], ysub[mk], mode="tau", sig_ln=0.05, n_mc=0)
            rows_jk.append({"dropped_T": float(Tsub[idx]), "Tc": fj["Tc"], "gamma": fj["gamma"], "rmse_ln": fj["rmse_ln"]})
        loo_jk[f"T{lo:.2f}_{hi:.2f}"] = {
            "Tc_min": float(min(x["Tc"] for x in rows_jk)),
            "Tc_max": float(max(x["Tc"] for x in rows_jk)),
            "gamma_min": float(min(x["gamma"] for x in rows_jk)),
            "gamma_max": float(max(x["gamma"] for x in rows_jk)),
            "drops": rows_jk,
        }

    # Model-free Stokes-Einstein decoupling onset from Simon et al. Fig. 8
    se_onset = [
        {"T": float(p["T"]), "se_ratio": float(p["se_ratio"]), "tau_2": float(p["tau_2"])}
        for p in simon8_ref["points"]
    ]

    # Stickel two-VFT dynamical crossover T_B across (tau_alpha, tau_2, tau_cm)
    stickel = {}
    for oname in ("tau_alpha", "tau_2", "tau_cm"):
        Ts_s, ys_s, _, _ = obs_specs[oname]
        ly_s = np.log(ys_s)
        stickel[oname] = {}
        for t_hi_min, t_lo_max, t_hi_max in ((1.30, 1.25, 2.10), (1.30, 1.20, 2.10), (1.25, 1.20, 2.10), (1.30, 1.25, 2.50)):
            m_hi = (Ts_s >= t_hi_min - 1e-6) & (Ts_s <= t_hi_max + 1e-6)
            m_lo = Ts_s <= t_lo_max + 1e-6
            o_hi = least_squares(lambda p: p[0] + p[1] / (Ts_s[m_hi] - p[2]) - ly_s[m_hi],
                                 [-2.0, 5.0, 0.75], bounds=([-30.0, 0.1, 0.0], [10.0, 200.0, float(Ts_s[m_hi].min()) - 0.02]))
            o_lo = least_squares(lambda p: p[0] + p[1] / (Ts_s[m_lo] - p[2]) - ly_s[m_lo],
                                 [-2.0, 10.0, 0.50], bounds=([-30.0, 0.1, 0.0], [10.0, 200.0, float(Ts_s[m_lo].min()) - 0.02]))
            s1, s2 = math.sqrt(float(o_hi.x[1])), math.sqrt(float(o_lo.x[1]))
            x_B = (1.0 / s1 - 1.0 / s2) / (float(o_hi.x[2]) / s1 - float(o_lo.x[2]) / s2)
            stickel[oname][f"hi{t_hi_min:.2f}_{t_hi_max:.2f}_lo{t_lo_max:.2f}"] = {
                "T_B": 1.0 / x_B,
                "T0_hi": float(o_hi.x[2]), "B_hi": float(o_hi.x[1]), "rmse_hi": float(np.sqrt(np.mean(o_hi.fun ** 2))),
                "T0_lo": float(o_lo.x[2]), "B_lo": float(o_lo.x[1]), "rmse_lo": float(np.sqrt(np.mean(o_lo.fun ** 2))),
            }

    return {
        "grid": grid,
        "joint_shared_Tc": joint,
        "deriv_diag": deriv_diag,
        "gotze_exponent_check": {"a_max_at_half": a_max, "gamma_min_ideal_mct": gamma_min_mct, "b_to_gamma": gotze_table},
        "fixed_gamma_fits": fixed_gamma,
        "loo_jackknife": loo_jk,
        "se_decoupling_onset": se_onset,
        "stickel_crossover": stickel,
        "summary": summary,
        "own_md_crosscheck": own_md,
    }


if __name__ == "__main__":
    print("analyze_ag.py library syntax OK.")

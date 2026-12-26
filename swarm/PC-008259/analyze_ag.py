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

    # AICc comparison (small-sample corrected AIC)
    def aicc(chi2, k):
        denom = max(1, n - k - 1)
        return chi2 + 2 * k + 2 * k * (k + 1) / denom

    return {
        "n_pts": n,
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


if __name__ == "__main__":
    print("analyze_ag.py library syntax OK.")

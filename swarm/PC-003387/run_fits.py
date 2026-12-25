"""
Fast, exact alpha_s(m_Z) (and Omega_1) fitting on real LEP/SLD thrust data
for ALL prescriptions passing Tests 1 & 2 (plus contrasting failing prescriptions)
at NLL+LO, NNLL+NLO, and N^3LL+NNLO (PC-003387).

Uses cumulative-only evaluation + n_quad=64 Hankel (verified 1e-13 accurate!) +
cached expansion coefficients + secant N0 continuation + 6-node alpha_s CubicSpline.
"""
from __future__ import annotations
import os
import sys
import time
import numpy as np
import pandas as pd
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize, minimize_scalar, brentq
from scipy.special import erf

_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _HERE)
import thrust_core as tc


def load_lep_data():
    df = pd.read_csv(os.path.join(_HERE, "data", "lep_sld_thrust.csv"))
    return df[df["err"] > 0].copy().reset_index(drop=True)


def _solve_N0_fast(inv, tau_max, a_s, order, xR, xL, p_mod, s_guess=None):
    """Fast continuation solver for N0 = -s^p such that Sigma_res(tau_max) = 1."""
    def obj(s):
        N0 = -(s ** p_mod) if s >= 0 else abs(s)
        c, _ = inv.cum_and_diff(tau_max, a_s, order, xR=xR, xL=xL, p_mod=p_mod, N0=N0, include_C=True)
        return c - 1.0
    if s_guess is not None and s_guess >= 0:
        lo = max(0.0, s_guess - 0.35)
        hi = s_guess + 0.35
        flo, fhi = obj(lo), obj(hi)
        if flo * fhi <= 0:
            return -(float(brentq(obj, lo, hi, xtol=1e-5)) ** p_mod)
    return inv.solve_N0(tau_max, a_s, order, xR=xR, xL=xL, p_mod=p_mod, include_C=True)


_EXP_CACHE = {}  # cache exp_cum_and_diff for fixed N0 (0.0 or -1.0)


_N0_CACHE = {}    # cache (tau_max, round(a_s,7), order, xR, xL, p) -> N0
_RES_CACHE = {}   # cache Laplace (order, switchoff, p, tau_max, xR, xL, sub_modlog, round(as_Q,7)) -> (cr, s1, s2, s3, N0)
_SCET_CACHE = {}  # cache SCET (order, round(t2,4), round(t_s,4), round(r_s,4), round(xR,4), round(Q,4), round(as_mz,7)) -> (cr, s_c, s1, s2, s3)


def _scet_cum_matched_exact_Q(spec, fo, order, tau_arr, as_mz, Q_val, xR=1.0, mu_s0=1.1):
    """Exact per-Q SCET matched cumulative Sigma(tau_arr) with fixed mu_s0=1.1 GeV (no jump!)
    and shared (cr, s_c, s1, s2, s3) cache across additive/mult/logR matchings.
    """
    matching = spec["matching"]
    t2 = 0.25 if pd.isna(spec.get("t2", np.nan)) else float(spec["t2"])
    t_s = 0.40 if pd.isna(spec.get("t_s", np.nan)) else float(spec["t_s"])
    r_s = 2.0 if pd.isna(spec.get("r_s", np.nan)) else float(spec["r_s"])
    as_Q = tc.alpha_s_run(Q_val, mu0=tc.MZ, as0=as_mz, nloops=4)
    a_s = tc.alpha_s_run(xR * Q_val, mu0=Q_val, as0=as_Q, nloops=4) / tc.PI
    b = 0.5 * a_s
    lR = 2.0 * np.log(xR)
    b0_W, b1_W = 4.0 * tc.BETA0, 16.0 * tc.BETA1
    R1f, R2f, R3f = fo.cum_FO_coeffs_mu(tau_arr, muR_ratio=xR)

    skey = (order, round(t2, 4), round(t_s, 4), round(r_s, 4), round(xR, 4), round(Q_val, 3), round(as_mz, 7), len(tau_arr), round(float(tau_arr[0]), 6), round(float(tau_arr[-1]), 6))
    if skey in _SCET_CACHE:
        cr_arr, sc_arr, s1_arr, s2_arr, s3_arr = _SCET_CACHE[skey]
    else:
        cr_arr = np.empty_like(tau_arr)
        sc_arr = np.empty_like(tau_arr)
        s1_arr = np.empty_like(tau_arr)
        s2_arr = np.empty_like(tau_arr)
        s3_arr = np.empty_like(tau_arr)
        for i, ti in enumerate(tau_arr):
            ti = float(ti)
            muH, muJ, muS = tc.scet_profile_scales(ti, Q=Q_val, eH=xR, eJ=0.0, r_s=r_s, t2=t2, t_s=t_s, mu_s0=mu_s0)
            cr_arr[i], _ = tc.scet_cum_and_diff(ti, as_Q, order, Q=Q_val, muH=float(muH), muJ=float(muJ), muS=float(muS), prime=True)
            sc_arr[i], _ = tc.scet_cum_and_diff(ti, as_Q, order, Q=Q_val, muH=float(muH), muJ=float(muH), muS=float(muH), prime=True)
            lt = np.log(1.0 / ti)
            s1 = sum(v * lt**k for k, v in tc.R_TAU_2PI[1].items())
            s2_0 = sum(v * lt**k for k, v in tc.R_TAU_2PI[2].items())
            s3_0 = sum(v * lt**k for k, v in tc.R_TAU_2PI[3].items())
            s1_arr[i] = s1
            s2_arr[i] = s2_0 + 0.5 * b0_W * lR * s1
            s3_arr[i] = s3_0 + b0_W * lR * s2_0 + 0.25 * (b1_W + b0_W**2 * lR) * lR * s1
        _SCET_CACHE[skey] = (cr_arr, sc_arr, s1_arr, s2_arr, s3_arr)

    if matching == "additive":
        fow = 1.0 + b * R1f + (b**2 * R2f if order >= 2 else 0.0) + (b**3 * R3f if order >= 3 else 0.0)
        return cr_arr + fow - sc_arr
    elif matching == "mult":
        d1 = R1f - s1_arr
        d2 = (R2f - s2_arr) - s1_arr * d1 if order >= 2 else 0.0
        d3 = (R3f - s3_arr) - s1_arr * d2 - s2_arr * d1 if order >= 3 else 0.0
        return cr_arr * (1.0 + b * d1 + b**2 * d2 + b**3 * d3)
    elif matching == "logR":
        dln = b * (R1f - s1_arr)
        if order >= 2:
            dln = dln + b**2 * ((R2f - 0.5 * R1f**2) - (s2_arr - 0.5 * s1_arr**2))
        if order >= 3:
            dln = dln + b**3 * ((R3f - R1f * R2f + R1f**3 / 3.0) - (s3_arr - s1_arr * s2_arr + s1_arr**3 / 3.0))
        return np.where(cr_arr > 0, cr_arr * np.exp(np.clip(dln, -20.0, 20.0)), cr_arr + dln)
    else:
        raise ValueError(matching)


def _cum_only_matched(spec, fo, order, inv, tau_grid, as_Q, xR=1.0, N0_prev=None, Q_val=tc.MZ):
    """Compute matched cumulative Sigma(tau_grid) directly, sharing (cr, s1, s2, s3) across matchings."""
    space = spec["space"]
    matching = spec["matching"]
    switchoff = spec["switchoff"]
    p = int(spec["p"])
    tau_max = None if pd.isna(spec["tau_max"]) else float(spec["tau_max"])
    xL = float(spec.get("xL", 1.0))
    variant = str(spec["variant"])
    sub_modlog = bool(spec.get("sub_modlog", True))

    if space == "scet":
        return _scet_cum_matched_exact_Q(spec, fo, order, tau_grid, as_Q, Q_val=Q_val, xR=xR, mu_s0=1.1), None

    if space == "direct":
        res = tc.compute_matched_spectrum(
            tau_grid, fo, order=order, as_Q=as_Q, space=space, matching=matching,
            switchoff=switchoff, p=p, tau_max=tau_max, xR=xR, xL=xL, variant=variant,
            inv=inv, sub_modlog=sub_modlog,
        )
        return res["cum"], None

    a_s = tc.alpha_s_run(xR * tc.MZ, mu0=tc.MZ, as0=as_Q) / tc.PI
    b = 0.5 * a_s
    R1f, R2f, R3f = fo.cum_FO_coeffs_mu(tau_grid, muR_ratio=xR)

    rkey = (order, switchoff, p, None if tau_max is None else round(tau_max, 6), round(xR, 4), round(xL, 4), sub_modlog, round(as_Q, 7))
    if rkey in _RES_CACHE:
        cr_arr, s1_arr, s2_arr, s3_arr, N0 = _RES_CACHE[rkey]
    else:
        if switchoff == "unmodified":
            N0 = 0.0
        elif switchoff == "modlog_noforce":
            N0 = -1.0
        elif switchoff == "mp_omega":
            N0 = 0.0
        elif switchoff == "modlog":
            nkey = (round(tau_max, 6), round(a_s, 7), order, round(xR, 4), round(xL, 4), p)
            if nkey in _N0_CACHE:
                N0 = _N0_CACHE[nkey]
            else:
                s_g = (abs(N0_prev) ** (1.0 / p)) if (N0_prev is not None and N0_prev < 0) else None
                N0 = _solve_N0_fast(inv, tau_max, a_s, order, xR, xL, p, s_guess=s_g)
                _N0_CACHE[nkey] = N0
        else:
            raise ValueError(switchoff)

        if switchoff == "mp_omega":
            tm_b = tau_max if tau_max is not None else tc.TAU_3
            tm_a = min(0.25, tm_b - 0.05)
            tau_eff = tc.mp_omega(tau_grid, tau_a=tm_a, tau_b=tm_b, s=4)
        else:
            tau_eff = tau_grid

        cr_arr = np.empty_like(tau_grid)
        s1_arr = np.empty_like(tau_grid)
        s2_arr = np.empty_like(tau_grid)
        s3_arr = np.empty_like(tau_grid)
        for i, te in enumerate(tau_eff):
            te = float(te)
            cr_arr[i], _ = inv.cum_and_diff(te, a_s, order, xR=xR, xL=xL, p_mod=p, N0=N0, include_C=True)
            n0_sub = N0 if sub_modlog else 0.0
            ekey = (round(te, 8), order, round(xR, 4), round(xL, 4), p, round(n0_sub, 6))
            if ekey not in _EXP_CACHE:
                _EXP_CACHE[ekey] = inv.exp_cum_and_diff(te, order, xR=xR, xL=xL, p_mod=p, N0=n0_sub, include_C=True)[0]
            s1_arr[i], s2_arr[i], s3_arr[i] = _EXP_CACHE[ekey]
        _RES_CACHE[rkey] = (cr_arr, s1_arr, s2_arr, s3_arr, N0)

    if matching == "additive":
        sub = 1.0 + b * s1_arr + (b**2 * s2_arr if order >= 2 else 0.0) + (b**3 * s3_arr if order >= 3 else 0.0)
        fow = 1.0 + b * R1f + (b**2 * R2f if order >= 2 else 0.0) + (b**3 * R3f if order >= 3 else 0.0)
        cum = cr_arr + fow - sub
    elif matching == "mult":
        d1 = R1f - s1_arr
        d2 = (R2f - s2_arr) - s1_arr * d1 if order >= 2 else 0.0
        d3 = (R3f - s3_arr) - s1_arr * d2 - s2_arr * d1 if order >= 3 else 0.0
        cum = cr_arr * (1.0 + b * d1 + b**2 * d2 + b**3 * d3)
    elif matching == "logR":
        dln = b * (R1f - s1_arr)
        if order >= 2:
            dln = dln + b**2 * ((R2f - 0.5 * R1f**2) - (s2_arr - 0.5 * s1_arr**2))
        if order >= 3:
            dln = dln + b**3 * ((R3f - R1f * R2f + R1f**3 / 3.0) - (s3_arr - s1_arr * s2_arr + s1_arr**3 / 3.0))
        cum = np.where(cr_arr > 0, cr_arr * np.exp(np.clip(dln, -20.0, 20.0)), cr_arr + dln)
    else:
        raise ValueError(matching)
    return cum, N0


def build_alpha_spline(spec, fo, order, inv, tau_grid, as_nodes, xR=1.0, data_df=None):
    """Build spline evaluator(s) over alpha_s(m_Z):
      - For direct/laplace: returns (CubicSpline(as_nodes -> cum(tau_grid)), vals).
      - For scet: returns (dict {Q: (tau_q, CubicSpline(as_nodes -> cum(tau_q)))}, None)
        evaluating exact Q-dependent profile scales (t0=2/Q, t1=10/Q, mu_s0=1.1 GeV fixed) per spectrum!
    """
    if spec["space"] == "scet" and data_df is not None:
        by_Q = {}
        # Use smooth as_mz nodes in [0.098, 0.134] (as(1.1 GeV) finite & smooth everywhere, zero jump!)
        as_q_nodes = np.array([0.098, 0.104, 0.110, 0.116, 0.122, 0.128, 0.134])
        for q_val, g in data_df.groupby("Q"):
            qv = float(q_val)
            # Only build tau spline covering this spectrum's relevant data range (with shift buffer!)
            t_lo_min = max(0.008, float(g["tau_low"].min()) - 0.025)
            t_hi_max = min(0.445, float(g["tau_high"].max()) + 0.02)
            tau_hi = 0.445 if t_hi_max > 0.30 else max(t_hi_max, 0.16)
            pts = []
            if t_lo_min < 0.15:
                pts.append(np.geomspace(t_lo_min, min(tau_hi, 0.145), 16))
            if tau_hi > 0.15:
                pts.append(np.linspace(max(t_lo_min, 0.16), tau_hi, 14))
            pts.append(np.array([0.445]))
            tau_q = np.unique(np.round(np.concatenate(pts), 6))
            tau_q = tau_q[(tau_q >= 0.005) & (tau_q <= 0.445)]
            tau_q.sort()
            vals_q = np.empty((len(as_q_nodes), len(tau_q)))
            for i, a_mz in enumerate(as_q_nodes):
                vals_q[i] = _scet_cum_matched_exact_Q(spec, fo, order, tau_q, float(a_mz), Q_val=qv, xR=xR, mu_s0=1.1)
            by_Q[qv] = (tau_q, CubicSpline(as_q_nodes, vals_q, axis=0))
        return by_Q, None

    vals = np.empty((len(as_nodes), len(tau_grid)))
    n0_prev = None
    for i, a_val in enumerate(as_nodes):
        c, n0_prev = _cum_only_matched(spec, fo, order, inv, tau_grid, float(a_val), xR=xR, N0_prev=n0_prev)
        vals[i] = c
    return CubicSpline(as_nodes, vals, axis=0), vals


def eval_bin_avg_shifted(spl_as, tau_grid, data_df, as_mz, omega1, self_norm=False):
    """Exact bin-averaged shifted cumulative using CubicSpline in tau (eliminates coarse np.interp bias!)."""
    Qs = data_df["Q"].values
    tlo = data_df["tau_low"].values
    thi = data_df["tau_high"].values
    pred = np.empty(len(data_df))
    is_scet_dict = isinstance(spl_as, dict)
    for q in np.unique(Qs):
        qf = float(q)
        m = Qs == q
        if is_scet_dict:
            tq, sq = spl_as[qf]
            cum_q = sq(float(as_mz))
        else:
            tq = tau_grid
            as_q = tc.alpha_s_run(qf, mu0=tc.MZ, as0=float(as_mz), nloops=4)
            cum_q = spl_as(as_q)
        if self_norm and tq[-1] >= 0.39 and cum_q[-1] > 0.5:
            cum_q = cum_q / cum_q[-1]
        spl_t = CubicSpline(tq, cum_q)
        shift = 2.0 * omega1 / qf
        slo = np.clip(tlo[m] - shift, tq[0], tq[-1])
        shi = np.clip(thi[m] - shift, tq[0], tq[-1])
        pred[m] = (spl_t(shi) - spl_t(slo)) / (thi[m] - tlo[m])
    return pred


def eval_bin_avg_gaussian(spl_as, tau_grid, data_df, as_mz, delta_np, sigma_np):
    """High-resolution Gaussian convolution using d_tau <= 0.0007 fine grid via CubicSpline."""
    if isinstance(spl_as, dict):
        q_key = min(spl_as.keys(), key=lambda q: abs(q - tc.MZ))
        tq, sq = spl_as[q_key]
        cum_q = sq(float(as_mz))
    else:
        tq = tau_grid
        cum_q = spl_as(float(as_mz))
    spl_t = CubicSpline(tq, cum_q)
    t_fine = np.linspace(max(tq[0], 0.003), min(tq[-1], 0.22), 320)  # d_tau <= 0.00068!
    c_fine = spl_t(t_fine)
    dSig = np.diff(c_fine)
    tmid = 0.5 * (t_fine[:-1] + t_fine[1:])
    tlo = data_df["tau_low"].values
    thi = data_df["tau_high"].values
    inv_s = 1.0 / (np.sqrt(2.0) * max(sigma_np, 1e-5))
    c_lo = 0.5 * np.sum(dSig[None, :] * (1.0 + erf((tlo[:, None] - tmid[None, :] - delta_np) * inv_s)), axis=1)
    c_hi = 0.5 * np.sum(dSig[None, :] * (1.0 + erf((thi[:, None] - tmid[None, :] - delta_np) * inv_s)), axis=1)
    return (c_hi - c_lo) / (thi - tlo)


def fit_window(spl_as, tau_grid, df_all, window_name, use_shift=True, zpole_only=False, self_norm=False, omega_bounds=(-0.1, 1.2)):
    df = df_all[(df_all["Q"] >= 90.0) & (df_all["Q"] <= 92.0)] if zpole_only else df_all
    if window_name == "W1_hard_012_032":
        m = (df["tau_low"] >= 0.119) & (df["tau_high"] <= 0.321)
    elif window_name == "W2_tail_010_032":
        m = (df["tau_low"] >= 0.099) & (df["tau_high"] <= 0.321)
    elif window_name == "W3_dijet_6Q_015":
        m = (df["tau_low"] >= 6.0 / df["Q"] - 1e-4) & (df["tau_high"] <= 0.151)
    elif window_name == "W4_broad_6Q_032":
        m = (df["tau_low"] >= 6.0 / df["Q"] - 1e-4) & (df["tau_high"] <= 0.321)
    else:
        raise ValueError(window_name)
    sub = df[m].copy().reset_index(drop=True)
    y, err, npts = sub["val"].values, sub["err"].values, len(sub)

    if not use_shift:
        def chi2_1d(a):
            p = eval_bin_avg_shifted(spl_as, tau_grid, sub, a, 0.0, self_norm=self_norm)
            return float(np.sum(((p - y) / err) ** 2))
        res = minimize_scalar(chi2_1d, bounds=(0.102, 0.135), method="bounded", options={"xatol": 1e-5})
        a_best, c_best = float(res.x), float(res.fun)
        h = 5e-4
        c_pp = (chi2_1d(a_best + h) - 2.0 * c_best + chi2_1d(a_best - h)) / (h * h)
        a_err = float(np.sqrt(2.0 / c_pp)) if c_pp > 0 else np.nan
        return {"alpha_s": a_best, "alpha_s_err": a_err, "omega1": 0.0, "omega1_err": 0.0,
                "chi2": c_best, "ndof": npts - 1, "chi2_ndof": c_best / max(npts - 1, 1)}
    else:
        o_lo, o_hi = omega_bounds
        def chi2_2d(params):
            a, o1 = params
            if a < 0.100 or a > 0.136 or o1 < o_lo or o1 > o_hi:
                return 1e12
            p = eval_bin_avg_shifted(spl_as, tau_grid, sub, a, o1, self_norm=self_norm)
            return float(np.sum(((p - y) / err) ** 2))
        best_c, best_x0 = 1e18, (0.118, min(0.35, 0.5 * (o_lo + o_hi)))
        o_grid = [0.15, 0.35, 0.55, 0.75] if o_hi > 0.5 else [0.05, 0.15, 0.25, 0.35, 0.42]
        for a0 in [0.110, 0.116, 0.122, 0.128]:
            for o0 in o_grid:
                if o_lo <= o0 <= o_hi:
                    c = chi2_2d((a0, o0))
                    if c < best_c:
                        best_c, best_x0 = c, (a0, o0)
        res = minimize(chi2_2d, best_x0, method="Nelder-Mead",
                       options={"xatol": 1e-5, "fatol": 1e-5, "maxiter": 600})
        a_best, o_best, c_best = float(res.x[0]), float(res.x[1]), float(res.fun)
        ha, ho = 4e-4, 0.01
        f00 = c_best
        faa = (chi2_2d((a_best + ha, o_best)) - 2 * f00 + chi2_2d((a_best - ha, o_best))) / (ha**2)
        foo = (chi2_2d((a_best, o_best + ho)) - 2 * f00 + chi2_2d((a_best, o_best - ho))) / (ho**2)
        fao = (chi2_2d((a_best + ha, o_best + ho)) - chi2_2d((a_best + ha, o_best - ho))
               - chi2_2d((a_best - ha, o_best + ho)) + chi2_2d((a_best - ha, o_best - ho))) / (4 * ha * ho)
        try:
            cov = 2.0 * np.linalg.inv(np.array([[faa, fao], [fao, foo]]))
            a_err = float(np.sqrt(max(cov[0, 0], 0.0)))
            o_err = float(np.sqrt(max(cov[1, 1], 0.0)))
        except np.linalg.LinAlgError:
            a_err, o_err = np.nan, np.nan
        return {"alpha_s": a_best, "alpha_s_err": a_err, "omega1": o_best, "omega1_err": o_err,
                "chi2": c_best, "ndof": npts - 2, "chi2_ndof": c_best / max(npts - 2, 1)}


def fit_gaussian_zpole(spl_as, tau_grid, df_all):
    sub = df_all[(df_all["Q"] >= 90.0) & (df_all["Q"] <= 92.0) & (df_all["tau_low"] >= 0.019) & (df_all["tau_high"] <= 0.151)].copy()
    y, err = sub["val"].values, sub["err"].values
    def chi2_3d(params):
        a, dnp, snp = params
        if a < 0.100 or a > 0.135 or dnp < 0.001 or dnp > 0.020 or snp < 0.001 or snp > 0.020:
            return 1e12
        p = eval_bin_avg_gaussian(spl_as, tau_grid, sub, a, dnp, snp)
        return float(np.sum(((p - y) / err) ** 2))
    best_c, best_x0 = 1e18, (0.116, 0.007, 0.006)
    for a0 in [0.111, 0.116, 0.121]:
        for d0 in [0.005, 0.008]:
            c = chi2_3d((a0, d0, 0.006))
            if c < best_c:
                best_c, best_x0 = c, (a0, d0, 0.006)
    res = minimize(chi2_3d, best_x0, method="Nelder-Mead",
                   options={"xatol": 1e-5, "fatol": 1e-4, "maxiter": 800})
    return {"alpha_s": float(res.x[0]), "delta_np": float(res.x[1]), "sigma_np": float(res.x[2]),
            "chi2": float(res.fun), "ndof": len(sub) - 3, "chi2_ndof": float(res.fun / max(len(sub) - 3, 1))}


def main():
    t0 = time.time()
    fo = tc.FixedOrderThrust()
    inv = tc.HankelInverter(n_quad=64, k_slope=1.0, t_max=40.0, c_x=1.5)
    df_data = load_lep_data()
    print(f"Loaded {len(df_data)} LEP/SLD thrust bins across {df_data.groupby(['exp','Q']).ngroups} spectra", flush=True)

    scan_df = pd.read_csv(os.path.join(_HERE, "data", "scan_results.csv"))
    for ord_ in [1, 2, 3]:
        s = scan_df[scan_df.order == ord_]
        print(f"  order={ord_}: PASS_BOTH_LP={s.PASS_BOTH_LP.sum()}, PASS_BOTH_NLP={s.PASS_BOTH_NLP.sum()}", flush=True)

    # Compact tau grid (26 points covering 0.003..0.445) + 6 alpha_s nodes
    tau_grid = np.array([
        0.003, 0.006, 0.010, 0.015, 0.020, 0.030, 0.040, 0.050, 0.060, 0.070,
        0.080, 0.090, 0.100, 0.110, 0.120, 0.140, 0.160, 0.180, 0.200, 0.220,
        0.240, 0.260, 0.280, 0.300, 0.320, 0.350, 0.400, 0.445,
    ])
    as_nodes = np.array([0.098, 0.106, 0.112, 0.118, 0.124, 0.130, 0.136])

    # Fine check of spline accuracy
    test_row = scan_df[(scan_df.order == 3) & (scan_df.label == "dirD_additive_modlog_p2_tm0.333")].iloc[0]
    spl_chk, _ = build_alpha_spline(test_row, fo, 3, inv, tau_grid, as_nodes)
    mid_val = spl_chk(0.118)
    exact_val, _ = _cum_only_matched(test_row, fo, 3, inv, tau_grid, 0.118)
    print(f"Spline accuracy check at alpha_s=0.118: max |diff cum| = {np.max(np.abs(mid_val - exact_val)):.2e}", flush=True)

    fail_labels = [
        "dirD_additive_unmod", "dirD_logR_unmod", "dirD_mult_unmod",
        "dirD_additive_noforce_p1", "dirD_additive_noforce_p2",
        "dirD_logR_noforce_p2", "dirD_mult_noforce_p2",
        "dirD_additive_modlog_p1_tm0.333", "dirD_additive_modlog_p1_tm0.423",
        "dirD_logR_modlog_p1_tm0.333", "dirD_mult_modlog_p1_tm0.333",
        "dirD_additive_vB_p1_tm0.400", "dirD_additive_vB_p1_tm0.333",
        "lap_additive_unmod", "lap_logR_unmod", "lap_mult_unmod",
        "lap_additive_noforce_p1", "lap_additive_noforce_p2",
        "lap_additive_modlog_p1_tm0.333", "lap_additive_modlog_p2_tm0.333",
        "lap_additive_modlog_p3_tm0.333", "lap_additive_modlog_p4_tm0.333",
        "lap_logR_modlog_p1_tm0.333",
        "dirD_additive_modlog_p2_tm1.000", "dirD_additive_modlog_p3_tm1.000",
        "scet_additive_rs2_t20.25_ts0.400", "scet_additive_rs2_t20.15_ts0.280",
        "scet_logR_rs2_t20.25_ts0.400", "scet_mult_rs2_t20.25_ts0.400",
    ]
    gauss_set = {
        "dirD_additive_modlog_p1_tm0.333", "dirD_additive_modlog_p2_tm0.333",
        "dirD_logR_modlog_p2_tm0.333", "dirD_additive_vB_p2_tm0.400",
        "dirD_additive_unmod", "lap_additive_unmod",
        "lap_additive_modlog_p1_tm0.333", "lap_additive_mpomega_tb0.333",
        "scet_additive_rs2_t20.25_ts0.400",
    }
    scale_set = {
        "dirD_additive_modlog_p2_tm0.333", "dirD_additive_vB_p2_tm0.333",
        "dirD_additive_vB_p2_tm0.400", "dirD_logR_modlog_p2_tm0.333",
        "lap_additive_modlog_p1_tm0.333", "lap_additive_mpomega_tb0.333",
        "lap_logR_mpomega_tb0.400",
        "scet_additive_rs2_t20.25_ts0.400", "scet_additive_rs2_t20.20_ts0.333",
    }

    fit_rows, gauss_rows, scale_rows = [], [], []
    for order in [1, 2, 3]:
        t_ord = time.time()
        sub_s = scan_df[scan_df.order == order].copy()
        # Fit ALL PASS_BOTH_NLP + ALL fail_labels + representative LP-only p=1 passers
        to_fit = sub_s[
            (sub_s["PASS_BOTH_NLP"] == True)
            | (sub_s["label"].isin(fail_labels))
            | ((sub_s["PASS_BOTH_LP"] == True) & (sub_s["p"] == 1) & (sub_s["tau_max"].round(2).isin([0.33, 0.40, 0.42, 0.50])))
        ].drop_duplicates(subset=["label"])
        print(f"  Order {order}: fitting {len(to_fit)} prescriptions...", flush=True)
        for idx_f, (_, row) in enumerate(to_fit.iterrows(), 1):
            if idx_f == 1 or idx_f % 20 == 0 or idx_f == len(to_fit):
                print(f"    [{idx_f}/{len(to_fit)}] {row['label']} ({time.time()-t_ord:.1f}s)", flush=True)
            spec = row.to_dict()
            spl, _ = build_alpha_spline(spec, fo, order, inv, tau_grid, as_nodes, xR=1.0, data_df=df_data)
            f_w1 = fit_window(spl, tau_grid, df_data, "W1_hard_012_032", use_shift=False)
            f_w2 = fit_window(spl, tau_grid, df_data, "W2_tail_010_032", use_shift=True)
            f_w2p = f_w2 if (0.0 <= f_w2["omega1"] <= 0.45) else fit_window(spl, tau_grid, df_data, "W2_tail_010_032", use_shift=True, omega_bounds=(0.0, 0.45))
            f_w3 = fit_window(spl, tau_grid, df_data, "W3_dijet_6Q_015", use_shift=True)
            f_w4 = fit_window(spl, tau_grid, df_data, "W4_broad_6Q_032", use_shift=True)
            f_w2_z = fit_window(spl, tau_grid, df_data, "W2_tail_010_032", use_shift=True, zpole_only=True)
            f_w4_sn = fit_window(spl, tau_grid, df_data, "W4_broad_6Q_032", use_shift=True, self_norm=True)
            fit_rows.append({
                "order": order, "order_name": spec["order_name"], "label": spec["label"],
                "space": spec["space"], "variant": spec["variant"], "matching": spec["matching"],
                "switchoff": spec["switchoff"], "p": spec["p"], "tau_max": spec["tau_max"],
                "t2": spec["t2"], "t_s": spec["t_s"],
                "T1_pass_LP": bool(spec["T1_pass_LP"]), "T1_pass_NLP": bool(spec["T1_pass_NLP"]),
                "T2_pass_fixed": bool(spec["T2_pass_fixed"]), "T2_pass_dyn": bool(spec["T2_pass_dyn"]),
                "PASS_BOTH_LP": bool(spec["PASS_BOTH_LP"]), "PASS_BOTH_NLP": bool(spec["PASS_BOTH_NLP"]),
                "stays_above": bool(spec["stays_above"]), "R_0325": float(spec["R_0325"]),
                "tau_enter": float(spec["tau_enter"]),
                "W1_as": f_w1["alpha_s"], "W1_err": f_w1["alpha_s_err"], "W1_chi2": f_w1["chi2_ndof"],
                "W2_as": f_w2["alpha_s"], "W2_err": f_w2["alpha_s_err"], "W2_o1": f_w2["omega1"], "W2_chi2": f_w2["chi2_ndof"],
                "W2phys_as": f_w2p["alpha_s"], "W2phys_o1": f_w2p["omega1"], "W2phys_chi2": f_w2p["chi2_ndof"],
                "W2Z_as": f_w2_z["alpha_s"], "W2Z_o1": f_w2_z["omega1"], "W2Z_chi2": f_w2_z["chi2_ndof"],
                "W3_as": f_w3["alpha_s"], "W3_err": f_w3["alpha_s_err"], "W3_o1": f_w3["omega1"], "W3_chi2": f_w3["chi2_ndof"],
                "W4_as": f_w4["alpha_s"], "W4_err": f_w4["alpha_s_err"], "W4_o1": f_w4["omega1"], "W4_chi2": f_w4["chi2_ndof"],
                "W4sn_as": f_w4_sn["alpha_s"], "W4sn_o1": f_w4_sn["omega1"], "W4sn_chi2": f_w4_sn["chi2_ndof"],
            })
            if order == 3 and spec["label"] in gauss_set:
                fg = fit_gaussian_zpole(spl, tau_grid, df_data)
                gauss_rows.append({"label": spec["label"], "space": spec["space"],
                                   "PASS_BOTH_LP": bool(spec["PASS_BOTH_LP"]),
                                   "PASS_BOTH_NLP": bool(spec["PASS_BOTH_NLP"]), **fg})
            if order == 3 and spec["label"] in scale_set:
                for xR in [0.5, 1.0, 2.0]:
                    spl_r, _ = build_alpha_spline(spec, fo, order, inv, tau_grid, as_nodes, xR=xR, data_df=df_data)
                    fr2 = fit_window(spl_r, tau_grid, df_data, "W2_tail_010_032", use_shift=True)
                    fr3 = fit_window(spl_r, tau_grid, df_data, "W3_dijet_6Q_015", use_shift=True)
                    fr4 = fit_window(spl_r, tau_grid, df_data, "W4_broad_6Q_032", use_shift=True)
                    scale_rows.append({
                        "order": order, "label": spec["label"], "xR": xR,
                        "W2_as": fr2["alpha_s"], "W3_as": fr3["alpha_s"], "W4_as": fr4["alpha_s"],
                    })
        print(f"    order {order} done in {time.time() - t_ord:.1f}s", flush=True)

    fdf = pd.DataFrame(fit_rows)
    fdf.to_csv(os.path.join(_HERE, "data", "fit_results.csv"), index=False)
    pd.DataFrame(gauss_rows).to_csv(os.path.join(_HERE, "data", "fit_gaussian_zpole.csv"), index=False)
    pd.DataFrame(scale_rows).to_csv(os.path.join(_HERE, "data", "fit_scale_variation.csv"), index=False)
    print(f"\nTotal fit time: {time.time()-t0:.1f}s -> saved fit_results.csv ({len(fdf)} rows)")

    print("\n=== SURVIVING SPREAD Delta alpha_s(m_Z) ACROSS PASSING PRESCRIPTIONS ===")
    for ord_ in [1, 2, 3]:
        oname = {1: "NLL+LO", 2: "NNLL+NLO", 3: "N3LL+NNLO"}[ord_]
        for subset_name, mask_col in [("PASS_BOTH_LP", "PASS_BOTH_LP"), ("PASS_BOTH_NLP", "PASS_BOTH_NLP")]:
            sub = fdf[(fdf.order == ord_) & (fdf[mask_col] == True)]
            if len(sub) == 0:
                print(f"  {oname} [{subset_name}]: n=0")
                continue
            print(f"\n  {oname} [{subset_name}] (n={len(sub)}):")
            for w in ["W1", "W2", "W2phys", "W3", "W4", "W4sn", "W2Z"]:
                vals = sub[f"{w}_as"]
                i_min, i_max = vals.idxmin(), vals.idxmax()
                print(f"    {w:6s}: [{vals.min():.5f}, {vals.max():.5f}]  "
                      f"spread={vals.max()-vals.min():.5f} (+/-{0.5*(vals.max()-vals.min()):.5f})  "
                      f"mean={vals.mean():.5f} std={vals.std():.5f}  "
                      f"min={sub.loc[i_min, 'label']} max={sub.loc[i_max, 'label']}")
            if subset_name == "PASS_BOTH_NLP" and len(sub) > 1:
                print("    Decomposition on W2 / W3 / W4 (by space, matching, switchoff):")
                for grp_col in ["space", "matching", "switchoff"]:
                    g = sub.groupby(grp_col).agg(
                        n=("W2_as", "count"),
                        W2_min=("W2_as", "min"), W2_max=("W2_as", "max"),
                        W3_min=("W3_as", "min"), W3_max=("W3_as", "max"),
                        W4_min=("W4_as", "min"), W4_max=("W4_as", "max"),
                    )
                    for k, r_ in g.iterrows():
                        print(f"      {grp_col}={k:14s} (n={int(r_.n):2d}): W2=[{r_.W2_min:.4f},{r_.W2_max:.4f}] W3=[{r_.W3_min:.4f},{r_.W3_max:.4f}] W4=[{r_.W4_min:.4f},{r_.W4_max:.4f}]")

    if gauss_rows:
        print("\n=== Z-POLE GAUSSIAN SHAPE-FUNCTION FIT (cf. arXiv:2502.01570) ===")
        print(pd.DataFrame(gauss_rows).to_string(index=False))

    if scale_rows:
        sdf = pd.DataFrame(scale_rows)
        print("\n=== mu_R SCALE VARIATION [Q/2, Q, 2Q] AT ORDER 3 ===")
        s3 = sdf.groupby("label").agg(
            W2_min=("W2_as", "min"), W2_max=("W2_as", "max"), W2_span=("W2_as", lambda x: x.max() - x.min()),
            W3_span=("W3_as", lambda x: x.max() - x.min()),
            W4_span=("W4_as", lambda x: x.max() - x.min()),
        )
        print(s3.to_string())


if __name__ == "__main__":
    main()

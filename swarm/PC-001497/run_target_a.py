#!/usr/bin/env python3
"""
Target A (Task Force arXiv:2609.03002 Sec. 4.2 #4, #5, #2):
Controlled step-by-step ablation of the thrust resummation-space, unitarity
modified-log, matching, SCET profile-scale, and non-perturbative model gap.
Runs:
  1. SCET fixed-scale vs FO O(a_s^3) check (sigma_had normalized) & unitarity check
  2. Order-by-order LL..N^4LL spectrum & 7-pt scale bands (Laplace vs Direct D)
  3. Complete step-by-step ablation table at alpha_s(m_Z)=0.118, Q=91.1876 GeV
     across tau in [0.06, 0.15] (dijet) and [0.15, 0.33] (transition)
  4. SCET profile-function parameter breakdown (Task Force Sec. 4.2 #5)
  5. Synthetic closure fits isolating pure theory-induced (Delta alpha_s, Delta Omega_1)
  6. Real ALEPH 2004 fits: Table 54 (91.2 GeV) across 4 tau windows & 4 NP models
     (plus multi-energy joint fit: 91.2, 133, 189, 206 GeV testing 1/Q vs anomalous scaling)
  7. Numerical convergence tables (Hankel contour, Talbot, finite-diff, NP grid)

All scripts run single-threaded (<= 1 CPU core).
Note: Exact O(alpha_s) non-singular f_1(tau) is included; O(alpha_s^2, alpha_s^3)
non-singular terms are NOT loaded from EVENT2/CoLoRFulNNLO and are explicitly tested
via zero vs NLP-constrained sensitivity models only.
"""
import csv
import json
import math
import os
import sys
import time
import numpy as np
from scipy import optimize

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, BASE_DIR)
import thrust_engine as te

Q_MZ = 91.1876


def load_aleph_table(path, is_thrust=True):
    """Parse HEPData ALEPH 2004 CSV (Tables 54-61) into tau_lo, tau_hi, val, err_tot.
    Handles arbitrary pairs of +/- uncertainty columns in quadrature."""
    rows = []
    with open(path, "r") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#") or line.startswith("THRUST") or line.startswith("1-THRUST"):
                continue
            parts = [float(x) for x in line.split(",")]
            if is_thrust:
                t_lo = 1.0 - parts[2]
                t_hi = 1.0 - parts[1]
            else:
                t_lo = parts[1]
                t_hi = parts[2]
            val = parts[3]
            errs = [0.5 * (abs(parts[i]) + abs(parts[i + 1])) for i in range(4, len(parts) - 1, 2)]
            stat = errs[0] if len(errs) >= 1 else 0.0
            sys1 = errs[1] if len(errs) >= 2 else 0.0
            sys2 = errs[2] if len(errs) >= 3 else 0.0
            err = math.sqrt(sum(e * e for e in errs))
            rows.append((t_lo, t_hi, val, stat, sys1, sys2, err))
    rows.sort(key=lambda r: r[0])
    arr = np.array(rows)
    return dict(t_lo=arr[:, 0], t_hi=arr[:, 1], t_mid=0.5 * (arr[:, 0] + arr[:, 1]),
                val=arr[:, 2], stat=arr[:, 3], sys1=arr[:, 4], sys2=arr[:, 5], err=arr[:, 6])


def build_cov(err, rho=0.0):
    n = len(err)
    if rho == 0.0:
        return np.diag(err**2)
    C = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            if i == j:
                C[i, j] = err[i] ** 2
            elif abs(i - j) == 1:
                C[i, j] = rho * err[i] * err[j]
    return C


def matched_cum_and_diff(tau_arr, alpha_s_mz, space="laplace", order=4, matching="additive",
                         mu_R_fac=1.0, mu_L_fac=1.0, N0=0.0, tau_max=None, p_mod=1,
                         mu_M_fac=None, variant="D", include_f1_ns=True,
                         consistent_sub=True, nlp_ns_scale=0.0, Q=Q_MZ, as_diff=True):
    """Unified matched thrust evaluation combining resummed spectrum with exact O(a_s)
    non-singular f_1(tau) and exact singular FO subtraction (through O(a_s^3) for N^4LL/N^3LL).
    Note: consistent_sub=True subtracts the FO expansion of the SAME modified-log resummed
    expression (exact via Cauchy circle in a_s for N0!=0 or tau_max!=None); consistent_sub=False
    subtracts the UNMODIFIED singular FO expansion (diagnostic of spurious tau^p power corrections!).
    """
    tau_arr = np.asarray(tau_arr, dtype=float)
    a_s = te.alpha_s_run(mu_R_fac * Q, alpha_s_mz, nf=5, nloop=min(5, order + 1)) / math.pi
    fo_ord = min(3, max(0, order - 1))  # NLL:0 (LO=1), NNLL:1 (NLO), N3LL:2 (NNLO), N4LL:3 (N3LO_sing)

    def eval_res_cum(tv, a_override=None, ord_use=order):
        if space == "laplace":
            if a_override is None:
                return te.laplace_cumulant(tv, alpha_s_mz, order=ord_use, mu_R_fac=mu_R_fac,
                                           mu_L_fac=mu_L_fac, N0=N0, p_mod=p_mod, as_diff=False, Q=Q)
            # Complex a_override for exact Cauchy subtraction
            b0 = te.thrust_betas(5)[0]
            x_n, dx_f = te._gl_hankel_nodes(c=1.0, angle_deg=135.0, t_max=100.0, n_panels=12, n_gl=28)
            # Full upper+lower branch for complex a_override
            ang = math.radians(135.0)
            dc = complex(math.cos(ang), math.sin(ang))
            edges = np.unique(np.concatenate([[0.0], np.geomspace(1e-4, 2.0, 6), np.geomspace(2.0, 100.0, 6)]))
            xi, wi = np.polynomial.legendre.leggauss(28)
            ts = np.concatenate([0.5*(a+b)+0.5*(b-a)*xi for a,b in zip(edges[:-1], edges[1:])])
            ws = np.concatenate([0.5*(b-a)*wi for a,b in zip(edges[:-1], edges[1:])])
            xs = np.concatenate([1.0 + ts * dc, 1.0 + ts * np.conj(dc)])
            w_all = np.concatenate([ws * dc / (2j * math.pi), -ws * np.conj(dc) / (2j * math.pi)])
            N_mat = xs[None, :] / np.asarray(tv, dtype=float)[:, None]
            if N0 == 0.0 and p_mod == 1:
                L_mat = np.log(N_mat)
            else:
                L_mat = (1.0 / p_mod) * np.log((mu_L_fac * N_mat) ** p_mod - N0) + math.log(1.0 / mu_L_fac)
            lam = a_override * b0 * L_mat
            fs = te.f_funcs_complex(lam, order=ord_use, nf=5)
            g = fs[0] / (a_override * b0)
            if ord_use >= 1: g = g + fs[1]
            if ord_use >= 2: g = g + a_override * fs[2]
            if ord_use >= 3: g = g + (a_override**2) * fs[3]
            if ord_use >= 4: g = g + (a_override**3) * fs[4]
            Cv = te.hard_C_coeffs(order=ord_use, nf=5, mu_R_fac=1.0)
            C_val = Cv[0] + Cv[1]*a_override + Cv[2]*a_override**2 + Cv[3]*a_override**3
            return C_val * ((np.exp(xs[None, :] + g) / xs[None, :]) @ w_all)
        elif space == "direct":
            return te.direct_tau_cum_and_diff(tv, alpha_s_mz, order=ord_use, variant=variant + "_cum",
                                              mu_R_fac=mu_R_fac, mu_L_fac=mu_L_fac,
                                              tau_max=tau_max, p_mod=p_mod, mu_M_fac=mu_M_fac,
                                              Q=Q, as_diff=False)
        else:
            raise ValueError(space)

    def eval_cum(tv):
        tv = np.asarray(tv, dtype=float)
        R_res = eval_res_cum(tv)
        if matching == "unmatched":
            R = R_res
        else:
            # Exact unmodified singular FO expansion (normalized to sigma_had)
            R1, R2, R3 = te.fo_singular_cum_coeffs(tv, nf=5)
            a_Q = te.alpha_s_run(Q, alpha_s_mz, nf=5, nloop=min(5, order + 1)) / math.pi
            b0, b1 = te.thrust_betas(5)[:2]
            LR = 2.0 * math.log(mu_R_fac)
            # Re-expand a_Q in a_s(mu_R): a_Q = a_s*(1 + b0*LR*a_s + (b0^2*LR^2+b1*LR)*a_s^2)
            R1_r = R1
            R2_r = R2 + b0 * LR * R1
            R3_r = R3 + 2.0 * b0 * LR * R2 + (b0**2 * LR**2 + b1 * LR) * R1
            R_sub = np.ones_like(tv)
            if consistent_sub and space == "laplace" and (N0 != 0.0 or p_mod != 1):
                # Exact Cauchy extraction in a_Q of FO expansion of the modified-log resummed cumulant,
                # then re-expanded into a_s(mu_R) using LR = 2*ln(mu_R_fac)!
                # Independent of alpha_s_mz and smooth in tau -> tabulate once per (order, N0, p_mod, mu_L_fac)
                # on a 120-pt log grid in [0.005, 0.55] and CubicSpline interpolate (<1e-9 rel err)!
                if not hasattr(matched_cum_and_diff, "_ck_cache"):
                    matched_cum_and_diff._ck_cache = {}
                ck_key = (int(order), round(float(N0), 10), int(p_mod), round(float(mu_L_fac), 10))
                if ck_key not in matched_cum_and_diff._ck_cache:
                    from scipy.interpolate import CubicSpline
                    t_grid = np.geomspace(0.005, 0.55, 120)
                    r_c, M_c = 0.008, 12
                    thc = np.linspace(0, 2 * math.pi, M_c, endpoint=False)
                    ac = r_c * np.exp(1j * thc)
                    vals_c = np.array([eval_res_cum(t_grid, a_override=a_i) for a_i in ac])
                    spls = [None]
                    lt_g = np.log(t_grid)
                    for k in range(1, 4):
                        ck_g = (np.mean(vals_c * np.exp(-1j * k * thc)[:, None], axis=0) / (r_c**k)).real
                        spls.append(CubicSpline(lt_g, ck_g, extrapolate=True))
                    matched_cum_and_diff._ck_cache[ck_key] = spls
                spls = matched_cum_and_diff._ck_cache[ck_key]
                lt_v = np.log(np.clip(tv, 0.005, 0.55))
                if fo_ord >= 1: R_sub = R_sub + a_s * spls[1](lt_v)
                if fo_ord >= 2: R_sub = R_sub + (a_s**2) * (spls[2](lt_v) + b0 * LR * spls[1](lt_v))
                if fo_ord >= 3: R_sub = R_sub + (a_s**3) * (spls[3](lt_v) + 2.0 * b0 * LR * spls[2](lt_v) + (b0**2 * LR**2 + b1 * LR) * spls[1](lt_v))
            else:
                if fo_ord >= 1: R_sub = R_sub + a_s * R1_r
                if fo_ord >= 2: R_sub = R_sub + (a_s**2) * R2_r
                if fo_ord >= 3: R_sub = R_sub + (a_s**3) * R3_r
            # If consistent_sub and direct space with modified log, compute exact subtraction using tau_eff!
            if consistent_sub and space == "direct" and (tau_max is not None or mu_M_fac is not None):
                if mu_M_fac is not None:
                    u = tv / mu_M_fac
                    active = u < 1.0
                    L_mod = np.where(active, np.log((mu_L_fac / np.maximum(tv, 1e-8) * np.maximum(1e-8, 1.0 - u))**p_mod + 1.0) / p_mod, 0.0)
                else:
                    arg = (mu_L_fac / tv)**p_mod + 1.0 - (1.0 / tau_max**p_mod)
                    active = (tv / mu_L_fac < tau_max) & (arg > 1.0)
                    L_mod = np.where(active, np.log(np.maximum(1.0, arg)) / p_mod, 0.0)
                L_eff = L_mod + math.log(1.0 / mu_L_fac)
                t_eff = np.where(active, np.exp(-L_eff), 1.0)
                R1e, R2e, R3e = te.fo_singular_cum_coeffs(t_eff, nf=5)
                R_sub = np.ones_like(tv)
                if fo_ord >= 1: R_sub = R_sub + a_s * R1e
                if fo_ord >= 2: R_sub = R_sub + (a_s**2) * (R2e + b0 * LR * R1e)
                if fo_ord >= 3: R_sub = R_sub + (a_s**3) * (R3e + 2.0 * b0 * LR * R2e + (b0**2 * LR**2 + b1 * LR) * R1e)
                # Note at t_eff = 1, subtract the constant term to keep R_FO -> R_res at endpoint!
                # Actually R_sing(t_eff) -> R(1), matching direct_tau(L=0) = C(a_s)!

            # Exact O(alpha_s) non-singular contribution (normalized to sigma_had)
            f1c = 0.5 * te.f1_nonsing_cum(tv) if include_f1_ns else np.zeros_like(tv)
            R_fo = np.ones_like(tv)
            if fo_ord >= 1:
                R_fo = R_fo + a_s * (R1_r + f1c)
            if fo_ord >= 2:
                # NOTE: exact EVENT2 f2_ns is NOT loaded; add optional NLP-constrained sensitivity ansatz if nlp_ns_scale != 0
                f2_nlp = np.zeros_like(tv)
                if nlp_ns_scale != 0.0:
                    # 2412.15164 Eq.(2.10): leading NLP log in f_2(tau) is a_3 = -8/3 ln^3(tau/t_cut) in (a_s/2pi)^2
                    lt_c = np.log(np.clip(tv, 1e-5, 1.0 / 3.0) / 0.095)
                    # Integral of -(8/3) ln^3(tau/0.095) normalized to R_2^ns constraint
                    f2_nlp = nlp_ns_scale * 0.25 * (-8.0 / 3.0) * (tv * (lt_c**3 - 3 * lt_c**2 + 6 * lt_c - 6))
                R_fo = R_fo + (a_s**2) * (R2_r + b0 * LR * f1c + f2_nlp)
            if fo_ord >= 3:
                f3_nlp = np.zeros_like(tv)
                if nlp_ns_scale != 0.0:
                    # 2412.15164 Eq.(2.12): leading NLP log in f_3(tau) is l_5 = -592/81 ln^5(tau/0.09)
                    lt_c = np.log(np.clip(tv, 1e-5, 1.0 / 3.0) / 0.09)
                    f3_nlp = nlp_ns_scale * 0.125 * (-592.0 / 81.0) * (tv * lt_c**5)
                R_fo = R_fo + (a_s**3) * (R3_r + (b0**2 * LR**2 + b1 * LR) * f1c + f3_nlp)

            if matching == "additive":
                R = R_res + R_fo - R_sub
            elif matching == "multiplicative":
                # R = R_res * (R_fo / R_sub) = R_res * (1 + (R_fo - R_sub)/R_sub)
                R = R_res * (R_fo / np.maximum(1e-6, R_sub))
            elif matching == "logR":
                # ln R = ln R_res + ln(R_fo) - ln(R_sub)
                R = R_res * np.exp(np.log(np.maximum(1e-6, R_fo)) - np.log(np.maximum(1e-6, R_sub)))
            else:
                raise ValueError(matching)
        return R

    if space == "direct" and variant in ("A", "B") and matching == "unmatched" and as_diff:
        return te.direct_tau_cum_and_diff(tau_arr, alpha_s_mz, order=order, variant=variant,
                                          mu_R_fac=mu_R_fac, mu_L_fac=mu_L_fac,
                                          tau_max=tau_max, p_mod=p_mod, mu_M_fac=mu_M_fac,
                                          Q=Q, as_diff=True)
    if not as_diff:
        return eval_cum(tau_arr)
    h = 1e-3 * tau_arr
    if tau_max is not None:
        h = np.minimum(h, 0.05 * np.maximum(1e-5, tau_max * mu_L_fac - tau_arr))
    pts = np.concatenate([tau_arr - 2 * h, tau_arr - h, tau_arr + h, tau_arr + 2 * h])
    vals = eval_cum(pts)
    n = len(tau_arr)
    return (vals[:n] - 8.0 * vals[n:2*n] + 8.0 * vals[2*n:3*n] - vals[3*n:]) / (12.0 * h)


def bin_avg(spec_fn, t_lo, t_hi):
    """4-point Gauss-Legendre bin average over each [t_lo[i], t_hi[i]]."""
    xi, wi = np.polynomial.legendre.leggauss(4)
    u = 0.5 * (xi + 1.0)
    w = 0.5 * wi
    pts = (t_lo[:, None] + (t_hi - t_lo)[:, None] * u[None, :]).ravel()
    vals = spec_fn(pts).reshape(len(t_lo), 4)
    return vals @ w


def fit_2param(data, mask, model_eval, init=(0.116, 0.40), bounds=((0.095, 0.140), (0.05, 1.5)), rho=0.0):
    """Correlated chi^2 fit returning best-fit params, covariance, correlation, chi2/dof."""
    t_lo = data["t_lo"][mask]
    t_hi = data["t_hi"][mask]
    y = data["val"][mask]
    err = data["err"][mask]
    cov = build_cov(err, rho=rho)
    cinv = np.linalg.inv(cov)
    n = len(y)

    def chi2(p):
        if any(p[i] < bounds[i][0] or p[i] > bounds[i][1] for i in range(len(p))):
            return 1e12
        pred = bin_avg(lambda t: model_eval(t, p), t_lo, t_hi)
        if not np.all(np.isfinite(pred)):
            return 1e12
        r = pred - y
        return float(r @ cinv @ r)

    res = optimize.minimize(chi2, init, method="Nelder-Mead", options={"xatol": 2e-5, "fatol": 2e-5, "maxiter": 250})
    # Polish with L-BFGS-B for crisp minimum (capped iterations to prevent flat-valley stalls)
    res2 = optimize.minimize(chi2, res.x, method="L-BFGS-B", bounds=bounds, options={"ftol": 1e-8, "eps": 2e-5, "maxiter": 60, "maxfun": 250})
    p_opt = res2.x if res2.fun <= res.fun else res.x
    c_opt = min(res.fun, res2.fun)
    # Numerical Jacobian of residuals for Gauss-Newton covariance (stable!)
    k = len(p_opt)
    J = np.zeros((n, k))
    y0 = bin_avg(lambda t: model_eval(t, p_opt), t_lo, t_hi)
    for j in range(k):
        dp = max(1e-5, 1e-3 * abs(p_opt[j]))
        if j == 0: dp = 2e-4
        pp = p_opt.copy(); pp[j] += dp
        pm = p_opt.copy(); pm[j] -= dp
        J[:, j] = (bin_avg(lambda t: model_eval(t, pp), t_lo, t_hi) - bin_avg(lambda t: model_eval(t, pm), t_lo, t_hi)) / (2.0 * dp)
    F = J.T @ cinv @ J
    try:
        pcov = np.linalg.inv(F)
    except np.linalg.LinAlgError:
        pcov = np.linalg.pinv(F)
    perr = np.sqrt(np.maximum(0.0, np.diag(pcov)))
    corr = pcov / np.outer(np.maximum(1e-15, perr), np.maximum(1e-15, perr))
    dof = n - k
    hit_bound = any(abs(p_opt[i] - bounds[i][0]) < 2e-4 or abs(p_opt[i] - bounds[i][1]) < 2e-4 for i in range(k))
    return dict(params=p_opt.tolist(), errors=perr.tolist(), cov=pcov.tolist(), corr=corr.tolist(),
                chi2=float(c_opt), dof=int(dof), chi2_dof=float(c_opt / max(1, dof)), hit_bound=bool(hit_bound))


def main():
    t0 = time.time()
    out = {"meta": {"Q_MZ": Q_MZ, "alpha_s_ref": 0.118, "note_nonsing": "Exact O(alpha_s) f_1(tau) included; O(alpha_s^2, alpha_s^3) non-singular NOT loaded from EVENT2/CoLoRFulNNLO (zero by default, tested via NLP-constrained sensitivity only)."}}

    # 1. SCET fixed-scale vs exact FO O(a_s^3) check (sigma_had norm)
    print("=== 1. SCET fixed-scale (sigma_had norm) vs exact FO O(a_s^3) ===")
    taus_chk = np.array([0.04, 0.08, 0.12, 0.20])
    a_sm = 0.01 / math.pi
    R1, R2, R3 = te.fo_singular_cum_coeffs(taus_chk, nf=5)
    R_fo = 1.0 + a_sm * R1 + a_sm**2 * R2 + a_sm**3 * R3
    scet_f = te.scet_cumulant_and_diff(taus_chk, 0.01, order=3, profile_scheme="fixed", include_f1_ns=False, deriv_mode="cumulant_only", norm_to="sigma_had")
    rel_scet = float(np.max(np.abs(scet_f - R_fo) / R_fo))
    print(f"  max rel diff (alpha_s=0.01): {rel_scet:.3e}")
    # Also check differential (c3H cancels in derivative!)
    h = 1e-3 * taus_chk
    R1p, R2p, R3p = te.fo_singular_cum_coeffs(taus_chk + h, nf=5)
    R1m, R2m, R3m = te.fo_singular_cum_coeffs(taus_chk - h, nf=5)
    dR_fo = ((a_sm * (R1p - R1m) + a_sm**2 * (R2p - R2m) + a_sm**3 * (R3p - R3m)) / (2 * h))
    dR_scet = te.scet_cumulant_and_diff(taus_chk, 0.01, order=3, profile_scheme="fixed", include_f1_ns=False, deriv_mode="fixed_mu", norm_to="sigma_had")
    rel_dscet = float(np.max(np.abs(dR_scet - dR_fo) / np.abs(dR_fo)))
    print(f"  differential max rel diff (c3H cancels): {rel_dscet:.3e}")
    out["scet_fo_check"] = {"cum_rel_diff_alpha001": rel_scet, "diff_rel_diff_alpha001": rel_dscet}

    # 2. Solve unitarity N0 (p=1 and p=2) at alpha_s=0.118, N^4LL (unmatched) and matched!
    N0_p1 = optimize.brentq(lambda n0: float(te.laplace_cumulant([0.5], 0.118, order=4, N0=n0, p_mod=1, as_diff=False)[0]) - 1.0, -5.0, 1.5)
    N0_p2 = optimize.brentq(lambda n0: float(te.laplace_cumulant([0.5], 0.118, order=4, N0=n0, p_mod=2, as_diff=False)[0]) - 1.0, -10.0, 3.0)
    print(f"\n=== 2. Solved unitarity shifts (R_log(0.5)=1.0, alpha_s=0.118, N^4LL) ===")
    print(f"  N0(p=1) = {N0_p1:.5f},  N0(p=2) = {N0_p2:.5f}")
    # Explicit unitarity integral check: int_0^{0.5} dtau dR/dtau vs R(0.5)
    R_05_unm = float(te.laplace_cumulant([0.5], 0.118, order=4, N0=0.0, p_mod=1, as_diff=False)[0])
    R_05_p1 = float(te.laplace_cumulant([0.5], 0.118, order=4, N0=N0_p1, p_mod=1, as_diff=False)[0])
    R_05_p2 = float(te.laplace_cumulant([0.5], 0.118, order=4, N0=N0_p2, p_mod=2, as_diff=False)[0])
    R_05_dD_no = float(te.direct_tau_cum_and_diff([0.5], 0.118, order=4, variant="D_cum", tau_max=None, as_diff=False)[0])
    R_05_dD_p1 = float(te.direct_tau_cum_and_diff([0.5], 0.118, order=4, variant="D_cum", tau_max=0.5, p_mod=1, as_diff=False)[0])
    R_05_dD_p2 = float(te.direct_tau_cum_and_diff([0.5], 0.118, order=4, variant="D_cum", tau_max=0.5, p_mod=2, as_diff=False)[0])
    # Also check matched R(1/3) and integrated differential over [0.01, 0.5] (avoiding Landau pole < 0.003)
    xg, wg = np.polynomial.legendre.leggauss(64)
    tg = 0.01 + 0.245 * (xg + 1.0)
    wtg = 0.245 * wg
    int_dD_p1 = float(np.sum(wtg * te.direct_tau_cum_and_diff(tg, 0.118, order=4, variant="D", tau_max=0.5, p_mod=1, as_diff=True)))
    R_001_dD_p1 = float(te.direct_tau_cum_and_diff([0.01], 0.118, order=4, variant="D_cum", tau_max=0.5, p_mod=1, as_diff=False)[0])
    int_lap_p1 = float(np.sum(wtg * te.laplace_cumulant(tg, 0.118, order=4, N0=N0_p1, p_mod=1, as_diff=True)))
    R_001_lap_p1 = float(te.laplace_cumulant([0.01], 0.118, order=4, N0=N0_p1, p_mod=1, as_diff=False)[0])
    R_033_mat = float(matched_cum_and_diff([1.0 / 3.0], 0.118, space="laplace", order=4, matching="additive", as_diff=False)[0])
    print(f"  R_log(0.5): Lap(N0=0)={R_05_unm:.6f}, Lap(N0,p=1)={R_05_p1:.6f}, Lap(N0,p=2)={R_05_p2:.6f}, DirD(nomod)={R_05_dD_no:.6f}, DirD(p=1)={R_05_dD_p1:.6f}, DirD(p=2)={R_05_dD_p2:.6f}")
    print(f"  int_0.01^0.5 dR/dtau + R(0.01): DirD(p=1)={int_dD_p1 + R_001_dD_p1:.6f} (vs R(0.5)={R_05_dD_p1:.6f}), Lap(N0,p=1)={int_lap_p1 + R_001_lap_p1:.6f} (vs R(0.5)={R_05_p1:.6f}), R_mat(1/3)={R_033_mat:.6f}")
    out["unitarity_N0"] = {
        "p1": float(N0_p1), "p2": float(N0_p2),
        "R_05_lap_unm": R_05_unm, "R_05_lap_p1": R_05_p1, "R_05_lap_p2": R_05_p2,
        "R_05_dirD_nomod": R_05_dD_no, "R_05_dirD_p1": R_05_dD_p1, "R_05_dirD_p2": R_05_dD_p2,
        "int_001_05_plus_R001_dirD_p1": int_dD_p1 + R_001_dD_p1,
        "int_001_05_plus_R001_lap_p1": int_lap_p1 + R_001_lap_p1,
        "R_001_lap_p1": R_001_lap_p1, "R_001_dirD_p1": R_001_dD_p1, "R_mat_1over3": R_033_mat,
    }

    # 3. Step-by-step ablation table at alpha_s=0.118, Q=91.1876 GeV
    tau_dij = np.array([0.06, 0.08, 0.10, 0.12, 0.15])
    tau_trn = np.array([0.15, 0.20, 0.25, 0.30, 0.33])
    tau_all = np.unique(np.concatenate([tau_dij, tau_trn]))

    # Baseline 1: Unmodified Laplace N^4LL (unmatched)
    base_unm = matched_cum_and_diff(tau_all, 0.118, space="laplace", order=4, matching="unmatched")
    # Baseline 2: Unmodified Laplace N^4LL + additive matching (exact f1_ns + singular to O(a_s^3))
    base_mat = matched_cum_and_diff(tau_all, 0.118, space="laplace", order=4, matching="additive", include_f1_ns=True)

    def summarize(label, vals, ref, ref_name):
        r = vals / ref - 1.0
        md = slice(0, 5)   # [0.06..0.15]
        mt = slice(4, 9)   # [0.15..0.33]
        d_mean = float(np.mean(r[md]) * 100)
        d_max = float(np.max(np.abs(r[md])) * 100)
        d_slope = float((r[4] - r[0]) * 100)  # % change from 0.06 to 0.15
        t_mean = float(np.mean(r[mt]) * 100)
        t_max = float(np.max(np.abs(r[mt])) * 100)
        print(f"  {label:46s} | dij: {d_mean:+6.2f}% (max {d_max:5.2f}%, slp {d_slope:+6.2f}%) | trn: {t_mean:+6.2f}% (max {t_max:5.2f}%)")
        return dict(label=label, ref=ref_name, vals=vals.tolist(), rel_pct=(r * 100).tolist(),
                    dijet_mean_pct=d_mean, dijet_max_abs_pct=d_max, dijet_slope_pct=d_slope,
                    trans_mean_pct=t_mean, trans_max_abs_pct=t_max)

    print("\n=== 3A. Ablation vs UNMATCHED Laplace N^4LL (N0=0) at alpha_s=0.118 ===")
    abl_unm = []
    configs_unm = [
        ("Laplace LL   (unmatched, N0=0)", dict(space="laplace", order=0, matching="unmatched")),
        ("Laplace NLL  (unmatched, N0=0)", dict(space="laplace", order=1, matching="unmatched")),
        ("Laplace NNLL (unmatched, N0=0)", dict(space="laplace", order=2, matching="unmatched")),
        ("Laplace N3LL (unmatched, N0=0)", dict(space="laplace", order=3, matching="unmatched")),
        ("Laplace N4LL (unmatched, N0=0) [base]", dict(space="laplace", order=4, matching="unmatched")),
        ("Direct A N4LL (diff trunc, no mod)", dict(space="direct", order=4, variant="A", matching="unmatched", tau_max=None)),
        ("Direct B N4LL (diff trunc-exp, no mod)", dict(space="direct", order=4, variant="B", matching="unmatched", tau_max=None)),
        ("Direct C N4LL (cum trunc, no mod)", dict(space="direct", order=4, variant="C", matching="unmatched", tau_max=None)),
        ("Direct D N4LL (cum trunc-exp, no mod)", dict(space="direct", order=4, variant="D", matching="unmatched", tau_max=None)),
        ("Laplace N4LL (unitarity N0=-1.23, p=1)", dict(space="laplace", order=4, N0=N0_p1, p_mod=1, matching="unmatched")),
        ("Laplace N4LL (unitarity N0, p=2)", dict(space="laplace", order=4, N0=N0_p2, p_mod=2, matching="unmatched")),
        ("Direct D N4LL (tau_max=0.5, p=1)", dict(space="direct", order=4, variant="D", tau_max=0.5, p_mod=1, matching="unmatched")),
        ("Direct D N4LL (tau_max=0.5, p=2)", dict(space="direct", order=4, variant="D", tau_max=0.5, p_mod=2, matching="unmatched")),
        ("Direct D N4LL (tau_max=1/3, p=1)", dict(space="direct", order=4, variant="D", tau_max=1.0/3.0, p_mod=1, matching="unmatched")),
        ("Direct D N4LL (smooth mu_M=0.4, p=1)", dict(space="direct", order=4, variant="D", mu_M_fac=0.4, p_mod=1, matching="unmatched")),
        ("Direct D N4LL (smooth mu_M=0.3, p=1)", dict(space="direct", order=4, variant="D", mu_M_fac=0.3, p_mod=1, matching="unmatched")),
        ("Direct D N4LL (smooth mu_M=0.5, p=1)", dict(space="direct", order=4, variant="D", mu_M_fac=0.5, p_mod=1, matching="unmatched")),
    ]
    for lbl, kw in configs_unm:
        v = matched_cum_and_diff(tau_all, 0.118, **kw)
        abl_unm.append(summarize(lbl, v, base_unm, "laplace_n4ll_unm"))

    # Add Direct D(p=1, tau_max=0.5) vs Laplace(N0, p=1) direct head-to-head!
    v_lap_u1 = matched_cum_and_diff(tau_all, 0.118, space="laplace", order=4, N0=N0_p1, p_mod=1, matching="unmatched")
    v_dir_p1 = matched_cum_and_diff(tau_all, 0.118, space="direct", order=4, variant="D", tau_max=0.5, p_mod=1, matching="unmatched")
    abl_unm.append(summarize("HEAD-TO-HEAD: Direct D(p=1)/Lap(N0,p=1) [unm]", v_dir_p1, v_lap_u1, "laplace_u1_unm"))

    # Add Borel vs Minimal Prescription at NLL
    v_nll_mp = te.laplace_cumulant(tau_dij, 0.118, order=1, as_diff=True)
    v_nll_bo2 = te.borel_diff_nll(tau_dij, 0.118, W=2.0)
    v_nll_bo3 = te.borel_diff_nll(tau_dij, 0.118, W=3.0)
    borel_comp = {
        "tau": tau_dij.tolist(),
        "mp_nll": v_nll_mp.tolist(),
        "borel_W2_pct": ((v_nll_bo2 / v_nll_mp - 1) * 100).tolist(),
        "borel_W3_pct": ((v_nll_bo3 / v_nll_mp - 1) * 100).tolist(),
    }
    print(f"  Borel(W=2) vs MP at NLL (dijet): max |diff| = {max(abs(x) for x in borel_comp['borel_W2_pct']):.4f}%, Borel(W=3): max |diff| = {max(abs(x) for x in borel_comp['borel_W3_pct']):.4f}%")

    print("\n=== 3B. Ablation vs MATCHED Laplace N^4LL (additive + exact f_1^ns, N0=0) ===")
    abl_mat = []
    configs_mat = [
        ("Laplace N4LL + add + f1_ns (N0=0) [base]", dict(space="laplace", order=4, matching="additive", include_f1_ns=True)),
        ("Laplace N4LL + add (NO f1_ns)", dict(space="laplace", order=4, matching="additive", include_f1_ns=False)),
        ("Laplace N4LL + mult + f1_ns (N0=0)", dict(space="laplace", order=4, matching="multiplicative", include_f1_ns=True)),
        ("Laplace N4LL + logR + f1_ns (N0=0)", dict(space="laplace", order=4, matching="logR", include_f1_ns=True)),
        ("Laplace N4LL (N0, p=1) + add CONSISTENT sub", dict(space="laplace", order=4, N0=N0_p1, p_mod=1, matching="additive", consistent_sub=True)),
        ("Laplace N4LL (N0, p=1) + add INCONSIST sub", dict(space="laplace", order=4, N0=N0_p1, p_mod=1, matching="additive", consistent_sub=False)),
        ("Direct D N4LL (no mod) + add + f1_ns", dict(space="direct", order=4, variant="D", tau_max=None, matching="additive")),
        ("Direct D N4LL (p=1,tm=0.5) + add CONSIST sub", dict(space="direct", order=4, variant="D", tau_max=0.5, p_mod=1, matching="additive", consistent_sub=True)),
        ("Direct D N4LL (p=1,tm=0.5) + add INCONSIST", dict(space="direct", order=4, variant="D", tau_max=0.5, p_mod=1, matching="additive", consistent_sub=False)),
        ("Direct D N4LL (p=2,tm=0.5) + add CONSIST sub", dict(space="direct", order=4, variant="D", tau_max=0.5, p_mod=2, matching="additive", consistent_sub=True)),
        ("Direct D N4LL (mu_M=0.4) + add CONSIST sub", dict(space="direct", order=4, variant="D", mu_M_fac=0.4, p_mod=1, matching="additive", consistent_sub=True)),
        ("Laplace N4LL + add + f1 + NLP f2,f3 (+1)", dict(space="laplace", order=4, matching="additive", nlp_ns_scale=+1.0)),
        ("Laplace N4LL + add + f1 + NLP f2,f3 (-1)", dict(space="laplace", order=4, matching="additive", nlp_ns_scale=-1.0)),
        ("Laplace N3LL + add + f1_ns (N0=0)", dict(space="laplace", order=3, matching="additive", include_f1_ns=True)),
        ("Direct D N3LL (no mod) + add + f1_ns", dict(space="direct", order=3, variant="D", tau_max=None, matching="additive")),
    ]
    for lbl, kw in configs_mat:
        v = matched_cum_and_diff(tau_all, 0.118, **kw)
        abl_mat.append(summarize(lbl, v, base_mat, "laplace_n4ll_mat"))

    # Add SCET variants vs base_mat!
    for lbl, skw in [
        ("SCET N3LL' (2024 prof, fixed_mu, MSbar, f1)", dict(order=3, profile_scheme="2024", gap_scheme="msbar", deriv_mode="fixed_mu", include_f1_ns=True)),
        ("SCET N3LL' (2024 prof, cumulant, MSbar, f1)", dict(order=3, profile_scheme="2024", gap_scheme="msbar", deriv_mode="cumulant", include_f1_ns=True)),
        ("SCET N3LL' (2024 prof, fixed_mu, R-gap, f1)", dict(order=3, profile_scheme="2024", gap_scheme="rgap", deriv_mode="fixed_mu", include_f1_ns=True)),
        ("SCET N3LL' (2010 prof, fixed_mu, MSbar, f1)", dict(order=3, profile_scheme="2010", gap_scheme="msbar", deriv_mode="fixed_mu", include_f1_ns=True)),
        ("SCET N3LL' (fixed mu=Q, fixed_mu, MSbar, f1)", dict(order=3, profile_scheme="fixed", gap_scheme="msbar", deriv_mode="fixed_mu", include_f1_ns=True)),
    ]:
        v = te.scet_cumulant_and_diff(tau_all, 0.118, norm_to="sigma_had", **skw)
        abl_mat.append(summarize(lbl, v, base_mat, "laplace_n4ll_mat"))

    # 7-point (mu_R, mu_L) scale variation bands at N^4LL matched (Laplace vs Direct D)
    print("\n=== 3C. 7-point (mu_R, mu_L) scale bands at N^4LL (tau in [0.06, 0.15]) ===")
    scales7 = [(1, 1), (0.5, 1), (2, 1), (1, 0.5), (1, 2), (0.5, 0.5), (2, 2)]
    lap_s = np.array([matched_cum_and_diff(tau_dij, 0.118, space="laplace", order=4, matching="additive", mu_R_fac=mr, mu_L_fac=ml) for mr, ml in scales7])
    dir_s = np.array([matched_cum_and_diff(tau_dij, 0.118, space="direct", order=4, variant="D", tau_max=None, matching="additive", mu_R_fac=mr, mu_L_fac=ml) for mr, ml in scales7])
    scale_bands = {
        "tau": tau_dij.tolist(),
        "lap_min_pct": ((lap_s.min(0) / lap_s[0] - 1) * 100).tolist(),
        "lap_max_pct": ((lap_s.max(0) / lap_s[0] - 1) * 100).tolist(),
        "dir_vs_lap_pct": ((dir_s[0] / lap_s[0] - 1) * 100).tolist(),
        "dir_min_vs_lap_pct": ((dir_s.min(0) / lap_s[0] - 1) * 100).tolist(),
        "dir_max_vs_lap_pct": ((dir_s.max(0) / lap_s[0] - 1) * 100).tolist(),
    }
    for i, tv in enumerate(tau_dij):
        print(f"  tau={tv:.2f}: Lap 7pt=[{scale_bands['lap_min_pct'][i]:+.2f}%, {scale_bands['lap_max_pct'][i]:+.2f}%] | Dir D={scale_bands['dir_vs_lap_pct'][i]:+.2f}% (7pt=[{scale_bands['dir_min_vs_lap_pct'][i]:+.2f}%, {scale_bands['dir_max_vs_lap_pct'][i]:+.2f}%])")

    # 4. SCET profile-parameter breakdown (Task Force Sec. 4.2 #5!)
    print("\n=== 4. SCET 2024 profile-parameter breakdown (tau=0.06..0.15, MSbar, fixed_mu) ===")
    scet_base = te.scet_cumulant_and_diff(tau_dij, 0.118, order=3, gap_scheme="msbar", deriv_mode="fixed_mu", include_f1_ns=True)
    prof_ranges = [
        ("eH_coupled", "eH", 0.5, 2.0, {}), ("eH_pure_muH", "eH", 0.5, 2.0, {"pure_muH": True}),
        ("rs", "rs", 1.5, 2.5, {}), ("eJ", "eJ", -1.5, 1.5, {}),
        ("t2", "t2", 0.225, 0.275, {}), ("ts", "ts", 0.375, 0.425, {}), ("ns", "ns", -1.0, 1.0, {}),
        ("n0", "n0", 1.5, 2.5, {}), ("n1", "n1", 8.5, 11.5, {}),
    ]
    prof_breakdown = {}
    for key_lbl, name, lo, hi, extra in prof_ranges:
        p_lo = dict(extra); p_lo[name] = lo
        p_hi = dict(extra); p_hi[name] = hi
        vlo = te.scet_cumulant_and_diff(tau_dij, 0.118, order=3, profile_params=p_lo, gap_scheme="msbar", deriv_mode="fixed_mu", include_f1_ns=True)
        vhi = te.scet_cumulant_and_diff(tau_dij, 0.118, order=3, profile_params=p_hi, gap_scheme="msbar", deriv_mode="fixed_mu", include_f1_ns=True)
        plo = (vlo / scet_base - 1) * 100
        phi = (vhi / scet_base - 1) * 100
        prof_breakdown[key_lbl] = {"lo": lo, "hi": hi, "lo_pct": plo.tolist(), "hi_pct": phi.tolist(),
                                   "max_abs_pct": float(max(np.max(np.abs(plo)), np.max(np.abs(phi))))}
        print(f"  {key_lbl:12s} [{lo:5.3f}, {hi:5.3f}]: lo mean={plo.mean():+6.2f}%, hi mean={phi.mean():+6.2f}%, max|d|={prof_breakdown[key_lbl]['max_abs_pct']:5.2f}%")

    # 5. Load real ALEPH 2004 Thrust tables (91.2, 133, 189, 206 GeV)
    a91 = load_aleph_table(os.path.join(BASE_DIR, "data", "aleph2004_thrust_91.2GeV_t54.csv"), is_thrust=True)
    a133 = load_aleph_table(os.path.join(BASE_DIR, "data", "aleph2004_thrust_133GeV_t55.csv"), is_thrust=False)
    a189 = load_aleph_table(os.path.join(BASE_DIR, "data", "aleph2004_thrust_189GeV_t59.csv"), is_thrust=False)
    a206 = load_aleph_table(os.path.join(BASE_DIR, "data", "aleph2004_thrust_206GeV_t61.csv"), is_thrust=False)

    # Synthetic closure dataset generated from Truth = Laplace N^4LL (N0=0, add+f1_ns) + shift(Omega_1=0.40 GeV) at alpha_s=0.1180
    truth_fn = lambda t: te.convolve_np(t, lambda tp: matched_cum_and_diff(tp, 0.1180, space="laplace", order=4, matching="additive"), model="shift", params=(0.40,), Q=Q_MZ)
    synth = dict(a91)
    synth["val"] = bin_avg(truth_fn, a91["t_lo"], a91["t_hi"])

    # Fit helper wrapping resummation + NP model
    def make_model(space="laplace", order=4, matching="additive", N0=0.0, tau_max=None, p_mod=1,
                   mu_M_fac=None, variant="D", consistent_sub=True, np_model="shift",
                   scet_kw=None, Q=Q_MZ, anom_tau_dep=False, include_f1_ns=True):
        def ev(t, p):
            al = p[0]
            if space == "scet":
                sk = dict(order=3, profile_scheme="2024", gap_scheme="msbar", deriv_mode="fixed_mu", include_f1_ns=True, norm_to="sigma_had")
                if scet_kw: sk.update(scet_kw)
                spec = lambda tp: te.scet_cumulant_and_diff(tp, al, Q=Q, **sk)
            else:
                spec = lambda tp: matched_cum_and_diff(tp, al, space=space, order=order, matching=matching,
                                                       N0=N0, tau_max=tau_max, p_mod=p_mod, mu_M_fac=mu_M_fac,
                                                       variant=variant, consistent_sub=consistent_sub,
                                                       include_f1_ns=include_f1_ns, Q=Q)
            if np_model in ("gaussian", "shape_func_msbar", "shape_func_rgap"):
                # Evaluate smooth partonic spectrum once on a 110-pt log grid in [0.005, 0.42] and spline-interpolate
                # (zeroing below the Landau-pole turnover at tau<0.005 and non-finite spikes for peak-window stability!).
                from scipy.interpolate import CubicSpline
                t_sp = np.geomspace(0.005, 0.42, 110)
                s_sp = spec(t_sp)
                fin = np.isfinite(s_sp) & (np.abs(s_sp) < 1e4)
                if fin.sum() < 10:
                    return np.full_like(np.asarray(t, dtype=float), 1e12)
                cs = CubicSpline(np.log(t_sp[fin]), np.maximum(0.0, s_sp[fin]), extrapolate=False)
                t_lo_ok = float(t_sp[fin][0])
                def spec_fast(tp):
                    tp = np.asarray(tp, dtype=float)
                    ok = (tp >= t_lo_ok) & (tp <= 0.42)
                    out = np.zeros_like(tp)
                    if np.any(ok):
                        out[ok] = np.maximum(0.0, cs(np.log(tp[ok])))
                    return out
                if np_model == "gaussian":
                    return te.convolve_np(t, spec_fast, model="gaussian", params=(p[1], p[2]), Q=Q, n_grid=80)
                return te.convolve_np(t, spec_fast, model=np_model, params=(p[1],), Q=Q, n_grid=80)
            elif np_model == "anom_shift":
                return te.convolve_np(t, spec, model="anom_shift", params=(p[1],), Q=Q, anom_tau_dep=anom_tau_dep, alpha_s_mz=al)
            else:
                return te.convolve_np(t, spec, model="shift", params=(p[1],), Q=Q)
        return ev

    # 6. Synthetic closure fits (dijet [0.06, 0.15]) isolating pure theory shift!
    m_dij_91 = (a91["t_lo"] >= 0.0599) & (a91["t_hi"] <= 0.1501)
    m_pk_91 = (a91["t_lo"] >= 0.0199) & (a91["t_hi"] <= 0.1501)
    m_dt_91 = (a91["t_lo"] >= 0.0599) & (a91["t_hi"] <= 0.3301)
    m_tr_91 = (a91["t_lo"] >= 0.1499) & (a91["t_hi"] <= 0.3301)

    print(f"\n=== 5. Synthetic closure fits (truth: Lap N4LL add+f1, alpha_s=0.1180, Omega_1=0.40, {m_dij_91.sum()} bins [0.06,0.15]) ===")
    closure_res = {}
    closure_models = [
        ("Lap N4LL (N0=0) add+f1 [truth]", dict(space="laplace", order=4, matching="additive")),
        ("Lap N4LL (N0, p=1) unmatched", dict(space="laplace", order=4, matching="unmatched", N0=N0_p1, p_mod=1)),
        ("Lap N4LL (N0, p=1) add CONSIST", dict(space="laplace", order=4, matching="additive", N0=N0_p1, p_mod=1, consistent_sub=True)),
        ("Lap N4LL (N0, p=1) add INCONSIST", dict(space="laplace", order=4, matching="additive", N0=N0_p1, p_mod=1, consistent_sub=False)),
        ("Direct D N4LL (no mod) add+f1", dict(space="direct", order=4, variant="D", matching="additive", tau_max=None)),
        ("Direct D N4LL (p=1,tm=0.5) unmatched", dict(space="direct", order=4, variant="D", matching="unmatched", tau_max=0.5, p_mod=1)),
        ("Direct D N4LL (p=1,tm=0.5) add CONSIST", dict(space="direct", order=4, variant="D", matching="additive", tau_max=0.5, p_mod=1, consistent_sub=True)),
        ("Direct D N4LL (p=1,tm=0.5) add INCONSIST", dict(space="direct", order=4, variant="D", matching="additive", tau_max=0.5, p_mod=1, consistent_sub=False)),
        ("Direct D N4LL (mu_M=0.4) add CONSIST", dict(space="direct", order=4, variant="D", matching="additive", mu_M_fac=0.4, p_mod=1, consistent_sub=True)),
        ("SCET N3LL' (2024, fixed_mu, MSbar)", dict(space="scet", scet_kw=dict(gap_scheme="msbar", deriv_mode="fixed_mu"))),
        ("SCET N3LL' (2024, cumulant, MSbar)", dict(space="scet", scet_kw=dict(gap_scheme="msbar", deriv_mode="cumulant"))),
        ("SCET N3LL' (2024, fixed_mu, R-gap)", dict(space="scet", scet_kw=dict(gap_scheme="rgap", deriv_mode="fixed_mu"))),
    ]
    for lbl, kw in closure_models:
        r = fit_2param(synth, m_dij_91, make_model(**kw), init=(0.118, 0.35), bounds=((0.095, 0.145), (-0.8, 1.5)))
        da = r["params"][0] - 0.1180
        do = r["params"][1] - 0.40
        bf = " [BND]" if r["hit_bound"] else ""
        print(f"  {lbl:42s}: a_s={r['params'][0]:.5f} (Δ={da:+.5f}), Ω1={r['params'][1]:.4f} (Δ={do:+.4f}), χ²/dof={r['chi2_dof']:.3f}{bf}")
        closure_res[lbl] = dict(r, delta_alpha_s=da, delta_omega1=do)

    # 7. Real ALEPH 2004 Table 54 fits across 4 windows and NP models
    print(f"\n=== 6. Real ALEPH 2004 Table 54 (91.2 GeV) fits ===")
    aleph_fits = {}
    for wname, mask in [("dijet_0.06_0.15", m_dij_91), ("peak_0.02_0.15", m_pk_91),
                        ("full_0.06_0.33", m_dt_91), ("trans_0.15_0.33", m_tr_91)]:
        print(f"\n  --- Window: {wname} ({mask.sum()} bins) ---")
        aleph_fits[wname] = {}
        models_w = [
            ("Lap N4LL (N0=0) + shift", dict(space="laplace", order=4, matching="additive", np_model="shift"), (0.116, 0.40), ((0.095, 0.135), (0.05, 1.5))),
            ("Lap N4LL (N0,p=1) unm + shift", dict(space="laplace", order=4, matching="unmatched", N0=N0_p1, p_mod=1, np_model="shift"), (0.120, 0.40), ((0.095, 0.145), (0.05, 1.5))),
            ("Lap N4LL (N0,p=1) addC + shift", dict(space="laplace", order=4, matching="additive", N0=N0_p1, p_mod=1, consistent_sub=True, np_model="shift"), (0.116, 0.40), ((0.095, 0.140), (0.05, 1.5))),
            ("Direct D N4LL (no mod) + shift", dict(space="direct", order=4, variant="D", matching="additive", tau_max=None, np_model="shift"), (0.116, 0.40), ((0.095, 0.135), (0.05, 1.5))),
            ("Direct D N4LL (p=1,tm=0.5) addC + shift", dict(space="direct", order=4, variant="D", matching="additive", tau_max=0.5, p_mod=1, consistent_sub=True, np_model="shift"), (0.116, 0.40), ((0.095, 0.135), (0.05, 1.5))),
            ("SCET N3LL' (fixed_mu, MSbar) + shift", dict(space="scet", scet_kw=dict(gap_scheme="msbar", deriv_mode="fixed_mu"), np_model="shift"), (0.116, 0.40), ((0.095, 0.135), (0.05, 1.5))),
            ("SCET N3LL' (fixed_mu, R-gap) + shift", dict(space="scet", scet_kw=dict(gap_scheme="rgap", deriv_mode="fixed_mu"), np_model="shift"), (0.114, 0.35), ((0.095, 0.135), (0.05, 1.5))),
            ("Lap N4LL + shape_func MSbar", dict(space="laplace", order=4, matching="additive", np_model="shape_func_msbar"), (0.116, 0.40), ((0.095, 0.135), (0.05, 1.5))),
            ("SCET N3LL' (R-gap) + shape_func R-gap", dict(space="scet", scet_kw=dict(gap_scheme="rgap", deriv_mode="fixed_mu"), np_model="shape_func_rgap"), (0.114, 0.35), ((0.095, 0.135), (0.08, 1.5))),
            ("Lap N4LL + anom_shift (Q-only)", dict(space="laplace", order=4, matching="additive", np_model="anom_shift", anom_tau_dep=False), (0.116, 0.55), ((0.095, 0.135), (0.05, 3.0))),
            ("Lap N4LL + anom_shift (Q+tau)", dict(space="laplace", order=4, matching="additive", np_model="anom_shift", anom_tau_dep=True), (0.116, 1.00), ((0.095, 0.135), (0.05, 5.0))),
        ]
        if wname in ("peak_0.02_0.15", "dijet_0.06_0.15"):
            models_w.append(("Lap N4LL + 2p Gaussian (dNP,sNP)", dict(space="laplace", order=4, matching="additive", np_model="gaussian"), (0.117, 0.007, 0.006), ((0.095, 0.135), (0.0, 0.03), (0.001, 0.03))))
        for lbl, kw, init_p, bnds in models_w:
            r0 = fit_2param(a91, mask, make_model(**kw), init=init_p, bounds=bnds, rho=0.0)
            r5 = fit_2param(a91, mask, make_model(**kw), init=tuple(r0["params"]), bounds=bnds, rho=0.5)
            p_str = ", ".join(f"{v:.4f}±{e:.4f}" for v, e in zip(r0["params"], r0["errors"]))
            bf = " [BND]" if r0["hit_bound"] else ""
            print(f"    {lbl:40s}: [{p_str}] χ²/dof={r0['chi2_dof']:.3f} (ρ=0.5: a_s={r5['params'][0]:.4f}, χ²/dof={r5['chi2_dof']:.3f}){bf}")
            aleph_fits[wname][lbl] = {"rho0": r0, "rho05": r5}

    # 8. Multi-energy joint ALEPH 2004 fit (91.2, 133, 189, 206 GeV, tau in [0.06, 0.30])
    # Testing constant 1/Q shift vs anomalous-scaling (alpha_s(Q)/alpha_s(mu_np))^{C_A S_1 / beta_0^(4)}!
    print("\n=== 7. Multi-energy ALEPH 2004 joint fit (91.2, 133, 189, 206 GeV) ===")
    multi_data = [(91.1876, a91), (133.0, a133), (189.0, a189), (206.0, a206)]
    def fit_multi(np_model="shift"):
        def chi2(p):
            al, om = p
            if not (0.095 < al < 0.135 and 0.05 < om < 3.0):
                return 1e12
            tot = 0.0
            for Qv, dat in multi_data:
                m = (dat["t_lo"] >= 0.0599) & (dat["t_hi"] <= 0.2501)
                ev = make_model(space="laplace", order=4, matching="additive", np_model=np_model, Q=Qv)
                pred = bin_avg(lambda t: ev(t, p), dat["t_lo"][m], dat["t_hi"][m])
                tot += float(np.sum(((pred - dat["val"][m]) / dat["err"][m]) ** 2))
            return tot
        n_pts = sum(int(((d["t_lo"] >= 0.0599) & (d["t_hi"] <= 0.2501)).sum()) for _, d in multi_data)
        res = optimize.minimize(chi2, (0.116, 0.45 if np_model == "shift" else 0.70), method="Nelder-Mead", options={"xatol": 1e-5, "fatol": 1e-5})
        p = res.x
        # Finite-diff covariance
        eps_a, eps_o = 3e-4, 5e-3
        c0 = res.fun
        H = np.zeros((2, 2))
        for i, ei in enumerate([eps_a, eps_o]):
            for j, ej in enumerate([eps_a, eps_o]):
                if i == j:
                    pp, pm = p.copy(), p.copy(); pp[i] += ei; pm[i] -= ei
                    H[i, i] = (chi2(pp) - 2 * c0 + chi2(pm)) / (ei**2)
                elif j > i:
                    p1, p2, p3, p4 = p.copy(), p.copy(), p.copy(), p.copy()
                    p1[i] += ei; p1[j] += ej; p2[i] += ei; p2[j] -= ej
                    p3[i] -= ei; p3[j] += ej; p4[i] -= ei; p4[j] -= ej
                    H[i, j] = H[j, i] = (chi2(p1) - chi2(p2) - chi2(p3) + chi2(p4)) / (4 * ei * ej)
        cov = np.linalg.inv(0.5 * H)
        err = np.sqrt(np.maximum(0.0, np.diag(cov)))
        corr = float(cov[0, 1] / (err[0] * err[1]))
        return dict(n_pts=n_pts, params=p.tolist(), errors=err.tolist(), corr=corr, chi2=float(c0), chi2_dof=float(c0 / (n_pts - 2)))

    multi_res = {"shift_1_over_Q": fit_multi("shift"), "anom_scaling_Q": fit_multi("anom_shift")}
    for k, v in multi_res.items():
        print(f"  {k:20s}: a_s={v['params'][0]:.5f}±{v['errors'][0]:.5f}, Ω1={v['params'][1]:.4f}±{v['errors'][1]:.4f}, ρ={v['corr']:+.3f}, χ²/dof={v['chi2_dof']:.3f} ({v['n_pts']} pts)")

    # 9. Numerical convergence tables (one refinement beyond default!)
    print("\n=== 8. Numerical convergence tables (at tau=0.06, 0.10, 0.15, alpha_s=0.118, N^4LL) ===")
    tc = np.array([0.06, 0.10, 0.15])
    ref_h = te.laplace_cumulant(tc, 0.118, order=4, c=1.5, angle_deg=140.0, t_max=200.0, n_panels=32, n_gl=48, as_diff=True)
    conv_hankel = []
    for cfg in [
        dict(c=1.0, angle_deg=135.0, t_max=40.0, n_panels=6, n_gl=16),
        dict(c=1.0, angle_deg=135.0, t_max=80.0, n_panels=10, n_gl=24),
        dict(c=1.0, angle_deg=135.0, t_max=120.0, n_panels=16, n_gl=32),  # default
        dict(c=1.5, angle_deg=125.0, t_max=160.0, n_panels=24, n_gl=40),
        dict(c=1.5, angle_deg=140.0, t_max=200.0, n_panels=32, n_gl=48),  # reference (+1 refinement)
    ]:
        v = te.laplace_cumulant(tc, 0.118, order=4, as_diff=True, **cfg)
        mr = float(np.max(np.abs(v - ref_h) / ref_h))
        conv_hankel.append(dict(cfg=cfg, max_rel_err=mr, vals=v.tolist()))
        print(f"  Hankel c={cfg['c']}, ang={cfg['angle_deg']}, tmax={cfg['t_max']:5.1f}, P={cfg['n_panels']:2d}, GL={cfg['n_gl']:2d}: max rel={mr:.2e}")

    conv_talbot = []
    for M in [16, 32, 48, 64, 96]:
        v = te.laplace_cumulant_talbot(tc, 0.118, order=4, as_diff=True, M_talbot=M)
        mr = float(np.max(np.abs(v - ref_h) / ref_h))
        conv_talbot.append(dict(M=M, max_rel_err=mr))
        print(f"  Talbot M={M:2d} vs Hankel ref: max rel={mr:.2e}")

    conv_fd = []
    for hr in [1e-2, 3e-3, 1e-3, 3e-4, 1e-4]:
        v = te.laplace_diff_via_cumulant(tc, 0.118, order=4, h_rel=hr)
        mr = float(np.max(np.abs(v - ref_h) / ref_h))
        conv_fd.append(dict(h_rel=hr, max_rel_err=mr))
        print(f"  d/dtau(cum) h_rel={hr:.0e} vs exact diff: max rel={mr:.2e}")

    conv_np = []
    spec_fn = lambda tp: matched_cum_and_diff(tp, 0.118, space="laplace", order=4, matching="additive")
    ref_np = te.convolve_np(tc, spec_fn, model="shape_func_msbar", params=(0.40,), n_grid=240)
    for ng in [20, 40, 80, 160, 240]:
        v = te.convolve_np(tc, spec_fn, model="shape_func_msbar", params=(0.40,), n_grid=ng)
        mr = float(np.max(np.abs(v - ref_np) / ref_np))
        conv_np.append(dict(n_grid=ng, max_rel_err=mr))
        print(f"  NP shape_func n_grid={ng:3d} vs 240: max rel={mr:.2e}")

    # Save full output
    out["ablation_unmatched"] = abl_unm
    out["ablation_matched"] = abl_mat
    out["borel_nll_comparison"] = borel_comp
    out["scale_bands_7pt"] = scale_bands
    out["scet_profile_breakdown"] = prof_breakdown
    out["synthetic_closure_dijet"] = closure_res
    out["aleph2004_fits"] = aleph_fits
    out["aleph2004_multi_energy"] = multi_res
    out["convergence"] = {"hankel": conv_hankel, "talbot": conv_talbot, "finite_diff": conv_fd, "np_grid": conv_np}
    out["elapsed_sec"] = time.time() - t0

    out_path = os.path.join(BASE_DIR, "outputs_target_a.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE in {out['elapsed_sec']:.1f}s. Saved {out_path}")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Module 2: Exact Censored-MLE Model Comparison, Fisher Information & DNS Cost Bounds
for PC-010778.

Analyzes:
  1. Exact right-censored exponential MLE sufficient statistics (r_j, S_j = r_j * tau_j)
     for Wu & Song (2026) Fig. 4(b) (Re = 630, 640, 655, 660, 670) and positive control
     Gomé et al. (2020) Fig. 16 decay data (Re = 730..900).
  2. Profile likelihoods, LRT, AICc, BIC, and parametric-bootstrap GoF across:
       L1: simple exponential   ln tau = a + b*(Re - Re_ref)               [2 params]
       L2: double-exponential   ln ln tau = a + b*(Re - Re_ref)            [2 params]
       L2s: shifted double-exp  tau = tau0 * exp(exp(a + b*(Re - Re_ref))) [3 params]
       L3: singular power law   tau = A * (Re_c - Re)^(-gamma)             [3 params]
       L4: log-quadratic        ln tau = a + b*(Re - Re_ref) + c*(...)^2   [3 params]
       L5: VFT super-Arrhenius  ln tau = a + B / (Re_c - Re)               [3 params]
     with sensitivity sweeps on inferred r_{630}, r_{640}, and Re=670 possible bias.
  3. Exact analytical Fisher information I(eta) = E[r] and exact variance of the
     censored log-likelihood ratio Delta_ell, verified numerically by Monte Carlo.
  4. Exact optimal truncation time T*(Re) maximizing decays per convective time unit
     when burn-in t0 > 0 (e^{u*} = 1 + u* + t0/tau).
  5. Exact future (Re, N, T) experimental designs (c-optimal & KL-optimal) and
     DNS convective-time-unit budgets required to distinguish L1 (simple exp) from
     L2 (Gomé double-exp) at alpha=0.05, power=0.80 (and 0.90), verified by
     parametric bootstrap (plus one finer B=12000 verification run).

Outputs:
  data/mle_results.json
  fig_mle_discriminability.png
"""
import json
import math
from pathlib import Path
import numpy as np
from scipy.optimize import minimize, brentq, minimize_scalar
from scipy.stats import chi2, norm, f as f_dist, t as t_dist
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
DATA = json.loads((HERE / "data" / "extracted_data_clean.json").read_text())
OUT_JSON = HERE / "data" / "mle_results.json"


# ---------------------------------------------------------------------------
# 1. Exact censored exponential sufficient statistics
# ---------------------------------------------------------------------------
def build_wu_song_dataset(r630=78, r640=50, r655=53, r660=24, r670=22,
                          tau670_mult=1.0, exclude_670=False):
    pts = DATA["wu_song_2026_fig4b"]["points"]
    r_map = {630: r630, 640: r640, 655: r655, 660: r660, 670: r670}
    Re_l, tau_l, r_l = [], [], []
    for p in pts:
        rn = p["Re_nom"]
        if exclude_670 and rn == 670:
            continue
        t_val = p["tau"] * (tau670_mult if rn == 670 else 1.0)
        Re_l.append(float(rn))
        tau_l.append(float(t_val))
        r_l.append(float(r_map[rn]))
    Re = np.array(Re_l)
    tau = np.array(tau_l)
    r = np.array(r_l)
    S = r * tau
    return Re, tau, r, S


def build_gome_decay_dataset():
    """Positive control: Gomé et al. (2020) Fig. 16 decay lifetimes (Re=730..900)."""
    pts = [p for p in DATA["gome_2020_fig16"]["points"] if p["kind"] == "decay"]
    # Exact r inferred from Type-II chi^2 95% CIs (matched to 4 decimal places)
    def infer_r(tau, lo, hi):
        rlo, rhi = lo / tau, hi / tau
        return min(range(3, 400),
                   key=lambda k: abs(2 * k / chi2.ppf(0.975, 2 * k) - rlo) +
                                 abs(2 * k / chi2.ppf(0.025, 2 * k) - rhi))
    Re = np.array([float(p["Re_nom"]) for p in pts])
    tau = np.array([float(p["tau"]) for p in pts])
    r = np.array([float(infer_r(p["tau"], p["ci95_lo"], p["ci95_hi"])) for p in pts])
    S = r * tau
    return Re, tau, r, S


def loglik_eta(eta, r, S):
    """Exact right-censored exponential log-likelihood (up to additive constant)."""
    eta = np.clip(eta, -10.0, 35.0)
    return float(np.sum(-r * eta - S * np.exp(-eta)))


def fit_models_suffstats(Re, r, S, Re_ref=655.0):
    """Fit L1, L2, L2s, L3, L4, L5 to exact censored-exponential sufficient stats (r, S)."""
    x = Re - Re_ref
    n_pts = len(Re)
    tau_hat = S / r
    ll_sat = loglik_eta(np.log(tau_hat), r, S)

    def fit_one(eta_fn, x0, bounds, n_starts=10):
        rng = np.random.default_rng(123)
        def nll(th):
            for v, (lo, hi) in zip(th, bounds):
                if v < lo or v > hi:
                    return 1e18
            eta = eta_fn(th)
            if not np.all(np.isfinite(eta)) or np.any(eta < -5) or np.any(eta > 30):
                return 1e18
            return -loglik_eta(eta, r, S)
        best = None
        starts = [np.array(x0, dtype=float)]
        for _ in range(n_starts - 1):
            s = [float(np.clip(v + rng.uniform(-0.3, 0.3) * min(hi - lo, abs(v) + 0.5),
                               lo + 1e-6, hi - 1e-6)) for v, (lo, hi) in zip(x0, bounds)]
            starts.append(np.array(s))
        for s0 in starts:
            res = minimize(nll, s0, method="Nelder-Mead",
                           options={"maxiter": 25000, "xatol": 1e-10, "fatol": 1e-11})
            if best is None or res.fun < best.fun:
                best = res
        ll = -float(best.fun)
        k = len(x0)
        dev = max(2.0 * (ll_sat - ll), 0.0)
        dof = n_pts - k
        pval = float(1.0 - chi2.cdf(dev, dof)) if dof > 0 else None
        aic = -2.0 * ll + 2.0 * k
        # Note: small-sample AICc over n_pts data points (and note effective N = sum r)
        aicc_pts = aic + 2.0 * k * (k + 1.0) / max(n_pts - k - 1.0, 1.0) if n_pts > k + 1 else None
        bic_pts = -2.0 * ll + k * math.log(n_pts)
        bic_r = -2.0 * ll + k * math.log(float(np.sum(r)))
        return {
            "params": [float(v) for v in best.x],
            "k": k, "ll": round(ll, 4), "ll_diff_from_sat": round(ll - ll_sat, 4),
            "deviance_G2": round(dev, 4), "dof": dof,
            "p_GoF": round(pval, 6) if pval is not None else None,
            "AIC": round(aic, 3), "AICc_npts": round(aicc_pts, 3) if aicc_pts is not None else None,
            "BIC_npts": round(bic_pts, 3), "BIC_sumr": round(bic_r, 3),
            "pred_tau": [round(float(math.exp(e)), 1) for e in eta_fn(best.x)],
        }

    # Initial OLS estimates on ln tau and ln ln tau
    y = np.log(tau_hat)
    b1, a1 = np.polyfit(x, y, 1)
    y2 = np.log(np.maximum(y, 0.1))
    b2, a2 = np.polyfit(x, y2, 1)
    c4, b4, a4 = np.polyfit(x, y, 2)

    out = {}
    out["L1_exp"] = fit_one(lambda th: th[0] + th[1] * x, [a1, b1], [(-5, 25), (0.001, 1.0)])
    out["L2_double_exp"] = fit_one(lambda th: np.exp(th[0] + th[1] * x), [a2, b2], [(-5, 5), (0.0005, 0.2)])
    out["L2s_shifted_dexp"] = fit_one(
        lambda th: th[0] + np.exp(th[1] + th[2] * x),
        [1.0, a2, b2], [(-2.0, 5.5), (-5, 5), (0.0005, 0.2)], n_starts=14
    )
    # Centered parameterization for L3 (power law) and L5 (VFT) using u = 1/(Re_c - Re_ref) >= 0:
    # avoids artificial box-bound artifacts and smoothly approaches L1 as u -> 0+ (Re_c -> inf).
    x_pos_max = max(float(np.max(x)), 1.0)
    u_max = 0.99 / x_pos_max

    def eta_l3_centered(th):
        a, b, u = th
        if u < 1e-10:
            return a + b * x
        return a - (b / u) * np.log(np.maximum(1.0 - u * x, 1e-12))

    def fit_centered_singular(eta_fn):
        best_res = None
        a_init, b_init = out["L1_exp"]["params"]
        for u0 in [0.0, 1e-4, 1e-3, 3e-3, 1e-2, 2.5e-2, 0.5 * u_max]:
            s0 = np.array([a_init, b_init, min(u0, 0.9 * u_max)], dtype=float)
            def nll(th):
                a, b, u = th
                if a < -5 or a > 25 or b <= 1e-4 or b > 1.0 or u < 0.0 or u >= u_max:
                    return 1e18
                eta = eta_fn(th)
                if not np.all(np.isfinite(eta)) or np.any(eta < -5) or np.any(eta > 30):
                    return 1e18
                return -loglik_eta(eta, r, S)
            res = minimize(nll, s0, method="Nelder-Mead",
                           options={"maxiter": 30000, "xatol": 1e-11, "fatol": 1e-12})
            if best_res is None or res.fun < best_res.fun:
                best_res = res
        ll = -float(best_res.fun)
        k = 3
        dev = max(2.0 * (ll_sat - ll), 0.0)
        dof = n_pts - k
        pval = float(1.0 - chi2.cdf(dev, dof)) if dof > 0 else None
        aic = -2.0 * ll + 2.0 * k
        aicc_pts = aic + 2.0 * k * (k + 1.0) / max(n_pts - k - 1.0, 1.0) if n_pts > k + 1 else None
        bic_pts = -2.0 * ll + k * math.log(n_pts)
        bic_r = -2.0 * ll + k * math.log(float(np.sum(r)))
        return {
            "params": [float(v) for v in best_res.x],
            "k": k, "ll": round(ll, 4), "ll_diff_from_sat": round(ll - ll_sat, 4),
            "deviance_G2": round(dev, 4), "dof": dof,
            "p_GoF": round(pval, 6) if pval is not None else None,
            "AIC": round(aic, 3), "AICc_npts": round(aicc_pts, 3) if aicc_pts is not None else None,
            "BIC_npts": round(bic_pts, 3), "BIC_sumr": round(bic_r, 3),
            "pred_tau": [round(float(math.exp(e)), 1) for e in eta_fn(best_res.x)],
        }

    out["L3_power_law"] = fit_centered_singular(eta_l3_centered)
    u3 = out["L3_power_law"]["params"][2]
    out["L3_power_law"]["Re_c"] = "inf" if u3 < 1e-7 else round(float(Re_ref + 1.0 / u3), 1)
    out["L3_power_law"]["gamma"] = "inf" if u3 < 1e-7 else round(float(out["L3_power_law"]["params"][1] / u3), 3)

    out["L4_log_quad"] = fit_one(
        lambda th: th[0] + th[1] * x + th[2] * (x ** 2),
        [a4, b4, c4], [(-5, 25), (0.001, 1.0), (-0.05, 0.05)]
    )

    out["L5_VFT"] = fit_centered_singular(lambda th: th[0] + th[1] * x / np.maximum(1.0 - th[2] * x, 1e-12))
    u5 = out["L5_VFT"]["params"][2]
    out["L5_VFT"]["Re_c"] = "inf" if u5 < 1e-7 else round(float(Re_ref + 1.0 / u5), 1)
    out["L5_VFT"]["B"] = "inf" if u5 < 1e-7 else round(float(out["L5_VFT"]["params"][1] / (u5 ** 2)), 1)

    # Profile likelihood for L4 curvature c using Fisher-information-scaled range
    x_mat = np.column_stack([np.ones_like(x), x, x ** 2])
    I_l4 = x_mat.T @ (x_mat * r[:, None])
    se_c = float(math.sqrt(max(np.linalg.inv(I_l4)[2, 2], 1e-18)))
    c_hat = out["L4_log_quad"]["params"][2]
    c_grid = np.linspace(c_hat - 6.0 * se_c, c_hat + 8.0 * se_c, 141)
    ll_c = []
    for cv in c_grid:
        def nll_ab(ab):
            return -loglik_eta(ab[0] + ab[1] * x + cv * (x ** 2), r, S)
        rr = minimize(nll_ab, [a1, b1], method="Nelder-Mead", options={"xatol": 1e-10, "fatol": 1e-11})
        ll_c.append(-float(rr.fun))
    ll_c = np.array(ll_c)
    ll_c_max = max(float(np.max(ll_c)), float(out["L4_log_quad"]["ll"]))
    def _d2ll_c(cv):
        rr = minimize(lambda ab: -loglik_eta(ab[0] + ab[1] * x + cv * (x ** 2), r, S),
                      [a1, b1], method="Nelder-Mead", options={"xatol": 1e-11, "fatol": 1e-12})
        return 2.0 * (ll_c_max + float(rr.fun)) - 3.841458820694124
    ok_idx = np.where(2.0 * (ll_c_max - ll_c) <= 3.841458820694124)[0]
    if len(ok_idx):
        i0, i1 = int(ok_idx[0]), int(ok_idx[-1])
        c_lo = float(brentq(_d2ll_c, c_grid[i0 - 1], c_grid[i0], xtol=1e-9)) if i0 > 0 else float(c_grid[i0])
        c_hi = float(brentq(_d2ll_c, c_grid[i1], c_grid[i1 + 1], xtol=1e-9)) if i1 < len(c_grid) - 1 else float(c_grid[i1])
        c_ci95 = [round(c_lo, 6), round(c_hi, 6)]
    else:
        c_ci95 = [None, None]
    out["L4_curvature_profile"] = {
        "c_hat": round(c_hat, 6),
        "se_c_fisher": round(se_c, 6),
        "c_ci95_profile": c_ci95,
        "c_expected_under_L2_at_ref": round(0.5 * (out["L2_double_exp"]["params"][1] ** 2) *
                                           math.exp(out["L2_double_exp"]["params"][0]), 6),
        "LRT_L4_vs_L1": round(max(2.0 * (out["L4_log_quad"]["ll"] - out["L1_exp"]["ll"]), 0.0), 4),
        "p_L4_vs_L1": round(float(1.0 - chi2.cdf(max(2.0 * (out["L4_log_quad"]["ll"] - out["L1_exp"]["ll"]), 0.0), 1)), 5),
        "c_grid": [round(float(v), 6) for v in c_grid[::4]],
        "d2ll": [round(float(2.0 * (ll_c_max - v)), 4) for v in ll_c[::4]],
    }

    # Profile likelihood for L3 Re_c (does Re_c -> inf [simple exp] stay inside 95% CI?)
    Rec_grid = np.concatenate([np.linspace(np.max(Re) + 2, np.max(Re) + 60, 30),
                               np.linspace(np.max(Re) + 70, np.max(Re) + 1000, 30)])
    ll_rec = []
    for rc in Rec_grid:
        z = -np.log((rc - Re) / (rc - Re_ref))
        def nll_ag(ag):
            return -loglik_eta(ag[0] + ag[1] * z, r, S)
        rr = minimize(nll_ag, [out["L1_exp"]["params"][0], out["L1_exp"]["params"][1] * (rc - Re_ref)],
                      method="Nelder-Mead", options={"xatol": 1e-11, "fatol": 1e-12})
        ll_rec.append(-float(rr.fun))
    ll_rec = np.array(ll_rec)
    ll_rec_max = max(float(np.max(ll_rec)), out["L1_exp"]["ll"], out["L3_power_law"]["ll"])
    def _d2ll_rec(rc):
        z = -np.log((rc - Re) / (rc - Re_ref))
        rr = minimize(lambda ag: -loglik_eta(ag[0] + ag[1] * z, r, S),
                      [out["L1_exp"]["params"][0], out["L1_exp"]["params"][1] * (rc - Re_ref)],
                      method="Nelder-Mead", options={"xatol": 1e-11, "fatol": 1e-12})
        return 2.0 * (ll_rec_max + float(rr.fun)) - 3.841458820694124
    ok_rc_idx = np.where(2.0 * (ll_rec_max - ll_rec) <= 3.841458820694124)[0]
    if len(ok_rc_idx):
        j0, j1 = int(ok_rc_idx[0]), int(ok_rc_idx[-1])
        rc_lo = float(brentq(_d2ll_rec, Rec_grid[j0 - 1], Rec_grid[j0], xtol=1e-4)) if j0 > 0 else float(Rec_grid[j0])
        if Rec_grid[j1] >= np.max(Re) + 950:
            rc_hi = "inf"
        elif j1 < len(Rec_grid) - 1:
            rc_hi = round(float(brentq(_d2ll_rec, Rec_grid[j1], Rec_grid[j1 + 1], xtol=1e-4)), 1)
        else:
            rc_hi = round(float(Rec_grid[j1]), 1)
        rc_lo_out = round(rc_lo, 1)
    else:
        rc_lo_out, rc_hi = None, None
    out["L3_Rec_profile"] = {
        "Rec_ci95_lo": rc_lo_out,
        "Rec_ci95_hi": rc_hi,
        "d2ll_at_L1_limit": round(float(2.0 * (ll_rec_max - out["L1_exp"]["ll"])), 4),
    }

    # Direct ΔAIC relative to best 2-param model & best overall
    min_aic = min(out[k]["AIC"] for k in ("L1_exp", "L2_double_exp", "L2s_shifted_dexp", "L3_power_law", "L4_log_quad", "L5_VFT"))
    for k in ("L1_exp", "L2_double_exp", "L2s_shifted_dexp", "L3_power_law", "L4_log_quad", "L5_VFT"):
        out[k]["dAIC"] = round(out[k]["AIC"] - min_aic, 3)

    return out


# ---------------------------------------------------------------------------
# 2. Exact Fisher information & optimal truncation time verification
# ---------------------------------------------------------------------------
def exact_moments_censored_exp(tau, dT):
    """Exact E[I], E[X], E[I^2], E[IX], E[X^2] for X=min(E, dT), I=1_{E<=dT}, E~Exp(tau)."""
    u = dT / tau
    e = math.exp(-u)
    p = 1.0 - e
    EI = p
    EX = tau * p
    EI2 = p
    # E[I * X] = int_0^dT x * (1/tau) e^{-x/tau} dx = tau * (1 - (1 + u) e^{-u})
    EIX = tau * (1.0 - (1.0 + u) * e)
    # E[X^2] = int_0^dT 2 x e^{-x/tau} dx = 2 tau^2 * (1 - (1 + u) e^{-u})
    EX2 = 2.0 * (tau ** 2) * (1.0 - (1.0 + u) * e)
    return EI, EX, EI2, EIX, EX2


def exact_llr_mean_var(tau_true, tau_alt, Ns, dT):
    """Exact mean and variance of Delta_ell = ell(tau_true) - ell(tau_alt) under tau_true."""
    delta = math.log(tau_alt / tau_true)
    c = (tau_true / tau_alt) - 1.0  # = exp(-delta) - 1
    EI, EX, EI2, EIX, EX2 = exact_moments_censored_exp(tau_true, dT)
    # Per run: Z = delta * I + c * (X / tau_true)
    m1 = delta * EI + c * (EX / tau_true)
    m2 = (delta ** 2) * EI2 + 2.0 * delta * c * (EIX / tau_true) + (c ** 2) * (EX2 / (tau_true ** 2))
    var1 = max(m2 - m1 ** 2, 0.0)
    return float(Ns * m1), float(Ns * var1)


def verify_fisher_and_llr_mc():
    """Verify exact analytical I(eta)=E[r], E[Delta_ell], Var(Delta_ell) via MC."""
    rng = np.random.default_rng(2026)
    tau_t, tau_a = 50000.0, 75000.0
    Ns, dT = 99, 13000.0
    M = 100000
    # Draw E ~ Exp(tau_t) vectorized in chunks
    u = rng.exponential(tau_t, size=(M, Ns))
    I = (u <= dT).astype(float)
    X = np.minimum(u, dT)
    r_mc = I.sum(axis=1)
    S_mc = X.sum(axis=1)
    eta_t = math.log(tau_t)
    eta_a = math.log(tau_a)
    score = -r_mc + S_mc / tau_t
    I_exact = Ns * (1.0 - math.exp(-dT / tau_t))
    I_mc = float(np.var(score))

    delta_ll = (-r_mc * eta_t - S_mc / tau_t) - (-r_mc * eta_a - S_mc / tau_a)
    m_ex, v_ex = exact_llr_mean_var(tau_t, tau_a, Ns, dT)
    return {
        "params": {"tau_true": tau_t, "tau_alt": tau_a, "Ns": Ns, "dT": dT, "M_trials": M},
        "Fisher_I_exact": round(I_exact, 4),
        "Fisher_I_mc_score_var": round(I_mc, 4),
        "Fisher_rel_err": round(abs(I_mc - I_exact) / I_exact, 5),
        "E_Delta_ell_exact": round(m_ex, 5),
        "E_Delta_ell_mc": round(float(np.mean(delta_ll)), 5),
        "Var_Delta_ell_exact": round(v_ex, 5),
        "Var_Delta_ell_mc": round(float(np.var(delta_ll)), 5),
        "Var_rel_err": round(abs(float(np.var(delta_ll)) - v_ex) / v_ex, 5),
    }


def optimal_truncation_time(tau, t0=2000.0):
    """Exact optimal T* = t0 + tau*u* maximizing E[r] / (N_s * T).

    Solves e^{u} = 1 + u + t0/tau.
    """
    u0 = t0 / tau
    if u0 <= 0.0:
        return t0, 0.0, tau
    u_star = brentq(lambda u: math.exp(u) - 1.0 - u - u0, 1e-9, 50.0)
    dT_star = tau * u_star
    T_star = t0 + dT_star
    p_star = 1.0 - math.exp(-u_star)
    cost_per_decay = T_star / p_star
    return float(T_star), float(p_star), float(cost_per_decay)


# ---------------------------------------------------------------------------
# 3. KL projection, optimal (Re, N, T) designs & bootstrap power
# ---------------------------------------------------------------------------
def kl_projection_L1_given_L2(Re_design, r_exp, a2, b2, Re_ref=655.0):
    """Exact KL divergence D_KL(L2 || L1*) and best-fit L1 params (a1*, b1*) under expected counts.

    Uses exact 2x2 damped Newton steps for fast, machine-precision convergence.
    """
    x = Re_design - Re_ref
    eta2 = np.exp(a2 + b2 * x)
    w0 = np.maximum(r_exp, 0.0)
    sw = float(np.sum(w0))
    sx = float(np.sum(w0 * x))
    sxx = float(np.sum(w0 * x * x))
    sy = float(np.sum(w0 * eta2))
    sxy = float(np.sum(w0 * x * eta2))
    det = sw * sxx - sx * sx
    if det > 1e-24:
        a = (sxx * sy - sx * sxy) / det
        b = (sw * sxy - sx * sy) / det
    else:
        a, b = float(np.mean(eta2)), 0.0
    for _ in range(18):
        d = np.clip(a + b * x - eta2, -20.0, 20.0)
        ed = np.exp(-d)
        g0 = float(np.sum(r_exp * (1.0 - ed)))
        g1 = float(np.sum(r_exp * (1.0 - ed) * x))
        if abs(g0) < 1e-12 and abs(g1) < 1e-12:
            break
        h = r_exp * ed
        h00 = float(np.sum(h)) + 1e-18
        h01 = float(np.sum(h * x))
        h11 = float(np.sum(h * x * x)) + 1e-18
        hd = h00 * h11 - h01 * h01
        da = (h11 * g0 - h01 * g1) / hd
        db = (-h01 * g0 + h00 * g1) / hd
        f_cur = float(np.sum(r_exp * (d + ed - 1.0)))
        step = 1.0
        while step > 1e-6:
            d_n = np.clip((a - step * da) + (b - step * db) * x - eta2, -20.0, 20.0)
            f_n = float(np.sum(r_exp * (d_n + np.exp(-d_n) - 1.0)))
            if f_n <= f_cur + 1e-15:
                a -= step * da
                b -= step * db
                break
            step *= 0.5
        if abs(step * da) < 1e-12 and abs(step * db) < 1e-13:
            break
    eta1 = a + b * x
    d = np.clip(eta1 - eta2, -20.0, 20.0)
    val = float(np.sum(r_exp * (d + np.exp(-d) - 1.0)))
    return val, np.array([a, b]), eta1, eta2


def optimal_budget_allocation(Re_grid, a2, b2, t0=2000.0, Re_ref=655.0,
                              cost_mode="conv_time", fixed_existing=None):
    """Find exact KKT-verified KL-optimal allocation of total DNS cost C_tot among Re_grid
    maximizing 2*D_KL(L2 || L1*) per unit cost (using exact optimal T*(Re) at each Re).

    Solves the concave-in-w saddle problem max_{w in simplex} min_{a1,b1} D_KL(w)
    directly via pairwise Frank-Wolfe (Danskin's theorem), guaranteeing monotonicity in Re_max.
    """
    tau_g = np.exp(np.exp(a2 + b2 * (Re_grid - Re_ref)))
    cost_per_r = np.zeros_like(Re_grid)
    T_opt = np.zeros_like(Re_grid)
    p_opt = np.zeros_like(Re_grid)
    for i, tv in enumerate(tau_g):
        Ts, ps, cr = optimal_truncation_time(tv, t0=t0)
        T_opt[i], p_opt[i], cost_per_r[i] = Ts, ps, cr
        if cost_mode == "grid_scaled":
            scale = max(1.0, (110.0 + 1.2 * (Re_grid[i] - 660.0)) / 110.0) ** 2
            cost_per_r[i] *= scale

    x = Re_grid - Re_ref
    eta2 = np.exp(a2 + b2 * x)
    X = np.column_stack([np.ones_like(x), x, x ** 2])
    n = len(Re_grid)

    def kl_at_C(C_tot, w_vec):
        r_add = C_tot * w_vec / cost_per_r
        if fixed_existing is not None:
            Re_all = np.concatenate([fixed_existing[0], Re_grid])
            r_all = np.concatenate([fixed_existing[1], r_add])
        else:
            Re_all, r_all = Re_grid, r_add
        kl_val, ab1, _, _ = kl_projection_L1_given_L2(Re_all, r_all, a2, b2, Re_ref)
        return 2.0 * kl_val, ab1

    def opt_w_kl(C_add, w_init=None, tol=1e-6):
        ww = (np.ones(n) / n) if w_init is None else w_init.copy()
        for _ in range(1000):
            lam_val, ab1 = kl_at_C(C_add, ww)
            d = np.clip(ab1[0] + ab1[1] * x - eta2, -20.0, 20.0)
            grad = 2.0 * C_add * (d + np.exp(-d) - 1.0) / cost_per_r
            j_in = int(np.argmax(grad))
            active = np.flatnonzero(ww > 1e-10)
            j_out = int(active[np.argmin(grad[active])])
            gap = float(grad[j_in] - np.dot(ww, grad))
            if gap <= tol * max(lam_val, 1e-15) or j_in == j_out:
                break
            max_step = float(ww[j_out])
            def neg_obj(al):
                wt = ww.copy(); wt[j_out] -= al; wt[j_in] += al
                return -kl_at_C(C_add, wt)[0]
            rs = minimize_scalar(neg_obj, bounds=(0.0, max_step), method="bounded", options={"xatol": 1e-8})
            ww[j_out] -= rs.x
            ww[j_in] += rs.x
            ww = np.where(ww < 1e-9, 0.0, ww)
            ww /= np.sum(ww)
        lam_opt, ab1 = kl_at_C(C_add, ww)
        d = np.clip(ab1[0] + ab1[1] * x - eta2, -20.0, 20.0)
        grad = 2.0 * C_add * (d + np.exp(-d) - 1.0) / cost_per_r
        kkt_gap = float(np.max(grad) - np.dot(ww, grad)) / max(lam_opt, 1e-18)
        ww = np.where(ww < 1e-4, 0.0, ww)
        ww /= np.sum(ww)
        lam_clean, _ = kl_at_C(C_add, ww)
        return lam_clean, ww, kkt_gap

    lam_80_2s = (norm.ppf(0.975) + norm.ppf(0.80)) ** 2   # 7.8489
    lam_90_2s = (norm.ppf(0.975) + norm.ppf(0.90)) ** 2   # 10.5074
    lam_80_1s = (norm.ppf(0.95) + norm.ppf(0.80)) ** 2    # 6.1826
    lam_vuong_80 = 4.0 * lam_80_2s                        # 31.3955

    # Exact Fisher Wald cost for quadratic curvature c (evaluated at KL-optimal weights)
    c_true = 0.5 * (b2 ** 2) * math.exp(a2)
    def wald_z2_at_C(C_tot, w_vec):
        if C_tot <= 0.0 and fixed_existing is None:
            return 0.0
        r_add = C_tot * w_vec / cost_per_r
        M = X.T @ (X * r_add[:, None])
        if fixed_existing is not None:
            x_ex = fixed_existing[0] - Re_ref
            X_ex = np.column_stack([np.ones_like(x_ex), x_ex, x_ex ** 2])
            M = M + X_ex.T @ (X_ex * fixed_existing[1][:, None])
        if np.linalg.cond(M) > 1e14:
            return 0.0
        var_c = float(np.linalg.inv(M)[2, 2])
        return (c_true ** 2) / var_c

    if fixed_existing is None:
        # Standalone 2*D_KL is strictly homogeneous of degree 1 in C: solve ONCE!
        lam_per_unit, w, kkt_gap = opt_w_kl(1.0)
        C_80_2s = lam_80_2s / lam_per_unit
        C_90_2s = lam_90_2s / lam_per_unit
        C_80_1s = lam_80_1s / lam_per_unit
        C_vuong_80 = lam_vuong_80 / lam_per_unit
        w_vuong = w
        w_z2_per_unit = wald_z2_at_C(1.0, w)
        C_wald_80 = lam_80_2s / w_z2_per_unit if w_z2_per_unit > 0 else float("inf")
    else:
        def solve_aug_kl(target):
            if kl_at_C(0.0, np.ones(n) / n)[0] >= target:
                return 0.0, np.ones(n) / n, 0.0
            C_cur = 1e6
            w_cur = None
            gap_cur = 0.0
            for _ in range(6):
                _, w_cur, gap_cur = opt_w_kl(C_cur, w_init=w_cur, tol=1e-6)
                hi = max(C_cur * 4.0, 1e6)
                while kl_at_C(hi, w_cur)[0] < target and hi < 1e14:
                    hi *= 3.0
                if hi >= 1e14:
                    return float("inf"), w_cur, gap_cur
                C_new = float(brentq(lambda C: kl_at_C(C, w_cur)[0] - target, 0.0, hi))
                if abs(C_new - C_cur) / max(C_new, 1.0) < 1e-4:
                    C_cur = C_new
                    break
                C_cur = C_new
            _, w_cur, gap_cur = opt_w_kl(C_cur, w_init=w_cur, tol=1e-6)
            hi = max(C_cur * 3.0, 1e6)
            while kl_at_C(hi, w_cur)[0] < target and hi < 1e14:
                hi *= 3.0
            C_cur = float(brentq(lambda C: kl_at_C(C, w_cur)[0] - target, 0.0, hi))
            return C_cur, w_cur, gap_cur

        C_80_2s, w, kkt_gap = solve_aug_kl(lam_80_2s)
        C_90_2s, _, _ = solve_aug_kl(lam_90_2s)
        C_80_1s, _, _ = solve_aug_kl(lam_80_1s)
        C_vuong_80, w_vuong, _ = solve_aug_kl(lam_vuong_80)
        hi_w = max(C_80_2s * 4.0, 1e6)
        while wald_z2_at_C(hi_w, w) < lam_80_2s and hi_w < 1e14:
            hi_w *= 3.0
        C_wald_80 = 0.0 if wald_z2_at_C(0.0, w) >= lam_80_2s else (
            float("inf") if hi_w >= 1e14 else float(brentq(lambda C: wald_z2_at_C(C, w) - lam_80_2s, 0.0, hi_w))
        )

    def fmt_alloc(C_val, w_vec):
        out_a = []
        for i in range(len(Re_grid)):
            if w_vec[i] > 0:
                r_i = C_val * w_vec[i] / cost_per_r[i]
                Ns_i = r_i / p_opt[i]
                out_a.append({
                    "Re": float(Re_grid[i]),
                    "tau_L2": round(float(tau_g[i]), 0),
                    "weight": round(float(w_vec[i]), 4),
                    "T_opt": round(float(T_opt[i]), 0),
                    "p_decay": round(float(p_opt[i]), 4),
                    "E_r_at_80pct": round(float(r_i), 1),
                    "N_s_at_80pct": round(float(Ns_i), 1),
                })
        return out_a

    alloc = fmt_alloc(C_80_2s, w)
    alloc_vuong = fmt_alloc(C_vuong_80, w_vuong)
    return {
        "Re_max": float(np.max(Re_grid)),
        "cost_mode": cost_mode,
        "kkt_rel_gap": round(float(kkt_gap), 8),
        "C_tot_conv_time_80pct_2s": round(C_80_2s, 0),
        "C_tot_conv_time_90pct_2s": round(C_90_2s, 0),
        "C_tot_conv_time_80pct_1s": round(C_80_1s, 0),
        "C_tot_vuong_80pct_2s": round(C_vuong_80, 0),
        "C_tot_wald_quad_80pct": round(C_wald_80, 0),
        "allocation_80pct_2s": alloc,
        "allocation_vuong_80pct_2s": alloc_vuong,
    }


def bootstrap_power_verify(Re_pts, Ns_pts, T_pts, a2, b2, t0=2000.0,
                           Re_ref=655.0, B=4000, seed=99):
    """Parametric bootstrap verifying actual power of L2 vs L1 LRT under right censoring."""
    rng = np.random.default_rng(seed)
    tau2 = np.exp(np.exp(a2 + b2 * (Re_pts - Re_ref)))
    dT = T_pts - t0
    p_true = 1.0 - np.exp(-dT / tau2)
    r_exp = Ns_pts * p_true
    _, ab1_star, eta1_star, eta2_true = kl_projection_L1_given_L2(Re_pts, r_exp, a2, b2, Re_ref)
    tau1 = np.exp(eta1_star)
    x = Re_pts - Re_ref

    def run_gen(tau_gen, B_n):
        r_mat = np.zeros((B_n, len(Re_pts)))
        S_mat = np.zeros((B_n, len(Re_pts)))
        for j in range(len(Re_pts)):
            nj = int(Ns_pts[j])
            for s in range(0, B_n, 2000):
                e = min(s + 2000, B_n)
                u = rng.exponential(tau_gen[j], size=(e - s, nj))
                r_mat[s:e, j] = np.sum(u <= dT[j], axis=1)
                S_mat[s:e, j] = np.sum(np.minimum(u, dT[j]), axis=1)
        # Fit L1: eta = a + b x
        a1 = np.full(B_n, ab1_star[0])
        b1 = np.full(B_n, ab1_star[1])
        for _ in range(10):
            eta = np.clip(a1[:, None] + b1[:, None] * x[None, :], -5.0, 25.0)
            w = S_mat * np.exp(-eta)
            g0 = np.sum(w - r_mat, axis=1)
            g1 = np.sum((w - r_mat) * x[None, :], axis=1)
            h00 = np.sum(w, axis=1) + 1e-12
            h01 = np.sum(w * x[None, :], axis=1)
            h11 = np.sum(w * (x[None, :] ** 2), axis=1) + 1e-12
            det = h00 * h11 - h01 * h01
            a1 += np.clip((h11 * g0 - h01 * g1) / det, -1.5, 1.5)
            b1 += np.clip((-h01 * g0 + h00 * g1) / det, -0.05, 0.05)
        eta1_f = np.clip(a1[:, None] + b1[:, None] * x[None, :], -5.0, 25.0)
        ll1 = np.sum(-r_mat * eta1_f - S_mat * np.exp(-eta1_f), axis=1)

        # Fit L2: eta = exp(a + b x) via Fisher scoring (H = sum r_hat (d eta/dz)^2 [1,x]^T [1,x])
        a2v = np.full(B_n, a2)
        b2v = np.full(B_n, b2)
        for _ in range(14):
            z = np.clip(a2v[:, None] + b2v[:, None] * x[None, :], -4.0, 4.0)
            eta = np.exp(z)
            w = S_mat * np.exp(-eta)
            res = w - r_mat
            g0 = np.sum(res * eta, axis=1)
            g1 = np.sum(res * eta * x[None, :], axis=1)
            fw = w * (eta ** 2) + 1e-12
            h00 = np.sum(fw, axis=1)
            h01 = np.sum(fw * x[None, :], axis=1)
            h11 = np.sum(fw * (x[None, :] ** 2), axis=1)
            det = np.maximum(h00 * h11 - h01 * h01, 1e-18)
            a2v += np.clip((h11 * g0 - h01 * g1) / det, -0.3, 0.3)
            b2v += np.clip((-h01 * g0 + h00 * g1) / det, -0.01, 0.01)
        z_f = np.clip(a2v[:, None] + b2v[:, None] * x[None, :], -4.0, 4.0)
        eta2_f = np.exp(z_f)
        ll2 = np.sum(-r_mat * eta2_f - S_mat * np.exp(-eta2_f), axis=1)
        # Also fit L4 (log-quad) for nested LRT vs L1
        return ll2 - ll1

    # Calibrate one-sided LRT (alpha=0.05) AND exact LLR against L1 vs L2 fixed-anchor (Vuong)
    dl_h0 = run_gen(tau1, B)
    dl_h1 = run_gen(tau2, B)
    c_95_1s = float(np.quantile(dl_h0, 0.95))
    # Also compute symmetric two-sided Vuong-style rejection probability under true L2:
    # Reject L1 if dl > c_95_1s (direction L2) or L2 if dl < c_05_under_L2; note standard two-sided
    # Vuong uses symmetric |Z| > 1.96 where Z = dl / sd(dl) ~ N(sqrt(lambda_NC), 1)
    sd_h1 = float(np.std(dl_h1))
    pow_1s = float(np.mean(dl_h1 > c_95_1s))
    pow_2s_vuong_mc = float(np.mean(np.abs(dl_h1 / max(sd_h1, 1e-9)) > 1.959964))
    pref_aic = float(np.mean(dl_h1 > 0.0))
    # Analytical KL-noncentrality power predictions:
    #  - One-sided LRT (H0=L1 vs H1=L2, E_H1[dl]-E_H0[dl] = 2*D_KL, sd = sqrt(2*D_KL)):
    #      z_1s = sqrt(2*D_KL) = sqrt(lambda_NC)
    #  - Nested 2-sided Wald (L1 vs L4 curvature c, c_true/SE(c) = sqrt(2*D_KL)):
    #      lambda_NC = 7.85 gives 80% power at alpha=0.05 (2-sided)
    #  - Equal-KL 2-sided Vuong test (|dl|/sd(dl) > 1.96, E_H1[dl]/sd = sqrt(D_KL/2) = sqrt(lambda_NC)/2):
    #      requires lambda_NC = 4 * 7.85 = 31.40 for 80% power!
    m_kl, _, _, _ = kl_projection_L1_given_L2(Re_pts, r_exp, a2, b2, Re_ref)
    z_nc_1s = math.sqrt(max(2.0 * m_kl, 0.0))
    z_nc_vuong = math.sqrt(max(0.5 * m_kl, 0.0))
    pow_1s_anal = float(1.0 - norm.cdf(norm.ppf(0.95) - z_nc_1s))
    pow_2s_anal = float(1.0 - norm.cdf(norm.ppf(0.975) - z_nc_vuong) + norm.cdf(-norm.ppf(0.975) - z_nc_vuong))
    return {
        "B": B,
        "E_r_expected": [round(float(v), 1) for v in r_exp],
        "sum_E_r": round(float(np.sum(r_exp)), 1),
        "conv_time_total": round(float(np.sum(Ns_pts * T_pts)), 0),
        "lambda_NC_exact_KL": round(2.0 * m_kl, 3),
        "c_95_1s_under_L1": round(c_95_1s, 3),
        "power_1s_bootstrap": round(pow_1s, 4),
        "power_1s_analytic": round(pow_1s_anal, 4),
        "power_2s_vuong_mc": round(pow_2s_vuong_mc, 4),
        "power_2s_vuong_analytic": round(pow_2s_anal, 4),
        "power_2s_wald_L4_analytic": round(float(1.0 - norm.cdf(norm.ppf(0.975) - z_nc_1s) + norm.cdf(-norm.ppf(0.975) - z_nc_1s)), 4),
        "prob_AIC_prefers_L2": round(pref_aic, 4),
        "mean_dl_under_H1": round(float(np.mean(dl_h1)), 3),
        "sd_dl_under_H1": round(sd_h1, 3),
        "mean_dl_under_H0": round(float(np.mean(dl_h0)), 3),
    }


def overdispersion_and_subset_diagnostics(ws_fit, Re_ws, tau_ws, r_ws, S_ws):
    """Diagnostic audit of the 5-pt pooled dataset and subsets:
    (1) 5-pt simple-exponential GoF rejection (asymptotic, exact Gamma/Type-II MC,
        exact Type-I right-censored MC, Davies-corrected MC) and overdispersion-adjusted
        quasi-F / WLS F-tests for smooth curvature (L4 vs L1);
    (2) Wu & Song (2026)-only 3-pt subset (Re = 655, 660, 670), leave-one-out audit,
        and Re=670 estimator sensitivity;
    (3) 3-parameter diagnostic comparison on all 5 points showing exact algebraic
        equivalence between a single-point Re=670 (L=110h) offset and a continuous
        downward slope break at Re=660 (plus Re=655 break, knot profile, consecutive
        pairwise log-slopes, and smooth saturating benchmark).
    """
    x = Re_ws - 655.0
    y = np.log(tau_ws)
    ll_sat = loglik_eta(y, r_ws, S_ws)

    # (1) Overdispersion-adjusted F-tests on 5 points (L4 vs L1)
    g2_l1 = ws_fit["L1_exp"]["deviance_G2"]
    g2_l4 = ws_fit["L4_log_quad"]["deviance_G2"]
    lrt_4v1 = ws_fit["L4_curvature_profile"]["LRT_L4_vs_L1"]
    phi_dev = g2_l4 / 2.0
    F_dev = (lrt_4v1 / 1.0) / phi_dev
    p_F_dev = float(1.0 - f_dist.cdf(F_dev, 1, 2))

    th4 = ws_fit["L4_log_quad"]["params"]
    mu4 = np.exp(th4[0] + th4[1] * x + th4[2] * (x ** 2))
    X2_pear = float(np.sum(r_ws * ((tau_ws / mu4 - 1.0) ** 2)))
    phi_pear = X2_pear / 2.0
    F_pear = (lrt_4v1 / 1.0) / phi_pear
    p_F_pear = float(1.0 - f_dist.cdf(F_pear, 1, 2))

    # WLS F-tests with weights r_j and with CI-derived inverse-variance weights
    pts4b = DATA["wu_song_2026_fig4b"]["points"]
    sig_ci = np.array([(math.log(p["ci95_hi"]) - math.log(p["ci95_lo"])) / (2.0 * 1.959964) for p in pts4b])
    X1 = np.column_stack([np.ones_like(x), x])
    X4 = np.column_stack([np.ones_like(x), x, x ** 2])

    def wls_f(wv):
        W = np.diag(wv)
        b1 = np.linalg.solve(X1.T @ W @ X1, X1.T @ W @ y)
        b4 = np.linalg.solve(X4.T @ W @ X4, X4.T @ W @ y)
        rss1 = float(np.sum(wv * ((y - X1 @ b1) ** 2)))
        rss4 = float(np.sum(wv * ((y - X4 @ b4) ** 2)))
        F_v = ((rss1 - rss4) / 1.0) / (rss4 / 2.0)
        return {
            "rss_L1": round(rss1, 4), "rss_L4": round(rss4, 4),
            "c_hat": round(float(b4[2]), 6),
            "F_1_2": round(F_v, 4), "p_F": round(float(1.0 - f_dist.cdf(F_v, 1, 2)), 4),
        }

    se_c = ws_fit["L4_curvature_profile"]["se_c_fisher"]
    c_hat = ws_fit["L4_curvature_profile"]["c_hat"]
    t_crit = float(t_dist.ppf(0.975, 2))
    se_c_quasi = se_c * math.sqrt(phi_dev)
    quasi_ci95_c = [round(c_hat - t_crit * se_c_quasi, 6), round(c_hat + t_crit * se_c_quasi, 6)]

    # Dispersion-adjusted QAIC = G2 / phi_dev + 2*(k + 1)
    qaic = {}
    for mkey in ("L1_exp", "L2_double_exp", "L2s_shifted_dexp", "L3_power_law", "L4_log_quad", "L5_VFT"):
        mm = ws_fit[mkey]
        qaic[mkey] = round(mm["deviance_G2"] / phi_dev + 2.0 * (mm["k"] + 1), 3)
    qaic["dQAIC_L4_minus_L1"] = round(qaic["L4_log_quad"] - qaic["L1_exp"], 3)

    pt_resids = []
    for i in range(len(Re_ws)):
        dev_i = 2.0 * r_ws[i] * ((tau_ws[i] / mu4[i] - 1.0) - math.log(tau_ws[i] / mu4[i]))
        pt_resids.append({
            "Re": int(Re_ws[i]), "tau_obs": round(float(tau_ws[i]), 1),
            "tau_L4_pred": round(float(mu4[i]), 1),
            "obs_over_pred": round(float(tau_ws[i] / mu4[i]), 3),
            "z_log": round(float((math.log(tau_ws[i]) - math.log(mu4[i])) * math.sqrt(r_ws[i])), 2),
            "deviance_contrib": round(float(dev_i), 3),
        })

    # Quasi-F and 5-pt L1 GoF sensitivity across r630, r640
    qf_sens = {}
    for lbl, r630, r640 in [("r630_50_r640_35", 50, 35), ("r630_78_r640_50", 78, 50), ("r630_100_r640_75", 100, 75)]:
        Rs, _, rs, Ss = build_wu_song_dataset(r630=r630, r640=r640)
        fs = fit_models_suffstats(Rs, rs, Ss, Re_ref=655.0)
        g4 = fs["L4_log_quad"]["deviance_G2"]
        d2 = fs["L4_curvature_profile"]["LRT_L4_vs_L1"]
        Fq = d2 / (g4 / 2.0)
        qf_sens[lbl] = {
            "G2_L1": fs["L1_exp"]["deviance_G2"], "p_GoF_L1": fs["L1_exp"]["p_GoF"],
            "G2_L4": g4, "p_GoF_L4": fs["L4_log_quad"]["p_GoF"],
            "LRT_unadj": d2, "p_chi2_unadj": fs["L4_curvature_profile"]["p_L4_vs_L1"],
            "F_dev_1_2": round(Fq, 4), "p_F_dev": round(float(1.0 - f_dist.cdf(Fq, 1, 2)), 4),
        }

    # Exact Gamma/Type-II AND Type-I right-censored finite-sample MC checks for 5-pt L1 GoF (B=50000)
    rng_5 = np.random.default_rng(2026)
    B_5 = 50000
    tau_l1_5 = np.exp(ws_fit["L1_exp"]["params"][0] + ws_fit["L1_exp"]["params"][1] * x)
    S_sim5 = np.column_stack([rng_5.gamma(r_ws[j], tau_l1_5[j], size=B_5) for j in range(len(Re_ws))])
    def fit_l1_g2_batch(r_mat, S_mat):
        a_b = np.full(r_mat.shape[0], ws_fit["L1_exp"]["params"][0])
        b_b = np.full(r_mat.shape[0], ws_fit["L1_exp"]["params"][1])
        for _ in range(12):
            et = np.clip(a_b[:, None] + b_b[:, None] * x[None, :], -5.0, 25.0)
            ww = S_mat * np.exp(-et)
            g0 = np.sum(ww - r_mat, axis=1)
            g1 = np.sum((ww - r_mat) * x[None, :], axis=1)
            h00 = np.sum(ww, axis=1) + 1e-12
            h01 = np.sum(ww * x[None, :], axis=1)
            h11 = np.sum(ww * (x[None, :] ** 2), axis=1) + 1e-12
            det = h00 * h11 - h01 * h01
            a_b += np.clip((h11 * g0 - h01 * g1) / det, -1.5, 1.5)
            b_b += np.clip((-h01 * g0 + h00 * g1) / det, -0.05, 0.05)
        et1 = a_b[:, None] + b_b[:, None] * x[None, :]
        ll1 = np.sum(-r_mat * et1 - S_mat * np.exp(-et1), axis=1)
        th_s = np.where(r_mat > 0, S_mat / np.maximum(r_mat, 1.0), 1e12)
        lls = np.sum(np.where(r_mat > 0, -r_mat * np.log(th_s) - r_mat, 0.0), axis=1)
        return 2.0 * np.maximum(lls - ll1, 0.0)
    g2_mc5 = fit_l1_g2_batch(np.broadcast_to(r_ws[None, :], (B_5, len(Re_ws))), S_sim5)
    p_mc_5pt_l1 = float(np.mean(g2_mc5 >= g2_l1))

    # Type-I censored MC using WS25 uncensored (78, 50) and WS26 exact Ns=[73,69,96], dT=[18000,13000,13000]
    rng_5t1 = np.random.default_rng(2026)
    Ns_5t1 = [int(round(r_ws[0])), int(round(r_ws[1])), 73, 69, 96]
    dT_5t1 = [1e9, 1e9, 18000.0, 13000.0, 13000.0]
    r_sim5t1 = np.zeros((B_5, 5))
    S_sim5t1 = np.zeros((B_5, 5))
    for j in range(5):
        u_j = rng_5t1.exponential(tau_l1_5[j], size=(B_5, Ns_5t1[j]))
        r_sim5t1[:, j] = np.sum(u_j <= dT_5t1[j], axis=1)
        S_sim5t1[:, j] = np.sum(np.minimum(u_j, dT_5t1[j]), axis=1)
    g2_mc5t1 = fit_l1_g2_batch(r_sim5t1, S_sim5t1)
    p_mc_5pt_l1_typeI = float(np.mean(g2_mc5t1 >= g2_l1))

    # Exact Davies-corrected Type-I MC (B=30000) accounting for post-hoc selection of
    # which point is offset (all 5 offsets) or where the slope break occurs (Re_k in [640, 660])
    B_dv = 30000
    r_dv, S_dv = r_sim5t1[:B_dv], S_sim5t1[:B_dv]
    def fit_l1_ll_dv(rm, Sm, xv):
        ab = np.full(rm.shape[0], ws_fit["L1_exp"]["params"][0])
        bb = np.full(rm.shape[0], ws_fit["L1_exp"]["params"][1])
        for _ in range(10):
            et = np.clip(ab[:, None] + bb[:, None] * xv[None, :], -5.0, 25.0)
            ww = Sm * np.exp(-et)
            g0 = np.sum(ww - rm, axis=1)
            g1 = np.sum((ww - rm) * xv[None, :], axis=1)
            h00 = np.sum(ww, axis=1) + 1e-12
            h01 = np.sum(ww * xv[None, :], axis=1)
            h11 = np.sum(ww * (xv[None, :] ** 2), axis=1) + 1e-12
            det = h00 * h11 - h01 * h01
            ab += np.clip((h11 * g0 - h01 * g1) / det, -1.5, 1.5)
            bb += np.clip((-h01 * g0 + h00 * g1) / det, -0.05, 0.05)
        et = ab[:, None] + bb[:, None] * xv[None, :]
        return np.sum(-rm * et - Sm * np.exp(-et), axis=1)

    ll_l1_dv = fit_l1_ll_dv(r_dv, S_dv, x)
    max_lrt_off = np.zeros(B_dv)
    for j in range(5):
        msk = np.arange(5) != j
        ll_4 = fit_l1_ll_dv(r_dv[:, msk], S_dv[:, msk], x[msk])
        rj, Sj = r_dv[:, j], S_dv[:, j]
        ll_j = np.where(rj > 0, -rj * np.log(Sj / np.maximum(rj, 1.0)) - rj, 0.0)
        max_lrt_off = np.maximum(max_lrt_off, 2.0 * np.maximum(ll_4 + ll_j - ll_l1_dv, 0.0))

    max_lrt_hinge = np.zeros(B_dv)
    eye3 = 1e-10 * np.eye(3)[None, :, :]
    for rk in [640.0, 645.0, 650.0, 655.0, 658.0, 660.0]:
        X3 = np.column_stack([np.ones(5), x, np.maximum(0.0, Re_ws - rk)])
        th3 = np.zeros((B_dv, 3))
        th3[:, 0] = ws_fit["L1_exp"]["params"][0]
        th3[:, 1] = ws_fit["L1_exp"]["params"][1]
        for _ in range(10):
            et = np.clip(th3 @ X3.T, -5.0, 25.0)
            ww = S_dv * np.exp(-et)
            gg = (ww - r_dv) @ X3
            HH = np.einsum("bi,ij,ik->bjk", ww, X3, X3) + eye3
            th3 += np.clip(np.linalg.solve(HH, gg[:, :, None])[:, :, 0], -1.5, 1.5)
        et = np.clip(th3 @ X3.T, -5.0, 25.0)
        ll_k = np.sum(-r_dv * et - S_dv * np.exp(-et), axis=1)
        max_lrt_hinge = np.maximum(max_lrt_hinge, 2.0 * np.maximum(ll_k - ll_l1_dv, 0.0))

    obs_lrt_670 = g2_l1 - 0.788507
    p_davies_offsets = float(np.mean(max_lrt_off >= obs_lrt_670))
    p_davies_hinges = float(np.mean(max_lrt_hinge >= obs_lrt_670))

    # (2) Wu & Song (2026)-only 3-pt subset (Re = 655, 660, 670)
    Re3, tau3, r3, S3 = Re_ws[2:], tau_ws[2:], r_ws[2:], S_ws[2:]
    ws26_3pt_fits = fit_models_suffstats(Re3, r3, S3, Re_ref=655.0)
    s_55_60 = (math.log(tau3[1]) - math.log(tau3[0])) / 5.0
    se_55_60 = math.sqrt(1.0 / r3[0] + 1.0 / r3[1]) / 5.0
    s_60_70 = (math.log(tau3[2]) - math.log(tau3[1])) / 10.0
    se_60_70 = math.sqrt(1.0 / r3[1] + 1.0 / r3[2]) / 10.0
    # s_60_70 - s_55_60 = y70/10 - 3*y60/10 + y55/5 (accounts for shared Re=660)
    var_sdiff = (1.0 / r3[2]) / 100.0 + (9.0 / r3[1]) / 100.0 + (1.0 / r3[0]) / 25.0
    z_sdiff = (s_60_70 - s_55_60) / math.sqrt(var_sdiff)
    p_sdiff = float(1.0 - chi2.cdf(z_sdiff ** 2, 1))

    # Exact Type-I censored Monte Carlo finite-sample check (B=20000) for WS26 3-pt L1 GoF
    rng_3 = np.random.default_rng(2026)
    B_3 = 20000
    tau_l1_3 = np.array(ws26_3pt_fits["L1_exp"]["pred_tau"], dtype=float)
    x3 = Re3 - 655.0
    Ns3_exact = [73, 69, 96]
    dT3 = [18000.0, 13000.0, 13000.0]
    r_sim3 = np.zeros((B_3, 3))
    S_sim3 = np.zeros((B_3, 3))
    for j in range(3):
        u_j = rng_3.exponential(tau_l1_3[j], size=(B_3, Ns3_exact[j]))
        r_sim3[:, j] = np.sum(u_j <= dT3[j], axis=1)
        S_sim3[:, j] = np.sum(np.minimum(u_j, dT3[j]), axis=1)
    a_3 = np.full(B_3, ws26_3pt_fits["L1_exp"]["params"][0])
    b_3 = np.full(B_3, ws26_3pt_fits["L1_exp"]["params"][1])
    for _ in range(10):
        et = np.clip(a_3[:, None] + b_3[:, None] * x3[None, :], -5.0, 25.0)
        ww = S_sim3 * np.exp(-et)
        g0 = np.sum(ww - r_sim3, axis=1)
        g1 = np.sum((ww - r_sim3) * x3[None, :], axis=1)
        h00 = np.sum(ww, axis=1) + 1e-12
        h01 = np.sum(ww * x3[None, :], axis=1)
        h11 = np.sum(ww * (x3[None, :] ** 2), axis=1) + 1e-12
        det = h00 * h11 - h01 * h01
        a_3 += np.clip((h11 * g0 - h01 * g1) / det, -1.5, 1.5)
        b_3 += np.clip((-h01 * g0 + h00 * g1) / det, -0.05, 0.05)
    et1 = a_3[:, None] + b_3[:, None] * x3[None, :]
    ll1_3 = np.sum(-r_sim3 * et1 - S_sim3 * np.exp(-et1), axis=1)
    th_s3 = np.where(r_sim3 > 0, S_sim3 / np.maximum(r_sim3, 1.0), 1e12)
    lls_3 = np.sum(np.where(r_sim3 > 0, -r_sim3 * np.log(th_s3) - r_sim3, 0.0), axis=1)
    g2_mc3 = 2.0 * np.maximum(lls_3 - ll1_3, 0.0)
    p_mc_3pt = float(np.mean(g2_mc3 >= ws26_3pt_fits["L1_exp"]["deviance_G2"]))

    # (2b) Leave-one-out influence audit across all 5 points
    loo_rows = []
    for drop_i in range(len(Re_ws)):
        msk = np.arange(len(Re_ws)) != drop_i
        Rm, tm, rm, Sm = Re_ws[msk], tau_ws[msk], r_ws[msk], S_ws[msk]
        fm = fit_models_suffstats(Rm, rm, Sm, Re_ref=655.0)
        g1m = fm["L1_exp"]["deviance_G2"]
        g2m = fm["L2_double_exp"]["deviance_G2"]
        g4m = fm["L4_log_quad"]["deviance_G2"]
        lrtm = fm["L4_curvature_profile"]["LRT_L4_vs_L1"]
        F11 = lrtm / max(g4m, 1e-12)
        loo_rows.append({
            "dropped_Re": int(Re_ws[drop_i]),
            "G2_L1": g1m, "p_GoF_L1": fm["L1_exp"]["p_GoF"],
            "G2_L2": g2m, "p_GoF_L2": fm["L2_double_exp"]["p_GoF"],
            "dAIC_L2_minus_L1": round(fm["L2_double_exp"]["AIC"] - fm["L1_exp"]["AIC"], 3),
            "G2_L4": g4m, "p_GoF_L4": fm["L4_log_quad"]["p_GoF"],
            "c_hat": fm["L4_curvature_profile"]["c_hat"],
            "LRT_L4_vs_L1": lrtm, "p_chi2_unadj": fm["L4_curvature_profile"]["p_L4_vs_L1"],
            "quasi_F_1_1": round(F11, 3), "p_F_1_1": round(float(1.0 - f_dist.cdf(F11, 1, 1)), 4),
        })

    # (2c) Extraction/estimator sensitivity at Re=670 (Fig 4a line 49970, Fig 4b 50256, text binomial 51728)
    t670_sens = {}
    for lbl, t670 in [("Fig4a_line_49970", 49970.0), ("Fig4b_50256", float(tau_ws[-1])), ("Text_binomial_51728", 51728.0)]:
        tv = tau_ws.copy(); tv[-1] = t670
        Sv = r_ws * tv
        f5 = fit_models_suffstats(Re_ws, r_ws, Sv, Re_ref=655.0)
        f3 = fit_models_suffstats(Re_ws[2:], r_ws[2:], Sv[2:], Re_ref=655.0)
        Fq = f5["L4_curvature_profile"]["LRT_L4_vs_L1"] / (f5["L4_log_quad"]["deviance_G2"] / 2.0)
        t670_sens[lbl] = {
            "tau670": round(t670, 1),
            "five_pt_G2_L1": f5["L1_exp"]["deviance_G2"],
            "five_pt_p_GoF_L1": f5["L1_exp"]["p_GoF"],
            "five_pt_G2_L4": f5["L4_log_quad"]["deviance_G2"],
            "five_pt_p_GoF_L4": f5["L4_log_quad"]["p_GoF"],
            "five_pt_F_dev_1_2": round(Fq, 4),
            "five_pt_p_F_dev": round(float(1.0 - f_dist.cdf(Fq, 1, 2)), 4),
            "three_pt_G2_L1": f3["L1_exp"]["deviance_G2"],
            "three_pt_p_L1": f3["L1_exp"]["p_GoF"],
        }

    # (3) 3-parameter diagnostic comparison on all 5 points:
    #     L4 smooth curvature, WS25/WS26 paper shift, single-point Re=670 offset,
    #     and continuous piecewise-linear slope breaks at Re=660 (algebraically identical
    #     to Re=670 offset on these 5 points!) and Re=655.
    I_ws26 = np.array([0.0, 0.0, 1.0, 1.0, 1.0])
    res_shift = minimize(lambda th: -loglik_eta(th[0] + th[1] * x + th[2] * I_ws26, r_ws, S_ws),
                         [9.0, 0.12, 0.5], method="Nelder-Mead", options={"xatol": 1e-11, "fatol": 1e-12})
    ll_shift = -float(res_shift.fun)
    g2_shift = max(2.0 * (ll_sat - ll_shift), 0.0)

    I_670 = np.array([0.0, 0.0, 0.0, 0.0, 1.0])
    res_l1_670 = minimize(lambda th: -loglik_eta(th[0] + th[1] * x + th[2] * I_670, r_ws, S_ws),
                          [9.53, 0.157, -1.0], method="Nelder-Mead", options={"xatol": 1e-11, "fatol": 1e-12})
    ll_l1_670 = -float(res_l1_670.fun)
    g2_l1_670 = max(2.0 * (ll_sat - ll_l1_670), 0.0)

    # Continuous piecewise-linear downward slope break at Re_knot = 660 (or any Re_knot in [660, 670)):
    # max(0, Re - 660) = 10 * 1_{Re=670} on these 5 points -> exact algebraic equivalence!
    H_660 = np.maximum(0.0, Re_ws - 660.0)
    res_h660 = minimize(lambda th: -loglik_eta(th[0] + th[1] * x + th[2] * H_660, r_ws, S_ws),
                        [9.53, 0.157, -0.10], method="Nelder-Mead", options={"xatol": 1e-11, "fatol": 1e-12})
    ll_h660 = -float(res_h660.fun)
    g2_h660 = max(2.0 * (ll_sat - ll_h660), 0.0)
    assert abs(g2_h660 - g2_l1_670) < 1e-7, f"Expected exact equivalence: {g2_h660} vs {g2_l1_670}"

    # Continuous piecewise-linear slope break at Re_knot = 655
    H_655 = np.maximum(0.0, Re_ws - 655.0)
    res_h655 = minimize(lambda th: -loglik_eta(th[0] + th[1] * x + th[2] * H_655, r_ws, S_ws),
                        [9.60, 0.160, -0.07], method="Nelder-Mead", options={"xatol": 1e-11, "fatol": 1e-12})
    ll_h655 = -float(res_h655.fun)
    g2_h655 = max(2.0 * (ll_sat - ll_h655), 0.0)

    res_l2_670 = minimize(lambda th: -loglik_eta(np.exp(th[0] + th[1] * x) + th[2] * I_670, r_ws, S_ws),
                          [2.25, 0.0205, -2.0], method="Nelder-Mead", options={"xatol": 1e-11, "fatol": 1e-12})
    ll_l2_670 = -float(res_l2_670.fun)
    g2_l2_670 = max(2.0 * (ll_sat - ll_l2_670), 0.0)

    res_l2_h660 = minimize(lambda th: -loglik_eta(np.exp(th[0] + th[1] * x + th[2] * H_660), r_ws, S_ws),
                           [2.25, 0.0205, -0.017], method="Nelder-Mead", options={"xatol": 1e-11, "fatol": 1e-12})
    ll_l2_h660 = -float(res_l2_h660.fun)
    g2_l2_h660 = max(2.0 * (ll_sat - ll_l2_h660), 0.0)
    assert abs(g2_l2_h660 - g2_l2_670) < 1e-7, f"Expected exact L2 equivalence: {g2_l2_h660} vs {g2_l2_670}"

    # Consecutive pairwise log-slopes d(ln tau)/dRe across all 4 intervals
    pairwise_slopes = []
    for i in range(len(Re_ws) - 1):
        dRe = float(Re_ws[i + 1] - Re_ws[i])
        sl_i = (math.log(tau_ws[i + 1]) - math.log(tau_ws[i])) / dRe
        se_i = math.sqrt(1.0 / r_ws[i] + 1.0 / r_ws[i + 1]) / dRe
        pairwise_slopes.append({
            "interval": f"{int(Re_ws[i])}->{int(Re_ws[i+1])}",
            "slope": round(sl_i, 4), "se": round(se_i, 4),
        })

    # Profile over continuous break-point knot Re_k in [640, 665] & 95% profile CIs at Re_k=660
    def g2_at_knot(rk):
        hk = np.maximum(0.0, Re_ws - rk)
        rr = minimize(lambda th: -loglik_eta(th[0] + th[1] * x + th[2] * hk, r_ws, S_ws),
                      [9.53, 0.157, -0.08], method="Nelder-Mead",
                      options={"xatol": 1e-11, "fatol": 1e-12, "maxiter": 20000})
        return max(2.0 * (ll_sat + float(rr.fun)), 0.0), rr

    rk_ci95_lo = float(brentq(lambda rk: (g2_at_knot(rk)[0] - g2_h660) - 3.8414588, 650.0, 655.0, xtol=1e-3))
    knot_profile = []
    for rk in [640.0, 645.0, 650.0, round(rk_ci95_lo, 2), 655.0, 657.0, 659.0, 660.0, 665.0]:
        g2k, rr = g2_at_knot(rk)
        knot_profile.append({
            "Re_knot": rk, "G2": round(g2k, 4), "p_GoF": round(float(1.0 - chi2.cdf(g2k, 2)), 4),
            "d2ll_from_min": round(max(g2k - g2_h660, 0.0), 3),
            "b_below": round(float(rr.x[1]), 4), "b_above": round(float(rr.x[1] + rr.x[2]), 4),
        })

    crit95 = 3.841458820694124
    b2_hat = float(res_h660.x[1] + res_h660.x[2])
    def _prof_b2(b2v):
        r2 = minimize(lambda ab: -loglik_eta(ab[0] + ab[1] * (x - H_660) + b2v * H_660, r_ws, S_ws),
                      [9.53, 0.157], method="Nelder-Mead", options={"xatol": 1e-12, "fatol": 1e-13})
        return 2.0 * (ll_h660 + float(r2.fun)) - crit95
    ok_b2 = [float(brentq(_prof_b2, -0.05, b2_hat, xtol=1e-8)),
             float(brentq(_prof_b2, b2_hat, 0.20, xtol=1e-8))]

    d670_hat = float(res_l1_670.x[2])
    def _prof_d670(dv):
        r2 = minimize(lambda ab: -loglik_eta(ab[0] + ab[1] * x + dv * I_670, r_ws, S_ws),
                      [9.53, 0.157], method="Nelder-Mead", options={"xatol": 1e-12, "fatol": 1e-13})
        return 2.0 * (ll_l1_670 + float(r2.fun)) - crit95
    ok_d670 = [float(brentq(_prof_d670, -2.5, d670_hat, xtol=1e-8)),
               float(brentq(_prof_d670, d670_hat, 0.0, xtol=1e-8))]

    # Smooth saturating exponential benchmark: ln tau = a - B*exp(-k*(Re-630))
    best_sat_smooth = None
    for k0 in [0.01, 0.03, 0.06, 0.10]:
        rs = minimize(lambda th: 1e18 if th[1] <= 0 or th[2] <= 1e-4 or th[2] > 1.0 else
                      -loglik_eta(th[0] - th[1] * np.exp(-th[2] * (Re_ws - 630.0)), r_ws, S_ws),
                      [15.0, 10.0, k0], method="Nelder-Mead", options={"maxiter": 25000, "xatol": 1e-11, "fatol": 1e-12})
        if best_sat_smooth is None or rs.fun < best_sat_smooth.fun:
            best_sat_smooth = rs
    g2_sat_smooth = max(2.0 * (ll_sat + float(best_sat_smooth.fun)), 0.0)

    return {
        "five_pt_overdispersion_L4_vs_L1": {
            "G2_L1": g2_l1, "dof_L1": 3, "p_GoF_L1": ws_fit["L1_exp"]["p_GoF"],
            "p_GoF_L1_exact_gamma_MC_B50000": round(p_mc_5pt_l1, 5),
            "p_GoF_L1_exact_typeI_MC_B50000": round(p_mc_5pt_l1_typeI, 5),
            "p_Davies_max_5_offsets_MC_B30000": round(p_davies_offsets, 5),
            "p_Davies_max_hinge_knots_MC_B30000": round(p_davies_hinges, 5),
            "G2_L4": g2_l4, "dof_L4": 2, "p_GoF_L4": ws_fit["L4_log_quad"]["p_GoF"],
            "LRT_L4_vs_L1_unadj": lrt_4v1,
            "p_chi2_unadj_invalid_under_overdisp": ws_fit["L4_curvature_profile"]["p_L4_vs_L1"],
            "phi_deviance": round(phi_dev, 4),
            "F_deviance_1_2": round(F_dev, 4),
            "p_F_deviance": round(p_F_dev, 4),
            "X2_pearson_L4": round(X2_pear, 4),
            "phi_pearson": round(phi_pear, 4),
            "F_pearson_1_2": round(F_pear, 4),
            "p_F_pearson": round(p_F_pear, 4),
            "wls_r_weights": wls_f(r_ws),
            "wls_ci_weights": wls_f(1.0 / (sig_ci ** 2)),
            "c_hat": c_hat,
            "se_c_quasi": round(se_c_quasi, 6),
            "quasi_t2_ci95_c": quasi_ci95_c,
            "QAIC_phiD": qaic,
            "L4_point_residuals": pt_resids,
            "r630_r640_quasi_F_sensitivity": qf_sens,
        },
        "ws26_only_3pt_subset": {
            "Re": Re3.tolist(), "tau": [round(float(v), 1) for v in tau3], "r": r3.tolist(),
            "L1_exp": ws26_3pt_fits["L1_exp"],
            "L2_double_exp": ws26_3pt_fits["L2_double_exp"],
            "L4_log_quad_saturated": ws26_3pt_fits["L4_log_quad"],
            "LRT_L4_vs_L1": ws26_3pt_fits["L1_exp"]["deviance_G2"],
            "p_L4_vs_L1": ws26_3pt_fits["L1_exp"]["p_GoF"],
            "p_L1_GoF_exact_typeI_MC_B20000": round(p_mc_3pt, 4),
            "dAIC_L2_minus_L1": round(ws26_3pt_fits["L2_double_exp"]["AIC"] - ws26_3pt_fits["L1_exp"]["AIC"], 3),
            "slope_655_660": round(s_55_60, 4), "se_655_660": round(se_55_60, 4),
            "slope_660_670": round(s_60_70, 4), "se_660_670": round(se_60_70, 4),
            "z_slope_diff_shared660": round(z_sdiff, 3), "p_slope_diff": round(p_sdiff, 4),
        },
        "leave_one_out_5pt": loo_rows,
        "tau670_extraction_sensitivity": t670_sens,
        "three_param_diagnostic_comparison_5pt": {
            "L4_smooth_curvature": {
                "G2": g2_l4, "dof": 2, "p_GoF": ws_fit["L4_log_quad"]["p_GoF"],
                "AIC": ws_fit["L4_log_quad"]["AIC"], "c_hat": c_hat,
            },
            "L1_plus_WS26_paper_shift": {
                "params": [round(float(v), 5) for v in res_shift.x],
                "mult_WS26": round(math.exp(float(res_shift.x[2])), 3),
                "G2": round(g2_shift, 4), "dof": 2, "p_GoF": round(float(1.0 - chi2.cdf(g2_shift, 2)), 5),
                "AIC": round(-2.0 * ll_shift + 6.0, 3),
            },
            "L1_plus_Re670_offset": {
                "params": [round(float(v), 5) for v in res_l1_670.x],
                "delta_670_ci95_profile": [round(ok_d670[0], 4), round(ok_d670[-1], 4)],
                "factor_below_4pt_L1_ci95": [round(math.exp(-ok_d670[-1]), 2), round(math.exp(-ok_d670[0]), 2)],
                "mult_670": round(math.exp(float(res_l1_670.x[2])), 3),
                "factor_below_4pt_L1": round(math.exp(-float(res_l1_670.x[2])), 2),
                "G2": round(g2_l1_670, 4), "dof": 2, "p_GoF": round(float(1.0 - chi2.cdf(g2_l1_670, 2)), 5),
                "LRT_vs_L1": round(g2_l1 - g2_l1_670, 4),
                "p_LRT_vs_L1": float(f"{1.0 - chi2.cdf(g2_l1 - g2_l1_670, 1):.3e}"),
                "AIC": round(-2.0 * ll_l1_670 + 6.0, 3),
            },
            "L1_plus_hinge_Re660_slope_break": {
                "note": "Exact algebraic reparameterization of L1_plus_Re670_offset for any knot Re_k in [660, 670)",
                "params_a_b1_db": [round(float(v), 5) for v in res_h660.x],
                "slope_below_660": round(float(res_h660.x[1]), 5),
                "slope_above_660": round(float(res_h660.x[1] + res_h660.x[2]), 5),
                "slope_above_660_ci95_profile": [round(ok_b2[0], 4), round(ok_b2[-1], 4)],
                "G2": round(g2_h660, 4), "dof": 2, "p_GoF": round(float(1.0 - chi2.cdf(g2_h660, 2)), 5),
                "LRT_vs_L1": round(g2_l1 - g2_h660, 4),
                "p_LRT_vs_L1": float(f"{1.0 - chi2.cdf(g2_l1 - g2_h660, 1):.3e}"),
                "AIC": round(-2.0 * ll_h660 + 6.0, 3),
            },
            "smooth_saturating_exp_benchmark": {
                "params_a_B_k": [round(float(v), 5) for v in best_sat_smooth.x],
                "G2": round(g2_sat_smooth, 4), "dof": 2,
                "p_GoF": round(float(1.0 - chi2.cdf(g2_sat_smooth, 2)), 5),
                "AIC": round(2.0 * float(best_sat_smooth.fun) + 6.0, 3),
            },
            "consecutive_pairwise_log_slopes": pairwise_slopes,
            "break_knot_ci95_lo": round(rk_ci95_lo, 2),
            "break_knot_profile": knot_profile,
            "L1_plus_hinge_Re655_slope_break": {
                "params_a_b1_db": [round(float(v), 5) for v in res_h655.x],
                "slope_below_655": round(float(res_h655.x[1]), 5),
                "slope_above_655": round(float(res_h655.x[1] + res_h655.x[2]), 5),
                "G2": round(g2_h655, 4), "dof": 2, "p_GoF": round(float(1.0 - chi2.cdf(g2_h655, 2)), 5),
                "LRT_vs_L1": round(g2_l1 - g2_h655, 4),
                "p_LRT_vs_L1": round(float(1.0 - chi2.cdf(g2_l1 - g2_h655, 1)), 5),
                "AIC": round(-2.0 * ll_h655 + 6.0, 3),
            },
            "L2_plus_Re670_offset": {
                "params": [round(float(v), 5) for v in res_l2_670.x],
                "mult_670": round(math.exp(float(res_l2_670.x[2])), 3),
                "factor_below_4pt_L2": round(math.exp(-float(res_l2_670.x[2])), 2),
                "G2": round(g2_l2_670, 4), "dof": 2, "p_GoF": round(float(1.0 - chi2.cdf(g2_l2_670, 2)), 5),
                "AIC": round(-2.0 * ll_l2_670 + 6.0, 3),
            },
            "L2_plus_hinge_Re660_slope_break": {
                "note": "Exact algebraic reparameterization of L2_plus_Re670_offset on these 5 points",
                "params_a_b1_db": [round(float(v), 5) for v in res_l2_h660.x],
                "G2": round(g2_l2_h660, 4), "dof": 2, "p_GoF": round(float(1.0 - chi2.cdf(g2_l2_h660, 2)), 5),
                "AIC": round(-2.0 * ll_l2_h660 + 6.0, 3),
            },
        },
    }


def make_figure(ws_fit, ws4_fit, diag_od, gome_fit, opt_designs, t_opt_curve, Re_ws, tau_ws, r_ws):
    fig, axes = plt.subplots(2, 2, figsize=(12.5, 9.5))

    # Panel (a): Wu & Song (2026) Fig 4(b): 4 verified saturated pts vs Re=670 (L=110h)
    ax = axes[0, 0]
    Re_g = np.linspace(625, 705, 200)
    x_g = Re_g - 655.0
    p_lo = np.array([p["ci95_lo"] for p in DATA["wu_song_2026_fig4b"]["points"]])
    p_hi = np.array([p["ci95_hi"] for p in DATA["wu_song_2026_fig4b"]["points"]])
    ax.errorbar(Re_ws[:4], tau_ws[:4], yerr=[tau_ws[:4] - p_lo[:4], p_hi[:4] - tau_ws[:4]],
                fmt="ko", ms=6, capsize=3, zorder=5, label="Verified length-saturated ($Re=630$–$660$)")
    ax.errorbar(Re_ws[4:], tau_ws[4:], yerr=[tau_ws[4:] - p_lo[4:], p_hi[4:] - tau_ws[4:]],
                fmt="ro", mfc="white", mew=1.8, ms=7, capsize=3, zorder=6,
                label="$Re=670$ ($L=110h$, saturation untested)")
    th1_4 = ws4_fit["L1_exp"]["params"]
    th2_4 = ws4_fit["L2_double_exp"]["params"]
    th3_4 = ws4_fit["L3_power_law"]["params"]
    th1_5 = ws_fit["L1_exp"]["params"]
    ax.semilogy(Re_g, np.exp(th1_4[0] + th1_4[1] * x_g), "-", lw=1.7,
                label=f"4-pt L1 Exp ($G^2={ws4_fit['L1_exp']['deviance_G2']:.2f}$)")
    ax.semilogy(Re_g, np.exp(np.exp(th2_4[0] + th2_4[1] * x_g)), "--", lw=1.7,
                label=f"4-pt L2 Double-exp ($\\Delta\\mathrm{{AIC}}={ws4_fit['L2_double_exp']['AIC']-ws4_fit['L1_exp']['AIC']:+.2f}$)")
    u3 = th3_4[2]
    eta3 = th3_4[0] - (th3_4[1] / u3) * np.log(np.maximum(1.0 - u3 * x_g, 1e-3)) if u3 > 1e-9 else th3_4[0] + th3_4[1] * x_g
    ax.semilogy(Re_g, np.exp(eta3), ":", lw=1.8,
                label=f"4-pt L3 Power-law ($Re_c={ws4_fit['L3_power_law']['Re_c']}$)")
    ax.semilogy(Re_g, np.exp(th1_5[0] + th1_5[1] * x_g), "-.", color="gray", lw=1.4,
                label=f"5-pt L1 Exp ($G^2={ws_fit['L1_exp']['deviance_G2']:.1f}$, $p=0.003$)")
    th_h660 = diag_od["three_param_diagnostic_comparison_5pt"]["L1_plus_hinge_Re660_slope_break"]["params_a_b1_db"]
    ax.semilogy(Re_g, np.exp(th_h660[0] + th_h660[1] * x_g + th_h660[2] * np.maximum(0.0, Re_g - 660.0)),
                "--", color="#8c564b", lw=1.6,
                label="5-pt L1 + break at $Re=660$ ($\\equiv$ $Re=670$ offset, $G^2=0.79$)")
    ax.set_ylim(1e2, 5e7)
    ax.set_xlim(625, 705)
    ax.set_xlabel("$Re$")
    ax.set_ylabel("Mean lifetime $\\tau(Re)$ ($h/U_c$)")
    ax.set_title("(a) WS26 Fig. 4(b): 4-pt fits vs $Re=670$ / $Re=660$ break")
    ax.legend(fontsize=6.6, loc="upper left")
    ax.grid(True, which="both", alpha=0.25)

    # Panel (b): Curvature profile: 4-pt saturated + 5-pt overdispersion-adjusted vs unadjusted
    ax = axes[0, 1]
    c4 = np.array(ws4_fit["L4_curvature_profile"]["c_grid"])
    d4 = np.array(ws4_fit["L4_curvature_profile"]["d2ll"])
    cw = np.array(ws_fit["L4_curvature_profile"]["c_grid"])
    dw = np.array(ws_fit["L4_curvature_profile"]["d2ll"])
    phi_d = diag_od["five_pt_overdispersion_L4_vs_L1"]["phi_deviance"]
    ax.plot(c4 * 1e3, d4, "g-s", ms=3.2, lw=1.7, label="4-pt saturated ($Re=630$–$660$, $p=0.43$)")
    ax.plot(cw * 1e3, dw / phi_d, "b-o", ms=3.2, lw=1.7,
            label=f"5-pt quasi-$F$ ($2\\Delta\\ell/\\hat\\phi$, $\\hat\\phi={phi_d:.2f}$, $p_F=0.30$)")
    ax.plot(cw * 1e3, dw, color="gray", ls="--", lw=1.2, alpha=0.8,
            label="5-pt unadj. (L4 fails GoF, $p_{\\mathrm{GoF}}=0.029$)")
    ax.axvline(0.0, color="k", ls="-", lw=1.0, label="L1 Simple exp ($c=0$; 5-pt $p_{\\mathrm{GoF}}=0.003$)")
    c_l2_4 = ws4_fit["L4_curvature_profile"]["c_expected_under_L2_at_ref"]
    ax.axvline(c_l2_4 * 1e3, color="r", ls="--", lw=1.4, label=f"4-pt L2 ($c={c_l2_4*1e3:.2f}\\times 10^{{-3}}$)")
    ax.axhline(3.841, color="k", ls=":", lw=1.1, label="$\\chi^2_{0.95,1}=3.84$ (note $F_{0.95,1,2}=18.5$)")
    ax.set_xlabel("Log-quadratic curvature $c \\times 10^3$ ($\\mathrm{Re}^{-2}$)")
    ax.set_ylabel("Profile test statistic ($2\\Delta\\ell$ or $2\\Delta\\ell/\\hat\\phi$)")
    ax.set_xlim(-3.3, 3.3)
    ax.set_ylim(0, 12)
    ax.set_title("(b) Smooth log-quadratic $c$ profile (4-pt vs 5-pt)")
    ax.legend(fontsize=6.5, loc="upper right", framealpha=0.94)
    ax.grid(True, alpha=0.25)

    # Panel (c): Exact optimal truncation time T*(Re) and cost per decay
    ax = axes[1, 0]
    Res = np.array([z["Re"] for z in t_opt_curve])
    Ts = np.array([z["T_opt"] for z in t_opt_curve])
    taus = np.array([z["tau_L2"] for z in t_opt_curve])
    costs = np.array([z["cost_per_decay"] for z in t_opt_curve])
    ax.semilogy(Res, taus, "k--", lw=1.4, label="Predicted 4-pt $\\tau_{L2}(Re)$")
    ax.semilogy(Res, Ts, "b-o", ms=5, lw=1.7, label="Optimal $T^*(Re)$ under 4-pt L2 ($t_0=2000$)")
    ax.semilogy(Res, costs, "r-s", ms=4.5, lw=1.5, label="Cost/decay $T^*/p^*$ (time units)")
    ax.semilogy([655, 660, 670], [20000, 15000, 15000], "g^", ms=8, zorder=5, label="Wu & Song (2026) used $T$")
    ax.set_xlabel("$Re$")
    ax.set_ylabel("Convective time units ($h/U_c$)")
    ax.set_title("(c) Exact optimal right-censoring time $T^*(Re)$")
    ax.legend(fontsize=7.5, loc="upper left")
    ax.grid(True, which="both", alpha=0.25)

    # Panel (d): Required DNS convective-time budget vs Re_max (80% & 90% power, L2 vs L1)
    ax = axes[1, 1]
    Rms = np.array([d["Re_max"] for d in opt_designs["conv_time_only"]])
    C80 = np.array([d["C_tot_conv_time_80pct_2s"] for d in opt_designs["conv_time_only"]])
    C90 = np.array([d["C_tot_conv_time_90pct_2s"] for d in opt_designs["conv_time_only"]])
    Cg80 = np.array([d["C_tot_conv_time_80pct_2s"] for d in opt_designs["grid_scaled"]])
    Cgm = np.array([d["C_tot_conv_time_80pct_2s"] for d in opt_designs["gome_slope_standalone"]])
    Rgm = np.array([d["Re_max"] for d in opt_designs["gome_slope_standalone"]])
    ax.semilogy(Rms, C80, "bo-", ms=5.5, lw=1.7, label="4-pt L2 ($b_2=0.0205$), 80% 2s")
    ax.semilogy(Rms, C90, "rs--", ms=4.5, lw=1.4, label="4-pt L2, 90% 2s")
    ax.semilogy(Rms, Cg80, "m^:", ms=5, lw=1.4, label="4-pt L2, box-area scaled")
    ax.semilogy(Rgm, Cgm, "cd-.", ms=4.5, lw=1.4, label="Gomé slope ($b_2=0.0040$), 80% 2s")
    ax.axhline(9.025e6, color="g", ls="-.", lw=1.2, label="WS26 2026 runs total ($9.03\\times 10^6$)")
    ax.set_xlabel("Maximum simulated $Re_{\\max}$")
    ax.set_ylabel("Min. standalone DNS time ($\\lambda_{\\rm NC}=7.85$; $\\times 4$ for Vuong)")
    ax.set_title("(d) Standalone DNS budget: L2 vs L1 ($\\alpha=0.05$)")
    ax.legend(fontsize=6.9, loc="upper right")
    ax.grid(True, which="both", alpha=0.25)

    plt.tight_layout()
    plt.savefig(HERE / "fig_mle_discriminability.png", dpi=150)
    plt.close()


def main():
    print("1. Fitting exact censored-MLE models to Wu & Song (2026) Fig. 4(b)...")
    Re_ws, tau_ws, r_ws, S_ws = build_wu_song_dataset()
    ws_fit = fit_models_suffstats(Re_ws, r_ws, S_ws, Re_ref=655.0)
    for k in ("L1_exp", "L2_double_exp", "L2s_shifted_dexp", "L3_power_law", "L4_log_quad", "L5_VFT"):
        m = ws_fit[k]
        print(f"  {k:18s}: ll={m['ll']:8.2f} G2={m['deviance_G2']:5.3f} (dof={m['dof']}, p={m['p_GoF']}) dAIC={m['dAIC']:5.2f} params={[round(x,5) for x in m['params']]}")
    print("  L4 curvature profile:", ws_fit["L4_curvature_profile"]["c_hat"],
          "CI95=", ws_fit["L4_curvature_profile"]["c_ci95_profile"],
          "L2_expected_c=", ws_fit["L4_curvature_profile"]["c_expected_under_L2_at_ref"],
          "p(c=0)=", ws_fit["L4_curvature_profile"]["p_L4_vs_L1"])
    print("  L3 Re_c profile:", ws_fit["L3_Rec_profile"])

    print("\n2. Sensitivity sweeps (r630, r640, Re=670 bias)...")
    sens = {}
    for label, kw in [
        ("r630_50_r640_35", dict(r630=50, r640=35)),
        ("r630_100_r640_75", dict(r630=100, r640=75)),
        ("tau670_x1.2", dict(tau670_mult=1.2)),
        ("tau670_x1.5", dict(tau670_mult=1.5)),
        ("exclude_670", dict(exclude_670=True)),
    ]:
        Re_s, _, r_s, S_s = build_wu_song_dataset(**kw)
        f_s = fit_models_suffstats(Re_s, r_s, S_s, Re_ref=655.0)
        sens[label] = {
            "L1_ll": f_s["L1_exp"]["ll"], "L2_ll": f_s["L2_double_exp"]["ll"],
            "L2_minus_L1_AIC": round(f_s["L2_double_exp"]["AIC"] - f_s["L1_exp"]["AIC"], 3),
            "L4_c_hat": f_s["L4_curvature_profile"]["c_hat"],
            "L4_c_ci95": f_s["L4_curvature_profile"]["c_ci95_profile"],
            "L4_p_vs_L1": f_s["L4_curvature_profile"]["p_L4_vs_L1"],
            "L3_Rec_ci95_lo": f_s["L3_Rec_profile"]["Rec_ci95_lo"],
        }
        print(f"  {label:18s}: dAIC(L2-L1)={sens[label]['L2_minus_L1_AIC']:+.3f}  c={sens[label]['L4_c_hat']:+.5f} CI={sens[label]['L4_c_ci95']} p={sens[label]['L4_p_vs_L1']:.4f}")

    print("\n3. Positive control: Gomé et al. (2020) Fig. 16 decay (Re=730..900)...")
    Re_g, tau_g, r_g, S_g = build_gome_decay_dataset()
    gome_fit = fit_models_suffstats(Re_g, r_g, S_g, Re_ref=800.0)
    # Also sensitivity with text-quoted r_900 = 10 (vs Fig. 16 CI-inferred r_900 = 25)
    r_g_t10 = r_g.copy()
    r_g_t10[-1] = 10.0
    gome_fit_r900_10 = fit_models_suffstats(Re_g, r_g_t10, r_g_t10 * tau_g, Re_ref=800.0)
    gome_fit["dAIC_L2_minus_L1_at_r900_10"] = round(gome_fit_r900_10["L2_double_exp"]["AIC"] - gome_fit_r900_10["L1_exp"]["AIC"], 3)
    print("  Gomé r_900=10 sensitivity dAIC(L2-L1) =", gome_fit["dAIC_L2_minus_L1_at_r900_10"])
    for k in ("L1_exp", "L2_double_exp", "L3_power_law", "L4_log_quad"):
        m = gome_fit[k]
        print(f"  {k:18s}: ll={m['ll']:8.2f} G2={m['deviance_G2']:6.2f} (dof={m['dof']}, p={m['p_GoF']}) dAIC={m['dAIC']:6.2f}")
    print("  Gomé L4 curvature:", gome_fit["L4_curvature_profile"]["c_hat"],
          "CI95=", gome_fit["L4_curvature_profile"]["c_ci95_profile"],
          "L2_expected_c=", gome_fit["L4_curvature_profile"]["c_expected_under_L2_at_ref"])

    print("\n4. Verifying exact analytical Fisher information & LLR variance via MC (M=100k)...")
    mc_check = verify_fisher_and_llr_mc()
    print(" ", mc_check)

    print("\n5. Unbiased 4-pt (Re=630..660, excl. L=110 Re=670) anchor & Re=670 tension check...")
    Re_4, tau_4, r_4, S_4 = build_wu_song_dataset(exclude_670=True)
    ws4_fit = fit_models_suffstats(Re_4, r_4, S_4, Re_ref=655.0)
    a1_4, b1_4 = ws4_fit["L1_exp"]["params"]
    a2_4, b2_4 = ws4_fit["L2_double_exp"]["params"]
    tau670_l1_4 = math.exp(a1_4 + b1_4 * 15.0)
    tau670_l2_4 = math.exp(math.exp(a2_4 + b2_4 * 15.0))
    se_ln670 = 1.0 / math.sqrt(22.0)
    # Exact predictive variance on ln tau(670) from 4-pt L1 fit: var_pred = x_670^T I^{-1} x_670 + 1/22
    x4 = Re_4 - 655.0
    X4 = np.column_stack([np.ones_like(x4), x4])
    I4 = X4.T @ (X4 * r_4[:, None])
    x670 = np.array([1.0, 15.0])
    se_pred_l1 = math.sqrt(float(x670 @ np.linalg.inv(I4) @ x670) + se_ln670 ** 2)
    # Similarly for L2 4-pt fit (delta method: d eta / d(a,b) = eta * [1, x])
    eta4_l2 = np.exp(a2_4 + b2_4 * x4)
    J4 = X4 * eta4_l2[:, None]
    I4_l2 = J4.T @ (J4 * r_4[:, None])
    eta670_l2 = math.exp(a2_4 + b2_4 * 15.0)
    j670 = eta670_l2 * x670
    se_pred_l2 = math.sqrt(float(j670 @ np.linalg.inv(I4_l2) @ j670) + se_ln670 ** 2)
    ll_670_sat = loglik_eta(np.array([math.log(tau_ws[-1])]), np.array([22.0]), np.array([22.0 * tau_ws[-1]]))
    lrt_l1_670 = max(2.0 * (ws4_fit["L1_exp"]["ll"] + ll_670_sat - ws_fit["L1_exp"]["ll"]), 0.0)
    lrt_l2_670 = max(2.0 * (ws4_fit["L2_double_exp"]["ll"] + ll_670_sat - ws_fit["L2_double_exp"]["ll"]), 0.0)
    tension_670 = {
        "ws26_Re670_tau": round(float(tau_ws[-1]), 1),
        "ws26_Re670_tau_from_text_N99_r22_T15k_t02k": round(-13000.0 / math.log(1.0 - 22.0 / 99.0), 1),
        "se_ln_tau670_only": round(se_ln670, 4),
        "L1_4pt_pred_tau670": round(tau670_l1_4, 1),
        "se_pred_L1_4pt": round(se_pred_l1, 4),
        "z_below_L1_4pt_point_only": round(math.log(tau670_l1_4 / tau_ws[-1]) / se_ln670, 2),
        "z_below_L1_4pt_incl_fit_unc": round(math.log(tau670_l1_4 / tau_ws[-1]) / se_pred_l1, 2),
        "exact_LRT_2dLL_vs_L1_4pt": round(lrt_l1_670, 3),
        "exact_LRT_sigma_vs_L1_4pt": round(math.sqrt(lrt_l1_670), 2),
        "exact_LRT_p_vs_L1_4pt": float(f"{1.0 - chi2.cdf(lrt_l1_670, 1):.3e}"),
        "L2_4pt_pred_tau670": round(tau670_l2_4, 1),
        "se_pred_L2_4pt": round(se_pred_l2, 4),
        "z_below_L2_4pt_point_only": round(math.log(tau670_l2_4 / tau_ws[-1]) / se_ln670, 2),
        "z_below_L2_4pt_incl_fit_unc": round(math.log(tau670_l2_4 / tau_ws[-1]) / se_pred_l2, 2),
        "exact_LRT_2dLL_vs_L2_4pt": round(lrt_l2_670, 3),
        "exact_LRT_sigma_vs_L2_4pt": round(math.sqrt(lrt_l2_670), 2),
        "exact_LRT_p_vs_L2_4pt": float(f"{1.0 - chi2.cdf(lrt_l2_670, 1):.3e}"),
        "L2_4pt_params": [round(a2_4, 5), round(b2_4, 5)],
        "L1_4pt_params": [round(a1_4, 5), round(b1_4, 5)],
        "Gome_b2_ref": round(gome_fit["L2_double_exp"]["params"][1], 5),
        "WS4_b2_ratio_to_Gome": round(b2_4 / gome_fit["L2_double_exp"]["params"][1], 2),
    }
    print("  Tension of Re=670 (L=110, r=22):", tension_670)
    # Find exact tau(670) multiplier where dAIC(L2 - L1) == 0 on 5-point dataset
    def daic_diff(mult):
        Rs, _, rs, Ss = build_wu_song_dataset(tau670_mult=mult)
        fs = fit_models_suffstats(Rs, rs, Ss, Re_ref=655.0)
        return fs["L2_double_exp"]["AIC"] - fs["L1_exp"]["AIC"]
    hi_m = 6.0
    while daic_diff(hi_m) > 0 and hi_m < 50.0:
        hi_m *= 1.5
    mult_tie = brentq(daic_diff, 1.5, hi_m, xtol=1e-3)
    tension_670["tau670_mult_where_L1_ties_L2"] = round(float(mult_tie), 3)
    tension_670["tau670_value_where_L1_ties_L2"] = round(float(mult_tie * tau_ws[-1]), 0)
    print(f"  Exact L1=L2 tie requires tau(670) = {mult_tie:.3f}x = {mult_tie*tau_ws[-1]:.0f}")

    print("\n5b. Overdispersion & subset diagnostics (5-pt quasi-F, WS26-only 3-pt, 3-param models)...")
    diag_od = overdispersion_and_subset_diagnostics(ws_fit, Re_ws, tau_ws, r_ws, S_ws)
    od5 = diag_od["five_pt_overdispersion_L4_vs_L1"]
    print(f"  5-pt quasi-F (dev): phi={od5['phi_deviance']}, F(1,2)={od5['F_deviance_1_2']}, p={od5['p_F_deviance']}")
    print(f"  5-pt WLS F(1,2): r-wt={od5['wls_r_weights']['F_1_2']} (p={od5['wls_r_weights']['p_F']}), CI-wt={od5['wls_ci_weights']['F_1_2']} (p={od5['wls_ci_weights']['p_F']})")
    print(f"  5-pt quasi-t2 95% CI(c)={od5['quasi_t2_ci95_c']}, QAIC={od5['QAIC_phiD']}")
    w3 = diag_od["ws26_only_3pt_subset"]
    print(f"  WS26-only 3-pt (655,660,670): L1 G2={w3['LRT_L4_vs_L1']} (p={w3['p_L4_vs_L1']}), L2 G2={w3['L2_double_exp']['deviance_G2']} (p={w3['L2_double_exp']['p_GoF']}), dAIC(L2-L1)={w3['dAIC_L2_minus_L1']:+.3f}")
    cmp3 = diag_od["three_param_diagnostic_comparison_5pt"]
    for nm, dd in cmp3.items():
        if isinstance(dd, dict) and "G2" in dd:
            print(f"  3-param {nm:28s}: G2={dd['G2']:.4f} (p={dd['p_GoF']}) AIC={dd['AIC']:.3f}")

    # Optimal truncation curve under the UNBIASED 4-pt L2 anchor!
    a2, b2 = a2_4, b2_4
    print(f"\n6. Optimal truncation time T*(Re) under unbiased 4-pt L2 anchor (a2={a2:.4f}, b2={b2:.5f})...")
    t_opt_curve = []
    for Re_t in [630, 640, 655, 660, 670, 675, 680, 685, 690, 695, 700]:
        tv = math.exp(math.exp(a2 + b2 * (Re_t - 655.0)))
        Ts, ps, cr = optimal_truncation_time(tv, t0=2000.0)
        t_opt_curve.append({"Re": Re_t, "tau_L2": round(tv, 0), "T_opt": round(Ts, 0),
                            "p_opt": round(ps, 4), "cost_per_decay": round(cr, 0)})
        print(f"  Re={Re_t}: tau_L2={tv:10.0f}  T*={Ts:8.0f}  p*={ps:.4f}  cost/decay={cr:10.0f}")

    print("\n7. Actual WS26 4-pt (unbiased) & 5-pt design power (under unbiased L2 anchor)...")
    Re_4d = np.array([630.0, 640.0, 655.0, 660.0])
    Ns_4d = np.array([80.0, 50.0, 73.0, 72.0])
    T_4d = np.array([5000.0, 10000.0, 20000.0, 15000.0])
    ws4_power = bootstrap_power_verify(Re_4d, Ns_4d, T_4d, a2, b2, t0=2000.0, B=4000, seed=101)
    print("  WS26 4-pt unbiased power:", ws4_power)

    Re_ws_des = np.array([630.0, 640.0, 655.0, 660.0, 670.0])
    Ns_ws_des = np.array([80.0, 50.0, 73.0, 72.0, 99.0])
    T_ws_des = np.array([5000.0, 10000.0, 20000.0, 15000.0, 15000.0])
    ws_power = bootstrap_power_verify(Re_ws_des, Ns_ws_des, T_ws_des, a2, b2, t0=2000.0, B=4000, seed=102)
    print("  WS26 5-pt power:", ws_power)

    print("\n8. Optimal STANDALONE future (Re, N, T) designs vs Re_max (zero prior data, under 4-pt L2 anchor)...")
    opt_designs = {"conv_time_only": [], "grid_scaled": [], "augment_ws4": [], "gome_slope_standalone": []}
    for Re_max in [660.0, 665.0, 670.0, 675.0, 680.0, 685.0, 690.0]:
        Re_grid = np.linspace(630.0, Re_max, int(round((Re_max - 630.0) / 5.0)) + 1)
        res_ct = optimal_budget_allocation(Re_grid, a2, b2, t0=2000.0, cost_mode="conv_time", fixed_existing=None)
        res_gs = optimal_budget_allocation(Re_grid, a2, b2, t0=2000.0, cost_mode="grid_scaled", fixed_existing=None)
        res_au = optimal_budget_allocation(Re_grid, a2, b2, t0=2000.0, cost_mode="conv_time", fixed_existing=(Re_4, r_4))
        opt_designs["conv_time_only"].append(res_ct)
        opt_designs["grid_scaled"].append(res_gs)
        opt_designs["augment_ws4"].append(res_au)
        print(f"  Re_max={Re_max:.0f}: standalone C_80_2s={res_ct['C_tot_conv_time_80pct_2s']:.2e}  grid_sc={res_gs['C_tot_conv_time_80pct_2s']:.2e}  aug_WS4={res_au['C_tot_conv_time_80pct_2s']:.2e}  alloc={[(a['Re'], a['E_r_at_80pct']) for a in res_ct['allocation_80pct_2s']]}")

        if Re_max in (660.0, 665.0, 670.0):
            print(f"    aug_WS4 Re_max={Re_max:.0f} alloc_80_2s={[(a['Re'], a['weight'], a['E_r_at_80pct']) for a in res_au['allocation_80pct_2s']]}  vuong={res_au['C_tot_vuong_80pct_2s']:.2e} alloc_v={[(a['Re'], a['weight'], a['E_r_at_80pct']) for a in res_au['allocation_vuong_80pct_2s']]}")
    # Also compute standalone bound under GOMÉ-SLOPE L2 (b2 = gome b2, anchored at Re=655 tau=14088!)
    # This tests sensitivity to the much gentler double-exp curvature seen in narrow tilted boxes!
    a2_gs = math.log(math.log(14088.0))
    b2_gs = gome_fit["L2_double_exp"]["params"][1]
    for Re_max in [670.0, 690.0, 710.0, 730.0, 750.0, 770.0, 780.0]:
        Re_grid = np.linspace(630.0, Re_max, int(round((Re_max - 630.0) / 10.0)) + 1)
        res_gm = optimal_budget_allocation(Re_grid, a2_gs, b2_gs, t0=2000.0, cost_mode="conv_time", fixed_existing=None)
        opt_designs["gome_slope_standalone"].append(res_gm)
        print(f"  [Gomé b2={b2_gs:.4f}] Re_max={Re_max:.0f}: standalone C_80_2s={res_gm['C_tot_conv_time_80pct_2s']:.2e}  wald_80={res_gm['C_tot_wald_quad_80pct']:.2e}")

    print("\n9. Bootstrap power checks on standalone Re_max=670 & aug-WS4 Re_max=675 (B=4000 + B=12000 finer)...")
    boot_checks = {}
    # Standalone 3-pt Re={630, 650, 670} at ~1.5x C_80_2s (~2.5e6..5e6)
    for label, Re_d, Ns_d, T_d, B_n in [
        ("Standalone_630_650_670_B4000", np.array([630., 650., 670.]),
         np.array([1100., 300., 120.]), np.array([3000., 6000., 41000.]), 4000),
        ("AugWS4_plus_Re670_L140_B4000", np.array([630., 640., 655., 660., 670.]),
         np.array([80., 50., 73., 72., 120.]), np.array([5000., 10000., 20000., 15000., 41000.]), 4000),
        ("AugWS4_plus_Re670_L140_B12000", np.array([630., 640., 655., 660., 670.]),
         np.array([80., 50., 73., 72., 120.]), np.array([5000., 10000., 20000., 15000., 41000.]), 12000),
        ("AugWS4_plus_Re675_L140_B4000", np.array([630., 640., 655., 660., 675.]),
         np.array([80., 50., 73., 72., 60.]), np.array([5000., 10000., 20000., 15000., 81000.]), 4000),
    ]:
        bc = bootstrap_power_verify(Re_d, Ns_d, T_d, a2, b2, t0=2000.0, B=B_n, seed=2026)
        boot_checks[label] = bc
        print(f"  {label}: {bc}")

    print("\n9b. Decisive Re=670, L=140h saturation experiment design (exact Type-I MC, B=30000)...")
    rng_dec = np.random.default_rng(2026)
    B_dec = 30000
    crit95 = 3.841458820694124
    x5_dec = Re_ws - 655.0
    ll4_l1_dec = ws4_fit["L1_exp"]["ll"]
    def _lrt_2s_vec(r1v, S1v, r2v, S2v):
        ll1 = np.where(r1v > 0, -r1v * np.log(S1v / np.maximum(r1v, 1)) - r1v, 0.0)
        ll2 = np.where(r2v > 0, -r2v * np.log(S2v / np.maximum(r2v, 1)) - r2v, 0.0)
        rt, St = r1v + r2v, S1v + S2v
        ll0 = np.where(rt > 0, -rt * np.log(St / np.maximum(rt, 1)) - rt, 0.0)
        return 2.0 * np.maximum((ll1 + ll2) - ll0, 0.0)
    def _lrt_5pt_brk(r2v, S2v):
        rm = np.column_stack([np.broadcast_to(r_4, (len(r2v), 4)), r2v])
        Sm = np.column_stack([np.broadcast_to(S_4, (len(r2v), 4)), S2v])
        ab = np.full(len(r2v), a1_4)
        bb = np.full(len(r2v), b1_4)
        for _ in range(10):
            et = np.clip(ab[:, None] + bb[:, None] * x5_dec[None, :], -5.0, 25.0)
            ww = Sm * np.exp(-et)
            g0 = np.sum(ww - rm, axis=1)
            g1 = np.sum((ww - rm) * x5_dec[None, :], axis=1)
            h00 = np.sum(ww, axis=1) + 1e-12
            h01 = np.sum(ww * x5_dec[None, :], axis=1)
            h11 = np.sum(ww * (x5_dec[None, :] ** 2), axis=1) + 1e-12
            det = h00 * h11 - h01 * h01
            ab += np.clip((h11 * g0 - h01 * g1) / det, -1.5, 1.5)
            bb += np.clip((-h01 * g0 + h00 * g1) / det, -0.05, 0.05)
        et = ab[:, None] + bb[:, None] * x5_dec[None, :]
        ll5 = np.sum(-rm * et - Sm * np.exp(-et), axis=1)
        ll2 = np.where(r2v > 0, -r2v * np.log(S2v / np.maximum(r2v, 1)) - r2v, 0.0)
        return 2.0 * np.maximum((ll4_l1_dec + ll2) - ll5, 0.0)

    Topt_brk, _, cpd_brk = optimal_truncation_time(float(tau_ws[-1]), t0=2000.0)
    Topt_l1, _, cpd_l1 = optimal_truncation_time(tau670_l1_4, t0=2000.0)
    Topt_l2, _, cpd_l2 = optimal_truncation_time(tau670_l2_4, t0=2000.0)
    decisive_670 = {
        "T_opt_H_break_50k": round(Topt_brk, 1), "cost_per_decay_H_break": round(cpd_brk, 1),
        "T_opt_H_L1_146k": round(Topt_l1, 1), "cost_per_decay_H_L1": round(cpd_l1, 1),
        "T_opt_H_L2_398k": round(Topt_l2, 1), "cost_per_decay_H_L2": round(cpd_l2, 1),
        "B_mc": B_dec, "designs": [],
    }
    for Ns2, T2 in [(75, 20000.0), (65, 25500.0), (110, 25500.0)]:
        dT2 = T2 - 2000.0
        u1 = rng_dec.exponential(float(tau_ws[-1]), size=(B_dec, 96))
        r1s, S1s = np.sum(u1 <= 13000.0, axis=1), np.sum(np.minimum(u1, 13000.0), axis=1)
        u2b = rng_dec.exponential(float(tau_ws[-1]), size=(B_dec, Ns2))
        r2b, S2b = np.sum(u2b <= dT2, axis=1), np.sum(np.minimum(u2b, dT2), axis=1)
        u21 = rng_dec.exponential(tau670_l1_4, size=(B_dec, Ns2))
        r21, S21 = np.sum(u21 <= dT2, axis=1), np.sum(np.minimum(u21, dT2), axis=1)
        u22 = rng_dec.exponential(tau670_l2_4, size=(B_dec, Ns2))
        r22, S22 = np.sum(u22 <= dT2, axis=1), np.sum(np.minimum(u22, dT2), axis=1)
        row_d = {
            "Ns": Ns2, "T": T2, "C_conv_time": Ns2 * T2,
            "E_r_if_H_L1": round(float(np.mean(r21)), 2),
            "E_r_if_H_break": round(float(np.mean(r2b)), 2),
            "alpha_2s_L140_vs_L110": round(float(np.mean(_lrt_2s_vec(r1s, S1s, r2b, S2b) >= crit95)), 4),
            "power_2s_if_H_L1": round(float(np.mean(_lrt_2s_vec(r1s, S1s, r21, S21) >= crit95)), 4),
            "power_2s_if_H_L2": round(float(np.mean(_lrt_2s_vec(r1s, S1s, r22, S22) >= crit95)), 4),
            "power_5pt_break_if_H_break": round(float(np.mean(_lrt_5pt_brk(r2b, S2b) >= crit95)), 4),
        }
        decisive_670["designs"].append(row_d)
        print(" ", row_d)

    out = {
        "wu_song_2026_dataset": {"Re": Re_ws.tolist(), "tau": tau_ws.tolist(), "r_used": r_ws.tolist()},
        "wu_song_2026_fits": ws_fit,
        "wu_song_2026_4pt_unbiased_fits": ws4_fit,
        "wu_song_2026_overdispersion_and_subsets": diag_od,
        "wu_song_2026_sensitivities": sens,
        "Re670_tension_analysis": tension_670,
        "Re670_L140_decisive_saturation_design": decisive_670,
        "gome_2020_positive_control": gome_fit,
        "fisher_and_llr_mc_verification": mc_check,
        "optimal_truncation_curve_L2_4pt": t_opt_curve,
        "ws26_4pt_power": ws4_power,
        "ws26_5pt_power": ws_power,
        "optimal_future_designs": opt_designs,
        "bootstrap_power_checks": boot_checks,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2))
    make_figure(ws_fit, ws4_fit, diag_od, gome_fit, opt_designs, t_opt_curve, Re_ws, tau_ws, r_ws)
    print(f"\nSaved {OUT_JSON} and fig_mle_discriminability.png")


if __name__ == "__main__":
    main()

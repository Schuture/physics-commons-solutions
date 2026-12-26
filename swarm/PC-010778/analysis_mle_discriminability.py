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
  submission/PC-010778/data/mle_results.json
  submission/PC-010778/fig_mle_discriminability.png
"""
import json
import math
from pathlib import Path
import numpy as np
from scipy.optimize import minimize, brentq
from scipy.stats import chi2, norm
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
        dof = max(n_pts - k, 1)
        pval = float(1.0 - chi2.cdf(dev, dof)) if n_pts > k else None
        aic = -2.0 * ll + 2.0 * k
        # Note: small-sample AICc over n_pts data points (and note effective N = sum r)
        aicc_pts = aic + 2.0 * k * (k + 1.0) / max(n_pts - k - 1.0, 1.0) if n_pts > k + 1 else float("inf")
        bic_pts = -2.0 * ll + k * math.log(n_pts)
        bic_r = -2.0 * ll + k * math.log(float(np.sum(r)))
        return {
            "params": [float(v) for v in best.x],
            "k": k, "ll": round(ll, 4), "ll_diff_from_sat": round(ll - ll_sat, 4),
            "deviance_G2": round(dev, 4), "dof": dof,
            "p_GoF": round(pval, 6) if pval is not None else None,
            "AIC": round(aic, 3), "AICc_npts": round(aicc_pts, 3),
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
    Rec0 = float(np.max(Re)) + 40.0
    out["L3_power_law"] = fit_one(
        lambda th: th[0] - th[1] * np.log(np.maximum(th[2] - Re, 1e-3)),
        [20.0, 3.0, Rec0], [(-10, 80), (0.1, 40.0), (float(np.max(Re)) + 1.0, float(np.max(Re)) + 1500.0)],
        n_starts=20
    )
    out["L4_log_quad"] = fit_one(
        lambda th: th[0] + th[1] * x + th[2] * (x ** 2),
        [a4, b4, c4], [(-5, 25), (0.001, 1.0), (-0.05, 0.05)]
    )
    out["L5_VFT"] = fit_one(
        lambda th: th[0] + th[1] / np.maximum(th[2] - Re, 1e-3),
        [1.0, 500.0, Rec0], [(-15, 20), (1.0, 1e5), (float(np.max(Re)) + 1.0, float(np.max(Re)) + 2000.0)],
        n_starts=20
    )

    # Profile likelihood for L4 curvature c using Fisher-information-scaled range
    x_mat = np.column_stack([np.ones_like(x), x, x ** 2])
    I_l4 = x_mat.T @ (x_mat * r[:, None])
    se_c = float(math.sqrt(max(np.linalg.inv(I_l4)[2, 2], 1e-18)))
    c_hat = out["L4_log_quad"]["params"][2]
    c_grid = np.linspace(c_hat - 4.5 * se_c, c_hat + 4.5 * se_c, 91)
    ll_c = []
    for cv in c_grid:
        def nll_ab(ab):
            return -loglik_eta(ab[0] + ab[1] * x + cv * (x ** 2), r, S)
        rr = minimize(nll_ab, [a1, b1], method="Nelder-Mead", options={"xatol": 1e-10, "fatol": 1e-11})
        ll_c.append(-float(rr.fun))
    ll_c = np.array(ll_c)
    ll_c_max = float(np.max(ll_c))
    ok_c = c_grid[2.0 * (ll_c_max - ll_c) <= 3.8414588]
    c_ci95 = [round(float(ok_c[0]), 6), round(float(ok_c[-1]), 6)] if len(ok_c) else [None, None]
    out["L4_curvature_profile"] = {
        "c_hat": round(c_hat, 6),
        "se_c_fisher": round(se_c, 6),
        "c_ci95_profile": c_ci95,
        "c_expected_under_L2_at_ref": round(0.5 * (out["L2_double_exp"]["params"][1] ** 2) *
                                           math.exp(out["L2_double_exp"]["params"][0]), 6),
        "LRT_L4_vs_L1": round(max(2.0 * (out["L4_log_quad"]["ll"] - out["L1_exp"]["ll"]), 0.0), 4),
        "p_L4_vs_L1": round(float(1.0 - chi2.cdf(max(2.0 * (out["L4_log_quad"]["ll"] - out["L1_exp"]["ll"]), 0.0), 1)), 5),
        "c_grid": [round(float(v), 6) for v in c_grid[::3]],
        "d2ll": [round(float(2.0 * (ll_c_max - v)), 4) for v in ll_c[::3]],
    }

    # Profile likelihood for L3 Re_c (does Re_c -> inf [simple exp] stay inside 95% CI?)
    Rec_grid = np.concatenate([np.linspace(np.max(Re) + 2, np.max(Re) + 60, 30),
                               np.linspace(np.max(Re) + 70, np.max(Re) + 1000, 30)])
    ll_rec = []
    for rc in Rec_grid:
        z = -np.log(rc - Re)
        def nll_ag(ag):
            return -loglik_eta(ag[0] + ag[1] * z, r, S)
        rr = minimize(nll_ag, [20.0, 3.0], method="Nelder-Mead", options={"xatol": 1e-10, "fatol": 1e-11})
        ll_rec.append(-float(rr.fun))
    ll_rec = np.array(ll_rec)
    ll_rec_max = max(float(np.max(ll_rec)), out["L1_exp"]["ll"])
    ok_rc = Rec_grid[2.0 * (ll_rec_max - ll_rec) <= 3.8414588]
    out["L3_Rec_profile"] = {
        "Rec_ci95_lo": round(float(ok_rc[0]), 1) if len(ok_rc) else None,
        "Rec_ci95_hi": "inf" if (len(ok_rc) and ok_rc[-1] >= np.max(Re) + 950) else (round(float(ok_rc[-1]), 1) if len(ok_rc) else None),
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
    """Exact KL divergence D_KL(L2 || L1*) and best-fit L1 params (a1*, b1*) under expected counts."""
    eta2 = np.exp(a2 + b2 * (Re_design - Re_ref))
    x = Re_design - Re_ref
    def kl(ab):
        eta1 = ab[0] + ab[1] * x
        d = eta1 - eta2
        d = np.clip(d, -10.0, 10.0)
        return float(np.sum(r_exp * (d + np.exp(-d) - 1.0)))
    b1_0, a1_0 = np.polyfit(x, eta2, 1, w=np.sqrt(np.maximum(r_exp, 1e-9)))
    res = minimize(kl, [a1_0, b1_0], method="BFGS")
    eta1 = res.x[0] + res.x[1] * x
    # Also exact variance of LLR against fixed projection L1*
    return float(res.fun), res.x, eta1, eta2


def optimal_budget_allocation(Re_grid, a2, b2, t0=2000.0, Re_ref=655.0,
                              cost_mode="conv_time", fixed_existing=None):
    """Find optimal allocation of total DNS cost C_tot among Re_grid points
    to maximize E[Delta_ell(L2 vs L1*)] per unit cost (using optimal T*(Re) at each Re).

    cost_mode:
      'conv_time': cost per unit E[r] = T*(Re) / p*(Re)
      'grid_scaled': also multiplies by L_sat(Re)^2 ~ (110 + 1.8*(Re-655))^2 (rough box-area scaling!)
    """
    tau_g = np.exp(np.exp(a2 + b2 * (Re_grid - Re_ref)))
    cost_per_r = np.zeros_like(Re_grid)
    T_opt = np.zeros_like(Re_grid)
    p_opt = np.zeros_like(Re_grid)
    for i, tv in enumerate(tau_g):
        Ts, ps, cr = optimal_truncation_time(tv, t0=t0)
        T_opt[i], p_opt[i], cost_per_r[i] = Ts, ps, cr
        if cost_mode == "grid_scaled":
            # Wu & Song 2026: L_eq ~ 150 at 660, 220 at 720 -> dL/dRe ~ 1.17; capped L_sat >= 110
            scale = max(1.0, (110.0 + 1.2 * (Re_grid[i] - 660.0)) / 110.0) ** 2
            cost_per_r[i] *= scale

    # Optimize weights self-consistently!
    x = Re_grid - Re_ref
    X = np.column_stack([np.ones_like(x), x, x ** 2])

    def opt_w_for_budget(C_add):
        ww = np.ones(len(Re_grid)) / len(Re_grid)
        if fixed_existing is None:
            for _ in range(400):
                M = X.T @ (X * (ww / cost_per_r)[:, None]) + 1e-18 * np.eye(3)
                Minv = np.linalg.inv(M)
                v = Minv[:, 2]
                grad_i = ((X @ v) ** 2) / cost_per_r
                ww = ww * grad_i / np.sum(ww * grad_i)
        else:
            Re_ex, r_ex = fixed_existing
            x_ex = Re_ex - Re_ref
            X_ex = np.column_stack([np.ones_like(x_ex), x_ex, x_ex ** 2])
            I_ex = X_ex.T @ (X_ex * r_ex[:, None])
            for it in range(500):
                M = I_ex + max(C_add, 1.0) * (X.T @ (X * (ww / cost_per_r)[:, None]))
                Minv = np.linalg.inv(M)
                v = Minv[:, 2]
                g = ((X @ v) ** 2) / cost_per_r
                j_best = int(np.argmax(g))
                step = 2.0 / (it + 3.0)
                ww = (1.0 - step) * ww
                ww[j_best] += step
        ww = np.where(ww < 1e-3, 0.0, ww)
        return ww / np.sum(ww)

    def kl_at_C(C_tot, w_vec):
        r_add = C_tot * w_vec / cost_per_r
        if fixed_existing is not None:
            Re_all = np.concatenate([fixed_existing[0], Re_grid])
            r_all = np.concatenate([fixed_existing[1], r_add])
        else:
            Re_all, r_all = Re_grid, r_add
        kl_val, _, _, _ = kl_projection_L1_given_L2(Re_all, r_all, a2, b2, Re_ref)
        return 2.0 * kl_val

    lam_80_2s = (norm.ppf(0.975) + norm.ppf(0.80)) ** 2   # 7.8489
    lam_90_2s = (norm.ppf(0.975) + norm.ppf(0.90)) ** 2   # 10.5074
    lam_80_1s = (norm.ppf(0.95) + norm.ppf(0.80)) ** 2    # 6.1826
    lam_vuong_80 = 4.0 * lam_80_2s                        # 31.3955

    # Exact Fisher Wald cost for quadratic curvature c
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

    def solve_C_selfconsistent(fn, target):
        if fixed_existing is None:
            w_opt = opt_w_for_budget(1.0)
            if fn(0.0, w_opt) >= target:
                return 0.0, w_opt
            hi = 1e6
            while fn(hi, w_opt) < target and hi < 1e14:
                hi *= 3.0
            if hi >= 1e14:
                return float("inf"), w_opt
            return float(brentq(lambda C: fn(C, w_opt) - target, 0.0, hi)), w_opt
        # Fixed-point iteration: solve C given w, then re-optimize w at solved C!
        w_cur = opt_w_for_budget(1e6)
        if fn(0.0, w_cur) >= target:
            return 0.0, w_cur
        C_cur = 1e6
        for _ in range(5):
            hi = max(C_cur * 4.0, 1e6)
            while fn(hi, w_cur) < target and hi < 1e14:
                hi *= 3.0
            if hi >= 1e14:
                return float("inf"), w_cur
            C_new = float(brentq(lambda C: fn(C, w_cur) - target, 0.0, hi))
            w_cur = opt_w_for_budget(C_new)
            if abs(C_new - C_cur) / max(C_new, 1.0) < 1e-4:
                C_cur = C_new
                break
            C_cur = C_new
        # Final exact root at converged w_cur
        hi = max(C_cur * 3.0, 1e6)
        while fn(hi, w_cur) < target and hi < 1e14:
            hi *= 3.0
        C_cur = float(brentq(lambda C: fn(C, w_cur) - target, 0.0, hi))
        return C_cur, w_cur

    C_80_2s, w = solve_C_selfconsistent(kl_at_C, lam_80_2s)
    C_90_2s, _ = solve_C_selfconsistent(kl_at_C, lam_90_2s)
    C_80_1s, _ = solve_C_selfconsistent(kl_at_C, lam_80_1s)
    C_vuong_80, w_vuong = solve_C_selfconsistent(kl_at_C, lam_vuong_80)
    C_wald_80, _ = solve_C_selfconsistent(wald_z2_at_C, lam_80_2s)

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

    def fast_llr_batch(tau_gen, B_n):
        # Generate exact sufficient stats (r_j, S_j) for all B_n replicates and all j
        # Exact draw: E_{b,j,i} ~ Exp(tau_gen[j]), sum I(E<=dT) and sum min(E,dT)
        # Note: loop over j (small, 3-6 points) so memory is tiny
        r_mat = np.zeros((B_n, len(Re_pts)))
        S_mat = np.zeros((B_n, len(Re_pts)))
        for j in range(len(Re_pts)):
            nj = int(Ns_pts[j])
            # Draw in chunks of 2000 to stay light on RAM
            for s in range(0, B_n, 2000):
                e = min(s + 2000, B_n)
                u = rng.exponential(tau_gen[j], size=(e - s, nj))
                r_mat[s:e, j] = np.sum(u <= dT[j], axis=1)
                S_mat[s:e, j] = np.sum(np.minimum(u, dT[j]), axis=1)
        # Fast fixed-parameter LLR (tau2 vs tau1) + Gauss-Newton fitted LRT
        eta_diff = eta1_star - eta2_true
        inv_diff = np.exp(-eta1_star) - np.exp(-eta2_true)
        llr_fixed = np.sum(r_mat * eta_diff[None, :] + S_mat * inv_diff[None, :], axis=1)
        # Also fit 2-param L1 (a1, b1) and L2 (a2, b2) via 5 Newton steps (exact Fisher scoring / NR)!
        # Under L1: eta = a + b x, score = sum (S e^{-eta} - r) [1, x], H = sum S e^{-eta} [1,x][1,x]^T
        def fit_l1_batch():
            a = np.full(B_n, ab1_star[0])
            b = np.full(B_n, ab1_star[1])
            for _ in range(7):
                eta = np.clip(a[:, None] + b[:, None] * x[None, :], -5.0, 25.0)
                w = S_mat * np.exp(-eta)
                g0 = np.sum(w - r_mat, axis=1)
                g1 = np.sum((w - r_mat) * x[None, :], axis=1)
                h00 = np.sum(w, axis=1) + 1e-12
                h01 = np.sum(w * x[None, :], axis=1)
                h11 = np.sum(w * (x[None, :] ** 2), axis=1) + 1e-12
                det = h00 * h11 - h01 * h01
                da = (h11 * g0 - h01 * g1) / det
                db = (-h01 * g0 + h00 * g1) / det
                a -= np.clip(da, -2.0, 2.0)
                b -= np.clip(db, -0.1, 0.1)
            eta = np.clip(a[:, None] + b[:, None] * x[None, :], -5.0, 25.0)
            return np.sum(-r_mat * eta - S_mat * np.exp(-eta), axis=1)

        def fit_l2_batch():
            a = np.full(B_n, a2)
            b = np.full(B_n, b2)
            for _ in range(8):
                z = np.clip(a[:, None] + b[:, None] * x[None, :], -4.0, 4.0)
                eta = np.exp(z)
                w = S_mat * np.exp(-eta)
                res = w - r_mat  # d ell / d eta = res
                # d ell / d z = res * eta; d2 ell / dz2 = -w * eta^2 + res * eta (use Gauss-Newton / Fisher: w*eta^2)
                g0 = np.sum(res * eta, axis=1)
                g1 = np.sum(res * eta * x[None, :], axis=1)
                fw = np.maximum(w * (eta ** 2), 1e-12)
                h00 = np.sum(fw, axis=1)
                h01 = np.sum(fw * x[None, :], axis=1)
                h11 = np.sum(fw * (x[None, :] ** 2), axis=1)
                det = np.maximum(h00 * h11 - h01 * h01, 1e-18)
                da = (h11 * g0 - h01 * g1) / det
                db = (-h01 * g0 + h00 * g1) / det
                a += np.clip(da, -0.5, 0.5)
                b += np.clip(db, -0.02, 0.02)
                # wait: sign check! d(ell)/d(eta) = -r + S e^{-eta} = res, so Newton adds +H^{-1} g!
            z = np.clip(a[:, None] + b[:, None] * x[None, :], -4.0, 4.0)
            eta = np.exp(z)
            return np.sum(-r_mat * eta - S_mat * np.exp(-eta), axis=1)

        ll1 = fit_l1_batch()
        ll2 = fit_l2_batch()
        return llr_fixed, ll2 - ll1

    # Actually fix sign in fit_l1_batch (d ell/d eta = w - r, d2 ell/d eta2 = -w -> step is +H^{-1} g!)
    # Re-implement cleanly below for zero bugs:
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


def make_figure(ws_fit, gome_fit, opt_designs, t_opt_curve, Re_ws, tau_ws, r_ws):
    fig, axes = plt.subplots(2, 2, figsize=(12.5, 9.5))

    # Panel (a): Wu & Song (2026) Fig 4(b) + fitted L1, L2, L3, L4 extrapolations
    ax = axes[0, 0]
    Re_g = np.linspace(625, 705, 200)
    x_g = Re_g - 655.0
    p_lo = [p["ci95_lo"] for p in DATA["wu_song_2026_fig4b"]["points"]]
    p_hi = [p["ci95_hi"] for p in DATA["wu_song_2026_fig4b"]["points"]]
    ax.errorbar(Re_ws, tau_ws, yerr=[tau_ws - p_lo, p_hi - tau_ws], fmt="ko", ms=6, capsize=3, zorder=5, label="Wu & Song (2026) Fig. 4(b)")
    th1 = ws_fit["L1_exp"]["params"]
    th2 = ws_fit["L2_double_exp"]["params"]
    th3 = ws_fit["L3_power_law"]["params"]
    th4 = ws_fit["L4_log_quad"]["params"]
    ax.semilogy(Re_g, np.exp(th1[0] + th1[1] * x_g), "-", lw=1.7, label=f"L1 Exp (AIC={ws_fit['L1_exp']['AIC']:.1f})")
    ax.semilogy(Re_g, np.exp(np.exp(th2[0] + th2[1] * x_g)), "--", lw=1.7, label=f"L2 Double-exp (AIC={ws_fit['L2_double_exp']['AIC']:.1f})")
    ax.semilogy(Re_g, np.exp(th3[0] - th3[1] * np.log(np.maximum(th3[2] - Re_g, 0.5))), ":", lw=1.8, label=f"L3 Power-law (AIC={ws_fit['L3_power_law']['AIC']:.1f})")
    ax.semilogy(Re_g, np.exp(th4[0] + th4[1] * x_g + th4[2] * x_g**2), "-.", lw=1.5, label=f"L4 Log-quad (c={th4[2]:+.4f})")
    ax.set_ylim(1e2, 5e7)
    ax.set_xlim(625, 705)
    ax.set_xlabel("$Re$")
    ax.set_ylabel("Mean lifetime $\\tau(Re)$ ($h/U_c$)")
    ax.set_title("(a) WS26 Fig. 4(b): $Re=670$ ($L=110$) bends fit concave")
    ax.legend(fontsize=7.3, loc="upper left")
    ax.grid(True, which="both", alpha=0.25)

    # Panel (b): Profile likelihood for log-quadratic curvature c (WS26 5-pt vs 4-pt excl 670)
    ax = axes[0, 1]
    cw = np.array(ws_fit["L4_curvature_profile"]["c_grid"])
    dw = np.array(ws_fit["L4_curvature_profile"]["d2ll"])
    ax.plot(cw * 1e3, dw, "b-o", ms=3.5, lw=1.6, label="WS26 all 5 pts ($Re=630$–$670$)")
    ax.axvline(0.0, color="k", ls="-", lw=1.0, label="L1 Simple exp ($c=0$)")
    c_l2 = ws_fit["L4_curvature_profile"]["c_expected_under_L2_at_ref"]
    ax.axvline(c_l2 * 1e3, color="r", ls="--", lw=1.5, label=f"L2 Double-exp ($c={c_l2*1e3:.2f}\\times 10^{{-3}}$)")
    ax.axhline(3.841, color="gray", ls=":", lw=1.2, label="95% profile CI ($\\Delta 2\\ell=3.84$)")
    ax.set_xlabel("Log-quadratic curvature $c \\times 10^3$ ($\\mathrm{Re}^{-2}$)")
    ax.set_ylabel("$2(\\ell_{\\max} - \\ell(c))$")
    ax.set_ylim(0, 15)
    ax.set_title("(b) Curvature profile: $Re=670$ ($L=110$) bends $c<0$")
    ax.legend(fontsize=7.3, loc="upper right")
    ax.grid(True, alpha=0.25)

    # Panel (c): Exact optimal truncation time T*(Re) and cost per decay
    ax = axes[1, 0]
    Res = np.array([z["Re"] for z in t_opt_curve])
    Ts = np.array([z["T_opt"] for z in t_opt_curve])
    taus = np.array([z["tau_L2"] for z in t_opt_curve])
    costs = np.array([z["cost_per_decay"] for z in t_opt_curve])
    ax.semilogy(Res, taus, "k--", lw=1.4, label="Predicted $\\tau_{L2}(Re)$")
    ax.semilogy(Res, Ts, "b-o", ms=5, lw=1.7, label="Optimal $T^*(Re)$ ($t_0=2000$)")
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
    for Re_max in [670.0, 690.0, 710.0, 730.0, 750.0, 780.0]:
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

    out = {
        "wu_song_2026_dataset": {"Re": Re_ws.tolist(), "tau": tau_ws.tolist(), "r_used": r_ws.tolist()},
        "wu_song_2026_fits": ws_fit,
        "wu_song_2026_4pt_unbiased_fits": ws4_fit,
        "wu_song_2026_sensitivities": sens,
        "Re670_tension_analysis": tension_670,
        "gome_2020_positive_control": gome_fit,
        "fisher_and_llr_mc_verification": mc_check,
        "optimal_truncation_curve_L2_4pt": t_opt_curve,
        "ws26_4pt_power": ws4_power,
        "ws26_5pt_power": ws_power,
        "optimal_future_designs": opt_designs,
        "bootstrap_power_checks": boot_checks,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2))
    make_figure(ws_fit, gome_fit, opt_designs, t_opt_curve, Re_ws, tau_ws, r_ws)
    print(f"\nSaved {OUT_JSON} and fig_mle_discriminability.png")


if __name__ == "__main__":
    main()

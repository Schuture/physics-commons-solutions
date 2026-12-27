#!/usr/bin/env python3
"""
02_diiid_reanalysis.py
Rigorous statistical reanalysis of the DIII-D NT dataset (Paz-Soldan 2024 NF 64, 094002;
nfad69a4supp1.xlsx, 305 rows / 283 valid tauth / 260 f_GW <= 1).

Outputs compact JSON and CSV tables to ./data/ (relative to this script).
"""
import os
import json
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
from scipy import stats, optimize
from scipy.stats import gaussian_kde
from sklearn.model_selection import KFold, GroupKFold
from sklearn.linear_model import Ridge, Lasso

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, "data")

# IPB98(y,2) exponents (ITER Physics Basis 1999 NF 39, 2175)
IPB98 = dict(C=0.0562, ip=0.93, bt=0.15, ne=0.41, P=-0.69, R=1.97, kappa_a=0.78, eps=0.58, M=0.19)
# ITER97-L exponents (cited in Marinoni 2026 NF 66, 106004)
ITER97L_ENG = dict(ip=0.96, bt=0.03, ne=0.40, P=-0.73)


def wls_fit(X, y, w=None):
    if w is None:
        w = np.ones(len(y))
    sw = np.sqrt(w)
    Xw = X * sw[:, None]
    yw = y * sw
    beta, *_ = np.linalg.lstsq(Xw, yw, rcond=None)
    resid = y - X @ beta
    # Weighted R^2 (consistent with sklearn r2_score(..., sample_weight=w))
    ybar = np.sum(w * y) / np.sum(w)
    ss_res = np.sum(w * resid**2)
    ss_tot = np.sum(w * (y - ybar)**2)
    r2_w = 1.0 - ss_res / ss_tot
    r2_u = 1.0 - np.sum(resid**2) / np.sum((y - y.mean())**2)
    rmse = np.sqrt(np.mean(resid**2))
    # Unbiased residual variance
    dof = max(1, len(y) - X.shape[1])
    s2 = np.sum(w * resid**2) / (np.sum(w) * dof / len(y))
    XtWX_inv = np.linalg.pinv(Xw.T @ Xw)
    cov_ols = s2 * XtWX_inv * (np.sum(w) / len(y))
    # Actually standard WLS sandwich: (X'WX)^-1 (sum w_i^2 e_i^2 x_i x_i') (X'WX)^-1
    meat_hc = (X * (w * resid)[:, None]).T @ (X * (w * resid)[:, None])
    cov_hc = XtWX_inv @ meat_hc @ XtWX_inv
    return beta, resid, r2_w, r2_u, rmse, cov_ols, cov_hc, XtWX_inv


def cluster_robust_cov(X, resid, groups, w=None):
    """CR1 shot-clustered sandwich covariance matrix."""
    n, k = X.shape
    if w is None:
        w = np.ones(n)
    Xw = X * np.sqrt(w)[:, None]
    bread = np.linalg.pinv(Xw.T @ Xw)
    ug = np.unique(groups)
    G = len(ug)
    meat = np.zeros((k, k))
    for g in ug:
        m = (groups == g)
        s = (X[m] * (w[m] * resid[m])[:, None]).sum(axis=0)
        meat += np.outer(s, s)
    # Small-sample CR1 correction
    dfc = (G / max(1, G - 1)) * ((n - 1) / max(1, n - k))
    return dfc * (bread @ meat @ bread)


def compute_vif(X_no_const, names):
    """VIF and condition number on standardized predictors."""
    Z = (X_no_const - X_no_const.mean(axis=0)) / X_no_const.std(axis=0)
    corr = np.corrcoef(Z, rowvar=False)
    inv_corr = np.linalg.pinv(corr)
    vifs = np.diag(inv_corr)
    evals = np.linalg.eigvalsh(corr)
    cond = float(np.sqrt(max(evals) / max(min(evals), 1e-15)))
    return pd.DataFrame({"variable": names, "VIF": vifs}), corr, evals, cond


def kde_weights(X_feat, bw="scott", power=1.0, clip_q=None):
    """Inverse KDE sampling weights matching Lunia et al. (2025) / Logan et al. (2020)."""
    Z = (X_feat - X_feat.mean(axis=0)) / X_feat.std(axis=0)
    kde = gaussian_kde(Z.T, bw_method=bw)
    dens = kde(Z.T)
    w = (1.0 / np.maximum(dens, 1e-12))**power
    if clip_q is not None:
        lo, hi = np.quantile(w, clip_q)
        w = np.clip(w, lo, hi)
    w = w / w.mean()
    return w


def bootstrap_wls(X, y, w, groups, frac=0.5, N=5000, cluster=False, seed=42):
    rng = np.random.default_rng(seed)
    n, k = X.shape
    betas = np.zeros((N, k))
    if cluster:
        ug = np.unique(groups)
        G = len(ug)
        idx_map = {g: np.where(groups == g)[0] for g in ug}
        m_draw = G if frac >= 1.0 else max(10, int(round(frac * G)))
        replace = (frac >= 1.0)
        for i in range(N):
            chosen = rng.choice(ug, size=m_draw, replace=replace)
            ii = np.concatenate([idx_map[g] for g in chosen])
            sw = np.sqrt(w[ii])
            betas[i], *_ = np.linalg.lstsq(X[ii] * sw[:, None], y[ii] * sw, rcond=None)
    else:
        m_draw = n if frac >= 1.0 else max(10, int(round(frac * n)))
        replace = (frac >= 1.0)
        for i in range(N):
            ii = rng.choice(n, size=m_draw, replace=replace)
            sw = np.sqrt(w[ii])
            betas[i], *_ = np.linalg.lstsq(X[ii] * sw[:, None], y[ii] * sw, rcond=None)
    return betas


def shot_grouped_cv(X, y, groups, w=None, n_splits=10, seeds=(0, 1, 2, 3, 4), model="ols", alpha=0.0):
    """Compare shot-grouped CV (no leakage) vs naive row-level CV."""
    rmses_grp, r2s_grp = [], []
    rmses_row, r2s_row = [], []
    ug = np.unique(groups)
    for sd in seeds:
        rng = np.random.default_rng(sd)
        # Grouped folds via shuffled unique shots
        perm = rng.permutation(ug)
        folds_g = np.array_split(perm, n_splits)
        yhat_g = np.zeros(len(y))
        for fg in folds_g:
            te = np.isin(groups, fg)
            tr = ~te
            if model == "ols":
                wt = np.ones(tr.sum()) if w is None else w[tr]
                b, *_ = wls_fit(X[tr], y[tr], wt)
                yhat_g[te] = X[te] @ b
            elif model == "ridge":
                mu = X[tr, 1:].mean(axis=0); s = X[tr, 1:].std(axis=0)
                Ztr = (X[tr, 1:] - mu) / s; Zte = (X[te, 1:] - mu) / s
                m = Ridge(alpha=alpha).fit(Ztr, y[tr] - y[tr].mean())
                yhat_g[te] = y[tr].mean() + m.predict(Zte)
            elif model == "lasso":
                mu = X[tr, 1:].mean(axis=0); s = X[tr, 1:].std(axis=0)
                Ztr = (X[tr, 1:] - mu) / s; Zte = (X[te, 1:] - mu) / s
                m = Lasso(alpha=alpha, max_iter=20000).fit(Ztr, y[tr] - y[tr].mean())
                yhat_g[te] = y[tr].mean() + m.predict(Zte)
        rmses_grp.append(np.sqrt(np.mean((y - yhat_g)**2)))
        r2s_grp.append(1.0 - np.sum((y - yhat_g)**2) / np.sum((y - y.mean())**2))

        # Naive row-level KFold (shows leakage bias!)
        kf = KFold(n_splits=n_splits, shuffle=True, random_state=sd)
        yhat_r = np.zeros(len(y))
        for tr, te in kf.split(X):
            if model == "ols":
                wt = np.ones(len(tr)) if w is None else w[tr]
                b, *_ = wls_fit(X[tr], y[tr], wt)
                yhat_r[te] = X[te] @ b
            elif model == "ridge":
                mu = X[tr, 1:].mean(axis=0); s = X[tr, 1:].std(axis=0)
                Ztr = (X[tr, 1:] - mu) / s; Zte = (X[te, 1:] - mu) / s
                m = Ridge(alpha=alpha).fit(Ztr, y[tr] - y[tr].mean())
                yhat_r[te] = y[tr].mean() + m.predict(Zte)
            elif model == "lasso":
                mu = X[tr, 1:].mean(axis=0); s = X[tr, 1:].std(axis=0)
                Ztr = (X[tr, 1:] - mu) / s; Zte = (X[te, 1:] - mu) / s
                m = Lasso(alpha=alpha, max_iter=20000).fit(Ztr, y[tr] - y[tr].mean())
                yhat_r[te] = y[tr].mean() + m.predict(Zte)
        rmses_row.append(np.sqrt(np.mean((y - yhat_r)**2)))
        r2s_row.append(1.0 - np.sum((y - yhat_r)**2) / np.sum((y - y.mean())**2))
    return dict(grp_rmse=float(np.mean(rmses_grp)), grp_rmse_sd=float(np.std(rmses_grp)),
                grp_r2=float(np.mean(r2s_grp)),
                row_rmse=float(np.mean(rmses_row)), row_r2=float(np.mean(r2s_row)))


def bayesian_hierarchical_gibbs(X, y, groups, n_chains=4, n_warmup=1500, n_samples=5000,
                                 prior_sd=10.0, seed=123):
    """
    Conjugate hierarchical Bayesian linear model with shot random intercepts:
      y_i = X_i @ beta + u_{shot(i)} + eps_i
      eps_i ~ N(0, sigma_e^2),   u_g ~ N(0, sigma_u^2)
      beta  ~ N(0, diag([100^2, prior_sd^2, ...]))
      sigma_e^2 ~ Inv-Gamma(a0=2, b0=0.05)
      sigma_u^2 ~ Inv-Gamma(a0=2, b0=0.02)
    Exact blocked Gibbs sampler + split-Rhat and bulk ESS diagnostics!
    """
    n, p = X.shape
    ug, g_idx = np.unique(groups, return_inverse=True)
    G = len(ug)
    g_counts = np.bincount(g_idx)
    g_members = [np.where(g_idx == g)[0] for g in range(G)]

    prior_prec = np.diag(np.array([1.0 / 100.0**2] + [1.0 / prior_sd**2] * (p - 1)))
    XtX = X.T @ X
    a_e, b_e = 2.0, 0.05
    a_u, b_u = 2.0, 0.02

    all_beta = np.zeros((n_chains, n_samples, p))
    all_se = np.zeros((n_chains, n_samples))
    all_su = np.zeros((n_chains, n_samples))
    all_icc = np.zeros((n_chains, n_samples))

    for ch in range(n_chains):
        rng = np.random.default_rng(seed + ch * 1009)
        beta = np.linalg.lstsq(X, y, rcond=None)[0] + rng.normal(0, 0.05, p)
        u = np.zeros(G)
        sig2_e = float(np.var(y - X @ beta)) * 0.7
        sig2_u = float(np.var(y - X @ beta)) * 0.3
        for it in range(n_warmup + n_samples):
            # 1. Sample beta | u, sig2_e, y
            P_b = prior_prec + XtX / sig2_e
            L = np.linalg.cholesky(P_b)
            rhs = (X.T @ (y - u[g_idx])) / sig2_e
            mu_b = np.linalg.solve(L.T, np.linalg.solve(L, rhs))
            z = rng.standard_normal(p)
            beta = mu_b + np.linalg.solve(L.T, z)
            # 2. Sample u_g | beta, sig2_e, sig2_u, y
            r = y - X @ beta
            r_sum = np.bincount(g_idx, weights=r, minlength=G)
            prec_u = g_counts / sig2_e + 1.0 / sig2_u
            var_u = 1.0 / prec_u
            mu_u = var_u * (r_sum / sig2_e)
            u = mu_u + np.sqrt(var_u) * rng.standard_normal(G)
            # 3. Sample sig2_e
            eps = r - u[g_idx]
            sig2_e = 1.0 / rng.gamma(a_e + 0.5 * n, 1.0 / (b_e + 0.5 * np.dot(eps, eps)))
            # 4. Sample sig2_u
            sig2_u = 1.0 / rng.gamma(a_u + 0.5 * G, 1.0 / (b_u + 0.5 * np.dot(u, u)))
            if it >= n_warmup:
                j = it - n_warmup
                all_beta[ch, j] = beta
                all_se[ch, j] = np.sqrt(sig2_e)
                all_su[ch, j] = np.sqrt(sig2_u)
                all_icc[ch, j] = sig2_u / (sig2_u + sig2_e)

    def split_rhat(chains_2d):
        m, nn = chains_2d.shape
        h = nn // 2
        sp = np.vstack([chains_2d[:, :h], chains_2d[:, h:2*h]])
        means = sp.mean(axis=1)
        vars_ = sp.var(axis=1, ddof=1)
        W = vars_.mean()
        B = h * means.var(ddof=1)
        var_hat = (h - 1.0) / h * W + B / h
        return float(np.sqrt(var_hat / max(W, 1e-18)))

    def ess_approx(chains_2d):
        # Geyer initial monotone sequence approximation on averaged chain ACF
        m, nn = chains_2d.shape
        acfs = []
        for c in range(m):
            x = chains_2d[c] - chains_2d[c].mean()
            v = np.dot(x, x)
            if v < 1e-18: return float(m * nn)
            f = np.fft.rfft(x, n=2*nn)
            ac = np.fft.irfft(f * np.conj(f))[:50] / v
            acfs.append(ac)
        ac_m = np.mean(acfs, axis=0)
        tau = 1.0
        for k in range(1, 48, 2):
            pair = ac_m[k] + ac_m[k+1]
            if pair <= 0: break
            tau += 2.0 * pair
        return float(m * nn / max(tau, 1.0))

    rhats = [split_rhat(all_beta[:, :, j]) for j in range(p)] + [split_rhat(all_se), split_rhat(all_su)]
    esses = [ess_approx(all_beta[:, :, j]) for j in range(p)] + [ess_approx(all_se), ess_approx(all_su)]
    flat_b = all_beta.reshape(-1, p)
    return dict(
        mean=flat_b.mean(axis=0),
        sd=flat_b.std(axis=0),
        q025=np.quantile(flat_b, 0.025, axis=0),
        q975=np.quantile(flat_b, 0.975, axis=0),
        sig_e_mean=float(all_se.mean()),
        sig_u_mean=float(all_su.mean()),
        icc_mean=float(all_icc.mean()),
        icc_q025=float(np.quantile(all_icc, 0.025)),
        icc_q975=float(np.quantile(all_icc, 0.975)),
        max_rhat=float(max(rhats)),
        min_ess=float(min(esses)),
        n_total_draws=int(n_chains * n_samples),
        flat_beta=flat_b,
    )


def connor_taylor_transform(alpha_I, alpha_B, alpha_n, alpha_P, cov4=None, names=("I","B","n","P")):
    """
    Convert engineering exponents tau ~ I^aI B^aB n^an P^aP R^aR kappa^ak eps^ae
    to dimensionless B*tau ~ rho*^{x_r} nu*^{x_n} beta^{x_b} q^{x_q}
    using Marinoni 2026 / Luce-Petty-Cordey 2008 relations:
      q ~ B a eps / I,  beta ~ n T / B^2,  rho* ~ T^{1/2}/(B a),  nu* ~ eps^{-5/2} n q a / T^2
    and tau ~ W/P ~ n T R^3 kappa eps^2 / P  ==>  P ~ n T R^3 kappa eps^2 / tau.
    Substituting P in tau = C I^aI B^aB n^an P^aP gives:
      tau^(1+aP) ~ I^aI B^aB n^(an+aP) T^aP ...
    Inverting for (x_r, x_n, x_b, x_q) and Kadomtsev residual r_K:
      Let p = 1 + aP. Then in B*tau ~ B^(1+aB/p) I^(aI/p) n^((an+aP)/p) T^(aP/p)
      Match exponents of (B, I, n, T) to rho*^xr * nu*^xn * beta^xb * q^xq:
        T:  0.5*xr - 2*xn + xb       = aP / p
        n:  xn + xb                  = (an + aP) / p
        I:  -xq + xn                 = aI / p
        B:  -xr + xb + xq            = 1 + aB / p   (wait: check q^1 * nu*^0 -> B^(+1), nu* has q so B^(+1)!)
      Verify exact matrix!
      B*tau ~ rho*^xr * nu*^xn * beta^xb * q^xq
        rho* = T^(1/2) B^(-1) a^(-1)
        nu*  = T^(-2)  n^(+1) B^(+1) I^(-1) a^(+2) eps^(-3/2)
        beta = T^(+1)  n^(+1) B^(-2)
        q    =         B^(+1) I^(-1) a^(+1) eps^(+1)
      Wait: B*tau = (n T R^3 kappa eps^2)^aP / P^aP * ... ->
        tau = P^aP * I^aI * B^aB * n^an * R^aR * eps^ae * kappa^ak
        With P = n T a^3 eps^(-1) kappa / tau  =>  tau^(1+aP) = I^aI B^aB n^(an+aP) T^aP a^(3aP+aR) eps^(-aP+ae-aR) kappa^(aP+ak)
        Multiply by B^(1+aP): (B*tau)^(1+aP) = B^(1+aP+aB) I^aI n^(an+aP) T^aP a^(...) eps^(...)
        Match log exponents of (B, I, n, T):
          [ -1   1  -2   1 ] [ xr ]   [ (1 + aP + aB) / p ]
          [  0  -1   0  -1 ] [ xn ] = [ aI / p            ]
          [  0   1   1   0 ] [ xb ]   [ (an + aP) / p     ]
          [ 0.5 -2   1   0 ] [ xq ]   [ aP / p            ]
        Kadomtsev constraint on a-exponent (dimensionless B*tau ~ a^0 at fixed rho*,nu*,beta,q):
          a_implied = -xr + 2*xn + xq
          a_data    = (aR + 3*aP) / p    (check! R = a/eps, so R^aR = a^aR eps^-aR)
          Actually let's solve directly for (xr, xn, xb, xq) AND check exact IPB98(y,2) reproduction:
          IPB98(y,2): (aI=0.93, aB=0.15, an=0.41, aP=-0.69, aR=1.97, ak=0.78, ae=0.58)
          MUST yield: BT*tau ~ rho*^-2.69 * nu*^-0.08 * beta^-0.90 * q^-3.0  (quoted verbatim in Marinoni 2026!)
    """
    A = np.array([
        [-1.0,  1.0, -2.0,  1.0],  # B
        [ 0.0, -1.0,  0.0, -1.0],  # I
        [ 0.0,  1.0,  1.0,  0.0],  # n
        [ 0.5, -2.0,  1.0,  0.0],  # T
    ])
    Ainv = np.linalg.inv(A)

    def f_map(a_vec):
        aI, aB, an, aP = a_vec
        p = 1.0 + aP
        rhs = np.array([(1.0 + aP + aB) / p, aI / p, (an + aP) / p, aP / p])
        return Ainv @ rhs

    x0 = f_map([alpha_I, alpha_B, alpha_n, alpha_P])
    # Finite-difference Jacobian for uncertainty propagation
    if cov4 is not None:
        eps_fd = 1e-6
        J = np.zeros((4, 4))
        base = np.array([alpha_I, alpha_B, alpha_n, alpha_P])
        for j in range(4):
            dp = np.zeros(4); dp[j] = eps_fd
            J[:, j] = (f_map(base + dp) - f_map(base - dp)) / (2.0 * eps_fd)
        cov_x = J @ cov4 @ J.T
        sd_x = np.sqrt(np.diag(cov_x))
    else:
        sd_x = np.full(4, np.nan)
        cov_x = None
    # Kadomtsev constraint: exponent of a in B*tau when IPB98 R, eps exponents are borrowed!
    p = 1.0 + alpha_P
    # Check: tau ~ a^(aR + 3aP) / p -> a_from_dimless = -xr + 2*xn + xq
    a_dimless = -x0[0] + 2.0 * x0[1] + x0[3]
    a_ipb_R = (IPB98["R"] + 3.0 * alpha_P) / p
    # Exact Connor-Taylor constraint (Luce 2008 Eq 4.5): 2*aR + aB + 4*an + 3*aP*... -> simply (a_ipb_R - a_dimless)*p!
    # Wait, also check exact constraint using tau_eng: 0 = 2*aI + ... let's compute direct scaling dimension!
    # In exact Connor-Taylor (ignoring eps, kappa): B*tau ~ a^(aR+3aP)/p; must equal (-xr + 2*xn + xq)
    # Also check length dimension of B*tau: [a]^(-1/2) check? Wait: B ~ a^(-5/4) at fixed rho*,nu*,beta,q?
    # Better: check IPB98 residual explicitly!
    return dict(rho_star=float(x0[0]), nu_star=float(x0[1]), beta=float(x0[2]), q=float(x0[3]),
                sd_rho_star=float(sd_x[0]), sd_nu_star=float(sd_x[1]),
                sd_beta=float(sd_x[2]), sd_q=float(sd_x[3]),
                a_exp_dimless=float(a_dimless), a_exp_borrow_IPB98_R=float(a_ipb_R),
                kadomtsev_res_a=float(a_ipb_R - a_dimless),
                kadomtsev_res_tau=float((a_ipb_R - a_dimless) * p),
                cov=cov_x.tolist() if cov_x is not None else None)


def main():
    df = pd.read_csv(os.path.join(DATA_DIR, "diiid_nt_clean.csv"))
    v = df[df["valid_tauth"]].copy().reset_index(drop=True)
    results = {}

    # Verify Connor-Taylor transform against IPB98(y,2) and ITER97-L quoted in Marinoni 2026!
    ct_ipb = connor_taylor_transform(IPB98["ip"], IPB98["bt"], IPB98["ne"], IPB98["P"])
    ct_97l = connor_taylor_transform(ITER97L_ENG["ip"], ITER97L_ENG["bt"], ITER97L_ENG["ne"], ITER97L_ENG["P"])
    print("[Sanity: Connor-Taylor exact check vs Marinoni 2026]")
    print(f"  IPB98(y,2): rho*={ct_ipb['rho_star']:+.2f} (ref -2.69), nu*={ct_ipb['nu_star']:+.2f} (ref -0.08), "
          f"beta={ct_ipb['beta']:+.2f} (ref -0.90), q={ct_ipb['q']:+.2f} (ref -3.00), kad_res_a={ct_ipb['kadomtsev_res_a']:+.3f}")
    print(f"  ITER97-L  : rho*={ct_97l['rho_star']:+.2f} (ref -1.85), nu*={ct_97l['nu_star']:+.2f} (ref +0.21), "
          f"beta={ct_97l['beta']:+.2f} (ref -1.41), q={ct_97l['q']:+.2f} (ref -3.56), kad_res_a={ct_97l['kadomtsev_res_a']:+.3f}")
    results["sanity_connor_taylor"] = {"IPB98": ct_ipb, "ITER97L": ct_97l}

    # ------------------------------------------------------------------
    # 1. Exact Replication of Lunia et al. (2025) Table 1 (n=260, f_GW<=1)
    # ------------------------------------------------------------------
    sub = v[v["fgw_le_1"]].copy().reset_index(drop=True)
    # Normalize target by fixed IPB98 shape/size/mass factors (M=2)
    shape_fac = (sub["kappa_a"].values**IPB98["kappa_a"] *
                 sub["eps"].values**IPB98["eps"] *
                 sub["rsurf"].values**IPB98["R"] *
                 2.0**IPB98["M"])
    y_lun = np.log(sub["tauth"].values / shape_fac)
    y_raw = np.log(sub["tauth"].values)
    X_eng = np.column_stack([
        np.ones(len(sub)),
        np.log(sub["ip"].values),
        np.log(sub["bcentr"].values),
        np.log(sub["density"].values),
        np.log(sub["ptot"].values),
    ])
    eng_names = ["lnC", "ip", "bt", "ne", "ptot"]
    g_sub = sub["shotnum"].values

    # Unweighted OLS
    b_ols, r_ols, r2w_ols, r2u_ols, rmse_ols, cov_ols, cov_hc, _ = wls_fit(X_eng, y_lun)
    cov_cl = cluster_robust_cov(X_eng, r_ols, g_sub)
    # KDE weights in (ip, bt, density, ptot) log-space (and also test linear-space!)
    w_kde_log = kde_weights(X_eng[:, 1:])
    w_kde_lin = kde_weights(sub[["ip", "bcentr", "density", "ptot"]].values)
    b_kde_log, r_kl, r2w_kl, r2u_kl, rmse_kl, _, cov_hc_kl, _ = wls_fit(X_eng, y_lun, w_kde_log)
    b_kde_lin, r_kn, r2w_kn, r2u_kn, rmse_kn, _, cov_hc_kn, _ = wls_fit(X_eng, y_lun, w_kde_lin)
    cov_cl_kl = cluster_robust_cov(X_eng, r_kl, g_sub, w_kde_log)

    # Also test KDE clipped weights & raw tau_th without dividing by fixed shape factor
    w_kde_clip = kde_weights(X_eng[:, 1:], clip_q=(0.05, 0.95))
    b_kc, _, r2w_kc, r2u_kc, rmse_kc, _, _, _ = wls_fit(X_eng, y_lun, w_kde_clip)
    b_kraw, _, r2w_kr, r2u_kr, rmse_kr, _, _, _ = wls_fit(X_eng, y_raw, w_kde_log)

    # Lunia-style 50% and 75% bootstrap convergence (N=1000, 2000, 5000, 10000)
    conv_boot = []
    for N_b in [1000, 2000, 5000, 10000]:
        bt50 = bootstrap_wls(X_eng, y_lun, w_kde_log, g_sub, frac=0.5, N=N_b, cluster=False, seed=42)
        bt50_c = bootstrap_wls(X_eng, y_lun, w_kde_log, g_sub, frac=0.5, N=N_b, cluster=True, seed=42)
        bt100_c = bootstrap_wls(X_eng, y_lun, w_kde_log, g_sub, frac=1.0, N=N_b, cluster=True, seed=42)
        bt50[:, 0] = np.exp(bt50[:, 0])
        bt50_c[:, 0] = np.exp(bt50_c[:, 0])
        bt100_c[:, 0] = np.exp(bt100_c[:, 0])
        conv_boot.append(dict(
            N=N_b,
            C_mean=float(bt50[:,0].mean()), C_2sd=float(2*bt50[:,0].std()),
            ip_mean=float(bt50[:,1].mean()), ip_2sd=float(2*bt50[:,1].std()),
            bt_mean=float(bt50[:,2].mean()), bt_2sd=float(2*bt50[:,2].std()),
            ne_mean=float(bt50[:,3].mean()), ne_2sd=float(2*bt50[:,3].std()),
            P_mean=float(bt50[:,4].mean()), P_2sd=float(2*bt50[:,4].std()),
            P_cl50_2sd=float(2*bt50_c[:,4].std()),
            P_cl100_2sd=float(2*bt100_c[:,4].std()),
            ip_cl100_2sd=float(2*bt100_c[:,1].std()),
        ))
    pd.DataFrame(conv_boot).to_csv(os.path.join(DATA_DIR, "diiid_bootstrap_convergence.csv"), index=False)

    # Full N=5000 bootstraps (Lunia 50% row, 75% row, 100% shot-cluster)
    bt_lun50 = bootstrap_wls(X_eng, y_lun, w_kde_log, g_sub, frac=0.5, N=5000, cluster=False, seed=42)
    bt_lun75 = bootstrap_wls(X_eng, y_lun, w_kde_log, g_sub, frac=0.75, N=5000, cluster=False, seed=42)
    bt_cl100 = bootstrap_wls(X_eng, y_lun, w_kde_log, g_sub, frac=1.0, N=5000, cluster=True, seed=42)
    bt_ols_cl = bootstrap_wls(X_eng, y_lun, np.ones(len(sub)), g_sub, frac=1.0, N=5000, cluster=True, seed=42)
    bt_lin50 = bootstrap_wls(X_eng, y_lun, w_kde_lin, g_sub, frac=0.5, N=5000, cluster=False, seed=42)

    print(f"\n[1. Lunia 2025 Replication (n={len(sub)}, shots={sub['shotnum'].nunique()})]")
    print("  Target Lunia Table 1 : C=0.0821±0.018, ip=1.02±0.12, bt=0.11±0.16, ne=0.51±0.14, P=-0.91±0.05 (R2=0.877)")
    print(f"  OLS (unweighted)     : C={np.exp(b_ols[0]):.4f}, ip={b_ols[1]:.3f}, bt={b_ols[2]:.3f}, ne={b_ols[3]:.3f}, P={b_ols[4]:.3f} (R2={r2u_ols:.3f}, RMSE={rmse_ols:.4f})")
    print(f"  KDE-WLS (log space)  : C={np.exp(b_kde_log[0]):.4f}, ip={b_kde_log[1]:.3f}, bt={b_kde_log[2]:.3f}, ne={b_kde_log[3]:.3f}, P={b_kde_log[4]:.3f} (R2w={r2w_kl:.3f}, R2u={r2u_kl:.3f})")
    print(f"  KDE-WLS (lin space)  : C={np.exp(b_kde_lin[0]):.4f}, ip={b_kde_lin[1]:.3f}, bt={b_kde_lin[2]:.3f}, ne={b_kde_lin[3]:.3f}, P={b_kde_lin[4]:.3f} (R2w={r2w_kn:.3f}, R2u={r2u_kn:.3f})")
    print(f"  KDE-WLS (clip 5-95%) : C={np.exp(b_kc[0]):.4f}, ip={b_kc[1]:.3f}, bt={b_kc[2]:.3f}, ne={b_kc[3]:.3f}, P={b_kc[4]:.3f} (R2w={r2w_kc:.3f})")
    print(f"  KDE-50% boot (N=5k)  : C={np.exp(bt_lun50[:,0]).mean():.4f}±{2*np.exp(bt_lun50[:,0]).std():.4f}, "
          f"ip={bt_lun50[:,1].mean():.3f}±{2*bt_lun50[:,1].std():.3f}, "
          f"bt={bt_lun50[:,2].mean():.3f}±{2*bt_lun50[:,2].std():.3f}, "
          f"ne={bt_lun50[:,3].mean():.3f}±{2*bt_lun50[:,3].std():.3f}, "
          f"P={bt_lun50[:,4].mean():.3f}±{2*bt_lun50[:,4].std():.3f}")
    print(f"  Shot-clust 100%(N=5k): ip±{2*bt_cl100[:,1].std():.3f}, bt±{2*bt_cl100[:,2].std():.3f}, "
          f"ne±{2*bt_cl100[:,3].std():.3f}, P±{2*bt_cl100[:,4].std():.3f} (2-sigma)")
    print(f"  OLS CR1 2*SE         : ip±{2*np.sqrt(cov_cl[1,1]):.3f}, bt±{2*np.sqrt(cov_cl[2,2]):.3f}, "
          f"ne±{2*np.sqrt(cov_cl[3,3]):.3f}, P±{2*np.sqrt(cov_cl[4,4]):.3f}")

    # Test alternative P definition (pinj+pohm+pech-wdot) AND dependent variable W_th (removes P denominator!)
    X_pin = X_eng.copy(); X_pin[:, 4] = np.log(sub["pin_loss_calc"].values)
    b_pin, r_pin, _, r2u_pin, rmse_pin, _, _, _ = wls_fit(X_pin, y_lun)
    b_pin_kde, _, r2w_pk, r2u_pk, _, _, _, _ = wls_fit(X_pin, y_lun, w_kde_log)
    y_wth = np.log(sub["wth_calc"].values / shape_fac)
    b_wth_ptot, _, _, r2_wth_pt, _, _, _, _ = wls_fit(X_eng, y_wth)
    b_wth_pin, _, _, r2_wth_pi, _, _, _, _ = wls_fit(X_pin, y_wth)
    print(f"  Check P_in-Wdot OLS  : ip={b_pin[1]:.3f}, bt={b_pin[2]:.3f}, ne={b_pin[3]:.3f}, P={b_pin[4]:.3f} (R2={r2u_pin:.3f})")
    print(f"  Check P_in-Wdot KDE  : ip={b_pin_kde[1]:.3f}, bt={b_pin_kde[2]:.3f}, ne={b_pin_kde[3]:.3f}, P={b_pin_kde[4]:.3f} (R2w={r2w_pk:.3f})")
    print(f"  Check W_th vs ptot   : ip={b_wth_ptot[1]:.3f}, bt={b_wth_ptot[2]:.3f}, ne={b_wth_ptot[3]:.3f}, P-1={b_wth_ptot[4]-1:.3f} (R2={r2_wth_pt:.3f})")
    print(f"  Check W_th vs Pin-Wd : ip={b_wth_pin[1]:.3f}, bt={b_wth_pin[2]:.3f}, ne={b_wth_pin[3]:.3f}, P-1={b_wth_pin[4]-1:.3f} (R2={r2_wth_pi:.3f})")

    results["lunia_replication"] = {
        "n": int(len(sub)), "n_shots": int(sub["shotnum"].nunique()),
        "lunia_table1": {"C": 0.0821, "C_2sd": 0.018, "ip": 1.02, "ip_2sd": 0.12, "bt": 0.11, "bt_2sd": 0.16, "ne": 0.51, "ne_2sd": 0.14, "P": -0.91, "P_2sd": 0.05, "R2": 0.877},
        "ols": {"C": float(np.exp(b_ols[0])), "beta": b_ols.tolist(), "se_cr1": np.sqrt(np.diag(cov_cl)).tolist(), "R2": float(r2u_ols), "rmse": float(rmse_ols)},
        "kde_log": {"C": float(np.exp(b_kde_log[0])), "beta": b_kde_log.tolist(), "se_cr1": np.sqrt(np.diag(cov_cl_kl)).tolist(), "R2w": float(r2w_kl), "R2u": float(r2u_kl), "rmse": float(rmse_kl)},
        "kde_lin": {"C": float(np.exp(b_kde_lin[0])), "beta": b_kde_lin.tolist(), "R2w": float(r2w_kn), "R2u": float(r2u_kn)},
        "kde_clip": {"C": float(np.exp(b_kc[0])), "beta": b_kc.tolist(), "R2w": float(r2w_kc)},
        "boot_kde50_5k": {"mean": bt_lun50.mean(axis=0).tolist(), "2sd": (2*bt_lun50.std(axis=0)).tolist(), "C_mean": float(np.exp(bt_lun50[:,0]).mean()), "C_2sd": float(2*np.exp(bt_lun50[:,0]).std())},
        "boot_kde_lin50_5k": {"mean": bt_lin50.mean(axis=0).tolist(), "2sd": (2*bt_lin50.std(axis=0)).tolist(), "C_mean": float(np.exp(bt_lin50[:,0]).mean()), "C_2sd": float(2*np.exp(bt_lin50[:,0]).std())},
        "boot_cl100_kde_5k": {"mean": bt_cl100.mean(axis=0).tolist(), "2sd": (2*bt_cl100.std(axis=0)).tolist()},
        "boot_cl100_ols_5k": {"mean": bt_ols_cl.mean(axis=0).tolist(), "2sd": (2*bt_ols_cl.std(axis=0)).tolist()},
        "pin_loss_ols": {"beta": b_pin.tolist(), "R2": float(r2u_pin)},
        "wth_ptot_ols": {"beta": b_wth_ptot.tolist(), "alpha_P_implied": float(b_wth_ptot[4]-1), "R2": float(r2_wth_pt)},
        "wth_pin_ols": {"beta": b_wth_pin.tolist(), "alpha_P_implied": float(b_wth_pin[4]-1), "R2": float(r2_wth_pi)},
    }

    # ------------------------------------------------------------------
    # 2. Collinearity / VIF / Shape Unidentifiability Inside DIII-D
    # ------------------------------------------------------------------
    cols_col = ["ip", "bcentr", "density", "ptot", "rsurf", "eps", "kappa_a", "q95", "f_gw"]
    X_col = np.column_stack([np.log(sub[c].values) for c in cols_col])
    vif_eng, corr_eng, ev_eng, cond_eng = compute_vif(X_eng[:, 1:], ["ln_ip", "ln_bt", "ln_ne", "ln_ptot"])
    vif_sh, corr_sh, ev_sh, cond_sh = compute_vif(
        np.column_stack([np.log(sub[c].values) for c in ["ip", "bcentr", "density", "ptot", "rsurf", "eps", "kappa_a"]]),
        ["ln_ip", "ln_bt", "ln_ne", "ln_ptot", "ln_R", "ln_eps", "ln_kappa_a"]
    )
    # Full extended sample (complete cases for v_rot,core, zefft6, ti_core)
    ext = v[v["has_rot"] & v["has_zeff"] & v["ti_core"].notna() & (v["ti_core"] > 0)].copy().reset_index(drop=True)
    ext_f = ext[ext["fgw_le_1"]].copy().reset_index(drop=True)
    print(f"\n[2. Collinearity & Shape Unidentifiability (n={len(sub)}, ext_fgw<=1={len(ext_f)}, ext_all={len(ext)})]")
    print(f"  Cond#(4 eng vars) = {cond_eng:.2f}, max VIF = {vif_eng['VIF'].max():.2f}")
    print(f"  Cond#(4 eng + R,eps,kappa_a) = {cond_sh:.2f}, max VIF = {vif_sh['VIF'].max():.2f}")
    print(vif_sh.to_string(index=False))
    # Free shape fit on DIII-D alone (log tau_th ~ ip, bt, ne, ptot, R, kappa_a, eps)
    X_free_sh = np.column_stack([np.ones(len(sub))] + [np.log(sub[c].values) for c in ["ip", "bcentr", "density", "ptot", "rsurf", "kappa_a", "eps"]])
    b_fs, r_fs, _, r2_fs, rmse_fs, cov_fs, _, _ = wls_fit(X_free_sh, y_raw)
    cov_fs_cl = cluster_robust_cov(X_free_sh, r_fs, g_sub)
    bt_fs = bootstrap_wls(X_free_sh, y_raw, np.ones(len(sub)), g_sub, frac=1.0, N=5000, cluster=True, seed=7)
    sh_names = ["lnC", "ip", "bt", "ne", "ptot", "R", "kappa_a", "eps"]
    print("  Free shape fit inside DIII-D (n=260, shot-cluster 95% CI, N=5000):")
    free_sh_rows = []
    cmap_r = {"ip":"ip","bt":"bcentr","ne":"density","ptot":"ptot","R":"rsurf","kappa_a":"kappa_a","eps":"eps"}
    for j, nm in enumerate(sh_names):
        qlo, qhi = np.quantile(bt_fs[:, j], [0.025, 0.975])
        ref = IPB98.get("P" if nm == "ptot" else nm, np.nan)
        print(f"    {nm:8s}: {b_fs[j]:+.3f} (CR1 SE={np.sqrt(cov_fs_cl[j,j]):.3f}, boot 95% CI=[{qlo:+.3f}, {qhi:+.3f}], IPB98={ref})")
        free_sh_rows.append(dict(param=nm, coef=float(b_fs[j]), se_cr1=float(np.sqrt(cov_fs_cl[j,j])),
                                 ci95_lo=float(qlo), ci95_hi=float(qhi), ipb98=float(ref) if not np.isnan(ref) else None))
    for r in free_sh_rows:
        if r["param"] in cmap_r:
            cc = sub[cmap_r[r["param"]]]
            r["min"] = float(cc.min()); r["max"] = float(cc.max())
            r["log_std"] = float(np.log(cc).std())
            r["rel_spread_pct"] = float((cc.max()-cc.min())/cc.mean()*100)
    pd.DataFrame(free_sh_rows).to_csv(os.path.join(DATA_DIR, "diiid_free_shape_identifiability.csv"), index=False)
    vif_sh.to_csv(os.path.join(DATA_DIR, "diiid_vif.csv"), index=False)
    results["collinearity"] = {
        "cond_4eng": cond_eng, "cond_7shape": cond_sh,
        "evals_7shape": ev_sh.tolist(), "free_shape_R2": float(r2_fs), "free_shape_rmse": float(rmse_fs),
        "free_shape_table": free_sh_rows,
        "corr_matrix_vars": cols_col,
        "corr_matrix": np.corrcoef(X_col, rowvar=False).tolist(),
    }

    # ------------------------------------------------------------------
    # 3. Omitted Predictors Expansion & Frisch-Waugh Decomposition of alpha_P
    # ------------------------------------------------------------------
    # Use complete-case dataset (f_GW <= 1, n = ext_f) AND also all f_GW (n = ext)
    ext_f["log_vrot"] = np.log(ext_f["v_rot,core"].values)
    ext_f["log_tinj"] = np.log(ext_f["tinj"].values)
    ext_f["log_zeff"] = np.log(ext_f["zefft6"].values)
    ext_f["log_q95"] = np.log(ext_f["q95"].values)
    ext_f["log_fgw"] = np.log(ext_f["f_gw"].values)
    ext_f["log_ka"] = np.log(ext_f["kappa_a"].values)
    ext_f["log_eps"] = np.log(ext_f["eps"].values)
    ext_f["log_R"] = np.log(ext_f["rsurf"].values)
    ext_f["log_n1"] = np.log(ext_f["n1rms"].values + 0.01)
    ext_f["log_n2"] = np.log(ext_f["n2rms"].values + 0.01)
    ext_f["log_teti"] = np.log(ext_f["te_over_ti"].values)
    ext_f["log_npeak"] = np.log(ext_f["n_peak"].values)
    # Use same rows for all comparisons!
    y_ef = np.log(ext_f["tauth"].values / (ext_f["kappa_a"].values**IPB98["kappa_a"] *
                                            ext_f["eps"].values**IPB98["eps"] *
                                            ext_f["rsurf"].values**IPB98["R"] * 2.0**IPB98["M"]))
    y_ef_raw = np.log(ext_f["tauth"].values)
    X_base = np.column_stack([np.ones(len(ext_f)), np.log(ext_f["ip"]), np.log(ext_f["bcentr"]),
                              np.log(ext_f["density"]), np.log(ext_f["ptot"])])
    g_ef = ext_f["shotnum"].values
    b_base, r_base, _, r2_base, rmse_base, _, _, _ = wls_fit(X_base, y_ef)
    cov_base_cl = cluster_robust_cov(X_base, r_base, g_ef)
    cv_base = shot_grouped_cv(X_base, y_ef, g_ef, n_splits=10)

    cand_preds = [
        ("log_vrot",   "ln(v_rot,core)"),
        ("log_tinj",   "ln(T_inj)"),
        ("f_fast",     "W_fast/W_mhd"),
        ("f_ech",      "P_ECH/P_tot"),
        ("log_zeff",   "ln(Z_eff)"),
        ("log_q95",    "ln(q_95)"),
        ("log_teti",   "ln(T_e/T_i)"),
        ("log_n1",     "ln(n1_rms+0.01)"),
        ("log_n2",     "ln(n2_rms+0.01)"),
        ("log_npeak",  "ln(n_e0/<n_e>)"),
        ("log_ka",     "ln(kappa_a)"),
        ("log_eps",    "ln(eps)"),
        ("log_R",      "ln(R_0)"),
    ]
    print(f"\n[3. Omitted Predictors (one-by-one on identical n={len(ext_f)}, shots={ext_f['shotnum'].nunique()}, f_GW<=1)]")
    print(f"  BASE: alpha_I={b_base[1]:+.3f}, alpha_B={b_base[2]:+.3f}, alpha_n={b_base[3]:+.3f}, alpha_P={b_base[4]:+.3f}, "
          f"R2={r2_base:.4f}, CV_grp_RMSE={cv_base['grp_rmse']:.4f} (row={cv_base['row_rmse']:.4f})")
    add_rows = [dict(added="BASE_4eng", coef_added=np.nan, se_cr1_added=np.nan, t_added=np.nan,
                     alpha_I=b_base[1], alpha_B=b_base[2], alpha_n=b_base[3], alpha_P=b_base[4],
                     d_alpha_P=0.0, d_alpha_I=0.0, R2=r2_base, rmse=rmse_base,
                     cv_grp_rmse=cv_base["grp_rmse"], cv_row_rmse=cv_base["row_rmse"])]
    for col, lbl in cand_preds:
        tgt_y = y_ef_raw if col in ["log_ka", "log_eps", "log_R"] else y_ef
        # Compare against raw base if shape var added
        Xa = np.column_stack([X_base, ext_f[col].values])
        ba, ra, _, r2a, rmsea, _, _, _ = wls_fit(Xa, tgt_y)
        cl = cluster_robust_cov(Xa, ra, g_ef)
        cva = shot_grouped_cv(Xa, tgt_y, g_ef, n_splits=10)
        # Note: d_alpha_P relative to base (for shape vars, y_ef_raw has identical slope on ptot up to tiny cov with shape!)
        b_ref = wls_fit(X_base, tgt_y)[0]
        se_add = np.sqrt(cl[-1, -1])
        t_add = ba[-1] / se_add
        print(f"  +{lbl:16s}: coef={ba[-1]:+.3f}±{se_add:.3f} (t={t_add:+.2f}), "
              f"aP={ba[4]:+.3f} (d={ba[4]-b_ref[4]:+.3f}), aI={ba[1]:+.3f}, R2={r2a:.4f}, CV_grp={cva['grp_rmse']:.4f}")
        add_rows.append(dict(added=lbl, coef_added=float(ba[-1]), se_cr1_added=float(se_add), t_added=float(t_add),
                             alpha_I=float(ba[1]), alpha_B=float(ba[2]), alpha_n=float(ba[3]), alpha_P=float(ba[4]),
                             se_alpha_I=float(np.sqrt(cl[1, 1])), se_alpha_B=float(np.sqrt(cl[2, 2])),
                             se_alpha_n=float(np.sqrt(cl[3, 3])), se_alpha_P=float(np.sqrt(cl[4, 4])),
                             d_alpha_P=float(ba[4]-b_ref[4]), d_alpha_I=float(ba[1]-b_ref[1]),
                             R2=float(r2a), rmse=float(rmsea),
                             cv_grp_rmse=cva["grp_rmse"], cv_row_rmse=cva["row_rmse"]))

    # Also test key COMBINED models: (+vrot), (+vrot+f_fast), (+vrot+f_ech+zeff+n1), (FULL non-shape), (FULL incl shape)
    combos = [
        ("+vrot+f_ech", ["log_vrot", "f_ech"]),
        ("+vrot+f_fast", ["log_vrot", "f_fast"]),
        ("+vrot+zeff+n1+teti", ["log_vrot", "log_zeff", "log_n1", "log_teti"]),
        ("+vrot+f_fast+f_ech+zeff+n1+n2+teti+npeak", ["log_vrot", "f_fast", "f_ech", "log_zeff", "log_n1", "log_n2", "log_teti", "log_npeak"]),
        ("+vrot+f_fast+f_ech+zeff+n1+teti+ka+eps", ["log_vrot", "f_fast", "f_ech", "log_zeff", "log_n1", "log_teti", "log_ka", "log_eps"]),
    ]
    print("\n  Combined models:")
    combo_summaries = {}
    for cname, clist in combos:
        tgt_y = y_ef_raw if any(c in ["log_ka", "log_eps", "log_R"] for c in clist) else y_ef
        Xc = np.column_stack([X_base] + [ext_f[c].values for c in clist])
        bc, rc, _, r2c, rmsec, _, _, _ = wls_fit(Xc, tgt_y)
        clc = cluster_robust_cov(Xc, rc, g_ef)
        cvc = shot_grouped_cv(Xc, tgt_y, g_ef, n_splits=10)
        b_ref = wls_fit(X_base, tgt_y)[0]
        print(f"  {cname:42s}: aI={bc[1]:+.3f}, aB={bc[2]:+.3f}, an={bc[3]:+.3f}, aP={bc[4]:+.3f} (d={bc[4]-b_ref[4]:+.3f}), "
              f"R2={r2c:.4f}, CV_grp={cvc['grp_rmse']:.4f} (row={cvc['row_rmse']:.4f})")
        combo_summaries[cname] = dict(
            vars=["lnC","ln_ip","ln_bt","ln_ne","ln_ptot"]+clist,
            beta=bc.tolist(), se_cr1=np.sqrt(np.diag(clc)).tolist(),
            d_alpha_P=float(bc[4]-b_ref[4]), R2=float(r2c), rmse=float(rmsec), cv=cvc
        )
    # Also compute exact Frisch-Waugh decomposition of alpha_P when adding vrot + f_fast + f_ech + zeff + n1 + teti
    # Check: aP_base - aP_full = sum_k b_full,k * gamma_k,P (where gamma_k,P is coef of ln_P in regressing X_k on X_base)
    fw_cols = ["log_vrot", "f_fast", "f_ech", "log_zeff", "log_n1", "log_teti"]
    X_fw = np.column_stack([X_base] + [ext_f[c].values for c in fw_cols])
    b_fw, r_fw, _, r2_fw, _, _, _, _ = wls_fit(X_fw, y_ef)
    cl_fw = cluster_robust_cov(X_fw, r_fw, g_ef)
    fw_decomp = []
    for k, c in enumerate(fw_cols):
        g_k, *_ = wls_fit(X_base, ext_f[c].values)
        contrib = float(b_fw[5 + k] * g_k[4])  # contribution to (aP_base - aP_full)
        fw_decomp.append(dict(var=c, beta_full=float(b_fw[5+k]), se_cr1=float(np.sqrt(cl_fw[5+k,5+k])),
                              slope_on_lnP=float(g_k[4]), d_alpha_P_contribution=contrib))
    lhs_diff = float(b_base[4] - b_fw[4])
    rhs_sum = sum(d["d_alpha_P_contribution"] for d in fw_decomp)
    print(f"  [Frisch-Waugh exact check] aP_base({b_base[4]:+.4f}) - aP_full({b_fw[4]:+.4f}) = {lhs_diff:+.4f}, sum={rhs_sum:+.4f}, err={abs(lhs_diff-rhs_sum):.2e}")
    for d in fw_decomp:
        print(f"    {d['var']:10s}: beta={d['beta_full']:+.4f}±{d['se_cr1']:.4f}, d(var)/d(lnP)={d['slope_on_lnP']:+.3f} => absorbs d_aP={-d['d_alpha_P_contribution']:+.4f}")

    # Test Paz-Soldan/DIII-D rotation WITHOUT fast_ion self-correlation (predict W_th directly!)
    # AND test W_th with f_fast vs P_tot (note: if f_fast is in RHS and W_th = W_mhd - W_fast in LHS, check mechanical negative correlation!)
    y_ef_wth = np.log(ext_f["wth_calc"].values / (ext_f["kappa_a"].values**IPB98["kappa_a"] *
                                                 ext_f["eps"].values**IPB98["eps"] *
                                                 ext_f["rsurf"].values**IPB98["R"] * 2.0**IPB98["M"]))
    b_w_vrot, _, _, _, _, _, _, _ = wls_fit(np.column_stack([X_base, ext_f["log_vrot"]]), y_ef_wth)
    b_w_base, _, _, _, _, _, _, _ = wls_fit(X_base, y_ef_wth)
    # Also test tau_th with W_fast/W_mhd REPLACED by exogenous beam slowing-down proxy (pinj/ptot * Te^1.5 / ne)!
    sd_proxy = np.log(np.maximum(ext_f["pinj"].values, 0.05) * np.maximum(ext_f["te_core"].values, 0.1)**1.5 / ext_f["density"].values)
    b_sd_p, r_sd_p, _, r2_sd, _, _, _, _ = wls_fit(np.column_stack([X_base, sd_proxy]), y_ef)
    print(f"  [Check exog fast-ion proxy ln(P_NBI Te^1.5/ne)]: coef={b_sd_p[5]:+.3f}, aP={b_sd_p[4]:+.3f} (vs base {b_base[4]:+.3f}), R2={r2_sd:.4f}")
    # Also check: W_th with v_rot!
    print(f"  [Check ln(W_th) + ln(v_rot)]: vrot={b_w_vrot[5]:+.3f}, aP-1={b_w_vrot[4]-1:+.3f} (vs base {b_w_base[4]-1:+.3f})")
    # Check: v_rot + f_ech on n_vrot (f_GW<=1) with raw tau_th AND Pin-Wdot!
    X_pin_ef = X_base.copy(); X_pin_ef[:, 4] = np.log(ext_f["pin_loss_calc"].values)
    b_pv, r_pv, _, r2_pv, _, _, _, _ = wls_fit(np.column_stack([X_pin_ef, ext_f["log_vrot"]]), y_ef)
    cl_pv = cluster_robust_cov(np.column_stack([X_pin_ef, ext_f["log_vrot"]]), r_pv, g_ef)
    print(f"  [Check P_in-Wdot + ln(v_rot)]: aI={b_pv[1]:+.3f}, aB={b_pv[2]:+.3f}, an={b_pv[3]:+.3f}, aP={b_pv[4]:+.3f}±{np.sqrt(cl_pv[4,4]):.3f}, vrot={b_pv[5]:+.3f}±{np.sqrt(cl_pv[5,5]):.3f}")

    # Test pure rotation exponent vs Paz-Soldan 2024 App. B (0.07 - 0.11)
    # Check tinj (exogenous torque) too, since v_rot is partially endogenous (higher tau_E -> higher v_rot at fixed torque?!)
    b_ti, r_ti, _, r2_ti, _, _, _, _ = wls_fit(np.column_stack([X_base, ext_f["log_tinj"]]), y_ef)
    cl_ti = cluster_robust_cov(np.column_stack([X_base, ext_f["log_tinj"]]), r_ti, g_ef)
    # Note: T_inj is proportional to P_NBI! Check with f_ech included!
    b_tie, r_tie, _, r2_tie, _, _, _, _ = wls_fit(np.column_stack([X_base, ext_f["log_tinj"], ext_f["f_ech"]]), y_ef)
    cl_tie = cluster_robust_cov(np.column_stack([X_base, ext_f["log_tinj"], ext_f["f_ech"]]), r_tie, g_ef)
    print(f"  [Endogeneity check: ln(T_inj) instead of ln(v_rot)]: T_inj={b_ti[5]:+.3f}±{np.sqrt(cl_ti[5,5]):.3f}, aP={b_ti[4]:+.3f}")
    print(f"  [T_inj + f_ech]: T_inj={b_tie[5]:+.3f}±{np.sqrt(cl_tie[5,5]):.3f}, f_ech={b_tie[6]:+.3f}±{np.sqrt(cl_tie[6,6]):.3f}, aP={b_tie[4]:+.3f}")

    pd.DataFrame(add_rows).to_csv(os.path.join(DATA_DIR, "diiid_omitted_predictors.csv"), index=False)
    pd.DataFrame(fw_decomp).to_csv(os.path.join(DATA_DIR, "diiid_frisch_waugh_alphaP.csv"), index=False)
    results["omitted_predictors"] = {
        "n_ext_fgw_le1": int(len(ext_f)), "n_shots": int(ext_f["shotnum"].nunique()),
        "single_additions": add_rows, "combos": combo_summaries, "frisch_waugh": fw_decomp,
        "fw_check": {"lhs": lhs_diff, "rhs": rhs_sum},
        "vrot_pin_loss": {"beta": b_pv.tolist(), "se_cr1": np.sqrt(np.diag(cl_pv)).tolist(), "R2": float(r2_pv)},
        "tinj_exog": {"beta": b_ti.tolist(), "se_cr1": np.sqrt(np.diag(cl_ti)).tolist(), "R2": float(r2_ti)},
    }

    # ------------------------------------------------------------------
    # 4. Ridge / Lasso Regularization Paths & Shot-Grouped CV Sensitivity
    # ------------------------------------------------------------------
    # Full predictor set (engineering + omitted + shape) on ext_f
    reg_cols = ["ip", "bcentr", "density", "ptot", "rsurf", "kappa_a", "eps",
                "v_rot,core", "zefft6", "q95", "f_fast", "f_ech", "te_over_ti", "n1rms", "n2rms"]
    X_reg = np.column_stack([np.ones(len(ext_f)),
                             np.log(ext_f["ip"]), np.log(ext_f["bcentr"]), np.log(ext_f["density"]), np.log(ext_f["ptot"]),
                             np.log(ext_f["rsurf"]), np.log(ext_f["kappa_a"]), np.log(ext_f["eps"]),
                             np.log(ext_f["v_rot,core"]), np.log(ext_f["zefft6"]), np.log(ext_f["q95"]),
                             ext_f["f_fast"], ext_f["f_ech"], np.log(ext_f["te_over_ti"]),
                             np.log(ext_f["n1rms"]+0.01), np.log(ext_f["n2rms"]+0.01)])
    reg_names = ["ip","bt","ne","ptot","R","kappa_a","eps","vrot","zeff","q95","f_fast","f_ech","Te/Ti","n1rms","n2rms"]
    # Note: omit q95? Keep it to show collinearity handling by Ridge/Lasso!
    alphas_r = np.logspace(-2, 3, 25)
    alphas_l = np.logspace(-4, -0.5, 25)
    ridge_path = []
    Z_all = (X_reg[:, 1:] - X_reg[:, 1:].mean(axis=0)) / X_reg[:, 1:].std(axis=0)
    for al in alphas_r:
        cv_r = shot_grouped_cv(X_reg, y_ef_raw, g_ef, n_splits=10, model="ridge", alpha=al)
        m = Ridge(alpha=al).fit(Z_all, y_ef_raw - y_ef_raw.mean())
        # Effective degrees of freedom tr(H)
        sv = np.linalg.svd(Z_all, compute_uv=False)
        df_eff = float(np.sum(sv**2 / (sv**2 + al)))
        row = dict(alpha=float(al), df_eff=df_eff, **cv_r)
        for nm, cf in zip(reg_names, m.coef_):
            row[f"coef_{nm}"] = float(cf)
        ridge_path.append(row)
    lasso_path = []
    for al in alphas_l:
        cv_l = shot_grouped_cv(X_reg, y_ef_raw, g_ef, n_splits=10, model="lasso", alpha=al)
        m = Lasso(alpha=al, max_iter=20000).fit(Z_all, y_ef_raw - y_ef_raw.mean())
        row = dict(alpha=float(al), nnz=int(np.sum(np.abs(m.coef_) > 1e-6)), **cv_l)
        for nm, cf in zip(reg_names, m.coef_):
            row[f"coef_{nm}"] = float(cf)
        lasso_path.append(row)
    df_rp = pd.DataFrame(ridge_path); df_rp.to_csv(os.path.join(DATA_DIR, "diiid_ridge_path.csv"), index=False)
    df_lp = pd.DataFrame(lasso_path); df_lp.to_csv(os.path.join(DATA_DIR, "diiid_lasso_path.csv"), index=False)
    best_r = df_rp.loc[df_rp["grp_rmse"].idxmin()]
    best_l = df_lp.loc[df_lp["grp_rmse"].idxmin()]
    print(f"\n[4. Regularization Paths (15 std predictors, n={len(ext_f)})]")
    print(f"  Best Ridge: alpha={best_r['alpha']:.3g}, df_eff={best_r['df_eff']:.2f}, grp_RMSE={best_r['grp_rmse']:.4f} (row={best_r['row_rmse']:.4f}), R2_grp={best_r['grp_r2']:.4f}")
    print(f"  Best Lasso: alpha={best_l['alpha']:.4g}, nnz={int(best_l['nnz'])}, grp_RMSE={best_l['grp_rmse']:.4f} (row={best_l['row_rmse']:.4f}), R2_grp={best_l['grp_r2']:.4f}")
    kept_l = [nm for nm in reg_names if abs(best_l[f"coef_{nm}"]) > 1e-4]
    print(f"  Lasso kept: {kept_l}")

    # CV fold-count & seed sensitivity table for key models
    cv_sens = []
    for kfold in [5, 10, 20]:
        for mname, Xm, ym in [("BASE_4eng", X_base, y_ef),
                              ("+vrot+f_ech", np.column_stack([X_base, ext_f["log_vrot"], ext_f["f_ech"]]), y_ef),
                              ("+vrot+zeff+n1+teti", np.column_stack([X_base, ext_f["log_vrot"], ext_f["log_zeff"], ext_f["log_n1"], ext_f["log_teti"]]), y_ef),
                              ("+vrot+f_fast+f_ech+zeff+n1+teti+ka+eps", np.column_stack([X_base, ext_f["log_vrot"], ext_f["f_fast"], ext_f["f_ech"], ext_f["log_zeff"], ext_f["log_n1"], ext_f["log_teti"], ext_f["log_ka"], ext_f["log_eps"]]), y_ef_raw)]:
            cs = shot_grouped_cv(Xm, ym, g_ef, n_splits=kfold, seeds=(0,1,2,3,4,5,6,7,8,9))
            cv_sens.append(dict(model=mname, k_folds=kfold, **cs))
    pd.DataFrame(cv_sens).to_csv(os.path.join(DATA_DIR, "diiid_cv_sensitivity.csv"), index=False)
    results["regularization"] = {
        "best_ridge": {k: (float(v) if isinstance(v, (np.floating, float)) else int(v)) for k, v in best_r.to_dict().items()},
        "best_lasso": {k: (float(v) if isinstance(v, (np.floating, float)) else int(v)) for k, v in best_l.to_dict().items()},
        "lasso_kept": kept_l,
    }

    # ------------------------------------------------------------------
    # 5. Bayesian Hierarchical Model (Shot Random Intercepts, 4x5000 Gibbs!)
    # ------------------------------------------------------------------
    print(f"\n[5. Bayesian Hierarchical Gibbs (4 chains x 5000 post-burn = 20,000 draws)]")
    bh_base = bayesian_hierarchical_gibbs(X_eng, y_lun, g_sub, n_chains=4, n_warmup=1500, n_samples=5000, prior_sd=10.0, seed=11)
    bh_ext = bayesian_hierarchical_gibbs(
        np.column_stack([X_base, ext_f["log_vrot"], ext_f["f_ech"], ext_f["log_zeff"], ext_f["log_n1"], ext_f["log_teti"], ext_f["log_ka"], ext_f["log_eps"]]),
        y_ef_raw, g_ef, n_chains=4, n_warmup=1500, n_samples=5000, prior_sd=5.0, seed=23
    )
    # Also test tighter prior on base + sensitivity to prior_sd = 1.0 vs 10.0!
    bh_ext_p1 = bayesian_hierarchical_gibbs(
        np.column_stack([X_base, ext_f["log_vrot"], ext_f["f_ech"], ext_f["log_zeff"], ext_f["log_n1"], ext_f["log_teti"], ext_f["log_ka"], ext_f["log_eps"]]),
        y_ef_raw, g_ef, n_chains=4, n_warmup=1500, n_samples=5000, prior_sd=1.0, seed=29
    )
    ext_bnames = ["lnC", "ip", "bt", "ne", "ptot", "ln_vrot", "f_ech", "ln_zeff", "ln_n1", "ln_teti", "ln_kappa_a", "ln_eps"]
    print(f"  Base hierarchical (n={len(sub)}): max_Rhat={bh_base['max_rhat']:.4f}, min_ESS={bh_base['min_ess']:.0f}, "
          f"sigma_e={bh_base['sig_e_mean']:.4f}, sigma_u={bh_base['sig_u_mean']:.4f}, ICC={bh_base['icc_mean']:.3f} [{bh_base['icc_q025']:.3f},{bh_base['icc_q975']:.3f}]")
    for j, nm in enumerate(eng_names):
        print(f"    {nm:8s}: {bh_base['mean'][j]:+.3f} ± {bh_base['sd'][j]:.3f}  95%CrI=[{bh_base['q025'][j]:+.3f}, {bh_base['q975'][j]:+.3f}]")
    print(f"  Ext hierarchical (n={len(ext_f)}, prior_sd=5): max_Rhat={bh_ext['max_rhat']:.4f}, min_ESS={bh_ext['min_ess']:.0f}, "
          f"sigma_e={bh_ext['sig_e_mean']:.4f}, sigma_u={bh_ext['sig_u_mean']:.4f}, ICC={bh_ext['icc_mean']:.3f}")
    bh_rows = []
    for j, nm in enumerate(ext_bnames):
        print(f"    {nm:11s}: {bh_ext['mean'][j]:+.3f} ± {bh_ext['sd'][j]:.3f}  95%CrI=[{bh_ext['q025'][j]:+.3f}, {bh_ext['q975'][j]:+.3f}]  (p_sd=1: {bh_ext_p1['mean'][j]:+.3f}±{bh_ext_p1['sd'][j]:.3f})")
        bh_rows.append(dict(param=nm, mean=float(bh_ext["mean"][j]), sd=float(bh_ext["sd"][j]),
                            q025=float(bh_ext["q025"][j]), q975=float(bh_ext["q975"][j]),
                            mean_prior1=float(bh_ext_p1["mean"][j]), sd_prior1=float(bh_ext_p1["sd"][j])))
    pd.DataFrame(bh_rows).to_csv(os.path.join(DATA_DIR, "diiid_bayesian_hierarchical.csv"), index=False)
    results["bayesian"] = {
        "base": {k: v for k, v in bh_base.items() if k != "flat_beta"},
        "ext_prior5": {k: v for k, v in bh_ext.items() if k != "flat_beta"},
        "ext_prior1": {k: v for k, v in bh_ext_p1.items() if k != "flat_beta"},
    }
    C_base_draws = np.exp(bh_base["flat_beta"][:, 0])
    results["bayesian"]["base"]["C_mean"] = float(C_base_draws.mean())
    results["bayesian"]["base"]["C_2sd"] = float(2.0 * C_base_draws.std())
    results["bayesian"]["base"]["C_q025"] = float(np.quantile(C_base_draws, 0.025))
    results["bayesian"]["base"]["C_q975"] = float(np.quantile(C_base_draws, 0.975))
    for key in ["base", "ext_prior5", "ext_prior1"]:
        for ak in ["mean", "sd", "q025", "q975"]:
            results["bayesian"][key][ak] = results["bayesian"][key][ak].tolist()

    # ------------------------------------------------------------------
    # 6. Broken f_GW Regime Check (Full n=283 valid_tauth!)
    # ------------------------------------------------------------------
    v_sf = (v["kappa_a"].values**IPB98["kappa_a"] * v["eps"].values**IPB98["eps"] *
            v["rsurf"].values**IPB98["R"] * 2.0**IPB98["M"])
    yv = np.log(v["tauth"].values / v_sf)
    Xv = np.column_stack([np.ones(len(v)), np.log(v["ip"]), np.log(v["bcentr"]),
                          np.log(v["density"]), np.log(v["ptot"])])
    gv = v["shotnum"].values
    fgw = v["f_gw"].values
    # Single power law on all 283 rows
    b_all, r_all, _, r2_all, rmse_all, _, _, _ = wls_fit(Xv, yv)
    cv_all = shot_grouped_cv(Xv, yv, gv, n_splits=10)
    n283 = len(v)
    aic_single = n283 * np.log(np.mean(r_all**2)) + 2 * 6
    bic_single = n283 * np.log(np.mean(r_all**2)) + np.log(n283) * 6

    # Split: f_GW <= 1 vs f_GW > 1
    m_hi = fgw > 1.0
    b_hi, r_hi, _, r2_hi, rmse_hi, _, _, _ = wls_fit(Xv[m_hi], yv[m_hi])
    cl_hi = cluster_robust_cov(Xv[m_hi], r_hi, gv[m_hi])
    # Piecewise hinge in ln(f_GW): + gamma * max(0, ln(f_GW / f_c))
    # AND full slope-break in f_GW: + gamma0*I(fgw>fc) + gamma1*max(0,ln(fgw/fc))
    fc_grid = np.linspace(0.45, 1.30, 35)
    hinge_rows = []
    for fc in fc_grid:
        h = np.maximum(0.0, np.log(fgw / fc))
        Xh = np.column_stack([Xv, h])
        bh, rh, _, r2h, rmseh, _, _, _ = wls_fit(Xh, yv)
        cvh = shot_grouped_cv(Xh, yv, gv, n_splits=10)
        aic_h = n283 * np.log(np.mean(rh**2)) + 2 * 7
        bic_h = n283 * np.log(np.mean(rh**2)) + np.log(n283) * 7
        # Also test full slope change above fc in (ln_ne, ln_ptot)
        ind = (fgw > fc).astype(float)
        if ind.sum() >= 10 and (1 - ind).sum() >= 15:
            Xs = np.column_stack([Xv, ind, ind * np.log(v["density"]/v["density"].median()),
                                  ind * np.log(v["ptot"]/v["ptot"].median())])
            bs, rs, _, r2s, rmses, _, _, _ = wls_fit(Xs, yv)
            aic_s = n283 * np.log(np.mean(rs**2)) + 2 * 9
            bic_s = n283 * np.log(np.mean(rs**2)) + np.log(n283) * 9
        else:
            aic_s, bic_s, rmses = np.nan, np.nan, np.nan
        hinge_rows.append(dict(f_c=float(fc), n_above=int(ind.sum()), gamma_hinge=float(bh[5]),
                               R2_hinge=float(r2h), rmse_hinge=float(rmseh), cv_grp_rmse=cvh["grp_rmse"],
                               aic_hinge=float(aic_h), bic_hinge=float(bic_h),
                               dBIC_vs_single=float(bic_h - bic_single),
                               aic_slope=float(aic_s), bic_slope=float(bic_s)))
    df_fgw = pd.DataFrame(hinge_rows)
    df_fgw.to_csv(os.path.join(DATA_DIR, "diiid_fgw_changepoint.csv"), index=False)
    best_fc = df_fgw.loc[df_fgw["bic_hinge"].idxmin()]
    # Fit best hinge with CR1 SE
    h_best = np.maximum(0.0, np.log(fgw / best_fc["f_c"]))
    Xh_best = np.column_stack([Xv, h_best])
    bh_b, rh_b, _, r2_hb, rmse_hb, _, _, _ = wls_fit(Xh_best, yv)
    cl_hb = cluster_robust_cov(Xh_best, rh_b, gv)
    # Also test f_GW > 1 dummy + hinge fixed at f_c = 1.0!
    Xh_1 = np.column_stack([Xv, np.maximum(0.0, np.log(fgw / 1.0))])
    bh_1, rh_1, _, r2_h1, rmse_h1, _, _, _ = wls_fit(Xh_1, yv)
    cl_h1 = cluster_robust_cov(Xh_1, rh_1, gv)
    print(f"\n[6. Broken f_GW Regime Check (n={n283}, f_GW>1: n={m_hi.sum()})]")
    print(f"  Single law (n=283) : aI={b_all[1]:+.3f}, aB={b_all[2]:+.3f}, an={b_all[3]:+.3f}, aP={b_all[4]:+.3f}, R2={r2_all:.4f}, RMSE={rmse_all:.4f}, BIC={bic_single:.1f}, CV_grp={cv_all['grp_rmse']:.4f}")
    print(f"  f_GW > 1 only (n={m_hi.sum()}): aI={b_hi[1]:+.3f}±{np.sqrt(cl_hi[1,1]):.2f}, aB={b_hi[2]:+.3f}±{np.sqrt(cl_hi[2,2]):.2f}, an={b_hi[3]:+.3f}±{np.sqrt(cl_hi[3,3]):.2f}, aP={b_hi[4]:+.3f}±{np.sqrt(cl_hi[4,4]):.2f}, R2={r2_hi:.4f}")
    print(f"  Hinge @ f_c=1.00   : gamma={bh_1[5]:+.3f}±{np.sqrt(cl_h1[5,5]):.3f}, an_low={bh_1[3]:+.3f}, an_hi={bh_1[3]+bh_1[5]:+.3f}, R2={r2_h1:.4f}, RMSE={rmse_h1:.4f}")
    print(f"  Best BIC hinge f_c={best_fc['f_c']:.3f} (n_above={int(best_fc['n_above'])}): gamma={bh_b[5]:+.3f}±{np.sqrt(cl_hb[5,5]):.3f}, "
          f"an_low={bh_b[3]:+.3f}, an_hi={bh_b[3]+bh_b[5]:+.3f}, R2={r2_hb:.4f}, RMSE={rmse_hb:.4f}, dBIC={best_fc['dBIC_vs_single']:+.1f}, CV_grp={best_fc['cv_grp_rmse']:.4f}")
    # Test mean residuals of single law in f_GW bins (and f_GW>1 vs <=1 for vrot, f_fast, n1rms, zeff)
    v["res_single"] = r_all
    bins_fgw = pd.cut(v["f_gw"], [0.3, 0.5, 0.7, 0.85, 1.0, 1.25, 2.0])
    fgw_prof = v.groupby(bins_fgw, observed=True).agg(
        n=("tauth", "count"), h98_med=("h98", "median"), h98_mean=("h98", "mean"),
        res_mean=("res_single", "mean"), f_fast_med=("f_fast", "median"),
        vrot_med=("v_rot,core", "median"), n1_med=("n1rms", "median"), zeff_med=("zefft6", "median")
    )
    print(fgw_prof.to_string())
    fgw_prof.to_csv(os.path.join(DATA_DIR, "diiid_fgw_binned_diagnostics.csv"))
    # Multiple-testing check across the 35-point f_c grid via Rademacher shot-cluster wild bootstrap (B=1000)
    def _sup_F_grid(X0, y_vec, fgw_vec, grid):
        b0, *_ = np.linalg.lstsq(X0, y_vec, rcond=None)
        rss0 = float(np.sum((y_vec - X0 @ b0)**2))
        fmax = 0.0
        n_obs = len(y_vec)
        for fc_g in grid:
            Xh_g = np.column_stack([X0, np.maximum(0.0, np.log(fgw_vec / fc_g))])
            bh_g, *_ = np.linalg.lstsq(Xh_g, y_vec, rcond=None)
            rss1 = float(np.sum((y_vec - Xh_g @ bh_g)**2))
            fval = ((rss0 - rss1) / 1.0) / (rss1 / (n_obs - Xh_g.shape[1]))
            if fval > fmax:
                fmax = fval
        return fmax

    yhat_s = Xv @ b_all
    supF_obs = _sup_F_grid(Xv, yv, fgw, fc_grid)
    rng_wb = np.random.default_rng(101)
    ug_v = np.unique(gv)
    shot_idx_v = np.searchsorted(ug_v, gv)
    B_wb = 1000
    supF_null = np.zeros(B_wb)
    for b_i in range(B_wb):
        signs = rng_wb.choice([-1.0, 1.0], size=len(ug_v))
        supF_null[b_i] = _sup_F_grid(Xv, yhat_s + r_all * signs[shot_idx_v], fgw, fc_grid)
    p_wb = float((np.sum(supF_null >= supF_obs) + 1) / (B_wb + 1))
    print(f"  Wild bootstrap (Rademacher shot-cluster, B={B_wb}): sup-F={supF_obs:.2f}, "
          f"null q95={np.quantile(supF_null, 0.95):.2f}, max_null={supF_null.max():.2f}, p={p_wb:.4f}")

    results["fgw_regime"] = {
        "n_all": int(n283), "n_gt1": int(m_hi.sum()),
        "single_all": {"beta": b_all.tolist(), "R2": float(r2_all), "rmse": float(rmse_all), "BIC": float(bic_single), "cv_grp": cv_all["grp_rmse"]},
        "gt1_only": {"beta": b_hi.tolist(), "se_cr1": np.sqrt(np.diag(cl_hi)).tolist(), "R2": float(r2_hi)},
        "hinge_fc1": {"beta": bh_1.tolist(), "se_cr1": np.sqrt(np.diag(cl_h1)).tolist(), "R2": float(r2_h1), "rmse": float(rmse_h1)},
        "best_hinge": {"f_c": float(best_fc["f_c"]), "n_above": int(best_fc["n_above"]), "beta": bh_b.tolist(),
                       "se_cr1": np.sqrt(np.diag(cl_hb)).tolist(), "R2": float(r2_hb), "rmse": float(rmse_hb),
                       "dBIC": float(best_fc["dBIC_vs_single"]), "cv_grp": float(best_fc["cv_grp_rmse"])},
        "wild_bootstrap": {"B": B_wb, "supF_obs": float(supF_obs),
                           "null_q95": float(np.quantile(supF_null, 0.95)),
                           "null_max": float(supF_null.max()), "p_value": p_wb},
    }

    # ------------------------------------------------------------------
    # 7. Dimensionless Conversion & Comparison to Marinoni et al. (2026)
    # ------------------------------------------------------------------
    # Build Connor-Taylor conversions for: Lunia-rep, OLS, Bayesian base, +vrot, +vrot+f_ech+zeff+n1+teti
    ct_models = {}
    for mlabel, bvec, cmat in [
        ("Lunia_2025_KDE_WLS", b_kde_log[1:5], cov_cl_kl[1:5, 1:5]),
        ("DIIID_OLS_n260", b_ols[1:5], cov_cl[1:5, 1:5]),
        ("DIIID_Bayes_Hier_n260", bh_base["mean"][1:5], np.cov(bh_base["flat_beta"][:, 1:5], rowvar=False)),
        ("DIIID_plus_vrot", wls_fit(np.column_stack([X_base, ext_f["log_vrot"]]), y_ef)[0][1:5],
         cluster_robust_cov(np.column_stack([X_base, ext_f["log_vrot"]]),
                            wls_fit(np.column_stack([X_base, ext_f["log_vrot"]]), y_ef)[1], g_ef)[1:5, 1:5]),
        ("DIIID_plus_vrot_fech_zeff_n1_teti", bh_ext["mean"][1:5], np.cov(bh_ext["flat_beta"][:, 1:5], rowvar=False)),
    ]:
        ct_models[mlabel] = connor_taylor_transform(bvec[0], bvec[1], bvec[2], bvec[3], cmat)
    # Also compute exact Marinoni 2026 engineering scaling conversion check (1.16, 0.16, 0.19, -0.75)
    ct_models["Marinoni2026_eng_rounded"] = connor_taylor_transform(1.16, 0.16, 0.19, -0.75)
    print("\n[7. Dimensionless Connor-Taylor Scaling vs Marinoni 2026]")
    print("  Ref Marinoni 2026 DIII-D eng : rho*=-1.97, nu*=-0.05, beta=-2.25, q=-4.81")
    print("  Ref Marinoni 2026 DIII-D scan: rho*=-2.0±0.7, nu*=+0.04±0.05 | TCV scan: nu*=+0.09±0.03")
    for k, d in ct_models.items():
        print(f"  {k:34s}: rho*={d['rho_star']:+.2f}±{d['sd_rho_star']:.2f}, nu*={d['nu_star']:+.2f}±{d['sd_nu_star']:.2f}, "
              f"beta={d['beta']:+.2f}±{d['sd_beta']:.2f}, q={d['q']:+.2f}±{d['sd_q']:.2f}, kad_res_a={d['kadomtsev_res_a']:+.2f}")

    # Direct dimensionless regression using global proxies (T_eff ~ W_th / (3 n V_p)):
    # V_p = 2 * pi^2 * R * a^2 * kappa_a
    Vp = 2.0 * np.pi**2 * ext_f["rsurf"].values * ext_f["aminor"].values**2 * ext_f["kappa_a"].values
    # n in 10^19 m^-3, W_th in MJ -> T_eff [keV] = W_th / (3 * n_19 * 10^19 * e * 10^3 * Vp) * 10^6 = W_th / (0.04806 * n * Vp)
    # Wait: (n_e + n_i) ~ 2*n_e, so W = 3 * n_e * T * Vp => T[keV] = W_MJ / (3 * n19 * 1.60218e-3 * Vp)
    T_eff = ext_f["wth_calc"].values / (3.0 * ext_f["density"].values * 1.60217663e-3 * Vp)
    rho_star = np.sqrt(T_eff) / (ext_f["bcentr"].values * ext_f["aminor"].values)
    nu_star = ext_f["eps"].values**(-2.5) * ext_f["density"].values * ext_f["q95"].values * ext_f["aminor"].values / (T_eff**2)
    beta_g = ext_f["density"].values * T_eff / (ext_f["bcentr"].values**2)
    # Sound speed c_s [km/s] ~ sqrt(2 T_keV / m_D) * 309.5 ~ 309.5 * sqrt(T_eff)
    c_s = 309.5 * np.sqrt(np.maximum(T_eff, 0.01))
    M_tor = ext_f["v_rot,core"].values / c_s
    # Note: because T_eff contains W_th, direct regression of B*tau on rho*,nu*,beta suffers ratio-EIV bias;
    # we also fit directly with core diagnostics (te_core, ti_core) as an independent check!
    T_core = 0.5 * (ext_f["te_core"].values + ext_f["ti_core"].values)
    rho_c = np.sqrt(T_core) / (ext_f["bcentr"].values * ext_f["aminor"].values)
    nu_c = ext_f["eps"].values**(-2.5) * ext_f["density"].values * ext_f["q95"].values * ext_f["aminor"].values / (T_core**2)
    beta_c = ext_f["density"].values * T_core / (ext_f["bcentr"].values**2)
    y_dim = np.log(ext_f["bcentr"].values * ext_f["tauth"].values)
    X_dim = np.column_stack([np.ones(len(ext_f)), np.log(rho_c), np.log(nu_c), np.log(beta_c),
                             np.log(ext_f["q95"]), np.log(ext_f["te_over_ti"]),
                             np.log(ext_f["zefft6"]), np.log(M_tor)])
    b_dim, r_dim, _, r2_dim, _, _, _, _ = wls_fit(X_dim, y_dim)
    cl_dim = cluster_robust_cov(X_dim, r_dim, g_ef)
    dim_names = ["lnC", "rho*_core", "nu*_core", "beta_core", "q95", "Te/Ti", "Zeff", "M_tor"]
    print(f"  Direct dimless fit (core T, n={len(ext_f)}, R2={r2_dim:.3f}, note EIV caveat):")
    for nm, bb, ss in zip(dim_names, b_dim, np.sqrt(np.diag(cl_dim))):
        print(f"    {nm:11s}: {bb:+.3f} ± {ss:.3f}")
    # Note range of dimensionless vars in DIII-D!
    for nm, arr in [("rho*_core", rho_c), ("nu*_core", nu_c), ("beta_core", beta_c), ("q95", ext_f["q95"].values), ("M_tor", M_tor), ("Zeff", ext_f["zefft6"].values)]:
        print(f"    range {nm:10s}: [{arr.min():.3g}, {arr.max():.3g}] (ratio={arr.max()/arr.min():.2f}x)")

    results["dimensionless"] = {
        "connor_taylor": ct_models,
        "direct_core_dimless": {"names": dim_names, "beta": b_dim.tolist(), "se_cr1": np.sqrt(np.diag(cl_dim)).tolist(), "R2": float(r2_dim)},
        "T_eff_keV_range": [float(T_eff.min()), float(T_eff.max())],
    }

    with open(os.path.join(DATA_DIR, "diiid_reanalysis_summary.json"), "w") as f:
        json.dump(results, f, indent=2)
    print("\nSaved diiid_reanalysis_summary.json and all CSV tables.")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Core statistical, phylogenetic (PGLS), and heteroskedastic scaling (Leitao MLE)
inference engine for PC-003861.

All methods are self-contained (NumPy/SciPy only) and validated against synthetic
ground-truth generators before running on empirical datasets.
"""
from __future__ import annotations

import math
import re
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy import linalg, optimize, stats


# =============================================================================
# 1. Pure-Python Newick Parser & Phylogenetic VCV Matrix Builder
# =============================================================================

class TreeNode:
    __slots__ = ("name", "length", "children", "parent")

    def __init__(self, name: str = "", length: float = 0.0, parent: Optional["TreeNode"] = None):
        self.name = name
        self.length = length
        self.children: List["TreeNode"] = []
        self.parent = parent


def parse_newick(newick_str: str) -> TreeNode:
    """Parse a standard Newick tree string into a TreeNode hierarchy."""
    s = newick_str.strip()
    if ";" in s:
        s = s[: s.index(";")]
    # Tokenize parentheses, commas, colons, and labels/numbers
    tokens = re.findall(r"\(|\)|,|;|'[^']*'|\"[^\"]*\"|[^(),;:\s]+|:", s)
    root = TreeNode()
    curr = root
    i = 0
    n = len(tokens)
    while i < n:
        tok = tokens[i]
        if tok == "(":
            child = TreeNode(parent=curr)
            curr.children.append(child)
            curr = child
            i += 1
        elif tok == ",":
            parent = curr.parent
            if parent is None:
                raise ValueError("Malformed Newick: comma at root level")
            sibling = TreeNode(parent=parent)
            parent.children.append(sibling)
            curr = sibling
            i += 1
        elif tok == ")":
            if curr.parent is None:
                raise ValueError("Malformed Newick: unmatched ')'")
            curr = curr.parent
            i += 1
        elif tok == ":":
            i += 1
            if i >= n:
                raise ValueError("Malformed Newick: dangling ':'")
            curr.length = float(tokens[i])
            i += 1
        else:
            lbl = tok.strip("'\"")
            curr.name = lbl
            i += 1
    return root


def tree_to_vcv(root: TreeNode, target_taxa: Optional[List[str]] = None) -> Tuple[List[str], np.ndarray]:
    """
    Compute the exact root-to-MRCA phylogenetic variance-covariance matrix C
    for the requested tip taxa (or all tips if target_taxa is None).
    Pruning to target_taxa preserves exact pairwise shared branch lengths.
    """
    # Collect tips and root-to-node paths
    tips: Dict[str, Tuple[List[TreeNode], List[float]]] = {}
    stack: List[Tuple[TreeNode, List[TreeNode], List[float]]] = [(root, [root], [0.0])]
    while stack:
        node, path, cum_dists = stack.pop()
        if not node.children:
            if node.name:
                tips[node.name] = (path, cum_dists)
        else:
            d0 = cum_dists[-1]
            for ch in node.children:
                stack.append((ch, path + [ch], cum_dists + [d0 + ch.length]))

    if target_taxa is None:
        taxa = sorted(tips.keys())
    else:
        taxa = [t for t in target_taxa if t in tips]

    m = len(taxa)
    if m == 0:
        raise ValueError("No target taxa matched tips in phylogenetic tree")

    # Map each node along kept paths to an integer ID for fast MRCA lookup
    paths = [tips[t][0] for t in taxa]
    dists = [tips[t][1] for t in taxa]
    node_depth: Dict[int, float] = {}
    path_ids: List[List[int]] = []
    for p, d in zip(paths, dists):
        ids = []
        for nd, dist_val in zip(p, d):
            nid = id(nd)
            node_depth[nid] = dist_val
            ids.append(nid)
        path_ids.append(ids)

    # Efficient O(m^2 * avg_depth) shared-prefix scan (m <= 1000 takes <0.1s)
    C = np.zeros((m, m), dtype=np.float64)
    for i in range(m):
        pi = path_ids[i]
        C[i, i] = dists[i][-1]
        for j in range(i + 1, m):
            pj = path_ids[j]
            k = 0
            lim = min(len(pi), len(pj))
            while k < lim and pi[k] == pj[k]:
                k += 1
            shared = node_depth[pi[k - 1]] if k > 0 else 0.0
            C[i, j] = shared
            C[j, i] = shared
    return taxa, C


# =============================================================================
# 2. OLS (HC3 robust) & Quadratic Curvature Regression
# =============================================================================

def ols_hc3(X: np.ndarray, y: np.ndarray) -> Dict[str, np.ndarray | float]:
    """Ordinary Least Squares with classical and MacKinnon-White HC3 robust SEs."""
    X = np.asarray(X, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    n, p = X.shape
    XtX_inv = linalg.inv(X.T @ X)
    beta = XtX_inv @ (X.T @ y)
    resid = y - X @ beta
    rss = float(resid @ resid)
    tss = float(((y - y.mean()) ** 2).sum())
    r2 = 1.0 - rss / tss if tss > 0 else np.nan
    s2 = rss / (n - p)
    cov_ols = s2 * XtX_inv
    se_ols = np.sqrt(np.diag(cov_ols))

    # Leverage h_ii and HC3 sandwich covariance
    H_diag = np.einsum("ij,jk,ik->i", X, XtX_inv, X)
    denom = np.maximum(1.0 - H_diag, 1e-8)
    w_hc3 = (resid / denom) ** 2
    meat = X.T @ (X * w_hc3[:, None])
    cov_hc3 = XtX_inv @ meat @ XtX_inv
    se_hc3 = np.sqrt(np.diag(cov_hc3))

    # Gaussian ML log-likelihood
    sigma2_ml = rss / n
    ll = -0.5 * n * (math.log(2.0 * math.pi * sigma2_ml) + 1.0)
    k_params = p + 1  # regression coefficients + variance
    aic = 2.0 * k_params - 2.0 * ll
    bic = k_params * math.log(n) - 2.0 * ll

    return {
        "n": n,
        "p": p,
        "beta": beta,
        "se_ols": se_ols,
        "se_hc3": se_hc3,
        "cov_hc3": cov_hc3,
        "resid": resid,
        "r2": r2,
        "sigma": math.sqrt(s2),
        "loglik": ll,
        "aic": aic,
        "bic": bic,
    }


def fit_power_law_ols_and_curvature(x_raw: np.ndarray, y_raw: np.ndarray) -> Dict[str, float]:
    """
    Fit linear log-log (ln Y = a + beta * ln X) and centered quadratic log-log
    (ln Y = a + b1 * z + b2 * z^2, z = ln X - mean(ln X)) models.
    Returns slopes, HC3 SEs, curvature p-value, Delta-BIC, and local slopes at
    the 10th, 50th, and 90th percentiles of X.
    """
    lx = np.log(np.asarray(x_raw, dtype=np.float64))
    ly = np.log(np.asarray(y_raw, dtype=np.float64))
    n = len(lx)
    lx_mean = float(lx.mean())
    z = lx - lx_mean

    lin = ols_hc3(np.column_stack([np.ones(n), lx]), ly)
    quad = ols_hc3(np.column_stack([np.ones(n), z, z ** 2]), ly)

    b1 = float(quad["beta"][1])
    b2 = float(quad["beta"][2])
    se_b2 = float(quad["se_hc3"][2])
    t_b2 = b2 / se_b2 if se_b2 > 0 else np.nan
    p_b2 = float(2.0 * stats.t.sf(abs(t_b2), df=n - 3))

    # F-test comparing quadratic vs linear
    rss_lin = float(np.sum(lin["resid"] ** 2))
    rss_quad = float(np.sum(quad["resid"] ** 2))
    f_stat = ((rss_lin - rss_quad) / 1.0) / (rss_quad / (n - 3)) if rss_quad > 0 else np.nan
    p_f = float(stats.f.sf(f_stat, 1, n - 3)) if np.isfinite(f_stat) else np.nan

    q10, q50, q90 = np.percentile(lx, [10, 50, 90])
    return {
        "n": n,
        "intercept": float(lin["beta"][0]),
        "beta": float(lin["beta"][1]),
        "se_ols": float(lin["se_ols"][1]),
        "se_hc3": float(lin["se_hc3"][1]),
        "r2": float(lin["r2"]),
        "sigma": float(lin["sigma"]),
        "bic_lin": float(lin["bic"]),
        "quad_b1_at_mean": b1,
        "quad_b2": b2,
        "quad_se_b2_hc3": se_b2,
        "quad_p_b2_hc3": p_b2,
        "quad_p_ftest": p_f,
        "bic_quad": float(quad["bic"]),
        "delta_bic_quad_minus_lin": float(quad["bic"] - lin["bic"]),
        "local_beta_p10": b1 + 2.0 * b2 * (q10 - lx_mean),
        "local_beta_p50": b1 + 2.0 * b2 * (q50 - lx_mean),
        "local_beta_p90": b1 + 2.0 * b2 * (q90 - lx_mean),
        "x_decades": float((lx.max() - lx.min()) / math.log(10.0)),
    }


# =============================================================================
# 3. Phylogenetic Generalized Least Squares (PGLS: BM, Pagel's lambda, OU)
# =============================================================================

def _gls_profile(X: np.ndarray, y: np.ndarray, V: np.ndarray, reml: bool = False) -> Dict[str, np.ndarray | float]:
    """Evaluate exact GLS regression & ML (or REML) log-likelihood for covariance V."""
    n, p = X.shape
    # Small jitter only if strictly needed for numerical Cholesky
    try:
        c, lower = linalg.cho_factor(V, lower=True, check_finite=False)
    except linalg.LinAlgError:
        eps = 1e-8 * float(np.mean(np.diag(V)))
        c, lower = linalg.cho_factor(V + eps * np.eye(n), lower=True, check_finite=False)

    logdet_V = 2.0 * float(np.sum(np.log(np.diag(c))))
    Vinv_X = linalg.cho_solve((c, lower), X, check_finite=False)
    Vinv_y = linalg.cho_solve((c, lower), y, check_finite=False)

    XtVinvX = X.T @ Vinv_X
    XtVinvX_inv = linalg.inv(XtVinvX)
    beta = XtVinvX_inv @ (X.T @ Vinv_y)
    resid = y - X @ beta
    Vinv_r = linalg.cho_solve((c, lower), resid, check_finite=False)
    quad = float(resid @ Vinv_r)

    if quad <= 0.0:
        quad = 1e-30

    sigma2_ml = quad / n
    sigma2_reml = quad / (n - p)
    ll_ml = -0.5 * (n * math.log(2.0 * math.pi * sigma2_ml) + logdet_V + n)
    if reml:
        sign, logdet_XtVinvX = np.linalg.slogdet(XtVinvX)
        ll_reml = -0.5 * ((n - p) * math.log(2.0 * math.pi * sigma2_reml) + logdet_V + logdet_XtVinvX + (n - p))
    else:
        ll_reml = np.nan

    cov_beta = sigma2_reml * XtVinvX_inv
    se_beta = np.sqrt(np.diag(cov_beta))

    # Generalized R^2 (comparing to intercept-only GLS with same V)
    ones = np.ones((n, 1))
    Vinv_1 = linalg.cho_solve((c, lower), ones, check_finite=False)
    mu0 = float((ones.T @ Vinv_y)[0] / (ones.T @ Vinv_1)[0, 0])
    r0 = y - mu0
    quad0 = float(r0 @ linalg.cho_solve((c, lower), r0, check_finite=False))
    r2_gls = 1.0 - quad / quad0 if quad0 > 0 else np.nan

    return {
        "n": n,
        "p": p,
        "beta": beta,
        "se": se_beta,
        "cov": cov_beta,
        "resid": resid,
        "sigma2_ml": sigma2_ml,
        "sigma2_reml": sigma2_reml,
        "loglik_ml": ll_ml,
        "loglik_reml": ll_reml,
        "r2_gls": r2_gls,
        "cho": (c, lower),
    }


def pgls_fit(
    X: np.ndarray,
    y: np.ndarray,
    C: np.ndarray,
    model: str = "lambda",
    reml: bool = False,
) -> Dict[str, np.ndarray | float | str]:
    """
    Fit PGLS under 'ols', 'bm' (Brownian Motion), 'lambda' (Pagel's lambda),
    or 'ou' (Ornstein-Uhlenbeck stationary correlation on tree distances).
    """
    X = np.asarray(X, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    C = np.asarray(C, dtype=np.float64)
    n, p = X.shape

    diag_C = np.diag(C)
    H = float(np.max(diag_C))
    # Normalize C by tree height H for numerical conditioning (scale cancels in GLS)
    C_norm = C / H if H > 0 else C.copy()
    diag_norm = np.diag(C_norm)

    if model == "ols":
        res = _gls_profile(X, y, np.eye(n), reml=reml)
        extra_k = 0
        param_val = 0.0
    elif model == "bm":
        res = _gls_profile(X, y, C_norm, reml=reml)
        extra_k = 0
        param_val = 1.0
    elif model == "lambda":
        def build_V_lam(lam: float) -> np.ndarray:
            V = lam * C_norm
            np.fill_diagonal(V, diag_norm)
            return V

        def neg_ll(lam: float) -> float:
            r = _gls_profile(X, y, build_V_lam(lam), reml=reml)
            return -float(r["loglik_reml"] if reml else r["loglik_ml"])

        # Coarse grid + bounded Brent refinement to avoid local minima
        grid = np.linspace(0.0, 1.0, 41)
        vals = [neg_ll(g) for g in grid]
        best_idx = int(np.argmin(vals))
        lo = grid[max(0, best_idx - 1)]
        hi = grid[min(len(grid) - 1, best_idx + 1)]
        opt = optimize.minimize_scalar(neg_ll, bounds=(lo, hi), method="bounded", options={"xatol": 1e-6})
        # Also evaluate endpoints 0 and 1 exactly
        candidates = [(float(opt.x), float(opt.fun)), (0.0, neg_ll(0.0)), (1.0, neg_ll(1.0))]
        param_val = min(candidates, key=lambda t: t[1])[0]
        res = _gls_profile(X, y, build_V_lam(param_val), reml=reml)
        extra_k = 1
    elif model == "ou":
        # Patristic distance matrix normalized by tree height H: d_ij = C_ii + C_jj - 2 C_ij
        D = diag_norm[:, None] + diag_norm[None, :] - 2.0 * C_norm
        D = np.maximum(D, 0.0)

        def build_V_ou(log_alpha: float) -> np.ndarray:
            alpha = math.exp(log_alpha)
            return np.exp(-alpha * D)

        def neg_ll(log_alpha: float) -> float:
            r = _gls_profile(X, y, build_V_ou(log_alpha), reml=reml)
            return -float(r["loglik_reml"] if reml else r["loglik_ml"])

        grid = np.linspace(-8.0, 5.0, 40)
        vals = [neg_ll(g) for g in grid]
        best_idx = int(np.argmin(vals))
        lo = grid[max(0, best_idx - 1)]
        hi = grid[min(len(grid) - 1, best_idx + 1)]
        opt = optimize.minimize_scalar(neg_ll, bounds=(lo, hi), method="bounded", options={"xatol": 1e-5})
        param_val = math.exp(float(opt.x))
        res = _gls_profile(X, y, np.exp(-param_val * D), reml=reml)
        extra_k = 1
    else:
        raise ValueError(f"Unknown PGLS model: {model}")

    k_params = p + 1 + extra_k
    ll = float(res["loglik_ml"])
    aic = 2.0 * k_params - 2.0 * ll
    bic = k_params * math.log(n) - 2.0 * ll
    out = {
        "model": model,
        "n": n,
        "p": p,
        "phylo_param": param_val,
        "beta": res["beta"],
        "se": res["se"],
        "cov": res["cov"],
        "r2_gls": float(res["r2_gls"]),
        "sigma_reml": math.sqrt(float(res["sigma2_reml"])),
        "loglik": ll,
        "aic": aic,
        "bic": bic,
    }
    return out


# =============================================================================
# 4. Leitao et al. (2016) Heteroskedastic Power-Law MLE & Taylor-Law Variance
# =============================================================================

def _numerical_hessian(func, theta: np.ndarray, eps: float = 1e-4) -> np.ndarray:
    """Central finite-difference Hessian of scalar function func(theta)."""
    k = len(theta)
    H = np.zeros((k, k), dtype=np.float64)
    f0 = func(theta)
    steps = eps * np.maximum(np.abs(theta), 1.0)
    for i in range(k):
        ei = np.zeros(k); ei[i] = steps[i]
        fp = func(theta + ei)
        fm = func(theta - ei)
        H[i, i] = (fp - 2.0 * f0 + fm) / (steps[i] ** 2)
        for j in range(i + 1, k):
            ej = np.zeros(k); ej[j] = steps[j]
            fpp = func(theta + ei + ej)
            fpm = func(theta + ei - ej)
            fmp = func(theta - ei + ej)
            fmm = func(theta - ei - ej)
            val = (fpp - fpm - fmp + fmm) / (4.0 * steps[i] * steps[j])
            H[i, j] = val
            H[j, i] = val
    return H


def leitao_mle_suite(N_raw: np.ndarray, Y_raw: np.ndarray) -> Dict[str, Dict[str, float]]:
    """
    Fit the full Leitao et al. (2016, RSOS) fluctuation-model suite on raw positive (N, Y):
      - LN_fixed_d2: Log-normal with constant log-variance (delta = 2*beta; equivalent to OLS on ln Y).
      - LN_free_d:   Log-normal with E[Y|N]=Y0*N^beta, Var(Y|N)=gamma*N^delta (free delta).
      - LN_beta1:    Linear scaling null (beta=1) with free delta for exact Delta-BIC nonlinearity test.
      - Gauss_free_d: Gaussian Y|N ~ Normal(Y0*N^beta, gamma*N^delta) directly comparable via BIC.

    To avoid numerical overflow/underflow, N is centered internally at N_ref = exp(mean(ln N)),
    and Y is scaled by Y_ref = exp(mean(ln Y)); log-likelihoods are transformed back to the exact
    unscaled Y coordinate via -n * ln(Y_ref) so all BICs are strictly comparable.
    """
    N = np.asarray(N_raw, dtype=np.float64)
    Y = np.asarray(Y_raw, dtype=np.float64)
    mask = (N > 0) & (Y > 0) & np.isfinite(N) & np.isfinite(Y)
    N, Y = N[mask], Y[mask]
    n = len(N)

    lnN = np.log(N)
    lnY = np.log(Y)
    lnN_ref = float(lnN.mean())
    lnY_ref = float(lnY.mean())
    u = lnN - lnN_ref
    y_sc = Y / math.exp(lnY_ref)
    ly_sc = lnY - lnY_ref
    jacobian_shift = -n * lnY_ref  # exact Jacobian to raw Y scale

    # OLS starting values on centered coordinates
    ols = ols_hc3(np.column_stack([np.ones(n), u]), ly_sc)
    a0_init = float(ols["beta"][0])
    b_init = float(ols["beta"][1])
    s2_init = float(np.var(ols["resid"], ddof=0))

    results: Dict[str, Dict[str, float]] = {}

    # 1. LN_fixed_d2 (homoskedastic log-normal: sigma^2 = const, E[Y|N] = exp(a + beta*u))
    # Since mu_i = a + beta*u - 0.5*s2, MLE has closed form: a_hat = a_ols + 0.5*s2_ml, beta_hat = b_ols
    ll_ln2 = -0.5 * n * (math.log(2.0 * math.pi * s2_init) + 1.0) - float(np.sum(ly_sc)) + jacobian_shift
    k_ln2 = 3
    results["LN_fixed_d2"] = {
        "n": n,
        "beta": b_init,
        "se_beta": float(ols["se_ols"][1]),
        "se_beta_hc3": float(ols["se_hc3"][1]),
        "delta": 2.0 * b_init,
        "se_delta": 2.0 * float(ols["se_ols"][1]),
        "loglik": ll_ln2,
        "aic": 2 * k_ln2 - 2 * ll_ln2,
        "bic": k_ln2 * math.log(n) - 2 * ll_ln2,
        "converged": 1.0,
    }

    # 2. LN_free_d: params = [a, beta, log_c0, phi] where phi = delta - 2*beta,
    # sigma_i^2 = ln(1 + c0 * exp(phi * u_i))
    def nll_ln_free(theta: np.ndarray) -> float:
        a, beta, log_c0, phi = theta
        eta = log_c0 + phi * u
        if np.any(eta > 40.0):
            return 1e12
        # stable log(1 + exp(eta))
        c_term = np.logaddexp(0.0, eta)
        if np.any(c_term < 1e-12):
            return 1e12
        mu = a + beta * u - 0.5 * c_term
        resid = ly_sc - mu
        val = 0.5 * np.sum(np.log(2.0 * math.pi * c_term) + (resid ** 2) / c_term) + float(np.sum(ly_sc))
        return float(val) if np.isfinite(val) else 1e12

    log_c0_init = math.log(max(math.expm1(s2_init), 1e-4))
    best_ln = None
    for phi_start in [-0.5, -0.2, 0.0, 0.2]:
        x0 = np.array([a0_init + 0.5 * s2_init, b_init, log_c0_init, phi_start])
        bounds = [(-10.0, 10.0), (-1.5, 2.5), (-15.0, 8.0), (-2.5, 2.5)]
        opt = optimize.minimize(nll_ln_free, x0, method="L-BFGS-B", bounds=bounds, options={"ftol": 1e-12, "gtol": 1e-8})
        if best_ln is None or opt.fun < best_ln.fun:
            best_ln = opt
    th = best_ln.x
    ll_lnf = -float(best_ln.fun) + jacobian_shift
    H = _numerical_hessian(nll_ln_free, th, eps=1e-4)
    try:
        cov = linalg.inv(H)
        se_beta_f = math.sqrt(max(cov[1, 1], 0.0))
        # delta = 2*beta + phi -> Var(delta) = 4*V_bb + V_pp + 4*V_bp
        var_d = 4.0 * cov[1, 1] + cov[3, 3] + 4.0 * cov[1, 3]
        se_delta_f = math.sqrt(max(var_d, 0.0))
    except Exception:
        se_beta_f, se_delta_f = np.nan, np.nan
    k_lnf = 4
    results["LN_free_d"] = {
        "n": n,
        "beta": float(th[1]),
        "se_beta": se_beta_f,
        "delta": float(2.0 * th[1] + th[3]),
        "se_delta": se_delta_f,
        "phi_delta_minus_2beta": float(th[3]),
        "loglik": ll_lnf,
        "aic": 2 * k_lnf - 2 * ll_lnf,
        "bic": k_lnf * math.log(n) - 2 * ll_lnf,
        "converged": float(best_ln.success),
    }

    # 3. LN_beta1 (null model beta = 1 with free delta)
    def nll_ln_b1(theta3: np.ndarray) -> float:
        a, log_c0, phi = theta3
        return nll_ln_free(np.array([a, 1.0, log_c0, phi]))

    best_b1 = None
    for phi_start in [-0.4, 0.0, 0.2]:
        x0 = np.array([a0_init + 0.5 * s2_init, log_c0_init, phi_start])
        bounds = [(-10.0, 10.0), (-15.0, 8.0), (-2.5, 2.5)]
        opt = optimize.minimize(nll_ln_b1, x0, method="L-BFGS-B", bounds=bounds, options={"ftol": 1e-12})
        if best_b1 is None or opt.fun < best_b1.fun:
            best_b1 = opt
    ll_b1 = -float(best_b1.fun) + jacobian_shift
    k_b1 = 3
    results["LN_beta1"] = {
        "n": n,
        "beta": 1.0,
        "delta": float(2.0 + best_b1.x[2]),
        "loglik": ll_b1,
        "aic": 2 * k_b1 - 2 * ll_b1,
        "bic": k_b1 * math.log(n) - 2 * ll_b1,
        "delta_bic_vs_free": float((k_b1 * math.log(n) - 2 * ll_b1) - results["LN_free_d"]["bic"]),
        "converged": float(best_b1.success),
    }

    # 4. Gauss_free_d: Y_sc ~ Normal(exp(a + beta*u), exp(log_g + delta*u))
    def nll_gauss_free(theta: np.ndarray) -> float:
        a, beta, log_g, delta = theta
        log_mu = a + beta * u
        log_var = log_g + delta * u
        if np.any(log_mu > 40.0) or np.any(log_var > 40.0) or np.any(log_var < -40.0):
            return 1e12
        mu = np.exp(log_mu)
        var = np.exp(log_var)
        val = 0.5 * np.sum(math.log(2.0 * math.pi) + log_var + ((y_sc - mu) ** 2) / var)
        return float(val) if np.isfinite(val) else 1e12

    log_g_init = math.log(max(float(np.var(y_sc - np.exp(a0_init + b_init * u))), 1e-6))
    best_g = None
    for d_start in [1.0, 1.5, 2.0 * b_init]:
        x0 = np.array([a0_init, b_init, log_g_init, d_start])
        bounds = [(-10.0, 10.0), (-1.5, 2.5), (-20.0, 20.0), (-2.0, 3.5)]
        opt = optimize.minimize(nll_gauss_free, x0, method="L-BFGS-B", bounds=bounds, options={"ftol": 1e-12})
        if best_g is None or opt.fun < best_g.fun:
            best_g = opt
    thg = best_g.x
    ll_gf = -float(best_g.fun) + jacobian_shift
    Hg = _numerical_hessian(nll_gauss_free, thg, eps=1e-4)
    try:
        covg = linalg.inv(Hg)
        se_beta_g = math.sqrt(max(covg[1, 1], 0.0))
        se_delta_g = math.sqrt(max(covg[3, 3], 0.0))
    except Exception:
        se_beta_g, se_delta_g = np.nan, np.nan
    k_gf = 4
    results["Gauss_free_d"] = {
        "n": n,
        "beta": float(thg[1]),
        "se_beta": se_beta_g,
        "delta": float(thg[3]),
        "se_delta": se_delta_g,
        "loglik": ll_gf,
        "aic": 2 * k_gf - 2 * ll_gf,
        "bic": k_gf * math.log(n) - 2 * ll_gf,
        "converged": float(best_g.success),
    }

    return results


# =============================================================================
# 5. Bootstrap Engine (Pairs Bootstrap + Phylogenetic Parametric/Residual Bootstrap)
# =============================================================================

def bootstrap_ols_slope(
    x_raw: np.ndarray,
    y_raw: np.ndarray,
    B: int = 5000,
    seed: int = 42,
) -> np.ndarray:
    """Fast vectorized pairs bootstrap of log-log OLS slope."""
    rng = np.random.default_rng(seed)
    lx = np.log(np.asarray(x_raw, dtype=np.float64))
    ly = np.log(np.asarray(y_raw, dtype=np.float64))
    n = len(lx)
    out = np.empty(B, dtype=np.float64)
    chunk = 1000
    for start in range(0, B, chunk):
        m = min(chunk, B - start)
        idx = rng.integers(0, n, size=(m, n))
        xb = lx[idx]
        yb = ly[idx]
        xm = xb.mean(axis=1, keepdims=True)
        ym = yb.mean(axis=1, keepdims=True)
        dx = xb - xm
        dy = yb - ym
        out[start : start + m] = np.sum(dx * dy, axis=1) / np.sum(dx * dx, axis=1)
    return out


def bootstrap_pgls_slope(
    X: np.ndarray,
    y: np.ndarray,
    C: np.ndarray,
    lam_hat: float,
    B: int = 5000,
    seed: int = 42,
) -> np.ndarray:
    """
    Semi-parametric phylogenetic whitened-residual bootstrap for PGLS slope (column 1 of X).
    Holds V(lam_hat) fixed, whitens residuals z = L^{-1}(y - X beta_hat), resamples z*
    with replacement, reconstructs y* = X beta_hat + L z*, and refits GLS in closed form.
    """
    rng = np.random.default_rng(seed)
    X = np.asarray(X, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    n = len(y)
    H = float(np.max(np.diag(C)))
    C_norm = C / H
    V = lam_hat * C_norm
    np.fill_diagonal(V, np.diag(C_norm))
    L = linalg.cholesky(V, lower=True)
    # Precompute whitened design matrix Xw = L^{-1} X and hat projector P_beta = (Xw^T Xw)^{-1} Xw^T
    Xw = linalg.solve_triangular(L, X, lower=True)
    yw = linalg.solve_triangular(L, y, lower=True)
    P_beta = linalg.inv(Xw.T @ Xw) @ Xw.T
    beta_hat = P_beta @ yw
    zw = yw - Xw @ beta_hat
    zw = zw - zw.mean()  # center whitened residuals

    # Since yw* = Xw beta_hat + zw*, beta* = beta_hat + P_beta @ zw*
    p_slope = P_beta[1, :]  # row corresponding to log(Mass) slope
    out = np.empty(B, dtype=np.float64)
    chunk = 1000
    for start in range(0, B, chunk):
        m = min(chunk, B - start)
        idx = rng.integers(0, n, size=(m, n))
        z_star = zw[idx]
        out[start : start + m] = beta_hat[1] + z_star @ p_slope
    return out


def bootstrap_pgls_reest_lambda(
    X: np.ndarray,
    y: np.ndarray,
    C: np.ndarray,
    B: int = 1000,
    seed: int = 777,
) -> Dict[str, np.ndarray | float]:
    """
    Full parametric PGLS bootstrap re-estimating Pagel's lambda by MLE on every replicate,
    using exact O(n) spectral factorization of the phylogenetic correlation matrix
    M = D^{-1/2} C D^{-1/2} so V(lam) = D^{1/2} Q diag(lam*mu + 1 - lam) Q^T D^{1/2}.
    """
    X = np.asarray(X, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    C = np.asarray(C, dtype=np.float64)
    n = len(y)
    fit0 = pgls_fit(X, y, C, model="lambda")
    lam0 = float(fit0["phylo_param"])
    beta0 = fit0["beta"]

    d_diag = np.diag(C)
    d_sqrt = np.sqrt(d_diag)
    inv_d_sqrt = 1.0 / d_sqrt
    M = (C * inv_d_sqrt[:, None]) * inv_d_sqrt[None, :]
    eigvals, Q = linalg.eigh(M)
    eigvals = np.maximum(eigvals, 1e-12)
    QtX = Q.T @ (X * inv_d_sqrt[:, None])
    logdet_D = float(np.sum(np.log(d_diag)))

    V0 = lam0 * C
    np.fill_diagonal(V0, d_diag)
    L0 = linalg.cholesky(V0, lower=True)
    resid0 = y - X @ beta0
    z0 = linalg.solve_triangular(L0, resid0, lower=True)
    sigma2_ml = float(z0 @ z0) / n

    def _fit_fast(y_vec: np.ndarray) -> Tuple[float, float]:
        Qty = Q.T @ (y_vec * inv_d_sqrt)

        def neg_ll(lam: float) -> float:
            dlam = lam * eigvals + (1.0 - lam)
            w = 1.0 / dlam
            XtWX = QtX.T @ (w[:, None] * QtX)
            XtWy = QtX.T @ (w * Qty)
            b = linalg.solve(XtWX, XtWy, assume_a="pos")
            r = Qty - QtX @ b
            rss = float(np.sum(w * r * r))
            return 0.5 * (n * math.log(rss / n) + logdet_D + float(np.sum(np.log(dlam))))

        res = optimize.minimize_scalar(neg_ll, bounds=(1e-6, 1.0 - 1e-6), method="bounded", options={"xatol": 1e-5})
        lam_b = float(res.x)
        w = 1.0 / (lam_b * eigvals + (1.0 - lam_b))
        b = linalg.solve(QtX.T @ (w[:, None] * QtX), QtX.T @ (w * Qty), assume_a="pos")
        return lam_b, float(b[1])

    rng = np.random.default_rng(seed)
    b_draws = np.empty(B, dtype=np.float64)
    l_draws = np.empty(B, dtype=np.float64)
    mu0 = X @ beta0
    sd0 = math.sqrt(sigma2_ml)
    for b in range(B):
        ysim = mu0 + sd0 * (L0 @ rng.standard_normal(n))
        l_draws[b], b_draws[b] = _fit_fast(ysim)

    return {
        "B": int(B),
        "beta_draws": b_draws,
        "lam_draws": l_draws,
        "beta_mean": float(b_draws.mean()),
        "beta_sd": float(b_draws.std(ddof=1)),
        "beta_ci95_lo": float(np.percentile(b_draws, 2.5)),
        "beta_ci95_hi": float(np.percentile(b_draws, 97.5)),
        "lam_mean": float(l_draws.mean()),
        "lam_sd": float(l_draws.std(ddof=1)),
        "lam_ci95_lo": float(np.percentile(l_draws, 2.5)),
        "lam_ci95_hi": float(np.percentile(l_draws, 97.5)),
    }


def ols_cluster_cr1(x: np.ndarray, y: np.ndarray, clusters: np.ndarray) -> Dict[str, float]:
    """Simple OLS y = a + b*x with both HC3 and CR1 cluster-robust standard errors."""
    x = np.asarray(x, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    clusters = np.asarray(clusters)
    X = np.column_stack([np.ones(len(x)), x])
    hc3 = ols_hc3(X, y)
    beta = hc3["beta"]
    e = hc3["resid"]
    XtX_inv = linalg.inv(X.T @ X)
    n, k = X.shape
    uniq = np.unique(clusters)
    G = len(uniq)
    meat = np.zeros((k, k), dtype=np.float64)
    for g in uniq:
        m = clusters == g
        sg = X[m].T @ e[m]
        meat += np.outer(sg, sg)
    scale = (G / (G - 1.0)) * ((n - 1.0) / (n - k))
    cov_cr1 = scale * (XtX_inv @ meat @ XtX_inv)
    return {
        "n": int(n),
        "n_clusters": int(G),
        "beta": float(beta[1]),
        "se_hc3": float(hc3["se_hc3"][1]),
        "se_cluster_cr1": float(math.sqrt(cov_cr1[1, 1])),
        "r2": float(hc3["r2"]),
    }


def pic_bm_regression(
    root: TreeNode, taxa: List[str], x: np.ndarray, y: np.ndarray
) -> Dict[str, float]:
    """
    Independent Felsenstein (1985) Phylogenetic Independent Contrasts (PIC)
    post-order pruning algorithm (zero VCV construction or matrix inversion).
    Sequentially resolves polytomies via zero-length internal edges, which is
    algebraically identical to Brownian-Motion PGLS (Garland & Ives 2000).
    """
    x_map = {t: float(v) for t, v in zip(taxa, x)}
    y_map = {t: float(v) for t, v in zip(taxa, y)}
    cx_list: List[float] = []
    cy_list: List[float] = []

    def _prune(node: TreeNode) -> Optional[Tuple[float, float, float]]:
        if not node.children:
            if node.name in x_map:
                return (x_map[node.name], y_map[node.name], float(node.length))
            return None
        active: List[Tuple[float, float, float]] = []
        for ch in node.children:
            res = _prune(ch)
            if res is not None:
                active.append(res)
        if not active:
            return None
        if len(active) == 1:
            xm, ym, vm = active[0]
            return (xm, ym, vm + float(node.length))
        xm, ym, vm = active[0]
        for x2, y2, v2 in active[1:]:
            vsum = vm + v2
            if vsum <= 0.0:
                raise ValueError("Zero-variance phylogenetic contrast encountered")
            sd = math.sqrt(vsum)
            cx_list.append((xm - x2) / sd)
            cy_list.append((ym - y2) / sd)
            w1 = v2 / vsum
            w2 = vm / vsum
            xm = w1 * xm + w2 * x2
            ym = w1 * ym + w2 * y2
            vm = (vm * v2) / vsum
        return (xm, ym, vm + float(node.length))

    root_state = _prune(root)
    if root_state is None or len(cx_list) < 2:
        raise ValueError("Insufficient matched taxa for PIC regression")
    cx = np.asarray(cx_list, dtype=np.float64)
    cy = np.asarray(cy_list, dtype=np.float64)
    denom = float(np.dot(cx, cx))
    beta = float(np.dot(cx, cy) / denom)
    resid = cy - beta * cx
    s2 = float(np.dot(resid, resid) / (len(cx) - 1))
    se_beta = math.sqrt(s2 / denom)
    x_root, y_root, _ = root_state
    intercept = float(y_root - beta * x_root)
    return {
        "n_contrasts": float(len(cx)),
        "beta": beta,
        "se": se_beta,
        "intercept": intercept,
    }


# =============================================================================
# 6. Synthetic Ground-Truth Validation Suite
# =============================================================================

def run_synthetic_validation() -> Dict[str, Dict[str, float]]:
    """
    Validate Newick->VCV, PGLS (BM, Pagel's lambda, OU), and Leitao heteroskedastic MLE
    on synthetic datasets with known true parameters.
    """
    rng = np.random.default_rng(202603861)
    report: Dict[str, Dict[str, float]] = {}

    # --- Test A: Hand-constructed Newick tree exact VCV check ---
    nwk = "((A:2.0,B:2.0):3.0,(C:1.0,D:1.0):4.0);"
    taxa, C = tree_to_vcv(parse_newick(nwk), ["A", "B", "C", "D"])
    expected_C = np.array([
        [5.0, 3.0, 0.0, 0.0],
        [3.0, 5.0, 0.0, 0.0],
        [0.0, 0.0, 5.0, 4.0],
        [0.0, 0.0, 4.0, 5.0],
    ])
    vcv_err = float(np.max(np.abs(C - expected_C)))
    report["newick_vcv_check"] = {"max_abs_error": vcv_err, "passed": float(vcv_err < 1e-12)}

    # --- Test B: PGLS Pagel's lambda ground-truth recovery (n=250 ultrametric coalescent-like tree) ---
    # Construct a realistic hierarchical ultrametric tree with 250 tips (5 clades x 5 subclades x 10 tips)
    clade_strs = []
    idx = 0
    for c in range(5):
        sub_strs = []
        for sc in range(5):
            tips_s = []
            for t in range(10):
                tips_s.append(f"sp_{idx}:20.0")
                idx += 1
            sub_strs.append("(" + ",".join(tips_s) + "):30.0")
        clade_strs.append("(" + ",".join(sub_strs) + "):50.0")
    synth_nwk = "(" + ",".join(clade_strs) + ");"
    taxa_s, C_s = tree_to_vcv(parse_newick(synth_nwk))
    n = len(taxa_s)
    true_beta = 0.720
    true_lam = 0.850
    true_sigma = 0.30
    H_s = float(np.max(np.diag(C_s)))
    Cn = C_s / H_s
    V_true = true_lam * Cn
    np.fill_diagonal(V_true, np.diag(Cn))
    L_true = linalg.cholesky(V_true, lower=True)
    # Correlated predictor X (phylogenetically structured body mass!)
    x = 2.0 * (L_true @ rng.standard_normal(n))
    eps = true_sigma * (L_true @ rng.standard_normal(n))
    y = 1.5 + true_beta * x + eps
    X = np.column_stack([np.ones(n), x])
    fit_lam = pgls_fit(X, y, C_s, model="lambda")
    fit_ols = pgls_fit(X, y, C_s, model="ols")
    report["pgls_lambda_recovery"] = {
        "true_beta": true_beta,
        "est_beta_pgls": float(fit_lam["beta"][1]),
        "se_beta_pgls": float(fit_lam["se"][1]),
        "beta_z_err": abs(float(fit_lam["beta"][1]) - true_beta) / float(fit_lam["se"][1]),
        "true_lambda": true_lam,
        "est_lambda": float(fit_lam["phylo_param"]),
        "delta_bic_ols_minus_pgls": float(fit_ols["bic"] - fit_lam["bic"]),
        "passed": float(abs(float(fit_lam["beta"][1]) - true_beta) < 3.0 * float(fit_lam["se"][1])
                        and abs(float(fit_lam["phylo_param"]) - true_lam) < 0.15
                        and fit_lam["bic"] < fit_ols["bic"] - 20.0),
    }

    # --- Test C: Leitao heteroskedastic Log-Normal MLE ground-truth recovery (n=500, delta < 2*beta) ---
    n_u = 500
    N_syn = np.exp(rng.uniform(math.log(5e4), math.log(2e7), size=n_u))
    true_beta_u = 0.8333
    true_delta_u = 1.35  # strong heteroskedasticity: delta < 2*beta (variance shrinks relative to mean^2)
    true_Y0 = 0.05
    true_c0 = 0.12 * (1e6 ** (2 * true_beta_u - true_delta_u))
    mu_mean = true_Y0 * (N_syn ** true_beta_u)
    sig2_i = np.log(1.0 + true_c0 * (N_syn ** (true_delta_u - 2.0 * true_beta_u)))
    Y_syn = np.exp(np.log(mu_mean) - 0.5 * sig2_i + np.sqrt(sig2_i) * rng.standard_normal(n_u))
    lsuite = leitao_mle_suite(N_syn, Y_syn)
    ln_f = lsuite["LN_free_d"]
    ln_2 = lsuite["LN_fixed_d2"]
    report["leitao_mle_recovery"] = {
        "true_beta": true_beta_u,
        "est_beta_mle": float(ln_f["beta"]),
        "se_beta_mle": float(ln_f["se_beta"]),
        "est_beta_ols": float(ln_2["beta"]),
        "true_delta": true_delta_u,
        "est_delta_mle": float(ln_f["delta"]),
        "se_delta_mle": float(ln_f["se_delta"]),
        "delta_bic_fixed_minus_free": float(ln_2["bic"] - ln_f["bic"]),
        "passed": float(abs(float(ln_f["beta"]) - true_beta_u) < 3.0 * float(ln_f["se_beta"])
                        and abs(float(ln_f["delta"]) - true_delta_u) < 3.0 * float(ln_f["se_delta"])
                        and ln_f["bic"] < ln_2["bic"] - 10.0),
    }

    # --- Test D: Independent Felsenstein (1985) PIC pruning vs PGLS-BM exact equivalence ---
    synth_root = parse_newick(synth_nwk)
    fit_bm_s = pgls_fit(X, y, C_s, model="bm")
    pic_s = pic_bm_regression(synth_root, taxa_s, x, y)
    pic_beta_err = abs(float(fit_bm_s["beta"][1]) - pic_s["beta"])
    pic_se_err = abs(float(fit_bm_s["se"][1]) - pic_s["se"])
    pic_int_err = abs(float(fit_bm_s["beta"][0]) - pic_s["intercept"])
    report["pic_pgls_bm_equivalence"] = {
        "n_contrasts": pic_s["n_contrasts"],
        "beta_abs_diff": pic_beta_err,
        "se_abs_diff": pic_se_err,
        "intercept_abs_diff": pic_int_err,
        "passed": float(pic_beta_err < 1e-12 and pic_se_err < 1e-12 and pic_int_err < 1e-11),
    }

    return report


if __name__ == "__main__":
    import json
    res = run_synthetic_validation()
    print(json.dumps(res, indent=2))
    assert all(v["passed"] == 1.0 for v in res.values()), "Synthetic validation failed!"
    print("ALL SYNTHETIC VALIDATION TESTS PASSED.")

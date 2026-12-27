#!/usr/bin/env python3
"""
Standalone phylogenetic tree parser (NEXUS/Newick) and exact PGLS engine
(OLS, BM, Pagel's lambda, Ornstein-Uhlenbeck) using only numpy and scipy.

Matches R's caper::pgls / nlme::gls conventions:
- ML for model comparison (AICc, LRT across different fixed effects).
- REML optionally available for unbiased covariance-parameter estimation.
- Finite-sample unbiased sigma^2 = RSS / (n - p) for SEs, t-tests, F-tests.
"""

from __future__ import annotations

import re
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy import linalg, optimize, stats


# ---------------------------------------------------------------------------
# Minimal, robust NEXUS / Newick tree parser
# ---------------------------------------------------------------------------

class Node:
    __slots__ = ("name", "length", "children", "parent", "depth", "idx")

    def __init__(self, name: str = "", length: float = 0.0, parent: Optional["Node"] = None):
        self.name = name
        self.length = length
        self.children: List["Node"] = []
        self.parent = parent
        self.depth: float = 0.0
        self.idx: int = -1


def _strip_comments(text: str) -> str:
    """Remove Newick/NEXUS [...] comments while supporting nested brackets."""
    out = []
    depth = 0
    for ch in text:
        if ch == "[":
            depth += 1
        elif ch == "]":
            if depth > 0:
                depth -= 1
        elif depth == 0:
            out.append(ch)
    return "".join(out)


def parse_nexus_tree(path: str) -> Tuple[Node, List[Node]]:
    """Parse the first tree from a NEXUS file (supporting Translate blocks and [&...] comments)."""
    raw = open(path, "r", encoding="utf-8", errors="replace").read()

    # Optional Translate block (e.g. Alvarez-Carretero 2022 or posterior sets)
    translate: Dict[str, str] = {}
    m_tr = re.search(r"\btranslate\b(.*?);", raw, flags=re.IGNORECASE | re.DOTALL)
    if m_tr:
        body = _strip_comments(m_tr.group(1))
        for item in body.split(","):
            item = item.strip()
            if not item:
                continue
            parts = item.split(None, 1)
            if len(parts) == 2:
                k, v = parts[0].strip(), parts[1].strip().strip("'\"")
                translate[k] = v

    # Extract first tree statement inside Trees block
    m_tree = re.search(r"\btree\b[^=]*=\s*(?:\[[^\]]*\]\s*)*(\(.*?;)", raw, flags=re.IGNORECASE | re.DOTALL)
    if not m_tree:
        raise ValueError(f"Could not find a Newick tree statement in {path}")
    newick = _strip_comments(m_tree.group(1)).strip()
    if newick.endswith(";"):
        newick = newick[:-1]

    root, tips = parse_newick(newick, translate=translate)
    return root, tips


def parse_newick(newick: str, translate: Optional[Dict[str, str]] = None) -> Tuple[Node, List[Node]]:
    """Iterative Newick parser (safe for deep trees of 6,000+ species)."""
    n = len(newick)
    i = 0
    root: Optional[Node] = None
    stack: List[Node] = []
    tips: List[Node] = []
    cur: Optional[Node] = None

    def read_token() -> str:
        nonlocal i
        if i < n and newick[i] in ("'", '"'):
            q = newick[i]
            i += 1
            start = i
            while i < n and newick[i] != q:
                i += 1
            tok = newick[start:i]
            i += 1
            return tok
        start = i
        while i < n and newick[i] not in "(),:;":
            i += 1
        return newick[start:i].strip()

    def attach_length(node: Node) -> None:
        nonlocal i
        if i < n and newick[i] == ":":
            i += 1
            tok = read_token()
            if tok:
                node.length = float(tok)

    while i < n:
        ch = newick[i]
        if ch.isspace():
            i += 1
        elif ch == "(":
            node = Node(parent=stack[-1] if stack else None)
            if stack:
                stack[-1].children.append(node)
            else:
                root = node
            stack.append(node)
            i += 1
        elif ch == ",":
            i += 1
        elif ch == ")":
            node = stack.pop()
            i += 1
            # Optional internal label
            if i < n and newick[i] not in "(),:;":
                node.name = read_token()
            attach_length(node)
            cur = node
        elif ch == ":":
            if cur is not None:
                attach_length(cur)
            else:
                i += 1
        else:
            tok = read_token()
            if tok:
                if translate and tok in translate:
                    tok = translate[tok]
                node = Node(name=tok, parent=stack[-1] if stack else None)
                if stack:
                    stack[-1].children.append(node)
                else:
                    root = node
                tips.append(node)
                cur = node
                attach_length(node)

    if root is None:
        raise ValueError("Failed to parse Newick tree: empty root")

    # Compute root-to-node depths iteratively
    root.depth = 0.0
    q = [root]
    while q:
        u = q.pop()
        for c in u.children:
            c.depth = u.depth + max(0.0, c.length)
            q.append(c)

    return root, tips


def normalize_species_label(label: str, tree_kind: str = "auto") -> str:
    """Map tree tip label to canonical 'genus species' lowercase."""
    s = label.strip().strip("'\"")
    s = s.lstrip("_")
    parts = re.split(r"[\s_]+", s)
    if len(parts) >= 2:
        return f"{parts[0].lower()} {parts[1].lower()}"
    return s.lower()


def build_vcv_matrix(
    root: Node,
    tips: List[Node],
    species_to_tip: Dict[str, Node],
    ordered_species: Sequence[str],
    normalize: bool = True,
) -> Tuple[np.ndarray, Dict[str, float]]:
    """
    Build exact phylogenetic variance-covariance matrix C (root-to-MRCA depth)
    for ordered_species in O(n * tree_depth) using ancestor chains on the pruned subtree.
    """
    n = len(ordered_species)
    selected = [species_to_tip[sp] for sp in ordered_species]

    # Collect ancestor chains (as tuples of node ids & depths) only along paths to root
    # First mark all nodes on paths from selected tips to root
    # Assign compact integer ids to visited nodes
    node_id: Dict[int, int] = {}
    node_depth: List[float] = []
    node_parent_id: List[int] = []

    def get_id(nd: Node) -> int:
        key = id(nd)
        if key not in node_id:
            nid = len(node_depth)
            node_id[key] = nid
            node_depth.append(nd.depth)
            node_parent_id.append(-1)
        return node_id[key]

    tip_ids = np.empty(n, dtype=np.int32)
    tip_depths = np.empty(n, dtype=np.float64)
    for idx, nd in enumerate(selected):
        cur = nd
        nid = get_id(cur)
        tip_ids[idx] = nid
        tip_depths[idx] = cur.depth
        while cur.parent is not None:
            p = cur.parent
            already = id(p) in node_id
            pid = get_id(p)
            node_parent_id[nid] = pid
            if already:
                break
            cur = p
            nid = pid

    # Find root id (parent == -1) and subtract root's effective MRCA depth of selected tips
    # to remove any outgroup stem (e.g. _Anolis_carolinensis in Upham 2019).
    chains: List[List[int]] = []
    for idx in range(n):
        ch = []
        u = int(tip_ids[idx])
        while u != -1:
            ch.append(u)
            u = node_parent_id[u]
        ch.reverse()
        chains.append(ch)

    # Common prefix = shared stem from global root to crown MRCA of selected species
    min_len = min(len(ch) for ch in chains)
    lca_idx = 0
    for k in range(min_len):
        v = chains[0][k]
        if all(ch[k] == v for ch in chains):
            lca_idx = k
        else:
            break
    crown_depth = node_depth[chains[0][lca_idx]]

    # Build pruned tree adjacency for fast Euler / LCA or simple ancestor-set sweep
    # For n ~ 500-900, iterative parent marking or sparse depth matrix is < 0.05 s!
    # Actually: accumulate C directly by walking each edge? No, walking each internal node
    # with its descendant tip list takes O(n^2) total operations and is super clean!
    children_map: Dict[int, List[int]] = {}
    for ch in chains:
        for k in range(lca_idx, len(ch) - 1):
            p, c = ch[k], ch[k + 1]
            lst = children_map.get(p)
            if lst is None:
                children_map[p] = [c]
            elif c not in lst:
                lst.append(c)

    # Map node -> list of tip indices under it (using post-order traversal)
    crown_id = chains[0][lca_idx]
    tip_at_node: Dict[int, List[int]] = {}
    for idx in range(n):
        tip_at_node.setdefault(int(tip_ids[idx]), []).append(idx)

    order: List[int] = []
    st = [crown_id]
    while st:
        u = st.pop()
        order.append(u)
        for c in children_map.get(u, ()):
            st.append(c)

    C = np.zeros((n, n), dtype=np.float64)
    sub_tips: Dict[int, np.ndarray] = {}
    for u in reversed(order):
        du = node_depth[u] - crown_depth
        child_lists = [sub_tips[c] for c in children_map.get(u, ())]
        if u in tip_at_node:
            own = np.array(tip_at_node[u], dtype=np.int32)
            for t in own:
                C[t, t] = du
            child_lists.append(own)
        # For every pair of distinct child subtrees, MRCA is u -> depth du
        for a in range(len(child_lists)):
            la = child_lists[a]
            for b in range(a + 1, len(child_lists)):
                lb = child_lists[b]
                C[np.ix_(la, lb)] = du
                C[np.ix_(lb, la)] = du
        sub_tips[u] = np.concatenate(child_lists) if len(child_lists) > 1 else child_lists[0]

    # Symmetrize & measure ultrametricity
    C = 0.5 * (C + C.T)
    diag = np.diag(C)
    max_h = float(np.max(diag))
    min_h = float(np.min(diag))
    info = {
        "crown_depth_raw": float(max_h),
        "outgroup_stem_removed": float(crown_depth),
        "min_tip_height_raw": float(min_h),
        "ultrametric_rel_spread": float((max_h - min_h) / max_h) if max_h > 0 else 0.0,
    }
    if normalize and max_h > 0:
        C = C / max_h
    return C, info


# ---------------------------------------------------------------------------
# Exact PGLS engine (OLS, BM, Pagel's lambda, OU)
# ---------------------------------------------------------------------------

def _gls_eval(
    V: np.ndarray,
    X: np.ndarray,
    y: np.ndarray,
    reml: bool = False,
    jitter: float = 0.0,
) -> Optional[Tuple[float, np.ndarray, float, np.ndarray, float, float]]:
    """
    Evaluate GLS at fixed covariance matrix V.
    Returns (neg2loglik, beta, sigma2_unbiased, cov_beta_unbiased, rss, logdetV)
    or None if V is not positive definite.
    """
    n, p = X.shape
    if jitter > 0.0:
        Vm = V.copy()
        Vm.flat[:: n + 1] += jitter
    else:
        Vm = V
    try:
        L = linalg.cholesky(Vm, lower=True, check_finite=False)
    except linalg.LinAlgError:
        return None

    logdetV = 2.0 * float(np.sum(np.log(np.diag(L))))
    Xt = linalg.solve_triangular(L, X, lower=True, check_finite=False)
    yt = linalg.solve_triangular(L, y, lower=True, check_finite=False)

    # QR for numerical stability when design matrices include many dummies + polynomials
    Q, R = np.linalg.qr(Xt, mode="reduced")
    qty = Q.T @ yt
    try:
        beta = linalg.solve_triangular(R, qty, lower=False, check_finite=False)
    except linalg.LinAlgError:
        return None
    resid = yt - Xt @ beta
    rss = float(np.dot(resid, resid))
    if not np.isfinite(rss) or rss <= 0:
        return None

    logdet_XtVinvX = 2.0 * float(np.sum(np.log(np.abs(np.diag(R)))))
    if reml:
        df = n - p
        sigma2_hat = rss / df
        neg2ll = df * (np.log(2.0 * np.pi) + 1.0 + np.log(sigma2_hat)) + logdetV + logdet_XtVinvX
    else:
        sigma2_ml = rss / n
        neg2ll = n * (np.log(2.0 * np.pi) + 1.0 + np.log(sigma2_ml)) + logdetV

    sigma2_unb = rss / (n - p)
    Rinv = linalg.solve_triangular(R, np.eye(p), lower=False, check_finite=False)
    cov_beta = sigma2_unb * (Rinv @ Rinv.T)
    return float(neg2ll), beta, float(sigma2_unb), cov_beta, rss, logdetV


def _cov_matrix(C: np.ndarray, dist: np.ndarray, diagC: np.ndarray, model: str, param: float) -> np.ndarray:
    n = C.shape[0]
    if model == "ols":
        return np.eye(n, dtype=np.float64)
    elif model == "bm":
        return C
    elif model == "lambda":
        V = param * C
        np.fill_diagonal(V, diagC)
        return V
    elif model == "ou":
        # Stationary OU correlation (phylolm::OUrandomRoot / nlme::corMartins)
        # V_ij = exp(-alpha * d_ij), with unit variance on ultrametric trees.
        # Non-ultrametric generalization scales by sqrt(diagC_i * diagC_j) or keeps 1.
        return np.exp(-param * dist)
    else:
        raise ValueError(f"Unknown model: {model}")


def fit_pgls(
    y: np.ndarray,
    X: np.ndarray,
    C: np.ndarray,
    model: str = "lambda",
    reml: bool = False,
    param_bounds: Optional[Tuple[float, float]] = None,
    jitter: float = 1e-8,
    fixed_param: Optional[float] = None,
    col_names: Optional[List[str]] = None,
) -> Dict:
    """Fit PGLS model by exact ML (default) or REML."""
    y = np.asarray(y, dtype=np.float64)
    X = np.asarray(X, dtype=np.float64)
    C = np.asarray(C, dtype=np.float64)
    n, p = X.shape
    diagC = np.diag(C).copy()
    dist = np.maximum(0.0, diagC[:, None] + diagC[None, :] - 2.0 * C)

    if fixed_param is not None or model in ("ols", "bm"):
        par = 0.0 if model in ("ols", "bm") else float(fixed_param)
        V = _cov_matrix(C, dist, diagC, model, par)
        res = _gls_eval(V, X, y, reml=reml, jitter=jitter if model != "ols" else 0.0)
        if res is None:
            raise RuntimeError(f"Covariance matrix not PD for {model} param={par}")
        best_neg2ll, beta, sigma2, cov_beta, rss, logdetV = res
        best_par = par
        k_cov = 0 if (model in ("ols", "bm") or fixed_param is not None) else 1
    else:
        if model == "lambda":
            lo, hi = param_bounds if param_bounds else (0.0, 1.0)
            grid = np.linspace(lo, hi, 41)
        elif model == "ou":
            lo, hi = param_bounds if param_bounds else (1e-4, 200.0)
            # Search in log-alpha space for sharp resolution across 6 decades
            grid = np.geomspace(lo, hi, 45)
        else:
            raise ValueError(f"Unknown model: {model}")

        def obj(val: float) -> float:
            pv = np.exp(val) if model == "ou" else val
            V = _cov_matrix(C, dist, diagC, model, pv)
            out = _gls_eval(V, X, y, reml=reml, jitter=jitter)
            return out[0] if out is not None else 1e30

        # Coarse grid search to avoid local minima (especially for lambda/OU!)
        best_val = grid[0]
        best_f = 1e30
        for g in grid:
            fv = obj(np.log(g) if model == "ou" else g)
            if fv < best_f:
                best_f = fv
                best_val = g

        # Local bracket refinement
        g_idx = int(np.argmin([abs(g - best_val) for g in grid]))
        t_lo = np.log(grid[max(0, g_idx - 1)]) if model == "ou" else grid[max(0, g_idx - 1)]
        t_hi = np.log(grid[min(len(grid) - 1, g_idx + 1)]) if model == "ou" else grid[min(len(grid) - 1, g_idx + 1)]
        if t_hi > t_lo:
            opt = optimize.minimize_scalar(obj, bounds=(t_lo, t_hi), method="bounded", options={"xatol": 1e-7})
            if opt.fun < best_f:
                best_f = opt.fun
                best_val = float(np.exp(opt.x) if model == "ou" else opt.x)

        # Also check exact boundary endpoints
        for ep in (lo, hi):
            fv = obj(np.log(ep) if model == "ou" else ep)
            if fv < best_f:
                best_f = fv
                best_val = float(ep)

        best_par = float(best_val)
        V = _cov_matrix(C, dist, diagC, model, best_par)
        res = _gls_eval(V, X, y, reml=reml, jitter=jitter)
        if res is None:
            raise RuntimeError(f"Best covariance not PD for {model} param={best_par}")
        best_neg2ll, beta, sigma2, cov_beta, rss, logdetV = res
        k_cov = 1

    se = np.sqrt(np.maximum(0.0, np.diag(cov_beta)))
    tval = beta / np.where(se > 0, se, np.nan)
    pval = 2.0 * stats.t.sf(np.abs(tval), df=n - p)

    # Parameter count for AICc: fixed-effect betas (p) + sigma^2 (1) + covariance param (k_cov)
    k = p + 1 + k_cov
    aic = best_neg2ll + 2.0 * k
    aicc = aic + (2.0 * k * (k + 1.0)) / max(1.0, n - k - 1.0)
    bic = best_neg2ll + k * np.log(n)

    # Pagel/Ives-style generalized pseudo-R^2 relative to intercept-only GLS with same V
    X0 = np.ones((n, 1), dtype=np.float64)
    res0 = _gls_eval(V, X0, y, reml=False, jitter=jitter if model != "ols" else 0.0)
    r2_gls = 1.0 - rss / res0[4] if res0 is not None else np.nan
    r2_adj = 1.0 - (1.0 - r2_gls) * (n - 1) / (n - p) if np.isfinite(r2_gls) else np.nan

    return {
        "model": model,
        "reml": reml,
        "n": n,
        "p": p,
        "k": k,
        "param": best_par,
        "loglik": -0.5 * best_neg2ll,
        "neg2ll": best_neg2ll,
        "aic": aic,
        "aicc": aicc,
        "bic": bic,
        "sigma2": sigma2,
        "rse": float(np.sqrt(sigma2)),
        "rss": rss,
        "r2_gls": float(r2_gls),
        "r2_adj": float(r2_adj),
        "beta": beta,
        "se": se,
        "t": tval,
        "pval": pval,
        "cov_beta": cov_beta,
        "col_names": col_names or [f"x{j}" for j in range(p)],
    }


def wald_f_test(fit: Dict, L: np.ndarray) -> Tuple[float, int, int, float]:
    """
    Test linear hypothesis L @ beta = 0 using finite-sample GLS Wald F-statistic:
    F = (L b)^T (L Cov(b) L^T)^-1 (L b) / q, with (q, n - p) df.
    """
    L = np.atleast_2d(np.asarray(L, dtype=np.float64))
    q = L.shape[0]
    df2 = fit["n"] - fit["p"]
    lb = L @ fit["beta"]
    v = L @ fit["cov_beta"] @ L.T
    fstat = float(lb.T @ np.linalg.solve(v, lb) / q)
    pval = float(stats.f.sf(fstat, q, df2))
    return fstat, q, df2, pval


def profile_ci_lambda(
    y: np.ndarray,
    X: np.ndarray,
    C: np.ndarray,
    best_fit: Dict,
    alpha_level: float = 0.05,
    jitter: float = 1e-8,
    reml: bool = False,
    bounds: Tuple[float, float] = (0.0, 1.0),
) -> Tuple[float, float]:
    """95% profile likelihood CI for Pagel's lambda (cutoff Δ(-2LL) = chi2_{1, 1-alpha})."""
    cutoff = stats.chi2.ppf(1.0 - alpha_level, 1)
    target = best_fit["neg2ll"] + cutoff
    diagC = np.diag(C).copy()
    dist = np.maximum(0.0, diagC[:, None] + diagC[None, :] - 2.0 * C)

    def diff(lam: float) -> float:
        V = _cov_matrix(C, dist, diagC, "lambda", lam)
        out = _gls_eval(V, X, y, reml=reml, jitter=jitter)
        return (out[0] - target) if out is not None else 1e6

    lam_hat = best_fit["param"]
    lo_b, hi_b = bounds
    if diff(lo_b) <= 0:
        ci_lo = lo_b
    else:
        ci_lo = float(optimize.brentq(diff, lo_b, lam_hat, xtol=1e-4))
    if diff(hi_b) <= 0:
        ci_hi = hi_b
    else:
        ci_hi = float(optimize.brentq(diff, lam_hat, hi_b, xtol=1e-4))
    return ci_lo, ci_hi

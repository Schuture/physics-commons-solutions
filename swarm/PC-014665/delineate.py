"""
Parameter-free and endogenous-threshold flow-based functional city delineation.
Single-core, deterministic-seeded, exact delta-update optimizers.
"""
import math
import numpy as np
from scipy import sparse
from scipy.special import gammaln

LN2 = math.log(2.0)

def _xlogx(x):
    return 0.0 if x <= 0.0 else x * math.log(x)

def _xlog2x(x):
    return 0.0 if x <= 0.0 else x * math.log2(x)

def _log2_binom(n, k):
    if k < 0 or k > n:
        return 0.0
    if k == 0 or k == n:
        return 0.0
    return (gammaln(n + 1.0) - gammaln(k + 1.0) - gammaln(n - k + 1.0)) / LN2

def _log2_multiset(a, b):
    # ways to choose b items with replacement from a bins = C(a+b-1, b)
    if a <= 0 or b <= 0:
        return 0.0
    return _log2_binom(a + b - 1.0, b)

def _relabel(labels):
    _, inv = np.unique(labels, return_inverse=True)
    return inv.astype(np.int32)

def build_adj_lists(N, src, dst, w):
    """Build outgoing and incoming neighbor dicts per node (excluding self-loops from neighbor lists)."""
    out_nbr = [{} for _ in range(N)]
    in_nbr = [{} for _ in range(N)]
    sym_nbr = [{} for _ in range(N)]
    self_w = np.zeros(N, dtype=np.float64)
    o = np.zeros(N, dtype=np.float64)
    d = np.zeros(N, dtype=np.float64)
    for s, t, wt in zip(src, dst, w):
        wt = float(wt)
        if wt <= 0.0:
            continue
        o[s] += wt
        d[t] += wt
        if s == t:
            self_w[s] += wt
        else:
            out_nbr[s][t] = out_nbr[s].get(t, 0.0) + wt
            in_nbr[t][s] = in_nbr[t].get(s, 0.0) + wt
            sym_nbr[s][t] = sym_nbr[s].get(t, 0.0) + wt
            sym_nbr[t][s] = sym_nbr[t].get(s, 0.0) + wt
    return out_nbr, in_nbr, sym_nbr, self_w, o, d

# =====================================================================
# 1. EXACT OBJECTIVE EVALUATORS (ground truth for unit tests & scoring)
# =====================================================================

def eval_modularity_dir(labels, src, dst, w, N):
    lab = _relabel(labels)
    B = int(lab.max()) + 1
    M = float(w.sum())
    o = np.bincount(src, weights=w, minlength=N)
    d = np.bincount(dst, weights=w, minlength=N)
    oc = np.bincount(lab, weights=o, minlength=B)
    dc = np.bincount(lab, weights=d, minlength=B)
    same = lab[src] == lab[dst]
    w_int = float(w[same].sum())
    return (w_int / M) - float(np.sum((oc / M) * (dc / M)))

def eval_surprise_asym(labels, src, dst, w, N, off_diag=False, null="er"):
    lab = _relabel(labels)
    B = int(lab.max()) + 1
    if off_diag:
        m = src != dst
        s, t, wt = src[m], dst[m], w[m].astype(np.float64)
        denom = float(N) * float(N - 1)
    else:
        s, t, wt = src, dst, w.astype(np.float64)
        denom = float(N) * float(N)
    M = float(wt.sum())
    if M <= 0:
        return 0.0
    w_int = float(wt[lab[s] == lab[t]].sum())
    q = w_int / M
    if null == "er":
        nc = np.bincount(lab, minlength=B).astype(np.float64)
        if off_diag:
            qe = float(np.sum(nc * (nc - 1.0))) / denom
        else:
            qe = float(np.sum(nc * nc)) / denom
    elif null == "cm":
        o = np.bincount(s, weights=wt, minlength=N)
        d = np.bincount(t, weights=wt, minlength=N)
        oc = np.bincount(lab, weights=o, minlength=B)
        dc = np.bincount(lab, weights=d, minlength=B)
        qe = float(np.sum((oc / M) * (dc / M)))
    else:
        raise ValueError(null)
    eps = 1e-15
    qe = min(max(qe, eps), 1.0 - eps)
    term1 = 0.0 if q <= 0 else q * math.log(q / qe)
    term2 = 0.0 if q >= 1 else (1.0 - q) * math.log((1.0 - q) / (1.0 - qe))
    return M * (term1 + term2)

def compute_pagerank(N, src, dst, w, tau=0.15, tele="node", tol=1e-12, max_iter=500):
    o = np.bincount(src, weights=w, minlength=N).astype(np.float64)
    d = np.bincount(dst, weights=w, minlength=N).astype(np.float64)
    M = float(o.sum())
    if tele == "node":
        v = np.full(N, 1.0 / N, dtype=np.float64)
    elif tele == "link":
        v = o / M
    elif tele == "inlink":
        v = d / M
    else:
        raise ValueError(tele)
    inv_o = np.where(o > 0, 1.0 / np.maximum(o, 1e-300), 0.0)
    P = sparse.csr_matrix((w * inv_o[src], (src, dst)), shape=(N, N))
    dang = (o == 0)
    pi = v.copy()
    for _ in range(max_iter):
        dm = float(pi[dang].sum())
        pi_new = (1.0 - tau) * (pi @ P) + ((1.0 - tau) * dm + tau) * v
        pi_new /= pi_new.sum()
        if np.abs(pi_new - pi).sum() < tol:
            pi = pi_new
            break
        pi = pi_new
    return pi, o, v, dang

def eval_map_eq_dir(labels, src, dst, w, N, tau=0.15, tele="node", pi_pre=None):
    lab = _relabel(labels)
    B = int(lab.max()) + 1
    if pi_pre is None:
        pi, o, v, dang = compute_pagerank(N, src, dst, w, tau=tau, tele=tele)
    else:
        pi, o, v, dang = pi_pre
    pc = np.bincount(lab, weights=pi, minlength=B)
    vc = np.bincount(lab, weights=v, minlength=B)
    dc = np.bincount(lab, weights=pi * dang, minlength=B)
    inv_o = np.where(o > 0, 1.0 / np.maximum(o, 1e-300), 0.0)
    cross = lab[src] != lab[dst]
    fl_cross = (1.0 - tau) * pi[src[cross]] * w[cross] * inv_o[src[cross]]
    qc = np.bincount(lab[src[cross]], weights=fl_cross, minlength=B)
    # Teleportation exit from module c to outside c
    qc += ((1.0 - tau) * dc + tau * pc) * (1.0 - vc)
    q = float(qc.sum())
    p_circ = qc + pc
    L = _xlog2x(q) - 2.0 * sum(_xlog2x(x) for x in qc) - sum(_xlog2x(x) for x in pi) + sum(_xlog2x(x) for x in p_circ)
    return L

def eval_map_eq_return(labels, src, dst, w, N):
    """Exact 2-step home-work-home return-trip Map Equation (tau=0, reversible, pi_i = o_i/M)."""
    lab = _relabel(labels)
    B = int(lab.max()) + 1
    o = np.bincount(src, weights=w, minlength=N).astype(np.float64)
    d = np.bincount(dst, weights=w, minlength=N).astype(np.float64)
    M = float(o.sum())
    pi = o / M
    pc = np.bincount(lab, weights=pi, minlength=B)
    # Aggregate w_{c, k} using sparse/unique (lab[src], dst)
    key = lab[src].astype(np.int64) * N + dst.astype(np.int64)
    uk, inv = np.unique(key, return_inverse=True)
    wck = np.bincount(inv, weights=w.astype(np.float64))
    c_u = (uk // N).astype(np.int32)
    k_u = (uk % N).astype(np.int32)
    dk = d[k_u]
    in_c = np.bincount(c_u, weights=(wck * wck) / np.maximum(dk, 1e-300), minlength=B) / M
    qc = np.maximum(pc - in_c, 0.0)
    q = float(qc.sum())
    p_circ = qc + pc
    L = _xlog2x(q) - 2.0 * sum(_xlog2x(x) for x in qc) - sum(_xlog2x(x) for x in pi) + sum(_xlog2x(x) for x in p_circ)
    return L

def eval_sbm_mdl(labels, src, dst, w, N, mode="weighted"):
    """
    Exact Morel-Balbi & Kirkley (2024) PRR 6, 033307 microcanonical directed SBM MDL
    (Eqs. 11, 12, 14, 15, 16; log2 bits).
    mode='multigraph' uses W=sum(w) as multigraph edge count.
    mode='weighted' uses E=len(w>0) simple edges and W=sum(w) total integer weight.
    """
    lab = _relabel(labels)
    B = int(lab.max()) + 1
    m = w > 0
    s, t, wt = src[m], dst[m], w[m].astype(np.float64)
    E = float(len(wt))
    W = float(wt.sum())
    nc = np.bincount(lab, minlength=B).astype(np.float64)
    # Prior -log2 P(b) (Eq. 11)
    prior = _log2_binom(N - 1.0, B - 1.0) + (gammaln(N + 1.0) - np.sum(gammaln(nc + 1.0))) / LN2
    # Aggregate block matrix
    key = lab[s].astype(np.int64) * B + lab[t].astype(np.int64)
    uk, inv = np.unique(key, return_inverse=True)
    wrs = np.bincount(inv, weights=wt)
    ers = np.bincount(inv).astype(np.float64)
    ru = (uk // B).astype(np.int32)
    su = (uk % B).astype(np.int32)
    if mode == "multigraph":
        lik = _log2_multiset(float(B) * float(B), W)
        for r, c, wv in zip(ru, su, wrs):
            lik += _log2_multiset(nc[r] * nc[c], wv)
        return prior + lik
    elif mode == "weighted":
        lik = _log2_multiset(float(B) * float(B), E) + _log2_multiset(float(B) * float(B), W)
        for r, c, ev, wv in zip(ru, su, ers, wrs):
            lik += _log2_binom(nc[r] * nc[c], ev)
            if wv > ev and ev >= 1:
                lik += _log2_binom(wv - 1.0, ev - 1.0)
        return prior + lik
    else:
        raise ValueError(mode)

def eval_radiation_null(N, src, dst, w, lat, lon, off_diag_only=True):
    """
    Zero-parameter finite-size-normalized Radiation Model (Simini et al. 2012, Masucci et al. 2013)
    expected off-diagonal flow W_rad (preserving origin self-flow w_ii and out-commuting o_i^out).
    Returns sparse COO arrays (r_src, r_dst, r_val) for i != j, OR dense N x N matrix for N <= 3500.
    """
    o = np.bincount(src, weights=w, minlength=N).astype(np.float64)
    d = np.bincount(dst, weights=w, minlength=N).astype(np.float64)
    sw = np.zeros(N, dtype=np.float64)
    m_self = src == dst
    np.add.at(sw, src[m_self], w[m_self])
    o_out = o - sw
    # Precompute unit sphere vectors for fast chord/haversine distance matrix
    lr = np.radians(lat)
    ln = np.radians(lon)
    x = np.cos(lr) * np.cos(ln)
    y = np.cos(lr) * np.sin(ln)
    z = np.sin(lr)
    xyz = np.column_stack([x, y, z])
    # Compute row-by-row to stay memory-light (<50 MB even for N=3144)
    W_rad = np.zeros((N, N), dtype=np.float64)
    for i in range(N):
        if o_out[i] <= 0 or o[i] <= 0:
            continue
        dots = np.clip(xyz @ xyz[i], -1.0, 1.0)
        order = np.argsort(-dots)  # closest first (largest dot product)
        # s_ij = sum of d_k for k strictly closer than j (excluding i and j)
        d_ord = d[order]
        cum_d = np.cumsum(d_ord)
        # Exclude i itself (if i is at pos 0, subtract d[i] from positions after it)
        pos_i = np.where(order == i)[0][0]
        s_ord = cum_d - d_ord  # strictly before in order (including i if before)
        if pos_i < N - 1:
            s_ord[pos_i + 1:] -= d[i]
        # Handle ties: optional minor precision; use strict sort
        oi = o[i]
        dj = d_ord
        denom = (oi + s_ord) * (oi + dj + s_ord)
        p_ord = np.where((order != i) & (denom > 0), (oi * dj) / np.maximum(denom, 1e-300), 0.0)
        # Exclude i
        p_ord[pos_i] = 0.0
        ps = p_ord.sum()
        if ps > 0:
            W_rad[i, order] = o_out[i] * (p_ord / ps)
    return W_rad

def eval_modularity_custom_null(labels, src, dst, w, W_null, N, off_diag=True):
    lab = _relabel(labels)
    if off_diag:
        m = src != dst
        s, t, wt = src[m], dst[m], w[m].astype(np.float64)
    else:
        s, t, wt = src, dst, w.astype(np.float64)
    M = float(wt.sum())
    w_int = float(wt[lab[s] == lab[t]].sum())
    # Null internal sum
    B = int(lab.max()) + 1
    null_int = 0.0
    for c in range(B):
        idx = np.where(lab == c)[0]
        if len(idx) > 1 or not off_diag:
            sub = W_null[np.ix_(idx, idx)]
            null_int += float(sub.sum())
            if off_diag:
                null_int -= float(np.trace(sub))
    return (w_int - null_int) / M

# =====================================================================
# 2. FAST LOUVAIN-STYLE MULTI-START OPTIMIZERS
# =====================================================================

def _louvain_modularity_dir(N, src, dst, w, seed=0, max_passes=50):
    rng = np.random.default_rng(seed)
    M = float(w.sum())
    invM = 1.0 / M
    # Build aggregated graph loop
    node_map = np.arange(N, dtype=np.int32)
    cur_N = N
    cur_s, cur_t, cur_w = src.copy(), dst.copy(), w.astype(np.float64).copy()
    for _lvl in range(25):
        out_nbr, in_nbr, sym_nbr, self_w, o, d = build_adj_lists(cur_N, cur_s, cur_t, cur_w)
        comm = np.arange(cur_N, dtype=np.int32)
        oc = o.copy()
        dc = d.copy()
        improved_any = False
        for _p in range(max_passes):
            order = rng.permutation(cur_N)
            moved = 0
            for i in order:
                ci = comm[i]
                oi, di = o[i], d[i]
                # gather bidirectional weights to neighboring communities
                cw = {}
                for j, wt in out_nbr[i].items():
                    c = comm[j]
                    cw[c] = cw.get(c, 0.0) + wt
                for j, wt in in_nbr[i].items():
                    c = comm[j]
                    cw[c] = cw.get(c, 0.0) + wt
                oc[ci] -= oi
                dc[ci] -= di
                wi_ci = cw.get(ci, 0.0)
                best_c = ci
                best_gain = wi_ci - invM * (oi * dc[ci] + di * oc[ci])
                base_gain = best_gain
                for c, wt in cw.items():
                    if c == ci:
                        continue
                    g = wt - invM * (oi * dc[c] + di * oc[c])
                    if g > best_gain + 1e-12:
                        best_gain = g
                        best_c = c
                comm[i] = best_c
                oc[best_c] += oi
                dc[best_c] += di
                if best_c != ci:
                    moved += 1
                    improved_any = True
            if moved == 0:
                break
        if not improved_any:
            break
        comm = _relabel(comm)
        B = int(comm.max()) + 1
        if B == cur_N:
            break
        node_map = comm[node_map]
        key = comm[cur_s].astype(np.int64) * B + comm[cur_t].astype(np.int64)
        uk, inv = np.unique(key, return_inverse=True)
        cur_w = np.bincount(inv, weights=cur_w)
        cur_s = (uk // B).astype(np.int32)
        cur_t = (uk % B).astype(np.int32)
        cur_N = B
    return _relabel(node_map)

def _louvain_modularity_dense(N, W_obs, W_null, seed=0, max_passes=50):
    """Fast Louvain for arbitrary dense signed matrix A = W_obs - W_null (used for Q_rad)."""
    rng = np.random.default_rng(seed)
    A = (W_obs - W_null)
    S = A + A.T  # symmetric gain matrix (off-diag)
    np.fill_diagonal(S, 0.0)
    node_map = np.arange(N, dtype=np.int32)
    cur_N = N
    cur_S = S.copy()
    for _lvl in range(25):
        comm = np.arange(cur_N, dtype=np.int32)
        # Keep cluster row sums or compute via adjacency
        nz_nbr = [np.flatnonzero(cur_S[i] != 0.0) for i in range(cur_N)]
        # Also track negative entries via dense cluster-sum vector!
        # Better: maintain Cmat? For N<=3144 keep membership sums!
        # Wait: exact dense delta using cluster sums of cur_S[i, comm==c]:
        # Maintain B=cur_N matrix R[i, c] = sum_{j in c} S[i, j]? Too big if re-alloc; just use np.bincount!
        # At lvl 0, cur_N<=3144 so np.bincount(comm, weights=cur_S[i]) takes 5 us!
        improved_any = False
        for _p in range(max_passes):
            order = rng.permutation(cur_N)
            moved = 0
            for i in order:
                ci = comm[i]
                gains = np.bincount(comm, weights=cur_S[i], minlength=cur_N)
                best_c = int(np.argmax(gains))
                if gains[best_c] > gains[ci] + 1e-12:
                    comm[i] = best_c
                    moved += 1
                    improved_any = True
            if moved == 0:
                break
        if not improved_any:
            break
        comm = _relabel(comm)
        B = int(comm.max()) + 1
        if B == cur_N:
            break
        node_map = comm[node_map]
        # Aggregate cur_S -> (B, B)
        new_S = np.zeros((B, B), dtype=np.float64)
        for i in range(cur_N):
            np.add.at(new_S[comm[i]], comm, cur_S[i])
        np.fill_diagonal(new_S, 0.0)
        cur_S = new_S
        cur_N = B
    return _relabel(node_map)

def _louvain_surprise_asym(N, src, dst, w, off_diag=False, null="er", seed=0, max_passes=50):
    rng = np.random.default_rng(seed)
    if off_diag:
        m = src != dst
        s0, t0, w0 = src[m], dst[m], w[m].astype(np.float64)
        denom = float(N) * float(N - 1)
    else:
        s0, t0, w0 = src, dst, w.astype(np.float64)
        denom = float(N) * float(N)
    M = float(w0.sum())
    if M <= 0:
        return np.arange(N, dtype=np.int32)
    o0 = np.bincount(s0, weights=w0, minlength=N)
    d0 = np.bincount(t0, weights=w0, minlength=N)

    def _kl(w_int, m_int):
        q = w_int / M
        qe = m_int / denom if null == "er" else m_int / (M * M)
        qe = min(max(qe, 1e-15), 1.0 - 1e-15)
        t1 = 0.0 if q <= 0 else q * math.log(q / qe)
        t2 = 0.0 if q >= 1 else (1.0 - q) * math.log((1.0 - q) / (1.0 - qe))
        return t1 + t2

    node_map = np.arange(N, dtype=np.int32)
    cur_N = N
    cur_s, cur_t, cur_w = s0.copy(), t0.copy(), w0.copy()
    cur_sz = np.ones(N, dtype=np.float64)
    cur_o = o0.copy()
    cur_d = d0.copy()

    for _lvl in range(25):
        out_nbr, in_nbr, sym_nbr, self_w, _, _ = build_adj_lists(cur_N, cur_s, cur_t, cur_w)
        comm = np.arange(cur_N, dtype=np.int32)
        sz_c = cur_sz.copy()
        oc = cur_o.copy()
        dc = cur_d.copy()
        w_int = float(self_w.sum())
        if null == "er":
            m_int = float(np.sum(sz_c * (sz_c - 1.0) if off_diag else sz_c * sz_c))
        else:
            m_int = float(np.sum(oc * dc))
        improved_any = False
        for _p in range(max_passes):
            order = rng.permutation(cur_N)
            moved = 0
            for i in order:
                ci = comm[i]
                si_sz, oi, di = cur_sz[i], cur_o[i], cur_d[i]
                cw = {}
                for j, wt in out_nbr[i].items():
                    c = comm[j]
                    cw[c] = cw.get(c, 0.0) + wt
                for j, wt in in_nbr[i].items():
                    c = comm[j]
                    cw[c] = cw.get(c, 0.0) + wt
                # Also consider moving to an empty community (singleton!)
                wi_ci = cw.get(ci, 0.0)
                cur_kl = _kl(w_int, m_int)
                # Remove i from ci
                w_base = w_int - wi_ci
                if null == "er":
                    dm_rem = (sz_c[ci] - si_sz) ** 2 - sz_c[ci] ** 2
                    if off_diag:
                        dm_rem += si_sz  # -(s-si) + s = +si
                    m_base = m_int + dm_rem
                else:
                    m_base = m_int + ((oc[ci] - oi) * (dc[ci] - di) - oc[ci] * dc[ci])
                best_c = ci
                best_kl = cur_kl
                for c, wt in cw.items():
                    if c == ci:
                        continue
                    wn = w_base + wt
                    if null == "er":
                        dm_add = (sz_c[c] + si_sz) ** 2 - sz_c[c] ** 2
                        if off_diag:
                            dm_add -= si_sz
                        mn = m_base + dm_add
                    else:
                        mn = m_base + ((oc[c] + oi) * (dc[c] + di) - oc[c] * dc[c])
                    kv = _kl(wn, mn)
                    if kv > best_kl + 1e-13:
                        best_kl = kv
                        best_c = c
                if best_c != ci:
                    comm[i] = best_c
                    w_int = w_base + cw[best_c]
                    if null == "er":
                        m_int = m_base + ((sz_c[best_c] + si_sz) ** 2 - sz_c[best_c] ** 2 - (si_sz if off_diag else 0.0))
                    else:
                        m_int = m_base + ((oc[best_c] + oi) * (dc[best_c] + di) - oc[best_c] * dc[best_c])
                    sz_c[ci] -= si_sz; sz_c[best_c] += si_sz
                    oc[ci] -= oi; oc[best_c] += oi
                    dc[ci] -= di; dc[best_c] += di
                    moved += 1
                    improved_any = True
            if moved == 0:
                break
        if not improved_any:
            break
        comm = _relabel(comm)
        B = int(comm.max()) + 1
        if B == cur_N:
            break
        node_map = comm[node_map]
        cur_sz = np.bincount(comm, weights=cur_sz, minlength=B)
        cur_o = np.bincount(comm, weights=cur_o, minlength=B)
        cur_d = np.bincount(comm, weights=cur_d, minlength=B)
        key = comm[cur_s].astype(np.int64) * B + comm[cur_t].astype(np.int64)
        uk, inv = np.unique(key, return_inverse=True)
        cur_w = np.bincount(inv, weights=cur_w)
        cur_s = (uk // B).astype(np.int32)
        cur_t = (uk % B).astype(np.int32)
        cur_N = B
    return _relabel(node_map)

def _louvain_map_eq_dir(N, src, dst, w, tau=0.15, tele="node", seed=0, max_passes=50, pi_pre=None):
    rng = np.random.default_rng(seed)
    if pi_pre is None:
        pi, o, v, dang = compute_pagerank(N, src, dst, w, tau=tau, tele=tele)
    else:
        pi, o, v, dang = pi_pre
    inv_o = np.where(o > 0, 1.0 / np.maximum(o, 1e-300), 0.0)
    # Directed flow weights f_ij = (1-tau) * pi_i * w_ij / o_i
    f_w = (1.0 - tau) * pi[src] * w * inv_o[src]
    # Teleportation coefficient per node: t_i = (1-tau)*dang_i*pi_i + tau*pi_i
    t_coeff = ((1.0 - tau) * dang + tau) * pi

    # Build super-node Louvain loop
    node_map = np.arange(N, dtype=np.int32)
    cur_N = N
    cur_s, cur_t, cur_fw = src.copy(), dst.copy(), f_w.copy()
    cur_pi = pi.copy()
    cur_v = v.copy()
    cur_tc = t_coeff.copy()
    const_H = -sum(_xlog2x(x) for x in pi)

    for _lvl in range(25):
        out_nbr, in_nbr, _, self_fw, _, _ = build_adj_lists(cur_N, cur_s, cur_t, cur_fw)
        comm = np.arange(cur_N, dtype=np.int32)
        pc = cur_pi.copy()
        vc = cur_v.copy()
        tc = cur_tc.copy()
        # qc[c] = flow out of c (non-telep) + tc[c] * (1 - vc[c])
        qc_dir = np.array([sum(out_nbr[i].values()) for i in range(cur_N)], dtype=np.float64)
        qc = qc_dir + tc * (1.0 - vc)
        q_tot = float(qc.sum())
        S_qlogq = sum(_xlog2x(x) for x in qc)
        S_plogp = sum(_xlog2x(x) for x in (qc + pc))

        improved_any = False
        for _p in range(max_passes):
            order = rng.permutation(cur_N)
            moved = 0
            for i in order:
                ci = comm[i]
                pii, vi, tci = cur_pi[i], cur_v[i], cur_tc[i]
                # Direct flow from i to comm c, and from comm c to i (excl self i->i)
                fw_out = {}
                fw_in = {}
                sum_out_i = 0.0
                sum_in_i = 0.0
                for j, wt in out_nbr[i].items():
                    c = comm[j]
                    fw_out[c] = fw_out.get(c, 0.0) + wt
                    sum_out_i += wt
                for j, wt in in_nbr[i].items():
                    c = comm[j]
                    fw_in[c] = fw_in.get(c, 0.0) + wt
                    sum_in_i += wt
                cand = set(fw_out.keys()) | set(fw_in.keys())
                # Also compute new values for removing i from ci
                out_ci = fw_out.get(ci, 0.0)
                in_ci = fw_in.get(ci, 0.0)
                qc_dir_ci_new = qc_dir[ci] - (sum_out_i - out_ci) + in_ci
                pc_ci_new = pc[ci] - pii
                vc_ci_new = vc[ci] - vi
                tc_ci_new = tc[ci] - tci
                qc_ci_new = max(qc_dir_ci_new + tc_ci_new * (1.0 - vc_ci_new), 0.0)
                d_q_rem = qc_ci_new - qc[ci]
                d_qlq_rem = _xlog2x(qc_ci_new) - _xlog2x(qc[ci])
                d_plp_rem = _xlog2x(qc_ci_new + pc_ci_new) - _xlog2x(qc[ci] + pc[ci])
                cur_L = _xlog2x(q_tot) - 2.0 * S_qlogq + S_plogp

                best_c = ci
                best_L = cur_L
                best_state = None
                for c in cand:
                    if c == ci:
                        continue
                    out_c = fw_out.get(c, 0.0)
                    in_c = fw_in.get(c, 0.0)
                    qc_dir_c_new = qc_dir[c] + (sum_out_i - out_c) - in_c
                    pc_c_new = pc[c] + pii
                    vc_c_new = vc[c] + vi
                    tc_c_new = tc[c] + tci
                    qc_c_new = max(qc_dir_c_new + tc_c_new * (1.0 - vc_c_new), 0.0)
                    qn = max(q_tot + d_q_rem + (qc_c_new - qc[c]), 0.0)
                    Sqlq_n = S_qlogq + d_qlq_rem + (_xlog2x(qc_c_new) - _xlog2x(qc[c]))
                    Splp_n = S_plogp + d_plp_rem + (_xlog2x(qc_c_new + pc_c_new) - _xlog2x(qc[c] + pc[c]))
                    Ln = _xlog2x(qn) - 2.0 * Sqlq_n + Splp_n
                    if Ln < best_L - 1e-12:
                        best_L = Ln
                        best_c = c
                        best_state = (qc_dir_c_new, qc_c_new, pc_c_new, vc_c_new, tc_c_new, qn, Sqlq_n, Splp_n)
                if best_c != ci:
                    qc_dir_c_new, qc_c_new, pc_c_new, vc_c_new, tc_c_new, qn, Sqlq_n, Splp_n = best_state
                    qc_dir[ci] = qc_dir_ci_new; qc[ci] = qc_ci_new
                    pc[ci] = pc_ci_new; vc[ci] = vc_ci_new; tc[ci] = tc_ci_new
                    qc_dir[best_c] = qc_dir_c_new; qc[best_c] = qc_c_new
                    pc[best_c] = pc_c_new; vc[best_c] = vc_c_new; tc[best_c] = tc_c_new
                    q_tot, S_qlogq, S_plogp = qn, Sqlq_n, Splp_n
                    comm[i] = best_c
                    moved += 1
                    improved_any = True
            if moved == 0:
                break
        if not improved_any:
            break
        comm = _relabel(comm)
        B = int(comm.max()) + 1
        if B == cur_N:
            break
        node_map = comm[node_map]
        cur_pi = np.bincount(comm, weights=cur_pi, minlength=B)
        cur_v = np.bincount(comm, weights=cur_v, minlength=B)
        cur_tc = np.bincount(comm, weights=cur_tc, minlength=B)
        key = comm[cur_s].astype(np.int64) * B + comm[cur_t].astype(np.int64)
        uk, inv = np.unique(key, return_inverse=True)
        cur_fw = np.bincount(inv, weights=cur_fw)
        cur_s = (uk // B).astype(np.int32)
        cur_t = (uk % B).astype(np.int32)
        cur_N = B
    return _relabel(node_map)

def _louvain_map_eq_return(N, src, dst, w, seed=0, max_passes=50):
    """
    Exact O(nnz(W)) Louvain optimizer for 2-step Return-Trip Map Equation (tau=0, exact detailed balance).
    Maintains w_{c, k} = sum_{i in c} w_{ik} implicitly via sparse dicts so no W D^{-1} W^T squaring is needed!
    """
    rng = np.random.default_rng(seed)
    o = np.bincount(src, weights=w, minlength=N).astype(np.float64)
    d = np.bincount(dst, weights=w, minlength=N).astype(np.float64)
    M = float(o.sum())
    invM = 1.0 / M
    pi = o * invM
    inv_d = np.where(d > 0, 1.0 / np.maximum(d, 1e-300), 0.0)
    # Build node -> list of (k, w_ik) and workplace k -> dict {c: w_ck}
    node_map = np.arange(N, dtype=np.int32)
    cur_N = N
    cur_s, cur_t, cur_w = src.copy(), dst.copy(), w.astype(np.float64).copy()
    cur_pi = pi.copy()
    # Active workplaces with d_k > 0
    K = N

    for _lvl in range(25):
        node_k = [[] for _ in range(cur_N)]
        for s, t, wt in zip(cur_s, cur_t, cur_w):
            if wt > 0 and d[t] > 0:
                node_k[s].append((int(t), float(wt)))
        # Initial partition: singleton comm[i] = i
        comm = np.arange(cur_N, dtype=np.int32)
        pc = cur_pi.copy()
        wck = [{} for _ in range(K)]
        in_c = np.zeros(cur_N, dtype=np.float64)
        for i in range(cur_N):
            acc = 0.0
            for k, wt in node_k[i]:
                wck[k][i] = wt
                acc += wt * wt * inv_d[k]
            in_c[i] = acc * invM
        qc = np.maximum(pc - in_c, 0.0)
        q_tot = float(qc.sum())
        S_qlogq = sum(_xlog2x(x) for x in qc)
        S_plogp = sum(_xlog2x(x) for x in (qc + pc))

        improved_any = False
        for _p in range(max_passes):
            order = rng.permutation(cur_N)
            moved = 0
            for i in order:
                ci = comm[i]
                nk = node_k[i]
                if not nk:
                    continue
                # Compute dot_c = sum_k w_ik * w_ck / d_k for all candidate c sharing a workplace with i
                dot = {}
                self_dot = 0.0
                for k, wt in nk:
                    sc = wt * inv_d[k]
                    self_dot += wt * sc
                    for c, wc in wck[k].items():
                        dot[c] = dot.get(c, 0.0) + sc * wc
                # Exact change in in_c when removing i from ci:
                # in_ci_new = in_ci - (2*dot[ci] - self_dot)/M
                # Exact change in in_c when adding i to c != ci:
                # in_c_new = in_c + (2*dot[c] + self_dot)/M
                pii = cur_pi[i]
                in_ci_new = max(in_c[ci] - (2.0 * dot.get(ci, 0.0) - self_dot) * invM, 0.0)
                pc_ci_new = pc[ci] - pii
                qc_ci_new = max(pc_ci_new - in_ci_new, 0.0)
                d_q_rem = qc_ci_new - qc[ci]
                d_qlq_rem = _xlog2x(qc_ci_new) - _xlog2x(qc[ci])
                d_plp_rem = _xlog2x(qc_ci_new + pc_ci_new) - _xlog2x(qc[ci] + pc[ci])
                cur_L = _xlog2x(q_tot) - 2.0 * S_qlogq + S_plogp

                best_c = ci
                best_L = cur_L
                best_st = None
                for c, dc_val in dot.items():
                    if c == ci:
                        continue
                    in_c_new = in_c[c] + (2.0 * dc_val + self_dot) * invM
                    pc_c_new = pc[c] + pii
                    qc_c_new = max(pc_c_new - in_c_new, 0.0)
                    qn = max(q_tot + d_q_rem + (qc_c_new - qc[c]), 0.0)
                    Sqlq_n = S_qlogq + d_qlq_rem + (_xlog2x(qc_c_new) - _xlog2x(qc[c]))
                    Splp_n = S_plogp + d_plp_rem + (_xlog2x(qc_c_new + pc_c_new) - _xlog2x(qc[c] + pc[c]))
                    Ln = _xlog2x(qn) - 2.0 * Sqlq_n + Splp_n
                    if Ln < best_L - 1e-12:
                        best_L = Ln
                        best_c = c
                        best_st = (in_c_new, qc_c_new, pc_c_new, qn, Sqlq_n, Splp_n)
                if best_c != ci:
                    in_c_new, qc_c_new, pc_c_new, qn, Sqlq_n, Splp_n = best_st
                    # update wck
                    for k, wt in nk:
                        dk = wck[k]
                        nv = dk[ci] - wt
                        if nv <= 1e-12:
                            del dk[ci]
                        else:
                            dk[ci] = nv
                        dk[best_c] = dk.get(best_c, 0.0) + wt
                    in_c[ci] = in_ci_new; pc[ci] = pc_ci_new; qc[ci] = qc_ci_new
                    in_c[best_c] = in_c_new; pc[best_c] = pc_c_new; qc[best_c] = qc_c_new
                    q_tot, S_qlogq, S_plogp = qn, Sqlq_n, Splp_n
                    comm[i] = best_c
                    moved += 1
                    improved_any = True
            if moved == 0:
                break
        if not improved_any:
            break
        comm = _relabel(comm)
        B = int(comm.max()) + 1
        if B == cur_N:
            break
        node_map = comm[node_map]
        cur_pi = np.bincount(comm, weights=cur_pi, minlength=B)
        # Aggregate residence side only; keep original workplaces K!
        key = comm[cur_s].astype(np.int64) * K + cur_t.astype(np.int64)
        uk, inv = np.unique(key, return_inverse=True)
        cur_w = np.bincount(inv, weights=cur_w)
        cur_s = (uk // K).astype(np.int32)
        cur_t = (uk % K).astype(np.int32)
        cur_N = B
    return _relabel(node_map)

def _greedy_sbm_mdl(N, src, dst, w, mode="weighted", adj_edges=None, seed=0):
    """
    Fast agglomerative greedy minimization of Morel-Balbi & Kirkley (2024) directed SBM MDL
    (Eqs. 11, 12, 14, 15, 16). Starts from N singletons and merges the best pair (either any
    connected pair, or spatially adjacent pair if adj_edges is given) down to B=1, returning
    the global minimum over the entire dendrogram!
    """
    m = w > 0
    s, t, wt = src[m].astype(np.int32), dst[m].astype(np.int32), w[m].astype(np.float64)
    E_tot = float(len(wt))
    W_tot = float(wt.sum())

    # Maintain active clusters 0..N-1 via dict of block rows/cols
    nc = np.ones(N, dtype=np.float64)
    active = set(range(N))
    # block_out[r][s] = (e_rs, w_rs), block_in[s][r] = (e_rs, w_rs)
    b_out = [{} for _ in range(N)]
    b_in = [{} for _ in range(N)]
    for u, v, val in zip(s, t, wt):
        b_out[u][v] = (1.0, float(val))
        b_in[v][u] = (1.0, float(val))

    def blk_cost(nr, ns, ev, wv):
        if ev <= 0:
            return 0.0
        if mode == "multigraph":
            return _log2_multiset(nr * ns, wv)
        else:
            c = _log2_binom(nr * ns, ev)
            if wv > ev and ev >= 1:
                c += _log2_binom(wv - 1.0, ev - 1.0)
            return c

    # Precompute initial node sum term sum_r gammaln(nc[r]+1) = 0, and sum of blk_cost
    sum_blk = 0.0
    for u in range(N):
        for v, (ev, wv) in b_out[u].items():
            sum_blk += blk_cost(1.0, 1.0, ev, wv)
    sum_gnc = 0.0
    B = N
    def total_mdl(B_, sgnc_, sblk_):
        prior = _log2_binom(N - 1.0, B_ - 1.0) + gammaln(N + 1.0) / LN2 - sgnc_
        if mode == "multigraph":
            return prior + _log2_multiset(float(B_) * float(B_), W_tot) + sblk_
        else:
            return prior + _log2_multiset(float(B_) * float(B_), E_tot) + _log2_multiset(float(B_) * float(B_), W_tot) + sblk_

    # Use candidate graph (either flow neighbors or spatial adjacency)
    cand_nbr = [set() for _ in range(N)]
    if adj_edges is not None:
        for a, b in adj_edges:
            a, b = int(a), int(b)
            if a != b:
                cand_nbr[a].add(b); cand_nbr[b].add(a)
    else:
        for u, v in zip(s, t):
            if u != v:
                cand_nbr[u].add(int(v)); cand_nbr[v].add(int(u))

    # Maintain current partition as union-find parent pointer + history of best
    parent = np.arange(N, dtype=np.int32)
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def merge_delta(a, b):
        # exact change in sum_blk if merging active clusters a and b -> a
        na, nb = nc[a], nc[b]
        nab = na + nb
        # Collect all touched targets and sources (excluding {a, b} handled separately)
        old_c = 0.0
        new_c = 0.0
        # 4 internal entries (a,a), (a,b), (b,a), (b,b)
        ea_a, wa_a = b_out[a].get(a, (0.0, 0.0))
        ea_b, wa_b = b_out[a].get(b, (0.0, 0.0))
        eb_a, wb_a = b_out[b].get(a, (0.0, 0.0))
        eb_b, wb_b = b_out[b].get(b, (0.0, 0.0))
        old_c += blk_cost(na, na, ea_a, wa_a) + blk_cost(na, nb, ea_b, wa_b) + blk_cost(nb, na, eb_a, wb_a) + blk_cost(nb, nb, eb_b, wb_b)
        new_c += blk_cost(nab, nab, ea_a + ea_b + eb_a + eb_b, wa_a + wa_b + wb_a + wb_b)
        # Outgoing to k not in {a, b}
        keys_out = (set(b_out[a].keys()) | set(b_out[b].keys())) - {a, b}
        for k in keys_out:
            ea, wa = b_out[a].get(k, (0.0, 0.0))
            eb, wb = b_out[b].get(k, (0.0, 0.0))
            nk = nc[k]
            old_c += blk_cost(na, nk, ea, wa) + blk_cost(nb, nk, eb, wb)
            new_c += blk_cost(nab, nk, ea + eb, wa + wb)
        # Incoming from k not in {a, b}
        keys_in = (set(b_in[a].keys()) | set(b_in[b].keys())) - {a, b}
        for k in keys_in:
            ea, wa = b_in[a].get(k, (0.0, 0.0))
            eb, wb = b_in[b].get(k, (0.0, 0.0))
            nk = nc[k]
            old_c += blk_cost(nk, na, ea, wa) + blk_cost(nk, nb, eb, wb)
            new_c += blk_cost(nk, nab, ea + eb, wa + wb)
        dsblk = new_c - old_c
        dsgnc = (gammaln(nab + 1.0) - gammaln(na + 1.0) - gammaln(nb + 1.0)) / LN2
        return dsblk, dsgnc

    # Heap-based greedy agglomeration (lazy invalidation with version numbers)
    import heapq
    ver = np.zeros(N, dtype=np.int32)
    rng = np.random.default_rng(seed)
    heap = []
    # Only initialize pairs from cand_nbr (a < b)
    for a in range(N):
        for b in cand_nbr[a]:
            if a < b:
                dsblk, dsgnc = merge_delta(a, b)
                dmdl = dsblk - dsgnc
                heapq.heappush(heap, (dmdl + rng.uniform(-1e-9, 1e-9), a, b, 0, 0))

    best_mdl = total_mdl(B, sum_gnc, sum_blk)
    best_step = 0
    merges = []  # list of (a, b) merging b into a
    step = 0

    while B > 1 and heap:
        _, a, b, va, vb = heapq.heappop(heap)
        if a not in active or b not in active or ver[a] != va or ver[b] != vb:
            continue
        # Merge smaller into larger (or b into a)
        if len(b_out[a]) + len(b_in[a]) < len(b_out[b]) + len(b_in[b]):
            a, b = b, a
        dsblk, dsgnc = merge_delta(a, b)
        sum_blk += dsblk
        sum_gnc += dsgnc
        # Execute merge of b into a
        na, nb = nc[a], nc[b]
        ea_a, wa_a = b_out[a].get(a, (0.0, 0.0))
        ea_b, wa_b = b_out[a].pop(b, (0.0, 0.0))
        eb_a, wb_a = b_out[b].pop(a, (0.0, 0.0))
        eb_b, wb_b = b_out[b].pop(b, (0.0, 0.0))
        b_in[a].pop(b, None)
        b_in[b].pop(a, None)
        b_in[b].pop(b, None)
        b_in[a].pop(a, None)
        eself, wself = ea_a + ea_b + eb_a + eb_b, wa_a + wa_b + wb_a + wb_b
        if eself > 0:
            b_out[a][a] = (eself, wself)
            b_in[a][a] = (eself, wself)
        # Outgoing from b
        for k, (eb, wb) in list(b_out[b].items()):
            ea, wa = b_out[a].get(k, (0.0, 0.0))
            b_out[a][k] = (ea + eb, wa + wb)
            b_in[k].pop(b, None)
            b_in[k][a] = (ea + eb, wa + wb)
        b_out[b].clear()
        # Incoming to b
        for k, (eb, wb) in list(b_in[b].items()):
            ea, wa = b_in[a].get(k, (0.0, 0.0))
            b_in[a][k] = (ea + eb, wa + wb)
            b_out[k].pop(b, None)
            b_out[k][a] = (ea + eb, wa + wb)
        b_in[b].clear()
        # Update candidate neighbors
        for k in cand_nbr[b]:
            cand_nbr[k].discard(b)
            if k != a:
                cand_nbr[k].add(a)
                cand_nbr[a].add(k)
        cand_nbr[a].discard(b)
        cand_nbr[b].clear()
        nc[a] = na + nb
        active.remove(b)
        ver[a] += 1
        B -= 1
        step += 1
        merges.append((a, b))
        cur_mdl = total_mdl(B, sum_gnc, sum_blk)
        if cur_mdl < best_mdl:
            best_mdl = cur_mdl
            best_step = step
        # Push updated neighbor merges for a
        for k in cand_nbr[a]:
            if k in active:
                dsb, dsg = merge_delta(a, k)
                heapq.heappush(heap, (dsb - dsg, a, k, int(ver[a]), int(ver[k])))

    # Reconstruct best partition
    par = np.arange(N, dtype=np.int32)
    def fnd(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for a, b in merges[:best_step]:
        par[b] = a
    labels = np.array([fnd(i) for i in range(N)], dtype=np.int32)
    return _relabel(labels), best_mdl

# =====================================================================
# 3. ENDOGENOUS-THRESHOLD FLOW-SHARE FILTRATION & VALIDATION METRICS
# =====================================================================

def compute_cs_index(labels, src, dst, w, N):
    """Worker-weighted Global Interaction Index CS_w (adapts OECD 2026 Box 3.1 p. 37 1/N_i mean to o_i/M)."""
    lab = _relabel(labels)
    B = int(lab.max()) + 1
    o = np.bincount(src, weights=w, minlength=N).astype(np.float64)
    d = np.bincount(dst, weights=w, minlength=N).astype(np.float64)
    M = float(o.sum())
    oc = np.bincount(lab, weights=o, minlength=B)
    dc = np.bincount(lab, weights=d, minlength=B)
    # Inter-unit flows within the same cluster c: i != j and lab[i] == lab[j]
    m = (src != dst) & (lab[src] == lab[dst])
    s, t, wt = src[m], dst[m], w[m].astype(np.float64)
    f_out = np.bincount(s, weights=wt, minlength=N)  # from i to elsewhere in c
    f_in = np.bincount(t, weights=wt, minlength=N)   # from elsewhere in c to i
    d_else = dc[lab] - d
    o_else = oc[lab] - o
    term1 = np.where((o > 0) & (d_else > 0), (f_out * f_out) / np.maximum(o * d_else, 1e-300), 0.0)
    term2 = np.where((o_else > 0) & (d > 0), (f_in * f_in) / np.maximum(o_else * d, 1e-300), 0.0)
    return float(np.sum(o * (term1 + term2)) / M)

def threshold_filtration_partition(N, src, dst, w, theta, mode="wcc"):
    """
    Connect i -> j (i != j) if w_ij / o_i >= theta (directed commuting share).
    mode='wcc': weakly connected components of all edges >= theta.
    mode='primary': each i links to argmax_{j!=i} p_ij iff >= theta (prevents chaining).
    """
    o = np.bincount(src, weights=w, minlength=N).astype(np.float64)
    m = src != dst
    s, t, wt = src[m], dst[m], w[m].astype(np.float64)
    p = wt / np.maximum(o[s], 1e-300)
    par = np.arange(N, dtype=np.int32)
    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            par[rb] = ra
    if mode == "wcc":
        sel = p >= theta
        for u, v in zip(s[sel], t[sel]):
            union(int(u), int(v))
    elif mode == "primary":
        best_p = np.zeros(N, dtype=np.float64)
        best_j = np.full(N, -1, dtype=np.int32)
        for u, v, pv in zip(s, t, p):
            if pv > best_p[u]:
                best_p[u] = pv
                best_j[u] = v
        for u in range(N):
            if best_j[u] >= 0 and best_p[u] >= theta:
                union(u, int(best_j[u]))
    else:
        raise ValueError(mode)
    return _relabel(np.array([find(i) for i in range(N)], dtype=np.int32))

def delineate_endogenous_cs(N, src, dst, w, mode="wcc", grid=None):
    if grid is None:
        grid = np.linspace(0.01, 0.45, 89)
    best_th, best_cs, best_lab = None, -1.0, None
    curve = []
    for th in grid:
        lab = threshold_filtration_partition(N, src, dst, w, float(th), mode=mode)
        cs = compute_cs_index(lab, src, dst, w, N)
        B = int(lab.max()) + 1
        curve.append((float(th), cs, B))
        if cs > best_cs:
            best_cs = cs; best_th = float(th); best_lab = lab
    return best_lab, best_th, best_cs, curve

def delineate_endogenous_percolation(N, src, dst, w, mode="wcc", grid=None):
    if grid is None:
        grid = np.linspace(0.01, 0.45, 89)
    best_th, best_chi, best_lab = None, -1.0, None
    for th in grid:
        lab = threshold_filtration_partition(N, src, dst, w, float(th), mode=mode)
        sz = np.bincount(lab).astype(np.float64)
        if len(sz) <= 1:
            chi = 0.0
        else:
            sz_s = np.sort(sz)[:-1]  # exclude giant component
            chi = float(np.sum(sz_s * sz_s) / np.sum(sz_s))
        if chi > best_chi:
            best_chi = chi; best_th = float(th); best_lab = lab
    return best_lab, best_th, best_chi

def gini(x):
    x = np.asarray(x, dtype=np.float64)
    x = x[np.isfinite(x) & (x >= 0)]
    if len(x) == 0 or x.sum() == 0:
        return np.nan
    xs = np.sort(x)
    n = len(xs)
    return float((2.0 * np.sum(np.arange(1, n + 1) * xs) / (n * xs.sum())) - (n + 1.0) / n)

def compute_cvm(labels, N, adj_edges):
    """Exact Morel-Balbi & Kirkley (2024) Contiguity Violation Measure (Eqs. 20-21)."""
    lab = _relabel(labels)
    B = int(lab.max()) + 1
    # Build adjacency per cluster
    adj = [[] for _ in range(N)]
    for a, b in adj_edges:
        a, b = int(a), int(b)
        if lab[a] == lab[b]:
            adj[a].append(b); adj[b].append(a)
    vis = np.zeros(N, dtype=bool)
    c_sizes = [[] for _ in range(B)]
    for i in range(N):
        if vis[i]:
            continue
        stack = [i]; vis[i] = True; cnt = 0
        while stack:
            u = stack.pop(); cnt += 1
            for v in adj[u]:
                if not vis[v]:
                    vis[v] = True; stack.append(v)
        c_sizes[lab[i]].append(cnt)
    ceff_sum = 0.0
    n_broken = 0
    for r in range(B):
        ss = np.array(c_sizes[r], dtype=np.float64)
        p = ss / ss.sum()
        ceff_sum += math.exp(-float(np.sum(p * np.log(p))))
        if len(ss) > 1:
            n_broken += 1
    return (ceff_sum - B) / B, n_broken / B

def evaluate_partition(labels, src, dst, w, N, area_km2=None, adj_edges=None):
    lab = _relabel(labels)
    B = int(lab.max()) + 1
    o = np.bincount(src, weights=w, minlength=N).astype(np.float64)
    d = np.bincount(dst, weights=w, minlength=N).astype(np.float64)
    M = float(o.sum())
    oc = np.bincount(lab, weights=o, minlength=B)
    dc = np.bincount(lab, weights=d, minlength=B)
    same = lab[src] == lab[dst]
    wc = np.bincount(lab[src[same]], weights=w[same].astype(np.float64), minlength=B)
    w_int = float(wc.sum())
    w_diag = float(w[src == dst].sum())
    sc_glob = w_int / M
    sc_off = (w_int - w_diag) / max(M - w_diag, 1.0)
    sc_unit = np.where((oc + dc) > 0, 2.0 * wc / np.maximum(oc + dc, 1e-300), np.nan)
    sc_res = np.where(oc > 0, wc / np.maximum(oc, 1e-300), np.nan)
    sc_job = np.where(dc > 0, wc / np.maximum(dc, 1e-300), np.nan)
    sc_min_sym = np.minimum(sc_res, sc_job)
    # Only active clusters (oc > 0)
    act = oc > 0
    cs = compute_cs_index(lab, src, dst, w, N)
    Q = eval_modularity_dir(lab, src, dst, w, N)
    # Balance (OECD 2026: 1 - Gini(workers/jobs))
    ratio = oc[act & (dc > 0)] / dc[act & (dc > 0)]
    bal = 1.0 - gini(ratio)
    # Worker homogeneity
    hom_w = 1.0 - gini(oc[act])
    # Area homogeneity
    hom_a = np.nan
    if area_km2 is not None:
        ac = np.bincount(lab, weights=np.where(np.isfinite(area_km2), area_km2, 0.0), minlength=B)
        hom_a = 1.0 - gini(ac[act])
    # Size dynamic range (decades)
    op = oc[act]
    dec = float(np.log10(op.max() / max(op.min(), 1.0))) if len(op) > 1 else 0.0
    # Mutual information of (res_cluster, work_cluster)
    # H(C_r), H(C_w), H(C_r, C_w)
    key = lab[src].astype(np.int64) * B + lab[dst].astype(np.int64)
    uk, inv = np.unique(key, return_inverse=True)
    wrs = np.bincount(inv, weights=w.astype(np.float64))
    Hr = -sum(_xlog2x(x / M) for x in oc if x > 0)
    Hw = -sum(_xlog2x(x / M) for x in dc if x > 0)
    Hrw = -sum(_xlog2x(x / M) for x in wrs if x > 0)
    nmi_rw = (Hr + Hw - Hrw) / max(0.5 * (Hr + Hw), 1e-12)
    # Off-diagonal conditional cohesion: SC_off
    out = {
        "B": B,
        "SC_glob": sc_glob,
        "Leak_glob": 1.0 - sc_glob,
        "SC_off": sc_off,
        "SC_med": float(np.nanmedian(sc_unit[act])),
        "SC_p10": float(np.nanpercentile(sc_unit[act], 10)),
        "SC_min": float(np.nanmin(sc_unit[act])),
        "SC_min_rj_med": float(np.nanmedian(sc_min_sym[act])),
        "CS": cs,
        "Q_dir": Q,
        "Bal_wj": bal,
        "Hom_w": hom_w,
        "Hom_a": hom_a,
        "NMI_rw": nmi_rw,
        "Decades_w": dec,
        "n_singletons": int(np.sum(np.bincount(lab, minlength=B) == 1)),
    }
    if adj_edges is not None:
        cvm, fbr = compute_cvm(lab, N, adj_edges)
        out["CVM"] = cvm
        out["frac_broken"] = fbr
    # Scaling of unit self-containment with log10(worker size): slope d(SC_unit)/d(log10 o_c)
    ok = act & np.isfinite(sc_unit) & (oc > 0)
    if ok.sum() >= 5:
        lx = np.log10(oc[ok])
        sy = sc_unit[ok]
        slope = float(np.cov(lx, sy, ddof=1)[0, 1] / np.var(lx, ddof=1))
        out["SC_size_slope"] = slope
    else:
        out["SC_size_slope"] = np.nan
    return out

def ols_scaling(x, y):
    """Log-log OLS scaling y = a * x^beta with HC1 robust SE and R2."""
    x = np.asarray(x, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    m = np.isfinite(x) & np.isfinite(y) & (x > 0) & (y > 0)
    lx, ly = np.log(x[m]), np.log(y[m])
    n = len(lx)
    if n < 5:
        return {"n": n, "beta": np.nan, "se_hc1": np.nan, "r2": np.nan, "beta_quad": np.nan}
    xm, ym = lx.mean(), ly.mean()
    dx = lx - xm
    sxx = float(np.sum(dx * dx))
    beta = float(np.sum(dx * (ly - ym)) / sxx)
    alpha = ym - beta * xm
    res = ly - (alpha + beta * lx)
    r2 = 1.0 - float(np.sum(res * res) / np.sum((ly - ym) ** 2))
    # HC1 robust variance
    vcov = (n / max(n - 2, 1)) * float(np.sum((dx * res) ** 2)) / (sxx * sxx)
    se_hc1 = math.sqrt(vcov)
    # Quadratic check: curvature gamma in log y = a + b log x + g (log x - xm)^2
    X = np.column_stack([np.ones(n), dx, dx * dx])
    coef, *_ = np.linalg.lstsq(X, ly, rcond=None)
    return {"n": int(n), "beta": beta, "se_hc1": se_hc1, "r2": r2, "curv": float(coef[2])}

def ami_partitions(a, b):
    from sklearn.metrics import adjusted_mutual_info_score, normalized_mutual_info_score
    return float(adjusted_mutual_info_score(a, b)), float(normalized_mutual_info_score(a, b))

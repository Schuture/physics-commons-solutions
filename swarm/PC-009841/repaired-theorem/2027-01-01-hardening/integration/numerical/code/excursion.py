"""S2 path, P3 excursions, and an independent finite-state propagation."""
from math import log1p, exp
import numpy as np
from scipy import sparse

from common import tv
from chain import Local, conditional, draw_total, step
from informative import Weights, floor


def deletion(u):
    """Stable sign choice. The rank-at-most-two factor sends u to e_last."""
    d = len(u)
    sign = -1. if u[-1].real > 0 else 1.
    v = u.copy()
    v[-1] -= sign
    H = np.eye(d)-np.outer(v, v.conj())/(1-sign*u[-1])
    H[-1] *= sign
    return H


def unitary_path(U, rng):
    """Return the 2m matrices. Only the second half depends on U."""
    m = len(U)
    path = []
    W = np.empty((0, 0), complex)
    for j in range(1, m+1):
        u = rng.standard_normal(j)+1j*rng.standard_normal(j)
        H = deletion(u/np.linalg.norm(u))
        V = np.eye(j, dtype=complex)
        V[:-1, :-1] = W
        W = H.conj().T @ V
        path.append(W)
    V = U @ W.conj().T
    factors = []
    for _ in range(m):
        H = deletion(V[:, -1])
        V = (H @ V)[:-1, :-1]
        factors.append(H.conj().T)
    for j, H in enumerate(reversed(factors), 1):
        W = W.copy()
        W[:j] = H @ W[:j]
        path.append(W)
    assert np.max(abs(W-U)) < 1.e-10
    path[-1] = U
    return path


def bridge(U, k, alpha, nu, N, rng, backend="subset", fit_rule="trials"):
    m = len(U)
    return [Weights(V[:, :(k*len(V)+m-1)//m], alpha, nu, N, backend=backend,
                    fit_rule=fit_rule)
            for V in unitary_path(U, rng)]


def attempt(path, rng, cap=None):
    """Stop at first positive-time bottom return, first top hit, or cap."""
    m = path[-1].m
    cap = m**5 if cap is None else cap
    layer = s = 0
    for count in range(1, cap+1):
        move = int(rng.integers(4))
        if move < 2:
            if layer > 0:
                item = path[layer-1]
                s = step(item.m, s, item.weight, rng)
        else:
            j = layer + (1 if move == 2 else -1)
            if j >= 0 and s < 1 << (path[j-1].m if j > 0 else 0):
                a = path[layer-1].weight(s) if layer else 1.
                b = path[j-1].weight(s) if j else 1.
                if rng.random()*a < b:
                    layer = j
        if layer == 0:
            return None, count
        if layer == len(path):
            return s, count
    return None, cap


def draw(U, k, alpha, nu, N, rng, pool=None, backend="subset", fit_rule="trials"):
    """Default is the fresh-path algorithm. Pass [path] for the fixed-path law."""
    m = len(U)
    work = 0
    for n in range(1, m**4+1):
        path = (bridge(U, k, alpha, nu, N, rng, backend=backend, fit_rule=fit_rule) if pool is None
                else pool[int(rng.integers(len(pool)))])
        s, trials = attempt(path, rng)
        work += trials
        if s is not None:
            top = path[-1]
            for _ in range(m*m):
                s = step(m, s, top.weight, rng)
            # Evaluator deterministic, so retrieving this entry is equivalent
            # to a fresh evaluation, including at an all-zero joint vector.
            return draw_total(s, top.row(s), rng), s, n, work, False
    return 0, 0, m**4, work, True


def horizontal(w):
    """Sparse row-stochastic S1 kernel for a strictly positive table."""
    m = len(w).bit_length()-1
    s = np.arange(len(w))
    flips = [s]+[s^(1 << i) for i in range(m)]
    row = np.tile(s, m+1)
    col = np.concatenate(flips)
    val = np.where(row == col, .5, .5/m)
    D = sparse.csr_matrix((val, (row, col)), shape=(len(w),)*2)
    return (D @ sparse.diags(1/(D @ w)) @ D @ sparse.diags(w)).tocsr()


def arrival(weights, cap, stop=1.e-14):
    """Propagate a single attempt on all interior states, killing both ends.

    weights includes bottom and top. Residual mass below stop is treated as
    failure. Returns the neglected upper bound separately (zero at cap).
    """
    lengths = [len(w) for w in weights]
    assert lengths[0] == 1 and lengths[-1] == lengths[-2]
    offsets = np.r_[0, np.cumsum(lengths[1:-1])]
    matrices, rows, cols, jumps = [], [], [], []
    for i in range(1, len(weights)-1):
        w = weights[i]
        holds = np.full(len(w), .5)
        for k in (i-1, i+1):
            shared = min(len(w), lengths[k])
            q = .25*np.minimum(1., weights[k][:shared]/w[:shared])
            holds[:shared] -= q
            if k == len(weights)-1:
                absorb = q
            elif k > 0:
                a = np.arange(shared)
                rows.append(offsets[i-1]+a)
                cols.append(offsets[k-1]+a)
                jumps.append(q)
        matrices.append(.5*horizontal(w)+sparse.diags(holds))
    T = sparse.block_diag(matrices, format="csr")
    if jumps:
        T += sparse.csr_matrix((np.concatenate(jumps),
                               (np.concatenate(rows), np.concatenate(cols))), shape=T.shape)
    T = T.T.tocsr()
    p = np.zeros(T.shape[0])
    p[0] = .25*min(1., weights[1][0])
    duration = 1.
    mu = np.zeros(lengths[-1])
    horizon = 1
    while horizon < cap and p.sum() >= stop:
        duration += p.sum()
        mu += p[offsets[-2]:]*absorb
        p = T @ p
        horizon += 1
    eps = p.sum() if horizon < cap else 0.
    assert np.max(mu-weights[-1]) < 1.e-12
    return mu, dict(steps=duration, horizon=horizon, residual=eps, survivor=p.sum())


def pooled(paths, stop=1.e-14):
    """Exact capped sampler law, to the stated propagated residual.

    The path index is uniform and fresh at each attempt. In the reported
    experiments the pool is one auxiliary Haar path per test circuit.
    """
    top = paths[0][-1]
    m = top.m
    attempts = m**4
    mu = np.zeros(1 << m)
    worst = total = remain = horizon = 0.
    for path in paths:
        assert np.array_equal(path[-1].R, top.R)
        weights = [np.ones(1)]+[np.maximum(floor(t.m), t.table().sum(axis=1)) for t in path]
        arrival_mass, info = arrival(weights, m**5, stop)
        mu += arrival_mass/len(paths)
        total += info["steps"]/len(paths)
        remain += info["residual"]/len(paths)
        worst = max(worst, info["survivor"])
        horizon = max(horizon, info["horizon"])
    p = mu.sum()
    assert 0 < p < 1
    timeout = exp(attempts*log1p(-p))
    w = weights[-1]
    initial = mu/p
    mixed = Local(w).power(initial, m*m)
    out = conditional((1-timeout)*mixed, top.table())
    out[0, 0] += timeout
    assert abs(out.sum()-1) < 1.e-9
    return out, dict(success=p, timeout=timeout, attempts=(1-timeout)/p,
                     mean_steps=total, max_horizon=horizon, survivor=worst,
                     propagation_error=remain*attempts, arrival_tv=tv(initial, w/w.sum()),
                     final_tv=tv(mixed, w/w.sum()))


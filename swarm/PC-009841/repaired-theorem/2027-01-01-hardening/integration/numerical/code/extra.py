"""Higher precision and subset-free controls, including one full small table."""
from pathlib import Path
from math import ceil
import argparse
import json
import mpmath as mp
import numpy as np

from bench import DATA, circuit, random
from closed import score_row
from common import pair, indices, evaluate
from spin import marker_coefficients
from informative import Weights, warm_law, clip
from reference import exact
from excursion import draw


def high_scores(R, ix, N):
    """mpmath, powers of DD^* instead of a numerical singular factorization."""
    m, k = R.shape
    h = len(ix)
    with mp.workdps(70):
        Z = mp.matrix(R[ix].tolist())
        D = Z @ Z.T
        A = D @ D.H
        B = mp.eye(h)
        v = [[] for _ in ix]
        u = [[] for _ in ix]
        tr = []
        g = [mp.mpf(1)]
        for j in range(N+1):
            for i in range(h):
                u[i].append(mp.re(B[i, i]) if j else mp.mpf(0))
                v[i].append(sum(B[i, r]*D[r, i] for r in range(h)))
            tr.append(sum(q[-1] for q in u))
            if j:
                g.append(sum(g[j-l]*tr[l] for l in range(1, j+1))/(2*j))
            B = B @ A
        F2 = [mp.mpf(0)]*(N+1)
        F3 = [mp.mpf(0)]*(N+1)
        for x, y in zip(u, v):
            U = [mp.mpf(0)]
            for j in range(1, N+1):
                a = sum(x[l]*x[j-l] for l in range(j))
                b = sum(mp.re(y[l]*mp.conj(y[j-l-1])) for l in range(j))
                U.append(a+mp.mpf("1.5")*b)
                F2[j] += a+b/2
                F3[j] += sum(x[l]*U[j-l] for l in range(1, j))
        values = [g[N], sum(g[N-l]*F2[l] for l in range(N+1)),
                  sum(g[N-l]*F3[l] for l in range(N+1))]
        G = mp.rf(mp.mpf(k)/2, N)/mp.factorial(N)*mp.binomial(h+2*N-1, 2*N)/mp.binomial(m+2*N-1, 2*N)
        out = []
        for d in (0, 2, 3):
            c = marker_coefficients(2*N, h, d)
            out.append(float(sum(t*r.numerator/r.denominator for t, r in zip(values, c))/G))
        return np.array(out)


def checks():
    c = []
    for k, h, N in [(8, 3, 140), (8, 8, 64), (16, 11, 32), (16, 16, 16)]:
        R = circuit(16, 0)[:, :k]
        mask = (1 << h)-1
        scores = np.array([score_row(pair(R), k, mask, N, d)[N] for d in [0, 2, 3]])
        mpval = high_scores(R, indices(mask), N)
        err = np.max(abs(scores-mpval)/np.maximum(1, abs(mpval)))
        assert err < 1.e-9
        c.append(dict(k=k, h=h, N=N, error=err))
    large = []
    for a, nu in [(.5, .5), (.25, 1.)]:
        R = circuit(14, 0)[:, :ceil(14*a)]
        tab = Weights(R, a, nu)
        tabx = Weights(R, a, nu, extended=True)
        for h in (2, 4, 6, 8, 10):
            mask = (1 << h)-1
            x, y = tab.raw(mask)[0], tabx.raw(mask)[0]
            err = np.max(abs(x-y))
            assert err < 1.e-10
            large.append(dict(alpha=a, nu=nu, h=h, error=err))
    U = circuit(6, 0)
    R = U[:, :3]
    sub = Weights(R, .5, .5, N=2)
    alt = Weights(R, .5, .5, N=2, backend="sites")
    x, y = sub.all_degrees()[0], alt.all_degrees()[0]
    diff = np.max(abs(x-y))
    assert diff < 1.e-12
    q, _ = warm_law(clip(y[-1]), 6, 3, .5)
    err = evaluate(q, *exact(R, .5, 3)[:2])
    # A complete single fresh-path draw from each implementation, same stream.
    A = draw(U, 3, .5, .5, 2, random(12, 6, 0), backend="sites")
    T = draw(U, 3, .5, .5, 2, random(12, 6, 0), backend="subset")
    assert A == T
    # At n=4, degree 8 removes the entire projection error.
    mask = 7
    high = Weights(R, .5, .5, N=2, degree=8, backend="sites")
    full = high.raw(mask)[0][-1]
    exact_err = np.max(abs(exact(R, .5, 2)[0][mask]-full))
    assert exact_err < 1.e-12
    return dict(closed_mp=c, harmonic_extended=large, site_max=diff,
                site_full=exact_err, site_warm_tv=err, site_draw=A)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=DATA)
    dest = p.parse_args().data/"extra.json"
    result = json.dumps(checks(), indent=2)
    print(result)
    dest.write_text(result+"\n")


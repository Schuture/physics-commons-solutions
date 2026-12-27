"""Floating-point separation with a local projection step."""

import time, sys
import numpy as np
import oracle as O, dense


def exchange(
    obj,
    verbose=False,
    maxit=24,
    warm=3,
    weight=30,
    tol=0.001,
    cut=0.28,
    keep=0.05,
    step=0.0015,
    threshold=1e-10,
    limit=(100, 160),
    start=None,
):
    u, v = obj.E[0], obj.O[0]
    eids = u.samp
    oids = v.samp
    t0 = time.time()
    base = None
    best = -1.0e50
    if start is not None:
        base = start.copy()
    for j in range(maxit):
        t = time.time()
        ev, od = obj.sub(eids, oids)
        y, val, status, it = dense.solve(
            ev, od, scale=weight if base is not None else 1, base=base, tol=tol
        )
        if val < threshold and base is not None:
            if verbose:
                print("retry global", val, it, flush=True)
            y, val, status, it = dense.solve(ev, od, scale=1, base=None, tol=tol)
        ge, go = obj.eval(y)
        lo = min(ge.min(), go.min(), obj.small(y))
        if verbose:
            print(
                "%2d %4d/%4d %.4g -> %.3g %.3g (%d) %.3f"
                % (j, len(eids), len(oids), val, ge.min(), go.min(), it, time.time() - t),
                flush=True,
            )
        if lo > best:
            best = lo
            by = y.copy()
            bval = val
        if val < threshold or lo > val * cut:
            break
        ni = O.newids(ge, u, val * 0.75, limit[0])
        oi = O.newids(go, v, val * 0.75, limit[1])
        h = max(val * 20, keep) if keep > 0 else np.inf
        eids = np.union1d(eids[ge.ravel()[eids] < h], ni)
        oids = np.union1d(oids[go.ravel()[oids] < h], oi)
        if j + 1 >= warm:
            base = y
    return bval, best, obj.P @ by, j + 1, time.time() - t0


def cmd():
    n, h = map(int, sys.argv[1:3])
    B, warm, w, keep = map(float, sys.argv[3:7])
    rec = list(map(float, sys.argv[7:11]))
    g = O.Template(n, h, B=B, step=0.0015)
    ob = O.Exchange(g, rec)
    v, l, z, j, dt = exchange(ob, True, warm=warm, weight=w, keep=keep)
    print(v, l, j, dt, "max y", max(abs(z)), flush=True)


if __name__ == "__main__":
    cmd()

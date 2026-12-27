"""Recover a numerical starting point from an earlier rounded local trial.
Only used for the search. All new functional weights are verified independently.
"""

import numpy as np
from math import lcm
import json
from pathlib import Path
import os
from scipy.linalg import lu_factor, lu_solve
import refined
from balance import *


def restore(P, y):
    # Equilibrate the rows and columns. Iteratively refine with integer residuals.
    M = fixed(P)
    b = np.asarray(y, object)
    x = np.zeros(len(y), object)
    A = P.copy()
    s = np.ones(len(A))
    t = s.copy()
    for _ in range(12):
        v = 1 / np.linalg.norm(A, axis=0)
        A *= v
        t *= v
        v = 1 / np.linalg.norm(A, axis=1)
        A *= v[:, None]
        s *= v
    lu = lu_factor(A)
    for _ in range(6):
        r = b * scale - M @ x
        d = lu_solve(lu, s * real(r)) * t
        x += np.array([round(v) for v in d], object)
    return x


def transfer(r, model0):
    n = model0.N
    kind, N, H, B, y, *other = r
    assert n == N
    z = []
    for sl in model0.sl:
        z.extend(restore(model0.P0[sl, sl], y[sl]))
    if kind in ("v", "c"):
        z.append(other[2] * IQ.sector(*other[:2])[1])
    elif kind != "m":
        z.append(other[1] * IQ.row(kind, other[0])[1])
    z = np.asarray(z, float)
    return z / np.linalg.norm(z)


def recover(r, ob):
    model0 = ob.obj.g if isinstance(ob, Augment) else ob.g
    w = transfer(r, model0)
    if len(ob.P) > len(w):
        w = np.r_[w, 0.0]
    if len(ob.P) < len(w):
        w = w[:-1]
    v = np.linalg.solve(ob.P, w)
    return v / np.linalg.norm(v)


def distribution(a, sector):
    i = np.flatnonzero(a == a.min())
    j = i[0] % sector.num
    sl = sector.grp[j]
    if sl < len(sector.lines):
        D = sector.lines[sl].x[j - sector.dslices[sl].start]
    else:
        D = None
    print("min", float(a.min()), sl, D)
    m = np.min(a[:, sector.samp], axis=0)
    print(
        "active samples",
        len(m),
        [(v, int((m < v).sum())) for v in (1.0e-5, 0.001, 0.01, 0.02, 0.1, 0.2, 0.5, 1.0)],
    )
    print(
        "active minima",
        [(v, len(tight_ids(a, sector, v, 800, 0))) for v in (1.0e-7, 1.0e-4, 0.01, 0.2)],
    )
    print(
        "active with offsets",
        [(v, len(tight_ids(a, sector, v, 800, 1))) for v in (1.0e-7, 1.0e-4, 0.01, 0.2)],
    )


def test(raw, location, step):
    os.environ["N3_GEOMETRY"] = "1"
    r = json.loads(Path(raw).read_text().splitlines()[int(location)])
    kind, n, h, B, alpha, *x = r
    step = float(step)
    zone = "tip"
    g = model(n, tune(n), zone, step, 10)
    t = time.time()
    base, fac = rescale(g, [x / UNIT for x in B], 0)
    if kind in ("c", "v"):
        aug = Augment(base, [forms("in", x[0] / 1.0e6, x[1] / 1.0e6)])
    else:
        aug = Augment(base, [IQ.target(kind, x[0])])
    if kind == "v":
        combine(aug, *x[3:])
    else:
        convert(aug, 3, 0.28, 0.6)
    print("setup", time.time() - t, flush=True)
    a = recover(r, aug)
    print("recovered", time.time() - t, "aux", a[-1], "small", aug.small(a), flush=True)
    for i in range(2):
        if i:
            refined.install(aug)
        ev, od = aug.eval(a)
        print("adjust" if i else "regular", time.time() - t)
        for val, sec in ((ev, aug.E[0]), (od, aug.O[0])):
            distribution(val, sec)


if __name__ == "__main__":
    test(*sys.argv[1:])

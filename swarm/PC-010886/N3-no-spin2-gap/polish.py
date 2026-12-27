"""Prove affine consequences in the four variables s,e,L,r by nonnegative
combinations of lower controls from already verified OPE functionals.
"""

import numpy as np
from math import comb
from pathlib import Path
import verify as V
import light
from radial import require
from domains import UNIT
from inequalities import DIGIT


def lower_jet(r, rect, k=6):
    _, n, h, box, y, *rest = r
    s, t, e, f = rect
    require(box[0] <= s < t <= box[1] and box[2] <= e < f <= box[3])
    _, _, B, F = V.unpack(["m", n, h, list(rect), y])
    Pe = V.tab(n, h, 0, False, True)
    Ps = V.tab(n, h, 0, True, True)
    I = light.id_poly(F)
    U = light.conv_even(V.project(Pe, F, False))
    if hasattr(Ps[0], "rounded"):
        P = Ps[0].lower_isolated(F, B)
    else:
        P = V.project(Ps, F, True)
    Y = light.matrix(U, Pe[1], light.conv_odd(P), Ps[1])
    J = light.joint_matrix(Y, I, Pe[1], Ps[1])
    A, R = light.external(J, B, k)
    a, b, c, d, i, j = A - R
    require(a.shape == (k + 1, k + 1))
    # Multipliers of the separate terms nonnegative on the OPE rectangle.
    return np.stack([np.minimum(a, b), c, d, np.minimum(i, j)])


def pairs(a, b):
    return [(a, a), (a, b), (b, b)]


def product_jet(J, ope):
    x0, x1, r0, r1 = ope
    require(0 < x0 < x1 and 0 < r0 < r1)
    a, c, d, I = J
    T = np.empty((*a.shape, 3, 3), object)
    for i, (x, y) in enumerate(pairs(x0, x1)):
        for j, (u, v) in enumerate(pairs(r0, r1)):
            T[:, :, i, j] = 2 * DIGIT**4 * I + (x * y) * (
                2 * DIGIT**2 * a + (u + v) * DIGIT * d + 2 * u * v * c
            )
    return T


def reduce_jet(T, bits=90):
    k = len(T) - 1
    w = np.array([comb(k, i) for i in range(k + 1)], object)
    denom = np.outer(w, w)[:, :, None, None]
    shift = max(0, max(abs(T).flat).bit_length() - bits)
    return (T >> shift) // denom


def coords(rect, ope, k=6):
    s, t, e, f = rect
    a, b, c, d = ope
    ans = np.empty((k + 1, k + 1, 3, 3, 6), object)
    for i in range(k + 1):
        for j in range(k + 1):
            for u, (x, y) in enumerate(pairs(a, b)):
                for v, (p, q) in enumerate(pairs(c, d)):
                    m = 4 * DIGIT**2 // UNIT
                    ans[i, j, u, v] = [
                        4 * k * DIGIT**2,
                        m * (s * (k - i) + t * i),
                        m * (e * (k - j) + f * j),
                        2 * k * DIGIT * (x + y),
                        2 * k * DIGIT * (p + q),
                        k * (x + y) * (p + q),
                    ]
    return ans


# Fixed scales used to read rational half spaces and dual weights.
SCALE = 10**10
MULT = 10**16
PREC = 90


def onto(n, lo, hi, d):
    """Degree n Bernstein restriction matrix, scaled by d^n."""
    require(0 <= lo < hi <= d)

    def coeff(u, k):
        return np.array([comb(k, j) * (d - u) ** (k - j) * u**j for j in range(k + 1)], object)

    return np.stack([np.convolve(coeff(lo, n - j), coeff(hi, j)) for j in range(n + 1)])


def restrict(T, source, target):
    """Always enclose down after restricting each axis."""
    require(len(source) == len(target) == 8 and T.ndim == 4)
    for i, n in enumerate(T.shape):
        a, b = source[2 * i : 2 * i + 2]
        p, q = target[2 * i : 2 * i + 2]
        if (p, q) == (a, b):
            continue
        M = onto(n - 1, p - a, q - a, b - a)
        X = np.moveaxis(T, i, 0)
        X = (M @ X.reshape(n, -1)).reshape(X.shape) // (b - a) ** (n - 1)
        T = np.moveaxis(X, 0, i)
    return T


def implication(T, X, plane, mults):
    """At every control point the weighted sum must strictly exceed the target."""
    require(len(mults) == len(T) and all(type(m) is int and m >= 0 for m in mults))
    left = sum(m * t for m, t in zip(mults, T)) * (SCALE * X[..., 0])
    require(len(plane) == 6 and all(type(c) is int for c in plane))
    right = (X @ np.array(plane, object)) * ((1 << PREC) * MULT)
    return (left > right).all()


def worker(task):
    r, R, check = task
    if check:
        # These mixed functionals have not yet had their ordinary and tail
        # signs checked. We do not use the resulting isolated sign here.
        require(r[0] == "v")
        V.worker((check, r))
    return reduce_jet(product_jet(lower_jet(r, R[:4]), R[4:]), PREC)


def run(jobs):
    import json
    import time
    from multiprocessing import get_context

    start = time.time()
    root = Path(__file__).resolve().parent
    info = json.loads((root / "polish.json").read_text())
    reference, ids, planes, cells = [info[k] for k in ("reference", "supports", "planes", "cells")]
    require(all(type(i) is int for i in reference) and len(reference) == 8)
    data = V.load_data(root / "ope.jsonl")
    count = len(data)
    extra = V.load_data(root / "supplement.jsonl")
    data += extra
    require(ids and all(type(i) is int and 1 <= i <= len(data) for i in ids))
    require(all(i in ids for i in range(count + 1, len(data) + 1)))
    tasks = [(data[i - 1], reference, i if i > count else 0) for i in ids]
    require(planes and cells and 1 <= jobs <= 8)
    box = V.TARGET[2:]
    bounds = [V.OPE[key] for key in ("xl", "xh", "rl", "rh")]
    main = V.load_data(root / "certificates.jsonl")
    require(V.covered(box, [r[3] for r in main] + [c[0] for c in cells], True))
    V.preload([("m", r[1], r[2]) for r in extra], jobs=jobs)
    with get_context("fork").Pool(jobs) as pool:
        tables = pool.map(worker, tasks)
    for rect, weights in cells:
        require(len(weights) == len(planes) and all(type(n) is int for n in rect))
        forms = [restrict(U, reference, rect + list(bounds)) for U in tables]
        X = coords(rect, bounds)
        for plane, w in zip(planes, weights):
            require(implication(forms, X, plane, w), "invalid supporting hyperplane")
    print("affine constraints in (1,s,e,L,V/L,V)", planes, flush=True)
    print(
        "PASS",
        len(cells),
        "cells and",
        len(planes),
        "affine bounds in %.1f s" % (time.time() - start),
    )

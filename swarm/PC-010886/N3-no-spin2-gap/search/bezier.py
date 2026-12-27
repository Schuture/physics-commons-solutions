"""Mixed search with more external information for the low terms.

Small polynomial interpolation for deciding where to search only.
Success is judged from scratch with the unapproximated verifier.
"""

from blossom import *
import math
from itertools import product


def lowterms(g, s, e):
    def interp(P, D):
        w = P * ld(D) ** np.arange(len(P))
        return np.array(w / w.sum(), float)

    we = interp(g.Ze, e - 1)
    ws = interp(g.Zs, 2 * s - 1) * (1 + 1 / (25 * (2 * s - 1)))
    u, v, w, x = [
        float((ld(p) - ld(a.numerator) / a.denominator) / (ld(b.numerator) / b.denominator))
        for p, (a, b) in zip((ld(s), ld(e), (ld(s) + ld(e)) / 2, (ld(e) - ld(s)) ** 2), g.box)
    ]
    assert max(map(abs, (u, v, w, x))) <= 1.0001

    def array(key, x, p, h):
        T = g.mats[key]
        A = np.zeros_like(np.asarray(T[0][2][-h:]))
        for i, j, M in T:
            A += M[-h:] * (x**i * p**j)
        return A

    low = np.zeros((3, g.n))
    I = np.zeros(g.n)
    for i, (j, k, y) in enumerate(((0, "A", u), (1, "B", v), (3, "R", w))):
        Y = array(k, 0, y, 1 + len(we))
        I[g.sl[j]] = Y[0]
        low[i, g.sl[j]] = we @ Y[1:]
    for j, k in [(2, "Q"), (3, "C")]:
        Y = array(k, x, w, len(ws))
        t = (4 * O.rho) ** (s - e) * ((g.B + ld(s)) / (g.B + ld(e))) ** g.N
        low[0, g.sl[j]] += (ws @ Y) * float(t)
    return I, low


def basis(n):
    # Map values on shifted cosine points to Bernstein coefficients.
    p = (1.0 - np.cos(np.pi * np.arange(n + 1) / n)) * 0.5
    B = np.column_stack([math.comb(n, k) * p**k * (1 - p) ** (n - k) for k in range(n + 1)])
    S = np.linalg.inv(B)
    return p, np.kron(S, S)


def convert(ob, terms=3, idscale=0.25, lightscale=0.6):
    aug = isinstance(ob, Augment)
    base = ob.obj if aug else ob
    s, t, e, f = base.box
    x, B = basis(terms)
    samples = [(s + (t - s) * u, e + (f - e) * v) for u, v in product(x, x)]
    g = base.g
    L = [lowterms(g, p, q) for p, q in samples]
    I = np.array([i for i, y in L])
    E = np.array([y for i, y in L])

    def change(X):
        V = B.astype(ld) @ X.reshape(len(B), -1).astype(ld)
        return np.array(V, float).reshape(X.shape)

    base.I = (change(I) @ base.P) * idscale
    base.eps = (change(E) @ base.P) * lightscale
    base.samples = samples
    if aug:
        c0 = -ob.rows[:, 0] * np.array([float(4 * O.rho) ** e for s, e in samples])[:, None]
        light = np.array([(g.B / (g.B + e)) ** g.N * ob.mat for s, e in samples])
        ob.c0 = change(c0) * idscale
        ob.light = change(light) * lightscale
    base.eval = MethodType(batched, base)


def apply_low(ob, verbose, terms=3, idscale=0.25, lightscale=0.6, **opt):
    convert(ob, terms, idscale, lightscale)
    return prune(ob, verbose, **opt)


def patch(
    B,
    n,
    sec=None,
    goal=None,
    zone="core",
    degree=10,
    terms=3,
    step=0.00064,
    cycles=18,
    idscale=0.25,
    lightscale=0.6,
    verbose=False,
    verify=True,
    **opts,
):
    args = dict(
        threshold=5e-14,
        maxit=cycles,
        tol=0.002,
        complete=0,
        expand=1,
        global_only=True,
        terms=terms,
        idscale=idscale,
        lightscale=lightscale,
        solver=apply_low,
        step=step,
        region=zone,
        degree=degree,
        verbose=verbose,
        verify=verify,
    )
    args.update(opts)
    return focus(B, n, sec, goal=goal, **args)


def test(n, zone, s, t, e, f, targets):
    B = ints(s, t, e, f)
    g = model(n, tune(n), zone, 0.00066, 11 if zone == "wing" else 10)
    for a, b in [(s, e), (t, f)]:
        X = g.data(a, b)
        Y = lowterms(g, a, b)
        print("compare", max(np.max(abs(x - y)) for x, y in zip(X[:2], Y)), flush=True)
    for a in targets:
        goal = None
        if "," in a:
            k, z = a.split(",")
            goal = k, round(float(z) * 1.0e6)
        sec = (1300000, 1740000) if zone == "wing" else (1455000, 1459000)
        tag, r, meta = patch(
            B,
            n,
            sec=sec,
            goal=goal,
            zone=zone,
            degree=g.degree,
            step=0.00066,
            verbose=True,
            verify=False,
        )
        print("trial", n, B, a, *meta, flush=True)


if __name__ == "__main__":
    n, zone, s, t, e, f, *targets = sys.argv[1:]
    test(int(n), zone, *map(float, (s, t, e, f)), targets)

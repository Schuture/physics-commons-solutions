"""Interpolated corner constraints and vectorized separation for local boxes.
As elsewhere, interpolation is only used by the numerical search.
"""

from prune import *
from types import MethodType


def batched(ob, y):
    def prod(obj, i, x):
        return np.column_stack([t.rows[i] @ x for t in obj])

    u, v = ob.E[0], ob.O[0]
    e = prod(ob.E, 0, y[ob.a])
    b = prod(ob.E, 1, y[ob.b])
    r = prod(ob.E, 2, y[ob.r])
    a, b, d = np.split(u.vals(np.hstack([e, b, r])), 3, axis=1)
    even = (a + b - np.hypot(a - b, d)) * 0.5
    z = prod(ob.O, 0, y[ob.q]) + prod(ob.O, 1, y[ob.r])
    return even.T.copy(), v.vals(z).T.copy()


def change(ob, amount, legs=True):
    aug = isinstance(ob, Augment)
    g = ob.obj if aug else ob
    assert len(g.E) == 9
    C = np.eye(3)
    C[1, :] = [-amount / 2, 1 + amount, -amount / 2]
    T = np.kron(C, C)

    def swap(X):
        return (T @ X.reshape(9, -1)).reshape(X.shape)

    g.I = swap(g.I)
    g.eps = swap(g.eps)
    if aug:
        ob.c0 = swap(ob.c0)
        ob.light = swap(ob.light)
    if legs:
        for sectors in (g.E, g.O):
            for k in range(len(sectors[0].rows)):
                Y = swap(np.stack([u.rows[k] for u in sectors]))
                for i, u in enumerate(sectors):
                    u.rows[k] = Y[i]
    g.eval = MethodType(batched, g)


def apply(ob, verbose, amount=0.5, legs=True, **opt):
    change(ob, amount, legs)
    return prune(ob, verbose, **opt)


def screen(
    box, n, sec, zone, degree, amount, verbose=False, check=False, step=0.0008, legs=True, **kw
):
    opts = dict(
        solver=apply,
        mid=2,
        degree=degree,
        region=zone,
        step=step,
        verify=check,
        verbose=verbose,
        global_only=True,
        amount=amount,
        legs=legs,
        expand=1,
        threshold=2.0e-13,
        maxit=17,
        tol=0.003,
        complete=0,
    )
    opts.update(kw)
    return focus(box, n, sec, **opts)


def try_out(s, t, e, f, n, amounts):
    for x in amounts:
        print("start", s, t, e, f, n, x, flush=True)
        box = ints(s, t, e, f)
        kind = "wing" if s > 0.58 else "core"
        sec = (1300000, 1740000) if kind == "wing" else select_bounds(box)
        tag, rec, z = screen(
            box,
            n,
            sec,
            kind,
            11 if kind == "wing" else 10,
            abs(x),
            verbose=True,
            check=False,
            legs=x >= 0,
        )
        print("end", n, x, box, *z, flush=True)


if __name__ == "__main__":
    n, s, t, e, f, *amount = sys.argv[1:]
    try_out(*map(float, (s, t, e, f)), int(n), list(map(float, amount)))

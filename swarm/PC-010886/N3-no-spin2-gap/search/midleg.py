"""Extra quadratic interpolation controls for ordinary spins at high s.

Numerical search only. These new rows do not replace any sign proof.
"""

from guarded import *
import guarded


def improve(ob, verbose=False, both=False, **opts):
    base = ob.obj
    g = base.g
    s, t, e, f = base.box
    grid = [(u, v) for u in (s, (s + t) / 2, t) for v in (e, (e + f) / 2, f)]
    assert len(base.E) == 4
    extra = [[] for _ in range(9)]
    verts = (0, 2, 6, 8)
    T = np.array([[1.0, 0, 0], [-0.5, 2.0, -0.5], [0, 0, 1.0]])
    U = np.kron(T, T)
    for j, (name, sl) in enumerate(zip("ABR", (base.a, base.b, base.r))):
        a, b = map(float, g.box[j])
        nc = len(base.E[0].rows[j])
        values = {}

        def get(x):
            if x not in values:
                values[x] = g.get(name, 0, (x - a) / b)[:nc] @ base.P[sl, sl]
            return values[x]

        nodes = [get((u, v, (u + v) / 2)[j]) for u, v in grid]
        for i, idx in enumerate(verts):
            z = base.E[i].rows[j]
            # Check the shape and scaling against a known original row.
            assert np.max(abs(nodes[idx] - z)) < 1.0e-7 * (1 + np.max(abs(z)))
        for i in range(9):
            if i not in verts:
                extra[i].append(sum(c * x for c, x in zip(U[i], nodes) if c))
        values.clear()
        del nodes
    more = [[] for _ in range(9)]
    if both:
        pa, pb = map(float, g.box[2])
        xa, xb = map(float, g.box[3])
        for j, (name, sl) in enumerate(zip("QC", (base.q, base.r))):
            nc = len(base.O[0].rows[j])
            nodes = []
            for i, (u, v) in enumerate(grid):
                if i in verts:
                    nodes.append(base.O[verts.index(i)].rows[j])
                else:
                    dat = g.get(name, ((v - u) ** 2 - xa) / xb, ((u + v) / 2 - pa) / pb)[:nc]
                    nodes.append(dat @ base.P[sl, sl])
            for i in range(9):
                if i not in verts:
                    more[i].append(sum(c * x for c, x in zip(U[i], nodes) if c))
            del nodes, dat
    for i, z in enumerate(extra):
        if i not in verts:
            base.E.append(O.Sector(g.ev, z, base.E[0].ntail))
            base.O.append(O.Sector(g.od, more[i], base.O[0].ntail) if both else base.O[0])
    return guarded.corrections(ob, verbose=verbose, **opts)


def enable(both=False):
    from functools import partial

    guarded.enable()
    balance.prune = partial(improve, both=both)


if __name__ == "__main__":
    refined.experiment()
    cluster.enable = lambda *args: enable(os.getenv("N3_BOTH") == "1")
    cluster.run()

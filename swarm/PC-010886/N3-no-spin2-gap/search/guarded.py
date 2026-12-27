"""Separate on fixed grid, then cut at interpolated minima.

This is a numerical discovery tool. Constraints that are omitted in the
search are checked in full by the independent certificate verifier.
"""

from cluster import *
import cluster


def corrections(ob, verbose=False, maxit=22, threshold=1.5e-14, zeros=0, **opt):
    ue, uo = ob.E[0], ob.O[0]
    E = AE = ue.samp
    Q = AO = uo.samp
    best = -np.inf
    t0 = time.time()
    X = rows(ob, True, [])
    Z = rows(ob, False, [])
    freeze = False
    for j in range(maxit):
        t = time.time()
        ev, od = ob.sub(E, Q)
        if len(X):
            ev = np.concatenate([ev, X])
        if len(Z):
            od = np.concatenate([od, Z])
        y, v, st, it = dense.solve(ev, od, zeros=zeros, tol=0.002, patience=44, maxit=64)
        del ev, od
        a, b = ob.eval(y)
        lo0 = min(a.min(), b.min())
        edge = 0.86 * v
        ne = tight_ids(a, ue, edge, 120, int(j >= 4))
        no = tight_ids(b, uo, edge, 170, int(j >= 4))
        epts = extra(ob.E, a, edge, 65)
        opts = extra(ob.O, b, edge, 90)
        lo = min(a.min(), b.min(), ob.small(y))
        if verbose:
            print(
                "%2d%s %d+%d/%d+%d %.4g -> %.3g %.3g %.3g (%d) %.2fs"
                % (
                    j,
                    "+" if freeze else " ",
                    len(E),
                    len(X),
                    len(Q),
                    len(Z),
                    v,
                    lo0,
                    a.min(),
                    b.min(),
                    it,
                    time.time() - t,
                ),
                flush=True,
            )
        if lo > best:
            best = lo
            by = y.copy()
            bval = v
        if v < threshold or lo > 0.18 * v:
            break
        AE = np.union1d(ne, AE)
        AO = np.union1d(no, AO)
        if lo0 > min(-3.0e-10, -80 * v) or j >= 12:
            X = np.concatenate([X, rows(ob, True, epts)])
            Z = np.concatenate([Z, rows(ob, False, opts)])
        if freeze or (j >= 10 and (j >= 14 or lo0 > min(-1.0e-8, -120 * v))):
            freeze = True
            E = np.union1d(E, ne)
            Q = np.union1d(Q, no)
        elif j >= 2:
            h = max(0.15 if j <= 5 else 0.024, -lo * 25, v * 5000)
            E = prune_idx(AE, a, ue, h, 0.0001, j > 6)
            Q = prune_idx(AO, b, uo, h, 0.0001, j > 6)
        else:
            E, Q = AE, AO
    return bval, best, ob.P @ by, j + 1, time.time() - t0


def enable():
    os.environ["N3_GEOMETRY"] = "1"
    balance.prune = corrections


if __name__ == "__main__":
    refined.experiment()
    cluster.enable = lambda *args: enable()
    cluster.run()

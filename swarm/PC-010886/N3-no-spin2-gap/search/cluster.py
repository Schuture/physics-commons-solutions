"""A nonuniform numerical cutting-plane search.

Unlike refined.py, keep past interpolation nodes after adding new ones.
All interpolation and pruning in this script is search-only.
"""

from advance import *
from types import MethodType


def extra(sectors, z, edge, limit):
    """For cuts along a line fit a quadratic in the grid index at each
    discrete minimum and record an extra abscissa within half a step.
    Also adjust z there for the numerical progress estimate.
    """
    trial = []
    for m, (sec, y) in enumerate(zip(sectors, z)):
        for k, (sl, line) in enumerate(zip(sec.dslices, sec.lines)):
            d = y[sl]
            i, t, loss = refined.vertices(d)
            if not len(i):
                continue
            d[i] -= loss
            ids = np.flatnonzero((d[i] < edge) & (loss > 1.0e-16))
            for j in ids:
                grid = (i[j] + t[j]) / (len(d) - 1)
                point = grid * grid * line.x[-1]
                trial.append((d[i[j]], m, k, point))
    if not trial:
        return []
    return sorted(trial)[:limit]


def rows(ob, E, points):
    """Assemble supplemental rows. Keep original discrete nodes too."""
    base = ob.obj if isinstance(ob, Augment) else ob
    dim = ob.P.shape[0]
    sectors = base.E if E else base.O
    slices = [base.a, base.b, base.r] if E else [base.q, base.r]
    mat = np.zeros((len(points), 3 if E else 1, dim))
    for i, (_, m, k, z) in enumerate(points):
        sec = sectors[m]
        a = sec.lines[k].at(np.array([z]))[0]
        for j, (col, sl) in enumerate(zip(sec.rows, slices)):
            mat[i, j if E else 0, sl] = a @ col[sec.cslices[k]]
    return mat if E else mat[:, 0, :]


def keep(seq, y, E, tol):
    if not len(seq):
        return seq
    if not E:
        return seq[(seq @ y) < tol]
    a, b, r = (seq @ y).T
    return seq[a + b - np.hypot(a - b, r) < 2 * tol]


def grid2(sec, jump, tail):
    if jump == 1 and tail == 1:
        return sec.samp
    sel = []
    for d, line in zip(sec.dslices, sec.lines):
        sel.extend(d.start + np.r_[line.ids[::jump], line.ids[-1]])
    sel.extend(sec.samp[sec.samp >= sec.nl][::tail])
    return np.unique(np.asarray(sel, int))


def runsearch(ob, verbose=False, maxit=23, threshold=1.8e-14, zeros=0, **opt):
    ue, uo = ob.E[0], ob.O[0]
    E = AE = grid2(ue, *initial)
    Q = AO = grid2(uo, *initial)
    best = -np.inf
    t0 = time.time()
    X = rows(ob, True, [])
    Z = rows(ob, False, [])
    shift = None
    for j in range(maxit):
        t = time.time()
        ev, od = ob.sub(E, Q)
        if len(X):
            ev = np.concatenate([ev, X])
        if len(Z):
            od = np.concatenate([od, Z])
        kw = dict(zeros=zeros, tol=0.004 if j < 8 else 0.002, patience=42, maxit=61)
        proj = shift is not None
        if proj:
            y, v, st, it = dense.solve(ev, od, **kw, base=shift, scale=1.0 / np.sqrt(v), cap=0.61 * v)
            if v < threshold:
                proj = False
        if not proj:
            y, v, st, it = dense.solve(ev, od, **kw)
        del ev, od
        a, b = ob.eval(y)
        lo0 = min(a.min(), b.min())
        edge = 0.86 * v
        epts = extra(ob.E, a, edge, 50)
        opts = extra(ob.O, b, edge, 64)
        lo = min(a.min(), b.min(), ob.small(y))
        if verbose:
            print(
                "%2d%s %d+%d/%d+%d %.4g -> %.3g %.3g %.3g (%d) %.2fs"
                % (
                    j,
                    "p" if proj else " ",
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
        if v < threshold or lo > 0.21 * v:
            break
        expand = int(4 <= j <= 13)
        ne = tight_ids(a, ue, edge, 130, expand)
        no = tight_ids(b, uo, edge, 175, expand)
        AE = np.union1d(ne, AE)
        AO = np.union1d(no, AO)
        if j >= 7 or lo > -1.0e-7:
            # Cut at the fitted minima. Subsequent changes of the worst
            # corner do not remove these rows while they remain active.
            X = np.concatenate([keep(X, y, True, 1.0e-5), rows(ob, True, epts)])
            Z = np.concatenate([keep(Z, y, False, 1.0e-5), rows(ob, False, opts)])
        if j >= 3:
            h = 0.1 if j < 6 else 0.005 if j < 10 else 0.0004 if j < 14 else 0.00004
            h = max(h, -lo * 15)
            E = prune_idx(AE, a, ue, h, 0.00005, j > 6)
            Q = prune_idx(AO, b, uo, h, 0.00005, j > 6)
        else:
            E, Q = AE, AO
        shift = y if project and lo > -v * 200 and j >= 12 and v > 1.0e-13 else None
    return bval, best, ob.P @ by, j + 1, time.time() - t0


def enable(jump=1, tail=1, useproj=0):
    global initial, project
    initial = (jump, tail)
    project = useproj
    os.environ["N3_GEOMETRY"] = "1"
    balance.prune = runsearch


def run():
    folder, n, mode, support, step, workers, cycles, flags, *bb = sys.argv[1:]
    enable(*map(int, flags.split(",")))
    zone = os.getenv("N3_MIX_REGION", "tip")
    cfg = dict(
        zone=zone,
        degree=11 if zone == "wing" else 10,
        mode=mode,
        support=tuple(round(float(x) * 10**6) for x in support.split(",")),
        step=float(step),
        thin=1,
        budget=0.0,
        sparse=True,
        cycles=int(cycles),
        verbose=True,
    )
    call = balance.find

    def save(*a, **kw):
        result = call(*a, **kw)
        if result[1] and result[0] != "OK":
            with open(Path(folder) / "nominal.jsonl", "a") as f:
                print(json.dumps(result[1]), file=f)
        V.original.cache_clear()
        try:
            ctypes.CDLL(None).malloc_trim(0)
        except AttributeError:
            pass
        return result

    balance.find = save
    boxes = [ints(*map(float, v.split(","))) for v in bb]
    balance.run(folder, int(workers), int(n), boxes, 0, radius=0.0, **cfg)


if __name__ == "__main__":
    refined.experiment()
    run()

"""Try a smaller starting set of constraints from a prior numerical witness.

Use only for numerical discovery. The prior witness may be for a different
goal at the same order. It selects interpolation nodes, not coefficients.
"""

from transfer import *
import balance
import ctypes


def grid(sec, v):
    put = []
    orig = sec.samp
    for d, line in zip(sec.dslices, sec.lines):
        put.extend(d.start + np.r_[line.ids[::3], line.ids[-1]])
    lo = orig[orig >= sec.nl]
    put.extend(lo[::4])
    if v is not None:
        put = np.union1d(put, tight_ids(v, sec, 5.0e-4, 450, 1))
        low = orig[v.min(axis=0)[orig] < 5.0e-5]
        put = np.union1d(put, low + sec.num * v[:, low].argmin(axis=0))
    return np.unique(np.asarray(put, int))


def prune_now(universe, now, last, sec, j, margin):
    if j < 3:
        return universe
    # Delay dropping constraints by one solve. Use the worst corner
    # of the last two solves at any one energy.
    values = now.ravel()[universe]
    before = last.ravel()[universe]
    a = universe[(values < max(0.003, margin * 5000)) | (before < 0.003)]
    if j > 7:
        return a
    near = now[:, a % sec.num].min(axis=0)
    return a[now.ravel()[a] < near + 0.3 * np.abs(near) + 0.0002]


def runsearch(ob, verbose=False, maxit=22, threshold=1.0e-14, zeros=0, **opt):
    refined.install(ob)
    ue, uo = ob.E[0], ob.O[0]
    ge = go = None
    t0 = time.time()
    if prior:
        y = recover(prior, ob)
        ge, go = ob.eval(y)
    E = AE = grid(ue, ge)
    Q = AO = grid(uo, go)
    best = -np.inf
    for j in range(maxit):
        t = time.time()
        ev, od = ob.sub(E, Q)
        y, v, st, it = dense.solve(
            ev, od, tol=0.005 if j < 7 else 0.002, scale=1.0, maxit=65, patience=43, zeros=zeros
        )
        del ev, od
        a, b = ob.eval(y)
        lo = min(a.min(), b.min(), ob.small(y))
        if verbose:
            print(
                "%2d %d/%d %.4g -> %.3g %.3g (%d) %.2fs"
                % (j, len(E), len(Q), v, a.min(), b.min(), it, time.time() - t),
                flush=True,
            )
        if lo > best:
            best = lo
            by = y.copy()
            bval = v
        if v < threshold or lo > 0.15 * v:
            break
        expand = int(j >= 3)
        edge = v * 0.90
        ne = tight_ids(a, ue, edge, 110, expand)
        no = tight_ids(b, uo, edge, 145, expand)
        AE = np.union1d(ne, AE)
        AO = np.union1d(no, AO)
        E = prune_now(AE, a, ge, ue, j, v)
        Q = prune_now(AO, b, go, uo, j, v)
        ge, go = a, b
    return bval, best, ob.P @ by, j + 1, time.time() - t0


def enable(r):
    global prior
    os.environ["N3_GEOMETRY"] = "1"
    prior = r
    balance.prune = runsearch


def run():
    folder, n, mode, support, step, workers, cut, file, ix, *bb = sys.argv[1:]
    last = None if file == "none" else json.loads(Path(file).read_text().splitlines()[int(ix)])
    enable(last)
    cfg = dict(
        zone="tip",
        degree=10,
        mode=mode,
        support=tuple(round(float(x) * 10**6) for x in support.split(",")),
        step=float(step),
        thin=1,
        budget=0.0,
        sparse=True,
        cycles=22,
        verbose=True,
    )
    warm = balance.find

    def save_nominal(*a, **kw):
        result = warm(*a, **kw)
        if result[1] and result[0] != "OK":
            with open(Path(folder) / "nominal.jsonl", "a") as f:
                print(json.dumps(result[1]), file=f)
        V.original.cache_clear()
        try:
            ctypes.CDLL(None).malloc_trim(0)
        except AttributeError:
            pass
        return result

    balance.find = save_nominal
    boxes = [ints(*map(float, v.split(","))) for v in bb]
    balance.run(folder, int(workers), int(n), boxes, float(cut), radius=0.0, **cfg)


if __name__ == "__main__":
    run()

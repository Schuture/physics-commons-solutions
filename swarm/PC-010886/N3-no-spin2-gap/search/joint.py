"""Conditional dimension searches using independent bounds on L and V/L.
The identity is grouped with the two light primaries. All controls here
are numerical. Verification uses the polynomial interval test in light.py.
"""

from bezier import *
from resolve import outcome
import verify as V
from pathlib import Path
import json


def small(aug, y):
    x = y[: -aug.k]
    z = y[-aug.k :]
    M = aug.obj.eps @ x + aug.light @ z
    return min(z.min(), 0.5 * np.min(M[:, 0] + M[:, 1] - np.hypot(M[:, 0] - M[:, 1], M[:, 2])))


def combine(aug, minimum, maximum, terms=3, lightscale=0.4):
    base = aug.obj
    s, t, e, f = base.box
    x, P = basis(terms)
    pts = [(s + (t - s) * u, e + (f - e) * v) for u, v in product(x, x)]
    g = base.g
    L = [lowterms(g, p, q) for p, q in pts]
    I = np.array([i for i, y in L])
    E = np.array([y for i, y in L])

    def control(X):
        V = P.astype(ld) @ X.reshape(len(P), -1).astype(ld)
        return (np.array(V, float) * lightscale).reshape(X.shape)

    ratio = np.array([(g.B / (g.B + ld(e))) ** g.N / (4 * O.rho) ** ld(e) for s, e in pts], ld)
    blocks = []
    for val in [minimum, maximum]:
        Y = E.astype(ld)
        Y[:, 0, :] += I.astype(ld) * (ratio / (ld(val) / IQ.DIGIT) ** 2)[:, None]
        blocks.append(control(Y) @ base.P)
    base.eps = np.concatenate(blocks)
    base.I = np.empty((0, base.g.n))
    base.samples = []
    light = np.array([(g.B / (g.B + e)) ** g.N * aug.mat for s, e in pts])
    aug.c0 = np.empty((0, 1))
    aug.light = np.tile(control(light), (2, 1, 1))
    base.eval = MethodType(batched, base)
    aug.small = MethodType(small, aug)


def find(
    B,
    n,
    ratios,
    zone="core",
    degree=10,
    step=0.0005,
    cycles=19,
    terms=3,
    lightscale=0.4,
    verbose=False,
    verify=True,
    **opt,
):
    lo, hi, xl, xh = ratios
    g = model(n, tune(n), zone, step, degree)
    t0 = time.time()
    aug = Augment(O.Exchange(g, [b / UNIT for b in B]), [forms("in", lo / IQ.DIGIT, hi / IQ.DIGIT)])
    combine(aug, xl, xh, terms, lightscale)
    cfg = dict(
        global_only=True,
        maxit=cycles,
        threshold=2.2e-14,
        tol=0.002,
        expand=1,
        keep=0.0002,
        complete=0,
    )
    cfg.update(opt)
    v, l, z, j, dt = prune(aug, verbose, **cfg)
    t = time.time()
    tag = "no"
    rec = None
    if min(v, l) > 0:
        rec = outcome(g.P0, z, lo, hi, n, B)
        if rec:
            rec[0] = "v"
            rec += [xl, xh]
            if verify:
                R, off = V.decode(rec)
                tag = V.check_tile(R, sub=8, inequality=off)
            else:
                tag = "nominal"
    return tag, rec, [v, l, j, round(t - t0, 2), round(time.time() - t, 2)]


def job(task):
    B, n = task
    try:
        return find(B, n, **settings)
    except Exception:
        return "error", None, [traceback.format_exc()]


def recut(B, n, tag, meta):
    if max(B[1] - B[0], (B[3] - B[2]) / 7) <= minimum:
        return []
    return [(b, n) for b in D.splitbox(B)]


if __name__ == "__main__":
    folder, workers, n, zone, step, cycles, terms, weight, cut, lo, hi, xl, xh, *bb = sys.argv[1:]
    n = int(n)
    settings = dict(
        zone=zone,
        step=float(step),
        cycles=int(cycles),
        terms=int(terms),
        lightscale=float(weight),
        ratios=tuple(round(float(v) * IQ.DIGIT) for v in (lo, hi, xl, xh)),
    )
    print("settings", settings, flush=True)
    minimum = round(float(cut) * UNIT)
    if bb[0].endswith(".jsonl"):
        boxes = [json.loads(x) for x in Path(bb[0]).read_text().splitlines()]
    else:
        boxes = [ints(*map(float, v.split(","))) for v in bb]
    if folder == "probe":
        for B in boxes:
            tag, r, meta = find(B, n, verbose=True, verify=False, **settings)
            print("trial", n, B, tag, meta, flush=True)
    else:
        print("tasks", boxes, flush=True)
        D.run(folder, int(workers), [(B, n) for B in boxes], recut, ns=[n], func=job)

"""Try alternate row weights in the numerical mixed separation.

A row at energy D is renormalized by replacing the power (B/(B+D))**N
in the column whitening and semidefinite program. This does not change
the derivative basis of the submitted functional. The tail controls
have an analogous positive rescaling. No changes in verification.
"""

from joint import *
import copy


def rescale(g, rect, B, pscale=1.0, weight=1.0):
    n, b, H = g.N, g.B, g.H
    if B == 0:
        B = b
    obj = copy.copy(g)

    def factor(d):
        return ((1 + d / b) / (1 + d / B)) ** n

    def new(u):
        v = copy.copy(u)
        v.itp = factor(v.x[:, None] + v.a) * v.itp
        return v

    obj.ev = list(map(new, g.ev))
    obj.od = list(map(new, g.od))
    # The total number of controls is (n+1)*2*(floor(n/2)+1).
    w = (B / b) ** n * ((H + b) / (H + B)) ** np.arange(n + 1)
    att = np.repeat(w, 2 * (n // 2 + 1))
    base = O.Exchange(obj, rect, pre=False)
    for sect in base.E + base.O:
        W = np.tile(att, sect.ntail // len(att))
        for u in sect.rows:
            u[-len(W) :] *= W[:, None]
    e = sum(rect[2:]) * 0.5
    fac = factor(e) * weight
    base.eps *= fac
    base.I *= weight
    base.precond(pscale)
    return base, fac


def find(
    B,
    n,
    mode,
    support,
    zone="tip",
    degree=10,
    radius=0,
    terms=3,
    step=0.00055,
    cycles=19,
    idscale=0.28,
    lightscale=0.6,
    weight=1.0,
    verbose=False,
    verify=True,
    pscale=1.0,
    mindepth=7,
    pilot=False,
    thin=0,
    budget=0,
    sparse=False,
    **opt,
):
    g = model(n, tune(n), zone, step, degree)
    t0 = time.time()
    base, fac = rescale(g, [x / UNIT for x in B], radius, pscale, weight)
    if mode in ("v", "c"):
        lo, hi = support[:2]
        aug = Augment(base, [forms("in", lo / IQ.DIGIT, hi / IQ.DIGIT)])
    elif mode == "m":
        lo = hi = None
        aug = base
    else:
        b = support[0]
        aug = Augment(base, [IQ.target(mode, b)])
    if mode == "v":
        combine(aug, *support[2:], terms, lightscale * fac)
    else:
        convert(aug, terms, weight * idscale, lightscale * fac)
    cfg = dict(
        global_only=True,
        maxit=cycles,
        threshold=1.8e-14,
        tol=0.002,
        expand=1,
        keep=0.0002,
        complete=0,
    )
    if thin:
        for u in (base.E[0], base.O[0]):
            # Keep both ends on every physical spin. Thin the initial
            # sampling of angular controls and of low-energy points.
            ids = []
            for sl, line in zip(u.dslices, u.lines):
                ids.append(sl.start + np.unique(np.r_[line.ids[::thin], line.ids[-1]]))
            arr = np.arange(u.nl, u.num).reshape(-1, n + 1, 2, n // 2 + 1)
            js = np.unique(np.r_[np.arange(0, n + 1, max(1, thin - 1)), n])
            ks = np.unique(np.r_[np.arange(0, n // 2 + 1, thin), n // 2])
            ids.append(arr[:, js, :, :][:, :, :, ks].ravel())
            u.samp = np.concatenate(ids)
    cfg.update(budget=budget, zeros=2 * g.ne if sparse else 0)
    cfg.update(opt)
    if pilot:
        s = aug.sub(aug.E[0].samp, aug.O[0].samp)
        print(
            "sizes",
            *(x.shape for x in s),
            "input",
            np.max(np.abs(base.P)),
            time.time() - t0,
            flush=True,
        )
    v, l, z, j, dt = prune(aug, verbose, **cfg)
    t = time.time()
    tag = "no"
    rec = None
    if min(v, l) > 0:
        if mode in ("c", "v", "m"):
            rec = outcome(g.P0, z, lo, hi, n, B)
            if rec and mode == "v":
                rec[0] = "v"
                rec += list(support[2:])
        else:
            h = fixed(z)
            R = norm(np.append(fixed(g.P0) @ h[:-1], h[-1] * scale))
            rec = [mode, n, height(n), B, R[:-1], b, R[-1] // IQ.row(mode, b)[1]]
        if rec:
            if verify:
                R, off = V.decode(rec)
                tag = V.check_tile(R, sub=mindepth, inequality=off)
            else:
                tag = "nominal"
    return tag, rec, [v, l, j, round(t - t0, 2), round(time.time() - t, 2)]


def job(task):
    B, n = task
    try:
        return find(B, n, **settings)
    except Exception:
        return "error", None, [traceback.format_exc()]


def run(folder, cores, n, boxes, cut=0, **cfg):
    global settings, minimum
    settings = cfg
    minimum = round(cut * UNIT)
    print("settings", settings, flush=True)
    print("tasks", boxes, flush=True)

    def split(B, n, tag, meta):
        if not minimum or tag == "error" or max(B[1] - B[0], (B[3] - B[2]) / 7) <= minimum:
            return []
        return [(b, n) for b in D.splitbox(B)]

    D.run(folder, cores, [(B, n) for B in boxes], split, ns=[n], func=job)


if __name__ == "__main__":
    folder, n, zone, mode, support, step, *args = sys.argv[1:]
    cfg = dict(
        zone=zone,
        degree=10 if zone in ("core", "tip") else 11,
        mode=mode,
        support=tuple(round(float(x) * IQ.DIGIT) for x in support.split(",")),
        step=float(step),
    )
    n = int(n)
    if os.getenv("N3_THIN"):
        factor, budget = os.environ["N3_THIN"].split(",")
        cfg.update(thin=int(factor), budget=float(budget), sparse=True)
    if folder == "probe":
        B = ints(*map(float, args[0].split(",")))
        for radius in args[1:]:
            rad, *wg = map(float, radius.split(","))
            tag, r, meta = find(
                B,
                n,
                radius=rad,
                weight=wg[0] if wg else 1.0,
                verbose=True,
                pilot=True,
                verify=False,
                **cfg,
            )
            print("trial", n, B, mode, radius, tag, *meta, flush=True)
    else:
        workers, radius, cut, *bb = args
        boxes = [ints(*map(float, v.split(","))) for v in bb]
        run(folder, int(workers), n, boxes, float(cut), radius=float(radius), **cfg)

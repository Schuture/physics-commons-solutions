"""Numerical separation with pruning and additional constraints near moving minima."""

from resolve import *


def local_ids(values, S, threshold, limit, expand):
    ids = O.newids(values, S, threshold, limit)
    if expand == 0 or not len(ids):
        return ids
    # Estimate the radius of a violation by local curvature.
    vals = values.ravel()
    group = ids % S.num
    nontail = group < S.nl
    ids0 = ids[nontail]
    k0 = group[nontail]
    if len(ids0) == 0:
        return ids
    intervals = np.array([(d.start, d.stop) for d in S.dslices])
    j = S.grp[k0]
    lo = intervals[j, 0]
    hi = intervals[j, 1] - 1
    mask = (lo < k0) & (k0 < hi)
    v = ids0[mask]
    if not len(v):
        return ids
    denom = vals[v + 1] + vals[v - 1] - 2 * vals[v]
    radius = np.sqrt(2 * (threshold - vals[v]) / np.maximum(denom, 1e-23))
    step = np.maximum(1, np.rint(np.minimum(radius * 0.57, 220))).astype(int)
    sign = (-1, 1)
    extras = [ids]
    for edge in sign:
        for k in range(expand):
            a = v + edge * np.maximum(1, step // (4**k))
            b = k0[mask] + a - v
            extras.append(a[(lo[mask] <= b) & (b <= hi[mask])])
    return np.unique(np.concatenate(extras))


def optimize(
    ob,
    verbose=False,
    maxit=23,
    warm=6,
    weight=20,
    tol=0.002,
    cut=0.23,
    threshold=1.5e-13,
    thin=1,
    expand=1,
    keep=2.0e-4,
    aggressive=1,
    limit=(110, 160),
    patience=35,
    retry=1,
):
    u, v = ob.E[0], ob.O[0]
    AE = u.samp[::thin]
    AO = v.samp[::thin]
    E = AE
    Q = AO
    base = None
    best = -1.0e100
    t0 = time.time()
    for j in range(maxit):
        t = time.time()
        ev, od = ob.sub(E, Q)
        y, val, status, it = dense.solve(
            ev,
            od,
            scale=weight if base is not None else 1.0,
            base=base,
            tol=tol,
            maxit=65,
            patience=patience,
        )
        if base is not None and val < threshold:
            if verbose:
                print("warm retry", val, it, flush=True)
            if retry:
                y, val, status, it = dense.solve(
                    ev, od, scale=weight * 50, base=base, tol=tol, maxit=65, patience=patience
                )
            if val < threshold:
                if verbose:
                    print("global retry", val, it, flush=True)
                ev, od = ob.sub(AE, AO)
                y, val, status, it = dense.solve(ev, od, tol=tol, maxit=65, patience=patience)
        ge, go = ob.eval(y)
        lo = min(ge.min(), go.min(), ob.small(y))
        if verbose:
            print(
                "%2d %d/%d %.4g -> %.3g %.3g (it %d) %.2fs"
                % (j, len(E), len(Q), val, ge.min(), go.min(), it, time.time() - t),
                flush=True,
            )
        if lo > best:
            best = lo
            by = y.copy()
            bval = val
        if val < threshold or lo > val * cut:
            break
        edge = val * 0.76
        ne = local_ids(ge, u, edge, limit[0], expand if j >= warm - 3 else 0)
        no = local_ids(go, v, edge, limit[1], expand if j >= warm - 3 else 0)
        AE = np.union1d(ne, AE)
        AO = np.union1d(no, AO)
        if j + 1 >= warm:
            base = y
        if base is not None and keep > 0:
            h = max(keep, -lo * 100, val * 2000)
            E = AE[ge.ravel()[AE] < h]
            Q = AO[go.ravel()[AO] < h]
        elif aggressive and j > 1 and keep > 0:
            h = max(0.3, -lo * 60, val * 1.0e4)
            E = AE[ge.ravel()[AE] < h]
            Q = AO[go.ravel()[AO] < h]
        else:
            E, Q = AE, AO
    return bval, best, ob.P @ by, j + 1, time.time() - t0


def trial(n, s, e, w, mode, **opt):
    box = ints(s, s + w, e, e + 7 * w)
    low, high = select_bounds(box)
    rect = [v / UNIT for v in box]
    g = model(n, round(0.37 * n), "core", 0.0008, 10)
    ob = O.Exchange(g, rect)
    ob = Augment(ob, [forms("in", low / IQ.DIGIT, high / IQ.DIGIT)])
    options = [
        dict(keep=0, weight=50, expand=0),
        dict(keep=2.0e-4, weight=10, expand=1),
        dict(keep=5.0e-5, weight=100, expand=2, thin=2, warm=5),
        dict(keep=0.0002, weight=0.3, expand=0, warm=7),
        dict(keep=0.00005, weight=3, expand=1, warm=4, thin=2),
        dict(keep=1.0e-5, weight=0.08, expand=1, warm=7, thin=1),
    ]
    vals = options[mode]
    vals.update(opt)
    val, lo, z, j, dt = optimize(ob, True, **vals)
    print("end", mode, n, rect, val, lo, j, dt, flush=True)
    if min(val, lo) > 0:
        return outcome(g.P0, z, low, high, n, box)


if __name__ == "__main__":
    n, s, e, w, *modes = sys.argv[1:]
    for m in modes:
        trial(int(n), float(s), float(e), float(w), int(m))

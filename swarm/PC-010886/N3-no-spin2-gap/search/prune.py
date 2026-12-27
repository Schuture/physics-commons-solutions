"""Alternative numerical solver for full boxes. Keep the most stringent corner on each line."""

from focus import *


def tight_ids(z, S, threshold, limit, expand, group=True):
    if group:
        m = np.min(z, axis=0, keepdims=True)
        i = local_ids(m, S, threshold, limit, expand)
        return i + S.num * np.argmin(z[:, i], axis=0)
    return local_ids(z, S, threshold, limit, expand)


def prune_idx(A, z, S, h, keepold, allcorners=False):
    # Keep rows at the same minima to avoid chattering.
    val = z.ravel()[A]
    a = A[val < h]
    if allcorners:
        return a
    i = a % S.num
    k = z[:, i].min(axis=0)
    use = z.ravel()[a] <= k + 0.2 * np.abs(k) + keepold
    return a[use]


def prune(
    ob,
    verbose=False,
    maxit=20,
    warm=8,
    weight=5,
    tol=0.004,
    keep=1.0e-4,
    expand=1,
    threshold=1.0e-13,
    cut=0.17,
    limit=(120, 170),
    initial=None,
    save=None,
    shrink=1,
    persist=1,
    global_only=False,
    dedup=True,
    complete=0,
    patience=42,
    budget=0,
    zeros=0,
):
    u, v = ob.E[0], ob.O[0]
    AE = u.samp
    AO = v.samp
    E = AE
    Q = AO
    base = None
    best = -1.0e99
    t0 = time.time()
    lastmargin = 1.0
    if initial is not None:
        ae, ao, prev, y = initial
        base = np.linalg.solve(ob.P, y)
        base /= np.linalg.norm(base)
        ge, go = ob.eval(base)
        AE = np.union1d(AE, ae)
        AO = np.union1d(AO, ao)
        AE = np.union1d(AE, tight_ids(ge, u, 0, limit[0], 0, dedup))
        AO = np.union1d(AO, tight_ids(go, v, 0, limit[1], 0, dedup))
        E = prune_idx(AE, ge, u, 0.05, 0.00005)
        Q = prune_idx(AO, go, v, 0.05, 0.00005)
        base = None
    for j in range(maxit):
        t = time.time()
        ev, od = ob.sub(E, Q)
        s = 1.0
        if base is not None:
            s = weight if weight > 0 else -weight / lastmargin
        y, val, status, it = dense.solve(
            ev, od, tol=tol, scale=s, base=base, maxit=60, patience=patience, zeros=zeros
        )
        if base is not None and val < threshold:
            if verbose:
                print("restore", val, flush=True)
            y, val, status, it = dense.solve(
                ev, od, tol=tol, maxit=67, patience=patience, zeros=zeros
            )
        ge, go = ob.eval(y)
        lo = min(ge.min(), go.min(), ob.small(y))
        if verbose:
            print(
                "%2d %s %d/%d %.4g -> %.3g %.3g (it %d) %.2fs"
                % (
                    j,
                    "G" if base is None else "P",
                    len(E),
                    len(Q),
                    val,
                    ge.min(),
                    go.min(),
                    it,
                    time.time() - t,
                ),
                flush=True,
            )
        if lo > best:
            best = lo
            by = y.copy()
            bval = val
        if val < threshold or lo > val * cut:
            break
        lastmargin = val
        edge = val * 0.84
        a = expand if j >= 4 else 0
        combined = dedup and not (complete > 0 and j >= complete)
        ne = tight_ids(ge, u, edge, limit[0], a, combined)
        no = tight_ids(go, v, edge, limit[1], a, combined)
        AE = np.union1d(ne, AE)
        AO = np.union1d(no, AO)
        if not global_only and j + 1 >= warm and lo > -val * 1200:
            base = y
        else:
            base = None
        if j >= 2 and shrink:
            h = max(keep, -lo * 25, val * 5000)
            if j <= 5:
                h = max(h, 0.18)
            if j >= 7 and base is None:
                h = max(h, 0.02)
            if budget:
                h = min(h, max(keep, val * 200, budget * (1.0 if j < 4 else 0.3 if j < 7 else 0.08)))
            kh = max(val * 30, keep / 2)
            E = prune_idx(AE, ge, u, h, kh, persist and j > 6)
            Q = prune_idx(AO, go, v, h, kh, persist and j > 6)
        else:
            E, Q = AE, AO
    if save is not None:
        ge, go = ob.eval(by)
        e = prune_idx(AE, ge, u, 0.0002, 1.0e-6)
        o = prune_idx(AO, go, v, 0.0002, 1.0e-6)
        save.append((e, o, bval, ob.P @ by))
    return bval, best, ob.P @ by, j + 1, time.time() - t0


def test(n, s, w, e, h, *modes):
    save = []
    box = ints(s, s + w, e, e + h)
    for mode in modes:
        cfg = [
            dict(global_only=True, expand=1),
            dict(weight=-0.003, expand=1, persist=False),
            dict(weight=-0.00002, expand=0, complete=8),
            dict(weight=0.5, expand=0, shrink=False),
            dict(weight=-0.001, expand=1, complete=6, shrink=True),
        ][mode % 5]
        warmseed = None
        if mode >= 5:
            box = [a + b for a, b in zip(box, [0, 0, round(h * UNIT * 0.6), round(h * UNIT * 0.6)])]
            warmseed = save[-1]
        print("starting", n, mode, box, flush=True)
        tag, rec, z = focus(
            box,
            n,
            select_bounds(box),
            step=0.00077,
            verify=False,
            verbose=True,
            solver=prune,
            save=save,
            initial=warmseed,
            maxit=18,
            **cfg,
        )
        print("end", mode, box, *z, flush=True)


if __name__ == "__main__":
    n, s, w, e, h, *modes = sys.argv[1:]
    test(int(n), *map(float, (s, w, e, h)), *map(int, modes))

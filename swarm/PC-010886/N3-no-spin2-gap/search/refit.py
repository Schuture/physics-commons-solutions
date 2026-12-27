"""Local cone projections with an auxiliary cap on the reward for margin."""

from focus import *


def ids_for(v, u, idx, h):
    return idx[v.ravel()[idx] <= h]


def refit(
    ob,
    verbose=False,
    maxit=19,
    warm=6,
    weight=0.008,
    tol=0.003,
    keep=1.0e-5,
    expand=1,
    threshold=1.0e-13,
    cut=0.19,
    prop=0.72,
    limit=(110, 160),
    reduce=True,
    initial=None,
    save=None,
):
    u, v = ob.E[0], ob.O[0]
    AE = u.samp
    AO = v.samp
    E = AE
    Q = AO
    base = None
    best = -1.0e99
    t0 = time.time()
    goal = 0
    cap = None
    last = None
    glob = 1
    if initial is not None:
        ae, ao, prev, y = initial
        base = np.linalg.solve(ob.P, y)
        base /= np.linalg.norm(base)
        ge, go = ob.eval(base)
        AE = np.union1d(AE, ae)
        AO = np.union1d(AO, ao)
        AE = np.union1d(AE, local_ids(ge, u, 0, limit[0], 1))
        AO = np.union1d(AO, local_ids(go, v, 0, limit[1], 1))
        goal = prev * prop
        h = max(0.00015, -min(ge.min(), go.min()) * 50)
        E = ids_for(ge, u, AE, h)
        Q = ids_for(go, v, AO, h)
        glob = 0
    for j in range(maxit):
        t = time.time()
        ev, od = ob.sub(E, Q)
        if base is not None:
            # Minimum norm change with a capped margin. Return once close.
            y, val, status, it = dense.solve(
                ev, od, scale=weight / goal, base=base, cap=goal, tol=tol, maxit=50, patience=21
            )
            if val < max(threshold, 0.25 * goal):
                if verbose:
                    print("restore", j, goal, val, it, flush=True)
                base = None
                glob = 1
                ev, od = ob.sub(AE, AO)
        if base is None:
            y, val, status, it = dense.solve(ev, od, tol=tol, maxit=65, patience=40)
            goal = val * prop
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
        edge = val * 0.81
        ne = local_ids(ge, u, edge, limit[0], expand if j >= warm - 2 or base is not None else 0)
        no = local_ids(go, v, edge, limit[1], expand if j >= warm - 2 or base is not None else 0)
        AE = np.union1d(ne, AE)
        AO = np.union1d(no, AO)
        if j + 1 >= warm or base is not None or not glob:
            base = y
            goal = min(goal, val)
        if base is not None and keep > 0:
            h = max(keep, -lo * 120, val * 600)
            E = ids_for(ge, u, AE, h)
            Q = ids_for(go, v, AO, h)
        elif reduce and j >= 2:
            h = max(0.75, -lo * 100, val * 1.0e5)
            E = ids_for(ge, u, AE, h)
            Q = ids_for(go, v, AO, h)
        else:
            E, Q = AE, AO
    if save is not None:
        ge, go = ob.eval(by)
        e = ids_for(ge, u, AE, 0.0005)
        o = ids_for(go, v, AO, 0.0005)
        save.append((e, o, bval, ob.P @ by))
    return bval, best, ob.P @ by, j + 1, time.time() - t0


def demo(n, s, w, e, h, *modes):
    save = []
    last = None
    box = ints(s, s + w, e, e + h)
    for mode in modes:
        cfg = [
            dict(weight=0.005, keep=0.00004, prop=0.70, warm=7),
            dict(weight=0.25, keep=0.00004, prop=0.75, warm=7),
            dict(weight=0.05, keep=0.00004, prop=0.80, warm=6),
            dict(weight=0.05, keep=0.00001, prop=0.55, warm=6),
            dict(weight=0.005, keep=0.00001, prop=0.70, warm=7),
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
            step=0.00078,
            verify=False,
            verbose=True,
            solver=refit,
            save=save,
            initial=warmseed,
            maxit=19,
            **cfg,
        )
        print("end", mode, box, *z, flush=True)


if __name__ == "__main__":
    n, s, w, e, h, *modes = sys.argv[1:]
    demo(int(n), *map(float, (s, w, e, h)), *map(int, modes))

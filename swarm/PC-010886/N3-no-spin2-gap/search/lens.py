"""OPE-only search at higher orders. Each record is an unconditional bound."""

from blossom import *

kinds = ["xl", "xh", "rl", "rh", "yl", "yh"]


def seek(B, n, kind, b, region, level, step, amount, cycles, verify=True, degree=None, verbose=False):
    if degree is None:
        degree = 11 if region in ("wing", "east") else 10
    opts = dict(
        degree=degree,
        region=region,
        step=step,
        verify=verify,
        verbose=verbose,
        global_only=True,
        expand=1,
        threshold=6.0e-14,
        maxit=cycles,
        tol=0.0025,
        complete=0,
        mid=level,
        solver=prune,
    )
    if level == 2:
        opts.update(solver=apply, amount=abs(amount), legs=amount >= 0)
    return focus(B, n, goal=(kind, b), **opts)


def task(opt):
    box, key = opt
    n, i = divmod(key, 10)
    try:
        return seek(box, n, kinds[i], bounds[i], region, level, st, amt, cycles)
    except Exception:
        return "error", None, [traceback.format_exc()]


def recut(B, key, tag, meta):
    w = max(B[1] - B[0], (B[3] - B[2]) / 7)
    if w <= stop:
        return []
    return [(b, key) for b in D.splitbox(B)]


if __name__ == "__main__":
    folder, cores, n, region, level, st, amt, cycles, s, t, e, f, minimum, *targets = sys.argv[1:]
    n = int(n)
    stop = round(float(minimum) * UNIT)
    level = int(level)
    st = float(st)
    amt = float(amt)
    cycles = int(cycles)
    B = ints(*map(float, (s, t, e, f)))
    bounds = {}
    for u in targets:
        k, h = u.split(",")
        bounds[kinds.index(k)] = round(float(h) * 1.0e6)
    jobs = [(B, 10 * n + i) for i in bounds]
    print("goals", list(zip([kinds[i] for i in bounds], bounds.values())), flush=True)
    D.run(folder, int(cores), jobs, recut, ns=[n], func=task)

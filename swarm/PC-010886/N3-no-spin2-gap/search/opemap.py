"""OPE-only subproblems with adaptive subdivision. All records are unconditional."""

from precision import *
import ope

kinds = ["xl", "xh", "rl", "rh", "yl", "yh"]


def task(opt):
    box, key = opt
    n, i = divmod(key, 10)
    try:
        return ope.attempt(
            box,
            n,
            kinds[i],
            bounds[i],
            bscale=n * 0.35 + 0.35,
            step=0.00105,
            warm=6,
            weight=0.46,
            tol=0.002,
            maxit=17,
            mid=1,
        )
    except Exception:
        return "error", None, [traceback.format_exc()]


def recut(B, key, tag, meta):
    w = max(B[1] - B[0], (B[3] - B[2]) / 7)
    if w <= stop:
        return []
    return [(b, key) for b in D.splitbox(B)]


if __name__ == "__main__":
    folder, cores, n, s, t, e, f, minimum, *targets = sys.argv[1:]
    n = int(n)
    stop = round(float(minimum) * UNIT)
    B = ints(*map(float, (s, t, e, f)))
    bounds = {}
    for u in targets:
        k, h = u.split(",")
        bounds[kinds.index(k)] = round(float(h) * 1.0e6)
    jobs = [(B, 10 * n + i) for i in bounds]
    print("goals", list(zip([kinds[i] for i in bounds], bounds.values())), flush=True)
    D.run(folder, int(cores), jobs, recut, ns=[n], func=task)

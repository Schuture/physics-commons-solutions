"""Higher derivative searches. As always only verify.check_tile can accept a record."""

from refine import *
from rapid import exchange

sizes.update({21: 33, 23: 36, 25: 39, 27: 42, 29: 45})


def searchbox(
    box,
    n,
    bscale=None,
    step=0.0014,
    parts=(1, 2),
    warm=5,
    weight=0.5,
    keep=0,
    tol=0.002,
    maxit=19,
    mid=0,
    verbose=False,
):
    H = sizes[n]
    if bscale is None:
        bscale = max(4, n * 0.35 + 0.35)
    g = template(n, H, bscale, step, parts)
    start = time.time()
    obj = O.Exchange(g, [x / UNIT for x in box], mid=mid)
    val, lo, y, j, dt = exchange(
        obj,
        verbose,
        warm=warm,
        weight=weight,
        keep=keep,
        tol=tol,
        maxit=maxit,
        cut=0.2,
        threshold=2e-11,
    )
    tag = "no"
    rec = None
    t = time.time()
    if lo > 1e-12 and val > 1e-12:
        rec = ["m", n, H, box, integerize(y)]
        tag = check_tile(rec, sub=6)
    return tag, rec, [val, lo, j, round(t - start, 2), round(time.time() - t, 2)]


@lru_cache(5)
def template(n, h, bscale, step, parts):
    return O.Template(n, h, B=bscale, step=step, parts=parts)


def high(task):
    box, n = task
    try:
        return searchbox(box, n)
    except Exception:
        return "error", None, [traceback.format_exc()]


def subboxes(box, ds, de):
    s, t, e, f = box
    ns = (t - s + ds - 1) // ds
    ne = (f - e + de - 1) // de
    for i in range(ns):
        for j in range(ne):
            yield [
                s + (t - s) * i // ns,
                s + (t - s) * (i + 1) // ns,
                e + (f - e) * j // ne,
                e + (f - e) * (j + 1) // ne,
            ]


def inner(R, N=19):
    tg = ints(0.5, 0.55, 0.5177, 0.51865, 1.406, 1.419)
    for B in reversed(gaps(tg, R)):
        for b in subboxes(B, 11000, 75000):
            yield b, N


def no_more(*args):
    return []


if __name__ == "__main__":
    folder, cores, n, *files = sys.argv[1:]
    jobs = list(inner(read(files), int(n)))
    print("initial", jobs, flush=True)
    D.run(folder, int(cores), jobs, no_more, ns=[int(n)], func=high)

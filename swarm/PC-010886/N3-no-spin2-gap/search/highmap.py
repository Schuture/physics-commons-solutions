"""Rectangle searches with sampled external curvature for the outer region."""

from blossom import *
from regions import holes
from deep import subboxes


def task(opt):
    box, n = opt
    try:
        sec = (lo, hi) if hi else None
        return screen(
            box,
            n,
            sec,
            where,
            degree,
            abs(amt),
            check=True,
            step=st,
            sub=depth,
            legs=amt >= 0,
            maxit=cycles,
        )
    except Exception:
        return "error", None, [traceback.format_exc()]


def recut(B, n, tag, meta):
    if max(B[1] - B[0], (B[3] - B[2]) / shape) <= sm:
        return []
    return [(b, n) for b in D.splitbox(B)]


if __name__ == "__main__":
    (
        folder,
        cores,
        n,
        where,
        degree,
        st,
        cycles,
        depth,
        amt,
        lo,
        hi,
        minimum,
        s,
        t,
        e,
        f,
        w,
        h,
        *files,
    ) = sys.argv[1:]
    n = int(n)
    degree = int(degree)
    st = float(st)
    cycles = int(cycles)
    depth = int(depth)
    amt = float(amt)
    lo = round(float(lo) * 1.0e6)
    hi = round(float(hi) * 1.0e6)
    R = read(files)
    G = holes(ints(*map(float, (s, t, e, f))), [r[3] for r in R])
    shape = 4 if where in ("wing", "east") else 7
    sm = round(float(minimum) * UNIT)
    tasks = [(b, n) for B in G for b in subboxes(B, *ints(float(w), float(h)))]
    print("initial", tasks, flush=True)
    D.run(folder, int(cores), tasks, recut, ns=[n], func=task)

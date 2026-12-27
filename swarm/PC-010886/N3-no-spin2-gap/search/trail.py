"""Adaptive box searches using the minimum-eigenvalue separation over corners."""

from prune import *
from regions import gaps, holes
from deep import subboxes


def support(box):
    s, t, e, f = box
    if os.getenv("N3_SECTOR"):
        return tuple(map(int, os.environ["N3_SECTOR"].split(",")))
    if 51813000 <= s < t <= 51818000 and 141239000 <= e < f <= 141297000:
        return 1455000, 1459000
    if s >= 58000000 and t <= 59000000 and e >= 160565000 and f <= 163000000:
        return (1300000, 1740000)
    return select_bounds(box)


def go(row):
    box, n = row
    try:
        sec = support(box)
        return focus(
            box,
            n,
            sec if sec[0] is not None else None,
            solver=prune,
            region=where,
            degree=degree,
            step=st,
            maxit=cycles,
            global_only=True,
            expand=1,
            warm=7,
            threshold=8.0e-14,
            tol=0.003,
            complete=late,
        )
    except Exception:
        return "error", None, [traceback.format_exc()]


def subdivide(B, n, tag, meta):
    w = max(B[1] - B[0], (B[3] - B[2]) / shape)
    if w <= sm or (tag == "no" and meta[0] < 0 and w <= sm * 2.1):
        return []
    return [(b, n) for b in D.splitbox(B)]


if __name__ == "__main__":
    folder, cores, n, where, degree, st, cycles, late, minimum, s, t, e, f, w, h, *files = sys.argv[
        1:
    ]
    n = int(n)
    degree = int(degree)
    st = float(st)
    cycles = int(cycles)
    late = int(late)
    R = read(files)
    tg = ints(*map(float, (s, t, e, f)))
    if where in ("tip", "core"):
        G = gaps([50000000, 58000000] + tg, R)
        if os.getenv("N3_CROP"):
            x, y, a, b = ints(*map(float, os.environ["N3_CROP"].split(",")))
            G = [
                [max(l, x), min(h, y), max(p, a), min(q, b)]
                for l, h, p, q in G
                if x < h and l < y and a < q and p < b
            ]
        shape = 7
    else:
        G = holes(tg, [r[3] for r in R])
        shape = 4
    sm = round(float(minimum) * UNIT)
    tasks = [(b, n) for B in G for b in subboxes(B, *ints(float(w), float(h)))]
    print("initial", tasks, flush=True)
    D.run(folder, int(cores), tasks, subdivide, ns=[n], func=go)

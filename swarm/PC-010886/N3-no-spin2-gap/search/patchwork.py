"""Adaptive searches with low-term interpolation. See search/README.md."""

from bezier import *
import trail
from regions import holes, read, gaps
from deep import subboxes

kinds = ["xl", "xh", "rl", "rh", "yl", "yh"]


def angle(B):
    s, t, e, f = B
    if os.getenv("N3_SECTOR"):
        return trail.support(B)
    if 51813600 <= s < t <= 51816900 and 141247000 <= e < f <= 141283000:
        return 1456150, 1458000
    return trail.support(B)


def attempt(
    B,
    n,
    kind=None,
    target=None,
    sector=None,
    zone="core",
    degree=10,
    terms=3,
    step=0.00057,
    cycles=19,
    idscale=0.25,
    lightscale=0.6,
    **options,
):
    if kind:
        goal = (kind, target)
    else:
        goal = None
        if sector is None:
            sector = angle(B)
            if not sector[0]:
                sector = None
    return patch(
        B, n, sector, goal, zone, degree, terms, step, cycles, idscale, lightscale, **options
    )


def find(task):
    B, number = task
    if bounds:
        n, i = divmod(number, 10)
        kind = kinds[i]
        target = bounds[i]
    else:
        n = number
        kind = target = None
    try:
        return attempt(B, n, kind, target, **settings)
    except Exception:
        return "error", None, [traceback.format_exc()]


def subdivide(B, n, tag, meta):
    w = max(B[1] - B[0], (B[3] - B[2]) / shape)
    if w <= minimum or (tag == "no" and meta[0] < 0 and w <= minimum * 1.45):
        return []
    return [(b, n) for b in D.splitbox(B)]


if __name__ == "__main__":
    folder, cores, n, zone, terms, step, cycles, sc, stop, s, t, e, f, mode, *params = sys.argv[1:]
    n = int(n)
    degree = 10 if zone in ("tip", "core") else 11
    shape = 7 if degree == 10 else 4
    settings = dict(
        zone=zone,
        degree=degree,
        terms=int(terms),
        step=float(step),
        cycles=int(cycles),
        idscale=float(sc),
    )
    if os.getenv("N3_BASIS"):
        settings["bscale"] = int(os.environ["N3_BASIS"])
    box = ints(*map(float, (s, t, e, f)))
    minimum = round(float(stop) * UNIT)
    bounds = {}
    if mode == "ope":
        for u in params:
            k, v = u.split(",")
            bounds[kinds.index(k)] = round(float(v) * 1.0e6)
        tasks = [(box, n * 10 + i) for i in bounds]
    elif mode == "list":
        tasks = [(B, n) for B in read(params)]
    else:
        width, height, *files = params
        R = read(files)
        if mode == "cover":
            G = holes(box, [r[3] for r in R])
        elif mode == "frame":
            start = ints(*map(float, os.environ["N3_CROP"].split(",")))
            x, y, a, b = start
            G = gaps([50000000, 58000000] + box, R)
            G = [
                [max(l, x), min(h, y), max(p, a), min(q, b)]
                for l, h, p, q in G
                if x < h and l < y and a < q and p < b
            ]
        else:
            raise ValueError(mode)
        tasks = [(B, n) for G0 in G for B in subboxes(G0, *ints(float(width), float(height)))]
    print("configuration", settings, bounds, flush=True)
    print("initial", tasks, flush=True)
    D.run(folder, int(cores), tasks, subdivide, ns=[n], func=find)

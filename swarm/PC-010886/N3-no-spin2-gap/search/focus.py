"""Narrow exclusion boxes with a pruned local search. Only check_tile certifies."""

from optimize import *
from deep import subboxes
from regions import holes
from verify import decode


def tune(n):
    return {25: 9, 27: 10, 29: 11, 31: 11, 33: 12, 35: 13, 37: 14}.get(n, round(0.37 * n))


def focus(
    box,
    n,
    sector=None,
    goal=None,
    degree=10,
    region="core",
    bscale=None,
    step=0.00064,
    pscale=1,
    mid=0,
    verbose=False,
    verify=True,
    sub=7,
    solver=optimize,
    **opt,
):
    g = model(n, bscale or tune(n), region, step, degree)
    t0 = time.time()
    ob = O.Exchange(g, [x / UNIT for x in box], mid=mid, pscale=pscale)
    if goal:
        kind, b = goal
        ob = Augment(ob, [IQ.target(kind, b)])
    elif sector:
        low, high = sector
        ob = Augment(ob, [forms("in", low / IQ.DIGIT, high / IQ.DIGIT)])
    else:
        low = high = None
    options = dict(weight=25, keep=0.0002, expand=1, warm=6, maxit=18, threshold=4.0e-13)
    options.update(opt)
    v, l, z, j, dt = solver(ob, verbose, **options)
    t = time.time()
    tag = "no"
    rec = None
    if min(v, l) > 0:
        if goal:
            h = fixed(z)
            V = norm(np.append(fixed(g.P0) @ h[:-1], h[-1] * scale))
            rec = [kind, n, height(n), box, V[:-1], b, V[-1] // IQ.row(kind, b)[1]]
        else:
            rec = outcome(g.P0, z, low, high, n, box)
        if rec and verify:
            record, offset = decode(rec)
            tag = check_tile(record, sub=sub, inequality=offset)
    return tag, rec, [v, l, j, round(t - t0, 2), round(time.time() - t, 2)]


def try_one(t):
    box, n = t
    try:
        sec = select_bounds(box) if zone == "core" or zone == "tip" else (None, None)
        if (
            zone == "wing"
            and n >= 27
            and box[0] >= 58000000
            and box[1] <= 59000000
            and box[2] >= 160565000
            and box[3] <= 163000000
        ):
            sec = (1300000, 1880000)
        return focus(
            box,
            n,
            sector=sec if sec[0] else None,
            region=zone,
            degree=deg,
            step=resolution,
            maxit=loops,
            weight=30,
            retry=0 if zone == "wing" and n >= 27 else 1,
        )
    except Exception:
        return "error", None, [traceback.format_exc()]


def again(B, n, tag, meta):
    if max(B[1] - B[0], (B[3] - B[2]) / aspect) <= minimum:
        return []
    return [(b, n) for b in D.splitbox(B)]


def jobs(R, n, start, end, s, t, e, f, width, height):
    G = (
        gaps(ints(start, end, s, t, e, f), R)
        if zone in ("tip", "core")
        else holes(ints(s, t, e, f), [r[3] for r in R])
    )
    for B in G:
        for b in subboxes(B, round(width * UNIT), round(height * UNIT)):
            yield b, n


if __name__ == "__main__":
    folder, cores, n, zone, deg, resolution, loops, minimum, s, t, e, f, w, h, *files = sys.argv[1:]
    n = int(n)
    deg = int(deg)
    resolution = float(resolution)
    loops = int(loops)
    aspect = 4 if zone in ("east", "wing") else 7
    minimum = round(float(minimum) * UNIT)
    tasks = list(jobs(read(files), n, 0.5, 0.58, *map(float, (s, t, e, f, w, h))))
    print("initial", tasks, flush=True)
    D.run(folder, int(cores), tasks, again, ns=[n], func=try_one)

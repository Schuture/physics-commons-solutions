"""Mixed searches with local high-accuracy block data. Judged by verify.py."""

from local import *
import inequalities as IQ
from constrain import Augment, forms
from sector import sector_witness


def outcome(P, z, low, high, n, box):
    v = fixed(z)
    k = P.shape[0]
    w = fixed(P) @ v[:k]
    if low is None:
        return ["m", n, height(n), box, norm(w)]
    denom = IQ.sector(low, high)[1]
    V = norm(np.append(w, v[-1] * scale))
    if V[-1] < denom:
        return
    return ["c", n, height(n), box, V[:-1], low, high, V[-1] // denom]


@lru_cache(5)
def model(n, B, region, step, degree):
    return LocalTemplate(n, B, degree, region, step)


def solve_box(
    box,
    n,
    low,
    high,
    region="core",
    degree=10,
    step=0.00068,
    mid=0,
    verbose=False,
    warm=7,
    weight=0.5,
    maxit=19,
    tol=0.002,
    threshold=1.3e-13,
    cut=0.22,
    keep=0,
    bscale=None,
    pscale=1.0,
    verify=True,
):
    B = bscale or int(0.37 * n + 0.5)
    if bscale is None and n == 29:
        B = 11
    g = model(n, B, region, step, degree)
    start = time.time()
    ob = O.Exchange(g, [x / UNIT for x in box], mid=mid, pscale=pscale)
    if low is not None:
        ob = Augment(ob, [forms("in", low / IQ.DIGIT, high / IQ.DIGIT)])
    val, lo, z, j, dt = exchange(
        ob,
        verbose,
        warm=warm,
        weight=weight,
        maxit=maxit,
        tol=tol,
        threshold=threshold,
        cut=cut,
        keep=keep,
    )
    t = time.time()
    tag = "no"
    rec = None
    if min(lo, val) > 0:
        rec = outcome(g.P0, z, low, high, n, box)
        if rec and verify:
            if low is None:
                tag = check_tile(rec)
            else:
                tag = check_tile(["m"] + rec[1:5], inequality=IQ.sector_offsets(*rec[5:]))
    return tag, rec, [val, lo, j, round(t - start, 2), round(time.time() - t, 2)]


def select_bounds(box):
    s, t, e, f = box
    if s >= 51810000 and t <= 51822000 and e >= 141200000 and f <= 141330000:
        return 1451000, 1462500
    if s >= 51805000 and t <= 51830000 and e >= 141150000 and f <= 141400000:
        return 1447000, 1468000
    if s >= 51770000 and t <= 51865000 and e >= 140600000 and f <= 141900000:
        return 1425000, 1490000
    return None, None


def adaptive(task):
    box, n = task
    try:
        return solve_box(box, n, *select_bounds(box))
    except Exception:
        return "error", None, [traceback.format_exc()]


def finer(B, n, tag, meta):
    if max(B[1] - B[0], (B[3] - B[2]) / 7) <= 1100:
        return []
    return [(b, n) for b in D.splitbox(B)]


def tasks(R, n, tg):
    from deep import subboxes

    for B in gaps(tg, R):
        if 51787000 <= B[0] and B[1] <= 51843000 and B[2] >= 141040000 and B[3] <= 141490000:
            for b in subboxes(B, 3700, 37000):
                yield b, n
        else:
            raise ValueError(B)


if __name__ == "__main__":
    folder, cores, n, s, t, e, f, *files = sys.argv[1:]
    tg = ints(0.5, 0.58, *map(float, (s, t, e, f)))
    jobs = list(tasks(read(files), int(n), tg))
    print("initial", jobs, flush=True)
    D.run(folder, int(cores), jobs, finer, ns=[int(n)], func=adaptive)

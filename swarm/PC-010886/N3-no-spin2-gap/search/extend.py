"""Refinement on the upper component of the initial s window."""

from far import *


def distance(B):
    s, t, e, f = B
    return abs((e + f) * 0.5 / UNIT - (1.61 + 1.85 * ((s + t) * 0.5 / UNIT - 0.58)))


def outer(R, start, end):
    for b, n in far(R, start, end):
        w = distance(b)
        if w < 0.009 and n >= 19:
            yield b, 21
        else:
            yield b, n


def refine(B, n, tag, meta):
    w = max(B[1] - B[0], (B[3] - B[2]) / 4) / UNIT
    if w < 0.0002:
        return []
    if n < 19:
        if n <= 13:
            n += 2
        else:
            n = 19
    elif n == 19 and (w <= 0.0015 or tag == "no"):
        n = 21
    elif n == 21 and (w <= 0.0008 or (tag == "no" and w <= 0.0014)):
        n = 23
    if n >= 21 and distance(B) < 0.011 and w >= 0.0014:
        return [(b, n) for b in subboxes(B, 65000, 260000)]
    return [(b, n) for b in D.splitbox(B)]


def reach(task):
    box, n = task
    try:
        return searchbox(box, n, step=0.0011, weight=0.5, maxit=18, warm=5)
    except Exception:
        return "error", None, [traceback.format_exc()]


if __name__ == "__main__":
    folder, cores, lo, hi, *files = sys.argv[1:]
    jobs = list(outer(read(files), float(lo), float(hi)))
    print("initial", jobs, flush=True)
    D.run(folder, int(cores), jobs, refine, ns=[9, 11, 13, 15, 19, 21, 23], func=reach)

"""Outer wing follow-up."""

from precision import *
from wing import wing_tasks


def far(R, lo, hi):
    for box, n in wing_tasks(R, lo, hi, 19):
        if n >= 19 and box[2] / UNIT < 1.61:
            for b in subboxes(box, 135000, 650000):
                yield b, n
        else:
            yield box, n


def descent(B, n, tag, meta):
    w = max(B[1] - B[0], (B[3] - B[2]) / 5) / UNIT
    if w < 0.00025:
        return []
    if n < 19:
        if n <= 13:
            n += 2
        else:
            n = 19
    elif n == 19 and w <= 0.00135 and tag == "no":
        n = 21
    return [(b, n) for b in D.splitbox(B)]


def seek(task):
    box, n = task
    try:
        return searchbox(box, n, step=0.0012, weight=0.5, maxit=16, warm=5)
    except Exception:
        return "error", None, [traceback.format_exc()]


if __name__ == "__main__":
    folder, cores, lo, hi, *files = sys.argv[1:]
    jobs = list(far(read(files), float(lo), float(hi)))
    print("initial", jobs, flush=True)
    D.run(folder, int(cores), jobs, descent, ns=[9, 11, 13, 15, 19, 21], func=seek)

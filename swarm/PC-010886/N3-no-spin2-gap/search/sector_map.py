"""Extend the analytic sector test around the narrow strip of remaining dimensions."""

from sector import *


def conditional_map(task):
    box, n = task
    try:
        return sector_witness(
            box, n, bscale=7.7, step=0.0008, warm=7, weight=0.46, tol=0.0018, maxit=22, keep=0, mid=1
        )
    except Exception:
        return "error", None, [traceback.format_exc()]


def recut(B, n, tag, meta):
    w = max(B[1] - B[0], (B[3] - B[2]) / 8)
    if w < 2800:
        return []
    return [(b, n) for b in D.splitbox(B)]


def middle(R, n):
    tg = ints(0.5, 0.57, 0.51805, 0.51830, 1.4115, 1.414)
    for B in gaps(tg, R):
        for b in subboxes(B, 14500, 170000):
            yield b, n


if __name__ == "__main__":
    folder, cores, n, *files = sys.argv[1:]
    jobs = list(middle(read(files), int(n)))
    print("initial", jobs, flush=True)
    D.run(folder, int(cores), jobs, recut, ns=[int(n)], func=conditional_map)

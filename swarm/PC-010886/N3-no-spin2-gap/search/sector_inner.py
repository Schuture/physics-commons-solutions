"""Refine the conditional mixed region using a closer angle bracket."""

from sector import *


def sharper(task):
    box, n = task
    try:
        return sector_witness(
            box,
            n,
            1447000,
            1468000,
            bscale=0.35 * n + 0.35,
            step=0.00075,
            warm=8,
            weight=0.54,
            tol=0.002,
            maxit=20,
            keep=0,
            mid=1,
            threshold=3.0e-12,
        )
    except Exception:
        return "error", None, [traceback.format_exc()]


def smaller(B, n, tag, meta):
    w = max(B[1] - B[0], (B[3] - B[2]) / 8)
    if w <= 2350:
        return []
    return [(b, n) for b in D.splitbox(B)]


def nested(n):
    for b in [
        (0.51805, 0.51810, 1.4115, 1.411825),
        (0.51805, 0.51810, 1.411825, 1.41215),
        (0.51805, 0.51810, 1.41215, 1.4125),
        (0.51805, 0.51810, 1.4125, 1.4134),
        (0.51810, 0.51816, 1.4115, 1.412),
        (0.51816, 0.5183, 1.4115, 1.412),
        (0.51822, 0.51830, 1.412, 1.41275),
        (0.51822, 0.51830, 1.41275, 1.4131),
        (0.51822, 0.51826, 1.4131, 1.41347),
        (0.51826, 0.51830, 1.4131, 1.41347),
        (0.51822, 0.51826, 1.41347, 1.41385),
        (0.51826, 0.51830, 1.41347, 1.41385),
        (0.51822, 0.51830, 1.41385, 1.414),
        (0.51805, 0.51822, 1.4133, 1.414),
    ]:
        yield ints(*b), n


if __name__ == "__main__":
    folder, cores, n = sys.argv[1:]
    D.run(folder, int(cores), list(nested(int(n))), smaller, ns=[int(n)], func=sharper)

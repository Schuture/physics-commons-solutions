"""Variants using re-equilibration during the interior point search."""

from deep import *
import functools, dense

dense.solve = functools.partial(dense.solve, equilibrate=True)


def hard(task):
    box, n = task
    try:
        return searchbox(box, n, step=0.00055, weight=0.6, keep=0, tol=0.0015, maxit=22, warm=6)
    except Exception:
        return "error", None, [traceback.format_exc()]


def trial(R, n):
    tg = ints(0.5, 0.56, 0.5177, 0.51865, 1.406, 1.419)
    for box in gaps(tg, R):
        yield box, n
    if n == 21:
        for s in [0.518475, 0.51850, 0.51855, 0.5186, 0.518625]:
            e = 1.41262 + 7.65 * (s - 0.51815)
            yield ints(s, s + 0.000025, e, e + 0.0001875), n
    if n == 23:
        for s in [0.51830, 0.51832, 0.51835, 0.51838, 0.51842, 0.51847]:
            e = 1.41262 + 7.65 * (s - 0.51815)
            yield ints(s, s + 0.00001, e, e + 0.00008), n


if __name__ == "__main__":
    folder, cores, n, *files = sys.argv[1:]
    jobs = list(trial(read(files), int(n)))
    print("initial", jobs, flush=True)
    D.run(folder, int(cores), jobs, no_more, ns=[int(n)], func=hard)

"""One-dimensional directional probes of numerical separation only."""

from resolve import *


def sweep(n, s, elist, limit=16, ratio=None, step=0.0012, verbose=False, region="core", degree=10):
    for e in elist:
        box = ints(s, s, e, e)
        low, high = select_bounds(box) if ratio is None else ratio
        tag, rec, z = solve_box(
            box,
            n,
            low,
            high,
            step=step,
            verbose=verbose,
            maxit=limit,
            verify=False,
            region=region,
            degree=degree,
        )
        print(n, low, high, s, e, "%.5g %.4g %d %.3fs %.3fs" % tuple(z), flush=True)


if __name__ == "__main__":
    n, s, elist, *extra = sys.argv[1:]
    r = None
    if extra:
        if extra[0] == "free":
            r = (None, None)
        else:
            r = tuple(round(1.0e6 * float(v)) for v in extra[:2])
    sweep(int(n), float(s), list(map(float, elist.split(","))), ratio=r, verbose=True)

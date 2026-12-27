"""Mixed search below the single-correlator upper exclusions at large s."""

from extend import *
from regions import holes


def shelf(R):
    # One common set of boxes for easier parts.
    p = 0.82
    for top, ds, n in [
        (1.03, 0.01, 9),
        (1.22, 0.01, 11),
        (1.35, 0.01, 11),
        (1.45, 0.01, 13),
        (1.5, 0.01, 13),
        (1.54, 0.005, 15),
        (1.565, 0.005, 15),
        (1.58, 0.0025, 19),
    ]:
        for b in subboxes(ints(0.58, 0.59, p, top), round(ds * UNIT), UNIT):
            yield b, n
        p = top
    for B in holes(ints(0.58, 0.59, p, 3), [r[3] for r in R]):
        s, t, e, f = B
        middle = 1.61 + 1.65 * ((s + t) * 0.5 / UNIT - 0.58)
        for end, n, w, h in [
            (middle - 0.022, 19, 0.0021, 0.009),
            (middle - 0.012, 21, 0.0011, 0.006),
            (middle - 0.006, 23, 0.0011, 0.004),
            (2.0, 23, 0.00055, 0.0025),
        ]:
            g = min(f, round(end * UNIT))
            if g > e:
                for b in subboxes([s, t, e, g], round(w * UNIT), round(h * UNIT)):
                    yield b, n
                e = g
        assert e == f


def zoom(B, n, tag, meta):
    w = max(B[1] - B[0], (B[3] - B[2]) / 4) / UNIT
    if n >= 23 and (w < 0.00041 or (tag == "no" and w <= 0.00065)):
        return []
    if n <= 13:
        n += 2
    elif n == 15:
        n = 19
    elif n < 23 and (w < 0.0017 or tag == "no"):
        n += 2
    return [(b, n) for b in D.splitbox(B)]


def broad(task):
    box, n = task
    try:
        return searchbox(box, n, step=0.001, weight=0.44, maxit=17, warm=5)
    except Exception:
        return "error", None, [traceback.format_exc()]


if __name__ == "__main__":
    folder, cores, *files = sys.argv[1:]
    jobs = list(shelf(read(files)))
    print("initial", jobs, flush=True)
    D.run(folder, int(cores), jobs, zoom, ns=[9, 11, 13, 15, 19, 21, 23], func=broad)

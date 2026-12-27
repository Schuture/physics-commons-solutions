"""Single-correlator caps used to reduce the number of mixed tiles."""

from one import One
from seed import integerize, check_tile, UNIT
import json, sys, warnings

warnings.filterwarnings("ignore", "Unrecognized options")


def cap(g, a, b, out, dl=0.005, hard=None):
    def val(c):
        return g.solve((a, b, c, 3))

    if not hard:
        lo = round(1 / dl)
        hi = round(2.5 / dl)
        while hi - lo > 1:
            u = (lo + hi) // 2
            m, y = val(dl * u)
            if m > 5e-7:
                hi = u
            else:
                lo = u
        e = hi * dl
    else:
        e = hard
    for i in range(12):
        c = e + dl * i
        m, y = val(c)
        if m < 1.0e-8:
            continue
        rec = ["s", g.N, g.H, [round(d * UNIT) for d in (a, b, c, 3)], integerize(y)]
        ok = check_tile(rec)
        if ok == "OK":
            print("cap", g.N, a, b, c, m, ok, flush=True)
            with open(out, "a") as f:
                f.write(json.dumps(rec) + "\n")
            return c
    print("fail", a, b, flush=True)


if __name__ == "__main__":
    n, h = map(int, sys.argv[1:3])
    g = One(n, h)
    for a, b in [
        (0.5, 0.5005),
        (0.5, 0.505),
        (0.5, 0.51),
        (0.5, 0.515),
        (0.5, 0.518),
        (0.5, 0.52),
        (0.5, 0.525),
        (0.5, 0.53),
        (0.5, 0.535),
        (0.5, 0.54),
        (0.5, 0.545),
        (0.5, 0.55),
        (0.5, 0.555),
        (0.5, 0.56),
        (0.5, 0.565),
        (0.5, 0.57),
        (0.5, 0.58),
        (0.5, 0.59),
        (0.5, 0.60),
    ]:
        cap(g, a, b, sys.argv[3])

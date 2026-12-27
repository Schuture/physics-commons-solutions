from one import *
from verify import check_tile, UNIT
import json, warnings

warnings.filterwarnings("ignore", "Unrecognized options")


def integerize(y):
    sc = 1e27 / max(abs(y))
    return [round(float(v * sc)) for v in y]


if __name__ == "__main__":
    g = One(11, 18)
    records = []
    for x in [
        (0.5, 0.57, 0.5, 0.84),
        (0.5, 0.57, 1.75, 3),
        (0.5, 0.55, 0.5, 0.9),
        (0.5, 0.55, 1.65, 3),
        (0.5, 0.6, 0.5, 0.82),
        (0.5, 0.6, 2, 3),
        (0.5, 0.55, 0.5, 0.85),
        (0.5, 0.55, 1.7, 3),
    ]:
        val, y = g.solve(x, 1)
        if y is None:
            print(x, val)
            continue
        rec = ["s", g.N, g.H, [round(a * UNIT) for a in x], integerize(y)]
        z = check_tile(rec)
        print(x, "%.6g" % val, z, flush=True)
        if z == "OK":
            records.append(rec)
    with open(sys.argv[1], "w") as f:
        for rec in records:
            f.write(json.dumps(rec) + "\n")

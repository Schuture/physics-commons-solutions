"""Adaptive construction of supplementary spin-two statements, all e in one block."""

from gap import *
from regions import read, holes
import json
from pathlib import Path

bands = [
    (0.58, 0.60, 3.6),
    (0.60, 0.65, 3.75),
    (0.65, 0.7, 3.9),
    (0.70, 0.75, 4.05),
    (0.75, 0.80, 4.2),
    (0.80, 0.85, 4.30),
    (0.85, 0.90, 4.45),
    (0.90, 0.95, 4.55),
    (0.95, 1.0, 4.7),
    (1.0, 1.05, 4.85),
    (1.05, 1.1, 5.0),
    (1.1, 1.15, 5.10),
    (1.15, 1.2, 5.25),
    (1.2, 1.25, 5.35),
    (1.25, 1.30, 5.45),
    (1.30, 1.32, 5.50),
]


def path(arc):
    return folder / (arc + ".jsonl")


def append(arc, z):
    with open(path(arc), "a") as f:
        print(json.dumps(z, default=float), file=f)


def job(a, t, g, orders, minimum, step):
    B = [a, t, UNIT // 2, 3 * UNIT]
    w = (t - a) / UNIT
    n = orders[-1]
    if w > 0.00181 and len(orders) > 1:
        n = orders[0] if w > 0.009 else orders[1]
    while True:
        opts = dict(step=step, threshold=1.0e-13, maxit=20)
        key = (a, t, g, n)
        if key in logs:
            tag, meta = logs[key]
        else:
            tag, rec, meta = attempt(B, n, g, **opts)
            print(a, t, g, n, tag, "%.3g %.3g %d %.2fs %.2fs" % tuple(meta), flush=True)
            if tag == "OK":
                append("passed", rec)
            append("log", [key, tag, meta])
        if tag == "OK":
            return
        i = orders.index(n)
        if i + 1 < len(orders) and (w < 0.009 or tag != "no" or i == 0):
            n = orders[i + 1]
        elif t - a <= minimum:
            if i + 1 < len(orders):
                n = orders[i + 1]
            else:
                append("frontier", [a, t, g])
                return
        else:
            m = (a + t) // 2
            job(a, m, g, orders, minimum, step)
            job(m, t, g, orders, minimum, step)
            return


def collect(B, known, orders, minimum, step):
    for s, t, g in B:
        a, b, z = ints(s, t, g)
        for l, h, e, f in holes([a, b, UNIT // 2, 3 * UNIT], [r[3] for r in known if r[-1] <= z]):
            job(l, h, z, orders, minimum, step)


if __name__ == "__main__":
    dest, j, m, first, last, orders, width, st, *fn = sys.argv[1:]
    folder = Path(dest)
    folder.mkdir(exist_ok=True)
    logs = (
        {tuple(key): (tag, meta) for key, tag, meta in read([path("log")])}
        if path("log").exists()
        else {}
    )
    if path("passed").exists():
        fn.append(path("passed"))
    if first.endswith(".json"):
        B = json.loads(Path(first).read_text())
    else:
        B = bands[int(first) : int(last)]
    collect(
        B[int(j) :: int(m)],
        read(fn),
        list(map(int, orders.split(","))),
        round(float(width) * UNIT),
        float(st),
    )
    print("done", flush=True)

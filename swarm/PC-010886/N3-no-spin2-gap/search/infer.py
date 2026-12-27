"""Numerical hunt for consequences within the final OPE box."""

from pathlib import Path
import numpy as np
import sys, json, os, time

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import polish as P
import verify as V
from scipy.optimize import linprog
from threadpoolctl import threadpool_limits

REF = [51814500, 51815450, 141255900, 141268200, 1051817, 1051884, 1456560, 1457180]


def rows(data, rect, ope, work):
    s, t, e, f = rect
    times = time.time()
    root = Path(work)
    root.mkdir(exist_ok=True)
    for i, r in reversed(list(enumerate(data, 1))):
        a, b, c, d = r[3]
        if not (a <= s < t <= b and c <= e < f <= d):
            continue
        path = root / f"row{i}.json"
        if path.exists():
            continue
        if os.getenv("N3_STREAM") and r[1] in (39, 41, 43):
            V.preload([r])
        J = P.lower_jet(r, rect)
        T = P.reduce_jet(P.product_jet(J, ope))
        print(i, r[0], r[1], T.min(), T.max(), time.time() - times, flush=True)
        path.write_text(json.dumps(T.tolist()))
        V.tables.clear()


def analyze(work, rect, ope):
    d = {
        int(f.stem[3:]): np.array(json.loads(f.read_text()), object).reshape(-1)
        for f in sorted(Path(work).glob("row*.json"))
    }
    M = np.stack(list(d.values())).astype(float)
    Y = P.coords(rect, ope).reshape(-1, 6).astype(float).T
    Y /= Y[0, 0]
    A = M / 2.0**90
    unique = np.arange(1, 6)
    for i, kind in enumerate(("s", "e", "L", "r", "V"), 1):
        y = Y[i]
        for side in (-1, 1):
            goal = y * side
            Gmax, Gmin = goal.max(), goal.min()
            c = (goal - Gmin) / (Gmax - Gmin)
            w = linprog(-c, A, np.zeros(len(M)), np.ones((1, len(c))), [1.0], options={"threads": 1})
            if not w.success:
                print("failed", w.message)
                continue
            out = side * (Gmin - w.fun * (Gmax - Gmin))
            print(
                kind,
                side,
                out,
                "gain",
                1.0 + w.fun,
                "supports",
                *[(j, round(-z, 7)) for j, z in zip(d.keys(), w.ineqlin.marginals) if z < -1.0e-8],
                flush=True,
            )


if __name__ == "__main__":
    work = sys.argv[1]
    rect = REF[:4]
    ope = REF[4:]
    if len(sys.argv) > 2:
        data = V.load_data(sys.argv[2]) + V.load_data("supplement.jsonl")
        rows(data, rect, ope, work)
    analyze(work, rect, ope)

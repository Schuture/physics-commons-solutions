"""Discover affine consequences of the final functional family by LP."""

from infer import *
from regions import holes
from decimal import Decimal
import warnings
import math


def models(source, tables, target, bounds):
    data = V.load_data("certificates.jsonl")
    boxes = holes(target, [r[3] for r in data])
    for B in boxes:
        T = [P.restrict(t, source, B + bounds) for t in tables]
        X = P.coords(B, bounds)
        M = np.stack(T).reshape(len(T), -1).astype(float) / float(1 << P.PREC)
        Y = X.reshape(-1, 6).astype(float).T.copy()
        Y /= Y[0, 0]
        yield B, T, X, M, Y


def solve(direction, M, Y):
    goal = np.asarray(direction) @ Y[1:]
    m = goal.min()
    r = goal.max() - m
    c = (goal - m) / r
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        w = linprog(
            -c,
            M,
            np.zeros(len(M)),
            np.ones((1, len(c))),
            [1.0],
            options={
                "threads": 1,
                "dual_feasibility_tolerance": 1.0e-10,
                "primal_feasibility_tolerance": 1.0e-10,
            },
        )
    if not w.success:
        raise ArithmeticError(w.message)
    mult = [round(v * r * P.MULT) for v in -w.ineqlin.marginals]
    return m - w.fun * r, mult


def plane_set(ms, directions):
    planes = []
    rows = [[B, []] for B, *_ in ms]
    for direction in directions:
        values = []
        for side in (-1, 1):
            a = [v * side for v in direction]
            coefs = [x * P.SCALE for x in a]
            t, w = zip(*(solve(a, M, Y) for B, T, X, M, Y in ms))
            h = math.ceil(max(t) * P.SCALE) + 1
            plane = [-h, *coefs]
            for (B, T, X, M, Y), (_, z), m in zip(ms, rows, w):
                if not P.implication(T, X, plane, m):
                    raise ValueError("inexact dual", plane, m)
                z.append(m)
            planes.append(plane)
            values.append(side * h)
        print(
            "direction",
            direction,
            *(str(Decimal(h) / P.SCALE) for h in values),
            "width",
            str(Decimal(values[1] - values[0]) / P.SCALE),
            flush=True,
        )
    return planes, rows


def search(work, bounds, path):
    data = V.load_data("ope.jsonl")
    ids = []
    for name in ("xl", "xh", "rh", "rl"):
        ids.append(next(i for i, r in enumerate(data, 1) if r[0] == name and r[5] == V.OPE[name]))
    ids.extend(range(len(data) + 1, len(data) + len(V.load_data("supplement.jsonl")) + 1))
    tables = [np.array(json.loads((work / f"row{i}.json").read_text()), object) for i in ids]
    ref = REF
    ms = list(models(ref, tables, V.TARGET[2:], bounds))
    planes, rows = plane_set(
        ms,
        [
            [0, 0, 1, 0, 0],
            [0, 0, 0, 1, 0],
            [0, 0, 0, 0, 1],
            [2, 0, 1, 0, 0],
            [-12, 0, 0, 1, 0],
            [-10, 0, 0, 0, 1],
            [28, 1, 20, 0, 0],
            [-90, -1, 0, 10, 0],
            [-87, 3, 0, 0, 10],
        ],
    )
    if path:
        Path(path).write_text(
            json.dumps(dict(reference=ref, supports=ids, planes=planes, cells=rows)) + "\n"
        )


if __name__ == "__main__":
    work, path, *args = sys.argv[1:]
    with threadpool_limits(1):
        search(Path(work), list(map(int, args)) if args else list(V.OPE.values()), path)

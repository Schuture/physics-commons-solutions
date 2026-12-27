"""Optional elimination of redundant certificates. Checking is separate.

Solve a weighted rectangle cover problem. Heuristic timings only affect
the choice between several valid covers. verify.check_regions proves the
coverage again using its own closed-interval sweep, without the optimizer.
"""

from regions import *
from verify import check_support, check_ope
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix
import warnings


def duration(r):
    t, n, h, B = r[:4]
    w = max(B[1] - B[0], (B[3] - B[2]) / 6) / UNIT
    if t == "s":
        # Wide s intervals may require several additional subdivisions.
        return (
            0.16
            * (n / 15) ** 3.7
            * (1 + max(0, (B[1] - B[0]) / UNIT - 0.0005) * min(5, n / 5))
            * (3 if n >= 29 and B[1] - B[0] >= 100000 else 1)
        )
    return 2.7 * (n / 17) ** 4.3 * (1.0 + min(0.5, w * 30))


def family(r):
    return (r[0] != "s", r[1], r[2])


def setup(tag):
    mixed, n, h = tag
    return 38 * (n / 17) ** 5.4 if mixed else 3 * (n / 17) ** 3.4


def distinct(rows):
    r = {}
    for a in rows:
        k = (a[0], a[1], a[2], tuple(a[3]), tuple(a[5:]))
        r.setdefault(k, a)
    return list(r.values())


def cells(rect, boxes, allow_gaps=False):
    a, b, c, d = rect
    x = sorted(
        {a, b} | {v for (s, t, e, f), i in boxes for v in (s, t) if a < v < b and e <= d and f >= c}
    )
    for l, h in zip(x, x[1:]):
        active = [(B, i) for B, i in boxes if B[0] <= l and B[1] >= h and B[2] <= d and B[3] >= c]
        y = sorted({c, d} | {v for B, i in active for v in B[2:] if c < v < d})
        for s, t in zip(y, y[1:] if c < d else y):
            ids = tuple(i for B, i in active if B[2] <= s and B[3] >= t)
            if not ids:
                if allow_gaps:
                    continue
                raise ValueError("gap", l, h, s, t)
            yield ids


def compact(rows, target, cost=duration, group=setup, tight=True):
    rows = distinct(rows)
    L = len(rows)
    top = [(r[3], i) for i, r in enumerate(rows) if r[0] == "s"]
    boxes = [(r[3], i) for i, r in enumerate(rows)]
    constraints = set(cells([*target[:2], 3 * UNIT, 3 * UNIT], top))
    for rect in rects(*target):
        constraints.update(cells(rect, boxes))
    if tight:
        # Keep every extra exclusion inside the outer bounding box too.
        constraints.update(cells(target[2:], boxes, allow_gaps=True))
    obj = list(map(cost, rows))
    families = sorted(set(map(family, rows)))
    obj.extend([group(t) * 6 for t in families])

    def fid(a):
        return L + families.index(a)

    # If a mixed order is paid for, the corresponding even-only
    # tables are already available. Use a small overcount in the model.
    i = []
    j = []
    coef = []
    lo = []

    def add(pairs, a):
        for k, m in pairs:
            i.append(len(lo))
            j.append(k)
            coef.append(m)
        lo.append(a)

    for z in sorted(constraints):
        add([(k, 1) for k in z], 1)
    for k, r in enumerate(rows):
        a = family(r)
        f = [(fid(a), 1), (k, -1)]
        if not a[0] and (True, *a[1:]) in families:
            f.append((fid((True, *a[1:])), 1))
        add(f, 0)
    A = csc_matrix((coef, (i, j)), shape=(len(lo), len(obj)))
    rules = LinearConstraint(A, lo, np.inf)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sol = milp(
            obj,
            integrality=1,
            bounds=Bounds(0, 1),
            constraints=rules,
            options={"time_limit": 12, "threads": 1},
        )
    if sol.x is None:
        raise ValueError("cover solution unavailable")
    data = [r for r, z in zip(rows, sol.x) if z > 0.5]
    check_regions(data, *target)
    return sorted(data, key=lambda r: (r[1], r[0], r[3]))


def coverage(rows, extra, target, ope):
    R = compact(rows, target)
    Z = [r for r in extra]
    for k in reversed(range(len(Z))):
        test = Z[:k] + Z[k + 1 :]
        try:
            import contextlib, io

            with contextlib.redirect_stdout(io.StringIO()):
                check_ope(test, target[2:], ope)
                check_support(R, test)
        except ArithmeticError:
            continue
        Z = test
    check_ope(Z, target[2:], ope)
    check_support(R, Z)
    return R, Z


if __name__ == "__main__":
    import verify

    check_regions(load_data("certificates.jsonl"), *verify.TARGET)
    R, Z = coverage(read(sys.argv[1:]), load_data("ope.jsonl"), verify.TARGET, verify.OPE)
    print("selected", len(R), len(Z), Counter(map(family, R)))

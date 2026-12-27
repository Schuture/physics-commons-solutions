"""Single-correlator search for spin-two weights immediately above 3.
Only ../stress.py and the utilities it uses are needed for proof.
"""

from lpcut import *
import stress
import json
from pathlib import Path


class Near(PrecisionCut):
    def configure(self, step, width, direction, target, mult):
        line = self.lines[1]
        assert line.l == 2
        self.mult = mult
        self.width = width
        self.target = target
        self.direction = direction
        t = (
            np.linspace(
                np.sqrt(width), np.sqrt(self.H - 3), round(1 + 2 * np.sqrt(self.H - 3) / step)
            )
            ** 2
        )
        line.itp = line.at(t)
        line.ids = np.unique(np.rint(np.linspace(0, len(t) - 1, 60)).astype(int))

    def setup(self, box, points=5):
        S, F, P, cond = super().setup(box, points)
        # Add one variable q>=0. Each sector uses n extra zeros for q.
        col = np.zeros((len(F), 1))
        index = np.arange(len(S)) * (len(F) // len(S))
        c = (4 * (3 - 2 * np.sqrt(2))) ** 3
        col[index, 0] = self.target * c * self.direction * self.mult
        if self.ward:
            col[index, 0] = np.array(box[:2]) ** 2 * c * self.direction * self.mult / self.target
        A = [np.hstack([F, col])]
        A[0][index] *= 0.2
        line = self.lines[1]
        z = (
            self.width * (1 - np.cos(np.pi * np.linspace(0.0, 1.0, 25))) * 0.5
            if self.width
            else np.array([0.0])
        )
        Y = line.at(z)
        W = (self.B / (self.B + 3 + z)) ** self.N
        for u in S:
            V = u.rows[0]
            X = Y @ V[u.cslices[1]]
            v = -self.direction * self.mult * W
            A.append(np.column_stack([X, v]))
            u.rows[0] = np.pad(V, ((0, 0), (0, 1)))
        A.append(np.eye(1, P.shape[0] + 1, P.shape[0]))
        Z = np.zeros((len(P) + 1, len(P) + 1), object)
        Z[:-1, :-1] = P
        P = Z
        P[-1, -1] = int(self.mult * scale)
        return S, np.vstack(A), P, cond


@lru_cache(3)
def cached(n, step, b):
    return Near(n, height(n), b, step)


def attempt(B, n, kind, width, bound, mult=20, step=0.0011, b=None, verbose=False, verify=True):
    if b is None:
        b = max(4, round(n * 0.35))
    item = cached(n, step, b)
    item.ward = kind.startswith("c")
    divisor = bound if item.ward else UNIT
    item.configure(step, width / UNIT, 1 if kind in ("th", "cl") else -1, bound / UNIT, mult)
    v, l, y, cond, j, dt = item.solve(
        [x / UNIT for x in B], maxit=22, threshold=2.0e-14, tol=0.0015, verbose=verbose
    )
    tag = "no"
    r = None
    t = time.time()
    if min(v, l) > 0 and y[-1] >= divisor:
        r = [kind, n, height(n), B, y[:-1], width, bound, y[-1] // divisor]
        if verify:
            tag = stress.check(r)
        else:
            tag = "nominal"
    return tag, r, [v, l, j, round(dt, 2), round(time.time() - t, 2)]


def record(folder, file, row):
    with open(folder / (file + ".jsonl"), "a") as f:
        print(json.dumps(row, default=float), file=f)


def run(folder, n, B, tests, mult=20, step=0.0011):
    folder.mkdir(exist_ok=True)
    for test in tests:
        kind, width, target = test.split(",")
        width, bound = ints(float(width), float(target))
        tag, r, meta = attempt(B, n, kind, width, bound, mult, step)
        print(n, B, test, tag, *meta, flush=True)
        if tag == "OK":
            record(folder, "passed", r)
        record(folder, "log", [[*B, n, kind, width, bound], tag, meta + [mult, step]])


if __name__ == "__main__":
    dest, n, s, t, e, f, *tests = sys.argv[1:]
    run(Path(dest), int(n), ints(*map(float, (s, t, e, f))), tests)

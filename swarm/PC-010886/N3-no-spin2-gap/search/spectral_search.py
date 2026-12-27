"""Numerical search for primary OPE weight in a specified energy range.
Only ../spectral.py can certify one of the saved candidates.
"""

from lpcut import *
from near import record
import spectral
from pathlib import Path


class Window(PrecisionCut):
    def configure(self, step, spin, left, right, direction, target, mult):
        if hasattr(self, "saved"):
            old, old.itp, old.ids = self.saved
        self.ix = spin // 2
        line = self.lines[self.ix]
        self.saved = line, line.itp, line.ids
        assert line.l == spin
        self.mult = mult
        self.target = target
        self.direction = direction
        self.lo = left - line.a
        self.hi = right - line.a
        assert self.lo >= 0 and self.hi > self.lo
        high = (
            np.linspace(
                np.sqrt(self.hi),
                np.sqrt(self.H - line.a),
                round(1 + 2 * np.sqrt(self.H - line.a) / step),
            )
            ** 2
        )
        low = np.linspace(0.0, np.sqrt(self.lo), round(1 + 2 * np.sqrt(self.lo) / step)) ** 2
        line.itp = line.at(np.r_[low, high])
        line.ids = np.unique(
            np.r_[
                np.rint(np.linspace(0, len(low) - 1, 32)).astype(int),
                len(low) + np.rint(np.linspace(0, len(high) - 1, 58)).astype(int),
            ]
        )

    def setup(self, box, points=5):
        S, F, P, cond = super().setup(box, points)
        col = np.zeros((len(F), 1))
        index = np.arange(len(S)) * (len(F) // len(S))
        c = (4 * (3 - 2 * np.sqrt(2))) ** 3
        if self.kind[0] == "w":
            col[index, 0] = self.target * c * self.direction * self.mult
        A = [np.hstack([F, col])]
        A[0][index] *= 0.2
        line = self.lines[self.ix]
        z = (
            self.lo
            + (self.hi - self.lo) * (1 - np.cos(np.pi * np.linspace(0.0, 1.0, self.samples))) * 0.5
        )
        Y = line.at(z)
        W = (self.B / (self.B + line.a + z)) ** self.N
        if self.kind[0] != "w":
            W *= line.a + z - self.target
        if self.kind[0] == "p":
            W *= (z - self.lo) * (self.hi - z)
        for u in S:
            V = u.rows[0]
            X = Y @ V[u.cslices[self.ix]]
            v = -self.direction * self.mult * W
            A.append(np.column_stack([X, v]))
            u.rows[0] = np.pad(V, ((0, 0), (0, 1)))
        A.append(np.eye(1, P.shape[0] + 1, P.shape[0]))
        Z = np.zeros((len(P) + 1, len(P) + 1), object)
        Z[:-1, :-1] = P
        P = Z
        P[-1, -1] = int(self.mult * scale)
        return S, np.vstack(A), P, cond


@lru_cache(2)
def cached(n, step, b):
    return Window(n, height(n), b, step)


def attempt(
    B,
    n,
    kind,
    spin,
    left,
    right,
    bound,
    mult=50,
    step=0.0011,
    b=None,
    verbose=False,
    verify=True,
    samples=151,
):
    if b is None:
        b = max(4, round(n * 0.35))
    item = cached(n, step, b)
    assert kind in spectral.KINDS
    item.kind = kind
    item.samples = samples
    item.configure(
        step, spin, left / UNIT, right / UNIT, 1 if kind[1] == "h" else -1, bound / UNIT, mult
    )
    v, l, y, cond, j, dt = item.solve(
        [x / UNIT for x in B], maxit=24, threshold=1.8e-14, tol=0.0015, verbose=verbose
    )
    tag = "no"
    r = None
    t = time.time()
    divisor = UNIT**3 if kind[0] == "p" else UNIT
    if min(v, l) > 0 and y[-1] >= divisor:
        r = [kind, n, height(n), B, y[:-1], spin, left, right, bound, y[-1] // divisor]
        if verify:
            tag = spectral.check(r)
        else:
            tag = "nominal"
    return tag, r, [v, l, j, round(dt, 2), round(time.time() - t, 2)]


def run(folder, n, B, tests, mult=50, step=0.0011, samples=151):
    folder.mkdir(exist_ok=True)
    for test in tests:
        kind, spin, left, right, target = test.split(",")
        left, right, bound = ints(float(left), float(right), float(target))
        tag, r, meta = attempt(B, n, kind, int(spin), left, right, bound, mult, step, samples=samples)
        print(n, B, test, tag, *meta, flush=True)
        if tag == "OK":
            record(folder, "passed", r)
        record(
            folder,
            "log",
            [[*B, n, kind, int(spin), left, right, bound], tag, meta + [mult, step, samples]],
        )


if __name__ == "__main__":
    dest, n, s, t, e, f, *tests = sys.argv[1:]
    import os

    run(
        Path(dest),
        int(n),
        ints(*map(float, (s, t, e, f))),
        tests,
        samples=int(os.environ.get("N3_SAMPLES", 151)),
    )

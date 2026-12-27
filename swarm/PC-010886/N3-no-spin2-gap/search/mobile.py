"""Reuse the same conditioned single-correlator blocks while changing the spin threshold."""

from gap import *
import extension
from pathlib import Path
import json


class Mobile(Gap):
    def setup(self, box, points=5):
        if getattr(self, "base", None) is None or self.base[0] != box:
            # A reproducible reference domain for preconditioning only.
            self.domain(4.6, box[2], box[3], self.step)
            S, I, Y, cond = super().setup(box, points)
            self.base = (box, [u.rows[0] for u in S], I, Y, cond)
        box, rows, I, Y, cond = self.base
        self.domain(self.gap, box[2], box[3], self.step)
        G = [Sector([*self.lines, self.scalar], [R], len(self.T)) for R in rows]
        F = I * self.unit
        if self.price:
            beta = self.gap - 3
            z = beta * (1 - np.cos(np.pi * np.arange(1, 64) / 64)) * 0.5
            A = self.lines[1].at(z)
            w = self.price * z * (beta - z) * (self.B / (self.B + 3 + z)) ** self.N
            extra = [A @ M[g.cslices[1]] + w[:, None] * i for M, g, i in zip(rows, G, I)]
            F = np.vstack([F, *extra])
        return G, F, Y, cond


@lru_cache(3)
def cached(N, b, step):
    g = Mobile(N, height(N), b, step)
    g.step = step
    return g


def try_at(B, n, g, price=0.0, unit=0.001, step=0.00125, b=None, check=True, verbose=False):
    if b is None:
        b = max(4, round(n * 0.35))
    obj = cached(n, b, step)
    obj.gap = g / UNIT
    obj.price = price
    obj.unit = unit
    v, l, y, cond, j, dt = obj.solve(
        [x / UNIT for x in B], maxit=23, threshold=1.7e-14, tol=0.0013, verbose=verbose
    )
    t = time.time()
    tag = "no"
    r = None
    C = None
    if min(v, l) > 0:
        r = ["g", n, height(n), B, y, g]
        if check:
            tag = check_tile(["s"] + r[1:5], spin2=g)
            if tag == "OK":
                try:
                    C = extension.penalty(r)
                except ArithmeticError:
                    tag = "penalty"
    return tag, r, [v, l, j, round(dt, 2), round(time.time() - t, 2), C]


def run(dest, n, step, price, unit, s, t, gs):
    d = Path(dest)
    d.mkdir(exist_ok=True)

    def save(name, row):
        with open(d / (name + ".jsonl"), "a") as f:
            print(json.dumps(row, default=float), file=f)

    a, b = ints(s, t)
    for gap in gs:
        g = ints(gap)[0]
        B = [a, b, UNIT // 2, 3 * UNIT]
        tag, r, meta = try_at(B, n, g, price, unit, step)
        print(B, n, g, tag, *meta, flush=True)
        if tag == "OK":
            save("passed", r)
        save("log", [[a, b, g, n], tag, meta + [price, unit, step]])


if __name__ == "__main__":
    dest, n, step, price, unit, s, t, *gs = sys.argv[1:]
    run(dest, int(n), *map(float, [step, price, unit, s, t]), list(map(float, gs)))

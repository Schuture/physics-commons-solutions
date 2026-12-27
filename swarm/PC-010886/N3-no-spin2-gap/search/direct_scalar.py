"""Admit low and high scalar dimensions. Price only the intervening band."""

from scalar_interval import *
from near import record
import solo
import os


class Weighed(TwoPieces):
    def setup(self, box, points=5):
        sectors, unit, Y, cond = super().setup(box, points)
        a, b = box[2:]
        z = (a + b) / 2 + (b - a) / 2 * np.cos(np.pi * np.arange(61) / 60)
        x = z * 2 - 1
        poly = x[:, None] ** np.arange(len(self.Z)) * self.Z
        interp = np.asarray(poly / poly.sum(axis=-1, keepdims=True), float)
        B = self.B
        tax = (B / (B + z)) ** self.N / (1 + 1 / (250 * x)) / self.target
        I = unit / self.unit
        extra = [interp @ u.rows[0][u.cslices[-1]] + tax[:, None] * c for u, c in zip(sectors, I)]
        return sectors, np.vstack([unit, *extra]), Y, cond


@lru_cache(2)
def model(n, step):
    obj = Weighed(n, height(n), max(4, round(n * 0.35)), step)
    obj.step = step
    obj.gap = 3.0
    obj.price = 0
    obj.unit = 0.04
    return obj


def find(B, n, bound, step=0.001, extra=1.0):
    data = model(n, step)
    data.target = bound / UNIT * extra
    v, l, y, cond, j, dt = data.solve([x / UNIT for x in B], maxit=25, threshold=1.5e-14, tol=0.0013)
    tag = "no"
    r = None
    t = time.time()
    if min(v, l) > 0:
        r = ["f", n, height(n), B, y, bound]
        for q in solo.pieces(r):
            tag = V.check_tile(q)
            if tag != "OK":
                break
        if tag == "OK" and not solo.light_bound(r):
            tag = "scalar cost"
    return tag, r, [v, l, j, round(dt, 2), round(time.time() - t, 2)]


def run(dest, n, tests):
    dest.mkdir(exist_ok=True)
    for test in tests:
        s, t, a, b, k, *rest = map(float, test.split(","))
        cnt = round(rest[0]) if rest else 1
        x, y, e, f, bound = ints(s, t, a, b, k)
        for j in range(cnt):
            B = [x + (y - x) * j // cnt, x + (y - x) * (j + 1) // cnt, e, f]
            tag, r, meta = find(B, n, bound, extra=float(os.getenv("N3_DC_FACTOR", "1")))
            print(n, B, bound, tag, *meta, flush=True)
            if tag == "OK":
                record(dest, "passed", r)
            record(dest, "log", [[*B, n, bound], tag, meta])


if __name__ == "__main__":
    dest, n, *tests = sys.argv[1:]
    run(Path(dest), int(n), tests)

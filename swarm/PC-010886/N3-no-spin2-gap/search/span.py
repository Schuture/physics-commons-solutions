"""Test whether all the spin-two weight can be low or high."""

from stable import *
import intervals


class TwoRays(Stable):
    def domain(self, g, e, f, step):
        super().domain(g, e, f, step)
        u = self.lines[1]
        y = (
            np.linspace(0, np.sqrt(self.floor - 3), max(3, round(2 * np.sqrt(self.floor - 3) / step)))
            ** 2
        )
        u.itp = np.vstack([u.at(y), u.itp[1:]])
        low = np.unique(np.rint(np.linspace(0, len(y) - 1, 23)).astype(int))
        u.ids = np.r_[low, u.ids[1:] + len(y) - 1]


@lru_cache(2)
def cache(n, b, step):
    q = TwoRays(n, height(n), b, step)
    q.step = step
    return q


def find(B, n, a, b, step=0.00135, unit=0.006, price=0.0, verbose=False, check=True):
    q = cache(n, max(4, round(0.35 * n)), step)
    q.gap = b / UNIT
    q.floor = a / UNIT
    q.unit = unit
    q.price = price
    v, l, y, cond, j, dt = q.solve(
        [s / UNIT for s in B], maxit=22, threshold=1.8e-14, tol=0.00135, verbose=verbose
    )
    start = time.time()
    tag = "no"
    r = None
    C = None
    if min(v, l) > 0:
        r = ["b", n, height(n), B, y, a, b]
        if check:
            try:
                C = intervals.check(r)
                tag = "OK"
            except ArithmeticError as e:
                tag = str(e)
        else:
            tag = "nominal"
    return tag, r, [v, l, j, round(dt, 2), round(time.time() - start, 2), C]


def batch(dest, n, pairs):
    p = Path(dest)
    p.mkdir(exist_ok=True)

    def save(name, row):
        with (p / (name + ".jsonl")).open("a") as f:
            print(json.dumps(row, default=float), file=f)

    for pair in pairs:
        x, y, a, b, *sizes = map(float, pair.split(","))
        if sizes:
            s, t = ints(x, y)
            count = round(sizes[0])
            grid = np.array([s + (t - s) * i // count for i in range(count + 1)])
            boxes = [(int(s), int(t)) for s, t in zip(grid, grid[1:])]
        else:
            boxes = [ints(x, y)]
        a, b = ints(a, b)
        for s, t in boxes:
            B = [s, t, UNIT // 2, 3 * UNIT]
            import os

            tag, r, meta = find(B, n, a, b, step=float(os.environ.get("N3_SPAN_STEP", ".00135")))
            print(B[:2], n, a, b, tag, *meta, flush=True)
            if tag == "OK":
                save("passed", r)
            save("log", [[s, t, a, b, n], tag, meta])


if __name__ == "__main__":
    dest, n, *pairs = sys.argv[1:]
    batch(dest, int(n), pairs)

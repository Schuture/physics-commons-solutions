"""High-order wide-window searches in the scalar coordinate y=2D-1.
Reduce cancellation at the scalar unitarity limit. All outcomes are
checked from the original power series by the verifier.
"""

from mobile import *
from types import SimpleNamespace


def scalar_data(N, H, B):
    U, Z = prep(N, H, 0, False, True)
    U = W.affine(U, 1, 1, 2)
    D = W.affine(
        np.convolve(Z, np.array([comb(N, i) * B ** (N - i) for i in range(N + 1)], object)), 1, 1, 2
    )
    # Use the positive regularized denominator D(y) * (1+1/(250y)).
    assert not D[0] and min(D[1:]) > 0
    den = 250 * D + np.r_[D[1:], 0]
    p = bits + 265
    low = U[0, 0, :, 0] * (1 << p) + U[1, 0, :, 0] * isqrt(2 << (2 * p))
    X = low.T * (250 * B**N) // (den[:, None] * (1 << (p - bits)))
    return X, np.array(list(map(str, den)), ld)


class Stable(Mobile):
    def isolated(self, N, H, B):
        return scalar_data(N, H, B)

    def domain(self, g, e, f, st):
        u = self.lines[1]
        y = (
            np.linspace(
                np.sqrt(max(0, g - 3)), np.sqrt(self.H - 3), round(1 + 2 * np.sqrt(self.H - 3) / st)
            )
            ** 2
        )
        z = np.r_[0, y] if g > 3 else y
        u.itp = u.at(z)
        u.ids = np.unique(np.r_[0, np.rint(np.linspace(int(g > 3), len(z) - 1, 70)).astype(int)])
        if getattr(self, "domain_box", None) == (e, f, st):
            return
        self.domain_box = e, f, st
        x = (
            np.linspace(
                np.sqrt(2 * e - 1), np.sqrt(2 * f - 1), max(3, round(1 + 4 * (f - e) / st)), dtype=ld
            )
            ** 2
        )
        Y = (x[:, None] ** np.arange(len(self.Z))) * self.Z
        normal = Y.sum(axis=-1, keepdims=True)
        assert normal.min() > 0
        self.scalar = SimpleNamespace(
            itp=np.asarray(Y / normal, float),
            Z=self.Z,
            ids=np.unique(
                np.rint(np.linspace(0, len(x) - 1, max(5, round((f - e) * 43)))).astype(int)
            ),
        )


@lru_cache(2)
def cached(N, b, step):
    g = Stable(N, height(N), b, step)
    g.step = step
    return g


def attempt(B, n, g, price=0.0, unit=0.006, step=0.001, b=None, check=True, verbose=False):
    if b is None:
        b = max(4, round(n * 0.35))
    obj = cached(n, b, step)
    obj.gap = g / UNIT
    obj.price = price
    obj.unit = unit
    v, l, y, cond, j, dt = obj.solve(
        [x / UNIT for x in B], maxit=24, threshold=1.25e-14, tol=0.0013, verbose=verbose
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


def test(N=7, B=4):
    H = height(N)
    X, den = scalar_data(N, H, B)
    V, D = moment(N, H, B, 0, True)
    for t in (".501", ".55", ".75", "1.0", "1.5", "2.8"):
        a = ld(t)
        y = (2 * a - 1) ** np.arange(len(den)) * den
        v = (a - 1) ** np.arange(len(D)) * D
        a1 = (y / y.sum()) @ real(X) * (1 + 1 / (250 * (2 * a - 1)))
        a2 = (v / v.sum()) @ real(V)
        err = np.max(np.abs(a1 - a2) / (1 + np.abs(a2)))
        print(N, B, t, "error", float(err), flush=True)
        assert err < 1.0e-6


def batch(dest, n, step, price, unit, pairs):
    d = Path(dest)
    d.mkdir(exist_ok=True)

    def save(name, row):
        with open(d / (name + ".jsonl"), "a") as f:
            print(json.dumps(row, default=float), file=f)

    for pair in pairs:
        a, b, *gs = ints(*map(float, pair.split(",")))
        for g in gs:
            B = [a, b, UNIT // 2, 3 * UNIT]
            tag, r, meta = attempt(B, n, g, price, unit, step)
            print(B, n, g, tag, *meta, flush=True)
            if tag == "OK":
                save("passed", r)
            save("log", [[a, b, g, n], tag, meta + [price, unit, step]])


if __name__ == "__main__":
    test()
    if len(sys.argv) > 1:
        dest, n, step, price, unit, *pairs = sys.argv[1:]
        batch(dest, int(n), float(step), float(price), float(unit), pairs)

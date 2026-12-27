"""Tune one-dimensional cuts to bound spin-two weight even without a gap."""

from gap import *
import extension


class Spread(Gap):
    def prepare(self, U, p, eps):
        S, I = super().prepare(U, p, eps)
        if self.price == 0:
            return S, I * self.unit
        z = self.points
        W = self.lines[1].at(z) @ S.rows[0][S.cslices[1]]
        price = self.price * z * (self.beta - z) * (self.B / (self.B + 3 + z)) ** self.N
        return S, np.vstack([I * self.unit, W + price[:, None] * I])

    def charge(self, g, C, unit, num=64):
        self.beta = g - 3
        self.price = C
        self.unit = unit
        self.points = self.beta * (1 - np.cos(np.pi * np.arange(1, num) / num)) / 2


@lru_cache(4)
def spread(n, step):
    return Spread(n, height(n), max(4, round(0.35 * n)), step)


def try_price(B, n, g, unit, C, step=0.00125, verbose=False, verify=True):
    obj = spread(n, step)
    obj.domain(g / UNIT, 0.5, 3, step)
    obj.charge(g / UNIT, C, unit)
    v, l, y, cond, j, dt = obj.solve(
        [x / UNIT for x in B], verbose=verbose, maxit=22, threshold=7e-14
    )
    t = time.time()
    tag = "no"
    r = None
    price = None
    if min(l, v) > 0:
        r = ["g", n, height(n), B, y, g]
        if verify:
            tag = check_tile(["s"] + r[1:5], spin2=g)
        if tag == "OK" or not verify:
            try:
                price = extension.penalty(r)
            except ArithmeticError:
                tag = "penalty"
    return tag, r, [v, l, j, round(dt, 2), round(time.time() - t, 2), price]


if __name__ == "__main__":
    n, s, t, g, *params = sys.argv[1:]
    for p in params:
        unit, C = map(float, p.split(","))
        tag, r, meta = try_price(ints(float(s), float(t), 0.5, 3), int(n), ints(float(g))[0], unit, C)
        print("trial", n, s, t, g, p, tag, *meta, flush=True)

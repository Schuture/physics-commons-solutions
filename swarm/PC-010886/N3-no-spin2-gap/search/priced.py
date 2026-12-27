"""Search only. Modify the weights in span.py to increase the certified
population in a given interior band.
"""

from span import *
import span


class Priced(TwoRays):
    def setup(self, box, points=5):
        # The reference domain in Mobile.setup may depend on the floor,
        # so do not reuse a preconditioner with a different floor.
        price = self.price
        self.price = 0.0
        if getattr(self, "last_floor", None) != self.floor:
            self.base = None
            self.last_floor = self.floor
        S, F, Y, cond = super().setup(box, points)
        self.price = price
        a, b = self.floor - 3, self.gap - 3
        z = a + (b - a) * np.sin(0.5 * np.pi * np.arange(1, 64) / 64) ** 2
        itp = self.lines[1].at(z)
        w = price * (z - a) * (b - z) * (self.B / (self.B + 3 + z)) ** self.N
        X = [itp @ u.rows[0][u.cslices[1]] + w[:, None] * i for u, i in zip(S, F / self.unit)]
        return S, np.vstack([F, *X]), Y, cond


@lru_cache(2)
def cached(n, b, step):
    q = Priced(n, height(n), b, step)
    q.step = step
    return q


def attempt(B, n, a, b, unit=0.02, price=2000, step=0.00135):
    span.cache = cached
    return find(B, n, a, b, step=step, unit=unit, price=price)


if __name__ == "__main__":
    dest, n, unit, price, *pairs = sys.argv[1:]
    span.find = lambda B, n, a, b: attempt(B, n, a, b, float(unit), float(price))
    span.batch(dest, int(n), pairs)

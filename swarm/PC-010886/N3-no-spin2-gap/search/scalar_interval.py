"""Try to force a scalar in an interval even with multiple light scalars."""

from stable import *
import verify as V


class TwoPieces(Stable):
    def domain(self, g, e, f, st):
        super().domain(g, 0.5, e, st)
        left = self.scalar
        super().domain(g, f, 3.0, st)
        right = self.scalar
        self.domain_box = None
        self.scalar = SimpleNamespace(
            itp=np.vstack([left.itp, right.itp]),
            Z=self.Z,
            ids=np.r_[left.ids, len(left.itp) + right.ids],
        )


@lru_cache(2)
def pair_model(n, step):
    obj = TwoPieces(n, height(n), max(4, round(n * 0.35)), step)
    obj.step = step
    obj.gap = 3.0
    obj.price = 0
    obj.unit = 0.04
    return obj


def attempt(B, n, step=0.001):
    data = pair_model(n, step)
    v, l, y, cond, j, dt = data.solve([x / UNIT for x in B], maxit=24, threshold=1.5e-14, tol=0.0013)
    tag = "no"
    r = None
    t = time.time()
    if min(v, l) > 0:
        r = ["f", n, height(n), B, y]
        s, z, e, f = B
        tag = V.check_tile(["s", n, height(n), [s, z, UNIT // 2, e], y])
        if tag == "OK":
            tag = V.check_tile(["s", n, height(n), [s, z, f, 3 * UNIT], y])
    return tag, r, [v, l, j, round(dt, 2), round(time.time() - t, 2)]


if __name__ == "__main__":
    import bare

    bare.attempt = attempt
    dest, n, *boxes = sys.argv[1:]
    bare.batch(Path(dest), int(n), boxes)

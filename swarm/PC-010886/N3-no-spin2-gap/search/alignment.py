"""Search only. Upper bounds for spin-two measure perpendicular to the Ward ratio."""

from guarded import *
from near import record
import angle


class CheckDirection(Augment):
    def __init__(self, obj, lo, hi, bound, w, terms=0):
        super().__init__(obj, [(0, 0, 0, 0)])
        if terms:
            convert(self, terms, 1, 1)
        self.c0[:] = bound * float(4 * O.rho) ** 3 * w
        g = obj.g
        u, v, p, q = obj.box
        left = p / v
        right = q / u
        x = (
            lo + 0.5 * (hi - lo) * (1.0 - np.cos(np.pi * np.linspace(0, 1, 21)))
            if hi > lo
            else np.zeros(1) + lo
        )
        a = []
        for r in (left, right):
            cost = w * np.array([r * r, 1.0, -2 * r])
            for sector in obj.E:
                k = 1
                line = sector.lines[k]
                assert line.l == 2 and line.a == 3
                z = np.zeros((len(x), 3, self.P.shape[0]))
                hx = line.at(x)
                for j, sl in enumerate((obj.a, obj.b, obj.r)):
                    z[:, j, sl] = hx @ sector.rows[j][sector.cslices[k]]
                z[:, :, -1] = -cost[None, :] * (g.B / (g.B + x[:, None] + 3)) ** g.N
                a.append(z)
        self.extra = np.vstack(a)

    def sub(self, eids, oids):
        m, n = super().sub(eids, oids)
        return np.vstack((m, self.extra)), n

    def small(self, y):
        a, b, c = (self.extra @ y).T
        return min(super().small(y), 0.5 * np.min(a + b - np.hypot(a - b, c)))


def attempt(B, n, lo, hi, bound, step=0.001, w=1.0, verbose=False, verify=True):
    b = max(4, round(0.37 * n))
    large = n > 23
    if large:
        g = model(n, tune(n), "tip", step, 10)
    else:
        g = template(n, height(n), b, step, (1, 2))
    base = O.Exchange(g, [a / UNIT for a in B])
    ob = CheckDirection(base, lo / UNIT, hi / UNIT, bound / UNIT, w, 3 if large else 0)
    v, l, z, j, dt = corrections(ob, verbose, maxit=23, threshold=1.8e-14, zeros=2 * g.ne)
    tag = "no"
    r = None
    t = time.time()
    if min(v, l) > 0:
        q = fixed(z)
        old = fixed(g.P0) @ q[:-1] if large else q[:-1] * scale
        h = norm(np.append(old, round(w * scale) * q[-1]))
        if h[-1] >= UNIT:
            r = ["a", n, height(n), B, h[:-1], lo, hi, bound, h[-1] // UNIT]
            tag = angle.check(r) if verify else "nominal"
    return tag, r, [v, l, j, round(dt, 2), round(time.time() - t, 2)]


def run(dest, n, B, requests):
    dest.mkdir(exist_ok=True)
    os.environ["N3_GEOMETRY"] = "1"
    if n > 23:
        V.preload([("m", n, height(n))])
    for req in requests:
        lo, hi, bound = ints(*map(float, req.split(",")))
        tag, r, meta = attempt(B, n, lo, hi, bound, verbose=(n >= 25))
        print(n, B, req, tag, *meta, flush=True)
        if tag == "OK":
            record(dest, "passed", r)
        record(dest, "log", [[*B, n, lo, hi, bound], tag, meta])


if __name__ == "__main__":
    dest, n, s, t, e, f, *req = sys.argv[1:]
    run(Path(dest), int(n), ints(*map(float, (s, t, e, f))), req)

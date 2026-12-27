"""Supplementary single-correlator searches with an open forbidden spin-two interval."""

from lpcut import *
from types import SimpleNamespace
from verify import check_tile


class Gap(PrecisionCut):
    def prepare(self, U, p, eps):
        n = len(self.Z) + 1
        n0 = len(self.T)
        M = np.vstack([U[: -n - n0], U[-n + 1 :], U[-n - n0 : -n]])
        S = Sector([*self.lines, self.scalar], [M], n0)
        return S, U[-n : -n + 1]

    def domain(self, g, e, f, st):
        u = self.lines[1]
        assert u.l == 2
        y = (
            np.linspace(
                np.sqrt(max(0, g - 3)), np.sqrt(self.H - 3), round(1 + 2 * np.sqrt(self.H - 3) / st)
            )
            ** 2
        )
        z = np.r_[0, y] if g > 3 else y
        u.itp = u.at(z)
        u.ids = np.unique(np.r_[0, np.rint(np.linspace(int(g > 3), len(z) - 1, 58)).astype(int)])
        x = np.linspace(e - 1, f - 1, max(3, round(1 + 4 * (f - e) / st)), dtype=ld)
        i = np.arange(len(self.Z))
        Y = x[:, None] ** i * self.Z
        normal = np.polynomial.polynomial.polyval(x + ld(".002"), self.Z)
        assert min(normal) > 0
        self.scalar = SimpleNamespace(
            itp=np.array(Y / normal[:, None], float),
            Z=self.Z,
            ids=np.unique(
                np.rint(np.linspace(0, len(x) - 1, max(5, round((f - e) * 35)))).astype(int)
            ),
        )


@lru_cache(4)
def gapdata(n, b, step):
    return Gap(n, height(n), b, step)


def attempt(B, n, g, b=None, step=0.001, verify=True, **options):
    h = height(n)
    if b is None:
        b = max(4, round(0.35 * n))
    data = gapdata(n, b, step)
    box = [x / UNIT for x in B]
    data.domain(g / UNIT, box[2], box[3], step)
    v, l, y, cond, j, dt = data.solve(box, **options)
    t = time.time()
    tag = "no"
    rec = None
    if min(v, l) > 0:
        rec = ["s", n, h, B, y]
        if verify:
            tag = check_tile(rec, spin2=g)
        rec = ["g", n, h, B, y, g]
    return tag, rec, [v, l, j, round(dt, 3), round(time.time() - t, 3)]


def probe(n, s, t, gaps, step=0.0015, span=(0.5, 3), verify=False, verbose=False):
    box = ints(s, t, *span)
    for g in gaps:
        tag, rec, meta = attempt(
            box,
            n,
            round(g * UNIT),
            step=step,
            verify=verify,
            verbose=verbose,
            threshold=2.0e-12,
            maxit=18,
        )
        print("gap", g, n, box, tag, "%.5g %.5g %d %.2fs %.2fs" % tuple(meta), flush=True)


if __name__ == "__main__":
    n, s, t, *gaps = sys.argv[1:]
    probe(int(n), float(s), float(t), list(map(float, gaps)), verify=True)

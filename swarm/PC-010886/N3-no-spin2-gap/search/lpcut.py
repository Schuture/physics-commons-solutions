"""High-order single-correlator solver with an accurately changed basis.
The numerical search has no verification role. The endpoints are on the
checker grid and a separate check_tile call is mandatory for every record.
"""

from single import *
from math import gcd, isqrt
from accelerate import gmp
import weights as W
from domains import prep
from fractions import Fraction as Q

bits = 256
scale = 1 << bits


def fixed(A):
    return np.array([int(v * float(scale)) for v in A.flat], object).reshape(A.shape)


def real(A):
    return np.asarray(A, float) / float(scale)


def norm(A):
    M = max(abs(A))
    return [(a * 10**64 + M // 2) // M for a in A]


class Array:
    def __init__(self, A):
        self.A = gmp.prepare(np.ascontiguousarray(A), 0, 0, 1)
        self.r = A.shape[0]
        self.low = real(A)

    def dot(self, T):
        z = gmp.product(self.A, np.ascontiguousarray(T))
        return np.array(z, object).reshape(self.r, -1) // scale


def taildata(N, H, B):
    # Bernstein coefficients for one energy piece and two angular pieces
    odd = isqrt(2 << (2 * bits))
    ns = N // 2
    t = []
    for m, n in basis(N):
        U = np.array(
            [
                comb(j, N - m - 2 * n)
                * B**N
                * H ** (m + 2 * n)
                * (odd if m % 2 else scale)
                // (comb(N, N - m - 2 * n) * H ** (N - j) * (H + B) ** j)
                for j in range(N + 1)
            ],
            object,
        )
        V = np.array(
            [
                sum(
                    comb(ns - j, h) * comb(j, n - h) * q**h * (q + 1) ** (n - h) for h in range(n + 1)
                )
                * scale
                // ((1 << n) * comb(ns, n))
                for q in range(2)
                for j in range(ns + 1)
            ],
            object,
        )
        t.append((np.outer(U, V) // scale).ravel())
    return np.array(t, object).T


def moment(N, H, B, l, isolated=False):
    U, Z = prep(N, H, l, False, isolated)
    a = 1 if isolated else l + 1 if l else 3
    if isolated:
        U = W.shift(U, a)
    Z = W.shift(Z, a)
    den = np.convolve(Z, np.array([comb(N, j) * (a + B) ** (N - j) for j in range(N + 1)], object))
    p = bits + 260
    low = U[0, 0, :, 0] * (1 << p) + U[1, 0, :, 0] * isqrt(2 << (2 * p))
    X = low.T * B**N // (den[:, None] * (1 << (p - bits)))
    return X, np.array(list(map(str, den)), ld)


class PrecisionCut(Cut):
    def __init__(self, N, H, B, step=0.00055):
        self.N = N
        self.H = H
        self.B = B
        self.ids = [i for i, (m, n) in enumerate(basis(N)) if m % 2]
        F, self.den = W.transform(N)
        self.F = np.ascontiguousarray(F[self.ids].transpose(1, 0, 2))
        self.lines = [Line(N, H, B, l, False, False, step) for l in range(0, H - 1, 2)]
        V = [moment(N, H, B, l)[0] for l in range(0, H - 1, 2)]
        self.T = taildata(N, H, B)
        V.append(self.T)
        V.append(np.eye(1, len(basis(N)), dtype=int).astype(object) * scale)
        M, self.Z = self.isolated(N, H, B)
        V.append(M)
        self.X = Array(np.vstack(V))

    def isolated(self, N, H, B):
        return moment(N, H, B, 0, True)

    @lru_cache(8)
    def leg(self, p):
        q = Q(round(p * UNIT), UNIT)
        a, b = q.numerator, q.denominator
        t = np.array([a**i * b ** (self.N - i) for i in range(self.N + 1)], object)
        return (self.F @ t) * scale // (self.den * b**self.N)

    def prepare(self, U, p, eps):
        n = len(self.Z) + 1
        reg = U[:-n]
        Iso = U[-n:]
        Z = (eps[:, None] - 1) ** np.arange(len(self.Z)) * self.Z
        Z = np.array(Z / Z.sum(axis=-1, keepdims=True), float)
        low = np.vstack([Iso[0], Z @ Iso[1:]])
        return Sector(self.lines, [reg], len(self.T)), low

    def svd(self, XY):
        M = np.vstack([v for u, z in XY for v in (u.sub(u.samp)[0], z)])
        scale = 1 / np.linalg.norm(M, axis=0)
        _, s, v = np.linalg.svd(M * scale, full_matrices=False)
        P = v.T * (1 / s) * scale[:, None] * np.sqrt(len(M))
        return P, s[0] / s[-1]

    @lru_cache(32)
    def initial(self, p):
        return self.X.low @ real(self.leg(p))

    def setup(self, box, points=5):
        s, t, e, f = box
        pts = list(dict.fromkeys([s, t]))
        eps = np.linspace(e, f, max(points, round((f - e) * 200)), dtype=ld)
        initial = [self.prepare(self.initial(p), p, eps) for p in pts]
        P, cond = self.svd(initial)
        Y = fixed(P)
        XY = []
        for p in pts:
            R = Array(self.leg(p)).dot(Y)
            U = real(self.X.dot(R))
            XY.append(self.prepare(U, p, eps))
        # One additional whitening step uses well-scaled rows.
        Q, c = self.svd(XY)
        if c > 1.15:
            Y = Array(Y).dot(fixed(Q))
            for u, v in XY:
                u.post([Q])
                v[:] = v @ Q
        return [u for u, v in XY], np.vstack([v for u, v in XY]), Y, cond

    def back(self, P, bw):
        return norm(P @ fixed(bw))


def witness(g, box, **opts):
    tag = "no"
    rec = None
    v, l, y, cond, j, dt = g.solve([x / UNIT for x in box], **opts)
    t = time.time()
    if min(v, l) > 0:
        rec = ["s", g.N, g.H, box, y]
        tag = check_tile(rec)
    return tag, rec, [v, l, j, round(dt, 2), round(time.time() - t, 2)], cond


if __name__ == "__main__":
    out, n, b, s, t, end, *starts = sys.argv[1:]
    n = int(n)
    h = height(n)
    start = time.time()
    g = PrecisionCut(n, h, int(b))
    print("prepared", time.time() - start, flush=True)
    for a in starts:
        box = ints(*map(float, (s, t, a, end)))
        tag, rec, meta, cond = witness(g, box, verbose=True, threshold=1.0e-13)
        print(
            n,
            b,
            box,
            tag,
            "%.4g %.3g %d search %.2fs check %.2fs condition %.3g" % tuple(meta + [cond]),
            flush=True,
        )
        if tag == "OK":
            with open(out, "a") as f:
                print(json.dumps(rec), file=f)

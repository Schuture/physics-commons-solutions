"""High-accuracy change of basis for the mixed numerical search.

Build once per order, then reuse on a small neighborhood of the chosen
dimensions. Taylor approximations in this file never enter verify.py.
"""

from lpcut import *
import build, os
from pathlib import Path
from scipy.linalg import block_diag
from functools import cached_property

sizes.update({31: 48, 33: 51, 35: 54, 37: 57, 39: 60, 41: 63, 43: 66, 45: 69, 47: 72, 49: 75, 51: 78})


def neighborhood(region):
    if region == "core":
        s, e = Q(51815, 100000), Q(141263, 100000)
        ds, de = Q(1, 3500), Q(1, 440)
        x, dx = Q(4, 5), Q(1, 170)
    elif region == "tip":
        s, e = Q(51815, 100000), Q(141263, 100000)
        ds, de = Q(1, 12000), Q(1, 1400)
        x, dx = Q(4, 5), Q(1, 540)
    elif region == "wing":
        s, e = Q(586, 1000), Q(1618, 1000)
        ds, de = Q(1, 150), Q(1, 55)
        x, dx = Q(1065, 1000), Q(1, 18)
    elif region == "east":
        s, e = Q(59, 100), Q(163, 100)
        ds, de = Q(1, 270), Q(1, 70)
        x, dx = Q(108, 100), Q(1, 24)
    else:
        raise ValueError(region)
    return [(s, ds), (e, de), ((s + e) / 2, (ds + de) / 2), (x, dx)]


def center_matrix(n, degree, pair):
    a, b = pair
    scale = a.denominator**n * b.denominator**degree
    z = np.array(
        [
            [
                int(scale * comb(i, k) * a ** (i - k) * b**k) if k <= i else 0
                for k in range(degree + 1)
            ]
            for i in range(n + 1)
        ],
        object,
    )
    return z, scale


def project(U, B):
    cap = gmp.prepare(np.ascontiguousarray(U), 0, 0, 1)
    Z = gmp.product(cap, np.ascontiguousarray(B))
    return np.array(Z, object).reshape(len(U), B.shape[1])


def leg_series(N, degree, pair, indices=None):
    F, den = W.transform(N)
    V, c = center_matrix(N, degree, pair)
    if indices is not None:
        F = F[indices]
    w = project(F.reshape(-1, N + 1), V)
    return ((w * scale) // (c * den)).reshape(F.shape[0], F.shape[1], -1).transpose(2, 1, 0)


def mixed_moments(N, H, B, l, isolated, degree, pair):
    U, Z = prep(N, H, l, True, isolated)
    fac = 1
    if isolated:
        # D = (1+t)/2
        U = W.affine(U, 1, 1, 2)
        Z = W.affine(Z, 1, 1, 2)
        a = 2 * B + 1
        assert Z[0] == 0
    else:
        a = B + (l + 1 if l > 0 else 3)
        Z = W.shift(Z, a - B)
    if Z[0] == 0:
        fac = 25 if isolated else 5
        Z = fac * Z + np.r_[Z[1:], 0]
    den = np.convolve(Z, np.array([comb(N, i) * a ** (N - i) for i in range(N + 1)], object))
    assert min(den) > 0
    v = bits + 242
    combi = U[0] * (1 << v) + U[1] * isqrt(2 << (2 * v))
    # axis D-coefficient, parity, monomial, power of x
    mat = combi.transpose(3, 0, 1, 2)
    V, c = center_matrix(mat.shape[-1] - 1, degree, pair)
    Y = project(mat.reshape(-1, len(V)), V)
    Y = Y.reshape(*mat.shape[:3], -1)
    Y = Y * (fac * B**N) // ((c << (v - bits)) * den[:, None, None, None])
    return Y.transpose(3, 0, 1, 2), np.array(list(map(str, den)), ld)


class FastArray(Array):
    def __init__(self, A):
        self.orig = A
        self.r = A.shape[0]
        self.low = real(A)
        self.bound = np.max(np.abs(self.low), axis=0)

    @cached_property
    def A(self):
        return gmp.prepare(np.ascontiguousarray(self.orig), 0, 0, 1)

    def approx(self, B):
        b = real(B)
        vmax = self.bound @ np.max(np.abs(b), axis=1)
        if vmax < 1.0e-20:
            return None
        if vmax < 2.0e-4:
            return self.low @ b
        Z = gmp.product(self.A, np.ascontiguousarray(B))
        return np.array(Z, float).reshape(self.r, -1) / float(scale * scale)


def matrix_cache(N, B, degree, region):
    return build.work / f"local-{region}-{N}-{B}-{degree}"


def save_block(path, k, coefs, matrices, degree, log):
    labels = []
    for i, M in enumerate(matrices):
        X = FastArray(M)
        for j, V in enumerate(coefs[: degree - i + 1]):
            Y = X.approx(V)
            if Y is not None:
                labels.append((i, j))
                np.save(path / f"{k}-{i}-{j}.npy", Y)
        log(k, "x", i, "files", len(labels))
    np.save(path / f"{k}-indices.npy", np.array(labels, int))


def generate(N, B, degree, region, verbose=True):
    path = matrix_cache(N, B, degree, region)
    path.mkdir(exist_ok=True)
    if (path / "finished").exists():
        return
    started = time.time()

    def log(*x):
        if verbose:
            print("%5.1fs" % (time.time() - started), *x, flush=True)

    H = height(N)
    ps, pe, pp, px = neighborhood(region)
    rect = [float(x + z * d) for x, d in (ps, pe) for z in (-1, 1)]
    # A common reference basis for all local searches.
    g = O.Template(N, H, B=B, step=0.02, parts=(1, 2))
    ob = O.Exchange(g, rect)
    P = [ob.P[k, k] for k in g.sl]
    ids = g.odd
    sign = g.rsign.astype(object)
    np.save(path / "P.npy", ob.P)
    del ob, g
    log("white basis", rect, max(np.max(abs(k)) for k in P))

    def basis(Y, X):
        # arrays of [Taylor order, monomial, derivative label]
        A = Array(fixed(X).T)
        return [A.dot(Z.T).T for Z in Y]

    def leg(j, pos):
        return basis(leg_series(N, degree, pos, ids if j != 3 else None), P[j])

    Ce = leg(3, pp)
    Cr = basis(leg_series(N, degree, pp) * sign, P[3])
    Cq = leg(2, pp)
    log("mapped derivatives")
    V = [moment(N, H, B, j)[0] for j in range(0, H - 1, 2)]
    tailmat = taildata(N, H, B)
    V.append(tailmat)
    V.append(np.eye(1, len(sign), dtype=int).astype(object) * scale)
    M, Z = moment(N, H, B, 0, True)
    V.append(M)
    np.save(path / "Z_e.npy", Z)
    mat = np.vstack(V)
    del V
    for k, X in zip(("A", "B", "R"), (leg(0, ps), leg(1, pe), Ce)):
        save_block(path, k, X, [mat], degree, log)
    del mat, Ce, M
    # Store the two parities until forming the signed and unsigned sums.
    T = []
    for j in range(H - 1):
        X, _ = mixed_moments(N, H, B, j, False, degree, px)
        T.append(X)
        if j % 5 == 0:
            log("mixed regular", j, "of", H - 1)
    X = np.zeros((degree + 1, 2 * len(tailmat), 2, len(sign)), object)
    X[0, : len(tailmat), 0] = tailmat
    X[0, len(tailmat) :, 1] = tailmat
    T.append(X)
    M, Z = mixed_moments(N, H, B, 0, True, degree, px)
    T.append(M)
    np.save(path / "Z_s.npy", Z)
    log("mixed moments")

    def parity(t):
        for i in range(degree + 1):
            yield np.vstack([U[i, :, 0] + t * U[i, :, 1] for U in T])

    save_block(path, "Q", Cq, parity(-1), degree, log)
    save_block(path, "C", Cr, parity(1), degree, log)
    (path / "finished").write_text("generated for numerical search only\n")
    log("done")


class Geometry(Line):
    """Interpolation weights only, without a second copy of the moment data.
    The positive factor in the denominator cancels in these weights.
    """

    def __init__(self, N, H, B, l, mixed, low, step):
        import radial

        assert not low
        self.a = a = l + 1 if l else 3
        self.N = N
        self.B = B
        self.l = l
        self.mixed = mixed
        self.low = low
        Z = np.array(list(map(str, W.shift(radial.denpoly(l, H - a - 1, mixed), a))), ld)
        if Z[0] == 0:
            assert mixed and l
            Z = Z + np.r_[Z[1:] * ld(0.2), ld(0)]
        self.Z = np.convolve(Z, [(a + B) ** (N - i) * ld(comb(N, i)) / B**N for i in range(N + 1)])
        assert (self.Z > 0).all()
        d = H - a
        self.x = np.linspace(0, np.sqrt(d), round(1 + 2 * np.sqrt(d) / step)) ** 2
        self.itp = self.at(self.x)
        self.ids = np.array(
            np.rint(
                np.linspace(0, len(self.x) - 1, max(5, min(len(self.x), 2 * round(d**0.85) + 4)))
            ),
            int,
        )


class LocalTemplate:
    def __init__(self, N, B, degree, region, step=0.0007):
        H = height(N)
        path = matrix_cache(N, B, degree, region)
        if not (path / "finished").exists():
            raise ValueError("prepare first: " + str(path))
        self.N = N
        self.H = H
        self.B = B
        self.degree = degree
        self.box = neighborhood(region)
        self.P0 = np.load(path / "P.npy")
        self.odd = [i for i, (m, n) in enumerate(O.basis(N)) if m % 2]
        self.ne = n = len(self.odd)
        self.nr = r = len(O.basis(N))
        self.n = 3 * n + r
        self.sl = [slice(i * n, (i + 1) * n) for i in range(3)] + [slice(3 * n, self.n)]
        line = Geometry if os.getenv("N3_GEOMETRY") else Line
        self.ev = [line(N, H, B, l, False, False, step) for l in range(0, H - 1, 2)]
        self.od = [line(N, H, B, l, True, False, step) for l in range(H - 1)]
        self.T = O.tail(N, H, B, (1, 2))
        self.Ze = np.load(path / "Z_e.npy")
        self.Zs = np.load(path / "Z_s.npy")
        self.mats = {}
        for k in ("A", "B", "R", "Q", "C"):
            self.mats[k] = [
                (i, j, np.load(path / f"{k}-{i}-{j}.npy", mmap_mode="r"))
                for i, j in np.load(path / f"{k}-indices.npy")
            ]

    def get(self, k, x, p):
        T = self.mats[k]
        Y = np.zeros_like(np.asarray(T[0][2]))
        for i, j, M in T:
            Y += M * (x**i * p**j)
        return Y

    def data(self, s, e, combined=True):
        def interp(P, D):
            w = P * ld(D) ** np.arange(len(P))
            return np.array(w / w.sum(), float)

        we = interp(self.Ze, e - 1)
        ws = interp(self.Zs, 2 * s - 1) * (1 + 1 / (25 * (2 * s - 1)))
        u, v, w, x = [
            float((ld(p) - ld(a.numerator) / a.denominator) / (ld(b.numerator) / b.denominator))
            for p, (a, b) in zip((ld(s), ld(e), (ld(s) + ld(e)) / 2, (ld(e) - ld(s)) ** 2), self.box)
        ]
        assert max(map(abs, (u, v, w, x))) <= 1.0001
        low = np.zeros((3, self.n))
        I = np.zeros(self.n)
        Ae = []
        for i, (j, k, y) in enumerate(((0, "A", u), (1, "B", v), (3, "R", w))):
            Y = self.get(k, 0, y)
            Ae.append(Y[: -len(we) - 1])
            I[self.sl[j]] = Y[-len(we) - 1]
            low[i, self.sl[j]] = we @ Y[-len(we) :]
        sig = np.zeros(self.n)
        Odd = []
        for j, k in [(2, "Q"), (3, "C")]:
            Y = self.get(k, x, w)
            Odd.append(Y[: -len(ws)])
            sig[self.sl[j]] = ws @ Y[-len(ws) :]
        B = self.B
        if combined:
            low[0] += sig * float((4 * O.rho) ** (s - e) * ((B + ld(s)) / (B + ld(e))) ** self.N)
        return I, low, None if combined else sig, *Ae, *Odd


def compare(N, B, degree, region):
    local = LocalTemplate(N, B, degree, region, 0.02)
    original = O.Template(N, height(N), B=B, step=0.02, parts=(1, 2))
    for h in (0, 0.5, 1.0, -1.0):
        s, e = [float(c + h * w) for c, w in local.box[:2]]
        X = local.data(s, e, False)
        Y = original.data(s, e, False)
        out = []
        for j, (u, v) in enumerate(zip(X, Y)):
            P = (
                local.P0
                if j < 3
                else local.P0[local.sl[[0, 1, 3, 2, 3][j - 3]], local.sl[[0, 1, 3, 2, 3][j - 3]]]
            )
            y = v @ P
            out.append(float(np.max(abs(u - y)) / (1 + np.max(abs(u)))))
        print("compare", s, e, "max by block", out, flush=True)


if __name__ == "__main__":
    n, b, d, region = sys.argv[1:]
    t = (int(n), int(b), int(d), region)
    generate(*t)
    compare(*t)

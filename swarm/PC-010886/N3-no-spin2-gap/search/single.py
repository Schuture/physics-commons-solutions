"""Dense solver for high-order identical-pair cuts near the upper boundary."""

from precision import *
import numpy as np
from blocks import ld, basis, transform
from oracle import Line, Sector, newids, tail, mtimes, powers
from math import comb


def height(n):
    return sizes.get(n, n * 3 // 2 + 2)


class Cut:
    def __init__(self, N, H, B, parts=(1, 2), step=0.0008, extended=True):
        self.N = N
        self.H = H
        self.B = B
        self.ids = [i for i, (a, b) in enumerate(basis(N)) if a % 2]
        self.C = transform(N)[:, :, self.ids]
        self.L = Line(N, H, B, 0, False, True, step)
        self.lines = [Line(N, H, B, l, False, False, step) for l in range(0, H - 1, 2)]
        self.ext = extended
        if extended:
            for u in self.lines:
                with np.load(O.name(N, H, u.l, False, False)) as f:
                    U = f["W"]
                u.U = (U / u.Z).transpose(2, 0, 3, 1).copy()
        self.T = tail(N, H, B, parts)
        self.E = np.vstack([u.U[0, 0] for u in self.lines] + [self.T])
        self.cache = {}

    def leg(self, p):
        return mtimes(self.C, powers(ld(p), self.N + 1))

    def block(self, p):
        if p not in self.cache:
            self.cache[p] = self.E @ self.leg(p)
        return self.cache[p]

    def setup(self, box, points=5):
        s, t, e, f = box
        eps = np.linspace(e, f, max(points, round((f - e) * 200)), dtype=ld)
        D = (self.L.U[0, :, 0, :] @ powers(eps, self.L.U.shape[-1]).T).T
        D = D / D[:, 0, None] * (ld(self.B) / (self.B + eps[:, None])) ** self.N
        E0 = np.vstack([np.eye(1, self.E.shape[1], dtype=ld), D])
        pts = list(dict.fromkeys([t, s]))
        S = []
        M = []
        for p in pts:
            V = self.block(p)
            u = Sector(self.lines, [V], len(self.T))
            S.append(u)
            M.append(u.sub(u.samp)[0])
        small = np.vstack([E0 @ self.leg(p) for p in pts])
        Y = np.array(np.vstack([*M, small]), float)
        col = 1 / np.linalg.norm(Y, axis=0)
        _, sig, V = np.linalg.svd(Y * col, full_matrices=False)
        P = V.T * (1 / sig) * col[:, None] * np.sqrt(len(Y))
        for u in S:
            u.rows = [np.asarray(u.rows[0] @ P, float)]
        return S, np.asarray(small @ P, float), P, sig[0] / sig[-1]

    def solve(
        self, box, points=5, tol=0.001, maxit=25, verbose=False, cut=0.25, limit=85, threshold=2.0e-13
    ):
        t = time.time()
        S, F, P, cond = self.setup(box, points)
        sample = S[0].samp
        ne = P.shape[1]
        ids = sample
        best = -np.inf
        for j in range(maxit):
            G = np.vstack([F] + [u.sub(ids[ids // u.num == i] % u.num)[0] for i, u in enumerate(S)])
            M = np.zeros((1, 3, ne))
            M[0, :2] = G[0]
            y, val, _, it = dense.solve(M, G, tol=tol, equilibrate=True, maxit=60)
            Z = np.stack([u.vals((u.rows[0] @ y)[:, None])[:, 0] for u in S])
            lo = min(np.min(F @ y), np.min(Z))
            if verbose:
                print(
                    "  %d %d m=%.3g lo=%.3g inner=%d %.2fs"
                    % (j, len(ids), val, lo, it, time.time() - t),
                    flush=True,
                )
            if lo > best:
                best = lo
                bv = val
                bw = y
            if val < threshold or lo >= cut * val:
                break
            new = newids(Z, S[0], 0.87 * val, limit)
            ids = np.union1d(ids, new)
        return bv, best, self.back(P, bw), cond, j + 1, time.time() - t

    def back(self, P, bw):
        return P.astype(ld) @ bw


def cutattempt(g, box, **opts):
    v, lo, y, cond, j, dt = g.solve([x / UNIT for x in box], **opts)
    tag = "no"
    rec = None
    t = time.time()
    if min(lo, v) > 0:
        alpha = [int(np.rint(u)) for u in y * (ld("1e42") / max(abs(y)))]
        rec = ["s", g.N, g.H, box, alpha]
        tag = check_tile(rec)
    meta = [v, lo, j, round(dt, 2), round(time.time() - t, 2)]
    return tag, rec, meta, cond


if __name__ == "__main__":
    out, n, b, s, t, end, *starts = sys.argv[1:]
    n = int(n)
    h = height(n)
    g = Cut(n, h, float(b))
    for a in starts:
        B = ints(*map(float, (s, t, a, end)))
        tag, rec, meta, cond = cutattempt(g, B, verbose=True)
        print(
            n,
            b,
            B,
            tag,
            "%.4g %.3g %d search %.2fs check %.2fs condition %.3g" % tuple(meta + [cond]),
            flush=True,
        )
        if tag == "OK":
            with open(out, "a") as f:
                print(json.dumps(rec), file=f)

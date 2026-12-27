"""Experimental mixed-correlator numerical feasibility (no certification)."""

from blocks import *
from scipy import sparse
import clarabel
import time
from scipy.linalg import block_diag
from functools import cached_property
from itertools import product


def pv(C, x):
    return np.polynomial.polynomial.polyval(ld(x), C)


def cheb(n):
    return np.sin(np.linspace(0, np.pi / 2, n + 1)) ** 2


class Sample:
    def __init__(self, N, H, step=0.25, train="c", tail_n=9, B=3):
        self.N = N
        self.H = H
        self.B = B
        self.C = transform(N)
        self.od = [i for i, (m, n) in enumerate(basis(N)) if m % 2]
        self.ne = len(self.od)
        self.nr = len(basis(N))
        self.n = 3 * self.ne + self.nr
        self.sg = np.array([1 if m % 2 else -1 for m, n in basis(N)])
        MD = []
        LD = []
        M = []
        LE = []
        DE = []
        E = []
        for l in range(H - 1):
            start = max(l + 1, 3 if l == 0 else 2)
            if train == "c":
                D = start + (H - start) * cheb(max(4, round((H - start) ** 0.83 / step)))
            else:
                D = np.unique(
                    np.r_[
                        np.arange(start, H, step),
                        start + [step * 0.12, step * 0.45] if False else [start + step * 0.25],
                        H,
                    ]
                )
            K = H - start - 1
            if l % 2 == 0:
                F = moments(l, D, K, N, False)[0, 0]
                E.append(F)
                LE.extend([l] * len(D))
                DE.extend(D)
            G = moments(l, D, K, N, True)
            MD.extend(D)
            LD.extend([l] * len(D))
            M.append(G)
        self.E = np.vstack(E)
        self.M = np.zeros((2, H, len(MD), self.nr), dtype=ld)
        i = 0
        for G in M:
            m = G.shape[2]
            self.M[:, : G.shape[1], i : i + m] = G
            i += m
        u, v = np.meshgrid(cheb(tail_n), cheb(tail_n), indexing="ij")
        self.u = u.ravel()
        self.v = v.ravel()
        self.T = np.array(
            [(H ** (m + 2 * n)) * (self.u ** (N - m - 2 * n)) * (self.v**n) for m, n in basis(N)],
            dtype=ld,
        ).T
        self.E = np.vstack([self.E, self.T])
        self.ld = np.r_[LD].astype(int)
        self.md = np.r_[MD].astype(float)
        self.le = np.r_[LE].astype(int)
        self.de = np.r_[DE].astype(float)
        self.we = self.weight(self.de)
        self.wm = self.weight(self.md)
        self.wt = (B / (H + B * self.u)) ** N
        self.we = np.r_[self.we, self.wt]

    def weight(self, D):
        return (self.B / (D + self.B)) ** self.N

    @lru_cache(200)
    def eps(self, e):
        return moments(0, [e], self.H - 1, self.N, False)[0, 0]

    @lru_cache(200)
    def sigma(self, s):
        return moments(0, [s], self.H - 1, self.N, True)

    def data(self, s, e, coupled=True):
        n = self.ne
        N = self.N
        a = pv(self.C, s)[:, self.od]
        b = pv(self.C, e)[:, self.od]
        p = pv(self.C, (s + e) / 2)
        E0 = np.zeros((1, self.nr), dtype=ld)
        E0[0, 0] = 1
        Me = np.vstack([E0, self.eps(e), self.E])
        G = pv(np.moveaxis(self.sigma(s), 1, 0), (e - s) ** 2)
        F = pv(np.moveaxis(self.M, 1, 0), (e - s) ** 2)
        MM = np.vstack([G[0] + G[1], F[0] + F[1], self.T, self.T])
        QQ = np.vstack([G[0] - G[1], F[0] - F[1], self.T, -self.T])
        wm = np.r_[
            self.weight(s), self.wm / np.asarray(F[0, :, 0] + F[1, :, 0], float), self.wt, self.wt
        ]
        we = np.r_[1, self.weight(e), self.we]
        A = np.asarray((Me @ a) * we[:, None], float)
        B = np.asarray((Me @ b) * we[:, None], float)
        R = np.asarray((Me @ p) * we[:, None], float)
        Q = np.asarray((QQ @ p[:, self.od]) * wm[:, None], float)
        RR = np.asarray((MM @ p) * self.sg[None] * wm[:, None], float)
        m = len(A) - 1
        ev = np.zeros((m, 3, self.n))
        od = np.zeros((len(Q), self.n))
        ev[:, 0, :n] = A[1:]
        ev[:, 1, n : 2 * n] = B[1:]
        ev[:, 2, 3 * n :] = R[1:]
        od[:, 2 * n : 3 * n] = Q
        od[:, 3 * n :] = RR
        Id = np.r_[A[0], B[0], np.zeros(n), R[0]]
        if coupled:
            ev[0, 0] += od[0] * float((4 * rho) ** (s - e)) * we[1] / wm[0]
            od = od[1:]
        return Id, ev, od

    def trials(self, rect, **kwargs):
        s0, s1, e0, e1 = rect
        f = [self.data(s, e, **kwargs) for s, e in dict.fromkeys(product((s0, s1), (e0, e1)))]
        return tuple(np.concatenate([np.atleast_2d(z) for z in g], axis=0) for g in zip(*f))

    def condition(self, Id, ev, od, mode=1):
        F = np.vstack([Id, ev.reshape(-1, self.n), od])
        n = self.ne
        if mode:

            def calc(f):
                u, s, v = np.linalg.svd(f, full_matrices=False)
                return v.T * (1 / s)

            P = block_diag(
                *[
                    calc(F[:, sl])
                    for sl in (slice(0, n), slice(n, 2 * n), slice(2 * n, 3 * n), slice(3 * n, None))
                ]
            )
        else:
            P = np.diag(1 / np.linalg.norm(F, axis=0))
        return P


def solve(Id, ev, od, P=None, balance=0, verbose=False, tol=1.0e-9, maxit=100, scale=1e4):
    n = ev.shape[-1]
    if P is None:
        P = np.eye(n)
    Id = Id @ P
    ev = ev @ P
    od = od @ P
    if balance:
        Id /= np.linalg.norm(Id, axis=-1, keepdims=True) ** balance
        od /= np.linalg.norm(od, axis=-1, keepdims=True) ** balance
        ev /= np.linalg.norm(ev, axis=(1, 2), keepdims=True) ** balance
    F = np.vstack([Id, od])
    G = np.empty_like(ev)
    G[:, 0] = ev[:, 0] + ev[:, 1]
    G[:, 1] = ev[:, 0] - ev[:, 1]
    G[:, 2] = ev[:, 2]
    H = np.vstack([F, G.reshape(-1, n)])
    margin = np.r_[np.ones(len(F)), np.tile([2.0, 0, 0], len(ev))]
    cones = [clarabel.NonnegativeConeT(len(F))] + [
        clarabel.SecondOrderConeT(3) for _ in range(len(ev))
    ]
    opts = clarabel.DefaultSettings()
    opts.verbose = verbose
    opts.tol_gap_abs = opts.tol_gap_rel = opts.tol_feas = tol
    opts.max_iter = maxit
    opts.max_threads = 1
    solver = clarabel.DefaultSolver(
        sparse.diags(np.r_[np.ones(n), 0.0], format="csc"),
        np.r_[np.zeros(n), -scale],
        sparse.csc_matrix(np.c_[-H, margin]),
        np.zeros(len(H)),
        cones,
        opts,
    )
    ans = solver.solve()
    y = np.array(ans.x[:-1])
    size = np.linalg.norm(y)
    if size != 0:
        y /= size
    t = np.min(F @ y)
    z = G @ y
    t2 = np.min((z[:, 0] - np.linalg.norm(z[:, 1:], axis=1)) / 2)
    return min(t, t2), size / scale, ans.status, ans.iterations, P @ y


def run():
    import sys

    N = int(sys.argv[1]) if len(sys.argv) > 1 else 9
    H = int(sys.argv[2]) if len(sys.argv) > 2 else 17
    t = time.time()
    g = Sample(N, H)
    print("built", N, H, time.time() - t, flush=True)
    for s, e in [
        (0.51815, 1.41263),
        (0.51, 1.1),
        (0.535, 1.07),
        (0.54, 1.48),
        (0.505, 1.2),
        (0.515, 1.388),
        (0.54, 1.55),
        (0.53, 1.47),
        (0.525, 1.4),
    ]:
        t = time.time()
        f = g.trials((s, s, e, e))
        P = g.condition(*f)
        t2 = time.time()
        r = solve(*f, P, balance=1, tol=1e-11)
        print(
            s,
            e,
            *r[:-1],
            "norm %.3g time %.2g %.2g" % (np.max(abs(r[-1])), t2 - t, time.time() - t2),
            flush=True,
        )


if __name__ == "__main__":
    run()

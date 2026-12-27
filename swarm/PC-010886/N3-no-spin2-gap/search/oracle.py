"""Exchange method for the mixed-island search. Floating point, no proof role."""

from blocks import ld, root2, rho, basis, transform
from build import name, make
from functools import lru_cache
from math import comb
from itertools import product
import numpy as np
from scipy import sparse
from scipy.linalg import block_diag
import clarabel
import sys, time


def interval_matrix(d, a, b):
    # coefficient j of (1-t)^(d-i) t^i times binomial(d,i) -> blossom on [a,b]
    T = np.zeros((d + 1, d + 1))
    for j in range(d + 1):
        # value of z^i on (d-j) copies of a and j copies of b
        v = np.convolve(
            [comb(d - j, h) * a**h for h in range(d - j + 1)],
            [comb(j, h) * b**h for h in range(j + 1)],
        )
        T[j] = v / np.array([comb(d, i) for i in range(d + 1)])
    return T


def tail(N, H, B, parts):
    ns = N // 2
    a, b = parts
    if a > 0:
        U = np.vstack([interval_matrix(N, i / a, (i + 1) / a) for i in range(a)])
        V = np.vstack([interval_matrix(ns, j / b, (j + 1) / b) for j in range(b)])
    else:
        U = (np.sin(np.linspace(0, np.pi / 2, 1 - a)) ** 2)[:, None] ** np.arange(N + 1)
        V = (np.sin(np.linspace(0, np.pi / 2, 1 - b)) ** 2)[:, None] ** np.arange(ns + 1)
    den = U @ np.array([comb(N, i) * (B / H) ** i for i in range(N + 1)])
    return np.array(
        [
            B**N * H ** (m + 2 * n - N) * ((U[:, N - m - 2 * n] / den)[:, None] * V[:, n]).ravel()
            for m, n in basis(N)
        ],
        float,
    ).T


def powers(x, n):
    return np.asarray(x)[..., None] ** np.arange(n)


def mtimes(A, p):
    return np.einsum("ijkk->ij", A) if False else np.tensordot(np.asarray(p), A, axes=(-1, 0))


class Line:
    def __init__(self, N, H, B, l, mixed, low, step):
        args = N, H, l, mixed, low
        f = name(*args)
        if not f.exists():
            make(args)
        with np.load(f) as f:
            U = f["W"]
            Z = f["Z"]
        self.a = a = 0 if low else max(l + 1, 2 if l else 3)
        self.l = l
        self.mixed = mixed
        self.low = low
        self.B = B
        self.N = N
        if low:
            self.Z = Z
            self.U = U
        else:
            if Z[0] == 0:
                assert mixed and l
                Z = Z + np.r_[Z[1:] * ld(0.2), ld(0)]
            self.Z = np.convolve(
                Z, [(a + B) ** (N - i) * ld(comb(N, i)) / B**N for i in range(N + 1)]
            )
            assert (self.Z > 0).all()
            self.U = np.asarray(U / self.Z, float).transpose(2, 0, 3, 1).copy()
            d = H - a
            # continuous D sampling
            z = np.r_[np.linspace(0, np.sqrt(d), round(1 + 2 * np.sqrt(d) / step)) ** 2]
            self.x = z
            self.itp = self.at(z)
            self.ids = np.array(
                np.rint(np.linspace(0, len(z) - 1, max(5, min(len(z), 2 * round(d**0.85) + 4)))), int
            )

    def at(self, z):
        t = powers(z, len(self.Z)) * self.Z
        return np.array(t / t.sum(axis=-1, keepdims=True), float)

    @lru_cache(128)
    def iso(self, D):
        h = ld(D) ** np.arange(self.U.shape[-1])
        return (self.U @ h) / (self.Z @ h[: len(self.Z)]) * (self.B / (self.B + D)) ** self.N

    def point(self, D, x):
        v = self.iso(D)
        return np.asarray(v @ (ld(x) ** np.arange(v.shape[2])), ld)


class Template:
    def __init__(self, N=13, H=21, B=6.0, parts=(1, 2), step=0.03):
        self.N = N
        self.H = H
        self.B = B
        self.parts = parts
        self.step = step
        self.C = transform(N)
        self.odd = [i for i, (m, n) in enumerate(basis(N)) if m % 2]
        self.rsign = np.array([1 if m % 2 else -1 for m, n in basis(N)])
        self.ne = n = len(self.odd)
        self.nr = r = len(self.rsign)
        self.n = 3 * n + r
        self.sl = [slice(i * n, (i + 1) * n) for i in range(3)] + [slice(3 * n, self.n)]
        self.A = Line(N, H, B, 0, False, True, step)
        self.S = Line(N, H, B, 0, True, True, step)
        self.ev = [Line(N, H, B, l, False, False, step) for l in range(0, H - 1, 2)]
        self.od = [Line(N, H, B, l, True, False, step) for l in range(H - 1)]
        self.T = tail(N, H, B, parts)
        self.E = np.vstack([u.U[0, 0] for u in self.ev])
        self.M = np.zeros((H, 2, sum(len(u.Z) for u in self.od), r))
        start = 0
        for u in self.od:
            self.M[: len(u.U), :, start : start + len(u.Z)] = u.U
            start += len(u.Z)

    @lru_cache(400)
    def leg(self, p):
        v = mtimes(self.C, powers(ld(p), self.N + 1))
        return v

    def data(self, s, e, combined=True):
        B, N, n, r = self.B, self.N, self.ne, self.nr
        x = (e - s) ** 2
        p = (s + e) / 2
        a = self.leg(s)[:, self.odd]
        b = self.leg(e)[:, self.odd]
        c = self.leg(p)
        ak, bk, ck = [np.asarray(v, float) for v in (a, b, c)]
        M = mtimes(self.M, powers(x, self.H))
        E0 = self.A.point(e, 0)[0]
        S0 = self.S.point(s, x)
        I = np.r_[a[0], b[0], np.zeros(n), c[0]]
        E = np.vstack([self.E, self.T])
        Sum = np.vstack([M[0] + M[1], self.T, self.T])
        Alt = np.vstack([M[0] - M[1], self.T, -self.T])
        Epsi = [E0 @ a, E0 @ b, E0 @ c]
        Sigs = [(S0[0] - S0[1]) @ c[:, self.odd], (S0[0] + S0[1]) @ c * self.rsign]
        Sig = np.array(np.concatenate([np.zeros(2 * n), *Sigs]), float)
        eps = np.zeros((3, self.n))
        for i, j in enumerate([0, 1, 3]):
            eps[i, self.sl[j]] = Epsi[i]
        if combined:
            eps[0] += Sig * float((4 * rho) ** (s - e)) * ((B + s) / (B + e)) ** N
        A = E @ ak
        B1 = E @ bk
        R = E @ ck
        Q = Alt @ ck[:, self.odd]
        Ru = Sum @ ck * self.rsign
        return np.asarray(I, float), eps, None if combined else Sig, A, B1, R, Q, Ru


class Sector:
    """Scalar rows and PSD rows parameterized linearly by interpolation weights."""

    def __init__(self, lines, rows, ntail):
        self.rows = rows
        self.lines = lines
        self.ntail = ntail
        self.dslices = []
        self.cslices = []
        m = n = 0
        for u in lines:
            self.dslices.append(slice(m, m + len(u.itp)))
            m += len(u.itp)
            self.cslices.append(slice(n, n + len(u.Z)))
            n += len(u.Z)
        self.nl = m
        self.nc = n
        self.num = m + ntail
        self.cnum = n + ntail
        self.grp = np.r_[
            np.concatenate([np.full(len(u.itp), i, dtype=int) for i, u in enumerate(lines)]),
            np.full(ntail, len(lines), int),
        ]
        self.samp = np.r_[
            np.concatenate([d.start + u.ids for d, u in zip(self.dslices, lines)]),
            np.arange(m, m + ntail),
        ]

    def sub(self, ids):
        sel = self.grp[ids]
        F = [np.empty((len(ids), x.shape[-1])) for x in self.rows]
        for i in np.unique(sel):
            k = np.flatnonzero(sel == i)
            if i == len(self.lines):
                for f, x in zip(F, self.rows):
                    f[k] = x[ids[k] - self.nl + self.nc]
            else:
                u = self.lines[i]
                T = u.itp[ids[k] - self.dslices[i].start]
                for f, x in zip(F, self.rows):
                    f[k] = T @ x[self.cslices[i]]
        return F

    def vals(self, z):
        F = np.empty((self.num, z.shape[1]))
        for c, d, u in zip(self.cslices, self.dslices, self.lines):
            F[d] = u.itp @ z[c]
        F[self.nl :] = z[self.nc :]
        return F

    def post(self, P):
        self.rows = [u @ v for u, v in zip(self.rows, P)]


class Exchange:
    def __init__(self, g, box, combined=True, pscale=1, mid=0, pre=True):
        s0, s1, e0, e1 = box
        self.box = box
        self.g = g
        self.a, self.b, self.q, self.r = g.sl
        self.I = []
        self.sigma = []
        self.eps = []
        self.E = []
        self.O = []
        self.corners = []
        t = len(g.T)
        pts = list(dict.fromkeys(product([s0, s1], [e0, e1])))
        if mid >= 1:
            pts.append(((s0 + s1) / 2, (e0 + e1) / 2))
        if mid >= 2:
            pts = list(product([s0, (s0 + s1) / 2, s1], [e0, (e0 + e1) / 2, e1]))
        self.samples = pts
        for s, e in pts:
            I, eps, sig, A, B, R, Q, W = g.data(s, e, combined)
            self.I.append(I)
            self.eps.append(eps)
            if sig is not None:
                self.sigma.append(sig)
            self.E.append(Sector(g.ev, [A, B, R], t))
            self.O.append(Sector(g.od, [Q, W], 2 * t))
        self.I = np.vstack(self.I)
        self.eps = np.stack(self.eps)
        self.sigma = np.array(self.sigma).reshape(-1, g.n)
        if pre:
            self.precond(pscale)

    def precond(self, pscale):
        # QR-related scaling in each equation block.
        blocks = [
            [self.I[:, sl], self.eps[:, :, sl].reshape(-1, sl.stop - sl.start), self.sigma[:, sl]]
            for sl in self.g.sl
        ]
        for u, v in zip(self.E, self.O):
            A, B, R = u.sub(u.samp)
            Q, W = v.sub(v.samp)
            blocks[0].append(A)
            blocks[1].append(B)
            blocks[2].append(Q)
            blocks[3].extend([R, W])
        P = []
        for i, units in enumerate(blocks):
            M = np.vstack(units)
            scale = 1 / np.linalg.norm(M, axis=0)
            _, s, v = np.linalg.svd(M * scale, full_matrices=False)
            T = v.T * (1 / s) * scale[:, None] * np.sqrt(len(M))
            P.append(T)
        P[1] *= pscale**2
        P[2] *= pscale
        P[3] *= pscale
        self.P = block_diag(*P)
        self.I = self.I @ self.P
        self.eps = self.eps @ self.P
        self.sigma = self.sigma @ self.P
        for u, v in zip(self.E, self.O):
            u.post([P[0], P[1], P[3]])
            v.post([P[2], P[3]])
        # normalizations of each compact block to tame outliers

    def eval(self, y):
        ea = []
        oa = []
        for u, v in zip(self.E, self.O):
            a, b, r = u.rows
            z = u.vals(np.column_stack([a @ y[self.a], b @ y[self.b], r @ y[self.r]]))
            ea.append((z[:, 0] + z[:, 1] - np.hypot(z[:, 0] - z[:, 1], z[:, 2])) * 0.5)
            q, r = v.rows
            oa.append(v.vals((q @ y[self.q] + r @ y[self.r])[:, None])[:, 0])
        return np.stack(ea), np.stack(oa)

    def small(self, y):
        r = self.eps @ y
        return min(
            (self.I @ y).min(),
            (self.sigma @ y).min(initial=1.0e30),
            ((r[:, 0] + r[:, 1] - np.hypot(r[:, 0] - r[:, 1], r[:, 2])) * 0.5).min(),
        )

    def sub(self, eids, oids):
        ev = np.zeros((len(eids), 3, self.g.n))
        od = np.zeros((len(oids), self.g.n))
        for i, (u, v) in enumerate(zip(self.E, self.O)):
            ids = eids[eids // u.num == i] % u.num
            if len(ids):
                A, B, R = u.sub(ids)
                k = eids // u.num == i
                ev[k, 0, self.a] = A
                ev[k, 1, self.b] = B
                ev[k, 2, self.r] = R
            ids = oids[oids // v.num == i] % v.num
            if len(ids):
                Q, W = v.sub(ids)
                k = oids // v.num == i
                od[k, self.q] = Q
                od[k, self.r] = W
        return np.concatenate([self.eps, ev]), np.vstack([self.I, self.sigma, od])


def newids(val, S, thresh, limit):
    ids = np.zeros_like(val, dtype=bool)
    ids[:, S.nl :] = True
    for d in S.dslices:
        z = val[:, d]
        k = ids[:, d]
        k[:] = True
        k[:, :-1] &= z[:, :-1] <= z[:, 1:]
        k[:, 1:] &= z[:, 1:] <= z[:, :-1]
    ind = np.flatnonzero(ids & (val < thresh))
    z = val.ravel()[ind]
    if len(ind) > limit:
        ind = ind[np.argpartition(z, limit)[:limit]]
    return ind


def qp(ev, od, scale=1e3, tol=1e-9, verbose=False, method=0):
    n = ev.shape[-1]
    G = np.empty_like(ev)
    G[:, 0] = ev[:, 0] + ev[:, 1]
    G[:, 1] = ev[:, 0] - ev[:, 1]
    G[:, 2] = ev[:, 2]
    H = np.vstack([od, G.reshape(-1, n)])
    margin = np.r_[np.ones(len(od)), np.tile([2.0, 0, 0], len(ev))]
    cones = [clarabel.NonnegativeConeT(len(od))] + [
        clarabel.SecondOrderConeT(3) for _ in range(len(ev))
    ]
    opts = clarabel.DefaultSettings()
    opts.verbose = verbose
    opts.tol_gap_abs = opts.tol_gap_rel = opts.tol_feas = tol
    opts.max_iter = 100
    opts.max_threads = 1
    if method == 0:
        D = sparse.diags(np.r_[np.ones(n), 0.0], format="csc")
        q = np.r_[np.zeros(n), -scale]
        A = sparse.csc_matrix(np.c_[-H, margin])
        b = np.zeros(len(H))
    elif method == 1:
        D = sparse.csc_matrix((n + 1, n + 1))
        q = np.r_[np.zeros(n), -1.0]
        A = sparse.csc_matrix(
            np.vstack([np.c_[-H, margin], np.zeros(n + 1), np.c_[-np.eye(n), np.zeros(n)]])
        )
        b = np.r_[np.zeros(len(H)), 1.0, np.zeros(n)]
        cones.append(clarabel.SecondOrderConeT(n + 1))
    elif method == 2:
        D = sparse.diags(np.ones(n), format="csc")
        q = np.zeros(n)
        A = sparse.csc_matrix(-H)
        b = -margin / scale
    solver = clarabel.DefaultSolver(D, q, A, b, cones, opts)
    ans = solver.solve()
    y = np.array(ans.x[:n])
    size = np.linalg.norm(y)
    if size:
        y /= size
    z = G @ y
    val = min(np.min(od @ y), np.min(z[:, 0] - np.hypot(z[:, 1], z[:, 2])) * 0.5)
    return y, val, ans.status, ans.iterations


def search(
    obj, verbose=False, maxit=50, threshold=1.0e-8, method=0, scale=1e4, tol=1.0e-10, cut=0.55, keep=5
):
    u, v = obj.E[0], obj.O[0]
    eids = u.samp
    oids = v.samp
    # sparse start on first corner
    t0 = time.time()
    for j in range(maxit):
        t = time.time()
        ev, od = obj.sub(eids, oids)
        y, val, status, it = qp(ev, od, scale=scale, tol=tol, method=method)
        ge, go = obj.eval(y)
        lo = min(ge.min(), go.min())
        if verbose:
            print(
                "%2d %4d/%4d %.3g -> %.3g %.3g %s(%d) %.3f"
                % (j, len(eids), len(oids), val, ge.min(), go.min(), status, it, time.time() - t),
                flush=True,
            )
        if val < threshold or lo > val * cut:
            break
        ni = newids(ge, u, val * 0.90, 50)
        oi = newids(go, v, val * 0.90, 80)
        eids = np.union1d(eids[ge.ravel()[eids] < val * keep], ni)
        oids = np.union1d(oids[go.ravel()[oids] < val * keep], oi)
    return val, lo, obj.P @ y, j + 1, time.time() - t0


def run():
    import argparse

    p = argparse.ArgumentParser()
    p.add_argument("N", type=int)
    p.add_argument("H", type=int)
    p.add_argument("rect", type=float, nargs=4)
    p.add_argument("--B", type=float, default=6.0)
    p.add_argument("--pscale", type=float, default=1)
    p.add_argument("--parts", nargs=2, type=int, default=[1, 2])
    p.add_argument("--method", type=int, default=0)
    p.add_argument("--scale", type=float, default=1.0e4)
    p.add_argument("--step", type=float, default=0.03)
    p.add_argument("--keep", type=float, default=5)
    p.add_argument("--tol", type=float, default=1e-10)
    p.add_argument("--thr", type=float, default=1e-8)
    p.add_argument("--no-combine", action="store_true")
    p.add_argument("--mid", type=int, default=0)
    a = p.parse_args()
    t = time.time()
    g = Template(a.N, a.H, a.B, a.parts, a.step)
    print("build", time.time() - t, flush=True)
    t = time.time()
    o = Exchange(g, a.rect, not a.no_combine, pscale=a.pscale, mid=a.mid)
    print("prep", time.time() - t, flush=True)
    v, l, y, j, dt = search(
        o, True, method=a.method, scale=a.scale, tol=a.tol, threshold=a.thr, keep=a.keep
    )
    print("margin", v, l, "alpha", np.max(abs(y)), j, dt, flush=True)


if __name__ == "__main__":
    run()

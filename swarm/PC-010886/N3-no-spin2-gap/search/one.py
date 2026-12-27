"""Coarse single-correlator tests, or production trial strips."""

from oracle import *
from scipy.optimize import linprog


class One:
    def __init__(self, N, H, B=6, parts=(1, 2), step=0.005):
        self.N = N
        self.H = H
        self.B = B
        self.T = tail(N, H, B, parts)
        self.odd = [i for i, (m, b) in enumerate(basis(N)) if m % 2]
        self.ne = len(self.odd)
        self.C = transform(N)[:, :, self.odd]
        self.L = Line(N, H, B, 0, False, True, step)
        self.Ls = [Line(N, H, B, l, False, False, step) for l in range(0, H - 1, 2)]
        self.E = np.vstack([u.itp @ u.U[0, 0] for u in self.Ls] + [self.T])

    def solve(self, rect, mid=0):
        s, t, e, f = rect
        eps = np.linspace(e, f, max(4, round((f - e) * 400)))
        D = (self.L.U[0, :, 0, :] @ powers(eps.astype(ld), self.L.U.shape[-1]).T).T
        D = D / D[:, 0, None] * (self.B / (self.B + eps[:, None])) ** self.N
        E = np.vstack([np.eye(1, len(basis(self.N))), D, self.E])
        W = np.array([mtimes(self.C, powers(ld(p), self.N + 1)) for p in np.linspace(s, t, mid + 2)])
        Z = np.vstack([np.asarray(E, float) @ np.asarray(w, float) for w in W])
        col = 1 / np.linalg.norm(Z, axis=0)
        u, svals, v = np.linalg.svd(Z * col, full_matrices=False)
        P = v.T * (1 / svals) * col[:, None] * np.sqrt(len(Z))
        X = Z @ P
        X /= np.linalg.norm(X, axis=1, keepdims=True)
        ids = np.unique(np.r_[np.arange(0, len(X), max(1, len(X) // 500)), 0, len(E), len(X) - 1])
        val = 0
        for j in range(50):
            res = linprog(
                np.r_[np.zeros(self.ne), -1.0],
                np.c_[-X[ids], np.ones(len(ids))],
                np.zeros(len(ids)),
                bounds=(-1, 1),
                method="highs",
                options={
                    "dual_feasibility_tolerance": 1.0e-9,
                    "primal_feasibility_tolerance": 1.0e-9,
                    "threads": 1,
                },
            )
            if res.x is None:
                return 0, None
            obj = res.x[-1]
            if obj < 1.0e-10:
                return 0, None
            y = res.x[:-1]
            z = X @ y
            val = z.min()
            if val >= 0.6 * obj:
                break
            cuts = ((z < np.roll(z, 1)) & (z <= np.roll(z, -1))) & (z < 0.96 * obj)
            ids = np.union1d(ids, np.flatnonzero(cuts))
        return val, P @ y


if __name__ == "__main__":
    import warnings

    warnings.filterwarnings("ignore", "Unrecognized options")
    N, H = map(int, sys.argv[1:3])
    g = One(N, H)
    for s, t in [
        (0.5, 0.55),
        (0.5, 0.57),
        (0.5, 0.6),
        (0.5, 0.54),
        (0.5, 0.52),
        (0.52, 0.54),
        (0.54, 0.55),
        (0.54, 0.57),
        (0.55, 0.6),
        (0.6, 0.7),
    ]:
        a = []
        for e, f in [
            (0.5, 0.75),
            (0.5, 0.84),
            (0.5, 0.9),
            (0.5, 0.95),
            (0.5, 0.98),
            (1.5, 3),
            (1.55, 3),
            (1.6, 3),
            (1.65, 3),
            (1.8, 3),
            (2.0, 3),
        ]:
            val, y = g.solve([s, t, e, f])
            if val > 0:
                a.append((e if f == 3 else f, "%.1g" % val))
        print(N, s, t, a, flush=True)

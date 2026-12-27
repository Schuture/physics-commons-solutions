"""Heuristic auxiliary inequality separation, for OPE coefficients or a ratio sector.
I + (4 rho*)^e (A lambda^2 + B eta^2 + C lambda eta) < 0
is enforced by adding a nonnegative variable to the dual cone.
"""

from deep import *
from scipy.linalg import block_diag
import numpy as np


class Augment:
    def __init__(self, obj, rows):
        self.obj = obj
        self.E = obj.E
        self.O = obj.O
        self.P = block_diag(obj.P, np.eye(len(rows)))
        self.rows = np.asarray(rows, dtype=float)
        self.c0 = (
            -self.rows[:, 0] * np.array([float(4 * O.rho) ** e for s, e in obj.samples])[:, None]
        )
        self.mat = -self.rows[:, 1:].T
        g = obj.g
        self.light = np.array([(g.B / (g.B + e)) ** g.N * self.mat for s, e in obj.samples])
        self.k = len(rows)

    def sub(self, eids, oids):
        M, X = self.obj.sub(eids, oids)
        t = self.k
        A = np.zeros((len(M), 3, t))
        A[: len(self.light)] = self.light
        L = np.zeros((len(X) + t, t))
        L[: len(self.obj.samples)] = self.c0
        L[len(X) :] = np.eye(t)
        return np.concatenate([M, A], axis=2), np.hstack(
            [np.vstack([X, np.zeros((t, X.shape[1]))]), L]
        )

    def eval(self, y):
        return self.obj.eval(y[: -self.k])

    def small(self, y):
        x = y[: -self.k]
        z = y[-self.k :]
        M = self.obj.eps @ x + self.light @ z
        return min(
            z.min(),
            (self.obj.I @ x + self.c0 @ z).min(),
            0.5 * np.min(M[:, 0] + M[:, 1] - np.hypot(M[:, 0] - M[:, 1], M[:, 2])),
        )


def forms(kind, a, b=0):
    if kind == "rl":
        return [0, a, 0, -1]
    if kind == "rh":
        return [0, -a, 0, 1]
    if kind == "xl":
        return [a, -1, 0, 0]
    if kind == "xh":
        return [-a, 1, 0, 0]
    if kind == "yl":
        return [a, 0, -1, 0]
    if kind == "yh":
        return [-a, 0, 1, 0]
    if kind == "in":
        return [0, -a * b, -1, a + b]
    if kind == "out":
        return [0, a * b, 1, -a - b]
    if kind == "pq":
        return [a, 0, 0, -1]
    raise KeyError(kind)


def inequalities(
    rect,
    n,
    rows,
    warm=4,
    weight=0.5,
    bscale=None,
    verbose=False,
    tol=0.002,
    step=0.0015,
    maxit=18,
    parts=(1, 2),
    keep=0,
    mid=0,
    threshold=1.0e-10,
):
    if bscale is None:
        bscale = max(4, n * 0.35 + 0.35)
    g = template(n, sizes[n], bscale, step, parts)
    ob = Augment(O.Exchange(g, rect, mid=mid), rows)
    return exchange(
        ob,
        verbose,
        warm=warm,
        weight=weight,
        keep=keep,
        tol=tol,
        maxit=maxit,
        cut=0.22,
        threshold=threshold,
    )


def probe():
    n = int(sys.argv[1])
    rect = list(map(float, sys.argv[2:6]))
    for x in sys.argv[6:]:
        y = x.split(",")
        row = forms(y[0], *map(float, y[1:]))
        v, l, z, j, t = inequalities(rect, n, [row], verbose=False)
        print(
            n,
            x,
            "%.5g %.5g %d %.3fs, weight/size %.4g" % (v, l, j, t, z[-1] / max(abs(z))),
            flush=True,
        )


if __name__ == "__main__":
    probe()

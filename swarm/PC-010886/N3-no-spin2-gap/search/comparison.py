"""LP exploration for the diagonal contact inequality. Numerical only."""

import numpy as np
from scipy.optimize import linprog


def find(d, n, target):
    j = np.arange(n + 1)
    t = np.geomspace(1.0e-6, 1.0e3, 14000)
    x = t / (1.0 + t)
    v = 1.0 / np.sqrt(1.0 + t)
    r = np.sqrt(x) * v
    z = ((2.0 - r) / (2.0 + r))[:, None] ** j
    b = 2 * np.arctan(0.5 * np.sqrt(t * (1.0 + t)))
    w = np.cos(b[:, None] * j)
    price = 16 * x * x / (v * (1.0 + v) ** 4)
    M = (z - w * (v ** (-1.0 - 7.0 / d))[:, None]) / t[:, None]
    rhs = -price / t
    # k real on the segment and minimized at r=0
    M = np.vstack((M, (z - 1.0 + r[:, None] * j) / t[:, None], 0.5 * j * j - 0.625, -((-1.0) ** j)))
    rhs = np.r_[rhs, np.zeros(len(z)), 0, 1.0e-4]
    scale = np.maximum(1.0, np.abs(M).max(1))
    c = linprog(
        -np.ones(n + 1),
        -M / scale[:, None],
        -rhs / scale,
        A_eq=[j],
        b_eq=[0],
        bounds=(None, None),
        options={"threads": 1},
    )
    if not c.success:
        raise RuntimeError(c.message)
    N = 10**8
    p = np.rint(c.x * N * target / (-c.fun)).astype(int)
    p[1] -= p @ j
    p[0] += int(round(N * target)) - p.sum()
    print("Root denominator", d, "exploratory value", -c.fun)
    print("Witness scaled by", N, p.tolist())
    print("Moment checks", p.sum(), p @ j, p @ (j * j), p @ ((-1) ** j))


if __name__ == "__main__":
    find(6, 12, 0.5)
    find(5, 12, 0.4)

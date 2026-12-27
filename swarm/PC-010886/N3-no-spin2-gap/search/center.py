"""Sampling and trial coefficients for the third-order estimates of LIMIT §F.
The final weights were selected by hand near numerical solutions.
Use mass.py to verify their strict inequalities independently.
"""

from pathlib import Path
import numpy as np, math
from scipy.optimize import linprog
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import radial

k = 2
t = radial.coefficients(0, k, False)


def vals(E, j, s):
    x = math.sqrt(2) * E
    a = x - 2 * s
    b = -s - x / 4
    J = j * (j + 1)
    o = a**3 / 6 + b * a - 2 * s / 3 + 7 * x / 24
    m = (b + J / 2) * a - 2 * s + 7 * x / 8 - J / 2
    return np.stack([a, o, m], axis=-1)


def system(s):
    d = np.linspace(0.5000001, 6, 1200)
    H = vals(d, 0, s)
    W = 1
    for n in range(2, k + 1, 2):
        den = np.polynomial.polynomial.polyval(d, np.asarray(radial.denpoly(0, n, False), float))
        for j, (P, Q) in t[n].items():
            a = np.polynomial.polynomial.polyval(d, np.asarray(P[0], float)) / (Q * den)
            w = a * (3 - 2 * np.sqrt(2)) ** n
            H += vals(d + n, j, s) * w[:, None]
            W = W + w
    E = np.geomspace(4.5, 1.0e4, 1000)
    y = np.vstack(
        [H / W[:, None], vals(E, 0, s), vals(np.geomspace(3, 4.5, 301), 2, s), vals(E, E - 0.5, s)]
    )
    return y, vals(0, 0, s)


def solve(s, t):
    v = [system(x) for x in np.linspace(s, t, 5)]
    A = np.concatenate([np.column_stack([X, np.zeros(len(X))]) for X, _ in v])
    B = np.array([np.r_[x, 1.0] for _, x in v])
    y = np.vstack([A, B])
    r = np.amax(np.abs(y), axis=1)
    w = np.r_[np.ones(len(A)), np.zeros(len(B))]
    res = linprog(
        [0.0, 0.0, 0.0, 1.0],
        -y / r[:, None],
        -w / r,
        bounds=[(None, None)] * 4,
        options={"threads": 1},
    )
    print(s, t, res.x if res.success else res.message[:12])


if __name__ == "__main__":
    from mass import CLAIMS

    for h, weights, target, mass in CLAIMS:
        solve(0.5, float(h))
        V = np.array(weights) / target
        G = [system(x) for x in np.linspace(0.5, float(h), 41)]
        print(
            "candidate",
            weights,
            target,
            mass,
            "least response",
            min((A @ V).min() for A, _ in G),
            "identity bound",
            1 - min(I @ V for _, I in G),
        )

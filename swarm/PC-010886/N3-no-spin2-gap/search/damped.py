"""Numerical exploration of a symmetric Barnes ansatz. No certification."""

import math
from crossed_family import *
from scipy.special import loggamma, gamma
from functools import lru_cache


# For g(A)=Gamma(A)Gamma(A-nu)Gamma(A+d)/Gamma(A+d+p)
def residue(s, d, p, N, branch):
    nu = s - 0.5
    base = [nu, 0.0, -d]
    p0 = base[branch]
    a = 1
    for j, b in enumerate(base):
        if j != branch:
            a *= gamma(p0 - b)
    a /= gamma(p0 + d + p)
    yield p0, a
    for m in range(1, N + 1):
        u = p0 - m
        a *= (u + d + p) / math.prod(u - b for b in base)
        yield u, a


@lru_cache(None)
def conversion(N, h):
    h = Q(h)
    W = np.zeros((N + 1, N + 1, N + 1, 2 * N + 1))
    for m in range(N + 1):
        T = h + m
        for k in range(2 * (N - m) + 1):
            for i in range(k + 1):
                r = 2 * m + k + 2 * i
                for n in range(2 * N - r + 1):
                    v = (
                        rise(2 * T + 2 * k, n)
                        * (-1) ** n
                        * comb(k, i)
                        * 4 ** (2 * m)
                        * 8**k
                        / factorial(n)
                    )
                    for j in range(r % 2, n + 1, 2):
                        e = r + 2 * n - j
                        if e <= 2 * N:
                            c = v * (2**j * comb(n, j))
                            for l in range((k + j) // 2 + 1):
                                W[e // 2, l, m, k] += float(c * leg(k + j, 2 * l))
    for n in range(N + 1):
        for j in range(n + 1):
            table = radial(2 * h + 2 * n, 2 * j, 2 * (N - n))
            for m in range(1, N - n + 1):
                for l, u in table[2 * m].items():
                    W[n + m, l // 2] -= float(u) * W[n, j]
    return W


def trial(s, d, p, N, step=0.025, deg=2):
    nu = s - 0.5
    t = np.arange(0.0, 10.0, step)
    kmax = 2 * N
    allkinds = sorted(
        [(i, j) for i in range(deg // 2 + 1) for j in range(deg // 3 + 1) if 2 * i + 3 * j <= deg],
        key=lambda z: 2 * z[0] + 3 * z[1],
    )
    cells = []
    for branch in range(3):
        V = np.zeros((N + 1, kmax + 1, len(allkinds)))
        for m, (A, z) in enumerate(residue(s, d, p, N, branch)):
            T = s - A
            b = T / 2 + 1j * t
            g = loggamma(b) + loggamma(b - nu) + loggamma(b + d) - loggamma(b + d + p)
            prob = np.exp(2 * g.real) * step / np.pi
            prob[0] *= 0.5
            y = A * A + 2 * (b * b).real
            w = A * abs(b) ** 2
            moments = np.array([y**i * w**j for i, j in allkinds])
            v = prob * z
            for k in range(kmax + 1 - 2 * m):
                V[m, k] = moments @ v.real
                v = v * (b + k) / (k + 1)
        W = conversion(N, Q(str(round(s - [nu, 0.0, -d][branch], 9))))
        X = W.reshape((N + 1) ** 2, -1) @ V.reshape(-1, len(allkinds))
        cells.append(X.reshape((N + 1, N + 1, len(allkinds))))
    return allkinds, cells


def show(s, d, p, N=4):
    K, c = trial(s, d, p, N)
    b = c[0][0, 0, 1] / c[0][0, 0, 0]
    print("s,d,p", s, d, p, "offset", b)
    for branch, X in enumerate(c):
        Z = X[:, :, 1] - b * X[:, :, 0]
        for i in range(N + 1):
            print(branch, i, " ".join("%.4g" % x for x in Z[i, : i + 1]))


if __name__ == "__main__":
    show(0.525, 1.05, 0.75)

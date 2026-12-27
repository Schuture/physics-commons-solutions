"""Numerical consistency checks for the radial frame and crossed signs."""

from blocks import *


def expansion(t, L):
    # [r^n] (1-2 eta r + r^2)^(-t) in Legendre basis
    out = np.zeros((L + 1, L + 1), dtype=ld)
    out[0, 0] = 1
    for n in range(1, L + 1):
        a = out[n - 1]
        for j in range(n):
            b = 2 * (t + n - 1) * a[j] / (n * (2 * j + 1))
            out[n, j + 1] += b * (j + 1)
            if j:
                out[n, j - 1] += b * j
        if n >= 2:
            out[n] -= out[n - 2] * ((2 * t + n - 2) / n)
    return out


def states(N, t, terms, leg):
    # sum over n,j cf_{nj} r^n * (4r)^t response
    z = np.zeros((2, len(basis(N))), dtype=ld)
    for n, j in zip(*np.nonzero(terms)):
        z[j % 2] += terms[n, j] * rho**n * monomials([t + n], int(j * (j + 1)), N)[0]
    return (4 * rho) ** t * z @ np.polynomial.polynomial.polyval(leg, transform(N))


def check():
    M = 20
    N = 11
    L = 60
    odd = np.array([m % 2 for m, k in basis(N)], bool)
    sign = np.where(odd, -1, 1)
    for s in map(ld, ["0.5005", "0.51815", "0.54", "0.65", "1", "1.2", "1.4"]):
        # sigma sector in the Wick mixed correlator (epsilon is :sigma^2:)
        g = expansion(s, M)
        for n, j, b in radials(0, [s], M, s**2, raw=True):
            g[n, j] -= b[0, 0]
        assert np.max(abs(g)) < 1.0e-13
        # sigma sigma sigma sigma generalized free, exact powers evaluated by independent Gegenbauer recursion
        sig = expansion(2 * s, L)
        sig[:, 1::2] = 0
        f = states(N, 2 * s, 2 * sig, s).sum(axis=0)
        I = states(N, 0, np.array([[1]]), s).sum(axis=0)
        assert np.max(abs(f[odd] + I[odd])) < 1.0e-12
        e = ld("1.408")
        # independent fields
        w = states(N, s + e, expansion(s + e, L), (s + e) / 2)
        I = states(N, 0, np.array([[1]]), (s + e) / 2).sum(axis=0)
        assert np.max(abs((w[0] - w[1])[odd])) < 1.0e-12
        assert np.max(abs(I - sign * w.sum(axis=0))) < 1.0e-12
        # Wick mixed correlator; product term (AB^2)^(-s) via polynomial multiplication in angle
        A = expansion(s, L)
        B = expansion(2 * s, L)
        import numpy.polynomial.legendre as pl

        AB = np.zeros_like(A)
        BB = np.zeros_like(B)
        for n in range(L + 1):
            for j in range(n + 1):
                c = pl.legmul(B[j, : j + 1], A[n - j, : n - j + 1])
                AB[n, : len(c)] += (-1) ** j * c
                c = pl.legmul(B[j, : j + 1], B[n - j, : n - j + 1])
                BB[n, : len(c)] += (-1) ** j * c
        p = ld("1.5") * s
        w = states(N, 3 * s, expansion(3 * s, L) + 2 * AB, p) + 2 * states(N, s, A, p)
        I = states(N, 0, np.array([[1]]), p).sum(axis=0) + 4 * states(N, 2 * s, sig, p).sum(axis=0)
        err1 = np.max(abs((w[0] - w[1])[odd]))
        err2 = np.max(abs(I - sign * w.sum(axis=0)))
        # H_eeee = 1 + u^(2s) + (u/v)^(2s)
        #              +4*(u^s+(u/v)^s+u^(2s)/v^s).
        free = expansion(4 * s, L)
        free[:, 1::2] = 0
        ee = states(N, 0, np.array([[1]]), 2 * s).sum(axis=0)
        ee += states(N, 2 * s, 8 * sig, 2 * s).sum(axis=0)
        ee += states(N, 4 * s, 2 * free + 4 * BB, 2 * s).sum(axis=0)
        err3 = np.max(abs(ee[odd]))
        print(
            "s",
            s,
            "sigma block %.2g, Wick alternating %.2g, mixed %.2g, epsilon %.2g"
            % (np.max(abs(g)), err1, err2, err3),
        )
        assert max(err1, err2, err3) < 1.0e-10


if __name__ == "__main__":
    check()

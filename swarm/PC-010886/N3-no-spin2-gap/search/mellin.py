"""Checks for TANGENT.md. The exact finite checks and floating quadrature
are diagnostics. No infinite tail is certified by sampling in this program.
"""

import math, sys
from pathlib import Path
from fractions import Fraction as Q
from math import comb, factorial
import numpy as np
from scipy.special import loggamma, gammaln, digamma

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import radial as R
from radial import require


def rise(a, n):
    return math.prod((a + i for i in range(n)), start=Q(1))


def hor(a, x):
    return sum(c * x**i for i, c in enumerate(a))


def legval(n, x):
    a, b = Q(0), Q(1)
    for i in range(1, n + 1):
        a, b = b, ((2 * i - 1) * x * b - (i - 1) * a) / i
    return b


def barnes(t, k):
    """Normalized integral of (B)_k."""
    return rise(t, k) ** 2 / rise(2 * t, k)


def residue(t, k):
    b, c, d = (barnes(t, n) for n in (k, k + 1, k + 2))
    return (4 * d - 4 * (2 * k + 1 + t) * c + ((2 * k + t) ** 2 + t * (1 - t) / 2) * b) / factorial(k)


def series(most):
    # Expand direct pole sum in powers of the radius and angle, at unit stress weight.
    W = [[Q(0)] * (most + 1) for _ in range(most + 1)]
    for m in range((most + 1) // 2):
        t = Q(1, 2) + m
        a = Q(128, 3) * rise(Q(1, 2), m) ** 4 / factorial(2 * m) / factorial(m) / rise(Q(5, 2), m)
        for k in range(most - 2 * m):
            q = 4 ** (2 * m + 1) * 8**k * residue(t, k) * a
            for h in range(k + 1):
                r = 2 * m + 1 + k + 2 * h
                for n in range(most - r + 1):
                    v = comb(2 * m + 2 * k + n, n) * (-1) ** n * comb(k, h) * q
                    for j in range(n + 1):
                        e = r + 2 * n - j
                        if e <= most:
                            W[e][j + k] += v * (2**j) * comb(n, j)
    require(not any(W[1]) and W[3][:3] == [-32, 0, 96])
    M, den = R.lifted(2, most - 3, False)
    z = hor(den, 3)
    count = 0
    for n, a in enumerate(W[3:]):
        # Degree at most n+2 at radial power n+3.
        require(not any(a[n + 3 :]))
        for i in range(n + 3):
            eta = Q(2 * i - n - 2, n + 2)
            rhs = sum(Q(hor(w[0], 3), z) * legval(j, eta) for j, w in M[n].items())
            require(hor(a, eta) == 64 * rhs, ("stress normalization", n, i))
            count += 1
    print(
        "Stress residue polynomial identities through radial power",
        most,
        "by",
        count,
        "rational evaluations",
    )


def pole_equation():
    for m in range(21):
        t = Q(1, 2) + m

        def P(y):
            return y * y + t * (1 - t) / 2

        for y in (Q(-5), Q(1, 3), Q(12, 7)):
            b = (t + y) / 2
            c = t - b
            rhs = (
                (2 * t * t - 3 * t - 3) * P(y) + b * b * (P(y + 2) - P(y)) + c * c * (P(y - 2) - P(y))
            )
            lhs = m * (t + 1) * ((y + 1) ** 2 + (y - 1) ** 2 + (t - 1) * (2 - t))
            require(lhs == rhs)
    for s in [Q(101, 200), Q(27, 50), Q(7, 10)]:
        t = s
        d = 2 * barnes(t, 2) - 2 * barnes(t, 1)
        require(d == t**3 / (2 * t + 1))
        require(-t * t * (4 * t + 3) / (2 * t + 1) ** 2 < 0)
    print("Spin-two Mellin recurrence and contact polynomial passed")


def spectrum():
    def C(D, l):
        return D * (D - 3) + l * (l + 1)

    s = Q(101, 200)
    smallest = Q(100)
    count = 0
    for N in range(17):
        M = 2 * N
        for ell in range(0, M + 1, 2):
            D = M + 2 * s
            n = N - ell // 2
            for sign in (-1, 1):
                for m in range(1, 19 if sign > 0 else N + 1):
                    for j in range(max(0, ell - 2 * m), min(M + sign * 2 * m, ell + 2 * m) + 1, 2):
                        d = sign * (C(D + sign * 2 * m, j) - C(D, ell))
                        h = m + sign * (j - ell) // 2
                        v = m * (n + m) + h * (M + m)
                        require(d >= 2 * m * m)
                        smallest = min(smallest, d / v)
                        count += 1
    print("Forward and inverse denominators", count, "smallest tested ratio", smallest)


def gauge():
    """Check the conjugated operator potential on rational angles in eta."""
    count = 0
    for j in range(-20, 21):
        x = Q(j, 20)
        T = [Q(1), x]
        U = [Q(1), 2 * x]
        for n in range(2, 41):
            T.append(2 * x * T[-1] - T[-2])
            U.append(2 * x * U[-1] - U[-2])
        for q in range(1, 21):
            a = 2 * T[2 * q] + 1
            v = (2 * q - 3) * a + 4 * q * T[2 * q] + 2 * x * U[2 * q - 1]
            for k in range(1, q):
                v += 4 * (1 - x * x) * U[2 * k - 1] * U[2 * (q - k) - 1] - (2 * T[2 * k] + 1) * (
                    2 * T[2 * (q - k)] + 1
                )
            require(v == q * (1 + 4 * T[2 * q]))
            require(abs(v) <= 5 * q)
            count += 1
    print("Conjugated potential and norm bound at", count, "exact rational inputs")


def gram():
    def f(a, j):
        m = (a + j) // 2
        n = (a - j) // 2
        return Q(comb(a, n), 2**a) * Q((2 * j + 1) * 4**m, (2 * m + 1) * comb(2 * m, m))

    count = 0
    for a in range(23):
        require(sum(f(a, l) for l in range(a % 2, a + 1, 2)) == 1)
        for b in range(1, 17):
            for j in range(a % 2, a + 1, 2):
                for k in range(b % 2, b + 1, 2):
                    for l in range(abs(j - k), j + k + 1, 2):
                        require(f(a, j) * f(b, k) <= (2 * (a + b) + 1) ** 3 * f(a + b, l))
                        count += 1
    print("Spin projection and Vandermonde comparison", count, "rational tests")


def charts():
    tested = 0
    for t in (0.07, 0.5, 0.79, 0.97, 0.999):
        for theta in np.linspace(0, math.pi, 35):
            eta = math.cos(theta)
            for phi in np.linspace(0.0007, math.pi - 0.0007, 65):
                r = t * np.exp(1j * phi)
                plus, minus = 1 + 2 * eta * r + r * r, 1 - 2 * eta * r + r * r
                x = 2 * (phi - np.angle(plus))
                y = 2 * (phi - np.angle(minus))
                for u in (x, y):
                    require(
                        u >= (1 - t) * phi / 2 and 2 * math.pi - u >= (1 - t) * (math.pi - phi) / 2
                    )
                tested += 1
            for phi in (0.0, (1 - t) ** 4 / 2000):
                r = t * np.exp(1j * phi)
                p, m = 1 + 2 * eta * r + r * r, 1 - 2 * eta * r + r * r
                u, v = (4 * r / p) ** 2, (m / p) ** 2
                q = abs(u) / (1 + abs(v) ** 0.5) ** 2
                require(q * math.exp(10 * abs(np.angle(v))) <= 1 - 0.25 * (1 - t) ** 2)
    print("Phase and small-angle contour bounds sampled", tested)


class Demo:
    """Finite pole sum and truncated Barnes integrals, for numerical testing only."""

    def __init__(self, s=0.518, dx=0.025, cut=8.0, n=12):
        self.s = s
        self.p = s - 0.5
        self.delta = dx / (2 * np.pi)
        self.t = np.arange(-round(cut / dx), round(cut / dx) + 1) * 1j * dx
        self.r = s / 3
        self.coeffs = [128 / (3 * np.pi**2) * np.exp(-2 * gammaln(self.p))]
        for m in range(1, n + 1):
            self.coeffs.append(self.coeffs[-1] * (m - self.p) ** 2 / (m * (m + 1.5)))
        self.c0 = 0.0
        self.c2 = 0.0

    def E(self, A):
        return sum(v / (A - self.p + m) for m, v in enumerate(self.coeffs))

    def M(self, A, B, C):
        Z = self.c0 + self.c2 * (A * A + B * B + C * C)
        for x, y, z in ((A, B, C), (B, C, A), (C, A, B)):
            Z += ((y - z) ** 2 + (y + z) * (1 - y - z) / 2) * self.E(x)
        return Z

    def K(self, A, v, pole=None):
        B = self.t + self.r
        C = self.s - A - B
        w = np.exp(2 * (loggamma(B) + loggamma(C)) - B * np.log(v))
        if pole is None:
            Z = self.M(A, B, C)
        else:
            Z = self.coeffs[pole] * ((B - C) ** 2 + (B + C) * (1 - B - C) / 2)
        return (w * Z).sum() * self.delta

    def contacts(self):
        da = 2.0e-6

        def j(A):
            t = self.s - A
            return self.K(A, 1.0) * np.exp(loggamma(2 * t) - 4 * loggamma(t))

        der = j(1j * da).imag / da
        slope = -(self.s**2) * (4 * self.s + 3) / (2 * self.s + 1) ** 2
        self.c2 = -der / slope
        self.c0 = -j(0.0).real
        print(
            "Finite pole sum, contact constants and residual",
            self.c0,
            self.c2,
            abs(j(0.0)),
            abs(j(1j * da).imag / da),
        )
        require(abs(j(0.0)) < 1.0e-10 and abs(j(1j * da).imag / da) < 1.0e-7)

    def many_contacts(self, L=2):
        moments = self.t.imag**2
        polys = {}

        def packet(i, A, details=False):
            T = self.s - A
            B, C = T / 2 + self.t, T / 2 - self.t
            g = np.exp(2 * loggamma(B) + 2 * loggamma(C)) * self.delta
            m = self.M(A, B, C)
            sigma = [(A + j) * (B + j) * (C + j) for j in range(L + 1)]
            for j in range(L + 1):
                chi = math.prod(z * z for k, z in enumerate(sigma) if k != j)
                x = (j * j + (self.s + j) ** 2 / 2 - A * A - B * B - C * C) / 2
                if j == i and details:
                    return [
                        np.array(
                            [
                                [
                                    (g * chi * v * moments ** (k + h)).sum().real
                                    for h in range(L + 1 - i)
                                ]
                                for k in range(L + 1 - i)
                            ]
                        )
                        for v in [1, sigma[i] / (A + i) if A != -i else (B + i) * (C + i)]
                    ]
                if j in polys:
                    p, q = polys[j]
                    m = m + chi * (hor(p, x) + sigma[j] * hor(q, x))
            return np.array([(g * m * moments**k).sum() for k in range(L + 1 - i)])

        h = 1.0e-6
        eig = []
        for i in range(L + 1):
            a, b = packet(i, -i, True)
            eig.extend(np.linalg.eigvalsh(k)[0] for k in [a, b])
            p = np.linalg.solve(a, -packet(i, -i).real)
            polys[i] = p, np.zeros_like(p)
            q = np.linalg.solve(b, -packet(i, -i + 1j * h).imag / h)
            polys[i] = p, q
        err = max(
            max(abs(packet(i, -i)).max(), abs(packet(i, -i + 1j * h).imag / h).max())
            for i in range(L + 1)
        )
        require(min(eig) > 0 and err < 5.0e-6)
        print(
            "Contact interpolation through energy 2s+%d" % (2 * L),
            "smallest sampled Gram eigenvalue",
            min(eig),
            "moment error",
            err,
        )

    def contour(self, A0):
        A = A0 + self.t[:, None]
        B = self.r + self.t
        C = self.s - A - B
        Y = np.exp(2 * (loggamma(A) + loggamma(B) + loggamma(C))) * self.M(A, B, C) * self.delta**2
        return lambda u, v: np.exp(np.log(u) * (self.s - A[:, 0])) @ Y @ np.exp(-np.log(v) * B)

    def residues(self, u, v):
        da = 1.0e-6
        out = 0.0
        for m in range(3):
            A = self.p - m
            first = self.K(A, v, m) * math.gamma(A) ** 2
            at = self.K(-m, v)
            slope = self.K(-m + 1j * da, v).imag / da
            second = (slope + (2 * digamma(m + 1) - math.log(u)) * at) / factorial(m) ** 2
            out += u ** (m + 0.5) * first + u ** (self.s + m) * second
        return out

    def test(self):
        self.contacts()
        self.many_contacts()
        G = self.contour(self.r)
        remainder = self.contour(-2.5)
        err = []
        for z, w in ((0.15, 0.23), (0.59, 0.41), (0.48 + 0.04j, 0.48 - 0.04j)):
            u = (z * w).real
            v = ((1 - z) * (1 - w)).real
            g = G(u, v)
            vals = [
                g - (u / v) ** self.s * G(v, u),
                g - G(u / v, 1 / v),
                g - remainder(u, v) - self.residues(u, v),
            ]
            err.append(list(map(abs, vals)))
        print("Sampled crossing, exchange, contour displacement errors", np.max(err, axis=0))
        require(np.max(err) < 3.0e-7)


if __name__ == "__main__":
    pole_equation()
    series(17)
    spectrum()
    gauge()
    gram()
    charts()
    Demo().test()

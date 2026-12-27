"""Diagnostics for SPIN.md. Numerical only."""

import mpmath as m
from math import factorial, comb
from fractions import Fraction as Q

m.mp.dps = 76


def B(h):
    return m.gamma(2 * h) / m.gamma(h) ** 2


def K(h, z):
    return z**h * m.hyp2f1(h, h, 2 * h, z)


def derivative(h, z):
    return h * (K(h, z) / z + z**h * m.hyp2f1(h + 1, h + 1, 2 * h + 1, z) / 2)


def abel():
    # K measured from its first power and recovered by inversion.
    # Evaluate at complex t as well as on the real segment.
    err = []
    for h in (m.mpf(".25"), m.mpf("2.5"), m.mpf("7.08")):
        for t in (m.mpf(".7"), m.mpc(".5", ".3")):
            q = m.exp(-t)
            w = 4 * q / (1 + q) ** 2
            r = K(h, w)
            v = (4 * q) ** h * m.hyp2f1(m.mpf(".5"), h, h + m.mpf(".5"), q * q)
            err.append(abs(v / r - 1))

            # u=2 log cosh b; using u=b^2 instead avoids a loss in du.
            def pair(b):
                if b == 0:
                    return 2 / m.sqrt(m.sinh(t))
                return 2 * b / m.sqrt(2 * m.sinh(t + b * b / 2) * m.sinh(b * b / 2))

            def f(b):
                return pair(b) * m.exp(-(h - m.mpf(".5")) * (t + b * b))

            kv = m.sqrt(2) * B(h) * m.quad(f, [0, 1, 3, 8, 20, 40])
            err.append(abs(kv / r - 1))

            def inv(b):
                a = t + b * b
                z = m.sech(a / 2) ** 2
                return pair(b) * derivative(h, z) * z * m.tanh(a / 2)

            s = m.sinh(t) / (m.pi * m.sqrt(2)) * m.quad(inv, [0, 1, 3, 8, 20, 40])
            err.append(abs(s / (B(h) * m.exp(-(h - m.mpf(".5")) * t)) - 1))
    print("forward, inverse, radial relative errors at most", m.nstr(max(err), 6))
    assert max(err) < m.mpf("1.e-52")
    for p in map(m.mpf, [".018", ".35", ".72"]):
        for t in (m.mpc(".2", ".09"), m.mpc(".06", "1.6")):

            def inv(b):
                a = t + b * b
                v = (
                    2 / m.sqrt(m.sinh(t))
                    if b == 0
                    else 2 * b / m.sqrt(2 * m.sinh(t + b * b / 2) * m.sinh(b * b / 2))
                )
                return v * p * m.coth(a / 2) * m.sinh(a / 2) ** (-2 * p)

            ratio = m.sinh(t) / (m.pi * m.sqrt(2)) * m.quad(inv, [0, 0.3, 1, 3, 8, 20])
            model = 2 * B(p) * (2 * m.sinh(t / 2)) ** (-2 * p) * m.cosh(t / 2)
            assert abs(ratio / model - 1) < m.mpf("1.e-48")
    print("crossed-power transforms OK")


def wick():
    def poch(s, l):
        v = 1
        for i in range(l):
            v *= s + i
        return v

    for s in (Q(13, 25), Q(3, 4), Q(91, 100)):
        for l in range(0, 50, 2):
            # divide by B_s
            coeff = 2 * (
                poch(2 * s, l) / factorial(l) + (poch(2 * s, l - 1) / factorial(l - 1) if l else 0)
            )
            tower = 2 * poch(s, l) ** 2 / (factorial(l) * poch(2 * s + l - 1, l))
            assert tower * poch(2 * s, 2 * l) / poch(s, l) ** 2 == coeff
    s = m.mpf(".51815")
    print("Wick coefficients divided by their exact-spin leading asymptotic")
    for l in (2, 22, 202, 2002):
        c = 2 * B(s) * (m.rf(2 * s, l) / m.factorial(l) + m.rf(2 * s, l - 1) / m.factorial(l - 1))
        ratio = c * m.gamma(s) ** 2 / (4 * l ** (2 * s - 1))
        print(l, m.nstr(ratio, 13))
        assert abs(ratio - 1) < 1 / l
    x = m.mpf(".002")

    def both(t):
        q = m.exp(-t)
        return B(s) * sum(
            (1 + a * q) * (1 - a * q) ** (-2 * s) * (1 - a * x / q) ** (-2 * s) for a in (1, -1)
        )

    for t in [m.mpc(".4", "1.3"), m.mpc("-.03", "1.57079632679")]:
        assert abs(both(t) - both(t + 1j * m.pi)) < m.mpf("1.e-65")
    print("even period OK")


def pows_mul(a, b):
    c = [Q(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i + j] += x * y
    return c


def moments(h, y, k):
    # D^2 f = h(h-1) y/(1-y)^2 f; compute Euler derivatives
    g = [m.hyp2f1(h, h, 2 * h, 1 - y) * (1 - y) ** h, -y * derivative(h, 1 - y)]
    n = 2 * k + 2
    v = [m.polylog(-j - 1, y) for j in range(n)]
    for j in range(n - 1):
        g.append(h * (h - 1) * sum(comb(j, i) * v[i] * g[j - i] for i in range(j + 1)))
    return g


def signs():
    for k in [1, 3, 7]:
        P = [Q(0), Q(1)]
        for i in range(1, k + 1):
            P = pows_mul(P, [Q(1), Q(-2, i), Q(1, i * i)])
        err = []
        for h in map(m.mpf, [".5", "2.5", "5.3", "24", "140"]):
            for y in map(m.mpf, ["1.e-9", "3.e-5", ".007"]):
                g = moments(h, y, k)
                a = sum(float(1) * q.numerator * g[i] / q.denominator for i, q in enumerate(P))
                b = sum(q.numerator * g[i + 1] / q.denominator for i, q in enumerate(P))
                if y < m.mpf("1.e-8"):
                    assert abs(a / B(h) + 1) < m.mpf(".03")
                loss = b * factorial(k) ** 2 - (y * h * (h - 1)) ** (k + 1) * g[0]
                err.append(abs(loss) / (y * K(h, 1 - y / 16)))
                # Compare the ODE with a numerical derivative.
                if k == 1 and h < 6:
                    j2 = m.diff(lambda u: K(h, 1 - y * m.exp(u)), 0, 2)
                    assert abs(g[2] - j2) < m.mpf("1.e-40") * B(h)
        print("filter order", k, "max sample error / (y f(y/16))", m.nstr(max(err), 7))
        assert max(err) < 10**26
        for u in [Q(i, 10) for i in range(-5, 151)]:
            val = sum(x * u**i for i, x in enumerate(P))
            assert u * val >= 0
        for i in range(1, k + 1):
            assert not sum(x * i**j for j, x in enumerate(P))
            assert not sum(j * x * i**j for j, x in enumerate(P))
    print("PASS filter signs, ODE checks, double zeros")


if __name__ == "__main__":
    wick()
    signs()
    abel()

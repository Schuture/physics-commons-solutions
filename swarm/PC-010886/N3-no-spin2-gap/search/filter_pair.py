"""Supplemental tests of the two nonlinear-in-shift filters in RIGIDITY.md."""

import mpmath as m

m.mp.dps = 60
s = m.mpf(21) / 40


def multiply(p, r):
    return [a - b * r for a, b in zip([0] + p, p + [0])]


def poly(shift):
    return m.fprod((shift - r) for r in roots)


def action(p, f, y):
    return m.fsum(c * f(m.ldexp(y, j)) for j, c in enumerate(p))


def square(p):
    return [
        m.fsum(p[i] * p[j - i] for i in range(len(p)) if 0 <= j - i < len(p))
        for j in range(2 * len(p) - 1)
    ]


def col(h, y):
    return (1 - y) ** (h - s) * m.hyp2f1(h, h, 2 * h, 1 - y) * m.beta(h, h)


def check(order):
    global roots
    roots = [m.mpf(1)] + [
        m.power(2, g - s) for g in (0, m.mpf(".5"), m.mpf("1.5"), s + 1) for _ in range(order)
    ]
    p = [m.mpf(1)]
    for r in roots:
        p = multiply(p, r)
    deriv = m.fprod(1 - r for r in roots[1:])
    w = [v / (-deriv * m.log(2)) for v in p]
    v = square(w)
    tol = m.mpf("1e-38")
    t = m.mpf("1e-28")
    for r in roots:
        a = m.log(r, 2)
        assert abs(action(w, lambda x: x**a, t) / t**a) < tol
        assert abs(action(v, lambda x: x**a * m.log(x), t) / t**a) < tol
    assert abs(action(w, lambda x: -m.log(x), t) - 1) < tol
    errors = []
    for h in (m.mpf(".25"), m.mpf(".525"), 3, 12, 41, 100):
        g = lambda x: col(h, x)
        errors.append(max(abs(action(w, g, t) - 1), abs(action(v, g, t))))
        for z in (m.mpf(".04"), m.mpf("1e-4"), m.mpf("1e-9")):
            d = m.digamma(1) * 2 - 2 * m.digamma(h)
            error = abs(g(z) + m.log(z) - d)
            assert error < 30 * (h * h * z) ** m.mpf(".6") * (1 + abs(m.log(z)) + m.log(1 + h))
    assert max(errors) < m.mpf("1e-15")
    print("Multiplicity", order, "largest limiting-response error", m.nstr(max(errors), 6))
    d = m.mpf(".61")
    H = d + 4
    power = d - s
    for i in (8, 12, 16, 20, 25):
        y = m.power(10, -i)
        if y * 2 ** (len(v) - 1) > 0.25:
            continue
        response = (poly(2**power) / (-deriv * m.log(2))) ** 2 * action(
            w, lambda x: col(H, x), y
        ) - poly(2**power) / (-deriv * m.log(2)) * action(v, lambda x: col(H, x), y)
        print("  Leading direct minus crossed after scaling, y=10^(-%s)" % i, m.nstr(response, 12))
    assert response > 0


if __name__ == "__main__":
    check(1)
    check(2)

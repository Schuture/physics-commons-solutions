"""Small checks for the complex-domain finite-test argument, no proof role."""

import mpmath as m

m.mp.dps = 55


def radial():
    err = m.mpf(0)
    points = [m.mpc(0.5, 0.2), m.mpc(-3, 0.03), m.mpc(2, 0.4), m.mpc(0.001, 0.0001), m.mpc(1.6, -3)]

    def rho(z):
        return z / (1 + m.sqrt(1 - z)) ** 2

    for z in points:
        for w in reversed(points):
            a, b = map(rho, (z, w))
            R = max(abs(a), abs(b))
            t = (m.log(a) - m.log(b)) / 2
            L = (m.log(a) + m.log(b)) / 2
            assert R < 1 and abs(m.im(L)) < m.pi
            p, q = 0, 1
            for j in range(18):

                def coeff(i):
                    return m.binomial(2 * i, i) / 4**i

                v = sum(coeff(i) * coeff(j - i) * m.exp(t * (2 * i - j)) for i in range(j + 1))
                err = max(err, abs(q - v) / (1 + abs(q)))
                for D in map(m.mpc, [3, 3.5 - 1j, 4 + 7j, 13.2 - 42j]):
                    n = max(0, j - 2)
                    h = m.exp((D + n) * L) * q
                    bound = R ** (m.re(D) + n) * m.exp(abs(m.im(L)) * abs(m.im(D)) + 2 * abs(m.re(t)))
                    assert abs(h) <= bound * (1 + m.mpf("1e-35"))
                p, q = q, ((2 * j + 1) * m.cosh(t) * q - j * p) / (j + 1)
    assert err < m.mpf("1e-47")
    print("complex polar estimates checked, angular relative error", m.nstr(err, 5))


def green():
    r = m.mpf(".17")
    R = m.mpf("4.6")
    roots = [m.mpf("1.05")] * 2 + [m.mpc(".5", ".6"), m.mpf("3.25"), m.mpf("-1.4")]

    def u(z):
        return m.re(1 / z - z / R**2)

    def v(z):
        return sum(m.log(abs(z - t)) for t in roots)

    def circle(a):
        def flux(t):
            z = a * m.exp(1j * t)
            du = m.cos(t) * (-1 / a**2 - 1 / R**2)
            dv = m.re(sum(m.exp(1j * t) / (z - b) for b in roots))
            return a * (u(z) * dv - v(z) * du)

        return m.quad(flux, [-m.pi / 2, -0.4, 0, 0.4, m.pi / 2])

    axis = m.quad(lambda x: (v(1j * x) + v(-1j * x)) * (1 / x**2 - 1 / R**2), [r, 0.5, 1, 2, R])
    ans = circle(R) - circle(r) + axis
    expect = 2 * m.pi * sum(u(t) for t in roots if r < abs(t) < R and m.re(t) > 0)
    err = abs(ans - expect)
    assert err < m.mpf("1e-42")
    print("half-annulus Green identity absolute error", m.nstr(err, 5))
    for R in [100, 1000, 10000]:
        mass = 2 * sum(1 / a - a / R**2 for a in [m.mpf("1.16") + 2 * k for k in range(R // 2)])
        assert abs(mass - m.log(R)) < 2
        print("R", R, "tower mass less log(R)", m.nstr(mass - m.log(R), 7))


if __name__ == "__main__":
    radial()
    green()

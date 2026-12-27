"""Diagnostics of the analytic endpoint identity. No part is a certificate."""

import math
import numpy as np
from scipy.integrate import quad
from scipy.signal import fftconvolve
from scipy.special import gammaln

SLOPE = 8 / np.pi**2


def L(x):
    return 1 / (np.pi * np.cosh(x))


def jump(x):
    a = np.exp(x)
    v = np.hypot(1.0, 2.0 * a)
    t = (2.0 * a * a) / (1.0 + v)
    w = np.log1p(t)
    return t, w, x - 1.5 * w


def convolution():
    step = 1 / 128
    y = np.arange(-4096, 4097) * step
    # k is the overshoot averaged over a single log-Cauchy step.
    b = abs(y)
    k = np.zeros_like(b)
    for n in range(500):
        k += (-1) ** n * np.exp(-(2 * n + 1) * b) / (2 * n + 1) ** 2
    k *= 2 / np.pi
    ell = np.cosh(2 * y) ** -2
    back = SLOPE * fftconvolve(fftconvolve(k, ell, "same"), ell, "same") * step**2
    error = max(abs(back - L(y)))
    print("Overshoot ratio", min(k / L(y)), max(k / L(y)), "convolution error", error)
    assert min(k / L(y)) > 0.5 and max(k / L(y)) < 2 and error < 5e-6


def green(s, width=28, step=1 / 20):
    # Midpoint mesh. Close the left tail with the predicted limiting slope.
    y = np.arange(-width + step / 2, width, step)
    t, w, q = jump(y)
    A = L(y[:, None] - q[None, :]) * np.exp(-2 * s * w) * step
    low = np.arange(-2 * width + step / 2, -width, step)
    tail = L(y[:, None] - low[None, :]) * step
    A[:, 0] += tail.sum(axis=1)
    phi = np.linalg.solve(np.eye(len(y)) - A, tail @ (SLOPE * (y[0] - low)))
    alpha = np.exp(-2 * s * w)
    norm = phi @ (-np.expm1(-2 * s * w)) * step
    h = SLOPE * step
    print("s", s, "normalization", norm, "left slope", (phi[0] - phi[100]) / (100 * step),
          "phi(0) by interpolation", np.interp(0, y, phi))
    assert abs(norm - 1) < 1e-6 and min(phi) > 0
    assert abs(phi[0] - phi[100] - 100 * h) < 1e-5
    assert np.max(abs(np.diff(np.log(phi)))) < step + 1e-10
    assert min(phi / np.where(y < 0, 1 - y, np.exp(-y))) > 0.17
    for f in (lambda u: (1 + u) ** (-0.8), lambda u: (u / (1 + u)) ** 0.55,
              lambda u: 1 / (1 + u) ** 2, lambda u: (3 - u) / (3 + u)):
        difference = f(1j * np.exp(y)).real - alpha * f(np.exp(q))
        estimate = phi @ difference * step
        print("Entrance identity", f(0), estimate)
        assert abs(f(0) - estimate) < 4e-5

    logrho = -2 * np.arctanh((1 + t) ** -0.5, where=t > 1e-6,
                             out=np.zeros_like(t))
    small = t <= 1e-6
    logrho[small] = np.log(t[small]) - 2 * np.log1p(np.sqrt(1 + t[small]))
    # Include the missing stress descendants as one geometric sum.
    stress = phi @ (np.exp(3 * (math.log(4) + logrho) - 2 * s * np.log(t))
                    / (-np.expm1(2 * logrho))) * step
    print("Spin two comparison including descendants", stress)
    assert stress > (0.5 if s <= 13 / 24 else 0.4)

    def weight(E):
        e = E - 2 * s
        # For comparison with the analytic continuation at the first zero.
        raw = phi @ np.exp(E * (math.log(4) + logrho) - 2 * s * np.log(t)) * step
        correction = math.exp(-2 * e * width) * (
            (phi[0] + SLOPE * step / 2) / (2 * e) + SLOPE / (2 * e) ** 2)
        return 2 * np.sin(np.pi * e / 2) ** 2 * (raw + correction)

    print("Approach to 1", [float(weight(2 * s + x)) for x in (.1, .01, .001, .0001)])
    for d in np.linspace(.001, .1, 60):
        c = 2 * s + 3 * d
        a = y + 1.5 * w / np.expm1(c * w)
        assert min(np.diff(a)) > step * .24
        avg = (phi * (-np.expm1(-2*s*w))) @ a * step
        bound = np.cos(np.pi * d) * np.exp(2 * d * avg)
        assert weight(2 * s + d) >= bound >= 1 + d/3
        diag = np.exp(-y) * (-np.expm1(-1.5*w))
        exact = 11 / 6 - 2 * np.log(2)
        check = (diag @ (y + 1.5 * w / np.expm1(1.5 * w))) / diag.sum()
        assert abs(check - exact) < 1e-9
    print("Small-shift estimate at 0.1", weight(2*s+.1), bound, "lower bound on log slope", check)
    compare = (phi * alpha) @ np.exp(q) * step
    assert compare < 5 * np.pi * 2**.5 / 4
    print("Weighted radius", compare)
    # Check continuation of a nonsymmetric function via the seam.
    # The test on H(z)=(1-z)^(-b) contains every term on the cut.
    for beta in (.6, .9, 1.):
        x0 = np.exp(-w)
        smallx = t <= 1
        folded = np.where(smallx, np.exp(beta*w), (1 - np.minimum(0.5, x0))**(-beta))
        rr = np.exp(q)
        # The folded radius reaches 1/2 at t=1.
        def corr(v):
            u = math.hypot(0.5, v)
            return 2 * np.arctanh(rr / u) * (beta * (0.5 - 1j * v)**(-beta - 1)).real / np.pi
        from scipy.integrate import quad_vec
        shift = quad_vec(corr, 0, np.inf)[0]
        z = 2 * rr * rr / (1 + np.sqrt(1 - 4 * rr * rr))
        hat = (1 - z) ** (-beta)
        assert max(abs(hat - folded)) < 1e-13
        answer = phi @ (np.exp(-beta*w) - alpha*hat + alpha*shift) * step
        assert abs(answer - 1) < 1e-6
        print("Endpoint identity with a seam", beta, answer)
    assert abs(weight(2 * s + .0001) - 1) < 1e-3
    # Compare the full half-unit interval against the integrated lower bounds.
    from scipy.special import beta as beta_fn, gamma, polygamma
    c = 2*s
    u = t/(1+t)
    D = phi @ (np.exp(q)*alpha) * step
    scale = 2*D/np.pi
    assert scale >= 3/(4*c) - 1e-8
    j1 = phi @ (u * np.exp(q) * alpha) * step
    j2 = phi @ (u**2 * np.exp(q) * alpha) * step
    N1 = c <= 13/12
    p0, p1 = (3/16, 1.2) if N1 else (1/30, 1.15)
    l1, l2 = (0.1, 0.04) if N1 else (.0875, .0345)
    assert j1 > l1 and j2 > l2
    for j in [1, 2]:
        term = 3/(4*c)*2*beta_fn(j+1,c+1.5)/(1+(j+1)/(c+2.5+j))
        assert (j1 if j==1 else j2) >= term >= (l1 if j==1 else l2)
    assert ((phi*(-np.expm1(-c*w))) @ y)*step < 1
    for d in np.linspace(0, .5, 101):
        J = np.pi * (c+3*d)*gamma(c+1+d) / (2*c*beta_fn(.5,c+1)*gamma(1.5-d)*gamma(c+1.5+2*d))
        curve = (9/(c+3*d)**2 - polygamma(1,c+1+d) + polygamma(1,1.5-d)
                 + 4*polygamma(1,c+1.5+2*d))
        assert curve >= 2*p1
        H0 = .5+1.5*d
        extra = 4*d*d*H0*(l1+l2*(.625+.75*d))
        lower = (p0+p1*(.5-d))*d + extra
        assert J+extra >= 1+lower-1e-11
        assert lower >= (1/2 if N1 else 1/3)*d
        if d > 0:
            assert weight(c+d) >= J+extra
    print("Moment comparisons", j1, j2, "endpoint", J, "including extra", J+extra)
    for a0 in np.linspace(.001, .1, 100):
        E = c - a0
        neg = (1-np.cos(np.pi*a0))
        # Stable extension obtained by adding the crossing-symmetric power.
        B = -np.expm1(-(c-3*a0)*w) + neg*np.expm1(
             a0*w-2*E*np.log1p(.5*np.expm1(w/2)))
        assert min(B)>0
        value = phi @ (np.exp(-2*a0*y) * B) * step
        bound = (1-6*a0*a0)*(1-3*a0)*np.exp(-2*a0)
        assert value >= bound >= 1-5*a0
    print("Below 2s", value, "lower estimate", bound)
    # The antisymmetric sign choice of the Wick power has only odd levels.
    partial = 0
    for n in range(1, 152, 2):
        coef = 2 * np.exp(gammaln(4 * s + n) - gammaln(4 * s) - gammaln(n + 1) - n * math.log(4))
        partial += coef * weight(2 * s + n)
        if n in (5, 25, 75, 151):
            print("Odd Wick levels through", n, "sum", partial, "scaled tail", n**2 * (2 - partial))
    assert abs(2 - partial) < 0.001


def seam():
    for r in [0.03, 0.21, 0.41, 0.499, 0.5]:
        z = 0.5 - math.sqrt(0.25 - r**2)
        for beta in (0.35, 1, 2):
            # H(z)=(1-z)^(-beta) is bounded on the closed left half.
            f = (1 - z) ** -beta
            poisson = quad(lambda y: L(y - math.log(r)) * (1 + jump(y)[0]) ** -beta,
                           -60, 60, epsabs=1e-12)[0]

            def correction(t):
                u = math.hypot(0.5, t)
                ln = 2 * np.log(u + r) - np.log(t * t + (0.25 - r * r))
                return ln * (beta * (0.5 - 1j * t) ** (-beta - 1)).real / np.pi

            adj = quad(correction, 0, 1, epsabs=1e-12)[0] + quad(correction, 1, np.inf)[0]
            assert abs(f - poisson - adj) < 2e-9
        print("Seam corrections checked at", r)
    for m in (8, 32, 128, 512):
        ratio = 0
        for r in (0.01, 0.25, 0.49, 0.5):
            def scaled(y):
                u = math.hypot(0.5, y)
                value = (1 + y)**2 / m**3 if y < m else 1 / y
                return (2 * np.log(u + r) - np.log(y * y + (0.25 - r * r))) * value

            I = sum(quad(scaled, a, b)[0] for a, b in [(0, 1), (1, m), (m, np.inf)])
            ratio = max(ratio, m * I / r)
        print("Order", m, "scaled Green correction", ratio)
        assert ratio < 6
    for r in (0.01, 0.25, 0.49, 0.5):
        def integ(y):
            u = math.hypot(0.5, y)
            return (2 * np.log(u + r) - np.log(y*y + (0.25-r*r))) / math.sqrt(1 + y)
        I = quad(integ, 0, 1)[0] + quad(integ, 1, np.inf)[0]
        print("Seam bound at", r, "ratio", I/r)
        assert I < 9 * r


if __name__ == "__main__":
    convolution()
    seam()
    green(0.505)
    green(0.53)
    green(0.6)

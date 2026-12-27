"""Small cases of the radial and contour estimates in STABILITY.md."""

from math import pi
import cmath
import numpy as np
from scipy.integrate import quad_vec
from scipy.special import gammaln, eval_legendre


def rho(z):
    return z / (1 + cmath.sqrt(1 - z))**2


def psi(z):
    return (cmath.sqrt(z) - cmath.sqrt(1-z)) / (cmath.sqrt(z) + cmath.sqrt(1-z))


def geometry():
    worst = np.full(3, np.inf)
    for alpha in np.geomspace(1e-7, 1., 27):
        for t in (1, -1):
            w = .125 * cmath.exp(t*1j*(pi-alpha))
            for v in (w, 1-w):
                worst[0] = min(worst[0], (1-abs(psi(v)))/alpha)
                worst[1] = min(worst[1], (1-abs(rho(v)))/alpha)
    for v in np.geomspace(1.e-6, 1.e6, 350):
        for z in (.75+1j*v, .25-1j*v):
            worst[2] = min(worst[2], (1-abs(rho(z)))*np.sqrt(1+v))
            assert (1-abs(psi(z)))*(1+v) > .1
    print("Slacks for the small circle and vertical line", worst)
    assert np.all(worst > .01)


def contour():
    # Two different analytic functions on the two halves.
    f = lambda z: (1-z)**(-.53)
    g = lambda z: z**(-.53)
    a, b = -.12, .45+.03j
    u = .75
    for R in (2., 5., 20., 100.):
        def kernel(z):
            return (a-b) / ((z-a)*(z-b)) / (2j*pi)
        def left(x):
            dr = R*cmath.exp(1j*x)
            return kernel(u+dr)*f(u+dr)*1j*dr
        def right(x):
            dr = R*cmath.exp(1j*x)
            return kernel(u+dr)*g(u+dr)*1j*dr
        def line(y):
            z = u+1j*y
            return kernel(z)*(f(z)-g(z))*1j
        arc = quad_vec(left, pi/2, 3*pi/2)[0]+quad_vec(right, -pi/2, pi/2)[0]
        mid = quad_vec(line, -R, R)[0]
        print("Contour radius", R, "error", abs(f(a)-f(b)-arc-mid))
        assert abs(f(a)-f(b)-arc-mid) < 1.e-10


def wick(s):
    N = 220
    n = np.arange(N+1)
    coeff = np.exp(gammaln(n+2*s)-gammaln(2*s)-gammaln(n+1))
    i, j = np.triu_indices(N+1)
    j = N-j
    sel = (i+j)%2 == 0
    i, j = i[sel], j[sel]
    E = 2*s + i+j
    M = 2*4.**(2*s)*coeff[i]*coeff[j]
    for z0 in [(.3+.2j,.15), (.7, .65+.1j), (.3+.2j, .3-.2j)]:
        z, w = z0
        rz, rw = complex(rho(z)), complex(rho(w))
        true = (z*w)**s + (z*w/((1-z)*(1-w)))**s
        g = M @ (rz**(s+i)*rw**(s+j))
        assert abs(g-true) <= 1.e-11
    for l in range(0, 12, 2):
        k = np.arange(l+1)
        C = np.exp(gammaln(2*k+1)-2*gammaln(k+1)-k*np.log(4.))
        for theta in [.15, .87, 1.65]:
            p = (C*C[::-1]) @ np.exp(1j*theta*(2*k-l))
            assert abs(p-eval_legendre(l,np.cos(theta))) < 2e-14
    rng = np.random.default_rng(8219)
    d = rng.uniform(-.15,.15,1+N//2)[(i+j)//2]
    d[i+j == 0] = 0
    for v in (1., 8., 64., 256., 1024.):
        z = .75+v*1j
        w = complex(.25)
        rz, rw = complex(rho(z)), complex(rho(w))
        qq = rz**(s+i)*rw**(s+j)
        for shift in (1, .25, .0625):
            h = d*shift
            t = np.exp((np.log(4*rz)+np.log(4*rw))*h/2)
            err = abs(M @ (qq*(1-t))) / abs(z*w)**s
            eps = M @ (4**h*h**2*(E+h)**(-4*s-2))
            assert err <= 10*np.sqrt(eps)*(1+v)**((s+1)/2)
        ray = M @ abs(qq)
        higher = M @ (abs(qq)*E**(4*s+2))
        print("Wick data", s, v, "scaled estimates", ray/(1+v)**s,
              higher/(1+v)**(3*s+1),err/np.sqrt(eps)/(1+v)**((s+1)/2))
        assert ray < 10*(1+v)**s and higher < 3000*(1+v)**(3*s+1)
    print("Angular, energy and rounding comparisons passed",s)


if __name__ == "__main__":
    geometry()
    contour()
    wick(.51)
    wick(.6)

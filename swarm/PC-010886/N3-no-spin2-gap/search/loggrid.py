"""Diagnostics of the log power projection, double poles and contact term."""

import math
from fractions import Fraction as Q
import numpy as np
from scipy.special import loggamma, gamma, digamma
from scipy.integrate import quad_vec


def exact(N=6):
    # Gram-Schmidt in x^a, x^a log x pairs. Squared leading norm from
    # residue formula checked after scaling the last coefficient.
    a = Q(1, 12)
    weight = 17
    lam = [a + i for i in range(N) for j in range(2)]
    G = np.array([[Q([1,-1,2][i%2+j%2], (x+y+weight+1)**(1+i%2+j%2))
                   for j,y in enumerate(lam)] for i,x in enumerate(lam)], dtype=object)
    polys = []
    for i,x in enumerate(lam):
        p = np.array([Q(i==j) for j in range(len(lam))], dtype=object)
        for q in polys:
            p -= q*((p @ G @ q)/(q @ G @ q))
        coeff = Q(1) * math.prod(x+y+weight+1 for y in lam[:i]) / math.prod(x-y for y in lam[:i] if x!=y)
        p *= coeff
        assert p @ G @ p == 1/(2*x+weight+1)
        for q in polys:
            assert p @ G @ q == 0
        polys.append(p)
    print("Log projection norms and orthogonality exact", len(polys))


def ray(s=0.525, M=2.5, step=0.032):
    c = s / 3
    b = np.arange(-6, 6 + step / 2, step)
    B = c + 1j * b
    g = gamma(B)**2
    J = 2
    h = J + 2*s - 1
    target = (np.exp(1j*np.pi*s) * (-1j)**J * 2
             * np.sum(g * gamma(h - 2 * B) * M ** (2 * B - h)) * step)
    errors = []
    for y in (0.2, 0.1, 0.05, 0.025):
        lu = np.log(1.0 - y * y + 1j * M * y) - 2j * np.pi
        lv = 2 * np.log(y) - 1j * np.pi
        val = 0.0
        im = np.arange(-12 / y, 8.0, step)
        for batch in np.array_split(im, math.ceil(len(im) / 128)):
            A = c + 1j * batch[:, None]
            C = s - A - B
            q = 2*loggamma(A) - lu*A + np.log(g) - lv*B + 2*loggamma(C)
            val += np.sum(np.exp(q) * (A*A+B*B+C*C))
        val *= (step / (2 * np.pi))**2 * y**h
        errors.append(float(abs(val-target) / abs(target)))
    print("Double-pole Regge limit", target, "relative errors", errors)
    assert errors[-1] < errors[0] / 3 and errors[-1] < 0.05


def contact(s):
    c = s/3
    B = lambda y: c+1j*y
    f = lambda y: (gamma(B(y))*gamma(s-B(y)))**2/(2*np.pi)
    norm = quad_vec(f,-10.,10.)[0]
    D = (digamma(2*s)-2*digamma(s)+digamma(1))/2
    slope = -quad_vec(lambda y: 2*(digamma(1)-digamma(s-B(y)))*f(y),-10.,10.)[0]/norm
    print("First residue",s,norm,slope,"D",D)
    assert abs(norm-gamma(s)**4/gamma(2*s)) < 1.e-12
    assert abs(slope + 4*D) < 1.e-11
    # Direct integrals on the real diagonal. Verify the constant after subtraction.
    step=.032
    ix = np.arange(-12,12,step)
    A = (c+1j*ix)[:,None]
    b = B(ix)
    p = np.exp(2*(loggamma(A)+loggamma(b)+loggamma(s-A-b)))
    r=[]
    for z in (.02,.003,.0002):
        v = np.sum(p*np.exp(-2*np.log(z)*A-2*np.log1p(-z)*b))*(step/(2*np.pi))**2
        r.append(float(abs(-v/norm-2*np.log(z*(1-z))+4*D)))
    print("Subtracted diagonal constant errors", r)
    assert r[-1] < .01


def geometry():
    for t in (.5, .9, .99, .9999):
        for p in np.linspace(.01,np.pi-.001,30):
            r=t*np.exp(1j*p)
            z=4*r/(1+r)**2
            q=(np.sqrt(z)-np.sqrt(1-z))/(np.sqrt(z)+np.sqrt(1-z))
            slack=8*(1-t)*np.sqrt(r).real/abs(1-r+2*np.sqrt(r))**2
            assert abs(1-abs(q)**2-slack) < 1e-10
    print("Disk slacks from both angular coordinates checked")


if __name__ == "__main__":
    exact()
    geometry()
    for s in (.505,.53,.6):
        contact(s)
    ray()

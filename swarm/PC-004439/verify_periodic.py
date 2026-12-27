#!/usr/bin/env python3
"""Finite matrix checks of the periodic transformations in INTERVALS.
All propagations use exponentials on constant pieces. Not a certification.
"""
import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np
from scipy.linalg import expm, expm_frechet, schur
from numpy.linalg import norm
from math import pi, factorial

seed = 443906
rng = np.random.default_rng(seed)


def cnormal(size):
    return rng.normal(size=size) + 1j*rng.normal(size=size)


def herm(n):
    a = cnormal((n,n))
    a += a.conj().T
    return a/norm(a, 2)


def chord(v):
    return abs(np.expm1(-1j*np.mean(v)))


def chain(ds, multipliers, forcing):
    """Return nodal values of L[d0] M[m0] L[d1] ... L[dn] forcing.
    Coefficients are step functions on equal subintervals of the period.
    The upper triangular linear equation includes a constant last coordinate.
    """
    r, n = len(ds), len(forcing)
    assert len(multipliers) == r-1
    step = []
    u = np.eye(r+1, dtype=complex)
    for j in range(n):
        a = np.diag([-1j*d[j] for d in ds]+[0.])
        a += np.diag([1j*f[j] for f in multipliers]+[1j*forcing[j]], 1)
        step.append(expm(a/n))
        u = step[-1] @ u
    y0 = np.linalg.solve(np.eye(r)-u[:r,:r], u[:r,-1])
    y = np.r_[y0,1.]
    vals = []
    for v in step:
        vals.append(y[0])
        y = v@y
    assert norm(y[:-1]-y0) < 1e-8*(1+norm(y0))
    return np.array(vals)


def test_inverse():
    worst = np.zeros(6)
    for trial in range(32):
        n = 7
        m = 3
        # Overlapping left/right increments. Includes columns with mixed offsets.
        arr = rng.uniform(-.6,.7,(m+1,m+1,n))
        arr[0,0] = 2.6+rng.uniform(-1.,1.,n)
        D = arr.cumsum(0).cumsum(1)
        y = cnormal(n)
        def op(ds, *fs):
            vals = chain(ds,fs,y)
            bound = max(abs(y))*np.prod([max(abs(f)) for f in fs])
            ratio = max(abs(vals))*np.prod([chord(d) for d in ds])/bound
            assert ratio < 1.000001
            return vals, ratio
        def L(ds,*ms):
            v, r = op(ds,*ms)
            worst[0] = max(worst[0],r)
            return v
        target = L([D[m,m]])
        right = L([D[0,0]])
        for v in range(1,m+1):
            right -= L([D[0,v],D[0,v-1]], D[0,v]-D[0,v-1])
        semi = max(abs(right-L([D[0,m]])))/(1+max(abs(target)))
        assert semi < 1e-9
        for u in range(1,m+1):
            a = D[u,m]-D[u-1,m]
            right -= L([D[u,0],D[u-1,0]],a)
            for v in range(1,m+1):
                b = D[u,v]-D[u,v-1]
                c = D[u-1,v]-D[u-1,v-1]
                right += L([D[u,v],D[u,v-1],D[u-1,v]],b,a)
                right += L([D[u,v-1],D[u-1,v],D[u-1,v-1]],a,c)
        er = max(abs(right-target))/(1+max(abs(target)))
        rev = chain([-D[m,m]],[],y.conj())
        anti = max(abs(target.conj()+rev))/(1+max(abs(target)))
        d = D[m,m]
        h = rng.normal(size=n)*.03
        delta = target-L([d+h])
        # L[d]-L[d+h] = L[d] M[h] L[d+h]
        rid = max(abs(delta-L([d,h+d],h)))/(1+max(abs(delta)))
        lip = max(abs(delta))*chord(d)*chord(h+d)/(max(abs(h))*max(abs(y)))
        wrong = max(abs(L([d,h+d],y)-L([h+d,d],y)))
        worst[1:] = np.maximum(worst[1:], [er, anti, rid, lip, wrong])
    print("periodic inverse / norm bound, telescoping error, adjoint error,",
          "resolvent identity error, Lipschitz ratio, wrong order discrepancy", worst)
    assert np.max(worst[1:4]) < 2e-8
    assert worst[4] < 1.000001 and worst[5] > 1.e-6


def test_ad():
    worst = np.zeros(4)
    n, l = 5, 4
    for _ in range(20):
        e = np.arange(l)[None,:]*1.2 + .2*rng.normal(size=(n,l))
        v = np.array([.2*herm(l) for _ in range(n)])
        a = np.zeros_like(v)
        for i in range(l):
            for j in range(l):
                if i != j:
                    a[:,i,j] = chain([e[:,i]-e[:,j]],[],v[:,i,j])
        for mat,z,y in zip(a,e,v):
            E = np.diag(z)
            non = np.diag(y.diagonal())
            per = y-non
            adot = 1j*(per-E@mat+mat@E)
            x,xdot = expm_frechet(mat,adot)
            canceled = per+mat@E-E@mat+1j*adot
            new = x@(E+y)@x.conj().T+1j*xdot@x.conj().T
            approx = E+non
            p,q = per,non
            for k in range(1,25):
                p = mat@p-p@mat
                q = mat@q-q@mat
                approx = approx + k/factorial(k+1)*p + 1/factorial(k)*q
            er = norm(new-approx,2)
            a2 = 2*norm(mat,2)
            rem = norm(new-E-non,2)/(np.expm1(a2)*(norm(per,2)+norm(non,2)))
            worst = np.maximum(worst,[norm(mat+mat.conj().T),norm(canceled),er,rem])
    print("homological step anti-Hermitian, cancellation, ad expansion,"
          " remainder / series bound", worst)
    assert max(worst[:3]) < 1.e-12 and worst[3] < 1.000001


def evolve(h):
    n,l,_ = h.shape
    u = [np.eye(l)]
    for p in h:
        u.append(expm(-1j*p/n)@u[-1])
    return np.array(u)


def lifted(h):
    u = evolve(h)
    d,w = schur(u[-1],output="complex")
    E = -np.angle(np.diag(d))
    o = E.argsort()
    E = E[o]
    meantrace = np.mean(np.trace(h,axis1=1,axis2=2)).real
    m = (meantrace-sum(E))/(2*pi)
    assert abs(m-round(m)) < 1.e-10
    q,r = divmod(round(m),len(o))
    E += 2*pi*q
    E[:r] += 2*pi
    return u, np.roll(E,-r), w[:,np.roll(o,-r)]


def test_lifts():
    worst = np.zeros(7)
    n,l = 4,5
    for i in range(150):
        h = np.array([rng.uniform(0.,11.)*herm(l) for _ in range(n)])
        h += rng.uniform(-10.,10.)*np.eye(l)[None,:,:]
        if i % 8 == 0:
            h = np.array([np.diag(2*pi*rng.integers(-2,4,l))]*n)
        t = 10**rng.uniform(-8,1)
        h1 = h + np.array([t*herm(l) for _ in range(n)])
        u,E,w = lifted(h)
        u1,E1,w1 = lifted(h1)
        lip = max(abs(E1-E))/t
        span=(max(E)-min(E))/(2*pi)
        assert np.min(np.diff(E)) > -1.e-10
        amp = max(abs(E))/(max(norm(p,2) for p in h)+2*pi)
        tr = abs(sum(E)-np.mean(np.trace(h,axis1=1,axis2=2)))
        Q = np.array([(v@w)*np.exp(1j*k*E/n) for k,v in enumerate(u)])
        per = norm(Q[0]-Q[-1],2)
        T = np.diag(np.exp(-1j*E/n))
        er = max(norm(Q[k+1].conj().T@expm(-1j*p/n)@Q[k]-T,2)
                 for k,p in enumerate(h))
        gap = np.min(
                     abs(np.expm1(1j*(E[:,None]-E)))+3*np.eye(l))
        # align columns
        w1 = w1*np.exp(-1j*np.angle((w.conj().T@w1).diagonal()))
        Q1 = np.array([(v@w1)*np.exp(1j*k*E1/n) for k,v in enumerate(u1)])
        ratio = max(norm(v-v1,2) for v,v1 in zip(Q,Q1))*gap/(8*t*np.sqrt(l))
        worst = np.maximum(worst,[lip,span,amp,tr,per,er,ratio])
    print("angle and frame checks. Lift Lipschitz ratio, span / period, magnitude"
          " ratio, sum error, periodicity, diagonal step error, aligned frame ratio",worst)
    assert max(worst[[0,1,2,6]]) < 1.00001 and max(worst[3:6]) < 1.e-11


if __name__ == "__main__":
    print("seed",seed)
    test_inverse()
    test_ad()
    test_lifts()

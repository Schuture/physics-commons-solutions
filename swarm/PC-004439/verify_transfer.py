#!/usr/bin/env python3
"""Numerical checks for the *conditional* transfer criterion. Double precision only.
The unit-circle tolerance here is not sufficient for the hypothesis at large sizes.
Run with python3 verify_transfer.py. No data files are read."""
import os
for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[key]="1"
import math
import numpy as np
from scipy.linalg import expm, polar
from numpy.linalg import norm, eig, eigvals
from math import pi

seed = 443903
rng = np.random.default_rng(seed)
TOL = 5.e-9


def kicked(L,g,j):
    # Basis with tagged spin j first. Its field is set to zero.
    h = rng.uniform(-pi,pi,L)
    J = rng.uniform(-1.,1.,L-1)
    h[j] = 0.
    s = 1-2*((np.arange(2**L)[:,None]>>np.arange(L-1,-1,-1))&1)
    s = s[:,np.argsort([j]+[k for k in range(L) if k!=j])]
    energy = s@h + (s[:,:-1]*s[:,1:])@J
    K = np.array([[np.cos(g),-1j*np.sin(g)],[-1j*np.sin(g),np.cos(g)]])
    W = np.array([[1.]])
    for _ in range(L-1):
        W = np.kron(W,K)
    A,B = [W*d for d in np.split(np.exp(-1j*energy),2)]
    return A,B


def make_T(z,A,B,g):
    m = len(A)
    c,s = np.cos(g),np.sin(g)
    I = np.eye(m)
    h = np.block([[I,-1j*s*I],[1j*s*I,I]])/c
    return h@np.block([[A/z,np.zeros_like(A)],[np.zeros_like(B),z*B.conj().T]])


def make_U(w,A,B,g):
    c,s = np.cos(g),np.sin(g)
    return np.block([[c*A/w,-1j*s*B*w],[-1j*s*A/w,c*B*w]])


def log_positive(u):
    return np.maximum(np.log(np.abs(eigvals(u))),0.).mean()


def exact_identities(L,g):
    A,B = kicked(L,g,L//2)
    m,D = len(A),2*len(A)
    signs = np.r_[np.ones(m),-np.ones(m)]
    Z = np.diag(signs)
    errs = []
    for _ in range(10):
        z = np.exp(2j*pi*rng.random())
        w = np.exp(2j*pi*rng.random()+rng.uniform(-.08,.08))
        U = make_U(w,A,B,g)
        T = make_T(z,A,B,g)
        lhs = w**m*np.linalg.det(z*np.eye(D)-U)
        rhs = (-np.cos(g)*z)**m*np.linalg.det(B)*np.linalg.det(w*np.eye(D)-T)
        vals = eigvals(T)
        rec = np.abs(1/vals.conj()-vals[:,None]).min(axis=1).max()
        r = np.max(np.abs(np.log(np.abs(vals))))
        assert r <= np.arctanh(np.abs(np.sin(g)))+1.e-9
        errs.append([abs(lhs-rhs)/max(1.,abs(lhs)),
                     norm(T.conj().T@Z@T-Z,2),rec])
    err=np.max(errs,axis=0)
    assert np.max(err)<1.e-9
    print("L =",L,"max relative determinant, J-unitarity, pairing errors",
          " ".join("%.3g"%x for x in err))

    sz = 8192 if L<=3 else 4096
    offsets = [0.,.02,.12,.41]
    zside = []
    hside = []
    pweight = []
    average = []
    for k in range(sz):
        z = np.exp(2j*pi*(k+.382)/sz)
        w = np.exp(2j*pi*(k+.123)/sz)
        radius = np.abs(np.log(np.abs(eigvals(make_T(z,A,B,g)))))
        radius[radius<TOL] = 0.
        zside.append(radius)
        U = make_U(w,A,B,g)
        e,Q = eig(U)
        # Almost surely simple at these parameters.
        v = signs@(np.abs(Q)**2)
        pweight.append(np.mean(np.abs(v)))
        average.append(np.mean(v**2))
        hside.append([2*log_positive(U*np.exp(s*signs))/s for s in offsets[1:]])
        if k < 10:
            # finite-volume, any-time bound by the diagonal part
            f = Q.conj().T@Z@Q
            for n in (1,10,55,101):
                ef = e**n
                C = np.sum((np.abs(f)**2)*(ef[:,None].conj()*ef[None,:])).real/D
                assert 1-C <= 2*(1-np.mean(v**2))+1.e-8
            for n in (7,19):
                F = np.abs(np.mean([(e[:,None].conj()*e[None,:])**j
                                      for j in range(n)],axis=0))**2
                assert (F*np.abs(f)**2).sum()/D >= np.mean(v**2)-1.e-9
    zside = np.array(zside)
    root_l1 = np.mean(zside)
    jensen = -np.log(np.cos(g))
    p0 = np.mean(zside==0)
    p = np.mean(pweight)
    M = np.mean(average)
    print("mean |log radius| %.7f target %.7f" % (root_l1,jensen))
    print("root mass %.6f, integrated |velocity| %.6f, diagonal %.6f" % (p0,p,M))
    assert abs(root_l1-jensen)<.0002
    assert p**2<=M+1.e-10 and M<=p+1.e-10
    assert abs(p-p0)<.004
    for s,y in zip(offsets[1:],np.mean(hside,axis=0)):
        f = np.maximum(0.,1.-zside/s).mean()
        print("s %.3g Jensen slope %.7f spectral formula %.7f" % (s,f,y))
        assert abs(f-y)<.003
        assert np.mean(zside>=s) <= 1-f+1.e-12
        assert p0>=f-np.mean((zside>0)&(zside<s))-1.e-10
    if L==1:
        assert abs(M-(1-np.sin(g)))<1.e-4
        assert abs(p-(1-2*g/pi))<1.e-4
        for x in (.0001,.001,.01,.1,.5):
            q = np.mean((zside>0)&(zside<=x))
            assert q < 2*x+4/sz


def separation_test():
    # Test the normal comparison for U exp(sZ) on a basis perturbation plus leak.
    # Also test compression for a degenerate reference spectrum.
    m,D = 4,8
    I = np.eye(D)
    Z = np.diag(np.r_[np.ones(m),-np.ones(m)])
    def rand(n):
        m = rng.standard_normal((n,n))+1j*rng.standard_normal((n,n))
        return (m+m.conj().T)/2
    worst = np.zeros(3)
    for k in range(36):
        s = 10**rng.uniform(-4,-1)
        v = expm(1j*.002*rand(D))
        Q = v@Z@v.conj().T
        U = v@np.diag(np.exp(2j*pi*rng.random(D)))@v.conj().T
        U = U@expm(1j*.001*s*rand(D))
        leak = norm(Q@U-U@Q,2)
        err = norm(Z-Q,2)
        W = polar((U+Q@U@Q)/2)[0]
        assert norm(W-U,2)<=leak+1.e-12
        assert norm(W@Q-Q@W,2)<1.e-10
        B = W@expm(s*Q)
        A = U@expm(s*Z)
        radius = np.exp(s)*leak+np.sinh(s)*err
        assert radius < .25*s
        mult = np.abs(eigvals(A))
        assert sum(mult>1.)==m
        assert np.max(np.minimum(abs(mult-np.exp(s)),abs(mult-np.exp(-s))))<=radius+1.e-11
        defect = 1.-2*log_positive(A)/s
        worst = np.maximum(worst,[norm(A-B,2)/radius,defect/(err+leak/s),
                                  norm(W-U,2)/leak])
        assert defect <= 6*(err+leak/s)
    print("normal comparison, defect, polar ratios",np.round(worst,6))

    # Distinct highly degenerate clusters. Compute compressions separately.
    v = expm(1j*rand(D))
    eigs = np.r_[np.ones(3),-np.ones(5)]
    U = (v*eigs)@v.conj().T
    P = v.conj().T@Z@v
    P[:3,3:] = P[3:,:3] = 0.
    expect = np.abs(np.linalg.eigvalsh(P)).mean()
    e = abs(2*log_positive(U@expm(1.e-5*Z))/1.e-5-expect)
    print("degenerate slope error %.3g" % e)
    assert e<1.e-7


if __name__ == '__main__':
    print("seed",seed,"radial tolerance",TOL)
    for L in (1,3,4):
        exact_identities(L,.23)
    separation_test()

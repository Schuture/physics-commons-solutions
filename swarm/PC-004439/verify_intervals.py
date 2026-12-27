#!/usr/bin/env python3
"""Finite enumerations and floating-point sanity checks of the spatial estimates.
The proof does not use these experiments. Run with python3 verify_intervals.py."""
import os
for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np
import itertools as it
import math
from scipy.linalg import expm

seed = 443902
rng = np.random.default_rng(seed)


def intervals(n):
    return [frozenset(range(i,j+1)) for i in range(n) for j in range(i,n)]


def cost(I,F):
    return 2*len(I)-len(F)


def halo(I,n):
    return frozenset(j for i in I for j in (i-1,i,i+1) if 0<=j<n)


def supports():
    n = 7
    allI = intervals(n)
    count = 0
    for I,J in it.product(allI,repeat=2):
        if J.isdisjoint(halo(I,n)):
            assert I.isdisjoint(halo(J,n))
            continue
        a,b = max(0,min(I)-min(J)),max(0,max(J)-max(I))
        assert len(J)>=a+b
        assert I|J in allI
        assert halo(I|J,n)==halo(I,n)|halo(J,n)
        for V in it.chain.from_iterable(it.combinations(I,i) for i in range(len(I)+1)):
            F=frozenset(V)
            assert cost(I|J,F)==cost(I,F)+2*(a+b)
            for T in it.chain.from_iterable(it.combinations(J,i) for i in range(len(J)+1)):
                G=frozenset(T)
                assert cost(I|J,F^G)<=cost(I,F)+cost(J,G)
                count += 1
    print("adjacent/overlapping flip-product checks",count)


def count_gaps():
    b,eps = 3.,1/20
    ratio = 2**(1+2*eps)*(1+b)/b**2
    num = 0
    for r in range(1,22):
        term = sum(math.comb(r,z)*b**(-2*r+z) for z in range(1,r+1))
        term *= 2**(r+2*math.floor(eps*r)+2)
        assert term <= 4*ratio**r
        num += term
    print("geometric ratio %.8f, sum through r=21 %.5f, infinite bound %.5f" %
          (ratio,num,4*ratio/(1-ratio)))
    print("limiting box exponent %.8f" % (1./(2+3*math.log2(1+math.sqrt(3)))))
    a,d,c = 1/8,1/4,.61
    loss = 3*math.log2(b)*a
    print("example decay budget left %.8f, contraction exponent %.8f" %
          (c-loss,1-a-d-c))
    assert ratio<1 and a<d and c>loss and a+d+c<1
    # Large log(1/g). All log computations below avoid large arrays/integers.
    for t in (10000., 100000.):
        Kupper = a*t/math.log(2.)+1
        kmin = c*t-3*math.log(b)*Kupper
        assert kmin>math.log(b)/eps+math.log(b)
        r = np.arange(1,10001)
        assert np.all(2*kmin*(1+np.floor(eps*r))>=math.log(2.)+2*r*math.log(b))
        # Superexponential recurrence x_next <= x^2, x0 <= g^u/2.
        u = .01
        assert (1-a-d-c)>u
        assert min(u*t,kmin)>2
        print("log(1/g) %.0f, lower bound final kappa %.6f, min contraction cost %.4f" %
              (t,kmin,min(u*t,kmin)))


def small_algebra():
    # Compare value and differentiated mixed cost on random interval kernels.
    # w_0 and rho w_1 are small. See the inverse estimate in NOTES.
    n = 9
    terms = intervals(n)
    b,rho = 3.,.11
    lam = math.log(b)
    k1 = 1.3
    k = k1+3*lam
    vals = rng.uniform(.2,1.,len(terms))
    vals = rho*vals/vals.sum()
    W = np.array([[v*math.exp(-2*k*len(J)),v/rho*math.exp(-2*(k-lam)*len(J))]
                  for J,v in zip(terms,vals)])
    max_rat = np.zeros(2)
    for I in terms:
        M = np.zeros((n,n,2))
        for J,w in zip(terms,W):
            if not J.isdisjoint(halo(I,n)):
                a,c = max(0,min(I)-min(J)),max(0,max(J)-max(I))
                M[a,c] += 2*w
        L,R = M.sum(axis=1),M.sum(axis=0)
        x,y = np.indices((n,n))
        for f in range(1,len(I)+1):
            m = 2*len(I)-f
            eta = rho*b**(-m)
            # Majorants for the zeroth order, linear and bilinear contributions
            # of the mixed difference, with dimensionless unit constants.
            m0,m1 = M[:,:,0],M[:,:,1]
            lr = L[:,0,None]*R[None,:,0]
            d_lr = L[:,1,None]*R[None,:,0]+L[:,0,None]*R[None,:,1]
            v = m0/eta**2+lr/eta**3
            v[0,0] += 1/eta
            vd = v/eta + m1/eta**2+d_lr/eta**3
            ev = (v*np.exp(2*k1*(x+y))).sum()
            ed = (vd*np.exp(2*(k1-lam)*(x+y))).sum()
            ratios = np.array([rho*math.exp(-3*lam*m)*ev,
                               rho**2*math.exp(-4*lam*m)*ed])
            max_rat = np.maximum(max_rat,ratios)
            assert np.all(ratios<=11.)
    print("value and derivative majorant worst ratios",np.round(max_rat,6))


def check_boundary():
    # Random Hermitian generators diagonal on the adjacent halo.
    # Compare the dressed commutator to its weighted series bound.
    n = 6
    D = 2**n
    bits = np.arange(D)[:,None]>>np.arange(n) & 1
    s = 1.-2.*bits
    j = 2
    Z = np.diag(s[:,j])
    J = .37
    R = n-1-j
    Uedge = np.diag(np.exp(-1j*J*s[:,-1]))
    kap = .53
    alpha = 0.
    q = Z
    for step in range(3):
        a = np.zeros((D,D),dtype=complex)
        for I in intervals(n):
            F = I
            flip = sum(2**z for z in F)
            a0 = rng.uniform(-.002,.002)*math.exp(-kap*cost(I,F))
            diag = a0*np.prod(s[:,list(halo(I,n)-I)],axis=1)
            a[np.arange(D),np.arange(D)^flip] += diag
            alpha += abs(a0)*math.exp(kap*cost(I,F))
        assert np.max(np.abs(a.conj().T-a))==0
        u = expm(1j*a)
        q = u@q@u.conj().T
    comm = np.linalg.norm(q@Uedge-Uedge@q,2)
    coarse = 2*math.exp(-kap*R)*math.expm1(2*alpha)
    assert comm <= coarse
    assert np.linalg.norm(q-Z,2)<=math.expm1(2*alpha)
    print("boundary commutator %.6g <= %.6g" % (comm,coarse))


def check_finish():
    # A genuinely small residual compared with a full gap.
    worst = 0.
    for n in (4,8,16,32):
        for _ in range(20):
            h = np.exp(1j*rng.uniform(-np.pi,np.pi,n))
            gap = np.min((np.abs(h[:,None]-h)+4*np.eye(n)))
            v = rng.standard_normal((n,n))+1j*rng.standard_normal((n,n))
            v = (v+v.T.conj())
            v *= .01*gap/np.linalg.norm(v,2)
            U = expm(-1j*v)*h
            lam,T = np.linalg.eig(U)
            perm = np.argmin(np.abs(h[:,None]-lam),axis=1)
            assert len(set(perm))==n
            T = T[:,perm]
            T = T*np.exp(-1j*np.angle(T.diagonal()))
            r = np.linalg.norm(T-np.eye(n),2)/(np.sqrt(n)*np.linalg.norm(v,2)/gap)
            worst = max(r,worst)
            assert r<4.
            assert np.linalg.norm(U@T-T*lam[perm],2)<1.e-10
    print("exact final rotation ratio %.6g" % worst)


if __name__=='__main__':
    print("seed",seed)
    supports()
    count_gaps()
    small_algebra()
    check_boundary()
    check_finish()

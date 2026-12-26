"""Numerical tests of finite history matrices and both directions of doubling."""
import numpy as np
from itertools import product
from functools import reduce
from uv_checks import heisenberg
import math
def basis(S):
    n=int(2*S);k=np.arange(1,n+1)
    p=np.diag(np.sqrt(k*(n+1-k)),1)
    return [np.eye(n+1),.5j*(p+p.T),.5*(p-p.T),1j*np.diag(S-np.arange(n+1))]
def tmat(S,b,J):
    h=np.array(list(product(range(4),repeat=J)))
    M=basis(S)
    t=np.zeros(len(h),dtype=complex)
    for i,row in enumerate(h):
        t[i]=np.trace(reduce(np.matmul,[M[j] for j in row]))*(b/J)**(np.sum(row!=0)/2)
    assert np.max(abs(t.imag))<1.e-15
    comb=h[:,None,:]+h[None,:,:]
    bad=((h[:,None,:]>0)&(h[None,:,:]>0)).any(axis=2)
    comb[bad,:]=0
    B=t.real[comb@np.array([4**j for j in reversed(range(J))])]
    B[bad]=0.
    return B
def slice4(S,b,J):
    M=basis(S)
    def bond(a):
        out=[]
        for op in M[1:]:
            m=[op if i==a or i==(a+1)%4 else M[0] for i in range(4)]
            out.append(reduce(np.kron,m))
        return sum(out).real*b/J
    v=[bond(j) for j in range(4)]
    Y=np.eye(len(v[0]))+sum(v)+v[0]@v[2]+v[1]@v[3]
    return np.trace(np.linalg.matrix_power(Y,J))
def kernels():
    b=.13
    for S in (.5,1,1.5):
        Z=np.exp(-b*np.linalg.eigvalsh(heisenberg(S,4).toarray())).sum()
        errors=[]
        for J in (1,2,3,4,5):
            B=tmat(S,b,J)
            tr=np.sum((B@B)**2)
            e=abs(tr-Z)/Z
            same=abs(tr-slice4(S,b,J))/tr
            print("S",S,"J",J,"history rel. error",same,"rel. finite-J error",e)
            assert same<1e-13
            errors.append(e)
        assert all(z<y for y,z in zip(errors,errors[1:]))
def moment():
    rng=np.random.default_rng(4303)
    mx=0
    for j in range(3000):
        w=np.r_[1., rng.random(11)**6*.06]
        p=lambda k:2*np.log(np.sum(w**k))-np.log(np.sum(w**(2*k)))
        if p(1)>.25:continue
        assert w[1:].sum()<=np.expm1(p(1))+1.e-13
        mx=max(mx,p(2)/p(1)**2)
        assert p(2)<=4*p(1)**2+1.e-14
    print("largest observed ratio of doubled defect to square of first",mx)
def rect():
    # translation invariant diagonal energy, bond costs 00=0, 11=.5, 01=10=1
    import mpmath as mp
    mp.mp.dps=100
    def z(m,t):
        k=mp.exp(-mp.mpf(t)/2)
        a=mp.sqrt((1-k)**2+4*k**4)
        return mp.log(((1+k+a)/2)**m+((1+k-a)/2)**m)
    def D(m,t):return 4*z(m,t)-z(2*m,2*t)
    def pt(m,t):return 2*z(m,t)-z(m,2*t)
    def px(m,t):return 2*z(m,t)-z(2*m,t)
    for n,t in [(4,6),(6,7),(8,10)]:
        d=D(n,t)
        assert 0<d<mp.mpf(1)/200
        assert min(pt(n,t),px(n,t))>0
        a=max(pt(x,t) for x in range(n,2*n,2))
        assert a<=4*d
        ratio=D(2*n,2*t)/d**2
        print("n,t",n,t,"D",float(d),"doubling ratio",float(ratio),"interpolation ratio",float(a/d))
        assert 0<=ratio<=44
        assert mp.log(1/(64*d))>=mp.log(2)
if __name__=='__main__':
    kernels();moment();rect()

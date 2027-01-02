"""Numerical check of unequal weight trace, norm and evaluation.
Compare a direct occupation expansion of Gamma(T) to lowered harmonics.
"""
import numpy as np
from math import comb,factorial,prod,sqrt
from itertools import combinations_with_replacement
from functools import cache
from scipy.linalg import null_space
rng=np.random.default_rng(481)
B=3
@cache
def occ(r): return [tuple(a.count(i) for i in range(B)) for a in combinations_with_replacement(range(B),r)]
def shape(s,r): return (len(occ(s)),len(occ(r)))
def random(*dims): return rng.normal(size=dims)+1j*rng.normal(size=dims)
def unit(n):
    v=random(n)
    return v/np.linalg.norm(v)
def rising(b,k): return prod(range(b,b+k))
def falling(b,k): return rising(b-k+1,k)

@cache
def lift(s,r):
    E=np.zeros((np.prod(shape(s+1,r+1)),np.prod(shape(s,r))))
    for i,a in enumerate(occ(s)):
        for j,b in enumerate(occ(r)):
            for h in range(B):
                aa,bb=list(a),list(b)
                aa[h]+=1
                bb[h]+=1
                i1=occ(s+1).index(tuple(aa));j1=occ(r+1).index(tuple(bb))
                E[i1*len(occ(r+1))+j1,i*len(occ(r))+j]=sqrt(aa[h]*bb[h]/((s+1)*(r+1)))
    return E

def harmonic(s,r,M):
    R={}
    w=M.flatten()
    for L in range(min(r,s)+1):
        i=r-L;j=s-L
        if i*j:
            D=lift(j-1,i-1).T
            V=null_space(D)
            z=V.T@w
            w=D@w
        else: z=w
        R[L]=sqrt(comb(r,i)*comb(s,j))*z
    return R

def direct(X,T,r,s):
    val=0j
    # Input (alpha,beta) of counts (s,r) to (gamma,eta) of counts (r,s).
    # Expand the output polynomial in each pair of spatially matched colors.
    u,v=T[0,1],T[1,0]
    for a,A in enumerate(occ(s)):
        for b,C in enumerate(occ(r)):
            poly=[]
            for y,z in zip(A,C):
                co=np.polynomial.polynomial.polymul(
                    np.array([comb(y,i)*T[0,0]**i*v**(y-i) for i in range(y+1)]),
                    np.array([comb(z,i)*u**i*T[1,1]**(z-i) for i in range(z+1)]))
                poly.append([c*sqrt(factorial(i)*factorial(y+z-i)/(factorial(y)*factorial(z))) for i,c in enumerate(co)])
            for g,G in enumerate(occ(r)):
                H=tuple(y+z-x for y,z,x in zip(A,C,G))
                if min(H)<0: continue
                h=occ(s).index(H)
                val+=X[a,g]*X[h,b].conjugate()*prod(p[x] for p,x in zip(poly,G))
    return val

for r,s in [(0,2),(1,3),(2,2),(2,4),(4,2),(3,5)]:
    X=random(*shape(s,r))
    psi,phi=unit(len(occ(s))),unit(len(occ(r)))
    X0=np.outer(psi,phi.conj())
    A=harmonic(s,r,X)
    C=harmonic(s,r,X0)
    norm=0;f=0j
    for l,z in A.items():
        i,j=r-l,s-l
        d=comb(B+i+j+l-1,l)
        norm+=np.vdot(z,z).real/d
        f+=np.vdot(C[l],z)/d
    errors=[abs(norm-np.linalg.norm(X)**2)/norm,abs(f-np.vdot(psi,X@phi))]
    for rep in range(3):
        T=random(2,2)/2
        a,u,v,b=T.ravel()
        expected=0j
        for l,z in A.items():
            i,j=r-l,s-l
            for t in range(l+1):
                expected+=np.vdot(z,z)*(u**(i+t)*v**(j+t)*(a*b)**(l-t))*falling(l,t)**2/(factorial(t)*rising(B+i+j,t))
        actual=direct(X,T,r,s)
        errors.append(abs(actual-expected)/max(1,abs(actual)))
    print(r,s,'norm, complex evaluation, worst trace:','%.4g %.4g %.4g'%(errors[0],errors[1],max(errors[2:])))
    assert max(errors)<1e-11

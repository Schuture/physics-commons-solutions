"""Exact tests on the 2 x 4 graph and numerical angular projections in 3 dimensions."""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import numpy as np
from itertools import combinations
from functools import lru_cache
from math import prod

def run():
    n=8; N=1<<n
    edges=[(i,i+1) for i in range(n-1) if i!=3]+[(i,i+4) for i in range(4)]
    def sign(x):return (-1)**x.bit_count()
    def weight(x):
        return prod((3 if ((x>>i)^(x>>j))&1==0 else 1) for i,j in edges)
    W=np.array([weight(x) for x in range(N)],dtype=np.int64)
    U=np.array([[sign(x&y) for y in range(N)] for x in range(N)],dtype=np.int64)
    m=list(map(int,U@W)); Z=m[0]
    assert min(m)>=0
    # Conditional on any overlap, unnormalized Fourier moments are nonnegative.
    Q=W[:,None]*W[np.arange(N)[:,None]^np.arange(N)]
    assert (U@Q).min()==0
    print(n,'spins',len(edges),'edges, all',N*N,'conditional Walsh moments nonnegative')
    def S(A):return m[sum(1<<i for i in A)]
    @lru_cache(None)
    def G(i,j):return S((i,j))
    @lru_cache(None)
    def M2(a,b,c,d):
        return G(a,b)*G(c,d)-G(a,c)*G(b,d)-G(a,d)*G(b,c)+Z*S((a,b,c,d))
    @lru_cache(None)
    def wick(A):
        if not A:return 1
        return sum(G(A[0],b)*wick(A[1:i]+A[i+1:]) for i,b in enumerate(A) if i)
    allsites=tuple(range(n))
    def dif(A,*B):return tuple(i for i in A if i not in B)
    for odd in (False,True):
        c=0;peak=0
        for j in range(1 if odd else 2,n-(2 if odd else 0),2):
            for S0 in combinations(allsites,n-(2 if odd else 0)):
                for A in combinations(S0,j):
                    B=dif(S0,*A)
                    if odd:
                        x,z=dif(allsites,*S0)
                        lhs=2*Z**(n//2-2)*abs(S(S0)*G(x,z)-S((*A,z))*S((x,*B)))
                        rhs=2**len(S0)*sum(wick(dif(S0,a,b))*(M2(a,b,x,z)+M2(a,z,x,b)) for a in A for b in B)
                    else:
                        lhs=2*Z**(n//2-2)*(Z*S(S0)-S(A)*S(B))
                        rhs=2**len(S0)*sum(wick(dif(S0,a,b,u,v))*M2(a,b,u,v) for a in A for u in A if a!=u for b in B for v in B if b!=v)
                    assert 0<=lhs<=rhs
                    peak=max(peak,lhs/rhs if rhs else 0)
                    c+=1
        print('tested',c,'odd' if odd else 'even','determinant/covariance inequalities, max ratio %.8f'%peak)
    # Pairing with spin at a fixed point on axis gives the first angular coefficient.
    u,w=np.polynomial.legendre.leggauss(96)
    for D,E in ((.52,1.41),(.7,1.57),(.6,1.74)):
        r=1.e-4
        avg=np.dot(w,(1+r*r-2*r*u)**((E-2*D)/2))/2
        v=1.5*np.dot(w,u*(1+r*r-2*r*u)**((E-2*D)/2))/r
        assert abs(avg-1)<1.e-7 and abs(v-(2*D-E))<1.e-7
        print('D %.2f E %.2f coefficient %.9f target %.9f'%(D,E,v,2*D-E))

if __name__=='__main__':run()

"""Flux semiconcavity and two-sided comparison of the signed parity splitting."""
import numpy as np
from seam_sector_checks import build
from scipy.linalg import eigh
from doubling_checks import basis
from uv_checks import heisenberg
from itertools import product
from functools import reduce
from triplet_checks import low

def calc(b,n):
    e=np.array([build(b,n,p)[0][0] for p in (0,1)])
    p=(b//2)%2
    S=b/2
    E0=low(b,n,0)[0]
    E1=low(b,n,1)[0]
    g=E1-E0
    d=n*S*(S+1)*(1-np.cos(np.pi/n))
    print("S,n",S,n,"gap",g,"signed splitting",e[1-p]-e[p],"right cost",e[p]-E0,"constant",d)
    if b%2==0:
        assert E0-1.e-8<=e[p]<=E0+2*d/3+1.e-8
        assert E1-d-1.e-8<=e[1-p]<=E1+d+1.e-8

def smooth(b,n):
    S=b/2
    M=basis(S)
    H=heisenberg(S,n).toarray()
    def bond(j,k):
        return -reduce(np.kron,[M[j]]+[M[0]]*(n-2)+[M[k]])
    U=bond(1,1)+bond(3,3); V=bond(1,3)-bond(3,1)
    times=np.linspace(-np.pi,np.pi,25)
    h=times[1]-times[0]
    E=np.array([np.cumsum(eigh(H+(np.cos(a)-1)*U+np.sin(a)*V,eigvals_only=True)[:5])/np.arange(1,6) for a in times])
    max2=np.max(np.diff(E,n=2,axis=0)/h**2)
    bound=S*(S+1)/n
    print('semiconcavity',S,n,'max difference',np.ptp(E,axis=0).max(),'max 2nd difference, bound',max2,bound)
    assert max2<=bound+1.e-9
    assert np.ptp(E,axis=0).max()<=np.pi**2/2*bound+1.e-10
if __name__=='__main__':
    for b,n in [(1,4),(1,6),(2,4),(2,6),(2,8),(2,10),(4,4),(4,6),(4,8),(6,4),(6,6)]:
        calc(b,n)
    for b,n in [(1,4),(1,6),(2,4),(3,4),(4,4)]:smooth(b,n)

"""Numerical checks of local insertions, two transfers, and the source normalization."""
import numpy as np
from scipy.linalg import eigh,eigvalsh
from math import comb
from itertools import product
from functools import reduce
from uv_checks import heisenberg
from doubling_checks import basis,tmat
from isolated_checks import fine_rows

def sphere():
    # Coherent spin anti-normal symbol at an even site. Average azimuth analytically.
    z,w=np.polynomial.legendre.leggauss(32)
    for m in (1,2,3,4,8,20):
        vals=[(m+1)*.5*np.dot(w,z*comb(m,i)*((1-z)/2)**i*((1+z)/2)**(m-i)) for i in range(m+1)]
        err=max(abs(vals-(m-2*np.arange(m+1))/(m+2)))
        print("m",m,"anti-normal spin symbol error",err)
        assert err<1.e-13
def insertion(S,b,J,l):
    h=np.array(list(product(range(4),repeat=J)))
    M=basis(S)
    B=M[3]/(1j*(S+1))
    t=np.zeros(len(h),dtype=complex)
    for i,row in enumerate(h):
        v=[M[j] for j in row]
        t[i]=np.trace(B@reduce(np.matmul,v[:l])@B@reduce(np.matmul,v[l:]))*(b/J)**(np.sum(row!=0)/2)
    assert np.max(abs(t.imag))<1.e-12
    combs=h[:,None,:]+h[None,:,:]
    bad=((h[:,None,:]>0)&(h[None,:,:]>0)).any(axis=2)
    combs[bad,:]=0
    F=t.real[combs@np.array([4**j for j in reversed(range(J))])]
    F[bad]=0.
    assert np.max(abs(F-F.T))<1.e-12
    return F
def columns(S,b,J,l):
    # compare a single marked column and four marked columns to the time argument
    F=insertion(S,b,J,l)
    T=tmat(S,b,J)
    Z=np.sum((T@T)**2)
    C=np.trace(F@T@T@T)/Z
    allcols=np.sum((F@F)**2)/Z
    e,Q=eigh(T)
    k=np.argmax(abs(e))
    p=abs(e[k])
    size=max(abs(eigvalsh(F)))
    C1=Q[:,k]@F@Q[:,k]/e[k]
    exc=sum((abs(e[i])/p)**2 for i in range(len(e)) if i!=k)
    assert abs(C-C1)<=2*(size/p)*exc+1.e-11
    M=basis(S)
    B=M[3]/(1j*(S+1))
    def bond(a):
        return b/J*sum(reduce(np.kron,[x if i in (a,(a+1)%4) else M[0] for i in range(4)]) for x in M[1:])
    v=[bond(a) for a in range(4)]
    Y=np.eye(len(v[0]))+sum(v)+v[0]@v[2]+v[1]@v[3]
    for A,c in [(reduce(np.kron,[B]+[M[0]]*3),C),(reduce(np.kron,[B]*4),allcols)]:
        ce=np.trace(A@np.linalg.matrix_power(Y,l)@A@np.linalg.matrix_power(Y,J-l))/Z
        assert abs(c-ce)<1.e-11
    print("S,b,J,slot",S,b,J,l,"C",C,"repeat/Z",allcols,"norm/W",size/p,"projection error",abs(C-C1))
    assert 0<=allcols<=1 and size**4<=Z
def gaps(S,n):
    # full single-site operator, diagonal basis with lowest weight last
    D=int(2*S+1)
    h=heisenberg(S,n).toarray()
    e,Q=eigh(h)
    e=e-e[0]
    O=np.kron(np.diag((S-np.arange(D))/(S+1)),np.eye(D**(n-1)))
    C=np.abs(Q.T@O@Q)**2
    assert C[0,0]<1.e-15
    for r in (.25,.5,1.0):
        z=lambda t:np.exp(-t*e)
        c0=lambda t:z(t)@C[0]
        ratio=c0(2*r)/c0(r)
        assert ratio<=np.exp(-r*e[1])+1.e-11
        t=12.
        c=z(t-r)@C@z(r)/z(t).sum()
        assert abs(c-c0(r))<=2*z(t/2)[1:].sum()+1.e-12
        print("n,S,r",n,S,r,"thermal error",abs(c-c0(r)),"C(2r)/C(r)",ratio,"exp(-r gap)",np.exp(-r*e[1]))
def relative_map():
    # old vector observable (q_i-q_o)/t which vanishes at alignment
    for L in (4,8,16,32,64):
        x=fine_rows(L)
        t=1.e-3
        a=x-np.roll(x,-1,axis=0)
        value=np.abs(np.expm1(1j*t*a))/t
        d=np.abs(a)
        print("L",L,"L times max relative map",L*max(value.max(),d.max()))
        assert L*max(value.max(),d.max())<6
def normalize():
    rng=np.random.default_rng(363)
    # model demonstration of extracting the same scalar from two separate sources
    for i in range(20):
        c=1+(.01*rng.normal()+.01j*rng.normal())
        x,y,z,u=rng.normal(size=4)
        e,f,h=1.e-3*(rng.normal(size=3)+1j*rng.normal(size=3))
        orig=(x+(c-1)*x+e)*(y+(c-1)*y+f)+h+u*c**2*z
        new=c**2*((x+e/c)*(y+f/c)+h/c**2+u*z)
        assert abs(orig-new)<1.e-12
    print("two-source extraction checks passed")
if __name__=='__main__':
    sphere()
    for j in (2,3,4):
        for S in (.5,1):
            columns(S,.45,j,1)
    gaps(1,4);gaps(.5,6)
    relative_map();normalize()


"""A block measurement on a small classical ring and the forward comparison of XXXI.

Auxiliary test only. The row quadrature uses the six octahedral directions,
which has exactly the required inversion but breaks continuous rotations.
"""
import numpy as np
from itertools import product
from math import log,exp
from numpy.linalg import norm
def one(m,b,w):
    D=np.r_[np.eye(3),-np.eye(3)]
    rows=D[list(product(range(6),repeat=m))]
    X=rows.reshape(len(rows),-1)
    Q=X@X.T
    P=(rows*np.roll(rows,-1,axis=1)).sum((1,2))
    K=np.exp(b*(Q-2*m+.5*(P[None,:]+P[:,None])))
    e,U=np.linalg.eigh(K)
    K/=e[-1]; e/=e[-1]
    assert e[0]>-1.e-11
    e[:-1]=np.maximum(e[:-1],0.)
    x=rows[:,0,2]
    # Block of two layers. Keep a non-symmetric block observable.
    B=K@((.9*x[:,None]+.1*x[None,:])*K)
    proj=U[:,-1]
    assert norm(B,2)<=1+1.e-12 and abs(proj@B@proj)<1.e-10
    a=U.T@B@U
    r=2; d=3
    R=(d-1)*r
    W=w-r*(1+d)
    assert W>=w//2
    s=sum(e[:-1]**(w//2))
    val=((a*a.T)*(e[:,None]**W)*(e[None,:]**R)).sum()/sum(e**w)
    lim=((a[-1,:]*a[:,-1])*e**R).sum()
    assert abs(lim)<=e[-2]**R+1.e-12
    assert abs(val)<=e[-2]**R+s+1.e-12
    print("columns",m,"beta",b,"height",w,"C",val,"long tail",s,"ratio^separation",e[-2]**R,"top term",lim)
    if val>.25 and s<1/32:
        assert e[-2]**R>1/8
        for t in (2,8,32):
            p=2*log(sum(e**t))-log(sum(e**(2*t)))
            assert p>=exp(-log(8)*t/R)/2-1.e-11
            print("time",t,"p",p,"lower",exp(-log(8)*t/R)/2)
def forward():
    rng=np.random.default_rng(154)
    peak=0.
    # v*g large. Work throughout with natural logarithms.
    G=33.;theta=1/512
    assert G*theta<log(2)/8
    for _ in range(10000):
        k=int(rng.integers(22,40));R=2.**k
        u=2.**np.ceil(np.log2(4*k)); v=theta*R
        assert u<=v/2
        g=rng.uniform(1,G)
        l=rng.uniform(-log(2)-v*g,log(2)-(v-u)*g)
        assert log(1.5)-log(2)*R/2 <=l-log(2)
        low=(-l-log(8))/v
        hi=(-l+log(2))/(v-u)
        err=max(abs(low-g),abs(hi-g))
        peak=max(peak,err*(v-u)/(u*G+log(16)))
        assert err<=(u*G+log(16))/(v-u)+1.e-12
    print("forward gap propagation max fraction of error bound",peak)
if __name__=="__main__":
    for m in (2,3):
        for b in (1.,1.5,1.85,2.,2.3):
            one(m,b,65536)
    forward()


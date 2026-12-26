"""Check checkerboard tensors, spatial realignment and Fourier sectors."""
import numpy as np
from scipy.linalg import expm
from itertools import product
from functools import reduce
from math import comb
from uv_checks import heisenberg

def tensorpow(G,b):
    return reduce(np.kron,[G]*b)
def shift(d,l):
    r=np.array(list(product(range(d),repeat=l)))
    return np.roll(r,1,axis=1)@(d**np.arange(l-1,-1,-1))
def sym(b):
    ids=np.arange(1<<b)
    t=(ids[:,None]>>np.arange(b)&1).sum(1)
    X=np.eye(1+b)[t]/np.sqrt([comb(b,j) for j in t])[:,None]
    # isometric embedding.
    return X

def pack(G,b,project=True):
    G=tensorpow(G,b)
    perm=np.arange(2*b).reshape(b,2).T.reshape(-1)
    idx=(np.arange(1<<(2*b))[:,None]>>np.arange(2*b-1,-1,-1)&1)
    p=idx@(2**(2*b-1-perm))
    # reorder from paired strand (x1,y1,x2,y2) to two sites (x1,x2,y1,y2)

    g=G[np.ix_(p,p)]
    if not project:return g
    X=sym(b);W=np.kron(X,X)
    return W.T@g@W

def weights(b,n,tau,phi=0.):
    d=b+1
    v=np.array([0,1,1,0])
    B=np.outer(v,v)
    I=np.eye(4)
    c=b*tau/2
    game=pack(I+c*B,b)
    left=tensorpow(game,n//2)
    q=shift(d,n)
    right=left[np.ix_(q,q)]
    occ=np.arange(len(q))//d**(n-1)
    right=right*np.exp(-1j*phi*(occ[:,None]-occ[None,:]))
    return left@right*np.exp(-n*tau*b*b/4)
def spatial(b,J,tau):
    v=np.array([0,1,1,0])
    B=np.outer(v,v)
    I=np.eye(4)
    c=b*tau/2
    C=pack(np.sqrt(c)*I+(np.sqrt(c+2)-np.sqrt(c))*B/2,b,False)
    X=sym(b);P=X@X.T
    C=np.kron(P,P)@C*np.exp(-tau*b*b/8)
    E=tensorpow(C,J)
    q=shift(2**b,2*J)
    F=E[np.ix_(q,q)]
    # swap role of even/odd pair grouping when taking the trace
    K=E.T@F
    K=K@K.T
    vals=np.arange(len(K))
    z=(vals[:,None]>>np.arange(2*b*J)&1).sum(axis=1)-b*J
    assert np.max(abs(K*(z[:,None]-z[None,:])))<1.e-11
    return K,z

def test(b,J,tau,n):
    K,z=spatial(b,J,tau)
    D=np.linalg.matrix_power(K,n//2)
    occ=np.arange(-b*J,b*J+1)
    tt=np.array([D.diagonal()[z==i].sum() for i in occ])
    Z0=sum(tt)
    p=np.max(np.linalg.eigvalsh(D))/Z0
    eps=(Z0-tt[b*J])/Z0
    assert 1-p<=eps+12*b*J*max(eps,0)**.25+1.e-9
    err=0.
    for ph in [0.,.47,np.pi,-.21]:
        A=weights(b,n,tau,ph)
        q=np.trace(np.linalg.matrix_power(A,J))
        r=np.exp(1j*ph*occ)@tt
        err=max(err,abs(q-r)/Z0)
        assert abs(q-r)<1.e-10*Z0
    print("cap,J,tau,n",b,J,tau,n,"relative error",err,"noncentral, missing largest",eps,1-p)

def tangent(b,n):
    H=heisenberg(b/2,n).toarray()
    r=np.array(list(product(range(b+1),repeat=n)))
    sign=(-1.)**r[:,::2].sum(1)
    H*=sign[:,None]*sign[None,:]
    enc=[]
    for t in [.01,.001,.0001]:
        f=weights(b,n,t)
        norm=np.linalg.norm(f-np.eye(len(f))+t*H)/t
        enc.append(norm)
    print('temporal derivative test',b,n,*enc)
    assert enc[-1]<.02*enc[0]

if __name__=='__main__':
    for b,J in [(1,1),(1,2),(1,3),(1,4),(2,1),(2,2),(3,1),(4,1)]:
        test(b,J,.22,4)
    for b in (1,2):test(b,2,.09,6)
    for b in (1,2,3,4):tangent(b,4)

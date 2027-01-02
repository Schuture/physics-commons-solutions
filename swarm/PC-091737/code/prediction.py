"""Numerical, not a proof. Run a small version of the sequential sampler.
A separate direct expansion computes the reference law and conditional errors.
"""
from itertools import product
from math import sqrt, factorial, prod
from collections import defaultdict
import numpy as np
from scipy.optimize import brentq

def radius(eta):
    def mean2(r2):
        u=sqrt(1-4*r2)
        return (1+u-2*u*u)/(6*(1+u))
    return sqrt(brentq(lambda r2:mean2(r2)-eta,eta,2*eta))
def countlaw(V,amps):
    """Multiply the independent creation polynomials directly."""
    m,n=V.shape
    F={(0,)*m:1}
    for a,(b,z) in enumerate(amps):
        G=defaultdict(complex)
        for x,t in F.items():
            G[x]+=b*t
            for i in range(m):
                y=x[:i]+(x[i]+1,)+x[i+1:]
                G[y]+=V[i,a]*t*z
        F=G
    law={x:abs(v)**2*prod(factorial(j) for j in x) for x,v in F.items()}
    assert abs(sum(law.values())-1)<2e-12
    return law
def ideal(V,eta):
    m,n=V.shape
    vec=[(1,0),(0,1)]
    p=defaultdict(float)
    for b in product((0,1),repeat=n):
        k=sum(b)
        for x,t in countlaw(V,[vec[i] for i in b]).items():
            p[x]+=eta**k*(1-eta)**(n-k)*t
    return p

def setup(V,eta,z):
    m,n=V.shape
    h=(abs(V)**2).sum(axis=1)
    beta=V@z
    d=eta**2*(h+n/m)
    Z=-(V*z**2)@V.T
    H=np.triu(abs(Z)**2,k=1).sum(axis=1)
    D=beta**2+np.diag(Z)
    return beta,d,Z,H,D

def nextprob(info,prefix):
    beta,d,Z,H,D=info
    i=len(prefix)
    t=beta[:i].conj()*(prefix-abs(beta[:i])**2)/(abs(beta[:i])**2+d[:i])
    L=beta[i]+Z[i,:i]@t
    p=np.array([1.,abs(L)**2+H[i],abs(D[i])**2/2])
    return p/sum(p)

def sample(V,eta,rng):
    """Simple floating point example of the all-device sampler."""
    m,n=V.shape
    z=radius(eta)*np.sqrt(rng.random(n))*np.exp(2j*np.pi*rng.random(n))
    perm=rng.permutation(m)
    info=setup(V[perm],eta,z)
    y=[]
    for _ in perm:y.append(rng.choice(3,p=nextprob(info,y)))
    return np.asarray(y)[np.argsort(perm)]

def check(V,eta,seed=123,reps=256):
    m,n=V.shape
    rng=np.random.default_rng(seed)
    p=ideal(V,eta)
    dif=defaultdict(float)
    R=radius(eta)
    saved=[]
    for _ in range(reps):
        perm=rng.permutation(m)
        U=V[perm]
        z=R*np.sqrt(rng.random(n))*np.exp(2j*np.pi*rng.random(n))
        info=setup(U,eta,z)
        s=np.sqrt((1+np.sqrt(1-4*abs(z)**2))/2)
        pure=countlaw(U,zip(s,z/s))
        P=defaultdict(float)
        for x,v in pure.items():
            for j in range(m+1):P[x[:j]]+=v
        Q={():1.}
        chain=0.
        for j in range(m):
            D={}
            for x,v in Q.items():
                pred=nextprob(info,x)
                for t in range(3):D[x+(t,)]=v*pred[t]
            Q=D
            for x,v in list(P.items()):
                if len(x)!=j or v<1e-25:continue
                pred=np.zeros(max(3,n+1))
                pred[:3]=nextprob(info,x)
                truth=np.array([P.get(x+(i,),0.)/v for i in range(len(pred))])
                chain+=v*sum((np.sqrt(pred)-np.sqrt(truth))**2)
        assert abs(sum(Q.values())-1)<1e-12
        tv=0.
        for x in set(Q)|set(pure):
            change=Q.get(x,0.)-pure.get(x,0.)
            tv+=abs(change)/2
            dif[tuple(np.array(x)[np.argsort(perm)])]+=change/reps
        assert tv<=10*sqrt(chain)+1e-11
        saved.append((tv,chain))
    estimate=sum(abs(t) for t in dif.values())/2
    print(m,n,eta,"mean conditional TV, chain, TV of mean signed difference",
          *[f"{v:.6g}" for v in (*np.mean(saved,axis=0),estimate)])
    # The optical law enters the error above by the mixture identity. Also
    # independently check the normalization and mean total of that law.
    assert abs(sum(p.values())-1)<1e-12
    assert abs(sum(sum(x)*v for x,v in p.items())-n*eta)<1e-12
if __name__=='__main__':
    U=np.fft.fft(np.eye(4),norm="ortho")
    for V in [np.eye(3),U[:,:3]]:
        for eta in [1/8,1/32]:check(V,eta)

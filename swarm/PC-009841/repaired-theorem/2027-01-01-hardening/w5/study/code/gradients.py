"""F2 and F12 at a fixed six-site marginal. Enumerate all 64 masks.
The variance quotient tests all functions of these six bits. Circuit
speed uses a two-row rotation, with symmetric differences only for scores.
"""
import numpy as np
from math import sqrt,sin,cos,exp,log
from functools import lru_cache
from optics import haar,realify
from truth import point

@lru_cache(None)
def setup(k,h):
    t=1<<h
    bits=(np.arange(t)[:,None]>>np.arange(h))&1
    adj=np.where(bits==0)
    i=adj[0]
    j=i+(1<<adj[1])
    dist=np.sum(bits[:,None,:]!=bits[None,:,:],axis=2)
    groups=[]
    dark=1-bits
    for r in range(1,h+1):
        idx=np.where(dark.sum(1)==r)[0]
        cols=np.nonzero(dark[idx])[1].reshape(-1,r)
        sel=(2*cols[:,:,None]+np.arange(2)).reshape(-1,2*r)
        groups.append((idx,sel))
    return bits,i,j,dist,groups

def probs(R,theta,D,groups):
    h=len(R)-1
    A=R[:h].copy()
    A[0]=cos(theta)*R[0]+sin(theta)*R[h]
    F=realify(A)
    S=np.eye(2*h)+(F*D)@F.T
    p=np.ones(1<<h)
    for idx,sel in groups:
        C=S[sel[:,:,None],sel[:,None,:]]
        p[idx]=np.exp(-np.linalg.slogdet(C)[1]/2)
    # Containment to exact support by subset inversion.
    for j in range(h):
        z=p.reshape(-1,2,1<<j)
        z[:,1]-=z[:,0]
    assert np.min(p)>0 and abs(p.sum()-1)<1e-11
    return p

def var(p,h):
    return p@((h-p@h)**2)

def sample(params,seed):
    a,nu,m=params
    k=round(a*m)
    h=6
    pt=point(a,nu)
    rng=np.random.default_rng(seed)
    bits,i,j,dist,groups=setup(k,h)
    R=haar(rng,m,h+1)[:k].conj().T
    D=np.tile([pt.lam/(1-pt.lam),-pt.lam/(1+pt.lam)],k)
    f=lambda ang:probs(R,ang,D,groups)
    p=f(0.)
    # Unordered edges have total weight p_i+p_j.
    W=np.zeros((len(p),len(p)))
    W[i,j]=p[i]+p[j]
    W+=W.T
    op=np.diag(W.sum(1))-W
    z=np.sqrt(p)
    op/=np.outer(z,z)
    vals=np.linalg.eigvalsh(op)
    assert abs(vals[0])<1e-6 and vals[1]>1
    G=1/vals[1]
    ref=np.where(bits,pt.p,pt.d).prod(1)
    eta=(m+1.)**(-4)
    noisy=((1-eta)**(h-dist)*eta**dist)@p
    loglik=np.log(noisy/ref)
    cost=np.sum(W[i,j]*(loglik[i]-loglik[j])**2)
    # Angle speed divided by sqrt(2) gives a unit-HS tangent. The exact
    # finite circuit distance uses the chord of the two eigenangles.
    t=1.e-2
    tv=.5*abs(f(t)-p).sum()/(2*sqrt(2)*sin(t/2))
    def score(step):
        diff=(f(step)-f(-step))/(2*step*sqrt(2))
        return np.sum(diff**2/p)
    score0=score(.0002)
    score1=score(.0001)
    return dict(graph=G,cap=(sqrt(1+nu)+sqrt(nu))**2,
                Bcost=var(p,loglik)/cost,logvar=var(p,loglik),speed=tv,
                bound=4*(1+nu),score=score1,scorebound=8*nu*(1+nu),
                discrepancy=abs(score1-score0),minp=p.min(),null=abs(vals[0]),
                score_scaled=score1*m,speed_scaled=tv*sqrt(m))

def design():
    for a,nu,ms in ((.1,1.,(50,100,200,400)),(.625,.32,(80,160,240,400)),(1.,1.,(50,100,200,400))):
        for m in ms:yield 720,(a,nu,m)

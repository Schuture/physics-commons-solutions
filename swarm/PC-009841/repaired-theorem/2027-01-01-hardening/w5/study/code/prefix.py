"""H.1 true Haar-averaged partial-prefix spectrum at arbitrary active rank.
Draw the optical photon split first. A two-row Fourier rejection step samples
the spectral tilt for exactly that split. No mask sampler at a specified U.
"""
import numpy as np
from math import sqrt,exp,lgamma,log
from functools import lru_cache
from edge import coh,spec
from truth import point
from optics import cn,haar

def binomial(n,l):
    if l==0 or l==n:return 1.
    return exp(lgamma(n+1)-lgamma(l+1)-lgamma(n-l+1)
               +l*log(l/n)+(n-l)*log(1-l/n))

@lru_cache(1024)
def phases(n):
    # next power of 2 strictly greater than n
    m=1<<n.bit_length()
    return np.exp((2j*np.pi/m)*np.arange(m))

def accept(z1,z2,n,l):
    phase=phases(n)
    # Arguments already include the two scalar weights. Divide out a global
    # factor before raising to n/2 to avoid underflow at high photon count.
    c=(z1@z1)+phase*(2*(z1@z2)+phase*(z2@z2))
    h=(c/max(abs(c)))**(n//2)
    p=abs(np.vdot(phase**l,h))**2/(len(h)*np.vdot(h,h).real)
    assert 0<=p<=1+1e-12
    return p

def proposal(rng,m,k,n,l):
    u,tau,ell=coh(rng,m,k,n)
    if l==0 or l==n:return u[:k,None],1.
    v=cn(rng,m)
    v-=u*np.vdot(u,v)
    v/=np.linalg.norm(v)
    c,s=sqrt(1-l/n),sqrt(l/n)
    x=c*u[:k]-s*v[:k]
    y=s*u[:k]+c*v[:k]
    p=accept(c*x,s*y,n,l)
    return np.c_[x,y],p

def draw(rng,m,k,n,l,h,b,om,return_rows=False):
    if not n:
        if return_rows: return haar(rng,m,k),np.r_[np.full(b,om),np.zeros(m-b)]
        return spec(haar(rng,m,k)[:b],np.full(b,om)),0,1.,0.
    assert k<=m-2 and k>=2 and n%2==0 and 0<=l<=n and b>0
    for t in range(1,100001):
        C,p=proposal(rng,m,k,n,l)
        if t==1: first=p
        if rng.random()<p:break
    else:raise RuntimeError('rejection cap')
    d=C.shape[1]
    top=[om] if n==l else [1.] if l==0 else [1.,om]
    W=np.r_[top,np.ones(h-int(n>l)),np.full(b-int(l>0),om)]
    V=haar(rng,m-d,k)
    vals,E=np.linalg.eigh(np.eye(d)-C.conj().T@C)
    assert vals.min()>-2.e-13
    B=(E/(1+np.sqrt(np.maximum(0.,vals))))@E.conj().T
    # Reject before extending to a high-dimensional frame.
    V=V-(V@C)@B@C.conj().T
    R=np.vstack([C.conj().T,V])
    if return_rows:return R,np.r_[W,np.zeros(m-b-h)]
    err=np.linalg.norm(R.conj().T@R-np.eye(k))
    return spec(R[:h+b],W),t,first,err

def sample(params,seed):
    a,nu,f,m=params
    rng=np.random.default_rng(seed)
    k=round(a*m)
    i=round(f*m)
    b=m-i
    assert abs(k-a*m)<1e-8 and abs(i-f*m)<1.e-8
    pt=point(a,nu)
    _,bstar,bplus,_=pt.edge(f)
    mid=.5*(bstar+bplus)
    n=2*rng.negative_binomial(k/2,1/(1+nu))
    l=rng.binomial(n,rng.beta(b,i))
    h=rng.hypergeometric(i,n-l-1,n-l) if n>l else 0
    lam,t,p,err=draw(rng,m,k,n,l,h,b,pt.om)
    pstar=binomial(n,l)
    g=lam[0]-bplus
    e=lam[1]-bstar
    return dict(n=n,l=l,h=h,edge=bstar,goal=bplus,first=lam[0],second=lam[1],
                lower=float(g<-.05),upper=float(g>.05),extra=float(e>.05),
                passed=float(lam[0]>mid>lam[1]),top_dev=abs(g),top_scale=g*sqrt(m),
                next_dev=abs(e),second_scale=e*m**(2/3),split_attempts=t,
                normalized_attempts=t*pstar if n>0 else 1.,
                first_prob=p,prob=pstar,prob_delta=p-pstar,ortho=err)
def design():
    for a,nu,f in ((.1,4.,.85),(.2,2.,.85),(.5,1.,.95),(.05,12.,.8)):
        for m,n in ((100,1600),(200,1400),(400,1200),(800,640)):
            yield n,(a,nu,f,m)
    for m in (1600,3200):
        yield 192,(.1,4.,.85,m)

def check():
    # Compare discrete Fourier probabilities to direct polynomial multiplication.
    rng=np.random.default_rng(102786)
    err=0.
    for n in range(2,74,2):
        for l in range(1,n):
            x=cn(rng,5)*sqrt(1-l/n)
            y=cn(rng,5)*sqrt(l/n)
            z=np.polynomial.polynomial.polypow([x@x,2*(x@y),y@y],n//2,maxpower=64)
            err=max(err,abs(accept(x,y,n,l)-abs(z[l])**2/np.vdot(z,z).real))
    print('1296 split Fourier ratios vs polynomial products, max absolute error',err)
    assert err<5e-12
    # For n=2, a complete and independent importance-weight calculation
    # conditional on the same group supports and photon split.
    m,k,b=10,4,3
    om=.47
    trials=5000
    for l in range(3):
        h=int(l<2)
        brute=[]; draws=[]
        for i in range(trials):
            U=haar(rng,m,k)
            R=U[:h+b]
            block=R@R.T
            # n-l photons in group 1 and l in group 2
            w=np.linalg.norm([block[:h,:h],block[:h,h:],block[h:,h:]][l])**2
            brute.append([w,*spec(R,np.r_[np.ones(h),np.full(b,om)])[:2]])
            vals,count,p,e=draw(rng,m,k,2,l,h,b,om)
            draws.append([count,*vals[:2]])
        brute=np.array(brute)
        draws=np.array(draws)
        direct=draws[:,1:].mean(axis=0)
        ref=np.average(brute[:,1:],weights=brute[:,0],axis=0)
        print('n=2, l=',l,'proposal count',draws[:,0].mean(),'direct',direct,'weighted Haar',ref)
        assert max(abs(direct-ref))<.025
if __name__=='__main__':check()

"""True prefix energies and linear fixed-point residual via H.1.
Only use block-rotation invariant tests. No nonlinear update is valid
for these twirled records. Compare I.3 for an exact residual identity.
"""
import numpy as np
from scipy.linalg import eigh
from optics import cp,realify
from truth import point,filt,norm2
from prefix import draw

def sample(params,seed):
    a,nu,f,m=params
    rng=np.random.default_rng(seed)
    k=round(a*m)
    i=round(f*m)
    b=m-i
    pt=point(a,nu)
    n=2*rng.negative_binomial(k/2,1/(1+nu))
    l=rng.binomial(n,rng.beta(b,i))
    h=rng.hypergeometric(i,n-l-1,n-l) if n>l else 0
    U,W=draw(rng,m,k,n,l,h,b,pt.om,return_rows=True)
    assert U.shape==(m,k) and len(W)==m
    r=h+b
    S=np.sqrt(W[:r,None])*U[:r]
    Q,T=np.linalg.qr(S)
    # Real symmetric eigenline of the reduced complex symmetric pair.
    B=realify(T@T.T)*np.tile([1.,-1.],len(T))
    N=len(B)
    lam,F=eigh(B,subset_by_index=[N-2,N-1])
    if lam[-2]>=lam[-1]-1.e-10: raise ArithmeticError('near-tie')
    v=np.r_[Q@cp(F[:,-1]),np.zeros(m-r)]
    q=pt.fixed(f,0,True)[0]
    z=f*q/(pt.rho+q)
    c=1-z
    gam=1-q
    M=np.where(W==1.,(1+pt.rho)/(pt.rho+q),np.where(W>0.,1.,0.))
    R=pt.d*(1-M)+gam*M
    w=(U@np.conj(U.conj().T@(np.sqrt(W)*v)))/R
    w*=np.sqrt(q/norm2(w))
    L=(pt.C-gam)/(z*pt.C+c*gam)
    residual=w-filt(U,(M-c)*w,L)
    left=z*pt.d*residual+c*gam*(residual-pt.lam*U@np.conj(U.conj().T@residual))
    diff=left-(1-pt.lam*lam[-1]/pt.om)*R*w
    assert np.sqrt(norm2(diff))<1e-10
    mass=np.array([np.sum(abs(w[W==0.])**2),np.sum(abs(w[W==1.])**2),np.sum(abs(w[W==pt.om])**2)])/(m*q)
    target=np.array([f*pt.d*(1-q),f*(1-pt.d*(1-q)),1-f])
    out=dict(q=q,err=np.sqrt(norm2(diff)),first=lam[-1]**2,
             rlin=np.sqrt(norm2(residual)/q),rlin_scaled=np.sqrt(norm2(residual)*m/q),
             total_error=np.sum(abs(mass-target)),gap=lam[-1]-lam[-2])
    for name,x,y in zip(('dark','click','unread'),mass,target):
        out[name]=x
        out[name+'_target']=y
        out[name+'_scaled']=abs(x-y)*np.sqrt(m)
    return out

def design():
    for a,nu,f in ((.1,4.,.85),(.2,2.,.85),(.5,1.,.95),(.05,12.,.8)):
        for m,n in ((100,1200),(200,1000),(400,800),(800,480)):
            yield n,(a,nu,f,m)
    for m in (1600,3200):yield 200,(.1,4.,.85,m)

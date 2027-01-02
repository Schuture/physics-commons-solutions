"""H numerical checks. Three different random laws, labeled explicitly."""
from functools import lru_cache
import numpy as np
from scipy.special import gammaln
from scipy.linalg import svdvals
from optics import realify,haar
from truth import point

def spec(R,W):
    S=R*np.sqrt(W)[:,None]
    # QR avoids forming a matrix with the full number of modes.
    if S.shape[0]>S.shape[1]: S=np.linalg.qr(S,mode='r')
    v=svdvals(S@S.T)**2
    return np.r_[v,np.zeros(2)]

def coh(rng,m,k,n):
    tau=rng.beta(k+n,m-k)
    D=rng.beta(1+n/2,(k-1)/2)
    ell=tau*np.sqrt(D)
    u=np.zeros(m,complex)
    u[0]=np.sqrt((tau+ell)/2)
    u[1]=1j*np.sqrt((tau-ell)/2)
    u[k]=np.sqrt(1-tau)
    return u,tau,ell

def finite(rng,m,k,nu):
    N=rng.negative_binomial(k/2,1/(1+nu))
    n=2*N
    if n==0: return n,0,np.zeros(2)
    h=rng.hypergeometric(m,n-1,n)
    u,tau,_=coh(rng,m,k,n)
    u=u[:k]
    V=haar(rng,m-1,k)[:h-1]
    R=np.vstack([u.conj(),V-(V@u)[:,None]*u[None,:].conj()/(1+np.sqrt(1-tau))])
    return n,h,spec(R,np.ones(h))

@lru_cache(None)
def split(n,h,b,om):
    l=np.arange(n+1)
    F=lambda k,x:gammaln(k+x)-gammaln(k)-gammaln(x+1)
    logp=F(h,n-l)+F(b,l)+l*np.log(om)
    w=np.exp(logp-logp.max())
    return w/w.sum()

def tilted(rng,m,k,h,b,pt,ts,lower,extra):
    # Joint coherent tilt. u is U^* y and V maps a basis of y^perp
    # in the support into u^perp. The first vector of the complement
    # lies in the plane of y's two nonzero components if b>0.
    n=2*round(pt.rho*m/2)
    u,tau,ell=coh(rng,m,k,n)
    I=np.array([0,1,k])
    T=np.eye(m,dtype=complex)
    T[np.ix_(I,I)]=np.linalg.qr(u[I,None],mode='complete')[0]
    V=T[:,1:]@haar(rng,m-1,h+b-1)
    R=np.c_[u,V][:k].conj().T
    if b:
        weights=split(n,h,b,pt.om)
        l=rng.choice(n+1,p=weights)
        r=rng.beta(b+l,h+n-l)
        s=np.sqrt(pt.om*r/(1-r+pt.om*r))
        c=np.sqrt(1-s*s)
        R[:2]=np.array([[c,-s],[s,c]])@R[:2]
        W=np.r_[1.,pt.om,np.ones(h-1),np.full(b-1,pt.om)]
    else: W=np.ones(h)
    lam=spec(R,W)
    out=dict(tilt_top=lam[0],tilt_second=lam[1],tau=tau,ell=ell,
             tilt_alert=float(lam[1]>ts*ts),tilt_low=float(lam[0]<lower))
    if not extra or not b: return out
    # Margins for the hyperplane and its scalar approximation. No
    # truncation of H0^{-1} is made, singular exceptions stay in statistics.
    K=np.repeat(np.r_[np.ones(h),np.full(b-1,1/pt.om)],2)
    Vr=realify(V)
    signs=np.tile([1.,-1.],k)
    A=Vr[:2*k]
    H=ts*np.diag(K)-(A.T*signs)@A
    H0=ts*np.diag(K)-(A[6:].T*signs[6:])@A[6:]
    eig=np.linalg.eigvalsh
    out['gapH']=eig(H)[0]
    out['gapH0']=eig(H0)[0]
    ids=np.r_[0:6,2*k:2*k+2]
    Wd=Vr[ids]
    Ad=np.diag(np.r_[signs[:6],0.,0.])
    U=realify(u[:,None])[ids]
    Pi=np.eye(8)-U@U.T
    if out['gapH']>1.e-8 and out['gapH0']>1.e-8:
        M=Wd@np.linalg.solve(H0,Wd.T)
        aM=np.trace(M)/6
        P=Ad@np.linalg.inv(np.eye(8)-M@Ad)
        sch=U.T@P@U
        val=sch[1,1]
        if abs(1-aM)>1.e-6:
            J=(tau-ell)/2/(1-aM)-(tau+ell)/2/(1+aM)
            est=J/(1+aM*J)
            out['iu_discrepancy']=abs(val-est)
        out.update(c_m=aM,c_err=np.linalg.norm(M-aM*Pi,2),hyper_margin=ts-val,
                   hyper_fail=float(val>ts),real_margin=sch[0,0]-ts,
                   cross=abs(sch[1,0]))
    return out

def sample(params,seed):
    alpha,nu,f,m=params
    rng=np.random.default_rng(seed)
    pt=point(alpha,nu)
    k=round(alpha*m)
    i=round(f*m)
    h,b=round(i*pt.p),m-i
    xstar,bmin,bplus,xminus=pt.edge(f)
    test=bmin+.4*(1-bmin)
    cap=(test+bmin)/2
    x=xminus(test)
    U=haar(rng,m,k)
    W=np.r_[np.ones(h),np.full(b,pt.om),np.zeros(m-h-b)]
    l=spec(U,W)
    capped=np.minimum(l,cap)
    trace=np.sum(capped/(test-capped))/m
    margin=.5*(bmin+bplus)
    out=dict(top=l[0],edge=bmin,pred=bplus,gap=bplus-bmin,haar_alert=float(l[0]>margin),
             trace=trace,trace_target=x,trace_err=abs(trace-x),mtrace=m*(trace-x),
             haar_dev=l[0]-bmin,haar_scale=m**(2/3)*(l[0]-bmin),
             clip_hit=float(l[0]>=cap))
    out.update(tilted(rng,m,k,h,b,pt,np.sqrt(margin),margin,seed[-1]<80))
    out.update(ell_target=np.sqrt(pt.rho*(pt.alpha+pt.rho))/(1+pt.rho),
               tau_target=(pt.alpha+pt.rho)/(1+pt.rho))
    if f==1.:
        n,h,lam=finite(rng,m,k,nu)
        out.update(true_top=lam[0],true_second=lam[1],true_above=float(lam[1]>margin),
                   true_close=float(abs(lam[0]-bplus)<.05),
                   true_gap=float(lam[0]>margin>lam[1]),n=n,h=h)
    return out

def design():
    for a,nu,f in [(.1,4.,.85),(.1,4.,1.),(.2,2.,.85),(.2,2.,1.),(.5,1.,1.),(.05,12.,1.)]:
        for m,n in ((100,600),(200,500),(400,400)):
            yield n,(a,nu,f,m)
    for m in (800,1600):
        yield 100,(.1,4.,1.,m)
if __name__=='__main__':
    for i,(n,cfg) in enumerate(design()):
        if cfg[3]<=100: print(cfg,sample(cfg,[321,i]))

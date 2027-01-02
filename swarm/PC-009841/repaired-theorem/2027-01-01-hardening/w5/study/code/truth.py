"""True records via the finite subset sampler. Keep aborts. No retrying."""
from math import log
from functools import lru_cache
import numpy as np
from scipy.special import gammaln as lg,logsumexp
from optics import Data,Abort,cn,cp,realify,haar
from theory import Point

def norm2(x): return np.vdot(x,x).real/x.size

def filt(U,x,L):
    u=U.conj().T@x
    return L[2]*x+U@((L[0]-L[2])*u.real+1j*(L[1]-L[2])*u.imag)

def step(U,click,pt,w,q,f,g=0.,Z=None,linear=False):
    m=len(w)
    i,j=round(m*f),round(m*g)
    qn,z,L=pt.update(q,f,g,linear)
    B=w.copy()
    B[:i]=0
    I=np.nonzero(click[:i])[0]
    if linear:
        B[I]=w[I]*(1+pt.rho)/(pt.rho+q)
    else:
        B[I]=w[I]/(1-pt.d/(1-q)*np.exp(-abs(w[I])**2/(1-q)))
    if j: B[-j:]=Z
    B-=(1-z)*w
    return filt(U,B,L),qn

def residual(U,click,pt,w):
    st=pt.field()
    q,c,L=st['q'],st['c'],st['L']
    B=click*w/(1-pt.d/(1-q)*np.exp(-abs(w)**2/(1-q)))-c*w
    return w-filt(U,B,L)

def pilot(U,click,pt,f,jmax=5):
    m,k=U.shape
    i=round(f*m)
    W=np.full(m,pt.om)
    W[:i]=click[:i]
    q=pt.fixed(f,0,True)[0]
    # Nonzero eigenpairs via the column space (realified).
    R=np.sqrt(W)[:,None]*U
    if not np.any(W): return np.zeros(m,complex),dict(top=0.,second=0.,fallback=1.)
    T,V=np.linalg.qr(realify(R))
    X=(V*np.tile([1.,-1.],k))@V.T
    la,vec=np.linalg.eigh(X)
    top=la[-1]
    v=cp(T@vec[:,-1])
    assert top>0
    H=U@np.conj(U.conj().T@(np.sqrt(W)*v))
    M=np.ones(m)
    M[:i]=click[:i]*((1+pt.rho)/(pt.rho+q))
    Rinv=1/(pt.d*(1-M)+(1-q)*M)
    w=Rinv*H
    w*=np.sqrt(q/norm2(w))
    gap=pt.edge(f)[2]-pt.edge(f)[1]
    res=dict(top=top**2,second=max(la[-2],0.)**2,
             target_top=pt.edge(f)[2],edge=pt.edge(f)[1],
             large_gap=float(top**2-max(la[-2],0.)**2>gap/2),
             pilot_vmass=np.max(abs(v)**2),pilot_image_max=np.max(abs(H)**2))
    for j in range(jmax+1):
        wn,qn=step(U,click,pt,w,q,f)
        if j in (0,1,3,jmax):
            # Bounded Gaussian and marked statistic E exp(-|A|^2/q).
            res.update({f'q{j}':q,f'energy{j}':norm2(w),f'move{j}':norm2(w-wn),
                        f'full_res{j}':np.sqrt(norm2(residual(U,click,pt,w))),
                        f'G{j}':np.mean(np.exp(-abs(w[:i])**2/q)),
                        f'mark{j}':np.mean(np.exp(-abs(w[:i])**2/q)*(~click[:i])),
                        f'mark_target{j}':pt.d/(2-q),f'q_out{j}':norm2(w[i:])})
        if j<jmax: w,q=wn,qn
    return w,res

@lru_cache(None)
def logmask(m,k,nu,h):
    # C1, in the range used here the omitted n>=4000 terms are negligible.
    if h==0: return -k/2*log(1+nu)
    n=2*np.arange((h+1)//2,2000)
    a=k/2
    w=lg(n/2+a)-lg(a)-lg(1+n/2)-a*np.log1p(nu)+(n/2)*log(nu/(1+nu))
    return logsumexp(w+lg(n)-lg(h)-lg(n-h+1)-lg(m+n)+lg(m)+lg(n+1))

def mixed(ex,out):
    n=ex.m
    f=ex.bits/n
    g=ex.het/n
    s=ex.bits
    r=s//2
    pt=ex.pt
    b=n-ex.het-s
    J=slice(s,n-ex.het)
    q,z=pt.fixed(f,g)
    p0,u,T=ex.logmass(s,ex.C,True)
    v=np.sqrt(pt.d/2)*cp(u)
    C=pt.d/2*(T[::2,::2]+T[1::2,1::2]+1j*(T[1::2,::2]-T[::2,1::2]))
    qhat=norm2(v)
    qtrim=min(qhat,pt.p)
    true_dark=np.exp(ex.logmass(s+1,ex.C)-p0)
    pred=pt.d/(1-qtrim)*np.exp(-abs(v[0])**2/(1-qtrim))
    _,uc,_=ex.logmass(r,[i for i in ex.C if i<r],True)
    vc=np.sqrt(pt.d/2)*cp(uc)[s-r:]
    spec=np.linalg.eigvalsh(C)
    out.update(postQ=qhat,targetQ=q,postExcess=max(0,qhat-pt.p),cov_floor=spec[0]-pt.d,
               postTraceError=abs(qhat+spec.mean()-1),corr2=np.mean(abs(C)**2),
               corr_scale=np.mean(abs(C)**2)*b,maxev_scale=spec[-1]/b,
               dark=true_dark,dark_pred=pred,dark_abs=abs(true_dark-pred),
               dark_sqrtm=np.sqrt(n)*abs(true_dark-pred),postNested=norm2(v-vc),
               targetNested=q-pt.fixed(r/n,g)[0])
    A=Ac=np.zeros(n,complex)
    qi=qc=0.
    for j in range(1,6):
        A,qi=step(ex.U,ex.click,pt,A,qi,f,g,ex.Z[-ex.het:],linear=(j==1))
        Ac,qc=step(ex.U,ex.click,pt,Ac,qc,r/n,g,ex.Z[-ex.het:],linear=(j==1))
        if j in (1,2,5):
            out.update({f'energy{j}':norm2(A),f'target{j}':qi,
                        f'unread_error{j}':norm2(A[J]-v),f'target_error{j}':q-qi,
                        f'posterior_overlap{j}':(np.vdot(v,A[J]).real/b),
                        f'bit_mark{j}':np.mean(np.exp(-abs(A[:s])**2/qi)*(~ex.click[:s])),
                        f'mark_target{j}':pt.d/(2-qi),
                        f'delta_out{j}':norm2(A[J]-Ac[J]),
                        f'delta_all{j}':norm2(A-Ac),
                        f'delta_in{j}':norm2(A[:s]-Ac[:s])})

@lru_cache(None)
def point(a,nu): return Point(a,nu)

@lru_cache(None)
def info(a,nu,f,g): return point(a,nu).info(f,g)

def sample(params,seed,repair=False):
    a,nu,m,f,g,cap=params
    rng=np.random.default_rng(seed)
    pt=point(a,nu)
    k=round(a*m)
    assert abs(k-a*m)<1e-10
    U=haar(rng,m,k)
    ex=Data(rng,U,pt,round(m*f),round(m*g),cap)
    ex.repair=repair
    out=dict(loghet=ex.loghet/m,het_target=info(a,nu,0.,g))
    try:
        ex.sample()
        h=len(ex.C)
        out.update(h=h,logratio=ex.logratio/m,target_info=info(a,nu,f,g),
                   h_target=ex.bits*pt.p,rev=ex.rev)
        if g:
            mixed(ex,out)
        else:
            out.update(maskinfo=(ex.logratio+h*log(pt.p)+(m-h)*log(pt.d)-logmask(m,k,nu,h))/m)
            w,p1=pilot(U,ex.click,pt,.9)
            v,p2=pilot(U,ex.click,pt,.8)
            out.update(**p1)
            out['pilot_dist']=min(norm2(w+v),norm2(w-v))
    except Abort as exc:
        return dict(abort=str(exc),loghet=ex.loghet/m,het_target=info(a,nu,0.,g),bad=ex.bad)
    if repair: out['reruns']=ex.reruns
    return dict(abort='ok',bad=ex.bad,**out)

if __name__=='__main__':
    for pars in [(.02,.8,100,1.,0.,14),(.1,1.,100,.2,.3,16)]:
        print(sample(pars,912))

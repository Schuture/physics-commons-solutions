"""Numerical checks of the local curl completion VI.7, VI.6 on real aliases.
Each sampled momentum lies off both coordinate planes. For a zero input
component the continuous formulas use the prescribed quadratic jet instead.
The tests include cardinal interpolation as well as the corrected lift.
"""
import numpy as np
from numpy.linalg import norm
from free_checks import bump
from uv_checks import symbols

def adj(x): return x.swapaxes(-2,-1).conj()
def prod(x,y): return x[...,None]*y[...,None,:]
def curl(d): return np.stack([-d[...,1],d[...,0]],axis=-1)
def root(x):
    e,v=np.linalg.eigh(x)
    assert e.min()>0
    return (v*np.sqrt(e)[...,None,:])@adj(v)

def radial(k,M):
    if M==1: return np.sum(4*np.sin(k/2)**2,axis=-1)
    return symbols(k[...,0],k[...,1],.5/M)[-1]

lift=.1
def energy(k,K,H,V,coeff):
    d=np.expm1(1j*k)
    a=abs(d)**2
    f0=(K+H-V)/2
    f1=(K+V-H)/2
    a0=np.divide(f0,a[...,0],out=np.full_like(f0,coeff[0]),where=a[...,0]>1.e-24)
    a1=np.divide(f1,a[...,1],out=np.full_like(f1,coeff[1]),where=a[...,1]>1.e-24)
    w=curl(d)
    x=np.stack([a0,a1],axis=-1)[...,None]*np.eye(2)+lift*prod(w.conj(),w)
    assert norm(adj(d[...,None])@x@d[...,None]-K[...,None,None])<1.e-8
    return x

def test(L,M,p,lam=100.,stress=False):
    widths=np.array([L,L*M])
    size=widths.prod()
    wk=[bump(l,l//2 if M>1 else (l-1)/2) for l in widths]
    grid=np.moveaxis(np.indices(widths),0,-1).reshape(size,2)
    def data(p):
        k=(p+grid*2*np.pi)/widths
        Q=np.ones(size,dtype=complex)
        for j in range(2):
            Q*=(np.exp(1j*np.outer((p[j]+np.arange(widths[j])*2*np.pi)/widths[j],np.arange(widths[j])))@wk[j])[grid[:,j]]
        K=radial(k,M)
        Kp=1/(1+(abs(Q)**2/K).sum()/size) if np.any(p!=0) else 0.
        return k,Q,K,Kp
    def Bp(p,Kp):
        return energy(p,Kp,data(p*[1,0])[-1],data(p*[0,1])[-1],[1.,1.])
    def first(p):
        k,Q,K,Kp=data(p)
        P=Q.conj()*Kp/size/K
        d=np.expm1(1j*k); w=curl(d)
        dp=np.expm1(1j*p)
        B=energy(k,K,radial(k*[1,0],M),radial(k*[0,1],M),widths**2/size)
        B1=Bp(p,Kp)
        Om=np.stack([np.exp(1j*np.outer((p[j]+np.arange(widths[j])*2*np.pi)/widths[j],np.arange(widths[j]))).sum(axis=1)[grid[:,j]]
                     for j in range(2)],axis=1)
        T0=np.eye(2)*(Om*Q[:,None]).conj()[:,:,None]/size
        r=(B@d[...,None])[:,:,0]*P[:,None]-T0@(B1@dp)
        eta=np.sum(w*r,axis=1)/np.sum(abs(w)**2,axis=1)
        assert norm(r-w.conj()*eta[:,None])<1.e-8
        return eta,k,Q,Kp,P,d,dp,B,B1,T0
    eta,k,Q,Kp,P,d,dp,B,B1,T0=first(p)
    sample=first(p*[0,1])[0].reshape(tuple(widths))
    theta=(np.arange(L)*2*np.pi+p[0])[:,None]-np.arange(L)[None,:]*2*np.pi
    weights=(np.sin(theta/2)/(L*np.sin(theta/(2*L))))**10
    interp=(weights@sample).ravel()
    H=np.stack([(eta-interp)/dp[0],interp/dp[1]],axis=-1)
    w=curl(d); wp=curl(dp)
    T=T0+prod(w.conj(),H)@np.linalg.inv(B1)
    r1=norm(size*adj(T)@d[...,None]-Q[:,None,None]*dp[None,:,None])
    r2=norm(T@(B1@dp)-(B@d[...,None])[:,:,0]*P[:,None])
    assert max(r1,r2)<1.e-7
    assert min(np.linalg.eigvalsh(B).min(),np.linalg.eigvalsh(B1).min())>1.e-6
    ib=np.linalg.inv(B);ib1=np.linalg.inv(B1)
    U=ib1-size*(adj(T)@ib@T).sum(axis=0)-prod(dp,dp.conj())
    f=wp@ib1
    y=(w[:,None,:]@ib@T).reshape(size,2)
    normsq=norm(f)**2
    c=(f@U@f.conj()).real/normsq**2
    d0=size*norm(y)**2/normsq
    assert norm(U-c*prod(f.conj(),f))<1.e-8
    assert norm(y@(B1@dp))<1.e-9
    ii=ib+lam*ib@prod(w.conj(),w)@ib
    jj=ib1+lam*ib1@prod(wp.conj(),wp)@ib1
    Bmod=np.linalg.inv(ii);Cmod=np.linalg.inv(jj)
    defect=jj-size*(adj(T)@ii@T).sum(axis=0)-prod(dp,dp.conj())
    predicted=c+lam*(1-d0)
    assert norm(defect-predicted*prod(f.conj(),f))<2.e-7
    if stress:
        print("trial with larger preliminary curl, L, uncorrected coefficient, leakage, corrected coefficient",L,c,d0,predicted)
        if predicted<=0 or d0>=1:return
    assert predicted>0 and d0<1
    g=wp@jj
    D2=predicted*normsq/norm(g)**2
    lo=min(np.linalg.eigvalsh(Bmod).min(),np.linalg.eigvalsh(Cmod).min())
    c0=1.e-7
    assert c0<lo
    def stack(a):
        return np.concatenate((np.sqrt(c0)*np.broadcast_to(np.eye(2),a.shape),
                               root(a-c0*np.eye(2))),axis=-2)
    A=stack(Bmod);Ap=stack(Cmod)
    X=A@d[...,None];Xp=Ap@dp[:,None]
    mf=A@ii@T@adj(Ap)
    mc=dp.conj()[None,:]@adj(Ap)
    ns=np.eye(4)-Ap@jj@adj(Ap)
    nf=np.sqrt(D2)*g[None,:]@adj(Ap)
    defects=[norm(size*(adj(mf)@mf).sum(axis=0)+adj(mc)@mc+adj(ns)@ns+adj(nf)@nf-np.eye(4)),
             norm(ns@Xp),norm(nf@Xp),norm(adj(mc)-Xp),
             norm(mf@Xp-X*P[:,None,None]),norm(mc@Xp-Kp),
             norm(size*adj(mf)@X-Xp*Q[:,None,None])]
    assert max(defects)<5.e-6
    return np.array([r1,r2,c,d0,L**2*d0,predicted,lo,max(defects)])

if __name__=='__main__':
    for M in [1,2,3]:
        for L in [8,16,32,48]:
            rows=np.stack([test(L,M,p) for p in np.array([[.41,-.22],[1.4,.67],
                              [.911,1.571],[-2.5,-3.043],[2.999,-1.711]])])
            print('M,L',M,L,'max T residual %.4g, max |curl coefficient| %.6g, max curl leakage %.6g, max scaled leakage %.6g, min new coefficient %.6g, min lift %.6g, max isometry residual %.4g'%(
                rows[:,:2].max(),abs(rows[:,2]).max(),rows[:,3].max(),rows[:,4].max(),
                rows[:,5].min(),rows[:,6].min(),rows[:,7].max()))


    # With the larger coefficient in the *preliminary* lift, the order
    # in which the correction and L are taken matters noticeably.
    lift=4.
    for L in [16,32,64,128,256,384]:
        x=test(L,1,np.array([-2.5,-3.043]),lam=10000.,stress=True)
    assert x is not None
    print("last maximum isometry residual",x[-1])

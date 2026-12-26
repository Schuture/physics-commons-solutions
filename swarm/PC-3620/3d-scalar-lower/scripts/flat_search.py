"""Numerical exploration of flattening exact finite-gap orbits by phase choice.

Gauss-Chebyshev quadrature in period_tuning.py sets the edge positions.
Here the Abel map is integrated by a Fourier series in each coordinate;
the inverse and gradient are evaluated by Lagrange interpolation. This
is floating-point experimental code, not a certificate.
"""
import sys
import numpy as np
from scipy.optimize import minimize
from scipy.special import logsumexp
from period_tuning import Spectrum, grid, integrate, pi


class Orbit:
    def __init__(self,s,coeffs=22):
        self.s=s
        n=s.n
        N=2*coeffs+2
        mat=[]
        for v in range(N):
            t=np.cos(v*2*pi/N)
            x=s.m+0.5*s.g*t
            mat.append(s.ratio(x,s.m)*s.base(x))
        spec=np.fft.rfft(mat,axis=0).real*(2./N)
        self.H=s.H
        self.freq=np.arange(1,coeffs+1)
        self.coef=spec[1:-1]/self.freq[:,None,None]
        self.C=self.coef.transpose(0,2,1).reshape(-1,n)
        self.Minv=np.linalg.inv(self.H)
        self.n=n

    def abel(self,p):
        vals=np.sin(self.freq[None,:,None]*p[:,None,:])
        return p+(vals.reshape(len(p),-1)@self.C)@self.Minv.T

    def abelprime_inv(self,p):
        s=self.s
        m=s.m
        x=m+0.5*s.g*np.cos(p)
        diff=np.where(s.I,1.,x[:,:,None]-m)
        c2=np.prod(((diff-.5*s.g)/(x[:,:,None]-x[:,None,:]+s.I))*
                   ((diff+.5*s.g)/(x[:,:,None]-x[:,None,:]+s.I)),axis=-1)
        c=np.sqrt(x*c2/(1-(.5*s.g)**2))
        denom=m[:,None]-m+s.I
        prod=np.prod(np.where(s.I,1.,(m[:,None]-x[:,None,:]+s.I)/denom),axis=-1)
        Q=np.where(s.I,1.,(x-m)[:,None,:]/diff)
        return c[:,:,None]*(Q*prod[:,None,:])

    def inverse(self,a,init=None,tol=2.e-10,iters=40):
        p=a.copy() if init is None else init.copy()
        for k in range(iters+1):
            err=self.abel(p)-a
            size=np.amax(abs(err),axis=1)
            if size.max()<=tol: return p
            active=size>tol
            P=p[active,:]
            v=self.abelprime_inv(P)
            change=(v@(err[active,:]@self.H.T)[:,:,None])[:,:,0]
            fac=np.maximum(1.,abs(change).max(axis=1)/1.6)
            p[active]=P-change/fac[:,None]
        raise RuntimeError(f'continued Newton failure {size.max():.3g} in {active.sum()} samples')

    def valgrad(self,a,init=None,tol=2.e-10):
        p=self.inverse(a,init,tol=tol)
        value=-np.cos(p)@self.s.g
        grad=((np.sin(p)*self.s.g)[:,None,:]@self.abelprime_inv(p))[:,0,:]@self.H
        return value,grad,p

    def batched(self,a,init=None,tol=2.e-10,size=128):
        parts=[self.valgrad(a[i:i+size],None if init is None else init[i:i+size],tol=tol)
               for i in range(0,a.shape[0],size)]
        return tuple(np.vstack(v) if v[0].ndim==2 else np.concatenate(v) for v in zip(*parts))


def inverse_tests():
    rng=np.random.default_rng(216)
    for n in (3,7,16,32,64):
        s=Spectrum(*grid(n))
        orb=Orbit(s,32)
        p=rng.random((100,n))*2*pi
        a=orb.abel(p)
        Jinv=orb.abelprime_inv(p)
        err=0
        for pp,J in zip(p,Jinv):
            x=s.m+.5*s.g*np.cos(pp)
            err=max(err,np.max(abs(J@(s.ratio(x,s.m)*s.base(x))-s.I)))
        assert err<1.e-10
        q,D,p2=orb.valgrad(a)
        diff=np.amax(abs(p2-p))
        assert diff<1.e-8
        q1=orb.valgrad(a+1.e-5*s.omega,p2)[0]
        q2=orb.valgrad(a-1.e-5*s.omega,p2)[0]
        d1=max(abs((q1-q2)/(2.e-5)-D@s.omega))
        d2=max(abs(D@s.omega-np.sum(np.sin(p2)*s.g*np.array([s.phi_speed(v) for v in p2]),axis=1)))
        print('n=%d inverse matrices %.4g angle error %.4g velocity error (two methods) %.4g %.4g'%(n,err,diff,d1,d2))
        assert d1<1.e-5 and d2<1.e-8


def limits(s):
    # permitted bands [left_i,right_i], plus [left_n,infinity)
    left=np.r_[0.,s.b]
    right=s.a
    # find max right endpoint with i+j+k < n, and min left with i+j+k >= n
    n=s.n
    low=-1
    high=2
    for i in range(n):
        low=max(low,right[i]+np.max(right[:n-i]+right[:n-i][::-1]))
        high=min(high,left[i]+np.min(left[:n-i+1]+left[:n-i+1][::-1]))
    return low,high


def optimize(n,c,r,seed,passes=50,dx=.65):
    rng=np.random.default_rng(seed)
    P=c*n
    s,turns,err=integrate(*grid(n,r),P,steps=3,quad=36)
    print(f'n={n} c={c} r={r} P={P} period err={P*err:.5g}')
    low,high=limits(s)
    print(f'gap [{low:.9g},{high:.9g}] normalized width={n*(high-low):.6g}')
    orb=Orbit(s,16)
    t=np.linspace(0,P,int(np.ceil(P/dx)),endpoint=False)
    z=(t[:,None]*s.omega)%(2*pi)
    x=rng.random(n)*2*pi
    # Cache previous evaluation to speed up inversion.
    rootn=np.sqrt(n)
    def obj(u,eps):
        q,D,p=orb.batched(z+u,init=obj.prev,tol=3.e-9)
        obj.prev=p
        vals=np.vstack([q,-q])*rootn
        logsum=logsumexp(vals/eps,axis=1)
        weights=np.exp(vals/eps-logsum[:,None])
        grad=(weights[0]-weights[1])@D*rootn
        return eps*logsum.sum(), grad, q.min(), q.max()

    obj.prev=None
    oldlo,oldhi=obj(x,.03)[2:]
    print('initial',oldlo, oldhi, 'scaled half range',.5*(oldhi-oldlo)*rootn)
    for eps in (.04,.009,.002):
        opt=minimize(lambda u:obj(u,eps)[:2],x,jac=True,method='L-BFGS-B',
                     options={'maxiter':passes,'ftol':1.e-10,'maxls':20})
        x=opt.x
        a,b=obj(x,eps)[2:]
        print(f'pass {eps} samples={len(t)} iterations={opt.nit} sample range={a:.7g}..{b:.7g} scaled half range={(b-a)*rootn/2:.7g}',flush=True)
    # Recompute accurately at much finer mesh.
    orb=Orbit(s,32)
    TT=np.linspace(0,P,int(np.ceil(P/.055)),endpoint=False)
    a0=3
    b0=-3
    for i in range(0,len(TT),512):
        q,D,p=orb.batched((TT[i:i+512,None]*s.omega)%(2*pi)+x,tol=2.e-11)
        a0=min(a0,q.min())
        b0=max(b0,q.max())
    shift=(b0+a0)/2
    lam=(low+high)/2-3*shift
    delta=1.5*(b0-a0)/lam
    print(f'fine sampled range={a0:.9g}..{b0:.9g} scaled half range={(b0-a0)*rootn/2:.7g} delta needed~{delta:.7g} lambda~{lam:.8g} guaranteed-formula width~{(high-low)/(1+delta)/lam:.6g}')
    print('alpha', ' '.join(f'{v:.10g}' for v in x))
    return x


if __name__=='__main__':
    if len(sys.argv)==1:
        inverse_tests()
    else:
        optimize(int(sys.argv[1]),float(sys.argv[2]),float(sys.argv[3]),
                 int(sys.argv[4]),int(sys.argv[5]),float(sys.argv[6]))

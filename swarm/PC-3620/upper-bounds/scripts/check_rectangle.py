#!/usr/bin/env python3
"""Tests of directional transport, the tilted angular averages and power balances."""
import os
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[k]='1'
import numpy as np
import scipy.linalg as la
from scipy.integrate import quad
rng=np.random.default_rng(36717041)
stats={}
def ck(k,x,y):
    z=np.asarray(x)/y
    assert np.all(np.isfinite(z)) and z.max()<=1+2.e-8,(k,z.max())
    n,u=stats.get(k,(0,0))
    stats[k]=(n+z.size,max(u,float(z.max())))
def eq(k,x,y):
    ck(k,abs(np.asarray(x)-np.asarray(y)),1.e-10*np.maximum(1.,abs(np.asarray(y))))
def adj(A):return A.conj().T
def comm(A,B):return A@B-B@A
def norm1(A):return la.svdvals(A).sum()
def norm2(A):return la.norm(A)
def herm(n):
    A=rng.normal(size=(n,n))+1.j*rng.normal(size=(n,n))
    A=A+adj(A)
    return A/la.norm(A,2)
def geom():
    for gamma in [1,.7,.3,.01,2.**-10,2.**-15]:
        th=np.linspace(np.pi/2**18,np.pi/2,2**17)
        b=np.mean(gamma/np.hypot(gamma,np.sqrt(1.-gamma**2)*np.sin(th)))
        ck("axis orientation mean",b,4*gamma*(1+np.log(1/gamma)))
    def vel(p):
        return p/np.sqrt(1.-(p*p).sum(axis=-1))[...,None]
    def Hess(p):
        d=np.sqrt(1.-(p*p).sum(axis=-1))
        return np.eye(2)/d[...,None,None]+p[...,None,:]*p[...,None]/d[...,None,None]**3
    # Tilt calculation with apertures considerably larger than those of the statement
    for power in [.03,.28,.4]:
        m=20000
        e=2.**rng.uniform(-225,-35,m)
        b=e**power;s=e**(2/3)
        R=s*(2.**(-13)/s)**rng.random(m)
        L=R*np.maximum(R**.2,b**(1/3))
        y=np.maximum(L,R**2)
        ck("band y comparable upper",L,R)
        ck("quadratic angular error",R**2,L*R**.8)
        # centers M and -M. Y sums in [L/4,2L], X sums up to 2R.
        center=rng.uniform(-.02,.02,(m,2))
        X=rng.uniform(-2,2,m)*np.maximum(R,2.**-26)
        Y=rng.uniform(.25,2,m)*L
        dx=2.**(-16)*np.sqrt(L);dy=2.**(-16)*L
        X=np.clip(X,-2*R,2*R)
        w=Hess(center)
        shear=-w[:,0,1]/w[:,0,0]
        v=np.column_stack([shear,np.ones(m)])
        eq("axial choice cancels first derivative",(w[:,:,0]*v).sum(axis=-1),np.zeros(m))
        ck("axial shear",abs(shear),.1)
        shift=rng.uniform(-1,1,(m,4))
        r=(rng.uniform(-1.,1.,m)+1.j*rng.uniform(-1.,1.,m))*2.*dy
        P=(center+np.c_[.5*X+shift[:,0]*dx,.5*Y+shift[:,1]*dy]+r[:,None]*v)
        Q=(-center+np.c_[.5*X+shift[:,2]*dx,.5*Y+shift[:,3]*dy]+r[:,None]*v)
        # Evaluate velocity sum with the cancellation of large opposite terms made explicit.
        # Repeat at scales resolvable in double precision.
        good=L>1.e-13
        V=(vel(P[good])+vel(Q[good]))
        z=V[:,1]+shear[good]*V[:,0]
        ck("long side tilted slope",.15*L[good],z.real)
        ck("projected derivative variation",abs(z-Y[good]*(w[good,1,1]+w[good,0,1]*shear[good])),.01*L[good])
        XX=rng.uniform(.45,2.,m)*R
        YY=rng.uniform(-2.,2.,m)*L
        pt=center+np.c_[.5*XX,.5*YY];ps=-center+np.c_[.5*XX,.5*YY]
        t=2.**-15*R[:,None]*(rng.normal(size=(m,2))+1.j*rng.normal(size=(m,2)))
        good=R>1e-12
        ck("short side ordinary slope",.35*R[good],(vel((pt+t)[good])+vel((ps+t)[good]))[:,0].real)
    p=rng.uniform(-.5,.5,(m,2))
    R=rng.uniform(.005,.03,m)
    u=np.c_[.5*R,rng.uniform(-.001,.001,m)*R]
    ck("tangency slope with small y transfers",.25*R,(vel(p+u)-vel(p))[:,0])
    # Shift an integrable test kernel with a rectangular rather than a square shift.
    for A,B in [(.1,.02),(.01,.001),(.1,.0001)]:
        M=herm(10);G=np.diag(.5+rng.random(10));z=rng.normal(size=10)
        for S in [14,136,510]:
            def integrand(x):
                d,v=la.eigh(M+x*G)
                return (abs((adj(v)@z)*S*np.sinc(S*d/(2*np.pi)))**2).sum()
            avg=quad(integrand,-B,B,epsabs=1.e-9,limit=80)[0]/(2*B)
            ck("single coordinate spectral average",avg,16*S/B*(z@z))
def blocks():
    n=30
    for j in range(120):
        p=rng.uniform(-.41,.41,(n,2))
        Q,R=rng.uniform(.02,.3,2)
        d=la.norm(p[:,None]-p[None,:],axis=2)
        A=herm(n)*(d<=Q);B=herm(n)*(d<=R)
        a,b=rng.uniform(.5,1.),rng.uniform(.15,.48)
        f=p/[a,b]+rng.random(2)
        mask=np.floor(f)
        x=(mask[:,None,0]!=mask[None,:,0])
        y=(mask[:,None,1]!=mask[None,:,1])
        o=x|y
        F=B*x;G=B*(y&~x)
        eq("two contributions to crossing",F+G,B*o)
        eq("crossing commutator identity",comm(A,B*o),comm(A*o,B*o)+comm(A,B)*o-comm(A*o,B)*o)
        eq("diagonal part commutator",comm(A*(~o),B*o),comm(A*(~o),B)*o)
        ck("restricted full commutator",norm1(o*comm(A,B)),2*norm1(comm(A,B)))
        for i,C in enumerate([F,G]):
            near=abs(f[:,i]-np.rint(f[:,i]))*[a,b][i]<=R
            if (~near).any():eq("deterministic intermediate projection",C[~near,:],0.)
            ck("localized product first norm",norm1(A@C),norm2(A[:,near])*norm2(C)+1.e-15)
        # Tilted and ordinary rectangles, equal and unequal side lengths.
        T=rng.uniform(.1,4.)
        H=np.diag(rng.normal(size=n))
        U=la.expm(1j*T*(H+A))
        W=la.expm(1j*T*(H+A*(~o)))
        eq("relative unitary square",norm2(U-W)**2,2*(n-np.trace(U@adj(W)).real))
    for j in range(90):
        a,b=rng.uniform(.3,1.),rng.uniform(.003,.25)
        R=rng.uniform(.03,.45)
        tilt=rng.uniform(.001,.2)
        u=np.array([R,R*tilt])
        delta=rng.uniform(.01,.3)*R
        p=rng.uniform([0.,0.],[a,b],(16000,2))
        P,Q=np.floor(p/[a,b]),np.floor((p+u)/[a,b])
        f=lambda x,y:(x[:,0]==y[:,0])&(x[:,1]!=y[:,1])
        p2=p+np.array([delta,0.])
        z=f(P,Q)
        w=f(np.floor(p2/[a,b]),np.floor((p2+u)/[a,b]))
        beta=min(1.,R*tilt/b)
        ck("conditional y crossing probability",z.mean(),3*beta+.001)
        ck("y crossing change under x shift",np.mean(z!=w),6*beta*delta/R+.001)
def tilt_algebra():
    m=80000
    S=2.**rng.uniform(2,25,m)
    Q=2.**rng.uniform(-2.,0.,m)
    Q=np.maximum(1./S,Q)
    R=S**(-rng.uniform(.5,1.,m))
    a,b=rng.random((2,m))
    nuQ,nuR=rng.random((2,m))
    beta=np.sqrt(a*nuQ**2+b*nuR**2)
    cond=Q<R
    err=nuQ*nuR*(Q*a+R*b)*np.minimum(1.,S*Q*R)/np.sqrt(Q*R)
    ck("direction weighted Taylor term",err[cond],2.*beta[cond])
    ck("outer disk edge",(nuQ*nuR*Q*(Q*a+R*b)/np.sqrt(Q*R))[cond],2*beta[cond])
    h=rng.uniform(.01,.5,m);H=h+rng.uniform(0,.5,m)
    A=1/H+beta/h
    ck("two boundary product rate",np.sqrt((beta**2/h)/h),A)
    ck("shifted small tilt",np.minimum(1.,R*b/h)*np.minimum(1,R/H)*nuR**2,
       R*beta**2/h)
    ck("group endpoint",np.sqrt((R/h)/R*(beta**2/h)),A)
def scales():
    m=50000
    d=rng.uniform(160.,370.,m)
    e=2.**(-d);beta=e**rng.uniform(0.,.4,m)
    r=e**(2./3.);B=r*beta**(1./3.)
    R=r*(.1/r)**rng.random(m);L=R*np.maximum(R**.2,beta**(1./3.))
    C=e**(-1./3.)*beta**(1./6.)
    ck("bottom area budget",np.sqrt(r*B),e*C)
    ck("x-dominant band",np.sqrt(L)/R,C)
    ck("y-dominant square",R/L,C)
    ck("y-dominant x endpoint",np.sqrt(R/L)*L**(-.25),C)
    ck("y-dominant y endpoint",np.sqrt(R*beta)/L,C)
    # Match fixed test aperture and remainder weights.
    H=e**rng.uniform(0.,1./39.,m)
    ck("coarse endpoint",np.sqrt(R/(L*H)),C)
    ck("floor covered by two weights",e**(26/15)/H**2,e**(12/7)*H**(-13/7))
    ell=d+1.
    ck("small slope at target",e/B,e**.2)
    ck("vertical energy tail",e**.5,1.)
if __name__=="__main__":
    geom();blocks();tilt_algebra();scales()
    for name,(n,v) in sorted(stats.items()):
        print(f"{name:43s} n={n:7d} max ratio {v:.9g}")
    print("PASS")

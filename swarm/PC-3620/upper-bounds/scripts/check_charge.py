#!/usr/bin/env python3
"""Numerical tests for the integrated winding estimate in charge.md."""
import os
for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[key]="1"
import numpy as np
import scipy.linalg as la
from scipy.integrate import quad, quad_vec
rng=np.random.default_rng(396785)
stats={}
def chk(k,x,y):
    r=np.asarray(x)/y; m=float(np.max(r))
    assert np.all(np.isfinite(r)) and m<=1+1.e-7,(k,m)
    n,v=stats.get(k,(0,0.));stats[k]=(n+r.size,max(v,m))
def eq(k,x,y,tol=2.e-8):
    chk(k,np.abs(x-y),tol*np.maximum(1.,np.abs(y)))
def norm(A):
    return la.norm(A,2)
def hat(x):
    # 1 for <=1/4, 0 for >=1/2
    a=np.clip(4*x-1,0.,1.)
    return (1.-a)**3*(1.+3*a+6*a*a)
def polar(x,theta,h):
    y=(x-theta+np.pi/2)%np.pi-np.pi/2
    a=np.clip(4*y/h+.5,0.,1.)
    U=np.exp(2.j*np.pi*a**3*(10.-15*a+6*a*a))
    return U,hat(np.abs(y)*2/h),hat(np.abs(y)/h)
def geom():
    for h in [.02,.04,.05,.0625]:
        L=2**15
        x=np.arange(L)*2*np.pi/L
        u,r,s=polar(x,.194,h)
        eq("one full turn per half circle",np.sum(np.angle(np.roll(u,-1)/u)),4*np.pi)
        chk("phase slope",np.max(abs(np.diff(u)))/(2*np.pi/L),64/h)
        eq("angular nesting",s*r,r)
        eq("detector and switch",r*(u-1),u-1)
        for j in range(50):
            a,b=rng.uniform(-np.pi,np.pi,2);phi=rng.random(L)*np.pi
            U,G,C=polar(a,phi,h);U1,G1,C1=polar(b,phi,h)
            t=2*abs(np.sin(a-b))
            for q,w in ((U,U1),(G,G1),(C,C1)):
                chk("localized phase increment",abs(q-w),100*t/h)
                chk("mean square window change",np.mean(abs(q-w)**2),2**12*h*min(1,t*t/h**2))
    for j in range(400):
        Q=2*rng.random();b=2.**rng.uniform(-39,-12)
        t=min(Q,np.sqrt(2-Q))
        h=2.**rng.uniform(-15,-4)
        n=400;E,F=rng.uniform(-b,b,(2,n))
        x=(F-E-Q*Q)/(2*Q);y=np.sqrt(np.maximum(0,1.+E-x*x))
        chord=2*Q*y/np.sqrt((1.+E)*(1.+F))
        z=chord>64*np.sqrt(b)
        if z.any():
            chk("large chords",chord[z],12*t)
            chk("far Jacobian lower",t/(4*Q*y[z]),1.)
            chk("far mask squared",np.minimum(1,(chord[z]/h)**2)/(4*Q*y[z]),256*min(1/t,t/h**2))
    for v in (2.e-4,.003,.04):
        f=lambda x: min(1.,(v/(abs(x)+1.e-50))**2)
        val=quad(f,0.,v)[0]+quad(f,v,np.inf)[0]
        eq("graph square integral",2*val,4*v)
def sm(H,r):
    val,Q=la.eigh(H)
    return (Q*((1.-val/np.sqrt(val*val+r*r))/2))@Q.conj().T
def matrix_tests():
    for j in range(36):
        n=16; e=.003;t=rng.uniform(.0001,.002);r=t/32
        d=np.r_[-rng.uniform(.6,1.,3),rng.uniform(-.01,.01,10),rng.uniform(1.,4.,3)]
        B=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n));B=B+B.conj().T
        B*=e/norm(B)
        H=np.diag(d)-B
        z=np.zeros(n);z[3:8]=1.;z[8:12]=rng.random(4)
        C=np.diag(z);w=np.zeros(n);w[3:6]=1.;w[6:8]=rng.random(2);J=np.diag(w)
        X=np.diag(d)-C@B@C
        eq("localized intertwining",X@J-J@H,C@(J@B-B@J))
        f=sm(H,r);g=sm(X,r)
        T=X@J-J@H
        def fac(A,y):
            return la.inv(A-1j*y*np.eye(n))
        def fun(y):
            b=np.hypot(y,r)
            return (fac(X,b)@T@fac(H,b)+fac(X,-b)@T@fac(H,-b))/(2*np.pi)
        if j<5:
            u,err=quad_vec(fun,0,np.inf,epsabs=1.e-11)
            eq("regularized sign integral",u,g@J-J@f)
        for b in [r,1.e-4,.001,.002]:
            v=.005
            chk("free graph resolvent bound",b*norm(np.diag(np.maximum(1.,abs(d)/v))@fac(H,b)),4.)
        chk("localized switch transfer",la.norm((g-f)[:3+3,3:6],2),2.)
        test=np.diag(np.r_[np.zeros(3),np.ones(3),np.zeros(n-6)])
        eq("localized switch identity",test@(g-f),test@((g@J-J@f)+(J@g-g@J)))
        a=np.r_[np.ones(3),np.zeros(n-3)];b=np.r_[np.zeros(3),np.ones(10),np.zeros(3)]
        chk("radial change",norm(np.diag(a)+np.diag(b-1.)@f),20*e+6*r*r)
        val,q=la.eigh(H);P=(q*(val<0))@q.conj().T
        Pc=(q*(abs(val)>t))@q.conj().T
        chk("smooth and sharp occupancy",norm((f-P)@Pc),r*r/(4*t*t))
        ph=np.exp(1j*rng.normal(size=n));U=np.diag(ph)
        A=np.eye(n)+(U-np.eye(n))@P
        eq("projected unitary formula",A.conj().T@A,np.eye(n)+(np.eye(n)-P)@U@P+P@U.conj().T@(np.eye(n)-P))
        w=norm((np.eye(n)-P)@U@P)
        chk("singular lower",max(0.,1.-w),la.svdvals(A)[-1]**2)
        E=rng.normal(size=(n,n));E=(E+E.T)/2
        E=E/norm(E);h=1.e-9
        chk("smoothed projection derivative",norm((sm(H+h*E,r)-sm(H-h*E,r))/(2*h)),1./r)
def reg(s):
    return 1-hat(s)
def reg_deriv(s):
    y=np.clip(4*s-1,0.,1.)
    return 120*y*y*(1-y)**2
def polar_trace(A,x):
    D=A.conj().T@A
    a,Q=la.eigh(D)
    B=(Q*(reg(a)/np.maximum(1.e-15,a)))@Q.conj().T@A.conj().T
    Z=Q.conj().T@(A.conj().T@x+x.conj().T@A)@Q
    d=a[:,None]-a[None,:]
    diff=reg(a[:,None])-reg(a[None,:])
    div=np.divide(diff,d,out=reg_deriv((a[:,None]+a[None,:])/2),where=abs(d)>1.e-11)
    return B,Q@(div*Z)@Q.conj().T
def curvature():
    for j in range(100):
        n=8; I=np.eye(n)
        rand=lambda:rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
        p,q=la.qr(rand())[0],la.qr(rand())[0]
        a=rng.uniform(.8,2.,n);k=j%n
        a[:k]=rng.uniform(0.,.7,k)
        if k>=2 and j%2==0:a[:2]=0.
        A=p@np.diag(a)@q;X=rand();Y=rand()
        B,dx=polar_trace(A,X)
        h=2e-5
        def deriv(X):
            d=lambda a:polar_trace(A+a*X,X)[0]-polar_trace(A-a*X,X)[0]
            return (8*d(h)-d(2*h))/(12*h)
        K,L=deriv(X),deriv(Y)
        eq("regularizer derivative",dx,K@A+B@X,tol=1.e-7)
        R=K+B@X@B
        eq("defect identity",R,K@(I-A@B)+dx@B,tol=1.e-7)
        chk("rank of derivative defect",np.count_nonzero(la.svdvals(R)>1.e-6),max(.5,3*k))
        chk("curvature rank cost",abs(np.trace(K@Y-L@X)),1.e-5+2**10*k*norm(X)*norm(Y))
    # A vortex, using B=h(A*A) A*. The regularized curvature integrates
    # to 2 pi i times the winding of the field at the outer circle.
    for d in [1,2,3,4]:
        f=lambda x: 2*d*d*x**(2*d-1)*reg_deriv(x**(2*d))
        eq("radial vortex flux",quad(f,0.,1.,points=[.25**(.5/d),.5**(.5/d)])[0],float(d))
    # Pullback from the free angularly localized multiplier. Half-circle
    # switch times the occupation decreasing radially.
    for h in [.01,.03,.06]:
        n=800;r=(np.arange(n)+.5)/n
        y=4*((np.arange(n)+.5)/n-0.5)
        U=polar(.25*y*h,0.,h)[0]
        p=np.angle(np.roll(U,-1)/U)*n/4
        a=1.+r[:,None]*(U[None,:]-1)
        ar=U[None,:]-1;ap=r[:,None]*1j*U[None,:]*p[None,:]
        cur=reg_deriv(abs(a)**2)*2*np.imag(ar.conj()*ap)
        chk("free detector integrated charge",abs(8*cur.mean()/(4*np.pi)-1.),.006)
def scalars():
    for n in [220,280,360,400,501]:
        e=2.**(-n)
        for a in [1.33,1.38,1.42,1.46]:
            t=e**a
            w=e**.5
            h=2.**60*e/t*w
            if h>1./16:continue
            chk("aperture minimum",np.sqrt(e),h)
            chk("aperture vs derivative",t,h*h)
            chk("small norm budget",2**48*e/t*w/h,1./128)
            chk("conditional power",2**18*(h*e/t)**2*(e/t)**2*e,2**140)
if __name__=="__main__":
    geom();matrix_tests();curvature();scalars()
    for k,(n,v) in sorted(stats.items()):
        print(f"{k:36s} n={n:7d} max ratio={v:.10g}")
    print("PASS")

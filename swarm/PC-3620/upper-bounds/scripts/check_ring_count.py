#!/usr/bin/env python3
"""Numerical tests of the localized narrow-ring count in charge.md."""
import os
for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[key]="1"
import numpy as np
from scipy.linalg import norm
from scipy.integrate import quad
rng=np.random.default_rng(872132)
stats={}
def check(k,x,y):
    z=np.asarray(x,dtype=float)/y
    v=float(z.max())
    assert np.isfinite(v) and v<=1+2.e-8,(k,v)
    n,b=stats.get(k,(0,0.))
    stats[k]=(n+z.size,max(b,v),)
def gate(p,th,h):
    x=(np.arctan2(p[...,1],p[...,0])-th+np.pi/2)%np.pi-np.pi/2
    u=np.clip(4*x/h+.5,0.,1.)
    s=np.exp(2j*np.pi*(u**3*(10+u*(-15+6*u))))
    u=np.clip(8*abs(x)/h-1.,0.,1.)
    t=(1-u)**3*(1+3*u+6*u**2)
    R=norm(p,axis=-1)
    return s,t*(R>=.625)*(R<=1.375)
def blocks():
    for N in [50,100,200,400]:
        r=1./N
        tt=2*np.pi*np.arange(N)/N
        Q=(2.+.6*r*r*np.sin(4*tt)[:,None])*np.stack([np.cos(tt),np.sin(tt)],-1)
        X=rng.uniform(-np.pi,np.pi,200)
        P=(1.-r*r)*np.stack([np.cos(X),np.sin(X)],-1)
        P=P[:,None,:];Y=P-Q
        e=abs(np.sum(Y*Y,axis=-1)-1)
        for h in [.03,.06,.13]:
            th=rng.uniform(-np.pi,np.pi)
            u,j=gate(P,th,h);v,k=gate(Y,th,h)
            for c in [4*r*r,.02,.09,.2,1.]:
                delta=np.maximum(abs(u-v),abs(j-k))
                diff=delta*(e<=c)
                check("localized difference",diff,128*min(1,np.sqrt(c)/h))
                check("localized row",np.sum(diff*r*r,axis=1),2**9*r*np.sqrt(c)*min(1,np.sqrt(c)/h))
            # Rotate both points simultaneously to choose an axis at their bisector.
            a=np.arctan2(Y[...,1],Y[...,0])
            b=np.arctan2(P[...,1],P[...,0])
            z=abs((a-b+np.pi/2)%np.pi-np.pi/2)
            idx=(z<=h)&(norm(Y,axis=-1)<=2)&(norm(Y,axis=-1)>=.25)
            check("double gate transfer directions",abs(np.sin(tt-b))[idx],2*h)
def dyads():
    for l in [10,25,41,65,78,90,125,190]:
        r=2.**(-l)
        for m in [.9,.7,.4,.25]:
            h=r**m;L=1+np.log2(h/r)
            vlist=[r*r,np.sqrt(r*r*h*h),h*h,h,np.sqrt(h)]
            for v in vlist:
                b=v*2.**np.arange(int(np.ceil(-np.log2(v)))+1)
                w=np.minimum(1.,np.sqrt(b)/h)
                if v<=h*h:
                    check("low free tail",np.sum(w*b**.25*v/b),7*v**.75/h)
                    check("truncated logarithm",np.sum(w/np.sqrt(b)),8*L/h)
                    z=4*v/b+2**9*r*b**(-.75)*(32*v**.25)
                    z[0]=2.**.5
                    check("truncated weighted sum",np.sum(w*b**.25*z),
                          (32*v**.75+2**17*r*L*v**.25)/h)
                else:
                    check("high free tail",np.sum(w*b**.25*v/b),4*v**.25)
    # Perform the integrals using logarithmic variables on [m,h^2].
    for a in [.002,.00005,.0000003]:
        for m in [.004,.02]:
            for h in [.25,.5]:
                for power in [.5,1.]:
                    I=m**power*(1/a-1/(m+a))+quad(lambda u:
                      np.exp((1+power)*u)/(a+np.exp(u))**2,np.log(m),2*np.log(h))[0]
                    val=3*np.sqrt(m)/a if power==.5 else m/a+np.log(h*h/m)
                    check("resolvent at short times" if power==1. else "root resolvent integral",I,val)
                check("upper resolvent integral",quad(lambda x:np.sqrt(x)/(a+x)**2,h*h,1.)[0],2./h)
def constants():
    for k in [0,1,10,20,45,50,90,500,800]:
        log2hr=155+k+np.log2(1+k)
        actual=2.**(137+k-log2hr)*(1+log2hr)
        check("fixed fraction aperture",actual,1.)
        check("small commutators",actual/2**15,2.**-12)
        check("C-derivatives",2.**(13-log2hr),1.)
    for j in range(200):
        l=rng.integers(191,1001)
        log2hr=rng.uniform(150,l-4)
        k=max(0.,log2hr-139-np.log2(1+log2hr))
        L=1.+log2hr
        check("scale constraint",L*2.**(137.+k-log2hr),1.)
        # Divide all lengths by r, energies by r^2, and evaluate the integrated bound.
        m=2.**60; a=2.**(-k-7.)
        res=2.**(46.-log2hr)*(m/a+(2*log2hr-60)*np.log(2)+3*L*np.sqrt(m)/a)
        res+=2.**(36.-log2hr)+18.*2.**(-float(l))
        check("integrated norm estimate",res,2.**(122.+k-log2hr)*L)
if __name__=="__main__":
    blocks();dyads();constants()
    for k,(n,v) in sorted(stats.items()):
        print(f"{k:36s} n={n:7d} max ratio={v:.10g}")
    print("PASS")

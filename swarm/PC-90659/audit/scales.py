"""Check the angular inequality and the population estimates in the obstruction.
The numerical grid is a small analogue. The proof uses coarea and cube thickening.
Also check the multiplicative exponents, including the tied slope case.
"""
from math import pi,log,sqrt,ceil,floor,exp
import numpy as np
from fractions import Fraction as F

rng=np.random.default_rng(9065985)
def angle():
    x,y=np.exp(rng.uniform(-85,log(3),(2,30000)))
    p=20000/20001
    t=(1+p)/2
    lhs=x*y*(1+x**(-p)+y**(-p))/(x+y)**3
    upper=5*x**(-t)*y**(-t)
    assert (lhs<=upper).all()
    eps=np.exp(rng.uniform(-100,-3,len(x)))
    cheap=eps*(1+x**(-p)+y**(-p))>=1
    assert (cheap|((x>=eps**(1/p))&(y>=eps**(1/p)))).all()
    print("angular tests",len(x),"max fraction",max(lhs/upper))

def counts(L=52,M=33,W=1):
    h=1/L
    r0=np.arange(-L,L+1)
    ijk=np.stack(np.meshgrid(r0,r0,r0,indexing="ij"),axis=-1)
    r2=np.sum(ijk*ijk,axis=3)
    allpoints=ijk[r2<=L*L]
    bh=r2[r2<=L*L]
    n=floor(0.25/h)
    tau=.22
    shift=np.array([[0,0,0],[3,9,8],[4,-16,12],[6,11,2]])
    def inside(x,s):
        return (abs((x-s+M//2)%M-M//2)<=M//2-W).all(axis=1)
    for a in [(n,0,0),(n-2,4,-1),(-9,-9,0),(4,6,8)]:
        r=np.linalg.norm(a)*h
        y=allpoints+np.array(a)
        bp=np.sum(y*y,axis=1)
        # Keep a rectangular subset in gap coordinates
        lower=r/10; upper=r/4
        x0=(L*L-bh)*h*h/2
        y0=(bp-L*L)*h*h/2
        mask=(x0>=lower)&(x0<=upper)&(y0>=lower)&(y0<=upper)
        x,y=allpoints[mask],y[mask]
        exact=2*pi/r*(upper-lower)**2
        approx=h**3*len(x)
        assert abs(approx-exact)<=12*h
        # Each occupied bin has bounded volume under thickening, even before shift.
        tag=np.floor(np.log(np.stack([x0[mask]+.001,y0[mask]+.001]).T/.0001)/tau).astype(int)
        bins,inv,k=np.unique(tag,axis=0,return_inverse=True,return_counts=True)
        inv=inv.reshape(-1)
        maxvol=2*pi/r*((exp(tau)-1)*(upper+.001)+4*h)**2
        assert k.max()*h**3<=maxvol
        retained=[]
        for s in shift:
            sel=inside(x,s)&inside(-x,s)&inside(y,s)&inside(-y,s)
            c=np.bincount(inv[sel],minlength=len(bins))
            threshold=5
            kept=c>=threshold
            assert c[~kept].sum()<=threshold*len(bins)
            assert c[kept].sum()*h**3<=kept.sum()*maxvol+1e-15
            retained.append(int(kept.sum()))
        print("shift and bins",a,"observed/volume",approx/exact,"largest bin/maxvol",k.max()*h**3/maxvol,"retained",retained)
    # all distinct residues for the good-cell probability at fixed endpoints
    grid=np.arange(-(M//2),M//2+1)
    u=np.stack(np.meshgrid(grid,grid,grid),axis=-1).reshape(-1,3)
    bad=[]
    for j in range(50):
        x,y=rng.integers(-80,81,(2,3))
        ok=inside(x,u)&inside(y,u)&inside(-x,u)&inside(-y,u)
        assert (1-ok.mean())<=24*W/M+1e-12
        bad.append(1-ok.mean())
    print("max shift loss",max(bad),"union bound",24*W/M)

def endpoint(tied):
    r,a,t=F(1),F(1,2),F(2)
    s=t if tied else F(1)
    w=2+2*s
    m=w+r+1
    x=a+m+s+2*r+1
    j=3*x+a+2*s
    b=2+18*j+4*s+3*x
    n=1+6*x+10*b+8*t+3*j
    g=n-3*x+2*t+a+r+1
    print("tied" if tied else "free","s,step,w,m,x,j,b,n,cost inverse",*[str(c) for c in [s,t,w,m,x,j,b,n,g]])
    assert g==(8804 if tied else 6652)
if __name__=="__main__":
    angle()
    counts()
    endpoint(False)
    endpoint(True)


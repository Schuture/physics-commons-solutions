#!/usr/bin/env python3
"""Independent moving-interface quadrature of HDR's current equations.
Numerical cross-check only. See flow.md. Uses only NumPy and SciPy.
"""
import os
for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[key]="1"
from math import log
import sys
import numpy as np
from numpy.polynomial.legendre import leggauss, legvander
from scipy.special import expit

pi=np.pi

def P(z):
    return 1/(pi*(1+z*z))

def logit(x,t):
    # Real positive power series in De Nardis et al. (28).
    # The log-odds singularity has an unambiguous logistic limit.
    a=np.ones_like(x)
    b=a.copy()
    for j in range(1,120):
        a*=((2*j+2)*(2*j+1)/(j*(j+2))*t)/(x*x+0.25*(j+1)**2)
        b+=a
        if np.max(a/b)<1.e-20:
            break
    else:
        raise RuntimeError("series convergence")
    with np.errstate(divide="ignore"):
        return np.log(t*t*b)-np.log(x*x*(x*x+.25))

def collocation(n):
    # Integral and derivative at all Lobatto nodes of the interpolant.
    s=-np.cos(np.arange(n+1)*pi/n)
    s[0],s[-1]=-1.,1.
    t=(1+s)/2
    V=legvander(s,n+1)
    L=np.linalg.inv(V[:,:-1])
    A=np.empty_like(L)
    A[:,0]=t
    A[:,1:]=(V[:,2:]-V[:,:-2])/(2*(2*np.arange(1,n+1)+1))
    I=A@L
    dV=np.zeros_like(L)
    dV[:,1]=2.
    for j in range(2,n+1):
        dV[:,j]=dV[:,j-2]+(4*j-2)*V[:,j-1]
    return t,I,dV@L

class Mesh:
    def __init__(self,order,cut):
        self.order=order
        self.cut=cut
        self.x,self.w=leggauss(order)
        self.fx,self.fw=self.gauss(np.r_[np.linspace(2,8,7),np.linspace(8,cut,1+int((cut-8)/2))[1:]])
    def gauss(self,edges):
        l=np.asarray(edges)
        D=np.diff(l)
        return ((l[:-1,None]+D[:,None]*(.5+.5*self.x)).ravel(),
                (D[:,None]*(.5*self.w)).ravel())
    def tails(self,lo,hi):
        if not (-2<lo and hi<2):
            raise ValueError('outside central window')
        xl,wl=self.gauss(np.linspace(-2,lo,9))
        xr,wr=self.gauss(np.linspace(hi,2,9))
        l=np.r_[-self.fx,xl]
        r=np.r_[xr,self.fx]
        return np.r_[l,r],np.r_[self.fw,wl,wr,self.fw],len(l)

def flow(tau,lam,mesh,N,debug=False):
    # Positive field. Negative side can be obtained by reflection.
    t,I,D=collocation(N)
    nu=tau*np.exp(lam)
    curve=lam*tau*.65*(1-t)
    size=N+1
    h=w=None
    for it in range(70):
        x,weight,L=mesh.tails(curve[-1],curve[0])
        q=np.r_[curve,x]
        if h is None:
            h=np.ones((size,len(q)))
            w=np.zeros_like(h)+2*q
        K=P(q[:,None]-q)
        integral=lam*(I@h)
        # Tails with no sign change, starting in their respective reservoirs
        lleft=logit(x[:L],nu)-integral[:,size:size+L]
        lright=logit(x[L:],tau)+integral[:,size+L:]
        tail=weight*expit(np.column_stack((lleft,lright)))
        # Two analytic continuations of the filling on the swept strip.
        i=integral[:,:size]
        dcurve=-(D@curve)
        start=logit(curve,nu)
        after=expit(start+i-2*np.diag(i))
        before=expit(start-i)
        center=dcurve*(I*after+(I[-1]-I)*before)
        weighted=np.column_stack((center,tail))
        ht,wt=h.copy(),w.copy()
        for j in range(350):
            hh=1+(weighted*ht)@K.T
            ww=2*q+(weighted*wt)@K.T
            diff=max(np.max(abs(hh-ht)),np.max(abs(ww-wt)))
            ht,wt=hh,ww
            if diff<5e-14:
                break
        else:
            raise RuntimeError('dressing')
        y=curve[:,None]-q[None,:]
        derivative=2+np.sum((-2*y*P(y)/(1+y*y))*weighted*wt,axis=1)
        dx=-np.diag(wt[:,:size])/derivative
        delta=max(np.max(abs(ht-h)),np.max(abs(wt-w)),np.max(abs(dx)))
        if debug:
            print(it,j,delta,curve[0],curve[-1],flush=True)
        if delta<2e-13:
            break
        h,w=ht,wt
        curve+=dx
    else:
        raise RuntimeError("outer flow iteration")
    if np.any(dcurve<=0):
        raise RuntimeError('nonmonotone')
    f=lam*(I[-1]@((weighted*ht)@q))/(pi*tau**2)
    return f,curve[0],curve[-1],delta

def fixed(tau,lam,mesh,splice,signzero):
    # Solve an integrated log-pressure problem with prescribed signs.
    lo=min(splice,signzero)
    hi=max(splice,signzero)
    q,weights,_=mesh.tails(lo,hi)
    if lo<hi:
        x,w=mesh.gauss([lo,hi])
        q=np.r_[q,x]
        weights=np.r_[weights,w]
    K=P(q[:,None]-q)
    sign=np.sign(q-signzero)
    n=expit(np.where(q<splice,logit(q,tau*np.exp(lam)),logit(q,tau)))
    a=lam*np.ones_like(q)
    for it in range(300):
        b=sign*np.log1p(n*np.expm1(sign*a))
        y=lam+K@(b*weights)
        if np.max(abs(a-y))<2e-14:
            break
        a=y
    else:
        raise RuntimeError("fixed sign")
    return (weights*b)@q/(pi*tau**2)

def test(c_over_d,lam,order,cut,N,debug=False):
    tau=1/c_over_d
    mesh=Mesh(order,cut)
    bft,r0,r1,res=flow(tau,lam,mesh,N,debug=debug)
    g=fixed(tau,lam,mesh,0.,0.)
    j=fixed(tau,lam,mesh,r0,0.)
    frozen=fixed(tau,lam,mesh,r0,r0)
    # All four untruncated generators have the same first tail term.
    tail=-(np.expm1(lam)/cut)**2/(2*pi)
    return np.array((r0,r1,g+tail,bft-g,j-g,frozen-g,(bft-g)*720/lam**6,(j-g)*720/lam**6,res))

def display(c_over_d,lam,order,cut,N,debug=False):
    a=test(c_over_d,lam,order,cut,N,debug)
    print("%g %.14g %d %d %d"%(c_over_d,lam,order,cut,N),
          *("%.13g"%x for x in a),flush=True)

if __name__=="__main__":
    if len(sys.argv)>1:
        display(float(sys.argv[1]),float(sys.argv[2]),*map(int,sys.argv[3:6]),debug=len(sys.argv)>6)
    else:
        print("c/d lambda order cut N kappa0/c kappa1/c g gap_BFT gap_fixed gap_frozen 720gap_BFT/lambda^6 720gap_fixed/lambda^6 defect")
        for gamma,lam in [(3,log(3)),(3,log(2)),(4,log(3)),(6,log(3)),
                          (3,.4),(3,.2),(3,.1),(3,.05)]:
            for steps in [(8,32,8),(12,32,12),(12,64,12),(16,96,16)]:
                display(gamma,lam,*steps)

#!/usr/bin/env python3
"""Numerical tests of (S1) at exp(lambda)=4, d=1, only NumPy and SciPy.
The grid and tail errors are measured by refinement. See scaling.md.
"""
import os
for k in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[k]="1"
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.fft import rfft, irfft, next_fast_len
from scipy.optimize import brentq
from scipy.sparse.linalg import cg, LinearOperator
from scipy.special import expit
from math import pi, log, sqrt

def boundary(a,b,order):
    t,w=leggauss(order)
    u=(1+t)*pi/4
    w=w*(pi/4)*2*np.cos(u)**2
    def integral(R,p=0):
        z=0.
        for end in (a,b):
            r2=R*R-end*end
            x=np.sqrt(end*end+r2*np.sin(u)**2)
            z+=r2*(w@((x*x-R*R)**p/x))
        return z
    R=brentq(integral,a,b,xtol=1.e-14)
    return R,8/(3*pi)*integral(R,1)

def odds(x,D):
    # Dimensionless x=k/c, D=2 sqrt(d_j/c). Log of the positive series.
    # Each consecutive ratio is bounded by 1/(s^2+((m+1)/(2D))^2).
    # Work on nested subarrays. Once that bound is below one, the
    # entire remaining geometric tail is controlled by the current term.
    y=x*x
    logtau=log(.25*D*D)
    term=2*logtau-np.log(y)-np.log(y+.25)
    total=term.copy()
    last=x.size
    for m in range(1, int(8*D)+200):
        r=(2*m+2)*(2*m+1)/(m*(m+2))
        denom=y[:last]+.25*(m+1)**2
        term[:last]+=logtau+log(r)-np.log(denom)
        total[:last]=np.logaddexp(total[:last],term[:last])
        if m%8==0:
            use=np.flatnonzero((term[:last]-total[:last]>-48.)
                               | (denom<1.01*D*D))
            if not use.size:
                return total
            last=use[-1]+1
    raise RuntimeError('series convergence')

def data(x,D):
    l=odds(x,D)
    r=odds(x,2*D)
    B=.5*(np.logaddexp(0.,l)+np.logaddexp(0.,r))
    V=.5*(np.logaddexp(0.,-l)+np.logaddexp(0.,-r))
    return B,V

def weak(D,cut,step):
    # Zero-padded odd FFT convolution with grid spacing in x.
    N=int(cut*D/step)
    x=np.arange(1,N+1)*step
    size=next_fast_len(4*N+1)
    y=np.arange(size)
    kernel=rfft((step/pi)/(1.+(step*np.minimum(y,size-y))**2))
    buf=np.zeros(size)
    def K(v):
        buf[1:N+1]=v
        buf[-N:]=-v[::-1]
        return irfft(rfft(buf)*kernel,size)[1:N+1].copy()
    theta=K(np.ones(N)).max()
    if theta>=1:
        raise RuntimeError("discrete norm")
    B,V=data(x,D)
    z=B.copy()
    # Newton step, solving the symmetric transformation by CG.
    for it in range(30):
        y=V+K(z)
        e=-np.logaddexp(-B,-y)-z
        err=abs(e).max()
        if err<3.e-14*D:
            break
        s=np.sqrt(expit(B-y))
        lin=LinearOperator((N,N),matvec=lambda v:v-s*K(s*v),dtype=float)
        dv,status=cg(lin,s*K(e),rtol=5.e-13,atol=1.e-15,maxiter=600)
        if status!=0:
            raise RuntimeError("CG failed")
        z+=e+s*dv
    else:
        raise RuntimeError("Newton failed")
    scale=-16/(pi*D**3)
    return scale*step*(x@z),err,abs(scale)*step*x.sum()*err/(1-theta)

def strong(gamma,cut,order):
    # Composite Gauss panels, with geometric spacing at the inner scale.
    tau=1/gamma
    edges=np.r_[0,tau*2.**np.arange(0,int(np.ceil(np.log2(gamma)))),
                np.linspace(1,cut,cut)]
    t,w=leggauss(order)
    x=(edges[:-1,None]+.5*(1+t)*np.diff(edges)[:,None]).ravel()
    weights=(.5*w*np.diff(edges)[:,None]).ravel()
    B,V=data(x,2*sqrt(tau))
    # Difference written as one fraction to avoid large-x cancellation.
    K=4/pi*(x[:,None]*x)/((1+(x[:,None]+x)**2)*(1+(x[:,None]-x)**2))*weights
    theta=(K@expit(B-V)).max()
    # Iterate y=K z, then z=G(y).
    y=np.zeros_like(x)
    for i in range(150):
        z=-np.logaddexp(-B,-V-y)
        yn=K@z
        res=abs(yn-y).max()
        if res<1.e-16:
            break
        y=yn
    else:
        raise RuntimeError("iteration")
    value=-2*gamma**2/pi*((weights*x)@z)
    bnd=2*gamma**2/pi*((weights*x)@expit(B-V))*res/(1-theta)
    # Leading lost tail term, using r=4.
    value-=9/(2*pi*cut*cut)
    pred=-2/pi*(9*(1+2*log(gamma/4))-24*log(4.))
    return value,pred,value-pred,bnd

def row(*a):
    print(*(str(x) if isinstance(x,int) else "%.12g"%x for x in a),flush=True)

if __name__=='__main__':
    print("order R weak_coefficient")
    for n in (16,32,64):
        row(n,*boundary(1.,2.,n))
    print("strong gamma cut order g formula difference iter_bound")
    for gamma in (64,256,1024,4096,16384):
        for cut,n in ((32,12),(64,16),(96,20)):
            row(gamma,cut,n,*strong(gamma,cut,n))
    print("weak D cut/D step g_over_sqrt_gamma residual iter_bound")
    for D in (8,16,32,64,128,256,512,1024):
        for cut,step in ((8,.25),(8,.125),(16,.125)):
            row(D,cut,step,*weak(D,cut,step))

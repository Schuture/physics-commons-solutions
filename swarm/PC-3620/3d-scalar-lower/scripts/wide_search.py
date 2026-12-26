"""Larger exploratory search in the same family as adaptive.py.
The final data, if successful, are checked independently by integer arithmetic.
Use ORBIT_KERNEL, OPENBLAS_NUM_THREADS=1 and ORBIT_WORKERS=6.
"""
import os
import sys
import time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from fast_orbit import Orbit, Spectrum, grid, pi
from adaptive import vertices, limits
from flat_search import integrate
from scipy.special import logsumexp
from scipy.optimize import minimize

workers=int(os.environ.get('ORBIT_WORKERS','1'))

def prepare(n,c,r):
    P=c*n
    s=Spectrum(*grid(n,r),40)
    k=np.rint(P*s.omega/(2*pi))
    for _ in range(6):
        d=s.right(k*2*pi/P-s.omega)
        s=Spectrum(s.a+d[:n],s.b+d[n:],48)
    print(f'n={n} c={c} r={r} P={P} period err={max(abs(s.omega*P-2*pi*k)):.5g}',flush=True)
    lo,hi=limits(s)
    print(f'gap [{lo:.9g},{hi:.9g}] normalized width={n*(hi-lo):.6g}',flush=True)
    assert hi-lo>.04/n
    return s,k

def values(orb,params,init,tol=1.e-6,size=160):
    n=len(params)
    q=np.empty(n)
    der=np.empty_like(params)
    roots=np.empty_like(params)
    def calc(i):
        a=slice(i,i+size)
        q[a],der[a],roots[a]=orb.valgrad(params[a],init=None if init is None else init[a],tol=tol)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(calc,range(0,n,size)))
    return q,der,roots

def optimize(s,P,x,iters,weight=0.,prior=None):
    n=len(x)
    t=time.monotonic()
    rt=np.sqrt(n)
    orb=Orbit(s,13)
    times=np.linspace(0,P,int(np.ceil(P/.81)),endpoint=False)
    z=(times[:,None]*s.omega)%(2*pi)
    dt=times[1]
    root=None
    cap=.48
    best=10.
    bestx=x.copy()
    for it in range(iters):
        q,D,root=values(orb,z+x,root,tol=1.e-6)
        slopes=D@s.omega
        del D
        peaks,orders,ix=vertices(q,slopes,dt)
        top=(orders.max()+orders.min())/2
        selected=np.argsort(-abs(orders-top))[:max(int(3.5*n),120)]
        ids=ix[selected]
        st=peaks[selected]
        a=z[ids]+x+(st-times[ids])[:,None]*s.omega
        scores,der,ip=values(orb,a,root[ids],tol=2.e-6)
        slope=der@s.omega
        delta=(slopes[(ids+1)%len(times)]-slopes[ids])/dt
        for j in range(2):
            shift=np.clip(-slope/(delta+1.e-11),-.2,.2)
            a+=shift[:,None]*s.omega
            prevslope=slope
            scores,der,ip=values(orb,a,ip,tol=5.e-7)
            slope=der@s.omega
            mask=abs(shift)>1.e-6
            delta[mask]=(slope[mask]-prevslope[mask])/shift[mask]
        cur=(1+weight)*scores.max()-(1-weight)*scores.min()
        if cur<best+1.e-8:
            best=cur
            bestx=x.copy()
            cap=min(.5,cap*1.15)
        else:
            cap*=.50
            x=bestx.copy()
        scale=(scores.max()-scores.min())*rt/2
        gap=sum(limits(s))/2
        lam=gap-1.5*(scores.max()+scores.min())
        print(f'  iteration {it:2d} time={time.monotonic()-t:.3f} cap={cap:.6f} range {scores.min():.8f}..{scores.max():.8f} scaled half={scale:.8f} contrast~{3*scale/rt/lam:.8f} weighted best={.5*best*rt:.7f}',flush=True)
        if cap<.003:break
        if cur>best+1.e-8:continue
        if it==iters-1:break
        # The step is based on the smooth maximum of the affine tangent functions.
        A=rt*der
        y=rt*scores
        def func(u,eps):
            v=y+A@u
            b=np.stack((v,-v))/eps
            m=logsumexp(b,axis=1)
            w=np.exp(b-m[:,None])
            v=(1+weight)*w[0]-(1-weight)*w[1]
            return eps*((1+weight)*m[0]+(1-weight)*m[1]),v@A
        bd=[(-cap,cap)]*n
        step=np.zeros(n)
        for eps,maxiter in [(.018,80),(.003,100),(.0004,135),(.00005,125)]:
            eps*=max(cap/.5,.2)
            out=minimize(lambda u:func(u,eps),step,method='L-BFGS-B',jac=True,bounds=bd,options={'maxiter':maxiter,'ftol':1.e-12,'gtol':1.e-9,'maxls':25})
            step=out.x
        x=x+step*(.68 if it<5 else .8)
    print('alpha',' '.join(f'{a:.15g}' for a in bestx),flush=True)
    return bestx

def run(n,c,r,iters,seed,w):
    s,_=prepare(n,c,r)
    x=np.random.default_rng(seed).random(n)*2*pi
    return optimize(s,n*c,x,iters,w)

if __name__=='__main__':
    run(int(sys.argv[1]),float(sys.argv[2]),float(sys.argv[3]),int(sys.argv[4]),int(sys.argv[5]),float(sys.argv[6]))

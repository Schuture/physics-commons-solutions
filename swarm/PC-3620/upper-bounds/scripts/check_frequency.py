#!/usr/bin/env python3
"""Frequency envelope tests. Two time averages, propagator comparison and scalar estimates."""
import os
for k in ['MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS']:
    os.environ[k]='1'
import numpy as np
from math import log,pi,sqrt
import scipy.linalg as la
rng=np.random.default_rng(246008)
res={}
def check(k,a,b,eps=1.e-12):
    assert a<=b+eps*max(abs(b),1.e-80),(k,a,b)
    n,v=res.get(k,(0,0))
    res[k]=n+1,max(v,a/b if b else 0)
def eq(k,X,Y,tol=1e-10):
    check(k,la.norm(X-Y),tol*max(1.,la.norm(Y)),0.)
def tr1(X):
    return la.svdvals(X).sum()
def mat(n):
    H=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    H=H+H.conj().T
    return H/la.norm(H,2)
def adj(A):
    return A.conj().T
def y(S,A,X,B):
    a,U=la.eigh(A)
    b,V=la.eigh(B)
    diff=a[:,None]-b[None,:]
    return U@(S*np.exp(.5j*S*diff)*np.sinc(S*diff/(2*pi))*(adj(U)@X@V))@adj(V)
def identities():
    t,w=np.polynomial.legendre.leggauss(100)
    t=.5+.5*t; w*=.5
    for rep in range(60):
        n=9
        B=mat(n)
        A=mat(n)
        S=10.**rng.uniform(-.1,1.5)
        h=rng.uniform(.01,1)*S
        e=rng.uniform(.02,.9)
        X=mat(n)
        T=y(S,A,X,B)
        Xh=y(h,A,X,B)/h
        Z=y(S,A,Xh,B)
        T2=sum(b*y(s*h,A,X,B) for s,b in zip(t,w))
        E=la.expm(1j*S*A)
        F=la.expm(1j*S*B)
        eq('short time smoothing identity',T-Z,T2-E@T2@adj(F))
        # V is the interaction process measured against the background A
        full=A-e*X
        V=lambda s: la.expm(1j*s*A)@la.expm(-1j*s*full)
        Y=y(S,A,X,A)
        U=V(S)
        v1=V(.5*S)
        v2=U@adj(v1)
        Y1=y(.5*S,A,X,A)
        Y2=Y-Y1
        D=U-np.eye(n)-1j*e*Y
        D1=v1-np.eye(n)-1j*e*Y1
        D2=v2-np.eye(n)-1j*e*Y2
        eq('relative unitary recursion',D,D2@v1+D1+1j*e*Y2@(v1-np.eye(n)))
        eq('relative error HS identity',la.norm(U-np.eye(n))**2,-2*np.trace(D).real)
        check('relative mixed trace product',tr1(D),tr1(D1)+tr1(D2)+e*la.norm(Y2)*la.norm(v1-np.eye(n)))
        C,D0=mat(n),mat(n)
        # Increment splitting into good and bad pieces in noncommuting rectangular tests.
        M,N=mat(n),mat(n)
        W,W0=la.expm(1j*A),la.expm(1j*B)
        P,P0=la.expm(1j*C),la.expm(1j*D0)
        mx=tr1(W@(M+N)@P-W0@(M+N)@P0)
        check('two-sided mixed comparison',mx,2*tr1(N)+(la.norm(W-W0)+la.norm(P-P0))*la.norm(M))
def scales():
    n=150000
    r=2.**rng.uniform(-45.,-4.,n)
    q=r**(1.+rng.random(n))
    for fast in [0,1]:
        R=r**(1.+rng.random(n)) if not fast else (.25*r)**rng.random(n)
        S=np.minimum(r**-2,R**-2)**rng.random(n)
        Q=np.maximum(q,1/S)
        P=np.maximum(R,1/S)
        Z=(q+R+S*q*R)/np.sqrt(Q*P)
        C=np.sqrt(q)/r
        D=np.sqrt(R)/r if not fast else 1/np.sqrt(R)
        check('phase/weight factors '+str(fast),np.max(Z/((1+C)*(1+D))),8.)
        check('crossing/weight factors '+str(fast),np.max(Z*np.maximum(q,R)/(1+C)),16.)
        check('interval commutator edge',np.max(np.minimum(q,R)/np.sqrt(Q*P)),1.)
        check('coefficient derivative',np.max(R*(1+S*q)/(R+S*q*R)),1.)
    # fast bands, including almost purely axial transfers
    R=(.25*r)**rng.random(n)
    S=np.maximum(1,R**-2)*np.maximum(1,(R/r)**2)**rng.random(n)
    E=r*rng.random(n)
    check('axial after averaging',np.max((2+E*S)**2/S),36.)
    # a majorant for the scalar recursion with 1+, 2+ and repeated losses
    for n in [1,12,60,120,600]:
        z=16.
        for _ in range(n):
            z=z+8*sqrt(z)+16
        check('relative induction',z,64*(n+1)**2)
    for e in 2.**(-np.arange(3.,240.,1.)):
        m=np.array([0.,e**4,e**2,e**(2/3),.003,.01,.1,1.,4.])
        V=rng.random(len(m));V/=V.sum()
        for R in [e,e**(2/3),1.]:
            filter=lambda s: np.minimum(1.,s/R**2) if s<0 else (0. if not s else min(1./s,s/R**2))
            val=1+sum(filter(k)*a for k,a in zip(m,V))
            check('uniform frequency envelope',val,1+1/R)
            check('rate at fixed split',e*R+e*e*sqrt(val),e*R+e*e*sqrt(1+sum(V[m>0]/m[m>0])))
def smoothing_geometry():
    for h in [2.**-12,2.**-6,.1,.5,1.]:
        # exact sinc-detuning derivative and integrated mass
        p=np.linspace(-.7,.7,150001)
        def d(x):
            return np.sqrt(1-x*x)
        def gp(x):
            return -x/d(x)
        for u in [h/32,h/8,h/4]:
            for v in [-.1*h,0.,.25*h]:
                delta=v-d(p+u)+d(p)
                deriv=-gp(p+u)+gp(p)
                F=np.minimum(1,h*h/np.maximum(abs(delta),1e-120))
                b=delta/(h*h)
                value=np.exp(.5j*b)*np.sinc(.5*b/pi)
                dv=np.where(abs(b)<1e-3,.5j-b/3.,(np.exp(1j*b)-value)/np.where(abs(b)<1e-3,1.,b))
                check('averaged transfer',np.max(abs(value)/F),2.)
                check('averaged angular derivative',h*np.max(abs(dv*deriv/(h*h))/F),64.)
                check('integrated mass',np.trapezoid(F*F,p),256*h)
    # 1D tent interpolation powers
    for a in [.0001,.012,.5,2.]:
        x=rng.uniform(-3,3,5000)*a
        f=2*np.maximum(0.,1-abs(x)/(2*a))-np.maximum(0.,1-abs(x)/a)
        eq('flat-top filter',f,np.minimum(1.,np.maximum(0.,2-abs(x)/a)))
        check('positive tent representation',abs(f).max(),1.)
if __name__=='__main__':
    identities()
    scales()
    smoothing_geometry()
    for k,(n,m) in sorted(res.items()):
        print(f'{k:45s} n={n:5d} max ratio {m:.9g}')
    print('PASS')

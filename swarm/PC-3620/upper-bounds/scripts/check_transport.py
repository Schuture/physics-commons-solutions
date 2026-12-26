#!/usr/bin/env python3
"""Finite tests of the independent-partition transport estimate and shifted indicator argument."""
import os
for v in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:
    os.environ[v]='1'
import numpy as np
import scipy.linalg as la
from math import pi,sqrt,log
rng=np.random.default_rng(205115)
stats={}
def check(k,x,y):
    assert x<=y+1e-10*max(1e-20,abs(y)),(k,x,y)
    n,m=stats.get(k,(0,0))
    stats[k]=n+1,max(m,x/y if y else 0.)
def eq(k,x,y,tol=2e-10):
    check(k,la.norm(x-y),tol*max(1.,la.norm(y)))
def herm(n):
    T=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    T+=T.conj().T
    return T/la.norm(T,2)
def tr1(A):
    return la.svdvals(A).sum()
def adj(A):
    return A.conj().T
def integ(H,T,S):
    v,U=la.eigh(H)
    E=(v[:,None]-v[None,:])*S
    return U@(S*np.sinc(.5*E/pi)*np.exp(.5j*E)*(adj(U)@T@U))@adj(U)
def partitions():
    n=28
    x=rng.uniform(-.4,.4,(n,2))
    diff=x[:,None]-x[None,:]
    ds=la.norm(diff,axis=-1)
    z=np.sqrt(1.-np.sum(x*x,axis=1))
    e=.17
    H0=np.diag(z+.3*rng.normal(size=n))
    B=herm(n)
    A=H0-e*B
    # finite random shifts with exact projection support test
    for R in [.012,.042,.123,.236]:
        d=R/12
        h=.61
        shift=rng.random(2)
        fine=np.floor(x/d+shift)
        M=(fine[:,None,:]==fine[None,:,:]).all(axis=-1)
        C=H0-e*B*M
        sig=(ds>=R*.5)&(ds<=R*2.)
        S=2.7/R
        W=la.expm(1j*S*A); W0=la.expm(1j*S*C)
        D=W-W0
        E=0.
        count=240
        for j in range(count):
            g=(x/h+rng.random(2))
            coarse=np.floor(g)
            cross=(coarse[:,None]!=coarse[None,:]).any(axis=-1)
            near=h*np.min(abs(g-np.rint(g)),axis=1)<3*R
            Y=B*sig*cross
            Q=integ(C,Y,S)
            eq('fine integral rows near target edges',Q[~near,:],np.zeros_like(Q[~near,:]))
            eq('fine integral columns near target edges',Q[:,~near],np.zeros_like(Q[:,~near]))
            check('two boundary gains',tr1(W@Q@adj(W)-W0@Q@adj(W0)),2*la.norm(D[:,near])*la.norm(Q))
            E+=la.norm(D[:,near])**2/count
        check('restricted unitary mean square',E,20*R/h*la.norm(D)**2)
        for s in [.01,1.,12.]:
            for T in [1.,.6]:
                full=la.expm(1j*(s*T)*A)
                f=la.expm(1j*(s*T)*C)
                strong=integ(A,-B*(~M),s*T)
                weak=integ(C,-B*(~M),s*T)
                eq('Duhamel frame change',adj(full)@(full-f),np.eye(n)-adj(full)@f)
                J=full@adj(f)
                rel=J-np.eye(n)-1j*e*strong
                eq('real part gives squared difference',la.norm(f-full)**2,-2*np.trace(rel).real)
                bound=e*s*T*la.norm(B*(~M))
                check('a priori finite supremum',la.norm(full-f),bound)
def shifted():
    # A uniform point shift across cell edges, including multiple jumps and an orientation mask.
    m=130; n=17
    p=rng.uniform(-1,1,(n,2))
    v=rng.uniform(-1,1,(n,2));v=v/la.norm(v,axis=1)[:,None]
    w=rng.random(n)
    # Moving vector on the diameter of a test contour
    for S in [1.,16.,130.]:
        H=herm(n)
        P=np.diag(1.+rng.random(n))
        M=np.linspace(-1.,1.,m,endpoint=False)+1./m
        Q=[]
        for r in M:
            a,U=la.eigh(H+r*P)
            op=U@np.diag(S*np.exp(.5j*S*a)*np.sinc(.5*S*a/pi))@adj(U)
            Q.append(op)
        Q=np.stack(Q)
        check('sample fixed vector smoothing',np.mean(la.norm(Q@w,axis=1)**2),20*S*la.norm(w)**2)
        for j in range(20):
            shift=rng.random((1,2))
            def value(t):
                s=p+v*t[...,None,None]*.23+shift
                Z=np.floor(s/.87)
                Z1=np.floor((s+np.array([.06,.21]))/.87)
                return (Z!=Z1).any(axis=-1)*w*(1+.02*t[...,None])
            tx=value(M)
            zsum=np.zeros_like(tx)
            prev=np.zeros_like(tx)
            cost=0.
            for l in range(9):
                step=2./(2**l)
                sh=np.floor((M+1.)/step)*step-1.
                next_=value(sh)
                dd=next_-prev
                val=(Q@dd[...,None])[...,0]
                tmp=la.norm(val)/np.sqrt(m)
                check('dyadic indicator estimate',tmp**2,20*S*la.norm(value(np.arange(2**l)*step-1.)-(
                      value(np.floor(np.arange(2**l)/2)*step*2-1.) if l else np.zeros(n)))**2+1e-28)
                cost+=tmp
                zsum+=dd
                prev=next_
            err=tx-zsum
            check('last step difference',la.norm((Q@err[...,None])[...,0]),S*la.norm(err))
            check('moving test vector total',la.norm((Q@tx[...,None])[...,0])/np.sqrt(m),cost+S*la.norm(err)/np.sqrt(m))
def scalar():
    for T in [2.,8.,16.,2.**30]:
        Q0=1/T
        Q=Q0*2**rng.uniform(0,np.log2(T),5000)
        R=2**rng.uniform(-np.log2(T)*1.5,-.5*np.log2(T),5000)
        Z=np.minimum(1.,T*Q*R)*R/np.sqrt(Q*R)
        check('full comm with boundary',Z.max(),1.)
        check('restricted exponent term',np.max(T**.25*np.sqrt(R)),1.)
        check('direct product term',np.max(np.minimum(Q,R)/np.sqrt(Q*R)),1.)
    # Basic self-consistency using an unknown A >= 0
    for l in [1,3,10,100,300,3000]:
        k=32*l**5
        a=(k+sqrt(k*k+4*k))/2
        check('solution of A^2 <= k(1+A)',a,k+1)
        for h in [1,4,12,40,160]:
            z=1.
            b=13*sqrt(l)
            c=13*l*(1+a)
            for _ in range(h):
                z+=b*sqrt(z)+c
            check('recursive majorant',z,4*(1+h*h*(b*b+c)))
def gap_hole():
    for i in range(25):
        sigma=2.**rng.uniform(-12,-2)
        # nearly opposite with transverse sum tiny compared with sqrt(sigma)
        p=rng.uniform(-.48,.48,(24000,2))
        p1=-p+rng.uniform(-.01,.01,p.shape)*sqrt(sigma)
        d=np.sqrt(1-(p*p).sum(axis=1))
        d1=np.sqrt(1-(p1*p1).sum(axis=1))
        base=la.norm(np.c_[p1-p,d1+d],axis=1)
        check('chord deficit',np.max(2-base),.25*sigma)
        R=2+rng.choice([-1.,1.],len(p))*sigma
        axial=np.sqrt(R*R-((p1-p)**2).sum(axis=1))
        check('axial detuning',.5*sigma,np.min(abs(axial-d-d1)))
if __name__=='__main__':
    partitions()
    shifted()
    scalar()
    gap_hole()
    for k,(n,v) in sorted(stats.items()):
        print(f'{k:48s} n={n:5d} max ratio {v:.8g}')
    print('PASS')

def weighted_anti():
    # The unperturbed part of the kernel multiplication is a diagonal detuning
    n=22
    for j in range(48):
        delta=rng.uniform(-2,2,n)
        K=herm(n)
        d=.1*rng.uniform(.1,1.)
        e=rng.uniform(0,d)
        z=rng.normal(size=n)+1j*rng.normal(size=n)
        z[abs(delta)<.5*d]=0
        F=z*delta
        D=np.diag(delta)+e*K
        a,U=la.eigh(D)
        for S in [.01,.1,1.,10.,100.]:
            X=np.diag(S*np.exp(.5j*S*a)*np.sinc(.5*S*a/pi))
            X=U@X@adj(U)
            R=(la.expm(1j*S*D)-np.eye(n))@z/1j
            eq('detuned signal integrated derivative',X@F,R-e*X@K@z)
            check('detuned endpoint',la.norm(R),2*la.norm(z))
            check('residual ideal cost',la.norm(e*X@K@z),e*S*la.norm(z))
    # numerical exponent checks over physically relevant ranges
    n=100000
    e=2.**rng.uniform(-220,-20,n)
    D=e**rng.random(n)
    r=e**(2./3.)
    phi=r*(np.sqrt(D)/r)**rng.random(n)
    S=e**(-2*rng.random(n))
    invroot=1/np.sqrt(phi)
    m=np.minimum(phi*np.sqrt(S),(phi/np.sqrt(S)+e)/D)*invroot
    k=D**(-.25)+r/D
    check('gain at detuned angular scales',np.max(m/k),1.)
    check('quarter power above sqrt(D)',np.max(1/np.sqrt(np.sqrt(D))/k),1.)
    check('bottom cost absorbed',np.max(r/D/k),1.)
    check('improved detuning estimate',np.max(k*D**(1./3.)),2.)
    beta=e**(2*rng.random(n))
    end=np.minimum(1/beta,beta/D**2)*r**2
    check('spectral endpoint cost',np.max(end),1.)
    rho=rng.random(n)
    nrm=1+rho*(e**(-.25)+r/e)  # the bottom group has D=e
    t=e*e*nrm
    check('smallest group spectral cost',np.max(e**2*rho**2*r**2/t/t),1.)
    print('Anti weights')
    for name,(N,rmax) in sorted(stats.items()):
        if name in ['detuned signal integrated derivative','detuned endpoint','residual ideal cost','gain at detuned angular scales','quarter power above sqrt(D)','bottom cost absorbed','improved detuning estimate','spectral endpoint cost','smallest group spectral cost']:
            print(f'{name:48s} n={N:5d} max ratio {rmax:.8g}')
    print('PASS')

if __name__=='__main__':
    weighted_anti()

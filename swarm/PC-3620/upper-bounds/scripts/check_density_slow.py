#!/usr/bin/env python3
"""Finite checks for the almost empty interval argument, transverse part."""
import os
for key in ("MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[key]="1"
import numpy as np
import scipy.linalg as la
from math import log,sqrt,pi
from scipy.integrate import solve_ivp
rng=np.random.default_rng(2461)
stats={}
def b(k,x,y):
    r=np.asarray(x)/np.asarray(y)
    assert np.max(r)<=1+1e-6,(k,x,y)
    n,m=stats.get(k,(0,0))
    stats[k]=n+r.size,max(m,np.max(r))
def fourier():
    B=48;k=8;m=6;M=m*B;N=2048
    x=np.arange(N)*2*pi*B/N
    X=np.sin(x/(2*B))**(2*k)
    a=np.arange(19,78)
    q=np.r_[np.arange(55,524,5),-np.arange(55,524,5)]
    u=q/M
    cs=np.vstack([np.cos(a[:,None]*x/B),np.sin(a[:,None]*x/B)])
    U=(np.exp(-1j*u[:,None]*x)@(X*cs).T)/(m*N*sqrt(M))
    A=np.hstack([U*np.exp(-2j*pi*q[:,None]*j/m) for j in range(m)])
    b('coefficient norm',la.norm(A,2),sqrt(B)/M)
    cov=A@A.T
    qa,qb=np.meshgrid(q,q,indexing='ij')
    b('periodic alias',abs(cov[(qa+qb)%m!=0]),1.e-14)
    b('equal-sign cancellation',abs(cov[qa*qb>0]),1.e-14)
    b('even covariance diagonal',abs((abs(A)**2).sum(1)[:len(u)//2]-
                               (abs(A)**2).sum(1)[len(u)//2:]),1.e-14)
    for t in [1.02,1.9,2.5,6.8]:
        v=abs((X*np.exp(1j*x*t)).sum()/N)
        b('Fourier tail',v,2*(k/(B*t))**k+5.e-14)
    S=rng.choice([-1.,1.],size=(A.shape[1],60))
    b('sign average bound sample',abs(A@S),5.*sqrt(B)/M)
    for p in np.linspace(.25,.75,40):
        l=round(2*p*B)
        F=abs((X*np.exp(1j*x*(2*p-l/B))).mean())
        b('envelope central value',1/(10*sqrt(k)),F)
        b('envelope harmonic leakage',abs((X*np.exp(1j*x*(2*p+l/B))).mean()),1.e-13)
def ode():
    B=24;k=6;L=2*pi*B;t=np.arange(16000)*L/16000
    J=np.array([[0.,-1.],[1.,0.]])
    for p in [.335,.625,.812]:
        a=round(2*p*B)
        X=np.sin(t/(2*B))**(2*k)
        e=1.e-5
        v=np.array([np.cos(p*t),np.sin(p*t)])
        trig=np.array([np.cos(a*t/B),np.sin(a*t/B)])
        W=np.einsum('it,jt,kt,t->ijk',trig,v,v,X)*L/(len(t)*p)
        b('first variation trace',abs(W[:,0,0]+W[:,1,1]),1.e-10)
        Q=np.array([[W[0,0,0],W[0,0,1]],[W[1,0,0],W[1,0,1]]])
        b('first variation anisotropy',B/(30*sqrt(k)),la.svdvals(Q)[1])
        def transfer(signs):
            def fun(x,F):
                c=np.array([np.cos(p*x),np.sin(p*x)])
                amp=np.sin(x/(2*B))**(2*k)*(signs[0]*np.cos(a*x/B)+signs[1]*np.sin(a*x/B))
                return (e/p*amp*J@np.outer(c,c)@F.reshape(2,2)).ravel()
            return solve_ivp(fun,[0,L],np.eye(2).ravel(),atol=1.e-13,rtol=2.e-12,max_step=.5).y[:,-1].reshape(2,2)
        base=transfer([-1,-1])
        for j,s in enumerate([[1,-1],[-1,1]]):
            A=transfer(s);R=la.solve(base,A)
            b('determinant one',abs(la.det(R)-1),1.e-9)
            b('two selected signs',la.norm(R-np.eye(2)-2*e*J@W[j]),5*(e*L/p)**2)
        for _ in range(30):
            u=rng.uniform(-pi,pi,size=24)
            d=rng.dirichlet(np.ones(24)*.2)
            v=np.array([np.cos(u),np.sin(u)])
            S=np.vstack([np.cos(2*u),np.sin(2*u)])
            tr=np.einsum('ijk,jr,kr->ir',W,v,v)
            b('projective detection',.5*la.svdvals(Q)[1],la.norm((d*S)@tr.T))
            b('harmonic trace',abs(np.trace((d*S)@S.T)-1),1.e-13)
            A=la.expm(rng.uniform(-3,3)*J@W[0]/la.norm(W[0]))
            b('circle coefficient',1/la.norm(A,2),1./la.norm(la.inv(A)@v,axis=0))
    for _ in range(400):
        A=la.expm(J*rng.uniform(-pi,pi))@np.diag([40.,.025])@la.expm(J*rng.uniform(-pi,pi))
        b('periodic vector mismatch',la.svdvals(A-np.eye(2))[1],(2+abs(np.trace(A)))/(la.norm(A,2)-1))
        B=la.expm(rng.uniform(-5.,5.)*J@W[1]/la.norm(W[1]))
        b('subinterval vs prefixes',la.norm(A@la.inv(B),2),max(la.norm(A,2),la.norm(B,2))**2)
def cluster():
    # finite Bloch family: HS count control and codimension-two bracket
    N=35;M=7;inds=np.arange(-N,N+1)
    w=np.r_[0.,rng.normal(size=N)]
    w[22:]=0
    C=la.toeplitz(np.r_[w,np.zeros(N)])/M
    for x in np.linspace(.12,1.4,9):
        D=(inds/M)**2-x
        A=np.diag(D)+C
        t=.04
        I=1/np.sqrt(np.abs(D)+t)
        W=I[:,None]*C*I
        b('square sum cutoff',la.norm(W)**2,(abs(C).max()*(I**2).sum())**2)
        n=(abs(la.eigvalsh(A))<t).sum()
        r=(la.svdvals(W)>.125).sum()
        b('spectral count by graph',n,(abs(D)<4*t).sum()+r+1.e-12)
        # finite differences different phases with shared codim-one restriction
        A=np.diag(rng.normal(size=80)+2)+np.diag(-np.ones(79),1)+np.diag(-np.ones(79),-1)
        A=A.astype(complex)
        curves=[]
        for z in [1,-1,1j,np.exp(.7j)]:
            A[0,-1]=z;A[-1,0]=np.conj(z);curves.append(la.eigvalsh(A))
        counts=[((ev>x)&(ev<=x+.4)).sum() for ev in curves]
        b('phase endpoint bracket',max(counts)-min(counts),2)
    v=np.floor(80*rng.random(1500))/80+rng.random(1500)*.00001
    v=np.r_[v,.05*rng.random(270),np.repeat(.3,200)]
    # entropy increase and mass off the largest child
    total=0;H0=0
    for j in range(9):
        parent=np.floor(v*4**j).astype(int)
        child=np.floor(v*4**(j+1)).astype(int)
        n0=np.unique(parent,return_counts=True)[1]
        n1=np.unique(child,return_counts=True)[1]
        H=(n0*np.log(n0)).sum()-(n1*np.log(n1)).sum()
        lost=0
        for p in np.unique(parent):
            mass=np.unique(child[parent==p],return_counts=True)[1]
            lost+=mass.sum()-mass.max()
        b('discarded cluster mass',lost,H/log(2)+1.e-10)
        total+=H
        if not j:H0=(n0*np.log(n0)).sum()
    b('entropy telescope',total,H0)
if __name__=='__main__':
    fourier();ode();cluster()
    for key,(n,r) in sorted(stats.items()):print(f"{key:32s} n={n:6d} max ratio {r:.9g}")
    print("PASS")

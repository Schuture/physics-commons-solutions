#!/usr/bin/env python3
"""Numerical and exact small tests for the quantitative return to Maxwell."""
import math
import numpy as np
import scipy.linalg as la
from fractions import Fraction as F

rng=np.random.default_rng(3260336)
def curl_id():
    # Tangential variables and physical sign convention.
    worst=0
    for _ in range(200):
        q=rng.normal(size=3);q*=np.sqrt(2)/la.norm(q)
        E=np.cross(q,rng.normal(size=3))
        B=1j*np.cross(q,E);X=E[:2];Y=np.array([B[1],-B[0]])
        P=np.outer(q[:2],q[:2])
        Q=np.eye(2)*(q[:2]@q[:2])-P
        err=np.r_[1j*q[2]*X-(Y-P@Y/2),1j*q[2]*Y-(Q@X-2*X),
             E[2]-1j*(q[:2]@Y)/2]
        worst=max(worst,la.norm(err))
    print('tangential law on 200 plane waves',float(worst))
    assert worst<1e-12

def step():
    # Exact synthetic scalar channels and endpoint interpolation formula.
    rem=0;dis=0;growth=0;var=0
    for i in range(200):
        p=rng.uniform(0,6)
        A=np.array([[0,1],[p-2,0]])
        h=rng.uniform(.01,.6)
        x=rng.normal(size=2);y=rng.normal(size=2)
        Q=la.expm(h*A)
        e=y-Q@x
        def w(t):return la.expm(t*A)@x+(t/h)*(la.expm((t-h)*A)@e)
        t=rng.uniform(0,h)
        d=(w(t+1e-6)-w(t-1e-6))/(2e-6)-A@w(t)
        der=la.expm((t-h)*A)@e/h
        dis=max(dis,la.norm(der-d)/(1+la.norm(d)))
        growth=max(growth,la.norm(der)*h/la.norm(e)/np.exp(h*la.norm(A,2)))
        r=la.norm(Q-sum(np.linalg.matrix_power(h*A,j)/math.factorial(j) for j in range(11)))
        rem=max(rem,r/(2.e-14+np.exp(h*la.norm(A,2))*(h*la.norm(A,2))**11/math.factorial(11)))
        assert la.norm(w(h)-y)<1e-12
        # Local integral bound via FTC on a random smooth vector f.
        ts=np.linspace(0,h,301)
        ar=rng.normal(size=(6,3))
        a=ts[:,None]**np.arange(6)[None,:]@ar
        da=ts[:,None]**np.arange(5)[None,:]@(np.arange(1,6)[:,None]*ar[1:])
        norm=lambda z:np.trapezoid((z*z).sum(1),ts)
        var=max(var,h*(a*a).sum(1).max()/(2*norm(a)+2*h*h*norm(da)))
    print('interpolated residual, growth ratio, exponential remainder ratio, trace ratio',
          *map(float,[dis,growth,rem,var]))
    assert dis<1e-7 and max(growth,rem,var)<1.

def grad_project(X,k):
    V=np.fft.fftn(X,axes=(0,1,2))
    Y=(k[...,None,:]@V)
    Y=k[...,None]*Y/np.maximum(np.sum(k*k,axis=-1),1)[...,None,None]
    return np.fft.ifftn(Y,axes=(0,1,2)).real
def static():
    n=17
    k=np.stack(np.meshgrid(*[np.fft.fftfreq(n)*n]*3,indexing='ij'),axis=3)
    z=np.stack(np.meshgrid(*[np.arange(n)/n]*3,indexing='ij'),axis=3)
    axes=np.eye(3)
    sums=[axes[i]+axes[j] for i in range(3) for j in range(i)]
    difs=[axes[i]-axes[j] for i in range(3) for j in range(i)]
    d=np.r_[axes,sums,difs]
    waves=np.cos((z@d.T)*2*np.pi)
    terms=d[:,:,None]*d[:,None,:]/(d*d).sum(1)[:,None,None]
    assert la.norm(terms.sum(0)-3*np.eye(3))<1.e-12
    idx=np.triu_indices(3)
    W=terms[:6,idx[0],idx[1]].T
    print('six-direction dyad determinant',float(la.det(W)))
    assert abs(la.det(W))>.1
    T=rng.normal(size=(3,3));T+=T.T.copy()
    for rho in [.035,.016,.007]:
        t=2+1.25*rho
        c=t+3*rho**2/(2*t)
        target=t*np.eye(3)+rho**2*.001*T
        def effective(alpha):
            e=c+rho*waves@np.sqrt(alpha)
            X=np.zeros((*z.shape[:3],3,3))
            for _ in range(14):
                X=-grad_project((e-c)[...,None,None]*(X+np.eye(3)),k)/c
            E=X+np.eye(3)
            return (e[...,None,None]*E).mean((0,1,2))
        alpha=np.ones(9)
        costs=[]
        for j in range(7):
            A=effective(alpha)
            costs.append(la.norm(A-target))
            if j==0:
                ratio=la.norm(A-c*np.eye(3)+rho*rho*3*np.eye(3)/(2*c))/rho**3
            alpha[:6]+=2*c/rho**2*la.solve(W,(A-target)[idx])
        print('rho, expansion remainder/rho^3, contraction error start and end, max |alpha-1|',
           rho,*map(float,(ratio,costs[0],costs[-1],max(abs(alpha-1)))))
        assert ratio<2. and costs[-1]<costs[0]*.0001 and min(alpha)>0

def flux():
    # Finite Hodge test of the gradient residual estimate and magnetic correction.
    n=13
    B=la.qr(rng.normal(size=(n,n)))[0]
    D=B[:,:5];P=B[:,5:]
    C=(P*rng.uniform(1,10,P.shape[1]))@P.T
    e=np.diag(rng.uniform(1,3,n))
    A=np.diag(rng.uniform(1,3,n))
    x=P@rng.normal(size=P.shape[1])
    correct=lambda M:x-D@la.solve(D.T@M@D,D.T@M@x)
    y=correct(e);z=correct(A)
    worst=0
    for j in range(500):
        y1=z+D@rng.normal(size=D.shape[1])
        w=rng.normal(size=n)
        v=A@z+C@w
        assert la.norm(C@(y1-y))<1.e-11
        assert la.norm(D.T@v)<1.e-11
        ratio=la.norm(y1-y)/la.norm(e@y1-v)
        worst=max(worst,ratio)
        H=1j*la.pinv(C)@(e@y)
        assert la.norm(C@(H-1j*w)-1j*A@z-1j*(e@y-v))<1.e-11
    print('Hodge gradient upper-bound ratio',float(worst));assert worst<1
def sizes():
    P=20;R=97;D=10*P-R
    print('powers of rho for period^-1, width, squared width, voxel denominator, length in waves^-1',
          R,D,D-R,R+60*P+1,D+R)
    assert R==97 and D==103 and D-R==6 and R+60*P+1==1298
    assert 1/10<1/(2*np.pi)
    assert 2*np.sqrt(2)/(2*np.pi)<.5
    assert 26*4/(2-13/1024)<1024
    assert (1/10)/2**10/4>16/2**24
    assert F(24-1,2)>10
    for m in (1,2,5,9,21):
        ell=1/m
        shell=m**3-(max(m-2,0))**3
        assert shell<=6*m*m
if __name__=='__main__':
    curl_id();step();static();flux();sizes()

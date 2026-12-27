#!/usr/bin/env python3
"""Small-case stress tests of the vertical and horizontal resonance estimates."""
import math
import numpy as np
import scipy.linalg as la
from scipy.integrate import solve_ivp
from fractions import Fraction as F
pi=np.pi
rng=np.random.default_rng(3363620)

def coeff(t,p,s):
    return (t,p/t-1) if s else (1.,p-t)
def matrix(t,p,s,l):
    u,r=coeff(t,p,s)
    return la.expm(np.array([[0,u],[r,0]])*l)
def quarters():
    # Two detuned quarter-wave designs, two polarizations and a shared
    # material offset. Measure the small trace excess without cancellation.
    worstgap,sep=1e12,1e12
    maxerr=0
    sizes=[]
    for rho in (.2,.11,.04,.02,.008,.003):
        h=rho**20
        for j in range(4):
            theta=rho*j/12
            a=2+rho+theta
            for s in (0,1):
                ps=np.r_[np.linspace(-.1,2+theta,901),1+np.linspace(-.8,.8,2001)*rho,
                         1/(1/a+1/(2+rho/3+theta)),1/(1/a+1/(2+2*rho/3+theta))]
                def char(t):
                    u,r=coeff(t,ps,s)
                    u+=h*h
                    r-=h*h
                    k=np.sqrt(-u*r)
                    return u,r,k
                ux,rx,kx=char(a)
                q=ps-theta
                A=2+rho-q
                for direction in (-1,1):
                    q0=q+direction*1e-6*rho**2
                    def phase(t):
                        u,r,k=char(t)
                        angle=.5*pi/np.sqrt(t-theta-q0)
                        return (np.rint(angle/h)*h)*k
                    L=phase(a)
                    checks=[]
                    for c in (1/3,2/3):
                        b=2+c*rho+theta
                        uy,ry,ky=char(b)
                        R=phase(b)
                        z=ux*ky/(uy*kx)
                        eps=abs(ux*ry-uy*rx)
                        err=max(abs((z-1/z)*kx*ky+ux*ry-uy*rx))
                        gain=(z-1)**2/z*np.sin(L)*np.sin(R)-4*np.cos((L+R)/2)**2
                        trace=2*np.cos(L)*np.cos(R)-(z+1/z)*np.sin(L)*np.sin(R)
                        maxerr=max(maxerr,err,max(abs(trace+2+gain)))
                        checks.append((eps,gain))
                    worstgap=min(worstgap,min(np.maximum(checks[0][1],checks[1][1])*A**2/rho**4))
                    sep=min(sep,min(np.maximum(checks[0][0],checks[1][0]))/rho**2)
        # Integrable length factor over a much coarser grid.
        N=math.ceil(rho**-2)
        q0=np.linspace(-1,2,N+1)
        s=sum((2+rho/3-q0)**-.5)
        assert s<3*(N+1)
        sizes.append(s/N)
    print('two plateaux, separation/rho^2, trace margin scaled, transfer identity error',
          *map(float,(sep,worstgap,maxerr)))
    print('quarter lengths divided by grid count',*map(float,sizes))
    assert sep>1/200 and worstgap>1e-8 and maxerr<1.e-12

def center_shift():
    # Discrete periodic approximation. Eigenvalues near p=0 of B_0
    # must leave the zero neighborhood at a definite speed.
    n=112
    D=6*(np.eye(n)-np.roll(np.eye(n),1,axis=0))
    rho=.07
    t=2+rho*rng.uniform(-1,1,n)
    mus=[]
    for theta in np.linspace(0,rho/4,41):
        a=t+theta
        mus.append(np.r_[la.eigvalsh(D.T@D-np.diag(a)),
                         la.eigvalsh(D.T@(D/a[:,None]))-1])
    mus=np.array(mus)
    slopes=-np.diff(mus,axis=0)/(rho/4/40)
    near=slopes[abs(mus[:-1])<.3]
    print('zero-offset test: minimum eigenvalue slope near zero, best distance',
          float(near.min()),float(np.abs(mus).min(axis=1).max()))
    assert near.min()>.22 and abs(mus).min(axis=1).max()>1e-4
    # Only close ranks can contribute. Relative shift for channel two.
    mid=mus[:,n:]+1
    assert np.max(mid[1:]-(1-rho/4/40/3)*mid[:-1])<1e-10

def budgets():
    for j in range(1,24):
        x=2.**-j
        ts=x*2.**np.arange(j+1)
        assert sum(ts**-.5)<4*x**-.5
        for T0 in (x,1.,3.):
            b=.004
            for T in (T0,1.6*T0,2*T0):
                X=1e-4*T*b
                for E0 in (T0*b/2,T0,6*T0):
                    xi=X/E0
                    M=math.ceil(25*E0/(1e-4*T0*b))
                    assert xi<=.00040001 and xi*M>=24.99
                    assert M*pi/np.sqrt(E0)<=2e6/(b*np.sqrt(T0))
    assert 20+4<97 and 2*47+2<97 and 2*97+4<199<10*20
    print('dyadic barrier sizes and exponent budgets passed')

def midpoint():
    maxrat=0;err=0
    for j in range(100):
        U=la.qr(rng.normal(size=(2,2)))[0]
        U[:,1]+=rng.uniform(-4,4)*U[:,0]
        r=rng.uniform(1.001,1.15)
        H=(U*np.array([r**6,r**-6]))@la.inv(U)
        v=rng.normal(size=2)
        w,z=H@v,H@(H@v)
        err=max(err,la.norm(w-(v+z)/np.trace(H)))
        maxrat=max(maxrat,la.norm(w)*r**6/(la.norm(v)+la.norm(z)))
    print('centered barrier identity error, ratio',float(err),float(maxrat))
    assert maxrat<=1 and err<1.e-11

def horizontal():
    lo=np.inf;err=0;gain=0
    for x in (4e-4,2e-4,1e-4,2e-5,1e-6):
        for d in np.linspace(-1,1,17)*x/16:
            Y=solve_ivp(lambda s,u:(np.array([[0,1],[x*math.cos(2*s)-d-1,0]])@u.reshape(2,2)).ravel(),
                (0,pi),np.eye(2).ravel(),method='DOP853',rtol=3.e-14,atol=3.e-16)
            U=-Y.y[:,-1].reshape(2,2)
            first=np.eye(2)+pi*np.array([[0,x/4+d/2],[x/4-d/2,0]])
            err=max(err,la.norm(U-first,2)/(10*x*x))
            lo=min(lo,(la.eigvals(U).real.max()-1)/x)
            gain=max(gain,abs(la.det(U)-1))
    print('horizontal resonance gain/xi, remainder/budget, determinant error',
          float(lo),float(err),float(gain))
    assert lo>.5 and err<1 and gain<1.e-12

def ordered_forms():
    # Discrete circle analogue of the form-slope and inverse arguments.
    n=48
    A=np.roll(np.eye(n),-1,axis=1).astype(complex)
    A[-1,0]=np.exp(2j*pi*.16);A=6*(A-np.eye(n))
    S=la.inv(la.sqrtm(A.conj().T@A+np.eye(n)).astype(complex))
    t=rng.uniform(1.99,2.01,size=n)
    def f(p,a):
        u=(t if a else np.ones(n))+.001*p
        r=(p/t-1 if a else p-t)+.0001*p**2
        return A.conj().T@(A/u[:,None])+np.diag(r)
    mind=1.e9;K=0
    for a in (0,1):
        for p in np.linspace(-.1,4.9,32):
            delta=.1
            M=f(p,a)
            X=f(p+delta,a)-(1-.002*delta)*M
            mind=min(mind,la.eigvalsh(X)[0]/delta)
            gap=min(1,min(abs(la.eigvalsh(M))))
            K=max(K,gap*la.norm(la.inv(S@M@S),2))
    print('monotonicity margin, largest H1 to dual inverse times gap',
          float(mind),float(K))
    assert mind>.125 and K<20

def hodge():
    # Truncated spectral space, nonconstant real weight. P Q=0 and
    # weighted horizontal equation checked by a generalized eigenproblem.
    n=21
    for shift in [0,.27]:
        q=np.indices((5,5)).reshape(2,-1).T-2+shift
        n=len(q)
        P=np.zeros((2*n,n))
        for j in range(n):P[j*2:j*2+2,j]=q[j]
        Q=np.kron(np.eye(n),np.array([[0.,-1],[1,0]]))@P
        V=rng.normal(size=(n,n));V=(V+V.T)/50
        W=la.inv(np.eye(n)+V)
        A=P@W@P.T;B=Q@W@Q.T
        assert la.norm(A@B)<1.e-12
        ref=la.eigvalsh(np.diag((q*q).sum(1)),np.eye(n)+V)
        err=la.norm(la.eigvalsh(A+B)-np.repeat(ref,2),np.inf)
        print('finite horizontal spectral reduction, shift',shift,'error',float(err))
        assert err<1.e-12

def shells():
    a=0.
    for L in (60,110,210,500):
        k=np.arange(-L//2,L//2)
        E=(k*2*pi/L)**2
        s=(E[:,None]+E).ravel()
        for T in (.001,.02,.5,1.,1.5,3.1):
            for b in (.02,.05,.1,.12):
                if L*b*T<1:continue
                n=(abs(s-T)<=10*T*b).sum()
                a=max(a,n/(T*b*L**2))
    print('shell count largest ratio to T b L^2',float(a))
    assert a<10
    # Optimize s at many small fictitious resonances by direct interval unions.
    for b in (.01,.02):
        L=160
        ts=[1.1,1.2]
        k=np.arange(-L//2,L//2)
        E=(k*2*pi/L)**2
        ranges=[]
        for T in ts:
            target=(E[:,None]+E).ravel()
            for y in target:
                if abs(y-T)<=10*b:
                    r=(y/T-1)/b
                    x=b**4/(100*T*b)
                    if r+x>=0 and r-x<=1:ranges.append((max(r-x,0),min(r+x,1)))
        right=0;total=0
        for p,q in sorted(ranges):
            total+=max(0,q-max(p,right));right=max(right,q)
        assert total<=sum(y-x for x,y in ranges)+1e-12 and total<1
        print('offset union lengths',b,len(ranges),total)
if __name__=='__main__':
    quarters();center_shift();budgets();midpoint();horizontal();ordered_forms();hodge();shells()

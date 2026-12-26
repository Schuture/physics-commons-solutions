#!/usr/bin/env python3
"""Small-case checks for the commensurate scalar construction in comb.md.
No numerical result from these tests is used to certify an infinite system.
"""
import os
for key in ['MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS']:
    os.environ[key]='1'
import math
import numpy as np
import scipy.linalg as la
from scipy.integrate import solve_ivp
from numpy.polynomial.chebyshev import chebvander
rng=np.random.default_rng(446642934)
stats={}
def check(k,a,b):
    r=np.max(np.asarray(a)/b)
    assert np.isfinite(r) and r<=1+5e-10,(k,a,b)
    n,w=stats.get(k,(0,0.))
    stats[k]=n+np.size(a),max(r,w)
def close(k,a,b,tol=1.e-9):
    check(k,np.abs(a-b),tol*np.maximum(1.,np.abs(b)))
class Comb:
    def __init__(self,N):
        self.N=N
        self.h=2./N
        self.g=.75*self.h
        self.c=self.h*(np.arange(N)+.5)
        self.l=self.c-.5*self.g
        self.u=self.c+.5*self.g
        self.I=np.eye(N,dtype=bool)
        self.sign=(-1.)**np.arange(N-1,-1,-1)
        self.T=np.mean([self.Q(self.mu(np.full(N,p))) for p in 2.*np.pi*np.arange(256)/256],axis=0)
        self.omega=la.solve(self.T,np.r_[np.zeros(N-1), 2.**max(1,N-1)])
    def mu(self,x):
        return self.c+.5*self.g*np.cos(x)
    def a(self,mu):
        return np.sqrt(mu*np.prod(np.where(self.I,1.,(mu[:,None]-self.l)*(mu[:,None]-self.u)),axis=1))
    def Q(self,mu): # change of basis by Chebyshev polynomials centered at 1
        return chebvander(mu-1.,self.N-1).T*(self.sign/self.a(mu))[None,:]
    def diff(self,mu):
        return np.where(self.I,1.,mu[:,None]-mu[None,:])
    def psi(self,x):
        m=self.mu(x)
        return 2.*self.a(m)/np.abs(np.prod(self.diff(m),axis=1))
    def W(self,x):
        return -self.g*np.cos(x).sum(axis=0)
    def Ainvder(self,x):
        m=self.mu(x)
        return la.solve(self.Q(m),self.T)
    def check_identities(self):
        N=self.N
        for _ in range(100):
            x=rng.uniform(.01,2*np.pi-.01,N)
            mu=self.mu(x)
            psi=self.psi(x)
            W=self.W(x)
            Q=self.Q(mu)
            close("linear translation",la.solve(self.T,Q@psi),self.omega,1e-8)
            inv=la.solve(Q,self.T)
            y=self.mu(rng.uniform(0.,2*np.pi,N))
            # Lagrange interpolation formula for Q(mu)^-1 Q(y).
            num=np.array([[np.prod(np.delete(yk-mu,j)) for yk in y] for j in range(N)])
            L=num/np.prod(self.diff(mu),axis=1)[:,None]
            explicit=L*(self.a(mu)*self.sign)[:,None]*(self.sign/self.a(y))[None,:]
            close("inverse Jacobian product",la.solve(Q,self.Q(y)),explicit,1e-8)
            check("pointwise inverse Jacobian",abs(explicit),2.**10*N**5)
            check("averaged inverse Jacobian",abs(inv).sum(axis=1),2.**10*N**6)
            check("true velocity",psi,24.*N**2)
            check("potential Lipschitz",la.norm(self.g*np.sin(x)@inv,1),2.**11*N**6)
            check("true time derivative",abs(self.g*np.sin(x)@psi),36.*N**2)
            check("Jacobian orient.",1.e-14,la.det(la.solve(self.T,Q)))
            v=-.5*self.g*np.sin(x)*psi
            lprime=(v/(2.*mu)+np.sum(np.where(self.I,0.,
                .5*v[:,None]*(1./(mu[:,None]-self.l)+1./(mu[:,None]-self.u))
                -(v[:,None]-v[None,:])/self.diff(mu)),axis=1))
            dd=-.5*self.g*np.cos(x)*psi**2+v*lprime
            z=rng.uniform(-1.,3.)+.4j
            d=z-mu
            X=-np.sum(v/d)
            XX=X**2-np.sum(dd/d+(v/d)**2)
            R=z*np.prod((z-self.l)*(z-self.u))
            close("finite-gap polynomial",.5*XX-.25*X**2+z-W,R/np.prod(d)**2,1.e-8)
            # Test the square on the two-dimensional solution space.
            H=np.array([[-.5*X,1.],[W-z-.5*XX,.5*X]])
            close("differential square",H@H,-R/np.prod(d)**2*np.eye(2),1.e-8)
            for edge in range(N):
                z=(self.l[edge]+self.u[edge])/2.
                close("polynomial sign on gap",np.sign(z*np.prod((z-self.l)*(z-self.u))),-1.)
    def discrete(self,M):
        N=self.N
        p=2*np.pi*np.arange(M)/M
        # Evaluate the Vandermonde form of the joint density up to constants.
        u=self.mu(np.moveaxis(np.array(np.meshgrid(*([p]*N),indexing='ij')),0,-1))
        rho=np.ones(u.shape[:-1])
        for j in range(N):
            for k in range(j):
                rho*=u[...,j]-u[...,k]
            for k in range(N):
                if j!=k:rho/=np.sqrt((u[...,j]-self.l[k])*(u[...,j]-self.u[k]))
        Z=-2.*np.sum(u-self.c,axis=-1)
        rho/=rho.sum()
        tilt=np.prod(u,axis=-1)**(-.5)
        check("tilt distortion",tilt.max()/tilt.min(),8*N)
        tilted=rho*tilt
        tilted/=tilted.sum()
        close("symmetric auxiliary mean",np.sum(Z*rho),0.)
        for _ in range(10):
            a=tuple(rng.integers(0,M,N))
            b=tuple(rng.integers(0,M,N))
            close("Haar density ratio",tilted[a]/tilted[b],la.det(self.Q(u[a]))/la.det(self.Q(u[b])))
        D=Z*rho
        R=rho.copy()
        for j in range(N-1,-1,-1):
            check("martingale conditional range",np.ptp(D/R,axis=-1),12./N)
            D=D.sum(axis=-1)
            R=R.sum(axis=-1)
        for slope in np.linspace(-3.,3.,15):
            check("bounded-difference mgf",np.sum(rho*np.exp(slope*Z)),math.exp(18*slope**2/N))
        for v in np.linspace(.1,1.6,12):
            check("tail probability",np.sum(tilted[abs(Z)>v]),16.*N*math.exp(-N*v*v/72))
        # Conditional influence when another coordinate changes.
        for j in range(N):
            for k in range(j):
                b=.25*math.log(1./(1.-(.75/(j-k))**2))
                for _ in range(10):
                    a=list(rng.integers(0,M,N));a[j]=slice(None);a[k]=slice(None)
                    f=rho[tuple(a)]
                    f=f/f.sum(axis=-1,keepdims=True)
                    check("conditional TV",.5*np.sum(abs(f[:,None,:]-f[None,:,:]),axis=-1),b)
    def flow(self):
        N=self.N
        x0=rng.uniform(0.,2*np.pi,N)
        duration=2.
        P=200. # smaller than in proof so the change in velocities is visible
        rounded=2.*np.pi/P*np.round(self.omega*P/(2.*np.pi))
        dw=rounded-self.omega
        check("nearest-frequency drift",abs(dw),np.pi/P)
        t=np.linspace(0.,duration,205)
        left=solve_ivp(lambda t,x:self.psi(x),(0.,duration),x0,rtol=1e-11,atol=1e-12,t_eval=t).y
        right=solve_ivp(lambda t,x:self.psi(x)+self.Ainvder(x)@dw,(0.,duration),x0,rtol=1e-11,atol=1e-12,t_eval=t).y
        check("rounded comparison",abs(self.W(left)-self.W(right))[1:],(2.**11*N**6*np.pi/P)*t[1:])
        # Derivative of transformed first-order system at a regular point
        for a in range(3,80,20):
            x=left[:,a]
            z=1.+.8j
            def B(y):
                v=-.5*self.g*np.sin(y)*self.psi(y)
                m=self.mu(y)
                F=np.prod(z-m)
                fx=-F*np.sum(v/(z-m))
                return F,fx
            def A(y): return np.array([[0.,1.],[self.W(y)-z,0.]])
            def C(y):
                F,fx=B(y)
                R=z*np.prod((z-self.l)*(z-self.u))
                fxx=2*(R+.25*fx**2-(z-self.W(y))*F**2)/F
                return np.array([[-.5*fx,F],[F*(self.W(y)-z)-.5*fxx,.5*fx]])
            d=.000001
            prime=(C(x+d*self.psi(x))-C(x-d*self.psi(x)))/(2*d)
            close("preserves solution space",prime+C(x)@A(x)-A(x)@C(x),0.,1.e-7)
def bounds():
    j=np.arange(1.,100000)
    c=-.25*np.log1p(-(.75/j)**2)
    check("symmetric influence sum",2*c.sum(),.75)
    check("log product estimate",np.arctanh(.75/j)*j,1.)
    check("simple summation",.5*(.84+(.75**2/(1-.75**2/4))*.75),.75)
    # Compact C^1 H^2 cutoff
    p,w=np.polynomial.legendre.leggauss(20)
    W=np.dot((1-p*p)**4,w)
    check("cutoff first derivative",np.sqrt(w@((-4*p*(1-p*p))**2)/W),4.)
    check("cutoff second derivative",np.sqrt(w@((-4+12*p*p)**2)/W),8.)
    # Full logarithmic range; no evaluation of the large models.
    for L in np.r_[np.linspace(math.log(4.),80.,30),160.,1000.,1.e5]:
        a=math.log(2.)-L
        M=18*math.log(2.)-2*a+math.log(L)
        for z in [M,M+math.log(2.)]:
            check("N lower",16*math.log(2.),z)
            check("log N",z,14*L)
            check("sampling loss",64*math.exp(-1.5*z),math.sqrt(z))
            check("union probability",16*math.exp((17.-1600/72)*z),.5)
            check("size in sup norm",3*41*math.sqrt(z/L),2.**9)
            check("rounding over cutoff",2.**29*math.exp(-4*z),1./64)
            check("derivative drift",2.**11*np.pi*math.exp(-8*z),1.)
            check("localization",16./2**16+8./2**32,1./64)
    # Minkowski sums of grid intervals, including the bottom, checked at both ends
    for N in [3,5,9,11]:
        h=2./N
        for d in (2,3):
            for j in range(d*N+1):
                check("sum set margin",(5+9*d)*h/64.,abs(j*h-1.))
    check("gap exclusion",3*9./64+5./64,.5)
    check("mass contraction",3*41*math.sqrt(14),.9*512)
    check("upper gap endpoint",6*.45/.55,5.)
    check("relative width conversion",1./16,5./48)
if __name__=='__main__':
    for N in [1,2,3,4,5,7,9,12]:
        C=Comb(N)
        C.check_identities()
        if N<=4:C.discrete(12)
        if N in (1,3,5):C.flow()
    bounds()
    for k,(n,m) in sorted(stats.items()):
        print(f"{k:36s} n={n:7d} max ratio {m:.9g}")
    print("PASS")

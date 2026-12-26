#!/usr/bin/env python3
"""Analytic checks and small time integrations for exact scalar period tuning."""
import os
for key in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:
    os.environ[key]='1'
import numpy as np
import scipy.linalg as la
from scipy.integrate import quad,solve_ivp
from numpy.polynomial.chebyshev import chebvander
rng=np.random.default_rng(161280)
stats={}
def test(k,a,b):
    z=np.asarray(a,dtype=float)/b
    assert np.all(np.isfinite(z)) and z.max()<=1+1e-6,(k,z.max())
    n,m=stats.get(k,(0,0.))
    stats[k]=(n+z.size,max(m,z.max()))
def close(k,a,b,tol=5e-9):
    test(k,abs(np.asarray(a)-np.asarray(b)),tol*np.maximum(1.,np.abs(b)))
def edges(n):
    h=2./n
    m=(np.arange(n)+.5)*h
    return np.r_[0.,m-.375*h,m+.375*h]
def rand_edges(n):
    return edges(n)+(2./n)*rng.uniform(-1.,1.,2*n+1)/512
class Curve:
    def __init__(self,a,M=100):
        self.N=n=(len(a)-1)//2
        self.a=a
        self.b=a[0];self.l=a[1:n+1];self.u=a[n+1:]
        self.c=(self.l+self.u)/2;self.d=(self.u-self.l)/2
        self.sign=(-1.)**np.arange(n-1,-1,-1)
        self.I=np.eye(n,dtype=bool)
        self.x=x=self.c[:,None]+self.d[:,None]*np.cos(np.pi*(np.arange(M)+.5)/M)
        self.y2=(x-self.l[:,None])*(self.u[:,None]-x)
        self.den=np.sqrt(np.where(self.I[:,None,:],1.,
          (x[:,:,None]-self.l)*(x[:,:,None]-self.u)))
        self.topt=np.sqrt(x-self.b)*self.den.prod(axis=-1)
        self.T=(np.mean(chebvander(x-1.,n-1)/self.topt[...,None],axis=1).T)*self.sign
        self.k=la.solve(self.T,np.r_[np.zeros(n-1), 2.**max(0,n-2)])
        g=self.c
        for j in range(300):
            P=np.where(self.I[:,None,:],1.,abs(x[:,:,None]-g))
            A=P.prod(axis=-1)/self.topt
            z=(A*x).sum(axis=1)/A.sum(axis=1)
            if max(abs(z-g))<1.e-14:break
            g=z
        assert j<299
        self.g=g;self.A=A
        self.mean=self.b+2*np.sum(self.c-self.g)
        self.c2=self.b**2+np.sum(self.l**2+self.u**2-2*g*g)
    def slope(self,x):
        return np.prod(abs(x-self.g)/np.sqrt(abs((x-self.l)*(x-self.u))))/(2.*np.sqrt(x-self.b))
    def p_edges(self):
        z=[]
        for a,b in zip(np.r_[self.b,self.u[:-1]],self.l):
            C=self.a[(self.a!=a)&(self.a!=b)]
            def F(t):
                y=a+(b-a)*np.sin(t)**2
                return np.prod(abs(y-self.g))/np.sqrt(np.prod(abs(y-C)))
            z.append(quad(F,0.,np.pi/2,epsabs=1.e-12)[0])
        return np.cumsum(z)
    def prod(self,v,j):
        P=np.linspace(self.l[j],self.u[j],120)
        A=np.prod(np.where(self.I[j],1.,abs(P[:,None]-v)/
                  np.sqrt(np.where(self.I[j],1.,(P[:,None]-self.l)*(P[:,None]-self.u)))),axis=1)
        return A/np.sqrt(P-self.b)
    def imag_mid(self,j):
        fun=lambda t:self.slope(self.c[j]+self.d[j]*np.cos(t))*np.sin(t)
        val=quad(fun,np.pi/2.,np.pi,epsabs=1.e-11,points=[np.arccos((self.g[j]-self.c[j])/self.d[j])])[0]
        return val
    def field(self):
        K=np.mean(self.y2[None,:,:]/(self.x[None,:,:]-self.a[:,None,None])/self.A[None,:,:],axis=-1)
        return -2.*K/(self.a[:,None]-self.g)
    def Z_prime(self,z):
        r=1./(self.x-z)
        f=self.y2/self.A
        I=(r*f).mean(axis=1);I2=(r*r*f).mean(axis=1)
        B=np.prod(z-self.g)/(z-self.g)
        d=np.sqrt(z-self.b)*np.prod(np.sqrt(z-self.l)*np.sqrt(z-self.u))
        F=(1./(z-self.g)).sum()-1./(z-self.g)
        dd=.5*np.sum(1./(z-self.a))
        return (B/d)*(I2+I*(F-dd))
    def pc_prime(self,z):
        return np.prod(z-self.g)/(2*np.sqrt(z-self.b)*np.prod(np.sqrt(z-self.l)*np.sqrt(z-self.u)))
    def test(self):
        n=self.N;h=2./n
        close("period integral via Abel frequencies",self.p_edges(),self.k)
        test("interior roots",h/256.,np.minimum(self.u-self.g,self.g-self.l))
        test("factor upper and lower ratio",self.A.max(axis=1)/self.A.min(axis=1),64.)
        test("uniform factor lower",2.**-22,np.min(self.A))
        test("midpoint imaginary part",2.**-16,np.array([self.imag_mid(i) for i in range(n)]))
        for z in [self.l,self.u,rng.uniform(self.l,self.u)]:
            for i in range(n):
                A=self.prod(z,i)
                test("product ratio at arbitrary points",A.max()/A.min(),64.)
        # Velocity and moment derivatives.
        F=self.field();t=h*6.e-4
        test("edge derivative row masses",abs(F).sum(axis=1),2.**34)
        x=np.r_[0.,np.arange(1,n+1),np.arange(1,n+1)]
        test("off-gap convergence",abs(F)*(1+abs(x[:,None]-np.arange(1,n+1)))**2,2.**31)
        for _ in range(2):
            v=rng.uniform(-1.,1.,n)
            delta=t*(F@v)
            p=Curve(self.a+delta);m=Curve(self.a-delta)
            ph=Curve(self.a+delta*.5);mh=Curve(self.a-delta*.5)
            def der(f):return (8*(f(ph)-f(mh))-(f(p)-f(m)))/(6*t)
            close("direction of all gap frequencies",der(lambda C:C.p_edges()),v,1.e-7)
            close("mean invariant derivative",der(lambda C:C.mean),0.,5.e-8)
            close("second invariant derivative",der(lambda C:C.c2),0.,1.e-7)
            for z in [.5+1.j,.3+.27j,1.7+.3j]:
                close("linearized analytic derivative",der(lambda C:C.pc_prime(z)),self.Z_prime(z)@v,1.e-7)
    def mean_test(self):
        n=self.N
        M=[0,96,42,24][n]
        ang=np.pi*(np.arange(M)+.5)/M
        x=np.array(np.meshgrid(*([ang]*n),indexing="ij")).reshape(n,-1).T
        mu=self.c+self.d*np.cos(x)
        rho=np.ones(mu.shape[0])
        for j in range(n):
            rho*=np.prod(mu[:,j,None]-mu[:,:j],axis=1)
            rho/=np.sqrt(mu[:,j]-self.b)
            for i in range(n):
                if i!=j:rho/=np.sqrt((mu[:,j]-self.l[i])*(mu[:,j]-self.u[i]))
        rho/=rho.sum()
        W=self.b+2*np.sum(self.c-mu,axis=1)
        close("Haar mean and critical points",W@rho,self.mean)
        for z in [.13,1.1,-.9,.8+.35j]:
            close("expected divisor polynomial",np.prod(z-mu,axis=1)@rho,np.prod(z-self.g))
        for s in np.linspace(-4.,4.,13):
            test("full density moment bound",np.exp(s*(W-self.mean))@rho,np.exp(s*s*13**2/(8*n)))
    def phase_rhs(self,t,y):
        a=self.c+self.d*np.cos(y)
        Q=np.where(self.I,1.,(a[:,None]-self.l)*(a[:,None]-self.u))
        F=np.where(self.I,1.,a[:,None]-a)
        return 2.*np.sqrt((a-self.b)*Q.prod(axis=1))/abs(F.prod(axis=1))
def integrate(n,P,do_time=False):
    a=edges(n);c=Curve(a)
    k=np.round(P*c.k/np.pi)*np.pi/P
    v=k-c.k
    u=solve_ivp(lambda t,x:Curve(x).field()@v,[0.,1.],a,rtol=1.e-11,atol=1.e-12,t_eval=np.linspace(0.,1.,17))
    assert u.success
    for t,x in zip(u.t,u.y.T):
        d=Curve(x)
        close("integrated frequency correction",d.k,c.k+t*v)
        close("integrated mean",d.mean,c.mean)
        close("integrated second moment coefficient",d.c2,c.c2)
    r=Curve(u.y[:,-1]);h=2./n
    test("relative edge change",abs(r.a-a),.1*h)
    err=0.
    if do_time:
        phase=rng.uniform(-np.pi,np.pi,n)
        tr=solve_ivp(r.phase_rhs,[0.,P],phase,method="DOP853",rtol=3.e-11,atol=1.e-12)
        assert tr.success
        err=max(abs(tr.y[:,-1]-phase-2*k*P))
        test("direct time recurrence",err,1.e-5)
    print("N = %2d P = %8d   max edge shift/h %.6g, frequency error %.4g, recurrence %s"%(
        n,P,max(abs(r.a-a))/h,max(abs(r.k-k)),("%.6g"%err) if do_time else "omitted"))
def scalar():
    m=np.arange(2,100001)
    f=np.log(1.+.76**2/((m-.76)*(m+.7)))
    test("factor log bound",np.log(1.+.76**2/(.24*1.7))+f.sum(),2.)
    f=-.5*np.log(1.-(.76/np.r_[1.,m])**2)
    test("conditional influence sum",f.sum(),.75)
    test("worst logarithm",np.arctanh(.76/m)*m,1.)
    test("unit logarithm",np.arctanh(.76),1.)
    test("velocity factor",1.52*24.,64.)
    test("conditional log series",.5*(-np.log(1-.76**2)+.76**2/(1-.76**2/4)*.75),.75)
    test("conditional range",8*1.52,13)
    test("distance from comb",1./8+1./512,9./64)
    test("negative energy estimate",np.exp(.5)*np.sqrt(4.1)/8.,1.)
    test("imaginary slit lower",2.**-16*8*121*np.pi,4.)
    test("sum of velocity kernel",2.**31+4.*2.**28,2.**34)
    for j in range(16,245):
        logn=j*np.log(2.)
        test("edge flow length",2.**34*np.pi/(2**55*4.),1./512)
        test("time union bound",np.exp(min(1.,56*np.log(2.)+(5-2*30**2/13**2)*logn)),.5)
        test("symmetric mean bound",np.sqrt(72*(np.log(16.)+logn+1.)),10*np.sqrt(logn))
        test("mesh interpolation",64*2.**(-1.5*j),np.sqrt(logn))
if __name__=="__main__":
    for n in [1,2,3,4,5,7,9,12]:
        for i in range(4):
            c=Curve(rand_edges(n));c.test()
            if n<=3:c.mean_test()
    scalar()
    for n in [1,3,5,12]:
        integrate(n,500*n,do_time=n<=3)
    for k,(n,m) in sorted(stats.items()):
        print(f"{k:44s} n={n:7d} max ratio {m:.9g}")
    print("PASS")

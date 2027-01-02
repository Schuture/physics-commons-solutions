"""Deterministic predictions for W5 diagnostics (floating point, interior points)."""
from functools import lru_cache
from math import sqrt, log, exp
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import xlogy

def integrate(fun):
    return quad(lambda s: exp(-s)*fun(s),0,np.inf,epsabs=2e-12,epsrel=2e-12,limit=200)[0]

def solve(fun, lo, hi):
    return brentq(fun,lo,hi,xtol=2e-15,rtol=1e-14)

class Point:
    def __init__(self,alpha,nu):
        self.alpha=alpha
        self.nu=nu
        self.rho=alpha*nu
        self.d=d=1/(1+self.rho)
        self.p=p=1-d
        self.lam=L=sqrt(nu/(1+nu))
        self.beta=(1+(2-alpha)*nu)*d*d
        self.om=1-d*d
        self.C=np.array([d/(1-L),d/(1+L),d])
        self.weights=np.array([alpha/2,alpha/2,1-alpha])

    def Q(self,z):
        if z<=0: return 0.
        if z>=1: return self.p
        def fun(a):
            b=1-z*a
            return a*b*b-self.lam**2*(1-z)*(self.alpha*b+(1-self.alpha)*(1-z)*a)
        a=solve(fun,0,self.p+2.e-14)
        return 1-self.d/(1-a)

    def zinput(self,q):
        if q<=0: return 0.
        if q>=self.p: return 1.
        l=q/(1-q)
        h=l/(self.rho-l)
        c=h+q
        A=(1/self.alpha-1)*q*(1+h)
        a,b=(A+c)*h,2*A*c+c*c*(1-h)
        disc=sqrt(b*b+4*a*c**3)
        w=2*c**3/(b+disc) if b>=0 else (disc-b)/(2*a)
        return w/(1+w)

    def output(self,q,linear=False):
        if linear: return q/(self.rho+q)
        l=q/(1-q)
        t=min(1.,self.d/(1-q))
        def fun(s):
            R=t*exp(-l*s)
            return l*s*R/(1-R)
        return integrate(fun)

    @lru_cache(None)
    def fixed(self,f=1.,g=0.,linear=False):
        if g==0 and f*self.beta<=1: return 0.,0.
        if g==1: return self.p,1.
        if f==0: return self.Q(g),g
        q=solve(lambda r:g+f*self.output(r,linear)-self.zinput(r),
                self.p*1e-9,self.p)
        z=self.zinput(q)
        assert abs(self.Q(z)-q)<1e-10
        return q,z

    def info(self,f=1.,g=0.):
        q,z=self.fixed(f,g)
        t=self.d/(1-q)
        l=q/(1-q)
        def fun(s):
            R=min(1.,t*exp(-l*s))
            return xlogy(R,R/self.d)+xlogy(1-R,(1-R)/self.p)
        return (1-g)*log(1-q)-self.weights@np.log(z*self.C+(1-z)*(1-q))+f*integrate(fun)

    @lru_cache(None)
    def field(self):
        q,z=self.fixed()
        assert q>0
        gamma=1-q
        c=1-z
        t=self.d/gamma
        a=1-t
        u=a/t
        ell=q/gamma
        rho=self.rho
        C=self.C
        L=(C-gamma)/(z*C+c*gamma)
        f=self.weights
        l2=f@(L**2)
        lt=f@(L*L[[1,0,2]])
        g0=sqrt(gamma*z/q)
        at=g0**2*(f@(L*L[[1,0,2]]/(1-z*L)))
        def r(s):
            R=t*exp(-ell*s)
            return R/(1-R)
        K1,K2,K3=(integrate(lambda s:(ell*s)**2*r(s)**j) for j in (1,2,3))
        C1=integrate(lambda s: ell*s*r(s)*(1+r(s)))
        C2=K1+K2
        a0=z/ell-z*z-C1+2*z
        d2=a0+2*(K2+K3)
        G=1/l2-d2
        phase=(1-at)*(1-lt*a0)
        radial=2*K1/(ell*z)*(1-l2*(a0+2*(K3-K2*K2/K1)))
        chi=l2*d2
        x=c*u
        mu=rho-x
        D0=(1/(1+x)-0.5/(1+x/self.alpha))/x
        Cplus=x+u*u*(d2+c*c)
        r0=C2*K2/K1
        xp=Cplus+u*u*r0*G/(G+2*r0)
        slope=1-D0*xp
        lmin=1/(1/np.min(abs(L))+c+1/a+2/(a*a))
        I=self.info()
        res=dict(locals())
        return {k:v for k,v in res.items() if k not in ['self','r','res']}

    @lru_cache(None)
    def update(self,q,f,g=0.,linear=False):
        z=g+f*self.output(q,linear)
        assert z>0
        tau=(1-z)*(1-q)
        y=solve(lambda y:(1-y)*(1-self.Q(y))*z-y*tau,0.,1.)
        qnext=self.Q(y)
        L=y/(z*(1-y))*(self.C/(y*self.C+(1-y)*(1-qnext))-1)
        return qnext,z,L

    @lru_cache(None)
    def edge(self,f=1.):
        c1,c2=f*self.p,1-f
        def t(x,sign=False):
            A=(x+c1+c2)*self.om
            B=x*(1+self.om)+c1+c2*self.om
            z=2*x/(B+sqrt(B*B-4*A*x))
            if sign:
                chi=(c1*(z/(1-z))**2+c2*(self.om*z/(1-self.om*z))**2)/x**2
                return 1/(1+x)-0.5/(1+x/self.alpha)-1/(1+x*chi)
            return x/((1+x)*sqrt(x/(self.alpha+x))*z)
        assert f*self.beta>1
        xstar=solve(lambda x:t(x,True),1e-10,self.rho)
        bstar=t(xstar)**2
        bplus=t(self.rho)**2
        def xminus(s):
            return solve(lambda x:t(x)**2-s,1e-14,xstar)
        return xstar,bstar,bplus,xminus

if __name__=='__main__':
    for a,nu in [(0.02,1.),(.1,1.),(.2,2.),(.1,4.),(.3,1.),(.5,1.),(.05,12.)]:
        pt=Point(a,nu)
        d=pt.field()
        print(a,nu,pt.beta,{k:round(d[k],8) for k in
              ['q','z','a','I','x','chi','phase','radial','xp','slope']})
        for f in (.85,1.):
            if f*pt.beta>1: print('  f',f,'edge',pt.edge(f)[:3],'qL',pt.fixed(f,0,True)[0])

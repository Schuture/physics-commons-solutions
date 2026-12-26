"""Vertical and horizontal small-stack tests for the mixed problem."""
from math import pi,sqrt
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import betainc
from scipy.linalg import eigh
from scipy.optimize import brentq
rng=np.random.default_rng(2851)
J=np.array([[0.,1.],[-1.,0.]])
Z=np.diag([1.,-1.])

def transfer(A,T):
    f=solve_ivp(lambda x,u:(A(x)@u.reshape(2,2)).reshape(-1),(0,T),
        np.eye(2).reshape(-1),rtol=3e-12,atol=1e-13,method='DOP853')
    assert f.success
    return f.y[:,-1].reshape(2,2)
def norm(M):return np.linalg.norm(M,2)
def vert():
    minr=10
    maxr=0
    for k2 in [.007,.15,.28,.465,.49,.52,.87,.98]:
        for tm in [False,True]:
            d=2e-4;k=sqrt(k2); r=.36*d; A=.01*d
            # dimensionless carrier coordinate
            def term(x):
                w=A*np.cos(2*x)
                return (w + ((-2*k2*w/(1+r+w)-3*k2*A**2*np.sin(2*x)**2/(1+r+w)**2) if tm else 0))
            eta=A*(1-2*k2 if tm else 1.)
            dev=max(abs(term(x)-eta*np.cos(2*x)) for x in np.linspace(0,pi,101))
            maxr=max(maxr,dev/(A*d))
            H=transfer(lambda x:np.array([[0.,1.],[-1-term(x)/k2,0.]]),pi)
            minr=min(minr,np.log(max(abs(np.linalg.eigvals(H))))*k2/abs(eta))
    print("vertical primary: min growth divided by |eta|, max normalized error",minr,maxr)
    assert minr>.6 and maxr<10
    for d in [.01,.004,.001]:
        k2=.5;r=.36*d;s=k2-r
        def add(x):
            v=d*d*np.cos(2*x)
            return (1-s)*v/(1+r+v)
        P1=transfer(lambda x:np.array([[0.,1.],[-1-add(x)/k2,0.]]),pi)
        rate=np.log(max(abs(np.linalg.eigvals(P1))))/d**2
        print("Brewster correction d =",d,"growth/d^2",rate)
        assert .72<rate<.86
    # Prüfer phase error on an off-resonant segment
    maxr=0
    for k,k0 in [(.93,.8),(.99,.7),(.95,.955),(.97,.54)]:
        a=.025;L=100.
        sol=solve_ivp(lambda x,y:k+(a/k)*np.cos(2*k0*x)*(np.sin(y)**2),
                      [0,L],[.7],atol=1e-12,rtol=1e-12,method='DOP853')
        err=abs(sol.y[0,-1]-.7-k*L)
        maxr=max(maxr,err/(a/k0+(a+a*a*L)/abs(k-k0)))
    print("max Prüfer tail ratio",maxr);assert maxr<5
    # finite-difference weighted lower endpoint and derivative test
    a=.04;h=.135;j=np.arange(1,152);z=j*h;k=.71
    v=a*np.cos(2*k*z);chi=a*a*np.cos(3*z)
    base=np.diag(np.full(len(z),2/h**2))+np.diag(np.full(len(z)-1,-1/h**2),1)+np.diag(np.full(len(z)-1,-1/h**2),-1)
    def levels(r):
        m=1+r+v;B=m/(m+chi)
        corr=-2*k*k*v/m-3*k*k*a*a*np.sin(2*k*z)**2/(m*m)
        return eigh(base-np.diag(m-B+corr),np.diag(B),eigvals_only=True)
    x=levels(0.);y=levels(.01);slope=(y-x)/.01
    print("vertical minmax derivatives over low levels",slope[x<1.2])
    assert np.all((slope[x<1.2]<-.5)&(slope[x<1.2]>-2))
def horizontal():
    err=0;ratio=10.;trans=1.
    for b in [.001,.002,.003]:
        for phi in [-.01,0.,.01]:
            for eps in [-1.e-5,0.,1.e-5]:
                P=transfer(lambda x:(1+eps*b)*J+b*np.cos(2*x+phi)*Z,pi)
                M=pi*b*.5*np.array([[np.cos(phi),-np.sin(phi)],[-np.sin(phi),-np.cos(phi)]])
                err=max(err,norm(-P-np.eye(2)-M-pi*b*eps*J)/b**2)
                la,V=np.linalg.eig(P);ratio=min(ratio,np.log(max(abs(la)))/b)
                # Dirichlet line in rotated coordinates, test phases instead near pi/2
                P=transfer(lambda x:(1+eps*b)*J+b*np.cos(2*x+phi+pi/2)*Z,pi)
                la,V=np.linalg.eig(P);trans=min(trans,np.min(abs(V)))
    print("Dirac transfer first order residue, min growth and transversality",err,ratio,trans)
    assert err<15 and ratio>1.2 and trans>.6
    # off-primary growth on a smoothed grating
    for k in [.36,.7,.95,1.08]:
        k0=.36;sig=.008;ph=.4
        if abs(k-k0)<1e-12:continue
        def T(phase):
            L=200.
            return transfer(lambda x:k*J+sig*np.cos(2*k0*x+phase)*
                 betainc(5,5,min(x,L-x)/90 if min(x,L-x)<90 else 1.)*Z,L)
        P=T(0);Q=T(ph)
        rat=(norm(P)-1)*(k-k0)**2/sig**2
        print("k=",k,"normalized gain",rat,"phase sensitivity",norm(P-Q))
        assert rat<100
    # At a carrier crossing, d k/d phi equals the normalized integral.
    k0=.81;a=.026;phi=1.42;L=120.
    def run(k,p,details=False):
        def ode(x,V):
            v,u=V[:2];q=np.sin(pi*x/L)**2
            w=a*q*np.cos(2*k0*x+p)
            der=-a*q*np.sin(2*k0*x+p)
            env=a*np.sin(2*pi*x/L)*pi/L*np.cos(2*k0*x+p)
            return [w*v+k*u,-k*v-w*u,v*v+u*u,-2*v*u*der,2*v*u*env]
        y=solve_ivp(ode,[0,L],[0,1,0,0,0],method='DOP853',rtol=1e-12,atol=1e-13).y[:,-1]
        return y if details else y[0]
    grid=np.linspace(.78,.85,41)
    g=[run(x,phi) for x in grid]
    i=next(i for i in range(len(g)-1) if g[i]*g[i+1]<0)
    def root(p):return brentq(lambda x:run(x,p),grid[i],grid[i+1],xtol=1e-14)
    k=root(phi);v,u,m,l,e=run(k,phi,True)
    D=(root(phi+1e-5)-root(phi-1e-5))/2e-5
    print("dk/dphi numerical",D,"from integral",l/m,"jump test",2*k0*l,e-k*(v*v+u*u-1))
    assert abs(D-l/m)<1e-8 and abs(2*k0*l-e+k*(v*v+u*u-1))<1.e-9
if __name__=='__main__':
    vert();horizontal()


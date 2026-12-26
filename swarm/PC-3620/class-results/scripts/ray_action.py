"""Numerical ray action and transport checks with a nonseparable slow field."""
import os
for name in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[name]='1'
import numpy as np
from numpy.linalg import norm
from scipy.integrate import solve_ivp
from scipy.optimize import root,brentq
w=np.array([[1.,.4,0.],[0.,1.,.4],[.8,0.,-.9],[.3,.4,-.2]])
v=np.array([.21,.23,.34,-.14])
offset=np.array([0.,1.3,1.7,-2.])
def V(x,a):
    u=a*(w@x)+offset
    return v@np.cos(u), -a*(v*np.sin(u))@w,-a*a*w.T@((v*np.cos(u))[:,None]*w)
def solve(x,y,s,d,a):
    def rhs(z,u):
        Q=u[:3]
        P=u[3:6]
        J=u[6:15].reshape(3,3); K=u[15:24].reshape(3,3)
        v,g,M=V(Q,a)
        return np.r_[2*P,d*g,2*K.flatten(),(d*M@J).flatten(),1.+P@P+d*v]
    def shoot(p0):
        init=np.r_[y,p0,np.zeros(9),np.eye(3).flatten(),0.]
        return solve_ivp(rhs,(0,s),init,rtol=2e-12,atol=2e-13,method='DOP853').y[:,-1]
    p0=(x-y)/(2*s)
    for j in range(12):
        u=shoot(p0)
        J=u[6:15].reshape(3,3)
        if norm(u[:3]-x)<2.e-10: break
        p0-=np.linalg.solve(J,u[:3]-x)
    assert norm(u[:3]-x)<3.e-9
    A=1/np.sqrt(np.linalg.det(J/(2*s)))
    K=u[15:24].reshape(3,3)
    return u[-1],u[3:6],p0,A,J,K
def fixed(x,y,d,a):
    L=norm(x-y)
    def h(s):
        S,P,Q,A,J,K=solve(x,y,s,d,a)
        return 1+d*V(x,a)[0]-P@P
    s=brentq(h,.3*L,.8*L,xtol=1.e-11)
    S,P,Q,A,J,K=solve(x,y,s,d,a)
    return S,P,Q,s,A
def B(d,a,x,y,s):
    S,P,Q,A,J,K=solve(x,y,s,d,a)
    r=x-y
    g=norm(r)
    vel=2*P
    h=1.e-4*s
    e=d*a*a*s*s
    eps=1.e-4*min(s,1./a)
    sx=(solve(x+vel*h,y,s+h,d,a)[3]-solve(x-vel*h,y,s-h,d,a)[3])/(2*h)
    div=np.trace(K@np.linalg.inv(J))
    Ares=sx+A*(div-1.5/s)
    exS=1+d*V(x,a)[0]-P@P
    Atest=(solve(x,y,s+h,d,a)[0]-solve(x,y,s-h,d,a)[0])/(2*h)
    assert abs(Atest-exS)<2.e-6
    assert abs(S-(s+g*g/(4*s)))<2*d*s
    assert abs(A-1)<2*e
    assert norm(P-r/(2*s))<2*d*a*s
    assert norm(J/(2*s)-np.eye(3))<3*e
    assert abs(Ares)<1.e-5/s
    S0,P0,Q0,ts,A0=fixed(x,y,d,a)
    S1,P1,Q1,ts1,A1=fixed(y,x,d,a)
    assert max(abs(S0-S1),norm(P0+Q1),abs(A0-A1))<2.e-8
    G=[]
    for dy in np.eye(3)*eps:
        fp=fixed(x,y+dy,d,a)
        fm=fixed(x,y-dy,d,a)
        G.append((fp[1]-fm[1])/(2*eps))
    G=np.array(G).T
    proj=np.eye(3)-np.outer(r,r)/g**2
    err=norm(G*g+proj)
    assert err<10*(e+d)
    print('d %.4g  s %.4g  a*s %.4g  bend/(d a s) %.4g  Hessian shift %.4g  density %.7g  s*transport %.3g  fixed mixed err %.5g'%(
            d,s,a*s,norm(P-r/(2*s))/(d*a*s),norm(J/(2*s)-np.eye(3)),A,Ares*s,err))
def test_oscillator(rng):
    # Independent exact solution for V=-x.M.x/4. The oscillator heat
    # kernel prefactor satisfies the first transport PDE with zero residual.
    for _ in range(80):
        s=10**rng.uniform(-1,2)
        om=rng.uniform(.01,.4,3)/s
        W=om*s
        x,y=s*rng.normal(size=(2,3))
        S=s+sum(om*((x*x+y*y)*np.cos(W)-2*x*y)/(4*np.sin(W)))
        p=om*(x*np.cos(W)-y)/(2*np.sin(W))
        deriv=1+sum((om**2/4)*(2*x*y*np.cos(W)-x*x-y*y)/np.sin(W)**2)
        A=np.prod(np.sqrt(W/np.sin(W)))
        assert abs(deriv+p@p-1+sum((x*om)**2)/4)<1e-9
        assert abs(A-1)<norm(W)**2
        assert abs(S-(s+norm(x-y)**2/(4*s)))<2*s*norm(W)**2*(1+norm(x/s)**2+norm(y/s)**2)
if __name__=='__main__':
    rng=np.random.default_rng(87201)
    for d in [.04,.0225,.009]:
        a=d**1.5
        for m in [.13,.48,.85]:
            s=m/d**2
            y=rng.normal(size=3)/a
            n=rng.normal(size=3); n=n/norm(n)
            x=y+n*(2.1*s)
            B(d,a,x,y,s)
    test_oscillator(rng)
    print('PASS')

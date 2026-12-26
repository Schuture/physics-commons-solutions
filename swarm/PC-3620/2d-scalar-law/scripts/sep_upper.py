"""Tests of the separable obstruction. Piecewise constant potentials."""
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import trapezoid
pi=np.pi
rng=np.random.default_rng(8839)
def transfer(z,Q,L):
    z=np.asarray(z,dtype=complex)
    dt=L/len(Q)
    a=d=np.ones_like(z)
    b=c=np.zeros_like(z)
    for q in Q:
        k=np.sqrt(z-q)
        C=np.cos(k*dt)
        S=dt*np.sinc(k*dt/pi)
        T=(q-z)*S
        a,b,c,d=C*a+S*c,C*b+S*d,T*a+C*c,T*b+C*d
    return a+d

def gam(z,Q,L):
    return abs(np.arccosh(transfer(z,Q,L)/2).real)/L

def K(t):
    return 4*t/(pi*(4+t**4))

def U(z,Q,L):
    return gam(z,Q,L)-abs(np.sqrt(complex(z)).imag)

def test(Q,L):
    eta=max(abs(Q))
    assert eta<=1/16 and abs(np.mean(Q))<1.e-14
    diff=U(1+1j,Q,L)-U(-1+1j,Q,L)
    for z in [1+1j,-1+1j]:
        b=np.sqrt(-z)
        assert b.real>.45 and (eta+4*eta**2)/(2*b.real)<2*eta
        assert 4*eta/(2*b.real)<.28
        assert abs(U(z,Q,L))<=2*eta**2
    s=np.geomspace(eta+1.e-9,50,500)
    assert np.max(gam(-s,Q,L)-np.sqrt(s))<1e-12
    assert gam(-np.linspace(0,eta),Q,L).max()<=np.sqrt(2*eta)
    x=rng.uniform(.10,.90,1000)
    y=rng.uniform(.001,.07,1000)
    g=gam(x+1j*y,Q,L)
    assert np.max(y-2*g*np.sqrt(x+g*g+eta))<0 and np.min(g/y)>.25
    # independent check of Poisson difference on a finite real segment
    # boundary data decay slowly but the difference kernel decays as t^-3.
    x=np.linspace(0,np.sqrt(64),100001)
    val=trapezoid(2*x*K(x*x)*(gam(x*x,Q,L)-gam(-x*x,Q,L)+x),x)
    # accurate gap edges around the interval of interest
    t=np.linspace(.12,.88,40001)
    crit=abs(transfer(t,Q,L)).real-2.
    roots=[brentq(lambda z: abs(transfer(z,Q,L))-2.,a,b) for a,b in zip(t[:-1][crit[:-1]*crit[1:]<0],t[1:][crit[:-1]*crit[1:]<0])]
    t=np.linspace(.2,.8,20001)
    G=gam(t,Q,L)
    dist=np.zeros_like(t)
    high=G>1e-8
    if high.any():
        dist[high]=np.min(abs(np.subtract.outer(t[high],roots)),axis=1)
    assert dist.max()<=eta and np.max(dist-7*G)<1.e-9
    D=trapezoid(dist,t)
    assert K(t).min()>1/20 and D<=700*eta**2
    for i in range(0,len(roots)-1):
        e0=(roots[i]+roots[i+1])/2
        if .2<=e0<=.8 and gam(e0,Q,L)>1.e-7:
            r=.99*(roots[i+1]-roots[i])/2
            samples=e0+r*np.exp(2j*pi*np.arange(2048)/2048)
            err=abs(gam(samples,Q,L).mean()-gam(e0,Q,L))
            assert err<1.e-8
    print("period eta diff/eta^2 Poisson/eta^2 area/eta^2 maxdistance/eta max d/(7g)")
    print(*(f"{v:.7g}" for v in [L,eta,diff/eta**2,val/eta**2,D/eta**2,dist.max()/eta,(dist[high]/(7*G[high])).max(initial=0)]))
    assert abs(diff-val)<.002*eta**2
    return t,dist
if __name__=="__main__":
    for eta in [1./16,1./32,.01]:
        t,d1=test(eta*np.array([1.,-1.]),pi/np.sqrt(.5))
        Q=rng.uniform(-1.,1.,size=12)
        Q-=np.mean(Q)
        t,d2=test(eta*.99*Q/abs(Q).max(),21.1)
        s=(t>=.25)&(t<=.75)
        print("minimum distance sum, average, bound", (d1+d2[::-1])[s].min(), (d1+d2[::-1])[s].mean(),2800*eta**2)

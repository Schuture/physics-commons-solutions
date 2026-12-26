"""Sensitivity of all momentum endpoints to horizontal slit positions,
holding the integrals of the imaginary part on individual gaps fixed.
Quadrature and finite differences only, not needed for the proof.
"""
import numpy as np
from math import pi
from period_tuning import Spectrum,grid

def values(e,order=72,full=False):
    n=len(e)//2
    a,b=e[:n]**2,e[n:]**2
    s=Spectrum(a,b,order)
    u,w=np.polynomial.legendre.leggauss(order)
    th=(u+1.)*pi/2
    ww=w*pi/2
    # area by integrating -p dv. dv/dtheta=(x-z)G/2 for a reversed integral.
    x=s.m+.5*s.g*np.cos(th[:,None])
    factor=np.array([s.G(t) for t in x])*.5*(x-s.z)
    I=ww@((np.sqrt(x)-np.sqrt(s.m))*factor)
    result=np.r_[.5*s.omega,I]
    if not full:return result
    # Integral of k'(p) over the positive bands, in x=p^2.
    b0=np.r_[0.,b[:-1]]
    q=(.5*(a+b0)+.5*(a-b0)*np.cos(th[:,None]))
    diff=np.log(np.abs(q[:,:,None]-s.z)).sum(2)
    diff-=.5*(np.log(np.abs(q[:,:,None]-a)).sum(2)+
              np.log(np.abs(q[:,:,None]-b)).sum(2)+np.log(q))
    r=np.cumsum(.25*(a-b0)*(ww@(np.sin(th[:,None])*np.exp(diff))))
    assert max(abs(r-.5*s.omega))<5.e-9
    return result,s,max(abs(r-.5*s.omega)),(x,ww,factor)

def derivative(e):
    n=len(e)//2
    a,b=e[:n]**2,e[n:]**2
    eps=min(np.diff(np.sort(np.r_[0.,e])))*.0001
    V,s,err,Q=values(e,full=True)
    J=s.get_jac()[0]*e
    G=np.array([(values(e+v*eps)-values(e-v*eps))/(2*eps) for v in np.eye(2*n)]).T
    rel=np.max(abs(J-G[:n]))/np.max(abs(J))
    assert rel<.00001
    X=np.linalg.inv(np.vstack([J,G[n:]]))[:,:n]
    norm=np.linalg.norm(X,np.inf)
    assert norm<=1.+.00001
    return X,norm,err,rel,V

def shape(e,vec):
    # F(x)=integral_{a_i}^x v(p) dp via integration by parts
    # evaluates its directional derivative with shape varying at fixed p.
    n=len(e)//2
    def F(e,p):
        s=Spectrum(e[:n]**2,e[n:]**2)
        h=np.arccos(2*(p*p-s.m)/s.g)
        u,w=np.polynomial.legendre.leggauss(64)
        a=(pi-h)*.5
        b=(pi+h)*.5
        H=0.
        v=0.
        for t,wt in zip(a*u[:,None]+b,w):
            x=s.m+.5*s.g*np.cos(t)
            dv=-wt*a*.5*(x-s.z)*s.G(x)
            H+=(p-np.sqrt(x))*dv
            v+=dv
        return H,v
    norm=0.
    d=min(np.diff(np.sort(np.r_[0.,e])))*.00001
    for z in [.002,.05,.3,.5,.7,.95,.998]:
        p=z*e[:n]+(1-z)*e[n:]
        v=F(e,p)[1]
        val=(F(e+d*vec,p)[0]-F(e-d*vec,p)[0])/(2*d)
        assert min(v)>0
        norm=max(norm,max(abs(val/v)))
    return norm

def ode(a,b,C):
    n=len(a)
    P=C*n
    e=np.sqrt(np.r_[a,b])
    q=values(e)
    shift=pi/P*np.rint(q[:n]*P/pi)-q[:n]
    u=e.copy()
    m=4
    for i in range(m):
        F=lambda p:derivative(p)[0]@(shift/m)
        k1=F(u)
        k2=F(u+k1/2)
        k3=F(u+k2/2)
        k4=F(u+k3)
        u+=(k1+2*k2+2*k3+k4)/6
    r=values(u)-q
    d=max(abs((u-e)))*P*2/pi
    f=max(abs(r[:n]-shift))*P
    g=max(abs(r[n:]/q[n:]))
    print('flow',n,'P/n',C,'momentum motion / bound',d,'energy motion * n',n*max(abs(u*u-e*e)),'phase,area errors',f,g)
    assert d<1.+1.e-7 and f<1.e-5 and g<1.e-5
    return u

if __name__=='__main__':
    rng=np.random.default_rng(341234)
    for n in [1,2,3,7,13,20,40]:
        a,b=grid(n,.875)
        a+=rng.uniform(-.02,.02,n)/n
        b+=rng.uniform(-.02,.02,n)/n
        for random in (False,True):
            if random:
                lengths=np.exp(rng.uniform(-1.3,1.3,2*n))
                x=lengths.cumsum()/lengths.sum()
                a,b=x[::2],x[1::2]
            e=np.sqrt(np.r_[a,b])
            X,norm,err,rel,V=derivative(e)
            R=shape(e,X@rng.choice([-1.,1.],n))
            assert R<=1.+1.e-5
            print('n',n,'irregular',random,'slit-frequency error',err,'Jacobian error',rel,
                  'fixed area endpoints bound',norm,'inside bound',R)
    for n,C in [(1,250),(3,130),(8,95),(12,60),(16,45)]:
        a,b=grid(n,.82)
        ode(a,b,C)

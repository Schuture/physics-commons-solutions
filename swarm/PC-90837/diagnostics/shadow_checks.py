"""Diagnostics for the two-endpoint algebra and the finite-volume Hessian test."""
import numpy as np
from math import pi,log,sqrt
rng=np.random.default_rng(82115)
def slope():
    # test the aligned Hessian on two real modes for a truncated exponential row
    # followed by a compensated polynomial in relative fields
    x=np.arange(-4,5)
    a=np.exp(-abs(x))
    a/=a.sum()
    mask=abs(x)<=2
    b=37.
    tr=b*a[mask].sum()**2
    target=b-tr
    print("target slope and compensating coefficient",b,target)
    err=[]
    for n in [16,32,64,128,256]:
        k=2*pi/n
        v=np.exp(1j*k*np.arange(n))
        d=lambda x:np.roll(v,-x)-v
        z=sum(g*np.roll(d(1),-i) for i,g in zip(x[mask],a[mask]))
        hess=(b*abs(z)**2+target*abs(d(1))**2+
            .85*(abs(d(3))**2-9*abs(d(1))**2))
        slope=hess.mean()/k**2
        err.append(abs(slope-b))
        print("n",n,"combined sine-cosine Hessian slope",slope,"error",err[-1])
    assert all(z/y<.4 for y,z in zip(err,err[1:]))
def steer(N):
    # abstract nonlinear recurrence with strict triangular majorants
    M=8; q=.2; r=.35;rho=.69; eps=.0002; A=40
    B=8*(A+1); gamma=log(32)/(2*pi)
    K=np.array([.2,-.8])
    c=np.array([np.array([np.sin(h+1),np.cos(h+.5)])*r**h for h in range(N)])
    C0=K+c.sum(0)
    off=.48*gamma-C0.mean()
    l=np.array([2*M,-2*M])
    def recurrence(a,s,z):
        e0=eps*np.array([np.sin(10*z),np.cos(3*s)])
        a0=(off-s)+l*z+K+e0
        d=0.
        residual=np.empty((N,2))
        for h in range(N):
            old=a[h] if h else a0
            assert np.max(abs(old))<=A*rho**h
            amp=d+r**h+np.max(abs(old))
            residual[h]=eps*amp*np.array([np.tanh(d+z),np.cos(s)])
            d=q*d+np.max(abs(old))+r**h
            assert d <= B*rho**(h+1)
        tail=np.zeros_like(a)
        tail[:-1]=-np.cumsum((c+residual)[::-1],axis=0)[::-1]
        rhs=C0+residual.sum(0)+e0
        s1=off+rhs.mean()
        z1=(rhs[1]-rhs[0])/(4*M)
        assert max(abs(s1),abs(z1))<1
        assert (np.max(abs(tail),axis=1)<=A*rho**np.arange(N+1)).all()
        return tail,s1,z1,a0,d
    for _ in range(200):
        a=A*rng.uniform(-1.,1.,(N+1,2))*rho**np.arange(N+1)[:,None]
        recurrence(a,*rng.uniform(-1.,1.,2))
    s=z=0.
    for _ in range(14):
        a,s,z,old,d=recurrence(a,s,z)
    err=np.max(abs(a[0]-old))
    print("model depth",N,"offset, temperature",s,z,"initial matching error",err,"last rest",d)
    assert err<2e-12
    assert np.max(abs(a[N]))==0.
def scales():
    # representative size cancellation in a model terminal box
    z0,z2=3e-5,1e-6
    z0=(1+z0*1j)*.13
    z2=(1+z2)*.13**4
    for v in (-5.,.2,3.):
        d=4*np.log(z0*np.exp(4*v))-np.log(z2*np.exp(16*v))
        print("volume term",v,"doubling defect",d)
        assert abs(d-(4*np.log(z0)-np.log(z2)))<1.e-13
if __name__=='__main__':
    slope()
    for N in [1,5,14,40]:steer(N)
    scales()

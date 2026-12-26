"""Small tests for the auxiliary real-square mixing argument. No certificates."""
from itertools import product
from numpy.linalg import norm,eigvalsh
import numpy as np
from scipy.special import comb
from math import pi,log
rng=np.random.default_rng(66552)
def rodrigues(axis,t):
    a=axis
    A=np.array([[0,-a[2],a[1]],[a[2],0,-a[0]],[-a[1],a[0],0]])
    I=np.eye(3)
    return I+np.sin(t)*A+(1-np.cos(t))*(A@A)
def axis():
    # two smooth steps, conjugation by a perpendicular rotation
    f=lambda x: 2*pi*(3*x**2-2*x**3)
    R=lambda a:rodrigues([0,0,1],a)
    T=lambda a:rodrigues([1,0,0],a)
    err=0.
    for x in np.arange(0,4,.002):
        a=pi*x
        u=f(np.clip(x-.5,0,1));v=f(np.clip(x-2.,0,1))
        b=pi*min(np.clip(2*(x-1.5),0,1),np.clip(2*(3.5-x),0,1))
        err=max(err,norm(R(a)-R(a-u-v)@T(b)@R(u-v)@T(-b)))
    print("periodic rotation identity",err)
    assert err<1.e-13
def pinned():
    # exact integration of one free spin with four pins in a 2x2 square of cells
    a=rng.normal(size=(3,));a/=norm(a)
    vv=rng.normal(size=(4,3));vv/=norm(vv,axis=1)[:,None]
    b=rng.uniform(.2,2.,4)
    h=np.array([-1,1,0,0])*.5
    f=b@vv
    r=norm(f)
    m=(1/np.tanh(r)-1/r)*f/r
    cov=(1/r/np.tanh(r)-1/r**2)*np.eye(3)+(
      (1/r**2-1/np.sinh(r)**2)-(1/r/np.tanh(r)-1/r**2))*np.outer(f,f)/r**2
    w=(b*h)@np.cross(a,vv)
    pred=-m@((b*h**2)@np.cross(a,np.cross(a,vv)))-w@cov@w
    def F(t):
        p=b@np.array([rodrigues(a,t*y)@z for y,z in zip(h,vv)])
        return -np.log(np.sinh(norm(p))/norm(p))
    eps=1.e-3
    meas=(F(eps)-2*F(0)+F(-eps))/eps**2
    print("Hessian via contact-covariance",pred,"finite difference",meas)
    assert abs(pred-meas)<1.e-7 and meas<2.
    # gauge with nontrivial profile on single interior spin
    J=np.array([[0,-a[2],a[1]],[a[2],0,-a[0]],[-a[1],a[0],0]])
    uu=np.array([rodrigues(u,t) for u,t in zip(vv,np.arange(4.)+.1)])
    z=(b[:,None]*np.einsum('ijk,ik->ij',uu,vv)).sum(0)
    err=abs(norm(z)-norm(rodrigues(a,.7).T@z))
    print("interior rotation partition argument change",err)
    assert err<1.e-14
    # moment matrix of a single constant twist from cumulants of log Z
    import mpmath as mp
    mp.mp.dps=40
    x,y,z=[mp.mpf(float(t)) for t in a]
    J=mp.matrix([[0,-z,y],[z,0,-x],[-y,x,0]])
    vv2=[mp.matrix(list(t)) for t in vv]
    def phi(t):
        p=mp.matrix(3,1)
        for i in range(4):
            p+=mp.mpf(float(b[i]))*mp.expm(J*(t*float(h[i])))*vv2[i]
        pp=mp.sqrt(mp.fdot(p,p))
        return mp.exp(1.25*t*t)*mp.sinh(pp)/pp
    der=mp.taylor(phi,0,4)
    f=np.array([float(d*mp.factorial(i)/der[0]) for i,d in enumerate(der)])
    ev=eigvalsh(f[np.add.outer(np.arange(3),np.arange(3))])
    print("finite example quadratic moment Gram spectrum",ev)
    assert min(ev)>0
def freq():
    n=70
    a=np.arange(-n,n+1)
    grid=np.stack(np.meshgrid(a,a),axis=2).reshape(-1,2)*2*pi
    grid=grid[(norm(grid,axis=1)>=18)&(norm(grid,axis=1)<2*pi*n)]
    dist=norm(grid,axis=1)
    normed=grid/dist[:,None]
    T=(1/dist**2).sum()
    Z=(normed.T/dist**2)@normed
    print("annulus sum",T,"integral",log(2*pi*n/18)/(2*pi),"matrix norm error",norm(Z-np.eye(2)*T/2))
    assert norm(Z-np.eye(2)*T/2)<1.e-12
    worst=0.
    for i in range(100):
        t=rng.integers(0,n,2)*2*pi
        other=t-grid
        no=norm(other,axis=1)
        a=(no>18)&(no<2*pi*n)
        no=no[a];other=other[a]
        sp=abs(np.linalg.det(np.stack((grid[a],other),axis=-2)))
        proj=(sp/norm(t))**2/no/dist[a]
        bound=np.minimum(1,np.minimum(no,dist[a])/norm(t))
        assert np.max(proj-bound)<2.e-13
        worst=max(worst,((18+norm(t))**2*np.sum(proj/no**2/dist[a]**2)))
    print("largest weighted pair sum constant observed",worst)
    assert worst<2.
    u=1/144;I=1-u/16
    side=2*pi*u+4*pi*(1-3*u/4)/I
    print("coefficient of b for side and slack to target",side,4*pi-pi*u/2-side)
    assert 4*pi-pi*u/2-side>0
def radial():
    for n in [16,64,256,512]:
        ids=np.arange(-n-1,n+2)
        f=np.minimum(np.log(np.maximum(1,np.hypot(ids[:,None],ids)))/log(n),1)
        val=2*np.sum(np.diff(f,axis=0)**2)*log(n)**2
        print("radial cutoff radius",n,"unnormalized energy minus 2 pi log",val-2*pi*log(n))
        assert abs(val-2*pi*log(n))<10.
if __name__=='__main__':
    axis();pinned();freq();radial()

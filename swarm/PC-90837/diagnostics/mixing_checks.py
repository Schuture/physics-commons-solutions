"""Checks of elementary correlation inputs and small square doubling."""
import numpy as np
from itertools import product
from math import pi
rng=np.random.default_rng(9227)
def ring(dims,dim=4):
    a=np.arange(dims)*2*pi/dims
    if dims>2:
        a+=pi/(7*dims)
    x=np.array(list(product(a,repeat=dim)))
    A=np.cos(x-np.roll(x,1,axis=1))
    J=rng.uniform(0.,2.,dim)
    w=np.exp(A@J)
    w/=w.sum()
    avg=lambda y: w@y
    cov=lambda a,b:avg(a*b)-avg(a)*avg(b)
    mat=(A.T*w)@A-np.outer(avg(A),avg(A))
    print("circle order",dims,"minimum mean and covariance",min(avg(A)),mat.min())
    assert mat.min()>-1e-13 and min(avg(A))>0
    if dims>2:
        theta=np.arccos(abs(np.cos(x)))
        corr=avg(np.cos(x[:,0]-x[:,2]))
        z=np.sign(np.cos(x)-np.sin(x))
        s=avg(z[:,0]*z[:,2])
        m=cov(theta[:,0],theta[:,2])
        print("angle covariance, diagonal reflection sign, spin",m,s,corr)
        assert abs(m)<=(pi/4)**2*s+1e-13 and s<=5*corr**(1/3)
    else:
        f=(A[:,0]-.13)**2
        c=abs(cov(f,A[:,2]))
        rhs=0
        for i in (0,1):
            for j in (2,3):rhs+=1.26*avg(np.cos(x[:,i]-x[:,j]))
        print("sign covariance vs majorant",c,rhs)
        assert c<=rhs
def angle():
    # two spins, XY partition I0 and sign partition cosh
    t=(np.arange(60)+.5)/60*pi/2
    for b in [.05,1.,5.]:
        Z=np.i0(b*np.outer(np.cos(t),np.cos(t)))*np.cosh(b*np.outer(np.sin(t),np.sin(t)))
        d=np.diff(np.diff(np.log(Z),axis=0),axis=1)
        w=Z*np.outer(np.cos(t),np.cos(t));w/=w.sum()
        f=np.sin(t)**2
        cov=lambda x:x@w@x-(x@w.sum(0))**2
        print("b",b,"min mixed increment",d.min(),"covariance of polar angles and squared z",cov(t),cov(f))
        assert d.min()>-1e-13 and 0<cov(t)<10*cov(f)**(1/3)
def test_doubling():
    # quadrature on a small sphere representation (six directions)
    dirs=np.concatenate([np.eye(3),-np.eye(3)])
    for b in [.05,.16,.22]:
        B=np.exp(b*dirs@dirs.T)/6
        # Contract columns of length 2,4. The side-2 example includes parallel bonds.
        logz=[]
        for l in (2,4):
            x=np.array(list(product(range(6),repeat=l)))
            u=b*np.sum(dirs[x]*dirs[np.roll(x,1,axis=1)],axis=(1,2))/2.
            m=np.exp(u[:,None]+u)
            for j in range(l):m*=B[x[:,j,None],x[:,j]]
            p2=m@m
            z=np.trace(p2) if l==2 else np.sum(p2*p2)
            logz.append(np.log(z))
        d=4*logz[0]-logz[1]
        print("quadrature b",b,"log doubling defect",d)
        assert d>0.
def rotations():
    from scipy.spatial.transform import Rotation
    m=0.
    for _ in range(64):
        n,p,x=rng.normal(size=(3,3))
        n/=np.linalg.norm(n)
        p=p-p@n*n;p/=np.linalg.norm(p)
        x/=np.linalg.norm(x)
        a=rng.uniform(-pi,pi)
        r=Rotation.from_rotvec(a*n).as_matrix()
        q=Rotation.from_rotvec(a/2*n).apply(p)
        h=lambda v:2*np.outer(v,v)-np.eye(3)
        s,t=h(q),h(p)
        f=lambda y:float(np.arcsin(abs(y[2])))
        m=max(m,np.linalg.norm(s@t-r),abs((f(x)-f(s@x))+(f(s@x)-f(s@t@x))-f(x)+f(r@x)))
    print("half-turn product and scalar telescope errors",m)
    assert m<2e-13
    x=np.linspace(-20.,20.,1001)
    assert np.max(1-np.exp(-4*abs(x))-4*abs(1-np.exp(-x)))<1e-13
    # Compare conditional activation with the TV estimate for one grid rotation
    p=np.exp(rng.normal(size=(5,7,4)))
    p/=p.sum()
    q=np.roll(p,1,axis=1)
    val=np.sum(p*(1-np.exp(-4*abs(np.log(p/q)))))
    print("activation majorant, eight times TV",val,4*np.abs(p-q).sum())
    assert val<=4*np.abs(p-q).sum()
if __name__=='__main__':
    ring(2);ring(16);angle();test_doubling();rotations()

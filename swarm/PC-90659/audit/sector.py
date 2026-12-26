"""Small tests of the change of spin sector, smoothing and packing.
All numerical. The proof uses continuum and operator estimates."""
from math import pi, sqrt, exp
import numpy as np
from scipy.special import erf,erfc
from scipy.spatial.distance import cdist, pdist
from scipy.integrate import quad
from scipy.linalg import norm

rng=np.random.default_rng(31052778)
def vectors(n):
    x=rng.standard_normal((n,3))
    return x/np.linalg.norm(x,axis=1)[:,None]
def jitter(n,s):
    return vectors(n)*s*rng.uniform(size=(n,1))**(1/3)
def radii(y,Y,h):
    a=(cdist(y,y)<=4).sum(axis=1)
    d=cdist(Y,Y)
    np.fill_diagonal(d,np.inf)
    r=1/np.sqrt(a**(2/3)/h**2+16*np.where(d<4*h,d**-2,0.).sum(axis=1))
    assert (4*r[:,None]<=d+1.e-14).all()
    assert a.sum()**(2/3)*float(len(a))**(1/3)+1e-8>=np.power(a,2/3).sum()
    return r,a

def warp(x,Y,r):
    d=cdist(x,Y)
    rows,labels=np.nonzero(d<r[None,:])
    assert len(set(rows))==len(rows)
    v=(x[rows]-Y[labels])
    n=d[rows,labels]
    z=x.copy()
    q=r[labels]
    z[rows]+=v*(q/4/n*(1-n/q)**2)[:,None]
    return z
def checkdiff():
    # Full derivative, radial Jacobian and its logarithm at nonzero radius.
    maxcost=0.
    for q in (.0001,.1,1.):
        for v in np.geomspace(1e-5,.999,150):
            x=q*v*vectors(1)[0]
            t=np.linalg.norm(x)
            u=x/t
            f=t+q/4*(1-t/q)**2
            p=.5*(1+t/q)
            J=p*(f/t)**2
            deriv=p*np.outer(u,u)+f/t*(np.eye(3)-np.outer(u,u))
            lv=.5/q/p+2*(p/f-1/t)
            assert p>=.5 and abs(lv*t)<=4 and abs(np.linalg.det(deriv)/J-1.)<1e-9
            h=1e-5*t
            dif=np.array([(warp(np.array([x+h*b,x-h*b]),np.zeros((1,3)),np.array([q]))*np.array([[1],[-1]])).sum(axis=0)/(2*h) for b in np.eye(3)])
            assert norm(dif-deriv)<=norm(deriv)*1.e-8
            a=rng.normal(size=3)
            w=t*rng.normal()
            cost=norm(np.linalg.solve(deriv,a-u*(w*lv*.5)))**2
            maxcost=max(maxcost,cost/(norm(a)**2+w*w/t**2))
    assert maxcost<32
    print("max warped gradient bound ratio",maxcost)
    def F(t):return t+(1-t)**2/4
    assert abs(quad(lambda t:4*pi*(F(t)**2*(1+t)/2),0,1)[0]-4*pi*(1-1/64)/3)<1e-13
    print("volume identity passed")

def move_test():
    h=.12
    s=.28
    k=9
    y=rng.uniform(-.12,.12,(k,3))
    x=rng.uniform(-.2,.2,(80,3))
    dv=pdist(x)
    C=0
    cap=0.; kin=0.; changes=0.; collision=0.
    for _ in range(3000):
        Y=y+jitter(k,s)
        r,a=radii(y,Y,h)
        z=warp(x,Y,r)
        moves=norm(z-x,axis=1)
        C+=np.count_nonzero(moves)
        p=pdist(z)
        assert np.min(p/dv)>.49999
        assert (cdist(z,Y)>=.249999*r[None,:]).all()
        d=cdist(x,Y)
        assert (cdist(z,Y)>=.49999*d).all()
        assert moves.max()<=h/4+1e-12
        changes+=np.count_nonzero(moves)/(len(x)*3000)
        kin+=np.sum(np.where(d<r,d**-2,0.))/(len(x)*3000)
        collision+=((r**-2-a**(2/3)/h**2).sum())/3000.
        cap+=np.sum(erfc(d*.5)/d*(moves>0)[:,None])/(3000*k*len(x))
    assert changes<=2*(h/s)**3
    assert kin<=6*h*k**(2/3)/s**3
    assert collision<=16*24*k**2*h/s**3
    assert cap<10*h**1.5/s**3
    print("mapped particles, mean fraction, singular-derivative test, short-range test",C,changes,kin,cap)
    print("kinetic increment from close centers, upper estimate",collision,16*24*k**2*h/s**3)

def field(X,w):
    # erf-kernel quadratic on finite charges
    d=cdist(X,X)
    K=np.full(d.shape,2/sqrt(pi))
    np.divide(erf(d),d,out=K,where=d>0.)
    return w @ K @ w
def charge_test():
    mx=0.
    for _ in range(300):
        x=rng.uniform(-3,3,(35,3))
        h=rng.uniform(1e-3,.2)
        v=jitter(len(x),h)
        f=field(np.vstack([x,x+v]),np.r_[np.ones(len(x)),-np.ones(len(x))])
        bound=h*h*np.exp(-cdist(x,x)**2/2).sum()
        assert -1e-10<=f<32*bound
        mx=max(mx,f/bound)
        b=rng.uniform(-3.,3.,(12,3))
        z=np.r_[np.ones(len(x)),-np.ones(len(b))*len(x)/len(b)]
        l=field(np.vstack([x,b]),z)
        u=field(np.vstack([x+v,b]),z)
        assert u<=l+2*sqrt(l*max(0.,f))+f+1e-10
    print("max sampled field estimate ratio",mx)
    # Newton and the averaged attraction at a point
    for r in (.01,.5,1.5):
        for t in (.05,.75,3.):
            f=quad(lambda u: .5/np.sqrt(r*r+t*t+2*r*t*u),-1,1)[0]
            assert abs(f-1/max(r,t))<1e-10
            if r>=t: assert abs(f-1/r)<1e-10
    print("spherical averaging test passed")

def count_test():
    for k in range(1,17):
        for N in (16,23,101,10**5):
            s=(k/N)**(1/27)
            h=s**4
            assert ((k/N)**(1/3)/h**2+h/s**3+h+h**1.5/s**3)<=4.00001*s
    # Simultaneous arbitrary target populations using changes on occupied labels.
    for _ in range(3000):
        N=rng.integers(100,2*10**5)
        m=rng.integers(0,N+1)
        k=rng.integers(0,m+1)
        v=rng.integers(0,N-m+1)
        a=rng.integers(0,N+1)
        b=max(0,min(a-v,m))
        c=a-b
        assert 0<=b<=m and 0<=c<=N-m
        assert abs(b-k)+abs(c-v)==abs(a-k-v)
    # Elementary losses for the packing iterations and collar.
    for e in (.5,.1,.01,.001):
        k=1
        while (7/8)**k>e/2:k+=1
        m=1.
        for _ in range(k):m=7*m/8+10*e/(20*8)
        assert m<=e+1e-12
    print("sector and packing powers passed")
if __name__=='__main__':
    checkdiff()
    move_test()
    charge_test()
    count_test()
    print("PASS (numerical only)")

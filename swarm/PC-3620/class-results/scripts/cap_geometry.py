"""Numerical tests of the curved partition, support planes, radial-angular slicing, and collar cost."""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[k]='1'
import numpy as np
from numpy.linalg import norm
rng=np.random.default_rng(11942801)
def unit(v):
    return v/norm(v,axis=-1,keepdims=True)
def H(x):
    return np.concatenate([np.ones(x.shape[:-1]+(1,)),x],axis=-1)
def clipped(poly,coef):
    if len(poly)<3:return []
    x=[]
    for a,b in zip(poly,[*poly[1:],poly[0]]):
        q,r=H(a)@coef,H(b)@coef
        if q>=0:x.append(a)
        if (q<0)!=(r<0):x.append(a+(b-a)*(q/(q-r)))
    return x if len(x)>=3 else []

def triangles(poly):
    return [[poly[0],poly[j],poly[j+1]] for j in range(1,len(poly)-1)]
def core(pts,h,r):
    A=H(np.array(pts))
    m=unit(np.cross(A,np.roll(A,-1,axis=0)))
    m*=np.sign(m@A.mean(axis=0))[:,None]
    assert max(abs(m@h))<=2*r
    d=m+h
    t=(1+16*r*r)/norm(d,axis=1)
    assert .5<=min(t) and max(t)<=.8
    return unit(d),t,m

def cover(centre,r,old=None):
    C=centre+r*np.array([[-.5,-.5],[.5,-.5],[.5,.5],[-.5,.5]])
    S=list(C)
    u=unit(H(centre))
    X=centre+r*(rng.random((5000,2))-.5)
    U=H(X)
    W=unit(U)
    if old is not None:
        d,t=old
        P=d-t[:,None]*u
        coeff=P.copy()
        coeff[:,0]+=20*r*r
        T=[]
        for q in coeff:
            T.extend(triangles(clipped(S,-q)))
            S=clipped(S,q)
        Lin=U@P.T
        diff=Lin-(U@d.T-norm(U,axis=1)[:,None]*t)
        assert min(diff.ravel())>=-2.e-15 and np.max(diff)<=2*r*r+2.e-15
        N=((W@d.T)>=t).all(axis=1).astype(int)
        rest=((U@coeff.T)>=0).all(axis=1)&(N==0)
        assert np.all(np.min(abs(Lin[rest]),axis=1)<=22*r*r+1.e-15)
        if np.any(rest):
            assert min(norm(P[:,1:],axis=1)[np.min(abs(Lin[rest]),axis=0)<=22*r*r+1.e-15])>.05
    else:
        T=triangles(S)
        N=np.zeros(len(X),int)
    assert len(T)<=20
    collar=0.
    for tri in T:
        d0,t0,m=core(tri,u,r)
        N0=np.min(W@d0.T-t0,axis=1)
        yes=N0>=0
        N+=yes
        assert np.all(W[yes]@m.T>=15.999*r*r)
        assert np.all(yes[np.min(U@m.T,axis=1)>=40*r*r])
        if old is not None:
            assert np.all(np.min(W[yes]@d.T-t,axis=1)<=-10*r*r)
        # Any point at distance <= r^2 from the exterior has slack <= r^2.
        collar+=np.mean(yes&(N0<r*r))
    assert max(N)<=1
    loss=np.mean(N==0)/r
    assert loss<1.e4 and collar/r<1.e3
    return loss,collar/r,len(T)

def testgrid():
    for r in (.002,.0005,.000125):
        stats=[]
        for _ in range(30):
            o=rng.uniform(-.98,.98,2)
            stats.append(cover(o,r))
            u=unit(H(o))
            v=unit(np.cross(u,rng.normal(size=3)))
            w=np.cross(u,v)
            # Simulate a cap from an earlier generation which may clip one or two corners.
            T=np.array([v,w,-v-w])
            t=np.array([.67,.71,.7])
            D=t[:,None]*u+np.sqrt(1-t*t)[:,None]*unit(T)
            tt=t+r*rng.uniform(-.5,.5,3)
            stats.append(cover(o,r,(D,tt)))
        print('side',r,'worst area losses / side^3, collar / side^3, triangles',np.max(stats,axis=0))
    for y in (1.e4,1.e6,1.e7,1.e9):
        # logs to avoid underflow
        a=4.e5
        rlog=2*np.log(a)+np.log(2)
        j=0
        while 2*rlog<y-np.log(2):
            j+=1
            rlog=2*rlog+np.log(16)
        assert j<=1+np.log2(y)
        assert 3*np.log(a)+j*np.log(1.e15)<10*np.log(a)+70*np.log(y)

def testseparate():
    # facing caps normalized so the tips realize the closest pair
    U,N,V=np.eye(3)
    for dist in (1.e-9,1.e-5,.015,.25):
        gap=np.sin(.5*dist)
        mn=1.e20
        for sign in (1.,-1.):
            a=np.cos(.5*dist)*U+sign*gap*N
            b=gap*U-sign*np.cos(.5*dist)*N
            for t in (.5,.707,.8):
                d=t*a-np.sqrt(1-t*t)*b
                P=rng.uniform(-.003,.003,(200000,2))
                X=unit(a+P[:,0,None]*V-P[:,1,None]*b)
                X=X[X@d>=t]
                mn=min(mn,min((sign*(X@N))/norm(X-U,axis=1)**2))
                assert np.all(-X@b>=.01*norm(X-a,axis=1)**2)
                mid=unit(X+a)
                assert np.all(mid@d>=t+.06*norm(X-a,axis=1)**2-1.e-15)
        print('tip distance %.3g minimum height / squared distance %.6g'%(dist,mn))
        assert mn>.001

def testpairs():
    for Q in (1.e-6,.002,.03,.21,.25):
        U=unit(rng.normal(size=(90000,3)))
        V=unit(U+.001*rng.normal(size=U.shape))
        q=np.array([Q,0.,0.])
        r=rng.uniform(.99,1.01,(len(U),1))
        R=unit(r*U-q)
        T=unit(r*V-q)
        ratios=norm(R-T,axis=1)/norm(U-V,axis=1)
        assert min(ratios)>.25 and max(ratios)<4.
        stripmin=1.
        capmax=0.
        for height in (Q,Q*.02,Q*.0005):
            for R0 in (.002,.00025):
                # sample belt points at angles in [-10R0,10R0]; surface measure dangle dh
                angles=rng.uniform(-10.*R0,10.*R0,len(U))
                z=rng.uniform(0.,height/.99,len(U))
                X=np.c_[np.sqrt(1-z*z)*np.cos(angles),np.sqrt(1-z*z)*np.sin(angles),z]
                Y=np.array([np.sqrt(1-.25*height**2),0.,height*.5])
                ratio=20/.99*np.mean(norm(X-Y,axis=1)<4*R0)
                assert ratio<=20.
                capmax=max(capmax,ratio)
        print('Q %.4g Lipschitz factors %.4g .. %.4g sampled area/(R0*height) <= %.5g'%(
            Q,min(ratios),max(ratios),capmax))

def testcharge():
    # Global weight comparison with six velocity perturbations. The small case
    # uses the singular-value count directly.
    n=37
    z=np.r_[np.linspace(-.08,.08,20),np.linspace(-.003,.003,17)]
    P=np.diag(np.arange(n)<18)
    d=.001
    t=d**2
    r=rng.standard_normal((n,n))+1j*rng.standard_normal((n,n))
    r+=r.conj().T
    D=np.diag(z)-d*r/norm(r,2)
    def weight(D):
        E,U=np.linalg.eigh(D)
        return (U/np.sqrt(abs(E)+t))@U.conj().T
    def count(X):
        return np.sum(np.minimum(1,np.linalg.svd(X,compute_uv=False)**2))
    factors=np.array([-.9,-.5,-.2,.2,.5,.9])
    R=weight(D)
    mx,s=0,0
    for a in factors:
        E=D+d*a*P
        T=weight(E)
        X=np.linalg.solve(T,R)
        J=T@(E-D)@T
        mx=max(mx,norm(X,2))
        s+=count(J)
        assert np.sum(np.linalg.svd(X,compute_uv=False)>4)<=1280*np.log(2/d)**2*count(J)
        assert count(J)<=np.linalg.svd(J,compute_uv=False).sum()+1.e-10
    print('velocity comparison six sum %.6g max weight norm %.6g'%(s,mx))
if __name__=='__main__':
    testgrid()
    testseparate()
    testpairs()
    testcharge()
    print('PASS')

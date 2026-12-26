"""Spot-check elementary estimates of the nonlinear integration scheme."""
import numpy as np
from scipy.linalg import eigh
from numpy.linalg import norm
from free_checks import proj
rng=np.random.default_rng(31773)
def unit(v): return v/norm(v,axis=-1,keepdims=True)
def d(v):
    return np.stack([np.roll(v,-1,axis=j)-v for j in range(2)],axis=0)
def project(n,v):return v-n*np.sum(v*n,axis=-1,keepdims=True)
def Exp(n,u):
    r=norm(u,axis=-1,keepdims=True)
    return n*np.cos(r)+np.sinc(r/np.pi)*u
def setup(L,n=3):
    size=L*n
    Q=proj((size,size),L)
    I=np.eye(size**2)
    D=d(I.reshape(size,size,-1)).reshape(2*size**2,size**2)
    K=D.T@D
    A=K+Q.T@Q
    P=np.linalg.solve(A,Q.T)
    K1=np.eye(len(Q))-Q@P
    return Q,D,P,K1
def prediction():
    n=3
    V=unit([0,0,1]+.002*rng.normal(size=(n*n,3)))
    chord=norm(d(V.reshape(n,n,3)),axis=-1).max()
    print("block, row estimates, predicted chord*L/t, mean residual/t, bound on normalized-mean defect")
    for L in (4,6,8):
        Q,D,P,K1=setup(L)
        B=np.repeat(np.repeat(V.reshape(n,n,3),L,axis=0),L,axis=1).reshape(-1,3)
        q=Exp(B,project(B,P@V-B))
        m=Q@q
        c=norm(D@q,axis=-1)
        load=c.reshape(2,n,L,n,L).sum(axis=(0,2,4)).ravel()
        fit=max((norm(m-unit(m),axis=1)*L/load))
        grad=max(np.sum(abs(D@P),axis=1))
        print(L,grad,L*grad,L*max(c)/chord,np.max(norm(V-unit(m),axis=1))/chord,fit)
        assert L*max(c)<20*chord and fit<2
        assert norm(K1-K1.T)<1.e-11
def Gaussian():
    n=3;L=4
    Q,D,P,K1=setup(L)
    F=np.r_[D,-Q]
    hole=rng.random(F.shape[1])<.2
    F=F[:,~hole]
    A=F.T@F;lam,U=eigh(A)
    alpha=1.2*max(lam)
    B=np.eye(len(A))-A/alpha
    r=1-min(lam)/alpha
    rhs=rng.normal(size=(len(F),3))
    Amean=-np.linalg.solve(A,F.T@rhs)
    print("hole spectral interval",lam[0],lam[-1],"ratio",r)
    J=np.zeros_like(A)
    S=np.zeros_like(A)
    V=np.eye(len(A))
    c=1.
    for k in range(1001):
        J+=V/alpha
        S+=c*V/np.sqrt(alpha)
        if k in (1,10,100,1000):
            err=norm(S@A@S-np.eye(len(A)),2)
            pred=-J@F.T@rhs
            perr=norm(Amean-pred)
            print("order, whitening residual, mean error",k,err,perr)
            assert err<=3*r**(k+1)+1e-10
            assert perr<=r**(k+1)*norm(Amean)+1e-10
        c*=(2*k+1)/(2*k+2)
        V=V@B
    g=.1
    Z=rng.normal(size=Amean.shape)
    xi=pred+g*S@Z
    stat=F@pred+rhs
    test=norm(F@xi+rhs)**2/2/g**2
    theory=norm(stat)**2/2/g**2+norm(Z)**2/2+np.sum(Z*((S@A@S-np.eye(len(A)))@Z))/2+np.sum(stat*(F@S@Z))/g
    print("affine expansion error",abs(test-theory))
    assert abs(test-theory)<1e-10
def clip():
    n=9
    c0=.5
    d0=.025
    t=.01
    print("clipped edges, F lower bound, coarse-edge slack")
    for scale in (.001,.004,.01,.1,.5):
        q=unit([0,0,1]+scale*rng.normal(size=(n,n,3)))
        y=d(q).reshape(-1,3)
        r=norm(y,axis=1)
        mask=np.minimum(1,t/r)
        m=(r<=t)
        # Delete extra near-bad square rows. Test the cost of arbitrary
        # small shifts with size proportional to t/L.
        V=np.sqrt(c0)*y; W=np.sqrt(1-c0)*y
        x=unit(rng.normal(size=y.shape))*.0001*t
        flag=(m & np.roll(m,1))
        St=np.where(m,c0*r*r/2,d0*t*r)
        z=np.sqrt(c0)*y*mask[:,None]
        slack=((z*V).sum(-1)-.5*(z*z).sum(-1)-St)
        F=St+.5*flag*norm(W,axis=1)**2-((V+W)*x).sum(-1)+(x*x).sum(-1)
        print(sum(~m),np.sum(F)-.01*t*r[~m].sum(),np.sum(slack)-.2*t*r[~m].sum())
        assert np.sum(F)>=.01*t*r[~m].sum()-1.e-13
        assert np.min(slack)>=-1.e-13
        assert np.sum(slack)>=.2*t*r[~m].sum()-1.e-13
def row_remainder():
    print("small chart tests, scale, actual remainder/scale^3, unrestricted shift/scale^2")
    n=6
    q0=np.array([0.,0.,1.])
    a,b,c=rng.normal(size=(3,n,n,3))
    v=rng.normal(size=(n,n,1))
    for f in 2.**np.arange(-4,-13,-1):
        T=unit(q0+f*a)
        u=project(T,b*f)
        q=Exp(T,u)
        w=f*v
        h=u+T*w
        shift=c[None,:,:,:]*f
        ref=unit(2*T[None,:,:,:]+d(T))
        def measure(nu):
            aff=d(h)+project(ref,d(T)-nu)
            return abs(norm(d(q)-nu,axis=-1)**2+norm(d(w),axis=-1)**2-norm(aff,axis=-1)**2).max()
        # The leading term of an actual shift is tangent. A general
        # ambient shift of the same size gives a quadratic error.
        arbitrary=measure(shift)
        nu=f*project(T,c)[None,:,:,:]+f*shift
        aff=d(h)+project(ref,d(T)-nu)
        rem=norm(d(q)-nu,axis=-1)**2+norm(d(w),axis=-1)**2-norm(aff,axis=-1)**2
        size=abs(rem).max()/f**3
        print(f,size,arbitrary/f**2)
        assert size<1.e3
if __name__=="__main__":
    clip()
    row_remainder()
    prediction()
    Gaussian()

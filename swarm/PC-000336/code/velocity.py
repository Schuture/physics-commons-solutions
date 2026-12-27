"""Small numerical tests of the angular transport law for magnetic data.
The homogeneous calculation tests energy and signs. The other tests use
a gently anisotropic nonlinear pencil and an independent binary grid."""
import numpy as np
from scipy.linalg import eigh,norm
from scipy.optimize import brentq
from math import pi,log,sqrt
rng=np.random.default_rng(261226)
def project(k):
    a=k@k
    return np.outer(k,k)/a if a else np.zeros((3,3))
def cell():
    # Unit-cell gradient projection and the eliminated multiplier.
    N=5
    w=np.fft.fftfreq(N,d=1.).reshape(-1)
    k=np.stack(np.meshgrid(w,w,w,indexing='ij'),-1).reshape(-1,3)
    x=k*N
    Q=np.exp(2j*pi*x@k.T)/N**1.5
    Q=np.kron(Q,np.eye(3))
    K=lambda G,b:b[:,None]*np.linalg.inv(np.eye(b.size)-(G*b))
    g=lambda f,z,P: ((np.eye(3)-P)/(z@z/f**2-1)-P) if norm(z)>4*f else np.zeros_like(P)
    Ps=np.stack([project(z) for z in k])
    def block(a):
        B=np.zeros((len(k),3,len(k),3))
        B[np.arange(len(k)),:,np.arange(len(k)),:]=a
        return Q@B.reshape(3*len(k),-1)@Q.T.conj()
    f=.06
    V=Q[:,:3]
    G=block(np.array([g(f,z,p) for z,p in zip(k,Ps)]))
    P=block(Ps)
    b=.3*rng.integers(2,size=len(k)).repeat(3)
    X=K(G,b);Y=K(-P,b)
    diff=X-Y
    assert norm(diff-Y@(P+G)@X)<2e-11
    # Primal/dual tensor identity at fixed period
    U=V-P@Y@V
    flux=(1+b)[:,None]*U
    S=V.T.conj()@flux
    F=flux@np.linalg.inv(S)
    assert norm(S-np.eye(3)-V.T.conj()@Y@V)<1.e-12
    assert norm(U.T.conj()@flux-S)<1.e-12
    assert norm(F.T.conj()@(F/(1+b[:,None]))-np.linalg.inv(S))<1.e-12
    assert norm(P@F)<1.e-12
    print('static comparison identity, largest change in tensor',norm(diff-Y@(P+G)@X),norm(V.T.conj()@diff@V))
    mg=Q.T.conj()@(P+G)@X@V
    q=Q.T.conj()@X@V
    rhs=sum((5*f/norm(z))**2*norm(a)**2 for z,a in zip(k[1:],q.reshape(-1,3,3)[1:]))
    assert norm(mg)**2<rhs
    print('squared high correction and auxiliary bound',norm(mg)**2,rhs)

def symbols():
    # Rotating transverse planes, two dispersions and nearly coincident roots
    unit=np.eye(3)
    n=1.3
    A=rng.normal(size=(3,3))
    A=(A+A.T)/8
    B=np.diag([-.2,.8,.1])
    def fields(k,t,s,eps):
        r=norm(k)
        u=k/r
        P0=project(k)
        e=unit[np.argmin(abs(u))]
        v=e-u*(e@u)
        v/=norm(v)
        W=np.stack([u,v,np.cross(u,v)]).T
        def D(z):
            return W.T@(r*r*(unit-P0)/z**2-n*n*unit-eps*(A*z+B*k[0]**2))@W
        def S(z):
            w=D(z)
            return w[1:,1:]-np.outer(w[1:,0],w[0,1:])/w[0,0]
        z=np.array([brentq(lambda z:eigh(S(z))[0][i],.7*r/n,1.3*r/n,xtol=1e-14) for i in range(2)])
        h=[]
        for i,y in enumerate(z):
            v=eigh(S(y))[1][:,i] if eps else np.array([[1,0],[0,1]])[i]
            d=D(y)
            p=(y/r)*W@np.r_[-(d[0,1:]@v)/d[0,0],v]
            assert norm(d@W.T@p)<1.e-11
            h.append(-np.cross(k,p)/y)
        H=np.stack(h).T
        assert norm(H.T@H-np.eye(2))<3*eps+1.e-12
        return H@np.diag(np.exp(2j*pi*s*t*z)*np.cos(z))@np.linalg.pinv(H)
    worst=0.
    for eps in (0.,1.e-5,.001):
        for _ in range(120):
            k=rng.normal(size=3)
            k=k/norm(k)*rng.uniform(.8,1.5)
            t=10**rng.uniform(1,6)
            q=.1*rng.normal(size=3)/t
            s=rng.choice([-1,1])
            a=fields(k,t,s,eps)
            b=fields(k+q,t,s,eps)
            e=b-np.exp(2j*pi*s*t*k@q/(n*norm(k)))*a
            scale=(norm(q)+eps)*(1+t*norm(q))
            worst=max(worst,norm(e)/scale)
            assert norm(e)<30*scale
    print('secant phase errors / scale, maximum',worst)

def homogeneous():
    # Grid on a large torus, compact spectral coefficient, phase increment
    # chosen on the grid. Test against the exact homogeneous Maxwell group.
    n=1.5
    N=42
    w=np.fft.fftfreq(N,d=1./4.)
    k=np.stack(np.meshgrid(w,w,w,indexing='ij'),axis=-1)
    r=norm(k,axis=-1)
    d=k/np.maximum(r,1.e-12)[...,None]
    h=np.cross(d,np.array([0.,1.,.0]))
    h*=np.exp(-7*((k-[.8,.2,.1])**2).sum(axis=-1))[...,None]
    h=h/norm(h.ravel())
    # positive mode satisfies n E = d x H in the adopted sign convention
    pairs=np.concatenate([h,np.cross(d,h)],axis=-1)
    assert abs(norm(pairs.ravel())-sqrt(2))<1.e-12
    for sign in [1.,-1.]:
        state=.5*np.concatenate([h,sign*np.cross(d,h)],axis=-1)
        y=state*np.exp(sign*2j*pi*1.3*r/n)[...,None]
        corr=np.vdot(y,np.roll(y,1,axis=0))
        pred=.5*np.sum(np.exp(-sign*2j*pi*1.3*d[...,0]*(4/N)/n)*(h*h).sum(axis=-1))
        assert abs(corr-pred)<.05
        assert np.sign(corr.imag)==-sign
        assert abs(norm(y.ravel())**2-.5)<1.e-12
        print('sign, full homogeneous characteristic, velocity prediction, difference',sign,corr,pred,abs(corr-pred))
    # Sign symmetry and the spatial commutator step for smooth filters.
    m=18
    A=rng.normal(size=(m,m))
    T=np.block([[A*0,A],[A.T,A*0]])
    s,U=eigh(T)
    g=U@np.diag(np.maximum(0,1-abs(s-2)))@U.T
    z=U@np.diag(np.maximum(0,1-abs(s+2)))@U.T
    u=np.r_[rng.normal(size=m),np.zeros(m)]
    p=np.exp(1j*rng.normal(size=m))
    P=np.diag(np.r_[p,p])
    assert abs(np.vdot(u,P@g@g@u)-.5*np.vdot(u,P@(g@g+z@z)@u))<1.e-11
    assert norm(g@P@z)<norm(g@P-P@g)*norm(z)
    assert norm(g@P-P@g)<=norm(T@P-P@T)
    print('positive/negative sign and scalar commutator tests passed')

def grid():
    for ratio in [1.01,1.1,1.5]:
        t=1.
        seq=[]
        while t<1.e6:
            seq.append(t)
            t*=ratio
        assert sum(seq)<=(ratio/(ratio-1))*1e6
        assert len(seq)<1+log(1e6)/log(ratio)
    print('geometric time sums passed')
if __name__=='__main__':
    cell();symbols();homogeneous();grid()

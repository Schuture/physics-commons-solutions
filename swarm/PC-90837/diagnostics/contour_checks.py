"""Small tests of the localized complex contour on periodic fields."""
import numpy as np
from numpy.linalg import norm
from uv_checks import symbols
rng=np.random.default_rng(997)
L=6
T=6
N=L*T
def unit(x): return x/norm(x,axis=-1,keepdims=True)
def rot(q,u): return np.cross(u,q)
def trans(q,h):
    # horizontal h=1 or vertical h=0
    return np.roll(q.reshape(T,L,-1),-1,axis=h).reshape(q.shape)
def weights(N):
    y,x=np.indices((T,L))
    x=x.reshape(N)
    y=y.reshape(N)
    d=(x[:,None]-x[None,:])%L
    e=(y[:,None]-y[None,:])%T
    d=np.minimum(d,L-d)+np.minimum(e,T-e)
    R=np.exp(-.75*d)
    return R/R.sum(axis=1,keepdims=True)
F=weights(N)
def run(tau):
    k,t=np.meshgrid(np.fft.fftfreq(L)*2*np.pi,np.fft.fftfreq(T)*2*np.pi)
    d,dp,m,w,y=symbols(k,t,tau)
    def op(a):
        r=np.fft.ifft2(a[...,None]*np.fft.fft2(np.eye(N).reshape(T,L,N),axes=(0,1)),axes=(0,1))
        return r.real.reshape(N,N)
    D,W=op(d),op(w)
    P=((-1)**np.arange(N))[:,None]*op(-1j*m)
    assert norm(P+P.T)<1e-12
    Z=W@P
    print("tau, multiplier norm",tau,norm(Z,2))
    def make(q):
        w2=sum(np.sum((trans(q,j)-q)**2,axis=1) for j in range(2))
        x=F@w2
        r=np.maximum(0,np.minimum(1,(np.log(x+1e-30)+30)/26))
        chi=1-r*r*(3-2*r)
        v=-chi[:,None]*np.cross(q,Z@q)
        return v,chi
    def check(angles):
        q=unit(np.array([0.,0.,1.])+angles[:,None]*rng.normal(size=(N,3)))
        v,chi=make(q)
        B=np.cross(q,P@q)
        gain=-(B*v).sum()-.5*(v*(D@v)).sum()
        assert gain>-1e-13
        e1=unit(np.cross(q,np.array([1.,0.,0.])))
        e2=np.cross(q,e1)
        def jacobian(x,step):
            qq=unit(q+step*(e1*x[:N,None]+e2*x[N:,None]))
            u=make(qq)[0]
            return np.concatenate([np.sum(u*e,axis=-1) for e in (e1,e2)])
        h=min(1.e-7,max(np.max(angles)*1.e-6,1.e-12))
        A=np.array([ (jacobian(x,h)-jacobian(x,-h))/(2*h) for x in np.eye(2*N)]).T
        vecnorm=norm(A,2)
        assert vecnorm<1
        G=np.eye(2*N)+1j*A
        # Check trace logarithm truncation here, independently of other local coordinate factors
        M=1j*A.copy()
        h=np.zeros((),complex)
        for i in range(1,100):
            h+=(-1)**(i+1)*np.trace(M)/i
            M=M@(1j*A)
        ratio=abs(np.exp(h)/np.linalg.det(G)-1)
        assert ratio<1.e-10
        print("angles %7.1e to %7.1e, cutoff %.6f to %.6f, predicted gain %.6g, norm %.6g, det rel err %.2g"%
              (min(angles),max(angles),min(chi),max(chi),gain,vecnorm,ratio))
    for a in [1.e-10,1.e-6,1.e-4,1.e-2,1.e-1,1.]:
        check(np.full(N,a))
    check(np.array([.12]+[1.e-6]*(N-1)))
    # For a nontrivial tangent family, compare lifted kinetic against paired chord identities
    q=unit(rng.normal(size=(N,3)))
    K=op(y)
    energy=.5*(q*(K@q)).sum()
    pair=-.25*(K*(norm(q[:,None]-q[None,:],axis=2)**2)).sum()
    assert abs(pair-energy)<1.e-12
    print("kinetic by the matrix and by chords",energy,pair)
if __name__=="__main__":
    for tau in [.125,.03125]: run(tau)

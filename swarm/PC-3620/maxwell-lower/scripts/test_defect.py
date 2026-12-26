"""Numerical checks for phase stability, a single-level perturbation
and a shift of one transverse mode. Finite Hermitian matrices only.
"""
import numpy as np
from numpy.linalg import eigh,eigvalsh,norm,inv
from scipy.optimize import minimize
from math import log,exp,pi,sqrt
from scipy.linalg import block_diag
rng=np.random.default_rng(117287)
def ext(K,cut,sigma):
    w,V=eigh(K)
    sel=w>=cut
    w=w[sel]
    V=V[:,sel]
    assert w[-1]>cut and len(w)>=2
    r=len(w)
    p=(V*V).sum(axis=1)
    def pair(x):
        x=x/norm(x)
        u=V@x
        value=x@(w*x)+sigma*np.sum(u**4/p)
        g=w*x+2*sigma*(V.T@(u**3/p))
        return value,g
    def fun(x):
        value,g=pair(x)
        y=x/norm(x)
        return -value,-2*(g-(y@g)*y)/norm(x)
    res=[]
    for j in range(6):
        x=rng.normal(size=r) if j else np.eye(r)[-1]
        res.append(minimize(fun,x,jac=True,method='BFGS',options={'gtol':1.e-12,'maxiter':2000}))
    opt=min(res,key=lambda s:s.fun)
    x=opt.x/norm(opt.x)
    u=V@x
    f=u*u/p
    mat=K+np.diag(2*sigma*f)
    top=eigvalsh(mat)
    compressed=V.T@mat@V
    lam=x@compressed@x
    vals=eigvalsh(compressed)
    assert norm(compressed@x-x*lam)<2.e-6
    assert np.min(f)>=0 and np.max(f)<=1+1.e-12
    for _ in range(50):
        y=rng.normal(size=r)
        y-=x*(y@x)
        y/=norm(y)
        v=V@y
        gap=lam-y@compressed@y
        g1=sigma*np.sum((u*u-v*v)**2/p)
        g2=4*sigma*np.sum(u*u*v*v/p)
        assert gap>=max(g1,g2)-2.e-6
        assert g1+g2>=4*sigma/r-1.e-9
    print("rank, compressed and full top spacings, scale sigma/r",r,vals[-1]-vals[-2],top[-1]-top[-2],sigma/r)
    assert vals[-1]-vals[-2]>=1.999*sigma/r
    assert top[-1]-top[-2]>=sigma/r
    return f,top[-1],top[-1]-top[-2]

def stress():
    for n,r in [(12,3),(45,10),(150,20)]:
        Q,_=np.linalg.qr(rng.normal(size=(n,r)))
        P=Q@Q.T
        K=2*P+(Q*rng.uniform(-.00001,.00001,r))@Q.T
        ext(K,1.,.001)
    # Localization of a new level in a gap between two bands of a cyclic chain
def ring():
    n=360
    j=np.arange(n)
    I=(j>=n//4)&(j<3*n//4)
    def h(t):
        A=np.diag((-1.)**j*.7+1.).astype(complex)
        A[j[:-1],j[1:]]=A[j[1:],j[:-1]]=-1.
        A[0,-1]=-np.exp(-1j*t)
        A[-1,0]=-np.exp(1j*t)
        return A
    A=h(0.).real
    E0=.37
    z,w=eigh(A)
    top=z[n//2-1]
    assert abs(top-.3)<1e-12
    I0=np.eye(n)
    def res(A,E):
        return inv(E*I0-A)[I][:,I]
    K=res(A,E0)
    v=w[:,n//2-1]
    assert abs(v[I]@v[I]-.5)<1e-8
    assert eigvalsh(K)[-1]>=.49/(E0-top)-2
    sigma=.004
    f,L,spacing=ext(K,10.,sigma)
    Y=np.diag(2*sigma*f)
    W=np.zeros(n)
    W[I]=1/(L-2*sigma*f)
    assert np.min(W)>=0 and max(W)<.1
    Kp=K+Y
    eta=1.e-4
    print("localized bump height, target",max(W),E0)
    for t in [0.,.1,2.,pi]:
        B=h(t)
        R=res(B,E0)
        diff=norm(R-K,2)
        z=eigvalsh(B+np.diag(W))
        print("phase, compressed difference, levels rel target",t,diff,z[n//2-2:n//2+1]-E0)
        assert abs(z[n//2-1]-E0)<1.e-9
        for E in [E0-eta,E0+eta,E0-.001]:
            Z=res(B,E)
            shifts=eigvalsh(Z+Y)
            assert (z<E).sum()==n//2-(shifts>L).sum()
            assert (z<E).sum()==n//2-int(E<E0)
            assert norm(Z-R,2)<abs(E-E0)*300.
            if E<E0:assert shifts[-1]>L+abs(E-E0)
            if E>E0:assert shifts[-1]<L-abs(E-E0)
        assert diff<1.e-8
    # Test derivative sign and the single lowered level in the generalized
    # spectral count. Use one phase with real matrix.
    u=eigh(Kp)[1][:,-1]
    B=inv(E0*I0-A)[:,I]
    assert u@(B.T@B)@u>=(u@K@u)**2
    # Smooth multiplication estimate by translation on the circle
    n=4096
    x=np.arange(n)*2*pi/n
    a=np.sign(np.sin(17*x))
    u=np.sin(3*x)+.27*np.cos(9*x)
    du=3*np.cos(3*x)-2.43*np.sin(9*x)
    i=7
    change=abs(np.mean((a-np.roll(a,i))*u*u))
    assert change<2*(i*2*pi/n)*np.sqrt(np.mean(u**2)*np.mean(du**2))
    print("translation estimate",change)
def inertia():
    # finite Schur complement inertia difference
    for d in [3,7,11]:
        A=rng.normal(size=(d,d));A=A+A.T
        B=rng.normal(size=(d,d));B=B+B.T
        R=rng.normal(size=(d,d))
        X=np.block([[A,R],[R.T,B]])
        S=A-R@inv(B)@R.T
        neg=lambda Q:int((eigvalsh(Q)<0).sum())
        assert neg(X)==neg(B)+neg(S)
        z=0.0001
        Sz=A-z*np.eye(d)-R@inv(B-z*np.eye(d))@R.T
        if min(abs(eigvalsh(B)))>2*z:
            assert max(eigvalsh(Sz-S))<=-.99999*z
    for b in [1e-2,1e-4,1e-7]:
        v=np.sqrt((1-b)*np.array([.31,.34,.35]))
        H=(v@v-1)*np.eye(3)-np.outer(v,v)
        Q=H+10*b*np.diag([0,0,1])
        print("beta, before and after",b,eigvalsh(H),eigvalsh(Q))
        assert max(eigvalsh(H))<-.5*b
        assert eigvalsh(Q)[-1]>2*b and eigvalsh(Q)[-2]<-.5*b
    # Signed Dirac roots reduce a spectral count to negative inertia
    n=41
    p=np.diag(np.linspace(-5,5,n)+.01)
    w=rng.normal(size=(n,n))
    w=.02*(w+w.T)
    D=1j*p-w
    H=np.block([[p,1j*w],[-1j*w,-p]])
    for k in [.13,.5,1.3]:
        assert (eigvalsh(H)<k).sum()-n==(eigvalsh(D.conj().T@D)<k*k).sum()

def scales():
    C=1e60
    c=log(C)
    assert 1.e-13*C/100>100*c
    assert 2*1e-10*20*1.e6+1.e-10*1.e4*2.e5<.5
    assert .5/1.01e-5-2>40000
    assert 1.e12*np.exp(-c)<1
    assert 1.e-40<.1
    assert .15071-.15005>.0006 and .547-.453>.05
    for B in [1.e12,1.e14,1.e22]:
        y=log(2)-B
        assert log(1.e5)+140*log(B)+.5*y < -200*c
        assert 2.5e3*log(B)>35*c
        assert 1.e6*log(B)<.01*B
        assert 1.e5*log(B)+.001*y<-100*log(10.)
        assert .01*y<-100*c
        assert log(1.e6)+.5*log(2)<log(1.e14)
        # C^3 bounds, matrix corrections
        assert .5*y+90*c<.1*y
        assert 7*log(10)+404*log(B)+(.6+.5-1.01)*y<0
        assert 16*log(10)+606*log(B)+.49*y<0
        assert .5*B>1e9
    print("index parameter tests passed")
if __name__=='__main__':
    stress()
    ring()
    inertia()
    scales()

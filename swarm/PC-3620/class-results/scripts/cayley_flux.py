"""Quadratic matrix pencils: Cayley kernel, integrated derivative, flux / commutator tests."""
import os
for s in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[s]='1'
import numpy as np
from numpy.linalg import norm,svd,eigh
from scipy.integrate import quad
rng=np.random.default_rng(888)
def herm(n):
    x=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    x=x+x.conj().T
    return x/norm(x,2)
def nuc(x):
    return svd(x,compute_uv=False).sum()
def test(n,d):
    a,b,c=herm(n),3*herm(n),herm(n)
    I=np.eye(n)
    def f(x):
        u=np.asarray(x)
        H=a+u[...,None,None]*(b+u[...,None,None]*c)
        L=b+2*u[...,None,None]*c
        R=np.linalg.inv(H-1j*d*I)
        S=I+2j*d*R
        return H,L,R,S
    z,w=np.polynomial.legendre.leggauss(74)
    H,L,R,S=f(z)
    St=S.conj().transpose(0,2,1)
    assert norm(S@St-I)<1.e-10
    # kernel (I-S(x)^* S(y))/(x-y)
    K=-2j*d*St[:,None]@R[:,None]@(b+(z[:,None]+z[None,:])[:,:,None,None]*c)@R[None,:]
    assert norm(I-St[:,None]@S[None,:]-(z[:,None]-z[None,:])[:,:,None,None]*K)<1.e-9
    U=K*np.sqrt(w[None,:,None,None]*w[:,None,None,None])
    A=U.transpose(0,2,1,3).reshape(n*len(w),-1)
    ss=svd(A,compute_uv=False)
    r=np.count_nonzero(ss>1.e-9*ss[0])
    moduli=svd(K[np.arange(len(w)),np.arange(len(w))],compute_uv=False).sum(axis=1)
    assert r<=2*n
    assert moduli@w<ss.sum()+1.e-9
    def val(x):
        H,L,R,S=f(x)
        u,v=eigh(H)
        y=v[:,abs(u)<=d]
        m=nuc(y.conj().T@L@y)
        e=nuc(R@L@R)*2*d
        assert m<=d*e+1.e-9
        return e
    integral=quad(val,-1,1,epsabs=1.e-9,epsrel=1.e-8,limit=200)[0]
    assert integral<=32*n
    print('Cayley n %d d %.6g rank %d diag/kernel-nuc %.6g integrated speed/n %.6g'%(n,d,r,moduli@w/ss.sum(),integral/n))
def flux(n,d):
    # opposite slopes, guaranteed gap d by exact anticommutation
    I=np.eye(n)
    a,b,c=herm(n),herm(n),herm(n)
    X=np.kron(np.diag([1.,-1.]),I)
    def f(x):
        U=a+x*b+x*x*c
        B=b+2*x*c
        H=np.kron(np.diag([1.,-1.]),U)+np.kron(np.array([[0,d],[d,0]]),I)
        L=np.kron(np.diag([1.,-1.]),B)
        u,v=eigh(H)
        E=v[:,:n]
        F=v[:,n:]
        P=E@E.conj().T
        T=E.conj().T@L@F
        gap=u[None,n:]-u[:n,None]
        Y=-E@(T/gap)@F.conj().T
        Z=Y+Y.conj().T
        pred=np.trace(X@Z)
        deriv=np.trace(X@P)
        comm=X@H-H@X
        m=E.conj().T@comm@F
        assert norm(comm,2)<2.01*d
        assert abs(pred+2*np.real(np.sum(np.conj(m)*T/gap**2)))<1.e-9
        return deriv.real,pred.real
    for x in [-.9,-.1,.3]:
        h=1.e-6
        assert abs((f(x+h)[0]-f(x-h)[0])/(2*h)-f(x)[1])<1.e-5
    speed=quad(lambda x:abs(f(x)[1]),-2,2,epsabs=1.e-9,limit=200)[0]
    total=quad(lambda x:f(x)[1],-2,2,epsabs=1.e-9,limit=200)[0]
    assert speed<=512*(n*2)*(2*d)/d
    assert abs(f(2)[0]-f(-2)[0]-total)<1.e-6
    print('flux n %d d %.4g abs %.7g signed %.7g'%(n,d,speed,total))
def cutoff():
    q=np.array([2.1,0,0])
    # Simple outside path estimate at a double free crossing.
    for d in [.002,.02,.1]:
        P=np.r_[0.,-2.,np.arange(1,5)*q[0],-2.-np.arange(1,5)*q[0]]+1
        links=np.isclose(abs(P[:,None]-P[None,:]),q[0])
        V=links*.45
        H=np.diag(P**2-1)-d*V
        E,U=eigh(H)
        x=U[:,0]
        b=norm(x[[5,9]])
        assert b<=(2*d)**4 and d*.45*b<=(2*d)**4*d
        print('far path d',d,'far norm %.7g bound %.7g'%(b,(2*d)**4))
if __name__=='__main__':
    for n,d in [(2,.1),(4,.013),(6,.005)]:
        test(n,d);flux(n,d)
    cutoff()
    print('PASS')

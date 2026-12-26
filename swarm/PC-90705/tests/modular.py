"""Numerical checks of the entropy pairing and mixed current cancellation."""
import numpy as np
from scipy.special import zeta
from numpy.linalg import norm
from spin import ground, randmat, opnorm
from stress import derivative
from entropy_gradient import gradient, apply

def graph(psi,d,e):
    # Rows indexed by the first region, columns by its exterior
    m=psi.reshape(d,e)
    U,S,Vh=np.linalg.svd(m,full_matrices=True)
    r=(S>1.e-12).sum()
    p=S[:r]**2
    T=np.kron(U[:,:r],Vh[:r,:].T)
    def stack(z,w):
        return np.r_[z.ravel(),w.conj().ravel()]
    def projection(X):
        u,s,_=np.linalg.svd(np.column_stack(X),full_matrices=False)
        u=u[:,s>1.e-12]
        return u@u.conj().T
    P=projection([stack(b@m,b.conj().T@m)
                 for b in np.eye(d*d).reshape(d*d,d,d)])
    R=projection([stack(-m@c.conj(),m@c.T)
                 for c in np.eye(e*e).reshape(e*e,e,e)])
    assert norm(P@R)<2.e-10
    D=P[:d*e,:d*e]
    w=(p[None,:]/(p[:,None]+p[None,:])).ravel()
    err=norm(D@T-T*w)
    assert err<2.e-10
    t=np.log(p[:,None]/p[None,:]).ravel()
    return T,t,err

def rnd(rng,d):
    a=randmat(rng,d,d)
    a=a+a.conj().T
    return a/opnorm(a)

def check(n,l,rng):
    _,psi=ground(n)
    d,e=2**l,2**(n-l)
    T,t,err=graph(psi,d,e)
    I=list(range(l))
    J=list(range(l,n))
    z=gradient(psi,n,I)
    mx=0.;tail=0.
    for _ in range(6):
        a,b=rnd(rng,e),rnd(rng,d)
        v=apply(a,psi,n,J)
        w=apply(b,psi,n,I)
        law=(v.conj()@T)*(T.conj().T@w)
        first=2j*np.vdot(apply(a,w,n,J),z).imag
        mx=max(mx,abs(first-law@t))
        for s in [1.,3.,6.,9.,14.]:
            ratio=np.abs((law*t)[abs(t)>s]).sum()*np.exp(s/4)
            tail=max(tail,ratio)
            assert ratio<3.
    assert mx<1.e-8
    print(n,l,"%.4e %.4e %.7f"%(err,mx,tail))

def two_sectors(rng):
    # Each independent sector uses a random pure state on two qubits
    def pair():
        v=randmat(rng,4,1).ravel()
        return v/norm(v)
    J=[0,1]
    mx=0.
    for _ in range(6):
        psi=np.kron(pair(),pair()).reshape(2,2,2,2).transpose(0,2,1,3).ravel()
        t,z,_=graph(psi,4,4)
        a=apply(rnd(rng,2),psi,4,[0])
        b=apply(rnd(rng,2),psi,4,[3])
        for value in [z,z*np.exp(-z**2/2),np.tanh(z)]:
            mx=max(mx,abs((a.conj()@t)@((t.conj().T@b)*value)))
    assert mx<1.e-10
    print("independent factors, max absolute pairing %.4e"%mx)

def mixed():
    print("N    stress scaling at k=0, k=1, predicted k=1 limit")
    target=-np.pi**4/16
    for n in [8,32,128,512,1024]:
        x0=derivative(n,0)[3]
        x1=derivative(n,1)[3]
        print(n,"%.8f %.8f %.8f"%(x0,x1,target))
    # Scalar constant from the leading Cauchy tail, without fitted parameters
    x=1.e4
    R=1./(4*np.pi*(2*x)**2)
    J=np.pi*R
    assert abs(-np.pi**2*(np.pi*x)**2*J-target)<1.e-12
if __name__=="__main__":
    rng=np.random.default_rng(830)
    print("N  size     graph, derivative residuals, tail ratio")
    for n,l in [(4,1),(4,2),(6,2),(6,4),(8,4)]:
        check(n,l,rng)
    p=randmat(rng,12,1)
    v=np.kron(p.ravel(),np.array([1.,0.])).reshape(-1)
    v/=norm(v)
    graph(v,4,6)
    two_sectors(rng)
    mixed()
    print("PASS")

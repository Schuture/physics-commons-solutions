"""Finite block tests for P3 including the cutoff error, cancellation and entropy budget."""
import numpy as np
from numpy.linalg import inv, slogdet, norm
from math import sqrt
from graph import close
rng=np.random.default_rng(24075872)

def variation(n,m):
    # Work with a general, non-Hermitian perturbation including the high block.
    N=n+m
    def noise(s,t):
        return (rng.standard_normal((s,t))+1j*rng.standard_normal((s,t)))/sqrt(s+t)
    def blocks(w):
        return w[:n,:n],w[:n,n:],w[n:,:n],w[n:,n:]
    l=np.eye(n)-np.triu(noise(n,n),1)*.01
    u=np.eye(n)-np.tril(noise(n,n),-1)*.02
    Z=np.eye(N)+noise(N,N)*.02
    F=noise(N,N)*10.**rng.uniform(-6,0)
    W=noise(n,n)*10.**rng.uniform(-12,-5)
    a,b,c,d=blocks(Z)
    e,f,j,h=blocks(F)
    k=inv(d)
    q=inv(d+h)
    y=l@b@k
    x=k@c@u
    at=l@e@u-y@j@u-(l@f-y@h)@x
    bt=l@f-y@h
    ct=j@u-h@x
    s=l@(a-b@k@c)@u
    new=l@(a+e-(b+f)@q@(c+j))@u
    close(y+bt@q,l@(b+f)@q)
    close(x+q@ct,q@(c+j)@u)
    close(new,s+at-bt@q@ct)
    omega=inv(s)
    t=omega@at
    v=-omega@bt@q@ct
    w=omega@W
    close(s@(np.eye(n)+t+v+w),new+W)
    close(np.trace(F@F),np.trace(e@e)+2*np.trace(f@j)+np.trace(h@h))
    # Select hypotheses from realized norms and trace errors.
    alpha=10.**rng.uniform(-2,0)
    r=max(norm(e),norm(e@e)/alpha,norm(t-e)/alpha,norm(v)/alpha,
          sqrt(abs(np.trace(v+f@j).real)/alpha))
    eps=max(norm(w),abs(np.trace(w).real))
    slack=110*alpha*r**2+eps*(2+72*r+12*eps)
    lhs=2*(slogdet(new+W)[1]-slogdet(s)[1])+np.trace(F@F).real
    rhs=2*np.trace(t).real+np.trace(h@h).real
    assert lhs <= rhs+slack+1e-11
    return (lhs-rhs)/slack

def entropy():
    # Generic moment inequalities used in absorbing the displacement.
    for _ in range(500):
        p=rng.dirichlet(np.ones(17))
        d,r,u,v=10.**rng.uniform(-8,2,(4,17))
        assert p@(d*r)<=2*(p@(r*r))+(p@(d*d))/8
        D=p@(d*d)/2
        assert p@(u+v+r*d+d*d/8)-D<=p@(u+v+2*r*r)+1.e-11
    print('entropy and square bounds passed',500)
    # Non-diagonal monotone triangular Gaussian transport, including marginal entropy.
    # Tensor Gaussian quadrature is exact for polynomials up to degree 11 per variable.
    x1,w1=np.polynomial.hermite_e.hermegauss(6)
    w1/=np.sqrt(2*np.pi)
    x=np.stack(np.meshgrid(x1,x1,x1,indexing='ij'),axis=-1).reshape((-1,3))
    weights=np.einsum("i,j,k->ijk",w1,w1,w1).ravel()
    for _ in range(30):
        J=np.exp(.5*rng.standard_normal(3))
        L=np.tril(rng.standard_normal((3,3)),-1)+np.diag(J)
        shift=rng.standard_normal(3)
        y=x@L.T+shift
        zs=(y-x)
        corr=(x*zs-J+1).sum(axis=1)
        cost=(zs**2).sum(axis=1)
        tran=((y*y-x*x)/2-np.log(J)).sum(axis=1)
        close(weights@corr,0)
        assert np.all(cost/2+corr <= tran+1.e-11)
        B=np.abs(x[:,1]-.3)
        E=rng.uniform(size=len(corr))
        Z=.45
        H=.01
        R=Z+tran+H
        F=R-B*np.sqrt(cost)-cost/8-E
        assert Z+(weights@cost)/4 <= weights@(F+2*B**2+E)+1.e-11
    print('conditional transport inequalities passed',30)

if __name__=='__main__':
    for n,m in ((1,1),(2,6),(4,4),(8,3)):
        ratios=[variation(n,m) for _ in range(250)]
        print("block sizes, sample count, maximum of excess over slack",n,m,len(ratios),max(ratios))
    entropy()
    print("PASS (numerical only)")

"""Checks relative unitary dynamics, cut rank, and entropy tail estimates."""
import numpy as np
from scipy.linalg import expm,svdvals,eigh
from math import log
from test_chain import hamiltonian,spins,exchange,norm
from test_noise import P

def pvals(v,k):
    return svdvals(v.reshape(1<<k,-1))**2

def relative():
    rng=np.random.default_rng(170)
    n=6; k=3
    H=hamiltonian(rng.normal(size=n))[0]
    S=spins(n)
    K=exchange(n,k-1)+np.diag(S[:,k-1]*S[:,k]/4)
    H0=H-K
    Hcut=H-exchange(n,0)-exchange(n,n-2)
    def V(a,t):
        return expm(1j*t*a)@expm(-1j*t*(a-K))
    def M(a,t):
        U=expm(1j*t*a)
        return U@K@U.conj().T
    v=np.ones(2**n)/2**(n/2)
    t=.86; h=1.e-5
    U=V(H,t)
    assert norm((V(H,t+h)-V(H,t-h))/(2*h)-1j*M(H,t)@U)<1.e-8
    assert max(abs(pvals(expm(-1j*t*H)@v,k)-pvals(U.conj().T@v,k)))<1.e-11
    trap=np.trapezoid if hasattr(np,'trapezoid') else np.trapz
    times=np.linspace(0,t,101)
    err=trap([norm(M(H,s)-M(Hcut,s)) for s in times],times)
    assert norm(V(H,t)-V(Hcut,t))<=err+1.e-10
    # labeling seam, compare one time-dependent generator
    A0=1j*.04*(exchange(n,1)+exchange(n,3))
    G=1j*.3*exchange(n,2)
    U0=expm(A0)
    B=U0.conj().T@expm(A0+G)
    wt=expm(-A0*h)@G@expm(A0*h)
    assert norm((expm(-A0*h)@expm((A0+G)*h)-np.eye(2**n))/h-wt)<1.e-5
    assert norm(B.conj().T@B-np.eye(2**n))<1.e-12
    print("cut unitary, generator stability and Schmidt probabilities passed")

def ranks():
    rng=np.random.default_rng(920)
    n=8; k=4; m=4
    v=rng.normal(size=2**n)+1j*rng.normal(size=2**n)
    v=v/np.linalg.norm(v)
    p=pvals(v,k)
    U=expm(1j*P([0,0,0,1,1,0,0,0])+.25j*P([0,0,0,3,3,0,0,0]))
    q=pvals(U@v,k)
    assert p[0]**2<=p@p+1.e-14
    assert q[0]<=4*np.sqrt(p@p)
    x,y,z=np.linalg.svd((U@v).reshape(16,16),full_matrices=False)
    w=U.conj().T@np.kron(x[:,0],z[0,:])
    a=pvals(w,k)
    assert sum(a[4:])<1.e-20
    assert abs(np.vdot(w,v))**2<=sum(p[:4])+1.e-13
    # Compare rank truncation costs at every size.
    for i in range(1,len(p)):
        lo=-np.dot(np.log(p[i:]),p[i:])
        tail=sum(p[i:])
        assert lo<=tail*log((len(p)-i)/tail)+1.e-12
        best=np.linalg.svd(v.reshape(16,16),full_matrices=False)
        u,d,o=best
        r=(u[:,:i]*d[:i])@o[:i]
        assert abs(np.linalg.norm(v-r.ravel())**2-tail)<1.e-12
    # arbitrary state near a low Schmidt rank vector.
    for level in [.1,.2,.3]:
        a=(v+level*w)/np.linalg.norm(v+level*w)
        assert sum(pvals(a,k)[4:])<=np.linalg.norm(a-w)**2+1.e-12
    print("cut gate rank, purity, overlap, best approximation and entropy tails passed")

def local():
    # trace reduction used when pinching a projector after changing basis.
    n=6; k=4
    v=np.ones(2**n)/8
    H=hamiltonian([.5,6.,8.,2.,-6.,2.2])[0]
    U=expm(1j*.05*H)
    z=U.conj().T@v
    f=abs(z)**2
    rho=(U*f)@U.conj().T
    r=np.trace(rho.reshape(1<<k,4,1<<k,4),axis1=1,axis2=3)
    assert max(np.linalg.eigvalsh(r))<=4*max(f)
    print("pinching and enlarged interval entropy bound passed")

if __name__=="__main__":
    relative()
    ranks()
    local()


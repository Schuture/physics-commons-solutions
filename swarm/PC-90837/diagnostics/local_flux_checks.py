"""Small checks of truncated logarithms and the real-time filter for two far twists."""
import numpy as np
from scipy.linalg import expm,eigh
from scipy.special import erfc
from scipy.integrate import quad
from checkerboard_checks import tensorpow,pack,shift
from doubling_checks import basis
from functools import reduce

def gate(b,t):
    v=np.array([0,1,1,0])
    return pack(np.eye(4)+t*b/2*np.outer(v,v),b)*np.exp(-t*b*b/4)

def symprod(b,n,t,ph,ps):
    def change(U,l,theta):
        a=np.arange(len(U))//(b+1)**(n-l-1)%(b+1)
        return U*np.exp(-1j*theta*(a[:,None]-a[None,:]))
    g=gate(b,t)
    # analytically continue the positive square root close to zero
    w=np.linalg.eigvalsh(gate(b,.003))
    a,v=np.linalg.eigh(gate(b,.003))
    gh=(v*np.sqrt(np.diag(v.T@g@v)))@v.T
    assert np.linalg.norm(gh@gh-g)<1.e-9
    x=tensorpow(g,n//2);y=tensorpow(gh,n//2)
    y=change(y,1,ph)
    q=shift(b+1,n)
    x=x[np.ix_(q,q)]
    x=change(x,1+n//2,ps)
    return y@x@y

def logp(M):
    A=M-np.eye(len(M))
    R=np.zeros_like(M)
    for j in range(24,0,-1):
        R=A/j-A@R
    return R

def coefficients(ph,ps):
    vals=[]
    for z in .02*np.exp(2j*np.pi*np.arange(20)/20):
        g=symprod(1,6,z,ph,ps)
        vals.append(-logp(g)/z)
    return np.fft.fft(np.array(vals),axis=0)[:4]/20/(.02**np.arange(4))[:,None,None]
def support():
    Y=coefficients(.88,.32)-coefficients(.88,0)-coefficients(0,.32)+coefficients(0,0)
    # The marked bonds start at 0 and 3, so at least 4 occur together.
    print("disjoint seam terms, L(0),linear,quadratic,cubic",np.linalg.norm(Y,axis=(1,2)))
    assert np.max(abs(Y[:3]))<1.e-8
    P=coefficients(.88,.32)
    for r in (.04,.02,.01):
        V=symprod(1,6,r,.88,.32)
        L=-logp(V)/r
        err=np.linalg.norm(L-np.einsum('ijk,i->jk',P,r**np.arange(4)))
        print('log remainder normalized',r,err/r**4)
        assert err<100*r**4
def test(b,n):
    S=b/2
    G=basis(S)
    def bond(i,a,c):
        return -reduce(np.kron,[G[a] if j==i else G[c] if j==(i+1)%n else G[0] for j in range(n)])
    def single(i,ph):
        A=bond(i,1,1)+bond(i,2,2)
        B=bond(i,2,1)-bond(i,1,2)
        return bond(i,3,3)+A*np.cos(ph)+B*np.sin(ph),B*np.cos(ph)-A*np.sin(ph)
    def H(v,w):
        return sum(single(i,v if i==0 else w if i==n//2 else 0)[0] for i in range(n))
    v=.43;w=.27
    E,V=eigh(H(v,w))
    A=single(0,v)[1]
    B=single(n//2,w)[1]
    C=(V[:,0].conj()@A@V[:,1:])*(V[:,1:].conj().T@B@V[:,0])
    om=E[1:]-E[0]
    R=np.sum(C.real/om)
    sig=np.sqrt(n/om[0])
    val,err=quad(lambda u:np.dot(C.real,np.sin(u*om))*erfc(u/(sig*np.sqrt(2))),0,14*sig,epsabs=2.e-12,limit=600)
    target=np.sum(C.real/om*(1-np.exp(-.5*om**2*sig**2)))
    norm=S*(S+1)
    cutoff=10*n
    # elementary interaction chain bound with path length >= separation
    for t in [.002,.05,.17]:
        U=(V*np.exp(1j*t*E))@V.conj().T
        Y=U@B@U.conj().T
        lhs=np.linalg.norm(A@Y-Y@A,ord=2)
        dist=n//2-1
        term=1.
        rhs=0.
        for l in range(1,cutoff):
            term*=6*norm*t/l
            if l>=dist:rhs+=term
        assert lhs<=2*norm**2*rhs+1.e-9
    h=.0003
    f=lambda h:eigh(H(v+h,w),eigvals_only=True)[0]
    C2=(f(h)-2*E[0]+f(-h))/h**2
    print('b,n',b,n,'R,filter,error',R,val,val-target,'Hessian check',C2+2*R)
    assert abs(C2+2*R)<1.e-5
    assert abs(target-val)<1.e-8
    assert abs(R-val)<norm**2/om[0]*np.exp(-.5*sig**2*om[0]**2)+1.e-9
if __name__=='__main__':
    support()
    for b,n in [(1,6),(1,8),(2,4),(2,6)]:test(b,n)

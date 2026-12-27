"""Checks of local rank, crossing determinant and surface estimates (no proof)."""
import numpy as np
import scipy.linalg as la
from math import log,ceil
rng=np.random.default_rng(171239)
pi=np.pi
# Frequencies count and local determinant after elimination.
for d in (6,12,30):
    # normalized first-order matrix, eigenvalues very close to one.
    Q=la.qr(rng.normal(size=(d,d)))[0]
    lp=np.linspace(-2.15,1.3,d)
    lp[:d//4]=np.linspace(-.7e-5,1.1e-5,d//4)
    L=(Q*lp)@Q.T
    b=min(d,6)
    U=np.eye(d)[:,:b]
    W=rng.normal(size=(b,b));W=W+W.T
    inv=la.inv(L);G=U.T@inv@U
    v,X=la.eigh(G)
    Y=X[:,abs(v)>20]
    R=Y.T@G
    small=G-Y@R
    assert la.norm(small,2)<=20+1.e-5
    det=lambda M:la.det(np.eye(len(M))+M) if len(M) else 1.
    radius=1.e-4
    for z in (0,3.e-6,1.3e-6+.62e-5j,-1j*radius):
        assert la.norm(z*W@small,2)<.5
        x=det(-z*inv@U@W@U.T)
        p=det(-R@la.solve(np.eye(b)-z*W@small,z*W@Y))
        y=det(-z*W@small)*p
        assert abs(x-y)<1.e-7*max(1.,abs(x))
        assert abs(p)<=(1+2*radius*la.norm(W,2)*la.norm(G,2))**len(Y.T)+1.e-7
    values=la.eigvals(L,U@W@U.T)
    inside=[r for r in values if abs(r)<radius/4]
    assert len(inside)*log(4)<=len(Y.T)*log(1+2*radius*la.norm(W,2)*la.norm(G,2))+1.e-7
    print('size, rank, zeros, Jensen upper',d,Y.shape[1],len(inside),
         Y.shape[1]*log(1+2*radius*la.norm(W,2)*la.norm(G,2))/log(4))
# high frequencies in B and localization of the defect term.
m=np.indices((4,)*3).reshape(3,-1).T-2
x=m/4
n=len(x)
U=np.exp(2j*pi*x@m.T)/np.sqrt(n)
R=np.kron(U,np.eye(3))
p=la.norm(m,axis=1)
PL=R@la.block_diag(*[np.outer(k,k)/max(1.,k@k) for k in m])@R.conj().T
PT=np.eye(3*n)-PL
C=R@la.block_diag(*[1j*np.cross(k[None,:],np.eye(3)).T for k in m])@R.conj().T
assert la.norm(C@PL)<1.e-12
a=np.repeat(1+rng.random(n),3)
B=PT+PL*a
assert la.norm(la.inv(B),2)<70
D=np.block([[0*C,1j*C],[-1j*C,0*C]])
T=D-.8*np.diag(np.r_[np.ones(3*n),a])
idx=np.arange(0,6*n,9)
V=la.inv(T)[:,idx]
G=np.eye(6*n)[:,idx]
gi=la.block_diag(PL,PL)
S=la.block_diag(np.eye(3*n),B)
assert la.norm(gi@(S@V+G/.8))<1.e-11
for k in (.6,1.,1.8,2.4):
    lo=np.kron(U[:,p<=k],np.eye(3))
    X=la.block_diag(lo,lo)
    Y=S@V+gi@G/.8
    hi=Y-X@(X.conj().T@Y)
    assert la.norm(hi)<=la.norm(D@V)/k
    print('low rank, high error, bound',X.shape[1],la.norm(hi),la.norm(D@V)/k)
for f in (.02,1.,50,20000.):
    for t in np.linspace(0,10000,81):
        logeps=-t/64-log(1.e4*(1+f))
        assert 64*logeps+t<=-log(f)
        assert 70/f/(1-np.exp(logeps))+np.exp(logeps)/(1-np.exp(logeps))+1/f<=300/f
        assert 3*t/64+log(1+t)<=t/8+2.
# crossing-integral bound for a nonmonotone joint curve.
t=np.linspace(-1,1,30001)
g=np.array([t**2,.7-t**2,1/3+.25*t])
g=np.sort(g,axis=0)
for a,b in ((.1,.35),(.4,.5),(.03,.65)):
    A=abs(np.diff(np.clip(g,a,b),axis=1)).sum()
    y=np.linspace(a,b,30001)
    N=2*(y<1).astype(int)+2*(y<.7).astype(int)+((y>1/3-.25)&(y<1/3+.25))
    c=(b-a)*N.mean()
    assert abs(A-c)<.001
    print('clipped variation and integral count',A,c)
print('PASS')

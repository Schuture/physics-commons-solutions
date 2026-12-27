"""Small-dimensional numerical checks of the edge-count argument in bloch-tail.md."""
from itertools import product
import numpy as np
import scipy.linalg as la
from math import pi,log2,sqrt,ceil
rg=np.random.default_rng(81818)

def gvec(n):
    return rg.normal(size=(n,n))+1j*rg.normal(size=(n,n))

# Positive matrices normalize the summed response to the identity.
n=4;j=8
X=np.stack([gvec(n) for _ in range(j)])
B=X@X.conj().transpose(0,2,1)
a,Q=la.eigh(B.sum(axis=0))
Y=Q@np.diag(a**-.5)@Q.T.conj()
A=Y@B@Y
assert la.norm(A.sum(0)-np.eye(n))<1.e-12
V=la.norm((A@A).sum(0),2)
assert V<=max(map(lambda a:la.norm(a,2),A))+1.e-12
sums=np.array(list(product([-1.,1.],repeat=j)))
Y=np.linalg.eigvalsh
eig=Y((sums@A.reshape(j,-1)).reshape(-1,n,n))
for r in range(1,9):
    lhs=np.mean(np.sum(eig**(2*r),axis=1))
    bound=n*(pi*r*V)**r
    print('r, Rademacher trace, bound',r,lhs,bound)
    assert lhs<bound
# Test the trace bound per cell against normalized Bloch-level density.
for P in (4,6,8,12,18,36):
    grid=np.arange(P)/P
    dist=2-2*np.cos(2*pi*grid)
    h=(dist[:,None,None]+dist[None,:,None]+dist[None,None,:])
    density=np.mean(h<=.7)
    k=np.array(np.nonzero(h<=.7)).T/P
    amplitude=np.exp(2j*pi*k@np.array([2,3,1]))/P**1.5
    assert abs(np.vdot(amplitude,amplitude).real-density)<1.e-12
    assert density<=(sqrt(.7)/2+1/P)**3
    print('P, density near a quadratic edge',P,density)
# Almost arbitrary Hermitian mixing of low and distant modes.
minshift=1.e9
for it in range(300):
    f=rg.uniform(.1,10)
    F=f+1
    s=min(f/10,rg.uniform(.0001,.3))
    h=np.r_[0.,s/2,s,3*s,6*s,9*s]
    e=rg.random(len(h))**2
    U=la.qr(gvec(len(h)))[0]
    B=(U*(e*f*f))@U.T.conj()
    c=la.eigvalsh(B[:2,:2])[0]
    u=s*c/(512*F**2)
    ds=la.eigvalsh(np.diag((f+h)**2)+B)[0]**.5-f
    al=la.eigvalsh(np.diag((f-h)**2)-B)[-1]
    dl=f-max(0,al)**.5
    assert min(ds,dl)>u
    minshift=min(minshift,min(ds,dl)/u)
print('minimum ratio near vs guaranteed ordered shift',minshift)
# Pointwise response bound by residual on a positive trial subspace.
for i in range(100):
    C=gvec(8)
    lo=1+4*rg.random(8)
    hi=lo+5*rg.random(8)
    mid=.5*(lo+hi)
    def H(e):return C.conj().T@np.diag(1/e)@C
    k=la.eigvalsh(H(mid))**.5
    for e in (hi,lo):
        y,Z=la.eigh(H(e))
        y=y**.5
        f=rg.choice(y)
        gamma=min(abs(k-f))
        if gamma==0:continue
        sub=Z[:,abs(y-f)<=min(gamma/6,f)]
        resp=(C@sub).conj().T@np.diag((hi-lo)/256)@(C@sub)
        assert la.eigvalsh(resp)[0]>=gamma**2/4096
print('separated middle frequencies passed')
# Compare explicit exterior algebra principal symbols in the C^2 reduction.
def cross(a):
    x,y,z=a
    return np.array([[0.,-z,y],[z,0.,-x],[-y,x,0.]])
def sym(a,plus):
    G=np.zeros((8,8))
    G[1:4,0]=a
    G[4:7,1:4]=cross(a)
    G[7,4:7]=a
    return G+(1 if plus else -1)*G.T
eo=np.diag([1,0,0,0,1,1,1,0])
od=np.eye(8)-eo
for _ in range(60):
    k=rg.normal(size=3)
    v=rg.normal(size=3)
    p=sym(k,False)
    h=sym(v,True)
    mass=1j*rg.random()*(eo-od)
    V=-h@od+mass
    W=-h@eo+mass
    assert la.norm(p@p+np.eye(8)*(k@k))<1.e-12
    assert la.norm(p@V+W@p)<1.e-12
print('exterior symbols, scalar Laplacian and cancellation passed')
# A smooth Hermitian Bloch family with a multiple lower edge. Localized envelope
# expansion test K(k)=K(0)+k K'. First-order mixing via the complement.
K=-3*np.eye(5,dtype=complex)
K[0,0]=K[1,1]=2
D=gvec(5);D=.5*(D+D.T.conj());D[:2,:2]=0
w=np.zeros(5,complex);w[0]=1
w1=D@w/5
for L in (4,8,16,32,64,128):
    res=la.norm((K+D/L-2*np.eye(5))@(w+w1/L))
    assert abs(res*L**2-la.norm(D@w1))<1.e-9
    print('L corrected residual, L^2 times residual',L,res,L*L*res)
for ell in (12,31,60,400,700):
    for v in (0,5,30,90):
        r=100*(ell+v+1)
        assert 1+log2(10**6)+3*(v+ell)-2*r<=-100*ell
print('probability exponents passed')


"""A combined finite Fourier test of the two Schur complements.
We retain the low modes and every momentum reached from them by one
field multiplication, including all 14 fast envelopes and the slow
quadratic terms. A separate finite section on unshifted momenta tests P_*.
This is an algebra and numerical check, not a gap computation.
"""
import numpy as np
from numpy.linalg import norm
from scipy.sparse import coo_matrix, block_diag
from itertools import product
R=1.75
E=np.eye(3)
Z=(0,0,0)
def tupadd(p,q):
    return (p[0]+q[0],p[1]+q[1],p[2]+q[2])
def cross(v):
    x,y,z=v
    return np.array([[0,-z,y],[z,0,-x],[-y,x,0]])
def on(p):
    return (p@p-1)*E-np.outer(p,p)
def G(p):
    if p@p<=4:return E*0
    return (E-np.outer(p,p))/(p@p-1)
def add(C,p,a):
    C[p]=a+C.get(p,0)
def adj(A):return A.conj().T
def field(a,alpha,t,M):
    # Unshifted dictionaries in the reciprocal basis
    w={}
    for j in range(3):
        e=E[j].astype(int)
        v=a*(.19+.03j+.06j*j)*E[j]
        add(w,tuple(e),v)
        add(w,tuple(-e),v.conj())
    H={p:1j*R*np.diag(b*np.array(p)) for p,b in w.items()}
    V={p:E*h.trace()-2*h for p,h in H.items()}
    D={}; V2={}; ww={}; K=[{} for j in range(3)]
    for x,y in product(w,w):
        p=tupadd(x,y)
        m=np.outer(w[x],w[y])
        add(ww,p,m)
        add(V2,p,E*m.trace()-m)
        # D multiplication obtained independently by differentiating (37)
        mult=E*m.trace()+V[x]@H[y]-.5*R**2*np.dot(p,p)*m
        add(D,p,mult)
        for j in range(3):
            h=(V[x]+H[x])[:,j]
            k=np.outer(h,w[y])
            add(K[j],p,k-k.T)
    M0=D.copy()
    add(M0,Z,(11/15)*alpha**2*(t**2-1)*E)
    Y=[]; F={}
    # Unfiltered at the tested modes. All Y coefficients fit in flat part.
    for u in [*E.astype(int),*((1,j,k) for j,k in product([-1,1],repeat=2))]:
        v=np.array(u)
        s=1/np.sqrt(15) if v@v==1 else np.sqrt(9/40)
        B={}
        if v@v==1:
            i=np.argmax(v)
            for m in range(3):
                if m==i:continue
                for p,b in K[m].items():
                    f=b[i,m]/(2*s*alpha**2*t)
                    if abs(f)<1e-24:continue
                    assert p[m]==0 and max(abs(np.array(p)))*R*t<1/24
                    add(B,p,np.diag(E[m]*f))
        Y.append(B)
        for sign in [-1,1]:
            k=tuple(sign*v*M)
            add(F,k,alpha*s*E)
            for p,b in B.items():add(F,tupadd(k,p),1j*sign*alpha*b)
    y=max(sum(norm(m) for m in f.values()) for f in Y)
    return w,V,V2,ww,D,K,M0,F,y

class Section:
    def __init__(self,offset,low,all_modes):
        self.idx=idx=low+sorted(set(all_modes)-set(low))
        self.p=p=R*np.asarray(idx)+offset
        self.L=len(low)*3
        self.G=block_diag([G(x) for x in p],format="csr")
        self.pos={x:i for i,x in enumerate(idx)}
    def mul(self,f):
        A=next(iter(f.values()))
        n,m=A.shape
        entries=[]
        for k,c in f.items():
            dy,dx=np.nonzero(c)
            for j,x in enumerate(self.idx):
                i=self.pos.get(tupadd(x,k))
                if i is not None:
                    entries.extend((n*i+l,m*j+r,c[l,r]) for l,r in zip(dy,dx))
        a,b,v=zip(*entries)
        N=len(self.idx)
        return coo_matrix((v,(a,b)),shape=(n*N,m*N)).tocsr()
    def bd(self,m):
        return block_diag([m(x) for x in self.p],format="csr")
    def low(self,A):
        return A.tocsr()[:self.L,:self.L].toarray()
    def schur(self,F):
        n=self.L
        f=F[:,:n].toarray()
        # Evaluate the high block inverse without subtracting large
        # transverse eigenvalues from the longitudinal eigenvalue.
        B=self.G@f
        X=B
        for j in range(20):
            X=B-self.G@(F@X)
        resid=norm(B-X-self.G@(F@X))
        assert resid<1.e-13
        return self.low(self.bd(on)+F)-adj(f)@X

def test(alpha,skip,k):
    t=1/(R*skip)
    a=.012*alpha
    w,V,V2,ww,D,K,M0,F,y=field(a,alpha,t,skip)
    low=[p for p in product(range(-2,3),repeat=3) if norm(k+R*np.array(p))<=2]
    slow=[tupadd(p,d) for p,d in product(low,set(w)|set(V2)|{Z})]
    allx=slow+[tupadd(p,d) for p,d in product(low,F)]
    # Auxiliary form from the two curls, computed separately.
    H=Section(k,low,slow)
    C=H.bd(lambda p:1j*cross(p))
    crossw=H.mul({d:cross(b) for d,b in w.items()})
    P=crossw@C-C@crossw+H.mul(V2)
    Vop=H.mul(V)
    S=H.schur(P)
    grad=H.bd(lambda p:1j*p[:,None])
    wop=H.mul({d:b[:,None] for d,b in w.items()})
    A=grad@adj(wop)
    A0=H.low(A)
    G0=H.G
    J=H.bd(lambda p: E-np.outer(p,p))
    AU=A[:,:H.L]
    B=np.eye(H.L)+A0+A0@A0+H.low(-A@G0@Vop-.5*A@G0@adj(A)-.5*J@H.mul(ww))
    B+= (A[:H.L,H.L:]@AU[H.L:]).toarray()
    T=H.bd(on)
    P2=H.mul(D)+sum(H.mul(K[j])@H.bd(lambda p:1j*p[j]*E) for j in range(3))
    L=H.bd(lambda p:(E+2*np.outer(p,p))/15)
    Q=np.eye(H.L)-.5*(alpha*t)**2*H.low(L)
    comp=H.low(T+Vop+P2-Vop@G0@Vop)
    target=adj(B)@S@B
    err=norm(target-comp,2)
    # Fast electric operator on the expanded set of momenta.
    X=Section(k,low,allx)
    fast=X.mul(F)
    electric=X.mul(V)+X.mul(M0)+fast
    assert norm(X.low(fast))<1.e-25 and norm((electric-adj(electric)).data)<1.e-13
    actual=X.schur(electric)
    ret=X.low(fast@X.G@fast)
    approx=H.low(H.mul(M0)-P2+(alpha*t)**2*T@L)
    derr=norm(ret-approx,2)
    total=norm(actual-Q@target@Q,2)
    print(" low/slow/all modes",len(low),len(H.idx),len(X.idx),"alpha",alpha,"t",t,"y",y)
    print(" (38)/a^3",err/a**3,"(48)/(alpha^2*(t^3+t^2*y^2))",
          derr/(alpha**2*(t**3+t*t*y*y)),"joint error",total,"joint/alpha^3",total/alpha**3)
    assert err<50*a**3
    assert derr<100*alpha**2*(t**3+t**2*y**2)
    assert total<10*alpha**3+derr
    assert y<=1
if __name__=="__main__":
    for k in [np.array([0,0,-.75]),np.array([.34,.16,.1])]:
        print("quasi-momentum",k)
        for alpha,skip in [(.004,80),(.002,120),(.001,160)]:
            test(alpha,skip,k)


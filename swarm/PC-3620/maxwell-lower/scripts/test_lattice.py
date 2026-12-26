"""Finite checks for arbitrary supercells and the count in LATTICE.md."""
import numpy as np
from numpy.linalg import norm,inv,eigh,eigvalsh,det
from itertools import product
from math import log,pi
rng=np.random.default_rng(12321)

def phases():
    # A chain with a gap, perturb it once, compare restrictions (physical gauge)
    n=360
    j=np.arange(n)
    I=(j>=n//4)&(j<3*n//4)
    def h(t):
        A=np.diag((-1.)**j*.7+1.+.07*I).astype(complex)
        A[j[:-1],j[1:]]=A[j[1:],j[:-1]]=-1.
        A[0,-1]=-np.exp(-1j*t)
        A[-1,0]=-np.exp(1j*t)
        return A
    phi=[]
    for t in [0.,.1,2.,pi]:
        z,w=eigh(h(t))
        u=w[:,n//2-1]
        if phi:
            u=u*np.exp(1j*np.angle(np.vdot(u,phi[0])))
        phi.append(u)
        err=norm(u-phi[0])
        print("phase, tail, phase change",t,norm(u[abs(j-n//2)>.40*n]),err)
        assert err<1e-6
    return np.array(phi)
def quotient(J):
    d=round(abs(det(J)))
    M=np.rint(inv(J)*d).astype(int)
    classes={}
    dual={}
    for r in product(range(d),repeat=3):
        classes[tuple((M@r)%d)]=r
        dual[tuple((M.T@r)%d)]=r
    assert len(classes)==d and len(dual)==d
    k=inv(J.T)@np.array([.12,.33,-.41])
    G=np.array(list(dual))/d+k
    U=np.exp(2j*pi*np.array(list(classes.values()))@G.T)/np.sqrt(d)
    assert norm(U.conj().T@U-np.eye(d))<1.e-12
    return U
def inject(U,phi):
    d=len(U)
    Phi=phi[np.arange(d)%len(phi)]
    W=(U[:,None,:]*Phi.T[None,:,:]).reshape(-1,d)
    W0=(U[:,None,:]*phi[0][None,:,None]).reshape(-1,d)
    assert norm(W.T.conj()@W-np.eye(d))<1.e-12
    assert norm(W-W0,2)<=max(norm(x-phi[0]) for x in phi)+1.e-12
    # Actual diagonal choices and their approximation in the localized basis
    s=np.arange(d)%3
    left=s.repeat(phi.shape[1])[:,None]*W
    right=W@(U.conj().T@(s[:,None]*U))
    print("order, phase unitary error, local action error",d,norm(U.conj().T@U-np.eye(d)),norm(left-right,2))
    assert norm(left-right,2)<4e-6
def inertia(U):
    d=len(U)
    beta=.0001
    E=np.eye(3)
    V=np.kron(U,E)
    v0=np.ones(3)*np.sqrt((1-beta)/3)
    J0=-beta*E-np.outer(v0,v0)
    A=np.kron(np.eye(d),J0)
    for j in range(d):
        v=v0+rng.normal(size=3)*beta/1e4
        A[3*j:3*j+3,3*j:3*j+3]=(v@v-1)*E-np.outer(v,v)
    # small unitary mixing with complement
    m=len(A)
    X=rng.normal(size=(2*m,2*m))
    R=np.eye(2*m)+1.e-6*X
    u,s,h=np.linalg.svd(R)
    W=(u@h).astype(complex)
    W[:,:m]=W[:,:m]@V
    P=W[:,:m]
    K=W@np.block([[A,np.zeros_like(A)],[np.zeros_like(A),np.diag([25*beta,-25*beta]*(m//2)+[25*beta]*(m%2))]])@W.T.conj()
    count0=(eigvalsh(K)<0).sum()
    for r in range(2*d+1):
        z,h=divmod(r,2)
        D=np.zeros((2*m,2*m))
        D[:3*z,:3*z]=np.eye(3*z)
        if h:D[3*z+2,3*z+2]=1
        D*=10*beta
        B=K+D
        Y=P.conj().T@D@P
        assert norm(Y-V.conj().T@D[:m,:m]@V,2)<.01*beta
        x=eigvalsh(B)
        assert (x<0).sum()==count0-r
        assert np.min(abs(x))>.4*beta
    print("tested all shifts",0,2*d)
def transport():
    for j in range(30):
        U,_,V=np.linalg.svd(rng.normal(size=(3,3)))
        A=U@np.diag([.27,1.,1/.27])@V
        K=max(norm(A,2),norm(inv(A),2))
        H=2000
        M=np.rint(H*A)
        d=round(abs(det(M)))
        assert H**3/2<=d<=2*H**3
        T=H*A@inv(M)
        D=inv(T).T-np.eye(3)
        assert norm(D,2)<4*K/H
        p=rng.normal(size=3);q=(np.eye(3)+D)@p
        a=p/norm(p);b=q/norm(q)
        X=np.outer(b,a)-np.outer(a,b)
        R=np.eye(3)+X+X@X/(1+a@b)
        assert norm(R@a-b)<1e-12
        assert abs(norm(norm(q)*R-norm(p)*np.eye(3),2)-norm(p-q))<1e-10
        u=rng.normal(size=3);u-=a*(a@u)
        assert norm(np.cross(q,R@u)-np.cross(p,u))<=norm(p-q)*norm(u)+1e-10
    print("transport checks passed")
    # log scale arithmetic
    c=60*log(10)
    for k in [0.,4.,1e7,1e20]:
        n=1e16+12*k
        h=20*c+k/2+n/6
        m=n-3*h
        assert m-log(2)>1.e14 and m+log(3)<n
        assert 2+log(2)-40*c < -20*c
        assert 6*c+k/2-log(3)/3>0
        assert 26*log(10)+log(2)/12+5*c<6*c
        assert 6*c+k/8-n/24+log(n)/4<-1
        assert 10**(-15)*np.exp(0)<.01
    print("lattice scale checks passed")
if __name__=='__main__':
    phi=phases()
    for J in [[[2,1,0],[0,2,1],[0,0,1]],[[3,1,0],[2,0,1],[0,1,1]],[[2,1,0],[0,2,1],[1,0,2]]]:
        U=quotient(np.array(J));inject(U,phi);inertia(U)
    transport()

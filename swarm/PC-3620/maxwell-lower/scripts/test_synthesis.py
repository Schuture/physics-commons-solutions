"""Numerical finite-order checks of the fast-mode synthesis.
These small matrices use real directions. The proof chooses rational directions.
"""
import numpy as np
from itertools import combinations_with_replacement
from scipy.linalg import block_diag
from numpy.linalg import norm
rng=np.random.default_rng(174)
I=np.eye(3)
sym=[];skew=[]
for i,j in combinations_with_replacement(range(3),2):
    a=np.outer(I[i],I[j])
    sym.append((a+a.T)/np.sqrt(2+2*(i==j)))
    if i!=j:skew.append((a-a.T)/np.sqrt(2))
def G(n,p,t):
    q=n+t*p
    return (t*t*I-np.outer(q,q))/(q@q-t*t)
def jets(n,p,K,top=False):
    v=[-np.outer(n,n),-np.outer(n,p)-np.outer(p,n),
       -np.outer(p,p)+(0 if top else I)]
    v.extend([0*I for _ in range(K+1)])
    for k in range(K+1):
        if k>0:v[k]-=(2*n@p)*v[k-1]
        if k>1:v[k]-=(p@p-(not top))*v[k-2]
        v[k]/=n@n
    return v[:K+1]
def taylor():
    n=np.array([1.,-2.,1.]);p=np.array([.2,.96,-.15])
    for t in [.6,.3,.15]:
        K=5
        e=norm(G(n,p,t)-sum(t**j*v for j,v in enumerate(jets(n,p,K))))
        print("fast inverse t",t,"jet residual",e,"residual/t^6",e/t**6)
        assert e/t**6<1
        for j,u in enumerate(jets(-n,p,K)):
            assert norm(u-(-1)**j*jets(n,p,K)[j])<1e-12
def synthesis():
    K=3; num=26
    ns=rng.normal(size=(num,3));ns/=norm(ns,axis=1)[:,None]
    for k in range(K+1):
        # homogeneous polynomial values sampled on a unisolvent set
        L=(k+1)*(k+2)//2
        p=rng.normal(size=(L,3));p/=norm(p,axis=1)[:,None]
        A=np.empty((L,6 if k%2==0 else 3,num,6,6))
        for i,q in enumerate(p):
            for j,n in enumerate(ns):
                g=jets(n,q,k,True)[k]
                U=np.einsum('aij,jk,bkl->abil',sym,g,sym)
                U=U+(-1)**k*U.swapaxes(-1,-2)
                A[i,:,j]=np.einsum('abil,cil->cab',U,sym if k%2==0 else skew)
        A=A.reshape(-1,num*36)
        b=rng.normal(size=A.shape[0]);v,_,rank,s=np.linalg.lstsq(A,b,rcond=1e-12)
        print("order",k,"jet map rank",rank,"rows",len(A),"min singular",s[-1],"right inverse test",norm(A@v-b))
        assert rank==len(A) and norm(A@v-b)<1.e-9
    scales=np.arange(1.,K+2)
    b=(scales[None,:]**-np.arange(K+1)[:,None]).mean(axis=1)
    for i in range(1,7):
        v=np.linalg.solve((scales[None,:]+i/1e6)**-np.arange(K+1)[:,None],b)
        assert min(v)>.5/(K+1)
    print("shifted radial matching, last set of weights",v)
def iso():
    # Small spherical product quadrature for polynomial degrees <=8
    z,w=np.polynomial.legendre.leggauss(6)
    ns=[(t/24,np.array([np.sqrt(1-s*s)*np.cos(j*np.pi/6),
            np.sqrt(1-s*s)*np.sin(j*np.pi/6),s])) for s,t in zip(z,w) for j in range(12)]
    def S(p,k):
        R=np.zeros_like(I)
        for c,n in ns:
            v=jets(n,p,k)[k]
            R+=c*sum(a@v@a for a in sym)
        return R
    for k in range(5):
        p=np.array([.4,.3,.2]);q=p/norm(p);X=S(p,k)
        A=(np.trace(X)-q@X@q)*.5
        B=q@X@q-A
        err=norm(X-A*I-B*np.outer(q,q))
        assert err<1.e-11
        r=p@p
        L=(I-np.outer(p,p))*(A-S(I[0],k)[1,1])/(r-1)-B*np.outer(q,q)
        err2=norm(((r-1)*I-np.outer(p,p))@L-(X-S(I[0],k)[1,1]*I))
        print("order",k,"isotropy error",err,"division by free matrix error",err2)
        assert err2<1e-11

def schur():
    n=np.array([1.,2.,-1.]);p=np.array([.22,-.3,.8])
    U=(sym[2]+.3j*sym[3])
    def P(q):return (q@q-1)*I-np.outer(q,q)
    for t in [.32,.22,.13,.08]:
        # Two symmetric high shifts. Include the effects of the second shifts by
        # truncating to n indices -2,-1,0,1,2. Eliminate by a direct solve.
        v=t**2
        K=5
        H=block_diag(*(P(p+j*n/t) for j in range(-2,3))).astype(complex)
        for j in range(4):
            H[3*j+3:3*j+6,3*j:3*j+3]=-v*U
            H[3*j:3*j+3,3*j+3:3*j+6]=-v*U.conj()
        x=np.r_[0:6,9:15]
        V=H[np.ix_(x,np.arange(6,9))];D=H[np.ix_(x,x)]
        X=P(p)-V.conj().T@np.linalg.solve(D,V)
        Y=P(p).astype(complex)
        for nv,uv in [(n,U),(-n,U.conj())]:
            g=sum(t**j*u for j,u in enumerate(jets(nv,p,K)))
            Y-=v**2*uv.conj().T@g@uv
        err=norm(X-Y)
        print("elimination t",t,"residual / t^8",err/t**8)
        assert err<10*t**8
if __name__=='__main__':
    taylor();synthesis();iso();schur()


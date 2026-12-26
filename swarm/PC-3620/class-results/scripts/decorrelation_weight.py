"""Small tests of change of base label, weight comparisons, and correlation bounds."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from numpy.linalg import norm,eigh,svd
from scipy.linalg import block_diag
from sector_curved import rotation,frame
rng=np.random.default_rng(42855)
def herm(n):
    x=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    h=x+x.conj().T
    return h/norm(h,2)
def G(d,t):
    E,B=eigh(d)
    return (B/(t+abs(E)))@B.conj().T
def n(x):
    return np.minimum(1,svd(x,compute_uv=False)**2).sum()
def sqrtg(x):
    a,u=eigh(x)
    return (u*np.sqrt(np.maximum(a,0)))@u.conj().T
def check(v):
    N=5
    d=.012
    t=.0007
    l=.06
    s0=np.array([.0007,-.0002,.00035])
    y=np.array([-.00045,-.0006,.0005])
    p=np.array([1.,0.,0.])+rng.normal(size=(N,3))*[.01,.025,.025]
    M=herm(N)
    if v==2:M=np.kron(M,np.eye(3))
    P=p+s0+y
    def ref(p,s):
        E=((p+s)**2+2*(p+s)*y).sum(axis=1)-1
        if v==2:
            J=block_diag(*[rotation(q,s)@frame(q) for q in p])
            L=block_diag(*[rotation(q+s,y) for q in p])@J
        else:
            J=L=np.eye(N)
        D=np.diag(np.repeat(E,v))-d*J.conj().T@M@J
        return D,L
    a,U=ref(p,s0)
    g=G(a,t)
    g0=U@g@U.conj().T
    for w in [.0005,.005,.030]:
        avg=0.
        mx=0
        for z in np.linspace(-w,w,251):
            e=np.array([z,0.,0.])
            D,L=ref(P+e-(s0+e)-y,s0+e)
            B,K=ref(p,s0+e)
            assert norm(B-D)+norm(L-K)<1.e-12
            gb=G(B,t)
            assert norm(gb-g)<=norm(a-B,2)*norm(g)/t+1.e-9
            gx=K@gb@K.conj().T
            avg+=gx/251
            if z:
                ratio=norm(g0-gx)*t/norm(g)/abs(z)
                mx=max(mx,ratio)
        print('comp %d shift radius %.5g   avg norm*radius %.6g   tail ratio %.6g'%(v,w,norm(avg,2)*w,mx))
        assert norm(avg,2)*w<50*np.log(2/t) and mx<10
    W=herm(N*v)
    errs=[]
    for scale in [.001,.015,.1]:
        for i in range(40):
            H=a+scale*.3*herm(N*v)
            b=a+scale*herm(N*v)
            f,Hr,gr=[sqrtg(G(x,t)) for x in (a,H,b)]
            # M9 with unequal references
            num=n(Hr@(d*W)@Hr)
            den=n(f@(H-a)@f)+n(gr@(H-b)@gr)+n(f@(d*W)@gr)
            errs.append(num/den)
            def cnt(x,q):return np.count_nonzero(abs(eigh(x)[0])<q)
            assert cnt(a,t/3)<=cnt(H,t)+8*n(f@(H-a)@f)+1.e-10
            assert cnt(H,t)<=cnt(H-d*W,3*t)+8*n(Hr@(d*W)@Hr)+1.e-10
    print('largest count ratio %.5g'%max(errs))
    assert max(errs)<1.e5*np.log(2/t)**2
def corr():
    # Finite cyclic analogue, with slow operator having extra period 8
    N=256
    T=8
    x=np.arange(N)
    D=x[:,None]-x[None,:]
    X=2*np.pi*x/N
    F=np.exp(1j*np.outer(x,X))/np.sqrt(N)
    K=-2*np.cos(X)-.02
    V=.05*np.cos(2*np.pi*x/T)
    H=F@np.diag(K)@F.conj().T+np.diag(V)
    W=np.sin(2*np.cos(79*X)+3*np.cos(93*X))
    A=G(H,.006)
    C=np.mean([np.outer(np.roll(W,j),np.roll(W,j)) for j in x[::T]],axis=0)
    R=abs((D+N//2)%N-N//2)
    tag=np.max(C*(1+R))
    gtrace=np.trace(A@np.diag(W)@A@np.diag(W)).real/N
    assert abs(gtrace-np.sum(abs(A)**2*C)/N)<1.e-10
    assert gtrace<=np.sum(abs(A)**2*tag/(1+R))/N
    Z=np.array([np.exp(1j*a*X) for a in x])
    def shift(j):
        return A*np.outer(Z[j],Z[j].conj())
    for L in [2,6,11,17]:
        e=1+int(N/(4*np.pi*L))
        Y=Z[:e].mean(axis=0)
        M=np.mean([shift(i-j) for i in range(e) for j in range(e)],axis=0)
        Q=np.mean([A*np.exp(1j*D*(X[i]-X[j])) for i in range(e) for j in range(e)],axis=0)
        assert norm(M-Q)<1.e-9
        I=np.trace(A@M).real/N
        assert I<=norm(M,2)*np.trace(A).real/N+1.e-12
        assert np.sum(abs(A[R<=L])**2)/N<=2*I
        f=1+int(N/L)
        bound=np.mean([norm(shift(i)-A)**2/N for i in range(f)])
        tail=np.sum(abs(A[R>=L])**2)/N
        assert tail<=bound
        print('cyclic L %d local/(2I) %.5g  tail/bound %.5g'%(L,np.sum(abs(A[R<=L])**2)/N/(2*I),tail/bound))
    print('cyclic trace %.7g C scaled %.6g'%(gtrace,tag))
def ball():
    u=np.geomspace(1.e-4,1.e5,100000)
    b=3*(np.sin(u)-u*np.cos(u))/u**3
    assert min(b[u<=.5])>.8 and max(b[u>=10])<.04
    print('ball averages <.5 min %.5g and >=10 max %.5g'%(min(b[u<=.5]),max(b[u>=10])))
if __name__=='__main__':
    check(1); check(2);corr();ball()
    print('PASS')

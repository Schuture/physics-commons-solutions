"""Quadratic comparison, finite fields, and aliases. No spectral certificates."""
from uv_checks import symbols
import numpy as np
from numpy.linalg import norm
from scipy.linalg import eigh
np.set_printoptions(precision=7,linewidth=120)
rng=np.random.default_rng(643)
def lap(shape):
    t,k=[2*np.pi*np.fft.fftfreq(n) for n in shape]
    k,t=np.meshgrid(k,t)
    return 4*np.sin(k/2)**2+4*np.sin(t/2)**2
def operator(symbol):
    v=np.eye(symbol.size).reshape((*symbol.shape,-1))
    return np.fft.ifft2(np.fft.fft2(v,axes=(0,1))*symbol[:,:,None],axes=(0,1)).real.reshape(symbol.size,-1)
def bump(n,center):
    x=(np.arange(n)-center)/(.14*n)
    r=np.zeros(n)
    m=np.abs(x)<1
    r[m]=np.exp(-1/(1-x[m]**2))
    return r/r.sum()
def proj(shape,L,M=1,site=False):
    def A(n,size):
        q=np.zeros((n//size,n))
        c=size//2 if site else (size-1)/2
        for i in range(len(q)): q[i,i*size:(i+1)*size]=bump(size,c)
        return q
    return np.kron(A(shape[0],L*M),A(shape[1],L))
def test(n=3,L=4,M=2):
    qshape=(n*L*M,n*L)
    t,k=[2*np.pi*np.fft.fftfreq(i) for i in qshape]
    k,t=np.meshgrid(k,t)
    K=operator(symbols(k,t,.5/M)[-1])
    Q=proj(qshape,L,M,site=True)
    I=np.eye(len(Q))
    A=K+Q.T@Q
    P=np.linalg.solve(A,Q.T)
    K1=I-Q@P
    residual=np.max(abs(K@P-Q.T@K1))
    assert residual<1e-12 and np.max(abs(P.sum(axis=1)-1))<1e-11
    print("Q shape",Q.shape,"KP identity",residual,"min eigenvalue with pins",np.linalg.eigvalsh(A)[0])
    # Construct the canonical partial isometry with Moore-Penrose inverses to
    # test the energy identities on a finite period. It need not be local.
    def sqrt(H):
        h,a=eigh(H)
        return (a*np.sqrt(np.where(h>1e-12,h,0)))@a.T
    X,X1=sqrt(K),sqrt(K1)
    R=np.r_[X@P,K1]
    J=R@np.linalg.pinv(X1,rcond=1e-10)
    N=sqrt(I-J.T@J)
    err=[norm(J@X1-R),norm(N@X1),norm(J.T@J+N.T@N-I)]
    print("isometry errors",err)
    assert max(err)<1e-10
    for j in range(4):
        u,v=rng.normal(size=len(K)),rng.normal(size=len(I))
        z=rng.normal(size=len(I))
        b=np.r_[X@u,v-Q@u]
        assert norm(J.T@b-X1@v)<1e-11
        a=norm(b)**2-norm(X1@v)**2
        c=norm(b-J@z)**2+2*z@(X1@v)-z@z-norm(X1@v)**2+norm(N@z)**2
        print("completion difference",a-c,"unclipped lower bound slack",a)
        assert abs(a-c)<1e-10 and a>=-1e-11
def block_symbol(kmat,L,M=1,site=False):
    w,h=kmat.shape; w1=w//(L*M); h1=h//L
    y=bump(L*M,L*M//2 if site else (L*M-1)/2)
    x=bump(L,L//2 if site else (L-1)/2)
    z=np.zeros_like(kmat); z[:L*M,:L]=y[:,None]*x[None,:]
    top=np.abs(np.fft.fft2(z))**2
    u=kmat.copy()
    u[0,0]=1
    d=1+(top/u).reshape(L*M,w1,L,h1).sum(axis=(0,2))/(L*L*M)
    out=1/d; out[0,0]=0
    return out
def history(L=4,M=2):
    r=5
    n=2*L**r
    u=lap((n,n))
    k,t=np.meshgrid(np.fft.fftfreq(n)*2*np.pi,np.fft.fftfreq(M*n)*2*np.pi,sparse=True)
    q=symbols(k,t,.5/M)[-1]
    print("step, shape, ellipticity ratios, max abs history error")
    gaps=[]
    for j in range(r):
        q=block_symbol(q,L,M if j==0 else 1,j==0)
        u=block_symbol(u,L)
        h=lap(q.shape)
        z=q[h>0]/h[h>0]
        gaps.append(np.max(abs(q-u)))
        print(j+1,q.shape,min(z),max(z),np.max(abs(q-u)))
        assert min(z)>.001 and max(z)<10
    assert all(b<a for a,b in zip(gaps,gaps[1:]))
if __name__=='__main__':
    test()
    history()

"""Cubically symmetric cell, longitudinal elimination and spectral convergence tests."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from scipy.linalg import eigh
from numpy.linalg import norm,solve
from itertools import product
rng=np.random.default_rng(665234)
def modes(n):
    return np.array(list(product(range(-n,n+1),repeat=3)))
def form(k,side):
    return side**3*np.sinc(k*side).prod(axis=-1)
def calc(M,side,d):
    q=modes(M);r=q@q.T
    a=np.linalg.norm(q,axis=1)
    unit=q/(a+(a==0))[:,None]
    i=a>0
    p=np.eye(3)
    F=np.eye(len(q))+d*form(q[:,None]-q[None,:],side)
    Q=(unit@unit.T)*F+np.diag(~i)
    W=(F[:,~i]*unit)
    X=solve(Q,W)
    eps=(1+d*side**3)*p-W.T@X
    assert norm(eps-np.trace(eps)*p/3)<1.e-10
    fld=(a==0)[:,None,None]*p-unit[:,:,None]*X[:,None,:]
    out=(F@fld.reshape(len(q),-1)).reshape(-1,3,3)
    assert norm((out*unit[:,:,None]).sum(axis=1))<1.e-10
    assert norm(out[~i]-eps)<1.e-10
    assert norm(fld.reshape(-1,3).T@out.reshape(-1,3)-eps)<1.e-10
    assert 1-1.e-10<=eps[0,0]<=1+d*side**3+1.e-10
    return eps[0,0]
def cell():
    d=.43
    for n in [1,2,3]:
        vals=[calc(n,s,d) for s in np.linspace(0,1,11)]
        assert min(np.diff(vals))>0
        assert vals[0]==1. and abs(vals[-1]-1-d)<1.e-10
        print('cube cutoff',n,'scalar coefficients',np.round(vals,7))
def modes1(n):
    return np.arange(-n,n+1)
def band_test():
    # Exact Fourier coefficients of cubic inclusions with fixed sizes.
    d=.36
    eps=calc(2,.75,d)
    F=modes(2)
    M=len(F); j=np.all(F==0,axis=1)
    F0=np.eye(M)+d*form(F[:,None]-F[None,:],.75)
    val=0
    U=np.kron(F0,np.eye(3))
    for N in [4,10,40,170]:
        point=np.array([.62,-.23,.87])
        # Nonorthogonal reciprocal vectors converging to the coordinate directions.
        Q=N*np.eye(3)+np.array([[.13,.02,.15],[.01,-.21,-.02],[-.32,-.3,.18]])
        q=point+F@Q
        K=np.stack([(p@p)*np.eye(3)-np.outer(p,p) for p in q])
        L=np.einsum('ij,ikl->ikjl',np.eye(M),K).reshape(3*M,3*M)
        w=eigh(L,U,eigvals_only=True,subset_by_index=(M,M+1))
        predicted=point@point/eps
        val=max(abs(w-predicted))
        unit=q/norm(q,axis=1)[:,None]
        W=np.eye(3)-np.outer(unit[j][0],unit[j][0])
        H=np.linalg.solve((unit@unit.T)*F0,(F0[:,j]*unit)@W)
        K=F0[j][:,j][0,0]*W-W@(F0[j]@np.einsum('ij,ik->ijk',unit,H).reshape(M,-1)).reshape(3,3)
        print('separation',N,'eigen error %.7g zero-mode error %.7g'%(val,norm(K-eps*W)))
    assert val<.0005
def variable():
    # A piecewise-constant slow dependence. Observe the product limit under oblique rounding.
    # The test uses a one-dimensional slow coordinate and truncated fast Fourier modes.
    q=modes(1);m=len(q);i=np.all(q==0,axis=1)
    z=modes1(2)
    V=np.repeat(q,len(z),axis=0); Z=np.tile(z,len(q))
    G=V[:,None]-V[None,:]; R=Z[:,None]-Z[None,:]
    B,D=.78,.42
    band=.35*np.sinc(.35*R)
    X=.48*(band*form(G,B)+((R==0)-band)*form(G,D))
    assert norm(X,2)<=.48
    zero=np.all(V==0,axis=1)
    P=np.array([.34,.45,.58])+Z[:,None]*np.array([.34,.01,-.08])
    g=np.eye(len(V))+X
    k=zero.sum()
    def weights(U):
        unit=U/norm(U,axis=1)[:,None]
        # Electromagnetic longitudinal elimination with variable background
        v=unit[zero]
        E=np.eye(3)-v[:,:,None]*v[:,None,:]
        a=(g[:,zero,None]*unit[:,None,:])
        W=np.einsum('ijk,jkl->ijl',a,E).reshape(len(V),-1)
        C=W.T@solve(g*(unit@unit.T),W)
        return np.kron(g[zero][:,zero],np.eye(3))-C
    K=weights(np.where(zero[:,None],P,V))
    prev=1.
    for N in [8,16,128,1024]:
        A=P+V@(N*np.eye(3)+np.array([[.3,.2,0.],[0.,.5,-.2],[.1,.4,.3]]))
        E=norm(weights(A)-K)
        assert E<prev
        prev=E
        print('slow modulation separation %4d error %.8g'%(N,E))
    # check the strong variation bound for multiplications of a low packet
    n=71
    h=rng.normal(size=n)+1j*rng.normal(size=n)
    b=np.zeros(n,complex)
    b[:8]=rng.normal(size=8)+1j*rng.normal(size=8)
    f=np.fft.ifft(b)*n
    assert norm(h*f)<=np.sqrt(8)*norm(b)*norm(h)
def shifted():
    # Weak evaluation of indicator of a product cube with an arbitrary slow size function.
    n=65; u=2*np.pi*np.arange(n)/n
    x,y,z=np.meshgrid(u,u,u,indexing='ij')
    s=.54+.19*np.sin(x)+.18*np.sin(3*y+z)
    phi=lambda x:abs((x/(2*np.pi)+.5)%1-.5)
    for k in [7,17,22]:
        a=k*x+y; b=k*y-z;c=k*z+x
        level=2*np.maximum.reduce([phi(a),phi(b),phi(c)])
        ind=(level<s)*1.
        exact=(s**3).mean()
        print('graph sampler',k,'empirical %.6f predicted %.6f'%(ind.mean(),exact))
        assert abs(ind.mean()-exact)<.01
if __name__=='__main__':
    cell();band_test();variable();shifted();print('PASS')

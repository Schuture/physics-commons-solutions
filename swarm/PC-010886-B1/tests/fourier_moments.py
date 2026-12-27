"""A12. Compare inhomogeneous field derivatives with Fourier averages, and test absolute Fourier sums."""
import os
for v in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):os.environ[v]="1"
from itertools import product
import numpy as np
def check(N,d):
    X=list(product(range(N),repeat=d))
    n=len(X)
    edges=[(j,X.index((*x[:a],(x[a]+1)%N,*x[a+1:]))) for j,x in enumerate(X) for a in range(d)]
    s=np.array(list(product((1.,-1.),repeat=n)))
    E=sum(s[:,i]*s[:,j] for i,j in edges)
    beta=.13+.015j
    w=np.exp(beta*E)
    w/=w.sum()
    G=(w*s[:,0])@s
    modes=np.fft.fftn(G.reshape((N,)*d))
    for y in X:
        h=np.exp(2j*np.pi*np.array(X)@y/N)
        a=w@((s@h)*(s@np.conj(h)))/n
        assert abs(a-modes[y])<1.e-11
    D=np.linalg.norm(np.minimum(X,N-np.array(X)),axis=1)
    for q in (.3,1,2,5.9):
        F=D**q
        fourier=np.fft.ifftn(F.reshape((N,)*d))
        assert abs(F@G-(modes*fourier).sum())<1.e-10
        assert abs(F@G)<=abs(modes).max()*abs(fourier).sum()+1.e-10
    print('Field Hessian and Fourier norm checks',N,d,'max modulus %.6f'%abs(modes).max())
def bump(x):
    # compact, with five continuous derivatives
    return np.maximum(1-x*x,0)**6
def scale(S,q):
    n=4*S
    v=(np.arange(n)-n//2)**2/S**2
    r=np.sqrt(v[:,None,None]+v[None,:,None]+v[None,None,:])
    f=r**q*bump(2*(r-1))
    norm=abs(np.fft.ifftn(f)).sum()
    assert norm<10
    return norm
check(2,3)
check(3,2)
for q in (.5,2,3.2):
    print('3d absolute Fourier sums, q',q,'S=2,4,8,16,32',*[round(scale(s,q),5) for s in (2,4,8,16,32)])

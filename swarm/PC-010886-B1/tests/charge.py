"""Small checks for the Ward identity, trace norm and shell determinant."""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
from itertools import product
import numpy as np
from math import prod
def cube(n):
    return np.array(list(product([1,-1],repeat=n)),dtype=int)
def check_layer(n,b,d):
    X=cube(n)
    v=(X[:,1:]*X[:,:-1]).sum(axis=1)
    T=np.exp(b*(X@X.T+(v[:,None]+v[None,:])/2))
    K=np.linalg.matrix_power(T,d)
    for m in range(1,n+1):
        for u in range(2**(n-m)):
            L=K[:,u::2**(n-m)]
            for a,h in product(L,repeat=2):
                R=np.outer(a,h)/(a@h)
                r=max(np.linalg.svd(R,compute_uv=False))
                q=a/h
                assert r<=np.cosh(.5*np.log(q.max()/q.min()))+1e-11
    t,U=np.linalg.eigh(T);T/=t[-1];t/=t[-1];omega=U[:,-1]
    H=-(U*np.log(t))@U.T
    for y in (X[:,0],X[:,0]*X[:,1]):
        A=np.diag(y-(omega**2@y))
        for r in (2,3,4):
            f=lambda s:sum((U.T@A@omega)**2*(t**s))
            v=omega@A@np.linalg.matrix_power(T,r)@(A@H-H@A)@omega
            assert abs(v-(f(r+1e-5)-f(r-1e-5))/2e-5)<1e-8
    # Matrix of the layer conditional expectation in orthonormal bases is T.
    # Slice the odd and centered even sectors. Check second compound and its iteration.
    n2=len(t)
    for sg in (1,-1):
        V=np.eye(n2)[:,:n2//2]
        V=(V+sg*V[::-1])/np.sqrt(2)
        if sg==1: V=V-omega[:,None]*(omega@V)[None,:]
        Q=np.linalg.svd(V,full_matrices=False)[0][:,:n2//2-int(sg==1)]
        A=Q.T@T@Q
        tr=np.linalg.svd(A,compute_uv=False)
        for j in range(30):
            K,L=[np.linalg.qr(rng.normal(size=(len(A),2)))[0] for _ in range(2)]
            assert abs(np.linalg.det(K.T@np.linalg.matrix_power(A,d)@L))<=prod(tr[:2])**d+1e-12
    print(n,'sites, exponent',d,', norm, contact and area tests passed')
def check_diff():
    n=13
    shape=(n,n,n)
    tau=lambda a,i,t:np.roll(a,-t,axis=i)
    delta=lambda a,i:(tau(a,i,1)-tau(a,i,-1))/2
    def smooth(a,skip=-1):
        for i in range(3):
            if i!=skip:a=(2*a+tau(a,i,1)+tau(a,i,-1))*.25
        return a
    I=rng.normal(size=(3,3)+shape)
    B=np.zeros_like(I)
    f=rng.normal(size=shape)
    w=[delta(f,j) for j in range(3)]
    for i,j in product(range(3),repeat=2):
        B[i,j]=-smooth((I[i,j]+tau(I[i,j],i,-1))/2,i)
    R=(B+B.swapaxes(0,1))*.5
    lhs=sum(np.sum(delta(w[j],i)*R[i,j]) for i,j in product(range(3),repeat=2))
    rhs=sum(np.sum((I[i,j]-tau(I[i,j],i,-1))*smooth(w[j])) for i,j in product(range(3),repeat=2))
    assert abs(lhs-rhs)<1e-10
    f=sum((x-n//2)**2 for x in np.indices(shape))/2
    for i,j in product(range(3),repeat=2):
        assert (delta(delta(f,i),j)[2:-2,2:-2,2:-2]==int(i==j)).all()
    print('symmetric second differences and sum by parts passed')
def check_gram():
    for h in (1.01,1.28,1.6,3.):
        d=3
        # P_i P_j on a scalar. Norm matrix from the fourth derivatives
        # in the two insertion variables of the reflected 2-point kernel.
        gram=np.array([[4*h*(h+1)*(2*int(i==j))-4*h for j in range(d)] for i in range(d)])
        assert abs(gram.sum()-8*d*h*(h+.5*d*-1+1))<1.e-10
        assert min(np.linalg.eigvalsh(gram))>0
    print('trace descendant on scalar, positive norm passed')
if __name__=='__main__':
    rng=np.random.default_rng(12722)
    for n,d in ((3,1),(4,2),(5,4)):check_layer(n,.22,d)
    check_diff()
    check_gram()

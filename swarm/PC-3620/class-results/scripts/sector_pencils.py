"""Tests of one- and two-parameter spectral averaging, with velocity degeneracy diagnostics."""
import os
for item in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[item]='1'
import numpy as np
from scipy.linalg import eigh
rng=np.random.default_rng(7635)
def herm(n):
    Z=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    return (Z+Z.T.conj())*.04

def check(N,M,angle):
    A=2+rng.uniform(-.15,.15,N)
    B=rng.uniform(-.09,.09,N)*np.sin(angle)
    C=2*np.cos(angle)+rng.uniform(-.15,.15,M)
    D=2*np.sin(angle)+rng.uniform(-.06,.06,M)*np.sin(angle)
    h=A[:,None]*D-B[:,None]*C
    assert np.min(h)>np.sin(angle)
    X=herm(N)
    Y=herm(M)
    F=rng.normal(size=(N,M))+1j*rng.normal(size=(N,M))
    lim=np.sum(abs(F)**2/h)
    print('pencils',N,M,'angle',angle,'min determinant',np.min(h),'Bessel upper',lim)
    for j in range(3):
        e,f=rng.normal(size=2)*.12
        X0=X-e*np.eye(N)
        Y0=Y-f*np.eye(M)
        # X is on the left index. The second operator is transposed under vectorization.
        J=np.diag(h.ravel())
        L=-np.kron(X0,np.diag(D))+np.kron(np.diag(B),Y0.T)
        R=-np.kron(np.diag(A),Y0.T)+np.kron(X0,np.diag(C))
        s,V=eigh(L,J)
        t=(V.T.conj()@R@V).diagonal().real
        errB=np.linalg.norm(V.T.conj()@J@V-np.eye(N*M))
        errL=np.linalg.norm(R@V-h.ravel()[:,None]*V*t)
        z=[]
        values=[]
        for i in range(N*M):
            U=X0+np.diag(s[i]*A+t[i]*B)
            W=Y0+np.diag(s[i]*C+t[i]*D)
            u,T=eigh(U)
            w,S=eigh(W)
            p=T[:,np.argmin(abs(u))]
            q=S[:,np.argmin(abs(w))]
            assert min(abs(u))+min(abs(w))<1.e-9
            J1=np.linalg.det([[abs(p)**2@A,abs(p)**2@B],[abs(q)**2@C,abs(q)**2@D]])
            J2=abs(p)**2@h@(abs(q)**2)
            assert abs(J1-J2)<1.e-12
            z.append(np.kron(p,q.conjugate())/np.sqrt(J1))
            values.append(abs(p.conj()@F@q)**2/J1)
        z=np.array(z).T
        errJ=np.linalg.norm(z.T.conj()@J@z-np.eye(N*M))
        print('    weight orthogonality error %.3g generalized eigenvector residual %.3g Bessel relative error %.3g'%
              (errJ,errL,abs(sum(values)/lim-1)))
        assert sum(values)<=lim*(1+1.e-9) and max(errB,errL,errJ)<1.e-8
    # Numerical integration over the actual two parameter plane in a finite box.
    m=400
    a,b=.095,.081
    width=.38
    points=(np.arange(m)+.5)*2*width/m-width
    r=0.
    for x in points:
        U=X+np.eye(N)*(A*x+B*points[:,None])[:,None,:]
        W=Y+np.eye(M)*(C*x+D*points[:,None])[:,None,:]
        u,T=np.linalg.eigh(U)
        w,S=np.linalg.eigh(W)
        Z=T.swapaxes(-2,-1).conj()@F@S
        r+=(abs(Z)**2*(abs(u[:,:,None])<=a)*(abs(w[:,None,:])<=b)).sum()
    r*=(2*width/m)**2
    print('    direct mesh integral / full upper',r/(4*a*b*lim))
    assert r/(4*a*b*lim)<1.005
    # One parameter version, independent eigenvalue averaging.
    axis=np.linspace(-1,1,10001)
    w,U=np.linalg.eigh(X+np.eye(N)*(axis[:,None]*A)[:,None,:])
    overlap=(abs(U.swapaxes(-1,-2).conj()@F)**2).sum(axis=-1)
    value=(overlap*(abs(w)<a)).sum()*(axis[1]-axis[0])
    theory=2*a*np.sum(abs(F)**2/A[:,None])
    print('    one-parameter mesh value / upper',value/theory)
    assert value/theory<1.005

if __name__=='__main__':
    for dims in ((2,3,.093),(4,5,.88),(5,4,2.79)):
        check(*dims)
    print('Collinear scalar pencils X=x and Y=-x on [-1,1]^2')
    for a in [.1,.01,.001]:
        print('    a=b',a,'joint area/(4ab)',1/a)
    print('PASS')

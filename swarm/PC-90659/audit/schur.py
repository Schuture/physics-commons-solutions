"""Numerical checks of the finite complex matrix inequality used in P6."""
import numpy as np
from scipy.linalg import eig
from graph import close
from math import log
rng = np.random.default_rng(432770)
def tri(A):
    if not len(A):
        return A
    z,V=eig(A)
    v=V[:,0].copy()
    if abs(v[0]-1)<.25:
        v=-v
    e=np.eye(len(A),dtype=complex)[:,0]
    d=e-v
    U=np.eye(len(A))-np.outer(d,d.conj())/(1-v[0].conj())
    close(U.conj().T@U,np.eye(len(A)))
    close(U@e,v)
    B=U.conj().T@A@U
    if len(A)>1:
        U[:,1:]=U[:,1:]@tri(B[1:,1:])
    return U
def scalar(x,y):
    if 1+x==0: return
    val=log(abs(1+x))-(x-x*x/2).real
    assert val<=2*abs(x)**2*min(1,abs(x))+1e-12
    assert log(abs(1+x))-(x-y/2).real<=2*abs(x*y)+3*abs(x*x-y)+1e-12
def main():
    count=0
    for n in [1,2,5,9]:
        for t in range(100):
            def generate():
                z=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
                return z*10**rng.uniform(-4,2)
            A,E=generate(),generate()
            if t%3==0: A[n//2:,:]=0; A[:,:n//2]=0
            if t%5==0: E[:]=0
            J=A+E
            U=tri(J)
            C=U.conj().T@J@U
            assert np.linalg.norm(np.tril(C,-1))<1e-9
            Y=U.conj().T@A@A@U
            x=np.diag(C)
            y=np.diag(Y)
            for a,b in zip(x,y):
                scalar(a,b); count+=1
            d=np.linalg.norm
            s=np.sum(abs(x*x-y))
            assert s<=(d(J)+d(A))*d(E)+1e-8
            bound=6*(d(A@A)+d(E))*(d(A)+d(E))
            assert np.linalg.slogdet(np.eye(n)+J)[1] <= (np.trace(J-A@A/2)).real+bound+1e-9
    print("unitary reductions, diagonal estimates and determinant upper bound",400,count)
    for t in range(4000):
        z=10**rng.uniform(-8,3)*np.exp(2j*np.pi*rng.random())
        w=z*z+10**rng.uniform(-9,1)*np.exp(2j*np.pi*rng.random())
        scalar(z,w)
    print("additional scalar samples",4000)
    print("PASS (numerical only)")
if __name__=="__main__":
    main()


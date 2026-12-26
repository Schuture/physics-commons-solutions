"""Dual transfer, complex flux and block norm tests for the thermal decay bound."""
import numpy as np
from checkerboard_checks import spatial
from scipy.linalg import eigvalsh,expm,schur,eigh
from math import asinh,log,cosh
from uv_checks import heisenberg
from doubling_checks import basis,tmat
from itertools import product
from functools import reduce

def mass(a):
    x=asinh(1/a)
    return x-a*(cosh(x)-1)
def spec(b,J,T):
    K,z=spatial(b,J,T/J)
    w=eigvalsh(K)[::-1]
    m=max(eigvalsh(K[np.ix_(z==1,z==1)]))
    m0=max(eigvalsh(K[np.ix_(z==0,z==0)]))
    assert abs(w[1]-m)<1.e-10*w[0]
    assert abs(w[0]-m0)<1.e-10*w[0]
    T0=T*b/2*(1+b/2)
    assert mass(T0)>=1/(4*(1+T0))
    # The desired spectral inequality is a limit statement as J grows.
    print("dual b,J,T",b,J,T,"inverse length, target in limit",-.5*log(w[1]/w[0]),mass(T0))
def angular(b,n,T):
    S=b/2
    H=heisenberg(S,n).real.toarray()
    E=eigvalsh(H)
    r=np.arange(len(H))[:,None]//(b+1)**np.arange(n)%(b+1)
    i,j=np.where(abs(H-np.diag(H.diagonal()))>1.e-11)
    delta=((r[i]-r[j])@np.arange(n))%n
    assert set(delta)==set([1,n-1])
    a=T*S*(S+1)
    for u in [.13,.5,asinh(1/a)]:
        A=H.copy()
        A[i,j]*=np.exp(np.where(delta==1,u,-u))
        cap=n*S*(S+1)*(cosh(u)-1)
        assert np.linalg.norm((A+A.T)*.5-H,2)<=cap+1.e-10
        Q,U=schur(-T*A,output='complex')
        d=np.diag(Q).real
        v=-T*np.diag(U.conj().T@H@U).real
        assert max(d-v)<=cap*T+1.e-8
        Z=np.exp(-T*E).sum()
        q=expm(-T*A).trace()/Z
        assert abs(q-np.exp(np.diag(Q)).sum()/Z)<1.e-7*max(1.,q)
        assert np.exp(v).sum()<=Z*(1+1.e-10)
        assert log(q)<T*cap+1.e-8
        print("b,n,T,u",b,n,T,u,"log ratio, bound",log(q),T*cap)

def columns(S,t,J,k,seed):
    T=tmat(S,t,J);M=basis(S)
    d=int(2*S+1)
    rng=np.random.default_rng(seed)
    O=rng.normal(size=(d**k,d**k))+1j*rng.normal(size=(d**k,d**k))
    O/=np.linalg.norm(O,2)
    r=np.array(list(product(range(4),repeat=J)))
    B=np.empty((len(r),len(r),d,d),complex)
    for i,x in enumerate(r):
        for j,y in enumerate(r):
            B[i,j]=0
            if np.any(x*y):continue
            B[i,j]=reduce(np.matmul,[M[h] for h in x+y])*(t/J)**(np.count_nonzero(x+y)/2)
    if k==1:
        ins=lambda O:np.einsum('ab,ijba->ij',O,B)
    if k==2:
        ins=lambda O:np.einsum('abcd,imca,mjdb->ij',O.reshape((d,)*4),B,B,optimize=True)
    assert abs(ins(np.eye(d**k))-np.linalg.matrix_power(T,k)).max()<1.e-9
    F=ins(O)
    tr=np.diag((-1.)**np.arange(d))[:,::-1]
    tr=reduce(np.kron,[tr]*k)
    P=np.arange(d**k)
    if k==2:P=P.reshape(d,d).T.ravel()
    rev=(tr@O.conj()@tr.T)[np.ix_(P,P)]
    assert abs(ins(rev)-F.conj().T).max()<1.e-10
    w,U=eigh(T)
    i=np.argmax(abs(w));W=abs(w[i]);v=U[:,i]
    R=np.delete(abs(w),i).max()/W
    for d0 in [1,2,4]:
        g=np.linalg.matrix_power(T/W,d0)-(w[i]/W)**d0*np.outer(v,v)
        err=abs(v@F@g@F.conj().T@v)
        assert err<=np.linalg.norm(F,2)**2*R**d0+1.e-11
    print("matching S,t,J,sites",S,t,J,k,"insertion norm ratio, mass",np.linalg.norm(F,2)/W**k,-log(R))

if __name__=="__main__":
    for b,J in [(1,1),(1,2),(1,3),(1,4),(2,1),(2,2),(3,1),(4,1)]:
        for T in [.4,1.,2.25]:spec(b,J,T)
    for b,n in [(1,6),(1,8),(2,4),(3,4)]:
        for T in [.5,1.25]:angular(b,n,T)
    for S in [.5,1]:
        for k in [1,2]:columns(S,.37,2,k,k+83)
    for a in np.geomspace(.01,1.e6,200):
        assert mass(a)>=1/(4*(1+a))


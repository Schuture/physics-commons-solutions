"""Unitary, order and graph tests for a matrix description across a site cut."""
import numpy as np
from itertools import combinations, permutations
from math import comb
from scipy.linalg import polar,expm
from winding_checks import ground

def ground_checks(b,m):
    n=2*m
    r,p,_,_=ground(b,n)
    p/=np.prod([np.array([comb(b,j) for j in range(b+1)])[t] for t in r.T],axis=0)**.5
    p/=np.linalg.norm(p)
    u=np.zeros((b+1)**n)
    u[r@((b+1)**np.arange(n-1,-1,-1))]=p*(-1.)**r[:,::2].sum(1)
    z=b/2-r
    corr=(p**2*z[:,0])@z
    assert np.min(corr*(-1.)**np.arange(n))>0
    G=-corr[(1+np.arange(m)[:,None]+np.arange(m))%n]
    assert np.max(abs(corr[2:-1]))<-corr[1]
    assert np.linalg.eigvalsh(G)[0]>1.e-11
    U=u.reshape([b+1]*n).transpose(list(range(m))+list(range(n-1,m-1,-1)))
    M=U.reshape((b+1)**m,-1)
    V=np.array([[(-1)**i if i+j==b else 0 for j in range(b+1)] for i in range(b+1)])
    W=np.array([[1.]])
    for _ in range(m): W=np.kron(W,V)
    F=M@W*np.sign(np.trace(M@W))
    assert np.linalg.norm(F-F.T)<1.e-10
    d=np.linalg.eigvalsh(F)[0]
    assert d>-1.e-11
    print("b,m",b,m,"minimum mirror, Gram eig, correlation slack",d,np.linalg.eigvalsh(G)[0],-corr[1]-np.max(abs(corr[2:-1])))
    return corr

def graph(c):
    n=len(c)
    m=n//2
    def classes(A,B):
        d={}
        for a in sorted(A):
            N=tuple(sorted(B & {(a-1)%n,(a+1)%n}))
            if N: d.setdefault(N,[]).append(a)
        return list(d.values())
    wanted=set();found=set();visited=0;passing=0;twins=0
    def C(X,Y):return np.array([[sum((x-y)%n in (1,n-1) for x in a for y in b) for b in Y] for a in X])
    def G(X,Y):return np.array([[-sum(c[(x-y)%n] for x in a for y in b) for b in Y] for a in X])
    for a in combinations(range(1,n),m-1):
        A={0}|set(a); B=set(range(n))-A
        X=classes(A,B);Y=classes(B,A)
        if sum((i+1)%n not in A for i in A)==1:wanted.add(a)
        if len(X)!=len(Y):continue
        for k in permutations(Y):
            if list(map(len,X))!=list(map(len,k)):continue
            visited+=1
            if max(map(len,k))>1:twins+=1
            T=G(X,k)
            if min(T.diagonal())<=0 or np.max(abs(T-T.T))>1.e-10:continue
            if np.linalg.eigvalsh(T)[0]<-1.e-9:continue
            h=C(X,k)
            if np.any(h!=h.T):continue
            passing+=1
            # a match must extend by reflection along the entire ring
            x=X[0][0]; y=k[0][0]
            assert np.array_equal(h,np.eye(len(X)))
            if all((x+y-i)%n in B for i in A) and all((x+y-z[0])%n==w[0] for z,w in zip(X,k)):
                found.add(a)
                assert sum(map(len,X))==2
    print("n, tested, with twins, pass local, pass reflection",n,visited,twins,passing,len(found))
    assert wanted==found

def polar_check():
    rng=np.random.default_rng(122)
    for n in [2,4,9]:
        rand=lambda:rng.normal(size=(n,n))+1.j*rng.normal(size=(n,n))
        V=polar(rand())[0]
        p=rand();p=p.conj().T@p+np.eye(n)
        A=V@p
        # Pick a Hermitian PSD F commuting with p.
        M=(p@p)@V.conj().T
        def J(B,x):
            return B.conj().T@x.conj().T@np.linalg.inv(B)
        assert np.linalg.norm(J(A,M)-M)<1.e-9
        I=J(A,J(A,rand()))
        mats=np.eye(n*n,dtype=complex).reshape(-1,n,n)
        k=lambda B:np.column_stack([J(B,x).ravel() for x in mats])
        err=np.linalg.norm(polar(k(A))[0]-k(V))
        assert err<1.e-9 and np.linalg.norm(J(V,M)-M)<1.e-9
        assert np.linalg.eigvalsh(M@V)[0]>0 and np.linalg.eigvalsh(M@A)[0]>0
        print("polar test dim, residual",n,err)

if __name__=="__main__":
    polar_check()
    for b,m in [(1,3),(1,4),(1,5),(1,6),(2,3),(2,4),(2,5),(3,3),(3,4),(4,3)]:
        c=ground_checks(b,m)
        if b==1:graph(c)


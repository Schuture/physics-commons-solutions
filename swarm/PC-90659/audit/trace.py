"""Trace reflection and shifted transfers in L4.2. All tests are numerical."""
from itertools import combinations
from math import sqrt,log
import numpy as np
from numpy.linalg import norm,det,eigh
from numpy.polynomial.hermite import hermgauss
rng=np.random.default_rng(90659952)

def star(A):return A.conj().T
def word(B,Cs):
    Y=np.eye(len(B))
    for C in Cs:Y=Y@B@C
    return Y
def reflection():
    ratios=[]
    for n in (1,3,11):
        I=np.eye(n)
        def random(): return rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
        for m in range(1,11):
            for j in range(50):
                B=random()
                B=B+star(B)
                B/=norm(B,2)
                L=[random() for _ in range(2*m)]
                L=[X/norm(X,2) if j else I for X in L]
                def reflected(L):
                    w=L[:-1]
                    return w+[I]+[star(X) for X in w[::-1]]+[I]
                X,Y=L[:m],L[m:]
                P=abs(np.trace(word(B,L)))
                Z=np.trace(np.linalg.matrix_power(B,2*m)).real
                A,D=[np.trace(word(B,reflected(h))).real for h in (X,Y)]
                assert abs(A-norm(word(B,X[:-1])@B)**2)<1e-11
                assert P**2<=A*D+1e-11
                assert P<=Z+1e-11
                if n>1 and j:
                    ratios.append(P/Z)
    print("reflection, Cauchy and trace bound: 1500 passed, max nontrivial ratio",max(ratios))

def exterior(A):
    labels=[s for j in range(len(A)+1) for s in combinations(range(len(A)),j)]
    return np.array([[det(A[np.ix_(u,v)]) if len(u)==len(v) else 0. for v in labels] for u in labels])

def shift():
    t,v=hermgauss(6)
    v/=sqrt(np.pi)
    t*=sqrt(2)
    K=np.array([[.7,-.3],[-.3,-.4]])
    X=np.diag([1.,-1.])
    for h in (.05,.01,.002):
        a=np.eye(2)-h*K
        def B(f):
            def mode(x):
                P=exterior(a+1j*(sqrt(h)*x+h*f)*X)
                return np.kron(P,P.conj())
            return sum(w*mode(x) for w,x in zip(v,t))
        b=B(0)
        w,U=eigh(b)
        assert min(w)>.5
        r=U@np.diag(w**-.5)@star(U)
        ratios=[]
        for j in range(20):
            f=rng.normal(size=4)
            blocks=[B(y) for y in f]
            p=abs(np.trace(np.linalg.multi_dot(blocks)))/np.sum(w**4)
            rhs=np.prod([norm(r@M@r,2) for M in blocks])
            assert p<rhs+1e-11
            for y,L in zip(f,blocks):
                assert norm(B(-y)-star(L))<1e-10
                ratios.append(log(norm(r@L@r,2))/(h*y)**2)
        print("transfer h, max logarithm/(h f)^2",h,max(ratios))
        assert max(ratios)<10
def polynomial():
    for n in (1,3,12):
        def rand():return rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
        for _ in range(100):
            x=10**rng.uniform(-4.,1.)
            I=np.eye(n)
            K=rand()
            K=K-star(K)
            U=I+2*x*K/norm(K,2)
            for j in range(15):
                if j:
                    M=rand()
                    U=U+2*x**(j+1)*M/norm(M,2)
                assert log(norm(U,2))<=2*(j+1)*x*x+1e-12
                if x<1:
                    cost=lambda k:np.exp(2*(k+1)*x*x)
                    assert cost(j)+2*x**(j+2)<=cost(j+1)+1e-12
    print("skew and higher coefficients: 4500 truncations passed")

def gaussian():
    # two slices, one real standard normal per slice
    t,w=hermgauss(18)
    w/=sqrt(np.pi)
    t*=sqrt(2)
    h=.01
    K=np.array([[.5,-.1],[-.1,-.3]])
    R=np.diag([1.,-1.])
    def step(x):return np.eye(2)-h*K+1j*sqrt(h)*x*R
    def one(x):
        U=exterior(step(x))
        return np.kron(U,U.conj())
    def tr(x,y):
        return abs(det(np.eye(2)+step(x)@step(y)))**2
    def mv(u):return sum(q*one(x+u) for q,x in zip(w,t))
    mat=np.array([[tr(x,y) for x in t] for y in t])
    z=w@mat@w
    assert abs(z-np.trace(mv(0)@mv(0)))<=1e-11
    rel=0
    for j in range(60):
        a,b=rng.uniform(-1,1,2)
        lhs=(w*np.exp(a*t))@mat@(w*np.exp(b*t))
        rhs=np.exp((a*a+b*b)/2)*np.trace(mv(a)@mv(b))
        rel=max(rel,abs(lhs-rhs)/z)
        assert lhs<=np.exp(a*a+b*b)*z
    assert rel<1e-11
    print("Gaussian moment and independent transfer check: 60 passed, max error / Z",rel)

if __name__=="__main__":
    reflection()
    shift()
    polynomial()
    gaussian()

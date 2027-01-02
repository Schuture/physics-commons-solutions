"""Exact checks of the selector basis, moments and frame examples in §§36–37."""
from itertools import product
from math import prod,comb
import sympy as s

# Square amplitudes p have rational square roots, in both branches.
def boolmatrix():
    basis=[s.Matrix(v)/5 for v in [(5,0),(0,5),(3,4),(4,-3)]]
    n=len(basis); size=2**n; d=2
    P=[v*v.T for v in basis]
    probs=[s.Rational(9,25),s.Rational(16,25),s.Rational(25,169),s.Rational(25,169)]
    assert (s.eye(2)-sum((p*v for p,v in zip(probs,P)),s.zeros(d))).is_positive_definite
    anchor=P[0]
    x=range(size)
    B=s.zeros(size)
    # Columns indexed by degree subsets, rows by selector outcomes.
    for a,f in product(x,x):
        B[a,f]=prod((s.sqrt(p) if a>>i&1 else s.sqrt(1-p)) if not (f>>i&1)
              else (s.sqrt(1-p) if a>>i&1 else -s.sqrt(p)) for i,p in enumerate(probs))
    assert B.T*B==s.eye(size)
    U=s.kronecker_product(B,s.eye(d))
    diag=s.diag(*[anchor+sum((P[i] for i in range(n) if a>>i&1),s.zeros(d)) for a in x])
    T=U.T*diag*U
    def raise_at(i):
        A=s.zeros(size)
        for a in x:
            if not a>>i&1: A[a+2**i,a]=1
        return A
    R=list(map(raise_at,range(n)))
    A=[s.sqrt(p*(1-p))*u for p,u in zip(probs,P)]
    kron=s.kronecker_product
    C=sum((kron(r,z) for r,z in zip(R,A)),s.zeros(size*d))
    pred=C+C.T+kron(s.eye(size),anchor)
    for r,u,p in zip(R,P,probs):
        pred+=kron(p*s.eye(size)+(1-2*p)*r*r.T,u)
    assert pred==T
    K=sum((kron(R[i]*R[j].T,A[j]*A[i]) for i,j in product(range(n),repeat=2) if i!=j),s.zeros(size*d))
    for r,z in zip(R,A): K+=kron(r.T*r,z*z)
    assert C.T*C==K
    # Empty-block compression of powers. Use separate direct sums at each outcome.
    X=s.eye(size*d)
    for j in range(7):
        direct=sum((B[a,0]**2*diag[a*d:(a+1)*d,a*d:(a+1)*d]**j for a in x),s.zeros(d))
        assert direct==X[:d,:d]
        X=T*X
    print('selector matrix entries',T.rows*T.cols,'power entries',7*d*d)
def walks():
    # Count equality patterns of the row and column labels in sign moments.
    def labels(k):
        if k==0:
            yield ()
            return
        for x in labels(k-1):
            for i in range(max(x,default=-1)+2): yield x+(i,)
    total=0
    for k in range(1,7):
        cnt=[0]*(k+1)
        for x in labels(k):
            for y in labels(k):
                if max(x)+max(y)+1!=k: continue
                seen=set()
                for j,b in enumerate(y):
                    seen.symmetric_difference_update({(x[j],b)})
                    seen.symmetric_difference_update({(x[(j+1)%k],b)})
                if not seen: cnt[max(y)+1]+=1
        assert cnt[1:]==[comb(k,j)*comb(k,j-1)//k for j in range(1,k+1)]
        assert sum(cnt)==comb(2*k,k)//(k+1)
        total+=sum(cnt)
    print('leading walk patterns',total)
def jacobi():
    # Unnormalized finite tridiagonal moments and formal Cauchy transform.
    z=s.Symbol('z')
    n=0
    for p,q in product(map(s.Rational,['1/4','1/2','2/3']),repeat=2):
        h=p+(1-2*p)*q
        c=p*(1-p)*q*(1-q)
        J=s.zeros(9)
        J[0,0]=p
        for i in range(1,9):
            J[i,i]=h
            J[i-1,i]=1
            J[i,i-1]=c if i!=1 else p*(1-p)*q
        # z plays the reciprocal spectral parameter here.
        R=s.sqrt(1-2*h*z+(p-q)**2*z*z)
        F=((2-p-q)*z-1-R)/(2*(z-1))
        pol=F.series(z,0,13).removeO()
        X=s.eye(9)
        for j in range(13):
            assert pol.coeff(z,j)==q*X[0,0]+(1-q)*int(j==0)
            X=J*X
            n+=1
    print('Jacobi moments',n)
    # Both orientations and unitary normalization of the square Fourier example
    a=s.I
    F=s.Matrix(4,4,lambda i,j:a**(i*j)/2)
    U=s.kronecker_product(F,F)
    P=s.Matrix.vstack(s.Matrix.hstack(s.eye(16),U),s.Matrix.hstack(U.H,s.eye(16)))/2
    v=s.Matrix([1,1,1,1]+[0]*12)/2
    w=(U*v).col_join(v)
    assert P**2==P and P*w==w and len([x for x in w if x])==8
    print('Fourier projection entries',P.cols**2,'support',8)
boolmatrix()
walks()
jacobi()

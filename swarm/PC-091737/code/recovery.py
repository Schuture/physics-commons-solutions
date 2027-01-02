"""Finite exact tests for the sharp two-transmission inequalities."""
from fractions import Fraction as F
from itertools import product
from math import comb, prod
import sympy as s

def thin(x,y,q):
    if any(b>a for a,b in zip(x,y)):return F(0)
    return prod(comb(a,b)*q**b*(1-q)**(a-b) for a,b in zip(x,y))
def law(surv,t):
    return [sum(thin(x,y,t) for x in ((2,0),(0,2)))/2 for y in surv]
def HOM(a,b):
    X=[(0,0),(1,0),(2,0),(0,1),(0,2)]
    Y=X[:]
    if a==1:X=[(2,0),(0,2)]
    px,py=law(X,a),law(Y,b)
    q=b/a
    T=s.Matrix([[thin(x,y,q) for y in Y] for x in X])
    assert (s.Matrix(px).T*T)==s.Matrix(py).T
    # T T^* with weighted measures, compressed to antisymmetric functions.
    S=T*s.diag(*map(s.Rational,py)).inv()*T.T*s.diag(*map(s.Rational,px))
    A=s.Matrix([[int(x==(i,0))-int(x==(0,i)) for i in ((1,2) if a!=1 else (2,))] for x in X])
    C=(A.T*A).inv()*A.T*S*A
    assert S*A==A*C
    c=(1-a)/(1-b)
    d=a*(1-q)**2/(1-b)
    assert s.trace(C)==q*(c+2*d+q)
    if a!=1:assert C.det()==q**3*c
    else:assert C[0]==b*(2-b)
    if a<1:
        # Direct graph Laplacian of the deletion form.
        lap=s.zeros(len(X))
        for j,x in enumerate(X):
            for i in (0,1):
                if x[i]:
                    xm=list(x)
                    xm[i]-=1
                    v=s.eye(len(X))[:,j]-s.eye(len(X))[:,X.index(tuple(xm))]
                    lap+=px[j]*x[i]*(v*v.T)
        L=(A.T*s.diag(*map(s.Rational,px))*A).inv()*A.T*lap*A
        assert L.det()==2 and L.trace()==3+a/(1-a)
def check():
    for den in range(2,10):
        for t in range(1,den+1):
            for u in range(1,t):
                HOM(F(t,den),F(u,den))
    print("two-photon contraction and infinitesimal sharpness: 120 transmission pairs")
    # Pure numerator dimension sum. All outputs with j holes.
    checks=0
    for m in range(1,7):
        for n in range(1,m+1):
            count=[0]*(n+1)
            def grow(rem,x=()):
                if len(x)==m-1:
                    yield x+(rem,)
                else:
                    for c in range(rem+1): yield from grow(rem-c,x+(c,))
            for x in grow(n):
                count[x[:n].count(0)]+=1
            assert count==[comb(n,j)*comb(m-1,j) for j in range(n+1)]
            checks+=1
    print("balanced dimensions:",checks)
if __name__=='__main__':check()

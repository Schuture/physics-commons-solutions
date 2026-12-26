"""Model inequalities for matching at two ends, covering recursion, and tiling."""
import numpy as np
from itertools import combinations
from math import exp,log
def twoends(K):
    # Simultaneous upper inequalities at equality for two nonnegative arrays.
    q=.08; rho=.12; e=.0002; a=1/(1-e)
    C=7.;r0=.06;F=3.
    m=np.eye(2*(K+1));r=np.zeros(2*(K+1))
    for j in range(1,K+1):
        m[j-1,j]-=q;m[j-1,j+K+1]-=e
        r[j-1]=F*r0**(K-j)
        m[j+K+1,j+K]-=a;m[j+K+1,j]-=a*C
        r[j+K+1]=a*F*r0**(K-j)
    r[K]=1.
    w=np.linalg.solve(m,r)
    z=rho**np.arange(K,-1,-1)
    U=np.max(w[:K+1]/z); W=np.max(w[K+1:]/z)
    print("model depth",K,"weighted maxima",U,W,"terminal discrepancy",w[0])
    assert U<=1+(e*W+F)/(rho-q)+1e-7
    assert W<=a*(C*U+F)/(1-a*rho)+1e-7
    assert min(w)>-1e-15 and U<100
def subsets(t):
    return [set(x) for k in range(len(t)+1) for x in combinations(t,k)]
def inventories():
    # Three one-edge regions. Each site in 0:3 stands for its full region.
    # Disjointness conflicts also use sites 3 and 4.
    A=[({0},{0,3}),({1},{1,3}),({1},{1,4}),({2},{2,4}),
       ({0,1},{0,1}),({1,2},{1,2}),({2},{2}),({0},{0,4})]
    z=np.array([.02,.022,-.01,.009,.002,.0006,.05,.01])
    y=z+np.arange(len(A))*.0002j
    choices=subsets(range(len(A)))
    def lists(I):
        for t in choices:
            ps,js=set(),set()
            ok=True
            for x in t:
                j,p=A[x]
                if ps&p or not j<=I:ok=False;break
                js.update(j);ps.update(p)
            if ok:yield list(t),ps,js
    def b(I,S,w):
        return sum(np.prod(w[t]) for t,ps,js in lists(I) if I==js and not ps&S)
    err=0
    for I in subsets([0,1,2]):
        for S in subsets(set(range(5))-I):
            val=sum((-1)**len(t)*np.prod(z[t])*b(I-js,ps,z)
                        for t,ps,js in lists(I) if all(A[x][1]&S for x in t))
            err=max(err,abs(val-b(I,S,z)))
        val=sum(np.prod((y-z)[t])*b(I-js,ps,z) for t,ps,js in lists(I) if t)
        err=max(err,abs(val-(b(I,set(),y)-b(I,set(),z))))
    print("inclusion-exclusion and changed-cover errors",err)
    assert err<1.e-12
def chessboard(n):
    rng=np.random.default_rng(552)
    # reflection positive periodic one-dimensional transfer
    T=np.array([[1.,.45],[.45,1.]])
    z=np.trace(np.linalg.matrix_power(T,n))
    f=np.exp(rng.normal(size=(n,2)))
    W=[T@np.diag(t) for t in f]
    lhs=np.trace(np.linalg.multi_dot(W))/z
    rhs=np.prod([np.trace(np.linalg.matrix_power(w,n))/z for w in W])**(1./n)
    print("tile count",n,"lhs/rhs",lhs/rhs)
    assert lhs<=rhs*(1+1.e-12)
if __name__=='__main__':
    for K in (2,5,10,15):twoends(K)
    inventories()
    for n in (4,6,8):chessboard(n)

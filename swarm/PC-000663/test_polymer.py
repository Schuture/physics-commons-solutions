"""Finite enumerations for the arbitrary-shape marginal correction and mixing."""
from itertools import product, combinations
from math import exp
import numpy as np

def components():
    for n in range(1,5):
        a=[set(range(i,j+1)) for i in range(n) for j in range(i,n)]
        edges=set(range(n-1))
        I=set(range(n))
        for bits in product([0,1],repeat=len(a)):
            F=[A for A,b in zip(a,bits) if b]
            val=0; union=False
            for chosen in product([0,1],repeat=len(F)):
                C=[A for A,b in zip(F,chosen) if b]
                if not C: continue
                E=C[0].copy()
                for _ in range(n):
                    E.update(*[A for A in C if A&E])
                if E==I:
                    val+=(-1)**len(C)
                    union=True
            assert abs(val)<=2**(n-1)
            if n>1:
                rhs=0
                for miss in product([0,1],repeat=n-1):
                    M={k for k,b in enumerate(miss) if b}
                    if all(any(k in A and k+1 in A for k in M) for A in F):
                        rhs+=(-1)**len(M)
                assert val==rhs
            if union:
                U=set()
                for J in sorted(F,key=len,reverse=True):
                    if not J&U: U.update(J)
                assert 3*len(U)>=n
    print("hard connected-union coefficients and disjoint selection, n <= 4, passed")

def trees():
    n=5
    a=list(combinations(range(n),2))
    connected={}
    def greedy(mask):
        blocks=list(range(n))
        T=0
        for k,(i,j) in enumerate(a):
            if mask>>k&1 and blocks[i]!=blocks[j]:
                C=blocks[j]
                blocks=[(blocks[i] if m==C else m) for m in blocks]
                T|=1<<k
        return T if len(set(blocks))==1 else None
    for S in range(1<<len(a)):
        G=greedy(S)
        if G is not None: connected[S]=G
        value=0; num=0; C={}
        for I,T in connected.items():
            if S&I==I:
                value+=(-1)**I.bit_count()
                if I==T: num+=1
                C[T]=C.get(T,0)+(-1)**I.bit_count()
        assert abs(value)<=num and all(abs(u)<=1 for u in C.values())
    print("connected sign / tree bound",len(connected),"connected graphs on five vertices")

def tilted():
    n,b=8,2
    R=np.array(list(product([-1.,1.],repeat=n)))
    # Three intersecting forbidden intervals, each excludes all-plus.
    ok=np.ones(len(R),dtype=bool)
    for i,j in [(0,7),(2,8),(1,7)]:
        ok &= (R[:,i:j].min(axis=1)<0)
    sets=[a for r in range(1,b+1) for a in combinations(range(n),r)]
    F=np.array([np.prod(R[:,A],axis=1) for A in sets])
    def run(c):
        Y=np.prod(1+c[:,None]*F,axis=0)*ok
        P=Y/Y.sum()
        v=[]
        for j,A in enumerate(sets):
            w=0.
            for r in product([-1.,1.],repeat=len(A)):
                I=np.all(R[:,A]==r,axis=1)
                q=P[I].mean()*len(P)
                w+=np.prod(r)*np.log(q)
            v.append(w/2**len(A))
        return P,np.array(v)
    c=np.zeros(len(F))
    for it in range(200):
        P,d=run(c)
        if max(abs(d))<1e-13: break
        c-=d
    assert it<199 and max(abs(c))<.1
    err=max(abs(F@P))
    assert err<1e-12 and max(P[~ok])==0.
    print("pinning equations on all pairs, steps",it,"max error",f"{err:.3g}","max tilt",round(max(abs(c)),7))

def two_copy():
    n=5
    z=list(product([-1,1],repeat=n))
    hard=[tuple(range(3)),tuple(range(2,5))]
    S=[(0,2),(1,3),(2,4)]
    w=[.05,-.03,.04]
    def ok(x):
        return all(any(x[i]<0 for i in a) for a in hard)
    A=np.zeros((2,2))
    B=np.zeros((2,2))
    C=np.zeros((2,2))
    err=0.
    for x,y in product(z,repeat=2):
        if not (ok(x) and ok(y)): continue
        h=[a for a in hard if all(x[i]>0 or y[i]>0 for i in a)]
        for flags in product([0,1],repeat=len(S)):
            def value(x,y):
                p=1.
                for f,t,(i,j) in zip(flags,w,S):
                    m=(1-abs(t))**2
                    b=(1+t*x[i]*x[j])*(1+t*y[i]*y[j])
                    p*= (b-m if f else m)
                    assert b>=m and 1-m/b<=8*abs(t)
                return p
            p=value(x,y)
            if p==0: continue
            H=h+[tuple(range(i,j+1)) for (i,j),f in zip(S,flags) if f]
            D={4}
            for _ in range(n):
                for a in H:
                    if D.intersection(a): D.update(a)
            u=tuple(y[i] if i in D else x[i] for i in range(n))
            v=tuple(x[i] if i in D else y[i] for i in range(n))
            assert ok(u) and ok(v)
            assert abs(p-value(u,v))<=1e-12
            i=int(x[0]>0)
            A[i,int(x[4]>0)]+=p
            B[i,int(y[4]>0)]+=p
            C[int(u[0]>0),int(u[4]>0)]+=p
            err+=p*(0 in D)
    assert np.allclose(A,C)
    assert np.sum(abs(A-B))/2<=err+1e-10
    print("two-copy coupling TV",round(np.sum(abs(A-B))/2/A.sum(),7),
          "connection",round(err/A.sum(),7))

def budgets():
    v=.00005
    for b in [1,2,4,7]:
        x=.005*exp(-6*b)
        a=sum(n*v*exp(-20*n) for n in range(1,100))+exp(6*b)*x
        assert a<.01
        for t in range(1,101):
            assert exp(a*t)<exp(t)
            for m in [.8,1.1,3.5]:
                assert m*np.log(m)-m+1>=(m-1)**2/(2*(m+1))
    print("rooted-tree and entropy budgets passed")
components()
trees()
tilted()
two_copy()
budgets()

"""Exact finite tests for the field argument. Python 3. No external libraries."""
from fractions import Fraction as F
from itertools import product
from functools import cache
from math import prod
from collections import Counter

def example(n, edges, couplings):
    V=(1<<n)-1
    bits=tuple(1<<i for i in range(n))
    links=[i|j for i,j in ((bits[a],bits[b]) for a,b in edges)]
    spins=list(product((-1,1),repeat=n))
    weights=[[q**(s[i]*s[j]) for (i,j),q in zip(edges,couplings)] for s in spins]
    ew=[(F(1),(z+1/z)/2-1,(z-1/z)/2) for z in couplings]
    # Enumerate vacua and currents with two prescribed sources, with cosh factors restored.
    cc=[Counter() for _ in range(1<<n)]
    for st in product(range(3),repeat=len(links)):
        d=c=0
        for k,x in enumerate(st):
            if x==2: d^=links[k]
            if x: c|=1<<k
        cc[d][c]+=prod(w[x] for w,x in zip(ew,st))
    @cache
    def component(c,i):
        a=bits[i]
        while True:
            b=a
            for j,e in enumerate(links):
                if c>>j&1 and a&e: a|=e
            if b==a: return a
    @cache
    def cluster(i,j):
        D=Counter()
        for a,u in cc[bits[i]^bits[j]].items():
            for b,v in cc[0].items(): D[component(a|b,i)]+=u*v
        return {a:t/sum(cc[0].values())**2 for a,t in D.items()}
    pairs=list(product(range(n),repeat=2))
    @cache
    def data(m,field):
        a=[prod(t for t,b in zip(w,links) if (b&m)==b)
           *prod(q**x for q,x,b in zip(field,s,bits) if m&b)
           for s,w in zip(spins,weights)]
        z=sum(a,F(0))
        r=[(sum(w*s[i] for w,s in zip(a,spins))/z if m&bits[i] else F(0)) for i in range(n)]
        g=[[sum(w*s[i]*s[j] for w,s in zip(a,spins))/z for j in range(n)] for i in range(n)]
        return z,r,g
    none=(F(1),)*n
    def ratio(m,h):
        return data(m,h)[0]/data(m,none)[0]
    Z,baseline,G=data(V,none)
    assert Z == sum(cc[0].values())*(1<<n)
    # e^h=9/8. 1/9<=h<=1/8.
    q=F(9,8)
    fields=[none,(q,)*n,tuple(q**(1+i%3) for i in range(n)),(q**5,)*n]
    previous=G
    checks=0
    for h in fields:
        _,M,g=data(V,h)
        cov=[[g[i][j]-M[i]*M[j] for j in range(n)] for i in range(n)]
        for i,j in pairs:
            assert g[i][j]>=G[i][j]
            assert 0<=cov[i][j]<=previous[i][j]
            rhs=F(0)
            for C,mass in cluster(i,j).items():
                assert all(x<=y for x,y in zip(data(V^C,h)[1],M))
                rhs+=mass*(ratio(V^C,h)/ratio(V,h))**2
            assert rhs==cov[i][j],(h,i,j,rhs,cov[i][j])
            checks+=1
        if h==(q,)*n:
            var=sum(map(sum,G))
            for i in range(n):
                assert F(1,9)*sum(cov[i])<=M[i]<=F(1,8)*sum(G[i])
                assert M[i]>=F(1,9)*sum(G[i])*(1-F(1,128)*var)
            print('n',n,'m(0)',float(M[0]),'chi_tr(0)',float(sum(cov[0])))
        previous=cov
    # Localized tilt lower bound, for each support, using e^{-u}>=1-u.
    for S in range(1<<n):
        h=tuple(q if S&b else F(1) for b in bits)
        _,M,_=data(V,h)
        var=sum(G[i][j] for i,j in pairs if bits[i]&S and bits[j]&S)
        for i in range(n):
            a=sum(G[i][j] for j in range(n) if bits[j]&S)
            assert F(1,9)*a*(1-var*F(1,128))<=M[i]<=F(1,8)*a
            assert F(1,9)*a<=M[i]*ratio(V,h)
    print('  F3 field and covariance monotonicity checks',checks,'localized bounds',n*(1<<n),'PASS')

example(4,[(0,1),(1,2),(2,3),(3,0),(1,3)],list(map(F,['5/4','3/2','7/6','6/5','4/3'])))
example(6,[(0,1),(2,3),(4,5),(0,2),(1,3),(2,4),(3,5)],[F(5,4)]*7)


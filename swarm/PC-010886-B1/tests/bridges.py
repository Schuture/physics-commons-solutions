"""Check the current bridge argument on finite inhomogeneous test edge sets.
Rational arithmetic, uniform exp(K)=5/4. No simulation of a critical parameter.
"""
from math import prod
from itertools import combinations
from functools import cache
from fractions import Fraction as F

q=F(5,4)
t=(q-1)/(q+1)
lo=2*sum(t**(2*k+1)/(2*k+1) for k in range(18))
hi=lo+2*t**37/(37*(1-t*t))
def submasks(U):
    S=U
    while S:
        yield S
        S=(S-1)&U
    yield 0

def check(n,edge):
    V=(1<<n)-1
    nodes=[1<<i for i in range(n)]
    E=[nodes[i]|nodes[j] for i,j in edge]
    m=len(E)
    def sign(mask):
        return 1-2*(mask.bit_count()%2)
    @cache
    def state(S):
        return [(T,q**sum(sign(T&e) for e in E if e&S==e)) for T in submasks(S)]
    @cache
    def Z(S,A):
        if A&~S:return F()
        return sum(w*sign(T&A) for T,w in state(S))/(1<<S.bit_count())
    def G(x,y):
        return Z(V,x^y)/Z(V,0)
    @cache
    def wire(P,x):
        return (sum(w*sign(T&x) for T,w in state(V) if not T&P)/
                sum(w for T,w in state(V) if not T&P))
    # (mass of all configurations connected on S) for the current or pair.
    @cache
    def mass(S,x,y,copies):
        if (x|y)&S!=x|y:return F()
        total=Z(S,x^y)*Z(S,0)**(copies-1)
        v=total-sum(mass(A,x,y,copies)*Z(S^A,0)**copies for A in submasks(S)
                    if A!=S and (x|y)&A==x|y)
        assert v>=0
        return v
    @cache
    def dist(x,y,copies):
        out=[(S,mass(S,x,y,copies)*Z(V^S,0)**copies/(Z(V,x^y)*Z(V,0)**(copies-1)))
             for S in submasks(V) if mass(S,x,y,copies)]
        assert sum(w for _,w in out)==1
        return out
    # Conditioned FK support from the Bernoulli completion of one current.
    # First compute single-current support masses by solving for all edge parities.
    def part(O):
        components=nodes[:]
        for i,e in enumerate(E):
            if not O&(1<<i):continue
            covered=[c for c in components if c&e]
            components=[c for c in components if not c&e]+[sum(covered)]
        return components
    group=[part(O) for O in range(1<<m)]
    par=[]
    for O in range(1<<m):
        a=0
        for i,e in enumerate(E):
            if (O>>i)&1:a^=e
        par.append(a)
    c=(q+1/q)/2
    s=(q-1/q)/2
    @cache
    def derivatives(S,A,I):
        edges=[e for i,e in enumerate(E) if e&S==e and (I>>i)&1]
        num=0
        sec=0
        for T,w in state(S):
            W=w*sign(A&T)
            score=sum(sign(T&e) for e in edges)
            num+=score*W
            sec+=score*score*W
        z=Z(S,A)*(1<<S.bit_count())
        return num/z,sec/z-(num/z)**2
    counts=[0]*4
    for x,y in combinations(nodes,2):
        D=dist(x,y,2)
        B=dist(x,y,1)
        total=sum(w*S.bit_count() for S,w in D)
        assert total*G(x,y)==sum(G(x,z)*G(y,z) for z in nodes)
        for P in range(1,V+1):
            assert G(x,y)*sum(w for S,w in D if S&P)<=wire(P,x)*wire(P,y)
            counts[0]+=1
        # After revealing the single component A, each individual hit from z.
        mixed_total=0
        for A,prob in B:
            for z in nodes:
                if z&A:
                    mixed_total+=prob
                    continue
                miss=sum(mass(T,z,z,2)*Z((V^A)^T,0)*Z(V^T,0)
                         for T in submasks(V^A) if T&z)/(Z(V^A,0)*Z(V,0))
                full=sum(w for S,w in dist(z,z,2) if A&S)
                assert 0<=1-miss<=full<=wire(A,z)**2
                mixed_total+=prob*(1-miss)
                counts[1]+=1
        assert mixed_total==total
        support=[]
        for O in range(1<<m):
            v=sum(s**P.bit_count()*(c-1)**(O^P).bit_count()
                  for P in submasks(O) if par[P]==x^y)
            support.append(v)
        assert sum(support)==Z(V,x^y)
        for O,parts in enumerate(group):
            v=sum(support[S]*(1-1/q)**(O^S).bit_count() for S in submasks(O))*q**(O.bit_count()-m)
            if any(a&x and a&y for a in parts):
                assert v==(q*q-1)**O.bit_count()*2**len(parts)/(q**m*2**n)
            else:
                assert v==0
            counts[2]+=1
        for I in range(1,1<<m):
            d,v=derivatives(V,0,I)
            a,b=derivatives(V,x^y,I)
            e=sum(w*derivatives(V^S,0,I)[0] for S,w in D)
            u=sum(w*derivatives(V^S,0,I)[1] for S,w in D)
            # log-coupling Hessian plus twice the lost exterior vacuum variance.
            # Divide by positive beta, then check at both endpoints bounding beta.
            assert d-e>=0
            for beta in (lo,hi):
                assert a-d+beta*(b-v)+2*(d-e+beta*(v-u))>=0
            counts[3]+=1
    print(n,'sites,',m,'edges. Pin bounds, mixed comparisons, FK configurations, curvature cases',
          counts,'PASS')
if __name__=='__main__':
    check(4,[(0,1),(1,2),(2,3),(3,0),(1,3)])
    check(6,[(0,1),(2,3),(4,5),(0,2),(1,3),(2,4),(3,5)])

"""Exact Laurent, Taylor and FK checks at imaginary field, standard library only."""
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import factorial,prod

def run(n,edges,alpha):
    V=(1<<n)-1
    c=[1,alpha]
    for _ in range(n): c.append(2*c[-1]*alpha-c[-2])
    def masks(v): return [i for i in range(n) if v>>i&1]
    def active(v):
        return [(a,b,w) for a,b,w in edges if v>>a&1 and v>>b&1]
    @cache
    def values(D):
        sites=masks(D)
        J=active(D)
        z,p=F(0),F(0)
        kmax=7
        moment=[F(0)]*(kmax+1)
        for signs in product((1,-1),repeat=len(sites)):
            row=dict(zip(sites,signs))
            w=prod((1+j if row[a]==row[b] else F(1)) for a,b,j in J)
            z+=w
            s=abs(sum(signs))
            p+=w*c[s]
            for k in range(kmax+1): moment[k]+=w*s**(2*k)
        coef=[(-1)**k*m/(z*factorial(2*k)) for k,m in enumerate(moment)]
        L=[F(0)]
        # Phi' = - Phi L' for Phi(t) = E exp(i t S).
        for k in range(1,kmax+1):
            L.append(-coef[k]-sum((i*L[i]*coef[k-i] for i in range(1,k)),F(0))/k)
            assert isinstance(L[-1],F) and L[-1]>=0
        if D:
            b=12*L[2]/(2*L[1])
            for k in range(kmax):
                assert (2*k+2)*(2*k+1)*L[k+1]>=2*L[1]*b**k/factorial(k)
        return p/z,L
    @cache
    def partitions(D):
        e=active(D)
        counts={}
        for st in product((0,1),repeat=len(e)):
            w=F(1)
            pp=[1<<i for i in masks(D)]
            for (a,b,q),t in zip(e,st):
                if t:
                    u=(1<<a)|(1<<b)
                    g=[k for k in pp if k&u]
                    for k in g: pp.remove(k)
                    pp.append(sum(g))
                    w*=q
            key=tuple(sorted(pp))
            counts[key]=counts.get(key,F(0))+w*2**len(pp)
        z=sum(counts.values())
        return [(k,v/z) for k,v in counts.items()]
    checked=0
    for D in range(1,V+1):
        p,L=values(D)
        assert 0<p<=1
        B=D
        while B:
            q,M=values(D^B)
            assert p<=q and all(a>=b for a,b in zip(L,M))
            total=F(0)
            err=F(0)
            # If cos(t)=alpha in (0,1), t^2 <= 2(1-alpha)/alpha.
            for parts,mass in partitions(D):
                touching=[C for C in parts if C&B]
                u=values(D^sum(touching))[0]/q
                assert u>=1
                total+=mass*u*prod(c[C.bit_count()] for C in touching)
                err+=mass*u*(1-alpha)/alpha*sum(C.bit_count()**2 for C in touching)
            assert total==p/q and total>=1-err
            B=(B-1)&D
            checked+=1
    p,L=values(V)
    print('sites',n,'cos t',alpha,'induced deletions',checked,'-log Phi coefficients',[str(x) for x in L[1:3]],'PASS')
E=[(0,1),(1,2),(2,3),(0,3),(0,2)]
run(4,[(a,b,q) for (a,b),q in zip(E,map(F,['1/3','1/2','1/5','2/3','3/2']))],F(399,401))
run(6,[(a,b,F(2,3)) for a,b in [(0,1),(2,3),(4,5),(0,2),(1,3),(2,4),(3,5)]],F(12,13))


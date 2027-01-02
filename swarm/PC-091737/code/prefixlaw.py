"""Exact whole-law checks for the interpolated predictor of Theorem 38.1.

The small example uses direct subset evaluation of the predictor. Its cost
is exponential. The reference expands the ideal creation polynomial before
thinning; it uses no conditional formula or hidden input sampling.
"""
from collections import defaultdict, Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import factorial, prod, comb


def add(y,i):
    return tuple(sorted((*y,i)))


def check(tag,V):
    m,n=len(V),len(V[0])
    for a,b in product(range(n),repeat=2):
        assert sum(row[a]*row[b] for row in V)==int(a==b)
    # Multiply all ideal creation forms. The coefficients use the monomial basis.
    poly={():F(1)}
    for a in range(n):
        out=defaultdict(F)
        for y,z in poly.items():
            for i,row in enumerate(V):
                out[add(y,i)]+=z*row[a]
        poly=out
    ideal={y:z*z*prod(factorial(r) for r in Counter(y).values())
           for y,z in poly.items() if z}
    assert sum(ideal.values())==1
    truth=[defaultdict(F) for _ in range(n+1)]
    for y,q in ideal.items():
        for j in range(n+1):
            for t in combinations(y,j):
                truth[j][t]+=q/comb(n,j)
    assert all(sum(law.values())==1 for law in truth)

    @cache
    def p(y):
        # Hole-set recursion on the n occupied inputs.
        w={0:F(1)}
        for i in y:
            u=defaultdict(F)
            for S,z in w.items():
                for a in range(n):
                    if not (S>>a)&1:
                        u[S|(1<<a)]+=z*V[i][a]
            w=u
        return sum((x*x for x in w.values()),F(0))

    @cache
    def ratio(y,i):
        return p(add(y,i))/p(y) if p(y) else F(0)

    @cache
    def diff(y,i):
        return sum((-1)**(len(y)-j)*ratio(t,i)
                   for j in range(len(y)+1) for t in combinations(y,j))

    def weight(y,k,i):
        # Row energy cancels between interpolation and output weighting.
        return sum(diff(s,i) for a in range(min(len(y),k)+1)
                   for s in combinations(y,a))

    records=forbidden=negative=failed=0
    for k in range(1,n):
        hist={():F(1)}
        tv=[F(0)]
        for j in range(n):
            law=defaultdict(F)
            for y,mass in hist.items():
                assert mass>0
                records+=1
                forbidden+=int(not p(y))
                g=[weight(y,k,i) for i in range(m)]
                if j<=k:
                    assert g==[ratio(y,i) for i in range(m)]
                negative+=sum(z<0 for z in g)
                clip=[max(F(0),z) for z in g]
                if not sum(clip):
                    failed+=1
                    clip[0]=F(1)
                for i,z in enumerate(clip):
                    if z:
                        law[add(y,i)]+=mass*z/sum(clip)
            hist=dict(law)
            assert sum(hist.values())==1
            tv.append(sum(abs(hist.get(y,0)-truth[j+1].get(y,0))
                          for y in hist.keys()|truth[j+1].keys())/2)
            if j<=k:
                assert tv[-1]==0
        for eta in (F(1,5),F(9,10)):
            prob=[comb(n,j)*eta**j*(1-eta)**(n-j) for j in range(n+1)]
            # Different total counts have disjoint supports.
            exact=sum(t*q for t,q in zip(tv,prob))
            assert 0<=exact<=sum(prob[k+2:])
            if k==n-1:
                assert exact==0
            print(tag,k,eta,'TV x 10^8 rounded',round(exact*10**8))
    print(tag,'prefixes, forbidden, negative, fallbacks',
          records,forbidden,negative,failed)


check('Walsh',[[F((-1)**((i&j).bit_count()),2) for j in range(4)]
               for i in range(4)])
x=[1,3,-4,2,5,-2]
check('reflection',[[int(i==j)-F(2*x[i]*x[j],sum(t*t for t in x))
                     for j in range(5)] for i in range(6)])
check('Walsh+spectator',[[F((-1)**((i&j).bit_count()),2) if i<4 and j<4
                          else F(i==j) for j in range(5)] for i in range(5)])

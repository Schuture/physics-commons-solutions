"""Finite checks for forward estimates. Every integer comparison is exact."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import comb
from random import Random

def spincheck():
    # Plane x=0. Vary all five bonds incident to the x=-1 side
    # of a symmetric strip. Edge weights are 5 + sigma_x sigma_y.
    sites=list(product(range(-1,2),range(-1,2)))
    i=sites.index
    bonds=[(a,b) for a,b in product(sites,repeat=2)
           if a<b and sum(abs(v-u) for v,u in zip(a,b))==1]
    plus=[e for e in bonds if e[0][0]>=0]
    left=[e for e in bonds if e[0][0]<0]
    root=i((0,0))
    def stats(E):
        p={}
        for s in product((-1,1),repeat=len(sites)):
            v=1
            for u,w in E:v*=5+s[i(u)]*s[i(w)]
            p[s]=v
        return p
    def corr(P,T,b=None):
        def ok(s):return not b or all(s[i(j)]==1 for j in b)
        return Q(sum(v*T(s) for s,v in P.items() if ok(s)),
                 sum(v for s,v in P.items() if ok(s)))
    def g(P,u,v):
        return corr(P,lambda s:s[i(u)]*s[i(v)])
    base=stats(bonds)
    c=(0,0)
    S=[x for x in sites if x!=c]
    K=[]
    for mask in range(2**len(left)):
        E=plus+[v for k,v in enumerate(left) if mask>>k&1]
        P=stats(E)
        z=(1,0)
        for y in range(-1,2):
            assert g(P,c,(1,y))>=g(P,c,(-1,y))
        b=corr(P,lambda s:s[root],S)
        a=g(P,c,z)
        K.append(b/a)
        # Pin loss when restoring the negative-side bonds.
        T=[x for x in sites if x[0]==-1]
        W=stats(list(set(E+[(u,v) for u,v in left if v in T])))
        D=g(W,c,z)-g(P,c,z)
        assert 0<=D<=corr(P,lambda s:s[root],T)*corr(W,lambda s:s[i(z)],T)
    # A bounded function on the left half and its reflected pair.
    T=[x for x in sites if x[0]==-1]
    U=[x for x in sites if x[0]==0]
    f=lambda s:s[i((-1,0))]*s[i((-1,1))]*s[i((-1,-1))]
    def cond(P,B,a):
        return {s:v for s,v in P.items() if tuple(s[i(k)] for k in B)==a}
    J={}
    for b in product((-1,1),repeat=len(U)):
        condU=cond(base,U,b)
        L=corr(condU,lambda s:int(all(s[i(j)]==1 for j in T)))
        J[b]=corr(condU,f),L
    K0=min(l for m,l in J.values())
    for a,(v,l) in J.items():
        for b,(w,u) in J.items():
            if all(x<=y for x,y in zip(a,b)):
                assert abs(w-v)*l<=2*(u-l)
    for sign in (-1,1):
        def F(s):
            v,l=J[tuple(s[i(k)] for k in U)]
            return 2*l/K0+sign*v
        for a in range(-1,2):
            assert corr(base,lambda s:F(s)*(s[i((1,a))]-s[i((-1,a))]))==0
    # Test increasing functions with arbitrary threshold on the near half.
    for threshold in range(-4,6):
        for b in range(-1,2):
            t=lambda s:int(sum(s[i(j)] for j in T+U)>=threshold)
            assert corr(base,lambda s:t(s)*(s[i((-1,b))]-s[i((1,b))]))>=0
    print('folds, pin losses, increasing decompositions OK',len(K),
          'b / row',min(K),max(K))

def stopped():
    # Sum the source-to-plane path measure on a 6 by 3 ladder.
    L=5
    V=list(product(range(L+1),(-1,0,1)))
    root=(0,0)
    edges=[(u,v) for u,v in product(V,repeat=2) if u<v and sum(abs(x-y) for x,y in zip(u,v))==1]
    code={e:1<<j for j,e in enumerate(edges)}
    for u,v in edges:code[v,u]=code[u,v]
    @cache
    def inc(site):return [(v,code[site,v]) for v in V if (site,v) in code]
    tree=[(u,v) for u,v in edges if u[1]==v[1] or u[0]==v[0]==0]
    chords=[e for e in edges if e not in tree]
    denom=5**len(edges)
    @cache
    def currents(y):
        ans=[]
        for choice in range(1<<len(chords)):
            M=0
            src={root,y} if root!=y else set()
            for j,(u,v) in enumerate(chords):
                if choice>>j&1:
                    M|=code[u,v];src^={u,v}
            for u,v in reversed(tree):
                if v in src:
                    M|=code[u,v];src^={u,v}
            assert not src
            ans.append((M,denom//5**M.bit_count()))
        return ans
    def prefix(M,j):
        D=0;T=0;x=root
        while x[0]!=j:
            for v,e in inc(x):
                if D&e:continue
                D|=e
                if M&e:
                    T|=e;x=v;break
            else:raise AssertionError
        return D,T,x
    visits=defaultdict(lambda:defaultdict(int))
    Y2=0;Z=0
    for u in (-1,0,1):
        for M,w in currents((L,u)):
            for j in range(L+1):
                visits[j,prefix(M,j)][u]+=w
            Y2+=u*u*w;Z+=w
    E=[]
    for j in range(L+1):
        H={p:q for (l,p),q in visits.items() if j==l}
        second=sum(Q(sum(u*w for u,w in q.items())**2,sum(q.values())) for q in H.values())
        diff=sum(Q(sum((u-p[2][1])*w for u,w in q.items())**2,sum(q.values())) for p,q in H.items())
        E.append(second/Z)
        if j<L:
            for u in (-1,0,1):
                # Alternative terminal just beyond the cut. Reweight the same tested bonds.
                D=defaultdict(int)
                for M,w in currents((j+1,u)):D[prefix(M,j)]+=w
                assert sum(D.values())==sum(w for M,w in currents((j+1,u)))
                assert set(D)==set(H)
        print('plane prefixes, second moment, prediction error',j,len(H),round(float(second/Z),6),round(float(diff/Z),6))
    # Even the first visit to the last plane can precede the final endpoint.
    assert E[0]==0 and E[-1]<Q(Y2,Z)
    print('first-visit leftover conditional variance',float(Q(Y2,Z)-E[-1]))
    for j in range(L):
        d=Q(0)
        for u in (-1,0,1):
            for M,w in currents((L,u)):
                def val(l):
                    q=visits[l,prefix(M,l)]
                    return Q(sum(z*r for z,r in q.items()),sum(q.values()))
                d+=w*(val(j+1)-val(j))**2
        assert d/Z==E[j+1]-E[j]
    print('prefix terminal changes and martingale variance identity OK')

def scales():
    # A centered binomial product in the plane, exact.
    def law(n):return {k:Q(comb(2*n,k+n),4**n) for k in range(-n,n+1)}
    def box(W,s):return sum(v for j,v in W.items() if abs(j)<=s)**2
    for n in (4,16,64,128):
        W=law(n)
        m=sum(j*j*v for j,v in W.items())
        t=sum(j**4*v for j,v in W.items())
        assert m==Q(n,2) and t<=3*m*m
        assert sum(v for j,v in W.items() if j*j>=m/2)>=Q(1,12)
        s=int((n/4)**.5)
        for x in range(-n,n+1):
            assert sum(v for j,v in W.items() if abs(x+j)<s)<=1-Q(1,24)
        sup=W[0]**2
        tail=W[s]*W[0]
        assert law(2*n)[0]**2<=sup*box(W,s)+tail
    print('finite lower-tail, shift and convolution bounds OK')

if __name__=='__main__':
    spincheck()
    stopped()
    scales()
def slices():
    # Model contractions. The proof uses arbitrary constants in place of these.
    # Use h=x^denominator so fractional powers are rationals.
    for p in (Q(11,10),Q(3,2)):
        for x in (Q(1,10),Q(1,20)):
            h=x**p.denominator
            hp=x**p.numerator
            assert hp/h < 1
            assert hp**3/h**2 <= h
            # Three fixed-ratio enlargements of the restored cap shell
            # after scaling h: compare against the number of cap boxes.
            for K in (2,3):
                e=x/(K**2)
                g=e**p.denominator
                loss=Q(1)
                for j in range(3):
                    loss*=(e*K**j)**p.numerator
                assert loss/g**2 <= (K**(3*p.numerator))*g
    rng=Random(4198)
    for _ in range(12000):
        k=rng.randrange(10,1000)
        a,b,c=[rng.randint(-2*k,2*k) for i in range(3)]
        d=max(abs(a),abs(b),abs(c))
        if d<k or d>2*k or a*12>-d:continue
        assert min(-a,3*k-abs(b),3*k-abs(c),3*k+a)*12>=k
    for _ in range(40):
        H=Q(rng.randint(1,999),1000)
        error=Q(rng.randint(1,200),10000)
        p=Q(1)
        for i in range(1,100):
            p=H*p+error
            assert p<=H**i+error/(1-H)
    print('cap and cone examples and nested-interval recurrence OK')

if __name__=='__main__':slices()

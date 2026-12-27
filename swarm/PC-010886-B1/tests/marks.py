"""Rational finite checks of the marked-plane decomposition with crosscuts.

The two-current cluster masses below use partition sums with fair spin
normalization. No assumed continuum formulas enter the tests.
"""
from fractions import Fraction as Q
from itertools import product
from functools import cache
from math import comb

def sub(A):
    mask=A
    while mask:
        yield mask
        mask=(mask-1)&A
    yield 0

def ladder(bits):
    # 4 by 2, damage in the first two columns, candidates in column 2
    n=8
    e=[(1<<i)|(1<<(i+2)) for i in range(6)]
    e+=[3<<(2*i) for i in range(4)]
    e=[r for r in e if r&~15 or bits>>r&1]
    # exp(K) = 3/2 for every retained edge
    V=255
    candidates=48
    @cache
    def stat(S):
        k=sum(r&S==r for r in e)
        a=[(B,4**f*9**(k-f)) for B in sub(S)
            for f in [sum(r&S==r and (r&B).bit_count()==1 for r in e)]]
        z=sum(w for B,w in a)
        return a,z,Q(z,6**k*(1<<S.bit_count()))
    def Z(S):return stat(S)[2]
    @cache
    def G(S,x,y):
        if x&y&S:return Q(1)
        if not x&S or not y&S:return Q(0)
        a,z,_=stat(S)
        return Q(sum(w*(1 if ((x|y)&B).bit_count()!=1 else -1) for B,w in a),z)
    @cache
    def connected(S,x,y):
        if (x|y)&S!=x|y:return Q(0)
        # unnormalized count for a single component in the union
        s=Z(S)**2*G(S,x,y)
        for A in sub(S):
            if A!=S and x&A and y&A:
                s-=connected(A,x,y)*Z(S^A)**2
        assert s>=0
        return s
    @cache
    def delete(S,B):
        # Reveal just the vacuum components touching B
        x=B&-B
        if not x:return ((S,Q(1)),)
        out={}
        for A in sub(S):
            if not x&A:continue
            mass=connected(A,x,x)*Z(S^A)**2/Z(S)**2
            if not mass:continue
            for D,p in delete(S^A,B&~A):
                out[D]=out.get(D,Q(0))+p*mass
        assert sum(out.values())==1
        return tuple(out.items())
    checks=0
    worst=Q(0)
    for x,y in product((1,2,4,8),(64,128)):
        g=G(V,x,y)
        if not g:continue
        laws=[(A,connected(A,x,y)*Z(V^A)**2/Z(V)**2) for A in sub(V) if x&A and y&A]
        assert sum(w for A,w in laws)==g
        for B in sub(candidates):
            miss=sum(w for A,w in laws if not A&B)
            assert miss==sum(p*G(D,x,y) for D,p in delete(V,B))
        for theta in (Q(1,100),Q(1,4),Q(3,4),Q(1)):
            miss=sum(w*(1-theta)**(A&candidates).bit_count() for A,w in laws)
            linear=theta*sum(G(V,x,z)*G(V,z,y) for z in (16,32))
            extra=miss+linear-g
            assert extra==theta**2*sum(w for A,w in laws if A&candidates==candidates)
            assert 0<=extra<=theta**2*G(V,16,32)*(G(V,x,16)*G(V,32,y)+G(V,x,32)*G(V,16,y))
            if linear: worst=max(worst,extra/(theta*linear))
            checks+=1
    print('remaining bonds',len(e),'thinning inequalities',checks,'max correction / (theta times linear)',round(float(worst),8))
    assert checks>0

def contraction():
    # The proof takes a supremum over incoming rows; use normalized examples
    # with a common contribution, two remainders and small signed errors.
    from random import Random
    rng=Random(6621)
    for _ in range(500):
        f=[Q(rng.randrange(-1000,1000),1000) for j in range(8)]
        v=Q(rng.randrange(1,10),100)
        e=Q(rng.randrange(1,8),1000)
        common=[v/8]*8
        R=[]
        for i in range(2):
            a=[rng.randrange(100) for j in range(8)]
            b=[rng.randrange(100) for j in range(8)]
            p=[c+(1+e-v)*Q(x,sum(a))-e*Q(y,sum(b)) for c,x,y in zip(common,a,b)]
            R.append(sum(m*h for m,h in zip(p,f)))
        assert abs(R[0]-R[1])<=(1+2*e-v)*(max(f)-min(f))
    print('common part and signed remainders passed')

def binomial():
    # A Markov example with an explicit variance, an atom, and a faster mode.
    def law(n):
        return {j:Q(comb(2*n,n+j),4**n) for j in range(-n,n+1)}
    def H(n):
        return Q(4,5)**n*(Q(3,4)+Q(1,4)*Q(5,7)**n)
    for m in (1,2,3,7,16):
        for n in (1,2,5,16,32):
            X,Y=law(m),law(n)
            W=law(m+n)
            assert all(w==sum(q*Y.get(j-k,0) for k,q in X.items()) for j,w in W.items())
            assert sum(q*j*j for j,q in W.items())==Q(n+m,2)
            ratio=H(m+n)/H(m)*Q(5,4)**n
            assert 0<=1-ratio<=Q(1,3)*Q(5,7)**m
    print('convolution, moments and uniform length shifts passed')

if __name__=='__main__':
    for bits in (0,1<<3, (1<<5)|(1<<10), (1<<5)|(1<<10)|(1<<12), 2**16-1):
        ladder(bits)
    contraction()
    binomial()

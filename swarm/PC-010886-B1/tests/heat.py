"""Exact spin tests for local cooling, transmission and the variance decomposition.

The example is a length-16 periodic tube of square cross-section. Equality of
conditional formulas here does not verify any uniform-in-size constants.
The FK fugacity exp(2K) is 3/2 except in one transverse layer. The four edges
of this layer are varied together. All inputs to the checks are integers.
"""
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
from math import prod

N=16
spins=tuple(product((-1,1),repeat=4))
s=range(16)
bonds=[(0,1),(1,2),(2,3),(3,0)]
plus=15
one=(1,)*16
obs=tuple(tuple(x[u]*x[v] for x in spins) for u,v in bonds)
def single(u):
    return tuple(x[u] for x in spins)
def multiply(a,b):
    return tuple(x*y for x,y in zip(a,b))
def factor(p,q,sign):
    return p if sign==1 else q

def layer(q):
    return tuple(prod(factor(q.numerator,q.denominator,v[i]) for v in obs) for i in s)

def step(w):
    return tuple(tuple(prod(factor(3,2,a*b) for a,b in zip(x,y))*w[j]
                       for j,y in enumerate(spins)) for x in spins)
def matmul(A,B):
    BT=tuple(zip(*B))
    return tuple(tuple(sum(a*b for a,b in zip(row,col)) for col in BT) for row in A)
def scale(A,v):
    return tuple(tuple(a*b for a,b in zip(row,v)) for row in A)
base=step(layer(F(3,2)))
def power(k):
    out=base
    for j in range(1,k):
        out=matmul(out,base)
    return out
powers=[None]+[power(j) for j in range(1,N)]
def trial(q):
    middle=step(layer(q))
    def test(e=-1): return () if e<0 else ((0,obs[e]),)
    # Cyclic sum. State factors are inserted at the arrival layer.
    @lru_cache(None)
    def raw(tests,pins):
        factors={j:tuple(1 if i==b else 0 for i in s) for j,b in pins}
        for j,v in tests:
            j%=N
            factors[j]=multiply(factors.get(j,one),v)
        m=scale(middle,factors.get(0,one))
        t=0
        for j in sorted(k for k in factors if k):
            m=scale(matmul(m,powers[j-t]),factors[j])
            t=j
        if t<N-1:
            m=matmul(m,powers[N-1-t])
        return sum(m[i][i] for i in s)
    @lru_cache(None)
    def mean(tests,pins=()):
        return F(raw(tests,pins),raw((),pins))
    def cov(u,v,pins=()):
        return mean(u+v,pins)-mean(u,pins)*mean(v,pins)
    def shell(r):
        return ((r,plus),(N-r,plus))
    def gain(u,r):
        return mean(u,shell(r))-mean(u)
    inner=test(0)
    outer=((7,single(0)),(9,single(2)))
    diag=((4,single(0)),(N-4,single(2)))
    U=gain(inner,3)
    T=gain(outer,5)
    cross=cov(inner,outer)
    R=gain(inner,6)
    assert cross>0 and U>=R>0 and T>=gain(outer,3)>0
    assert cov(diag,outer)>0
    # Separate the central layer from either pin by a smaller shell.
    cond=[]
    for a,b in product(s,repeat=2):
        pins=((2,a),(N-2,b))
        mu=tuple(mean(test(j),pins) for j in range(4))
        cc=tuple(cov(inner,test(j),pins) for j in range(4))
        cond.append((pins,mu,cc))
    def osc(x):
        seq=list(x)
        return max(seq)-min(seq)
    # Check both conditional decompositions and their covariance difference.
    penalties=[]
    for j in range(4):
        penalties.append(osc(cc[j] for _,_,cc in cond)
                         +2*osc(mu[0] for _,mu,_ in cond)*osc(mu[j] for _,mu,_ in cond))
        vals=[]
        for pin in [(),shell(3)]:
            z=raw((),pin)
            rows=[(F(raw((),pin+pins),z),mu,cc) for pins,mu,cc in cond]
            assert sum(w for w,_,_ in rows)==1
            v=sum(w*(cc[j]+mu[0]*mu[j]) for w,mu,cc in rows)
            v-=sum(w*mu[0] for w,mu,cc in rows)*sum(w*mu[j] for w,mu,cc in rows)
            assert v==cov(inner,test(j),pin)
            vals.append(v)
        assert abs(vals[1]-vals[0])<=penalties[j]
    signed=sum(cov(inner,test(j),shell(3))-cov(inner,test(j)) for j in range(4))
    assert abs(signed)<=sum(penalties)
    # Each local derivative has sign and the lower transfer product is positive.
    assert all(cov(outer,test(j))>=0 for j in range(4))
    # Check three-box conditional decomposition of a distant pair response.
    # Given layers 2,6,10,14, the inner and outer variables have independent laws.
    boundary=(2,6,10,14)
    # Factorize intervals to do the 16^4 conditional test without repeated traces.
    mats=[powers[4],powers[4],powers[4],matmul(powers[1],matmul(middle,powers[2]))]
    # From 14 to 2, 15 ordinary, 0 middle, 1 and 2 ordinary.
    M=matmul(powers[1],matmul(scale(middle,obs[0]),powers[2]))
    L=matmul(scale(base,single(0)),matmul(scale(powers[2],single(2)),base))
    z=mu=mv=uv=0
    for a,b,c,d in product(s,repeat=4):
        weight=mats[0][a][b]*mats[2][c][d]
        z+=weight*mats[1][b][c]*mats[3][d][a]
        mu+=weight*mats[1][b][c]*M[d][a]
        mv+=weight*L[b][c]*mats[3][d][a]
        uv+=weight*L[b][c]*M[d][a]
    assert z==raw((),())
    assert F(uv*z-mu*mv,z*z)==cross
    def small(x):
        return str(round(float(x),12))
    print("central exp(2K)",q,"U",small(U),"T",small(T),
          "cross/(UT)",small(cross/(U*T)),"diag/T",small(cov(diag,outer)/T))
    print("abs derivative",small(abs(signed)),"bound",small(sum(penalties)),"positive cross",small(cross))
    return U,signed

if __name__=="__main__":
    middle,der=trial(F(3,2))
    lower,_=trial(F(7,5))
    assert lower>0
    print("relative pinned gain after cooling",round(float(lower/middle),10))


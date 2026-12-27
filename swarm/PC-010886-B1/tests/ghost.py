"""Ghost exposures separated from the next set of field sites.
Use all deletion sets on two finite examples. Weights are exact rationals.
"""
from itertools import product
from functools import cache
from fractions import Fraction as Q
from math import prod

def sets(U):
    A=U
    while True:
        yield A
        if not A:return
        A=(A-1)&U

def example(n,edges,a,b):
    bits=tuple(1<<i for i in range(n))
    V=(1<<n)-1
    k=[(bits[i]|bits[j],Q(3+(i+j)%2,2)) for i,j in edges]
    none=(Q(1),)*n
    h0=tuple(Q(9,7) if a&i else Q(1) for i in bits)
    h1=tuple(Q(7,4) if b&i else Q(1) for i in bits)
    hh=tuple(Q(8+j,6) for j in range(n))
    @cache
    def law(U,h=none):
        z=Q()
        p=[]
        for P in sets(U):
            q=prod(v if P&e in (0,e) else 1/v for e,v in k if e&U==e)
            q*=prod(t if i&P else 1/t for t,i in zip(h,bits) if U&i)
            z+=q
            p.append((P,q))
        return z/(1<<U.bit_count()),p
    def Z(U,h=none): return law(U,h)[0]
    def phi(U,h):return Z(U,h)/Z(U)
    @cache
    def pair(U,x,y,h=none):
        if U&(x|y)!=(x|y):return Q()
        return sum(q if P&(x|y) in (0,x|y) else -q for P,q in law(U,h)[1])/(Z(U,h)*(1<<U.bit_count()))
    @cache
    def m(U,x,h=none):
        if not x&U:return Q()
        return sum(q if P&x else -q for P,q in law(U,h)[1])/(Z(U,h)*(1<<U.bit_count()))
    @cache
    def odds(U,T,h):
        # odds ratio of the two constant assignments to T with ghost +
        z=law(U,h)[1]
        return sum(q for P,q in z if P&T==T)/sum(q for P,q in z if not P&T)
    @cache
    def connected(U,x,y):
        f=pair(U,x,y)*Z(U)**2
        return f-sum(connected(C,x,y)*Z(U^C)**2 for C in sets(U) if C!=U and C&(x|y)==x|y)
    @cache
    def ghost(U,h):
        # g always present, U lists ordinary sites in its component
        return Z(U,h)**2-sum(ghost(B,h)*Z(U^B)**2 for B in sets(U) if B!=U)
    @cache
    def mark(U,x,y):
        res=[(C,connected(C,x,y)*Z(U^C)**2/Z(U)**2) for C in sets(U) if C&(x|y)==x|y]
        assert all(u>=0 for C,u in res) and sum(u for C,u in res)==pair(U,x,y)
        return [(C,u) for C,u in res if u]
    @cache
    def Bprob(U,h):
        p=[(B,ghost(B,h)*Z(U^B)**2/Z(U,h)**2) for B in sets(U)]
        assert all(w>=0 for B,w in p) and sum(w for B,w in p)==1
        return [(B,w) for B,w in p if w]
    terms=wir=fld=surv=0
    for U in sets(V):
        for h in (h0,h1,hh):
            p=Bprob(U,h)
            for T in sets(U):
                q=odds(U,T,h)
                assert q>=1
                assert sum(u for B,u in p if B&T)<=((q-1)/(q+1))**2
                # Field split. Delete h on P. Each of the two ghost currents
                # contributes mean count sum h_i m_i for its removed edges.
                ht=tuple(Q(1) if T&i else r for i,r in zip(bits,h))
                assert Q(0)<=1-(phi(U,ht)/phi(U,h))**2<=2*sum(
                    (r-1)*m(U,i,h) for i,r in zip(bits,h) if T&i)
                # product odds bound when removing sites outside field
                if h==h0 and not a&T:
                    assert 1<=phi(U,h0)/phi(U^T,h0)<=odds(V,T,h0)
                wir+=1
            for i in bits:
                assert m(U,i,h)>=sum(((r-1)/r)*(pair(U,i,x,h)-m(U,i,h)*m(U,x,h))
                                      for x,r in zip(bits,h))
                fld+=1
            for x,y in product(bits,repeat=2):
                k0=pair(U,x,y,h)-m(U,x,h)*m(U,y,h)
                assert sum(q*pair(U^B,x,y) for B,q in p)==k0
                surv+=1
                # Test the two orders component by component
                for C,v in mark(U,x,y):
                    a0=v*(phi(U^C,h)/phi(U,h))**2
                    for B,u in Bprob(U^C,h):
                        assert a0*u==dict(p)[B]*dict(mark(U^B,x,y))[C]
                        terms+=1
    x,y=bits[0],bits[-1]
    p0=p1=Q()
    # Two successive exposures, second permitted after a miss of b.
    for B,u in Bprob(V,h0):
        if B&b:continue
        for D,w in Bprob(V^B,h1):
            if D&a:continue
            p0+=u*w*pair(V^B^D,x,y)
    for C,v in mark(V,x,y):
        for B,u in Bprob(V^C,h0):
            if B&b:continue
            for D,w in Bprob(V^C^B,h1):
                if D&a:continue
                f=(phi(V^C,h0)/phi(V,h0)*phi(V^C^B,h1)/phi(V^B,h1))**2
                assert f>=(phi(V^C,h0)/phi(V,h0)*phi(V^C,h1)/phi(V,h1)/odds(V,V^b,h1))**2
                p1+=u*w*v*f
    assert p0==p1
    print('n',n,'two steps',p0,'terms',terms,'pin and removal',wir,'m',fld,'K',surv,'PASS')
example(4,[(0,1),(1,2),(2,3),(3,0),(1,3)],2,4)
example(6,[(0,1),(2,3),(4,5),(0,2),(1,3),(2,4),(3,5)],1+2,16+32)

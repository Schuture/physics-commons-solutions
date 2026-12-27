"""Integrated derivative tools and first-hit cut. Exact rational checks on all sites of small graphs.
All exp(K), exp(h) are rational. Pinning is done by conditioning, never by a big finite field.
"""
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import prod

def subsets(U):
    A=U
    while True:
        yield A
        if not A: return
        A=(A-1)&U

def example(n,edges):
    full=(1<<n)-1
    bits=tuple(1<<i for i in range(n))
    e=[(bits[i],bits[j],F(4+k%4,3)) for k,(i,j) in enumerate(edges)]
    @cache
    def spins(U,P=0):
        z=F()
        a=[F()]*(1<<n)
        for plus in subsets(U^P):
            minus=U^(plus|P)
            w=prod(q if (i|j)&minus in (0,i|j) else 1/q for i,j,q in e if (i|j)&U==(i|j))
            for m in subsets(U):
                a[m]+=(-w if (m&minus).bit_count()%2 else w)
            z+=w
        return z/(1<<(U^P).bit_count()),tuple(t/z for t in a)
    def M(*indices,U=full,P=0):
        mask=0
        for i in indices:
            if not i&U:return F()
            mask^=i
        return spins(U,P)[1][mask]
    @cache
    def J(a,b,c,d,U=full):
        return (M(a,b,U=U)*M(c,d,U=U)+M(a,c,U=U)*M(b,d,U=U)+
                M(a,d,U=U)*M(b,c,U=U)-M(a,b,c,d,U=U))/2
    # connected a,b component numerator in U from vacancy on the cut
    @cache
    def conn(U,a,b):
        if U&(a|b)!=(a|b):return F()
        v=spins(U)[0]**2*M(a,b,U=U)
        return v-sum(conn(W,a,b)*spins(U^W)[0]**2 for W in subsets(U) if W!=U and W&(a|b)==a|b)
    @cache
    def marked(a,b):
        r=tuple((C,conn(C,a,b)*spins(full^C)[0]**2/spins(full)[0]**2)
                for C in subsets(full) if C&(a|b)==a|b and conn(C,a,b))
        assert all(u>=0 for C,u in r) and sum(u for C,u in r)==M(a,b)
        return r
    # d_K moments and conditional cumulants by direct differentiation
    @cache
    def der(i,j,A,P=0):
        return M(i,j,*A,P=P)-M(i,j,P=P)*M(*A,P=P)
    def dJ(i,j,a,b,c,d):
        return (sum(der(i,j,(l,m))*M(o,p)+M(l,m)*der(i,j,(o,p))
                    for l,m,o,p in ((a,b,c,d),(a,c,b,d),(a,d,b,c)))-der(i,j,(a,b,c,d)))/2
    def dK(i,j,a,b,P):
        return der(i,j,(a,b),P)-der(i,j,(a,),P)*M(b,P=P)-der(i,j,(b,),P)*M(a,P=P)
    ct=pins=cuts=exchange=0
    for i,j,q in e:
        for a,b in product(bits,repeat=2):
            terms=[(C,v,mass) for u,v in ((i,j),(j,i)) for C,mass in marked(a,u)]
            wt=[(C,mass*M(v,b,U=full^C)) for C,v,mass in terms]
            assert sum(d for C,d in wt)==der(i,j,(a,b))
            for P in subsets(full):
                hit=sum(d for C,d in wt if P&C)
                missed=der(i,j,(a,b))-hit
                assert dK(i,j,a,b,P)<=missed
                # verify pinned version of the exact derivative too
                ex=F()
                for C,v,mass in terms:
                    if C&P:continue
                    U=full^C
                    ratio=spins(U,P)[0]/spins(U)[0]*spins(full)[0]/spins(full,P)[0]
                    x=M(v,P=P,U=U)
                    y=M(b,P=P,U=U)
                    ex+=mass*ratio**2*(M(v,b,P=P,U=U)-x*y+2*x*(y-M(b,P=P)))
                assert ex==dK(i,j,a,b,P)
                pins+=1
            for c,d in product(bits,repeat=2):
                rhs=F()
                for C,v,mass in terms:
                    U=full^C
                    rhs+=mass*(J(v,b,c,d,U)+sum(M(v,l,U=U)*(M(m,o)-M(m,o,U=U))
                                for l,m,o in ((b,c,d),(c,d,b),(d,b,c))))
                assert rhs==dJ(i,j,a,b,c,d)
                assert rhs>=sum(w*(M(c,d)-M(c,d,U=full^C)) for C,w in wt)
                ct+=1
    for a,b in product(bits,repeat=2):
        for A in subsets(full):
            # 2*(q-1)/(q+1) <= log q.
            rhs=(M(a,b) if a&A else 0)+sum(
                2*(q-1)/(q+1)*M(a,u,U=full^A)*M(v,b)
                for i,j,q in e for u,v in ((i,j),(j,i)) if A&v and not A&u)
            assert M(a,b)-M(a,b,U=full^A)<=rhs
            cuts+=1
        for x,u,v in product(bits,repeat=3):
            left=sum(w*M(x,u,U=full^A) for A,w in marked(a,b) if A&v)
            right=sum(w*M(v,a,U=full^C)*M(v,b,U=full^C) for C,w in marked(x,u))
            assert left==right
            exchange+=1
    # Compare magnetization losses with the linear term using h uniform or nonuniform.
    fields=0
    for mode in (0,1):
        t=F(5,4)
        power=[0]+[1+mode*((x.bit_length()-1)%3) for x in range(1,1<<n)]
        @cache
        def tilted(U):
            vec=[F()]*(1<<n)
            z=F()
            for P in subsets(U):
                w=prod(q if (i|j)&P in (0,i|j) else 1/q for i,j,q in e if (i|j)&U==(i|j))
                w*=t**sum(power[x]*(1 if P&x else -1) for x in bits if U&x)
                for x in bits:
                    if U&x:vec[x]+=w*(1 if P&x else -1)
                z+=w
            return z/(1<<U.bit_count())/spins(U)[0],tuple(a/z for a in vec)
        def logbounds(x):
            w=(x-1)/(x+1)
            k=28
            a=2*sum(w**(2*i+1)/(2*i+1) for i in range(k))
            return a,a+2*w**(2*k+1)/((2*k+1)*(1-w*w))
        h0=logbounds(t)[0]
        for U in subsets(full):
            for a in bits:
                assert 0<=tilted(full)[1][a]-tilted(U)[1][a]<=h0*sum(
                    power[b]*(M(a,b)-M(a,b,U=U)) for b in bits)
            diff=sum(power[a]*power[b]*(M(a,b)-M(a,b,U=U)) for a,b in product(bits,repeat=2))
            assert 2*logbounds(tilted(full)[0]/tilted(U)[0])[1]<=h0**2*diff
            fields+=1
    print(n,'vertices',len(e),'edges. Ordered checks on pins',pins,'dJ',ct,'cuts',cuts,
          'exchanges',exchange,'field loss',fields,'PASS')

if __name__=='__main__':
    example(4,[(0,1),(1,2),(2,3),(3,0),(1,3)])
    example(5,[(0,1),(1,2),(2,3),(3,4),(4,0),(1,3)])


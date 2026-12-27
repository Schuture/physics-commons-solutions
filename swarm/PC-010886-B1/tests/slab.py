"""Small exact checks of the FK slab argument, Python 3."""
from itertools import product,combinations
from fractions import Fraction as Q
from collections import Counter

def run(n,ee,L,R,B):
    V=range(n)
    counts=Counter()
    for opened in product((0,1),repeat=len(ee)):
        parts=[(1<<i) for i in V]
        wt=1
        for p,(a,b,x,y) in zip(opened,ee):
            wt*=x if p else y
            if p:
                C=parts[a]|parts[b]
                for j in V:
                    if C>>j & 1: parts[j]=C
        counts[tuple(parts)]+=wt*2**len(set(parts))
    tot=sum(counts.values())
    def mean(f):
        return Q(sum(f(t)*u for t,u in counts.items()),tot)
    g=[[mean(lambda t:t[i]==t[j]) for j in V] for i in V]
    def G(U,W):
        return sum(g[u][w] for u in U for w in W)
    def four(i,j,k,l):
        def even(t):
            return ((t[i]==t[j] and t[k]==t[l])
                or (t[i]==t[k] and t[j]==t[l])
                or (t[i]==t[l] and t[j]==t[k]))
        m=mean(even)
        J=(g[i][j]*g[k][l]+g[i][k]*g[j][l]+g[i][l]*g[j][k]-m)/2
        assert 0<=J<=mean(lambda t:t[i]==t[j]==t[k]==t[l])
        return J
    count=0
    totlower=0
    for Qb in B:
        A=[L,R,Qb,Qb]
        J=sum(four(*indices) for indices in product(*A))
        h=[[sum(g[i][u] for i in X) for u in V] for X in A]
        def summand(u,v):
            def HH(i,j): return h[i][u]*h[j][v]+h[i][v]*h[j][u]
            return (g[u][v]**2)*(HH(0,1)*HH(2,3)+HH(0,2)*HH(1,3))
        den=sum(summand(u,v) for u,v in product(Qb,repeat=2))
        num=sum(h[0][u]*h[1][u]*h[2][u]*h[3][u] for u in Qb)**2
        rhs=mean(lambda t:sum(sum(t[j]==t[i] for j in R)
                    *sum(t[k]==t[i] for k in Qb)**2 for i in L))
        assert 0<num/den<=J<=rhs
        count+=1
        totlower+=rhs
    # Disjoint slab moments are controlled by the moment of the full cluster.
    high=mean(lambda t:sum(sum(t[j]==t[i] for j in R)*t[i].bit_count()**2 for i in L))
    assert totlower<=high
    assert mean(lambda t:sum(x.bit_count()**6 for x in set(t))) <= 15*G(V,V)**3
    # Bound the part of the moment with large size by Holder.
    for u in V:
        x=mean(lambda t:sum(sum(t[j]==t[i] for j in R)*t[i].bit_count()**2
                    for i in L if t[i].bit_count()>u))
        m=mean(lambda t:sum(t[i].bit_count()**5 for i in L))
        p=mean(lambda t:sum(t[i].bit_count()>u for i in L))
        assert x**5<=m**3*p**2
        assert high-x<=u*u*G(L,R)
    print('sites',n,'partitions',len(counts),'slabs',count,'summed moment/endpoint weight',totlower/G(L,R),'PASS')

for n in (4,6,8):
    run(n,[(i,i+1,3,5) for i in range(n-1)],[0],[n-1],[[j] for j in range(1,n-1)])
    run(n,[(i,i+1,2,3) for i in range(0,n,2)]+[(i,i+2,2,3) for i in range(n-2)],
        [0,1],[n-2,n-1],[[j,j+1] for j in range(2,n-2,2)])


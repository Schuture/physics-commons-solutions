"""Third cumulants, spin-flip orbit comparison and ratio mixing on small graphs."""
from fractions import Fraction as F
from itertools import product
from math import prod
from collections import defaultdict
n=8
U=(0,1,2)
V=(3,4)
W=(5,6,7)
E=[(0,1),(1,2),(0,2),(0,5),(1,7),(2,6),(3,5),(3,6),(4,6),(4,7),(3,4),(5,6),(6,7)]
spins=list(product((-1,1),repeat=n))
def test(trial):
    bonds=[F(2+(3*i)%5,1+i%2) if trial==0 else F(5,3) for i in range(len(E))]
    w=[prod(q if s[a]==s[b] else F(1) for (a,b),q in zip(E,bonds)) for s in spins]
    tot=sum(w)
    p=[v/tot for v in w]
    def average(vec,idx=range(256)):
        return sum(p[i]*vec[i] for i in idx)/sum(p[i] for i in idx)
    def values(A):
        return [prod(s[k] for k in A) for s in spins]
    def combine(*L): return [prod(k) for k in zip(*L)]
    def centered(v):
        u=average(v)
        return [t-u for t in v]
    def group(A,orbit=False):
        d=defaultdict(list)
        for i,s in enumerate(spins):
            k=tuple(s[r] for r in A)
            if orbit: k=min(k,tuple(-x for x in k))
            d[k].append(i)
        return d
    count=0
    for x in [(3,4),(3,),(4,)]:
        for y in [(0,1),(1,2)]:
            for z in [(0,1),(0,2),(2,6),(1,7),(6,7)]:
                X,Y,Z=map(centered,map(values,[x,y,z]))
                q=average(combine(X,Y,Z))
                A=F(0)
                B=F(0)
                for idx in group(W).values():
                    ex,ey,ez=(average(v,idx) for v in [X,Y,Z])
                    yz=average(combine(Y,Z),idx)
                    r=sum(p[i] for i in idx)
                    A+=r*ex*(yz-ey*ez)
                    B+=r*ex*ey*ez
                assert A+B==q
                # Directly differentiate E[XY]-E[X]E[Y] in the bond z.
                x0,y0,z0=map(values,[x,y,z])
                def der(v): return average(combine(v,Z))
                assert q==der(combine(x0,y0))-average(x0)*der(y0)-average(y0)*der(x0)
                count+=1
    d1,d2=group(U),group(V)
    def q(i,j):
        return sum(p[k] for k in i if k in j)
    i0,i1=d1[min(d1)],d1[max(d1)]
    j0,j1=d2[min(d2)],d2[max(d2)]
    r=(q(i1,j1)*q(i0,j0))/(q(i1,j0)*q(i0,j1))
    corr=(q(i1,j1)-q(i1,j0))/(q(i1,j1)+q(i1,j0))
    assert r==((1+corr)/(1-corr))**2
    # Check the cross ratios at the extremal assignments.
    total=0
    for i,j,k,l in product(d1.values(),d2.values(),d1.values(),d2.values()):
        assert q(i,j)*q(k,l)<=r*r*q(i,l)*q(k,j)
        total+=1
    go=group(U,True)
    foreign=group(V,True)
    point=[values(a) for a in [(0,1),(0,2),(1,2)]]
    err=max(abs(sum(p[k] for k in i if k in b)/(sum(p[k] for k in i)*sum(p[k] for k in b))-1)
            for i in go.values() for b in foreign.values())
    for X in point:
        for dest in d2.values():
            assert abs(average(X,dest)-average(X))<=err
    print('trial',trial,'third cumulants',count,'cross ratios',total,
          'wired correlation',float(corr),'orbit error',float(err),'PASS')
test(0)
test(1)


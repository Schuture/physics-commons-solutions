"""Exact current product obstruction on a two-row ladder, both marks on row 0.
Horizontal unit edges x=0,...,n, unit rungs j=0,...,n. Append two disjoint
length-n paths at the upper left to the sites y and z. All weights exp(K)=5/4.
"""
from fractions import Fraction as F
from collections import defaultdict
from itertools import product
from math import prod

expK=F(5,4)
c=(expK+1/expK)/2
s=expK-c
t=s/c
assert c*c-s*s==1

def partition(n):
    # total mass of vacuum and xu-current in the normalized spin convention.
    rows=tuple(product((1,-1),repeat=2))
    vals=[]
    for source in (0,1):
        h={r:F(r[0]**source,4)*expK**(r[0]*r[1]) for r in rows}
        for _ in range(n):
            h={r:sum(h[q]*expK**(q[0]*r[0]+q[1]*r[1]+r[0]*r[1])/4 for q in rows) for r in rows}
        vals.append(sum(h[r]*r[0]**source for r in rows))
    return vals

def check(n):
    # Two currents on each rung/rail. At an edge use three states per current
    # with weights 1, sinh(K), cosh(K)-1. Sum over all allowed multiplicities.
    # For the attached terminal paths only even parity occurs in both currents,
    # so their common factor can be cancelled.
    e=[(2*i+j,2*i+2+j) for i in range(n) for j in range(2)]
    e.extend((2*i,2*i+1) for i in range(n+1))
    V=(1<<(len(e)))-1
    def configs(target):
        ok=[]
        for mask in range(V+1):
            parity=0
            for j,(a,b) in enumerate(e):
                if (mask>>j)&1:parity^=(1<<a)|(1<<b)
            if parity==target:ok.append(mask)
        return ok
    rows=defaultdict(F)
    for pm,qm in product(configs(1|(1<<(2*n))),configs(0)):
        union=pm|qm
        weight=s**(pm.bit_count()+qm.bit_count())*c**(2*union.bit_count()-pm.bit_count()-qm.bit_count())
        extra=V^union
        while True:
            rows[extra|union]+=weight*(c*c-1)**extra.bit_count()
            if not extra:break
            extra=(extra-1)&(V^union)
    def connected(i,edges):
        C={i}
        while True:
            D=C|{v for a,b in edges for v,u in ((a,b),(b,a)) if u in C}
            if D==C:return D
            C=D
    both=0
    one=0
    success=0
    bottom=set(range(0,2*n+2,2))
    for occupied,weight in rows.items():
        A=connected(0,[b for j,b in enumerate(e) if (occupied>>j)&1])
        assert 2*n in A
        # Check existence of a path from v to the upper left in the complement.
        remaining=[(a,b) for a,b in e if a not in A and b not in A]
        hit=2*n+1 in connected(1,remaining)
        assert hit==(A==bottom)
        if hit:
            assert len(remaining)==n
            # Complement is a tree. Its v-to-y or v-to-z correlation is t^(2n).
            one+=weight*t**(2*n)
            both+=weight*t**(4*n)
            success+=weight
    z,zx=partition(n)
    assert sum(rows.values())==z*zx
    assert success==(s*c)**n*c**(2*n)
    assert both*z*zx/(one*one)==z*zx/success
    assert z*zx/success>=c**(2*n+2)
    print('columns',n+1,'union configurations',len(rows),'product ratio',z*zx/success,'PASS')

if __name__=='__main__':
    for n in range(1,4):check(n)
    for n in (4,8,16,32,64,128):
        z,zx=partition(n)
        ratio=z*zx/((s*c)**n*c**(2*n))
        assert ratio>=c**(2*n+2)
        print('length',n,'floor product ratio',int(ratio),'floor lower bound',int(c**(2*n+2)))

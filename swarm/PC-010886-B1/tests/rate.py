"""Finite gluing inequalities and balanced concatenation, using exact arithmetic."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import log,ceil

def ladder(m,p,q):
    # A transitive strip on a circle of length m.
    bonds=[(i,(i+2)%(2*m)) for i in range(2*m)]+[(i,i+1) for i in range(0,2*m,2)]
    a=[0]*(m+1)
    b=[0]*(m+1)
    c=[0]*(m+1)
    d=Counter()
    tot=0
    for states in product((0,1),repeat=len(bonds)):
        adj=[[] for _ in range(2*m)]
        for t,(i,j) in zip(states,bonds):
            if t:
                adj[i].append(j)
                adj[j].append(i)
        def size(i,U):
            cc={i}
            todo=[i]
            while todo:
                for j in adj[todo.pop()]:
                    if j in U and j not in cc:
                        cc.add(j)
                        todo.append(j)
            return cc
        V=set(range(2*m))
        s=len(size(0,V))
        w=p**sum(states)*q**(len(states)-sum(states))
        while V:
            V-=size(min(V),V)
            w*=2
        tot+=w
        neg=[False]
        pos=[False]
        for j in range(1,m+1):
            neg.append(len(size(0,{(2*(-r)+k)%(2*m) for k in range(2) for r in range(j)}))>=j)
            pos.append(len(size(2,{(2*(r+1)+k)%(2*m) for k in range(2) for r in range(j)}))>=j)
            a[j]+=w*(s>=j)
            b[j]+=w*neg[j]
            c[j]+=w*pos[j]
        if states[0]:
            for l in range(1,m):
                for j in range(1,m-l+1):
                    if neg[l] and pos[j]: d[l,j]+=w
    for j in range(1,m+1):
        assert b[j]==c[j] and a[j]<=2*(2*j-1)*b[j]
        for l in range(1,m-j+1):
            assert a[l+j]>=d[l,j]>=Q(p,p+2*q)*b[l]*b[j]/tot
    print('strip length',m,'weights',p,q,'gluing cases',m*(m-1)//2,'PASS')

ladder(4,1,2)
ladder(5,2,3)
for n in (1,2,3,10,100):
    for k in (1,2,3,9,11,92,16384):
        # At most ceil(k/2^j) groups left after j rounds.
        remaining=k
        j=0
        while remaining>=2:
            j+=1
            assert remaining//2<=2*k/2**j
            remaining=(remaining+1)//2
print('balanced grouping counts PASS')


"""Independent exact checks of the list formulas in Sections 38--40."""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb, factorial as fac, prod

n, m = 4, 5
v = [1, 2, 3, 4, 5]
den = sum(a*a for a in v)
rows = [[int(i==j)-F(2*v[i]*v[j], den) for j in range(n)] for i in range(m)]
labels = range(m)
indices = range(n)
@cache
def amp(t, a):
    # Permanent on a fixed set of hole coordinates.
    if len(set(a)) != len(a):
        return F(0)
    return sum(prod(rows[i][j] for i,j in zip(t,pi)) for pi in permutations(a))
@cache
def p(t):
    return sum(amp(t,a)**2 for a in combinations(indices,len(t)))
@cache
def sig(t):
    return tuple(tuple(sum(amp(t,h+(a,))*amp(t,h+(b,))
                           for h in combinations(indices,len(t)-1))/p(t)
                       for b in indices) for a in indices)
def hs(x,y):
    return sum(xx*yy for r,s in zip(x,y) for xx,yy in zip(r,s))
@cache
def link(t,u):
    x, y = sig(t), sig(u)
    return hs(x,y)+sum(x[i][i]*y[i][i] for i in indices)
def slots(y, a):
    return tuple(y[i] for i in a)
def fixed(y):
    return p(y)/prod(fac(c) for c in Counter(y).values())/comb(n,len(y))
def permformula(blocks):
    d = sum(map(len,blocks))
    def value(a):
        r = F(1)
        for t in blocks:
            r *= amp(t,a[:len(t)])
            a = a[len(t):]
        return r
    # Two copies of the tensor normalization and the outer factorial divisor.
    return sum(value(a)*sum(value(b) for b in permutations(a))
               for a in permutations(indices,d))/prod(fac(len(t))**2*p(t) for t in blocks)

num = 0
for d in range(1,5):
    for t in combinations_with_replacement(labels,d):
        assert sum(sig(t)[i][i] for i in indices)==d
        if d>=2:
            for l in range(1,d):
                parts = (t[:l], t[l:])
                assert permformula(parts)==p(t)/prod(p(c) for c in parts)
                num += 1
print("group norms",num)
Ylist = list(combinations_with_replacement(labels,n))
assert sum(fixed(y) for y in Ylist)==1
for tau in [F(1,50),F(1,5),F(3,4)]:
    def term(a,b):
        return hs(sig(a),sig(b)) if link(a[:1],a[1:])>=tau and link(b[:1],b[1:])>=tau else F(0)
    # Compute disjoint part from all optical events, including collisions.
    table={t:term(t[:2],t[2:]) for t in product(labels,repeat=4)}
    lhs = sum(fixed(y)*sum(table[slots(y,t)] for t in permutations(range(n))) for y in Ylist)
    rhs = sum(p(t)*x for t,x in table.items())
    assert lhs == rhs and rhs>0
print("disjoint moment thresholds",3)

# On the replicated list each slot has a copy index and an observed mode.
# Use a deliberately large threshold and low truncation to make the dependence visible.
query = 2
@cache
def contribution(t):
    def local(b):
        return tuple(i for r,i in b)
    parts = [(a,) for a in t]
    while True:
        edge = next(((a,b) for a,b in combinations(range(len(parts)),2)
                     if parts[a][0][0]==parts[b][0][0]
                     and link(local(parts[a]),local(parts[b]))>=F(3,4)),None)
        if edge is None:
            break
        a,b=edge
        parts[a] += parts.pop(b)
    seen = {r for r,i in t}
    lists = {r:tuple(i for z,i in t if z==r) for r in seen | {0}}
    ratio = p(lists[0]+(query,))/(p(lists[0])*p((query,)))
    D = F(prod(p(x) for x in lists.values()))/prod(p(local(y)) for y in parts)
    return (ratio,)+tuple(ratio*D*(1-D)**a for a in range(3))
def newton(y,k,r):
    Y = tuple(product(range(r),y))
    out = [F(0)]*4
    for l in range(k+1):
        wt = F(sum((-1)**d*comb(len(Y)-l,d) for d in range(k-l+1)),fac(l))
        for t in permutations(Y,l): # slots distinguished even for repeated values
            for j,z in enumerate(contribution(t)):
                out[j]+=wt*z
    return out
nt = 0
diff = 0
for y in [(0,1,2,3),(1,1,3,4),(2,2,2,2),(3,4,4,4)]:
    for k in (1,2,3):
        q = [newton(y,k,r) for r in range(1,k+3)]
        assert all(row[0]==q[0][0] for row in q)
        for col in range(4):
            assert sum((-1)**j*comb(k+1,j)*row[col] for j,row in enumerate(q))==0
            c = sum((-1)**j*comb(k+1,j+1)*row[col] for j,row in enumerate(q[:-1]))
            if col==0:
                assert c==q[0][col]
            diff += int(c!=q[0][col])
            nt+=1
    assert newton(y,n,1)[0] == 0
assert diff>0
print("replica polynomials",nt,"nonconstant cases",diff)

# Average a contraction with one tied variable and one tied input coordinate.
# The 8-leg tour visits root, i, x, j, y, i, x, k, root.
col = [(2,-3),(5,7)]
root = (3,5)
def term(i,x,j,y,l,w,k):
    return root[i]*col[x][i]*col[x][j]*col[y][j]*col[y][l]*col[w][l]*col[w][k]*root[k]
bits = (0,1)
target = sum(term(i,x,j,y,i,x,k) for i,x,j,y,k in product(bits,repeat=5))
ave = 0
for a,b,c,d in product(bits,repeat=4):
    prob=F(1,4)*F(3**(2-c-d),16)
    X,Y=[z for z,w in enumerate((a,b)) if w],[z for z,w in enumerate((c,d)) if w]
    for u,v,w,z in product((-1,1),repeat=4):
        val=sum(term(i,x,j,y,l,t,k)*(u,v)[i]*(u,v)[l]*(w,z)[x]*(w,z)[t]
                for i,x,j,y,l,t,k in product(bits,X,bits,Y,bits,X,bits))
        ave += prob*F(8,16)*val # dyadic multiplier 2*4 once
assert ave==target and target!=0
print("exact averaged tour",target)

def conn(E,n):
    a=1
    for _ in range(n):
        for e in E:
            if e&a:
                a|=e
    return a==(1<<n)-1
def bipartitions(n):
    if n==0:
        yield ()
        return
    for P in bipartitions(n-1):
        yield P+(1<<(n-1),)
        for j in range(len(P)):
            yield P[:j]+(P[j]|1<<(n-1),)+P[j+1:]
def test(n,E):
    for P in bipartitions(n):
        if sum(sum(bool(e&x) for x in P)>=2 for e in E)<2*(len(P)-1):
            return 0
    # Find two disjoint connected spanning subfamilies.
    for mask in range(1,1<<len(E),2):
        if conn([e for j,e in enumerate(E) if (mask>>j)&1],n) and \
           conn([e for j,e in enumerate(E) if not ((mask>>j)&1)],n):
            return 1
    raise AssertionError((n,E))
cnt=good=0
for b,limit in [(3,4),(4,2)]:
    edges = [e for e in range(1<<b) if e.bit_count()>=2]
    for mult in product(range(limit),repeat=len(edges)):
        cnt+=1
        good+=test(b,[e for e,d in zip(edges,mult) for _ in range(d)])
print("hypergraphs",cnt,"meeting the partition condition",good)

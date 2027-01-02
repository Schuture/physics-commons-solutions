"""Exact scalar checks for the finite decisions, midpoint rule and tie example."""
from fractions import Fraction as F
from math import ceil, comb
if not __debug__:
    raise RuntimeError('Assertions are required')

def lower(m,k,v):
    # The common G of S4 is 17(1+v0)/2.
    v0=v+3*F(m,k)**2
    return 1-F(m,17)/(1+v0)
costs=[]
for m in range(4,17,2):
    for a,v in [(1,F(1,2)),(1,2),(F(1,2),2),(F(1,2),4)]:
        k=int(m*a)
        tau=F(1,2**20)
        sq=(F(k,2)*v/(1+v))**2*F(1,1+v)**k
        costs.append(sq*(F(m-1,m+1)/(4*m*tau))**2)
        assert lower(m,k,v)>F(1,256)
assert len(costs)==28 and min(costs)==F(1717986918400,12440502369)>1
print('28 cases: Plan 1 squared normalized lower bound at least',min(costs))
tests=[]
for m in range(2,15,2):
    for k,v in [(m,1),(m//2,2),(m,2)]:
        assert F(1,(1+v)**k)<=F(3,5)**2
        assert F(2,5)/(4*m)>=F(1,140)>F(1,256)
        tests.append(lower(m,k,v))
assert len(tests)==21 and min(tests)>=1-F(14,85)>F(1,256)
print('21 cases: clipping charge >= 1/140. First mixing charge at least',min(tests))
N=0
while F(3,2)**(2*N)<2**22:
    N+=1
assert N==19
rows=[F(1,2**(n+1)) for n in range(N+1)]
tail=1-sum(rows)
rows[0]+=tail
mesh=F(1,2**26)
assert mesh<=F(1,2**10)/(4*comb(2+2*N,2))
assert tail==F(1,2**20) and all((x/mesh).denominator==1 for x in rows)
print('Enumeration: cutoff',N,'exact TV',tail)
def pinned(x):
    return 2*ceil((x-1)/F(2))
assert [pinned(x) for x in (1,3,5)]==[0,2,4]
for i in range(1000):
    x=F(i,8)
    assert pinned(x)==min(range(0,130,2),key=lambda j: (abs(x-j),j))
print('Pinned split: nearest even with downward ties')
base=3*F(3,8)*F(1,2)**2
delta=2*F(1,2)*F(comb(6,3),4**3)*2*F(6,13)**6
assert base==F(9,32) and base+delta==F(44374401,154457888)
print('Tied top direction: unscaled weights',base,base+delta)

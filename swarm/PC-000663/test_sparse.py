"""Finite checks of the dyadic switch construction, Part XXVI."""
from math import log, exp
import itertools
import numpy as np
from fractions import Fraction as Q

for ell in [4,8,16,32]:
    # All possible local triggering intervals of length <= ell/4,
    # recording switches for one tile of left endpoints [0,ell-1].
    choices={0}
    for a in range(2*ell-1):
        for m in range(1,ell//4+1):
            mark=sum(1<<j for j in range(ell) if j<=a and a+m<=j+ell)
            choices.update({old|mark for old in choices})
    def runs(mask):
        return sum(1 for j in range(ell) if mask&(1<<j) and (j==0 or not mask&(1<<(j-1))))
    mx=max(runs(x) for x in choices)
    assert mx<=3 and len(choices) <= (ell+1)**6
    print("tile length, masks, largest runs",ell,len(choices),mx)
# Check a finite normalized entropy allowance and interval sizes.
logs=sum(12*log(2**j+1)/(2**j) for j in range(2,300))
assert logs<24*log(2.)
print("bound using dyadic sum",round(logs,8))
for k in [12,15,19]:
    for y in [2**k,2**k+1,2**k*1.6,2**(k+1)-.01]:
        l=2**k
        s=int(y/50)
        nmet=int(y/100)
        for left in [0,1,10,l//10,l//2,2*l-1,3*l-s]:
            for right in [3*l,4*l]:
                start=max(0,left-int(y/20))
                end=min(right,left+s+int(y/20))
                a=max(0,end-l)
                m=l-(end-start)-nmet
                assert 0<=a<=start<=left and end<=a+l<=right
                assert m>=y/4 and int(y/1e4)<=m/64
                assert max(y/100,y/(2*10**34))<=l/4
                assert y/(4*10**34)>l/(8*10**34)
print("dyadic rounding, padding, spectator count passed")
# On a connected tile: record a tiny pattern of nested Borel switches.
# Compare union bound by frozen sections with exact product grid measure.
N=12
grid=[Q(i,N) for i in range(-N,N+1)]
sums=np.zeros((2,2),int)
union=0
true=0
for x,y,z in itertools.product(grid, repeat=3):
    a=int(abs(x)<Q(1,3))
    b=int(abs(y+a*x/3)<Q(1,4))
    hits=np.zeros((2,2),int)
    for i,j in itertools.product(range(2),repeat=2):
        hits[i,j]=int(abs(x+i*y/3+j*z/5)<Q(1,14))
    sums+=hits
    union+=int(hits.any())
    true+=hits[a,b]
assert true<=union<=sums.sum()
print("adaptive event, frozen union, sum, grid",true,union,sums.sum(),len(grid)**3)
# Dyadic tail on toy scales.
w=1.e-3
N0=2**20
a=.006
c=.0008
for j in range(8,80,5):
    L=2**j
    tail=sum(w/2.**k*exp(-c*(2.**k/N0)**a) for k in range(j,200))
    assert tail<=2.001*w/L*exp(-c*(L/N0)**a)
print("active-site tail check passed")

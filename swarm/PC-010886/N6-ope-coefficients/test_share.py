"""Check the higher-order Taylor embedding and the assignment of parities."""
from random import Random
from radial import indices,require,leg,block_jets
from fractions import Fraction as F
from positive import make_legs
from paired import table,tables,short_legs
from share import use,padded
from math import factorial
def compare(L,H):
    rng=Random(17506+L)
    nn=len(indices(H))-len(indices(L))
    require(nn>0,'size')
    v=[[rng.randrange(-30,30) if k==2 or (i+j)%2 else 0
        for i,j in indices(L)] for k in range(4)]
    _,A=make_legs(L,v)
    _,B=make_legs(H,[r+[0]*nn for r in v])
    h=(F('.9'),F('1.1'))
    d=4
    a=padded(L,H,short_legs(L,h,A,d))
    b=short_legs(H,h,B,d)
    from paired import local_controls
    f=local_controls(L,*h,d)[-1]*factorial(L)
    g=local_controls(H,*h,d)[-1]*factorial(H)
    for x,y in zip(a,b):
        require(len(x)==len(y),'rows')
        for r,s in zip(x,y):
            require(len(r)==len(s) and all(g*u==f*w for u,w in zip(r,s)),'embedding')
    print('PASS embedding',L,H,flush=True)
def eligible():
    # With zero functional the sign is nonnegative.
    L,H,j=7,11,1
    _,od=make_legs(L,[[0]*len(indices(L)) for _ in range(4)])
    box=tuple(map(F,('.51','.52','1.3','1.4')))
    def q(d):return short_legs(L,(F('.905'),F('.96')),od,d)
    for k,target in ((4,False),(6,True)):
        tables.clear()
        table(H,k,j)
        got=use(L,j,2,9,box,q,[0]*4)
        require(got==target,'sharing level cut')
    print('PASS omission criterion',flush=True)
if __name__=='__main__':
    for i,j in ((3,6),(11,15),(25,29),(31,35),(37,41),(43,47),(43,51),(47,51)):
        compare(i,j)
    eligible()

"""Check every isolated odd coefficient against the original exact formula."""
from random import Random
from radial import block_jets,indices,mul,require
from positive import UNIT,make_legs,lows
from oddscalar import lower_sigma
from compact import packed
from paired import tables
import sys
def check(L,K):
    g=Random(17017+L)
    cols=[[g.randrange(-10**31,10**31) if j==2 or (a+b)%2 else 0
           for a,b in indices(L)] for j in range(4)]
    _,od=make_legs(L,cols)
    fac,Y=lower_sigma(L,K,od)
    S,f,W=block_jets(L,0,K,True)
    T,k,Q=block_jets(L,0,K,True,True)
    require(f==fac==k and S==T,'mixed denominators')
    direct=[]
    for X,Z in zip(W,Q):
        e=[[p+q for p,q in zip(u,v)] for u,v in zip(X,Z)]
        o=[[p-q for p,q in zip(u,v)] for u,v in zip(X,Z)]
        prod=packed if L>14 else mul
        a,b=prod(od[0],e),prod(od[1],o)
        direct.append([[x+y for x,y in zip(p,q)] for p,q in zip(a,b)])
    total=0
    for r,u,v in zip(Y,*direct):
        for y,x,z in zip(r,u,v):
            require(2*UNIT*y<=lows(x,z),'sigma lower monomial')
            total+=1
    print('PASS isolated mixed monomial lower bounds',L,K,total)
    tables.clear()
if __name__=='__main__':
    for ell,k in [(5,1),(7,8),(9,12),(13,18),(17,22),(23,28)]+[tuple(map(int,s.split(','))) for s in sys.argv[1:]]:
        check(ell,k)

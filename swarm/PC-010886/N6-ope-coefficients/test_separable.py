"""Compare two independent transforms of the exact radial recurrence.
The default cases are deliberately small. Optional extra cases use L,ell,K.
"""
import sys
from radial import direct_jets, require
from separable import both


def test(L,ell,K,mix=True):
    S,f,T=both(L,ell,K,mix)
    count=0
    for i,W in enumerate(T):
        U,g,V=direct_jets(L,ell,K,mix,bool(i))
        require(f==g and S>0 and U>0,'normalization')
        require(len(W)==len(V)==2,'quadratic components')
        for A,B in zip(W,V):
            require(len(A)==len(B),'jet count')
            for x,y in zip(A,B):
                require(len(x)==len(y) and all(U*a==S*b for a,b in zip(x,y)),'jet discrepancy')
                count+=len(x)
    print('PASS equal finite jets',L,ell,K,mix,'signed integer components',count,flush=True)


if __name__=='__main__':
    for args in ((5,2,6,False),(7,0,9),(11,4,14),(13,3,18)):
        test(*args)
    for extra in sys.argv[1:]:
        test(*map(int,extra.split(',')))

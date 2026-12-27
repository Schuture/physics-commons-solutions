"""Compare finite even sums by the direct and triangular transforms."""
from radial import angular,direct_jets,require
from separable import both
import time,sys
def test(L,ell,K):
    angular(L)
    t=time.monotonic()
    U,g,V=direct_jets(L,ell,K,False)
    t1=time.monotonic()
    S,f,(W,)=both(L,ell,K,False)
    t2=time.monotonic()
    require(f==g and S>0 and U>0,'normalization')
    count=0
    for A,B in zip(W,V):
        for r,q in zip(A,B):
            require(all(U*a==S*b for a,b in zip(r,q)),'different')
            count+=len(r)
    print('PASS equal even channels',L,ell,K,count,round(t1-t,2),round(t2-t1,2),flush=True)
if __name__=='__main__':
    for s in sys.argv[1:] or ['11,2,14','19,6,24','25,0,30','33,2,38','35,26,40','37,4,42','39,32,44']:
        test(*map(int,s.split(',')))

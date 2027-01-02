"""Compare the formal ratio recursion with enumeration of link reversals."""
from itertools import combinations,product
from functools import cache
from math import prod
from collections import Counter

def compare(n,oriented,test):
    N=n+1
    f=[(3*i+test)%5-2 for i in range(n)]
    def g(i,j):
        return (i+3*j+test)%7-3
    # independent reversal enumeration
    ref=[0]*N
    for subset in product((0,1),repeat=len(oriented)):
        incoming={}
        outgoing={}
        for idx,sel in enumerate(subset):
            if not sel: continue
            a,b=oriented[idx]
            if a in outgoing or b in incoming: break
            incoming[b]=idx
            outgoing[a]=idx
        else:
            if incoming.keys()!=outgoing.keys(): continue
            d=len(incoming)
            for mask in product((0,1),repeat=n-d):
                unmarked=[v for v in range(n) if v not in incoming]
                ref[d+sum(mask)]+=prod(g(incoming[v],outgoing[v]) for v in incoming)*prod(f[v]-1 for v,b in zip(unmarked,mask) if b)
    def mult(a,b):
        return [sum(a[i]*b[l-i] for i in range(l+1)) for l in range(N)]
    def inv(a):
        assert a[0]==1
        b=[1]
        for l in range(1,N):
            b.append(-sum(a[i]*b[l-i] for i in range(1,l+1)))
        return b
    out=[[i for i,(a,b) in enumerate(oriented) if a==v] for v in range(n)]
    @cache
    def ratio(start,pattern):
        path=[start]
        for i in pattern: path.append(oriented[i][1])
        v=path[-1]
        r=[1,f[v]-1]+[0]*(n-1)
        def loop(edges,seen):
            w=oriented[edges[-1]][1] if edges else v
            for e in out[w]:
                p=oriented[e][1]
                if p==v:
                    seq=edges+(e,)
                    term=prod(g(i,j) for i,j in zip(seq,seq[1:]+seq[:1]))
                    a=[0]*len(seq)+[term]+[0]*(n-len(seq))
                    for l in range(1,len(seq)): a=mult(a,inv(ratio(start,pattern+edges[:l])))
                    for i in range(N): r[i]+=a[i]
                elif p not in seen:
                    loop(edges+(e,),seen|{p})
        loop((),set(path)|set(range(start)))
        return r
    ans=[1]+n*[0]
    for v in range(n): ans=mult(ans,ratio(v,()))
    assert ans==ref
    return 1, int(sum(ref)==0), ratio.cache_info().currsize

if __name__=='__main__':
    graphs=[(2,[(0,1)]*3),(4,list(combinations(range(4),2))),
            (6,[(i,j) for i in range(3) for j in range(3,6)])]
    print('vertices  comparisons  zeros  distinct path calls')
    for n,edges in graphs:
        tests=[]
        for k,mask in enumerate(product((0,1),repeat=len(edges))):
            tests.append(compare(n,[e if b else e[::-1] for e,b in zip(edges,mask)],k))
        print(n,*map(sum,zip(*tests)))

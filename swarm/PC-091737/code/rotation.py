"""Exact checks for the centered rotations and the support count in Lemma 19.4."""
from itertools import combinations,product
from math import comb
from collections import defaultdict,Counter
from sympy import Matrix,Rational

# local order 00, 01, 10, 11
def check_local():
    z=Rational(3,4)
    d=Rational(4,5)
    R=Matrix([[d,0,0,-d*z],[0,1,0,0],[0,0,1,0],[d*z,0,0,d]])
    C=Matrix([[0,0,0,0],[1,0,0,0],[0,0,0,0],[0,0,1,0]])
    M=R.inv()*C*R
    assert M==d*Matrix([[0,0,z,0],[1,0,0,-z],[0,0,0,0],[0,0,1,0]])
    assert (R.inv()*C.T*R)[:,:2]==d*Matrix([[0,1],[0,0],[z,0],[0,-z]])

def check(n,j):
    # Each site is encoded by measured * 2 + spin. Enumerate all terms,
    # including both branches at a selected 10 site.
    subsets=[frozenset(c) for c in combinations(range(n),j)]
    groups=defaultdict(list)
    terms=0
    for w in product(range(4),repeat=n):
        a=w.count(1)+w.count(3)
        if w.count(1)!=w.count(2) or a>j:
            continue
        r=w.count(1)
        for S in subsets:
            if any(w[i]==1 for i in S):
                continue
            l=sum(w[i]==3 for i in S)
            branch=[i for i in S if w[i]==2]
            for g in range(len(branch)+1):
                for G in combinations(branch,g):
                    out=tuple(w[i] if i not in S else
                              0 if i in G else 3 if w[i]==2 else 1
                              for i in range(n))
                    old=tuple(w[i] if out[i] else 0 for i in range(n))
                    groups[(a,r,g,l,out)].append((old,S,w))
                    terms+=1
    pairs=Counter()
    for (a,r,g,l,out),entries in groups.items():
        splits=defaultdict(list)
        for old,S,w in entries:
            splits[old].append((S,w))
        assert len(splits)<=2**a*comb(j+a,r+l)*2**(r+l)
        for entries in splits.values():
            for S,_ in entries:
                for _,w in entries:
                    pairs[a,r,g,l,S,w]+=1
    for (a,r,g,l,S,w),number in pairs.items():
        assert number<=comb(j,g)*comb(a,g)
    return terms,len(groups),len(pairs)

if __name__=='__main__':
    check_local()
    print('sites  creation terms  output groups  pairs after Cauchy-Schwarz')
    for n in range(1,8):
        print(n,*map(sum,zip(*(check(n,j) for j in range(1,n+1)))))

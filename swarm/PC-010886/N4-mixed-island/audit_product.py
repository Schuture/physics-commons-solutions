#!/usr/bin/env python3
"""Short character check for the two-copy example, NOTES §12.
Uses only ordinary integers. Weights below are twice magnetic weights.
"""
from collections import Counter


def one(limit=3):
    # Exterior products of one-fermion modes of dimension k and spin k-1/2.
    states=Counter({(0,0,0):1})
    for k in range(1,limit+1):
        for w in range(-(2*k-1),2*k,2):
            more=Counter()
            for (d,m,p),n in states.items():
                if d+k<=limit:
                    more[d+k,m+w,1-p]+=n
            states.update(more)
    return {(d,m):v for (d,m,p),v in states.items() if not p}


def pair(chars,parity,limit=3):
    # Symmetric/antisymmetric square, graded by total D and weight.
    total=Counter()
    for (a,m),v in chars.items():
        for (b,k),u in chars.items():
            if a+b<=limit:
                total[a+b,m+k]+=v*u
        if 2*a<=limit:
            total[2*a,2*m]+=parity*v
    if not all(v>=0 and v%2==0 for v in total.values()):
        raise ValueError('exchange eigenspaces')
    return {(d,m):v//2 for (d,m),v in total.items() if v}


def spins(chars):
    highest={}
    for (d,m),v in chars.items():
        if m%2 or chars.get((d,-m))!=v:raise ValueError('weights')
        if m<0:continue
        n=v-chars.get((d,m+2),0)
        if n<0:raise ValueError('representation')
        if n:highest[d,m//2]=n
    return dict(sorted(highest.items()))


if __name__=='__main__':
    # Counts all states, including derivative descendants.
    c=one()
    expected={(0,0):1,(2,0):1,(3,1):1,(3,2):1}
    if spins(c)!=expected:raise ValueError('one copy')
    for p in [1,-1]:
        s=spins(pair(c,p))
        if p<0:del expected[0,0]
        if s!=expected:raise ValueError('two copies')
        print('exchange eigenvalue',p,'(dimension, spin) multiplicities',s)
    print('FREE PRODUCT CHARACTER CHECK PASSED')

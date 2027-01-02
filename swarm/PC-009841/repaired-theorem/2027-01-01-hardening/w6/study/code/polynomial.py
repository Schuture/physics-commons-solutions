"""Exact algebraic descriptions of three eight-mode structured gap witnesses.
The eigensolver is not called. The intervals below are proposed rational
endpoints. Both the eigenvalue and its ordering are checked independently.
"""
from fractions import Fraction as Q
from math import lcm,gcd
from pathlib import Path
import json
import certify as c


def balanced():
    # Containment on i left and j right modes of the Hadamard block,
    # multiplied by the two remaining independent ordinary pair factors.
    def prob(s):
        i,j = (s&3).bit_count(),(s&12).bit_count()
        if min(i,j)==0:
            v = Q(1,9)
        elif min(i,j)==2:
            v = Q(1)
        elif max(i,j)==1:
            v = Q(1,6)
        else:
            v = Q(1,3)
        for pair in [48,192]:
            if s&pair!=pair:
                v /= 3
        return v
    p = [prob(s) for s in range(256)]
    for bit in range(8):
        for s in range(256):
            if s>>bit&1:
                p[s] -= p[s^(1<<bit)]
    assert min(p)==0 and sum(p)==1 and sum(t>0 for t in p)==40
    return p


def count_kernel(p,b):
    # Group by sorted click counts on the two special legs. Spectator pairs
    # are ignored. Test equality of aggregated rows on EVERY support state.
    def label(s):
        mask = (1<<b)-1
        return tuple(sorted(((s&mask).bit_count(),((s>>b)&mask).bit_count())))
    types = sorted({label(s) for s in range(256) if p[s]})
    n = len(types)
    assert n==1+b*(b+1)//2
    rows = {}
    for s in range(256):
        if p[s]==0:
            continue
        a = label(s)
        row = [Q(0)]*n
        for t,H in c.edges(s):
            post = [(types.index(label(z)),v*p[z]) for z,v in c.edges(t) if p[z]]
            total = sum(w for _,w in post)
            assert total>0
            for j,w in post:
                row[j] += Q(H,16)*w/total
        assert sum(row)==1 and min(row)>=0
        assert row==rows.setdefault(a,row)
    return types,[rows[z] for z in types]


def polynomial(K):
    # det(xI-(I-K))/x by Newton identities, descending powers, primitive.
    n = len(K)
    M = [[Q(i==j)-K[i][j] for j in range(n)] for i in range(n)]
    A = M
    coeff = [Q(1)]
    traces = []
    for k in range(1,n+1):
        traces.append(sum(A[i][i] for i in range(n)))
        coeff.append(-sum(x*y for x,y in zip(coeff,reversed(traces)))/k)
        if k<n:
            A = [[sum(x*y for x,y in zip(row,col)) for col in zip(*M)] for row in A]
    assert coeff[-1]==0 and coeff[-2]!=0
    den = lcm(*(x.denominator for x in coeff))
    z = [int(x*den) for x in coeff[:-1]]
    h = gcd(*z)
    return [x//h for x in z]


def value(poly,g):
    a = Q(0)
    for z in poly:
        a = a*g+z
    return a


def exact(k,center):
    p = balanced() if k==8 else c.structured(k)[0]
    assert p[0]>0 and sum(p)==1
    types,K = count_kernel(p,2 if k==8 else 5-k//2)
    P = polynomial(K)
    lo,hi = Q(center-1,10**11),Q(center+1,10**11)
    assert 0<lo<hi<1
    assert value(P,lo)*value(P,hi)<0
    # Positive at lo, positive on the subspace with vacuum coordinate
    # zero at hi. The sign change forces exactly one eigenvalue in (lo,hi).
    lower = [int(t*c.SCALE) for t in p]
    upper = [c.ceil(t.numerator*c.SCALE,t.denominator) for t in p]
    c.check_pos(c.matrix(lower,upper,lo,True))
    B = c.matrix(lower,upper,hi,True)
    assert len(B)==sum(t>0 for t in p)
    c.check_pos([row[1:] for row in B[1:]])
    return dict(k=k,case='balanced' if k==8 else 'split',support=len(B),
            lower=f'0.{center-1:011d}',upper=f'0.{center+1:011d}',
            classes=types,kernel=[[str(x) for x in row] for row in K],
            primitive_descending=P)


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Assertions are required')
    test = [(2,6147843375),(4,6706412997),(8,11677377855)]
    rows = [exact(k,i) for k,i in test]
    for row in rows:
        print(row['k'],row['case'],row['support'],row['lower'],row['upper'],
              'degree',len(row['primitive_descending'])-1)
        print(row['primitive_descending'])
    path = Path(__file__).resolve().parent/'data'/'polynomial.json'
    path.write_text(json.dumps(rows,indent=1)+'\n')

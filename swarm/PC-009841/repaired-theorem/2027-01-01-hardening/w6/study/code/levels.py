"""Exact exchangeable circuits, via rational quadratic forms on subset levels.
All irreducible strings are included. No eigensolver, floats or array library.
"""
from fractions import Fraction as Q
from math import comb, isqrt
from pathlib import Path
import csv

ROOT = Path(__file__).resolve().parent / 'data'
S = 2**224
DEN = 10**12


def split(m,nu):
    # nu is a Fraction. p[h] denotes the mass at one specific mask of size h.
    a,b = nu.numerator,nu.denominator
    z = []
    for h in range(m+1):
        num = b*m*m
        den = num+a*(m*m-h*h)
        x = isqrt(S*S*num//den)
        z.append((x,x+int(x*x*den!=S*S*num)))
    assert z[-1]==(S,S)
    p = []
    for h in range(m+1):
        L = R = 0
        for i in range(h+1):
            w = comb(h,i)
            if (h-i)%2:
                L -= w*z[i][1]
                R -= w*z[i][0]
            else:
                L += w*z[i][0]
                R += w*z[i][1]
        assert 0<L<=R
        p.append((Q(L,S),Q(R,S)))
    assert (sum(comb(m,h)*p[h][0] for h in range(m+1))<=1<=
            sum(comb(m,h)*p[h][1] for h in range(m+1)))
    return p


def build(m,p,j,lower):
    # (1-g)D + C on the string starting at level j. Integer w are
    # squared norms relative to the initial unit vector, not multiplicities.
    n = m+1-2*j
    w = [comb(n-1,i) for i in range(n)]
    D = []
    C = [[Q(x*y if j==0 else 0) for x in w] for y in w]
    for i in range(n):
        h = i+j
        D.append(w[i]/p[h][int(lower)])
        r = int(not lower)
        d = m*p[h][r]
        if h>0:
            d += h*p[h-1][r]
        if h<m:
            d += (m-h)*p[h+1][r]
        tmp = [(i,m)]
        if i>0:
            tmp.append((i-1,i))
        if i+1<n:
            tmp.append((i+1,n-i-1))
        for s,x in tmp:
            for t,y in tmp:
                C[s][t] -= w[i]*x*y/(2*m*d)
    return D,C


def inertia(g,block):
    # Sign by successive rational Schur complements. A negative pivot
    # after positive pivots is a negative direction of the full form.
    D,C = block
    n = len(D)
    A = [row.copy() for row in C]
    for i in range(n):
        A[i][i] += (1-g)*D[i]
        pivot = A[i][i]
        if pivot<=0:
            return -1 if pivot<0 else 0
        for k in range(i+1,n):
            x = A[k][i]/pivot
            if x:
                for l in range(i+1,k+1):
                    A[k][l] -= x*A[l][i]
    return 1


def blocks(m,p,lower):
    # Count dimensions of the orthogonal strings, including multiplicities.
    js = range(m//2+1)
    assert sum((m+1-2*j)*(comb(m,j)-(comb(m,j-1) if j else 0)) for j in js)==1<<m
    return [build(m,p,j,lower) for j in js]


def bracket(m,nu):
    lower = blocks(m,split(m,nu),True)
    upper = blocks(m,split(m,nu),False)
    def pos(i):
        return all(inertia(Q(i,DEN),b)==1 for b in lower)
    def neg(i):
        return [j for j,b in enumerate(upper) if inertia(Q(i,DEN),b)<0]
    l,h = 0,DEN
    while h-l>1:
        mid = (l+h)//2
        if pos(mid):
            l = mid
        elif neg(mid):
            h = mid
        else:
            l,h = mid-1,mid+1
            break
    assert 0<l<h<DEN and pos(l)
    which = neg(h)
    assert which
    assert Q(l,DEN)>1/(17*(1+nu)*m)
    return l,h,which


def main():
    # Equal product squeezers at nu=3 give the uniform mask distribution.
    # Then K=H^2, with gap 1-(1-1/m)^2 by the parity characters.
    for m in range(2,13):
        p = [(Q(1,1<<m),)*2]*(m+1)
        g = 1-(1-Q(1,m))**2
        eps = Q(1,DEN)
        assert all(inertia(g-eps,b)>0 for b in blocks(m,p,True))
        assert any(inertia(g+eps,b)<0 for b in blocks(m,p,False))
    print('11 product circuits at mean 3 checked against exact spectrum',flush=True)
    table = []
    cases = {}
    for m in range(2,13):
        for v in ('1/10000','1/5','1/4','2','12','25','1000'):
            nu = Q(v)
            l,h,which = bracket(m,nu)
            table.append([m,v,f'0.{l:012d}',f'0.{h:012d}',' '.join(map(str,which))])
            cases[m,nu]=(Q(l,DEN),Q(h,DEN))
        print('m',m,'nu=1000 bracket',table[-1][2:4],flush=True)
    # Compare to decimal strings from the independent numerical sweep only
    # after all rational enclosures have been proved.
    count = 0
    with (ROOT/'sweep.csv').open(newline='') as stream:
        for row in csv.DictReader(stream):
            if row['kind']!='split':
                continue
            m = int(row['measured'])
            if m==1:
                assert Q(row['gap'])==1
                continue
            l,h = cases[m,Q(row['nu'])]
            assert l-Q(1,10**10)<Q(row['gap'])<h+Q(1,10**10)
            count += 1
    with (ROOT/'levels.csv').open('w',newline='') as out:
        w = csv.writer(out,lineterminator='\n')
        w.writerow(['m','nu','lower','upper','negative_strings'])
        w.writerows(table)
    print('rational gap intervals',len(table),'sweep comparisons',count)

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Assertions are required')
    main()

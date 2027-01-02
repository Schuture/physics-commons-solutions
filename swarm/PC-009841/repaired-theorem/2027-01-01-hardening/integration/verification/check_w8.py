"""Audit the two W8 tilings, stored margins, counts and upper bounds in Appendix O.
Standard Python only. This checks records, without redoing interval integration.
With no arguments use the compressed records included here. Alternatively give
the directory of original group*.tsv files (with an mpfr subdirectory).
"""
from pathlib import Path
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product, zip_longest
import gzip, sys

root = Path(sys.argv[1]) if len(sys.argv) == 2 else Path(__file__).parent/'w8'
one = 1 << 200
u = (0,one)
s = one >> 6
domains = [[(u,(s,one),u),(u,(0,s),(0,63*s))],
           [(u,(s,one),u)],[(u,(one>>68,s),u)],[(u,(0,s),(0,2*s))]]
sizes = [(9596,12,937089),(6213,6,591809),(17862,2,4143574),(132,2,14487)]
values = [['-8.6747002e-6','-1.4145589e-5','-3.9532481e-23','-3.9477530e-2','-2.5226508e-2'],
          ['-8.6758189e-6','-1.4148655e-5','-3.9532759e-23','-3.9477532e-2','-2.5226508e-2']]
def require(ok,detail):
    if not ok:
        raise ValueError(detail)

@lru_cache(None)
def scaled(h):
    mantissa, exponent = h.split('p')
    head,_,tail=mantissa.partition('.')
    power = 200 + int(exponent)-4*len(tail)
    require(power>=0,h)
    return int(head+tail,16) << power

def charge(box, coefficient, net):
    for i,j,k in product((0,1),repeat=3):
        net[(box[0][i],box[1][j],box[2][k])] += coefficient*(-1)**(i+j+k)

def limits(g,lower):
    if g == 3:
        return [-5*(one>>7),-103*(one>>12)]
    return [-lower//1024 if g==2 else -(one>>17)]

def passes(v,threshold):
    return all(a<b for a,b in zip(v,threshold,strict=True))

def records(g,folder):
    f=root/folder/f'group{g}.tsv'
    stream = f.open() if f.exists() else gzip.open(str(f)+'.gz','rt')
    with stream:
        for line in stream:
            flds=line.split()
            require(len(flds)==13 and int(flds[0])==g,'bad record')
            yield flds

def check(g):
    net=Counter()
    panels=depth=number=0
    best=[[-one*10]*len(limits(g,1)) for _ in values]
    for n,(a,m) in enumerate(zip_longest(records(g,''),records(g,'mpfr')),1):
        require(a and m and a[:11]==m[:11],(g,n,'different grid or method'))
        box=[tuple(map(scaled,a[i:i+2])) for i in (5,7,9)]
        require(all(0<=l<r<=one for l,r in box),(g,n,'degenerate'))
        charge(box,1,net)
        limits_g=limits(g,box[1][0])
        require(0<=int(a[1])<=22 and 0<int(a[3])<=8000,(g,n,'budget'))
        depth=max(depth,int(a[1]))
        panels+=int(a[3])
        arb,mpfr=(list(map(scaled,r[11:])) for r in (a,m))
        require(g==3 or (arb[0]==arb[1] and mpfr[0]==mpfr[1]),(g,n,'duplicated field'))
        if g!=3: arb,mpfr=arb[:1],mpfr[:1]
        require(passes(arb,limits_g) and passes(mpfr,arb),(g,n,'strict endpoint'))
        number+=len(arb)
        for j,row in enumerate([arb,mpfr]):
            best[j]=list(map(max,best[j],row))
    for box in domains[g]:
        charge(box,-1,net)
    require(not any(net.values()),(g,'nonzero vertex'))
    require((n,depth,panels)==sizes[g],(g,n,depth,panels))
    for j,row in enumerate(best):
        for i,val in enumerate(row):
            printed=values[j][g+i]
            last=Fraction(10)**(int(printed.split('e')[1])-7)
            require(0<=Fraction(printed)-Fraction(val,one)<last,(g,j,printed))
    print(f'Group {g}   {n} leaves, max depth {depth}, {panels} panels, all vertices cancel, strict margins and printed ceilings pass')
    return number,panels
if __name__=='__main__':
    for group in range(4):
        limit=limits(group,s)
        for i,entry in enumerate(limit):
            sample=[x-1 for x in limit]
            require(passes(sample,limit),'strict interior')
            sample[i]=entry
            require(not passes(sample,limit),'equality must fail')
    count,panels=map(sum,zip(*(check(g) for g in range(4))))
    require((count,panels)==(33935,5686959),'aggregate')
    print(count,'strict MPFR improvements;',panels,'accepted panels per arithmetic. Equality regression passes.')

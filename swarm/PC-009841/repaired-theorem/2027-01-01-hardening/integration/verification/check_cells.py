#!/usr/bin/env python3
"""Independent all-leaf check. Integer cells and bit masks, no vertex sums."""
from collections import Counter
from functools import lru_cache
from pathlib import Path
import gzip
U = 1 << 160   # strictly finer than all printed coordinates and endpoints

@lru_cache(None)
def exact(s):
    m, exp = s.split("p")
    a, _, b = m.partition(".")
    i = int(a+b,16)
    shift = 160 + int(exp) - 4*len(b)
    if shift < 0:
        assert i % (1 << -shift) == 0
        return i >> -shift
    return i << shift

def check(base, g):
    # Fill the omitted group 0 notch artificially, then test a rectangular solid.
    box = [(0,U,0,U//64,63*U//64,U)] if g == 0 else []
    target = [(0,U,0,U,0,U), (0,U,U//64,U,0,U), (0,U,U>>68,U//64,0,U),
              (0,U,0,U//64,0,U//32)][g]
    panels = depth = 0
    modes = Counter()
    worst = [(-U,0,''),(-U,0,'')]
    with gzip.open(base/f'group{g}.tsv.gz','rt') as inp:
        rows=inp.read().splitlines()
    for i,r in enumerate(rows,1):
        f = r.split()
        assert len(f)==13 and int(f[0])==g and 0 <= int(f[1]) <= 22 and int(f[3])>0
        b = tuple(map(exact,f[5:11]))
        assert all(target[j]<=b[j]<b[j+1]<=target[j+1] for j in [0,2,4])
        box.append(b)
        modes[f[2]] += 1
        panels += int(f[3])
        depth = max(depth,int(f[1]))
        for k in range(2):
            t = exact(f[11+k])
            if g==3:
                assert t < -[5*U//128,103*U//4096][k]
            else:
                assert f[11]==f[12]
                limit = (b[2]>>10 if g==2 else U>>17)
                assert t < -limit
            worst[k] = max(worst[k],(t,i,f[11+k]))
    idx=[]
    for j in [0,2,4]:
        edges=sorted({v for b in box for v in b[j:j+2]})
        assert (edges[0],edges[-1])==target[j:j+2]
        idx.append({x:i for i,x in enumerate(edges)})
    X,Y,Z=idx
    # One bit per open z interval, for every open (x,y) grid cell.
    grid=[[0]*(len(Y)-1) for _ in range(len(X)-1)]
    for x,X1,y,Y1,z,Z1 in box:
        mask=(1<<Z[Z1])-(1<<Z[z])
        for j in range(X[x],X[X1]):
            for k in range(Y[y],Y[Y1]):
                assert not grid[j][k] & mask
                grid[j][k] |= mask
    full=(1<<(len(Z)-1))-1
    assert all(v==full for row in grid for v in row)
    print(g, 'leaves',sum(modes.values()),'panels',panels,'depth',depth,
          'partition', [len(d)-1 for d in idx], 'maxima', [w[1:] for w in worst[:2 if g==3 else 1]])
    print('   ',dict(sorted(modes.items())))
    return panels

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions are required')
    assert U - (63*U//64)**2//U < U//32 and U>>68 < U>>60
    for subdir in ('','mpfr'):
        base=Path(__file__).resolve().parent/'w8'/subdir
        print(subdir.upper() or 'Arb')
        assert sum(check(base,g) for g in range(4))==5686959
        print('Independent compressed-cell check passed.')

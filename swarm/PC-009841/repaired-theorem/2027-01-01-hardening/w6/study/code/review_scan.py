"""Diagnostic only. Test some fully specified common QR protocols against
the three rounded values. This is not a way to recover missing provenance.
"""
from optics import *
from itertools import product
import multiprocessing as mp
import argparse

targets = dict(zip((2,4,8),(.08865,.10614,.15593)))

def batch(arg):
    seed,legacy,thin,interlaced,skip = arg
    def fresh():
        r = np.random.RandomState(seed) if legacy else np.random.default_rng(seed)
        if skip:
            r.standard_normal(skip)
        return r
    def gap(r,k):
        q = 8 if not thin else k
        if interlaced:
            z = r.standard_normal((8,q,2)).view(np.complex128).reshape((8,q))
        else:
            z = r.standard_normal((8,q))+1j*r.standard_normal((8,q))
        # Positive R phase correction is a column sign, irrelevant to B.
        u = np.linalg.qr(z)[0][:,:k]
        p = mass(pair(u))
        assert np.min(p)>0
        return spectrum(p,tol=1.e-9)[0]
    def good(r,k,n):
        z = min(gap(r,k) for _ in range(n))
        return round(z,5)==targets[k]
    wins = []
    n2 = n4 = 0
    r0 = fresh()
    best = 1.
    for n in range(1,11):
        best = min(best,gap(r0,2))
        if best<.088645:
            break
        if round(best,5)!=targets[2]:
            continue
        n2 += 1
        for sequential in (False,True):
            r = fresh()
            if sequential:
                r.standard_normal(16*(2 if thin else 8)*n)
            if not good(r,4,n):
                continue
            n4 += 1
            if not sequential: r = fresh()
            if good(r,8,n):
                wins.append((arg,n,sequential))
    return n2,n4,wins

def seedset():
    seeds = set(range(10000))
    seeds.update([31415,314159,31415926,271828,27182818,8675309,12345,123456,1234567,
                  12345678,123456789,202612,202701,20270101,20251231,20260101])
    seeds.update(range(20261201,20261232))
    return sorted(seeds)

def jobs(extra):
    if extra:
        # Additional offsets if a previous run consumed complete Gaussian arrays.
        s = list(range(20))+[23,32,42,64,77,99,100,123,234,321,456,555,777,999,1000,
               1234,12345,2024,2025,2026,2027,20261230,20261231,314159,20270101]
        skips = set(n*d for n in range(1,11) for d in
                    (8,16,18,24,32,40,48,50,64,72,80,96,100,104,112,128,136,144,
                     192,200,216,256,288,312,384,512,600,768,1024))
        return product(s,(0,1),(0,1),(0,1),sorted(skips))
    return product(seedset(),(0,1),(0,1),(0,1),[0])

if __name__=='__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--extra',action='store_true')
    p.add_argument('--workers',type=int,default=4)
    args = p.parse_args()
    with mp.Pool(args.workers) as pool:
        out = list(pool.imap(batch,jobs(args.extra),chunksize=15))
    print('settings',len(out),'extra',args.extra)
    print('k2 hitting prefixes (before choice to restart or continue)',sum(a for a,b,c in out))
    print('k2 and k4 hitting prefixes',sum(b for a,b,c in out))
    print('triple hits',sum((c for a,b,c in out if c),[]))

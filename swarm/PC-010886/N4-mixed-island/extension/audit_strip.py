#!/usr/bin/env python3
"""Finite physical comparisons for the 45 strip rows, independent of Arb."""
from strip import records,p
from audit import sample,tests
import audit
import argparse
from collections import Counter
from multiprocessing import get_context
from time import perf_counter

def main(workers):
    t=perf_counter()
    tests()
    p.ctx.threads=1
    p.DELTA=p.Q(1,25)
    p.PRICE=p.Q(1,4)
    audit.PRIMARY=True
    tasks=records()
    seen=set()
    total=Counter()
    bad=[]
    with get_context('fork').Pool(workers) as pool:
        for k,kind,n,short,negative in pool.imap_unordered(sample,tasks):
            p.require(n==6 and short==0 and k not in seen)
            seen.add(k)
            total[kind]+=1
            bad.extend((k,d) for d in negative)
            print('PASS',k,kind,n,'additional scalar dimensions',flush=True)
    p.require(seen=={k for k,r in tasks})
    print('Negative upper endpoints without correction',len(bad),sorted(bad))
    print('STRIP POINT TESTS PASSED',dict(total),len(seen),'rows',round(perf_counter()-t,3),'s')


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--workers',type=int,choices=range(1,9),default=4)
    main(ap.parse_args().workers)

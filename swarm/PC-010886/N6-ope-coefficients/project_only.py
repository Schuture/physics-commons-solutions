"""Replay the final combinations conditional on all preceding spectral signs."""
import argparse
import contextlib
from collections import defaultdict
import io
import time
import multiprocessing as mp
import envelope
import verify
from radial import require,block_jets,levels
from paired import tables


def collect(group):
    t=time.monotonic()
    order,items=group
    result=dict(map(envelope.work,items))
    tables.clear()
    levels.cache_clear()
    block_jets.cache_clear()
    print('Joint controls',order,len(result),'rows',round(time.monotonic()-t,1),'seconds',flush=True)
    return result


def main():
    opt=argparse.ArgumentParser(description=__doc__)
    opt.add_argument('--workers',type=int,default=4)
    n=opt.parse_args().workers
    require(1<=n<=8,'worker count')
    t=time.monotonic()
    with contextlib.redirect_stdout(io.StringIO()):
        plans=[verify.original([]),verify.no_gap([])]
    groups=defaultdict(list)
    for p in plans:
        for tag,row,domain in p.combination.tasks:
            groups[tuple(row[4][:3])].append((tag,row,domain))
    inputs=sorted(groups.items(),reverse=True)
    values={}
    with mp.get_context('fork').Pool(n) as pool:
        for got in pool.imap_unordered(collect,inputs):values.update(got)
    for p in plans:p.combination.check(values)
    for p in plans:verify.report(p)
    print('PASS combinations conditional on earlier bounds and signs, seconds',round(time.monotonic()-t,1))


if __name__=='__main__':main()

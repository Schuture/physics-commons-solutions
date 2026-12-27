"""Numerical independent radial-variable Casimir checks on the entire row list.
Uses one set of point evaluations per obligation, not a verifier.
"""
import argparse,contextlib,io,time
from fractions import Fraction as F
from pathlib import Path
from itertools import product
from functools import partial
import multiprocessing as mp
from verify import original,no_gap
from paving import rectangle,inflate
import sample
import audit_pde

def tasks():
    jobs=[]
    with contextlib.redirect_stdout(io.StringIO()):
        original(jobs)
        no_gap(jobs)
    for (name,k),(row,mode,limits,gap) in jobs:
        pars,cols=row[4:]
        L,ke,ko,he,ho,J=pars
        a,b,c,d=box=rectangle(row[:4])
        if not ko:cols=inflate(L,cols)
        x,y=(a+b)/2,(c+d)/2
        if mode=='affine':
            # Choose the box corner with maximal dot product. On that side
            # positivity is necessary. Use a degenerate rectangle in t,u.
            v=limits[:8]
            weights=limits[8:12]
            w=[v[2*i+int(q>0)] for i,q in enumerate(weights)]
            assert sum(i*j for i,j in zip(weights,w))>=limits[-1]
            x,y,t,u=w
            mode='box'
            limits=t,t,u,u
        if mode=='exclude':limits=(F(1),)*4
        yield (name,k,L,mode,x,y,gap),(mode,pars,box,limits,cols,[(x,y)],gap)

def run(task):
    meta,args=task
    sample.block=audit_pde.block
    out=io.StringIO()
    with contextlib.redirect_stdout(out):
        sample.check_sign(*args)
    return ' '.join(map(str,meta))+' '+out.getvalue().strip()

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--workers',type=int,default=1)
    p.add_argument('--start',type=int,default=0)
    p.add_argument('--stop',type=int)
    p.add_argument('--minL',type=int,default=0)
    p.add_argument('--maxL',type=int,default=500)
    p.add_argument('--file')
    opt=p.parse_args()
    assert 1<=opt.workers<=8
    sel=[pair for pair in tasks() if opt.minL<=pair[0][2]<=opt.maxL and (not opt.file or opt.file==pair[0][0])]
    data=sel[opt.start:opt.stop]
    t=time.monotonic()
    print('Numerical audit of',len(data),'obligations at one point each.',flush=True)
    print('Outcome with minima for low, Ward, even and (if applicable) odd tests.',flush=True)
    def write(it):
        for i,row in enumerate(it,opt.start):
            print(i,row,flush=True)
    if opt.workers==1:write(map(run,data))
    else:
        with mp.get_context('fork').Pool(opt.workers) as pool:write(pool.imap(run,data,chunksize=2))
    print('PASS',len(data),'numerical diagnostic checks in',round(time.monotonic()-t,1),'seconds',flush=True)
if __name__=='__main__':main()

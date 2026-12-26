"""Allow one more L-BFGS pass for trajectories stopped above the force target.

A restart from the same trajectory does not count as a new random start.
The pool stores its first-pass diagnostics at the affected indices as well.
Use after run_plan.py and before refine_splits_and_large.py.
"""
from __future__ import annotations

import argparse
import numpy as np
from prepare_cells import POTS,cellfile
from search import Engine,POOLS,minimize
from refine_splits_and_large import parse_key


def retry(engine,path):
    label,pot,b,n=parse_key(path.stem)
    tol=.0002 if b=='F' else .004
    with np.load(path) as p:
        if 'retry_index' in p:
            return
        ix=np.flatnonzero(p['fmax']>tol)
        if not len(ix):
            return
        d={k:p[k] for k in p}
    with np.load(cellfile(label,pot)) as c:
        box,nfe=c['box'],len(c[b])
    d['retry_index']=ix
    for field in ['energy','fmax','final','evals','steps']:
        d['before_'+field]=d[field][ix].copy()
    # The first high-load G6 trial series used one long continuation.
    # For the other G6 runs, reset the quasi-Newton history every 40
    # iterations to avoid repeated backtracking with the same metric.
    blocks=[40]*8+[30] if label=='G6' and not (b=='G' and n==35) else [350]
    for i in ix:
        ne=it=0
        x=d['final'][i]
        for block in blocks:
            e,x,f,nev,nit=minimize(engine,x,nfe,box,tol=tol,limit=block)
            it+=nit
            ne+=nev
            if f<=tol or nit==0:
                break
        print(path.stem,i,'fmax',d['fmax'][i],f,'dE',e-d['energy'][i],flush=True)
        assert e<=d['energy'][i]+1.e-6
        d['energy'][i],d['final'][i],d['fmax'][i]=e,x,f
        d['evals'][i]+=ne
        d['steps'][i]+=it
    tmp=path.with_suffix('.partial.npz')
    np.savez_compressed(tmp,**d)
    tmp.replace(path)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--pots',nargs='+',default=POTS)
    ap.add_argument('--labels',nargs='+')
    a=ap.parse_args()
    for pot in a.pots:
        eng=Engine(pot)
        for path in sorted(POOLS.glob(f'*_{pot}_*.npz')):
            if '.' in path.stem or (a.labels and path.stem.split('_')[0] not in a.labels):
                continue
            retry(eng,path)
        eng.close()

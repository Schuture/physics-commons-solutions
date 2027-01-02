"""Run a specified group of diagnostics. Uses an indexed seed per attempt."""
import os
for key in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key]='1'
import argparse,time,json,importlib
from multiprocessing import Pool
from collections import Counter
from pathlib import Path
import numpy as np

def design(group):
    if group=='truth':
        for m in (50,100,200,400): yield 1200,(.02,.8,m,1.,0.,15)
        for m in (50,100,200,400): yield 1600,(.1,1.,m,.2,.3,18)
        for m in (80,160,240,400): yield 1200,(.05,4.,m,.1,.35,18)
        for m in (50,100): yield 600,(.1,1.,m,1.,0.,17)
    else:
        yield from importlib.import_module(group).design()

def execute(arg):
    group,pars,seed=arg
    return importlib.import_module(group).sample(pars,seed)

def summarize(rows):
    r={'reasons':dict(Counter(x.get('abort','ok') for x in rows)),'stats':{}}
    for k in sorted(set().union(*rows)-{'abort'}):
        xs=np.array([x[k] for x in rows if k in x],float)
        assert np.isfinite(xs).all(),k
        r['stats'][k]=dict(n=len(xs),mean=xs.mean(),se=xs.std()/np.sqrt(len(xs)),
                           sd=xs.std(),min=xs.min(),median=np.median(xs),
                           p90=np.quantile(xs,.90),p99=np.quantile(xs,.99),max=xs.max())
    return r

if __name__=='__main__':
    arg=argparse.ArgumentParser()
    arg.add_argument('group')
    arg.add_argument('-j',type=int,default=4)
    arg.add_argument('-n',type=int)
    arg.add_argument('--suffix',default='')
    arg.add_argument('--seed',type=int,default=31122026)
    arg.add_argument('--start',type=int,default=0)
    arg.add_argument('--stop',type=int)
    a=arg.parse_args()
    assert 1<=a.j<=8
    base=Path(__file__).resolve().parent
    file=base/(a.group+a.suffix+'.jsonl')
    configs=list(design(a.group))
    with file.open('a' if a.start else 'w') as out, Pool(a.j) as pool:
        for i,(count,cfg) in enumerate(configs):
            if i<a.start or (a.stop is not None and i>=a.stop): continue
            n=a.n or count
            t=time.monotonic()
            inputs=((a.group,cfg,[a.seed,sum((r+1)*ord(c) for r,c in enumerate(a.group)),i,j]) for j in range(n))
            rows=list(pool.imap(execute,inputs,chunksize=2))
            sec=round(time.monotonic()-t,2)
            res=summarize(rows)
            print(a.group,i,cfg,'sec',sec,res['reasons'],flush=True)
            print(json.dumps(dict(i=i,cfg=cfg,n=n,seconds=sec,jobs=a.j,seed=a.seed,**res)),file=out,flush=True)

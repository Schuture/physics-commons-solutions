#!/usr/bin/env python3
"""Independent integer verification of both Section 16 extensions.

No Arb calls, search, previous logs or code from the primary verifier.
"""
from collections import Counter,defaultdict
from functools import lru_cache
from pathlib import Path
from time import perf_counter
import argparse
import multiprocessing as mp
import json
import recheck
from dyadic import Q,constant
from equations import ensure
from row import Model,GRID,between,run

SOURCE=Path(__file__).resolve().parents[1]/'stability'
model=None
G=501000000
FREE=GRID//2
TOP=3*GRID
PLAIN=(517662500,519232500,1406000000,1421000000)
INNER=(517930000,518640000,1409000000,1417000000)
mapping=lru_cache(None)(between)


def read(primary):
    keep=json.loads((SOURCE/('primary-reuse.json' if primary else 'reuse.json')).read_text())
    original=recheck.read()
    rows={k:original[k] for k in keep}
    ensure(len(rows)==len(keep))
    name='primary' if primary else 'additional'
    data=(SOURCE/(name+'.jsonl')).read_text().splitlines()
    for i,line in enumerate(data,1):
        r=json.loads(line)
        key=name+'#'+str(i)
        ensure(key not in rows)
        rows[key]=r
    for k,r in rows.items():
        ensure(set(r)-{'wedge'}=={'box','L','K','alpha','t'})
        a,b,c,d=r['box']
        L,K,t=r['L'],r['K'],r['t']
        ensure(all(type(x) is int for x in [a,b,c,d,L,K,t]+r['alpha']))
        ensure((L,K) in [(11,23),(15,28),(17,32),(19,32),(23,38)] and 1<=t<=12,k)
        ensure(FREE<=a<b<TOP and FREE<=c<d<=TOP,k)
        n=(L+1)*(L+3)//8
        ensure(len(r['alpha']) in (n,5*n))
        if len(r['alpha'])==5*n:
            ensure(b<c)
            if not primary:ensure(4*(d-a)**2<=5*GRID**2)
        if 'wedge' in r:
            ensure(len(r['alpha'])==5*n and len(r['wedge'])==4)
            for x in r['wedge']:ensure(type(x) is str and str(recheck.F(x))==x)
            recheck.interval(r)
    recheck.OUTER=(FREE,540000000 if primary else 562500000,FREE,TOP)
    recheck.UNSCANNED=PLAIN
    print(name,'global grid',recheck.coverage(rows,INNER),len(rows),'records',flush=True)
    return rows


class Extra:
    def __init__(self,primary):self.primary=primary

    def __call__(self,test,M,r,I,E,O,pole):
        start=test.count
        t=test.t
        den=M.den
        n=den.degree()+M.L
        ensure(not den[0] and den[1]>0 and all(v>=0 for v in den.coeffs()))
        ensure(len(E)==(3 if O else 1) and all(len(v)==n+1 for v in E))
        F=Q(1200) if self.primary else Q(2500,3)
        H=Q(0) if self.primary else Q(2000,3)
        def times(v):
            return I*constant(t,v)
        reg=[times(den[j]*F) for j in range(1,n+1)]
        dr=times(den[1]*H)
        # Split a scalar numerator into its constant and z times the
        # rest. The off-diagonal entry is doubled.
        U=[v[1:] if i==1 else [a+b for a,b in zip(v[1:],reg)] for i,v in enumerate(E)]
        Y=[[v[0]*16 if i==1 else v[0]*16+dr] for i,v in enumerate(E)]
        test.sign(U,'extra even regular',change=mapping(n-1,FREE,TOP))
        test.sign(Y,'extra even pole')
        if O:
            ensure(len(O)==n+1)
            a,b,c,d=r['box']
            if self.primary and a>=G and 2*(c-b)>GRID:
                regular=[O[0]]+[a+b for a,b in zip(O[1:],reg)]
                test.sign([regular],'extra odd upper',change=mapping(n,G,TOP))
                # max(0,2q_min-g)^2/(6g) times 1200/200.
                g=Q(G,GRID)
                x=max(Q(0),2*Q(c-b,GRID)**2-g)
                small=[a+times(x*x*den[j+1]/g) for j,a in enumerate(O)]
                test.sign([small],'extra odd lower',change=mapping(n,FREE,G))
            else:
                test.sign([[a+b for a,b in zip(O[1:],reg)]],'extra odd regular',
                          change=mapping(n-1,FREE,TOP))
                test.sign([[pole[0]+dr]],'extra odd pole')
        ensure(test.count==start+2+2*bool(O))


def attempt(task):
    name,r,primary=task
    t=perf_counter()
    ensure((model.L,model.K)==(r['L'],r['K']))
    try:
        out=run(model,r,extra_scalars=Extra(primary))
    except Exception as exc:
        raise RuntimeError((name,str(exc))) from exc
    return name,primary,out,round(1000*(perf_counter()-t))


def group(keys,rows,nworkers):
    global model
    jobs=defaultdict(list)
    for task in rows:
        _,r,_=task
        if r['L'] in keys:jobs[r['L'],r['K']].append(task)
    totals=Counter()
    counts=Counter()
    for (L,K),tasks in sorted(jobs.items(),reverse=True):
        t=perf_counter()
        print('Preparing',L,K,len(tasks),flush=True)
        model=Model(L,K)
        print('Table built',L,K,'ms',round(1000*(perf_counter()-t)),flush=True)
        expected={(name,b) for name,_,b in tasks}
        ensure(len(expected)==len(tasks))
        with mp.get_context('fork').Pool(min(nworkers,len(tasks))) as p:
            for k,b,(g,s,d),ms in p.imap_unordered(attempt,tasks):
                expected.remove((k,b))
                counts[b]+=1
                totals[b]+=g
                print('PASS',L,'primary' if b else 'weighted',k,'groups',g,
                      'splits',s,'depth',d,'ms',ms,flush=True)
        ensure(not expected)
        model=None
    print('DONE',keys,dict(counts),dict(totals),flush=True)


def main():
    start=perf_counter()
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--workers',type=int,choices=(1,2,4,8),default=8)
    a=ap.parse_args()
    ensure((12-Q(25,36))**2<128)
    rows=[]
    for b in (False,True):
        rows.extend((tag,r,b) for tag,r in read(b).items())
    by_order=[(23,),(19,),(17,),(15,11)]
    jobs=[tuple(k for order in by_order[i::a.workers] for k in order)
          for i in range(min(4,a.workers))]
    ensure(sorted(k for part in jobs for k in part)==[11,15,17,19,23])
    ensure(all(r['L'] in (11,15,17,19,23) for _,r,_ in rows))
    processes=[]
    for keys in jobs:
        proc=mp.get_context('fork').Process(target=group,args=(keys,rows,a.workers//len(jobs)))
        proc.start()
        processes.append(proc)
    for proc in processes:proc.join()
    ensure(all(proc.exitcode==0 for proc in processes))
    print('ALTERNATE STABILITY VERIFIED',len(rows),'records',round(perf_counter()-start,3),'s')


if __name__=='__main__':main()

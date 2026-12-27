#!/usr/bin/env python3
"""Separate fixed-point proof for the extra upper strip of Section 16."""
import argparse
from collections import defaultdict
from functools import lru_cache
from itertools import product
import json
from multiprocessing import get_context
from pathlib import Path
import sys,time
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'alternate'))
from equations import Q,ensure
from dyadic import constant
from row import GRID,Model,run,between
from recheck import read as old

A=GRID//2
G=540000000
B=562500000
T=3*GRID
model=None
change=lru_cache(None)(between)


def in_box(u,v,box):
    a,b,c,d=box
    return a<=u[0]<u[1]<=b and c<=v[0]<v[1]<=d


def data():
    rows=old()
    tasks={'wide#'+str(i):rows['wide#'+str(i)] for i in (5,6,13,14,19,34)}
    for i,s in enumerate((HERE/'strip.jsonl').read_text().splitlines(),1):
        tasks['strip#'+str(i)]=json.loads(s)
    ensure(len(tasks)==45)
    for r in tasks.values():
        ensure(set(r)=={'box','alpha','L','K','t'})
        a,b,c,d=r['box']
        L,K=r['L'],r['K']
        ensure(all(type(x) is int for x in r['box']+r['alpha']+[L,K,r['t']]))
        ensure((L,K) in ((11,23),(15,28),(17,32),(19,32)) and 1<=r['t']<=12)
        n=(L+1)*(L+3)//8
        ensure(len(r['alpha']) in (n,5*n) and G<=a<b<T and A<=c<d<=T)
        if len(r['alpha'])==5*n:ensure(b<c)
    def intervals(lo,hi,i):
        ys=sorted({lo,hi}|{y for r in tasks.values() for y in r['box'][i:i+2] if lo<y<hi})
        return list(zip(ys,ys[1:]))
    cells=list(product(intervals(G,B,0),intervals(A,T,2)))
    for u,v in cells:ensure(any(in_box(u,v,r['box']) for r in tasks.values()))
    print('Verified whole closed strip',G,B,A,T,'global grid cells',len(cells),flush=True)
    return tasks


def conditions(test,M,r,I,E,O,pole):
    den=M.den
    n=den.degree()+M.L
    ensure(not den[0] and den[1]>0 and all(v>=0 for v in den.coeffs()))
    ensure(len(E)==(3 if O else 1) and all(len(col)==n+1 for col in E))
    reg=[I*constant(test.t,1200*den[i+1]) for i in range(n)]
    def add(v):
        ensure(len(v)==n+1)
        return [x+y for x,y in zip(v[1:],reg)]
    start=test.count
    test.sign([[v[0]] for v in E],'constant even')
    test.sign([v[1:] if j==1 else add(v) for j,v in enumerate(E)],
              'regular even',change=change(n-1,A,T))
    if O:
        a,b,c,d=r['box']
        ensure(a>=G)
        if 2*(c-b)<=GRID:
            test.sign([pole],'pole quotient')
            test.sign([add(O)],'regular odd',change=change(n-1,A,T))
        else:
            # For the low interval, 1200/(6*4)=50.
            g=Q(G,GRID)
            w=50*max(Q(0),2*Q(c-b,GRID)**2-g)**2/g
            low=[x+I*constant(test.t,w*den[i+1]) for i,x in enumerate(O)]
            test.sign([low],'low odd',change=change(n,A,G))
            test.sign([[O[0]]+add(O)],'high odd',change=change(n,G,T))
    ensure(test.count==start+2+2*bool(O))


def check(task):
    key,r=task
    t=time.perf_counter()
    ensure((model.L,model.K)==(r['L'],r['K']))
    n,s,d=run(model,r,extra_scalars=conditions)
    return key,n,s,d,round(time.perf_counter()-t,3)


def batch(tasks,workers,q):
    global model
    n=0
    done={}
    orders=defaultdict(list)
    for key,r in tasks.items():orders[r['L'],r['K']].append((key,r))
    for (L,K),rows in sorted(orders.items(),reverse=True):
        print('Preparing',L,K,len(rows),'rows',flush=True)
        model=Model(L,K)
        with get_context('fork').Pool(min(workers,len(rows))) as pool:
            for k,g,s,d,t in pool.imap_unordered(check,rows):
                ensure(k in tasks and k not in done)
                done[k]=g
                print('PASS',k,'groups',g,'splits',s,'depth',d,'seconds',t,flush=True)
                n+=g
        model=None
    ensure(set(tasks)==set(done) and n==sum(done.values()))
    q.put(done)


def main(workers):
    t=time.perf_counter()
    ensure((12-Q(25,36))**2<128<12**2 and Q(5,6)*1200==1000)
    tasks=data()
    ctx=get_context('fork')
    q=ctx.Queue()
    work=[tasks]
    if workers>1:work=[{k:r for k,r in tasks.items() if (r['L']==19)==b} for b in (0,1)]
    processes=[ctx.Process(target=batch,args=(part,workers//len(work),q)) for part in work]
    for proc in processes:proc.start()
    for proc in processes:proc.join()
    ensure(all(proc.exitcode==0 for proc in processes))
    seen={}
    for _ in processes:
        block=q.get(timeout=5)
        ensure(not set(seen).intersection(block))
        seen.update(block)
    ensure(set(seen)==set(tasks))
    print('INTEGER STRIP VERIFIED',len(seen),'rows',sum(seen.values()),'groups',
          round(time.perf_counter()-t,3),'s')


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--workers',type=int,choices=(1,2,4,6,8),default=8)
    main(ap.parse_args().workers)

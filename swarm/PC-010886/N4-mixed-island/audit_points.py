#!/usr/bin/env python3
"""Independent checks in the physical units of Eq. (4), on every main row.

These rational point checks exercise every input functional, including
the single-correlator rows and the exceptional cases at the unitarity
bound. verify.py supplies the all-parameter proof.
"""
import argparse,json
from collections import Counter
from itertools import product
import multiprocessing as mp
from time import perf_counter

import verify as v
from audit_physical import Row, Q, ctx, derivatives, monomials, ensure, dot, moments, tests

def pure(r,mid,corners,G):
    L,K=r['L'],r['K']
    data=derivatives(L,r['alpha'],1)
    terms=monomials(L)
    for s,e in [mid]+corners:
        coeff=[p(s) for p in data]
        ensure(coeff[0]>0,'pure identity')
        def test(d,l):
            # There is no factor involving another operator. (4R)^d
            # is strictly positive and its magnitude does not enter.
            N=K-1 if not l else max(1,K-2-l)
            dot(terms,coeff,moments(L,d,l,Q(0),N)[0]).strict('pure',d,l)
        if e>Q(1,2):test(e,0)
        if (s,e)==mid:
            for l,d in [(0,G),(2,Q(3)),(6,Q(17,2))]:test(d,l)
            for J in (0,1,K*K):
                m=[(Q(K**a*J**b),Q(0)) for a,b in terms]
                dot(terms,coeff,m).strict('pure tail')

def endpoint(row,s,e):
    ensure(s==Q(1,2)<e and 'wedge' not in row.row and 'ope' not in row.row)
    if e==1:
        row.at(s,e,False)
        return
    # a=0 by shortening. The even light matrix contributes only B_e.
    values=[[p(z) for p in v] for v,z in zip(row.F,[s,e]+[(s+e)/2]*3)]
    ensure(sum((values[k][0] for k in (0,1,2,4)),Q(0))>0,'edge identity')
    m=moments(row.L,e,0,Q(0),row.K-1)[0]
    dot(row.terms,values[1],m).strict('edge even light')

def one(task):
    name,r,G=task
    t=perf_counter()
    s,S,e,E=[Q(z,10**9) for z in r['box']]
    mid=(s+S)/2,(e+E)/2
    corners=list(product([s,S],[e,E]))
    kind='pure'
    special=0
    try:
        if len(r['alpha'])==(r['L']+1)*(r['L']+3)//8:
            pure(r,mid,corners,G)
        else:
            kind='mixed'
            row=Row(r)
            row.at(*mid,threshold=G)
            for x,y in corners:
                if x>Q(1,2):row.at(x,y,False)
                else:endpoint(row,x,y)
            if s==Q(1,2) and e<1<E:
                endpoint(row,s,Q(1))
                special=1
    except Exception as ex:
        raise ValueError(name,r['box']) from ex
    return name,kind,special,round(perf_counter()-t,3)

def run(n,runs,variants):
    ctx.threads=1
    t=perf_counter()
    tests()
    if variants:
        tasks=[]
        for tag,base,G in [('threshold','gap',Q(29,10)),('lower','lower',Q(11,4))]:
            for label in [base,tag+'-magnitudes']:
                lines=(v.ROOT/'threshold'/(label+'.jsonl')).read_text().splitlines()
                tasks.extend((label+'#'+str(i),json.loads(line),G) for i,line in enumerate(lines,1))
    else:
        tasks=[(tag,row,Q(3)) for tag,row in v.readfiles(v.FILES+v.MAGNITUDES)]
    if runs:
        tasks=[z for z in tasks if z[0] in runs]
        ensure(set(k for k,_,_ in tasks)==set(runs),'unknown row')
    tasks.sort(key=lambda z:-z[1]['L'])
    seen=set()
    counts=Counter()
    special=0
    with mp.get_context('fork').Pool(n) as pool:
        for name,kind,k,dt in pool.imap_unordered(one,tasks):
            ensure(name not in seen,'duplicate')
            seen.add(name)
            counts[kind]+=1
            special+=k
            print('PASS',name,kind,'extra short tests',k,'seconds',dt,flush=True)
    ensure({name for name,r,_ in tasks}==seen and len(seen)==len(tasks))
    print('PHYSICAL TESTS PASSED',dict(counts),'rows',len(seen),'centers',4*len(seen),
          'corners',special,'extra short tests',round(perf_counter()-t,3),'s')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--workers',default=4,type=int,choices=range(1,9))
    p.add_argument('--id',action='append',help='one optional certificate reference')
    p.add_argument('--variants',action='store_true',help='test both additional scalar thresholds of §14 instead')
    args=p.parse_args()
    run(args.workers,args.id,args.variants)

#!/usr/bin/env python3
"""Additional outer strip for the primary-coupling result, Section 16.

Excludes the whole closed strip, with unrestricted OPE direction.
Uses the scalar sign tests in stability/primaries.py with a strip-specific
upper endpoint g=0.54 and coefficient 1/4 in the short-interval test.
"""
from collections import Counter,defaultdict
from pathlib import Path
import argparse,json,multiprocessing as mp,sys,time
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'stability'))
import primaries as p
from primaries import ctx,Q,Model,require,v

STRIP=(540000000,562500000,500000000,3000000000)


def records():
    old=dict(v.readfiles(['wide']))
    rows=[]
    for i in (5,6,13,14,19,34):
        key='wide#'+str(i)
        rows.append((key,old[key]))
    for i,s in enumerate((HERE/'strip.jsonl').read_text().splitlines(),1):
        rows.append(('strip#'+str(i),json.loads(s)))
    for tag,r in rows:
        v.validate(r)
        require(set(r)=={'alpha','L','K','t','box'})
        require(r['box'][0]>=STRIP[0])
        require(11<=r['L']<=19 and 23<=r['K']<=32)
    require(len(rows)==len(set(k for k,r in rows))==45)
    return rows


def main(workers):
    t=time.perf_counter()
    ctx.prec=180
    ctx.threads=1
    p.DELTA=Q(1,25)
    p.PRICE=Q(1,4)
    p.self_test()
    require(2*STRIP[0]*p.DELTA.denominator==(p.DELTA.denominator+2*p.DELTA.numerator)*v.D)
    rows=records()
    cells=v.cover([r for _,r in rows],STRIP)
    print('Whole strip',STRIP,'scale',v.D,'cells',cells,
          'odd threshold',Q(1,2)+p.DELTA,'price',p.PRICE,flush=True)
    groups=defaultdict(list)
    for tag,r in rows:groups[r['L'],r['K']].append((tag,r))
    total=Counter()
    seen=set()
    n=0
    for (L,K),batch in sorted(groups.items()):
        print('Checking L',L,'K',K,len(batch),'rows',flush=True)
        p.M=Model(L,K)
        require(set(p.M.odd)==set(range(K-1)) and set(p.M.even)==set(range(0,K-1,2)))
        with mp.get_context('fork').Pool(workers) as pool:
            results=pool.map(p.one,batch,chunksize=1)
        require(len(batch)==len(results))
        for (key,r),(tag,g,s,h,c) in zip(batch,results):
            require(key==tag and tag not in seen and c in (0,1,2))
            require((c==0)==(len(r['alpha'])*8==(L+1)*(L+3)))
            require(g==v.expected_groups(r)+2+2*bool(c))
            seen.add(key)
            total[c]+=1
            n+=g
            print('PASS',tag,'groups',g,'splits',s,'refinements',h,'odd checks',c,flush=True)
        p.M=None
    require(seen=={k for k,r in rows})
    print('Pure',total[0],'two intervals',total[1],'separate residue',total[2])
    print('STRIP VERIFIED',len(rows),'rows',n,'groups',v.perf_counter_ms(t),'ms')


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--workers',type=int,choices=range(1,9),default=6)
    main(ap.parse_args().workers)

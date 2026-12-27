#!/usr/bin/env python3
"""Independent check from the integer certificates. Never imports search code."""
from pathlib import Path
from fractions import Fraction as Rat
from collections import defaultdict
import argparse
import json
import multiprocessing as mp
import time
from flint import ctx, fmpq as Q
from radial import require
from basis import kernels
from certify import Model, Proof, Box


ROOT=Path(__file__).resolve().parent
D=10**9
# All endpoints are in units of 10^-9.
OUTER=(500000000,589687500,500000000,3000000000)
PLAIN=(518141600,518164000,1412530000,1412764000)
INNER=(518147220,518151105,1412605580,1412645680)
FILES=['outer','edge','wide','extend','inner','directions','ratio','mid','close','focus','high','arc','far','refined','sharp','projective','fine','angles','micro','angle9','precision','direction10','combined','broader','widen','unscanned','smaller','noscan','wide2','closer','nearer','unrestricted','wider','refined49','epsilon49','ratio49','plain43']
RATIO=(Rat('364209/250000'),Rat('1456933/1000000'))
OPE={(0,1):Rat('1.051841'),(0,-1):Rat('1.0518645'),(1,1):Rat('1.53239'),(1,-1):Rat('1.53249')}
# First prove a magnitude interval BEFORE using any combined-light rows.
EARLY_BOX=(518145400,518152950,1412580000,1412673000)
EARLY_RATIO=(Rat(29133,20000),Rat(291407,200000))
EARLY_A=(Rat(1051830,10**6),Rat(1051875,10**6))
# The next enclosure uses only the first interval and unconditioned tiles.
MID_BOX=(518147000,518151105,1412604000,1412649000)
MID_RATIO=(Rat(1456829,1000000),Rat(1456933,1000000))
MID_A=(Rat(1051841,10**6),Rat(10518645,10**7))
MAGNITUDES=['ope','preliminary']
MODEL=None
BATCH=None
DIRECT=False


def validate(row):
    require(set(row).issubset({'box','alpha','L','K','t','wedge','ope','ends'}),'fields')
    a,b,c,d=row['box']
    L,K,t=row['L'],row['K'],row['t']
    require(all(type(x) is int for x in [a,b,c,d,L,K,t]+row['alpha']),'nonintegral')
    require(1<=L<=49 and L%2 and L<K<=75 and 1<=t<=20,'orders')
    require(D//2<=a<b<3*D and D//2<=c<d<=3*D,'dimensions')
    n=(L+1)*(L+3)//8
    require(len(row['alpha']) in [n,5*n],'length')
    if len(row['alpha'])==5*n:
        require(D//2<=a and b<c,'mixed domain')
    if 'wedge' in row:
        require(type(row['wedge']) is list and len(row['wedge'])==4 and
                all(type(u) is str and u==str(Rat(u)) for u in row['wedge']),
                'rational direction strings')
        x,y,z,w=map(Rat,row['wedge'])
        require(x*w-y*z!=0 and len(row['alpha'])==5*n,'wedge')
    if 'ope' in row:
        i,sign,value=row['ope']
        require(type(i) is int and type(sign) is int and type(value) is str,'OPE field')
        require(value==str(Rat(value)),'rational OPE string')
        require(len(row['alpha'])==5*n and a>D//2,'OPE domain')
        require((i,sign) in OPE and Rat(value)>0 and
                (Rat(value)==OPE[i,sign] or (i==0 and Rat(value) in (EARLY_A[int(sign<0)],MID_A[int(sign<0)]))),
                'OPE target')
    if 'ends' in row:
        ends=row['ends']
        require(type(ends) is list and len(ends)==2 and 'ope' not in row and 'wedge' in row
                and a>D//2 and all(type(x) is str and x==str(Rat(x)) for x in ends),
                'combined-light domain')
        lo,hi=map(Rat,ends)
        require(0<lo<=MID_A[0]<MID_A[1]<=hi,'combined-light coverage of a')


def covers_angle(tiles,excise=None,inside=False):
    """Do the listed projective arcs cover the real projective line?"""
    if any('wedge' not in r for r in tiles):
        return True
    arcs=[tuple(map(Rat,r['wedge'])) for r in tiles]
    if not arcs:return False
    def included(x,y):
        return any((d*x-c*y)*(a*y-b*x)>=0 for a,b,c,d in arcs)
    points={Rat(0)}
    if excise is not None:
        require(excise[0]<excise[1],'ratio order')
        points.update(excise)
    for a,b,c,d in arcs:
        if a: points.add(b/a)
        if c: points.add(d/c)
    u=sorted(points)
    samples=u+[u[0]-1,u[-1]+1]+[(a+b)/2 for a,b in zip(u,u[1:])]
    if inside:
        return all(included(1,y) for y in samples if excise[0]<=y<=excise[1])
    return included(0,1) and all(included(1,y) for y in samples if not (excise and excise[0]<y<excise[1]))


def intervals(a,b,values):
    endpoints=sorted({a,b}|{x for x in values if a<x<b})
    return zip(endpoints,endpoints[1:])


def cover(rows,box,angle=covers_angle):
    """Closed elementary rectangles, including all edges and corners."""
    a,b,c,d=box
    require(a<b and c<d,'empty target')
    n=0
    for s,S in intervals(a,b,(x for r in rows for x in r['box'][:2])):
        r1=[r for r in rows if r['box'][0]<=s and S<=r['box'][1]]
        for e,E in intervals(c,d,(x for r in r1 for x in r['box'][2:])):
            r2=[r for r in r1 if r['box'][2]<=e and E<=r['box'][3]]
            require(angle(r2),'gap',s,S,e,E)
            n+=1
    return n


def frame_coverage(rows,outer,inner):
    a,b,c,d=outer
    u,v,w,z=inner
    require(a<u<v<b and c<w<z<d,'strict nesting')
    return sum(cover(rows,slab) for slab in [(a,u,c,d),(v,b,c,d),(u,v,c,w),(u,v,z,d)])


def one(task):
    name,row=task
    t=time.perf_counter()
    require(MODEL.L==row['L'] and MODEL.K==row['K'],'model')
    box=Box(*[Q(x,D) for x in row['box']],row['t'])
    wedge=[Q(x) for x in row['wedge']] if 'wedge' in row else None
    ope=None
    if 'ope' in row:
        i,sgn,value=row['ope']
        ope=(i,sgn,Q(value))
    small=box.sw+box.ew<=Q(1,1000)
    ends=[Q(x) for x in row['ends']] if 'ends' in row else None
    p=Proof(MODEL,box,row['alpha'],wedge,ope=ope,factored=small and not DIRECT,ends=ends)
    try:
        z=p.check()
    except Exception as exc:
        raise ValueError(name,row['box'],str(exc)) from exc
    return name,z.groups,z.splits,z.full,z.maxdepth,perf_counter_ms(t)


def perf_counter_ms(t):
    return round(1000*(time.perf_counter()-t))


def readfiles(files):
    tiles=[]
    for label in files:
        path=ROOT/'certificates'/(label+'.jsonl')
        for k,line in enumerate(path.read_text().splitlines(),1):
            row=json.loads(line)
            validate(row)
            tiles.append((label+'#'+str(k),row))
    return tiles


def expected_groups(row):
    """Extra consistency check on all independent positivity tasks."""
    K=row['K']
    n=(row['L']+1)*(row['L']+3)//8
    if len(row['alpha'])==n:
        return 3+K//2
    if 'ends' in row:
        return 3+2*3+K//2+(K-1)
    return (4+(3 if 'wedge' in row else 1)+int(row['box'][0]==D//2)
            +K//2+(K-1))


AUDIT=False
SUPPLEMENT=None
TEMPLATES=None


def spin_batch(spins):
    """Verify all assigned spins, sharing the level calculation across orders."""
    from sharing import shared
    global MODEL
    models={key:TEMPLATES[key].empty_copy() for key in BATCH}
    for ell in spins:
        sizes=[key for key in BATCH if ell<key[1]-1]
        for key,prepared in shared(ell,sizes):
            models[key].add_spin(ell,prepared)
            del prepared
    out={}
    extra=[]
    for key,tasks in BATCH.items():
        MODEL=models.pop(key)
        expected={ell for ell in spins if ell<MODEL.K-1}
        require(set(MODEL.odd)==expected and set(MODEL.even)=={l for l in expected if l%2==0},
                'spin table',key)
        if expected:
            if AUDIT:
                from audit_fourier import audit
                K=MODEL.K
                tests=sorted(expected.intersection({0,1,2,K//3,K-2}))
                if tests:audit(MODEL.L,K,tests,MODEL,True)
            out[key]=[one(task) for task in tasks]
            if SUPPLEMENT is not None:
                extra.extend(SUPPLEMENT.run(MODEL))
        MODEL=None
    return spins,out,extra


def by_spin(groups,workers):
    from sharing import SharedModel
    global BATCH,TEMPLATES
    # Share read-only derivative data by fork. Spin zero carries the
    # extra checks on the identity, light terms and both infinite tails.
    def more(key):
        return [] if SUPPLEMENT is None else SUPPLEMENT.rows.get(key,[])
    TEMPLATES={key:SharedModel(*key,tasks+more(key)) for key,tasks in groups.items()}
    BATCH=groups
    top=max(K for L,K in groups)
    count=min(workers,top-1)
    # Bound the working set for a worker by processing batches.
    if top<=55:
        sets=[[0]]+[[] for _ in range(count-1)]
        for i in range(top-2):
            k,j=divmod(i,count-1)
            sets[count-1-j if k%2 else j+1].append(i+1)
    else:
        sets=[[0]]
        i=1
        while i<=top-2:
            n=1 if i<8 else 2 if i<18 else 4 if i<34 else 8
            sets.append(list(range(i,min(i+n,top-1))))
            i+=n
    if SUPPLEMENT is not None and SUPPLEMENT.ward_keys.intersection(groups):
        # The identity plus the stress tensor needs spin 2 at spin 0.
        sets=[[0,2]]+[[j for j in g if j!=2] for g in sets[1:]]
        sets=[g for g in sets if g]
    seen=defaultdict(list)
    values=defaultdict(list)
    with mp.get_context('fork').Pool(count) as pool:
        for spins,record,extra in pool.imap_unordered(spin_batch,sets):
            if SUPPLEMENT is not None:SUPPLEMENT.collect(extra)
            else:require(not extra)
            for key,parts in record.items():
                seen[key].extend(l for l in spins if l<key[1]-1)
                require([p[0] for p in parts]==[name for name,_ in groups[key]],'batch names')
                for name,*v in parts:
                    values[name].append(v)
    BATCH=TEMPLATES=None
    results={}
    for key,tasks in groups.items():
        require(sorted(seen[key])==list(range(key[1]-1)),'spin partition',key)
        out=[]
        for name,row in tasks:
            groups_n,splits,refined,depth,ms=zip(*values[name])
            out.append((name,sum(groups_n),sum(splits),sum(refined),max(depth),sum(ms)))
        results[key]=out
    return results


def verify(tiles,workers=8,partition=True):
    global MODEL
    groups=defaultdict(list)
    for name,row in tiles:
        groups[(row['L'],row['K'])].append((name,row))
    checked=0
    computed={}
    if SUPPLEMENT is not None:
        require(set(SUPPLEMENT.rows)<=set(groups),'missing order for supplement')
    if partition and workers>1:
        for lo,hi in [(21,27),(28,37),(38,49)]:
            part={k:groups[k] for k in sorted(groups) if lo<=k[0]<=hi}
            if not part:continue
            print('Checking orders',list(part),'size',sum(map(len,part.values())),flush=True)
            start=time.perf_counter()
            computed.update(by_spin(part,workers))
            print('  spin batches complete in',perf_counter_ms(start),'ms',flush=True)
    for (L,K),tasks in sorted(groups.items()):
        print(f'Checking L={L} K={K} for {len(tasks)} functionals',flush=True)
        t=time.perf_counter()
        if (L,K) in computed:
            results=computed[L,K]
        else:
            MODEL=Model(L,K)
            print('  built in',perf_counter_ms(t),'ms',flush=True)
            if workers>1:
                with mp.get_context('fork').Pool(min(workers,len(tasks))) as pool:
                    results=list(pool.imap_unordered(one,tasks))
            else:
                results=[one(task) for task in tasks]
        expected={name:expected_groups(row) for name,row in tasks}
        require(len(expected)==len(tasks) and set(expected)=={r[0] for r in results},'name mismatch')
        for name,n,s,h,d,dur in sorted(results):
            require(n==expected[name],'wrong number of groups',name,n,expected[name])
            print(f'  PASS {name} groups={n} splits={s} refined={h} depth={d} ms={dur}',flush=True)
        require(len(results)==len(tasks),'missing checks')
        checked+=len(results)
        MODEL=None
    require(checked==len(tiles),'task count')


def reference(inner,ratio,coefficients):
    """Containment of the decimal reference values in the collection.
    These are comparison data only, never inputs to a positivity check.
    """
    s,e=518148806,1412625280
    a,b=Rat('1.05185373'),Rat('1.53244304')
    require(inner[0]<s<inner[1] and inner[2]<e<inner[3],'reference dimensions')
    require(ratio[0]<b/a<ratio[1],'reference ratio')
    if coefficients:
        for i,value in enumerate([a,b]):
            require(OPE[(i,1)]<value<OPE[(i,-1)],'reference OPE',i)


def magnitude_cover(aux,inner,ratio,targets):
    for key,value in targets.items():
        rows=[r for _,r in aux if tuple(r['ope'][:2])==key and Rat(r['ope'][2])==value]
        k=cover(rows,inner,lambda x:covers_angle(x,ratio,inside=True))
        print('OPE bound',key,value,'cells',k,flush=True)


def prerequisites(tiles,aux,outer):
    """Verify both prerequisite magnitude bounds, in order."""
    ordinary=[r for _,r in tiles if 'ends' not in r]
    require(all('ope' in r and 'ends' not in r for _,r in aux),'unexpected magnitude data')
    reference(EARLY_BOX,EARLY_RATIO,False)
    n=frame_coverage(ordinary,outer,EARLY_BOX)
    k=cover(ordinary,EARLY_BOX,lambda x:covers_angle(x,EARLY_RATIO))
    print('Before using magnitudes',EARLY_BOX,'cells',n,'ratio',EARLY_RATIO,'cells',k,flush=True)
    magnitude_cover(aux,EARLY_BOX,EARLY_RATIO,{(0,1):EARLY_A[0],(0,-1):EARLY_A[1]})
    require(0<EARLY_A[0]<=MID_A[0]<MID_A[1]<=EARLY_A[1])
    # Only tiles valid over the ENTIRE first interval may participate
    # in proving the second. This test is repeated independently by
    # audit_cover.py using a different partition and arc algorithm.
    eligible=[r for _,r in tiles if 'ends' not in r or
              Rat(r['ends'][0])<=EARLY_A[0]<EARLY_A[1]<=Rat(r['ends'][1])]
    reference(MID_BOX,MID_RATIO,False)
    n=frame_coverage(eligible,outer,MID_BOX)
    k=cover(eligible,MID_BOX,lambda x:covers_angle(x,MID_RATIO))
    print('With first magnitude interval',MID_BOX,'cells',n,'ratio',MID_RATIO,'cells',k,flush=True)
    magnitude_cover(aux,MID_BOX,MID_RATIO,{(0,1):MID_A[0],(0,-1):MID_A[1]})


def main():
    t0=time.perf_counter()
    ap=argparse.ArgumentParser()
    ap.add_argument('--workers',type=int,default=8,choices=range(1,9))
    ap.add_argument('--by-tile',action='store_true',help='always parallelize over tiles')
    ap.add_argument('--direct',action='store_true',help='use the unfactored q,h Taylor map even on small boxes')
    ap.add_argument('--core',action='store_true',help='shorter standalone proof using only L<=17, with a larger enclosure')
    ap.add_argument('--audit',action='store_true',help='also compare selected shared tables to the Fourier recurrence')
    variant=ap.add_mutually_exclusive_group()
    variant.add_argument('--extras',action='store_true',
                         help='require joint and stress bounds (default for full parallel spin batches)')
    variant.add_argument('--rectangle',action='store_true',
                         help='omit the additional joint and stress inequalities')
    ap.add_argument('--windows',action='store_true',
                    help='add the independent open-interval and weight tests')
    args=ap.parse_args()
    if not (args.rectangle or args.core or args.by_tile or args.direct or args.workers==1):
        args.extras=True
    global AUDIT,SUPPLEMENT
    AUDIT=args.audit
    require(not AUDIT or (not args.by_tile and args.workers>1 and not args.core),
            '--audit requires full spin batching')
    global DIRECT
    DIRECT=args.direct
    ctx.prec=160
    ctx.threads=1
    if args.extras or args.windows:
        require(not args.core and args.workers>=2 and not args.by_tile and not args.direct,
                'supplements use full spin batching and the default Taylor maps')
    if args.extras:
        from extras import Supplement
        SUPPLEMENT=Supplement()
    if args.windows:
        from windows import Batches
        SUPPLEMENT=Batches(SUPPLEMENT)
    if args.core:
        files=['outer','edge','wide','inner','directions','ratio']
        outer=(500000000,570000000,500000000,3000000000)
        inner=(518000000,518450000,1410500000,1415200000)
        plain=(517840000,518810000,1406000000,1421000000)
        ratio=(Rat('1.437'),Rat('1.477'))
        print('Shorter standalone check, no individual OPE magnitudes',flush=True)
    else:
        files,outer,inner,ratio,plain=FILES,OUTER,INNER,RATIO,PLAIN
    reference(inner,ratio,not args.core)
    reference(plain,ratio,False)
    print('Decimal reference data inside claimed intervals',flush=True)
    tiles=readfiles(files)
    require(all('ope' not in r for _,r in tiles),'misplaced OPE row')
    if args.core:
        require(all('ends' not in r for _,r in tiles),'short proof requires unconditioned rows')
    else:
        aux=readfiles(MAGNITUDES)
        prerequisites(tiles,aux,outer)
    # For a missing even scalar or a vanishing sigma-sigma-epsilon
    # coupling, a pure sigma certificate suffices at any e.
    singles=[r for _,r in tiles if len(r['alpha'])==(r['L']+1)*(r['L']+3)//8]
    for a,b in intervals(*outer[:2],(x for r in singles for x in r['box'][:2])):
        require(any(r['box'][0]<=a and b<=r['box'][1] for r in singles),'single coverage',a,b)
    print('Pure sigma coverage of first coordinate OK',flush=True)
    n=frame_coverage([r for _,r in tiles if 'wedge' not in r],outer,plain)
    print('Without direction restrictions',plain,'cells',n,flush=True)
    n=frame_coverage([r for _,r in tiles],outer,inner)
    print('Closed coverage',outer,'minus interior of',inner,'cells',n,'scale',D,flush=True)
    k=cover([r for _,r in tiles],inner,lambda x:covers_angle(x,ratio))
    print('Exterior of OPE ratio range',ratio,'cells',k,flush=True)
    if not args.core:
        magnitude_cover(aux,inner,ratio,OPE)
        tiles+=aux
    verify(tiles,args.workers,partition=not args.by_tile)
    if not args.core:
        # Separate implication for degeneracies in a CFT. This uses
        # the unscanned cover only and is independent of all wedge tests.
        from multiplicity import run as check_multiplicity
        check_multiplicity()
        if SUPPLEMENT is not None:SUPPLEMENT.finish()
    print('VERIFIED',len(tiles),'functionals;',len([1 for _,r in tiles if 'wedge' in r]),
          'projective wedges;',perf_counter_ms(t0),'ms',flush=True)


if __name__=='__main__':
    main()

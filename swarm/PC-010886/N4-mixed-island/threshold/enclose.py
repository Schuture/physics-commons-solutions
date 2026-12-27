#!/usr/bin/env python3
"""Check an island when additional scalar primaries are permitted."""
import argparse
from collections import defaultdict
from fractions import Fraction
import json
import multiprocessing as mp
from pathlib import Path
import sys
import time
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from flint import ctx,fmpq as Q,arb_mat as Mat
from basis import powershift
from certify import Model
from radial import require
import verify as v

GAP_FILE='gap.jsonl'
G=Q(29,10)
OUTER=(500000000,540000000,500000000,2900000000)
PLAIN=(518092000,518296500,1411830000,1413590000)
INNER=(518137000,518175000,1412450000,1412880000)
RATIO=(Fraction(36409, 25000), Fraction(72867, 50000))


def lower():
    """Select the independent set of bounds and certificates at G = 11/4."""
    global G,PLAIN,INNER,OUTER,RATIO,GAP_FILE
    import lower_bounds as x
    G=Q(11,4)
    OUTER,PLAIN,INNER,RATIO=x.OUTER,x.PLAIN,x.INNER,x.RATIO
    GAP_FILE='lower.jsonl'


def scalar(model):
    """Change the regular scalar origin from 3 to G, leaving the lights intact."""
    data,N,Z=model.sigma
    require(N==model.K-1 and Z==model.L+model.den.degree())
    s=powershift(Z,G-Q(1,2))
    t=powershift(Z,3-G)
    E=s*model.epsilon
    require((t*E).overlaps(model.even[0]),'even scalar translation check')
    model.even[0]=E
    def shift(source,old):
        # The row index before and after translating is j + (N+1)i
        # for power i of the shifted dimension and power j of q.
        u=source.tolist()
        w=old.tolist()
        require(len(u)==len(w)==(N+1)*(Z+1))
        for j in range(N+1):
            a=s*Mat(u[j::N+1])
            require((t*a).overlaps(Mat(w[j::N+1])),'odd scalar translation check',j)
            u[j::N+1]=a.tolist()
        return Mat(u)
    old,n,z=model.odd[0]
    require((N,Z)==(n,z) and len(data)==len(old)==2)
    model.odd[0]=(tuple(shift(x,y) for x,y in zip(data,old)),N,Z)
    model.regular=G


def read():
    tasks=[]
    for i,line in enumerate((HERE/GAP_FILE).read_text().splitlines(),1):
        r=json.loads(line)
        require('ends' not in r and 'ope' not in r)
        v.validate(r)
        tasks.append(('gap#'+str(i),r))
    require(tasks)
    return tasks


def coverage(rows):
    require(Q(1,2)<G<=3 and OUTER[2]==v.D//2 and OUTER[3]==G*v.D and OUTER[1]<OUTER[3])
    free=[r for r in rows if 'wedge' not in r]
    pure=[r for r in free if len(r['alpha'])==(r['L']+1)*(r['L']+3)//8]
    for x,y in v.intervals(*OUTER[:2],(x for r in pure for x in r['box'][:2])):
        require(any(r['box'][0]<=x<y<=r['box'][1] for r in pure),'pure sigma')
    for rect in (PLAIN,INNER):
        require(rect[0]<518148806<rect[1] and rect[2]<1412625280<rect[3],'reference')
    if RATIO:
        v.reference(INNER,RATIO,False)
        print('Exterior of ratio interval',RATIO,'cells',v.cover(rows,INNER,lambda g:v.covers_angle(g,RATIO)))
    print('Initial window',OUTER,'G',G,'scale',v.D)
    print('Unrestricted',PLAIN,'cells',v.frame_coverage(free,OUTER,PLAIN))
    print('With scan',INNER,'cells',v.frame_coverage(rows,OUTER,INNER),flush=True)


def check(tasks,n):
    groups=defaultdict(list)
    for name,r in tasks:groups[r['L'],r['K']].append((name,r))
    ng=0
    v.DIRECT=True
    for (L,K),items in sorted(groups.items()):
        print('Checking gap variant L',L,'K',K,'rows',len(items),flush=True)
        M=Model(L,K)
        require(set(M.odd)==set(range(K-1)) and set(M.even)==set(range(0,K-1,2)))
        scalar(M)
        v.MODEL=M
        if n==1:out=list(map(v.one,items))
        else:
            with mp.get_context('fork').Pool(min(n,len(items))) as pool:
                out=pool.map(v.one,items,chunksize=1)
        require(len(out)==len(items))
        for (name,r),(tag,g,s,f,d,t) in zip(items,out):
            require(name==tag and g==v.expected_groups(r),'wrong counts',name)
            print('PASS',name,'groups',g,'splits',s,'refined',f,'depth',d,'ms',t,flush=True)
            ng+=g
        del M
        v.MODEL=None
    return ng


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=8,choices=range(1,9))
    parser.add_argument('--lower',action='store_true',help='use the 2.75 cutoff')
    parser.add_argument('--ope',action='store_true',help='also prove the individual OPE bounds')
    args=parser.parse_args()
    if args.lower:lower()
    ctx.prec=160
    ctx.threads=1
    t=time.perf_counter()
    tasks=read()
    coverage([r for name,r in tasks])
    extra=[]
    if args.ope:
        from magnitudes import read as magnitudes
        extra,targets=magnitudes(args.lower,INNER,RATIO)
    ng=check(tasks+extra,args.workers)
    from multiple import extras
    extras(G,OUTER,PLAIN,[r for k,r in tasks],scalar)
    if args.ope:print('MAGNITUDES VERIFIED',G,targets)
    print('GAP VERIFIED',G,len(tasks),'rows',len(extra),'magnitude rows',ng,'groups',v.perf_counter_ms(t),'ms')


if __name__=='__main__':main()

#!/usr/bin/env python3
"""Optional reconstruction of numerical search outputs from the selected jobs.

The independent checker does not import this code, use the search plan,
or read search caches. Python-flint, NumPy and SciPy are needed here.
Run from submission as
    python3 search/replay.py --id 'outer#1' --out trial
    python3 search/replay.py --source frameC --workers 4 --out another
A full rerun (omit filters) is costly. Numerical optimization can depend
on BLAS and the CPU. Use verify.py for deterministic proof checking.
"""
import argparse
from collections import defaultdict
import json
import multiprocessing as mp
import os
from pathlib import Path
import sys
from time import perf_counter

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
for var in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[var]='1'
import survey
import stable
from tables import Tables
import certify
import oracle
from flint import ctx
ctx.prec=160
ctx.threads=1


def attempt(rec):
    name=rec['id']
    row,stats=survey.tryone(tuple(rec['box']),rec['L'],rec['mixed'],rec['t'],
                            ratio=rec.get('wedge'),ope=rec.get('ope'),ends=rec.get('ends'),**rec['options'])
    return name,row,stats


def group(j):
    return j['L'],j['K'],j['scale'],j['stable'],tuple(j.get('anchor',())),j.get('center_bias',0)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    select=ap.add_mutually_exclusive_group()
    select.add_argument('--id',action='append',help='label#line from the verification log, repeatable')
    select.add_argument('--source',action='append',help='batch name(s) in plan.jsonl')
    select.add_argument('--L',type=int,action='append',help='derivative order(s)')
    ap.add_argument('--workers',type=int,choices=range(1,17),default=4)
    ap.add_argument('--out',type=Path,required=True,help='new directory to receive results')
    ap.add_argument('--compare',action='store_true',help='compare only after search, using the submitted records')
    choice=ap.add_mutually_exclusive_group()
    choice.add_argument('--quick',action='store_true',help='reproduce only the additional low-order jobs used by quick.py')
    choice.add_argument('--alternate',action='store_true',help='reproduce only the four optional magnitude jobs')
    args=ap.parse_args()
    jobs=defaultdict(list)
    plan='alternate.jsonl' if args.alternate else 'quick.jsonl' if args.quick else 'plan.jsonl'
    for raw in (HERE/plan).read_text().splitlines():
        j=json.loads(raw)
        if args.id and j['id'] not in args.id:continue
        if args.source and j['source'] not in args.source:continue
        if args.L and j['L'] not in args.L:continue
        jobs[group(j)].append(j)
    if not jobs:ap.error('empty selection')
    args.out.mkdir(exist_ok=False,parents=True)
    if not os.environ.get('TMPDIR'):
        os.environ['TMPDIR']=str((args.out/'cache').resolve())
    done=0
    different=0
    missing=[]
    t0=perf_counter()
    last=None
    for key,records in sorted(jobs.items()):
        L,K,scale,order,anchor,center_bias=key
        if survey.settings[L][0]!=K:
            raise ValueError('check table sizes')
        if (L,K)!=last:
            stable.Stable.moment_s.cache_clear()
            stable.Stable.moment_e.cache_clear()
            oracle.grids.cache_clear()
            survey.models.clear()
            survey.models[L]=certify.Model(L,K)
            last=L,K
        print('preparing',key,'jobs',len(records),flush=True)
        stable.set_anchor(*anchor)
        oracle.grids.cache_clear()
        stable.Stable.moment_s.cache_clear()
        stable.Stable.moment_e.cache_clear()
        tbl=Tables(L,K,sc=scale,MXL=survey.settings[L][1])
        survey.tabs[L]=stable.Stable(tbl,survey.models[L],order,args.workers,beta=center_bias) if order else tbl
        with mp.get_context('fork').Pool(min(args.workers,len(records))) as pool:
            for tag,row,log in pool.imap_unordered(attempt,records):
                print(tag,*log,flush=True)
                if not row:
                    missing.append(tag)
                    continue
                (args.out/(tag+'.json')).write_text(json.dumps(row,separators=(',',':'))+'\n')
                if args.compare:
                    name,num=tag.split('#')
                    directory='alternate' if args.alternate else 'certificates'
                    reference=(HERE.parent/directory/(name+'.jsonl')).read_text().splitlines()[int(num)-1]
                    if row!=json.loads(reference):
                        different+=1
                        print('  certified, different numerical result',tag,flush=True)
                done+=1
        survey.tabs.clear()
        del tbl
    print('selected',sum(map(len,jobs.values())),'certified',done,'different' if args.compare else 'uncompared',
          different if args.compare else done,'failed',missing,'elapsed',round(perf_counter()-t0,3))
    return int(bool(missing))


if __name__=='__main__':sys.exit(main())

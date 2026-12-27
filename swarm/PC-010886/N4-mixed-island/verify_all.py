#!/usr/bin/env python3
"""Verify the main island and the additional certified applications.

No input from any search or previous run is read. Includes the supplementary
nearby spectral intervals, oblique bounds and both weaker scalar hypotheses.
The alternative independent short proofs in §9 are not needed.
"""
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter
import argparse
import subprocess
import sys

HERE=Path(__file__).resolve().parent

def run(folder,n):
    start=perf_counter()
    count=0
    def launch(log,*args,show=True):
        nonlocal count
        count+=1
        print('Running',*args,flush=True)
        t=perf_counter()
        with (folder/log).open('x') as f:
            result=subprocess.run([sys.executable,'-u',*args],stdout=f,stderr=subprocess.STDOUT,cwd=HERE)
        data=(folder/log).read_text()
        if result.returncode:
            print(data[-3000:])
            raise RuntimeError('verification failed in '+log)
        if show:
            for row in data.splitlines():
                if 'VERIFIED' in row or 'AUDIT PASSED' in row:print(row)
        print('  elapsed',round(perf_counter()-t,3),'s',flush=True)
    workers=['--workers',str(n)]
    launch('full.log','verify.py',*workers,'--audit','--extras','--windows')
    launch('window_table.md','window_table.py',str(folder/'full.log'),show=False)
    launch('export.log','projection/export.py',str(folder/'full.log'),'--out',str(folder/'polygon.json'))
    launch('polygon.log','projection/audit_polygon.py',str(folder/'polygon.json'))
    for name,flags in [('threshold',[]),('lower',['--lower'])]:
        launch(name+'.log','threshold/enclose.py',*workers,'--ope',*flags)
    print('ALL VERIFIED in',count,'steps with',n,'workers in',round(perf_counter()-start,3),'s',flush=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,choices=range(2,9),default=8)
    parser.add_argument('--out',type=Path,help='keep detailed output in this new directory')
    args=parser.parse_args()
    if args.out:
        path=args.out.resolve()
        path.mkdir(parents=True,exist_ok=False)
        run(path,args.workers)
    else:
        with TemporaryDirectory(dir=HERE) as temp:
            run(Path(temp),args.workers)

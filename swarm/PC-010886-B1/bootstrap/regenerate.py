"""Optional re-search for the rational rows. The exact check is independent."""
from pathlib import Path
import json
import os
import sys
from subprocess import run
from tempfile import TemporaryDirectory
from argparse import ArgumentParser

base=Path(__file__).resolve().parent
tmp=base.parent.parent/'.tmp'
tmp.mkdir(exist_ok=True)
env=os.environ.copy()
for t in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    env[t]='1'
if hasattr(os,'sched_getaffinity'):
    os.sched_setaffinity(0,{min(os.sched_getaffinity(0))})
def command(args,**kw):
    return run(args,cwd=base,env=env,check=True,**kw)

def build(d):
    for name in ('tables','refine'):
        command(['g++','-std=gnu++17','-fPIC','-O3','-mavx2','-mfma','-ffp-contract=off',
                 '-shared',name+'.cpp','-lquadmath','-o',str(d/(name+'.so'))])
def search(d,path):
    config=json.loads(path.read_text())
    a,b,k,m=(config[z] for z in ('a','b','k','M'))
    solver={11:'solve',15:'solve',17:'explore/first_solve',19:'solve',
            23:'whiten3',25:'whiten3',27:'whiten5',29:'whiten7',
            33:'whiten7',35:'whiten8',37:'whiten9',39:'whiten9',41:'whiten9',
            43:'whiten13'}[k]
    args={41:['3e-7'],43:['3e-7' if m==25 else '1.5e-7']}.get(k,[])
    output=d/path.name
    task=[sys.executable,'-B',solver+'.py',*map(str,(a,b,k,m)),str(output),*args]
    print(k,solver,*args,flush=True)
    with (d/(path.stem+'.log')).open('wb') as log:
        command(task,stdout=log,stderr=log)
    print('same weights' if json.loads(output.read_text())==config else 'different weights',k,flush=True)
if __name__=='__main__':
    parser=ArgumentParser()
    parser.add_argument('orders',nargs='*',type=int,help='empty selects all supplied rows')
    parser.add_argument('--keep',action='store_true',help='keep outputs in .tmp/b1-lp')
    args=parser.parse_args()
    rows=sorted((base/'rows').glob('*.json'))
    if 39 in args.orders: rows.append(base/'explore/solve39.json')
    if args.orders:
        rows=[p for p in rows if json.loads(p.read_text())['k'] in args.orders]
        assert {json.loads(p.read_text())['k'] for p in rows}==set(args.orders)
    with TemporaryDirectory(dir=tmp) as temporary:
        d=(tmp/'b1-lp') if args.keep else Path(temporary)
        d.mkdir(exist_ok=True)
        env['TMPDIR']=str(d)
        if any(json.loads(p.read_text())['k']>=37 for p in rows):build(d)
        for path in rows:search(d,path)

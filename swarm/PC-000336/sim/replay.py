"""Integrity check and exact job list for all Maxwell grid samples.
Invoke with --list 'spaced3/*' for a subset. Paths are relative to data.
Use --run PATTERN --out PATH to resample into a separate directory.
"""
import argparse
import fnmatch
import hashlib
import json
import os
from pathlib import Path
import shlex
import subprocess
import sys

HERE=Path(__file__).resolve().parent
BASE=HERE.parent
DATA=BASE/'data'
INDEX=HERE/'jobs.json'

def job(group,m):
    N,P=m['N'],m['P']
    f=m['f']
    th=['--theta',*m['theta']]
    if group=='ordered':
        return ['ordered.py',N,P,P,'--f',f,*th], P**3
    if group=='isolated':
        assert m['theta']==[.25]*3 and f==.612 and m['order']==6
        return ['isolated.py',N,P], 1
    if group=='phase':
        assert N==6 and m['A']==3 and m['seed']==903360 and f==.612 and m['order']==6
        L,j,n=m['L'],m['cluster'],m['draws']
        assert m['limit']==(22000000 if L>=8 else 12000000)
        return ['twists.py',f'{L},{j},{j+1},{n}'], n
    if group=='scan':
        assert m['A']==3 and m['seed']==711336 and f==.612 and m['order']==6
        assert m['theta']==[.25]*3 and m['eta']==.1625 and m['kappa']==.0015
        L,n=m['L'],m['draws']
        return ['scan.py',N,f'{L},{n}','--widths',*m['widths']], n*len(m['widths'])
    if group in ('spaced3','shift3','order83'):
        assert m['seed']==339766 and f==.612 and m['order']==(8 if group=='order83' else 6)
        assert m.get('registration',0.)==(.5 if group=='shift3' else 0.)
        extra={'spaced3':[],'shift3':['--registration',.5],'order83':['--order',8]}[group]
        L,n=m['L'],m['spec'][0][1]
        assert m['spec']==[[1.,n]]
        return ['spaced.py',N,m['A'],f'{L},{n}',*th,'--method',m['method'],
            '--max-entries',m.get('max_entries',5000000),*extra], n
    assert group in ['angle','velocity','dense','shift','order8','f608','f616']
    return ['ensemble.py',N,P,P,*th,'--f',f,'--seed',m['seed'],
            '--order',m['order'],'--registration',m.get('registration',0.),
            '--spec',*(f'{p},{n}' for p,n in m['spec'])], 1+sum(n for p,n in m['spec'])

def index(datadir,partial):
    jobs={}
    for f in sorted(datadir.glob('*/*.jsonl')):
        content=f.read_bytes()
        rows=content.splitlines()
        if not rows and partial:continue
        m=json.loads(rows[0])
        args,count=job(f.parent.name,m)
        if partial and len(rows)-1<count:continue
        assert len(rows)==count+1,(f,count,len(rows)-1)
        name=f.relative_to(datadir).as_posix()
        jobs[name]=dict(argv=list(map(str,args)),rows=count,sha256=hashlib.sha256(content).hexdigest())
    return jobs

def main():
    p=argparse.ArgumentParser()
    g=p.add_mutually_exclusive_group()
    g.add_argument('--verify',action='store_true',help='check hashes, settings, row counts and coverage (default)')
    g.add_argument('--list',metavar='PATTERN',help='print commands without executing')
    g.add_argument('--run',metavar='PATTERN',help='execute commands serially')
    g.add_argument('--index',type=Path,help='author utility to write a manifest for the raw simulation data')
    p.add_argument('--partial',action='store_true',help='allow unfinished samples when indexing')
    p.add_argument('--manifest',type=Path,default=INDEX)
    p.add_argument('--input',type=Path,default=DATA)
    p.add_argument('--out',type=Path)
    a=p.parse_args()
    if a.index is not None:
        jobs=index(a.input,a.partial)
        a.index.write_text('{\n'+',\n'.join(json.dumps(k)+': '+json.dumps(v) for k,v in jobs.items())+'\n}\n')
        print('indexed',len(jobs),'files')
        return
    jobs=json.loads(a.manifest.read_text())
    if not (a.list or a.run):
        if a.partial:p.error('use --partial only for --index')
        local=index(a.input,False)
        mismatch=[f for f in sorted(set(local)|set(jobs)) if jobs.get(f)!=local.get(f)]
        if mismatch:raise SystemExit('mismatched or missing data: '+str(mismatch))
        print('verified',len(local),'files and',sum(r['rows'] for r in jobs.values()),'rows')
        return
    if a.run and a.out is None:p.error('choose --out for new simulations')
    out=(a.out or Path('resampled')).resolve()
    if a.run and (DATA in out.parents or out==DATA):p.error('refusing to overwrite distributed data')
    env=dict(os.environ)
    for v in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS']:
        env[v]='1'
    hit=[]
    for name,meta in jobs.items():
        if not fnmatch.fnmatchcase(name,a.run or a.list):continue
        target=out/name
        script,*args=meta['argv']
        command=[sys.executable,'-u',str(HERE/script),str(target.parent),*args]
        print(shlex.join(command),flush=True)
        hit.append(name)
        if a.run:
            if target.exists():raise FileExistsError(target)
            subprocess.run(command,env=env,check=True)
            assert target.is_file()
            raw=target.read_bytes()
            assert len(raw.splitlines())==meta['rows']+1
            print(name,'matching hash' if hashlib.sha256(raw).hexdigest()==meta['sha256']
                else 'hash differs (check numerical precision)',flush=True)
    if not hit:raise SystemExit('no such jobs')

if __name__=='__main__':
    main()

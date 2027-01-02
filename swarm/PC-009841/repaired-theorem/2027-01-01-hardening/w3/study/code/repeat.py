#!/usr/bin/env python3
"""Check determinism with a single-worker executable, splitting the largest
group into bounded batches of independent roots. No reference file is used
to choose the order when reassembling the table.
"""
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from pathlib import Path
from hashlib import sha256
import argparse
import os
import subprocess
import sys
from audit import dyadic, require

src=Path(__file__).resolve().parent
work=Path('.tmp/w3')

def read_pairs(path):
    tokens=path.read_text().split()
    require(len(tokens)%2==0 and len(set(tokens[::2]))==len(tokens)//2,'counter format')
    return dict(zip(tokens[::2],tokens[1::2]))

def by_root(stem,stride,offset):
    # A completed binary root has sum of leaf weights 2^-depth equal to 1.
    info=read_pairs(stem.with_suffix('.txt'))
    first=stem.with_suffix('.log').read_text().splitlines()[0]
    require(first.endswith(f'workers 1 group 2 stride {stride} offset {offset}'),first)
    require(info.get('group')=='2' and info.get('failures')=='0','incomplete or failed batch')
    items,root=[],[]
    score=Fraction(0)
    with stem.with_suffix('.tsv').open() as leaves:
        for line in leaves:
            depth=int(line.split()[1])
            require(0<=depth<=22,'depth')
            root.append(line)
            score+=Fraction(1,2**depth)
            require(score<=1,'depth sum')
            if score==1:
                items.append(''.join(root))
                score=0
                root=[]
    require(not root and len(items)==int(info['roots']),'incomplete batch')
    return items,info

def combine(dest,stride):
    batches=[by_root(dest/f'band{i}',stride,i) for i in range(stride)]
    counts=[b[1] for b in batches]
    num=sum(len(b[0]) for b in batches)
    require(num==17*16*62,'root count')
    with (dest/'group2.tsv').open('w') as out:
        for i in range(num):
            out.write(batches[i%stride][0][i//stride])
    merged={}
    for k in counts[0]:
        values=[batch[k] for batch in counts]
        if k=='group':
            merged[k]='2'
        elif k in ('upper','other'):
            merged[k]=max(values,key=dyadic)
        elif k=='depth':
            merged[k]=str(max(map(int,values)))
        else:
            merged[k]=str(sum(map(int,values)))
    (dest/'group2.txt').write_text(' '.join(f'{k} {v}' for k,v in merged.items())+'\n')
    print(f'  assembled {num} ordered roots from {stride} batches for group 2')

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('backend',choices=('arb','mpfr'))
    parser.add_argument('directory',type=Path)
    parser.add_argument('--reuse',action='store_true',help='assemble and compare previously generated parts')
    parser.add_argument('--jobs',type=int,choices=range(1,9),default=1,help='independent single-worker invocations')
    args=parser.parse_args()
    arb=args.backend=='arb'
    dest=args.directory
    dest.mkdir(exist_ok=True,parents=True)
    exe=work/('verify' if arb else 'verify_mpfr')
    reference=src/'outputs' if arb else src/'outputs/mpfr'
    require(dest.resolve() not in (src/'outputs',src/'outputs/mpfr'),'choose a fresh destination')
    stride=2 if arb else 3
    print('repeat',args.backend)
    env=dict(os.environ,OMP_NUM_THREADS='1',OMP_DYNAMIC='false')
    if not args.reuse:
        jobs=[(2,f'band{i}',stride,i) for i in range(stride)]+[(g,f'group{g}',1,0) for g in (0,1,3)]
        def run(job):
            g,stem,step,i=job
            with (dest/(stem+'.txt')).open('w') as out,(dest/(stem+'.log')).open('w') as log:
                subprocess.run([exe,str(g),dest/(stem+'.tsv'),str(step),str(i)],
                               env=env,check=True,stdout=out,stderr=log)
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            list(pool.map(run,jobs))
    for g in (0,1,3):
        hdr=(dest/f'group{g}.log').read_text().splitlines()[0]
        require(hdr.endswith(f'workers 1 group {g} stride 1 offset 0'),'single thread')
    combine(dest,stride)
    with (dest/'audit.txt').open('w') as out:
        subprocess.run([sys.executable,src/'audit.py',dest],check=True,stdout=out,env=env)
    for entry in (reference/'signs.sha256').read_text().splitlines():
        digest,name=entry.split()
        raw=(dest/name).read_bytes()
        require(sha256(raw).hexdigest()==digest and raw==(reference/name).read_bytes(),f'different {name}')
        print('  identical',name)
    print('PASS full single-worker output identical')
if __name__=='__main__':
    main()

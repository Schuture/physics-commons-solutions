"""Index and optionally replay selected proof rows, given the earlier bounds.
Use verify.py to prove the full claim. This script is a reading aid.
"""
import argparse
import contextlib
import io
import json
from collections import Counter
from pathlib import Path
from verify import original,no_gap,one_channel_transition,show,read,report
from atlas import replay,GAP,FREE
from radial import require

ROOT=Path(__file__).resolve().parent


def rational(v):
    try:return show(v)
    except ArithmeticError:return str(v)


def source(label):
    name,k=label
    if name!='base':return name,str(k)
    if k in ('slo','sup'):return 'base_s.json',str(int(k=='sup'))
    return 'base_e.json',k


def list_rows(jobs):
    yield 'threshold\tfile\tkey\ttest\tL\tKe\tKo\tHe\tHo\tJ\tx0\tx1\ty0\ty1\ttest arguments'
    for label,(row,mode,v,g) in jobs:
        name,k=source(label)
        params=map(str,row[4])
        limits=' '.join(map(rational,v or ()))
        yield '\t'.join((rational(g),name,k,mode,*params,*row[:4],limits))


def audit(jobs):
    """Check coverage of the data files, distinct from region coverage."""
    seen={}
    for label,(row,mode,v,g) in jobs:
        name,k=source(label)
        if (name,k) in seen:require(seen[name,k]==row,'changed source')
        seen[name,k]=row
    used={f for f,k in seen}
    extras=set(p.name for p in (ROOT/'certificates').glob('*.json'))-used
    if extras:print('Superseded files',*sorted(extras))
    count=0
    for name in sorted(used):
        rows=read(name)
        for k,r in (rows.items() if isinstance(rows,dict) else enumerate(rows)):
            if name=='base_s.json':r=r[1]
            require(seen[name,str(k)]==r,('source mismatch',name,k))
            count+=1
    require(count==len(seen),'label count')
    print('Index of obligations in addition to coarse.json')
    print(len(used),'files',count,'stored rows',len(jobs),'uses in proof order')
    for g in (GAP,FREE):
        group=[j for l,j in jobs if j[3]==g]
        print('Spin-two threshold',rational(g),'uses',len(group),'by test',
              dict(Counter(j[1] for j in group)))
        print('Orders',dict(sorted(Counter(j[0][4][0] for j in group).items())))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--table',action='store_true',help='print tab-separated table of rows')
    p.add_argument('--file',help='replay the rows in this certificate file, e.g. lines9b.json')
    p.add_argument('--key',help='within the given file, replay only this key or zero-based index')
    p.add_argument('--workers',type=int,default=8)
    a=p.parse_args()
    jobs=[]
    with contextlib.redirect_stdout(io.StringIO()):
        x=original(jobs)
        y=no_gap(jobs)
        one_channel_transition(jobs)
    if a.table:
        print(*list_rows(jobs),sep='\n')
        return
    audit(jobs)
    if a.file:
        tasks=[t for t in jobs if source(t[0])[0]==a.file and
                (a.key is None or source(t[0])[1]==a.key)]
        if not tasks:p.error('file or key not in the obligation list')
        print(*list_rows(tasks),sep='\n',flush=True)
        replay(tasks,a.workers)
        print('PASS selected rows only, conditional on preceding bounds')
    else:
        if a.key:p.error('--key needs --file')
        print('Index only. The signs are checked by verify.py.')


if __name__=='__main__':main()

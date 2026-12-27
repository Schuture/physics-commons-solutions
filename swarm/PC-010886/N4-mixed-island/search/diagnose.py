#!/usr/bin/env python3
"""Reproduce the misleading numerical result discussed in NOTES.
No claims of exclusion are made in this diagnostic experiment.
"""
from pathlib import Path
import sys,json,os
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
import survey
import oracle,stable
from flint import fmpq as Q,ctx
from tables import Tables
from certify import Model,Proof,Box,wedge
from positive import NotPositive
ctx.prec=160
ctx.threads=1

def check(M,record):
    x,y=map(Q,record['point'])
    r=list(map(Q,record['wedge']))
    p=Proof(M,Box(x,x,y,y,2),record['alpha'],r)
    u,b,v=p.light()
    ratio=Q(153244304,105185373)
    val=(u+b*ratio+v*(ratio*ratio))[0,0]
    print('finite light test on the decimal reference direction',val,flush=True)
    print('wedge controls',*(h[0][0,0] for h in wedge([u,b,v],r)),flush=True)
    try:p.base()
    except NotPositive as err:
        print('Interval checker REJECTED the candidate',str(err),flush=True)
        return
    print('Initial tests passed, no conclusion',flush=True)

def attempt(M,T,w):
    s=.518148806
    e=1.41262528
    center=1.45689747
    r=(1,center-w,1,center+w)
    a,info=oracle.search(T,s,s,e,e,ratio=r,return_info=True,maxround=32,cut=.055,verb=1)
    print('half width',w,'numeric candidate',a is not None,'info',info,flush=True)
    if a is None:return
    values=T.rounded(a) if hasattr(T,'rounded') else [int(round(x*1.e28)) for x in a]
    data={'point':['259074403/500000000','8828908/6250000'],
          'wedge':[str(Q(round(i*10**12),10**12)) for i in r],'alpha':values}
    if tuple(map(Q,data['point']))!=(Q(518148806,10**9),Q(141262528,10**8)):
        raise ValueError('reference transcription')
    check(M,data)
    return data

def main():
    import argparse
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--check-only',action='store_true',help='just recheck saved rejections')
    ap.add_argument('--out',type=Path,help='write unverified numerical candidates to new file')
    args=ap.parse_args()
    L,K=27,44
    if args.check_only:
        M=Model(L,K,[0])
        for line in (HERE/'diagnostic.jsonl').read_text().splitlines():
            check(M,json.loads(line))
        return
    M=Model(L,K)
    T=Tables(L,K,sc=-1.35)
    rec=[]
    for tag in ('plain double','centered basis'):
        print('Method',tag,flush=True)
        if tag=='centered basis':T=stable.Stable(T,M,order=5,nworkers=1)
        for w in (.012,.00004):
            row=attempt(M,T,w)
            if row:rec.append(row)
    if args.out:
        with args.out.open('x') as f:
            for row in rec: print(json.dumps(row,separators=(',',':')),file=f)

if __name__=='__main__':main()

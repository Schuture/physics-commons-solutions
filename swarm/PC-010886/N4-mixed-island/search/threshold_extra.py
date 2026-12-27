#!/usr/bin/env python3
"""Replay the search for the extra-scalar multiplicity tests."""
from threshold_search import HERE,G,setgap,tables,Model,oracle,survey,ctx
from multiplicity_search import Proxy
import argparse,json
from pathlib import Path
from flint import fmpq as Q

B=(517900000,518790000,1409000000,1418500000)

def solve(L,mix):
    model=Model(L,28)
    W=tables.Tables(L,28,sc=6,MXL=15)
    setgap(model,W,G)
    T=Proxy(W)
    y,info=oracle.search(T,*survey.real(B),mixed=mix,return_info=True,lights=3 if mix else 0,
                         cut=.08,maxround=32,merge=True,warm=True)
    print('Search',L,mix,info,flush=True)
    if y is None:raise ValueError('no result')
    return dict(L=L,K=T.K,t=6,box=list(B),alpha=[int(round(float(x)*1.e28)) for x in y])


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--compare',action='store_true')
    ap.add_argument('--lower',action='store_true')
    args=ap.parse_args()
    if args.lower:G=Q(11,4)
    ctx.prec=160
    ctx.threads=1
    rows=[solve(7,False),solve(9,True)]
    with args.out.open('x') as f:
        for row in rows:print(json.dumps(row,separators=(',',':')),file=f)
    if args.compare:
        ref=HERE.parent/'threshold'/('lower-extra.jsonl' if args.lower else 'extra.jsonl')
        print('same rows',rows==list(map(json.loads,ref.read_text().splitlines())))

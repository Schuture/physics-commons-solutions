#!/usr/bin/env python3
"""Optional reconstruction of the supplementary central charge functional."""
import sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
import argparse
import json
import time
from fractions import Fraction as F
import survey
import stable
import oracle
import tables
import numpy as np
from flint import ctx
from certify import Model
import ward
import verify

ctx.prec=160
ctx.threads=1


class Proxy:
    """Change the identity row by a fixed multiple of the stress block."""
    def __init__(self,T,value):
        self.T=T
        self.c=float(F(str(value)))

    def __getattr__(self,name):
        return getattr(self.T,name)

    def frame(self,s,e,mixed=True,only=False,edge=None,ope=None):
        T=self.T
        if not (mixed and edge is None and ope is None):raise ValueError('Ward system')
        u,l,v,t=oracle.frame(T,s,e)
        weight=T.W[0][1][0]*(4*oracle.R)**3/ward.denominator(T.K)
        ref=v[0][T.bound[0][1]]
        return u*self.c+weight*(np.array([s*s,s*e,e*e])@ref),l,v,t


def solve(M,T,job):
    q=Proxy(T,job['ward'])
    start=time.perf_counter()
    B=job['box']
    angles=list(map(lambda x:float(F(x)),job['wedge'])) if 'wedge' in job else None
    y,info=oracle.search(q,*survey.real(B),ratio=angles,mixed=True,return_info=True,**job['options'])
    print('minimum bound',job['ward'],'order',M.L,info,flush=True)
    if y is None:return None
    row={k:job[k] for k in ('box','wedge','t','L','K') if k in job}
    row['alpha']=T.rounded(y) if hasattr(T,'rounded') else [int(round(float(x)*1.e28)) for x in y]
    verify.validate(row)
    p=ward.functional(row,M)
    from flint import fmpq
    p.minC=fmpq(str(F(job['ward'])))
    stats=p.check()
    print('certified',stats.splits,stats.full,'seconds',round(time.perf_counter()-start,3),flush=True)
    row['ward']=job['ward']
    return row


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--compare',action='store_true')
    args=parser.parse_args()
    data=json.loads((HERE/'ward_job.json').read_text())
    L,K=data['L'],data['K']
    M=Model(L,K)
    T=tables.Tables(L,K,sc=data['scale'],MXL=survey.settings[L][1])
    if data['stable']:
        T=stable.Stable(T,M,order=data['stable'],nworkers=1,beta=data.get('center_bias',0))
    row=solve(M,T,data)
    if row is None:raise ValueError('no solution')
    with args.out.open('x') as f:print(json.dumps(row,separators=(',',':')),file=f)
    if args.compare:
        print('same row',row==json.loads(ward.PATH.read_text()))


if __name__=='__main__':main()

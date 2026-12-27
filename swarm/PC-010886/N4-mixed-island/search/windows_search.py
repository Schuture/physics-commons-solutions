#!/usr/bin/env python3
"""Numerical proposals for the open intervals in windows.py."""
import os,sys,json,argparse,time
from pathlib import Path
from fractions import Fraction as F
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
for name in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','OMP_NUM_THREADS','BLIS_NUM_THREADS']:
    os.environ[name]='1'
import oracle,tables,stable,survey
import numpy as np
import mass,ward
from flint import fmpq as Q
from flint import ctx
from positive import NotPositive
from windows import check,origin,Model

class Initial:
    def __init__(self,T,h,tgt):
        self.T=T
        self.goal=tgt
        self.window=(0,2,None,h)
    def __getattr__(self,name):
        return getattr(self.T,name)
    def boundary_terms(self,corners,ratio,ends):
        H=[];S=[]
        w=self.T.W[0][1][0]*(4*oracle.R)**3/ward.denominator(self.T.K)
        for s,e in corners:
            u,l,v,t=oracle.frame(self.T,s,e)
            U=w*v[0][self.T.bound[0][1]]
            S.append(U)
            for a in ends:
                for r in (ratio[1],ratio[3]):
                    H.append(u+(4*oracle.R)**e*a*a*(l[0]+r*l[1]+r*r*l[2]))
        Id=np.array([1,0,1])
        return [np.array([self.goal*V+Id[:,None]*z for V in S for z in H])]

class Closed:
    def __init__(self,T,iv,tgt,samples,orth):
        self.orth=orth
        self.T=T;self.iv=iv
        self.goal=tgt
        self.window=None
        self.samples=samples
        self.boundary_replaces=True
    def __getattr__(self,name):
        return getattr(self.T,name)
    def boundary_terms(self,corners,ratio,ends):
        H=[];S=[]
        charge,ell,lo,hi=self.iv
        k=0 if charge=='even' else 1
        N=max(1,self.T.K-2-ell) if ell else self.T.K-1
        d=mass.denominators(ell,N,k==0)
        i=self.T.ell[k].index(ell)
        w=self.T.W[k][i]
        vals=np.linspace(float(F(lo)),float(F(hi)),self.samples)
        z=vals-origin(ell)
        wt=[(4*oracle.R)**x/float(d(Q(str(F(str(t))))))*w*(t**np.arange(len(w))) for x,t in zip(vals,z)]
        for s,e in corners:
            u,l,v,t=oracle.frame(self.T,s,e)
            data=v[k][self.T.bound[k][i]:self.T.bound[k][i+1]]
            for row in wt:S.append(np.tensordot(row,data,axes=1))
            for a in ends:
                for r in (ratio[1],ratio[3]):
                    H.append(u+(4*oracle.R)**e*a*a*(l[0]+r*l[1]+r*r*l[2]))
        Id=np.array([1.,0.,1.])[:,None] if not k else 1
        if self.orth:
            sr,er=.518148806,1.41262528
            Id=np.array([er*er,-2*er*sr,sr*sr])[:,None]/(er*er+sr*sr)
        return [np.array([self.goal*V+Id*z for V in S for z in H])]

def propose(M,T,j):
    window=j['window']
    sector,ell,lo,hi=window
    T.window=None
    source=T
    if j.get('mode')=='initial':
        source=Initial(T,float(F(hi)-3),j['target'])
    elif j.get('mode') in ('cap','orth'):
        source=Closed(T,window,j['target'],j['samples'],j['mode']=='orth')
    else:
        T.window=(int(sector=='odd'),ell,float(F(lo)-origin(ell)),float(F(hi)-origin(ell)))
    oracle.grids.cache_clear()
    w=list(map(lambda z:float(F(z)),j['wedge'])) if 'wedge' in j else None
    ends=list(map(lambda z:float(F(z)),j['ends'])) if 'ends' in j else None
    alpha,info=oracle.search(source,*survey.real(j['box']),ratio=w,ends=ends,return_info=True,**j['options'])
    if alpha is None:return None,[*info,'search']
    result=T.rounded(alpha) if hasattr(T,'rounded') else [int(round(float(x)*1.e28)) for x in alpha]
    r={k:v for k,v in j.items() if k in ('L','K','t','window','box','wedge','ends','mode')}
    r['alpha']=result
    try:z=check(M,r)
    except NotPositive as ex:return None,[*info,str(ex)]
    return r,[*info,'PASS',z.groups,z.splits,z.full]

def run(args):
    ctx.prec=160
    ctx.threads=1
    plan=list(map(json.loads,(HERE/'windows.jsonl').read_text().splitlines()))
    ref=HERE.parent/'certificates'/'windows.jsonl'
    good=0
    t=time.perf_counter()
    prev=None
    with args.out.open('x') as f:
        for i,j in enumerate(plan,1):
            if args.id and i not in args.id:continue
            key=tuple(j[k] for k in ('L','K','scale','order'))+(j.get('center_bias',0),)
            if key!=prev:
                L,K,scale,n,beta=key
                M=Model(L,K)
                T=tables.Tables(L,K,sc=scale,MXL=survey.settings[L][1])
                if n:T=stable.Stable(T,M,order=n,nworkers=1,beta=beta)
                prev=key
            r,log=propose(M,T,j)
            print(i,j['window'],log,flush=True)
            if not r:raise ArithmeticError('no candidate')
            print(json.dumps(r,separators=(',',':')),file=f,flush=True)
            good+=1
            if args.compare:
                print('same row',r==json.loads(ref.read_text().splitlines()[i-1]))
    if not good:raise ValueError('no trials')
    print('Rows',good,'seconds',round(time.perf_counter()-t,3))

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--id',type=int,action='append')
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--compare',action='store_true')
    run(ap.parse_args())

#!/usr/bin/env python3
"""Numerical reconstruction of the additional scalar-weight certificates."""
import argparse
import json
from fractions import Fraction
from pathlib import Path
import os
import sys
import time
from multiprocessing import get_context
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
for v in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[v]='1'
import numpy as np
import oracle
import survey
from tables import Tables

T=None
PRIMARY=False


def boundary(T,C,N,primary=None):
    # These samples guide the numerical optimizer. Only the subsequent
    # certificate test with unbounded spins and continuous Delta proves a bound.
    n=T.n
    z=np.linspace(0,2.5,N) if N else np.array([0.,.14,.41,.6,.82,1.,1.25,1.55,1.95,2.25,2.5])
    # Removing the constant row divides the remaining polynomial by z.
    c=(z[:,None]**np.arange(T.S.shape[2]-1))/np.polynomial.polynomial.polyval(z,T.D[1:])[:,None]
    def coeff(q):
        P=q**np.arange(T.S.shape[1])
        B=np.einsum('p,upxm->uxm',P,T.S[:,:,1:],optimize=True)
        regular=(c@B)*(1/C if primary else 6/(5*C))
        coef=np.array([sum((j-i-1)*.25**(j-i-2)*q**i for i in range(j-1))
                       for j in range(T.S.shape[1])])
        residue=(coef@T.S[:,:,0,:])[:,None,:]*(1/T.D[1] if primary else 3/(2*C*T.D[1]))
        return np.concatenate([regular,residue],axis=1)
    X=coeff(0.)[0]
    def allrows(corners,ratio,ends):
        out=[]
        for s,e in corners:
            h=(s+e)/2
            m,w=coeff((e-s)**2)
            u=oracle.frame(T,s,e,True,True,edge=[] if s==.5 else None)[0]
            a,b,g,f=T.k(s,1),T.k(e,1),T.k(h,1),T.k(h,0)
            U=np.zeros((len(X),3,5*n))
            V=np.zeros((len(m),5*n))
            U[:,0,:n]=X@a
            U[:,2,n:2*n]=X@b
            U[:,1,2*n:3*n]=X@g
            U[:,1,4*n:]=X@f
            active=slice(None,-1) if primary else slice(None)
            U[active,0]+=u
            U[active,2]+=u
            V[:,2*n:3*n]=m@g
            V[:,3*n:4*n]=w@g
            V[:,4*n:]=-m@f
            V[active]+=u
            out.extend([U,V])
        return out
    if not primary:return allrows

    def with_residue_tests(corners,ratio,ends):
        out=allrows(corners,ratio,ends)
        # Trial shifts on the constant row and extra samples for
        # numerical guidance. No bounds are inferred from this grid.
        x,y=primary.get('reserve',[0,0])
        if x or y:
            for i,(s,e) in enumerate(corners):
                u=oracle.frame(T,s,e,True,True,edge=[] if s==.5 else None)[0]
                if x:
                    out[2*i][-1,0]+=u*x
                    out[2*i][-1,2]+=u*x
                if y:out[2*i+1][-1]+=u*y
        if 'oshift' in primary:
            # For some tiles use ordinary scalar samples near the
            # lower end of the interval in place of the pole constraint.
            z=np.array([primary['threshold'],.015,.18,.46,.66,.835,1.,1.25,1.55,1.95,2.25,2.5])
            for i,(s,e) in enumerate(corners):
                h=(s+e)/2
                g,f=T.k(h,1),T.k(h,0)
                u=oracle.frame(T,s,e,True,True)[0]
                m,w=np.stack([T.light(.5+x,(e-s)**2) for x in z],axis=1)/primary['oshift']
                V=np.zeros((len(z),5*n))
                V[:,2*n:3*n]=m@g
                V[:,3*n:4*n]=w@g
                V[:,4*n:]=-m@f
                out[2*i+1]=V+u
        m=primary.get('guide',0)
        if m:
            sx,ex=zip(*corners)
            grid=[(s,e) for s in np.linspace(min(sx),max(sx),m)
                  for e in np.linspace(min(ex),max(ex),m)]
            extras=allrows(grid,ratio,ends)
            for k in range(2):
                data=np.stack([v[-1] for v in extras[k::2]])
                rows=oracle.quadratic_controls(data.reshape(m,m,-1)).reshape(data.shape)
                out.append(rows[[i for i in range(m*m) if i%m%2 or (i//m)%2]])
        return out
    return with_residue_tests


def solve(pair):
    i,j=pair
    T.boundary_terms=boundary(T,j['shift'],j['density'],j if PRIMARY else None)
    direction=[float(Fraction(z)) for z in j['wedge']] if j['wedge'] else None
    a,log=oracle.search(T,*survey.real(j['box']),mixed=True,ratio=direction,return_info=True,**j['options'])
    if a is None:raise ArithmeticError(j['id'],log)
    r={k:j[k] for k in ('box','L','K','t')}
    r['alpha']=[int(round(float(x)*1.e28)) for x in a]
    if direction:r['wedge']=j['wedge']
    return i,r,log


def main():
    global T,PRIMARY
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--workers',type=int,choices=range(1,9),default=4)
    ap.add_argument('--index',action='append',type=int,help='one-based row of the chosen table, repeatable')
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--primary',action='store_true',help='reconstruct primary.jsonl instead')
    ap.add_argument('--strip',action='store_true',help='reconstruct the additional upper strip')
    ap.add_argument('--compare',action='store_true')
    args=ap.parse_args()
    PRIMARY=args.primary or args.strip
    label='primary' if PRIMARY else 'additional'
    plan='primary.jsonl' if PRIMARY else 'stability.jsonl'
    source=HERE.parent/'stability'
    if args.strip:
        label='strip'
        plan='strip.jsonl'
        source=HERE.parent/'extension'
    if not os.environ.get('TMPDIR'):
        root=HERE.parent/'.tmp'
        root.mkdir(exist_ok=True)
        os.environ['TMPDIR']=str(root.resolve())
    started=time.perf_counter()
    jobs=list(enumerate(map(json.loads,(HERE/plan).read_text().splitlines()),1))
    if args.index:
        jobs=[(i,j) for i,j in jobs if i in args.index]
        if len(jobs)!=len(set(args.index)):ap.error('missing job')
    groups=sorted(set((j['L'],j['K']) for i,j in jobs))
    out={}
    with args.out.open('x') as f:
        for L,K in groups:
            pairs=[(i,j) for i,j in jobs if (j['L'],j['K'])==(L,K)]
            T=Tables(L,K,sc=-1.35,MXL=survey.settings[L][1])
            with get_context('fork').Pool(min(len(pairs),args.workers)) as pool:
                for i,r,log in pool.imap_unordered(solve,pairs):
                    out[i]=r
                    print(label+'#'+str(i),*log,flush=True)
        if set(out)!={i for i,j in jobs}:raise ArithmeticError('incomplete')
        for i,j in jobs:print(json.dumps(out[i],separators=(',',':')),file=f)
    if args.compare:
        data=list(map(json.loads,(source/(label+'.jsonl')).read_text().splitlines()))
        diff=[i for i,r in out.items() if data[i-1]!=r]
        print('Different rows',diff)
    print('Reconstructed',len(out),'integer vectors in',round(time.perf_counter()-started,3),'s')


if __name__=='__main__':main()

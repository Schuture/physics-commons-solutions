#!/usr/bin/env python3
"""Optional replay of the extra-scalar search at G = 29/10 or G = 11/4."""
import os,sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
for key in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS']:
    os.environ[key]='1'
import argparse,json,time
import multiprocessing as mp
import survey,tables,oracle,stable
from basis import powershift
from certify import Model
from flint import ctx,fmpq as Q,arb_mat as Mat
from radial import require
import numpy as np

G=Q(29,10)

def shift(M,G):
    odd,N,Z=M.sigma
    S=powershift(Z,G-Q(1,2))
    M.even[0]=S*M.epsilon
    def translate(table):
        return Mat([r for j in range(N+1)
                    for r in (S*Mat(table[j::N+1])).tolist()])
    data=[x.tolist() for x in odd]
    for i in range(2):
        trans=translate(data[i]).tolist()
        data[i]=Mat([trans[j*(Z+1)+k] for k in range(Z+1) for j in range(N+1)])
    M.odd[0]=tuple(data),N,Z

def setgap(M,T,G):
    shift(M,G)
    n=T.S.shape[2]
    B=tables.fn(powershift(n-1,G-Q(1,2)))
    Y=np.transpose(B@T.S,(1,0,2,3))
    require(T.E[:n].shape==Y[0,0].shape)
    T.E[:n]=Y[0,0]/T.W[0][0][:,None]
    T.O[:,:,:n]=Y/T.W[1][0][None,None,:,None]
    oracle.grids.cache_clear()


def search(row):
    return survey.tryone(tuple(row['box']),row['L'],row['mixed'],row['t'],
                         ratio=row['wedge'],ope=row.get('ope'),**row['options'])


def run(args):
    ctx.prec=160
    ctx.threads=1
    start=time.perf_counter()
    global G
    if args.lower:G=Q(11,4)
    name='lower' if args.lower else 'threshold'
    if args.ope:name+='-magnitudes'
    jobs=[json.loads(z) for z in (HERE/(name+'.jsonl')).read_text().splitlines()]
    groups={}
    for i,row in enumerate(jobs,1):
        if args.id and i not in args.id:continue
        key=row['L'],row['K'],row['scale'],row.get('stable',0)
        groups.setdefault(key,[]).append((i,row))
    require(groups,'empty selection')
    out={}
    for (L,K,scale,order),pairs in sorted(groups.items()):
        M=Model(L,K)
        T=tables.Tables(L,K,sc=scale,MXL=survey.settings[L][1])
        setgap(M,T,G)
        if order:
            # Keep any shifted Taylor data apart from the G=3 cache.
            old=stable.path
            def path(*par,**kw):
                return Path(str(old(*par,**kw))+('-G275' if args.lower else '-G29'))
            stable.path=path
            try:T=stable.Stable(T,M,order=order,nworkers=args.workers)
            finally:stable.path=old
        survey.tabs[L]=T
        survey.models[L]=M
        with mp.get_context('fork').Pool(min(len(pairs),args.workers)) as pool:
            for (i,r),(record,log) in zip(pairs,pool.imap(search,[j for i,j in pairs])):
                print('trial',i,r['source'],log,flush=True)
                require(record is not None,'no result',i)
                out[i]=record
        survey.tabs.clear()
        survey.models.clear()
        del T,M
    with args.out.open('x') as f:
        for i in sorted(out):
            print(json.dumps(out[i],separators=(',',':')),file=f)
    if args.compare:
        ref=HERE.parent/'threshold'/('lower.jsonl' if args.lower else 'gap.jsonl')
        if args.ope:ref=HERE.parent/'threshold'/(name+'.jsonl')
        rows=list(map(json.loads,ref.read_text().splitlines()))
        print('same rows',sum(r==rows[j-1] for j,r in out.items()),'of',len(out))
    print('Search seconds',round(time.perf_counter()-start,3))


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--ope',action='store_true',help='replay the four magnitude rows')
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--id',type=int,action='append',help='one-based line number, repeatable')
    ap.add_argument('--workers',type=int,choices=range(1,17),default=4)
    ap.add_argument('--compare',action='store_true')
    ap.add_argument('--lower',action='store_true')
    run(ap.parse_args())

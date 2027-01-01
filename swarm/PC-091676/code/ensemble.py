"""Paired ensembles, using sampled q alone in every readout.
Run with python3 ensemble.py --workers 6. See README for smaller examples.
"""
import os
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[name]='1'
from pathlib import Path
import argparse, multiprocessing as mp, time
import numpy as np
from targets import M,ZC,TF,draw
from field import field,read,probe_grid,loga,circles
HERE=Path(__file__).resolve().parent
OUT=HERE.parent/'results'
TMP=HERE.parent.parent/'.tmp'/'ens'
# A and B, separately, in the order launch, downstream, isolated-position launch.
SIZES={128:256,512:192,2048:128,4096:64}
DENSITY=24
WID=4.5
WIDTHS=(.125,.25,.5,1.)
TW=1.5
SEED=9375151
ANG=48
RAD=(.073,.154,.20,.29)

def get_seed(n,i):
    return SEED+10000*n+i

def grid(n,density=DENSITY):
    h=1/(M*density)
    qx=int(n*density*WID)
    x=np.arange(-qx,qx+1)*h
    return x,h

def intervals(n,width,density=DENSITY,limit=2.):
    edges=np.arange(-limit,limit+.001,width)
    idx=np.rint((edges+WID)*density*n).astype(int)
    return list(zip(idx[:-1],idx[1:]))

def run_one(n,i):
    seed=get_seed(n,i)
    z,zet,y=draw(n,seed)
    x,dx=grid(n)
    L=n/M
    probe=probe_grid(ZC,ANG,RAD)
    wide=probe_grid(ZC,ANG)
    v=[];checks=[];widths=[];big=[];tap=[]
    for sign in [1,-1]:
        for t,coord in [(0.,y[sign][0]),(TF*L,y[sign][0]),(0.,y[sign][1])]:
            q,stats=field(z,zet,coord,t,x,stats=True)
            mass=np.trapezoid(abs(q)**2)*dx
            checks.append([*stats,mass/(4*z.imag.sum())-1,abs(q).max(),max(abs(q[0]),abs(q[-1]))])
            v.append(read(q,dx,intervals(n,.25,limit=4),probe))
            widths.append(np.vstack([read(q,dx,intervals(n,w),wide) for w in WIDTHS if w!=.25]))
            tap.append(read(q,dx,intervals(n,.25),wide,TW))
            big.append(read(q,dx,intervals(n,.5,limit=3.5),wide))
    val=np.array(v).reshape(2,3,-1,7)
    aux=np.array(widths).reshape(2,3,-1,4)
    taper=np.array(tap).reshape(2,3,-1,4)
    wide=np.array(big).reshape(2,3,-1,4)
    if not (np.isfinite(val).all() and np.isfinite(aux).all() and np.isfinite(taper).all() and np.isfinite(wide).all()):
        raise ArithmeticError(seed)
    return dict(main=val,aux=aux,taper=taper,wide=wide,checks=np.array(checks).reshape(2,3,-1),seed=seed)

def task(args):
    n,i=args
    path=TMP/f'{n}_{i}.npz'
    if not path.exists():
        row=run_one(n,i)
        temp=path.with_suffix('.tmp.npz')
        np.savez(temp,**row)
        temp.replace(path)
    return n,i

def summarize(n,nsim):
    rows=[]
    for i in range(nsim):
        with np.load(TMP/f'{n}_{i}.npz') as f: rows.append(dict(f))
    data={k:np.stack([r[k] for r in rows]) for k in rows[0]}
    np.savez_compressed(OUT/f'ensemble_{n}_{nsim}.npz',**data)
    print('max relative mass error',abs(data['checks'][...,3]).max(),'max |q|',data['checks'][...,4].max())
    D=data['aux'][:,:,:,40:,3]
    d=(D[...,1]-D[...,2])
    c=d[:,0]-d[:,1]
    print('n',n,'mean paired contrast',c.mean(axis=0),'SE',c.std(axis=0,ddof=1)/np.sqrt(nsim),flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--workers',type=int,default=6)
    ap.add_argument('--n',type=int,nargs='+',default=list(SIZES))
    ap.add_argument('--draws',type=int,default=None)
    args=ap.parse_args()
    assert 1<=args.workers<=8
    TMP.mkdir(parents=True,exist_ok=True);OUT.mkdir(exist_ok=True)
    t=time.time()
    with mp.Pool(args.workers) as pool:
        for n in args.n:
            nsim=args.draws or SIZES[n]
            print(n,nsim,time.strftime('%F %T'),flush=True)
            for j,_ in enumerate(pool.imap_unordered(task,[(n,i) for i in range(nsim)])):
                if (j+1)%8==0 or j==0:
                    print(f'{n} {j+1}/{nsim} {time.time()-t:.1f}s',flush=True)
            summarize(n,nsim)

"""Additional two-height test, also in the ideal reflectionless model."""
from shells import np,ZC,M,TF,RAD,OUT,time,draw,contrast
from ensemble import field,read,probe_grid,TMP,mp,argparse
from analyze import compare,rms,se,tojson
import json
TMP=TMP.parent/'shell'
SIZES={256:128,1024:96,2048:64}
NREF={256:3,1024:2,2048:1}
DEN=40 # delta_x=1/(40 M)
def measure(q,dx,nx,nang):
    o=len(q)//2
    bins=[(o+j*nx//4,o+(j+1)*nx//4) for j in range(-8,8)]+[(o-nx//2,o+nx//2)]
    p=probe_grid(ZC,nang,RAD)
    v=read(q,dx,bins,p)
    fourth=np.array([np.trapezoid(abs(q[a:b+1])**4)/(b-a) for a,b in bins])
    return np.column_stack((v,fourth))

def record(n,i):
    seed=903732967+n*10000+i
    z,zet,y=draw(n,seed)
    L=n/M
    dx=1/(DEN*M);nx=DEN*n
    x=np.arange(-2*nx,2*nx+1)*dx
    val=[];audit=[];checks=[]
    for sign in (1,-1):
        for t in [0.,TF*L]:
            q,stats=field(z,zet,y[sign],t,x,stats=True)
            v=measure(q,dx,nx,64);val.append(v)
            if i<NREF[n]:
                xf=np.arange(-12*nx,12*nx+1)*(.5*dx)
                qf=field(z,zet,y[sign],t,xf,cutoff=54)
                relmass=np.trapezoid(abs(qf)**2)*dx*.5/(4*z.imag.sum())-1
                e=max(abs(qf[8*nx:16*nx+1:2]-q))
                w=measure(qf,.5*dx,2*nx,128)
                a=measure(q,dx,nx,128)
                audit.append(np.stack((a-v,w-a)))
                checks.append([relmass,e,max(abs(qf[0]),abs(qf[-1])),max(abs(qf)),*stats])
    res=dict(seed=seed,val=np.array(val).reshape(2,2,-1,6))
    if audit:res.update(scan=np.array(audit),errors=np.array(checks))
    return res

def job(item):
    n,i=item
    p=TMP/f'{n}_{i}.npz'
    if not p.exists():
        pp=p.with_suffix('.tmp.npz')
        np.savez(pp,**record(n,i));pp.replace(p)
    return p

def aggregate(n,s):
    rows=[]
    for i in range(s):
        with np.load(TMP/f'{n}_{i}.npz') as f:rows.append(dict(f))
    raw={k:np.stack([r[k] for r in rows if k in r]) for k in rows[0]}
    np.savez_compressed(OUT/f'shell_{n}.npz',**raw)
    with np.load(OUT/'shell_targets.npz') as f:
        tar=f['targets'][-1]
    y=raw['val']
    c=np.stack(contrast(y[...,-1,:]),axis=-1)
    pred=np.stack(contrast(tar[:,:,6:10].mean(axis=2)),axis=-1)
    dv=y[:,:,0,7:9,5].mean(axis=2)
    summary=dict(pairs=s,mean=c.mean(axis=0),se=se(c),target=pred,
                 fourth=dv.mean(axis=0),fourth_se=se(dv),fourth_difference_se=se(dv[:,0]-dv[:,1]),
                 maxcheck=np.max(abs(raw['errors']),axis=(0,1)),
                 audit_rms=np.sqrt(np.mean(np.square(raw['scan']),axis=(0,1,3))),
                 audit_max=np.max(abs(raw['scan']),axis=(0,1,3)))
    for j,name in enumerate(['launch','propagated','free']):
        x=y[:,:,min(j,1),:16,:];truth=tar[:,j]
        summary[name]=dict(total=compare(x[...,:2],truth[...,:2]),intensity=compare(x[...,2],truth[...,2]),
                           inner=compare(x[...,3:5],truth[...,3:5]))
    print(n,s,'mean',summary['mean'],'SE',summary['se'],'target',pred,
          'maxcheck',summary['maxcheck'],'fourth',summary['fourth'],summary['fourth_se'],flush=True)
    return summary

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--workers',type=int,default=1)
    ap.add_argument('--n',type=int,nargs='+',default=list(SIZES))
    args=ap.parse_args()
    assert 1<=args.workers<=8
    TMP.mkdir(exist_ok=True,parents=True)
    allstats={}
    with mp.Pool(args.workers) as pool:
        for n in args.n:
            s=SIZES[n]
            for j,path in enumerate(pool.imap_unordered(job,[(n,i) for i in range(s)])):
                if j%8==0:print(n,j+1,time.strftime('%T'),flush=True)
            allstats[n]=aggregate(n,s)
            with open(OUT/'shell.json','w') as f:json.dump(allstats,f,indent=1,default=tojson)

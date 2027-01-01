"""Finite balancing of rank thresholds. See balanced.md.
No waveforms are used in either pole selection or adjustment.
"""
from ensemble import np,OUT,mp,TMP,M,ZC,TF,field,read,probe_grid,time,argparse
from targets import MASS,predict,rho,Kbars,RADIUS,OUTER
from innovations import tensor_lagrange
from analyze import get_pred,pred_cells,ensemble,tojson,rms,compare,se
from scipy.stats import qmc
import json

EDGES=np.arange(-1.,1.01,.25)
TIMES=[0.,TF,.5*TF]  # final element deliberately left out of design
TMP=TMP.parent/'balanced'
SEED=262452100
PLAN={128:64,512:64,2048:32,4096:16}
STAGE=['launch','final','middle']
def template(nr,nt):
    def work(t):
        data=[]
        def capture(sign,e,z,w,s,K,u):
            if t==TF:data.append(np.clip(rho(u,s[:,None],sign)/MASS[s,None],0,1))
        ans=predict(EDGES,nr,nt,t=t,callback=capture)
        return ans,data
    y,l=work(TF)
    held,_=work(.5*TF)
    pred=np.stack((y[:,0],y[:,1],held[:,1]),axis=1)
    return pred,np.stack(l)
def prediction():
    a,b=template(8,24)
    p,u=template(14,48)
    np.savez_compressed(OUT/'balanced_pred.npz',coarse=a,p=p,u=u)
    print('Prediction convergence',abs(np.diff(p-a,axis=2)*4).max())
def prep(n,i,do_hold=True):
    rng=np.random.default_rng(SEED+n*10000+i)
    v=qmc.Sobol(3,scramble=True,seed=SEED+n*10000+i+100000000).random_base2(int(np.log2(n)))
    assert len(v)==n
    # Use first coordinate for patch with the conditional residual as a radial quantile.
    j=np.searchsorted(np.cumsum(MASS)/M,v[:,0])
    u=(M*v[:,0]-np.r_[0.,MASS.cumsum()][j])/MASS[j]
    z=ZC[j]+RADIUS*np.sqrt(1-(1-u)**(1/3))*np.exp(2j*np.pi*v[:,1])
    r=v[:,2].copy()
    zet=np.sqrt(rng.uniform(.25,4.,n))*np.exp(2j*np.pi*rng.random(n))
    with np.load(OUT/'balanced_pred.npz') as d:b=d['u']
    cuts=[]
    for sign,y in zip((1,-1),b):
        launch=rho(EDGES[None,:],j[:,None],sign)/MASS[j,None]
        downstream=tensor_lagrange(z,j,14,48,y)
        cuts.extend((launch,downstream))
    c=np.column_stack(cuts).clip(0.,1.)
    rel=(z-ZC[j])/RADIUS
    feats=np.stack((np.ones(n),rel.real,rel.imag),axis=1)
    v=r.copy()
    scores=[]
    for patch in range(3):
        idx=np.flatnonzero(j==patch)
        a=c[idx]
        h=feats[idx]
        ranks=v[idx]
        count=len(a)
        rank_bins=int(np.ceil(np.sqrt(n)))
        L=np.floor(rank_bins*ranks)/rank_bins
        R=L+1/rank_bins
        # Sorted changes are reusable through all sweeps.
        ops=[]
        for k,w in enumerate(a):
            ind=np.flatnonzero((L[k]<w)&(w<R[k]))
            o=ind[np.argsort(w[ind])]
            edges=np.r_[L[k],w[o],R[k]]
            ops.append((o,edges))
        hits=(ranks[:,None]<a)
        residual=h.T@(hits-a)
        score=[np.linalg.norm(residual)]
        for sweep in range(6):
            for k in rng.permutation(count):
                o,edges=ops[k]
                if not len(o):continue
                # hypothetical cost from moving a rank down, then through
                # each ordered threshold, with the current contribution removed.
                g=h[k]
                w=g@residual[:,o]-(g@g)*hits[k,o]
                delta=2*w+(g@g)
                cost=np.r_[0.,-np.cumsum(delta)]
                cost[edges[1:]-edges[:-1]<1e-13]=np.inf
                new=cost.argmin()
                old=np.searchsorted(edges[1:-1],ranks[k],side='right')
                if cost[new]+1e-9<cost[old]:
                    ranks[k]=rng.uniform(edges[new],edges[new+1])
                    t=(ranks[k]<a[k])
                    residual+=g[:,None]*(t.astype(float)-hits[k])
                    hits[k]=t
            score.append(np.linalg.norm(residual))
        assert np.max(abs(residual-h.T@((ranks[:,None]<a)-a)))<1.e-9
        assert max(np.diff(score))<1e-8
        v[idx]=ranks
        scores.append(score)
    assert max(abs(v-r))<=1/np.sqrt(n)
    return j,z,zet,np.stack((r,v)),np.array(scores)

def coords(n,j,z,r,sign):
    prob=MASS[j]*r
    a,b=np.full(n,-OUTER),np.full(n,OUTER)
    for _ in range(52):
        u=(a+b)/2
        cond=rho(u,j,sign)<prob
        a[cond],b[~cond]=u[cond],u[~cond]
    u=(a+b)/2
    y=u-np.sum(Kbars(z)*(rho(u[:,None],np.arange(3),sign)-MASS/2),axis=1)
    return y*n/M

def simulate(n,den,ng,c,inputs,keep=False):
    j,z,zet,ranks,scores=inputs
    dx=1/(den*M)
    x=np.arange(-n*den,n*den+1)*dx
    bins=[(i*n*den//4,(i+1)*n*den//4) for i in range(8)]
    bins+=[(0,n*den),(n*den,2*n*den)]
    grid=probe_grid(ZC,ng)
    vals=[];wave=[]
    for r in ranks:
        for sign in (1,-1):
            y=coords(n,j,z,r,sign)
            for t in TIMES:
                q=field(z,zet,y,t*n/M,x,cutoff=c)
                vals.append(read(q,dx,bins,grid))
                if keep:wave.append(q)
    if keep:
        np.savez_compressed(OUT/f'balanced_example_{n}.npz',z=z,zeta=zet,ranks=ranks,
                            x=x,fields=np.array(wave).reshape(2,2,3,-1))
    return np.array(vals).reshape(2,2,3,10,4)

def one(n,i,fine=False,save=False):
    t=time.perf_counter()
    data=prep(n,i)
    ts=time.perf_counter()-t
    ans=simulate(n,16,32,39,data,save)
    elapsed=time.perf_counter()-t
    z=data[1]
    out=dict(vals=ans,scores=data[-1],changed=np.count_nonzero(data[3][0]!=data[3][1]),
             time=np.array([ts,elapsed]),poles=z,ranks=data[3],zeta=data[2])
    if fine:
        out['fine']=simulate(n,28,96,46,data)
    if i%8==0 or fine:
        print(n,i,round(ts,3),round(elapsed,3),'refine' if fine else 'only',
            max([abs(out['fine']-ans).max()] if fine else [-1]),time.strftime('%T'),flush=True)
    return out

def task(item):
    n,i=item
    p=TMP/f'{n}_{i}.npz'
    if not p.exists():
        row=one(n,i,i<2,i==0 and n==512)
        t=p.with_suffix('.tmp.npz')
        np.savez(t,**row)
        t.replace(p)
    return p
def run(workers,sizes):
    TMP.mkdir(parents=True,exist_ok=True)
    with mp.Pool(workers) as pool:
        for n in sizes:
            data={}
            for p in pool.imap(task,[(n,i) for i in range(PLAN[n])]):
                with np.load(p) as f:
                    for k in f.files:
                        if k!='time':data.setdefault(k,[]).append(f[k])
            np.savez_compressed(OUT/f'balanced_{n}.npz',**data)
def contrast(x):
    y=x[...,0,3]-x[...,1,3]
    s=x[...,0,2]-x[...,1,0]
    return np.stack((y[...,0,:]-y[...,1,:],s[...,0,:]-s[...,1,:]),axis=-1)
def comparison(x,p):
    u=contrast(x[...,8:,:])
    a=contrast(p[...,8:,:])
    data=dict(pairs=len(x),prediction=a,mean=u.mean(axis=0),se=se(u),sd=u.std(axis=0,ddof=1),
              rms=np.sqrt(np.mean((u-a)**2,axis=0)),positive=(u>0).sum(axis=0))
    for k in range(x.shape[2]):
        y=x[:,:,k,:8,:]
        t=p[:,k,:8,:]
        data[STAGE[k]]=dict(counts=compare(y[...,:3],t[...,:3]),
                    intensity=compare(y[...,3],t[...,3]))
    return data
def report(sizes):
    with np.load(OUT/'balanced_pred.npz') as s:
        p=s['p']
        m=s['coarse']
    p=np.concatenate((np.diff(p,axis=2)*4,np.diff(p[:,:,::4,:],axis=2)),axis=2)[...,:4]
    out=dict(convergence=np.abs(np.diff(m,axis=2)[...,:4]*4-p[:,:,:8]).max(axis=(0,1,2)))
    for n in sizes:
        with np.load(OUT/f'balanced_{n}.npz') as s:
            q=s['vals']
            d=s['fine']-q[:len(s['fine'])]
            score=s['scores']
            f=s['changed']
        row=dict(sobol=comparison(q[:,0],p),adjusted=comparison(q[:,1],p),
                 movement=f.mean()/n,refinement_max=abs(d).max(axis=tuple(range(5))),
                 refinement_rms=np.sqrt(np.mean(d*d,axis=tuple(range(5)))),
                 norms=np.sqrt(np.mean(score*score,axis=(0,1))))
        v=ensemble(n)
        base=np.concatenate((v['main'][:,:,:2,12:20,:4],v['aux'][:,:,:2,41:43]),axis=3)
        row['iid']=comparison(base,p[:,:2])
        for a in ['sobol','adjusted','iid']:
            u=row[a]
            print(n,a,'mean',u['mean'][1],'se',u['se'][1],'SD',u['sd'][1],
                [[round(u[k][s]['draw_rmse'],6) for s in ('counts','intensity')]
                for k in STAGE if k in u])
        out[n]=row
    with open(OUT/'balanced_summary.json','w') as f:json.dump(out,f,default=tojson,indent=1,allow_nan=False)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('mode',choices=['test','prediction','run','report'])
    p.add_argument('--n',nargs='+',type=int,default=list(PLAN))
    p.add_argument('--workers',type=int,default=1)
    a=p.parse_args()
    if a.mode=='prediction':prediction()
    if a.mode=='run':run(a.workers,a.n)
    if a.mode=='test':
        for n in a.n:one(n,0)
    if a.mode=='report':report(a.n)


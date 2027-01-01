"""Use meter.py for field-only maps. Predictions and observations can be
run separately. Common random offsets within a trial, independent across trials.
"""
from ensemble import np, OUT, TMP, mp, get_seed, time, field, draw, M, TF, argparse
from targets import predict,rho
from meter import CENTER,phi,measure,random_shift,XI,ETA,grid,apply
from analyze import se,rms,tojson,compare,student
import json

TMP=TMP.parent/'maps'
CELLS=np.array([[-1.25,-.75],[-.25,.25],[.75,1.25]])
E=CELLS.ravel()
SIZES={512:64,2048:64}
REFINE={512:4,2048:2}
def theory(nr,nt):
    maps=[];data=[]
    def capture(sign,edges,z,w,s,K,u):
        # Integrate over radius and angle, and analytically in X via the CDF.
        V=phi(CENTER[...,None]-z)*w
        if not data:
            data.append(V@((s[:,None]==np.arange(3)).astype(float)))
        def one(U):
            a=rho(U,s[:,None],sign)
            return np.moveaxis(V@((a[:,1::2]-a[:,::2])/.5),-1,0)
        maps.append([one(edges[None,:]),one(u),one(edges[None,:]+4*z.real[:,None]*TF)])
    predict(E,nr,nt,split=True,callback=capture)
    return np.array(maps),data[0]

def predictions():
    t=[];a=[]
    for settings in [(6,24),(8,36),(10,48)]:
        h,g=theory(*settings);t.append(h);a.append(g)
        if len(t)>1:print('max changes',abs(t[-1]-t[-2]).max(),abs(a[-1]-a[-2]).max())
    np.savez_compressed(OUT/'maps_prediction.npz',theory=t,basis=a,xi=XI,eta=ETA,cells=CELLS)

def shift_seed(n,i):
    return 73125062+1000*n+i
def one(n,i):
    start=time.time()
    seed=get_seed(n,i)
    z,zet,y=draw(n,seed)
    L=n/M
    dense=(i<REFINE[n])
    den=48 if dense else 24
    dx=1/(M*den)
    inds=np.rint(CELLS*den*n).astype(int)
    width=int(n*den/2)
    x=np.concatenate([np.arange(a,b+1) for a,b in inds])*dx
    sh=random_shift(shift_seed(n,i))
    data={};sample={}
    for sn,name in [(1,'A'),(-1,'B')]:
        for stage,t in enumerate([0,TF*L]):
            q=field(z,zet,y[sn][0],t,x,cutoff=43).reshape(3,width+1)
            for j,c in enumerate(q):
                q0=c[::2] if dense else c
                dx0=dx*2 if dense else dx
                obs=measure(q0,dx0,sh)
                d=dict(observed=obs['density'],pot=obs['log_per_length'])
                if i==0 and n==2048 and j==1:
                    # Only q and dx reach the separate receiver program.
                    np.savez_compressed(OUT/f'window_{name}_{stage}.npz',q=q0,dx=dx0)
                    if name=='A' and stage==0:sample=obs
                if dense:
                    fine=measure(c,dx,sh)
                    # Use the same physical offset for nested grids modulo a step.
                    sh2=(2*sh+.5)%1-.5
                    ultra=measure(c,dx,sh2,2)
                    d.update(refine_x=fine['density'],refine_both=ultra['density'])
                for key,val in d.items():data.setdefault(key,[]).append(val)
    out={k:np.array(v).reshape((2,2,len(CELLS))+v[0].shape) for k,v in data.items()}
    out.update(seed=seed,offset=sh)
    if sample:np.savez_compressed(OUT/'meter_example.npz',**sample)
    if i==0:print(n,'first wall time',time.time()-start,flush=True)
    return out
def job(args):
    n,i=args
    p=TMP/f'{n}_{i}.npz'
    if not p.exists():
        d=one(n,i)
        temp=p.with_suffix('.tmp.npz')
        np.savez(temp,**d);temp.replace(p)
    return p
def collect(n):
    data={}
    for i in range(SIZES[n]):
        with np.load(TMP/f'{n}_{i}.npz') as f:
            for key,v in f.items():data.setdefault(key,[]).append(v)
    np.savez_compressed(OUT/f'maps_{n}.npz',**{k:np.stack(v) for k,v in data.items()})
def scores(obs,tar,basis):
    launch,actual,free=[tar[:,k] for k in range(3)]
    Q=np.linalg.qr(basis.reshape(-1,3))[0]
    def remove(d):
        a=d.reshape(-1,Q.shape[0])
        return (a-(a@Q)@Q.T).reshape(d.shape)
    def statistic(y,plus,minus):
        d=plus-minus
        coeff=np.sum(((y-minus)*d).reshape(len(y),-1),axis=1)/np.sum(d*d)
        h=student.ppf(.975,len(y)-1)*se(coeff)
        return dict(signal_rms=rms(d),mean=coeff.mean(),se=se(coeff),
                    ci95=[coeff.mean()-h,coeff.mean()+h],sd=coeff.std(ddof=1),
                    positive=np.sum(coeff>0),wins=np.sum(coeff>.5))
    y=obs[:,:,1]
    return dict(launch=compare(obs[:,:,0],launch),downstream=compare(y,actual),free=compare(y,free),
                projected=statistic(y,actual,free),
                shape=statistic(remove(y),remove(actual),np.zeros_like(free)),
                shape_free=statistic(remove(y),remove(actual),remove(free)),
                unchanged_shape_launch_rms=rms(remove(obs[:,:,0].mean(axis=0))),
                numerical_launch_rms=rms(remove(launch)),max_density=tar.max())
def report():
    with np.load(OUT/'maps_prediction.npz') as f:
        tar=f['theory'][-1];basis=f['basis'][-1]
        results=dict(target_change=np.max(abs(tar-f['theory'][-2])),shape_change=np.max(abs(basis-f['basis'][-2])))
    for n,ns in SIZES.items():
        with np.load(OUT/f'maps_{n}.npz') as f:
            m=f['observed'];assert len(m)==ns
            a=results[n]=scores(m,tar,basis)
            # The labels and positions are unavailable to this replay.
            if n==2048:
                peak=0.
                for j,name in enumerate('AB'):
                    for k in (0,1):
                        with np.load(OUT/f'window_{name}_{k}.npz') as w:
                            d=measure(w['q'],float(w['dx']),f['offset'][0])
                        peak=max(peak,np.max(abs(d['density']-m[0,j,k,1])))
                a['blind_replay_max']=peak
                assert peak<1e-6
            b1,b2=f['refine_x'],f['refine_both']
            a.update(n=ns,refined=len(b1),grid_x=compare(b1-m[:len(b1)],0.),grid_z=compare(b2-b1,0.),
                     avg_min=m.mean(axis=0).min(),single_min=m.min())
            print(n,a,flush=True)
    with open(OUT/'maps_summary.json','w') as f:json.dump(results,f,default=tojson,indent=1)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('action',choices=['prediction','bench','draw','report'])
    p.add_argument('--workers',type=int,default=2)
    p.add_argument('--n',type=int,nargs='+',default=list(SIZES))
    a=p.parse_args()
    TMP.mkdir(exist_ok=True,parents=True)
    if a.action=='prediction':predictions()
    elif a.action=='report':report()
    elif a.action=='bench':
        for n in a.n:
            for i in [0,5]:
                st=time.time();job((n,i));print(n,i,'seconds',time.time()-st,flush=True)
    else:
        assert 1<=a.workers<=8
        with mp.Pool(a.workers) as p:
            for n in a.n:
                for j,_ in enumerate(p.imap_unordered(job,[(n,i) for i in range(SIZES[n])])):
                    if j%8==0:print(n,j+1,time.strftime('%T'),flush=True)
                collect(n)


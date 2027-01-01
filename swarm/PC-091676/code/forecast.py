"""Experiment harness for the one-ended field-only forecast.
A: generate q from inputs. B: observe q with scan.py. C: compare the
saved measurements to an independent output receiver. The three stages
are separate so launch-only calculations are easy to audit.
"""
from scan import np,OUT,forecast,single,Path,time,json,argparse
from multiprocessing import Pool
TMP=OUT.parents[1]/'.tmp'/'scan'
N=512
# density, slow stride between cuts, spectral intervals per unit, rule per edge, pairs
GRIDS=dict(main=(16,1/16,16,6,64),quad=(16,1/16,16,12,12),
           space=(24,1/16,16,6,12),refine=(24,1/32,24,8,64))

def launch(i,d):
    from field import field
    from ensemble import draw,get_seed,M
    z,t,y=draw(N,get_seed(N,i))
    L=N/M;dx=L/(N*d);x=np.arange(-3*N*d,3*N*d+1)*dx
    q=np.stack([field(z,t,y[s][0],0,x,cutoff=50) for s in (1,-1)])
    return dict(q=q,dx=dx,L=L)

def simulate(params):
    key,i=params
    f=TMP/f'{key}_{i}.npz'
    if f.exists(): return
    d,b,u,n,_=GRIDS[key]
    start=time.time()
    record=launch(i,d)
    if i==0 and key=='main':
        np.savez_compressed(OUT/'scan_input.npz',**record)
    rows=[]
    for q in record['q']:
        a=forecast(q,record['dx'],record['L'],.5,b,u,n,verify=i==0)
        rows.append({k:a[k] for k in ('val','checks')})
    a={k:np.stack([r[k] for r in rows]) for k in rows[0]}
    tmp=f.with_suffix('.tmp.npz')
    np.savez_compressed(tmp,**a)
    tmp.replace(f)
    print(key,i,'seconds',round(time.time()-start,3),time.strftime('%T'),flush=True)

def assemble(key):
    vals=[];checks=[]
    for i in range(GRIDS[key][-1]):
        with np.load(TMP/f'{key}_{i}.npz') as f:
            vals.append(f['val']);checks.append(f['checks'])
    np.savez_compressed(OUT/f'forecast_{key}.npz',val=vals,checks=checks)
    if key=='main':
        single(OUT/'scan_input.npz',OUT/'scan_output.npz')
        with np.load(OUT/'scan_output.npz') as f:
            assert np.max(abs(vals[0]-f['val']))<1e-11

def contrasts(x):
    d=x[...,0,:,:,:]-x[...,1,:,:,:]
    return np.stack([d[...,0,3]-d[...,1,3],d[...,0,2]-d[...,1,0]],axis=-1)

def rms(x):return np.sqrt(np.mean(x*x,axis=0))
def summary(x):
    return dict(mean=x.mean(axis=0),se=x.std(axis=0,ddof=1)/np.sqrt(len(x)),rms=rms(x),
                max_abs=abs(x).max(axis=0))

def report():
    from analyze import bands,ensemble,get_pred,pred_cells,se,tojson
    # The output comes from the previously gathered numerical experiment.
    rx=contrasts(bands(ensemble(N),1.)[:,:,:2,1:3])
    lim=contrasts(pred_cells(get_pred()[1],1.,1.))[1]
    out=dict(continuum=lim)
    for key in GRIDS:
        with np.load(OUT/f'forecast_{key}.npz') as f:
            v=f['val'];checks=f['checks']
        n=len(v)
        pred=contrasts(v)
        x=pred[:,2]
        if key=='main': base=x
        measured=rx[:n,1]
        # Compare also to the independently certified exact readings if available.
        alt=None
        p=OUT/f'certified_{N}.json'
        if p.exists():
            trials=json.loads(p.read_text())
            if len(trials)>=n:
                assert all(trials[i]['i']==i for i in range(n))
                alt=contrasts(np.stack([z['charges'] for z in trials[:n]]))[:,1]
        def compare(x,y):
            d=x-y
            d0=y-lim
            # Linearization of RMS risk ratio with paired centering.
            ratio=rms(d)/rms(d0)
            influence=(d*d/(d*d).mean(axis=0)-d0*d0/(d0*d0).mean(axis=0))*ratio/2
            return dict(error=summary(d),ratio=ratio,ratio_se=se(influence),
                        closer=(abs(d)<abs(d0)).sum(axis=0),
                        corr=[np.corrcoef(a,b)[0,1] for a,b in zip(x.T,y.T)])
        block=dict(pairs=n,measured=summary(measured),predicted=summary(x),
                   launch_error=summary(pred[:,0]-rx[:n,0]),
                   continuum_error=summary(lim-measured),
                   free=compare(pred[:,1],measured),kinetic=compare(x,measured),
                   certified_midpoints=compare(x,alt) if alt is not None else None,
                   resolution_difference=summary(x-base[:n]),
                   first=dict(scan=pred[0],measured=rx[0]),
                   checks_max=checks.max(axis=(0,1)),checks_min=checks.min(axis=(0,1)),
                   intensity_budget_error=summary((checks[...,4:6]-checks[...,3:4]).reshape(-1,2)))
        out[key]=block
        print(key,n,'kinetic',block['kinetic'],'resolution',block['resolution_difference'])
    with open(OUT/'forecast.json','w') as f:json.dump(out,f,indent=1,default=tojson,allow_nan=False)

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('task',choices=('run','report','test'))
    ap.add_argument('--workers',type=int,default=1)
    ap.add_argument('--keys',nargs='+',default=list(GRIDS))
    a=ap.parse_args()
    if a.task=='report':report()
    if a.task in ('run','test'):
        assert 1<=a.workers<=8
        TMP.mkdir(parents=True,exist_ok=True)
        if a.task=='test':
            for key in a.keys:simulate((key,0))
        else:
            with Pool(a.workers) as pool:
                for key in a.keys:
                    list(pool.imap_unordered(simulate,[(key,i) for i in range(GRIDS[key][-1])]))
                    assemble(key)


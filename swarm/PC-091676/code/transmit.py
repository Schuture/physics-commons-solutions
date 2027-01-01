"""Independent NLS propagation and launch errors. No inverse-scattering input
to time stepping. The stepper evolves a finite waveform repeated with guards.
"""
from ensemble import (os,np,mp,argparse,Path,OUT,TMP,get_seed,draw,field,TF,M,
                      ZC,probe_grid,read,circles,time)
from propagate import evolve
TMP=TMP.parent/'tx'
CASES={'ideal':(0,0),'K6':(6,0),'K10':(10,0),'K14':(14,0),
       'K14p01':(14,.01),'K14p05':(14,.05)}
DEF=tuple(CASES)
# The finite physical launch has no input data off this grid within the test model.
def bandlimit(q,dx,k,noise,seed):
    if not k: return q.copy()
    spec=np.fft.fft(q)
    kk=2*np.pi*np.fft.fftfreq(len(q),dx)
    spec[abs(kk)>k]=0
    if noise:
        # Independent circular complex Gaussian amplitudes conditional on
        # the prescribed noise power. The same draw is used at both resolutions.
        ids=np.where(abs(kk)<=k)[0]
        ids=ids[np.argsort(kk[ids])]
        rng=np.random.default_rng(seed)
        v=rng.normal(size=len(ids))+1j*rng.normal(size=len(ids))
        spec[ids]+=v*(noise*np.linalg.norm(spec)/np.linalg.norm(v))
    return np.fft.ifft(spec)

def input_pair(n,i,sign,density,period):
    seed=get_seed(n,i)
    z,zeta,y=draw(n,seed)
    nx=n*density
    dx=1/(M*density)
    x=np.arange(-period*nx//2,period*nx//2)*dx
    t=TF*n/M
    q0=field(z,zeta,y[sign][0],0,x)
    exact=field(z,zeta,y[sign][0],t,x)
    return dx,t,q0,exact,seed

def obs(q,dx,nx):
    # 16 quarters, 4 unit windows, 1 full period
    p=probe_grid(ZC,64)
    f=np.r_[q,q[0]]
    o=len(q)//2
    return read(f,dx,[(o+k*nx//4,o+(k+1)*nx//4) for k in range(-8,8)]+
                [(o+k*nx,o+(k+1)*nx) for k in range(-2,2)]+[(0,len(q))],p)

def path_for(job,legacy=False):
    _,_,sign,name,*_=job
    fresh=(CASES[name][1] and sign==-1 and not legacy)
    return TMP/(('independent_' if fresh else '')+'_'.join(map(str,job))+'.npz')

def compute(job,legacy=False):
    n,i,sign,name,density,divisor,order,period=job
    path=path_for(job,legacy)
    if path.exists():return str(path)
    k,noise=CASES[name]
    dx,t,q0,exact,seed=input_pair(n,i,sign,density,period)
    # Separate the two noise streams, including across trial indices.
    noise_seed=seed+20261227+sign+(1000000000 if sign==-1 and not legacy else 0)
    q=bandlimit(q0,dx,k,noise,noise_seed)
    qf=evolve(q,dx,t,divisor*n,order=order)
    ref=np.array([obs(q0,dx,density*n),obs(exact,dx,density*n)])
    val=np.array([obs(q,dx,density*n),obs(qf,dx,density*n)])
    qnorm=np.linalg.norm(q0)
    checks=np.array([np.linalg.norm(q-q0)/qnorm,np.linalg.norm(qf-exact)/qnorm,
                     np.linalg.norm(qf)/np.linalg.norm(q)-1,
                     np.max(abs(q)),np.max(abs(qf)),np.max(abs(exact))])
    temp=path.with_suffix('.tmp.npz')
    np.savez(temp,seed=seed,ref=ref,val=val,checks=checks)
    temp.replace(path)
    return str(path)

def export_sample(n=128,i=0):
    # Single explicit launch pair. Record both exactly evaluated (to numerical
    # precision) samples and a band-limited grid at about 3.6 samples per cycle.
    z,zet,y=draw(n,get_seed(n,i))
    data=dict(poles=z,zet=zet,L=n/M,seed=get_seed(n,i))
    for sign,name in [(1,'A'),(-1,'B')]:
        dx,t,q0,exact,seed=input_pair(n,i,sign,24,8)
        data.update(t=t,dx=dx,x0=-4*n/M,dx_IQ=3*dx,cutoff=14.)
        data['q0_'+name]=q0
        data['qT_'+name]=exact
        data['IQ_'+name]=bandlimit(q0,dx,14.,0,seed)[::3]
        data['dressing_positions_'+name]=y[sign][0]
    np.savez_compressed(OUT/'launch_pair.npz',**data)

def aggregate(jobs,cases,group,legacy=False):
    dct={}
    for job in jobs:
        fn=path_for(job,legacy)
        if not fn.exists():raise FileNotFoundError(fn)
        with np.load(fn) as data:
            for k in data.files: dct.setdefault(k,[]).append(data[k])
    data={k:np.array(v).reshape((-1,len(cases),2)+v[0].shape) for k,v in dct.items()}
    prefix='tx_legacy' if legacy else 'tx'
    np.savez_compressed(OUT/f'{prefix}_{group}.npz',cases=cases,**data)
    def contrast(a):
        D=a[...,17,3]-a[...,18,3]
        return D[:,:,0]-D[:,:,1]
    delta=contrast(data['val'])[:,:,1]
    ref=contrast(data['ref'])[:,:,1]
    def se(x):return x.std(axis=0,ddof=1)/np.sqrt(len(x))
    print(group,cases,'pairs',len(delta),'mean',delta.mean(axis=0),'SE',se(delta),
          'mean change',(delta-ref).mean(axis=0),'SE change',se(delta-ref),flush=True)
    print('max checks',np.max(abs(data['checks']),axis=(0,2)),flush=True)
    return data

SUITES={
    # n, paired draws, cases, grid points per n per unit X, time steps per n,
    # time order, macroscopic period.
    'main':(128,32,DEF,16,512,4,8),
    'fine':(128,6,('ideal','K6','K14p01'),20,1024,4,8),
    'time':(128,6,('ideal','K6','K14p01'),16,1024,4,8),
    'strang':(128,6,('ideal',),16,512,2,8),
    'guard':(128,6,('ideal','K6','K14p01'),16,512,4,16),
    'large':(256,12,('ideal','K14p01'),16,512,4,8),
}
if __name__=='__main__':
    from functools import partial
    ap=argparse.ArgumentParser()
    ap.add_argument('--legacy',action='store_true',help='Reproduce preliminary shared B noise, no independent SE for noisy cases')
    ap.add_argument('--workers',type=int,default=6)
    ap.add_argument('--suites',nargs='+',default=list(SUITES))
    ap.add_argument('--draws',type=int,default=None)
    ap.add_argument('--sample',action='store_true')
    args=ap.parse_args()
    assert 1<=args.workers<=8
    TMP.mkdir(parents=True,exist_ok=True);OUT.mkdir(exist_ok=True)
    if args.sample:export_sample()
    t0=time.time()
    with mp.Pool(args.workers) as pool:
        for group in args.suites:
            n,s,cases,density,divisor,order,period=SUITES[group]
            s=args.draws or s
            jobs=[(n,i,sign,name,density,divisor,order,period) for i in range(s)
                  for name in cases for sign in (1,-1)]
            print(group,n,len(jobs),time.strftime('%F %T'),flush=True)
            for j,p in enumerate(pool.imap_unordered(partial(compute,legacy=args.legacy),jobs,chunksize=1)):
                if (j+1)%4==0 or j==0:
                    print(f'{group} {j+1}/{len(jobs)} {time.time()-t0:.1f}s',flush=True)
            aggregate(jobs,cases,group if not args.draws else f'{group}_{s}',args.legacy)

"""Four phase-locked, band-limited IQ tributaries. Synthetic device model.
Each quadrature is quantized after splitting in frequency. No time-stepped
result or observable enters the transmitter settings. All cases uncalibrated
except an assumed flat linear response and programmed per-tributary gain."""
from transmit import (np,evolve,obs,bandlimit,input_pair,OUT,TMP,mp,argparse,
                      get_seed,draw,time,TF,M)
from analyze import rms,contrasts,se,tojson,compare,pred_cells,get_pred
from optics import results,diff,stats,format_summary
import json
TMP=TMP.parent/'stitch'
N=128
L=N/M
PERIOD=8*L
T=TF*L
KM=1470.
TAU=np.sqrt(22*KM/(2*T))
PS=22/(1.3*TAU**2)
NDAC=1920
CARRIERS=np.arange(-1920,1921,1280)
HALF=680
LAST=1920+680
K=2*np.pi*LAST/PERIOD
BINS=np.arange(-HALF,HALF+1)
FREQUENCY=1000/(TAU*PERIOD) # GHz
LEVELS=127
CASES=['quantized','noisy','phase']
GRIDS={'main':(16,512,32,CASES),'fine':(20,1024,4,['noisy'])}

def constants():
    return dict(n=N,L=L,t=T,km=KM,time_unit_ps=TAU,power_unit_W=PS,
        Tperiod_ns=.001*TAU*PERIOD,k=K,width_GHz=2*LAST*FREQUENCY,
        half_GHz=HALF*FREQUENCY,overlap_GHz=80*FREQUENCY,centers_GHz=CARRIERS*FREQUENCY,
        rate_GSa_s=NDAC*FREQUENCY,levels=2*LEVELS+1)

def split(q):
    """Triangular overlap taper at inner edges. f=0 at array's first sample."""
    j=CARRIERS[:,None]+BINS
    d=np.clip((HALF-abs(BINS))/80,0.,1.)+np.zeros_like(j)
    d[0,BINS<0]=1;d[-1,BINS>0]=1
    weights=np.zeros(len(q))
    np.add.at(weights,j,d)
    assert np.all(abs(weights[np.arange(-LAST,LAST+1)]-1.)<1e-13)
    v=np.zeros((4,NDAC),complex)
    v[:,BINS]=np.fft.fft(q)[j]*d*(NDAC/len(q))
    return np.fft.ifft(v,axis=-1)

def design(q):
    u=split(q)
    gains=abs(u).max(axis=1)
    a=u*(LEVELS/gains[:,None])
    return gains,np.rint(a.real).astype(np.int8),np.rint(a.imag).astype(np.int8)

def combine(u,m,phase,delay_ps):
    j=CARRIERS[:,None]+BINS
    S=np.fft.fft(u,axis=1)[:,BINS]*(m/NDAC)
    # Delay is a relative envelope delay, after phase correction at each carrier.
    S*=np.exp(1j*(phase[:,None]-2*np.pi*.001*FREQUENCY*delay_ps[:,None]*BINS))
    out=np.zeros(m,complex)
    np.add.at(out,j,S)
    return np.fft.ifft(out)

def launch(codes,m,name,trial,sign):
    gains,I,Q=codes
    u=(I+1j*Q)*(gains[:,None]/LEVELS)
    phase=np.zeros(4);delay=np.zeros(4)
    k=662009371+16*trial+(0 if sign==1 else 6)
    if name=='phase':phase=np.array([1,-1,1,-1])*.1
    if name=='noisy':
        rng=np.random.default_rng(k)
        phase=rng.normal(size=4)*.02
        delay=rng.normal(size=4)*.25
    q=combine(u,m,phase,delay)
    if name=='noisy':q=add_noise(q,k+1,.1)
    return q,phase,delay

def add_noise(q,seed,amplitude):
    # Also applies the receiver cutoff when called on the propagated field.
    rng=np.random.default_rng(seed)
    f=np.fft.fft(q);j=np.arange(-LAST,LAST+1)
    a=rng.normal(size=len(j))+1j*rng.normal(size=len(j))
    v=np.zeros_like(f)
    v[j]=f[j]+a*(amplitude*np.linalg.norm(f[j])/np.linalg.norm(a))
    return np.fft.ifft(v)

def record(key,i,sign,name,dry=False):
    den,steps,_,cases=GRIDS[key]
    dx,t,q0,exact,seed=input_pair(N,i,sign,den,8)
    qbase=input_pair(N,i,sign,16,8)[2] if den!=16 else q0
    codes=design(qbase)
    q,phase,delay=launch(codes,len(q0),name,i,sign)
    norm=np.linalg.norm(q0)
    if dry:
        ideal=combine(split(q0),len(q0),np.zeros(4),np.zeros(4))
        ref=np.zeros_like(q0)
        f=np.fft.fft(q0)
        keep=np.arange(-LAST,LAST+1)
        ref[keep]=f[keep]
        assert max(abs(np.fft.ifft(ref)-ideal))<1.e-11
        return q,codes,[np.linalg.norm(q-q0)/norm,np.linalg.norm(q-ideal)/norm,
                        np.linalg.norm(ideal-q0)/norm,abs(q).max(),abs(q0).max()]
    qf=evolve(q,dx,t,steps*N,4)
    ref=np.array([obs(q0,dx,den*N),obs(exact,dx,den*N)])
    val=np.array([obs(q,dx,den*N),obs(qf,dx,den*N)])
    k=662009371+16*i+(0 if sign==1 else 6)
    rx=np.array([obs(add_noise(q,k+2,.05),dx,den*N),obs(add_noise(qf,k+3,.05),dx,den*N)])
    checks=np.array([np.linalg.norm(q-q0)/norm,np.linalg.norm(qf-exact)/norm,
                     np.linalg.norm(qf)/np.linalg.norm(q)-1,
                     np.max(abs(q)),np.max(abs(qf)),np.max(abs(exact)),
                     np.mean(abs(q)**2),np.mean(abs(qf)**2)])
    if key=='main' and i==0:
        np.savez_compressed(OUT/f'stitch_{"A" if sign==1 else "B"}_{name}.npz',
                        gains=codes[0],I_code=codes[1],Q_code=codes[2],phase=phase,delay_ps=delay,
                        seed=seed,input=q,output=qf,x0=-4*L,dx=dx,carriers=CARRIERS,
                        bins=BINS,**constants())
    return dict(seed=seed,ref=ref,val=val,rx=rx,checks=checks,phase=phase,delay_ps=delay,gains=codes[0])

def job(item):
    key,i,sign,name=item
    path=TMP/f'{key}_{i}_{sign}_{name}.npz'
    if not path.exists():
        d=record(*item)
        temp=path.with_suffix('.tmp.npz')
        np.savez(temp,**d);temp.replace(path)
    return path
def items(key):
    _,_,s,cases=GRIDS[key]
    return [(key,i,sign,name) for i in range(s) for name in cases for sign in (1,-1)]
def collect(key):
    vals={}
    _,_,s,cases=GRIDS[key]
    for kk,i,sign,name in items(key):
        path=TMP/f'{key}_{i}_{sign}_{name}.npz'
        with np.load(path) as f:
            for k,v in f.items():vals.setdefault(k,[]).append(v)
    out={k:np.array(v).reshape((s,len(cases),2)+v[0].shape) for k,v in vals.items()}
    np.savez_compressed(OUT/f'stitch_{key}.npz',cases=cases,**out)
def report():
    _,pred,_=get_pred()
    out=dict(inputs=constants())
    for key in GRIDS:
        with np.load(OUT/f'stitch_{key}.npz') as f:d=dict(f)
        r=out[key]=dict(pairs=len(d['val']))
        r['reference']=results(d['ref'][:,0],d['ref'][:,0],pred,N,8)
        format_summary(key+'_dressed',r['reference'])
        for j,name in enumerate(d['cases']):
            for kind in ['val','rx']:
                label=name+('_received' if kind=='rx' else '')
                v=d[kind][:,j]
                a=r[label]=results(v,d['ref'][:,j],pred,N,8)
                a['checks']=stats(d['checks'][:,j])
                a['phase']=stats(d['phase'][:,j])
                a['delay_ps']=stats(d['delay_ps'][:,j])
                a['gains']=stats(d['gains'][:,j])
                if kind=='rx':a['receiver_effect']=diff(v,d['val'][:,j])
                if key=='fine':
                    w=baseline[kind][:len(v),list(baseline['cases']).index(name)]
                    a['grid_effect']=diff(v,w)
                format_summary(key+'_'+label,a)
        if key=='main':baseline=d
    with open(OUT/'stitch_summary.json','w') as f:json.dump(out,f,indent=1,default=tojson)
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--keys',nargs='+',default=list(GRIDS))
    ap.add_argument('--workers',type=int,default=4)
    ap.add_argument('--test',action='store_true')
    ap.add_argument('--report',action='store_true')
    args=ap.parse_args();assert 1<=args.workers<=8
    if args.test:
        print(constants())
        for name in CASES:
            a,c,x=record('main',0,1,name,True)
            b,d,y=record('fine',0,1,name,True)
            for u,v in zip(c,d):assert np.array_equal(u,v)
            print(name,x,y,max(abs(a[::4]-b[::5])))
    elif args.report:report()
    else:
        TMP.mkdir(exist_ok=True,parents=True)
        with mp.Pool(args.workers) as pool:
            for key in args.keys:
                for j,p in enumerate(pool.imap_unordered(job,items(key))):
                    if j%4==0:print(key,j+1,time.strftime('%T'),flush=True)
                collect(key)
        if set(args.keys)==set(GRIDS):report()

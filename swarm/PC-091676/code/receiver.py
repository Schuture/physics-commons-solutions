"""Independent readout perturbations, applied immediately before measurement.
Here propagation is exact and only the receiver filters/adds noise.
"""
from transmit import (np,OUT,TMP,ZC,probe_grid,read,time,get_seed,bandlimit,draw,field,
                       TF,M,mp,argparse,CASES)
from analyze import rms,tojson,se,contrasts
import json
SCHEDULE={128:48,512:32,2048:12}
OPTIONS=list(CASES)+['K14p01_adc']
TMP=TMP.parent/'receiver_independent'

def record(n,i):
    z,zet,y=draw(n,get_seed(n,i))
    dx=1/(24*M);nx=24*n
    x=np.arange(-4*nx,4*nx)*dx
    bins=[(j*nx//4,(j+1)*nx//4) for j in range(8,24)]+[(j*nx,(j+1)*nx) for j in range(2,6)]
    probe=probe_grid(ZC,48)
    obs=[];checks=[]
    for sign in [1,-1]:
        for stage in [0,1]:
            seed=get_seed(n,i)+59341+stage*201+sign+(1000000000 if sign==-1 else 0)
            q=field(z,zet,y[sign][0],stage*TF*n/M,x)
            for name in OPTIONS:
                k,noise=CASES[name.split('_')[0]]
                r=bandlimit(q,dx,k,noise,seed)
                if name.endswith('_adc'):
                    # Sample at 1/3 of the fine grid, quantize signed I,Q into
                    # 511 equally spaced levels with gain set by the peak envelope.
                    sample=r[::3].copy()
                    scale=np.max(abs(sample))/255.
                    sample=scale*(np.rint(sample.real/scale)+1j*np.rint(sample.imag/scale))
                    spec=np.fft.fft(sample)
                    spec[abs(2*np.pi*np.fft.fftfreq(len(sample),dx*3))>k]=0
                    j=len(spec)//2
                    r=3*np.fft.ifft(np.r_[spec[:j],np.zeros(len(q)-len(spec)),spec[j:]])
                obs.append(read(r,dx,bins,probe))
                checks.append(np.linalg.norm(r-q)/np.linalg.norm(q))
    return dict(measure=np.array(obs).reshape(2,2,len(OPTIONS),-1,4),
                relative_l2=np.array(checks).reshape(2,2,-1),seed=get_seed(n,i))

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
    raw={k:np.stack([r[k] for r in rows]) for k in rows[0]}
    np.savez_compressed(OUT/f'receive_{n}.npz',options=OPTIONS,**raw)
    summary={}
    for j,k in enumerate(OPTIONS):
        v=raw['measure'][:,:,:,j]
        e=v-raw['measure'][:,:,:,0]
        d=contrasts(v[...,16:,:])
        de=contrasts(e[...,16:,:])
        L=raw['relative_l2'][...,j]
        summary[k]=dict(mean=d.mean(axis=0),se=se(d),shift=de.mean(axis=0),shift_se=se(de),
                        mean_band_drift=rms(e[...,:16,:3].mean(axis=0)),draw_band_drift=rms(e[...,:16,:3]),
                        mean_intensity_drift=rms(e[...,:16,3].mean(axis=0)),draw_intensity_drift=rms(e[...,:16,3]),
                        mean_norm_error=L.mean(),max_norm_error=L.max())
        print(n,k,'norm',L.mean(),'change in two contrasts',de.mean(axis=0)[1],'SE',se(de)[1],flush=True)
    return summary

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--workers',type=int,default=1);args=ap.parse_args()
    assert 1<=args.workers<=8
    TMP.mkdir(exist_ok=True,parents=True)
    allstats={}
    with mp.Pool(args.workers) as pool:
        for n,s in SCHEDULE.items():
            for j,path in enumerate(pool.imap_unordered(job,[(n,i) for i in range(s)])):
                if j%4==0:print(n,j+1,time.strftime('%T'),flush=True)
            allstats[n]=aggregate(n,s)
            with open(OUT/'receiver.json','w') as f:json.dump(allstats,f,indent=1,default=tojson)

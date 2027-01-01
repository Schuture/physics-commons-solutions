"""Bandwidth-constrained isospectral launch. See optics.md.
Only the transmitted q and its spacing are used by the NLS stepper and
synthetic receiver. This is an illustrative device simulation.
"""
from pilot import (OUT,TMP,get_seed,draw,np,M,TF,PERIOD,N,TAU,L,T,K,KR,KM,PS,
                   NDAC,transfer,codes,launch,evolve,obs,perturb,bandwidth,
                   time,mp,argparse,json)
from ensemble import field
from bandgrad import optimize,grid,MAX_DELTA
from analyze import tojson,get_pred,se,contrasts
from optics import results,diff,stats,with_uncertainty,format_summary,con
TMP=TMP.parent/'device'
GRIDS={'main':(16,512,128),'fine':(24,1024,8)}
LOSSES=(0.,.02,.08)
RATE=1000/(PERIOD*TAU)  # GHz per mode
IF=int(np.rint(41.5/RATE))
RF=int(np.floor(65/RATE))
BASE=int(np.floor(20/RATE))
DIRECT=int(np.floor(32/RATE))
CLOCK=1280
assert IF>BASE and IF+BASE<=RF and 2*RF<CLOCK

def constants():
    return dict(period_ns=1/RATE,IF_GHz=IF*RATE,bandwidth_RF_GHz=RF*RATE,
                direct_GHz=DIRECT*RATE,baseband_GHz=BASE*RATE,clock_GSa_s=RATE*CLOCK,
                log_budget=MAX_DELTA,loss=LOSSES,t=T,tau_ps=TAU,km=KM,power_W=PS,band=K)
def iq_analog(q):
    v=transfer(q,NDAC)
    gain=abs(v).max()
    a,b=codes(v.real,gain),codes(v.imag,gain)
    d=launch((gain,a,b),None,q,'IQ',0)
    return d,gain,a,b

def loss_evolution(q,dx,t,steps,loss,segments):
    """Uniform early power attenuation over the first .5 in t, approximated
    by identical losses centered on equal subsegments. No rescaling at output.
    """
    if loss==0.:return evolve(q,dx,t,steps,4)
    d=.5/segments
    h=int(np.ceil(steps/t*d/2))
    value=evolve(q,dx,d/2,h,4)
    for j in range(segments):
        value*=(1-loss)**(.5/segments)
        if j+1<segments:value=evolve(value,dx,d,2*h,4)
    rem=t-(segments-.5)*d
    return evolve(value,dx,rem,int(np.ceil(steps/t*rem)),4)

def photodiode(w,k,seed,noise=.01,bits=9):
    # Ideal rectangular RF filter precedes real sampling. Noise is real
    # Gaussian restricted to the same band, scaled per trace in RMS.
    m=len(w)
    assert 2*k<min(m,CLOCK)
    j=np.arange(-k,k+1)
    a=np.zeros(CLOCK,dtype='D')
    a[j]=np.fft.fft(w)[j]*(CLOCK/m)
    if noise:
        r=np.fft.fft(np.random.default_rng(seed).normal(size=CLOCK))[j]
        a[j]+=r*(noise*np.linalg.norm(a[j])/np.linalg.norm(r))
    raw=np.fft.ifft(a).real
    if bits:
        unit=max(abs(raw))/(2**(bits-1)-1)
        raw=np.rint(raw/unit)*unit
    return raw

def measured(q,dx,seed,full=False,balanced=False,noise=.01,bits=9):
    m=len(q);nx=m//8
    # Beat about an exact Fourier bin of the period after LO frequency lock.
    ramp=np.exp(2j*np.pi*IF*np.arange(m)/m)
    p=abs(q)**2
    beat=2*(ramp*q).real
    lo=5*np.sqrt(p.mean())
    dr=photodiode(p,DIRECT,seed+1,noise,bits)
    # Single photodiode with the known oscillator DC removed before sampling,
    # leaving the signal's own intensity term. A balanced option cancels it.
    rf=photodiode(beat if balanced else beat+p/lo,RF,seed,noise,bits)
    j=np.arange(-BASE,BASE+1)
    y=np.zeros(m,complex);y[j]=np.fft.fft(rf)[IF+j]*(m/CLOCK)
    rx=np.fft.ifft(y)
    d=np.zeros(m,complex)
    j=np.arange(-DIRECT,DIRECT+1)
    d[j]=np.fft.fft(dr)[j]*(m/CLOCK)
    intensity=np.fft.ifft(d).real
    if full:return rx,intensity,rf,dr
    # Direct intensity mean on each unit cell
    v=obs(rx,dx,nx)
    I=[np.trapezoid(intensity[inx:inx+nx+1])/nx for inx in range(2*nx,6*nx,nx)]
    return v,I,np.linalg.norm(rx-q)/np.linalg.norm(q)
def measurement_test():
    m=16*8*N
    t=np.arange(m)/m
    q=np.exp(2j*np.pi*12*t)+.4+.7j*np.exp(-2j*np.pi*5*t)
    for bal in (True,False):
        x,I,_,_=measured(q,PERIOD/m,0,True,bal,0.,0)
        assert max(abs(x-q))<1e-11 and max(abs(I-abs(q)**2))<1e-11

def record(group,i,sign):
    den,step,_=GRIDS[group]
    seed=get_seed(N,i)
    z,zet,data=draw(N,seed)
    y=data[sign][0]
    noise_seed=152155299+100*i+(0 if sign==1 else 50)
    # Optimize independently for each arm with no access to launch labels
    # of the other, the readout or time evolution.
    phi,diag0,changes0=optimize(z,zet,y,K,0.)
    alt,diag,changes=optimize(z,zet,y,K)
    dx=1/(M*den)
    x=grid(N,den)
    d=dict(seed=seed,changes=changes,changes_phi=changes0,diag=diag,diag_phi=diag0)
    def launch_read(v):
        q0=field(z,v,y,0.,x)
        qend=field(z,v,y,T,x)
        lp=transfer(q0,len(q0))
        err=np.linalg.norm(q0-lp)/np.linalg.norm(q0)
        return q0,qend,err,np.array([obs(q0,dx,N*den),obs(qend,dx,N*den)])
    d['tail']=[];d['ref']=[]
    for e in [zet,phi,alt]:
        q0,exact,err,v=launch_read(e)
        d['tail'].append(err);d['ref'].append(v)
    fixed=field(z,alt,y,0.,grid(N,16)) if den!=16 else q0
    command,gain,ci,cq=iq_analog(fixed)
    q=launch((gain,ci,cq),None,q0,'IQ',0)
    if den==16:assert max(abs(q-command))<1.e-12
    q=perturb(q,noise_seed,.01)
    d.update(i_code=ci,q_code=cq,gain=gain)
    norm=np.linalg.norm(q0)
    vals=[];rx=[];direct=[];checks=[]
    at0=obs(q,dx,N*den)
    a,I0,aerr=measured(q,dx,noise_seed+4)
    for lidx,loss in enumerate(LOSSES):
        qf=loss_evolution(q,dx,T,step*N,loss,10 if group=='main' else 20)
        b,It,berr=measured(qf,dx,noise_seed+8)
        vals.append([at0,obs(qf,dx,N*den)])
        rx.append([a,b]);direct.append([I0,It])
        checks.append([np.linalg.norm(q-q0)/norm,np.linalg.norm(qf-exact)/norm,
               np.linalg.norm(qf)**2/np.linalg.norm(q)**2-(1-loss),
               aerr,berr,max(abs(q)),max(abs(qf)),*bandwidth(q),*bandwidth(qf)])
        if i==0 and lidx==0 and group=='main':
            r0,I0s,rf0,d0=measured(q,dx,noise_seed+4,True)
            rt,Its,rft,dt=measured(qf,dx,noise_seed+8,True)
            np.savez_compressed(OUT/f'device_{"A" if sign==1 else "B"}.npz',q0=q0,qT=exact,
               input=q,output=qf,r0=r0,rt=rt,intensity0=I0s,intensityT=Its,
               beat0=rf0,beatT=rft,diode0=d0,diodeT=dt,noise_seed=noise_seed,
               z=z,base_zet=zet,programmed_zet=alt,positions=y,gain=gain,i_code=ci,q_code=cq,
               dx=dx,x0=x[0],**constants())
    d.update(val=vals,rx=rx,direct=direct,checks=checks)
    return d
def job(key):
    group,i,s=key
    p=TMP/f'{group}_{i}_{s}.npz'
    if not p.exists():
        temp=p.with_suffix('.tmp.npz')
        np.savez(temp,**record(*key));temp.replace(p)
    return p
def tasks(group):
    return [(group,i,s) for i in range(GRIDS[group][-1]) for s in [1,-1]]
def aggregate(group):
    rows=[]
    for k in tasks(group):
        with np.load(job(k)) as f:rows.append(dict(f))
    v={k:np.stack([r[k] for r in rows]) for k in rows[0]}
    np.savez_compressed(OUT/f'device_{group}.npz',**{k:w.reshape((-1,2)+w.shape[1:]) for k,w in v.items()})
def direct(I):
    d=I[...,1]-I[...,2]
    return d[:,0]-d[:,1]

def report():
    _,pred,_=get_pred()
    out=dict(constants=constants())
    for group in GRIDS:
        with np.load(OUT/f'device_{group}.npz') as f:v=dict(f)
        st=out[group]=dict(draws=len(v['ref']),tail=stats(v['tail']),
            diag=stats(v['diag']),diag_phi=stats(v['diag_phi']))
        if group=='fine':
            for k in ['i_code','q_code','changes','changes_phi']:
                assert np.allclose(v[k],base[k][:len(v[k])],rtol=0.,atol=1e-11)
        for j,name in enumerate(['original','phase','programmed']):
            y=v['ref'][:,:,j]
            r=st[name]=results(y,v['ref'][:,:,0],pred,N,8)
            format_summary(group+'_'+name,r)
        for j,loss in enumerate(LOSSES):
            name=f'loss_{int(round(loss*100))}'
            for k in ['val','rx']:
                u=v[k][:,:,j]
                idx=name+'_'+k
                r=st[idx]=results(u,v['ref'][:,:,2],pred,N,8)
                format_summary(group+'_'+idx,r)
                r['checks']=stats(v['checks'][:,:,j])
                r['vs_unoptimized']=diff(u,v['ref'][:,:,0])
                r['direct']=with_uncertainty(direct(v['direct'][:,:,j]))
                r['direct_minus_coherent']=with_uncertainty(direct(v['direct'][:,:,j])-con(u)[...,0])
                if group=='fine':r['grid_change']=diff(u,base[k][:len(u),:,j])
                if j:r['loss_change']=diff(u,v[k][:,:,0])
        if group=='main':base=v
        print('tail',st['tail'],flush=True)
    with open(OUT/'device_summary.json','w') as f:json.dump(out,f,default=tojson,indent=1)
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('action',choices=['test','run','report'])
    ap.add_argument('--workers',type=int,default=1)
    ap.add_argument('--groups',nargs='+',default=list(GRIDS))
    args=ap.parse_args()
    assert 1<=args.workers<=8
    TMP.mkdir(exist_ok=True,parents=True)
    if args.action=='test':
        print(constants(),flush=True)
        measurement_test()
        for group in GRIDS:
            st=time.time()
            with np.load(job((group,0,1))) as f:
                print(group,f['tail'],f['checks'],'sec',time.time()-st,flush=True)
    if args.action=='run':
        measurement_test()
        with mp.Pool(args.workers) as pool:
            for group in args.groups:
                for j,v in enumerate(pool.imap_unordered(job,tasks(group))):
                    if j%8==0:print(group,j+1,time.strftime('%T'),flush=True)
                aggregate(group)
        if set(args.groups)==set(GRIDS):report()
    if args.action=='report':report()


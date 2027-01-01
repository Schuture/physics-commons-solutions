"""A scaled 32-pole optical pilot in a specified ideal transmitter model.
Programs only the input waveform. No optimizer sees any spectrum, downstream
field or transport observable. Coarse and refined runs use identical DAC codes.
"""
from transmit import (np,evolve,obs,bandlimit,input_pair,OUT,TMP,mp,argparse,
                      get_seed,draw,time,TF,M)
from scipy.optimize import minimize
from analyze import rms,contrasts,se,tojson,compare,pred_cells,get_pred
import json
TMP=TMP.parent/'pilot'
N=32
L=N/M
PERIOD=8*L
T=TF*L
KM=1470.
TAU=np.sqrt(22*KM/(2*T)) # ps
PS=22/(1.3*TAU**2) # W
K=2*np.pi*.015*TAU
KR=2*np.pi*.020*TAU
NDAC=384
NADC=1024
CONDITIONS=('ideal','IQ','AP','AP_noise','AP_delay')
GRIDS={'main':(16,512,128),'fine':(24,1024,8)}
MAX_DAC=255

def transfer(u,m,cutoff=K,delay=0.):
    """Fourier reconstruction of one full period with a sharp baseband filter."""
    l=len(u)
    r=int(np.floor(PERIOD*cutoff/(2*np.pi)))
    assert 2*r<min(l,m)
    j=np.arange(-r,r+1)
    v=np.zeros(m,dtype=complex)
    v[j]=np.fft.fft(u)[j]*(m/l)*np.exp((-2j*np.pi*delay/PERIOD)*j)
    v=np.fft.ifft(v)
    return v if np.iscomplexobj(u) else v.real

def codes(x,scale):
    return np.rint(MAX_DAC*np.clip(x/scale,-1.,1.)).astype(np.int16)
def analog(code,m,scale,delay=0.):
    return transfer(code*(scale/MAX_DAC),m,delay=delay/TAU)

def initial_phase(target):
    """Choose initial phase branches modulo pi by a shortest path at quarter rate.
    The other command has signed field amplitude. Endpoints prefer zero phase.
    """
    stride=4;u=target[::stride]
    mag=abs(u)
    orient=np.arange(-3,4)
    a=np.angle(u)[:,None]+np.pi*orient
    amp=np.arcsin(np.minimum(mag,1.))[:,None]*(-1.)**orient
    penalty=1e-3*a*a+1e4*(abs(a)>1.85*np.pi)
    phase_cost=(a[1:,:,None]-a[:-1,None,:])**2
    amp_cost=16*(amp[1:,:,None]-amp[:-1,None,:])**2
    cost=phase_cost+amp_cost
    v=penalty[0]+a[0]**2
    prev=np.zeros((len(u),len(orient)),int)
    for i,C in enumerate(cost):
        F=C+v
        prev[i+1]=F.argmin(axis=1)
        v=F.min(axis=1)+penalty[i+1]
    k=np.empty(len(u),int);k[-1]=(v+a[-1]**2).argmin()
    for i in range(len(k)-1,0,-1):k[i-1]=prev[i,k[i]]
    y=a[np.arange(len(k)),k]
    return np.interp(np.arange(len(target)),stride*np.arange(len(y)),y,period=len(target))

def ap_design(q):
    peak=1.08*max(abs(q))
    target=q/peak
    n=len(q)
    r=int(np.floor(PERIOD*K/(2*np.pi)))
    def lp(u):
        w=np.fft.rfft(u,axis=-1)
        w[...,r+1:]=0
        return np.fft.irfft(w,n=n,axis=-1)
    p0=lp(initial_phase(target))
    u0=lp(np.arcsin((target*np.exp(-1j*p0)).real))
    def objective(x):
        u,p=lp(x.reshape(2,n));p*=4
        y=target*np.exp(-1j*p)
        c=np.sin(u)
        du=u-np.clip(u,-1.52,1.52)
        dp=p-np.clip(p,-1.9*np.pi,1.9*np.pi)
        obj=np.sum((c-y.real)**2+y.imag**2+1e-6*p*p+.1*dp*dp+.5*du*du)
        grad=[2*np.cos(u)*(c-y.real)+du,
              4*(-2*c*y.imag+2e-6*p+.2*dp)]
        return obj,lp(np.array(grad)).ravel()
    x0=np.r_[u0,p0/4]
    result=minimize(objective,x0,method='L-BFGS-B',jac=True,
                    options=dict(maxiter=130,ftol=1e-10,gtol=1e-7,maxcor=6))
    u,p=lp(result.x.reshape(2,n));p*=4
    uc=codes(transfer(u,NDAC),np.pi/2)
    pc=codes(transfer(p,NDAC),2*np.pi)
    return (peak,uc,pc),[result.nit,result.fun,max(abs(u)),max(abs(p))]

def design(q):
    y=transfer(q,NDAC)
    scale=max(abs(y))
    iq=(scale,codes(y.real,scale),codes(y.imag,scale))
    ap,stats=ap_design(q)
    return iq,ap,stats

def perturb(q,seed,noise):
    v=np.fft.fft(q);m=len(v)
    r=int(np.floor(PERIOD*K/(2*np.pi)))
    j=np.arange(-r,r+1)
    rng=np.random.default_rng(seed)
    a=rng.normal(size=len(j))+1j*rng.normal(size=len(j))
    v[j]+=a*(noise*np.linalg.norm(v)/np.linalg.norm(a))
    return np.fft.ifft(v)

def launch(iq,ap,q0,name,seed):
    m=len(q0)
    if name=='ideal':return q0.copy()
    if name=='IQ':
        scale,a,b=iq
        return analog(a,m,scale)+1j*analog(b,m,scale)
    peak,uc,pc=ap
    u=analog(uc,m,np.pi/2)
    p=analog(pc,m,2*np.pi,delay=2. if name=='AP_delay' else 0.)
    q=peak*np.sin(u)*np.exp(1j*p)
    if name in ['AP_noise','AP_delay']:q=perturb(q,seed,.01)
    return q

def receiver(q,seed):
    z=transfer(q,NADC,KR)
    z=bandlimit(z,PERIOD/NADC,KR,.01,seed)
    scale=max(abs(z))
    y=(codes(z.real,scale)+1j*codes(z.imag,scale))*(scale/MAX_DAC)
    return transfer(y,len(q),KR)

def bandwidth(q):
    p=abs(np.fft.fft(q))**2
    f=abs(np.fft.fftfreq(len(q),PERIOD*TAU*1e-3/len(q))) # GHz
    i=np.argsort(f)
    a=np.cumsum(p[i])/sum(p)
    return [f[i[np.searchsorted(a,v)]] for v in (.99,.999)]

def record(key,i,sign,only_input=False):
    den,steps,_=GRIDS[key]
    dx,t,q0,exact,seed=input_pair(N,i,sign,den,8)
    qbase=input_pair(N,i,sign,16,8)[2] if den!=16 else q0
    iq,ap,s=design(qbase)
    txseed=seed+70592+3*i+sign
    ref=np.array([obs(q0,dx,den*N),obs(exact,dx,den*N)])
    check=[];v=[];rx=[];samples={}
    samples.update(dx=dx,q0=q0,qT=exact,iq_gain=iq[0],i_code=iq[1],q_code=iq[2],
                   amplitude_gain=ap[0],amplitude_code=ap[1],phase_code=ap[2],design=s)
    for name in CONDITIONS:
        u=launch(iq,ap,q0,name,txseed)
        samples['input_'+name]=u
        if only_input:continue
        y=evolve(u,dx,t,steps*N,4)
        samples['output_'+name]=y
        norm=np.linalg.norm(q0)
        check.append([np.linalg.norm(u-q0)/norm,np.linalg.norm(y-exact)/norm,
                      np.linalg.norm(y)/np.linalg.norm(u)-1,max(abs(u)),max(abs(y)),
                      *bandwidth(u),*bandwidth(y),np.mean(abs(u)**2),np.mean(abs(y)**2)])
        v.append([obs(u,dx,den*N),obs(y,dx,den*N)])
        rx.append([obs(receiver(u,seed+4300+3*i+sign),dx,den*N),obs(receiver(y,seed+7300+3*i+sign),dx,den*N)])
    if only_input:return samples
    if i==0 and key=='main':
        samples.update(seed=seed,sign=sign,T=T,L=L,power_unit_W=PS,time_unit_ps=TAU,
                       period=PERIOD,x0=-4*L,km=KM,cutoff=K,receiver_cutoff=KR)
        np.savez_compressed(OUT/f'pilot_{"A" if sign==1 else "B"}.npz',**samples)
    return dict(seed=seed,ref=ref,val=np.array(v),rx=np.array(rx),checks=np.array(check),design=s)

def job(item):
    key,i,sign=item
    name=TMP/f'{key}_{i}_{sign}.npz'
    if not name.exists():
        v=record(*item)
        t=name.with_suffix('.tmp.npz')
        np.savez(t,**v);t.replace(name)
    return name
def items(key):
    return [(key,j,s) for j in range(GRIDS[key][-1]) for s in (1,-1)]
def group(key):
    vals={}
    for k,i,s in items(key):
        name=TMP/f'{k}_{i}_{s}.npz'
        with np.load(name) as d:
            for name,v in d.items():vals.setdefault(name,[]).append(v)
    vals={name:np.array(v).reshape((-1,2)+v[0].shape) for name,v in vals.items()}
    np.savez_compressed(OUT/f'pilot_{key}.npz',conditions=CONDITIONS,**vals)
    return vals

def selftest():
    print('n km tau_ps power_W period_ns K KR DAC_GSa/s',N,KM,TAU,PS,TAU*PERIOD/1000,K,KR,1000*NDAC/(TAU*PERIOD))
    st=time.perf_counter()
    for i in range(4):
        a=record('main',i,1,True);b=record('fine',i,1,True)
        for k in ('i_code','q_code','amplitude_code','phase_code'):assert (a[k]==b[k]).all()
        for name in CONDITIONS:
            u=a['input_'+name]
            e=np.linalg.norm(u-a['q0'])/np.linalg.norm(a['q0'])
            refined=b['input_'+name]
            print(i,name,'error',e,'bw',bandwidth(u),'coarse/fine',max(abs(u[::2]-refined[::3])))
        print('design',a['design'])
    print('design time',time.perf_counter()-st)

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--workers',type=int,default=1)
    ap.add_argument('--test',action='store_true')
    ap.add_argument('--keys',nargs='+',default=list(GRIDS))
    args=ap.parse_args();assert 1<=args.workers<=8
    if args.test:selftest()
    else:
        TMP.mkdir(exist_ok=True,parents=True)
        with mp.Pool(args.workers) as pool:
            for key in args.keys:
                for j,path in enumerate(pool.imap_unordered(job,items(key))):
                    if j%8==0:print(key,j+1,time.strftime('%T'),flush=True)
                group(key)

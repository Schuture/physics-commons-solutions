"""Real-axis receiver and numerical checks, with no global scattering data
in measure(). Use explicit test cutoffs and spacings. See delay.md.
"""
from edges import np,OUT,TMP,get_seed,draw,M,field,mp,argparse,time,synth,CASES
from targets import ZC,rho
from ensemble import read,probe_grid
from analyze import tojson,rms,se
from pathlib import Path
import json,ctypes as ct
TMP=TMP.parent/'delay'
lib=ct.CDLL(str(Path(__file__).with_name('libdelay.so').resolve()))
lib.delay.restype=None
rvec=np.ctypeslib.ndpointer(np.float64,flags="C_CONTIGUOUS")
cvec=np.ctypeslib.ndpointer(np.complex128,flags="C_CONTIGUOUS")
lib.delay.argtypes=[ct.c_int,cvec,ct.c_double,ct.c_int,rvec,rvec,rvec]
SELECT=[(128,3),(512,15)]
den=160
default_res=64
Uvals=np.array([4,6,8,12])
Umax=Uvals[-1]

def delay(q,dx,u):
    if q.ndim!=1 or (len(q)%2!=1) or dx<=0 or u.ndim!=1:raise ValueError('bad input')
    a=np.ascontiguousarray(q,dtype='D')
    w=np.ascontiguousarray(u,dtype='d')
    out=np.empty_like(w);err=np.empty_like(w)
    lib.delay(len(q),a,dx,len(w),w,out,err)
    if not np.all(np.isfinite(out)) or not np.all(np.isfinite(err)):raise ArithmeticError()
    return out,abs(err).max()
def integrate(d,mass,res):
    center=len(d)//2
    vals=[]
    for U in Uvals:
        j=U*res
        vals.append((np.trapezoid(d[center-j:center+j+1])/res+mass/U)/(2*np.pi))
    a,b,c,h=vals
    # Cancel the O(U^-3) term, testing both (4,8) and (6,12).
    return np.r_[vals,(8*c-a)/7,(8*h-b)/7]
def measure(q,dx,res=default_res):
    u=np.arange(-res*Umax,res*Umax+1)/res
    d,err=delay(q,dx,u)
    mass=np.trapezoid(abs(q)**2)*dx
    integral=integrate(d,mass,res)
    coarse=integrate(d[::2],mass,res//2)
    return dict(d=d,u=u,mass=mass,integrals=integral,decimated=coarse,unitarity=err)
def theory(u):
    j=np.arange(3)
    mass=rho(.5,j,1)-rho(-.5,j,1)
    return mass.sum(),np.sum(2*ZC.imag*mass/abs(u[:,None]-ZC)**2,axis=1)
def test():
    # Vacuum. Constant q has closed-form transfer exp(ell*(R-iu sigma)).
    u=np.linspace(-12.,12.,2049)
    L=24.;a=0.9
    def solution(u,a):
        r=np.sqrt(u**2+a**2)
        x=r*L
        return np.stack([np.cos(x)-1j*u/r*np.sin(x),-a/r*np.sin(x)],axis=-1)
    df=1.e-5
    v=[solution(u+j*df,a) for j in (-2,-1,1,2)]
    ana=L-np.linalg.norm(((v[0]-v[3])+8*(v[2]-v[1]))/(12*df),axis=-1)
    for h in [40,80,160,320]:
        d,e=delay(np.zeros(int(h*L)+1,complex),1/h,u)
        assert abs(d).max()<1e-7
        d,e=delay(np.full(int(h*L)+1,a,dtype='D'),1/h,u)
        print('constant',h,abs(d-ana).max(),e)
    for n,i in SELECT:
        st=time.time()
        q,dx=synth(n,i,den)
        a=measure(q,dx)
        print('sample',n,i,a['integrals'],a['unitarity'],'wall',time.time()-st)
def job(item):
    n,i=item
    p=TMP/f'{n}_{i}.npz'
    if not p.exists():
        q,dx=synth(n,i,den)
        a=measure(q,dx)
        a['ell']=dx*(len(q)-1)
        a['bands']=read(q,dx,[(0,len(q)-1)],probe_grid(ZC,128))[0,:3]*a['ell']
        f=p.with_suffix('.tmp.npz')
        np.savez(f,**a);f.replace(p)
    return p
def refine(n,i):
    refined=[]
    with np.load(OUT/f'edge_instance_{n}.npz') as f:
        assert int(f['index'])==i
        z,zet,y,L=f['poles'],f['zet'],f['positions'],float(f['length'])
    for density in [40,80,160,320]:
        # Use the certified cut's inputs, then only the field for measure().
        x=np.linspace(-L/2,L/2,n*density+1)
        q=field(z,zet,y,0.,x,cutoff=52)
        a=measure(q,L/(n*density),64)
        if density==160:
            # Resolve fine oscillations in the residual of the delay.
            fine=measure(q,L/(n*density),512)
            a['more_nodes']=fine['integrals']
        d=dict(density=density,**{k:v for k,v in a.items() if k not in ('u','d')})
        refined.append(d)
        print(n,i,density,d,flush=True)
    return refined
def aggregate(n):
    rows=[]
    for i in range(CASES[n]):
        with np.load(TMP/f'{n}_{i}.npz') as f:rows.append(dict(f))
    d={k:np.stack([row[k] for row in rows]) for k in rows[0]}
    np.savez_compressed(OUT/f'delay_{n}.npz',**d)
    ell=d['ell'][0]
    observed=d['integrals'][:,-1]
    n0,u0=theory(d['u'][0])
    u=d['d']/ell
    diff=observed-d['bands'].sum(axis=1)
    out=dict(pairs=len(rows),ell=ell,theory=n0,mean=observed.mean()/ell,se=se(observed)/ell,
             curve_rms=rms(u.mean(axis=0)-u0),curve_se=rms(se(u)),
             mean_minus_bands=diff.mean(),rms_minus_bands=rms(diff),
             abs_max_minus_bands=abs(diff).max(),unitarity_max=d['unitarity'].max(),
             max_cutoff_effect=abs(observed-d['integrals'][:,-2]).max(),
             max_freq_effect=abs(observed-d['decimated'][:,-1]).max())
    print(n,out,flush=True)
    return out
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('mode',choices=['test','draw','refine'])
    p.add_argument('--workers',type=int,default=1)
    a=p.parse_args()
    if a.mode=='test':test()
    if a.mode=='refine':
        data={n:refine(n,i) for n,i in SELECT}
        with open(OUT/'delay_refine.json','w') as f:json.dump(data,f,indent=1,default=tojson)
    if a.mode=='draw':
        TMP.mkdir(exist_ok=True,parents=True)
        assert 1<=a.workers<=8
        with mp.Pool(a.workers) as pool:
            for n in CASES:
                for j,_ in enumerate(pool.imap_unordered(job,[(n,i) for i in range(CASES[n])])):
                    if j%4==0:print(n,j+1,time.strftime('%T'),flush=True)
        with open(OUT/'delay_summary.json','w') as f:json.dump({n:aggregate(n) for n in CASES},f,indent=1,default=tojson)


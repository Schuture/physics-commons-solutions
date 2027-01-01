"""Field-only prediction and direct readout of shallow cut roots.
No pole list or positions enter diagnose(), refine() or winding().
"""
from ensemble import (np,OUT,TMP,get_seed,draw,M,field,mp,argparse,time)
from field import loga
from analyze import tojson
import json
TMP=TMP.parent/'edges'
CASES={128:64,512:32,2048:8}
DENSITY=40
Y0,Y1=.10,3.50
LIMIT=1.
GRID=8

def taper(u):
    """C-infinity flat to |u|=1.5, zero by 2.5."""
    a=np.clip(abs(u)-1.5,0,1)
    def smooth(x):
        y=np.zeros_like(x)
        mask=x>0
        y[mask]=np.exp(-1/x[mask])
        return y
    return smooth(1-a)/(smooth(1-a)+smooth(a))

def synth(n,i,density=DENSITY):
    """Only place the sampled cut is generated. Profile A, X=-.5 to +.5."""
    z,zet,y=draw(n,get_seed(n,i))
    dx=1/(density*M)
    x=np.arange(-n*density//2,n*density//2+1)*dx
    return field(z,zet,y[1][0],0.,x),dx

def diagnose(q,dx,grid=GRID):
    """Split the demodulated real-axis transfer. Estimate crossing locations,
    local frequency and scaled heights. The coordinate of the endpoints
    enters only through the length of the sampled waveform.
    """
    l=dx*(len(q)-1)
    ng=2**int(np.ceil(np.log2(l*grid)))
    up=16; total=ng*up
    u=np.arange(-ng//2,ng//2)*5/ng
    u2=np.arange(-total//2,total//2)*5/total
    y=np.exp(loga(q,dx,u)-1j*l*u)*taper(u)
    f=np.fft.fft(y)
    wave=np.zeros((2,total),complex)
    wave[:,0]=.5*f[0]
    wave[1,1:ng//2]=f[1:ng//2]
    wave[0,-ng//2:]=f[-ng//2:]
    low,high=up*np.fft.ifft(wave,axis=-1)
    a=-high*low.conj()
    idx=np.flatnonzero((a.imag[:-1]<0)&(a.imag[1:]>=0)&(a.real[1:]>0)&(abs(u2[1:])<1.1))
    if len(idx)==0:return np.empty((0,4))
    # Four-point cubic interpolation on each local crossing neighborhood.
    x=u2[idx]
    width=5/total
    def interp(v):
        c,d,e,g=(v[idx+j] for j in (-1,0,1,2))
        p=(e+c)*.5-d
        r=(g-c+3*(d-e))/6
        s=(e-c)*.5-r
        def val(rho,diff=False):
            if diff:return (s+rho*(2*p+3*rho*r))/width
            return d+rho*(s+rho*(p+rho*r))
        return val
    l0,h0=interp(low),interp(high)
    t=np.full(len(idx),.5)
    for _ in range(4):
        val=-h0(t)*l0(t).conj()
        der=-h0(t,True)*l0(t).conj()-h0(t)*l0(t,True).conj()
        t-=val.imag/der.imag/width
    u0=x+t*width
    R=-h0(t)/l0(t)
    derivative=h0(t,True)/h0(t)-l0(t,True)/l0(t)
    keep=(t>=-.01)&(t<=1.01)&(R.real>1)&(derivative.imag>0)
    scaled=l*np.log(abs(R))/derivative.imag
    keep&=(scaled<Y1+.6)&(abs(u0)<LIMIT+.04)
    return np.column_stack((u0,scaled,derivative.imag/(2*l),abs(R)))[keep]

def refine(q,dx,initial,steps=6):
    """Independent complex-plane ODE zero solve, seeded by the diagnostic."""
    l=dx*(len(q)-1)
    z=np.asarray(initial,complex).copy()
    resid=np.zeros(len(z))
    for j in range(steps):
        if not len(z):break
        h=1.e-4
        probe=z+np.array([[0.],[h/l],[-h/l]])
        val=np.exp(loga(q,dx,probe)-1j*l*probe)
        diff=(val[1]-val[2])/(2*h)
        delta=val[0]/diff
        z-=delta/l
        ok=np.isfinite(z)&(abs(z.imag)*l<10)&(abs(z.real)<2)
        z[~ok]=initial[~ok]
    if len(z):resid=np.exp(loga(q,dx,z).real+l*z.imag)
    return z,resid

def winding(q,dx,mult=1):
    """Independent direct counts in the full shallow rectangle by phase winding.
    m denotes horizontal sampling density. Recompute at double m as a check.
    """
    l=dx*(len(q)-1)
    nh=int(np.ceil(6*l*LIMIT))*mult
    nv=32*mult
    u=np.linspace(-LIMIT,LIMIT,nh,endpoint=False)
    v=np.linspace(Y0,Y1,nv,endpoint=False)/l
    z=np.r_[u+1j*Y0/l,LIMIT+1j*v,-u+1j*Y1/l,-LIMIT+1j*((Y0+Y1)/l-v)]
    w=loga(q,dx,z)
    step=np.angle(np.exp(1j*np.diff(np.r_[w.imag,w.imag[0]])))
    return [round(step.sum()/(2*np.pi)),max(abs(step)),min(w.real)]

def record(n,i,density=DENSITY,grid=GRID):
    q,dx=synth(n,i,density)
    l=(len(q)-1)*dx
    pred=diagnose(q,dx,grid)
    z0=pred[:,0]+1j*pred[:,1]/l
    z,resid=refine(q,dx,z0)
    predicted=(abs(z0.real)<LIMIT)&(z0.imag*l>=Y0)&(z0.imag*l<=Y1)
    measured=(abs(z.real)<LIMIT)&(z.imag*l>=Y0)&(z.imag*l<=Y1)&(resid<1e-7)
    keep=np.zeros(len(z),bool)
    # Collapse any Newton duplicates, preserving the most accurate predictor.
    for j in np.argsort(abs(z-z0)):
        if measured[j] and np.all(l*abs(z[j]-z[keep])>1e-4):keep[j]=True
    winds=np.array([winding(q,dx,k) for k in (1,2)])
    return dict(seed=get_seed(n,i),l=l,pred=pred,z=z,resid=resid,predicted=predicted,keep=keep,winds=winds)

def job(item):
    n,i=item
    p=TMP/f'{n}_{i}.npz'
    if not p.exists():
        w=p.with_suffix('.tmp.npz')
        np.savez(w,**record(n,i))
        w.replace(p)
    return p

def collect(n):
    data=[]
    for i in range(CASES[n]):
        with np.load(TMP/f'{n}_{i}.npz') as f:data.append(dict(f))
    flat={k:np.concatenate([r[k] for r in data],axis=0) for k in ('pred','z','resid','predicted','keep')}
    meta={k:np.array([r[k] for r in data]) for k in ('seed','l','winds')}
    off=np.r_[0,np.cumsum([len(r['pred']) for r in data])]
    np.savez_compressed(OUT/f'edges_{n}.npz',**flat,**meta,offsets=off)
    counts=np.array([[sum(d['predicted']),sum(d['keep']),*d['winds'][:,0]] for d in data],int)
    def errors(rows):
        err=flat['z'][rows]*data[0]['l']-(flat['pred'][rows,0]*data[0]['l']+1j*flat['pred'][rows,1])
        if not len(err):return None
        return np.quantile(abs(err),[.5,.9,.99,1])
    mask=flat['keep']&flat['predicted']
    q=counts[:min(32,len(data)),0].argmax()
    out=dict(n=n,draws=len(data),stress_index=q,stress_count=counts[q],summed_counts=counts.sum(axis=0),
         positive=(counts>0).sum(axis=0),unstable_winding=sum(counts[:,2]!=counts[:,3]),
         refined_minus_finer=(counts[:,1]-counts[:,3]),scaled_location_error=errors(mask),
         max_residual=float(flat['resid'][mask].max()) if mask.any() else None)
    print(json.dumps(out,default=tojson),flush=True)
    return out

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--n',nargs='+',type=int,default=list(CASES))
    ap.add_argument('--workers',type=int,default=1)
    args=ap.parse_args()
    assert 1<=args.workers<=8
    TMP.mkdir(exist_ok=True,parents=True)
    summary={}
    with mp.Pool(args.workers) as pool:
        for n in args.n:
            for i,path in enumerate(pool.imap_unordered(job,[(n,i) for i in range(CASES[n])])):
                if i%4==0:print(n,i+1,time.strftime('%T'),flush=True)
            summary[n]=collect(n)
            with open(OUT/'edges.json','w') as f:json.dump(summary,f,indent=1,default=tojson)

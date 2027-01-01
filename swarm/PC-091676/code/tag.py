"""Pinned interior tracer. Simulate independently from the patterned transports.
All velocities and variances use the target only. See tracers.md.
"""
from ensemble import OUT,TMP,np,mp,time,argparse,field
from targets import ZC,quadrature,Kbars,integral_matrix,draw as _draw,bump,RADIUS
from analyze import tojson
from pathlib import Path
import ctypes as ct
import json
import scipy.linalg

RHO=np.array([.075,.09,.075])
FLAT=2.15
EXT=2.5
MASS=(EXT+FLAT)*RHO
M=MASS.sum()
S0=72400000
PROBE=1j

def prediction(nr,nt):
    z,weights,j=quadrature(nr,nt)
    c=Kbars(z)
    K=integral_matrix(z,weights,j)
    f=RHO[j];u=z.imag*(1-c@RHO)
    # l(int)[g] = G(f/u*g)
    a=(K*z.imag[:,None])*(f/u)[None,:]
    a.flat[::len(z)+1]+=1
    g=np.log(abs((PROBE-z.conj())/(PROBE-z)))
    t=time.perf_counter()
    w,h=scipy.linalg.solve(a,np.stack((-4*z.real*z.imag,g),axis=1),check_finite=False).T
    v=w/u
    y=PROBE.imag*(1-Kbars(PROBE)@RHO)
    val=(weights*f*abs(v)*h*h).sum()/y**2
    out=dict(nr=nr,nt=nt,u=y,variance=val,rms=np.sqrt(val),undressed=(weights*f*abs(4*z.real)*g*g).sum(),no_dressing=(weights*f*abs(v)*g*g).sum()/y**2,bare_velocity=(weights*f*abs(4*z.real)*h*h).sum()/y**2,count_correction=(weights*f*v*h).sum(),
             max_speed=max(abs(v)),max_fill=np.max(c@RHO),residual=np.max(abs(a@h-g)))
    print(out,'time',time.perf_counter()-t,flush=True)
    return out

def sample(n,i):
    rng=np.random.default_rng(S0+10000*n+i)
    j=rng.choice(3,n,p=MASS/M)
    z=ZC[j]+RADIUS*np.sqrt(1-rng.random(n)**(1/3))*np.exp(2j*np.pi*rng.random(n))
    zet=np.sqrt(rng.uniform(.25,4.,n))*np.exp(2j*np.pi*rng.random(n))
    u=(EXT+FLAT)*rng.random(n)
    a,b=np.full(n,-EXT),np.full(n,EXT)
    for _ in range(52):
        mid=(a+b)*.5
        g=bump(mid,EXT,FLAT)<u
        a[g]=mid[g];b[~g]=mid[~g]
    y=((a+b)*.5-(Kbars(z)@RHO)*(u-(EXT+FLAT)/2))*n/M
    return z,zet,y,rng.random()*2*np.pi


lib=ct.CDLL(str(Path(__file__).with_name('libtag.so').resolve()))
di,dd=ct.c_int,ct.c_double
cvec=np.ctypeslib.ndpointer(np.complex128,flags='C_CONTIGUOUS')
rvec=np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS')
lib.tagged.argtypes=[di,cvec,cvec,rvec,dd,di,rvec,di,rvec,dd,cvec,rvec,rvec]
lib.tagged.restype=di
lib.jost.argtypes=[di,cvec,dd,rvec,rvec]
lib.jost.restype=di
lib.jost_high.argtypes=lib.jost.argtypes
lib.jost_high.restype=di
def location(v,x):
    p=np.exp(v-v.max())
    p/=p.sum()
    mu=p@x
    return [mu,x[v.argmax()],x[np.searchsorted(p.cumsum(),.5)],
            np.sqrt((p*(x-mu)**2).sum()),p[abs(x)>x[-1]-5].sum()]
def measure(q,x,high=True):
    solver,step=(lib.jost_high,1) if high else (lib.jost,2)
    values=[];ld=[]
    for v in q:
        a=np.empty(len(x[::step]))
        info=np.empty(2)
        assert solver(len(x),np.ascontiguousarray(v),x[1]-x[0],a,info)==0
        values.append(location(a,x[::step])+[info[0],x[step*int(info[1])]])
        ld.append(a)
    return np.array(values),np.array(ld)
def process(n,i,den=12,width=80,cutoff=34,save=False,verify=False):
    z,zet,y,phi=sample(n,i)
    times=np.arange(-2,3)*(n/16)
    x=np.arange(-width*den,width*den+1)/den
    q=np.empty((5,len(x)),complex);d=np.empty(q.shape)
    info=np.empty(4)
    flag=lib.tagged(n,z,zet,y,phi,5,times,len(x),x,cutoff,q,d,info)
    if flag or not np.all(np.isfinite(q+d)):raise ArithmeticError((n,i,flag))
    ctrl=np.array([location(v,x) for v in d])
    est,ld=measure(q,x)
    coarse=measure(q[:,::2],x[::2])[0]
    check=-1.
    if verify:
        zs=np.r_[z,PROBE];r=np.r_[zet,np.exp(1j*phi)];w=np.r_[y,info[0]/2]
        err=[]
        for t,v in zip(times,q):
            ref=field(zs,r,w,t,x[::den],cutoff=52)
            err.append(max(abs(ref-v[::den])))
        check=max(err)
    if save:
        np.savez_compressed(OUT/f'tag_example_{n}_{i}.npz',poles=z,zeta=zet,y=y,phi=phi,logb=info[0],
                x=x,q=q,d=d,log_jost=ld,times=times)
    return dict(predensity=ctrl,jost=est,coarse=coarse,fourth=measure(q,x,False)[0],info=info,check=check)
def test():
    for n in (512,1024):
        for den,width,cutoff in [(12,80,34),(24,104,46)]:
            t=time.perf_counter()
            d=process(n,0,den,width,cutoff,save=den==24,verify=True)
            print(n,den,round(time.perf_counter()-t,2),'seconds')
            print(d['info'],'check',d['check'])
            print('exact mean, jost, half, mismatch, edge mass, distance')
            print(np.column_stack((d['predensity'][:,0],d['jost'][:,0],d['coarse'][:,0],
                                   d['jost'][:,5],d['predensity'][:,4],d['jost'][:,6])),flush=True)


TMP=TMP.parent/'tag'
SCHEDULE={'prod':(512,16,84,36),'fine':(32,28,120,46)}
def worker(items):
    n,i,group=items
    path=TMP/f'{group}_{n}_{i}.npz'
    if not path.exists():
        _,den,width,cutoff=SCHEDULE[group]
        ans=process(n,i,den,width,cutoff,save=group=='fine' and i==0,
                    verify=group=='fine' and i<4)
        for k,v in ans.items():
            if not np.all(np.isfinite(v)):raise ArithmeticError((k,n,i))
        t=path.with_suffix('.tmp.npz')
        np.savez(t,**ans)
        t.replace(path)
    return str(path)
def run(sizes,workers):
    TMP.mkdir(exist_ok=True,parents=True)
    with mp.Pool(workers) as pool:
        for n in sizes:
            for group,(total,*_) in SCHEDULE.items():
                paths=list()
                for j,path in enumerate(pool.imap(worker,[(n,i,group) for i in range(total)])):
                    paths.append(path)
                    if j%32==0:print(n,group,j+1,time.strftime('%T'),flush=True)
                vals={}
                for path in paths:
                    with np.load(path) as v:
                        for k in v.files:vals.setdefault(k,[]).append(v[k])
                np.savez_compressed(OUT/f'tag_{n}_{group}.npz',**vals)
                a=np.array(vals['jost'])[:,:,0]
                b=np.array(vals['predensity'])[:,:,0]
                print(n,group,'mean, sd',a.mean(axis=0),a.std(axis=0),
                      'max receiver error',abs(a-b).max(),time.strftime('%T'),flush=True)

def predict_all():
    v=[prediction(*p) for p in [(8,24),(12,36),(18,54),(24,72)]]
    with open(OUT/'tag_prediction.json','w') as f:json.dump(v,f,indent=1,default=tojson)
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('action',choices=['test','run','prediction'])
    parser.add_argument('--workers',type=int,default=1)
    parser.add_argument('--n',type=int,nargs='+',default=[512,1024])
    args=parser.parse_args()
    if args.action=='test':test()
    if args.action=='prediction':predict_all()
    if args.action=='run':run(args.n,args.workers)


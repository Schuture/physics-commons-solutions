"""Test the local conditioned law against independent long-field evaluations.
Run the 'test' mode once before production and 'stats' after all batches.
"""
from ensemble import np,OUT,TMP,mp,argparse,time,field,Path
import targets as main
import shells as shell
from analyze import tojson,se
import json,ctypes as ct
from scipy.linalg import cholesky

TMP=TMP.parent/'local'
D=np.array([8.,16.,32.,48.])
X=np.array([0.,.5,1.25])
NTRIALS=131072
FINITE={128:16384,512:16384,1024:8192}
SEED=74810356
BATCH=256
lib=ct.CDLL(str(Path(__file__).with_name('libfeasible.so').resolve()))
lib.feasible.restype=None
def vector(dtype):return np.ctypeslib.ndpointer(dtype,flags='C_CONTIGUOUS')
lib.feasible.argtypes=[ct.c_int,vector(np.int64),vector(np.complex128),vector(np.float64),vector(np.int64),ct.c_double]

def params(kind):
    if kind==0:
        return main,1,main.rho(0.,np.arange(3),1,False),5.
    if kind==1:
        return shell,-1,shell.rho(0.,np.arange(4),-1,False),11.
    raise ValueError(kind)

def analytic(kind,nr,nt):
    module,sign,f,upper=params(kind)
    if kind==0:
        z,w,s=module.quadrature(nr,nt)
        K=module.integral_matrix(z,w,s)
        kn=module.Kbars(z)
    else:z,w,s,K,kn=module.quadrature(nr,nt)
    v=-4*z.real
    avail=1-kn@f
    assert (avail*z.imag*upper>=1).all()
    p=f[s]/avail
    # Symmetric product-integral matrix for sqrt(p/eta) G sqrt(p/eta).
    # K_ij=w_j G_ij/eta_i and diagonal includes the known constant correction.
    mass=w*p/z.imag
    rate=mass.sum()
    mean=4*np.sum(w*z.imag*f[s])
    speed=v.copy()
    for _ in range(400):
        e=v-(avail*speed+K@(f[s]*speed))
        speed+=1.45*e
        if max(abs(e))<1e-12:break
    assert max(abs(e))<1e-12
    momentumflux=np.sum(w*z.imag*f[s]*v*speed)
    h=16/3*np.sum(w*np.imag(z**3)*f[s])
    fourth=2*momentumflux-2*h
    for i in range(0,len(z),128):
        sl=slice(i,i+128)
        K[sl]*=(z.imag[sl]*np.sqrt(mass[sl]))[:,None]*(np.sqrt(mass)/w)
    diag=np.diagonal(K)
    trace=diag.sum()
    hs2=np.einsum('ij,ij->',K,K)
    np.fill_diagonal(K,diag+1)
    L=cholesky(K.T,lower=True,overwrite_a=True,check_finite=False)
    logp=2*np.log(np.diagonal(L)).sum()-trace
    return dict(nr=nr,nt=nt,rate=rate,mean=mean,fourth=fourth,kurtosis=fourth/mean**2,
                hamiltonian=h,momentumflux=momentumflux,hs2=hs2,accept=np.exp(logp),
                min_available=avail.min(),max_available=avail.max(),residual=max(abs(e)))

def proposals(kind,b,size):
    module,sign,f,upper=params(kind)
    rng=np.random.default_rng([SEED,kind,b])
    n=rng.poisson(upper*D[-1]*f.sum(),size=size)
    i=np.repeat(np.arange(size),n)
    s=rng.choice(len(f),size=len(i),p=f/f.sum())
    r=np.sqrt(1-rng.random(len(i))**(1/3))
    if not kind:
        z=module.ZC[s]+module.RADIUS*r*np.exp(2j*np.pi*rng.random(len(i)))
    else:
        r=np.where(s%2,np.sqrt(.36+.64*rng.beta(3,3,len(i))),.4*r)
        z=module.Z4[s]+module.A*r*np.exp(2j*np.pi*rng.random(len(i)))
    chance=1/(upper*z.imag*(1-module.Kbars(z)@f))
    assert (chance>=0).all() and (chance<=1).all()
    a=rng.random(len(i))<chance
    i,z=i[a],z[a]
    d=rng.random(len(i))*D[-1]
    phi=rng.random(len(i))*(2*np.pi)
    alpha=z.real+1j*z.imag*rng.choice([-1,1],len(i))
    order=np.lexsort((d,i))
    return i[order],alpha[order],d[order],phi[order]

def feasible(i,alpha,d,size,eps=0.):
    off=np.r_[0,np.cumsum(np.bincount(i,minlength=size))]
    out=np.zeros((size,4),dtype=np.int64)
    lib.feasible(size,off,alpha,d,out,eps)
    return out,off

def omega_eval(alpha,d,phi):
    """Explicitly balanced form (L3). Return q at the three offsets."""
    n=len(alpha);m=alpha.shape[1]
    val=np.zeros((n,len(X)),complex)
    if not m:return val
    den=alpha[:,:,None]-alpha[:,None,:].conj()
    for j,x in enumerate(X):
        g=np.sqrt(-2j*abs(alpha.imag))*np.exp(-.5*d-.5j*phi+1j*x*alpha)
        B=g[:,:,None]*g[:,None,:].conj()/den
        matrix=B.conj()@B
        a=np.arange(m)
        matrix[:,a,a]+=1.
        v=np.linalg.solve(matrix,g.conj()[:,:,None])[:,:,0]
        val[:,j]=-2j*np.sum(g.conj()*v,axis=1)
    assert np.isfinite(val).all()
    return val

def sample(kind,b,size=BATCH,stress=False):
    i,alpha,d,phi=proposals(kind,b,size)
    out,off=feasible(i,alpha,d,size)
    count=np.stack([np.bincount(i[d<t],minlength=size) for t in D],axis=1)
    possible=count<=out[:,1,None]
    pair=count<=out[:,0,None]
    if stress:
        for eps in (-1e-9,1e-9):
            other,_=feasible(i,alpha,d,size,eps)
            assert (possible==(count<=other[:,1,None])).all()
        stress_test(alpha,d,phi,count,off,out)
    q=np.zeros((size,len(D),len(X)),complex)
    # Also reconstruct the same unconditioned samples, including failures.
    for j,t in enumerate(D):
        for k in np.unique(count[:,j]):
            idx=np.flatnonzero(count[:,j]==k)
            ix=off[idx,None]+np.arange(k)
            q[idx,j]=omega_eval(alpha[ix],d[ix],phi[ix])
    return dict(q=q,accept=possible,pair=pair,count=count,nodes=out[:,2],near=out[:,3])

def stress_test(alpha,d,phi,count,off,out):
    from field import field
    # Check the branch pruning by enumerating every subset of small prefixes.
    for i,x in enumerate(off[:-1]):
        k=min(12,count[i,-1])
        if not k:continue
        sl=slice(x,x+k);u=alpha[sl];dist=d[sl]
        z=u.real+1j*abs(u.imag);s=np.sign(u.imag)
        beta=(z[:,None]-z)/(z[:,None]-z.conj())
        np.fill_diagonal(beta,1.)
        G=-np.log(abs(beta))
        ids=np.arange(k)
        a=((np.arange(1<<k)[:,None]>>ids)&1).astype('d')
        signs=a*s
        costs=a@dist+np.sum((signs@G)*signs,axis=1)
        first=np.flatnonzero(costs< -1e-10)
        expected=int(np.log2(first[0])) if first.size else k
        assert expected==min(k,out[i,1])
        # Reverse (L7), then call uniform finite-field synthesis at these offsets.
        # Use all active labels with sequential long precision for this check.
        arg=phi[sl]-np.angle(beta)@s
        logratio=s*dist+G@s
        zet=np.exp(-1j*arg)
        q0=field(z,zet,-logratio/(2*z.imag),0.,X,cutoff=400,prec=2)
        q1=omega_eval(u[None],dist[None],phi[sl][None])[0]
        assert max(abs(q1-q0))<5e-8,(q1,q0)
        
def finite(kind,n,b):
    module,sign,_,_=params(kind)
    q=[]
    for i in range(b*BATCH,(b+1)*BATCH):
        rng=[SEED+705,kind,n,i]
        z,zet,data=module.draw(n,rng)
        y=data[sign][0] if not kind else data[sign]
        q.append(field(z,zet,y,0.,X))
    return dict(q=np.array(q))

def task(item):
    kind,n,b=item
    name=TMP/f'p{kind}_{n}_{b}.npz'
    if not name.exists():
        row=finite(kind,n,b) if n else sample(kind,b)
        t=name.with_suffix('.tmp.npz')
        np.savez(t,**row);t.replace(name)
    return name

def jobs(kind,n):
    s=FINITE[n] if n else NTRIALS
    assert s%BATCH==0
    return [(kind,n,j) for j in range(s//BATCH)]
def aggregate(kind,n):
    raw={}
    for k,m,j in jobs(kind,n):
        with np.load(TMP/f'p{k}_{m}_{j}.npz') as f:
            for key,r in f.items():raw.setdefault(key,[]).append(r)
    data={k:np.concatenate(v) for k,v in raw.items()}
    np.savez_compressed(OUT/f'local_{kind}_{n}.npz',**data)

NAMES=['I','I2','LT1','Igt1','I_0.5','Re_0.5','Im_0.5','I_1.25','Re_1.25','Im_1.25']
def metrics(q):
    I=abs(q[:,0])**2
    o=[I,I**2,np.exp(-I),1.*(I>1)]
    for x in (1,2):
        c=q[:,0].conj()*q[:,x]
        o.extend([abs(c)**2,c.real,c.imag])
    return np.stack(o,axis=1)
def estimates(q):
    y=metrics(q)
    return dict(draws=len(q),mean=y.mean(axis=0),se=se(y),peak=abs(q).max())

def stats(kind):
    r=dict()
    with np.load(OUT/f'local_{kind}_0.npz') as h:
        a=h['accept'];p=h['pair'];q=h['q']
        r.update(accept=a.mean(axis=0),accept_se=se(a),mean_counts=h['count'].mean(axis=0),
                 pairs_only=p.mean(axis=0),visited_max=h['nodes'].max(),near=h['near'].sum(),
                 unconditioned=estimates(q[:,-1]),pair_conditioned=estimates(q[p[:,-1],-1]))
        r['cutoff']={}
        for j,t in enumerate(D):
            e=estimates(q[a[:,j],j])
            keep=a[:,-1]
            delta=q[keep,j]-q[keep,-1]
            e.update(rms_drift=np.sqrt(np.mean(abs(delta)**2,axis=0)),
                     worst_drift=abs(delta).max(axis=0),further_rejections=(a[:,j]&~keep).sum())
            r['cutoff'][str(t)]=e
    for n in FINITE:
        with np.load(OUT/f'local_{kind}_{n}.npz') as d:r[str(n)]=estimates(d['q'])
    return r

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('mode',choices=['test','theory','draw','stats'])
    ap.add_argument('--n',nargs='+',type=int,default=[0,*FINITE])
    ap.add_argument('--workers',type=int,default=1)
    args=ap.parse_args()
    assert 1<=args.workers<=8
    if args.mode=='test':
        for k in range(2):
            st=time.perf_counter()
            h=sample(k,100001,BATCH,stress=True)
            print('test',k,'accept',h['accept'].mean(axis=0),'nodes',h['nodes'].max(),
                  'secs',time.perf_counter()-st,flush=True)
            st=time.perf_counter()
            for b in range(10):sample(k,b+9000)
            print('timing secs per batch',(time.perf_counter()-st)/10,flush=True)
    if args.mode=='theory':
        r={}
        for k in range(2):
            r[k]=[]
            for nr,nt in [(6,24),(10,40),(16,64),(20,96)]:
                row=analytic(k,nr,nt)
                print(k,row,flush=True)
                r[k].append(row)
        with open(OUT/'local_analytic.json','w') as f:json.dump(r,f,default=tojson,indent=1)
    if args.mode=='draw':
        TMP.mkdir(exist_ok=True,parents=True)
        with mp.Pool(args.workers) as pool:
            for n in args.n:
                for k in range(2):
                    for j,path in enumerate(pool.imap_unordered(task,jobs(k,n))):
                        if j%16==0:print(k,n,j+1,time.strftime('%T'),flush=True)
                    aggregate(k,n)
    if args.mode=='stats':
        r={'names':NAMES,'R':D.tolist(),'offsets':X.tolist()}
        for k in [0,1]:r[k]=stats(k)
        with open(OUT/'local_stats.json','w') as f:json.dump(r,f,default=tojson,indent=1)

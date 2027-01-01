"""Program phases and small log errors using only the input bandwidth.
The field objective sees no cut spectrum, downstream data or paired response.
"""
from ensemble import np,OUT,TMP,get_seed,M,TF,draw,field,time,Path,argparse
from field import cvec,rvec,di,dd
from scipy.optimize import minimize
import ctypes as ct
MAX_DELTA=3.
DEN=6
LIMIT=70
CUT=26
lib=ct.CDLL(str(Path(__file__).with_name('libbandgrad.so').resolve()))
lib.band_grad.argtypes=[di,cvec,cvec,rvec,di,rvec,dd,cvec,cvec]
lib.band_grad.restype=di

def jac(z,zet,y,x,cutoff=CUT):
    z,zet,y,x=[np.ascontiguousarray(a,dtype=t) for a,t in zip((z,zet,y,x),('D','D','d','d'))]
    assert z.shape==zet.shape==y.shape and x.ndim==z.ndim==1
    q=np.empty(len(x),complex)
    J=np.empty((len(x),2*len(z)),complex)
    if lib.band_grad(len(z),z,zet,y,len(x),x,cutoff,q,J):raise RuntimeError('gradient')
    return q,J

def grid(n,den):
    return np.arange(-4*n*den,4*n*den)/(den*M)
def alter(zet,v):
    d,p=v.reshape(2,-1)
    return zet*np.exp(d+1j*p)
def missed(q,f):
    return np.fft.ifft(f*np.fft.fft(q))
def optimize(z,zet,y,k,variation=MAX_DELTA,den=DEN,limit=LIMIT,cutoff=CUT):
    n=len(z)
    x=grid(n,den)
    f=(abs(np.fft.fftfreq(len(x),1/(M*den))*2*np.pi)>k)
    v=np.zeros(2*n)
    # Continuous mass is fixed at all settings. Normalize by that fixed mass.
    mass=4*z.imag.sum()*M*den
    def objective(v):
        q,J=jac(z,alter(zet,v),y,x,cutoff)
        d=missed(q,f)
        return np.vdot(d,d).real/mass,(2/mass)*(d.conj()@J).real
    start=time.perf_counter()
    f0=objective(v)[0]
    r=minimize(objective,v,method='L-BFGS-B',jac=True,
        bounds=[(-variation,variation)]*n+[(None,None)]*n,
        options=dict(maxiter=limit,maxcor=10,gtol=1e-10,ftol=1e-12))
    if not np.isfinite(r.fun) or r.fun>f0+1e-9:raise RuntimeError('program')
    return alter(zet,r.x),np.array([r.nit,r.nfev,f0,r.fun,max(abs(r.x[:n])),max(abs(r.x[n:]))]),r.x
def errors(z,zet,y,k,den=24):
    q=field(z,zet,y,0.,grid(len(z),den))
    f=(abs(np.fft.fftfreq(len(q),1/(M*den))*2*np.pi)>k)
    return np.linalg.norm(missed(q,f))/np.linalg.norm(q),max(abs(q)),np.vdot(q,q).real/(den*M*4*z.imag.sum())-1
def test(n,j,k):
    z,zet,positions=draw(n,get_seed(n,j))
    y=positions[1][0]
    x=grid(n,DEN)
    t=time.time()
    q,J=jac(z,zet,y,x)
    print('N',n,'time',time.time()-t,'field max delta',abs(q-field(z,zet,y,0.,x)).max(),flush=True)
    rng=np.random.default_rng(384)
    for i in range(3):
        v=rng.normal(size=2*n)
        if i<2:v[i*n:(i+1)*n]=0.
        h=3e-5
        def qat(d):return field(z,alter(zet,v*d),y,0.,x)
        d=(qat(h)-qat(-h))/(2*h)
        e=np.linalg.norm(d-J@v)/np.linalg.norm(d)
        print('relative error',e)
        assert e<1e-5
    print('reference',errors(z,zet,y,k),flush=True)
    for delta in [0.,MAX_DELTA]:
        t=time.time()
        alt,m,v=optimize(z,zet,y,k,delta)
        print('program',delta,m,'test',errors(z,alt,y,k),'wall',time.time()-t,flush=True)
if __name__=='__main__':
    from pilot import K
    ap=argparse.ArgumentParser()
    ap.add_argument('--n',nargs='+',type=int,default=[32,128])
    ap.add_argument('--k',type=float,default=K)
    ap.add_argument('--j',type=int,default=0)
    args=ap.parse_args()
    for n in args.n:test(n,args.j,args.k)


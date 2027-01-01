"""Numerical design of compact linear interpolants with fixed discrete data."""
from ensemble import OUT, np, M, get_seed, draw, field, Path, time, argparse
import ctypes as ct
from scipy.linalg import qr

lib=ct.CDLL(str(Path(__file__).with_name('libdrive.so').resolve()))
iv=np.ctypeslib.ndpointer(np.int32,flags='C_CONTIGUOUS')
cv=np.ctypeslib.ndpointer(np.complex128,flags='C_CONTIGUOUS')
lib.shoot.argtypes=[ct.c_int,ct.c_int,cv,cv,cv,iv,cv,ct.c_double,ct.c_int,cv,cv]
lib.shoot.restype=None

def choose(z,zet,y,x):
    h=2*z.imag
    g=abs(z-z[:,None])
    np.fill_diagonal(g,1.)
    G=np.log(abs(z.conj()-z[:,None])/g)
    np.fill_diagonal(G,0.)
    s=-np.ones(len(z))
    cuts=np.full(len(z),-1,np.int32)
    for j,t in enumerate(x):
        raw=h*(t-y)-np.log(abs(zet))
        for step in range(len(z)*10):
            d=s*(raw-G@s)
            i=d.argmin()
            if d[i]>=0:break
            s[i]*=-1
            cuts[i]=j
    assert min(cuts)>0 and max(cuts)<len(x)-1
    logb=y*h+np.log(abs(zet))
    scale=(z.imag*x[-1]+.5*(logb-G.sum(axis=0)))/np.log(2)
    return cuts,np.rint(scale).astype(np.int32)

def factors(z,zet,y,scale):
    left=2.**(-scale)+0.j
    right=zet*np.exp(2*y*z.imag-scale*np.log(2.))
    return left,right

def evaljac(z,left,right,cuts,q,h,deg=24):
    n=len(z);m=len(q)-1
    f=np.zeros(2*n,complex)
    a=np.zeros((2*n,2*m+2),complex)
    lib.shoot(n,m,z,left,right,cuts,q,h,deg,f,a)
    j=np.stack([a.real,a.imag],axis=1).reshape(4*n,2*m+2)
    return f.view(float),j

def energy(q,h):
    y=q[:-1];v=q[1:]
    return h/3*np.sum(abs(y)**2+(y*v.conj()).real+abs(v)**2)

def run(n,dens,idx,sign,save):
    z,zet,coords=draw(n,get_seed(n,idx));y=coords[sign][0]
    m=6*n*dens;h=1/dens
    x=np.arange(-m//2,m//2+1)*h
    W=m*h
    a=field(z,zet,y,0,x)
    q=a.copy()
    q[1:-1]-=np.diff(q,n=2)/12
    q[[0,-1]]=0.
    cuts,scale=choose(z,zet,y,x)
    l,r=factors(z,zet,y,scale)
    print('N',n,'density',dens,'m',m,'i',idx,'arm',sign,'peak',max(abs(a)),
          'ends',abs(a[[0,-1]]),flush=True)
    base=[]
    for step in range(7):
        f,J=evaljac(z,l,r,cuts,q,h)
        v=J[:,2:-2]
        u=energy(q,h)-4*sum(z.imag)
        loss=abs(f).max()
        base.append([loss,u*W,np.linalg.norm(q-a)])
        print('step',step,'mismatch',loss,'energy gap * W',u*W,
            'condition',np.linalg.cond(v@v.T)**.5,'time',time.strftime('%T'),flush=True)
        if loss<1e-11: break
        t=v.T@np.linalg.solve(v@v.T,-f)
        q[1:-1]+=t.view(complex)
    f2,J2=evaljac(z,l,r,cuts,q,h,30)
    _,_,ind=qr(J2[:,2:-2],pivoting=True,mode='economic')
    select=ind[:len(f)]+2
    print('selected',len(select),'unique',len(np.unique(select//2)),
          'mismatch',max(abs(f2)),'diff',abs(f-f2).max(),'ijac max norm',
          np.linalg.norm(np.linalg.inv(J2[:,select]),np.inf),flush=True)
    if save:
        assert abs(f2).max()<1.e-8 and u*W<.25
        name='A' if sign==1 else 'B'
        suffix=f'_i{idx}' if idx else ''
        np.savez_compressed(OUT/f'drive_{n}_{name}{suffix}.npz',z=z,zet=zet,y=y,q=q,
            cuts=cuts,scale=scale,sel=select.astype(np.int32),h=h,i=idx,
            design=np.array(base))
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--n',type=int,default=32)
    ap.add_argument('--i',type=int,default=0)
    ap.add_argument('--dens',type=int,default=16)
    ap.add_argument('--save',action='store_true')
    ap.add_argument('--sign',type=int,nargs='+',default=[1,-1])
    args=ap.parse_args()
    for s in args.sign:run(args.n,args.dens,args.i,s,args.save)


"""Independent Bloch eigenvalue solver (no code or trial data from the material).  Transverse magnetic plane waves |g|_inf<=N in the fcc reciprocal
   lattice, exact voxel Fourier coefficients. rule=G : Galerkin with exact 1/eps (rigorous upper bounds for each eigenvalue, up to rounding);
   rule=I : eps compressed then inverted (the finite problem in NOTES section 2). LOBPCG with |q|^2 preconditioner."""
import sys, json, numpy as np, scipy.fft as sf, time
from scipy.sparse.linalg import lobpcg, LinearOperator
from fractions import Fraction as F
import warnings; warnings.filterwarnings("ignore")
case,matdir,N,rule,klist,W4=sys.argv[1],sys.argv[2],int(sys.argv[3]),sys.argv[4],sys.argv[5],int(sys.argv[6])
cfg=json.load(open(f"{matdir}/{case}/case.json")); R=cfg["R"]; n=float(F(cfg["index"])); y=n*n; a=cfg["a"]/2**24; b=cfg["b"]/2**24
s=float(F(cfg["second"])); t=float(F(cfg["threshold"]))
ang=2*np.pi*np.arange(R)/R; X,Y,Z=np.meshgrid(ang,ang,ang,indexing="ij",sparse=True)
p=[X+Y+Z,-X+Y+Z,X-Y+Z,X+Y-Z]
f=-np.cos(p[0])+np.cos(p[1])+np.cos(p[2])+np.cos(p[3])+s*sum(np.cos(2*q) for q in p)-t
mh=sf.fftn((f>0).astype(float),workers=W4).real/R**3
def labels(M):
    g=np.arange(-M,M+1); G=np.stack(np.meshgrid(g,g,g,indexing="ij"),-1).reshape(-1,3)
    return G[((G[:,0]-G[:,1])%2==0)&((G[:,0]-G[:,2])%2==0)]
g2=labels(2*N); ch=mh[g2[:,0]%R,g2[:,1]%R,g2[:,2]%R]*np.sinc(g2/R).prod(1); z0=(g2==0).all(1)
fac,base=((1/y-1),1.0) if rule=="G" else ((y-1),1.0)
co=fac*ch; co[z0]+=base
nf=2*sf.next_fast_len(2*N+1); shape=(nf,nf//2,nf//2)
def pos(g): return (g[:,0]%nf, ((g[:,1]-g[:,0])//2)%(nf//2), ((g[:,2]-g[:,0])//2)%(nf//2))
wp=np.zeros(shape); wp[pos(g2)]=co; what=sf.rfftn(wp,workers=W4)
G=labels(N); ix=pos(G); K=len(G)
def conv(v): # v (3,K)
    z=np.zeros((3,)+shape); z[(slice(None),)+ix]=v
    return sf.irfftn(sf.rfftn(z,axes=(1,2,3),workers=W4)*what,s=shape,axes=(1,2,3),workers=W4)[(slice(None),)+ix]
def Ainv(v):
    x=v/((1+y)/2); r=v-conv(x); pp=r.copy(); rr=(r*r).sum(); r0=(v*v).sum()
    for _ in range(40):
        if rr<1e-22*r0: break
        Ap=conv(pp); al=rr/(pp*Ap).sum(); x+=al*pp; r-=al*Ap; rn=(r*r).sum(); pp=r+rn/rr*pp; rr=rn
    return x
op=conv if rule=="G" else Ainv
def solve(k,m=7,tol=2e-7,X0=None):
    q=(G+k).T; q2=(q*q).sum(0); keep=q2>1e-12
    e=np.where(np.abs(q[0])<=np.abs(q[1]),1,0)
    h=np.zeros((3,K)); h[0]=(e==1); h[1]=(e==0)
    t1=np.cross(q.T,h.T).T; nn=np.sqrt((t1**2).sum(0)); t1=t1/np.where(nn>0,nn,1); t2=np.cross(q.T,t1.T).T; nn=np.sqrt((t2**2).sum(0)); t2=t2/np.where(nn>0,nn,1)
    c1=np.cross(q.T,t1.T).T; c2=np.cross(q.T,t2.T).T
    Kk=int(keep.sum())
    def mv(x):
        x=x.reshape(2,-1); xx=np.zeros((2,K)); xx[:,keep]=x
        v=op(c1*xx[0]+c2*xx[1]); return np.stack([(c1*v).sum(0),(c2*v).sum(0)])[:,keep].ravel()
    MM=lambda x:np.stack([mv(x[:,i]) for i in range(x.shape[1])],1) if x.ndim==2 else mv(x)
    L=LinearOperator((2*Kk,2*Kk),matvec=mv,matmat=MM,dtype=float)
    pc=1/np.tile(q2[keep]/2.5+.3,2); Pm=LinearOperator((2*Kk,2*Kk),matvec=lambda x:pc*x.ravel(),matmat=lambda x:pc[:,None]*x,dtype=float)
    rng=np.random.default_rng(0); X0=rng.standard_normal((2*Kk,m))*(pc**2)[:,None]
    w,v=lobpcg(L,X0,M=Pm,tol=tol,maxiter=60,largest=False)
    return np.sort(w)
named={"G":(0,0,0),"X":(1,0,0),"W":(1,.5,0),"U":(1,.25,.25),"L":(.5,.5,.5),"K":(.75,.75,0)}
def main():
    for name in klist.split(";"):
        k=np.array(named[name] if name in named else [float(u) for u in name.split(",")],float)
        t0=time.time(); w=solve(k)
        g0=(np.abs(k).max()==0)
        print("%s N=%d rule %s k=%-24s lam: %s | a=%.6f b=%.6f  %s | %.0fs"%(case,N,rule,name," ".join("%.6f"%x for x in w[:6]),a,b,
          ("lowest>b: %s"%(w[0]>b)) if g0 else ("lam2<a: %s  lam3>b: %s"%(w[1]<a,w[2]>b)),time.time()-t0),flush=True)
if __name__=="__main__": main()

"""Direct numerical test of the analytic inequalities (9),(11): compute S_N(lambda,k) itself (no trial fields) by solving the high-block
   stationarity equations in the plane-wave space |g|_inf<=N, N>=H, and compare with the certified lower bounds B_a, B_b from matrix.txt.
   Own geometry/moments; own FFT convolution on the fcc sublattice."""
import sys, json, numpy as np, scipy.fft as sf, time
from fractions import Fraction as F
case,matdir,work=sys.argv[1:4]; N=int(sys.argv[4]); klist=sys.argv[5]; W4=int(sys.argv[6])
cfg=json.load(open(f"{matdir}/{case}/case.json")); H,R,c=cfg["H"],cfg["R"],cfg["c"]; assert N>=H or klist.startswith("low")
n=float(F(cfg["index"])); y=n*n; a=cfg["a"]/2**24; b=cfg["b"]/2**24; s=float(F(cfg["second"])); t=float(F(cfg["threshold"]))
kA=np.array(cfg["kA"])/8; kB=np.array(cfg["kB"])/8
ang=2*np.pi*np.arange(R)/R; X,Y,Z=np.meshgrid(ang,ang,ang,indexing="ij",sparse=True)
p=[X+Y+Z,-X+Y+Z,X-Y+Z,X+Y-Z]
f=-np.cos(p[0])+np.cos(p[1])+np.cos(p[2])+np.cos(p[3])+s*sum(np.cos(2*q) for q in p)-t
mh=sf.fftn((f>0).astype(float),workers=W4).real/R**3
def labels(M):
    g=np.arange(-M,M+1); G=np.stack(np.meshgrid(g,g,g,indexing="ij"),-1).reshape(-1,3)
    return G[((G[:,0]-G[:,1])%2==0)&((G[:,0]-G[:,2])%2==0)]
g2=labels(2*N); eps=(y-1)*mh[g2[:,0]%R,g2[:,1]%R,g2[:,2]%R]*np.sinc(g2/R).prod(1); eps[(g2==0).all(1)]+=1
nf=2*sf.next_fast_len(2*N+1)
shape=(nf,nf//2,nf//2)
def pos(g): return (g[:,0]%nf, ((g[:,1]-g[:,0])//2)%(nf//2), ((g[:,2]-g[:,0])//2)%(nf//2))
wp=np.zeros(shape); wp[pos(g2)]=eps; what=sf.rfftn(wp,workers=W4)
G=labels(N); ix=pos(G); K=len(G)
low=[(0,0,0),(-2,0,0),(0,-2,0),(-1,-1,-1),(-1,-1,1),(-1,1,-1),(-1,1,1)]
li=np.array([np.where((G==np.array(l)).all(1))[0][0] for l in low]); hm=np.ones(K,bool); hm[li]=False
def A(v): # v: (m,3,K)
    out=np.empty_like(v)
    for i in range(v.shape[0]):
        z=np.zeros((3,)+shape); z[(slice(None),)+ix]=v[i]
        z=sf.irfftn(sf.rfftn(z,axes=(1,2,3),workers=W4)*what,s=shape,axes=(1,2,3),workers=W4)
        out[i]=z[(slice(None),)+ix]
    return out
ip=lambda u,v:u.reshape(u.shape[0],-1)@v.reshape(v.shape[0],-1).T
def schur(lam,k,tol=1e-9):
    q=(G+k).T; q2=(q**2).sum(0); mu=(1+y)/2
    CC=lambda v:q2*v-q*(q*v).sum(1,keepdims=True)
    # K0 = CC/lam - mu ; inverse: transverse 1/(q2/lam-mu), longitudinal -1/mu
    tr=np.where(hm,1/np.where(hm,q2/lam-mu,1),0)
    def K0i(v):
        L=np.where(q2>0,(q*v).sum(1,keepdims=True)/np.where(q2>0,q2,1),0)*q
        return (tr*(v-L)-L/mu)*hm
    U=np.zeros((21,3,K))
    for i in range(21): U[i,i%3,li[i//3]]=1
    AU=A(U); rhs=AU*hm
    # (CC/lam - A_hh) E = P_h A u ; Chebyshev-free: Anderson/GMRES per block is overkill, use plain iteration then Richardson with minimal residual (block) 
    E=K0i(rhs); hist=[]
    P=[];APs=[]
    for it in range(60):
        AF=A(E+U); r=(AF*hm-CC(E)/lam)      # residual of  A(u+E) - CC E/lam = 0  on high part
        res=np.sqrt((r**2).sum((1,2))).max(); hist.append(res)
        if res<tol: break
        dE=K0i(r)   # K0 dE = r
        # GCR acceleration per column
        KdE=(CC(dE)/lam-A(dE))*hm
        for (pp,kp) in zip(P,APs):
            al=(KdE*kp).sum((1,2),keepdims=True); dE=dE-al*pp; KdE=KdE-al*kp
        nr=np.sqrt((KdE**2).sum((1,2),keepdims=True)); dE/=nr; KdE/=nr
        P.append(dE); APs.append(KdE); P=P[-6:]; APs=APs[-6:]
        E=E+(r*KdE).sum((1,2),keepdims=True)*dE
    Jl=CC(E)/lam
    F0=U+E; AF=A(F0); CU=CC(U)
    S=ip(U,CU)/lam-ip(F0,AF)+ip(E,CC(E))/lam   # value of (7) with J=C_h E/lam ; second order accurate in the residual
    return (S+S.T)/2,it,res
raw=open(f"{work}/matrix.txt").read().split(); q0=0; polys=[]
for _ in range(2):
    sc=int(raw[q0]); q0+=1; den=sc<<136
    polys.append(np.array([float(F(int(v),den)) for v in raw[q0:q0+35*441]]).reshape(35,21,21)); q0+=35*441
ex=[(i,j,dd-i-j) for dd in range(5) for i in range(dd,-1,-1) for j in range(dd-i,-1,-1)]
ev=lambda Pm,dk: sum(Pm[r]*dk[0]**e[0]*dk[1]**e[1]*dk[2]**e[2] for r,e in enumerate(ex))
rng=np.random.default_rng(7); V=np.array([[0,0,0],[1,0,0],[1,.5,0],[1,.25,.25],[.5,.5,.5],[.75,.75,0]])
named={"G":[0,0,0],"X":V[1],"W":V[2],"U":V[3],"L":V[4],"K":V[5]}
for name in klist.replace("low","").split(","):
    k=np.array(named[name],float) if name in named else rng.dirichlet(np.ones(6)*.7)@V
    t0=time.time()
    Sa,ia,ra=schur(a,k); Sb,ib,rb=schur(b,k)
    da=-a*Sa-ev(polys[0],k-kA); db=b*Sb-ev(polys[1],k-kB)
    ea=np.linalg.eigvalsh(Sa); eb=np.linalg.eigvalsh(Sb); g0=2*(np.abs(k).max()==0)
    print("%s N=%d k=%s: n_-(S(a))=%d n_+(S(b))=%d  => bands below a: %d, bands <=b: %d | min eig[-aS-Ba]=%.3e  min eig[bS-Bb]=%.3e (both must be >=0) | eig9(S_a)=%.3e eig10(S_b)=%.3e | it %d/%d res %.1e/%.1e %.0fs"%(
      case,N,np.round(k,4),(ea<0).sum(),(eb>0).sum(),(ea<0).sum()-7-g0,(eb<=0).sum()-7-g0,np.linalg.eigvalsh(da).min(),np.linalg.eigvalsh(db).min(),ea[8],eb[9],ia,ib,ra,rb,time.time()-t0),flush=True)

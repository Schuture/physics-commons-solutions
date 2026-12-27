"""Independent floating-point evaluation of the right sides of voxel NOTES (9) and (11), written from the formulas
   (own geometry, own moments, own convolution). Compared with the exact polynomial matrices produced by proof.cpp."""
import sys, json, zlib, numpy as np, scipy.fft as sf, time
from fractions import Fraction as F
case=sys.argv[1]; matdir=sys.argv[2]; work=sys.argv[3]; nk=int(sys.argv[4]) if len(sys.argv)>4 else 4
cfg=json.load(open(f"{matdir}/{case}/case.json")); H,D,R,c=cfg["H"],cfg["D"],cfg["R"],cfg["c"]
n=float(F(cfg["index"])); y=n*n; a=cfg["a"]/2**24; b=cfg["b"]/2**24; s=float(F(cfg["second"])); t=float(F(cfg["threshold"]))
kA=np.array(cfg["kA"])/8; kB=np.array(cfg["kB"])/8
W4=4
t0=time.time()
# --- geometry and moments
ang=2*np.pi*np.arange(R)/R; X,Y,Z=np.meshgrid(ang,ang,ang,indexing="ij",sparse=True)
p=[X+Y+Z,-X+Y+Z,X-Y+Z,X+Y-Z]
f=-np.cos(p[0])+np.cos(p[1])+np.cos(p[2])+np.cos(p[3])+s*sum(np.cos(2*q) for q in p)-t
print(case,"min |f-t| over voxel centres:",np.abs(f).min(),"high voxels",int((f>0).sum()))
mk=(f>0).astype(float)
mh=sf.fftn(mk,workers=W4)/R**3; print("max imag DFT",np.abs(mh.imag).max()); mh=mh.real
M=2*H; g=np.arange(-M,M+1); snc=np.sinc(g/R)
eps=(y-1)*mh[np.ix_(g%R,g%R,g%R)]*snc[:,None,None]*snc[None,:,None]*snc[None,None,:]; eps[M,M,M]+=1
w=np.fromfile(f"{work}/eps.bin",dtype=np.int64).reshape((2*M+1,)*3)/2**31
G=np.meshgrid(g,g,g,indexing="ij"); par=((G[0]-G[1])%2==0)&((G[0]-G[2])%2==0)
print("moments: max |table - mine| * 2^31 =",np.abs(w-eps)[par].max()*2**31,"(claimed <1);  outside fcc reciprocal lattice max |mine| =",np.abs(eps[~par]).max(), " 111:",eps[M+1,M+1,M+1])
print("mean eps",eps[M,M,M],"expected",1+(y-1)*mk.mean())
# --- fields
h=np.arange(-H,H+1); g1,g2,g3=np.meshgrid(h,h,h,indexing="ij"); parH=((g1-g2)%2==0)&((g1-g3)%2==0); NH=int(parH.sum()); delta=NH/2**31
low=[(0,0,0),(-2,0,0),(0,-2,0),(-1,-1,-1),(-1,-1,1),(-1,1,-1),(-1,1,1)]
lowmask=np.zeros_like(parH)
for l in low: lowmask[tuple(np.array(l)+H)]=True
dm=np.arange(-D,D+1); d1,d2,d3=np.meshgrid(dm,dm,dm,indexing="ij"); parD=((d1-d2)%2==0)&((d1-d3)%2==0); ND=int(parD.sum())
def rd(fn): return np.frombuffer(zlib.decompress(open(f"{matdir}/{case}/{fn}","rb").read()),dtype="<i4")
def unpack(block,d):
    full=np.zeros((3,)+parH.shape)
    if d==0:
        for q in range(3): full[q][parH]=block[q*NH:(q+1)*NH]
    else:
        sl=slice(H-D,H+D+1)
        for q in range(3):
            tmp=np.zeros(parD.shape); tmp[parD]=block[q*ND:(q+1)*ND]; full[q][sl,sl,sl]=tmp
    return full
nf=sf.next_fast_len(4*H+1)
wpad=np.zeros((nf,)*3); idx=g%nf; wpad[np.ix_(idx,idx,idx)]=w   # 2H cube, needs nf>4H
what=sf.rfftn(wpad,workers=W4)
hi=h%nf
def Wap(v):  # v (...,2H+1^3)
    out=np.empty_like(v)
    for i in np.ndindex(v.shape[:-3]):
        z=np.zeros((nf,)*3); z[np.ix_(hi,hi,hi)]=v[i]
        out[i]=sf.irfftn(sf.rfftn(z,workers=W4)*what,s=(nf,)*3,workers=W4)[np.ix_(hi,hi,hi)]
    return out*parH
def load_mag():
    raw=rd("mag.z"); pos=0; dl=np.zeros((4,21,21)); J=[]
    for d in range(4):
        cnt=NH if d==0 else ND
        for j in range(21):
            dl[d,j]=raw[pos:pos+21]/2**25; pos+=21
            J.append((d,j,raw[pos:pos+3*cnt])); pos+=3*cnt
    assert pos==len(raw); return dl,J
def load_tr():
    raw=rd("trial.z"); pos=0; E=[];J=[]
    for d in range(4):
        cnt=NH if d==0 else ND
        for j in range(21):
            E.append((d,j,raw[pos:pos+3*cnt])); pos+=3*cnt
            J.append((d,j,raw[pos:pos+3*cnt])); pos+=3*cnt
    assert pos==len(raw); return E,J
def at(fields,dk,unit):
    out=np.zeros((21,3)+parH.shape); co=[1,*dk]
    for d,j,bl in fields: out[j]+=co[d]*unpack(bl,d)*unit
    return out
def cross(q,v): return np.stack([q[1]*v[:,2]-q[2]*v[:,1],q[2]*v[:,0]-q[0]*v[:,2],q[0]*v[:,1]-q[1]*v[:,0]],1)
ip=lambda u,v:u.reshape(21,-1)@v.reshape(21,-1).T
lowidx=[(q,)+tuple(np.array(l)+H) for l in low for q in range(3)]
def lowfield(mat): # mat[j,i]: column j entry i
    out=np.zeros((21,3)+parH.shape)
    for i,ix in enumerate(lowidx): out[(slice(None),)+ix]=mat[:,i]
    return out
def Cl(k):
    B=np.zeros((21,21))
    for l,gg in enumerate(low):
        q=np.array(gg)+k; B[3*l:3*l+3,3*l:3*l+3]=q@q*np.eye(3)-np.outer(q,q)
    return B
def Ba(k):
    dk=k-kA; q=[g1+k[0],g2+k[1],g3+k[2]]
    J=at(mJ,dk,8/2**25); dmat=ml[0]+dk[0]*ml[1]+dk[1]*ml[2]+dk[2]*ml[3]
    assert np.abs(J[:,:,lowmask]).max()==0
    DD=lowfield(dmat)-cross(q,J); WD=Wap(DD)
    dv=(q[0]*J[:,0]+q[1]*J[:,1]+q[2]*J[:,2])
    return -Cl(k)+a*(dmat+dmat.T)-a/y*((1+y+delta)*ip(DD,DD)-ip(DD,WD))+a*a*(ip(J,J)-3/8*ip(dv,dv))
def Bb(k):
    dk=k-kB; q=[g1+k[0],g2+k[1],g3+k[2]]
    E=at(tE,dk,2.0**-25); J=at(tJ,dk,2.0**-25)
    assert np.abs(J[:,:,lowmask]).max()==0 and np.abs(E[:,:,lowmask]).max()==0
    Fv=E+lowfield(np.eye(21)); WF=Wap(Fv); CE=cross(q,E)
    Re=-cross(q,J)-WF*(~lowmask); Rj=CE-b*J; tau=1/256
    eta=delta+33*c*delta**2+tau*delta*(y-1+delta)
    x=ip(J,CE); FF=ip(Fv,Fv); FW=ip(Fv,WF)
    return Cl(k)+b*(x+x.T-b*ip(J,J)-FW)-b*tau*((1+y)*FW-y*FF-ip(WF,WF))-b*eta*FF-33/32*b*c*ip(Re,Re)-c*ip(Rj,Rj)
# --- exact matrices
raw=open(f"{work}/matrix.txt").read().split(); pos=0; polys=[]
for _ in range(2):
    sc=int(raw[pos]); pos+=1; den=sc<<136
    polys.append(np.array([float(F(int(v),den)) for v in raw[pos:pos+35*441]]).reshape(35,21,21)); pos+=35*441
assert pos==len(raw)
ex=[(i,j,dd-i-j) for dd in range(5) for i in range(dd,-1,-1) for j in range(dd-i,-1,-1)]
def ev(P,dk): return sum(P[r]*dk[0]**e[0]*dk[1]**e[1]*dk[2]**e[2] for r,e in enumerate(ex))
ml,mJ=load_mag(); tE,tJ=load_tr()
rng=np.random.default_rng(1); V=np.array([[0,0,0],[1,0,0],[1,.5,0],[1,.25,.25],[.5,.5,.5],[.75,.75,0]])
ks=[V[2],V[4]]+[rng.dirichlet(np.ones(6))@V for _ in range(nk)]
for k in ks:
    A1=Ba(k); A2=ev(polys[0],k-kA); B1=Bb(k); B2=ev(polys[1],k-kB)
    print("k=%s  max|Ba mine-exact|=%.2e  max|Bb mine-exact|=%.2e   #pos Ba=%d (need>=9)  #pos Bb=%d (need>=12)   9th/12th largest eig: %.4e %.4e"%(np.round(k,4),np.abs(A1-A2).max(),np.abs(B1-B2).max(),(np.linalg.eigvalsh(A1)>0).sum(),(np.linalg.eigvalsh(B1)>0).sum(),np.linalg.eigvalsh(A1)[-9],np.linalg.eigvalsh(B1)[-12]),flush=True)
print("time",time.time()-t0)

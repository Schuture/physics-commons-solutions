"""MPB (independent, third-party) band computation on the primitive fcc cell. usage: mpb_run.py case matdir resolution mesh 'k;k;...' (k in cubic units, zone |k_x|<=1)"""
import sys, json, math, numpy as np, time
from fractions import Fraction as F
import meep as mp
from meep import mpb
case,matdir,res,mesh,klist=sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4]),sys.argv[5]
cfg=json.load(open(f"{matdir}/{case}/case.json")); R=cfg["R"]; n=float(F(cfg["index"])); a=cfg["a"]/2**24; b=cfg["b"]/2**24
s=float(F(cfg["second"])); t=float(F(cfg["threshold"]))
ang=2*np.pi*np.arange(R)/R; X,Y,Z=np.meshgrid(ang,ang,ang,indexing="ij",sparse=True)
p=[X+Y+Z,-X+Y+Z,X-Y+Z,X+Y-Z]
mask=(-np.cos(p[0])+np.cos(p[1])+np.cos(p[2])+np.cos(p[3])+s*sum(np.cos(2*q) for q in p)-t>0).tolist()
hi=mp.Medium(epsilon=n*n); lo=mp.Medium(epsilon=1.0)
lat=mp.Lattice(size=mp.Vector3(1,1,1),basis1=mp.Vector3(0,1,1),basis2=mp.Vector3(1,0,1),basis3=mp.Vector3(1,1,0),
               basis_size=mp.Vector3(math.sqrt(.5),math.sqrt(.5),math.sqrt(.5)))
def mat(v):   # v in lattice coordinates -> cubic coordinates in units of the cubic side
    x=(v.y+v.z)/2; y=(v.x+v.z)/2; z=(v.x+v.y)/2
    return hi if mask[int(math.floor(x*R+.5))%R][int(math.floor(y*R+.5))%R][int(math.floor(z*R+.5))%R] else lo
named={"G":(0,0,0),"X":(1,0,0),"W":(1,.5,0),"U":(1,.25,.25),"L":(.5,.5,.5),"K":(.75,.75,0)}
ks=[]; names=klist.split(";")
for q in names:
    k=named.get(q) or tuple(float(u) for u in q.split(","))
    ks.append(mp.Vector3((k[1]+k[2])/2,(k[0]+k[2])/2,(k[0]+k[1])/2))   # reciprocal-basis coordinates: k.a_i/(2pi)
ms=mpb.ModeSolver(geometry_lattice=lat,default_material=mat,resolution=res,mesh_size=mesh,num_bands=5,k_points=ks,tolerance=1e-8,deterministic=True)
mp.verbosity(0); ms.verbose=False
t0=time.time(); ms.run(); fr=ms.all_freqs
for q,w in zip(names,fr):
    lam=np.array(w)**2
    print("MPB",case,"res",res,"mesh",mesh,"k=",q,"lam=w^2:"," ".join("%.6f"%x for x in lam),"| a=%.6f b=%.6f"%(a,b),"lam2<a:",lam[1]<a,"lam3>b:",lam[2]>b)
print("time %.0f"%(time.time()-t0),flush=True)

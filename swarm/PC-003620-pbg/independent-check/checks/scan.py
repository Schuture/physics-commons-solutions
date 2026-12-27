"""Scan lam2 and lam3 over the irreducible wedge with the rigorous-upper-bound Galerkin rule at small N; report extremal k."""
import sys, runpy, numpy as np, itertools, time
case=sys.argv[1]; m=int(sys.argv[2]); sys.argv=["bands.py",case,sys.argv[3],"9","G","W","1"]
ns=runpy.run_path(sys.path_hook if False else __file__.replace("scan.py","bands.py"),run_name="lib")
solve=ns["solve"]; pts=[]
for i,j,l in itertools.product(range(m+1),repeat=3):
    k=np.array([i,j,l])/m
    if k[0]>=k[1]>=k[2] and k.sum()<=1.5+1e-12 and k.sum()>0: pts.append(k)
t0=time.time(); res=[]
for k in pts:
    w=solve(k,m=5,tol=1e-5); res.append((k,w[1],w[2]))
    if time.time()-t0>50: break
res2=sorted(res,key=lambda r:-r[1])[:5]; res3=sorted(res,key=lambda r:r[2])[:5]
print(case,"points",len(res),"of",len(pts)); print("  largest lam2:",[(r[0].round(4).tolist(),round(r[1],5)) for r in res2]); print("  smallest lam3:",[(r[0].round(4).tolist(),round(r[2],5)) for r in res3],flush=True)

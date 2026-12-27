"""Independent check of the Bernstein covers: own tree reader, exact leaf volumes, Bernstein coefficients from
   interpolation at the 35 points alpha/4 of each leaf (different from the polar-form subdivision of zone.cpp)."""
import sys, json, itertools, numpy as np
from fractions import Fraction as F
case,matdir,work,treefile=sys.argv[1:5]
cfg=json.load(open(f"{matdir}/{case}/case.json")); kc=[np.array(cfg["kA"])/8,np.array(cfg["kB"])/8]
raw=open(f"{work}/matrix.txt").read().split(); pos=0; polys=[]
for _ in range(2):
    sc=int(raw[pos]); pos+=1; den=sc<<136
    polys.append(np.array([float(F(int(v),den)) for v in raw[pos:pos+35*441]]).reshape(35,21,21)); pos+=35*441
assert pos==len(raw)
ex=np.array([(i,j,dd-i-j) for dd in range(5) for i in range(dd,-1,-1) for j in range(dd-i,-1,-1)])
al=np.array([t for t in itertools.product(range(5),repeat=4) if sum(t)==4]); assert len(al)==35
fact=[1,1,2,6,24]; mult=np.array([24/(fact[t[0]]*fact[t[1]]*fact[t[2]]*fact[t[3]]) for t in al])
xi=al/4.0
V=mult[None,:]*np.prod(xi[:,None,:]**al[None,:,:],axis=2); Vi=np.linalg.inv(V)   # values at nodes -> coefficients
print("interpolation inverse norm",np.abs(Vi).sum(1).max())
O=(0,0,0);X=(8,0,0);W=(8,4,0);U=(8,2,2);A=(4,4,4);K=(6,6,0)
roots=[(O,X,W,U),(O,W,U,A),(O,W,A,K)]
def vol6(t):
    e=[[t[i][q]-t[0][q] for q in range(3)] for i in (1,2,3)]
    return abs(e[0][0]*(e[1][1]*e[2][2]-e[1][2]*e[2][1])-e[0][1]*(e[1][0]*e[2][2]-e[1][2]*e[2][0])+e[0][2]*(e[1][0]*e[2][1]-e[1][1]*e[2][0]))
data=open(treefile,"rb").read(); p=0; tot=0
for side,r in ((0,9),(1,12)):
    leaves=[]
    for root in roots:
        stack=[(tuple(tuple(F(c,8) for c in v) for v in root),0)]; vs=F(0)
        while stack:
            t,dep=stack.pop(); h=data[p]; p+=1
            if h==0:
                Zm=np.frombuffer(data,dtype="<i4",count=21*r,offset=p).reshape(21,r)/2**24; p+=84*r
                leaves.append((t,Zm,dep)); vs+=vol6(t); continue
            lo,hi=h//4,h%4; assert 0<=lo<hi<4
            mid=tuple((u+v)/2 for u,v in zip(t[lo],t[hi]))
            c1=list(t); c1[lo]=mid; c2=list(t); c2[hi]=mid
            stack.append((tuple(c2),dep+1)); stack.append((tuple(c1),dep+1))   # first child (vertex lo replaced) is read first
        assert vs==vol6(tuple(tuple(F(c,8) for c in v) for v in root)), "leaf volumes do not add up"
    worst=1e9; wl=None; cond=0; mins=[]; maxerr=0.0; certified=0; u0=2.0**-53; g_=lambda n:n*u0/(1-n*u0)
    # exact inverse of the interpolation matrix is approximated by Vi; its defect is bounded by |Vi V - I|
    defect=np.abs(Vi@V-np.eye(35)).sum(1).max()+g_(80)*(np.abs(Vi)@np.abs(V)).sum(1).max(); assert defect<1e-10
    P=polys[side].reshape(35,441)
    for t,Zm,dep in leaves:
        T=np.array([[float(c) for c in v] for v in t]); pts=xi@T-kc[side]
        mon=np.prod(pts[:,None,:]**ex[None,:,:],axis=2)            # 35 x 35
        B=(Vi@mon@P).reshape(35,21,21)
        Rm=np.einsum("ai,nab,bj->nij",Zm,B,Zm); Rm=(Rm+Rm.transpose(0,2,1))/2
        ee=np.linalg.eigvalsh(Rm); e=ee.min(); mins.append(e)
        # error of B: gamma*(|Vi||mon||P|) + defect of Vi; error of Z^T B Z; error of the symmetric eigenvalue solver (generous)
        BA=(np.abs(Vi)@np.abs(mon)@np.abs(P)).reshape(35,21,21); EB=(g_(200)+2*defect*1.0)*BA
        ER=np.einsum("ai,nab,bj->nij",np.abs(Zm),EB+g_(100)*np.abs(B),np.abs(Zm))
        err=np.sqrt((ER**2).sum((1,2)))*1.01+1e-13*np.abs(ee).max(1)*r
        maxerr=max(maxerr,err.max()); certified+=bool((ee.min(1)>err).all())
        if e<worst: worst=e; wl=(T.mean(0),dep)
    print(case,"side",side,"rank",r,"leaves",len(leaves),"max depth",max(x[2] for x in leaves),"smallest eigenvalue over all leaves and all 35 coefficients: %.3e"%worst,"at centroid",np.round(wl[0],4),"depth",wl[1],
          " | max a-priori error bound %.2e"%maxerr," leaves certified positive beyond the error bound: %d/%d"%(certified,len(leaves)),flush=True)
    assert certified==len(leaves)
    tot+=len(leaves)
assert p==len(data); print("tree fully consumed, leaf volumes exact, total leaves",tot)

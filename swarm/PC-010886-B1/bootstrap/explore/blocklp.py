from firstlp import calc,pairs
import numpy as np
from math import comb
from scipy.optimize import linprog
from functools import cache
def jacobi(i,n): return np.array([0.]*i+[1.]+[0.]*(n-1-i))
def mult(x):
    v=np.arange(len(x))
    z=x/(2*v+1)
    return np.r_[0.,(z*(v+1))[:-1]]+np.r_[(z*v)[1:],0.]
@cache
def source(i,n):
    size=i+2*n+2
    p=jacobi(i,size)
    t0=p
    t1=mult(p)
    u0=np.zeros_like(p)
    u1=i*(mult(p)-jacobi(max(i-1,0),size))
    for _ in range(1,2*n):
        t0,t1=t1,2*mult(t1)-t0
        u0,u1=u1,2*mult(u1)-u0
    return 2*p+4*t1,4*u1
def spins(l,m):return range(max(0,l-2*m),l+2*m+1,2)
def coeff(l,x,m):
    c={(0,l):np.ones_like(x)}
    for j in range(1,m+1):
        for a in spins(l,j):
            den=4*j*x+2*j*(2*j-3)+a*(a+1)-l*(l+1)
            b=np.zeros_like(x)
            for t in range(j):
                for i in spins(l,t):
                    if abs(a-i)>2*(j-t):continue
                    u,v=source(i,j-t)
                    b+=c[t,i]*(u[a]*(x+2*t)+v[a])
            c[j,a]=b/den
            assert c[j,a].min()>=-1e-8
    return c
def block(l,x,p,order,m):
    q=(3-2*np.sqrt(2))**2
    return sum((q**t*w)[:,None]*calc(i,x+2*t,p,order) for (t,i),w in coeff(l,x,m).items())
def mat(p,gap,k,m,lmax=12,cutoffs=None):
    labels=[('id',0,0.)]
    vals=[calc(0,[0],p,k)]
    for l in range(0,lmax+1,2):
        s0=l+1 if l else gap
        s1=(cutoffs[l//2] if cutoffs is not None else 2*m+6)
        ds=np.r_[0:1:.03,1:3:.08,3:9:.125,9:20:.2]+s0
        ds=np.r_[ds[ds<s1],s1]
        if s0>s1:continue
        v=block(l,ds,p,k,m)
        vals.append(v)
        labels.extend(('block',l,t) for t in ds)
    for l in [*range(0,lmax+1,2),lmax+2,2*lmax,3*lmax,8*lmax,40*lmax]:
        st=max(l+1,2*m+1+(l==0)*(gap-1))
        if l<=lmax and cutoffs is not None:
            st=min(st,cutoffs[l//2])
        if l>lmax:
            ds=np.r_[1:1.4:.06,1.4:3:.125,3.:6:.25,10.,20.]*st
        else:
            ds=st+np.r_[0:1:.05,1:5:.15,5:20:.5,20:50:1,50.,100.,200.,1000.,1e5]
        vals.append(calc(l,ds,p,k))
        labels.extend(('tail',l,t) for t in ds)
    return labels,np.vstack(vals)
def feasible(p,k,m,gap=None,det=False,lmax=12,poles=1,fixid=False):
    if gap is None:gap=1+p/3
    pts,v=mat(p,gap,k,m,lmax)
    n,d=v.shape
    s=np.max(abs(v)*np.array([(4/(4+x[2]))**k for x in pts])[:,None],axis=0)
    M=v/s
    ws=np.max(abs(M),axis=1)
    M/=ws[:,None]
    res=linprog(np.r_[np.zeros(d),-1],A_ub=np.c_[-M,np.ones(len(M))],b_ub=np.zeros(len(M)),bounds=[(-1,1)]*d+[(None,None)],method='highs-ds',options={'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9,'time_limit':8})
    if not res.success:
        if det:print(res.message)
        return None
    if det:
        print(-res.fun)
        print('tight', [('%s%d'% (lab,l),round(float(t),3)) for j in np.where(res.ineqlin.marginals< -1e-9)[0] for lab,l,t in [pts[j]]])
        print('coeff',(res.x[:-1]/s).tolist())
    return -res.fun,res.x[:-1]/s
if __name__=='__main__':
 import sys
 if len(sys.argv)>1:
    feasible(float(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),det=True)
 else:
    for k,m in [(3,2),(5,2),(7,3),(9,4),(11,5),(13,6),(15,7)]:
        print('level',k,m)
        for p in [1.,1.005,1.01,1.015,1.02,1.025,1.03]:
            r=feasible(p,k,m)
            print(k,p,r and r[0])

import numpy as np
from scipy.optimize import linprog
def pairs(k):return [(m,d-m) for d in range(1,k+1,2) for m in range(d//2+1,d+1)]
def calc(l,s,p,k=7):
    wl=np.cumprod([1.]+[(i-.5)/i for i in range(1,max(l,k)+1)])
    w=wl[:l+1]*wl[l::-1]
    y=np.array(s)[:,None]+np.arange(-l,l+1,2)[None,:]
    y=y/np.sqrt(2)
    A=[np.ones_like(y)]
    for i in range(k):
        A.append(((y-(p/2+i))*A[-1]+y*sum(A[i-j]*wl[j] for j in range(1,i+1)))/(i+1))
    v=np.stack([(A[a]*A[b][:,::-1])@w for a,b in pairs(k)],1)
    return v
def lp(p,k,gap,lmax=32,spingap=1,det=False):
    pts=[]
    vs=[]
    for l in range(0,lmax+1,2):
        st=max(l+spingap,gap)
        ds=np.r_[0:5:.05,5:30:.25,30:80:1,100.,180.,1000.,1e5]+st
        v=calc(l,ds,p,k)
        vs.append(v)
        pts.extend((l,x) for x in ds)
    for l in [lmax*2, lmax*5, lmax*30, lmax*2000]:
        ds=l*np.r_[1:5:.05,5:10:.25]+spingap
        vs.append(calc(l,ds,p,k))
        pts.extend((l,x) for x in ds)
    mat=np.vstack(vs)
    scale=(np.array([5/(4+v[1]) for v in pts]))[:,None]**k
    mat=mat*scale
    norms=np.maximum(np.max(np.abs(mat),axis=0),.1)
    mat/=norms
    top=calc(0,[0],p,k)[0]/norms
    m=np.vstack([top,mat])
    m=m/np.max(np.abs(m),axis=1)[:,None]
    # Try A c >= 1 with min sup penalty
    d=m.shape[1]
    res=linprog(np.r_[np.zeros(d),-1],A_ub=np.c_[-m,np.ones(len(m))],b_ub=np.zeros(len(m)),bounds=[(-1,1)]*d+[(None,None)],options={'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9})
    if det:
        print(res.message)
        if res.success: print('coef',res.x[:-1]/norms,'tight',[([(-1,0)]+pts)[j] for j in np.where(res.ineqlin.marginals< -1e-8)[0]])
    if not res.success:return None
    return -res.fun,res.x[:-1]/norms
if __name__=='__main__':
 for k in [3,5,7,9,11,13,15]:
    for p in [1.0,1.005,1.01,1.02,1.03]:
        t=lp(p,k,1+p/3,det=k==5 and p==1.)
        print(k,p,t and t[0])

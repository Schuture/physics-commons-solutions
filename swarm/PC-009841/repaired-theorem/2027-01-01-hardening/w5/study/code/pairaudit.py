"""Compare the H.1 finite spectral law with sequential photon deletion.
Paired on n, the unread split l and prefix click count h. The negative
control (a clicked-site fourth moment) need not match under row rotations.
"""
import os
for name in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[name]='1'
import numpy as np
from optics import haar
from photon import photons
from prefix import draw
from truth import pilot,point,step,norm2
from time import monotonic
from multiprocessing import Pool

def summaries(U,S,pt,f):
    i=round(len(U)*f)
    mask=S.copy()
    mask[i:]=False
    w,row=pilot(U,S,pt,f,jmax=0)
    q=row['q0']
    z,r=step(U,S,pt,w,q,f,linear=True)
    mass=abs(w)**2/(len(U)*q)
    assert abs(q-r)<1e-9 and abs(mass.sum()-1)<1e-9
    return np.array([row['top'],row['second'],mass[mask].sum(),mass[i:].sum(),
                     np.sqrt(norm2(w-z)/q),len(U)*np.sum(mass[mask]**2)])

def one(args):
    cfg,index,j=args
    m,k,n,f,N=cfg
    i=round(m*f)
    b=m-i
    pt=point(k/m,n/k)
    assert f*pt.beta>1
    rng=np.random.default_rng([7010112,index,j])
    U=haar(rng,m,k)
    cnt,error=photons(rng,U,n)
    assert cnt is not None and cnt.sum()==n
    l=int(cnt[i:].sum())
    h=int(np.count_nonzero(cnt[:i]))
    first=summaries(U,cnt>0,pt,f)
    V,W=draw(rng,m,k,n,l,h,b,pt.om,return_rows=True)
    # Order prefix before unread. Left rotations inside these three
    # groups preserve the comparison statistics except for the control.
    p=np.r_[np.nonzero(W==1.)[0],np.nonzero(W==0.)[0],np.nonzero(W==pt.om)[0]]
    assert W[p[:i]].sum()==h and np.all(W[p[i:]]==pt.om)
    second=summaries(V[p],W[p]==1.,pt,f)
    return l,h,error,first,second

if __name__=='__main__':
    start=monotonic()
    configs=((50,2,2,.8,6400),(100,4,4,.8,6400),(200,8,8,.8,4800),
             (100,2,4,.9,6400),(200,4,8,.9,6400),(400,8,16,.9,4800),
             (100,2,12,.6,4000),(200,4,24,.6,4000))
    peak=[]
    with Pool(6) as pool:
        for i,cfg in enumerate(configs):
            m,k,n,f,N=cfg
            data=pool.map(one,((cfg,i,j) for j in range(N)),chunksize=8)
            l,h,error,P,T=map(np.array,zip(*data))
            diff=P-T
            se=diff.std(axis=0)/np.sqrt(N)
            z=diff.mean(axis=0)/se
            print('m k n f N',*cfg,'avg_l %.7g avg_h %.7g max_drift %.4g'%(l.mean(),h.mean(),max(error)))
            print('test direct rotated diff paired_se ratio')
            names='first2 second2 click unread residual control'.split()
            for j,s in enumerate(names):
                print(s,'%.8g %.8g %.6g %.6g %.4g'%(P[:,j].mean(),T[:,j].mean(),
                        diff[:,j].mean(),se[j],z[j]),flush=True)
            peak.append(max(abs(z[:-1])))
    print('max_abs_ratio_invariants %.6g'%max(peak),'seconds',round(monotonic()-start,1))

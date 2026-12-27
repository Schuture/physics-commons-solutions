"""Long basis search with adaptive rescaling. Not used by the verifier.
Arguments p_min*10^6 p_max*10^6 order M output [normalizing threshold]"""
import os
for v in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[v]='1'
import numpy as np
import precision as P
import refine
import highwide as high
from scipy.optimize import linprog
import sys,json
from pathlib import Path
from numpy import longdouble as wide
from numpy.polynomial import chebyshev as ch
np.set_printoptions(precision=5,suppress=False)

def charts(a,b,k,M):
    top=2*M+3
    gap=1+wide(a)/(3*10**6)
    for p in [a,b]:
        yield 'id',0,p,P.raw(0,[0],p,k)
        for label in ('block','tail'):
            for l in (range(0,top-1,2) if label=='block' else range(0,top+7,2)):
                n=max(54,2*k+25) if label=='block' else k
                lo=(l+1 if l else gap) if label=='block' else max(l+1,top)
                hi=top if label=='block' else wide(1.e6)
                sep=[x for x in (2.2,3.2,4.2,5.8,7.8,10.,13.,17.,22.,29.,37.,44.) if lo+.5<x<hi-2.] if l<=40 and label=='block' else []
                if sep:n=k+10
                t=(high.cosines(n)+1)*wide('.5')
                bounds=[lo]+sep+[hi]
                dd=[1/(t/(u+4)+(1-t)/(v+4))-4 for u,v in zip(bounds,bounds[1:])]
                w=P.raw(l,np.concatenate(dd),p,k,M if label=='block' else 0)
                for c,v,u in zip(np.split(w,len(dd),axis=1),bounds,bounds[1:]):
                    yield label,(l,v,u),p,c

def solve(a,b,k,M,threshold=1.e-6):
    eps=1.e-10
    dat=list(charts(a,b,k,M))
    deg=max(c.shape[1] for _,_,_,c in dat)-1
    use=(k+1)*(k+3)//8
    L=2*M+10
    H=[P.large(k,L,p) for p in [a,b]]
    raw_extra=H
    final=False
    def normalize(A):
        return A/np.max(abs(A),axis=1)[:,None]
    # Select a basis by whitening the normalized sample.
    data=np.vstack([v[0] for _,_,_,v in dat]+[x[0].reshape(-1,use) for x in H])
    s=np.max(abs(data),axis=0)
    U,S,Vt=np.linalg.svd(normalize(data/s),full_matrices=False)
    print('condition',float(S[0]/S[-1]),S[-6:],flush=True)
    W=np.asarray(Vt.T/np.maximum(S,S[0]*5.e-15)/s[:,None],dtype=np.float64)
    C=np.zeros((len(dat),deg+1,use),dtype=wide)
    for i,(_,_,_,w) in enumerate(dat):
        C[i,:w.shape[1]]=P.cheb(P.apply(w,W))
    extra=[P.cheb(P.cheb(P.apply(D,W)),1) for D in H]
    def rows(idx,xs):
        if np.ndim(idx):
            poly=ch.chebvander(np.asarray(xs,dtype=wide),deg)
            R=np.einsum('ia,iaj->ij',poly,C[np.array(idx)])
        else:
            R=ch.chebvander(np.asarray(xs,dtype=wide),deg)@C[idx]
        return R
    y0=[]
    for i,(lab,l,q,c) in enumerate(dat):
        if lab=='id':z=[1.]
        else:
            n=min(c.shape[1],k+1)
            z=high.cosines(n)
        y0.append(rows(i,z))
    for D in extra:
        xx,yy=np.meshgrid(high.cosines(k),high.cosines(k//3))
        y0.append(high.extract(D,yy.ravel(),xx.ravel()))
    A=normalize(np.vstack(y0)).astype(float)
    basis=np.eye(use,dtype=wide)
    def dim(i,x):
        lab,l,q,_=dat[i]
        if lab=="id": return (lab,0,0,q)
        l,lo,hi=l
        u=(1+x)*.5
        return lab,l,round(float(1/(u/(lo+4)+(1-u)/(hi+4))-4),6),q
    ng=1600
    grid=np.cos(np.arange(ng+1)*np.pi/ng)
    V=ch.chebvander(grid,deg)
    for it in range(120):
        for err in [eps,1.e-9]:
            res=linprog(np.r_[np.zeros(use),-1],A_ub=np.c_[-A,np.ones(len(A))],
                        b_ub=np.zeros(len(A)),bounds=[(-1,1)]*use+[(0,None)],
                        options=dict(primal_feasibility_tolerance=err,dual_feasibility_tolerance=err,
                                     time_limit=300,threads=1),method='highs-ds')
            if res.success:break
        if not res.success:
            print('LP failed',res.message,flush=True)
            return None
        margin=-res.fun
        if margin<1.e-11:
            print('no positive margin',margin,flush=True)
            return None
        z=basis@res.x[:-1]
        coeff=(C@z).astype(float)
        val=coeff@V.T
        if final:coeff=normalize(coeff)
        idx,t=np.where((val[:,1:-1]<=val[:,:-2])&(val[:,1:-1]<val[:,2:]))
        t+=1
        x=grid[t]
        deriv=ch.chebder(coeff,axis=1)
        sec=ch.chebder(deriv,axis=1)
        for _ in range(4):
            y=np.einsum('ia,ia->i',deriv[idx],ch.chebvander(x,deg-1))
            h=np.einsum('ia,ia->i',sec[idx],ch.chebvander(x,deg-2))
            x=np.clip(x-y/np.maximum(h,1.e-50),grid[t+1],grid[t-1])
        ids=np.arange(len(dat))
        idx=np.r_[idx,ids,ids]
        x=np.r_[x,-np.ones(len(dat)),np.ones(len(dat))]
        E=[rows(idx,x)]
        for D in extra:
            chart=(D@z).astype(float)
            if final:chart/=np.max(abs(chart))
            qq,xx=high.high_minima(chart)
            if len(qq)>600:
                qq=qq[:600];xx=xx[:600]
            E.append(high.extract(D,qq.astype(wide),xx.astype(wide)))
        B=normalize(np.vstack(E)@basis).astype(float)
        y=B@res.x[:-1]
        ii=np.argmin(y)
        bad=y<.30*margin
        print(it,len(A),'margin %.5g worst %.5g'%(margin,y[ii]),(dim(idx[ii],x[ii]) if ii<len(x) else 'large'),
                  'extra',np.count_nonzero(bad),flush=True)
        if not bad.any() and not final:
            print('recomputing chart values after basis change',flush=True)
            # Reform the analytic samples directly in these coordinates.
            newW=refine.times(refine.dd(W),refine.dd(basis),True)
            for i,(_,_,_,w) in enumerate(dat):
                C[i,:w.shape[1]]=P.cheb(refine.times(w,newW))
            extra=[P.cheb(P.cheb(refine.times(D,newW)),1) for D in raw_extra]
            basis=np.eye(use,dtype=wide)
            final=True
            threshold=0
            # Keep the approximate cuts, adding any new failing constraints.
            continue
        if not bad.any():
            return dict(a=a,b=b,k=k,M=M,L=L,gap=3*10**6+a,
                        weights=[refine.pull(newW,z)])
        slack=A@res.x[:-1]
        if it>=3 and margin<threshold and len(A)>use:
            H=A/np.maximum(slack[:,None],5*margin)
            U,sing,R=np.linalg.svd(H,full_matrices=False)
            Z=R.T/np.maximum(sing,sing[0]*5.e-5)
            A=normalize(A@Z)
            basis=basis@Z
            B=normalize(B@Z)
            print(" change of basis",sing[0]/sing[-1])
        A=A[slack<=max(100*margin,threshold*10)]
        A=np.vstack([A,B[bad]])
    return None
if __name__=="__main__":
    u,v,k,m=map(int,sys.argv[1:5])
    path=sys.argv[5]
    out=solve(u,v,k,m,*map(float,sys.argv[6:7]))
    if out:
        Path(path).write_text(json.dumps(out,separators=(',',':'))+'\n')
    else:sys.exit(1)


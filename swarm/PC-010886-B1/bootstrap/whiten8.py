"""Numerical search for a separating functional. The trusted check uses none of this.
Arguments p_min*10^6 p_max*10^6 order M output [affine, 0 or 1] [samples]."""
import os
for v in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[v]='1'
import numpy as np
import highwide as high
import sys, json
from scipy.optimize import linprog
from scipy.fft import dct
from pathlib import Path
sys.path.insert(0,str(Path(__file__).parent/'explore'))
from wideblocks import block, calc, pairs, wide
np.set_printoptions(precision=5,suppress=False)

def charts(a,b,k,M,Np,g=None):
    top=2*M+3
    gap=g or 1+a/3
    # Chebyshev interpolation in 1/(4+d) with a common positive rescaling.
    # The high-spin chart is only sampled here. See the trivariate certificate.
    for q in np.linspace(0,1,Np):
        p=a+q*(b-a)
        yield 'id',0,q,calc(0,[0],p,k)
        for label in ('block','tail'):
            for l in (range(0,top-1,2) if label=='block' else
                      range(0,top+7,2)):
                n=max(54,2*k+25) if label=='block' else k
                lo=(l+1 if l else gap) if label=='block' else max(l+1,top)
                hi=top if label=='block' else 1.e6
                sep=[x for x in (2.2,3.2,4.2,5.8,7.8,10.,13.,17.,22.,29.) if lo+.5<x<hi-2.] if l<=10 and label=='block' else []
                if sep:n=k+7
                t=(high.cosines(n)+1)*wide(".5")
                bounds=[lo]+sep+[hi]
                dd=[1/(t/(u+4)+(1-t)/(v+4))-4 for u,v in zip(bounds,bounds[1:])]
                d=np.concatenate(dd)
                if label=='block':v=block(l,d,p,k,M)
                else:v=calc(l,d,p,k)
                v*=(4/(d[:,None]+4))**k
                for c,lo,hi in zip(np.split(v,len(dd)),bounds,bounds[1:]):
                    C=dct(c,type=1,axis=0)/n
                    C[0]*=.5
                    C[n]*=.5
                    yield label,(l,lo,hi),q,C

def solve(a,b,k,M,aff=0,nq=2,g=None,quiet=False):
    eps=1.e-10
    if a==b:nq=1
    a=wide(round(a*1e6))/10**6; b=wide(round(b*1e6))/10**6
    dat=list(charts(a,b,k,M,nq,g))
    deg=max(len(c) for _,_,_,c in dat)-1
    use=(aff+1)*len(pairs(k))
    C=np.zeros((len(dat),deg+1,use),dtype=wide)
    for i,(lab,l,q,c) in enumerate(dat):
        C[i,:len(c)]=np.hstack([(1-q)*c,q*c]) if aff else c
    # Tighten a finite linear program by testing interior minima.
    def rows(idx,xs):
        if np.ndim(idx):
            poly=np.polynomial.chebyshev.chebvander(np.array(xs),deg)
            R=np.einsum('ia,iaj->ij',poly,C[np.array(idx)])
        else:
            R=np.polynomial.chebyshev.chebvander(xs,deg)@C[idx]
        return R
    y0=[]
    for i,(lab,l,q,c) in enumerate(dat):
        if lab=='id':z=[1.]
        else:
            n=(min(len(c),k+1) if lab=='block' else k+1)
            z=np.cos(np.arange(n+1)*np.pi/n)
        y0.append(rows(i,z))
    L=2*M+10
    extra=[]
    for q in np.linspace(0,1,nq):
        D=high.chart(k,L,a+(b-a)*q)
        if aff:D=np.concatenate([(1-q)*D,q*D],axis=-1)
        extra.append(D)
        xx,yy=np.meshgrid(high.cosines(k),high.cosines(k//3))
        y0.append(high.extract(D,yy.ravel(),xx.ravel()))
    A=np.vstack(y0)
    s=np.max(np.abs(A),axis=0)
    if aff:s=np.tile(s.reshape(2,-1).max(axis=0),2)
    A/=s
    def normalize(A):
        return A/np.max(abs(A),axis=1)[:,None]
    A=normalize(A)
    U,S,Vt=np.linalg.svd(A.astype(float),full_matrices=False)
    print('condition',float(S[0]/S[-1]),S[-6:])
    W=np.asarray(Vt.T/np.maximum(S,S[0]*1.e-11),dtype=wide)
    A=normalize(A@W).astype(float)
    # Evaluate in a fixed basis, then track a change of basis on the right.
    C=(C/s)@W
    extra=[(D/s)@W for D in extra]
    basis=np.eye(use,dtype=wide)
    # For increasing basis sizes the row transformation is essential.
    def dim(i,x):
        lab,l,q,_=dat[i]
        if lab=="id": return (lab,0,0,q)
        l,lo,hi=l
        u=(1+x)*.5
        return lab,l,round(1/(u/(lo+4)+(1-u)/(hi+4))-4,6),q
    ng=1600
    grid=np.cos(np.arange(ng+1)*np.pi/ng)
    V=np.polynomial.chebyshev.chebvander(grid,deg)
    for it in range(100):
        res=linprog(np.r_[np.zeros(use),-1],A_ub=np.c_[-A,np.ones(len(A))],
                    b_ub=np.zeros(len(A)),bounds=[(-1,1)]*use+[(0,None)],
                    options=dict(primal_feasibility_tolerance=eps,dual_feasibility_tolerance=eps,
                                 time_limit=45,threads=1),method='highs-ds')
        if not res.success:
            print('LP failed',res.message,flush=True)
            return None
        margin=-res.fun
        if margin<1.e-10:
            print('no positive margin',margin,flush=True)
            return None
        z=basis@res.x[:-1]
        u=(W@z)/s
        coeff=(C@z).astype(float)
        val=coeff@V.T
        idx,t=np.where((val[:,1:-1]<=val[:,:-2])&(val[:,1:-1]<val[:,2:]))
        t+=1
        x=grid[t]
        deriv=np.polynomial.chebyshev.chebder(coeff,axis=1)
        sec=np.polynomial.chebyshev.chebder(deriv,axis=1)
        for _ in range(4):
            y=np.einsum('ia,ia->i',deriv[idx],np.polynomial.chebyshev.chebvander(x,deg-1))
            h=np.einsum('ia,ia->i',sec[idx],np.polynomial.chebyshev.chebvander(x,deg-2))
            x=np.clip(x-y/np.maximum(h,1.e-50),grid[t+1],grid[t-1])
        ids=np.arange(len(dat))
        idx=np.r_[idx,ids,ids]
        x=np.r_[x,-np.ones(len(dat)),np.ones(len(dat))]
        E=[rows(idx,x)]
        for D in extra:
            qq,xx=high.high_minima((D@z).astype(float))
            if len(qq)>600:
                qq=qq[:600];xx=xx[:600]
            E.append(high.extract(D,qq,xx))
        B=normalize(np.vstack(E)@basis).astype(float)
        y=B@res.x[:-1]
        ii=np.argmin(y)
        bad=y<.36*margin
        if not quiet:
            print(it,len(A),'margin %.5g worst %.5g'%(margin,y[ii]),(dim(idx[ii],x[ii]) if ii<len(x) else 'large'),
                  'extra',np.count_nonzero(bad),flush=True)
        if not bad.any():
            rr=np.vstack(u.reshape(1+aff,-1))
            return dict(a=round(a*1e6),b=round(b*1e6),k=k,M=M,L=L,gap=round((g or (1+a/3))*3e6),
                        weights=[[wide(z).as_integer_ratio() for z in row] for row in rr])
        slack=A@res.x[:-1]
        if it>5 and margin<1.e-6 and len(A)>use:
            # Singular directions of the active inequalities are promoted.
            H=A/np.maximum(slack[:,None],5*margin)
            U,sing,R=np.linalg.svd(H,full_matrices=False)
            Z=R.T/np.maximum(sing,sing[0]*2.e-5)
            A=normalize(A@Z)
            basis=basis@Z
            B=normalize(B@Z)
            print(" change of basis",sing[0]/sing[-1])
        A=A[slack<=max(100*margin,1.e-5)]
        A=np.vstack([A,B[bad]])
    return None

if __name__=="__main__":
    u,v,k,m=map(int,sys.argv[1:5])
    path=sys.argv[5]
    out=solve(u/1e6,v/1e6,k,m,*map(int,sys.argv[6:8]))
    if out:
        Path(path).write_text(json.dumps(out,separators=(',',':'))+'\n')
    else:sys.exit(1)

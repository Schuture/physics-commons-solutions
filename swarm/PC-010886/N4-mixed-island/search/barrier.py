"""Primal feasibility heuristics. Only for searching."""
import numpy as np
import scipy.linalg as la
import scipy.linalg.blas as blas
import time


def precond(O,P,bs,wn=1):
    M=np.concatenate([O,P.reshape(-1,O.shape[-1])])
    end=[0]+list(range(bs,M.shape[1],bs))+[M.shape[1]]
    T=la.block_diag(*[np.linalg.inv(la.qr(M[:,i:j],mode='economic',check_finite=False)[1])
                      for i,j in zip(end,end[1:])])
    a,b=O@T,P@T
    r1=np.linalg.norm(a,axis=1)**wn
    r2=np.linalg.norm(b,axis=(1,2))**wn
    return (a/r1[:,None], b/r2[:,None,None],T,r1,r2)


def lo(v):
    a,b,c=v.T
    return ((a+c)-np.hypot(a-c,b))*.5


def mn(u,v):
    return min(u.min(initial=np.inf),lo(v).min(initial=np.inf))


def wh(sumU,sumV):
    # transforms symmetric PSD constraints (a,b,c) -> (a,b/sqrt(2),c)
    n=len(sumV)
    h=np.zeros((n,3,3))
    a,b,c=sumV.T
    a=a+1
    c=c+1
    k=(b*.5)/a
    d=c-k*b*.5
    h[:,0,0]=1/a
    h[:,1,1]=1/np.sqrt(2*a*d)
    h[:,1,0]=-2*k*h[:,1,1]
    h[:,2,2]=1/d
    h[:,2,0]=k*k/d
    h[:,2,1]=-k/d
    return 1/(sumU+1),h


def lsq(W,rhs,qr=False):
    d=W.shape[1]
    if not qr:
        r=blas.dsyrk(1.,W.T,lower=0)
        y,flag=la.lapack.dpotrf(r, lower=0,overwrite_a=True, clean=True)
        if flag==0 and min(np.diag(y))>1e-4*max(np.diag(y)):
            v=la.cho_solve((y,False),W.T@rhs, check_finite=False)
            return v,None
    Q,R=la.qr(W,mode='economic',check_finite=False)
    z=la.solve_triangular(R, np.eye(d),check_finite=False)
    return z@(Q.T@rhs),z


def hunt(a,b,maxit=80,verbose=0,pre_freq=8,start=None,stepsize=.78,targ=0.,timeout=60):
    p=len(a)
    q=len(b)
    d=a.shape[1]
    b=b.reshape(q,3,d)
    rhs=np.r_[np.ones(p),np.tile([1.,0.,1.],q)]
    M=np.r_[a,b.reshape(-1,d)]
    work=np.empty_like(M)
    scl=np.eye(d)
    x=np.zeros(d) if start is None else start.copy()
    t=time.perf_counter()
    for it in range(maxit):
        z=M@x
        u,v=z[:p],z[p:].reshape(-1,3)
        m=mn(u,v)
        if m<=-1:
            x*=(-.9/m)
            continue
        if m>targ or time.perf_counter()-t>timeout:break
        ru,rv=wh(u,v)
        np.multiply(a,ru[:,None],out=work[:p])
        np.matmul(rv,b,out=work[p:].reshape(-1,3,d))
        dx,H=lsq(work,rhs,pre_freq>0 and it%pre_freq==0)
        w=work@dx
        dw=w[p:].reshape(-1,3).copy()
        dw[:,1]*=np.sqrt(2)
        dec=mn(w[:p],dw)
        step=1 if dec>-stepsize else stepsize/(-dec)
        if verbose:print('  %2d%s log-size %.2f min %.5g gain %.3g step %.3f'%(it,'+' if H is not None else ' ',np.log10(max(1,z.max())),m,np.linalg.norm(w)/np.linalg.norm(rhs),step))
        if np.linalg.norm(w)<.00001 and m<0:break
        x+=dx*step
        if H is not None:
            x=la.solve(H,x,check_finite=False)
            scl=scl@H
            M=M@H
            a=M[:p]
            b=M[p:].reshape(-1,3,d)
    return scl@x,m,it,time.perf_counter()-t


def solve(O,P,verbose=0,wn=1,**kwargs):
    t=time.perf_counter()
    a,b,T,*_=precond(O,P,O.shape[-1]//5,wn)
    y,m,it,dur=hunt(a,b,verbose=verbose,**kwargs)
    d=np.linalg.norm(y)
    y/=d
    alpha=T@y
    res=mn(a@y,b@y)
    print('Min',m,'it',it,'time',round(time.perf_counter()-t,4),'obj',res,'real',mn(O@alpha,P@alpha),'norm',np.linalg.norm(alpha),flush=True)
    return alpha
if __name__=='__main__':
    from explore import make
    for L,K in [(9,21),(11,23),(13,26),(15,29),(17,31)]:
        for s,e in [(.525,1.4),(.5187,1.4165),(.518149,1.412625)]:
            print(L,s,e)
            O,P,debug=make(L,K,s,e,.38,1,6)
            a=solve(O,P,verbose=L==11 and s==.5187)

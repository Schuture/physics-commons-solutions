"""Tiny-block SDP search using the Nesterov-Todd direction, with trace normalization.
Standalone numerical accelerator for exploration. All claims use verify.py.
"""
import numpy as np
import scipy.linalg as la
import scipy.linalg.blas as blas
import math,time
from barrier import precond,mn
root2=math.sqrt(2)


def eigs(a):
    t=a[:,0]+a[:,2]
    d=np.hypot(a[:,0]-a[:,2],root2*a[:,1])
    return .5*(t-d),.5*(t+d)


def prod(a,b):
    out=a*b
    out[:,[0,2]]+=out[:,1,None]*.5
    out[:,1]=.5*(a[:,1]*(b[:,0]+b[:,2])+b[:,1]*(a[:,0]+a[:,2]))
    return out


def congr(t):
    # returns M with M [a,b*sqrt2,c] = coords of T S T^t
    a,b,c,d=t
    return np.array([[a*a,root2*a*b,b*b],[root2*a*c,a*d+b*c,root2*b*d],
                     [c*c,root2*c*d,d*d]]).transpose(2,0,1)


def scale(S,X,p,q):
    # compute D S D^t and D^{-t} X D^{-1} equal to diagonal V
    v=np.empty_like(S)
    d=np.empty(p)
    v[:p]=np.sqrt(X[:p]*S[:p])
    d[:]=v[:p]/S[:p]
    a,b,c=S[p:].reshape(-1,3).T
    a=np.sqrt(a)
    b=b/(root2*a)
    c=np.sqrt(c-b*b)
    # L=[[a,0],[b,c]]
    l,r,h=X[p:].reshape(-1,3).T
    f=a*a*l+root2*a*b*r+b*b*h
    g=c*(a*r/root2+b*h)
    w=c*c*h
    # Q=[[cos,-sin],[sin,cos]]
    phi=.5*np.arctan2(2*g,f-w)
    co,si=np.cos(phi),np.sin(phi)
    x=np.sqrt(f*co*co+2*g*si*co+w*si*si)
    y=np.sqrt(f*si*si-2*g*si*co+w*co*co)
    v[p:]=np.stack([x,np.zeros(q),y],axis=1).ravel()
    u,z=np.sqrt(x),np.sqrt(y)
    D=congr((u*(co-si*b/c)/a,u*si/c,-z*(si+co*b/c)/a,z*co/c))
    J=congr((a*co/u,-a*si/z,(b*co+c*si)/u,(-b*si+c*co)/z))
    return v,d,D,J


def whit(v,p):
    a,b,c=v[p:].reshape(-1,3).T
    w=np.empty_like(v)
    w[:p]=1/v[:p]
    w[p:]=np.stack([1/a,1/np.sqrt(a*c),1/c],axis=1).ravel()
    return w


def step(u,p,beta=1):
    a=u[p:].reshape(-1,3)
    m=min(u[:p].min(initial=1),eigs(a)[0].min(initial=1))
    return 1 if m>=-beta else -beta/m


def factor(W,force=False,tol=1e-5):
    if not force:
        h=blas.dsyrk(1.,W.T,lower=0)
        r,i=la.lapack.dpotrf(h,lower=0,overwrite_a=True,clean=True)
        if not i:
            diag=np.diag(r)
            if diag.min()>diag.max()*tol:
                return r,False
    return la.qr(W,mode='r',check_finite=False,overwrite_a=False)[0][:W.shape[1]],True


def start(a,b,weights=None):
    p,d=a.shape
    q=len(b)
    n=p+2*q
    G=np.vstack([a,b.reshape(-1,d)])
    G[p+1::3]*=1/root2
    idn=np.ones(len(G)); idn[p+1::3]=0
    base=idn/n if weights is None else weights
    g=base@G
    # direction dx ∈ R^d, dt = g^T dx
    A=G-idn[:,None]*g[None,:]
    return A,idn,g


def warm_start(A,Id,g,x0,p,q,warmmix,warmshift,warmmax):
    # Shift an earlier solution back into the cone. Insert a multiple
    # of the inverse slack in the old dual and give new cuts room to move.
    x,up,uq=x0
    if len(up)>p or len(uq)>3*q:return None
    ax=A@x
    d=max(-ax[:p].min(),-eigs(ax[p:].reshape(-1,3))[0].min(initial=0))
    err=d-g@x
    if d<=0 or err>warmmax*d or not np.isfinite(d):return None
    margin=max(warmshift*err,d*1.e-12)
    x=x/(d+margin)
    S=Id+A@x
    a,b,c=S[p:].reshape(-1,3).T
    det=a*c-.5*b*b
    if min(S[:p].min(),a.min(initial=1.),det.min(initial=1.))<=0:return None
    Z=np.empty_like(Id)
    Z[:p]=1/S[:p]
    Z[p:]=np.stack([c/det,-b/det,a/det],axis=1).ravel()
    X=Z*((1-warmmix)/(Z@Id))
    X[:len(up)]+=up*warmmix
    X[p:p+len(uq)]+=uq*warmmix
    if not np.isfinite(X).all():return None
    return S,X,x


def maximize(a,b,verbose=0,maxit=60,tol=5e-4,goal=1.e-15,beta=.92,x0=None,weights=None,extra=0,qr=0,
             warmout=None,warmmix=.67,warmshift=.4,warmmax=.1):
    p,d=a.shape
    q=len(b)
    n=p+2*q
    A,Id,g=start(a,b,weights)
    T=np.eye(d)
    S=Id.copy()
    X=S/n
    x=np.zeros(d)
    W=np.empty_like(A)
    t=time.perf_counter()
    mv=-1
    if x0 is not None:
        init=warm_start(A,Id,g,x0,p,q,warmmix,warmshift,warmmax)
        if init is not None:
            S,X,x=init
            mv=g@x-1
    best=None
    best_score=-1e20
    its=0
    while True:
        mu=S@X/n
        if not np.isfinite(mu): break
        its+=1
        if its>maxit: break
        v,r,D,J=scale(S,X,p,q)
        np.multiply(A[:p],r[:,None],out=W[:p])
        np.matmul(D,A[p:].reshape(-1,3,d),out=W[p:].reshape(-1,3,d))
        H,use_qr=factor(W,qr==1 or (qr>1 and its%qr==1))
        def linsolve(b):
            return la.cho_solve((H,False),b,check_finite=False)
        # one predictor step
        ds=W@linsolve(g)
        dx=-v-ds
        inv=whit(v,p)
        ap=step(ds*inv,p)
        ad=step(dx*inv,p)
        aff=(v+ap*ds)@(v+ad*dx)/n
        sigma=max(.001,min(.7,(aff/mu)**3))
        rhs=sigma*mu*Id
        rhs[:p]-=ds[:p]*dx[:p]
        rhs[p:]-=prod(ds[p:].reshape(-1,3),dx[p:].reshape(-1,3)).ravel()
        z,y,w=v[p:].reshape(-1,3).T
        rhs*=inv
        rhs[p+1::3]*=2*np.sqrt(z*w)/(z+w)
        dy=linsolve(g+W.T@rhs)
        ds=W@dy
        dx=rhs-v-ds
        ap=step(ds*inv,p,beta)
        ad=step(dx*inv,p,beta)
        if verbose:
            print('%2d%s t %9.3g gap %9.3g ap %5.3f ad %5.3f sig %5.3f pmin %.3g raw %.3g'%(its,'+' if use_qr else ' ',mv,mu*n,ap,ad,sigma,min(eigs(S[p:].reshape(-1,3))[0].min(initial=1),S[:p].min(initial=1)),best_score))
        du=T@dy
        mv+=ap*g@dy
        x+=ap*du
        S+=ap*(A@dy)
        X[:p]+=ad*r*dx[:p]
        X[p:]+=ad*np.einsum('ijk,ij->ik',D,dx[p:].reshape(-1,3)).ravel()
        if use_qr:
            R=la.solve_triangular(H,np.eye(d),check_finite=False)
            A=A@R
            T=T@R
            g=g@R
        if mv>0 or mu*n<1.e-6 or its>=maxit:
            zz=np.linalg.norm(x)
            raw=mn(a@x,b@x)
            val=raw/zz if zz else -1
            if val>best_score and np.isfinite(val):
                best_score=val;best=x.copy()
                if warmout is not None:
                    warmout[:]=[best,X[:p].copy(),X[p:].copy()]
            if raw>goal*zz and raw>tol*mu*n:
                if extra<=0: break
                extra-=1
            if mu*n<goal*zz*.01:break
            if mu*n<abs(raw)*1.e-3 and raw<0:break
        if not np.isfinite(mv):break
    return best if best is not None else x,best_score,its,time.perf_counter()-t


def solve(O,P,verbose=0,wn=1,**kwargs):
    t=time.perf_counter()
    a,b,T,*_=precond(O,P,O.shape[-1]//5,wn)
    with np.errstate(all='ignore'):
        y,m,it,dur=maximize(a,b,verbose=verbose,**kwargs)
    d=np.linalg.norm(y)
    y/=d
    alpha=T@y
    res=mn(a@y,b@y)
    print('it',it,'time',round(time.perf_counter()-t,4),'obj',res,'real',mn(O@alpha,P@alpha),'norm',np.linalg.norm(alpha),flush=True)
    return alpha
if __name__=='__main__':
    from explore import make
    for L,K in [(9,21),(11,23),(13,26),(15,29),(17,31)]:
        for s,e in [(.525,1.4),(.5187,1.4165),(.518149,1.412625)]:
            print(L,s,e)
            O,P,debug=make(L,K,s,e,.38,1,6)
            a=solve(O,P,verbose=L==13 and s==.5187,extra=2)

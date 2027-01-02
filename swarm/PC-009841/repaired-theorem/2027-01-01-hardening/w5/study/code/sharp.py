"""F9 dark-column lower bound. Conditional Haar isometry at the same record
as the G.2 counterexample. Test only one column on disjoint supported pairs."""
import numpy as np
from large import reference
from optics import cp,cn,realify

def sample(params,seed):
    a,nu,m=params
    rng=np.random.default_rng(seed)
    pt,k,w,click,B,Y,X,O,D,ai,L,st,M,x,Bs=reference(*params)
    C=cn(rng,(m,k-1))
    C-=O@(O.T@C)
    Q,T=np.linalg.qr(C)
    Q*=np.sign(T.diagonal().real)
    del C,T
    U=np.c_[O,Q[:,0]]@X.conj().T
    Q[:,0]=U[:,1]
    V=realify(np.c_[U[:,0],Q])
    del Q
    delta=np.tile(1/L[:2]-1/L[2],k)
    W=V*ai[:,None]
    core=V.T@W+np.diag(1/delta)
    y=-W@np.linalg.solve(core,W[0])
    del core,W
    y[0]+=ai[0]
    rhs=np.zeros(2*m); rhs[0]=1.
    resid=np.linalg.norm(y/ai+V@(delta*(V.T@y))-rhs)
    nh=sum(~click)
    x=cp(y)[:nh].copy()
    d=w[:nh]
    assert d[0]==0 and not np.any(click[:nh])
    x-=d*(d@x)/(d@d)
    col=np.linalg.norm(x)
    single=abs(x[0])
    x[0]=0.
    ynorm=np.linalg.norm(x)
    l=1/(1/min(abs(L))+st['c']+1/st['a'])
    N=(nh-1)//2
    P=np.arange(1,2*N+1,2)
    # Within each pair use a direction orthogonal to the dark list.
    vals=abs((d[P+1]*x[P]-d[P]*x[P+1])/np.hypot(d[P],d[P+1]))**2
    assert len(vals)==N and np.sum(vals)<ynorm**2*(1+1e-11)
    sorted_sum=np.cumsum(np.sort(vals)[::-1])
    b=nh-1
    o=dict(dimension=b,N=N,norm=col,ynorm=ynorm,single=single,
           ell=l,small=float(col<l/np.sqrt(2)),solve_err=resid)
    # Sum of r largest among N chosen orthogonal complex coordinates in
    # dimension b-1, divided by the full squared norm.
    harmonic=np.cumsum(1./np.arange(1,N+1))
    for label,r in [('three',1),('small',max(1,m//500)),('one',max(1,m//100)),('two',max(1,m//50))]:
        g=sorted_sum[r-1]
        pred=r*(1+harmonic[-1]-harmonic[r-1])/(b-1)
        delta=(1+2*r)/m
        lower=np.sqrt(single**2+g)
        o.update({label+'_frac':delta,label+'_r':r,label+'_mean':g/ynorm**2,
                  label+'_pred':pred,label+'_test':g/ynorm**2/pred,
                  label+'_lower':lower,label+'_scaled':lower/np.sqrt(delta*np.log(1/delta))})
    return o

def design():
    for m,n in ((50,1800),(100,1800),(200,1600),(400,1400),(800,1024),
                (1600,640),(3200,360),(6400,160)):
        yield n,(.1,1.,m)

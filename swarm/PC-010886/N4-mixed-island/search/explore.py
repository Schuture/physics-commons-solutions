"""Numerical experiments. No certification here."""
from blocks import *
import scipy.linalg as sla
import scipy.sparse as sp
import clarabel, time, sys

@lru_cache(None)
def grid(l,K,step):
    D0 = 3 if not l else l+1
    # logarithmic grid with tighter spacing near the threshold
    n = int(np.ceil((K-D0)/step))
    return D0+(K-D0)*np.linspace(0,1,n+1)**1.6
@lru_cache(80)
def reg(L,K,step,q,odd):
    entries = []
    for l in range(0,K-1,1 if odd else 2):
        D = grid(l,K,step)
        N = K-(l+1 if l else 3)-1
        if odd and N==0: N=1
        B=radial(l,D,q,N)
        M = moments(L,l,D,q,N,B)
        if odd:
            B[1::2]*=-1
            M=np.hstack([M,moments(L,l,D,q,N,B)])
        if odd and l:
            M /= (D-l-1+.15)[:,None]
        entries.append((np.full(len(D),l),D,M))
    return [np.concatenate(arg,axis=0) for arg in zip(*entries)]

def make(L,K,s,e,step=.25,split=1,sc=5,ratio=None,exp=1):
    even,odd = reg(L,K,step,0,False), reg(L,K,step,(e-s)**2,True)
    h=(s+e)/2
    n=len(derivs(L,1))
    tailrows = tail(L,K,split)
    def rescale(M,D):
        return M/(1+D[:,None]/sc)**(L*exp)
    def build(info,par):
        ell,D,M = info
        signs = 1-2*(ell%2)
        X = [rescale(M,D)]
        for sign in ([1,-1] if par else [1]):
            X.append((np.hstack([tailrows,tailrows]) if par else tailrows)*(K/sc)**(-L*exp))
            signs=np.r_[signs,np.full(len(tailrows),sign)]
        return np.concatenate(X),signs
    ML,sgn = build(odd,1)
    MR,_ = build(even,0)
    eps = moments(L,0,[e],0,K-2)[0]
    bs=radial(0,[s],(e-s)**2,K-1)
    sig = moments(L,0,[s],(e-s)**2,K-1,bs)[0]*(4*R)**(s-e)
    bs[1::2]*=-1
    alt = moments(L,0,[s],(e-s)**2,K-1,bs)[0]*(4*R)**(s-e)
    MR = np.vstack([np.eye(1,len(eps)),eps,MR])
    ML,MT = np.hsplit(np.vstack([np.r_[sig,alt],ML]),2)
    H,C = kernel(L,h)
    A,B = kernel(L,s)[1],kernel(L,e)[1]
    a=MR@A
    b=MR@B
    c=MR@C
    d=ML@C
    f=MR@H
    g=ML@H
    nvar=n*4+H.shape[1]
    I=np.eye(nvar,dtype=F)
    ia,ib,ic,id,ih=np.split(I,[n,2*n,3*n,4*n])
    def embed(mat,Y,n0):
        mat[:,n0:n0+Y.shape[1]]=Y
    # P shape m,3,d; (a,2b,c)
    P = np.zeros((len(MR),3,nvar),dtype=F)
    embed(P[:,0],a,0); embed(P[:,2],b,n); embed(P[:,1],c,n*2); embed(P[:,1],f,n*4)
    O = np.zeros((len(ML),nvar),dtype=F)
    embed(O,d,n*2); embed(O,(MT@C)*np.r_[1,sgn][:,None],n*3); embed(O,-g,n*4)
    P[1,0]+=O[0]
    unit = P[0].sum(axis=0)
    spec = P[1].copy()
    if ratio is not None:
        temp = np.atleast_1d(ratio).astype(F)
        S = np.stack((np.ones_like(temp),temp,temp**2),axis=-1)@spec / (1+temp[:,None]**2)
        P=P[2:]; O=np.vstack([unit,S,O[1:]])
    else:
        P=P[1:]; O[0]=unit
    debug=(even,odd,unit,spec)
    return np.array(O,float),np.array(P,float),debug

def solve(O,P,verbose=False,block=0,wn=1.,norm=1,opts=None,mode=0):
    d=O.shape[-1]
    M=np.concatenate([O,P.reshape(-1,d)])
    if block:
        offs=[0,block,2*block,3*block,4*block,d]
        T = sla.block_diag(*[np.linalg.inv(sla.qr(M[:,i:j],mode='r',check_finite=False)[0][:j-i]) for i,j in zip(offs,offs[1:])])
    else:
        T=np.linalg.inv(sla.qr(M,mode='r',check_finite=False)[0][:d])
    a,b=O@T,P@T
    r1=np.linalg.norm(a,axis=1)**wn
    r2=np.linalg.norm(b,axis=(1,2))**wn
    a/=r1[:,None]
    b/=r2[:,None,None]
    # maximise margin vs generic vector
    c=np.zeros(d+1)
    if mode==0:
        c[-1]=-1
    else:
        c[:-1]=-a[0]
    AA=np.zeros((len(a),d+1))
    AA[:,:-1]=-a
    if mode==0:
        AA[:,-1]=1
    BB=np.zeros((len(b),3,d+1))
    BB[:,:,:-1]=-(np.array([[1.,0,1],[1,0,-1],[0,1,0]])@b)
    if mode==0:
        BB[:,0,-1]=2
    J=np.zeros((d+1,d+1)); J[1:,:-1]=np.eye(d)
    A=sp.csc_matrix(np.vstack([AA,BB.reshape(-1,d+1),J]))
    rhs=np.zeros(A.shape[0]); rhs[-d-1]=norm
    cones=[clarabel.NonnegativeConeT(len(a))]+[clarabel.SecondOrderConeT(3) for _ in range(len(b))]+[clarabel.SecondOrderConeT(d+1)]
    settings=clarabel.DefaultSettings()
    settings.verbose=verbose
    settings.max_threads=1
    settings.tol_gap_abs=5e-10
    settings.tol_gap_rel=1e-9
    settings.tol_feas=5e-10
    if opts:
        for k,v in opts.items():
            setattr(settings,k,v)
    start=time.perf_counter()
    solver=clarabel.DefaultSolver(sp.csc_matrix((d+1,d+1)),c,A,rhs,cones,settings)
    sol=solver.solve()
    alpha=T@sol.x[:-1]
    t=time.perf_counter()-start
    return alpha,-sol.obj_val,dict(status=sol.status,its=sol.iterations,time=round(t,4),cond=np.linalg.cond(T),feas=sol.r_prim)

def check(O,P,alpha):
    m=O@alpha; n=P@alpha
    a,b,c=n.T
    ev=(a+c-np.hypot(a-c,b))/2
    return m,ev

def run(L=9,K=23,s=.52,e=1.415,step=.32,split=1,sc=5,ratio=None,wn=1.,verbose=False,**kwargs):
    t0=time.perf_counter()
    O,P,debug=make(int(L),int(K),s,e,step,int(split),sc,ratio)
    t1=time.perf_counter()
    alpha,obj,info=solve(O,P,bool(verbose),int(L and len(derivs(int(L),1))),wn,**kwargs)
    m,n=check(O,P,alpha)
    print('params',L,K,s,e,step,split,sc,ratio,wn,'build',round(t1-t0,4),'size',len(O),len(P),len(alpha),info)
    print('obj',obj, 'id',m[0],'mn',m.min(),n.min(),'norm',np.linalg.norm(alpha), 'spec',np.array(debug[3]@alpha,float),flush=True)
    return alpha,obj,debug
if __name__=='__main__':
    run(*[float(x) for x in sys.argv[1:]])

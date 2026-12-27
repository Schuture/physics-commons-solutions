"""Numerical search for rectangular-region functionals. Never trusted by the checker."""
import numpy as np
from scipy.sparse import block_diag
import scipy.linalg as la
from tables import Tables
import cones,barrier
from itertools import product
from functools import lru_cache
import time,math
R=3-2*math.sqrt(2)


def frame(T,s,e,mixed=True,only=False,edge=None,ope=None):
    if hasattr(T,'frame'):
        return T.frame(s,e,mixed,only,edge,ope)
    L,K,n=T.L,T.K,T.n
    h=(s+e)*.5;q=(e-s)**2
    B=5 if mixed else 1
    # c,f are the two components of the cross-channel functional
    ko=T.k(s,1)
    if mixed:
        ke=T.k(e,1);kc=T.k(h,1);kf=T.k(h,0)
    def even(M):
        v=np.zeros((len(M),3 if mixed else 1,n*B))
        v[:,0,:n]=M@ko
        if not mixed:return v[:,0]
        v[:,2,n:2*n]=M@ke
        v[:,1,2*n:3*n]=M@kc
        v[:,1,4*n:]=M@kf
        return v
    def odd(M,N):
        v=np.zeros((len(M),n*5))
        v[:,2*n:3*n]=M@kc
        v[:,3*n:4*n]=N@kc
        v[:,4*n:]=-M@kf
        return v
    x=np.zeros(len(T.E[0]))
    x[0]=1
    if mixed:
        z=T.light(e,0)[0]
    else:
        x0=e-.5
        z=((x0**np.arange(T.S.shape[2]))@T.S[0,0])/(np.polynomial.polynomial.polyval(x0,T.D[1:])*(x0+.05))
    u,l=even(np.stack([x,z]))
    vs=[] if only else [even(T.E)]
    tails=[] if only else [even(T.tail)]
    if mixed:
        u=u.sum(axis=0)
        if edge is not None:
            X=s-.5
            Z=np.polynomial.polynomial.polyval(X,T.D[1:])
            m,y=np.einsum('p,x,upxm->um',q**np.arange(T.S.shape[1]),X**np.arange(T.S.shape[2]-1),T.S[:,:,1:,:],optimize=True)/Z
            # Numerical stripped pole positivity condition.
            powers=np.array([sum((j-i-1)*.25**(j-i-2)*q**i for i in range(j-1)) for j in range(T.S.shape[1])])
            cm,cs=np.einsum('p,upm->um',powers,T.S[:,:,0,:])/Z
            edge.append(odd(cm[None],cs[None]))
        else:
            m,y=T.light(s,q)
        l[0]+=odd(m[None],y[None])[0]*(4*R)**(s-e)
        if ope is not None:
            which,sgn,x=ope
            l[which*2]+=u*(4*R)**(-e)/(x*x)
            u=u*sgn
        if only:return u,l,None,None
        z,w=T.odd(q)
        for k,ell in enumerate(T.ell[1]):
            if ell%2:
                w[T.bound[1][k]:T.bound[1][k+1]]*=-1
        vs.append(odd(z,w))
        tails.append(np.vstack([odd(T.tail,T.tail),odd(T.tail,-T.tail)]))
    return u,l,vs,tails


def ratios(M,r):
    # r can be None for all angles, or prescribed directions (values)
    if r is None:return None,M[None]
    if r[0]=='dir':
        t=np.asarray(r[1:],dtype=float)
        V=np.stack([np.ones_like(t),t,t*t],axis=1)
        return (V/(1+t[:,None]**2))@M,None
    # Gen. projective interval swept by nonnegative combinations
    # of (a,b),(c,d). Use three Bernstein coefficients.
    a,b,c,d=r
    v1=np.array([a*a,a*b,b*b])/(a*a+b*b)
    v2=np.array([c*c,c*d,d*d])/(c*c+d*d)
    v3=np.array([a*c,(a*d+b*c)/2,b*d])/np.sqrt((a*a+b*b)*(c*c+d*d))
    return np.stack([v1,v2,v3])@M,None


def minval(v):
    return barrier.lo(v) if v.ndim==2 else v


@lru_cache(24)
def grids(T,k,coarse=False):
    pts=[]
    Ws=[]
    for l in T.ell[k]:
        end=T.K-max(l+1,3 if l==0 else 0)
        if coarse in ('compact','physical','thin'):
            # More points near frequently active constraints, including
            # low twists. These are movable seeds, not a spectral Ansatz.
            if k==0:
                if l==0:head=[0.,.27,.68,.82,.831,.85,1.2,2.,3.4,3.75,4.2,5.]
                elif l==2:head=[0.,.06,.4,1.,1.45,2.,2.45,2.53,3.,4.,5.]
                else:head=[0.,.025,.034,.05,.5,1.1,1.55,1.65,2.2,2.45,3.8]
            elif l==0:head=[0.,.4,1.,1.8,2.28,2.3,2.5,3.2,4.5]
            elif l==1:head=[0.,.15,.8,1.6,2.5,3.8,4.2]
            elif l%2:head=[0.,.12,.65,.79,.9,1.25,2.4,3.9]
            else:head=[0.,.1,.75,1.,1.12,1.23,1.8,2.5,3.9]
            if l>=22:
                head=[0.,.034,.2,.9,1.6,2.3,3.1] if k==0 else [0.,.23,.85,1.02,1.6,3.1]
            step=min(1.8,.78+.053*l)
            if coarse=='thin':
                head=head[::2]
                step*=1.6
            r=np.r_[head,np.arange(head[-1]+.52*step,end,step),end]
        elif coarse:
            r=np.r_[0.,.07,.27,.6,np.arange(1.,end,min(1.5,.45*(1+l*.08))),end]
        else:
            r=np.r_[0.,.0001,.0007,.003,.009,.021,.04,.064,np.arange(.095,end,.070),end]
        r=np.sort(np.unique(r[r<=end+1.e-10]))
        window=getattr(T,'window',None)
        if window and window[:2]==(k,l):
            a,b=window[2:]
            if a is None:r=np.unique(np.r_[r[r>=b],b])
            else:r=np.unique(np.r_[r[(r<=a)|(r>=b)],a,b])
        pts.append(r)
        Ws.append(T.weights(k,l,r))
    bnd=np.cumsum([0]+list(map(len,pts)))
    # First and second derivatives of normalized rows on fine grid?
    return block_diag(Ws,format='csr'),np.concatenate(pts),bnd


def evaluate(W,V):
    return (W@V.reshape(len(V),-1)).reshape(len(W.indptr)-1,*V.shape[1:])


def minima(T,k,c,y,threshold=0.,refine=6):
    """Rows near minima. All use exact mixing up to floating precision.
    c are the G action values at homogeneous coefficient rows."""
    W,z,bnd=grids(T,k,False)
    f=minval(W@c)
    low=(f<np.roll(f,1)); high=(f<=np.roll(f,-1))
    low[bnd[:-1]]=True; high[bnd[1:]-1]=True
    window=getattr(T,'window',None)
    if window and window[0]==k:
        _,spin,a,b=window
        i=T.ell[k].index(spin)
        g=np.arange(bnd[i],bnd[i+1])
        low[g[z[g]==b]]=True
        high[g[z[g]==a]]=True
    # A minimum can be negative although both neighbors and the closest
    # grid point are positive. Refine all detected local minima.
    candidates=np.flatnonzero(low&high)
    if not len(candidates):return [],f.min(),[]
    # minimize in log-space? bounded z. Parabolic iteration from samples
    pieces=np.searchsorted(bnd[1:],candidates,side='right')
    starts=T.bound[k][pieces]; sizes=np.array(T.bounds[k])[pieces]
    ell=np.array(T.ell[k])[pieces]
    endpoint=(candidates==bnd[pieces])|(candidates==bnd[pieces+1]-1)
    left=z[np.maximum(bnd[pieces],candidates-1)]
    right=z[np.minimum(bnd[pieces+1]-1,candidates+1)]
    if window and window[0]==k:
        right[(ell==spin)&(z[candidates]==a)]=a
        left[(ell==spin)&(z[candidates]==b)]=b
    x=z[candidates].copy()
    x[endpoint]=(left[endpoint]+right[endpoint])/2
    ix=np.arange(max(sizes))
    ids=np.minimum(starts[:,None]+ix,starts[:,None]+sizes[:,None]-1)
    sz=sizes[:,None]-1
    wt=np.concatenate(T.W[k])[ids]*(ix<=sz)
    vec=c[ids]
    def eval_at(X,ret=False):
        vv=wt*np.power(np.minimum(X[:,None],1.),ix)*np.power(1./np.maximum(X[:,None],1.),np.maximum(sz-ix,0))
        v=vv/vv.sum(1,keepdims=True)
        if ret:return v
        return minval(np.einsum('ij,ij...->i...',v,vec))
    if len(endpoint):
        h=(right-left)*.5
        for run in range(refine):
            s=np.minimum(h,x)
            lo=eval_at(x-s)
            a=eval_at(x)
            hi=eval_at(x+s)
            delta=(lo-hi)*.5/np.maximum(lo+hi-2*a,1e-100)
            x=np.clip(x+s*np.clip(delta,-1,1),left,right)
            h*=.22
    x=np.where(f[candidates]<=eval_at(x),z[candidates],x)
    v=eval_at(x,True)
    values=minval(np.einsum('ij,ij...->i...',v,vec))
    # retrieve rows only where violated
    vs=[np.tensordot(w[:n],y[i:i+n],axes=1) for w,i,n,fn in zip(v,starts,sizes,values) if fn<threshold]
    return vs,min(values.min(),f.min()),[(l,z,f) for l,z,f in zip(ell,x,values) if f<threshold]


def append(O,P,X):
    if X is not None and len(X)>0:
        (O if X.ndim==2 else P).append(X)


def calc_cuts(T,vals,alpha,thr,verbose=0,merge=False):
    O,P=[],[]
    mins=[]
    closest={}
    def keep(key,f,w):
        if key not in closest or f<closest[key][0]:
            closest[key]=(f,w)
    for kst,(v,t) in enumerate(vals):
        fmins=[]
        for k,H in enumerate(v):
            f=H@alpha
            w,mm,ex=minima(T,k,f,H,thr)
            if w and merge:
                for row,(ell,x,value) in zip(w,ex):
                    keep((0,k,ell,round(x*20)),value,row)
            elif w:
                append(O,P,np.stack(w))
            fmins.append(mm)
            if verbose>=2 and ex: print('cut',kst,k,np.round(sorted(ex,key=lambda x:x[-1])[:6],8))
        for k,H in enumerate(t):
            f=minval(H@alpha)
            fmins.append(f.min())
            if merge:
                for i in np.flatnonzero(f<thr):keep((1,k,i),f[i],H[i])
            else:
                append(O,P,H[f<thr])
        mins.append(fmins+[np.inf]*(len(mins[0])-len(fmins)) if mins else fmins)
    if merge:
        for f,row in closest.values():
            append(O,P,row[None])
    return O,P,np.min(mins,axis=0)


def tailfilter(T,H,coarse):
    if coarse in ('compact','thin'):
        side=T.L//2+1
        x,y=np.divmod(np.arange(len(H)),side)
        x=x%(T.L+1)
        gap=2 if coarse=='compact' else 3
        outer=(x==0)|(y==side-1)|(x==T.L)|(y==0)
        H=H[outer|((x%gap==0)&(y%gap==0))]
    return H


def initial(T,values,special,coarse=True):
    v,t=values
    O,P=[],[]
    for k,H in enumerate(v):
        W,_,_=grids(T,k,coarse)
        append(O,P,evaluate(W,H))
    for H in t:
        H=tailfilter(T,H,coarse)
        append(O,P,H)
    for X in special:
        append(O,P,X)
    return O,P


def cat(O,P):
    a=np.vstack(O)
    b=np.concatenate(P) if P else np.zeros((0,3,a.shape[1]))
    return a,b


def preweight(T,v,t,coarse,beta,aa,bb):
    # QR row weights only. No constraint is dropped.
    oa=[];pb=[]
    for k,H in enumerate(v):
        _,z,b=grids(T,k,coarse)
        D=z+np.repeat([l+1 if l else 3 for l in T.ell[k]],np.diff(b))
        (oa if H.ndim==2 else pb).append(D)
    for H in t:
        (oa if H.ndim==2 else pb).append(np.full(len(tailfilter(T,H,coarse)),T.K))
    def weights(arr,n):
        x=np.concatenate(arr) if arr else np.empty(0)
        return np.exp(-beta*np.r_[x-2.,np.zeros(n-len(x))])
    return weights(oa,len(aa)),weights(pb,len(bb))


def reweight(T,values,a,b,coarse,beta,wn=1,full=False):
    import scipy.linalg as la
    u,v=preweight(T,*values,coarse,beta,a,b)
    sa,sb,M,_,_=barrier.precond(a*u[:,None],b*v[:,None,None],a.shape[-1] if full else T.n,1)
    if wn!=1:
        A=a@M;B=b@M
        sa=A/np.linalg.norm(A,axis=1)[:,None]**wn
        sb=B/np.linalg.norm(B,axis=(1,2))[:,None,None]**wn
    return sa,sb,M


def extra_samples(T,values,seed):
    if isinstance(seed,str):
        import hints
        seed=hints.read(seed)
    add=[]
    for k,H in enumerate(values):
        rows=[T.weights(k,l,z) for l,z in zip(T.ell[k],seed[k])]
        W=block_diag(rows,format='csr')
        add.append(evaluate(W,H))
    return add


def quadratic_controls(points):
    """Piecewise tensor-quadratic Bernstein controls on an odd grid.

    These are extra hints for the optimizer. There is no assumed error
    bound on the quadratic approximation. The proof always uses the full
    analytic expressions and its own enclosure of all high-order terms.
    """
    n=points.shape[0]
    if n<3 or n%2==0 or points.shape[1]!=n:
        raise ValueError('expected odd square grid')
    v=np.eye(n)
    for j in range(1,n-1,2):
        v[j,j-1:j+2]=[-.5,2.,-.5]
    return np.einsum('ia,jb,ab...->ij...',v,v,points,optimize=True)


def paired_rows(u,l,ratio,ends,e):
    if ends is None:
        return [u[None],*ratios(l,ratio)]
    # With prior bounds on the magnitude a, test the two endpoints
    # of the affine dependence on 1/a^2, including the identity.
    out=[]
    for x in ends:
        row=l.copy()
        row[0]+=u*((4*R)**(-e)/float(x)**2)
        out.extend(ratios(row,ratio))
    return out


def search(T,s1,s2,e1,e2,ratio=None,verb=0,maxround=17,extra=2,wn=1,
           cut=0.,mixed=True,corners=None,opts=None,seed=None,return_info=False,lights=0,strict=True,ope=None,warm=False,
           coarse=True,merge=False,sample_zero=0,bias=0,full=False,controls=False,guard=1.,sample_even=0,ends=None,
           zero_controls=False,even_controls=False,supports=None):
    t0=time.perf_counter()
    corners=list(dict.fromkeys(product([s1,s2],[e1,e2]))) if corners is None else corners
    if not mixed:
        if max(e1,e2)<=.5: raise ValueError('use a gap instead')
    vals=[];special=[];light_rows={}
    edge=special if s1==.5 and mixed else None
    if supports is not None:
        if not (mixed and supports and s1>.5 and ope is None and ends is None and ratio is None):
            raise ValueError('support plane search')
        lights=0
        controls=False
        # Each target is (s, e, b/a, 1/a^2).  The dimension corners
        # below still enter all regular-spectrum and state-tail tests.
        seen={}
        for s,e,r,w in supports:
            if (s,e) not in seen:
                seen[s,e]=frame(T,s,e,True,True)[:2]
            u,l=seen[s,e]
            special.append((l[0]+r*l[1]+(r*r)*l[2]+((4*R)**(-e)*w)*u)[None])
    for s,e in corners:
        u,l,v,t=frame(T,s,e,mixed,edge=edge,ope=ope)
        vals.append((v,t))
        if not mixed and e==e1 and e1!=e2:
            for r in np.linspace(e1,e2,11)[1:-1]:
                special.append(frame(T,s,r,False)[1][None])
        if supports is not None:continue
        if mixed:
            if controls:light_rows[s,e]=(u if ends is None else u*(4*R)**(-e)),l
            special.extend(paired_rows(u,l,ratio,ends,e))
        else:special.extend([u[None],l[None]])
    if even_controls:
        vals.extend(([H],[]) for H in T.even_controls(s1,s2,e1,e2))
    if lights and mixed:
        for s,e in product(np.linspace(s1,s2,lights),np.linspace(e1,e2,lights)):
            if (s,e) not in corners:
                u,l,_,_=frame(T,s,e,True,True,edge=edge,ope=ope)
                if controls:light_rows[s,e]=(u if ends is None else u*(4*R)**(-e)),l
                special.extend(paired_rows(u,l,ratio,ends,e))
    if controls:
        # Each odd-indexed grid node can pick up a missed minimum.
        nodes=list(product(np.linspace(s1,s2,lights),np.linspace(e1,e2,lights)))
        U,H=(quadratic_controls(np.stack([light_rows[p][k] for p in nodes]).reshape(lights,lights,-1))
             for k in (0,1))
        for i,j in product(range(lights),repeat=2):
            if i%2 or j%2:
                special.extend(paired_rows(U[i,j],H[i,j].reshape(3,-1),ratio,ends,0.))
    if sample_zero and mixed:
        # Extra sample points for the scalar half-line endpoint.
        points=list(product(np.linspace(s1,s2,sample_zero),np.linspace(e1,e2,sample_zero)))
        extra_zero=[]
        for s,e in points:
            if (s,e) in corners:continue
            if hasattr(T,'scalar_threshold'):
                extra_zero.append(T.scalar_threshold(s,e))
            else:
                h=(s+e)*.5
                q=(e-s)**2
                z,y=np.tensordot(q**np.arange(T.K),T.O[:,:,0],axes=1)
                a=T.k(h,1)
                extra_zero.append(np.r_[np.zeros(2*T.n),z@a,y@a,-z@T.k(h,0)])
        if extra_zero:special.append(np.stack(extra_zero))
        if zero_controls:
            grid=quadratic_controls(np.stack([T.scalar_threshold(s,e) for s,e in points]).reshape(sample_zero,sample_zero,-1))
            special.append(np.stack([grid[i,j] for i,j in product(range(sample_zero),repeat=2) if i%2 or j%2]))
    if sample_even and mixed:
        u=sample_even
        points=list(product(np.linspace(s1,s2,u),np.linspace(e1,e2,u)))
        E=np.stack([T.even_threshold(s,e) for s,e in points])
        special.append(E)
        if controls:
            grid=quadratic_controls(E.reshape(u,u,3,-1))
            special.append(np.stack([grid[i,j] for i,j in product(range(u),repeat=2) if i%2 or j%2]))
    if getattr(T,'boundary_terms',None) is not None:
        if getattr(T,'boundary_replaces',False):special=[]
        special.extend(T.boundary_terms(corners,ratio,ends))
    O,P=initial(T,vals[0],special,coarse=coarse)
    a,b=cat(O,P)
    if bias or full:
        sa,sb,M=reweight(T,vals[0],a,b,coarse,bias,wn,full)
        if verb:print('extra condition',np.linalg.cond(M),flush=True)
    else:
        sa,sb,M,_,_=barrier.precond(a,b,T.n,wn)
    if guard!=1:
        # Stronger slack requirement on special rows after normalization.
        for x,dim in [(sa,2),(sb,3)]:
            n=sum(len(X) for X in special if X is not None and X.ndim==dim)
            if n:x[-n:]/=guard
    if seed is not None:
        for U in extra_samples(T,vals[0][0],seed):
            V=U@M
            if U.ndim==2:
                a=np.vstack([a,U])
                sa=np.vstack([sa,V/np.linalg.norm(V,axis=1)[:,None]**wn])
            else:
                b=np.concatenate([b,U])
                sb=np.concatenate([sb,V/np.linalg.norm(V,axis=(1,2))[:,None,None]**wn])
    if verb:print('start',T.L,T.K,(s1,s2,e1,e2),ratio,len(a),len(b),'init',round(time.perf_counter()-t0,4),flush=True)
    total=0
    result=None
    opts={} if opts is None else opts
    reuse=None
    for run in range(maxround):
        save=[] if warm else None
        with np.errstate(all='ignore'):
            try:
                y,m,it,dt=cones.maximize(sa,sb,verbose=verb>=3,extra=extra,x0=reuse,warmout=save,**opts)
            except (np.linalg.LinAlgError,ValueError):
                if reuse is None:raise
                m=-1
            if reuse is not None and (m<=0 or not np.isfinite(m)):
                y,m,it,dt=cones.maximize(sa,sb,verbose=verb>=3,extra=extra,warmout=save,**opts)
        reuse=save if save else None
        total+=dt
        if m<=0 or not np.isfinite(m):
            if verb:print('Infeasible?',run,m,it,dt)
            break
        alpha=M@(y/np.linalg.norm(y))
        raw=barrier.mn(a@alpha,b@alpha)
        # bound threshold by current worst
        t1=time.perf_counter()
        newO,newP,mins=calc_cuts(T,vals,alpha,cut*raw,verb,merge=merge)
        if verb:print('r%2d size %d+%d it%d %.3f s, checker %.3f, min %.2e raw %.2e, worst'%(run,len(a),len(b),it,dt,time.perf_counter()-t1,m,raw),['%.2g'%x for x in mins],flush=True)
        if raw<=0: break
        if strict and len(newO)+len(newP)==0:
            newO,newP=more_cuts(T,vals,alpha,cut*raw,verb)
        if len(newO)+len(newP)==0:
            result=alpha
            break
        if newO:
            U=np.vstack(newO)
            a=np.vstack([a,U])
            V=U@M
            sa=np.vstack([sa,V/np.linalg.norm(V,axis=1)[:,None]**wn])
        if newP:
            U=np.concatenate(newP)
            b=np.concatenate([b,U])
            V=U@M
            sb=np.concatenate([sb,V/np.linalg.norm(V,axis=(1,2))[:,None,None]**wn])
    if verb: print('end',result is not None,'time',round(time.perf_counter()-t0,3),'solver',round(total,3),flush=True)
    if return_info:
        return result, (run,m,round(time.perf_counter()-t0,3))
    return result


@lru_cache(256)
def bisect_matrices(n):
    n-=1
    L=np.array([[math.comb(n-j,i-j)*.5**i if i>=j else 0. for j in range(n+1)] for i in range(n+1)])
    return L,L[::-1,::-1].copy()


def more_cuts(T,values,alpha,threshold,verb):
    """Supplement parabolic refinement by float Bernstein subdivision."""
    O,P=[],[]
    for v,t in values:
        for od,V in enumerate(v):
            val=V@alpha
            for li,ell in enumerate(T.ell[od]):
                window=getattr(T,'window',None)
                if window and window[:2]==(od,ell):continue
                l,h=T.bound[od][li:li+2]
                a=val[l:h]
                if np.all(minval(a)>threshold):continue
                weights=T.W[od][li]
                if a.ndim==1:
                    y=(a-threshold)[:,None]
                else:
                    y=a-[threshold,0,threshold]
                # Adjust chart to z=3u/(1-u)
                if T.L>=39:
                    # Scale by powers of two before multiplication. At
                    # these orders a finite row can overflow on squaring.
                    f,p=np.frexp(weights)
                    g,q=np.frexp(3.**np.arange(len(a)))
                    mantissa,tau=np.frexp(y)
                    shift=tau+(p+q)[:,None]
                    H=np.ldexp(mantissa*(f*g)[:,None],shift-int(shift.max()))
                    if not np.isfinite(H).all():raise FloatingPointError('coefficient scale')
                else:
                    H=y*(weights*3.**np.arange(len(a)))[:,None]
                L,R=bisect_matrices(len(H))
                def sub(v,depth,node):
                    # A cap only limits how many rows to append in
                    # one iteration, never the verification of a sign.
                    if len(O)+len(P)>=512:return
                    if T.L>=39:
                        scale=int(np.frexp(np.max(np.abs(v)))[1])
                        if abs(scale)>120:v=np.ldexp(v,-scale)
                    if od or V.ndim==2:
                        z=v[:,0]
                        bad=z.min()<=0
                    elif T.L>=39:
                        bad=(min(v[:,0].min(),v[:,2].min())<=0 or
                             np.any(2*np.sqrt(v[:,0])*np.sqrt(v[:,2])<=np.abs(v[:,1])))
                    else:
                        bad=(min(v[:,0].min(),v[:,2].min())<=0 or np.any(4*v[:,0]*v[:,2]<=v[:,1]**2))
                    if not bad:return
                    if depth>=19 or v[0,0]<=0 or v[-1,0]<=0 or (V.ndim==3 and minval(v[[0,-1]]).min()<=0):
                        u=(node+.5)/2**depth
                        if (v[0,0]<=0 or V.ndim==3 and minval(v[:1]).min()<=0):
                            u=node/2**depth
                        elif (v[-1,0]<=0 or V.ndim==3 and minval(v[-1:]).min()<=0):
                            u=(node+1)/2**depth
                        x=3*u/(1-u) if u<1 else 1.e20
                        row=np.tensordot(T.weights(od,ell,[x]),V[l:h],axes=1)
                        if verb>=2:print('narrow cut',od,ell,x,minval(row@alpha)[0])
                        append(O,P,row)
                        return
                    sub(L@v,depth+1,2*node)
                    sub(R@v,depth+1,2*node+1)
                sub(H,0,0)
    return O,P


if __name__=='__main__':
    import sys
    L,K=map(int,sys.argv[1:3])
    T=Tables(L,K,MXL=int(sys.argv[3]) if len(sys.argv)>3 else None)
    for s,e,sr,er in [(.525,1.4,.002,.01),(.523,1.432,.001,.004),(.5187,1.4165,0,0),(.518149,1.412625,0,0)]:
        a=search(T,s-sr,s+sr,e-er,e+er,verb=1)



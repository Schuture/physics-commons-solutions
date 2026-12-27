"""Better conditioned floating-point search tables near the small island.

Change the derivative basis in higher precision before rounding the
tables for numerical optimization. Derivatives with respect to external
dimensions give cheap approximations for nearby points. All resulting
functionals are converted back to integers in the standard basis for
checking. The approximations here need no error estimates for the proof.
"""
import os,time
from pathlib import Path
from functools import lru_cache
import multiprocessing as mp
import math
from math import comb
import numpy as np
from flint import arb as A, arb_mat as Mat, fmpq as Q, ctx
import tables,oracle,barrier

R=3-2*math.sqrt(2.)
s0=.518148806
e0=1.41262528
h0=(s0+e0)*.5
q0=(e0-s0)**2
_S=None


def set_anchor(s=.518148806,e=1.41262528):
    """Use one expansion center per process."""
    global s0,e0,h0,q0
    s0=s;e0=e;h0=(s+e)*.5;q0=(e-s)**2


def stackfloat(V):
    return np.fromiter((float(c) for c in V.entries()),dtype=np.float64,count=V.nrows()*V.ncols()).reshape(V.nrows(),V.ncols())


def powers(x,n):
    ans=[A(1)]
    for i in range(n):
        ans.append(ans[-1]*A(x))
    return ans


def shift(n,p,t):
    v=powers(p,n)
    return Mat([[v[j-i]*comb(j,i) if j>=i else A(0) for j in range(n+1)]
                for i in range(t+1)])


def tensor(T,d1,d2):
    return Mat(d1,d2,T.entries())


def weight_columns(T):
    """One QR per derivative family. This need only be nonsingular."""
    u,l,v,t=oracle.frame(T,s0,e0)
    O,P=oracle.initial(T,(v,t),[u[None],l[None]])
    a,b=oracle.cat(O,P)
    return barrier.precond(a,b,T.n,wn=1)[2]


def block_matrix(H,P,k,n):
    sl=slice(k*n,(k+1)*n)
    R=Mat(H[sl,sl].tolist())
    return R if P is None else R*Mat(P[sl,sl].tolist())


def derivative_data(model,H,k,t,P=None):
    """Return B(p) @ H, as moments x [h^i, derivative] at the center."""
    n=model.n
    m=model.m
    L=model.L
    p=[s0,e0,h0,h0,h0][k]
    out=[]
    T=model.kernels[int(k!=4)]
    R=block_matrix(H,P,k,n)
    V=T*R
    # row (i,h), col j to row h, col (i,j)
    rows=V.tolist()
    M=Mat([[x for row in rows[i::L+1] for x in row] for i in range(L+1)])
    B=shift(L,p,t)*M
    mat=Mat((t+1)*m,n,B.entries())
    # Use one horizontal stack for each family for fast block products.
    return Mat([[x for row in seq for x in row] for seq in zip(*[mat.tolist()[i*m:(i+1)*m] for i in range(t+1)])])


def shifted_moments(data,N,Z,q,order):
    M=data.ncols()
    # powers of q run fastest, transpose to q-major
    arr=data.tolist()
    X=Mat([[x for row in arr[j::N+1] for x in row] for j in range(N+1)])
    y=shift(N,q,order)*X
    return [Mat(Z+1,M,row) for row in y.tolist()]


def _process(ell):
    return _S.build_ell(ell)


def path(T,order,beta=0):
    suffix='' if (s0,e0)==(.518148806,1.41262528) else f'-{s0}-{e0}'
    if beta:suffix+=f'-polar-{beta}'
    return tables.cachedir(T.L,T.K).parent/f'center-{T.L}-{T.K}-{T.sc}-{order}{suffix}'


class Stable:
    def __init__(self,T,model,order=4,nworkers=1,rebuild=False,beta=0,reference=None):
        self.L=T.L;self.K=T.K;self.n=T.n
        self.ell=T.ell;self.bounds=T.bounds;self.bound=T.bound
        self.W=T.W
        self.T=T
        self.anchor=s0,e0
        self.sc=T.sc
        self.model=model
        self.order=order
        self.beta=beta
        self.P=None
        self.root=path(T,order,beta)
        self.root.mkdir(parents=True,exist_ok=True)
        if rebuild or not (self.root/'final.npz').exists():
            if beta:
                if reference is None:
                    reference=Stable(T,model,order=order,nworkers=nworkers)
                if (reference.anchor,reference.sc,reference.L,reference.K,reference.order,getattr(reference,'P',None))!=(
                        self.anchor,self.sc,self.L,self.K,self.order,None):
                    raise ValueError('inconsistent center')
                self.H=reference.H
                u,l,v,t=reference.frame(s0,e0)
                O,B=oracle.initial(reference,(v,t),[u[None],l[None]])
                a,b=oracle.cat(O,B)
                self.P=oracle.reweight(reference,(v,t),a,b,True,beta)[2]
                print('second change',beta,np.linalg.cond(self.P),flush=True)
                del O,B,a,b,u,l,v,t
            self.build(nworkers)
        self.load()

    def setup(self):
        if self.P is None:self.H=weight_columns(self.T)
        print('condition',self.L,np.linalg.cond(self.H),flush=True)
        self.D=[derivative_data(self.model,self.H,k,self.order,self.P) for k in range(5)]

    def build(self,nworkers):
        global _S
        beg=time.perf_counter()
        self.setup()
        print('derivatives',self.L,round(time.perf_counter()-beg,2),flush=True)
        _S=self
        if nworkers>1:
            with mp.get_context('fork').Pool(nworkers) as pool:
                for ell in pool.imap_unordered(_process,range(self.K-1)):
                    print('center sector',self.L,ell,round(time.perf_counter()-beg,2),flush=True)
        else:
            for ell in range(self.K-1):
                self.build_ell(ell)
                print('center sector',self.L,ell,round(time.perf_counter()-beg,2),flush=True)
        _S=None
        L=self.L
        K=self.K
        sc=self.T.sc
        if sc>0:
            w=np.array([comb(L,i)*sc**(-i) for i in range(L+1)])
        else:
            w=np.array([(-sc)**i/math.factorial(i) for i in range(L+1)])
        wt=tables.fn(self.model.tail)[:,:L+1]@w
        self.tail=np.stack([self.down(self.model.tail*B,wt) for B in self.D])
        extra={} if self.P is None else dict(P=self.P)
        np.savez(self.root/'final.npz',H=self.H,tail=self.tail,**extra)
        print('center built',self.L,round(time.perf_counter()-beg,3),flush=True)

    def down(self,U,wt):
        return (stackfloat(U)/wt[:,None]).reshape(len(wt),-1,self.n).transpose(1,0,2).copy()

    def build_ell(self,ell):
        model=self.model
        out={}
        if ell in model.even:
            A0=model.even[ell]
            wt=self.W[0][ell//2]
            out['even']=np.stack([self.down(A0*self.D[i],wt) for i in [0,1,2,4]])
        MM,N,Z=model.odd[ell]
        wt=self.W[1][ell]
        uq=min(self.order,N)
        rows=[shifted_moments(D,N,Z,q0,uq) for D in MM]
        odd=[]
        for k in [2,3,4]:
            result=[]
            for j in range(uq+1):
                Y=rows[int(k==3)][j]
                length=(self.order+1-j)*self.n
                matrix=self.D[k] if j==0 else Mat([row[:length] for row in self.D[k].tolist()])
                result.append(self.down(Y*matrix,wt))
            w=np.concatenate(result,axis=0)
            if k==3 and ell%2:w=-w
            ws=(self.order+1)*(self.order+2)//2
            if len(w)<ws:
                w=np.pad(w,((0,ws-len(w)),(0,0),(0,0)))
            odd.append(w)
        out['odd']=np.stack(odd)
        np.savez(self.root/f'{ell}.npz',**out)
        return ell

    def load(self):
        t=time.perf_counter()
        dat=np.load(self.root/'final.npz')
        self.H=dat['H']
        self.tail=dat['tail']
        self.P=dat['P'] if self.beta else None
        self.block=[block_matrix(self.H,self.P,k,self.n) for k in range(5)]
        even=[];odd=[]
        for ell in range(self.K-1):
            dat=np.load(self.root/f'{ell}.npz')
            if ell%2==0:even.append(dat['even'])
            odd.append(dat['odd'])
        self.even=np.concatenate(even,axis=2)
        self.odd=np.concatenate(odd,axis=2)
        print('loaded',self.L,round(time.perf_counter()-t,3),flush=True)

    def rounded(self,y):
        """The QR change of basis is applied in high precision."""
        u=A(10)**42
        raw=[]
        n=self.n
        for k,B in enumerate(self.block):
            g=B*Mat(n,1,y[k*n:(k+1)*n].tolist())
            raw.extend([int((x*u).mid().fmpq().round()) for x in g.entries()])
        return raw

    def weights(self,*args):
        return self.T.weights(*args)

    @lru_cache(64)
    def moment_e(self,e):
        z=self.model.epsilon
        assert self.model.den.degree()+self.L+1==z.nrows()
        t=A(e)-A(.5)
        den=A(0)
        for x in reversed(self.model.den.coeffs()):
            den=den*t+A(x)
        return (Mat([powers(t,z.nrows()-1)])*z)/den

    @lru_cache(64)
    def moment_s(self,s,e):
        cols,N,Z=self.model.sigma
        t=A(s)-A(.5)
        den=A(0)
        for x in reversed(self.model.den.coeffs()):
            den=den*t+A(x)
        q=(A(e)-A(s))**2
        pt=powers(t,Z);pq=powers(q,N)
        mat=Mat([[u*v for u in pt for v in pq]])
        return [(mat*z)/den for z in cols]

    def light(self,s,e,ope):
        """Direct high precision at each light-scalar point."""
        M=self.model
        n=self.n
        h=(A(s)+A(e))/2
        V=self.moment_e(e)
        X,Y=self.moment_s(s,e)
        t=4*(3-2*A(2).sqrt())
        ratio=t**(A(s)-A(e))
        u=np.zeros(5*n)
        l=np.zeros((3,5*n))
        for k,ext in enumerate([A(s),A(e),h,h,h]):
            block=self.block[k]
            a=k*n; b=a+n
            # Each k has its own derivative matrix, of shape (M*(L+1),n).
            mat=M.kernels[int(k!=4)]
            rows=[]
            if k!=3:rows.extend([M.unit,V])
            if k>=2:rows.append(Y if k==3 else X)
            epowers=powers(ext,self.L)
            vals=Mat([[r*p for r in v.entries() for p in epowers] for v in rows])*mat*block
            data=vals.tolist()
            if k!=3:
                identity,eps=data[:2]
                u[a:b]=np.array([float(x) for x in identity])
                i=[0,2,1,None,1][k]
                l[i,a:b]=np.array([float(x) for x in eps])
            if k>=2:
                sign=-1 if k==4 else 1
                l[0,a:b]=np.array([float(x*ratio)*sign for x in data[-1]])
        if ope is not None:
            # The identity is the sum of all three entries, including
            # the doubled off-diagonal. Shift only the indicated light
            # diagonal but use all functional components in the shift.
            l[2*ope[0]]+=u*float(t**(-A(e))/A(ope[2])**2)
            u*=ope[1]
        return u,l

    def scalar_threshold(self,s,e):
        h=(s+e)*.5
        q=(e-s)**2
        t=self.order
        power=np.array([(q-q0)**i*(h-h0)**j for i in range(t+1) for j in range(t+1-i)])
        out=np.zeros(5*self.n)
        for k in [2,3,4]:
            out[k*self.n:(k+1)*self.n]=(-1 if k==4 else 1)*(power@self.odd[k-2,:,0])
        return out

    def even_threshold(self,s,e,ell=2):
        """An extra sample on the even-sector spin-ell boundary."""
        h=(s+e)*.5
        n=self.n
        out=np.zeros((3,n*5))
        i=self.bound[0][ell//2]
        for idx,j in enumerate([0,1,2,4]):
            w=[s-s0,e-e0,h-h0,h-h0,h-h0][j]
            out[[0,2,1,None,1][j],j*n:(j+1)*n]=(w**np.arange(self.order+1))@self.even[idx,:,i]
        return out

    def even_controls(self,s,S,e,E):
        """Approximate quadratic control surfaces for the even channel."""
        n=self.n
        u,v=np.meshgrid(np.linspace(s,S,3),np.linspace(e,E,3),indexing='ij')
        h=(u+v)*.5
        par=[u-s0,v-e0,h-h0,h-h0,h-h0]
        weights=[oracle.quadratic_controls(x[:,:,None]**np.arange(self.order+1)) for x in par]
        for i,j in [(0,1),(1,0),(1,1),(1,2),(2,1)]:
            out=np.zeros((self.even.shape[2],3,n*5))
            for idx,k in enumerate([0,1,2,4]):
                out[:,[0,2,1,None,1][k],k*n:(k+1)*n]=np.tensordot(weights[k][i,j],self.even[idx],axes=1)
            yield out

    def frame(self,s,e,mixed=True,only=False,edge=None,ope=None):
        assert self.anchor==(s0,e0)
        assert mixed and edge is None and self.L==self.T.L
        u,l=self.light(s,e,ope)
        if only:return u,l,None,None
        n=self.n
        h=(s+e)*.5
        q=(e-s)**2
        t=self.order
        def ev(T,p):
            return np.tensordot(p**np.arange(t+1),T,axes=1)
        def even(Y,k):
            out=np.zeros((Y.shape[2],3,n*5))
            for idx,j in enumerate(k):
                w=[s-s0,e-e0,h-h0,h-h0,h-h0][j]
                out[:,[0,2,1,None,1][j],j*n:(j+1)*n]=ev(Y[idx],w)
            return out
        vs=[even(self.even,[0,1,2,4])]
        tails=[even(self.tail[[0,1,2,4]],[0,1,2,4])]
        ts=np.zeros((self.tail.shape[2],n*5))
        out=np.zeros((self.odd.shape[2],n*5))
        power=np.array([(q-q0)**i*(h-h0)**j for i in range(t+1) for j in range(t+1-i)])
        for k in [2,3,4]:
            sign=-1 if k==4 else 1
            out[:,k*n:(k+1)*n]=sign*np.tensordot(power,self.odd[k-2],axes=1)
            ts[:,k*n:(k+1)*n]=sign*ev(self.tail[k],h-h0)
        vs.append(out)
        alt=ts.copy();alt[:,3*n:4*n]*=-1
        tails.append(np.vstack([ts,alt]))
        return u,l,vs,tails

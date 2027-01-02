"""Finite true-experiment diagnostics. Exponential in the click count.
All real pairs in this module use interlaced entries sqrt(2) Re, sqrt(2) Im.
"""
import ctypes as ct
from pathlib import Path
import numpy as np
from numpy.linalg import slogdet,inv

def cn(rng,shape):
    return (rng.normal(size=shape)+1j*rng.normal(size=shape))/np.sqrt(2)

def haar(rng,m,k=None):
    if k==0: return np.empty((m,0),complex)
    Q,R=np.linalg.qr(cn(rng,(m,m if k is None else k)))
    return Q*np.sign(R.diagonal().real)

def realify(U):
    m,n=U.shape
    A=np.empty((2*m,2*n))
    A[::2,::2]=A[1::2,1::2]=U.real
    A[::2,1::2]=-U.imag
    A[1::2,::2]=U.imag
    return A

def rp(z):
    z=np.asarray(z)
    return np.stack((z.real,z.imag),axis=-1).reshape(-1)

def cp(x): return x[::2]+1j*x[1::2]

def lifted(sub): return (2*np.asarray(sub,dtype=int)[:,None]+np.arange(2)).ravel()

_lib=None
def subsets(K,l,mom=False):
    global _lib
    if _lib is None:
        _lib=ct.CDLL(str(Path(__file__).resolve().parents[2]/'.tmp'/'subsets.so'))
        ptr=np.ctypeslib.ndpointer(dtype=float,flags='C_CONTIGUOUS')
        _lib.eval_subsets.argtypes=(ct.c_int,ptr,ptr,ct.c_int,ptr)
        _lib.eval_subsets.restype=ct.c_int
    n=len(l)
    out=np.zeros(2+n+n*n)
    assert _lib.eval_subsets(n,np.ascontiguousarray(K,float),np.ascontiguousarray(l,float),int(mom),out)==0
    return out[0],out[1],out[2:2+n],out[2+n:].reshape(n,n)

_hi=None
def precise(K):
    global _hi
    if _hi is None:
        _hi=ct.CDLL(str(Path(__file__).resolve().parents[2]/'.tmp'/'subsets_hi.so'))
        ptr=np.ctypeslib.ndpointer(dtype=float,flags='C_CONTIGUOUS')
        _hi.eval_hi.argtypes=(ct.c_int,ptr,ptr)
        _hi.eval_hi.restype=ct.c_int
    out=np.empty(2)
    assert _hi.eval_hi(len(K),np.ascontiguousarray(K,float),out)==0
    return out

class Abort(Exception):
    pass

class Data:
    """Heterodyne on the final 'het' sites, threshold on the first 'bits'."""
    def __init__(self,rng,U,pt,bits,het,cap=14):
        m,k=U.shape
        self.rng=rng
        self.m=m
        self.k=k
        self.U=U
        self.pt=pt
        self.bits=bits
        self.het=het
        self.cap=cap
        assert k==round(pt.alpha*m) and bits+het<=m
        F=self.F=realify(U)
        self.D=np.tile(np.array([pt.lam/(1-pt.lam),-pt.lam/(1+pt.lam)]),k)
        # Unconditional Husimi draw on final sites via a real covariance square root.
        g=rng.normal(size=2*m)
        x=g+F@((np.sqrt(1+self.D)-1)*(F.T@g))
        self.xh=x[2*(m-het):]
        self.Z=np.sqrt(pt.d/2)*cp(x)
        fh=F[2*(m-het):]
        self.b=fh.T@self.xh
        self.x2=self.xh@self.xh
        self.start=fh.T@fh+np.diag(1/self.D)
        self.logdetD=np.log(abs(self.D)).sum()
        self.cache={}
        self.bad=0.
        self.repair=False
        self.reruns=0
        self.rev=0.
        self.loghet=self.logmass(0,[])

    def coeff(self,s):
        if s not in self.cache:
            Fs=self.F[:2*s]
            M=self.start+Fs.T@Fs
            B=inv(M)
            B=(B+B.T)/2
            logdet=self.logdetD+slogdet(M)[1]
            base=-0.5*(logdet+(1-self.pt.d)*self.x2-self.b@B@self.b)-self.het*np.log(self.pt.d)
            self.cache[s]=base,B
        return self.cache[s]

    def logmass(self,s,C,mom=False,reverse=False):
        base,B=self.coeff(s)
        r=lifted(C)
        A=self.F[r]
        T=B@A.T
        K=np.eye(len(r))-A@T
        l=A@(B@self.b)
        S,total,mu,M=subsets(K,l,mom)
        redo=self.repair and (S<=0 or total*1.e-33>S*1.e-9)
        if redo:
            assert not self.het and not mom
            S,total=precise(K)
            self.reruns+=1
        if S<=0: raise Abort('cancellation')
        self.bad=max(self.bad,total/S*(1.e-57 if redo else 1.e-33))
        if self.bad>5e-6: raise Abort('precision')
        if reverse and len(C)>1:
            p=lifted(np.arange(len(C))[::-1])
            S2=(precise(K[np.ix_(p,p)]) if redo else subsets(K[np.ix_(p,p)],l[p]))[0]
            self.rev=max(self.rev,abs(S2/S-1))
        if mom:
            # Mean and centered covariance in all still-unmeasured modes.
            G=self.F[2*s:2*(self.m-self.het)]
            a=G@(B@self.b+T@mu)
            A0=B+T@(M-np.outer(mu,mu))@T.T
            Cov=np.eye(len(a))+G@A0@G.T
            return base+np.log(S),a,Cov
        return base+np.log(S)

    def sample(self):
        # Inverse transform on position of next click using monotonically
        # decreasing extension probabilities (all passed sites dark).
        C=[]
        s=0
        lp=self.loghet
        while s<self.bits:
            if len(C)>self.cap: raise Abort('cap')
            target=lp+np.log(self.rng.random())
            top=self.logmass(self.bits,C)
            if top>lp+2.e-6: raise Abort('monotonicity')
            if top>=target:
                lp=top
                break
            left,right=s,self.bits
            while right>left+1:
                mid=(left+right)//2
                if self.logmass(mid,C)>=target: left=mid
                else: right=mid
            C.append(left)
            if len(C)>self.cap: raise Abort('cap')
            s=right
            lp=self.logmass(s,C)
        self.click=np.zeros(self.m,bool)
        self.click[C]=True
        h=len(C)
        self.C=C
        self.logratio=lp-h*np.log(self.pt.p)-(self.bits-h)*np.log(self.pt.d)
        if h>=3:
            self.logmass(self.bits,C,reverse=True)
            if self.rev>5e-6: raise Abort('reverse')
        return self

def selftest(seed=794):
    from theory import Point
    import itertools
    rng=np.random.default_rng(seed)
    errs=[]
    for bits,het in ((5,0),(6,3),(4,9)):
        for _ in range(4):
            pt=Point(.25,1.4)
            U=haar(rng,20,5)
            ex=Data(rng,U,pt,bits,het)
            I=lifted(range(bits,20-het))
            Sigma=np.eye(40)+(ex.F*ex.D)@ex.F.T
            log0=ex.loghet
            tot=0.
            for mask in itertools.product((0,1),repeat=bits):
                C=np.where(mask)[0]
                logp,a,V=ex.logmass(bits,C,True,True)
                prob=np.exp(logp-log0)
                tot+=prob
                # Direct inclusion and exclusion with the full covariance
                # and ordinary conditional Gaussian formulas.
                p=0.
                b=np.zeros(len(I))
                T=np.zeros_like(V)
                for take in itertools.product((False,True),repeat=len(C)):
                    D=list(np.where(np.logical_not(mask))[0])+list(C[np.array(take,bool)])
                    J=lifted(D+list(range(20-het,20)))
                    M=Sigma[np.ix_(J,J)]
                    x=np.r_[np.zeros(2*len(D)),ex.xh]
                    w=(-1)**sum(take)*np.exp(-0.5*(slogdet(M)[1]+x@inv(M)@x-pt.d*ex.x2)-het*np.log(pt.d)-log0)
                    B=Sigma[np.ix_(I,J)]@inv(M)
                    v=B@x
                    p+=w
                    b+=w*v
                    T+=w*(Sigma[np.ix_(I,I)]-B@Sigma[np.ix_(J,I)]+np.outer(v,v))
                errs.extend([abs(p-prob),max(abs(b-prob*a)),np.max(abs(T-prob*(V+np.outer(a,a)))),ex.rev])
            errs.append(abs(tot-1))
    print('direct inclusion/exclusion and moment checks',len(errs),'max_abs',max(errs))
    assert max(errs)<5e-10

if __name__=='__main__': selftest()

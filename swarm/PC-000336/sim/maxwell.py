"""Lossless vector Maxwell discretization. All lengths in conventional cubic cells.
Uses staggered differences and a Bloch Green matrix on the added ellipsoid.
No fitted band, tight-binding or scalar-wave substitution.
"""
from itertools import product, permutations, combinations_with_replacement
import numpy as np
from scipy.special import betainc
from scipy.fft import ifftn
import scipy.linalg as la
pi=np.pi
RADS=np.array([.32,.28,.24])
F0=.612
def dielectric(r):
    # Diamond material translated half a conventional cell on all axes.
    x,y,z=np.moveaxis(r,-1,0)*(2*pi)
    u=181/512*(np.cos(x+y+z)-np.cos(x-y+z)-np.cos(x+y-z)-np.cos(-x+y+z))
    return 1+5*betainc(21,12,(1+u)/2)
def bump(r):
    t=np.clip((1-la.norm(r/RADS,axis=-1))/.35,0,1)
    return t**3*(10+t*(6*t-15))
def symbol(p,N,order=6):
    s=np.sin(pi*p/N)
    z=s*s
    assert order in (2,4,6,8)
    q=N/pi*s*(1+(z/6 if order>=4 else 0)+(3*z**2/40 if order>=6 else 0)
               +(5*z**3/112 if order>=8 else 0))
    qp=np.cos(pi*p/N)*(1+(z/2 if order>=4 else 0)+(3*z**2/8 if order>=6 else 0)
                       +(5*z**3/16 if order>=8 else 0))
    return q,qp
def labels(N):
    assert N%2==0
    return np.indices((N,N,N)).reshape(3,-1).T-N//2

class Host:
    """One cubic cell. Inversion gives real Fourier matrices. Four fcc sectors."""
    def __init__(self,N,order=6,registration=0.):
        self.N=N
        self.order=order
        assert registration in (0.,.5)
        self.registration=registration
        m=self.m=labels(N)
        grid=self.grid=(m[:,None,:]+.5*np.eye(3)+registration)/N
        e=self.e=dielectric(grid)
        a=e.reshape((N,N,N,3))
        cf=np.fft.fftn(np.fft.ifftshift(a,axes=(0,1,2)),axes=(0,1,2))/N**3
        cls=(m[:,0]-m[:,2])%2+2*((m[:,1]-m[:,2])%2)
        self.ms=ms=np.stack([m[cls==i] for i in range(4)])
        self.d=3*len(ms[0])
        self.s=np.zeros((4,self.d,self.d))
        for h,vs in enumerate(ms):
            dm=vs[:,None,:]-vs
            offset=dm if registration==0. else dm+dm.sum(axis=2,keepdims=True)
            a=cf[tuple(dm.transpose(2,0,1))]*np.exp(-1j*pi*offset/N)
            assert np.max(abs(a.imag))<1e-12
            for b in range(3):
                self.s[h,b::3,b::3]=a[:,:,b].real
        self.sel=np.flatnonzero(bump(grid).ravel()>0)
        self.b=bump(grid).ravel()[self.sel]
        self.r=grid.reshape(-1,3)[self.sel]
        self.B=len(self.sel)
        # Before multiplying by a nonspherical envelope, keep the orbit
        # of all sites under coordinate permutations. Use symmetry only for
        # the unperturbed host and transform derivatives with their axes.
        allsites=grid.reshape(-1,3)
        idx=np.flatnonzero(bump(np.sort(abs(allsites),axis=1)[:,::-1])>0)
        self.R=allsites[idx]
        self.nr=len(idx)
        table={tuple(v):i for i,v in enumerate(np.rint(2*N*self.R).astype(int))}
        self.maps=[]
        for perm in permutations(range(3)):
            order=np.argsort(perm)
            jj=np.array([table[tuple(v[list(perm)])] for v in np.rint(2*N*self.r).astype(int)])
            self.maps.append((order,jj))
        self.U=[]
        for h,vs in enumerate(ms):
            a=np.exp(-2j*pi*(vs@self.R.T))/N**1.5
            U=np.zeros((self.d,self.nr),complex)
            for j in range(3):
                mask=idx%3==j
                U[j::3,mask]=a[:,mask]
            self.U.append(U)
    def matrix(self,k,h,f=0):
        p,_=symbol(self.ms[h]+k,self.N,self.order)
        A=-(f*f)*self.s[h]
        ix=np.arange(len(p))
        A.reshape(len(p),3,len(p),3)[ix,:,ix,:]+=(p*p).sum(1)[:,None,None]*np.eye(3)-p[:,None,:]*p[:,:,None]
        return A
    def bands(self,k,n=6):
        fr=[]
        for h,vs in enumerate(self.ms):
            r=len(vs)
            # r longitudinal eigenvalues, or r-1 and three zeros at Gamma.
            mu=la.eigh(self.matrix(k,h),self.s[h],subset_by_index=(r,r+n-1),check_finite=False,eigvals_only=True)
            fr.extend(np.sqrt(np.maximum(0,mu)).tolist())
        return np.sort(fr)[:9]
    def bare_kernel(self,k,f=F0,derivatives=True):
        """Return f^2 G, its f derivative and its three k derivatives."""
        phase=np.exp(-2j*pi*(self.R@k))
        Z=np.zeros((5 if derivatives else 1,self.nr,self.nr),complex)
        for h,U in enumerate(self.U):
            A=self.matrix(k,h,f)
            rhs=np.asfortranarray(np.concatenate([U.real,U.imag],axis=1))
            x=la.solve(A,rhs,assume_a='sym',check_finite=False,overwrite_b=True,overwrite_a=True)
            X=x[:,:self.nr]+1j*x[:,self.nr:]
            Z[0]+=U.conj().T@X
            if not derivatives:continue
            p,dp=symbol(self.ms[h]+k,self.N,self.order)
            xx=X.reshape(-1,3,self.nr)
            Y=(xx*(p*p).sum(axis=1)[:,None,None]-
               p[:,:,None]*(xx*p[:,:,None]).sum(axis=1,keepdims=True))
            # d(f^2 A^-1)/df = 2f X' (curl curl) X
            Z[1]+=X.conj().T@Y.reshape(X.shape)
            dot=(xx*p[:,:,None]).sum(axis=1)
            for j in range(3):
                Y=2*p[:,j,None,None]*xx-p[:,:,None]*xx[:,j,None,:]
                Y[:,j,:]-=dot
                Y*=dp[:,j,None,None]
                Z[2+j]-=X.conj().T@Y.reshape(X.shape)
        Z[0]*=f*f
        if derivatives:
            # A = C^2 - f^2 S so 2 f X' C^2 X, before Bloch phases
            Z[1]*=2*f
            for j in range(3):
                Z[2+j]*=f*f
                Z[2+j]+=2j*pi*(self.R[:,j,None]-self.R[:,j])*Z[0]
        Z*=phase.conj()[:,None]*phase
        return Z
    def local(self,k,f=F0,derivatives=True):
        Z=self.bare_kernel(k,f,derivatives)
        idx=self.maps[0][1]
        return Z[:,idx[:,None],idx]*np.sqrt(self.b[:,None]*self.b)

class Kernel:
    """Green matrix between and within cells of an independently twisted torus.
    Only the upper triangle of component pairs is stored. Lower indices
    are reconstructed with K(-r)=K(r)^* for each of five fields.
    """
    def __init__(self,host,P,theta=.25,f=F0,derivatives=True,sym=True):
        self.P=P
        self.B=B=host.B
        self.nd=nd=5 if derivatives else 1
        th=self.theta=np.broadcast_to(theta,(3,)).astype(float)
        self.f=f
        self.host=host
        self.ix,self.iy=ix,iy=np.triu_indices(B)
        self.a=np.empty((nd,P,P,P,len(ix)),np.complex128)
        visited=np.zeros((P,P,P),np.uint8)
        # For unequal twists only use the group preserving theta.
        maps=[(perm,idx) for perm,idx in host.maps if np.all(th[perm]==th)]
        env=np.sqrt(host.b[ix]*host.b[iy])
        err=0.
        for v in np.ndindex((P,P,P)):
            if visited[v]:continue
            Z=host.bare_kernel((np.array(v)+th)/P,f,derivatives)
            err=max(err,float(np.max(abs(Z-Z.conj().transpose(0,2,1)))))
            if derivatives:Z[2:]/=P
            for order,idx in (maps if sym else maps[:1]):
                j=tuple(np.array(v)[order])
                if visited[j]:continue
                Y=Z[:,idx[ix],idx[iy]]*env
                if derivatives:Y[2:]=Y[2+order]
                self.a[(slice(None),)+j]=Y
                visited[j]=1
        assert visited.min()==1 and err<1e-8,err
        self.hermitian=err
        for i in range(nd):
            # The external phase exp(2 pi i theta.r/P) is gauged away
            # on cell indices throughout, including in the velocities.
            self.a[i]=ifftn(self.a[i],axes=(0,1,2),overwrite_x=True)
        self.a=self.a.reshape(nd,P**3,-1)
        self.diag=self.sub(0,np.zeros((1,3),int))
    def indices(self,pos):
        d=(pos[:,None,:]-pos[None,:,:])%self.P
        return (d[:,:,0]*self.P+d[:,:,1])*self.P+d[:,:,2]
    def dense(self,s,ids):
        n=len(ids);b=self.B
        ix,iy=self.ix,self.iy
        a=np.empty((n,b,n,b),complex)
        vals=self.a[s,ids]
        a[:,ix,:,iy]=vals.transpose(2,0,1)
        a[:,iy,:,ix]=vals.transpose(2,1,0).conj()
        return a.reshape(n*b,n*b)
    def sub(self,s,pos):return self.dense(s,self.indices(pos))
    def contract(self,s,ids,X):
        # diag(X^* K_s X) without building dense derivative matrices.
        n=len(ids);b=self.B
        Y=X.reshape(n,b,-1)
        total=np.zeros(X.shape[1])
        for i in range(n):
            A=np.empty((b,n,b),complex)
            A[self.ix,:,self.iy]=self.a[s,ids[i,:]].T
            A[self.iy,:,self.ix]=self.a[s,ids[:,i]].T.conj()
            total+=np.einsum('ar,ar->r',Y[i].conj(),A.reshape(b,-1)@X).real
        return total
    def roots(self,pos,others,diagnostic=False):
        """Condition at the tagged site (index zero). Return columns
        eta_tag, f derivative, three twist derivatives, tag mass, site IPR."""
        n=len(pos);b=self.B
        ids=self.indices(pos)
        if n==1:
            T=self.diag
        else:
            K=self.dense(0,ids)
            A=-K[b:,b:]
            A.ravel()[::len(A)+1]+=np.repeat(1/np.asarray(others),b)
            R=la.solve(np.asfortranarray(A),K[b:,:b],assume_a='her',
                       overwrite_a=True,check_finite=False)
            T=self.diag+K[:b,b:]@R
            del A
            if not diagnostic:del K
        eta,V=la.eigh((T+T.T.conj())*.5,subset_by_value=(1/8,np.inf),
                       check_finite=False)
        if not len(eta):return np.empty((0,7))
        X=np.ascontiguousarray(np.vstack([V,R@V]) if n>1 else V)
        X/=la.norm(X,axis=0)
        mass=np.sum(abs(X.reshape(n,b,-1))**2,axis=1)
        if diagnostic:
            if n==1:K=self.diag
            Y=K@X
            Y[:b]-=X[:b]*eta
            if n>1:Y[b:]-=X[b:]*np.repeat(1/np.asarray(others),b)[:,None]
            assert la.norm(Y)<1e-7
        s=[self.contract(i,ids,X) for i in range(1,5)]
        assert np.min(s[0])>0
        return np.column_stack([eta,*s,mass[0],(mass**2).sum(axis=0)])

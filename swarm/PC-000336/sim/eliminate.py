"""Accelerated direct Schur solve for spaced.py.

The high block is positive after a deterministic diagonal split in each
local eigenbasis. A symmetric polynomial and a computed contraction bound
control truncation. This is for numerical experiments, not certification.
"""
import numpy as np
import scipy.linalg as la
from scipy.fft import fftn,ifftn

class Solver:
    def __init__(self,ker,verbose=True,threshold=.03,tol=1e-14,max_entries=5000000):
        self.ker=ker
        L=self.L=ker.P
        n=self.n=L**3
        b=self.b=ker.B
        self.verbose=verbose
        self.tol=tol
        self.max_entries=max_entries
        self.count=0
        self.maxerr=np.zeros(8)
        # Diagonalize the on-site term. The off-diagonal remains a torus convolution.
        self.lam,U=la.eigh((ker.diag+ker.diag.conj().T)*.5)
        self.U=np.ascontiguousarray(U[:,::-1])
        self.lam=self.lam[::-1]
        self.idx=ker.indices(np.indices((L,)*3).reshape(3,-1).T)
        self.symbols=tuple(self.symbol(j) for j in range(5))
        M=self.symbols[0]
        E=self.U.conj().T@M@self.U
        E[:,np.arange(b),np.arange(b)]-=self.lam
        # Numerical Hermitization, including the inverse transform's diagonal.
        self.E=np.ascontiguousarray(.5*(E+E.conj().transpose(0,2,1)))
        self.X=self.ft(self.E,inverse=True)
        assert np.max(abs(self.X[0]))<1e-10
        self.X[0]=0
        self.E=self.ft(self.X)
        # For every realization the scaled high operator is a compression
        # with further left and right diagonal contractions.
        self.threshold=threshold
        while True:
            d=1/np.sqrt(np.maximum(self.threshold,.125-self.lam))
            B=self.E*d[None,None,:]*d[None,:,None]
            q=max(np.max(abs(la.eigvalsh(A))) for A in B)
            if q<.65:break
            self.threshold*=1.25
            assert self.threshold<2
        self.q=q+1e-11
        if verbose:
            print('solver L,b,top,cut,q',L,b,self.lam[:5],self.threshold,self.q,flush=True)
    def ft(self,a,inverse=False,unit=False):
        shape=a.shape
        fn=ifftn if inverse else fftn
        return fn(a.reshape((self.L,)*3+shape[1:]),axes=(0,1,2),
            norm='ortho' if unit else None).reshape(shape)
    def symbol(self,k):
        # Recover the whole Hermitian Bloch block at each mesh point.
        V=self.ft(self.ker.a[k])
        W=np.empty((self.n,self.b,self.b),complex)
        i,j=self.ker.ix,self.ker.iy
        W[:,i,j]=V
        W[:,j,i]=V.conj()
        return W
    def act(self,Z,d):
        return d*self.ft(self.E@self.ft(d*Z),inverse=True)
    def coupling(self,l,b):
        # Columns of off-site matrix at selected site,component indices l,b.
        return self.X[self.idx[:,l],:,b[None,:]].transpose(0,2,1)
    def roots(self,others,diagnostic=False,*,vectors=False):
        n=self.n;b=self.b
        eta=np.r_[0.,1/np.asarray(others)]
        g=eta[:,None]-self.lam[None,:]
        low=g<self.threshold
        low[0]=True
        ii,jj=np.nonzero(low)
        assert np.all(ii[:b]==0)
        rank=len(ii)
        d=1/np.sqrt(np.where(low,1,g))
        d[low]=0.
        d=d[:,:,None]
        # Schur complement, in batches if necessary.
        M=np.empty((rank,rank),complex)
        chunk=max(1,min(rank,self.max_entries//(n*b)))
        cutoff=0.
        kmax=0
        # Store all low-to-high columns only when modest. Otherwise recompute
        # them per block when forming the final product.
        C=self.coupling(ii,jj) if chunk==rank else None
        Y0=np.ascontiguousarray(d*C) if C is not None else None
        if C is not None:base=C[ii,jj].copy()
        else:
            base=self.X[self.idx[ii[:,None],ii[None,:]],jj[:,None],jj[None,:]]
        del C
        base[np.arange(rank),np.arange(rank)]+=self.lam[jj]
        for j0 in range(0,rank,chunk):
            sl=slice(j0,j0+chunk)
            Y=Y0 if Y0 is not None else np.ascontiguousarray(d*self.coupling(ii[sl],jj[sl]))
            # In the single-batch path use the even Neumann tail. For multiple
            # blocks the approximation is Y0* sum Q^j Y0, with the norm of the
            # unsummed right block controlled directly.
            term=Y
            sums=np.zeros_like(Y)
            for k in range(1,90):
                sums+=term
                term=self.act(term,d)
                rem=la.norm(term)
                # ||Y0|| bounded by ||E|| * max d. d<=1/sqrt(threshold).
                err=(rem**2 if Y0 is not None else
                     rem*max(1.,1/self.threshold)*max(1.,self.q)*max(1.,la.norm(self.E)))/(1-self.q)
                if err<self.tol*len(ii[sl])/rank:break
            else:raise ArithmeticError('Neumann series did not converge')
            cutoff+=err
            kmax=max(kmax,k)
            if Y0 is not None:
                M=Y0.reshape(-1,rank).conj().T@sums.reshape(-1,rank)
                M+=sums.reshape(-1,rank).conj().T@term.reshape(-1,rank)
            else:
                for t in range(0,rank,chunk):
                    rr=slice(t,t+chunk)
                    A=d*self.coupling(ii[rr],jj[rr])
                    M[rr,sl]=A.reshape(-1,len(ii[rr])).conj().T@sums.reshape(-1,len(ii[sl]))
                    del A
            del term,sums,Y
        del Y0
        asym=np.max(abs(M-M.T.conj()))
        assert asym<1e-10
        M+=base
        M=(M+M.conj().T)*.5
        # Eliminate the remaining components of other sites.
        me=M[:b,:b]
        if rank>b:
            B=np.diag(eta[ii[b:]])-M[b:,b:]
            eig,U=la.eigh(B)
            gap=min(abs(eig))
            sol=U@((U.conj().T@M[b:,:b])/eig[:,None])
            me=me+M[:b,b:]@sol
            amplification=(1+la.norm(sol)**2)/(1-cutoff/gap)
            assert cutoff<gap/10.
        else:
            amplification=1.
        asymtag=np.max(abs(me-me.conj().T))
        relative=asymtag/max(1.,la.norm(me))
        assert relative<1e-8
        vals,V=la.eigh((me+me.conj().T)*.5)
        margin=np.min(abs(vals-.125))
        assert cutoff*amplification<margin/10, (margin,cutoff*amplification)
        mask=vals>.125
        vals,V=vals[mask],V[:,mask]
        width=len(vals)
        err=0.;err2=0.
        if not width:
            ret=np.empty((0,7))
        else:
            S=np.zeros((n,b,width),complex)
            S[0]=V
            if rank>b:S[ii[b:],jj[b:]]=sol@V
            projection=np.sum(abs(S)**2,axis=(0,1))**.5
            S/=projection
            # Reconstruct actual full-space vectors with a fresh high solve.
            W=d*self.ft(self.E@self.ft(S),inverse=True)
            X=W.copy()
            for k in range(90):
                X2=W+self.act(X,d)
                if la.norm(X2-X)<1e-14:
                    X=X2
                    break
                X=X2
            else:raise ArithmeticError('reconstruction')
            S+=d*X
            S=self.U@S
            S/=np.sum(abs(S)**2,axis=(0,1))**.5
            mass=np.sum(abs(S)**2,axis=1)
            # Test against original (uneliminated) blocks in Fourier space.
            Z=self.ft(S,unit=True)
            diag=S*eta[:,None,None]
            diag[0]=S[0]*vals
            res=self.symbols[0]@Z-self.ft(diag,unit=True)
            err=float(la.norm(res))
            assert err<1e-8,err
            cols=[]
            for j in range(1,5):
                a=np.sum(Z.conj()*(self.symbols[j]@Z),axis=(0,1))
                assert np.max(abs(a.imag))<1.e-10
                cols.append(a.real)
            assert min(cols[0])>0.
            ret=np.column_stack([vals,*cols,mass[0],(mass**2).sum(axis=0)])
            if diagnostic and n*b<=12000:
                ids=self.idx
                for j in range(1,5):
                    v=self.ker.contract(j,ids,S.reshape(-1,width))
                    err2=max(err2,np.max(abs(cols[j-1]-v)))
                assert err2<1e-9
        self.maxerr=np.maximum(self.maxerr,[rank,kmax,cutoff,asym,relative,cutoff*amplification/margin,err,err2])
        self.count+=1
        if self.verbose and (self.count==1 or self.count%16==0):
            print('max diagnostics at',self.count,self.maxerr,flush=True)
        if vectors:
            return ret,(S if width else np.empty((n,b,0),complex))
        return ret

"""Build floating-point search data. Only this cache is written to TMPDIR."""
from pathlib import Path
import os
import numpy as np
from math import comb, factorial
from functools import lru_cache
import time
import basis
from flint import ctx
ctx.prec=160


def fn(mat):
    return np.array([[float(v) for v in row] for row in mat.tolist()])


def precompute(L,K,folder):
    folder.mkdir(parents=True,exist_ok=True)
    t=time.perf_counter()
    M=len(basis.basis(L))
    ke,ko=basis.kernels(L)
    np.savez(folder/'base',ke=fn(ke).reshape(M,L+1,-1),ko=fn(ko).reshape(M,L+1,-1),
             tail=fn(basis.state_tail(L,K)))
    for ell in range(K-1):
        sec=basis.sector(L,K,ell)
        even,(tables,N,m),light=sec
        kw={'O':np.stack([fn(T).reshape(N+1,m+1,M) for T in tables])}
        if even is not None:
            kw['E']=fn(even)
        if light:
            den,tabs,N0,m0=light
            kw['S']=np.stack([fn(T).reshape(N0+1,m0+1,M) for T in tabs])
            kw['D']=np.array([float(c) for c in den.coeffs()])
        np.savez(folder/f'{ell}',**kw)
        print('Build',L,K,ell,round(time.perf_counter()-t,2),flush=True)
    (folder/'ok').touch()


def cachedir(L,K):
    root=Path(os.environ.get('TMPDIR','./.tmp'))
    return root/f'cache-{L}-{K}'


class Tables:
    def __init__(self,L,K,sc=6.,MXL=None):
        self.L=L;self.K=K
        self.sc=sc
        if MXL is None: MXL=L
        folder=cachedir(MXL,K)
        if not (folder/'ok').exists():
            precompute(MXL,K,folder)
        mn=basis.basis(MXL)
        mm=[mn.index(key) for key in basis.basis(L)]
        self.n=len(basis.derivatives(L,1))
        b=np.load(folder/'base.npz')
        self.ker=[b[k][mm,:L+1,:self.n] for k in ['ke','ko']]
        # use analytic tail for shape when L!=MXL
        self.tail=fn(basis.state_tail(L,K))
        if sc>0:
            wts=np.array([comb(L,i)*sc**(-i) for i in range(L+1)])
        else:
            wts=np.array([(-sc)**i/factorial(i) for i in range(L+1)])
        if sc>0:
            self.tail/=np.repeat([(K/sc)**(L-i)*(1+K/sc)**i for i in range(L+1)],L//2+1)[:,None]
        else:
            self.tail/=(self.tail[:,:L+1]@wts)[:,None]
        self.ell=[[],[]]
        self.bounds=[[],[]]
        W=[[],[]]
        E,O=[],[]
        for l in range(K-1):
            f=np.load(folder/f'{l}.npz')
            if l==0:
                self.S=np.ascontiguousarray(f['S'][:,:,:f['S'].shape[2]+L-MXL,mm])
                self.D=f['D']
            if l%2==0:
                T=f['E']
                T=np.ascontiguousarray(T[:len(T)+L-MXL,mm])
                w=np.abs(T[:,:L+1])@wts
                n=len(w)
                self.ell[0].append(l)
                self.bounds[0].append(n)
                W[0].append(w)
                E.append(T/w[:,None])
            T=f['O']
            T=np.ascontiguousarray(T[:,:,:T.shape[2]+L-MXL,mm])
            w=np.einsum('i,ijk,k->j',.8**np.arange(T.shape[1]),abs(T[0,:,:,:L+1]),wts)
            n=len(w)
            self.ell[1].append(l)
            self.bounds[1].append(n)
            W[1].append(w)
            O.append(T/w[None,None,:,None])
        self.W=W
        self.E=np.concatenate(E)
        self.O=[np.ascontiguousarray(np.concatenate([(v[:,p] if p<v.shape[1] else np.zeros_like(v[:,0])) for v in O],axis=1)) for p in range(K)]
        self.O=np.array(self.O)
        self.bound=[np.cumsum([0]+r) for r in self.bounds]

    def k(self,p,odd):
        return np.einsum('j,ijk->ik',p**np.arange(self.L+1),self.ker[odd])
    def light(self,D,q,alt=True):
        t=D-.5
        ev=np.einsum('p,x,upxm->um',q**np.arange(self.S.shape[1]),t**np.arange(self.S.shape[2]),self.S,optimize=True)
        return ev/np.polynomial.polynomial.polyval(t,self.D)
    def odd(self,q):
        return np.tensordot(q**np.arange(self.K),self.O,axes=1)
    def weights(self,od,l,points):
        w=self.W[od][l if od else l//2]
        z=np.array(points).reshape(-1,1)
        V=w*np.power(np.minimum(z,1.),np.arange(len(w)))*np.power(1./np.maximum(z,1.),np.arange(len(w)-1,-1,-1))
        return V/V.sum(1,keepdims=True)

if __name__=='__main__':
    import sys
    L,K=map(int,sys.argv[1:3])
    a=Tables(L,K)
    print(a.S.shape,a.E.shape,a.O.shape,np.max(abs(a.O)))

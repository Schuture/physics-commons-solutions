"""Optional local acceleration for floating point phase searches.
From submission:
 g++ -O3 -ffast-math -march=native -fPIC -shared scripts/orbit_kernel.cpp -o ../.tmp/orbit_kernel.so
 export ORBIT_KERNEL=$PWD/../.tmp/orbit_kernel.so OPENBLAS_NUM_THREADS=1
 python3 scripts/fast_orbit.py
"""
import os
import ctypes as ct
from pathlib import Path
import time
from flat_search import Orbit as Original, grid, Spectrum,np,pi

lib=ct.CDLL(str(Path(os.environ['ORBIT_KERNEL']).resolve()))
kernel=lib.inverse_product
ptr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
kernel.argtypes=[ct.c_int]*3+[ptr]*5
kernel.restype=None


class Orbit(Original):
    def __init__(self,s,coeffs=22):
        super().__init__(s,coeffs)
        self.C=self.C@self.Minv.T
        self.m=np.ascontiguousarray(s.m)
        self.g=np.ascontiguousarray(s.g)

    def product(self,p,x,trans=0):
        coord=self.m+.5*self.g*np.cos(p)
        x=np.ascontiguousarray(x)
        out=np.empty_like(x)
        kernel(len(p),self.n,trans,self.m,self.g,x,np.ascontiguousarray(coord),out)
        return out

    def abel(self,p):
        # Sum sin(k p)/k via the recurrence to avoid repeated trig calls.
        N=len(self.freq)
        x=np.empty((len(p),N,self.n))
        x[:,0,:]=np.sin(p)
        mult=2*np.cos(p)
        if N>1:x[:,1,:]=mult*x[:,0,:]
        for k in range(2,N):
            x[:,k,:]=mult*x[:,k-1,:]-x[:,k-2,:]
        return p+x.reshape(len(p),-1)@self.C

    def inverse(self,a,init=None,tol=2.e-10,iters=40):
        p=a.copy() if init is None else init.copy()
        for k in range(iters+1):
            err=self.abel(p)-a
            size=np.amax(abs(err),axis=1)
            if size.max()<=tol: return p
            active=size>tol
            P=p[active,:]
            change=self.product(P,err[active,:]@self.H.T)
            fac=np.maximum(1.,abs(change).max(axis=1)/1.6)
            p[active]=P-change/fac[:,None]
        raise RuntimeError(f'continued Newton failure {size.max():.3g} in {active.sum()} samples')

    def valgrad(self,a,init=None,tol=2.e-10):
        p=self.inverse(a,init,tol=tol)
        value=-np.cos(p)@self.s.g
        grad=self.product(p,np.sin(p)*self.s.g,1)@self.H
        return value,grad,p


def test():
    rng=np.random.default_rng(1219)
    print('Testing C++ accelerated product against original computation')
    for n in (3,17,64,140,400):
        s=Spectrum(*grid(n))
        faster=Orbit(s,16)
        orig=Original(s,16)
        p=rng.random((7,n))*2*pi
        x=rng.standard_normal((7,n))
        A=orig.abelprime_inv(p)
        e=np.max(abs((A@x[:,:,None])[:,:,0]-faster.product(p,x)))
        f=np.max(abs((x[:,None,:]@A)[:,0,:]-faster.product(p,x,1)))
        assert max(e,f)<1.e-10
        aa=orig.abel(p)
        z=np.max(abs(aa-faster.abel(p)))
        assert z<1.e-10
        q,D,w=faster.valgrad(aa)
        v=np.max(abs(w-p))
        assert v<1.e-8
        q1,D1,w1=orig.valgrad(aa)
        assert np.max(abs(q-q1))<1.e-9 and np.max(abs(D-D1))<1.e-9
        print(f'n={n} forward error={e:.3g} transpose error={f:.3g} phase error={z:.3g}, inverse error={v:.3g}')
        arr=rng.random((128,n))*2*pi
        start=time.perf_counter()
        faster.batched(arr,tol=4.e-7)
        print('seconds per batch of 128 %.6g'%(time.perf_counter()-start))


if __name__=='__main__':
    test()

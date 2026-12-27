#!/usr/bin/env python3
"""Self-contained rerun of the finite proof. No precomputed spectral data."""
from material import *
import sys
import ctypes as ct
import subprocess
import tempfile
from pathlib import Path
import scipy.linalg as la

if not __debug__: raise RuntimeError('keep assertions enabled')
here=Path(__file__).resolve().parent

def library(tmp):
    name=Path(tmp)/'positive.so'
    subprocess.run(['g++','-std=c++17','-O3','-march=native','-fPIC','-shared',
                    '-fno-fast-math','-ffp-contract=off',str(here/'positive.cpp'),
                    '-o',str(name)],check=True)
    lib=ct.CDLL(str(name))
    mat=np.ctypeslib.ndpointer(dtype=np.float64,flags=['C_CONTIGUOUS','ALIGNED'])
    lib.prove.argtypes=[ct.c_int,mat,mat,mat,mat,ct.c_double,ct.c_int]
    lib.prove.restype=ct.c_int
    lib.build_guess.argtypes=[ct.c_int,mat,mat,mat,mat]
    lib.build_guess.restype=None
    return lib

def initial():
    g,x,w,k,l,u=np.array([[0,0,0],[1,0,0],[1,.5,0],[.75,.75,0],[.5,.5,.5],[1,.25,.25]])
    return [np.array(t) for t in ((g,x,w,u),(g,w,k,l),(g,w,l,u))]

def bisect(t):
    assert np.max(abs(t))<=1 and np.all(t*2**20==np.floor(t*2**20))
    d=np.sum((t[:,None,:]-t[None,:,:])**2,axis=2)
    i,j=np.unravel_index(d.argmax(),(4,4))
    assert i!=j
    a=t.copy();b=t.copy()
    a[i]=b[j]=(t[i]+t[j])/2
    return a,b,d[i,j]*.375

def make_labels(R100):
    # radius R100/100 about minus (5,2,1)/8, all-even / all-odd reciprocal lattice
    assert 260<=R100<=930
    def dist(m):return sum((8*x+y)**2 for x,y in zip(m,(5,2,1)))
    m=[p for p in it.product(range(-11,12),repeat=3)
       if p[0]%2==p[1]%2==p[2]%2 and 10000*dist(p)<=64*R100**2]
    m.sort(key=dist)
    assert m[0]==(0,0,0) and 3*len(m)<=2048
    return np.array(m,np.int64)

def solve(lib, modes, G, w, lower):
    count=[0]*61
    n=len(modes)
    m=modes.astype(np.float64)
    G=np.ascontiguousarray(G)
    assert G.shape==(n,n) and np.all(G==G.T)
    assert .1 < w < .85 and w*2**18==int(w*2**18)
    def rec(t,d,V=None):
        assert d<60
        a,b,h=bisect(t)
        val=w*w+(h if lower else 0)
        count[d]+=1
        if h<=.05:
            # any proposal is acceptable, only the return value of prove counts
            if V is not None and not lower and lib.prove(n,m,G,t,V,val,lower)==1:
                return
            A=np.empty((3*n,3*n))
            lib.build_guess(n,m,G,t.mean(axis=0),A)
            U=la.eigh(A,subset_by_index=(0,2),overwrite_a=True,check_finite=False)[1]
            V=np.ascontiguousarray(U)
            assert V.shape==(3*n,3)
            if lib.prove(n,m,G,t,V,val,lower)==1: return
        rec(a,d+1,V)
        rec(b,d+1,V)
    for t in initial(): rec(t,0)
    nn=sum(count)
    depth=max(i for i,x in enumerate(count) if x)
    print('certified', '3rd band above' if lower else '2nd band below',
          w,'leaves',(nn+3)//2,'depth',depth,'tree',count[:depth+1],flush=True)

def certify(lib,n,j,c,degree,R100,bot,top):
    print('parameters',n,j,c,degree,R100,bot,top,flush=True)
    assert 0<bot<top<2**18
    # Outside labels have |m+k|>R-.75 for every k in the wedge.
    # The vertices have squared distance <=30/64 from the chosen center.
    K=F(R100,100)-F(3,4)
    T=F(top,2**18)**2
    alpha=T/(K*K-c*T)
    assert 0<alpha<=1
    modes=make_labels(R100)
    print('modes',len(modes),'K',K,'alpha',alpha,flush=True)
    mat=make_tables(modes,n,j,c,degree)
    L,U=gram_bounds(modes,mat,c,alpha)
    solve(lib,modes,L,top/2**18,True)
    solve(lib,modes,U,bot/2**18,False)
    print('complete continuum gap encloses',bot,'through',top,'in units of 2^-18',flush=True)

if __name__=='__main__':
    with tempfile.TemporaryDirectory() as tmp:
        lib=library(tmp)
        try:
            if len(sys.argv)==8:
                certify(lib,*map(int,sys.argv[1:]))
            else:
                assert len(sys.argv)==1
                certify(lib,48,32,4,112,520,185860,186122)
        finally:
            # Let a network filesystem unlink the library before rmdir.
            import _ctypes
            _ctypes.dlclose(lib._handle)

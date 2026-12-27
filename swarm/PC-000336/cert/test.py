#!/usr/bin/env python3
"""Independent numerical stress tests for the continuum proof.

These test the formulas, including negative controls. None are needed as
premises by the finite positive certificates. Re-run from any directory.
"""
from certify import *
import occupied as oc
import scipy.special as sp
from collections import Counter

rng=np.random.default_rng(3620336)
def exact_convolution():
    base={v:(-1 if min(v)==max(v) else 1) for v in it.product((-1,1),repeat=3)}
    poly={(0,0,0):1}
    nchecks=0
    for s in range(13):
        for m in it.product(range(-s,s+1,2),repeat=3):
            a,b=signed_label(m)
            assert poly[m]==b*power_coeff(s,a)
            nchecks+=1
        z=Counter()
        for v,w in poly.items():
            for k,m in base.items():
                z[tuple(a+b for a,b in zip(v,k))]+=m*w
        poly=z
    print('exact convolution checks',nchecks)

def fft_matrix(e,m):
    a=np.fft.fftn(e)/e.size
    w=(m[:,None]-m).transpose(2,0,1)
    return a[tuple(w)].real
def angles(N,center=False):
    x=np.arange(N)+(.5 if center else 0)
    if center:x-=N/2
    x=x*(2*np.pi/N)
    return np.meshgrid(x,x,x,indexing='ij',sparse=True)
def input_profile(x,y,z):
    return 181/512*(np.cos(x+y-z)+np.cos(x-y+z)+np.cos(-x+y+z)-np.cos(x+y+z))
def profile(x,y,z,n,j,c,inv=False):
    arg=input_profile(x,y,z)
    return 1+(c-1)*sp.betainc(j,n+1-j,.5*(1+(-1 if inv else 1)*arg))

def inversion(n,j,c):
    # Independent tensor-product quadrature
    N=128
    x,y,z=angles(N)
    t=profile(x,y,z,n,j,c)
    m=make_labels(320)
    mat=make_tables(m,n,j,c,112,verbose=False)
    B,S,G=[fft_matrix(v,m) for v in (t,t*t,1/t)]
    err=[np.max(abs(a-b/D)) for a,b in zip((B,S,G),mat)]
    L,U=gram_bounds(m,mat,c,F(1,9),verbose=False)
    LL=la.inv(B+(S-B@B)/9)
    margins=[la.eigvalsh(LL-L)[0],la.eigvalsh(U-G)[0]]
    print('FFT test',n,'max errors',*[f'{v:.4g}' for v in err],
          'minimum margins',*[f'{v:.4g}' for v in margins])
    assert max(err[:2])<1e-12 and err[2]<float(TOL) and min(margins)>0
    return m,L,U
def cross_matrix(m,G,k):
    # Form as cross products on Cartesian basis, rather than (C1)
    p=m+k
    cross=np.cross(p[:,None,:],np.eye(3))
    C=cross.reshape(-1,3)
    M=(C@C.T)*np.kron(G,np.ones((3,3)))
    for i in range(len(m)):
        if np.any(m[i]):M[3*i:3*i+3,3*i:3*i+3]+=np.outer(p[i],p[i])
    return M
def convexity(m,L,U):
    errs=[]
    for ntri,T in enumerate(initial()):
        for j in range(4):
            a,b,h=bisect(T)
            p=rng.dirichlet([2]*4)
            k=p@T
            v=p@(T**2).sum(axis=1)-k@k
            assert 0<=v<=h
            for G in (L,U):
                A=sum(w*cross_matrix(m,G,x) for w,x in zip(p,T))-cross_matrix(m,G,k)
                ma=la.eigvalsh(A)
                assert ma[0]>-1e-11
                if G is L:assert ma[-1]<=v+1e-11
                errs.append(ma[0])
            T=[a,b][j%2]
    print('leaf convexity and variance, min eigenvalue %.5g'%min(errs))

def schur_test():
    mm=[]
    for _ in range(32):
        n=32;r=9;c=6
        Q=la.qr(rng.normal(size=(n,n)))[0]
        B=(Q*rng.uniform(1,c,n))@Q.T
        tau=rng.uniform(.005,.14)
        A=la.inv(B)-np.diag([0]*r+[tau]*(n-r))
        exact=A[:r,:r]-A[:r,r:]@la.solve(A[r:,r:],A[r:,:r])
        lower=la.inv(B[:r,:r]+tau/(1-c*tau)*(B[:r,r:]@B[r:,:r]))
        mm.append(la.eigvalsh(exact-lower)[0])
    print('finite tail Schur min margin %.4g'%min(mm));assert min(mm)>0

def occupation():
    pos,w,tab=oc.step()
    j=oc.J
    errs=[]
    # points in cubes, including all corner directions
    for corner in list(it.product((-1,1),repeat=3))+[None]*8:
        offset=rng.uniform(-1,1,pos.shape) if corner is None else np.asarray(corner)
        r=(pos+offset)/(2*j)
        e=profile(*(2*np.pi*r.T),32,21,6,inv=True)
        t=np.clip((1-la.norm(r/np.array([.32,.28,.24]),axis=1))/.35,0,1)
        b=t**3*(10-15*t+6*t**2)
        drop=1/e-1/(e+8*b)
        errs.append(min(drop-w/oc.A))
    print('pointwise reciprocal drop, minimum slack %.5g'%min(errs))
    assert min(errs)>0
    a=np.arange(-j,j+1)
    nom=np.array([oc.trig(int(x)) for x in a])/oc.Z
    sip=np.array([oc.trig(int(x),True) for x in a])/oc.Z
    err=max(max(abs(nom-np.cos(np.pi*a/j))),max(abs(sip-np.sinc(a/j))))
    print('cosine/sinc max discrepancy %.5g'%err)
    assert err<1/oc.Z

def trusted_cpp(m,L,U):
    import _ctypes
    with tempfile.TemporaryDirectory() as tmp:
        lib=library(tmp)
        err=0
        for j in range(10):
            k=rng.random(3)
            A=np.empty((3*len(m),3*len(m)))
            lib.build_guess(len(m),m.astype(float),L,k,A)
            err=max(err,np.max(abs(A-cross_matrix(m,L,k))))
        assert err<1e-12
        print('native cross products max discrepancy %.5g'%err)
        # force invalid shifts on both sides and verify rejection
        k=np.zeros((4,3));k[:]=[.5,.5,.5]
        V=np.zeros((3*len(m),3))
        mf=m.astype(float)
        assert not lib.prove(len(m),mf,L,k,V,.5,1)
        assert not lib.prove(len(m),mf,U,k,V,.5,0)
        V[:]=la.eigh(cross_matrix(m,L,k[0]))[1][:,:3]
        assert not lib.prove(len(m),mf,L,k,V,1.2,1)
        assert not lib.prove(len(m),mf,U,k,V,.01,0)
        _ctypes.dlclose(lib._handle)
        fn=Path(tmp)
        src=fn/'test.cpp'
        src.write_text('#include "positive.cpp"\nextern "C" int testpositive(int n, double *mat){return positive(n,mat);}\n')
        subprocess.run(['g++','-I',str(here),'-std=c++17','-O3','-march=native','-fno-fast-math','-ffp-contract=off','-fPIC','-shared',str(src),'-o',str(fn/'test.so')],check=True)
        z=ct.CDLL(str(fn/'test.so'))
        z.testpositive.argtypes=[ct.c_int,np.ctypeslib.ndpointer(dtype=np.float64,flags=['C_CONTIGUOUS'])]
        z.testpositive.restype=ct.c_int
        nc=0;pc=0
        for n in (8,63,191):
            for j in range(8):
                Q=la.qr(rng.normal(size=(n,n)))[0]
                vals=np.geomspace(.01,200,n)
                for delta in (-1.,-2**-16,-2**-26,2**-26,2**-16,1.):
                    vals[0]=delta
                    M=(Q*vals)@Q.T
                    ans=z.testpositive(n,M)
                    if delta<0:
                        assert not ans; nc+=1
                    else:
                        assert ans; pc+=1
        _ctypes.dlclose(z._handle)
        print('Cholesky false-claim rejections',nc,'valid controls',pc)
if __name__=='__main__':
    exact_convolution();schur_test()
    inversion(48,32,4)
    m,L,U=inversion(32,21,6)
    convexity(m,L,U);trusted_cpp(m,L,U)
    occupation()

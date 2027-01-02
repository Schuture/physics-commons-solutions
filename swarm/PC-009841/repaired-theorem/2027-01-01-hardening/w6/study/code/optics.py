"""Full finite click distributions and the spectrum on positive support."""
import os
for var in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[var] = '1'
from functools import lru_cache
import ctypes as ct
from pathlib import Path
import numpy as np
import scipy.sparse as sp
from scipy import linalg
from scipy.sparse.linalg import eigsh

DATA = Path(__file__).resolve().parent / 'data'

@lru_cache(None)
def compiled():
    lib = ct.CDLL(os.path.abspath(os.environ.get('W6_LIB','.tmp/clicks.so')))
    lib.clicks.argtypes = [ct.c_int,np.ctypeslib.ndpointer(np.complex128,flags='C_CONTIGUOUS'),
                           np.ctypeslib.ndpointer(np.longdouble,flags='C_CONTIGUOUS')]
    lib.clicks.restype = None
    return lib

def frame(m,k,rng,phase=True,thin=False):
    # complex QR with positive R diagonal, then first k columns
    z = rng.normal(size=(m,k if thin else m)) + 1j*rng.normal(size=(m,k if thin else m))
    q,r = np.linalg.qr(z)
    if phase:
        d = np.diag(r)
        q *= d / np.abs(d)
    return q[:,:k]

def pair(u,nu=2.0):
    # nu can be a vector of input means
    z = np.array(nu, dtype=float)
    a = (u * np.sqrt(z/(1+z))) @ u.T
    return np.ascontiguousarray((a+a.T)/2,dtype=np.complex128)

@lru_cache(None)
def masks(m):
    return (np.arange(2**m)[:,None] >> np.arange(m) & 1).astype(bool)

def positive(B):
    # Mixed derivative has nonzero highest part iff no clicked row vanishes
    # on the clicked columns. The input matrix must encode structural zeros.
    b = masks(len(B))
    return np.all(~b | (b @ (B!=0)),axis=1)

def mass(B, keep=None, raw=False):
    m = len(B)
    assert 1<=m<=12
    p = np.empty(2**m, dtype=np.longdouble)
    compiled().clicks(m,np.ascontiguousarray(B,np.complex128),p)
    if keep is not None:
        p[~keep] = 0
    if not raw:
        p /= p.sum()
    return np.array(p,dtype=float)

def mass_mp(B,dps=60):
    """Independent complex determinant formula, no C++ recursion."""
    import mpmath as mp
    m = len(B)
    keep = positive(B)
    with mp.workdps(dps):
        p = [mp.mpf(1)]
        b = mp.matrix(B.tolist())
        for a in masks(m)[1:]:
            ids = np.flatnonzero(a).tolist()
            c = mp.matrix([[b[i,j] for j in ids] for i in ids])
            z = mp.det(mp.eye(len(ids))-c.H*c)
            assert z.real>0 and abs(z.imag)<mp.sqrt(mp.eps)
            p.append(1/mp.sqrt(z.real))
        den = p[-1]
        for bit in range(m):
            for s in range(2**m):
                if s & (1<<bit):
                    p[s] -= p[s^(1<<bit)]
        for i in range(len(p)):
            if not keep[i]:
                assert abs(p[i]/den)<mp.sqrt(mp.eps)
                p[i] = mp.mpf(0)
            else:
                assert p[i]>0
        return np.array([float(z/den) for z in p])

@lru_cache(None)
def proposal(m):
    s = np.arange(2**m,dtype=np.int32)
    t = np.column_stack([s]+[s^(1<<i) for i in range(m)])
    a = np.full(t.shape, .5/m)
    a[:,0] = .5
    return sp.csr_matrix((a.ravel(),t.ravel(),np.arange(0,t.size+1,m+1,dtype=np.int32)),
                          shape=(len(s),len(s)))

def factor(p):
    """R=diag(sqrt(p)) H diag(1/sqrt(p H)) restricted to reachable masks."""
    assert np.all(p>=0) and abs(np.sum(p)-1)<2e-12
    h = proposal(len(p).bit_length()-1)
    q = h @ p
    x = h.copy()
    sqp = np.sqrt(p)
    d = np.sqrt(q)
    d[d==0] = 1
    x.data *= np.repeat(sqp, len(p).bit_length())/d[x.indices]
    if np.any(p==0):
        x = x[p>0][:,q>0]
    return x

@lru_cache(None)
def start(n):
    return np.random.default_rng(646+n).normal(size=n)

def spectrum(p, dense=False, tol=3e-12, vector=False):
    """Return gap, residual on the nonconstant vector, and optionally that vector.
    Compress to support. Remove the known stationary vector by rank one.
    """
    R = factor(p)
    n = R.shape[0]
    if n == 1:
        assert not vector
        return 1.,0.
    u = np.sqrt(p[p>0])
    if dense or n<=30:
        k = (R@R.T).toarray()
        e,v = linalg.eigh(k,driver='evd')
        assert abs(e[-1]-1)<1e-12 and e[0]>-1e-12
        lam = e[-2]
        f = v[:,-2]
    else:
        Rt = R.T.tocsr()
        def mv(v):
            return R@(Rt@v) - u*(u@v)
        mat = sp.linalg.LinearOperator((n,n), matvec=mv,dtype=float)
        e,v = eigsh(mat, k=1,which='LA',ncv=16,tol=tol,v0=start(n))
        lam = e[0]
        f = v[:,0]
    err = np.linalg.norm(R@(R.T@f) - lam*f)
    out = (float(1-lam),float(err))
    return out+(f,) if vector else out

def checked(B, high=False, dense=False):
    keep = positive(B)
    p = mass(B,keep)
    mpdiff = None
    if high or np.min(p[keep]) < 2e-13:
        y = mass_mp(B)
        mpdiff = float(np.max(np.abs(p-y)))
        assert mpdiff<1e-10
        p = y
    assert np.all(p[keep]>0)
    gap,err = spectrum(p,dense=dense)
    assert err < 1e-10
    return dict(gap=gap, residual=err, support=int(keep.sum()), min_p=float(p[keep].min()),
                mpdiff=mpdiff)

def bounds(m,nu):
    e = (np.sqrt(1+nu)+np.sqrt(nu))**2
    c1 = 40*e+1
    cr = 8*c1*c1
    return (1/(2*e*(2*cr+1)*m),1/(17*(1+nu)*m))

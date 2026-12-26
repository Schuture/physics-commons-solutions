"""Small finite matrices. Floating point checks only. Sites ordered from MSB."""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from functools import lru_cache
from math import gamma

V = np.pi/2
F = 2*np.log(gamma(.25)/(2*gamma(.75)))

def bits(n):
    return (np.arange(2**n)[:,None] >> np.arange(n-1,-1,-1)[None,:]) & 1

def marshall(n):
    return (-1.)**bits(n)[:,::2].sum(axis=1)

def H(n):
    s = np.arange(1<<n)
    b = bits(n)
    diag = np.zeros(len(s))
    rows, cols, vals = [], [], []
    for i in range(n):
        j = (i+1)%n
        x = b[:,i] != b[:,j]
        diag += .25-.5*x
        t = s[x]
        rows.extend(t)
        cols.extend(t ^ ((1<<(n-i-1))+(1<<(n-j-1))))
        vals.extend([.5]*len(t))
    return coo_matrix((np.r_[vals,diag], (np.r_[rows,s],np.r_[cols,s])),
                      shape=(len(s),len(s))).tocsr()

@lru_cache(None)
def ground(n):
    h = H(n)
    sel = np.flatnonzero(bits(n).sum(axis=1)==n//2)
    e, x = eigsh(h[sel][:,sel], k=1, which="SA", v0=marshall(n)[sel],tol=1e-13)
    v = np.zeros(h.shape[0])
    v[sel] = x[:,0]
    v *= np.sign(v @ marshall(n))
    assert np.linalg.norm(h @ v-e[0]*v) < 1e-10
    return e[0], v

def T(n,u=.5):
    # T(u) with a=1-u, b=u, c=1. Auxiliary 2x2 blocks.
    L = np.array([[1-u,0,0,0],[0,u,1,0],[0,1,u,0],[0,0,0,1-u]])
    L = L.reshape(2,2,2,2).transpose(0,2,1,3)
    M = np.eye(2).reshape(2,2,1,1)
    for i in range(n):
        M = np.einsum('abij,bckl->acikjl',M,L,optimize=True).reshape(2,2,2**(i+1),2**(i+1))
    return M[0,0]+M[1,1]

def reduce(v,n,sites):
    sites=list(sites)
    x = v.reshape([2]*n).transpose(sites+[j for j in range(n) if j not in sites]).reshape(2**len(sites),-1)
    return x @ x.conj().T

def ent(rho):
    p = np.linalg.eigvalsh(rho)
    assert p[0] > -1e-10
    p=p[p>1e-14]
    return -p @ np.log(p)

def trnorm(a):
    return np.linalg.svd(a,compute_uv=False).sum()

def opnorm(a):
    return np.linalg.svd(a,compute_uv=False)[0]

def randmat(rng,n,m):
    return rng.standard_normal((n,m))+1j*rng.standard_normal((n,m))

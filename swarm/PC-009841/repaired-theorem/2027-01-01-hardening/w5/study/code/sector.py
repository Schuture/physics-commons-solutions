"""Fixed-total F2 including the equality curve. Direct and reference estimates."""
import numpy as np
import ctypes as ct
from pathlib import Path
from math import comb,log,prod,factorial
from functools import lru_cache
from optics import haar
from photon import photons
from truth import point

@lru_cache(None)
def library():
    lib=ct.CDLL(str(Path(__file__).resolve().parents[2]/'.tmp'/'sector.so'))
    ptr=np.ctypeslib.ndpointer(dtype=complex,flags='C_CONTIGUOUS')
    lib.sector.argtypes=(ct.c_int,ct.c_int,ptr)
    lib.sector.restype=ct.c_double
    return lib

def weight(A,k,n):
    v=library().sector(len(A),n,np.ascontiguousarray(A))
    assert v>=0
    return v/prod((k/2+i)/(i+1) for i in range(n//2))

def ratio(R,m,k,n):
    h=R.shape[0]
    return weight(R@R.T,k,n)*comb(m+n-1,n)/comb(n-1,h-1)

def sample(pars,seed):
    m,k,n=pars
    rng=np.random.default_rng(seed)
    # Exact number-sector Haar mean then independent random circuit on fixed S.
    h=rng.hypergeometric(m,n-1,n)
    R=haar(rng,m,h)[:k,:].conj().T
    w=ratio(R,m,k,n)
    pt=point(k/m,n/k)
    I=pt.field()['I'] if k*(3*m+n)<2*m*m else 0.
    out=dict(beta=pt.beta,goal=I,w=w,weighted=w*log(w)/m,second=w*w,
             weighted_abs=w*abs(log(w)/m-I),reference_h=h)
    if k in (1,2,3,4,5,6,8):
        U=haar(rng,m,k)
        cnt,e=photons(rng,U,n)
        ll=log(ratio(U[cnt>0],m,k,n))/m
        out.update(direct=ll,direct_abs=abs(ll-I),direct_h=np.count_nonzero(cnt),trace_err=e)
    return out

def design():
    for k in (1,2,3,4):yield 2500,(100*k,k,4*k)
    for k in (1,2,4,6,8):yield 3600,(50*k,k,2*k)
    for m in (100,200,300,400):yield 1800,(m,m,m//50)
    for m,k,n in ((80,50,16),(126,81,14)):
        yield 1600,(m,k,n)

def check():
    # Reconstruct each support by inclusion and exclusion of smaller planes.
    from itertools import combinations
    rng=np.random.default_rng(478)
    largest=0.; total=0
    for m,k in ((6,1),(6,3),(6,6)):
        U=haar(rng,m,k)
        for n in (2,4,6,8,10,12,14,16):
            raw={}
            def supp(S):
                R=U[list(S)]
                A=R@R.T
                x=np.linalg.svd(A,compute_uv=False)**2
                t=[np.sum(x**i) for i in range(1,n//2+1)]
                poly=[1.]
                for i in range(n//2):
                    poly.append(sum(a*b for a,b in zip(t,poly[::-1]))/(2*(i+1)))
                expected=poly[-1]/prod((k/2+i)/(i+1) for i in range(n//2))
                actual=weight(A,k,n) if 0<len(S)<=n else 0.
                raw[S]=actual
                return abs(expected-sum(v for T,v in raw.items() if set(T)<=set(S)))
            for h in range(m+1):
                for S in combinations(range(m),h):
                    largest=max(largest,supp(S)); total+=1
            largest=max(largest,abs(sum(raw.values())-1.))
    print('sector support containment checks',total,'max abs',largest)
    assert largest<1.e-10
if __name__=='__main__': check()

#!/usr/bin/env python3
"""One-marker coefficient benchmark in arbitrary-precision integers.

Both linear vectors are scaled by 1/S and both quadratic matrices by 1/S^2.
The program stores d! S^(2d) times each contracted coefficient as an integer.
The direct route stores the multi-factorial times each ordinary coefficient.
Each equality checked with assert is exact. Time and displayed floating-point
errors are diagnostics. The models used here have no physical input data.
"""
import os
for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
            "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"
import time
import argparse
from itertools import combinations_with_replacement
from math import comb, factorial, isqrt
import numpy as np
from bench import contracted


def make_pair(m, cancel=False):
    rng = np.random.default_rng(19521+m)
    scale = 256
    def side():
        root = isqrt(m)
        bound = (scale**2)//(10*root)
        a = rng.integers(-bound,bound+1,(m,m))
        bound = scale//(2*root)
        b = rng.integers(-bound,bound+1,m)
        return (a+a.T).astype(object),b.astype(object)
    (G,g),(H,h) = side(),side()
    if cancel:
        # A permutation swapping the first and last halves preserves
        # both quadratics, fixes g and negates h.
        assert m%2 == 0
        p = np.roll(np.arange(m),m//2)
        G,g = G+G[p,:][:,p],g+g[p]
        H,h = H+H[p,:][:,p],h-h[p]
    for a in (G,H,g,h):
        assert all(type(v) is int for v in a.flat)
    return scale,(G,g),(H,h)


def trace_contraction(pair,degree):
    """Compute via block powers of [[0,H],[G,0]]."""
    S,(G,g),(H,h) = pair
    m = len(g)
    X = np.eye(m,dtype=object)
    Y = np.eye(m,dtype=object)
    C = [1]
    dlog = [0]
    max_power,max_scalar = 1,1
    # Also bound all running integer sums in dot products by absolute sums.
    max_dot_bound = 1
    for d in range(1,degree+1):
        # At k=d-1, X and Y are the (unique) possibly nonzero
        # blocks in rows 1 and 2. Column order follows the parity of k.
        if d%2:
            v = g@(X@h)+h@(Y@g)
            X,Y = X@H,Y@G
            tr = 0
        else:
            v = g@(X@g)+h@(Y@h)
            X,Y = X@G,Y@H
            tr = X.trace()+Y.trace()
        assert type(v) is int and type(tr) is int
        assert (tr+d*v)%2 == 0
        max_dot_bound = max(max_dot_bound, 2*(m**2)*S**2*max_power)
        max_power = max(max_power,np.max(abs(X)),np.max(abs(Y)))
        max_scalar = max(max_scalar,abs(v),abs(tr),abs(d*v),abs(tr+d*v))
        dlog.append((tr+d*v)//2)
        v = 0
        ratio = 1
        for k in range(1,d+1):
            c = ratio*dlog[k]*C[d-k]
            v += c
            max_scalar = max(max_scalar,ratio,abs(c),abs(v))
            ratio *= d-k
        C.append(v)
    maxdot = int(max_dot_bound).bit_length()
    maxentry = int(max_power).bit_length()
    maxscalar = int(max_scalar).bit_length()
    envelope = ((8*(2*m)**2*S**2*(degree+1)**3)**(degree+1)).bit_length()
    assert max(maxdot,maxentry,maxscalar) <= envelope
    return C,maxentry,maxscalar,maxdot,envelope


def direct(pair,degree):
    S,(G,g),(H,h) = pair
    m = len(g)
    d1 = {(): (1,1,1)}
    d2 = {}
    coefficients = [1]
    abs_sums = [1]
    for d in range(1,degree+1):
        new = {}
        s = 0
        a = 0
        f = factorial(d)
        for x in combinations_with_replacement(range(m),d):
            i,t = x[0],x[1:]
            u,v,z = d1[t]
            u *= g[i]
            v *= h[i]
            z *= 1+t.count(i)
            # Every occurrence supplies one contribution in the derivative.
            for l,j in enumerate(t):
                base = t[:l]+t[l+1:]
                r,p,_ = d2[base]
                u += G[i,j]*r
                v += H[i,j]*p
            new[x] = (u,v,z)
            w = (f//z)*u*v
            s += w
            a += abs(w)
        coefficients.append(s)
        abs_sums.append(a)
        d2,d1 = d1,new
    return coefficients,abs_sums


def run(m,degree,cancel):
    pair = make_pair(m,cancel)
    S,side1,side2 = pair
    start = time.perf_counter()
    C,bp,bs,bd,be = trace_contraction(pair,degree)
    elapsed = time.perf_counter()-start
    indexes = comb(m+degree,degree)
    elapsed2 = "NA"
    if indexes <= 200_000:
        start = time.perf_counter()
        D,abs_sums = direct(pair,degree)
        elapsed2 = f"{time.perf_counter()-start:.6f}"
        assert C == D
        if cancel:
            assert all(t == 0 for t in C[1::2])
            assert min(abs_sums[1::2]) > 0
    def fp(side):
        return side[0].astype(complex)/S**2, side[1].astype(complex)/S
    a = contracted(fp(side1),fp(side2),degree)
    b = [v/(S**(2*i)*factorial(i)) for i,v in enumerate(C)]
    err = max(abs(x-y) for x,y in zip(a,b))
    if cancel:
        err_odd = f"{max(abs(x) for x in a[1::2]):.3e}"
    else:
        err_odd = "NA"
    print(f"{m},{degree},{int(cancel)},{indexes},{elapsed:.6f},{elapsed2},{bp},{bs},{bd},{be},{err:.3e},{err_odd}",flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--max-m",type=int,default=128)
    args = ap.parse_args()
    print("m,D,permutation_cancellation,indices,power_s,direct_s,max_power_bits,max_scalar_bits,dot_bound_bits,crude_bits,max_float_abs,odd_float_abs",flush=True)
    for m in [4,6,8,10,12,16,24,32,48,64,96,128,192,256,384,512]:
        if m <= args.max_m:
            run(m,2*(m.bit_length()-1),False)
            if m in (8,12):
                run(m,2*(m.bit_length()-1),True)


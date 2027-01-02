#!/usr/bin/env python3
"""One-marker specialization of the W11 contraction, against dense coefficients.
Numerical only. Use one BLAS thread for repeatable timings.
"""
import os
for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
            "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"
import argparse
import itertools
import math
import statistics
import time
import platform
import numpy as np


def make_case(m, seed):
    rng = np.random.default_rng(seed)
    def complex_normal(shape):
        return (rng.normal(size=shape) + 1j*rng.normal(size=shape))/math.sqrt(2)
    def side():
        z = complex_normal((m, m))
        return ((z + z.T)*0.27/math.sqrt(2*m), complex_normal(m)*0.4/math.sqrt(m))
    return side(), side()


def contracted(left, right, degree):
    """[t^d] exp(1/2 d/dz^T tV d/dz) exp(1/2 z^THz+b^Tz) at zero.
    The diagonal blocks of H are G and conj(H_right). V swaps the blocks.
    """
    G, g = left
    H, h = [np.conj(x) for x in right]
    zero = np.zeros_like(G)
    A = np.block([[zero, H], [G, zero]])
    b = np.r_[g, h]
    Vb = np.r_[h, g]
    P = np.eye(len(A), dtype=A.dtype)
    log = [0j]
    coeff = [1+0j]
    for d in range(1, degree+1):
        quadratic = b @ (P @ Vb)
        P = P @ A
        log.append(0.5*(P.trace()/d + quadratic))
        coeff.append(sum(k*log[k]*coeff[d-k] for k in range(1, d+1))/d)
    return np.array(coeff)


def enumerated(left, right, degree):
    """Explicit ordinary monomial arrays via first derivatives of each Gaussian.
    A sorted tuple of repeated indices represents one multi-index.
    """
    G, g = left
    H, h = right
    prev2 = {}
    prev1 = {(): (1+0j, 1+0j, 1)}
    coeff = [1+0j]
    for d in range(1, degree+1):
        here = {}
        total = 0j
        for a in itertools.combinations_with_replacement(range(len(g)), d):
            i, rest = a[0], a[1:]
            multiplicity = 1 + rest.count(i)
            old_left, old_right, old_fact = prev1[rest]
            x, y = g[i]*old_left, h[i]*old_right
            for p, j in enumerate(rest):
                if p and rest[p-1] == j:
                    continue
                sub = rest[:p] + rest[p+1:]
                c, e, _ = prev2[sub]
                x += G[i,j]*c
                y += H[i,j]*e
            x /= multiplicity
            y /= multiplicity
            fact = old_fact*multiplicity
            here[a] = (x,y,fact)
            total += fact*x*y.conjugate()
        coeff.append(total)
        prev2, prev1 = prev1, here
    return np.array(coeff)


def timed(f, args, repeats):
    durations = []
    for _ in range(repeats):
        start = time.perf_counter()
        value = f(*args)
        durations.append(time.perf_counter()-start)
    return value, statistics.median(durations)


def main():
    cli = argparse.ArgumentParser()
    cli.add_argument("--max-store", type=int, default=350_000)
    cli.add_argument("--repeats", type=int, default=5)
    cli.add_argument("--sizes", nargs="+", type=int, default=[4,6,8,10,12,16,24,32,64,96,128,192,256])
    opt = cli.parse_args()
    print(f"# Python {platform.python_version()} numpy {np.__version__} {platform.machine()}, BLAS threads 1")
    print(f"# Median wall seconds over {opt.repeats} marker runs, one enumeration, seed 5120+m")
    print("m,degree,indices,marker_s,enumeration_s,max_scaled_error,abs_last")
    contracted(*make_case(8, 1), 4)
    for m in opt.sizes:
        d = 2 * (m.bit_length()-1)
        args = (*make_case(m, 5120+m), d)
        count = math.comb(m+d, d)
        a, t = timed(contracted, args, opt.repeats)
        if count <= opt.max_store:
            b, u = timed(enumerated, args, 1)
            err = np.max(np.abs(a-b)/np.maximum(1., np.abs(b)))
            assert err < 2.e-10, (m, err, a, b)
            extra = f"{u:.8f},{err:.4g}"
        else:
            extra = "NA,NA"
        print(f"{m},{d},{count},{t:.8f},{extra},{abs(a[-1]):.6g}", flush=True)


if __name__ == "__main__":
    main()

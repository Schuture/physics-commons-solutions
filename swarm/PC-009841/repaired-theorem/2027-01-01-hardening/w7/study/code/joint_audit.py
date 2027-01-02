"""Integer replay with an absolute bound on all retained joint columns.

Inputs for C++ are exactly scaled from dyadic components by Python integer
arithmetic. Only the reference under test uses floating-point arithmetic.
"""
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from math import isqrt, ceil
from pathlib import Path
from time import perf_counter
import argparse
import ctypes as ct
import json
import os

import numpy as np
from bench import cases, circuit, write, DATA, HERE
from common import mobius
from finite import numerator_coeffs, ceiling_root
from integer_audit import integer_frame, bound20, grid as main_grid
from native import address
from reference import exact


BITS = 112
S, M = 1 << BITS, 1 << (BITS//2)
dll = ct.CDLL(str(HERE/"libjoint.so"))
dll.joint.argtypes = [ct.c_int]*2+[ct.c_void_p]*4
dll.joint.restype = None


def inputs(X, Y, unit, k, nu):
    """Encode floors for u, c, and Re and Im components of D."""
    u, c2 = nu/(1+nu), (1+nu)**(-k)
    values = [S*u.numerator//u.denominator,
              isqrt(S*S*c2.numerator//c2.denominator)]
    for x, y in zip(X.flat, Y.flat):
        values.extend([S*x//unit**2, S*y//unit**2])
    assert max(map(abs, values)) <= 2*S
    return np.array([divmod(x, M) for x in values], dtype=np.int64)


def unpack(x):
    return int(x[0])*M+int(x[1])


def replay(R, v, target, check=False):
    m, k = R.shape
    N = target.shape[1]-1
    assert 1 <= k <= m <= 18 and 0 <= N <= 140 and target.shape[0] == 1 << m
    assert 0 < v <= 4 and target.dtype == np.float64 and 0 <= target.min() <= target.max() <= 2
    X, Y, unit, defect = integer_frame(R)
    nu = F(v)
    packed = inputs(X, Y, unit, k, nu)
    delta = np.empty(2, np.int64)
    full = np.empty(target.shape+(2,), np.int64) if check else None
    dll.joint(m, N, address(packed), address(target), address(delta),
              address(full) if check else None)
    discrepancy = unpack(delta)
    assert discrepancy >= 0
    frame, power, floors = budget(m, k, nu, N, defect)
    if check:
        verify_tiny(full, target, discrepancy, X, Y, unit, k, nu, power)
    return dict(B=BITS, input_bits=unit.bit_length()-1, units=discrepancy,
                frame_bound=bound20(frame), power_bound=bound20(power),
                joint_bound=bound20(frame+power+floors+F(discrepancy, S)))


def budget(m, k, nu, N, defect):
    """Three analytic charges of eq:w7jointcheck, computed as rationals."""
    y = ((k+1)//2)*nu*((1+defect)**4-1)
    assert defect < F(1, 10**7) and y < F(1, 101)
    frame = y/(1-y)
    trace_units = 600*(m+1)**3
    inv_c = ceiling_root(ceil((1+nu)**k))
    per_subset = F((1+N*(trace_units+2))*inv_c, S)/(1-y)
    assert per_subset < F(1, 100)
    return frame, 3**m*per_subset, F((1 << m)*(N+1), S)


def verify_tiny(full, target, discrepancy, X, Y, unit, k, nu, power):
    """Compare every entry to the unbounded-integer determinant recurrence."""
    m, N = len(X), target.shape[1]-1
    coef = np.zeros(target.shape, object)
    for s in range(1 << m):
        i = [j for j in range(m) if s >> j & 1]
        ix = np.ix_(i, i)
        coef[s] = numerator_coeffs(X[ix], Y[ix], N)
    mobius(coef)
    assert np.min(coef) >= 0
    a = nu/((1+nu)*4*unit**4)
    error = error_to_exact = 0
    for j in range(N+1):
        scale = S*S*(a**(2*j))/(1+nu)**k
        for mask in range(1 << m):
            w = unpack(full[mask, j])
            floor = isqrt(coef[mask, j]**2*scale.numerator//scale.denominator)
            error_to_exact += abs(w-floor)
            integer, d = float(target[mask, j]).as_integer_ratio()
            error += abs(w-(integer*S//d))
    assert discrepancy == error
    assert error_to_exact <= S*power+target.size
    print("Exact coefficient replay", target.shape, "sum of errors in lattice units",
          error_to_exact)


def grid():
    path = [(m, a, v, m*m//2, i) for m, a, v, i in cases("path")]
    windows = [(m, a, v, m//2, i) for i in range(3) for m, a, v in
               [(6, .5, .5), (8, .5, .5), (8, .375, 1.)]]
    return main_grid()+path+windows


def run(case, check=False):
    m, a, v, N, i = case
    k = ceil(a*m)
    R = circuit(m, i)[:, :k]
    t = perf_counter()
    P, _, diag = exact(R, v, N)
    t1 = perf_counter()
    cert = replay(R, v, P, check=check)
    t2 = perf_counter()
    assert F(cert["joint_bound"]) < F(diag["ref_l1"])
    print(case, cert["joint_bound"], round(t2-t1, 3), flush=True)
    return dict(m=m, alpha=a, k=k, nu=v, N=N, rep=i, ref_l1=diag["ref_l1"],
                **cert, reference_s=t1-t, audit_s=t2-t1)


def task(job):
    case, root, resume = job
    path = root/("_".join(map(str, case))+".json")
    if resume and path.is_file():
        return json.loads(path.read_text())
    row = run(case)
    path.with_suffix(".part").write_text(json.dumps(row, allow_nan=False))
    path.with_suffix(".part").replace(path)
    return row


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument("--resume", action="store_true")
    p.add_argument("--smoke", action="store_true")
    p.add_argument("--data", type=Path, default=DATA)
    args = p.parse_args()
    assert 1 <= args.jobs <= 16
    if args.smoke:
        for test in [(4, 1., 2., 0, 0), (4, 1., 2., 16, 0), (5, .5, 1., 9, 0),
                     (6, .5, .5, 8, 0), (8, .5, 4., 24, 0)]:
            run(test, check=True)
    else:
        root = Path(os.environ.get("TMPDIR", HERE/".work"))/"w7-checkpoints"/"joint_audit"
        root.mkdir(exist_ok=True, parents=True)
        assert len(set(grid())) == len(grid())
        with ProcessPoolExecutor(args.jobs) as pool:
            results = list(pool.map(task, [(c, root, args.resume) for c in grid()]))
        write(args.data/"joint_audit.csv", results)

"""Independent integer enclosure for all clicks and the first three sectors.

For the *exact* finite binary input matrix this uses Gaussian integer Gray
updates, Hermitian Bareiss determinants and integer square roots. No floating
linear algebra enters the enclosing calculation. A separate call evaluates
the full numerical reference under test. See eq:w7enclose for the bounds.
"""
from fractions import Fraction as F
from concurrent.futures import ProcessPoolExecutor
from math import isqrt, ceil
from time import perf_counter
from pathlib import Path
import argparse
import json
import os

import numpy as np
from bench import circuit, HERE, DATA, write, cases
from common import mobius, cutoff
from reference import exact

BITS = 112


def integer_frame(R):
    """Extract the exact binary64 components as Gaussian integer coordinates."""
    frac = [[float(x).as_integer_ratio() for x in a.flat] for a in (R.real, R.imag)]
    unit = max(d for comp in frac for x, d in comp)
    A, B = (np.array([x*(unit//d) for x, d in comp], dtype=object).reshape(R.shape)
            for comp in frac)
    k = R.shape[1]
    gr = A.T @ A+B.T @ B-unit**2*np.eye(k, dtype=object)
    gi = A.T @ B-B.T @ A
    norm2 = int((gr*gr+gi*gi).sum())
    defect = F(1+isqrt(norm2), unit**2)
    assert defect < F(1, 10000000)
    return A @ A.T-B @ B.T, B @ A.T+A @ B.T, unit, defect


def bareiss(re, im):
    """Upper triangle of a Hermitian positive definite Gaussian integer matrix."""
    previous = 1
    n = len(re)
    for a in range(n-1):
        row, imag = re[a], im[a]
        pivot = row[a]
        assert pivot > 0 and imag[a] == 0
        for i in range(a+1, n):
            r, s = re[i], im[i]
            x, y = row[i], imag[i]
            r[i], rem = divmod(pivot*r[i]-x*x-y*y, previous)
            assert rem == 0
            for j in range(i+1, n):
                u, v = row[j], imag[j]
                r[j], q1 = divmod(pivot*r[j]-x*u-y*v, previous)
                s[j], q2 = divmod(pivot*s[j]-x*v+y*u, previous)
                assert q1 == q2 == 0
        previous = pivot
    result = re[-1][-1]
    assert result > 0 and type(result) is int
    return result


def enclosure(R, nu):
    """Return inverted integer endpoints in units 2^-BITS and frame charge."""
    m, k = R.shape
    X, Y, unit, defect = integer_frame(R)
    u = nu/(1+nu)
    scale = u.denominator*unit**4
    z = nu*((1+defect)**4-1)*((k+1)//2)
    assert z < 1
    frame = z/(1-z)
    # For row i of D precompute the rank-one update of the full Gram.
    updates = []
    for x, y in zip(X, Y):
        updates.append((u.numerator*(np.outer(x, x)+np.outer(y, y)),
                        u.numerator*(np.outer(x, y)-np.outer(y, x))))
    c2 = (1+nu)**(-k)
    numerator = c2.numerator << (2*BITS)
    denominator = c2.denominator
    initial = isqrt(numerator//denominator)
    roots = [numerator*scale**h for h in range(m+1)]
    d1 = denominator*(2*scale)**2
    d2 = denominator*(8*scale**2)**2
    out = np.empty((1 << m, 4), dtype=object)
    out[0] = [initial, initial, 0, 0]
    S = 0
    Re = scale*np.eye(m, dtype=object)
    Im = np.zeros_like(Re)
    for step in range(1, 1 << m):
        bit = (step & -step).bit_length()-1
        x, y = updates[bit]
        if S >> bit & 1:
            Re += x
            Im += y
        else:
            Re -= x
            Im -= y
        S ^= 1 << bit
        ix = [i for i in range(m) if S >> i & 1]
        h = len(ix)
        index = np.ix_(ix, ix)
        re, im = Re[index].tolist(), Im[index].tolist()
        tr = tr2 = 0
        for i in range(h):
            g = scale-re[i][i]
            tr += g
            tr2 += g*g
            for j in range(i+1, h):
                r, s = re[i][j], im[i][j]
                tr2 += 2*(r*r+s*s)
        det = bareiss(re, im)
        g2 = tr**2+2*tr2
        out[S] = [isqrt(roots[h]//(det*denominator)), initial,
                  isqrt((numerator*tr**2)//d1), isqrt((numerator*g2**2)//d2)]
    mobius(out)
    return out, unit.bit_length()-1, frame


def bound20(value):
    """Decimal upper endpoint with 20 places, rounded up by rational arithmetic."""
    M = 10**20
    j = ceil(value*M)
    assert 0 <= j < M
    return f"0.{j:020d}"


def run(case):
    m, a, v, N, rep = case
    k = ceil(a*m)
    R = circuit(m, rep)[:, :k]
    start = perf_counter()
    P, S, diag = exact(R, v, N)
    t = perf_counter()
    full, b, frame = enclosure(R, F(v))
    output = dict(m=m, alpha=a, k=k, nu=v, N=N, rep=rep, input_bits=b, B=BITS,
                  ref_l1=diag["ref_l1"], frame_bound=bound20(frame))
    for name, arr, idx in [("click", S, 0), ("joint_0_2", P[:, :3], slice(1,4))]:
        error = 0
        for val, x in zip(arr.flat, full[:, idx].flat):
            num, den = float(val).as_integer_ratio()
            error += abs(((num << BITS)//den)-x)
        columns = 1 if name == "click" else 3
        charge = F(error+columns*(3**m+2**m), 1 << BITS)
        assert frame+charge <= F(diag["ref_l1"])
        output[name+"_units"] = int(error)
        output[name+"_bound"] = bound20(frame+charge)
    output.update(reference_s=t-start, audit_s=perf_counter()-t)
    print(case, output["click_bound"], output["joint_0_2_bound"],
          round(output["audit_s"], 3), flush=True)
    return output


def grid():
    tests = [(m, a, v, 24, i) for m, a, v, i in cases("reference18")]
    tests.extend((m, a, v, cutoff(ceil(a*m), v, 1.e-10), i)
                 for m, a, v, i in cases("closed"))
    tests.extend((m, a, v, 8, i) for m, a, v, i in cases("info"))
    return sorted(tests, key=lambda x: (-x[0], x[4]))


def checkpoint(job):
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
        for test in [(4, 1., 2., 6, 0), (6, .5, .5, 6, 0), (10, .5, 4., 8, 0)]:
            print(run(test))
    else:
        root = Path(os.environ.get("TMPDIR", HERE/".work"))/"w7-checkpoints"/"integer_audit"
        root.mkdir(exist_ok=True, parents=True)
        with ProcessPoolExecutor(args.jobs) as pool:
            records = list(pool.map(checkpoint, [(c, root, args.resume) for c in grid()]))
        write(args.data/"integer_audit.csv", records)

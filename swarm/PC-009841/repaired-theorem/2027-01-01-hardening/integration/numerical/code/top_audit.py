"""Integer bounds on the fresh-path TV intervals for the stored top tables.

Regenerate with --jobs 2. Use --saved to read archived computed top rows
instead. This checks the reported endpoints conditional on the stopped
attempt counts. No simulation of auxiliary paths is needed here.
"""
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from pathlib import Path
from time import perf_counter
import argparse
import csv
import ctypes as ct
import math
import bindings
import os
import numpy as np

from bench import DATA, HERE, write, circuit, cases
from chain import fiber
from informative import Weights, floor
from fresh import lower_probability
from integer_audit import BITS, enclosure, integer_frame
from joint_audit import inputs, M, S, dll as fixed, budget
from native import address

Q = 1 << 62
assert 1 << BITS == S
dll = ct.CDLL(str(HERE/"libtop.so"))
dll.top.argtypes = [ct.c_int, ct.c_int, ct.c_void_p, ct.c_void_p]
dll.top.restype = None


def key(r):
    return f"m{r['m']}_a{int(1000*float(r['alpha']))}_r{r['rep']}"


def integers(row):
    """Exact proportions of the stored binary64 numbers."""
    a = [float(x).as_integer_ratio() for x in row]
    d = max(y for _, y in a)
    z = [x*(d//y) for x, y in a]
    assert min(z) >= 0
    return z


def propagate(m, w, steps):
    """Matrix of lower masses of K^steps from every start, in units 1/Q."""
    n = 1 << m
    H = np.empty((n, m+1), np.uint64)
    assert len(w) == n and min(w) > 0
    for t in range(n):
        values = [w[s] for s in fiber(m, t)]
        values[0] *= m
        norm = sum(values)
        H[t] = [Q*x//norm for x in values]
    out = np.empty((n, n), np.uint64)
    dll.top(m, steps, address(H), address(out))
    return out


def radius(m, w):
    matrix = propagate(m, w, m*m)
    minsum = int(matrix.sum(axis=1).min())
    norm = sum(w)
    pi = np.array([Q*x//norm for x in w], np.uint64)
    overlap = int(np.minimum(pi, matrix).sum(axis=1).min())
    # z: at most 2n units lost. Normalization of H: at most m+1.
    # Second stage products: n(m+1). Stationary flooring: n.
    n = 1 << m
    loss = m*m*(2*n+(m+1)*(n+1))
    assert Q-minsum <= loss
    return Q-overlap, (Q-minsum)+(Q-int(pi.sum()))


def centers(R, nu, rows, w):
    """Use integer minima to evaluate TV against two independent references."""
    m, k = R.shape
    N = rows.shape[1]-1
    joint = np.empty(rows.shape+(2,), np.int64)
    X, Y, unit, defect = integer_frame(R)
    packed = inputs(X, Y, unit, k, nu)
    delta = np.empty(2, np.int64)
    zeros = np.zeros(rows.shape)
    fixed.joint(m, N, address(packed), address(zeros), address(delta), address(joint))
    clicks, _, frame = enclosure(R, nu)
    f, power, _ = budget(m, k, nu, N, defect)
    assert f == frame
    norm = sum(w)
    click = total = S
    for s, row in enumerate(rows):
        click -= min(S*w[s]//norm, clicks[s, 0])
        v = integers(row)
        denom = sum(v)
        if not denom:
            v[(s.bit_count()+1)//2] = denom = 1
        for j, x in enumerate(v):
            z = int(joint[s, j, 0])*M+int(joint[s, j, 1])
            total -= min(S*w[s]*x//(norm*denom), z)
    charge = dict(joint=frame+power+F(rows.size, S),
                  click=frame+F(3**m+len(rows), S))
    return dict(joint=F(total, S), click=F(click, S)), charge


def decimal(value, upper):
    t = (math.ceil if upper else math.floor)(value*10**20)
    assert 0 <= t < 10**20
    return f"0.{t:020d}"


def record(job):
    row, saved = job
    start = perf_counter()
    m, k, i = (int(row[x]) for x in ("m", "k", "rep"))
    a, v = float(row["alpha"]), float(row["nu"])
    assert k == math.ceil(a*m) and int(row["N"]) == 8
    U = circuit(m, i)
    R = U[:, :k]
    rows = Weights(R, a, v, 8).table() if saved is None else saved
    if saved is not None or "frame" in row:
        test=bindings.tie(row,U,rows)
        if any(row[name]!=digest for name,digest in test.items()):
            raise ValueError("Worker received different numerical inputs")
    assert rows.shape == (1 << m, 9)
    # Match the per-row scalar sum used in Weights.weight.
    w = integers([max(floor(m), float(x.sum())) for x in rows])
    t1 = perf_counter()
    r, slack = radius(m, w)
    t2 = perf_counter()
    center, err = centers(R, F(v), rows, w)
    trials, hits = (int(row[x]) for x in ("attempts", "hits"))
    p = F(lower_probability(trials, hits)) if hits == int(row["requested"]) else F(0)
    assert p == F(float(row["success_lower"]))
    timeout = F(math.ceil(S*(1-p)**(m**4)), S)
    width = F(r, Q)+timeout
    out = dict(m=m, alpha=a, k=k, nu=v, rep=i, radius_units=r,
               slack_units=slack, attempts=trials, hits=hits, timeout=decimal(timeout, True))
    for col in ("joint", "click"):
        low = max(0, center[col]-width-err[col])
        high = min(1, center[col]+width+err[col])
        out[col+"_lo"] = decimal(low, False)
        out[col+"_hi"] = decimal(high, True)
        assert F(row[col+"_lo"]) <= F(out[col+"_lo"]) <= low
        assert high <= F(out[col+"_hi"]) <= F(row[col+"_hi"])
    out.update(weights_s=t1-start, radius_s=t2-t1, other_s=perf_counter()-t2)
    print(key(row), out["joint_lo"], out["joint_hi"], "integer intervals nested", flush=True)
    return out, rows


def smoke():
    """Check all transition entries against an independent Fraction chain."""
    tested = 0
    for m in range(1, 4):
        n = 1 << m
        w = [1+(s*17+3)%11 for s in range(n)]
        I = np.eye(n, dtype=object)
        D = I*F(1, 2)
        for s in range(n):
            for i in range(m):
                D[s, s ^ (1 << i)] = F(1, 2*m)
        H = D*np.array(w, object)
        H = H/H.sum(axis=1, keepdims=True)
        assert isinstance(H[0, 0], F)
        K = D @ H
        p = I
        for steps in range(m*m+1):
            low = propagate(m, w, steps).astype(object)
            assert np.all(p*Q >= low)
            assert np.all(p.sum(axis=1) == 1)
            tested += n*n
            if steps < m*m:
                p = p @ K
        true = max(1-sum(min(F(x, sum(w)), y) for x, y in zip(w, row)) for row in p)
        r, slack = radius(m, w)
        assert r-slack <= Q*true <= r
    print("Exact rational comparisons", tested)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--saved", action="store_true")
    parser.add_argument("--smoke", action="store_true")
    parser.add_argument("--data", type=Path, default=DATA)
    args = parser.parse_args()
    assert 1 <= args.jobs <= 16
    smoke()
    if not args.smoke:
        with (args.data/"fresh.csv").open() as f:
            both = list(csv.DictReader(f))
        assert len(both) == len(cases("excursion")) == len(set(map(key, both)))
        archive = args.data/"top.npz"
        if args.saved:
            # Use the paired binary inputs and the stopped count before replay.
            paired=bindings.verify(args.data)
            os.environ["W7_FRAMES"]=str((args.data/"frames.npz").resolve())
            both=[paired[key(row)] for row in both]
            with np.load(archive, allow_pickle=False) as z:
                jobs = [(r, z[key(r)]) for r in both]
        else:
            jobs = [(r, None) for r in both]
        with ProcessPoolExecutor(args.jobs) as pool:
            result = list(pool.map(record, jobs))
        if not args.saved:
            np.savez_compressed(archive, **{key(r): x for r, x in result})
            write(args.data/"top_audit.csv", [r for r, _ in result])
            if all("frame" in row for row in both):
                import json
                paired=bindings.records(args.data,check_audit=True)
                (args.data/"bindings.json").write_text(json.dumps(paired,indent=2,sort_keys=True)+"\n")
        else:
            with (args.data/"top_audit.csv").open() as f:
                previous={key(r): r for r in csv.DictReader(f)}
            for row,_ in result:
                ref=previous[key(row)]
                for field in ("attempts","hits","radius_units","slack_units","timeout","joint_lo","joint_hi","click_lo","click_hi"):
                    if str(row[field])!=ref[field]:
                        raise ValueError((key(row),field,row[field],ref[field]))
            print("All integer charges and interval endpoints match the archive")

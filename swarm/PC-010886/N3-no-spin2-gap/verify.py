#!/usr/bin/env python3
"""Independent exact checker. No numerical optimization or floating-point block data."""

import os

for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[name] = "1"
import json
import time
from functools import lru_cache
from pathlib import Path
from collections import Counter, defaultdict
from multiprocessing import get_context
from accelerate import gmp
from weights import action
from radial import require, split_null, LiftedLevels
from domains import (
    fused_odd_bounds,
    quadratic_odd_bounds,
    UNIT,
    prep,
    tail,
    project,
    even_bounds,
    odd_bounds,
    check_line,
    tails_ok,
)
import inequalities as IQ
from light import test, id_poly, conv_even, conv_odd, matrix

# Integer endpoints in units of 10^-8. OPE targets use 10^-6.
TARGET = (50000000, 58800000, 51814575, 51815400, 141257600, 141267500)
OPE = {"xl": 1051817, "xh": 1051884, "rl": 1456560, "rh": 1457180}


tables = {}


def tab(N, H, l, mixed, isolated=False):
    key = N, H, l, mixed, isolated
    if key not in tables:
        tables[key] = prep(*key, compile_table=True)
    return tables[key]


@lru_cache(1)
def original(N, H, l, isolated=False):
    """Full precision fallback when only a compressed table was retained."""
    return prep(N, H, l, True, isolated, compile_table=True)


def split(B):
    s, t, e, f = B
    if f - e > 3 * (t - s):
        g = (e + f) // 2
        return (s, t, e, g), (s, t, g, f)
    h = (s + t) // 2
    return (s, h, e, f), (h, t, e, f)


def by_parts(ok, box, d):
    if ok(box):
        return True
    if d == 0:
        return False
    return all(by_parts(ok, b, d - 1) for b in split(box))


def unpack(rec):
    typ, N, H, B, y = rec
    require(typ in ("m", "s", "p"))
    require(type(N) is int and 1 <= N <= 55 and N % 2 == 1, "order")
    require(type(H) is int and 5 <= H <= 80, "tail threshold")
    s, t, e, f = B
    require(all(type(v) is int for v in B))
    require(UNIT // 2 <= s < t < 3 * UNIT and UNIT // 2 <= e < f <= 3 * UNIT, "box")
    if typ != "s":
        require(e > t and f - s <= 2 * UNIT, "mixed dimensions")
    return N, H, tuple(B), action(N, y, typ == "s")


def check_tile(rec, sub=9, inequality=None, spin2=None, plane=None, spin_cost=None):
    N, H, B, F = unpack(rec)
    single = len(F) == 1
    if spin2 is not None:
        # Only for the supplementary wider-window calculation. The main
        # proof never supplies this argument, even on single-scalar tiles.
        require(single and type(spin2) is int and 3 * UNIT <= spin2)
    I = id_poly(F)
    if spin_cost is not None:
        # Only for the separate mixed near-conservation bound in angle.py.
        require(type(spin_cost) is int and spin_cost > 0 and rec[0] == "m")
        require(inequality is None and plane is None and spin2 is None)
        q = spin_cost * IQ.factor(N)
        I[0, 0, 0] += 6336 * q
        I[1, 0, 0] -= 4480 * q
    joint = False
    if inequality is not None:
        require(rec[0] == "m" and B[3] <= 2 * UNIT)
        require(len(inequality) in (4, 6) and all(type(x) is int for x in inequality))
        joint = len(inequality) == 6
        if joint:
            require(inequality[0] == 0 and 0 < inequality[4] < inequality[5])
        else:
            I = IQ.identity(I, N, inequality[0])
    if plane is not None:
        require(not joint and rec[0] == "m" and inequality is not None and not inequality[0])
        a, b, t, w = plane
        require(all(type(x) is int for x in plane) and w > 0 and (a or b))
        k = w * IQ.factor(N)
        I[0, 0, 0] += k * t
        I[0, 1, 0] -= k * a * UNIT
        I[0, 0, 1] -= k * b * UNIT
    if not joint and not test(I, B, I.shape[-1]):
        return "identity"
    # A single functional on the tail and ordinary operators is independent of e.
    # Avoid repeated subdivisions of that unused coordinate.
    domain = B[:2] + (0, 0) if single else B
    T = tail(N, H, F)
    if not by_parts(lambda b: tails_ok(T, b, single), domain, sub):
        return "tail"
    Pe = tab(N, H, 0, False, True)
    U = conv_even(project(Pe, F, False))
    if single:
        if not test(U, B, U.shape[-1], depth=36):
            return "epsilon"
    else:
        Ps = tab(N, H, 0, True, True)

        def light_ok(P, zs):
            Y = matrix(U, Pe[1], conv_odd(P), zs)
            if inequality is not None:
                IQ.subtract(Y, N, Pe[1], zs, inequality[1:4])
            if joint:
                from light import joint_matrix, joint_test

                Y = joint_matrix(Y, I, Pe[1], zs)
                return any(joint_test(Y, B, k, *inequality[4:]) for k in (6, 13, 26))
            return any(test(Y, B, k) for k in (6, 13, 26))

        passed = False
        if rec[0] != "p" and hasattr(Ps[0], "rounded"):
            # Lower polynomial only on this box. The pole identity needs
            # an exact polynomial, so must never use this shortcut.
            passed = light_ok(Ps[0].lower_isolated(F, B), Ps[1])
        if not passed:
            if gmp is not None and Ps[0].mat is None:
                Ps = original(N, H, 0, True)
            P = project(Ps, F, True)
            zs = Ps[1]
            if rec[0] == "p":
                P, zs, V = split_null(P.transpose(0, 3, 1, 2), zs)
                V = V.transpose(0, 2, 3, 1)
                P = P.transpose(0, 2, 3, 1)
                if not by_parts(lambda b: check_line(odd_bounds(V, b)), B, sub):
                    return "null"
            if not light_ok(P, zs):
                return "sigma+epsilon"
    for m in [False] if single else [False, True]:
        for l in range(0, H - 1, 1 if m else 2):
            block = tab(N, H, l, m)
            if m and gmp is not None:
                if check_line(fused_odd_bounds(block[0], F, B, True)):
                    continue
                if by_parts(
                    lambda b: check_line(quadratic_odd_bounds(block[0], F, b)), B, min(sub, 6)
                ):
                    continue
            if m and gmp is not None and block[0].mat is None:
                block = original(N, H, l)
            if not m and hasattr(block[0], "rounded") and (spin2 is None or l != 2):
                if check_line(block[0].interval_even(F, domain)):
                    continue
                if by_parts(
                    lambda b: check_line(block[0].interval_even(F, b, True)), domain, min(sub, 4)
                ):
                    continue
            X = project(block, F, m)

            def ok(B):
                Z = odd_bounds(X, B) if m else even_bounds(X, B, single)
                if l == 2 and spin2 is not None:
                    # z=D-3. Retain the entire conserved sector at z=0,
                    # translate the lower bounds to z >= spin2/UNIT - 3.
                    from weights import affine
                    from fractions import Fraction

                    gap = Fraction(spin2 - 3 * UNIT, UNIT)
                    if not (Z[..., 0] >= 0).all():
                        return False
                    Z = affine(Z, gap.numerator, gap.denominator, gap.denominator)
                return check_line(Z)

            if not by_parts(ok, domain, sub):
                return ("odd" if m else "even") + " spin " + str(l)
    return "OK"


def covered(rect, boxes, verbose=False):
    """Cover one closed rectangle by a finite union of closed rectangles."""
    a, b, c, d = rect
    require(a <= b and c <= d)
    xs = sorted({a, b} | {x for B in boxes for x in B[:2] if a < x < b})
    for s, t in zip(xs, xs[1:] + [xs[-1]]):
        end = None
        for h, k in sorted((e, f) for r, u, e, f in boxes if r <= s and t <= u):
            if h > (c if end is None else end):
                break
            if k >= c:
                end = max(k, c if end is None else end)
            if end is not None and end >= d:
                break
        if end is None or end < d:
            if verbose:
                print("uncovered", s, t, c if end is None else end, d)
            return False
    return True


def check_regions(data, start, end, ls, rs, le, re):
    require(UNIT // 2 <= start < ls < rs < end < 3 * UNIT and UNIT // 2 < le < re < 3 * UNIT)
    require(all(r[0] in ("s", "m", "p", "c", "v") for r in data))
    S = [r[3] for r in data if r[0] == "s"]
    boxes = [r[3] for r in data]
    # No relevant scalar with nonzero OPE coefficient.
    require(covered((start, end, 3 * UNIT, 3 * UNIT), S, True), "missing gap")
    for s, t, e, f in (
        (start, ls, UNIT // 2, 3 * UNIT),
        (rs, end, UNIT // 2, 3 * UNIT),
        (ls, rs, UNIT // 2, le),
        (ls, rs, re, 3 * UNIT),
    ):
        require(covered((s, t, e, f), boxes, True), "missing coverage")


def load_data(filename):
    return [json.loads(line) for line in Path(filename).read_text().splitlines() if line.strip()]


def group_tables(task):
    """One spin and type of external pair for all requested orders."""
    keys, retain = task
    _, _, l, mixed, _ = keys[0]
    a = l + 1 if l else 3
    K = max(h - 1 - (0 if iso else a) for n, h, ll, mm, iso in keys)
    raw = LiftedLevels(l, K, mixed) if gmp is not None else None
    result = {}
    for key in sorted(keys, key=lambda k: k[1] - (0 if k[4] else a)):
        require(key[2:4] == (l, mixed))
        pair = prep(*key, compile_table=True, table=raw)
        if gmp is not None and mixed and hasattr(pair[0], "rounded") and not retain:
            pair[0].mat = None
        result[key] = pair
    return result


def preload(data, retain=False, jobs=1):
    groups = defaultdict(set)
    for typ, N, H in sorted(set((row[0], row[1], row[2]) for row in data)):
        for mixed in [False, True] if typ != "s" else [False]:
            groups[0, mixed].add((N, H, 0, mixed, True))
            for l in range(0, H - 1, 1 if mixed else 2):
                groups[l, mixed].add((N, H, l, mixed, False))
    pending = [
        sorted(keys - tables.keys())
        for k, keys in sorted(groups.items(), key=lambda v: (not v[0][1], v[0][0]))
    ]
    tasks = [(keys, retain) for keys in pending if keys]
    if jobs == 1 or gmp is None:
        for task in tasks:
            tables.update(group_tables(task))
    elif tasks:
        # Large mixed spin-zero tables take several GB of scratch space.
        # Reserve memory for the parent and the retained table cache.
        with get_context("fork").Pool(min(jobs, 5)) as p:
            for group in p.imap_unordered(group_tables, tasks):
                tables.update(group)
    for keys in pending:
        for key in keys:
            require(key in tables)


def decode(r):
    if r[0] in ("s", "m", "p"):
        return r, None
    if r[0] == "c":
        kind, n, h, box, alpha, lo, hi, w = r
        return ["m", n, h, box, alpha], IQ.sector_offsets(lo, hi, w)
    if r[0] == "v":
        kind, n, h, box, alpha, lo, hi, w, xl, xh = r
        return ["m", n, h, box, alpha], IQ.sector_offsets(lo, hi, w) + (xl, xh)
    kind, n, h, box, alpha, b, w = r
    return ["m", n, h, box, alpha], IQ.offsets(kind, b, w)


def check_ope(rows, rect, goals):
    for key, z in goals.items():
        boxes = [
            B
            for kind, n, h, B, alpha, b, w in rows
            if key == kind and (b >= z if key[1] == "l" else b <= z)
        ]
        require(covered(rect, boxes, True), "missing OPE bound " + key)


def check_support(data, extra):
    # Every conditional exclusion needs independent lower and upper
    # ratio bounds everywhere on the box where it is used.
    for r in data:
        if r[0] in ("c", "v"):
            check_ope(extra, r[3], {"rl": r[5], "rh": r[6]})
        if r[0] == "v":
            check_ope(extra, r[3], {"xl": r[8], "xh": r[9]})


def worker(x):
    k, r = x
    record, f = decode(r)
    msg = check_tile(record, inequality=f)
    require(msg == "OK", "certificate %d failed at %s" % (k, msg))
    return r[0], r[1], r[2]


if __name__ == "__main__":
    from argparse import ArgumentParser

    parser = ArgumentParser()
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument(
        "--main-only",
        action="store_true",
        help="check only the dimension rectangle and primary OPE support bounds",
    )
    parser.add_argument("--test-file", help="only check the specified tiles, no enclosure claim")
    args = parser.parse_args()
    require(1 <= args.jobs <= 8)
    start = time.time()
    path = Path(__file__).resolve().parent
    rows = load_data(args.test_file or (path / "certificates.jsonl"))
    require(len(rows) > 0)
    if not args.test_file:
        check_regions(rows, *TARGET)
        print("closed coverage verified", TARGET, flush=True)
        extra = load_data(path / "ope.jsonl") if OPE else []
        check_support(rows, extra)
        if OPE:
            check_ope(extra, TARGET[2:], OPE)
            rows += extra
            print("OPE coverage verified", OPE, flush=True)
    # The worker unpacks and validates each tile. Build each Taylor map once
    # before the fork so all the workers can use the same read-only arrays.
    from weights import transform

    for n in sorted({row[1] for row in rows}):
        require(type(n) is int and 1 <= n <= 55 and n % 2 == 1)
        transform(n)
    print("integer backend", "GMP and Python" if gmp is not None else "Python", flush=True)
    print("tiles", len(rows), "workers", args.jobs, flush=True)
    preload(rows, jobs=args.jobs)
    print("recurrences checked and tables constructed", flush=True)
    # Dispatch expensive tiles first. Preserve line numbers in errors.
    work = sorted(
        enumerate(rows, 1), key=lambda x: x[1][1] * (0.55 if x[1][0] == "s" else 1), reverse=True
    )
    done = Counter()
    with get_context("fork").Pool(args.jobs) as p:
        for i, t in enumerate(p.imap_unordered(worker, work), 1):
            done[t] += 1
            if i % 50 == 0:
                print("verified", i, flush=True)
    print("by type, order, threshold", sorted(done.items()))
    print("PASS:", len(rows), "tiles in %.1f s" % (time.time() - start), flush=True)
    if not args.test_file and not args.main_only:
        import sys

        sys.modules["verify"] = sys.modules[__name__]
        import extension

        extension.run(args.jobs)
        import stress

        stress.run(args.jobs)
        import intervals

        intervals.run(args.jobs)
        import spectral

        spectral.run(args.jobs)
        import angle

        angle.run(args.jobs)
        import solo

        solo.run(args.jobs)
        import polish

        polish.run(args.jobs)
        import mass

        mass.run()
        import diagonal

        diagonal.main()
        print("PASS including supplementary results in %.1f s" % (time.time() - start))

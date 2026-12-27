"""Independent, standard-library-only checks of the submitted SDP witnesses.

Uses integer balls on a dyadic lattice, a banded complex symmetric inverse
recursion on the full grid and direct Hermitian pivots in polarization
coordinates. No floating-point arithmetic is used for the enclosures.
The JSON/NPY numbers specify binary64 inputs via exact integer ratios.
"""

import argparse
import ast
from collections import defaultdict
from fractions import Fraction
import json
from pathlib import Path
from statistics import median
import struct
from zipfile import ZipFile

FOLDER = Path(__file__).resolve().parent / "data" / "study"
BITS = 448
Q = 1 << BITS


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


class Ball:
    """(a+i b+error)/Q, with |Re error|+|Im error| <= r, all integers."""

    __slots__ = ("a", "b", "r")

    def __init__(self, a, b=0, r=0):
        self.a, self.b, self.r = a, b, r

    def __add__(x, y):
        return Ball(x.a + y.a, x.b + y.b, x.r + y.r)

    def __neg__(x):
        return Ball(-x.a, -x.b, x.r)

    def __sub__(x, y):
        return Ball(x.a - y.a, x.b - y.b, x.r + y.r)

    def __mul__(x, y):
        # The complex 1-norm is submultiplicative. Two units cover the
        # two component floors, including negative components.
        a = (x.a * y.a - x.b * y.b) >> BITS
        b = (x.a * y.b + x.b * y.a) >> BITS
        e = (abs(x.a) + abs(x.b) + x.r) * y.r + (abs(y.a) + abs(y.b)) * x.r
        return Ball(a, b, 2 + ((e + Q - 1) >> BITS))

    def inv(x):
        # In unscaled coordinates max(|a|,|b|) is a lower bound on |center|.
        # |1/(z+e)-1/z| <= r/(m*(m-r)), with a factor two converting
        # the modulus of the result to the complex 1-norm.
        m = max(abs(x.a), abs(x.b))
        check(m > x.r, "reciprocal interval contains zero")
        den = x.a * x.a + x.b * x.b
        bot = m * (m - x.r)
        return Ball(
            (x.a * Q * Q) // den, (-x.b * Q * Q) // den, 2 + (2 * x.r * Q * Q + bot - 1) // bot
        )

    def conj(x):
        return Ball(x.a, -x.b, x.r)

    def real(x):
        return Ball(x.a, 0, x.r)

    def imag(x):
        return Ball(x.b, 0, x.r)

    def half(x):
        return Ball(x.a // 2, x.b // 2, (x.r + 1) // 2 + 1)


ZERO, ONE, IMAG = Ball(0), Ball(Q), Ball(0, Q)


def exact(a, b=0):
    # All saved coefficients fit on this dyadic lattice. Refuse to
    # silently round an input even if the discrepancy would be negligible.
    def scaled(x):
        u, v = x.as_integer_ratio()
        check(Q % v == 0, "input needs a finer lattice")
        return u * (Q // v)

    return Ball(scaled(a), scaled(b))


def atan1(n):
    # Alternating series of atan(1/n), summing whole lattice units.
    # Each term floor costs <1 and the entire omitted tail costs <1.
    k, p, t = 0, n, 0
    while True:
        v = Q // ((2 * k + 1) * p)
        if not v:
            return Ball(t, 0, k + 1)
        t += v if k % 2 == 0 else -v
        k += 1
        p *= n * n


def material():
    # Machin's formula. tan(4 atan(1/5) - atan(1/239)) = 1 in (0,pi/2).
    pi = exact(16) * atan1(5) - exact(4) * atan1(239)
    fifth = exact(5).inv()
    k = pi * fifth
    k2 = k * k
    return k2, k2 * (exact(4) + IMAG * fifth)


def green(N):
    """Full inverse from an ordinary-transpose band LDL factorization."""
    side_len = N + 6
    n = side_len * side_len
    k2, s = material()
    band = [[ZERO] * (side_len + 1) for _ in range(n)]
    for i in range(n):
        x, y = divmod(i, side_len)
        dist = min(x, y, side_len - 1 - x, side_len - 1 - y)
        loss = exact(2) if dist == 0 else ONE.half() if dist == 1 else ZERO
        band[i][0] = exact(4) - k2 * (ONE + IMAG * loss)
        if x < side_len - 1:
            band[i][side_len] = -ONE
        if y < side_len - 1:
            band[i][1] = -ONE
    cols = []
    for i, R in enumerate(band):
        d = R[0].inv()
        tail = []
        for j in range(i + 1, min(i + side_len + 1, n)):
            w = R[j - i] * d
            tail.append((j, w))
            for k in range(j, min(i + side_len + 1, n)):
                band[j][k - j] = band[j][k - j] - w * R[k - i]
        cols.append((d, tail))

    # L^T G = D^{-1} L^{-1}. For j>=i the RHS is zero except at j=i.
    # Compute row i above the diagonal, reflect it, then do its diagonal.
    G = [[None] * n for _ in range(n)]
    for i in reversed(range(n)):
        d, tail = cols[i]
        for j in range(n - 1, i - 1, -1):
            v = d if i == j else ZERO
            for k, w in tail:
                v = v - w * G[k][j]
            G[i][j] = G[j][i] = v
    o = 2 * side_len + side_len // 2
    D = [i * side_len + j for i in range(3, side_len - 3) for j in range(3, side_len - 3)]
    P = G[o][o].imag()
    check(P.a > P.r, "nonpositive vacuum power")
    K = [[(ONE if i == j else ZERO) - s * G[i][j] for j in D] for i in D]
    h = [s * G[i][o] for i in D]
    c = [IMAG * G[o][i].conj() * P.inv() for i in D]
    return K, h, c


def positive(M):
    """Check Hermitian positive definiteness using just the upper triangle."""
    n = len(M)
    for i, R in enumerate(M):
        v = R[i]
        check(abs(v.b) <= v.r and v.a > v.r, f"failed Hermitian pivot {i} of {n}")
        if i + 1 < n:
            d = v.real().inv()
            for j in range(i + 1, n):
                w = R[j].conj() * d
                row = M[j]
                for k in range(j, n):
                    row[k] = row[k] - w * R[k]


def dual(data, y, U):
    K, h, c = data
    m = len(h)
    check(len(y) == 2 * m, "dual dimension")
    d = [exact(y[i], -y[m + i]) for i in range(m)]
    M = [[None] * (m + 1) for _ in range(m + 1)]
    for i in range(m):
        for j in range(i, m):
            M[i][j] = (d[i] * K[i][j] + (d[j] * K[j][i]).conj()).half()
        M[i][m] = -(d[i] * h[i] + c[i]).half()
    M[m][m] = exact(U) - ONE
    positive(M)


def read_moment(path, m):
    with ZipFile(path) as z:
        a = z.read("T.npy")
    check(a[:8] == b"\x93NUMPY\x01\x00", "expected npy v1")
    p = 10 + int.from_bytes(a[8:10], "little")
    header = ast.literal_eval(a[10:p].decode("ascii"))
    check(header == dict(descr="<c16", fortran_order=False, shape=(m, m)), "moment header")
    check(len(a) - p == 16 * m * m, "moment data length")
    v = [exact(re, im) for re, im in struct.iter_unpack("<dd", a[p:])]
    return [v[j : j + m] for j in range(0, len(v), m)]


def primal(data, T, L):
    K, h, c = data
    m = len(h)
    obj = ONE
    mean = []
    for i in range(m):
        v = ZERO
        for j in range(m):
            a, b = T[i][j], T[j][i]
            check(a.a == b.a and a.b == -b.b, "non-Hermitian moment")
            v = v + K[i][j] * b
        eta = (v * h[i].inv()).conj()
        mean.append(eta)
        obj = obj + (c[i].conj() * eta).real()
    for i in range(m):
        for j in range(i, m):
            T[i][j] = T[i][j] - mean[i] * mean[j].conj()
    positive(T)
    check(max(Q, obj.a - obj.r) >= exact(L).a, "invalid lower endpoint")


def show_times(records, baseline, candidate, base_reps=(2, 3, 4), cand_reps=(1, 2, 3)):
    """Recompute reported medians from worker logs, excluding pilots."""

    def observations(method, repetitions):
        cases = [records[method, i] for i in repetitions]
        for r in cases:
            check(r["machine"]["threads"] == 1, "thread count")
            check(len(r["machine"]["affinity"]) == 1, "affinity")
            if method in ("polar", "field"):
                check(
                    r["tol"] == 1e-6 and r["cone"] == 2 * r["m"] + 1, "Clarabel configuration"
                )
        return median(r["total"]["cpu"] for r in cases), median(r["peak_mib"] for r in cases)

    c, m = observations(baseline, base_reps)
    s, n = observations(candidate, cand_reps)
    print(
        f"  {baseline} / {candidate}: CPU {c:.3f} / {s:.3f} s ({c / s:.2f}x), "
        f"RSS {m:.1f} / {n:.1f} MiB ({m / n:.2f}x)"
    )


def run(N):
    """Check saved primal/dual points and the claims about their errors."""
    data = green(N)
    ref = FOLDER / f"reference_{N:02d}_1.json"
    r = json.loads(ref.read_text())
    check((r["N"], r["engine"]) == (N, "reference"), "reference label")
    L, R = r["cert"]["lower"], r["cert"]["upper"]
    primal(data, read_moment(ref.with_suffix(".npz"), N * N), L)
    dual(data, r["y"], R)
    check(
        1 <= L <= R and Fraction(R) - Fraction(L) < Fraction(15, 10**9), "reference endpoints"
    )
    print(f"N={N:2d}  SDP in [{L!r}, {R!r}]", flush=True)
    L, R = Fraction(L), Fraction(R)
    old = json.loads((FOLDER.parent / "bench_results.json").read_text())["main_2d_ldos"]
    (legacy,) = [r for r in old if r["N"] == N and r["solver"] == "rdlb_ldl"]
    check(legacy["rho_final"] == 500, "legacy penalty")
    a = Fraction(legacy["d_cert"])
    limit = Fraction(10001, 10000)
    # This checks the error of an archived scalar, independently of its original verifier.
    if N in (3, 4, 5, 6, 8):
        check(a > limit * R, "legacy excess should exceed target")
    else:
        check(R <= a <= limit * L, "legacy comparison")
    print(
        f"  posted excess ~{float(a / L - 1):.6g}  ({'within' if a <= limit * L else 'outside'} 1e-4)"
    )

    checked = set()
    records = {}
    values = defaultdict(set)
    for path in sorted(FOLDER.glob(f"*_{N:02d}_*.json")):
        if path == ref:
            continue
        r = json.loads(path.read_text())
        engine = r["engine"]
        check(r["N"] == N and r["m"] == N * N and r["n"] == (N + 6) ** 2, "grid label")
        check(path.name.startswith(f"{engine}_{N:02d}_"), "engine label")
        if "upper" not in r["cert"]:
            check("failure" in r["cert"], "missing upper endpoint")
            continue
        u = r["cert"]["upper"]
        records[engine, int(path.stem.rsplit("_", 1)[1])] = r
        key = (tuple(r["y"]), u)
        if key not in checked:
            dual(data, *key)
            checked.add(key)
        u = Fraction(u)
        values[engine].add(u)
        check(u >= L, "upper below reference")
        if engine in {
            "newton",
            "newton_floor",
            "sparse",
            "polar",
            "sparse_matched",
            "sparse_fieldmatched",
            "field",
        }:
            check(u <= limit * L, "objective tolerance")
    required = (
        {"newton", "newton_floor", "sparse", "polar", "sparse_matched", "field", "polar_loose"}
        if N <= 6
        else {"newton", "newton_floor", "sparse"}
    )
    if N == 8:
        required.update(("polar", "sparse_matched"))
    check(required <= values.keys(), "missing comparisons")
    check(all(len(v) == 1 for v in values.values()), "different endpoints for repeated runs")
    u = {k: next(iter(v)) for k, v in values.items()}
    check(u["sparse"] / L - 1 < Fraction(366, 10**8), "fixed-schedule excess")
    check(u["newton"] <= R and u["newton"] < u["sparse"], "newton strictly tighter than sparse")
    print(
        f"  newton excess cap ~{float(u['newton'] / L - 1):.6g}, "
        f"sparse excess cap ~{float(u['sparse'] / L - 1):.6g}"
    )
    show_times(
        records,
        "sparse",
        "newton",
        base_reps=(2, 3, 4) if N <= 8 else (1, 2, 3),
        cand_reps=(1, 2, 3),
    )
    if N <= 8:
        c, s = u["polar"], u["sparse_matched"]
        check(u["newton"] < c, "newton strictly tighter than polar Clarabel")
        check(c > R, "comparison denominator")
        mismatch = abs(c - s) / (c - R)
        check(mismatch < Fraction(12, 1000), "mismatched achieved excesses")
        print(
            f"  Clarabel cap ~{float(c / L - 1):.6g}, calibrated sparse cap ~{float(s / L - 1):.6g}, "
            f"mismatch cap ~{float(mismatch):.4%}"
        )
        if N == 8:
            check(mismatch < Fraction(28, 10000), "N=8 matched comparison")
        show_times(records, "polar", "sparse_matched")
        if 3 <= N <= 6:
            show_times(records, "field", "sparse_fieldmatched")
            c, s = u["field"], u["sparse_fieldmatched"]
            check(u["newton"] < c, "newton strictly tighter than field Clarabel")
            check(c > R, "field comparison denominator")
            mismatch = abs(c - s) / (c - R)
            check(mismatch < Fraction(42, 1000), "field error mismatch")
            print(
                f"  Field cap ~{float(c / L - 1):.6g}, calibrated sparse cap ~{float(s / L - 1):.6g}, "
                f"mismatch cap ~{float(mismatch):.4%}"
            )
        if N == 6:
            check(u["polar_loose"] / R - 1 > Fraction(218, 10**6), "loose Clarabel comparison")
    if N == 2:
        for trial in json.loads((FOLDER / "vacuum_pilots.json").read_text()):
            dual(data, trial["y"], trial["upper"])
    print(f"  Verified reference and {len(checked)} distinct solver witnesses.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--N", type=int, nargs="+", default=[2, 3, 4, 5, 6, 8, 12])
    args = parser.parse_args()
    for side in args.N:
        run(side)

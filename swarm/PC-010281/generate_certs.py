#!/usr/bin/env python3
"""Rebuild the six witnesses. Verification does not require this search or a C compiler."""

from fractions import Fraction as F
from pathlib import Path
import argparse
import gzip
import json
import os
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
N = 12
DEN = 10**9

# a1^2, a2^2, t1, t2 (units 1/10000), nu (units 1/100000), followed
# by the polar half-angle tangents of successive rings (units 1/10000).
PARAMS = {
    "P1": (9766, 8969, 7598, 6266, 99521, [1285, 2838, 5021, 8360]),
    "P2": (9855, 8841, 8300, 5407, 99794, [1037, 2384, 4478, 7997]),
    "P3": (9893, 8765, 9057, 4164, 99693, [926, 2177, 4221, 7820]),
    "P4": (9953, 8802, 9545, 2931, 99432, [519, 1217, 2352, 4334, 7882]),
    "P5": (9975, 8818, 9704, 2245, 99636, [290, 679, 1311, 2412, 4375, 7905]),
    "P6": (9983, 8750, 9837, 1691, 99647, [252, 599, 1183, 2236, 4175, 7769]),
}


def circle(t):
    """Rational (cos, sin) with tan(angle/2) = t/10000."""
    d = 10000**2 + t * t
    return F(10000**2 - t * t, d), F(20000 * t, d)


def mesh(tangents):
    # Azimuths near multiples of 30 degrees, shifted by 15 on alternate rings.
    c15, s15 = circle(1317)
    c30, s30 = circle(2679)
    quarter = [[(1, 0), (c30, s30), (s30, c30)], [(c15, s15), circle(4142), (s15, c15)]]
    V = [(F(1), F(0), F(0))]
    for i, t in enumerate(tangents):
        c, s = circle(t)
        q = quarter[i % 2]
        for _ in range(4):
            V.extend((c, s * x, s * y) for x, y in q)
            q = [(-y, x) for x, y in q]

    def ring(i, j):
        return 1 + i * N + j % N

    # Join a ring edge to the intervening vertex of the next ring.
    top = [[0, ring(0, j), ring(0, j + 1)] for j in range(N)]
    last = len(tangents) - 1
    for i in range(last):
        for r, other in [(i, i + 1), (i + 1, i)]:
            for j in range(N):
                top.append([ring(r, j), ring(r, j + 1), ring(other, j + r % 2)])
    m = len(V)
    # Reflect through the origin. Split each equatorial quadrilateral along one diagonal.
    faces = top + [[m + k for k in tri] for tri in top]
    for j in range(N):
        a, b = ring(last, j), ring(last, j + 1)
        c, d = m + ring(last, j + N // 2), m + ring(last, j + 1 + N // 2)
        faces.extend([[a, b, c], [c, d, b]])
    return V, faces


def sign_mask(signs):
    if not all(s in (-1, 1) for s in signs):
        raise ValueError("Unexpected sign in solver output")
    return format(sum(1 << i for i, s in enumerate(signs) if s == 1), "x")


def encode_atoms(path, m):
    with path.open() as fp:
        dim, count = map(int, fp.readline().split())
        rows = [line.split() for line in fp]
    if dim != m or len(rows) != count or not rows:
        raise ValueError("Incomplete solver output")
    # Parse the printed decimals exactly. Renormalize before rounding down,
    # so the final sum of integer weights is at most DEN even with solver drift.
    weights = [F(row[0]) for row in rows]
    total = sum(weights)
    out = []
    for w, row in zip(weights, rows):
        if w <= 0 or len(row) != 2 * m + 1:
            raise ValueError("Invalid solver output")
        weight = (w * DEN) // total
        if weight:
            signs = list(map(int, row[1:]))
            out.append([weight, sign_mask(signs[:m]), sign_mask(signs[m:])])
    return out


def generate(name, work, outdir):
    x, y, s, t, p, tangents = PARAMS[name]
    a1_sq, a2_sq, t1, t2 = [F(k, 10000) for k in (x, y, s, t)]
    nu = F(p, 100000)
    V, faces = mesh(tangents)
    m = len(V)
    from verify_all import verify_polytope_and_ellipsoid, verify_cert_file

    print(f"Building {name} with {m} directions", flush=True)
    verify_polytope_and_ellipsoid(V, faces, a1_sq, a2_sq)
    target, output = work / "target.txt", work / "weights.txt"
    with target.open("w") as fp:
        print(m, file=fp)
        for u in V:
            for v in V:
                entry = -t1 * u[0] * v[0] - t2 * (u[1] * v[1] + u[2] * v[2])
                print(format(float(entry), ".17g"), file=fp)
    subprocess.run([work / "bpcg", target, output, "1000000", "0.001", "40", "1"], check=True)
    obj = dict(
        name=name,
        m=m,
        V=[[str(x) for x in v] for v in V],
        simplices=faces,
        a1_sq=str(a1_sq),
        a2_sq=str(a2_sq),
        t1=str(t1),
        t2=str(t2),
        nu=str(nu),
        W_denom=DEN,
        atoms=encode_atoms(output, m),
    )
    dest = work / (name + ".json.gz")
    # Omit the local path and timestamp from the gzip header.
    with dest.open("wb") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, compresslevel=9, mtime=0) as gz:
            gz.write(json.dumps(obj, separators=(",", ":")).encode("ascii"))
    verify_cert_file(dest, name)
    dest.replace(outdir / dest.name)


def main():
    if not __debug__:
        raise SystemExit("Verification requires enabled assertions. Run without -O.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("outdir", type=Path, help="Directory for rebuilt certificates")
    parser.add_argument("names", nargs="*", help="Optional subset such as P1 P6")
    args = parser.parse_args()
    if any(name not in PARAMS for name in args.names):
        parser.error("Choose names from P1, P2, P3, P4, P5, P6.")
    args.outdir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.outdir) as folder:
        work = Path(folder).resolve()
        subprocess.run(
            [
                os.getenv("CC", "cc"),
                "-std=c99",
                "-O3",
                "-ffp-contract=off",
                HERE / "bpcg_cert.c",
                "-lm",
                "-o",
                work / "bpcg",
            ],
            check=True,
        )
        for name in args.names or PARAMS:
            generate(name, work, args.outdir)


if __name__ == "__main__":
    main()

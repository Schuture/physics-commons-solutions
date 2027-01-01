#!/usr/bin/env python3
"""Exact camera residual and squared scales in NOTES.md. Standard library."""
import argparse
from fractions import Fraction as F
from math import comb, factorial


def camera_entry(i, j):
    """Base and folded derivative Gram entries for z**i and z**j."""
    if (i-j) % 2:
        return F(0), F(0)
    h = i+j
    base = F(4*i*j, h*(h*h-1))
    cross = F(i*j-i-j-1, (h+1)*comb(h, i))
    return base, base - 2*(-1)**j*cross


def orthogonalize(matrix):
    """Eliminate from low degrees. Return all exact squared residuals."""
    a = [list(row) for row in matrix]
    d = []
    for i, row in enumerate(a):
        assert row[i] > 0
        d.append(row[i])
        for j in range(i+1, len(a)):
            t = a[j][i]/row[i]
            for k in range(j, len(a)):
                a[k][j] -= t*row[k]
                if k != j:
                    a[j][k] = a[k][j]
    return d


def camera_residuals(m, delta):
    """r_j^2 for j = 1,...,m in a list with a dummy at index 0."""
    delta = F(delta)
    assert delta > 0
    result = [None]*(m+1)
    for first in (1, 2):
        inds = range(first, m+1, 2)
        matrix = []
        for i in inds:
            row = []
            for j in inds:
                base, folded = camera_entry(i, j)
                row.append(base+folded/delta)
            matrix.append(row)
        for j, scale in zip(inds, orthogonalize(matrix)):
            result[j] = 2**(2*j-1)*scale
    return result


def scale_rows(m, delta):
    """Comparison scales only. These are not literal finite minimax counts."""
    delta = F(delta)
    residuals = camera_residuals(m, delta)
    for j in range(1, m+1):
        k = (j+1)//2
        q = (factorial(k)*(4/delta)**k)**2
        camera = (factorial(j)*(2/delta)**j)**2 / residuals[j]
        yield j, residuals[j], q, q*4**(j//2), camera, camera/q


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("m", type=int, nargs="?", default=8)
    parser.add_argument("delta", type=F, nargs="?", default=F(1, 4))
    args = parser.parse_args()
    if args.m < 1 or not 0 < args.delta <= F(1, 4):
        parser.error("use m >= 1 and 0 < delta <= 1/4")
    print("Exact comparison scales for Delta =", args.delta)
    print("m,r_squared,quantum,adjacent,camera,camera_over_quantum")
    for row in scale_rows(args.m, args.delta):
        print(*row, sep=",")


if __name__ == "__main__":
    main()


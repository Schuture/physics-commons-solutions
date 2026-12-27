"""Add an explicit quantitative lower bound to a scalar interval functional."""

from regions import *
import solo
import verify as V
import numpy as np
from domains import project
import light


def largest(A):
    H, P = A
    if P.min() <= 0:
        return 0
    ids = H < 0
    if not ids.any():
        return 2 * UNIT
    return min(2 * UNIT, int(((P[ids] - 1) // (-H[ids])).min()))


def price(r, check=True):
    k, n, h, box, y = r
    _, _, B, F = V.unpack(["s", n, h, box, y])
    table = V.tab(n, h, 0, False, True)
    P = light.conv_even(project(table, F, False))
    Z = table[1]
    W = np.zeros_like(P)
    W[0, :, : len(Z)] = UNIT * np.outer(F[0][0], Z)
    R, E = light.external(np.stack([P, W], axis=1), B, P.shape[-1])
    H = R - E
    q = largest(H)
    # Refine just the internal dimension once.
    q = max(q, min(map(largest, light.halves(H))))
    if check and q > 0 and not solo.light_bound(r + [q]):
        raise ValueError(r[:4], q)
    return q


if __name__ == "__main__":
    out, *files = sys.argv[1:]
    data = []
    for r in read(files):
        v = price(r)
        print(r[1], *r[3], v, flush=True)
        if v > 0:
            data.append(r + [v])
    save(out, data)

"""Small exact mixed exclusion around the Wick line. No C++ or optimizer.

This checks 24 complete order-nine records on a closed rectangle. It uses
the sign proof in verify.py and a Cartesian partition for geometry.
"""
import os
os.environ["N3_NO_GMP"] = "1"

import json
from itertools import islice
from pathlib import Path
import verify as V
from radial import require


def main():
    require(V.gmp is None)
    with Path(__file__).with_name("certificates.jsonl").open() as f:
        rows = [json.loads(line) for line in islice(f, 24)]
    require(len(rows) == 24)
    boxes = []
    for index, row in enumerate(rows, 1):
        require(row[:3] == ["m", 9, 16] and len(row) == 5)
        a, b, c, d = row[3]
        require(all(type(x) is int for x in (a, b, c, d)))
        require(50000000 < a < b < c < d <= 300000000)
        require(V.worker((index, row)) == ("m", 9, 16))
        boxes.append((a, b, c, d))
        print("Signs passed", index, a, b, c, d, flush=True)
    u, v, w, z = 50050000, 56000000, 90000000, 123000000
    xs = sorted({u, v} | {x for box in boxes for x in box[:2] if u < x < v})
    ys = sorted({w, z} | {y for box in boxes for y in box[2:] if w < y < z})
    for l, r in zip(xs, xs[1:]):
        for p, q in zip(ys, ys[1:]):
            require(any(a <= l and r <= b and c <= p and q <= d for a, b, c, d in boxes))
    print("Closed cells", (len(xs)-1)*(len(ys)-1))
    print("PASS mixed exclusion [0.5005, 0.56] x [0.9, 1.23]")


if __name__ == "__main__":
    main()

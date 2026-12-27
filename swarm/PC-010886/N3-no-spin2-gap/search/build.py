"""Generate numeric power coefficients; search convenience only."""

from pathlib import Path
import os, sys
import numpy as np
from math import isqrt

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from radial import moments, mul_one, indices
from multiprocessing import Pool

work = Path(os.getenv("N3WORK", str(Path(__file__).resolve().parents[2] / ".tmp"))) / "cache"


def shift(a, x):  # replace D=x+z in ascending polynomial
    y = a.copy()
    for k in range(y.shape[-1] - 1, 0, -1):
        y[..., k - 1 : -1] += x * y[..., k:]
    return y


def name(N, H, l, mixed, low):
    return work / f"m{N}_{H}_{l}_{int(mixed)}_{int(low)}.npz"


def make(args):
    N, H, l, mixed, low = args
    file = name(*args)
    if file.exists():
        return
    a = 0 if low else max(l + 1, 2 if l else 3)
    K = H - 1 - max(a, 0)
    U, den = moments(l, K, N, mixed)
    if a:
        U = shift(U, a)
        den = shift(den, a)
    # round to long double after cancellation in sqrt(2)
    p = 384
    q = isqrt(2 << (2 * p))
    X = U[0] * (1 << p) + U[1] * q
    # conversion Python int -> long double through string for accuracy
    W = np.array([str(v) for v in X.flat], dtype=np.longdouble).reshape(X.shape) * np.ldexp(
        np.longdouble(1), -p
    )
    Z = np.array([str(v) for v in den], dtype=np.longdouble)
    np.savez(file, W=W, Z=Z)


def allfiles(N, H):
    for l in range(H - 1):
        if not (l % 2):
            yield (N, H, l, False, False)
        yield (N, H, l, True, False)
    for mixed in (False, True):
        yield (N, H, 0, mixed, True)


if __name__ == "__main__":
    N, H = map(int, sys.argv[1:3])
    work.mkdir(parents=True, exist_ok=True)
    with Pool(int(sys.argv[3]) if len(sys.argv) > 3 else 6) as p:
        p.map(make, allfiles(N, H), chunksize=1)

"""C2/C3/P0 second moments compared with a direct Haar Monte Carlo."""
from itertools import combinations
from math import factorial, sqrt
from pathlib import Path
from fractions import Fraction as F
import argparse
import numpy as np

from common import sector
from closed import coefficients
from native import moment_series
from spin import two_copy
from bench import random, DATA, write


def block(m, k, n, h, count=32768, batch=1024):
    """Numerical calibration, no claim of a rigorous interval in Haar space."""
    rng = random(7, m, k, n*100+h)
    N = n//2
    L2, E0, E2, E3 = [], [], [], []
    for start in range(0, count, batch):
        b = min(batch, count-start)
        A = rng.normal(size=(b, m, k))+1j*rng.normal(size=(b, m, k))
        W, T = np.linalg.qr(A)
        u = T.diagonal(axis1=1, axis2=2)
        R = W[:, :h, :]*(u/abs(u))[:, None, :]
        D = R @ R.transpose(0, 2, 1)
        g = moment_series(D, N, 3)[:, :, N]
        L = g[:, 0].copy()
        for j in range(1, h):
            for ix in combinations(range(h), j):
                I = np.array(ix)
                L += (-1)**(h-j)*moment_series(D[:, I[:, None], I], N, 0)[:, 0, N]
        L /= sector(m, k, h, N)[0][N]*float(prod_rising(k, N))/factorial(N)
        L2.extend(L*L)
        for d, values in zip([0, 2, 3], [E0, E2, E3]):
            p = g @ coefficients(m, k, h, N, d)[:, N]
            values.extend((p-L)**2)
    results = []
    for d, values in zip([0, 2, 3], [E0, E2, E3]):
        truth, _, err = two_copy(m, k, n, h, d)
        results.append(dict(m=m, k=k, n=n, h=h, degree=d, count=count,
                            target_squared=float(truth), target_mc=float(np.mean(L2)),
                            target_se=float(np.std(L2, ddof=1)/sqrt(count)),
                            exact=str(err), mse=float(err), empirical=float(np.mean(values)),
                            se=float(np.std(values, ddof=1)/sqrt(count))))
    return results


def prod_rising(k, N):
    x = F(1)
    for j in range(N):
        x *= F(k, 2)+j
    return x


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=DATA)
    args = p.parse_args()
    results = []
    for key in [(4, 4, 4, 2), (6, 3, 4, 3), (8, 8, 6, 4),
                (8, 4, 6, 4), (10, 10, 8, 4), (10, 5, 8, 4)]:
        results.extend(block(*key))
    write(args.data/"calibrate.csv", results)


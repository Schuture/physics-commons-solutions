"""S4 and direct rejection at the same degree and common m^2 cutoff."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from math import ceil
from pathlib import Path
from time import perf_counter

from bench import circuit, random, write, DATA
from common import sector
from closed import Reject, coefficients, path_draw
from spin import marker_coefficients


def task(case):
    m, a, nu, rep = case
    k = ceil(a*m)
    N = m*m//2
    R = circuit(m, rep)[:, :k]
    records = []
    for method, batch, stream in (("direct", 10, 13), ("path", 1, 14)):
        for fn in (coefficients, marker_coefficients, sector):
            fn.cache_clear()
        rng = random(stream, m, rep, 3)
        t = perf_counter()
        if method == "direct":
            alg = Reject(R, nu, N, 3)
            samples = [alg.draw(rng) for _ in range(batch)]
        else:
            samples = [path_draw(R, nu, N, 3, rng)]
        elapsed = (perf_counter()-t)/batch
        for n, s in samples:
            assert n % 2 == 0 and 0 <= s < 1 << m and s.bit_count() <= n <= 2*N
        records.append(dict(m=m, alpha=a, nu=nu, k=k, rep=rep, N=N,
                            degree=3, method=method, samples=batch, seconds=elapsed))
    print(*case, round(elapsed, 5), flush=True)
    return records


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--data", type=Path, default=DATA)
    args = parser.parse_args()
    assert 1 <= args.jobs <= 16
    grid = [(m, a, v, i) for m in range(16, 3, -2) for a, v in [(1., .5), (.5, 2.)]
            for i in range(3)]
    with ProcessPoolExecutor(args.jobs) as pool:
        results = list(pool.map(task, grid))
    write(args.data/"path_cost.csv", [r for x in results for r in x])

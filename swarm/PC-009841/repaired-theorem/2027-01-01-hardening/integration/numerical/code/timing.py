"""Online timings, separate from enumerating and propagating output laws."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from time import perf_counter, process_time
from math import ceil
import argparse
import json
import os

from common import sector, cutoff
from bench import circuit, random, DATA, write, HERE
from closed import Reject, coefficients
from spin import marker_coefficients
from field import parameters
from excursion import draw
from informative import Weights


def grid():
    cases = []
    for r in range(3):
        for m in (8, 12, 16, 24, 32, 48, 64, 96, 128, 192):
            for d in (0, 3):
                cases.append(("reject", m, 1., .5, d, r))
        for m in (6, 8, 10, 12, 14, 16, 18, 20, 24):
            cases.append(("warm", m, .5, .5, 4, r))
        for m in (6, 8, 10, 12):
            cases.append(("fresh", m, .5, .5, 4, r))
    return cases


def measure(case):
    method, m, a, nu, d, r = case
    k = ceil(a*m)
    U = circuit(m, r)
    R = U[:, :k]
    rng = random(10+["reject", "warm", "fresh"].index(method), m, r, d)
    for fn in (parameters, coefficients, marker_coefficients, sector):
        fn.cache_clear()
    entries = timeouts = steps = trials = 0
    count = 10 if method == "reject" else 1
    t0, u0 = perf_counter(), process_time()
    if method == "reject":
        N = cutoff(k, nu, 1.e-10)
        sampler = Reject(R, nu, N, d)
        outcomes = [sampler.draw(rng) for _ in range(count)]
        trials, timeouts = sampler.trials, sampler.timeouts
    elif method == "warm":
        N = 8
        sampler = Weights(R, a, nu, N)
        outcomes = [sampler.warm_draw(rng)]
        steps, entries = m*m, len(sampler.cache)
    elif method == "fresh":
        N = 8
        n, s, trials, work, failed = draw(U, k, a, nu, N, rng)
        timeouts = int(failed)
        steps = work + (0 if failed else m*m)
        outcomes = [(n, s)]
    else:
        raise ValueError(method)
    t, u = (perf_counter()-t0)/count, (process_time()-u0)/count
    for n, s in outcomes:
        assert 0 <= s < 1 << m and n % 2 == 0 and s.bit_count() <= n
    return dict(method=method, m=m, alpha=a, nu=nu, k=k, rep=r, degree=d,
                N=N, samples=count, attempts=trials, steps=steps, cache_entries=entries,
                timeouts=timeouts, seconds=t, cpu_s=u)


def task(job):
    case, path, resume = job
    checkpoint = path/("_".join(map(str, case))+".json")
    if resume and checkpoint.is_file():
        return json.loads(checkpoint.read_text())
    row = measure(case)
    checkpoint.write_text(json.dumps(row, allow_nan=False))
    print(*case, round(row["seconds"], 6), flush=True)
    return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--data", type=Path, default=DATA)
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    assert 1 <= args.jobs <= 16
    root = Path(os.environ.get("TMPDIR", HERE/".work"))/"w7-checkpoints"/"timing"
    root.mkdir(exist_ok=True, parents=True)
    with ProcessPoolExecutor(args.jobs) as pool:
        rows = list(pool.map(task, [(c, root, args.resume) for c in grid()]))
    write(args.data/"timing.csv", rows)


"""Generate deterministic circuit-level records for the numerical appendix.

All random seeds are specified in this file. Records store measured times,
which will vary. A circuit with the same (m, rep) is shared across treatments.
"""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from time import perf_counter
import argparse
import csv
import json
import math
import os
import numpy as np

from common import haar, reference_counts, tv, evaluate, cutoff
from reference import exact, independent
from closed import all_scores, law, path_law
from informative import Weights, warm_law, clip
from chain import conditional

CLOSED = ((1., .5), (1., 2.), (.5, 2.), (.5, 4.))
INFO = ((.5, .5), (.375, 1.), (.25, 1.))
SEED = 20270101
HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data"


def random(stream, m, rep, extra=0):
    return np.random.default_rng([SEED, stream, m, rep, extra])


def circuit(m, rep):
    # Use an archived binary input when explicitly requested. Sizes outside
    # the small reference grids (e.g. the timing experiments) still use QR.
    if path := os.environ.get("W7_FRAMES"):
        from frames import load, key
        matrix = load(path).get(key(m, rep))
        if matrix is not None:
            return matrix.copy()
    return haar(m, random(0, m, rep))


def write(path, results):
    path.parent.mkdir(exist_ok=True, parents=True)
    keys = list(dict.fromkeys(key for row in results for key in row))
    with path.open("w", newline="") as f:
        out = csv.DictWriter(f, fieldnames=keys)
        out.writeheader()
        out.writerows(results)


def cases(which):
    if which == "closed":
        return [(m, a, v, r) for m in (4, 6, 8, 10, 12, 14, 16)
                for a, v in CLOSED for r in range(6)]
    if which == "reference18":
        return [(18, a, v, r) for a, v in ((1., .5), (.5, 4.), (.25, .5))
                for r in range(4)]
    if which == "info":
        return [(m, a, v, r) for m in (6, 8, 10, 12, 14)
                for a, v in INFO for r in range(6)]
    if which == "fixed":
        return [(m, a, v, r) for m in (8, 10, 12)
                for a, v in INFO if a != .25 or m > 8 for r in range(6)]
    if which == "path":
        return [(m, a, v, r) for m in (4, 6, 8, 10)
                for a, v in ((1., .5), (.5, 2.)) for r in range(6)]
    if which == "excursion":
        return [(m, a, v, r) for m in (6, 8, 10)
                for a, v in INFO if a != .25 or m > 8 for r in range(6)]
    raise ValueError(which)


def baselines(m, k, nu, N, R, P, click):
    q = reference_counts(m, k, nu, N)[np.bitwise_count(np.arange(1 << m))]
    q[0, 0] += 1-q.sum()
    t = evaluate(q, P, click)
    return dict(independent=tv(independent(R, nu), click), c1_click=t["click"],
                c1_joint=t["joint"])


def test_fit(info, click, m):
    rows = [j for j, v in enumerate(info) if "fitted" in v]
    fit = [j for j in rows if info[j]["fitted"]]
    def mass(indices):
        return float(click[indices].sum())
    return dict(eligible=mass(rows), fitted=mass(fit),
                flat=mass([j for j in rows if info[j]["gap"] <= 1.e-11]),
                nominal=mass([j for j in fit if info[j]["at_nominal"]]),
                retry=mass([j for j in fit if info[j]["retry"]]),
                aligned=mass([j for j in fit if info[j]["mismatch"] <= 1/m]),
                max_residual=float(max((info[j]["residual"] for j in fit), default=0.)),
                dim_exception=mass([j for j in rows if info[j]["B"] != j.bit_count()-1]))


def record(which, case):
    m, alpha, nu, rep = case
    k = math.ceil(alpha*m)
    U = circuit(m, rep)
    R = U[:, :k]
    N = 8
    if which == "closed":
        N = cutoff(k, nu, 1.e-10)
    if which == "reference18":
        N = 24
    if which == "path":
        N = m*m//2
    info = dict(m=m, alpha=alpha, k=k, nu=nu, rep=rep, N=N)
    t = perf_counter()
    P, click, diagnostics = exact(R, nu, N)
    info["reference_s"] = perf_counter()-t
    diagnostics["ref_negative"] = diagnostics.pop("negative")
    info.update(diagnostics)
    info.update(baselines(m, k, nu, N, R, P, click))
    if which == "reference18":
        return [info]
    out = []
    if which in ("closed", "path"):
        t = perf_counter()
        scores = all_scores(R, N)
        info["score_tables_s"] = perf_counter()-t
        for d, x in scores.items():
            q, diag = law(x, m, k, nu)
            t = perf_counter()
            if which == "path":
                init = evaluate(q, P, click)
                q, path = path_law(x, m, k, nu)
                diag.update(direct=init["joint"], start_timeout=path["timeout"],
                            path_s=perf_counter()-t)
            assert abs(q.sum()-1.) < 1.e-9
            out.append(dict(info, degree=d, **diag, **evaluate(q, P, click)))
    elif which in ("info", "fixed"):
        t = perf_counter()
        tab = Weights(R, alpha, nu, N, direction="fit" if which == "info" else "fixed")
        S, desc = tab.all_degrees()
        info["weight_tables_s"] = perf_counter()-t
        info.update(test_fit(desc, click, m))
        for j, a in enumerate(S):
            d = j*2
            t = perf_counter()
            w = clip(a)
            q, stat = warm_law(w, m, k, nu)
            assert abs(q.sum()-1.) < 1.e-9
            time = perf_counter()-t
            err = evaluate(q, P, click)
            staterr = evaluate(conditional(stat, w), P, click)
            out.append(dict(info, degree=d, Z=float(w.sum()), chain_s=time,
                            negative=float(-np.minimum(a, 0).sum()),
                            pre_l1=float(abs(w-P).sum()+diagnostics["tail"]),
                            mixing=tv(stat, q.sum(axis=1)),
                            stat_click=staterr["click"], stat_joint=staterr["joint"], **err))
    elif which == "excursion":
        from excursion import bridge, pooled
        t = perf_counter()
        # A single circuit-independent nested Haar draw per experiment.
        grid = bridge(U, k, alpha, nu, N, random(1, m, rep))
        q, diag = pooled([grid])
        info["excursion_s"] = perf_counter()-t
        out.append(dict(info, **diag, **evaluate(q, P, click)))
    else:
        raise ValueError(which)
    return out


def task(args):
    which, case, root, resume = args
    path = root / ("_".join(map(str, case))+".json")
    if resume and path.is_file():
        return json.loads(path.read_text())
    t = perf_counter()
    records = record(which, case)
    payload = json.dumps(records, allow_nan=False)
    path.with_suffix(".part").write_text(payload)
    path.with_suffix(".part").replace(path)
    print(which, *case, round(perf_counter()-t, 2), flush=True)
    return records


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("which", choices=["info", "fixed", "closed", "reference18",
                                     "path", "excursion"])
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--data", type=Path, default=DATA)
    ap.add_argument("--resume", action="store_true",
                    help="reuse checkpoints only with identical code and settings")
    ap.add_argument("--work", type=Path,
                    default=Path(os.environ.get("TMPDIR", HERE / ".work")) / "w7-checkpoints")
    ap.add_argument("--one", action="store_true", help="smoke test to stdout only")
    args = ap.parse_args()
    which = args.which
    grid = cases(which)
    if args.one:
        print(json.dumps(record(which, grid[0]), indent=2))
        return
    assert 1 <= args.jobs <= 16
    root = args.work/which
    root.mkdir(exist_ok=True, parents=True)
    order = sorted(grid, key=lambda c: (-c[0], c[-1]))
    with ProcessPoolExecutor(args.jobs) as executor:
        results = executor.map(task, [(which, case, root, args.resume) for case in order])
        rows = dict(zip(order, results))
    write(args.data/(which+".csv"), [r for case in grid for r in rows[case]])


if __name__ == "__main__":
    main()


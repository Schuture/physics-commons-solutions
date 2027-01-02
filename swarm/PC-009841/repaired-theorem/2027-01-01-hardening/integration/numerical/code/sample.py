"""Generate actual (n, mask) draws, with no reference oracle."""
import argparse
from fractions import Fraction as F
from math import ceil
import json
from time import perf_counter
import numpy as np

from common import haar, cutoff
from closed import Reject, path_draw
from informative import Weights
from excursion import bridge, draw
from finite import IntegerFallback, precision, integral_reading, finite_cutoff


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--method", choices=["auto", "reject", "path", "warm",
                                        "fresh", "fixed", "integer"], default="auto")
    p.add_argument("--m", type=int, default=6)
    p.add_argument("--alpha", type=F, default=F(1))
    p.add_argument("--nu", type=F, default=F(1, 2))
    p.add_argument("--unitary", help="optional complex .npy square unitary, overrides m")
    p.add_argument("--seed", type=int, default=8101)
    p.add_argument("--degree", type=int, choices=(0, 2, 3), default=3,
                   help="closed score only")
    p.add_argument("--backend", choices=("subset", "sites", "corrected", "gates"), default="subset",
                   help="informative contraction")
    p.add_argument("--fit-rule", choices=("trials", "mesh", "aligned"), default="trials",
                   help="informative tilt selection and optional alignment screen")
    p.add_argument("--pairs", type=int, help="override the floating point cutoff")
    p.add_argument("--count", type=int, default=1)
    args = p.parse_args()
    if not (0 < args.alpha <= 1 and args.nu > 0 and args.m > 0 and args.count > 0):
        p.error("require m,count,nu>0 and 0<alpha<=1")
    rng = np.random.default_rng(args.seed)
    U = np.load(args.unitary, allow_pickle=False) if args.unitary else haar(args.m, rng)
    m = len(U)
    if U.shape != (m, m) or not np.allclose(U.conj().T @ U, np.eye(m), atol=1.e-10, rtol=0):
        p.error("supply a square unitary matrix")
    k = ceil(args.alpha*m)
    R = np.asarray(U[:, :k], complex)
    a, nu = float(args.alpha), float(args.nu)
    method = args.method
    if method == "auto":
        method = "reject" if args.alpha*(3+args.alpha*args.nu) >= 2 else "fresh"
    if method in ("fresh", "warm", "fixed") and a*(3+a*nu) >= 2:
        p.error("select an informative point for this pilot")
    if method == "integer" and args.pairs is not None:
        p.error("integer uses its own certified cutoff")
    if args.pairs is not None and args.pairs < 1:
        p.error("the pair cutoff must be positive")
    start = perf_counter()
    meta = dict(m=m, k=k, nu=str(args.nu), method=method, seed=args.seed)
    if method in ("path", "reject"):
        N = args.pairs if args.pairs is not None else (
            cutoff(k, nu, 1.e-10) if method == "reject" else m*m//2)
        meta["degree"] = args.degree
        if method == "reject":
            sampler = Reject(R, nu, N, args.degree)
            def get():
                return sampler.draw(rng)
        else:
            def get():
                return path_draw(R, nu, N, args.degree, rng)
    elif method == "integer":
        A, B, _ = integral_reading(U)
        N = finite_cutoff(k, args.nu)
        sampler = IntegerFallback(A[:, :k], B[:, :k], 40, args.nu, N)
        bound = sum(precision(m, k, args.nu, 40, 48, N, 64).values())
        meta["tv_bound"] = float(np.nextafter(float(bound), np.inf))
        def get():
            return sampler.draw(int(rng.bit_generator.random_raw()))
    else:
        backend = args.backend
        N = args.pairs if args.pairs is not None else (2 if backend != "subset" else 8)
        if backend == "gates" and N > 2:
            p.error("use --pairs 1 or 2 with gates")
        meta.update(backend=backend, fit_rule=args.fit_rule)
        if method == "warm":
            sampler = Weights(R, a, nu, N, backend=backend, fit_rule=args.fit_rule)
            def get():
                return sampler.warm_draw(rng)
        else:
            pool = ([bridge(U, k, a, nu, N, rng, backend, args.fit_rule)]
                    if method == "fixed" else None)
            def get():
                return draw(U, k, a, nu, N, rng, pool=pool, backend=backend,
                            fit_rule=args.fit_rule)
    samples = []
    for _ in range(args.count):
        value = get()
        n, mask = value[:2]
        rec = dict(n=int(n), mask=int(mask), rows=[i for i in range(m) if mask >> i & 1])
        if len(value) > 2:
            rec.update(attempts=value[2], excursion_steps=value[3], timeout=value[4])
        samples.append(rec)
    if method == "reject":
        meta.update(trials=sampler.trials, timeouts=sampler.timeouts)
    meta.update(pair_cutoff=N, seconds=perf_counter()-start, samples=samples)
    print(json.dumps(meta, indent=2))


if __name__ == "__main__":
    main()


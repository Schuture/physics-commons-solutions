"""Benchmarks on the original square 2D dipole-power instances.

Workers are launched serially with the same imports, CPU and thread limits.
For the archived fixed-penalty experiments use run_bench.py instead.
"""

import argparse
import json
import os
from pathlib import Path
import platform
import resource
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
SIZES = (2, 3, 4, 5, 6, 8, 12)
OVERLAP = (2, 3, 4, 5, 6)
THREADS = (
    "OPENBLAS_NUM_THREADS",
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "BLIS_NUM_THREADS",
    "RAYON_NUM_THREADS",
)
for key in THREADS:
    os.environ[key] = "1"


def save(dest, record):
    dest.parent.mkdir(exist_ok=True, parents=True)
    tmp = dest.with_suffix(".tmp")
    tmp.write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")
    tmp.replace(dest)


def rss():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024


def stamp():
    return (time.process_time(), time.perf_counter())


def times(a, b):
    return dict(cpu=b[0] - a[0], wall=b[1] - a[1])


def worker(args):
    import numpy as np
    import scipy
    import clarabel
    import flint
    from maxwell_qcqp import build_2d_tm_qcqp
    from reduced import eliminate, solve_sparse, solve_clarabel
    from reference import newton
    from verify import FieldData, lower_bound

    N = args.N[0]
    engine = args.engine[0]
    cpu = "unspecified"
    if Path("/proc/cpuinfo").exists():
        cpu = next(
            (
                v.split(":", 1)[-1].strip()
                for v in Path("/proc/cpuinfo").read_text().splitlines()
                if v.startswith("model name")
            ),
            cpu,
        )
    machine = dict(
        python=platform.python_version(),
        numpy=np.__version__,
        scipy=scipy.__version__,
        clarabel=clarabel.__version__,
        flint=flint.__version__,
        cpu=cpu,
        system=platform.system(),
        affinity=sorted(os.sched_getaffinity(0)),
        threads=1,
    )
    n = (N + 6) ** 2
    base = dict(N=N, n=n, m=N * N, engine=engine, machine=machine, import_rss_mib=rss())
    a = stamp()
    prob = build_2d_tm_qcqp(N)
    polar = engine.startswith("polar")
    if engine in ("reference", "newton", "newton_floor"):
        if args.mu_end is not None:
            r = newton(prob, last_mu=args.mu_end)
        elif engine == "newton_floor":
            r = newton(prob, last_mu=args.target / (N * N))
        else:
            r = newton(prob)
        sol = dict(
            steps=r["steps"],
            iters=r["steps"],
            mu=r["mu"],
            mu_end=r["mu"],
            raw=r["raw_upper"],
            raw_other=r["raw_lower"],
            raw_lower=r["raw_lower"],
            raw_upper=r["raw_upper"],
            status="Candidate",
            y=r["y"],
        )
    else:
        p = prob if polar else eliminate(prob)
        if engine.startswith("sparse"):
            sol = solve_sparse(p, target=args.target, mu_end=args.mu_end)
        else:
            sol = solve_clarabel(
                p,
                polar=polar,
                tol=args.tol,
                merge=args.merge,
                compact=not args.noncompact,
                verbose=args.verbose,
            )
    b = stamp()
    base.update(solve=times(a, b), solve_rss_mib=rss(), P_vac=prob["P_vac"])
    try:
        if sol.get("status") not in ("Solved", "AlmostSolved", "Candidate", None):
            raise ArithmeticError("no candidate: " + sol["status"])
        cert = FieldData(N).bound(sol["y"])
        if engine == "reference":
            cert.update(lower_bound(N, r["T"]))
            if cert["lower"] > cert["upper"] or cert["upper"] - cert["lower"] > 1.0e-7:
                raise ArithmeticError("reference interval")
    except ArithmeticError as e:
        cert = dict(failure=str(e))
    c = stamp()
    base.update(cert=cert, verification=times(b, c), total=times(a, c), peak_mib=rss())
    sol["y"] = sol["y"].tolist()
    base.update(sol)
    dest = args.out
    if engine == "reference" and "failure" not in cert:
        dest.parent.mkdir(exist_ok=True, parents=True)
        np.savez_compressed(dest.with_suffix(".npz"), T=r["T"])
    save(dest, base)
    print(
        f"{engine:11s} N={N:2d} {sol.get('status', '')} cert={cert} "
        f"cpu={c[0] - a[0]:.5f}s wall={c[1] - a[1]:.5f}s peak={base['peak_mib']:.2f} MiB",
        flush=True,
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--worker", action="store_true", help=argparse.SUPPRESS)
    p.add_argument("--out", type=Path, help=argparse.SUPPRESS)
    p.add_argument("--outdir", type=Path, default=DATA / "study")
    p.add_argument("--engine", nargs="+", default=["sparse", "polar"])
    p.add_argument("--N", nargs="+", type=int, default=OVERLAP)
    p.add_argument("--reps", type=int, default=1)
    p.add_argument("--first", type=int, default=1)
    p.add_argument("--tol", type=float, default=1.0e-6, help="Clarabel setting")
    p.add_argument("--target", type=float, default=1.0e-4, help="sparse schedule")
    p.add_argument("--mu-end", type=float)
    p.add_argument(
        "--merge",
        default="clique_graph",
        choices=["clique_graph", "parent_child", "none", "off"],
    )
    p.add_argument("--noncompact", action="store_true")
    p.add_argument("--verbose", action="store_true")
    args = p.parse_args()
    if args.worker:
        return worker(args)
    if not sys.platform.startswith("linux"):
        raise RuntimeError("run the RSS comparison on Linux")
    os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})
    for rep in range(args.first, args.first + args.reps):
        for N in args.N:
            for engine in args.engine if rep % 2 else args.engine[::-1]:
                if engine.split("_")[0] not in (
                    "reference",
                    "newton",
                    "sparse",
                    "field",
                    "polar",
                ):
                    raise ValueError(engine)
                dest = args.outdir / f"{engine}_{N:02d}_{rep}.json"
                command = [
                    sys.executable,
                    "-B",
                    "-u",
                    str(HERE / "study.py"),
                    "--worker",
                    "--engine",
                    engine,
                    "--N",
                    str(N),
                    "--tol",
                    str(args.tol),
                    "--target",
                    str(args.target),
                    "--merge",
                    args.merge,
                    "--out",
                    str(dest),
                ]
                if args.mu_end is not None:
                    command.extend(["--mu-end", str(args.mu_end)])
                if args.noncompact:
                    command.append("--noncompact")
                if args.verbose:
                    command.append("--verbose")
                subprocess.run(command, check=True)


if __name__ == "__main__":
    main()

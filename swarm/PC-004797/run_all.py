"""Single-command deterministic reproduction driver for PC-004797:
Physical Origin of the Compact TeV Halos around Middle-Aged Pulsars (Geminga & Monogem).

Usage (<=2 cores, single-threaded BLAS/Numba per worker):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
    python3 run_all.py

Runs all three independent quantitative modules (in parallel across 2 worker processes
by default, or serially with `--serial`), all limiting-case verifications, and all
4-level resolution convergence tables, saving complete machine-readable results to
results_summary.json.
"""

from concurrent.futures import ProcessPoolExecutor
import json
import os
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))


def _run_m1_and_m2():
    if str(HERE) not in sys.path:
        sys.path.insert(0, str(HERE))
    import module1_aniso_ballistic as m1
    import module2_self_generated as m2
    ver1 = m1.run_module1_verifications()
    rec1 = m1.analyze_isotropic_ballistic_recchia()
    ani1 = m1.analyze_anisotropic_joint()
    res2 = m2.run_module2_suite()
    return {"verifications": ver1, "isotropic_ballistic_recchia": rec1, "anisotropic_joint": ani1}, res2


def _run_m3():
    if str(HERE) not in sys.path:
        sys.path.insert(0, str(HERE))
    import module3_snr_and_compare as m3
    return m3.run_module3_suite()


def main():
    t0 = time.time()
    print("=" * 78, flush=True)
    print("PC-004797 REPRODUCTION SUITE: GEMINGA & MONOGEM COMPACT TeV HALOS", flush=True)
    print("=" * 78, flush=True)

    serial = ("--serial" in sys.argv)
    if serial:
        m1_res, res2 = _run_m1_and_m2()
        res3 = _run_m3()
    else:
        import physics  # warm shared Numba cache before spawning 2 workers
        with ProcessPoolExecutor(max_workers=2) as ex:
            fut_12 = ex.submit(_run_m1_and_m2)
            fut_3 = ex.submit(_run_m3)
            m1_res, res2 = fut_12.result()
            res3 = fut_3.result()

    summary = {
        "runtime_seconds": round(time.time() - t0, 2),
        "module1": m1_res,
        "module2_self_generated": res2,
        "module3_snr_boris": res3,
    }

    out_path = HERE / "results_summary.json"
    with open(out_path, "w") as f:
        json.dump(summary, f, indent=2)

    print("\n" + "=" * 78, flush=True)
    print(f"ALL 3 MODULES COMPLETE in {summary['runtime_seconds']:.1f} s -> {out_path}", flush=True)
    print("=" * 78, flush=True)


if __name__ == "__main__":
    main()

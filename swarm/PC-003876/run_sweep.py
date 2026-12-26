#!/usr/bin/env python3
"""
run_sweep.py - Parallel (<=4 processes, 1 thread/process) dynamo.c job runner
with automatic CFL dt-halving retry on blowup and clean JSON summary logging.
"""
import concurrent.futures
import json
import os
import subprocess
import sys
import time

BIN = os.path.abspath("./.tmp/dynamo/dynamo")
BASE_ENV = dict(os.environ)
BASE_ENV["OMP_NUM_THREADS"] = "1"
BASE_ENV["OPENBLAS_NUM_THREADS"] = "1"
BASE_ENV["MKL_NUM_THREADS"] = "1"
BASE_ENV["NUMBA_NUM_THREADS"] = "1"


def run_job(job):
    """job dict: {'name', 'args': [...], 'out_csv', 'retry_dt': bool}"""
    name = job["name"]
    out_csv = job["out_csv"]
    log_path = out_csv.replace(".csv", ".log")
    if job.get("skip_if_exists") and os.path.exists(out_csv) and os.path.getsize(out_csv) > 500:
        return {"name": name, "status": "skipped", "rc": 0, "wall_s": 0.0}

    args = list(job["args"])
    max_tries = 3 if job.get("retry_dt", True) else 1
    for attempt in range(max_tries):
        cmd = [BIN] + args
        t0 = time.time()
        with open(log_path, "w") as lf:
            proc = subprocess.run(cmd, env=BASE_ENV, stdout=lf, stderr=subprocess.STDOUT)
        wall = time.time() - t0
        if proc.returncode == 0:
            return {"name": name, "status": "ok", "rc": 0, "wall_s": round(wall, 1), "attempt": attempt + 1}
        if proc.returncode == 2 and attempt + 1 < max_tries:
            # Halve --dt and retry
            idx = args.index("--dt") + 1
            old_dt = float(args[idx])
            args[idx] = f"{0.5 * old_dt:.6g}"
            # Also double --diag-every and --save-every to keep CSV size similar
            if "--diag-every" in args:
                di = args.index("--diag-every") + 1
                args[di] = str(2 * int(args[di]))
            continue
        return {"name": name, "status": "fail", "rc": proc.returncode, "wall_s": round(wall, 1), "attempt": attempt + 1}


def run_batch(jobs, max_workers=4, summary_path=None):
    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as ex:
        futs = {ex.submit(run_job, j): j["name"] for j in jobs}
        for fut in concurrent.futures.as_completed(futs):
            res = fut.result()
            results.append(res)
            print(f"[{res['status']:7s}] {res['name']:32s} rc={res['rc']} wall={res['wall_s']}s", flush=True)
    if summary_path:
        with open(summary_path, "w") as f:
            json.dump(results, f, indent=2)
    return results


if __name__ == "__main__":
    cfg_file = sys.argv[1]
    max_w = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    jobs = json.load(open(cfg_file))
    run_batch(jobs, max_workers=max_w, summary_path=cfg_file.replace(".json", "_summary.json"))

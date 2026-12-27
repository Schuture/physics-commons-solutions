#!/usr/bin/env python3
"""
run_sweep.py - Parallel (<=2 processes, 1 thread/process) dynamo.c job runner
with automatic CFL dt-reduction retry on blowup, 2-stage continuation support,
and clean JSON summary logging.
"""
import concurrent.futures
import json
import os
import subprocess
import sys
import time
import pandas as pd

DIR = os.path.dirname(os.path.abspath(__file__))
BIN = os.environ.get("DYNAMO_BIN", os.path.join(DIR, "dynamo"))
BASE_ENV = dict(os.environ)
BASE_ENV["OMP_NUM_THREADS"] = "1"
BASE_ENV["OPENBLAS_NUM_THREADS"] = "1"
BASE_ENV["MKL_NUM_THREADS"] = "1"
BASE_ENV["NUMBA_NUM_THREADS"] = "1"


def run_stage(args, log_path, retry_dt=True):
    cmd = [BIN] + list(args)
    max_tries = 3 if retry_dt else 1
    for attempt in range(max_tries):
        t0 = time.time()
        with open(log_path, "w") as lf:
            proc = subprocess.run(cmd, env=BASE_ENV, stdout=lf, stderr=subprocess.STDOUT)
        wall = time.time() - t0
        if proc.returncode == 0:
            return 0, wall, cmd, attempt + 1
        if "--out-csv" in cmd:
            oc = cmd[cmd.index("--out-csv") + 1]
            if os.path.exists(oc):
                os.remove(oc)
        if proc.returncode == 2 and attempt + 1 < max_tries:
            idx = cmd.index("--dt") + 1
            old_dt = float(cmd[idx])
            cmd[idx] = f"{0.6 * old_dt:.6g}"
            continue
        return proc.returncode, wall, cmd, attempt + 1
    return 1, 0.0, cmd, max_tries


def run_job(job):
    """job dict: {'name', 'args': [...] or 'stages': [...], 'out_csv', 'retry_dt': bool}"""
    name = job["name"]
    out_csv = job["out_csv"]
    log_path = out_csv.replace(".csv", ".log")
    if job.get("skip_if_exists") and os.path.exists(out_csv) and os.path.getsize(out_csv) > 500:
        return {"name": name, "status": "skipped", "rc": 0, "wall_s": 0.0}

    if "stages" not in job:
        rc, wall, final_cmd, att = run_stage(job["args"], log_path, job.get("retry_dt", True))
        return {"name": name, "status": "ok" if rc == 0 else "fail", "rc": rc,
                "wall_s": round(wall, 1), "attempt": att, "commands": [final_cmd]}

    s1, s2 = job["stages"]
    ckpt = out_csv.replace(".csv", "_stage1.bin")
    csv1 = out_csv.replace(".csv", "_s1.csv")
    csv2 = out_csv.replace(".csv", "_s2.csv")
    rc1, w1, c1, a1 = run_stage(s1["args"] + ["--save-file", ckpt, "--out-csv", csv1],
                                out_csv.replace(".csv", "_s1.log"), job.get("retry_dt", True))
    if rc1 != 0:
        return {"name": name, "status": "fail_s1", "rc": rc1, "wall_s": round(w1, 1), "commands": [c1]}
    rc2, w2, c2, a2 = run_stage(s2["args"] + ["--init", "restart", "--init-file", ckpt, "--out-csv", csv2],
                                out_csv.replace(".csv", "_s2.log"), job.get("retry_dt", True))
    if rc2 != 0:
        return {"name": name, "status": "fail_s2", "rc": rc2, "wall_s": round(w1 + w2, 1), "commands": [c1, c2]}
    df1 = pd.read_csv(csv1)
    df2 = pd.read_csv(csv2)
    t_split = float(df1["t"].iloc[-1])
    df2 = df2.iloc[1:].copy()
    df2["t"] = df2["t"] + t_split
    pd.concat([df1, df2], ignore_index=True).to_csv(out_csv, index=False, float_format="%.8g")
    for p in (ckpt, csv1, csv2):
        if os.path.exists(p):
            os.remove(p)
    return {"name": name, "status": "ok", "rc": 0, "wall_s": round(w1 + w2, 1),
            "attempt": (a1, a2), "commands": [c1, c2]}


def run_batch(jobs, max_workers=2, summary_path=None):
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
    max_w = int(sys.argv[2]) if len(sys.argv) > 2 else 2
    jobs = json.load(open(cfg_file))
    run_batch(jobs, max_workers=max_w, summary_path=cfg_file.replace(".json", "_summary.json"))

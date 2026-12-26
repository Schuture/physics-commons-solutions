#!/usr/bin/env python3
"""
Suite 1 remainder + exact linear stability (~4 min total on 2 cores).
Resumes cleanly from already-completed CSVs in .tmp/PC-002523/epm_suite/.
"""
import concurrent.futures, os, subprocess, time

ROOT = ""
BIN = f"{ROOT}/.tmp/PC-002523/epm_sim"
OUT = f"{ROOT}/.tmp/PC-002523/epm_suite"
os.makedirs(OUT, exist_ok=True)

ENV = os.environ.copy()
ENV.update({
    "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1", "NUMEXPR_NUM_THREADS": "1",
    "TMPDIR": f"{ROOT}/.tmp/PC-002523",
})

def run_job(args_tuple):
    tag, cmd = args_tuple
    out_path = ""
    for c in cmd:
        if c.startswith("--out="):
            out_path = c[6:]
    if out_path and os.path.exists(out_path) and os.path.getsize(out_path) > 200:
        return tag, 0.0
    t0 = time.time()
    p = subprocess.run(cmd, env=ENV, capture_output=True, text=True)
    dt = time.time() - t0
    if p.returncode != 0:
        print(f"FAIL {tag}: {p.stderr}", flush=True)
    return tag, dt

jobs = []

# Finish L=512 (lean seeds for fast runtime) & L=1024 (one size beyond L=512!)
for w0, gdot, dt, ns in [
    (0.05, 1e-3, 0.05, 4), (0.05, 3e-3, 0.05, 4), (0.05, 1e-2, 0.02, 4),
    (0.10, 1e-3, 0.05, 3), (0.16, 1e-2, 0.02, 3),
]:
    for mode in ["2D", "1D"]:
        fn = f"{OUT}/size_{mode}_L512_w{w0:.2f}_g{gdot:.0e}.csv"
        jobs.append((f"size_{mode}_L512_w{w0}_g{gdot:.0e}",
                     [BIN, f"--mode={mode}", "--L=512", f"--w0={w0}", f"--gdot={gdot}",
                      f"--dt={dt}", "--gmax=1.18", f"--nseeds={ns}", f"--out={fn}"]))

# L=1024 convergence check (one size beyond L=512!)
for w0, gdot, dt in [(0.05, 1e-3, 0.05), (0.05, 3e-3, 0.05), (0.05, 1e-2, 0.02)]:
    fn = f"{OUT}/size_2D_L1024_w{w0:.2f}_g{gdot:.0e}.csv"
    jobs.append((f"size_2D_L1024_w{w0}_g{gdot:.0e}",
                 [BIN, "--mode=2D", "--L=1024", f"--w0={w0}", f"--gdot={gdot}",
                  f"--dt={dt}", "--gmax=1.12", "--nseeds=2", f"--out={fn}"]))

# Time-step convergence table (dt in {0.05, 0.02, 0.01, 0.005}) at L=128
for w0, gdot in [(0.05, 1e-3), (0.05, 1e-2), (0.16, 3e-3)]:
    for dt in [0.05, 0.02, 0.01, 0.005]:
        fn = f"{OUT}/dtconv_2D_L128_w{w0:.2f}_g{gdot:.0e}_dt{dt}.csv"
        jobs.append((f"dtconv_w{w0}_g{gdot:.0e}_dt{dt}",
                     [BIN, "--mode=2D", "--L=128", f"--w0={w0}", f"--gdot={gdot}",
                      f"--dt={dt}", "--gmax=1.22", "--nseeds=8", f"--out={fn}"]))

# Robustness: 1D+noise and quenched threshold disorder (thresh=1)
for w0, gdot in [(0.05, 1e-3), (0.05, 1e-2), (0.16, 3e-3)]:
    dt = 0.05 if gdot <= 3e-3 else 0.02
    fn = f"{OUT}/rob_1Dnoise_L128_w{w0:.2f}_g{gdot:.0e}.csv"
    jobs.append((f"1Dnoise_w{w0}_g{gdot:.0e}",
                 [BIN, "--mode=1D", "--noise1d=1", "--L=128", f"--w0={w0}", f"--gdot={gdot}",
                  f"--dt={dt}", "--gmax=1.22", "--nseeds=10", f"--out={fn}"]))
    for mode in ["2D", "1D", "MF"]:
        fn2 = f"{OUT}/rob_thresh_{mode}_L128_w{w0:.2f}_g{gdot:.0e}.csv"
        jobs.append((f"thresh_{mode}_w{w0}_g{gdot:.0e}",
                     [BIN, f"--mode={mode}", "--thresh=1", "--L=128", f"--w0={w0}", f"--gdot={gdot}",
                      f"--dt={dt}", "--gmax=1.22", "--nseeds=10", f"--out={fn2}"]))

# Limiting case: Steady-state Herschel-Bulkley flow curve (L=128, w0=0.25, gmax=3.0)
for gdot, dt in [(3e-3, 0.05), (1e-2, 0.04), (3e-2, 0.02), (1e-1, 0.01), (3e-1, 0.01)]:
    fn = f"{OUT}/hb_2D_L128_g{gdot:.0e}.csv"
    jobs.append((f"hb_g{gdot:.0e}",
                 [BIN, "--mode=2D", "--L=128", "--w0=0.25", f"--gdot={gdot}",
                  f"--dt={dt}", "--gmax=3.0", "--nseeds=4", f"--out={fn}"]))

print(f"Running {len(jobs)} remaining EPM convergence/scaling/robustness jobs on 2 cores...", flush=True)
t0 = time.time()
done = 0
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
    for tag, dt in ex.map(run_job, jobs):
        done += 1
        if dt > 0.0:
            print(f"  [{done}/{len(jobs)}] {tag} ({dt:.1f}s) elapsed={time.time()-t0:.1f}s", flush=True)
print(f"REMAINING EPM DONE in {time.time()-t0:.1f}s!", flush=True)

#!/usr/bin/env python3
"""
Suite 1 driver (fast, resumable, time-budgeted ~5 min remaining on 2 cores):
Finishes w0=0.16, 0.25 master grid + L=64..1024 system-size scaling + dt convergence +
robustness (1D+noise, quenched threshold disorder) + steady-state HB benchmark.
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

# 1. Master (w0, gdot) 4-way causal ablation at L=128
#    w0=0.03, 0.05, 0.10 already done! Finish w0=0.16, 0.25 efficiently.
for w0 in [0.03, 0.05, 0.10, 0.16, 0.25]:
    glist = [1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1] if w0 <= 0.10 else [3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1]
    for gdot in glist:
        dt = 0.10 if (w0 >= 0.16 and gdot <= 3e-4) else (0.05 if gdot <= 3e-3 else (0.02 if gdot <= 3e-2 else 0.01))
        gmax = 1.25 if gdot <= 1e-2 else (1.40 if gdot <= 3e-2 else 1.75)
        nseeds = 8 if (w0 >= 0.16 and gdot <= 1e-3) else 12
        for mode in ["2D", "1D", "MF", "MF0"]:
            ns = 6 if (mode == "MF" and gdot <= 1e-3 and w0 >= 0.16) else nseeds
            fn = f"{OUT}/grid_{mode}_L128_w{w0:.2f}_g{gdot:.0e}.csv"
            traj = ""
            if w0 in (0.05, 0.16) and gdot in (1e-3, 1e-2, 1e-1):
                traj = f"{OUT}/traj_{mode}_L128_w{w0:.2f}_g{gdot:.0e}.csv"
            cmd = [BIN, f"--mode={mode}", "--L=128", f"--w0={w0}", f"--gdot={gdot}",
                   f"--dt={dt}", f"--gmax={gmax}", f"--nseeds={ns}", f"--out={fn}"]
            if traj:
                cmd.append(f"--traj={traj}")
            jobs.append((f"grid_{mode}_w{w0}_g{gdot:.0e}", cmd))

# 2. System-size scaling L in {64, 128, 256, 512, 1024}
for L, ns in [(64, 16), (128, 12), (256, 8), (512, 4)]:
    for w0, gdot, dt in [(0.05, 1e-3, 0.05), (0.05, 3e-3, 0.05), (0.05, 1e-2, 0.02),
                         (0.10, 1e-3, 0.05), (0.16, 3e-3, 0.05), (0.16, 1e-2, 0.02)]:
        for mode in ["2D", "1D"]:
            fn = f"{OUT}/size_{mode}_L{L}_w{w0:.2f}_g{gdot:.0e}.csv"
            cmd = [BIN, f"--mode={mode}", f"--L={L}", f"--w0={w0}", f"--gdot={gdot}",
                   f"--dt={dt}", "--gmax=1.22", f"--nseeds={ns}", f"--out={fn}"]
            jobs.append((f"size_{mode}_L{L}_w{w0}_g{gdot:.0e}", cmd))

# L=1024 convergence check (one size beyond L=512!)
for w0, gdot, dt in [(0.05, 1e-3, 0.05), (0.05, 1e-2, 0.02), (0.16, 1e-2, 0.02)]:
    fn = f"{OUT}/size_2D_L1024_w{w0:.2f}_g{gdot:.0e}.csv"
    cmd = [BIN, "--mode=2D", "--L=1024", f"--w0={w0}", f"--gdot={gdot}",
           f"--dt={dt}", "--gmax=1.15", "--nseeds=2", f"--out={fn}"]
    jobs.append((f"size_2D_L1024_w{w0}_g{gdot:.0e}", cmd))

# 3. Time-step convergence table (dt in {0.05, 0.02, 0.01, 0.005}) at L=128
for w0, gdot in [(0.05, 1e-3), (0.05, 1e-2), (0.16, 3e-3)]:
    for dt in [0.05, 0.02, 0.01, 0.005]:
        fn = f"{OUT}/dtconv_2D_L128_w{w0:.2f}_g{gdot:.0e}_dt{dt}.csv"
        cmd = [BIN, "--mode=2D", "--L=128", f"--w0={w0}", f"--gdot={gdot}",
               f"--dt={dt}", "--gmax=1.22", "--nseeds=8", f"--out={fn}"]
        jobs.append((f"dtconv_w{w0}_g{gdot:.0e}_dt{dt}", cmd))

# 4. Robustness checks: 1D+noise and quenched threshold disorder (thresh=1)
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

# 5. Limiting case: Steady-state Herschel-Bulkley flow curve (L=128, w0=0.25, gmax=3.0)
for gdot, dt in [(3e-3, 0.05), (1e-2, 0.04), (3e-2, 0.02), (1e-1, 0.01), (3e-1, 0.01)]:
    fn = f"{OUT}/hb_2D_L128_g{gdot:.0e}.csv"
    jobs.append((f"hb_g{gdot:.0e}",
                 [BIN, "--mode=2D", "--L=128", "--w0=0.25", f"--gdot={gdot}",
                  f"--dt={dt}", "--gmax=3.0", "--nseeds=4", f"--out={fn}"]))

print(f"Resuming {len(jobs)} total EPM jobs on 2 CPU cores...", flush=True)
t_all = time.time()
done = 0
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
    for tag, dt in ex.map(run_job, jobs):
        done += 1
        if dt > 0.0 and (done % 15 == 0 or done == len(jobs)):
            print(f"  [{done}/{len(jobs)}] elapsed={time.time()-t_all:.1f}s (last: {tag} {dt:.1f}s)", flush=True)
print(f"ALL EPM JOBS DONE in {time.time()-t_all:.1f}s!", flush=True)

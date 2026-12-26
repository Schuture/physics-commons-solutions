#!/usr/bin/env python3
"""
Suite 2 driver (lean & converged: ~10-12 min total on 2 cores):
2D swap-annealed polydisperse glass MD cross-validation (Berthier-Ozawa-Singh model):
  - Reusable Swap-MC equilibrated library across N in {256, 512, 1024, 4096, 10000, 22500}
  - Preparation x rate grid at N=4096 (T_init in {0.04, 0.07, 0.10, 0.20}, gdot in {3e-4, 1e-3, 3e-3, 1e-2} + AQS)
  - Smooth Fourier-projected homogeneous baseline (hom=1) on identical configurations
  - System-size convergence up to N=22500 (one size beyond N=10000)
  - Integrator & dt convergence (RK2 dt=0.004 vs 0.002 vs RK4 dt=0.004)
  - Steady-state Herschel-Bulkley limiting-case benchmark
"""
import concurrent.futures, os, subprocess, time

ROOT = ""
BIN = f"{ROOT}/.tmp/PC-002523/md_glass2d"
OUT = f"{ROOT}/.tmp/PC-002523/md_suite"
CFG = f"{OUT}/cfgs"
os.makedirs(CFG, exist_ok=True)

ENV = os.environ.copy()
ENV.update({
    "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1", "NUMEXPR_NUM_THREADS": "1",
    "TMPDIR": f"{ROOT}/.tmp/PC-002523",
})

def run_job(args_tuple):
    tag, cmd = args_tuple
    t0 = time.time()
    p = subprocess.run(cmd, env=ENV, capture_output=True, text=True)
    dt = time.time() - t0
    if p.returncode != 0:
        print(f"FAIL {tag}: {p.stderr}", flush=True)
    return tag, dt, p.stdout.strip()

# Stage 1: Equilibrate reusable glass configs (~4 min on 2 cores)
eq_jobs = []
eq_specs = [
    (256,   [0.04, 0.20],             5, {0.04: 3000, 0.20: 1000}),
    (512,   [0.04, 0.20],             5, {0.04: 3000, 0.20: 1000}),
    (1024,  [0.04, 0.07, 0.10, 0.20], 5, {0.04: 3000, 0.07: 2000, 0.10: 1200, 0.20: 1000}),
    (4096,  [0.04, 0.07, 0.10, 0.20], 4, {0.04: 2500, 0.07: 1800, 0.10: 1200, 0.20: 800}),
    (10000, [0.04, 0.10, 0.20],       2, {0.04: 2200, 0.10: 1200, 0.20: 800}),
    (22500, [0.04, 0.20],             1, {0.04: 1800, 0.20: 800}),
]

for N, tlist, nseeds, swmap in eq_specs:
    for T in tlist:
        for s in range(1, nseeds + 1):
            cfile = f"{CFG}/glass_N{N}_T{T:.2f}_s{s}.bin"
            if not os.path.exists(cfile):
                cmd = [BIN, f"--N={N}", f"--Tinit={T}", f"--sweeps={swmap[T]}",
                       f"--seed={s}", "--eq_only=1", f"--save_cfg={cfile}"]
                eq_jobs.append((f"eq_N{N}_T{T:.2f}_s{s}", cmd))

print(f"Stage 1: Equilibrating {len(eq_jobs)} glass configs on 2 cores...", flush=True)
t0_all = time.time()
eq_logs = []
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
    for idx, (tag, dt, out) in enumerate(ex.map(run_job, eq_jobs), 1):
        eq_logs.append(out)
        if idx % 10 == 0 or idx == len(eq_jobs):
            print(f"  [eq {idx}/{len(eq_jobs)}] elapsed={time.time()-t0_all:.1f}s ({tag}: {dt:.1f}s)", flush=True)

with open(f"{OUT}/eq_log.txt", "w") as f:
    f.write("\n".join(eq_logs) + "\n")

# Stage 2: Startup shear runs (~6-7 min on 2 cores)
shear_jobs = []
def add_shear(tag, N, T, s, gdot, dt=0.004, gmax=0.18, hom=0, rk4=0, aqs=0, save_traj=False):
    cfile = f"{CFG}/glass_N{N}_T{T:.2f}_s{s}.bin"
    cmd = [BIN, f"--N={N}", f"--Tinit={T}", f"--gdot={gdot}", f"--dt={dt}", f"--gmax={gmax}",
           f"--seed={s}", f"--hom={hom}", f"--rk4={rk4}", f"--aqs={aqs}", f"--load_cfg={cfile}"]
    if save_traj:
        cmd.append(f"--traj={OUT}/traj_{tag}.csv")
    shear_jobs.append((tag, cmd))

# 2A. Primary (T_init, gdot) grid at N=4096 (L=64)
for T in [0.04, 0.07, 0.10, 0.20]:
    for gdot, nseeds in [(1e-2, 4), (3e-3, 4), (1e-3, 3)]:
        for s in range(1, nseeds + 1):
            add_shear(f"N4096_T{T:.2f}_g{gdot:.0e}_hom0_s{s}", 4096, T, s, gdot,
                      save_traj=(s == 1 and T in (0.04, 0.10, 0.20)))
    # Slow rate gdot=3e-4 at T=0.04, 0.10, 0.20 (1 seed each, gmax=0.15)
    if T in (0.04, 0.10, 0.20):
        add_shear(f"N4096_T{T:.2f}_g3e-04_hom0_s1", 4096, T, 1, 3e-4, gmax=0.15, save_traj=True)
    # Smooth Fourier homogeneous baseline (hom=1) at gdot=3e-3 (3 seeds) and 1e-3 (2 seeds)
    for gdot, nseeds in [(3e-3, 3), (1e-3, 2)]:
        for s in range(1, nseeds + 1):
            add_shear(f"N4096_T{T:.2f}_g{gdot:.0e}_hom1_s{s}", 4096, T, s, gdot, hom=1,
                      save_traj=(s == 1 and T in (0.04, 0.20)))
    # AQS limit at N=4096 (2 seeds each)
    for s in [1, 2]:
        add_shear(f"N4096_T{T:.2f}_AQS_s{s}", 4096, T, s, 0.0, aqs=1, gmax=0.15,
                  save_traj=(s == 1 and T in (0.04, 0.20)))

# 2B. Finite-size scaling & small-box homogeneous cross-check: N in {256, 512, 1024, 10000, 22500}
for N, nseeds in [(256, 5), (512, 5), (1024, 5)]:
    for T in [0.04, 0.20]:
        for gdot in [1e-2, 3e-3, 1e-3]:
            for s in range(1, nseeds + 1):
                add_shear(f"size_N{N}_T{T:.2f}_g{gdot:.0e}_s{s}", N, T, s, gdot)

# N=10000 (L=100)
for T in [0.04, 0.10, 0.20]:
    for gdot, ns in [(1e-2, 2), (3e-3, 2)]:
        for s in range(1, ns + 1):
            add_shear(f"size_N10000_T{T:.2f}_g{gdot:.0e}_s{s}", 10000, T, s, gdot,
                      save_traj=(s == 1 and T == 0.04 and gdot == 3e-3))
    if T in (0.04, 0.20):
        add_shear(f"size_N10000_T{T:.2f}_g1e-03_s1", 10000, T, 1, 1e-3, gmax=0.16, save_traj=(T == 0.04))
        add_shear(f"size_N10000_T{T:.2f}_g3e-03_hom1_s1", 10000, T, 1, 3e-3, hom=1)

# N=22500 (L=150 — one size beyond N=10000!)
for T in [0.04, 0.20]:
    for gdot in [1e-2, 3e-3]:
        add_shear(f"size_N22500_T{T:.2f}_g{gdot:.0e}_s1", 22500, T, 1, gdot,
                  save_traj=(T == 0.04 and gdot == 3e-3))

# 2C. Integrator & dt convergence check on N=4096, T=0.04, gdot=1e-3 (seed 1)
add_shear("dtconv_N4096_dt002_s1", 4096, 0.04, 1, 1e-3, dt=0.002, gmax=0.16)
add_shear("dtconv_N4096_rk4_s1", 4096, 0.04, 1, 1e-3, dt=0.004, rk4=1, gmax=0.16)

# 2D. Steady-state Herschel-Bulkley limiting-case check (N=1024, T=0.20, gmax=2.0)
for gdot in [1e-3, 3e-3, 1e-2, 3e-2]:
    for s in [1, 2]:
        add_shear(f"hb_N1024_g{gdot:.0e}_s{s}", 1024, 0.20, s, gdot, gmax=2.0, save_traj=(s == 1))

print(f"Stage 2: Running {len(shear_jobs)} MD shear jobs on 2 cores...", flush=True)
t0_sh = time.time()
summary_lines = []
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
    for idx, (tag, dt, out) in enumerate(ex.map(run_job, shear_jobs), 1):
        for line in out.splitlines():
            if line.startswith("MD_SUMMARY"):
                summary_lines.append(f"tag={tag} {line}")
        if idx % 15 == 0 or idx == len(shear_jobs):
            print(f"  [md {idx}/{len(shear_jobs)}] elapsed={time.time()-t0_sh:.1f}s ({tag}: {dt:.1f}s)", flush=True)

with open(f"{OUT}/md_all_summaries.txt", "w") as f:
    f.write("\n".join(summary_lines) + "\n")
print(f"ALL MD SUITE DONE in {time.time()-t0_all:.1f}s!", flush=True)

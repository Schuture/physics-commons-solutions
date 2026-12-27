#!/usr/bin/env python3
"""
Additional untried causal-isolation suite (2 CPU cores, ~8 min total):
  1. md_causal_seed.csv        : Zero-rigid-inclusion atomistic MD localized-vs-scattered embryo seeding
                                 (16 d x 3 d rejuvenated strip vs matched-count scattered rejuvenation +
                                 FIRE quench, N=4096, n=4 seeds, T_init=0.04 at gdot=1e-3, 3e-3 and
                                 T_init=0.20 at gdot=3e-3).
  2. epm_causal_arrest_rob.csv : EPM causal-arrest robustness to patch radius (R_pad=3, 5 vs 8 at L=256),
                                 uncorrelated quenched threshold disorder (thresh=1, sigma(0)=0), and
                                 ultra-brittle w0=0.03 at L=512.
"""
import concurrent.futures, os, subprocess, sys, time
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SUB_DIR = os.path.dirname(HERE)
DATA_DIR = os.path.join(SUB_DIR, "data")
TMP_DIR = os.path.abspath(os.path.join(SUB_DIR, "..", ".tmp", "rev2"))
os.makedirs(DATA_DIR, exist_ok=True)
os.makedirs(TMP_DIR, exist_ok=True)

ENV = os.environ.copy()
ENV.update({
    "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1", "NUMEXPR_NUM_THREADS": "1",
    "TMPDIR": TMP_DIR,
})

def compile_bin(src, dst):
    subprocess.run(["g++", "-O3", "-march=native", "-std=c++17", src, "-o", dst, "-lm"], check=True)

BIN_MD = os.path.join(TMP_DIR, "md_glass2d")
BIN_MD_S = os.path.join(TMP_DIR, "md_seed_test")
BIN_EPM_C = os.path.join(TMP_DIR, "epm_causal_test")

compile_bin(os.path.join(HERE, "md_glass2d.cpp"), BIN_MD)
compile_bin(os.path.join(HERE, "md_seed_test.cpp"), BIN_MD_S)
compile_bin(os.path.join(HERE, "epm_causal_test.cpp"), BIN_EPM_C)

def run_job(item):
    tag, cmd = item
    t0 = time.time()
    p = subprocess.run(cmd, env=ENV, capture_output=True, text=True)
    dt = time.time() - t0
    if p.returncode != 0:
        print(f"FAIL {tag}: {p.stderr[:300]}", flush=True)
    return tag, dt, p.returncode, p.stdout.strip()

t_start = time.time()

# 1. Equilibrate 4 seeds each for T=0.04 and T=0.20 at N=4096
cfg_dir = os.path.join(TMP_DIR, "cfgs")
os.makedirs(cfg_dir, exist_ok=True)
eq_jobs = []
for T, sw in [(0.04, 2500), (0.20, 800)]:
    for s in [1, 2, 3, 4]:
        cf = os.path.join(cfg_dir, f"glass_N4096_T{T:.2f}_s{s}.bin")
        if not os.path.exists(cf):
            eq_jobs.append((f"eq_T{T:.2f}_s{s}", [
                BIN_MD, "--N=4096", f"--Tinit={T}", f"--sweeps={sw}",
                f"--seed={s}", "--eq_only=1", f"--save_cfg={cf}"
            ]))
print(f"=== 1. Equilibrating {len(eq_jobs)} N=4096 configs on 2 cores ===", flush=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
    for tag, dt_s, rc, _ in ex.map(run_job, eq_jobs):
        print(f"  {tag} ({dt_s:.1f}s rc={rc})", flush=True)

# 2. Run MD localized-vs-scattered embryo seeding (zero rigid-inclusion artifact!)
md_jobs = []
md_files = []
for T, glist in [(0.04, [3e-3, 1e-3]), (0.20, [3e-3])]:
    for gdot in glist:
        for s in [1, 2, 3, 4]:
            cf = os.path.join(cfg_dir, f"glass_N4096_T{T:.2f}_s{s}.bin")
            of = os.path.join(TMP_DIR, f"md_seed_T{T:.2f}_g{gdot:.0e}_s{s}.csv")
            md_files.append(of)
            if not (os.path.exists(of) and os.path.getsize(of) > 100):
                md_jobs.append((f"md_seed_T{T:.2f}_g{gdot:.0e}_s{s}", [
                    BIN_MD_S, "--N=4096", f"--Tinit={T}", f"--gdot={gdot}",
                    "--dt=0.004", "--gmax=0.165", f"--seed={s}", "--wx=16", "--wy=3",
                    f"--load_cfg={cf}", f"--out={of}"
                ]))
print(f"\n=== 2. Running {len(md_jobs)} MD seeding jobs on 2 cores ===", flush=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
    for tag, dt_s, rc, out in ex.map(run_job, md_jobs):
        print(f"  {tag} ({dt_s:.1f}s rc={rc}) | {out}", flush=True)

dfs = [pd.read_csv(f) for f in md_files if os.path.exists(f) and os.path.getsize(f) > 100]
if dfs:
    df_ms = pd.concat(dfs, ignore_index=True).sort_values(["Tinit", "gdot", "seed"])
    df_ms.to_csv(os.path.join(DATA_DIR, "md_causal_seed.csv"), index=False)
    print(f"Saved md_causal_seed.csv ({len(df_ms)} rows) at t={time.time()-t_start:.1f}s!", flush=True)

# 3. EPM causal-arrest robustness: R_pad=3, R_pad=5, thresh=1 (quenched thresholds) at L=256, plus w0=0.03 L=512
epm_specs = [
    # (label, L, w0, gdot, nseeds, seed0, Rpad, thresh)
    ("w005_L256_R3_p0",     256, 0.05, 1e-3, 3, 1, 3, 0),
    ("w005_L256_R3_p1",     256, 0.05, 1e-3, 3, 4, 3, 0),
    ("w005_L256_R5_p0",     256, 0.05, 1e-3, 3, 1, 5, 0),
    ("w005_L256_R5_p1",     256, 0.05, 1e-3, 3, 4, 5, 0),
    ("w005_L256_thresh_p0", 256, 0.05, 1e-3, 3, 1, 8, 1),
    ("w005_L256_thresh_p1", 256, 0.05, 1e-3, 3, 4, 8, 1),
    ("w003_L512_R8_s1",     512, 0.03, 1e-3, 1, 1, 8, 0),
    ("w003_L512_R8_s2",     512, 0.03, 1e-3, 1, 2, 8, 0),
]
epm_jobs = []
epm_files = []
for lbl, L, w0, gdot, ns, s0, rpad, th in epm_specs:
    reg = lbl.rsplit("_", 1)[0]
    of = os.path.join(TMP_DIR, f"arr_rob_{lbl}.csv")
    epm_files.append((reg, th, of))
    epm_jobs.append((lbl, [
        BIN_EPM_C, "--test=arrest", f"--L={L}", f"--w0={w0}", f"--gdot={gdot}",
        "--dt=0.05", "--gmax=1.15", f"--nseeds={ns}", f"--seed0={s0}",
        f"--Rpad={rpad}", f"--thresh={th}", f"--out={of}"
    ]))
print(f"\n=== 3. Running {len(epm_jobs)} EPM arrest robustness jobs on 2 cores ===", flush=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
    for tag, dt_s, rc, _ in ex.map(run_job, epm_jobs):
        print(f"  {tag} ({dt_s:.1f}s rc={rc})", flush=True)

dfs = []
for reg, th, of in epm_files:
    if os.path.exists(of) and os.path.getsize(of) > 100:
        d = pd.read_csv(of)
        d.insert(0, "thresh", th)
        d.insert(0, "regime", reg)
        dfs.append(d)
if dfs:
    df_rob = pd.concat(dfs, ignore_index=True).sort_values(["regime", "seed"])
    df_rob.to_csv(os.path.join(DATA_DIR, "epm_causal_arrest_robust.csv"), index=False)
    print(f"Saved epm_causal_arrest_robust.csv ({len(df_rob)} rows) at t={time.time()-t_start:.1f}s!", flush=True)

print(f"\nEXTRA CAUSAL SUITE COMPLETE in {time.time()-t_start:.1f}s!", flush=True)

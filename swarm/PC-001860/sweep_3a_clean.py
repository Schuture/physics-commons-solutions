#!/usr/bin/env python3
"""
Clean Pillar 3a sweep (Core 2): Renewed-disorder 2D (L=32..512) & 3D (L=16..64) instantaneous EPM
with exact model-matched asynchronous QS Sigma_y^async(eta, L), synchronous QS Sigma_y^sync(L),
bit-for-bit identical simultaneous sparse/FFT updates, well-equilibrated strain_eq >= 3.0, and dt convergence!
"""
import subprocess, os, json, time

HERE = os.path.dirname(os.path.abspath(__file__))
BIN  = os.path.join(os.environ.get("BIN_DIR", os.path.join(HERE, "bin")), "epm_dis")
OUT  = os.path.join(HERE, "data", "epm_dis_2d3d_results.json")
ENV  = os.environ.copy()
ENV.update({
    "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1", "NUMEXPR_NUM_THREADS": "1",
})

def run_cmd(args):
    t0 = time.time()
    p = subprocess.run(args, env=ENV, capture_output=True, text=True, check=True)
    dt = time.time() - t0
    line = p.stdout.strip().splitlines()[-1]
    print(f"[{dt:5.1f}s] {line}", flush=True)
    d = {"raw": line}
    for tok in line.split():
        if "=" in tok:
            k, v = tok.split("=", 1)
            try:
                d[k] = float(v)
                if d[k].is_integer() and "." not in v and "e" not in v.lower():
                    d[k] = int(v)
            except ValueError:
                d[k] = v
    return d

res = {
    "qs2d_sync": [], "qs2d_async": [], "flow2d": [], "dt2d": [],
    "qs3d_sync": [], "qs3d_async": [], "flow3d": [], "dt3d": []
}

def save():
    with open(OUT, "w") as f:
        json.dump(res, f, indent=2)

# 1. 2D QS (sync vs async across eta in {0, 0.25, 0.5, 1.0} and L in {32, 64, 128, 256})
for L in [32, 64, 128, 256]:
    sms = 12.0 if L <= 128 else 6.0
    seeds = [41, 42] if L <= 128 else [41]
    for sd in seeds:
        res["qs2d_sync"].append(run_cmd([BIN, "qs2d_sync", str(L), "3.0", str(sms), str(sd)]))
    for eta in [0.0, 0.25, 0.5, 1.0]:
        for sd in ([41, 42] if L <= 64 else [41]):
            res["qs2d_async"].append(run_cmd([BIN, "qs2d_async", str(L), str(eta), "3.0", str(sms), str(sd)]))
save()

# 2. 2D Flow curves (L=32, 64, 128, 256 + L=512 verification beyond fit range!)
for eta in [0.0, 0.25, 0.5, 1.0]:
    for L in [32, 64, 128, 256]:
        gdots = [3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1]
        for gd in gdots:
            seq = 3.0
            sms = 8.0 if L <= 128 else (4.0 if gd <= 1e-3 else 6.0)
            res["flow2d"].append(run_cmd([BIN, "epm2d_dis", str(L), str(eta), str(gd), "0.1", str(seq), str(sms), "42"]))
save()

# 2D L=512 check (well-equilibrated strain_eq=3.0!) for eta=0.0, 0.25, 0.5, 1.0
for eta in [0.0, 0.25, 0.5, 1.0]:
    for gd in [3e-3, 1e-2, 3e-2]:
        res["flow2d"].append(run_cmd([BIN, "epm2d_dis", "512", str(eta), str(gd), "0.1", "3.0", "4.0", "42"]))
# 2D dt-halving convergence at L=128
for eta in [0.0, 0.5]:
    for dt in [0.2, 0.1, 0.05, 0.025]:
        res["dt2d"].append(run_cmd([BIN, "epm2d_dis", "128", str(eta), "3e-3", str(dt), "3.0", "8.0", "42"]))
save()

# 3. 3D QS (sync vs async across eta in {0, 0.25, 0.5, 1.0} and L in {16, 32, 48})
for L in [16, 32]:
    sms = 8.0 if L == 16 else 4.0
    seeds = [41, 42] if L == 16 else [41]
    for sd in seeds:
        res["qs3d_sync"].append(run_cmd([BIN, "qs3d_sync", str(L), "3.0", str(sms), str(sd)]))
    for eta in [0.0, 0.25, 0.5, 1.0]:
        for sd in seeds:
            res["qs3d_async"].append(run_cmd([BIN, "qs3d_async", str(L), str(eta), "3.0", str(sms), str(sd)]))
res["qs3d_sync"].append(run_cmd([BIN, "qs3d_sync", "48", "3.0", "2.5", "41"]))
for eta in [0.0, 0.5, 1.0]:
    res["qs3d_async"].append(run_cmd([BIN, "qs3d_async", "48", str(eta), "3.0", "2.5", "41"]))
save()

# 4. 3D Flow curves (L=16, 32 + expanded L=64 check across all four eta and 5 rates!)
for eta in [0.0, 0.25, 0.5, 1.0]:
    for L in [16, 32]:
        for gd in [3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1]:
            sms = 7.0 if L == 16 else (4.0 if gd <= 1e-3 else 5.0)
            res["flow3d"].append(run_cmd([BIN, "epm3d_dis", str(L), str(eta), str(gd), "0.1", "3.0", str(sms), "42"]))
save()

# 3D L=64 check (well-equilibrated strain_eq=3.0!) across eta in {0, 0.25, 0.5, 1.0} and gdot in {1e-3..1e-1}
for eta in [0.0, 0.25, 0.5, 1.0]:
    for gd in [1e-3, 3e-3, 1e-2, 3e-2, 1e-1]:
        sms = 2.5 if gd <= 1e-3 else 3.0
        res["flow3d"].append(run_cmd([BIN, "epm3d_dis", "64", str(eta), str(gd), "0.1", "3.0", str(sms), "42"]))
# Second-seed check at L=64, eta=0.0
res["flow3d_L64_seed43"] = []
for gd in [3e-3, 1e-2, 3e-2]:
    res["flow3d_L64_seed43"].append(run_cmd([BIN, "epm3d_dis", "64", "0.0", str(gd), "0.1", "3.0", "3.0", "43"]))
# 3D dt-halving convergence at L=32
for eta in [0.0, 0.5]:
    for dt in [0.2, 0.1, 0.05]:
        res["dt3d"].append(run_cmd([BIN, "epm3d_dis", "32", str(eta), "1e-2", str(dt), "3.0", "6.0", "42"]))
save()
print("DONE sweep_3a_clean!", flush=True)

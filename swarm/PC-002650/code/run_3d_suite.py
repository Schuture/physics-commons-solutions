#!/usr/bin/env python3
"""PC-002650: Exploratory 3D free-orientation compressible Hall-MHD suite."""
import json, math, os, subprocess, time
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from analyze_3d import analyze_slice

BIN = sys.argv[1] if len(sys.argv) > 1 else "./hall_mhd_3d"
OUT_DIR = sys.argv[2] if len(sys.argv) > 2 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data")
ENV = dict(os.environ, OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
           NUMEXPR_NUM_THREADS="1", OMP_NUM_THREADS=os.environ.get("OMP_NUM_THREADS", "2"))

# All runs: strictly SO(2)-invariant converging uz pinch at (Lx/2, Ly/2, 0), ZERO imposed X-line angle!
# alpha0 = 0 => B1 along +x (0 deg), B2 along +theta deg; alpha = measured_deg - alpha0.
RUNS = [
    # (tag, nx, ny, nz, Lx, Ly, Lz, b, r, th, beta1, alpha0, eta, rus, drho, t_end)
    ("E2_3d",       48, 48, 36, 24, 24, 12, 2.0,       4.0,     90.0,     4.0,  0.0, 0.002, 0.08, 0.001, 35.0),
    ("E2_3d_rot22", 48, 48, 36, 24, 24, 12, 2.0,       4.0,     90.0,     4.0, 22.5, 0.002, 0.08, 0.001, 35.0),
    ("E3_3d",       48, 48, 36, 24, 24, 12, 3.0,       4.0,     90.0,    10.0,  0.0, 0.002, 0.08, 0.001, 35.0),
    ("E4_3d",       48, 48, 36, 24, 24, 12, 2.0,       1.0,     90.0,     4.0,  0.0, 0.004, 0.12, 0.002, 28.0),
    ("L18_3d",      48, 48, 36, 24, 24, 12, 1.6124515, 1.0/3.0, 82.87498, 2.4,  0.0, 0.006, 0.12, 0.002, 26.0),
    ("E2_3d_64x48", 64, 64, 48, 24, 24, 12, 2.0,       4.0,     90.0,     4.0,  0.0, 0.002, 0.08, 0.001, 30.0),
]

def wrap_alpha(ang_deg, alpha0):
    if ang_deg is None: return None
    a = (ang_deg - alpha0) % 180.0
    return round(a, 2)

results = {}
for tag, nx, ny, nz, Lx, Ly, Lz, b, r, th, beta1, alpha0, eta, rus, drho, tend in RUNS:
    out = os.path.join(OUT_DIR, f"r3d_{tag}")
    cmd = [
        BIN, "--test=run", f"--nx={nx}", f"--ny={ny}", f"--nz={nz}",
        f"--Lx={Lx}", f"--Ly={Ly}", f"--Lz={Lz}",
        f"--b={b}", f"--r={r}", f"--theta={th}", f"--beta1={beta1}",
        "--delta=0.5", f"--alpha0={alpha0}",
        "--di=1.0", f"--eta={eta}", f"--nu={eta}", f"--Drho={drho}", f"--rusanov={rus}",
        "--pert_uz=0.6", "--pert_wxy=2.5", "--pert_wz=2.0", "--pert_z0=0.0",
        f"--t_end={tend}", "--diag_every=25", f"--out={out}",
    ]
    print(f"\n=== RUN {tag} ({nx}x{ny}x{nz}, b={b:.2f}, r={r:.2f}, th={th:.1f}, a0={alpha0}, eta={eta}, tend={tend}) ===", flush=True)
    t0 = time.time()
    proc = subprocess.run(cmd, env=ENV, capture_output=True, text=True)
    wall = time.time() - t0
    if proc.returncode != 0:
        print(f"  FAIL ({wall:.1f}s): {proc.stderr[-250:]}", flush=True)
        results[tag] = {"ok": False, "wall": round(wall, 1), "err": proc.stderr[-250:]}
        continue
    last_line = [ln for ln in proc.stdout.splitlines() if ln.startswith("DONE")][-1]
    print(f"  {last_line}  WALL={wall:.1f}s", flush=True)
    mid = analyze_slice(out + "_mid_slice.csv", th, Lx, Ly, r_max=9.0) if os.path.exists(out + "_mid_slice.csv") else None
    end = analyze_slice(out + "_slice.csv", th, Lx, Ly, r_max=9.0)
    # Subtract alpha0 so alpha is measured from B1
    for lbl, sl in [("MID", mid), ("END", end)]:
        if sl is None: continue
        dJ2 = wrap_alpha(sl["dJ2_t25"][0], alpha0)
        dJ4 = wrap_alpha(sl["dJ4_t25"][0], alpha0)
        dEp = wrap_alpha(sl["dEpar_t25"][0], alpha0)
        dBz = wrap_alpha(sl["Bz_struct"][0], alpha0)
        print(f"  {lbl}: alpha(dJ2={dJ2} an={sl['dJ2_t25'][1]}, dJ4={dJ4} an={sl['dJ4_t25'][1]}, "
              f"dEpar={dEp} an={sl['dEpar_t25'][1]}, Bz_st={dBz} an={sl['Bz_struct'][1]}) Bz_max={sl['Bz_max']} dJ2_max={sl['dJ2_max']}", flush=True)
    results[tag] = {
        "ok": True, "wall": round(wall, 1), "done_line": last_line,
        "params": {"nx": nx, "ny": ny, "nz": nz, "Lx": Lx, "Ly": Ly, "Lz": Lz,
                   "b": b, "r": r, "theta": th, "beta1": beta1, "alpha0": alpha0, "eta": eta, "rus": rus, "t_end": tend},
        "mid": mid, "end": end,
    }
    os.makedirs(OUT_DIR, exist_ok=True)
    with open(os.path.join(OUT_DIR, "runs_3d.json"), "w") as f:
        json.dump(results, f, indent=2)

print(f"\nALL 3D DONE -> {os.path.join(OUT_DIR, 'runs_3d.json')}")

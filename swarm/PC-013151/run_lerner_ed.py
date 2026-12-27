#!/usr/bin/env python3
"""Run the independent finite-step Lerner event-driven integrator (lerner_ed.cpp)
across multiple fractional growth caps tint (dt/D <= tint) on matched Poisson seeds
and verify every endpoint with HiGHS LP jamming & rattler analysis.
"""
import argparse, csv, os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)
from verify_and_slp import load_config, verify_packing

TMP_BASE = os.environ.get("TMPDIR") or os.path.abspath(".tmp")
LERNER_BIN = os.environ.get("LERNER_BIN", os.path.join(TMP_BASE, "bin", "lerner_ed"))
CFG_DIR = os.path.join(TMP_BASE, "cfgs")
os.makedirs(CFG_DIR, exist_ok=True)
ENV = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
           MKL_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1", TMPDIR=TMP_BASE)

FIELDS = ["proto", "param", "N", "seed", "phi", "phi_nr", "N_nr", "f_rat",
          "Z_nr", "Z_iso", "dZ", "lp_alpha", "jammed_lp", "Q6", "q6_loc",
          "solver_jammed", "dRdt", "events", "cols", "brks", "wall",
          "n_hops", "hop_sizes"]

def run_one(args):
    N, s, tint = args
    param = f"tint={tint:.0e}"
    cfg_f = os.path.join(CFG_DIR, f"lerner_N{N}_s{s}_{param}.txt")
    cmd = [LERNER_BIN, "--N", str(N), "--seed", str(s), "--tint", str(tint),
           "--eps-act", "1e-10", "--eps-jam", "1e-9", "--out", cfg_f]
    t0 = time.time()
    try:
        out = subprocess.check_output(cmd, env=ENV, text=True, stderr=subprocess.STDOUT, timeout=180)
    except subprocess.TimeoutExpired:
        if os.path.exists(cfg_f): os.remove(cfg_f)
        print(f"LERNER TIMEOUT N={N} {param} s={s}", flush=True)
        return None
    wall = time.time() - t0
    kv = None
    for line in out.splitlines():
        if line.startswith("RESULT "):
            kv = dict(tok.split("=", 1) for tok in line.split()[1:])
    if kv is None or not os.path.exists(cfg_f):
        return None
    pos, R, dim, nf = load_config(cfg_f)
    ver = verify_packing(pos, R_reported=R, dim=dim, nfixed=nf, contact_tol=1e-6, quiet=True)
    os.remove(cfg_f)
    return {
        "proto": "lerner_ed", "param": param, "N": N, "seed": s,
        "phi": f"{ver['phi']:.10f}", "phi_nr": f"{ver['phi_nr']:.10f}",
        "N_nr": ver["N_nr"], "f_rat": f"{ver['f_rat']:.6f}",
        "Z_nr": f"{ver['Z_nr']:.6f}", "Z_iso": f"{ver['Z_iso']:.6f}", "dZ": f"{ver['dZ']:+.6f}",
        "lp_alpha": f"{ver['lp_alpha']:.3e}", "jammed_lp": int(ver["jammed_lp"]),
        "Q6": f"{ver['Q6']:.6f}", "q6_loc": f"{ver['q6_loc']:.6f}",
        "solver_jammed": kv.get("jammed", ""), "dRdt": kv.get("dRdt", ""),
        "events": kv.get("steps", ""), "cols": kv.get("cols", ""), "brks": "",
        "wall": f"{wall:.3f}", "n_hops": "", "hop_sizes": ""
    }

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=str, default=os.path.join(SCRIPT_DIR, "data", "sh_lerner.csv"))
    ap.add_argument("--workers", type=int, default=1)
    args = ap.parse_args()

    jobs = []
    # N=16 (20 seeds) across tint = 1e-2, 1e-3, 1e-4
    for tint in [1e-2, 1e-3, 1e-4]:
        for s in range(1, 21):
            jobs.append((16, s, tint))
    # N=32 (15 matched seeds) across tint = 1e-2, 1e-3, 1e-4
    for tint in [1e-2, 1e-3, 1e-4]:
        for s in range(1, 16):
            jobs.append((32, s, tint))

    rows = []
    with ThreadPoolExecutor(max_workers=args.workers) as ex:
        for r in ex.map(run_one, jobs):
            if r is None:
                continue
            rows.append(r)
            if int(r["seed"]) in (1, 10, 20, 25):
                print(f"LERNER N={r['N']} {r['param']} s={r['seed']}: phi={r['phi']} jam={r['jammed_lp']} steps={r['events']} t={r['wall']}s", flush=True)

    with open(args.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS)
        w.writeheader()
        w.writerows(rows)
    print(f"Wrote {len(rows)} rows to {args.out}")

if __name__ == "__main__":
    main()

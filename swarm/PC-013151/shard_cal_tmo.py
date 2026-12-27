#!/usr/bin/env python3
"""Per-seed timeout-guarded CALiPPSO/SLP runner (prevents degenerate HiGHS hangs)."""
import argparse, csv, json, os, subprocess, sys, time

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
TMP_BASE = os.environ.get("TMPDIR") or os.path.abspath(".tmp")
ENV = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
           MKL_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1", TMPDIR=TMP_BASE)
FIELDS = ["proto", "param", "N", "seed", "phi", "phi_nr", "N_nr", "f_rat",
          "Z_nr", "Z_iso", "dZ", "lp_alpha", "jammed_lp", "Q6", "q6_loc",
          "solver_jammed", "dRdt", "events", "cols", "brks", "wall",
          "n_hops", "hop_sizes"]

WORKER = f"""
import json, os, sys
sys.path.insert(0, {SCRIPT_DIR!r})
from verify_and_slp import u01_rng, run_slp
N, s, rcut, smax, max_it = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), sys.argv[4], int(sys.argv[5])
sm = None if smax == "None" else float(smax)
p0 = u01_rng(s, N, 3)
_, ver = run_slp(p0, dim=3, s_max=sm, rcut_fac=rcut, max_iter=max_it)
print("JSON:" + json.dumps({{k: (int(v) if isinstance(v, bool) else v) for k, v in ver.items()}}))
"""

def append_row(path, row):
    exists = os.path.exists(path)
    with open(path, "a", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS)
        if not exists:
            w.writeheader()
        w.writerow({k: row.get(k, "") for k in FIELDS})

def existing(path):
    s = set()
    if not os.path.exists(path):
        return s
    with open(path) as f:
        for r in csv.DictReader(f):
            s.add((r["proto"], r["param"], int(r["N"]), int(r["seed"])))
    return s

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--N", type=int, required=True)
    ap.add_argument("--s1", type=int, required=True)
    ap.add_argument("--s2", type=int, required=True)
    ap.add_argument("--rcut", type=float, default=1.7)
    ap.add_argument("--smax", type=str, default="None")
    ap.add_argument("--max-it", type=int, default=600)
    ap.add_argument("--tmo", type=int, default=180)
    ap.add_argument("--csv", type=str, required=True)
    ap.add_argument("--tag", type=str, default="cal")
    args = ap.parse_args()

    proto = "calippso" if args.smax == "None" else "slp"
    param = f"smax=None_r{args.rcut}" if args.smax == "None" else f"smax={args.smax}"
    done = existing(args.csv)
    for s in range(args.s1, args.s2 + 1):
        if (proto, param, args.N, s) in done:
            continue
        t0 = time.time()
        try:
            out = subprocess.check_output(
                [sys.executable, "-c", WORKER, str(args.N), str(s), str(args.rcut), args.smax, str(args.max_it)],
                env=ENV, text=True, stderr=subprocess.STDOUT, timeout=args.tmo
            )
        except subprocess.TimeoutExpired:
            print(f"[{args.tag}] TIMEOUT {proto}({param}) N={args.N} s={s} ({args.tmo}s)", flush=True)
            continue
        except subprocess.CalledProcessError as e:
            print(f"[{args.tag}] ERR {proto}({param}) N={args.N} s={s}: {e.output[-150:]}", flush=True)
            continue
        jline = [l for l in out.splitlines() if l.startswith("JSON:")]
        if not jline:
            print(f"[{args.tag}] NOJSON N={args.N} s={s}", flush=True)
            continue
        ver = json.loads(jline[-1][5:])
        wall = time.time() - t0
        row = {
            "proto": proto, "param": param, "N": args.N, "seed": s,
            "phi": f"{ver['phi']:.10f}", "phi_nr": f"{ver['phi_nr']:.10f}",
            "N_nr": ver["N_nr"], "f_rat": f"{ver['f_rat']:.6f}",
            "Z_nr": f"{ver['Z_nr']:.6f}", "Z_iso": f"{ver['Z_iso']:.6f}", "dZ": f"{ver['dZ']:+.6f}",
            "lp_alpha": f"{ver['lp_alpha']:.3e}", "jammed_lp": int(ver["jammed_lp"]),
            "Q6": f"{ver['Q6']:.6f}", "q6_loc": f"{ver['q6_loc']:.6f}",
            "solver_jammed": int(ver["jammed_lp"]), "dRdt": "",
            "events": ver["iters"], "cols": "", "brks": "", "wall": f"{wall:.3f}"
        }
        append_row(args.csv, row)
        print(f"[{args.tag}] {proto}({param}) N={args.N} s={s}: phi={row['phi']} rat={row['f_rat']} dZ={row['dZ']} Q6={row['Q6']} jam={row['jammed_lp']} t={wall:.1f}s", flush=True)

if __name__ == "__main__":
    main()

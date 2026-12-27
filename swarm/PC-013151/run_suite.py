#!/usr/bin/env python3
"""Reproducible experiment driver for PC-013151:
  1. Convergence tests for VA-max (hmax, eps_act, ed_tint) at N=32 and N=64.
  2. Finite-size scaling of VA-max across N=16, 32, 64, 128 (+ N=256 if feasible).
  3. Matched-seed comparison against:
     - CALiPPSO (fixed-box, Artiaco et al. 2022 Eq. 2, s_max=None)
     - Trust-region SLP (Torquato-Jiao style, l_inf s_max=0.05, 0.01, 0.002)
     - EP crunching (Charbonneau-Morse 2021/2023 log-potential + FIRE)
     - Harmonic overlap-removal crunching (FIRE delta=1e-2, 1e-3, 1e-4, and SD)
     - Fast Lubachevsky-Stillinger (LS) compression (gauss gamma=0.1, 1, 10, 100; zero gamma=1, 10)
     - Lerner et al. finite-step ED (ed_tint=1e-3, 1e-4)
  4. Extended large-N scaling (N=256, 512) for CALiPPSO, EP, Harm, and LS.
  5. Every VA-max, CALiPPSO, SLP, EP, Harm, LS configuration verified independently
     by HiGHS LP jamming certificate + exact rattler removal + Z_nr + Q6.

Strictly single-threaded (OMP/OPENBLAS/MKL = 1). Saves incremental CSVs to data/.
"""
import argparse, csv, math, os, subprocess, tempfile, time
import numpy as np
from verify_and_slp import u01_rng, load_config, verify_packing, run_slp

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
TMP_BASE = os.environ.get("TMPDIR") or os.path.abspath(".tmp")
VA_BIN = os.environ.get("VA_BIN", os.path.join(TMP_BASE, "bin", "va_max"))
OP_BIN = os.environ.get("OP_BIN", os.path.join(TMP_BASE, "bin", "other_protocols"))
CFG_DIR = os.path.join(TMP_BASE, "cfgs")
ENV = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
           MKL_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1", TMPDIR=TMP_BASE)

OUT_DIR = os.path.join(SCRIPT_DIR, "data")
os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(CFG_DIR, exist_ok=True)

FIELDS = ["proto", "param", "N", "seed", "phi", "phi_nr", "N_nr", "f_rat",
          "Z_nr", "Z_iso", "dZ", "lp_alpha", "jammed_lp", "Q6", "q6_loc",
          "solver_jammed", "dRdt", "events", "cols", "brks", "wall",
          "n_hops", "hop_sizes"]

def run_cmd_kv(cmd):
    t0 = time.time()
    out = subprocess.check_output(cmd, env=ENV, text=True, stderr=subprocess.STDOUT)
    wall = time.time() - t0
    for line in out.splitlines():
        if line.startswith("RESULT "):
            kv = dict(tok.split("=", 1) for tok in line.split()[1:])
            kv["_wall"] = str(wall)
            return kv
    raise RuntimeError(f"No RESULT line from {cmd}:\n{out[-1000:]}")

def append_row(path, row):
    exists = os.path.exists(path)
    with open(path, "a", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS)
        if not exists:
            w.writeheader()
        w.writerow({k: row.get(k, "") for k in FIELDS})

def existing_keys(path):
    s = set()
    if not os.path.exists(path):
        return s
    with open(path) as f:
        for r in csv.DictReader(f):
            s.add((r["proto"], r["param"], int(r["N"]), int(r["seed"])))
    return s

def eval_va(N, seed, hmax=0.02, eps_act=1e-10, ed_tint=None, out_csv=None, proto="va_max", param=None):
    if param is None:
        param = f"h={hmax}_e={eps_act:.0e}" if ed_tint is None else f"tint={ed_tint:.0e}"
    cfg_f = os.path.join(CFG_DIR, f"{proto}_{param}_N{N}_s{seed}.txt")
    cmd = [VA_BIN, "--N", str(N), "--dim", "3", "--seed", str(seed),
           "--hmax", str(hmax), "--eps-act", str(eps_act), "--out", cfg_f]
    if ed_tint is not None:
        cmd += ["--ed-tint", str(ed_tint)]
    kv = run_cmd_kv(cmd)
    pos, R, dim, nf = load_config(cfg_f)
    ver = verify_packing(pos, R_reported=R, dim=dim, nfixed=nf, contact_tol=1e-6, quiet=True)
    os.remove(cfg_f)
    row = {
        "proto": proto, "param": param, "N": N, "seed": seed,
        "phi": f"{ver['phi']:.10f}", "phi_nr": f"{ver['phi_nr']:.10f}",
        "N_nr": ver["N_nr"], "f_rat": f"{ver['f_rat']:.6f}",
        "Z_nr": f"{ver['Z_nr']:.6f}", "Z_iso": f"{ver['Z_iso']:.6f}", "dZ": f"{ver['dZ']:+.6f}",
        "lp_alpha": f"{ver['lp_alpha']:.3e}", "jammed_lp": int(ver["jammed_lp"]),
        "Q6": f"{ver['Q6']:.6f}", "q6_loc": f"{ver['q6_loc']:.6f}",
        "solver_jammed": kv.get("jammed", ""), "dRdt": kv.get("dRdt", ""),
        "events": kv.get("events", ""), "cols": kv.get("cols", ""),
        "brks": kv.get("brks", ""), "wall": f"{float(kv['_wall']):.3f}",
        "n_hops": 0, "hop_sizes": ""
    }
    if out_csv:
        append_row(out_csv, row)
    return row

def eval_op(mode, N, seed, extra_args, param, out_csv, ctol=1e-5):
    cfg_f = os.path.join(CFG_DIR, f"{mode}_{param}_N{N}_s{seed}.txt")
    cmd = [OP_BIN, "--mode", mode, "--N", str(N), "--seed", str(seed), "--out", cfg_f] + extra_args
    kv = run_cmd_kv(cmd)
    pos, R, dim, nf = load_config(cfg_f)
    ver = verify_packing(pos, R_reported=R, dim=dim, nfixed=nf, contact_tol=ctol, quiet=True)
    os.remove(cfg_f)
    row = {
        "proto": mode, "param": param, "N": N, "seed": seed,
        "phi": f"{ver['phi']:.10f}", "phi_nr": f"{ver['phi_nr']:.10f}",
        "N_nr": ver["N_nr"], "f_rat": f"{ver['f_rat']:.6f}",
        "Z_nr": f"{ver['Z_nr']:.6f}", "Z_iso": f"{ver['Z_iso']:.6f}", "dZ": f"{ver['dZ']:+.6f}",
        "lp_alpha": f"{ver['lp_alpha']:.3e}", "jammed_lp": int(ver["jammed_lp"]),
        "Q6": f"{ver['Q6']:.6f}", "q6_loc": f"{ver['q6_loc']:.6f}",
        "solver_jammed": 1 if ver["jammed_lp"] else 0, "dRdt": kv.get("P", ""),
        "events": kv.get("outer", ""), "cols": kv.get("cols", ""),
        "brks": kv.get("steps", kv.get("fire", "")), "wall": f"{float(kv['_wall']):.3f}"
    }
    if out_csv:
        append_row(out_csv, row)
    return row

def eval_slp(N, seed, s_max, param, out_csv, rcut_fac=2.2, max_iter=500):
    pos0 = u01_rng(seed, N, 3)
    _, ver = run_slp(pos0, dim=3, s_max=s_max, rcut_fac=rcut_fac, max_iter=max_iter)
    row = {
        "proto": "calippso" if s_max is None else "slp",
        "param": param, "N": N, "seed": seed,
        "phi": f"{ver['phi']:.10f}", "phi_nr": f"{ver['phi_nr']:.10f}",
        "N_nr": ver["N_nr"], "f_rat": f"{ver['f_rat']:.6f}",
        "Z_nr": f"{ver['Z_nr']:.6f}", "Z_iso": f"{ver['Z_iso']:.6f}", "dZ": f"{ver['dZ']:+.6f}",
        "lp_alpha": f"{ver['lp_alpha']:.3e}", "jammed_lp": int(ver["jammed_lp"]),
        "Q6": f"{ver['Q6']:.6f}", "q6_loc": f"{ver['q6_loc']:.6f}",
        "solver_jammed": int(ver["jammed_lp"]), "dRdt": "",
        "events": ver["iters"], "cols": "", "brks": "", "wall": f"{ver['elapsed']:.3f}"
    }
    if out_csv:
        append_row(out_csv, row)
    return row

def run_convergence():
    out = os.path.join(OUT_DIR, "convergence.csv")
    done = existing_keys(out)
    seeds32 = list(range(1, 11))
    seeds64 = [1, 2, 3, 4, 5]
    # hmax sweep at fixed eps_act=1e-10
    for hmax in [0.1, 0.05, 0.02, 0.005, 0.001]:
        p = f"h={hmax}_e=1e-10"
        for s in seeds32:
            if ("va_max", p, 32, s) not in done:
                r = eval_va(32, s, hmax=hmax, eps_act=1e-10, out_csv=out)
                print(f"CONV N=32 {p} s={s}: phi={r['phi']} ev={r['events']} t={r['wall']}s", flush=True)
    # eps_act sweep at fixed hmax=0.02
    for eps in [1e-8, 1e-9, 1e-10, 1e-11, 1e-12]:
        p = f"h=0.02_e={eps:.0e}"
        for s in seeds32:
            if ("va_max", p, 32, s) not in done:
                r = eval_va(32, s, hmax=0.02, eps_act=eps, out_csv=out)
                print(f"CONV N=32 {p} s={s}: phi={r['phi']} ev={r['events']} t={r['wall']}s", flush=True)
    # N=64 convergence across eps_act and hmax
    for hmax, eps in [(0.05, 1e-10), (0.02, 1e-9), (0.02, 1e-10), (0.02, 1e-11), (0.005, 1e-10)]:
        p = f"h={hmax}_e={eps:.0e}"
        for s in seeds64:
            if ("va_max", p, 64, s) not in done:
                r = eval_va(64, s, hmax=hmax, eps_act=eps, out_csv=out)
                print(f"CONV N=64 {p} s={s}: phi={r['phi']} ev={r['events']} t={r['wall']}s", flush=True)

def run_va_fss(N, s_lo, s_hi, hmax=0.02, eps_act=1e-10):
    out = os.path.join(OUT_DIR, "results.csv")
    done = existing_keys(out)
    param = f"h={hmax}_e={eps_act:.0e}"
    for s in range(s_lo, s_hi + 1):
        if ("va_max", param, N, s) in done:
            continue
        r = eval_va(N, s, hmax=hmax, eps_act=eps_act, out_csv=out)
        print(f"VA N={N} s={s}: phi={r['phi']} rat={r['f_rat']} dZ={r['dZ']} Q6={r['Q6']} jam={r['jammed_lp']} t={r['wall']}s", flush=True)

def run_compare(N, s_lo, s_hi, include_slow=True):
    out = os.path.join(OUT_DIR, "results.csv")
    done = existing_keys(out)
    for s in range(s_lo, s_hi + 1):
        if ("calippso", "smax=None_r2.2", N, s) not in done:
            r = eval_slp(N, s, None, "smax=None_r2.2", out, rcut_fac=2.2, max_iter=500)
            print(f"CAL22 N={N} s={s}: phi={r['phi']} rat={r['f_rat']} dZ={r['dZ']} Q6={r['Q6']} t={r['wall']}s", flush=True)
        if ("calippso", "smax=None_r1.7", N, s) not in done:
            r = eval_slp(N, s, None, "smax=None_r1.7", out, rcut_fac=1.7, max_iter=500)
            print(f"CAL17 N={N} s={s}: phi={r['phi']} rat={r['f_rat']} dZ={r['dZ']} Q6={r['Q6']} t={r['wall']}s", flush=True)
        if include_slow and N <= 128:
            if ("slp", "smax=0.05", N, s) not in done:
                r = eval_slp(N, s, 0.05, "smax=0.05", out, rcut_fac=2.2, max_iter=400)
                print(f"SLP05 N={N} s={s}: phi={r['phi']} t={r['wall']}s", flush=True)
            if ("slp", "smax=0.01", N, s) not in done and N <= 64:
                r = eval_slp(N, s, 0.01, "smax=0.01", out, rcut_fac=2.2, max_iter=1200)
                print(f"SLP01 N={N} s={s}: phi={r['phi']} t={r['wall']}s", flush=True)
        if ("harm", "fire_d1e-3", N, s) not in done:
            r = eval_op("harm", N, s, ["--method", "fire", "--delta", "1e-3"], "fire_d1e-3", out, ctol=1e-5)
            print(f"HARM3 N={N} s={s}: phi={r['phi']} rat={r['f_rat']} dZ={r['dZ']} t={r['wall']}s", flush=True)
        if include_slow and N <= 128:
            if ("harm", "fire_d1e-2", N, s) not in done:
                r = eval_op("harm", N, s, ["--method", "fire", "--delta", "1e-2"], "fire_d1e-2", out, ctol=1e-5)
                print(f"HARM2 N={N} s={s}: phi={r['phi']} t={r['wall']}s", flush=True)
            if ("harm", "sd_d1e-3", N, s) not in done and N <= 64:
                r = eval_op("harm", N, s, ["--method", "sd", "--delta", "1e-3"], "sd_d1e-3", out, ctol=1e-5)
                print(f"HARMSD N={N} s={s}: phi={r['phi']} t={r['wall']}s", flush=True)
        for gamma, vmode, param in [(1.0, "gauss", "g=1_gauss"), (10.0, "gauss", "g=10_gauss"),
                                    (100.0, "gauss", "g=100_gauss"), (10.0, "zero", "g=10_zero")]:
            if N > 128 and param in ("g=100_gauss", "g=10_zero"):
                continue
            if ("ls", param, N, s) not in done:
                r = eval_op("ls", N, s, ["--gamma", str(gamma), "--vmode", vmode], param, out, ctol=1e-4)
                print(f"LS({param}) N={N} s={s}: phi={r['phi']} P={r['dRdt']} t={r['wall']}s", flush=True)
        if include_slow and N <= 64:
            for tint in [1e-3, 1e-4]:
                p = f"tint={tint:.0e}"
                if ("va_stepcap", p, N, s) not in done:
                    r = eval_va(N, s, hmax=0.02, eps_act=1e-10, ed_tint=tint, out_csv=out, proto="va_stepcap", param=p)
                    print(f"STEPCAP({p}) N={N} s={s}: phi={r['phi']} t={r['wall']}s", flush=True)

def run_ep_batch(N, s_lo, s_hi):
    out = os.path.join(OUT_DIR, "results.csv")
    done = existing_keys(out)
    for theta, tau in [(0.9, 2), (0.9, 5), (0.5, 2)]:
        if N > 64 and (theta, tau) != (0.9, 2):
            continue
        p = f"th={theta}_tau={tau}"
        for s in range(s_lo, s_hi + 1):
            if ("ep", p, N, s) in done and ((theta, tau) != (0.9, 2) or ("ep_pol", p, N, s) in done):
                continue
            cfg_f = os.path.join(CFG_DIR, f"ep_{p}_N{N}_s{s}.txt")
            cmd = [OP_BIN, "--mode", "ep", "--N", str(N), "--seed", str(s),
                   "--theta", str(theta), "--tau", str(tau), "--max-outer", "4000", "--out", cfg_f]
            kv = run_cmd_kv(cmd)
            if ("ep", p, N, s) not in done:
                pos, R, dim, nf = load_config(cfg_f)
                ver = verify_packing(pos, R_reported=R, dim=dim, nfixed=nf, contact_tol=1e-4, quiet=True)
                row = {
                    "proto": "ep", "param": p, "N": N, "seed": s,
                    "phi": f"{ver['phi']:.10f}", "phi_nr": f"{ver['phi_nr']:.10f}",
                    "N_nr": ver["N_nr"], "f_rat": f"{ver['f_rat']:.6f}",
                    "Z_nr": f"{ver['Z_nr']:.6f}", "Z_iso": f"{ver['Z_iso']:.6f}", "dZ": f"{ver['dZ']:+.6f}",
                    "lp_alpha": f"{ver['lp_alpha']:.3e}", "jammed_lp": int(ver["jammed_lp"]),
                    "Q6": f"{ver['Q6']:.6f}", "q6_loc": f"{ver['q6_loc']:.6f}",
                    "solver_jammed": 1 if ver["jammed_lp"] else 0, "dRdt": "",
                    "events": kv.get("outer", ""), "cols": "", "brks": kv.get("fire", ""),
                    "wall": f"{float(kv['_wall']):.3f}"
                }
                append_row(out, row)
                print(f"EP({p}) N={N} s={s}: phi={row['phi']} rat={row['f_rat']} dZ={row['dZ']} jam={row['jammed_lp']} t={row['wall']}s", flush=True)
            if (theta, tau) == (0.9, 2) and ("ep_pol", p, N, s) not in done and N <= 128:
                cfg_p = os.path.join(CFG_DIR, f"eppol_{p}_N{N}_s{s}.txt")
                kv2 = run_cmd_kv([VA_BIN, "--N", str(N), "--dim", "3", "--init", cfg_f,
                                  "--eps-act", "1e-10", "--hmax", "0.02", "--out", cfg_p])
                pos2, R2, dim2, nf2 = load_config(cfg_p)
                ver2 = verify_packing(pos2, R_reported=R2, dim=dim2, nfixed=nf2, contact_tol=1e-6, quiet=True)
                os.remove(cfg_p)
                row2 = {
                    "proto": "ep_pol", "param": p, "N": N, "seed": s,
                    "phi": f"{ver2['phi']:.10f}", "phi_nr": f"{ver2['phi_nr']:.10f}",
                    "N_nr": ver2["N_nr"], "f_rat": f"{ver2['f_rat']:.6f}",
                    "Z_nr": f"{ver2['Z_nr']:.6f}", "Z_iso": f"{ver2['Z_iso']:.6f}", "dZ": f"{ver2['dZ']:+.6f}",
                    "lp_alpha": f"{ver2['lp_alpha']:.3e}", "jammed_lp": int(ver2["jammed_lp"]),
                    "Q6": f"{ver2['Q6']:.6f}", "q6_loc": f"{ver2['q6_loc']:.6f}",
                    "solver_jammed": kv2.get("jammed", ""), "dRdt": kv2.get("dRdt", ""),
                    "events": kv2.get("events", ""), "cols": kv2.get("cols", ""), "brks": kv2.get("brks", ""),
                    "wall": f"{float(kv2['_wall']):.3f}"
                }
                append_row(out, row2)
                print(f"EP_POL N={N} s={s}: phi={row2['phi']} rat={row2['f_rat']} dZ={row2['dZ']} brks={row2['brks']} jam={row2['jammed_lp']}", flush=True)
            if os.path.exists(cfg_f):
                os.remove(cfg_f)

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("task", choices=["conv", "va", "cmp", "ep"])
    ap.add_argument("--N", type=int, default=32)
    ap.add_argument("--s1", type=int, default=1)
    ap.add_argument("--s2", type=int, default=20)
    ap.add_argument("--hmax", type=float, default=0.02)
    ap.add_argument("--eps-act", type=float, default=1e-10)
    ap.add_argument("--fast", action="store_true")
    args = ap.parse_args()
    if args.task == "conv":
        run_convergence()
    elif args.task == "va":
        run_va_fss(args.N, args.s1, args.s2, hmax=args.hmax, eps_act=args.eps_act)
    elif args.task == "cmp":
        run_compare(args.N, args.s1, args.s2, include_slow=(not args.fast))
    elif args.task == "ep":
        run_ep_batch(args.N, args.s1, args.s2)

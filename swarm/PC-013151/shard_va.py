#!/usr/bin/env python3
"""Single-threaded shard runner for VA-max / CALiPPSO / EP / Harm / LS writing to its own CSV."""
import argparse, csv, os, subprocess, time
import sys

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)
from verify_and_slp import u01_rng, load_config, verify_packing, run_slp

TMP_BASE = os.environ.get("TMPDIR") or os.path.abspath(".tmp")
VA_BIN = os.environ.get("VA_BIN", os.path.join(TMP_BASE, "bin", "va_max"))
OP_BIN = os.environ.get("OP_BIN", os.path.join(TMP_BASE, "bin", "other_protocols"))
CFG_DIR = os.path.join(TMP_BASE, "cfgs")
ENV = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
           MKL_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1", TMPDIR=TMP_BASE)

FIELDS = ["proto", "param", "N", "seed", "phi", "phi_nr", "N_nr", "f_rat",
          "Z_nr", "Z_iso", "dZ", "lp_alpha", "jammed_lp", "Q6", "q6_loc",
          "solver_jammed", "dRdt", "events", "cols", "brks", "wall",
          "n_hops", "hop_sizes"]

os.makedirs(CFG_DIR, exist_ok=True)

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

def run_va_shard(N, s1, s2, hmax, eps_act, csv_path, tag, allow_hops=False):
    param = f"h={hmax}_e={eps_act:.0e}"
    done = existing(csv_path)
    for s in range(s1, s2 + 1):
        if ("va_max", param, N, s) in done:
            continue
        cfg_f = os.path.join(CFG_DIR, f"sh_{tag}_N{N}_s{s}.txt")
        cmd = [VA_BIN, "--N", str(N), "--dim", "3", "--seed", str(s),
               "--hmax", str(hmax), "--eps-act", str(eps_act), "--out", cfg_f]
        t0 = time.time()
        out = subprocess.check_output(cmd, env=ENV, text=True, stderr=subprocess.STDOUT)
        wall = time.time() - t0
        kv = None
        for line in out.splitlines():
            if line.startswith("RESULT "):
                kv = dict(tok.split("=", 1) for tok in line.split()[1:])
        if kv is None:
            print(f"[{tag}] FAIL N={N} s={s}: {out[-200:]}", flush=True)
            continue
        n_hop = 0
        used_hops = []
        if allow_hops:
            hop_sizes = [1e-4, 2e-4, 5e-4, 1e-3, 1e-3, 2e-3, 2e-3, 5e-3]
            while kv.get("jammed") == "2" and n_hop < len(hop_sizes):
                sm_hop = hop_sizes[n_hop]
                n_hop += 1
                used_hops.append(f"{sm_hop:g}")
                pos_z, R_z, dim_z, nf_z = load_config(cfg_f)
                pos_h, _ = run_slp(pos_z, dim=dim_z, s_max=sm_hop, rcut_fac=2.2, max_iter=3)
                with open(cfg_f, "w") as ff:
                    ff.write(f"{N} {dim_z} {R_z:.17g} {nf_z}\n")
                    for rowp in pos_h:
                        ff.write(f"{rowp[0]:.17g} {rowp[1]:.17g} {rowp[2]:.17g}\n")
                cmd2 = [VA_BIN, "--N", str(N), "--dim", "3", "--init", cfg_f,
                        "--hmax", str(hmax), "--eps-act", str(eps_act), "--out", cfg_f]
                out2 = subprocess.check_output(cmd2, env=ENV, text=True, stderr=subprocess.STDOUT)
                for line in out2.splitlines():
                    if line.startswith("RESULT "):
                        kv2 = dict(tok.split("=", 1) for tok in line.split()[1:])
                        kv["jammed"] = kv2["jammed"]
                        kv["dRdt"] = kv2["dRdt"]
                        kv["events"] = str(int(kv["events"]) + int(kv2["events"]))
                        kv["cols"] = str(int(kv["cols"]) + int(kv2["cols"]))
                        kv["brks"] = str(int(kv["brks"]) + int(kv2["brks"]))
                wall = time.time() - t0
        pos, R, dim, nf = load_config(cfg_f)
        ver = verify_packing(pos, R_reported=R, dim=dim, nfixed=nf, contact_tol=1e-6, quiet=True)
        os.remove(cfg_f)
        hop_tag = f" [hops={n_hop}:{';'.join(used_hops)}]" if n_hop else ""
        row = {
            "proto": "va_max", "param": param, "N": N, "seed": s,
            "phi": f"{ver['phi']:.10f}", "phi_nr": f"{ver['phi_nr']:.10f}",
            "N_nr": ver["N_nr"], "f_rat": f"{ver['f_rat']:.6f}",
            "Z_nr": f"{ver['Z_nr']:.6f}", "Z_iso": f"{ver['Z_iso']:.6f}", "dZ": f"{ver['dZ']:+.6f}",
            "lp_alpha": f"{ver['lp_alpha']:.3e}", "jammed_lp": int(ver["jammed_lp"]),
            "Q6": f"{ver['Q6']:.6f}", "q6_loc": f"{ver['q6_loc']:.6f}",
            "solver_jammed": kv.get("jammed", ""), "dRdt": kv.get("dRdt", ""),
            "events": kv.get("events", ""), "cols": kv.get("cols", ""),
            "brks": kv.get("brks", ""), "wall": f"{wall:.3f}",
            "n_hops": n_hop, "hop_sizes": ";".join(used_hops)
        }
        append_row(csv_path, row)
        print(f"[{tag}] VA N={N} s={s}: phi={row['phi']} rat={row['f_rat']} dZ={row['dZ']} Q6={row['Q6']} jam={row['jammed_lp']} sjam={row['solver_jammed']} hops={n_hop} t={wall:.1f}s{hop_tag}", flush=True)

def run_cal_shard(N, s1, s2, rcut, smax, csv_path, tag):
    param = f"smax=None_r{rcut}" if smax is None else f"smax={smax}"
    proto = "calippso" if smax is None else "slp"
    done = existing(csv_path)
    for s in range(s1, s2 + 1):
        if (proto, param, N, s) in done:
            continue
        p0 = u01_rng(s, N, 3)
        _, ver = run_slp(p0, dim=3, s_max=smax, rcut_fac=rcut, max_iter=600)
        row = {
            "proto": proto, "param": param, "N": N, "seed": s,
            "phi": f"{ver['phi']:.10f}", "phi_nr": f"{ver['phi_nr']:.10f}",
            "N_nr": ver["N_nr"], "f_rat": f"{ver['f_rat']:.6f}",
            "Z_nr": f"{ver['Z_nr']:.6f}", "Z_iso": f"{ver['Z_iso']:.6f}", "dZ": f"{ver['dZ']:+.6f}",
            "lp_alpha": f"{ver['lp_alpha']:.3e}", "jammed_lp": int(ver["jammed_lp"]),
            "Q6": f"{ver['Q6']:.6f}", "q6_loc": f"{ver['q6_loc']:.6f}",
            "solver_jammed": int(ver["jammed_lp"]), "dRdt": "",
            "events": ver["iters"], "cols": "", "brks": "", "wall": f"{ver['elapsed']:.3f}"
        }
        append_row(csv_path, row)
        print(f"[{tag}] {proto}({param}) N={N} s={s}: phi={row['phi']} rat={row['f_rat']} dZ={row['dZ']} jam={row['jammed_lp']} t={ver['elapsed']:.1f}s", flush=True)

def run_op_shard(mode, N, s1, s2, extra, param, ctol, csv_path, tag, polish=False):
    done = existing(csv_path)
    for s in range(s1, s2 + 1):
        if (mode, param, N, s) in done and (not polish or ("ep_pol", param, N, s) in done):
            continue
        cfg_f = os.path.join(CFG_DIR, f"sh_{tag}_{mode}_N{N}_s{s}.txt")
        cmd = [OP_BIN, "--mode", mode, "--N", str(N), "--seed", str(s), "--out", cfg_f] + extra
        t0 = time.time()
        out = subprocess.check_output(cmd, env=ENV, text=True, stderr=subprocess.STDOUT)
        wall = time.time() - t0
        kv = dict(tok.split("=", 1) for tok in [l for l in out.splitlines() if l.startswith("RESULT ")][-1].split()[1:])
        if (mode, param, N, s) not in done:
            pos, R, dim, nf = load_config(cfg_f)
            ver = verify_packing(pos, R_reported=R, dim=dim, nfixed=nf, contact_tol=ctol, quiet=True)
            row = {
                "proto": mode, "param": param, "N": N, "seed": s,
                "phi": f"{ver['phi']:.10f}", "phi_nr": f"{ver['phi_nr']:.10f}",
                "N_nr": ver["N_nr"], "f_rat": f"{ver['f_rat']:.6f}",
                "Z_nr": f"{ver['Z_nr']:.6f}", "Z_iso": f"{ver['Z_iso']:.6f}", "dZ": f"{ver['dZ']:+.6f}",
                "lp_alpha": f"{ver['lp_alpha']:.3e}", "jammed_lp": int(ver["jammed_lp"]),
                "Q6": f"{ver['Q6']:.6f}", "q6_loc": f"{ver['q6_loc']:.6f}",
                "solver_jammed": 1 if ver["jammed_lp"] else 0, "dRdt": kv.get("P", ""),
                "events": kv.get("outer", ""), "cols": kv.get("cols", ""),
                "brks": kv.get("steps", kv.get("fire", "")), "wall": f"{wall:.3f}"
            }
            append_row(csv_path, row)
            print(f"[{tag}] {mode}({param}) N={N} s={s}: phi={row['phi']} rat={row['f_rat']} dZ={row['dZ']} jam={row['jammed_lp']} t={wall:.1f}s", flush=True)
        if polish and ("ep_pol", param, N, s) not in done:
            cfg_p = os.path.join(CFG_DIR, f"sh_{tag}_eppol_N{N}_s{s}.txt")
            t1 = time.time()
            out2 = subprocess.check_output([VA_BIN, "--N", str(N), "--dim", "3", "--init", cfg_f,
                                            "--eps-act", "1e-10", "--hmax", "0.02", "--out", cfg_p],
                                           env=ENV, text=True, stderr=subprocess.STDOUT)
            w2 = time.time() - t1
            kv2 = dict(tok.split("=", 1) for tok in [l for l in out2.splitlines() if l.startswith("RESULT ")][-1].split()[1:])
            pos2, R2, dim2, nf2 = load_config(cfg_p)
            ver2 = verify_packing(pos2, R_reported=R2, dim=dim2, nfixed=nf2, contact_tol=1e-6, quiet=True)
            os.remove(cfg_p)
            row2 = {
                "proto": "ep_pol", "param": param, "N": N, "seed": s,
                "phi": f"{ver2['phi']:.10f}", "phi_nr": f"{ver2['phi_nr']:.10f}",
                "N_nr": ver2["N_nr"], "f_rat": f"{ver2['f_rat']:.6f}",
                "Z_nr": f"{ver2['Z_nr']:.6f}", "Z_iso": f"{ver2['Z_iso']:.6f}", "dZ": f"{ver2['dZ']:+.6f}",
                "lp_alpha": f"{ver2['lp_alpha']:.3e}", "jammed_lp": int(ver2["jammed_lp"]),
                "Q6": f"{ver2['Q6']:.6f}", "q6_loc": f"{ver2['q6_loc']:.6f}",
                "solver_jammed": kv2.get("jammed", ""), "dRdt": kv2.get("dRdt", ""),
                "events": kv2.get("events", ""), "cols": kv2.get("cols", ""), "brks": kv2.get("brks", ""),
                "wall": f"{w2:.3f}"
            }
            append_row(csv_path, row2)
            print(f"[{tag}] ep_pol N={N} s={s}: phi={row2['phi']} rat={row2['f_rat']} dZ={row2['dZ']} brks={row2['brks']} t={w2:.1f}s", flush=True)
        if os.path.exists(cfg_f):
            os.remove(cfg_f)

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("kind", choices=["va", "cal", "harm", "ep", "ls"])
    ap.add_argument("--N", type=int, required=True)
    ap.add_argument("--s1", type=int, required=True)
    ap.add_argument("--s2", type=int, required=True)
    ap.add_argument("--csv", type=str, required=True)
    ap.add_argument("--tag", type=str, default="sh")
    ap.add_argument("--hmax", type=float, default=0.02)
    ap.add_argument("--eps-act", type=float, default=1e-10)
    ap.add_argument("--rcut", type=float, default=2.2)
    ap.add_argument("--smax", type=float, default=None)
    ap.add_argument("--gamma", type=float, default=10.0)
    ap.add_argument("--vmode", type=str, default="gauss")
    ap.add_argument("--delta", type=float, default=1e-3)
    ap.add_argument("--method", type=str, default="fire")
    ap.add_argument("--theta", type=float, default=0.9)
    ap.add_argument("--tau", type=float, default=2.0)
    ap.add_argument("--polish", action="store_true")
    ap.add_argument("--allow-hops", action="store_true")
    args = ap.parse_args()
    if args.kind == "va":
        run_va_shard(args.N, args.s1, args.s2, args.hmax, args.eps_act, args.csv, args.tag, allow_hops=args.allow_hops)
    elif args.kind == "cal":
        run_cal_shard(args.N, args.s1, args.s2, args.rcut, args.smax, args.csv, args.tag)
    elif args.kind == "harm":
        run_op_shard("harm", args.N, args.s1, args.s2, ["--method", args.method, "--delta", str(args.delta)],
                     f"{args.method}_d{args.delta:.0e}".replace("e-0", "e-"), 1e-5, args.csv, args.tag)
    elif args.kind == "ep":
        run_op_shard("ep", args.N, args.s1, args.s2, ["--theta", str(args.theta), "--tau", str(args.tau), "--max-outer", "4000"],
                     f"th={args.theta}_tau={args.tau:g}", 1e-4, args.csv, args.tag, polish=args.polish)
    elif args.kind == "ls":
        run_op_shard("ls", args.N, args.s1, args.s2, ["--gamma", str(args.gamma), "--vmode", args.vmode],
                     f"g={args.gamma:g}_{args.vmode}", 1e-4, args.csv, args.tag)

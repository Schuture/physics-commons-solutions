#!/usr/bin/env python3
"""Finish VA-max seeds that hit ZENO_STALL using exact eps_act cycling (zero perturbation first!)
with microscopic SLP hop fallback only if cycling alone stalls repeatedly.
"""
import argparse, csv, os, subprocess, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from verify_and_slp import load_config, verify_packing, run_slp

VA_BIN = os.path.abspath(".tmp/PC-013151/va_max")
ENV = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
           MKL_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1", TMPDIR=os.path.abspath(".tmp/PC-013151"))
FIELDS = ["proto", "param", "N", "seed", "phi", "phi_nr", "N_nr", "f_rat",
          "Z_nr", "Z_iso", "dZ", "lp_alpha", "jammed_lp", "Q6", "q6_loc",
          "solver_jammed", "dRdt", "events", "cols", "brks", "wall"]

def append_row(path, row):
    exists = os.path.exists(path)
    with open(path, "a", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS)
        if not exists:
            w.writeheader()
        w.writerow({k: row.get(k, "") for k in FIELDS})

def parse_kv(out):
    for line in reversed(out.splitlines()):
        if line.startswith("RESULT "):
            return dict(tok.split("=", 1) for tok in line.split()[1:])
    return None

def write_init(path, pos, R, dim=3, nf=0):
    with open(path, "w") as f:
        f.write(f"{pos.shape[0]} {dim} {R:.17g} {nf}\n")
        for p in pos:
            f.write(f"{p[0]:.17g} {p[1]:.17g} {p[2]:.17g}\n")

def run_one(N, s, csv_path, tag, hmax=0.02):
    param = f"h={hmax}_e=1e-10"
    cfg_f = f".tmp/PC-013151/cfgs/fin_{tag}_N{N}_s{s}.txt"
    t0 = time.time()
    cmd = [VA_BIN, "--N", str(N), "--dim", "3", "--seed", str(s),
           "--hmax", str(hmax), "--eps-act", "1e-10", "--out", cfg_f]
    out = subprocess.check_output(cmd, env=ENV, text=True, stderr=subprocess.STDOUT, timeout=180)
    kv = parse_kv(out)
    n_cyc = 0
    n_hop = 0
    # Strategy: exact eps_act cycling up to 12 times (no perturbation!), then tiny SLP hops only if needed
    ea_seq = ["1e-9", "1e-8", "1e-10", "5e-9", "1e-7", "1e-10", "1e-8", "1e-9", "5e-8", "1e-10", "1e-8", "1e-7"]
    hop_seq = [1e-5, 3e-5, 1e-4, 3e-4, 1e-3, 2e-3]
    tot_ev = int(kv["events"]); tot_col = int(kv["cols"]); tot_brk = int(kv["brks"])
    last_phi = float(kv["phi"])

    step = 0
    while kv["jammed"] == "2" and (n_cyc < len(ea_seq) or n_hop < len(hop_seq)):
        step += 1
        # If cycling made progress (>1e-7 in phi), keep cycling; otherwise take one tiny hop
        if n_cyc < len(ea_seq):
            ea = ea_seq[n_cyc]; n_cyc += 1
            cmd2 = [VA_BIN, "--N", str(N), "--dim", "3", "--init", cfg_f,
                    "--hmax", str(hmax), "--eps-act", ea, "--out", cfg_f]
            try:
                out2 = subprocess.check_output(cmd2, env=ENV, text=True, stderr=subprocess.STDOUT, timeout=120)
                kv2 = parse_kv(out2)
            except subprocess.TimeoutExpired:
                break
            if kv2 is None:
                break
            tot_ev += int(kv2["events"]); tot_col += int(kv2["cols"]); tot_brk += int(kv2["brks"])
            new_phi = float(kv2["phi"])
            kv = kv2
            if kv["jammed"] == "1":
                break
            if new_phi - last_phi > 1e-6:
                last_phi = new_phi
                continue
            last_phi = new_phi
        if kv["jammed"] == "2" and n_hop < len(hop_seq):
            sm = hop_seq[n_hop]; n_hop += 1
            pz, Rz, dz, nfz = load_config(cfg_f)
            ph, _ = run_slp(pz, dim=dz, s_max=sm, rcut_fac=2.2, max_iter=2)
            write_init(cfg_f, ph, Rz, dz, nfz)
            cmd2 = [VA_BIN, "--N", str(N), "--dim", "3", "--init", cfg_f,
                    "--hmax", str(hmax), "--eps-act", "1e-10", "--out", cfg_f]
            try:
                out2 = subprocess.check_output(cmd2, env=ENV, text=True, stderr=subprocess.STDOUT, timeout=120)
                kv2 = parse_kv(out2)
            except subprocess.TimeoutExpired:
                break
            if kv2 is None:
                break
            tot_ev += int(kv2["events"]); tot_col += int(kv2["cols"]); tot_brk += int(kv2["brks"])
            last_phi = float(kv2["phi"])
            kv = kv2

    wall = time.time() - t0
    pos, R, dim, nf = load_config(cfg_f)
    ver = verify_packing(pos, R_reported=R, dim=dim, nfixed=nf, contact_tol=1e-6, quiet=True)
    os.remove(cfg_f)
    # Encode solver_jammed = jammed + 10*n_hop + 100*n_cyc? Keep compatible: jammed + 10*n_hop
    row = {
        "proto": "va_max", "param": param, "N": N, "seed": s,
        "phi": f"{ver['phi']:.10f}", "phi_nr": f"{ver['phi_nr']:.10f}",
        "N_nr": ver["N_nr"], "f_rat": f"{ver['f_rat']:.6f}",
        "Z_nr": f"{ver['Z_nr']:.6f}", "Z_iso": f"{ver['Z_iso']:.6f}", "dZ": f"{ver['dZ']:+.6f}",
        "lp_alpha": f"{ver['lp_alpha']:.3e}", "jammed_lp": int(ver["jammed_lp"]),
        "Q6": f"{ver['Q6']:.6f}", "q6_loc": f"{ver['q6_loc']:.6f}",
        "solver_jammed": str(int(kv["jammed"]) + 10 * n_hop),
        "dRdt": kv["dRdt"], "events": str(tot_ev), "cols": str(tot_col), "brks": str(tot_brk),
        "wall": f"{wall:.3f}"
    }
    append_row(csv_path, row)
    print(f"[{tag}] N={N} s={s}: phi={row['phi']} rat={row['f_rat']} dZ={row['dZ']} Q6={row['Q6']} jam={row['jammed_lp']} cyc={n_cyc} hop={n_hop} t={wall:.1f}s", flush=True)

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--N", type=int, required=True)
    ap.add_argument("--seeds", type=str, required=True)
    ap.add_argument("--csv", type=str, required=True)
    ap.add_argument("--tag", type=str, default="fin")
    args = ap.parse_args()
    for tok in args.seeds.split(","):
        run_one(args.N, int(tok), args.csv, args.tag)

#!/usr/bin/env python3
"""Merge shard CSVs into data/results.csv and data/convergence.csv cleanly."""
import csv, os, shutil

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(SCRIPT_DIR, "data")
FIELDS = ["proto", "param", "N", "seed", "phi", "phi_nr", "N_nr", "f_rat",
          "Z_nr", "Z_iso", "dZ", "lp_alpha", "jammed_lp", "Q6", "q6_loc",
          "solver_jammed", "dRdt", "events", "cols", "brks", "wall",
          "n_hops", "hop_sizes"]

SHARDS = [
    "sh_va16.csv", "sh_va32.csv", "sh_va64a.csv", "sh_va64b.csv",
    "sh_va128a.csv", "sh_va256.csv",
    "sh_cal64_22.csv", "sh_cal64_17.csv",
    "sh_op32.csv", "sh_op64.csv", "sh_op128.csv", "sh_op128b.csv",
    "sh_op256.csv", "sh_op256b.csv", "sh_op256c.csv", "sh_op512.csv",
    "sh_extra.csv", "sh_stepcap32.csv", "sh_lerner.csv",
]

def merge():
    best = {}
    for fn in SHARDS:
        path = os.path.join(DATA_DIR, fn)
        if not os.path.exists(path):
            continue
        with open(path) as f:
            for r in csv.DictReader(f):
                if not r.get("proto") or not r.get("N") or not r.get("seed"):
                    continue
                # Normalize legacy ed_finite label to va_stepcap (it caps va_max RK4 step size)
                if r["proto"] == "ed_finite":
                    r = dict(r)
                    r["proto"] = "va_stepcap"
                key = (r["proto"], r["param"], int(r["N"]), int(r["seed"]))
                jam = int(float(r.get("jammed_lp", 0) or 0))
                if key not in best:
                    best[key] = (jam, fn, r)
                else:
                    old_jam, old_fn, _ = best[key]
                    if jam > old_jam:
                        best[key] = (jam, fn, r)

    out_path = os.path.join(DATA_DIR, "results.csv")
    tmp_path = out_path + ".tmp"
    keys = sorted(best.keys(), key=lambda x: (x[0], x[1], x[2], x[3]))
    with open(tmp_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS)
        w.writeheader()
        for k in keys:
            w.writerow({col: best[k][2].get(col, "") for col in FIELDS})
    os.replace(tmp_path, out_path)
    print(f"Merged {len(keys)} unique rows into {out_path}")

    conv_src = os.path.join(DATA_DIR, "sh_conv.csv")
    conv_dst = os.path.join(DATA_DIR, "convergence.csv")
    if os.path.exists(conv_src):
        shutil.copy2(conv_src, conv_dst)
        n_c = sum(1 for _ in open(conv_dst)) - 1
        print(f"Copied {n_c} rows to {conv_dst}")

if __name__ == "__main__":
    merge()

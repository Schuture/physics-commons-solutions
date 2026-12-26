#!/usr/bin/env python3
"""Merge shard CSVs into submission/PC-013151/data/results.csv and convergence.csv cleanly."""
import csv, os, shutil

DATA_DIR = "submission/PC-013151/data"
FIELDS = ["proto", "param", "N", "seed", "phi", "phi_nr", "N_nr", "f_rat",
          "Z_nr", "Z_iso", "dZ", "lp_alpha", "jammed_lp", "Q6", "q6_loc",
          "solver_jammed", "dRdt", "events", "cols", "brks", "wall"]

SHARDS = [
    "sh_va16.csv", "sh_va32.csv", "sh_va64a.csv", "sh_va64b.csv",
    "sh_va128a.csv", "sh_va128b.csv", "sh_va256.csv",
    "sh_cal64_22.csv", "sh_cal64_17.csv",
    "sh_op32.csv", "sh_op64.csv", "sh_op128.csv", "sh_op128b.csv",
    "sh_op256.csv", "sh_op256b.csv", "sh_op256c.csv", "sh_op512.csv",
    "sh_extra.csv",
]

def merge():
    # Include old results.csv only for va_max N=16 if shard lacks a seed; prefer shards & jammed_lp=1
    best = {}
    sources = ["results.csv"] + SHARDS
    for fn in sources:
        path = os.path.join(DATA_DIR, fn)
        if not os.path.exists(path):
            continue
        with open(path) as f:
            for r in csv.DictReader(f):
                if not r.get("proto") or not r.get("N") or not r.get("seed"):
                    continue
                key = (r["proto"], r["param"], int(r["N"]), int(r["seed"]))
                jam = int(float(r.get("jammed_lp", 0) or 0))
                if key not in best:
                    best[key] = (jam, fn, r)
                else:
                    old_jam, old_fn, _ = best[key]
                    # Prefer jammed_lp=1 over 0; on tie prefer newer shard over legacy results.csv
                    if jam > old_jam or (jam == old_jam and old_fn == "results.csv" and fn != "results.csv"):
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

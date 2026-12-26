#!/usr/bin/env python3
"""Verify CI-NEB image-count and 1D Schrodinger grid convergence on saved (is_a, is_b) pairs."""
import os, sys, csv, subprocess, argparse
import numpy as np

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("datadir")
    ap.add_argument("--sim", default="./sim_tls", help="Path to compiled sim_tls binary")
    ap.add_argument("--lam", type=float, default=0.0156)
    ap.add_argument("--max_pairs", type=int, default=16)
    args = ap.parse_args()

    cats = sorted([f for f in os.listdir(args.datadir) if f.startswith("dw_catalog_") and f.endswith(".csv")])
    pairs = []
    for c in cats:
        with open(os.path.join(args.datadir, c)) as f:
            for row in csv.DictReader(f):
                if row["single_barrier"] == "1" and row["is_a_file"] and row["is_b_file"]:
                    pairs.append(row)
    # Pick half S1/low-QS, half normal DWs
    pairs.sort(key=lambda r: float(r["Eq_chord"]))
    sel = pairs[:args.max_pairs // 2] + pairs[len(pairs)//2 : len(pairs)//2 + args.max_pairs // 2]
    print(f"Found {len(pairs)} saved (A,B) pairs; checking {len(sel)}")

    configs = [(12, 1000), (24, 1000), (40, 1000), (40, 2000), (80, 2000)]
    results = []
    for row in sel:
        fa = os.path.join(args.datadir, row["is_a_file"])
        fb = os.path.join(args.datadir, row["is_b_file"])
        rec = {"gid": row["gid"], "is_a": row["is_a"], "is_b": row["is_b"], "Eq_ref12": float(row["Eq_chord"])}
        line = f"g{row['gid']}({row['is_a']}-{row['is_b']}): "
        for n_img, ng in configs:
            out = subprocess.check_output([args.sim, "check_neb", fa, fb, str(n_img), str(args.lam), str(ng)], text=True).strip()
            kv = dict(x.split("=") for x in out.split())
            rec[f"Eq_c_{n_img}_{ng}"] = float(kv["Eq_c"])
            rec[f"Eq_h_{n_img}_{ng}"] = float(kv["Eq_h"])
            rec[f"Vb_{n_img}_{ng}"] = float(kv["Vb"])
            rec[f"d_{n_img}_{ng}"] = float(kv["delta"])
            rec[f"sb_{n_img}_{ng}"] = int(kv["sb"])
            line += f"[{n_img}/{ng}: Eq_c={float(kv['Eq_c']):.4e} Vb={float(kv['Vb']):.4f}] "
        print(line, flush=True)
        results.append(rec)

    print("\n=== Summary vs (40, 2000) ===")
    for n_img, ng in configs[:-1]:
        rc, rh, rv, rd = [], [], [], []
        for rec in results:
            if rec[f"sb_{n_img}_{ng}"] == 1 and rec["sb_40_2000"] == 1:
                if rec["Eq_c_40_2000"] > 1e-10: rc.append(rec[f"Eq_c_{n_img}_{ng}"] / rec["Eq_c_40_2000"])
                if rec["Eq_h_40_2000"] > 1e-10: rh.append(rec[f"Eq_h_{n_img}_{ng}"] / rec["Eq_h_40_2000"])
                if rec["Vb_40_2000"] > 1e-6: rv.append(rec[f"Vb_{n_img}_{ng}"] / rec["Vb_40_2000"])
                if rec["d_40_2000"] > 1e-6: rd.append(rec[f"d_{n_img}_{ng}"] / rec["d_40_2000"])
        print(f"({n_img:2d},{ng:4d}): n={len(rc)} med Eq_c ratio={np.median(rc):.4f} (IQR {np.quantile(rc,0.25):.4f}-{np.quantile(rc,0.75):.4f}) "
              f"| Eq_h={np.median(rh):.4f} | Vb={np.median(rv):.4f} | delta={np.median(rd):.4f}")

if __name__ == "__main__":
    main()

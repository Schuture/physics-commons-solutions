#!/usr/bin/env python3
"""
merge_catalog.py - Merge sharded sim_tls sample output (dw_catalog_*.csv) into
a deduplicated double-well catalogue (data/dw_Tf0070.csv or data/dw_Tf0092.csv),
and optionally pack extracted single-IS feature files + exact nu_cone into the
feature bundles (data/feats_Tf0070.npz or data/feats_Tf0092.npz) read by
reproduce_analysis.py.

Usage:
    # 1. Merge and deduplicate raw sim_tls sample CSV shards:
    python3 merge_catalog.py merge <raw_dir> <out_csv>

    # 2. List the IS .bin files needed for feature extraction (IS_0 U S1_c U S1_h U HiQS):
    python3 merge_catalog.py list-is <out_csv> <out_list.txt>

    # 3. Pack per-IS .npz files (from extract_features.py) + exact nu_cone into bundle:
    python3 merge_catalog.py pack-feats <raw_dir> <feat_dir> <out_list.txt> <out_npz>
"""
import os
import sys
import glob
import argparse
import numpy as np
import pandas as pd

LAMBDA = 0.0156
E_THR = 2.0 * np.pi * LAMBDA ** 2

BUNDLE_KEYS = [
    "active", "L", "sig", "r",
    "s1", "s3", "c1", "dw_all", "z_all", "void_cos_min",
    "qlm_sum_cw", "qlm_max_cw", "qlm_sum_krz", "qlm_max_krz",
    "qlm_invw2_low", "qlm_soft_005", "qlm_soft_02", "qlm_sum_all_loc",
    "pair_smin_min", "pair_shear_smin", "pair_coop_ratio", "pair_pr_best",
    "nbr_s1_min", "k2_u", "B3_u", "B3_p",
]


def merge_catalog(raw_dir, out_csv):
    shards = sorted(glob.glob(os.path.join(raw_dir, "dw_catalog_*.csv")))
    if not shards:
        raise FileNotFoundError(f"No dw_catalog_*.csv files found in {raw_dir}")
    df = pd.concat([pd.read_csv(p) for p in shards], ignore_index=True)
    n_raw = len(df)
    df = df[(df["single_barrier"] == 1) & (df["E0_c"] > -1e-4) & (df["V_b"] < 1.0)].copy()
    n_sb = len(df)

    idx_sp = df["top_idx"].astype(str).str.split(";")
    dr_sp = df["top_dr"].astype(str).str.split(";")
    sig_sp = df["top_sig"].astype(str).str.split(";")

    df["m0"] = idx_sp.str[0].astype(int)
    df["m1"] = idx_sp.str[1].astype(int)
    df["m2"] = idx_sp.str[2].astype(int)
    df["dr0"] = dr_sp.str[0].astype(float)
    df["dr1"] = dr_sp.str[1].astype(float)
    df["sig0"] = sig_sp.str[0].astype(float)
    df["sig1"] = sig_sp.str[1].astype(float)
    df["sig2"] = sig_sp.str[2].astype(float)
    df["key_m01"] = [
        f"({int(g)}, {min(int(a), int(b))}, {max(int(a), int(b))})"
        for g, a, b in zip(df["gid"], df["m0"], df["m1"])
    ]

    df = df.sort_values(["Eq_chord", "gid", "is_a", "is_b"], kind="mergesort")
    df = df.drop_duplicates(subset=["key_m01"], keep="first").reset_index(drop=True)

    os.makedirs(os.path.dirname(os.path.abspath(out_csv)), exist_ok=True)
    df.to_csv(out_csv, index=False)
    print(
        f"Merged {len(shards)} shard(s): {n_raw} raw -> {n_sb} single-barrier "
        f"(E0_c>-1e-4, V_b<1.0) -> {len(df)} deduplicated DWs written to {out_csv}"
    )


def list_target_is(csv_path, out_list):
    df = pd.read_csv(csv_path)
    is0 = {f"is_g{int(g):04d}_i0000.bin" for g in df["gid"].unique()}
    s1c = set(df[df["Eq_chord"] < 3.0 * E_THR]["is_a_file"].dropna())
    s1h = set(df[df["Eq_harm"] < 3.0 * E_THR]["is_a_file"].dropna())
    hi = set(df[df["Eq_chord"] >= 0.01]["is_a_file"].dropna())
    names = sorted(is0 | s1c | s1h | hi)
    with open(out_list, "w") as f:
        for nm in names:
            f.write(nm + "\n")
    print(f"Wrote {len(names)} target IS filenames to {out_list}")


def pack_feats(raw_dir, feat_dir, list_path, out_npz):
    here = os.path.dirname(os.path.abspath(__file__))
    if here not in sys.path:
        sys.path.insert(0, here)
    import compute_nu_exact as cne

    names = [line.strip() for line in open(list_path) if line.strip()]
    packed = {}
    tot_ok = 0
    tot_act = 0
    for idx, nm in enumerate(names):
        fp = os.path.join(feat_dir, nm.replace(".bin", ".npz"))
        if not os.path.exists(fp):
            raise FileNotFoundError(f"Missing extracted feature file: {fp}")
        d = np.load(fp, allow_pickle=False)
        for k in BUNDLE_KEYS:
            if k in d:
                packed[f"{nm}::{k}"] = d[k]
        if "nu_exact" in d:
            packed[f"{nm}::nu_exact"] = d["nu_exact"]
            if "in_hull_ok" in d and "in_hull_n" in d:
                packed[f"{nm}::in_hull_ok"] = d["in_hull_ok"]
                packed[f"{nm}::in_hull_n"] = d["in_hull_n"]
                tot_ok += int(d["in_hull_ok"])
                tot_act += int(d["in_hull_n"])
        else:
            nu, ok, na = cne.compute_nu_exact_for_is(
                d["r"], d["sig"], float(d["L"]), d["active"].astype(bool)
            )
            packed[f"{nm}::nu_exact"] = nu
            packed[f"{nm}::in_hull_ok"] = np.array(ok, dtype=np.int32)
            packed[f"{nm}::in_hull_n"] = np.array(na, dtype=np.int32)
            tot_ok += ok
            tot_act += na
        if (idx + 1) % 50 == 0 or (idx + 1) == len(names):
            print(f"  packed {idx + 1}/{len(names)}", flush=True)
    os.makedirs(os.path.dirname(os.path.abspath(out_npz)), exist_ok=True)
    np.savez_compressed(out_npz, **packed)
    if tot_act > 0:
        print(f"Wrote {out_npz} ({len(names)} ISs, exact nu_cone in_hull={tot_ok}/{tot_act})")
    else:
        print(f"Wrote {out_npz} ({len(names)} ISs)")


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    p1 = sub.add_parser("merge")
    p1.add_argument("raw_dir")
    p1.add_argument("out_csv")
    p2 = sub.add_parser("list-is")
    p2.add_argument("csv_path")
    p2.add_argument("out_list")
    p3 = sub.add_parser("pack-feats")
    p3.add_argument("raw_dir")
    p3.add_argument("feat_dir")
    p3.add_argument("list_path")
    p3.add_argument("out_npz")
    args = ap.parse_args()
    if args.cmd == "merge":
        merge_catalog(args.raw_dir, args.out_csv)
    elif args.cmd == "list-is":
        list_target_is(args.csv_path, args.out_list)
    elif args.cmd == "pack-feats":
        pack_feats(args.raw_dir, args.feat_dir, args.list_path, args.out_npz)


if __name__ == "__main__":
    main()

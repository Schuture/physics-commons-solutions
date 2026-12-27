#!/usr/bin/env python3
"""Print all convergence tables (N=256..2000, dt, ftol, cutoff/smoothing, IPL6 rc) for PC-004134."""
import os
import sys
import pandas as pd

data_dir = sys.argv[1] if len(sys.argv) > 1 else "submission/PC-004134/data"
conv_dir = os.path.join(data_dir, "conv")

def read_row(path, T_target, tol=0.05):
    if not os.path.exists(path) or os.path.getsize(path) < 100:
        return None
    df = pd.read_csv(path, comment="#")
    if df.empty:
        return None
    idx = (df["T"] - T_target).abs().idxmin()
    if abs(df.loc[idx, "T"] - T_target) > tol:
        return None
    return df.loc[idx]

print("=== TABLE C1: SYSTEM-SIZE CONVERGENCE N = 256 -> 500 -> 1000 -> 2000 ===")
print("-- KA_LJ NVT (rho=1.20, T=0.56) --")
for N, rel in [(256, "KA_LJ_NVT_r120_N256_summary.csv"),
               (500, "conv/KA_LJ_NVT_N500_summary.csv"),
               (1000,"conv/KA_LJ_NVT_N1000_summary.csv"),
               (2000,"conv/KA_LJ_NVT_N2000_fast_summary.csv")]:
    r = read_row(os.path.join(data_dir, rel), 0.56)
    if r is not None:
        print(f"  N={N:4d} | T={r['T']:.2f} | epot={r['epot']:+.4f} e_IS={r['e_IS']:+.4f} | G_B={r['G_born_IS']:.3f} G_NA={r['G_NA_IS']:.3f} G_IS={r['G_IS']:.3f}±{r['G_IS_err']:.3f} | G_pl={r['G_pl']:.3f}±{r['G_pl_err']:.3f} | s_harm={r['s_harm']:.4f} | n_neg={int(r['n_neg_tot'])}")

print("-- IPL12 NVT (rho=1.20, T=0.74 / 0.65 / 0.86) --")
for T_chk, rows in [
    (0.74, [(256, "IPL12_NVT_r120_N256_summary.csv"), (500, "conv/IPL12_NVT_N500_summary.csv"), (2000, "conv/IPL12_NVT_N2000_fast_summary.csv")]),
    (0.65, [(256, "IPL12_NVT_r120_N256_summary.csv"), (1000, "conv/IPL12_NVT_N1000_summary.csv"), (2000, "conv/IPL12_NVT_N2000_summary.csv")]),
    (0.86, [(256, "IPL12_NVT_r120_N256_summary.csv"), (500, "conv/IPL12_NVT_N500_summary.csv"), (1000, "conv/IPL12_NVT_N1000_summary.csv"), (2000, "conv/IPL12_NVT_N2000_summary.csv")]),
]:
    print(f"  [T ~ {T_chk:.2f}]")
    for N, rel in rows:
        r = read_row(os.path.join(data_dir, rel), T_chk)
        if r is not None:
            print(f"    N={N:4d} (T={r['T']:.2f}) | e_IS={r['e_IS']:+.4f} | G_B={r['G_born_IS']:.3f} G_NA={r['G_NA_IS']:.3f} G_IS={r['G_IS']:.3f}±{r['G_IS_err']:.3f} | G_pl={r['G_pl']:.3f}±{r['G_pl_err']:.3f} | s_harm={r['s_harm']:.4f} | n_neg={int(r['n_neg_tot'])}")

print("\n=== TABLE C2: TIMESTEP (dt) & QUENCH TOLERANCE (ftol) CONVERGENCE (KA_LJ N=256, rho=1.20) ===")
for tag, fn in [("dt=0.002 (matched t)", "KA_LJ_dt0.002_matched_summary.csv"),
                ("dt=0.004 (baseline)",  "KA_LJ_dt0.004_summary.csv"),
                ("dt=0.006",             "KA_LJ_dt0.006_summary.csv"),
                ("ftol=1e-9",            "KA_LJ_ftol1e-9_summary.csv"),
                ("ftol=1e-11 (baseline)","KA_LJ_ftol1e-11_summary.csv"),
                ("ftol=1e-13",           "KA_LJ_ftol1e-13_summary.csv")]:
    r = read_row(os.path.join(conv_dir, fn), 0.64)
    if r is not None:
        print(f"  {tag:22s} | T=0.64 | epot={r['epot']:+.4f} e_IS={r['e_IS']:+.4f} | G_B={r['G_born_IS']:.3f} G_NA={r['G_NA_IS']:.3f} G_IS={r['G_IS']:.3f} | s_harm={r['s_harm']:.4f} | NVE_dE={r['nve_dE']:.1e} | n_neg={int(r['n_neg_tot'])}")

print("\n=== TABLE C3: CUTOFF & SMOOTHING CONVERGENCE ===")
for tag, rel, T_chk in [
    ("KA_LJ C2 (rc=2.5)",   "KA_LJ_NVT_r120_N256_summary.csv",   0.56),
    ("KA_LJ_SF C1 (rc=2.5)","conv/KA_LJ_SF_N256_summary.csv",    0.56),
    ("IPL6 N=500 rc=2.5",   "conv/IPL6_N500_rc25_summary.csv",   0.20),
    ("IPL6 N=500 rc=3.2",   "conv/IPL6_N500_rc32_summary.csv",   0.20),
]:
    r = read_row(os.path.join(data_dir, rel), T_chk)
    if r is not None:
        extra = ""
        if "IPL6" in tag:
            pred = (6.0 * 3.0 / 15.0) * r["rho"] * r["e_IS"]
            extra = f" | GB/(1.2*u)={r['G_born_IS']/pred:.4f}"
        print(f"  {tag:22s} | T={r['T']:.2f} | e_IS={r['e_IS']:+.4f} | G_B={r['G_born_IS']:.3f} G_NA={r['G_NA_IS']:.3f} G_IS={r['G_IS']:.3f} | s_harm={r['s_harm']:.4f}{extra}")

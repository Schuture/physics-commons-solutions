#!/usr/bin/env python3
"""Print exact, machine-verified Markdown summary tables from PC-004469 CSV outputs."""
import os, json
import numpy as np
import pandas as pd

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(BASE, "data")

def load(pref):
    return {s: pd.read_csv(f"{DATA}/{pref}_{s}.csv")
            for s in ["summary", "IS", "Sk"] if os.path.exists(f"{DATA}/{pref}_{s}.csv")}

def fmt_pm(val, se, dec=2):
    if not np.isfinite(val): return "—"
    return f"{val:.{dec}f} ± {se:.{dec}f}"

print("## T-SCAN AT N=1000 (IPL12 rho=1, Tg=0.070, Ns=32, Nc=8, tw=60)")
d1k = load("fss_ipl_Tg0070_N1000")
df, dis, sk = d1k["summary"], d1k["IS"], d1k["Sk"]
tw = df["tw"].max()
for T in sorted(df["T"].unique(), reverse=True):
    sub = df[np.isclose(df["T"], T) & np.isclose(df["tw"], tw)]
    r = {int(row["mask_id"]): row for _, row in sub.iterrows()}
    isr = dis[np.isclose(dis["T"], T)].iloc[0]
    skr = sk[np.isclose(sk["T"], T) & np.isclose(sk["tw"], tw)].sort_values("k").iloc[0]
    vib_s = fmt_pm(isr["vib_chi_qT"], isr["vib_chi_qT_se"]) if isr["vib_chi_qT"] > 0 else "—"
    print(f"| {T:g} | {r[0]['Delta']:.3e} | {r[0]['dAB']:.3e} | {r[4]['dAB']:.3e} | "
          f"{fmt_pm(r[0]['chi_qT_tot'], r[0]['chi_qT_tot_se'])} | {r[1]['chi_qT_tot']:.2f} | "
          f"{r[2]['chi_qT_tot']:.2f} | {fmt_pm(r[3]['chi_qT_tot'], r[3]['chi_qT_tot_se'])} | "
          f"{fmt_pm(r[4]['chi_qT_tot'], r[4]['chi_qT_tot_se'])} | {r[0]['chi_d_tot']:.2f} | {vib_s} | {skr['Sq_m0']:.2f} / {skr['Sq_m3']:.2f} |")

print("\n## 5-SIZE FSS AT T=0.0001 (IPL12 rho=1, Tg=0.070)")
with open(f"{DATA}/master_analysis.json") as f:
    ma = json.load(f)
for r in ma["fss_table"]:
    print(f"| {r['N']} | {r['L']:.2f} | {r['u_parent']:.5f} | {r['Fs_parent']:.3f} | "
          f"{fmt_pm(r['chi_qT_m0'], r['chi_qT_m0_se'], 1)} | {r['chi_qT_m1']:.1f} | "
          f"{fmt_pm(r['chi_qT_m3'], r['chi_qT_m3_se'])} | {fmt_pm(r['chi_qT_m4'], r['chi_qT_m4_se'])} | "
          f"{fmt_pm(r['chi_d_m0'], r['chi_d_m0_se'])} | {fmt_pm(r['vib_chi_qT'], r['vib_chi_qT_se'])} | "
          f"{fmt_pm(r['chi_harm_T003'], r['chi_harm_T003_se'])} | {fmt_pm(r['R_vib'], r['R_vib_se'], 3)} | "
          f"{r['frac_same_IS']:.3f} | {r['frac_ext_IS']:.3f} | {r['PAB_diff']:.1f} |")

print("\n## EXTRA DATASETS AVAILABLE ON DISK:")
for pref in ["deep_ipl_Tg0062_N1000", "ctrl_wca085_N500", "ctrl_wca085_N1000", "ctrl_wca085_N2000",
             "ctrl_wca110_N1000", "aging_ipl_Tg0070_T00001_N1000",
             "conv_ipl_direct_N500", "conv_ipl_dt0005_N500", "conv_ipl_berendsen_N500",
             "conv_ipl_langevin_N500", "conv_ipl_allN_N500", "conv_ipl_k30_N500", "conv_ipl_k40_N500"]:
    fn = f"{DATA}/{pref}_summary.csv"
    if not os.path.exists(fn): continue
    d = load(pref)
    df, dis, sk = d["summary"], d["IS"], d["Sk"]
    Tmin = df["T"].min(); twm = df["tw"].max()
    sub = df[np.isclose(df["T"], Tmin) & np.isclose(df["tw"], twm)]
    r = {int(row["mask_id"]): row for _, row in sub.iterrows()}
    isr = dis[np.isclose(dis["T"], Tmin)].iloc[0]
    skr = sk[np.isclose(sk["T"], Tmin) & np.isclose(sk["tw"], twm)].sort_values("k").iloc[0]
    print(f"| {pref} | N={int(r[0]['N'])} Tg={r[0]['Tg']:g} T={Tmin:g} tw={twm:g} | u={r[0]['u_parent']:.5f} Fs={r[0]['Fs_parent']:.3f} | "
          f"qT[0/1/3/4]={r[0]['chi_qT_tot']:.1f}±{r[0]['chi_qT_tot_se']:.1f} / {r[1]['chi_qT_tot']:.1f} / "
          f"{r[3]['chi_qT_tot']:.2f}±{r[3]['chi_qT_tot_se']:.2f} / {r[4]['chi_qT_tot']:.2f}±{r[4]['chi_qT_tot_se']:.2f} | "
          f"d[0]={r[0]['chi_d_tot']:.2f} | vib={isr['vib_chi_qT']:.2f}±{isr['vib_chi_qT_se']:.2f} | "
          f"same/loc/ext={isr['frac_same_IS']:.3f}/{isr['frac_loc_IS']:.3f}/{isr['frac_ext_IS']:.3f} PAB={isr['PAB_diff']:.1f} | Sq[0/3]={skr['Sq_m0']:.2f}/{skr['Sq_m3']:.2f} |")

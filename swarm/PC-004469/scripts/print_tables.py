#!/usr/bin/env python3
"""Print machine-verified Markdown summary tables from PC-004469 CSV and JSON outputs."""
import os, json
import numpy as np

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(BASE, "data")

with open(f"{DATA}/master_analysis.json") as f:
    ma = json.load(f)


def fmt_pm(val, se, dec=2):
    if val is None or not np.isfinite(val):
        return "—"
    return f"{val:.{dec}f} ± {se:.{dec}f}"


print("## 1. ORIGINAL FSS AUDIT (Review Points 1 & 2)")
print("| N | N_act | tw | u_parent | Nkept(r=3.5) (%) | chi_qT(m=0) | chi_qT(r=2.5) | chi_qT(r=3.5) | ismask(0.05,2.5) | ismask Nkept (%) | ismask/unmask | vib_chi_qT | PAB_diff |")
for r in ma.get("original_fss_audit", []):
    print(f"| {r['N']} | {r['N_act']} | {r['tw']:.0f} | {r['u_parent']:.5f} | "
          f"{r['Nkept_m4']:.1f} ({r['kept_pct_m4']:.1f}%) | {fmt_pm(r['chi_qT_m0'], r['chi_qT_m0_se'], 1)} | "
          f"{fmt_pm(r['chi_qT_m3'], r['chi_qT_m3_se'], 1)} | {fmt_pm(r['chi_qT_m4'], r['chi_qT_m4_se'], 2)} | "
          f"{fmt_pm(r['ismask_chi_qT'], r['ismask_chi_qT_se'], 1)} | {r['ismask_Nkept']:.1f} ({r['ismask_kept_pct']:.1f}%) | "
          f"{100*r['ismask_to_unmask_ratio']:.1f}% | {fmt_pm(r['vib_chi_qT'], r['vib_chi_qT_se'], 2)} | {r['PAB_diff']:.1f} |")

print("\n## 2. MATCHED-PROTOCOL IPL12 FSS (FIXED eq=1000, harv=400, tw=40, Nc=6, T=1e-4)")
print("| N | u_parent | max|F_IS| | unmask chi_qT | ismask(0.05,2.5) (kept%) | elsub P<=40 (kept%) | elsub P<=25 | elsub R^2 med/mean | vib chi_qT | harm(0.03) | R_el(P<=40) | R_vib | Sk_el/Sk_harm |")
for r in ma.get("matched_fss_table", []):
    print(f"| {r['N']} | {r['u_parent']:.5f} | {r['fire_maxF']:.1e} ({100*r['fire_conv_frac']:.0f}%) | "
          f"{fmt_pm(r['chi_qT_m0'], r['chi_qT_m0_se'], 1)} | {fmt_pm(r['ismask_chi_qT'], r['ismask_chi_qT_se'], 1)} ({r['ismask_kept_pct']:.1f}%) | "
          f"{fmt_pm(r['elsub_P40_chi_qT'], r['elsub_P40_chi_qT_se'], 2)} ({r['elsub_kept_pct']:.1f}%) | "
          f"{fmt_pm(r['elsub_chi_qT'], r['elsub_chi_qT_se'], 2)} | "
          f"{100*r['elsub_R2_med']:.2f}% / {100*r['elsub_R2_mean']:.2f}% | "
          f"{fmt_pm(r['vib_chi_qT'], r['vib_chi_qT_se'], 2)} | {fmt_pm(r['chi_harm_T003'], r['chi_harm_T003_se'], 2)} | "
          f"{fmt_pm(r['R_elsub_P40'], r['R_elsub_P40_se'], 3)} | {fmt_pm(r['R_vib'], r['R_vib_se'], 3)} | "
          f"{r['Sk_elsub_kmin']:.2f} / {r['Sq_kmin_T003']:.2f} |")

print("\n## 3. CLUSTER STATISTICS & CLONE-SYMMETRIC CLUSTER-FLIP CORRELATIONS (Review Round 2 Point 1)")
print("| N | PAB_diff | <M_loc> | <K_site> | Fano_in | Fano_tot | chi_site_th | chi_site_w | dchi(R<=4) | dchi(R>4) | C_site(R>4) | S_site(kmin) | S_cc(kmin) | fnl_far |")
cc_all = ma.get("cluster_correlations", {})
for r in ma.get("matched_fss_table", []):
    cc = cc_all.get(str(r["N"]), {})
    print(f"| {r['N']} | {r['PAB_diff']:.2f} | {r['Mloc_mean']:.2f} | {r.get('sym_nsites', np.nan):.2f} | "
          f"{fmt_pm(r['Fano_in'], r.get('Fano_in_se', np.nan), 3)} | {fmt_pm(r['Fano_tot'], r.get('Fano_tot_se', np.nan), 3)} | "
          f"{fmt_pm(r.get('chi_site_th'), r.get('chi_site_th_se'), 3)} | {fmt_pm(r.get('chi_site_w'), r.get('chi_site_w_se'), 3)} | "
          f"{fmt_pm(r.get('dchi_site_short'), r.get('dchi_site_short_se'), 3)} | {fmt_pm(r.get('dchi_site_long'), r.get('dchi_site_long_se'), 3)} | "
          f"{fmt_pm(r.get('C_site_rho_long'), r.get('C_site_rho_long_se'), 3)} | "
          f"{fmt_pm(r.get('S_site_kmin'), r.get('S_site_kmin_se'), 3)} | "
          f"{fmt_pm(cc.get('Scc_kmin'), cc.get('Scc_kmin_se'), 3)} | {r.get('fnl_far_rms', np.nan):.2e} |")

print("\n## 4. MATCHED-PROTOCOL WCA phi=0.85 POSITIVE CONTROL (tw=300)")
for N_str, w in sorted(ma.get("wca_matched_control", {}).items(), key=lambda kv: int(kv[0])):
    print(f"| WCA 0.85 N={w['N']} | unmask={fmt_pm(w['chi_qT_m0'], w['chi_qT_m0_se'], 1)} | "
          f"elsub(P<=25)={fmt_pm(w['elsub_chi_qT'], w['elsub_chi_qT_se'], 1)} | "
          f"elsub(P<=40)={fmt_pm(w['elsub_P40_chi_qT'], w['elsub_P40_chi_qT_se'], 1)} | "
          f"kept={w['elsub_kept_pct']:.1f}% R2_med={100*w['elsub_R2_med']:.1f}% | "
          f"vib={fmt_pm(w['vib_chi_qT'], w['vib_chi_qT_se'], 1)} | "
          f"fext(>25/>40)={w['fext_clus_P25']:.3f}/{w['fext_clus_P40']:.3f} | clus_Pmax={w['clus_P_max']:.1f} | PAB={w['PAB_diff']:.1f} |")

print("\n## 5. IS-MASK (d_cut, r_excl) TRADEOFF AT N=1000 (T=1e-4)")
for row in ma.get("ismask_scan", {}).get("1000", []):
    print(f"| d={row['d_cut']:.2f} r={row['r_excl']:.1f} | chi_qT={fmt_pm(row['chi_qT'], row['chi_qT_se'], 1)} | "
          f"Nkept={row['Nkept']:.1f} ({100*row['Nkept']/500:.1f}%) | valid={100*row['valid_pair_frac']:.0f}% | "
          f"dIS_kept={row['mean_dIS_kept']:.2e} | nCore={row['mean_nCore']:.1f} |")

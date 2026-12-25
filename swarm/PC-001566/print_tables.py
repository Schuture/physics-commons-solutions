#!/usr/bin/env python3
"""Print exact verified convergence, physics, FP-echo, and scaling tables from summary.json."""
import json
import os
import numpy as np

DATA_DIR = "submission/PC-001566/data"
with open(os.path.join(DATA_DIR, "summary.json")) as f:
    S = json.load(f)


def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-30)


def l2_ff(name_a, name_b, key="ST_avg"):
    pa = os.path.join(DATA_DIR, f"{name_a}_ff.npz")
    pb = os.path.join(DATA_DIR, f"{name_b}_ff.npz")
    if not (os.path.exists(pa) and os.path.exists(pb)):
        return None
    da, db = np.load(pa), np.load(pb)
    return float(np.linalg.norm(da[key] - db[key]) / max(np.linalg.norm(db[key]), 1e-30))


print("=== PART A: CONVERGENCE AT L=1.0 um, w0=2.5 um ===")
groups = [
    ("vs c1_ref (eps_act/ret, sr)", "c1_ref",
     ["c1_eps1e-2", "c1_eps1e-3", "c1_eps1e-4", "c1_sr2", "c1_sr4"]),
    ("vs c1_Nk64 (Nk)", "c1_Nk64", ["c1_Nk16", "c1_sr2"]),
    ("vs c1_M24 (M_lin)", "c1_M24", ["c1_M8", "c1_sr2", "c1_M16"]),
    ("vs c1_dr50 (dr)", "c1_dr50", ["c1_dr200", "c1_sr2"]),
    ("vs c1_dz5 (dz)", "c1_dz5", ["c1_dz20", "c1_sr2"]),
    ("vs c1_dt10 (dt)", "c1_dt10", ["c1_sr2", "c1_dt14"]),
    ("vs c1_Rmax14 (Rmax)", "c1_Rmax14", ["c1_sr2"]),
]
for title, ref_k, ks in groups:
    if ref_k not in S or "hT" not in S[ref_k]:
        continue
    rT, rR = S[ref_k]["hT"], S[ref_k]["hR"]
    print(f"\n-- {title} [ref={ref_k}: wall={S[ref_k]['meta']['wall_s']:.1f}s sbe={S[ref_k]['meta']['sbe_wall_s']:.1f}s rss={S[ref_k]['meta']['peak_rss_mb']:.1f}MB R={S[ref_k]['meta']['R_frac']:.5f} T={S[ref_k]['meta']['T_frac']:.5f} Abs={S[ref_k]['meta']['AbsRem_frac']:.5f}]")
    print("  case         | wall_s  sbe_s  rss_MB |   T_H1     T_H3     T_H5     T_H7     T_H9   |   R_H1     R_H3     R_H5     R_H7")
    for k in ks:
        if k not in S or "hT" not in S[k]:
            continue
        m = S[k]["meta"]
        tvals = " ".join(f"{rel(S[k]['hT'][h]['U_J'], rT[h]['U_J']):8.2e}" for h in ("1", "3", "5", "7", "9"))
        rvals = " ".join(f"{rel(S[k]['hR'][h]['U_J'], rR[h]['U_J']):8.2e}" for h in ("1", "3", "5", "7"))
        print(f"  {k:12s} | {m['wall_s']:6.1f} {m['sbe_wall_s']:6.1f} {m['peak_rss_mb']:6.1f} | {tvals} | {rvals}")

print("\n=== MOVING-WINDOW & FABRY-PEROT ECHO AT L=10 um, w0=2.5 um (vs static conv_mw_ref_L10) ===")
if "conv_mw_ref_L10" in S:
    ref = S["conv_mw_ref_L10"]
    print(f"  REF conv_mw_ref_L10: wall={ref['meta']['wall_s']:.1f}s sbe={ref['meta']['sbe_wall_s']:.1f}s rss={ref['meta']['peak_rss_mb']:.1f}MB R={ref['meta']['R_frac']:.5f} T={ref['meta']['T_frac']:.5f} Rad={ref['meta']['Rad_frac']:.2e} Abs={ref['meta']['AbsRem_frac']:.5f}")
    for k in ("conv_wmw_11.0", "siA_w25_L10_fp"):
        if k not in S:
            continue
        m = S[k]["meta"]
        print(f"  {k}: wall={m['wall_s']:.1f}s sbe={m['sbe_wall_s']:.1f}s rss={m['peak_rss_mb']:.1f}MB sh={m['n_shifts_fwd']}/{m['n_shifts_bwd']} R={m['R_frac']:.5f} (dR={m['R_frac']-ref['meta']['R_frac']:+.5f}, {rel(m['R_frac'], ref['meta']['R_frac']):.3%}) T={m['T_frac']:.5f} (dT={rel(m['T_frac'], ref['meta']['T_frac']):.3%}) Abs={m['AbsRem_frac']:.5f} red={m['sbe_cell_reduction']:.1f}x fpE={m['E_R_fp_echo_J']:.3e}")
        for h in ("1", "3", "5", "7", "9"):
            r_u = S[k]["hR"][h]["U_J"]; rr_u = ref["hR"][h]["U_J"]
            t_u = S[k]["hT"][h]["U_J"]; rt_u = ref["hT"][h]["U_J"]
            print(f"    H{h}: R={r_u:.3e} (rel {rel(r_u,rr_u):.2%}, qc={S[k]['hR'][h]['q_centroid']:.2f} vs {ref['hR'][h]['q_centroid']:.2f}, div={S[k]['hR'][h]['theta_rms_deg']:.1f} vs {ref['hR'][h]['theta_rms_deg']:.1f}d) | "
                  f"T={t_u:.3e} (rel {rel(t_u,rt_u):.2%}, qc={S[k]['hT'][h]['q_centroid']:.2f} vs {ref['hT'][h]['q_centroid']:.2f}, div={S[k]['hT'][h]['theta_rms_deg']:.1f} vs {ref['hT'][h]['theta_rms_deg']:.1f}d)")

print("\n=== PHYSICS TABLE: w0=5.0 um & w0=2.5 um ===")
for k in ("nl_L1_fix", "siA_w5_L0.05", "nl_L1_strong", "siA_w5_L5.0", "siB_w5_L1.0", "siB_w5_L5.0",
          "c1_sr2", "conv_ref_L5", "conv_mw_ref_L10", "conv_wmw_11.0", "siA_w25_L10_fp", "siA_w25_L20.0", "siA_w25_L50.0"):
    if k not in S or "hT" not in S[k]:
        continue
    m = S[k]["meta"]
    pR = rel(S[k]["Parseval_R_ang"], S[k]["Parseval_R_nf"])
    pT = rel(S[k]["Parseval_T_ang"], S[k]["Parseval_T_nf"])
    print(f"\n[{k}] mdl={m['model']} w0={m['w0_um']} L={m['L_um']} E0={m['E0_Vm']:.2e} wall={m['wall_s']:.1f}s sbe={m['sbe_wall_s']:.1f}s rss={m['peak_rss_mb']:.1f}MB sh={m['n_shifts_fwd']}/{m['n_shifts_bwd']} red={m.get('sbe_cell_reduction',0):.1f}x")
    print(f"  R={m['R_frac']:.5f} T={m['T_frac']:.5f} Rad={m['Rad_frac']:.2e} Abs={m['AbsRem_frac']:.5f} Parseval(R={pR:.3%}, T={pT:.3%})")
    for h in ("1", "3", "5", "7", "9", "11"):
        r = S[k]["hR"].get(h, {}); t = S[k]["hT"].get(h, {})
        print(f"  H{int(h):2d}: R={r.get('U_J',0):.3e} qc={r.get('q_centroid',0):5.2f} th1e2={r.get('theta_1e2_deg',0):5.1f} thrms={r.get('theta_rms_deg',0):4.1f} | "
              f"T={t.get('U_J',0):.3e} qc={t.get('q_centroid',0):5.2f} th1e2={t.get('theta_1e2_deg',0):5.1f} thrms={t.get('theta_rms_deg',0):4.1f}")

print("\n=== SCALING TABLE (w0=2.5 um, dr=100, dz=10, Nk=32) ===")
for k in ("c1_ref", "scale_naive_L2.0", "conv_ref_L5", "scale_ms4_L1.0", "scale_ms4_L2.0", "scale_ms4_L5.0", "conv_wmw_11.0", "siA_w25_L10_fp", "siA_w25_L20.0", "siA_w25_L50.0"):
    if k not in S:
        continue
    m = S[k]["meta"]
    print(f"  {k:17s} | L={m['L_um']:4.1f} M={m['M_lin']:2d} sr={m['sr']} mw={m['use_mw']} sv={int(os.path.exists(f'.tmp/pc1566/{k}_obsR.bin'))} | "
          f"Nt={m['Nt']:5d} Nz={m['Nz_win']:4d}/{m['Nz_glob']:4d} | wall={m['wall_s']:6.2f}s sbe={m['sbe_wall_s']:6.2f}s rss={m['peak_rss_mb']:5.1f}MB "
          f"pk={m['peak_sbe_slots']:5d} mn={m['mean_sbe_slots']:7.1f} red={m['sbe_cell_reduction']:4.1f}x naive={m['naive_sbe_cells']:6d} mwLoss={m['E_mw_left_loss_J']/m['E_in_J']:.2e}")

# Power-law fits
def fit_slope(keys):
    pts = [(S[k]["meta"]["L_um"], S[k]["meta"]["wall_s"], S[k]["meta"]["sbe_wall_s"], S[k]["meta"]["peak_rss_mb"]) for k in keys if k in S]
    if len(pts) < 2:
        return None
    L = np.array([p[0] for p in pts]); W = np.array([p[1] for p in pts]); Sb = np.array([p[2] for p in pts]); M = np.array([p[3] for p in pts])
    pw = np.polyfit(np.log(L), np.log(W), 1)
    ps = np.polyfit(np.log(L), np.log(Sb), 1)
    pm = np.polyfit(np.log(L), np.log(M), 1)
    return pw, ps, pm, pts

for label, ks in [
    ("naive exact M=12 (L=1,2)", ["c1_ref", "scale_naive_L2.0"]),
    ("naive L=1,2,5 (L=5 M=16)", ["c1_ref", "scale_naive_L2.0", "conv_ref_L5"]),
    ("ms4 L=1,2,5 (save=0)", ["scale_ms4_L1.0", "scale_ms4_L2.0", "scale_ms4_L5.0"]),
    ("ms4 L=1,2,5,20,50", ["scale_ms4_L1.0", "scale_ms4_L2.0", "scale_ms4_L5.0", "siA_w25_L20.0", "siA_w25_L50.0"]),
    ("ms4 MW L=20,50", ["siA_w25_L20.0", "siA_w25_L50.0"]),
    ("ms4 MW L=10fp,20,50", ["siA_w25_L10_fp", "siA_w25_L20.0", "siA_w25_L50.0"]),
]:
    res = fit_slope(ks)
    if res:
        pw, ps, pm, _ = res
        print(f"  FIT {label:28s}: wall ~ L^{pw[0]:.3f} (extrap 50um={np.exp(pw[1])*50**pw[0]:.0f}s), sbe ~ L^{ps[0]:.3f} (50um={np.exp(ps[1])*50**ps[0]:.0f}s), rss ~ L^{pm[0]:.3f}")
        # Also extrapolate static to 50 um using quadratic reference if appropriate
        if label.startswith("naive"):
            print(f"     at L=5um: {np.exp(pw[1])*5**pw[0]:.0f}s; at L=50um: {np.exp(pw[1])*50**pw[0]/3600:.2f} h")

print("\n=== L=50 um EXIT-FACET BOOST & NOISE FLOOR CHECK ===")
p50 = os.path.join(DATA_DIR, "siA_w25_L50.0_axial.npz")
if os.path.exists(p50):
    d = np.load(p50)
    z, ex = d["z_um"], d["peak_Ex"]
    m_mid = (z >= 47.0) & (z <= 49.0)
    m_end = (z >= 49.5) & (z <= 50.0)
    print(f"  L=50 um: mean_pre_exit(47-49um)={np.mean(ex[m_mid]):.3e}, min_pre={np.min(ex[m_mid]):.3e}, max_exit(49.5-50um)={np.max(ex[m_end]):.3e}")
p50f = os.path.join(DATA_DIR, "siA_w25_L50.0_ff.npz")
if os.path.exists(p50f):
    d = np.load(p50f)
    q = d["q"]
    for side, arr in [("R", d["SR_avg"]), ("T", d["ST_avg"])]:
        prof = np.max(arr, axis=1)
        m_fl = (q >= 11.5) & (q <= 12.5)
        fl = float(np.median(prof[m_fl])) if np.any(m_fl) else 0.0
        peaks = {h: float(np.max(prof[(q >= h - 0.35) & (q <= h + 0.35)])) for h in (1, 3, 5, 7, 9, 11)}
        print(f"  L=50 um {side} peak vs floor(11.5-12.5): floor={fl:.2e}; " + ", ".join(f"H{h}={v:.2e} ({v/max(fl,1e-40):.1e}x)" for h, v in peaks.items()))

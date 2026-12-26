"""Supplemental fast analysis (runs in ~30s):
  1. Summarize ALL 80 matched weak-1PT models (sharp + smooth) from matched_families_results.json.
  2. Proper thermal shock-heating test (Gamma_th=1.6, 1.75, 2.0; e_th=0, 20, 35 MeV/b) on
     robustly-cored n_on=3.35 n0 matched weak-1PTs across cs2 = 0.55, 0.70, 0.85!
  3. Test low-n_on (pre-merger) stiff-quark 1PTs (n_on in [1.8, 2.8] n0): can they match BOTH
     Lambda(1.35) AND df2(2.50)<0 AND df2(2.70)=+55 Hz?
  4. Test M_tot = 2.75 M_sun (Huang+22 M1.375, df2=+30 Hz) AND check SFHo baseline robustness
     (using BB25's alternative -119.2 Hz/km slope sensitivity check!).
"""
import json
import os
import sys
import numpy as np

sys.path.insert(0, os.path.join("submission", "PC-005333", "code"))
from eos_and_tov import (
    N0_FM3, load_compose_eos, build_css_1pt_eos, build_thermal_eos_with_shift,
    solve_tov_sequence, find_star_by_mass, solve_radial_f0_hz,
)

DATA_DIR = os.path.join("submission", "PC-005333", "data")
d = json.load(open(os.path.join(DATA_DIR, "matched_families_results.json")))
alpha = d["proxy_fit"]["alpha_M"]
slope = d["proxy_fit"]["slope_Hz_per_km"]
Meff = d["proxy_fit"]["Meff_match_Msun"]
q_ref = d["refs"]["QHC19B"]
t_ref = d["refs"]["Togashi"]

print("=== 1. FULL SUMMARY OF ALL MATCHED WEAK-1PT MODELS (M_tot=2.70, df2~+55 Hz) ===")
for lbl, arr in [("SHARP MAXWELL", d["matched_sharp"]), ("SMOOTH GIBBS-LIKE", d["matched_smooth"])]:
    print(f"\n  {lbl} (N={len(arr)}):")
    df2_lo = np.array([h["df2_lo_Hz"] for h in arr])
    df2_hi = np.array([h["df2_hi_Hz"] for h in arr])
    mmax = np.array([h["M_max"] for h in arr])
    mth = np.array([h["M_thres"] for h in arr])
    f0r = np.array([h["f0_eff_rapid_Hz"] for h in arr if np.isfinite(h["f0_eff_rapid_Hz"])])
    f0s = np.array([h["f0_eff_slow_Hz"] for h in arr if np.isfinite(h["f0_eff_slow_Hz"])])
    print(f"    n_on/n0   : [{min(h['n_on_n0'] for h in arr):.2f}, {max(h['n_on_n0'] for h in arr):.2f}]")
    print(f"    dn/n0     : [{min(h['dn_n0'] for h in arr):.3f}, {max(h['dn_n0'] for h in arr):.3f}]")
    print(f"    cs2_q     : [{min(h['cs2_q'] for h in arr):.2f}, {max(h['cs2_q'] for h in arr):.2f}]")
    print(f"    M_max     : [{mmax.min():.3f}, {mmax.max():.3f}] (QHC19B={q_ref['M_max']:.3f})")
    print(f"    M_thres   : [{mth.min():.3f}, {mth.max():.3f}] (QHC19B={q_ref['M_thres']:.3f})")
    print(f"    df2(2.50) : [{df2_lo.min():+.1f}, {df2_lo.max():+.1f}] Hz  (QHC19B NR=-57, proxy=-15)")
    print(f"    df2(2.75) : [{df2_hi.min():+.1f}, {df2_hi.max():+.1f}] Hz  (QHC19B NR=+30, proxy=+24)")
    print(f"    f0_rapid  : [{f0r.min():.0f}, {f0r.max():.0f}] Hz  (QHC19B={q_ref['f0_eff_Hz']:.0f}, Tog={t_ref['f0_eff_Hz']:.0f})")
    print(f"    f0_slow   : [{f0s.min():.0f}, {f0s.max():.0f}] Hz")
    print(f"    # with df2(2.50) < 0: {int(np.sum(df2_lo < 0))}/{len(arr)}")
    print(f"    # with |M_max - QHC19B| <= 0.03: {int(np.sum(np.abs(mmax - q_ref['M_max']) <= 0.03))}/{len(arr)}")
    # Print high-n_on examples (3.95, 4.10)
    hi = [h for h in arr if h["n_on_n0"] >= 3.90]
    for h in hi[:6]:
        print(f"      high-non: non={h['n_on_n0']:.2f} dn={h['dn_n0']:.3f} cs2={h['cs2_q']:.2f} Mmax={h['M_max']:.3f} "
              f"df2=({h['df2_lo_Hz']:+.1f},{h['df2_eff_Hz']:+.1f},{h['df2_hi_Hz']:+.1f}) f0_rap={h['f0_eff_rapid_Hz']:.0f} f0_slo={h['f0_eff_slow_Hz']:.0f}")

# Check Mmax <= 2.10 vs Mmax >= 2.15 dichotomy!
print("\n  Dichotomy by quark stiffness (SHARP MAXWELL):")
for cs in [0.40, 0.55, 0.70, 0.85, 1.00]:
    sub = [h for h in d["matched_sharp"] if abs(h["cs2_q"] - cs) < 1e-4]
    if not sub: continue
    f0r = [h["f0_eff_rapid_Hz"] for h in sub if np.isfinite(h["f0_eff_rapid_Hz"])]
    f0s = [h["f0_eff_slow_Hz"] for h in sub if np.isfinite(h["f0_eff_slow_Hz"])]
    mm = [h["M_max"] for h in sub]
    mt = [h["M_thres"] for h in sub]
    dl = [h["df2_lo_Hz"] for h in sub]
    print(f"    cs2={cs:.2f} (n={len(sub):2d}): Mmax=[{min(mm):.3f},{max(mm):.3f}] Mth=[{min(mt):.3f},{max(mt):.3f}] "
          f"df2_250=[{min(dl):+.0f},{max(dl):+.0f}] f0_rap=[{min(f0r):.0f},{max(f0r):.0f}] f0_slo=[{min(f0s):.0f},{max(f0s):.0f}]")

# === 2. THERMAL SHOCK-HEATING TEST ON n_on = 3.35 n0 MATCHED MODELS ===
tog = load_compose_eos(os.path.join(DATA_DIR, "eos", "Togashi"), name="Togashi")
q19b = load_compose_eos(os.path.join(DATA_DIR, "eos", "QHC19B"), name="QHC19B")
cands = [h for h in d["matched_sharp"] if abs(h["n_on_n0"] - 3.35) < 0.05]
print("\n=== 2. THERMAL SHOCK-HEATING TEST (n_on=3.35 n0, robustly cored!) ===")
th_out = []
for h in cands:
    hyb = build_css_1pt_eos(tog, h["n_on_n0"], h["dn_n0"], h["cs2_q"], smooth_width_n0=0.0)
    print(f"  Model non={h['n_on_n0']:.2f}, dn={h['dn_n0']:.3f}, cs2={h['cs2_q']:.2f} (Mmax={h['M_max']:.3f}):")
    for gth, sth in [(1.75, 0.0), (1.60, 20.0), (1.75, 20.0), (2.00, 20.0), (1.75, 35.0)]:
        q_e = q19b if sth == 0 else build_thermal_eos_with_shift(q19b, gth, sth)
        h_e = hyb if sth == 0 else build_thermal_eos_with_shift(hyb, gth, sth)
        t_e = tog if sth == 0 else build_thermal_eos_with_shift(tog, gth, sth)
        sq_q = solve_tov_sequence(q_e, nc_min_n0=1.2, nc_max_n0=10.0, n_pts=26, dr_max_km=0.09)
        sq_h = solve_tov_sequence(h_e, nc_min_n0=1.2, nc_max_n0=10.0, n_pts=26, dr_max_km=0.09)
        sq_t = solve_tov_sequence(t_e, nc_min_n0=1.2, nc_max_n0=10.0, n_pts=26, dr_max_km=0.09)
        sm_q = find_star_by_mass(q_e, Meff, dr_max_km=0.035, store_profile=True, seq=sq_q)
        sm_h = find_star_by_mass(h_e, Meff, dr_max_km=0.035, store_profile=True, seq=sq_h)
        sm_t = find_star_by_mass(t_e, Meff, dr_max_km=0.035, store_profile=True, seq=sq_t)
        f0_q = solve_radial_f0_hz(q_e, sm_q, conversion="rapid", dr_max_km=0.025)
        f0_h = solve_radial_f0_hz(h_e, sm_h, conversion="rapid", dr_max_km=0.025)
        f0_t = solve_radial_f0_hz(t_e, sm_t, conversion="rapid", dr_max_km=0.025)
        row = {"cs2_q": h["cs2_q"], "dn_n0": h["dn_n0"], "n_on_n0": h["n_on_n0"],
               "gamma_th": gth, "s_th_mev": sth, "f0_Tog": f0_t, "f0_QHC19B": f0_q, "f0_1PT": f0_h,
               "df0_1PT_minus_QHC": f0_h - f0_q, "dR_1PT_minus_QHC": sm_h.R_km - sm_q.R_km}
        th_out.append(row)
        print(f"    Gth={gth:.2f}, eth={sth:4.0f}: f0_19B={f0_q:.0f}, f0_1PT={f0_h:.0f}, 1PT-QHC={f0_h-f0_q:+.0f} Hz (dR={sm_h.R_km-sm_q.R_km:+.3f} km)")

# === 3. LOW-n_on PRE-MERGER 1PT CHECK (n_on in [2.0, 2.8] n0, stiff cs2 >= 0.65) ===
print("\n=== 3. CAN A LOW-n_on PRE-MERGER 1PT MIMIC QHC19-SOFT'S SIGN REVERSAL (df2(2.50)<0, df2(2.70)>0, |dL135|<2%)? ===")
seq_t = solve_tov_sequence(tog, nc_min_n0=1.2, nc_max_n0=10.0, n_pts=45, dr_max_km=0.06)
R_t_lo = find_star_by_mass(tog, alpha * 2.50, dr_max_km=0.04, store_profile=False, seq=seq_t).R_km
R_t_m = find_star_by_mass(tog, Meff, dr_max_km=0.04, store_profile=False, seq=seq_t).R_km
L_q_135 = [r["Lambda"] for r in d["curves"]["QHC19B"]["rows"] if abs(r["M"] - 1.35) < 1e-6][0]
mimics = []
for non in [2.0, 2.3, 2.6, 2.8, 3.0]:
    for dn in [0.05, 0.15, 0.25, 0.40]:
        for cs2q in [0.55, 0.70, 0.85, 1.00]:
            hyb = build_css_1pt_eos(tog, non, dn, cs2q)
            try:
                sq = solve_tov_sequence(hyb, nc_min_n0=1.2, nc_max_n0=10.0, n_pts=24, dr_max_km=0.10)
                if max(s.M_msun for s in sq) < 2.02:
                    continue
                s135 = find_star_by_mass(hyb, 1.35, dr_max_km=0.04, store_profile=False, seq=sq)
                slo = find_star_by_mass(hyb, alpha * 2.50, dr_max_km=0.04, store_profile=False, seq=sq)
                sm = find_star_by_mass(hyb, Meff, dr_max_km=0.04, store_profile=False, seq=sq)
                dL = (s135.Lambda - L_q_135) / L_q_135 * 100.0
                df_lo = slope * (slo.R_km - R_t_lo)
                df_m = slope * (sm.R_km - R_t_m)
                if df_lo < -5.0 and df_m > 10.0:
                    mimics.append((non, dn, cs2q, max(s.M_msun for s in sq), dL, df_lo, df_m))
            except Exception:
                pass
print(f"  Found {len(mimics)} low-n_on 1PTs with df2(2.50)<-5 Hz AND df2(2.70)>+10 Hz:")
for m in mimics[:10]:
    print(f"    non={m[0]:.1f} dn={m[1]:.2f} cs2={m[2]:.2f} Mmax={m[3]:.3f} dL135={m[4]:+.2f}% df2_250={m[5]:+.1f} df2_270={m[6]:+.1f}")

# === 4. HIGH-n_on STEP CHECK: n_on in [4.0, 4.45] n0 (purely hadronic at M_tot=2.50!) ===
print("\n=== 4. HIGH-n_on PROMPT 1PT (n_on >= 4.05 n0, zero shift at M_tot=2.50!) ===")
high_non = []
for non in [4.10, 4.25, 4.40]:
    for dn in [0.15, 0.30, 0.45, 0.60]:
        for cs2q in [0.55, 0.70, 0.85, 1.00]:
            hyb = build_css_1pt_eos(tog, non, dn, cs2q)
            try:
                sq = solve_tov_sequence(hyb, nc_min_n0=2.5, nc_max_n0=10.0, n_pts=24, dr_max_km=0.10)
                mm = max(s.M_msun for s in sq)
                if mm < 2.00: continue
                slo = find_star_by_mass(hyb, alpha * 2.50, dr_max_km=0.04, store_profile=False, seq=sq)
                sm = find_star_by_mass(hyb, Meff, dr_max_km=0.04, store_profile=True, seq=sq)
                df_lo = slope * (slo.R_km - R_t_lo)
                df_m = slope * (sm.R_km - R_t_m)
                if 35.0 <= df_m <= 80.0:
                    f0r = solve_radial_f0_hz(hyb, sm, conversion="rapid", dr_max_km=0.025)
                    f0s = solve_radial_f0_hz(hyb, sm, conversion="slow", dr_max_km=0.025)
                    high_non.append({"non": non, "dn": dn, "cs2": cs2q, "Mmax": mm, "df2_250": df_lo, "df2_270": df_m, "f0_rap": f0r, "f0_slo": f0s})
                    print(f"    non={non:.2f} dn={dn:.2f} cs2={cs2q:.2f} Mmax={mm:.3f} df2(2.50,2.70)=({df_lo:+.1f},{df_m:+.1f}) f0_rap={f0r:.0f} f0_slo={f0s:.0f}")
            except Exception:
                pass

# === 5. CHECK ALTERNATIVE SLOPES (-119.2 Hz/km BB25 vs -293.1 Hz/km H22+H25) ===
print("\n=== 5. SLOPE SENSITIVITY CHECK (matching +55 Hz with BB25 slope -119.2 Hz/km -> dR=-0.461 km!) ===")
# Check if weak 1PT on SFHo can even achieve dR = -0.461 km with M_max >= 2.00!
sfho = load_compose_eos(os.path.join(DATA_DIR, "eos", "SFHo"), name="SFHo")
sq_sf = solve_tov_sequence(sfho, nc_min_n0=1.2, nc_max_n0=10.0, n_pts=45, dr_max_km=0.06)
R_sf_m = find_star_by_mass(sfho, Meff, dr_max_km=0.04, store_profile=False, seq=sq_sf).R_km
print(f"  SFHo Mmax={max(s.M_msun for s in sq_sf):.3f}, R(Meff={Meff:.3f})={R_sf_m:.3f} km")
sf_hits = []
for non in [3.10, 3.30, 3.50]:
    for cs2q in [0.55, 0.70, 0.85, 1.00]:
        for dn in [0.10, 0.20, 0.35]:
            hyb = build_css_1pt_eos(sfho, non, dn, cs2q)
            try:
                sq = solve_tov_sequence(hyb, nc_min_n0=1.5, nc_max_n0=10.0, n_pts=24, dr_max_km=0.10)
                mm = max(s.M_msun for s in sq)
                if mm < 2.00: continue
                sm = find_star_by_mass(hyb, Meff, dr_max_km=0.04, store_profile=True, seq=sq)
                dR = sm.R_km - R_sf_m
                f0r = solve_radial_f0_hz(hyb, sm, conversion="rapid", dr_max_km=0.025)
                sf_hits.append({"non": non, "dn": dn, "cs2": cs2q, "Mmax": mm, "dR": dR, "f0_rap": f0r})
                print(f"    SFHo non={non:.2f} dn={dn:.2f} cs2={cs2q:.2f} Mmax={mm:.3f} dR={dR:+.3f} km (df2@-293={-293.1*dR:+.0f}, @-119={-119.2*dR:+.0f}) f0_rap={f0r:.0f}")
            except Exception:
                pass

out_s = {"thermal_n335": th_out, "low_non_mimics": mimics, "high_non_hits": high_non, "sfho_check": sf_hits}
with open(os.path.join(DATA_DIR, "supplement_checks.json"), "w") as f:
    json.dump(out_s, f, indent=2)
print("\nSaved supplement_checks.json")

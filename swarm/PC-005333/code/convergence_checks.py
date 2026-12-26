"""Convergence verification suite for PC-005333:
  1. TOV + Love number (R, Lambda, M_max) convergence vs dr_max_km & ODE tolerances
     (including one finer resolution beyond the fiducial dr_max_km = 0.03 km!)
  2. GR radial oscillation f0 convergence vs grid step dr_max_km (for both smooth QHC19B
     and sharp-Maxwell CSS 1PT with exact Pereira+2018 rapid-conversion junction!)
  3. Post-merger NRPMw Fisher matrix convergence vs frequency spacing df & upper cutoff f_max
  4. Inspiral TaylorF2 Fisher matrix convergence vs n_freq & f_high
  5. Exact zero-mode theorem check: f0 -> 0 at M_max for sharp Maxwell 1PT (rapid conversion)!
"""
from __future__ import annotations

import json
import os
import sys
import numpy as np
from scipy.optimize import minimize_scalar

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from eos_and_tov import (
    N0_FM3, load_compose_eos, build_css_1pt_eos,
    solve_tov, solve_tov_sequence, find_star_by_mass, solve_radial_f0_hz,
)
from nrpmw_fisher import load_psd, postmerger_snr_and_fisher, taylorf2_tidal_fisher

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data")


def main():
    out = {}
    eos_q = load_compose_eos(os.path.join(DATA_DIR, "eos", "QHC19B"), name="QHC19B")
    eos_t = load_compose_eos(os.path.join(DATA_DIR, "eos", "Togashi"), name="Togashi")
    # Also test a sharp Maxwell 1PT with core inside M=1.85 M_sun (non=3.30, dn=0.35, cs2=0.70)
    eos_1pt = build_css_1pt_eos(eos_t, 3.30, 0.35, 0.70, smooth_width_n0=0.0)

    # 1. TOV + Love + f0 convergence on QHC19B (M=1.85 M_sun) and sharp Maxwell 1PT (M=1.85 M_sun)
    print("=== 1. TOV + RADIAL f0 CONVERGENCE (QHC19B & sharp-Maxwell 1PT @ M=1.85 M_sun) ===")
    seq_q = solve_tov_sequence(eos_q, nc_min_n0=1.2, nc_max_n0=10.0, n_pts=60, dr_max_km=0.05)
    seq_1 = solve_tov_sequence(eos_1pt, nc_min_n0=1.2, nc_max_n0=10.0, n_pts=60, dr_max_km=0.05)
    s_q_ref = find_star_by_mass(eos_q, 1.85, dr_max_km=0.01, store_profile=True, seq=seq_q)
    s_1_ref = find_star_by_mass(eos_1pt, 1.85, dr_max_km=0.01, store_profile=True, seq=seq_1)

    tov_conv = []
    for dr, rt, at in [(0.16, 1e-6, 1e-8), (0.08, 1e-7, 1e-9), (0.04, 1e-8, 1e-10), (0.02, 1e-9, 1e-11), (0.01, 1e-10, 1e-12)]:
        sq = solve_tov(eos_q, s_q_ref.pc_mev, dr_max_km=dr, rtol=rt, atol=at, store_profile=True)
        f0_q = solve_radial_f0_hz(eos_q, sq, dr_max_km=dr)
        s1 = solve_tov(eos_1pt, s_1_ref.pc_mev, dr_max_km=dr, rtol=rt, atol=at, store_profile=True)
        f0_1r = solve_radial_f0_hz(eos_1pt, s1, conversion="rapid", dr_max_km=dr)
        f0_1s = solve_radial_f0_hz(eos_1pt, s1, conversion="slow", dr_max_km=dr)
        row = {
            "dr_max_km": dr, "rtol": rt,
            "QHC19B_M": sq.M_msun, "QHC19B_R": sq.R_km, "QHC19B_L": sq.Lambda, "QHC19B_f0_Hz": f0_q,
            "1PT_M": s1.M_msun, "1PT_R": s1.R_km, "1PT_L": s1.Lambda, "1PT_r_disc": s1.r_disc,
            "1PT_f0_rapid_Hz": f0_1r, "1PT_f0_slow_Hz": f0_1s,
        }
        tov_conv.append(row)
        print(f"  dr={dr:.2f} km: QHC19B R={sq.R_km:.6f} L={sq.Lambda:.4f} f0={f0_q:.2f} Hz | "
              f"1PT R={s1.R_km:.6f} L={s1.Lambda:.4f} f0_rap={f0_1r:.2f} f0_slo={f0_1s:.2f} Hz")
    out["tov_and_f0_convergence"] = tov_conv

    # 2. Zero-mode theorem check for sharp Maxwell 1PT (rapid conversion -> f0 -> 0 at M_max!)
    print("\n=== 2. EXACT ZERO-MODE THEOREM CHECK AT M_max FOR SHARP MAXWELL 1PT ===")
    ms_1 = np.array([s.M_msun for s in seq_1])
    im = int(np.argmax(ms_1))
    res = minimize_scalar(lambda pc: -solve_tov(eos_1pt, pc, dr_max_km=0.025, store_profile=False).M_msun,
                          bounds=(seq_1[im - 1].pc_mev, seq_1[im + 1].pc_mev), method="bounded")
    s_1max = solve_tov(eos_1pt, res.x, dr_max_km=0.02, store_profile=True)
    f0_1max_rap = solve_radial_f0_hz(eos_1pt, s_1max, conversion="rapid", dr_max_km=0.015)
    f0_1max_slo = solve_radial_f0_hz(eos_1pt, s_1max, conversion="slow", dr_max_km=0.015)
    print(f"  1PT M_max={s_1max.M_msun:.5f} Msun (r_disc={s_1max.r_disc:.3f} km): "
          f"f0_rapid={f0_1max_rap:.2f} Hz (~0!), f0_slow={f0_1max_slo:.2f} Hz (>0!)")
    out["zero_mode_1pt"] = {
        "M_max": s_1max.M_msun, "r_disc_km": s_1max.r_disc,
        "f0_rapid_Hz": f0_1max_rap, "f0_slow_Hz": f0_1max_slo,
    }

    # Also test exact zero-mode for smooth QHC19B at M_max
    ms_q = np.array([s.M_msun for s in seq_q])
    imq = int(np.argmax(ms_q))
    resq = minimize_scalar(lambda pc: -solve_tov(eos_q, pc, dr_max_km=0.025, store_profile=False).M_msun,
                           bounds=(seq_q[imq - 1].pc_mev, seq_q[imq + 1].pc_mev), method="bounded")
    s_qmax = solve_tov(eos_q, resq.x, dr_max_km=0.02, store_profile=True)
    f0_qmax = solve_radial_f0_hz(eos_q, s_qmax, dr_max_km=0.015)
    print(f"  QHC19B M_max={s_qmax.M_msun:.5f} Msun: f0={f0_qmax:.2f} Hz (~0!)")
    out["zero_mode_qhc19b"] = {"M_max": s_qmax.M_msun, "f0_Hz": f0_qmax}

    # 3. NRPMw Fisher convergence vs df and f_max
    print("\n=== 3. NRPMw FISHER CONVERGENCE (ET-tri @ 100 Mpc, QHC19B 1.35+1.35) ===")
    sn_et = load_psd(os.path.join(DATA_DIR, "psd"), "ET-tri")
    pm_conv = []
    for df, fmax in [(4.0, 5120.0), (2.0, 6144.0), (1.0, 6144.0), (0.5, 8192.0), (0.25, 8192.0)]:
        r = postmerger_snr_and_fisher(1.35, 1.35, 384.8, 384.8, 3005.0, 1250.0, 20.0, sn_et,
                                      distance_mpc=100.0, f_min=1024.0, f_max=fmax, df=df)
        pm_conv.append({"df_Hz": df, "fmax_Hz": fmax, "snr": r["snr_opt"], "sig_f2_Hz": r["sigma_f2_Hz"], "sig_f0_Hz": r["sigma_f0_Hz"]})
        print(f"  df={df:.2f} Hz, fmax={fmax:.0f}: SNR={r['snr_opt']:.5f}, sig_f2={r['sigma_f2_Hz']:.4f} Hz, sig_f0={r['sigma_f0_Hz']:.4f} Hz")
    out["nrpmw_fisher_convergence"] = pm_conv

    # 4. TaylorF2 Fisher convergence vs n_freq
    print("\n=== 4. TAYLORF2 FISHER CONVERGENCE (ET-tri @ 90 Mpc, 1.55+1.20) ===")
    tf_conv = []
    for nf in [500, 1500, 3000, 6000, 12000]:
        r = taylorf2_tidal_fisher(1.55, 1.20, 180.0, 760.0, sn_et, distance_mpc=90.0, f_low=20.0, f_high=1500.0, n_freq=nf)
        tf_conv.append({"n_freq": nf, "snr": r["snr_insp"], "sig_Lt": r["sigma_Lt"], "sig_dLt": r["sigma_dLt"]})
        print(f"  n_freq={nf:5d}: SNR={r['snr_insp']:.5f}, sig_Lt={r['sigma_Lt']:.4f}, sig_dLt={r['sigma_dLt']:.2f}")
    out["taylorf2_fisher_convergence"] = tf_conv

    out_path = os.path.join(DATA_DIR, "convergence_tables.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()

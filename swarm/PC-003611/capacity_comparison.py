#!/usr/bin/env python3
"""
Fair fixed-total-power Shannon capacity comparison: water-filling vs equal
allocation over the N_sh = c^2/2 Shannon modes (and over the active
water-filling subset k_wf), for amplitude norm and power norm on disk B_a.

Usage (single-threaded):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
      python3 submission/PC-003611/capacity_comparison.py
"""
import os
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import json
from pathlib import Path
import numpy as np
from spectral_analysis import full_disk_spectrum, waterfill_capacity, waterfill_weyl_vec_pow

OUT_DIR = Path(__file__).resolve().parent / "data"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def main():
    a = 30.0
    Nq = 95
    rows = []
    for NA in [0.5, 0.8, 0.95, 1.0]:
        es, _ = full_disk_spectrum(a, NA, Nq, Nq, "scalar_amp")
        eva, _ = full_disk_spectrum(a, NA, Nq, Nq, "vec_amp")
        evp, _ = full_disk_spectrum(a, NA, Nq, Nq, "vec_pow")
        c = a * NA
        N_sh = max(1, int(round(0.5 * c ** 2)))
        for snr_per_sh in [0.05, 0.2, 1.0, 10.0, 100.0]:
            snr_tot = snr_per_sh * (0.5 * c ** 2)
            # Fair equal allocation: spread snr_tot over the top N_sh modes
            p_eq_sh = snr_tot / N_sh
            c_eq_sh_va = float(np.sum(np.log2(1.0 + p_eq_sh * eva[:N_sh])))
            c_eq_sh_vp = float(np.sum(np.log2(1.0 + p_eq_sh * evp[:N_sh])))
            # Also equal allocation over the same active count k_wf_vp
            c_wf_sc, k_sc, _ = waterfill_capacity(es, 0.5 * snr_tot)
            c_wf_va, k_va, _ = waterfill_capacity(eva, snr_tot)
            c_wf_vp, k_vp, _ = waterfill_capacity(evp, snr_tot)
            p_eq_k = snr_tot / k_vp
            c_eq_k_vp = float(np.sum(np.log2(1.0 + p_eq_k * evp[:k_vp])))
            c_wf_weyl, _, uc = waterfill_weyl_vec_pow(a, NA, snr_tot)
            # Equal per-mode SNR comparison (C(S) = sum log2(1 + S * lam_n))
            c_permode_2sc = float(2.0 * np.sum(np.log2(1.0 + snr_per_sh * es)))
            c_permode_va = float(np.sum(np.log2(1.0 + snr_per_sh * eva)))
            rows.append({
                "NA": NA, "a": a, "c": c, "N_sh": N_sh,
                "snr_per_sh": snr_per_sh, "snr_tot": snr_tot,
                "C_wf_2sc": 2.0 * c_wf_sc, "C_wf_va": c_wf_va, "k_wf_va": k_va,
                "vec_bonus_wf_va_minus_2sc": c_wf_va - 2.0 * c_wf_sc,
                "C_eq_sh_va": c_eq_sh_va,
                "C_wf_vp": c_wf_vp, "k_wf_vp": k_vp,
                "C_eq_sh_vp": c_eq_sh_vp, "C_eq_k_vp": c_eq_k_vp,
                "wf_gain_vp_over_eq_sh": c_wf_vp / c_eq_sh_vp,
                "wf_gain_vp_over_eq_k": c_wf_vp / c_eq_k_vp,
                "C_wf_vp_weyl": c_wf_weyl, "u_cutoff_weyl": uc,
                "C_permode_2sc": c_permode_2sc, "C_permode_va": c_permode_va,
                "vec_bonus_permode_va_minus_2sc": c_permode_va - c_permode_2sc,
            })
    out_path = OUT_DIR / "capacity_results.json"
    out_path.write_text(json.dumps(rows, indent=2))
    print(f"Wrote {out_path}")
    for r in rows:
        if r["snr_per_sh"] in (0.05, 1.0, 100.0):
            print(f"NA={r['NA']:.2f} S={r['snr_per_sh']:5.2f}: "
                  f"wf_2sc={r['C_wf_2sc']:8.2f} wf_va={r['C_wf_va']:8.2f} (d={r['vec_bonus_wf_va_minus_2sc']:+6.2f}) | "
                  f"pm_d={r['vec_bonus_permode_va_minus_2sc']:+6.2f} | "
                  f"vp_eqSh={r['C_eq_sh_vp']:8.2f} vp_wf={r['C_wf_vp']:8.2f} (gain={r['wf_gain_vp_over_eq_sh']:.4f}, weyl={r['C_wf_vp_weyl']:8.2f}, uc={r['u_cutoff_weyl']:.3f}, k={r['k_wf_vp']})")


if __name__ == "__main__":
    main()

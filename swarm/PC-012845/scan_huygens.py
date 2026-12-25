#!/usr/bin/env python3
"""
Step 1: Find ultra-thin (d = 0.14 - 0.30 lam0) binary Si/air (n=3.5) 1-layer
        Huygens all-pass gratings (1 even + 1 odd overlapping guided/Mie resonance,
        full 2*pi phase swing, min |t|^2 >= 0.90, clean low/moderate Q ~ 10-40).
Step 2: Stack K = 1, 2, 3, 4 chirped copies (total h < lambda_0!) with thin air gaps
        and optimize via PyTorch/SciPy to hit the exact N-pair all-pass ladder C_N(0.10),
        AND check 1D-feasible -> 2D smooth continuation!
"""
import json
import time
import numpy as np
import sys
sys.path.insert(0, "submission/PC-012845")
from rcwa2d import solve_rcwa, sweep_spectrum, evaluate_band_metrics


def scan_thin_huygens(n_max=3.5, pol="TE", ds=(0.14, 0.18, 0.22, 0.26, 0.30),
                      ps=(0.45, 0.50, 0.55, 0.60, 0.65, 0.70, 0.75),
                      fills=(0.35, 0.45, 0.55, 0.65, 0.75)):
    """Find thin 1-bar binary grating with near-unity transmission AND full 2pi phase swing."""
    eps_hi = n_max**2
    # Sweep frequency f in [0.65, 1.35] (check p*f < 0.98)
    hits = []
    for d in ds:
        for p in ps:
            f_hi = min(1.30, 0.96 / p)
            f_lo = 0.65
            if f_hi - f_lo < 0.20:
                continue
            fs = np.linspace(f_lo, f_hi, 141)
            ws = 2.0 * np.pi * fs
            for ff in fills:
                # x-symmetric 1 Si bar centered in period p
                b = [0.0, 0.5 * (1.0 - ff) * p, 0.5 * (1.0 + ff) * p, p]
                lay = [{"d": d, "breaks": b, "eps": [1.0, eps_hi, 1.0]}]
                spec = sweep_spectrum(lay, p, M=8, omegas=ws, pol=pol)
                # Look for a local peak in tau (excess delay > 1.5*d) where T stays >= 0.85 over FWHM!
                phi = spec["phi"]
                dphi = float(phi[-1] - phi[0])
                tau = spec["tau"]
                T = spec["T"]
                # find contiguous segments with T >= 0.85 and large phase swing
                ok = T >= 0.85
                i = 0
                while i < len(fs):
                    if not ok[i]:
                        i += 1; continue
                    j = i
                    while j < len(fs) and ok[j]:
                        j += 1
                    if j - i >= 5:
                        dp = float(phi[j - 1] - phi[i])
                        band = evaluate_band_metrics(
                            {"omegas": ws[i:j], "T": T[i:j], "phi": phi[i:j], "tau": tau[i:j]},
                            d, T_min=0.80, rho=0.10
                        )
                        if dp > 2.5 and band["dbp_ex"] > 1.0:
                            fc = float(0.5 * (fs[i] + fs[j - 1]))
                            hits.append({
                                "d": d, "p": p, "ff": ff, "pol": pol, "n_max": n_max,
                                "dphi_T85": dp, "f_lo": float(fs[i]), "f_hi": float(fs[j - 1]),
                                "fc": fc, "d_resc": d * fc, "p_resc": p * fc,
                                "T_min_seg": float(np.min(T[i:j])),
                                "peak_tau": float(np.max(tau[i:j])),
                                "dbp_ex": band["dbp_ex"], "dw_band": band.get("dw", 0.0) / (2 * np.pi),
                            })
                    i = j
    hits.sort(key=lambda h: (-h["dphi_T85"], h["d_resc"]))
    return hits


def main():
    t0 = time.time()
    for n_max in [3.5, 2.4]:
        for pol in ["TE", "TM"]:
            print(f"\n=== Thin Huygens Binary Grating Scan: n_max={n_max}, {pol} ===")
            hits = scan_thin_huygens(
                n_max=n_max, pol=pol,
                ds=(0.14, 0.18, 0.22, 0.26, 0.30, 0.36) if n_max == 3.5 else (0.20, 0.26, 0.32, 0.40, 0.48),
                ps=(0.45, 0.52, 0.58, 0.64, 0.70, 0.76),
                fills=(0.30, 0.40, 0.50, 0.60, 0.70, 0.80),
            )
            print(f"  Found {len(hits)} high-T 2pi-like Huygens candidates! Top 8:")
            for h in hits[:8]:
                print(f"    d={h['d']:.2f} (resc {h['d_resc']:.3f}), p={h['p']:.2f} (resc {h['p_resc']:.3f}), ff={h['ff']:.2f} | "
                      f"dphi(T>=0.85)={h['dphi_T85']:.2f} rad [{h['f_lo']:.3f},{h['f_hi']:.3f}] | "
                      f"DBP_flat={h['dbp_ex']:.3f} rad, peak_tau={h['peak_tau']:.2f}")
            if pol == "TE" and n_max == 3.5:
                with open("submission/PC-012845/huygens_scan_si_te.json", "w") as f:
                    json.dump(hits[:40], f, indent=2)
            elif pol == "TM" and n_max == 3.5:
                with open("submission/PC-012845/huygens_scan_si_tm.json", "w") as f:
                    json.dump(hits[:40], f, indent=2)
            elif pol == "TE" and n_max == 2.4:
                with open("submission/PC-012845/huygens_scan_tio2_te.json", "w") as f:
                    json.dump(hits[:40], f, indent=2)
    print(f"\nDone in {time.time() - t0:.1f}s.")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Full 3D (no Killing symmetry, NZ = NY = NX) Einstein-scalar monodromy-potential test
across 4 independent admissible gauges: sync (g0), 1+log (g1), radiation (g2), 1+log+Gamma (g3).
Checks:
  1) Exact 3D Hamiltonian & momentum constraint convergence (N = 24^3, 32^3)
  2) Metric-TT, At-TT, and 3D York covariant TT (2111.09163) comparison (NO Bianchi k=0 shear!)
  3) Coordinate-invariant geodesic-clock pointwise z and (l>=3, m=+-2) sky power across all 4 gauges!
"""
import json, os, sys
from concurrent.futures import ThreadPoolExecutor
import subprocess
import numpy as np

TMP = ".tmp/PC-003788"
DAT = "submission/PC-003788/data"
os.makedirs(DAT, exist_ok=True)
sys.path.insert(0, TMP)
import run_convergence_suite as rcs

def main():
    L = 16.0; t_end = 6.0; tau_r = 5.2; R = 3.0
    configs = [
        (24, 0.05,  6, 20),   # 120 steps, 21 snapshots (dt_save=0.3)
        (32, 0.04,  8, 25),   # 150 steps, 20 snapshots (dt_save=0.32)
    ]
    out = {}
    for nx, dt, se, de in configs:
        tag = f"full3d_N{nx}"
        init_bin = f"{TMP}/init_{tag}.bin"
        subprocess.run([sys.executable, f"{TMP}/init_data.py",
                        "--nx", str(nx), "--ny", str(nx), "--nz", str(nx),
                        "--L", str(L), "--kappa", "1.0", "--pot_type", "0",
                        "--mass", "1.0", "--M_pot", "0.1", "--alpha_pot", "0.18",
                        "--mode", "twomode", "--amp", "0.08", "--phi0", "0.15",
                        "--out", init_bin],
                       env={**os.environ, "OMP_NUM_THREADS": "1"}, check=True)
        print(f"Running full 3D N={nx}^3 (4 gauges, max 2 concurrent threads)...")
        # pick snapshot index closest to t=5.2
        snap_idx = -3
        with ThreadPoolExecutor(max_workers=2) as ex:
            futs = [ex.submit(rcs.run_one_gauge, nx, nx, L, g, dt, t_end, se, de, init_bin, tag,
                              tau_r, R, 4, 8, 8, 0.12, 0.06, 0.05, snap_idx, 0.1, 0.18, False, 1)
                    for g in [0, 1, 2, 3]]
            res_list = [f.result() for f in futs]
        cmp = rcs.compare_skies(res_list, ref_idx=1)
        for r in res_list:
            del r["sky_file"]
        out[str(nx)] = {"runs": res_list, "sky_diff_vs_1pluslog": cmp}
        print(f"  3D N={nx}^3 done:")
        for r in res_list:
            g = r["gauge"]
            y = r["york_and_std"]
            print(f"    {g:12s}: H_l2={r['diag']['H_l2_end']:.2e} Om_met={y['Om_met']:.4e} "
                  f"Om_At={y['Om_At']:.4e} Om_York={y['Om_York']:.4e} (div={y['york_div_rel']:.2e}) "
                  f"rms_dz={cmp[g]['rms_dz']:.2e} t_bssn={r['t_bssn_s']}s")
        with open(f"{DAT}/full3d_results.json", "w") as f:
            json.dump(out, f, indent=2)

if __name__ == "__main__":
    main()

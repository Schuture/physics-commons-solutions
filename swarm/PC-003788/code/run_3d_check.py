#!/usr/bin/env python3
"""
Full 3D (no Killing symmetry, NZ = NY = NX) Einstein-scalar monodromy-potential test
across 4 independent admissible gauges: sync (g0), 1+log (g1), radiation (g2), 1+log+Gamma (g3).
Checks:
  1) 3D Hamiltonian & momentum constraint convergence (N = 24^3, 32^3)
  2) Metric-TT, At-TT, and numerical York TT (2111.09163) comparison
  3) Fixed-tag geodesic-clock z and (l>=3, m=+-2) sky power across four gauges
"""
import json, os, sys
import subprocess

from runtime import TMP, DAT, CODE, prepare
import run_convergence_suite as rcs

def main():
    prepare()
    L = 16.0; t_end = 6.0; tau_r = 5.2; R = 3.0
    configs = [
        (24, 0.05,  6, 20),   # 120 steps, 21 snapshots (dt_save=0.3)
        (32, 0.04,  8, 25),   # 150 steps, 20 snapshots (dt_save=0.32)
    ]
    out = {}
    for nx, dt, se, de in configs:
        tag = f"full3d_N{nx}"
        init_bin = f"{TMP}/init_{tag}.bin"
        subprocess.run([sys.executable, str(CODE / "init_data.py"),
                        "--nx", str(nx), "--ny", str(nx), "--nz", str(nx),
                        "--L", str(L), "--kappa", "1.0", "--pot_type", "0",
                        "--mass", "1.0", "--M_pot", "0.1", "--alpha_pot", "0.18",
                        "--mode", "twomode", "--amp", "0.08", "--phi0", "0.15",
                        "--out", init_bin],
                       env={**os.environ, "OMP_NUM_THREADS": "1"}, check=True)
        print(f"Running full 3D N={nx}^3 (4 gauges, serial)...")
        # Historical comparison snapshots at t=5.4 (24) and t=5.44 (32).
        snap_idx = -3
        res_list = [rcs.run_one_gauge(nx, nx, L, g, dt, t_end, se, de, init_bin, tag,
                                      tau_r, R, 4, 8, 8, 0.12, 0.06, 0.05, snap_idx)
                    for g in range(4)]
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

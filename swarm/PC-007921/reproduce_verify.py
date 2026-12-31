#!/usr/bin/env python3
"""Self-contained verification & reproduction script for PC-007921.

Runs on 1 CPU core (no .tmp/ dependencies):
  1. 12 analytical 3D rigidity mechanism tests (test_rigidity3d.py).
  2. Compiles lfdem3d.cpp and runs its exact physics self-test.
  3. Verifies key bundled 3D snapshots in snapshots/ (rank, tau-invariance,
     QRP vs SVD, force balance / stress identity, exact S* core & core_sb,
     including the two excluded core_size > 0, core_sb = 0 snapshots at
     phi = 0.56, ASTK, k>=4, C>=12 proxies, and LP_L1 residuals).
  4. Zero-phantom-contact assertion (d <= a_i + a_j) across ALL 32 bundled snapshots.
  5. Automated CSV/JSON consistency, steady-state vs non-stationary partition,
     summary tables, and Maron-Pierce fit cross-checks (verify_tables.py).
"""
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from analyze_snapshots import load_snapshot
from rigidity3d import analyze_rigidity, k_neighbor_and_cnet_clusters
from core3d import strict_internal_core
from lp_diag import lp_min_unbalance
from rig_metrics import cross_check_rank_qrp, verify_contact_force_balance
from verify_tables import verify_all


def main():
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               MKL_NUM_THREADS="1", CUDA_VISIBLE_DEVICES="")

    print("=== 1. Analytical 3D rigidity tests ===")
    r1 = subprocess.run([sys.executable, os.path.join(HERE, "test_rigidity3d.py")],
                        env=env, capture_output=True, text=True)
    print(r1.stdout.strip())
    assert r1.returncode == 0, r1.stderr

    print("\n=== 2. Compile and self-test lfdem3d.cpp ===")
    bin_path = os.path.join(HERE, "lfdem3d_check")
    rc = subprocess.run(["g++", "-O3", "-march=native", "-std=c++17", "-Wall", "-Wextra",
                         os.path.join(HERE, "lfdem3d.cpp"), "-o", bin_path],
                        capture_output=True, text=True)
    assert rc.returncode == 0, rc.stderr
    r2 = subprocess.run([bin_path, "--self-test"], env=env, capture_output=True, text=True)
    print(r2.stdout.strip())
    assert r2.returncode == 0, r2.stderr
    os.remove(bin_path)

    print("\n=== 3. Verify bundled representative 3D snapshots ===")
    key_snaps = [
        ("s_p50_s100__snap_g2.500.txt", True),
        ("s_p54_s100__snap_g1.500.txt", True),
        ("s_p55_s100__snap_final.txt", True),
        ("s_p56_s100__snap_g1.000.txt", True),
        ("s_p56_s10__snap_final.txt", False),
        ("s_p56_s30__snap_final.txt", False),
        ("s_p57_s100__snap_final.txt", True),
        ("s_p58_s100__snap_final.txt", True),
        ("k2000_p56_s100__snap_final.txt", False),
        ("m05_p59_s100__snap_final.txt", False),
        ("m05_p60_s100__snap_final.txt", False),
        ("n500_p54_s100__snap_g1.700.txt", False),
        ("n500_p57_s100__snap_final.txt", False),
        ("ss250_p550_s100_sd42__snap_g2.000.txt", False),
        ("ss250_p560_s100_sd42__snap_final.txt", False),
        ("ss250_p560_s100_sd101__snap_final.txt", False),
        ("ss250_p560_s100_sd303__snap_g2.250.txt", False),
        ("ss250_p560_s10_sd303__snap_g2.500.txt", False),
        ("ss250_p560_s30_sd101__snap_final.txt", False),
        ("ss250_p575_s100_sd101__snap_arrested.txt", False),
        ("ss250_p590_s100_sd101__snap_arrested.txt", False),
    ]
    for fn, do_lp in key_snaps:
        p = os.path.join(HERE, "snapshots", fn)
        m, rad, pos, vel, ang, c, fn_a, ft_a = load_snapshot(p)
        rt = analyze_rigidity(pos, rad, m["L"], m["gamma"], c, mode="frictional_true", test_cluster_shear=False)
        ra = analyze_rigidity(pos, rad, m["L"], m["gamma"], c, mode="frictional_all_stick", test_cluster_shear=False)
        nb = k_neighbor_and_cnet_clusters(pos, rad, m["L"], m["gamma"], c, k_thresh=4, cnet_thresh=12, network="frictional")
        q = cross_check_rank_qrp(p)
        fb = verify_contact_force_balance(p)
        assert q["match"], f"SVD/QRP mismatch on {fn}"
        assert fb["sigma_dir_err"] < 1e-12, f"Stress mismatch on {fn}"
        # Strict contact-geometry assertion: zero non-touching phantom contacts (d <= a_i + a_j)
        L_s, gle_s = m["L"], m["gamma"] - int(m["gamma"])
        for row_c in c:
            i_c, j_c, mx_c, my_c, mz_c = int(row_c[0]), int(row_c[1]), int(row_c[2]), int(row_c[3]), int(row_c[4])
            dx_c = pos[j_c, 0] - pos[i_c, 0] + mx_c * L_s + my_c * gle_s * L_s
            dy_c = pos[j_c, 1] - pos[i_c, 1] + my_c * L_s
            dz_c = pos[j_c, 2] - pos[i_c, 2] + mz_c * L_s
            gap_c = (dx_c * dx_c + dy_c * dy_c + dz_c * dz_c) ** 0.5 - (rad[i_c] + rad[j_c])
            assert gap_c <= 1e-12, f"Phantom contact in {fn}: ({i_c},{j_c}) gap={gap_c:+.3e}"
        core_sz = 0
        core_sb = 0
        if rt["s_max"] > 0:
            core = strict_internal_core(pos, rad, m["L"], m["gamma"], c, mode="frictional_true")
            core_sz = core["core_size"]
            core_sb = int(core["core_shear_blocked"])
            # Explicit verification of the two excluded core_size > 0, core_sb = 0 snapshots at phi=0.56
            if fn == "ss250_p560_s100_sd101__snap_final.txt":
                assert core_sz == 4 and core["core_N0"] == 6 and core["core_Nss"] == 0
                assert core["core_wrap_dim"] == 0 and core_sb == 0
            elif fn == "ss250_p560_s100_sd303__snap_g2.250.txt":
                assert core_sz == 178 and core["core_N0"] == 3 and core["core_Nss"] == 0
                assert core["core_wrap_dim"] == 3 and core_sb == 0 and core["core_shear_rel_perp"] < 1e-12
        lp_str = ""
        if do_lp:
            s0 = lp_min_unbalance(pos, rad, m["L"], m["gamma"], c, mode="frictional_true", sl_cone=False, fl_cone=False)
            sd = lp_min_unbalance(pos, rad, m["L"], m["gamma"], c, mode="frictional_true", sl_cone=False, fl_cone=False, slip_dirs=ft_a)
            sc = lp_min_unbalance(pos, rad, m["L"], m["gamma"], c, mode="frictional_true", sl_cone=True, fl_cone=False)
            lp_str = f" | LP(s0/sd/sc)={s0['rel_l1']:.4f}/{sd['rel_l1']:.4f}/{sc['rel_l1']:.2e}"
        print(f"  {fn:40s} N={m['N']:3d} eta={m['eta_r']:9.1f} | "
              f"TRUE: Cnet={rt['C_net']:5.2f} Cind={rt['C_ind']:5.2f} Nss={rt['Nss']:3d} f={rt['f_rig_all']:.3f} S*={core_sz:3d}(csb={core_sb}) sb={int(rt['shear_blocked'])} | "
              f"ASTK: f={ra['f_rig_all']:.3f} | k4y={int(nb['k>=4']['spans_y'])} C12y={int(nb['C>=12']['spans_y'])} | "
              f"qrp=OK sig_err={fb['sigma_dir_err']:.1e}{lp_str}")

    print("\n=== 4. Zero-phantom-contact assertion across ALL bundled snapshots ===")
    snap_dir = os.path.join(HERE, "snapshots")
    snap_files = sorted(f for f in os.listdir(snap_dir) if f.endswith(".txt"))
    for fn in snap_files:
        m, rad, pos, vel, ang, c, _, _ = load_snapshot(os.path.join(snap_dir, fn))
        L_s, gle_s = m["L"], m["gamma"] - (m["gamma"] // 1.0)
        max_gap = -1e9
        for row_c in c:
            i_c, j_c, mx_c, my_c, mz_c = map(int, row_c[:5])
            dx_c = pos[j_c, 0] - pos[i_c, 0] + mx_c * L_s + my_c * gle_s * L_s
            dy_c = pos[j_c, 1] - pos[i_c, 1] + my_c * L_s
            dz_c = pos[j_c, 2] - pos[i_c, 2] + mz_c * L_s
            gap_c = (dx_c * dx_c + dy_c * dy_c + dz_c * dz_c) ** 0.5 - (rad[i_c] + rad[j_c])
            if gap_c > max_gap:
                max_gap = gap_c
            assert gap_c <= 1e-12, f"Phantom contact in {fn}: ({i_c},{j_c}) gap={gap_c:+.3e}"
    print(f"  All {len(snap_files)}/{len(snap_files)} bundled snapshots satisfy d <= a_i + a_j (zero phantom contacts).")

    print("\n=== 5. Verify CSV/JSON consistency, summary tables & Maron-Pierce fits ===")
    verify_all(verbose=True)

    print("\nALL REPRODUCTION CHECKS PASSED!")


if __name__ == "__main__":
    main()

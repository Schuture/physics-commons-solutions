"""Clean saved runs for head-on two-photon collision, pure_0/plus_i mirror symmetry, and sigma_y=3.0.

Uses Lx=19, Ly=49 (M=1862, dim Sym^2 = 1,734,453) so zero y-wrap and minimal x-reflection for T<=32.
Saves data/twophoton_extras.json.
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from lyx_model import build_U_sparse_2d, build_exact_band_edge_wavepacket
from meanfield_kerr import GAP_MINUS_E0, GAP_PLUS_E0, project_even_sublattice
from twophoton_qw import evolve_two_photon

DATA_DIR = HERE / "data"


def main():
    t0 = time.time()
    out = {}
    nx_h, ly = 9, 49  # Lx=19, Ly=49
    U_h, xs, ys = build_U_sparse_2d(nx_h, ly, alpha0=1.0 / 3.0, pbc_x=False, pbc_y=True)
    nx = len(xs)
    M = U_h.shape[0]
    dim2 = M * (M + 1) // 2
    out["setup"] = {"Lx": nx, "Ly": ly, "M": M, "dim_sym2": dim2}
    print(f"Setup: Lx={nx}, Ly={ly}, M={M}, dim(Sym^2)={dim2:,}")

    # 1. Head-on collision |1_+, 1_-> (sigma_y=2.0, y0=+8 vs -8, T=32 -> collide at t~12, separate to y~±13)
    p1r, _, _, _ = build_exact_band_edge_wavepacket(nx_h, ly, ky0=0.0, sigma_y=2.0, y0=+8.0, target_E=GAP_PLUS_E0)
    p2r, _, _, _ = build_exact_band_edge_wavepacket(nx_h, ly, ky0=0.0, sigma_y=2.0, y0=-8.0, target_E=GAP_MINUS_E0)
    p1 = project_even_sublattice(p1r, xs, ys).ravel()
    p2 = project_even_sublattice(p2r, xs, ys).ravel()
    Psi_ho = np.outer(p1, p2) + np.outer(p2, p1)
    Psi_ho /= np.linalg.norm(Psi_ho)
    ref_ho = evolve_two_photon(Psi_ho, U_h, nx, ly, xs, ys, U_int=0.0, T=32, y0_init=0.0)
    ho_rows = [ref_ho["summary"]]
    for Uv in [np.pi / 4, np.pi / 2, np.pi, -np.pi / 2]:
        r = evolve_two_photon(Psi_ho, U_h, nx, ly, xs, ys, U_int=Uv, T=32, y0_init=0.0, Psi_ref_hist=ref_ho["snapshots"])
        ho_rows.append(r["summary"])
        print(f"  head-on U={Uv:+5.2f}: P_e1={r['summary']['P_edge1_final']:.4f}, P_ee={r['summary']['P_ee_final']:.4f}, P_eb={r['summary']['P_eb_final']:.4f}, P_bb={r['summary']['P_bb_final']:.4f}, P_dmax={r['summary']['P_doub_bin_max']:.4f}, ov0={r['summary']['overlap_U0_final']:.4f}")
    out["headon_T32"] = ho_rows

    # 2. Local (0,0) mirror check: plus_i (U=±pi/4) and pure_0 (U=0, -pi/4, +pi/4, pi), T=26
    ix0 = int(np.where(xs == 0)[0][0])
    iy0 = int(np.where(ys == 0)[0][0])
    out["local_coin_compare_T26"] = {}
    for lbl, cvec, u_list in [
        ("plus_i", np.array([1.0, 1j]) / np.sqrt(2.0), [0.0, np.pi / 4, -np.pi / 4]),
        ("pure_0", np.array([1.0, 0.0]), [0.0, np.pi / 4, -np.pi / 4, np.pi]),
    ]:
        phi_s = np.zeros((nx, ly, 2), dtype=np.complex128)
        phi_s[ix0, iy0, :] = cvec
        Psi_s = np.outer(phi_s.ravel(), phi_s.ravel())
        ref = evolve_two_photon(Psi_s, U_h, nx, ly, xs, ys, U_int=0.0, T=26, y0_init=0.0)
        rows = [ref["summary"]]
        print(f"  [{lbl}] U=+0.00: P_e1={ref['summary']['P_edge1_final']:.4f}, P-={ref['summary']['P_neg_final']:.4f}, P+={ref['summary']['P_pos_final']:.4f}, P_d={ref['summary']['P_doub_bin_final']:.4f}, g2e={ref['summary']['g2_zero_edge_final']:.3f}")
        for Uv in u_list[1:]:
            r = evolve_two_photon(Psi_s, U_h, nx, ly, xs, ys, U_int=Uv, T=26, y0_init=0.0, Psi_ref_hist=ref["snapshots"])
            s = r["summary"]
            rows.append(s)
            print(f"  [{lbl}] U={Uv:+5.2f}: P_e1={s['P_edge1_final']:.4f}, P-={s['P_neg_final']:.4f}, P+={s['P_pos_final']:.4f}, P_d={s['P_doub_bin_final']:.4f}, g2e={s['g2_zero_edge_final']:.3f}, ov0={s['overlap_U0_final']:.4f}")
        out["local_coin_compare_T26"][lbl] = rows

    # 3. Same gap+ wavepacket sigma_y = 3.0 (T=32, y0=12) + cross-polarization site-wise check
    pr3, _, _, _ = build_exact_band_edge_wavepacket(nx_h, ly, ky0=0.0, sigma_y=3.0, y0=12.0, target_E=GAP_PLUS_E0)
    ph3 = project_even_sublattice(pr3, xs, ys).ravel()
    Psi3 = np.outer(ph3, ph3)
    ref3 = evolve_two_photon(Psi3, U_h, nx, ly, xs, ys, U_int=0.0, T=32, y0_init=12.0)
    rows3 = [ref3["summary"]]
    for Uv in [np.pi / 4, np.pi, -np.pi / 4]:
        r = evolve_two_photon(Psi3, U_h, nx, ly, xs, ys, U_int=Uv, T=32, y0_init=12.0, Psi_ref_hist=ref3["snapshots"])
        rows3.append(r["summary"])
        print(f"  wp s=3.0 U={Uv:+5.2f}: P_e1={r['summary']['P_edge1_final']:.4f}, P_ee={r['summary']['P_ee_final']:.4f}, P_eb={r['summary']['P_eb_final']:.4f}, P_d={r['summary']['P_doub_bin_final']:.4f}, v={r['summary']['v_mean']:+.4f}, g2e={r['summary']['g2_zero_edge_final']:.3f}")
    out["wp_s3d0_T32"] = rows3

    # 4. Cross-polarization site-wise interaction check (gap+ s=1.5, U=pi, T=32)
    pr15, _, _, _ = build_exact_band_edge_wavepacket(nx_h, ly, ky0=0.0, sigma_y=1.5, y0=12.0, target_E=GAP_PLUS_E0)
    ph15 = project_even_sublattice(pr15, xs, ys).ravel()
    Psi15 = np.outer(ph15, ph15)
    rxp = evolve_two_photon(Psi15, U_h, nx, ly, xs, ys, U_int=np.pi, T=32, y0_init=12.0, cross_pol=True)
    rbin = evolve_two_photon(Psi15, U_h, nx, ly, xs, ys, U_int=np.pi, T=32, y0_init=12.0, cross_pol=False)
    out["cross_pol_vs_bin_wp_Upi"] = {"bin_wise": rbin["summary"], "site_wise": rxp["summary"]}
    print(f"  bin-wise vs site-wise U=pi: P_e1={rbin['summary']['P_edge1_final']:.4f} vs {rxp['summary']['P_edge1_final']:.4f}, g2e={rbin['summary']['g2_zero_edge_final']:.3f} vs {rxp['summary']['g2_zero_edge_final']:.3f}")

    # 5. Also verify finite-size convergence of NH gap+ U=pi (Lx=15,Ly=45 vs Lx=19,Ly=49)
    U_nh, _, _ = build_U_sparse_2d(nx_h, ly, alpha0=1.0 / 3.0, gamma_x=0.1, gamma_y=0.1, pbc_x=False, pbc_y=True, passive=True)
    rnh0 = evolve_two_photon(Psi15, U_nh, nx, ly, xs, ys, U_int=0.0, T=32, y0_init=12.0)
    rnhp = evolve_two_photon(Psi15, U_nh, nx, ly, xs, ys, U_int=np.pi, T=32, y0_init=12.0)
    out["nh_wp_conv_Lx19"] = {
        "U0_S2": rnh0["summary"]["S2_final"], "Upi_S2": rnhp["summary"]["S2_final"],
        "S2_ratio": rnhp["summary"]["S2_final"] / rnh0["summary"]["S2_final"],
        "Upi_P_edge1": rnhp["summary"]["P_edge1_final"],
        "Upi_P_doub": rnhp["summary"]["P_doub_bin_final"],
        "Upi_g2e": rnhp["summary"]["g2_zero_edge_final"],
    }
    print("  NH conv Lx=19:", out["nh_wp_conv_Lx19"])

    out["elapsed_sec"] = round(time.time() - t0, 2)
    with open(DATA_DIR / "twophoton_extras.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved twophoton_extras.json in {out['elapsed_sec']:.2f}s")


if __name__ == "__main__":
    main()

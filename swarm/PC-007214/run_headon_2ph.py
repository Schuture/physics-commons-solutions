"""Wide-lattice saved runs for head-on two-photon collision, pure_0/plus_i mirror symmetry,
sigma_y=3.0 wavepacket, and site-wise cross-polarization comparison.

Uses:
  - Lx=57, Ly=65 (M=7,410, dim Sym^2 = 27,457,755) for T=32 wavepacket and head-on runs
    (lossless pair norm S2 >= 0.99998, boundary_x_prob <= 3e-7, no y-displacement cut clipping).
  - Lx=57, Ly=55 (M=6,270, dim Sym^2 = 19,659,585) for T=26 local-injection runs
    (strictly wider than the causal light cone |x|,|y| <= 26; lossless pair norm S2 = 1.000000000000000).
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

    # === T=32 wavepacket / head-on lattice: Lx=57, Ly=65 ===
    nx_h, ly = 28, 65
    U_h, xs, ys = build_U_sparse_2d(nx_h, ly, alpha0=1.0 / 3.0, pbc_x=False, pbc_y=True)
    nx = len(xs)
    M = U_h.shape[0]
    dim2 = M * (M + 1) // 2
    out["setup"] = {"Lx": nx, "Ly": ly, "M": M, "dim_sym2": dim2}
    print(f"Setup (T=32): Lx={nx}, Ly={ly}, M={M}, dim(Sym^2)={dim2:,}", flush=True)

    # 1. Head-on collision |1_+, 1_-> (sigma_y=2.0, y0=+8 vs -8, T=32)
    p1r, _, _, _ = build_exact_band_edge_wavepacket(nx_h, ly, ky0=0.0, sigma_y=2.0, y0=+8.0, target_E=GAP_PLUS_E0)
    p2r, _, _, _ = build_exact_band_edge_wavepacket(nx_h, ly, ky0=0.0, sigma_y=2.0, y0=-8.0, target_E=GAP_MINUS_E0)
    p1 = project_even_sublattice(p1r, xs, ys).ravel()
    p2 = project_even_sublattice(p2r, xs, ys).ravel()
    ivecs_ho = ("rank2", p1, p2)
    ref_ho = evolve_two_photon(None, U_h, nx, ly, xs, ys, U_int=0.0, T=32, y0_init=0.0, record_every=1, init_vecs=ivecs_ho)
    ho_rows = [ref_ho["summary"]]
    s0 = ref_ho["summary"]
    print(
        f"  head-on U=+0.00: S2={s0['S2_final']:.6f}, P_e1={s0['P_edge1_final']:.4f}, "
        f"P_ee={s0['P_ee_final']:.4f}, P_eb={s0['P_eb_final']:.4f}, P_bb={s0['P_bb_final']:.4f}, "
        f"bx={s0['boundary_x_prob_final']:.2e}",
        flush=True,
    )
    for Uv in [np.pi / 4, np.pi / 2, np.pi, -np.pi / 2]:
        r = evolve_two_photon(
            None, U_h, nx, ly, xs, ys, U_int=Uv, T=32, y0_init=0.0,
            Psi_ref_hist=ref_ho["snapshots"], record_every=1, init_vecs=ivecs_ho,
        )
        s = r["summary"]
        ho_rows.append(s)
        print(
            f"  head-on U={Uv:+5.2f}: S2={s['S2_final']:.6f}, P_e1={s['P_edge1_final']:.4f}, "
            f"P_ee={s['P_ee_final']:.4f}, P_eb={s['P_eb_final']:.4f}, P_bb={s['P_bb_final']:.4f}, "
            f"P_dmax={s['P_doub_bin_max']:.4f}, ov0={s['overlap_U0_final']:.4f}, bx={s['boundary_x_prob_final']:.2e}",
            flush=True,
        )
    out["headon_T32"] = ho_rows

    # 3. Same gap+ wavepacket sigma_y = 3.0 (T=32, y0=12)
    pr3, _, _, _ = build_exact_band_edge_wavepacket(nx_h, ly, ky0=0.0, sigma_y=3.0, y0=12.0, target_E=GAP_PLUS_E0)
    ph3 = project_even_sublattice(pr3, xs, ys).ravel()
    ivecs_3 = ("rank1", ph3)
    ref3 = evolve_two_photon(None, U_h, nx, ly, xs, ys, U_int=0.0, T=32, y0_init=12.0, record_every=1, init_vecs=ivecs_3)
    rows3 = [ref3["summary"]]
    s30 = ref3["summary"]
    print(
        f"  wp s=3.0 U=+0.00: S2={s30['S2_final']:.6f}, P_e1={s30['P_edge1_final']:.4f}, "
        f"P_ee={s30['P_ee_final']:.4f}, P_eb={s30['P_eb_final']:.4f}, P_d={s30['P_doub_bin_final']:.4f}, "
        f"v={s30['v_mean']:+.4f}, g2e={s30['g2_zero_edge_final']:.3f}",
        flush=True,
    )
    for Uv in [np.pi / 4, np.pi, -np.pi / 4]:
        r = evolve_two_photon(
            None, U_h, nx, ly, xs, ys, U_int=Uv, T=32, y0_init=12.0,
            Psi_ref_hist=ref3["snapshots"], record_every=1, init_vecs=ivecs_3,
        )
        s = r["summary"]
        rows3.append(s)
        print(
            f"  wp s=3.0 U={Uv:+5.2f}: S2={s['S2_final']:.6f}, P_e1={s['P_edge1_final']:.4f}, "
            f"P_ee={s['P_ee_final']:.4f}, P_eb={s['P_eb_final']:.4f}, P_d={s['P_doub_bin_final']:.4f}, "
            f"v={s['v_mean']:+.4f}, g2e={s['g2_zero_edge_final']:.3f}, bx={s['boundary_x_prob_final']:.2e}",
            flush=True,
        )
    out["wp_s3d0_T32"] = rows3

    # 4. Cross-polarization site-wise interaction check (gap+ s=1.5, U=pi, T=32)
    pr15, _, _, _ = build_exact_band_edge_wavepacket(nx_h, ly, ky0=0.0, sigma_y=1.5, y0=12.0, target_E=GAP_PLUS_E0)
    ph15 = project_even_sublattice(pr15, xs, ys).ravel()
    ivecs_15 = ("rank1", ph15)
    ref15 = evolve_two_photon(None, U_h, nx, ly, xs, ys, U_int=0.0, T=32, y0_init=12.0, record_every=1, init_vecs=ivecs_15)
    rxp = evolve_two_photon(None, U_h, nx, ly, xs, ys, U_int=np.pi, T=32, y0_init=12.0, cross_pol=True, Psi_ref_hist=ref15["snapshots"], record_every=1, init_vecs=ivecs_15)
    rbin = evolve_two_photon(None, U_h, nx, ly, xs, ys, U_int=np.pi, T=32, y0_init=12.0, cross_pol=False, Psi_ref_hist=ref15["snapshots"], record_every=1, init_vecs=ivecs_15)
    out["cross_pol_vs_bin_wp_Upi"] = {"bin_wise": rbin["summary"], "site_wise": rxp["summary"]}
    print(
        f"  bin-wise vs site-wise U=pi: S2={rbin['summary']['S2_final']:.6f} vs {rxp['summary']['S2_final']:.6f}, "
        f"P_e1={rbin['summary']['P_edge1_final']:.4f} vs {rxp['summary']['P_edge1_final']:.4f}, "
        f"g2e={rbin['summary']['g2_zero_edge_final']:.3f} vs {rxp['summary']['g2_zero_edge_final']:.3f}",
        flush=True,
    )

    # === 2. Local (0,0) coin compare & mirror check on exact causal light-cone lattice Lx=57, Ly=55, T=26 ===
    nx_h_l, ly_l = 28, 55
    U_h_l, xs_l, ys_l = build_U_sparse_2d(nx_h_l, ly_l, alpha0=1.0 / 3.0, pbc_x=False, pbc_y=True)
    nx_l = len(xs_l)
    M_l = U_h_l.shape[0]
    dim2_l = M_l * (M_l + 1) // 2
    out["setup_local_T26"] = {"Lx": nx_l, "Ly": ly_l, "M": M_l, "dim_sym2": dim2_l}
    print(f"Setup (local T=26): Lx={nx_l}, Ly={ly_l}, M={M_l}, dim(Sym^2)={dim2_l:,}", flush=True)

    ix0 = int(np.where(xs_l == 0)[0][0])
    iy0 = int(np.where(ys_l == 0)[0][0])
    out["local_coin_compare_T26"] = {}
    for lbl, cvec, u_list in [
        ("plus_i", np.array([1.0, 1j]) / np.sqrt(2.0), [0.0, np.pi / 4, -np.pi / 4]),
        ("pure_0", np.array([1.0, 0.0]), [0.0, np.pi / 4, -np.pi / 4, np.pi]),
    ]:
        phi_s = np.zeros((nx_l, ly_l, 2), dtype=np.complex128)
        phi_s[ix0, iy0, :] = cvec
        ivecs_s = ("rank1", phi_s.ravel())
        ref = evolve_two_photon(None, U_h_l, nx_l, ly_l, xs_l, ys_l, U_int=0.0, T=26, y0_init=0.0, record_every=1, init_vecs=ivecs_s)
        rows = [ref["summary"]]
        sr = ref["summary"]
        print(
            f"  [{lbl}] U=+0.00: S2={sr['S2_final']:.6f}, P_e1={sr['P_edge1_final']:.4f}, "
            f"P-={sr['P_neg_final']:.4f}, P+={sr['P_pos_final']:.4f}, P_d={sr['P_doub_bin_final']:.4f}, "
            f"g2e={sr['g2_zero_edge_final']:.3f}",
            flush=True,
        )
        for Uv in u_list[1:]:
            r = evolve_two_photon(
                None, U_h_l, nx_l, ly_l, xs_l, ys_l, U_int=Uv, T=26, y0_init=0.0,
                Psi_ref_hist=ref["snapshots"], record_every=1, init_vecs=ivecs_s,
            )
            s = r["summary"]
            rows.append(s)
            print(
                f"  [{lbl}] U={Uv:+5.2f}: S2={s['S2_final']:.6f}, P_e1={s['P_edge1_final']:.4f}, "
                f"P-={s['P_neg_final']:.4f}, P+={s['P_pos_final']:.4f}, P_d={s['P_doub_bin_final']:.4f}, "
                f"g2e={s['g2_zero_edge_final']:.3f}, ov0={s['overlap_U0_final']:.4f}, bx={s['boundary_x_prob_final']:.2e}",
                flush=True,
            )
        out["local_coin_compare_T26"][lbl] = rows

    out["elapsed_sec"] = round(time.time() - t0, 2)
    with open(DATA_DIR / "twophoton_extras.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved twophoton_extras.json in {out['elapsed_sec']:.2f}s", flush=True)


if __name__ == "__main__":
    main()

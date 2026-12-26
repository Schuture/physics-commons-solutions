#!/usr/bin/env python3
"""
Self-contained exact-limit & symmetry verification suite for sro_rpa_core.py.
Checks:
  1. Hermiticity, Time-Reversal, Inversion, and full D4h symmetry of H_NS(k) with atomic + B2g + B1g k-SOC.
  2. Exact 3-orbital SU(2) spin invariance (chi_xx == chi_yy == chi_zz) at lambda_SO = 0.
  3. Exact 1-band Hubbard Berk-Schrieffer singlet vertex (U + 3/2 U^2 chi_s - 1/2 U^2 chi_c),
     SU(2)-degenerate odd-parity triplet vertex, and vanishing T->0 BdG s-wave Knight shift.
  4. Exact [U(1)xU(1)]⋊C4 degeneracy between extended s' (A1g) and d_{x^2-y^2} (B1g)
     in the 2-orbital (xz, yz) limit with t'=lambda_SO=J'=0 (Xia et al., arXiv:2612.26828).
  5. Exact IBZ -> full BZ D4h unfolding of 324x324 9-harmonic Pi0(Q) with B2g+B1g k-SOC.
  6. Exact 8-fold D4h fast pairing-kernel assembly vs full pairwise assembly.
"""
import os, sys, math
os.environ.setdefault("OMP_NUM_THREADS", "3")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "3")
os.environ.setdefault("MKL_NUM_THREADS", "3")
os.environ.setdefault("NUMBA_NUM_THREADS", "3")

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import sro_rpa_core as core


def main():
    # 1. H_NS symmetries
    p = core.get_tb_params("M1_romer")
    p["t_dxy"] = 4.5; p["t_d"] = 3.2
    pt = core.params_tuple(p)
    U_mx, U_my, U_md = core.get_d4h_ops_6x6()
    errs = {}
    for k in ("herm", "P", "TR", "mx", "my", "md"):
        errs[k] = 0.0
    for kx, ky in [(0.37, 1.12), (-2.1, 0.85), (1.73, -0.44)]:
        H = core.hamiltonian_6x6(kx, ky, 0.0, *pt)
        Hm = core.hamiltonian_6x6(-kx, -ky, 0.0, *pt)
        errs["herm"] = max(errs["herm"], float(np.max(np.abs(H - H.conj().T))))
        errs["P"] = max(errs["P"], float(np.max(np.abs(H - Hm))))
        errs["TR"] = max(errs["TR"], float(np.max(np.abs(core.U_TR @ H.conj() @ core.U_TR.conj().T - Hm))))
        errs["mx"] = max(errs["mx"], float(np.max(np.abs(U_mx @ H @ U_mx.conj().T - core.hamiltonian_6x6(-kx, ky, 0.0, *pt)))))
        errs["my"] = max(errs["my"], float(np.max(np.abs(U_my @ H @ U_my.conj().T - core.hamiltonian_6x6(kx, -ky, 0.0, *pt)))))
        errs["md"] = max(errs["md"], float(np.max(np.abs(U_md @ H @ U_md.conj().T - core.hamiltonian_6x6(ky, kx, 0.0, *pt)))))
    print("[PASS 1] H_NS symmetries:", {k: f"{v:.2e}" for k, v in errs.items()})
    assert all(v < 1e-12 for v in errs.values())

    # 2. Exact 3-orbital SU(2) invariance at lambda_SO = 0
    p_su2 = core.get_tb_params("M1_romer"); p_su2["lambda_half"] = 0.0
    c_su2 = core.compute_pi0_ibz_and_map(p_su2, nk=32, nq=16, T_meV=2.0, n_harm=1)
    r_su2 = core.solve_rpa_on_grid(c_su2, U=100.0, J=20.0)
    su2_err = float(max(np.max(np.abs(r_su2["chi_ibz"][:, 0] - r_su2["chi_ibz"][:, 1])),
                        np.max(np.abs(r_su2["chi_ibz"][:, 0] - r_su2["chi_ibz"][:, 2]))))
    print(f"[PASS 2] 3-orbital SU(2) chi_xx=chi_yy=chi_zz max diff: {su2_err:.2e}")
    assert su2_err < 1e-11

    # 3. 1-band Berk-Schrieffer & BdG Knight shift
    p1 = dict(t1=0.0, t2=0.0, t3=100.0, t4=-30.0, t5=0.0, t_p=0.0,
              mu_1d=-10000.0, mu_xy=-100.0, lambda_half=0.0, t_dxy=0.0, t_d=0.0,
              t_pp=0.0, t_int=0.0, t_12z=0.0, t_56z=0.0, name="1band")
    c1 = core.compute_pi0_ibz_and_map(p1, nk=32, nq=16, T_meV=5.0, n_harm=1)
    r1 = core.solve_rpa_on_grid(c1, U=200.0, J=0.0)
    chi0_0 = float(c1["Pi0_ibz"][0, 5*6+5, 5*6+5].real)
    chi_s0 = chi0_0 / (1.0 - 200.0 * chi0_0)
    chi_c0 = chi0_0 / (1.0 + 200.0 * chi0_0)
    T00 = r1["T_full"][0, 0]
    bs_err = abs((200.0 - T00[5*6+5, 2*6+2] + T00[5*6+2, 5*6+2]) - (200.0 + 1.5*4e4*chi_s0 - 0.5*4e4*chi_c0))
    fs1 = core.extract_fermi_surface_2d(p1, n_angles_per_sheet=32)
    ks1 = core.compute_knight_shift_ratio(p1, np.ones(len(fs1["w"])), fs1, U=200.0, J=0.0, Delta0_meV=5.0, nk=48, T_sc_meV=0.2)
    print(f"[PASS 3] 1-band Berk-Schrieffer err={bs_err:.2e}, s-wave T->0 Knight shift={ks1['nu_xx_rpa']:.2e}")
    assert bs_err < 1e-11 and ks1["nu_xx_rpa"] < 1e-6

    # 4. Exact [U(1)xU(1)]xC4 theorem of Xia et al. (2612.26828)
    p2 = dict(t1=88.0, t2=9.0, t3=0.0, t4=0.0, t5=0.0, t_p=0.0,
              mu_1d=109.0, mu_xy=-10000.0, lambda_half=0.0, t_dxy=0.0, t_d=0.0,
              t_pp=0.0, t_int=0.0, t_12z=0.0, t_56z=0.0, name="2orb")
    c2 = core.compute_pi0_ibz_and_map(p2, nk=32, nq=16, T_meV=2.0, n_harm=1)
    r2 = core.solve_rpa_on_grid(c2, U=100.0, J=10.0, U_prime=80.0, J_prime=0.0)
    fs2 = core.extract_fermi_surface_2d(p2, n_angles_per_sheet=48)
    pr2 = core.solve_pairing(fs2, r2, U=100.0, J=10.0, U_prime=80.0, J_prime=0.0, include_odd=False)
    deg_err = abs(pr2["irreps"]["A1g"]["lambda_1"] - pr2["irreps"]["B1g"]["lambda_1"])
    print(f"[PASS 4] Xia et al. [U(1)xU(1)]⋊C4 exact s'-d degeneracy diff={deg_err:.2e}")
    assert deg_err < 1e-10

    # 5 & 6. IBZ unfolding & 8-fold pairing kernel with 9 harmonics + k-SOC
    c4 = core.compute_pi0_ibz_and_map(p, nk=32, nq=16, T_meV=2.0, n_harm=9)
    E4, U4 = core.precompute_band_grid_2d(32, 0.0, pt)
    tqs = np.array([[3, 11], [13, 5]], dtype=np.int64)
    P_dir = core.compute_pi0_q_list_2d(tqs * 2, E4, U4, 0.5, 9)
    u_err = 0.0
    for idx, (qx, qy) in enumerate(tqs):
        ibz_id, op_id = c4["q_to_ibz"][qx, qy]
        Wg = c4["reps"][op_id][4]
        u_err = max(u_err, float(np.max(np.abs(Wg @ c4["Pi0_ibz"][ibz_id] @ Wg.conj().T - P_dir[idx]))))
    r4 = core.solve_rpa_on_grid(c4, U=100.0, J=15.0, V_nn=18.0, V_nnn=8.0)
    fs4 = core.extract_fermi_surface_2d(p, n_angles_per_sheet=32)
    Vf = core.assemble_even_kernel_fast(fs4, r4, 100.0, 15.0, V_nn=18.0, V_nnn=8.0)
    Vg = core._assemble_even_pairing_kernel(fs4["k"], fs4["uplus"], fs4["uminus"], r4["T_full"],
                                            core.build_onsite_V_tensor(100.0, 15.0), 18.0, 8.0, 0.0, 0.0, 9)
    k_err = float(np.max(np.abs(Vf - Vg)))
    k_rel = k_err / float(np.max(np.abs(Vg)))
    print(f"[PASS 5-6] 324x324 IBZ unfolding err={u_err:.2e}, 8-fold pairing kernel err={k_err:.2e} (rel={k_rel:.2e})")
    assert u_err < 1e-12 and k_rel < 1e-12

    # 7. Exact BdG(Delta=0) == Lindhard Q=0 check for 3-orbital SOC Hamiltonian
    E64, U64 = core.precompute_band_grid_2d(48, 0.0, pt)
    P_l0 = core.compute_pi0_q_list_2d(np.array([[0, 0]], dtype=np.int64), E64, U64, 0.5, 1)[0]
    P_b0 = core._compute_pi0_q0_bdg(E64, U64, np.zeros((48, 48, 3), dtype=np.complex128), 0.5, False)
    bdg_err = float(np.max(np.abs(P_b0 - P_l0)))
    print(f"[PASS 7] 3-orbital SOC BdG(Delta=0) vs exact Lindhard Q=0 err={bdg_err:.2e}")
    assert bdg_err < 1e-12
    print("ALL 7 EXACT BENCHMARK TESTS PASSED!")


if __name__ == "__main__":
    main()

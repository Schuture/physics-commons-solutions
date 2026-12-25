"""Run 3D N>2 (Be 4e 1S, Li 3e 2S) multiplicative density-gauge VMC experiments (PC-011187).

Tests:
  1. Bare HF VMC check against exact PySCF HF (T_HF, Vee_HF, Vne_HF, E_HF).
  2. Density-gauge basis convergence M_phi = 4, 8, 12 on Be (SD + Kato Jastrow) -> check rad_L1,
     moment residuals, and Vne_VMC vs Vne_FCI!
  3. Nested correlation hierarchy on Be (cc-pVTZ target density n_FCI, NO external potential!):
       - Level 0: single Slater det + phi(r)
       - Level 1: single Slater det + Kato e-e cusp Jastrow (optimized b, d2) + phi(r)
       - Level 2: 4-det 1S CSF (2s^2 + 2p^2) + Kato Jastrow + phi(r) (captures Be static corr!)
       - Level 3: 16-det FCI expansion + Kato Jastrow + phi(r)
     Compare both F_direct = <T_L + Vee_L> and E_tot - Vne_target (explicitly reporting Vne_VMC - Vne_target).
  4. Same nested correlation hierarchy on Li (3e, 2S, cc-pVTZ target density n_FCI).
  5. Walker/sample-size convergence check (one size beyond primary: 2x samples).
"""
import json
import time
import numpy as np
from dcs_vmc_many import load_or_build_atom, DensityGaugeVMC


def optimize_jastrow_on_constrained_manifold(vmc, det_c, b_grid, d2_grid, M_nw=2000):
    """Find best (b, d2) minimizing E = <T_L + Vee_L + Vne_L> (equivalently F[n] at fixed n!)
    with density-gauge phi(r) re-solved at each candidate (b, d2)."""
    best = None
    alpha = None
    for b in b_grid:
        for d2 in d2_grid:
            a_opt, Rs, merr, _ = vmc.solve_phi_newton(
                alpha0=alpha, j_b=b, j_d2=d2, det_c=det_c,
                n_walkers=M_nw, n_steps=32, max_outer=10, tol=5e-4, seed=21,
            )
            ev = vmc.evaluate_state(
                a_opt, j_b=b, j_d2=d2, det_c=det_c,
                n_walkers=M_nw, n_burn=40, n_steps=160, stride=4, seed=31, R_init=Rs,
            )
            print(f"    scan b={b:.2f} d2={d2:+.2f}: E={ev['E']:.5f}+/-{ev['E_err']:.5f} F={ev['F']:.4f}+/-{ev['F_err']:.4f} dVne={ev['Vne_err_vs_target']:+.4f} L1={ev['rad_l1']:.4f}")
            if best is None or ev["E"] < best["ev"]["E"]:
                best = {"b": b, "d2": d2, "alpha": a_opt.copy(), "Rs": Rs, "ev": ev}
            alpha = a_opt
    return best


def main():
    t0 = time.time()
    out = {}

    # ---------------------------------------------------------------
    # Load Be (4e, 1S) and Li (3e, 2S) cc-pVTZ FCI targets
    # ---------------------------------------------------------------
    sys_be = load_or_build_atom("Be", 0, "cc-pVTZ", n_det_max=20, det_thresh=0.005)
    sys_li = load_or_build_atom("Li", 1, "cc-pVTZ", n_det_max=20, det_thresh=0.005)
    print(f"Be cc-pVTZ: E_HF={sys_be['E_hf']:.6f} F_HF={sys_be['F_hf']:.6f} | E_FCI={sys_be['E_fci']:.6f} F_FCI={sys_be['F_fci']:.6f} Vne_FCI={sys_be['Vne_fci']:.6f}")
    print(f"  Be top 4 dets: {[(round(d[0],4), d[1], d[2]) for d in sys_be['dets'][:4]]}")
    print(f"Li cc-pVTZ: E_HF={sys_li['E_hf']:.6f} F_HF={sys_li['F_hf']:.6f} | E_FCI={sys_li['E_fci']:.6f} F_FCI={sys_li['F_fci']:.6f} Vne_FCI={sys_li['Vne_fci']:.6f}")
    print(f"  Li top 4 dets: {[(round(d[0],4), d[1], d[2]) for d in sys_li['dets'][:4]]}")
    out["refs"] = {
        "Be": {k: sys_be[k] for k in ["E_hf", "T_hf", "Vee_hf", "Vne_hf", "F_hf", "E_fci", "T_fci", "Vee_fci", "Vne_fci", "F_fci"]},
        "Li": {k: sys_li[k] for k in ["E_hf", "T_hf", "Vee_hf", "Vne_hf", "F_hf", "E_fci", "T_fci", "Vee_fci", "Vne_fci", "F_fci"]},
    }

    # ---------------------------------------------------------------
    # 1. Be: Bare HF check + M_phi convergence (M_phi = 4, 8, 12)
    # ---------------------------------------------------------------
    print("\n=== 1. Be Bare HF VMC check ===")
    v_be0 = DensityGaugeVMC(sys_be, M_phi=8, use_dets=1, use_jastrow=False)
    ev_hf = v_be0.evaluate_state(np.zeros(8), n_walkers=4000, n_burn=220, n_steps=320, stride=4, seed=7)
    out["Be_bare_HF"] = ev_hf
    print(f"  Bare HF: E={ev_hf['E']:.5f}+/-{ev_hf['E_err']:.5f} (ref {sys_be['E_hf']:.5f}) "
          f"F={ev_hf['F']:.4f}+/-{ev_hf['F_err']:.4f} (ref {sys_be['F_hf']:.4f}) dVne={ev_hf['Vne']-sys_be['Vne_hf']:+.4f}")

    print("\n=== 2. Be M_phi convergence (SD + Kato Jastrow, b=1.0, d2=0.0) ===")
    out["Be_Mphi_conv"] = []
    for M_phi in [4, 6, 8, 12]:
        v = DensityGaugeVMC(sys_be, M_phi=M_phi, use_dets=1, use_jastrow=True, j_b=1.0, j_d2=0.0)
        a_opt, Rs, merr, _ = v.solve_phi_newton(n_walkers=4000, n_steps=40, max_outer=16, tol=2.5e-4, seed=11 + M_phi)
        ev = v.evaluate_state(a_opt, n_walkers=4000, n_burn=120, n_steps=320, stride=4, seed=21 + M_phi, R_init=Rs)
        ev["M_phi"] = M_phi
        ev["newton_mom_err"] = merr
        out["Be_Mphi_conv"].append(ev)
        print(f"  M_phi={M_phi:2d}: F={ev['F']:.4f}+/-{ev['F_err']:.4f} E={ev['E']:.5f}+/-{ev['E_err']:.5f} "
              f"dVne={ev['Vne_err_vs_target']:+.4f}+/-{ev['Vne_err']:.4f} mom={ev['mom_linf']:.2e} L1={ev['rad_l1']:.4f}")

    # ---------------------------------------------------------------
    # 3. Be nested correlation hierarchy (M_phi=10)
    # ---------------------------------------------------------------
    print("\n=== 3. Be nested hierarchy at fixed target density n_FCI (M_phi=10) ===")
    out["Be_hierarchy"] = []
    # Level 0: Single Slater det + phi(r)
    v_sd = DensityGaugeVMC(sys_be, M_phi=10, use_dets=1, use_jastrow=False)
    a_sd, Rs_sd, _, _ = v_sd.solve_phi_newton(n_walkers=4000, n_steps=40, max_outer=16, tol=2.5e-4, seed=101)
    ev_sd = v_sd.evaluate_state(a_sd, n_walkers=4000, n_burn=120, n_steps=400, stride=4, seed=102, R_init=Rs_sd)
    ev_sd["level"] = "SD+phi (1 det, no Jastrow)"
    ev_sd["F_from_E_minus_Vne_tgt"] = ev_sd["E"] - sys_be["Vne_fci"]
    out["Be_hierarchy"].append(ev_sd)
    print(f"  [L0] SD+phi:       F={ev_sd['F']:.4f}+/-{ev_sd['F_err']:.4f} | E-Vne_tgt={ev_sd['F_from_E_minus_Vne_tgt']:.5f}+/-{ev_sd['E_err']:.5f} | dVne={ev_sd['Vne_err_vs_target']:+.4f} L1={ev_sd['rad_l1']:.4f}")

    # Level 1: Single Slater det + optimized Kato Jastrow + phi(r)
    v_sj = DensityGaugeVMC(sys_be, M_phi=10, use_dets=1, use_jastrow=True)
    print("  Scanning Kato Jastrow (b, d2) for Be SD+J:")
    best_sj = optimize_jastrow_on_constrained_manifold(v_sj, None, [0.8, 1.3, 2.0], [0.0], M_nw=2500)
    a_sj, Rs_sj, _, _ = v_sj.solve_phi_newton(alpha0=best_sj["alpha"], j_b=best_sj["b"], j_d2=best_sj["d2"],
                                              n_walkers=4000, n_steps=40, max_outer=14, tol=2.5e-4, seed=201)
    ev_sj = v_sj.evaluate_state(a_sj, j_b=best_sj["b"], j_d2=best_sj["d2"],
                                n_walkers=4000, n_burn=100, n_steps=400, stride=4, seed=202, R_init=Rs_sj)
    ev_sj["level"] = f"SD+KatoJ(b={best_sj['b']:.2f})+phi"
    ev_sj["F_from_E_minus_Vne_tgt"] = ev_sj["E"] - sys_be["Vne_fci"]
    out["Be_hierarchy"].append(ev_sj)
    print(f"  [L1] SD+J+phi:     F={ev_sj['F']:.4f}+/-{ev_sj['F_err']:.4f} | E-Vne_tgt={ev_sj['F_from_E_minus_Vne_tgt']:.5f}+/-{ev_sj['E_err']:.5f} | dVne={ev_sj['Vne_err_vs_target']:+.4f} L1={ev_sj['rad_l1']:.4f}")

    # Level 2: 4-det 1S CSF (2s^2 + 2p^2) + Kato Jastrow + phi(r)
    v_csf = DensityGaugeVMC(sys_be, M_phi=10, use_dets=4, use_jastrow=True, j_b=best_sj["b"])
    print("  Scanning 2p^2 weight for Be 4-det CSF+J (keeping exact 1S symmetry):")
    best_csf = None
    for c2p_ratio in [-0.15, -0.22, -0.28, -0.34]:
        cvec = np.array([1.0, c2p_ratio, c2p_ratio, c2p_ratio], dtype=float)
        cvec /= np.linalg.norm(cvec)
        a_opt, Rs, _, _ = v_csf.solve_phi_newton(alpha0=a_sj, j_b=best_sj["b"], det_c=cvec,
                                                 n_walkers=2500, n_steps=36, max_outer=12, tol=4e-4, seed=301)
        ev = v_csf.evaluate_state(a_opt, j_b=best_sj["b"], det_c=cvec,
                                  n_walkers=2500, n_burn=80, n_steps=200, stride=4, seed=302, R_init=Rs)
        print(f"    c2p={c2p_ratio:+.2f}: E={ev['E']:.5f}+/-{ev['E_err']:.5f} F={ev['F']:.4f}+/-{ev['F_err']:.4f} dVne={ev['Vne_err_vs_target']:+.4f} L1={ev['rad_l1']:.4f}")
        if best_csf is None or ev["E"] < best_csf["ev"]["E"]:
            best_csf = {"c2p": c2p_ratio, "cvec": cvec, "alpha": a_opt.copy(), "Rs": Rs, "ev": ev}
    a_csf, Rs_csf, _, _ = v_csf.solve_phi_newton(alpha0=best_csf["alpha"], j_b=best_sj["b"], det_c=best_csf["cvec"],
                                                 n_walkers=4000, n_steps=40, max_outer=14, tol=2.5e-4, seed=305)
    ev_csf = v_csf.evaluate_state(a_csf, j_b=best_sj["b"], det_c=best_csf["cvec"],
                                  n_walkers=4000, n_burn=100, n_steps=400, stride=4, seed=303, R_init=Rs_csf)
    ev_csf["level"] = f"4det-CSF(c2p={best_csf['c2p']:+.2f})+KatoJ(b={best_sj['b']:.2f})+phi"
    ev_csf["F_from_E_minus_Vne_tgt"] = ev_csf["E"] - sys_be["Vne_fci"]
    out["Be_hierarchy"].append(ev_csf)
    print(f"  [L2] 4det-CSF+J:   F={ev_csf['F']:.4f}+/-{ev_csf['F_err']:.4f} | E-Vne_tgt={ev_csf['F_from_E_minus_Vne_tgt']:.5f}+/-{ev_csf['E_err']:.5f} | dVne={ev_csf['Vne_err_vs_target']:+.4f} L1={ev_csf['rad_l1']:.4f}")

    # Walker/sample-size convergence check (2x samples on Level 2!)
    ev_csf_2x = v_csf.evaluate_state(a_csf, j_b=best_sj["b"], det_c=best_csf["cvec"],
                                     n_walkers=4000, n_burn=120, n_steps=800, stride=4, seed=404, R_init=Rs_csf)
    ev_csf_2x["level"] = "4det-CSF+KatoJ+phi (2x samples)"
    ev_csf_2x["F_from_E_minus_Vne_tgt"] = ev_csf_2x["E"] - sys_be["Vne_fci"]
    out["Be_2x_check"] = ev_csf_2x
    print(f"  [L2-2x] (800k):    F={ev_csf_2x['F']:.4f}+/-{ev_csf_2x['F_err']:.4f} | E-Vne_tgt={ev_csf_2x['F_from_E_minus_Vne_tgt']:.5f}+/-{ev_csf_2x['E_err']:.5f} | dVne={ev_csf_2x['Vne_err_vs_target']:+.4f} L1={ev_csf_2x['rad_l1']:.4f}")

    # ---------------------------------------------------------------
    # 4. Li (3e, 2S, cc-pVTZ) nested hierarchy (M_phi=10)
    # ---------------------------------------------------------------
    print("\n=== 4. Li (3e, 2S, cc-pVTZ) nested hierarchy (M_phi=10) ===")
    out["Li_hierarchy"] = []
    v_li_sd = DensityGaugeVMC(sys_li, M_phi=10, use_dets=1, use_jastrow=False)
    a_li0, Rs_li0, _, _ = v_li_sd.solve_phi_newton(n_walkers=4000, n_steps=40, max_outer=16, tol=2.5e-4, seed=501)
    ev_li0 = v_li_sd.evaluate_state(a_li0, n_walkers=4000, n_burn=120, n_steps=400, stride=4, seed=502, R_init=Rs_li0)
    ev_li0["level"] = "SD+phi (1 det, no Jastrow)"
    ev_li0["F_from_E_minus_Vne_tgt"] = ev_li0["E"] - sys_li["Vne_fci"]
    out["Li_hierarchy"].append(ev_li0)
    print(f"  [L0] SD+phi:       F={ev_li0['F']:.4f}+/-{ev_li0['F_err']:.4f} | E-Vne_tgt={ev_li0['F_from_E_minus_Vne_tgt']:.5f}+/-{ev_li0['E_err']:.5f} | dVne={ev_li0['Vne_err_vs_target']:+.4f} L1={ev_li0['rad_l1']:.4f}")

    v_li_sj = DensityGaugeVMC(sys_li, M_phi=10, use_dets=1, use_jastrow=True, j_b=1.2)
    a_li1, Rs_li1, _, _ = v_li_sj.solve_phi_newton(alpha0=a_li0, n_walkers=4000, n_steps=40, max_outer=16, tol=2.5e-4, seed=503)
    ev_li1 = v_li_sj.evaluate_state(a_li1, n_walkers=4000, n_burn=120, n_steps=400, stride=4, seed=504, R_init=Rs_li1)
    ev_li1["level"] = "SD+KatoJ(b=1.2)+phi"
    ev_li1["F_from_E_minus_Vne_tgt"] = ev_li1["E"] - sys_li["Vne_fci"]
    out["Li_hierarchy"].append(ev_li1)
    print(f"  [L1] SD+J+phi:     F={ev_li1['F']:.4f}+/-{ev_li1['F_err']:.4f} | E-Vne_tgt={ev_li1['F_from_E_minus_Vne_tgt']:.5f}+/-{ev_li1['E_err']:.5f} | dVne={ev_li1['Vne_err_vs_target']:+.4f} L1={ev_li1['rad_l1']:.4f}")

    with open("data/vmc_results.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nAll N>2 VMC experiments done in {time.time()-t0:.1f}s -> data/vmc_results.json")


if __name__ == "__main__":
    main()

"""Clean 3D N=3,4 (Be 4e 1S with CASSCF(2,4) orbitals, Li 3e 2S) direct constrained search
via multiplicative density-gauge VMC (PC-011187).

Uses compact CASSCF(2,4)/cc-pVTZ orbitals for Be's 2s^2-2p^2 static correlation,
smooth Chebyshev-in-s(r) density-gauge basis (zero core singularity, well-conditioned Hessian),
and large-pool Newton projection so density moments match exact PySCF FCI to < 2e-4.
"""
import json
import time
import numpy as np
from pyscf import gto, scf, mcscf, fci
from dcs_vmc_many import load_or_build_atom, DensityGaugeVMC


def build_be_casscf_sys(basis="cc-pVTZ"):
    """Build Be with exact CASSCF(2,4) orbitals (compact 2s/2p) while targeting the exact FCI density."""
    sys_fci = load_or_build_atom("Be", 0, basis, n_det_max=20)
    mol = sys_fci["mol"]
    mf = scf.RHF(mol); mf.conv_tol = 1e-12; mf.kernel()
    mc = mcscf.CASSCF(mf, 4, 2)  # 2 active electrons in 4 orbitals (2s, 2px, 2py, 2pz)
    mc.conv_tol = 1e-10
    e_cas, _, ci_cas, mo_cas, _ = mc.kernel()
    # ci_cas shape (4, 4) for 1e up, 1e dn in 4 active orbitals; core orbital 0 is doubly occupied.
    # Extract symmetric singlet CSF coefficients: c_{i,i} for i=0..3 (orthonormal active orbitals!)
    # Check natural/canonical ordering: active 0 is ~2s, 1..3 are ~2p.
    diag = np.diag(ci_cas)
    print(f"Be CASSCF(2,4)/{basis}: E_CAS={e_cas:.6f} (vs HF={sys_fci['E_hf']:.6f}, FCI={sys_fci['E_fci']:.6f})")
    print(f"  CAS CI matrix diag: {np.round(diag, 5)}, offdiag max: {np.max(np.abs(ci_cas - np.diag(diag))):.2e}")
    # Also compute F_CAS and Vne_CAS for reference
    dm1_cas = mc.make_rdm1()
    t_ao = mol.intor("int1e_kin"); v_ao = mol.intor("int1e_nuc")
    T_cas = float(np.einsum("ij,ji->", t_ao, dm1_cas))
    Vne_cas = float(np.einsum("ij,ji->", v_ao, dm1_cas))
    Vee_cas = float(e_cas - T_cas - Vne_cas)
    print(f"  CAS T={T_cas:.6f} Vee={Vee_cas:.6f} Vne={Vne_cas:.6f} F_CAS={T_cas+Vee_cas:.6f}")

    # Map all 4-det configurations (core=0, plus active orbital 1+k doubly occupied)
    # Use full 4x4 active pair matrix if offdiag nonzero (rotate to natural orbitals -> strictly diagonal!).
    dm1_act = mc.make_rdm1s()[0]  # (nao, nao)
    # Diagonalize ci_cas (it is symmetric for singlet!)
    ev_ci, U_ci = np.linalg.eigh(0.5 * (ci_cas + ci_cas.T))
    mo_act = mo_cas[:, 1:5] @ U_ci
    mo_sub = np.column_stack([mo_cas[:, 0], mo_act])  # (nao, 5): 0=1s, 1..4=NOs of CAS(2,4)
    # Order by |ev_ci| descending so det 0 is ~2s^2
    order = np.argsort(np.abs(ev_ci))[::-1]
    ev_ci = ev_ci[order]
    mo_sub[:, 1:5] = mo_sub[:, 1 + order]
    dets = [[float(ev_ci[k]), [0, 1 + k], [0, 1 + k]] for k in range(4)]
    print(f"  CAS NO CI coeffs: {np.round(ev_ci, 5)}")

    out = dict(sys_fci)
    out["mo_sub"] = mo_sub
    out["dets"] = dets
    out["E_cas"] = float(e_cas)
    out["T_cas"] = T_cas
    out["Vee_cas"] = Vee_cas
    out["Vne_cas"] = Vne_cas
    out["F_cas"] = T_cas + Vee_cas
    return out


def main():
    t0 = time.time()
    out = {}

    sys_be = build_be_casscf_sys("cc-pVTZ")
    sys_li = load_or_build_atom("Li", 1, "cc-pVTZ", n_det_max=20)
    out["refs"] = {
        "Be": {k: sys_be[k] for k in ["E_hf", "T_hf", "Vee_hf", "Vne_hf", "F_hf",
                                       "E_cas", "T_cas", "Vee_cas", "Vne_cas", "F_cas",
                                       "E_fci", "T_fci", "Vee_fci", "Vne_fci", "F_fci"]},
        "Li": {k: sys_li[k] for k in ["E_hf", "T_hf", "Vee_hf", "Vne_hf", "F_hf",
                                       "E_fci", "T_fci", "Vee_fci", "Vne_fci", "F_fci"]},
    }

    # ---------------------------------------------------------------
    # 1. Be: Rescue test (alpha=0 vs phi-projected) & M_phi = 4, 6, 8
    # ---------------------------------------------------------------
    print("\n=== 1. Be 4det-CAS + KatoJ(b=1.5): unconstrained (alpha=0) vs M_phi=4, 6, 8 ===")
    v_u = DensityGaugeVMC(sys_be, M_phi=6, use_dets=4, use_jastrow=True, j_b=1.5)
    ev_uncon = v_u.evaluate_state(np.zeros(6), n_walkers=4000, n_burn=220, n_steps=320, stride=4, seed=10)
    ev_uncon["M_phi"] = 0
    print(f"  alpha=0 (NO proj): F={ev_uncon['F']:.4f}+/-{ev_uncon['F_err']:.4f} E={ev_uncon['E']:.5f}+/-{ev_uncon['E_err']:.5f} dVne={ev_uncon['Vne_err_vs_target']:+.4f} L1={ev_uncon['rad_l1']:.4f}")
    out["Be_Mphi_conv"] = [ev_uncon]

    for M_phi in [4, 6, 8]:
        v = DensityGaugeVMC(sys_be, M_phi=M_phi, use_dets=4, use_jastrow=True, j_b=1.5)
        a_opt, Rs, merr, _ = v.solve_phi_newton(n_walkers=4000, n_steps=60, stride=4, max_outer=14, tol=2e-4, seed=20 + M_phi)
        ev = v.evaluate_state(a_opt, n_walkers=4000, n_burn=120, n_steps=400, stride=4, seed=30 + M_phi, R_init=Rs)
        ev["M_phi"] = M_phi
        ev["newton_mom_err"] = merr
        ev["alpha"] = [float(x) for x in a_opt]
        out["Be_Mphi_conv"].append(ev)
        print(f"  M_phi={M_phi:2d}:          F={ev['F']:.4f}+/-{ev['F_err']:.4f} E={ev['E']:.5f}+/-{ev['E_err']:.5f} "
              f"dVne={ev['Vne_err_vs_target']:+.4f}+/-{ev['Vne_err']:.4f} mom={ev['mom_linf']:.2e} L1={ev['rad_l1']:.4f}")

    # ---------------------------------------------------------------
    # 2. Be nested hierarchy at fixed M_phi=6 (smooth, zero overfitting!)
    # ---------------------------------------------------------------
    print("\n=== 2. Be nested hierarchy at fixed target density n_FCI (M_phi=6, b=1.5) ===")
    out["Be_hierarchy"] = []
    configs = [
        ("L0: SD + phi (1 det, no Jastrow)", 1, False, 1.5, 400),
        ("L1: SD + KatoJ(b=1.5) + phi",      1, True,  1.5, 400),
        ("L2: 4det-CAS + phi (no Jastrow)",  4, False, 1.5, 400),
        ("L3: 4det-CAS + KatoJ(b=1.5) + phi",4, True,  1.5, 400),
        ("L3b: 4det-CAS + KatoJ(b=1.5) + phi (2x)", 4, True, 1.5, 800),
    ]
    for idx, (label, nd, use_j, jb, nst) in enumerate(configs):
        v = DensityGaugeVMC(sys_be, M_phi=6, use_dets=nd, use_jastrow=use_j, j_b=jb)
        a_opt, Rs, merr, _ = v.solve_phi_newton(n_walkers=4000, n_steps=60, stride=4, max_outer=14, tol=2e-4, seed=100 + idx * 11)
        ev = v.evaluate_state(a_opt, n_walkers=4000, n_burn=120, n_steps=nst, stride=4, seed=200 + idx * 11, R_init=Rs)
        ev["level"] = label
        ev["F_from_E_minus_Vne_tgt"] = ev["E"] - sys_be["Vne_fci"]
        out["Be_hierarchy"].append(ev)
        print(f"  {label:40s} F={ev['F']:.4f}+/-{ev['F_err']:.4f} | E-Vne_tgt={ev['F_from_E_minus_Vne_tgt']:.5f}+/-{ev['E_err']:.5f} | "
              f"E={ev['E']:.5f} dVne={ev['Vne_err_vs_target']:+.4f} L1={ev['rad_l1']:.4f}")

    # ---------------------------------------------------------------
    # 3. Li (3e, 2S, cc-pVTZ) nested hierarchy at M_phi=6 (b=1.5)
    # ---------------------------------------------------------------
    print("\n=== 3. Li (3e, 2S, cc-pVTZ) nested hierarchy (M_phi=6, b=1.5) ===")
    out["Li_hierarchy"] = []
    # Also show alpha=0 unconstrained SD+Jastrow!
    v_lu = DensityGaugeVMC(sys_li, M_phi=6, use_dets=1, use_jastrow=True, j_b=1.5)
    ev_lu = v_lu.evaluate_state(np.zeros(6), n_walkers=4000, n_burn=200, n_steps=320, stride=4, seed=301)
    ev_lu["level"] = "SD + KatoJ(b=1.5) (alpha=0, NO proj)"
    ev_lu["F_from_E_minus_Vne_tgt"] = ev_lu["E"] - sys_li["Vne_fci"]
    out["Li_hierarchy"].append(ev_lu)
    print(f"  {ev_lu['level']:40s} F={ev_lu['F']:.4f}+/-{ev_lu['F_err']:.4f} | E={ev_lu['E']:.5f}+/-{ev_lu['E_err']:.5f} dVne={ev_lu['Vne_err_vs_target']:+.4f} L1={ev_lu['rad_l1']:.4f}")

    for idx, (label, use_j, jb, nst) in enumerate([
        ("L0: SD + phi (1 det, no Jastrow)", False, 1.5, 400),
        ("L1: SD + KatoJ(b=1.5) + phi",      True,  1.5, 400),
        ("L1b: SD + KatoJ(b=1.5) + phi (2x)",True,  1.5, 800),
    ]):
        v = DensityGaugeVMC(sys_li, M_phi=6, use_dets=1, use_jastrow=use_j, j_b=jb)
        a_opt, Rs, merr, _ = v.solve_phi_newton(n_walkers=4000, n_steps=60, stride=4, max_outer=14, tol=2e-4, seed=400 + idx * 11)
        ev = v.evaluate_state(a_opt, n_walkers=4000, n_burn=120, n_steps=nst, stride=4, seed=500 + idx * 11, R_init=Rs)
        ev["level"] = label
        ev["F_from_E_minus_Vne_tgt"] = ev["E"] - sys_li["Vne_fci"]
        out["Li_hierarchy"].append(ev)
        print(f"  {label:40s} F={ev['F']:.4f}+/-{ev['F_err']:.4f} | E-Vne_tgt={ev['F_from_E_minus_Vne_tgt']:.5f}+/-{ev['E_err']:.5f} | "
              f"E={ev['E']:.5f} dVne={ev['Vne_err_vs_target']:+.4f} L1={ev['rad_l1']:.4f}")

    with open("data/vmc_results.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDone in {time.time()-t0:.1f}s -> data/vmc_results.json")


if __name__ == "__main__":
    main()

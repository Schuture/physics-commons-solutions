"""Run 3D molecular N=2 direct constrained search experiments (PC-011187):
  1. H2 dissociation curve (R = 1.4, 2.5, 4.0, 6.0, 8.0 bohr): exact DVR recovery,
     Euler-Lagrange -v_ext verification, and R->inf static-correlation limit check.
  2. Grid convergence (Nxi, Neta) at R=1.4 and R=6.0 bohr + azimuthal convergence Mphi=0..3.
  3. Direct input of PySCF FCI/cc-pVQZ densities for H2 (no external potential!).
  4. 3D two-center charge-transfer convex-combination density slice (3D analogue of
     Mori-Sanchez & Cohen 2018 Fig. 3): rho(alpha, R) = alpha n_He(0) + (1-alpha) n_He(R),
     comparing exact F_DCS[rho] vs F_KS[rho] and exact-Ts LDA: F_LDA[rho] = T_W[rho] + U[rho] + E_xc^LDA[rho].
"""
import json
import math
import time
import numpy as np
from dcs_h2_prolate import ProlateDCS


def vext_err(p, m, lam, ZA=1.0, ZB=1.0, thresh=1e-7):
    v_true = -ZA / p.grid["rA"] - ZB / p.grid["rB"]
    mask = m > thresh
    shift = float(np.dot(m[mask], lam[mask] + v_true[mask]) / np.sum(m[mask]))
    diff = (lam[mask] - shift) - (-v_true[mask])
    return float(np.max(np.abs(diff))), float(math.sqrt(np.dot(m[mask], diff * diff) / np.sum(m[mask])))


def eval_lda_exc_on_prolate(p, n_val):
    """Evaluate exact Dirac-Slater + VWN5 E_xc^LDA[n] on the prolate spheroidal quadrature grid
    using PySCF's libxc interface (zero SCF needed — pure functional of n!)."""
    from pyscf import dft
    # Compute |grad n| for check, pass 1D array of rho for LDA (deriv=0)
    # PySCF eval_xc('LDA,VWN', rho) expects rho shape (N,) and returns exc (energy per electron)
    exc = dft.libxc.eval_xc("LDA,VWN", np.maximum(n_val, 1e-30), deriv=0)[0]
    W = p.grid["W"]
    return float(np.sum(W * n_val * exc))


def eval_he_density_on_grid(p, center_z, Z=2.0, basis="cc-pVQZ", dm1_ao=None):
    """Evaluate 3D He atomic density centered at (0, 0, center_z) on prolate grid."""
    from pyscf import gto
    mol = gto.Mole()
    mol.atom = f"He 0 0 {center_z:.12f}"
    mol.basis = basis
    mol.unit = "Bohr"
    mol.verbose = 0
    mol.build()
    coords = np.column_stack((p.grid["rho_cyl"], np.zeros(p.M), p.grid["z"]))
    ao = mol.eval_gto("GTOval_sph", coords)
    return np.maximum(np.einsum("pi,ij,pj->p", ao, dm1_ao, ao), 0.0)


def main():
    t0 = time.time()
    out = {}
    ref_json = json.load(open("data/ref_benchmarks.json"))

    # ---------------------------------------------------------------
    # 1. H2 dissociation curve (exact DVR recovery + -v_ext check)
    # ---------------------------------------------------------------
    print("=== 1. H2 dissociation curve (Nxi=14, Neta=8, Mphi=1) ===")
    out["h2_curve"] = []
    for R in [1.4, 2.5, 4.0, 6.0, 8.0]:
        xi_max = 1.0 + 13.0 / (0.5 * R)
        p = ProlateDCS(R=R, Nxi=14, Neta=8, Mphi=1, xi_max=xi_max)
        gs = p.exact_ground_state()
        res = p.solve(gs["m"], maxiter=500, gtol=1e-9)
        vmax, vrms = vext_err(p, gs["m"], res["lam"], 1.0, 1.0, thresh=1e-7)
        # Also evaluate exact-Ts LDA on this density: F_LDA = T_W + U + E_xc^LDA
        # Note for N=2 singlet: F_KS = T_W + 0.5*U => T_W = F_KS - 0.5*U!
        U_val = 2.0 * float(gs["m"] @ p.v_k[0] @ gs["m"])  # wait: factor 2 -> int rho V_H/2 = 0.5*(2m) v0 (2m) = 2 m^T v0 m
        T_W = res["F_init"] - 0.5 * U_val
        n_val = 2.0 * gs["m"] / p.grid["W"]
        Exc_lda = eval_lda_exc_on_prolate(p, n_val)
        F_lda = T_W + U_val + Exc_lda
        row = {
            "R": R, "Nxi": 14, "Neta": 8, "Mphi": 1,
            "E_tot_exact": gs["E_tot"], "T_exact": gs["T"], "Vee_exact": gs["Vee"], "F_exact": gs["F"],
            "F_ks": res["F_init"], "F_dcs": res["F"], "T_dcs": res["T"], "Vee_dcs": res["Vee"],
            "F_lda": F_lda, "T_W": T_W, "U": U_val, "Exc_lda": Exc_lda,
            "Ec_dcs": res["F"] - res["F_init"],
            "dF": res["F"] - gs["F"], "dens_linf": res["dens_linf"], "dens_l1": res["dens_l1"],
            "el_resid": res["el_resid"], "vext_rms_err": vrms, "vext_max_err": vmax,
            "top_noon": res["top_noon"][:4], "nit": res["nit"], "time_s": res["time_s"],
        }
        out["h2_curve"].append(row)
        print(f"  R={R:3.1f}: E={gs['E_tot']:.7f} F_KS={res['F_init']:.6f} F_LDA={F_lda:.6f} F_DCS={res['F']:.7f} "
              f"(dF={row['dF']:+.1e}) Ec={row['Ec_dcs']:.5f} n1={res['top_noon'][0]:.4f} "
              f"dens={res['dens_linf']:.1e} v_rms={vrms:.1e} ({res['time_s']}s)")

    # ---------------------------------------------------------------
    # 2. Convergence in (Nxi, Neta) at R=1.4 and R=6.0 + Mphi=0..2
    # ---------------------------------------------------------------
    print("\n=== 2a. Grid convergence (Mphi=1) at R=1.4 and R=6.0 ===")
    out["h2_grid_conv"] = []
    for R in [1.4, 6.0]:
        for Nxi, Neta in [(10, 6), (12, 6), (14, 8), (18, 10)]:
            xi_max = 1.0 + 13.0 / (0.5 * R)
            p = ProlateDCS(R=R, Nxi=Nxi, Neta=Neta, Mphi=1, xi_max=xi_max)
            gs = p.exact_ground_state()
            row = {"R": R, "Nxi": Nxi, "Neta": Neta, "M": p.M, "E_tot": gs["E_tot"],
                   "T": gs["T"], "Vee": gs["Vee"], "F": gs["F"], "dav_resid": gs["dav_resid"]}
            out["h2_grid_conv"].append(row)
            print(f"  R={R:3.1f} ({Nxi:2d}x{Neta:2d}, M={p.M:3d}): E_tot={gs['E_tot']:.7f} T={gs['T']:.7f} Vee={gs['Vee']:.7f} F={gs['F']:.7f}")

    print("\n=== 2b. Azimuthal correlation hierarchy Mphi = 0, 1, 2, 3 (R=1.4, Nxi=12, Neta=6) ===")
    p_mref = ProlateDCS(R=1.4, Nxi=12, Neta=6, Mphi=3, xi_max=1.0 + 13.0 / 0.7)
    gs_mref = p_mref.exact_ground_state()
    m_h2_ref = gs_mref["m"]
    print(f"  Ref Mphi=3: E_tot={gs_mref['E_tot']:.7f} F={gs_mref['F']:.7f} (Kolos-Wolniewicz ~ -1.1744757)")
    out["h2_mphi_conv"] = []
    chi_prev = None
    for Mphi in [0, 1, 2, 3]:
        p = ProlateDCS(R=1.4, Nxi=12, Neta=6, Mphi=Mphi, xi_max=1.0 + 13.0 / 0.7)
        if chi_prev is not None:
            chi0 = np.zeros((Mphi + 1, p.M, p.M))
            chi0[:Mphi] = chi_prev
            res = p.solve(m_h2_ref, chi_init=chi0, maxiter=400, gtol=1e-9)
        else:
            res = p.solve(m_h2_ref, maxiter=400, gtol=1e-9)
        chi_prev = res["U"]
        row = {
            "Mphi": Mphi, "F_ref_M3": gs_mref["F"], "F_ks": res["F_init"], "F_dcs": res["F"],
            "T_dcs": res["T"], "Vee_dcs": res["Vee"], "F_minus_ref": res["F"] - gs_mref["F"],
            "dens_linf": res["dens_linf"], "el_resid": res["el_resid"], "time_s": res["time_s"],
        }
        out["h2_mphi_conv"].append(row)
        print(f"  Mphi={Mphi}: F_dcs={res['F']:.8f} F-Fref={row['F_minus_ref']:+.3e} dens={res['dens_linf']:.1e} ({res['time_s']}s)")

    # ---------------------------------------------------------------
    # 3. Direct input of PySCF H2 cc-pVQZ FCI densities (no potential!)
    # ---------------------------------------------------------------
    print("\n=== 3. PySCF H2 cc-pVQZ FCI target densities -> ProlateDCS (Nxi=14, Neta=8, Mphi=1) ===")
    out["h2_pyscf_input"] = []
    for R in [1.4, 2.5, 4.0, 6.0, 8.0]:
        d = np.load(f"data/ref_H2_R{R:.1f}_cc-pVQZ.npz", allow_pickle=True)
        fci_r = [x for x in ref_json["h2"] if abs(x["R"] - R) < 1e-6 and x["basis"] == "cc-pVQZ"][0]
        p = ProlateDCS(R=R, Nxi=14, Neta=8, Mphi=1, xi_max=1.0 + 13.0 / (0.5 * R))
        m_py, n_py, ne = p.pyscf_density_m(d["dm1_ao"], R=R, basis="cc-pVQZ")
        res = p.solve(m_py, maxiter=500, gtol=1e-8)
        vmax, vrms = vext_err(p, m_py, res["lam"], 1.0, 1.0, thresh=1e-5)
        row = {
            "R": R, "nelec_quad": ne,
            "F_fci_qz": fci_r["F_fci"], "F_ks": res["F_init"], "F_dcs": res["F"],
            "T_dcs": res["T"], "Vee_dcs": res["Vee"],
            "dF_vs_fci_qz": res["F"] - fci_r["F_fci"],
            "dens_linf": res["dens_linf"], "vext_rms_err": vrms, "time_s": res["time_s"],
        }
        out["h2_pyscf_input"].append(row)
        print(f"  R={R:3.1f} (N={ne:.8f}): F_FCI={fci_r['F_fci']:.6f} F_KS={res['F_init']:.6f} "
              f"F_DCS={res['F']:.6f} (dF={row['dF_vs_fci_qz']:+.3e}) dens={res['dens_linf']:.1e} ({res['time_s']}s)")

    # ---------------------------------------------------------------
    # 4. 3D two-center charge-transfer convex combination:
    #    rho(alpha, R) = alpha n_He(0) + (1-alpha) n_He(R)
    #    (Direct 3D Coulomb analogue of Mori-Sanchez & Cohen 2018 Fig. 3!)
    # ---------------------------------------------------------------
    print("\n=== 4. 3D two-center charge-transfer slice: alpha n_He(0) + (1-alpha) n_He(R) ===")
    d_he = np.load("data/ref_He_cc-pV5Z.npz", allow_pickle=True)
    dm1_he = d_he["dm1_ao"]
    out["ct_slice_3d"] = []
    for R in [2.0, 4.0, 7.0]:
        p = ProlateDCS(R=R, Nxi=14, Neta=8, Mphi=1, xi_max=1.0 + 11.0 / (0.5 * R))
        nA = eval_he_density_on_grid(p, -0.5 * R, basis="cc-pV5Z", dm1_ao=dm1_he)
        nB = eval_he_density_on_grid(p, +0.5 * R, basis="cc-pV5Z", dm1_ao=dm1_he)
        # Normalize each atomic density on this grid
        nA *= 2.0 / float(np.sum(p.grid["W"] * nA))
        nB *= 2.0 / float(np.sum(p.grid["W"] * nB))
        for alpha in [0.0, 0.25, 0.5, 0.75, 1.0]:
            n_mix = alpha * nA + (1.0 - alpha) * nB
            m_mix = 0.5 * p.grid["W"] * n_mix
            m_mix /= np.sum(m_mix)
            res = p.solve(m_mix, maxiter=500, gtol=1e-8)
            U_val = 2.0 * float(m_mix @ p.v_k[0] @ m_mix)
            T_W = res["F_init"] - 0.5 * U_val
            Exc_lda = eval_lda_exc_on_prolate(p, n_mix)
            F_lda = T_W + U_val + Exc_lda
            row = {
                "R": R, "alpha": alpha, "F_ks": res["F_init"], "F_dcs": res["F"],
                "F_lda": F_lda, "F_lda_minus_dcs": F_lda - res["F"],
                "T_dcs": res["T"], "Vee_dcs": res["Vee"],
                "Ec_dcs": res["F"] - res["F_init"],
                "dens_linf": res["dens_linf"], "el_resid": res["el_resid"],
                "top_noon": res["top_noon"][:4], "time_s": res["time_s"],
            }
            out["ct_slice_3d"].append(row)
            print(f"  R={R:3.1f} alpha={alpha:.2f}: F_DCS={res['F']:.5f} F_LDA={F_lda:.5f} "
                  f"(LDA-DCS={F_lda-res['F']:+.5f}, {(F_lda-res['F'])*627.509:+.1f} kcal/mol) "
                  f"n1={res['top_noon'][0]:.4f} dens={res['dens_linf']:.1e}")

    # 5. Also verify R=10.0 stretched H2 asymptote: Vee -> 1/R, T -> 1.0, Ec -> -5/16 + 0.5/R
    print("\n=== 5. Stretched H2 asymptote (R=10.0, Nxi=14, Neta=8, Mphi=0) ===")
    p10 = ProlateDCS(R=10.0, Nxi=14, Neta=8, Mphi=0, xi_max=1.0 + 13.0 / 5.0)
    gs10 = p10.exact_ground_state()
    r10 = p10.solve(gs10["m"], maxiter=400, gtol=1e-9)
    out["h2_R10"] = {
        "R": 10.0, "E_tot": gs10["E_tot"], "T": r10["T"], "Vee": r10["Vee"],
        "Vee_exact_asymp": 0.1, "F_dcs": r10["F"], "F_ks": r10["F_init"],
        "Ec_dcs": r10["F"] - r10["F_init"], "Ec_asymp_pred": -5.0/16.0 + 0.5/10.0,
        "dF": r10["F"] - gs10["F"], "dens_linf": r10["dens_linf"],
    }
    print(f"  R=10.0: T={r10['T']:.6f} (lim 1.0), Vee={r10['Vee']:.6f} (lim 0.100), "
          f"Ec={r10['F']-r10['F_init']:.5f} (asymp {-5/16+0.05:.5f}), dF={r10['F']-gs10['F']:+.1e}")

    with open("data/h2_results.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nAll H2/3D-CT experiments done in {time.time()-t0:.1f}s -> data/h2_results.json")


if __name__ == "__main__":
    main()

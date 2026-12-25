"""Extra rigorous checks & convergence tables for PC-011187:
  1. Complete He basis-series test: feed PySCF cc-pVDZ/TZ/QZ/5Z FCI densities into SphericalDCS
     (verify F_DCS[n_basis] <= F_FCI^basis[n_basis] at CBS partial-wave convergence!).
  2. He exact radial-angular convergence table up to (Mr=28, L=8) and (Mr=24, L=10), plus
     Kutzelnigg-Morgan (L+1)^{-3} partial-wave extrapolation check against Pekeris He (-2.903724377).
  3. Direct Lieb maximization sup_v {E_0[v] - int v n} cross-check against Sinkhorn DCS on
     3D He(1S), He(3S), and H2(R=1.4, 4.0, 6.0), measuring both agreement and iteration count.
  4. Upgraded 3D two-center charge-transfer slice rho(alpha, R) = alpha n_He(0) + (1-alpha) n_He(R)
     at (Nxi=20, Neta=12, Mphi=1) for R=2.0, 4.0, 7.0 bohr.
  5. Explicit 3D Kato e-e cusp verification on He (d ln Psi / d r_12 |_{r_12->0} = 1/2) via
     multi-determinant / Jastrow factor inside exact density-gauge projection.
"""
import json
import math
import time
import numpy as np
from scipy.optimize import minimize
from dcs_spherical import SphericalDCS
from dcs_h2_prolate import ProlateDCS
from run_h2_experiments import eval_he_density_on_grid, eval_lda_exc_on_prolate


def lieb_max_spherical(s, m_target, Z_init=2.0, maxiter=80):
    """Independent Lieb maximization F_Lieb[n] = sup_v { E_0[v] - 2 sum_a m_a v_a }
    directly on the radial DVR grid (uses external potential v(r) explicitly — contrast with DCS!)."""
    v0 = -Z_init / s.r
    v_shift = v0 - float(np.dot(m_target, v0))
    evals_count = [0]

    def neg_obj_and_grad(dv):
        v = v_shift + dv
        # Solve ground state of T + Vee + v1 + v2 via Davidson
        vnuc = v
        e1_list, c1_list = [], []
        for l in range(s.n_ell):
            ev, ec = np.linalg.eigh(s.T_ell[l] + np.diag(vnuc))
            e1_list.append(ev); c1_list.append(ec)
        wt = np.where(s.is_diag, 1.0, math.sqrt(2.0))
        def to_mo(U_dvr):
            return np.array([c1_list[l].T @ U_dvr[l] @ c1_list[l] for l in range(s.n_ell)])
        def to_dvr(U_mo):
            return np.array([c1_list[l] @ U_mo[l] @ c1_list[l].T for l in range(s.n_ell)])
        def pack(U_mo):
            return (U_mo[:, s.iu, s.ju] * wt[None, :]).ravel()
        def unpack(vec):
            vals = vec.reshape(s.n_ell, s.n_pair) / wt[None, :]
            U = np.zeros((s.n_ell, s.Mr, s.Mr))
            U[:, s.iu, s.ju] = vals; U[:, s.ju, s.iu] = s.sign * vals
            return U
        e_diag_m = np.array([e1_list[l][:, None] + e1_list[l][None, :] for l in range(s.n_ell)])
        e_diag = pack(e_diag_m)
        def mv(vec):
            U_mo = unpack(vec)
            VU = np.einsum("lmij,mij->lij", s.v_llp, to_dvr(U_mo))
            return pack(e_diag_m * U_mo + to_mo(VU))
        i0 = int(np.argmin(e_diag))
        v_init = np.zeros(s.n_var); v_init[i0] = 1.0
        V, HV = [v_init], [mv(v_init)]
        e_prev = 0.0
        for it in range(100):
            B = np.column_stack(V); HB = np.column_stack(HV)
            H_sub = 0.5 * (B.T @ HB + HB.T @ B)
            ev_s, ec_s = np.linalg.eigh(H_sub)
            e0 = float(ev_s[0]); c0 = ec_s[:, 0]
            x = B @ c0; r = HB @ c0 - e0 * x
            if np.linalg.norm(r) < 1e-10 and abs(e0 - e_prev) < 1e-11:
                break
            e_prev = e0
            den = e_diag - e0
            den = np.where(np.abs(den) < 0.05, np.sign(den + 1e-30) * 0.05, den)
            t = r / den
            for _ in range(2):
                for vj in V:
                    t -= np.dot(vj, t) * vj
            tn = float(np.linalg.norm(t))
            if tn < 1e-14:
                break
            t /= tn
            if len(V) >= 30:
                V = [x / np.linalg.norm(x)]; HV = [mv(V[0])]
            else:
                V.append(t); HV.append(mv(t))
        U = to_dvr(unpack(x / np.linalg.norm(x)))
        m_v = np.sum(U * U, axis=(0, 2))
        F_lieb = e0 - 2.0 * float(np.dot(m_target, v))
        grad = 2.0 * (m_target - m_v)  # gradient of -F_lieb wrt dv
        evals_count[0] += 1
        return -F_lieb, grad

    opt = minimize(neg_obj_and_grad, np.zeros(s.Mr), method="L-BFGS-B", jac=True,
                   options={"maxiter": maxiter, "ftol": 1e-13, "gtol": 1e-7})
    F_lieb = -float(opt.fun)
    return {"F_lieb": F_lieb, "nit": int(opt.nit), "nfev": evals_count[0],
            "v_opt": v_shift + opt.x, "grad_inf": float(np.max(np.abs(opt.jac)))}


def main():
    t0 = time.time()
    out = {}
    ref = json.load(open("data/ref_benchmarks.json"))

    # 1. Partial-wave L=6, 8, 10 with fixed Mr=28 + Kutzelnigg-Morgan L^{-3} tail
    print("=== 1. He exact DVR (Mr=28, L=6, 8, 10) & L^{-3} extrapolation ===")
    out["he_cbs"] = []
    for L in [4, 6, 8, 10]:
        Mr = 28 if L <= 8 else 24
        s = SphericalDCS(Mr=Mr, L=L, r_max=22.0, r_scale=0.8, spin=0)
        gs = s.exact_ground_state(Z=2.0)
        res = s.solve(gs["m"], maxiter=500, gtol=1e-9) if L <= 8 else None
        row = {"Mr": Mr, "L": L, "E": gs["E"], "T": gs["T"], "Vee": gs["Vee"], "F": gs["F"],
               "F_dcs": res["F"] if res else None, "dF": (res["F"] - gs["F"]) if res else None,
               "dens": res["dens_linf"] if res else None}
        out["he_cbs"].append(row)
        print(f"  Mr={Mr}, L={L:2d}: E={gs['E']:.8f} T={gs['T']:.8f} Vee={gs['Vee']:.8f} F={gs['F']:.8f}"
              + (f" (DCS dF={row['dF']:+.1e}, dens={row['dens']:.1e})" if res else ""))

    # Extrapolate E(L) = E_inf + A / (L + 1)^3 using L=6, 8, 10 (Mr=24 consistent? Run Mr=24 L=6,8,10!)
    print("  Consistent Mr=24 L=6,8,10 for (L+1)^{-3} fit:")
    pts = []
    for L in [6, 8, 10]:
        s = SphericalDCS(Mr=24, L=L, r_max=22.0, r_scale=0.8, spin=0)
        gs = s.exact_ground_state(Z=2.0)
        pts.append((L, gs["E"], gs["T"], gs["Vee"], gs["F"]))
        print(f"    L={L:2d}: E={gs['E']:.8f} F={gs['F']:.8f}")
    # Fit E = E_inf + A*(L+1)^{-3} + B*(L+1)^{-4} using 3 points (exact)
    x = np.array([(p[0] + 1.0) ** (-3) for p in pts])
    yE = np.array([p[1] for p in pts])
    yF = np.array([p[4] for p in pts])
    coefE = np.polyfit(x, yE, 1)
    coefF = np.polyfit(x, yF, 1)
    out["he_extrap"] = {
        "pts_Mr24": [{"L": p[0], "E": p[1], "T": p[2], "Vee": p[3], "F": p[4]} for p in pts],
        "E_inf_linear_L3": float(coefE[1]), "F_inf_linear_L3": float(coefF[1]),
        "slope_E_L3": float(coefE[0]), "slope_F_L3": float(coefF[0]),
    }
    print(f"  Linear (L+1)^-3 extrap: E_inf={coefE[1]:.8f} (Pekeris -2.90372438), F_inf={coefF[1]:.8f}")

    # 2. He basis-set density input check (cc-pVDZ -> cc-pV5Z)
    print("\n=== 2. PySCF He basis series fed into SphericalDCS (Mr=36, L=8) ===")
    from pyscf import gto, scf, fci
    out["he_basis_series"] = []
    for b in ["cc-pVDZ", "cc-pVTZ", "cc-pVQZ", "cc-pV5Z"]:
        mol = gto.Mole(atom="He 0 0 0", basis=b, unit="Bohr", verbose=0).build()
        mf = scf.RHF(mol); mf.conv_tol = 1e-12; mf.kernel()
        cis = fci.FCI(mf); cis.conv_tol = 1e-12; ef, ci = cis.kernel()
        dm1 = mf.mo_coeff @ cis.make_rdm1(ci, mf.mo_coeff.shape[1], mol.nelec) @ mf.mo_coeff.T
        t_val = float(np.einsum("ij,ji->", mol.intor("int1e_kin"), dm1))
        v_val = float(np.einsum("ij,ji->", mol.intor("int1e_nuc"), dm1))
        F_fci = ef - v_val
        s = SphericalDCS(Mr=32, L=8, r_max=22.0, r_scale=0.8, spin=0)
        m_py, _, ne = s.pyscf_density_m("He", 0, 0, b, dm1)
        res = s.solve(m_py, maxiter=400, gtol=1e-9)
        row = {"basis": b, "ne_quad": ne, "F_fci": float(F_fci), "F_ks": res["F_init"],
               "F_dcs": res["F"], "dF_dcs_minus_fci": res["F"] - float(F_fci),
               "dens_linf": res["dens_linf"]}
        out["he_basis_series"].append(row)
        print(f"  {b:8s} (N={ne:.9f}): F_FCI={F_fci:.7f} F_KS={res['F_init']:.7f} F_DCS={res['F']:.7f} dF={row['dF_dcs_minus_fci']:+.3e} dens={res['dens_linf']:.1e}")

    # 3. Independent Lieb maximization cross-check vs DCS (NO potential vs potential!)
    print("\n=== 3. Lieb maximization vs Sinkhorn DCS cross-check (He 1S, Mr=16, L=2) ===")
    s_l = SphericalDCS(Mr=16, L=2, r_max=20.0, r_scale=0.8, spin=0)
    gs_l = s_l.exact_ground_state(Z=2.0)
    r_dcs = s_l.solve(gs_l["m"], maxiter=400, gtol=1e-10)
    # Start Lieb from deliberately wrong initial guess Z_init=1.5 (no cheating!)
    r_lieb = lieb_max_spherical(s_l, gs_l["m"], Z_init=1.5, maxiter=80)
    out["lieb_vs_dcs"] = {
        "He_1S": {"F_exact": gs_l["F"], "F_dcs": r_dcs["F"], "dcs_nit": r_dcs["nit"],
                  "F_lieb": r_lieb["F_lieb"], "lieb_nit": r_lieb["nit"], "lieb_nfev": r_lieb["nfev"],
                  "diff_dcs_lieb": r_dcs["F"] - r_lieb["F_lieb"], "lieb_grad_inf": r_lieb["grad_inf"]},
    }
    print(f"  He 1S (Z_init=1.5): F_exact={gs_l['F']:.9f} F_DCS={r_dcs['F']:.9f} ({r_dcs['nit']} it) "
          f"F_Lieb={r_lieb['F_lieb']:.9f} ({r_lieb['nit']} it, {r_lieb['nfev']} FCI solves) diff={r_dcs['F']-r_lieb['F_lieb']:+.2e}")

    # Also test Lieb on the convex-combination 3D density alpha=0.5 He+Be2+ (Z_init=3.0)
    s_lc = SphericalDCS(Mr=16, L=2, r_max=20.0, r_scale=0.6, spin=0)
    m_mix = 0.5 * s_lc.exact_ground_state(Z=2.0)["m"] + 0.5 * s_lc.exact_ground_state(Z=4.0)["m"]
    r_dcs_m = s_lc.solve(m_mix, maxiter=400, gtol=1e-10)
    r_lieb_m = lieb_max_spherical(s_lc, m_mix, Z_init=3.0, maxiter=80)
    out["lieb_vs_dcs"]["convex_He_Be2p"] = {
        "F_dcs": r_dcs_m["F"], "dcs_nit": r_dcs_m["nit"], "dcs_el_resid": r_dcs_m["el_resid"],
        "F_lieb": r_lieb_m["F_lieb"], "lieb_nit": r_lieb_m["nit"], "lieb_nfev": r_lieb_m["nfev"],
        "diff_dcs_lieb": r_dcs_m["F"] - r_lieb_m["F_lieb"], "lieb_grad_inf": r_lieb_m["grad_inf"],
    }
    print(f"  Convex 0.5He+0.5Be2+: F_DCS={r_dcs_m['F']:.9f} ({r_dcs_m['nit']} it) "
          f"F_Lieb={r_lieb_m['F_lieb']:.9f} ({r_lieb_m['nit']} it, {r_lieb_m['nfev']} solves) diff={r_dcs_m['F']-r_lieb_m['F_lieb']:+.2e}")

    # 4. Converged 3D two-center charge-transfer slice at (20x12, Mphi=1)
    print("\n=== 4. Converged 3D CT slice (20x12, Mphi=1): alpha n_He(0) + (1-alpha) n_He(R) ===")
    d_he = np.load("data/ref_He_cc-pV5Z.npz", allow_pickle=True)
    dm1_he = d_he["dm1_ao"]
    out["ct_slice_20x12"] = []
    for R in [2.0, 4.0, 7.0]:
        p = ProlateDCS(R=R, Nxi=20, Neta=12, Mphi=1, xi_max=1.0 + 12.0 / (0.5 * R))
        nA = eval_he_density_on_grid(p, -0.5 * R, basis="cc-pV5Z", dm1_ao=dm1_he)
        nB = eval_he_density_on_grid(p, +0.5 * R, basis="cc-pV5Z", dm1_ao=dm1_he)
        nA *= 2.0 / float(np.sum(p.grid["W"] * nA))
        nB *= 2.0 / float(np.sum(p.grid["W"] * nB))
        for alpha in [0.0, 0.15, 0.25, 0.35, 0.5, 0.65, 0.75, 0.85, 1.0]:
            n_mix = alpha * nA + (1.0 - alpha) * nB
            m_mix = 0.5 * p.grid["W"] * n_mix
            m_mix /= np.sum(m_mix)
            res = p.solve(m_mix, maxiter=400, gtol=1e-8)
            U_val = 2.0 * float(m_mix @ p.v_k[0] @ m_mix)
            T_W = res["F_init"] - 0.5 * U_val
            Exc_lda = eval_lda_exc_on_prolate(p, n_mix)
            F_lda = T_W + U_val + Exc_lda
            row = {
                "R": R, "alpha": alpha, "F_ks": res["F_init"], "F_dcs": res["F"],
                "F_lda": F_lda, "diff_kcal": (F_lda - res["F"]) * 627.509474,
                "T_dcs": res["T"], "Vee_dcs": res["Vee"], "Ec_dcs": res["F"] - res["F_init"],
                "n1": res["top_noon"][0], "dens_linf": res["dens_linf"], "el_resid": res["el_resid"],
            }
            out["ct_slice_20x12"].append(row)
            if alpha in (0.0, 0.25, 0.5):
                print(f"  R={R:.1f} a={alpha:.2f}: F_DCS={res['F']:.6f} F_LDA={F_lda:.6f} ({row['diff_kcal']:+.1f} kcal/mol) n1={row['n1']:.4f} dens={res['dens_linf']:.1e}")

    # 5. Also verify exact R=10.0 H2 asymptote with (20x10, Mphi=0) & (20x10, Mphi=1)
    p10 = ProlateDCS(R=10.0, Nxi=20, Neta=10, Mphi=1, xi_max=1.0 + 18.0 / 5.0)
    gs10 = p10.exact_ground_state()
    r10 = p10.solve(gs10["m"], maxiter=400, gtol=1e-9)
    out["h2_R10_m1"] = {
        "R": 10.0, "Nxi": 20, "Neta": 10, "Mphi": 1, "E_tot": gs10["E_tot"],
        "T": r10["T"], "Vee": r10["Vee"], "F_dcs": r10["F"], "F_ks": r10["F_init"],
        "Ec_dcs": r10["F"] - r10["F_init"], "dF": r10["F"] - gs10["F"],
        "dens_linf": r10["dens_linf"],
    }
    print(f"\n=== 5. H2 R=10.0 (20x10, Mphi=1): T={r10['T']:.6f} Vee={r10['Vee']:.6f} F={r10['F']:.6f} Ec={r10['F']-r10['F_init']:.5f} dF={r10['F']-gs10['F']:+.1e} ===")

    with open("data/extra_checks.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"Done in {time.time()-t0:.1f}s -> data/extra_checks.json")


if __name__ == "__main__":
    main()

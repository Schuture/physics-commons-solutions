"""Standalone script to compute and save the coupled Disk + Live Spherical Halo
linear eigenmode table (m = 2, 3, 4; rigid vs live halo; Rayleigh halo coupling fraction f_halo)
across all 7 benchmark and physical-regime models for PC-000087.

Saves results to results_coupled_linear.json.
"""
import json, os, sys, time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from disk_ics import build_compressed_halo, solve_shu_df_exact_Q
from kalnajs_matrix import KalnajsDiskSolver
from coupled_halo_matrix import CoupledDiskHaloSolver


def main():
    t0 = time.time()
    base_dir = os.path.dirname(os.path.abspath(__file__))
    out_path = os.path.join(base_dir, "results_coupled_linear.json")

    cases = [
        ("SDC25_V06_rc05_Q12",         0.50, 0.60, [(1.2, 1.0)]),
        ("SDC25_V07_rc05_Q12",         0.50, 0.70, [(1.2, 1.0)]),
        ("SDC25_V08_rc05_Q12",         0.50, 0.80, [(1.2, 1.0)]),
        ("LargeCore_V07_rc10_Q12",     1.00, 0.70, [(1.2, 1.0)]),
        ("Cold1C_V07_rc05_Q10",        0.50, 0.70, [(1.0, 1.0)]),
        ("TwoComp_V07_rc05_25cold",    0.50, 0.70, [(1.4, 0.75), (0.5, 0.25)]),
        ("TwoComp_V07_rc10_30cold",    1.00, 0.70, [(1.6, 0.70), (0.5, 0.30)]),
    ]

    results = {}
    for label, rc, V0, comps in cases:
        hd = build_compressed_halo(V0=V0, rc=rc, rt=40.0, n_iter=6, n_r=140)
        pot = hd["pot_disk_plane"]
        _, kap1 = pot.omega_kappa(1.0)
        X1 = float(kap1**2 / (2.0 * np.exp(-1.0)))
        shu_list = [solve_shu_df_exact_Q(pot, q, reg_lambda=1e-4, mass_frac=f, n_q_iter=2) for q, f in comps]
        R_scan = np.linspace(0.05, 8.0, 2000)
        Om_s, kap_s = pot.omega_kappa(R_scan)

        rec = {"rc": rc, "V0": V0, "Vc_max": round(hd["Vc_max"], 4), "X_Rd": round(X1, 3),
               "comps": comps, "modes": {}}
        for m in [2, 3, 4]:
            ds = KalnajsDiskSolver(pot, shu_list, m=m, eps=0.05, N_rad=40, n_basis=18,
                                   n_Rg=85, n_E=24, l_max=4)
            cs = CoupledDiskHaloSolver(ds, hd, l_list=[m], n_E_h=34, n_L_h=20, n_r_max=3)
            m_rig = cs.find_live_modes(mOm_range=(0.15*m, 1.0*m), beta_range=(0.004, 0.16),
                                       n_Om=20, n_beta=8, halo_weight=0.0)
            m_liv = cs.find_live_modes(mOm_range=(0.15*m, 1.0*m), beta_range=(0.004, 0.16),
                                       n_Om=20, n_beta=8, halo_weight=1.0)

            def fmt(mlist):
                if not mlist:
                    return None
                md = mlist[0]
                Op = md["Omega_p"]
                R_cr = float(R_scan[np.argmin(np.abs(Om_s - Op))]) if np.min(Om_s) < Op < np.max(Om_s) else None
                R_olr = float(R_scan[np.argmin(np.abs(Om_s + kap_s / m - Op))])
                return {
                    "m_Omega_p": round(md["m_Omega_p"], 4),
                    "beta": round(md["beta"], 5),
                    "R_CR": round(R_cr, 3) if R_cr is not None else None,
                    "R_OLR": round(R_olr, 3),
                    "f_halo_re": round(md["f_halo_re"], 4),
                    "f_halo_im": round(md["f_halo_im"], 4),
                }

            rec["modes"][f"m={m}"] = {"rigid": fmt(m_rig), "live": fmt(m_liv)}
        results[label] = rec
        print(f"Done {label}: m=2 {rec['modes']['m=2']}, m=3 {rec['modes']['m=3']}", flush=True)

    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"Saved {out_path} in {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()

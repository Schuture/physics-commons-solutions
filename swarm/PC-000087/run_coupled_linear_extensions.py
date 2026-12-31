"""Coupled Disk + Live Spherical Halo Linear Theory Extensions for PC-000087:
  1. Hot-disk m=2 sequence (V0=0.70, rc=0.50, Q = 1.2, 1.6, 2.0, 2.5) at both
     standard (34x20, n_r_max=3) and fine (54x32, n_r_max=4) halo orbit-grid
     resolutions, plus effective softening eps = 0.10 (3D finite-thickness proxy).
  2. V0=0.60, rc=0.50, Q=1.2 m=3 softening-dependence reconciliation (eps = 0.05..0.20)
     explaining how 3D finite thickness stabilizes the razor-thin 2D m=3 instability
     consistent with Sellwood, Debattista & Carlberg (2025, Section III.2).

Saves results to results_coupled_linear_extensions.json.
"""
import json, os, sys, time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from disk_ics import build_compressed_halo, solve_shu_df_exact_Q
from kalnajs_matrix import KalnajsDiskSolver
from coupled_halo_matrix import CoupledDiskHaloSolver


def fmt_mode(md, m, R_scan, Om_s, kap_s):
    if md is None:
        return None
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


def main():
    t0 = time.time()
    base_dir = os.path.dirname(os.path.abspath(__file__))
    out_path = os.path.join(base_dir, "results_coupled_linear_extensions.json")
    R_scan = np.linspace(0.05, 8.0, 2000)

    out = {"hot_disk_V07_rc05_m2": {}, "V06_m3_softening_reconciliation": {}}

    # 1. Hot-disk coupled linear sequence (V0=0.70, rc=0.50, Q = 1.2, 1.6, 2.0, 2.5)
    print("=== 1. Hot-Disk Coupled Linear Sequence (V0=0.70, rc=0.50, Q=1.2..2.5) ===", flush=True)
    hd07 = build_compressed_halo(V0=0.70, rc=0.50, rt=40.0, n_iter=7, n_r=150)
    pot07 = hd07["pot_disk_plane"]
    Om07, kap07 = pot07.omega_kappa(R_scan)
    for Qv in [1.2, 1.6, 2.0, 2.5]:
        shu = [solve_shu_df_exact_Q(pot07, Qv, reg_lambda=1e-4, n_q_iter=2)]
        qrec = {"Q": Qv, "V0": 0.70, "rc": 0.50, "Vc_max": round(hd07["Vc_max"], 4)}
        for eps_tag, eps_v in [("eps0.05", 0.05), ("eps0.10", 0.10)]:
            ds = KalnajsDiskSolver(pot07, shu, m=2, eps=eps_v, N_rad=40, n_basis=18, n_Rg=85, n_E=24, l_max=4)
            cs_std = CoupledDiskHaloSolver(ds, hd07, l_list=[2], n_E_h=34, n_L_h=20, n_r_max=3)
            mr = cs_std.find_live_modes(mOm_range=(0.25, 1.6), beta_range=(0.002, 0.08), n_Om=22, n_beta=8, halo_weight=0.0)
            ml_std = cs_std.find_live_modes(mOm_range=(0.25, 1.6), beta_range=(0.002, 0.08), n_Om=22, n_beta=8, halo_weight=1.0)
            sub = {
                "rigid": fmt_mode(mr[0] if mr else None, 2, R_scan, Om07, kap07),
                "live_std": fmt_mode(ml_std[0] if ml_std else None, 2, R_scan, Om07, kap07),
            }
            if eps_v == 0.05:
                cs_fine = CoupledDiskHaloSolver(ds, hd07, l_list=[2], n_E_h=54, n_L_h=32, n_r_max=4)
                ml_fine = cs_fine.find_live_modes(mOm_range=(0.25, 1.6), beta_range=(0.002, 0.08), n_Om=22, n_beta=8, halo_weight=1.0)
                sub["live_fine"] = fmt_mode(ml_fine[0] if ml_fine else None, 2, R_scan, Om07, kap07)
            qrec[eps_tag] = sub
        out["hot_disk_V07_rc05_m2"][f"Q_{Qv:.1f}"] = qrec
        print(f"  Q={Qv:.1f}: eps0.05={qrec['eps0.05']} | eps0.10={qrec['eps0.10']}", flush=True)

    # 2. V0=0.60, rc=0.50, Q=1.2 m=3 softening reconciliation
    print("\n=== 2. V0=0.60, rc=0.50, Q=1.2 m=3 Softening-Dependence Reconciliation ===", flush=True)
    hd06 = build_compressed_halo(V0=0.60, rc=0.50, rt=40.0, n_iter=7, n_r=150)
    pot06 = hd06["pot_disk_plane"]
    Om06, kap06 = pot06.omega_kappa(R_scan)
    shu06 = [solve_shu_df_exact_Q(pot06, 1.2, reg_lambda=1e-4, n_q_iter=2)]
    for eps_v in [0.05, 0.10, 0.15, 0.20]:
        ds3 = KalnajsDiskSolver(pot06, shu06, m=3, eps=eps_v, N_rad=40, n_basis=18, n_Rg=85, n_E=24, l_max=4)
        cs3 = CoupledDiskHaloSolver(ds3, hd06, l_list=[3], n_E_h=34, n_L_h=20, n_r_max=3)
        mr = cs3.find_live_modes(mOm_range=(0.45, 3.0), beta_range=(0.004, 0.16), n_Om=22, n_beta=8, halo_weight=0.0)
        ml = cs3.find_live_modes(mOm_range=(0.45, 3.0), beta_range=(0.004, 0.16), n_Om=22, n_beta=8, halo_weight=1.0)
        out["V06_m3_softening_reconciliation"][f"eps_{eps_v:.2f}"] = {
            "eps": eps_v,
            "rigid": fmt_mode(mr[0] if mr else None, 3, R_scan, Om06, kap06),
            "live":  fmt_mode(ml[0] if ml else None, 3, R_scan, Om06, kap06),
        }
        print(f"  eps={eps_v:.2f}: {out['V06_m3_softening_reconciliation'][f'eps_{eps_v:.2f}']}", flush=True)

    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_path} in {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()

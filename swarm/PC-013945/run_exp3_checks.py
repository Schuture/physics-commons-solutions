"""Experiment 3: Independent cross-checks & convergence tables.
  3a. Direct 2D BZ Cooper-bubble static LGE (no pair-FS linearization) vs pair-FS C3 solver
  3b. Finite-Q pair-momentum (FFLO/PDW) scan
  3c. Static & dynamical RPA-screened Coulomb (Kohn-Luttinger) C3 LGE (2610.14480 / 2612.15749)
  3d. Convergence tables (n_wedge, nk_cart, n_omega_max, cutoff_ratio, Hartree nk/k_max)
Strictly 1 CPU core.
"""
from __future__ import annotations

import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import json
import time
import numpy as np

from swmc_model import G_PHONON_MONO, HBAR_VS
from direct_2d_lge import hartree_qm_sc, scan_finite_q_lge, solve_static_2d_bz_lge
from gap_solver import (
    extract_pair_fs_c6,
    solve_dynamic_c3_phonon_lge,
    solve_rpa_coulomb_c3_lge,
    solve_static_c3_lge,
)


def main():
    t0 = time.time()
    out = {}

    print("=== Exp 3a: Direct 2D BZ Cooper-bubble vs pair-FS C3 solver ===")
    chk_pts = [(4, 0.8, 0.52), (6, 0.8, 0.80), (8, 1.2, 0.50), (9, 1.2, 0.70), (11, 0.8, 1.30), (12, 0.8, 1.70)]
    bz_rows = []
    for n, d, ne in chk_pts:
        h = hartree_qm_sc(n, ne, d, eps_r=4.0, tau=-1, k_max=0.88, nk=49, tol_ev=1e-6, val_deg=4.0)
        pfs = extract_pair_fs_c6(n, h["u"], h["mu"], n_wedge=24, k_max=0.72, nk_cart=161, tau=-1)
        om0 = float(np.sqrt(2.0) * HBAR_VS * 1e-3 * pfs["kF_eq"])
        st = solve_static_c3_lge(pfs, g_ev_nm2=G_PHONON_MONO, mode="bloch", temp_k=0.05, cutoff_ev=om0, use_pair_breaking=True)
        bz = solve_static_2d_bz_lge(n, h["u"], h["mu"], g_ev_nm2=G_PHONON_MONO, cutoff_ev=om0,
                                    temp_k=0.05, nk=161, k_max=0.65, tau=-1, max_pts=650)
        st_max = max(st["m0"]["lambda"], st["m1"]["lambda"], st["m-1"]["lambda"])
        rec = {
            "n": n, "D": d, "ne": ne, "om0_mev": om0 * 1e3, "topo": pfs["topo"],
            "pfs_max": st_max, "pfs_win": st["winner_m"], "pfs_ratio": st["ratio_m0_over_p"],
            "pfs_m": {m: st[f"m{m}"]["lambda"] for m in (0, 1, -1)},
            "bz_max": bz["lambda_max"], "bz_win": bz.get("winner_m"), "bz_top3": bz.get("top_modes", []),
            "bz_M": bz.get("M_half", 0),
        }
        bz_rows.append(rec)
        print(f"  n={n:2d} ne={ne:.2f} topo={pfs['topo']:10s} | pfs={st_max:.3f}(m{st['winner_m']}, r={st['ratio_m0_over_p']:.2f}) "
              f"vs 2D-BZ={bz['lambda_max']:.3f}(m{bz.get('winner_m')}, M={bz.get('M_half')})")
    out["bz_crosscheck"] = bz_rows

    print("\n=== Exp 3b: Finite-Q pair-momentum scan (FFLO/PDW check) ===")
    fq_rows = []
    for n, d, ne in [(6, 0.8, 0.80), (9, 1.2, 0.70), (11, 0.8, 1.30), (12, 0.8, 1.70)]:
        h = hartree_qm_sc(n, ne, d, eps_r=4.0, tau=-1, k_max=0.88, nk=49, tol_ev=1e-6, val_deg=4.0)
        pfs = extract_pair_fs_c6(n, h["u"], h["mu"], n_wedge=24, k_max=0.72, nk_cart=161, tau=-1)
        om0 = float(np.sqrt(2.0) * HBAR_VS * 1e-3 * pfs["kF_eq"])
        fq = scan_finite_q_lge(n, h["u"], h["mu"], g_ev_nm2=G_PHONON_MONO, cutoff_ev=om0,
                               temp_k=0.05, q_max=0.12, nq_r=6, tau=-1, nk=97, max_pts=400)
        fq_rows.append({"n": n, "D": d, "ne": ne, "q0_lam": fq["q0"]["lambda_max"],
                        "q0_win": fq["q0"].get("winner_m"),
                        "best_Q": fq["best_Q"], "ratio_bestQ_over_Q0": fq["ratio_bestQ_over_Q0"],
                        "grid": fq["grid"]})
        print(f"  n={n:2d} ne={ne:.2f}: Q=0 lam={fq['q0']['lambda_max']:.3f}(m{fq['q0'].get('winner_m')}) | "
              f"best Q={fq['best_Q']['Q_mag']:.3f}@{fq['best_Q'].get('theta_deg',0):.0f}deg lam={fq['best_Q']['lambda_max']:.3f} "
              f"(ratio={fq['ratio_bestQ_over_Q0']:.3f})")
    out["finite_Q"] = fq_rows

    print("\n=== Exp 3c: Static & Dynamical RPA-screened Coulomb (Kohn-Luttinger) cross-check ===")
    kl_rows = []
    kl_pts = [(4, 0.8, 0.52), (6, 0.8, 0.80), (7, 1.0, 1.50), (8, 1.2, 0.50), (9, 1.2, 0.70), (11, 0.8, 1.30), (12, 0.8, 1.70)]
    for n, d, ne in kl_pts:
        h = hartree_qm_sc(n, ne, d, eps_r=4.0, tau=-1, k_max=0.88, nk=49, tol_ev=1e-6, val_deg=4.0)
        pfs = extract_pair_fs_c6(n, h["u"], h["mu"], n_wedge=24, k_max=0.72, nk_cart=161, tau=-1)
        if pfs["M_sec"] > 36:
            pfs = extract_pair_fs_c6(n, h["u"], h["mu"], n_wedge=16, k_max=0.72, nk_cart=161, tau=-1)
        r_st = solve_rpa_coulomb_c3_lge(n, h["u"], h["mu"], pfs, eps_r=5.0, d_gate_nm=30.0,
                                        dynamical=False, temp_k=0.05, lambda_c_ev=0.015, nk_pol=41, tau=-1)
        r_dy = solve_rpa_coulomb_c3_lge(n, h["u"], h["mu"], pfs, eps_r=5.0, d_gate_nm=30.0,
                                        dynamical=True, temp_k=0.10, lambda_c_ev=0.025, n_omega=20, nk_pol=41, tau=-1)
        rec = {
            "n": n, "D": d, "ne": ne, "bk2_dos": pfs["bk2_dos"], "topo": pfs["topo"],
            "static": {
                "m0": r_st["m0"]["lambda"], "m1": r_st["m1"]["lambda"], "m-1": r_st["m-1"]["lambda"],
                "win": r_st["winner_m"], "ratio": r_st["ratio_m0_over_p"],
                "domL": {str(m): r_st[f"m{m}"]["dominant_L"] for m in (0, 1, -1)},
                "w": {str(m): r_st[f"m{m}"]["winding"] for m in (0, 1, -1)},
                "Pi0_q0": r_st["Pi0_q0"],
            },
            "dynamical": {
                "m0": r_dy["m0"]["lambda"], "m1": r_dy["m1"]["lambda"], "m-1": r_dy["m-1"]["lambda"],
                "win": r_dy["winner_m"], "ratio": r_dy["ratio_m0_over_p"],
                "domL": {str(m): r_dy[f"m{m}"]["dominant_L"] for m in (0, 1, -1)},
                "freq_sign": {str(m): r_dy[f"m{m}"]["freq_sign_change"] for m in (0, 1, -1)},
            },
        }
        kl_rows.append(rec)
        print(f"  n={n:2d} ne={ne:.2f} bk2={pfs['bk2_dos']:.2f} | "
              f"KL-stat: win=m{r_st['winner_m']}({r_st['m0']['lambda']:.3f},{r_st['m1']['lambda']:.3f},{r_st['m-1']['lambda']:.3f}) | "
              f"KL-dyn: win=m{r_dy['winner_m']}({r_dy['m0']['lambda']:.3f},{r_dy['m1']['lambda']:.3f},{r_dy['m-1']['lambda']:.3f})")
    out["rpa_coulomb"] = kl_rows

    print("\n=== Exp 3d: Systematic Convergence Tables ===")
    conv = {"n_wedge": [], "nk_cart": [], "n_omega": [], "cutoff_ratio": [], "hartree_nk": []}
    n_c, d_c, ne_c = 8, 0.8, 1.30
    h_c = hartree_qm_sc(n_c, ne_c, d_c, eps_r=4.0, tau=-1, k_max=0.88, nk=61, tol_ev=1e-6, val_deg=4.0)
    # 1. n_wedge
    for nw in (12, 16, 24, 36, 48):
        pfs = extract_pair_fs_c6(n_c, h_c["u"], h_c["mu"], n_wedge=nw, k_max=0.72, nk_cart=161, tau=-1)
        st = solve_static_c3_lge(pfs, g_ev_nm2=G_PHONON_MONO, mode="bloch", temp_k=0.05, use_pair_breaking=True)
        conv["n_wedge"].append({"n_wedge": nw, "N_k": pfs["N_k"], "m0": st["m0"]["lambda"],
                                "m1": st["m1"]["lambda"], "m-1": st["m-1"]["lambda"], "ratio": st["ratio_m0_over_p"]})
        print(f"  [n_wedge={nw:2d}] Nk={pfs['N_k']:3d}: m0={st['m0']['lambda']:.6f} m1={st['m1']['lambda']:.6f} m-1={st['m-1']['lambda']:.6f} r={st['ratio_m0_over_p']:.6f}")
    # 2. nk_cart
    for nkc in (101, 161, 221):
        pfs = extract_pair_fs_c6(n_c, h_c["u"], h_c["mu"], n_wedge=24, k_max=0.72, nk_cart=nkc, tau=-1)
        st = solve_static_c3_lge(pfs, g_ev_nm2=G_PHONON_MONO, mode="bloch", temp_k=0.05, use_pair_breaking=True)
        conv["nk_cart"].append({"nk_cart": nkc, "m0": st["m0"]["lambda"], "m1": st["m1"]["lambda"],
                                "m-1": st["m-1"]["lambda"], "ratio": st["ratio_m0_over_p"], "bk2_dos": pfs["bk2_dos"]})
        print(f"  [nk_cart={nkc:3d}]: bk2={pfs['bk2_dos']:.5f} m0={st['m0']['lambda']:.6f} m1={st['m1']['lambda']:.6f} r={st['ratio_m0_over_p']:.6f}")
    # 3. n_omega_max & cutoff_ratio
    pfs_c = extract_pair_fs_c6(n_c, h_c["u"], h_c["mu"], n_wedge=24, k_max=0.72, nk_cart=161, tau=-1)
    for nom in (28, 40, 56, 76):
        dy = solve_dynamic_c3_phonon_lge(pfs_c, g_ev_nm2=G_PHONON_MONO, temp_over_O0=5e-3, cutoff_ratio=6.0,
                                         mode="bloch", use_pair_breaking=True, include_Z=False, n_omega_max=nom, use_freq_compression=True)
        conv["n_omega"].append({"n_omega_max": nom, "grid": dy["grid_kind"], "m0": dy["m0"]["mu"],
                                "m1": dy["m1"]["mu"], "m-1": dy["m-1"]["mu"], "ratio": dy["ratio_m0_over_p"]})
        print(f"  [n_omega={nom:2d} {dy['grid_kind']}]: m0={dy['m0']['mu']:.6f} m1={dy['m1']['mu']:.6f} r={dy['ratio_m0_over_p']:.6f}")
    for cr in (5.0, 8.0, 12.0, 18.0):
        dy = solve_dynamic_c3_phonon_lge(pfs_c, g_ev_nm2=G_PHONON_MONO, temp_over_O0=5e-3, cutoff_ratio=cr,
                                         mode="bloch", use_pair_breaking=True, include_Z=False, n_omega_max=56, use_freq_compression=True)
        conv["cutoff_ratio"].append({"cutoff_ratio": cr, "m0": dy["m0"]["mu"], "m1": dy["m1"]["mu"],
                                     "m-1": dy["m-1"]["mu"], "ratio": dy["ratio_m0_over_p"]})
        print(f"  [cutoff={cr:4.1f} O0]: m0={dy['m0']['mu']:.6f} m1={dy['m1']['mu']:.6f} r={dy['ratio_m0_over_p']:.6f}")
    # 4. Hartree nk & k_max
    for hnk, hkm in [(35, 0.88), (45, 0.88), (61, 0.88), (45, 1.05)]:
        hh = hartree_qm_sc(n_c, ne_c, d_c, eps_r=4.0, tau=-1, k_max=hkm, nk=hnk, tol_ev=1e-6, val_deg=4.0)
        conv["hartree_nk"].append({"nk": hnk, "k_max": hkm, "vz_eff_mev": hh["vz_eff_mev"],
                                   "u_outer_mev": hh["u_outer_mev"], "mu": hh["mu"], "gap_mev": hh["gap_mev"]})
        print(f"  [Hartree nk={hnk}, k_max={hkm}]: u_out={hh['u_outer_mev']:.4f}meV vz={hh['vz_eff_mev']:.4f}meV gap={hh['gap_mev']:.4f}meV")
    out["convergence"] = conv

    with open("exp3_checks.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nExp 3 done in {time.time()-t0:.1f}s.")


if __name__ == "__main__":
    main()

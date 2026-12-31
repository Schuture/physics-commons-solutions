#!/usr/bin/env python3
"""Mechanism ablation, chi_par invariance, cross-P_m diffusivity, and Numba/NumPy verification for PC-011289.

Supplements helicity_2d_twofluid.py and chi_perp_sensitivity_2d.py with:
  1. Pure-NumPy vs. Numba cross-check on the chi_perp/nu = 0.10 single-fluid sawtooth case.
  2. 5-model ablation completion (ion_diamag_GVon, full_2F_GVoff) at H = 1500, P_m = 10,
     chi_perp/nu = 0.10 (beta_c = 0.003, 0.016, t_end = 4800), isolating warm-ion damping.
  3. Parallel diffusivity (chi_par = 0.25 vs 1.00) control test proving absolute chi_perp
     rather than anisotropy ratio chi_par/chi_perp governs the P_m = 10 crossover.
  4. Cross-P_m diffusivity checks at P_m = 1 (chi_perp/nu = 0.10, 1.00) and P_m = 100
     (chi_perp/nu = 0.10, t_end = 6000) for H = 1500, beta_c = 0.016.

Outputs results/helical2d_mech_checks.csv and results/helical2d_mech_summary.json.
"""
import csv
import json
import os
import time
from concurrent.futures import ProcessPoolExecutor
import numpy as np

import helicity_2d_twofluid as h2

ROOT = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(ROOT, "results")
os.makedirs(RES, exist_ok=True)

MODELS = {
    "single_fluid":     (0.0,   0.0,   0.0,  True),
    "ion_diamag_GVon":  (0.0,   0.025, 0.0,  True),
    "electron_2F_Yu24": (0.025, 0.0,   0.06, True),
    "full_2F_GVoff":    (0.025, 0.025, 0.06, False),
    "full_2F_FLR_GVon": (0.025, 0.025, 0.06, True),
}


def _worker(args):
    tag, kw = args
    r = h2.run_sim(**kw)
    slim = {k: v for k, v in r.items() if k not in ("t", "q0", "E1", "p0", "emf_mhd", "emf_hall", "emf_eta")}
    return tag, slim


def main():
    t0 = time.time()
    # 1) Pure-NumPy vs. Numba check on SF chi_perp/nu = 0.10, beta_c = 0.016
    r_nb = h2.run_sim(N_r=28, M=5, N_alpha=24, dt=0.05, t_end=200.0, H=1500.0, P_m=10.0,
                      beta_c=0.016, chi_perp_fac=0.10, chi_par=0.5, alpha_e=0.0, alpha_i=0.0, rho_s=0.0)
    saved = h2.HAS_NUMBA
    h2.HAS_NUMBA = False
    r_np = h2.run_sim(N_r=28, M=5, N_alpha=24, dt=0.05, t_end=200.0, H=1500.0, P_m=10.0,
                      beta_c=0.016, chi_perp_fac=0.10, chi_par=0.5, alpha_e=0.0, alpha_i=0.0, rho_s=0.0)
    h2.HAS_NUMBA = saved
    max_dq_nb_np = float(np.max(np.abs(r_nb["q0"] - r_np["q0"])))
    print(f"=== NUMBA vs NUMPY (SF cpf=0.10, bc=0.016, t=0..200): max |dq0| = {max_dq_nb_np:.3e} ===", flush=True)
    assert max_dq_nb_np < 1e-11

    base = dict(N_r=28, M=5, N_alpha=24, dt=0.05, H=1500.0, q0_init=0.94, q0_eq=0.76, seed_amp=3e-3, sample_every=40)
    jobs = []

    # 2) 5-model ablation completion at H=1500, P_m=10, cpf=0.10 (t=4800)
    for mname in ("ion_diamag_GVon", "full_2F_GVoff"):
        ae, ai, rs, gvc = MODELS[mname]
        for bc in (0.003, 0.016):
            jobs.append((("ablation_cpf010", 1500.0, 10.0, 0.10, 0.5, mname, bc, 4800.0),
                         dict(base, P_m=10.0, chi_perp_fac=0.10, chi_par=0.5, beta_c=bc, t_end=4800.0,
                              alpha_e=ae, alpha_i=ai, rho_s=rs, gv_cancel=gvc)))

    # 3) chi_par invariance test
    for cpf, cpar in [(0.10, 0.25), (0.20, 1.00)]:
        for mname, bc in [("single_fluid", 0.016), ("full_2F_FLR_GVon", 0.003)]:
            ae, ai, rs, gvc = MODELS[mname]
            jobs.append((("chipar_control", 1500.0, 10.0, cpf, cpar, mname, bc, 2400.0),
                         dict(base, P_m=10.0, chi_perp_fac=cpf, chi_par=cpar, beta_c=bc, t_end=2400.0,
                              alpha_e=ae, alpha_i=ai, rho_s=rs, gv_cancel=gvc)))

    # 4) Cross-P_m diffusivity checks at P_m = 1 and P_m = 100
    for pm_v, cpf, te, se in [(1.0, 0.10, 2400.0, 40), (1.0, 1.00, 2400.0, 40), (100.0, 0.10, 6000.0, 80)]:
        for mname in ("single_fluid", "full_2F_FLR_GVon"):
            ae, ai, rs, gvc = MODELS[mname]
            jobs.append((("cross_Pm_chi", 1500.0, pm_v, cpf, 0.5, mname, 0.016, te),
                         dict(base, P_m=pm_v, chi_perp_fac=cpf, chi_par=0.5, beta_c=0.016,
                              t_end=te, sample_every=se, alpha_e=ae, alpha_i=ai, rho_s=rs, gv_cancel=gvc)))

    print(f"Running {len(jobs)} mechanism checks on 2 workers...", flush=True)
    rows = []
    with ProcessPoolExecutor(max_workers=2) as ex:
        for tag, res in ex.map(_worker, jobs):
            grp, Hv, pm_v, cpf, cpar, mname, bc, te = tag
            eta = 1.0 / (Hv * np.sqrt(pm_v))
            nu = np.sqrt(pm_v) / Hv
            chi_p = float(cpf * max(nu, 2.0 * eta))
            rec = {
                "group": grp, "H": Hv, "P_m": pm_v, "chi_perp_fac": cpf, "chi_perp": chi_p,
                "chi_par": cpar, "model": mname, "beta_c": bc, "t_end": res["t_end"],
                "state": res["state"], "F_fp": res["F_fp"], "q0_q3": res["q0_q3"],
                "q0_mean": res["q0_mean"], "q0_drift": res["q0_drift"], "q0_std": res["q0_std"],
                "q0_min": res["q0_min"], "q0_max": res["q0_max"], "q0_end": res["q0_end"],
                "p0_amp": res["p0_amp"], "E1_end": res["E1_end"],
                "n_cyc_h2": res["n_cyc_h2"], "n_cyc_q4": res["n_cyc_q4"],
                "dq_cyc_last": res["dq_cyc_last"], "dp_cyc_last": res["dp_cyc_last"],
                "emf_mhd_late": res["emf_mhd_late"], "emf_hall_late": res["emf_hall_late"],
                "emf_eta_late": res["emf_eta_late"],
            }
            rows.append(rec)
            print(f"  [{grp:15s}] Pm={pm_v:5.1f} cpf={cpf:4.2f} cpar={cpar:4.2f} {mname:16s} bc={bc:.3f}: "
                  f"{res['state']:8s} q0={res['q0_mean']:.4f}±{res['q0_std']:.4f} "
                  f"cyc={res['n_cyc_h2']:2d}/{res['n_cyc_q4']:2d} dq={res['dq_cyc_last']:.4f}", flush=True)

    csv_path = os.path.join(RES, "helical2d_mech_checks.csv")
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    with open(os.path.join(RES, "helical2d_mech_summary.json"), "w") as f:
        json.dump({
            "runtime_s": float(time.time() - t0),
            "numba_vs_numpy_max_dq0_cpf010": max_dq_nb_np,
            "rows": rows,
        }, f, indent=2)
    print(f"DONE mechanism checks in {time.time() - t0:.1f} s.", flush=True)


if __name__ == "__main__":
    main()

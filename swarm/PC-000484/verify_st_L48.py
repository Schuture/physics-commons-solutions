#!/usr/bin/env python3
"""
Independent Exact Detailed-Balance Single-Copy Simulated Tempering (Marinari-Parisi)
HOT-start vs. COLD-start equilibration cross-check on the most frustrated L = 48
quenched-wall realization (d = 0: 80 AFM bonds, 3 competing macroscopic domains).

Calibrates free-energy weights g_k = -ln Z_k via symmetric cooling+heating thermodynamic
integration, then FREEZES g_k strictly during independent HOT-start and COLD-start
Simulated Tempering runs initiated at T = 0.04 K.
"""
import os, time, json
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import numpy as np
from numba import njit
from dft_o2_lattice import (
    build_dft_tables, run_orientational_mc_linear, build_spin_couplings,
    random_unit_vec, total_energy_spin, sweep_metro_sym, sweep_overrelax_sym,
    wolff_inversion, wolff_easyplane, measure_Cr, fit_eta, KB_MEV_PER_K
)

@njit
def calibrate_st_sym_ti(L, occ, O, nbr6, J6, O_vec, temps, anis_meV, anis_quad, n_sw, seed):
    np.random.seed(seed)
    N = L * L
    R = len(temps)
    betas = 1.0 / (KB_MEV_PER_K * temps)
    step_scales = np.empty(R, dtype=np.float64)
    for r in range(R):
        step_scales[r] = min(1.0, max(0.06, np.sqrt(temps[r] / 0.4)))
    spins = np.zeros((N, 3), dtype=np.float64)
    for i in range(N):
        if occ[i] == 1:
            ux, uy, uz = random_unit_vec()
            spins[i, 0] = ux; spins[i, 1] = uy; spins[i, 2] = uz
    stack = np.empty(N, dtype=np.int32)
    in_cl = np.zeros(N, dtype=np.int8)
    cl_nodes = np.empty(N, dtype=np.int32)

    E_dn = np.zeros(R, dtype=np.float64)
    E_up = np.zeros(R, dtype=np.float64)
    sw_g = 0
    for k in range(R - 1, -1, -1):
        beta = betas[k]; ss = step_scales[k]
        e_acc = 0.0; n_e = 0
        for s in range(n_sw):
            rev = (sw_g & 1) == 1
            sweep_metro_sym(N, occ, O, nbr6, J6, O_vec, spins, beta, ss, anis_meV, anis_quad, rev)
            sweep_overrelax_sym(N, occ, O, nbr6, J6, O_vec, spins, beta, anis_meV, anis_quad, rev)
            if sw_g % 2 == 0:
                wolff_inversion(N, occ, nbr6, J6, spins, beta, stack, in_cl, cl_nodes)
                wolff_easyplane(N, occ, O, nbr6, J6, O_vec, spins, beta, anis_meV, anis_quad, stack, in_cl, cl_nodes)
            sw_g += 1
            if s >= n_sw // 2:
                e_acc += total_energy_spin(N, occ, O, nbr6, J6, O_vec, spins, anis_meV, anis_quad)
                n_e += 1
        E_dn[k] = e_acc / n_e
    for k in range(R):
        beta = betas[k]; ss = step_scales[k]
        e_acc = 0.0; n_e = 0
        for s in range(n_sw):
            rev = (sw_g & 1) == 1
            sweep_metro_sym(N, occ, O, nbr6, J6, O_vec, spins, beta, ss, anis_meV, anis_quad, rev)
            sweep_overrelax_sym(N, occ, O, nbr6, J6, O_vec, spins, beta, anis_meV, anis_quad, rev)
            if sw_g % 2 == 0:
                wolff_inversion(N, occ, nbr6, J6, spins, beta, stack, in_cl, cl_nodes)
                wolff_easyplane(N, occ, O, nbr6, J6, O_vec, spins, beta, anis_meV, anis_quad, stack, in_cl, cl_nodes)
            sw_g += 1
            if s >= n_sw // 2:
                e_acc += total_energy_spin(N, occ, O, nbr6, J6, O_vec, spins, anis_meV, anis_quad)
                n_e += 1
        E_up[k] = e_acc / n_e

    E_avg = 0.5 * (E_dn + E_up)
    g = np.zeros(R, dtype=np.float64)
    for k in range(R - 2, -1, -1):
        g[k] = g[k + 1] + 0.5 * (betas[k] - betas[k + 1]) * (E_avg[k] + E_avg[k + 1])
    return g

@njit
def run_st_frozen(L, occ, O, nbr6, J6, O_vec, temps, g_weights, idx_04, idx_12,
                  anis_meV, anis_quad, n_eq, n_prod, seed, cold_start):
    np.random.seed(seed)
    N = L * L
    R = len(temps)
    betas = 1.0 / (KB_MEV_PER_K * temps)
    step_scales = np.empty(R, dtype=np.float64)
    for r in range(R):
        step_scales[r] = min(1.0, max(0.06, np.sqrt(temps[r] / 0.4)))
    n_occ = 0
    spins = np.zeros((N, 3), dtype=np.float64)
    for i in range(N):
        if occ[i] == 1:
            n_occ += 1
            if cold_start:
                spins[i, 0] = 0.0; spins[i, 1] = 1.0; spins[i, 2] = 0.0
            else:
                ux, uy, uz = random_unit_vec()
                spins[i, 0] = ux; spins[i, 1] = uy; spins[i, 2] = uz
    stack = np.empty(N, dtype=np.int32)
    in_cl = np.zeros(N, dtype=np.int8)
    cl_nodes = np.empty(N, dtype=np.int32)

    k = 0
    r_max = L // 2
    C04_acc = np.zeros(r_max + 1, dtype=np.float64); E04_acc = 0.0; cnt04 = 0
    C12_acc = np.zeros(r_max + 1, dtype=np.float64); E12_acc = 0.0; cnt12 = 0
    n_acc = 0; n_att = 0
    k_max_seen = 0

    for sw in range(n_eq + n_prod):
        rev = (sw & 1) == 1
        sweep_metro_sym(N, occ, O, nbr6, J6, O_vec, spins, betas[k], step_scales[k], anis_meV, anis_quad, rev)
        sweep_overrelax_sym(N, occ, O, nbr6, J6, O_vec, spins, betas[k], anis_meV, anis_quad, rev)
        if sw % 2 == 0:
            wolff_inversion(N, occ, nbr6, J6, spins, betas[k], stack, in_cl, cl_nodes)
            wolff_easyplane(N, occ, O, nbr6, J6, O_vec, spins, betas[k], anis_meV, anis_quad, stack, in_cl, cl_nodes)
        E_cur = total_energy_spin(N, occ, O, nbr6, J6, O_vec, spins, anis_meV, anis_quad)
        for _ in range(4):
            kn = k + (1 if np.random.random() < 0.5 else -1)
            if 0 <= kn < R:
                n_att += 1
                delta = -(betas[kn] - betas[k]) * E_cur + (g_weights[kn] - g_weights[k])
                if delta >= 0.0 or np.random.random() < np.exp(delta):
                    k = kn
                    n_acc += 1
                    if k > k_max_seen:
                        k_max_seen = k
        if sw >= n_eq:
            if k == idx_04:
                Cr = measure_Cr(L, occ, spins)
                for rr in range(r_max + 1): C04_acc[rr] += Cr[rr]
                E04_acc += E_cur / n_occ; cnt04 += 1
            elif k == idx_12:
                Cr = measure_Cr(L, occ, spins)
                for rr in range(r_max + 1): C12_acc[rr] += Cr[rr]
                E12_acc += E_cur / n_occ; cnt12 += 1
    if cnt04 > 0: C04_acc /= cnt04; E04_acc /= cnt04
    if cnt12 > 0: C12_acc /= cnt12; E12_acc /= cnt12
    return C04_acc, E04_acc, cnt04, C12_acc, E12_acc, cnt12, float(n_acc) / max(n_att, 1), k_max_seen

def run_st_L48_check(out_dir):
    t0 = time.time()
    os.makedirs(out_dir, exist_ok=True)
    J_bond, F_bond, dEb, O_vec = build_dft_tables(subtract_single_site_eb=False)
    temps48 = np.geomspace(0.04, 0.80, 76)
    i12 = int(np.argmin(np.abs(temps48 - 0.12)))
    temps48[i12] = 0.12

    L = 48; d = 0
    occ, O = run_orientational_mc_linear(L, 1.0, F_bond, dEb, 2500*L*L, 800*L*L, 3000 + L*31 + d*7, 0.01)
    nbr6, J6 = build_spin_couplings(L, occ, O, J_bond)
    g = calibrate_st_sym_ti(L, occ, O, nbr6, J6, O_vec, temps48, 0.037, False, 120, 500 + d)
    C04h, E04h, n04h, C12h, E12h, n12h, acch, kmaxh = run_st_frozen(L, occ, O, nbr6, J6, O_vec, temps48, g, 0, i12, 0.037, False, 6000, 30000, 600 + d, False)
    C04c, E04c, n04c, C12c, E12c, n12c, accc, kmaxc = run_st_frozen(L, occ, O, nbr6, J6, O_vec, temps48, g, 0, i12, 0.037, False, 6000, 30000, 700 + d, True)

    res = {
        "L": L, "d": d, "n_afm_bonds": int(np.sum(J6[:, :3] > 0.0)),
        "n_temps": len(temps48), "T_range_K": [float(temps48[0]), float(temps48[-1])],
        "T_max_visited_K": [float(temps48[kmaxh]), float(temps48[kmaxc])],
        "hop_acceptance_hot_cold": [float(acch), float(accc)],
        "0.04K": {
            "visits_hot_cold": [int(n04h), int(n04c)],
            "HOT_CL2": float(C04h[L // 2]), "COLD_CL2": float(C04c[L // 2]),
            "HOT_eta17": fit_eta(C04h, 1, 7), "COLD_eta17": fit_eta(C04c, 1, 7),
            "HOT_E_meV": float(E04h), "COLD_E_meV": float(E04c),
            "abs_dE_hot_vs_cold_meV": float(abs(E04h - E04c)),
        },
        "0.12K": {
            "visits_hot_cold": [int(n12h), int(n12c)],
            "HOT_CL2": float(C12h[L // 2]), "COLD_CL2": float(C12c[L // 2]),
            "HOT_eta17": fit_eta(C12h, 1, 7), "COLD_eta17": fit_eta(C12c, 1, 7),
            "HOT_E_meV": float(E12h), "COLD_E_meV": float(E12c),
            "abs_dE_hot_vs_cold_meV": float(abs(E12h - E12c)),
        },
    }
    assert n04h > 1000 and n04c > 1000
    assert res["0.04K"]["abs_dE_hot_vs_cold_meV"] < 1e-4
    assert abs(res["0.04K"]["HOT_CL2"] - res["0.04K"]["COLD_CL2"]) < 0.02

    path = os.path.join(out_dir, "st_L48_check.json")
    with open(path, "w") as f:
        json.dump(res, f, indent=2)
    print(f"[ST Cross-Check L=48 d=0] Completed in {time.time()-t0:.1f}s | 40mK HOT/COLD: "
          f"C(24)={C04h[24]:+.4f}/{C04c[24]:+.4f}, eta={fit_eta(C04h,1,7):.4f}/{fit_eta(C04c,1,7):.4f}, "
          f"E={E04h:.6f}/{E04c:.6f} (|dE|={abs(E04h-E04c):.1e}) -> {path}")
    return res

if __name__ == "__main__":
    run_st_L48_check(os.path.join(os.path.dirname(os.path.abspath(__file__)), "data"))

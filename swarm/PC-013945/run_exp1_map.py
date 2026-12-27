"""Experiment 1: Broad (n, n_e, D) phase-diagram scan across n = 4..12, 16, 20.

Uses:
  - Self-consistent 4-flavor-valence + 1-flavor-doped Hartree layer potentials (eps_r = 4.0)
  - Also runs a bare-linear V_z sweep for comparison / robustness against Hartree dielectric model
  - Exact C3-projected static acoustic-phonon LGE (both bare eta=0 and trigonal-warping pair-breaking
    eta != 0 at T = 0.05 K) with full Bloch form factors, tracking lambda_{m=0}, lambda_{m=+1},
    lambda_{m=-1}, ratio lambda_{m=0}/max(lambda_{m=+-1}), dominant L, and winding number w.
"""
from __future__ import annotations

import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import json
import time
import numpy as np

from swmc_model import (
    G_PHONON_MONO,
    HBAR_VS,
    find_mu_for_density_fast,
    linear_layer_potentials,
)
from direct_2d_lge import hartree_qm_sc
from gap_solver import extract_pair_fs_c6, solve_static_c3_lge


def run_point(n: int, ne: float, u_layers: np.ndarray, mu: float, meta: dict) -> dict:
    row = dict(meta)
    row["n"] = int(n)
    row["ne_1e12"] = float(ne)
    try:
        pfs = extract_pair_fs_c6(n, u_layers, mu, n_wedge=24, k_max=0.72, nk_cart=161, tau=-1)
    except Exception as e:
        row["status"] = f"fs_error: {e}"
        return row
    if pfs["N_k"] == 0:
        row["status"] = "empty_fs"
        return row

    row["status"] = "ok"
    row["topo"] = pfs["topo"]
    row["N_k"] = int(pfs["N_k"])
    row["n_centered"] = int(pfs["n_centered"])
    row["n_off_origin"] = int(pfs["n_off_origin"])
    row["esym_res_ev"] = float(pfs["esym_res_ev"])
    row["kF_eq"] = float(pfs["kF_eq"])
    row["dos_pair"] = float(pfs["dos_pair"])
    row["bk2_mean"] = float(pfs["bk2_mean"])
    row["bk2_dos"] = float(pfs["bk2_dos"])
    row["tr_g_ratio_dos"] = float(pfs["tr_g_ratio_dos"])
    row["eta_rms_mev"] = float(pfs["eta_rms_mev"])
    row["eta_max_mev"] = float(pfs["eta_max_mev"])
    row["vF_mean_mev_nm"] = float(pfs["vF_mean_mev_nm"])
    row["migdal_vF_over_vs"] = float(pfs["migdal_vF_over_vs"])
    row["w_top_dos"] = float(pfs["w_top_dos"])
    row["w_bot_dos"] = float(pfs["w_bot_dos"])
    row["gauge_mode"] = pfs["gauge_mode"]
    row["dom_min"] = float(pfs["dom_min"])

    omega0_ev = float(np.sqrt(2.0) * HBAR_VS * 1e-3 * pfs["kF_eq"])
    row["omega0_mev"] = omega0_ev * 1e3

    # 1) Bare coupling (eta = 0, g = g0_mono) — tests form-factor symmetry preference directly!
    s_bare = solve_static_c3_lge(pfs, g_ev_nm2=G_PHONON_MONO, mode="bloch", use_pair_breaking=False)
    row["bare"] = {
        "m0": s_bare["m0"]["lambda"],
        "m1": s_bare["m1"]["lambda"],
        "m-1": s_bare["m-1"]["lambda"],
        "ratio": s_bare["ratio_m0_over_p"],
        "winner_m": s_bare["winner_m"],
        "m0_domL": s_bare["m0"]["dominant_L"],
        "m0_w": s_bare["m0"]["winding"],
        "m1_domL": s_bare["m1"]["dominant_L"],
        "m-1_domL": s_bare["m-1"]["dominant_L"],
        "m0_L3_wt": s_bare["m0"]["weights"].get(3, 0.0) + s_bare["m0"]["weights"].get(-3, 0.0),
    }

    # 2) Realistic pair-breaking static LGE at T = 0.05 K (50 mK, comparable to experiments!)
    s_pb = solve_static_c3_lge(pfs, g_ev_nm2=G_PHONON_MONO, mode="bloch",
                               temp_k=0.05, cutoff_ev=omega0_ev, use_pair_breaking=True)
    row["pb_50mK"] = {
        "m0": s_pb["m0"]["lambda"],
        "m1": s_pb["m1"]["lambda"],
        "m-1": s_pb["m-1"]["lambda"],
        "ratio": s_pb["ratio_m0_over_p"],
        "winner_m": s_pb["winner_m"],
        "m0_domL": s_pb["m0"]["dominant_L"],
        "m0_w": s_pb["m0"]["winding"],
        "m1_domL": s_pb["m1"]["dominant_L"],
        "m-1_domL": s_pb["m-1"]["dominant_L"],
        "m0_L3_wt": s_pb["m0"]["weights"].get(3, 0.0) + s_pb["m0"]["weights"].get(-3, 0.0),
        "m1_L1_wt": s_pb["m1"]["weights"].get(1, 0.0),
    }

    # 3) Bulk-diluted g(n) = g0 / n (simple scaling: divides lambda by n)
    row["pb_50mK_gn_m0"] = row["pb_50mK"]["m0"] / n
    row["pb_50mK_gn_pmax"] = max(row["pb_50mK"]["m1"], row["pb_50mK"]["m-1"]) / n

    # 4) Ideal LLL form factor ablation (using exact same FS, eta=0)
    s_lll = solve_static_c3_lge(pfs, g_ev_nm2=G_PHONON_MONO, mode="ideal_lll",
                                use_pair_breaking=False, bk2_ideal=pfs["bk2_dos"])
    row["ideal_lll_bare"] = {
        "m0": s_lll["m0"]["lambda"],
        "m1": s_lll["m1"]["lambda"],
        "m-1": s_lll["m-1"]["lambda"],
        # The solver flags denominators at or below 1e-15 as numerically zero.
        "ratio": s_lll["ratio_m0_over_p"] if np.isfinite(s_lll["ratio_m0_over_p"]) else None,
        "winner_m": s_lll["winner_m"],
    }
    return row


def main():
    t0 = time.time()
    ns = [4, 5, 6, 7, 8, 9, 10, 11, 12, 16, 20]
    nes = [0.3, 0.5, 0.7, 0.9, 1.1, 1.3, 1.5, 1.7, 1.9, 2.2, 2.5]
    ds = [0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.5]

    print(f"=== Exp 1a: Self-consistent Hartree (eps_r=4, val_deg=4) scan: {len(ns)} x {len(nes)} x {len(ds)} = {len(ns)*len(nes)*len(ds)} pts ===")
    rows_h = []
    for n in ns:
        tn = time.time()
        m0_wins_bare = 0
        m0_wins_pb = 0
        m0_wins_pb_ge1 = 0
        m0_wins_lll = 0
        n_ok = 0
        n_semi = 0
        best_ratio_pb = (0.0, None)
        static_max = (0.0, None)
        for d in ds:
            u_prev = None
            for ne in nes:
                h = hartree_qm_sc(n, ne, d, eps_r=4.0, tau=-1, k_max=0.88, nk=37,
                                  mix=0.45, max_iter=70, tol_ev=2e-6, val_deg=4.0, u_init=u_prev)
                if h["converged"]:
                    u_prev = h["u"]
                meta = {
                    "model": "hartree_eps4_v4",
                    "D_ext": float(d),
                    "vz_eff_mev": h["vz_eff_mev"],
                    "u_outer_mev": h["u_outer_mev"],
                    "u_drop_surf_mev": h["u_drop_surface_mev"],
                    "u_drop_bulk_mev": h["u_drop_bulk_mev"],
                    "gap_mev": h["gap_mev"],
                    "E_F_mev": h["E_F_mev"],
                    "semimetal": h["semimetal"],
                    "c2_occupied": h["c2_occupied"],
                    "h_conv": h["converged"],
                    "h_err": h["err"],
                }
                if h["semimetal"]:
                    n_semi += 1
                    meta["status"] = "semimetal"
                    meta["n"] = n
                    meta["ne_1e12"] = ne
                    rows_h.append(meta)
                    continue
                r = run_point(n, ne, h["u"], h["mu"], meta)
                rows_h.append(r)
                # Keep failed iterates for diagnosis, but exclude them from the statistics.
                if r.get("status") == "ok" and r["h_conv"]:
                    n_ok += 1
                    if r["bare"]["winner_m"] == 0:
                        m0_wins_bare += 1
                    if r["pb_50mK"]["winner_m"] == 0:
                        m0_wins_pb += 1
                        if r["pb_50mK"]["m0"] >= 1.0:
                            m0_wins_pb_ge1 += 1
                    if r["ideal_lll_bare"]["winner_m"] == 0:
                        m0_wins_lll += 1
                    if r["pb_50mK"]["ratio"] > best_ratio_pb[0]:
                        best_ratio_pb = (r["pb_50mK"]["ratio"], (d, ne, r["bk2_dos"], r["pb_50mK"]["m0"], r["pb_50mK"]["m1"], r["pb_50mK"]["m-1"]))
                    lmax = max(r["pb_50mK"]["m0"], r["pb_50mK"]["m1"], r["pb_50mK"]["m-1"])
                    if lmax > static_max[0]:
                        static_max = (lmax, (d, ne, r["bk2_dos"], r["pb_50mK"]["winner_m"], r["topo"]))
        print(f"  n={n:2d} ({time.time()-tn:5.1f}s): ok={n_ok:2d}, semi={n_semi:2d} | "
              f"m0_wins(bare={m0_wins_bare:2d}, pb50={m0_wins_pb:2d}, pb50>=1={m0_wins_pb_ge1:2d}, LLL={m0_wins_lll:2d}) | "
              f"max_ratio_pb={best_ratio_pb[0]:.3f}@{best_ratio_pb[1]} | max_lam={static_max[0]:.2f}@{static_max[1]}")

    with open("exp1_hartree_map.json", "w") as f:
        json.dump(rows_h, f, allow_nan=False)

    print(f"\n=== Exp 1b: Bare linear V_z scan (robustness vs Hartree) ===")
    rows_lin = []
    vzs = [0.010, 0.020, 0.030, 0.045]
    ns_lin = [4, 6, 7, 8, 9, 10, 12, 16]
    nes_lin = [0.5, 0.8, 1.1, 1.4, 1.7, 2.0, 2.4]
    for n in ns_lin:
        m0_b = m0_p = m0_ps = m0_l = n_ok = 0
        best_r = (0.0, None)
        for vz in vzs:
            u = linear_layer_potentials(n, vz)
            for ne in nes_lin:
                mi = find_mu_for_density_fast(n, u, ne, tau=-1, nk=141, k_max=0.72)
                if mi["semimetal"]:
                    continue
                r = run_point(n, ne, u, mi["mu"], {
                    "model": "linear_vz",
                    "vz_mev": vz * 1e3,
                    "u_outer_mev": vz * (n - 1) * 1e3,
                    "gap_mev": mi["gap_mev"],
                    "E_F_mev": mi["E_F_mev"],
                    "semimetal": False,
                    "c2_occupied": mi["c2_occupied"],
                })
                rows_lin.append(r)
                if r.get("status") == "ok":
                    n_ok += 1
                    if r["bare"]["winner_m"] == 0:
                        m0_b += 1
                    if r["pb_50mK"]["winner_m"] == 0:
                        m0_p += 1
                        if r["pb_50mK"]["m0"] >= 1.0:
                            m0_ps += 1
                    if r["ideal_lll_bare"]["winner_m"] == 0:
                        m0_l += 1
                    if r["pb_50mK"]["ratio"] > best_r[0]:
                        best_r = (r["pb_50mK"]["ratio"], (vz*1e3, ne, r["bk2_dos"], r["pb_50mK"]["m0"], r["pb_50mK"]["m1"]))
        print(f"  [lin] n={n:2d}: ok={n_ok:2d} | m0_wins(bare={m0_b:2d}, pb50={m0_p:2d}, pb50>=1={m0_ps:2d}, LLL={m0_l:2d}) | max_ratio={best_r[0]:.3f}@{best_r[1]}")

    with open("exp1_linear_map.json", "w") as f:
        json.dump(rows_lin, f, allow_nan=False)
    print(f"\nExp 1 done in {time.time()-t0:.1f}s. Saved exp1_hartree_map.json and exp1_linear_map.json")


if __name__ == "__main__":
    main()

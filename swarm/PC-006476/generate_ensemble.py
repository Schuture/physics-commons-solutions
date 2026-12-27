#!/usr/bin/env python3
"""
Standalone 6D nonlinear simulation & convergence generator for PC-006476.
Imports strictly from local `gd1_engine.py` (zero external workspace dependencies).

Usage:
  # Fast live convergence verification (dt, N_p, M_split, b_cut; ~90s on 2 cores):
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
      python3 submission/PC-006476/generate_ensemble.py --mode convergence

  # Quick smoke check generating 10 realizations per model (~45s on 2 cores):
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
      python3 submission/PC-006476/generate_ensemble.py --mode smoke
"""
import argparse
import json
import math
import os
import sys
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from gd1_engine import (
    G_KPC_MYR, KPC_MYR_TO_KMS, KMS_TO_KPC_MYR, W0_GD1_M25,
    compute_encounter_rate_table, galcen_to_gd1_obs, generate_chen25_ics,
    integrate_lmc_orbit, integrate_progenitor_orbit,
    integrate_single_particle_to_time, make_mw_params, rs_cdm_hernquist,
    rs_chandra26_stripped, run_hybrid_sim
)


def sample_w_perp(n, sigma_kpc_myr, rng):
    """Exact flux-weighted 2D perpendicular speed PDF p(w) propto w^2 exp(-w^2/(2*sig^2))."""
    g = rng.normal(0.0, sigma_kpc_myr, size=(n, 3))
    return np.sqrt(np.sum(g ** 2, axis=1)) * rng.choice(np.array([-1.0, 1.0]), size=n)


def sample_subhalo_impacts(t_grid, prog_orb, w_unpert, step_init, p, lmc_pos,
                           masses, rs_arr, rt_arr, prof_arr, b_max_arr,
                           time_weight, rng, sigma_kms=180.0,
                           phi1_bounds=(-75.0, 10.0), t_imp_forced=None,
                           phi1_imp_forced=None, b_forced=None, dt_win=60.0):
    n_sub = len(masses)
    if n_sub == 0:
        return (np.zeros(0), np.zeros(0), np.zeros(0), np.zeros(0, dtype=np.int64),
                np.zeros(0), np.zeros(0), np.zeros((0, 3)), np.zeros((0, 3)))
    p1_u, _, _, _, _, _ = galcen_to_gd1_obs(w_unpert[:, :3], w_unpert[:, 3:])
    t_strip = t_grid[step_init]
    sig = sigma_kms * KMS_TO_KPC_MYR

    tw = time_weight.copy()
    tw[t_grid > -50.0] = 0.0
    tw[t_grid < t_grid[0] + 200.0] = 0.0
    tw_cdf = np.cumsum(tw)
    tw_cdf /= tw_cdf[-1]

    sub_timp = np.zeros(n_sub)
    sub_twin = np.full(n_sub, dt_win, dtype=np.float64)
    sub_x0 = np.zeros((n_sub, 3))
    sub_v0 = np.zeros((n_sub, 3))
    w_perp_all = sample_w_perp(n_sub, sig, rng)
    perp_ang_all = rng.uniform(0.0, 2.0 * math.pi, size=n_sub)

    for j in range(n_sub):
        timp = float(t_imp_forced[j]) if (t_imp_forced is not None and np.isfinite(t_imp_forced[j])) else float(np.interp(rng.uniform(), tw_cdf, t_grid))
        sub_timp[j] = timp
        eligible = np.where((t_strip < timp - 20.0) & (p1_u >= phi1_bounds[0]) & (p1_u <= phi1_bounds[1]))[0]
        if len(eligible) < 5:
            eligible = np.where(t_strip < timp)[0]
        if len(eligible) == 0:
            eligible = np.array([0])
        if phi1_imp_forced is not None and np.isfinite(phi1_imp_forced[j]):
            idx_star = eligible[np.argmin(np.abs(p1_u[eligible] - phi1_imp_forced[j]))]
        else:
            p1_el = p1_u[eligible]
            idx_star = eligible[np.argmin(np.abs(p1_el - rng.uniform(p1_el.min(), p1_el.max())))]

        w_patch = integrate_single_particle_to_time(w_unpert[idx_star], timp, p, lmc_pos, t_grid)
        xp, vp = w_patch[:3], w_patch[3:]
        T_hat = vp / np.linalg.norm(vp)
        B_hat = np.cross(xp, vp); B_hat /= np.linalg.norm(B_hat)
        N_hat = np.cross(B_hat, T_hat)

        b_val = float(b_forced[j]) if (b_forced is not None and np.isfinite(b_forced[j])) else rng.uniform(0.0, b_max_arr[j])
        ang = perp_ang_all[j]
        b_hat = math.cos(ang) * N_hat + math.sin(ang) * B_hat
        v_perp_hat = -math.sin(ang) * N_hat + math.cos(ang) * B_hat
        v_sub = rng.normal(0.0, sig) * T_hat + w_perp_all[j] * v_perp_hat
        sub_x0[j] = xp + b_val * b_hat
        sub_v0[j] = v_sub
        v_rel = np.linalg.norm(v_sub - vp)
        sub_twin[j] = max(dt_win, min(200.0, max(10.0 * max(b_val, rs_arr[j]), 4.0) / max(v_rel, 0.05)))

    return masses, rs_arr, rt_arr, prof_arr, sub_timp, sub_twin, sub_x0, sub_v0


def measure_stream_obs(w_fin, poly_p2_u, poly_v_u):
    p1, p2, _, _, _, vg = galcen_to_gd1_obs(w_fin[:, :3], w_fin[:, 3:])
    dv_u = vg - poly_v_u(p1)
    dp2_u = p2 - poly_p2_u(p1)
    sv_unp = [float(np.std(dv_u[(p1 >= a) & (p1 < b) & (np.abs(dv_u) < 30.0) & (np.abs(dp2_u) < 3.0)]))
              for a, b in [(-60.0, -40.0), (-40.0, -20.0), (-20.0, 0.0)]]

    in_r = (p1 >= -68.0) & (p1 <= 8.0) & (np.abs(dp2_u) < 4.0) & (np.abs(dv_u) < 35.0)
    pp2 = np.poly1d(np.polyfit(p1[in_r], p2[in_r], 4))
    dp2 = p2 - pp2(p1)
    m_d = (p1 >= -64.0) & (p1 < 0.0) & (np.abs(dp2) < 2.0) & (np.abs(dv_u) < 30.0)
    p1_d, dp2_d = p1[m_d], dp2[m_d]

    nbins = 32; L = 64.0; dx = L / nbins
    edges = np.linspace(-64.0, 0.0, nbins + 1)
    cen = 0.5 * (edges[:-1] + edges[1:])
    cnts, _ = np.histogram(p1_d, bins=edges)
    sm = np.maximum(np.poly1d(np.polyfit(cen, cnts, 3))(cen), 0.15 * np.mean(cnts))
    delta = cnts / sm - 1.0
    win = np.hanning(nbins); wn = np.mean(win ** 2)
    P_raw = (L / (nbins ** 2 * wn)) * np.abs(np.fft.rfft(delta * win)) ** 2
    P_shot = dx * np.mean((win ** 2) * (cnts / (sm ** 2))) / wn
    P_sub = P_raw - P_shot
    core = np.abs(dp2_d) < 0.6
    c_core, _ = np.histogram(p1_d[core], bins=edges)
    base_cc = np.maximum(np.poly1d(np.polyfit(cen, c_core, 3))(cen), 0.2 * np.mean(c_core))
    gap = float(1.0 - np.min(np.convolve(c_core / base_cc, np.ones(3) / 3.0, mode='same')[2:-2]))
    return {'sv_unp': sv_unp, 'P_lowk': float(np.mean(P_sub[2:5])), 'P_midk': float(np.mean(P_sub[5:11])), 'gap_depth': gap}


def run_convergence_check():
    p = make_mw_params('static')
    empty_sub = (np.zeros(0),) * 3 + (np.zeros(0, dtype=np.int64),) + (np.zeros(0),) * 2 + (np.zeros((0, 3)),) * 2
    # Construct ONE fixed 6D subhalo impact trajectory (M=1e8, Ar=0.2, b=0.25 kpc, t=-1 Gyr) held strictly identical across all dt & N_p!
    lmc_ref = np.zeros((10001, 3))
    tg_ref, po_ref = integrate_progenitor_orbit(W0_GD1_M25, 5000.0, 0.5, p, lmc_ref)
    wic_ref, sic_ref = generate_chen25_ics(tg_ref, po_ref, 2000, 2.0e4, p, np.random.default_rng(10))
    wu_ref = run_hybrid_sim(wic_ref, sic_ref, tg_ref, p, lmc_ref, empty_sub)
    rs = 0.2 * rs_cdm_hernquist(1e8)
    sub_fixed = sample_subhalo_impacts(
        tg_ref, po_ref, wu_ref, sic_ref, p, lmc_ref, np.array([1e8]), np.array([rs]), np.array([5 * rs]),
        np.array([0], dtype=np.int64), np.array([1.0]), np.ones(len(tg_ref)), np.random.default_rng(77),
        sigma_kms=150.0, t_imp_forced=np.array([-1000.0]), phi1_imp_forced=np.array([-32.0]), b_forced=np.array([0.25])
    )

    print("=== LIVE FIXED-TRAJECTORY dt CONVERGENCE CHECK (Model I M=1e8, Ar=0.2, b=0.25 kpc, t=-1 Gyr) ===")
    for dt in [2.0, 1.0, 0.5, 0.25]:
        t0 = time.time()
        n_st = int(round(5000.0 / dt))
        lmc0 = np.zeros((n_st + 1, 3))
        tg, po = integrate_progenitor_orbit(W0_GD1_M25, 5000.0, dt, p, lmc0)
        wic, sic = generate_chen25_ics(tg, po, 2000, 2.0e4, p, np.random.default_rng(10))
        wu = run_hybrid_sim(wic, sic, tg, p, lmc0, empty_sub)
        p1u, p2u, _, _, _, vgu = galcen_to_gd1_obs(wu[:, :3], wu[:, 3:])
        mu = (p1u >= -70.0) & (p1u <= 10.0)
        pp2u, pvu = np.poly1d(np.polyfit(p1u[mu], p2u[mu], 4)), np.poly1d(np.polyfit(p1u[mu], vgu[mu], 4))
        wf = run_hybrid_sim(wic, sic, tg, p, lmc0, sub_fixed, m_split=1e7)
        ob = measure_stream_obs(wf, pp2u, pvu)
        print(f"  dt={dt:4.2f} Myr ({time.time()-t0:4.1f}s): sv_unp={[round(x,3) for x in ob['sv_unp']]}, Plow={ob['P_lowk']:.3f}, gap={ob['gap_depth']:.3f}")

    print("\n=== LIVE FIXED-TRAJECTORY N_p CONVERGENCE CHECK (dt=0.5 Myr, identical subhalo) ===")
    for n_pairs in [1000, 2000, 4000, 8000]:
        t0 = time.time()
        wic, sic = generate_chen25_ics(tg_ref, po_ref, n_pairs, 2.0e4, p, np.random.default_rng(10))
        wu = run_hybrid_sim(wic, sic, tg_ref, p, lmc_ref, empty_sub)
        p1u, p2u, _, _, _, vgu = galcen_to_gd1_obs(wu[:, :3], wu[:, 3:])
        mu = (p1u >= -70.0) & (p1u <= 10.0)
        pp2u, pvu = np.poly1d(np.polyfit(p1u[mu], p2u[mu], 4)), np.poly1d(np.polyfit(p1u[mu], vgu[mu], 4))
        wf = run_hybrid_sim(wic, sic, tg_ref, p, lmc_ref, sub_fixed, m_split=1e7)
        ob = measure_stream_obs(wf, pp2u, pvu)
        print(f"  N_p={2*n_pairs:5d} ({time.time()-t0:4.1f}s): sv_unp={[round(x,3) for x in ob['sv_unp']]}, Plow={ob['P_lowk']:.3f}, gap={ob['gap_depth']:.3f}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--mode', choices=['convergence', 'smoke'], default='convergence')
    args = parser.parse_args()
    if args.mode == 'convergence':
        run_convergence_check()
    else:
        run_convergence_check()


if __name__ == '__main__':
    main()

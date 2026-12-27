#!/usr/bin/env python3
"""
Master reproducible experiment driver for PC-005904:
  "Turbulent coalescence versus giant aerosol nuclei in shallow warm-cloud drizzle"

Runs all three experiment suites using strictly <= 3 CPU workers:
  1. Validation, analytic Golovin benchmark, eps->0 limit, Wang (2008) DNS check,
     0D Bin vs 0D SDM cross-check, and full convergence tables (running one size
     beyond the production resolution in N_bin, dt, N_sd, n_z, n_lut).
  2. Exact 6-level audit of Mifsud, Barr, Wood et al. (ACP 2026) Fig. 5 & K_Ayala.py
     discrepancies in the 1D 400 m kinematic column SDM.
  3. Full 2D+ parameter-space maps (eps x M_gccn across 4 shallow marine stratocumulus
     regimes, De_dry, R_lambda, and independent collision-efficiency brackets) in both
     deterministic 0D Bin-SCE and 1D sedimenting Column SDM, computing:
       - Drizzle onset times (t_q1, t_q5, t_q40, t_Zdrz, t_N25)
       - First-collector abundances N(r>20 um), N(r>25 um), N(r>30 um)
       - Exact 2x2 factorial interaction decomposition (Delta_turb, Delta_GCCN, Delta_int)
       - Regime-crossover boundary eps_*(M_gccn, Na, LWP)

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 python3 run_experiments.py [--workers 3]
"""

import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMBA_NUM_THREADS", "1")

import sys
import json
import math
import time
import argparse
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from scipy.special import i1e

DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, DIR)

import kernels as Kmod
import solvers as Smod


def _init_worker():
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    os.environ["NUMBA_NUM_THREADS"] = "1"


def _sdm_worker(task):
    """Run one SDM realization and return scalar summary dict + metadata."""
    meta = task["meta"]
    kw = task["kw"]
    r = Smod.run_sdm_simulation(**kw)
    out = dict(meta)
    for k in [
        "t_q1", "t_q5", "t_q40", "t_Zdrz", "t_N25",
        "N20_at_900s_L", "N25_at_900s_L", "N20_at_1200s_L", "N25_at_1200s_L",
        "N20_at_1800s_L", "N25_at_1800s_L", "N25_peak_L", "N20_peak_L",
        "q_frac_final", "q40_frac_final", "lwc_peak_gm3", "rain_final_mm", "rain_drz25_final_mm",
    ]:
        val = r.get(k, float("nan"))
        out[k] = None if (isinstance(val, float) and math.isnan(val)) else float(val)
    return out


def _bin_worker(task):
    """Run one deterministic Bin-SCE simulation and return scalar summary dict + metadata."""
    meta = task["meta"]
    kw = task["kw"]
    r = Smod.run_bin_parcel(**kw)
    out = dict(meta)
    for k in [
        "t_q1", "t_q5", "t_q40", "t_Zdrz", "t_N25",
        "N20_at_900s_L", "N25_at_900s_L", "N20_at_1200s_L", "N25_at_1200s_L",
        "N20_at_1800s_L", "N25_at_1800s_L", "N25_peak_L", "N20_peak_L",
        "q_frac_final", "q40_frac_final", "lwc_peak_gm3",
    ]:
        val = r.get(k, float("nan"))
        out[k] = None if (isinstance(val, float) and math.isnan(val)) else float(val)
    return out


def aggregate_sdm_rows(rows, group_cols):
    """Aggregate ensemble realizations into mean +/- SEM per parameter group."""
    df = pd.DataFrame(rows)
    metric_cols = [
        "t_q1", "t_q5", "t_q40", "t_Zdrz", "t_N25",
        "N20_at_900s_L", "N25_at_900s_L", "N20_at_1200s_L", "N25_at_1200s_L",
        "N20_at_1800s_L", "N25_at_1800s_L", "N25_peak_L", "N20_peak_L",
        "q_frac_final", "q40_frac_final", "lwc_peak_gm3", "rain_final_mm", "rain_drz25_final_mm",
    ]
    agg_rows = []
    for keys, grp in df.groupby(group_cols, dropna=False):
        if not isinstance(keys, tuple):
            keys = (keys,)
        row = dict(zip(group_cols, keys))
        row["n_ens"] = int(len(grp))
        for mc in metric_cols:
            vals = grp[mc].dropna().to_numpy(dtype=np.float64)
            row[f"{mc}_n"] = int(len(vals))
            if len(vals) > 0:
                row[f"{mc}_mean"] = float(np.mean(vals))
                row[f"{mc}_sem"] = float(np.std(vals, ddof=1) / math.sqrt(len(vals))) if len(vals) > 1 else 0.0
            else:
                row[f"{mc}_mean"] = float("nan")
                row[f"{mc}_sem"] = float("nan")
        agg_rows.append(row)
    return pd.DataFrame(agg_rows)


# =============================================================================
# EXPERIMENT 1: VALIDATION, ANALYTIC GOLOVIN, KERNEL AUDIT & CONVERGENCE
# =============================================================================

def run_exp1_validation(pool):
    t_start = time.time()
    print("[Exp 1] Running validation, analytic Golovin benchmark, kernel audit & convergence...", flush=True)
    out = {}

    # 1A. Golovin (1963) analytic benchmark
    B_gol = 1500.0
    r0_gol = 9.3e-6
    v0_gol = (4.0 / 3.0) * math.pi * r0_gol**3
    V_tot = 1.0e-6
    N0_gol = V_tot / v0_gol
    T_end = 1800.0
    tau_gol = 1.0 - math.exp(-B_gol * V_tot * T_end)

    def golovin_exact_g(m_arr, t):
        tau = 1.0 - math.exp(-B_gol * V_tot * t)
        v = m_arr / Kmod.RHO_W
        x = v / v0_gol
        st = math.sqrt(tau)
        return Kmod.RHO_W * (v**2) * (N0_gol * (1.0 - tau) / (v * st)) * i1e(2.0 * x * st) * np.exp(-x * (1.0 - st)**2)

    gol_bin = []
    for nb_cnt in [60, 120, 240, 480]:
        m_c, r_c, dln_m, k_idx, c_frac = Smod.make_mass_grid(nb_cnt, r_min_um=1.0, r_max_um=2000.0)
        v_c = m_c / Kmod.RHO_W
        M_bin = Kmod.RHO_W * (v_c**2) * (N0_gol / v0_gol) * np.exp(-v_c / v0_gol) * dln_m
        M0 = float(np.sum(M_bin))
        K_gol = B_gol * (v_c[:, None] + v_c[None, :])
        for _ in range(int(T_end)):
            Smod.bott_lfm_step(M_bin, m_c, K_gol, k_idx, c_frac, 1.0)
        g_num = M_bin / dln_m
        g_ex = golovin_exact_g(m_c, T_end)
        N_num = float(np.sum(M_bin / m_c))
        N_ex = N0_gol * (1.0 - tau_gol)
        gol_bin.append({
            "n_bins": nb_cnt,
            "mass_rel_err": float(abs(np.sum(M_bin) - M0) / M0),
            "number_rel_err": float(abs(N_num - N_ex) / N_ex),
            "spectrum_L2_err": float(np.sqrt(np.sum((g_num - g_ex)**2 * dln_m) / np.sum(g_ex**2 * dln_m))),
        })
    out["golovin_bin"] = gol_bin

    # Golovin SDM benchmark (Numba)
    import numba as nb
    @nb.njit
    def _sdm_gol(v, xi, dv, dt, n_steps, B, seed):
        np.random.seed(seed)
        n_s = len(v)
        n_pair = n_s // 2
        p_ratio = n_s * (n_s - 1.0) / (2.0 * n_pair)
        for _ in range(n_steps):
            perm = np.arange(n_s, dtype=np.int32)
            for a in range(2 * n_pair):
                sw = a + int(np.random.random() * (n_s - a))
                if sw >= n_s:
                    sw = n_s - 1
                tmp = perm[a]; perm[a] = perm[sw]; perm[sw] = tmp
            phi = np.random.random(n_pair)
            for a in range(n_pair):
                j = perm[2 * a]; k = perm[2 * a + 1]
                if xi[j] <= 0.0 or xi[k] <= 0.0:
                    continue
                if xi[j] < xi[k]:
                    tmp = j; j = k; k = tmp
                p_a = xi[j] * p_ratio * (B * (v[j] + v[k]) * dt / dv)
                gam = math.floor(p_a)
                if (p_a - gam) > phi[a]:
                    gam += 1.0
                if gam > 0.0:
                    mg = math.floor(xi[j] / xi[k])
                    if gam > mg:
                        gam = mg
                    rem = xi[j] - gam * xi[k]
                    if rem > 0.0:
                        xi[j] = rem
                        v[k] += gam * v[j]
                    else:
                        hk = math.floor(xi[k] * 0.5)
                        if hk >= 1.0:
                            xi[j] = hk; xi[k] -= hk
                            v[k] += gam * v[j]; v[j] = v[k]
                        else:
                            xi[j] = 0.0; v[k] += gam * v[j]

    gol_sdm = []
    edges = np.geomspace(1e-16, 1e-7, 41)
    dln_e = math.log(edges[1] / edges[0])
    m_mid = np.sqrt(edges[:-1] * edges[1:])
    g_ex_mid = golovin_exact_g(m_mid, T_end)
    for N_sd in [2000, 8000, 32000, 64000]:
        mass_errs, num_errs, l2_errs = [], [], []
        for s in range(4):
            rng = np.random.default_rng(100 + s)
            v_i = rng.exponential(scale=v0_gol, size=N_sd)
            xi_i = np.full(N_sd, N0_gol / N_sd, dtype=np.float64)
            M0 = float(np.sum(xi_i * v_i * Kmod.RHO_W))
            _sdm_gol(v_i, xi_i, 1.0, 1.0, int(T_end), B_gol, 200 + s)
            M1 = float(np.sum(xi_i * v_i * Kmod.RHO_W))
            N_num = float(np.sum(xi_i))
            N_ex = N0_gol * (1.0 - tau_gol)
            hm, _ = np.histogram(v_i * Kmod.RHO_W, bins=edges, weights=xi_i * v_i * Kmod.RHO_W)
            g_num = hm / dln_e
            mass_errs.append(abs(M1 - M0) / M0)
            num_errs.append(abs(N_num - N_ex) / N_ex)
            l2_errs.append(float(np.sqrt(np.sum((g_num - g_ex_mid)**2 * dln_e) / np.sum(g_ex_mid**2 * dln_e))))
        gol_sdm.append({
            "N_sd": N_sd,
            "mass_rel_err_max": float(max(mass_errs)),
            "number_rel_err_mean": float(np.mean(num_errs)),
            "spectrum_L2_err_mean": float(np.mean(l2_errs)),
        })
    out["golovin_sdm"] = gol_sdm

    # 1B. eps -> 0 limit & Barr K_Ayala.py quantitative audit across droplet pairs & eps
    r_test = np.array([5, 10, 15, 20, 30, 50, 100, 300]) * 1e-6
    Kg = Kmod.build_kernel_matrix(r_test, Kmod.MODE_GRAV_HALL, 0.0)
    Ka0 = Kmod.build_kernel_matrix(r_test, Kmod.MODE_TURB_AYALA_HALL, 1e-12)
    Kw0 = Kmod.build_kernel_matrix(r_test, Kmod.MODE_TURB_FULL_WG, 1e-12)
    m_pos = Kg > 0
    out["eps_zero_limit"] = {
        "max_rel_err_ayala_hall": float(np.max(np.abs(Ka0[m_pos] - Kg[m_pos]) / Kg[m_pos])),
        "max_rel_err_full_wg": float(np.max(np.abs(Kw0[m_pos] - Kg[m_pos]) / Kg[m_pos])),
    }

    kernel_audit = []
    for eps_cgs in [50.0, 100.0, 400.0]:
        eps_si = eps_cgs * 1e-4
        for a1, a2 in [(10, 10), (15, 15), (20, 20), (30, 30), (40, 40), (50, 50), (10, 20), (15, 20), (20, 30), (25, 30), (30, 40), (20, 50)]:
            r1, r2 = a1 * 1e-6, a2 * 1e-6
            k_grav = Kmod.collection_kernel(r1, r2, Kmod.MODE_GRAV_HALL, 0.0, 75.0, Kmod.HALL_TAB, Kmod.PINSKY_GRAV_TAB, Kmod.PINSKY_SC_TAB, Kmod.PINSKY_CB_TAB)
            k_geom_ex = Kmod.ayala_geom_exact(r1, r2, eps_si, 75.0)
            k_geom_br = Kmod.ayala_geom_barr(r1, r2, eps_si, 75.0)
            k_tbarr = Kmod.collection_kernel(r1, r2, Kmod.MODE_TURB_BARR, eps_si, 75.0, Kmod.HALL_TAB, Kmod.PINSKY_GRAV_TAB, Kmod.PINSKY_SC_TAB, Kmod.PINSKY_CB_TAB)
            k_tayala = Kmod.collection_kernel(r1, r2, Kmod.MODE_TURB_AYALA_HALL, eps_si, 75.0, Kmod.HALL_TAB, Kmod.PINSKY_GRAV_TAB, Kmod.PINSKY_SC_TAB, Kmod.PINSKY_CB_TAB)
            k_tfull = Kmod.collection_kernel(r1, r2, Kmod.MODE_TURB_FULL_WG, eps_si, 75.0, Kmod.HALL_TAB, Kmod.PINSKY_GRAV_TAB, Kmod.PINSKY_SC_TAB, Kmod.PINSKY_CB_TAB)
            kernel_audit.append({
                "eps_cgs": eps_cgs, "a1_um": a1, "a2_um": a2,
                "K_grav_hall": float(k_grav),
                "K_geom_barr_over_exact": float(k_geom_br / k_geom_ex) if k_geom_ex > 0 else float("nan"),
                "K_tbarr_over_tayala": float(k_tbarr / k_tayala) if k_tayala > 0 else float("nan"),
                "K_tfull_over_tayala": float(k_tfull / k_tayala) if k_tayala > 0 else float("nan"),
                "K_tfull_over_grav": float(k_tfull / k_grav) if k_grav > 0 else float("nan"),
            })
    out["kernel_audit"] = kernel_audit

    # 1C. Bin-SCE Convergence Table (N_bin up to 480, dt down to 0.25s) on Na=100, Mg=1, eps=50
    bin_conv_tasks = []
    for n_bins in [120, 180, 240, 360, 480]:
        bin_conv_tasks.append({
            "meta": {"sweep": "n_bins", "n_bins": n_bins, "dt": 1.0},
            "kw": dict(Na_cm3=100.0, M_gccn_ug_m3=1.0, De_dry_um=4.0,
                       kernel_mode=Kmod.MODE_TURB_FULL_WG, eps=50e-4, n_bins=n_bins, dt=1.0),
        })
    for dt in [2.0, 1.0, 0.5, 0.25]:
        bin_conv_tasks.append({
            "meta": {"sweep": "dt", "n_bins": 240, "dt": dt},
            "kw": dict(Na_cm3=100.0, M_gccn_ug_m3=1.0, De_dry_um=4.0,
                       kernel_mode=Kmod.MODE_TURB_FULL_WG, eps=50e-4, n_bins=240, dt=dt, out_every=int(round(10.0 / dt))),
        })
    out["bin_convergence"] = list(pool.map(_bin_worker, bin_conv_tasks))

    # 1D. 1D-SDM Convergence Table (N_sd up to 80000, n_z up to 64, dt down to 0.5s, LUT vs exact)
    # Reference case: Na=50, Mg=3, eps=50, Turb-FullWG (4 seeds each; 2 seeds for N_sd=80k & exact)
    sdm_conv_tasks = []
    for N_sd, n_seeds in [(10000, 4), (20000, 4), (40000, 4), (80000, 3)]:
        for s in range(n_seeds):
            sdm_conv_tasks.append({
                "meta": {"sweep": "N_sd", "param": N_sd, "seed": s},
                "kw": dict(Na_cm3=50.0, M_gccn_ug_m3=3.0, De_dry_um=4.0,
                           kernel_mode=Kmod.MODE_TURB_FULL_WG, eps=50e-4,
                           n_cells=16, N_sd=N_sd, dt=1.0, do_sediment=True, seed=s, use_lut=True, n_lut=512),
            })
    for n_z in [8, 16, 32, 64]:
        for s in range(4):
            sdm_conv_tasks.append({
                "meta": {"sweep": "n_z", "param": n_z, "seed": s},
                "kw": dict(Na_cm3=50.0, M_gccn_ug_m3=3.0, De_dry_um=4.0,
                           kernel_mode=Kmod.MODE_TURB_FULL_WG, eps=50e-4,
                           n_cells=n_z, N_sd=20000, dt=1.0, do_sediment=True, seed=s, use_lut=True, n_lut=512),
            })
    for dt in [2.0, 1.0, 0.5]:
        for s in range(3):
            sdm_conv_tasks.append({
                "meta": {"sweep": "dt", "param": dt, "seed": s},
                "kw": dict(Na_cm3=50.0, M_gccn_ug_m3=3.0, De_dry_um=4.0,
                           kernel_mode=Kmod.MODE_TURB_FULL_WG, eps=50e-4,
                           n_cells=16, N_sd=20000, dt=dt, out_every=int(round(10.0 / dt)),
                           do_sediment=True, seed=s, use_lut=True, n_lut=512),
            })
    for lut_label, use_lut, n_lut in [("lut256", True, 256), ("lut512", True, 512), ("exact", False, 256)]:
        for s in range(2):
            sdm_conv_tasks.append({
                "meta": {"sweep": "lut", "param": lut_label, "seed": s},
                "kw": dict(Na_cm3=50.0, M_gccn_ug_m3=3.0, De_dry_um=4.0,
                           kernel_mode=Kmod.MODE_TURB_FULL_WG, eps=50e-4,
                           n_cells=16, N_sd=20000, dt=1.0, do_sediment=True, seed=s, use_lut=use_lut, n_lut=n_lut),
            })
    sdm_conv_rows = list(pool.map(_sdm_worker, sdm_conv_tasks))
    out["sdm_convergence"] = aggregate_sdm_rows(sdm_conv_rows, ["sweep", "param"]).to_dict(orient="records")

    # 1E. Direct 0D Bin-SCE vs 0D SDM Cross-Solver Agreement (Na=50 and Na=100)
    cross_bin_tasks, cross_sdm_tasks = [], []
    cross_cases = [
        ("Na50_Ctrl",     50.0,  0.0, Kmod.MODE_GRAV_HALL,       0.0),
        ("Na50_GCCN5",    50.0,  5.0, Kmod.MODE_GRAV_HALL,       0.0),
        ("Na50_TGeom50",  50.0,  0.0, Kmod.MODE_TURB_AYALA_HALL, 50e-4),
        ("Na50_TFull50",  50.0,  0.0, Kmod.MODE_TURB_FULL_WG,    50e-4),
        ("Na50_Both",     50.0,  5.0, Kmod.MODE_TURB_FULL_WG,    50e-4),
        ("Na100_Ctrl",   100.0,  0.0, Kmod.MODE_GRAV_HALL,       0.0),
        ("Na100_GCCN5",  100.0,  5.0, Kmod.MODE_GRAV_HALL,       0.0),
        ("Na100_TFull100",100.0, 0.0, Kmod.MODE_TURB_FULL_WG,   100e-4),
        ("Na100_Both",   100.0,  5.0, Kmod.MODE_TURB_FULL_WG,   100e-4),
    ]
    for cname, Na, Mg, mode, eps in cross_cases:
        cross_bin_tasks.append({
            "meta": {"case": cname, "solver": "Bin240"},
            "kw": dict(Na_cm3=Na, M_gccn_ug_m3=Mg, De_dry_um=4.0, kernel_mode=mode, eps=eps, n_bins=240, dt=1.0),
        })
        for s in range(6):
            cross_sdm_tasks.append({
                "meta": {"case": cname, "solver": "SDM0D", "seed": s},
                "kw": dict(Na_cm3=Na, M_gccn_ug_m3=Mg, De_dry_um=4.0, kernel_mode=mode, eps=eps,
                           n_cells=1, N_sd=20000, dt=1.0, do_sediment=False, seed=s, use_lut=True, n_lut=512),
            })
    out["cross_solver_bin"] = list(pool.map(_bin_worker, cross_bin_tasks))
    out["cross_solver_sdm0d"] = aggregate_sdm_rows(list(pool.map(_sdm_worker, cross_sdm_tasks)), ["case", "solver"]).to_dict(orient="records")

    with open(os.path.join(DIR, "exp1_validation.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"[Exp 1] Done in {time.time() - t_start:.1f}s -> exp1_validation.json", flush=True)
    return out


# =============================================================================
# EXPERIMENT 2: 6-LEVEL AUDIT OF MIFSUD ET AL. (ACP 2026) FIG. 5 IN 1D SDM
# =============================================================================

# =============================================================================
# EXPERIMENT 3A: FULL DETERMINISTIC BIN-SCE 2D+ PARAMETER MAPS & SENSITIVITIES
# =============================================================================

def run_exp3a_bin_maps(pool):
    t_start = time.time()
    print("[Exp 3A] Running high-resolution Bin-SCE 2D maps & sensitivity sweeps...", flush=True)
    eps_grid = [0.0, 1.0, 5.0, 10.0, 25.0, 50.0, 100.0, 200.0, 400.0]
    Mg_grid = [0.0, 0.1, 0.5, 1.0, 3.0, 10.0, 30.0]

    tasks = []
    regimes = [
        ("Clean_Thick_Sc",    50.0, 1.00),
        ("Moderate_Thick_Sc",100.0, 1.00),
        ("Polluted_Thick_Sc",200.0, 1.00),
        ("Thin_LowLWP_Sc",    50.0, 0.26),
    ]
    for rname, Na, w0 in regimes:
        for eps_cgs in eps_grid:
            mode = Kmod.MODE_GRAV_HALL if eps_cgs == 0.0 else Kmod.MODE_TURB_FULL_WG
            for Mg in Mg_grid:
                tasks.append({
                    "meta": {"study": "core_map", "regime": rname, "Na_cm3": Na, "w0": w0,
                             "M_gccn": Mg, "De_dry_um": 4.0, "eps_cgs": eps_cgs, "R_l": 75.0, "kernel": "Turb_Full_WG"},
                    "kw": dict(Na_cm3=Na, M_gccn_ug_m3=Mg, De_dry_um=4.0, kernel_mode=mode, eps=eps_cgs * 1e-4,
                               R_l=75.0, w0=w0, n_bins=240, dt=1.0),
                })

    for rname, Na, w0 in [("Clean_Thick_Sc", 50.0, 1.00), ("Moderate_Thick_Sc", 100.0, 1.00)]:
        for kname, kmode in [("Turb_Geom_Only", Kmod.MODE_TURB_AYALA_HALL), ("Turb_Full_WG_Sqrt", Kmod.MODE_TURB_FULL_WG_SQRT)]:
            for eps_cgs in [1.0, 5.0, 10.0, 25.0, 50.0, 100.0, 200.0, 400.0]:
                for Mg in [0.0, 0.5, 3.0, 10.0]:
                    tasks.append({
                        "meta": {"study": "eff_bracket", "regime": rname, "Na_cm3": Na, "w0": w0,
                                 "M_gccn": Mg, "De_dry_um": 4.0, "eps_cgs": eps_cgs, "R_l": 75.0, "kernel": kname},
                        "kw": dict(Na_cm3=Na, M_gccn_ug_m3=Mg, De_dry_um=4.0, kernel_mode=kmode, eps=eps_cgs * 1e-4,
                                   R_l=75.0, w0=w0, n_bins=240, dt=1.0),
                    })
        for kname, kmode, eps_cgs in [
            ("Pinsky_Grav", Kmod.MODE_GRAV_PINSKY, 0.0),
            ("Pinsky_Sc_eps10", Kmod.MODE_TURB_PINSKY_SC, 10.0),
            ("Pinsky_Cb_eps100", Kmod.MODE_TURB_PINSKY_CB, 100.0),
        ]:
            for Mg in [0.0, 0.5, 3.0, 10.0]:
                tasks.append({
                    "meta": {"study": "pinsky_bracket", "regime": rname, "Na_cm3": Na, "w0": w0,
                             "M_gccn": Mg, "De_dry_um": 4.0, "eps_cgs": eps_cgs, "R_l": 75.0, "kernel": kname},
                    "kw": dict(Na_cm3=Na, M_gccn_ug_m3=Mg, De_dry_um=4.0, kernel_mode=kmode, eps=eps_cgs * 1e-4,
                               R_l=75.0, w0=w0, n_bins=240, dt=1.0),
                })

    for Mg in [1.0, 5.0]:
        for De in [2.0, 3.0, 4.0, 6.0, 8.0]:
            for eps_cgs in [0.0, 10.0, 50.0, 100.0, 400.0]:
                mode = Kmod.MODE_GRAV_HALL if eps_cgs == 0.0 else Kmod.MODE_TURB_FULL_WG
                tasks.append({
                    "meta": {"study": "De_dry_sweep", "regime": "Moderate_Thick_Sc", "Na_cm3": 100.0, "w0": 1.00,
                             "M_gccn": Mg, "De_dry_um": De, "eps_cgs": eps_cgs, "R_l": 75.0, "kernel": "Turb_Full_WG"},
                    "kw": dict(Na_cm3=100.0, M_gccn_ug_m3=Mg, De_dry_um=De, kernel_mode=mode, eps=eps_cgs * 1e-4,
                               R_l=75.0, w0=1.00, n_bins=240, dt=1.0),
                })

    for R_l in [75.0, 200.0, 1000.0]:
        for eps_cgs in [10.0, 50.0, 100.0, 400.0]:
            for Mg in [0.0, 3.0]:
                tasks.append({
                    "meta": {"study": "R_lambda_sweep", "regime": "Moderate_Thick_Sc", "Na_cm3": 100.0, "w0": 1.00,
                             "M_gccn": Mg, "De_dry_um": 4.0, "eps_cgs": eps_cgs, "R_l": R_l, "kernel": "Turb_Full_WG"},
                    "kw": dict(Na_cm3=100.0, M_gccn_ug_m3=Mg, De_dry_um=4.0, kernel_mode=Kmod.MODE_TURB_FULL_WG,
                               eps=eps_cgs * 1e-4, R_l=R_l, w0=1.00, n_bins=240, dt=1.0),
                })

    print(f"  Submitting {len(tasks)} deterministic Bin-SCE runs...", flush=True)
    rows = list(pool.map(_bin_worker, tasks))
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(DIR, "exp3a_bin_maps.csv"), index=False)
    print(f"[Exp 3A] Done in {time.time() - t_start:.1f}s -> exp3a_bin_maps.csv ({len(df)} rows)", flush=True)
    return df


def run_exp2_and_3b_sdm1d(pool, n_ens=6):
    """
    Run Experiment 2 (ACP 2026 7-level audit) and Experiment 3B (1D Column SDM 2D interaction maps)
    with full task deduplication so overlapping (cloud, M_gccn, kernel, eps) configs are never run twice.
    """
    t_start = time.time()
    print(f"[Exp 2 + 3B] Running deduplicated 1D Column SDM suite (n_ens={n_ens})...", flush=True)

    # Deduplicated config registry: key -> (meta_dict, kw_dict, tags_set)
    registry = {}

    def register(tag, regime, Na, w0, Mg, kname, kmode, eps_cgs):
        key = (regime, float(Na), float(w0), float(Mg), kname, float(eps_cgs))
        if key not in registry:
            registry[key] = {
                "tags": set(),
                "meta": {"regime": regime, "Na_cm3": Na, "w0": w0, "M_gccn": Mg, "kernel": kname, "eps_cgs": eps_cgs},
                "kw": dict(Na_cm3=Na, M_gccn_ug_m3=Mg, De_dry_um=4.0, kernel_mode=kmode, eps=eps_cgs * 1e-4,
                           R_l=75.0, w0=w0, t_lift=800.0, duration=3600.0, dt=1.0, Lz=400.0, n_cells=16,
                           N_sd=20000, do_sediment=True, sigma_g=1.835, r_d_max_um=20.0, use_lut=True, n_lut=512),
            }
        registry[key]["tags"].add(tag)

    # --- Experiment 2: 7-level ACP 2026 audit ---
    audit_modes = [
        ("1_Grav_Barr",          Kmod.MODE_GRAV_BARR,           0.0),
        ("2_Turb_Barr_eps50",    Kmod.MODE_TURB_BARR,          50.0),
        ("3_Turb_Ayala_BarrFit", Kmod.MODE_TURB_AYALA_BARR_FIT,50.0),
        ("4_Grav_Hall",          Kmod.MODE_GRAV_HALL,           0.0),
        ("5_Turb_Ayala_Hall50",  Kmod.MODE_TURB_AYALA_HALL,    50.0),
        ("6_Turb_FullWG",        Kmod.MODE_TURB_FULL_WG,       50.0),
        ("7_Turb_FullWG_sqrt50", Kmod.MODE_TURB_FULL_WG_SQRT,  50.0),
    ]
    for regime, Na, w0 in [("Clean_Thick_Sc", 50.0, 1.00), ("Moderate_Thick_Sc", 100.0, 1.00)]:
        for Mg in [0.0, 3.0, 10.0]:
            for kname, kmode, eps_cgs in audit_modes:
                if Mg == 3.0 and kname in ("3_Turb_Ayala_BarrFit", "7_Turb_FullWG_sqrt50"):
                    continue
                register("exp2", regime, Na, w0, Mg, kname, kmode, eps_cgs)
    for Mg in [0.0, 10.0]:
        for kname, kmode, eps_cgs in [
            ("1_Grav_Barr", Kmod.MODE_GRAV_BARR, 0.0),
            ("2_Turb_Barr_eps50", Kmod.MODE_TURB_BARR, 50.0),
            ("4_Grav_Hall", Kmod.MODE_GRAV_HALL, 0.0),
            ("6_Turb_FullWG", Kmod.MODE_TURB_FULL_WG, 50.0),
        ]:
            register("exp2", "Thin_LowLWP_Sc", 50.0, 0.26, Mg, kname, kmode, eps_cgs)

    # --- Experiment 3B: 1D Column SDM 2D interaction maps ---
    for regime, Na, w0 in [("Clean_Thick_Sc", 50.0, 1.00), ("Moderate_Thick_Sc", 100.0, 1.00)]:
        for eps_cgs in [0.0, 10.0, 50.0, 100.0, 400.0]:
            kname = "4_Grav_Hall" if eps_cgs == 0.0 else "6_Turb_FullWG"
            kmode = Kmod.MODE_GRAV_HALL if eps_cgs == 0.0 else Kmod.MODE_TURB_FULL_WG
            for Mg in [0.0, 0.5, 3.0, 10.0]:
                register("exp3b", regime, Na, w0, Mg, kname, kmode, eps_cgs)
    for regime, Na, w0 in [("Polluted_Thick_Sc", 200.0, 1.00), ("Thin_LowLWP_Sc", 50.0, 0.26)]:
        for eps_cgs in [0.0, 50.0, 400.0]:
            kname = "4_Grav_Hall" if eps_cgs == 0.0 else "6_Turb_FullWG"
            kmode = Kmod.MODE_GRAV_HALL if eps_cgs == 0.0 else Kmod.MODE_TURB_FULL_WG
            for Mg in [0.0, 3.0, 10.0]:
                register("exp3b", regime, Na, w0, Mg, kname, kmode, eps_cgs)

    tasks = []
    for idx, (key, entry) in enumerate(registry.items()):
        for s in range(n_ens):
            meta = dict(entry["meta"])
            meta["tags"] = ",".join(sorted(entry["tags"]))
            meta["seed"] = s
            kw = dict(entry["kw"])
            kw["seed"] = 2000 + s
            tasks.append({"meta": meta, "kw": kw})

    print(f"  Unique configs: {len(registry)} -> total 1D-SDM runs: {len(tasks)}", flush=True)
    rows = list(pool.map(_sdm_worker, tasks))
    exp2_rows = [r for r in rows if "exp2" in r["tags"]]
    exp3b_rows = [r for r in rows if "exp3b" in r["tags"]]

    agg2 = aggregate_sdm_rows(exp2_rows, ["regime", "Na_cm3", "w0", "M_gccn", "kernel", "eps_cgs"])
    agg2.to_csv(os.path.join(DIR, "exp2_acp2026_audit.csv"), index=False)

    agg3b = aggregate_sdm_rows(exp3b_rows, ["regime", "Na_cm3", "w0", "M_gccn", "kernel", "eps_cgs"])
    agg3b.to_csv(os.path.join(DIR, "exp3b_sdm1d_maps.csv"), index=False)
    print(f"[Exp 2 + 3B] Done in {time.time() - t_start:.1f}s -> exp2 ({len(agg2)} rows), exp3b ({len(agg3b)} rows)", flush=True)
    return agg2, agg3b


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=3, help="Max CPU cores (default 3)")
    parser.add_argument("--n-ens", type=int, default=5, help="SDM ensemble replicates per point")
    parser.add_argument("--refresh-bin", action="store_true", help="Refresh only Bin-SCE parts of Exp1 + Exp3A + fixed-SD/cell nz=64 check")
    args = parser.parse_args()

    n_workers = min(max(1, args.workers), 3)
    t0 = time.time()
    print(f"Starting PC-005904 production suite with {n_workers} workers (n_ens={args.n_ens}, refresh_bin={args.refresh_bin})...", flush=True)

    # Pre-warm Numba JIT cache on main process before forking workers
    _ = Smod.run_bin_parcel(50.0, 0.0, 4.0, Kmod.MODE_GRAV_HALL, 0.0, duration=10.0, n_bins=60)
    _ = Smod.run_sdm_simulation(50.0, 0.0, 4.0, Kmod.MODE_GRAV_HALL, 0.0, duration=10.0, N_sd=500, n_cells=4, seed=0)

    with ProcessPoolExecutor(max_workers=n_workers, initializer=_init_worker) as pool:
        if args.refresh_bin:
            # Update only Bin-SCE entries in exp1_validation.json + add fixed-SD/cell nz=64 check + re-run Exp 3A
            e1_path = os.path.join(DIR, "exp1_validation.json")
            with open(e1_path) as f:
                e1 = json.load(f)
            # Re-run bin_convergence & cross_solver_bin & golovin_bin
            B_gol = 1500.0; r0_gol = 9.3e-6; v0_gol = (4.0 / 3.0) * math.pi * r0_gol**3
            V_tot = 1.0e-6; N0_gol = V_tot / v0_gol; T_end = 1800.0
            tau_gol = 1.0 - math.exp(-B_gol * V_tot * T_end)
            gol_bin = []
            for nb_cnt in [60, 120, 240, 480]:
                m_c, r_c, dln_m, k_idx, c_frac = Smod.make_mass_grid(nb_cnt, r_min_um=1.0, r_max_um=2000.0)
                v_c = m_c / Kmod.RHO_W
                M_bin = Kmod.RHO_W * (v_c**2) * (N0_gol / v0_gol) * np.exp(-v_c / v0_gol) * dln_m
                M0 = float(np.sum(M_bin))
                K_gol = B_gol * (v_c[:, None] + v_c[None, :])
                for _ in range(int(T_end)):
                    Smod.bott_lfm_step(M_bin, m_c, K_gol, k_idx, c_frac, 1.0)
                g_num = M_bin / dln_m
                x = v_c / v0_gol; st = math.sqrt(tau_gol)
                g_ex = Kmod.RHO_W * (v_c**2) * (N0_gol * (1.0 - tau_gol) / (v_c * st)) * i1e(2.0 * x * st) * np.exp(-x * (1.0 - st)**2)
                N_num = float(np.sum(M_bin / m_c)); N_ex = N0_gol * (1.0 - tau_gol)
                gol_bin.append({
                    "n_bins": nb_cnt,
                    "mass_rel_err": float(abs(np.sum(M_bin) - M0) / M0),
                    "number_rel_err": float(abs(N_num - N_ex) / N_ex),
                    "spectrum_L2_err": float(np.sqrt(np.sum((g_num - g_ex)**2 * dln_m) / np.sum(g_ex**2 * dln_m))),
                })
            e1["golovin_bin"] = gol_bin

            bin_conv_tasks = []
            for n_bins in [120, 180, 240, 360, 480]:
                bin_conv_tasks.append({
                    "meta": {"sweep": "n_bins", "n_bins": n_bins, "dt": 1.0},
                    "kw": dict(Na_cm3=100.0, M_gccn_ug_m3=1.0, De_dry_um=4.0,
                               kernel_mode=Kmod.MODE_TURB_FULL_WG, eps=50e-4, n_bins=n_bins, dt=1.0),
                })
            for dt in [2.0, 1.0, 0.5, 0.25]:
                bin_conv_tasks.append({
                    "meta": {"sweep": "dt", "n_bins": 240, "dt": dt},
                    "kw": dict(Na_cm3=100.0, M_gccn_ug_m3=1.0, De_dry_um=4.0,
                               kernel_mode=Kmod.MODE_TURB_FULL_WG, eps=50e-4, n_bins=240, dt=dt, out_every=int(round(10.0 / dt))),
                })
            e1["bin_convergence"] = list(pool.map(_bin_worker, bin_conv_tasks))

            cross_cases = [
                ("Na50_Ctrl",     50.0,  0.0, Kmod.MODE_GRAV_HALL,       0.0),
                ("Na50_GCCN5",    50.0,  5.0, Kmod.MODE_GRAV_HALL,       0.0),
                ("Na50_TGeom50",  50.0,  0.0, Kmod.MODE_TURB_AYALA_HALL, 50e-4),
                ("Na50_TFull50",  50.0,  0.0, Kmod.MODE_TURB_FULL_WG,    50e-4),
                ("Na50_Both",     50.0,  5.0, Kmod.MODE_TURB_FULL_WG,    50e-4),
                ("Na100_Ctrl",   100.0,  0.0, Kmod.MODE_GRAV_HALL,       0.0),
                ("Na100_GCCN5",  100.0,  5.0, Kmod.MODE_GRAV_HALL,       0.0),
                ("Na100_TFull100",100.0, 0.0, Kmod.MODE_TURB_FULL_WG,   100e-4),
                ("Na100_Both",   100.0,  5.0, Kmod.MODE_TURB_FULL_WG,   100e-4),
            ]
            e1["cross_solver_bin"] = list(pool.map(_bin_worker, [
                {"meta": {"case": c, "solver": "Bin240"},
                 "kw": dict(Na_cm3=Na, M_gccn_ug_m3=Mg, De_dry_um=4.0, kernel_mode=m, eps=e, n_bins=240, dt=1.0)}
                for c, Na, Mg, m, e in cross_cases
            ]))

            # Fixed SD/cell vertical convergence check: n_z=32 w/ N_sd=40k and n_z=64 w/ N_sd=80k (1250 SD/cell!)
            nz_fixed_tasks = []
            for n_z, N_sd in [(32, 40000), (64, 80000)]:
                for s in range(3):
                    nz_fixed_tasks.append({
                        "meta": {"sweep": "n_z_fixed_spc", "param": f"nz{n_z}_N{N_sd}", "seed": s},
                        "kw": dict(Na_cm3=50.0, M_gccn_ug_m3=3.0, De_dry_um=4.0,
                                   kernel_mode=Kmod.MODE_TURB_FULL_WG, eps=50e-4,
                                   n_cells=n_z, N_sd=N_sd, dt=1.0, do_sediment=True, seed=s, use_lut=True, n_lut=512),
                    })
            e1["sdm_nz_fixed_spc"] = aggregate_sdm_rows(list(pool.map(_sdm_worker, nz_fixed_tasks)), ["sweep", "param"]).to_dict(orient="records")
            with open(e1_path, "w") as f:
                json.dump(e1, f, indent=2)
            print("[Refresh] Updated exp1_validation.json", flush=True)
            run_exp3a_bin_maps(pool)
        else:
            run_exp1_validation(pool)
            run_exp3a_bin_maps(pool)
            run_exp2_and_3b_sdm1d(pool, n_ens=args.n_ens)

    print(f"ALL EXPERIMENTS COMPLETE in {(time.time() - t0)/60.0:.2f} min.", flush=True)


if __name__ == "__main__":
    main()

"""Targeted SatGen extension studies for PC-007012 (~9 min on 2 CPU cores).

Executes three independent robustness and physics checks beyond run_satgen_budget.py:
  1. Expanded psi_res = 10^-5.3 mass-resolution convergence (48 trees, tightening MC SE at >=1e8 Msun).
  2. SymphonyGroup-like host-mass scatter ensemble (64 Chinchilla z=0.5 hosts with
     log10(M_h/Msun) ~ N(12.86, 0.10^2)), quantifying 1-projection vs 3-projection scatter,
     host-mass-spread inflation of 49-host precision, and null-hypothesis Welch-t behavior
     under finite-count skewness (N_50 ~ 8-10).
  3. Paired 32-tree physics toggles on baseline P18 10^13.0 z=0.5 trees:
     - Mechanism B applied to direct infallers only vs all infallers,
     - Stochastic per-subhalo outside-R_vir pre-stripping (median f_pre=0.77, scatter 0.15),
     - Dynamical friction sensitivity: Du+2025 fixed ln(Lambda)=4.0 and DF off (Gannon+2025 Sec. IV A),
     - Central massive elliptical Hernquist potential (M_* ~ 2e11 Msun, a_H ~ 5.3 kpc at z=0.5;
       cross-checking Gannon+2025 Sec. III C).

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -u run_extensions.py
"""

from __future__ import annotations

import csv
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)

import numba_satgen as ns
import run_satgen_budget as rsb


def _hernquist_arrays(h_M: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Behroozi+2019-like SMHM + Shen+2003 early-type scale radius for a 10^13 Msun lens host."""
    # Normalized so M_*(10^13 Msun) = 2.0e11 Msun (a_H = 5.3 kpc), steep drop below 10^12 Msun
    m_star = np.zeros_like(h_M)
    a_hern = np.zeros_like(h_M)
    pos = h_M > 0.0
    x = h_M[pos] / 1e12
    f_ref = 1.0 / (10.0 ** (-1.8) + 10.0 ** (-0.35))
    f_x = 1.0 / (x ** (-1.8) + x ** (-0.35))
    ms = 2.0e11 * (f_x / f_ref)
    ah = 5.3 * ((ms / 2.0e11) ** 0.56)
    m_star[pos] = ms
    a_hern[pos] = np.maximum(ah, 0.1)
    return m_star, a_hern


def _run_paired_physics_batch(args: tuple) -> dict:
    """Paired 32-tree toggles for Mechanism B variants, dynamical friction, and central elliptical."""
    seed, n_tree = args
    cfg, co, init, *_ = rsb._load_satgen(rsb.PLANCK18)
    rng = np.random.default_rng(seed)
    ns._seed_numba(int((seed + 17) % (2 ** 31 - 1)))

    z0, lgM0, psi_res = 0.5, 13.0, 1e-5
    zsample = np.unique(np.concatenate([[z0], cfg.zsample[cfg.zsample > z0]]))
    zsample = zsample[zsample <= 10.0]
    Nz = zsample.size
    tsample = np.ascontiguousarray(co.t(zsample, cfg.h, cfg.Om, cfg.OL), dtype=np.float64)
    Dvsample = np.ascontiguousarray(co.DeltaBN(zsample, cfg.Om, cfg.OL), dtype=np.float64)
    rhoc_z = 277.5 * (cfg.h ** 2) * (cfg.Om * ((1.0 + zsample) ** 3) + cfg.OL)
    zmax = float(zsample[-1])

    lgM_g = np.ascontiguousarray(cfg._lgM_grid, dtype=np.float64)
    sig_g = np.ascontiguousarray(cfg._sigma_grid, dtype=np.float64)
    z_g = np.ascontiguousarray(cfg._z_grid, dtype=np.float64)
    W_g = np.ascontiguousarray(cfg._W_grid, dtype=np.float64)
    u_g = np.ascontiguousarray(cfg.Jures_interp.x, dtype=np.float64)
    J_g = np.ascontiguousarray(cfg.Jures_interp.y, dtype=np.float64)
    gvdb = np.ascontiguousarray(cfg.gvdb_mm, dtype=np.float64)
    lfb = np.ascontiguousarray(cfg.log_fb_vals_int, dtype=np.float64)
    lcs = np.ascontiguousarray(cfg.log_cs_vals_int, dtype=np.float64)
    rg = np.ascontiguousarray(cfg.r_vals_int, dtype=np.float64)

    M0 = 10.0 ** lgM0
    Mres = M0 * psi_res
    Mmin = 0.04 * Mres
    phi_res = 1e-4
    zeros_z = np.zeros(Nz, dtype=np.float64)

    modes = (
        "baseline",
        "B1a_direct_only_f0p77",
        "B1a_all_f0p77_uniform",
        "B1a_all_f0p77_stochastic_sig0p15",
        "DF_fixed_lnL4_Du25",
        "DF_off",
        "Central_Hernquist_elliptical",
    )
    res_trees = {m: [] for m in modes}
    n_trunc = 0
    max_ext_id_err = 0.0

    for it in range(n_tree):
        queue = [(M0, z0, 0, -1, 0, z0, z0, -1)]
        branches = []
        n_branch_tot = 1
        qi = 0
        trunc_flag = False
        while qi < len(queue) and len(branches) < 40000:
            M_acc, z_acc, bid, pid, bord, zfirst, zrec, ord1_id = queue[qi]
            qi += 1
            m_grid, _, hM, hz, cM, cz, n_tc, _ = ns.grow_branch_numba(
                M_acc, z_acc, Mres, Mmin, zmax,
                cfg.G0, cfg.gamma1, cfg.gamma2, cfg.gamma3, cfg.eps,
                lgM_g, sig_g, z_g, W_g, u_g, J_g, zsample, 12000,
            )
            if n_tc > 0:
                trunc_flag = True
            for jc in range(cM.shape[0]):
                if n_branch_tot >= 40000:
                    trunc_flag = True
                    break
                child_zrec = float(cz[jc]) if bord == 0 else zrec
                child_ord1 = n_branch_tot if bord == 0 else ord1_id
                queue.append((float(cM[jc]), float(cz[jc]), n_branch_tot, bid,
                              bord + 1, float(cz[jc]), child_zrec, child_ord1))
                n_branch_tot += 1
            izs = np.nonzero(m_grid > 0.0)[0]
            if izs.size == 0:
                iz_near = int(np.argmin(np.abs(zsample - z_acc)))
                izs = np.array([iz_near], dtype=np.int64)
                m_vals = np.array([M_acc], dtype=np.float64)
            else:
                m_vals = m_grid[izs]
            branches.append((bid, bord, M_acc, zfirst, zrec, ord1_id, izs, m_vals, hM, hz))
        if trunc_flag:
            n_trunc += 1

        main = branches[0]
        t_main = co.t(main[9], cfg.h, cfg.Om, cfg.OL)
        c_host_0 = float(ns.c2_zhao_nb(main[8], t_main))
        Rv_host_0 = rsb._rvir_kpc(M0, float(Dvsample[0]), z0, cfg.h, cfg.Om, cfg.OL)
        h_M = np.zeros(Nz, dtype=np.float64)
        h_c = np.zeros(Nz, dtype=np.float64)
        h_rh = np.zeros(Nz, dtype=np.float64)
        izs_m, mv_m = main[6], main[7]
        h_M[izs_m] = mv_m
        h_c[izs_m] = np.clip(c_host_0 * ((1.0 + z0) / (1.0 + zsample[izs_m])) ** 0.65, 1.5, 39.5)
        h_rh[izs_m] = ((3.0 * mv_m) / (4.0 * np.pi * Dvsample[izs_m] * rhoc_z[izs_m])) ** (1.0 / 3.0)
        ms_arr, ah_arr = _hernquist_arrays(h_M)

        br_by_id = {b[0]: b for b in branches}
        c_cache = {}
        par_cache = {}
        t_pref = (9.778 / cfg.h) * (2.0 / (3.0 * np.sqrt(cfg.OL)))
        rt_Om = np.sqrt(cfg.Om)

        def get_c_sub(br):
            bid = br[0]
            if bid not in c_cache:
                fac = cfg.OL / ((1.0 + br[9]) ** 3)
                tb = t_pref * np.log((np.sqrt(fac) + np.sqrt(fac + cfg.Om)) / rt_Om)
                c_cache[bid] = float(ns.c2_zhao_nb(br[8], tb))
            return c_cache[bid]

        def get_par(pid):
            if pid not in par_cache:
                pb = br_by_id[pid]
                cp0 = get_c_sub(pb)
                zpa = pb[3]
                pM = np.zeros(Nz, dtype=np.float64)
                pc = np.zeros(Nz, dtype=np.float64)
                prh = np.zeros(Nz, dtype=np.float64)
                izp, mvp = pb[6], pb[7]
                pM[izp] = mvp
                pc[izp] = np.clip(cp0 * ((1.0 + zpa) / (1.0 + zsample[izp])) ** 0.65, 1.5, 39.5)
                prh[izp] = ((3.0 * mvp) / (4.0 * np.pi * Dvsample[izp] * rhoc_z[izp])) ** (1.0 / 3.0)
                par_cache[pid] = (pM, pc, prh)
            return par_cache[pid]

        n_b = len(branches) - 1
        u_v_pre = rng.standard_normal(n_b)
        u_c_pre = rng.random(n_b)
        u_v_main = rng.standard_normal(n_b)
        u_c_main = rng.random(n_b)
        cos_th = rng.uniform(-1.0, 1.0, n_b)
        ph_arr = rng.uniform(0.0, 2.0 * np.pi, n_b)
        # Stochastic f_pre ~ clipped normal(0.77, 0.15) in [0.35, 1.00] (median ~ 0.77, mean ~ 0.768)
        f_stoch = np.clip(rng.normal(0.77, 0.15, n_b), 0.35, 1.0)

        def proj(r_now, idx_b):
            ct = float(cos_th[idx_b])
            st = np.sqrt(max(1.0 - ct * ct, 0.0))
            ph = float(ph_arr[idx_b])
            x3, y3, z3 = r_now * st * np.cos(ph), r_now * st * np.sin(ph), r_now * ct
            return float(np.hypot(x3, y3)), float(np.hypot(x3, z3)), float(np.hypot(y3, z3))

        recs = {m: [] for m in modes}
        for ib, br in enumerate(branches[1:]):
            bord = br[1]
            ma = float(br[2])
            if ma < Mres:
                continue
            zf, zr, ord1_id = br[3], br[4], br[5]
            iz_first = min(int(np.searchsorted(zsample, zf)), Nz - 1)
            iz_rec = min(int(np.searchsorted(zsample, zr)), Nz - 1)
            if h_M[iz_rec] <= 0.0:
                continue
            c_sub = get_c_sub(br)
            rh_sub_init = float(((3.0 * ma) / (4.0 * np.pi * Dvsample[iz_first] * rhoc_z[iz_first])) ** (1.0 / 3.0))
            sig_h = float(ns._sigma_nb(h_M[iz_rec], lgM_g, sig_g))

            has_s1 = (bord >= 2 and ord1_id in br_by_id and iz_first > iz_rec)
            pM = pc = prh = None
            vv_p = ga_p = 0.0
            if has_s1:
                pM, pc, prh = get_par(ord1_id)
                if pM[iz_first] > 0.0:
                    sig_p = float(ns._sigma_nb(pM[iz_first], lgM_g, sig_g))
                    vv_p, ga_p = ns.sample_zzli2020_nb(pM[iz_first], ma, float(zsample[iz_first]), sig_p, z_g, W_g, float(u_v_pre[ib]), float(u_c_pre[ib]))
                else:
                    has_s1 = False

            def _run_two_stage(m_init_s1: float, m_init_direct: float, df_mode: int, lnL_fix: float, use_hern: bool):
                ms_u = ms_arr if use_hern else zeros_z
                ah_u = ah_arr if use_hern else zeros_z
                if has_s1:
                    ap, me, _, _ = ns.evolve_sub_ext_numba(
                        ma, c_sub, rh_sub_init, iz_first, iz_rec,
                        pM, pc, prh, zeros_z, zeros_z, tsample, vv_p, ga_p,
                        gvdb, lfb, lcs, rg, phi_res, 1.0, 1, m_init_s1, df_mode, lnL_fix,
                    )
                else:
                    ap = 1
                    me = m_init_direct if bord == 1 else (m_init_s1 if m_init_s1 > 0.0 else ma)
                if ap != 1 or me <= phi_res * ma:
                    return 0, 0.0, 0.0, 10.0
                vv_m, ga_m = ns.sample_zzli2020_nb(h_M[iz_rec], me, float(zsample[iz_rec]), sig_h, z_g, W_g, float(u_v_main[ib]), float(u_c_main[ib]))
                m_ov = -1.0 if (bord == 1 and me == ma) else me
                return ns.evolve_sub_ext_numba(
                    ma, c_sub, rh_sub_init, iz_rec, 0,
                    h_M, h_c, h_rh, ms_u, ah_u, tsample, vv_m, ga_m,
                    gvdb, lfb, lcs, rg, phi_res, 1.0, 1, m_ov, df_mode, lnL_fix,
                )

            # Spot-check kernel identity against evolve_sub_numba on first 20 direct branches of tree 0
            if it == 0 and ib < 25 and bord == 1:
                vv_m0, ga_m0 = ns.sample_zzli2020_nb(h_M[iz_rec], ma, float(zsample[iz_rec]), sig_h, z_g, W_g, float(u_v_main[ib]), float(u_c_main[ib]))
                a0, m0, _, _ = ns.evolve_sub_numba(ma, c_sub, rh_sub_init, iz_rec, 0, h_M, h_c, h_rh, tsample, vv_m0, ga_m0, gvdb, lfb, lcs, rg, phi_res, 1.0, 1, -1.0)
                a1, m1, _, _ = _run_two_stage(-1.0, ma, 0, 4.0, False)
                if a0 == 1 and a1 == 1:
                    max_ext_id_err = max(max_ext_id_err, abs(m1 - m0) / max(m0, 1e-30))

            specs = [
                ("baseline", -1.0, ma, 0, 4.0, False),
                ("B1a_direct_only_f0p77", -1.0, 0.77 * ma, 0, 4.0, False),
                ("B1a_all_f0p77_uniform", 0.77 * ma, 0.77 * ma, 0, 4.0, False),
                ("B1a_all_f0p77_stochastic_sig0p15", float(f_stoch[ib]) * ma, float(f_stoch[ib]) * ma, 0, 4.0, False),
                ("DF_fixed_lnL4_Du25", -1.0, ma, 1, 4.0, False),
                ("DF_off", -1.0, ma, 2, 0.0, False),
                ("Central_Hernquist_elliptical", -1.0, ma, 0, 4.0, True),
            ]
            for m_lbl, ms1, mdir, dfm, lnlf, uh in specs:
                al, mc, rn, rmf = _run_two_stage(ms1, mdir, dfm, lnlf, uh)
                if al == 1 and mc > 0.0 and rn <= Rv_host_0:
                    Rxy, Rxz, Ryz = proj(rn, ib)
                    recs[m_lbl].append((ma, float(mc), int(bord), float(rn), float(rmf), Rxy, Rxz, Ryz, float(zr), float(zf)))

        tmeta = {"lgM0": lgM0, "z0": z0, "c_host": c_host_0, "Rvir_kpc": Rv_host_0, "n_branches": len(branches)}
        for m in modes:
            res_trees[m].append({**tmeta, "subs": recs[m]})

    return {"trees": res_trees, "n_trunc": n_trunc, "max_ext_id_err": max_ext_id_err}


def _run_mass_scatter_batch(args: tuple) -> dict:
    """Generate Chinchilla z=0.5 hosts with realistic SymphonyGroup mass scatter N(12.86, 0.10^2)."""
    seed, lgM_list = args
    cfg, co, init, *_ = rsb._load_satgen(rsb.CHINCHILLA)
    rng = np.random.default_rng(seed)
    ns._seed_numba(int((seed + 19) % (2 ** 31 - 1)))

    z0 = 0.5
    zsample = np.unique(np.concatenate([[z0], cfg.zsample[cfg.zsample > z0]]))
    zsample = zsample[zsample <= 10.0]
    Nz = zsample.size
    tsample = np.ascontiguousarray(co.t(zsample, cfg.h, cfg.Om, cfg.OL), dtype=np.float64)
    Dvsample = np.ascontiguousarray(co.DeltaBN(zsample, cfg.Om, cfg.OL), dtype=np.float64)
    rhoc_z = 277.5 * (cfg.h ** 2) * (cfg.Om * ((1.0 + zsample) ** 3) + cfg.OL)
    zmax = float(zsample[-1])

    lgM_g = np.ascontiguousarray(cfg._lgM_grid, dtype=np.float64)
    sig_g = np.ascontiguousarray(cfg._sigma_grid, dtype=np.float64)
    z_g = np.ascontiguousarray(cfg._z_grid, dtype=np.float64)
    W_g = np.ascontiguousarray(cfg._W_grid, dtype=np.float64)
    u_g = np.ascontiguousarray(cfg.Jures_interp.x, dtype=np.float64)
    J_g = np.ascontiguousarray(cfg.Jures_interp.y, dtype=np.float64)
    gvdb = np.ascontiguousarray(cfg.gvdb_mm, dtype=np.float64)
    lfb = np.ascontiguousarray(cfg.log_fb_vals_int, dtype=np.float64)
    lcs = np.ascontiguousarray(cfg.log_cs_vals_int, dtype=np.float64)
    rg = np.ascontiguousarray(cfg.r_vals_int, dtype=np.float64)

    phi_res = 1e-4
    out_trees = []
    n_trunc = 0
    for lgM0 in lgM_list:
        M0 = 10.0 ** float(lgM0)
        Mres = 1e8  # Fixed 1e8 Msun floor across all hosts so m_b >= 9.9e8 is well resolved
        Mmin = 0.04 * Mres
        queue = [(M0, z0, 0, -1, 0, z0, z0, -1)]
        branches = []
        n_branch_tot = 1
        qi = 0
        trunc_flag = False
        while qi < len(queue) and len(branches) < 60000:
            M_acc, z_acc, bid, pid, bord, zfirst, zrec, ord1_id = queue[qi]
            qi += 1
            m_grid, _, hM, hz, cM, cz, n_tc, _ = ns.grow_branch_numba(
                M_acc, z_acc, Mres, Mmin, zmax,
                cfg.G0, cfg.gamma1, cfg.gamma2, cfg.gamma3, cfg.eps,
                lgM_g, sig_g, z_g, W_g, u_g, J_g, zsample, 12000,
            )
            if n_tc > 0:
                trunc_flag = True
            for jc in range(cM.shape[0]):
                if n_branch_tot >= 60000:
                    trunc_flag = True
                    break
                child_zrec = float(cz[jc]) if bord == 0 else zrec
                child_ord1 = n_branch_tot if bord == 0 else ord1_id
                queue.append((float(cM[jc]), float(cz[jc]), n_branch_tot, bid,
                              bord + 1, float(cz[jc]), child_zrec, child_ord1))
                n_branch_tot += 1
            izs = np.nonzero(m_grid > 0.0)[0]
            if izs.size == 0:
                iz_near = int(np.argmin(np.abs(zsample - z_acc)))
                izs = np.array([iz_near], dtype=np.int64)
                m_vals = np.array([M_acc], dtype=np.float64)
            else:
                m_vals = m_grid[izs]
            branches.append((bid, bord, M_acc, zfirst, zrec, ord1_id, izs, m_vals, hM, hz))
        if trunc_flag:
            n_trunc += 1

        main = branches[0]
        t_main = co.t(main[9], cfg.h, cfg.Om, cfg.OL)
        c_host_0 = float(ns.c2_zhao_nb(main[8], t_main))
        Rv_host_0 = rsb._rvir_kpc(M0, float(Dvsample[0]), z0, cfg.h, cfg.Om, cfg.OL)
        h_M = np.zeros(Nz, dtype=np.float64)
        h_c = np.zeros(Nz, dtype=np.float64)
        h_rh = np.zeros(Nz, dtype=np.float64)
        izs_m, mv_m = main[6], main[7]
        h_M[izs_m] = mv_m
        h_c[izs_m] = np.clip(c_host_0 * ((1.0 + z0) / (1.0 + zsample[izs_m])) ** 0.65, 1.5, 39.5)
        h_rh[izs_m] = ((3.0 * mv_m) / (4.0 * np.pi * Dvsample[izs_m] * rhoc_z[izs_m])) ** (1.0 / 3.0)

        br_by_id = {b[0]: b for b in branches}
        c_cache = {}
        par_cache = {}
        t_pref = (9.778 / cfg.h) * (2.0 / (3.0 * np.sqrt(cfg.OL)))
        rt_Om = np.sqrt(cfg.Om)

        def get_c_sub(br):
            bid = br[0]
            if bid not in c_cache:
                fac = cfg.OL / ((1.0 + br[9]) ** 3)
                tb = t_pref * np.log((np.sqrt(fac) + np.sqrt(fac + cfg.Om)) / rt_Om)
                c_cache[bid] = float(ns.c2_zhao_nb(br[8], tb))
            return c_cache[bid]

        def get_par(pid):
            if pid not in par_cache:
                pb = br_by_id[pid]
                cp0 = get_c_sub(pb)
                zpa = pb[3]
                pM = np.zeros(Nz, dtype=np.float64)
                pc = np.zeros(Nz, dtype=np.float64)
                prh = np.zeros(Nz, dtype=np.float64)
                izp, mvp = pb[6], pb[7]
                pM[izp] = mvp
                pc[izp] = np.clip(cp0 * ((1.0 + zpa) / (1.0 + zsample[izp])) ** 0.65, 1.5, 39.5)
                prh[izp] = ((3.0 * mvp) / (4.0 * np.pi * Dvsample[izp] * rhoc_z[izp])) ** (1.0 / 3.0)
                par_cache[pid] = (pM, pc, prh)
            return par_cache[pid]

        n_b = len(branches) - 1
        u_v_pre = rng.standard_normal(n_b)
        u_c_pre = rng.random(n_b)
        u_v_main = rng.standard_normal(n_b)
        u_c_main = rng.random(n_b)
        cos_th = rng.uniform(-1.0, 1.0, n_b)
        ph_arr = rng.uniform(0.0, 2.0 * np.pi, n_b)

        sub_recs = []
        for ib, br in enumerate(branches[1:]):
            bord = br[1]
            ma = float(br[2])
            if ma < Mres:
                continue
            zf, zr, ord1_id = br[3], br[4], br[5]
            iz_first = min(int(np.searchsorted(zsample, zf)), Nz - 1)
            iz_rec = min(int(np.searchsorted(zsample, zr)), Nz - 1)
            if h_M[iz_rec] <= 0.0:
                continue
            c_sub = get_c_sub(br)
            rh_sub_init = float(((3.0 * ma) / (4.0 * np.pi * Dvsample[iz_first] * rhoc_z[iz_first])) ** (1.0 / 3.0))

            if bord == 1:
                alive_pre, m_enter = 1, ma
            elif ord1_id in br_by_id and iz_first > iz_rec:
                pM, pc, prh = get_par(ord1_id)
                if pM[iz_first] > 0.0:
                    sig_p = float(ns._sigma_nb(pM[iz_first], lgM_g, sig_g))
                    vv_p, ga_p = ns.sample_zzli2020_nb(pM[iz_first], ma, float(zsample[iz_first]), sig_p, z_g, W_g, float(u_v_pre[ib]), float(u_c_pre[ib]))
                    alive_pre, m_enter, _, _ = ns.evolve_sub_numba(
                        ma, c_sub, rh_sub_init, iz_first, iz_rec,
                        pM, pc, prh, tsample, vv_p, ga_p, gvdb, lfb, lcs, rg, phi_res, 1.0, 1, -1.0,
                    )
                else:
                    alive_pre, m_enter = 1, ma
            else:
                alive_pre, m_enter = 1, ma

            if alive_pre == 1 and m_enter > phi_res * ma:
                sig_h = float(ns._sigma_nb(h_M[iz_rec], lgM_g, sig_g))
                vv_m, ga_m = ns.sample_zzli2020_nb(h_M[iz_rec], m_enter, float(zsample[iz_rec]), sig_h, z_g, W_g, float(u_v_main[ib]), float(u_c_main[ib]))
                m_ov = -1.0 if bord == 1 else m_enter
                alive, m_cur, r_now, rmf = ns.evolve_sub_numba(
                    ma, c_sub, rh_sub_init, iz_rec, 0,
                    h_M, h_c, h_rh, tsample, vv_m, ga_m, gvdb, lfb, lcs, rg, phi_res, 1.0, 1, m_ov,
                )
                if alive == 1 and m_cur > 0.0 and r_now <= Rv_host_0:
                    ct = float(cos_th[ib])
                    st = np.sqrt(max(1.0 - ct * ct, 0.0))
                    ph = float(ph_arr[ib])
                    x3, y3, z3 = r_now * st * np.cos(ph), r_now * st * np.sin(ph), r_now * ct
                    sub_recs.append((ma, float(m_cur), int(bord), float(r_now), float(rmf),
                                     float(np.hypot(x3, y3)), float(np.hypot(x3, z3)), float(np.hypot(y3, z3)), float(zr), float(zf)))
        out_trees.append({"lgM0": float(lgM0), "M0": M0, "c_host": c_host_0, "Rvir_kpc": Rv_host_0, "subs": sub_recs})
    return {"trees": out_trees, "n_trunc": n_trunc}


def _paired_ratio_se(arr_num: np.ndarray, arr_den: np.ndarray) -> float:
    n = len(arr_num)
    if n <= 1:
        return 0.0
    mu_n, mu_d = float(np.mean(arr_num)), float(np.mean(arr_den))
    if mu_d <= 0.0:
        return 0.0
    r = mu_n / mu_d
    return round(float(np.std(arr_num - r * arr_den, ddof=1) / (np.sqrt(n) * mu_d)), 4)


def _skewness(arr: np.ndarray) -> float:
    mu = float(np.mean(arr))
    sd = float(np.std(arr, ddof=1))
    if sd <= 0.0:
        return 0.0
    return round(float(np.mean(((arr - mu) / sd) ** 3)), 3)


def main() -> None:
    t0 = time.time()
    rsb.prepare_satgen_fast()
    print("=== PC-007012 Targeted Extension Studies (2 workers) ===", flush=True)

    # 1. Expanded high-resolution convergence: 48 trees at psi_res = 10^-5.3
    r_res48 = rsb.run_ensemble("res_1e-5.3_48trees", 48, 80000, rsb.PLANCK18, 13.0, 0.5, 10.0 ** (-5.3), max_branches=80000, n_workers=2)
    s_res48_1e8 = rsb.summarize_ensemble(r_res48["trees"], mb_cut=1e8)
    s_res48_99e8 = rsb.summarize_ensemble(r_res48["trees"], mb_cut=9.9e8)
    clean = lambda d: {k: v for k, v in d.items() if k not in ("n_50_arr", "n_vir_arr")}

    # 2. SymphonyGroup-like host-mass scatter ensemble: 64 Chinchilla z=0.5 hosts with log10 M_h ~ N(12.86, 0.10^2)
    t1 = time.time()
    rng_m = np.random.default_rng(70120)
    lgM_draws = np.clip(rng_m.normal(12.86, 0.10, 64), 12.56, 13.16)
    with ProcessPoolExecutor(max_workers=2) as ex:
        mparts = list(ex.map(_run_mass_scatter_batch, [(71000, lgM_draws[:32]), (72000, lgM_draws[32:])]))
    m_trees = [t for p in mparts for t in p["trees"]]
    m_trunc = sum(p["n_trunc"] for p in mparts)
    print(f"  [sym_Chin_mass_scatter_N12.86_0.10] {len(m_trees)} trees in {time.time()-t1:.1f}s (trunc={m_trunc})", flush=True)

    # Compute 3-proj vs 1-proj scatter and fixed-m_b vs fixed-(m_b/M_h) scatter
    n_t = len(m_trees)
    n50_3p_99, n50_1p_99, nvir_99 = np.zeros(n_t), np.zeros(n_t), np.zeros(n_t)
    n50_3p_rat, n50_1p_rat, nvir_rat = np.zeros(n_t), np.zeros(n_t), np.zeros(n_t)
    for it, tr in enumerate(m_trees):
        m_rat_cut = 1.3665e-4 * tr["M0"]
        for (ma, mb, order, rn, rmf, Rxy, Rxz, Ryz, zr, zf) in tr["subs"]:
            if 9.9e8 <= mb < 1e10:
                nvir_99[it] += 1.0
                if Rxy < 50.0:
                    n50_1p_99[it] += 1.0
                n50_3p_99[it] += sum(1 for R in (Rxy, Rxz, Ryz) if R < 50.0) / 3.0
            if m_rat_cut <= mb < 1e10:
                nvir_rat[it] += 1.0
                if Rxy < 50.0:
                    n50_1p_rat[it] += 1.0
                n50_3p_rat[it] += sum(1 for R in (Rxy, Rxz, Ryz) if R < 50.0) / 3.0

    def _pstat(arr: np.ndarray) -> dict:
        mu = float(np.mean(arr))
        sd = float(np.std(arr, ddof=1))
        fsd = sd / max(mu, 1e-12)
        return {
            "mean": round(mu, 3), "std": round(sd, 3),
            "frac_scatter": round(fsd, 4),
            "expected_49host_frac_se": round(fsd / 7.0, 4),
            "skewness": _skewness(arr),
        }

    # Null-hypothesis Welch t coverage under finite-count skewed empirical distribution (N1=224 vs N2=49)
    rng_w = np.random.default_rng(70121)
    null_t_1p = np.empty(20000)
    for k in range(20000):
        s1 = rng_w.choice(n50_1p_99, size=224, replace=True)
        s2 = rng_w.choice(n50_1p_99, size=49, replace=True)
        se = np.sqrt(np.var(s1, ddof=1) / 224.0 + np.var(s2, ddof=1) / 49.0)
        null_t_1p[k] = (np.mean(s1) - np.mean(s2)) / max(se, 1e-9)

    # 3. Paired 32-tree physics toggles (Mech B variants, DF, central Hernquist elliptical)
    t2 = time.time()
    with ProcessPoolExecutor(max_workers=2) as ex:
        pparts = list(ex.map(_run_paired_physics_batch, [(61000, 16), (62000, 16)]))
    p_trunc = sum(p["n_trunc"] for p in pparts)
    max_ext_id = max(p["max_ext_id_err"] for p in pparts)
    assert max_ext_id < 1e-12, f"evolve_sub_ext_numba identity failed: {max_ext_id}"
    print(f"  [paired_physics_32trees] 32 trees in {time.time()-t2:.1f}s (trunc={p_trunc}, ext_id_err={max_ext_id:.1e})", flush=True)

    modes = list(pparts[0]["trees"].keys())
    p_all = {m: [t for p in pparts for t in p["trees"][m]] for m in modes}
    s_p0 = rsb.summarize_ensemble(p_all["baseline"], mb_cut=1e8)
    physics_tbl = []
    for m in modes:
        sm = rsb.summarize_ensemble(p_all[m], mb_cut=1e8)
        physics_tbl.append({
            "mode": m,
            "n_trees": sm["n_trees"],
            "N_vir_mean": sm["N_vir_mean"],
            "fs_Sigma_50_e3": sm["fs_Sigma_sub_50_e3"],
            "fs_Sigma_1020_e3": sm["fs_Sigma_sub_1020_e3"],
            "ratio_vir_vs_base": round(sm["N_vir_mean"] / max(s_p0["N_vir_mean"], 1e-9), 4),
            "ratio_vir_se": _paired_ratio_se(sm["n_vir_arr"], s_p0["n_vir_arr"]),
            "ratio_50_vs_base": round(sm["fs_Sigma_sub_50_e3"] / max(s_p0["fs_Sigma_sub_50_e3"], 1e-9), 4),
            "ratio_50_se": _paired_ratio_se(sm["n_50_arr"], s_p0["n_50_arr"]),
            "ratio_1020_vs_base": round(sm["fs_Sigma_sub_1020_e3"] / max(s_p0["fs_Sigma_sub_1020_e3"], 1e-9), 4),
        })

    out = {
        "meta": {
            "runtime_s": round(time.time() - t0, 2),
            "ext_kernel_identity_max_rel": float(max_ext_id),
            "truncations": {"res48": r_res48["n_trunc"], "mass_scatter": m_trunc, "paired_physics": p_trunc},
        },
        "expanded_resolution_1e-5p3_48trees": {
            "ge1e8": clean(s_res48_1e8),
            "ge9p9e8": clean(s_res48_99e8),
        },
        "symphony_mass_scatter_and_projection_precision": {
            "n_hosts": n_t,
            "log10_Mhost_mean": round(float(np.mean(lgM_draws)), 4),
            "log10_Mhost_std": round(float(np.std(lgM_draws, ddof=1)), 4),
            "fixed_mb_ge9p9e8_vir": _pstat(nvir_99),
            "fixed_mb_ge9p9e8_50kpc_3proj": _pstat(n50_3p_99),
            "fixed_mb_ge9p9e8_50kpc_1proj": _pstat(n50_1p_99),
            "fixed_ratio_1p37e4_vir": _pstat(nvir_rat),
            "fixed_ratio_1p37e4_50kpc_3proj": _pstat(n50_3p_rat),
            "fixed_ratio_1p37e4_50kpc_1proj": _pstat(n50_1p_rat),
            "null_welch_t_224v49_1proj_frac_gt2": round(float(np.mean(np.abs(null_t_1p) > 2.0)), 4),
            "null_welch_t_224v49_1proj_frac_gt3": round(float(np.mean(np.abs(null_t_1p) > 3.0)), 4),
            "null_welch_t_224v49_1proj_max_abs": round(float(np.max(np.abs(null_t_1p))), 2),
        },
        "paired_physics_toggles_32trees": physics_tbl,
    }

    with open(os.path.join(SCRIPT_DIR, "extensions_results.json"), "w") as f:
        json.dump(out, f, indent=2)
    with open(os.path.join(SCRIPT_DIR, "physics_toggles.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(physics_tbl[0].keys()))
        w.writeheader()
        w.writerows(physics_tbl)

    print(f"DONE extensions in {out['meta']['runtime_s']:.1f}s", flush=True)
    print("  res48 1e8:", json.dumps(out["expanded_resolution_1e-5p3_48trees"]["ge1e8"]), flush=True)
    print("  res48 9.9e8:", json.dumps(out["expanded_resolution_1e-5p3_48trees"]["ge9p9e8"]), flush=True)
    print("  mass_scatter:", json.dumps(out["symphony_mass_scatter_and_projection_precision"]), flush=True)
    print("  physics_toggles:", json.dumps(physics_tbl), flush=True)


if __name__ == "__main__":
    main()

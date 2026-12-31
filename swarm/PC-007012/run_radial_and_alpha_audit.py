"""Targeted 3D radial profile validation and paired alpha-sensitivity audit for PC-007012.

Performs three reproducible checks (~8-9 min on 2 CPU cores) using the verified Numba SatGen kernels:
  1. Direct 3D differential radial density n_sub(r/r_v) [kpc^-3] in SatGen (64 trees, Planck 2018,
     10^13.0 Msun, z=0.5, 9 < log10(m_b/Msun) < 10) compared directly against Gannon et al. (2025)
     Fig. 1 (Galacticus evolved & Symphony) and Table I (Han+2016 transfer-function slope gamma).
  2. Direct 3D normalized cumulative radial profile N_tilde(< r/R_vir) in SatGen (64 trees,
     Chinchilla, 10^13.12 Msun, z=0.0, m_b/M_h > 2.7e-4) compared directly against Nadler et al.
     (2023) Fig. 19 (Galacticus & SymphonyGroup), plus direct cross-check of the exact 2D Abel
     projection formula against SatGen's own 3-axis 2D projected counts.
  3. Paired 32-tree sweep of SatGen's tidal-stripping efficiency multiplier
     alpha_scale in {0.65, 0.80, 0.85, 1.00, 1.15, 1.20} (Planck 2018, 10^13.0 Msun, z=0.5),
     measuring local log-log elasticity d ln(f_s Sigma_50) / d ln(alpha) and separating modest
     within-model parameter sensitivity (+/-15-20% in alpha, strictly within SatGen) from the
     much larger He+2025 Eq. 4 BO18-vs-HBT+ unbinding offset (alpha_scale = 0.65).

Usage:
  SATGEN_DIR="$PWD/SatGen" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -u run_radial_and_alpha_audit.py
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
import verify_published_curves as vpc

ALPHA_GRID = (0.65, 0.80, 0.85, 1.00, 1.15, 1.20)


def _paired_ratio_se(arr_num: np.ndarray, arr_den: np.ndarray) -> float:
    n = len(arr_num)
    if n <= 1:
        return 0.0
    mu_n, mu_d = float(np.mean(arr_num)), float(np.mean(arr_den))
    if mu_d <= 0.0:
        return 0.0
    r = mu_n / mu_d
    return round(float(np.std(arr_num - r * arr_den, ddof=1) / (np.sqrt(n) * mu_d)), 4)


def _run_paired_alpha_batch(args: tuple) -> dict:
    """Paired sweep of SatGen stripping efficiency alpha_scale on identical merger trees & orbits."""
    seed, n_tree = args
    cfg, co, init, *_ = rsb._load_satgen(rsb.PLANCK18)
    rng = np.random.default_rng(seed)
    ns._seed_numba(int((seed + 23) % (2 ** 31 - 1)))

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

    res_trees = {a: [] for a in ALPHA_GRID}
    n_trunc = 0

    for _ in range(n_tree):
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

        def proj(r_now, idx_b):
            ct = float(cos_th[idx_b])
            st = np.sqrt(max(1.0 - ct * ct, 0.0))
            ph = float(ph_arr[idx_b])
            x3, y3, z3 = r_now * st * np.cos(ph), r_now * st * np.sin(ph), r_now * ct
            return float(np.hypot(x3, y3)), float(np.hypot(x3, z3)), float(np.hypot(y3, z3))

        recs = {a: [] for a in ALPHA_GRID}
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

            for asc in ALPHA_GRID:
                if has_s1:
                    ap, me, _, _ = ns.evolve_sub_numba(
                        ma, c_sub, rh_sub_init, iz_first, iz_rec,
                        pM, pc, prh, tsample, vv_p, ga_p,
                        gvdb, lfb, lcs, rg, phi_res, asc, 1, -1.0,
                    )
                else:
                    ap, me = 1, ma
                if ap == 1 and me > phi_res * ma:
                    vv_m, ga_m = ns.sample_zzli2020_nb(
                        h_M[iz_rec], me, float(zsample[iz_rec]), sig_h, z_g, W_g,
                        float(u_v_main[ib]), float(u_c_main[ib]),
                    )
                    m_ov = -1.0 if bord == 1 else me
                    al, mc, rn, rmf = ns.evolve_sub_numba(
                        ma, c_sub, rh_sub_init, iz_rec, 0,
                        h_M, h_c, h_rh, tsample, vv_m, ga_m,
                        gvdb, lfb, lcs, rg, phi_res, asc, 1, m_ov,
                    )
                    if al == 1 and mc > 0.0 and rn <= Rv_host_0:
                        Rxy, Rxz, Ryz = proj(rn, ib)
                        recs[asc].append((ma, float(mc), int(bord), float(rn), float(rmf), Rxy, Rxz, Ryz, float(zr), float(zf)))

        tmeta = {"lgM0": lgM0, "z0": z0, "c_host": c_host_0, "Rvir_kpc": Rv_host_0, "n_branches": len(branches)}
        for a in ALPHA_GRID:
            res_trees[a].append({**tmeta, "subs": recs[a]})

    return {"trees": res_trees, "n_trunc": n_trunc}


def analyze_z05_3d_profile(trees: list[dict]) -> dict:
    """Compare SatGen 3D n_sub(r/r_v) [kpc^-3] directly against Gannon+2025 Fig. 1 (9 < log10 m_b < 10)."""
    # Build log-spaced shell edges centered on Gannon+25 Fig. 1 bin centers
    r_g1 = vpc.GANNON25_FIG1_R
    lr = np.log10(r_g1)
    dlr = 0.5 * float(np.median(np.diff(lr)))
    edges = 10.0 ** np.concatenate([[lr[0] - dlr], 0.5 * (lr[:-1] + lr[1:]), [lr[-1] + dlr]])
    edges[-1] = min(edges[-1], 1.0)

    n_t = len(trees)
    nb = len(r_g1)
    cnt_ev = np.zeros((n_t, nb))
    cnt_un = np.zeros((n_t, nb))
    rv_kpc = float(np.mean([tr["Rvir_kpc"] for tr in trees]))
    vol_kpc3 = (4.0 / 3.0) * np.pi * (rv_kpc ** 3) * (edges[1:] ** 3 - edges[:-1] ** 3)

    for it, tr in enumerate(trees):
        rv = tr["Rvir_kpc"]
        for (ma, mb, order, rn, rmf, Rxy, Rxz, Ryz, zr, zf) in tr["subs"]:
            x = rn / rv
            ib = int(np.searchsorted(edges, x) - 1)
            if 0 <= ib < nb:
                if 1e9 <= mb < 1e10:
                    cnt_ev[it, ib] += 1.0
                if 1e9 <= ma < 1e10:
                    cnt_un[it, ib] += 1.0

    n_ev_mean = np.mean(cnt_ev, axis=0) / vol_kpc3
    n_ev_se = np.std(cnt_ev, axis=0, ddof=1) / (np.sqrt(n_t) * vol_kpc3)
    n_un_mean = np.mean(cnt_un, axis=0) / vol_kpc3

    # Fit Han+2016 transfer-function slope gamma: log(n_ev/n_un) = const + gamma * log(r/r_v)
    valid = (n_ev_mean > 0) & (n_un_mean > 0)
    slope_gamma, _ = np.polyfit(np.log(r_g1[valid]), np.log(n_ev_mean[valid] / n_un_mean[valid]), 1)

    rows = []
    for k in range(nb):
        sat_over_gal = float(n_ev_mean[k] / vpc.GANNON25_FIG1_N_GAL[k])
        sat_over_sym = float(n_ev_mean[k] / vpc.GANNON25_FIG1_N_SYM[k])
        rows.append({
            "r_over_rv": round(float(r_g1[k]), 3),
            "n_satgen_ev_kpc3": float(f"{n_ev_mean[k]:.4e}"),
            "n_satgen_ev_se_kpc3": float(f"{n_ev_se[k]:.4e}"),
            "n_gal_G25_fig1_kpc3": float(vpc.GANNON25_FIG1_N_GAL[k]),
            "n_sym_G25_fig1_kpc3": float(vpc.GANNON25_FIG1_N_SYM[k]),
            "satgen_over_gal_G25": round(sat_over_gal, 3),
            "satgen_over_sym_G25": round(sat_over_sym, 3),
        })

    ratios_all = np.array([r["satgen_over_gal_G25"] for r in rows])
    inner_mask = r_g1 <= 0.30
    outer_mask = r_g1 >= 0.50
    n_tot_sat = float(np.sum(n_ev_mean * vol_kpc3))
    n_tot_gal = float(np.sum(vpc.GANNON25_FIG1_N_GAL * vol_kpc3))
    n_tot_sym = float(np.sum(vpc.GANNON25_FIG1_N_SYM * vol_kpc3))
    return {
        "n_trees": n_t,
        "Rvir_kpc": round(rv_kpc, 2),
        "han16_gamma_satgen_fit": round(float(slope_gamma), 3),
        "han16_gamma_G25_table1": 0.98,
        "median_satgen_over_gal_all": round(float(np.median(ratios_all)), 3),
        "median_satgen_over_gal_inner_le0p30": round(float(np.median(ratios_all[inner_mask])), 3),
        "median_satgen_over_gal_outer_ge0p50": round(float(np.median(ratios_all[outer_mask])), 3),
        "shell_integrated_0p1_to_1p0": {
            "N_satgen": round(n_tot_sat, 1),
            "N_gal_G25": round(n_tot_gal, 1),
            "N_sym_G25_at_same_Rvir": round(n_tot_sym, 1),
            "satgen_over_gal": round(n_tot_sat / n_tot_gal, 3),
            "satgen_over_sym": round(n_tot_sat / n_tot_sym, 3),
            "gal_over_sym": round(n_tot_gal / n_tot_sym, 3),
        },
        "bins": rows,
    }


def analyze_z00_3d_cumulative(trees: list[dict]) -> dict:
    """Compare SatGen z=0 Group normalized 3D cumulative profile and uncapped counts against Nadler+2023."""
    m_cut = 2.7e-4 * (10.0 ** 13.12)
    r_fracs = []
    n_tot = 0
    n_proj_x12 = 0.0
    nt_uncap, nt_cap, n9_uncap, n9_cap = [], [], [], []
    for tr in trees:
        rv = tr["Rvir_kpc"]
        c_tu = c_tc = c_9u = c_9c = 0
        for (ma, mb, order, rn, rmf, Rxy, Rxz, Ryz, zr, zf) in tr["subs"]:
            if mb >= m_cut:
                c_tu += 1
                n_tot += 1
                r_fracs.append(rn / rv)
                n_proj_x12 += sum(1 for R in (Rxy, Rxz, Ryz) if R <= 0.1172 * rv) / 3.0
                if mb < 1e10:
                    c_tc += 1
            if mb >= 9.9e8:
                c_9u += 1
                if mb < 1e10:
                    c_9c += 1
        nt_uncap.append(c_tu)
        nt_cap.append(c_tc)
        n9_uncap.append(c_9u)
        n9_cap.append(c_9c)
    r_arr = np.sort(np.array(r_fracs, dtype=float))

    # Empirical F_satgen(x) on Nadler+23 Fig. 19 grid
    x_grid = vpc.NADLER23_FIG19_X
    f_sat_grid = np.searchsorted(r_arr, x_grid, side="right") / max(float(n_tot), 1.0)
    f_sat_grid[-1] = 1.0

    # Cross-check exact Abel 2D projection on SatGen's own 3D profile vs direct 3-axis 2D counts!
    f2d_abel_sat = vpc.abel_2d_projected_fraction(0.1172, x_grid, f_sat_grid)
    f2d_direct_sat = n_proj_x12 / max(float(n_tot), 1.0)

    comp = []
    for rt in (0.10, 0.15, 0.20, 0.25, 0.30, 0.50, 0.70, 1.00):
        fsat = float(np.mean(r_arr <= rt))
        fsym = float(np.interp(np.log10(rt), np.log10(x_grid), vpc.NADLER23_FIG19_F_SYM))
        fgal = float(np.interp(np.log10(rt), np.log10(x_grid), vpc.NADLER23_FIG19_F_GAL))
        comp.append({
            "r_over_Rvir": rt,
            "F_satgen_z0": round(fsat, 4),
            "F_gal_Nadler23": round(fgal, 4),
            "F_sym_Nadler23": round(fsym, 4),
            "satgen_over_gal": round(fsat / max(fgal, 1e-9), 3),
            "satgen_over_sym": round(fsat / max(fsym, 1e-9), 3),
        })

    return {
        "n_trees": len(trees),
        "n_subs_total_uncapped": n_tot,
        "nadler2023_table2_counts": {
            "N_tilde_vir_uncapped_mean": round(float(np.mean(nt_uncap)), 2),
            "N_tilde_vir_uncapped_std": round(float(np.std(nt_uncap, ddof=1)), 2),
            "N_tilde_vir_lt1e10_mean": round(float(np.mean(nt_cap)), 2),
            "N_vir_ge9p9e8_uncapped_mean": round(float(np.mean(n9_uncap)), 2),
            "N_vir_ge9p9e8_uncapped_std": round(float(np.std(n9_uncap, ddof=1)), 2),
            "N_vir_ge9p9e8_lt1e10_mean": round(float(np.mean(n9_cap)), 2),
            "Nadler23_Table2_Sym_N_tilde": "37 +/- 8 (Fig 18 mean 38.3; Gal Yang+20 mean 47.7)",
            "Nadler23_Table2_Sym_N_vir": "136 +/- 55",
        },
        "abel_vs_direct_2d_at_0p1172": {
            "F2D_abel_from_satgen_3d": round(f2d_abel_sat, 4),
            "F2D_direct_3axis_satgen": round(f2d_direct_sat, 4),
            "abs_diff": round(abs(f2d_abel_sat - f2d_direct_sat), 4),
        },
        "radial_comparison": comp,
    }


def main() -> None:
    t0 = time.time()
    rsb.prepare_satgen_fast()
    print("=== PC-007012 3D Radial Profile & Paired Alpha-Sensitivity Audit ===", flush=True)

    # 1. z=0.5 3D radial profile (64 trees, Planck18 10^13.0)
    r_z05 = rsb.run_ensemble("radial_P18_13.0_z0.5", 64, 51000, rsb.PLANCK18, 13.0, 0.5, 1e-5, max_branches=40000, n_workers=2)
    z05_prof = analyze_z05_3d_profile(r_z05["trees"])

    # 2. z=0.0 3D cumulative radial profile (64 trees, Chinchilla 10^13.12)
    r_z00 = rsb.run_ensemble("radial_Chin_13.12_z0.0", 64, 52000, rsb.CHINCHILLA, 13.12, 0.0, 1e-5, max_branches=50000, n_workers=2)
    z00_prof = analyze_z00_3d_cumulative(r_z00["trees"])

    # 3. Paired 32-tree alpha_scale sensitivity sweep (0.65, 0.80, 0.85, 1.00, 1.15, 1.20)
    t2 = time.time()
    with ProcessPoolExecutor(max_workers=2) as ex:
        aparts = list(ex.map(_run_paired_alpha_batch, [(53000, 16), (54000, 16)]))
    a_trunc = sum(p["n_trunc"] for p in aparts)
    print(f"  [paired_alpha_sweep_32trees] 32 trees x {len(ALPHA_GRID)} alphas in {time.time()-t2:.1f}s (trunc={a_trunc})", flush=True)

    a_all = {a: [t for p in aparts for t in p["trees"][a]] for a in ALPHA_GRID}
    s_ref = rsb.summarize_ensemble(a_all[1.00], mb_cut=1e8)
    alpha_tbl = []
    for a in ALPHA_GRID:
        sa = rsb.summarize_ensemble(a_all[a], mb_cut=1e8)
        alpha_tbl.append({
            "alpha_scale": a,
            "n_trees": sa["n_trees"],
            "N_vir_mean": sa["N_vir_mean"],
            "fs_Sigma_50_e3": sa["fs_Sigma_sub_50_e3"],
            "fs_Sigma_1020_e3": sa["fs_Sigma_sub_1020_e3"],
            "ratio_vir_vs_1p0": round(sa["N_vir_mean"] / max(s_ref["N_vir_mean"], 1e-9), 4),
            "ratio_vir_se": _paired_ratio_se(sa["n_vir_arr"], s_ref["n_vir_arr"]),
            "ratio_50_vs_1p0": round(sa["fs_Sigma_sub_50_e3"] / max(s_ref["fs_Sigma_sub_50_e3"], 1e-9), 4),
            "ratio_50_se": _paired_ratio_se(sa["n_50_arr"], s_ref["n_50_arr"]),
            "ratio_1020_vs_1p0": round(sa["fs_Sigma_sub_1020_e3"] / max(s_ref["fs_Sigma_sub_1020_e3"], 1e-9), 4),
        })

    # Local log-log elasticity around alpha_scale=1.0 using {0.80, 0.85, 1.00, 1.15, 1.20}
    loc = [r for r in alpha_tbl if 0.80 <= r["alpha_scale"] <= 1.20]
    lx = np.log([r["alpha_scale"] for r in loc])
    elas_50 = float(np.polyfit(lx, np.log([r["ratio_50_vs_1p0"] for r in loc]), 1)[0])
    elas_vir = float(np.polyfit(lx, np.log([r["ratio_vir_vs_1p0"] for r in loc]), 1)[0])

    out = {
        "meta": {
            "runtime_s": round(time.time() - t0, 2),
            "truncations": {"z05_radial": r_z05["n_trunc"], "z00_radial": r_z00["n_trunc"], "alpha_sweep": a_trunc},
        },
        "z0p5_3d_radial_vs_Gannon25_Fig1": z05_prof,
        "z0p0_3d_cumulative_vs_Nadler23_Fig19": z00_prof,
        "paired_alpha_sensitivity_satgen_only": {
            "scope_note": (
                "Measures tidal-stripping efficiency sensitivity strictly within DASH-calibrated SatGen; "
                "does NOT measure Galacticus's calibration uncertainty."
            ),
            "local_elasticity_dln_fs50_dln_alpha": round(elas_50, 3),
            "local_elasticity_dln_Nvir_dln_alpha": round(elas_vir, 3),
            "rows": alpha_tbl,
        },
    }

    with open(os.path.join(SCRIPT_DIR, "radial_alpha_audit.json"), "w") as f:
        json.dump(out, f, indent=2)
    with open(os.path.join(SCRIPT_DIR, "alpha_sensitivity.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(alpha_tbl[0].keys()))
        w.writeheader()
        w.writerows(alpha_tbl)

    print(f"DONE radial & alpha audit in {out['meta']['runtime_s']:.1f}s", flush=True)
    print("  z=0.5 vs Gannon+25 Fig 1:", json.dumps({k: v for k, v in z05_prof.items() if k != "bins"}), flush=True)
    print("  z=0.0 vs Nadler+23 Fig 19 (Abel check):", json.dumps(z00_prof["abel_vs_direct_2d_at_0p1172"]), flush=True)
    print("  SatGen alpha elasticity: <50kpc =", round(elas_50, 3), "| <R_vir =", round(elas_vir, 3), flush=True)
    print("  alpha_tbl:", json.dumps(alpha_tbl), flush=True)


if __name__ == "__main__":
    main()

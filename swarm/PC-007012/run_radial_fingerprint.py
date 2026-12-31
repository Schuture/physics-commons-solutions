"""3D radial-gradient fingerprint test separating candidate mechanisms for PC-007012.

Gannon et al. (2025) Fig. 1 shows Symphony/Galacticus 3D density n_sub(r/r_v) [kpc^-3]
dropping steeply inward from 0.866 at r/r_v=0.943 (mean 0.746 over 0.74-0.94 r_v) down to
0.384-0.555 (mean 0.442 over 0.11-0.28 r_v) — an inner-to-outer radial tilt of ~0.59.

This script measures the exact inner (0.10 <= r/r_v <= 0.30) vs. outer (0.70 <= r/r_v <= 1.00)
3D density suppression and inner/outer radial tilt across individual candidate mechanisms on
paired 32-tree SatGen ensembles (plus 64 Chinchilla/10^12.86 hosts for host-mass cancellation
in physical density n_sub [kpc^-3] at fixed r/r_v):
  - Host mass + cosmology (Chin/10^12.86 vs P18/10^13.0 in kpc^-3 at fixed r/r_v)
  - Outside-R_vir pre-infall stripping (Mechanism B: B1a track f=0.77, B1b shutoff f=0.77)
  - Inner-halo disruption / finder loss proxies (r_min < 0.05/0.10 r_v, m_b/m_in < 0.05/0.10, combined)
  - Stronger tidal stripping in SatGen (alpha_scale = 1.20, 1.50; SatGen-only sensitivity)
  - Central massive elliptical Hernquist potential (M_* = 2e11 Msun, a_H = 5.3 kpc)

Usage:
  SATGEN_DIR="$PWD/SatGen" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -u run_radial_fingerprint.py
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
import run_extensions as rext
import verify_published_curves as vpc


def _paired_ratio_se(arr_num: np.ndarray, arr_den: np.ndarray) -> float:
    n = len(arr_num)
    if n <= 1:
        return 0.0
    mu_n, mu_d = float(np.mean(arr_num)), float(np.mean(arr_den))
    if mu_d <= 0.0:
        return 0.0
    r = mu_n / mu_d
    return round(float(np.std(arr_num - r * arr_den, ddof=1) / (np.sqrt(n) * mu_d)), 4)


def _run_paired_fingerprint_batch(args: tuple) -> dict:
    """Paired 32-tree evolution for radial-gradient comparison across mechanisms."""
    seed, n_tree = args
    cfg, co, init, *_ = rsb._load_satgen(rsb.PLANCK18)
    rng = np.random.default_rng(seed)
    ns._seed_numba(int((seed + 31) % (2 ** 31 - 1)))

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

    modes = ("baseline", "MechB_track_f0p77", "MechB_shutoff_f0p77", "SatGen_alpha_1p20", "SatGen_alpha_1p50", "Central_Hernquist")
    res_trees = {m: [] for m in modes}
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
        ms_arr, ah_arr = rext._hernquist_arrays(h_M)

        br_by_id = {b[0]: b for b in branches}
        c_cache, par_cache = {}, {}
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

            def _evolve(ma_u: float, rh_u: float, m_init_s1: float, asc: float, use_hern: bool, recompute_p: bool = False):
                ms_u = ms_arr if use_hern else zeros_z
                ah_u = ah_arr if use_hern else zeros_z
                if has_s1:
                    if recompute_p:
                        sig_p2 = float(ns._sigma_nb(pM[iz_first], lgM_g, sig_g))
                        vv_p2, ga_p2 = ns.sample_zzli2020_nb(pM[iz_first], ma_u, float(zsample[iz_first]), sig_p2, z_g, W_g, float(u_v_pre[ib]), float(u_c_pre[ib]))
                    else:
                        vv_p2, ga_p2 = vv_p, ga_p
                    ap, me, _, _ = ns.evolve_sub_ext_numba(
                        ma_u, c_sub, rh_u, iz_first, iz_rec,
                        pM, pc, prh, zeros_z, zeros_z, tsample, vv_p2, ga_p2,
                        gvdb, lfb, lcs, rg, phi_res, asc, 1, m_init_s1, 0, 4.0,
                    )
                else:
                    ap = 1
                    me = m_init_s1 if m_init_s1 > 0.0 else ma_u
                if ap != 1 or me <= phi_res * ma_u:
                    return 0, 0.0, 0.0, 10.0
                vv_m, ga_m = ns.sample_zzli2020_nb(h_M[iz_rec], me, float(zsample[iz_rec]), sig_h, z_g, W_g, float(u_v_main[ib]), float(u_c_main[ib]))
                m_ov = -1.0 if (bord == 1 and me == ma_u) else me
                return ns.evolve_sub_ext_numba(
                    ma_u, c_sub, rh_u, iz_rec, 0,
                    h_M, h_c, h_rh, ms_u, ah_u, tsample, vv_m, ga_m,
                    gvdb, lfb, lcs, rg, phi_res, asc, 1, m_ov, 0, 4.0,
                )

            f_sc = 0.77
            specs = [
                ("baseline", ma, rh_sub_init, -1.0, 1.0, False, False),
                ("MechB_track_f0p77", ma, rh_sub_init, f_sc * ma, 1.0, False, False),
                ("MechB_shutoff_f0p77", f_sc * ma, rh_sub_init * (f_sc ** (1.0 / 3.0)), -1.0, 1.0, False, True),
                ("SatGen_alpha_1p20", ma, rh_sub_init, -1.0, 1.20, False, False),
                ("SatGen_alpha_1p50", ma, rh_sub_init, -1.0, 1.50, False, False),
                ("Central_Hernquist", ma, rh_sub_init, -1.0, 1.0, True, False),
            ]
            for lbl, ma_u, rh_u, ms1, asc, uh, rec_p in specs:
                al, mc, rn, rmf = _evolve(ma_u, rh_u, ms1, asc, uh, rec_p)
                if al == 1 and mc > 0.0 and rn <= Rv_host_0:
                    recs[lbl].append((ma_u, float(mc), float(rn / Rv_host_0), float(rmf)))

        tmeta = {"Rvir_kpc": Rv_host_0}
        for m in modes:
            res_trees[m].append({**tmeta, "subs": recs[m]})
    return {"trees": res_trees, "n_trunc": n_trunc}


def _radial_shell_densities(trees: list[dict], mb_lo: float, r_disr: float = 0.0, f_cut: float = 0.0):
    """Per-tree 3D densities n_sub [kpc^-3] in inner [0.10, 0.30], mid [0.30, 0.70], outer [0.70, 1.00]."""
    n_t = len(trees)
    d_in, d_mid, d_out = np.zeros(n_t), np.zeros(n_t), np.zeros(n_t)
    for it, tr in enumerate(trees):
        rv = tr["Rvir_kpc"]
        v_in = (4.0 / 3.0) * np.pi * (rv ** 3) * (0.30 ** 3 - 0.10 ** 3)
        v_mid = (4.0 / 3.0) * np.pi * (rv ** 3) * (0.70 ** 3 - 0.30 ** 3)
        v_out = (4.0 / 3.0) * np.pi * (rv ** 3) * (1.00 ** 3 - 0.70 ** 3)
        ci = cm = co = 0.0
        for rec in tr["subs"]:
            ma, mb = rec[0], rec[1]
            # handle both 4-tuple (from fingerprint batch) and 10-tuple (from run_ensemble)
            if len(rec) == 4:
                x, rmf = rec[2], rec[3]
            else:
                x, rmf = rec[3] / rv, rec[4]
            if not (mb_lo <= mb < 1e10):
                continue
            if r_disr > 0.0 and rmf < r_disr:
                continue
            if f_cut > 0.0 and (mb / ma) < f_cut:
                continue
            if 0.10 <= x < 0.30:
                ci += 1.0
            elif 0.30 <= x < 0.70:
                cm += 1.0
            elif 0.70 <= x <= 1.00:
                co += 1.0
        d_in[it], d_mid[it], d_out[it] = ci / v_in, cm / v_mid, co / v_out
    return d_in, d_mid, d_out


def main() -> None:
    t0 = time.time()
    rsb.prepare_satgen_fast()
    print("=== PC-007012 3D Radial-Gradient Fingerprint Test ===", flush=True)

    # 1. Paired 32-tree radial-gradient mechanisms (P18, 10^13.0, z=0.5)
    t1 = time.time()
    with ProcessPoolExecutor(max_workers=2) as ex:
        pparts = list(ex.map(_run_paired_fingerprint_batch, [(81000, 16), (82000, 16)]))
    p_trunc = sum(p["n_trunc"] for p in pparts)
    print(f"  [paired_fingerprint_32t] 32 trees in {time.time()-t1:.1f}s (trunc={p_trunc})", flush=True)
    modes = list(pparts[0]["trees"].keys())
    p_all = {m: [t for p in pparts for t in p["trees"][m]] for m in modes}

    # 2. Unpaired 64-tree Chin/10^12.86 at z=0.5 to test M_h cancellation in physical density n_sub(r/r_v) [kpc^-3]
    r_ch = rsb.run_ensemble("fp_Chin_12.86_z0.5", 64, 83000, rsb.CHINCHILLA, 12.86, 0.5, 1e-5, max_branches=50000, n_workers=2)

    # Gannon+2025 Fig. 1 benchmark radial tilt (inner 0.11-0.28 r_v vs outer 0.74-0.94 r_v)
    r_g1 = vpc.GANNON25_FIG1_R
    rat_g1 = vpc.GANNON25_FIG1_N_SYM / vpc.GANNON25_FIG1_N_GAL
    g1_in = float(np.mean(rat_g1[r_g1 <= 0.30]))
    g1_mid = float(np.mean(rat_g1[(r_g1 > 0.30) & (r_g1 < 0.70)]))
    g1_out = float(np.mean(rat_g1[r_g1 >= 0.70]))
    g1_tilt = g1_in / g1_out

    # Compute paired radial fingerprints at m_b >= 1e8 (high SNR) AND m_b >= 1e9 (Gannon Fig. 1 mass range)
    b_in, b_mid, b_out = _radial_shell_densities(p_all["baseline"], 1e8)
    b9_in, b9_mid, b9_out = _radial_shell_densities(p_all["baseline"], 1e9)

    rows = [{
        "mechanism": "Gannon+25 Fig. 1 (Symphony/Galacticus, 9<lg m<10)",
        "paired": False,
        "ratio_inner_0p1_0p3": round(g1_in, 3),
        "ratio_inner_se": None,
        "ratio_mid_0p3_0p7": round(g1_mid, 3),
        "ratio_outer_0p7_1p0": round(g1_out, 3),
        "ratio_outer_se": None,
        "inner_over_outer_tilt": round(g1_tilt, 3),
        "tilt_ge1e9": round(g1_tilt, 3),
    }]

    def _add_paired(label: str, trees: list[dict], r_disr: float = 0.0, f_cut: float = 0.0):
        di, dm, do = _radial_shell_densities(trees, 1e8, r_disr, f_cut)
        ri = float(np.mean(di) / np.mean(b_in))
        rm = float(np.mean(dm) / np.mean(b_mid))
        ro = float(np.mean(do) / np.mean(b_out))
        d9i, _, d9o = _radial_shell_densities(trees, 1e9, r_disr, f_cut)
        t9 = float((np.mean(d9i) / np.mean(b9_in)) / (np.mean(d9o) / np.mean(b9_out)))
        rows.append({
            "mechanism": label,
            "paired": True,
            "ratio_inner_0p1_0p3": round(ri, 3),
            "ratio_inner_se": _paired_ratio_se(di, b_in),
            "ratio_mid_0p3_0p7": round(rm, 3),
            "ratio_outer_0p7_1p0": round(ro, 3),
            "ratio_outer_se": _paired_ratio_se(do, b_out),
            "inner_over_outer_tilt": round(ri / ro, 3),
            "tilt_ge1e9": round(t9, 3),
        })

    _add_paired("Mech B: outside-R_vir track (f_pre=0.77)", p_all["MechB_track_f0p77"])
    _add_paired("Mech B: outside-R_vir shutoff (f_pre=0.77)", p_all["MechB_shutoff_f0p77"])
    _add_paired("Disruption cut: r_min < 0.05 r_v", p_all["baseline"], r_disr=0.05)
    _add_paired("Disruption cut: r_min < 0.10 r_v", p_all["baseline"], r_disr=0.10)
    _add_paired("Finder/strip cut: m_b/m_in < 0.05", p_all["baseline"], f_cut=0.05)
    _add_paired("Finder/strip cut: m_b/m_in < 0.10", p_all["baseline"], f_cut=0.10)
    _add_paired("Combined cut: r_min<0.05 & m_b/m_in<0.05", p_all["baseline"], r_disr=0.05, f_cut=0.05)
    _add_paired("SatGen stronger stripping (alpha x 1.20)", p_all["SatGen_alpha_1p20"])
    _add_paired("SatGen stronger stripping (alpha x 1.50)", p_all["SatGen_alpha_1p50"])
    _add_paired("Central Hernquist elliptical (2e11 Msun)", p_all["Central_Hernquist"])

    # Unpaired host-mass + cosmology in physical kpc^-3 at fixed r/r_v
    ci, cm, co = _radial_shell_densities(r_ch["trees"], 1e8)
    c9i, _, c9o = _radial_shell_densities(r_ch["trees"], 1e9)
    ri_ch = float(np.mean(ci) / np.mean(b_in))
    rm_ch = float(np.mean(cm) / np.mean(b_mid))
    ro_ch = float(np.mean(co) / np.mean(b_out))
    # Unpaired ratio SE
    def _unp_se(a, b):
        ra = np.std(a, ddof=1) / (np.sqrt(len(a)) * np.mean(a))
        rb = np.std(b, ddof=1) / (np.sqrt(len(b)) * np.mean(b))
        return round(float((np.mean(a) / np.mean(b)) * np.hypot(ra, rb)), 4)

    rows.append({
        "mechanism": "Host mass + cosmo (Chin/10^12.86 vs P18/10^13.0 in kpc^-3)",
        "paired": False,
        "ratio_inner_0p1_0p3": round(ri_ch, 3),
        "ratio_inner_se": _unp_se(ci, b_in),
        "ratio_mid_0p3_0p7": round(rm_ch, 3),
        "ratio_outer_0p7_1p0": round(ro_ch, 3),
        "ratio_outer_se": _unp_se(co, b_out),
        "inner_over_outer_tilt": round(ri_ch / ro_ch, 3),
        "tilt_ge1e9": round(float((np.mean(c9i) / np.mean(b9_in)) / (np.mean(c9o) / np.mean(b9_out))), 3),
    })

    out = {
        "meta": {"runtime_s": round(time.time() - t0, 2), "truncations": {"paired32": p_trunc, "chin64": r_ch["n_trunc"]}},
        "rows": rows,
    }
    with open(os.path.join(SCRIPT_DIR, "radial_fingerprint.json"), "w") as f:
        json.dump(out, f, indent=2)
    with open(os.path.join(SCRIPT_DIR, "radial_fingerprint.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    print(f"DONE radial fingerprint in {out['meta']['runtime_s']:.1f}s", flush=True)
    for r in rows:
        print(f"  {r['mechanism']:56s} | in={r['ratio_inner_0p1_0p3']:.3f} mid={r['ratio_mid_0p3_0p7']:.3f} out={r['ratio_outer_0p7_1p0']:.3f} | tilt={r['inner_over_outer_tilt']:.3f} (ge1e9:{r['tilt_ge1e9']:.3f})", flush=True)


if __name__ == "__main__":
    main()

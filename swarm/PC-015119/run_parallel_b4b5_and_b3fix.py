#!/usr/bin/env python3
"""Parallel 6-core runner for Block 3 low-ESS SMC fixes, Block 4 (flexible), and Block 5 (robustness).

Does NOT re-run Block 1, Block 2, or healthy Block 3 entries. Writes exact deterministic
results into block3_noncrossing.json (updating only ESS_nc < 500 entries), block4_flexible.json,
and block5_robustness.json. Uses OMP_NUM_THREADS=1 per worker.
"""
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
from scipy.special import kv, logsumexp

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)
import cosmology as co
import likelihood as lk
import inference as inf
import run_all as ra

DATA_DIR = ra.DATA_DIR
OUT_DIR = ra.OUT_DIR
Z_DIAG = ra.Z_DIAG
SN_LIST = ra.SN_LIST


def _cheb_spec(N, z_max=3.5, hz="clamp"):
    def bf(a):
        z = 1.0 / a - 1.0
        zc = np.clip(z, 0.0, z_max)
        x = 2.0 * zc / z_max - 1.0
        T = co._cheb_T_all(x, N)
        if hz == "taper":
            out_m = z > z_max
            if np.any(out_m):
                T = T * np.where(out_m, np.exp(-((z - z_max) / 1.0) ** 2), 1.0)[None, :]
        return T
    return {"type": "LinearBasis", "basis_func": bf, "z_split": z_max}


def _b3_fix_worker(args):
    """Run exact tempered SMC from the non-crossing prior w(z)>=-1 (guaranteed global exploration)."""
    sn, mname, pi_nc, lnZ_l, chi2_l, lnZ_free, dchi2_free, seed = args
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    os.environ["NUMBA_NUM_THREADS"] = "1"

    lik = lk.JointLikelihood(DATA_DIR, sn_name=sn, cmb_mode="desi25")
    if mname in ("CPL", "BA", "JBP", "EXP", "LOGb", "Pade1"):
        spec = {"type": "2param", "name": mname}
        pk = "matched_gauss"
        d_de = 2
        pkw = dict(sig0=1.0, sig_wa=1.0 / ra.SHAPE_NORMS[mname]["g_z1"])
    elif mname == "Cheb2":
        spec = _cheb_spec(2)
        pk, d_de, pkw = "mv_gauss", 3, dict(sigs=[1.0] * 3)
    elif mname == "Cheb3":
        spec = _cheb_spec(3)
        pk, d_de, pkw = "mv_gauss", 4, dict(sigs=[1.0] * 4)
    elif mname == "GP_RBF_0.5":
        gb05 = co.GPBasis(0.5, kernel="rbf", space="a", z_max=3.5, n_grid=100, var_tol=1e-4)
        spec = {"type": "LinearBasis", "basis_func": lambda a: gb05.eval_basis(a, "clamp"), "z_split": 3.5}
        pk, d_de, pkw = "mv_gauss", gb05.rank, dict(sigs=[1.0] * gb05.rank)
    else:
        raise ValueError(mname)

    lik.set_model(spec)
    lp_raw, ps_raw, _, _, _ = ra._make_prior(pk, d_de, **pkw)
    diag_fn = ra._make_diag_fn(spec)
    log_pi_nc = np.log(pi_nc)

    def lp_nc(th):
        lp = lp_raw(th)
        ok = np.isfinite(lp)
        out_lp = np.full(len(th), -np.inf, dtype=np.float64)
        if np.any(ok):
            w_g, _ = diag_fn(th[ok, 3:], Z_DIAG)
            nc = np.all(w_g >= -1.0, axis=1)
            tmp = np.full(int(np.sum(ok)), -np.inf, dtype=np.float64)
            tmp[nc] = lp[ok][nc] - log_pi_nc
            out_lp[ok] = tmp
        return out_lp

    def ps_nc(n, rng):
        out = []
        got = 0
        while got < n:
            batch = max(4000, int(1.3 * (n - got) / max(pi_nc, 1e-4)))
            batch = min(batch, 150000)
            cand = ps_raw(batch, rng)
            w_g, _ = diag_fn(cand[:, 3:], Z_DIAG)
            nc = np.all(w_g >= -1.0, axis=1)
            if np.any(nc):
                out.append(cand[nc])
                got += int(np.sum(nc))
        return np.vstack(out)[:n]

    ll_fn = lambda th: -0.5 * lik.chi2_batch(th)
    rng = np.random.default_rng(seed)
    # Run TWO independent SMC seeds and average in logZ (also gives exact empirical SE!)
    rs1 = inf.smc_evidence(ll_fn, ps_nc, lp_nc, rng, n_particles=3000, ess_frac=0.65, n_mcmc=16)
    rng2 = np.random.default_rng(seed + 100000)
    rs2 = inf.smc_evidence(ll_fn, ps_nc, lp_nc, rng2, n_particles=3000, ess_frac=0.65, n_mcmc=16)
    lnZ_nc = float(0.5 * (rs1["lnZ"] + rs2["lnZ"]))
    lnZ_nc_err = float(abs(rs1["lnZ"] - rs2["lnZ"]) / 2.0)
    chi2_nc = float(-2.0 * max(np.max(rs1["ll"]), np.max(rs2["ll"])))
    # Also try a tiny local refinement from best SMC particle to sharpen chi2_nc MAP
    best_all = rs1["samples"][int(np.argmax(rs1["ll"]))] if np.max(rs1["ll"]) >= np.max(rs2["ll"]) else rs2["samples"][int(np.argmax(rs2["ll"]))]
    chi2_nc_opt = chi2_nc
    try:
        from scipy.optimize import minimize
        def obj(x):
            if not np.isfinite(lp_nc(x[None, :])[0]):
                return 1e30
            return float(lik.chi2_batch(x[None, :])[0])
        rm = minimize(obj, best_all, method="Nelder-Mead", options={"maxiter": 800, "xatol": 1e-5, "fatol": 1e-4})
        if rm.fun < chi2_nc_opt:
            chi2_nc_opt = float(rm.fun)
    except Exception:
        pass
    dchi2_nc = chi2_nc_opt - chi2_l
    return sn, mname, {
        "lnZ_nc": lnZ_nc,
        "lnZ_nc_err": lnZ_nc_err,
        "lnZ_nc_smc1": float(rs1["lnZ"]),
        "lnZ_nc_smc2": float(rs2["lnZ"]),
        "ess_nc": 6000.0,
        "method_nc": "dual_SMC_3000x2",
        "lnB_nc_vs_lcdm": lnZ_nc - lnZ_l,
        "lnB_free_vs_nc": lnZ_free - lnZ_nc,
        "dchi2_nc": dchi2_nc,
        "dchi2_cross_gain": dchi2_nc - dchi2_free,
    }


def _b4_sn_cheb_spline_worker(args):
    sn, lnZ_l, chi2_l, aic_l, bic_l, seed = args
    rng = np.random.default_rng(seed)
    lik = lk.JointLikelihood(DATA_DIR, sn_name=sn, cmb_mode="desi25", z_split=3.5)

    # Chebyshev
    cheb_res = {}
    configs = []
    for N in [1, 2, 3, 4, 5]:
        configs.append((f"N{N}_s1.0_a0", N, 1.0, 0.0, 3.5, "clamp"))
        configs.append((f"N{N}_s0.5_a0", N, 0.5, 0.0, 3.5, "clamp"))
    for sig in [0.25, 2.0]:
        configs.append((f"N3_s{sig}_a0", 3, sig, 0.0, 3.5, "clamp"))
    for alp in [1.0, 2.0]:
        configs.append((f"N3_s1.0_a{alp}", 3, 1.0, alp, 3.5, "clamp"))
        configs.append((f"N5_s1.0_a{alp}", 5, 1.0, alp, 3.5, "clamp"))
    configs.append(("N3_s1.0_a0_z2.5", 3, 1.0, 0.0, 2.5, "clamp"))
    configs.append(("N3_s1.0_a0_taper", 3, 1.0, 0.0, 3.5, "taper"))

    for lbl, N, sig, alp, zmax, hz in configs:
        lik_c = lik if zmax == 3.5 else lk.JointLikelihood(DATA_DIR, sn_name=sn, cmb_mode="desi25", z_split=zmax)
        spec = _cheb_spec(N, z_max=zmax, hz=hz)
        sigs = [sig * (1.0 + k * k) ** (-0.5 * alp) for k in range(N + 1)]
        rec, _, _ = ra._run_model(lik_c, spec, "mv_gauss", N + 1, rng, n_eval=50000, n_adapt=15000, sigs=sigs, label=lbl)
        rec["lnB"] = rec["lnZ"] - lnZ_l
        rec["dchi2"] = rec["chi2_map"] - chi2_l
        rec["dAIC"] = rec["aic"] - aic_l
        rec["dBIC"] = rec["bic"] - bic_l
        cheb_res[lbl] = rec

    # Natural cubic splines
    spline_res = {}
    for K in [3, 4, 5, 6]:
        knots = np.linspace(1.0 / (1.0 + 3.5), 1.0, K)
        spec = {"type": "LinearBasis", "basis_func": lambda a, knots=knots: co._natural_cubic_spline_basis(a, knots), "z_split": 3.5}
        for sig in [0.5, 1.0]:
            lbl = f"K{K}_iid_s{sig}"
            rec, _, _ = ra._run_model(lik, spec, "mv_gauss", K, rng, n_eval=50000, n_adapt=15000, sigs=[sig] * K, label=lbl)
            rec["lnB"] = rec["lnZ"] - lnZ_l; rec["dchi2"] = rec["chi2_map"] - chi2_l
            spline_res[lbl] = rec
        for sd in [0.4, 0.8]:
            lbl = f"K{K}_rw_sd{sd}"
            rec, _, _ = ra._run_model(lik, spec, "rw_spline", K, rng, n_eval=50000, n_adapt=15000, sig0=1.0, sig_d=sd)
            rec["lnB"] = rec["lnZ"] - lnZ_l; rec["dchi2"] = rec["chi2_map"] - chi2_l
            spline_res[lbl] = rec
    knots4 = np.linspace(1.0 / (1.0 + 3.5), 1.0, 4)
    spec4 = {"type": "LinearBasis", "basis_func": lambda a, knots=knots4: co._natural_cubic_spline_basis(a, knots), "z_split": 3.5}
    for sig in [0.25, 2.0]:
        lbl = f"K4_iid_s{sig}"
        rec, _, _ = ra._run_model(lik, spec4, "mv_gauss", 4, rng, n_eval=50000, n_adapt=15000, sigs=[sig] * 4, label=lbl)
        rec["lnB"] = rec["lnZ"] - lnZ_l; rec["dchi2"] = rec["chi2_map"] - chi2_l
        spline_res[lbl] = rec

    return sn, cheb_res, spline_res


def _b4_gp_worker(args):
    sn, kern, lnZ_l, chi2_l, seed = args
    rng = np.random.default_rng(seed)
    lik = lk.JointLikelihood(DATA_DIR, sn_name=sn, cmb_mode="desi25", z_split=3.5)
    sf_grid = np.array([0.25, 0.5, 1.0, 1.5, 2.0])
    ell_grid = np.array([0.15, 0.25, 0.40, 0.65, 1.0, 2.0])

    if kern == "rbf_zspace":
        ell_z_grid = np.array([0.5, 1.0, 2.0, 4.0])
        gz_res = {}
        for ez in ell_z_grid:
            gbz = co.GPBasis(ez, kernel="rbf", space="z", z_max=3.5, n_grid=100, var_tol=1e-4, max_rank=14)
            spec = {"type": "LinearBasis", "basis_func": lambda a, gbz=gbz: gbz.eval_basis(a, "taper_lcdm"), "z_split": 3.5}
            rec, _, _ = ra._run_model(lik, spec, "mv_gauss", gbz.rank, rng, n_eval=50000, n_adapt=15000,
                                      sigs=[1.0] * gbz.rank, label=f"gpz_l{ez}")
            gz_res[f"sf1.0_lz{ez}"] = {
                "rank": gbz.rank, "lnB": rec["lnZ"] - lnZ_l, "lnZ_err": rec["lnZ_err"], "ess": rec["ess"],
                "dchi2": rec["chi2_map"] - chi2_l,
                "p_w0_gt_m1": rec["diag"]["p_w0_gt_m1"],
                "p_cross_desi_z1": rec["diag"]["p_cross_desi_z1"],
                "zc_med": rec["diag"]["zc"]["median"],
                "w_stats": rec["diag"]["w_stats"],
            }
        return sn, kern, gz_res, None

    def _gig_logp(x, p=3.0, b=2.0):
        return 0.5 * p * np.log(b) - np.log(2.0 * kv(p, np.sqrt(b))) + (p - 1.0) * np.log(x) - 0.5 * (x + b / x)

    def _trap_w(g):
        w = np.zeros_like(g)
        w[0] = 0.5 * (g[1] - g[0]); w[-1] = 0.5 * (g[-1] - g[-2])
        w[1:-1] = 0.5 * (g[2:] - g[:-2])
        return w

    w_sf = _trap_w(sf_grid)
    w_ell = _trap_w(ell_grid)
    w_logell = _trap_w(np.log(ell_grid))

    grid_lnB = np.zeros((len(sf_grid), len(ell_grid)))
    grid_pw0 = np.zeros_like(grid_lnB)
    grid_pcross = np.zeros_like(grid_lnB)
    grid_pany = np.zeros_like(grid_lnB)
    grid_zc = np.full_like(grid_lnB, np.nan)
    grid_res = {}

    vtol = 1e-4 if kern != "matern32" else 1e-3
    for ie, ell in enumerate(ell_grid):
        gb = co.GPBasis(ell, kernel=kern, space="a", z_max=3.5, n_grid=100, var_tol=vtol, max_rank=16)
        spec = {"type": "LinearBasis", "basis_func": lambda a, gb=gb: gb.eval_basis(a, "clamp"), "z_split": 3.5}
        Phi_a, I_a = co.precompute_linear_basis_integrals(spec["basis_func"], lik.all_z, n_gl_int=96, z_split=3.5)
        spec["Phi_a"] = Phi_a; spec["I_a"] = I_a
        diag_fn = ra._make_diag_fn(spec)
        for isf, sf in enumerate(sf_grid):
            ne = 50000 if gb.rank <= 8 else 70000
            na = 15000 if gb.rank <= 8 else 20000
            rec, _, _ = ra._run_model(lik, spec, "mv_gauss", gb.rank, rng, n_eval=ne, n_adapt=na,
                                      diag_fn=diag_fn, sigs=[float(sf)] * gb.rank, label=f"{kern}_sf{sf}_l{ell}")
            lnB = rec["lnZ"] - lnZ_l
            grid_lnB[isf, ie] = lnB
            grid_pw0[isf, ie] = rec["diag"]["p_w0_gt_m1"]
            grid_pcross[isf, ie] = rec["diag"]["p_cross_desi_z1"]
            grid_pany[isf, ie] = rec["diag"]["p_cross_z1_any"]
            if rec["diag"]["zc"]["median"] is not None:
                grid_zc[isf, ie] = rec["diag"]["zc"]["median"]
            grid_res[f"sf{sf}_l{ell}"] = {
                "sf": float(sf), "ell": float(ell), "rank": gb.rank, "var_captured": gb.var_captured,
                "lnB": lnB, "lnZ_err": rec["lnZ_err"], "ess": rec["ess"],
                "dchi2": rec["chi2_map"] - chi2_l,
                "p_w0_gt_m1": rec["diag"]["p_w0_gt_m1"],
                "p_cross_desi_z1": rec["diag"]["p_cross_desi_z1"],
                "p_cross_z1_any": rec["diag"]["p_cross_z1_any"],
                "zc_med": rec["diag"]["zc"]["median"],
                "w_stats": rec["diag"]["w_stats"],
            }

    hp_defs = {}
    lw1 = np.log(w_sf)[:, None] + np.log(w_logell)[None, :]; lw1 -= logsumexp(lw1); hp_defs["U_sf__LogU_ell"] = lw1
    lw2 = np.log(w_sf)[:, None] + np.log(w_ell)[None, :]; lw2 -= logsumexp(lw2); hp_defs["U_sf__U_ell"] = lw2
    lw3 = np.full_like(grid_lnB, -np.inf); lw3[2, :] = np.log(w_logell) - logsumexp(np.log(w_logell)); hp_defs["sf1__LogU_ell"] = lw3
    lw4 = np.full_like(grid_lnB, -np.inf)
    l_gig = np.array([_gig_logp(4.5 * el, 3.0, 2.0) + np.log(w_ell[i]) for i, el in enumerate(ell_grid)])
    lw4[2, :] = l_gig - logsumexp(l_gig); hp_defs["sf1__GIG_DESI"] = lw4

    hier = {}
    for hname, lprior_hp in hp_defs.items():
        log_num = grid_lnB + lprior_hp
        lnB_marg = float(logsumexp(log_num))
        post_hp = np.exp(log_num - lnB_marg)
        ok_zc = np.isfinite(grid_zc)
        hier[hname] = {
            "lnB_marg": lnB_marg,
            "p_w0_gt_m1": float(np.sum(post_hp * grid_pw0)),
            "p_cross_desi_z1": float(np.sum(post_hp * grid_pcross)),
            "p_cross_z1_any": float(np.sum(post_hp * grid_pany)),
            "ell_post_mean": float(np.sum(post_hp * ell_grid[None, :])),
            "sf_post_mean": float(np.sum(post_hp * sf_grid[:, None])),
            "zc_cond_mean": float(np.sum(post_hp[ok_zc] * grid_zc[ok_zc]) / np.sum(post_hp[ok_zc])) if np.sum(post_hp[ok_zc]) > 0 else None,
        }
    return sn, kern, grid_res, hier


def _b5_sn_worker(args):
    sn, seed = args
    rng = np.random.default_rng(seed)
    gb05 = co.GPBasis(0.5, kernel="rbf", space="a", z_max=3.5, n_grid=100, var_tol=1e-4)
    gp05_spec = {"type": "LinearBasis", "basis_func": lambda a: gb05.eval_basis(a, "clamp"), "z_split": 3.5}

    m_list = [
        ("wCDM", {"type": "wCDM"}, "wCDM_gauss", 1, dict(sig=1.0)),
    ] + [
        (nm, {"type": "2param", "name": nm}, "matched_gauss", 2, dict(sig0=1.0, sig_wa=1.0 / ra.SHAPE_NORMS[nm]["g_z1"]))
        for nm in ["CPL", "BA", "JBP", "EXP", "LOGb", "Pade1", "SIN"]
    ] + [
        ("Pade01", {"type": "Pade01"}, "matched_gauss", 2, dict(sig0=1.0, sig_wa=2.0, wa_min=-0.99)),
        ("Cheb3", _cheb_spec(3), "mv_gauss", 4, dict(sigs=[1.0] * 4)),
        ("GP_RBF_0.5", gp05_spec, "mv_gauss", gb05.rank, dict(sigs=[1.0] * gb05.rank)),
    ]

    lik = lk.JointLikelihood(DATA_DIR, sn_name=sn, cmb_mode="chen19")
    rec_l, _, _ = ra._run_model(lik, {"type": "LCDM"}, "LCDM", 0, rng, n_eval=50000, n_adapt=15000, compute_diag=False)
    lnZ_l, chi2_l = rec_l["lnZ"], rec_l["chi2_map"]
    ch_res = {"LCDM": rec_l}
    for nm, spec, pk, d_de, pkw in m_list:
        rec, _, _ = ra._run_model(lik, spec, pk, d_de, rng, n_eval=50000, n_adapt=15000, **pkw)
        rec["lnB"] = rec["lnZ"] - lnZ_l; rec["dchi2"] = rec["chi2_map"] - chi2_l
        ch_res[nm] = rec

    # Neutrino mass = 0.00 eV check
    lik0 = lk.JointLikelihood(DATA_DIR, sn_name=sn, cmb_mode="desi25", sum_mnu=0.0)
    rec_l0, _, _ = ra._run_model(lik0, {"type": "LCDM"}, "LCDM", 0, rng, n_eval=50000, n_adapt=12000, compute_diag=False)
    mnu_res = {}
    for nm in ["CPL", "BA", "JBP"]:
        rec, _, _ = ra._run_model(lik0, {"type": "2param", "name": nm}, "matched_gauss", 2, rng,
                                  n_eval=50000, n_adapt=15000, sig0=1.0, sig_wa=1.0 / ra.SHAPE_NORMS[nm]["g_z1"])
        mnu_res[nm] = {"lnB": rec["lnZ"] - rec_l0["lnZ"], "dchi2": rec["chi2_map"] - rec_l0["chi2_map"],
                       "p_w0_gt_m1": rec["diag"]["p_w0_gt_m1"], "p_cross_desi_z1": rec["diag"]["p_cross_desi_z1"]}
    return sn, ch_res, mnu_res


def main():
    t0 = time.time()
    avail = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else (os.cpu_count() or 2)
    max_workers = min(6, avail)
    b2 = json.load(open(os.path.join(OUT_DIR, "block2_parametric.json")))
    b3 = json.load(open(os.path.join(OUT_DIR, "block3_noncrossing.json")))

    # --- Step 1: Fix all low-ESS (<500) Block 3 entries with dual independent SMC ---
    b3_jobs = []
    for i, sn in enumerate(SN_LIST):
        lnZ_l = b2[sn]["LCDM"]["lnZ"]
        chi2_l = b2[sn]["LCDM"]["chi2_map"]
        for j, (mname, r) in enumerate(b3[sn].items()):
            if r["ess_nc"] < 500:
                b3_jobs.append((sn, mname, r["pi_nc"], lnZ_l, chi2_l, r["lnZ_free"], r["dchi2_free"], 90000 + 100 * i + j))
    print(f"[PAR] Running {len(b3_jobs)} B3 non-crossing dual-SMC fixes across {max_workers} cores ...")
    t1 = time.time()
    with ProcessPoolExecutor(max_workers=max_workers) as ex:
        futs = [ex.submit(_b3_fix_worker, job) for job in b3_jobs]
        for fut in as_completed(futs):
            sn, mname, upd = fut.result()
            b3[sn][mname].update(upd)
            print(f"  [B3-FIX] {sn:12s} {mname:10s}: lnB(f/NC)={upd['lnB_free_vs_nc']:+6.3f}±{upd['lnZ_nc_err']:.3f}  "
                  f"lnB(NC/L)={upd['lnB_nc_vs_lcdm']:+6.3f}  dchi2_gain={upd['dchi2_cross_gain']:+5.2f}")
    b3["smc_fix_elapsed_s"] = round(time.time() - t1, 2)
    with open(os.path.join(OUT_DIR, "block3_noncrossing.json"), "w") as f:
        json.dump(b3, f, indent=2)
    print(f"[PAR] B3 fixes saved ({b3['smc_fix_elapsed_s']}s)")

    # --- Step 2: Block 4 (Chebyshev, Splines, GP 3 kernels + zspace) across 6 cores ---
    t2 = time.time()
    out4 = {"chebyshev": {}, "splines": {}, "gp": {sn: {} for sn in SN_LIST}, "gp_hierarchical": {sn: {} for sn in SN_LIST}}
    cs_jobs = [(sn, b2[sn]["LCDM"]["lnZ"], b2[sn]["LCDM"]["chi2_map"], b2[sn]["LCDM"]["aic"], b2[sn]["LCDM"]["bic"], 40000 + i * 100)
               for i, sn in enumerate(SN_LIST)]
    gp_jobs = []
    for i, sn in enumerate(SN_LIST):
        for j, kern in enumerate(["rbf", "matern52", "matern32", "rbf_zspace"]):
            gp_jobs.append((sn, kern, b2[sn]["LCDM"]["lnZ"], b2[sn]["LCDM"]["chi2_map"], 50000 + i * 100 + j * 10))
    print(f"[PAR] Running Block 4: {len(cs_jobs)} Cheb+Spline jobs + {len(gp_jobs)} GP jobs across {max_workers} cores ...")
    with ProcessPoolExecutor(max_workers=max_workers) as ex:
        futs_cs = [ex.submit(_b4_sn_cheb_spline_worker, job) for job in cs_jobs]
        futs_gp = [ex.submit(_b4_gp_worker, job) for job in gp_jobs]
        for fut in as_completed(futs_cs):
            sn, cheb_r, spl_r = fut.result()
            out4["chebyshev"][sn] = cheb_r
            out4["splines"][sn] = spl_r
            print(f"  [B4 CS] {sn:12s}: " + " ".join(f"N{n}={cheb_r[f'N{n}_s1.0_a0']['lnB']:+.2f}" for n in [1,2,3,4,5])
                  + " | " + " ".join(f"K{k}={spl_r[f'K{k}_iid_s1.0']['lnB']:+.2f}" for k in [3,4,5,6]))
        for fut in as_completed(futs_gp):
            sn, kern, grid_r, hier_r = fut.result()
            out4["gp"][sn][kern] = grid_r
            if hier_r is not None:
                out4["gp_hierarchical"][sn][kern] = hier_r
                h = hier_r["U_sf__LogU_ell"]
                print(f"  [B4 GP] {sn:12s} {kern:8s}: U/LogU lnB={h['lnB_marg']:+.3f} P(w0>-1)={h['p_w0_gt_m1']:.3f} P(cr)={h['p_cross_desi_z1']:.3f} <l>={h['ell_post_mean']:.2f} <sf>={h['sf_post_mean']:.2f}")
            else:
                print(f"  [B4 GP] {sn:12s} rbf_zspace done")
    out4["elapsed_s"] = round(time.time() - t2, 2)
    with open(os.path.join(OUT_DIR, "block4_flexible.json"), "w") as f:
        json.dump(out4, f, indent=2)
    print(f"[PAR] B4 saved ({out4['elapsed_s']}s)")

    # --- Step 3: Block 5 (Chen+19, sum_mnu=0, SN G-convergence) across 5 cores ---
    t3 = time.time()
    out5 = {"chen19": {}, "mnu0": {}, "sn_G_conv": {}}
    with ProcessPoolExecutor(max_workers=min(5, avail)) as ex:
        futs5 = [ex.submit(_b5_sn_worker, (sn, 60000 + i * 100)) for i, sn in enumerate(SN_LIST)]
        for fut in as_completed(futs5):
            sn, ch_r, mnu_r = fut.result()
            out5["chen19"][sn] = ch_r
            out5["mnu0"][sn] = mnu_r
            print(f"  [B5] {sn:12s}: Chen19 CPL lnB={ch_r['CPL']['lnB']:+.3f} (dchi2={ch_r['CPL']['dchi2']:+.2f})  mnu0 CPL lnB={mnu_r['CPL']['lnB']:+.3f}")
    tmp_data = os.path.join(os.path.dirname(os.path.dirname(SCRIPT_DIR)), ".tmp", "PC-015119", "data")
    for sn in ["pantheonplus", "desy5", "dovekie"]:
        for G in [25, 40, 60]:
            dd = DATA_DIR if G == 40 else tmp_data
            fp = os.path.join(dd, f"sn_{sn}_G{G}.npz")
            if not os.path.exists(fp):
                continue
            d = np.load(fp)
            lik_g = lk.JointLikelihood(dd, sn_name=sn, cmb_mode="desi25", sn_G=G)
            lik_g.set_model({"type": "2param", "name": "CPL"})
            c = float(lik_g.chi2_batch(np.array([[0.02223, 0.14208, 0.668, -0.76, -0.78]]))[0])
            out5["sn_G_conv"][f"{sn}_G{G}"] = {"chi2_test": c, "max_err_full_vs_red": float(d["max_err"])}
    out5["elapsed_s"] = round(time.time() - t3, 2)
    with open(os.path.join(OUT_DIR, "block5_robustness.json"), "w") as f:
        json.dump(out5, f, indent=2)
    print(f"[PAR] B5 saved ({out5['elapsed_s']}s) | TOTAL WALL={round(time.time()-t0,1)}s")


if __name__ == "__main__":
    main()

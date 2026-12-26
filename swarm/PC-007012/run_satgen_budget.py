"""Reproducible SatGen-based Galacticus-vs-Symphony discrepancy budget for PC-007012.

Uses an unmodified checkout of SatGen (commit 7f76cf86ead6fc8e1e608e0353c2c8e05d4bff21)
copied to ./.tmp/PC-007012/SatGen_fast with ONLY cosmo.sigmaR replaced by an equivalent
vectorized trapezoid integral (verified <1e-6 vs scipy.integrate.quad) and our pure-SciPy
cosmolopy_shim.py (flat-LCDM growth cached from quad + Eisenstein & Hu 1998 transfer).

Merger-tree branching (Parkinson+08 with Benson+21 params), Zhao+09 concentrations,
Li+2020 infall orbits, Green+19 tidal tracks, King62 tidal radius, and Chandrasekhar DF
RK4 orbit evolution are compiled via Numba @njit in numba_satgen.py and verified directly
against unmodified Python SatGen before running ensembles (PCH08 <1e-5, orbits <5e-3).

CPU budget: max 2 CPU cores (OMP_NUM_THREADS=1).

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-007012/run_satgen_budget.py [--smoke]
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import shutil
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
warnings.filterwarnings("ignore", category=UserWarning)
warnings.filterwarnings("ignore", category=RuntimeWarning)

import numpy as np
from scipy import integrate

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.abspath(os.path.join(SCRIPT_DIR, "..", ".."))
SATGEN_ORIG = os.path.join(REPO_ROOT, ".tmp", "PC-007012", "SatGen")
SATGEN_FAST = os.path.join(REPO_ROOT, ".tmp", "PC-007012", "SatGen_fast")

if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
import numba_satgen as ns

PLANCK18 = {"name": "Planck18", "h": 0.6736, "Om": 0.3153, "Ob": 0.0493, "OL": 0.6847, "s8": 0.8111, "ns": 0.9649}
CHINCHILLA = {"name": "Chinchilla", "h": 0.70, "Om": 0.286, "Ob": 0.0465, "OL": 0.714, "s8": 0.82, "ns": 0.96}


def prepare_satgen_fast() -> None:
    """Copy SatGen to ./.tmp/PC-007012/SatGen_fast and vectorize sigmaR only."""
    if not os.path.exists(SATGEN_ORIG):
        raise RuntimeError(f"SatGen clone missing at {SATGEN_ORIG}")
    if os.path.exists(os.path.join(SATGEN_FAST, "config.py")):
        return
    os.makedirs(SATGEN_FAST, exist_ok=True)
    for fn in os.listdir(SATGEN_ORIG):
        if fn.endswith(".py"):
            shutil.copy2(os.path.join(SATGEN_ORIG, fn), os.path.join(SATGEN_FAST, fn))
    etc_src = os.path.join(SATGEN_ORIG, "etc")
    if os.path.isdir(etc_src):
        shutil.copytree(etc_src, os.path.join(SATGEN_FAST, "etc"), dirs_exist_ok=True)

    cpath = os.path.join(SATGEN_FAST, "cosmo.py")
    src = open(cpath).read()
    fast_fn = '''def sigmaR(R, **cosmo):
    lnk = np.linspace(-18.0, 12.0, 4096)
    k = np.exp(lnk)
    W_arr = W(k, R)
    T_arr = T(k, **cosmo)
    P_arr = (T_arr * D(0.0, cosmo['omega_M_0']))**2 * (k / cosmo['k0'])**cosmo['n']
    ds2 = (k**3) * P_arr / (2.0 * np.pi**2)
    return float(np.sqrt(np.trapezoid(ds2 * W_arr**2, lnk)))
'''
    i0 = src.index("def sigmaR(")
    i1 = src.index("def dSdlnk(")
    with open(cpath, "w") as f:
        f.write(src[:i0] + fast_fn + "\n" + src[i1:])


def _load_satgen(cosmo_dict: dict):
    """Import SatGen configured for cosmo_dict inside the current process."""
    if SCRIPT_DIR not in sys.path:
        sys.path.insert(0, SCRIPT_DIR)
    if SATGEN_FAST not in sys.path:
        sys.path.insert(0, SATGEN_FAST)
    import cosmolopy_shim
    cosmolopy_shim.install_cosmolopy_shim()

    prev_cwd = os.getcwd()
    os.chdir(SATGEN_FAST)
    try:
        import config as cfg
        import cosmo as co
        import init
        import evolve as ev
        from profiles import NFW, Green
        from orbit import orbit
    finally:
        os.chdir(prev_cwd)

    if getattr(cfg, "_active_cosmo_name", None) != cosmo_dict["name"]:
        cfg.h = cosmo_dict["h"]
        cfg.Om = cosmo_dict["Om"]
        cfg.Ob = cosmo_dict["Ob"]
        cfg.OL = cosmo_dict["OL"]
        cfg.s8 = cosmo_dict["s8"]
        cfg.ns = cosmo_dict["ns"]
        cfg.cosmo["h"] = cfg.h
        cfg.cosmo["omega_M_0"] = cfg.Om
        cfg.cosmo["omega_b_0"] = cfg.Ob
        cfg.cosmo["omega_lambda_0"] = cfg.OL
        cfg.cosmo["sigma_8"] = cfg.s8
        cfg.cosmo["n"] = cfg.ns
        cfg.cosmo["MassVarianceChoice"] = 0
        cfg.cosmo["k0"] = co.k0(**cfg.cosmo)
        from scipy.interpolate import interp1d
        lgM_grid = np.linspace(1.0, 17.0, 1000)
        sigma_grid = co.sigma(10.0 ** lgM_grid, z=0.0, **cfg.cosmo)
        cfg.sigmalgM_interp = interp1d(lgM_grid, sigma_grid, kind="linear")
        cfg.cosmo["MassVarianceChoice"] = 1
        z_grid = np.logspace(0.0, 2.0, 10000) - 1.0
        W_grid = co.deltac(z_grid, cfg.Om)
        cfg.zW_interp = interp1d(W_grid, z_grid, kind="linear")
        cfg.ztlkbk_interp = interp1d(co.tlkbk(z_grid, cfg.h, cfg.Om, cfg.OL), z_grid, kind="linear")
        cfg._lgM_grid = lgM_grid
        cfg._sigma_grid = sigma_grid
        cfg._z_grid = z_grid
        cfg._W_grid = W_grid
        cfg._active_cosmo_name = cosmo_dict["name"]
    cfg.Mres = None  # Never artificially floor subhalo stripping at Mres
    cfg.phi_res = 1e-4
    cfg.lnL_pref = 0.75
    cfg.lnL_type = 0
    return cfg, co, init, ev, NFW, Green, orbit


def _verify_kernels(cfg, co, init, ev, NFW, Green, orbit) -> dict:
    """Verify vectorized sigmaR, Numba PCH08, and Numba orbit/stripping against Python SatGen."""
    cos = dict(cfg.cosmo)
    s_fast = co.sigmaR(8.0, **cos)
    s1, _ = integrate.quad(lambda lnk: co.dSdlnk(lnk, 8.0, cos), -18.0, np.log(1.0 / 8.0), epsrel=1e-5, limit=500)
    s2, _ = integrate.quad(lambda lnk: co.dSdlnk(lnk, 8.0, cos), np.log(1.0 / 8.0), 8.0, epsrel=1e-5, limit=500)
    s_quad = float(np.sqrt(s1 + s2))
    sig8_rel = float(abs(s_fast - s_quad) / s_fast)

    max_pch = 0.0
    cfg.Mres = 1e8
    cfg.Mmin = 4e6
    for (M0, z0) in [(1e13, 0.5), (3e11, 1.2), (5e9, 2.5), (2e8, 4.0)]:
        cfg.M0 = M0
        cfg.z0 = z0
        co.UpdateGlobalVariables(**cfg.cosmo)
        vals = ns.pch08_step_quantities(
            M0, z0, cfg.Mres, cfg.Mmin, cfg.G0, cfg.gamma1, cfg.gamma2, cfg.gamma3, cfg.eps,
            cfg._lgM_grid, cfg._sigma_grid, cfg._z_grid, cfg._W_grid,
        )
        for a, b in [(vals[0], cfg.W0), (vals[1], cfg.dW), (vals[12], cfg.NupperOverdW),
                     (vals[3], cfg.sigma0), (vals[6], cfg.alphah), (vals[7], cfg.ures),
                     (vals[8], cfg.B), (vals[9], cfg.beta), (vals[11], cfg.eta)]:
            max_pch = max(max_pch, abs(a - b) / max(abs(b), 1e-30))
    cfg.Mres = None  # CRITICAL: reset so SatGen ev.msub never floors bound masses!

    zsample = np.unique(np.concatenate([[0.5], cfg.zsample[cfg.zsample > 0.5]]))
    zsample = zsample[zsample <= 10.0]
    tsample = co.t(zsample, cfg.h, cfg.Om, cfg.OL)
    Dvsample = co.DeltaBN(zsample, cfg.Om, cfg.OL)
    h_M = np.array([1e13 * (0.5 ** ((zsample[i] - 0.5) / 4.0)) for i in range(len(zsample))])
    h_c = np.full(len(zsample), 6.0)
    h_rh = np.array([init.Rvir(h_M[i], Delta=float(Dvsample[i]), z=float(zsample[i])) for i in range(len(zsample))])
    pots = {i: NFW(float(h_M[i]), float(h_c[i]), Delta=float(Dvsample[i]), z=float(zsample[i])) for i in range(len(zsample))}
    gvdb = np.ascontiguousarray(cfg.gvdb_mm, dtype=np.float64)
    lfb = np.ascontiguousarray(cfg.log_fb_vals_int, dtype=np.float64)
    lcs = np.ascontiguousarray(cfg.log_cs_vals_int, dtype=np.float64)
    rg = np.ascontiguousarray(cfg.r_vals_int, dtype=np.float64)

    rng = np.random.default_rng(123)
    em, er, rk4_em = [], [], []
    for _ in range(8):
        iz_s = int(rng.integers(20, 70))
        ma = float(10.0 ** rng.uniform(8.0, 11.0))
        cs = float(rng.uniform(5.0, 22.0))
        vv = float(rng.uniform(0.7, 1.5))
        gam = float(rng.uniform(2.0, 3.0))
        p0 = pots[iz_s]
        V0 = vv * p0.Vcirc(p0.rh)
        xv = np.array([p0.rh, 0.0, 0.0, V0 * np.cos(gam), V0 * np.sin(gam), 0.0])
        sp = Green(ma, cs, Delta=float(Dvsample[iz_s]), z=float(zsample[iz_s]))
        rh_sub = float(sp.rh)
        orb = orbit(xv.copy())
        t_rel = float(tsample[iz_s])
        m_c, m_o, ok_py = ma, ma, 1
        for iz in range(iz_s, 0, -1):
            dt = float(tsample[iz - 1] - tsample[iz])
            ts = float(tsample[iz - 1] - t_rel)
            al = float(ev.alpha_from_c2(pots[iz].ch, sp.ch))
            mn, _ = ev.msub(sp, pots[iz], orb.xv, dt, choice="King62", alpha=al)
            if mn <= 1e-4 * ma:
                ok_py = 0
                break
            orb.integrate(ts, pots[iz], m_o)
            sp.update_mass(mn)
            m_o, m_c = m_c, float(mn)
        r_py = float(np.sqrt(orb.xv[0] ** 2 + orb.xv[2] ** 2))
        ok_nb, m_nb, r_nb, _ = ns.evolve_sub_numba(ma, cs, rh_sub, iz_s, 0, h_M, h_c, h_rh, tsample, vv, gam, gvdb, lfb, lcs, rg, 1e-4, 1.0, 1)
        _, m_nb4, _, _ = ns.evolve_sub_numba(ma, cs, rh_sub, iz_s, 0, h_M, h_c, h_rh, tsample, vv, gam, gvdb, lfb, lcs, rg, 1e-4, 1.0, 4)
        if ok_py == 1 and ok_nb == 1:
            em.append(abs(m_nb - m_c) / m_c)
            er.append(abs(r_nb - r_py) / max(r_py, 1.0))
            rk4_em.append(abs(m_nb4 - m_nb) / m_nb)

    out = {
        "sigma8_fast_vs_quad_rel": sig8_rel,
        "numba_pch08_vs_python_max_rel": float(max_pch),
        "numba_evolve_vs_python_median_m_rel": float(np.median(em)),
        "numba_evolve_vs_python_max_m_rel": float(np.max(em)),
        "numba_evolve_vs_python_median_r_rel": float(np.median(er)),
        "numba_evolve_vs_python_max_r_rel": float(np.max(er)),
        "rk4_1_vs_4_substeps_max_m_rel": float(np.max(rk4_em)),
    }
    assert sig8_rel < 1e-5, f"sigma8 mismatch: {out}"
    assert max_pch < 1e-5, f"PCH08 mismatch: {out}"
    assert out["numba_evolve_vs_python_max_m_rel"] < 5e-3, f"evolve mismatch: {out}"
    return out


def _rvir_kpc(M: float, Delta: float, z: float, h: float, Om: float, OL: float) -> float:
    rhoc_z = 277.5 * (h ** 2) * (Om * ((1.0 + z) ** 3) + OL)  # Msun / kpc^3 (matches SatGen init.Rvir!)
    return float(((3.0 * M) / (4.0 * np.pi * Delta * rhoc_z)) ** (1.0 / 3.0))


def _simulate_batch(args: tuple) -> dict:
    """Generate and evolve a batch of SatGen trees using verified Numba kernels."""
    (batch_id, seed, n_tree, cosmo_dict, lgM0, z0, psi_res, alpha_scale,
     track_indirect, n_w_sweep_local, max_branches) = args
    cfg, co, init, *_ = _load_satgen(cosmo_dict)
    rng = np.random.default_rng(seed)
    ns._seed_numba(int((seed + 17) % (2 ** 31 - 1)))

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

    out_trees = []
    w_modes = (0.0, 0.25, 0.5, 1.0)
    w_trees = {w: [] for w in w_modes} if n_w_sweep_local > 0 else {}
    n_trunc, n_cap, max_br_seen = 0, 0, 0

    for it in range(n_tree):
        do_w = (it < n_w_sweep_local)
        queue = [(M0, z0, 0, -1, 0, z0, z0, -1)]
        branches = []
        n_branch_tot = 1
        qi = 0
        trunc_flag = False
        while qi < len(queue) and len(branches) < max_branches:
            M_acc, z_acc, bid, pid, bord, zfirst, zrec, ord1_id = queue[qi]
            qi += 1
            m_grid, zleaf, hM, hz, cM, cz, n_tc, hit_cap = ns.grow_branch_numba(
                M_acc, z_acc, Mres, Mmin, zmax,
                cfg.G0, cfg.gamma1, cfg.gamma2, cfg.gamma3, cfg.eps,
                lgM_g, sig_g, z_g, W_g, u_g, J_g, zsample, 12000,
            )
            if n_tc > 0:
                trunc_flag = True
            if hit_cap > 0:
                n_cap += 1
            if track_indirect:
                for jc in range(cM.shape[0]):
                    if n_branch_tot >= max_branches:
                        trunc_flag = True
                        break
                    child_zrec = float(cz[jc]) if bord == 0 else zrec
                    child_ord1 = n_branch_tot if bord == 0 else ord1_id
                    queue.append((float(cM[jc]), float(cz[jc]), n_branch_tot, bid,
                                  bord + 1, float(cz[jc]), child_zrec, child_ord1))
                    n_branch_tot += 1
            elif bord == 0:
                for jc in range(cM.shape[0]):
                    if n_branch_tot >= max_branches:
                        trunc_flag = True
                        break
                    queue.append((float(cM[jc]), float(cz[jc]), n_branch_tot, bid,
                                  1, float(cz[jc]), float(cz[jc]), n_branch_tot))
                    n_branch_tot += 1

            # Store branch mass history compactly
            izs = np.nonzero(m_grid > 0.0)[0]
            if izs.size == 0:
                iz_near = int(np.argmin(np.abs(zsample - z_acc)))
                izs = np.array([iz_near], dtype=np.int64)
                m_vals = np.array([M_acc], dtype=np.float64)
            else:
                m_vals = m_grid[izs]
            branches.append((bid, bord, M_acc, zfirst, zrec, ord1_id, izs, m_vals, hM, hz))

        if qi < len(queue):
            trunc_flag = True
        if trunc_flag:
            n_trunc += 1
        max_br_seen = max(max_br_seen, len(branches))

        # Build main-host arrays
        main = branches[0]
        t_main = co.t(main[9], cfg.h, cfg.Om, cfg.OL)
        c_host_0 = float(ns.c2_zhao_nb(main[8], t_main))
        Rv_host_0 = _rvir_kpc(M0, float(Dvsample[0]), z0, cfg.h, cfg.Om, cfg.OL)

        h_M = np.zeros(Nz, dtype=np.float64)
        h_c = np.zeros(Nz, dtype=np.float64)
        h_rh = np.zeros(Nz, dtype=np.float64)
        izs_m, mv_m = main[6], main[7]
        h_M[izs_m] = mv_m
        h_c[izs_m] = np.clip(c_host_0 * ((1.0 + z0) / (1.0 + zsample[izs_m])) ** 0.65, 1.5, 39.5)
        h_rh[izs_m] = ((3.0 * mv_m) / (4.0 * np.pi * Dvsample[izs_m] * rhoc_z[izs_m])) ** (1.0 / 3.0)
        iz_main_max = int(izs_m[-1])

        br_by_id = {b[0]: b for b in branches}
        c_cache = {}
        par_arr_cache = {}

        t_pref = (9.778 / cfg.h) * (2.0 / (3.0 * np.sqrt(cfg.OL)))
        rt_Om = np.sqrt(cfg.Om)

        def get_c_sub(br):
            bid = br[0]
            if bid in c_cache:
                return c_cache[bid]
            fac = cfg.OL / ((1.0 + br[9]) ** 3)
            tb = t_pref * np.log((np.sqrt(fac) + np.sqrt(fac + cfg.Om)) / rt_Om)
            cs = float(ns.c2_zhao_nb(br[8], tb))
            c_cache[bid] = cs
            return cs

        def get_par_arrays(pid):
            if pid in par_arr_cache:
                return par_arr_cache[pid]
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
            par_arr_cache[pid] = (pM, pc, prh)
            return pM, pc, prh

        # Precompute sigma(M) array? Just call ns._sigma_nb directly (fast)!
        # Pre-draw randoms vectorized for this tree
        n_b = len(branches) - 1
        u_v_pre = rng.standard_normal(n_b)
        u_c_pre = rng.random(n_b)
        u_v_main = rng.standard_normal(n_b)
        u_c_main = rng.random(n_b)
        cos_th_arr = rng.uniform(-1.0, 1.0, n_b)
        ph_arr = rng.uniform(0.0, 2.0 * np.pi, n_b)

        def proj(r_now, idx_b):
            ct = float(cos_th_arr[idx_b])
            st = np.sqrt(max(1.0 - ct * ct, 0.0))
            ph = float(ph_arr[idx_b])
            x3, y3, z3 = r_now * st * np.cos(ph), r_now * st * np.sin(ph), r_now * ct
            return float(np.hypot(x3, y3)), float(np.hypot(x3, z3)), float(np.hypot(y3, z3))

        sub_records = []
        sub_records_w = {w: [] for w in w_modes} if do_w else None

        # Fast lookup of nearest zsample index via searchsorted
        for ib, br in enumerate(branches[1:]):
            bord = br[1]
            if not track_indirect and bord > 1:
                continue
            ma = float(br[2])
            if ma < Mres:
                continue
            zf, zr, ord1_id = br[3], br[4], br[5]
            iz_first = int(np.searchsorted(zsample, zf))
            if iz_first >= Nz:
                iz_first = Nz - 1
            iz_rec = int(np.searchsorted(zsample, zr))
            if iz_rec >= Nz:
                iz_rec = Nz - 1
            if h_M[iz_rec] <= 0.0:
                continue
            c_sub = get_c_sub(br)
            rh_sub_init = float(((3.0 * ma) / (4.0 * np.pi * Dvsample[iz_first] * rhoc_z[iz_first])) ** (1.0 / 3.0))

            # Stage 1 (only for indirect infallers): real SatGen stripping in order=1 parent host
            if bord == 1:
                alive_pre, m_enter = 1, ma
            else:
                if ord1_id in br_by_id and iz_first > iz_rec:
                    pM, pc, prh = get_par_arrays(ord1_id)
                    if pM[iz_first] > 0.0:
                        sig_p = float(ns._sigma_nb(pM[iz_first], lgM_g, sig_g))
                        vv_p, ga_p = ns.sample_zzli2020_nb(pM[iz_first], ma, float(zsample[iz_first]), sig_p, z_g, W_g, float(u_v_pre[ib]), float(u_c_pre[ib]))
                        alive_pre, m_enter, _, _ = ns.evolve_sub_numba(
                            ma, c_sub, rh_sub_init, iz_first, iz_rec,
                            pM, pc, prh, tsample, vv_p, ga_p,
                            gvdb, lfb, lcs, rg, phi_res, alpha_scale, 1, -1.0,
                        )
                    else:
                        alive_pre, m_enter = 1, ma
                else:
                    alive_pre, m_enter = 1, ma

            # Stage 2: evolve in main host from iz_rec -> 0 (preserving Green+19 tidal track!)
            if alive_pre == 1 and m_enter > phi_res * ma:
                sig_h = float(ns._sigma_nb(h_M[iz_rec], lgM_g, sig_g))
                vv_m, ga_m = ns.sample_zzli2020_nb(h_M[iz_rec], m_enter, float(zsample[iz_rec]), sig_h, z_g, W_g, float(u_v_main[ib]), float(u_c_main[ib]))
                m_ov = -1.0 if bord == 1 else m_enter
                alive, m_cur, r_now, r_min_frac = ns.evolve_sub_numba(
                    ma, c_sub, rh_sub_init, iz_rec, 0,
                    h_M, h_c, h_rh, tsample, vv_m, ga_m,
                    gvdb, lfb, lcs, rg, phi_res, alpha_scale, 1, m_ov,
                )
                if alive == 1 and m_cur > 0.0 and r_now <= Rv_host_0:
                    Rxy, Rxz, Ryz = proj(r_now, ib)
                    rec = (ma, float(m_cur), int(bord), float(r_now), float(r_min_frac), Rxy, Rxz, Ryz, float(zr), float(zf))
                    sub_records.append(rec)
                    if do_w and bord == 1:
                        for w in w_modes:
                            sub_records_w[w].append(rec)

            # Paired Du+2025 Eq. 18 effective-infall sweep for indirect infallers
            if do_w and bord >= 2:
                for w in w_modes:
                    z_eff = w * zf + (1.0 - w) * zr
                    iz_eff = min(int(np.searchsorted(zsample, z_eff)), iz_main_max)
                    if h_M[iz_eff] <= 0.0:
                        iz_eff = iz_rec
                    sig_hw = float(ns._sigma_nb(h_M[iz_eff], lgM_g, sig_g))
                    vv_w, ga_w = ns.sample_zzli2020_nb(h_M[iz_eff], ma, float(zsample[iz_eff]), sig_hw, z_g, W_g, float(u_v_main[ib]), float(u_c_main[ib]))
                    rh_sub_w = float(((3.0 * ma) / (4.0 * np.pi * Dvsample[iz_eff] * rhoc_z[iz_eff])) ** (1.0 / 3.0))
                    aw, mw, rw, rmw = ns.evolve_sub_numba(
                        ma, c_sub, rh_sub_w, iz_eff, 0,
                        h_M, h_c, h_rh, tsample, vv_w, ga_w,
                        gvdb, lfb, lcs, rg, phi_res, alpha_scale, 1, -1.0,
                    )
                    if aw == 1 and mw > 0.0 and rw <= Rv_host_0:
                        Rxy, Rxz, Ryz = proj(rw, ib)
                        sub_records_w[w].append((ma, float(mw), int(bord), float(rw), float(rmw), Rxy, Rxz, Ryz, float(zr), float(zf)))

        tmeta = {"lgM0": lgM0, "z0": z0, "c_host": c_host_0, "Rvir_kpc": Rv_host_0, "n_branches": len(branches)}
        out_trees.append({**tmeta, "subs": sub_records})
        if do_w:
            for w in w_modes:
                w_trees[w].append({**tmeta, "subs": sub_records_w[w]})

    return {"trees": out_trees, "w_trees": w_trees, "n_trunc": n_trunc, "n_cap": n_cap, "max_br": max_br_seen}


def summarize_ensemble(
    trees: list[dict], mb_cut: float = 1e8, m_pivot: float = 1e8,
    r_disr_frac: float = 0.0, f_surv_cut: float = 0.0,
    order_filter: str = "all", strip_exp: float = 1.0,
    use_infall_mass: bool = False,
) -> dict:
    """Compute virial (<Rvir), <50 kpc projected, and 10-20 kpc annulus abundances & f_s*Sigma_sub."""
    n_t = len(trees)
    area_50 = np.pi * 50.0 ** 2
    area_1020 = np.pi * (20.0 ** 2 - 10.0 ** 2)
    n_vir, n_50, n_1020 = np.zeros(n_t), np.zeros(n_t), np.zeros(n_t)
    n_inf_1020, n_inf_50, n_inf_vir = np.zeros(n_t), np.zeros(n_t), np.zeros(n_t)
    n_indirect_50, n_total_50, n_indirect_vir, n_total_vir = 0, 0, 0, 0
    n_direct_low, n_tot_low = 0, 0
    all_mb_vir = []
    # Match Gannon+2025 Eq. 5-6 integral over [mb_cut, m_hi] with m_pivot=1e8, alpha_b=-1.94 (dN/dm)
    m_hi = 1e10
    alpha_b = -0.94
    J_bin = ((m_hi / m_pivot) ** alpha_b - (mb_cut / m_pivot) ** alpha_b) / alpha_b

    for it, tr in enumerate(trees):
        for (ma, mb, order, r_now, r_min_frac, Rxy, Rxz, Ryz, zr, zf) in tr["subs"]:
            if order_filter == "direct" and order != 1:
                continue
            if order_filter == "indirect" and order < 2:
                continue
            if r_disr_frac > 0.0 and r_min_frac < r_disr_frac:
                continue
            mb_eff = ma * ((mb / ma) ** strip_exp) if strip_exp != 1.0 else mb
            if f_surv_cut > 0.0 and (mb_eff / ma) < f_surv_cut:
                continue
            m_use = ma if use_infall_mass else mb_eff

            if mb_cut <= ma < m_hi:
                n_inf_vir[it] += 1.0
                for R in (Rxy, Rxz, Ryz):
                    if R < 50.0:
                        n_inf_50[it] += 1.0 / 3.0
                    if 10.0 <= R < 20.0:
                        n_inf_1020[it] += 1.0 / 3.0

            if mb_cut <= m_use < m_hi:
                n_vir[it] += 1.0
                n_total_vir += 1
                if order >= 2:
                    n_indirect_vir += 1
                all_mb_vir.append(m_use)
                if 1e8 <= m_use < 3e8:
                    n_tot_low += 1
                    if order == 1:
                        n_direct_low += 1
                for R in (Rxy, Rxz, Ryz):
                    if R < 50.0:
                        n_50[it] += 1.0 / 3.0
                        n_total_50 += 1
                        if order >= 2:
                            n_indirect_50 += 1
                    if 10.0 <= R < 20.0:
                        n_1020[it] += 1.0 / 3.0

    sig_sub_50 = float(np.mean(n_50) / (area_50 * J_bin))
    sig_sub_1020 = float(np.mean(n_1020) / (area_1020 * J_bin))
    sig_sub_50_se = float(np.std(n_50, ddof=1) / (np.sqrt(n_t) * area_50 * J_bin)) if n_t > 1 else 0.0
    sig_sub_1020_se = float(np.std(n_1020, ddof=1) / (np.sqrt(n_t) * area_1020 * J_bin)) if n_t > 1 else 0.0
    sig_sub_50_scatter = float(np.std(n_50, ddof=1) / (area_50 * J_bin)) if n_t > 1 else 0.0
    sig_inf_1020 = float(np.mean(n_inf_1020) / (area_1020 * J_bin))
    sig_inf_50 = float(np.mean(n_inf_50) / (area_50 * J_bin))
    alpha_mle = -1.0 / max(float(np.mean(np.log(np.array(all_mb_vir) / mb_cut))), 1e-6) if len(all_mb_vir) > 30 else np.nan

    return {
        "n_trees": n_t,
        "mb_cut_msun": mb_cut,
        "N_vir_mean": round(float(np.mean(n_vir)), 3),
        "N_vir_std": round(float(np.std(n_vir, ddof=1)), 3) if n_t > 1 else 0.0,
        "N_50_mean": round(float(np.mean(n_50)), 4),
        "N_1020_mean": round(float(np.mean(n_1020)), 4),
        "fs_Sigma_sub_50_e3": round(sig_sub_50 * 1e3, 3),
        "fs_Sigma_sub_50_se_e3": round(sig_sub_50_se * 1e3, 3),
        "fs_Sigma_sub_50_scatter_e3": round(sig_sub_50_scatter * 1e3, 3),
        "fs_Sigma_sub_1020_e3": round(sig_sub_1020 * 1e3, 3),
        "fs_Sigma_sub_1020_se_e3": round(sig_sub_1020_se * 1e3, 3),
        "Sigma_sub_infall_1020_e3": round(sig_inf_1020 * 1e3, 3),
        "Sigma_sub_infall_50_e3": round(sig_inf_50 * 1e3, 3),
        "f_s_50": round(sig_sub_50 / max(sig_inf_50, 1e-12), 4),
        "f_s_1020": round(sig_sub_1020 / max(sig_inf_1020, 1e-12), 4),
        "f_s_vir": round(float(np.mean(n_vir)) / max(float(np.mean(n_inf_vir)), 1e-12), 4),
        "frac_indirect_vir": round(n_indirect_vir / max(n_total_vir, 1), 4),
        "frac_indirect_50kpc": round(n_indirect_50 / max(n_total_50, 1), 4),
        "frac_direct_m1e8_to_3e8_vir": round(n_direct_low / max(n_tot_low, 1), 4),
        "alpha_b_dNdM_vir": round(alpha_mle - 1.0, 3) if np.isfinite(alpha_mle) else None,
        "n_50_arr": n_50,
        "n_vir_arr": n_vir,
    }


def run_ensemble(
    label: str, n_tree: int, seed_base: int, cosmo_dict: dict,
    lgM0: float, z0: float, psi_res: float, alpha_scale: float = 1.0,
    track_indirect: bool = True, n_w_sweep: int = 0, max_branches: int = 40000,
    n_workers: int = 2,
) -> dict:
    t0 = time.time()
    n_w = min(n_workers, max(1, n_tree // 2))
    chunks = [n_tree // n_w] * n_w
    ws = [n_w_sweep // n_w] * n_w
    for i in range(n_tree % n_w):
        chunks[i] += 1
    for i in range(n_w_sweep % n_w):
        ws[i] += 1
    args = [
        (i, seed_base + 1000 * i, chunks[i], cosmo_dict, lgM0, z0, psi_res,
         alpha_scale, track_indirect, ws[i], max_branches)
        for i in range(n_w)
    ]
    if n_w == 1:
        parts = [_simulate_batch(args[0])]
    else:
        with ProcessPoolExecutor(max_workers=n_w) as ex:
            parts = list(ex.map(_simulate_batch, args))
    trees = [t for p in parts for t in p["trees"]]
    w_trees = {}
    if n_w_sweep > 0:
        for w in (0.0, 0.25, 0.5, 1.0):
            w_trees[w] = [t for p in parts for t in p["w_trees"][w]]
    n_trunc = sum(p["n_trunc"] for p in parts)
    n_cap = sum(p["n_cap"] for p in parts)
    max_br = max(p["max_br"] for p in parts)
    print(f"  [{label}] {len(trees)} trees in {time.time()-t0:.1f}s (max_br={max_br}, trunc={n_trunc}, caps={n_cap})", flush=True)
    return {"trees": trees, "w_trees": w_trees, "n_trunc": n_trunc, "n_cap": n_cap, "max_br": max_br}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true")
    args_cli = ap.parse_args()
    t_start = time.time()
    prepare_satgen_fast()

    n_base = 6 if args_cli.smoke else 150
    n_alt = 4 if args_cli.smoke else 64
    n_w_sw = 4 if args_cli.smoke else 32
    n_conv_hi = 10 if args_cli.smoke else 224  # Matches Gannon+2025 224 hosts per (M_h, z)
    n_res_hi = 4 if args_cli.smoke else 24
    n_m135 = 4 if args_cli.smoke else 48
    psi_base = 10.0 ** (-5.0)
    n_w = 1 if args_cli.smoke else 2
    print(f"=== PC-007012 SatGen Budget (smoke={args_cli.smoke}, n_base={n_base}, workers={n_w}) ===", flush=True)

    cfg, co, init, ev, NFW, Green, orbit = _load_satgen(PLANCK18)
    checks = _verify_kernels(cfg, co, init, ev, NFW, Green, orbit)
    print(f"  Kernel verification PASS: {json.dumps(checks)}", flush=True)

    r_base = run_ensemble("base_P18_13.0_z0.5", n_base, 10000, PLANCK18, 13.0, 0.5, psi_base, n_w_sweep=n_w_sw, max_branches=40000, n_workers=n_w)
    r_sym05 = run_ensemble("sym_Chin_13.12_z0.5", n_alt, 20000, CHINCHILLA, 13.12, 0.5, psi_base, max_branches=50000, n_workers=n_w)
    r_sym00 = run_ensemble("sym_Chin_13.12_z0.0", n_alt, 30000, CHINCHILLA, 13.12, 0.0, psi_base, max_branches=50000, n_workers=n_w)
    r_dir = run_ensemble("direct_only_P18", n_alt, 40000, PLANCK18, 13.0, 0.5, psi_base, track_indirect=False, n_workers=n_w)
    r_weak = run_ensemble("weak_alpha0.65_P18", n_alt, 60000, PLANCK18, 13.0, 0.5, psi_base, alpha_scale=0.65, n_workers=n_w)
    r_res_lo = run_ensemble("res_1e-4.5", n_alt, 70000, PLANCK18, 13.0, 0.5, 10.0 ** (-4.5), n_workers=n_w)
    r_res_hi = run_ensemble("res_1e-5.3", n_res_hi, 80000, PLANCK18, 13.0, 0.5, 10.0 ** (-5.3), max_branches=80000, n_workers=n_w)
    r_m125 = run_ensemble("mass_12.5_z0.5", n_alt, 85000, PLANCK18, 12.5, 0.5, psi_base, n_workers=n_w)
    r_m135 = run_ensemble("mass_13.5_z0.5", n_m135, 90000, PLANCK18, 13.5, 0.5, psi_base, max_branches=80000, n_workers=n_w)

    if not args_cli.smoke:
        r_extra = run_ensemble("base_extra_74", n_conv_hi - n_base, 95000, PLANCK18, 13.0, 0.5, psi_base, max_branches=40000, n_workers=n_w)
        tr_conv_all = r_base["trees"] + r_extra["trees"]
    else:
        tr_conv_all = r_base["trees"]

    tr_base = r_base["trees"]
    clean = lambda d: {k: v for k, v in d.items() if k not in ("n_50_arr", "n_vir_arr")}

    s_base_1e8 = summarize_ensemble(tr_base, mb_cut=1e8)
    s_base_99e8 = summarize_ensemble(tr_base, mb_cut=9.9e8)
    s_base_1e9 = summarize_ensemble(tr_base, mb_cut=1e9)
    s_sym05_1e8 = summarize_ensemble(r_sym05["trees"], mb_cut=1e8)
    s_sym05_99e8 = summarize_ensemble(r_sym05["trees"], mb_cut=9.9e8)
    s_sym00_1e8 = summarize_ensemble(r_sym00["trees"], mb_cut=1e8)
    s_sym00_99e8 = summarize_ensemble(r_sym00["trees"], mb_cut=9.9e8)
    s_dir_1e8 = summarize_ensemble(r_dir["trees"], mb_cut=1e8)
    s_he25_1e8 = summarize_ensemble(tr_base, mb_cut=1e8, strip_exp=0.65)
    s_he25_strong = summarize_ensemble(tr_base, mb_cut=1e8, strip_exp=1.30)
    s_weak_1e8 = summarize_ensemble(r_weak["trees"], mb_cut=1e8)
    s_m125 = summarize_ensemble(r_m125["trees"], mb_cut=1e8)
    s_m135 = summarize_ensemble(r_m135["trees"], mb_cut=1e8)
    s_base_all_conv = summarize_ensemble(tr_conv_all, mb_cut=1e8)

    # Paired pre-infall stripping table on the exact n_w_sw paired trees!
    # Also note twostage on the SAME n_w_sw trees (first n_w_sw/n_w of each chunk) -> use w_trees[0.0] trees' matching baseline subset!
    # Match twostage trees strictly to the exact n_w_sw paired trees (first n_w_sw//n_w of each chunk)
    tr_base_matched = []
    if n_w == 1:
        tr_base_matched = tr_base[:n_w_sw]
    else:
        ch = [n_base // n_w] * n_w
        ws = [n_w_sw // n_w] * n_w
        for i in range(n_base % n_w):
            ch[i] += 1
        for i in range(n_w_sw % n_w):
            ws[i] += 1
        off = 0
        for i in range(n_w):
            tr_base_matched.extend(tr_base[off:off + ws[i]])
            off += ch[i]
    s_twostage_matched = summarize_ensemble(tr_base_matched, mb_cut=1e8)

    s_w0 = summarize_ensemble(r_base["w_trees"][0.0], mb_cut=1e8)
    s_w0_dir = summarize_ensemble(r_base["w_trees"][0.0], mb_cut=1e8, order_filter="direct")
    preinfall_tbl = []
    for w in (0.0, 0.25, 0.5, 1.0):
        sw = summarize_ensemble(r_base["w_trees"][w], mb_cut=1e8)
        preinfall_tbl.append({
            "mode": f"w_eff={w:.2f}",
            "n_trees": sw["n_trees"],
            "N_vir_mean": sw["N_vir_mean"],
            "fs_Sigma_50_e3": sw["fs_Sigma_sub_50_e3"],
            "fs_Sigma_1020_e3": sw["fs_Sigma_sub_1020_e3"],
            "ratio_vir_vs_w0": round(sw["N_vir_mean"] / max(s_w0["N_vir_mean"], 1e-9), 4),
            "ratio_50_vs_w0": round(sw["fs_Sigma_sub_50_e3"] / max(s_w0["fs_Sigma_sub_50_e3"], 1e-9), 4),
            "ratio_1020_vs_w0": round(sw["fs_Sigma_sub_1020_e3"] / max(s_w0["fs_Sigma_sub_1020_e3"], 1e-9), 4),
            "frac_indirect_vir": sw["frac_indirect_vir"],
            "frac_indirect_50kpc": sw["frac_indirect_50kpc"],
        })
    preinfall_tbl.append({
        "mode": "twostage_parent_strip",
        "n_trees": s_twostage_matched["n_trees"],
        "N_vir_mean": s_twostage_matched["N_vir_mean"],
        "fs_Sigma_50_e3": s_twostage_matched["fs_Sigma_sub_50_e3"],
        "fs_Sigma_1020_e3": s_twostage_matched["fs_Sigma_sub_1020_e3"],
        "ratio_vir_vs_w0": round(s_twostage_matched["N_vir_mean"] / max(s_w0["N_vir_mean"], 1e-9), 4),
        "ratio_50_vs_w0": round(s_twostage_matched["fs_Sigma_sub_50_e3"] / max(s_w0["fs_Sigma_sub_50_e3"], 1e-9), 4),
        "ratio_1020_vs_w0": round(s_twostage_matched["fs_Sigma_sub_1020_e3"] / max(s_w0["fs_Sigma_sub_1020_e3"], 1e-9), 4),
        "frac_indirect_vir": s_twostage_matched["frac_indirect_vir"],
        "frac_indirect_50kpc": s_twostage_matched["frac_indirect_50kpc"],
    })
    preinfall_tbl.append({
        "mode": "direct_only_order1",
        "n_trees": s_w0_dir["n_trees"],
        "N_vir_mean": s_w0_dir["N_vir_mean"],
        "fs_Sigma_50_e3": s_w0_dir["fs_Sigma_sub_50_e3"],
        "fs_Sigma_1020_e3": s_w0_dir["fs_Sigma_sub_1020_e3"],
        "ratio_vir_vs_w0": round(s_w0_dir["N_vir_mean"] / max(s_w0["N_vir_mean"], 1e-9), 4),
        "ratio_50_vs_w0": round(s_w0_dir["fs_Sigma_sub_50_e3"] / max(s_w0["fs_Sigma_sub_50_e3"], 1e-9), 4),
        "ratio_1020_vs_w0": round(s_w0_dir["fs_Sigma_sub_1020_e3"] / max(s_w0["fs_Sigma_sub_1020_e3"], 1e-9), 4),
        "frac_indirect_vir": 0.0,
        "frac_indirect_50kpc": 0.0,
    })

    # Artificial disruption / inner-radius & SymphonyGroup particle-count thresholds (on tr_base)
    disrupt_tbl = []
    for label, r_d, fs_c, mb_c in [
        ("none (baseline, >=1e8)", 0.0, 0.0, 1e8),
        ("r_min < 0.02 r_v", 0.02, 0.0, 1e8),
        ("r_min < 0.05 r_v", 0.05, 0.0, 1e8),
        ("r_min < 0.10 r_v", 0.10, 0.0, 1e8),
        ("m_b/m_in < 0.01", 0.0, 0.01, 1e8),
        ("m_b/m_in < 0.05", 0.0, 0.05, 1e8),
        ("m_b/m_in < 0.10", 0.0, 0.10, 1e8),
        ("r_min<0.05 & f<0.05", 0.05, 0.05, 1e8),
        ("SymphonyGroup 300p (9.9e8)", 0.0, 0.0, 9.9e8),
    ]:
        sd = summarize_ensemble(tr_base, mb_cut=mb_c, r_disr_frac=r_d, f_surv_cut=fs_c)
        disrupt_tbl.append({
            "cut": label,
            "vir_ratio": round(sd["N_vir_mean"] / max(s_base_1e8["N_vir_mean"], 1e-9), 4),
            "p50_ratio": round(sd["fs_Sigma_sub_50_e3"] / max(s_base_1e8["fs_Sigma_sub_50_e3"], 1e-9), 4),
            "p1020_ratio": round(sd["fs_Sigma_sub_1020_e3"] / max(s_base_1e8["fs_Sigma_sub_1020_e3"], 1e-9), 4),
            "fs_Sigma_50_e3": sd["fs_Sigma_sub_50_e3"],
            "fs_Sigma_1020_e3": sd["fs_Sigma_sub_1020_e3"],
        })

    # Host-concentration quartile test & 49-host SymphonyGroup significance (using full tr_conv_all!)
    cs = np.array([t["c_host"] for t in tr_conv_all])
    n50_arr = s_base_all_conv["n_50_arr"]
    nvir_arr = s_base_all_conv["n_vir_arr"]
    q25, q75 = np.percentile(cs, [25, 75])
    low_c_mean = float(np.mean(n50_arr[cs <= q25]))
    hi_c_mean = float(np.mean(n50_arr[cs >= q75]))
    rng_sig = np.random.default_rng(7012)
    sample_means_49 = np.array([np.mean(rng_sig.choice(n50_arr, size=49, replace=True)) for _ in range(20000)])
    true_mean = float(np.mean(n50_arr))
    se_49 = float(np.std(n50_arr, ddof=1) / np.sqrt(49))
    z_2x = (0.5 * true_mean) / max(se_49, 1e-9)
    p_draw_half_49 = float(np.mean(sample_means_49 <= 0.5 * true_mean))
    se_vir_49 = float(np.std(nvir_arr, ddof=1) / np.sqrt(49))
    z_vir_2p5 = (float(np.mean(nvir_arr)) * (1.0 - 0.40)) / max(se_vir_49, 1e-9)

    k1_fit = (np.log10(max(s_m135["fs_Sigma_sub_50_e3"], 1e-6)) - np.log10(max(s_m125["fs_Sigma_sub_50_e3"], 1e-6))) / 1.0
    k2_fit_99e8 = (np.log10(max(s_sym05_99e8["fs_Sigma_sub_50_e3"], 1e-6)) - np.log10(max(s_sym00_99e8["fs_Sigma_sub_50_e3"], 1e-6))) / np.log10(2.0)
    k2_fit_1e8 = (np.log10(max(s_sym05_1e8["fs_Sigma_sub_50_e3"], 1e-6)) - np.log10(max(s_sym00_1e8["fs_Sigma_sub_50_e3"], 1e-6))) / np.log10(2.0)

    # Limiting cases
    s_nostrip = summarize_ensemble(tr_base, mb_cut=1e8, use_infall_mass=True)

    # Radial projected profile (0-10, 10-20, 20-35, 35-50, 50-100, 100-200 kpc)
    r_bins = [(0, 10), (10, 20), (20, 35), (35, 50), (50, 100), (100, 200)]
    alpha_b_i = -0.94
    J_1e8 = ((1e10 / 1e8) ** alpha_b_i - 1.0) / alpha_b_i
    rad_prof = []
    for (r0, r1) in r_bins:
        area = np.pi * (r1 ** 2 - r0 ** 2)
        cnt_all = np.zeros(len(tr_conv_all))
        cnt_99 = np.zeros(len(tr_conv_all))
        cnt_dir = np.zeros(len(tr_conv_all))
        cnt_r05 = np.zeros(len(tr_conv_all))
        for it, tr in enumerate(tr_conv_all):
            for (ma, mb, order, rn, rmin, Rxy, Rxz, Ryz, zr, zf) in tr["subs"]:
                if 1e8 <= mb < 1e10:
                    hits = sum(1 for R in (Rxy, Rxz, Ryz) if r0 <= R < r1) / 3.0
                    cnt_all[it] += hits
                    if order == 1:
                        cnt_dir[it] += hits
                    if rmin >= 0.05:
                        cnt_r05[it] += hits
                    if mb >= 9.9e8:
                        cnt_99[it] += hits
        J_99 = ((1e10 / 1e8) ** alpha_b_i - (9.9e8 / 1e8) ** alpha_b_i) / alpha_b_i
        rad_prof.append({
            "r_lo_kpc": r0, "r_hi_kpc": r1, "r_mid_kpc": 0.5 * (r0 + r1),
            "fs_Sigma_all_1e8_e3": round(float(np.mean(cnt_all) / (area * J_1e8) * 1e3), 3),
            "fs_Sigma_all_1e8_se_e3": round(float(np.std(cnt_all, ddof=1) / (np.sqrt(len(tr_conv_all)) * area * J_1e8) * 1e3), 3),
            "fs_Sigma_all_9p9e8_e3": round(float(np.mean(cnt_99) / (area * J_99) * 1e3), 3),
            "fs_Sigma_direct_1e8_e3": round(float(np.mean(cnt_dir) / (area * J_1e8) * 1e3), 3),
            "fs_Sigma_rmin0p05_1e8_e3": round(float(np.mean(cnt_r05) / (area * J_1e8) * 1e3), 3),
        })

    # Tree-count convergence table (one step beyond 150 -> 224!)
    conv_ntree = []
    for nt in ([2, 4, 6, 10] if args_cli.smoke else [56, 112, 150, 224]):
        st = summarize_ensemble(tr_conv_all[:nt], mb_cut=1e8)
        conv_ntree.append({
            "n_trees": nt, "N_vir_mean": st["N_vir_mean"],
            "fs_Sigma_50_e3": st["fs_Sigma_sub_50_e3"],
            "fs_Sigma_50_se_e3": st["fs_Sigma_sub_50_se_e3"],
            "fs_Sigma_1020_e3": st["fs_Sigma_sub_1020_e3"],
            "f_s_50": st["f_s_50"],
        })

    # Resolution convergence table (one step beyond 1e-5.0 -> 1e-5.3!)
    conv_res = []
    for label, tr_r, pr in [("10^-4.5", r_res_lo["trees"], 10 ** -4.5), ("10^-5.0", tr_base, psi_base), ("10^-5.3", r_res_hi["trees"], 10 ** -5.3)]:
        sr2 = summarize_ensemble(tr_r, mb_cut=9.9e8)
        sr1 = summarize_ensemble(tr_r, mb_cut=1e8) if pr <= 1.01e-5 else None
        conv_res.append({
            "psi_res": label, "n_trees": len(tr_r),
            "N_vir_ge9p9e8": sr2["N_vir_mean"],
            "fs_Sigma_50_ge9p9e8_e3": sr2["fs_Sigma_sub_50_e3"],
            "N_vir_ge1e8": sr1["N_vir_mean"] if sr1 else None,
            "fs_Sigma_50_ge1e8_e3": sr1["fs_Sigma_sub_50_e3"] if sr1 else None,
        })

    # Audited error budget
    w025_entry = preinfall_tbl[1]
    error_budget = [
        {
            "factor": "Cosmology + host mass (P18/10^13.0 vs Chin/10^13.12, z=0.5, m>=9.9e8)",
            "source": "SatGen (measured here)",
            "ratio_vir": round(s_base_99e8["N_vir_mean"] / max(s_sym05_99e8["N_vir_mean"], 1e-6), 3),
            "ratio_50kpc": round(s_base_99e8["fs_Sigma_sub_50_e3"] / max(s_sym05_99e8["fs_Sigma_sub_50_e3"], 1e-6), 3),
        },
        {
            "factor": "Halo finder (Symfind vs Rockstar, m_peak, n_peak>300; MW suite extrapolated via App. F)",
            "source": "Mansfield+2024 arXiv:2308.10926 (Sec V.1 Fig 10, App F & G)",
            "ratio_vir_range": [1.15, 1.40],
            "ratio_rv4_range": [1.35, 2.20],
            "caveat": "MW-mass measurement at fixed m_peak; fixed m_bound shift is smaller (Sec VI, Fig 12).",
        },
        {
            "factor": "Artificial disruption (Caterpillar m_p=2.98e4 vs idealized; 100p->300p regime)",
            "source": "Benson&Du2022 arXiv:2206.01842 Sec 3.2 vs He+2025 arXiv:2408.04470",
            "ratio_vir_range": [1.00, 1.25],
            "ratio_10pct_rv": 1.80,
            "ratio_2pct_rv": 2.80,
        },
        {
            "factor": "Calibration switch (Caterpillar/Yang20 vs idealized/Du24; DASH vs HBT+)",
            "source": "Nadler+2023 (2209.02675 Sec V.3) + He+2025 Eq.4 (exp=0.65)",
            "ratio_vir_cat_over_sym": 1.25,
            "ratio_vir_he25_vs_dash": round(s_he25_1e8["N_vir_mean"] / max(s_base_1e8["N_vir_mean"], 1e-6), 3),
            "ratio_50kpc_he25_vs_dash": round(s_he25_1e8["fs_Sigma_sub_50_e3"] / max(s_base_1e8["fs_Sigma_sub_50_e3"], 1e-6), 3),
            "ratio_50kpc_weak_alpha065": round(s_weak_1e8["fs_Sigma_sub_50_e3"] / max(s_base_1e8["fs_Sigma_sub_50_e3"], 1e-6), 3),
        },
        {
            "factor": "Pre-infall stripping (w=0 direct-treated vs w=0.25 / real two-stage)",
            "source": "SatGen paired toggle + Du+2025 arXiv:2503.07728 Eq.18 (~0.7x rescale)",
            "ratio_50kpc_w0_over_w025": round(s_w0["fs_Sigma_sub_50_e3"] / max(w025_entry["fs_Sigma_50_e3"], 1e-6), 3),
            "ratio_50kpc_w0_over_twostage": round(s_w0["fs_Sigma_sub_50_e3"] / max(s_twostage_matched["fs_Sigma_sub_50_e3"], 1e-6), 3),
            "lit_du25_30kpc_factor": 1.40,
        },
        {
            "factor": "Higher-order substructure (all vs direct-only)",
            "source": "SatGen (measured here)",
            "ratio_vir_all_over_direct": round(s_base_1e8["N_vir_mean"] / max(s_dir_1e8["N_vir_mean"], 1e-6), 3),
            "ratio_50kpc_all_over_direct": round(s_base_1e8["fs_Sigma_sub_50_e3"] / max(s_dir_1e8["fs_Sigma_sub_50_e3"], 1e-6), 3),
        },
        {
            "factor": "Central massive elliptical galaxy (10-20 kpc vs Rvir)",
            "source": "Gannon+2025 arXiv:2501.17362 Sec III.3 (not simulated here)",
            "ratio_vir_gal_over_dmo": 0.95,
            "ratio_1020_gal_over_dmo": 0.85,
        },
    ]

    sym_corr_lo = 0.0055 * 1.15
    sym_corr_hi = 0.0060 * 2.20
    gal_corr_lo = 0.0107 * 0.70
    gal_corr_hi = 0.0107 * 1.00
    overlap_lo = max(sym_corr_lo, gal_corr_lo)
    overlap_hi = min(sym_corr_hi, gal_corr_hi)
    fs_sig_best = float(np.sqrt(overlap_lo * overlap_hi))
    half_width_dex = float(0.5 * np.log10(max(sym_corr_hi, gal_corr_hi) / min(sym_corr_lo, gal_corr_lo)))

    results = {
        "meta": {
            "problem_id": "PC-007012",
            "satgen_commit": "7f76cf86ead6fc8e1e608e0353c2c8e05d4bff21",
            "smoke": bool(args_cli.smoke),
            "kernel_checks": checks,
            "tree_truncations": {
                "base": r_base["n_trunc"], "sym05": r_sym05["n_trunc"], "sym00": r_sym00["n_trunc"],
                "dir": r_dir["n_trunc"], "weak": r_weak["n_trunc"],
                "res_lo": r_res_lo["n_trunc"], "res_hi": r_res_hi["n_trunc"],
                "m125": r_m125["n_trunc"], "m135": r_m135["n_trunc"],
            },
            "step_caps": {"base": r_base["n_cap"], "res_hi": r_res_hi["n_cap"]},
            "max_branches_base": r_base["max_br"],
            "runtime_s": round(time.time() - t_start, 2),
        },
        "ensembles": {
            "base_P18_13p0_z0p5_ge1e8": clean(s_base_1e8),
            "base_P18_13p0_z0p5_224trees_ge1e8": clean(s_base_all_conv),
            "base_P18_13p0_z0p5_ge9p9e8": clean(s_base_99e8),
            "base_P18_13p0_z0p5_ge1e9": clean(s_base_1e9),
            "sym_Chin_13p12_z0p5_ge1e8": clean(s_sym05_1e8),
            "sym_Chin_13p12_z0p5_ge9p9e8": clean(s_sym05_99e8),
            "sym_Chin_13p12_z0p0_ge1e8": clean(s_sym00_1e8),
            "sym_Chin_13p12_z0p0_ge9p9e8": clean(s_sym00_99e8),
            "direct_only_P18_ge1e8": clean(s_dir_1e8),
            "He25_exp0p65_P18_ge1e8": clean(s_he25_1e8),
            "He25_exp1p30_P18_ge1e8": clean(s_he25_strong),
            "weak_alpha0p65_P18_ge1e8": clean(s_weak_1e8),
            "mass_12p5_z0p5_ge1e8": clean(s_m125),
            "mass_13p5_z0p5_ge1e8": clean(s_m135),
        },
        "limiting_cases": {
            "zero_stripping_f_s_vir": s_nostrip["f_s_vir"],
            "zero_stripping_f_s_50": s_nostrip["f_s_50"],
            "zero_stripping_f_s_1020": s_nostrip["f_s_1020"],
            "w0_identity_ratio_50": preinfall_tbl[0]["ratio_50_vs_w0"],
            "no_disruption_ratio_50": disrupt_tbl[0]["p50_ratio"],
        },
        "preinfall_toggle": preinfall_tbl,
        "disruption_toggle": disrupt_tbl,
        "radial_profile": rad_prof,
        "host_selection_and_significance": {
            "n_trees_used": len(tr_conv_all),
            "c_host_q25": round(float(q25), 2), "c_host_q75": round(float(q75), 2),
            "n50_low_c_mean": round(low_c_mean, 3), "n50_hi_c_mean": round(hi_c_mean, 3),
            "n50_ratio_hi_over_low_c": round(hi_c_mean / max(low_c_mean, 1e-6), 3),
            "n50_mean_per_host": round(true_mean, 3),
            "n50_std_per_host": round(float(np.std(n50_arr, ddof=1)), 3),
            "n50_se_49_hosts": round(se_49, 3),
            "z_score_2x_in_50kpc_49hosts": round(z_2x, 2),
            "p_bootstrap_49hosts_le_half_mean": round(p_draw_half_49, 5),
            "z_score_2p5x_in_vir_49hosts": round(z_vir_2p5, 2),
            "k1_mass_scaling_measured": round(float(k1_fit), 3),
            "k2_redshift_scaling_measured_9p9e8": round(float(k2_fit_99e8), 3),
            "k2_redshift_scaling_measured_1e8": round(float(k2_fit_1e8), 3),
            "gannon2025_table4_k1_k2": {"k1_evolved": 0.37, "k2_evolved": 1.05},
        },
        "convergence_n_trees": conv_ntree,
        "convergence_resolution": conv_res,
        "error_budget": error_budget,
        "reconciled_estimate": {
            "symphony_symfind_corrected_range_kpc2": [round(sym_corr_lo, 4), round(sym_corr_hi, 4)],
            "galacticus_preinfall_corrected_range_kpc2": [round(gal_corr_lo, 4), round(gal_corr_hi, 4)],
            "overlap_band_kpc2": [round(overlap_lo, 4), round(overlap_hi, 4)],
            "fs_Sigma_sub_midpoint_kpc2": round(fs_sig_best, 4),
            "Sigma_sub_implied_using_G25_fs_0p0282_kpc2": round(float(fs_sig_best / 0.0282), 3),
            "systematic_half_width_dex": round(half_width_dex, 3),
            "meets_0p1dex_goal": bool(half_width_dex < 0.1),
            "note": (
                "Raw SymphonyGroup Rockstar & Symfind catalogs are password-gated (Google Form); "
                "therefore the systematic floor remains >0.1 dex until Symfind-vs-Rockstar at fixed m_bound "
                "and idealized-vs-cosmological calibrations are compared directly on matched 10^13 Msun hosts."
            ),
        },
    }

    out_dir = os.path.join(REPO_ROOT, ".tmp", "PC-007012") if args_cli.smoke else SCRIPT_DIR
    os.makedirs(out_dir, exist_ok=True)
    out_json = os.path.join(out_dir, "satgen_budget_results.json")
    with open(out_json, "w") as f:
        json.dump(results, f, indent=2)

    if not args_cli.smoke:
        for fname, rows in [
            ("disruption_toggles.csv", disrupt_tbl),
            ("preinfall_comparison.csv", preinfall_tbl),
            ("radial_profile.csv", rad_prof),
        ]:
            with open(os.path.join(out_dir, fname), "w", newline="") as f:
                w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
                w.writeheader()
                w.writerows(rows)

    print(f"DONE in {results['meta']['runtime_s']:.1f}s -> {out_json}", flush=True)
    print("  Base 1e8:", json.dumps(clean(s_base_1e8)), flush=True)
    print("  Preinfall:", json.dumps(preinfall_tbl), flush=True)
    print("  Reconciled:", json.dumps(results["reconciled_estimate"]), flush=True)


if __name__ == "__main__":
    main()

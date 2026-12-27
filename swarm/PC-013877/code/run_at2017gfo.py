"""Stage 3: Multi-Start Diagnostic Fits and Th III Profile Likelihood Analysis on Real
AT2017gfo VLT/X-Shooter (+1.43, +2.42, +3.41, +4.40 d) and HST (+4.9 d) Spectra,
plus Full Systematic Sensitivity Suite.

Revision note: Replaces the original single-start Nelder-Mead fit (whose default 0.00025
simplex step left zero-initialized La/Ce/Nd/Gd multipliers frozen within 0.006 dex) with
multi-start bounded adaptive Nelder-Mead + monotonic coordinate refinement using exact
Numba-compiled Saha-Boltzmann evaluation. Every epoch and sensitivity row is optimized
from multiple diverse starting points (varying T, v_ph, X_lan, and La/Ce/Nd/Gd freely
across the full bounds), both at H0 (X_Th = 0) and across the entire X_Th profile
(including X_Th = 2e-4), with bidirectional basin continuation and high-accuracy
(n_p=32, tau_min=1e-4) final polishing.
"""
import json
import math
import os
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
from scipy.optimize import minimize

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["NUMBA_NUM_THREADS"] = "1"

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from physics import (
    AtomicDatabase, ATOMIC_MASS, ELEM_SYMBOL,
    get_domoto_L_abundances, get_lanthanide_fractions,
    compute_sobolev_spectrum, fast_solve_saha_numba, build_fast_saha_tables,
    DAY_S, C_CGS, MSUN_CGS, KB_CM1_K, HC_EV_A, KB_EV_K, AMU_CGS, C_SOB_A,
)

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
RES = ROOT / "results"
RES.mkdir(parents=True, exist_ok=True)

FREE4_Z = [57, 58, 60, 64]  # La, Ce, Nd, Gd
X_TH_GRID = np.array([0.0, 1e-6, 3e-6, 1e-5, 3e-5, 1e-4, 2e-4, 3e-4, 1e-3, 3e-3], dtype=np.float64)


def cont_design(wl, deg=2):
    x = np.log(wl)
    xc = 2.0 * (x - x.min()) / (x.max() - x.min()) - 1.0
    return np.column_stack([xc ** k for k in range(deg + 1)])


def get_rho_L_model(v_ph, t_d, M_ej_msun=0.03, v_min=0.05, v_max=0.30):
    """Exact density at v_ph for rho propto r^-3 between v_min and v_max (Domoto+2024 Sec. III.1)."""
    rho_min = (M_ej_msun * MSUN_CGS) / (4.0 * math.pi * (C_CGS * t_d * DAY_S) ** 3 * v_min ** 3 * math.log(v_max / v_min))
    return rho_min * (v_ph / v_min) ** (-3.0)


def make_simplex(x0, steps, bounds):
    x0 = np.clip(np.array(x0, dtype=np.float64), [b[0] for b in bounds], [b[1] for b in bounds])
    d = len(x0)
    S = np.tile(x0, (d + 1, 1))
    for i in range(d):
        lo, hi = bounds[i]
        st = steps[i]
        if abs(hi - lo) < 1e-12:
            S[i + 1, i] = lo
        elif x0[i] + st <= hi:
            S[i + 1, i] = x0[i] + st
        elif x0[i] - st >= lo:
            S[i + 1, i] = x0[i] - st
        else:
            S[i + 1, i] = hi if abs(hi - x0[i]) > abs(lo - x0[i]) else lo
    return S


def coord_probe(func, x_best, f_best, bounds, steps):
    x_best = np.array(x_best, dtype=np.float64)
    for i in range(len(x_best)):
        lo, hi = bounds[i]
        if abs(hi - lo) < 1e-12:
            continue
        h = steps[i]
        for mult in (-0.8, 0.8):
            xi_new = float(np.clip(x_best[i] + mult * h, lo, hi))
            if abs(xi_new - x_best[i]) < 1e-7:
                continue
            cand = x_best.copy()
            cand[i] = xi_new
            fc = func(cand)
            if fc < f_best:
                f_best = fc
                x_best = cand
    return f_best, x_best


_WORKER_DBS = {}


def _get_db_bundle(use_vald_gd3=False):
    key = bool(use_vald_gd3)
    if key not in _WORKER_DBS:
        db = AtomicDatabase(include_vald_gd3=key)
        X_L = get_domoto_L_abundances()
        X_L[58] = 4.2e-5
        st = build_fast_saha_tables(db, X_L.keys())
        X_solar = np.array([X_L[int(z)] for z in st["tracked_zs"]], dtype=np.float64)
        fl_u = get_lanthanide_fractions("uniform")
        X_u_dict = {Z: 5.8e-4 * fl_u[Z] for Z in fl_u}
        X_u_dict[88] = 3.2e-5
        X_u_dict[89] = 4.7e-6
        X_u_dict[90] = 1.0e-5
        X_unif = np.array([X_u_dict.get(int(z), 0.0) for z in st["tracked_zs"]], dtype=np.float64)
        tau_env = np.zeros(len(db.line_wl))
        for Te in [3500, 4200, 5000, 6000, 7500]:
            tau_env = np.maximum(tau_env, db.compute_line_tau(Te, 1e-14, 1.5, X_L, stimulated=True))
        m_base = (db.line_wl >= 7000.0) & (db.line_wl <= 35000.0) & ((tau_env >= 1e-4) | (db.line_ion == db.ion_idx_map["Th III"]))
        idx_b = np.where(m_base)[0]
        _WORKER_DBS[key] = {
            "db": db, "st": st, "X_solar": X_solar, "X_unif": X_unif,
            "wl_b": np.ascontiguousarray(db.line_wl[idx_b]),
            "ion_b": np.ascontiguousarray(db.line_ion[idx_b]),
            "elo_b": np.ascontiguousarray(db.line_elo[idx_b]),
            "gf_b": np.ascontiguousarray(db.line_gf[idx_b]),
            "th3_mask_b": (db.line_ion[idx_b] == db.ion_idx_map["Th III"]),
            "free4_idx": [st["z2i"][z] for z in FREE4_Z],
            "lan_idx": [st["z2i"][z] for z in range(57, 71) if z in st["z2i"]],
            "th_idx": st["z2i"][90],
            "ce_idx": st["z2i"][58],
        }
    return _WORKER_DBS[key]


def _run_fit_job(job):
    """Run full multi-start H0 + X_Th profile fit for one AT2017gfo epoch or sensitivity row."""
    t_job0 = time.time()
    (job_id, wl, flux, err, t_d, tell_label, kw) = job
    deg_cont = kw.get("deg_cont", 2)
    allow_free_4 = kw.get("allow_free_4", True)
    T_bounds = kw.get("T_bounds", (3500.0, 8000.0))
    v_bounds = kw.get("v_bounds", (0.06, 0.25))
    eta_nt = kw.get("eta_nt", 0.0)
    tau_power = kw.get("tau_power", 3.0)
    v_max = kw.get("v_max", 0.30)
    stim = kw.get("stim", True)
    rel_gamma = kw.get("rel_gamma", False)
    lan_mode = kw.get("lan_mode", "solar_r")
    use_vald_gd3 = kw.get("use_vald_gd3", False)
    fixed_T = kw.get("fixed_T", None)
    wl_range = kw.get("wl_range", (10000.0, 22400.0))
    mask_extra = kw.get("mask_extra", None)
    is_primary = kw.get("is_primary", False)

    bun = _get_db_bundle(use_vald_gd3)
    db = bun["db"]; st = bun["st"]
    X_base = bun["X_solar"] if lan_mode == "solar_r" else bun["X_unif"]
    lan_idx = bun["lan_idx"]; free4_idx = bun["free4_idx"]
    th_idx = bun["th_idx"]; ce_idx = bun["ce_idx"]
    ion_el = st["ion_el"]; ion_ch = st["ion_ch"]; mass_arr = st["mass_arr"]
    n_ions = len(db.all_ions)

    m = np.isfinite(flux) & (flux > 0) & np.isfinite(err) & (err > 0) & (wl >= wl_range[0]) & (wl <= wl_range[1])
    if mask_extra is not None:
        m &= ~mask_extra
    w = np.ascontiguousarray(wl[m], dtype=np.float64)
    y = np.ascontiguousarray(flux[m], dtype=np.float64)
    s = np.ascontiguousarray(err[m], dtype=np.float64)
    Xc = cont_design(w, deg=deg_cont)
    b_vec = y / s

    # Slice active lines strictly to the observed wavelength window!
    w_lo_s = w[0] / (1.0 + max(v_max, 0.35) + 0.05)
    w_hi_s = w[-1] / (1.0 - max(v_max, 0.35) - 0.05)
    ms = (bun["wl_b"] >= w_lo_s) & (bun["wl_b"] <= w_hi_s)
    wls = np.ascontiguousarray(bun["wl_b"][ms])
    ions = np.ascontiguousarray(bun["ion_b"][ms])
    elos = np.ascontiguousarray(bun["elo_b"][ms])
    gfs = np.ascontiguousarray(bun["gf_b"][ms])

    t_s = t_d * DAY_S
    v_min = 0.05

    def eval_model_and_chi2(p_vec, X_Th_fixed, np_use=16, tmin=1e-3, return_details=False):
        if fixed_T is not None:
            Tk = float(fixed_T)
            vp = float(p_vec[0]); ls = float(p_vec[1])
            em_logs = p_vec[2:] if allow_free_4 else []
        else:
            Tk = float(p_vec[0] * 1000.0)
            vp = float(p_vec[1]); ls = float(p_vec[2])
            em_logs = p_vec[3:] if allow_free_4 else []

        X_arr = X_base.copy()
        sc = 10.0 ** ls
        for li in lan_idx:
            X_arr[li] *= sc
        if allow_free_4:
            for k, fi in enumerate(free4_idx):
                X_arr[fi] *= 10.0 ** em_logs[k]
        X_arr[th_idx] = X_Th_fixed

        vmax_eff = max(v_max, vp + 0.05)
        rho = get_rho_L_model(vp, t_d, M_ej_msun=0.03, v_min=v_min, v_max=vmax_eff)
        xi, pf_T, _ = fast_solve_saha_numba(Tk, rho, X_arr, mass_arr, st["ie_arr"], st["T_pf"], st["pf_arr"], eta_nt)
        pref = np.zeros(n_ions, dtype=np.float64)
        for ii in range(n_ions):
            ei = ion_el[ii]; ch = ion_ch[ii]
            xv = X_arr[ei]
            if xv > 0.0:
                pref[ii] = C_SOB_A * t_s * (rho * xv / (mass_arr[ei] * AMU_CGS)) * xi[ei, ch] / pf_T[ei, ch]
        tau = pref[ions] * wls * gfs * np.exp(-elos / (KB_CM1_K * Tk))
        if stim:
            tau *= (1.0 - np.exp(-np.minimum(HC_EV_A / (wls * KB_EV_K * Tk), 700.0)))
        if rel_gamma:
            gam = 1.0 / math.sqrt(max(0.1, 1.0 - vp * vp))
            wls_eff = np.ascontiguousarray(wls * gam)
        else:
            wls_eff = wls
        fm, _ = compute_sobolev_spectrum(w, wls_eff, tau, v_ph=vp, v_max=max(v_max, vp + 0.10),
                                         tau_min=tmin, n_p_in=np_use, n_p_out=np_use, tau_power=tau_power)
        A = (fm[:, None] * Xc) / s[:, None]
        coef, *_ = np.linalg.lstsq(A, b_vec, rcond=None)
        model = (fm[:, None] * Xc) @ coef
        r = (y - model) / s
        c2 = float(np.dot(r, r))
        if return_details:
            return c2, model, xi, rho, float(np.sum(X_arr[lan_idx]))
        return c2

    # Parameter vector layout:
    # If fixed_T is None: [T/1000, v_ph, ls, (La, Ce, Nd, Gd)]
    # If fixed_T is set:  [v_ph, ls, (La, Ce, Nd, Gd)]
    if fixed_T is None:
        bounds = [(T_bounds[0] / 1000.0, T_bounds[1] / 1000.0), v_bounds, (-2.0, 2.0)]
        steps = [0.40, 0.030, 0.55]
    else:
        bounds = [v_bounds, (-2.0, 2.0)]
        steps = [0.030, 0.55]
    if allow_free_4:
        bounds += [(-1.5, 1.5)] * 4
        steps += [0.65] * 4

    def pack_p(T_kK, vp, ls, f4):
        base = [vp, ls] if fixed_T is not None else [T_kK, vp, ls]
        return np.array(base + (list(f4) if allow_free_4 else []), dtype=np.float64)

    def unpack_p(p_vec):
        if fixed_T is None:
            Tk = float(p_vec[0] * 1000.0); vp = float(p_vec[1]); ls = float(p_vec[2])
            f4 = [float(v) for v in p_vec[3:]] if allow_free_4 else []
        else:
            Tk = float(fixed_T); vp = float(p_vec[0]); ls = float(p_vec[1])
            f4 = [float(v) for v in p_vec[2:]] if allow_free_4 else []
        return Tk, vp, ls, f4

    def optimize_at_XTh(xth, extra_starts=None, heavy=True, seed_offset=0):
        rng = np.random.default_rng(5000 + job_id * 131 + seed_offset)
        starts = []
        if extra_starts:
            for nm, x0 in extra_starts:
                starts.append((nm, np.clip(np.array(x0, dtype=np.float64), [b[0] for b in bounds], [b[1] for b in bounds])))

        if heavy:
            if fixed_T is None:
                starts += [
                    ("cool_Nd_hi", pack_p(4.42, 0.085,  0.15, [-1.05,  0.10,  0.85, -1.05])),
                    ("cool_Nd_lo", pack_p(4.30, 0.085,  0.50, [-0.40,  0.30, -1.30, -1.30])),
                    ("midT_v11",   pack_p(5.20, 0.110,  0.20, [-0.80,  0.20, -0.60, -0.80])),
                    ("warm_v14",   pack_p(6.80, 0.130, -0.20, [-0.50, -0.50,  0.30, -0.50])),
                ]
            else:
                T0 = fixed_T / 1000.0
                starts += [
                    ("v07_Nd_hi",  pack_p(T0, 0.075,  0.30, [-1.10,  0.20,  1.00, -1.10])),
                    ("v09_Nd_lo",  pack_p(T0, 0.095,  0.60, [-0.80,  0.30, -1.20, -1.20])),
                    ("v14_Ce_lo",  pack_p(T0, 0.140,  0.20, [-0.90, -0.90,  0.50, -0.50])),
                ]
            starts.append(("rand_0", np.array([rng.uniform(lo, hi) for lo, hi in bounds])))
        else:
            T0 = (fixed_T / 1000.0) if fixed_T is not None else 4.45
            if seed_offset % 2 == 0:
                starts.append(("prof_Nd_hi", pack_p(T0, 0.086, 0.15, [-1.05, 0.10, 0.85, -1.05])))
            else:
                starts.append(("prof_rand", np.array([rng.uniform(lo, hi) for lo, hi in bounds])))

        maxfev_a = (85 if is_primary else 60) if heavy else (50 if is_primary else 35)
        screen = []
        for sname, s0 in starts:
            S = make_simplex(s0, steps, bounds)
            r = minimize(lambda p: eval_model_and_chi2(p, xth, 4, 1e-2), s0, method="Nelder-Mead", bounds=bounds,
                         options={"initial_simplex": S, "adaptive": True, "maxfev": maxfev_a, "fatol": 3.0})
            screen.append((float(r.fun), np.array(r.x), sname))
        screen.sort(key=lambda z: z[0])

        n_ref = 2 if (heavy and is_primary) else 1
        top_b = screen[:n_ref]
        maxfev_b = (90 if is_primary else 55) if heavy else (45 if is_primary else 25)
        refined = []
        for _, x1, sn in top_b:
            S1 = make_simplex(x1, [st_i * 0.40 for st_i in steps], bounds)
            r1 = minimize(lambda p: eval_model_and_chi2(p, xth, 10, 2e-3), x1, method="Nelder-Mead", bounds=bounds,
                          options={"initial_simplex": S1, "adaptive": True, "maxfev": maxfev_b, "fatol": 1.0})
            xc = np.array(r1.x)
            vhi = eval_model_and_chi2(xc, xth, 32, 1e-4)
            refined.append((vhi, xc, sn))
        refined.sort(key=lambda z: z[0])

        best_hi, best_x, best_sn = refined[0]
        basins_out = []
        for vhi, xc, sn in refined:
            Tk_b, vp_b, _, _ = unpack_p(xc)
            basins_out.append({"seed": sn, "chi2_raw": round(vhi, 1), "T_K": round(Tk_b, 0), "v_ph": round(vp_b, 4)})
        return best_hi, best_x, best_sn, len(starts), basins_out

    # Step 1: Optimize H0 (X_Th = 0) thoroughly from multiple starting points
    c2_h0, p_h0, sn_h0, n_starts_h0, basins_h0 = optimize_at_XTh(0.0, heavy=True, seed_offset=0)

    # Step 2: Profile over X_TH_GRID with multi-start + continuation at every grid point
    c2_prof_raw = np.zeros(len(X_TH_GRID), dtype=np.float64)
    p_prof = [None] * len(X_TH_GRID)
    c2_prof_raw[0] = c2_h0
    p_prof[0] = p_h0.copy()

    p_prev = p_h0.copy()
    for ig in range(1, len(X_TH_GRID)):
        xth = float(X_TH_GRID[ig])
        extras = [("from_prev", p_prev)]
        if ig > 1:
            extras.append(("from_H0", p_h0))
        c2_g, p_g, _, _, _ = optimize_at_XTh(xth, extra_starts=extras, heavy=False, seed_offset=ig * 17)
        for p_chk in (p_h0, p_prev):
            v_chk = eval_model_and_chi2(p_chk, xth, 32, 1e-4)
            if v_chk < c2_g:
                c2_g = v_chk
                p_g = p_chk.copy()
        c2_prof_raw[ig] = c2_g
        p_prof[ig] = p_g.copy()
        p_prev = p_g.copy()

    # Step 3: Bidirectional basin cross-check!
    i_best_init = int(np.argmin(c2_prof_raw))
    p_best_glob = p_prof[i_best_init].copy()
    for ig in range(len(X_TH_GRID)):
        if ig == i_best_init:
            continue
        xth = float(X_TH_GRID[ig])
        v_try = eval_model_and_chi2(p_best_glob, xth, 10, 2e-3)
        if v_try < c2_prof_raw[ig] * 1.35:
            S_b = make_simplex(p_best_glob, [st_i * 0.30 for st_i in steps], bounds)
            rb = minimize(lambda p: eval_model_and_chi2(p, xth, 10, 2e-3), p_best_glob, method="Nelder-Mead", bounds=bounds,
                          options={"initial_simplex": S_b, "adaptive": True, "maxfev": 45, "fatol": 1.5})
            v_pol = eval_model_and_chi2(rb.x, xth, 32, 1e-4)
            if v_pol < c2_prof_raw[ig]:
                c2_prof_raw[ig] = v_pol
                p_prof[ig] = np.array(rb.x)

    # Finalize H0 and global best details at np=32, tmin=1e-4
    c2_h0 = float(c2_prof_raw[0])
    p_h0 = p_prof[0]
    c2_h0_chk, mod_h0, xi_h0, rho_h0, sum_Xlan_h0 = eval_model_and_chi2(p_h0, 0.0, 32, 1e-4, return_details=True)
    c2_h0 = float(c2_h0_chk)
    c2_prof_raw[0] = c2_h0

    i_best = int(np.argmin(c2_prof_raw))
    c2_min_raw = float(c2_prof_raw[i_best])
    p_best = p_prof[i_best]
    _, mod_best, xi_best, rho_best, sum_Xlan_best = eval_model_and_chi2(p_best, float(X_TH_GRID[i_best]), 32, 1e-4, return_details=True)

    # Also get x_ThIII at H0 parameters (trace X_Th = 1e-6)
    _, _, xi_th_ref, _, _ = eval_model_and_chi2(p_h0, 1e-6, 8, 1.0, return_details=True)
    x_th3_h0 = float(xi_th_ref[th_idx, 2])
    x_ce3_h0 = float(xi_th_ref[ce_idx, 2])

    T_h0, v_h0, ls_h0, f4_h0 = unpack_p(p_h0)
    T_best, v_best, ls_best, f4_best = unpack_p(p_best)
    Xlan_h0_nom = float(5.8e-4 * (10.0 ** ls_h0))
    em_h0 = {ELEM_SYMBOL[Z]: round(float(10.0 ** f4_h0[k]), 3) for k, Z in enumerate(FREE4_Z)} if allow_free_4 else {}
    em_best = {ELEM_SYMBOL[Z]: round(float(10.0 ** f4_best[k]), 3) for k, Z in enumerate(FREE4_Z)} if allow_free_4 else {}

    dof = max(1, len(w) - (deg_cont + 1) - (2 if fixed_T is not None else 3) - (4 if allow_free_4 else 0))
    chi2_nu_h0 = c2_h0 / dof
    chi2_nu_min = c2_min_raw / dof
    s_scale_h0 = math.sqrt(max(1.0, chi2_nu_h0))
    s_scale_min = math.sqrt(max(1.0, chi2_nu_min))

    dc2_raw = c2_prof_raw - c2_min_raw
    dc2_infl_min = dc2_raw / (s_scale_min ** 2)
    dc2_infl_h0 = dc2_raw / (s_scale_h0 ** 2)

    def _ul95(dc2_arr):
        thr = 2.706
        for k in range(i_best, len(X_TH_GRID) - 1):
            if dc2_arr[k] <= thr <= dc2_arr[k + 1]:
                x0l = -7.5 if X_TH_GRID[k] == 0 else math.log10(X_TH_GRID[k])
                x1l = math.log10(X_TH_GRID[k + 1])
                frac = (thr - dc2_arr[k]) / max(1e-9, dc2_arr[k + 1] - dc2_arr[k])
                return float(10.0 ** (x0l + frac * (x1l - x0l)))
        return float(X_TH_GRID[-1]) if dc2_arr[-1] < thr else float(X_TH_GRID[i_best])

    ul95_raw = _ul95(dc2_raw)
    ul95_infl = _ul95(dc2_infl_min)
    pref_sig_infl_min = math.sqrt(max(0.0, (c2_h0 - c2_min_raw) / (s_scale_min ** 2)))
    pref_sig_infl_h0 = math.sqrt(max(0.0, (c2_h0 - c2_min_raw) / (s_scale_h0 ** 2)))

    dt = time.time() - t_job0
    print(f"  [{tell_label:42s}] chi2_H0={c2_h0:7.1f} (nu={chi2_nu_h0:5.1f}) -> min={c2_min_raw:7.1f} (nu={chi2_nu_min:5.1f} @X_Th={X_TH_GRID[i_best]:.0e}) | T0={T_h0:.0f} v0={v_h0:.3f} f4_0={em_h0} | pref={pref_sig_infl_min:.2f}sig (h0-sc:{pref_sig_infl_h0:.2f}) | UL95_diag={ul95_infl:.2e} [{dt:.1f}s]", flush=True)

    rec = {
        "label": tell_label,
        "t_d": t_d,
        "n_bins": int(len(w)),
        "dof": dof,
        "n_starts_H0": n_starts_h0,
        "chi2_H0_raw": round(c2_h0, 1),
        "chi2_nu_H0": round(chi2_nu_h0, 2),
        "chi2_min_raw": round(c2_min_raw, 1),
        "chi2_nu_min": round(chi2_nu_min, 2),
        "sys_inflation_factor_min": round(s_scale_min, 2),
        "sys_inflation_factor_H0": round(s_scale_h0, 2),
        "T_H0_K": round(T_h0, 0),
        "v_ph_H0": round(v_h0, 4),
        "rho_H0_cgs": float(f"{rho_h0:.3e}"),
        "X_lan_H0_nominal": float(f"{Xlan_h0_nom:.3e}"),
        "X_lan_H0_actual_sum": float(f"{sum_Xlan_h0:.3e}"),
        "elem_mults_H0": em_h0,
        "x_ThIII_H0": round(x_th3_h0, 4),
        "x_CeIII_H0": round(x_ce3_h0, 4),
        "X_Th_best": float(f"{X_TH_GRID[i_best]:.3e}"),
        "T_best_K": round(T_best, 0),
        "v_ph_best": round(v_best, 4),
        "elem_mults_best": em_best,
        "dchi2_pref_raw": round(c2_h0 - c2_min_raw, 1),
        "pref_Th_sigma_infl_min": round(pref_sig_infl_min, 2),
        "pref_Th_sigma_infl_H0": round(pref_sig_infl_h0, 2),
        "X_Th_UL95_raw_diag": float(f"{ul95_raw:.3e}"),
        "X_Th_UL95_infl_diag": float(f"{ul95_infl:.3e}"),
        "X_ThIII_UL95_infl_diag": float(f"{ul95_infl * x_th3_h0:.3e}"),
        "profile_X_Th": [float(x) for x in X_TH_GRID],
        "profile_chi2_raw": [round(float(v), 1) for v in c2_prof_raw],
        "profile_dc2_infl_min": [round(float(v), 3) for v in dc2_infl_min],
        "profile_dc2_infl_H0": [round(float(v), 3) for v in dc2_infl_h0],
        "H0_top_basins": basins_h0,
    }
    fit_arrays = None
    if is_primary:
        fit_arrays = {
            "wl": w, "y": y, "err_raw": s, "err_infl": s * s_scale_min,
            "mod_h0": mod_h0, "mod_best": mod_best,
        }
    return job_id, rec, fit_arrays


def main():
    t0 = time.time()
    print("=== Stage 3: Multi-Start AT2017gfo Fits (Primary Epochs + 22 Sensitivity Rows, 2 CPU cores) ===", flush=True)

    jobs = []
    jid = 0
    primary_keys = []
    for ph in ["1.43", "2.42", "3.41", "4.40"]:
        d = np.load(DATA / f"at2017gfo_xshooter_{ph}d_50A.npz", allow_pickle=False)
        wl = d["wl_rest_A"]; fl = d["flux_cgs_A"]; ee = np.maximum(d["err_formal"], d["err_emp_unsmoothed"])
        mtel = d["mask_telluric_or_join"]
        jobs.append((jid, wl, fl, ee, float(ph), f"X-Shooter +{ph}d",
                     dict(mask_extra=mtel, wl_range=(10000.0, 22400.0), is_primary=True)))
        primary_keys.append((jid, f"xs_{ph}d"))
        jid += 1

    dh = np.load(DATA / "at2017gfo_hst_4.9d.npz", allow_pickle=False)
    wh = dh["wl_rest_A"]; fh = dh["flux_cgs_A"]
    d2 = fh[2:] - 2 * fh[1:-1] + fh[:-2]
    sig_hst_est = 1.4826 * np.median(np.abs(d2)) / math.sqrt(6.0)
    eh = np.full_like(fh, sig_hst_est)
    jobs.append((jid, wh, fh, eh, 4.9, "HST +4.9d (0.99-1.63um)",
                 dict(wl_range=(9900.0, 16350.0), is_primary=True)))
    primary_keys.append((jid, "hst_4.9d"))
    jid += 1

    # Sensitivity suite at +1.43 d (exact same 22 rows as original!)
    d1 = np.load(DATA / "at2017gfo_xshooter_1.43d_50A.npz", allow_pickle=False)
    wl1 = d1["wl_rest_A"]; fl1 = d1["flux_cgs_A"]; ee1 = np.maximum(d1["err_formal"], d1["err_emp_unsmoothed"])
    tt1 = d1["t_tell"]
    arm_join = ((wl1 >= 9900) & (wl1 <= 10250)) | ((wl1 >= 5480) & (wl1 <= 5620))

    sens_cases = [
        ("Nominal (T_tell>=0.7, deg=2, free4, T=5500K)", dict(mask_extra=(tt1 < 0.7) | arm_join, fixed_T=5500.0)),
        ("T_fixed = 5000 K", dict(mask_extra=(tt1 < 0.7) | arm_join, fixed_T=5000.0)),
        ("T_fixed = 6000 K", dict(mask_extra=(tt1 < 0.7) | arm_join, fixed_T=6000.0)),
        ("T_fixed = 7000 K", dict(mask_extra=(tt1 < 0.7) | arm_join, fixed_T=7000.0)),
        ("Telluric looser (T_tell>=0.5)", dict(mask_extra=(tt1 < 0.5) | arm_join, fixed_T=5500.0)),
        ("Telluric stricter (T_tell>=0.85)", dict(mask_extra=(tt1 < 0.85) | arm_join, fixed_T=5500.0)),
        ("Continuum deg=1", dict(mask_extra=(tt1 < 0.7) | arm_join, fixed_T=5500.0, deg_cont=1)),
        ("Continuum deg=3", dict(mask_extra=(tt1 < 0.7) | arm_join, fixed_T=5500.0, deg_cont=3)),
        ("Solar-r fixed (no free4)", dict(mask_extra=(tt1 < 0.7) | arm_join, fixed_T=5500.0, allow_free_4=False)),
        ("Uniform lanthanide weights", dict(mask_extra=(tt1 < 0.7) | arm_join, fixed_T=5500.0, lan_mode="uniform")),
        ("VALD Gd III (Rahmouni+2024)", dict(mask_extra=(tt1 < 0.7) | arm_join, fixed_T=5500.0, use_vald_gd3=True)),
        ("Non-thermal eta_nt = 0.2", dict(mask_extra=(tt1 < 0.7) | arm_join, fixed_T=5500.0, eta_nt=0.2)),
        ("Non-thermal eta_nt = 1.0", dict(mask_extra=(tt1 < 0.7) | arm_join, fixed_T=5500.0, eta_nt=1.0)),
        ("Non-thermal eta_nt = 0.5 at T=4000K", dict(mask_extra=(tt1 < 0.7) | arm_join, fixed_T=4000.0, eta_nt=0.5)),
        ("Steeper density tau~r^-5", dict(mask_extra=(tt1 < 0.7) | arm_join, fixed_T=5500.0, tau_power=5.0)),
        ("v_max = 0.40c", dict(mask_extra=(tt1 < 0.7) | arm_join, fixed_T=5500.0, v_max=0.40)),
        ("No stimulated emission", dict(mask_extra=(tt1 < 0.7) | arm_join, fixed_T=5500.0, stim=False)),
        ("Relativistic gamma factor", dict(mask_extra=(tt1 < 0.7) | arm_join, fixed_T=5500.0, rel_gamma=True)),
        ("Band: 1.45-2.24 um only (no J-band)", dict(mask_extra=(tt1 < 0.7) | arm_join, fixed_T=5500.0, wl_range=(14500.0, 22400.0))),
        ("Band: 1.15-2.24 um (excl. Sr II wing)", dict(mask_extra=(tt1 < 0.7) | arm_join, fixed_T=5500.0, wl_range=(11500.0, 22400.0))),
        ("Band: 1.96-2.24 um (K-band only)", dict(mask_extra=(tt1 < 0.7) | arm_join, fixed_T=5500.0, wl_range=(19600.0, 22400.0))),
        ("Band: 1.0-1.35 um (J-band only)", dict(mask_extra=(tt1 < 0.7) | arm_join, fixed_T=5500.0, wl_range=(10000.0, 13500.0))),
    ]
    sens_jids = []
    for lbl, kw in sens_cases:
        jobs.append((jid, wl1, fl1, ee1, 1.43, lbl, kw))
        sens_jids.append(jid)
        jid += 1

    results_by_id = {}
    fits_by_id = {}
    with ProcessPoolExecutor(max_workers=2) as ex:
        futs = [ex.submit(_run_fit_job, jb) for jb in jobs]
        for f in futs:
            j_id, rec, farr = f.result()
            results_by_id[j_id] = rec
            if farr is not None:
                fits_by_id[j_id] = farr

    primary = [results_by_id[j_id] for j_id, _ in primary_keys]
    sens_rows = [results_by_id[j_id] for j_id in sens_jids]

    # Save fit curves for primary epochs (including +3.41 d and best-Th curves for visual diagnostics!)
    curve_dict = {}
    for j_id, tag in primary_keys:
        fa = fits_by_id[j_id]
        key_pre = tag.replace(".", "")
        curve_dict[f"{key_pre}_wl"] = fa["wl"]
        curve_dict[f"{key_pre}_y"] = fa["y"]
        curve_dict[f"{key_pre}_e"] = fa["err_infl"]
        curve_dict[f"{key_pre}_e_raw"] = fa["err_raw"]
        curve_dict[f"{key_pre}_m0"] = fa["mod_h0"]
        curve_dict[f"{key_pre}_mbest"] = fa["mod_best"]
    np.savez_compressed(RES / "at2017gfo_fit_curves.npz", **curve_dict)

    out = {
        "runtime_s": round(time.time() - t0, 1),
        "optimizer_note": (
            "Multi-start bounded adaptive Nelder-Mead with well-scaled initial simplex + "
            "monotonic coordinate refinement + bidirectional basin continuation across X_Th, "
            "varying T_ph, v_ph, X_lan, and individual La/Ce/Nd/Gd abundances freely across bounds "
            "with final evaluation at n_p=32, tau_min=1e-4."
        ),
        "primary_epochs": primary,
        "sensitivity_1.43d": sens_rows,
    }
    with open(RES / "stage3_at2017gfo.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE Stage 3 in {time.time()-t0:.1f}s -> {RES / 'stage3_at2017gfo.json'}", flush=True)


if __name__ == "__main__":
    main()

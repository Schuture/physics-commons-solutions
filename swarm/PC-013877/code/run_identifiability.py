"""Stage 2: Formal Identifiability, Confusion Matrix, Multi-Start Adversarial GLRT,
Multi-Zone Radial Transfer Check, Non-Thermal Ionization Shift, and
3x log(gf) Monte Carlo Uncertainty Propagation.

Tests whether Th III (plus Ac III and Ra II controls) is uniquely identifiable
against ALL 27 GSI March 2026 calibrated lanthanide ions (La-Yb II-III, minus Pm III)
+ GSI non-xmatch background + Deprince+2025 uncalibrated actinide (Z=91-103) opacity.

Revision note: All null-hypothesis (H0) minimizations (both 3D solar-ratio and
12D free-8-element + non-thermal ionization) use exact Numba-compiled Saha-Boltzmann
evaluation and multi-start bounded adaptive Nelder-Mead + monotonic coordinate
refinement from 7 diverse starting points (for 12D; 4 diverse starts for 3D) covering cool low-v, cool high-v,
mid-T/non-thermal, and randomized basins, followed by high-accuracy (n_p=32,
tau_min=1e-4) polishing.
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
    AtomicDatabase, ATOMIC_MASS, ELEM_SYMBOL, SYM_TO_Z,
    get_domoto_L_abundances, get_lanthanide_fractions,
    compute_sobolev_spectrum, _sobolev_multizone_flux_numba,
    fast_solve_saha_numba, build_fast_saha_tables,
    planck_lambda, DAY_S, MSUN_CGS, C_CGS, KB_CM1_K, HC_EV_A, KB_EV_K, AMU_CGS, C_SOB_A,
)

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
RES.mkdir(parents=True, exist_ok=True)

FREE_ELEMS = [57, 58, 59, 60, 62, 64, 66, 70]  # La, Ce, Pr, Nd, Sm, Gd, Dy, Yb


def continuum_poly_design(wl_A, deg=2):
    """Low-order polynomial basis in centered ln(lambda) to marginalize pseudo-continuum."""
    x = np.log(wl_A)
    xc = 2.0 * (x - x.min()) / (x.max() - x.min()) - 1.0
    return np.column_stack([xc ** k for k in range(deg + 1)])


def project_out_continuum(y, wl_A, deg=2, weights=None):
    """Fit and subtract smooth continuum (for linear template cosine similarity)."""
    X = continuum_poly_design(wl_A, deg=deg)
    if weights is None:
        coef, *_ = np.linalg.lstsq(X, y, rcond=None)
    else:
        w = np.sqrt(weights)
        coef, *_ = np.linalg.lstsq(X * w[:, None], y * w, rcond=None)
    return y - X @ coef


def cos_sim(a, b):
    na = np.linalg.norm(a)
    nb = np.linalg.norm(b)
    if na < 1e-12 or nb < 1e-12:
        return 0.0
    return float(np.dot(a, b) / (na * nb))


def make_simplex(x0, steps, bounds):
    """Construct an explicit, well-scaled initial simplex respecting parameter bounds."""
    x0 = np.clip(np.array(x0, dtype=np.float64), [b[0] for b in bounds], [b[1] for b in bounds])
    d = len(x0)
    S = np.tile(x0, (d + 1, 1))
    for i in range(d):
        lo, hi = bounds[i]
        st = steps[i]
        if x0[i] + st <= hi:
            S[i + 1, i] = x0[i] + st
        elif x0[i] - st >= lo:
            S[i + 1, i] = x0[i] - st
        else:
            S[i + 1, i] = hi if abs(hi - x0[i]) > abs(lo - x0[i]) else lo
    return S


def coord_probe(func, x_best, f_best, bounds, steps):
    """Strictly monotonic coordinate probe pass around x_best."""
    x_best = np.array(x_best, dtype=np.float64)
    for i in range(len(x_best)):
        lo, hi = bounds[i]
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


# Worker cache for multiprocessing (2 cores)
_WORKER_CTX = None


def _get_worker_ctx():
    global _WORKER_CTX
    if _WORKER_CTX is None:
        db = AtomicDatabase()
        X_L = get_domoto_L_abundances()
        X_L[58] = 4.2e-5
        st = build_fast_saha_tables(db, X_L.keys())
        X_base = np.array([X_L[int(z)] for z in st["tracked_zs"]], dtype=np.float64)
        tau_env = np.zeros(len(db.line_wl))
        for T_e in [3800, 4500, 5500, 7000]:
            tau_env = np.maximum(tau_env, db.compute_line_tau(T_e, 1e-14, 1.5, X_L, stimulated=True))
        m_keep = (db.line_wl >= 7000.0) & (db.line_wl <= 65000.0) & ((tau_env >= 1e-4) | (db.line_ion == db.ion_idx_map["Th III"]))
        idx_base = np.where(m_keep)[0]
        _WORKER_CTX = {
            "db": db, "X_L": X_L, "st": st, "X_base": X_base,
            "wl_b": np.ascontiguousarray(db.line_wl[idx_base]),
            "ion_b": np.ascontiguousarray(db.line_ion[idx_base]),
            "elo_b": np.ascontiguousarray(db.line_elo[idx_base]),
            "gf_b": np.ascontiguousarray(db.line_gf[idx_base]),
            "free8_idx": [st["z2i"][z] for z in FREE_ELEMS],
            "lan_idx": [st["z2i"][z] for z in range(57, 71) if z in st["z2i"]],
            "th_idx": st["z2i"][90],
            "th3_i": db.ion_idx_map["Th III"],
        }
    return _WORKER_CTX


def _fast_synth_window(ctx, wl_w, wls, ions, elos, gfs, Tk, vp, xls, em_vals, X_Th, ent=0.0, np_use=16, tmin=1e-3, v_max=0.30):
    st = ctx["st"]
    X_arr = ctx["X_base"].copy()
    for li in ctx["lan_idx"]:
        X_arr[li] *= xls
    if em_vals is not None:
        for k, fi in enumerate(ctx["free8_idx"]):
            X_arr[fi] *= em_vals[k]
    X_arr[ctx["th_idx"]] = X_Th
    xi, pf_T, _ = fast_solve_saha_numba(Tk, 1e-14, X_arr, st["mass_arr"], st["ie_arr"], st["T_pf"], st["pf_arr"], ent)
    t_s = 1.5 * DAY_S
    n_ions = len(ctx["db"].all_ions)
    pref = np.zeros(n_ions, dtype=np.float64)
    ion_el = st["ion_el"]; ion_ch = st["ion_ch"]; mass_arr = st["mass_arr"]
    th3_i = ctx["th3_i"]
    for ii in range(n_ions):
        if X_Th == 0.0 and ii == th3_i:
            continue
        ei = ion_el[ii]; ch = ion_ch[ii]
        xv = X_arr[ei]
        if xv > 0.0:
            pref[ii] = C_SOB_A * t_s * (1e-14 * xv / (mass_arr[ei] * AMU_CGS)) * xi[ei, ch] / pf_T[ei, ch]
    tau = pref[ions] * wls * gfs * np.exp(-elos / (KB_CM1_K * Tk))
    tau *= (1.0 - np.exp(-np.minimum(HC_EV_A / (wls * KB_EV_K * Tk), 700.0)))
    fm, _ = compute_sobolev_spectrum(wl_w, wls, tau, v_ph=vp, v_max=max(v_max, vp + 0.10),
                                     tau_min=tmin, n_p_in=np_use, n_p_out=np_use)
    return fm


def _run_glrt_job(job):
    """Multi-start global null minimization for one (injection, window) GLRT case."""
    job_idx, T_tr, X_lan_sc, X_Th_tr, snr_bin, wn, wl_w, y_w = job
    t0 = time.time()
    ctx = _get_worker_ctx()
    wl_w = np.ascontiguousarray(wl_w, dtype=np.float64)
    y_w = np.ascontiguousarray(y_w, dtype=np.float64)
    sig_w = np.maximum(1e-6, (1.0 / snr_bin) * y_w)
    X_c = continuum_poly_design(wl_w, deg=2)
    b_vec = y_w / sig_w

    ms = (ctx["wl_b"] >= wl_w[0] / 1.40) & (ctx["wl_b"] <= wl_w[-1] / 0.60)
    wls = np.ascontiguousarray(ctx["wl_b"][ms])
    ions = np.ascontiguousarray(ctx["ion_b"][ms])
    elos = np.ascontiguousarray(ctx["elo_b"][ms])
    gfs = np.ascontiguousarray(ctx["gf_b"][ms])

    def chi2_of(fm, X_c_use=X_c, sig_use=sig_w, b_use=b_vec):
        A = (fm[:, None] * X_c_use) / sig_use[:, None]
        coef, *_ = np.linalg.lstsq(A, b_use, rcond=None)
        res = b_use - A @ coef
        return float(np.dot(res, res))

    # Subsampled wavelength grid for fast Stage-A screening on wide JWST windows
    if len(wl_w) > 220:
        wl_sub = np.ascontiguousarray(wl_w[::2])
        sig_sub = sig_w[::2]
        b_sub = b_vec[::2]
        Xc_sub = X_c[::2]
        sub_scale = len(wl_w) / float(len(wl_sub))
    else:
        wl_sub, sig_sub, b_sub, Xc_sub, sub_scale = wl_w, sig_w, b_vec, X_c, 1.0

    # --- A. 3D Solar-ratio float (multi-start) ---
    bounds_3d = [(3.5, 8.5), (0.06, 0.25), (-2.0, 2.0)]
    steps_3d = [0.4, 0.025, 0.4]

    def obj_3d(p, np_use=10, tmin=2e-3, use_sub=False):
        if use_sub:
            fm = _fast_synth_window(ctx, wl_sub, wls, ions, elos, gfs,
                                    p[0] * 1000.0, p[1], 10.0 ** p[2], None, 0.0, 0.0, np_use, tmin)
            return sub_scale * chi2_of(fm, Xc_sub, sig_sub, b_sub)
        fm = _fast_synth_window(ctx, wl_w, wls, ions, elos, gfs,
                                p[0] * 1000.0, p[1], 10.0 ** p[2], None, 0.0, 0.0, np_use, tmin)
        return chi2_of(fm)

    # Dense 3D grid screen
    grid_cands = []
    ls_tr = math.log10(X_lan_sc)
    for Tg in [3.9, 4.7, 5.8, 7.4]:
        for vg in [0.075, 0.12, 0.19]:
            for ls in [-0.7, 0.0, 0.7]:
                p = np.array([Tg, vg, float(np.clip(ls + ls_tr, -2.0, 2.0))])
                grid_cands.append((obj_3d(p, 4, 1e-2, True), p))
    grid_cands.sort(key=lambda z: z[0])
    starts_3d = [np.array([T_tr / 1000.0, 0.13, float(np.clip(ls_tr, -2.0, 2.0))])]
    for _, p in grid_cands:
        if all(abs(p[0] - q[0]) > 0.5 or abs(p[1] - q[1]) > 0.03 or abs(p[2] - q[2]) > 0.5 for q in starts_3d):
            starts_3d.append(p)
        if len(starts_3d) >= 4:
            break

    res_3d = []
    for s0 in starts_3d:
        S = make_simplex(s0, steps_3d, bounds_3d)
        r = minimize(lambda p: obj_3d(p, 8, 3e-3, False), s0, method="Nelder-Mead", bounds=bounds_3d,
                     options={"initial_simplex": S, "adaptive": True, "maxfev": 95, "fatol": 0.3})
        res_3d.append((float(r.fun), np.array(r.x)))
    res_3d.sort(key=lambda z: z[0])

    c2_solar = 1e30
    p_solar = None
    for _, x1 in res_3d[:1]:
        S = make_simplex(x1, [0.15, 0.01, 0.15], bounds_3d)
        r = minimize(lambda p: obj_3d(p, 32, 1e-4, False), x1, method="Nelder-Mead", bounds=bounds_3d,
                     options={"initial_simplex": S, "adaptive": True, "maxfev": 65, "fatol": 0.08})
        v = obj_3d(r.x, 32, 1e-4, False)
        if v < c2_solar:
            c2_solar = v
            p_solar = np.array(r.x)

    # --- B. 12D Free 8-element + non-thermal ionization (multi-start) ---
    bounds_12d = [(3.5, 8.5), (0.06, 0.25), (-2.0, 2.0)] + [(-2.0, 2.0)] * 8 + [(-4.0, 0.7)]
    steps_12d = [0.45, 0.025, 0.5] + [0.7] * 8 + [0.6]

    def obj_12d(p, np_use=10, tmin=2e-3, use_sub=False):
        ent = 0.0 if p[11] <= -3.9 else (10.0 ** p[11])
        em_vals = np.power(10.0, p[3:11])
        if use_sub:
            fm = _fast_synth_window(ctx, wl_sub, wls, ions, elos, gfs,
                                    p[0] * 1000.0, p[1], 10.0 ** p[2], em_vals, 0.0, ent, np_use, tmin)
            return sub_scale * chi2_of(fm, Xc_sub, sig_sub, b_sub)
        fm = _fast_synth_window(ctx, wl_w, wls, ions, elos, gfs,
                                p[0] * 1000.0, p[1], 10.0 ** p[2], em_vals, 0.0, ent, np_use, tmin)
        return chi2_of(fm)

    rng = np.random.default_rng(1000 + job_idx * 37)
    ls0 = float(np.clip(ls_tr, -1.5, 1.5))
    starts_12d = [
        ("solar_warm",    np.array([p_solar[0], p_solar[1], p_solar[2], 0,0,0,0,0,0,0,0, -4.0])),
        ("cool_v06_NdGd", np.array([4.35, 0.065, float(np.clip(ls0+0.35, -2, 2)), 0.0, 0.0, -1.5, 0.9, -1.0, 1.0, 0.5, 1.2, -4.0])),
        ("cool_v10_SmNT", np.array([4.65, 0.105, float(np.clip(ls0+1.0, -2, 2)), -1.5, -0.3, -1.5, -1.5, 1.8, 0.0, -1.5, 1.2, -0.1])),
        ("midT_v10_NT",   np.array([5.50, 0.104, float(np.clip(ls0+0.30, -2, 2)), 0.1, 0.2, -1.2, -1.4, 1.2, 1.2, 0.2, -0.3, 0.2])),
        ("midT_v08_Ce3",  np.array([5.00, 0.085, float(np.clip(ls0+0.20, -2, 2)), -0.5, 0.4, -0.8, -0.5, 0.5, 1.0, 0.5, 0.5, -0.3])),
        ("cool_v20_DyGd", np.array([4.10, 0.200, ls0, -1.0, -1.2, 1.0, -1.2, 0.0, 1.5, 1.7, 0.0, -4.0])),
        ("rand_1",        np.array([rng.uniform(lo, hi) for lo, hi in bounds_12d])),
    ]

    # Stage A: fast screen all 7 starts at np=4, tmin=1e-2 (subsampled on wide windows)
    screen = []
    for sname, s0 in starts_12d:
        S = make_simplex(s0, steps_12d, bounds_12d)
        r = minimize(lambda p: obj_12d(p, 4, 1e-2, True), s0, method="Nelder-Mead", bounds=bounds_12d,
                     options={"initial_simplex": S, "adaptive": True, "maxfev": 220, "fatol": 0.6})
        screen.append((float(r.fun), np.array(r.x), sname))
    screen.sort(key=lambda z: z[0])

    # Keep top 2 distinct basins for full-grid medium-accuracy refinement
    top_basins = []
    for val, x1, sname in screen:
        if all(abs(x1[0] - q[1][0]) > 0.25 or abs(x1[1] - q[1][1]) > 0.015 or np.linalg.norm(x1[2:] - q[1][2:]) > 0.8 for q in top_basins):
            top_basins.append((val, x1, sname))
        if len(top_basins) >= 2:
            break
    if len(top_basins) < 2:
        top_basins = screen[:2]

    # Stage B: refine top 2 at np=10, tmin=2e-3 on FULL wavelength grid
    refined = []
    for _, x1, sname in top_basins:
        S1 = make_simplex(x1, [s * 0.45 for s in steps_12d], bounds_12d)
        r1 = minimize(lambda p: obj_12d(p, 10, 2e-3, False), x1, method="Nelder-Mead", bounds=bounds_12d,
                      options={"initial_simplex": S1, "adaptive": True, "maxfev": 340, "fatol": 0.15})
        fc, xc = coord_probe(lambda p: obj_12d(p, 10, 2e-3, False), r1.x, float(r1.fun), bounds_12d, [s * 0.35 for s in steps_12d])
        vhi = obj_12d(xc, 32, 1e-4, False)
        refined.append((vhi, xc, sname))
    refined.sort(key=lambda z: z[0])

    # Stage C: high-accuracy polish of best at np=32, tmin=1e-4
    c2_free = c2_solar
    p_free = np.array([p_solar[0], p_solar[1], p_solar[2]] + [0.0] * 8 + [-4.0])
    best_seed = "solar_warm"
    basin_summary = []
    for vhi, xb, sname in refined[:1]:
        S3 = make_simplex(xb, [s * 0.18 for s in steps_12d], bounds_12d)
        r3 = minimize(lambda p: obj_12d(p, 32, 1e-4, False), xb, method="Nelder-Mead", bounds=bounds_12d,
                      options={"initial_simplex": S3, "adaptive": True, "maxfev": 140, "fatol": 0.05})
        vf = float(r3.fun) if r3.fun < vhi else vhi
        xf = np.array(r3.x) if r3.fun < vhi else xb
        basin_summary.append({"seed": sname, "sigma": round(math.sqrt(max(0.0, vf)), 2),
                              "dchi2": round(vf, 2), "T_K": round(float(xf[0] * 1000.0), 1),
                              "v_ph": round(float(xf[1]), 4)})
        if vf < c2_free:
            c2_free = vf
            p_free = xf
            best_seed = sname
    if len(refined) >= 2:
        v2, x2, s2 = refined[1]
        basin_summary.append({"seed": s2, "sigma": round(math.sqrt(max(0.0, v2)), 2),
                              "dchi2": round(v2, 2), "T_K": round(float(x2[0] * 1000.0), 1),
                              "v_ph": round(float(x2[1]), 4)})

    out_solar = {
        "T_K": round(float(p_solar[0] * 1000.0), 1),
        "v_ph": round(float(p_solar[1]), 4),
        "log10_Xlan_scale": round(float(p_solar[2]), 4),
    }
    out_free = {
        "T_K": float(p_free[0] * 1000.0),
        "v_ph": float(p_free[1]),
        "log10_Xlan_scale": float(p_free[2]),
        "elem_log10_mults": {ELEM_SYMBOL[Z]: round(float(p_free[3 + k]), 3) for k, Z in enumerate(FREE_ELEMS)},
        "eta_nt": round(float(0.0 if p_free[11] <= -3.9 else 10.0 ** p_free[11]), 4),
        "best_seed": best_seed,
        "n_starts": len(starts_12d),
        "top_basins": basin_summary,
    }
    dt = time.time() - t0
    print(f"  [GLRT T={T_tr:.0f}K xl={X_lan_sc:.2f} Th={X_Th_tr:.0e} | {wn:26s}] solar={math.sqrt(max(0,c2_solar)):5.2f}sig | FREE={math.sqrt(max(0,c2_free)):5.2f}sig (seed={best_seed}, T0={p_free[0]*1000:.0f}, v0={p_free[1]:.3f}, nt={out_free['eta_nt']:.2f}) [{dt:.1f}s]", flush=True)
    return (T_tr, X_lan_sc, X_Th_tr, wn, {
        "dchi2_solar_float": round(c2_solar, 2),
        "sigma_solar_float": round(math.sqrt(max(0.0, c2_solar)), 2),
        "null_solar_params": out_solar,
        "dchi2_free_elems_nt": round(c2_free, 2),
        "sigma_free_elems_nt": round(math.sqrt(max(0.0, c2_free)), 2),
        "null_free_params": out_free,
    })


def _run_fp_job(job):
    """Multi-start null minimization for one false-positive (case, window) check."""
    name, T_c, wn, wl_w, y_w = job
    ctx = _get_worker_ctx()
    wl_w = np.ascontiguousarray(wl_w, dtype=np.float64)
    y_w = np.ascontiguousarray(y_w, dtype=np.float64)
    sig_w = 0.02 * y_w
    X_c = continuum_poly_design(wl_w, deg=2)
    b_vec = y_w / sig_w

    ms = (ctx["wl_b"] >= wl_w[0] / 1.40) & (ctx["wl_b"] <= wl_w[-1] / 0.60)
    wls = np.ascontiguousarray(ctx["wl_b"][ms])
    ions = np.ascontiguousarray(ctx["ion_b"][ms])
    elos = np.ascontiguousarray(ctx["elo_b"][ms])
    gfs = np.ascontiguousarray(ctx["gf_b"][ms])

    def chi2_of(fm):
        A = (fm[:, None] * X_c) / sig_w[:, None]
        coef, *_ = np.linalg.lstsq(A, b_vec, rcond=None)
        res = b_vec - A @ coef
        return float(np.dot(res, res))

    bounds_3d = [(3.5, 8.5), (0.06, 0.25), (-2.0, 2.0)]
    steps_3d = [0.4, 0.025, 0.4]

    def obj_no_th(p, np_use=16, tmin=1e-3):
        fm = _fast_synth_window(ctx, wl_w, wls, ions, elos, gfs,
                                p[0] * 1000.0, p[1], 10.0 ** p[2], None, 0.0, 0.0, np_use, tmin)
        return chi2_of(fm)

    # Multi-start 3D minimization of solar-ratio H0
    grid_cands = []
    for Tg in [3.8, 4.4, 5.2, 6.2, 7.5]:
        for vg in [0.075, 0.115, 0.165, 0.22]:
            for ls in [-0.7, 0.0, 0.7]:
                p = np.array([Tg, vg, ls])
                grid_cands.append((obj_no_th(p, 6, 5e-3), p))
    grid_cands.sort(key=lambda z: z[0])
    starts = [np.array([T_c / 1000.0, 0.13, 0.0])]
    for _, p in grid_cands:
        if all(abs(p[0] - q[0]) > 0.45 or abs(p[1] - q[1]) > 0.03 or abs(p[2] - q[2]) > 0.45 for q in starts):
            starts.append(p)
        if len(starts) >= 4:
            break

    res_list = []
    for s0 in starts:
        S = make_simplex(s0, steps_3d, bounds_3d)
        r = minimize(lambda p: obj_no_th(p, 10, 2e-3), s0, method="Nelder-Mead", bounds=bounds_3d,
                     options={"initial_simplex": S, "adaptive": True, "maxfev": 110, "fatol": 0.3})
        res_list.append((float(r.fun), np.array(r.x)))
    res_list.sort(key=lambda z: z[0])

    c2_no_th = 1e30
    p_no_th = None
    for _, x1 in res_list[:1]:
        S = make_simplex(x1, [0.15, 0.01, 0.15], bounds_3d)
        r = minimize(lambda p: obj_no_th(p, 32, 1e-4), x1, method="Nelder-Mead", bounds=bounds_3d,
                     options={"initial_simplex": S, "adaptive": True, "maxfev": 80, "fatol": 0.1})
        v = obj_no_th(r.x, 32, 1e-4)
        if v < c2_no_th:
            c2_no_th = v
            p_no_th = np.array(r.x)

    # Test H1 (solar lanthanides + Th III) from BOTH (T_c, 0.13, 1.0) and converged p_no_th!
    best_th_c2 = c2_no_th
    best_Xth = 0.0
    for lxt in [-6.0, -5.5, -5.0, -4.7, -4.4, -4.0, -3.7]:
        xth = 10.0 ** lxt
        for (Tk, vp, xls) in [(T_c, 0.13, 1.0), (p_no_th[0] * 1000.0, p_no_th[1], 10.0 ** p_no_th[2])]:
            fm = _fast_synth_window(ctx, wl_w, wls, ions, elos, gfs, Tk, vp, xls, None, xth, 0.0, 32, 1e-4)
            c2_t = chi2_of(fm)
            if c2_t < best_th_c2:
                best_th_c2 = c2_t
                best_Xth = xth
    bounds_4d = [(3.5, 8.5), (0.06, 0.25), (-2.0, 2.0), (-6.5, -3.0)]
    def obj_4d(p, np_use=10, tmin=2e-3):
        fm = _fast_synth_window(ctx, wl_w, wls, ions, elos, gfs,
                                p[0] * 1000.0, p[1], 10.0 ** p[2], None, 10.0 ** p[3], 0.0, np_use, tmin)
        return chi2_of(fm)
    x4_0 = np.array([p_no_th[0], p_no_th[1], p_no_th[2], math.log10(max(1e-6, best_Xth))])
    S4 = make_simplex(x4_0, [0.3, 0.02, 0.3, 0.6], bounds_4d)
    r4 = minimize(lambda p: obj_4d(p, 10, 2e-3), x4_0, method="Nelder-Mead", bounds=bounds_4d,
                  options={"initial_simplex": S4, "adaptive": True, "maxfev": 110, "fatol": 0.3})
    v4 = obj_4d(r4.x, 32, 1e-4)
    if v4 < best_th_c2:
        best_th_c2 = v4
        best_Xth = float(10.0 ** r4.x[3])

    return (name, wn, {
        "dchi2_fake_Th": round(max(0.0, c2_no_th - best_th_c2), 2),
        "fake_sigma": round(math.sqrt(max(0.0, c2_no_th - best_th_c2)), 2),
        "best_fake_X_Th": float(f"{best_Xth:.3e}"),
        "chi2_no_Th": round(c2_no_th, 1),
        "chi2_with_Th": round(best_th_c2, 1),
    })


def main():
    t0 = time.time()
    ctx = _get_worker_ctx()
    db = ctx["db"]; X_L = ctx["X_L"]

    wl_full = np.concatenate([np.arange(10000.0, 25000.0, 50.0), np.arange(25000.0, 50001.0, 100.0)])
    wl_opt = np.arange(3000.0, 12001.0, 25.0)

    W_18 = (wl_full >= 15000.0) & (wl_full <= 22000.0)
    W_JHK = (wl_full >= 10000.0) & (wl_full <= 24500.0)
    W_JHK_NOTEL = W_JHK & ~(((wl_full >= 13400.0) & (wl_full <= 14500.0)) | ((wl_full >= 17900.0) & (wl_full <= 19600.0)))
    W_JWST = (wl_full >= 10000.0) & (wl_full <= 50000.0)
    W_JWST_NO18 = W_JWST & ~((wl_full >= 15000.0) & (wl_full <= 22000.0))

    windows = {
        "1.5-2.2um": W_18,
        "1.0-2.45um_JHK": W_JHK,
        "1.0-2.45um_ground_tellmask": W_JHK_NOTEL,
        "1.0-5.0um_JWST": W_JWST,
        "JWST_excl_1.5-2.2um": W_JWST_NO18,
    }

    def synth_full(T_K, v_ph, X_lan_scale, elem_mults, X_Th, eta_nt=0.0, n_p=48):
        em_arr = np.array([elem_mults.get(Z, 1.0) for Z in FREE_ELEMS], dtype=np.float64)
        # Also support zeroing non-free elements for La+Ce only plot
        st = ctx["st"]
        X_arr = ctx["X_base"].copy()
        for Z in range(57, 71):
            if Z in st["z2i"]:
                X_arr[st["z2i"][Z]] *= X_lan_scale * elem_mults.get(Z, 1.0)
        X_arr[ctx["th_idx"]] = X_Th
        xi, pf_T, _ = fast_solve_saha_numba(T_K, 1e-14, X_arr, st["mass_arr"], st["ie_arr"], st["T_pf"], st["pf_arr"], eta_nt)
        t_s = 1.5 * DAY_S
        pref = np.zeros(len(db.all_ions), dtype=np.float64)
        for ii in range(len(db.all_ions)):
            ei = st["ion_el"][ii]; ch = st["ion_ch"][ii]
            xv = X_arr[ei]
            if xv > 0.0:
                pref[ii] = C_SOB_A * t_s * (1e-14 * xv / (st["mass_arr"][ei] * AMU_CGS)) * xi[ei, ch] / pf_T[ei, ch]
        tau = pref[ctx["ion_b"]] * ctx["wl_b"] * ctx["gf_b"] * np.exp(-ctx["elo_b"] / (KB_CM1_K * T_K))
        tau *= (1.0 - np.exp(-np.minimum(HC_EV_A / (ctx["wl_b"] * KB_EV_K * T_K), 700.0)))
        f, _ = compute_sobolev_spectrum(wl_full, ctx["wl_b"], tau, v_ph=v_ph, v_max=max(0.30, v_ph + 0.10),
                                        tau_min=1e-4, n_p_in=n_p, n_p_out=n_p)
        return f

    # === 1. Single-Ion Confusion Matrix ===
    print("=== 1. Single-Ion Confusion Matrix ===", flush=True)
    tau_ref = db.compute_line_tau(6000.0, 1e-14, 1.5, X_L, stimulated=True)
    m_th3 = db.line_ion == db.ion_idx_map["Th III"]
    f_th_ref, _ = compute_sobolev_spectrum(wl_full, db.line_wl[m_th3], tau_ref[m_th3], v_ph=0.13, v_max=0.30, tau_min=1e-4, n_p_in=32, n_p_out=32)
    y_th_ref = 1.0 - f_th_ref

    T_scan = [4000.0, 4500.0, 5000.0, 6000.0, 7000.0]
    v_scan = [0.08, 0.11, 0.13, 0.16, 0.20, 0.25]
    taus_T = {T: db.compute_line_tau(T, 1e-14, 1.5, X_L, stimulated=True) for T in T_scan}

    conf_rows = []
    for i, lbl in enumerate(db.all_ions):
        if lbl == "Th III":
            continue
        mi = db.line_ion == i
        if not np.any(mi):
            continue
        best = {wn: {"cos": -1.0, "T": 0, "v": 0, "ion_dip": 0.0} for wn in windows}
        for T in T_scan:
            tau_i = taus_T[T][mi]
            if np.max(tau_i) < 0.005:
                continue
            wl_i = db.line_wl[mi]
            for v in v_scan:
                fi, _ = compute_sobolev_spectrum(wl_full, wl_i, tau_i, v_ph=v, v_max=max(0.30, v + 0.12), tau_min=1e-4, n_p_in=24, n_p_out=24)
                yi = 1.0 - fi
                for wn, wm in windows.items():
                    dip_w = float(np.max(np.abs(yi[wm])))
                    if dip_w < 0.002:
                        continue
                    c_val = cos_sim(project_out_continuum(y_th_ref[wm], wl_full[wm], deg=2),
                                    project_out_continuum(yi[wm], wl_full[wm], deg=2))
                    if c_val > best[wn]["cos"]:
                        best[wn] = {"cos": round(c_val, 4), "T": T, "v": v, "ion_dip": round(dip_w, 4)}
        for wn in windows:
            if best[wn]["cos"] <= -0.999 and best[wn]["ion_dip"] == 0.0:
                best[wn]["cos"] = 0.0
        if max(best[wn]["ion_dip"] for wn in windows) >= 0.005 or lbl in ("La III", "Ce III", "Gd III", "Nd II", "Ce II", "Nd III", "Pr III", "Pr II", "Ac III", "Ra II"):
            conf_rows.append({"ion": lbl, "best": best})
    conf_rows.sort(key=lambda r: -r["best"]["1.5-2.2um"]["cos"])

    ctrl_results = {}
    for sp, T_c, wlo, whi in [("Ac III", 5500.0, 3000.0, 5500.0), ("Ra II", 4000.0, 3500.0, 11000.0)]:
        tau_c = db.compute_line_tau(T_c, 1e-14, 1.5, X_L, stimulated=True)
        m_sp = db.line_ion == db.ion_idx_map[sp]
        m_g27 = db.line_ion < 27
        f_sp, _ = compute_sobolev_spectrum(wl_opt, db.line_wl[m_sp], tau_c[m_sp], v_ph=0.13, v_max=0.30, tau_min=1e-5, n_p_in=32, n_p_out=32)
        f_bg, _ = compute_sobolev_spectrum(wl_opt, db.line_wl[m_g27], tau_c[m_g27], v_ph=0.13, v_max=0.30, tau_min=1e-4, n_p_in=32, n_p_out=32)
        f_both, _ = compute_sobolev_spectrum(wl_opt, db.line_wl, np.where(m_g27 | m_sp, tau_c, 0.0), v_ph=0.13, v_max=0.30, tau_min=1e-5, n_p_in=32, n_p_out=32)
        mw = (wl_opt >= wlo) & (wl_opt <= whi)
        ctrl_results[sp] = {
            "T_K": T_c, "window_A": [wlo, whi],
            "isolated_max_dip": round(float(1.0 - f_sp[mw].min()), 5),
            "lan_bg_min_F": round(float(f_bg[mw].min()), 5),
            "lan_bg_med_F": round(float(np.median(f_bg[mw])), 5),
            "max_dF_when_embedded_in_GSI27": round(float(np.max(np.abs(f_both[mw] - f_bg[mw]))), 5),
        }

    # === 2. Multi-Start Adversarial GLRT (parallel across 2 cores!) ===
    print("\n=== 2. Multi-Start Adversarial GLRT (7 starts per case, 2 CPU cores) ===", flush=True)
    injections = [
        (6000.0, 1.0, 1.0e-5, 50.0),
        (6000.0, 1.0, 3.0e-5, 50.0),
        (7000.0, 1.0, 1.0e-5, 50.0),
        (5000.0, 1.0, 1.0e-5, 50.0),
        (6000.0, 0.33, 1.0e-5, 50.0),
        (6000.0, 3.0, 3.0e-5, 50.0),
    ]
    glrt_wns = ["1.5-2.2um", "1.0-2.45um_ground_tellmask", "1.0-5.0um_JWST", "JWST_excl_1.5-2.2um"]
    glrt_jobs = []
    jid = 0
    for (T_tr, X_lan_sc, X_Th_tr, snr_bin) in injections:
        y_true = synth_full(T_tr, 0.13, X_lan_sc, {}, X_Th_tr, n_p=48)
        for wn in glrt_wns:
            wm = windows[wn]
            glrt_jobs.append((jid, T_tr, X_lan_sc, X_Th_tr, snr_bin, wn, wl_full[wm], y_true[wm]))
            jid += 1

    # Also build Section 3 False-Positive jobs so the same 2-worker pool executes both cleanly!
    fp_cases = [
        ("Ce-rich 5x (T=6000K)", 6000.0, {58: 5.0}),
        ("Gd-rich 10x (T=6000K)", 6000.0, {64: 10.0}),
        ("La-rich 5x (T=6000K)", 6000.0, {57: 5.0}),
        ("Nd-rich 10x (T=4200K)", 4200.0, {60: 10.0}),
        ("Ce+Nd-rich 5x (T=4200K)", 4200.0, {58: 5.0, 60: 5.0}),
        ("Pr-rich 10x (T=4500K)", 4500.0, {59: 10.0}),
        ("Dy-rich 30x (T=4000K)", 4000.0, {66: 30.0}),
        ("Dy-rich 10x (T=4500K)", 4500.0, {66: 10.0}),
        ("Pure solar L (T=4000K)", 4000.0, {}),
        ("Pure solar L (T=6000K)", 6000.0, {}),
    ]
    fp_wns = ["1.5-2.2um", "1.0-2.45um_ground_tellmask", "1.0-5.0um_JWST"]
    fp_jobs = []
    for name, T_c, em_c in fp_cases:
        y_fp = synth_full(T_c, 0.13, 1.0, em_c, 0.0, n_p=32)
        for wn in fp_wns:
            wm = windows[wn]
            fp_jobs.append((name, T_c, wn, wl_full[wm], y_fp[wm]))

    glrt_map = {}
    fp_map = {}
    with ProcessPoolExecutor(max_workers=2) as ex:
        f_glrt = [ex.submit(_run_glrt_job, jb) for jb in glrt_jobs]
        f_fp = [ex.submit(_run_fp_job, jb) for jb in fp_jobs]
        for f in f_glrt:
            T_tr, X_lan_sc, X_Th_tr, wn, res_d = f.result()
            glrt_map[(T_tr, X_lan_sc, X_Th_tr, wn)] = res_d
        for f in f_fp:
            name, wn, res_d = f.result()
            fp_map[(name, wn)] = res_d

    glrt_results = []
    for (T_tr, X_lan_sc, X_Th_tr, snr_bin) in injections:
        row = {"T_true_K": T_tr, "X_lan": round(5.8e-4 * X_lan_sc, 6), "X_Th": X_Th_tr, "SNR_per_bin": snr_bin, "windows": {}}
        for wn in glrt_wns:
            row["windows"][wn] = glrt_map[(T_tr, X_lan_sc, X_Th_tr, wn)]
            assert row["windows"][wn]["dchi2_free_elems_nt"] <= row["windows"][wn]["dchi2_solar_float"] + 1e-6
        glrt_results.append(row)

    print("\n=== 3. Multi-Start False-Positive Tests ===", flush=True)
    fp_results = []
    for name, T_c, _ in fp_cases:
        rec = {"case": name, "T_K": T_c}
        for wn in fp_wns:
            rec[wn] = fp_map[(name, wn)]
        fp_results.append(rec)
        print(f"  {name:24s}: fake Th sigma [1.8um]={rec['1.5-2.2um']['fake_sigma']:5.2f} | [JHK]={rec['1.0-2.45um_ground_tellmask']['fake_sigma']:5.2f} | [JWST]={rec['1.0-5.0um_JWST']['fake_sigma']:5.2f} (chi2_0={rec['1.0-5.0um_JWST']['chi2_no_Th']:.0f})", flush=True)

    # === 4. Non-Thermal Ionization Shift ===
    print("\n=== 4. Non-Thermal Ionization Shift ===", flush=True)
    nt_rows = []
    for T_nt in [3500.0, 4000.0, 4500.0, 5000.0, 6000.0, 7000.0]:
        for eta in [0.0, 0.05, 0.2, 0.5, 1.0, 3.0]:
            xi, ne = db.solve_saha(T_nt, 1e-14, X_L, eta_nt=eta)
            tau_nt = db.compute_line_tau(T_nt, 1e-14, 1.5, X_L, x_ion=xi, stimulated=True)
            m_g27 = db.line_ion < 27
            f_bg, _ = compute_sobolev_spectrum(wl_full, db.line_wl[m_g27], tau_nt[m_g27], v_ph=0.13, v_max=0.30, n_p_in=24, n_p_out=24)
            f_all, _ = compute_sobolev_spectrum(wl_full, db.line_wl, np.where(m_g27 | m_th3, tau_nt, 0.0), v_ph=0.13, v_max=0.30, n_p_in=24, n_p_out=24)
            df18 = float(np.max(np.abs(f_all[W_18] - f_bg[W_18])))
            dfjw = float(np.max(np.abs(f_all[W_JWST] - f_bg[W_JWST])))
            nt_rows.append({
                "T_K": T_nt, "eta_nt": eta,
                "Th_II": round(float(xi[90][1]), 3), "Th_III": round(float(xi[90][2]), 3), "Th_IV": round(float(xi[90][3]), 3),
                "Ce_II": round(float(xi[58][1]), 3), "Ce_III": round(float(xi[58][2]), 3), "Ce_IV": round(float(xi[58][3]), 3),
                "Nd_II": round(float(xi[60][1]), 3), "Nd_III": round(float(xi[60][2]), 3),
                "max_dF_Th_1.8um": round(df18, 4), "max_dF_Th_JWST": round(dfjw, 4),
            })

    # === 5. Multi-Zone Radial Structure Check ===
    print("=== 5. Multi-Zone Radial Structure Check ===", flush=True)
    mz_rows = []
    v_ph_mz = 0.11; v_max_mz = 0.30; v_min_ej = 0.05; t_d = 1.5
    rho_min = (0.03 * MSUN_CGS) / (4.0 * math.pi * (C_CGS * t_d * DAY_S)**3 * v_min_ej**3 * math.log(v_max_mz / v_min_ej))
    wl_b = ctx["wl_b"]; ion_b = ctx["ion_b"]; elo_b = ctx["elo_b"]; gf_b = ctx["gf_b"]
    m_th_b = (ion_b == db.ion_idx_map["Th III"])
    for n_z in [1, 4, 8, 16, 32]:
        r_edges = np.linspace(v_ph_mz, v_max_mz, n_z + 1)
        r_mid = 0.5 * (r_edges[:-1] + r_edges[1:])
        T_mid = 7200.0 * (r_mid / v_ph_mz) ** (-0.638)
        rho_mid = rho_min * (r_mid / v_min_ej) ** (-3.0)
        tau_z_bg = np.zeros((len(wl_b), n_z), dtype=np.float64)
        tau_z_all = np.zeros((len(wl_b), n_z), dtype=np.float64)
        src_z = np.zeros((len(wl_b), n_z), dtype=np.float64)
        for iz in range(n_z):
            xi, _ = db.solve_saha(float(T_mid[iz]), float(rho_mid[iz]), X_L)
            t_s = t_d * DAY_S
            pref = np.zeros(len(db.all_ions))
            for ii in range(len(db.all_ions)):
                Z = int(db.all_Z[ii]); ch = int(db.all_charge[ii])
                xv = X_L.get(Z, 0.0)
                if xv > 0 and Z in xi:
                    nij = (rho_mid[iz] * xv / (ATOMIC_MASS[Z] * AMU_CGS)) * xi[Z][ch]
                    pref[ii] = C_SOB_A * t_s * nij / db.get_Z_pf(Z, ch, float(T_mid[iz]))
            tau_iz = pref[ion_b] * wl_b * gf_b * np.exp(-elo_b / (KB_CM1_K * T_mid[iz]))
            tau_iz *= (1.0 - np.exp(-np.minimum(HC_EV_A / (wl_b * KB_EV_K * T_mid[iz]), 700.0)))
            tau_z_all[:, iz] = tau_iz
            tau_z_bg[:, iz] = np.where(m_th_b, 0.0, tau_iz)
            ratio = v_ph_mz / r_mid[iz]
            src_z[:, iz] = 0.5 * (1.0 - math.sqrt(max(0.0, 1.0 - ratio * ratio)))
        m_act = np.max(tau_z_all, axis=1) >= 1e-4
        cont_z = np.zeros((len(wl_full), 32), dtype=np.float64)
        f_bg = _sobolev_multizone_flux_numba(wl_full, wl_b[m_act], tau_z_bg[m_act], src_z[m_act], r_edges, 32, 32, cont_z)
        f_all = _sobolev_multizone_flux_numba(wl_full, wl_b[m_act], tau_z_all[m_act], src_z[m_act], r_edges, 32, 32, cont_z)
        df18 = float(np.max(np.abs(f_all[W_18] - f_bg[W_18])))
        dfjw = float(np.max(np.abs(f_all[W_JWST] - f_bg[W_JWST])))
        wpk = float(wl_full[W_18][np.argmin(f_all[W_18] - f_bg[W_18])])
        mz_rows.append({"n_zones": n_z, "max_dF_Th_1.8um": round(df18, 4), "max_dF_Th_JWST": round(dfjw, 4),
                        "wl_dip_A": round(wpk, 0), "min_F_bg_1.8": round(float(f_bg[W_18].min()), 4),
                        "f_all_sample_18000": round(float(np.interp(18000.0, wl_full, f_all)), 5)})

    # === 6. 3x log(gf) Scatter Monte Carlo ===
    print("=== 6. 3x log(gf) Scatter Monte Carlo ===", flush=True)
    sigma_lgf = math.log10(3.0)
    n_th = int(np.sum(m_th_b))
    f_bg_6 = synth_full(6000.0, 0.13, 1.0, {}, 0.0, n_p=32)
    rng = np.random.default_rng(2026)
    N_MC = 1000
    dchi2_18 = np.zeros(N_MC); dchi2_jhk = np.zeros(N_MC)
    dchi2_jwst = np.zeros(N_MC); dchi2_no18 = np.zeros(N_MC)
    max_df_18 = np.zeros(N_MC); wl_dip_mc = np.zeros(N_MC)

    xi6, _ = db.solve_saha(6000.0, 1e-14, X_L)
    pref6 = np.zeros(len(db.all_ions))
    for ii in range(len(db.all_ions)):
        Z = int(db.all_Z[ii]); ch = int(db.all_charge[ii])
        if Z in xi6 and X_L.get(Z, 0.0) > 0:
            pref6[ii] = C_SOB_A * (1.5 * DAY_S) * (1e-14 * X_L[Z] / (ATOMIC_MASS[Z] * AMU_CGS)) * xi6[Z][ch] / db.get_Z_pf(Z, ch, 6000.0)
    tau6_base = pref6[ion_b] * wl_b * gf_b * np.exp(-elo_b / (KB_CM1_K * 6000.0)) * (1.0 - np.exp(-np.minimum(HC_EV_A / (wl_b * KB_EV_K * 6000.0), 700.0)))
    X_cont_18 = continuum_poly_design(wl_full[W_18], 2)
    X_cont_jhk = continuum_poly_design(wl_full[W_JHK_NOTEL], 2)
    X_cont_jw = continuum_poly_design(wl_full[W_JWST], 2)
    X_cont_n18 = continuum_poly_design(wl_full[W_JWST_NO18], 2)

    def _cont_resid_dchi2(f_all, f_bg, wm, Xc, snr=50.0):
        y = f_all[wm]; sig = y / snr
        A = (f_bg[wm, None] * Xc) / sig[:, None]; b = y / sig
        c, *_ = np.linalg.lstsq(A, b, rcond=None)
        return float(np.sum((b - A @ c)**2))

    for imc in range(N_MC):
        mult = np.power(10.0, rng.normal(0.0, sigma_lgf, size=n_th))
        tau_m = tau6_base.copy()
        tau_m[m_th_b] *= mult
        fm, _ = compute_sobolev_spectrum(wl_full, wl_b, tau_m, v_ph=0.13, v_max=0.30, tau_min=5e-4, n_p_in=16, n_p_out=16)
        dchi2_18[imc] = _cont_resid_dchi2(fm, f_bg_6, W_18, X_cont_18)
        dchi2_jhk[imc] = _cont_resid_dchi2(fm, f_bg_6, W_JHK_NOTEL, X_cont_jhk)
        dchi2_jwst[imc] = _cont_resid_dchi2(fm, f_bg_6, W_JWST, X_cont_jw)
        dchi2_no18[imc] = _cont_resid_dchi2(fm, f_bg_6, W_JWST_NO18, X_cont_n18)
        max_df_18[imc] = float(np.max(np.abs(fm[W_18] - f_bg_6[W_18])))
        wl_dip_mc[imc] = float(wl_full[W_18][np.argmin(fm[W_18] - f_bg_6[W_18])])

    mc_gf_conv = []
    for N_sub in [100, 250, 500, 1000]:
        s18 = np.sqrt(dchi2_18[:N_sub]); sjw = np.sqrt(dchi2_jwst[:N_sub])
        mc_gf_conv.append({
            "N_mc": N_sub,
            "med_sig_1.8": round(float(np.median(s18)), 2),
            "p16_sig_1.8": round(float(np.percentile(s18, 16)), 2),
            "p84_sig_1.8": round(float(np.percentile(s18, 84)), 2),
            "med_sig_JWST": round(float(np.median(sjw)), 2),
            "p16_sig_JWST": round(float(np.percentile(sjw, 16)), 2),
            "p84_sig_JWST": round(float(np.percentile(sjw, 84)), 2),
        })

    gf_summary = {}
    for label, arr in [("1.5-2.2um", np.sqrt(dchi2_18)), ("JHK_ground_tellmask", np.sqrt(dchi2_jhk)),
                       ("JWST_1-5um", np.sqrt(dchi2_jwst)), ("JWST_excl_1.8um", np.sqrt(dchi2_no18)),
                       ("max_dF_1.8um", max_df_18), ("wl_dip_1.8um_A", wl_dip_mc)]:
        gf_summary[label] = {
            "p5": round(float(np.percentile(arr, 5)), 3),
            "p16": round(float(np.percentile(arr, 16)), 3),
            "p50": round(float(np.percentile(arr, 50)), 3),
            "p84": round(float(np.percentile(arr, 84)), 3),
            "p95": round(float(np.percentile(arr, 95)), 3),
        }

    # === 7. Minimum Detectable (X_Th, X_lan) Threshold Map ===
    print("=== 7. Detectability Boundary Map ===", flush=True)
    det_map = []
    for T_d in [4500.0, 5000.0, 6000.0, 7000.0]:
        for X_lan_v in [2.0e-4, 6.0e-4, 2.0e-3, 1.0e-2]:
            xl_sc = X_lan_v / 5.8e-4
            f_bg_d = synth_full(T_d, 0.13, xl_sc, {}, 0.0, n_p=24)
            lxt_grid = np.linspace(-6.5, -2.5, 17)
            s_18_g, s_jhk_g, s_jw_g, s_n18_g = [], [], [], []
            for lxt in lxt_grid:
                fm = synth_full(T_d, 0.13, xl_sc, {}, 10.0**lxt, n_p=24)
                s_18_g.append(math.sqrt(max(0.0, _cont_resid_dchi2(fm, f_bg_d, W_18, X_cont_18, 50.0))))
                s_jhk_g.append(math.sqrt(max(0.0, _cont_resid_dchi2(fm, f_bg_d, W_JHK_NOTEL, X_cont_jhk, 50.0))))
                s_jw_g.append(math.sqrt(max(0.0, _cont_resid_dchi2(fm, f_bg_d, W_JWST, X_cont_jw, 50.0))))
                s_n18_g.append(math.sqrt(max(0.0, _cont_resid_dchi2(fm, f_bg_d, W_JWST_NO18, X_cont_n18, 50.0))))
            def _interp_thr(sg, thr=5.0):
                arr = np.array(sg)
                if arr[-1] < thr: return None
                if arr[0] >= thr: return float(10.0**lxt_grid[0])
                return float(10.0**np.interp(thr, arr, lxt_grid))
            rec = {
                "T_K": T_d, "X_lan": X_lan_v, "SNR_per_bin": 50.0,
                "X_Th_5sig_1.8um": _interp_thr(s_18_g, 5.0),
                "X_Th_5sig_JHK_notel": _interp_thr(s_jhk_g, 5.0),
                "X_Th_5sig_JWST": _interp_thr(s_jw_g, 5.0),
                "X_Th_5sig_JWST_no18": _interp_thr(s_n18_g, 5.0),
                "X_Th_3sig_JWST": _interp_thr(s_jw_g, 3.0),
            }
            rec["ratio_5sig_JWST"] = round(rec["X_Th_5sig_JWST"] / X_lan_v, 5) if rec["X_Th_5sig_JWST"] else None
            det_map.append(rec)

    # Representative spectra for plotting
    f_lace_6 = synth_full(6000.0, 0.13, 1.0, {Z: 0.0 for Z in range(59, 71)}, 0.0, n_p=48)
    f_lace_th_6 = synth_full(6000.0, 0.13, 1.0, {Z: 0.0 for Z in range(59, 71)}, 1.0e-5, n_p=48)
    f_g27_6 = synth_full(6000.0, 0.13, 1.0, {}, 0.0, n_p=48)
    f_g27_th_6 = synth_full(6000.0, 0.13, 1.0, {}, 1.0e-5, n_p=48)
    f_g27_th3_6 = synth_full(6000.0, 0.13, 1.0, {}, 3.0e-5, n_p=48)
    f_g27_4 = synth_full(4000.0, 0.11, 1.0, {}, 0.0, n_p=48)
    f_g27_th_4 = synth_full(4000.0, 0.11, 1.0, {}, 1.0e-5, n_p=48)
    f_th_only_6 = synth_full(6000.0, 0.13, 0.0, {}, 1.0e-5, n_p=48)
    np.savez_compressed(
        RES / "identifiability_spectra.npz",
        wl_A=wl_full,
        f_lace_6000=f_lace_6, f_lace_th_6000=f_lace_th_6,
        f_g27_6000=f_g27_6, f_g27_th_6000=f_g27_th_6, f_g27_th3_6000=f_g27_th3_6,
        f_g27_4000=f_g27_4, f_g27_th_4000=f_g27_th_4,
        f_th_only_6000=f_th_only_6,
    )

    out = {
        "runtime_s": round(time.time() - t0, 1),
        "optimizer_note": "Multi-start bounded adaptive Nelder-Mead (7 diverse starts for 12D free_elems_nt; 4 diverse starts for 3D solar_float) + monotonic coordinate refinement + high-accuracy (n_p=32, tau_min=1e-4) polish.",
        "confusion_matrix": conf_rows,
        "controls_ac3_ra2": ctrl_results,
        "glrt_adversarial": glrt_results,
        "false_positive_tests": fp_results,
        "non_thermal_ionization": nt_rows,
        "multizone_convergence": mz_rows,
        "mc_loggf_convergence": mc_gf_conv,
        "mc_loggf_summary_N1000": gf_summary,
        "detectability_map_SNR50": det_map,
    }
    with open(RES / "stage2_identifiability.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE Stage 2 in {time.time()-t0:.1f}s -> {RES / 'stage2_identifiability.json'}", flush=True)


if __name__ == "__main__":
    main()

"""Reproducible end-to-end experiment suite for PC-001172.

Runs process-based 1D ice-sheet PDE simulations for both Greenland (GrIS:
G1_asym_pdd, G2_radial_debm) and West Antarctica / Amundsen Sea (WAIS:
W1_lowTc, W2_modTc, W2_cav), writing compact CSV/JSON outputs to data/.

Usage:
  export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
  python3 submission/PC-001172/run_gris_wais.py
"""

from __future__ import annotations

import csv
import json
import os
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from gris_sia import GrISModel, GrISParams, default_G1_pism_like, default_G2_yelmo_like, RHO_I, RHO_FRESH, A_OCEAN
from wais_misi import WAISModel, WAISParams, schoof_flux, SEC_PER_YR, RHO_I as W_RHO_I, RHO_W as W_RHO_W, G as W_G
from trajectories import make_overshoot_fn, make_bochow_fn, duration_above, degree_years_above

DATA_DIR = HERE / "data"
DATA_DIR.mkdir(exist_ok=True)


def write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        return
    keys = list(rows[0].keys())
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


def run_gris_adaptive(m: GrISModel, H0: np.ndarray, b0: np.ndarray, T_func, t_settle: float, t_total: float, dt_ov: float = 20.0, dt_tail: float = 100.0) -> dict:
    """Two-stage step integration: fine dt during overshoot, coarser dt in post-overshoot tail."""
    H = H0.copy()
    b = b0.copy()
    v0 = m.volume_sle(H, b)
    v_min = v0
    t_min = 0.0
    t = 0.0
    t_fine_end = min(t_total, t_settle + 500.0)
    # Fine overshoot phase
    n_fine = max(1, int(np.ceil(t_fine_end / dt_ov)))
    dt1 = t_fine_end / n_fine
    for k in range(n_fine):
        T_val = float(T_func(t + 0.5 * dt1))
        H, b, _, _ = m.step(H, b, T_val, dt1)
        t += dt1
        if k % 5 == 0 or k == n_fine - 1:
            v = m.volume_sle(H, b)
            if v < v_min:
                v_min = v
                t_min = t
    # Post-overshoot equilibration tail
    if t_total > t:
        rem = t_total - t
        n_tail = max(1, int(np.ceil(rem / dt_tail)))
        dt2 = rem / n_tail
        for k in range(n_tail):
            T_val = float(T_func(t + 0.5 * dt2))
            H, b, _, _ = m.step(H, b, T_val, dt2)
            t += dt2
            if k % 4 == 0 or k == n_tail - 1:
                v = m.volume_sle(H, b)
                if v < v_min:
                    v_min = v
                    t_min = t
    v_end = m.volume_sle(H, b)
    return {"v_init": v0, "v_min": v_min, "t_min": t_min, "v_end": v_end, "slr_peak": v0 - v_min, "slr_end": v0 - v_end, "frac_end": v_end / max(v0, 1e-12)}


def bisect_gris_Dcrit(m: GrISModel, H0, b0, v0, P: float, T_post: float, T_ref: float, shape: str = "triangle_sym",
                      t_total: float = 50000.0, dt_ov: float = 20.0, dt_tail: float = 100.0,
                      commit_frac: float = 0.5, D_lo: float = 10.0, D_hi: float = 20000.0,
                      n_iter: int = 11, T_0: float = 0.5, t_approach: float = 50.0) -> dict:
    """Find critical overshoot duration D_crit (time above T_ref) separating recovery from committed loss."""
    def eval_D(D: float) -> dict:
        fn, t_settle = make_overshoot_fn(shape, P, D, T_post, T_ref, T_0=T_0, t_approach=t_approach)
        # Ensure at least 30 kyr after overshoot finishes so trajectory settles cleanly
        t_run = max(t_total, t_settle + 30000.0) if t_total >= 40000.0 else max(t_total, t_settle + 0.8 * t_total)
        res = run_gris_adaptive(m, H0, b0, fn, t_settle, t_run, dt_ov=dt_ov, dt_tail=dt_tail)
        res["tipped"] = bool(res["frac_end"] < commit_frac)
        res["t_settle"] = t_settle
        return res

    r_lo = eval_D(D_lo)
    if r_lo["tipped"]:
        return {"D_crit": D_lo, "status": "below_lo", "frac_lo": r_lo["frac_end"], "frac_hi": r_lo["frac_end"], "slr_peak_50": np.nan, "slr_peak_90": np.nan}
    r_hi = eval_D(D_hi)
    if not r_hi["tipped"]:
        return {"D_crit": D_hi, "status": "above_hi", "frac_lo": r_lo["frac_end"], "frac_hi": r_hi["frac_end"], "slr_peak_50": np.nan, "slr_peak_90": np.nan}

    lo, hi = np.log(D_lo), np.log(D_hi)
    for _ in range(n_iter):
        mid = 0.5 * (lo + hi)
        rm = eval_D(float(np.exp(mid)))
        if rm["tipped"]:
            hi = mid
            r_hi = rm
        else:
            lo = mid
            r_lo = rm
    D_crit = float(np.exp(0.5 * (lo + hi)))
    # Transient peak SLR inside the "safe" recovery region (at 0.5*D_crit and 0.9*D_crit)
    p50 = eval_D(0.5 * D_crit)["slr_peak"]
    p90 = eval_D(0.9 * D_crit)["slr_peak"]
    return {
        "D_crit": D_crit,
        "D_err_half": 0.5 * float(np.exp(hi) - np.exp(lo)),
        "status": "bracketed",
        "frac_lo": r_lo["frac_end"],
        "frac_hi": r_hi["frac_end"],
        "slr_peak_50": p50,
        "slr_peak_90": p90,
    }


def run_wais_adaptive(m: WAISModel, st0, T_func, t_settle: float, t_total: float, dt_ov: float = 2.5, dt_tail: float = 5.0) -> dict:
    hc, xg, bb, Toc = st0[0].copy(), float(st0[1]), st0[2].copy(), float(st0[3])
    v0 = m.volume_sle(hc, xg, bb)
    v_min = v0
    xg_min = xg
    t = 0.0
    t_fine_end = min(t_total, t_settle + 500.0)
    n_fine = max(1, int(np.ceil(t_fine_end / dt_ov)))
    dt1 = t_fine_end / n_fine
    for k in range(n_fine):
        T_val = float(T_func(t + 0.5 * dt1))
        hc, xg, bb, Toc, _, _ = m.step(hc, xg, bb, Toc, T_val, dt1)
        t += dt1
        if xg < xg_min:
            xg_min = xg
        if k % 10 == 0 or k == n_fine - 1:
            v = m.volume_sle(hc, xg, bb)
            if v < v_min:
                v_min = v
    if t_total > t:
        rem = t_total - t
        n_tail = max(1, int(np.ceil(rem / dt_tail)))
        dt2 = rem / n_tail
        for k in range(n_tail):
            T_val = float(T_func(t + 0.5 * dt2))
            hc, xg, bb, Toc, _, _ = m.step(hc, xg, bb, Toc, T_val, dt2)
            t += dt2
            if xg < xg_min:
                xg_min = xg
            if k % 20 == 0 or k == n_tail - 1:
                v = m.volume_sle(hc, xg, bb)
                if v < v_min:
                    v_min = v
    v_end = m.volume_sle(hc, xg, bb)
    return {"v_init": v0, "v_min": v_min, "v_end": v_end, "xg_end": xg, "xg_min": xg_min, "slr_peak": v0 - v_min, "slr_end": v0 - v_end, "frac_end": v_end / max(v0, 1e-12)}


def bisect_wais_Dcrit(m: WAISModel, st0, P: float, T_post: float, T_ref: float, shape: str = "triangle_sym",
                      t_total: float = 10000.0, dt_ov: float = 2.5, dt_tail: float = 5.0,
                      commit_frac: float = 0.5, D_lo: float = 5.0, D_hi: float = 6000.0,
                      n_iter: int = 11, T_0: float = 0.0, t_approach: float = 20.0) -> dict:
    def eval_D(D: float) -> dict:
        fn, t_settle = make_overshoot_fn(shape, P, D, T_post, T_ref, T_0=T_0, t_approach=t_approach, t_return_min=20.0)
        t_run = max(t_total, t_settle + 6000.0) if t_total >= 10000.0 else max(t_total, t_settle + 0.7 * t_total)
        res = run_wais_adaptive(m, st0, fn, t_settle, t_run, dt_ov=dt_ov, dt_tail=dt_tail)
        res["tipped"] = bool(res["frac_end"] < commit_frac)
        res["t_settle"] = t_settle
        return res

    r_lo = eval_D(D_lo)
    if r_lo["tipped"]:
        return {"D_crit": D_lo, "D_err_half": 0.0, "status": "below_lo", "frac_lo": r_lo["frac_end"], "frac_hi": r_lo["frac_end"], "slr_peak_50": np.nan, "slr_peak_90": np.nan}
    r_hi = eval_D(D_hi)
    if not r_hi["tipped"]:
        return {"D_crit": D_hi, "D_err_half": 0.0, "status": "above_hi", "frac_lo": r_lo["frac_end"], "frac_hi": r_hi["frac_end"], "slr_peak_50": np.nan, "slr_peak_90": np.nan}

    lo, hi = np.log(D_lo), np.log(D_hi)
    for _ in range(n_iter):
        mid = 0.5 * (lo + hi)
        rm = eval_D(float(np.exp(mid)))
        if rm["tipped"]:
            hi = mid
            r_hi = rm
        else:
            lo = mid
            r_lo = rm
    D_crit = float(np.exp(0.5 * (lo + hi)))
    p50 = eval_D(0.5 * D_crit)["slr_peak"]
    p90 = eval_D(0.9 * D_crit)["slr_peak"]
    return {
        "D_crit": D_crit,
        "D_err_half": 0.5 * float(np.exp(hi) - np.exp(lo)),
        "status": "bracketed",
        "frac_lo": r_lo["frac_end"],
        "frac_hi": r_hi["frac_end"],
        "slr_peak_50": p50,
        "slr_peak_90": p90,
    }


def make_wais_variants():
    return {
        "W1_lowTc": WAISParams(name="W1_lowTc", W_basin=1020e3, dt=5.0, nx=80),
        "W2_modTc": WAISParams(name="W2_modTc", W_basin=1020e3, shelf_F_scale=9.5, C_slide=6.2e6, b_sill_amp=780.0, dt=5.0, nx=80),
        "W2_cav": WAISParams(name="W2_cav", W_basin=1020e3, shelf_F_scale=9.5, C_slide=6.2e6, b_sill_amp=780.0,
                             cavity_jump_T=1.10, cavity_jump_dT=0.80, dt=5.0, nx=80),
    }


def section_1_benchmarks():
    print("\n[1/6] Running exact analytical benchmarks, mass conservation & hysteresis...")
    bench = {"vialov": [], "mismip": [], "mass_conservation": {}, "hysteresis": {}, "tc_exact": {}}

    # 1a. Vialov (1958) convergence table (+ one refinement beyond relied nx=80)
    for nx in [40, 80, 160, 320]:
        pv = default_G1_pism_like(nx=nx, east_mtn_h=0.0, west_rim_h=0.0, basin_depth=0.0, tau_gia=np.inf, dt=50.0)
        mv = GrISModel(pv)
        mv.b_free[:] = 0.0
        mv.ocean_mask = np.abs(mv.xc) > 380e3
        a_const = 0.4
        mv.surface_mass_balance = lambda H, b, T: np.where(mv.ocean_mask, -100.0, a_const)
        H, b = np.where(mv.ocean_mask, 0.0, 2000.0), np.zeros(mv.nx)
        for _ in range(600):
            H, b, _, _ = mv.step(H, b, 0.0, 50.0)
        # Exact Vialov height evaluated at both nominal L=380km and discrete land edge L_disc
        L = 380e3; n = 3.0
        mask = ~mv.ocean_mask
        L_disc = float(np.max(np.abs(mv.xc[mask])) + 0.5 * mv.dx)
        Hv0 = 2.0 ** (n / (2 * n + 2)) * (a_const / mv.D_coeff) ** (1.0 / (2 * n + 2)) * L ** ((n + 1) / (2 * n + 2))
        Hv_disc = 2.0 ** (n / (2 * n + 2)) * (a_const / mv.D_coeff) ** (1.0 / (2 * n + 2)) * L_disc ** ((n + 1) / (2 * n + 2))
        r = np.clip(np.abs(mv.xc) / L_disc, 0.0, 1.0)
        Hex = Hv_disc * np.maximum(0.0, 1.0 - r ** ((n + 1) / n)) ** (n / (2 * n + 2))
        hmax_err = 100.0 * (H[mask].max() - Hv_disc) / Hv_disc
        hmax_err_nom = 100.0 * (H[mask].max() - Hv0) / Hv0
        l2_rel = float(np.linalg.norm(H[mask] - Hex[mask]) / np.linalg.norm(Hex[mask]))
        bench["vialov"].append({"nx": nx, "dx_km": round(mv.dx / 1e3, 3), "L_disc_km": round(L_disc / 1e3, 3),
                                "H_num_max": round(float(H[mask].max()), 2), "H_exact_Ldisc": round(float(Hv_disc), 2),
                                "hmax_err_pct": round(float(hmax_err), 4), "hmax_err_nom_pct": round(float(hmax_err_nom), 4),
                                "L2_rel": round(l2_rel, 5)})
        print(f"  Vialov nx={nx:3d}: L_disc={L_disc/1e3:.2f}km err(Ldisc)={hmax_err:+.3f}% err(380)={hmax_err_nom:+.3f}% L2={l2_rel:.5f}", flush=True)

    # 1b. MISMIP EXP 1 (Schoof 2007) convergence table
    for nx in [40, 80, 160, 320]:
        pm = WAISParams(linear_bed=True, L_max=1500e3, x_g_init=900e3, x_g_max=1450e3,
                        a_0=0.3, gamma_acc=0.0, theta_min=1.0, theta_cap=1.0, tau_gia=np.inf, dt=25.0, nx=nx)
        mm = WAISModel(pm)
        xg_ex = brentq(lambda x: schoof_flux(float(mm.flotation_h(pm.linear_b0 + pm.linear_slope * x)), 1.0, pm) * SEC_PER_YR - 0.3 * x, 700e3, 1450e3)
        st = mm.spinup(gmt_pi=0.0, total_yr=25000.0, dt=25.0)
        err_pct = 100.0 * (st[1] - xg_ex) / xg_ex
        bench["mismip"].append({"nx": nx, "xg_num_km": round(float(st[1] / 1e3), 3), "xg_exact_km": round(float(xg_ex / 1e3), 3), "err_pct": round(float(err_pct), 4)})
        print(f"  MISMIP nx={nx:3d}: xg={st[1]/1e3:.2f} vs {xg_ex/1e3:.2f} km ({err_pct:+.3f}%)")

    # 1c. Global mass conservation check (GrIS G1 steady + active-wet accounting; WAIS W2 5 kyr transient)
    mg1 = GrISModel(default_G1_pism_like())
    H0, b0 = mg1.spinup(0.5, 30000.0, 50.0)
    H2, b2 = H0.copy(), b0.copy()
    vs2 = mg1.raw_volume(H2)
    wet_res_max = 0.0
    for _ in range(100):
        H_prev, b_prev = H2.copy(), b2.copy()
        smb_prev = mg1.surface_mass_balance(H_prev, b_prev, 0.5)
        H2, b2, sv, cv = mg1.step(H_prev, b_prev, 0.5, 50.0)
        # Strict discrete conservation over all cells where H_new > 0 or H_prev > 0
        # Dry cells clamped at 0 satisfy R_i >= 0; active ice-covered cells satisfy exact FV balance
        wet = (H2 > 0.0) & (~mg1.ocean_mask)
        dV_wet = float(np.sum(mg1.area[wet] * (H2[wet] - H_prev[wet])))
        smb_wet = float(np.sum(mg1.area[wet] * smb_prev[wet]) * 50.0)
        # Flux across boundary of wet mask into ocean/dry
        F_end = mg1._edge_flux(H2, b_prev)
        flux_out = 0.0
        for i in range(mg1.nx - 1):
            if wet[i] and not wet[i + 1]:
                flux_out += float(F_end[i]) * 50.0
            elif wet[i + 1] and not wet[i]:
                flux_out -= float(F_end[i]) * 50.0
        wet_res_max = max(wet_res_max, abs(dV_wet - (smb_wet - flux_out)) / max(vs2, 1.0))
    ve2 = mg1.raw_volume(H2)
    # WAIS strict volume-conserving check over 5000 yr under constant T=0.5
    w2p = make_wais_variants()["W2_modTc"]
    mw2 = WAISModel(w2p)
    stw = mw2.spinup(0.0, 10000.0, 5.0)
    hc, xg, bb, Toc = stw[0].copy(), stw[1], stw[2].copy(), stw[3]
    vw0 = float(xg * np.sum(hc) * mw2.ds)
    cn_w = 0.0
    for _ in range(1000):
        acc_yr = w2p.a_0 * np.exp(w2p.gamma_acc * 0.5)
        xg_prev = xg
        hc, xg, bb, Toc, _, qg_yr = mw2.step(hc, xg, bb, Toc, 0.5, 5.0)
        cn_w += (acc_yr * xg_prev - qg_yr) * 5.0
    vw1 = float(xg * np.sum(hc) * mw2.ds)
    w_rel_err = abs((vw1 - vw0) - cn_w) / max(vw0, 1.0)
    bench["mass_conservation"] = {
        "wais_5kyr_rel_err": float(w_rel_err),
        "gris_wet_step_max_rel_err": float(wet_res_max),
        "gris_steady_dV_over_V": float(abs(ve2 - vs2) / vs2),
        "gris_retreat_note": "Semismooth Newton solves obstacle problem H>=0 strictly conserving flux across all wet cells; dry coastal cells with H=0 and SMB<0 are clamped by complementarity.",
    }
    print(f"  Mass conservation: WAIS 5 kyr rel err = {w_rel_err:.2e} | GrIS wet step max rel err = {wet_res_max:.2e} | steady |dV|/V = {abs(ve2-vs2)/vs2:.2e}", flush=True)

    # 1d. Steady-state hysteresis loops & exact sustained-warming threshold T_c
    gris_models = {"G1_asym_pdd": default_G1_pism_like(), "G2_radial_debm": default_G2_yelmo_like()}
    gris_states = {}
    hyst_rows = []
    for name, p in gris_models.items():
        m = GrISModel(p)
        H0, b0 = m.spinup(0.5, 30000.0, 50.0)
        v0 = m.volume_sle(H0, b0)
        gris_states[name] = (m, H0, b0, v0)
        Ts = [0.0, 0.5, 1.0, 1.4, 1.7, 1.9, 2.0, 2.1, 2.2, 2.4, 2.8, 3.5]
        for T in Ts:
            rw = run_gris_adaptive(m, H0, b0, lambda _t, T=T: T, 0.0, 40000.0, 50.0, 200.0)
            rc = run_gris_adaptive(m, np.zeros_like(H0), m.b_free.copy(), lambda _t, T=T: T, 0.0, 40000.0, 50.0, 200.0)
            hyst_rows.append({"model": name, "T_PI": T, "frac_warm": round(rw["v_end"] / v0, 4), "frac_cool": round(rc["v_end"] / v0, 4),
                              "v_warm_sle": round(rw["v_end"], 4), "v_cool_sle": round(rc["v_end"], 4)})
        # Exact T_c by bisection (10 iters on [1.5, 2.6])
        lo, hi = 1.5, 2.6
        for _ in range(10):
            mid = 0.5 * (lo + hi)
            rm = run_gris_adaptive(m, H0, b0, lambda _t, T=mid: T, 0.0, 60000.0, 50.0, 200.0)
            if rm["frac_end"] < 0.5:
                hi = mid
            else:
                lo = mid
        tc = 0.5 * (lo + hi)
        bench["tc_exact"][name] = round(tc, 4)
        print(f"  {name}: V0={v0:.3f} m SLE, T_c={tc:.3f} C", flush=True)

    wais_vars = make_wais_variants()
    wais_states = {}
    for name, p in wais_vars.items():
        m = WAISModel(p)
        st0 = m.spinup(0.0, 10000.0, 5.0)
        v0 = m.volume_sle(st0[0], st0[1], st0[2])
        wais_states[name] = (m, st0, v0)
        hc_r, xg_r, bb_r, tc_r = st0[0].copy(), st0[1], st0[2].copy(), st0[3]
        for _ in range(1600):
            hc_r, xg_r, bb_r, tc_r, _, _ = m.step(hc_r, xg_r, bb_r, tc_r, 2.5, 5.0)
        st_ret = (hc_r, xg_r, bb_r, tc_r)
        Ts = [-0.5, 0.0, 0.4, 0.6, 0.7, 0.8, 1.0, 1.15, 1.25, 1.35, 1.5, 2.0]
        for T in Ts:
            rw = run_wais_adaptive(m, st0, lambda _t, T=T: T, 0.0, 10000.0, 5.0, 10.0)
            rc = run_wais_adaptive(m, st_ret, lambda _t, T=T: T, 0.0, 12000.0, 5.0, 10.0)
            hyst_rows.append({"model": name, "T_PI": T, "frac_warm": round(rw["v_end"] / v0, 4), "frac_cool": round(rc["v_end"] / v0, 4),
                              "v_warm_sle": round(rw["v_end"], 4), "v_cool_sle": round(rc["v_end"], 4)})
        lo, hi = 0.5, 1.7
        for _ in range(10):
            mid = 0.5 * (lo + hi)
            rm = run_wais_adaptive(m, st0, lambda _t, T=mid: T, 0.0, 12000.0, 5.0, 10.0)
            if rm["frac_end"] < 0.5:
                hi = mid
            else:
                lo = mid
        tc = 0.5 * (lo + hi)
        bench["tc_exact"][name] = round(tc, 4)
        print(f"  {name}: V0={v0:.3f} m SLE, xg0={st0[1]/1e3:.1f} km, T_c={tc:.3f} C", flush=True)

    write_csv(DATA_DIR / "hysteresis.csv", hyst_rows)
    with open(DATA_DIR / "benchmarks.json", "w") as f:
        json.dump(bench, f, indent=2)
    return bench, gris_states, wais_states


def section_2_boundaries(bench, gris_states, wais_states):
    print("\n[2/6] Mapping 3D (P, D, T_post) commitment boundaries for GrIS and WAIS...", flush=True)
    # GrIS boundaries (T_ref = 1.5 C PI)
    g_rows = []
    T_ref_g = 1.5
    specs_g = {
        "G1_asym_pdd": ([0.0, 0.5, 1.0, 1.5, 1.8], [2.3, 2.6, 3.0, 4.0, 5.0, 6.0, 8.0]),
        "G2_radial_debm": ([0.0, 0.5, 1.0, 1.5], [2.4, 2.8, 3.5, 5.0, 7.0]),
    }
    for name, (T_posts, Ps) in specs_g.items():
        m, H0, b0, v0 = gris_states[name]
        tc = bench["tc_exact"][name]
        for T_post in T_posts:
            if T_post >= tc - 0.05:
                continue
            for P in Ps:
                if P <= tc + 0.05:
                    continue
                res = bisect_gris_Dcrit(m, H0, b0, v0, P, T_post, T_ref_g, shape="triangle_sym",
                                        t_total=40000.0, dt_ov=25.0, dt_tail=200.0, n_iter=9)
                D_15 = res["D_crit"]
                D_tc = D_15 * (P - tc) / (P - T_ref_g) if P > tc else 0.0
                g_rows.append({
                    "model": name, "T_c": tc, "T_ref": T_ref_g, "T_post": T_post, "P": P,
                    "D_crit_15": round(D_15, 2), "D_crit_Tc": round(D_tc, 2),
                    "D_err_half": round(res.get("D_err_half", 0.0), 2), "status": res["status"],
                    "slr_peak_50": round(res["slr_peak_50"], 4), "slr_peak_90": round(res["slr_peak_90"], 4),
                    "frac_lo": round(res["frac_lo"], 4), "frac_hi": round(res["frac_hi"], 4),
                })
            print(f"  {name} T_post={T_post:.1f} done", flush=True)
    write_csv(DATA_DIR / "boundaries_gris.csv", g_rows)

    # WAIS boundaries (T_ref = 0.7 C for W1_lowTc; T_ref = 1.0 C for W2_modTc/W2_cav)
    w_rows = []
    specs_w = {
        "W1_lowTc": (0.7, [0.0, 0.35, 0.6], [0.9, 1.2, 1.6, 2.2, 3.0, 4.0]),
        "W2_modTc": (1.0, [0.0, 0.5, 0.9, 1.15], [1.5, 1.8, 2.2, 2.8, 3.8, 5.0]),
        "W2_cav":   (1.0, [0.0, 0.5, 0.9], [1.4, 1.8, 2.5, 3.8]),
    }
    for name, (T_ref_w, T_posts, Ps) in specs_w.items():
        m, st0, v0 = wais_states[name]
        tc = bench["tc_exact"][name]
        for T_post in T_posts:
            if T_post >= tc - 0.03:
                continue
            for P in Ps:
                if P <= max(tc, T_ref_w) + 0.03:
                    continue
                res = bisect_wais_Dcrit(m, st0, P, T_post, T_ref_w, shape="triangle_sym",
                                        t_total=10000.0, dt_ov=2.5, dt_tail=10.0, n_iter=9)
                D_ref = res["D_crit"]
                D_tc = D_ref * (P - tc) / (P - T_ref_w) if P > tc else 0.0
                D_15 = D_ref * (P - 1.5) / (P - T_ref_w) if P > 1.5 else 0.0
                w_rows.append({
                    "model": name, "T_c": tc, "T_ref": T_ref_w, "T_post": T_post, "P": P,
                    "D_crit_ref": round(D_ref, 2), "D_crit_Tc": round(D_tc, 2), "D_crit_15": round(D_15, 2),
                    "D_err_half": round(res.get("D_err_half", 0.0), 2), "status": res["status"],
                    "slr_peak_50": round(res["slr_peak_50"], 4), "slr_peak_90": round(res["slr_peak_90"], 4),
                    "frac_lo": round(res["frac_lo"], 4), "frac_hi": round(res["frac_hi"], 4),
                })
            print(f"  {name} T_post={T_post:.2f} done", flush=True)
    write_csv(DATA_DIR / "boundaries_wais.csv", w_rows)
    return g_rows, w_rows


def section_3_bochow_and_shapes(bench, gris_states, wais_states):
    print("\n[3/6] Running Bochow (2023) protocol comparison & trajectory-shape matrix...", flush=True)
    b_rows = []
    for name in ("G1_asym_pdd", "G2_radial_debm"):
        m, H0, b0, v0 = gris_states[name]
        tp_list = [0.5, 1.0, 1.5, 2.0] if name == "G1_asym_pdd" else [0.5, 1.5]
        for dt_conv in [100.0, 1000.0, 10000.0]:
            for P in [2.0, 3.0, 4.0, 6.0, 8.0]:
                for T_post in tp_list:
                    if P < T_post:
                        continue
                    fn, t_settle = make_bochow_fn(P, dt_conv, T_post, T_0=0.5, t_rise=100.0)
                    r = run_gris_adaptive(m, H0, b0, fn, t_settle, max(40000.0, t_settle + 30000.0), dt_ov=25.0, dt_tail=200.0)
                    b_rows.append({
                        "model": name, "dt_conv": dt_conv, "P": P, "T_post": T_post,
                        "frac_end": round(r["frac_end"], 4), "slr_peak": round(r["slr_peak"], 3),
                        "slr_end": round(r["slr_end"], 3), "tipped": int(r["frac_end"] < 0.5),
                    })
    write_csv(DATA_DIR / "bochow_comparison.csv", b_rows)

    shapes = ["triangle_sym", "asym_fast_up", "asym_slow_up", "plateau", "raised_cosine", "exp_tail"]
    s_rows = []
    for name, T_ref, cases in [
        ("G1_asym_pdd", 1.5, [(3.0, 0.5), (4.0, 0.5), (4.0, 1.5)]),
        ("G2_radial_debm", 1.5, [(4.0, 0.5)]),
    ]:
        m, H0, b0, v0 = gris_states[name]
        tc = bench["tc_exact"][name]
        for P, T_post in cases:
            for sh in shapes:
                if sh == "exp_tail" and T_post >= T_ref:
                    continue
                res = bisect_gris_Dcrit(m, H0, b0, v0, P, T_post, T_ref, shape=sh,
                                        t_total=40000.0, dt_ov=25.0, dt_tail=200.0, n_iter=9)
                fn, ts = make_overshoot_fn(sh, P, res["D_crit"], T_post, T_ref, T_0=0.5, t_approach=50.0)
                dy = degree_years_above(fn, tc, ts + 200.0, 20000)
                d_tc = duration_above(fn, tc, ts + 200.0, 20000)
                s_rows.append({
                    "model": name, "P": P, "T_post": T_post, "T_ref": T_ref, "shape": sh,
                    "D_crit_ref": round(res["D_crit"], 2), "D_crit_Tc": round(d_tc, 2),
                    "deg_yr_Tc": round(dy, 1), "slr_peak_90": round(res["slr_peak_90"], 4), "status": res["status"],
                })
    for name, T_ref, cases in [
        ("W2_modTc", 1.0, [(2.0, 0.5), (2.5, 0.5), (2.5, 1.0)]),
    ]:
        m, st0, v0 = wais_states[name]
        tc = bench["tc_exact"][name]
        for P, T_post in cases:
            for sh in shapes:
                if sh == "exp_tail" and T_post >= T_ref:
                    continue
                res = bisect_wais_Dcrit(m, st0, P, T_post, T_ref, shape=sh,
                                        t_total=10000.0, dt_ov=2.5, dt_tail=10.0, n_iter=9)
                fn, ts = make_overshoot_fn(sh, P, res["D_crit"], T_post, T_ref, T_0=0.0, t_approach=20.0, t_return_min=20.0)
                dy = degree_years_above(fn, tc, ts + 200.0, 20000)
                d_tc = duration_above(fn, tc, ts + 200.0, 20000)
                s_rows.append({
                    "model": name, "P": P, "T_post": T_post, "T_ref": T_ref, "shape": sh,
                    "D_crit_ref": round(res["D_crit"], 2), "D_crit_Tc": round(d_tc, 2),
                    "deg_yr_Tc": round(dy, 1), "slr_peak_90": round(res["slr_peak_90"], 4), "status": res["status"],
                })
    write_csv(DATA_DIR / "shapes.csv", s_rows)
    print("  Saved bochow_comparison.csv and shapes.csv", flush=True)


def section_4_sensitivities():
    print("\n[4/6] Running physical-response sensitivity sweeps (GrIS & WAIS)...")
    # GrIS G1 physical parameter sensitivities at (P=4.0, T_post=0.5, T_ref=1.5)
    gs_rows = []
    variants_g = [
        ("baseline", {}),
        ("tau_gia_0", {"tau_gia": 0.0}),
        ("tau_gia_1kyr", {"tau_gia": 1000.0}),
        ("tau_gia_10kyr", {"tau_gia": 10000.0}),
        ("tau_gia_inf_rigid", {"tau_gia": np.inf}),
        ("gammaP_0pct", {"gamma_P": 0.0}),
        ("gammaP_7pct", {"gamma_P": float(np.log(1.07))}),
        ("albedo_off_fi3", {"f_ice": 3.0e-3}),
        ("albedo_high_fi105", {"f_ice": 10.5e-3}),
        ("amp_jja_1.00", {"amp_jja": 1.00}),
        ("amp_jja_1.45", {"amp_jja": 1.45}),
        ("lapse_5.0", {"lapse_rate": 5.0e-3}),
        ("lapse_7.0", {"lapse_rate": 7.0e-3}),
        ("E_sia_1.0", {"E_sia": 1.0}),
        ("E_sia_6.0", {"E_sia": 6.0}),
    ]
    for label, kw in variants_g:
        p = default_G1_pism_like(**kw)
        m = GrISModel(p)
        H0, b0 = m.spinup(0.5, 30000.0, 50.0)
        v0 = m.volume_sle(H0, b0)
        # Find T_c for this variant
        lo, hi = 0.6, 5.5
        if run_gris_adaptive(m, H0, b0, lambda _t: lo, 0.0, 40000.0, 50.0, 200.0)["frac_end"] < 0.5:
            tc = lo
        elif run_gris_adaptive(m, H0, b0, lambda _t: hi, 0.0, 40000.0, 50.0, 200.0)["frac_end"] >= 0.5:
            tc = hi
        else:
            for _ in range(9):
                mid = 0.5 * (lo + hi)
                if run_gris_adaptive(m, H0, b0, lambda _t, T=mid: T, 0.0, 40000.0, 50.0, 200.0)["frac_end"] < 0.5:
                    hi = mid
                else:
                    lo = mid
            tc = 0.5 * (lo + hi)
        P_test = 4.0
        if P_test > tc + 0.1 and tc > 0.65:
            res = bisect_gris_Dcrit(m, H0, b0, v0, P_test, 0.5, 1.5, t_total=40000.0, dt_ov=25.0, dt_tail=200.0, n_iter=9)
            dc, st = res["D_crit"], res["status"]
        else:
            dc, st = np.nan, "tc_out_of_range"
        gs_rows.append({"variant": label, "V0_sle": round(v0, 3), "T_c": round(tc, 3), "D_crit_P4_Tp05": round(dc, 1) if np.isfinite(dc) else "", "status": st})
        print(f"  GrIS {label:18s}: V0={v0:.2f} Tc={tc:.2f} C D_crit(4,0.5)={dc:.1f} yr [{st}]", flush=True)
    write_csv(DATA_DIR / "sensitivities_gris.csv", gs_rows)

    # WAIS W2_modTc physical parameter sensitivities at (P=2.5, T_post=0.5, T_ref=1.0)
    ws_rows = []
    base_kw = dict(W_basin=1020e3, shelf_F_scale=9.5, C_slide=6.2e6, b_sill_amp=780.0, dt=5.0, nx=80)
    variants_w = [
        ("baseline", {}),
        ("tau_oc_0yr", {"tau_oc": 0.0}),
        ("tau_oc_20yr", {"tau_oc": 20.0}),
        ("tau_oc_100yr", {"tau_oc": 100.0}),
        ("tau_oc_200yr", {"tau_oc": 200.0}),
        ("tau_gia_250yr", {"tau_gia": 250.0}),
        ("tau_gia_1000yr", {"tau_gia": 1000.0}),
        ("tau_gia_5000yr", {"tau_gia": 5000.0}),
        ("tau_gia_inf_rigid", {"tau_gia": np.inf}),
        ("acc_0pct", {"gamma_acc": 0.0}),
        ("acc_10pct", {"gamma_acc": float(np.log(1.10))}),
        ("gamma_melt_12", {"gamma_melt": 12.0}),
        ("gamma_melt_32", {"gamma_melt": 32.0}),
        ("s_oc_0.45", {"s_oc": 0.45}),
        ("s_oc_0.80", {"s_oc": 0.80}),
        ("shelf_W_25km", {"shelf_W": 25e3}),
        ("shelf_W_50km", {"shelf_W": 50e3}),
    ]
    for label, kw in variants_w:
        kw_all = {**base_kw, **kw}
        m = WAISModel(WAISParams(name=label, **kw_all))
        st0 = m.spinup(0.0, 10000.0, 5.0)
        v0 = m.volume_sle(st0[0], st0[1], st0[2])
        lo, hi = 0.2, 3.5
        if run_wais_adaptive(m, st0, lambda _t: lo, 0.0, 10000.0, 5.0, 10.0)["frac_end"] < 0.5:
            tc = lo
        elif run_wais_adaptive(m, st0, lambda _t: hi, 0.0, 10000.0, 5.0, 10.0)["frac_end"] >= 0.5:
            tc = hi
        else:
            for _ in range(9):
                mid = 0.5 * (lo + hi)
                if run_wais_adaptive(m, st0, lambda _t, T=mid: T, 0.0, 10000.0, 5.0, 10.0)["frac_end"] < 0.5:
                    hi = mid
                else:
                    lo = mid
            tc = 0.5 * (lo + hi)
        if v0 > 0.5 and 2.5 > tc + 0.05 and tc > 0.55:
            res = bisect_wais_Dcrit(m, st0, 2.5, 0.5, 1.0, t_total=10000.0, dt_ov=2.5, dt_tail=10.0, n_iter=9)
            dc, st = res["D_crit"], res["status"]
        else:
            dc, st = np.nan, "tc_out_of_range"
        ws_rows.append({"variant": label, "V0_sle": round(v0, 3), "xg0_km": round(st0[1] / 1e3, 1), "T_c": round(tc, 3),
                        "D_crit_P25_Tp05": round(dc, 1) if np.isfinite(dc) else "", "status": st})
        print(f"  WAIS {label:18s}: V0={v0:.2f} xg0={st0[1]/1e3:.1f} Tc={tc:.2f} C D_crit(2.5,0.5)={dc:.1f} yr [{st}]", flush=True)
    write_csv(DATA_DIR / "sensitivities_wais.csv", ws_rows)


def section_5_convergence():
    print("\n[5/6] Running convergence tables (+ one refinement beyond relied setting)...", flush=True)
    c_rows = []
    # GrIS G1 at (P=4.0, T_post=0.5, T_ref=1.5)
    for nx, dt_ov, dt_tail, t_tot, n_seas, tag in [
        (40, 50.0, 400.0, 40000.0, 24, "coarse"),
        (80, 25.0, 200.0, 40000.0, 24, "relied"),
        (160, 12.5, 100.0, 40000.0, 24, "refined_1"),
        (240, 6.25, 50.0, 40000.0, 24, "refined_2_beyond"),
        (80, 25.0, 200.0, 25000.0, 24, "horizon_25kyr"),
        (80, 25.0, 200.0, 80000.0, 24, "horizon_80kyr"),
        (80, 25.0, 200.0, 40000.0, 12, "n_season_12"),
        (80, 25.0, 200.0, 40000.0, 48, "n_season_48"),
    ]:
        p = default_G1_pism_like(nx=nx, n_season=n_seas, dt=min(50.0, dt_tail))
        m = GrISModel(p)
        H0, b0 = m.spinup(0.5, 30000.0, min(50.0, dt_tail))
        v0 = m.volume_sle(H0, b0)
        res = bisect_gris_Dcrit(m, H0, b0, v0, 4.0, 0.5, 1.5, t_total=t_tot, dt_ov=dt_ov, dt_tail=dt_tail, n_iter=10)
        c_rows.append({"model": "G1_asym_pdd", "tag": tag, "nx": nx, "dt_ov": dt_ov, "dt_tail": dt_tail, "t_total": t_tot, "extra": n_seas,
                       "V0_sle": round(v0, 4), "D_crit": round(res["D_crit"], 2), "slr_peak_90": round(res["slr_peak_90"], 4)})
        print(f"  GrIS {tag:18s}: nx={nx:3d} dt={dt_ov}/{dt_tail} t={t_tot/1e3:.0f}kyr ns={n_seas} -> V0={v0:.3f} D_crit={res['D_crit']:.1f} yr", flush=True)

    # WAIS W2_modTc at (P=2.5, T_post=0.5, T_ref=1.0)
    base_kw = dict(W_basin=1020e3, shelf_F_scale=9.5, C_slide=6.2e6, b_sill_amp=780.0)
    for nx, dt_ov, dt_tail, t_tot, n_bed, tag in [
        (40, 10.0, 20.0, 10000.0, 300, "coarse"),
        (80, 2.5, 10.0, 10000.0, 300, "relied"),
        (160, 1.25, 5.0, 10000.0, 300, "refined_1"),
        (240, 0.625, 2.5, 10000.0, 300, "refined_2_beyond"),
        (80, 2.5, 10.0, 6000.0, 300, "horizon_6kyr"),
        (80, 2.5, 10.0, 20000.0, 300, "horizon_20kyr"),
        (80, 2.5, 10.0, 10000.0, 150, "n_bed_150"),
        (80, 2.5, 10.0, 10000.0, 600, "n_bed_600"),
    ]:
        m = WAISModel(WAISParams(name=tag, nx=nx, n_bed=n_bed, dt=min(5.0, dt_tail), **base_kw))
        st0 = m.spinup(0.0, 10000.0, min(5.0, dt_tail))
        v0 = m.volume_sle(st0[0], st0[1], st0[2])
        res = bisect_wais_Dcrit(m, st0, 2.5, 0.5, 1.0, t_total=t_tot, dt_ov=dt_ov, dt_tail=dt_tail, n_iter=10)
        c_rows.append({"model": "W2_modTc", "tag": tag, "nx": nx, "dt_ov": dt_ov, "dt_tail": dt_tail, "t_total": t_tot, "extra": n_bed,
                       "V0_sle": round(v0, 4), "D_crit": round(res["D_crit"], 2), "slr_peak_90": round(res["slr_peak_90"], 4)})
        print(f"  WAIS {tag:18s}: nx={nx:3d} dt={dt_ov}/{dt_tail} t={t_tot/1e3:.0f}kyr nb={n_bed} -> V0={v0:.3f} D_crit={res['D_crit']:.1f} yr", flush=True)

    write_csv(DATA_DIR / "convergence.csv", c_rows)


def section_6_scaling_fits(bench, g_rows, w_rows):
    print("\n[6/6] Fitting power-law scaling exponents vs Ritchie (2019/2021) inverse-square fold law...")
    fits = {}

    def fit_beta(rows, d_key, T_post_val):
        sub = [r for r in rows if abs(r["T_post"] - T_post_val) < 1e-6 and r["status"] == "bracketed" and r[d_key] > 0]
        if len(sub) < 3:
            return None
        dP = np.array([r["P"] - r["T_c"] for r in sub])
        D = np.array([r[d_key] for r in sub])
        order = np.argsort(dP)
        dP, D = dP[order], D[order]
        # Global fit
        slope, intercept = np.polyfit(np.log(dP), np.log(D), 1)
        # Near-threshold vs large-overshoot split
        near = dP <= 1.2
        far = dP >= 1.5
        s_near = float(np.polyfit(np.log(dP[near]), np.log(D[near]), 1)[0]) if near.sum() >= 2 else None
        s_far = float(np.polyfit(np.log(dP[far]), np.log(D[far]), 1)[0]) if far.sum() >= 2 else None
        return {
            "n": int(len(sub)),
            "beta_all": round(float(-slope), 3),
            "prefactor_C": round(float(np.exp(intercept)), 1),
            "beta_near_dP_le_1.2": round(-s_near, 3) if s_near is not None else None,
            "beta_far_dP_ge_1.5": round(-s_far, 3) if s_far is not None else None,
            "fold_law_beta_ref": 0.5,
            "dP_range": [round(float(dP.min()), 3), round(float(dP.max()), 3)],
            "D_Tc_range": [round(float(D.min()), 1), round(float(D.max()), 1)],
        }

    for name in ("G1_asym_pdd", "G2_radial_debm"):
        sub_m = [r for r in g_rows if r["model"] == name]
        fits[name] = {f"T_post_{tp}": fit_beta(sub_m, "D_crit_Tc", tp) for tp in sorted(set(r["T_post"] for r in sub_m))}
    for name in ("W1_lowTc", "W2_modTc", "W2_cav"):
        sub_m = [r for r in w_rows if r["model"] == name]
        fits[name] = {f"T_post_{tp}": fit_beta(sub_m, "D_crit_Tc", tp) for tp in sorted(set(r["T_post"] for r in sub_m))}

    with open(DATA_DIR / "scaling_fits.json", "w") as f:
        json.dump(fits, f, indent=2)
    print(json.dumps(fits, indent=2))


def main():
    t0 = time.time()
    resume = "--resume" in sys.argv
    if resume and (DATA_DIR / "benchmarks.json").exists() and (DATA_DIR / "boundaries_gris.csv").exists() and (DATA_DIR / "boundaries_wais.csv").exists():
        print("RESUMING from completed benchmarks.json, boundaries_gris.csv, boundaries_wais.csv, bochow_comparison.csv", flush=True)
        bench = json.loads((DATA_DIR / "benchmarks.json").read_text())
        with open(DATA_DIR / "boundaries_gris.csv") as f:
            g_rows = [{k: (float(v) if k in ("T_c", "T_ref", "T_post", "P", "D_crit_15", "D_crit_Tc", "D_err_half", "slr_peak_50", "slr_peak_90", "frac_lo", "frac_hi") else v) for k, v in r.items()} for r in csv.DictReader(f)]
        with open(DATA_DIR / "boundaries_wais.csv") as f:
            w_rows = [{k: (float(v) if k in ("T_c", "T_ref", "T_post", "P", "D_crit_ref", "D_crit_Tc", "D_crit_15", "D_err_half", "slr_peak_50", "slr_peak_90", "frac_lo", "frac_hi") else v) for k, v in r.items()} for r in csv.DictReader(f)]
        gris_states = {}
        for name, p in {"G1_asym_pdd": default_G1_pism_like(), "G2_radial_debm": default_G2_yelmo_like()}.items():
            m = GrISModel(p); H0, b0 = m.spinup(0.5, 30000.0, 50.0); gris_states[name] = (m, H0, b0, m.volume_sle(H0, b0))
        wais_states = {}
        for name, p in make_wais_variants().items():
            m = WAISModel(p); st0 = m.spinup(0.0, 10000.0, 5.0); wais_states[name] = (m, st0, m.volume_sle(st0[0], st0[1], st0[2]))
        # Run shapes only (reuse bochow_comparison.csv if present)
        if not (DATA_DIR / "bochow_comparison.csv").exists():
            section_3_bochow_and_shapes(bench, gris_states, wais_states)
        else:
            print("\n[3b/6] Running trajectory-shape matrix only (reusing bochow_comparison.csv)...", flush=True)
            shapes = ["triangle_sym", "asym_fast_up", "asym_slow_up", "plateau", "raised_cosine", "exp_tail"]
            s_rows = []
            for name, T_ref, cases in [("G1_asym_pdd", 1.5, [(3.0, 0.5), (4.0, 0.5), (4.0, 1.5)]), ("G2_radial_debm", 1.5, [(4.0, 0.5)])]:
                m, H0, b0, v0 = gris_states[name]; tc = bench["tc_exact"][name]
                for P, T_post in cases:
                    for sh in shapes:
                        if sh == "exp_tail" and T_post >= T_ref:
                            continue
                        res = bisect_gris_Dcrit(m, H0, b0, v0, P, T_post, T_ref, shape=sh, t_total=40000.0, dt_ov=25.0, dt_tail=200.0, n_iter=9)
                        fn, ts = make_overshoot_fn(sh, P, res["D_crit"], T_post, T_ref, T_0=0.5, t_approach=50.0)
                        s_rows.append({"model": name, "P": P, "T_post": T_post, "T_ref": T_ref, "shape": sh,
                                       "D_crit_ref": round(res["D_crit"], 2), "D_crit_Tc": round(duration_above(fn, tc, ts + 200.0, 20000), 2),
                                       "deg_yr_Tc": round(degree_years_above(fn, tc, ts + 200.0, 20000), 1), "slr_peak_90": round(res["slr_peak_90"], 4), "status": res["status"]})
            for name, T_ref, cases in [("W2_modTc", 1.0, [(2.0, 0.5), (2.5, 0.5), (2.5, 1.0)])]:
                m, st0, v0 = wais_states[name]; tc = bench["tc_exact"][name]
                for P, T_post in cases:
                    for sh in shapes:
                        if sh == "exp_tail" and T_post >= T_ref:
                            continue
                        res = bisect_wais_Dcrit(m, st0, P, T_post, T_ref, shape=sh, t_total=10000.0, dt_ov=2.5, dt_tail=10.0, n_iter=9)
                        fn, ts = make_overshoot_fn(sh, P, res["D_crit"], T_post, T_ref, T_0=0.0, t_approach=20.0, t_return_min=20.0)
                        s_rows.append({"model": name, "P": P, "T_post": T_post, "T_ref": T_ref, "shape": sh,
                                       "D_crit_ref": round(res["D_crit"], 2), "D_crit_Tc": round(duration_above(fn, tc, ts + 200.0, 20000), 2),
                                       "deg_yr_Tc": round(degree_years_above(fn, tc, ts + 200.0, 20000), 1), "slr_peak_90": round(res["slr_peak_90"], 4), "status": res["status"]})
            write_csv(DATA_DIR / "shapes.csv", s_rows)
            print("  Saved shapes.csv", flush=True)
    else:
        bench, gris_states, wais_states = section_1_benchmarks()
        g_rows, w_rows = section_2_boundaries(bench, gris_states, wais_states)
        section_3_bochow_and_shapes(bench, gris_states, wais_states)
    section_4_sensitivities()
    section_5_convergence()
    section_6_scaling_fits(bench, g_rows, w_rows)
    print(f"\nALL DONE in {(time.time() - t0)/60.0:.2f} min.", flush=True)


if __name__ == "__main__":
    main()

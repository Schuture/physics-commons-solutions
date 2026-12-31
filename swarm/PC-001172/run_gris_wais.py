"""Reproducible end-to-end experiment suite for PC-001172.

Runs process-based 1D ice-sheet PDE simulations for both Greenland (GrIS:
G1_asym_pdd, G2_radial_debm) and West Antarctica / Amundsen Sea (WAIS:
W1_lowTc, W2_modTc, W2_cav), writing compact CSV/JSON outputs to data/.

Usage:
  export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
  python3 submission/run_gris_wais.py [--wais-only] [--tpost-above-tref-only] [--workers 2]
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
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


def read_csv_rows(path: Path, float_cols: tuple[str, ...] = ()) -> list[dict]:
    with open(path) as f:
        rows = []
        for r in csv.DictReader(f):
            out = {}
            for k, v in r.items():
                if k in float_cols:
                    out[k] = float(v) if v != "" else np.nan
                else:
                    out[k] = v
            rows.append(out)
        return rows


def run_gris_adaptive(m: GrISModel, H0: np.ndarray, b0: np.ndarray, T_func, t_settle: float, t_total: float, dt_ov: float = 20.0, dt_tail: float = 100.0) -> dict:
    """Two-stage step integration: fine dt during overshoot, coarser dt in post-overshoot tail."""
    H = H0.copy()
    b = b0.copy()
    v0 = m.volume_sle(H, b)
    v_min = v0
    t_min = 0.0
    t = 0.0
    t_fine_end = min(t_total, t_settle + 500.0)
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
    """Find critical overshoot control duration D_crit separating recovery from committed loss.

    When T_post <= T_ref, D_crit is the exact finite duration strictly above T_ref;
    when T_ref < T_post < P, D_crit is the nominal extrapolated base width at T_ref
    (cooling stops continuously at T_post, so time above T_c is D_crit*(P-T_c)/(P-T_ref)
    and finite time above T_post is D_crit*(P-T_post)/(P-T_ref) for linear triangles).
    """
    def eval_D(D: float) -> dict:
        fn, t_settle = make_overshoot_fn(shape, P, D, T_post, T_ref, T_0=T_0, t_approach=t_approach)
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


def run_wais_adaptive(m: WAISModel, st0, T_func, t_settle: float, t_total: float, dt_ov: float = 2.5, dt_tail: float = 10.0) -> dict:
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
                      t_total: float = 10000.0, dt_ov: float = 2.5, dt_tail: float = 10.0,
                      commit_frac: float = 0.5, D_lo: float = 5.0, D_hi: float = 6000.0,
                      n_iter: int = 11, T_0: float = 0.0, t_approach: float = 20.0) -> dict:
    """Find critical overshoot control duration D_crit (time above T_ref for T_post<=T_ref,
    or nominal extrapolated base width at T_ref when T_ref < T_post < P)."""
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
    """Recalibrated WAIS configurations with exact ALE h_g dx_g/dt mass budget and continuous water-loaded GIA."""
    return {
        "W1_lowTc": WAISParams(name="W1_lowTc", W_basin=1115e3, C_slide=5.0e6, b_sill_amp=760.0, shelf_F_scale=6.5, dt=5.0, nx=80, n_bed=300),
        "W2_modTc": WAISParams(name="W2_modTc", W_basin=1115e3, C_slide=6.2e6, b_sill_amp=790.0, shelf_F_scale=9.5, dt=5.0, nx=80, n_bed=300),
        "W2_cav":   WAISParams(name="W2_cav",   W_basin=1115e3, C_slide=6.2e6, b_sill_amp=790.0, shelf_F_scale=9.5,
                               cavity_jump_T=1.10, cavity_jump_dT=0.80, dt=5.0, nx=80, n_bed=300),
    }


# Top-level worker functions for clean multiprocessing across 2 CPU cores
def _wais_boundary_worker(args):
    name, params, st0, tc, T_ref_w, T_post, P = args
    m = WAISModel(params)
    res = bisect_wais_Dcrit(m, st0, P, T_post, T_ref_w, shape="triangle_sym",
                            t_total=10000.0, dt_ov=2.5, dt_tail=10.0, n_iter=9)
    D_ref = res["D_crit"]
    D_tc = D_ref * (P - tc) / (P - T_ref_w) if P > tc else 0.0
    D_15 = D_ref * (P - 1.5) / (P - T_ref_w) if P > 1.5 else 0.0
    return {
        "model": name, "T_c": tc, "T_ref": T_ref_w, "T_post": T_post, "P": P,
        "D_crit_ref": round(D_ref, 2), "D_crit_Tc": round(D_tc, 2), "D_crit_15": round(D_15, 2),
        "D_err_half": round(res.get("D_err_half", 0.0), 2), "status": res["status"],
        "slr_peak_50": round(res["slr_peak_50"], 4), "slr_peak_90": round(res["slr_peak_90"], 4),
        "frac_lo": round(res["frac_lo"], 4), "frac_hi": round(res["frac_hi"], 4),
    }


def _wais_shape_worker(args):
    name, params, st0, tc, T_ref, P, T_post, sh = args
    m = WAISModel(params)
    res = bisect_wais_Dcrit(m, st0, P, T_post, T_ref, shape=sh,
                            t_total=10000.0, dt_ov=2.5, dt_tail=10.0, n_iter=9)
    fn, ts = make_overshoot_fn(sh, P, res["D_crit"], T_post, T_ref, T_0=0.0, t_approach=20.0, t_return_min=20.0)
    dy = degree_years_above(fn, tc, ts + 200.0, 20000)
    d_tc = duration_above(fn, tc, ts + 200.0, 20000)
    return {
        "model": name, "P": P, "T_post": T_post, "T_ref": T_ref, "shape": sh,
        "D_crit_ref": round(res["D_crit"], 2), "D_crit_Tc": round(d_tc, 2),
        "deg_yr_Tc": round(dy, 1), "slr_peak_90": round(res["slr_peak_90"], 4), "status": res["status"],
    }


def _wais_sens_worker(args):
    label, kw, base_kw, st0_base_loaded = args
    kw_all = {**base_kw, **kw}
    m = WAISModel(WAISParams(name=label, **kw_all))
    if label == "tau_gia_inf_loaded":
        # Rigid bed frozen at baseline present-day isostatically loaded elevation
        st0 = (st0_base_loaded[0].copy(), float(st0_base_loaded[1]), st0_base_loaded[2].copy(), 0.0)
    else:
        st0 = m.spinup(0.0, 12000.0, 5.0)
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
    return {
        "variant": label, "V0_sle": round(v0, 3), "xg0_km": round(st0[1] / 1e3, 1), "T_c": round(tc, 3),
        "D_crit_P25_Tp05": round(dc, 1) if np.isfinite(dc) else "", "status": st,
    }


def _wais_conv_worker(args):
    nx, dt_ov, dt_tail, t_tot, n_bed, tag, base_kw = args
    dt_sp = min(10.0, max(1.25, 2.0 * dt_ov))
    m = WAISModel(WAISParams(name=tag, nx=nx, n_bed=n_bed, dt=dt_sp, **base_kw))
    st0 = m.spinup(0.0, 12000.0, dt_sp)
    v0 = m.volume_sle(st0[0], st0[1], st0[2])
    res = bisect_wais_Dcrit(m, st0, 2.5, 0.5, 1.0, t_total=t_tot, dt_ov=dt_ov, dt_tail=dt_tail, n_iter=10)
    return {
        "model": "W2_modTc", "tag": tag, "nx": nx, "dt_ov": dt_ov, "dt_tail": dt_tail, "t_total": t_tot, "extra": n_bed,
        "V0_sle": round(v0, 4), "D_crit": round(res["D_crit"], 2), "slr_peak_90": round(res["slr_peak_90"], 4),
    }


def section_1_benchmarks(wais_only: bool = False):
    print("\n[1/6] Running exact analytical benchmarks, mass conservation & hysteresis...", flush=True)
    if wais_only and (DATA_DIR / "benchmarks.json").exists():
        bench = json.loads((DATA_DIR / "benchmarks.json").read_text())
        bench["mismip"] = []
        gris_hyst_rows = [r for r in read_csv_rows(DATA_DIR / "hysteresis.csv") if r["model"].startswith("G")]
        gris_states = {}
    else:
        bench = {"vialov": [], "mismip": [], "mass_conservation": {}, "hysteresis": {}, "tc_exact": {}}
        gris_hyst_rows = []
        gris_states = {}

    if not wais_only:
        # 1a. Vialov (1958) convergence table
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
            print(f"  Vialov nx={nx:3d}: L_disc={L_disc/1e3:.2f}km err(Ldisc)={hmax_err:+.3f}% L2={l2_rel:.5f}", flush=True)

        # GrIS mass conservation
        mg1 = GrISModel(default_G1_pism_like())
        H0, b0 = mg1.spinup(0.5, 30000.0, 50.0)
        H2, b2 = H0.copy(), b0.copy()
        vs2 = mg1.raw_volume(H2)
        wet_res_max = 0.0
        for _ in range(100):
            H_prev, b_prev = H2.copy(), b2.copy()
            smb_prev = mg1.surface_mass_balance(H_prev, b_prev, 0.5)
            H2, b2, sv, cv = mg1.step(H_prev, b_prev, 0.5, 50.0)
            wet = (H2 > 0.0) & (~mg1.ocean_mask)
            dV_wet = float(np.sum(mg1.area[wet] * (H2[wet] - H_prev[wet])))
            smb_wet = float(np.sum(mg1.area[wet] * smb_prev[wet]) * 50.0)
            F_end = mg1._edge_flux(H2, b_prev)
            flux_out = 0.0
            for i in range(mg1.nx - 1):
                if wet[i] and not wet[i + 1]:
                    flux_out += float(F_end[i]) * 50.0
                elif wet[i + 1] and not wet[i]:
                    flux_out -= float(F_end[i]) * 50.0
            wet_res_max = max(wet_res_max, abs(dV_wet - (smb_wet - flux_out)) / max(vs2, 1.0))
        ve2 = mg1.raw_volume(H2)
        bench["mass_conservation"]["gris_wet_step_max_rel_err"] = float(wet_res_max)
        bench["mass_conservation"]["gris_steady_dV_over_V"] = float(abs(ve2 - vs2) / vs2)
        bench["mass_conservation"]["gris_retreat_note"] = "Semismooth Newton solves obstacle problem H>=0 strictly conserving flux across all wet cells; dry coastal cells with H=0 and SMB<0 are clamped by complementarity."

        # GrIS hysteresis & exact T_c
        gris_models = {"G1_asym_pdd": default_G1_pism_like(), "G2_radial_debm": default_G2_yelmo_like()}
        for name, p in gris_models.items():
            m = GrISModel(p)
            H0, b0 = m.spinup(0.5, 30000.0, 50.0)
            v0 = m.volume_sle(H0, b0)
            gris_states[name] = (m, H0, b0, v0)
            for T in [0.0, 0.5, 1.0, 1.4, 1.7, 1.9, 2.0, 2.1, 2.2, 2.4, 2.8, 3.5]:
                rw = run_gris_adaptive(m, H0, b0, lambda _t, T=T: T, 0.0, 40000.0, 50.0, 200.0)
                rc = run_gris_adaptive(m, np.zeros_like(H0), m.b_free.copy(), lambda _t, T=T: T, 0.0, 40000.0, 50.0, 200.0)
                gris_hyst_rows.append({"model": name, "T_PI": T, "frac_warm": round(rw["v_end"] / v0, 4), "frac_cool": round(rc["v_end"] / v0, 4),
                                       "v_warm_sle": round(rw["v_end"], 4), "v_cool_sle": round(rc["v_end"], 4)})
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
            print(f"  {name}: V0={v0:.3f} m SLE, T_c={tc:.4f} C", flush=True)

    # 1b. MISMIP EXP 1 (Schoof 2007) convergence table with coupled ALE solver
    for nx in [40, 80, 160, 320]:
        pm = WAISParams(linear_bed=True, L_max=1500e3, x_g_init=900e3, x_g_max=1450e3,
                        a_0=0.3, gamma_acc=0.0, theta_min=1.0, theta_cap=1.0, tau_gia=np.inf, dt=25.0, nx=nx)
        mm = WAISModel(pm)
        xg_ex = brentq(lambda x: schoof_flux(float(mm.flotation_h(pm.linear_b0 + pm.linear_slope * x)), 1.0, pm) * SEC_PER_YR - 0.3 * x, 700e3, 1450e3)
        st = mm.spinup(gmt_pi=0.0, total_yr=25000.0, dt=25.0)
        err_pct = 100.0 * (st[1] - xg_ex) / xg_ex
        bench["mismip"].append({"nx": nx, "xg_num_km": round(float(st[1] / 1e3), 3), "xg_exact_km": round(float(xg_ex / 1e3), 3), "err_pct": round(float(err_pct), 4)})
        print(f"  MISMIP nx={nx:3d}: xg={st[1]/1e3:.3f} vs {xg_ex/1e3:.3f} km ({err_pct:+.4f}%)", flush=True)

    # 1c. WAIS exact moving-grounding-line mass conservation checks (INCLUDING h_g dx_g/dt!)
    w2p = make_wais_variants()["W2_modTc"]
    mw2 = WAISModel(w2p)
    stw = mw2.spinup(0.0, 12000.0, 5.0)
    # Test A: 5 kyr sub-critical transient at T=0.5 C
    hc, xg, bb, Toc = stw[0].copy(), float(stw[1]), stw[2].copy(), float(stw[3])
    vw0 = float(xg * np.sum(hc) * mw2.ds)
    xg_start_mild = xg
    budget_mild = 0.0
    hg_dxg_mild = 0.0
    for _ in range(1000):
        hc, xg, bb, Toc, _, _ = mw2.step(hc, xg, bb, Toc, 0.5, 5.0)
        budget_mild += mw2.last_step_budget
        hg_dxg_mild += mw2.last_step_hg_dxg
    vw1 = float(xg * np.sum(hc) * mw2.ds)
    xg_end_mild = xg
    w_mild_rel_err = abs((vw1 - vw0) - budget_mild) / max(vw0, 1.0)
    w_mild_no_hg_err = abs((vw1 - vw0) - (budget_mild - hg_dxg_mild)) / max(vw0, 1.0)

    # Test B: 2 kyr active runaway MISI retreat at T=2.0 C (xg retreats ~400 km; h_g*dx_g is ~61% of dV!)
    hc, xg, bb, Toc = stw[0].copy(), float(stw[1]), stw[2].copy(), float(stw[3])
    vw0_r = float(xg * np.sum(hc) * mw2.ds)
    xg_start_r = xg
    budget_r = 0.0
    hg_dxg_r = 0.0
    for _ in range(400):
        hc, xg, bb, Toc, _, _ = mw2.step(hc, xg, bb, Toc, 2.0, 5.0)
        budget_r += mw2.last_step_budget
        hg_dxg_r += mw2.last_step_hg_dxg
    vw1_r = float(xg * np.sum(hc) * mw2.ds)
    w_retreat_rel_err = abs((vw1_r - vw0_r) - budget_r) / max(vw0_r, 1.0)
    w_retreat_no_hg_err = abs((vw1_r - vw0_r) - (budget_r - hg_dxg_r)) / max(vw0_r, 1.0)

    bench["mass_conservation"].update({
        "wais_5kyr_rel_err": float(w_mild_rel_err),
        "wais_5kyr_without_hg_dxg_rel_err": float(w_mild_no_hg_err),
        "wais_5kyr_xg_km": [round(xg_start_mild / 1e3, 2), round(xg_end_mild / 1e3, 2)],
        "wais_retreat_2kyr_rel_err": float(w_retreat_rel_err),
        "wais_retreat_2kyr_without_hg_dxg_rel_err": float(w_retreat_no_hg_err),
        "wais_retreat_2kyr_xg_km": [round(xg_start_r / 1e3, 2), round(xg / 1e3, 2)],
        "wais_retreat_hg_dxg_frac_of_dV": round(float(hg_dxg_r / (vw1_r - vw0_r)), 4),
        "wais_budget_note": "Coupled ALE finite-volume solver enforces exact moving-boundary budget dV = (a*x_g - q_g)*dt + h_g*dx_g to Newton tolerance across both mild transients and ~400 km runaway MISI collapse.",
    })
    print(f"  WAIS mass conservation (with h_g dx_g/dt): 5kyr mild = {w_mild_rel_err:.2e} (no_hg={w_mild_no_hg_err:.2e}) | 2kyr retreat ({xg_start_r/1e3:.0f}->{xg/1e3:.0f} km) = {w_retreat_rel_err:.2e} (no_hg={w_retreat_no_hg_err:.2e})", flush=True)

    # 1d. WAIS hysteresis & exact T_c
    wais_vars = make_wais_variants()
    wais_states = {}
    wais_hyst_rows = []
    for name, p in wais_vars.items():
        m = WAISModel(p)
        st0 = m.spinup(0.0, 12000.0, 5.0)
        v0 = m.volume_sle(st0[0], st0[1], st0[2])
        wais_states[name] = (m, st0, v0)
        hc_r, xg_r, bb_r, tc_r = st0[0].copy(), float(st0[1]), st0[2].copy(), float(st0[3])
        for _ in range(1200):
            hc_r, xg_r, bb_r, tc_r, _, _ = m.step(hc_r, xg_r, bb_r, tc_r, 2.5, 5.0)
        st_ret = (hc_r, xg_r, bb_r, tc_r)
        for T in [-0.5, 0.0, 0.4, 0.6, 0.7, 0.8, 1.0, 1.15, 1.25, 1.35, 1.5, 2.0]:
            rw = run_wais_adaptive(m, st0, lambda _t, T=T: T, 0.0, 10000.0, 5.0, 10.0)
            rc = run_wais_adaptive(m, st_ret, lambda _t, T=T: T, 0.0, 12000.0, 5.0, 10.0)
            wais_hyst_rows.append({"model": name, "T_PI": T, "frac_warm": round(rw["v_end"] / v0, 4), "frac_cool": round(rc["v_end"] / v0, 4),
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
        print(f"  {name}: V0={v0:.4f} m SLE, xg0={st0[1]/1e3:.2f} km, T_c={tc:.4f} C", flush=True)

    write_csv(DATA_DIR / "hysteresis.csv", gris_hyst_rows + wais_hyst_rows)
    with open(DATA_DIR / "benchmarks.json", "w") as f:
        json.dump(bench, f, indent=2)
    return bench, gris_states, wais_states


def section_2_boundaries(bench, gris_states, wais_states, wais_only: bool = False, workers: int = 1):
    print("\n[2/6] Mapping 3D (P, D, T_post) commitment boundaries...", flush=True)
    if wais_only and (DATA_DIR / "boundaries_gris.csv").exists():
        g_rows = read_csv_rows(DATA_DIR / "boundaries_gris.csv",
                               ("T_c", "T_ref", "T_post", "P", "D_crit_15", "D_crit_Tc", "D_err_half", "slr_peak_50", "slr_peak_90", "frac_lo", "frac_hi"))
        print("  Reusing existing boundaries_gris.csv (GrIS model unchanged)", flush=True)
    else:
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

    # WAIS boundaries
    specs_w = {
        "W1_lowTc": (0.7, [0.0, 0.35, 0.6], [0.9, 1.2, 1.6, 2.2, 3.0, 4.0]),
        "W2_modTc": (1.0, [0.0, 0.5, 0.9, 1.15], [1.5, 1.8, 2.2, 2.8, 3.8, 5.0]),
        "W2_cav":   (1.0, [0.0, 0.5, 0.9], [1.4, 1.8, 2.5, 3.8]),
    }
    wais_vars = make_wais_variants()
    jobs = []
    for name, (T_ref_w, T_posts, Ps) in specs_w.items():
        _, st0, _ = wais_states[name]
        tc = bench["tc_exact"][name]
        for T_post in T_posts:
            if T_post >= tc - 0.03:
                continue
            for P in Ps:
                if P <= max(tc, T_ref_w) + 0.03:
                    continue
                jobs.append((name, wais_vars[name], st0, tc, T_ref_w, T_post, P))

    t0 = time.time()
    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            w_rows = list(ex.map(_wais_boundary_worker, jobs))
    else:
        w_rows = [_wais_boundary_worker(j) for j in jobs]
    write_csv(DATA_DIR / "boundaries_wais.csv", w_rows)
    print(f"  Completed {len(w_rows)} WAIS boundary points in {(time.time()-t0)/60.0:.2f} min", flush=True)
    return g_rows, w_rows


def section_3_bochow_and_shapes(bench, gris_states, wais_states, wais_only: bool = False, workers: int = 1):
    print("\n[3/6] Running Bochow (2023) comparison & trajectory-shape matrix...", flush=True)
    shapes = ["triangle_sym", "asym_fast_up", "asym_slow_up", "plateau", "raised_cosine", "exp_tail"]
    if wais_only and (DATA_DIR / "shapes.csv").exists():
        gris_shape_rows = [r for r in read_csv_rows(DATA_DIR / "shapes.csv") if r["model"].startswith("G")]
        print("  Reusing existing bochow_comparison.csv and GrIS rows of shapes.csv", flush=True)
    else:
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

        gris_shape_rows = []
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
                    gris_shape_rows.append({
                        "model": name, "P": P, "T_post": T_post, "T_ref": T_ref, "shape": sh,
                        "D_crit_ref": round(res["D_crit"], 2), "D_crit_Tc": round(duration_above(fn, tc, ts + 200.0, 20000), 2),
                        "deg_yr_Tc": round(degree_years_above(fn, tc, ts + 200.0, 20000), 1), "slr_peak_90": round(res["slr_peak_90"], 4), "status": res["status"],
                    })

    # WAIS shape matrix
    wais_vars = make_wais_variants()
    s_jobs = []
    for name, T_ref, cases in [("W2_modTc", 1.0, [(2.0, 0.5), (2.5, 0.5), (2.5, 1.0)])]:
        _, st0, _ = wais_states[name]
        tc = bench["tc_exact"][name]
        for P, T_post in cases:
            for sh in shapes:
                if sh == "exp_tail" and T_post >= T_ref:
                    continue
                s_jobs.append((name, wais_vars[name], st0, tc, T_ref, P, T_post, sh))

    t0 = time.time()
    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            wais_shape_rows = list(ex.map(_wais_shape_worker, s_jobs))
    else:
        wais_shape_rows = [_wais_shape_worker(j) for j in s_jobs]
    write_csv(DATA_DIR / "shapes.csv", gris_shape_rows + wais_shape_rows)
    print(f"  Completed {len(wais_shape_rows)} WAIS shape runs in {(time.time()-t0)/60.0:.2f} min", flush=True)


def section_4_sensitivities(wais_only: bool = False, workers: int = 1):
    print("\n[4/6] Running physical-response sensitivity sweeps...", flush=True)
    if not wais_only:
        gs_rows = []
        variants_g = [
            ("baseline", {}), ("tau_gia_0", {"tau_gia": 0.0}), ("tau_gia_1kyr", {"tau_gia": 1000.0}),
            ("tau_gia_10kyr", {"tau_gia": 10000.0}), ("tau_gia_inf_rigid", {"tau_gia": np.inf}),
            ("gammaP_0pct", {"gamma_P": 0.0}), ("gammaP_7pct", {"gamma_P": float(np.log(1.07))}),
            ("albedo_off_fi3", {"f_ice": 3.0e-3}), ("albedo_high_fi105", {"f_ice": 10.5e-3}),
            ("amp_jja_1.00", {"amp_jja": 1.00}), ("amp_jja_1.45", {"amp_jja": 1.45}),
            ("lapse_5.0", {"lapse_rate": 5.0e-3}), ("lapse_7.0", {"lapse_rate": 7.0e-3}),
            ("E_sia_1.0", {"E_sia": 1.0}), ("E_sia_6.0", {"E_sia": 6.0}),
        ]
        for label, kw in variants_g:
            p = default_G1_pism_like(**kw)
            m = GrISModel(p)
            H0, b0 = m.spinup(0.5, 30000.0, 50.0)
            v0 = m.volume_sle(H0, b0)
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
            if 4.0 > tc + 0.1 and tc > 0.65:
                res = bisect_gris_Dcrit(m, H0, b0, v0, 4.0, 0.5, 1.5, t_total=40000.0, dt_ov=25.0, dt_tail=200.0, n_iter=9)
                dc, st = res["D_crit"], res["status"]
            else:
                dc, st = np.nan, "tc_out_of_range"
            gs_rows.append({"variant": label, "V0_sle": round(v0, 3), "T_c": round(tc, 3), "D_crit_P4_Tp05": round(dc, 1) if np.isfinite(dc) else "", "status": st})
        write_csv(DATA_DIR / "sensitivities_gris.csv", gs_rows)
    else:
        print("  Reusing existing sensitivities_gris.csv", flush=True)

    # WAIS W2_modTc physical parameter sensitivities at (P=2.5, T_post=0.5, T_ref=1.0)
    base_kw = dict(W_basin=1115e3, shelf_F_scale=9.5, C_slide=6.2e6, b_sill_amp=790.0, dt=5.0, nx=80, n_bed=300)
    m_base = WAISModel(WAISParams(name="baseline", **base_kw))
    st0_base = m_base.spinup(0.0, 12000.0, 5.0)
    variants_w = [
        ("baseline", {}),
        ("tau_oc_0yr", {"tau_oc": 0.0}),
        ("tau_oc_20yr", {"tau_oc": 20.0}),
        ("tau_oc_100yr", {"tau_oc": 100.0}),
        ("tau_oc_200yr", {"tau_oc": 200.0}),
        ("tau_gia_250yr", {"tau_gia": 250.0}),
        ("tau_gia_1000yr", {"tau_gia": 1000.0}),
        ("tau_gia_5000yr", {"tau_gia": 5000.0}),
        ("tau_gia_inf_loaded", {"tau_gia": np.inf}),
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
    jobs = [(lbl, kw, base_kw, st0_base) for lbl, kw in variants_w]
    t0 = time.time()
    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            ws_rows = list(ex.map(_wais_sens_worker, jobs))
    else:
        ws_rows = [_wais_sens_worker(j) for j in jobs]
    for r in ws_rows:
        print(f"  WAIS {r['variant']:20s}: V0={r['V0_sle']:.3f} xg0={r['xg0_km']:.1f} Tc={r['T_c']:.3f} D_crit={r['D_crit_P25_Tp05']} [{r['status']}]", flush=True)
    write_csv(DATA_DIR / "sensitivities_wais.csv", ws_rows)
    print(f"  Completed WAIS sensitivities in {(time.time()-t0)/60.0:.2f} min", flush=True)


def section_5_convergence(wais_only: bool = False, workers: int = 1):
    print("\n[5/6] Running convergence tables (joint nx + n_bed + dt refinement for WAIS)...", flush=True)
    if wais_only and (DATA_DIR / "convergence.csv").exists():
        g_conv = [r for r in read_csv_rows(DATA_DIR / "convergence.csv") if r["model"].startswith("G")]
        print("  Reusing existing GrIS rows of convergence.csv", flush=True)
    else:
        g_conv = []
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
            g_conv.append({"model": "G1_asym_pdd", "tag": tag, "nx": nx, "dt_ov": dt_ov, "dt_tail": dt_tail, "t_total": t_tot, "extra": n_seas,
                           "V0_sle": round(v0, 4), "D_crit": round(res["D_crit"], 2), "slr_peak_90": round(res["slr_peak_90"], 4)})

    # WAIS W2_modTc at (P=2.5, T_post=0.5, T_ref=1.0): refine nx, n_bed, and dt TOGETHER + horizon & isolated n_bed checks
    base_kw = dict(W_basin=1115e3, shelf_F_scale=9.5, C_slide=6.2e6, b_sill_amp=790.0)
    w_specs = [
        (40,  5.0,   20.0, 10000.0, 150, "coarse"),
        (80,  2.5,   10.0, 10000.0, 300, "relied"),
        (160, 1.25,   5.0, 10000.0, 600, "refined_1"),
        (240, 0.625,  2.5, 10000.0, 900, "refined_2_beyond"),
        (80,  2.5,   10.0,  6000.0, 300, "horizon_6kyr"),
        (80,  2.5,   10.0, 20000.0, 300, "horizon_20kyr"),
        (80,  2.5,   10.0, 10000.0, 150, "n_bed_150"),
        (80,  2.5,   10.0, 10000.0, 600, "n_bed_600"),
    ]
    jobs = [(nx, dto, dtt, ttot, nb, tag, base_kw) for nx, dto, dtt, ttot, nb, tag in w_specs]
    t0 = time.time()
    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            w_conv = list(ex.map(_wais_conv_worker, jobs))
    else:
        w_conv = [_wais_conv_worker(j) for j in jobs]
    for r in w_conv:
        print(f"  WAIS {r['tag']:18s}: nx={r['nx']:3d} nb={r['extra']:3d} dt={r['dt_ov']}/{r['dt_tail']} -> V0={r['V0_sle']:.4f} D_crit={r['D_crit']:.2f} yr slr90={r['slr_peak_90']:.4f}", flush=True)
    write_csv(DATA_DIR / "convergence.csv", g_conv + w_conv)
    print(f"  Completed WAIS convergence in {(time.time()-t0)/60.0:.2f} min", flush=True)


def section_6_scaling_fits(bench, g_rows, w_rows):
    print("\n[6/6] Fitting power-law scaling exponents under BOTH D_crit(T_c) and D_crit(T_ref)...", flush=True)
    fits = {}

    def fit_both(rows, d_tc_key: str, d_ref_key: str, T_post_val: float):
        sub = [r for r in rows if abs(r["T_post"] - T_post_val) < 1e-6 and r["status"] == "bracketed" and r[d_tc_key] > 0 and r[d_ref_key] > 0]
        if len(sub) < 3:
            return None
        dP = np.array([r["P"] - r["T_c"] for r in sub])
        D_tc = np.array([r[d_tc_key] for r in sub])
        D_ref = np.array([r[d_ref_key] for r in sub])
        T_ref_val = float(sub[0]["T_ref"])
        order = np.argsort(dP)
        dP, D_tc, D_ref = dP[order], D_tc[order], D_ref[order]
        Ps_ord = np.array([r["P"] for r in sub])[order]
        near = dP <= 1.2
        far = dP >= 1.5

        def _fit(y):
            sl, ic = np.polyfit(np.log(dP), np.log(y), 1)
            sn = float(np.polyfit(np.log(dP[near]), np.log(y[near]), 1)[0]) if near.sum() >= 2 else None
            sf = float(np.polyfit(np.log(dP[far]), np.log(y[far]), 1)[0]) if far.sum() >= 2 else None
            return (
                round(float(-sl), 3),
                round(float(np.exp(ic)), 1),
                round(-sn, 3) if sn is not None else None,
                round(-sf, 3) if sf is not None else None,
                [round(float(y.min()), 1), round(float(y.max()), 1)],
            )

        b_all_tc, c_tc, b_near_tc, b_far_tc, rng_tc = _fit(D_tc)
        b_all_ref, c_ref, b_near_ref, b_far_ref, rng_ref = _fit(D_ref)
        tpost_gt_tref = T_post_val > T_ref_val + 1e-9
        out = {
            "n": int(len(sub)),
            "T_c": round(float(sub[0]["T_c"]), 4),
            "T_ref": round(T_ref_val, 4),
            "D_ref_meaning": (
                "nominal_extrapolated_base_at_T_ref (T_post > T_ref; actual time above T_ref is infinite)"
                if tpost_gt_tref else "exact_time_above_T_ref"
            ),
            "fold_law_beta_ref": 0.5,
            "dP_range": [round(float(dP.min()), 3), round(float(dP.max()), 3)],
            # Fits against D_crit(T_c) (exact finite time strictly above T_c)
            "beta_all": b_all_tc,
            "prefactor_C": c_tc,
            "beta_near_dP_le_1.2": b_near_tc,
            "beta_far_dP_ge_1.5": b_far_tc,
            "D_Tc_range": rng_tc,
            # Fits against D_crit(T_ref) (exact time above T_ref for T_post<=T_ref; nominal base width D for T_post>T_ref)
            "beta_all_ref": b_all_ref,
            "prefactor_C_ref": c_ref,
            "beta_near_ref_dP_le_1.2": b_near_ref,
            "beta_far_ref_dP_ge_1.5": b_far_ref,
            "D_ref_range": rng_ref,
        }
        if tpost_gt_tref:
            D_tp = D_ref * (Ps_ord - T_post_val) / (Ps_ord - T_ref_val)
            b_all_tp, c_tp, b_near_tp, b_far_tp, rng_tp = _fit(D_tp)
            out.update({
                "beta_all_Tpost": b_all_tp,
                "prefactor_C_Tpost": c_tp,
                "beta_near_Tpost_dP_le_1.2": b_near_tp,
                "beta_far_Tpost_dP_ge_1.5": b_far_tp,
                "D_Tpost_range": rng_tp,
            })
        return out

    for name in ("G1_asym_pdd", "G2_radial_debm"):
        sub_m = [r for r in g_rows if r["model"] == name]
        fits[name] = {f"T_post_{tp}": fit_both(sub_m, "D_crit_Tc", "D_crit_15", tp) for tp in sorted(set(r["T_post"] for r in sub_m))}
    for name in ("W1_lowTc", "W2_modTc", "W2_cav"):
        sub_m = [r for r in w_rows if r["model"] == name]
        fits[name] = {f"T_post_{tp}": fit_both(sub_m, "D_crit_Tc", "D_crit_ref", tp) for tp in sorted(set(r["T_post"] for r in sub_m))}

    with open(DATA_DIR / "scaling_fits.json", "w") as f:
        json.dump(fits, f, indent=2)
    print(json.dumps(fits, indent=2), flush=True)


def rerun_tpost_above_tref_rows(workers: int = 1):
    """Rerun only boundary rows with T_post > T_ref (G1 T_post=1.8, W2 T_post=1.15) and refit scaling exponents."""
    print("\n[Targeted rerun] Updating T_post > T_ref rows in boundaries_gris.csv and boundaries_wais.csv...", flush=True)
    bench = json.loads((DATA_DIR / "benchmarks.json").read_text())
    g_cols = ("T_c", "T_ref", "T_post", "P", "D_crit_15", "D_crit_Tc", "D_err_half", "slr_peak_50", "slr_peak_90", "frac_lo", "frac_hi")
    w_cols = ("T_c", "T_ref", "T_post", "P", "D_crit_ref", "D_crit_Tc", "D_crit_15", "D_err_half", "slr_peak_50", "slr_peak_90", "frac_lo", "frac_hi")
    g_rows = read_csv_rows(DATA_DIR / "boundaries_gris.csv", g_cols)
    w_rows = read_csv_rows(DATA_DIR / "boundaries_wais.csv", w_cols)

    # GrIS rows with T_post > T_ref
    g_affected = [i for i, r in enumerate(g_rows) if r["T_post"] > r["T_ref"] + 1e-9]
    if g_affected:
        m_g1 = GrISModel(default_G1_pism_like())
        H0, b0 = m_g1.spinup(0.5, 30000.0, 50.0)
        v0 = m_g1.volume_sle(H0, b0)
        tc_g1 = bench["tc_exact"]["G1_asym_pdd"]
        for idx in g_affected:
            r = g_rows[idx]
            assert r["model"] == "G1_asym_pdd"
            P, T_post, T_ref_g = r["P"], r["T_post"], r["T_ref"]
            res = bisect_gris_Dcrit(m_g1, H0, b0, v0, P, T_post, T_ref_g, shape="triangle_sym",
                                    t_total=40000.0, dt_ov=25.0, dt_tail=200.0, n_iter=9)
            D_15 = res["D_crit"]
            D_tc = D_15 * (P - tc_g1) / (P - T_ref_g) if P > tc_g1 else 0.0
            g_rows[idx] = {
                "model": r["model"], "T_c": tc_g1, "T_ref": T_ref_g, "T_post": T_post, "P": P,
                "D_crit_15": round(D_15, 2), "D_crit_Tc": round(D_tc, 2),
                "D_err_half": round(res.get("D_err_half", 0.0), 2), "status": res["status"],
                "slr_peak_50": round(res["slr_peak_50"], 4), "slr_peak_90": round(res["slr_peak_90"], 4),
                "frac_lo": round(res["frac_lo"], 4), "frac_hi": round(res["frac_hi"], 4),
            }
            print(f"  Updated G1 T_post={T_post} P={P}: D_15={g_rows[idx]['D_crit_15']} D_Tc={g_rows[idx]['D_crit_Tc']}", flush=True)
        write_csv(DATA_DIR / "boundaries_gris.csv", g_rows)

    # WAIS rows with T_post > T_ref
    w_affected = [i for i, r in enumerate(w_rows) if r["T_post"] > r["T_ref"] + 1e-9]
    if w_affected:
        w2p = make_wais_variants()["W2_modTc"]
        m_w2 = WAISModel(w2p)
        st0 = m_w2.spinup(0.0, 12000.0, 5.0)
        tc_w2 = bench["tc_exact"]["W2_modTc"]
        jobs = []
        for idx in w_affected:
            r = w_rows[idx]
            assert r["model"] == "W2_modTc"
            jobs.append((r["model"], w2p, st0, tc_w2, r["T_ref"], r["T_post"], r["P"]))
        if workers > 1:
            with ProcessPoolExecutor(max_workers=workers) as ex:
                updated = list(ex.map(_wais_boundary_worker, jobs))
        else:
            updated = [_wais_boundary_worker(j) for j in jobs]
        for idx, nr in zip(w_affected, updated):
            w_rows[idx] = nr
            print(f"  Updated W2 T_post={nr['T_post']} P={nr['P']}: D_ref={nr['D_crit_ref']} D_Tc={nr['D_crit_Tc']}", flush=True)
        write_csv(DATA_DIR / "boundaries_wais.csv", w_rows)

    section_6_scaling_fits(bench, g_rows, w_rows)


def main():
    parser = argparse.ArgumentParser(description="Run PC-001172 GrIS and WAIS overshoot experiments.")
    parser.add_argument("--wais-only", action="store_true", help="Rerun all WAIS sections + scaling fits, reusing existing GrIS outputs.")
    parser.add_argument("--tpost-above-tref-only", action="store_true", help="Rerun only boundary rows with T_post > T_ref and refit scaling exponents.")
    parser.add_argument("--from-section", type=int, default=1, help="Start at section N (1..6), loading earlier outputs from data/.")
    parser.add_argument("--workers", type=int, default=1, help="Number of worker processes for WAIS sweeps (<=2).")
    args = parser.parse_args()

    t0 = time.time()
    if args.tpost_above_tref_only:
        rerun_tpost_above_tref_rows(workers=args.workers)
        print(f"\nALL DONE in {(time.time() - t0)/60.0:.2f} min.", flush=True)
        return
    if args.from_section <= 1:
        bench, gris_states, wais_states = section_1_benchmarks(wais_only=args.wais_only)
    else:
        bench = json.loads((DATA_DIR / "benchmarks.json").read_text())
        gris_states, wais_states = {}, {}
        if args.from_section <= 3:
            if not args.wais_only:
                for name, p in {"G1_asym_pdd": default_G1_pism_like(), "G2_radial_debm": default_G2_yelmo_like()}.items():
                    m = GrISModel(p)
                    H0, b0 = m.spinup(0.5, 30000.0, 50.0)
                    gris_states[name] = (m, H0, b0, m.volume_sle(H0, b0))
            for name, p in make_wais_variants().items():
                m = WAISModel(p)
                st0 = m.spinup(0.0, 12000.0, 5.0)
                wais_states[name] = (m, st0, m.volume_sle(st0[0], st0[1], st0[2]))
    if args.from_section <= 2:
        g_rows, w_rows = section_2_boundaries(bench, gris_states, wais_states, wais_only=args.wais_only, workers=args.workers)
    else:
        g_rows = read_csv_rows(DATA_DIR / "boundaries_gris.csv",
                               ("T_c", "T_ref", "T_post", "P", "D_crit_15", "D_crit_Tc", "D_err_half", "slr_peak_50", "slr_peak_90", "frac_lo", "frac_hi"))
        w_rows = read_csv_rows(DATA_DIR / "boundaries_wais.csv",
                               ("T_c", "T_ref", "T_post", "P", "D_crit_ref", "D_crit_Tc", "D_crit_15", "D_err_half", "slr_peak_50", "slr_peak_90", "frac_lo", "frac_hi"))
    if args.from_section <= 3:
        section_3_bochow_and_shapes(bench, gris_states, wais_states, wais_only=args.wais_only, workers=args.workers)
    if args.from_section <= 4:
        section_4_sensitivities(wais_only=args.wais_only, workers=args.workers)
    if args.from_section <= 5:
        section_5_convergence(wais_only=args.wais_only, workers=args.workers)
    section_6_scaling_fits(bench, g_rows, w_rows)
    print(f"\nALL DONE in {(time.time() - t0)/60.0:.2f} min.", flush=True)


if __name__ == "__main__":
    main()

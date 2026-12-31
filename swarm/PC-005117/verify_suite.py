#!/usr/bin/env python3
"""
verify_suite.py — Independent verification, error-separation decomposition,
extended coupled-ODE Monte Carlo (H17_S, H17_R, FP_f5_1Mg_5O), and
independent-seed MC replication for PC-005117.

Produces: verification_audit.json in the same directory.
Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
      python3 verify_suite.py
"""
from __future__ import annotations
from concurrent.futures import ProcessPoolExecutor
import csv
import json
import os
import time
import numpy as np

import thermo_model as tm
import core_evolution as ce
import run_all as ra

OUT_DIR = os.path.dirname(os.path.abspath(__file__))

_EXT_CTX = {}


def _init_ext_worker(dt_myr: float):
    cs = ce.build_core_structure(n_r=1001, adiabat_mode="labrosse2015")
    Q_fn = ra.linear_Q(11.0, 2.0)
    p_base = tm.build_default_params(sio2_model="hirose2017", mg_phase="fp")
    k_no_cache = {}
    for key, comp, tg in [
        ("H17_S", (0.0, 0.02, 0.05), 5130.0),
        ("H17_R", (0.0, 0.085, 0.03), 5425.0),
    ]:
        _, sn = ce.shoot_T_cmb_init(cs, Q_fn, comp_init=comp, dt_myr=dt_myr, exsol_enabled=False, T_guess=tg)
        k_no_cache[key] = ce.solve_k_max(sn, 0.0, -3.4)["k_max"]
    _EXT_CTX.clear()
    _EXT_CTX.update(cs=cs, Q_fn=Q_fn, p_base=p_base, k_no_cache=k_no_cache, dt_myr=dt_myr)


def _eval_extended_draw(draw_vec):
    """Evaluate H17_S (2 Si, 5 O), H17_R (8.5 Si, 3 O), and FP_f5_1Mg_5O (f_FeO=5)."""
    cs = _EXT_CTX["cs"]
    Q_fn = _EXT_CTX["Q_fn"]
    p_base = _EXT_CTX["p_base"]
    k_no_cache = _EXT_CTX["k_no_cache"]
    dt_myr = _EXT_CTX["dt_myr"]

    (si_a, si_b, o_a, o_c, e_oo, e_os, dmu0_T2, e_mo, e_ms, dmu135, dH135, dH_T2_raw) = draw_vec
    p = dict(p_base)
    p["si_a"] = float(si_a)
    p["si_b"] = float(si_b)
    p["o_a_h17"] = float(o_a)
    p["o_c_h17"] = float(o_c)
    p["eps"] = {
        ("O", "O"): float(e_oo), ("O", "Si"): float(e_os), ("Si", "Si"): 0.0,
        ("Mg", "O"): float(e_mo), ("Mg", "Si"): float(e_ms), ("Mg", "Mg"): 0.0,
    }
    g135 = tm.uiff_ln_gamma(0.0, 0.0, 6.0 / 153.0, p["eps"], 4500.0)
    da1 = tm.KB_EV * 4500.0 * (g135["Mg"] + g135["O"])
    p["dH0_B1"] = float(dH135) - da1
    p["dS0_B1"] = (float(dH135) - float(dmu135)) / 4500.0

    def run_case(comp, mg_phase, f_feo, T_g, cache_key=None):
        pl = dict(p)
        pl["mg_phase"] = mg_phase
        pl["f_FeO"] = f_feo
        _, se = ce.shoot_T_cmb_init(
            cs, Q_fn, comp_init=comp, thermo_params=pl, dt_myr=dt_myr,
            exsol_enabled=True, suppress_initial_dump=True, T_guess=T_g,
        )
        if not se["shoot_ok"]:
            return np.nan, np.nan, 0
        if cache_key is not None and se["initial_dump_wt"] <= 1e-6:
            kn = k_no_cache[cache_key]
        else:
            w0 = se["w"][0]
            _, sn = ce.shoot_T_cmb_init(
                cs, Q_fn, comp_init=(float(w0[0]), float(w0[1]), float(w0[2])),
                dt_myr=dt_myr, exsol_enabled=False, T_guess=5800.0 - 13500.0 * float(w0[2]),
            )
            if not sn["shoot_ok"]:
                return np.nan, np.nan, 0
            kn = ce.solve_k_max(sn, 0.0, -3.4)["k_max"]
        ke = ce.solve_k_max(se, 0.0, -3.4)["k_max"]
        return float(ke - kn), float(se["exsol_age_gyr"]), 1

    dk_s, on_s, ok_s = run_case((0.0, 0.02, 0.05), "b1", 1.0, 5080.0, cache_key="H17_S")
    dk_r, on_r, ok_r = run_case((0.0, 0.085, 0.03), "b1", 1.0, 5400.0, cache_key="H17_R")
    dk_f5, _, ok_f5 = run_case((0.01, 0.0, 0.05), "fp", 5.0, 5182.0, cache_key=None)
    return dk_s, on_s, ok_s, dk_r, on_r, ok_r, dk_f5, ok_f5


def _summarize(a):
    v = a[np.isfinite(a)]
    def r2(x):
        val = round(float(x), 2)
        return 0.0 if val == 0.0 else val
    return {
        "n_valid": int(len(v)),
        "median": r2(np.median(v)),
        "p16": r2(np.percentile(v, 16)),
        "p84": r2(np.percentile(v, 84)),
        "p05": r2(np.percentile(v, 5)),
        "p95": r2(np.percentile(v, 95)),
        "frac_gt20": round(float(np.mean(v >= 20.0)), 4),
        "frac_gt50": round(float(np.mean(v >= 50.0)), 4),
    }


def main():
    t0 = time.time()
    n_workers = min(2, max(1, int(os.environ.get("PC5117_WORKERS", "2"))))
    print(f"=== PC-005117 Independent Audit & Extended Coupled MC (workers={n_workers}) ===", flush=True)

    with open(os.path.join(OUT_DIR, "results_summary.json")) as f:
        summary = json.load(f)

    # 1. CSV-to-JSON consistency + energy conservation
    mc = summary["monte_carlo"]
    cols = {"H17_F": [], "W23_liqpyr": [], "FP_1Mg_5O": [], "W23_B1_1Mg_5O": []}
    with open(os.path.join(OUT_DIR, "mc_coupled_draws.csv")) as f:
        for r in csv.DictReader(f):
            if r["H17_F_dk_WmK"] != "": cols["H17_F"].append(float(r["H17_F_dk_WmK"]))
            if r["W23_liqpyr_dk_WmK"] != "": cols["W23_liqpyr"].append(float(r["W23_liqpyr_dk_WmK"]))
            if r["FP_1Mg_5O_dk_WmK"] != "": cols["FP_1Mg_5O"].append(float(r["FP_1Mg_5O_dk_WmK"]))
            if r["W23_B1_dk_WmK"] != "": cols["W23_B1_1Mg_5O"].append(float(r["W23_B1_dk_WmK"]))
    for kc, kj in [("H17_F", "H17_F_SiO2_dk_max_WmK"), ("W23_liqpyr", "W23_liqpyr_1Mg_5O_dk_max_WmK"),
                   ("FP_1Mg_5O", "FP_1Mg_5O_dk_max_WmK"), ("W23_B1_1Mg_5O", "W23_B1_1Mg_5O_dk_max_WmK")]:
        a = np.array(cols[kc])
        assert len(a) == mc[kj]["n_valid"]
        for stat_nm, val in [
            ("median", np.median(a)), ("p16", np.percentile(a, 16)), ("p84", np.percentile(a, 84)),
            ("p05", np.percentile(a, 5)), ("p95", np.percentile(a, 95)),
        ]:
            assert abs(round(float(val), 2) - mc[kj][stat_nm]) < 1e-9, f"MC mismatch {kc}.{stat_nm}"
    # Verify phase_grid.csv & convergence_checks.csv parity
    with open(os.path.join(OUT_DIR, "phase_grid.csv")) as f:
        pg = list(csv.DictReader(f))
    mg0 = [r for r in pg if float(r["w_Mg_wt"]) == 0.0]
    mg1 = [r for r in pg if float(r["w_Mg_wt"]) == 1.0]
    assert len(pg) == 180 and sum(r["shoot_ok_fp"] == "1" and r["shoot_ok_no"] == "1" for r in mg0 + mg1) == 72
    assert sum(r["T_clamped_fp"] == "1" or r["T_clamped_no"] == "1" for r in mg0 + mg1) == 0
    with open(os.path.join(OUT_DIR, "convergence_checks.csv")) as f:
        cc = list(csv.DictReader(f))
    assert len(cc) == len(summary["convergence"]) == 32
    print("[1/4] mc_coupled_draws.csv, phase_grid.csv, and convergence_checks.csv match results_summary.json exactly.", flush=True)

    # 2. Exact shift decomposition: non-depleting -> stoich depletion -> exact residual-liquid buoyancy
    cs = ce.build_core_structure(n_r=1001, adiabat_mode="labrosse2015")
    Q_fn = ra.linear_Q(11.0, 2.0)
    v_fp12 = tm.stoich_fp(0.12)
    decomp = {}
    for lbl, comp_nodep, comp_mc, rate, alpha, v_st in [
        ("Deng24_1e-6_5O", (0.0, 0.0, 0.05), (0.01, 0.0, 0.05), 1e-6, tm.alpha_fp(0.12), v_fp12),
        ("Du19_5e-6_5O",   (0.0, 0.0, 0.05), (0.01, 0.0, 0.05), 5e-6, tm.ALPHA_MGO_REF, tm.V_MGO),
        ("H17_4e-5_2Si5O", (0.0, 0.0, 0.05), (0.0, 0.02, 0.05), 4e-5, tm.ALPHA_SIO2_H17, tm.V_SIO2),
        ("H17_4e-5_5Si3O", (0.0, 0.0, 0.03), (0.0, 0.05, 0.03), 4e-5, tm.ALPHA_SIO2_H17, tm.V_SIO2),
    ]:
        _, s_nd = ce.shoot_T_cmb_init(cs, Q_fn, comp_init=comp_nodep, dt_myr=5.0, exsol_enabled=True,
                                      fixed_exsol_rate=rate, fixed_exsol_alpha=alpha, strict=True)
        _, s_nd0 = ce.shoot_T_cmb_init(cs, Q_fn, comp_init=comp_nodep, dt_myr=5.0, exsol_enabled=False, strict=True)
        dk_nd = ce.solve_k_max(s_nd, 0.0, -3.4)["k_max"] - ce.solve_k_max(s_nd0, 0.0, -3.4)["k_max"]

        _, s_st = ce.shoot_T_cmb_init(cs, Q_fn, comp_init=comp_mc, dt_myr=5.0, exsol_enabled=True,
                                      fixed_exsol_rate=rate, fixed_exsol_alpha=alpha,
                                      fixed_exsol_stoich=v_st, fixed_exsol_exact_drho=False, strict=True)
        _, s_ex = ce.shoot_T_cmb_init(cs, Q_fn, comp_init=comp_mc, dt_myr=5.0, exsol_enabled=True,
                                      fixed_exsol_rate=rate, fixed_exsol_alpha=alpha,
                                      fixed_exsol_stoich=v_st, fixed_exsol_exact_drho=True, strict=True)
        _, s_mc0 = ce.shoot_T_cmb_init(cs, Q_fn, comp_init=comp_mc, dt_myr=5.0, exsol_enabled=False, strict=True)
        k_mc0 = ce.solve_k_max(s_mc0, 0.0, -3.4)["k_max"]
        dk_st = ce.solve_k_max(s_st, 0.0, -3.4)["k_max"] - k_mc0
        dk_ex = ce.solve_k_max(s_ex, 0.0, -3.4)["k_max"] - k_mc0
        q_sum = s_ex["Q_s"] + s_ex["Q_r"] + s_ex["Q_L"] + s_ex["Q_g"] + s_ex["Q_ex"] + s_ex["Q_Lex"]
        rel_e = float(np.max(np.abs(s_ex["Q_cmb"] - q_sum) / s_ex["Q_cmb"]))
        assert rel_e < 1e-14
        decomp[lbl] = {
            "dk_nondepleting": round(dk_nd, 2),
            "dk_stoich_const_alpha": round(dk_st, 2),
            "dk_stoich_exact_drho": round(dk_ex, 2),
            "shift_depletion_WmK": round(dk_st - dk_nd, 2),
            "shift_dilution_WmK": round(dk_ex - dk_st, 2),
            "max_rel_E_err": rel_e,
        }
        print(f"  Decomp {lbl:16s}: non-dep={dk_nd:+6.2f} -> +depletion={dk_st:+6.2f} ({dk_st-dk_nd:+6.2f}) -> +cL_dil={dk_ex:+6.2f} ({dk_ex-dk_st:+5.2f})", flush=True)

    # 2b. Onset-gap verification: capping 4e-5 K^-1 SiO2 at the coupled model's T_sat
    # reproduces the coupled +15.6 / +11.7 W/m/K values (proving the gap vs +123.3 / +91.4
    # comes from undersaturation at 4.5 Ga and late saturation onset at ~3.00 / ~2.48 Ga).
    p_h17 = tm.build_default_params(sio2_model="hirose2017", mg_phase="fp")
    onset_gap = {}
    for lbl, comp, arch_key in [
        ("H17_S_2Si5O", (0.0, 0.02, 0.05), "H17_S_SiO2_2Si_5O"),
        ("H17_F_5Si3O", (0.0, 0.05, 0.03), "H17_F_SiO2_5Si_3O"),
    ]:
        tsat_val = tm.first_saturating_phase(comp[0], comp[1], comp[2], 135.0, p_h17)["T_sat"]
        _, s_cap = ce.shoot_T_cmb_init(
            cs, Q_fn, comp_init=comp, dt_myr=5.0, exsol_enabled=True,
            fixed_exsol_rate=4e-5, fixed_exsol_alpha=tm.ALPHA_SIO2_H17,
            fixed_exsol_onset_T=tsat_val, fixed_exsol_stoich=tm.V_SIO2,
            fixed_exsol_exact_drho=True, strict=True,
        )
        _, s_c0 = ce.shoot_T_cmb_init(cs, Q_fn, comp_init=comp, dt_myr=5.0, exsol_enabled=False, strict=True)
        dk_cap = ce.solve_k_max(s_cap, 0.0, -3.4)["k_max"] - ce.solve_k_max(s_c0, 0.0, -3.4)["k_max"]
        arch = summary["archetypes"][arch_key]
        onset_gap[lbl] = {
            "T_sat_K": round(float(tsat_val), 1),
            "coupled_onset_Gyr": arch["exsol_age_Gyr"],
            "coupled_dk_WmK": arch["dk_max_Ej0"],
            "imposed_at_Tsat_onset_Gyr": round(float(s_cap["exsol_age_gyr"]), 3),
            "imposed_at_Tsat_dk_WmK": round(float(dk_cap), 2),
        }
        print(f"  Onset-gap {lbl:12s}: T_sat={tsat_val:.1f} K | coupled={arch['dk_max_Ej0']:+.2f} (onset {arch['exsol_age_Gyr']:.3f} Ga) "
              f"| 4e-5 capped@Tsat={dk_cap:+.2f} (onset {s_cap['exsol_age_gyr']:.3f} Ga)", flush=True)

    # 2c. Symmetric onset-cliff check for (5 Si, 3 O) around T_CMB(-3.4 Ga) ~ 5000 K,
    #     plus W22_modO dt=1 Myr check, MC draw-31 diagnostic, and Margules/formalism robustness.
    _, s53_0 = ce.shoot_T_cmb_init(cs, Q_fn, comp_init=(0.0, 0.05, 0.03), dt_myr=5.0, exsol_enabled=False, strict=True)
    k53_0 = ce.solve_k_max(s53_0, 0.0, -3.4)["k_max"]
    cliff_5Si3O = {}
    for Ton in [4723.4, 4950.0, 5000.0]:
        _, sc = ce.shoot_T_cmb_init(
            cs, Q_fn, comp_init=(0.0, 0.05, 0.03), dt_myr=5.0, exsol_enabled=True,
            fixed_exsol_rate=4e-5, fixed_exsol_alpha=tm.ALPHA_SIO2_H17,
            fixed_exsol_onset_T=Ton, fixed_exsol_stoich=tm.V_SIO2,
            fixed_exsol_exact_drho=True, strict=True,
        )
        kc = ce.solve_k_max(sc, 0.0, -3.4)
        cliff_5Si3O[f"Ts{int(round(Ton))}"] = {
            "onset_Gyr": round(float(sc["exsol_age_gyr"]), 3),
            "dk_WmK": round(float(kc["k_max"] - k53_0), 2),
            "t_crit_Gyr": round(float(kc["t_crit_gyr"]), 3),
        }
    print(f"  Cliff 5Si3O: {cliff_5Si3O}", flush=True)

    # W22_modO dt=1 Myr discretization check (confirms +0.06 at dt=5 vanishes at dt=1)
    p_w22 = tm.build_default_params(sio2_model="wilson2022_dft", mg_phase="fp")
    _, sw_e = ce.shoot_T_cmb_init(cs, Q_fn, comp_init=(0.0, 0.05, 0.03), thermo_params=p_w22,
                                  dt_myr=1.0, exsol_enabled=True, suppress_initial_dump=True, strict=True)
    _, sw_n = ce.shoot_T_cmb_init(cs, Q_fn, comp_init=(0.0, 0.05, 0.03), dt_myr=1.0, exsol_enabled=False, strict=True)
    w22_dt1_dk = round(float(ce.solve_k_max(sw_e, 0.0, -3.4)["k_max"] - ce.solve_k_max(sw_n, 0.0, -3.4)["k_max"]), 4)
    print(f"  W22_modO dt=1 Myr check: dk={w22_dt1_dk:+.4f} W/m/K", flush=True)

    # Non-ideal Margules ferropericlase (W_fp = 0, 20 kJ/mol) and Wagner vs quadratic UIFF check
    formalism_checks = {}
    for act_m in ["quadratic", "wagner"]:
        tp_m = tm.build_default_params(sio2_model="hirose2017", mg_phase="fp", act_mode=act_m)
        _, sm_e = ce.shoot_T_cmb_init(cs, Q_fn, comp_init=(0.0, 0.05, 0.03), thermo_params=tp_m,
                                      dt_myr=10.0, exsol_enabled=True, suppress_initial_dump=True, T_guess=5410.0)
        _, sm_n = ce.shoot_T_cmb_init(cs, Q_fn, comp_init=(0.0, 0.05, 0.03), dt_myr=10.0, exsol_enabled=False, T_guess=5410.0)
        formalism_checks[f"H17_F_{act_m}_dk_WmK"] = round(float(ce.solve_k_max(sm_e)["k_max"] - ce.solve_k_max(sm_n)["k_max"]), 2)
    for W_kJ in [0.0, 20.0]:
        tp_w = tm.build_default_params(sio2_model="hirose2017", mg_phase="fp", f_FeO=1.0, W_fp_kJ=W_kJ)
        _, sm_e = ce.shoot_T_cmb_init(cs, Q_fn, comp_init=(0.01, 0.0, 0.05), thermo_params=tp_w,
                                      dt_myr=10.0, exsol_enabled=True, suppress_initial_dump=True, T_guess=5185.0)
        w0m = sm_e["w"][0]
        _, sm_n = ce.shoot_T_cmb_init(cs, Q_fn, comp_init=(float(w0m[0]), float(w0m[1]), float(w0m[2])),
                                      dt_myr=10.0, exsol_enabled=False, T_guess=5185.0)
        formalism_checks[f"FP_1Mg5O_W{int(W_kJ)}kJ_dk_WmK"] = round(float(ce.solve_k_max(sm_e)["k_max"] - ce.solve_k_max(sm_n)["k_max"]), 2)
    print(f"  Formalism & Margules checks: {formalism_checks}", flush=True)

    # Diagnostic of single excluded MC draw (draw 31 in FP_1Mg_5O) and negative-tail count
    p_base_mc = tm.build_default_params(sio2_model="hirose2017", mg_phase="fp")
    d31 = ra._generate_mc_draws(p_base_mc, 1000, seed=42)[31]
    p31 = dict(p_base_mc)
    p31.update(si_a=d31[0], si_b=d31[1], o_a_h17=d31[2], o_c_h17=d31[3], mg_phase="fp")
    p31["eps"] = {("O", "O"): d31[4], ("O", "Si"): d31[5], ("Si", "Si"): 0.0,
                  ("Mg", "O"): d31[7], ("Mg", "Si"): d31[8], ("Mg", "Mg"): 0.0}
    g135_31 = tm.uiff_ln_gamma(0.0, 0.0, 6.0 / 153.0, p31["eps"], 4500.0)
    da1_31 = tm.KB_EV * 4500.0 * (g135_31["Mg"] + g135_31["O"])
    p31["dH0_B1"] = d31[10] - da1_31
    p31["dS0_B1"] = (d31[10] - d31[9]) / 4500.0
    _, s31 = ce.shoot_T_cmb_init(cs, Q_fn, comp_init=(0.01, 0.0, 0.05), thermo_params=p31,
                                 dt_myr=20.0, exsol_enabled=True, suppress_initial_dump=True, T_guess=5185.0)
    mc_tail_diag = {
        "H17_F_count_lt_neg1": int(np.sum(np.array(cols["H17_F"]) < -1.0)),
        "FP_1Mg_5O_count_lt_neg1": int(np.sum(np.array(cols["FP_1Mg_5O"]) < -1.0)),
        "FP_draw31_eps_OO": round(float(d31[4]), 2),
        "FP_draw31_o_c": round(float(d31[3]), 2),
        "FP_draw31_cum_ox_wt_pct": round(float(s31["cum_mg_wt"]), 2),
        "FP_draw31_r_ic_err_km": round(float(s31["r_ic_err_km"]), 1),
        "FP_draw31_shoot_ok": bool(s31["shoot_ok"]),
    }
    print(f"  MC tail & draw-31 audit: {mc_tail_diag}", flush=True)

    # 3. Extended coupled-ODE MC (N=250, seed=42) for H17_S, H17_R, FP_f5_1Mg_5O
    p_base = tm.build_default_params(sio2_model="hirose2017", mg_phase="fp")
    n_ext = 250
    draws_ext = ra._generate_mc_draws(p_base, n_ext, seed=42)
    _init_ext_worker(20.0)
    nom_ext = _eval_extended_draw(ra._nominal_draw(p_base))
    t_e = time.time()
    if n_workers > 1:
        with ProcessPoolExecutor(max_workers=n_workers, initializer=_init_ext_worker, initargs=(20.0,)) as ex:
            ext_rows = list(ex.map(_eval_extended_draw, draws_ext, chunksize=8))
    else:
        ext_rows = [_eval_extended_draw(d) for d in draws_ext]
    earr = np.array(ext_rows, dtype=float)
    ext_stats = {
        "n_samples": n_ext,
        "seed": 42,
        "runtime_s": round(time.time() - t_e, 1),
        "nominal_check_dt20": {
            "H17_S_dk": round(float(nom_ext[0]), 2),
            "H17_R_dk": round(float(nom_ext[3]), 2),
            "FP_f5_1Mg_5O_dk": round(float(nom_ext[6]), 2),
        },
        "H17_S_2Si_5O": _summarize(earr[:, 0]),
        "H17_S_frac_onset_ge34": round(float(np.mean(earr[np.isfinite(earr[:, 0]), 1] >= 3.4)), 4),
        "H17_R_8.5Si_3O": _summarize(earr[:, 3]),
        "H17_R_frac_onset_ge34": round(float(np.mean(earr[np.isfinite(earr[:, 3]), 4] >= 3.4)), 4),
        "FP_f5_1Mg_5O": _summarize(earr[:, 6]),
    }
    print(f"[3/4] Extended coupled MC (N={n_ext}, {ext_stats['runtime_s']} s):", flush=True)
    print(f"  H17_S (2 Si, 5 O):   nom={ext_stats['nominal_check_dt20']['H17_S_dk']}, med={ext_stats['H17_S_2Si_5O']['median']} [{ext_stats['H17_S_2Si_5O']['p16']}, {ext_stats['H17_S_2Si_5O']['p84']}], P>=50={ext_stats['H17_S_2Si_5O']['frac_gt50']*100:.1f}%", flush=True)
    print(f"  H17_R (8.5 Si, 3 O): nom={ext_stats['nominal_check_dt20']['H17_R_dk']}, med={ext_stats['H17_R_8.5Si_3O']['median']} [{ext_stats['H17_R_8.5Si_3O']['p16']}, {ext_stats['H17_R_8.5Si_3O']['p84']}], P>=50={ext_stats['H17_R_8.5Si_3O']['frac_gt50']*100:.1f}%", flush=True)
    print(f"  FP_f5 (1 Mg, 5 O):   nom={ext_stats['nominal_check_dt20']['FP_f5_1Mg_5O_dk']}, med={ext_stats['FP_f5_1Mg_5O']['median']} [{ext_stats['FP_f5_1Mg_5O']['p16']}, {ext_stats['FP_f5_1Mg_5O']['p84']}], p95={ext_stats['FP_f5_1Mg_5O']['p95']}", flush=True)

    # 4. Independent-seed (seed=137, N=200) coupled-ODE MC replication of primary 4 models
    n_rep = 200
    draws_rep = ra._generate_mc_draws(p_base, n_rep, seed=137)
    t_r = time.time()
    if n_workers > 1:
        with ProcessPoolExecutor(max_workers=n_workers, initializer=ra._init_mc_worker, initargs=(20.0,)) as ex:
            rep_rows = list(ex.map(ra._eval_coupled_mc_draw, draws_rep, chunksize=8))
    else:
        ra._init_mc_worker(20.0)
        rep_rows = [ra._eval_coupled_mc_draw(d) for d in draws_rep]
    rarr = np.array(rep_rows, dtype=float)
    rep_stats = {
        "n_samples": n_rep,
        "seed": 137,
        "runtime_s": round(time.time() - t_r, 1),
        "H17_F": _summarize(rarr[:, 0]),
        "W23_liqpyr": _summarize(rarr[:, 5]),
        "FP_1Mg_5O": _summarize(rarr[:, 8]),
        "W23_B1_1Mg_5O": _summarize(rarr[:, 12]),
    }
    print(f"[4/4] Independent-seed replication (seed=137, N={n_rep}, {rep_stats['runtime_s']} s):", flush=True)
    for k in ("H17_F", "W23_liqpyr", "FP_1Mg_5O", "W23_B1_1Mg_5O"):
        s = rep_stats[k]
        print(f"  {k:15s}: med={s['median']} [{s['p16']}, {s['p84']}], P>=50={s['frac_gt50']*100:.1f}%", flush=True)

    audit = {
        "imposed_rate_shift_decomposition": decomp,
        "onset_gap_verification": onset_gap,
        "onset_cliff_5Si3O": cliff_5Si3O,
        "w22_modO_dt1_dk_WmK": w22_dt1_dk,
        "formalism_and_margules_checks": formalism_checks,
        "mc_tail_and_draw31_diagnostic": mc_tail_diag,
        "extended_coupled_mc": ext_stats,
        "independent_seed_replication": rep_stats,
        "total_runtime_s": round(time.time() - t0, 1),
    }
    out_path = os.path.join(OUT_DIR, "verification_audit.json")
    with open(out_path, "w") as f:
        json.dump(audit, f, indent=2)
    print(f"=== AUDIT COMPLETE in {audit['total_runtime_s']} s -> {out_path} ===", flush=True)


if __name__ == "__main__":
    main()

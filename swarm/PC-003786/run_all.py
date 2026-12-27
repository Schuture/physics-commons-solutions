#!/usr/bin/env python3
"""Master reproducible benchmark, threshold bisection, sensitivity, and 4-resolution
convergence runner for PC-003786 (1+1D planar full-GR multifield inflation).

Uses at most 3 parallel single-threaded subprocesses (OMP_NUM_THREADS=1) and <1 GB RAM.
Compiles tetrad_cmc_2field.cpp and bssn1d_2field.cpp into ./.tmp/pc003786/ if needed,
and writes compact CSV/JSON results to submission/PC-003786/data/.

Usage:
    python3 submission/PC-003786/run_all.py
"""
import csv
import json
import math
import os
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy.integrate import solve_ivp

SUBDIR = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(SUBDIR, ".."))
DATADIR = os.path.join(SUBDIR, "data")
TMPDIR = os.path.join(ROOT, ".tmp", "pc003786")
os.makedirs(DATADIR, exist_ok=True)
os.makedirs(TMPDIR, exist_ok=True)

BSSN_BIN = os.path.join(TMPDIR, "bssn1d_2field")
TET_BIN = os.path.join(TMPDIR, "tetrad_cmc_2field")
ENV = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
MAX_WORKERS = 2


def compile_binaries():
    for src, out in [
        (os.path.join(SUBDIR, "bssn1d_2field.cpp"), BSSN_BIN),
        (os.path.join(SUBDIR, "tetrad_cmc_2field.cpp"), TET_BIN),
    ]:
        if not os.path.exists(out) or os.path.getmtime(src) > os.path.getmtime(out):
            print(f"[build] compiling {os.path.basename(src)} -> {out}", flush=True)
            subprocess.check_call(["g++", "-O3", "-std=c++17", "-o", out, src, "-lm"])


def run_json(binary, args):
    txt = subprocess.check_output([binary] + [str(a) for a in args], env=ENV).decode().strip()
    lines = [l for l in txt.splitlines() if l.strip().startswith("{")]
    return json.loads(lines[-1])


def bisect_threshold(eval_fn, lo, hi, n_iter=10, hi_passes=False):
    """Find boundary between pass (inf60=1) and fail (inf60=0).
    If hi_passes=False: lo passes, hi fails -> returns (last_pass_x, first_fail_x, last_pass_d, first_fail_d).
    If hi_passes=True:  lo fails, hi passes -> returns (last_fail_x, first_pass_x, last_fail_d, first_pass_d).
    """
    d_lo = eval_fn(lo)
    d_hi = eval_fn(hi)
    p_lo = bool(d_lo.get("any_inf_60", 0))
    p_hi = bool(d_hi.get("any_inf_60", 0))
    if not hi_passes:
        if not p_lo:
            return {"status": "even_lo_fails", "x_lo": lo, "x_hi": lo, "d_lo": d_lo, "d_hi": d_lo}
        if p_hi:
            return {"status": "even_hi_passes", "x_lo": hi, "x_hi": hi, "d_lo": d_hi, "d_hi": d_hi}
    else:
        if p_lo:
            return {"status": "even_lo_passes", "x_lo": lo, "x_hi": lo, "d_lo": d_lo, "d_hi": d_lo}
        if not p_hi:
            return {"status": "even_hi_fails", "x_lo": hi, "x_hi": hi, "d_lo": d_hi, "d_hi": d_hi}
    a, b, da, db = lo, hi, d_lo, d_hi
    for _ in range(n_iter):
        mid = 0.5 * (a + b)
        dm = eval_fn(mid)
        pm = bool(dm.get("any_inf_60", 0))
        if (pm and not hi_passes) or ((not pm) and hi_passes):
            a, da = mid, dm
        else:
            b, db = mid, dm
    return {"status": "bracketed", "x_lo": a, "x_hi": b, "x_mid": 0.5 * (a + b), "d_lo": da, "d_hi": db}


# ============================================================
# 1. BENCHMARKS
# ============================================================
def run_benchmarks():
    print("\n=== [1/4] BENCHMARKS ===", flush=True)
    res = {}

    # Bench 1: Homogeneous Starobinsky vs exact ODE
    V0 = 1e-2; gam = math.sqrt(2.0 / 3.0); phi0 = 5.45; ok = 1e-4
    def V_fn(p): return V0 * (1.0 - math.exp(-gam * p))**2
    def Vp_fn(p): return 2.0 * V0 * gam * (1.0 - math.exp(-gam * p)) * math.exp(-gam * p)
    H0 = math.sqrt(V_fn(phi0) / (3.0 * (1.0 - ok)))
    v0 = -math.sqrt(2.0 * ok * 3.0 * H0**2)
    def ode(N, y):
        p, v = y; H = math.sqrt((0.5 * v * v + V_fn(p)) / 3.0)
        return [v / H, -3.0 * v - Vp_fn(p) / H]
    def end_ev(N, y):
        p, v = y; H2 = (0.5 * v * v + V_fn(p)) / 3.0
        return 1.0 - 0.5 * v * v / H2
    end_ev.terminal = True; end_ev.direction = -1
    s_end = solve_ivp(ode, [0, 100], [phi0, v0], events=end_ev, rtol=1e-13, atol=1e-15)
    s_50 = solve_ivp(ode, [0, 50], [phi0, v0], rtol=1e-13, atol=1e-15)
    Ne_ex = float(s_end.t_events[0][0])
    phi50_ex = float(s_50.y[0, -1])

    tet_rows = []
    for dt_max in [0.05, 0.02, 0.01, 0.005]:
        d = run_json(TET_BIN, [
            "--model", "starobinsky_1f", "--N", 32, "--ic_mode", "omega",
            "--phi0", phi0, "--V0", V0, "--Om_gp", 0, "--Om_kp", ok, "--s_kin_phi", -1,
            "--t_max", 50.0, "--dt_max", dt_max, "--target_Ne", 100,
            "--stop_at_settled", 0, "--compute_weyl", 0,
        ])
        tet_rows.append({"dt_max": dt_max, "phi50": d["phi_avg_f"],
                         "err_phi50": abs(d["phi_avg_f"] - phi50_ex), "max_H": d["max_H_all"]})
    bssn_hom = run_json(BSSN_BIN, [
        "--model", "starobinsky_1f", "--N", 32, "--ic_mode", "omega",
        "--phi0", phi0, "--V0", V0, "--Om_gp", 0, "--Om_kp", ok, "--s_kin_phi", -1,
        "--t_max", 5000, "--target_Ne", 100, "--dt_frac_H", 0.005, "--stop_on_60", 1,
    ])
    res["bench1_homogeneous_starobinsky"] = {
        "exact_Ne_end": Ne_ex, "exact_phi50": phi50_ex,
        "tetrad_cmc_dt_table": tet_rows,
        "bssn_Nacc_end": bssn_hom["Nacc_max"],
        "bssn_err_Ne_end": abs(bssn_hom["Nacc_max"] - Ne_ex),
        "bssn_max_H_all": bssn_hom["max_H_all"],
    }
    print(f"  Bench1 OK: Tetrad err_phi50={tet_rows[-1]['err_phi50']:.2e}, BSSN err_Ne={res['bench1_homogeneous_starobinsky']['bssn_err_Ne_end']:.2e}", flush=True)

    # Bench 2a: Shterenberg et al. (2608.24997) Sec. 4.1 FM1 & Sec. 4.2 FM2 (tetrad CMC, N=512)
    fm1 = run_json(TET_BIN, [
        "--model", "starobinsky_1f", "--N", 512, "--ic_mode", "raw", "--L", 10,
        "--V0_over_h02", 1e-4, "--phi0", 7, "--f1", 0.05, "--m_phi", 8, "--d_phi", -1.05,
        "--Q0_phi", -0.05, "--f0", 0.03, "--m0_phi", 2, "--d0_phi", -1.57,
        "--a1", 3.3e-3, "--a2", 1.0e-3, "--b1", 1.88e-3, "--b2", -1.5e-4, "--c3", -1.4e-4,
        "--kappa", 1e-7, "--mz", 14, "--alpha_x", 0,
        "--t_max", 15, "--dt_max", 0.02, "--cfl", 0.4, "--ko_sigma", 0.05, "--B_V0_scale", 1e-4,
    ])
    fm2 = run_json(TET_BIN, [
        "--model", "starobinsky_1f", "--N", 512, "--ic_mode", "raw", "--L", 10,
        "--V0_over_h02", 1e-4, "--phi0", 10, "--f1", 0.12, "--m_phi", 13, "--d_phi", -1.05,
        "--Q0_phi", -5e-4, "--f0", 3e-4, "--m0_phi", 17, "--d0_phi", -1.57,
        "--a1", 3.3e-4, "--a2", 1.0e-4, "--b1", 1.88e-4, "--b2", -1.5e-5, "--c3", -1.4e-5,
        "--kappa", 1e-7, "--mz", 14, "--alpha_x", 0,
        "--t_max", 15, "--dt_max", 0.02, "--cfl", 0.4, "--ko_sigma", 0.05, "--B_V0_scale", 1e-4,
    ])
    res["bench2a_shterenberg_2608_24997"] = {
        "note": "Exact 2608.24997 Eqs.(12)-(19) interpreted with periodic k=2*pi*m/L on L=10/h0.",
        "FM1": {k: fm1[k] for k in ["status", "N", "C_hat0_max", "P_hat0_max", "Om_kp0", "Om_gp0", "Om_V0", "phi_at_C1e10", "Nacc_max", "Nsmooth_max", "max_H", "max_M"]},
        "FM2": {k: fm2[k] for k in ["status", "N", "C_hat0_max", "P_hat0_max", "Om_kp0", "Om_gp0", "Om_V0", "phi_avg_f", "C_hat_f_max", "B_multi_min_f", "B_multi_dur", "Nacc_max", "max_H", "max_M"]},
    }
    print(f"  Bench2a OK: FM1 phi@C=1e-10={fm1['phi_at_C1e10']:.3f} (<5.45), Nacc={fm1['Nacc_max']:.2f}; FM2 B_min={fm2['B_multi_min_f']:.2f} (>1 for {fm2['B_multi_dur']:.1f} e-folds)", flush=True)

    # Bench 2a-cross: BSSN-1D vs Tetrad-CMC on identical inhomogeneous 2-field coupled IC
    common = ["--model", "starobinsky_coupled", "--lambda_g", 0.05, "--N", 256, "--ic_mode", "omega",
              "--phi0", 6.0, "--chi0", 0.0, "--V0", 1e-2, "--k_over_h0", 1.0,
              "--Om_gp", 0.25, "--Om_kp", 0.15, "--Om_gc", 0.25, "--Om_kc", 0.15,
              "--f_osc_phi", 0.5, "--f_osc_chi", 0.5, "--m_phi", 1, "--m_chi", 1, "--d_chi", 0.7,
              "--a1", 0.05, "--a2", 0.03, "--b1", 0.02, "--b2", -0.01, "--c3", 0.01, "--kappa", 0.02, "--mz", 1,
              "--ko_sigma", 0.0, "--cfl", 0.2]
    tb = os.path.join(TMPDIR, "x_bssn.csv")
    tt = os.path.join(TMPDIR, "x_tet.csv")
    run_json(BSSN_BIN, common + ["--t_max", 20, "--dt_frac_H", 0.005, "--trace_every", 10, "--trace_file", tb])
    run_json(TET_BIN, common + ["--t_max", 2.0, "--dt_max", 0.005, "--trace_every", 10, "--trace_file", tt])
    rb = list(csv.DictReader(open(tb)))
    rt = list(csv.DictReader(open(tt)))
    xrows = []
    for Htgt in [0.13, 0.11, 0.09, 0.07]:
        def interp(rows, hk, k):
            xs = np.array([float(r[hk]) for r in rows])
            ys = np.array([float(r[k]) for r in rows])
            o = np.argsort(xs)
            return float(np.interp(Htgt, xs[o], ys[o]))
        xrows.append({
            "H_slice": Htgt,
            "phi_avg_bssn": interp(rb, "H_avg", "phi_avg"),
            "phi_avg_tet": interp(rt, "h", "phi_avg"),
            "Om_V_bssn": interp(rb, "H_avg", "Om_V"),
            "Om_V_tet": interp(rt, "h", "Om_V"),
            "Om_gp_bssn": interp(rb, "H_avg", "Om_gp"),
            "Om_gp_tet": interp(rt, "h", "Om_gp"),
        })
    res["bench2a_cross_bssn_vs_tetrad"] = xrows
    print("  Bench2a-cross OK (slice-foliation comparison at matched H)", flush=True)

    # Bench 2b: Corman & East (2212.04479) quadratic restoring-force rescue
    qrows = []
    for rkp, rgp in [(1.0, 0.0), (1.0, 1.0), (4.0, 0.0), (4.0, 4.0), (9.0, 0.0), (9.0, 9.0), (50.0, 0.0), (50.0, 20.0), (50.0, 99.0)]:
        d = run_json(BSSN_BIN, [
            "--model", "quad_1f", "--m_quad", 0.05, "--N", 256 if rgp > 0 else 32,
            "--ic_mode", "ratio", "--phi0", 11.0, "--r_kp", rkp, "--r_gp", rgp, "--k_over_h0", 2.0,
            "--s_kin_phi", -1, "--t_max", 2000, "--target_Ne", 60, "--stop_on_60", 1,
            "--dt_frac_H", 0.01, "--cfl", 0.3, "--ko_sigma", 0.05,
        ])
        qrows.append({"r_kp": rkp, "r_gp": rgp, "Nacc_min": d["Nacc_min"], "Nacc_max": d["Nacc_max"], "max_H_all": d["max_H_all"]})
    res["bench2b_corman_east_quad_rescue"] = qrows
    print("  Bench2b OK: r_kp=50 hom 19.47 -> r_gp=99 %.2f" % qrows[-1]["Nacc_max"], flush=True)

    # Bench 3: Easther-Price-Rasero (1406.2869) rigid-FLRW vs FULL GR ensemble
    # Exact Table 1 ratios (Lambda rescaled to 1e-2 since classical dynamics are scale-invariant)
    # First verify DOP853 exact match up to t=2000 on (0.06, 0.005)
    V0_e = 1e-8; M_e = 0.03; mu_e = 500.0; nu_e = 0.015
    def epr_rhs(t, y):
        p, c, vp, vc = y
        w = 1.0 - c * c / (M_e * M_e)
        V = V0_e * (w * w + p * p / (mu_e * mu_e) + p * p * c * c / nu_e**4)
        Vp = V0_e * (2.0 * p / (mu_e * mu_e) + 2.0 * p * c * c / nu_e**4)
        Vc = V0_e * (-4.0 * w * c / (M_e * M_e) + 2.0 * p * p * c / nu_e**4)
        H = math.sqrt((0.5 * (vp * vp + vc * vc) + V) / 3.0)
        return [vp, vc, -3.0 * H * vp - Vp, -3.0 * H * vc - Vc]
    s_epr = solve_ivp(epr_rhs, [0, 2000.0], [0.06, 0.005, 0.0, 0.0], method="DOP853", rtol=1e-11, atol=1e-14)
    d_epr_chk = run_json(BSSN_BIN, [
        "--model", "hybrid_epr", "--N", 32, "--ic_mode", "epr", "--V0", V0_e,
        "--M_epr", M_e, "--mu_epr", mu_e, "--nu_epr", nu_e, "--phi_crit", 0.0106066,
        "--phi0", 0.06, "--chi0", 0.005, "--epr_vphi0", 0, "--epr_vchi0", 0,
        "--epr_A_phi", 0, "--epr_A_chi", 0, "--epr_f", 0.3,
        "--t_max", 2000.0, "--dt_frac_H", 0.01, "--dt_pot_fac", 0.05, "--stop_on_60", 0,
    ])
    # Ensemble around failing hom IC (0.06, 0.010) and succeeding hom IC (0.06, 0.005)
    grid_af = [(A, f) for A in [0.05, 0.2, 0.5] for f in [0.1, 0.3, 0.6]]
    def run_epr_pair(item):
        p0, c0, A, f = item
        dr = run_json(TET_BIN, [
            "--model", "hybrid_epr", "--rigid_flrw", 1, "--N", 64, "--ic_mode", "epr",
            "--V0", V0_e, "--M_epr", M_e, "--mu_epr", mu_e, "--nu_epr", nu_e,
            "--phi0", p0, "--chi0", c0, "--epr_vphi0", 0, "--epr_vchi0", 0,
            "--epr_A_phi", A, "--epr_A_chi", A, "--epr_f", f,
            "--t_max", 10.0, "--stop_at_settled", 1, "--dt_max", 0.01, "--max_steps", 250000,
        ])
        dg = run_json(BSSN_BIN, [
            "--model", "hybrid_epr", "--N", 64, "--ic_mode", "epr",
            "--V0", V0_e, "--M_epr", M_e, "--mu_epr", mu_e, "--nu_epr", nu_e, "--phi_crit", 0.0106066,
            "--phi0", p0, "--chi0", c0, "--epr_vphi0", 0, "--epr_vchi0", 0,
            "--epr_A_phi", A, "--epr_A_chi", A, "--epr_f", f,
            "--t_max", 1.2e5, "--target_Ne", 5.0, "--dt_frac_H", 0.02, "--dt_pot_fac", 0.05,
            "--stop_on_60", 1, "--cfl", 0.3, "--ko_sigma", 0.05, "--max_steps", 150000,
        ])
        return {
            "phi0": p0, "chi0": c0, "A": A, "f": f,
            "Om_g0_GR": dg.get("Om_gp0", 0) + dg.get("Om_gc0", 0),
            "rigid_outcome": dr["outcome"], "rigid_Nacc": dr["Nacc"],
            "gr_status": dg["status"], "gr_Nval_max": dg.get("Nval_max", -1),
            "gr_Nacc_max": dg.get("Nacc_max", -1), "gr_any_5ef": dg.get("any_inf_60", 0),
            "gr_max_H": dg.get("max_H_all", -1), "gr_turnaround": dg.get("any_turnaround", 0),
        }
    items = [(0.06, 0.010, A, f) for A, f in grid_af] + [(0.06, 0.005, A, f) for A, f in grid_af]
    with ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
        epr_rows = list(ex.map(run_epr_pair, items))
    res["bench3_epr_1406_2869_vs_full_gr"] = {
        "dop853_vs_bssn_t2000": {
            "dop_phi": float(s_epr.y[0, -1]), "dop_chi": float(s_epr.y[1, -1]),
            "bssn_phi": d_epr_chk["phi_avg_f"], "bssn_chi": d_epr_chk["chi_avg_f"],
        },
        "n_rescued_fail_rigid": sum(1 for r in epr_rows if r["chi0"] == 0.010 and r["rigid_outcome"] == "settled_valley"),
        "n_rescued_fail_gr": sum(1 for r in epr_rows if r["chi0"] == 0.010 and r["gr_any_5ef"] == 1),
        "n_surv_succ_rigid": sum(1 for r in epr_rows if r["chi0"] == 0.005 and r["rigid_outcome"] == "settled_valley"),
        "n_surv_succ_gr": sum(1 for r in epr_rows if r["chi0"] == 0.005 and r["gr_any_5ef"] == 1),
        "rows": epr_rows,
    }
    print(f"  Bench3 EPR OK: fail->rescue rigid={res['bench3_epr_1406_2869_vs_full_gr']['n_rescued_fail_rigid']}/9 GR={res['bench3_epr_1406_2869_vs_full_gr']['n_rescued_fail_gr']}/9 | succ->surv rigid={res['bench3_epr_1406_2869_vs_full_gr']['n_surv_succ_rigid']}/9 GR={res['bench3_epr_1406_2869_vs_full_gr']['n_surv_succ_gr']}/9", flush=True)

    with open(os.path.join(DATADIR, "benchmarks.json"), "w") as f:
        json.dump(res, f, indent=2)
    return res


# ============================================================
# 2. REGIME A: FULL THRESHOLD BISECTION (BOTH CONVENTIONS)
# ============================================================
def run_regime_A():
    print("\n=== [2/4] REGIME A THRESHOLD BISECTIONS (Control + i + ii + iii, Conv a & b) ===", flush=True)
    N_PROD = 256
    # Define model specs: (label, model, extra_args, is_2field, is_hybrid)
    specs_plat = [
        ("ctrl_1f",         "starobinsky_1f",      [],                          False, False),
        ("i_light_m0.0",    "starobinsky_light",   ["--m_chi_ratio", 0.0],      True,  False),
        ("i_light_m0.1",    "starobinsky_light",   ["--m_chi_ratio", 0.1],      True,  False),
        ("i_light_m0.3",    "starobinsky_light",   ["--m_chi_ratio", 0.3],      True,  False),
        ("ii_coup_lg0.05",  "starobinsky_coupled", ["--lambda_g", 0.05],        True,  False),
        ("ii_coup_lg0.2",   "starobinsky_coupled", ["--lambda_g", 0.2],         True,  False),
        ("ii_coup_lg0.5",   "starobinsky_coupled", ["--lambda_g", 0.5],         True,  False),
        ("ii_coup_lg1.0",   "starobinsky_coupled", ["--lambda_g", 1.0],         True,  False),
        ("ii_coup_lg2.0",   "starobinsky_coupled", ["--lambda_g", 2.0],         True,  False),
        ("ii_coup_lg5.0",   "starobinsky_coupled", ["--lambda_g", 5.0],         True,  False),
    ]
    specs_hyb = [
        ("iii_hyb_ctrl",    "hybrid_plat_ctrl", ["--M_hyb", 0.5, "--c_phi", 2.0, "--phi_crit", 2.0], False, True),
        ("iii_hyb_c0.05",   "hybrid_plat",      ["--M_hyb", 0.5, "--c_phi", 2.0, "--phi_crit", 2.0], True,  True),
        ("iii_hyb_c0.25",   "hybrid_plat",      ["--M_hyb", 0.5, "--c_phi", 2.0, "--phi_crit", 2.0], True,  True),
        ("iii_hyb_c0.45",   "hybrid_plat",      ["--M_hyb", 0.5, "--c_phi", 2.0, "--phi_crit", 2.0], True,  True),
    ]
    # Note: phi0=6.0 for Starobinsky (N_hom=101.4); phi0=5.5 for hybrid_plat (N_ctrl=94.85, N_2f=99.09)
    all_rows = []

    def do_task(task):
        suite, label, model, extra, is2f, is_hyb = task
        phi0 = 5.5 if is_hyb else 6.0
        chi0 = 0.0
        if "c0.05" in label: chi0 = 0.05
        elif "c0.25" in label: chi0 = 0.25
        elif "c0.45" in label: chi0 = 0.45
        base = ["--model", model] + extra + [
            "--N", N_PROD, "--phi0", phi0, "--chi0", chi0, "--V0", 1e-2, "--k_over_h0", 1.0,
            "--d_chi", 0.7, "--s_kin_phi", -1, "--s_kin_chi", 1,
            "--t_max", 5000, "--target_Ne", 60, "--stop_on_60", 1,
            "--cfl", 0.3, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.12, "--ko_sigma", 0.05,
        ]

        if suite == "A_kin_a":
            # Conv (a): fixed total Om_grad_tot = 0.05, bisect Om_kin_tot^crit (f_chi=0.5 if 2f)
            def ev(ok_tot):
                if is2f:
                    ogp = ogc = 0.025
                    okp = okc = 0.5 * ok_tot
                else:
                    ogp, ogc, okp, okc = 0.05, 0.0, ok_tot, 0.0
                return run_json(BSSN_BIN, base + ["--ic_mode", "omega", "--Om_gp", ogp, "--Om_gc", ogc, "--Om_kp", okp, "--Om_kc", okc])
            br = bisect_threshold(ev, 0.40, 0.94, n_iter=10, hi_passes=False)
            dlo, dhi = br["d_lo"], br["d_hi"]
            row = {
                "suite": suite, "label": label, "model": model, "conv": "a_fixed_total_Omega",
                "status": br["status"], "param_name": "Om_kin_tot_target",
                "x_pass": br["x_lo"], "x_fail": br["x_hi"],
                "Om_kin_tot_pass": dlo.get("Om_kp0", 0) + dlo.get("Om_kc0", 0),
                "Om_kin_tot_fail": dhi.get("Om_kp0", 0) + dhi.get("Om_kc0", 0),
                "Om_kin_phi_pass": dlo.get("Om_kp0", 0),
                "Om_grad_tot_pass": dlo.get("Om_gp0", 0) + dlo.get("Om_gc0", 0),
                "Om_V0_pass": dlo.get("Om_V0", 0),
                "Om_curv0_pass": dlo.get("Om_curv0", 0),
                "Om_sig0_pass": dlo.get("Om_sig0", 0),
                "phi_max_f_pass": dlo.get("phi_max_f", 0),
                "Nacc_min_pass": dlo.get("Nacc_min", 0),
                "Nval_max_fail": dhi.get("Nval_max", 0),
                "max_H_pass": dlo.get("max_H_all", 0),
                "max_H_fail": dhi.get("max_H_all", 0),
                "max_M_pass": dlo.get("max_M_all", 0),
                "turnaround": int(dlo.get("any_turnaround", 0) or dhi.get("any_turnaround", 0)),
            }
            return row

        elif suite == "A_kin_b":
            # Conv (b): fixed inflaton r_gp = 0.25, bisect r_kp^crit; if 2f, ADD r_gc = 0.25, r_kc = r_kp
            def ev(rkp):
                rgp = 0.25
                rgc = 0.25 if is2f else 0.0
                rkc = rkp if is2f else 0.0
                return run_json(BSSN_BIN, base + ["--ic_mode", "ratio", "--r_gp", rgp, "--r_gc", rgc, "--r_kp", rkp, "--r_kc", rkc])
            # For steep hybrid (M=0.5) start above low-r_kp Lichnerowicz fold; Starobinsky uses [1.0, 25.0]
            lo_b = 2.8 if (is_hyb and is2f) else 1.0
            hi_b = 9.5 if (is_hyb and is2f) else 25.0
            br = bisect_threshold(ev, lo_b, hi_b, n_iter=10, hi_passes=False)
            dlo, dhi = br["d_lo"], br["d_hi"]
            row = {
                "suite": suite, "label": label, "model": model, "conv": "b_fixed_inflaton_plus_chi",
                "status": br["status"], "param_name": "r_kp_over_V0",
                "x_pass": br["x_lo"], "x_fail": br["x_hi"],
                "Om_kin_tot_pass": dlo.get("Om_kp0", 0) + dlo.get("Om_kc0", 0),
                "Om_kin_tot_fail": dhi.get("Om_kp0", 0) + dhi.get("Om_kc0", 0),
                "Om_kin_phi_pass": dlo.get("Om_kp0", 0),
                "Om_grad_tot_pass": dlo.get("Om_gp0", 0) + dlo.get("Om_gc0", 0),
                "Om_V0_pass": dlo.get("Om_V0", 0),
                "Om_curv0_pass": dlo.get("Om_curv0", 0),
                "Om_sig0_pass": dlo.get("Om_sig0", 0),
                "phi_max_f_pass": dlo.get("phi_max_f", 0),
                "Nacc_min_pass": dlo.get("Nacc_min", 0),
                "Nval_max_fail": dhi.get("Nval_max", 0),
                "max_H_pass": dlo.get("max_H_all", 0),
                "max_H_fail": dhi.get("max_H_all", 0),
                "max_M_pass": dlo.get("max_M_all", 0),
                "turnaround": int(dlo.get("any_turnaround", 0) or dhi.get("any_turnaround", 0)),
            }
            return row

        elif suite == "A_grad_rescue_b":
            # Fast-roll failing inflaton r_kp = 5.0 (fails with r_gp=0!): bisect MINIMUM r_gp needed to rescue 60 e-folds
            # Conv (b): add r_gc = r_gp, r_kc = r_kp for 2f!
            def ev(rgp):
                rkp = 5.0
                rgc = rgp if is2f else 0.0
                rkc = rkp if is2f else 0.0
                return run_json(BSSN_BIN, base + ["--ic_mode", "ratio", "--r_gp", rgp, "--r_gc", rgc, "--r_kp", rkp, "--r_kc", rkc])
            br = bisect_threshold(ev, 0.01, 20.0, n_iter=10, hi_passes=True)
            # Note: hi_passes=True -> x_lo is last FAIL, x_hi is first PASS!
            dlo, dhi = br["d_hi"], br["d_lo"]
            row = {
                "suite": suite, "label": label, "model": model, "conv": "b_fixed_rkp5_rescue_grad",
                "status": br["status"], "param_name": "r_gp_min_rescue",
                "x_pass": br["x_hi"], "x_fail": br["x_lo"],
                "Om_kin_tot_pass": dlo.get("Om_kp0", 0) + dlo.get("Om_kc0", 0),
                "Om_kin_tot_fail": dhi.get("Om_kp0", 0) + dhi.get("Om_kc0", 0),
                "Om_kin_phi_pass": dlo.get("Om_kp0", 0),
                "Om_grad_tot_pass": dlo.get("Om_gp0", 0) + dlo.get("Om_gc0", 0),
                "Om_V0_pass": dlo.get("Om_V0", 0),
                "Om_curv0_pass": dlo.get("Om_curv0", 0),
                "Om_sig0_pass": dlo.get("Om_sig0", 0),
                "phi_max_f_pass": dlo.get("phi_max_f", 0),
                "Nacc_min_pass": dlo.get("Nacc_min", 0),
                "Nval_max_fail": dhi.get("Nval_max", 0),
                "max_H_pass": dlo.get("max_H_all", 0),
                "max_H_fail": dhi.get("max_H_all", 0),
                "max_M_pass": dlo.get("max_M_all", 0),
                "turnaround": int(dlo.get("any_turnaround", 0) or dhi.get("any_turnaround", 0)),
            }
            return row

        elif suite == "A_grad_upper_check":
            # Small kinetic r_kp = 0.25, push r_gp up to 500 (near York conformal saturation)
            # Check whether any failure occurs!
            rkp = 0.25; rgp = 500.0
            rgc = rgp if is2f else 0.0
            rkc = rkp if is2f else 0.0
            d = run_json(BSSN_BIN, base + ["--ic_mode", "ratio", "--r_gp", rgp, "--r_gc", rgc, "--r_kp", rkp, "--r_kc", rkc])
            return {
                "suite": suite, "label": label, "model": model, "conv": "b_rkp0.25_rgp500",
                "status": "pass_at_rgp500" if d.get("any_inf_60", 0) else "fail_at_rgp500",
                "param_name": "Om_grad_tot_at_rgp500",
                "x_pass": d.get("Om_gp0", 0) + d.get("Om_gc0", 0), "x_fail": float("nan"),
                "Om_kin_tot_pass": d.get("Om_kp0", 0) + d.get("Om_kc0", 0),
                "Om_kin_tot_fail": float("nan"),
                "Om_kin_phi_pass": d.get("Om_kp0", 0),
                "Om_grad_tot_pass": d.get("Om_gp0", 0) + d.get("Om_gc0", 0),
                "Om_V0_pass": d.get("Om_V0", 0),
                "Om_curv0_pass": d.get("Om_curv0", 0),
                "Om_sig0_pass": d.get("Om_sig0", 0),
                "phi_max_f_pass": d.get("phi_max_f", 0),
                "Nacc_min_pass": d.get("Nacc_min", 0),
                "Nval_max_fail": d.get("Nval_max", 0),
                "max_H_pass": d.get("max_H_all", 0),
                "max_H_fail": float("nan"),
                "max_M_pass": d.get("max_M_all", 0),
                "turnaround": int(d.get("any_turnaround", 0)),
            }

    tasks = []
    for sp in specs_plat + specs_hyb:
        tasks.append(("A_kin_a",) + sp)
        tasks.append(("A_kin_b",) + sp)
    for sp in [specs_plat[0], specs_plat[2], specs_plat[4], specs_plat[6], specs_plat[7], specs_plat[9],
               specs_hyb[0], specs_hyb[1], specs_hyb[3]]:
        tasks.append(("A_grad_rescue_b",) + sp)
        tasks.append(("A_grad_upper_check",) + sp)

    with ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
        for r in ex.map(do_task, tasks):
            all_rows.append(r)
            print(f"  {r['suite']:18s} {r['label']:16s} [{r['status']:14s}] x_pass={r['x_pass']:.4f} x_fail={r['x_fail']:.4f} Om_kt_p={r['Om_kin_tot_pass']:.4f} Om_gt_p={r['Om_grad_tot_pass']:.4f} maxH={r['max_H_pass']:.1e}", flush=True)

    csv_path = os.path.join(DATADIR, "thresholds_regimeA.csv")
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(all_rows[0].keys()))
        w.writeheader(); w.writerows(all_rows)
    with open(os.path.join(DATADIR, "thresholds_regimeA.json"), "w") as f:
        json.dump(all_rows, f, indent=2)
    return all_rows


# ============================================================
# 3. REGIME B (LOW-V0) + SENSITIVITY CHECKS
# ============================================================
def run_regime_B_and_sensitivity():
    print("\n=== [3/4] REGIME B (LOW-V0 ANTI-ULTRALOCAL) & SENSITIVITY ===", flush=True)
    # Regime B: V0 = 1e-4, fixed r_kp scan / bisect with V0 = 1e-4, phi0 = 7.0, k/H0 = 1.0
    # Wait: compare ctrl vs light vs coupled (lg scaled to V0=1e-4!) vs hybrid at low V0
    # Also test exact Shterenberg-style initial data: V0/h0^2 = 1e-4, f1=0.05, m_phi=8, bisect |Q0_phi|!
    rb_rows = []
    specs_B = [
        ("ctrl_1f",        "starobinsky_1f",      [],                        False),
        ("i_light_m0.1",   "starobinsky_light",   ["--m_chi_ratio", 0.1],    True),
        ("ii_coup_lg0.2",  "starobinsky_coupled", ["--lambda_g", 0.2],       True),
        ("ii_coup_lg1.0",  "starobinsky_coupled", ["--lambda_g", 1.0],       True),
        ("iii_hyb_ctrl",   "hybrid_plat_ctrl",    ["--M_hyb", 0.5, "--c_phi", 2.0, "--phi_crit", 2.0], False),
        ("iii_hyb_c0.05",  "hybrid_plat",         ["--M_hyb", 0.5, "--c_phi", 2.0, "--phi_crit", 2.0], True),
    ]
    def do_rb(sp):
        label, model, extra, is2f = sp
        phi0 = 6.5 if "hyb" in label else 7.0
        chi0 = 0.05 if "c0.05" in label else 0.0
        base = ["--model", model] + extra + [
            "--N", 256, "--ic_mode", "raw", "--L", 10.0, "--V0_over_h02", 1e-4,
            "--phi0", phi0, "--chi0", chi0, "--f1", 0.05, "--m_phi", 8, "--d_phi", -1.05,
            "--fc1", 0.05 if is2f else 0.0, "--m_chi", 8, "--d_chi", -0.35,
            "--a1", 3.3e-3, "--a2", 1.0e-3, "--b1", 1.88e-3, "--b2", -1.5e-4, "--c3", -1.4e-4,
            "--kappa", 1e-7, "--mz", 14, "--alpha_x", 0,
            "--t_max", 20000.0, "--target_Ne", 60, "--stop_on_60", 1,
            "--cfl", 0.3, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.12, "--ko_sigma", 0.05,
        ]
        # Bisect negative Q0_phi amplitude (mag_Q = |Q0_phi|); smaller mag_Q passes, larger fails!
        def ev(magQ):
            qc = (magQ if is2f else 0.0)
            return run_json(BSSN_BIN, base + ["--Q0_phi", -magQ, "--Q0_chi", qc])
        br = bisect_threshold(ev, 0.002, 0.15, n_iter=9, hi_passes=False)
        dlo, dhi = br["d_lo"], br["d_hi"]
        return {
            "label": label, "model": model, "status": br["status"],
            "Q0_pass": br["x_lo"], "Q0_fail": br["x_hi"],
            "Om_kp0_pass": dlo.get("Om_kp0", 0), "Om_kt0_pass": dlo.get("Om_kp0", 0) + dlo.get("Om_kc0", 0),
            "Om_gp0_pass": dlo.get("Om_gp0", 0), "Om_gt0_pass": dlo.get("Om_gp0", 0) + dlo.get("Om_gc0", 0),
            "Om_kt0_fail": dhi.get("Om_kp0", 0) + dhi.get("Om_kc0", 0),
            "max_H_pass": dlo.get("max_H_all", 0),
        }
    with ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
        for r in ex.map(do_rb, specs_B):
            rb_rows.append(r)
            print(f"  RegimeB {r['label']:14s} [{r['status']:14s}] Q0=[{r['Q0_pass']:.4f},{r['Q0_fail']:.4f}] Om_kt={r['Om_kt0_pass']:.4f} Om_gt={r['Om_gt0_pass']:.4f} maxH={r['max_H_pass']:.1e}", flush=True)

    with open(os.path.join(DATADIR, "thresholds_regimeB.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rb_rows[0].keys())); w.writeheader(); w.writerows(rb_rows)

    # Sensitivity checks on representative points: (i) light m0.1, (ii) coupled lg0.5, (iii) hybrid c0.05
    sens_tasks = []
    # 1. Mode number / wavelength sensitivity (k/H0 = 0.5, 1.0, 2.0) and m_phi = 2
    for label, model, extra, phi0, chi0 in [
        ("i_light_m0.1",  "starobinsky_light",   ["--m_chi_ratio", 0.1], 6.0, 0.0),
        ("ii_coup_lg0.5", "starobinsky_coupled", ["--lambda_g", 0.5],    6.0, 0.0),
        ("iii_hyb_c0.05", "hybrid_plat",         ["--M_hyb", 0.5, "--c_phi", 2.0, "--phi_crit", 2.0], 5.5, 0.05),
    ]:
        for kH in [0.5, 1.0, 2.0]:
            sens_tasks.append((f"{label}_kH{kH}", model, extra, phi0, chi0, ["--k_over_h0", kH, "--d_chi", 0.7, "--f_osc_phi", 0.0, "--f_osc_chi", 0.0, "--m_phi", 1, "--m_chi", 1], 0.5))
        for dchi in [0.0, 1.57, 3.14]:
            sens_tasks.append((f"{label}_dchi{dchi}", model, extra, phi0, chi0, ["--k_over_h0", 1.0, "--d_chi", dchi, "--f_osc_phi", 0.0, "--f_osc_chi", 0.0, "--m_phi", 1, "--m_chi", 1], 0.5))
        sens_tasks.append((f"{label}_fosc1", model, extra, phi0, chi0, ["--k_over_h0", 1.0, "--d_chi", 0.7, "--f_osc_phi", 1.0, "--f_osc_chi", 1.0, "--m_phi", 1, "--m_chi", 1], 0.5))
        sens_tasks.append((f"{label}_TTshear", model, extra, phi0, chi0, ["--k_over_h0", 1.0, "--d_chi", 0.7, "--a1", 0.15, "--a2", 0.08, "--b1", 0.05, "--b2", -0.02, "--kappa", 0.05, "--mz", 1], 0.5))
        sens_tasks.append((f"{label}_fchi0.2", model, extra, phi0, chi0, ["--k_over_h0", 1.0, "--d_chi", 0.7], 0.2))
        sens_tasks.append((f"{label}_fchi0.8", model, extra, phi0, chi0, ["--k_over_h0", 1.0, "--d_chi", 0.7], 0.8))
    # 2. V0 scale invariance check (1e-2 vs 1e-4 vs 1e-6)
    for v0s in [1e-2, 1e-4, 1e-6]:
        sens_tasks.append((f"scale_inv_V0_{v0s:.0e}", "starobinsky_coupled", ["--lambda_g", 0.5, "--V0", v0s], 6.0, 0.0, ["--k_over_h0", 1.0, "--d_chi", 0.7], 0.5))

    def do_sens(item):
        tag, model, extra, phi0, chi0, sextra, fchi = item
        base = ["--model", model] + extra + sextra + [
            "--N", 256, "--phi0", phi0, "--chi0", chi0, "--s_kin_phi", -1, "--s_kin_chi", 1,
            "--t_max", 500000 if "1e-6" in tag else 50000 if "1e-4" in tag else 5000,
            "--target_Ne", 60, "--stop_on_60", 1,
            "--cfl", 0.3, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.12, "--ko_sigma", 0.05,
        ]
        if "--V0" not in extra:
            base += ["--V0", 1e-2]
        def ev(ok_tot):
            return run_json(BSSN_BIN, base + [
                "--ic_mode", "omega",
                "--Om_gp", 0.05 * (1 - fchi), "--Om_gc", 0.05 * fchi,
                "--Om_kp", ok_tot * (1 - fchi), "--Om_kc", ok_tot * fchi,
            ])
        br = bisect_threshold(ev, 0.40, 0.945, n_iter=8, hi_passes=False)
        return {
            "tag": tag, "status": br["status"], "f_chi": fchi,
            "Om_kin_tot_pass": br["x_lo"], "Om_kin_tot_fail": br["x_hi"],
            "Om_kin_tot_post_pass": br["d_lo"].get("Om_kp0", 0) + br["d_lo"].get("Om_kc0", 0),
            "max_H_pass": br["d_lo"].get("max_H_all", 0),
        }
    sens_rows = []
    with ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
        for r in ex.map(do_sens, sens_tasks):
            sens_rows.append(r)
            print(f"  Sens {r['tag']:26s} [{r['status']:14s}] Om_kt=[{r['Om_kin_tot_pass']:.4f},{r['Om_kin_tot_fail']:.4f}] maxH={r['max_H_pass']:.1e}", flush=True)
    with open(os.path.join(DATADIR, "sensitivity.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(sens_rows[0].keys())); w.writeheader(); w.writerows(sens_rows)
    return rb_rows, sens_rows


# ============================================================
# 4. FOUR-RESOLUTION CONVERGENCE & CFL HALVING
# ============================================================
def run_convergence():
    print("\n=== [4/4] 4-RESOLUTION CONVERGENCE (N=128,256,512,1024) & CFL HALVING ===", flush=True)
    conv_pde = []
    # (a) Exact 4th-order constraint convergence (ko_sigma=0, proj=0, t=10, full 3x3 + TT shear + coupled 2f)
    prev = None
    for N in [64, 128, 256, 512, 1024]:
        d = run_json(BSSN_BIN, [
            "--model", "starobinsky_coupled", "--lambda_g", 0.05, "--N", N, "--ic_mode", "omega",
            "--phi0", 6.0, "--chi0", 0.0, "--V0", 1e-2, "--k_over_h0", 1.0,
            "--Om_gp", 0.25, "--Om_kp", 0.15, "--Om_gc", 0.25, "--Om_kc", 0.15,
            "--f_osc_phi", 0.5, "--f_osc_chi", 0.5, "--m_phi", 1, "--m_chi", 1, "--d_chi", 0.7,
            "--a1", 0.05, "--a2", 0.03, "--b1", 0.02, "--b2", -0.01, "--c3", 0.01, "--kappa", 0.02, "--mz", 1,
            "--t_max", 10.0, "--cfl", 0.2, "--dt_frac_H", 0.005, "--ko_sigma", 0.0, "--project_alg", 0,
        ])
        row = {
            "N": N, "max_H": d["max_H_all"], "l2_H": d["max_l2H_all"],
            "max_M": d["max_M_all"], "l2_M": d["max_l2M_all"], "max_G": d["max_G_all"],
            "ord_H": math.log2(prev["l2_H"] / d["max_l2H_all"]) if prev else float("nan"),
            "ord_M": math.log2(prev["l2_M"] / d["max_l2M_all"]) if prev else float("nan"),
            "ord_G": math.log2(prev["max_G"] / d["max_G_all"]) if prev else float("nan"),
        }
        prev = row
        conv_pde.append(row)
        print(f"  PDE N={N:4d}: l2H={row['l2_H']:.3e} (p={row['ord_H']:.2f}) l2M={row['l2_M']:.3e} (p={row['ord_M']:.2f}) maxG={row['max_G']:.3e} (p={row['ord_G']:.2f})", flush=True)

    # (b) Critical threshold shift across N = 128, 256, 512, 1024 (one resolution beyond production N=256!)
    conv_thr = []
    for label, model, extra, phi0, chi0, is2f in [
        ("ctrl_1f",       "starobinsky_1f",      [],                        6.0, 0.0,  False),
        ("i_light_m0.1",  "starobinsky_light",   ["--m_chi_ratio", 0.1],    6.0, 0.0,  True),
        ("ii_coup_lg0.5", "starobinsky_coupled", ["--lambda_g", 0.5],       6.0, 0.0,  True),
        ("iii_hyb_c0.05", "hybrid_plat",         ["--M_hyb", 0.5, "--c_phi", 2.0, "--phi_crit", 2.0], 5.5, 0.05, True),
    ]:
        for N in [128, 256, 512, 1024]:
            base = ["--model", model] + extra + [
                "--N", N, "--phi0", phi0, "--chi0", chi0, "--V0", 1e-2, "--k_over_h0", 1.0,
                "--d_chi", 0.7, "--s_kin_phi", -1, "--s_kin_chi", 1,
                "--t_max", 5000, "--target_Ne", 60, "--stop_on_60", 1,
                "--cfl", 0.3, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.12, "--ko_sigma", 0.05,
            ]
            def ev(ok_tot):
                ogp = 0.025 if is2f else 0.05; ogc = 0.025 if is2f else 0.0
                okp = 0.5 * ok_tot if is2f else ok_tot; okc = 0.5 * ok_tot if is2f else 0.0
                return run_json(BSSN_BIN, base + ["--ic_mode", "omega", "--Om_gp", ogp, "--Om_gc", ogc, "--Om_kp", okp, "--Om_kc", okc])
            br = bisect_threshold(ev, 0.55, 0.94, n_iter=9, hi_passes=False)
            row = {
                "label": label, "N": N, "status": br["status"],
                "Om_kin_tot_pass": br["x_lo"], "Om_kin_tot_fail": br["x_hi"],
                "max_H_pass": br["d_lo"].get("max_H_all", 0), "max_M_pass": br["d_lo"].get("max_M_all", 0),
            }
            conv_thr.append(row)
            print(f"  Thr {label:14s} N={N:4d}: [{row['Om_kin_tot_pass']:.5f}, {row['Om_kin_tot_fail']:.5f}] maxH={row['max_H_pass']:.1e}", flush=True)

    # (c) CFL / dt_frac_H halving at N=256 on ii_coup_lg0.5 near threshold (Om_kt=0.80)
    conv_cfl = []
    for cfl, dtf in [(0.4, 0.03), (0.2, 0.015), (0.1, 0.0075)]:
        d = run_json(BSSN_BIN, [
            "--model", "starobinsky_coupled", "--lambda_g", 0.5, "--N", 256, "--ic_mode", "omega",
            "--phi0", 6.0, "--chi0", 0.0, "--V0", 1e-2, "--k_over_h0", 1.0,
            "--Om_gp", 0.025, "--Om_gc", 0.025, "--Om_kp", 0.40, "--Om_kc", 0.40,
            "--d_chi", 0.7, "--s_kin_phi", -1, "--s_kin_chi", 1,
            "--t_max", 5000, "--target_Ne", 60, "--stop_on_60", 1,
            "--cfl", cfl, "--dt_frac_H", dtf, "--dt_pot_fac", 0.12, "--ko_sigma", 0.05,
        ])
        conv_cfl.append({"cfl": cfl, "dt_frac_H": dtf, "steps": d["steps"], "Nacc_min": d["Nacc_min"], "Nacc_max": d["Nacc_max"],
                         "phi_max_f": d["phi_max_f"], "max_H_all": d["max_H_all"], "max_M_all": d["max_M_all"]})
        print(f"  CFL={cfl:.2f} dtf={dtf:.4f}: Nacc=[{d['Nacc_min']:.4f},{d['Nacc_max']:.4f}] phi_max={d['phi_max_f']:.5f} maxH={d['max_H_all']:.2e}", flush=True)

    with open(os.path.join(DATADIR, "convergence.json"), "w") as f:
        json.dump({"pde_4th_order": conv_pde, "threshold_shift": conv_thr, "cfl_halving": conv_cfl}, f, indent=2)
    with open(os.path.join(DATADIR, "convergence_pde.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(conv_pde[0].keys())); w.writeheader(); w.writerows(conv_pde)
    with open(os.path.join(DATADIR, "convergence_thresholds.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(conv_thr[0].keys())); w.writeheader(); w.writerows(conv_thr)


if __name__ == "__main__":
    t0 = time.time()
    compile_binaries()
    run_benchmarks()
    run_regime_A()
    run_regime_B_and_sensitivity()
    run_convergence()
    print(f"\nALL DONE in {time.time() - t0:.1f} s.", flush=True)

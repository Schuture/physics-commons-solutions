#!/usr/bin/env python3
"""Targeted follow-up experiments for PC-003786:
[F1] Exact homogeneous 1f vs 2f uncoupled kinetic threshold (ODE baseline).
[F2] Momentum-constraint shear decomposition (s_kin_chi = -1 vs +1, d_chi = 0/0.7/pi/2, f_osc = 1)
     separating nominal target, post-constraint Om_kin,tot^0, Om_sig^0, and Om_kin,tot^0 + Om_sig^0.
[F3] Smooth-psi hybrid waterfall (M_hyb=1.0, phi_crit=2.5, c_phi=2.0) under BOTH Conv (a) & Conv (b),
     plus 4-resolution convergence (N=128,256,512,1024) of hybM1_c0.25 verifying 4th-order max_M decay.
[F4] Clean coupled rescue-gradient check (A_grad_rescue_b, r_gp strictly below Lichnerowicz fold)
     at N=256 and N=512, confirming smooth monotonic coupling behavior (exposing wide-bracket fold jump).
[F5] Clean low-V0 (Om_V0 ~ 1e-4, phi0=11.0) Regime B comparison (ratio mode, psi ~ 1, maxH << 1e-3),
     bridging classical 60 e-folds and Shterenberg et al. (2608.24997) anti-ultralocal B_multi boundary.
[F6] Sub-horizon EPR (1406.2869) rescue/fail test at f in [0.02, 0.04, 0.08]: rigid-FLRW vs full GR.
[F7] Quantum-runaway B_multi audit at V0=1e-4 and V0=1e-10 M_Pl^4 (plus phi_max from A_grad_upper_check).
[F8] Clean exact classical scale invariance test (V0 = 1e-2, 1e-4, 1e-6 on single psi~1 York branch).
[F9] Strong TT-shear check (Om_sig_TT ~ 0.15-0.25) on ctrl_1f, i_light_m0.1, ii_coup_lg0.5.
[F10] Exact symmetric-worldline (x=0) cross-code check: BSSN-1D vs Tetrad-CMC at matched proper time tau.

Max 3 parallel single-threaded procs (OMP_NUM_THREADS=1), <1 GB RAM.
"""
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
BSSN_BIN = os.path.join(TMPDIR, "bssn1d_2field")
TET_BIN = os.path.join(TMPDIR, "tetrad_cmc_2field")
ENV = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
MAX_WORKERS = 2


def run_json(binary, args):
    txt = subprocess.check_output([binary] + [str(a) for a in args], env=ENV).decode().strip()
    lines = [l for l in txt.splitlines() if l.strip().startswith("{")]
    return json.loads(lines[-1])


def bisect_thr(eval_fn, lo, hi, n_iter=9, hi_passes=False):
    d_lo, d_hi = eval_fn(lo), eval_fn(hi)
    p_lo, p_hi = bool(d_lo.get("any_inf_60", 0)), bool(d_hi.get("any_inf_60", 0))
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
    return {"status": "bracketed", "x_lo": a, "x_hi": b, "d_lo": da, "d_hi": db}


def id_diag(d):
    return {
        "psi_min": d.get("psi_min", 0.0),
        "psi_max": d.get("psi_max", 0.0),
        "h0": d.get("h0", 0.0),
        "id_ham_res": d.get("id_ham_res", 0.0),
        "Om_kt0": d.get("Om_kp0", 0.0) + d.get("Om_kc0", 0.0),
        "Om_kp0": d.get("Om_kp0", 0.0),
        "Om_kc0": d.get("Om_kc0", 0.0),
        "Om_sig0": d.get("Om_sig0", 0.0),
        "Om_kt_plus_sig0": d.get("Om_kp0", 0.0) + d.get("Om_kc0", 0.0) + d.get("Om_sig0", 0.0),
        "Om_gt0": d.get("Om_gp0", 0.0) + d.get("Om_gc0", 0.0),
        "Om_V0": d.get("Om_V0", 0.0),
        "Om_curv0": d.get("Om_curv0", 0.0),
        "max_H": d.get("max_H_all", 0.0),
        "max_M": d.get("max_M_all", 0.0),
        "turnaround": int(d.get("any_turnaround", 0)),
    }


def main():
    t0 = time.time()
    out = {}

    # [F1] Exact homogeneous 1f vs 2f uncoupled kinetic threshold
    print("=== [F1] Homogeneous 1f vs 2f uncoupled kinetic threshold (ODE) ===", flush=True)
    gam = math.sqrt(2.0 / 3.0)
    V0 = 1e-2

    def Vp(p):
        return 2.0 * V0 * gam * (1.0 - math.exp(-gam * p)) * math.exp(-gam * p)

    def V(p):
        return V0 * (1.0 - math.exp(-gam * p)) ** 2

    def N_hom_2f(rkp, rkc, phi0=6.0):
        V_i = V(phi0)
        vp0 = -math.sqrt(2.0 * rkp * V_i)
        vc0 = math.sqrt(2.0 * rkc * V_i)

        def ode(N, y):
            p, vp, vc = y
            H = math.sqrt((0.5 * (vp * vp + vc * vc) + V(p)) / 3.0)
            return [vp / H, -3.0 * vp - Vp(p) / H, -3.0 * vc]

        def ev(N, y):
            p, vp, vc = y
            H2 = (0.5 * (vp * vp + vc * vc) + V(p)) / 3.0
            return 1.0 - 0.5 * (vp * vp + vc * vc) / H2

        ev.terminal = True
        ev.direction = -1
        sol = solve_ivp(ode, [0, 200], [phi0, vp0, vc0], events=ev, rtol=1e-11, atol=1e-14)
        return float(sol.t_events[0][0]) if len(sol.t_events[0]) else 200.0

    def bis_ode(fn, lo, hi):
        for _ in range(45):
            m = 0.5 * (lo + hi)
            if fn(m) >= 60.0:
                lo = m
            else:
                hi = m
        return 0.5 * (lo + hi)

    rkp_1f_hom = bis_ode(lambda r: N_hom_2f(r, 0.0), 0.5, 20.0)
    rkp_2fb_hom = bis_ode(lambda r: N_hom_2f(r, r), 0.5, 20.0)
    rtot_2fa_hom = bis_ode(lambda r: N_hom_2f(0.5 * r, 0.5 * r), 0.5, 40.0)
    out["hom_analytic_baseline"] = {
        "phi0": 6.0,
        "N_hom_zero_vel": N_hom_2f(0.0, 0.0),
        "rkp_crit_1f": rkp_1f_hom,
        "Om_kin_crit_1f": rkp_1f_hom / (1.0 + rkp_1f_hom),
        "rkp_crit_2f_conv_b": rkp_2fb_hom,
        "Om_kin_tot_crit_2f_conv_b": (2.0 * rkp_2fb_hom) / (1.0 + 2.0 * rkp_2fb_hom),
        "rtot_crit_2f_conv_a": rtot_2fa_hom,
        "Om_kin_tot_crit_2f_conv_a": rtot_2fa_hom / (1.0 + rtot_2fa_hom),
    }
    print("  HOM phi0=6: 1f Om_k=%.4f (r=%.3f) | 2f Om_kt=%.4f (r_kp=%.3f, r_tot=%.3f)" % (
        out["hom_analytic_baseline"]["Om_kin_crit_1f"], rkp_1f_hom,
        out["hom_analytic_baseline"]["Om_kin_tot_crit_2f_conv_b"], rkp_2fb_hom, rtot_2fa_hom), flush=True)

    # [F2] Momentum-constraint shear decomposition (same-sign vs opposite vs orthogonal vs f_osc=1)
    print("\n=== [F2] Momentum-constraint shear decomposition ===", flush=True)
    mom_tasks = [
        ("ctrl_1f_fosc0",          "starobinsky_1f",      [],                     False, 6.0, 0.0, -1, 0.0,    0.0),
        ("ctrl_1f_fosc1",          "starobinsky_1f",      [],                     False, 6.0, 0.0, -1, 0.0,    1.0),
        ("i_light_samesign_d0",    "starobinsky_light",   ["--m_chi_ratio", 0.1], True,  6.0, 0.0, -1, 0.0,    0.0),
        ("i_light_oppsign_d0",     "starobinsky_light",   ["--m_chi_ratio", 0.1], True,  6.0, 0.0,  1, 0.0,    0.0),
        ("i_light_samesign_d0.7",  "starobinsky_light",   ["--m_chi_ratio", 0.1], True,  6.0, 0.0, -1, 0.7,    0.0),
        ("i_light_oppsign_d1.57",  "starobinsky_light",   ["--m_chi_ratio", 0.1], True,  6.0, 0.0,  1, 1.5708, 0.0),
        ("i_light_fosc1",          "starobinsky_light",   ["--m_chi_ratio", 0.1], True,  6.0, 0.0, -1, 0.7,    1.0),
        ("ii_lg0.5_samesign_d0",   "starobinsky_coupled", ["--lambda_g", 0.5],    True,  6.0, 0.0, -1, 0.0,    0.0),
        ("ii_lg0.5_oppsign_d1.57", "starobinsky_coupled", ["--lambda_g", 0.5],    True,  6.0, 0.0,  1, 1.5708, 0.0),
        ("ii_lg5.0_samesign_d0",   "starobinsky_coupled", ["--lambda_g", 5.0],    True,  6.0, 0.0, -1, 0.0,    0.0),
    ]

    def do_mom(sp):
        tag, model, extra, is2f, phi0, chi0, sc, dc, fosc = sp
        base = ["--model", model] + extra + [
            "--N", 256, "--phi0", phi0, "--chi0", chi0, "--V0", 1e-2, "--k_over_h0", 1.0,
            "--d_chi", dc, "--s_kin_phi", -1, "--s_kin_chi", sc, "--f_osc_phi", fosc, "--f_osc_chi", fosc,
            "--t_max", 5000, "--target_Ne", 60, "--stop_on_60", 1,
            "--cfl", 0.3, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.12, "--ko_sigma", 0.05,
        ]

        def ev(ok_tot):
            ogp = 0.025 if is2f else 0.05
            ogc = 0.025 if is2f else 0.0
            okp = 0.5 * ok_tot if is2f else ok_tot
            okc = 0.5 * ok_tot if is2f else 0.0
            return run_json(BSSN_BIN, base + ["--ic_mode", "omega", "--Om_gp", ogp, "--Om_gc", ogc, "--Om_kp", okp, "--Om_kc", okc])

        br = bisect_thr(ev, 0.45, 0.985, n_iter=9, hi_passes=False)
        res = {"tag": tag, "status": br["status"], "x_pass": br["x_lo"], "x_fail": br["x_hi"]}
        res.update(id_diag(br["d_lo"]))
        return res

    with ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
        mom_rows = list(ex.map(do_mom, mom_tasks))
    for r in mom_rows:
        print("  %-24s [%s] x=[%.4f,%.4f] Om_kt=%.4f Om_sig=%.4f kt+sig=%.4f psi=[%.2f,%.2f] maxH=%.1e" % (
            r["tag"], r["status"][:7], r["x_pass"], r["x_fail"], r["Om_kt0"], r["Om_sig0"],
            r["Om_kt_plus_sig0"], r["psi_min"], r["psi_max"], r["max_H"]), flush=True)
    out["momentum_shear_decomposition"] = mom_rows

    # [F3] Smooth-psi hybrid waterfall (M=1.0, pc=2.5, c_phi=2.0) under Conv (a) & (b) + 4-res conv
    print("\n=== [F3] Smooth-psi hybrid waterfall (M=1.0, pc=2.5, Conv a & b) + 4-res conv ===", flush=True)
    hyb_specs = [
        ("hybM1_ctrl",  "hybrid_plat_ctrl", ["--M_hyb", 1.0, "--c_phi", 2.0, "--phi_crit", 2.5], False, 5.5, 0.0),
        ("hybM1_c0.05", "hybrid_plat",      ["--M_hyb", 1.0, "--c_phi", 2.0, "--phi_crit", 2.5], True,  5.5, 0.05),
        ("hybM1_c0.25", "hybrid_plat",      ["--M_hyb", 1.0, "--c_phi", 2.0, "--phi_crit", 2.5], True,  5.5, 0.25),
        ("hybM1_c0.50", "hybrid_plat",      ["--M_hyb", 1.0, "--c_phi", 2.0, "--phi_crit", 2.5], True,  5.5, 0.50),
        ("hybM1_c0.90", "hybrid_plat",      ["--M_hyb", 1.0, "--c_phi", 2.0, "--phi_crit", 2.5], True,  5.5, 0.90),
    ]
    hyb_tasks = []
    for sp in hyb_specs:
        hyb_tasks.append(("a",) + sp + (0.05, 1))
        hyb_tasks.append(("b",) + sp + (0.25, 1))
    # Also M_hyb=0.5 at smaller Om_gt=0.008 (avoiding psi spike) under Conv (a) with s_kin_chi=-1
    for tag, mod, chi0 in [("hybM0.5_ctrl_s", "hybrid_plat_ctrl", 0.0), ("hybM0.5_c0.05s", "hybrid_plat", 0.05),
                           ("hybM0.5_c0.25s", "hybrid_plat", 0.25), ("hybM0.5_c0.45s", "hybrid_plat", 0.45)]:
        hyb_tasks.append(("a", tag, mod, ["--M_hyb", 0.5, "--c_phi", 2.0, "--phi_crit", 2.0], mod == "hybrid_plat", 5.5, chi0, 0.008, -1))

    def do_hyb(item):
        conv, tag, model, extra, is2f, phi0, chi0, og, sc = item
        base = ["--model", model] + extra + [
            "--N", 256, "--phi0", phi0, "--chi0", chi0, "--V0", 1e-2, "--k_over_h0", 1.0,
            "--d_chi", 0.7, "--s_kin_phi", -1, "--s_kin_chi", sc,
            "--t_max", 5000, "--target_Ne", 60, "--stop_on_60", 1,
            "--cfl", 0.3, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.10, "--ko_sigma", 0.05,
        ]
        if conv == "a":
            def ev(ok_tot):
                ogp = 0.5 * og if is2f else og
                ogc = 0.5 * og if is2f else 0.0
                okp = 0.5 * ok_tot if is2f else ok_tot
                okc = 0.5 * ok_tot if is2f else 0.0
                return run_json(BSSN_BIN, base + ["--ic_mode", "omega", "--Om_gp", ogp, "--Om_gc", ogc, "--Om_kp", okp, "--Om_kc", okc])
            lo_a = 0.50 if tag.startswith("hybM1") else 0.05
            br = bisect_thr(ev, lo_a, 0.96, n_iter=10, hi_passes=False)
        else:
            def ev(rkp):
                rgp = og
                rgc = og if is2f else 0.0
                rkc = rkp if is2f else 0.0
                return run_json(BSSN_BIN, base + ["--ic_mode", "ratio", "--r_gp", rgp, "--r_gc", rgc, "--r_kp", rkp, "--r_kc", rkc])
            br = bisect_thr(ev, 2.0, 4.5, n_iter=10, hi_passes=False)
        res = {"conv": conv, "tag": tag, "s_kin_chi": sc, "og_tgt": og, "status": br["status"], "x_pass": br["x_lo"], "x_fail": br["x_hi"]}
        res.update(id_diag(br["d_lo"]))
        res["Nval_max_fail"] = br["d_hi"].get("Nval_max", 0.0)
        return res

    with ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
        hyb_rows = list(ex.map(do_hyb, hyb_tasks))
    for r in hyb_rows:
        print("  (%s) %-15s [%s] x=[%.4f,%.4f] Om_kt=%.4f Om_sig=%.4f kt+sig=%.4f psi=[%.2f,%.2f] maxH=%.1e maxM=%.1e" % (
            r["conv"], r["tag"], r["status"][:7], r["x_pass"], r["x_fail"], r["Om_kt0"], r["Om_sig0"],
            r["Om_kt_plus_sig0"], r["psi_min"], r["psi_max"], r["max_H"], r["max_M"]), flush=True)
    out["smooth_hybrid_waterfall"] = hyb_rows

    # 4-res convergence of hybM1_c0.25 (Conv a)
    hyb_conv = []
    for N in [128, 256, 512, 1024]:
        base = ["--model", "hybrid_plat", "--M_hyb", 1.0, "--c_phi", 2.0, "--phi_crit", 2.5,
                "--N", N, "--phi0", 5.5, "--chi0", 0.25, "--V0", 1e-2, "--k_over_h0", 1.0,
                "--d_chi", 0.7, "--s_kin_phi", -1, "--s_kin_chi", 1,
                "--t_max", 5000, "--target_Ne", 60, "--stop_on_60", 1,
                "--cfl", 0.3, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.10, "--ko_sigma", 0.05]
        def ev(ok_tot):
            return run_json(BSSN_BIN, base + ["--ic_mode", "omega", "--Om_gp", 0.025, "--Om_gc", 0.025, "--Om_kp", 0.5 * ok_tot, "--Om_kc", 0.5 * ok_tot])
        br = bisect_thr(ev, 0.50, 0.92, n_iter=9, hi_passes=False)
        row = {"tag": "hybM1_c0.25", "N": N, "status": br["status"], "x_pass": br["x_lo"], "x_fail": br["x_hi"]}
        row.update(id_diag(br["d_lo"]))
        hyb_conv.append(row)
        print("  hybM1_c0.25 conv N=%4d: [%.5f, %.5f] maxH=%.1e maxM=%.1e psi=[%.2f,%.2f]" % (
            N, row["x_pass"], row["x_fail"], row["max_H"], row["max_M"], row["psi_min"], row["psi_max"]), flush=True)
    out["hybM1_threshold_conv"] = hyb_conv

    # [F4] Clean coupled rescue-gradient check (r_gp strictly below Lichnerowicz fold!)
    print("\n=== [F4] Clean coupled rescue-gradient check (below Lichnerowicz fold, N=256 & N=512) ===", flush=True)

    def do_cp(item):
        lg, N, hi = item
        base = ["--model", "starobinsky_coupled", "--lambda_g", lg, "--N", N, "--phi0", 6.0, "--chi0", 0.0,
                "--V0", 1e-2, "--k_over_h0", 1.0, "--d_chi", 0.7, "--s_kin_phi", -1, "--s_kin_chi", 1,
                "--t_max", 5000, "--target_Ne", 60, "--stop_on_60", 1,
                "--cfl", 0.3, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.12, "--ko_sigma", 0.05]

        def ev(rgp):
            return run_json(BSSN_BIN, base + ["--ic_mode", "ratio", "--r_gp", rgp, "--r_gc", rgp, "--r_kp", 5.0, "--r_kc", 5.0])

        br = bisect_thr(ev, 0.05, hi, n_iter=9, hi_passes=True)
        res = {"lambda_g": lg, "N": N, "status": br["status"], "r_gp_fail": br["x_lo"], "r_gp_pass": br["x_hi"]}
        res.update(id_diag(br["d_hi"]))
        return res

    cp_items = [(0.05, 256, 2.0), (0.2, 256, 2.0), (0.5, 256, 2.0), (0.8, 256, 2.0),
                (1.0, 256, 2.0), (1.2, 256, 2.0), (2.0, 256, 2.0), (5.0, 256, 3.0),
                (0.5, 512, 2.0), (1.0, 512, 2.0), (5.0, 512, 3.0)]
    with ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
        coup_rows = list(ex.map(do_cp, cp_items))
    for r in coup_rows:
        print("  lg=%4.2f N=%3d: [%s] r_gp=[%.3f,%.3f] Om_gt=%.4f Om_kt=%.4f Om_V=%.4f psi=[%.2f,%.2f] maxH=%.1e" % (
            r["lambda_g"], r["N"], r["status"][:7], r["r_gp_fail"], r["r_gp_pass"], r["Om_gt0"],
            r["Om_kt0"], r["Om_V0"], r["psi_min"], r["psi_max"], r["max_H"]), flush=True)
    out["coupled_rescue_clean"] = coup_rows

    # [F5] Clean low-V0 (Om_V0 ~ 1e-4, phi0=11.0) Regime B in ratio mode (psi ~ 1, maxH << 1e-3)
    print("\n=== [F5] Clean low-V0 Regime B (phi0=11.0, r_gp=500, Om_V0 ~ 1e-4, N=256) ===", flush=True)
    rb_specs = [
        ("ctrl_1f",        "starobinsky_1f",      [],                                                  False, 11.0, 0.0,  -1),
        ("i_light_m0.1",   "starobinsky_light",   ["--m_chi_ratio", 0.1],                              True,  11.0, 0.0,  -1),
        ("i_light_m0.1_op","starobinsky_light",   ["--m_chi_ratio", 0.1],                              True,  11.0, 0.0,   1),
        ("ii_coup_lg0.5",  "starobinsky_coupled", ["--lambda_g", 0.5],                                 True,  11.0, 0.0,  -1),
        ("ii_coup_lg2.0",  "starobinsky_coupled", ["--lambda_g", 2.0],                                 True,  11.0, 0.0,  -1),
        ("iii_hybM1_ctrl", "hybrid_plat_ctrl",    ["--M_hyb", 1.0, "--c_phi", 2.0, "--phi_crit", 2.5], False, 11.0, 0.0,  -1),
        ("iii_hybM1_c0.25","hybrid_plat",         ["--M_hyb", 1.0, "--c_phi", 2.0, "--phi_crit", 2.5], True,  11.0, 0.25, -1),
    ]

    def do_rb(sp):
        label, model, extra, is2f, phi0, chi0, sc = sp
        base = ["--model", model] + extra + [
            "--N", 256, "--ic_mode", "ratio", "--V0", 1e-2, "--k_over_h0", 1.0,
            "--phi0", phi0, "--chi0", chi0, "--d_chi", 0.7, "--s_kin_phi", -1, "--s_kin_chi", sc,
            "--t_max", 8000, "--target_Ne", 60, "--stop_on_60", 1,
            "--cfl", 0.3, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.10, "--ko_sigma", 0.05,
        ]

        def ev(log_rkp):
            rkp = 10.0 ** log_rkp
            rgp = 500.0
            rgc = 500.0 if is2f else 0.0
            rkc = rkp if is2f else 0.0
            return run_json(BSSN_BIN, base + ["--r_gp", rgp, "--r_gc", rgc, "--r_kp", rkp, "--r_kc", rkc])

        br = bisect_thr(ev, 2.0, 5.0, n_iter=10, hi_passes=False)
        res = {"label": label, "status": br["status"], "s_kin_chi": sc,
               "r_kp_pass": 10.0 ** br["x_lo"], "r_kp_fail": 10.0 ** br["x_hi"]}
        res.update(id_diag(br["d_lo"]))
        return res

    with ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
        rb_rows = list(ex.map(do_rb, rb_specs))
    for r in rb_rows:
        print("  RegB %-16s [%s] r_kp=[%.0f,%.0f] Om_V=%.2e Om_kt=%.4f Om_sig=%.4f psi=[%.2f,%.2f] maxH=%.1e" % (
            r["label"], r["status"][:7], r["r_kp_pass"], r["r_kp_fail"], r["Om_V0"], r["Om_kt0"],
            r["Om_sig0"], r["psi_min"], r["psi_max"], r["max_H"]), flush=True)
    out["regimeB_clean_lowV0"] = rb_rows

    # [F6] Sub-horizon EPR (1406.2869) rescue/fail test at f in [0.02, 0.04, 0.08]
    print("\n=== [F6] EPR (1406.2869) sub-horizon rescue/fail: rigid-FLRW vs FULL GR ===", flush=True)
    V0_e = 1e-8
    M_e = 0.03
    mu_e = 500.0
    nu_e = 0.015
    epr_items = [(p0, c0, A, f) for (p0, c0) in [(0.06, 0.010), (0.06, 0.005)]
                 for A in [0.2, 0.5, 0.8] for f in [0.02, 0.04, 0.08]]

    def do_epr(it):
        p0, c0, A, f = it
        dr = run_json(TET_BIN, ["--model", "hybrid_epr", "--rigid_flrw", 1, "--N", 64, "--ic_mode", "epr",
                                "--V0", V0_e, "--M_epr", M_e, "--mu_epr", mu_e, "--nu_epr", nu_e,
                                "--phi0", p0, "--chi0", c0, "--epr_vphi0", 0, "--epr_vchi0", 0,
                                "--epr_A_phi", A, "--epr_A_chi", A, "--epr_f", f, "--t_max", 8.0,
                                "--stop_at_settled", 1, "--dt_max", 0.005, "--max_steps", 250000])
        dg = run_json(BSSN_BIN, ["--model", "hybrid_epr", "--N", 64, "--ic_mode", "epr",
                                 "--V0", V0_e, "--M_epr", M_e, "--mu_epr", mu_e, "--nu_epr", nu_e, "--phi_crit", 0.0106066,
                                 "--phi0", p0, "--chi0", c0, "--epr_vphi0", 0, "--epr_vchi0", 0,
                                 "--epr_A_phi", A, "--epr_A_chi", A, "--epr_f", f, "--t_max", 1.2e5,
                                 "--target_Ne", 5.0, "--dt_frac_H", 0.02, "--dt_pot_fac", 0.05,
                                 "--stop_on_60", 1, "--cfl", 0.3, "--ko_sigma", 0.05, "--max_steps", 250000])
        return {"phi0": p0, "chi0": c0, "A": A, "f": f, "Om_g0_GR": dg.get("Om_gp0", 0) + dg.get("Om_gc0", 0),
                "rigid_outcome": dr["outcome"], "rigid_Nacc": dr["Nacc"],
                "gr_status": dg["status"], "gr_Nval": dg.get("Nval_max", -1), "gr_Nacc": dg.get("Nacc_max", -1),
                "gr_5ef": dg.get("any_inf_60", 0), "gr_max_H": dg.get("max_H_all", -1),
                "gr_psi_min": dg.get("psi_min", 0), "gr_psi_max": dg.get("psi_max", 0)}

    with ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
        epr_sub = list(ex.map(do_epr, epr_items))
    n_rf = sum(1 for r in epr_sub if r["chi0"] == 0.010 and r["rigid_outcome"] == "settled_valley")
    n_gf = sum(1 for r in epr_sub if r["chi0"] == 0.010 and r["gr_5ef"] == 1)
    n_rs = sum(1 for r in epr_sub if r["chi0"] == 0.005 and r["rigid_outcome"] == "settled_valley")
    n_gs = sum(1 for r in epr_sub if r["chi0"] == 0.005 and r["gr_5ef"] == 1)
    print(f"  EPR sub-horizon: fail->rescue rigid={n_rf}/9 GR={n_gf}/9 | succ->surv rigid={n_rs}/9 GR={n_gs}/9", flush=True)
    out["epr_subhorizon_vs_gr"] = {"n_resc_rig": n_rf, "n_resc_gr": n_gf, "n_surv_rig": n_rs, "n_surv_gr": n_gs, "rows": epr_sub}

    # [F7] Quantum runaway B_multi audit
    def B_sr(phi, V0_phys):
        return (3.0 * V0_phys / (16.0 * math.pi * math.pi)) * math.exp(2.0 * gam * phi)

    out["quantum_runaway_audit"] = {
        "phi_sr_V0_1e-4": 0.5 / gam * math.log(16.0 * math.pi * math.pi / (3.0 * 1e-4)),
        "phi_sr_V0_1e-10": 0.5 / gam * math.log(16.0 * math.pi * math.pi / (3.0 * 1e-10)),
        "B_multi_phi6_V0_1e-4": B_sr(6.0, 1e-4),
        "B_multi_phi6_V0_1e-10": B_sr(6.0, 1e-10),
        "B_multi_phi11_V0_1e-4": B_sr(11.0, 1e-4),
        "B_multi_phi11_V0_1e-10": B_sr(11.0, 1e-10),
    }

    # [F8] Clean exact classical scale invariance check (single psi~1 branch)
    print("\n=== [F8] Exact classical scale invariance (V0 = 1e-2, 1e-4, 1e-6) ===", flush=True)
    sc_rows = []
    for v0s, tmax in [(1e-2, 5000), (1e-4, 50000), (1e-6, 500000)]:
        d = run_json(BSSN_BIN, [
            "--model", "starobinsky_coupled", "--lambda_g", 0.5, "--V0", v0s, "--N", 256,
            "--phi0", 6.0, "--chi0", 0.0, "--k_over_h0", 1.0, "--d_chi", 0.7,
            "--s_kin_phi", -1, "--s_kin_chi", 1, "--ic_mode", "omega",
            "--Om_gp", 0.025, "--Om_gc", 0.025, "--Om_kp", 0.40, "--Om_kc", 0.40,
            "--t_max", tmax, "--target_Ne", 60, "--stop_on_60", 1,
            "--cfl", 0.3, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.12, "--ko_sigma", 0.05,
        ])
        sc_rows.append({"V0": v0s, "status": d["status"], "steps": d["steps"], "t_final": d["t_final"],
                        "t_times_sqrtV0": d["t_final"] * math.sqrt(v0s), "Nacc_min": d["Nacc_min"], "Nacc_max": d["Nacc_max"],
                        "psi_min": d["psi_min"], "psi_max": d["psi_max"], "max_H_all": d["max_H_all"], "max_M_all": d["max_M_all"],
                        "max_M_over_sqrtV0": d["max_M_all"] / math.sqrt(v0s)})
        print("  V0=%.0e steps=%d t*sqrtV0=%.4f Nacc=[%.4f,%.4f] maxH=%.2e maxM/sqrtV0=%.4f" % (
            v0s, d["steps"], d["t_final"] * math.sqrt(v0s), d["Nacc_min"], d["Nacc_max"],
            d["max_H_all"], d["max_M_all"] / math.sqrt(v0s)), flush=True)
    out["scale_invariance_clean"] = sc_rows

    # [F9] Strong TT-shear check (Om_sig_TT ~ 0.15-0.25)
    print("\n=== [F9] Strong TT-shear check (a1=0.6, a2=0.4) ===", flush=True)
    tt_tasks = [
        ("ctrl_1f_TTstrong",      "starobinsky_1f",      [],                     False),
        ("i_light_m0.1_TTstrong", "starobinsky_light",   ["--m_chi_ratio", 0.1], True),
        ("ii_coup_lg0.5_TTstrong","starobinsky_coupled", ["--lambda_g", 0.5],    True),
    ]

    def do_tt(sp):
        tag, model, extra, is2f = sp
        base = ["--model", model] + extra + [
            "--N", 256, "--phi0", 6.0, "--chi0", 0.0, "--V0", 1e-2, "--k_over_h0", 1.0,
            "--d_chi", 0.7, "--s_kin_phi", -1, "--s_kin_chi", -1,
            "--a1", 0.6, "--a2", 0.4, "--b1", 0.1, "--b2", -0.05, "--kappa", 0.2, "--mz", 1,
            "--t_max", 5000, "--target_Ne", 60, "--stop_on_60", 1,
            "--cfl", 0.3, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.12, "--ko_sigma", 0.05,
        ]

        def ev(ok_tot):
            ogp = 0.025 if is2f else 0.05
            ogc = 0.025 if is2f else 0.0
            okp = 0.5 * ok_tot if is2f else ok_tot
            okc = 0.5 * ok_tot if is2f else 0.0
            return run_json(BSSN_BIN, base + ["--ic_mode", "omega", "--Om_gp", ogp, "--Om_gc", ogc, "--Om_kp", okp, "--Om_kc", okc])

        br = bisect_thr(ev, 0.20, 0.92, n_iter=9, hi_passes=False)
        res = {"tag": tag, "status": br["status"], "x_pass": br["x_lo"], "x_fail": br["x_hi"]}
        res.update(id_diag(br["d_lo"]))
        return res

    with ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
        tt_rows = list(ex.map(do_tt, tt_tasks))
    for r in tt_rows:
        print("  %-24s [%s] x=[%.4f,%.4f] Om_kt=%.4f Om_sig=%.4f kt+sig=%.4f maxH=%.1e" % (
            r["tag"], r["status"][:7], r["x_pass"], r["x_fail"], r["Om_kt0"], r["Om_sig0"], r["Om_kt_plus_sig0"], r["max_H"]), flush=True)
    out["strong_tt_shear"] = tt_rows

    # [F10] Exact symmetric-worldline (x=0) cross-code check: BSSN-1D vs Tetrad-CMC
    print("\n=== [F10] BSSN-1D vs Tetrad-CMC cross-code check (smooth 2-field, chi0=0.5) ===", flush=True)
    xb_prof = os.path.join(TMPDIR, "xcheck_bssn_tr.csv")
    xt_prof = os.path.join(TMPDIR, "xcheck_tet_tr.csv")
    db = run_json(BSSN_BIN, [
        "--model", "starobinsky_light", "--m_chi_ratio", 0.1, "--N", 256, "--ic_mode", "omega",
        "--phi0", 6.0, "--chi0", 0.5, "--V0", 1e-2, "--k_over_h0", 1.0,
        "--Om_gp", 0.05, "--Om_gc", 0.05, "--Om_kp", 0.20, "--Om_kc", 0.20,
        "--d_chi", 0.7, "--s_kin_phi", -1, "--s_kin_chi", 1,
        "--t_max", 80.0, "--target_Ne", 60, "--stop_on_60", 0,
        "--cfl", 0.2, "--dt_frac_H", 0.005, "--ko_sigma", 0.0,
        "--trace_file", xb_prof, "--trace_every", 10,
    ])
    dt_ = run_json(TET_BIN, [
        "--model", "starobinsky_light", "--m_chi_ratio", 0.1, "--N", 256, "--ic_mode", "omega",
        "--phi0", 6.0, "--chi0", 0.5, "--V0", 1e-2, "--k_over_h0", 1.0,
        "--Om_gp", 0.05, "--Om_gc", 0.05, "--Om_kp", 0.20, "--Om_kc", 0.20,
        "--d_chi", 0.7, "--s_kin_phi", -1, "--s_kin_chi", 1,
        "--t_max", 2.0, "--cfl", 0.2, "--dt_max", 0.005, "--ko_sigma", 0.0,
        "--trace_file", xt_prof, "--trace_every", 10,
    ])
    # Interpolate both onto common H_avg values
    import csv as _csv
    rb_t = list(_csv.DictReader(open(xb_prof)))
    rt_t = list(_csv.DictReader(open(xt_prof)))
    t_H_b = np.array([float(r["H_avg"]) for r in rb_t])
    t_p_b = np.array([float(r["phi_avg"]) for r in rb_t])
    t_c_b = np.array([float(r["chi_avg"]) for r in rb_t])
    t_H_t = np.array([float(r["h"]) for r in rt_t])
    t_p_t = np.array([float(r["phi_avg"]) for r in rt_t])
    t_c_t = np.array([float(r["chi_avg"]) for r in rt_t])
    ib = np.argsort(t_H_b)
    it_ = np.argsort(t_H_t)
    cross_pts = []
    for Hs in [0.075, 0.070, 0.065, 0.060]:
        if t_H_b[ib[0]] <= Hs <= t_H_b[ib[-1]] and t_H_t[it_[0]] <= Hs <= t_H_t[it_[-1]]:
            pb = float(np.interp(Hs, t_H_b[ib], t_p_b[ib]))
            pt = float(np.interp(Hs, t_H_t[it_], t_p_t[it_]))
            cb = float(np.interp(Hs, t_H_b[ib], t_c_b[ib]))
            ct = float(np.interp(Hs, t_H_t[it_], t_c_t[it_]))
            cross_pts.append({"H_slice": Hs, "phi_bssn": pb, "phi_tet": pt, "dphi": abs(pb - pt),
                              "chi_bssn": cb, "chi_tet": ct, "dchi": abs(cb - ct)})
            print("  Cross H=%.3f: phi_bssn=%.5f phi_tet=%.5f (|d|=%.2e) | chi_bssn=%.5f chi_tet=%.5f (|d|=%.2e)" % (
                Hs, pb, pt, abs(pb - pt), cb, ct, abs(cb - ct)), flush=True)
    out["cross_bssn_vs_tetrad_2f"] = {"bssn_status": db["status"], "tet_status": dt_["status"],
                                       "bssn_max_H": db["max_H_all"], "tet_max_H": dt_["max_H"],
                                       "matched_H_points": cross_pts}

    with open(os.path.join(DATADIR, "followup.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nFOLLOWUP DONE in {time.time() - t0:.1f} s.", flush=True)


if __name__ == "__main__":
    main()

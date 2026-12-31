#!/usr/bin/env python3
"""Revision computations for PC-003786 Class (iii) hybrid pre-waterfall valley thresholds
(N_val >= 60 while |phi| > phi_c and |chi| < 0.5 M; waterfall stage not tested)
using the common control energy unit V(phi0, 0) in ic_mode="ratio".

Runs (with at most 2 parallel single-threaded workers):
  [R1] hybM1 (M=1.0, phi_c=2.5, c_phi=2.0, phi0=5.5) Conv (b) at N=128 and N=256
       (s_kin_chi=+1, plus N=512 2-point bracket confirmation for all 5 chi0 values).
  [R2] hybM1 Conv (b) with same-sign momentum (s_kin_chi=-1) at N=256.
  [R3] hybM1 Conv (a) at N=256 for chi0=0.50, 0.90 with clean lower bracket [0.50, 0.96]
       (avoiding the low-Omega=0.05 Lichnerowicz branch jump).
  [R4] hybM1 gradient rescue (A_grad_rescue_b, r_kp=5.0 in V(phi0,0) units) and pure-gradient
       upper check (r_kp=0.25, r_gp=500) at N=256.
  [R5] Secondary steep hybM0.5 (M=0.5, phi_c=2.0, c_phi=2.0, phi0=5.5) Conv (b) A_kin_b,
       A_grad_rescue_b, and A_grad_upper_check at N=256 with common V(phi0,0) unit.
  [R6] Clean ii_coup_lg2.0 gradient rescue (r_gp in [0.05, 1.0], N=256) and exact homogeneous
       hybM1 ODE baseline.
  [R7] Matching-sensitivity check at N=128 for hybM1 chi0=0.50, 0.90 holding L = L_ctrl and
       A_phi = A_phi_ctrl strictly equal to the single-field control (raw mode).

Writes compact JSON to data/hybrid_revision.json (relative to this script's directory).
Pass --resume to skip stages already present in data/hybrid_revision.json.
"""
import json
import math
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from scipy.integrate import solve_ivp

SUBDIR = os.path.dirname(os.path.abspath(__file__))
DATADIR = os.path.join(SUBDIR, "data")
ROOT = os.path.abspath(os.path.join(SUBDIR, ".."))
TMPDIR = os.path.join(ROOT, ".tmp", "pc003786")
os.makedirs(DATADIR, exist_ok=True)
os.makedirs(TMPDIR, exist_ok=True)

BSSN_BIN = os.path.join(TMPDIR, "bssn1d_2field")
ENV = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
MAX_WORKERS = 2
GAMMA = math.sqrt(2.0 / 3.0)
V0 = 1e-2
# For hybrid_plat with V0=1e-2, H >= sqrt(V0/3) = 0.0577 and slow-roll H ~ 0.095,
# so 60 e-folds completes by t ~ 630; t_max=1500 gives >140 e-folds (>2x margin).
T_MAX_HYB = 1500


def compile_if_needed():
    src = os.path.join(SUBDIR, "bssn1d_2field.cpp")
    if not os.path.exists(BSSN_BIN) or os.path.getmtime(src) > os.path.getmtime(BSSN_BIN):
        subprocess.check_call(["g++", "-O3", "-std=c++17", "-o", BSSN_BIN, src, "-lm"])


def V_hyb(phi, chi, M=1.0, c_phi=2.0, phi_c=2.5):
    u = 1.0 - math.exp(-GAMMA * phi)
    nu4 = 0.5 * (phi_c * M) ** 2
    w = 1.0 - (chi / M) ** 2
    return V0 * (w * w + c_phi * u * u + (phi * phi * chi * chi) / nu4)


def run_json(args):
    txt = subprocess.check_output([BSSN_BIN] + [str(a) for a in args], env=ENV).decode().strip()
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
    L = d.get("L", 0.0)
    h0 = d.get("h0", 0.0)
    k_over_h0_actual = (2.0 * math.pi / L) / h0 if (L > 0.0 and h0 > 0.0) else 0.0
    return {
        "psi_min": d.get("psi_min", 0.0),
        "psi_max": d.get("psi_max", 0.0),
        "h0": h0,
        "L": L,
        "k_over_h0_actual": k_over_h0_actual,
        "id_ham_res": d.get("id_ham_res", 0.0),
        "Om_kt0": d.get("Om_kp0", 0.0) + d.get("Om_kc0", 0.0),
        "Om_kp0": d.get("Om_kp0", 0.0),
        "Om_kc0": d.get("Om_kc0", 0.0),
        "Om_sig0": d.get("Om_sig0", 0.0),
        "Om_kt_plus_sig0": d.get("Om_kp0", 0.0) + d.get("Om_kc0", 0.0) + d.get("Om_sig0", 0.0),
        "Om_gt0": d.get("Om_gp0", 0.0) + d.get("Om_gc0", 0.0),
        "Om_gp0": d.get("Om_gp0", 0.0),
        "Om_gc0": d.get("Om_gc0", 0.0),
        "Om_V0": d.get("Om_V0", 0.0),
        "Om_curv0": d.get("Om_curv0", 0.0),
        "E_kp0_over_V0": d.get("E_kp0", 0.0) / V0,
        "E_gp0_over_V0": d.get("E_gp0", 0.0) / V0,
        "E_kc0_over_V0": d.get("E_kc0", 0.0) / V0,
        "E_gc0_over_V0": d.get("E_gc0", 0.0) / V0,
        "E_V0_over_V0": d.get("E_V0", 0.0) / V0,
        "max_H": d.get("max_H_all", 0.0),
        "max_M": d.get("max_M_all", 0.0),
        "turnaround": int(d.get("any_turnaround", 0)),
        "Nacc_min": d.get("Nacc_min", 0.0),
        "Nval_max": d.get("Nval_max", 0.0),
        "phi_max_f": d.get("phi_max_f", 0.0),
    }


OUT_PATH = os.path.join(DATADIR, "hybrid_revision.json")


def save_out(out):
    with open(OUT_PATH, "w") as f:
        json.dump(out, f, indent=2)


def main():
    t0 = time.time()
    resume = ("--resume" in sys.argv)
    compile_if_needed()
    V_ctrl = V_hyb(5.5, 0.0, M=1.0, c_phi=2.0, phi_c=2.5)
    if resume and os.path.exists(OUT_PATH):
        out = json.load(open(OUT_PATH))
    else:
        out = {}
    out["meta"] = {
        "V0": V0,
        "phi0": 5.5,
        "V_ctrl_over_V0": V_ctrl / V0,
        "hybM1_potential_ratios_to_Vctrl": {
            f"{c:.2f}": V_hyb(5.5, c, 1.0, 2.0, 2.5) / V_ctrl for c in [0.0, 0.05, 0.25, 0.50, 0.90]
        },
        "hybM0.5_potential_ratios_to_Vctrl": {
            f"{c:.2f}": V_hyb(5.5, c, 0.5, 2.0, 2.0) / V_ctrl for c in [0.0, 0.05, 0.25, 0.45]
        },
    }

    hybM1_specs = [
        ("hybM1_ctrl",  "hybrid_plat_ctrl", False, 0.00, 2.0, 3.5),
        ("hybM1_c0.05", "hybrid_plat",      True,  0.05, 2.0, 3.5),
        ("hybM1_c0.25", "hybrid_plat",      True,  0.25, 2.0, 3.5),
        ("hybM1_c0.50", "hybrid_plat",      True,  0.50, 2.2, 4.2),
        ("hybM1_c0.90", "hybrid_plat",      True,  0.90, 2.5, 4.5),
    ]

    def do_hybM1_convb(item):
        tag, model, is2f, chi0, lo, hi, N, sc, n_iter = item
        base = [
            "--model", model, "--M_hyb", 1.0, "--c_phi", 2.0, "--phi_crit", 2.5,
            "--N", N, "--phi0", 5.5, "--chi0", chi0, "--V0", V0, "--k_over_h0", 1.0,
            "--d_chi", 0.7, "--s_kin_phi", -1, "--s_kin_chi", sc,
            "--t_max", T_MAX_HYB, "--target_Ne", 60, "--stop_on_60", 1,
            "--cfl", 0.3, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.10, "--ko_sigma", 0.05,
            "--ic_mode", "ratio",
        ]
        def ev(rkp):
            return run_json(base + [
                "--r_gp", 0.25, "--r_gc", 0.25 if is2f else 0.0,
                "--r_kp", rkp, "--r_kc", rkp if is2f else 0.0,
            ])
        br = bisect_thr(ev, lo, hi, n_iter=n_iter, hi_passes=False)
        res = {
            "tag": tag, "model": model, "chi0": chi0, "N": N, "s_kin_chi": sc,
            "status": br["status"],
            "r_kp_pass": br["x_lo"], "r_kp_fail": br["x_hi"],
            "r_kp_mid": 0.5 * (br["x_lo"] + br["x_hi"]),
            "E_kp_nom_pass_V0": br["x_lo"] * V_ctrl / V0,
            "E_kp_nom_fail_V0": br["x_hi"] * V_ctrl / V0,
            "E_kp_nom_mid_V0": 0.5 * (br["x_lo"] + br["x_hi"]) * V_ctrl / V0,
            "Nval_max_fail": br["d_hi"].get("Nval_max", 0.0),
            "max_H_fail": br["d_hi"].get("max_H_all", 0.0),
        }
        res.update(id_diag(br["d_lo"]))
        print("  done N=%d s=%+d %-12s [%s] r_kp=[%.4f,%.4f] (in V0: [%.3f,%.3f]) kt+sig=%.4f Om_V=%.4f maxH=%.1e" % (
            N, sc, tag, res["status"][:7], res["r_kp_pass"], res["r_kp_fail"],
            res["E_kp_nom_pass_V0"], res["E_kp_nom_fail_V0"], res["Om_kt_plus_sig0"], res["Om_V0"], res["max_H"]), flush=True)
        return res

    # [R1a] hybM1 Conv (b) N=256
    if not (resume and "hybM1_convb_N256" in out):
        print("=== [R1a] hybM1 Conv (b) N=256 ===", flush=True)
        tasks_256 = [(t, m, f, c, lo, hi, 256, 1, 9) for (t, m, f, c, lo, hi) in hybM1_specs]
        with ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
            out["hybM1_convb_N256"] = list(ex.map(do_hybM1_convb, tasks_256))
        save_out(out)

    # [R1b] hybM1 Conv (b) N=128
    if not (resume and "hybM1_convb_N128" in out):
        print("=== [R1b] hybM1 Conv (b) N=128 ===", flush=True)
        tasks_128 = [(t, m, f, c, lo, hi, 128, 1, 9) for (t, m, f, c, lo, hi) in hybM1_specs]
        with ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
            out["hybM1_convb_N128"] = list(ex.map(do_hybM1_convb, tasks_128))
        save_out(out)

    # [R1c] hybM1 Conv (b) N=512 2-point bracket confirmation
    if not (resume and "hybM1_convb_N512_confirm" in out):
        print("=== [R1c] hybM1 Conv (b) N=512 2-point bracket confirmation ===", flush=True)
        def confirm_512(r):
            is2f = (r["chi0"] > 0)
            base = [
                "--model", r["model"], "--M_hyb", 1.0, "--c_phi", 2.0, "--phi_crit", 2.5,
                "--N", 512, "--phi0", 5.5, "--chi0", r["chi0"], "--V0", V0, "--k_over_h0", 1.0,
                "--d_chi", 0.7, "--s_kin_phi", -1, "--s_kin_chi", 1,
                "--t_max", T_MAX_HYB, "--target_Ne", 60, "--stop_on_60", 1,
                "--cfl", 0.3, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.10, "--ko_sigma", 0.05,
                "--ic_mode", "ratio", "--r_gp", 0.25, "--r_gc", 0.25 if is2f else 0.0,
            ]
            d_p = run_json(base + ["--r_kp", r["r_kp_pass"], "--r_kc", r["r_kp_pass"] if is2f else 0.0])
            d_f = run_json(base + ["--r_kp", r["r_kp_fail"], "--r_kc", r["r_kp_fail"] if is2f else 0.0])
            res = {
                "tag": r["tag"], "N": 512,
                "r_kp_pass": r["r_kp_pass"], "pass_ok": int(d_p.get("any_inf_60", 0)),
                "Nval_pass": d_p.get("Nval_max", 0.0), "max_H_pass": d_p.get("max_H_all", 0.0), "max_M_pass": d_p.get("max_M_all", 0.0),
                "r_kp_fail": r["r_kp_fail"], "fail_ok": int(not d_f.get("any_inf_60", 0)),
                "Nval_fail": d_f.get("Nval_max", 0.0), "max_H_fail": d_f.get("max_H_all", 0.0),
            }
            print("  N=512 %-12s pass_ok=%d (Nval=%.2f maxH=%.1e maxM=%.1e) | fail_ok=%d (Nval=%.2f)" % (
                res["tag"], res["pass_ok"], res["Nval_pass"], res["max_H_pass"], res["max_M_pass"],
                res["fail_ok"], res["Nval_fail"]), flush=True)
            return res
        with ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
            out["hybM1_convb_N512_confirm"] = list(ex.map(confirm_512, out["hybM1_convb_N256"]))
        save_out(out)

    # [R2] hybM1 Conv (b) same-sign momentum (s_kin_chi = -1) at N=256
    if not (resume and "hybM1_convb_samesign_N256" in out):
        print("=== [R2] hybM1 Conv (b) same-sign momentum (s_kin_chi=-1) at N=256 ===", flush=True)
        tasks_ss = [(t, m, f, c, 2.0, 4.5, 256, -1, 8) for (t, m, f, c, lo, hi) in hybM1_specs if f]
        with ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
            out["hybM1_convb_samesign_N256"] = list(ex.map(do_hybM1_convb, tasks_ss))
        save_out(out)

    # [R3] hybM1 Conv (a) at N=256 for c0.50 and c0.90 (clean bracket [0.50, 0.96])
    if not (resume and "hybM1_conva_c050_c090_N256" in out):
        print("=== [R3] hybM1 Conv (a) clean bracket [0.50, 0.96] at N=256 ===", flush=True)
        def do_hybM1_conva(item):
            tag, model, is2f, chi0 = item
            base = [
                "--model", model, "--M_hyb", 1.0, "--c_phi", 2.0, "--phi_crit", 2.5,
                "--N", 256, "--phi0", 5.5, "--chi0", chi0, "--V0", V0, "--k_over_h0", 1.0,
                "--d_chi", 0.7, "--s_kin_phi", -1, "--s_kin_chi", 1,
                "--t_max", T_MAX_HYB, "--target_Ne", 60, "--stop_on_60", 1,
                "--cfl", 0.3, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.10, "--ko_sigma", 0.05,
                "--ic_mode", "omega",
            ]
            def ev(ok_tot):
                ogp = 0.025 if is2f else 0.05
                ogc = 0.025 if is2f else 0.0
                okp = 0.5 * ok_tot if is2f else ok_tot
                okc = 0.5 * ok_tot if is2f else 0.0
                return run_json(base + ["--Om_gp", ogp, "--Om_gc", ogc, "--Om_kp", okp, "--Om_kc", okc])
            br = bisect_thr(ev, 0.50, 0.96, n_iter=9, hi_passes=False)
            res = {"tag": tag, "chi0": chi0, "N": 256, "status": br["status"], "Om_kt_pass": br["x_lo"], "Om_kt_fail": br["x_hi"]}
            res.update(id_diag(br["d_lo"]))
            print("  Conv(a) %-12s [%s] Om_kt_tgt=[%.4f,%.4f] Om_kt0=%.4f Om_sig0=%.4f kt+sig=%.4f Om_V0=%.4f psi=[%.3f,%.3f] maxH=%.1e" % (
                res["tag"], res["status"][:7], res["Om_kt_pass"], res["Om_kt_fail"], res["Om_kt0"], res["Om_sig0"],
                res["Om_kt_plus_sig0"], res["Om_V0"], res["psi_min"], res["psi_max"], res["max_H"]), flush=True)
            return res
        with ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
            out["hybM1_conva_c050_c090_N256"] = list(ex.map(do_hybM1_conva, [
                ("hybM1_c0.50", "hybrid_plat", True, 0.50),
                ("hybM1_c0.90", "hybrid_plat", True, 0.90),
            ]))
        save_out(out)

    # [R4] hybM1 gradient rescue (r_kp = 5.0 in V(phi0,0) units) and upper check (r_kp=0.25, r_gp=500)
    if not (resume and "hybM1_grad_rescue_N256" in out):
        print("=== [R4] hybM1 gradient rescue (r_kp=5.0) & pure-gradient upper check at N=256 ===", flush=True)
        def do_hybM1_rescue(item):
            tag, model, is2f, chi0 = item
            base = [
                "--model", model, "--M_hyb", 1.0, "--c_phi", 2.0, "--phi_crit", 2.5,
                "--N", 256, "--phi0", 5.5, "--chi0", chi0, "--V0", V0, "--k_over_h0", 1.0,
                "--d_chi", 0.7, "--s_kin_phi", -1, "--s_kin_chi", 1,
                "--t_max", T_MAX_HYB, "--target_Ne", 60, "--stop_on_60", 1,
                "--cfl", 0.3, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.10, "--ko_sigma", 0.05,
                "--ic_mode", "ratio",
            ]
            def ev(rgp):
                return run_json(base + [
                    "--r_gp", rgp, "--r_gc", rgp if is2f else 0.0,
                    "--r_kp", 5.0, "--r_kc", 5.0 if is2f else 0.0,
                ])
            br = bisect_thr(ev, 0.02, 2.5, n_iter=8, hi_passes=True)
            res = {"tag": tag, "chi0": chi0, "N": 256, "status": br["status"], "r_gp_fail": br["x_lo"], "r_gp_pass": br["x_hi"]}
            res.update(id_diag(br["d_hi"]))
            print("  Rescue %-12s [%s] r_gp=[%.4f,%.4f] Om_gt0=%.4f Om_kt0=%.4f Om_V0=%.4f psi=[%.3f,%.3f] maxH=%.1e" % (
                res["tag"], res["status"][:7], res["r_gp_fail"], res["r_gp_pass"], res["Om_gt0"], res["Om_kt0"],
                res["Om_V0"], res["psi_min"], res["psi_max"], res["max_H"]), flush=True)
            return res
        with ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
            out["hybM1_grad_rescue_N256"] = list(ex.map(do_hybM1_rescue, [(t, m, f, c) for (t, m, f, c, _, _) in hybM1_specs]))

        def do_hybM1_upper(item):
            tag, model, is2f, chi0 = item
            d = run_json([
                "--model", model, "--M_hyb", 1.0, "--c_phi", 2.0, "--phi_crit", 2.5,
                "--N", 256, "--phi0", 5.5, "--chi0", chi0, "--V0", V0, "--k_over_h0", 1.0,
                "--d_chi", 0.7, "--s_kin_phi", -1, "--s_kin_chi", 1,
                "--t_max", T_MAX_HYB, "--target_Ne", 60, "--stop_on_60", 1,
                "--cfl", 0.3, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.10, "--ko_sigma", 0.05,
                "--ic_mode", "ratio", "--r_gp", 500.0, "--r_gc", 500.0 if is2f else 0.0,
                "--r_kp", 0.25, "--r_kc", 0.25 if is2f else 0.0,
            ])
            res = {"tag": tag, "chi0": chi0, "pass_60": int(d.get("any_inf_60", 0)), "status": d.get("status")}
            res.update(id_diag(d))
            print("  Upper  %-12s pass=%d Om_gt0=%.4f Om_V0=%.4f psi=[%.3f,%.3f] maxH=%.1e" % (
                res["tag"], res["pass_60"], res["Om_gt0"], res["Om_V0"], res["psi_min"], res["psi_max"], res["max_H"]), flush=True)
            return res
        with ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
            out["hybM1_grad_upper_N256"] = list(ex.map(do_hybM1_upper, [(t, m, f, c) for (t, m, f, c, _, _) in hybM1_specs]))
        save_out(out)

    # [R5] Secondary steep hybM0.5 (M=0.5, phi_c=2.0, c_phi=2.0, phi0=5.5) with common unit V(phi0,0)
    if not (resume and "hybM0.5_convb_N256" in out):
        print("=== [R5] Secondary hybM0.5 (M=0.5, phi_c=2.0) Conv (b) & rescue at N=256 ===", flush=True)
        hybM05_specs = [
            ("iii_hyb_ctrl",  "hybrid_plat_ctrl", False, 0.00),
            ("iii_hyb_c0.05", "hybrid_plat",      True,  0.05),
            ("iii_hyb_c0.25", "hybrid_plat",      True,  0.25),
            ("iii_hyb_c0.45", "hybrid_plat",      True,  0.45),
        ]
        def do_hybM05_kinb(item):
            tag, model, is2f, chi0 = item
            base = [
                "--model", model, "--M_hyb", 0.5, "--c_phi", 2.0, "--phi_crit", 2.0,
                "--N", 256, "--phi0", 5.5, "--chi0", chi0, "--V0", V0, "--k_over_h0", 1.0,
                "--d_chi", 0.7, "--s_kin_phi", -1, "--s_kin_chi", 1,
                "--t_max", T_MAX_HYB, "--target_Ne", 60, "--stop_on_60", 1,
                "--cfl", 0.3, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.12, "--ko_sigma", 0.05,
                "--ic_mode", "ratio",
            ]
            def ev(rkp):
                return run_json(base + ["--r_gp", 0.25, "--r_gc", 0.25 if is2f else 0.0, "--r_kp", rkp, "--r_kc", rkp if is2f else 0.0])
            lo_m = 2.8 if is2f else 2.0
            hi_m = 9.5 if is2f else 5.0
            br = bisect_thr(ev, lo_m, hi_m, n_iter=8, hi_passes=False)
            res = {
                "tag": tag, "model": model, "chi0": chi0, "N": 256, "status": br["status"],
                "r_kp_pass": br["x_lo"], "r_kp_fail": br["x_hi"],
                "E_kp_nom_pass_V0": br["x_lo"] * V_ctrl / V0, "E_kp_nom_fail_V0": br["x_hi"] * V_ctrl / V0,
                "Nval_max_fail": br["d_hi"].get("Nval_max", 0.0), "max_H_fail": br["d_hi"].get("max_H_all", 0.0),
            }
            res.update(id_diag(br["d_lo"]))
            print("  M0.5 KinB %-14s [%s] r_kp=[%.4f,%.4f] (in V0: [%.3f,%.3f]) Om_kt=%.4f kt+sig=%.4f psi=[%.3f,%.3f] maxH=%.1e maxM=%.1e" % (
                res["tag"], res["status"][:7], res["r_kp_pass"], res["r_kp_fail"], res["E_kp_nom_pass_V0"], res["E_kp_nom_fail_V0"],
                res["Om_kt0"], res["Om_kt_plus_sig0"], res["psi_min"], res["psi_max"], res["max_H"], res["max_M"]), flush=True)
            return res
        with ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
            out["hybM0.5_convb_N256"] = list(ex.map(do_hybM05_kinb, hybM05_specs))

        def do_hybM05_resc(item):
            tag, model, is2f, chi0 = item
            base = [
                "--model", model, "--M_hyb", 0.5, "--c_phi", 2.0, "--phi_crit", 2.0,
                "--N", 256, "--phi0", 5.5, "--chi0", chi0, "--V0", V0, "--k_over_h0", 1.0,
                "--d_chi", 0.7, "--s_kin_phi", -1, "--s_kin_chi", 1,
                "--t_max", T_MAX_HYB, "--target_Ne", 60, "--stop_on_60", 1,
                "--cfl", 0.3, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.12, "--ko_sigma", 0.05,
                "--ic_mode", "ratio",
            ]
            def ev(rgp):
                return run_json(base + ["--r_gp", rgp, "--r_gc", rgp if is2f else 0.0, "--r_kp", 5.0, "--r_kc", 5.0 if is2f else 0.0])
            br = bisect_thr(ev, 0.02, 2.0, n_iter=8, hi_passes=True)
            res = {"tag": tag, "model": model, "chi0": chi0, "N": 256, "status": br["status"],
                   "r_gp_fail": br["x_lo"], "r_gp_pass": br["x_hi"], "Nval_max_fail": br["d_lo"].get("Nval_max", 0.0),
                   "max_H_fail": br["d_lo"].get("max_H_all", 0.0)}
            res.update(id_diag(br["d_hi"]))
            print("  M0.5 Resc %-14s [%s] r_gp=[%.4f,%.4f] Om_gt0=%.4f Om_V0=%.4f psi=[%.3f,%.3f] maxH=%.1e maxM=%.1e" % (
                res["tag"], res["status"][:7], res["r_gp_fail"], res["r_gp_pass"], res["Om_gt0"], res["Om_V0"],
                res["psi_min"], res["psi_max"], res["max_H"], res["max_M"]), flush=True)
            return res
        with ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
            out["hybM0.5_grad_rescue_N256"] = list(ex.map(do_hybM05_resc, [hybM05_specs[0], hybM05_specs[1], hybM05_specs[3]]))

        def do_hybM05_upper(item):
            tag, model, is2f, chi0 = item
            d = run_json([
                "--model", model, "--M_hyb", 0.5, "--c_phi", 2.0, "--phi_crit", 2.0,
                "--N", 256, "--phi0", 5.5, "--chi0", chi0, "--V0", V0, "--k_over_h0", 1.0,
                "--d_chi", 0.7, "--s_kin_phi", -1, "--s_kin_chi", 1,
                "--t_max", T_MAX_HYB, "--target_Ne", 60, "--stop_on_60", 1,
                "--cfl", 0.3, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.12, "--ko_sigma", 0.05,
                "--ic_mode", "ratio", "--r_gp", 500.0, "--r_gc", 500.0 if is2f else 0.0,
                "--r_kp", 0.25, "--r_kc", 0.25 if is2f else 0.0,
            ])
            res = {"tag": tag, "model": model, "chi0": chi0, "pass_60": int(d.get("any_inf_60", 0)), "status": d.get("status")}
            res.update(id_diag(d))
            print("  M0.5 Uppr %-14s pass=%d Om_gt0=%.4f Om_V0=%.4f psi=[%.3f,%.3f] maxH=%.1e" % (
                res["tag"], res["pass_60"], res["Om_gt0"], res["Om_V0"], res["psi_min"], res["psi_max"], res["max_H"]), flush=True)
            return res
        with ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
            out["hybM0.5_grad_upper_N256"] = list(ex.map(do_hybM05_upper, [hybM05_specs[0], hybM05_specs[1], hybM05_specs[3]]))
        save_out(out)

    # [R6] Clean ii_coup_lg2.0 gradient rescue + homogeneous hybM1 ODE baseline
    if not (resume and "ii_coup_lg2_rescue_clean" in out):
        print("=== [R6] Clean lg=2.0 rescue + homogeneous hybM1 ODE baseline ===", flush=True)
        base_lg2 = [
            "--model", "starobinsky_coupled", "--lambda_g", 2.0, "--N", 256, "--phi0", 6.0, "--chi0", 0.0,
            "--V0", V0, "--k_over_h0", 1.0, "--d_chi", 0.7, "--s_kin_phi", -1, "--s_kin_chi", 1,
            "--t_max", 4000, "--target_Ne", 60, "--stop_on_60", 1,
            "--cfl", 0.3, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.12, "--ko_sigma", 0.05, "--ic_mode", "ratio",
        ]
        br_lg2 = bisect_thr(lambda rgp: run_json(base_lg2 + ["--r_gp", rgp, "--r_gc", rgp, "--r_kp", 5.0, "--r_kc", 5.0]),
                            0.05, 1.0, n_iter=9, hi_passes=True)
        lg2_row = {"lambda_g": 2.0, "N": 256, "status": br_lg2["status"], "r_gp_fail": br_lg2["x_lo"], "r_gp_pass": br_lg2["x_hi"]}
        lg2_row.update(id_diag(br_lg2["d_hi"]))
        print("  lg=2.00 clean rescue: [%s] r_gp=[%.4f,%.4f] psi=[%.3f,%.3f] maxH=%.1e" % (
            lg2_row["status"], lg2_row["r_gp_fail"], lg2_row["r_gp_pass"], lg2_row["psi_min"], lg2_row["psi_max"], lg2_row["max_H"]), flush=True)
        out["ii_coup_lg2_rescue_clean"] = lg2_row

        nu4 = 0.5 * (2.5 * 1.0) ** 2
        def dV_hyb1(p, c):
            em = math.exp(-GAMMA * p); u = 1.0 - em; w = 1.0 - c * c
            return V0 * (4.0 * GAMMA * u * em + 2.0 * p * c * c / nu4), V0 * (-4.0 * w * c + 2.0 * p * p * c / nu4)
        def Nval_hom(chi0, rkp, is2f):
            vp0 = -math.sqrt(2.0 * rkp * V_ctrl)
            vc0 = math.sqrt(2.0 * rkp * V_ctrl) if is2f else 0.0
            def rhs(N, y):
                p, vp, c, vc, nv = y
                V = V_hyb(p, c, 1.0, 2.0, 2.5)
                Vp, Vc = dV_hyb1(p, c)
                kin = 0.5 * (vp * vp + vc * vc)
                H = math.sqrt((kin + V) / 3.0)
                acc = 1.0 if (V > 2.0 * kin and abs(p) > 2.5 and (not is2f or abs(c) < 0.5)) else 0.0
                return [vp / H, -3.0 * vp - Vp / H, vc / H if is2f else 0.0, (-3.0 * vc - Vc / H) if is2f else 0.0, acc]
            def ev(N, y): return y[0] - 2.0
            ev.terminal = True; ev.direction = -1
            sol = solve_ivp(rhs, [0, 150], [5.5, vp0, chi0, vc0, 0.0], events=ev, rtol=1e-10, atol=1e-12, max_step=0.05)
            return float(sol.y[4, -1])
        hom_rows = []
        for chi0, is2f in [(0.0, False), (0.05, True), (0.25, True), (0.50, True), (0.90, True)]:
            lo, hi = 0.05, 5.0
            for _ in range(32):
                m = 0.5 * (lo + hi)
                if Nval_hom(chi0, m, is2f) >= 60.0: lo = m
                else: hi = m
            rm = 0.5 * (lo + hi)
            hom_rows.append({"chi0": chi0, "is2f": is2f, "r_kp_over_Vctrl": rm, "E_kp_over_V0": rm * V_ctrl / V0})
        out["hybM1_homogeneous_ode"] = hom_rows
        save_out(out)

    # [R7] Fixed-wavelength/fixed-amplitude matching sensitivity check at N=128
    # Hold L = L_ctrl and A_phi = A_chi = A_phi_ctrl strictly equal to the control's threshold slice
    if not (resume and "hybM1_fixedL_sensitivity_N128" in out):
        print("=== [R7] Fixed-(L, A_phi) matching check at N=128 (raw mode) ===", flush=True)
        ctrl_row = out["hybM1_convb_N256"][0]
        L_ctrl = ctrl_row["L"]
        kp_ctrl = 2.0 * math.pi / L_ctrl
        A_ctrl = math.sqrt(4.0 * 0.25 * V_ctrl) / kp_ctrl
        def do_fixedL(chi0):
            base = [
                "--model", "hybrid_plat", "--M_hyb", 1.0, "--c_phi", 2.0, "--phi_crit", 2.5,
                "--N", 128, "--ic_mode", "raw", "--L", L_ctrl, "--V0", V0,
                "--phi0", 5.5, "--chi0", chi0, "--f1", A_ctrl, "--fc1", A_ctrl,
                "--m_phi", 1, "--m_chi", 1, "--d_phi", 0.0, "--d_chi", 0.7,
                "--t_max", T_MAX_HYB, "--target_Ne", 60, "--stop_on_60", 1,
                "--cfl", 0.3, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.10, "--ko_sigma", 0.05,
            ]
            def ev(rkp):
                q = math.sqrt(2.0 * rkp * V_ctrl)
                return run_json(base + ["--Q0_phi", -q, "--Q0_chi", q])
            br = bisect_thr(ev, 2.0, 12.0, n_iter=9, hi_passes=False)
            res = {"chi0": chi0, "status": br["status"], "r_kp_pass": br["x_lo"], "r_kp_fail": br["x_hi"],
                   "E_kp_nom_pass_V0": br["x_lo"] * V_ctrl / V0, "E_kp_nom_fail_V0": br["x_hi"] * V_ctrl / V0}
            res.update(id_diag(br["d_lo"]))
            print("  FixedL chi0=%.2f [%s] r_kp=[%.4f,%.4f] (in V0: [%.3f,%.3f]) psi=[%.3f,%.3f] maxH=%.1e" % (
                chi0, res["status"][:7], res["r_kp_pass"], res["r_kp_fail"],
                res["E_kp_nom_pass_V0"], res["E_kp_nom_fail_V0"], res["psi_min"], res["psi_max"], res["max_H"]), flush=True)
            return res
        with ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
            out["hybM1_fixedL_sensitivity_N128"] = list(ex.map(do_fixedL, [0.05, 0.50, 0.90]))
        save_out(out)

    print(f"\nHYBRID REVISION DONE in {time.time() - t0:.1f} s.", flush=True)


if __name__ == "__main__":
    main()

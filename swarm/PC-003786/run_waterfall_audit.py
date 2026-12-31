#!/usr/bin/env python3
"""Waterfall-stage, pre-waterfall chi-damping, Z2 domain-wall, gate-sensitivity, and
cross-code audit for PC-003786 Class (iii).

Addresses Review Round 2 Point 1 quantitatively and reproducibly (max 2 single-threaded workers):
  [W1] Pre-waterfall chi-damping audit at the exact moment phi_max crosses phi_crit
       across all hybM1 Conv (b) & Conv (a) fail brackets and hybM0.5 Conv (b) fail brackets (N=256).
  [W2] Exact post-phi_c waterfall runs at N=256:
       - hybM1_c0.90 at r_kp = 3.5 (milestones: phi_max crossing phi_c, waterfall onset max|chi|~0.6,
         and post-waterfall completion at t=1500), plus all chi0 in {0.05, 0.25, 0.50, 0.90} just
         above their pre-waterfall Conv (b) thresholds.
       - hybM1_ctrl at r_kp = 5.0 with --require_valley_for_hyb 0 (demonstrating eternal false-vacuum
         inflation on V(phi,0) >= V0 > 0 without an external phi = phi_c cutoff).
  [W3] Mesh-convergence & Z2 domain-wall audit across N = 128, 256, 512 (plus ko_sigma=0 vs 0.05
       at N=128) for classical full-waterfall Nacc on hybM1_c0.90 (r_kp=10.0) and hybM1_c0.50 (r_kp=9.0),
       showing unresolved sub-grid domain walls, linear growth of max_M with N, and non-convergence
       of max_x Nacc(x).
  [W4] Exact homogeneous ODE audit for hybM1 and hybM0.5 (pre-waterfall N_val vs classical waterfall
       N_acc vs quantum-floor estimate delta_chi_q ~ H_wf / (2 pi)).
  [W5] Early |chi| < 0.5 M gate sensitivity (--hyb_chi_gate 0 vs 1) across all hybM1 Conv (b) & Conv (a)
       cases at N=256, quantifying pure |phi| > phi_c accelerated e-folds without excluding the initial
       t < 15 damping transient.
  [W6] Independent cross-code validation of hybM1 (ctrl, c0.05, c0.50, c0.90) in ic_mode="ratio"
       between BSSNOK (bssn1d_2field) and orthonormal-tetrad CMC (tetrad_cmc_2field) at N=256,
       verifying 10-digit initial-data parity and slow-roll entry agreement at matched H slices.
  [W7] N=512 2-point bracket confirmation for all remaining hybM1 Conv (a) rows (ctrl, c0.05, c0.50,
       c0.90; complementing c0.25 N=128..1024 in followup_part2.json) plus N=1024 2-point bracket
       confirmation of headline hybM1_c0.90 Conv (b).
  [W8] Pre-phi_c target-Ne sensitivity (target_Ne = 54 vs 60, --hyb_chi_gate 0, N=256) illustrating
       the threshold shift if a CMB-scale quantum-seeded waterfall (~5.8 e-folds from [W4]) is added.
  [W9] 4th-order PDE constraint convergence directly on hybM1_c0.90 (N=64,128,256,512, ko_sigma=0,
       project_alg=0, t=10), verifying exact 4th-order accuracy on the hybrid potential itself.
  [W10] Numerical robustness of headline hybM1_c0.90 Conv (b) at N=256: CFL/dt_pot halving,
        KO dissipation invariance (ko_sigma=0, 0.05, 0.10), slicing/gauge invariance (c1=0.5, 1, 2
        and pure geodesic alpha=1), and exact classical scale invariance across V0=1e-2, 1e-4, 1e-6.
  [W11] Complete N=1024 2-point bracket confirmation for the remaining four hybM1 Conv (b) rows
        (ctrl, c0.05, c0.25, c0.50; alongside c0.90 in [W7b]).
  [W12] Wavenumber (k/H0 = 0.5, 2.0) and phase (d_chi = 0, pi/2, pi) sensitivity of hybM1_ctrl vs
        hybM1_c0.90 Conv (b) at N=256, verifying robustness of the upward shift.

Writes compact JSON to data/waterfall_audit.json. Pass --resume to reuse completed stages.
"""
import csv
import json
import math
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy.integrate import solve_ivp

SUBDIR = os.path.dirname(os.path.abspath(__file__))
DATADIR = os.path.join(SUBDIR, "data")
ROOT = os.path.abspath(os.path.join(SUBDIR, ".."))
TMPDIR = os.path.join(ROOT, ".tmp", "pc003786")
os.makedirs(DATADIR, exist_ok=True)
os.makedirs(TMPDIR, exist_ok=True)

BSSN_BIN = os.path.join(TMPDIR, "bssn1d_2field")
TET_BIN = os.path.join(TMPDIR, "tetrad_cmc_2field")
ENV = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
MAX_WORKERS = 2
GAMMA = math.sqrt(2.0 / 3.0)
V0 = 1e-2
OUT_PATH = os.path.join(DATADIR, "waterfall_audit.json")


def compile_if_needed():
    for src_name, bin_path in [("bssn1d_2field.cpp", BSSN_BIN), ("tetrad_cmc_2field.cpp", TET_BIN)]:
        src = os.path.join(SUBDIR, src_name)
        if not os.path.exists(bin_path) or os.path.getmtime(src) > os.path.getmtime(bin_path):
            subprocess.check_call(["g++", "-O3", "-std=c++17", "-o", bin_path, src, "-lm"])


def run_json(args, binary=BSSN_BIN):
    txt = subprocess.check_output([binary] + [str(a) for a in args], env=ENV).decode().strip()
    lines = [l for l in txt.splitlines() if l.strip().startswith("{")]
    return json.loads(lines[-1])


def bisect_pre_phic(ev, lo, hi, n_iter=9):
    dlo, dhi = ev(lo), ev(hi)
    if not (dlo.get("any_inf_60", 0) == 1 and dhi.get("any_inf_60", 0) == 0):
        raise RuntimeError(f"Bad bracket: lo={lo} ({dlo.get('any_inf_60')}), hi={hi} ({dhi.get('any_inf_60')})")
    assert dhi.get("phi_max_f", 99.0) < 2.5, f"Fail run at {hi} did not cross phi_c=2.5 (phi_max_f={dhi.get('phi_max_f')})"
    a, b, da, db = lo, hi, dlo, dhi
    for _ in range(n_iter):
        m = 0.5 * (a + b)
        dm = ev(m)
        if dm.get("any_inf_60", 0):
            a, da = m, dm
        else:
            assert dm.get("phi_max_f", 99.0) < 2.5, f"Fail run at {m} did not cross phi_c=2.5 (phi_max_f={dm.get('phi_max_f')})"
            b, db = m, dm
    return a, b, da, db


def analyze_profile(pf_path):
    rows = list(csv.DictReader(open(pf_path)))
    x = np.array([float(r["x"]) for r in rows])
    phi = np.array([float(r["phi"]) for r in rows])
    chi = np.array([float(r["chi"]) for r in rows])
    na = np.array([float(r["Nacc_loc"]) for r in rows])
    nv = np.array([float(r["Nval_loc"]) for r in rows])
    imax_phi = int(np.argmax(phi))
    imax_na = int(np.argmax(na))
    N = len(rows)
    sign_changes = int(np.sum(np.sign(chi) != np.sign(np.roll(chi, -1))))
    wall_indices = [i for i in range(N) if (chi[i] * chi[(i + 1) % N] <= 0.0)]
    dist_to_wall = min(
        min(abs(imax_na - w), N - abs(imax_na - w)) for w in wall_indices
    ) if wall_indices else -1
    return {
        "N": N,
        "phi_min": float(np.min(phi)),
        "phi_max": float(np.max(phi)),
        "max_abs_chi": float(np.max(np.abs(chi))),
        "min_abs_chi": float(np.min(np.abs(chi))),
        "abs_chi_at_phi_max": float(abs(chi[imax_phi])),
        "Nval_min": float(np.min(nv)),
        "Nval_max": float(np.max(nv)),
        "Nacc_min": float(np.min(na)),
        "Nacc_max": float(np.max(na)),
        "count_Nacc_ge_60": int(np.sum(na >= 60.0)),
        "frac_Nacc_ge_60": float(np.mean(na >= 60.0)),
        "n_domain_walls": sign_changes,
        "i_Nacc_max": imax_na,
        "x_Nacc_max": float(x[imax_na]),
        "chi_at_Nacc_max": float(chi[imax_na]),
        "dist_Nacc_max_to_wall_cells": int(dist_to_wall),
    }


def save_out(out):
    with open(OUT_PATH, "w") as f:
        json.dump(out, f, indent=2)


def main():
    t0 = time.time()
    resume = ("--resume" in sys.argv)
    compile_if_needed()
    hyb_rev = json.load(open(os.path.join(DATADIR, "hybrid_revision.json")))
    V_ctrl = V0 * (1.0 + 2.0 * (1.0 - math.exp(-GAMMA * 5.5)) ** 2)
    if resume and os.path.exists(OUT_PATH):
        out = json.load(open(OUT_PATH))
    else:
        out = {}
    out["meta"] = {
        "V0": V0,
        "phi0": 5.5,
        "V_ctrl_over_V0": V_ctrl / V0,
        "note": "Waterfall-stage, pre-waterfall chi-damping, Z2 domain-wall, gate-sensitivity, and cross-code audit",
    }

    # ------------------------------------------------------------------
    # [W1] Pre-waterfall chi-damping at phi_max = phi_crit crossing (N=256)
    # ------------------------------------------------------------------
    if not (resume and "W1_chi_at_phi_crit_crossing" in out):
        print("=== [W1] Pre-waterfall chi-damping audit at phi_max = phi_crit (N=256) ===", flush=True)
        w1_specs = []
        for r in hyb_rev["hybM1_convb_N256"]:
            if r["chi0"] > 0:
                w1_specs.append({
                    "tag": r["tag"] + "_convb_fail",
                    "M_hyb": 1.0, "phi_crit": 2.5, "chi0": r["chi0"],
                    "ic_mode": "ratio", "r_gp": 0.25, "r_kp": r["r_kp_fail"], "dt_pot_fac": 0.10,
                })
        conva_fails = [
            ("hybM1_c0.05_conva_fail", 0.05, 0.7529),
            ("hybM1_c0.25_conva_fail", 0.25, 0.7529),
            ("hybM1_c0.50_conva_fail", 0.50, hyb_rev["hybM1_conva_c050_c090_N256"][0]["Om_kt_fail"]),
            ("hybM1_c0.90_conva_fail", 0.90, hyb_rev["hybM1_conva_c050_c090_N256"][1]["Om_kt_fail"]),
        ]
        for tag, chi0, ok_fail in conva_fails:
            w1_specs.append({
                "tag": tag, "M_hyb": 1.0, "phi_crit": 2.5, "chi0": chi0,
                "ic_mode": "omega", "Om_gt": 0.05, "Om_kt": ok_fail, "dt_pot_fac": 0.10,
            })
        for r in hyb_rev["hybM0.5_convb_clean_N256"]:
            chi0 = float(r["label"].split("_c")[1])
            w1_specs.append({
                "tag": r["label"] + "_convb_fail",
                "M_hyb": 0.5, "phi_crit": 2.0, "chi0": chi0,
                "ic_mode": "ratio", "r_gp": 0.25, "r_kp": r["r_kp_fail"], "dt_pot_fac": 0.12,
            })

        def run_w1(sp):
            tr = os.path.join(TMPDIR, f"w1_tr_{sp['tag']}.csv")
            pf = os.path.join(TMPDIR, f"w1_pf_{sp['tag']}.csv")
            base = [
                "--model", "hybrid_plat", "--M_hyb", sp["M_hyb"], "--c_phi", 2.0, "--phi_crit", sp["phi_crit"],
                "--N", 256, "--phi0", 5.5, "--chi0", sp["chi0"], "--V0", V0, "--k_over_h0", 1.0,
                "--d_chi", 0.7, "--s_kin_phi", -1, "--s_kin_chi", 1,
                "--target_Ne", 200, "--stop_on_60", 0, "--require_valley_for_hyb", 1,
                "--cfl", 0.3, "--dt_frac_H", 0.015, "--dt_pot_fac", sp["dt_pot_fac"], "--ko_sigma", 0.05,
            ]
            if sp["ic_mode"] == "ratio":
                ic_args = ["--ic_mode", "ratio", "--r_gp", sp["r_gp"], "--r_gc", sp["r_gp"],
                           "--r_kp", sp["r_kp"], "--r_kc", sp["r_kp"]]
            else:
                ic_args = ["--ic_mode", "omega", "--Om_gp", 0.5 * sp["Om_gt"], "--Om_gc", 0.5 * sp["Om_gt"],
                           "--Om_kp", 0.5 * sp["Om_kt"], "--Om_kc", 0.5 * sp["Om_kt"]]
            run_json(base + ic_args + ["--t_max", 700.0, "--trace_file", tr, "--trace_every", 10])
            trows = list(csv.DictReader(open(tr)))
            t_cross = next((float(r["t"]) for r in trows if float(r["phi_max"]) <= sp["phi_crit"]), float(trows[-1]["t"]))
            d2 = run_json(base + ic_args + ["--t_max", t_cross, "--final_profile_file", pf])
            prof = analyze_profile(pf)
            os.remove(tr); os.remove(pf)
            row = {
                "tag": sp["tag"], "M_hyb": sp["M_hyb"], "phi_crit": sp["phi_crit"], "chi0": sp["chi0"],
                "ic_mode": sp["ic_mode"],
                "param_val": sp["r_kp"] if sp["ic_mode"] == "ratio" else sp["Om_kt"],
                "t_cross_phi_crit": t_cross,
                "phi_max_at_cross": prof["phi_max"],
                "max_abs_chi_at_cross": prof["max_abs_chi"],
                "abs_chi_at_phi_peak": prof["abs_chi_at_phi_max"],
                "Nval_max_at_cross": prof["Nval_max"],
                "Nacc_max_at_cross": prof["Nacc_max"],
                "max_H_to_cross": d2["max_H_all"],
            }
            print("  W1 %-24s t_c=%5.1f phi_max=%.4f max|chi|=%.2e |chi(peak)|=%.2e Nval=%.2f Nacc=%.2f" % (
                row["tag"], row["t_cross_phi_crit"], row["phi_max_at_cross"], row["max_abs_chi_at_cross"],
                row["abs_chi_at_phi_peak"], row["Nval_max_at_cross"], row["Nacc_max_at_cross"]), flush=True)
            return row

        with ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
            out["W1_chi_at_phi_crit_crossing"] = list(ex.map(run_w1, w1_specs))
        save_out(out)

    # ------------------------------------------------------------------
    # [W2] Post-phi_c waterfall runs (reviewer's exact cases + chi0 sweep)
    # ------------------------------------------------------------------
    if not (resume and "W2_post_phi_crit_waterfall" in out):
        print("\n=== [W2] Post-phi_c waterfall evolution & control false-vacuum check (N=256) ===", flush=True)
        tr_rev = os.path.join(TMPDIR, "w2_c09_r35_tr.csv")
        pf_rev_end = os.path.join(TMPDIR, "w2_c09_r35_end.csv")
        base_c09_r35 = [
            "--model", "hybrid_plat", "--M_hyb", 1.0, "--c_phi", 2.0, "--phi_crit", 2.5,
            "--N", 256, "--phi0", 5.5, "--chi0", 0.9, "--V0", V0, "--k_over_h0", 1.0,
            "--d_chi", 0.7, "--s_kin_phi", -1, "--s_kin_chi", 1,
            "--target_Ne", 200, "--stop_on_60", 0, "--require_valley_for_hyb", 1,
            "--cfl", 0.3, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.10, "--ko_sigma", 0.05,
            "--ic_mode", "ratio", "--r_gp", 0.25, "--r_gc", 0.25, "--r_kp", 3.5, "--r_kc", 3.5,
        ]
        d_end = run_json(base_c09_r35 + ["--t_max", 1500.0, "--trace_file", tr_rev, "--trace_every", 10, "--final_profile_file", pf_rev_end])
        trows = list(csv.DictReader(open(tr_rev)))
        t_cross_35 = next(float(r["t"]) for r in trows if float(r["phi_max"]) <= 2.5)
        t_wf06_35 = next(float(r["t"]) for r in trows if float(r["t"]) > 100.0 and max(abs(float(r["chi_min"])), abs(float(r["chi_max"]))) >= 0.6)
        prof_end = analyze_profile(pf_rev_end)

        pf_c = os.path.join(TMPDIR, "w2_c09_r35_cross.csv")
        pf_w = os.path.join(TMPDIR, "w2_c09_r35_wf06.csv")
        d_c = run_json(base_c09_r35 + ["--t_max", t_cross_35, "--final_profile_file", pf_c])
        d_w = run_json(base_c09_r35 + ["--t_max", t_wf06_35, "--final_profile_file", pf_w])
        prof_c = analyze_profile(pf_c)
        prof_w = analyze_profile(pf_w)
        for p in (tr_rev, pf_rev_end, pf_c, pf_w):
            os.remove(p)

        rev_c09 = {
            "chi0": 0.9, "r_kp": 3.5, "N": 256,
            "at_last_phi_crit_crossing": {"t": t_cross_35, "max_H": d_c["max_H_all"], **prof_c},
            "at_waterfall_onset_chi_ge_0.6": {"t": t_wf06_35, "max_H": d_w["max_H_all"], **prof_w},
            "at_t1500_post_waterfall": {"t": 1500.0, "H_final": d_end["H_final"], "max_H": d_end["max_H_all"], "max_M": d_end["max_M_all"], **prof_end},
        }
        d_ctrl_stop = run_json([
            "--model", "hybrid_plat_ctrl", "--M_hyb", 1.0, "--c_phi", 2.0, "--phi_crit", 2.5,
            "--N", 256, "--phi0", 5.5, "--chi0", 0.0, "--V0", V0, "--k_over_h0", 1.0,
            "--d_chi", 0.7, "--s_kin_phi", -1, "--s_kin_chi", 1,
            "--t_max", 1500.0, "--target_Ne", 60, "--stop_on_60", 1, "--require_valley_for_hyb", 0,
            "--cfl", 0.3, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.10, "--ko_sigma", 0.05,
            "--ic_mode", "ratio", "--r_gp", 0.25, "--r_gc", 0.0, "--r_kp", 5.0, "--r_kc", 0.0,
        ])
        d_ctrl_full = run_json([
            "--model", "hybrid_plat_ctrl", "--M_hyb", 1.0, "--c_phi", 2.0, "--phi_crit", 2.5,
            "--N", 256, "--phi0", 5.5, "--chi0", 0.0, "--V0", V0, "--k_over_h0", 1.0,
            "--d_chi", 0.7, "--s_kin_phi", -1, "--s_kin_chi", 1,
            "--t_max", 1500.0, "--target_Ne", 200, "--stop_on_60", 0, "--require_valley_for_hyb", 1,
            "--cfl", 0.3, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.10, "--ko_sigma", 0.05,
            "--ic_mode", "ratio", "--r_gp", 0.25, "--r_gc", 0.0, "--r_kp", 5.0, "--r_kc", 0.0,
        ])
        ctrl_check = {
            "r_kp": 5.0, "N": 256,
            "require_valley_0_stop60": {
                "status": d_ctrl_stop["status"], "any_inf_60": d_ctrl_stop["any_inf_60"],
                "t_final": d_ctrl_stop["t_final"], "Nacc_min": d_ctrl_stop["Nacc_min"], "Nacc_max": d_ctrl_stop["Nacc_max"],
                "phi_max_f": d_ctrl_stop["phi_max_f"], "H_final": d_ctrl_stop["H_final"], "max_H": d_ctrl_stop["max_H_all"],
            },
            "full_t1500_false_vacuum": {
                "t_final": d_ctrl_full["t_final"], "Nval_max": d_ctrl_full["Nval_max"],
                "Nacc_min": d_ctrl_full["Nacc_min"], "Nacc_max": d_ctrl_full["Nacc_max"],
                "phi_max_f": d_ctrl_full["phi_max_f"], "H_final": d_ctrl_full["H_final"],
                "H_false_vac_exact": math.sqrt(V0 / 3.0), "frac_acc_f": d_ctrl_full["frac_acc_f"],
            },
        }

        def run_above_thr(item):
            tag, chi0, rkp = item
            pf = os.path.join(TMPDIR, f"w2_above_{tag}.csv")
            d = run_json([
                "--model", "hybrid_plat", "--M_hyb", 1.0, "--c_phi", 2.0, "--phi_crit", 2.5,
                "--N", 256, "--phi0", 5.5, "--chi0", chi0, "--V0", V0, "--k_over_h0", 1.0,
                "--d_chi", 0.7, "--s_kin_phi", -1, "--s_kin_chi", 1,
                "--t_max", 1500.0, "--target_Ne", 200, "--stop_on_60", 0, "--require_valley_for_hyb", 1,
                "--cfl", 0.3, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.10, "--ko_sigma", 0.05,
                "--ic_mode", "ratio", "--r_gp", 0.25, "--r_gc", 0.25, "--r_kp", rkp, "--r_kc", rkp,
                "--final_profile_file", pf,
            ])
            prof = analyze_profile(pf); os.remove(pf)
            return {"tag": tag, "chi0": chi0, "r_kp": rkp, "N": 256, "H_final": d["H_final"],
                    "max_H": d["max_H_all"], "max_M": d["max_M_all"], **prof}

        with ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
            above_rows = list(ex.map(run_above_thr, [
                ("hybM1_c0.05", 0.05, 2.75), ("hybM1_c0.25", 0.25, 2.95),
                ("hybM1_c0.50", 0.50, 3.20), ("hybM1_c0.90", 0.90, 3.50),
            ]))
        out["W2_post_phi_crit_waterfall"] = {
            "reviewer_c09_r35": rev_c09,
            "reviewer_ctrl_r50": ctrl_check,
            "hybM1_above_prewaterfall_threshold_N256": above_rows,
        }
        save_out(out)

    # ------------------------------------------------------------------
    # [W3] Resolution non-convergence & Z2 domain walls (N=128, 256, 512)
    # ------------------------------------------------------------------
    if not (resume and "W3_domain_wall_nonconvergence" in out):
        print("\n=== [W3] Classical full-waterfall resolution audit & Z2 domain walls (N=128, 256, 512) ===", flush=True)
        w3_tasks = [
            ("c0.90_r10.0_N128_ko0.05", 0.90, 10.0, 128, 0.05),
            ("c0.90_r10.0_N128_ko0.00", 0.90, 10.0, 128, 0.00),
            ("c0.90_r10.0_N256_ko0.05", 0.90, 10.0, 256, 0.05),
            ("c0.90_r10.0_N512_ko0.05", 0.90, 10.0, 512, 0.05),
            ("c0.50_r9.0_N128_ko0.05",  0.50,  9.0, 128, 0.05),
            ("c0.50_r9.0_N256_ko0.05",  0.50,  9.0, 256, 0.05),
            ("c0.50_r9.0_N512_ko0.05",  0.50,  9.0, 512, 0.05),
        ]

        def run_w3(item):
            tag, chi0, rkp, N, ko = item
            pf = os.path.join(TMPDIR, f"w3_{tag}.csv")
            d = run_json([
                "--model", "hybrid_plat", "--M_hyb", 1.0, "--c_phi", 2.0, "--phi_crit", 2.5,
                "--N", N, "--phi0", 5.5, "--chi0", chi0, "--V0", V0, "--k_over_h0", 1.0,
                "--d_chi", 0.7, "--s_kin_phi", -1, "--s_kin_chi", 1,
                "--t_max", 1500.0, "--target_Ne", 200, "--stop_on_60", 0, "--require_valley_for_hyb", 1,
                "--cfl", 0.3, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.10, "--ko_sigma", ko,
                "--ic_mode", "ratio", "--r_gp", 0.25, "--r_gc", 0.25, "--r_kp", rkp, "--r_kc", rkp,
                "--final_profile_file", pf,
            ])
            prof = analyze_profile(pf); os.remove(pf)
            return {
                "tag": tag, "chi0": chi0, "r_kp": rkp, "N": N, "ko_sigma": ko,
                "H_final": d["H_final"], "max_H": d["max_H_all"], "max_M": d["max_M_all"],
                "pass_60_Nacc": int(prof["Nacc_max"] >= 60.0), **prof,
            }

        with ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
            out["W3_domain_wall_nonconvergence"] = list(ex.map(run_w3, w3_tasks))
        save_out(out)

    # ------------------------------------------------------------------
    # [W4] Exact homogeneous ODE audit + quantum-floor waterfall comparison
    # ------------------------------------------------------------------
    if not (resume and "W4_homogeneous_ode_audit" in out):
        print("\n=== [W4] Homogeneous ODE pre-waterfall vs classical waterfall vs quantum floor ===", flush=True)
        w4_rows = []
        ode_cases = [
            ("hybM1_ctrl_v0",    1.0, 2.5, 2.0, 5.5, 0.00, 0.0, False),
            ("hybM1_c0.05_v0",   1.0, 2.5, 2.0, 5.5, 0.05, 0.0, True),
            ("hybM1_c0.25_v0",   1.0, 2.5, 2.0, 5.5, 0.25, 0.0, True),
            ("hybM1_c0.50_v0",   1.0, 2.5, 2.0, 5.5, 0.50, 0.0, True),
            ("hybM1_c0.90_v0",   1.0, 2.5, 2.0, 5.5, 0.90, 0.0, True),
            ("hybM1_c0.90_r0.25",1.0, 2.5, 2.0, 5.5, 0.90, 0.25, True),
            ("hybM0.5_ctrl_v0",  0.5, 2.0, 2.0, 5.5, 0.00, 0.0, False),
            ("hybM0.5_c0.05_v0", 0.5, 2.0, 2.0, 5.5, 0.05, 0.0, True),
            ("hybM0.5_c0.45_v0", 0.5, 2.0, 2.0, 5.5, 0.45, 0.0, True),
        ]
        for label, M, pc, cp, p0, c0, rkp, is2f in ode_cases:
            u0 = 1.0 - math.exp(-GAMMA * p0)
            Vc_here = V0 * (1.0 + cp * u0 * u0)
            nu4 = 0.5 * (pc * M) ** 2
            vp0 = -math.sqrt(2.0 * rkp * Vc_here)
            vc0 = math.sqrt(2.0 * rkp * Vc_here) if is2f else 0.0

            def rhs(t, y):
                p, vp, c, vc, na, nv = y
                em = math.exp(-GAMMA * p); u = 1.0 - em; w = 1.0 - (c * c) / (M * M)
                V = V0 * (w * w + cp * u * u + (p * p * c * c) / nu4) if is2f else V0 * (1.0 + cp * u * u)
                Vp = V0 * (2.0 * cp * GAMMA * u * em + (2.0 * p * c * c / nu4 if is2f else 0.0))
                Vc = V0 * (-4.0 * w * c / (M * M) + 2.0 * p * p * c / nu4) if is2f else 0.0
                kin = 0.5 * (vp * vp + (vc * vc if is2f else 0.0))
                H = math.sqrt((kin + V) / 3.0)
                is_acc = 1.0 if (V > 2.0 * kin) else 0.0
                in_val = 1.0 if (is_acc and abs(p) > pc and (not is2f or abs(c) < 0.5 * M)) else 0.0
                return [vp, -3.0 * H * vp - Vp, vc if is2f else 0.0, (-3.0 * H * vc - Vc) if is2f else 0.0, H * is_acc, H * in_val]

            sol = solve_ivp(rhs, [0, 3000], [p0, vp0, c0, vc0, 0.0, 0.0], rtol=1e-11, atol=1e-14, max_step=0.5)
            ts, ps, cs, na, nv = sol.t, sol.y[0], sol.y[2], sol.y[4], sol.y[5]
            idx_pc = np.where(ps < pc)[0]
            chi_pc = float(abs(cs[idx_pc[0]])) if len(idx_pc) else 0.0
            nacc_pc = float(na[idx_pc[0]]) if len(idx_pc) else float(na[-1])
            idx_wf = np.where((ts > 30.0) & (np.abs(cs) > 0.5 * M))[0]
            nacc_wf = float(na[idx_wf[0]]) if len(idx_wf) else None
            lam_plus = 0.5 * (-3.0 + math.sqrt(9.0 + 48.0 / (M * M)))
            dN_wf_q_sim = math.log(0.5 * M / (math.sqrt(V0 / 3.0) / (2.0 * math.pi))) / lam_plus
            dN_wf_q_cmb = math.log(0.5 * M / (math.sqrt(1e-10 / 3.0) / (2.0 * math.pi))) / lam_plus
            w4_rows.append({
                "label": label, "M_hyb": M, "phi_crit": pc, "chi0": c0, "r_kp": rkp, "is2f": is2f,
                "Nval_pre_waterfall": float(nv[-1]), "Nacc_at_phi_crit": nacc_pc,
                "abs_chi_at_phi_crit": chi_pc, "Nacc_at_wf_0.5M": nacc_wf,
                "delta_N_classical_wf": (nacc_wf - nacc_pc) if nacc_wf is not None else None,
                "tachyonic_rate_lambda_plus": lam_plus,
                "quantum_floor_dN_wf_V0_1e-2": dN_wf_q_sim,
                "quantum_floor_dN_wf_V0_1e-10": dN_wf_q_cmb,
            })
        out["W4_homogeneous_ode_audit"] = w4_rows
        save_out(out)

    # ------------------------------------------------------------------
    # [W5] Early |chi| < 0.5 M gate sensitivity (--hyb_chi_gate 0, N=256)
    # ------------------------------------------------------------------
    if not (resume and "W5_chi_gate_sensitivity_N256" in out):
        print("\n=== [W5] Pure pre-phi_c accelerated e-folds (--hyb_chi_gate 0, Conv b & a, N=256) ===", flush=True)

        def do_w5_convb(item):
            tag, chi0, lo, hi = item
            base = [
                "--model", "hybrid_plat", "--M_hyb", 1.0, "--c_phi", 2.0, "--phi_crit", 2.5,
                "--N", 256, "--phi0", 5.5, "--chi0", chi0, "--V0", V0, "--k_over_h0", 1.0,
                "--d_chi", 0.7, "--s_kin_phi", -1, "--s_kin_chi", 1,
                "--t_max", 750.0, "--target_Ne", 60, "--stop_on_60", 1,
                "--require_valley_for_hyb", 1, "--hyb_chi_gate", 0,
                "--cfl", 0.3, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.10, "--ko_sigma", 0.05,
                "--ic_mode", "ratio", "--r_gp", 0.25, "--r_gc", 0.25,
            ]
            a, b, da, db = bisect_pre_phic(lambda r: run_json(base + ["--r_kp", r, "--r_kc", r]), lo, hi, n_iter=9)
            mid = 0.5 * (a + b)
            ktsig = da["Om_kp0"] + da["Om_kc0"] + da["Om_sig0"]
            row = {
                "tag": tag, "chi0": chi0, "conv": "b", "hyb_chi_gate": 0,
                "r_kp_pass": a, "r_kp_fail": b, "r_kp_mid": mid,
                "E_kp_nom_mid_V0": mid * V_ctrl / V0,
                "Om_kt0": da["Om_kp0"] + da["Om_kc0"], "Om_sig0": da["Om_sig0"],
                "Om_kt_plus_sig0": ktsig, "Om_V0": da["Om_V0"],
                "psi_min": da["psi_min"], "psi_max": da["psi_max"], "max_H": da["max_H_all"],
            }
            print("  W5 Conv(b) %-12s r_kp=[%.4f,%.4f] mid=%.4f (%.2f V0) kt+sig=%.4f OmV=%.4f maxH=%.1e" % (
                tag, a, b, mid, row["E_kp_nom_mid_V0"], ktsig, da["Om_V0"], da["max_H_all"]), flush=True)
            return row

        def do_w5_conva(item):
            tag, chi0, lo, hi = item
            base = [
                "--model", "hybrid_plat", "--M_hyb", 1.0, "--c_phi", 2.0, "--phi_crit", 2.5,
                "--N", 256, "--phi0", 5.5, "--chi0", chi0, "--V0", V0, "--k_over_h0", 1.0,
                "--d_chi", 0.7, "--s_kin_phi", -1, "--s_kin_chi", 1,
                "--t_max", 750.0, "--target_Ne", 60, "--stop_on_60", 1,
                "--require_valley_for_hyb", 1, "--hyb_chi_gate", 0,
                "--cfl", 0.3, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.10, "--ko_sigma", 0.05,
                "--ic_mode", "omega", "--Om_gp", 0.025, "--Om_gc", 0.025,
            ]
            a, b, da, db = bisect_pre_phic(lambda ok: run_json(base + ["--Om_kp", 0.5 * ok, "--Om_kc", 0.5 * ok]), lo, hi, n_iter=9)
            mid = 0.5 * (a + b)
            ktsig = da["Om_kp0"] + da["Om_kc0"] + da["Om_sig0"]
            row = {
                "tag": tag, "chi0": chi0, "conv": "a", "hyb_chi_gate": 0,
                "Om_kt_pass": a, "Om_kt_fail": b, "Om_kt_mid": mid,
                "Om_kt0": da["Om_kp0"] + da["Om_kc0"], "Om_sig0": da["Om_sig0"],
                "Om_kt_plus_sig0": ktsig, "Om_V0": da["Om_V0"],
                "psi_min": da["psi_min"], "psi_max": da["psi_max"], "max_H": da["max_H_all"],
            }
            print("  W5 Conv(a) %-12s Om_kt=[%.4f,%.4f] mid=%.4f kt+sig=%.4f OmV=%.4f maxH=%.1e" % (
                tag, a, b, mid, ktsig, da["Om_V0"], da["max_H_all"]), flush=True)
            return row

        with ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
            w5_b = list(ex.map(do_w5_convb, [
                ("hybM1_c0.05", 0.05, 2.2, 3.6), ("hybM1_c0.25", 0.25, 2.4, 3.8),
                ("hybM1_c0.50", 0.50, 2.6, 4.2), ("hybM1_c0.90", 0.90, 2.8, 4.8),
            ]))
            w5_a = list(ex.map(do_w5_conva, [
                ("hybM1_c0.05", 0.05, 0.55, 0.90), ("hybM1_c0.25", 0.25, 0.55, 0.90),
                ("hybM1_c0.50", 0.50, 0.55, 0.90), ("hybM1_c0.90", 0.90, 0.50, 0.85),
            ]))
        out["W5_chi_gate_sensitivity_N256"] = {"conv_b": w5_b, "conv_a": w5_a}
        save_out(out)

    # ------------------------------------------------------------------
    # [W6] Cross-code validation of hybM1 (BSSNOK vs Tetrad-CMC, N=256)
    # ------------------------------------------------------------------
    if not (resume and "W6_hybM1_cross_code_bssn_vs_tetrad" in out):
        print("\n=== [W6] Cross-code validation of hybM1: BSSNOK vs Tetrad-CMC (N=256) ===", flush=True)
        w6_specs = [
            ("hybM1_ctrl",  "hybrid_plat_ctrl", False, 0.00, hyb_rev["hybM1_convb_N256"][0]["r_kp_pass"]),
            ("hybM1_c0.05", "hybrid_plat",      True,  0.05, hyb_rev["hybM1_convb_N256"][1]["r_kp_pass"]),
            ("hybM1_c0.50", "hybrid_plat",      True,  0.50, hyb_rev["hybM1_convb_N256"][3]["r_kp_pass"]),
            ("hybM1_c0.90", "hybrid_plat",      True,  0.90, hyb_rev["hybM1_convb_N256"][4]["r_kp_pass"]),
        ]

        def do_w6(sp):
            tag, model, is2f, chi0, rkp = sp
            tr_t = os.path.join(TMPDIR, f"w6_tet_{tag}.csv")
            tr_b = os.path.join(TMPDIR, f"w6_bssn_{tag}.csv")
            common = [
                "--model", model, "--M_hyb", 1.0, "--c_phi", 2.0, "--phi_crit", 2.5,
                "--N", 256, "--phi0", 5.5, "--chi0", chi0, "--V0", V0, "--k_over_h0", 1.0,
                "--d_chi", 0.7, "--s_kin_phi", -1, "--s_kin_chi", 1,
                "--ic_mode", "ratio", "--r_gp", 0.25, "--r_gc", 0.25 if is2f else 0.0,
                "--r_kp", rkp, "--r_kc", rkp if is2f else 0.0,
                "--cfl", 0.25, "--ko_sigma", 0.05,
            ]
            dt_ = run_json(common + ["--t_max", 5.0, "--dt_max", 0.005, "--stop_at_settled", 0, "--compute_weyl", 0,
                                     "--trace_file", tr_t, "--trace_every", 20], binary=TET_BIN)
            db = run_json(common + ["--t_max", 60.0, "--dt_frac_H", 0.01, "--dt_pot_fac", 0.08, "--stop_on_60", 0,
                                    "--trace_file", tr_b, "--trace_every", 20], binary=BSSN_BIN)
            rb = list(csv.DictReader(open(tr_b)))
            rt = list(csv.DictReader(open(tr_t)))
            os.remove(tr_b); os.remove(tr_t)
            Hb = np.array([float(r["H_avg"]) for r in rb]); pb = np.array([float(r["phi_max"]) for r in rb]); pab = np.array([float(r["phi_avg"]) for r in rb])
            Ht = np.array([float(r["h"]) for r in rt]); pt = np.array([float(r["phi_max"]) for r in rt]); pat = np.array([float(r["phi_avg"]) for r in rt])
            ib, it_ = np.argsort(Hb), np.argsort(Ht)
            slices = []
            for Hs in [0.15, 0.12, 0.10]:
                if Hb[ib[0]] <= Hs <= Hb[ib[-1]] and Ht[it_[0]] <= Hs <= Ht[it_[-1]]:
                    p_b, p_t = float(np.interp(Hs, Hb[ib], pb[ib])), float(np.interp(Hs, Ht[it_], pt[it_]))
                    pa_b, pa_t = float(np.interp(Hs, Hb[ib], pab[ib])), float(np.interp(Hs, Ht[it_], pat[it_]))
                    slices.append({
                        "H_slice": Hs,
                        "phi_max_bssn": p_b, "phi_max_tet": p_t, "rel_diff_phi_max": abs(p_b - p_t) / p_b,
                        "phi_avg_bssn": pa_b, "phi_avg_tet": pa_t, "rel_diff_phi_avg": abs(pa_b - pa_t) / pa_b,
                    })
            row = {
                "tag": tag, "chi0": chi0, "r_kp": rkp, "N": 256,
                "id_diff_h0": abs(dt_["h0"] - db["h0"]),
                "id_diff_L": abs(dt_["L"] - db["L"]),
                "id_diff_psi_max": abs(dt_["psi_max"] - db["psi_max"]),
                "id_diff_Om_V0": abs(dt_["Om_V0"] - db["Om_V0"]),
                "id_diff_Om_kp0": abs(dt_["Om_kp0"] - db["Om_kp0"]),
                "id_diff_Om_sig0": abs(dt_["Om_sig0"] - db["Om_sig0"]),
                "bssn_max_H": db["max_H_all"], "tet_max_H": dt_["max_H"],
                "tet_t_final": dt_["t_final"], "tet_h_final": dt_["h_final"],
                "matched_H_slices": slices,
            }
            s10 = next((s for s in slices if abs(s["H_slice"] - 0.10) < 1e-6), None)
            print("  W6 %-12s ID_d_h0=%.1e | @H=0.10 phi_max BSSN=%.5f Tet=%.5f (rel=%.2e) maxH_B=%.1e maxH_T=%.1e" % (
                tag, row["id_diff_h0"], s10["phi_max_bssn"], s10["phi_max_tet"], s10["rel_diff_phi_max"],
                db["max_H_all"], dt_["max_H"]), flush=True)
            return row

        with ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
            out["W6_hybM1_cross_code_bssn_vs_tetrad"] = list(ex.map(do_w6, w6_specs))
        save_out(out)

    # ------------------------------------------------------------------
    # [W7] N=512 2-point bracket confirmation for hybM1_c0.50 & c0.90 Conv (a)
    # ------------------------------------------------------------------
    if not (resume and "W7_hybM1_conva_N512_confirm" in out):
        print("\n=== [W7] N=512 bracket confirmation for hybM1_c0.50 & c0.90 Conv (a) ===", flush=True)

        def do_w7(r):
            base = [
                "--model", "hybrid_plat", "--M_hyb", 1.0, "--c_phi", 2.0, "--phi_crit", 2.5,
                "--N", 512, "--phi0", 5.5, "--chi0", r["chi0"], "--V0", V0, "--k_over_h0", 1.0,
                "--d_chi", 0.7, "--s_kin_phi", -1, "--s_kin_chi", 1,
                "--t_max", 750.0, "--target_Ne", 60, "--stop_on_60", 1, "--require_valley_for_hyb", 1,
                "--cfl", 0.3, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.10, "--ko_sigma", 0.05,
                "--ic_mode", "omega", "--Om_gp", 0.025, "--Om_gc", 0.025,
            ]
            dp = run_json(base + ["--Om_kp", 0.5 * r["Om_kt_pass"], "--Om_kc", 0.5 * r["Om_kt_pass"]])
            df = run_json(base + ["--Om_kp", 0.5 * r["Om_kt_fail"], "--Om_kc", 0.5 * r["Om_kt_fail"]])
            row = {
                "tag": r["tag"], "chi0": r["chi0"], "N": 512,
                "Om_kt_pass": r["Om_kt_pass"], "pass_ok": int(dp["any_inf_60"]),
                "Nval_pass": dp["Nval_max"], "max_H_pass": dp["max_H_all"], "max_M_pass": dp["max_M_all"],
                "Om_kt_fail": r["Om_kt_fail"], "fail_ok": int(not df["any_inf_60"]),
                "Nval_fail": df["Nval_max"], "max_H_fail": df["max_H_all"],
            }
            print("  W7 N=512 %-12s pass_ok=%d (Nval=%.2f maxH=%.1e maxM=%.1e) | fail_ok=%d (Nval=%.2f)" % (
                row["tag"], row["pass_ok"], row["Nval_pass"], row["max_H_pass"], row["max_M_pass"],
                row["fail_ok"], row["Nval_fail"]), flush=True)
            return row

        with ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
            out["W7_hybM1_conva_N512_confirm"] = list(ex.map(do_w7, hyb_rev["hybM1_conva_c050_c090_N256"]))
        save_out(out)

    # ------------------------------------------------------------------
    # [W8] Pre-phi_c target_Ne = 54 sensitivity (CMB quantum-floor proxy, N=256)
    # ------------------------------------------------------------------
    if not (resume and "W8_quantum_waterfall_proxy_Ne54_N256" in out):
        print("\n=== [W8] Target-Ne=54 pre-phi_c sensitivity (--hyb_chi_gate 0, N=256) ===", flush=True)
        w8_specs = [
            ("hybM1_ctrl",  "hybrid_plat_ctrl", False, 0.00, 2.5, 4.5),
            ("hybM1_c0.05", "hybrid_plat",      True,  0.05, 2.5, 4.5),
            ("hybM1_c0.25", "hybrid_plat",      True,  0.25, 2.8, 5.0),
            ("hybM1_c0.50", "hybrid_plat",      True,  0.50, 3.0, 5.5),
            ("hybM1_c0.90", "hybrid_plat",      True,  0.90, 3.4, 6.2),
        ]

        def do_w8(item):
            tag, model, is2f, chi0, lo, hi = item
            base = [
                "--model", model, "--M_hyb", 1.0, "--c_phi", 2.0, "--phi_crit", 2.5,
                "--N", 256, "--phi0", 5.5, "--chi0", chi0, "--V0", V0, "--k_over_h0", 1.0,
                "--d_chi", 0.7, "--s_kin_phi", -1, "--s_kin_chi", 1,
                "--t_max", 750.0, "--target_Ne", 54.0, "--stop_on_60", 1,
                "--require_valley_for_hyb", 1, "--hyb_chi_gate", 0,
                "--cfl", 0.3, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.10, "--ko_sigma", 0.05,
                "--ic_mode", "ratio", "--r_gp", 0.25, "--r_gc", 0.25 if is2f else 0.0,
            ]
            a, b, da, db = bisect_pre_phic(
                lambda r: run_json(base + ["--r_kp", r, "--r_kc", r if is2f else 0.0]), lo, hi, n_iter=9
            )
            mid = 0.5 * (a + b)
            ktsig = da["Om_kp0"] + da["Om_kc0"] + da["Om_sig0"]
            row = {
                "tag": tag, "chi0": chi0, "target_Ne_pre": 54.0, "hyb_chi_gate": 0,
                "r_kp_pass": a, "r_kp_fail": b, "r_kp_mid": mid,
                "E_kp_nom_mid_V0": mid * V_ctrl / V0,
                "Om_kt0": da["Om_kp0"] + da["Om_kc0"], "Om_sig0": da["Om_sig0"],
                "Om_kt_plus_sig0": ktsig, "Om_V0": da["Om_V0"], "max_H": da["max_H_all"],
            }
            print("  W8 Ne=54 %-12s r_kp=[%.4f,%.4f] mid=%.4f (%.2f V0) kt+sig=%.4f OmV=%.4f maxH=%.1e" % (
                tag, a, b, mid, row["E_kp_nom_mid_V0"], ktsig, da["Om_V0"], da["max_H_all"]), flush=True)
            return row

        with ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
            out["W8_quantum_waterfall_proxy_Ne54_N256"] = list(ex.map(do_w8, w8_specs))
        save_out(out)

    # ------------------------------------------------------------------
    # [W7b] Remaining N=512 Conv (a) (ctrl, c0.05) + N=1024 Conv (b) (c0.90)
    # ------------------------------------------------------------------
    if not (resume and "W7b_hybM1_extra_res_confirm" in out):
        print("\n=== [W7b] N=512 Conv (a) (ctrl, c0.05) + N=1024 Conv (b) (c0.90) ===", flush=True)

        def do_conva_512(item):
            tag, model, is2f, chi0, ok_p, ok_f = item
            base = [
                "--model", model, "--M_hyb", 1.0, "--c_phi", 2.0, "--phi_crit", 2.5,
                "--N", 512, "--phi0", 5.5, "--chi0", chi0, "--V0", V0, "--k_over_h0", 1.0,
                "--d_chi", 0.7, "--s_kin_phi", -1, "--s_kin_chi", 1,
                "--t_max", 750.0, "--target_Ne", 60, "--stop_on_60", 1, "--require_valley_for_hyb", 1,
                "--cfl", 0.3, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.10, "--ko_sigma", 0.05,
                "--ic_mode", "omega", "--Om_gp", 0.025 if is2f else 0.05, "--Om_gc", 0.025 if is2f else 0.0,
            ]
            dp = run_json(base + ["--Om_kp", 0.5 * ok_p if is2f else ok_p, "--Om_kc", 0.5 * ok_p if is2f else 0.0])
            df = run_json(base + ["--Om_kp", 0.5 * ok_f if is2f else ok_f, "--Om_kc", 0.5 * ok_f if is2f else 0.0])
            row = {
                "tag": tag, "conv": "a", "N": 512,
                "x_pass": ok_p, "pass_ok": int(dp["any_inf_60"]), "Nval_pass": dp["Nval_max"],
                "max_H_pass": dp["max_H_all"], "max_M_pass": dp["max_M_all"],
                "x_fail": ok_f, "fail_ok": int(not df["any_inf_60"]), "Nval_fail": df["Nval_max"],
            }
            print("  W7b N=512 %-12s pass_ok=%d (Nval=%.2f maxH=%.1e maxM=%.1e) | fail_ok=%d (Nval=%.2f)" % (
                tag, row["pass_ok"], row["Nval_pass"], row["max_H_pass"], row["max_M_pass"],
                row["fail_ok"], row["Nval_fail"]), flush=True)
            return row

        with ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
            extra_conva = list(ex.map(do_conva_512, [
                ("hybM1_ctrl",  "hybrid_plat_ctrl", False, 0.00, 0.6641, 0.6650),
                ("hybM1_c0.05", "hybrid_plat",      True,  0.05, 0.7521, 0.7529),
            ]))

        # N=1024 2-point bracket confirmation of headline hybM1_c0.90 Conv (b)
        r90 = hyb_rev["hybM1_convb_N256"][4]
        base1024 = [
            "--model", "hybrid_plat", "--M_hyb", 1.0, "--c_phi", 2.0, "--phi_crit", 2.5,
            "--N", 1024, "--phi0", 5.5, "--chi0", 0.90, "--V0", V0, "--k_over_h0", 1.0,
            "--d_chi", 0.7, "--s_kin_phi", -1, "--s_kin_chi", 1,
            "--t_max", 750.0, "--target_Ne", 60, "--stop_on_60", 1, "--require_valley_for_hyb", 1,
            "--cfl", 0.3, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.10, "--ko_sigma", 0.05,
            "--ic_mode", "ratio", "--r_gp", 0.25, "--r_gc", 0.25,
        ]
        with ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
            fp = ex.submit(run_json, base1024 + ["--r_kp", r90["r_kp_pass"], "--r_kc", r90["r_kp_pass"]])
            ff = ex.submit(run_json, base1024 + ["--r_kp", r90["r_kp_fail"], "--r_kc", r90["r_kp_fail"]])
            dp1024, df1024 = fp.result(), ff.result()
        c09_1024 = {
            "tag": "hybM1_c0.90", "conv": "b", "N": 1024,
            "r_kp_pass": r90["r_kp_pass"], "pass_ok": int(dp1024["any_inf_60"]),
            "Nval_pass": dp1024["Nval_max"], "max_H_pass": dp1024["max_H_all"], "max_M_pass": dp1024["max_M_all"],
            "r_kp_fail": r90["r_kp_fail"], "fail_ok": int(not df1024["any_inf_60"]),
            "Nval_fail": df1024["Nval_max"], "max_H_fail": df1024["max_H_all"],
        }
        print("  W7b N=1024 hybM1_c0.90 Conv(b): pass_ok=%d (Nval=%.2f maxH=%.2e maxM=%.2e) | fail_ok=%d (Nval=%.2f)" % (
            c09_1024["pass_ok"], c09_1024["Nval_pass"], c09_1024["max_H_pass"], c09_1024["max_M_pass"],
            c09_1024["fail_ok"], c09_1024["Nval_fail"]), flush=True)
        out["W7b_hybM1_extra_res_confirm"] = {"conva_N512": extra_conva, "c090_convb_N1024": c09_1024}
        save_out(out)

    # ------------------------------------------------------------------
    # [W9] 4th-order PDE constraint convergence directly on hybM1_c0.90
    # ------------------------------------------------------------------
    if not (resume and "W9_hybM1_pde_4th_order" in out):
        print("\n=== [W9] 4th-order PDE constraint convergence on hybM1_c0.90 (N=64..512, ko=0, proj=0) ===", flush=True)
        pde_rows = []
        prev = None
        for N in [64, 128, 256, 512]:
            d = run_json([
                "--model", "hybrid_plat", "--M_hyb", 1.0, "--c_phi", 2.0, "--phi_crit", 2.5,
                "--N", N, "--phi0", 5.5, "--chi0", 0.90, "--V0", V0, "--k_over_h0", 1.0,
                "--d_chi", 0.7, "--s_kin_phi", -1, "--s_kin_chi", 1,
                "--ic_mode", "ratio", "--r_gp", 0.25, "--r_gc", 0.25, "--r_kp", 3.36, "--r_kc", 3.36,
                "--t_max", 10.0, "--cfl", 0.2, "--dt_frac_H", 0.005, "--dt_pot_fac", 0.05,
                "--ko_sigma", 0.0, "--project_alg", 0, "--stop_on_60", 0,
            ])
            row = {
                "N": N, "max_H": d["max_H_all"], "l2_H": d["max_l2H_all"],
                "max_M": d["max_M_all"], "l2_M": d["max_l2M_all"], "max_G": d["max_G_all"],
                "ord_H": math.log2(prev["l2_H"] / d["max_l2H_all"]) if prev else None,
                "ord_M": math.log2(prev["l2_M"] / d["max_l2M_all"]) if prev else None,
                "ord_G": math.log2(prev["max_G"] / d["max_G_all"]) if prev else None,
            }
            prev = row
            pde_rows.append(row)
            print("  W9 PDE N=%4d: l2H=%.3e (p=%s) l2M=%.3e (p=%s) maxG=%.3e (p=%s)" % (
                N, row["l2_H"], f"{row['ord_H']:.2f}" if row["ord_H"] else "--",
                row["l2_M"], f"{row['ord_M']:.2f}" if row["ord_M"] else "--",
                row["max_G"], f"{row['ord_G']:.2f}" if row["ord_G"] else "--"), flush=True)
        out["W9_hybM1_pde_4th_order"] = pde_rows
        save_out(out)

    # ------------------------------------------------------------------
    # [W10] Numerical robustness of hybM1_c0.90 Conv (b): dt halving, KO, gauge, scale invariance
    # ------------------------------------------------------------------
    if not (resume and "W10_hybM1_numerical_robustness" in out):
        print("\n=== [W10] Numerical robustness of hybM1_c0.90 Conv (b) (dt, KO, gauge, V0 scale) ===", flush=True)
        r90 = hyb_rev["hybM1_convb_N256"][4]
        rctrl = hyb_rev["hybM1_convb_N256"][0]

        def check_pair_c09(label, extra_args, v0_use=V0, tmax_use=750.0):
            base = [
                "--model", "hybrid_plat", "--M_hyb", 1.0, "--c_phi", 2.0, "--phi_crit", 2.5,
                "--N", 256, "--phi0", 5.5, "--chi0", 0.90, "--V0", v0_use, "--k_over_h0", 1.0,
                "--d_chi", 0.7, "--s_kin_phi", -1, "--s_kin_chi", 1,
                "--t_max", tmax_use, "--target_Ne", 60, "--stop_on_60", 1, "--require_valley_for_hyb", 1,
                "--ic_mode", "ratio", "--r_gp", 0.25, "--r_gc", 0.25,
            ] + extra_args
            dp = run_json(base + ["--r_kp", r90["r_kp_pass"], "--r_kc", r90["r_kp_pass"]])
            df = run_json(base + ["--r_kp", r90["r_kp_fail"], "--r_kc", r90["r_kp_fail"]])
            row = {
                "label": label, "pass_ok": int(dp["any_inf_60"]), "fail_ok": int(not df["any_inf_60"]),
                "Nval_pass": dp["Nval_max"], "Nval_fail": df["Nval_max"],
                "Nval_min_pass": dp["Nval_min"], "t_final_pass": dp["t_final"], "steps_pass": dp["steps"],
                "max_H_pass": dp["max_H_all"], "max_M_pass": dp["max_M_all"],
                "psi_min": dp["psi_min"], "psi_max": dp["psi_max"],
            }
            print("  W10 %-24s pass=%d (Nval=%.4f maxH=%.2e) | fail=%d (Nval=%.4f)" % (
                label, row["pass_ok"], row["Nval_pass"], row["max_H_pass"], row["fail_ok"], row["Nval_fail"]), flush=True)
            return row

        dt_rows = [
            check_pair_c09("dt_1x_prod", ["--cfl", 0.30, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.10, "--ko_sigma", 0.05]),
            check_pair_c09("dt_0.5x",    ["--cfl", 0.15, "--dt_frac_H", 0.0075, "--dt_pot_fac", 0.05, "--ko_sigma", 0.05]),
            check_pair_c09("dt_0.25x",   ["--cfl", 0.075, "--dt_frac_H", 0.00375, "--dt_pot_fac", 0.025, "--ko_sigma", 0.05]),
        ]
        ko_rows = [
            check_pair_c09("ko_0.00", ["--cfl", 0.30, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.10, "--ko_sigma", 0.00]),
            check_pair_c09("ko_0.05", ["--cfl", 0.30, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.10, "--ko_sigma", 0.05]),
            check_pair_c09("ko_0.10", ["--cfl", 0.30, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.10, "--ko_sigma", 0.10]),
        ]
        gauge_rows = [
            check_pair_c09("gauge_c1_0.5", ["--cfl", 0.30, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.10, "--ko_sigma", 0.05, "--gauge_c1", 0.5, "--gauge_c2", 1.0]),
            check_pair_c09("gauge_c1_1.0", ["--cfl", 0.30, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.10, "--ko_sigma", 0.05, "--gauge_c1", 1.0, "--gauge_c2", 1.0]),
            check_pair_c09("gauge_c1_2.0", ["--cfl", 0.30, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.10, "--ko_sigma", 0.05, "--gauge_c1", 2.0, "--gauge_c2", 1.0]),
            check_pair_c09("gauge_geodesic", ["--cfl", 0.30, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.10, "--ko_sigma", 0.05, "--pure_geodesic", 1]),
        ]
        # Also check pure geodesic on hybM1_ctrl!
        base_ctrl_geo = [
            "--model", "hybrid_plat_ctrl", "--M_hyb", 1.0, "--c_phi", 2.0, "--phi_crit", 2.5,
            "--N", 256, "--phi0", 5.5, "--chi0", 0.0, "--V0", V0, "--k_over_h0", 1.0,
            "--d_chi", 0.7, "--s_kin_phi", -1, "--s_kin_chi", 1,
            "--t_max", 750.0, "--target_Ne", 60, "--stop_on_60", 1, "--require_valley_for_hyb", 1,
            "--cfl", 0.30, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.10, "--ko_sigma", 0.05, "--pure_geodesic", 1,
            "--ic_mode", "ratio", "--r_gp", 0.25, "--r_gc", 0.0,
        ]
        dcgp = run_json(base_ctrl_geo + ["--r_kp", rctrl["r_kp_pass"], "--r_kc", 0.0])
        dcgf = run_json(base_ctrl_geo + ["--r_kp", rctrl["r_kp_fail"], "--r_kc", 0.0])
        gauge_rows.append({
            "label": "ctrl_gauge_geodesic", "pass_ok": int(dcgp["any_inf_60"]), "fail_ok": int(not dcgf["any_inf_60"]),
            "Nval_pass": dcgp["Nval_max"], "Nval_fail": dcgf["Nval_max"],
            "Nval_min_pass": dcgp["Nval_min"], "t_final_pass": dcgp["t_final"], "steps_pass": dcgp["steps"],
            "max_H_pass": dcgp["max_H_all"], "max_M_pass": dcgp["max_M_all"],
        })
        print("  W10 %-24s pass=%d (Nval=%.4f maxH=%.2e) | fail=%d (Nval=%.4f)" % (
            "ctrl_gauge_geodesic", int(dcgp["any_inf_60"]), dcgp["Nval_max"], dcgp["max_H_all"], int(not dcgf["any_inf_60"]), dcgf["Nval_max"]), flush=True)

        scale_rows = []
        for v0s, tmaxs in [(1e-2, 750.0), (1e-4, 7500.0), (1e-6, 75000.0)]:
            ds = run_json([
                "--model", "hybrid_plat", "--M_hyb", 1.0, "--c_phi", 2.0, "--phi_crit", 2.5,
                "--N", 256, "--phi0", 5.5, "--chi0", 0.90, "--V0", v0s, "--k_over_h0", 1.0,
                "--d_chi", 0.7, "--s_kin_phi", -1, "--s_kin_chi", 1,
                "--t_max", tmaxs, "--target_Ne", 60, "--stop_on_60", 1, "--require_valley_for_hyb", 1,
                "--cfl", 0.30, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.10, "--ko_sigma", 0.05,
                "--ic_mode", "ratio", "--r_gp", 0.25, "--r_gc", 0.25, "--r_kp", r90["r_kp_pass"], "--r_kc", r90["r_kp_pass"],
            ])
            srow = {
                "V0": v0s, "steps": ds["steps"], "t_times_sqrtV0": ds["t_final"] * math.sqrt(v0s),
                "Nval_min": ds["Nval_min"], "Nval_max": ds["Nval_max"],
                "psi_min": ds["psi_min"], "psi_max": ds["psi_max"],
                "max_H": ds["max_H_all"], "max_M_over_sqrtV0": ds["max_M_all"] / math.sqrt(v0s),
            }
            scale_rows.append(srow)
            print("  W10 scale V0=%.0e steps=%d t*sqrtV0=%.10f Nval_max=%.10f maxH=%.4e maxM/sqrtV0=%.8f" % (
                v0s, srow["steps"], srow["t_times_sqrtV0"], srow["Nval_max"], srow["max_H"], srow["max_M_over_sqrtV0"]), flush=True)

        out["W10_hybM1_numerical_robustness"] = {
            "dt_halving": dt_rows, "ko_sensitivity": ko_rows,
            "gauge_invariance": gauge_rows, "scale_invariance": scale_rows,
        }
        save_out(out)

    # ------------------------------------------------------------------
    # [W11] Complete N=1024 confirmation for all remaining hybM1 Conv (b) rows
    # ------------------------------------------------------------------
    if not (resume and "W11_hybM1_convb_N1024_all" in out):
        print("\n=== [W11] N=1024 2-point bracket confirmation for hybM1 Conv (b) (ctrl, c0.05, c0.25, c0.50) ===", flush=True)
        w11_specs = [
            ("hybM1_ctrl",  "hybrid_plat_ctrl", False, 0.00, hyb_rev["hybM1_convb_N256"][0]["r_kp_pass"], hyb_rev["hybM1_convb_N256"][0]["r_kp_fail"]),
            ("hybM1_c0.05", "hybrid_plat",      True,  0.05, hyb_rev["hybM1_convb_N256"][1]["r_kp_pass"], hyb_rev["hybM1_convb_N256"][1]["r_kp_fail"]),
            ("hybM1_c0.25", "hybrid_plat",      True,  0.25, hyb_rev["hybM1_convb_N512_c025_expanded"]["r_kp_pass"], hyb_rev["hybM1_convb_N512_c025_expanded"]["r_kp_fail"]),
            ("hybM1_c0.50", "hybrid_plat",      True,  0.50, hyb_rev["hybM1_convb_N256"][3]["r_kp_pass"], hyb_rev["hybM1_convb_N256"][3]["r_kp_fail"]),
        ]
        w11_rows = []
        for tag, model, is2f, chi0, rp, rf in w11_specs:
            base = [
                "--model", model, "--M_hyb", 1.0, "--c_phi", 2.0, "--phi_crit", 2.5,
                "--N", 1024, "--phi0", 5.5, "--chi0", chi0, "--V0", V0, "--k_over_h0", 1.0,
                "--d_chi", 0.7, "--s_kin_phi", -1, "--s_kin_chi", 1,
                "--t_max", 750.0, "--target_Ne", 60, "--stop_on_60", 1, "--require_valley_for_hyb", 1,
                "--cfl", 0.3, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.10, "--ko_sigma", 0.05,
                "--ic_mode", "ratio", "--r_gp", 0.25, "--r_gc", 0.25 if is2f else 0.0,
            ]
            with ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
                fp = ex.submit(run_json, base + ["--r_kp", rp, "--r_kc", rp if is2f else 0.0])
                ff = ex.submit(run_json, base + ["--r_kp", rf, "--r_kc", rf if is2f else 0.0])
                dp, df = fp.result(), ff.result()
            row = {
                "tag": tag, "chi0": chi0, "N": 1024,
                "r_kp_pass": rp, "pass_ok": int(dp["any_inf_60"]), "Nval_pass": dp["Nval_max"],
                "max_H_pass": dp["max_H_all"], "max_M_pass": dp["max_M_all"],
                "r_kp_fail": rf, "fail_ok": int(not df["any_inf_60"]), "Nval_fail": df["Nval_max"],
            }
            w11_rows.append(row)
            print("  W11 N=1024 %-12s pass=%d (Nval=%.2f maxH=%.2e maxM=%.2e) | fail=%d (Nval=%.2f)" % (
                tag, row["pass_ok"], row["Nval_pass"], row["max_H_pass"], row["max_M_pass"],
                row["fail_ok"], row["Nval_fail"]), flush=True)
        out["W11_hybM1_convb_N1024_all"] = w11_rows
        save_out(out)

    # ------------------------------------------------------------------
    # [W12] Wavenumber (k/H0 = 0.5, 2.0) and phase (d_chi = 0, pi/2, pi) sensitivity of hybM1 Conv (b)
    # ------------------------------------------------------------------
    if not (resume and "W12_hybM1_kH_and_phase_sensitivity" in out):
        print("\n=== [W12] Wavenumber (k/H0=0.5, 2.0) & phase (d_chi=0, pi/2, pi) sensitivity (N=256) ===", flush=True)
        w12_specs = [
            ("ctrl_kH0.5",   "hybrid_plat_ctrl", False, 0.00, 0.5, 0.7,    8.0, 9.5),
            ("c0.90_kH0.5",  "hybrid_plat",      True,  0.90, 0.5, 0.7,    9.0, 11.0),
            ("ctrl_kH2.0",   "hybrid_plat_ctrl", False, 0.00, 2.0, 0.7,    0.6, 1.0),
            ("c0.90_kH2.0",  "hybrid_plat",      True,  0.90, 2.0, 0.7,    0.6, 1.0),
            ("c0.90_dchi0",  "hybrid_plat",      True,  0.90, 1.0, 0.0,    3.0, 4.0),
            ("c0.90_dchi1.57","hybrid_plat",     True,  0.90, 1.0, 1.5708, 2.5, 3.2),
            ("c0.90_dchi3.14","hybrid_plat",     True,  0.90, 1.0, 3.1416, 1.3, 2.0),
        ]

        def do_w12(sp):
            tag, model, is2f, chi0, kH, dchi, lo, hi = sp
            base = [
                "--model", model, "--M_hyb", 1.0, "--c_phi", 2.0, "--phi_crit", 2.5,
                "--N", 256, "--phi0", 5.5, "--chi0", chi0, "--V0", V0, "--k_over_h0", kH,
                "--d_chi", dchi, "--s_kin_phi", -1, "--s_kin_chi", 1,
                "--t_max", 750.0, "--target_Ne", 60, "--stop_on_60", 1, "--require_valley_for_hyb", 1,
                "--cfl", 0.3, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.10, "--ko_sigma", 0.05,
                "--ic_mode", "ratio", "--r_gp", 0.25, "--r_gc", 0.25 if is2f else 0.0,
            ]
            a, b, da, db = bisect_pre_phic(
                lambda r: run_json(base + ["--r_kp", r, "--r_kc", r if is2f else 0.0]), lo, hi, n_iter=9
            )
            mid = 0.5 * (a + b)
            ktsig = da["Om_kp0"] + da["Om_kc0"] + da["Om_sig0"]
            row = {
                "tag": tag, "chi0": chi0, "k_over_h0": kH, "d_chi": dchi,
                "r_kp_pass": a, "r_kp_fail": b, "r_kp_mid": mid,
                "E_kp_nom_mid_V0": mid * V_ctrl / V0,
                "Om_kt0": da["Om_kp0"] + da["Om_kc0"], "Om_sig0": da["Om_sig0"],
                "Om_kt_plus_sig0": ktsig, "Om_V0": da["Om_V0"],
                "psi_min": da["psi_min"], "psi_max": da["psi_max"], "max_H": da["max_H_all"],
            }
            print("  W12 %-15s r_kp=[%.4f,%.4f] mid=%.4f (%.2f V0) kt+sig=%.4f psi=[%.3f,%.3f] maxH=%.1e" % (
                tag, a, b, mid, row["E_kp_nom_mid_V0"], ktsig, da["psi_min"], da["psi_max"], da["max_H_all"]), flush=True)
            return row

        with ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
            out["W12_hybM1_kH_and_phase_sensitivity"] = list(ex.map(do_w12, w12_specs))
        save_out(out)

    print(f"\nWATERFALL AUDIT DONE in {time.time() - t0:.1f} s -> {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()

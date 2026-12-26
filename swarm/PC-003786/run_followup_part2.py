#!/usr/bin/env python3
"""Part 2 (fast parallel finish, max 3 cores) of PC-003786 follow-up experiments:
- hybM1_c0.25 N=1024 2-point bracket confirmation [0.75184, 0.75266]
- Clean ii_lg0.5_samesign_d0 bracket [0.65, 0.95] (single psi~1 branch)
- [F4] Clean coupled rescue-gradient check (below Lichnerowicz fold, N=256 & N=512)
- [F5] Clean low-V0 (Om_V0 ~ 1e-4, phi0=11.0) Regime B in ratio mode (psi ~ 1)
- [F6] Sub-horizon EPR (1406.2869) rescue/fail test at f in [0.02, 0.04, 0.08]
- [F7] Quantum-runaway B_multi audit (V0 = 1e-4 and 1e-10 M_Pl^4)
- [F8] Clean exact classical scale invariance check (V0 = 1e-2, 1e-4, 1e-6)
- [F9] Strong TT-shear check (Om_sig_TT ~ 0.15-0.25)
- [F10] Smooth 2-field (chi0=0.5) BSSN-1D vs Tetrad-CMC cross-code check
Merges [F1]-[F3] printed in .tmp/pc003786/followup.log into submission/PC-003786/data/followup.json.
"""
import csv
import json
import math
import os
import re
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
SUBDIR = os.path.join(ROOT, "submission", "PC-003786")
DATADIR = os.path.join(SUBDIR, "data")
TMPDIR = os.path.join(ROOT, ".tmp", "pc003786")
BSSN_BIN = os.path.join(TMPDIR, "bssn1d_2field")
TET_BIN = os.path.join(TMPDIR, "tetrad_cmc_2field")
ENV = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
MAX_WORKERS = 3


def run_json(binary, args):
    txt = subprocess.check_output([binary] + [str(a) for a in args], env=ENV).decode().strip()
    lines = [l for l in txt.splitlines() if l.strip().startswith("{")]
    return json.loads(lines[-1])


def bisect_thr(eval_fn, lo, hi, n_iter=8, hi_passes=False):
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
        "psi_min": d.get("psi_min", 0.0), "psi_max": d.get("psi_max", 0.0),
        "h0": d.get("h0", 0.0), "id_ham_res": d.get("id_ham_res", 0.0),
        "Om_kt0": d.get("Om_kp0", 0.0) + d.get("Om_kc0", 0.0),
        "Om_sig0": d.get("Om_sig0", 0.0),
        "Om_kt_plus_sig0": d.get("Om_kp0", 0.0) + d.get("Om_kc0", 0.0) + d.get("Om_sig0", 0.0),
        "Om_gt0": d.get("Om_gp0", 0.0) + d.get("Om_gc0", 0.0),
        "Om_V0": d.get("Om_V0", 0.0), "Om_curv0": d.get("Om_curv0", 0.0),
        "max_H": d.get("max_H_all", 0.0), "max_M": d.get("max_M_all", 0.0),
        "turnaround": int(d.get("any_turnaround", 0)),
    }


def main():
    t0 = time.time()
    out = {}

    # Parse completed [F1]-[F3] verbatim from .tmp/pc003786/followup.log if present
    log_path = os.path.join(TMPDIR, "followup.log")
    if os.path.exists(log_path):
        txt = open(log_path).read()
        out["f1_f3_log_raw"] = txt.strip()

    # Run clean ii_lg0.5_samesign_d0 in [0.65, 0.95] + hybM1_c0.25 N=1024 2-pt bracket in parallel!
    print("=== [Part2-A] hybM1_c0.25 N=1024 bracket + ii_lg0.5_samesign_d0 clean ===", flush=True)

    def run_hyb1024(ok_tot):
        return run_json(BSSN_BIN, [
            "--model", "hybrid_plat", "--M_hyb", 1.0, "--c_phi", 2.0, "--phi_crit", 2.5,
            "--N", 1024, "--phi0", 5.5, "--chi0", 0.25, "--V0", 1e-2, "--k_over_h0", 1.0,
            "--d_chi", 0.7, "--s_kin_phi", -1, "--s_kin_chi", 1,
            "--ic_mode", "omega", "--Om_gp", 0.025, "--Om_gc", 0.025,
            "--Om_kp", 0.5 * ok_tot, "--Om_kc", 0.5 * ok_tot,
            "--t_max", 5000, "--target_Ne", 60, "--stop_on_60", 1,
            "--cfl", 0.3, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.10, "--ko_sigma", 0.05,
        ])

    def run_lg05_ss():
        base = ["--model", "starobinsky_coupled", "--lambda_g", 0.5, "--N", 256,
                "--phi0", 6.0, "--chi0", 0.0, "--V0", 1e-2, "--k_over_h0", 1.0,
                "--d_chi", 0.0, "--s_kin_phi", -1, "--s_kin_chi", -1,
                "--t_max", 5000, "--target_Ne", 60, "--stop_on_60", 1,
                "--cfl", 0.3, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.12, "--ko_sigma", 0.05]
        br = bisect_thr(lambda ok: run_json(BSSN_BIN, base + ["--ic_mode", "omega", "--Om_gp", 0.025, "--Om_gc", 0.025, "--Om_kp", 0.5 * ok, "--Om_kc", 0.5 * ok]), 0.65, 0.95, n_iter=8, hi_passes=False)
        res = {"tag": "ii_lg0.5_samesign_d0_clean", "status": br["status"], "x_pass": br["x_lo"], "x_fail": br["x_hi"]}
        res.update(id_diag(br["d_lo"]))
        return res

    with ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
        f_lo = ex.submit(run_hyb1024, 0.75184)
        f_hi = ex.submit(run_hyb1024, 0.75266)
        f_lg = ex.submit(run_lg05_ss)
        d_lo1024, d_hi1024, lg05_ss = f_lo.result(), f_hi.result(), f_lg.result()

    out["hybM1_c0.25_N1024_bracket_check"] = {
        "ok_lo": 0.75184, "pass_lo": d_lo1024.get("any_inf_60"), "Nval_lo": d_lo1024.get("Nval_max"),
        "maxH_lo": d_lo1024.get("max_H_all"), "maxM_lo": d_lo1024.get("max_M_all"),
        "psi_lo": [d_lo1024.get("psi_min"), d_lo1024.get("psi_max")],
        "ok_hi": 0.75266, "pass_hi": d_hi1024.get("any_inf_60"), "Nval_hi": d_hi1024.get("Nval_max"),
        "maxH_hi": d_hi1024.get("max_H_all"), "maxM_hi": d_hi1024.get("max_M_all"),
    }
    out["ii_lg0.5_samesign_d0_clean"] = lg05_ss
    print("  hybM1 N=1024: ok=0.75184 pass=%s maxH=%.2e maxM=%.2e | ok=0.75266 pass=%s Nval=%.2f" % (
        d_lo1024.get("any_inf_60"), d_lo1024.get("max_H_all"), d_lo1024.get("max_M_all"),
        d_hi1024.get("any_inf_60"), d_hi1024.get("Nval_max")), flush=True)
    print("  ii_lg0.5_ss_d0: [%s] x=[%.4f,%.4f] Om_kt=%.4f Om_sig=%.4f kt+sig=%.4f psi=[%.2f,%.2f] maxH=%.1e" % (
        lg05_ss["status"], lg05_ss["x_pass"], lg05_ss["x_fail"], lg05_ss["Om_kt0"], lg05_ss["Om_sig0"],
        lg05_ss["Om_kt_plus_sig0"], lg05_ss["psi_min"], lg05_ss["psi_max"], lg05_ss["max_H"]), flush=True)

    # [F4] Clean coupled rescue-gradient check (below Lichnerowicz fold!)
    print("\n=== [F4] Clean coupled rescue-gradient check ===", flush=True)

    def do_cp(item):
        lg, N, hi = item
        base = ["--model", "starobinsky_coupled", "--lambda_g", lg, "--N", N, "--phi0", 6.0, "--chi0", 0.0,
                "--V0", 1e-2, "--k_over_h0", 1.0, "--d_chi", 0.7, "--s_kin_phi", -1, "--s_kin_chi", 1,
                "--t_max", 4000, "--target_Ne", 60, "--stop_on_60", 1,
                "--cfl", 0.3, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.12, "--ko_sigma", 0.05]
        br = bisect_thr(lambda rgp: run_json(BSSN_BIN, base + ["--ic_mode", "ratio", "--r_gp", rgp, "--r_gc", rgp, "--r_kp", 5.0, "--r_kc", 5.0]), 0.05, hi, n_iter=8, hi_passes=True)
        res = {"lambda_g": lg, "N": N, "status": br["status"], "r_gp_fail": br["x_lo"], "r_gp_pass": br["x_hi"]}
        res.update(id_diag(br["d_hi"]))
        return res

    cp_items = [(0.05, 256, 2.0), (0.2, 256, 2.0), (0.5, 256, 2.0), (1.0, 256, 2.0),
                (2.0, 256, 2.0), (5.0, 256, 3.0), (1.0, 512, 2.0)]
    with ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
        coup_rows = list(ex.map(do_cp, cp_items))
    for r in coup_rows:
        print("  lg=%4.2f N=%3d: [%s] r_gp=[%.3f,%.3f] Om_gt=%.4f Om_kt=%.4f Om_V=%.4f psi=[%.2f,%.2f] maxH=%.1e" % (
            r["lambda_g"], r["N"], r["status"][:7], r["r_gp_fail"], r["r_gp_pass"],
            r["Om_gt0"], r["Om_kt0"], r["Om_V0"], r["psi_min"], r["psi_max"], r["max_H"]), flush=True)
    out["coupled_rescue_clean"] = coup_rows

    # [F5] Clean low-V0 (Om_V0 ~ 1e-4, phi0=11.0) Regime B in ratio mode
    print("\n=== [F5] Clean low-V0 Regime B (phi0=11.0, r_gp=500, Om_V0 ~ 1e-4) ===", flush=True)
    rb_specs = [
        ("ctrl_1f",         "starobinsky_1f",      [],                                                  False, 11.0, 0.0,  -1),
        ("i_light_m0.1",    "starobinsky_light",   ["--m_chi_ratio", 0.1],                              True,  11.0, 0.0,  -1),
        ("i_light_m0.1_op", "starobinsky_light",   ["--m_chi_ratio", 0.1],                              True,  11.0, 0.0,   1),
        ("ii_coup_lg0.5",   "starobinsky_coupled", ["--lambda_g", 0.5],                                 True,  11.0, 0.0,  -1),
        ("ii_coup_lg2.0",   "starobinsky_coupled", ["--lambda_g", 2.0],                                 True,  11.0, 0.0,  -1),
        ("iii_hybM1_ctrl",  "hybrid_plat_ctrl",    ["--M_hyb", 1.0, "--c_phi", 2.0, "--phi_crit", 2.5], False, 11.0, 0.0,  -1),
        ("iii_hybM1_c0.25", "hybrid_plat",         ["--M_hyb", 1.0, "--c_phi", 2.0, "--phi_crit", 2.5], True,  11.0, 0.25, -1),
    ]

    def do_rb(sp):
        label, model, extra, is2f, phi0, chi0, sc = sp
        base = ["--model", model] + extra + [
            "--N", 256, "--ic_mode", "ratio", "--V0", 1e-2, "--k_over_h0", 1.0,
            "--phi0", phi0, "--chi0", chi0, "--d_chi", 0.7, "--s_kin_phi", -1, "--s_kin_chi", sc,
            "--t_max", 4000, "--target_Ne", 60, "--stop_on_60", 1,
            "--cfl", 0.3, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.10, "--ko_sigma", 0.05,
        ]
        br = bisect_thr(lambda lr: run_json(BSSN_BIN, base + ["--r_gp", 500.0, "--r_gc", 500.0 if is2f else 0.0, "--r_kp", 10.0 ** lr, "--r_kc", (10.0 ** lr) if is2f else 0.0]), 2.0, 5.0, n_iter=8, hi_passes=False)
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
    print("\n=== [F6] EPR (1406.2869) sub-horizon rigid-FLRW vs FULL GR ===", flush=True)
    V0_e, M_e, mu_e, nu_e = 1e-8, 0.03, 500.0, 0.015
    epr_items = [(p0, c0, A, f) for (p0, c0) in [(0.06, 0.010), (0.06, 0.005)]
                 for A in [0.2, 0.5, 0.8] for f in [0.02, 0.04, 0.08]]

    def do_epr(it):
        p0, c0, A, f = it
        dr = run_json(TET_BIN, ["--model", "hybrid_epr", "--rigid_flrw", 1, "--N", 64, "--ic_mode", "epr",
                                "--V0", V0_e, "--M_epr", M_e, "--mu_epr", mu_e, "--nu_epr", nu_e,
                                "--phi0", p0, "--chi0", c0, "--epr_vphi0", 0, "--epr_vchi0", 0,
                                "--epr_A_phi", A, "--epr_A_chi", A, "--epr_f", f, "--t_max", 8.0,
                                "--stop_at_settled", 1, "--dt_max", 0.005, "--max_steps", 150000])
        dg = run_json(BSSN_BIN, ["--model", "hybrid_epr", "--N", 64, "--ic_mode", "epr",
                                 "--V0", V0_e, "--M_epr", M_e, "--mu_epr", mu_e, "--nu_epr", nu_e, "--phi_crit", 0.0106066,
                                 "--phi0", p0, "--chi0", c0, "--epr_vphi0", 0, "--epr_vchi0", 0,
                                 "--epr_A_phi", A, "--epr_A_chi", A, "--epr_f", f, "--t_max", 1.2e5,
                                 "--target_Ne", 5.0, "--dt_frac_H", 0.02, "--dt_pot_fac", 0.05,
                                 "--stop_on_60", 1, "--cfl", 0.3, "--ko_sigma", 0.05, "--max_steps", 150000])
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
    gam = math.sqrt(2.0 / 3.0)
    def B_sr(phi, V0_phys):
        return (3.0 * V0_phys / (16.0 * math.pi * math.pi)) * math.exp(2.0 * gam * phi)
    out["quantum_runaway_audit"] = {
        "phi_sr_V0_1e-4": 0.5 / gam * math.log(16.0 * math.pi * math.pi / (3.0 * 1e-4)),
        "phi_sr_V0_1e-10": 0.5 / gam * math.log(16.0 * math.pi * math.pi / (3.0 * 1e-10)),
        "B_multi_phi6_V0_1e-4": B_sr(6.0, 1e-4), "B_multi_phi6_V0_1e-10": B_sr(6.0, 1e-10),
        "B_multi_phi11_V0_1e-4": B_sr(11.0, 1e-4), "B_multi_phi11_V0_1e-10": B_sr(11.0, 1e-10),
    }

    # [F8] Clean exact classical scale invariance
    print("\n=== [F8] Exact classical scale invariance ===", flush=True)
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
                        "psi_min": d["psi_min"], "psi_max": d["psi_max"], "max_H_all": d["max_H_all"],
                        "max_M_all": d["max_M_all"], "max_M_over_sqrtV0": d["max_M_all"] / math.sqrt(v0s)})
        print("  V0=%.0e steps=%d t*sqrtV0=%.4f Nacc=[%.4f,%.4f] maxH=%.2e maxM/sqrtV0=%.4f" % (
            v0s, d["steps"], d["t_final"] * math.sqrt(v0s), d["Nacc_min"], d["Nacc_max"],
            d["max_H_all"], d["max_M_all"] / math.sqrt(v0s)), flush=True)
    out["scale_invariance_clean"] = sc_rows

    # [F9] Strong TT shear check
    print("\n=== [F9] Strong TT-shear check (a1=0.6, a2=0.4) ===", flush=True)
    tt_tasks = [("ctrl_1f_TTstrong", "starobinsky_1f", [], False),
                ("i_light_m0.1_TTstrong", "starobinsky_light", ["--m_chi_ratio", 0.1], True),
                ("ii_coup_lg0.5_TTstrong", "starobinsky_coupled", ["--lambda_g", 0.5], True)]

    def do_tt(sp):
        tag, model, extra, is2f = sp
        base = ["--model", model] + extra + [
            "--N", 256, "--phi0", 6.0, "--chi0", 0.0, "--V0", 1e-2, "--k_over_h0", 1.0,
            "--d_chi", 0.7, "--s_kin_phi", -1, "--s_kin_chi", -1,
            "--a1", 0.6, "--a2", 0.4, "--b1", 0.1, "--b2", -0.05, "--kappa", 0.2, "--mz", 1,
            "--t_max", 4000, "--target_Ne", 60, "--stop_on_60", 1,
            "--cfl", 0.3, "--dt_frac_H", 0.015, "--dt_pot_fac", 0.12, "--ko_sigma", 0.05,
        ]
        br = bisect_thr(lambda ok: run_json(BSSN_BIN, base + ["--ic_mode", "omega", "--Om_gp", 0.025 if is2f else 0.05, "--Om_gc", 0.025 if is2f else 0.0, "--Om_kp", 0.5 * ok if is2f else ok, "--Om_kc", 0.5 * ok if is2f else 0.0]), 0.20, 0.92, n_iter=8, hi_passes=False)
        res = {"tag": tag, "status": br["status"], "x_pass": br["x_lo"], "x_fail": br["x_hi"]}
        res.update(id_diag(br["d_lo"]))
        return res

    with ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
        tt_rows = list(ex.map(do_tt, tt_tasks))
    for r in tt_rows:
        print("  %-24s [%s] x=[%.4f,%.4f] Om_kt=%.4f Om_sig=%.4f kt+sig=%.4f maxH=%.1e" % (
            r["tag"], r["status"][:7], r["x_pass"], r["x_fail"], r["Om_kt0"], r["Om_sig0"], r["Om_kt_plus_sig0"], r["max_H"]), flush=True)
    out["strong_tt_shear"] = tt_rows

    # [F10] Smooth 2-field (chi0=0.5) BSSN-1D vs Tetrad-CMC cross-code check
    print("\n=== [F10] BSSN-1D vs Tetrad-CMC cross-code check (chi0=0.5) ===", flush=True)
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
    rb_t = list(csv.DictReader(open(xb_prof)))
    rt_t = list(csv.DictReader(open(xt_prof)))
    t_H_b = np.array([float(r["H_avg"]) for r in rb_t])
    t_p_b = np.array([float(r["phi_avg"]) for r in rb_t])
    t_c_b = np.array([float(r["chi_avg"]) for r in rb_t])
    t_H_t = np.array([float(r["h"]) for r in rt_t])
    t_p_t = np.array([float(r["phi_avg"]) for r in rt_t])
    t_c_t = np.array([float(r["chi_avg"]) for r in rt_t])
    ib, it_ = np.argsort(t_H_b), np.argsort(t_H_t)
    cross_pts = []
    for Hs in [0.075, 0.070, 0.065, 0.060]:
        if t_H_b[ib[0]] <= Hs <= t_H_b[ib[-1]] and t_H_t[it_[0]] <= Hs <= t_H_t[it_[-1]]:
            pb, pt = float(np.interp(Hs, t_H_b[ib], t_p_b[ib])), float(np.interp(Hs, t_H_t[it_], t_p_t[it_]))
            cb, ct = float(np.interp(Hs, t_H_b[ib], t_c_b[ib])), float(np.interp(Hs, t_H_t[it_], t_c_t[it_]))
            cross_pts.append({"H_slice": Hs, "phi_bssn": pb, "phi_tet": pt, "dphi": abs(pb - pt),
                              "chi_bssn": cb, "chi_tet": ct, "dchi": abs(cb - ct)})
            print("  Cross H=%.3f: phi_bssn=%.5f phi_tet=%.5f (|d|=%.2e) | chi_bssn=%.5f chi_tet=%.5f (|d|=%.2e)" % (
                Hs, pb, pt, abs(pb - pt), cb, ct, abs(cb - ct)), flush=True)
    out["cross_bssn_vs_tetrad_2f"] = {"bssn_status": db["status"], "tet_status": dt_["status"],
                                       "bssn_max_H": db["max_H_all"], "tet_max_H": dt_["max_H"],
                                       "matched_H_points": cross_pts}

    with open(os.path.join(DATADIR, "followup_part2.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nFOLLOWUP PART 2 DONE in {time.time() - t0:.1f} s.", flush=True)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Reproducible full-GR 1+1D planar study driver for PC-003787.

Runs benchmarks (FLRW ODE, Bianchi-I analytical shear bound, Xue et al. 2013
arXiv:1308.3044 Eqs. 67-69), systematic inhomogeneous ekpyrotic-to-bounce scans
(Probes A-E), flagship worldline snapshots, and 4-resolution convergence tables.

Uses at most 3 parallel subprocesses (within swarm CPU budget).
Usage: python3 run_study.py [--compile] [--stage all|bench|probes|conv]
"""
import argparse
import concurrent.futures
import csv
import json
import math
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

ROOT = Path(__file__).resolve().parent
WORK = Path(os.environ.get("TMPDIR", str(Path.cwd() / ".tmp"))) / "pc003787"
WORK.mkdir(parents=True, exist_ok=True)
SRC = ROOT / "gh1d_bounce.cpp"
BIN = Path(os.environ.get("GH1D_BIN", str(WORK / "gh1d_bounce")))
MAX_WORKERS = 2


def compile_bin():
    cmd = ["g++", "-O3", "-std=c++17", "-Wall", "-Wextra", "-o", str(BIN), str(SRC), "-lm"]
    print("Compiling:", " ".join(cmd), flush=True)
    subprocess.check_call(cmd)


def ekpx_bg(c=4.0, cm=math.sqrt(3.0), V0=0.1, phib=0.0, D=0.5, fm=0.51, phi0=0.8, r0=30.0):
    V1 = fm * V0 * math.exp((cm - c) * phib)
    th = math.tanh((phi0 - phib) / D)
    s = 0.5 * (1.0 + th)
    V = -V0 * math.exp(-c * phi0) * s + V1 * math.exp(-cm * phi0) * (1.0 - s)
    Vek = V0 * math.exp(-c * phi0)
    pd0 = -math.sqrt(2.0 * Vek * c * c / (c * c - 6.0))
    rhop0 = 0.5 * pd0 * pd0 + V
    Echi0_abs = rhop0 / r0
    cd0 = math.sqrt(2.0 * Echi0_abs)
    H0 = -math.sqrt((rhop0 - Echi0_abs) / 3.0)
    return dict(V=V, pd0=pd0, rhop0=rhop0, Echi0_abs=Echi0_abs, cd0=cd0, H0=H0)


def xue_bg(V0=0.1, c=math.sqrt(3.0), phi0=0.0, r0=1000.0):
    V = V0 * math.exp(-c * phi0)
    pd0 = -math.sqrt(2.0 * c * c * V / (6.0 - c * c))
    rhop0 = 0.5 * pd0 * pd0 + V
    Echi0_abs = rhop0 / r0
    cd0 = math.sqrt(2.0 * Echi0_abs)
    H0 = -math.sqrt((rhop0 - Echi0_abs) / 3.0)
    return dict(V=V, pd0=pd0, rhop0=rhop0, Echi0_abs=Echi0_abs, cd0=cd0, H0=H0)


def run_one(tag, args_list, save_json=None, timeout=180):
    out_j = Path(save_json) if save_json else (WORK / f"_run_{tag}.json")
    cmd = [str(BIN)] + [str(x) for x in args_list] + ["--summary_json", str(out_j), "--quiet"]
    t0 = time.time()
    try:
        subprocess.run(cmd, check=True, timeout=timeout, capture_output=True)
        d = json.load(open(out_j))
    except subprocess.TimeoutExpired:
        d = {"status": "timeout", "outcome": "timeout", "stop_reason": "timeout"}
    except subprocess.CalledProcessError as e:
        err = e.stderr.decode(errors="replace").strip().replace("\n", " ")[:240]
        d = {"status": "error", "outcome": "error", "stop_reason": err}
    d["tag"] = tag
    d["wall_s"] = round(time.time() - t0, 3)
    if not save_json and out_j.exists():
        out_j.unlink()
    return d


def write_csv(path, rows):
    if not rows:
        return
    keys = []
    for r in rows:
        for k in r.keys():
            if k not in keys:
                keys.append(k)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        for r in rows:
            w.writerow(r)
    print(f"Wrote {len(rows)} rows -> {path}", flush=True)


def run_benchmarks():
    print("\n================ BENCHMARKS ================", flush=True)
    rows = []
    # Bench 1: Homogeneous EkpX RK4 dt convergence vs DOP853
    V0, c, cm, fm, phib, D, phi0, r0 = 0.1, 4.0, math.sqrt(3.0), 0.51, 0.0, 0.5, 0.8, 30.0
    bg = ekpx_bg(c, cm, V0, phib, D, fm, phi0, r0)

    def pot(p):
        th = math.tanh((p - phib) / D)
        s = 0.5 * (1.0 + th)
        ds = 0.5 * (1.0 - th * th) / D
        V1 = fm * V0 * math.exp((cm - c) * phib)
        return (
            -V0 * math.exp(-c * p) * s + V1 * math.exp(-cm * p) * (1.0 - s),
            V0 * c * math.exp(-c * p) * s - V0 * math.exp(-c * p) * ds
            - V1 * cm * math.exp(-cm * p) * (1.0 - s) - V1 * math.exp(-cm * p) * ds,
        )

    for dtm in [0.1, 0.05, 0.025, 0.0125]:
        ts_csv = WORK / f"bench1_dt_{dtm}.csv"
        d = run_one(f"b1_dt_{dtm}", [
            "--model", "ekpx", "--c", c, "--V0", V0, "--phib", phib, "--D", D, "--fm", fm,
            "--phi0", phi0, "--r0", r0, "--N", 16, "--k1", 0.05,
            "--c_dyn", 0.0, "--dt_max", dtm, "--t_max", 500, "--rel_expand_stop", 2.0,
            "--out_every", 10, "--ts_csv", ts_csv,
        ])
        arr = np.loadtxt(ts_csv, delimiter=",", skiprows=1)
        ts, N_cpp, H_cpp, phi_cpp = arr[:, 1], arr[:, 7], arr[:, 5], arr[:, 27]
        sol = solve_ivp(
            lambda t, y: [y[1], math.exp(6 * y[0]) * pot(y[2])[0], y[3], -math.exp(6 * y[0]) * pot(y[2])[1], y[5], 0.0],
            (0.0, float(ts[-1])), [0.0, bg["H0"], phi0, bg["pd0"], 0.0, bg["cd0"]],
            t_eval=ts, method="DOP853", rtol=1e-13, atol=1e-15,
        )
        dN = float(np.max(np.abs(N_cpp - sol.y[0])))
        dH = float(np.max(np.abs(H_cpp - sol.y[1] / np.exp(3 * sol.y[0]))))
        dphi = float(np.max(np.abs(phi_cpp - sol.y[2])))
        d.update(bench="B1_FLRW_ODE", dt_max=dtm, max_dN_ode=dN, max_dH_ode=dH, max_dphi_ode=dphi)
        rows.append(d)
        print(f"  B1 dt={dtm:.4f}: dN={dN:.2e} dH={dH:.2e} dphi={dphi:.2e} H_norm={d['max_H_adm_norm']:.2e} H0_norm={d['max_H0_norm']:.2e} t_b={d['first_tb']:.4f}", flush=True)

    # Bench 2: Bianchi-I analytical shear bound (both signs of s_shear)
    lam = -0.3
    lam_fac = 1.0 + lam * lam + (1.0 + lam) ** 2
    for sig_r in [0.0, 0.5, 0.9, 0.98, 1.02, 1.2]:
        for sgn in ([1.0] if sig_r == 0.0 else [1.0, -1.0]):
            s_sh = sgn * math.sqrt(2.0 * sig_r * bg["Echi0_abs"] / lam_fac)
            d = run_one(f"b2_sig_{sig_r}_s{int(sgn)}", [
                "--model", "ekpx", "--c", c, "--V0", V0, "--phib", phib, "--D", D, "--fm", fm,
                "--phi0", phi0, "--r0", r0, "--s_shear", f"{s_sh:.14g}", "--lam", lam,
                "--N", 16, "--k1", 0.05, "--c_dyn", 0.0, "--dt_max", 0.05,
                "--t_max", 2500, "--rel_expand_stop", 0.5, "--H_crunch_stop", 500, "--max_steps", 600000,
            ])
            d.update(bench="B2_BianchiI", sig_r_target=sig_r, shear_sgn=int(sgn))
            rows.append(d)
            print(f"  B2 sig2/|Echi|={sig_r:.2f} sgn={int(sgn):+d}: {d['outcome']:15s} stop={d['stop_reason']:18s} t_b={d['first_tb']} Nmin={d['N_min_glob']:.3f} H_norm={d['max_H_adm_norm']:.2e} H0_norm={d['max_H0_norm']:.2e} wall={d['wall_s']}s", flush=True)

    # Bench 3: Xue et al. (2013) arXiv:1308.3044 Eqs. (67), (69), (68)
    for name, f0, f1, f2, f3, rel_s in [
        ("Eq67_smooth", -0.003, 0.001, 0.002, -0.005, 0.8),
        ("Eq69_marginal", -0.010, 0.003, 0.007, -0.015, 1.2),
        ("Eq68_mixed", -0.030, 0.010, 0.018, -0.050, 0.8),
    ]:
        wl_csv = WORK / f"bench3_{name}_wl.csv"
        d = run_one(f"b3_{name}", [
            "--model", "xue", "--c", f"{math.sqrt(3.0):.15g}", "--V0", 0.1,
            "--phi0", 0.0, "--r0", 1000.0, "--k1", 0.01, "--lam", -0.3,
            "--f0", f0, "--f1", f1, "--f2", f2, "--f3", f3,
            "--fixed_K", "--N", 128, "--cfl", 0.35, "--c_dyn", 0.02, "--eps_ko", 0.1,
            "--dt_max", 0.2, "--t_max", 400, "--rel_expand_stop", rel_s, "--H_crunch_stop", 1000,
            "--snapshot_worldline_csv", wl_csv,
        ])
        d.update(bench=f"B3_{name}")
        rows.append(d)
        print(f"  B3 {name:14s}: {d['outcome']:15s} bfrac={d['bounced_frac']:.3f} sig/Ec={d['init_sig_Echi_max']:.3e} b_pk_sig={d['b_pk_sig_max']:.3f} c_pk_sig={d['c_pk_sig_min']} H_norm={d['max_H_adm_norm']:.2e} H0_norm={d['max_H0_norm']:.2e} t_b=[{d['first_tb']:.1f},{d['last_tb']:.1f}]", flush=True)

    write_csv(ROOT / "benchmarks.csv", rows)


def run_batch(jobs, csv_path):
    rows = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
        futs = {ex.submit(run_one, tag, args, save_j): (tag, meta) for tag, args, meta, save_j in jobs}
        for fut in concurrent.futures.as_completed(futs):
            tag, meta = futs[fut]
            d = fut.result()
            d.update(meta)
            rows.append(d)
            print(f"  [{tag:28s}] {d.get('outcome','?'):15s} bfrac={d.get('bounced_frac',-1):.3f} Nekp={d.get('N_ekp_glob',-1):.2f} "
                  f"Om_gp={d.get('init_Omega_gphi',-1):.3f} Om_s={d.get('init_Omega_sig',-1):.3f} "
                  f"sEc_i={d.get('init_sig_Echi_max',-1):.2f} b_s1s={d.get('b_s1_sig_max',-1)} c_s1s={d.get('c_s1_sig_min',-1)} "
                  f"Hn={d.get('max_H_adm_norm',-1):.1e} wall={d.get('wall_s',-1):.1f}s", flush=True)
    rows.sort(key=lambda r: r["tag"])
    write_csv(csv_path, rows)
    return rows


def run_probes():
    print("\n================ PROBES A-E ================", flush=True)
    base_ekp = ["--model", "ekpx", "--c", 4.0, "--V0", 0.1, "--phib", 0.0, "--D", 0.5, "--fm", 0.51,
                "--phi0", 0.8, "--r0", 30.0, "--N", 256, "--cfl", 0.35, "--c_dyn", 0.02, "--eps_ko", 0.1,
                "--dt_max", 0.5, "--t_max", 1200, "--rel_expand_stop", 0.8, "--H_crunch_stop", 500, "--max_steps", 200000]
    bg = ekpx_bg(4.0, math.sqrt(3.0), 0.1, 0.0, 0.5, 0.51, 0.8, 30.0)
    lam = -0.3
    lam_fac = 1.0 + lam * lam + (1.0 + lam) ** 2

    # Probe A: Shear disruption with strong inhomogeneous scalar perturbations (both sgn of s_shear + f1, f0, f3)
    jobs_A = []
    for sig_r in [0.0, 0.25, 0.5, 0.7, 0.85, 0.95, 1.05, 1.2, 1.5]:
        for sgn in ([1.0] if sig_r == 0.0 else [1.0, -1.0]):
            s_sh = sgn * math.sqrt(2.0 * sig_r * bg["Echi0_abs"] / lam_fac)
            wl = WORK / f"pA_sig{sig_r}_s{int(sgn)}_wl.csv" if sig_r in (0.7, 0.95, 1.05) else None
            extra = ["--snapshot_worldline_csv", wl] if wl else []
            jobs_A.append((f"pA_s{sig_r:.2f}_sgn{int(sgn):+d}",
                           base_ekp + ["--k1", 0.0316, "--lam", lam, "--s_shear", f"{s_sh:.12g}",
                                       "--f0", -0.002, "--f1", 0.08, "--f2", 0.001, "--f3", 0.02] + extra,
                           {"probe": "A_shear_inhom", "sig_r_bg": sig_r, "shear_sgn": int(sgn)}, None))
    # Add pure-shear-oscillation (large f1, f3, zero s_shear, phase-shifted to vary momentum constraint!)
    for f1 in [0.15, 0.30, 0.50]:
        jobs_A.append((f"pA_momsh_f1_{f1:.2f}",
                       base_ekp + ["--k1", 0.095, "--lam", lam, "--f0", -0.003, "--f1", f1, "--f2", 0.0, "--f3", 0.0],
                       {"probe": "A_shear_from_mom", "sig_r_bg": 0.0, "shear_sgn": 0}, None))
    run_batch(jobs_A, ROOT / "probe_A_shear.csv")

    # Probe B: Large scalar gradient & curvature smoothing (varying f1 across k1/|H0| ~ 0.3, 1.0, 3.0, 10.0)
    jobs_B = []
    # Note |H0| = 0.03163 => k1 = 0.01 (0.32|H0|), 0.0316 (1.0|H0|), 0.095 (3.0|H0|), 0.316 (10|H0|)
    for k1, f1_list in [
        (0.010, [0.05, 0.15, 0.25, 0.35, 0.50, 0.70]),
        (0.0316, [0.05, 0.15, 0.25, 0.35, 0.50, 0.70, 1.00]),
        (0.095, [0.05, 0.10, 0.20, 0.30, 0.45, 0.60]),
        (0.316, [0.02, 0.05, 0.10, 0.15, 0.25, 0.40]),
    ]:
        for f1 in f1_list:
            wl = WORK / f"pB_k{k1}_f1{f1}_wl.csv" if (k1 == 0.095 and f1 in (0.20, 0.45)) else None
            extra = ["--snapshot_worldline_csv", wl] if wl else []
            jobs_B.append((f"pB_k{k1}_f1_{f1:.2f}",
                           base_ekp + ["--k1", k1, "--lam", lam, "--f1", f1] + extra,
                           {"probe": "B_grad_phi", "k1_over_H0": round(k1 / abs(bg["H0"]), 3)}, None))
    # Also scan scalar kinetic perturbation f0 (at f1 = 0.05 so momentum constraint is nontrivial)
    for f0 in [0.002, 0.005, 0.010, 0.015, 0.020, 0.030, 0.050]:
        jobs_B.append((f"pB_kin_f0_{f0:.3f}",
                       base_ekp + ["--k1", 0.0316, "--lam", lam, "--f0", f0, "--f1", 0.05],
                       {"probe": "B_kin_phi", "k1_over_H0": round(0.0316 / abs(bg["H0"]), 3)}, None))
    run_batch(jobs_B, ROOT / "probe_B_grad_phi.csv")

    # Probe C: Ghost-field velocity (f2) and gradient (f3) perturbations -> mixed/phoenix threshold!
    jobs_C = []
    # Note background cd0 = 0.01439 -> f2/cd0 from 0.1 to 1.5!
    for f2 in [0.002, 0.005, 0.008, 0.011, 0.013, 0.015, 0.018, 0.025]:
        # Pair with modest shear so |E_chi(x)| dips below sigma^2 locally -> classic mixed phoenix!
        s_sh = math.sqrt(2.0 * 0.25 * bg["Echi0_abs"] / lam_fac)
        wl = WORK / f"pC_f2_{f2:.3f}_wl.csv" if f2 in (0.005, 0.011, 0.015) else None
        extra = ["--snapshot_worldline_csv", wl] if wl else []
        jobs_C.append((f"pC_f2_{f2:.3f}_s025",
                       base_ekp + ["--k1", 0.0316, "--lam", lam, "--s_shear", f"{s_sh:.12g}", "--f2", f2] + extra,
                       {"probe": "C_ghost_vel_s025", "f2_over_cd0": round(f2 / bg["cd0"], 3), "sig_r_bg": 0.25}, None))
    # Pure ghost gradient f3 (zero s_shear, momentum constraint sources shear via Q_chi * d_x chi!)
    for k1, f3_list in [(0.0316, [0.02, 0.05, 0.10, 0.20, 0.40, 0.80]), (0.095, [0.02, 0.05, 0.10, 0.20, 0.35])]:
        for f3 in f3_list:
            jobs_C.append((f"pC_k{k1}_f3_{f3:.2f}",
                           base_ekp + ["--k1", k1, "--lam", lam, "--f3", f3],
                           {"probe": "C_ghost_grad", "k1_over_H0": round(k1 / abs(bg["H0"]), 3)}, None))
    # Flagship mixed phoenix with strong ekpyrotic phi gradient + ghost velocity modulation + shear
    s_sh_mix = math.sqrt(2.0 * 0.45 * bg["Echi0_abs"] / lam_fac)
    jobs_C.append(("pC_flagship_phoenix",
                   base_ekp + ["--k1", 0.0316, "--lam", lam, "--s_shear", f"{s_sh_mix:.12g}",
                               "--f0", -0.002, "--f1", 0.12, "--f2", 0.008, "--f3", 0.03,
                               "--snapshot_worldline_csv", WORK / "flagship_phoenix_wl.csv",
                               "--profile_csv", WORK / "flagship_phoenix_end.csv",
                               "--ts_csv", WORK / "flagship_phoenix_ts.csv"],
                   {"probe": "C_flagship_phoenix", "sig_r_bg": 0.45}, None))
    run_batch(jobs_C, ROOT / "probe_C_ghost.csv")

    # Probe D: Ekpyrotic duration N_ekp sweep vs Xue et al. (2013) N_ekp=0 control
    # Match initial k1/|H0| = 3.0 and matched initial gradient fraction Omega_grad,phi,0!
    jobs_D = []
    # 1) Xue et al. (N_ekp=0) with r0=30 (same bounce depth scale!)
    bx = xue_bg(0.1, math.sqrt(3.0), 0.0, 30.0)
    k1_x = 3.0 * abs(bx["H0"])
    for om_target in [0.01, 0.05, 0.15, 0.30, 0.50]:
        # grad_phi = 0.5 * (k1 * f1)^2 / 2 (rms) ~ 0.25 * k1^2 * f1^2 = om * rhop0
        # use peak grad_phi = 0.5 * k1^2 * f1^2 = om * rhop0 => f1 = sqrt(2*om*rhop0)/k1
        f1 = math.sqrt(2.0 * om_target * bx["rhop0"]) / k1_x
        jobs_D.append((f"pD_xue_om{om_target:.2f}",
                       ["--model", "xue", "--c", f"{math.sqrt(3.0):.15g}", "--V0", 0.1,
                        "--phi0", 0.0, "--r0", 30.0, "--k1", f"{k1_x:.6f}", "--lam", lam, "--f1", f"{f1:.6f}",
                        "--N", 256, "--cfl", 0.35, "--c_dyn", 0.02, "--eps_ko", 0.1,
                        "--dt_max", 0.5, "--t_max", 500, "--rel_expand_stop", 0.6, "--H_crunch_stop", 500],
                       {"probe": "D_Nekp_cmp", "label": "xue_Nekp0", "om_target": om_target}, None))
    # 2) EkpX with phi0 = 0.6, 0.8, 1.0, 1.2 (increasing N_ekp!)
    for p0, r0_p in [(0.6, 30.0), (0.8, 30.0), (1.0, 30.0), (1.2, 20.0)]:
        bp = ekpx_bg(4.0, math.sqrt(3.0), 0.1, 0.0, 0.5, 0.51, p0, r0_p)
        k1_p = 3.0 * abs(bp["H0"])
        for om_target in [0.01, 0.05, 0.15, 0.30, 0.50]:
            f1 = math.sqrt(2.0 * om_target * bp["rhop0"]) / k1_p
            jobs_D.append((f"pD_phi{p0:.1f}_om{om_target:.2f}",
                           ["--model", "ekpx", "--c", 4.0, "--V0", 0.1, "--phib", 0.0, "--D", 0.5, "--fm", 0.51,
                            "--phi0", p0, "--r0", r0_p, "--k1", f"{k1_p:.6f}", "--lam", lam, "--f1", f"{f1:.6f}",
                            "--N", 256, "--cfl", 0.35, "--c_dyn", 0.02, "--eps_ko", 0.1,
                            "--dt_max", 0.5, "--t_max", 1200, "--rel_expand_stop", 0.6, "--H_crunch_stop", 500],
                           {"probe": "D_Nekp_cmp", "label": f"ekpx_phi{p0:.1f}", "om_target": om_target}, None))
    run_batch(jobs_D, ROOT / "probe_D_nekp.csv")

    # Probe E: Alternative post-ekpyrotic exit cm = 1.0 (w_post = -2/3, fm = 1.0, r0 = 100)
    jobs_E = []
    be = ekpx_bg(4.0, 1.0, 0.1, 0.0, 0.5, 1.0, 0.8, 100.0)
    for sig_r in [0.0, 0.5, 0.85, 0.95, 1.05, 1.2]:
        s_sh = math.sqrt(2.0 * sig_r * be["Echi0_abs"] / lam_fac)
        jobs_E.append((f"pE_cm1_sig{sig_r:.2f}",
                       ["--model", "ekpx", "--c", 4.0, "--cm", 1.0, "--V0", 0.1, "--phib", 0.0, "--D", 0.5, "--fm", 1.0,
                        "--phi0", 0.8, "--r0", 100.0, "--k1", 0.0316, "--lam", lam, "--s_shear", f"{s_sh:.12g}",
                        "--f1", 0.08, "--f2", 0.001, "--f3", 0.02,
                        "--N", 256, "--cfl", 0.35, "--c_dyn", 0.02, "--eps_ko", 0.1,
                        "--dt_max", 0.5, "--t_max", 1500, "--rel_expand_stop", 0.6, "--H_crunch_stop", 500],
                       {"probe": "E_alt_cm1", "sig_r_bg": sig_r}, None))
    for f1 in [0.15, 0.30, 0.50]:
        jobs_E.append((f"pE_cm1_f1_{f1:.2f}",
                       ["--model", "ekpx", "--c", 4.0, "--cm", 1.0, "--V0", 0.1, "--phib", 0.0, "--D", 0.5, "--fm", 1.0,
                        "--phi0", 0.8, "--r0", 100.0, "--k1", 0.095, "--lam", lam, "--f1", f1,
                        "--N", 256, "--cfl", 0.35, "--c_dyn", 0.02, "--eps_ko", 0.1,
                        "--dt_max", 0.5, "--t_max", 1500, "--rel_expand_stop", 0.6, "--H_crunch_stop", 500],
                       {"probe": "E_alt_cm1_grad", "sig_r_bg": 0.0}, None))
    run_batch(jobs_E, ROOT / "probe_E_alt.csv")


def run_convergence():
    print("\n================ CONVERGENCE ================", flush=True)
    bg = ekpx_bg(4.0, math.sqrt(3.0), 0.1, 0.0, 0.5, 0.51, 0.8, 30.0)
    lam = -0.3
    lam_fac = 1.0 + lam * lam + (1.0 + lam) ** 2
    s_sh_mix = math.sqrt(2.0 * 0.45 * bg["Echi0_abs"] / lam_fac)
    s_sh_glob = math.sqrt(2.0 * 0.30 * bg["Echi0_abs"] / lam_fac)

    base = ["--model", "ekpx", "--c", 4.0, "--V0", 0.1, "--phib", 0.0, "--D", 0.5, "--fm", 0.51,
            "--phi0", 0.8, "--r0", 30.0, "--k1", 0.0316, "--lam", lam,
            "--dt_max", 0.5, "--t_max", 1200, "--rel_expand_stop", 0.6, "--H_crunch_stop", 500, "--max_steps", 200000]

    jobs = []
    # 1) 4-resolution convergence: global bounce (N=128, 256, 512, 1024)
    for N in [128, 256, 512, 1024]:
        jobs.append((f"conv_glob_N{N}",
                     base + ["--s_shear", f"{s_sh_glob:.12g}", "--f0", -0.002, "--f1", 0.12, "--f2", 0.001, "--f3", 0.03,
                             "--N", N, "--cfl", 0.35, "--c_dyn", 0.02, "--eps_ko", 0.1],
                     {"suite": "res_global", "N_res": N, "c_dyn": 0.02, "eps_ko": 0.1, "n_per": 1}, None))
    # 2) 4-resolution convergence: mixed/phoenix (N=128, 256, 512, 1024)
    for N in [128, 256, 512, 1024]:
        jobs.append((f"conv_mix_N{N}",
                     base + ["--s_shear", f"{s_sh_mix:.12g}", "--f0", -0.002, "--f1", 0.12, "--f2", 0.008, "--f3", 0.03,
                             "--N", N, "--cfl", 0.35, "--c_dyn", 0.02, "--eps_ko", 0.1],
                     {"suite": "res_mixed", "N_res": N, "c_dyn": 0.02, "eps_ko": 0.1, "n_per": 1}, None))
    # 3) Time-step / CFL halving on N=256 global bounce
    for cdyn, cfl in [(0.04, 0.4), (0.02, 0.35), (0.01, 0.2), (0.005, 0.1)]:
        jobs.append((f"conv_dt_{cdyn}",
                     base + ["--s_shear", f"{s_sh_glob:.12g}", "--f0", -0.002, "--f1", 0.12, "--f2", 0.001, "--f3", 0.03,
                             "--N", 256, "--cfl", cfl, "--c_dyn", cdyn, "--eps_ko", 0.1],
                     {"suite": "dt_halving", "N_res": 256, "c_dyn": cdyn, "cfl": cfl, "eps_ko": 0.1, "n_per": 1}, None))
    # 4) KO dissipation sensitivity on N=256 mixed
    for ko in [0.05, 0.1, 0.2]:
        jobs.append((f"conv_ko_{ko}",
                     base + ["--s_shear", f"{s_sh_mix:.12g}", "--f0", -0.002, "--f1", 0.12, "--f2", 0.008, "--f3", 0.03,
                             "--N", 256, "--cfl", 0.35, "--c_dyn", 0.02, "--eps_ko", ko],
                     {"suite": "ko_sens", "N_res": 256, "c_dyn": 0.02, "eps_ko": ko, "n_per": 1}, None))
    # 5) Domain-size check (n_periods=1 vs 2 at identical dx)
    for nper, N in [(1, 256), (2, 512)]:
        jobs.append((f"conv_dom_p{nper}",
                     base + ["--s_shear", f"{s_sh_mix:.12g}", "--f0", -0.002, "--f1", 0.12, "--f2", 0.008, "--f3", 0.03,
                             "--N", N, "--n_periods", nper, "--cfl", 0.35, "--c_dyn", 0.02, "--eps_ko", 0.1],
                     {"suite": "domain_size", "N_res": N, "c_dyn": 0.02, "eps_ko": 0.1, "n_per": nper}, None))
    # 6) Bisection of critical shear threshold sig_r_bg at N=128, 256, 512, 1024 (in Probe A setup!)
    rows = run_batch(jobs, WORK / "_conv_part1.csv")
    bis_rows = []
    for N in [128, 256, 512, 1024]:
        lo, hi = 0.85, 1.15
        for it in range(10):
            mid = 0.5 * (lo + hi)
            s_sh = math.sqrt(2.0 * mid * bg["Echi0_abs"] / lam_fac)
            d = run_one(f"bis_N{N}_it{it}",
                        base + ["--s_shear", f"{s_sh:.14g}", "--f0", -0.002, "--f1", 0.08, "--f2", 0.001, "--f3", 0.02,
                                "--N", N, "--cfl", 0.35, "--c_dyn", 0.02, "--eps_ko", 0.1])
            if d["outcome"] == "global_bounce":
                lo = mid
            else:
                hi = mid
        print(f"  BIS N={N:4d}: sig_r_bg_crit in [{lo:.6f}, {hi:.6f}] (mid={0.5*(lo+hi):.6f})", flush=True)
        bis_rows.append({"suite": "bisect_crit_shear", "tag": f"bis_N{N}", "N_res": N,
                         "sig_r_lo": lo, "sig_r_hi": hi, "sig_r_mid": 0.5 * (lo + hi)})
    write_csv(ROOT / "convergence.csv", rows + bis_rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--compile", action="store_true")
    ap.add_argument("--stage", default="all", choices=["all", "bench", "probes", "conv"])
    args = ap.parse_args()
    if args.compile or not BIN.exists():
        compile_bin()
    if args.stage in ("all", "bench"):
        run_benchmarks()
    if args.stage in ("all", "probes"):
        run_probes()
    if args.stage in ("all", "conv"):
        run_convergence()


if __name__ == "__main__":
    main()

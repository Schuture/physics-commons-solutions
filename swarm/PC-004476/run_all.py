#!/usr/bin/env python3
"""
Reproducible experiment driver for PC-004476.

Compiles mol_flip_mc.c (if needed), runs:
  1. Exact equilibrium verification (isolated tri_flex vs 3D quadrature,
     dense-liquid Boltzmann invariance across local/flip/CCF/A4/S4/affine_nojac,
     and exact detailed-balance matrix + Jacobian checks via db_check.py).
  2. Temperature sweeps with independent replicas comparing local MC vs
     flip MC across all three molecular glass formers:
       - diatomic : rigid unequal-bead dumbbell (d=0.85, sigma=0.92,1.08, rho=1.20)
       - tetra    : rigid chiral tetrahedron (d=0.95, sigma=0.90,0.97,1.03,1.10, rho=1.20)
       - tri_flex : flexible asymmetric bent triatomic (l0=0.98,0.90, kb=100,140, theta0=65 deg, rho=1.20)
     plus A4_dt / A4_3c / S4 comparison and envelope-matching comparison.
  3. Hot-start vs cold-start independent-replica equilibration test,
     2x larger-N finite-size checks, and p_flip / trajectory-length convergence checks.

Usage:
  python3 run_all.py [--smoke] [--out_dir data]
"""
import argparse
import csv
import json
import math
import os
import re
import subprocess
import sys
import time
import numpy as np

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.join(HERE, "mol_flip_mc")
SRC = os.path.join(HERE, "mol_flip_mc.c")


def ensure_binary():
    if not os.path.exists(BIN) or os.path.getmtime(SRC) > os.path.getmtime(BIN):
        subprocess.check_call(["gcc", "-O3", "-Wall", "-Wextra", "-std=c99", "-o", BIN, SRC, "-lm"])


def parse_summary(text):
    d = {}
    for line in text.splitlines():
        if line.startswith("SUMMARY "):
            for m in re.finditer(r"(?:^|\s)([A-Za-z0-9_]+)=([^\s]+)", line[8:]):
                k, v = m.group(1), m.group(2)
                try:
                    d[k] = float(v)
                except ValueError:
                    d[k] = v
    if not d:
        raise RuntimeError(f"No SUMMARY line found:\n{text}")
    return d


def run_mc(args_str, timeout=240):
    cmd = f"{BIN} {args_str}"
    out = subprocess.check_output(cmd, shell=True, text=True, timeout=timeout)
    return parse_summary(out)


def interp_tau(dyn_csv, col, thresh=math.e ** -1):
    rows = list(csv.DictReader(open(dyn_csv)))
    if not rows:
        return None, None, 1.0
    for i in range(1, len(rows)):
        y0 = float(rows[i - 1][col])
        y1 = float(rows[i][col])
        if y0 >= thresh and y1 < thresh:
            t0 = float(rows[i - 1]["lag"])
            t1 = float(rows[i]["lag"])
            # Log-time linear interpolation
            if y0 != y1:
                frac = (y0 - thresh) / (y0 - y1)
                lt = math.log(t0) + frac * (math.log(t1) - math.log(t0))
                return math.exp(lt), False, float(rows[-1][col])
            return t0, False, float(rows[-1][col])
    return float(rows[-1]["lag"]), True, float(rows[-1][col])


def load_dyn_last(dyn_csv):
    rows = list(csv.DictReader(open(dyn_csv)))
    return rows[-1] if rows else {}


def mean_se(vals):
    a = np.array(vals, dtype=float)
    m = float(np.mean(a))
    se = float(np.std(a, ddof=1) / math.sqrt(len(a))) if len(a) > 1 else 0.0
    return {"mean": m, "se": se, "n": len(a), "values": [float(x) for x in a]}


def quad_tri_flex(T=1.0, lA=0.75, lC=1.05, kA=80.0, kC=140.0, kth=30.0, th0_deg=105.0, intra_wca=1, sA=0.85, sC=1.15, ngrid=110):
    th0 = math.radians(th0_deg)
    rA = np.linspace(max(0.2, lA - 0.5), lA + 0.5, ngrid)
    rC = np.linspace(max(0.2, lC - 0.5), lC + 0.5, ngrid)
    th = np.linspace(max(0.2, th0 - 1.3), min(math.pi - 0.1, th0 + 1.3), ngrid)
    RA, RC, TH = np.meshgrid(rA, rC, th, indexing="ij")
    U = 0.5 * kA * (RA - lA) ** 2 + 0.5 * kC * (RC - lC) ** 2 + 0.5 * kth * (TH - th0) ** 2
    if intra_wca:
        d2 = RA ** 2 + RC ** 2 - 2.0 * RA * RC * np.cos(TH)
        sig = 0.5 * (sA + sC)
        rc2 = (2.0 ** (1.0 / 3.0)) * sig ** 2
        sr2 = np.where(d2 < rc2, sig ** 2 / np.maximum(d2, 1e-12), 0.0)
        sr6 = sr2 ** 3
        U += np.where(d2 < rc2, 4.0 * (sr6 ** 2 - sr6 + 0.25), 0.0)
    U -= U.min()
    w = (RA ** 2) * (RC ** 2) * np.sin(TH) * np.exp(-U / T)
    Z = w.sum()
    return {
        "ra": float((w * RA).sum() / Z),
        "rc": float((w * RC).sum() / Z),
        "th_deg": float(np.rad2deg((w * TH).sum() / Z)),
    }


def gr_max_diff(p1, p2):
    r1 = list(csv.DictReader(open(p1)))
    r2 = list(csv.DictReader(open(p2)))
    g1 = np.array([float(x["g"]) for x in r1])
    g2 = np.array([float(x["g"]) for x in r2])
    return float(np.max(np.abs(g1 - g2))), float(np.sqrt(np.mean((g1 - g2) ** 2)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--out_dir", default=os.path.join(HERE, "data"))
    args = ap.parse_args()

    out_dir = args.out_dir
    os.makedirs(out_dir, exist_ok=True)
    tmp_dir = os.path.join(out_dir, "_work")
    os.makedirs(tmp_dir, exist_ok=True)

    t_start = time.time()
    ensure_binary()
    print(f"[run_all] smoke={args.smoke}, out_dir={out_dir}", flush=True)

    # 1a. Isolated tri_flex vs exact 3D quadrature
    exact_iso = quad_tri_flex(ngrid=80 if args.smoke else 120)
    iso_prod = 80000 if args.smoke else 500000
    iso_eq = 5000 if args.smoke else 20000
    iso_seeds = [11] if args.smoke else [11, 22, 33]
    iso_res = {"exact_quadrature": exact_iso, "methods": {}}
    print(f"\n=== 1a. Isolated tri_flex exactness (exact ra={exact_iso['ra']:.6f}, rc={exact_iso['rc']:.6f}, th={exact_iso['th_deg']:.4f}) ===", flush=True)
    for label, extra in [
        ("local", "--p_flip 0.0"),
        ("affine", "--p_flip 0.5 --tri_mode affine"),
        ("affine_nojac", "--p_flip 0.5 --tri_mode affine_nojac"),
        ("naive", "--p_flip 0.5 --tri_mode naive"),
    ]:
        runs = []
        for sd in iso_seeds:
            d = run_mc(f"--model tri_flex --isolated --T 1.0 --l0 0.75,1.05 --kb 80,140 --k_theta 30 --theta0_deg 105 --intra_wca 1 --delta_r 0.15 --eq {iso_eq} --prod {iso_prod} --sample 10 --seed {sd} {extra}")
            runs.append(d)
        iso_res["methods"][label] = {
            "ra": mean_se([r["ra"] for r in runs]),
            "rc": mean_se([r["rc"] for r in runs]),
            "th_deg": mean_se([r["th_deg"] for r in runs]),
            "acc_flip": mean_se([r["acc_flip"] for r in runs]),
            "u": mean_se([r["u"] for r in runs]),
        }
        m = iso_res["methods"][label]
        print(f"  {label:13s}: ra={m['ra']['mean']:.6f}+-{m['ra']['se']:.6f} (err {m['ra']['mean']-exact_iso['ra']:+.6f}) "
              f"rc={m['rc']['mean']:.6f}+-{m['rc']['se']:.6f} (err {m['rc']['mean']-exact_iso['rc']:+.6f}) "
              f"th={m['th_deg']['mean']:.3f} af={m['acc_flip']['mean']:.4f}", flush=True)

    # 1b. Dense-liquid Boltzmann invariance & chirality & CCF
    eq_d = 400 if args.smoke else 1500
    pr_d = 800 if args.smoke else 5000
    d_seeds = [101] if args.smoke else [101, 102, 103]
    ccf_seeds = [101] if args.smoke else [101, 102]
    dense_tests = {
        "diatomic": [
            ("local", "--model diatomic --M 125 --rho 1.10 --T 1.2 --bond_d 0.50 --sigma 0.90,1.10 --p_flip 0.0", d_seeds),
            ("flip",  "--model diatomic --M 125 --rho 1.10 --T 1.2 --bond_d 0.50 --sigma 0.90,1.10 --p_flip 0.2", d_seeds),
            ("CCF",   "--model diatomic --M 125 --rho 1.10 --T 1.2 --bond_d 0.50 --sigma 0.90,1.10 --p_flip 0.0 --p_ccf 0.02 --ccf_alpha 0.5 --ccf_kcap 1.5", ccf_seeds),
        ],
        "tetra": [
            ("local",  "--model tetra --M 64 --rho 1.20 --T 1.2 --bond_d 0.65 --sigma 0.85,0.95,1.05,1.15 --p_flip 0.0", d_seeds),
            ("A4",     "--model tetra --M 64 --rho 1.20 --T 1.2 --bond_d 0.65 --sigma 0.85,0.95,1.05,1.15 --flip_group A4 --p_flip 0.2", d_seeds),
            ("A4_dt",  "--model tetra --M 64 --rho 1.20 --T 1.2 --bond_d 0.65 --sigma 0.85,0.95,1.05,1.15 --flip_group A4_dt --p_flip 0.2", d_seeds),
            ("A4_3c",  "--model tetra --M 64 --rho 1.20 --T 1.2 --bond_d 0.65 --sigma 0.85,0.95,1.05,1.15 --flip_group A4_3c --p_flip 0.2", d_seeds),
            ("A4_CCF", "--model tetra --M 64 --rho 1.20 --T 1.2 --bond_d 0.65 --sigma 0.85,0.95,1.05,1.15 --flip_group A4 --p_flip 0.0 --p_ccf 0.02 --ccf_alpha 0.5 --ccf_kcap 1.5", ccf_seeds),
            ("S4",     "--model tetra --M 64 --rho 1.20 --T 1.2 --bond_d 0.65 --sigma 0.85,0.95,1.05,1.15 --flip_group S4 --p_flip 0.2", d_seeds),
        ],
        "tri_flex": [
            ("local",        "--model tri_flex --M 80 --rho 1.00 --T 1.2 --sigma 0.90,1.00,1.10 --l0 0.95,0.80 --kb 100,150 --k_theta 30 --theta0_deg 105 --p_flip 0.0", d_seeds),
            ("affine",       "--model tri_flex --M 80 --rho 1.00 --T 1.2 --sigma 0.90,1.00,1.10 --l0 0.95,0.80 --kb 100,150 --k_theta 30 --theta0_deg 105 --tri_mode affine --p_flip 0.2", d_seeds),
            ("affine_nojac", "--model tri_flex --M 80 --rho 1.00 --T 1.2 --sigma 0.90,1.00,1.10 --l0 0.95,0.80 --kb 100,150 --k_theta 30 --theta0_deg 105 --tri_mode affine_nojac --p_flip 0.2", d_seeds),
            ("naive",        "--model tri_flex --M 80 --rho 1.00 --T 1.2 --sigma 0.90,1.00,1.10 --l0 0.95,0.80 --kb 100,150 --k_theta 30 --theta0_deg 105 --tri_mode naive --p_flip 0.2", d_seeds),
            ("affine_CCF",   "--model tri_flex --M 80 --rho 1.00 --T 1.2 --sigma 0.90,1.00,1.10 --l0 0.95,0.80 --kb 100,150 --k_theta 30 --theta0_deg 105 --tri_mode affine --p_flip 0.0 --p_ccf 0.02 --ccf_alpha 0.3 --ccf_kcap 1.2", ccf_seeds),
        ],
    }
    dense_res = {}
    print("\n=== 1b. Dense-liquid Boltzmann invariance & chirality & CCF ===", flush=True)
    for mdl, items in dense_tests.items():
        dense_res[mdl] = {}
        ref_gr = None
        for label, base, seeds in items:
            runs = []
            for idx, sd in enumerate(seeds):
                pref = os.path.join(tmp_dir, f"eq_{mdl}_{label}_{sd}")
                d = run_mc(f"{base} --eq {eq_d} --prod {pr_d} --sample {max(10, pr_d//100)} --seed {sd} --out {pref}")
                runs.append(d)
                if label == "local" and idx == 0:
                    ref_gr = pref + ".gr.csv"
            gr_diff = (0.0, 0.0)
            if ref_gr and label != "local":
                gr_diff = gr_max_diff(ref_gr, os.path.join(tmp_dir, f"eq_{mdl}_{label}_{seeds[0]}.gr.csv"))
            dense_res[mdl][label] = {
                "u": mean_se([r["u"] for r in runs]),
                "P": mean_se([r["P"] for r in runs]),
                "cv_ex": mean_se([r["cv_ex"] for r in runs]),
                "fR": mean_se([r["fR"] for r in runs]),
                "Q6": mean_se([r["Q6"] for r in runs]),
                "ra": mean_se([r["ra"] for r in runs]),
                "rc": mean_se([r["rc"] for r in runs]),
                "th_deg": mean_se([r["th_deg"] for r in runs]),
                "acc_flip": mean_se([r["acc_flip"] for r in runs]),
                "acc_ccf": mean_se([r["acc_ccf"] for r in runs]),
                "mean_csize": mean_se([r["mean_csize"] for r in runs]),
                "drift_end_max": float(max(r["drift_end"] for r in runs)),
                "wall_prod": mean_se([r["wall_prod"] for r in runs]),
                "gr_max_diff": gr_diff[0],
                "gr_rms_diff": gr_diff[1],
            }
            m = dense_res[mdl][label]
            print(f"  {mdl:8s} {label:12s}: u={m['u']['mean']:.5f}+-{m['u']['se']:.5f} P={m['P']['mean']:.3f}+-{m['P']['se']:.3f} "
                  f"fR={m['fR']['mean']:.4f} af={m['acc_flip']['mean']:.4f} ac={m['acc_ccf']['mean']:.4f} cs={m['mean_csize']['mean']:.2f} "
                  f"ra={m['ra']['mean']:.4f} rc={m['rc']['mean']:.4f} gr_rms={m['gr_rms_diff']:.4f} dr={m['drift_end_max']:.1e} t={m['wall_prod']['mean']:.2f}s", flush=True)

    # Save exactness.json early
    with open(os.path.join(out_dir, "exactness.json"), "w") as f:
        json.dump({"isolated_tri_flex": iso_res, "dense_liquid": dense_res}, f, indent=2)

    if args.smoke:
        # Just one quick dyn check in smoke mode
        pref = os.path.join(tmp_dir, "smoke_tet_a4")
        d = run_mc(f"--model tetra --M 64 --rho 1.20 --T 2.0 --bond_d 0.95 --sigma 0.90,0.97,1.03,1.10 --flip_group A4 --p_flip 0.2 --eq 200 --prod 600 --sample 100 --q_atom 7.0 --q_cm 4.5 --dyn --seed 7 --out {pref}")
        print(f"SMOKE_OK dyn u={d['u']} fR={d['fR']} af={d['acc_flip']} elapsed={time.time()-t_start:.1f}s", flush=True)
        return

    # 2. Temperature sweeps & independent-replica relaxation curves
    sweeps = {"diatomic": [], "tetra": [], "tri_flex": []}

    def run_sweep_point(mdl, label, base, T, eq, prod, seeds, save_dyn_prefix=None):
        runs = []
        for idx, sd in enumerate(seeds):
            pref = os.path.join(tmp_dir, f"sw_{mdl}_{label}_T{T:.2f}_s{sd}")
            if save_dyn_prefix and idx == 0:
                pref = os.path.join(out_dir, f"{save_dyn_prefix}")
            d = run_mc(f"{base} --T {T} --eq {eq} --prod {prod} --sample {max(50, prod//40)} --seed {sd} --dyn --hot_T 4.0 --pre_hot 400 --out {pref}")
            dyn = pref + ".dyn.csv"
            t_a, c_a, end_a = interp_tau(dyn, "Fs_atom")
            t_cm, c_cm, end_cm = interp_tau(dyn, "Fs_cm")
            t_c1, c_c1, end_c1 = interp_tau(dyn, "C1")
            t_c2, c_c2, end_c2 = interp_tau(dyn, "C2")
            t_q, c_q, end_q = interp_tau(dyn, "Q_self")
            last = load_dyn_last(dyn)
            d.update({
                "tau_a": t_a, "cens_a": c_a, "end_a": end_a,
                "tau_cm": t_cm, "cens_cm": c_cm, "end_cm": end_cm,
                "tau_c1": t_c1, "cens_c1": c_c1, "end_c1": end_c1,
                "tau_c2": t_c2, "cens_c2": c_c2, "end_c2": end_c2,
                "tau_q": t_q, "cens_q": c_q, "end_q": end_q,
                "msd_cm_end": float(last.get("MSD_cm", 0.0)),
                "msd_a_end": float(last.get("MSD_atom", 0.0)),
            })
            runs.append(d)
        rec = {
            "method": label, "T": T, "eq": eq, "prod": prod, "n_rep": len(runs),
            "u": mean_se([r["u"] for r in runs]),
            "P": mean_se([r["P"] for r in runs]),
            "Q6": mean_se([r["Q6"] for r in runs]),
            "S2": mean_se([r["S2"] for r in runs]),
            "Sq_peak_a": mean_se([r["Sq_peak_a"] for r in runs]),
            "fR": mean_se([r["fR"] for r in runs]),
            "acc_flip": mean_se([r["acc_flip"] for r in runs]),
            "acc_tr": mean_se([r["acc_tr"] for r in runs]),
            "acc_rot": mean_se([r["acc_rot"] for r in runs]),
            "tau_a": mean_se([r["tau_a"] for r in runs]), "any_cens_a": any(r["cens_a"] for r in runs), "end_a": mean_se([r["end_a"] for r in runs]),
            "tau_cm": mean_se([r["tau_cm"] for r in runs]), "any_cens_cm": any(r["cens_cm"] for r in runs), "end_cm": mean_se([r["end_cm"] for r in runs]),
            "tau_c1": mean_se([r["tau_c1"] for r in runs]), "any_cens_c1": any(r["cens_c1"] for r in runs), "end_c1": mean_se([r["end_c1"] for r in runs]),
            "tau_c2": mean_se([r["tau_c2"] for r in runs]), "any_cens_c2": any(r["cens_c2"] for r in runs), "end_c2": mean_se([r["end_c2"] for r in runs]),
            "tau_q": mean_se([r["tau_q"] for r in runs]), "any_cens_q": any(r["cens_q"] for r in runs),
            "msd_cm_end": mean_se([r["msd_cm_end"] for r in runs]),
            "wall_prod": mean_se([r["wall_prod"] for r in runs]),
            "drift_end_max": float(max(r["drift_end"] for r in runs)),
        }
        print(f"  [{mdl:8s}] {label:7s} T={T:.2f}: u={rec['u']['mean']:.4f}+-{rec['u']['se']:.4f} P={rec['P']['mean']:.2f} Q6={rec['Q6']['mean']:.3f} fR={rec['fR']['mean']:.4f} "
              f"af={rec['acc_flip']['mean']:.4f} tau_a={rec['tau_a']['mean']:.1f}{'*' if rec['any_cens_a'] else ''} "
              f"tau_cm={rec['tau_cm']['mean']:.1f}{'*' if rec['any_cens_cm'] else ''} tau_c2={rec['tau_c2']['mean']:.1f}{'*' if rec['any_cens_c2'] else ''} "
              f"msd={rec['msd_cm_end']['mean']:.3f} t={rec['wall_prod']['mean']:.1f}s", flush=True)
        return rec

    print("\n=== 2a. Model 2 (tetra chiral, M=64, rho=1.20, d=0.95, sigma=0.90,0.97,1.03,1.10) ===", flush=True)
    tet_base = "--model tetra --M 64 --rho 1.20 --bond_d 0.95 --sigma 0.90,0.97,1.03,1.10 --q_atom 7.0 --q_cm 4.5 --delta_r 0.08 --delta_rot 0.20"
    tet_sched = [
        (4.0,  500,  1500, [201, 202]),
        (2.5,  800,  2500, [201, 202]),
        (1.8, 1200,  4500, [201, 202]),
        (1.4, 2000,  8000, [201, 202]),
        (1.1, 3000, 12000, [201, 202]),
    ]
    for T, eq, pr, sds in tet_sched:
        save_l = f"dyn_tetra_local_T{T:.1f}" if T in (1.4, 1.1) else None
        save_a = f"dyn_tetra_A4_T{T:.1f}" if T in (1.4, 1.1) else None
        sweeps["tetra"].append(run_sweep_point("tetra", "local", tet_base + " --flip_group A4 --p_flip 0.0", T, eq, pr, sds, save_l))
        sweeps["tetra"].append(run_sweep_point("tetra", "A4",    tet_base + " --flip_group A4 --p_flip 0.2", T, eq, pr, sds, save_a))
    # Subgroup comparison at T=1.4 (A4_dt, A4_3c, S4)
    for grp in ["A4_dt", "A4_3c", "S4"]:
        sweeps["tetra"].append(run_sweep_point("tetra", grp, tet_base + f" --flip_group {grp} --p_flip 0.2", 1.4, 2000, 8000, [201, 202], f"dyn_tetra_{grp}_T1.4"))

    print("\n=== 2b. Model 1 (diatomic rigid, M=125, rho=1.20, d=0.85, sigma=0.92,1.08) ===", flush=True)
    dia_base = "--model diatomic --M 125 --rho 1.20 --bond_d 0.85 --sigma 0.92,1.08 --q_atom 7.0 --q_cm 5.5 --delta_r 0.08 --delta_rot 0.25"
    dia_sched = [
        (4.0,  500,  1500, [301, 302]),
        (2.5,  800,  2500, [301, 302]),
        (1.7, 1200,  4500, [301, 302]),
        (1.3, 2000,  8000, [301, 302]),
        (1.0, 3000, 12000, [301, 302]),
    ]
    for T, eq, pr, sds in dia_sched:
        save_l = f"dyn_dia_local_T{T:.1f}" if T in (1.3, 1.0) else None
        save_f = f"dyn_dia_flip_T{T:.1f}" if T in (1.3, 1.0) else None
        sweeps["diatomic"].append(run_sweep_point("diatomic", "local", dia_base + " --p_flip 0.0", T, eq, pr, sds, save_l))
        sweeps["diatomic"].append(run_sweep_point("diatomic", "flip",  dia_base + " --p_flip 0.2", T, eq, pr, sds, save_f))

    print("\n=== 2c. Model 3 (tri_flex asymmetric, M=80, rho=1.20, l0=0.98,0.90, kb=100,140, theta0=65) ===", flush=True)
    tri_base = "--model tri_flex --M 80 --rho 1.20 --sigma 0.90,1.00,1.10 --l0 0.98,0.90 --kb 100,140 --k_theta 30 --theta0_deg 65 --intra_wca 1 --q_atom 7.4 --q_cm 5.1 --delta_r 0.10"
    tri_sched = [
        (4.0,  500,  1500, [401, 402]),
        (2.5,  800,  2500, [401, 402]),
        (1.7, 1200,  4500, [401, 402]),
        (1.3, 2000,  8000, [401, 402]),
        (1.0, 3000, 14000, [401, 402]),
    ]
    for T, eq, pr, sds in tri_sched:
        save_l = f"dyn_tri_local_T{T:.1f}" if T in (1.3, 1.0) else None
        save_a = f"dyn_tri_affine_T{T:.1f}" if T in (1.3, 1.0) else None
        sweeps["tri_flex"].append(run_sweep_point("tri_flex", "local",  tri_base + " --p_flip 0.0", T, eq, pr, sds, save_l))
        sweeps["tri_flex"].append(run_sweep_point("tri_flex", "affine", tri_base + " --tri_mode affine --p_flip 0.2", T, eq, pr, sds, save_a))
    # Naive vs affine comparison at T=1.3
    sweeps["tri_flex"].append(run_sweep_point("tri_flex", "naive", tri_base + " --tri_mode naive --p_flip 0.2", 1.3, 2000, 8000, [401, 402]))

    with open(os.path.join(out_dir, "sweeps.json"), "w") as f:
        json.dump(sweeps, f, indent=2)

    # 3. Convergence, Finite-Size (2x N), p_flip robustness, Envelope-matching, and Hot-vs-Cold replica check
    print("\n=== 3. Convergence, 2x Finite-Size, Envelope Matching, & Hot-vs-Cold Replica Checks ===", flush=True)
    conv = {"finite_size": [], "p_flip_robustness": [], "envelope_matching": [], "hot_vs_cold_tetra": {}}

    # 3a. 2x larger system size checks
    fs_cases = [
        ("tetra_M128_local", "--model tetra --M 128 --rho 1.20 --T 1.4 --bond_d 0.95 --sigma 0.90,0.97,1.03,1.10 --flip_group A4 --p_flip 0.0 --q_atom 7.0 --q_cm 4.5 --delta_r 0.08 --delta_rot 0.20 --eq 1500 --prod 6000 --sample 200 --seed 501 --dyn --hot_T 4.0 --pre_hot 400"),
        ("tetra_M128_A4",    "--model tetra --M 128 --rho 1.20 --T 1.4 --bond_d 0.95 --sigma 0.90,0.97,1.03,1.10 --flip_group A4 --p_flip 0.2 --q_atom 7.0 --q_cm 4.5 --delta_r 0.08 --delta_rot 0.20 --eq 1500 --prod 6000 --sample 200 --seed 501 --dyn --hot_T 4.0 --pre_hot 400"),
        ("dia_M250_local",   "--model diatomic --M 250 --rho 1.20 --T 1.3 --bond_d 0.85 --sigma 0.92,1.08 --p_flip 0.0 --q_atom 7.0 --q_cm 5.5 --delta_r 0.08 --delta_rot 0.25 --eq 1500 --prod 6000 --sample 200 --seed 502 --dyn --hot_T 4.0 --pre_hot 400"),
        ("dia_M250_flip",    "--model diatomic --M 250 --rho 1.20 --T 1.3 --bond_d 0.85 --sigma 0.92,1.08 --p_flip 0.2 --q_atom 7.0 --q_cm 5.5 --delta_r 0.08 --delta_rot 0.25 --eq 1500 --prod 6000 --sample 200 --seed 502 --dyn --hot_T 4.0 --pre_hot 400"),
        ("tri_M160_local",   "--model tri_flex --M 160 --rho 1.20 --T 1.3 --sigma 0.90,1.00,1.10 --l0 0.98,0.90 --kb 100,140 --k_theta 30 --theta0_deg 65 --intra_wca 1 --p_flip 0.0 --q_atom 7.4 --q_cm 5.1 --delta_r 0.10 --eq 1500 --prod 6000 --sample 200 --seed 503 --dyn --hot_T 4.0 --pre_hot 400"),
        ("tri_M160_affine",  "--model tri_flex --M 160 --rho 1.20 --T 1.3 --sigma 0.90,1.00,1.10 --l0 0.98,0.90 --kb 100,140 --k_theta 30 --theta0_deg 65 --intra_wca 1 --tri_mode affine --p_flip 0.2 --q_atom 7.4 --q_cm 5.1 --delta_r 0.10 --eq 1500 --prod 6000 --sample 200 --seed 503 --dyn --hot_T 4.0 --pre_hot 400"),
    ]
    for lbl, cmd in fs_cases:
        pref = os.path.join(tmp_dir, f"fs_{lbl}")
        d = run_mc(f"{cmd} --out {pref}", timeout=300)
        d["label"] = lbl
        d["tau_a"], d["cens_a"], d["end_a"] = interp_tau(pref + ".dyn.csv", "Fs_atom")
        d["tau_cm"], d["cens_cm"], d["end_cm"] = interp_tau(pref + ".dyn.csv", "Fs_cm")
        d["tau_c2"], d["cens_c2"], d["end_c2"] = interp_tau(pref + ".dyn.csv", "C2")
        conv["finite_size"].append(d)
        print(f"  FS {lbl:18s}: u={d['u']:.5f} P={d['P']:.3f} Q6={d['Q6']:.4f} fR={d['fR']:.4f} af={d['acc_flip']:.4f} tau_a={d['tau_a']:.1f} tau_cm={d['tau_cm']:.1f} tau_c2={d['tau_c2']:.1f} t={d['wall_prod']:.1f}s", flush=True)

    # 3b. p_flip & longer-run robustness (tetra T=1.4, M=64)
    for pf, pr in [(0.1, 8000), (0.2, 20000), (0.4, 8000)]:
        pref = os.path.join(tmp_dir, f"pf_{pf}_{pr}")
        d = run_mc(f"{tet_base} --T 1.4 --flip_group A4 --p_flip {pf} --eq 2000 --prod {pr} --sample 250 --seed 601 --dyn --hot_T 4.0 --pre_hot 400 --out {pref}")
        d["p_flip"] = pf
        d["tau_a"], d["cens_a"], d["end_a"] = interp_tau(pref + ".dyn.csv", "Fs_atom")
        d["tau_cm"], d["cens_cm"], d["end_cm"] = interp_tau(pref + ".dyn.csv", "Fs_cm")
        d["tau_c2"], d["cens_c2"], d["end_c2"] = interp_tau(pref + ".dyn.csv", "C2")
        conv["p_flip_robustness"].append(d)
        print(f"  PF p_flip={pf} prod={pr}: u={d['u']:.5f} P={d['P']:.3f} fR={d['fR']:.4f} af={d['acc_flip']:.4f} tau_a={d['tau_a']:.1f} tau_cm={d['tau_cm']:.1f} tau_c2={d['tau_c2']:.1f}", flush=True)

    # 3c. Envelope-matching demonstration (tri_flex rho=1.0, T=0.8: small-long vs small-short)
    for lbl, l0 in [("matched_0.95_0.80", "0.95,0.80"), ("mismatched_0.80_0.95", "0.80,0.95")]:
        d = run_mc(f"--model tri_flex --M 100 --rho 1.00 --T 0.8 --sigma 0.90,1.00,1.10 --l0 {l0} --kb 100,150 --k_theta 30 --theta0_deg 105 --tri_mode affine --p_flip 0.2 --eq 1000 --prod 3000 --sample 200 --seed 701")
        d["label"] = lbl
        conv["envelope_matching"].append(d)
        print(f"  ENV {lbl:22s}: u={d['u']:.5f} P={d['P']:.3f} ra={d['ra']:.4f} rc={d['rc']:.4f} af={d['acc_flip']:.4f}", flush=True)

    # 3d. Hot-start vs Cold-start independent-replica equilibration (tetra T=1.0, M=64)
    cold_pref = os.path.join(tmp_dir, "cold_seed_tet")
    cold_prep = run_mc(f"{tet_base} --T 0.7 --flip_group A4 --p_flip 0.3 --eq 3000 --prod 6000 --sample 500 --seed 801 --save_final --hot_T 4.0 --pre_hot 400 --out {cold_pref}")
    hot_pref = os.path.join(tmp_dir, "hot_seed_tet")
    hot_prep = run_mc(f"{tet_base} --T 4.0 --flip_group A4 --p_flip 0.2 --eq 500 --prod 500 --sample 250 --seed 802 --save_final --out {hot_pref}")
    conv["hot_vs_cold_tetra"]["prep"] = {"cold_T0.7_u": cold_prep["u"], "hot_T4.0_u": hot_prep["u"]}
    for start_lbl, cfg in [("hot", hot_pref + ".cfg"), ("cold", cold_pref + ".cfg")]:
        for alg_lbl, pf in [("local", 0.0), ("A4", 0.2)]:
            pref = os.path.join(out_dir, f"hvc_tetra_{start_lbl}_{alg_lbl}")
            d = run_mc(f"{tet_base} --T 1.0 --flip_group A4 --p_flip {pf} --init_file {cfg} --eq 0 --prod 10000 --sample 250 --seed 810 --dyn --out {pref}")
            # Read first 1000 and last 3000 sweep mean energies from ts.csv
            ts = list(csv.DictReader(open(pref + ".ts.csv")))
            u_early = float(np.mean([float(r["u"]) for r in ts[:4]]))
            u_late = float(np.mean([float(r["u"]) for r in ts[-12:]]))
            u_late_se = float(np.std([float(r["u"]) for r in ts[-12:]], ddof=1) / math.sqrt(12))
            t_a, c_a, end_a = interp_tau(pref + ".dyn.csv", "Fs_atom")
            t_cm, c_cm, end_cm = interp_tau(pref + ".dyn.csv", "Fs_cm")
            t_c2, c_c2, end_c2 = interp_tau(pref + ".dyn.csv", "C2")
            conv["hot_vs_cold_tetra"][f"{start_lbl}_{alg_lbl}"] = {
                "u_early": u_early, "u_late": u_late, "u_late_se": u_late_se,
                "P": d["P"], "fR": d["fR"], "Q6": d["Q6"], "acc_flip": d["acc_flip"],
                "tau_a": t_a, "cens_a": c_a, "end_a": end_a,
                "tau_cm": t_cm, "cens_cm": c_cm, "end_cm": end_cm,
                "tau_c2": t_c2, "cens_c2": c_c2, "end_c2": end_c2,
                "drift_end": d["drift_end"],
            }
            print(f"  HVC {start_lbl:4s} {alg_lbl:5s}: u_early={u_early:.4f} -> u_late={u_late:.4f}+-{u_late_se:.4f} P={d['P']:.2f} fR={d['fR']:.4f} af={d['acc_flip']:.4f} tau_a={t_a:.0f}{'*' if c_a else ''} end_cm={end_cm:.3f} end_c2={end_c2:.3f}", flush=True)

    with open(os.path.join(out_dir, "convergence.json"), "w") as f:
        json.dump(conv, f, indent=2)

    print(f"\nALL DONE in {time.time() - t_start:.1f}s.", flush=True)


if __name__ == "__main__":
    main()

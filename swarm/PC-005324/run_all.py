#!/usr/bin/env python3
"""
One-command self-contained master reproduction script for PC-005324.

Modes:
  --mode analysis-only (default): Runs fully offline & self-contained inside this
           directory (no chromo installation required) using the packaged compact
           chromo 0.11.0 baselines, all three deformation event banks (Sibyll23d,
           QGSJetII04, EposLHC), 8-decade cascade kernels, and collider tables under
           data/: re-executes analytic_bounds.py (Theorems 1-4), deformations.py
           (Jacobians & Auger Table I consistency scoring), cascade_1d.py --run-solve
           (5-model calibration, grid convergence & propagation), and strict JSON
           aggregation into data/master_results.json (~8 min on 1 core).
  --mode banks-only : Regenerates the three deformation event banks (Sibyll23d s101,
           QGSJetII04 s104, EposLHC s105) using chromo==0.11.0 (~18 min on 1 core)
           and exits without re-running the downstream analysis.
  --mode fast : Regenerates all 5 chromo 0.11.0 models (Sibyll23d/23e/StarMixed, QGSJetII04,
           EposLHC, EposLHCR) at reduced statistics from scratch (~10-12 min on 1 core)
           and runs the complete analysis pipeline.
  --mode full : Regenerates full-statistics chromo 0.11.0 baselines, compact banks,
           8-decade kernels, and collider tests from scratch (~35-40 min on 1 core).
"""
import argparse
import glob
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ENV = os.environ.copy()
ENV["OMP_NUM_THREADS"] = "1"
ENV["OPENBLAS_NUM_THREADS"] = "1"
ENV["MKL_NUM_THREADS"] = "1"


def run_cmd(cmd):
    print(f"\n>>> {' '.join(cmd)}", flush=True)
    subprocess.run(cmd, check=True, env=ENV)


def aggregate_results(work_dir: str, out_dir: str):
    """Aggregate all baseline, analytic, deformation, cascade, and collider summaries."""
    master = {"baselines": {}, "analytic_bounds": {}, "deformations": {}, "cascade_1d": {}, "collider": {}}

    base_files = sorted(glob.glob(os.path.join(work_dir, "baselines", "baseline_*.json")))
    if not base_files:
        raise FileNotFoundError(f"No baseline JSON files found under {os.path.join(work_dir, 'baselines')}")
    for fp in base_files:
        with open(fp) as f:
            d = json.load(f)
        # Harmonize xi_est using exact Cazon et al. PRD 112 (2025) 043016 (2504.08610) Eq. (16)
        # evaluated with each model's inclusive R_EM = <z_EM> / (1 - <a_had>) (avoiding near-zero
        # denominator blow-ups in quasi-elastic TD subclasses), shifted by -17.4 g/cm^2 to 10^18.7 eV.
        r_em_all = d["all"]["z_EM"] / max(1.0 - d["all"]["a_had"], 1e-6)

        def _fix_xi(rec):
            ah, zh, ze = rec["a_had"], rec["z_had"], rec["z_EM"]
            xi_val = float((917.0 - 17.4) + (73.0 - 48.0 * r_em_all) * ah + (5.0 * r_em_all - 40.0) * zh - 37.0 * ze)
            rec["xi_est"] = xi_val
            rec["xi_est_eq16"] = xi_val

        _fix_xi(d["all"])
        for ck in d.get("checkpoints", {}).values():
            _fix_xi(ck)
        for dc in d.get("decomposition", {}).values():
            _fix_xi(dc)
        key = d["model"] + ("" if d.get("pi0_stable", True) else "_pi0dec")
        sig_v = d.get("sigma_inel_pAir_mb", None)
        if sig_v is not None and (not isinstance(sig_v, (int, float)) or sig_v != sig_v):
            d["sigma_inel_pAir_mb"] = None
        master["baselines"][key] = d

    for name, fname in [
        ("analytic_bounds", "analytic_bounds_verification.json"),
        ("deformations", "deformations_summary.json"),
        ("cascade_1d", "cascade_1d_summary.json"),
    ]:
        p = os.path.join(out_dir, fname)
        if not os.path.exists(p):
            raise FileNotFoundError(f"Required summary JSON missing: {p}")
        with open(p) as f:
            master[name] = json.load(f)

    col_files = sorted(glob.glob(os.path.join(work_dir, "collider", "*.json")))
    if not col_files:
        raise FileNotFoundError(f"No collider JSON files found under {os.path.join(work_dir, 'collider')}")
    for fp in col_files:
        base = os.path.splitext(os.path.basename(fp))[0]
        with open(fp) as f:
            master["collider"][base] = json.load(f)

    os.makedirs(out_dir, exist_ok=True)
    out_p = os.path.join(out_dir, "master_results.json")
    with open(out_p, "w") as f:
        json.dump(master, f, indent=2, allow_nan=False)
    print(f"\nAggregated strict JSON master results -> {out_p} ({os.path.getsize(out_p)/1024:.1f} KB)")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["full", "fast", "banks-only", "analysis-only"], default="analysis-only")
    ap.add_argument("--work-dir", default=os.path.join(HERE, "data"))
    ap.add_argument("--out-dir", default=os.path.join(HERE, "data"))
    args = ap.parse_args()

    py = sys.executable

    if args.mode == "banks-only":
        b_dir = os.path.join(args.work_dir, "baselines")
        k_dir = os.path.join(args.work_dir, "banks")
        bank_specs = [
            ("Sibyll23d",  100000, 15000, 101),
            ("QGSJetII04",  10000, 10000, 104),
            ("EposLHC",      2500,  2500, 105),
        ]
        for model, nev, bnev, seed in bank_specs:
            run_cmd([
                py, os.path.join(HERE, "generate_baselines.py"),
                "--model", model, "--nev", str(nev), "--bank-nev", str(bnev),
                "--seed", str(seed), "--out-dir", b_dir, "--bank-dir", k_dir,
            ])
        return

    run_cmd([py, os.path.join(HERE, "analytic_bounds.py"), "--out-dir", args.out_dir])

    if args.mode in ("full", "fast"):
        is_full = args.mode == "full"
        b_dir = os.path.join(args.work_dir, "baselines")
        k_dir = os.path.join(args.work_dir, "banks")

        specs = [
            ("Sibyll23d",          100000 if is_full else 10000, 15000 if is_full else 10000, 101, False),
            ("Sibyll23e",          100000 if is_full else 10000, 0,                           102, False),
            ("Sibyll23eStarMixed",  30000 if is_full else 10000, 0,                           103, False),
            ("Sibyll23d",           10000 if is_full else  5000, 0,                           101, True),
            ("QGSJetII04",          10000 if is_full else  3000, 10000 if is_full else 3000,  104, False),
            ("EposLHC",              2500 if is_full else  1000,  2500 if is_full else 1000,  105, False),
            ("EposLHCR",             2500 if is_full else  1000,  2500 if is_full else 1000,  106, False),
        ]
        for model, nev, bnev, seed, pi0dec in specs:
            cmd = [
                py, os.path.join(HERE, "generate_baselines.py"),
                "--model", model, "--nev", str(nev), "--bank-nev", str(bnev),
                "--seed", str(seed), "--out-dir", b_dir, "--bank-dir", k_dir,
            ]
            if pi0dec:
                cmd.append("--pi0-decayed")
            run_cmd(cmd)

    run_cmd([
        py, os.path.join(HERE, "deformations.py"),
        "--bank-dir", os.path.join(args.work_dir, "banks"),
        "--out-dir", args.out_dir,
    ])

    if args.mode in ("full", "fast"):
        is_full = args.mode == "full"
        c_dir = os.path.join(args.work_dir, "kernels")
        for m, nev_k, sd in [
            ("Sibyll23d",  800 if is_full else 300, 201),
            ("Sibyll23e",  800 if is_full else 300, 202),
            ("QGSJetII04", 300 if is_full else 200, 203),
            ("EposLHC",    400 if is_full else 150, 204),
            ("EposLHCR",   400 if is_full else 150, 205),
        ]:
            run_cmd([
                py, os.path.join(HERE, "cascade_1d.py"),
                "--tabulate-model", m, "--nev", str(nev_k), "--seed", str(sd), "--kernel-dir", c_dir,
            ])

    run_cmd([
        py, os.path.join(HERE, "cascade_1d.py"),
        "--run-solve",
        "--kernel-dir", os.path.join(args.work_dir, "kernels"),
        "--def-json", os.path.join(args.out_dir, "deformations_summary.json"),
        "--out-json", os.path.join(args.out_dir, "cascade_1d_summary.json"),
    ])

    if args.mode in ("full", "fast"):
        is_full = args.mode == "full"
        col_dir = os.path.join(args.work_dir, "collider")
        for m, npp, npo, sd in [
            ("Sibyll23d",  20000 if is_full else 10000, 15000 if is_full else 6000, 301),
            ("Sibyll23e",  20000 if is_full else 10000, 15000 if is_full else 6000, 302),
            ("QGSJetII04",  8000 if is_full else  3000,  5000 if is_full else 2000, 303),
            ("EposLHC",     2000 if is_full else  1000,  2000 if is_full else  800, 304),
            ("EposLHCR",    2000 if is_full else  1000,  2000 if is_full else  800, 305),
        ]:
            run_cmd([
                py, os.path.join(HERE, "collider_tests.py"),
                "--model", m, "--mode", "pp", "--nev", str(npp), "--seed", str(sd),
                "--def-json", os.path.join(args.out_dir, "deformations_summary.json"),
                "--out-dir", col_dir,
            ])
            run_cmd([
                py, os.path.join(HERE, "collider_tests.py"),
                "--model", m, "--mode", "pO", "--nev", str(npo), "--seed", str(sd),
                "--def-json", os.path.join(args.out_dir, "deformations_summary.json"),
                "--out-dir", col_dir,
            ])

    aggregate_results(args.work_dir, args.out_dir)


if __name__ == "__main__":
    main()

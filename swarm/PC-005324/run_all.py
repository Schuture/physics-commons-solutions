#!/usr/bin/env python3
"""
Master reproduction script for PC-005324 (two-step workflow for the full analysis).

Repository packaging:
  To keep repository files compact, data/banks/ packages only bank_EposLHC_s105.npz
  (4.1 MB), alongside data/baselines/ (7 JSONs), data/kernels/ (5 8-decade kernels),
  and data/collider/ (10 JSONs). The two larger deformation event banks
  (bank_Sibyll23d_s101.npz ~24.9 MB, bank_QGSJetII04_s104.npz ~26.4 MB) are omitted
  from the repository and must be generated first in Step 1 with chromo==0.11.0.

Modes:
  --mode banks-only : Required Step 1 (requires chromo==0.11.0). Deterministically
           generates the three deformation event banks (Sibyll23d s101,
           QGSJetII04 s104, EposLHC s105; ~16 min on 1 core) into data/banks/.
           Pass --skip-existing to retain the packaged EposLHC bank and only
           generate the missing Sibyll23d and QGSJetII04 banks (~8 min).
  --mode analysis-only (default): Required Step 2 (runs offline with no chromo
           required once all three event banks are present in data/banks/).
           Verifies bank presence upfront, then re-executes analytic_bounds.py
           (Theorems 1-4), deformations.py (Jacobians & Auger Table I consistency
           scoring), cascade_1d.py --run-solve (5-model calibration, grid
           convergence & propagation using packaged data/kernels/), and strict
           JSON aggregation into data/master_results.json (~8 min on 1 core).
  --mode banks-and-analysis : Convenience single-command mode (requires
           chromo==0.11.0) that executes banks-only followed by analysis-only.
  --mode fast : Regenerates all 5 chromo 0.11.0 models (Sibyll23d/23e/StarMixed,
           QGSJetII04, EposLHC, EposLHCR) at reduced statistics from scratch
           (~35-40 min on 1 core) and runs the complete analysis pipeline.
  --mode full : Regenerates full-statistics chromo 0.11.0 baselines, compact banks,
           8-decade kernels, and collider tests from scratch (~70-80 min on 1 core).

Note: analytic_bounds.py and cascade_1d.py --run-solve (using the packaged kernels
and packaged data/deformations_summary.json) also run standalone offline without chromo.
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


BANK_SPECS = [
    ("Sibyll23d",  100000, 15000, 101, "bank_Sibyll23d_s101.npz"),
    ("QGSJetII04",  10000, 10000, 104, "bank_QGSJetII04_s104.npz"),
    ("EposLHC",      2500,  2500, 105, "bank_EposLHC_s105.npz"),
]


def ensure_banks_present(bank_dir: str):
    """Verify upfront that all three required event banks exist before analysis-only."""
    missing = [fname for *_rest, fname in BANK_SPECS if not os.path.isfile(os.path.join(bank_dir, fname))]
    if missing:
        lines = [
            f"ERROR: Missing required event bank(s) in {bank_dir}:",
            *[f"  - {m}" for m in missing],
            "",
            "Only bank_EposLHC_s105.npz (4.1 MB) is packaged in the repository; the two ~25 MB",
            "Sibyll 2.3d and QGSJetII-04 banks must be generated first using chromo==0.11.0:",
            "  python3 run_all.py --mode banks-only",
            "Then run the downstream offline analysis:",
            "  python3 run_all.py --mode analysis-only",
            "(Or run both steps together with: python3 run_all.py --mode banks-and-analysis)",
        ]
        sys.stderr.write("\n".join(lines) + "\n")
        sys.exit(1)


def run_banks_only(py: str, work_dir: str, skip_existing: bool = False):
    """Generate the three deformation event banks deterministically with chromo==0.11.0."""
    b_dir = os.path.join(work_dir, "baselines")
    k_dir = os.path.join(work_dir, "banks")
    for model, nev, bnev, seed, fname in BANK_SPECS:
        target = os.path.join(k_dir, fname)
        if skip_existing and os.path.isfile(target):
            print(f"\n>>> Skipping existing bank: {target}", flush=True)
            continue
        run_cmd([
            py, os.path.join(HERE, "generate_baselines.py"),
            "--model", model, "--nev", str(nev), "--bank-nev", str(bnev),
            "--seed", str(seed), "--out-dir", b_dir, "--bank-dir", k_dir,
        ])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--mode",
        choices=["full", "fast", "banks-only", "analysis-only", "banks-and-analysis"],
        default="analysis-only",
    )
    ap.add_argument("--work-dir", default=os.path.join(HERE, "data"))
    ap.add_argument("--out-dir", default=os.path.join(HERE, "data"))
    ap.add_argument(
        "--skip-existing",
        action="store_true",
        help="For banks-only / banks-and-analysis, skip banks already present in work-dir/banks.",
    )
    args = ap.parse_args()

    py = sys.executable

    if args.mode == "banks-only":
        run_banks_only(py, args.work_dir, skip_existing=args.skip_existing)
        return

    if args.mode == "banks-and-analysis":
        run_banks_only(py, args.work_dir, skip_existing=args.skip_existing)

    if args.mode in ("analysis-only", "banks-and-analysis"):
        ensure_banks_present(os.path.join(args.work_dir, "banks"))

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

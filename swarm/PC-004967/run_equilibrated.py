#!/usr/bin/env python3
"""Equilibrated L=64 production & doubled-burn-in verification campaign for PC-004967.

Uses explicit fixed burn-in (eq_events) verified on the stationary plateau and
runs exact bit-identical doubled burn-in checks (2 * eq_events) via --double_check.

Usage:
  python3 run_equilibrated.py --bin ../.tmp/tep_sim_v2 --group all
"""
import argparse
import json
import os
import subprocess
import sys
import time

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMBA_NUM_THREADS"] = "1"

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))


def get_jobs(group):
    jobs = []

    def add_job(grp, series, L, T, seed, eq_events, prod_events, extra,
                double_check=False, dump=False, msd_mult=40, n_el=64):
        if group in (grp, "all"):
            jobs.append({
                "group": grp, "series": series, "L": L, "T": T, "seed": seed,
                "eq_events": eq_events, "prod_events": prod_events,
                "extra": extra, "double_check": double_check,
                "dump": dump, "msd_mult": msd_mult, "n_el": n_el,
            })

    # Group S2_esh: Pure-Eshelby Weibull yield threshold (L=64, T=0.20..0.05, 1x & 2x burn-in)
    s2_esh_extra = [
        "--model", "scalar", "--kmode", "ob_sample", "--coupling", "eshelby",
        "--disorder", "weibull_sigmay", "--p1", "0.5", "--p2", "1.0", "--p3", "0.05", "--z0", "1.0",
    ]
    for T, eq_ev, pr_ev in [
        (0.20, 600000, 600000),
        (0.12, 600000, 600000),
        (0.08, 800000, 800000),
        (0.05, 1000000, 1000000),
    ]:
        for s in [1, 2]:
            add_job("S2_esh", "S2_wsig05_z1_esh", 64, T, s, eq_ev, pr_ev, s2_esh_extra,
                    double_check=True, dump=(s == 1))

    # Group S4_esh: Hybrid exponential core barrier + ceiling (L=64, T=0.25..0.055, 1x & 2x burn-in)
    s4_esh_extra = [
        "--model", "scalar", "--kmode", "ob_sample", "--coupling", "eshelby",
        "--disorder", "exp_E0_cap", "--p1", "0.3", "--p3", "2.0",
    ]
    for T, eq_ev, pr_ev in [
        (0.25, 500000, 500000),
        (0.15, 600000, 600000),
        (0.09, 800000, 700000),
        (0.055, 1100000, 900000),
    ]:
        for s in [1, 2]:
            add_job("S4_esh", "S4_expE0c_esh", 64, T, s, eq_ev, pr_ev, s4_esh_extra,
                    double_check=True, dump=(s == 1))

    # Group S2_mf: Stress-conserving random-permutation control for S2 (L=64, equilibrated + 2x check at endpoints)
    s2_mf_extra = [
        "--model", "scalar", "--kmode", "ob_sample", "--coupling", "mf_shuffled",
        "--disorder", "weibull_sigmay", "--p1", "0.5", "--p2", "1.0", "--p3", "0.05", "--z0", "1.0",
    ]
    for T, eq_ev, pr_ev, dbl_s1 in [
        (0.20, 400000, 300000, True),
        (0.12, 400000, 300000, False),
        (0.08, 500000, 300000, False),
        (0.05, 700000, 400000, True),
    ]:
        for s in [1, 2]:
            add_job("S2_mf", "S2_wsig05_z1_mf", 64, T, s, eq_ev, pr_ev, s2_mf_extra,
                    double_check=(dbl_s1 and s == 1), dump=False)

    # Group S4_mf: Stress-conserving random-permutation control for S4 (L=64, equilibrated + 2x check at endpoints)
    s4_mf_extra = [
        "--model", "scalar", "--kmode", "ob_sample", "--coupling", "mf_shuffled",
        "--disorder", "exp_E0_cap", "--p1", "0.3", "--p3", "2.0",
    ]
    for T, eq_ev, pr_ev, dbl_s1 in [
        (0.25, 400000, 300000, True),
        (0.15, 400000, 300000, False),
        (0.09, 500000, 350000, False),
        (0.055, 600000, 400000, True),
    ]:
        for s in [1, 2]:
            add_job("S4_mf", "S4_expE0c_mf", 64, T, s, eq_ev, pr_ev, s4_mf_extra,
                    double_check=(dbl_s1 and s == 1), dump=False)

    # Group S5_esh: Hybrid Gaussian core barrier + ceiling (L=64, equilibrated + 2x check at T=0.25, 0.055, 0.035)
    s5_esh_extra = [
        "--model", "scalar", "--kmode", "ob_sample", "--coupling", "eshelby",
        "--disorder", "gauss_E0_cap", "--p1", "0.0", "--p2", "0.4", "--p3", "2.5",
    ]
    for T, eq_ev, pr_ev, dbl in [
        (0.25, 500000, 500000, True),
        (0.16, 500000, 500000, False),
        (0.09, 600000, 500000, False),
        (0.055, 600000, 600000, True),
        (0.035, 700000, 600000, True),
    ]:
        for s in [1, 2]:
            add_job("S5_esh", "S5_gE0c_esh", 64, T, s, eq_ev, pr_ev, s5_esh_extra,
                    double_check=dbl, dump=(s == 1))

    return jobs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin", required=True)
    ap.add_argument("--outdir", default=os.path.join(SCRIPT_DIR, "data"))
    ap.add_argument("--group", default="all",
                    choices=["S2_esh", "S4_esh", "S2_mf", "S4_mf", "S5_esh", "all"])
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    os.makedirs(os.path.join(args.outdir, "curves"), exist_ok=True)
    out_jsonl = os.path.join(args.outdir, f"equilibrated_{args.group}.jsonl")

    done = set()
    if os.path.exists(out_jsonl):
        with open(out_jsonl) as f:
            for ln in f:
                try:
                    d = json.loads(ln)
                    done.add((d["series"], d["L"], round(d["T"], 6), d["seed"], d.get("burnin_mult", 1)))
                except Exception:
                    pass

    jobs = get_jobs(args.group)
    print(f"Group {args.group}: {len(jobs)} jobs ({len(done)} rows done).", flush=True)

    t0 = time.time()
    with open(out_jsonl, "a") as f:
        for i, j in enumerate(jobs):
            k1 = (j["series"], j["L"], round(j["T"], 6), j["seed"], 1)
            k2 = (j["series"], j["L"], round(j["T"], 6), j["seed"], 2)
            if k1 in done and (not j["double_check"] or k2 in done):
                continue

            cmd = [
                args.bin,
                "--L", str(j["L"]), "--T", str(j["T"]), "--seed", str(j["seed"]),
                "--eq_events", str(j["eq_events"]), "--prod_events", str(j["prod_events"]),
                "--n_el_tracers", str(j["n_el"]), "--msd_mult", str(j["msd_mult"]),
                "--eq_check",
            ]
            if j["double_check"]:
                cmd.append("--double_check")
            if j["dump"]:
                pref = os.path.join(args.outdir, "curves", f"{j['series']}_L{j['L']}_T{j['T']}")
                cmd += ["--dump_curves", "--out", pref]
            cmd += j["extra"]

            tj = time.time()
            p = subprocess.run(cmd, capture_output=True, text=True, timeout=3600)
            dt = time.time() - tj
            if p.returncode != 0:
                print(f"FAIL [{i+1}/{len(jobs)}] {k1}: {p.stderr}", file=sys.stderr, flush=True)
                continue
            lines = [ln.strip() for ln in p.stdout.strip().splitlines() if ln.strip().startswith("{")]
            for pass_idx, ln in enumerate(lines):
                d = json.loads(ln)
                d["series"] = j["series"]
                d["burnin_mult"] = pass_idx + 1
                d["wall_s"] = round(dt / len(lines), 2)
                key = (d["series"], d["L"], round(d["T"], 6), d["seed"], d["burnin_mult"])
                if key not in done:
                    f.write(json.dumps(d) + "\n")
                    f.flush()
                    done.add(key)
                print(
                    f"[{i+1:2d}/{len(jobs)}] {j['series']:17s} {d['burnin_mult']}x L={j['L']} T={j['T']:5.3f} s={j['seed']} "
                    f"eq={d['eq_events']:7d} ({d['wall_s']:5.1f}s) tau={d['tau_alpha']:9.2e} b={d['beta_10_90']:.3f} "
                    f"rm={d['rmse_10_90']:.4f} chi4={d['chi4_peak']:5.1f} Dh*t={d['D_hop_tau']:5.3f} "
                    f"Do*t={d['D_onsite_tau']:6.3f} Dt*t={d['D_tot_tau']:6.3f} sl={d['slope_hop']:.2f} "
                    f"stdS={d['std_sig']:.3f} dP={d['max_dP_halves']:.3f}",
                    flush=True,
                )
    print(f"Group {args.group} DONE in {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()

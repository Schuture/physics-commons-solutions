#!/usr/bin/env python3
"""Equilibrated L=64 production & burn-in doubling campaign for PC-004967
using the corrected Ozawa & Biroli (PRL 2023) Appendix B four-site-averaged
scalar Eshelby kernel (kmode=ob_avg), plus ob_sym kernel-sensitivity diagnostics.

Groups:
  Stage A (original z0=1.0 parameters under ob_avg, plus ob_sym diagnostic):
    S1_z1_esh, S1_z1_mf, S2_z1_esh, S2_z1_mf, S4_z1_esh, S4_z1_mf, ob_sym_diag
  Stage B (sub-critical z0 < z_{0,c} glassy regime under ob_avg):
    S1_z05_esh, S1_z05_mf, S4_z05_esh, S4_z05_mf, S2_z03_esh, S2_z03_mf

Usage:
  python3 run_equilibrated.py --bin ../.tmp/tep_sim_v3 --group stageA --workers 2
  python3 run_equilibrated.py --bin ../.tmp/tep_sim_v3 --group stageB --workers 2
"""
import argparse
import concurrent.futures
import json
import os
import subprocess
import sys
import threading
import time

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMBA_NUM_THREADS"] = "1"

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

STAGE_A_GROUPS = ["S1_z1_esh", "S1_z1_mf", "S2_z1_esh", "S2_z1_mf", "S4_z1_esh", "S4_z1_mf", "ob_sym_diag"]
STAGE_B_GROUPS = ["S1_z05_esh", "S1_z05_mf", "S4_z05_esh", "S4_z05_mf", "S2_z03_esh", "S2_z03_mf"]
ALL_GROUPS = STAGE_A_GROUPS + STAGE_B_GROUPS


def get_jobs_for_group(grp):
    jobs = []

    def add_job(series, L, T, seed, eq_events, prod_events, extra,
                double_check=False, dump=False, msd_mult=40, n_el=64):
        jobs.append({
            "group": grp, "series": series, "L": L, "T": T, "seed": seed,
            "eq_events": eq_events, "prod_events": prod_events,
            "extra": extra, "double_check": double_check,
            "dump": dump, "msd_mult": msd_mult, "n_el": n_el,
        })

    # ================= STAGE A: Original z0=1.0 parameters under ob_avg =================
    if grp == "S1_z1_esh":
        extra = ["--model", "scalar", "--kmode", "ob_avg", "--coupling", "eshelby",
                 "--disorder", "uniform", "--p1", "1.0", "--z0", "1.0"]
        for T, dbl_s1 in [(0.10, True), (0.06, False), (0.04, False), (0.025, True)]:
            for s in [1, 2]:
                add_job("S1_avg_z1_esh", 64, T, s, 200000, 200000, extra,
                        double_check=(dbl_s1 and s == 1), dump=(s == 1))

    elif grp == "S1_z1_mf":
        extra = ["--model", "scalar", "--kmode", "ob_avg", "--coupling", "mf_shuffled",
                 "--disorder", "uniform", "--p1", "1.0", "--z0", "1.0"]
        for T, dbl_s1 in [(0.10, True), (0.06, False), (0.04, False), (0.025, True)]:
            for s in [1, 2]:
                add_job("S1_avg_z1_mf", 64, T, s, 150000, 150000, extra,
                        double_check=(dbl_s1 and s == 1), dump=False)

    elif grp == "S2_z1_esh":
        extra = ["--model", "scalar", "--kmode", "ob_avg", "--coupling", "eshelby",
                 "--disorder", "weibull_sigmay", "--p1", "0.5", "--p2", "1.0", "--p3", "0.05", "--z0", "1.0"]
        for T, dbl in [(0.20, True), (0.12, False), (0.08, False), (0.05, True)]:
            for s in [1, 2]:
                add_job("S2_avg_z1_esh", 64, T, s, 250000, 250000, extra,
                        double_check=dbl, dump=(s == 1))

    elif grp == "S2_z1_mf":
        extra = ["--model", "scalar", "--kmode", "ob_avg", "--coupling", "mf_shuffled",
                 "--disorder", "weibull_sigmay", "--p1", "0.5", "--p2", "1.0", "--p3", "0.05", "--z0", "1.0"]
        for T, dbl_s1 in [(0.20, True), (0.12, False), (0.08, False), (0.05, True)]:
            for s in [1, 2]:
                add_job("S2_avg_z1_mf", 64, T, s, 150000, 150000, extra,
                        double_check=(dbl_s1 and s == 1), dump=False)

    elif grp == "S4_z1_esh":
        extra = ["--model", "scalar", "--kmode", "ob_avg", "--coupling", "eshelby",
                 "--disorder", "exp_E0_cap", "--p1", "0.3", "--p3", "2.0", "--z0", "1.0"]
        for T, eq_ev, pr_ev, dbl_mode in [
            (0.25,  250000, 250000, "s1"),
            (0.15,  250000, 250000, "none"),
            (0.09,  250000, 250000, "none"),
            (0.055, 250000, 250000, "both"),
            (0.035, 300000, 300000, "none"),
            (0.025, 300000, 300000, "both"),
        ]:
            for s in [1, 2]:
                dbl = (dbl_mode == "both") or (dbl_mode == "s1" and s == 1)
                add_job("S4_avg_z1_esh", 64, T, s, eq_ev, pr_ev, extra,
                        double_check=dbl, dump=(s == 1))

    elif grp == "S4_z1_mf":
        extra = ["--model", "scalar", "--kmode", "ob_avg", "--coupling", "mf_shuffled",
                 "--disorder", "exp_E0_cap", "--p1", "0.3", "--p3", "2.0", "--z0", "1.0"]
        for T, eq_ev, pr_ev, dbl_mode in [
            (0.25,  200000, 200000, "s1"),
            (0.15,  200000, 200000, "none"),
            (0.09,  200000, 200000, "none"),
            (0.055, 200000, 200000, "s1"),
            (0.035, 250000, 250000, "none"),
            (0.025, 300000, 300000, "both"),
        ]:
            for s in [1, 2]:
                dbl = (dbl_mode == "both") or (dbl_mode == "s1" and s == 1)
                add_job("S4_avg_z1_mf", 64, T, s, eq_ev, pr_ev, extra,
                        double_check=dbl, dump=False)

    elif grp == "ob_sym_diag":
        # Kernel-sensitivity diagnostic at L=64 (seed 1) matching reviewer ob_sym check
        s2_sym = ["--model", "scalar", "--kmode", "ob_sym", "--coupling", "eshelby",
                  "--disorder", "weibull_sigmay", "--p1", "0.5", "--p2", "1.0", "--p3", "0.05", "--z0", "1.0"]
        for T in [0.20, 0.05]:
            add_job("S2_sym_z1_esh", 64, T, 1, 200000, 200000, s2_sym, double_check=False, dump=False)
        s4_sym = ["--model", "scalar", "--kmode", "ob_sym", "--coupling", "eshelby",
                  "--disorder", "exp_E0_cap", "--p1", "0.3", "--p3", "2.0", "--z0", "1.0"]
        for T in [0.25, 0.055]:
            add_job("S4_sym_z1_esh", 64, T, 1, 200000, 200000, s4_sym, double_check=False, dump=False)

    # ================= STAGE B: Sub-critical glassy regime (z0 < z_{0,c}) under ob_avg =================
    elif grp == "S1_z05_esh":
        extra = ["--model", "scalar", "--kmode", "ob_avg", "--coupling", "eshelby",
                 "--disorder", "uniform", "--p1", "1.0", "--z0", "0.5"]
        for T, eq_ev, pr_ev, dbl_mode in [
            (0.10,  150000, 150000, "s1"),
            (0.05,  150000, 150000, "none"),
            (0.025, 200000, 200000, "none"),
            (0.015, 350000, 350000, "both"),
        ]:
            for s in [1, 2]:
                dbl = (dbl_mode == "both") or (dbl_mode == "s1" and s == 1)
                add_job("S1_avg_z05_esh", 64, T, s, eq_ev, pr_ev, extra,
                        double_check=dbl, dump=(s == 1))

    elif grp == "S1_z05_mf":
        extra = ["--model", "scalar", "--kmode", "ob_avg", "--coupling", "mf_shuffled",
                 "--disorder", "uniform", "--p1", "1.0", "--z0", "0.5"]
        for T, seeds, eq_ev, pr_ev, dbl_mode in [
            (0.10,  [1, 2], 150000, 150000, "none"),
            (0.05,  [1],    150000, 150000, "none"),
            (0.025, [1],    150000, 150000, "none"),
            (0.015, [1, 2], 250000, 250000, "both"),
        ]:
            for s in seeds:
                dbl = (dbl_mode == "both") or (dbl_mode == "s1" and s == 1)
                add_job("S1_avg_z05_mf", 64, T, s, eq_ev, pr_ev, extra,
                        double_check=dbl, dump=False)

    elif grp == "S4_z05_esh":
        extra = ["--model", "scalar", "--kmode", "ob_avg", "--coupling", "eshelby",
                 "--disorder", "exp_E0_cap", "--p1", "0.3", "--p3", "2.0", "--z0", "0.5"]
        for T, eq_ev, pr_ev, dbl_mode in [
            (0.25,  200000, 200000, "s1"),
            (0.15,  200000, 200000, "none"),
            (0.09,  300000, 250000, "none"),
            (0.055, 400000, 350000, "both"),
        ]:
            for s in [1, 2]:
                dbl = (dbl_mode == "both") or (dbl_mode == "s1" and s == 1)
                add_job("S4_avg_z05_esh", 64, T, s, eq_ev, pr_ev, extra,
                        double_check=dbl, dump=(s == 1))

    elif grp == "S4_z05_mf":
        extra = ["--model", "scalar", "--kmode", "ob_avg", "--coupling", "mf_shuffled",
                 "--disorder", "exp_E0_cap", "--p1", "0.3", "--p3", "2.0", "--z0", "0.5"]
        for T, seeds, eq_ev, pr_ev, dbl_s1 in [
            (0.25,  [1, 2], 150000, 150000, False),
            (0.15,  [1],    150000, 150000, False),
            (0.09,  [1],    200000, 200000, False),
            (0.055, [1, 2], 200000, 200000, True),
        ]:
            for s in seeds:
                add_job("S4_avg_z05_mf", 64, T, s, eq_ev, pr_ev, extra,
                        double_check=(dbl_s1 and s == 1), dump=False)

    elif grp == "S2_z03_esh":
        extra = ["--model", "scalar", "--kmode", "ob_avg", "--coupling", "eshelby",
                 "--disorder", "weibull_sigmay", "--p1", "0.5", "--p2", "1.0", "--p3", "0.05", "--z0", "0.3"]
        for T, eq_ev, pr_ev, dbl_mode in [
            (0.20, 350000, 350000, "both"),
            (0.12, 200000, 200000, "none"),
            (0.08, 300000, 250000, "none"),
            (0.05, 400000, 350000, "both"),
        ]:
            for s in [1, 2]:
                dbl = (dbl_mode == "both") or (dbl_mode == "s1" and s == 1)
                add_job("S2_avg_z03_esh", 64, T, s, eq_ev, pr_ev, extra,
                        double_check=dbl, dump=(s == 1))

    elif grp == "S2_z03_mf":
        extra = ["--model", "scalar", "--kmode", "ob_avg", "--coupling", "mf_shuffled",
                 "--disorder", "weibull_sigmay", "--p1", "0.5", "--p2", "1.0", "--p3", "0.05", "--z0", "0.3"]
        for T, seeds, eq_ev, pr_ev, dbl_s1 in [
            (0.20, [1, 2], 150000, 150000, False),
            (0.12, [1],    150000, 150000, False),
            (0.08, [1],    200000, 200000, False),
            (0.05, [1, 2], 200000, 200000, True),
        ]:
            for s in seeds:
                add_job("S2_avg_z03_mf", 64, T, s, eq_ev, pr_ev, extra,
                        double_check=(dbl_s1 and s == 1), dump=False)

    return jobs


def run_group(grp, bin_path, outdir, workers):
    os.makedirs(outdir, exist_ok=True)
    os.makedirs(os.path.join(outdir, "curves"), exist_ok=True)
    out_jsonl = os.path.join(outdir, f"ob_avg_{grp}.jsonl")

    done = set()
    if os.path.exists(out_jsonl):
        with open(out_jsonl) as f:
            for ln in f:
                try:
                    d = json.loads(ln)
                    done.add((d["series"], d["L"], round(d["T"], 6), d["seed"], d.get("burnin_mult", 1)))
                except Exception:
                    pass

    jobs = get_jobs_for_group(grp)
    pending = []
    for j in jobs:
        k1 = (j["series"], j["L"], round(j["T"], 6), j["seed"], 1)
        k2 = (j["series"], j["L"], round(j["T"], 6), j["seed"], 2)
        if not (k1 in done and (not j["double_check"] or k2 in done)):
            pending.append(j)
    print(f"Group {grp}: {len(jobs)} jobs total, {len(pending)} pending ({len(done)} rows done).", flush=True)
    if not pending:
        return

    lock = threading.Lock()
    t0 = time.time()

    def exec_one(idx_j):
        idx, j = idx_j
        cmd = [
            bin_path,
            "--L", str(j["L"]), "--T", str(j["T"]), "--seed", str(j["seed"]),
            "--eq_events", str(j["eq_events"]), "--prod_events", str(j["prod_events"]),
            "--n_el_tracers", str(j["n_el"]), "--msd_mult", str(j["msd_mult"]),
            "--eq_check",
        ]
        if j["double_check"]:
            cmd.append("--double_check")
        if j["dump"]:
            pref = os.path.join(outdir, "curves", f"{j['series']}_L{j['L']}_T{j['T']}")
            cmd += ["--dump_curves", "--out", pref]
        cmd += j["extra"]

        tj = time.time()
        p = subprocess.run(cmd, capture_output=True, text=True, timeout=3600)
        dt = time.time() - tj
        if p.returncode != 0:
            with lock:
                print(f"FAIL [{idx+1}/{len(pending)}] {j['series']} T={j['T']} s={j['seed']}: {p.stderr}",
                      file=sys.stderr, flush=True)
            return
        lines = [ln.strip() for ln in p.stdout.strip().splitlines() if ln.strip().startswith("{")]
        with lock:
            with open(out_jsonl, "a") as f:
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
                        f"[{idx+1:2d}/{len(pending)}] {j['series']:15s} {d['burnin_mult']}x L={j['L']} T={j['T']:5.3f} s={j['seed']} "
                        f"eq={d['eq_events']:6d} ({d['wall_s']:5.1f}s) tau={d['tau_alpha']:9.2e} b={d['beta_10_90']:.3f} "
                        f"rm={d['rmse_10_90']:.4f} chi4={d['chi4_peak']:5.1f} Dh*t={d['D_hop_tau']:5.3f} "
                        f"Do*t={d['D_onsite_tau']:6.3f} Dt*t={d['D_tot_tau']:6.3f} sl={d['slope_hop']:.2f} "
                        f"stdS={d['std_sig']:.3f} dP={d['max_dP_halves']:.3f}",
                        flush=True,
                    )

    if workers <= 1:
        for pair in enumerate(pending):
            exec_one(pair)
    else:
        with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
            list(ex.map(exec_one, enumerate(pending)))

    print(f"Group {grp} DONE in {time.time()-t0:.1f}s", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin", required=True)
    ap.add_argument("--outdir", default=os.path.join(SCRIPT_DIR, "data"))
    ap.add_argument("--group", default="all", choices=ALL_GROUPS + ["stageA", "stageB", "all"])
    ap.add_argument("--workers", type=int, default=1)
    args = ap.parse_args()

    if args.group == "stageA":
        groups = STAGE_A_GROUPS
    elif args.group == "stageB":
        groups = STAGE_B_GROUPS
    elif args.group == "all":
        groups = ALL_GROUPS
    else:
        groups = [args.group]

    for g in groups:
        run_group(g, args.bin, args.outdir, args.workers)


if __name__ == "__main__":
    main()
